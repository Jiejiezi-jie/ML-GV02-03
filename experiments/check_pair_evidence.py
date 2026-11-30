#!/usr/bin/env python3
"""Test Top-20 membership under hypothetical confirmation of unknown pair distances."""
import argparse
import json
import math
from itertools import combinations
from pathlib import Path

from check_threshold_windows import frozen_inputs


def check_pair_evidence():
    scores, novelty, distances, calibration, published_top, _ = frozen_inputs()
    pool = {key for key, row in scores.items()
            if float(row["domain_score"] or "nan") >= calibration["domain_score_cutoff"]
            and float(row["model_coverage"] or "nan") >= calibration["model_coverage_cutoff"]}
    required = math.ceil((len(pool) - 1) * 0.5)
    partners = {key: distances[key].keys() & pool for key in pool}
    counts = {key: len(others) for key, others in partners.items()}
    totals = {key: math.fsum(distances[key][other] for other in others)
              for key, others in partners.items()}
    fixed_sum = {key: float(row["constraint_score"]) + float(row["conservation_score"]) + novelty[key]
                 for key, row in scores.items() if key in pool and key in novelty
                 and row["constraint_score"] and row["conservation_score"]}

    def score(key, added, distance_sum):
        uniqueness = (totals[key] + distance_sum) / (counts[key] + added)
        return (fixed_sum[key] + uniqueness) / 4

    def top20(values):
        return sorted(values, key=lambda key: (-values[key], key))[:20]

    baseline = {key: score(key, 0, 0) for key in fixed_sum if counts[key] >= required}
    if top20(baseline) != published_top:
        raise ValueError("Weighted baseline differs from the published Top-20")
    members = set(published_top)
    unknown = [(a, b) for a, b in combinations(sorted(pool), 2) if b not in partners[a]]
    changed_once = 0
    for a, b in unknown:
        # With one shared new distance the difference between any two scores is affine.
        # Checking both endpoints tests membership throughout [0, 1].
        for value in (0, 1):
            updated = baseline.copy()
            for key in (a, b):
                if key in fixed_sum and counts[key] + 1 >= required:
                    updated[key] = score(key, 1, value)
            if set(top20(updated)) != members:
                changed_once += 1
                break

    first, second = "vae_candidate_000318", "vae_candidate_000926"
    if (required - counts[first], required - counts[second]) != (1, 2):
        raise ValueError("The two example candidates do not have the expected coverage deficits")
    candidates = []
    for key in (first, second):
        needed = required - counts[key]
        candidates.append({
            "sequence_id": key,
            "baseline_resolved_pairs": counts[key],
            "added_pairs": needed,
            "score_bounds": [score(key, needed, 0), score(key, needed, needed)],
        })

    # Bound every rival separately, including both partners of the two new pairs.
    # The rank bounds enclose all jointly feasible distances, even when shared.
    target_lo, target_hi = candidates[1]["score_bounds"]
    unknown_partners = sorted(pool - partners[second] - {second})
    best, worst, cases = len(pool), 0, 0
    for a, b in combinations(unknown_partners, 2):
        lower, upper = baseline.copy(), baseline.copy()
        for key in (a, b):
            if key in fixed_sum and counts[key] + 1 >= required:
                lower[key], upper[key] = score(key, 1, 0), score(key, 1, 1)
        best_rank = 1 + sum((-value, key) < (-target_hi, second) for key, value in lower.items())
        worst_rank = 1 + sum((-value, key) < (-target_lo, second) for key, value in upper.items())
        best, worst = min(best, best_rank), max(worst, worst_rank)
        cases += 1
    candidates[1].update({"unknown_partners": len(unknown_partners), "partner_combinations": cases,
                          "rank_bounds": [best, worst]})
    if changed_once or worst > 20:
        raise ValueError("The frozen data do not reproduce the two-pair membership result")
    return {
        "evaluation": "hypothetical addition of reliable pairs, other evidence fixed",
        "domain_pool_size": len(pool),
        "minimum_resolved_fraction": 0.5,
        "required_resolved_pairs": required,
        "baseline_ranking_pool_size": len(baseline),
        "baseline_rank_20_score": baseline[published_top[-1]],
        "unresolved_pairs_tested_singly": len(unknown),
        "single_pairs_changing_top20": changed_once,
        "minimum_added_pairs_for_possible_top20_change": 2,
        "candidates": candidates,
    }


def plot_summary(summary, path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib import font_manager
    except ImportError as error:
        raise SystemExit("--plot requires Matplotlib. The JSON summary uses only the standard library.") from error

    available = {font.name for font in font_manager.fontManager.ttflist}
    preferred = ["Microsoft YaHei", "Noto Sans CJK SC", "Source Han Sans SC", "SimHei"]
    font = next((name for name in preferred if name in available), None)
    if font is None:
        raise SystemExit("--plot needs a Chinese font. Install Noto Sans CJK SC or Microsoft YaHei.")
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": [font, "Arial"],
                         "pdf.fonttype": 42, "svg.fonttype": "none", "axes.unicode_minus": False})
    fig = plt.figure(figsize=(10.4, 4.95), facecolor="white")
    fig.text(.055, .88, "同样刚过资格线，谁能进入前 20？", weight="bold", color="#183546", fontsize=24)
    fig.text(.055, .79, "固定 50% 门槛，分别补足到 68 个可靠配对，再计算四项等权总分。", color="#456272", fontsize=13)
    ax = fig.add_axes([.285, .32, .65, .32])
    cut = summary["baseline_rank_20_score"]
    ax.axvline(cut, ymax=.88, color="#5c6271", lw=1.3, ls=(0, (3, 3)), zorder=1)
    ax.text(cut, 1.43, f"原第 20 名   {cut:.4f}", color="#404b5a", fontsize=12, ha="center")
    for candidate, y, color in zip(summary["candidates"], [1, 0], ["#637d92", "#007b78"]):
        lower, upper = candidate["score_bounds"]
        ax.hlines(y, lower, upper, linewidth=5, color=color)
        ax.plot([lower, upper], [y, y], "|", markersize=15, markeredgewidth=2, color=color)
        ax.text((lower + upper)/2, y+.16, f"{lower:.4f} – {upper:.4f}", color=color,
                ha="center", va="bottom", fontsize=12)
    ax.set_xlim(.596, .65)
    ax.set_ylim(-.40, 1.53)
    ax.set_yticks([1, 0], ["000318    补 1 对", "000926    补 2 对"], fontsize=14)
    ax.set_xticks([.60,.61,.62,.63,.64,.65])
    ax.tick_params(axis="y", length=0, pad=15)
    ax.tick_params(axis="x", labelsize=11, colors="#496473")
    ax.set_xlabel("补足后的加权总分", fontsize=12, labelpad=6)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#b9c8cc")
    fig.text(.055, .082, "线段给出新增距离在 [0, 1] 内时的分数上下界。两个场景都只补足指定候选所缺的配对。", fontsize=11, color="#456272")
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=300)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Save the summary as JSON; otherwise print it")
    parser.add_argument("--plot", type=Path, help="Save the presentation figure, e.g. pair_evidence.png")
    args = parser.parse_args()
    summary = check_pair_evidence()
    data = json.dumps(summary, indent=2) + "\n"
    if args.output is None:
        print(data, end="")
    else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_bytes(data.encode("utf-8"))
    if args.plot:
        plot_summary(summary, args.plot)


if __name__ == "__main__":
    main()
