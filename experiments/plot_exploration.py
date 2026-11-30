#!/usr/bin/env python3
"""Render the four-panel exploration figure from validated TSV outputs."""
import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


BLUE = "#286B9D"
ORANGE = "#BD5627"
TEAL = "#007E76"
INK = "#181F2C"
GRAY = "#89949F"
PLOT_INPUTS = ("custom_metric_tradeoff_curve.tsv", "coverage_summary.tsv",
               "coverage_matched_summary.tsv", "redundancy_equal_perturbation.tsv",
               "threshold_summary.tsv", "threshold_plateau.tsv")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def render(source, output):
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError("Figure output directory must be new or empty")
    manifest = json.loads((source / "manifest.json").read_text(encoding="utf-8"))
    tables = {}
    for name in PLOT_INPUTS:
        path = source / name
        if digest(path) != manifest["output_sha256"][name]:
            raise ValueError("Source hash mismatch: " + name)
        with path.open(encoding="utf-8", newline="") as handle:
            tables[name] = list(csv.DictReader(handle, delimiter="\t"))

    plt.rcParams.update({"font.size": 10, "axes.labelcolor": INK, "text.color": INK,
                         "svg.hashsalt": "gv02-03-exploration", "svg.fonttype": "none"})
    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    fig.subplots_adjust(left=0.08, right=0.97, top=0.86, bottom=0.12, wspace=0.27, hspace=0.62)
    fig.text(0.08, 0.955, "GV02-03  |  Four exploratory analyses", fontsize=23, weight="bold")
    fig.text(0.08, 0.915, "Frozen candidate batch  ·  114 ranked candidates  ·  Top-20 comparisons", fontsize=11)

    a, b, c, d = axes.flat
    for ax in axes.flat:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", alpha=0.18)
        ax.set_axisbelow(True)

    a.set_title("A   Choose composition weight by its trade-off", loc="left", weight="bold", pad=12)
    rows = tables["custom_metric_tradeoff_curve.tsv"]
    for label, color, caption in (("reference_calibrated", TEAL, "Full reference panel"),
                                   ("training_calibrated", BLUE, "Training subset")):
        subset = [r for r in rows if r["scale"] == label]
        fit = [100 * float(r["mean_reference_fit"]) for r in subset]
        retained = [100 * float(r["novelty_retained"]) for r in subset]
        a.plot(retained, fit, ".-", lw=2, color=color, label=caption)
        if label == "reference_calibrated":
            for r, x, y in zip(subset, retained, fit):
                weight = float(r["new_weight"])
                if weight in (0, 0.03, 0.10, 0.20):
                    a.annotate("{:.0%}".format(weight), (x, y), xytext=(-2, 7),
                               textcoords="offset points", ha="center", fontsize=8)
    a.axvline(95, color=ORANGE, ls="--", lw=1, label="95% example floor")
    a.set(xlabel="Baseline mean novelty retained (%)", ylabel="Mean reference fit (%)",
          xlim=(64, 104), ylim=(53, 92))
    a.legend(loc="upper right", frameon=False, fontsize=8)

    b.set_title("B   Matching narrows the coverage gap", loc="left", weight="bold", pad=12)
    rows = [r for r in tables["coverage_matched_summary.tsv"]
            if r["scheme"] == "novelty_quintile_x_length_tercile"]
    for i, r in enumerate(rows):
        observed, mean, low, high = [100 * float(r[key]) for key in ("observed", "matched_mean", "p025", "p975")]
        b.errorbar(mean, i, xerr=[[mean - low], [high - mean]], fmt="o", color=BLUE,
                   capsize=3, label="Matched random" if i == 0 else None)
        b.scatter(observed, i + 0.13, color=ORANGE, marker="D", zorder=3,
                  label="Strategy" if i == 0 else None)
    unconditioned = 100 * float(tables["coverage_summary.tsv"][0]["random_mean"])
    b.axvline(unconditioned, color=GRAY, ls="--", lw=1, label="Unmatched mean")
    b.set(yticks=range(3), yticklabels=["Weighted", "Pareto", "Round robin"],
          xlim=(65, 97), ylim=(2.6, -0.4), xlabel="Resolved pairs (%)")
    b.legend(loc="upper center", bbox_to_anchor=(0.53, -0.23), ncol=3, frameon=False, fontsize=8)

    c.set_title("C   Move the same amount of weight", loc="left", weight="bold", pad=12)
    rows = [r for r in tables["redundancy_equal_perturbation.tsv"] if r["budget"] == "20"]
    for label, color, style, caption in (
        ("shift_to_novelty", BLUE, "-", "Within: toward novelty"),
        ("shift_to_uniqueness", BLUE, "--", "Within: toward uniqueness"),
        ("raise_block", ORANGE, "-", "Across: raise combined weight"),
        ("lower_block", ORANGE, "--", "Across: lower combined weight"),
    ):
        group = [r for r in rows if r["direction"] == label]
        c.step([100 * float(r["weight_mass_moved"]) for r in group],
               [20 - int(r["overlap"]) for r in group], where="post",
               color=color, ls=style, lw=2, label=caption)
    c.axvline(10, color=GRAY, lw=1, alpha=0.7)
    c.set(xlabel="Weight moved (percentage points)", ylabel="Top-20 replacements",
          ylim=(-0.3, 8), xticks=[0, 5, 10, 15, 20, 25])
    c.legend(loc="upper left", frameon=False, fontsize=8)

    d.set_title("D   A precise stability window at the default domain gate", loc="left", weight="bold", pad=12, fontsize=10)
    rows = tables["threshold_summary.tsv"]
    plateau = tables["threshold_plateau.tsv"][0]
    lower, upper = [100 * float(plateau[key]) for key in ("lower_exclusive", "upper_inclusive")]
    d.axvspan(lower, upper, color=TEAL, alpha=0.16)
    d.annotate("Stable window\n({:.2f}%, {:.2f}%]".format(lower, upper),
               xy=((lower + upper) / 2, 2), ha="center", fontsize=9, color=TEAL)
    for level in (0.25, 0.50, 0.75):
        group = [r for r in rows if float(r["minimum_resolved_fraction"]) == level]
        for side, field, color, marker, label in (
            (-1, "top20_lost_ineligible", ORANGE, "s", "Lost eligibility"),
            (1, "top20_lost_reranked", BLUE, "o", "Eligible, dropped out"),
        ):
            values = [int(r[field]) for r in group]
            d.plot([100 * level + side] * 2, [min(values), max(values)], color=color, lw=2.2,
                   marker=marker, label=label if level == 0.25 else None)
    d.set(xticks=[25, 50, 75], xticklabels=["25%", "50%", "75%"], xlim=(20, 80),
          ylim=(-0.35, 5.8), yticks=range(6), xlabel="Minimum resolved pair fraction",
          ylabel="Baseline Top-20 candidates lost")
    d.legend(loc="upper center", bbox_to_anchor=(0.53, -0.23), ncol=2, frameon=False, fontsize=8)

    fig.text(0.08, 0.035,
             "B: middle 95% of 1,000 matched draws.  D: markers span nine domain gate settings.",
             fontsize=9, color="#455364")
    output.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(output / "exploration_summary.png"), dpi=250, facecolor="white")
    svg = output / "exploration_summary.svg"
    fig.savefig(str(svg), metadata={"Date": None}, facecolor="white")
    svg.write_bytes(b"\n".join(line.rstrip(b" \t") for line in svg.read_bytes().split(b"\n")))
    for label in fig.texts:
        label.set_visible(False)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax, name in zip(axes.flat, ("A_composition_weight", "B_matched_coverage",
                                   "C_equal_weight_movement", "D_threshold_window")):
        for panel in axes.flat:
            panel.set_visible(panel is ax)
        box = ax.get_tightbbox(renderer).expanded(1.08, 1.13)
        box_inches = box.transformed(fig.dpi_scale_trans.inverted())
        fig.savefig(str(output / (name + ".png")), dpi=250, facecolor="white", bbox_inches=box_inches)
    plt.close(fig)
    figure_manifest = {"code_sha256": digest(Path(__file__)),
                       "analysis_manifest_sha256": digest(source / "manifest.json"),
                       "versions": {"python": platform.python_version(), "matplotlib": matplotlib.__version__},
                       "output_sha256": {path.name: digest(path) for path in sorted(output.iterdir())}}
    (output / "manifest.json").write_text(json.dumps(figure_manifest, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    render(args.source, args.output)
