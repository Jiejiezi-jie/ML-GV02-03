#!/usr/bin/env python3
"""Find the continuous weight region preserving the released weighted Top-20."""

import argparse
import csv
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import lcm
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results/gv02_03_v2"
RELEASE = RESULTS / "d_evaluation_member_a_v1"
EXPLORATION = RESULTS / "exploration_member_a_v1"
METRICS = ("constraint_score", "conservation_score", "novelty_score", "uniqueness_score")
CENTER = (F(1, 4), F(1, 4))
# One unit of t moves one unit of weight mass on both paths.
PATHS = {
    "shift_to_novelty": (1, -1), "shift_to_uniqueness": (-1, 1),
    "raise_block": (F(1, 2), F(1, 2)), "lower_block": (F(-1, 2), F(-1, 2)),
}


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def score(line, point):
    constant, x_coef, y_coef = line
    x, y = point
    return constant + x_coef * x + y_coef * y


def top20(lines, point):
    return sorted(lines, key=lambda key: (-score(lines[key], point), key))[:20]


def clip(polygon, line):
    """Intersect a convex polygon with a closed affine half-plane."""
    result = []
    for start, end in zip(polygon[-1:] + polygon[:-1], polygon):
        a, b = score(line, start), score(line, end)
        if a * b < 0:
            ratio = a / (a - b)
            result.append(tuple(p + ratio * (q - p) for p, q in zip(start, end)))
        if b >= 0:
            result.append(end)
    return result


def path_point(direction, t):
    return tuple(origin + t * step for origin, step in zip(CENTER, direction))


def first_exchange(lines, pairs, baseline, direction, limit):
    """Find the first cross-cutoff tie and inspect the next open ranking interval."""
    path_scores = {key: (score(line, CENTER), line[1] * direction[0] + line[2] * direction[1])
                   for key, line in lines.items()}

    def crossing(i, j):
        a, b = path_scores[i]
        c, d = path_scores[j]
        return (a - c) / (d - b) if b != d else None

    roots = [crossing(i, j) for i, j in pairs]
    boundary = min(t for t in roots if t is not None and 0 < t < limit)
    all_roots = (crossing(i, j) for i, j in combinations(lines, 2))
    next_event = min((t for t in all_roots if t is not None and boundary < t < limit), default=limit)
    at_point = path_point(direction, boundary)
    at = set(top20(lines, at_point))
    beyond = set(top20(lines, path_point(direction, (boundary + next_event) / 2)))
    if beyond == baseline:
        raise ValueError("Expected a membership change immediately beyond the first tie")
    return {
        "moved_mass_exact": str(boundary), "moved_mass": float(boundary),
        "weight_novelty": float(at_point[0]), "weight_uniqueness": float(at_point[1]),
        "total_block": float(sum(at_point)), "retains_baseline_at_boundary": at == baseline,
        "exits_beyond": ",".join(sorted(baseline - beyond)),
        "enters_beyond": ",".join(sorted(beyond - baseline)),
    }


def analyze():
    pool_path = RELEASE / "ranking_pool_scores.tsv"
    list_path = RELEASE / "weighted_sum_top20.tsv"
    grid_path = EXPLORATION / "redundancy_equal_perturbation.tsv"
    manifest = json.loads((RELEASE / "manifest.json").read_text())["output_sha256"]
    hashes = {p.name: sha256(p.read_bytes()).hexdigest() for p in (pool_path, list_path, grid_path)}
    for path in (pool_path, list_path):
        if hashes[path.name] != manifest[path.name]:
            raise ValueError(f"Release hash mismatch for {path}")
    scores = {row["sequence_id"]: tuple(F(row[m]) for m in METRICS) for row in read_tsv(pool_path)}
    scale = lcm(*(v.denominator for values in scores.values() for v in values))
    lines = {}
    for key, values in scores.items():
        c, p, n, u = (int(v * scale) for v in values)
        lines[key] = (c + p, 2 * n - c - p, 2 * u - c - p)

    original = top20(lines, CENTER)
    if len(scores) != 114 or original != [row["sequence_id"] for row in read_tsv(list_path)]:
        raise ValueError("Failed to reconstruct the released ranking pool and default Top-20")
    baseline = set(original)
    pairs = list(product(original, sorted(scores.keys() - baseline)))
    polygon = [(F(0), F(0)), (F(1), F(0)), (F(0), F(1))]
    for i, j in pairs:
        polygon = clip(polygon, tuple(a - b for a, b in zip(lines[i], lines[j])))
    vertices = []
    for i, (x, y) in enumerate(polygon):
        nx, ny = polygon[(i + 1) % len(polygon)]
        midpoint = ((x + nx) / 2, (y + ny) / 2)
        vertices.append({
            "vertex": i + 1, "weight_novelty_exact": str(x), "weight_uniqueness_exact": str(y),
            "weight_novelty": float(x), "weight_uniqueness": float(y),
            "vertex_included": set(top20(lines, (x, y))) == baseline,
            "edge_to_next_interior_included": set(top20(lines, midpoint)) == baseline,
        })
    boundaries = []
    for name, direction in PATHS.items():
        limit = F(1, 4) if name.startswith("shift") else F(1, 2)
        boundaries.append({"direction": name, **first_exchange(lines, pairs, baseline, direction, limit)})

    single_metric = []
    for name, retained_axis in (("novelty_only", 0), ("uniqueness_only", 1)):
        intersections = sorted(point[retained_axis] for point in polygon if point[1 - retained_axis] == 0)

        def on_axis(weight):
            return (weight, F(0)) if retained_axis == 0 else (F(0), weight)

        record = {"variant": name, "matches_possible": bool(intersections),
                  "min_weight_exact": "", "max_weight_exact": "",
                  "min_included": "", "max_included": ""}
        if intersections:
            low, high = intersections[0], intersections[-1]
            record.update(min_weight_exact=str(low), max_weight_exact=str(high),
                          min_included=set(top20(lines, on_axis(low))) == baseline,
                          max_included=set(top20(lines, on_axis(high))) == baseline)
        example = set(top20(lines, on_axis(F(45, 100))))
        record.update(example_weight=0.45, example_overlap=len(example & baseline),
                      example_exits=",".join(sorted(baseline - example)),
                      example_enters=",".join(sorted(example - baseline)))
        single_metric.append(record)

    checked = 0
    comparisons = []
    for row in read_tsv(grid_path):
        if row["budget"] != "20":
            continue
        t = F(row["weight_mass_moved"])
        point = path_point(PATHS[row["direction"]], t)
        selected = top20(lines, point)
        kept = len(set(selected) & baseline)
        means = {f"mean_{name}": float(sum(scores[key][j] for key in selected) / len(selected))
                 for j, name in enumerate(METRICS)}
        if kept != int(row["overlap"]) or any(abs(float(row[m]) - v) > 1e-10 for m, v in means.items()):
            raise ValueError(f"Published grid cannot be reproduced: {row['direction']} at {t}")
        checked += 1
        if t in (F(1, 10), F(1, 4)) or (t == 0 and row["direction"] == "shift_to_novelty"):
            comparisons.append({"direction": row["direction"] if t else "default", "moved_mass": float(t),
                                "weight_novelty": float(point[0]), "weight_uniqueness": float(point[1]),
                                "replacements": 20 - kept, **means})
    if checked != 104:
        raise ValueError("Expected 104 published Top-20 grid cases")
    return vertices, boundaries, comparisons, single_metric, {"ranking_pool": len(scores), "budget": 20,
            "membership_inequalities": len(pairs), "reproduced_grid_cases": checked, "input_sha256": hashes}


def plot_region(path, vertices, boundaries):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.5), layout="constrained",
                                      gridspec_kw={"width_ratios": (1.1, 1)})
    xs = [row["weight_novelty"] * 100 for row in vertices]
    ys = [row["weight_uniqueness"] * 100 for row in vertices]
    left.fill(xs, ys, color="#9edbc9", zorder=2)
    for i, vertex in enumerate(vertices):
        j = (i + 1) % len(vertices)
        left.plot([xs[i], xs[j]], [ys[i], ys[j]], color="#17765f", lw=1.7,
                  ls="-" if vertex["edge_to_next_interior_included"] else ":", zorder=3)
        left.scatter(xs[i], ys[i], s=20, facecolors="#17765f" if vertex["vertex_included"] else "white",
                     edgecolors="#17765f", zorder=4)
    left.plot([0, 50], [50, 0], "--", color="#714b91", lw=1.3, label="Fixed total (50%)")
    left.plot([0, 50], [0, 50], "--", color="#bd5830", lw=1.3, label="Equal split")
    left.scatter(25, 25, marker="*", s=115, color="#142e3c", label="Default", zorder=5)
    left.set(xlim=(-1, 50), ylim=(-1, 50), aspect="equal", xlabel="Novelty weight",
             ylabel="Uniqueness weight", title="Weights retaining all 20 members")
    left.xaxis.set_major_formatter(PercentFormatter(100, 0))
    left.yaxis.set_major_formatter(PercentFormatter(100, 0))
    left.legend(loc="upper right", fontsize=8)
    moved = {row["direction"]: 100 * row["moved_mass"] for row in boundaries}
    for y, (low, high, label, color) in enumerate((
        (-moved["lower_block"], moved["raise_block"], "Change total, keep equal split", "#bd5830"),
        (-moved["shift_to_uniqueness"], moved["shift_to_novelty"], "Change split, keep 50% total", "#714b91"),
    )):
        right.plot([low, high], [y, y], "o-", lw=3, ms=6, color=color)
        right.text(0, y + 0.22, label, ha="center", fontsize=10)
        for end in (low, high):
            right.text(end, y - 0.16, f"{end:+.2f}", ha="center", va="top", fontsize=9)
    right.axvline(0, color="#465569", ls=":", lw=1, zorder=0)
    right.set(xlim=(-15, 15), ylim=(-0.55, 1.65), yticks=[], xlabel="Weight moved from default (percentage points)",
              title="How far each path can move")
    for axis in (left, right):
        axis.spines[["top", "right"]].set_visible(False)
    right.spines["left"].set_visible(False)
    fig.savefig(path, dpi=160, facecolor="white")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="New directory for tables and audit summary")
    parser.add_argument("--plot", action="store_true", help="Also render region.png using Matplotlib")
    args = parser.parse_args()
    vertices, boundaries, comparisons, single_metric, audit = analyze()
    args.output.mkdir(parents=True, exist_ok=False)
    for name, rows in (("vertices", vertices), ("boundaries", boundaries), ("comparisons", comparisons),
                       ("single_metric", single_metric)):
        write_tsv(args.output / f"{name}.tsv", rows)
    if args.plot:
        plot_region(args.output / "region.png", vertices, boundaries)
    (args.output / "audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
