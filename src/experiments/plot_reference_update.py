#!/usr/bin/env python3
"""Plot the reference-update decision comparison from verified experiment tables."""
import argparse
import csv
import platform
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from plot_exploration import digest
import json


FILES = ("update_summary.tsv", "cluster_withdrawal.tsv", "matched_withdrawal_trials.tsv",
         "critical_cluster_retention_summary.tsv", "small_withdrawal_summary.tsv")
COLORS = ("#007E76", "#286B9D", "#BD5627")


def save_figure(fig, output, name):
    fig.savefig(str(output / (name + ".png")), facecolor="white", dpi=260)
    svg = output / (name + ".svg")
    fig.savefig(str(svg), metadata={"Date": None}, facecolor="white")
    svg.write_bytes(b"\n".join(line.rstrip(b" \t") for line in svg.read_bytes().split(b"\n")))
    plt.close(fig)


def plot_retention(retention, small, output):
    x = [int(row["references_retained_from_cluster"]) for row in retention]
    stable = [100 * float(row["unchanged_top20_fraction"]) for row in retention]
    changed = [float(row["median_candidates_with_higher_novelty"]) for row in retention]
    target = next(k for i, k in enumerate(x) if min(stable[i:]) >= 95)
    tick_marks = [0, 20, 40, 60, 80, 100, x[-1]]
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.4))
    fig.subplots_adjust(left=.08, right=.97, top=.69, bottom=.21, wspace=.32)
    fig.text(.08, .91, "Keeping the cluster is only the first check", fontsize=23, weight="bold")
    fig.text(.08, .836, "Largest reference cluster  /  250 nested random retention trials per size",
             fontsize=11, color="#465363")
    for ax in axes:
        ax.set(xlabel="References retained from the largest cluster", xticks=tick_marks)
        ax.grid(axis="y", alpha=.22)
        ax.set_axisbelow(True)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
    a, b = axes
    a.set_title("A   How often the original Top-20 survives", loc="left", weight="bold", pad=13)
    a.plot(x, stable, "o-", color=COLORS[0], lw=2, ms=4, label="Unchanged Top-20")
    a.axhline(95, color="#465363", linestyle="--", lw=1, label="Example 95% target")
    a.axvline(target, color=COLORS[2], linestyle=":", lw=1.2)
    a.annotate("{} retained".format(target), (target, 73), xytext=(-5, 0),
               textcoords="offset points", ha="right", color=COLORS[2])
    a.set(ylabel="Trials with identical Top-20 (%)", ylim=(0, 105))
    a.legend(loc="upper left", fontsize=9, frameon=False)
    b.set_title("B   Novelty can change before the list does", loc="left", weight="bold", pad=13)
    b.plot(x, changed, "o-", color=COLORS[1], lw=2, ms=4)
    b.set(ylabel="Candidates with higher novelty (median)", ylim=(0, 120))
    fig.text(.08, .056,
             "Exact audit: {}/{} single withdrawals and {}/{:,} dual withdrawals changed Top-20 membership.".format(
                 small[0]["changed_top20"], small[0]["combinations"], small[1]["changed_top20"],
                 int(small[1]["combinations"])), fontsize=9, color="#465363")
    save_figure(fig, output, "reference_retention")


def render(source, output):
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError("Figure output directory must be new or empty")
    manifest = json.loads((source / "manifest.json").read_text(encoding="utf-8"))
    tables = {}
    for name in FILES:
        path = source / name
        if digest(path) != manifest["output_sha256"][name]:
            raise ValueError("Source hash mismatch: " + name)
        with path.open(encoding="utf-8", newline="") as handle:
            tables[name] = list(csv.DictReader(handle, delimiter="\t"))

    update = next(row for row in tables[FILES[0]] if row["before"] == "train" and row["after"] == "all")
    controls = tables[FILES[2]]
    withdrawal = next(row for row in tables[FILES[1]] if row["deleted_cluster"] == controls[0]["comparison_cluster"])
    added = int(update["reference_count_after"]) - int(update["reference_count_before"])
    removed = int(withdrawal["references_removed"])
    labels = ["Add {} from\nheld-out clusters".format(added),
              "Remove {}; retain\nall clusters".format(removed),
              "Remove one\n{}-reference cluster".format(removed)]

    plt.rcParams.update({"svg.hashsalt": "gv02-03-reference-update", "svg.fonttype": "none", "font.size": 11})
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.4))
    fig.subplots_adjust(left=.08, right=.96, top=.69, bottom=.23, wspace=.37)
    fig.text(.08, .91, "Reference updates: coverage matters more than count", fontsize=23, weight="bold")
    fig.text(.08, .836, "Frozen batch  /  114 candidates  /  Same scoring and alignment rules",
             fontsize=11, color="#465363")

    for ax, title, key_add, key_remove, ymax in (
        (axes[0], "A   Candidates whose novelty score changed",
         "candidates_with_lower_novelty", "candidates_with_higher_novelty", 128),
        (axes[1], "B   Members replaced in the Top-20",
         "top20_replacements", "top20_replacements", 5),
    ):
        sampled = np.array([int(r[key_remove]) for r in controls])
        low, middle, high = np.quantile(sampled, (.025, .5, .975))
        observed = (int(update[key_add]), middle, int(withdrawal[key_remove]))
        ax.bar(np.arange(3), observed, color=COLORS, width=.59)
        ax.scatter(np.arange(3), observed, color=COLORS, s=22, zorder=3, clip_on=False)
        ax.errorbar(1, middle, yerr=[[middle - low], [high - middle]], color="#181F2C", capsize=5, lw=1.6)
        for i, value in enumerate(observed):
            ax.annotate("{:g}".format(value), (i, high if i == 1 else value), xytext=(0, 7),
                        textcoords="offset points", ha="center", weight="bold")
        ax.set(xticks=np.arange(3), xticklabels=labels, ylim=(0, ymax))
        ax.set_title(title, loc="left", weight="bold", pad=13)
        ax.grid(axis="y", alpha=.22)
        ax.set_axisbelow(True)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)

    fig.text(.08, .064, "Middle bars: median and central 95% of 250 length-matched withdrawals that preserve every cluster.",
             fontsize=9, color="#465363")
    output.mkdir(parents=True, exist_ok=True)
    save_figure(fig, output, "reference_update_summary")
    plot_retention(tables[FILES[3]], tables[FILES[4]], output)
    write_manifest = {
        "analysis_manifest_sha256": digest(source / "manifest.json"),
        "code_sha256": {name: digest(Path(__file__).with_name(name))
                        for name in ("plot_reference_update.py", "plot_exploration.py")},
        "versions": {"python": platform.python_version(), "matplotlib": matplotlib.__version__, "numpy": np.__version__},
        "output_sha256": {path.name: digest(path) for path in sorted(output.iterdir())},
    }
    (output / "manifest.json").write_text(json.dumps(write_manifest, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    settings = parser.parse_args()
    render(settings.source, settings.output)
