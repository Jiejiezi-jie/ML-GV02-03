#!/usr/bin/env python3
"""Find exact pair-coverage windows preserving the released weighted Top-20."""
import argparse
import csv
import hashlib
import io
import json
import math
import sys
from collections import defaultdict
from pathlib import Path
from statistics import fmean

ROOT = Path(__file__).resolve().parents[1]
V2 = ROOT / "results/gv02_03_v2"
RELEASE = V2 / "d_evaluation_member_a_v1"
EXPLORATION = V2 / "exploration_member_a_v1"
C_INPUT = "c:results/gv02_03_c_handoff_member_a_v1/"
B_INPUT = "b:results/gv02_03_v2/vae_member_a_v1/scoring/"


def frozen_inputs():
    hashes = json.loads((EXPLORATION / "manifest.json").read_bytes())["input_sha256"]

    def read(key):
        if key.startswith("release/"):
            path = RELEASE / key.split("/", 1)[1]
        else:
            path = ROOT / key.split(":", 1)[1]
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != hashes[key]:
            raise ValueError(f"Frozen input differs from manifest: {path}")
        return data.decode("utf-8")

    def table(key):
        return list(csv.DictReader(io.StringIO(read(key)), delimiter="\t"))

    audit = table("release/candidate_audit.tsv")
    main_ids = {r["sequence_id"] for r in audit
                if r["qc_pass"] == "True" and r["family_status"] == "supported_gvpa"}
    scores = {r["sequence_id"]: r for r in table(B_INPUT + "tables/candidate_scores.tsv")}
    if set(scores) != main_ids:
        raise ValueError("Upstream scores and audited family pool have different IDs")
    novelty = {r["sequence_id"]: float(r["distance"]) for r in table(C_INPUT + "trusted_similarity.tsv")
               if r["distance_status"] == "resolved"}
    distances = defaultdict(dict)
    for r in table(C_INPUT + "main_pairwise.tsv"):
        if r["distance_status"] == "resolved":
            a, b = r["query_id"], r["target_id"]
            distances[a][b] = distances[b][a] = float(r["distance"])
    calibration = json.loads(read(B_INPUT + "summary.json"))["domain_calibration"]
    top = [r["sequence_id"] for r in table("release/weighted_sum_top20.tsv")]
    grid = table("release/threshold_coverage_sensitivity.tsv")
    return scores, novelty, distances, calibration, top, grid


def scan_gate(pool, scores, novelty, distances, published_top, grid):
    # Choose the reference pool once. Raising the pair threshold then filters a fixed order.
    resolved = {}
    weighted = {}
    for key in pool:
        hits = [value for other, value in distances[key].items() if other in pool]
        r = scores[key]
        if hits and key in novelty and r["constraint_score"] and r["conservation_score"]:
            resolved[key] = len(hits)
            weighted[key] = fmean([float(r["constraint_score"]), float(r["conservation_score"]),
                                   novelty[key], fmean(hits)])
    order = sorted(weighted, key=lambda key: (-weighted[key], key))
    denom = len(pool) - 1
    top = set(published_top)
    if len(top) != 20:
        raise ValueError("Expected 20 distinct candidate IDs in the released baseline")
    lists, pool_sizes = [], []
    for needed in range(denom + 1):
        eligible = [key for key in order if resolved[key] >= needed]
        pool_sizes.append(len(eligible))
        lists.append(set(eligible[:20]))

    for r in grid:
        needed = math.ceil(float(r["minimum_resolved_fraction"]) * denom)
        selected = lists[needed]
        jaccard = len(selected & top) / len(selected | top)
        if pool_sizes[needed] != int(r["ranking_count"]) or not math.isclose(jaccard, float(r["jaccard"])):
            raise ValueError(f"Discrete scan differs from published threshold result: {r}")

    stable = [needed for needed, members in enumerate(lists) if members == top]
    if not stable or math.ceil(denom / 2) not in stable:
        raise ValueError("The 50% line does not reproduce the official Top-20 membership")
    first, last = stable[0], stable[-1]
    if first == 0 or last == denom or stable != list(range(first, last + 1)):
        raise ValueError("Expected a single stable interval with two interior boundaries")
    # At t = (first - 1)/denom one fewer pair suffices. Just above last/denom one more is needed.
    below, above = lists[first - 1], lists[last + 1]
    return {
        "domain_pool_size": len(pool),
        "possible_pairs_per_candidate": denom,
        "integer_cutoffs_tested": denom + 1,
        "lower_exclusive_pairs": first - 1,
        "upper_inclusive_pairs": last,
        "lower_exclusive_pct": f"{100 * (first - 1) / denom:.6f}",
        "upper_inclusive_pct": f"{100 * last / denom:.6f}",
        "enter_at_lower_bound": ";".join(sorted(below - top)),
        "exit_at_lower_bound": ";".join(sorted(top - below)),
        "exit_above_upper_bound": ";".join(sorted(top - above)),
        "enter_above_upper_bound": ";".join(sorted(above - top)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="New TSV path (default: print to stdout)")
    args = parser.parse_args()
    scores, novelty, distances, calibration, published_top, grid = frozen_inputs()
    by_gate = defaultdict(list)
    for r in grid:
        by_gate[float(r["score_factor"]), float(r["coverage_offset"])].append(r)
    rows = []
    for (factor, offset), cases in sorted(by_gate.items()):
        cutoff = factor * calibration["domain_score_cutoff"]
        coverage = min(1.0, max(0.0, calibration["model_coverage_cutoff"] + offset))
        pool = {key for key, r in scores.items()
                if float(r["domain_score"] or "nan") >= cutoff
                and float(r["model_coverage"] or "nan") >= coverage}
        rows.append({"score_factor": factor, "coverage_offset": offset,
                     "domain_score_cutoff": cutoff, "model_coverage_cutoff": coverage,
                     **scan_gate(pool, scores, novelty, distances, published_top, cases)})
    output = io.StringIO()
    writer = csv.DictWriter(output, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    if args.output is None:
        sys.stdout.write(output.getvalue())
    else:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("x", encoding="utf-8", newline="") as handle:
            handle.write(output.getvalue())


if __name__ == "__main__":
    main()
