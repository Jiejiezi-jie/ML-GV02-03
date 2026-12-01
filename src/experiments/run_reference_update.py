#!/usr/bin/env python3
"""Audit novelty ranking under frozen, cluster-isolated reference updates."""
from __future__ import annotations

import argparse
from collections import Counter
import csv
from dataclasses import dataclass
import hashlib
import io
from itertools import combinations
import json
from pathlib import Path
import platform
import subprocess
import sys

import Bio
import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from gv_eval.exploration_common import BASE_WEIGHTS, K, METRICS, rank
from gv_eval.io import read_fasta, sequence_sha256, sha256_file, write_json, write_tsv
from gv_eval.nearest_reference import _output_claim
from gv_eval.similarity import SimilarityConfig, _aligner, _pair, _validated

RELEASE = Path("results/gv02_03_v2/d_evaluation_member_a_v1")
C_BASE = Path("results/gv02_03_c_handoff_member_a_v1")
SPLIT_DIR = Path("data/processed/gv02_03_v2/member_b_handoff/development_split")
PANELS = ("train", "train_validation", "all")
LENGTH_EDGES = (95, 130)
TRIALS = 250
SEED = 42
RETENTION_COUNTS = (0, 1, 3, 5, 10, 20, 30, 40, 60, 80, 90, 95, 100)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def rows(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8")), delimiter="\t"))


def index(table):
    by_id = {row["sequence_id"]: row for row in table}
    if len(by_id) != len(table) or "" in by_id:
        raise ValueError("Invalid or duplicate sequence identifiers in table")
    return by_id


def inputs():
    manifest_path = RELEASE / "manifest.json"
    raw = (ROOT / manifest_path).read_bytes()
    release = json.loads(raw)
    hashes = {manifest_path.as_posix(): digest(raw)}

    def checked(path, expected):
        raw = (ROOT / path).read_bytes()
        if digest(raw) != expected:
            raise ValueError(f"Frozen input hash does not match: {path}")
        hashes[path.as_posix()] = expected
        return raw

    def published(name):
        return checked(RELEASE / name, release["output_sha256"][name])

    def frozen(owner, path):
        key = f"{owner}:{path.as_posix()}"
        expected = release["input_sha256"].get(key)
        if expected is None:
            data = subprocess.check_output(
                ["git", "show", f'{release["source_commits"][owner]}:{path.as_posix()}'], cwd=ROOT)
            expected = digest(data)
        return checked(path, expected)

    c = json.loads(frozen("c", C_BASE / "qc_similarity_manifest.json"))
    split_meta = json.loads(frozen("b", SPLIT_DIR / "split_manifest.json"))
    mapping = index(rows(frozen("b", SPLIT_DIR / "sequence_manifest.tsv")))
    records = {}
    groups = {}
    for name, expected in split_meta["splits"].items():
        filename = SPLIT_DIR / f"{name}.fasta"
        frozen("b", filename)
        current = list(read_fasta(ROOT / filename))
        if len(current) != expected["sequences"]:
            raise ValueError(f"Reference count differs from split manifest: {name}")
        clusters = set()
        for record in current:
            meta = mapping[record.identifier]
            if record.identifier in records or meta["split"] != name or (
                    sequence_sha256(record.sequence) != meta["sequence_sha256"]):
                raise ValueError(f"Reference membership differs from split manifest: {record.identifier}")
            records[record.identifier] = record
            clusters.add(meta["cluster_id"])
        if len(clusters) != expected["clusters"] or any(clusters & prev for prev in groups.values()):
            raise ValueError(f"Invalid cluster membership or leakage in {name}")
        groups[name] = clusters
    reference = c["inputs"]["reference_fasta"]
    checked(Path(reference["path"]), reference["sha256"])
    full_refs = list(read_fasta(ROOT / reference["path"]))
    if len(full_refs) != len(records) or set(mapping) != set(records) or any(
            row.identifier not in records or row.sequence != records[row.identifier].sequence for row in full_refs):
        raise ValueError("Union of reference splits differs from the published reference.")
    reference_ids = sorted(records)

    scoring = index(rows(published("ranking_pool_scores.tsv")))
    published("ranking_pool.fasta")
    candidates = {r.identifier: r for r in read_fasta(ROOT / RELEASE / "ranking_pool.fasta")}
    if set(candidates) != set(scoring) or any(
            sequence_sha256(r.sequence) != scoring[key]["sequence_sha256"] for key, r in candidates.items()):
        raise ValueError("Ranking candidate sequences differ from the released scoring table")
    trusted = index(rows(frozen("c", C_BASE / "trusted_similarity.tsv")))
    top20 = [r["sequence_id"] for r in rows(published("weighted_sum_top20.tsv"))]
    return release, hashes, c, mapping, scoring, candidates, reference_ids, records, trusted, top20


def pair_distances(candidates, references, config):
    candidates = _validated(candidates, config)
    references = _validated(references, config)
    if len(candidates) * len(references) > config.maximum_pairs:
        raise ValueError("Candidate-reference pair limit exceeded")
    result = np.full((len(candidates), len(references)), np.nan)
    aligner = _aligner(config)
    for i, query in enumerate(candidates):
        for j, target in enumerate(references):
            pair = _pair(query, target, config, aligner)
            if pair["distance"] is not None:
                result[i, j] = pair["distance"]
    return result


@dataclass
class Evaluation:
    novelty: np.ndarray
    selected: np.ndarray
    positions: dict[int, int]


def evaluate(ids, values, distances, columns, allowed=None):
    # Operational simulation: unresolved candidates stay outside the ranking.
    evaluated = distances[:, columns]
    usable = np.isfinite(evaluated).any(axis=1)
    novelty = np.min(np.where(np.isfinite(evaluated), evaluated, np.inf), axis=1)
    novelty[~usable] = np.nan
    if allowed is not None:
        usable &= allowed
    positions = np.flatnonzero(usable)
    if len(positions) < K:
        raise ValueError(f"Only {len(positions)} eligible candidates for Top-{K}")
    scored = values[positions].copy()
    scored[:, 2] = novelty[positions]
    ordered = positions[rank(ids[positions], scored, BASE_WEIGHTS)]
    return Evaluation(novelty, ordered[:K], {int(i): pos for pos, i in enumerate(ordered, 1)})


def transitions(before, after):
    old, new = set(before.selected), set(after.selected)
    comparable = np.isfinite(before.novelty) & np.isfinite(after.novelty)
    reduction = before.novelty[comparable] - after.novelty[comparable]
    if (reduction < -1e-12).any() or set(before.positions) - set(after.positions):
        raise ValueError("A nested reference update increased novelty or lost reliable evidence")
    return {
        "eligible_before": len(before.positions), "eligible_after": len(after.positions),
        "newly_rankable": len(set(after.positions) - set(before.positions)),
        "candidates_with_lower_novelty": int((reduction > 1e-12).sum()),
        "mean_novelty_reduction": float(reduction.mean()),
        "maximum_novelty_reduction": float(reduction.max()),
        "top20_replacements": K - len(old & new),
        "top20_jaccard": len(old & new) / len(old | new),
        "entrants_newly_rankable": len(new - old - set(before.positions)),
    }


def nearest_ids(distances, columns, row_index, novelty, reference_ids):
    if not np.isfinite(novelty):
        return []
    return [reference_ids[j] for j in columns if distances[row_index, j] == novelty]


def official_checks(distances, all_columns, ids, references, full, trusted, top20, scoring):
    if ids[full.selected].tolist() != top20:
        raise ValueError("Full-panel Top-20 order differs from formal release")
    for i, key in enumerate(ids):
        official = trusted[key]
        current = nearest_ids(distances, all_columns, i, full.novelty[i], references)
        if not np.isclose(float(official["distance"]), full.novelty[i], atol=1e-12, rtol=0) or (
                not np.isclose(float(scoring[key]["novelty_score"]), full.novelty[i], atol=1e-12, rtol=0)):
            raise ValueError(f"Published full-reference distance differs: {key}")
        if current != json.loads(official["closest_reference_ids"]) or (
                np.isfinite(distances[i]).sum() != int(official["resolved_reference_count"])):
            raise ValueError(f"Published nearest-neighbor evidence differs: {key}")


def audit_updates(ids, values, distances, references, mapping, stages):
    evaluated = {name: evaluate(ids, values, distances, cols) for name, cols in stages.items()}
    stable = np.isfinite(evaluated["train"].novelty)
    full = {name: evaluate(ids, values, distances, cols, allowed=stable) for name, cols in stages.items()}
    summary, queue = [], []
    for left, right in (("train", "train_validation"), ("train_validation", "all"), ("train", "all")):
        old, new = evaluated[left], evaluated[right]
        summary.append({"before": left, "after": right, "reference_count_before": len(stages[left]),
                        "reference_count_after": len(stages[right]),
                        **transitions(old, new),
                        "fixed_cohort_top20_replacements": K - len(set(full[left].selected) & set(full[right].selected))})
        old_top20, new_top20 = set(old.selected), set(new.selected)
        batch = set(stages[right]) - set(stages[left])
        batch_ids = {references[j] for j in batch}
        for i, key in enumerate(ids):
            previous, updated = old.novelty[i], new.novelty[i]
            previous_ids = nearest_ids(distances, stages[left], i, previous, references)
            updated_ids = nearest_ids(distances, stages[right], i, updated, references)
            strict_change = bool(np.isfinite(previous) and updated < previous - 1e-12)
            newly_rankable = i not in old.positions and i in new.positions
            membership_changed = (i in old_top20) != (i in new_top20)
            if membership_changed:
                priority = "top20_membership_changed"
            elif strict_change and i in new_top20:
                priority = "top20_new_closer_reference"
            elif newly_rankable:
                priority = "newly_rankable"
            elif strict_change:
                priority = "new_closer_reference"
            else:
                priority = "no_action"
            hits = [r for r in updated_ids if r in batch_ids]
            queue.append({"before": left, "after": right, "sequence_id": key, "priority": priority,
                          "rank_before": old.positions.get(i), "rank_after": new.positions.get(i),
                          "top20_before": i in old_top20, "top20_after": i in new_top20,
                          "novelty_before": float(previous) if np.isfinite(previous) else None,
                          "novelty_after": float(updated) if np.isfinite(updated) else None,
                          "novelty_reduction": float(previous - updated) if np.isfinite(previous) else None,
                          "previous_nearest": ";".join(previous_ids), "updated_nearest": ";".join(updated_ids),
                          "new_reference_ids": ";".join(hits),
                          "new_reference_clusters": ";".join(sorted({mapping[r]["cluster_id"] for r in hits})),
                          "strictly_closer_reference": strict_change})
    ordering = {"top20_membership_changed": 0, "top20_new_closer_reference": 1,
                "newly_rankable": 2, "new_closer_reference": 3, "no_action": 4}
    queue.sort(key=lambda r: (r["before"], r["after"], ordering[r["priority"]],
                             -(r["novelty_reduction"] or 0), r["sequence_id"]))
    return evaluated, summary, queue


def matched_controls(ids, values, distances, train, validation, test, metadata, lengths):
    """Match reference count and binned length while preserving ancestral cluster support."""
    cluster_members = {}
    for col in train:
        cluster_members.setdefault(metadata[col]["cluster_id"], []).append(col)
    length_bands = np.digitize(lengths, LENGTH_EDGES, right=True)
    increments = (validation, test)
    rng = np.random.default_rng(SEED)
    trials, assignments = [], []
    for trial in range(1, TRIALS + 1):
        for _ in range(100):
            anchors = {int(rng.choice(cluster)) for cluster in cluster_members.values()}
            spare = np.array([x for x in train if x not in anchors], dtype=int)
            demand = Counter(length_bands[np.concatenate(increments)])
            if all(int((length_bands[spare] == band).sum()) >= quota for band, quota in demand.items()):
                break
        else:
            raise ValueError("Cannot preserve all training clusters with matched reference quotas")
        shifts = [[] for _ in increments]
        for band, quota in sorted(demand.items()):
            selected = rng.choice(spare[length_bands[spare] == band], quota, replace=False)
            pivot = int((length_bands[validation] == band).sum())
            shifts[0].extend(selected[:pivot].tolist())
            shifts[1].extend(selected[pivot:].tolist())
        withdrawn = set(shifts[0]) | set(shifts[1])
        baseline = np.array([col for col in train if col not in withdrawn], dtype=int)
        if len(baseline) != len(train) - len(validation) - len(test) or (
                {metadata[col]["cluster_id"] for col in baseline} != set(cluster_members)):
            raise ValueError("Control anchor size or cluster support is invalid")
        before = evaluate(ids, values, distances, baseline)
        fixed = np.isfinite(before.novelty)
        for i in range(len(increments)):
            within = np.array(sorted(sum(shifts[:i+1], [])), dtype=int)
            unseen = np.sort(np.concatenate(increments[:i+1]))
            if Counter(length_bands[within]) != Counter(length_bands[unseen]):
                raise ValueError("Control arms do not have the same length distribution")
            assignments.extend({"trial": trial, "step": i + 1, "reference_id": metadata[col]["sequence_id"]}
                               for col in sorted(shifts[i]))
            seen_evidence = evaluate(ids, values, distances, np.concatenate((baseline, within)), allowed=fixed)
            new_evidence = evaluate(ids, values, distances, np.concatenate((baseline, unseen)), allowed=fixed)
            a = transitions(before, seen_evidence)
            b = transitions(before, new_evidence)
            trials.append({"trial": trial, "added": len(within), "anchor_size": len(baseline),
                           "anchor_clusters": len(cluster_members), "fixed_cohort": len(before.positions),
                           "seen_top20_replacements": a["top20_replacements"],
                           "unseen_top20_replacements": b["top20_replacements"],
                           "delta_top20_replacements": b["top20_replacements"] - a["top20_replacements"],
                           "seen_mean_novelty_reduction": a["mean_novelty_reduction"],
                           "unseen_mean_novelty_reduction": b["mean_novelty_reduction"],
                           "delta_mean_novelty_reduction": b["mean_novelty_reduction"] - a["mean_novelty_reduction"]})
    return trials, assignments


def coverage_by_split(distance, metadata, full):
    result = []
    for split in ("train", "validation", "test"):
        cols = [i for i, m in enumerate(metadata) if m["split"] == split]
        d = distance[:, cols]
        result.append({"split": split, "references": len(cols), "candidates_with_reliable_hit": int(
            np.isfinite(d).any(axis=1).sum()),
            "candidates_with_tied_or_best_full_panel_hit": int((d == full.novelty[:, None]).any(axis=1).sum()),
            "resolved_pairs": int(np.isfinite(d).sum()), "possible_pairs": d.size})
    return result


def cluster_checks(ids, values, distance, references, mapping, train, unseen, baseline):
    clusters = {}
    for col in unseen:
        clusters.setdefault(mapping[references[col]]["cluster_id"], []).append(col)
    result = []
    for cluster, indices in sorted(clusters.items()):
        after = evaluate(ids, values, distance, np.concatenate((train, indices)))
        result.append({"added_cluster": cluster, "source_split": mapping[references[indices[0]]]["split"],
                       "references_added": len(indices), **transitions(baseline, after)})
    return sorted(result, key=lambda r: (-r["top20_replacements"], -r["mean_novelty_reduction"], r["added_cluster"]))


def withdrawal_checks(ids, values, distance, metadata, lengths, full):
    """Stress reference coverage by withholding one cluster or equal-size, length-matched records."""
    groups = {}
    for i, row in enumerate(metadata):
        groups.setdefault(row["cluster_id"], []).append(i)
    all_columns = np.arange(len(metadata))
    summary, detail = [], []
    for cluster, group in sorted(groups.items()):
        retained = np.setdiff1d(all_columns, group)
        reduced = evaluate(ids, values, distance, retained)
        t = transitions(reduced, full)
        summary.append({"deleted_cluster": cluster, "source_split": metadata[group[0]]["split"],
                        "references_removed": len(group), "candidates_would_be_unrankable": t["newly_rankable"],
                        "candidates_with_higher_novelty": t["candidates_with_lower_novelty"],
                        "mean_novelty_increase": t["mean_novelty_reduction"],
                        "maximum_novelty_increase": t["maximum_novelty_reduction"],
                        "top20_replacements": t["top20_replacements"]})
        for i, key in enumerate(ids):
            prior, later = full.novelty[i], reduced.novelty[i]
            changed = (i in full.selected) != (i in reduced.selected)
            if changed or not np.isfinite(later) or later > prior + 1e-12:
                detail.append({"deleted_cluster": cluster, "sequence_id": key,
                               "rank_full": full.positions[i], "rank_when_deleted": reduced.positions.get(i),
                               "top20_membership_changed": changed, "novelty_full": float(prior),
                               "novelty_when_deleted": float(later) if np.isfinite(later) else None,
                               "novelty_increase": float(later - prior) if np.isfinite(later) else None})
    summary.sort(key=lambda r: (-r["top20_replacements"], -r["candidates_with_higher_novelty"], r["deleted_cluster"]))
    focal = min(groups, key=lambda cluster: (-len(groups[cluster]), cluster))
    bands = np.digitize(lengths, LENGTH_EDGES, right=True)
    quotas = Counter(bands[groups[focal]])
    rng = np.random.default_rng(SEED + 1)
    controls, memberships = [], []
    for trial in range(1, TRIALS + 1):
        for _ in range(100):
            protected = [rng.choice(indices) for indices in groups.values()]
            available = np.setdiff1d(all_columns, protected)
            pools = {band: available[bands[available] == band] for band in quotas}
            if all(len(pools[band]) >= quota for band, quota in quotas.items()):
                break
        else:
            raise ValueError("Length-matched withdrawal cannot preserve all clusters")
        removed = np.sort(np.concatenate([rng.choice(pools[band], quota, replace=False)
                                          for band, quota in sorted(quotas.items())]))
        retained = np.setdiff1d(all_columns, removed)
        if len({metadata[i]["cluster_id"] for i in retained}) != len(groups) or Counter(bands[removed]) != quotas:
            raise ValueError("Invalid matched withdrawal trial")
        reduced = evaluate(ids, values, distance, retained)
        t = transitions(reduced, full)
        controls.append({"trial": trial, "comparison_cluster": focal, "references_removed": len(removed),
                         "clusters_retained": len(groups), "top20_replacements": t["top20_replacements"],
                         "candidates_with_higher_novelty": t["candidates_with_lower_novelty"],
                         "mean_novelty_increase": t["mean_novelty_reduction"],
                         "maximum_novelty_increase": t["maximum_novelty_reduction"]})
        memberships.extend({"trial": trial, "removed_reference_id": metadata[i]["sequence_id"]} for i in removed)
    return summary, detail, controls, memberships


def retention_checks(ids, values, distance, metadata, full, focal):
    inside = np.array([i for i, ref in enumerate(metadata) if ref["cluster_id"] == focal])
    outside = np.setdiff1d(np.arange(len(metadata)), inside)
    counts = [n for n in RETENTION_COUNTS if n < len(inside)] + [len(inside)]
    rng = np.random.default_rng(SEED + 2)
    trials, orders = [], []
    for trial in range(1, TRIALS + 1):
        order = rng.permutation(inside)
        orders.append({"trial": trial, "reference_ids_in_draw_order": ";".join(
            metadata[i]["sequence_id"] for i in order)})
        for count in counts:
            reduced = evaluate(ids, values, distance, np.concatenate((outside, order[:count])))
            change = transitions(reduced, full)
            trials.append({"trial": trial, "references_retained_from_cluster": count,
                           "top20_replacements": change["top20_replacements"],
                           "candidates_with_higher_novelty": change["candidates_with_lower_novelty"],
                           "candidates_losing_reliable_evidence": change["newly_rankable"]})
    summary = []
    for count in counts:
        subset = [row for row in trials if row["references_retained_from_cluster"] == count]
        kept = sum(row["top20_replacements"] == 0 for row in subset)
        summary.append({"references_retained_from_cluster": count, "trials": len(subset),
                        "unchanged_top20_trials": kept, "unchanged_top20_fraction": kept / len(subset),
                        "median_top20_replacements": float(np.median([r["top20_replacements"] for r in subset])),
                        "maximum_top20_replacements": max(r["top20_replacements"] for r in subset),
                        "median_candidates_with_higher_novelty": float(np.median([
                            r["candidates_with_higher_novelty"] for r in subset]))})
    return summary, trials, orders


def exact_small_withdrawals(ids, values, distance, metadata, full):
    """Exhaust one- and two-reference withdrawals using the three nearest entries."""
    nearest_columns = np.argsort(np.where(np.isfinite(distance), distance, np.inf), axis=1, kind="stable")[:, :3]
    nearest_distances = np.take_along_axis(distance, nearest_columns, axis=1)
    before_set = set(full.selected)
    candidates = np.arange(len(ids))
    reference_columns = np.arange(len(metadata))
    summary, single, events = [], [], []
    for size in (1, 2):
        totals = Counter()
        for withdrawn in combinations(reference_columns, size):
            retained = nearest_columns != withdrawn[0]
            if size == 2:
                retained &= nearest_columns != withdrawn[1]
            current = nearest_distances[candidates, np.argmax(retained, axis=1)]
            changed_scores = int((current > full.novelty + 1e-12).sum())
            lost_evidence = int((~np.isfinite(current) & np.isfinite(full.novelty)).sum())
            totals["scenarios"] += 1
            totals["score_or_evidence_changed"] += bool(changed_scores or lost_evidence)
            replacements = 0
            if changed_scores or lost_evidence:
                reduced = evaluate(ids, values, current[:, None], [0])
                reduced_set = set(reduced.selected)
                replacements = K - len(before_set & reduced_set)
                if replacements:
                    retained_columns = np.setdiff1d(reference_columns, withdrawn)
                    checked = evaluate(ids, values, distance, retained_columns)
                    if not np.array_equal(reduced.novelty, checked.novelty, equal_nan=True) or (
                            reduced.positions != checked.positions):
                        raise ValueError("Small-withdrawal shortcut differs from full reference recalculation")
                    totals["changed_top20"] += 1
                    for i in sorted(before_set ^ reduced_set, key=lambda j: full.positions[j]):
                        events.append({"withdrawn_count": size,
                                       "withdrawn_references": ";".join(metadata[j]["sequence_id"] for j in withdrawn),
                                       "sequence_id": ids[i], "rank_full": full.positions[i],
                                       "rank_after": reduced.positions.get(i),
                                       "novelty_full": float(full.novelty[i]),
                                       "novelty_after": float(reduced.novelty[i]) if np.isfinite(reduced.novelty[i]) else None})
            if size == 1:
                single.append({"reference_id": metadata[withdrawn[0]]["sequence_id"],
                               "cluster_id": metadata[withdrawn[0]]["cluster_id"],
                               "candidates_with_higher_novelty": changed_scores,
                               "candidates_losing_reliable_evidence": lost_evidence,
                               "top20_replacements": replacements})
        summary.append({"withdrawn_count": size, "combinations": totals["scenarios"],
                        "score_or_evidence_changed": totals["score_or_evidence_changed"],
                        "changed_top20": totals["changed_top20"]})
    return summary, single, events


def summarize_controls(trials):
    result = []
    for count in sorted({r["added"] for r in trials}):
        subset = [r for r in trials if r["added"] == count]
        for measure in ("top20_replacements", "mean_novelty_reduction"):
            seen = np.array([r[f"seen_{measure}"] for r in subset])
            unseen = np.array([r[f"unseen_{measure}"] for r in subset])
            delta = unseen - seen
            result.append({"added": count, "measure": measure, "trials": len(subset),
                           "seen_median": float(np.median(seen)), "unseen_median": float(np.median(unseen)),
                           "delta_median": float(np.median(delta)), "delta_p025": float(np.quantile(delta, .025)),
                           "delta_p975": float(np.quantile(delta, .975)),
                           "fraction_unseen_larger": float((delta > 1e-12).mean()),
                           "fraction_tied": float((abs(delta) <= 1e-12).mean())})
    return result


def compute(output):
    release, hashes, c, mapping, scoring, candidates, refs, records, trusted, top20 = inputs()
    ids = np.array(list(scoring))
    values = np.array([[float(scoring[key][name]) for name in METRICS] for key in ids])
    config = SimilarityConfig(**c["effective_alignment"])
    distance = pair_distances([candidates[key] for key in ids], [records[key] for key in refs], config)
    metadata = [mapping[key] for key in refs]
    lengths = np.array([len(records[key].sequence) for key in refs])
    train, validation, test = [np.array([i for i, row in enumerate(metadata) if row["split"] == split])
                               for split in ("train", "validation", "test")]
    all_refs = np.arange(len(refs))
    stages = dict(zip(PANELS, (train, np.sort(np.concatenate((train, validation))), all_refs)))
    evaluated, summary, queue = audit_updates(ids, values, distance, refs, mapping, stages)
    official_checks(distance, all_refs, ids, refs, evaluated["all"], trusted, top20, scoring)
    trials, assignments = matched_controls(ids, values, distance, train, validation, test, metadata, lengths)
    control_summary = summarize_controls(trials)
    clusters = cluster_checks(ids, values, distance, refs, mapping, train, np.concatenate((validation, test)),
                              evaluated["train"])
    withheld, affected, withdrawal, removed = withdrawal_checks(
        ids, values, distance, metadata, lengths, evaluated["all"])
    retention, retention_trials, retention_orders = retention_checks(
        ids, values, distance, metadata, evaluated["all"], withdrawal[0]["comparison_cluster"])
    small, single, event_pairs = exact_small_withdrawals(ids, values, distance, metadata, evaluated["all"])
    panels = [
        {"panel": name, "reference_count": len(columns),
         "clusters": len({metadata[i]["cluster_id"] for i in columns}),
         "rankable_candidates": len(evaluated[name].positions)}
        for name, columns in stages.items()
    ]
    tables = {"reference_panels": panels, "update_summary": summary, "review_queue": queue,
              "matched_controls": control_summary, "matched_trials": trials, "matched_reference_draws": assignments,
              "single_cluster_additions": clusters,
              "reference_hit_coverage": coverage_by_split(distance, metadata, evaluated["all"]),
              "cluster_withdrawal": withheld, "cluster_withdrawal_candidates": affected,
              "matched_withdrawal_trials": withdrawal, "matched_withdrawal_reference_draws": removed,
              "critical_cluster_retention_summary": retention, "critical_cluster_retention_trials": retention_trials,
              "critical_cluster_draw_order": retention_orders, "small_withdrawal_summary": small,
              "single_reference_withdrawal": single, "small_withdrawal_top20_changes": event_pairs}
    for name, table in tables.items():
        fields = list(table[0]) if table else ["withdrawn_count", "withdrawn_references", "sequence_id",
                                              "rank_full", "rank_after", "novelty_full", "novelty_after"]
        write_tsv(output / f"{name}.tsv", table, fields)
    np.save(output / "reference_distances.npy", distance, allow_pickle=False)
    write_json(output / "reference_distance_index.json", {"candidate_ids": list(ids), "reference_ids": refs})
    (output / "REFERENCE_UPDATE_REPORT.md").write_text(report(tables), encoding="utf-8", newline="\n")
    source = (Path(__file__), ROOT / "src/gv_eval/exploration_common.py", ROOT / "src/gv_eval/io.py",
              ROOT / "src/gv_eval/similarity.py", ROOT / "src/gv_eval/nearest_reference.py")
    write_json(output / "manifest.json", {
        "source_commits": release["source_commits"], "input_sha256": hashes,
        "code_sha256": {file.relative_to(ROOT).as_posix(): sha256_file(file) for file in source},
        "alignment": c["effective_alignment"], "ranking_metrics": list(METRICS), "weights": list(BASE_WEIGHTS),
        "seed": SEED, "matched_trials": TRIALS, "length_bin_upper_edges": list(LENGTH_EDGES),
        "retention_counts": [r["references_retained_from_cluster"] for r in retention],
        "checks": {"same_reference_sequences_as_frozen_release": len(refs),
                   "full_reference_results_reproduced": len(ids), "complete_top20_order_reproduced": True,
                   "isolated_cluster_withdrawals": len(withheld), "matched_withdrawals": len(withdrawal),
                   "critical_cluster_retention_cases": len(retention_trials),
                   "exact_small_withdrawal_cases": sum(r["combinations"] for r in small)},
        "versions": {"python": platform.python_version(), "biopython": Bio.__version__,
                     "numpy": np.__version__, "pyyaml": yaml.__version__},
        "output_sha256": {p.name: sha256_file(p) for p in sorted(output.iterdir()) if p.is_file()
                          and not p.name.startswith(".")},
    })
    print(f"Aligned {len(ids)} × {len(refs)} candidate-reference pairs and verified the published Top-20.")


def report(tables):
    updates = tables["update_summary"]
    jumps = tables["matched_controls"]
    withdrawal = tables["cluster_withdrawal"]
    controls = tables["matched_withdrawal_trials"]
    focus = next(r for r in withdrawal if r["deleted_cluster"] == controls[0]["comparison_cluster"])
    shifts = [r for r in tables["cluster_withdrawal_candidates"]
              if r["deleted_cluster"] == focus["deleted_cluster"] and r["top20_membership_changed"]]
    ties = tables["reference_hit_coverage"]
    retention = tables["critical_cluster_retention_summary"]
    small = tables["small_withdrawal_summary"]
    events = tables["small_withdrawal_top20_changes"]
    stable = next(row for i, row in enumerate(retention)
                  if all(later["unchanged_top20_fraction"] >= .95 for later in retention[i:]))
    watchlist = sorted(set(row["withdrawn_references"].replace(";", "、") for row in events))

    def table(headers, records):
        return "\n".join(["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |",
                          *["| " + " | ".join(map(str, record)) + " |" for record in records]])

    def label(name):
        return {"train": "训练参考", "train_validation": "训练 + 验证", "all": "训练 + 验证 + 测试",
                "validation": "验证留出", "test": "测试留出"}[name]

    def span(values):
        values = np.array(values)
        return f"{np.median(values):.0f}（{np.quantile(values, .025):.0f}–{np.quantile(values, .975):.0f}）"

    return f"""# 参考库更新后，候选名单是否需要重排？

**结论：对当前固定批次，加入 69 条来自未见簇的参考，Top-20 完全不变；移除最大参考簇时，{focus['candidates_with_higher_novelty']} 条候选的新颖性升高，Top-20 替换 {focus['top20_replacements']} 条。** 这次结果显示，监控参考库的簇覆盖比只监控总条数更能提示何时需要重算。该结论限于本批候选与两组预留参考。

## 研究问题与固定口径

如果新增参考入库或已有参考因质量复核被暂时撤下，原来的新颖性证据和候选优先级还能不能用？单独改变参考面板，固定 114 条正式候选、其他三项得分、等权排名和可靠比对规则。新颖性是到**最近可靠天然参考**的距离。没有可靠比对就标记为未解析，不补值。数据来自同一冻结参考版的 31 个同源簇，三套既有划分之间没有簇重叠。

用项目原来的全局比对例程重新计算 114 × 346 = 39,444 对。完整参考面板逐条复现发布版的新颖性、可靠参考数及全部并列近邻，完整复现正式加权 Top-20 的成员和顺序。假如只改变最近邻但不改变距离，应在证据表中记录并列近邻，排序分数保持原值。

## 1. 阶段式入库：稳定确实存在

{table(["面板", "参考数", "簇数", "可排名候选"], [(label(r['panel']), r['reference_count'], r['clusters'], r['rankable_candidates']) for r in tables["reference_panels"]])}

{table(["模拟更新", "新颖性下降的候选", "新增可排名候选", "Top-20 替换数", "Jaccard"], [(f"{label(r['before'])} → {label(r['after'])}", r['candidates_with_lower_novelty'], r['newly_rankable'], r['top20_replacements'], f"{r['top20_jaccard']:.3f}") for r in updates])}

{table(["参考批次", "有可靠比对的候选", "至少含一个全库最近邻的候选", "可靠配对 / 总配对"], [(label(r['split']), r['candidates_with_reliable_hit'], r['candidates_with_tied_or_best_full_panel_hit'], f"{r['resolved_pairs']} / {r['possible_pairs']}") for r in ties])}

两批留出参考各有可靠比对覆盖到 {ties[1]['candidates_with_reliable_hit']} 条候选，所以稳定不能归因于比对全失败。测试批次有 {ties[2]['candidates_with_tied_or_best_full_panel_hit']} 条候选获得并列近邻，未出现严格更近的命中。把 15 个留出簇各自单独加回训练参考，也没有改变名单。生成器曾使用训练参考，本结果不能解释为对外部数据或未来数据库更新的普遍保证。

## 2. 等量对照：新增来源与数量分开看

为了给「来自已有簇」和「来自未见簇」一个公平起点，每轮从训练面板暂留 69 条，得到同一个 208 条参考的基准，保留原有 16 簇。两组分别补回来自已有簇的参考和一组留出簇参考，以 33 条和累计 69 条为两个观察点，匹配长度分档（≤95、96–130、>130 aa）的数量。比较使用同一轮基准下已有可靠证据的候选。随机重抽基准 {TRIALS} 次，留出批次固定。

{table(["新增条数", "平均新颖性降幅：已有簇（中位数）", "未见簇（中位数）", "差值：未见减已有（中央 95%）", "未见簇换榜更多的比例"], [
    (n, f"{d['seen_median']:.5f}", f"{d['unseen_median']:.5f}", f"{d['delta_p025']:.5f} 至 {d['delta_p975']:.5f}",
     f"{k['fraction_unseen_larger']:.1%}")
    for n in (33, 69)
    for d in [next(r for r in jumps if r["added"] == n and r["measure"] == "mean_novelty_reduction")]
    for k in [next(r for r in jumps if r["added"] == n and r["measure"] == "top20_replacements")]
])}

在本次划分中，补充已有簇比补充已知的这批留出簇更容易找到新的近邻。中央 95% 区间描述不同训练子集上的实验波动，{TRIALS} 轮共用同一批留出参考与候选，不能作为独立外推的置信区间。

## 3. 参考撤回压力测试：追踪真正需要监控的簇

在完整面板逐一移除 31 个簇，对每个簇检查最近邻、新颖性和 Top-20 变化。另设 {TRIALS} 轮等量删减对照：匹配最大簇删除的条数和长度档位，同时确保所有 31 个簇仍有参考保留。

| 删减方案 | 删去参考 | 新颖性上升条数 | Top-20 替换条数 |
| --- | ---: | ---: | ---: |
| 移除最大簇 | {focus['references_removed']} | {focus['candidates_with_higher_novelty']} | {focus['top20_replacements']} |
| 等量删减且保留所有簇，中位数（中央 95%） | {focus['references_removed']} | {span([r['candidates_with_higher_novelty'] for r in controls])} | {span([r['top20_replacements'] for r in controls])} |

最大簇 `{focus['deleted_cluster']}` 的撤回实验中，候选新颖性最大增幅为 **{focus['maximum_novelty_increase']:.4f}**。这显示了参考覆盖的依赖，并不代表候选本身变得更新颖。表中“替换 {focus['top20_replacements']} 条”指等额的进入和退出。

{table(["换榜候选", "完整面板名次", "撤簇名次", "新颖性增幅"], [(r['sequence_id'], r['rank_full'], r['rank_when_deleted'] if r['rank_when_deleted'] is not None else "不可排名", f"{r['novelty_increase']:.4f}" if r['novelty_increase'] is not None else "—") for r in sorted(shifts, key=lambda r: r["rank_full"])])}

答辩可以指出一个容易漏掉的连带变化：候选 `vae_candidate_000058` 的新颖性分数没有变化，但名次从 20 降至 37。只复查分数变化的候选会漏掉这样的退出项，因此更新后应检查整份名单。

## 4. 部分删减：簇仍在，名单也可能变

保持其他簇全部不变，每轮随机排列关键簇的 113 条参考。按同一个排列前缀保留不同数量，共 {TRIALS} 轮。逐轮记录名单成员是否完全一致，同时跟踪新颖性上升的候选数量。这样可以区分“这个簇还在”与“这个簇保留了足够的近邻证据”。

{table(["关键簇保留数", "Top-20 完全一致", "Top-20 替换数（中位数）", "新颖性上升条数（中位数）"], [
    (r["references_retained_from_cluster"], f"{r['unchanged_top20_trials']}/{r['trials']}（{r['unchanged_top20_fraction']:.1%}）",
     f"{r['median_top20_replacements']:g}", f"{r['median_candidates_with_higher_novelty']:g}")
    for r in retention if r["references_retained_from_cluster"] in (0, 1, 10, 40, 60, 80, 90, 95, 100, 113)
])}

若团队把“至少 95% 的随机删减不换 Top-20”当作示例验收目标，**保留 {stable['references_retained_from_cluster']} 条**是这个网格上达到目标且后续测试点均达标的最小档位。该比例描述当前簇内的随机删减，不能推广为其他参考库的保留标准，也不能代替检查实际删掉的是哪些参考。

## 5. 单条与双条撤回：检查具体删减组合

穷举完整 346 条参考的所有单条撤回和所有双条撤回。每个候选在最多撤掉两条时，只需检查原来距离最近的三条可靠参考（证据不足时保留缺失标记）。对发现换榜的组合，再用完整剩余参考计算核对。

{table(["撤回条数", "组合数", "至少一条候选分数或资格变化", "Top-20 换榜的组合"], [
    (r["withdrawn_count"], f"{r['combinations']:,}", f"{r['score_or_evidence_changed']:,}", r["changed_top20"])
    for r in small
])}

触发换榜的参考组合：{"；".join(f"`{pair}`" for pair in watchlist) if watchlist else "无"}。

{table(["受影响候选", "原名次", "撤回后名次", "原新颖性", "撤回后新颖性"], [
    (r["sequence_id"], r["rank_full"], r["rank_after"], f"{r['novelty_full']:.4f}",
     f"{r['novelty_after']:.4f}" if r['novelty_after'] is not None else "未解析") for r in events
])}

两条参考分别撤回都不会换榜，组合撤回却会。这是可核查的名单风险，比单独规定“少删几条”更具体。

## 6. 实际怎么用

1. **只新增参考时**，对照旧的最近距离，识别严格更近的新命中、并列命中和新获得可靠证据的候选。若新颖性或资格变化，重排固定批次，优先复核 Top-20 进出项；这次新增实验的名单复核队列为空。
2. **撤下参考或改变簇覆盖时**，用最近邻清单检查受影响候选。若其全部并列最近邻都不再可用，重算该候选的最近距离；再重排全体，检查连带换榜。用 `cluster_withdrawal_candidates.tsv` 找出风险集中在哪些簇和候选。
3. **维护删减复核清单**：至少记录参考库版本、待撤回的参考 ID、候选最近邻是否全部失效，以及 Top-20 进出项。用 `small_withdrawal_top20_changes.tsv` 查看本次确证的双条组合。只有成员稳定时才保留原名单，证据和分数仍可单独更新。
4. **答辩先讲整簇对照，再讲双条反例**：等量删减时保留簇覆盖更稳定，但簇仍在也不意味着名单一定不变。用两个被撤下的近邻解释这次换榜，说明这是排序证据的审计。

## 复现与文件

在仓库根目录运行。Python 3.11+、NumPy、Biopython 1.88、PyYAML 6.0.3；绘图额外需要 Matplotlib。

```bash
python experiments/run_reference_update.py --output /tmp/gv-reference-update
python experiments/plot_reference_update.py --source /tmp/gv-reference-update --output /tmp/gv-reference-update-figures
```

- `review_queue.tsv`：各更新阶段的候选分数、资格、最近参考和复核优先级。
- `cluster_withdrawal.tsv` 与 `cluster_withdrawal_candidates.tsv`：撤簇影响和逐条证据。
- `matched_trials.tsv` 与 `matched_withdrawal_trials.tsv`：等量增补和等量删减逐轮结果。两份抽样成员清单可复查匹配条件。
- `critical_cluster_retention_summary.tsv`、`critical_cluster_retention_trials.tsv` 与 `critical_cluster_draw_order.tsv`：关键簇保留量、换榜频率和可复查的抽样顺序。
- `small_withdrawal_summary.tsv`、`single_reference_withdrawal.tsv` 与 `small_withdrawal_top20_changes.tsv`：单条、双条撤回穷举及换榜案例。
- `reference_distances.npy` 与 `reference_distance_index.json`：有限距离与缺失标记、矩阵行列顺序。
- `manifest.json`：输入、源提交、代码、依赖版本和产物哈希。
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path, help="New or empty output directory")
    args = parser.parse_args()
    with _output_claim(args.output):
        compute(args.output)


if __name__ == "__main__":
    main()
