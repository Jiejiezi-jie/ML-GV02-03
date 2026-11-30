"""Rebuild perturbed pools and isolate eligibility and rescoring effects."""
from __future__ import annotations

from itertools import product

import numpy as np

from .exploration_common import BASE_WEIGHTS, K, METRICS, corr, jaccard, number, rank


def threshold_analysis(audit, raw_scores, raw_nearest, distance, distance_ids, config, calibration,
                       baseline_ids, baseline_top, published):
    pos = {key: i for i, key in enumerate(distance_ids)}
    if len(pos) != len(distance_ids) or distance.shape != (len(pos), len(pos)) or not (
        np.allclose(distance, distance.T, equal_nan=True) and np.all(np.diag(distance) == 0)
    ):
        raise ValueError("Invalid full main-pool distance matrix")
    source_ids = [row["sequence_id"] for row in audit
                  if row["qc_pass"] == "True" and row["family_status"] == "supported_gvpa"]
    if set(source_ids) != set(pos) or set(pos) != set(raw_scores):
        raise ValueError("Full distance matrix IDs differ from audited main pool")
    rows = [raw_scores[key] for key in source_ids]
    domain_scores = np.array([number(row["domain_score"]) for row in rows])
    domain_coverage = np.array([number(row["model_coverage"]) for row in rows])
    nearest = [raw_nearest[key] for key in source_ids]
    first_three = np.array([[number(row[METRICS[0]]), number(row[METRICS[1]]),
                             number(ref["distance"]) if ref["distance_status"] == "resolved" else np.nan]
                            for row, ref in zip(rows, nearest)])
    source_ids = np.array(source_ids)
    source_positions = [pos[key] for key in source_ids]
    full_matrix = distance[np.ix_(source_positions, source_positions)].copy()
    # Score candidates outside each domain gate as well, for the counterfactuals.
    np.fill_diagonal(full_matrix, np.nan)
    baseline_set, baseline_top_set = set(baseline_ids), set(baseline_top)
    baseline_order = None
    summaries, rankings, counterfactuals = [], [], []
    grid = list(product((0.8, 1.0, 1.2), (-0.1, 0.0, 0.1), config["coverage_sensitivity"]))
    published_by_config = {(float(row["score_factor"]), float(row["coverage_offset"]),
                            float(row["minimum_resolved_fraction"])): row for row in published}
    if len(published_by_config) != len(grid) or set(published_by_config) != set(grid):
        raise ValueError("Threshold grid differs from published grid")
    for settings in [(1.0, 0.0, config["minimum_resolved_fraction"]), *grid]:
        factor, offset, fraction = settings
        gate = ((domain_scores >= calibration["domain_score_cutoff"] * factor)
                & (domain_coverage >= np.clip(calibration["model_coverage_cutoff"] + offset, 0, 1)))
        pool_matrix = full_matrix[:, gate]
        count = np.isfinite(pool_matrix).sum(axis=1)
        means = np.divide(np.nansum(pool_matrix, axis=1), count,
                          out=np.full(len(count), np.nan), where=count > 0)
        resolved_fraction = count / np.maximum(gate.sum() - gate.astype(int), 1)
        scores = np.column_stack((first_three, means))
        ready = gate & np.isfinite(scores).all(axis=1) & (resolved_fraction >= fraction)
        ids, values = source_ids[ready], scores[ready]
        order = rank(ids, values, BASE_WEIGHTS)
        ordered = ids[order].tolist()
        chosen, current_set = ordered[:K], set(ordered)
        if baseline_order is None:
            if current_set != baseline_set or chosen != list(baseline_top):
                raise ValueError("Baseline ranking does not reproduce published IDs and Top-20")
            baseline_order = ({key: i for i, key in enumerate(ordered, 1)}, ordered)
            original_scores, original_ready = scores, ready
            scorable = gate & np.isfinite(scores).all(axis=1)
            at_zero_ids = source_ids[scorable]
            at_zero = at_zero_ids[rank(at_zero_ids, scores[scorable], BASE_WEIGHTS)].tolist()
            last_pos = max(at_zero.index(key) for key in baseline_top_set)
            challengers = set(at_zero[:last_pos]) - baseline_top_set
            source_pos = {key: i for i, key in enumerate(source_ids)}
            lower = max(challengers, key=lambda key: (resolved_fraction[source_pos[key]], key), default=None)
            upper = min(baseline_top_set, key=lambda key: (resolved_fraction[source_pos[key]], key))
            plateau = {"domain_pool_size": int(gate.sum()), "possible_pairs_per_candidate": int(gate.sum() - 1),
                       "lower_exclusive": float(resolved_fraction[source_pos[lower]]) if lower else None,
                       "upper_inclusive": float(resolved_fraction[source_pos[upper]]),
                       "lower_boundary_candidate": lower,
                       "lower_boundary_resolved_pairs": int(count[source_pos[lower]]) if lower else None,
                       "upper_boundary_candidate": upper,
                       "upper_boundary_resolved_pairs": int(count[source_pos[upper]]),
                       "better_ranked_entrants_at_zero": len(challengers)}
            low_edge, high_edge = plateau["lower_exclusive"], plateau["upper_inclusive"]
            boundary_checks = [(high_edge, True), (np.nextafter(high_edge, 1), False)]
            if low_edge is not None:
                boundary_checks.extend([(low_edge, False), (np.nextafter(low_edge, 1), True)])
            for cutoff, should_match in boundary_checks:
                eligible = scorable & (resolved_fraction >= cutoff)
                checked_ids = source_ids[eligible]
                chosen_at_boundary = checked_ids[rank(checked_ids, scores[eligible], BASE_WEIGHTS)[:K]]
                if (set(chosen_at_boundary) == baseline_top_set) != should_match:
                    raise ValueError("Top-20 plateau boundary does not reproduce")
            continue
        expected = published_by_config[settings]
        actual_jaccard = jaccard(chosen, baseline_top)
        if expected["status"] != "ok" or len(ordered) < K or len(ordered) != int(expected["ranking_count"]) or not (
            np.isclose(actual_jaccard, float(expected["jaccard"]), rtol=0, atol=1e-12)
        ):
            raise ValueError(f"Threshold grid does not reproduce published evidence: {settings}")
        current_ranks = {key: i for i, key in enumerate(ordered, 1)}
        common = [key for key in baseline_order[1] if key in current_set]
        common_current = [key for key in ordered if key in baseline_set]
        relative_before = {key: i for i, key in enumerate(common, 1)}
        relative_rank = {key: i for i, key in enumerate(common_current, 1)}
        before = np.arange(1, len(common) + 1)
        after = np.array([relative_rank[key] for key in common])
        selected_set = set(chosen)
        lost_ineligible = len(baseline_top_set - current_set)
        lost_reranked = len((baseline_top_set & current_set) - selected_set)
        gained_ineligible = len(selected_set - baseline_set)
        gained_reranked = len((selected_set & baseline_set) - baseline_top_set)
        if lost_ineligible + lost_reranked != gained_ineligible + gained_reranked:
            raise ValueError("Top-20 turnover decomposition does not balance")
        labels = {"score_factor": factor, "coverage_offset": offset, "minimum_resolved_fraction": fraction}
        for variant, mask, scores_used in (
            ("baseline", original_ready, original_scores),
            ("eligibility_only", ready, original_scores),
            ("rescore_only", original_ready, scores),
            ("both", ready, scores),
        ):
            if not np.isfinite(scores_used[mask]).all():
                raise ValueError(f"Unavailable score for counterfactual {variant}: {settings}")
            selected_ids = source_ids[mask]
            sample = selected_ids[rank(selected_ids, scores_used[mask], BASE_WEIGHTS)[:K]].tolist()
            counterfactuals.append({**labels, "variant": variant,
                                    "replacements_vs_baseline": K - len(set(sample) & baseline_top_set),
                                    "replacements_vs_observed": K - len(set(sample) & selected_set),
                                    "jaccard_vs_baseline": jaccard(sample, baseline_top_set),
                                    "top20_ids": ";".join(sample)})
        summaries.append({**labels, "ranking_count": len(ordered), "common_candidates": len(common),
                          "entered_ranking_pool": len(current_set - baseline_set),
                          "left_ranking_pool": len(baseline_set - current_set), "top20_jaccard": actual_jaccard,
                          "top20_lost_ineligible": lost_ineligible, "top20_lost_reranked": lost_reranked,
                          "top20_gained_newly_eligible": gained_ineligible, "top20_gained_reranked": gained_reranked,
                          "common_rank_spearman": corr(before, after),
                          "common_median_abs_shift": float(np.median(abs(before - after))),
                          "common_max_abs_shift": int(np.max(abs(before - after)))})
        rankings.extend({**labels, "sequence_id": key, "baseline_rank": baseline_order[0].get(key),
                         "alternative_rank": current_ranks.get(key),
                         "common_baseline_rank": relative_before.get(key),
                         "common_alternative_rank": relative_rank.get(key), "baseline_top20": key in baseline_top_set,
                         "alternative_top20": key in selected_set}
                        for key in sorted(baseline_set | current_set))
    return summaries, rankings, counterfactuals, plateau
