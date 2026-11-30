"""Diagnose coverage with stratified pair and matched candidate-set comparisons."""
from __future__ import annotations

from collections import Counter
from itertools import combinations
import math

import numpy as np

from .exploration_common import K, number


def coverage_analysis(ids, values, lengths, top_lists, distance, pairs, random_rows, seed):
    position = {key: i for i, key in enumerate(ids)}
    left, right = np.triu_indices(len(ids), 1)
    pair_novelty = (values[left, 2] + values[right, 2]) / 2
    boundaries = np.quantile(pair_novelty, [1 / 3, 2 / 3])
    bins = np.searchsorted(boundaries, pair_novelty, side="right")
    pair_bins = dict(zip(zip(left, right), bins))
    pair_data = {}
    for row in pairs:
        if row["query_id"] not in position or row["target_id"] not in position:
            continue
        i, j = sorted((position[row["query_id"]], position[row["target_id"]]))
        if i == j or (i, j) in pair_data:
            raise ValueError("Repeated or diagonal pair")
        resolved = row["distance_status"] == "resolved"
        if resolved != bool(np.isfinite(distance[i, j])):
            raise ValueError("Pair status differs from published matrix")
        if resolved and not np.isclose(number(row["distance"]), distance[i, j], atol=1e-12, rtol=0):
            raise ValueError("Pair distance differs from published matrix")
        pair_lengths = [int(row["query_length"]), int(row["target_length"])]
        pair_data[i, j] = (resolved, row["distance_reason"], 1 - min(pair_lengths) / max(pair_lengths))
    if len(pair_data) != len(left):
        raise ValueError("Pair table does not cover the full ranking pool")

    def subset_pairs(selected):
        return list(combinations(sorted(selected), 2))

    def coverage(keys):
        return sum(pair_data[key][0] for key in keys) / len(keys)

    rng = np.random.default_rng(seed)
    simulated, random_members = [], []
    for sample, published in enumerate(random_rows, 1):
        chosen = rng.choice(len(ids), K, replace=False)
        value = coverage(subset_pairs(chosen))
        if not np.isclose(value, float(published["subset_diversity_resolved_fraction"]), atol=1e-12, rtol=0):
            raise ValueError(f"Random baseline coverage mismatch at draw {sample}")
        simulated.append(value)
        random_members.extend({"draw": sample, "sequence_id": ids[i]} for i in chosen)

    all_by_bin = [[key for key in pair_data if pair_bins[key] == i] for i in range(3)]
    pool_rates = [coverage(keys) for keys in all_by_bin]
    pool_coverage = coverage(pair_data)
    summaries, by_bin, reasons = [], [], []
    for label, chosen in [("uniform_pair_expectation", ids), *top_lists.items()]:
        keys = subset_pairs([position[key] for key in chosen])
        expected = 0.0
        for i, pool_rate in enumerate(pool_rates):
            group = [key for key in keys if pair_bins[key] == i]
            expected += len(group) / len(keys) * pool_rate
            by_bin.append({"strategy": label, "novelty_band": ("low", "middle", "high")[i],
                           "pairs": len(group), "share": len(group) / len(keys),
                           "coverage": coverage(group) if group else None,
                           "pool_band_coverage": pool_rate})
        actual = coverage(keys)
        summaries.append({"strategy": label, "pairs": len(keys), "coverage": actual,
                          "random_mean": float(np.mean(simulated)),
                          "random_p025": float(np.quantile(simulated, 0.025)),
                          "random_p975": float(np.quantile(simulated, 0.975)),
                          "pool_pair_coverage": pool_coverage, "expected_from_novelty_mix": expected,
                          "novelty_mix_contribution": expected - pool_coverage,
                          "within_band_residual": actual - expected})
        reasons.extend({"strategy": label, "reason": reason, "count": count,
                        "fraction_of_all_pairs": count / len(keys)}
                       for reason, count in sorted(Counter(
                           pair_data[key][1] or "unspecified" for key in keys if not pair_data[key][0]
                       ).items()))
    all_keys = list(zip(left, right))
    length_gap = np.array([pair_data[key][2] for key in all_keys])
    length_band = np.searchsorted(np.quantile(length_gap, [1 / 3, 2 / 3]), length_gap, side="right")
    sensitivity = []
    for label, band_count in (("novelty_3", 3), ("novelty_5", 5), ("novelty_10", 10),
                              ("novelty_3_x_length_gap_3", 3)):
        edges = np.quantile(pair_novelty, np.arange(1, band_count) / band_count)
        groups = np.searchsorted(edges, pair_novelty, side="right")
        if label.endswith("length_gap_3"):
            groups = groups * 3 + length_band
        strata = dict(zip(all_keys, groups))
        available = {group: [key for key, value in strata.items() if value == group]
                     for group in np.unique(groups)}
        rates = {group: coverage(keys) for group, keys in available.items()}
        for strategy, ids_in_subset in top_lists.items():
            keys = subset_pairs([position[key] for key in ids_in_subset])
            projection = sum(rates[strata[key]] for key in keys) / len(keys)
            sensitivity.append({"stratification": label, "strategy": strategy,
                                "nonempty_pool_strata": len(rates),
                                "mix_contribution": projection - pool_coverage,
                                "within_stratum_residual": coverage(keys) - projection})
    candidate_novelty_bins = np.searchsorted(np.quantile(values[:, 2], np.arange(1, 5) / 5),
                                             values[:, 2], side="right")
    candidate_length_bins = np.searchsorted(np.quantile(lengths, [1 / 3, 2 / 3]), lengths, side="right")
    matching, matching_draws, candidate_risk, concentration = [], [], [], []
    resolved = np.isfinite(distance)
    pool_degree = (resolved.sum(axis=1) - 1) / (len(ids) - 1)
    matched_rng = np.random.default_rng(seed + 1)

    def missing_concentration(indices):
        subgraph = ~resolved[np.ix_(indices, indices)]
        missing = int(subgraph.sum() // 2)
        if not missing:
            return 0, 0
        order = np.lexsort((ids[indices], -subgraph.sum(axis=1)))
        other = order[3:]
        return missing, missing - int(subgraph[np.ix_(other, other)].sum() // 2)

    for strategy, members in top_lists.items():
        chosen = sorted(position[key] for key in members)
        subset_degree = (resolved[np.ix_(chosen, chosen)].sum(axis=1) - 1) / (K - 1)
        actual = coverage(subset_pairs(chosen))
        missing, touched = missing_concentration(chosen)
        flagged = [chosen[i] for i in np.lexsort((ids[chosen], subset_degree))[:3]]
        concentration_row = {"strategy": strategy, "missing_pairs": missing,
                              "missing_pairs_touching_three_lowest_coverage": touched,
                              "fraction_missing_touching_three": touched / missing if missing else None,
                              "fraction_all_pairs_touching_three": 1 - math.comb(K - 3, 2) / math.comb(K, 2)}
        for local, i in enumerate(chosen):
            candidate_risk.append({"strategy": strategy, "sequence_id": ids[i],
                                   "novelty_score": values[i, 2], "length": lengths[i],
                                   "ranking_pool_pair_coverage": pool_degree[i],
                                   "selected_set_pair_coverage": subset_degree[local],
                                   "among_three_lowest_coverage": i in flagged})
        for scheme, groups in (("novelty_quintile", candidate_novelty_bins),
                               ("novelty_quintile_x_length_tercile",
                                candidate_novelty_bins * 3 + candidate_length_bins)):
            counts = sorted(Counter(groups[chosen]).items())
            strata = [(np.flatnonzero(groups == group), count) for group, count in counts]
            # Uniform sampling within each stratum gives equal probability to every matched set.
            possible_sets = math.prod(math.comb(len(pool), count) for pool, count in strata)
            draws, concentration_draws = [], []
            for replicate in range(1, len(random_rows) + 1):
                draw = np.concatenate([matched_rng.choice(pool, count, replace=False)
                                       for pool, count in strata])
                missing_draw, touched_draw = missing_concentration(draw)
                draws.append(1 - missing_draw / math.comb(K, 2))
                fraction = touched_draw / missing_draw if missing_draw else None
                if fraction is not None:
                    concentration_draws.append(fraction)
                matching_draws.append({"strategy": strategy, "scheme": scheme, "draw": replicate,
                                       "coverage": draws[-1], "missing_pairs_touching_three_fraction": fraction})
            matching.append({"strategy": strategy, "scheme": scheme, "possible_sets": possible_sets,
                             "draws": len(draws), "observed": actual, "matched_mean": float(np.mean(draws)),
                             "p025": float(np.quantile(draws, 0.025)), "p975": float(np.quantile(draws, 0.975)),
                             "fraction_draws_at_or_below_observed": (1 + sum(x <= actual for x in draws)) / (1 + len(draws)),
                             "difference_observed_minus_matched": actual - float(np.mean(draws))})
            if scheme == "novelty_quintile_x_length_tercile":
                concentration_row["matched_concentration_mean"] = float(np.mean(concentration_draws))
                concentration_row["matched_concentration_p025"] = float(np.quantile(concentration_draws, 0.025))
                concentration_row["matched_concentration_p975"] = float(np.quantile(concentration_draws, 0.975))
                concentration_row["matched_draws_with_missing_pairs"] = len(concentration_draws)
        concentration.append(concentration_row)
    return (summaries, by_bin, reasons, random_members, sensitivity, matching, matching_draws,
            candidate_risk, concentration, boundaries.tolist())
