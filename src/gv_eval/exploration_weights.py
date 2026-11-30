"""Compare equal amounts of weight moved within or across groups."""
from __future__ import annotations

from itertools import product

import numpy as np

from .exploration_common import BASE_WEIGHTS, METRICS, compare, rank, spearman


def redundancy_analysis(ids, values):
    variants = (
        ("balanced_original", BASE_WEIGHTS),
        ("novelty_only_same_block", (0.25, 0.25, 0.50, 0)),
        ("uniqueness_only_same_block", (0.25, 0.25, 0, 0.50)),
        ("both_reduced_block", (0.375, 0.375, 0.125, 0.125)),
    )
    summaries, selections = [], []
    baseline_order = rank(ids, values, BASE_WEIGHTS)
    baseline_ranks = np.argsort(baseline_order)
    for k, (variant, weights) in product((10, 20, 50), variants):
        comparison, selected = compare(ids, values, weights, ids[baseline_order[:k]], METRICS, k)
        summaries.append({"variant": variant, **comparison,
                          **{f"weight_{name}": value for name, value in zip(METRICS, weights)},
                          "full_rank_spearman": spearman(baseline_ranks, np.argsort(rank(ids, values, weights)))})
        selections.extend({"variant": variant, "budget": k, "rank": i, "sequence_id": key}
                          for i, key in enumerate(selected, 1))
    sweep = []
    for step in range(26):
        delta = step / 100
        for direction, weights in (
            ("shift_to_novelty", (0.25, 0.25, 0.25 + delta, 0.25 - delta)),
            ("shift_to_uniqueness", (0.25, 0.25, 0.25 - delta, 0.25 + delta)),
            ("raise_block", (0.25 - delta / 2, 0.25 - delta / 2, 0.25 + delta / 2, 0.25 + delta / 2)),
            ("lower_block", (0.25 + delta / 2, 0.25 + delta / 2, 0.25 - delta / 2, 0.25 - delta / 2)),
        ):
            for k in (10, 20, 50):
                comparison, _ = compare(ids, values, weights, ids[baseline_order[:k]], METRICS, k)
                sweep.append({"direction": direction, "weight_mass_moved": delta,
                              "total_novelty_block_weight": weights[2] + weights[3], **comparison})
    return summaries, selections, sweep
