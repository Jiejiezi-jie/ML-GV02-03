"""Shared scoring helpers for the frozen V2 exploratory analyses."""
from __future__ import annotations

import numpy as np


METRICS = ("constraint_score", "conservation_score", "novelty_score", "uniqueness_score")
BASE_WEIGHTS = (0.25,) * 4
K = 20


def number(value):
    return float(value) if value else np.nan

def average_ranks(values):
    ordered = np.argsort(values, kind="stable")
    ranks = np.empty(len(ordered), dtype=float)
    start = 0
    while start < len(ordered):
        end = start + 1
        while end < len(ordered) and values[ordered[end]] == values[ordered[start]]:
            end += 1
        ranks[ordered[start:end]] = (start + 1 + end) / 2
        start = end
    return ranks

def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1]) if len(a) > 1 and np.ptp(a) and np.ptp(b) else None

def spearman(a, b):
    return corr(average_ranks(a), average_ranks(b))

def rank(ids, values, weights):
    scores = values @ np.asarray(weights, dtype=float)
    return np.lexsort((ids, -scores))

def jaccard(left, right):
    return len(set(left) & set(right)) / len(set(left) | set(right))

def compare(ids, values, weights, baseline, metric_names, k):
    order = rank(ids, values, weights)[:k]
    selected = ids[order]
    return {
        "budget": k, "overlap": len(set(selected) & set(baseline)),
        "jaccard": jaccard(selected, baseline),
        **{f"mean_{name}": float(values[order, i].mean()) for i, name in enumerate(metric_names)},
    }, selected
