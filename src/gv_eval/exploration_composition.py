"""Reference-calibrated composition and its ranking trade-offs."""
from __future__ import annotations

import numpy as np

from .exploration_common import BASE_WEIGHTS, K, METRICS, average_ranks, compare, corr, number, rank, spearman
from .io import STANDARD_AA


def composition_profiles(records):
    return np.array([[record.sequence.count(aa) / len(record.sequence)
                      for aa in sorted(STANDARD_AA)] for record in records])

def js_divergence(left, right):
    midpoint = (left + right) / 2

    def contribution(values):
        ratio = np.divide(values, midpoint, out=np.ones_like(midpoint), where=values > 0)
        return np.sum(values * np.log2(np.where(values > 0, ratio, 1)), axis=-1)

    return (contribution(left) + contribution(right)) / 2

def composition_calibration(candidate_profiles, records):
    """Map candidate divergence onto a fixed leave-one-out reference distribution."""
    refs = composition_profiles(records)
    total = refs.sum(axis=0)
    candidate_jsd = js_divergence(candidate_profiles, refs.mean(axis=0))
    loo_jsd = js_divergence(refs, (total - refs) / (len(refs) - 1))
    ordered = np.sort(loo_jsd)
    below = np.searchsorted(ordered, candidate_jsd, side="left")
    at_or_below = np.searchsorted(ordered, candidate_jsd, side="right")
    return candidate_jsd, 1 - (below + at_or_below) / (2 * len(refs)), loo_jsd

def custom_dimension(ids, values, rows, candidates, reference, training):
    jsd = np.array([number(row["composition_js_divergence"]) for row in rows])
    if not all(row["composition_outlier_checked"] == "True" for row in rows) or not (
        np.isfinite(jsd).all() and ((0 <= jsd) & (jsd <= 1)).all()
    ):
        raise ValueError("Composition evidence is missing or outside [0,1]")
    similarity = 1 - jsd
    percentile = (average_ranks(similarity) - 1) / (len(ids) - 1)
    by_id = {record.identifier: record for record in candidates}
    profiles = composition_profiles([by_id[key] for key in ids])
    recalculated, external, reference_jsd = composition_calibration(profiles, reference)
    _, training_external, training_jsd = composition_calibration(profiles, training)
    if not np.allclose(recalculated, jsd, atol=1e-12, rtol=0):
        raise ValueError("Candidate Jensen–Shannon divergence does not reproduce frozen QC")
    full = np.column_stack((values, similarity, percentile, external, training_external))
    names = (*METRICS, "composition_similarity", "composition_percentile",
             "reference_fit", "training_reference_fit")
    metric_rows = [
        {"sequence_id": key, "composition_js_divergence": jsd[i],
         "composition_similarity": similarity[i], "composition_percentile": percentile[i],
         "reference_fit": external[i], "training_reference_fit": training_external[i],
         "existing_qc_warning": rows[i]["composition_outlier_warning"]}
        for i, key in enumerate(ids)
    ]
    relationships = [
        {"metric": metric, "pearson_raw": corr(similarity, values[:, i]),
         "spearman_raw": spearman(similarity, values[:, i])}
        for i, metric in enumerate(METRICS)
    ]
    variants = [("baseline", 0.0, 5)] + [
        (name, weight, column) for name, column in
        (("percentile", 5), ("raw", 4), ("reference_calibrated", 6), ("training_calibrated", 7))
        for weight in (0.05, 0.10, 0.20)
    ]
    summaries, selections = [], []
    for k in (10, 20, 50):
        baseline = ids[rank(ids, values, BASE_WEIGHTS)[:k]]
        for scale, weight, column in variants:
            vector = [(1 - weight) / 4] * 4 + [0.0] * 4
            vector[column] = weight
            comparison, chosen = compare(ids, full, vector, baseline, names, k)
            summaries.append({"scale": scale, "new_weight": weight, **comparison})
            selections.extend({"scale": scale, "new_weight": weight, "budget": k,
                               "rank": i, "sequence_id": key}
                              for i, key in enumerate(chosen, 1))
    budget_curve = []
    baseline = ids[rank(ids, values, BASE_WEIGHTS)[:K]]
    baseline_novelty = values[rank(ids, values, BASE_WEIGHTS)[:K], 2].mean()
    for scale, column in (("reference_calibrated", 6), ("training_calibrated", 7)):
        for step in range(21):
            weight = step / 100
            vector = [(1 - weight) / 4] * 4 + [0.0] * 4
            vector[column] = weight
            result, _ = compare(ids, full, vector, baseline, names, K)
            budget_curve.append({"scale": scale, "new_weight": weight, **result,
                                 "novelty_retained": result["mean_novelty_score"] / baseline_novelty})
    reference_rows = [{"panel": panel, "reference_id": record.identifier, "loo_jsd": jsd_value}
                      for panel, records, divergences in
                      (("reference", reference, reference_jsd), ("training", training, training_jsd))
                      for record, jsd_value in zip(records, divergences)]
    return metric_rows, relationships, summaries, selections, reference_rows, budget_curve
