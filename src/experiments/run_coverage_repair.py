#!/usr/bin/env python3
"""Exhaustively repair up to two entries of a frozen shortlist for pair coverage."""
from __future__ import annotations

import argparse
import json
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path

import numpy as np

from run_round_robin_dedup import (
    BUDGET, INPUT_NAMES, METRICS, QUALITY_TOLERANCE, RELEASE, read_tsv, select, write_tsv,
)

DEDUP = RELEASE.parent / 'round_robin_dedup_member_a_v1'
STRATEGIES = ('weighted_sum', 'pareto', 'dimension_round_robin')
TOLERANCES = np.array([0 if metric == 'novelty_score' else QUALITY_TOLERANCE for metric in METRICS])


def edge_count(graph, members):
    return int(np.triu(graph[np.ix_(members, members)], 1).sum())


def count_after_additions(graph, kept, additions):
    """Each pair is internal to the retained set, crosses sets, or joins two additions."""
    counts = edge_count(graph, kept) + graph[:, kept].sum(axis=1)[additions].sum(axis=1)
    if additions.shape[1] == 2:
        counts += graph[additions[:, 0], additions[:, 1]]
    return counts


def search_repairs(base, scores, reliable, close, tolerances):
    base = tuple(sorted(base))
    outside = sorted(set(range(len(scores))) - set(base))
    best = (-edge_count(reliable, base), 0, edge_count(close, base), (), ())
    max_close = best[2]
    examined = feasible = 1  # Keeping all members is always feasible.
    records = [dict(key=best, examined=examined, feasible=feasible)]
    for size in (1, 2):
        additions = np.array(list(combinations(outside, size)), dtype=int).reshape(-1, size)
        added_scores = scores[additions].sum(axis=1)
        for removed in combinations(base, size):
            kept = sorted(set(base) - set(removed))
            delta = (added_scores - scores[list(removed)].sum(axis=0)) / len(base)
            near = count_after_additions(close, kept, additions)
            valid = np.flatnonzero((delta >= -tolerances - 1e-12).all(axis=1) & (near <= max_close))
            examined += len(additions)
            feasible += len(valid)
            if len(valid) == 0:
                continue
            resolved = count_after_additions(reliable, kept, additions)
            valid = valid[resolved[valid] == resolved[valid].max()]
            # Rows stay in lexical ID order after filtering. argmin breaks ties at the first row.
            choice = valid[np.argmin(near[valid])]
            key = (-int(resolved[choice]), size, int(near[choice]), removed, tuple(additions[choice]))
            best = min(best, key)
        records.append(dict(key=best, examined=examined, feasible=feasible))
    return records


def run():
    hashes = json.loads((RELEASE / 'manifest.json').read_text())['output_sha256']
    for name in INPUT_NAMES:
        if sha256((RELEASE / name).read_bytes()).hexdigest() != hashes[name]:
            raise ValueError(f'Unexpected frozen input: {name}')
    ids = json.loads((RELEASE / 'ranking_distance_ids.json').read_text())
    positions = {identifier: i for i, identifier in enumerate(ids)}
    if len(positions) != 114 or ids != sorted(positions):
        raise ValueError('Expected 114 distinct ranking IDs in lexical order')
    pool = {row['sequence_id']: row for row in read_tsv(RELEASE / 'ranking_pool_scores.tsv')}
    scores = np.array([[float(pool[i][metric]) for metric in METRICS] for i in ids])
    distances = np.load(RELEASE / 'ranking_distance.npy', allow_pickle=False)
    reliable = np.isfinite(distances)
    cutoff = np.quantile(distances[np.triu(reliable, 1)], .1)
    np.fill_diagonal(reliable, False)
    close = reliable & (distances <= cutoff)

    def read_list(path):
        chosen = [positions[row['sequence_id']] for row in read_tsv(path)]
        if len(chosen) != BUDGET or len(set(chosen)) != BUDGET:
            raise ValueError(f'Expected {BUDGET} distinct shortlist members: {path}')
        return chosen

    bases = {name: read_list(RELEASE / f'{name}_top20.tsv') for name in STRATEGIES}
    existing = json.loads((DEDUP / 'summary.json').read_text())['chosen']
    dedup = read_list(DEDUP / 'top20.tsv')
    replay = select(scores, ids, close, ~np.isfinite(distances),
                    existing['near_pair_penalty'], existing['unknown_to_near_penalty_ratio'])
    if dedup != [row[0] for row in replay]:
        raise ValueError('Existing deduplicated shortlist could not be reproduced')
    bases['deduplicated_round_robin'] = dedup

    rows, membership = [], []
    for strategy, base in bases.items():
        base_set = set(base)
        base_count = edge_count(reliable, base)
        base_means = scores[base].mean(axis=0)
        for budget, rec in enumerate(search_repairs(base, scores, reliable, close, TOLERANCES)):
            neg_count, changes, near_count, out_idx, in_idx = rec['key']
            result = sorted(base_set.difference(out_idx).union(in_idx))
            means = scores[result].mean(axis=0)
            expected = sum(comb(len(base), n) * comb(len(ids) - len(base), n) for n in range(budget + 1))
            if (rec['examined'] != expected or len(result) != BUDGET
                    or edge_count(reliable, result) != -neg_count or edge_count(close, result) != near_count
                    or np.any(means < base_means - TOLERANCES - 1e-12)):
                raise ValueError(f'Winner failed independent recount: {strategy}, budget {budget}')
            rows.append({
                'starting_list': strategy, 'max_replacements': budget, 'replacements': changes,
                'examined_sets': expected, 'feasible_sets': rec['feasible'],
                'reliable_pairs': -neg_count, 'possible_pairs': comb(len(base), 2),
                'coverage': -neg_count / comb(len(base), 2), 'net_gain_pairs': -neg_count - base_count,
                'close_pairs_q10': near_count, **dict(zip(METRICS, means)),
                'removed_ids': ','.join(ids[k] for k in out_idx), 'added_ids': ','.join(ids[k] for k in in_idx),
            })
            membership.extend({'starting_list': strategy, 'max_replacements': budget,
                               'sequence_id': ids[k], 'retained_from_start': k in base_set} for k in result)
    return rows, membership


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True, help='New output directory')
    args = parser.parse_args()
    rows, membership = run()
    args.output.mkdir(parents=True, exist_ok=False)
    write_tsv(args.output / 'comparison.tsv', rows)
    write_tsv(args.output / 'members.tsv', membership)


if __name__ == '__main__':
    main()
