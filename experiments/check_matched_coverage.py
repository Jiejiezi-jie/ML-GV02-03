#!/usr/bin/env python3
"""Compute exact mean Top-20 pair coverage conditional on novelty and length bins."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
from io import BytesIO
from itertools import combinations_with_replacement
import json
from math import comb
from pathlib import Path

import numpy as np

from run_exploration import K, RELEASE, STRATEGIES, checked, indexed, tsv


def exact_matched_mean(resolved, bins, chosen):
    """Each bin supplies its observed count by uniform sampling without replacement."""
    counts = Counter(bins[chosen])
    members = {key: np.flatnonzero(bins == key) for key in counts}
    expected_pairs = Fraction()
    for a, b in combinations_with_replacement(sorted(counts), 2):
        left, right = members[a], members[b]
        block = resolved[np.ix_(left, right)]
        if a == b:
            if counts[a] < 2:
                continue
            sampled = comb(counts[a], 2)
            possible = comb(len(left), 2)
            reliable = np.count_nonzero(np.triu(block, 1))
        else:
            sampled = counts[a] * counts[b]
            possible = len(left) * len(right)
            reliable = np.count_nonzero(block)
        expected_pairs += Fraction(reliable * sampled, possible)
    return expected_pairs / comb(len(chosen), 2)


def run(output):
    hashes = json.loads((RELEASE / 'manifest.json').read_bytes())['output_sha256']

    def read(name):
        return checked((RELEASE / name).read_bytes(), hashes[name], name)

    ids = json.loads(read('ranking_distance_ids.json'))
    positions = {key: i for i, key in enumerate(ids)}
    pool = indexed(tsv(read('ranking_pool_scores.tsv')))
    if len(positions) != len(ids) or set(pool) != set(ids):
        raise ValueError('Ranking scores and distance IDs do not match')
    resolved = np.isfinite(np.load(BytesIO(read('ranking_distance.npy')), allow_pickle=False))
    if resolved.shape != (len(ids), len(ids)) or not np.array_equal(resolved, resolved.T):
        raise ValueError('Invalid pair coverage matrix')

    novelty = [float(pool[key]['novelty_score']) for key in ids]
    length = [int(pool[key]['length']) for key in ids]
    novelty_bins = np.searchsorted(np.quantile(novelty, np.arange(1, 5) / 5), novelty, side='right')
    length_bins = np.searchsorted(np.quantile(length, [1 / 3, 2 / 3]), length, side='right')
    bins = 3 * novelty_bins + length_bins
    uniform = Fraction(np.count_nonzero(np.triu(resolved, 1)), comb(len(ids), 2))
    rows = []
    for strategy in STRATEGIES:
        chosen = [positions[r['sequence_id']] for r in tsv(read(f'{strategy}_top20.tsv'))]
        if len(chosen) != K or len(set(chosen)) != K:
            raise ValueError(f'Expected {K} distinct members for {strategy}')
        reliable = np.count_nonzero(np.triu(resolved[np.ix_(chosen, chosen)], 1))
        observed = Fraction(reliable, comb(K, 2))
        matched = exact_matched_mean(resolved, bins, chosen)
        rows.append({
            'strategy': strategy, 'reliable_pairs': reliable, 'total_pairs': comb(K, 2),
            'observed_coverage': float(observed), 'uniform_exact_mean': float(uniform),
            'matched_exact_mean': float(matched), 'matched_minus_uniform_pp': float(100 * (matched - uniform)),
            'observed_minus_matched_pp': float(100 * (observed - matched)),
        })
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open('x', encoding='utf-8', newline='') as target:
        writer = csv.DictWriter(target, fieldnames=rows[0], delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True, help='New destination TSV file')
    run(parser.parse_args().output)
