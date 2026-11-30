#!/usr/bin/env python3
"""Compare round-robin redundancy penalties on the frozen GV02-03 release."""

from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
RELEASE = ROOT / 'results/gv02_03_v2/d_evaluation_member_a_v1'
METRICS = ('constraint_score', 'conservation_score', 'novelty_score', 'uniqueness_score')
PENALTIES = (0.005, 0.01, 0.025, 0.05, 0.10, 0.20)
UNKNOWN_RATIOS = (0.0, 0.25)
QUANTILES = (0.05, 0.10, 0.15)
QUALITY_TOLERANCE = 0.01
BUDGET = 20
INPUT_NAMES = (
    'ranking_pool_scores.tsv', 'ranking_distance_ids.json', 'ranking_distance.npy',
    'dimension_round_robin_top20.tsv', 'weighted_sum_top20.tsv', 'pareto_top20.tsv',
)


def read_tsv(path):
    with path.open(encoding='utf-8', newline='') as source:
        return list(csv.DictReader(source, delimiter='\t'))


def write_tsv(path, rows):
    with path.open('w', encoding='utf-8', newline='') as target:
        writer = csv.DictWriter(target, fieldnames=rows[0], delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def select(scores, ids, close_pairs, unknown_pairs, penalty, unknown_ratio):
    available = set(range(len(ids)))
    near_counts = np.zeros(len(ids), dtype=int)
    unknown_counts = np.zeros(len(ids), dtype=int)
    picks = []
    for pick in range(BUDGET):
        metric = pick % len(METRICS)
        penalties = penalty * (near_counts + unknown_ratio * unknown_counts)
        adjusted = scores[:, metric] - penalties
        winner = min(available, key=lambda candidate: (-adjusted[candidate], ids[candidate]))
        picks.append((winner, metric, int(near_counts[winner]), int(unknown_counts[winner]),
                      float(adjusted[winner])))
        available.remove(winner)
        near_counts += close_pairs[:, winner]
        unknown_counts += unknown_pairs[:, winner]
    return picks


def summarize(positions, scores, distances, cutoffs):
    pairs = distances[np.ix_(positions, positions)][np.triu_indices(BUDGET, 1)]
    reliable = pairs[np.isfinite(pairs)]
    unknown_count = int(len(pairs) - len(reliable))
    close_counts = {
        f'close_pairs_q{int(100 * q):02d}': int(np.count_nonzero(reliable <= cutoff))
        for q, cutoff in cutoffs.items()
    }
    averages = dict(zip(METRICS, scores[positions].mean(axis=0).tolist()))
    return {
        **close_counts,
        'reliable_pairs': int(len(reliable)),
        'unknown_pairs': unknown_count,
        'pair_coverage': float(len(reliable) / len(pairs)),
        'possible_close_pairs_upper_bound_q10': close_counts['close_pairs_q10'] + unknown_count,
        'mean_observed_distance': float(reliable.mean()),
        'mean_distance_lower_bound': float(reliable.sum() / len(pairs)),
        'mean_distance_upper_bound': float((reliable.sum() + unknown_count) / len(pairs)),
        **averages,
        'four_metric_mean': sum(averages.values()) / len(averages),
    }


def compare(baseline, record, base_picks, picks, penalty, unknown_ratio):
    overlap = len({row[0] for row in base_picks} & {row[0] for row in picks})
    worst_quality_change = min(record[name] - baseline[name] for name in METRICS)
    passes = (worst_quality_change >= -QUALITY_TOLERANCE - 1e-12
              and record['reliable_pairs'] >= baseline['reliable_pairs'])
    return {
        'near_pair_penalty': penalty,
        'unknown_to_near_penalty_ratio': unknown_ratio,
        **record,
        'retained_baseline_members': overlap,
        'worst_metric_change': worst_quality_change,
        'passes_quality_and_coverage_checks': passes,
    }


def write_plot(path, baseline, chosen, cutoff):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    fonts = {entry.name for entry in font_manager.fontManager.ttflist}
    font = next((name for name in ('Microsoft YaHei', 'Noto Sans CJK SC', 'SimHei')
                 if name in fonts), None)
    if font:
        plt.rcParams['font.family'] = font
        title = '分维度轮转加去冗余后的 Top-20'
        count_title = f'相近配对数（距离 ≤ {cutoff:.4f}）'
        quality_title = '四项平均分的变化'
        names = ('约束', '保守性', '新颖性', '独特性')
        groups = ('原轮转', '去冗余轮转')
        caption = '可靠配对覆盖率 {:.2%} → {:.2%}　｜　保留原名单 {} / 20 条'
    else:
        title = 'Reducing redundancy in the round-robin Top 20'
        count_title = f'Close pairs (distance ≤ {cutoff:.4f})'
        quality_title = 'Change in mean scores'
        names = ('Constraint', 'Conservation', 'Novelty', 'Uniqueness')
        groups = ('Original', 'Reranked')
        caption = 'Pair coverage {:.2%} → {:.2%}  |  {} / 20 original members retained'
    plt.rcParams['axes.unicode_minus'] = False

    fig, (left, right) = plt.subplots(1, 2, figsize=(9.6, 4.3), width_ratios=(0.8, 1.2))
    fig.patch.set_facecolor('#ffffff')
    fig.suptitle(title, x=0.08, y=0.95, ha='left', fontsize=19, weight='bold', color='#142536')
    counts = [baseline['close_pairs_q10'], chosen['close_pairs_q10']]
    bars = left.bar(groups, counts, width=0.51, color=['#8f9ca9', '#156f72'])
    left.bar_label(bars, padding=5, fontsize=13, color='#142536')
    left.set_title(count_title, loc='left', fontsize=13, pad=9)
    left.set_ylim(0, max(counts) + 2.0)
    left.set_yticks(range(0, max(counts) + 1, 2))
    left.grid(axis='y', color='#e4e9ed', linewidth=0.8)
    left.set_axisbelow(True)

    changes = [chosen[name] - baseline[name] for name in METRICS]
    positions = np.arange(len(METRICS))
    right.barh(positions, changes, height=0.52,
               color=['#156f72' if value >= 0 else '#a45c35' for value in changes])
    right.axvline(0, color='#465762', linewidth=0.8)
    right.set_yticks(positions, names)
    right.invert_yaxis()
    right.set_xlim(min(0, min(changes)) - 0.012, max(0, max(changes)) + 0.013)
    right.set_title(quality_title, loc='left', fontsize=13, pad=9)
    for pos, change in zip(positions, changes):
        label = '0.0000' if abs(change) < 0.00005 else f'{change:+.4f}'
        right.annotate(label, (change, pos), xytext=(4 if change >= 0 else -4, 0),
                       textcoords='offset points', va='center',
                       ha='left' if change >= 0 else 'right', color='#142536', fontsize=10)

    for axis in (left, right):
        axis.spines[:].set_visible(False)
        axis.tick_params(axis='both', length=0, labelcolor='#465762')
    fig.text(0.08, 0.060, caption.format(baseline['pair_coverage'], chosen['pair_coverage'],
                                        chosen['retained_baseline_members']),
             fontsize=10.5, color='#465762')
    fig.subplots_adjust(left=0.08, bottom=0.17, right=0.95, top=0.76, wspace=0.62)
    fig.savefig(path, dpi=175)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description='Test redundancy penalties with the published GV02-03 ranking pool.')
    parser.add_argument('--source', type=Path, default=RELEASE, help='Published evaluation directory')
    parser.add_argument('--output', type=Path, required=True, help='A new directory for run outputs')
    parser.add_argument('--plot', action='store_true', help='Also write a chart using Matplotlib')
    args = parser.parse_args()
    root = args.source
    manifest_bytes = (root / 'manifest.json').read_bytes()
    expected_hashes = json.loads(manifest_bytes)['output_sha256']
    input_hashes = {name: sha256((root / name).read_bytes()).hexdigest() for name in INPUT_NAMES}
    for name, digest in input_hashes.items():
        if digest != expected_hashes.get(name):
            raise ValueError(f'Published evaluation SHA-256 mismatch: {name}')

    pool_rows = read_tsv(root / INPUT_NAMES[0])
    pool = {row['sequence_id']: row for row in pool_rows}
    ids = json.loads((root / INPUT_NAMES[1]).read_text(encoding='utf-8'))
    distances = np.load(root / INPUT_NAMES[2], allow_pickle=False)
    if (len(ids) != 114 or len(set(ids)) != len(ids) or len(pool_rows) != len(ids) or set(ids) != set(pool)
            or distances.shape != (len(ids), len(ids))
            or not np.allclose(distances, distances.T, equal_nan=True)):
        raise ValueError('The expected frozen ranking pool and distance matrix do not agree')
    scores = np.array([[float(pool[identifier][key]) for key in METRICS] for identifier in ids])
    if not np.logical_and(0 <= scores, scores <= 1).all():
        raise ValueError('Expected four finite scores in [0, 1] for every eligible candidate')
    upper = distances[np.triu_indices(len(ids), 1)]
    resolved = upper[np.isfinite(upper)]
    cutoffs = {q: float(np.quantile(resolved, q)) for q in QUANTILES}
    unknown = ~np.isfinite(distances)
    close = np.isfinite(distances) & (distances <= cutoffs[0.10])
    np.fill_diagonal(close, False)
    base_picks = select(scores, ids, close, unknown, 0, 0)
    published = read_tsv(root / INPUT_NAMES[3])
    if [(ids[i], METRICS[m]) for i, m, *_ in base_picks] != [
        (row['sequence_id'], row['selected_by_metric']) for row in published
    ]:
        raise ValueError('Zero-penalty round robin did not reproduce the published ranking')
    base_stats = summarize([pick[0] for pick in base_picks], scores, distances, cutoffs)
    grid = [compare(base_stats, base_stats, base_picks, base_picks, 0, 0)]
    feasible = []
    for penalty in PENALTIES:
        for ratio in UNKNOWN_RATIOS:
            picks = select(scores, ids, close, unknown, penalty, ratio)
            stats = summarize([pick[0] for pick in picks], scores, distances, cutoffs)
            result = compare(base_stats, stats, base_picks, picks, penalty, ratio)
            grid.append(result)
            if (result['passes_quality_and_coverage_checks']
                    and result['close_pairs_q10'] < base_stats['close_pairs_q10']):
                feasible.append((result, picks))
    chosen, chosen_picks = min(feasible, key=lambda item: (item[0]['close_pairs_q10'],
                               item[0]['near_pair_penalty'], item[0]['unknown_to_near_penalty_ratio']),
                               default=(grid[0], base_picks))

    def members(picks):
        return [ids[pick[0]] for pick in picks]

    baseline_members = set(members(base_picks))
    chosen_members = set(members(chosen_picks))
    id_positions = {identifier: index for index, identifier in enumerate(ids)}
    context = {}
    for strategy in ('weighted_sum', 'pareto'):
        selections = read_tsv(root / f'{strategy}_top20.tsv')
        positions = [id_positions[row['sequence_id']] for row in selections]
        if len(positions) != BUDGET or len(set(positions)) != BUDGET:
            raise ValueError(f'The published {strategy} list does not contain 20 distinct candidates')
        context[strategy] = summarize(positions, scores, distances, cutoffs)

    summary = {
        'pool_size': len(ids), 'budget': BUDGET, 'distance_cutoff_by_quantile': cutoffs,
        'quality_tolerance_per_metric': QUALITY_TOLERANCE,
        'requires_no_reduction_in_reliable_pairs': True,
        'baseline_reproduces_published_order_and_metric_assignments': True,
        'selection_rule': 'Fewest Q10 close pairs among feasible improvements, then smallest near penalty, then smallest unknown ratio.',
        'baseline': grid[0], 'chosen': chosen, 'contextual_top20': context,
        'entered': sorted(chosen_members - baseline_members),
        'exited': sorted(baseline_members - chosen_members),
        'grid_variants_meeting_checks_and_improving_q10': len(feasible),
        'input_sha256': {'manifest.json': sha256(manifest_bytes).hexdigest(), **input_hashes},
    }
    out = args.output
    out.mkdir(parents=True, exist_ok=False)
    (out / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf-8', newline='\n')
    write_tsv(out / 'penalty_grid.tsv', grid)
    write_tsv(out / 'top20.tsv', [
        {'rank': rank, 'sequence_id': ids[i], 'selected_by_metric': METRICS[m],
         'retained_from_baseline': ids[i] in baseline_members,
         **{key: float(scores[i, j]) for j, key in enumerate(METRICS)},
         'known_near_pairs_to_preceding_members': near,
         'unknown_pairs_to_preceding_members': missing, 'adjusted_turn_score': adjusted}
        for rank, (i, m, near, missing, adjusted) in enumerate(chosen_picks, 1)
    ])
    if args.plot:
        write_plot(out / 'comparison.png', grid[0], chosen, cutoffs[0.10])
    print(json.dumps({key: value for key, value in summary.items() if key != 'input_sha256'}, indent=2))


if __name__ == '__main__':
    main()
