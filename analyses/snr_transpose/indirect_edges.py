'''
What kind of false positives does each method make?

Inversion (lsco on pseudobulks) should remove indirect effects, while the
knockdown response R (mean_difference) and lsco.T in single cells, which
approximates R, should rank indirect targets highly.

For each dataset and method, take the top k off-diagonal edges, with k the
number of true edges among the benchmarked genes, and sort the false
positives into (first matching class wins):
  - reversed:       the true edge exists in the other direction
  - indirect:       a two-step path regulator -> m -> target exists
  - indirect 3+:    the target is reachable from the regulator, but only
                    through three or more steps
  - shared parent:  some gene regulates both
  - other
Paths are found in the full reference network, so intermediate genes that
were filtered out in preprocessing still count. The same classes are also
computed for all non-edges, as the base rate a random ranking would give.

Reference orientation: [regulators x targets], compared without transposing,
as in benchmark_method_against_reference.

Usage: python indirect_edges.py <output_path> [<output_path> ...]
'''
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import anton_util

methods = ['lsco', 'lsco.T', 'mean_difference']
classes = ['reversed', 'indirect', 'indirect 3+', 'shared parent', 'other']


def classify(ref_full, genes):
    '''Class label for every ordered gene pair, as an array of strings.'''
    B = ref_full.astype(bool).to_numpy().copy()
    np.fill_diagonal(B, False)
    Bi = B.astype(int)
    two_step = (Bi @ Bi) > 0
    shared = (Bi.T @ Bi) > 0
    # Transitive closure: reachable through any number of steps
    reach = B.copy()
    while True:
        new = reach | ((reach.astype(int) @ Bi) > 0)
        if (new == reach).all():
            break
        reach = new
    idx = ref_full.index.get_indexer(genes)
    sub = np.ix_(idx, idx)
    direct, rev = B[sub], B.T[sub]
    labels = np.full(direct.shape, 'other', dtype = object)
    labels[shared[sub]] = 'shared parent'
    labels[reach[sub]] = 'indirect 3+'
    labels[two_step[sub]] = 'indirect'
    labels[rev] = 'reversed'
    labels[direct] = 'true'
    np.fill_diagonal(labels, 'diagonal')
    return labels


def main(output_paths):
    rows = []
    for output_path in output_paths:
        simulated_dir = Path(output_path) / 'simulated'
        refs = anton_util.unpickle_object(simulated_dir / 'reference_networks.pkl')
        refs = {r['meta']['dataset_parameters']['simulation_id']: r['data']
                for r in refs}
        inferences = anton_util.unpickle_object(simulated_dir / 'inferences.pkl')
        label_cache = {}
        for inf in inferences:
            m = inf['meta']
            if m['method'] not in methods:
                continue
            dp = m['dataset_parameters']
            est = inf['estimated_network']
            genes = [g for g in est.index if g in refs[dp['simulation_id']].index]
            key = (dp['simulation_id'], tuple(genes))
            if key not in label_cache:
                label_cache[key] = classify(refs[dp['simulation_id']], genes)
            labels = label_cache[key]
            scores = np.abs(est.loc[genes, genes].to_numpy(dtype = float))
            offdiag = labels != 'diagonal'
            flat_labels, flat_scores = labels[offdiag], scores[offdiag]
            k = int((flat_labels == 'true').sum())
            top = flat_labels[np.argsort(-flat_scores, kind = 'stable')[:k]]
            fps = top[top != 'true']
            non_edges = flat_labels[flat_labels != 'true']
            row = {
                    'run': Path(output_path).name,
                    'method': m['method'],
                    'snr': dp['snr'],
                    'dispersion': dp['dispersion'],
                    'replicate': dp['replicate'],
                    'transform 2': m['transform 2'],
                    'pseudo_bulk': str(m['pseudo_bulk']),
                    'k': k,
                    'precision at k': 1 - len(fps) / max(k, 1),
                    }
            for c in classes:
                row[f'FP share {c}'] = (fps == c).mean() if len(fps) else np.nan
                row[f'base share {c}'] = (non_edges == c).mean()
            rows.append(row)
    table = pd.DataFrame(rows)
    out_dir = Path(output_paths[0]) / 'transpose_analysis'
    out_dir.mkdir(parents = True, exist_ok = True)
    table.to_csv(out_dir / 'indirect_edges_table.csv', index = False)
    return table


if __name__ == '__main__':
    table = main(sys.argv[1:])
    cols = ['precision at k'] + [f'FP share {c}' for c in classes]
    base = [f'base share {c}' for c in classes]
    sel = table[(table['snr'] >= 1) & (table['transform 2'] == 'none')
                & table['pseudo_bulk'].isin(['False', '2'])]
    with pd.option_context('display.width', 200, 'display.max_columns', 20):
        print(sel.groupby(['pseudo_bulk', 'method'])[cols].mean().round(3))
        print('base rates among all non-edges:')
        print(sel[base].mean().round(3))
