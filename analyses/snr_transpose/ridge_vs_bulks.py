'''
Is "2 pseudobulks beat 1" implicit regularisation?

Hypothesis: one pseudobulk per perturbation is the pure instrumental
variables estimator, but with ~100 samples for ~100 genes the inversion is
badly conditioned. With 2 bulks, the noise left in the bulks acts as a mild
ridge penalty, which stabilises the inversion. If so, lsco on 1 bulk plus an
explicit ridge penalty should match or beat lsco on 2 bulks.

Ridge lsco, in genesnake's lsco convention (genes x samples, output
transposed):
    A_hat = -P Y^T (Y Y^T + lambda I)^-1,   network = A_hat^T
with lambda = c * trace(Y Y^T) / n_genes, so c is relative to the mean
eigenvalue. c = 0 is plain lsco (checked against the pipeline's lsco).

Runs on 1 and 2 bulks per perturbation, so that ridge on 2 bulks is also
covered. Benchmarked with the pipeline's own benchmark function.

Usage: python ridge_vs_bulks.py <output_path>
'''
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import anton_util
from grn_code.functions import benchmark_method_against_reference

C_GRID = np.concatenate([[0.0], np.logspace(-6, 1, 15)])
PSEUDO_BULKS = ['1', '2']
MIN_SNR = 0.1


def ridge_lsco(Y, P, c):
    Yg = Y.to_numpy(dtype = float).T  # genes x samples
    Pg = P.to_numpy(dtype = float).T
    gram = Yg @ Yg.T
    if c == 0:
        a_hat = -Pg @ np.linalg.pinv(Yg)
    else:
        lam = c * np.trace(gram) / gram.shape[0]
        a_hat = -np.linalg.solve(gram + lam * np.eye(gram.shape[0]), Yg @ Pg.T).T
    return pd.DataFrame(a_hat.T, index = Y.columns, columns = Y.columns)


def main(output_path):
    simulated_dir = Path(output_path) / 'simulated'
    refs = anton_util.unpickle_object(simulated_dir / 'reference_networks.pkl')
    refs = {r['meta']['dataset_parameters']['simulation_id']: r['data']
            for r in refs}
    anton_util.log_timestamp('loading preprocessed data...')
    datasets = anton_util.unpickle_object(simulated_dir / 'preprocessed_data.pkl')
    datasets = [
            d for d in datasets
            if str(d['meta']['pseudo_bulk']) in PSEUDO_BULKS
            and d['meta']['dataset_parameters']['snr'] >= MIN_SNR
            ]
    anton_util.log_timestamp(f'{len(datasets)} datasets')

    rows = []
    for ii, d in enumerate(datasets):
        m = d['meta']
        dp = m['dataset_parameters']
        ref = refs[dp['simulation_id']]
        for c in C_GRID:
            net = ridge_lsco(d['Y'], d['P'], c)
            stats = benchmark_method_against_reference(
                    method = f'ridge_lsco_{c:g}',
                    estimated_network = net,
                    reference_network = ref,
                    )
            rows.append({
                    'simulation_id': dp['simulation_id'],
                    'snr': dp['snr'],
                    'dispersion': dp['dispersion'],
                    'replicate': dp['replicate'],
                    'transform 2': m['transform 2'],
                    'pseudo_bulk': str(m['pseudo_bulk']),
                    'n_samples': d['Y'].shape[0],
                    'n_genes': d['Y'].shape[1],
                    'c': c,
                    'AUROC': stats['AUROC'],
                    'AUPR gain': stats['AUPR'] - stats['ERMA'],
                    })
        if ii % 20 == 0:
            anton_util.log_timestamp(f'dataset {ii} / {len(datasets)}')

    table = pd.DataFrame(rows)
    out_dir = Path(output_path) / 'transpose_analysis'
    out_dir.mkdir(parents = True, exist_ok = True)
    table.to_csv(out_dir / 'ridge_vs_bulks_table.csv', index = False)
    anton_util.log_timestamp(f'written to {out_dir}')


if __name__ == '__main__':
    main(sys.argv[1])
