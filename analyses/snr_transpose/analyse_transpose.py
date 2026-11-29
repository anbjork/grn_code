'''
Does lsco collapse onto the knockdown response R at low SNR?

Per dataset (simulation x preprocessing), on off-diagonal entries:
  - AUROC and AUPR gain of lsco, lsco.T and R (from the pipeline benchmarks)
  - Spearman correlation of |lsco.T| and |lsco| with |R|, over all entries
    and within each target column (insensitive to per-gene scaling)

R is mean_difference: mean expression of gene k in cells where gene j is
knocked down, minus the mean of k over all cells where k is not perturbed,
[regulators x targets]. It is computed from the same preprocessed data that
lsco sees. mean_difference_controls_only (control mean as baseline) is the
same in single cells, but breaks under pseudobulking, where all control
cells are summed into one bulk far larger than the others.

The hypothesis predicts that, as SNR rises, corr(|lsco.T|, |R|) falls and
lsco overtakes lsco.T in AUROC, at about the same SNR.

Usage: python analyse_transpose.py [output_path]
'''
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

import anton_util

R_METHOD = 'mean_difference'
METHODS = ['lsco', 'lsco.T', R_METHOD]
LABELS = {'lsco': 'lsco', 'lsco.T': 'lsco.T', R_METHOD: 'R (mean difference)'}
# Categorical slots 1-3, fixed order
COLORS = {'lsco': '#2a78d6', 'lsco.T': '#eb6834', R_METHOD: '#1baf7a'}
PREPROCESSING = ['cell normalised', 'read normalised', 'transform 2', 'pseudo_bulk',
        'control']
METRICS = ['AUROC', 'AUPR gain']


def _pb_order(pb):
    return -1 if pb == 'False' else int(pb)


def abs_offdiag(network):
    a = np.abs(np.asarray(network, dtype = float))
    return a[~np.eye(a.shape[0], dtype = bool)]


def within_column_rho(network, R):
    '''
    Mean over target columns of the Spearman correlation of |network| with
    |R|, off-diagonal. Insensitive to per-target scaling: in the noisy limit
    lsco.T is about R with each target column divided by that gene's noise
    variance, which a global rank correlation penalises without z-scores.
    '''
    a = np.abs(np.asarray(network, dtype = float))
    r = np.abs(np.asarray(R, dtype = float))
    rhos = []
    for jj in range(a.shape[1]):
        keep = np.arange(a.shape[0]) != jj
        x, y = a[keep, jj], r[keep, jj]
        if np.std(x) > 0 and np.std(y) > 0:
            rhos.append(spearmanr(x, y)[0])
    return np.nanmean(rhos) if rhos else np.nan


def build_table(simulated_dir):
    inferences = anton_util.unpickle_object(simulated_dir / 'inferences.pkl')
    benchmarks = anton_util.unpickle_object(simulated_dir / 'benchmarks.pkl')

    # AUPR gain as in compile_results_simulated: AUPR - ERMA
    scores = {}
    for b in benchmarks:
        m = b['meta']
        if m['method'] in METHODS:
            scores[(m['dataset id'], m['method'])] = {
                    'AUROC': b['data']['AUROC'],
                    'AUPR gain': b['data']['AUPR'] - b['data']['ERMA'],
                    }

    by_dataset = {}
    for inf in inferences:
        m = inf['meta']
        if m['method'] in METHODS:
            d = by_dataset.setdefault(m['dataset id'], {'meta': m})
            d[m['method']] = inf['estimated_network']

    rows = []
    for dataset_id, d in by_dataset.items():
        if not all(k in d for k in METHODS):
            continue
        meta = d['meta']
        R = d[R_METHOD]
        genes = R.index
        nets = {k: d[k].loc[genes, genes] for k in METHODS}
        r = abs_offdiag(nets[R_METHOD])
        row = {
                'dataset id': dataset_id,
                'snr': meta['dataset_parameters']['snr'],
                'dispersion': meta['dataset_parameters']['dispersion'],
                'data_case': meta['dataset_parameters']['data_case'],
                'replicate': meta['dataset_parameters']['replicate'],
                'cell normalised': str(meta['cell normalised']),
                'read normalised': str(meta['read normalised']),
                'transform 2': meta['transform 2'],
                'pseudo_bulk': str(meta['pseudo_bulk']),
                'control': str(meta.get('control_delta', False)),
                'rho lsco.T vs R': spearmanr(abs_offdiag(nets['lsco.T']), r)[0],
                'rho lsco vs R': spearmanr(abs_offdiag(nets['lsco']), r)[0],
                'col rho lsco.T vs R': within_column_rho(nets['lsco.T'], nets[R_METHOD]),
                'col rho lsco vs R': within_column_rho(nets['lsco'], nets[R_METHOD]),
                }
        for k in METHODS:
            sc = scores.get((dataset_id, k), {})
            for metric in METRICS:
                row[f'{metric} {k}'] = sc.get(metric, np.nan)
        rows.append(row)
    return pd.DataFrame(rows).sort_values(
            ['dispersion'] + PREPROCESSING + ['snr', 'replicate'])


def _panel(ax, df, columns, labels, colors):
    for col, label, color in zip(columns, labels, colors):
        ax.scatter(df['snr'], df[col], s = 10, color = color, alpha = 0.35,
                   linewidths = 0)
        mean = df.groupby('snr')[col].mean()
        ax.plot(mean.index, mean.values, color = color, lw = 2, label = label,
                marker = 'o', ms = 4)
    ax.set_xscale('log')
    ax.grid(True, color = '#e4e3dd', lw = 0.8)
    ax.set_axisbelow(True)
    for s in ['top', 'right']:
        ax.spines[s].set_visible(False)


def plot(table, out_dir):
    """One figure per dispersion, normalisation and transform 2 setting, one column per pseudobulk level."""
    out_dir.mkdir(parents = True, exist_ok = True)
    for (disp, cn, rn, t2, ctl), dft in table.groupby(['dispersion', 'cell normalised', 'read normalised', 'transform 2', 'control']):
        pbs = sorted(dft['pseudo_bulk'].unique(), key = _pb_order)
        fig, axes = plt.subplots(
                3, len(pbs), figsize = (3.2 * len(pbs), 9.6),
                sharex = True, sharey = 'row', squeeze = False)
        for jj, pb in enumerate(pbs):
            df = dft[dft['pseudo_bulk'] == pb]
            for ii, metric in enumerate(METRICS):
                _panel(axes[ii, jj], df,
                       [f'{metric} {k}' for k in METHODS],
                       [LABELS[k] for k in METHODS],
                       [COLORS[k] for k in METHODS])
            axes[0, jj].axhline(0.5, color = '#8a8980', lw = 1, ls = '--')
            axes[1, jj].axhline(0, color = '#8a8980', lw = 1, ls = '--')
            _panel(axes[2, jj], df,
                   ['col rho lsco.T vs R', 'col rho lsco vs R'],
                   ['lsco.T', 'lsco'],
                   [COLORS['lsco.T'], COLORS['lsco']])
            pb_label = ('single cells' if pb == 'False'
                        else f'{pb} pseudobulk(s) per perturbation')
            axes[0, jj].set_title(pb_label, fontsize = 10)
            axes[2, jj].set_xlabel('SNR')
        axes[0, 0].set_ylabel('AUROC vs reference')
        axes[1, 0].set_ylabel('AUPR gain vs reference')
        axes[2, 0].set_ylabel('Spearman |network| vs |R|,\nwithin target columns')
        axes[0, 0].legend(frameon = False, fontsize = 8)
        axes[2, 0].legend(frameon = False, fontsize = 8)
        fig.suptitle(f'dispersion {disp:g} | cell normalised: {cn} | read normalised: {rn} | transform 2: {t2}', fontsize = 12)
        fig.tight_layout()
        fig.savefig(out_dir / f'snr_transpose__dispersion_{disp:g}__cn_{cn}__rn_{rn}__{t2}__control_{ctl}.png', dpi = 200)
        plt.close(fig)


def main(output_path = None):
    if output_path is None:
        from local_imports import output_path
    output_path = Path(output_path)
    simulated_dir = output_path / 'simulated'
    table = build_table(simulated_dir)
    out_dir = output_path / 'transpose_analysis'
    out_dir.mkdir(parents = True, exist_ok = True)
    table.to_csv(out_dir / 'snr_transpose_table.csv', index = False)
    plot(table, out_dir)

    summary = table.groupby(
            ['dispersion'] + PREPROCESSING + ['snr']).mean(numeric_only = True)
    summary = summary.drop(columns = ['replicate'])
    with pd.option_context('display.width', 200, 'display.max_columns', 20):
        print(summary.round(3))
    summary.to_csv(out_dir / 'snr_transpose_summary.csv')
    anton_util.log_timestamp(f'transpose analysis written to {out_dir}')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else None)
