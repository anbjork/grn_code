'''
Train and test prediction errors along the LASSO regularisation paths saved
by lasso_T_cv_path, next to how well the network at each alpha matches the
reference network.

Errors are relative MSE: MSE / variance of the target, averaged over the
regressions (one per perturbed gene). 1 means no better than predicting the
mean, so the empty network sits at 1.

Network structure is evaluated on off diagonal edges only, as in the
benchmarking (genesnake excludes the diagonal).
'''
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
import anton_util

from local_imports import output_path, lasso_paths_dir


ROW_COL = 'transform 2'
PANEL_COL = 'data_case'


def load_reference_networks():
    for p in [output_path / 'simulated' / 'reference_networks.pkl',
              output_path / 'in_pipeline' / 'reference_networks.pkl']:
        if p.exists():
            refs = anton_util.unpickle_object(p)
            return {
                frozenset(r['meta']['dataset_parameters'].items()): r['data']
                for r in refs
                }
    raise FileNotFoundError('No reference_networks.pkl found')


def path_table(record, reference):
    '''One row per alpha for one saved regularisation path'''
    genes = record['genes']
    n = len(genes)
    offdiag = ~np.eye(n, dtype = bool)
    ref = (reference.loc[genes, genes].to_numpy() != 0)[offdiag]
    nonzero = record['coefs'][:, offdiag] != 0  # [alphas x edges]

    tp = (nonzero & ref).sum(axis = 1)
    n_est = nonzero.sum(axis = 1)
    n_ref = ref.sum()
    with np.errstate(invalid = 'ignore', divide = 'ignore'):
        precision = np.where(n_est > 0, tp / n_est, np.nan)
        recall = tp / n_ref
        f1 = np.where(tp > 0, 2 * tp / (n_est + n_ref), 0.0)

    train = (record['train_mse'] / record['train_var']).mean(axis = 1)
    test = (record['test_mse'] / record['test_var']).mean(axis = 1)

    meta = record['meta']
    alphas = record['alphas']
    df = pd.DataFrame({
        'alpha': alphas,
        'alpha_rel': alphas / alphas[0],
        'path_index': np.arange(len(alphas)),
        'edges_per_gene': n_est / n,
        'true_edges_per_gene': n_ref / n,
        'precision': precision,
        'recall': recall,
        'F1': f1,
        'train_rel_mse': train,
        'test_rel_mse': test,
        })
    df['selected'] = df['path_index'] == record['selected_index']
    df['dataset id'] = meta['dataset id']
    df[PANEL_COL] = meta['dataset_parameters'][PANEL_COL]
    df['replicate'] = meta['dataset_parameters']['replicate']
    df[ROW_COL] = meta[ROW_COL]
    df['n_genes'] = n
    return df


def load_paths():
    references = load_reference_networks()
    files = sorted(Path(lasso_paths_dir).glob('*.pkl'))
    anton_util.log_timestamp(f'{len(files)} regularisation paths')
    tables = []
    for f in files:
        record = anton_util.unpickle_object(f)
        key = frozenset(record['meta']['dataset_parameters'].items())
        tables.append(path_table(record, references[key]))
    return pd.concat(tables, ignore_index = True)


def add_derived(df):
    g = df.groupby('dataset id')
    df['test_min'] = g['test_rel_mse'].transform('min')
    df['train_min'] = g['train_rel_mse'].transform('min')
    # Excess over each curve's own minimum, relative to that minimum
    df['test_excess'] = df['test_rel_mse'] / df['test_min'] - 1
    df['train_excess'] = df['train_rel_mse'] / df['train_min'] - 1
    df['test_minus_train'] = df['test_rel_mse'] - df['train_rel_mse']
    return df


def panel_grid(df, title):
    rows = sorted(df[ROW_COL].unique())
    panels = list(dict.fromkeys(df[PANEL_COL]))  # config order
    fig, axes = plt.subplots(
            len(rows), len(panels),
            figsize = (4.2 * len(panels), 3.6 * len(rows)),
            squeeze = False, sharex = True)
    fig.suptitle(title, fontsize = 12, fontweight = 'bold')
    for r, row in enumerate(rows):
        for c, panel in enumerate(panels):
            ax = axes[r, c]
            ax.set_title(f'{panel}\n{ROW_COL}: {row}', fontsize = 9)
            ax.grid(True, alpha = 0.3)
            yield ax, df[(df[ROW_COL] == row) & (df[PANEL_COL] == panel)]
    fig.tight_layout()
    panel_grid.last_figure = fig


def lines(ax, sub, x, y, color, label, lw = 1.0, alpha = 0.8):
    first = True
    for _, d in sub.groupby('dataset id'):
        ax.plot(d[x], d[y], color = color, lw = lw, alpha = alpha,
                label = label if first else None)
        first = False


ALPHA_AXIS_MIN = 1e-5


def alpha_axis(ax):
    # Paths are computed down to 1e-7 * alpha_max, but are full networks
    # (flat curves) well before 1e-5. Sparse (alpha_max) left, dense right.
    # set_xlim rather than invert_xaxis, since the axes are shared and
    # repeated inversion toggles back and forth.
    ax.set_xscale('log')
    ax.set_xlim(1.5, ALPHA_AXIS_MIN)
    ax.set_xlabel('alpha / alpha_max   (sparser ←  → denser)')


def mark_selected(ax, sub, x, y, color = 'k'):
    s = sub[sub['selected']]
    ax.scatter(s[x], s[y], color = color, marker = 'v', s = 25, zorder = 5,
               label = 'test min')


def mark_best_f1(ax, sub, x, y):
    idx = sub.groupby('dataset id')['F1'].idxmax()
    s = sub.loc[idx]
    ax.scatter(s[x], s[y], color = 'tab:green', marker = '*', s = 50,
               zorder = 5, label = 'best F1')


def save(name, out_dir):
    fig = panel_grid.last_figure
    handles, labels = fig.axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc = 'upper right', fontsize = 8)
    fig.savefig(out_dir / f'{name}.png', dpi = 150, bbox_inches = 'tight')
    plt.close(fig)


def plot_all(df, out_dir):
    out_dir.mkdir(parents = True, exist_ok = True)

    # 1. Raw relative errors against alpha
    for ax, sub in panel_grid(df, 'Relative MSE (1 - R²) against alpha'):
        lines(ax, sub, 'alpha_rel', 'train_rel_mse', 'tab:blue', 'train')
        lines(ax, sub, 'alpha_rel', 'test_rel_mse', 'tab:orange', 'test')
        mark_selected(ax, sub, 'alpha_rel', 'test_rel_mse')
        alpha_axis(ax)
        ax.set_ylabel('relative MSE')
    save('1_errors_against_alpha', out_dir)

    # 2. Excess over own minimum. Shows the shape near the minimum, which
    # is invisible on the scale of plot 1
    for ax, sub in panel_grid(df, 'Error above its own minimum, against alpha'):
        lines(ax, sub, 'alpha_rel', 'train_excess', 'tab:blue', 'train')
        lines(ax, sub, 'alpha_rel', 'test_excess', 'tab:orange', 'test')
        ax.set_yscale('symlog', linthresh = 1e-5)
        ax.set_ylim(bottom = 0)
        alpha_axis(ax)
        ax.set_ylabel('relative MSE / min - 1')
    save('2_excess_error_against_alpha', out_dir)

    # 3. Test error against network density, with the true density
    for ax, sub in panel_grid(df, 'Test error above minimum, against network density'):
        d = sub[sub['edges_per_gene'] > 0]
        lines(ax, d, 'edges_per_gene', 'test_excess', 'tab:orange', 'test')
        mark_selected(ax, d, 'edges_per_gene', 'test_excess')
        ax.axvline(sub['true_edges_per_gene'].mean(), color = 'k', ls = '--',
                   lw = 1, label = 'true density')
        ax.set_xscale('log')
        ax.set_yscale('symlog', linthresh = 1e-5)
        ax.set_ylim(bottom = 0)
        ax.set_xlabel('off diagonal edges per gene  (empty networks not shown)')
        ax.set_ylabel('test relative MSE / min - 1')
    save('3_test_error_against_density', out_dir)

    # 4. Density along the path
    for ax, sub in panel_grid(df, 'Network density against alpha'):
        lines(ax, sub, 'alpha_rel', 'edges_per_gene', 'tab:purple', 'estimate')
        mark_selected(ax, sub, 'alpha_rel', 'edges_per_gene')
        mark_best_f1(ax, sub, 'alpha_rel', 'edges_per_gene')
        ax.axhline(sub['true_edges_per_gene'].mean(), color = 'k', ls = '--',
                   lw = 1, label = 'true density')
        ax.axhline(sub['n_genes'].max() - 1, color = 'grey', ls = ':',
                   lw = 1, label = 'full network')
        ax.set_yscale('symlog', linthresh = 0.1)
        ax.set_ylim(bottom = 0)
        alpha_axis(ax)
        ax.set_ylabel('off diagonal edges per gene')
    save('4_density_against_alpha', out_dir)

    # 5. Structure recovery along the path
    for ax, sub in panel_grid(df, 'Edge recovery against alpha'):
        lines(ax, sub, 'alpha_rel', 'precision', 'tab:red', 'precision', alpha = 0.5)
        lines(ax, sub, 'alpha_rel', 'recall', 'tab:cyan', 'recall', alpha = 0.5)
        lines(ax, sub, 'alpha_rel', 'F1', 'tab:green', 'F1', lw = 1.5)
        mark_selected(ax, sub, 'alpha_rel', 'F1')
        mark_best_f1(ax, sub, 'alpha_rel', 'F1')
        ax.set_ylim(-0.02, 1.02)
        alpha_axis(ax)
        ax.set_ylabel('nonzero edges vs reference')
    save('5_edge_recovery_against_alpha', out_dir)

    # 6. Summary per dataset: what the test minimum picks vs what is best
    sel = df[df['selected']].set_index('dataset id')
    best = df.loc[df.groupby('dataset id')['F1'].idxmax()].set_index('dataset id')
    summary = sel[[PANEL_COL, ROW_COL, 'replicate', 'true_edges_per_gene',
                   'edges_per_gene', 'F1', 'alpha_rel']].rename(columns = {
                       'edges_per_gene': 'selected_edges_per_gene',
                       'F1': 'selected_F1', 'alpha_rel': 'selected_alpha_rel'})
    summary['best_F1'] = best['F1']
    summary['best_F1_edges_per_gene'] = best['edges_per_gene']
    summary['best_F1_alpha_rel'] = best['alpha_rel']
    summary.to_csv(out_dir / 'summary_per_dataset.csv')

    fig, axes = plt.subplots(1, 2, figsize = (11, 4.5))
    markers = dict(zip(sorted(summary[ROW_COL].unique()), ['o', 's', '^']))
    colors = dict(zip(dict.fromkeys(summary[PANEL_COL]), plt.cm.tab10.colors))  # pyright: ignore
    for (case, t2), s in summary.groupby([PANEL_COL, ROW_COL]):
        kw = dict(color = colors[case], marker = markers[t2], alpha = 0.8,
                  label = f'{case} | {t2}')
        axes[0].scatter(s['true_edges_per_gene'], s['selected_edges_per_gene'], **kw)
        axes[1].scatter(s['best_F1'], s['selected_F1'], **kw)
    ax = axes[0]
    xs = np.array([summary['true_edges_per_gene'].min(),
                   summary['true_edges_per_gene'].max()])
    ax.plot(xs, xs, color = 'k', ls = '--', lw = 1)
    ax.set_yscale('symlog', linthresh = 0.01)
    ax.set_ylim(bottom = 0)
    ax.set_xlabel('true off diagonal edges per gene')
    ax.set_ylabel('selected off diagonal edges per gene (test min)')
    ax.set_title('Selected vs true density\n(dashed: selected = true)', fontsize = 10)
    ax = axes[1]
    ax.plot([0, 1], [0, 1], color = 'k', ls = '--', lw = 1)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel('best F1 along the path')
    ax.set_ylabel('F1 at test min')
    ax.set_title('F1 at selected alpha vs best possible', fontsize = 10)
    for ax in axes:
        ax.grid(True, alpha = 0.3)
    axes[1].legend(fontsize = 7, loc = 'center left', bbox_to_anchor = (1, 0.5))
    fig.tight_layout()
    fig.savefig(out_dir / '6_summary_selected_vs_true.png', dpi = 150,
                bbox_inches = 'tight')
    plt.close(fig)
    return summary


def main():
    anton_util.log_timestamp('plotting regularisation paths...')
    df = add_derived(load_paths())
    out_dir = output_path / 'plots_lasso_cv_paths'
    df.to_pickle(out_dir.parent / 'lasso_cv_paths_table.pkl')
    summary = plot_all(df, out_dir)
    anton_util.log_timestamp(f'plots in {out_dir}')
    return df, summary


if __name__ == '__main__':
    main()
