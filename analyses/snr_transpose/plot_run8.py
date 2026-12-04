'''
Run 8 figures: per-SNR trends with every dataset shown, so aggregated tables
can be checked by eye. Rows are dispersions, columns pseudobulks per
perturbation. Faint dots are datasets (one per replicate), lines are means
with +-1 SE bands.

  run8_origin_<metric>.png     lsco (pbls) with the origin of Y moved
  run8_transform_<metric>.png  transform 2 for lsco and R (mean_difference)
  run8_weighting_<metric>.png  cell- vs read-weighted bulks, lsco and R
'''
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[2]
table = root / 'outputs/snr_transpose/transpose_analysis/snr_transpose_table.csv'
out = root / 'outputs/snr_transpose/run8_figures'

# Reference categorical palette, fixed order
colors = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#6250d6']
grey = '#52514e'


def panel_grid(title):
    fig, axes = plt.subplots(2, 2, figsize = (11, 8), sharex = True)
    fig.suptitle(title, fontsize = 12)
    return fig, axes


def draw(ax, df, metric, colour, label, snrs, dodge, linestyle = '-'):
    x_of = {s: i for i, s in enumerate(snrs)}
    x = df['snr'].map(x_of) + dodge
    jitter = np.random.default_rng(0).uniform(-0.04, 0.04, len(df))
    ax.scatter(x + jitter, df[metric], s = 9, color = colour, alpha = 0.25,
            linewidths = 0)
    g = df.groupby('snr')[metric].agg(['mean', 'sem']).reindex(snrs)
    xs = np.arange(len(snrs)) + dodge
    ax.plot(xs, g['mean'], color = colour, lw = 2, ls = linestyle,
            marker = 'o', ms = 5, label = label)
    ax.fill_between(xs, g['mean'] - g['sem'], g['mean'] + g['sem'],
            color = colour, alpha = 0.15, linewidth = 0)


def finish(fig, axes, metric, snrs, dispersions, bulks, path):
    for i, d in enumerate(dispersions):
        for j, b in enumerate(bulks):
            ax = axes[i, j]
            ax.set_title(f'dispersion {d:g}, {b} bulks per perturbation',
                    fontsize = 10)
            ax.set_xticks(range(len(snrs)), [f'{s:g}' for s in snrs])
            ax.grid(axis = 'y', color = '#e4e3df', lw = 0.8)
            ax.set_axisbelow(True)
            for side in ['top', 'right']:
                ax.spines[side].set_visible(False)
            if j == 0:
                ax.set_ylabel(metric)
            if i == len(dispersions) - 1:
                ax.set_xlabel('SNR')
    if metric.startswith('AUPR gain'):
        for ax in axes.flat:
            ax.axhline(0, color = grey, lw = 0.8)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc = 'lower center', ncol = len(labels),
            frameon = False, fontsize = 9)
    fig.tight_layout(rect = (0, 0.05, 1, 0.97))
    fig.savefig(path, dpi = 150)
    plt.close(fig)


def main():
    out.mkdir(parents = True, exist_ok = True)
    t = pd.read_csv(table)
    t['cell normalised'] = t['cell normalised'].astype(str)
    t['control'] = t['control'].astype(str)
    snrs = sorted(t['snr'].unique())
    dispersions = sorted(t['dispersion'].unique())
    bulks = sorted(t['pseudo_bulk'].astype(int).unique())
    t['pseudo_bulk'] = t['pseudo_bulk'].astype(int)

    def sel(cn = 'False', control = 'False', t2 = 'none'):
        return ((t['cell normalised'] == cn) & (t['control'] == control)
                & (t['transform 2'] == t2))

    for short, metric in [('aupr_gain', 'AUPR gain'), ('auroc', 'AUROC')]:
        # Origin of Y for lsco
        arms = [
                ('raw log1p', sel()),
                ('log-fold change (subtract control, drop it)', sel(control = 'True')),
                ('drop controls only', sel(control = 'drop controls')),
                ('centred (origin at the mean)', sel(t2 = 'centred')),
                ]
        fig, axes = panel_grid(
                'pbls (lsco on read-weighted bulks): where the origin of Y sits')
        for i, d in enumerate(dispersions):
            for j, b in enumerate(bulks):
                cell = (t['dispersion'] == d) & (t['pseudo_bulk'] == b)
                for k, (label, mask) in enumerate(arms):
                    draw(axes[i, j], t[cell & mask], f'{metric} lsco', colors[k],
                            label, snrs, (k - 1.5) * 0.06)
                draw(axes[i, j], t[cell & sel()], f'{metric} mean_difference',
                        grey, 'R (mean_difference), raw log1p', snrs, 0.15, '--')
        finish(fig, axes, metric, snrs, dispersions, bulks,
                out / f'run8_origin_{short}.png')

        # Transform 2 for lsco and R
        for method, name in [('lsco', 'pbls'), ('mean_difference', 'R')]:
            fig, axes = panel_grid(
                    f'{name} ({method}), read-weighted bulks: transform 2')
            for i, d in enumerate(dispersions):
                for j, b in enumerate(bulks):
                    cell = (t['dispersion'] == d) & (t['pseudo_bulk'] == b)
                    for k, t2 in enumerate(['none', 'centred', 'scaled', 'zscores']):
                        draw(axes[i, j], t[cell & sel(t2 = t2)],
                                f'{metric} {method}', colors[k], t2, snrs,
                                (k - 1.5) * 0.06)
            finish(fig, axes, metric, snrs, dispersions, bulks,
                    out / f'run8_transform_{method}_{short}.png')

        # Cell- vs read-weighted bulks
        fig, axes = panel_grid(
                'Bulk weighting: read-weighted (no cell norm) vs cell-weighted '
                '(median cell norm), raw log1p')
        for i, d in enumerate(dispersions):
            for j, b in enumerate(bulks):
                cell = (t['dispersion'] == d) & (t['pseudo_bulk'] == b)
                for k, (method, name) in enumerate(
                        [('lsco', 'pbls'), ('mean_difference', 'R')]):
                    for cn, ls, lab in [('False', '-', 'read-weighted'),
                            ('median', ':', 'cell-weighted')]:
                        draw(axes[i, j], t[cell & sel(cn = cn)],
                                f'{metric} {method}', colors[k], f'{name}, {lab}',
                                snrs, (k - 0.5) * 0.08, ls)
        finish(fig, axes, metric, snrs, dispersions, bulks,
                out / f'run8_weighting_{short}.png')
    print(f'Figures in {out}')


if __name__ == '__main__':
    main()
