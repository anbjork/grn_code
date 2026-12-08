
import numpy as np
import anton_util
import matplotlib.pyplot as plt
from local_imports import output_path



drop_methods = [
        'mean_difference_controls_only',
        'perfect_inference_all_genes',
        'perfect_inference_filtered_genes',
        'zscore_ab',
        'dspin_inference_wrapper',
        'lasso_density_0.3',
        'lasso_density_1',
        'lsco.T',
        'bigsm_T',
        'lasso_density_T_density_0.3',
        'lasso_density_T_density_1',
        'lasso_density_T_density_10',
        ]
from grn_code.plot_style import (method_label_translations,
        method_colors, variant_styles, check_methods)




anton_util.log_timestamp('plotting...')
anton_util.log_timestamp('reading data...')

df = anton_util.unpickle_object(
        f'{output_path}/simulated/compiled_results.pkl')
df['controlled_var'] = [elem.split(':')[0] for elem in df.data_case]

anton_util.log_timestamp('the rest...')


methods = set(df['method'])
for method in drop_methods:
    if method in methods:
        df = df[df['method'] != method]

# One preprocessing per method, on bulks and on single cells, see
# grn_code/preferred_preprocessing.py.
from grn_code.preferred_preprocessing import pick_preferred
df = pick_preferred(df)
for before, after in method_label_translations.items():
    if before in methods:
        df.loc[df['method'] == before, 'method'] = after
check_methods(df['method'])
unknown = set(df['variant']) - set(variant_styles)
if unknown:
    raise ValueError(f'no style for variants {unknown}')


from pathlib import Path
output_dir = Path(f'{output_path}/simulated/plots')
output_dir.mkdir(exist_ok=True, parents=True)

dropout_cols = [
        '0_fraction__before_filtering__all',
        '0_fraction__after_filtering__all',
        ]
y_vars = ['AUROC', 'AUPR gain', 'top_k_accuracy']
# y_vars = ['AUPR gain']  # Debug

controlled_vars = {'snr', 'cell_count'}
dependent_vars = {'dispersion': dropout_cols}
xlims = {
        'snr': {
            (-0.01, 0.1),
            (-0.01, 0.2),
            (None, 1),
            (None, 2),
            }
        }
x_transforms = {
        'snr': [None, 'log'],
        'cell_count': [None, 'log'],
        }
x_vars = sorted(controlled_vars | set(dependent_vars.keys()))

def plot(y_var, x_var, x_transform, dependent_var, error_bars = True):

    dfs = df[df['controlled_var'] == x_var]

    # Incredibly ugly
    if x_transform is not None and dependent_var is not None:
        raise ValueError('Cannot handle both x_transform and dependent_var set')

    if dependent_var is not None:
        x_disp = dependent_var
    else:
        x_disp = x_var

    if x_transform == 'log':
        x_disp = f'log10_{x_var}'
        dfs = dfs.copy()
        dfs[x_disp] = np.log10(dfs[x_var])
    elif x_transform is None:
        pass
    else:
        raise NotImplementedError(f'Unknown x_transform: {x_transform}')

    plt.close('all')
    fig, ax = plt.subplots(figsize=(10, 6))
    present = set(dfs['method'])
    methods = [m for m in method_colors if m in present]
    variants = [v for v in variant_styles if v in set(dfs['variant'])]
    for method in methods:
        for variant in variants:
            df_method = dfs[(dfs['method'] == method) & (dfs['variant'] == variant)]
            if df_method.empty:
                continue
            df_method = df_method.sort_values(by=x_disp)
            style = dict(color=method_colors[method],
                    linestyle=variant_styles[variant]['linestyle'],
                    linewidth=variant_styles[variant]['linewidth'])
            if x_var in controlled_vars:
                grouped = df_method.groupby(x_disp)[y_var]
                means = grouped.mean()
                sds = grouped.std()
                marker = variant_styles[variant]['marker']
                if error_bars:
                    ax.errorbar(means.index, means, yerr=sds, capsize=3,
                            marker=marker, markersize=4, **style)
                else:
                    ax.plot(means.index, means, marker=marker, markersize=4,
                            **style)
            else:
                x = np.array(df_method[x_disp])
                smooth = np.array(df_method[y_var].rolling(window=15, center=True).mean())
                ax.plot(x, smooth, **style)
    ax.set_xlabel(x_disp)
    ax.set_ylabel(y_var)
    from matplotlib.lines import Line2D
    method_handles = [Line2D([], [], ls='', marker='o', ms=8,
            color=method_colors[m], label=m) for m in methods]
    # Markers only where the plot has points; smoothed lines have none
    with_markers = x_var in controlled_vars
    variant_handles = [Line2D([], [], color='black',
            lw=variant_styles[v]['linewidth'],
            linestyle=variant_styles[v]['linestyle'],
            marker=variant_styles[v]['marker'] if with_markers else '', ms=6,
            markerfacecolor='none', label=variant_styles[v]['label'])
            for v in variants]
    fig.legend(handles=method_handles, title='Method', loc='upper left',
            bbox_to_anchor=(1.0, 0.9), frameon=False, alignment='left')
    fig.legend(handles=variant_handles, title='Data', loc='upper left',
            bbox_to_anchor=(1.0, 0.3), frameon=False, alignment='left',
            handlelength=4.5)
    plt.tight_layout()

    out_base = f'{output_dir}/{y_var}_against_{x_disp}'
    if not error_bars:
        out_base = f'{out_base}__no_error_bars'
    fig.savefig(f'{out_base}.png', bbox_inches='tight')
    if x_var in xlims.keys() and x_transform is None:
        lim_tuples = xlims[x_var]
        for lim_tuple in lim_tuples:
            xlim = lim_tuple[1]
            ax.set_xlim(lim_tuple)  # pyright: ignore
            fig.savefig(f'{out_base}__xlim_{xlim}.png', bbox_inches='tight')


def dropouts_against_dispersion(dropout_col):
    plt.close('all')
    fig, ax = plt.subplots(figsize=(10, 6))
    dftmp = df[df['controlled_var'] == 'dispersion']
    ax.scatter(dftmp['dispersion'], dftmp[dropout_col])
    out = f'{output_dir}/dropouts_against_dispersion__{dropout_col}'
    fig.savefig(f'{out}.png')
    ax.set_xlim(None, 5)
    fig.savefig(f'{out}_xlim.png')

def plot_wrapper_handle_dependent(y_var, x_var, x_transform):
    if x_var in dependent_vars.keys():
        for dependent_var in dependent_vars[x_var]:
            plot(y_var, x_var, x_transform, dependent_var)
            dropouts_against_dispersion(dependent_var)
    else:
        plot(y_var, x_var, x_transform, None)
        plot(y_var, x_var, x_transform, None, error_bars = False)

for y_var in y_vars:
# for y_var in ['AUROC']:
    for x_var in x_vars:
        if x_var in x_transforms.keys():
            print(f'{x_var = }')
            for transform in x_transforms[x_var]:
                print(f'{transform = }')
                plot_wrapper_handle_dependent(y_var, x_var, transform)
        else:
            print(f'{x_var = }')
            plot_wrapper_handle_dependent(y_var, x_var, None)

anton_util.log_timestamp('done')







