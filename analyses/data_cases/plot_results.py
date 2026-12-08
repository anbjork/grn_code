import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path


# metrics = ['AUROC', 'AUPR', 'AUPR ratio', 'AUPR gain', 'top_k_accuracy']
metrics = [
        'AUROC',
        'AUPR gain',
        'top_k_accuracy',
        'precision_at_k',
        'AUPR ratio',
        'epr',
        ]
dropout_col = '0_fraction__before_filtering__all'
vars_to_stratify = [
    # 'cell normalised',
    'bulk normalised',
    'transform 1',
    'transform 2',
    'pseudo_bulk',
    'control_delta',
]
drop_methods = [
        'mean_difference_controls_only',
        'perfect_inference_all_genes',
        'perfect_inference_filtered_genes',
        'zscore_ab',
        'lasso_density_0.3',
        'lasso_density_1',
        'lsco.T',
        'bigsm_T',
        'lasso_density_T_density_0.3',
        'lasso_density_T_density_1',
        'lasso_density_T_density_10',
        ]
verbose_dspin_label = 'dspin__use_perturbation_matrix_True__perturbation_knockdown_value_-0.9__use_prior_h_True'
method_label_translations = {
    verbose_dspin_label: 'D-SPIN',
    'lsco': 'LSCO',
    'lsco.T': 'LSCO.T',
    'zscore_dream3': 'Zscore',
    'bigsm': 'BiGSM',
    'bigsm_T': 'BiGSM.T',
    'correlation': 'Correlation',
    'deepsem': 'DeepSEM',
    'lasso_density_0.3': 'LASSO, density 0.3',
    'lasso_density_1': 'LASSO, density 1',
    'lasso_density_10': 'LASSO, density 10',
    'lasso_density_T_density_0.3': 'LASSO.T, density 0.3',
    'lasso_density_T_density_1': 'LASSO.T, density 1',
    'lasso_density_T_density_10': 'LASSO.T, density 10',
    'mean_difference': 'Mean Difference',
    'psgrn': 'PSGRN',
    'random': 'Random',
    'regdiffusion': 'RegDiffusion',
    'genie3.T': 'GENIE3',
    }
# Paper methods, in x and legend order, grouped by family; baselines last
method_colors = {
    'LSCO': '#1f77b4',
    'BiGSM': '#17becf',
    'LASSO, density 10': '#393b79',
    'Zscore': '#ff7f0e',
    'Mean Difference': '#8c564b',
    'GENIE3': '#2ca02c',
    'DeepSEM': '#d62728',
    'RegDiffusion': '#9467bd',
    'PSGRN': '#e377c2',
    'D-SPIN': '#bcbd22',
    'Correlation': '#000000',
    'Random': '#7f7f7f',
    }
# (row, column): SNR decreases down, dropout increases right
grid_positions = {
    'easy': (0, 0),
    'higher dropout 30': (0, 1),
    'lower snr 0.05': (1, 0),
    'hard': (1, 1),
    }



def load_df(output_path):
    import anton_util
    anton_util.log_timestamp('reading data...')
    df = anton_util.unpickle_object(
            f'{output_path}/simulated/compiled_results.pkl')
    df = df.loc[df['inference error'].isna(), :]
    return df


def label_data_cases(df):
    # 'name | title'; the name places the panel, see grid_positions
    dropout = df.groupby('data_case')[dropout_col].mean()
    snr = df.groupby('data_case')['snr'].unique()
    for dc, values in snr.items():
        if len(values) != 1:
            raise ValueError(f'label_data_cases: {dc} has SNRs {values}')
    df = df.copy()
    df['data_case'] = [f'{dc} | SNR {snr[dc][0]:g}  |  Dropout {dropout[dc]:.2f}'
            for dc in df['data_case']]
    return df


def to_long(df):
    id_cols = [c for c in df.columns if c not in metrics]
    return df.melt(id_vars=id_cols, value_vars=metrics,
                   var_name='metric', value_name='value')


def get_configs(df_long, major_col, minor_col):
    exclude = {major_col, minor_col, 'method', 'value'}
    stratify_vars = [c for c in vars_to_stratify
                     if c in df_long.columns and c not in exclude]
    options = {v: df_long[v].unique() for v in stratify_vars}
    configs = []
    def recursive_combos(determined, remaining):
        from copy import deepcopy
        if len(remaining) == 0:
            configs.append(deepcopy(determined))
            return
        k, opts = remaining.popitem()
        for option in opts:
            determined[k] = option
            recursive_combos(determined, deepcopy(remaining))
    recursive_combos({}, options)
    return configs


def subset_df(df, config):
    from copy import deepcopy
    df_subset = deepcopy(df)
    for var, option in config.items():
        df_subset = df_subset[df_subset[var] == option]
    return df_subset


def plot_metrics(output_path, major_col, minor_col):

    import anton_util
    anton_util.log_timestamp('plotting...')

    df_raw = load_df(output_path)

    # pretty assumes that all the methods for paper are present. Turn it off if not
    pretty = True
    if pretty:
        for method in drop_methods:
            df_raw = df_raw.loc[df_raw['method'] != method, :]

    # Picked on raw method names, before translation
    from grn_code.preferred_preprocessing import pick_preferred
    df_preferred_raw = pick_preferred(df_raw)

    def translate(df):
        df = df.copy()
        if pretty:
            for before, after in method_label_translations.items():
                df.loc[df['method'] == before, 'method'] = after
        return df

    df_raw = translate(df_raw)
    df_preferred_raw = translate(df_preferred_raw)
    df_preferred_raw['base method'] = df_preferred_raw['method']
    df_preferred_raw['method'] = (df_preferred_raw['method']
            + df_preferred_raw['variant'])

    df_long = to_long(label_data_cases(df_raw))
    output_dir = Path(output_path) / 'simulated' / 'plots'
    output_dir.mkdir(parents=True, exist_ok=True)

    anton_util.log_timestamp('separating by preprocessing...')
    configs = get_configs(df_long, major_col, minor_col)
    print('configs:')
    for config in configs:
        print(config)

    for config in configs:
        df_config = subset_df(df_long, config)
        config_name = ' | '.join([f'{k} {v}' for k, v in config.items()])
        for major_val in df_config[major_col].unique():
            df_major = df_config[df_config[major_col] == major_val]
            plot_name = f'{major_val} | {config_name}'
            anton_util.log_timestamp(f'{plot_name}...')
            fig = _make_plot(df_major, subplot_col=minor_col)
            fig.text(0.5, 1.05, major_val, ha='center', fontsize=12, fontweight='bold')
            fig.text(0.5, 1.0, config_name, ha='center', fontsize=12)
            fig.savefig(output_dir / f'{plot_name}.png', dpi=300, bbox_inches='tight')
            plt.close()

    anton_util.log_timestamp('picking preferred preprocessings...')
    # See grn_code/preferred_preprocessing.py
    df_preferred = to_long(label_data_cases(df_preferred_raw))

    for major_val in df_preferred[major_col].unique():
        df_major = df_preferred[df_preferred[major_col] == major_val]
        plot_name = f'{major_val} | preferred preprocessings'
        anton_util.log_timestamp(f'{plot_name}...')
        fig = _make_plot(df_major, subplot_col=minor_col)
        # fig.text(0.5, 1.02, major_val, ha='center', fontsize=12, fontweight='bold')
        fig.text(0.5, 1, major_val, ha='center', fontsize=12, fontweight='bold')
        # fig.text(0.5, 0.97, config_name, ha='center', fontsize=12)
        fig.savefig(output_dir / f'{plot_name}.png', dpi=300, bbox_inches='tight')
        plt.close()


    anton_util.log_timestamp(f'plotting all preprocessings for chosen methods...')

    methods_to_plot = ['RegDiffusion', 'D-SPIN', 'PSGRN']
    preprocessing_cols = ['cell normalised', 'bulk normalised', 'transform 1', 'transform 2', 'pseudo_bulk', 'shuffle', 'control_delta']

    for method in methods_to_plot:
        anton_util.log_timestamp(f'plotting {method} preprocessing variants...')
        df_method = df_raw[df_raw['method'] == method].copy()
        # _make_plot uses the method column. This is hard coded
        df_method['original_method'] = df_method['method']
        methods_tmp = []
        for ii in range(df_method.shape[0]):
            method_str = "__".join(
                [f"{col}={df_method.iloc[ii][col]}" for col in preprocessing_cols]
                )
            methods_tmp.append(method_str)
        df_method['method'] = methods_tmp
        df = to_long(label_data_cases(df_method))

        for major_val in df[major_col].unique():
            df_major = df[df[major_col] == major_val]
            plot_name = f'{major_val} | {method} preprocessings'
            anton_util.log_timestamp(f'{plot_name}...')
            fig = _make_plot(df_major, subplot_col=minor_col)
            # fig.text(0.5, 1.02, major_val, ha='center', fontsize=12, fontweight='bold')
            fig.text(0.5, 1, major_val, ha='center', fontsize=12, fontweight='bold')
            # fig.text(0.5, 0.97, config_name, ha='center', fontsize=12)
            fig.savefig(output_dir / f'{plot_name}.png', dpi=300, bbox_inches='tight')
            plt.close()

    anton_util.log_timestamp('plotting done')


def _make_plot(df_long, subplot_col):
    from matplotlib.lines import Line2D
    # Groups of points: (label, rows, x position, colour, marker)
    groups = []
    legend_handles = []
    variant_handles = []
    if 'variant' in df_long.columns:
        # Preferred preprocessings: colour per method, marker per variant,
        # variants side by side at the method's x position
        present = set(df_long['base method'])
        unknown = present - set(method_colors)
        if unknown:
            raise ValueError(f'_make_plot: no colour for methods {unknown}')
        base_methods = [m for m in method_colors if m in present]
        variants = sorted(df_long['variant'].unique())
        markers = ['o', 's', '^', 'D']
        offsets = np.linspace(-0.2, 0.2, len(variants))
        for j, base in enumerate(base_methods):
            for k, variant in enumerate(variants):
                rows = ((df_long['base method'] == base)
                        & (df_long['variant'] == variant))
                groups.append((rows, j + offsets[k],
                        method_colors[base], markers[k]))
        legend_handles += [Line2D([], [], ls='', marker='o', ms=8,
                color=method_colors[m], label=m) for m in base_methods]
        variant_handles += [Line2D([], [], ls='', marker=markers[k], ms=8,
                markerfacecolor='none', markeredgecolor='black',
                label=v.removeprefix(', ').capitalize()) for k, v in enumerate(variants)]
        n_x = len(base_methods)
        jitter_sd = 0.06
    else:
        colors = plt.cm.tab20.colors  # pyright: ignore
        methods = sorted(df_long['method'].unique())
        for j, method in enumerate(methods):
            groups.append((df_long['method'] == method, j, colors[j], 'o'))
        legend_handles += [Line2D([], [], ls='', marker='o', ms=8,
                color=colors[j], label=m) for j, m in enumerate(methods)]
        n_x = len(methods)
        jitter_sd = 0.1

    fig, axes = plt.subplots(2, 2, figsize=(12, 6.5))
    fig.subplots_adjust(left=0.07, right=0.75, top=0.92, bottom=0.04,
            hspace=0.25, wspace=0.2)

    for subplot_val in df_long[subplot_col].unique():
        name, title = subplot_val.split(' | ', 1)
        row, col = grid_positions[name]
        ax = axes[row, col]
        in_subplot = df_long[subplot_col] == subplot_val
        for rows, x, color, marker in groups:
            values = df_long.loc[rows & in_subplot, 'value']
            jitter = np.random.normal(0, jitter_sd, len(values))
            ax.scatter(x + jitter, values, alpha=0.7, s=40,
                    color=color, marker=marker)
        # No method labels (see legend); lines between methods
        ax.set_xticks(np.arange(n_x + 1) - 0.5)
        ax.set_xticklabels([])
        ax.tick_params(axis='x', length=0)
        ax.set_xlim(-0.5, n_x - 0.5)
        ax.set_title(title)
        ax.grid(True, alpha=0.3)
        if col == 0:
            ax.set_ylabel(df_long['metric'].iloc[0])

    # Direction of change between the panels, as axes from one origin
    from matplotlib.patches import FancyArrowPatch
    def arrow(start, end):
        fig.add_artist(FancyArrowPatch(start, end,
                transform=fig.transFigure, arrowstyle='-|>',
                mutation_scale=12, lw=1.2, color='black',
                shrinkA=0, shrinkB=0))
    x0, y0 = 0.79, 0.86
    dx = 0.055
    dy = dx * fig.get_figwidth() / fig.get_figheight()
    arrow((x0, y0), (x0 + dx, y0))
    arrow((x0, y0), (x0, y0 - dy))
    fig.text(x0 + dx / 2, y0 + 0.01, 'Higher dropout',
            ha='center', va='bottom', fontsize=10)
    fig.text(x0 + 0.01, y0 - dy, 'Lower SNR',
            ha='left', va='center', fontsize=10)

    fig.legend(handles=legend_handles, title='Method', loc='upper left',
            bbox_to_anchor=(0.77, 0.68), frameon=False, alignment='left')
    if variant_handles:
        fig.legend(handles=variant_handles, title='Data', loc='upper left',
                bbox_to_anchor=(0.77, 0.21), frameon=False, alignment='left')
    return fig




