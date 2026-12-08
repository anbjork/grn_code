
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

# Paper methods, in plot and legend order, grouped by family; baselines last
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

# Keyed by the variant suffix from preferred_preprocessing.settings. Two
# broken line styles, so neither reads as the main one, and overlapping
# lines stay visible.
variant_styles = {
    ', bulks': {'label': 'Bulks', 'marker': 'o', 'linestyle': (0, (8, 6)),
            'linewidth': 1.5},
    # Thicker, as dots look lighter than dashes
    ', single cells': {'label': 'Single cells', 'marker': '^', 'linestyle': ':',
            'linewidth': 2.2},
    }


def check_methods(methods):
    unknown = set(methods) - set(method_colors)
    if unknown:
        raise ValueError(f'plot_style: no colour for methods {unknown}')
