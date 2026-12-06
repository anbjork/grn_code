import pandas as pd


# pseudo_bulk value (as a string) -> suffix on the method label
settings = {'2': ', bulks', 'False': ', single cells'}

least_squares_methods = ('lsco', 'bigsm',
        'lasso_density_0.3', 'lasso_density_1', 'lasso_density_10')
untransformed_methods = ('genie3.T', 'deepsem',
        'dspin__use_perturbation_matrix_True__perturbation_knockdown_value_-0.9__use_prior_h_True')
zscore_methods = ('mean_difference', 'mean_difference_controls_only',
        'zscore_dream3', 'zscore_ab', 'correlation', 'random', 'psgrn',
        'regdiffusion')


def preferred(method):
    '''(transform 2, control_delta) as strings'''
    if method in least_squares_methods:
        return 'none', 'True'
    elif method in untransformed_methods:
        return 'none', 'False'
    elif method in zscore_methods:
        return 'zscores', 'False'
    raise ValueError(f'preferred: no preferred preprocessing for {method!r}')


def _select(df, method, pseudo_bulk, transform_2, control_delta):
    mask = ((df['method'] == method)
            & (df['pseudo_bulk'].astype(str) == pseudo_bulk)
            & (df['transform 2'].astype(str) == transform_2)
            & (df['control_delta'].astype(str) == control_delta))
    return df.loc[mask, :]


def pick_preferred(df):
    '''
    Keep each method's preferred preprocessing, once on bulks and once on
    single cells, with the setting's suffix in the 'variant' column. Use raw
    method names, before any label translation.

    A setting whose preferred preprocessing isn't in the data is left out, not
    swapped for another preprocessing: a missing line in a plot is easier to
    notice than a method shown on data it wasn't meant for.
    '''
    dfs = []
    for method in df['method'].dropna().unique():
        t2, cd = preferred(method)
        for pseudo_bulk, suffix in settings.items():
            picked = _select(df, method, pseudo_bulk, t2, cd)
            if picked.empty:
                print(f'pick_preferred: {method}{suffix}: preferred '
                        f'preprocessing {(t2, cd)} not in the data, left out')
                continue
            dfs.append(picked.assign(variant = suffix))
    return pd.concat(dfs, axis = 0)
