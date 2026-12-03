'''
Preferred preprocessing per method, for plots that show one result per
method. The choice is fixed from the snr_transpose experiments
(findings.md), not picked from the results being
plotted.

- Least squares methods in their own orientation (lsco, bigsm, lasso):
  2 pseudobulks per perturbation, no z-scores, log-fold changes (control
  subtracted). This is the space the models are built for.
- Transposed variants (lsco.T, bigsm_T, lasso ..._T_...): single cells with
  z-scores, where they do best.
- GENIE3 (genie3.T, whose transpose is just GENIE3's own orientation): 2
  bulks without z-scores, controls kept, and again on single cells. Trees
  ignore per-gene shifts and scaling, so z-scores would change nothing.
  Provisional until its results are in.
- Single-cell methods (psgrn, regdiffusion): single cells with z-scores, as
  in the earlier parameter_cross runs. In the earlier data cases, z-scores
  made no difference to PSGRN, and RegDiffusion was near random either way.
- Everything else (mean_difference, zscore_*, correlation, ...): 2 bulks with
  z-scores, controls kept.

The key 'bulk normalised' is not stratified on:
runs are expected to use one value.
'''
import pandas as pd


BULKS = '2'
SINGLE_CELLS = 'False'

# Methods also shown on single cells, to compare with their bulk version
SINGLE_CELL_DUPLICATES = ('mean_difference', 'zscore_dream3', 'zscore_ab',
        'correlation', 'genie3.T')
SINGLE_CELL_SUFFIX = ', single cells'

SINGLE_CELL_METHODS = ('psgrn', 'regdiffusion')


def is_transposed(method):
    return (method.endswith('.T') or method.endswith('_T')
            or '_T_' in method)


def is_transposed_least_squares(method):
    '''lsco.T, bigsm_T, lasso ..._T_...: explained by noise acting as a ridge
    (findings.md), not benchmarked. Still computed,
    since they cost nothing extra; plots leave them out. Not genie3.T, whose
    transpose is GENIE3's own orientation.'''
    return (method in ('lsco.T', 'bigsm_T')
            or method.startswith('lasso_density_T_'))


def is_least_squares(method):
    return method in ('lsco', 'bigsm') or method.startswith('lasso_density_')


def preferred(method):
    '''(pseudo_bulk, transform 2, control_delta) as strings'''
    if method == 'genie3.T':
        return BULKS, 'none', 'False'
    if is_transposed(method):
        return SINGLE_CELLS, 'zscores', 'False'
    if is_least_squares(method):
        return BULKS, 'none', 'True'
    if method in SINGLE_CELL_METHODS:
        return SINGLE_CELLS, 'zscores', 'False'
    if method.startswith('dspin'):
        return SINGLE_CELLS, 'none', 'False'
    return BULKS, 'zscores', 'False'


def _select(df, method, pseudo_bulk, transform_2, control_delta):
    mask = ((df['method'] == method)
            & (df['pseudo_bulk'].astype(str) == pseudo_bulk)
            & (df['transform 2'].astype(str) == transform_2)
            & (df['control_delta'].astype(str) == control_delta))
    return df.loc[mask, :]


def pick_preferred(df, single_cell_duplicates = SINGLE_CELL_DUPLICATES):
    '''
    Keep each method's preferred preprocessing. Methods in
    single_cell_duplicates also appear a second time on single cells (same
    transform), with SINGLE_CELL_SUFFIX in the 'variant' column. Use raw
    method names, before any label translation.

    If a run lacks the preferred pseudobulk setting (e.g. bulks only), fall
    back to the other one and say so.
    '''
    dfs = []
    for method in df['method'].dropna().unique():
        pb, t2, cd = preferred(method)
        picked = _select(df, method, pb, t2, cd)
        if picked.empty:
            other = BULKS if pb == SINGLE_CELLS else SINGLE_CELLS
            picked = _select(df, method, other, t2, cd)
            if not picked.empty:
                print(f'pick_preferred: {method}: no pseudo_bulk {pb}, '
                        f'using {other}')
        if picked.empty:
            print(f'pick_preferred: {method}: preferred preprocessing '
                    f'{(pb, t2, cd)} not in the data, left out')
            continue
        dfs.append(picked.assign(variant = ''))
        if method in single_cell_duplicates and pb != SINGLE_CELLS:
            sc = _select(df, method, SINGLE_CELLS, t2, cd)
            if not sc.empty:
                dfs.append(sc.assign(variant = SINGLE_CELL_SUFFIX))
    return pd.concat(dfs, axis = 0)
