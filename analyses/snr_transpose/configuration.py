'''
SNR sweep to test why lsco.T (and bigsm.T) beat lsco on simulated data.

Hypothesis: noise in Y acts like a ridge penalty on the regression of -P on
Y. Without noise, least squares recovers A = -G^-1. With heavy noise it
collapses towards the cross-covariance, which is proportional to G^T, i.e.
the mean knockdown response R (mean_difference), whose pattern
is the transpose of A's. So lsco.T should track R at low SNR, and lsco should
take over at high SNR. Pseudobulking averages away within-perturbation noise,
so it should move the crossover towards lower SNR.

Run 3 added dispersion (dropout) levels, and read normalisation, so that
pseudobulks of different sizes (notably the control bulk) are comparable.

Run 4: read normalisation (total 1e3) hurt pbls in run 3. Hypothesis: the
log1p pseudocount distorts log-fold changes at low totals (~7 counts per
gene). Compare no read normalisation (bulk total = cells per bulk x 1e3,
but a huge control bulk) with totals 1e3, 1e5 and 1e7, at low and high
dispersion. If the pseudocount is the cause, 1e5/1e7 should recover pbls
while keeping the control bulk comparable.

Run 5: run 4 confirmed the pseudocount effect (1e5 recovers pbls, 1e7
overshoots: zeros become outliers). Test the tuning-free rule of
normalising to the data's own depth (median total) in both normalisation
steps, against the fixed 1e3 cell total and no read normalisation. Z-scores
are back in as a general option.

Run 7: z-scores lowered pbls by 0.05-0.09 with median read normalisation
in run 5, but not without it (where the oversized control bulks dominated
every gene's std, making z-scoring nearly a uniform rescale). Split
z-scoring into centring (changes the lsco fit, no intercept) and scaling
(only reweights edges) to see which drives the drop. Read-weighted bulks
(no cell normalisation, median read normalisation), which is standard
pseudobulk practice and, for single cells, equals median cell normalisation.
Result: centring drives the small pbls drop (dispersion 0.1, 2 bulks:
-0.04 AUPR gain), scaling does nothing for pbls but drives R's z-score gain.

Run 8: where should the origin of Y be for lsco? Raw log1p (none), the mean
of all samples (centred) or the control mean (compute differences True),
crossed with dropping the controls without subtracting ('drop controls').
Also cell- vs read-weighted bulks on the same datasets, since run 5's
cell-weighted pbls (0.63) beat run 7's read-weighted (0.54) on different
draws. 10 replicates to resolve effects of a few hundredths. Bulks only:
single-cell variants would need ~80 GB RAM, and run 7 already has them.
'''

negbin_prob = 0.5
cell_count = 180
# 0.1 as in the 'easy' data case, 70 as in 'higher dropout'
dispersions = [0.1, 10]

snrs = [0.1, 1, 10, 1e4]


from collections.abc import Callable
from typing import Any
InferenceMethod = Callable[[Any], dict[str, Any]]


def configure():

    data_cases = {
            f'dispersion {dispersion:g} | snr {snr:g}': {
                'negbin_prob': negbin_prob,
                'dispersion': dispersion,
                'cell_count': cell_count,
                'snr': snr,
                }
            for dispersion in dispersions
            for snr in snrs
            }

    repeats = 10
    parameter_sets = []
    from copy import deepcopy
    for data_case, parameters in data_cases.items():
        parameters['data_case'] = data_case
        for ii in range(repeats):
            parameters['replicate'] = ii
            parameter_sets.append(deepcopy(parameters))

    preprocessing_options = {
            # False: read-weighted bulks, 'median': cell-weighted bulks
            'cell normalised': [False, 'median'],
            # Rescales each (pseudo)bulk to this total after bin_bulk.
            # 'median': the median bulk total, i.e. the data's own depth.
            'bulk normalised': ['median'],
            'transform 1': ['log1p'],
            'transform 2': ['none', 'centred', 'scaled', 'zscores'],
            # Pseudobulks per perturbation: with 180 cells, 2, 5 give
            # 90, 36 cells per bulk. False: single cells.
            'pseudo_bulk': [2, 5],
            'shuffle': [False],
            # True: subtract the control mean and drop controls (log-fold
            # changes); 'drop controls': drop them without subtracting.
            'compute differences': [False, True, 'drop controls'],
            }

    from grn_code import inference_functions as functions

    # fast_methods_inference includes lsco, lsco.T and
    # mean_difference_controls_only (the knockdown response R)
    inference_functions: list[InferenceMethod] = [
            functions.fast_methods_inference,
            functions.random_inference,
            functions.correlation_inference,
            # Different signature, handled in the pipeline. See data_cases.
            functions.perfect_inference,  # pyright: ignore
            ]

    config = {
            'preprocessing_options': preprocessing_options,
            'inference_functions': inference_functions,
            'parameter_sets': parameter_sets,
            }
    fts = [repr(f) for f in inference_functions]
    config_for_serialisation = {
            'preprocessing_options': preprocessing_options,
            'parameter_sets': parameter_sets,
            'inference_functions__traces_for_serialisation': fts,
            }

    return config, config_for_serialisation
