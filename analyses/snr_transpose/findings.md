# snr_transpose: findings so far

Status as of 2026-11-27. Simulated single-cell data (GeneSPIDER v2 `scdata.m`), 180 cells per perturbation, ~27,000 control cells, 150 genes. "pbls" = lsco on pseudobulks. "R" = `mean_difference`, the knockdown response. Numbers are AUPR gain at SNR ≥ 1 unless stated. Paired comparisons use the same datasets.

Runs are archived in `outputs/snr_transpose__runN/`. Run 8 and its figures are in `outputs/snr_transpose/` (`run8_figures/`, made by `plot_run8.py`).

Framing: this is a benchmark of existing methods. pbls = lsco plus pseudobulk preprocessing. Ridge is used only to explain results, not as a method. 2–5 bulks per perturbation is the headline; 1 bulk is a conditioning artefact.

## Current benchmark preprocessing

- **pbls:** no cell normalisation (read-weighted bulks) → 2 bulks per perturbation → bulk normalised to median depth → log1p → subtract the control mean and drop the controls (log-fold changes). No centring or z-scores.
- **R:** read-weighted bulks, bulk normalised to median depth → log1p → z-scores. Control subtraction doesn't matter for R, because a mean difference is unchanged by a shift.

## 1. Why lsco.T beats lsco on single cells (resolved; derivations still to review)

- **Noise acts as a ridge penalty.** In Â = −P Yᵀ(YYᵀ)⁻¹, noise in Y acts as a ridge penalty. That shrinks the fit towards Gᵀ, which has the pattern of R, and R's pattern is A transposed. So on noisy single cells, lsco.T wins.
- **Pseudobulking flips it.** With 1 bulk per perturbation (run 1), lsco reaches AUROC ~0.9 and lsco.T ~0.55. Single cells give the reverse.
- **Errors-in-variables.** The bias shrinks only with less noise per sample, not with more cells. SNR and cells per bulk trade off, and the crossover moves as the theory predicts.
- **1 bulk is a conditioning limit.** 1 bulk plus ridge (c ≈ 1e-4 × mean eigenvalue) ≈ plain 2 bulks: 0.61 vs 0.63 (`ridge_vs_bulks.py`).
- **Indirect edges.** About 3/4 of R's false positives are indirect. pbls on 2–5 bulks halves indirect false positives (`indirect_edges.py`).
- **High dropout (dispersion 10).** R wins. In run 5, the best pbls reached 0.40 (AUROC 0.88) against R's 0.47 (AUROC 0.95).

## 2. Normalisation and pseudocounts

- **Bulk normalisation was missing at first.**
  - The control bulk was therefore ~150× oversized: half the cells summed into one bulk, sitting about +5 above the rest after log1p.
  - This broke the control-based R (`mean_difference_controls_only`, whose AUROC fell from 0.93 to 0.61 under pseudobulking) and hid bulking's benefit for R.
  - Pseudobulking already worked for pbls without it (run 2: 0.6–0.75).
- **A fixed 1e3 target then crushed pbls through the pseudocount.** On 1 bulk it went from 0.32 to 0.04 (run 3). That is also why run 3 made pbls look like it failed at high dropout.
- **Bulk normalising to median depth fixed both.** Bulking now helps R and pbls.
- **The target depth sets the pseudocount's weight.** Scaling the target by k is the same as dividing the pseudocount by k.
  - Too low compresses log-fold changes.
  - Too high turns zeros and small counts into outliers. 1e7 hurt both pbls and R (run 4).
  - Median depth makes the pseudocount ≈ 1 raw count.
  - Normalise at the stage you analyse. One normalisation step must anchor to raw depth.
- **Log base is irrelevant.** It is a global constant.
- **Theory, no runs:**
  - The delta method gives the variance-stabilising transform g = ∫dμ/σ(μ).
    - Poisson noise gives √.
    - Multiplicative noise gives log.
    - NB noise gives acosh, which a shifted log approximates.
  - α is not estimated per gene: the estimates are noisy and absorb biology. A trend or a global α is used instead.
  - At bulk-level counts the αμ² term dominates. The noise is then effectively multiplicative, so log is standard for bulks (limma-voom, DESeq2 vst).
  - Parked: Pearson residuals, count models, α from control cells.

## 3. Cell- vs read-weighted bulks, and naming

- **Cell- vs read-weighted bulks (run 8, paired).**
  - Identical at dispersion 0.1.
  - At dispersion 10, read-weighting gives pbls +0.03 and cell-weighting gives R +0.04.
  - Both effects are small, so the default is no cell normalisation, for simplicity.
- **Run 5 vs run 7.** The gap between run 5's cell-weighted pbls (0.63) and run 7's read-weighted (0.54) came from different dataset draws. Every run simulates fresh datasets, so comparisons across runs are unpaired.
- **Naming.** "Cell normalised" means before bulking, "bulk normalised" after. The current code key is `read normalised`; the rename comes later, in its own commit, without a fallback.
  - For single cells, bulk normalisation is cell normalisation, which is why a separate cell normalisation step may not be needed.
- **Sum, average and bulk normalisation.**
  - Summing raw counts, averaging them, and summing then bulk normalising all give the same weights within a bulk: each read counts once, so deeper cells weigh more.
  - They differ only in the per-bulk scale. Averaging divides by the number of cells; bulk normalisation divides by the total reads.
  - Averaging fixes differences in cell count, such as the oversized control, but not differences in mean depth between bulks.
- **Bulking helps R** (run 7). With raw log1p, single cells vs 2 bulks:
  - Dispersion 0.1: 0.31 vs 0.38.
  - Dispersion 10: 0.21 vs 0.42.
  - Z-scores close the gap only at dispersion 10 (0.40 vs 0.44). At dispersion 0.1 bulking is still worth +0.1 (0.30 vs 0.40).

## 4. Transforms and origin (runs 7–8)

- **Z-scores split into centring and scaling.**
  - Scaling gives all of R's gain: on single cells at dispersion 10, R goes from 0.21 to 0.40. Centring is an exact no-op for R.
  - Centring gives pbls's small loss: −0.054 ± 0.010 on 2 bulks at dispersion 0.1. Scaling does nothing for pbls.
- **Where the origin of Y sits for pbls.** Ordering: raw log1p > control-subtracted > centred. All differences are small, ≤ 0.01 at dispersion 10.
  - Log-fold changes are about equal to raw at SNR ≤ 1 (SNR 1: 0.68 vs 0.66). They cost a little at high SNR (−0.05 ± 0.02 at SNR 1e4).
  - Dropping the controls without subtracting is roughly neutral and never hurts.
  - Decision: use log-fold changes. Performance is about equal, and it is the space the model is built for.
  - Caveat: real data has fewer control cells. Subtracting a noisy control mean adds a shared offset to every sample. Subsampling controls is a possible later test.
- **Bulks per perturbation.** 2 bulks score at least as well as 5 throughout. 2 bulks is the headline case.

## 5. The simulator (`genespider/+datastruct/scdata.m`)

- **Generative model.** X = G·P + Gaussian noise is a log10 fold change. Counts = round(10^X × baseline), where the baseline is a per-cell lognormal around gene means drawn from NB(1, negbin_prob), plus clusters. So log counts = log-fold change + log baseline.
- **SNR sets two things:** the Gaussian noise and the baseline's lognormal spread (∝ 1/SNR).
- **Baseline counts are low.** Checked on run 8's control cells at SNR ≥ 1, dispersion 0.1:
  - Median gene mean ≈ 0.8.
  - About 50% of genes have mean < 1.
  - About 30% of genes are all-zero.
  - Genes that are flat everywhere are filtered, and benchmarking harmonises the networks, so filtered genes don't count as misses.
  - Bulks sum about 90 cells, so log1p ≈ log at bulk level. Low-count log1p distortion does not explain the cost of log-fold changes.
- **Performance vs SNR.**
  - pbls falls off a cliff below SNR 1. At SNR 0.1, R wins clearly (0.22 vs 0.07 at dispersion 0.1).
  - Both pbls and R decline mildly towards SNR 1e4. This is unexplained and likely simulator-side; rounding/dither explains at most a small part. The thread is closed.
  - The "easy" data case (dispersion 0.1, SNR 0.5) sits on pbls's cliff. It may need recalibrating later.

## Code changes (uncommitted)

- **`src/grn_code/functions.py`**
  - `normalise()` takes a number, `'median'` or False. True raises.
  - `transform()` gained `'centred'` and `'scaled'`.
  - `compute_differences()` gained `'drop controls'` and raises on unknown options.
- **Configs** for data_cases, factorial, lasso_cv_density and parameter_cross: cell normalised True → 1e3.
- **`src/grn_code/preprocess_simulated_data_and_networks.py`:** fix for the cascading-options bug in `update_datasets`.
- **`analyses/snr_transpose/`:** configuration (run 8), `analyse_transpose.py`, `ridge_vs_bulks.py`, `indirect_edges.py`, `plot_run8.py`, this file.

## Open or parked

- Review the noise-as-ridge and transpose derivations.
- Recalibrate the easy data case.
- Subsample control cells.
- Rename `read normalised` → `bulk normalised`.
- Benchmark other existing methods with pseudobulk: LASSO and Bayesian, in both orientations.
- CV-chosen ridge.
- Estimate α from control cells.
- Try count models (e.g. PLNnetwork).
- Try a sqrt transform.
