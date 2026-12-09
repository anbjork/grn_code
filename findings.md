# snr_transpose: findings so far

Status as of 2026-11-27. Simulated single-cell data (GeneSPIDER v2 `scdata.m`), 180 cells per perturbation, ~27,000 control cells, 150 genes. "pbls" = lsco on pseudobulks. "R" = `mean_difference`, the knockdown response. Numbers are AUPR gain at SNR ≥ 1 unless stated. Paired comparisons use the same datasets.

Runs are archived in `outputs/snr_transpose__runN/`. Run 8 and its figures are in `outputs/snr_transpose/` (`run8_figures/`, made by `plot_run8.py`).

Later changes are appended in date order under **Update log** at the end. They may add to or reverse what the sections above say.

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
  - **Dropped (2026-12-01).** The halving is in count, not share: pbls's false positives are just as indirect (~0.63 vs ~0.62 for R; ~12% among all non-edges). pbls makes fewer errors overall, so this doesn't show that inversion removes indirect edges specifically. Old run 2 data, three methods only.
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

## Update log

### 2026-11-28: reruns, pipeline changes, simulation seeds

**Reruns started (2026-11-27, evening).** data_cases, then parameter_cross, with the preprocessing above. Fast methods, plus BiGSM in both; LASSO (densities 0.3, 1, 10) in data_cases only.
- Easy data case and the parameter_cross template moved from SNR 0.5 to SNR 1, the top of pbls's plateau.
- Plots show one preprocessing per method, fixed in `src/grn_code/preferred_preprocessing.py`. It is imported by the plotting scripts, not a pipeline step.
  - Least squares (lsco, BiGSM, LASSO): 2 bulks, no transform, log-fold changes.
  - Transposed variants: single cells, z-scores.
  - Other methods: 2 bulks, z-scores. mean_difference, the z-score methods and correlation are also shown on single cells, for comparison.
- `lasso_T_density` now returns both orientations.
- `update_datasets` consumes its input list, which halves peak memory in preprocessing.

**Where the time goes (data_cases timings).** Per dataset:

| Method | Single cells | 2 bulks |
|---|---|---|
| BiGSM | 70–175 s | ~15 s |
| LASSO | 60–190 s | ~12 s |

The pipeline crossed every option for every method. So bulk-only options (control subtraction) multiplied the single-cell datasets too, and about 10 of data_cases' ~23 hours went to results that aren't plotted.

**Pipeline changes (in effect from the parameter_cross run on).**
- **Grid lists.** `preprocessing_options` can be a list of dicts, each expanded separately and then combined, as in scikit-learn's `ParameterGrid`. Duplicate combinations, unknown or missing keys, and non-list values raise at the start of `run_pipeline`, before simulation.
- **Inference filters.** An `inference_functions` entry can be `(function, {option: [values]})`, using the config option names.
  - At the start, a filter must use known keys and configured values (`1` doesn't match `True`), and must match at least one combination.
  - During inference, a filter matching zero datasets logs a WARNING and skips that method, so unattended runs finish everything else.
  - parameter_cross runs BiGSM only on its preferred combination (1 of 4), about 2 h instead of 8.
- **Pseudobulking rewritten (`bin_bulk`).**
  - Bulks per group = min(requested, cells in the group). Split as evenly as possible; no minimum bin size.
  - The old minimum of 5 cells per bulk made groups under 10 cells fall back to 1 bulk, the conditioning-limit case. That hit parameter_cross's cell counts 2 and 5. It also put the remainder in the last bulk.
  - Cells are assigned to bulks at random, without a seed, so the simulator's unlabelled clusters can't line up with bulks.
  - The label is the requested number. The old code labelled by the last group in the loop: the control group, which by luck gave the requested number.
  - New metadata column `pseudo_bulk min cells`: the smallest bulk, 1 for single cells.
  - data_cases (180 cells → 90/90) splits the same as before. data_cases itself was not affected by today's changes.

**Simulation seeds: duplicate datasets.**
- In data_cases' simulations, 3 pairs of replicates were bit-for-bit identical, in both network and counts: easy 7/8, hard 5/6, hard 7/9. No pairs crossed data cases.
- Cause: `rng("shuffle")` seeds from the clock in hundredths of a second (measured: the seed advances about 100 per second). Workers launched together reached the `rng` call within the same 10 ms.
- So data_cases effectively has 9 independent replicates for easy and 8 for hard. Its error bars are slightly too narrow, but the results hold.
- Earlier runs (snr_transpose runs 1–8, and older analyses) used the same mechanism and probably have some duplicates too. Not checked.
- Fix: Python draws a seed per job from OS entropy (`secrets.randbits(32)`) and `simulate.m` sets `rng(seed)` per job. The seed is recorded as `rng_seed` in the dataset metadata. Tested: same seed → identical data, different seed → different data.

**Perturbation-dependent cell loss.** scanpy filtering can remove most cells of a perturbation. In data_cases easy replicate 0, perturbation G127 went from 180 to 12 cells (median 144). With 2 bulks that gives bulks of 6 cells. `pseudo_bulk min cells` now makes such cases visible in the results.

**Cell QC cutoffs removed (in effect from the parameter_cross run on).** `scanpy_preprocess` dropped cells below the 10th percentile, over the whole dataset, of genes detected and of total counts. Knocking down a highly expressed gene lowers its cells' total counts, so the cutoff removed cells by perturbation effect.
- Worst case: data_cases easy replicate 0, where G127 is 15.5% of a control cell's counts, kept 7% of its cells. Cell loss tracked the knocked-down gene's share of counts (ρ = −0.43) and the perturbed cells' total counts (ρ = 0.53).
- The simulator makes no empty droplets or dead cells, which is what such filters exist for. Zero-count cells are still removed after HVG selection, and flat genes later.
- Now all cells are kept (one cell of 54,000 dropped in hard 9). data_cases still ran with the old filter.

**Open, added today.**
- Check older runs for duplicate seeds, if their conclusions depend on the replicate counts.
- Possibly look at which perturbations lose cells in scanpy filtering, and why.
- HVG selection (top 100 of 150 genes, seurat_v3 over all cells) is the same kind of inherited real-data step. It drops a third of the genes and, with them, their perturbations. The dropped regulators act as hidden confounders for the remaining 100 genes. Review whether to keep it.
  - **Decided: keep it.** Unlike the cell filter, which distorted the signal within perturbations, HVG selection sets which part of the network is modelled. Real data always models a small subset with hidden regulators: often a few hundred of ~20k genes, and broad knockdown screens lose most targets to filtering or cell death. Cutting the reference to the same genes makes indirect edges through dropped regulators count as false positives, as they would in reality. A fixed 100 genes also keeps network size, and so the AUPR baseline, constant across conditions; filtering only flat genes would let size vary with dispersion and SNR. The selection is dominated by the 27,000 control cells, so the perturbations' influence on it is probably weak.

### 2026-11-29: results of the reruns, and the ridge path

**data_cases results.** Mean AUPR gain over replicates, preferred preprocessing. (The duplicate replicates were left out of this table by a throwaway script; from now on duplicates stay in.)

| Method | Easy | SNR 0.015 | Dispersion 70 | Hard |
|---|---|---|---|---|
| BiGSM | 0.72 | 0.00 | 0.01 | 0.00 |
| LSCO (AUROC 0.97 easy) | 0.70 | 0.00 | 0.01 | 0.00 |
| LASSO, density 10 | 0.44 | 0.00 | 0.01 | 0.00 |
| R / z-score, 2 bulks | 0.41 | 0.005 | 0.24 | 0.00 |
| R / z-score, single cells | 0.31 | 0.12 | 0.10 | 0.01 |
| Transposed variants, single cells | ~0.27 | ~0.11–0.12 | ~0.08–0.09 | ~0.01 |

- Highest AUPR seen in this project, about twice the old peak (~0.35).
- Single-cell z-score improved over the old runs (SNR 0.015: ~0.03 → 0.12; dispersion 70: ~0.06 → 0.10). Likely causes: median-depth normalisation and the removed cell QC.
- At dispersion 70, LSCO.T on bulks (0.055) beats LSCO (0.008), consistent with noise-as-ridge.

**LASSO density counts the diagonal.** The density target counts self-loops, and a gene's own knockdown is its strongest predictor. At density 0.3 about 25 of 28 nonzeros are on the diagonal, at density 1 about 70 of 100. The benchmark drops the diagonal, so densities 0.3 and 1 keep only a handful of off-diagonal edges. Their high top-k accuracy (precision of at most k predictions) is precision over ~3 edges per network. Fix: count only off-diagonal entries.

**parameter_cross results** (bulks only, so the transposed variants fall back to bulks with z-scores).
- Least squares (BiGSM, LSCO) lead at SNR ≥ ~0.2, ≥ ~25 cells, and dropout < ~0.75; peak ~0.75 at SNR 1. z-score leads below.
- Curves are much tidier than in the old graphs: the large, seemingly systematic swings are gone.
- BiGSM vs LSCO across SNR: BiGSM is ahead mainly in the transition zone (+0.07 at SNR 0.1, +0.04–0.06 at 0.2–0.3). Both collapse at the same point, ~0.05, where bulked z-score still gets 0.16. Its L2 term helps where variance starts to bite but is far too weak for low SNR.
- LSCO.T on bulks rises and falls with SNR: AUPR gain peaks at 0.052 at SNR 0.07, down to 0.009 at 100 (AUROC 0.71 → 0.60). Explained by the ridge path below.
- Top-k accuracy (k = number of true edges) and AUPR gain give near-identical curves. With K = P, precision = recall at the cutoff (R-precision in information retrieval, known to track average precision closely). Top-k is raw precision and AUPR gain subtracts the random baseline, hence the small offset at low values. **Decided:** AUPR gain replaces top-k accuracy as a main metric in the paper, alongside AUROC.

**Heavy tails break bulks at low SNR (read-only check on data_cases, replicates 0–4).** Raw counts, one ~90-cell bulk per perturbation, crude effect matrices scored as networks (raw AUPR, both orientations, the better one kept; baseline ~0.014). Script: scratchpad `heavy_tail.py`, not kept.

| | Easy | SNR 0.015 | Dispersion 70 | Hard |
|---|---|---|---|---|
| Share of a bulk's gene sum from its largest cell (median) | 0.03 | 0.73 | 0.26 | 0.83 |
| AUPR, bulk log-fold change | 0.27 | 0.017 | 0.17 | 0.016 |
| AUPR, same, top 2 cells per gene dropped | 0.27 | 0.035 | 0.14 | 0.024 |
| AUPR, single cells, mean log1p difference | 0.22 | 0.096 | 0.05 | 0.027 |
| AUPR, single cells, / control SD | 0.17 | 0.125 | 0.08 | 0.023 |

- At SNR 0.015 one cell carries ~73% of a bulk's count, in controls too (0.69), so it comes from the baseline noise. The knocked-down gene ranks ~63rd of 150 in its own column on bulks, near the top on single cells.
- It's a tail, not a few outliers: dropping the top 2 cells only partly recovers.
- Sum-then-log (bulks) is an arithmetic mean, dominated by the tail; log-then-average (single cells) is geometric-mean-like and robust to it. But sum-then-log is what rescues dropout. The same choice that helps one noise type hurts the other.
- **Decided:** z-score is presented on both bulks and single cells from now on.
- New pseudobulk designs that handle both are out of scope for this paper (existing methods only, and they risk being tailored to this simulator).

**The ridge path: one knob from least squares to z-score.** Notation: Y genes × samples, P[j, s] = −1 if sample s has j knocked down, A Y = −P, A[i, k] = effect of k on i.
1. Least squares: Â = −P Yᵀ(YYᵀ)⁻¹ (lsco). Ridge: Â = −P Yᵀ(YYᵀ + λI)⁻¹.
2. With Y = X + E (noise variance σ²), YYᵀ ≈ XXᵀ + nσ²I and P Yᵀ ≈ P Xᵀ in expectation. Noise is ridge regression on the clean data with λ = nσ². Only for noise in the predictors (errors-in-variables); noise in the response doesn't enter the Gram matrix.
3. As λ → ∞, Â ∝ −P Yᵀ. Entry (j, i) is the mean difference of gene i under knockdown of j, i.e. evidence that j regulates i, stored where A has "i regulates j". So the limit is the total effects G = A⁻¹, transposed. On z-scored Y it is the z-score method.
4. So lsco (λ = 0) → Gᵀ (λ = ∞). Lsco.T's limit is the mean difference in the right orientation. Z-score sits at maximum shrinkage: maximal bias (indirect edges), minimal variance.
- **Many vs few samples.** The expected noise is a stabilising ridge; its fluctuation is what inversion amplifies. Marchenko–Pastur: noise eigenvalues spread over σ²(1 ± √(g/n))². Single cells (g/n ≈ 0.003): 0.90–1.11, a near-uniform ridge, so lsco degrades gracefully towards Gᵀ. 2 bulks (g/n = 0.5): 0.09–2.9, lumpy, so weak directions blow up and all predictions get scrambled.
- **Bulking and ridge strength.** Relative to the signal, the accidental ridge is ~σ²/(b·signal²) for bulks of b cells: it weakens linearly in b.
- **Explains:** lsco.T winning on noisy single cells; lsco on single cells being bad (a good answer, transposed); bulking flipping it; lsco.T rising then falling with SNR (at high SNR the ridge vanishes and lsco.T is just A transposed); z-score's robustness; BiGSM helping only in the transition zone (and in its own orientation, strong shrinkage would pull it to the wrong orientation).
- **Dispersion 70** reaches the same regime by another route: bulks of few counts have a low effective SNR, and 2 bulks means few samples, so least squares falls and z-score survives.
- **LASSO's strong-penalty end is marginal screening.** The first variables on the LASSO/LARS path are those with the largest |Xᵀy|. A very sparse LASSO keeps the top few marginal effects: the L1 counterpart of the infinite-ridge limit.
- Ridge and truncated SVD are both spectral filters inside the inverse (weights sᵢ/(sᵢ² + λ), or 1/sᵢ for the top k and 0 beyond), so the estimate stays in gene space.

**Open, added today.**
- **LSCO declines at very high SNR.** AUPR gain 0.744 ± 0.031 (SE) at SNR 1, then 0.686, 0.641, 0.638, 0.603 ± 0.035 at 2, 5, 10, 100; BiGSM similarly. AUROC keeps rising slightly (0.966 → 0.974), so it's the top of the ranking that loses precision. Not a network-size effect (n_TPs ~220–250, no trend). Hypothesis: with the accidental ridge gone, least squares fits the model misspecification (counts and log1p aren't the linear model) exactly. Test: lsco with a small explicit ridge on the existing high-SNR preprocessed data.
- **Size of LSCO.T's peak shift.** Old single-cell peak at SNR ~1, bulk peak now at ~0.07: the direction fits the 1/b ridge scaling, but the shift (~10–15×) is smaller than b ≈ 90 suggests. Prediction to test: lsco.T on single cells in parameter_cross peaks near SNR 1 again.
- Fix the LASSO density to count off-diagonal edges only.
- Recalibrate data_cases: soften the intermediate cases so they don't all collapse to "only z-score works", while keeping the SNR × dropout × bulking interaction.
- Add single cells to parameter_cross (grid lists, filters so only z-score-type and transposed methods run on them).

**Ideas for future methods (not this paper).**
- Perturbation-aware random forests (GENIE3-like): leave out the target's own knockdown cells, add perturbation indicators. Low variance like marginal statistics; won't filter indirect edges. Haven't found an existing one.
- Early-LARS-path scoring on purpose. TIGRESS (Haury et al., 2012) already does LARS with stability selection for GRNs, so check it as an existing method first.
- A z-score that picks bulks or single cells automatically from a ground-truth-free heavy-tail statistic (the largest-cell share). The same statistic can tell which regime real data is in.
- Pseudobulk designs robust to both dropout and heavy tails (trimmed or winsorised sums, log of smaller bulks).
- lsco.T with a large but finite ridge (c ≈ 10). It is the marginal estimate minus a first-order correction for indirect effects, so it undoes some of the infinite-ridge shrinkage rather than adding more. Beat mean difference by 0.11–0.17 (see the ridge path below); untested against z-score at low SNR.

### 2026-11-29 (later): ridge checks, LASSO fix, single cells in parameter_cross, data_cases levels, GENIE3 orientation

**LSCO's decline at high SNR is partly a missing ridge.** Read-only check on parameter_cross: lsco with an explicit ridge, λ = c × mean eigenvalue of YYᵀ, 2 bulks, log-fold changes. Mean AUPR gain (SE ~0.02–0.03):

| SNR | c = 0 (lsco) | 0.001 | **0.01** | 0.1 | 1 |
|---|---|---|---|---|---|
| 0.5 | 0.694 | 0.701 | 0.721 | 0.589 | 0.104 |
| 1 | 0.744 | 0.749 | 0.763 | 0.596 | 0.101 |
| 10 | 0.638 | 0.652 | 0.695 | 0.569 | 0.114 |
| 100 | 0.603 | 0.623 | 0.675 | 0.566 | 0.106 |

- A small ridge (c = 0.01) helps everywhere and most at high SNR (+0.07 at SNR 100), so the SNR 1 → 100 drop shrinks from 0.14 to 0.09. Consistent with the hypothesis, but it explains only about 40% of the decline. The rest is still open.
- c ≈ 0.01 is best at every SNR, which fits BiGSM's small edge over LSCO.

**The ridge path, measured.** Same data, lsco.T (the right orientation at the marginal end):

| SNR | c = 0 | 0.1 | 1 | **10** | 100 | 1000 | ∞ (−P Yᵀ) | mean_difference (pipeline) |
|---|---|---|---|---|---|---|---|---|
| 0.5 | 0.017 | 0.128 | 0.509 | **0.612** | 0.506 | 0.451 | 0.443 | 0.453 |
| 1 | 0.011 | 0.143 | 0.514 | **0.559** | 0.421 | 0.367 | 0.360 | 0.372 |
| 10 | 0.010 | 0.123 | 0.449 | **0.534** | 0.453 | 0.418 | 0.412 | 0.423 |
| 100 | 0.009 | 0.105 | 0.430 | **0.513** | 0.433 | 0.400 | 0.390 | 0.404 |

- **Confirms the theory:** as λ → ∞, lsco.T converges to the pipeline's mean difference (within ~0.01), and lsco falls to ~0.1, the transposed-marginal pattern.
- **New:** lsco.T at a large but finite ridge (c ≈ 10) beats pure mean difference by 0.11–0.17. Expanding (G + λI)⁻¹ ≈ (I − G/λ)/λ, a large finite ridge is the marginal estimate plus a first-order correction for indirect effects. At high SNR plain lsco with a small ridge is still best (0.76 vs 0.56). Whether a large-ridge estimator beats z-score at low SNR is untested. That's a method idea, not for this paper.

**data_cases levels.** Calibrating to crossover points would make methods look equal there, which hides the contrasts. Chosen instead from the parameter_cross curves (mean AUPR gain, bulks) where the contrasts are clear but not everything bulked is at zero:
- lower SNR 0.05: BiGSM 0.02, LSCO 0.02, bulk z-score 0.18 (single-cell z-score not yet measured in parameter_cross).
- higher dropout 30: BiGSM 0.13, LSCO 0.09, bulk z-score 0.38.
- hard: SNR 0.05 + dispersion 30. Easy unchanged.
- Was 0.015 / 70, where bulked methods were all near zero. SNR 0.1 and dispersion 15 were near crossovers (all methods ~0.2–0.4).
- Data cases' main role may become running the slow methods, which parameter_cross can't afford, at a few representative points.

**GENIE3's orientation (the first transpose mystery).** GENIE3 scores how much gene r helps predict target t across all samples. Target t's variance is dominated by the samples where t itself is knocked down, and the genes that shift in those samples are t's downstream targets. So its responders get the importance and are labelled regulators: the causal direction is flipped. A real regulator's knockdown only moves t by an attenuated amount, so it explains less of t's variance. Same underlying information as the lsco.T mystery (perturbation data says "perturbing j moves i", and marginal readings of that come out in the transposed orientation), but a different mechanism: a regression design issue, not noise. Prediction: genie3.T beats genie3 at all SNRs, unlike lsco.T, which only wins at low SNR. The perturbation-aware random forest idea (leave out the target's own knockdown samples) removes the effect.

**Other changes today (branch `benchmark_improvements`, genesnake branch `offdiagonal_lasso_density`).**
- **genesnake:** `lasso_density` counts only off-diagonal edges; a full network is n − 1 edges per gene. Tested at target 3 on one parameter_cross dataset: 3.00 off-diagonal edges per gene, and 93 of 100 diagonal entries nonzero (no longer counted).
- **Renamed** `read normalised` → `bulk normalised`, no fallback. Outputs from before carry the old key.
- **Plots:** transposed least squares (lsco.T, bigsm_T, transposed LASSO) are left out; still computed.
- **parameter_cross:** a second grid adds single cells (z-scores, no control differences) for the marginal methods; BiGSM stays on its bulk combination. 5 combinations. Line graphs show single-cell variants.
- **findings.md moved to the repo root.** It now covers more than snr_transpose. Paths in earlier entries ("this file" under `analyses/snr_transpose/`) refer to its old location.
- **Line-graph error bars are ±1 SD** (`grouped.std()` in `performance_line_graphs.py`), so they show spread between networks, not uncertainty of the mean.

**Open, added.**
- The remaining ~60% of LSCO's high-SNR decline.
- **Memory for the next parameter_cross run.** simulations.pkl is 28 GB. With two grids, preprocessing holds the scanpy-processed data plus one full copy (an estimated ~40 GB peak, 64 GB available), and the single-cell datasets add ~20 GB to preprocessed_data.pkl, which each inference step loads.
- **External methods in this clone:** DeepSEM, BiGSM, PSGRN (in-tree), regdiffusion, dspin and R `inspre` are available. GENIE3 is missing here (it's in the original clone, not in setup.sh). `preferred()` treats `genie3.T` as transposed (single cells); revisit before running GENIE3.

### 2026-11-30: objectives, identifiability and the complex methods (theory, untested)

**The argument: the objective doesn't identify the target.** Most GRN methods train on a proxy (how well a model reconstructs or explains expression) while the target is the network. "Unsupervised" alone isn't the problem: self-supervised models learn plenty without labels. The problem is when the proxy doesn't determine the target.
- Linear least squares: under its own model the proxy and the target coincide. If A Y = −P holds and the perturbations cover all genes, minimising the fit identifies A.
- Flexible models: many internal structures fit the expression equally well, and the network is read off one of them. More flexibility enlarges that set, so the network that comes out depends on initialisation, architecture and inductive biases more than on the data.
- No signal for model selection: flexible models have many choices (architecture, regularisation, early stopping, learning rate). Supervised learning tunes them against a held-out loss that is the target; here there is none, so choices are made blind or tuned against benchmark gold standards, which quietly overfits to the benchmark.
- Analogue in another field: Locatello et al. (ICML 2019), unsupervised disentanglement is impossible without inductive biases, and unsupervised model selection is unreliable.
- Perturbation response prediction (the supervised sister problem) has an objective that is the target, so flexibility can be used and checked on held-out perturbations.
- Possible paper sentence: "When the training objective does not identify the network, as with reconstruction objectives on observational expression, added model flexibility enlarges the set of equally well-fitting solutions rather than improving the estimate. Without supervision there is also no held-out signal against which to select among them."

**Observational vs interventional data (causal-discovery theory).**
- From observational data, the direct-link skeleton is recoverable in principle: conditional dependence (partial correlation, graphical models, regressing each gene on all others) separates direct from indirect links, which plain correlation can't.
- Edge direction mostly isn't. It is identifiable only under extra assumptions: non-Gaussian noise (LiNGAM), specific nonlinear noise models (additive noise models), or partial orientation through v-structures (PC-type algorithms, assuming no cycles and no hidden confounders). Single-cell data violates most of these: feedback loops, hidden cell-state confounders, dropout and technical noise.
- A fair question to ask of any method that outputs a directed GRN from observational data: which identifiability assumption makes the direction of its edges identifiable?
- Interventions change this: a knockdown cuts the perturbed gene off from its regulators, which is what makes direction recoverable. A method has to model the intervention to use it.
- GENIE3 doesn't use perturbations explicitly, yet isn't at random, while correlation on single cells is. Hypothesis: a tree can isolate the subset of cells where the target is knocked down (a local, nonlinear split), while a correlation across all cells dilutes that subpopulation. A case where nonlinearity helps by reading interventions the method was never told about. Same mechanism as its transposed orientation.

**DeepSEM and RegDiffusion: objectives vs target.** Architectures from memory; check against the papers before writing up.
- DeepSEM (Shu et al., 2021): a variational autoencoder around a linear structural equation model, X = (I − Wᵀ)⁻¹ Z, with neural-network layers around it; the network is read off W. Objective: the evidence lower bound (reconstruct expression, latent close to a Gaussian prior) plus an L1 penalty on W.
  - The objective only sees the distribution of X. For a linear SEM with Gaussian noise, many W give the same distribution; W isn't forced to be acyclic, so even more qualify. L1 picks the sparsest, which needn't be the true one and can have edges reversed.
  - The neural-network layers can absorb structure that would otherwise go through W, leaving W even less determined.
  - It doesn't take P, so knocked-down cells are treated as ordinary variation: interventional and observational data mixed into one distribution the SEM wasn't written for.
- RegDiffusion (Zhu & Slonim): a diffusion model. Expression is gradually noised and a denoiser, with the adjacency matrix inside it, learns to predict the added noise. Objective: denoising error plus regularisation on the adjacency.
  - A denoiser effectively learns the gradient of the log density, so again only the distribution of X is seen, and many adjacency matrices give equally good denoisers.
  - At best it reads conditional dependence ("which genes help predict this gene"), which is symmetric: an undirected structure at most, with arbitrary direction.
  - On single cells that dependence is swamped by cell-level noise (the single-cell correlation baseline is at random), so near-random performance is what the argument predicts.

**Framing: unconstrained flexibility breaks identifiability (added 2026-12-01).** Better than "complex models fail on unsupervised problems". In ML usage "unsupervised" means no labels (density modelling, generative models), and there complex models do well, since the data distribution is observable and checkable on held-out data. The narrower claim: complex models can't be shown to work when the target isn't observable.
- Why least squares on perturbation data gives a meaningful network, in two parts:
  1. Identifiability within the model: with P known and full rank, A Y = −P has one solution, A = −P Y⁻¹; noise blurs it but the best fit is unique and converges. Low complexity means few ways to fit the data without also approximating the network. The known perturbations are essential: without P only the (symmetric) covariance is seen and many A fit.
  2. The parameter means something in the real system: around a steady state any smooth nonlinear system responds linearly to small perturbations, with its Jacobian as the matrix, and the Jacobian's nonzeros are the direct regulatory edges. So the linear model estimates a well-defined property of any such system; it degrades with large perturbations or regime changes.
- Caveat for the paper: GeneSPIDER simulates linear dynamics, so part 2 holds by construction and least squares plays at home. Say so; it is the simplest case. A method that can't recover the network when the data really is linear and the perturbations known has no claim on harder data.
- Flexible models fail part 1 even if their assumptions are sound: the fit spreads over the "network" and everything else, many combinations fit equally well, and in a nonlinear model "the network" isn't even uniquely defined (the Jacobian changes with state; the adjacency matrix is one component among many).
- Nonlinearity itself isn't the problem. Tightly structured nonlinear models (e.g. a nonlinear ODE with fixed functional forms over regulators) can be identifiable, and additive noise models get direction from nonlinearity. What breaks identifiability is unconstrained flexibility. Safer with reviewers.
- Flexibility doesn't supply the structure, and learning from more data doesn't fix it: data improves the fit to what's observed, not the unobservable part. The structure is a prior choice by the modeller.
- An organising question for the benchmark: what in this model, or in the data, pins the network down? Least squares: known perturbations plus a linear model. Z-scores: the knockdown, read directly as marginal effects. PSGRN: partly the perturbation labels. DeepSEM, RegDiffusion: nothing, which matches their near-random results.
- Possible paper sentence: "Least squares on perturbation data has two properties that make its network estimate meaningful: with known perturbation targets, the fit determines a unique network, and that network is the local linearisation (Jacobian) of the underlying dynamics. Flexible models trained to reconstruct expression lack the first: many internal configurations fit equally well, so the adjacency matrix read from them is not determined by the data."

**Possible next steps: two cheap tests of the argument.**
1. Seed stability: train DeepSEM and RegDiffusion several times with different random seeds and compare the learned networks. Similar final losses with little overlap in the top edges would show directly that the objective doesn't pin the network down.
2. Direction test: score each method's network as given and transposed. If direction isn't identified, AUPR(A) ≈ AUPR(Aᵀ). Least squares at high SNR should show a clear asymmetry for contrast.
- Both turn "we think the model is misspecified" into a measured property of the objective: neutral and technical rather than a verdict on the authors. Pairs with the co-author's RegDiffusion rerun (low absolute performance, masked by ratio-to-random metrics) as a partial positive control for our integration.

### 2026-11-30 (later): prediction vs inference (theory; side project)

**The tragedy in one line.** The case for networks is that an interpretable causal model should predict outside the training distribution (new perturbations, combinations). GRN inference then never checks that prediction.

**Prediction vs inference is an old distinction.** Breiman, "Statistical Modeling: The Two Cultures" (2001): the data-modelling culture interprets parameters of a model assumed true, rarely checking fit; the Rashomon effect (many equally good models with different parameters) is the same non-identifiability. Shmueli, "To Explain or to Predict?" (2010): different tasks, different requirements.
- Interpreting parameters in classical linear modelling needs checked fit on the response, diagnosed collinearity, reported uncertainty, and the understanding that the model is an approximation. GRN inference typically skips all of these, and compares parameters to "ground truth" networks. Hence "reference networks": the linear network lives in the model, not in the cell.
- The field started from a prediction problem (how does the cell respond to perturbations?) and lost the response variable that would have kept the inference honest. Perturbation response prediction on held-out perturbations is the classical check.
- Why anything works despite the collinearity: interventions break it. A knockdown moves one gene independently of the others, like a randomised design; observational expression gives a hopelessly ill-conditioned regression.
- Why any GRN method works without supervision: its assumptions. Marginal effects and least squares assume structure that matches perturbation data. Deep learning's inductive biases are generic for gene data; a network component inside a flexible model can be bypassed by the flexible part.

**Inference breaks first, then prediction.** In linear regression, along singular directions vᵢ (singular values sᵢ) of the design:
- coefficient variance ~ σ²/sᵢ², exploding along collinear directions;
- prediction variance at x ~ Σᵢ (x·vᵢ)² σ²/sᵢ². For x from the training distribution (x·vᵢ)² ~ sᵢ², so it stays ~σ²p/n whatever the collinearity; for x in poorly sampled directions it inherits the instability.
- Order of failure as complexity outgrows the data: (1) parameter inference, (2) prediction outside the training distribution (new interventions), (3) prediction within it. Benign overfitting (Bartlett et al., 2020) is the extreme case of (3) surviving.
- GRN inference asks for the most fragile level and evaluates it against an unobservable target. Held-out perturbation prediction tests level 2, where a correct causal network should beat a black box.

**Side project: the three-level test with least squares.** On parameter_cross data across SNR, fit lsco and measure (a) prediction of held-out cells of seen perturbations, (b) prediction of held-out perturbations (via G = −A⁻¹), (c) network recovery (AUPR gain). Expectation: (c) breaks first as SNR falls, then (b), then (a). Would show the three levels directly, and that in-sample fit says nothing about the network.
- Complexity as the axis (added 2026-12-04). The conjecture above orders the failures by rising model complexity; falling SNR is the data-side version of the same ratio. Varying complexity directly, at fixed data, is closer to the original claim and to model selection in linear modelling. LSCO itself has no complexity knob, but its regularised neighbours do: ridge λ (the ridge path from z-score to least squares, measured 2026-11-29) and LASSO density (regulators per gene: variable selection, the closest analogue to choosing how many predictors to include). Measure (a), (b), (c) along the path. Expectation: AUPR gain peaks at moderate complexity and falls first; held-out perturbation prediction falls later; held-out cell prediction keeps improving or plateaus. Check first that LASSO density counts only off-diagonal entries (see 2026-11-29: at densities 0.3 and 1 most nonzeros were self-loops).

### 2026-12-04: DeepSEM on data_cases, and why bulks help it

**Results.** DeepSEM was benchmarked on data_cases under the full 2 × 2 × 2 grid (pseudobulk False/2, transform 2 none/zscores, compute differences False/True; 10 replicates per case). This is the first time it has done better than random here. Mean AUROC / AUPR gain:
- Single cells: random in every case (AUROC 0.49–0.52, AUPR gain ~0).
- 2 bulks: easy 0.54–0.59 / 0.02–0.05; higher dropout 30 0.54–0.59 / 0.02–0.04; lower SNR 0.05 0.49–0.55 / ~0.005; hard ~random.
- Small, but consistent across cases except hard.

**The z-score differences are noise.** DeepSEM's non_celltype_GRN mode (the one we run) z-scores each gene itself, over all values, zeros included (`DeepSEM/src/DeepSEM_cell_type_test_non_specific_GRN_model.py:35`). Our z-scores are a per-gene affine transform applied after bulking, which DeepSEM's own z-scoring removes, so with and without z-scores it gets the same input. The gaps (e.g. easy bulks AUROC 0.55 vs 0.59) are training randomness (random initialisation, shuffled batches). compute differences does change the input, since it drops the control rows; the subtraction alone would be removed too.
- That mode also passes `dropout_mask=None` to the loss, so zeros count as real values. The cell-type-specific modes mask zeros and standardise on non-zero values only; we don't use them.

**Decision: preferred preprocessing is single cells, no z-scores, controls kept.** DeepSEM is published as a single-cell method (scRNA-seq, BEELINE datasets), and it z-scores internally and doesn't ask for control differences. The bulk results are kept for the argument below, not as DeepSEM's headline.

**Why bulks help (speculation, untested).** DeepSEM is a linear structural equation model wrapped in a VAE. Averaging cells into bulks removes count noise, which helps the linear core the same way it helps LSCO. This ties into the 2026-11-30 notes on objectives and identifiability. The network is fitted to minimise expression reconstruction error, not to recover the network, which isn't observable. The flexible parts around the linear core give the model other ways to reconstruct the expression without a good network, so the network can drift. The nonlinearity doesn't add anything for the network. At best the model does what its linear core would do alone, and only once the data is clean enough for that core.

### 2026-12-08: dropout helps single-cell marginal methods (ranking across targets)

**Observation.** In parameter_cross, AUPR gain against zero fraction rises from the lowest zero fractions to ~0.63 for single-cell Zscore, Mean Difference and PSGRN, then falls as expected. No bug: the dispersion arm holds only its own 17 levels × 10 replicates, SNR and cell count fixed, no duplicates, one seed per dataset.
- In GeneSPIDER, dispersion enters only the dropout mask (`scdata.m`, lines 108–120), as the NB zero probability per gene, from the gene's mean. Higher dispersion → more zeros. At dispersion ≤ ~1 the added dropout is near nil; the ~0.45 zero fraction there is rounding zeros.
- Dispersion ≤ 0.5 vs 1–3 (real arm, Mann-Whitney): single-cell Zscore 0.27 → 0.39, Mean Difference 0.28 → 0.39, PSGRN 0.14 → 0.25 (p < 0.001). Bulks flat (p > 0.1); the dip near the low end of the bulk curves is rolling-mean noise (dataset SD ~0.15, window 15).
- Within a dispersion level, zero fraction doesn't predict performance (correlations scattered around zero), so "harder datasets get fewer zeros" doesn't explain it.

**Paired experiment: the zeros cause it.** 10 seeds simulated at dispersion 0.1 and 2.5 with the same `rng` seed. Dropout is the last random step, so network, counts and noise are identical and only the zeros differ (checked). Plus a control: dispersion 0.1 with zeros added evenly over genes, to the dispersion 2.5 zero fraction. Pipeline preprocessing (median, log1p, z-scores, no control differences). AUPR gain:

| | disp 0.1 (45% zeros) | disp 2.5 (62%) | disp 0.1 + even zeros (62%) |
|---|---|---|---|
| Zscore, single cells | 0.260 | 0.327 (up in 9/10) | 0.393 (10/10) |
| Mean Difference, single cells | 0.261 | 0.326 (9/10) | 0.392 (10/10) |
| Zscore, bulks | 0.387 | 0.359 (down in 9/10) | 0.385 (no change) |

**It's the ranking across target genes, not information.** Zscore output is regulators × targets; AUPR ranks all edges together. Replacing scores by percentile ranks within each column (target) removes scale differences between targets; then single-cell Zscore gets 0.35 / 0.34 / 0.37 (no dropout effect left), and the no-dropout case jumps from 0.26 to 0.35. Ranking within rows (regulators) gives 0.20 / 0.23 / 0.25: the effect remains, and useful regulator-strength information is lost. So the regulator order within each target is good; some targets score high across all regulators.

**Mechanism: highly expressed targets resolve indirect effects more precisely.** Per target, the floor (median |z| over non-edges) vs target properties, Spearman, means over 10 seeds:

| | disp 0.1 | disp 2.5 | even zeros |
|---|---|---|---|
| ρ(floor, mean expression) | 0.62 | 0.25 | 0.12 |
| ρ(floor, indirect influence received, from G = A⁻¹) | 0.34 | 0.32 | 0.21 |
| ρ(floor, in-degree) | 0.23 | 0.13 | 0.11 |
| Spread of floors across targets (CV) | 0.24 | 0.15 | 0.15 |
| Share of top 5% edges held by the 10% highest-floor targets | 21% | 15% | 15% |

- Non-edge z-scores carry real indirect shifts (|z| tracks |G| on non-edges, ρ ≈ 0.3–0.4). Highly expressed targets have continuous counts and measure those shifts precisely; weakly expressed ones are mostly 0s and 1s. So high-expression targets score high everywhere and crowd the top of the global ranking.
- A zero costs a highly expressed gene more variance than a weakly expressed one, which evens out precision across targets. GeneSPIDER's dropout lands mostly on low-expression genes, which already have zeros, so it evens out less than uniform zeros: matching the AUPR ordering uniform > disp 2.5 > disp 0.1.
- Indirect effects themselves stay (ρ 0.34 → 0.32 at disp 2.5): the known weakness of marginal methods, not fixed by dropout.
- So it's a shortcoming of the methods (marginal scores not comparable across targets, picking up indirect effects), not of the benchmark code. Part of it comes from the simulator's low counts (rounding zeros make weak genes coarse); plausible in real data, not shown.
- Paper: hard to explain without a lot of supporting analysis. Parked; come back to it if needed. Possible sentence: "On single cells, dropout improves Zscore and Mean Difference. Controlled experiments show the extra zeros make scores comparable across target genes rather than adding information; ranking scores within each target removes the effect."

Scripts (session scratchpad, not kept; copy if needed): `sim_pairs.m` (paired Matlab simulations with the same calls as `simulate.m`), `run_exp.py`, `run_scaling.py`, `run_mech.py`.

### 2026-12-08 (later): configs for a complete run; DeepSEM on z-scores

**Configs reflect a complete run.** data_cases and parameter_cross configs now run every method on 2 bulks and single cells, each on its preferred preprocessing, with LASSO density 10 only. They describe the full design; fitting a run to a specific machine's memory is handled when running.

**DeepSEM's preferred preprocessing changed to z-scores, no control differences** (reverses the 2026-12-04 decision). Nothing in that decision argued against z-scores:
- "No z-scores" was only because DeepSEM z-scores each gene itself, over all values, so ours were redundant: least processing by default. DeepSEM's z-scoring undoes ours (both per gene), so the input is the same, and the 2026-12-04 differences between the two were training randomness.
- "Single cells" chose the headline variant; every method is now shown on both.
- "Controls kept" (no control differences) still holds.

So DeepSEM reuses the z-score combination the marginal methods, RegDiffusion and PSGRN already use, and needs no preprocessing of its own (in parameter_cross, it would otherwise have added a ~21 GB single-cell combination). `preferred_preprocessing.py` lists `deepsem` under the z-score methods. data_cases' existing DeepSEM results cover every combination, so plots now show the z-scored ones.

### 2026-12-09: choosing the ridge strength without ground truth (idea, not this paper)

A collaborator's view: ways to set the ridge strength for GRN inference have been proposed for ~30 years and none work. What we have that bears on it:

- **Empirical optimum.** On 2 bulks, λ = c × mean eigenvalue of YYᵀ with c ≈ 0.01 was best at every SNR from 0.5 to 100 (2026-11-29 table). A fixed relative ridge may be close to a good default, at least in this simulator.
- **Prediction picks the wrong penalty.** In the paused LASSO CV experiment (branch `lasso_experiments`, 2026-11-18), the penalty with the lowest held-out prediction error gave ~60 edges per gene against ~1.4 true, and near-empty networks in the noisier cases. The penalty that predicts best isn't the one that recovers structure best, which is plausibly why prediction-based choices (CV, GCV) fail for GRNs.
- **Hoerl & Kennard's ridge trace** (Technometrics 1970) targets parameter stability instead: take the smallest k at which the coefficient estimates stop changing. That aims at the parameters, which is what structure recovery needs. Known weaknesses: the original is chosen by eye, with no optimality guarantee; later work made automatic versions.
- **Stability selection** (Meinshausen & Bühlmann 2010) is the modern relative: keep what stays stable under resampling. TIGRESS (Haury et al. 2012) does this with LARS for GRNs. As far as we know it regresses targets on regulators from expression alone, without modelling the perturbations, and it hasn't performed well in what we've seen so far.
- **Idea:** combine the two. Stability selection or a ridge-trace criterion on a perturbation-aware least-squares model (LSCO/ridge with known P, resampling cells or bulks within perturbations). The perturbations give the regression its identifiability; stability gives a ground-truth-free way to choose the penalty.
- **Cheap first test:** on the existing c-grid data, compute a data-only stability criterion (ridge trace, or rank stability of the edge scores under resampling of bulks) and check whether it lands near c ≈ 0.01 across SNRs.

### 2026-12-09 (later): least squares vs marginal methods under noise (notes for understanding)

Background for the paper's least-squares vs Zscore/Mean Difference paragraph. Not all of it is for the paper; see the last point.

- **Hoerl & Kennard's error** (Technometrics 1970, setting: y = Xβ + ε, X exact, noise variance σ² in y only). β̂ = (XᵀX)⁻¹Xᵀy, so β̂ − β = (XᵀX)⁻¹Xᵀε, Cov(β̂) = σ²(XᵀX)⁻¹, and the expected squared distance to the truth is its trace: σ² Σ 1/λᵢ, with λᵢ the eigenvalues of XᵀX. The 1/λᵢ come from the inverse; the sum is dominated by the smallest eigenvalues. Small eigenvalues come from correlated (nonorthogonal) predictors, their premise.
- **Eigenvalues and singular values.** With the SVD X = U S Vᵀ, XᵀX = V S² Vᵀ (U cancels, UᵀU = I), so λᵢ = sᵢ². λᵢ is the spread of the samples along eigenvector vᵢ (‖Xvᵢ‖² = λᵢ): small λᵢ means a combination of predictors that barely varies in the data.
- **Per direction (from the decomposition, not in H&K).** β̂ − β = Σᵢ (uᵢᵀε / sᵢ) vᵢ: the error lies along the eigenvectors, with standard deviation σ/sᵢ, so mostly along the weak ones. For parameter j the error variance is σ² Σᵢ vᵢⱼ²/sᵢ².
- **Spread across links is not guaranteed.** It needs the weak eigenvectors to be dense in gene coordinates. Expected (a weak direction is a near-dependence among several genes; knockdown effects propagate), not shown. In LSCO all targets share the same regressors and (YYᵀ)⁻¹, so the same weak directions hit every row of Â, and global edge ranking puts the polluted entries against the true edges everywhere. Check: participation ratio 1/Σⱼ vᵢⱼ⁴ of the smallest singular vectors of the bulk data (1 = one gene, p = perfectly even).
- **The marginal contrast (an analogy, not Zscore itself).** The uninverted Xᵀy has error covariance σ²XᵀX: error scales with λᵢ, not 1/λᵢ, so weak directions add little. Zscore: each score's error is its own measurement noise, standardised by control variability, so scores share a noise scale (imperfectly: see 2026-12-08, indirect effects inflate some targets more). Its cost is a fixed bias from indirect effects. Least squares: no systematic error in principle, but amplified variance. Low noise → least squares wins; high noise → marginal methods win.
- **Not about the numerical route.** QR, SVD or gradient descent give the same estimate and error. The amplification comes from separating the effects of correlated predictors.
- **Errors-in-variables (our case: the noise is in Y, the regressors).** True y = X₀β, observed X = X₀ + E. Then y = Xβ − Eβ: noise in the predictors acts like response noise −Eβ, which goes through the same (XᵀX)⁻¹, so the amplification carries over qualitatively. Differences from H&K: −Eβ is correlated with X, which gives bias. In expectation XᵀX ≈ X₀ᵀX₀ + nσ²I and Xᵀy ≈ X₀ᵀX₀β, so β̂ ≈ (X₀ᵀX₀ + nσ²I)⁻¹X₀ᵀX₀β, ridge on the clean data with λ = nσ². The bias (attenuation) and the accidental ridge are the same effect. Shrinkage factor λᵢ/(λᵢ + nσ²), strongest on weak directions. The average of the noise is a ridge; its fluctuation is what the inverse amplifies (see 2026-11-29, Marchenko–Pastur: lumpy for bulks, near-uniform for single cells).
- **For the paper.** Safe with H&K alone: inversion of the covariance matrix makes the expected parameter error grow with the sum of inverse eigenvalues, large when some are small, as for correlated predictors such as gene expression; marginal methods involve no inversion, which may explain their robustness.
