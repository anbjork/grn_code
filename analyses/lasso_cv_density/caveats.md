# LASSO with density chosen by train/test error — caveats and possible failure points

Written 2026-11-18, before the first results. Collected from the design discussion.

## The idea

Fit the perturbation LASSO (same setup as `lasso_T_density`) along a path of alpha values.
Split each dataset's cells into a train set and a test set. Track the error for both sets.
Train error should keep falling as alpha shrinks and the network gets denser. The hope is
that test error reaches a minimum, and that the network at that minimum has about the true density.

## Setup decisions (first round)

- **Regression.** One LASSO per perturbed gene i predicts `-P[:, i]` from all of `Y`.
  Its coefficients form row i of the network. This predicts the perturbation design,
  not expression. We accepted that for now, so only the alpha selection differs from the existing LASSO.
- **Split.** 20% of cells are held out within each perturbation. Every perturbation
  appears in both the train and the test set.
- **One global alpha.** The error is summed over all per-gene regressions.
- **Path range.** The path has to run from an empty network to a full one. Otherwise
  the curves cannot show where the true density falls.

## Caveats

### 1. Predictors are not standardised

sklearn's LASSO does not scale the predictors (Y). Without z-scores, one alpha penalises
genes differently depending on their expression scale. High-variance genes enter the model
at larger alpha than low-variance genes with the same real effect. So the edges selected at
a given alpha depend partly on scale, not only on how strong the regulation is. The existing
`lasso_T_density` has the same property, so comparisons between the two stay fair. But results
may differ between `transform 2 = none` and `zscores` for this reason alone.

### 2. Per-gene regressions under one alpha

- **Errors compare well.** Every target is a 0/1 indicator with about the same number of
  perturbed cells, so per-gene errors are on the same scale and summing them is fair.
- **Emptying points differ.** Each regression has its own alpha at which all its
  coefficients become zero. Under one global alpha, some rows of the network go empty
  while others are still dense. Choosing alpha per gene is a possible future variant,
  but it gives uneven in-degrees.

### 3. Best prediction is not the same as the right network

This is the main expected failure mode. The alpha that is best for prediction tends to
select too many variables.

- **Known result.** Meinshausen & Bühlmann (2006) showed that the penalty that is optimal
  for prediction does not, in general, recover the correct set of variables. It tends to
  include false positives.
- **Stability selection** (Meinshausen & Bühlmann, 2010) was developed in response.
  It refits the LASSO on many subsamples and keeps the edges selected in a high fraction
  of fits. It is a natural next step if the error curves do not give the right density.
- **Noise is in the predictors.** In `Y·A ≈ -P` the noise sits in Y, not in the target P.
  The best predictor of P_i then averages over many genes that each carry a bit of the
  noise-free signal. That model is properly dense without being overfit in the usual sense.
- **Self-prediction.** A perturbed gene's own expression is the strongest predictor of
  its own knockdown. The benchmark excludes the diagonal, so what makes prediction good
  and what makes edge recovery good may pull in different directions.

### 4. Many observations relative to genes

data_cases has about 150 perturbations × 180 cells, which is roughly 27k observations for
about 150 predictors. With that much data, a linear model barely overfits, so test error may
flatten out at small alpha instead of rising again. The minimum would then be flat and poorly
defined, and the chosen network would be dense.

As you put it, "not overfit by the number of data points" is not the same as "not too many
edges". A network that is too dense is a failure of the idea even if no statistical overfitting
happened. We are keeping the observation counts the same as in data_cases on purpose: the method
should work there. Low cell-count cases are an optional diagnostic if the curves come out flat.

### 5. Information leaking from train to test

Every perturbation is in both sets, and cells with the same perturbation are not independent.
So the test set is quite similar to the train set. That makes test error behave much like train
error, which weakens the turn-up we are looking for. Possible fix: hold out whole perturbations
(stratify by perturbation). That does not work directly for the P-target regression, though,
because a held-out perturbation's column of P has no signal in training. It needs more thought
before we try it.

### 6. Range of the alpha path

If the grid stops before the network becomes full, a minimum at the dense end cannot be seen
and the true density may sit outside the plotted range. Check that every path starts at density 0
and ends at (or very near) a full off-diagonal network. Very small alpha also makes the solver
slow to converge. Watch for convergence warnings at the dense end.

## How to read the first results

The key plot shows F1 / precision / recall of nonzero edges, network density (with the true
density marked) and test error against the same alpha axis.

- **The idea works** if the test-error minimum lands near the F1 peak and near the true density.
- **The idea fails** if the minimum is at the dense end, is flat, or lands far from the F1 peak.
  That is caveat 3 or 4 showing up. Next things to try: stability selection, the
  one-standard-error rule, per-gene alpha, or splitting by perturbation.
