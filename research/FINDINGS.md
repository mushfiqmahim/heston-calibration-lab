# Preliminary findings

## Summary

An exact fit is not sufficient evidence that a stochastic-volatility model
is well identified. This study asks whether a limited collection of vanilla
option observations can be chosen specifically to improve valuation of a
path-dependent target. We independently implemented European Heston pricing,
weighted calibration, Monte Carlo simulation, and local experimental design.

The main experiment compared five policies on 48 common noisy synthetic
surfaces. A fixed strike/maturity grid attained the lowest sampled target
RMSE ($0.03547); a conventional target-oriented design was worse ($0.04127).
A separate 16-trial follow-up found that a scenario-ensemble extension
improved on the single-pilot design, but not on the random baseline.
Sparse calibration profiles demonstrated materially different feasible
mean-reversion estimates and larger observed barrier price ranges.

## What is supported

* The European engine reproduces the Black–Scholes zero-vol-of-vol case and
  recovers known parameters in a noise-free synthetic fit.
* In the controlled profile example, the loss criterion could not distinguish
  sampled values across the entire allowed mean-reversion interval.
* Local target-specific selection is not automatically robust to weakly
  identified pilot models.
* The ensemble extension warrants independent replication.

## What is not supported

* A claim of consistent c-optimal or ensemble superiority.
* A globally certified exotic price bound.
* A general confidence-interval guarantee for sparse nonlinear calibration.
* Evidence that the model outperforms alternative market models.
* An inference about realized profits or deployable hedging performance.

## Proposed confirmatory experiment

Freeze the ensemble strategy before running new seeds. Allocate a common
holdout grid disjoint from every eligible calibration panel. Vary quote
budgets (6, 12, 18, 24), market noise, generating parameters and target payoffs.
Use stratified paired comparisons; report unconditional numerical failures
and the sensitivity to parameter-box bounds, ridge and Monte Carlo resolution.
Validate European prices against QuantLib and market calibration on licensed
European-style option data. Only then assess whether the contribution merits
a manuscript submission.
