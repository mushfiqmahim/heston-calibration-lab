# Preliminary findings

## Mathematical identifiability contribution

[Theory note](THEORY.md) gives five propositions with working proofs (internally audited, not independently reviewed), including an
explicit common-noise short-maturity coupling bound, its refined O(T^2)
version for matched initial variance drift, a finite-sample two-point
minimax risk lower bound, and exact parameter identification from
idealized variance instruments or exact short-time transform derivatives.
Originality and external mathematical review remain open.

For the explicit matched-drift pair (v0=0.04, xi=0.45, rho=-0.65,
kappa=0.5 or 4, theta=0.10 or 0.0475), the one-year fair continuous
variance strikes are 0.05278368 and 0.04565934. The nine one-day near-ATM
vanilla calls differ numerically by at most $0.00001578; refined Fourier
quadrature differs by at most $0.00000000000031 in this calculation.
Under independent Gaussian $0.10 quote noise the analytic stopped
coupling bound implies minimax annualized variance absolute error
at least 0.00350134, or 98.3% of the two-model half-gap. This is a
mathematical lower bound under the specified two-model observation
experiment; the smaller observed numerical price difference is not
treated as a certified price error bound.

## Model misspecification experiment

We then generated synthetic option prices from Heston plus independent
compensated normal log jumps (Bates-style), and fitted ordinary Heston
to the same sparse and full panels. The true annualized expected log
quadratic variation is integrated variance plus jump intensity times the
second moment of the log jump. This differs from the log-contract
functional under jumps: these are deliberately reported separately.
There are 60 final fits, all with reported optimizer convergence.

| Jump intensity per year | Full-panel holdout RMSE ($) | Full-panel log-QV RMSE |
|---:|---:|---:|
| 0 | 0.01375 | 0.000331 |
| 0.5 | 0.04406 | 0.002804 |
| 1.5 | 0.06851 | 0.005970 |

Each row aggregates ten fits across two generating regimes and five
independent quote-noise draws. Even with all 44 calibration quotes,
omitted jumps lead to a materially larger error in the log-QV target.
This is a controlled misspecification example, not an estimate of actual
SPX market risk or empirical trading performance.

## Summary

An exact fit is not sufficient evidence that a stochastic-volatility model
is well identified. This study asks whether a limited collection of vanilla
option observations can be chosen specifically to improve valuation of a
path-dependent target. We independently implemented European Heston pricing,
weighted calibration, Monte Carlo simulation, and local experimental design.

The main experiment compared five policies on 48 common noisy synthetic
surfaces. A fixed strike/maturity grid attained the lowest sampled target
RMSE ($0.03547); a conventional target-oriented design was worse ($0.04157).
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

## Frozen-policy replication

The ensemble mechanism was kept fixed and evaluated with seed 720461.
Three generating regimes, two Gaussian noise levels and five repetitions
give 30 paired panels; nested budgets of 12 and 18 give 360 final fits.
An independent common vanilla test grid is disjoint from the 44 candidate
quotes, so vanilla RMSE is directly comparable. The original pilot and
follow-up are not pooled into this replication.

The strongest Asian RMSE at 12 quotes was random ($0.02762), and at 18
quotes was uniform ($0.02442). Ensemble Asian RMSE was $0.03749 and $0.03169
respectively. The earlier exploratory improvement over the single-pilot
design did not establish reliable superiority. The ensemble's 18-quote
barrier RMSE ($0.01535) was lower than the single-pilot design ($0.05132),
but barrier was a secondary transfer target and absolute differences can
contain Monte Carlo discretization and sampling effects. Bootstrap intervals
are conditional on the fixed simulation draws and regimes.

## Nonlinear uncertainty search

The five-dimensional Asian extrema attempt used a fixed optimization
simulation and a separate 48,000-path evaluation stream. The candidates
selected as minimum and maximum reversed order on evaluation; several
optimizations also failed to reach feasibility. We retain the diagnostics
rather than treating these results as bounds. This shows the importance
of objective noise and solver stability in exotic uncertainty searches.

A deterministic follow-up uses the risk-neutral fair variance-swap strike,
E[integral(v_t dt)]/T, which has an exact formula in Heston. Multistart
constrained optimization searches the same near-calibration set without
Monte Carlo noise. These are feasible witness intervals after refined
quadrature, not globally certified extrema or formal confidence sets.

## Proposed next experiment

Freeze the ensemble strategy before running new seeds. Allocate a common
holdout grid disjoint from every eligible calibration panel. Vary quote
budgets (6, 12, 18, 24), market noise, generating parameters and target payoffs.
Use stratified paired comparisons; report unconditional numerical failures
and the sensitivity to parameter-box bounds, ridge and Monte Carlo resolution.
Validate European prices against QuantLib and market calibration on licensed
European-style option data. Only then assess whether the contribution merits
a manuscript submission.
