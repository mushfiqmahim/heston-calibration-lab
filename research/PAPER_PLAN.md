# Working manuscript plan

**Provisional title:** Exact identification and noisy short-maturity
non-identification in Heston stochastic volatility: sharp two-model
separation rates and consequences for calibration design

## Draft abstract

We study the distinction between structural identification and
statistical recovery of a long-horizon variance target in the Heston
model. An algebraic argument reconstructs all five parameters from
the first four maturity derivatives of the exact log characteristic
function, including cases with vanishing initial variance drift or
correlation. In contrast, two models sharing the initial variance,
initial variance drift and volatility diffusion can have nearly identical
short-maturity vanilla quotes while implying different expected
integrated variance at a fixed future horizon. We derive explicit
coupling bounds and establish sharp separation orders for the supremum
of vanilla price discrepancies in a shrinking near-money strike window:
second order in maturity when correlation is nonzero and five-halves
order when it vanishes. These rates yield corresponding two-hypothesis
Gaussian minimax separation thresholds. Controlled computational
experiments examine the implications for calibration, finite-scenario
quote selection and model misspecification. Mixed-integer optimal
discrimination on a finite model library need not yield effective
continuous calibration, as shown by held-out synthetic parameter
experiments. All results depend on specified model and noise assumptions;
market-data validation and independent proof review remain open.

## Proposed paper structure

1. Introduction and relation to short-time implied-volatility asymptotics,
   calibration risk, statistical decision theory, and model discrimination.
2. Heston setup, assumptions, and algebraic structural identification
   (THEORY.md, Proposition 5).
3. Common-noise coupling and nonasymptotic option quote bounds
   (THEORY.md, Propositions 1–2).
4. Sharp rate theorem, analytic scaled Riccati expansion, zero-correlation
   refinement, Fourier domination and static replication (SHARP_RATE.md).
5. Minimax risk and exact variance-instrument identification
   (THEORY.md, Propositions 3–4 and SHARP_RATE.md).
6. Numerical verification, short-time exponent comparison, nonlinear
   calibration profiles and variance-target witness intervals.
7. Finite-library maximin and exact worst-pair-risk design, continuous
   held-out calibration, and omitted-jump stress test.
8. Empirical protocol, limitations, and conclusion.

## Claims requiring review before submission

* Check each localization and dominated-convergence step with a
  stochastic-calculus expert, and the precise comparison of the
  matched-drift asymptotic rates with existing implied-volatility
  expansions (especially Forde–Jacquier–Lee).
* Conduct comprehensive literature review on Heston structural
  identification and minimax lower bounds. Existing well-known
  calibration risk and short-maturity results must not be represented
  as new mathematical discoveries.
* The sharp statistical threshold is established only for a two-model
  experiment, independent Gaussian noise, bounded strikes and an
  oracle design on an idealized continuous strike domain. No claimed
  global five-parameter minimax estimation rate.
* The numerical mixed-integer optimization certificates are to
  solver tolerance and the objective is restricted to a finite
  hypothesis library. Continuous-model failures are substantive
  negative evidence, not excluded observations.
* Two official historical data demonstration snapshots have been analyzed.
  Obtain licensed representative data and publication permissions before
  treating them as a broad empirical validation; do not claim trading performance.
