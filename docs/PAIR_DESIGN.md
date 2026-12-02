# Target-separated model discrimination

The local experimental-design methods in the preceding experiments can
fail when the pilot calibration is weakly identified. This study replaces
local sensitivities with finite, nonlocal contrasts.

## Exact finite optimization problems

Let p_j be a finite library of Heston parameters, C_jk the price of
candidate contract k, and w_j the one-year variance target. With independent
known Gaussian quote variances sigma_k^2 and binary quote selection x_k,
define

    d_jl(x)^2 = sum_k x_k (C_jk-C_lk)^2/sigma_k^2.

Select pairs with target gap Delta_jl=|w_j-w_l| at least delta>0.
For each pair, Proposition 3 in THEORY.md gives exact binary minimax
absolute-error risk R_jl(x)=Delta_jl Phi(-d_jl(x)/2).

The first policy maximizes the minimum squared distance over all selected
pairs subject to sum x_k=b, x_k binary. Introduce a real variable z and
linear constraints d_jl^2>=z. This is a mixed-integer linear program.
If the solver is optimal to tolerance, no equal-budget design has a
larger minimum distance on the specified pair library.

The second policy directly minimizes max_jl R_jl(x). For any proposed
risk level R>0, the feasibility constraints are linear in x:

    d_jl^2 >= 4 [Phi^{-1}(R/Delta_jl)]^2
             whenever R < Delta_jl/2.

Pairs with R>=Delta_jl/2 are automatically feasible. Use bisection in
log risk, preserving a feasible incumbent and an infeasibility lower
bound. The starting lower bound follows from the fact that a pair
cannot obtain more information than its own b largest contributions.
If an MILP solve is undecided, stop without updating the infeasible
bound. Check every returned integer subset by recomputing its achieved
risk. The bracket is numerical to solver tolerance, not an exact
rational certificate.

This objective minimizes a lower bound on the worst risk over the
selected pairs. It does **not** minimize or give an upper bound for
the full many-model estimation risk, and excluding smaller target
gaps changes the objective.

## Frozen synthetic design example

Library: 30 distinct parameter vectors constructed from:

* initial variance {0.03,0.05,0.08};
* initial variance drift {0.015,0.035};
* kappa {0.4,0.8,1.5,3,6};
* theta=v+a/kappa; common xi=0.45 and rho=-0.65.

Candidate contracts: 11 strikes 75:5:125 at six maturities
0.02,0.08,0.25,0.5,1,2 years, spot 100, rate 3%.
There are 372 pairs whose absolute variance gap is >=0.004.
An eight-contract design budget and independent Gaussian noise SD
0.10 dollars are fixed.

The maximin design's minimum squared Mahalanobis information is
143.6599, versus 35.0777 for the fixed uniform grid, 84.6343 for
local D-optimal selection, and 6.6117 for local c-optimal selection.
HiGHS reports optimality with relative gap zero. The direct pair-risk
optimization finds the same subset, with achieved risk about
4.934455e-12 and a numerical optimum bracket of relative width
5.24e-5. The tiny risk reflects highly separated finite-library
models under the stipulated noise, not continuous calibration risk.

Seven of the eight selected contracts have two-year maturity, which
is consistent with the short-maturity identifiability theorem.
The design is conditional on the assumed candidate set, cost model,
noise, target and library. Different liquidity or quote-noise
assumptions can change the optimal contracts.

## Out-of-library testing

First, a nearest-library Gaussian likelihood estimator is evaluated
on 100 noise replicates per model, plus eight entirely held-out
parameter configurations. The in-library RMSE can be extremely small;
held-out RMSE is much larger (around 0.01 variance units) because
the finite grid is an approximation. This is a deliberate test of
the gap between finite design optimality and continuous inference.

A separate experiment holds the design fixed and performs continuous
five-dimensional constrained calibration on twelve held-out models.
Eight share the design library diffusion parameters, while four
also alter xi and/or rho. Three independent noise draws per model
are common across each policy. The common vanilla holdout comprises
strikes 77.5,82.5,...,122.5 at 0.15,0.375,0.75,1.5 years and is
disjoint from all candidate contracts. Compare the six fixed or
random policy types on true one-year expected variance and
held-out vanilla pricing. No design is reoptimized on test outcomes.

This is a synthetic controlled experiment under a common model family,
not real-market evidence. The finite scenario library was constructed
before the out-of-library evaluation; it is not a posterior probability
distribution, and its assumptions may be violated by actual markets.

### Continuous calibration results

| Policy | Variance-target RMSE | Mean common vanilla holdout RMSE ($) | Fit success |
|---|---:|---:|---:|
| Maximin | 0.004589 | 0.149554 | 83.3% |
| Uniform | 0.002342 | 0.077174 | 100% |
| D-optimal | 0.001172 | 0.063008 | 100% |
| c-optimal | 0.002712 | 0.167163 | 100% |
| Near-ATM | 0.004111 | 0.177005 | 100% |

Each policy has 36 fits; three fixed random draws are reported in
the raw results. All estimates including six maximin fits that
reported non-convergence are retained. The D-optimal baseline is
strongest, despite the finite-library maximin optimum. The latter
concentrates in long maturities and is poorly conditioned once the
other model parameters are allowed to adjust. These results demonstrate
that finite-model discrimination is not equivalent to continuous
identification or unbiased estimation.

## Exploratory coverage follow-up protocol

After observing that negative transfer, define a new exploratory
policy on an extended scenario library. Retain the original 30
models and add 32 fixed-seed Latin hypercube draws spanning v0,
kappa, initial variance drift, xi and rho. Compare unconstrained
maximin and maximin with a requirement of at least two quotes
in each of maturity groups <=0.25, (0.25,1], and >1 years.
Keep the total budget at eight. Use four new test models with
different diffusion parameters and four new noise realizations each.
This is a separately seeded exploratory response to previous findings,
not a preregistered confirmatory comparison.

### Coverage follow-up results

The extended library contains 62 models and 1,670 target-separated
pairs. HiGHS reports optimality to tolerance for both designs;
the coverage-constrained minimum information was 54.6031 versus
58.8225 unrestricted. Thus some finite-scenario discrimination
was sacrificed to diversify maturities. On the fresh test models:

| Policy | Variance-target RMSE | Mean common holdout RMSE ($) | Fit success |
|---|---:|---:|---:|
| Extended maximin with coverage | 0.001798 | 0.089859 | 100% |
| Extended maximin unrestricted | 0.002528 | 0.087351 | 100% |
| Original maximin | 0.004626 | 0.119856 | 75% |
| D-optimal | 0.001562 | 0.067717 | 100% |
| Uniform | 0.002215 | 0.078908 | 100% |
| c-optimal | 0.003919 | 0.184877 | 100% |

There are 16 fits per policy. The new coverage policy reduced RMSE
by approximately 61.1% relative to the original maximin on these
fresh trials, and all fits reported convergence. D-optimal selection
still performed best. The results illustrate a design tradeoff rather
than claiming a globally superior method. The sample is small and the
follow-up design was formed after seeing the previous negative result.
