# Coverage-valid uncertainty sets under Gaussian quote errors

This note distinguishes a confidence set from a local calibration profile.
Numerical extrema of a likelihood region are **inner witnesses** unless
global outer bounds are proved. No formal coverage attaches to the
previous 3.84-loss-increase profiles. The methods below establish finite-
sample coverage for explicit observation models.

## 1. Known covariance, exact mean vector

Let Y=C(p)+epsilon, epsilon~N(0,Sigma), Sigma positive definite and
known, with n observed vanilla prices. Define the residual confidence set

    A(Y) = {p: (Y-C(p))' Sigma^(-1)(Y-C(p)) <= chi2_(n,1-alpha)}.

At the true p, the statistic has exactly the chi-square distribution
with n degrees of freedom, regardless of dimension or local
identifiability of p. Thus p is in A with probability 1-alpha.
The projection [inf_A w, sup_A w] covers the true w with at least that
probability. This is not a likelihood-ratio chi-square approximation.
Projection may be empty on some samples. An optimizer that finds only
some feasible points cannot guarantee coverage of its reported range.

## 2. Exact rank-calibrated finite-library likelihood tests

For a finite candidate library p_1,...,p_M, whiten every model mean
mu_j=Sigma^(-1/2) C(p_j). For model i the LR statistic is

    L_i(Y)=||Y_white-mu_i||^2-min_j ||Y_white-mu_j||^2.

Under model i, Y_white=mu_i+Z, Z~N(0,I). With d_ij=mu_j-mu_i,

    L_i=max_j [2 Z'd_ij-||d_ij||^2].

Simulate B independent copies of this null statistic, independently
of the observed noise. The rank p-value

    (1 + number of simulated statistics >= observed L_i)/(B+1)

is super-uniform under model i by exchangeability (ties are conservative).
Keep candidates with p-value greater than alpha, and project their
target values. This gives marginal coverage at least 1-alpha when
the true model is in the library and its supplied price vector is exact.
There is no multiplicity penalty for membership of the single true model.
Reusing the simulated calibration draws across observations does not
give simultaneous coverage; the guarantee is marginal over the draws.
No such guarantee holds when the truth is outside the library.

## 3. Outer projection on continuous parameter cells

Cover a parameter region by closed cells B_i and anchors p_i. Suppose
deterministic quote bounds b_ik satisfy

    |C_k(p)-C_k(p_i)| <= b_ik for all p in B_i.

If anchor prices are computed numerically, the bound must also include
a verified absolute numerical error allowance. Define

    R_i = sqrt(b_i' |Sigma^(-1)| b_i)

with elementwise absolute value. A residual vector inside the
confidence ellipsoid for any true p in B_i implies

    ||Sigma^(-1/2)(Y-C(p_i))|| <= sqrt(chi2 quantile)+R_i

by the triangle inequality and the quadratic box bound. Accept every
cell satisfying this condition and project its entire target range.
The union is an outer cover of A. Its projected interval therefore
has finite-sample coverage at least 1-alpha, conditional on the
deterministic price and target enclosures being valid.

The triangle bound is conservative. A stronger necessary condition
uses the dual norm: for any vector a with a'Sigma a<=1,

    inf_{|d|<=b_i} ||Sigma^(-1/2)(Y-C(p_i)-d)||
       >= a'(Y-C(p_i))-sum_k |a_k| b_ik.

Choose a=Sigma^(-1)(Y-C(p_i))/||Sigma^(-1/2)(Y-C(p_i))||
when the denominator is nonzero, and also use signed normalized
coordinate directions. A cell can be discarded if any of these lower
bounds exceeds the chi-square radius. Intersecting these necessary
conditions with the triangle criterion preserves coverage.
This is an inexpensive dual bound, not the exact distance to the
box or a claim of the tightest possible interval.

## 4. A linear price modulus via drift relative entropy

For the matched-drift subfamily v0=v>0, a=kappa(theta-v) fixed,
xi>0 and |rho|<1 fixed, assume every admissible parameter satisfies

    kappa theta > xi^2.

This is stronger than the Feller condition. Write d=kappa theta-xi^2>0
for an anchor p, and let another member differ by delta in kappa.
We derive a linear price bound in |delta|, sharper in cell width
than the square-root coupling bound in THEORY.md.

**Inverse variance moment.** The CIR generator satisfies, for f(x)=1/x,

    L f = kappa f-d f^2 <= -kappa f+kappa^2/d.

Apply Itô to exp(kappa t) f(V_t) stopped before exiting [1/m,m],
take expectations, and let m increase. Strict positivity and
nonexplosion of CIR, Fatou's lemma, and the generator inequality imply

    E(1/V_t) <= exp(-kappa t)/v
                 +(kappa/d)(1-exp(-kappa t)).

Combine with the exact first moment E V_t=theta+(v-theta)exp(-kappa t).
Setting A=theta-2v+v^2*kappa/d, we obtain

    E[(V_t-v)^2/V_t] <= A(1-exp(-kappa t)).

A is nonnegative (indeed theta>xi^2/kappa and the bound is of a
nonnegative expression).

**Relative entropy.** Represent W=rho B+sqrt(1-rho^2)Z, with B,Z
independent Brownian drivers. To change variance drift by
delta(v-V), shift the B drift by delta(v-V)/(xi sqrt(V)),
and compensate the Z drift by minus rho/sqrt(1-rho^2) times
that shift, preserving the stock drift. Stop before V leaves
[1/m,m]. Both shifts are bounded on the stopped domain, and
Girsanov's theorem applies there. The relative entropy of the
reference Brownian path law with respect to the tilted law is
one half the expected squared shift integral, since the stochastic
integral has zero mean under the reference law. By data processing,
the same expression bounds the entropy of stopped stock/variance
path laws. The new stopped process has the alternate model law
by uniqueness in law on the positive compact domain. Consequently
Pinsker gives stopped total variation at most

    |delta|/(2 xi sqrt(1-rho^2))
       * sqrt(A [T-(1-exp(-kappa T))/kappa]).

As m increases, exit probabilities go to zero under both models
(both are strictly positive and nonexplosive on finite horizons);
for bounded put payoffs the stopped expectation differences converge
to original differences. Since a put payoff takes values in [0,K],
its discounted price gap is bounded by K exp(-rT) times the
stated total-variation bound, capped at 1. Calls have the same price
gap by parity. This proves the claimed price modulus. One may use
either endpoint as anchor when the condition holds. No claim is
made for the entire Heston parameter box outside this subfamily.

The same argument extends to variable initial drift a and
mean-reversion kappa with fixed v,xi,rho. The drift difference is
delta_a-delta_kappa(V-v). Minkowski's inequality in L2(dt x P)
for the weighted drift difference gives the price modulus

    K exp(-rT) min(1, (|delta_kappa| sqrt(Q)+|delta_a| sqrt(J))
                                /(2 xi sqrt(1-rho^2))),

where Q=A[T-(1-exp(-kappa T))/kappa] and
J=(kappa/d)T+(1/v-kappa/d)(1-exp(-kappa T))/kappa.
Use maximum half-widths for rectangular drift cells. When a>0,
the target is decreasing in kappa and increasing in a, so extrema
are opposite corners. This permits a two-dimensional confidence cover.

For an interval of kappa use its midpoint and maximum half-width
as |delta|. Since w(H)=v+a h(kappa,H), w is monotone for fixed
nonzero a, and its exact cell range is given by endpoint targets.
The implementation applies both the box and directional rejection
conditions. Quadrature refinement alone is not a rigorous error
enclosure; the numerical experiment uses an explicitly declared
1e-5 dollar buffer and reports the refinement disagreement.

## 5. How quote correlation changes the statistical threshold

For two models observed under the same known covariance, set
D^2=(C-C')' Sigma^(-1)(C-C'). The exact binary risk formula
Delta Phi(-D/2) is unchanged after whitening. If the covariance's
smallest eigenvalue is uniformly bounded away from zero, the earlier
upper bound D^2=O(n tau^(2 alpha)) is preserved. The converse
independent-noise oracle argument need not hold.

For example, repeat one contract n times with common shock variance
fraction gamma in (0,1) and marginal variance sigma^2:

    Sigma=sigma^2[(1-gamma) I+gamma 11'].

If its mean gap is d, the information is

    D^2=n d^2/[sigma^2(1-gamma+n gamma)].

This follows by applying the inverse covariance to the all-ones
eigenvector. For fixed gamma>0, information saturates at
d^2/(sigma^2 gamma), even as n grows. In contrast, price-gap
directions orthogonal to the common shock have covariance eigenvalue
sigma^2(1-gamma). Thus correlation can penalize redundant quotes
while amplifying price contrasts; it is inappropriate to apply the
independent-noise additive MILP objective unchanged.

## 6. Controlled experiments

The finite-library study fixes 30 candidate models, independent
noise between expiries and 40% common-shock variance within each expiry.
There are 100 observations per true candidate and 100 per each of
eight off-library models, for each of two panels. The rank-LR tests use
1,999 simulated null draws per candidate. Report empty intervals
separately, and width conditional on a nonempty interval.

The continuum study fixes v=.04, a=.03, xi=.2, rho=-.65 and
kappa in [.4,6], where the strict inverse-moment condition holds.
It uses non-grid truth values, twelve kappa settings with 100
replicates each, and the same within-expiry correlation model.
The short panel has ten quotes at .02 and .08 years; the spread
panel has twenty at .02, .25, 1 and 2 years. The theoretical
coverage guarantee is conditional on exact or bounded-error prices.
Numerical experiments do not prove the declared quadrature buffer.

### Results

| Panel / method (in-library) | Target coverage | Mean nonempty width |
|---|---:|---:|
| Short, residual | 94.90% | 0.006335 |
| Short, rank-LR | 95.60% | 0.003862 |
| Full, residual | 95.23% | 0.000344 |
| Full, rank-LR | 98.37% | 0.0000053 |

The apparently excellent full-library intervals are misleading outside
the discrete model grid: in 800 off-library observations, full-panel
target coverage was zero for both tests. The residual set was always
empty, while the rank-LR set was nonempty but did not cover the target.
For the short panel off-library rank-LR coverage was only 6%. This is
why continuous outer enclosures and model adequacy checks matter.

| Continuum panel (4,096 cells) | Coverage | Mean nonempty width |
|---|---:|---:|
| Short, unbuffered grid | 94.75% | 0.008995 |
| Short, directional outer cells | 95.42% | 0.008985 |
| Spread, unbuffered grid | 94.33% | 0.002194 |
| Spread, directional outer cells | 98.92% | 0.002703 |

With 1,024 cells, the spread-panel triangle cover width was 0.005849;
the finer directional cover reduces observed width by about 53.8%,
while retaining coverage in this experiment. The numerical price
refinement difference was at most 1.67e-11 dollars over tested anchors,
much smaller than the declared numerical buffer; there is still no
certified quadrature bound. These are synthetic simulations conditional
on the one-dimensional family, not an empirical market confidence report.

The joint-drift experiment varies kappa in [.4,6] and a in [.015,.04]
with fixed v=.04, xi=.15, rho=-.65, using 8,192 cells and six
out-of-grid parameter pairs (100 replicates each). Both panels have
100% observed coverage, but the spread-panel directional outer
interval width is 0.015485, versus 0.002795 for the unbuffered grid.
The enclosure is too conservative at this resolution. This motivates
tighter price bounds and adaptive subdivision rather than claiming
general five-parameter coverage with tight intervals.

An [analytic Fourier error budget](FOURIER_ERROR.md) now controls
truncation and quadrature discretization under exact point evaluations.
It has not yet been applied to every grid anchor, and directed
rounding and nodal-value enclosures remain outstanding.

The independent-noise maximin design also weakens under within-expiry
correlation: minimum pair information is 143.66 under independent
noise, 51.70 with 40% shared-expiry shock variance and 53.56 with 80%.
At 80%, the original D-optimal design's minimum information is 57.87.
These results depend on the chosen covariance structure; correlation
does not monotonically reduce information in every direction.

Detailed trial records are compressed CSV files in results/ and can be
read using pandas or any gzip-compatible CSV reader.

## Literature context

Rank-calibrated simulation tests are classical; see Dufour (2006),
[Monte Carlo tests with nuisance parameters](https://doi.org/10.1016/j.jeconom.2005.06.007).
The contribution here is their application with explicitly stated
Heston model-library assumptions and the analytic continuous-cell
price-enclosure argument; no novelty claim is made.
