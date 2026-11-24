# Interval evaluation of Heston call prices

The earlier FOURIER_ERROR.md derives an analytic error budget for
truncation and Simpson discretization. The new implementation also
encloses the complex characteristic function, quadrature sum, error
budget and elementary functions using outward intervals.

## Safe branch on the half-shift contour

Let w=1/2+iu and a=kappa-rho*xi*w. The discriminant in the Heston
transform is a^2+xi^2(u^2+1/4). Its real part is

    (kappa-rho*xi/2)^2+xi^2[(1-rho^2)u^2+1/4] > 0.

Write d=sqrt(discriminant) with positive real part. Its real and
imaginary components can be evaluated using interval real square
roots only: d_r=sqrt((|discriminant|+Re discriminant)/2) and
d_i=Im discriminant/(2 d_r).

Assume ar=Re a=kappa-rho*xi/2>0. Since Im discriminant=2 ar Im a,
the imaginary parts of a and d have the same sign. Consequently
Re(a conj(d))>0 and g=(a-d)/(a+d) has modulus less than one.
Since Re d>0, e=exp(-dT) has modulus less than one too. The
two operands 1-g and 1-g e have positive real part. Use
log(1-g e)-log(1-g), not an unchecked complex log of their ratio;
these separate logs are continuous and unambiguous on the right
half-plane. At T=0 their difference is zero, fixing the branch.

The code uses explicit real interval sqrt, exp, ln, sine, cosine,
atan2 and complex arithmetic. It checks that the entire interval
of each log operand remains in the right half-plane, and fails
closed when it cannot prove that condition.

## Enclosing the integral

Input decimal strings define exact parameters or parameter intervals.
The approximate binary64 computation merely chooses panel boundaries.
These same binary endpoints are represented exactly by the higher-
precision interval context. The midpoint and widths are evaluated
as intervals; the finite Simpson sum is enclosed term by term.
The analytic fourth-derivative and tail budgets are independently
recomputed with interval arithmetic and added outward. No reliance
is placed on agreement with the non-interval pricer. The computed
upper budget is checked against the requested tolerance.

Binary64 endpoints exported to JSON are widened outward by one
floating-point unit; width is descriptive. The mathematics controls
all three errors (finite-node values, quadrature and truncation),
**conditional on correct elementary-operation enclosure by the
backend**. mpmath 1.3's interval context is experimental; see its
[documentation](https://mpmath.org/doc/current/contexts.html#arbitrary-precision-interval-arithmetic-iv).
This is not an independently audited interval library or formal proof
assistant certificate. The implementation uses explicit real
functions to minimize reliance on less-common complex interval
special functions. Production-quality work should cross-check with
Arb/FLINT or another validated arithmetic backend.

## Fixed-parameter checks

At tolerance 1e-5 dollars, four normalized synthetic contract
enclosures have total widths between 4.88e-6 and 7.75e-6 dollars.
Each independently refined price was inside its enclosure. The
first contract was also evaluated at 50 decimal digits and its
exported bound agreed with the 35-digit calculation.

At fixed fitted market parameters, the engine also enclosed four
representative held-out normalized SPX prices (two per official
Cboe sample). Converting the widths to index points using the
fitted forward-discount scale gave widths below 0.0023 index
points. These check the numerical pricer, not market quote accuracy.

## Full parameter boxes

The same formula accepts a closed interval for **every** Heston
parameter simultaneously, provided the branch and positivity tests
hold throughout the box. Nodal interval integration and uniform
tail bounds then enclose every model in that box under the same
arithmetic assumptions. This is a route to continuous-cell confidence
regions beyond the matched-drift subfamily, rather than a completed
efficient five-dimensional confidence algorithm.

For a test box centered at (0.04,2,0.05,0.45,-0.65), simultaneous
relative half-widths 1e-5, 1e-4, and 1e-3 yielded price enclosure
widths 0.00723, 0.07185 and 0.71853 dollars, respectively.
All 120 independently sampled parameter points were enclosed.
Those sample tests are not a proof; the interval formula supplies
the mathematical enclosure conditional on the backend. The large
width relative to the sampled spans exposes interval dependency.
Adaptive subdivision and centered derivative enclosures are
the next necessary improvements. No globally tight five-dimensional
confidence interval has been produced.

## Centered five-parameter enclosure

For a supported convex box B and midpoint m, let Q(p) be the finite
Simpson price on a single mesh selected for the whole box. Forward-mode
interval differentiation propagates all five partial derivatives through
the explicit complex transform, using the same verified log and square-root
branches. If G_i encloses partial_i Q on B, the fundamental theorem of
calculus along the segment from m to p yields

    Q(B) subset Q(m) + sum_i G_i * (B_i-m_i).

Intersect this enclosure with the direct interval evaluation of Q(B),
then add the symmetric uniform quadrature and tail error. No derivative
bound on the integration remainder is assumed. The algorithm checks
branch conditions and fails closed if they cannot be certified. This is
conditional on the same interval-backend assumptions described above.

At requested tolerance 1e-4, the seven experiments in
`results/centered_interval_check.json` give:

| Case | Relative half-width | Direct width | Centered width | Ratio |
| --- | ---: | ---: | ---: | ---: |
| Moderate | 0.00001 | 0.007339 | 0.0001265 | 58.02 |
| Moderate | 0.0001 | 0.072930 | 0.0008597 | 84.83 |
| Moderate | 0.001 | 0.729777 | 0.0133679 | 54.59 |
| Moderate | 0.005 | 3.721357 | 0.191764 | 19.41 |
| Moderate | 0.01 | 7.704141 | 0.752306 | 10.24 |
| High volatility | 0.001 | 0.201680 | 0.0041759 | 48.30 |
| Zero correlation | 0.001 | 1.004675 | 0.0198513 | 50.61 |

Each case also contains all 80 independently sampled point prices.
The tests are sanity checks, not evidence of formal interval-backend
correctness. The new method improves local dependency inflation; broad
boxes may still require adaptive subdivision, and unresolved cells must
be retained in every outer confidence projection.
