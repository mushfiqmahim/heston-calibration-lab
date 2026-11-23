# Internal proof audit

This is an internal mathematical review, not an independent expert opinion.
The sharp-rate and confidence arguments have been checked against their stated
assumptions, including cases where the variance may reach zero.

| Step | Check | Limitation |
|---|---|---|
| Shared-noise coupling | Difference diffusion satisfies square-root inequality; local time at zero vanishes by occupation bound | Same initial variance, diffusion parameters and carry |
| Local stopped L2 inequality | Drift matches initially; both paths stopped at common exit from positive corridor | Constants depend on the fixed pair and corridor |
| Exponential exit | Bounded stopped quadratic variation and drift; union bound under shared noise remains valid | Only small enough maturities |
| Scaled Riccati expansion | Matched drift cancels second-order term; third/fourth coefficients obtained by direct recurrence | Fixed Fourier frequency, no uniform analytic expansion asserted |
| Zero correlation | Conditional stock law is Gaussian given variance path; matched integrated-variance means differ at order T^3 | Requires independence of W and B, i.e. rho=0 |
| Fourier domination | Stopped log coupling or conditional integrated-variance Taylor bound controls all real frequencies polynomially | Smooth compact test function required |
| Static replication | Support scales with sqrt(T); integral of absolute second derivative is O(1/sqrt(T)) | Gives supremum over a strike window, not a specific fixed strike |
| Minimax threshold | Gaussian whitening and binary decision risk; upper bound plus oracle lower separation | Nonzero target gap; fixed pair, bounded strikes, known covariance |
| Exact transform identification | All five parameters recovered algebraically, including a=0 and rho=0 | Exact continuum of calls and maturity derivatives; xi>0 |
| Cell price modulus | Stopped Girsanov drift shift preserves stock noise; inverse moment generator bound | Stronger condition kappa theta>xi^2 and common v,a,xi,rho |
| Confidence projection | True parameter is in residual region with known Gaussian covariance; entire feasible cell union retained | Numerical prices require certified error bounds for unconditional implementation-level guarantee |

The short-time coefficient was additionally stress-tested for 24 randomly
constructed matched-drift pairs (including zero initial drift and positive,
negative and zero correlation), three Fourier frequencies and two maturities:
144 comparisons in total. At the finer maturity 0.00005 years the median
relative coefficient error was 0.697% for correlated models and 0.714%
for uncorrelated models. These tests verify finite-time numerical behavior
consistent with the expansion; they are not proofs of its asymptotic claim.

Remaining critical issues:

1. Establish priority against the existing Heston asymptotic literature.
2. Seek independent stochastic-calculus and mathematical statistics review.
3. Construct deterministic quadrature error enclosures, rather than treating
   refinement checks as proof of numerical price accuracy.
4. Extend the continuous confidence method beyond the fixed matched-drift
   subfamily and beyond known Gaussian covariance.
5. Validate quote noise assumptions and the pricing/calibration method with
   licensed real European option data, keeping model-free and Heston-specific
   quantities separate.
