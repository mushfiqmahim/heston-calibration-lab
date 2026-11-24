# Analytic Fourier truncation and discretization error budgets

See [INTERVAL_CERTIFICATION.md](INTERVAL_CERTIFICATION.md) for the
subsequent interval implementation that also encloses floating-point
nodal evaluations, conditional on the arithmetic backend.

The mathematical error bound below is for exact nodal values and exact
arithmetic. Verified floating-point enclosures of those nodal values
are still needed for a fully certified implementation.

## Lewis integral and tail envelope

Write Y=log(S_T/K), F=S0 exp((r-q)T), and
psi(u)=E exp((1/2+iu)Y). The half-shift Fourier inversion is

    C = S0 exp(-qT)
        - K exp(-rT)/pi * integral_0^infty Re psi(u)/(u^2+1/4) du.

This follows by Fourier transforming exp(-|y|/2) and multiplying
by exp(y/2), which gives min(1,exp(y)).
The true-martingale assumption gives E exp(Y)=F/K.

Use independent Brownian drivers B and Z with
W=rho B+sqrt(1-rho^2)Z; let I=integral V_s ds.
Conditional on the B path the independent stock Brownian component
is Gaussian with variance (1-rho^2)I. If
g=E[exp(Y/2)|B], the conditional characteristic modulus is exactly
g exp(-u^2(1-rho^2)I/2). By conditional Jensen and Cauchy-Schwarz,

    |psi(u)| <= sqrt(F/K) sqrt(E exp(-(1-rho^2)u^2 I)).

The remaining expectation is the real CIR integrated-variance Laplace
transform L(s). Its real Riccati solution is

    d=sqrt(kappa^2+2 xi^2 s)
    E=exp(-dT), den=d+kappa+(d-kappa)E
    B=-2s(1-E)/den
    A=(2 kappa theta/xi^2)[log(2d/den)+(kappa-d)T/2]
    L(s)=exp(A+B v0).

Since L is decreasing in nonnegative s, for cutoff U>0 and |rho|<1,

    tail_price_error <= exp(-rT) sqrt(F K) / (pi U)
                        * sqrt(L((1-rho^2)U^2)).

Here integral_U^infty 1/(u^2+1/4) du <= 1/U. This bound
remains valid for CIR parameters violating the Feller condition.

## Simpson discretization envelope

Derivatives of psi with respect to real u are bounded by moments
M_j=E[|Y|^j exp(Y/2)]. For j>=1,

    |y|^j exp(y/2) <= (2j/e)^j (1+exp(y)).

Indeed divide by 1+exp(y), bound by |y|^j exp(-|y|/2),
and maximize over |y|>=0. Thus M_j<=(2j/e)^j(1+F/K);
M_0<=sqrt(F/K). This also justifies differentiation under the
expectation up to fourth order.

For h(u)=1/(u^2+1/4), factor the denominator as
(u-i/2)(u+i/2). Leibniz's rule gives

    |h^(j)(u)| <= (j+1)!/(u^2+1/4)^((j+2)/2).

Consequently the fourth derivative of f=Re(psi)h has decreasing envelope

    E4(u)=sum_(j=0)^4 binom(4,j) M_(4-j) (j+1)!
                       /(u^2+1/4)^((j+2)/2).

On a Simpson panel starting at u with total width b,
the absolute integral error is <= b^5 E4(u)/2880.
Let scale=K exp(-rT)/pi and request dollar tolerance epsilon.
Choose every panel width no greater than one and satisfying

    b^4 <= 2880 epsilon/[2 scale E4(u)(u+2)^2].

Then its price error is at most
(epsilon/2) b/(u+2)^2, which is at most
(epsilon/2) integral_u^(u+b) (1+x)^(-2) dx.
Summing disjoint panels gives discretization error <=epsilon/2.
Choose U by doubling until the analytic tail envelope is <=epsilon/2.
The combined analytic budget is <=epsilon.

## Numerical checks and remaining certification gaps

Four contracts were evaluated at requested tolerance 1e-5 dollars.
The analytic error budgets ranged from 2.44e-6 to 3.87e-6 dollars,
requiring 1,748 to 6,414 panels. Observed differences from a separately
refined probability-inversion price were less than 9e-9 dollars.

These observations support the implementation; they do not certify
floating-point point evaluations or reference prices. Roundoff,
numerical summation, cancellation in the complex transform, and exactness
of the computed upper bounds still require directed rounding or interval
arithmetic. The expensive Simpson route has not been used for the
earlier confidence-grid simulation, which retained its declared buffer.
