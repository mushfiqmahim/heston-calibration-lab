# Sharp near-money quote separation in matched-drift Heston models

This note strengthens the bounds in [THEORY.md](THEORY.md). The
mathematical arguments are working derivations; they still require
independent review and a comprehensive priority search.

## Theorem: sharp separation rates

Consider two Heston models with the same spot, carry, positive initial
variance v, strictly positive vol-of-vol xi, correlation rho, and
initial variance drift a=kappa(theta-v). Their mean-reversion rates
kappa and kappa' are distinct. Write delta=kappa-kappa' and
beta=rho*xi. All parameters are fixed as T decreases to zero.

There exists a finite L>0 and positive constants c,C such that for
sufficiently small maturity T, the supremum of absolute call-price
differences over strikes

    K = S0 exp(y sqrt(T)), |y| <= L

is between c*T^alpha and C*T^alpha, where

    alpha = 2     if beta != 0,
    alpha = 5/2   if beta = 0.

The upper bound is uniform over every fixed bounded strike set. In
particular, the O(T^2) bound from the stopped-coupling theorem is sharp
in the correlated case, but not in the uncorrelated case.

### 1. Scaled affine-transform coefficient

Put e=sqrt(T), w=iu, and consider the log characteristic function
of Y_T=log(S_T/S0)/e. Rescale the Riccati time to s in [0,1], and put
A0=w^2/2, A1=-w/2, B=beta*w and c0=xi^2/2. The Riccati system is

    dD/ds = A0 + e A1 + e B D + e^2(-kappa D+c0 D^2)
    dC/ds = e(r-q)w + e^2(kappa*v+a)D
    D(0)=C(0)=0.

For each fixed real u the ODE is analytic in e at zero: the solution
at e=0 is D=A0*s, C=0, bounded on a compact time interval. Local
analytic parameter dependence around that solution gives a convergent
Taylor expansion for sufficiently small e, with radius allowed to
depend on u. No expansion uniform in u is assumed.

Writing D=sum_j e^j D_j, coefficient matching gives

    D0 = A0*s
    D1 = A1*s+B*A0*s^2/2
    D2 = B*A1*s^2/2+B^2*A0*s^3/6
         -kappa*A0*s^2/2+c0*A0^2*s^3/3.

Coefficients D0 and D1 are common to both models.
The difference in D2 is -delta*A0*s^2/2, which cancels precisely
against the difference in C2 after multiplication by v. The difference
in D3 is

    -delta (A1*s^2/2+B*A0*s^3/3).

Meanwhile the C3 difference is delta*v*(A1*s^2/2+B*A0*s^3/6).
Thus the log-transform difference F-F', at s=1, satisfies

    F-F' = -e^3*v*delta*beta*w^3/12 + O(e^4).

If beta=0 this coefficient vanishes identically. In this case

    D2 = -kappa*A0*s^2/2+c0*A0^2*s^3/3
    D3 = -kappa*A1*s^2/2+2*c0*A0*A1*s^3/3

and subtracting the fourth-order recurrences yields

    D4-D4' = delta[(kappa+kappa')*A0*s^3/6
                   -c0*A0^2*s^4/3].

The difference in C4 is

    delta[-(v(kappa+kappa')+a)*A0*s^3/6+v*c0*A0^2*s^4/12].

Therefore

    F-F' = -e^4*delta*(a*w^2/12+v*xi^2*w^4/32)+O(e^5).

In either case the first nonzero coefficient is a nonzero polynomial
in w; in particular the fourth-order coefficient cannot vanish
identically, even when a=0, because v, xi and |delta| are positive.
Exponentiating and using F(0)=v*w^2/2 gives pointwise

    (phi_T(u)-phi'_T(u))/e^m -> exp(-v*u^2/2)*P(iu)

where m=3 or 4 according to correlation, and P is the corresponding
polynomial above.

### 2. Upper bound when beta is zero

The correlated upper bound is already proved in THEORY.md.
For zero correlation, W is independent of the Brownian driver B
of V. Conditional on the variance path, the terminal log stock is
normal with mean log(S0)+(r-q)T-I/2 and variance
I=integral_0^T V_s ds. Call and put prices conditional on variance are
the Black-Scholes formula expressed as a function of total variance I.

Let tau be the common positive-corridor exit time from THEORY.md,
with fixed 0<l<v<u. Define bounded surrogate integrals

    I* = integral_0^T V_(s wedge tau) ds
    I'* = integral_0^T V'_(s wedge tau) ds.

They both belong to [lT,uT], and agree with I,I' if tau>T.
The stopped moment estimates from the earlier proof give

    ||I*-vT||_2 + ||I'*-vT||_2 = O(T^(3/2))
    ||I*-I'*||_2 = O(T^(5/2)).

Moreover E(I-I')=O(T^3): the expectation of each variance starts
at v with common derivative a and different second derivative.
The exponential exit bound and finite bounded-time second moments
give E(I*-I'*)=O(T^3) as well, because the stopped-versus-original
expectation error is exponentially small by Cauchy-Schwarz.

For B(x), the discounted Black-Scholes put as a function of total
variance x, the derivative is S0 exp(-qT) phi(d1)/(2 sqrt(x)).
Differentiate it once more using
d1'=-d1/(2x)+1/(2 sqrt(x)). Boundedness of phi, |d1|phi(d1) and
d1^2 phi(d1) gives uniform derivative bounds

    sup_[lT,uT] |B'| = O(T^(-1/2))
    sup_[lT,uT] |B''| = O(T^(-3/2)).

The constants are independent of strike. Linearize both payoffs at
x=vT: by the mean value theorem for the derivative, the difference
of remainders is bounded by

    sup |B''| * |I*-I'*| * (|I*-vT|+|I'*-vT|).

Its expectation is O(T^(5/2)) by the L2 estimates. The expectation of
the linear term is also O(T^(5/2)), using E(I*-I'*)=O(T^3).
The original put prices differ from the surrogate prices by at most
K exp(-rT) times the exponential exit probability. This proves the
desired O(T^(5/2)) upper bound for bounded strikes; apply put-call
parity to pass to calls.

### 3. Uniform Fourier domination

To transfer the pointwise transform expansion to a payoff without
requiring a uniform analytic expansion in u, use coupling.

When beta != 0, the stopped log-price difference is O(T^2) in L1 by
the earlier theorem. The inequality |exp(ix)-exp(iy)|<=|x-y| and
the exit probability give

    |phi_T(u)-phi'_T(u)| <= C (1+|u|) T^(3/2)

for all real u and sufficiently small T.

When beta=0, use the same integrated-variance surrogate and the
conditional characteristic function, which is proportional to
G(x)=exp(Ax), A=(w^2/T-w/sqrt(T))/2. On positive x,
|G'|<=|A| and |G''|<=|A|^2. The argument with the linearization
about vT now bounds the transform difference by

    C[|A| T^3 + |A|^2 T^4 + exp(-c/T)]
        <= C'(1+|u|^4) T^2

for T<=1. This proves the required polynomial domination in both cases.

### 4. Lower bound by a compactly supported test and static replication

Let f be smooth with compact support. With Fourier-transform convention
f(y)=(1/(2 pi)) integral exp(iuy) fhat(u) du, rapid decay of fhat
and the polynomial domination justify dominated convergence:

    [E f(Y_T) - E' f(Y_T')]/e^m
      -> (1/(2 pi)) integral fhat(u) exp(-v*u^2/2) P(iu) du.

There exists a real compactly supported smooth f with a nonzero limit.
Indeed the inverse transform of a nonzero polynomial times a Gaussian
is a nonzero linear combination of derivatives of a Gaussian density;
it defines a nonzero real distribution, so some real test function
has nonzero pairing. Fix such f supported in [-L,L].

Set g_T(s)=f(log(s/S0)/e) on s>0. It is compactly supported in the
specified near-money strike interval and identically zero near zero.
The exact static replication identity is

    g_T(s) = integral_0^infty (s-K)_+ g_T''(K) dK.

Fubini is valid since g_T'' is integrable and E S_T is finite.
Direct differentiation and change of variables K=S0 exp(e*y) show

    integral |g_T''(K)| dK
      = integral |f''(y)/e-f'(y)|/(S0 exp(e*y)) dy
      = O(1/e).

Consequently,

    |E g_T(S_T)-E' g_T(S_T')|
       <= exp(rT) sup_[support] |C-C'| * O(1/e).

The left side has a nonzero leading coefficient of order e^m.
Hence sup |C-C'| is bounded below by a positive constant times
e^(m+1)=T^((m+1)/2). Combine with the upper bounds. QED.

This is a statement about the supremum over a compact standardized
near-money strike window, not about every individual strike. With nonzero
correlation the leading term is a skew effect: it vanishes at the forward
and is largest away from the money, consistent with known small-time
implied-volatility expansions (Forde, Jacquier and Lee 2012). Its
lower-bound constant need not be practically large.

## Statistical consequence: sharp oracle separation threshold

For a fixed matched-drift pair with nonzero variance-target gap Delta,
independent Gaussian quote noise of constant SD sigma and maturity
at most tau_n, the upper bound implies squared Mahalanobis separation
at most O(n*tau_n^(2 alpha)) when strikes are bounded.
The two-model minimax absolute-error risk therefore tends to Delta/2
if n*tau_n^(2 alpha) tends to zero.

Conversely, if n*tau_n^(2 alpha) tends to infinity, the sharp lower
bound ensures an oracle design at maturity tau_n can choose a
near-money strike whose price gap is at least c*tau_n^alpha. Repeating
that observation independently n times leads to Mahalanobis separation
tending to infinity, and the likelihood classifier's risk tends to
zero. If repeated contracts are disallowed, continuity in strike allows
arbitrarily many distinct strikes in a sufficiently small neighborhood
of the maximizing strike, provided the model allows continuous strikes
and independent noise. Neither condition is typical of real exchange
data. At critical scaling, the risk is bounded away from zero for any
bounded-strike design, while oracle designs can be informative.

The exponents are 4 (nonzero correlation) and 5 (zero correlation).
This sharp threshold is for the fixed two-point model experiment and
design class only; it is not a full five-dimensional estimation rate.

## Relation to existing short-time asymptotics

Forde, Jacquier and Lee (2012) derive short-time Heston implied-volatility
expansions; their near-money expansion already exposes variance-drift
and correlation effects. Friz, Gerhold and Pinter (2018) study the
moderate-deviation regime. The proposed contribution here is the
explicit matched-drift separation argument in the sqrt(T) strike window,
its zero-correlation refinement, and the resulting decision-theoretic
threshold. Novelty relative to all prior work is not established.

* [Forde, Jacquier and Lee (2012)](https://doi.org/10.1137/110830241)
* [Friz, Gerhold and Pinter (2018)](https://doi.org/10.1111/mafi.12156)
