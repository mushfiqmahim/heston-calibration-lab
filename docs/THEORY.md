# Short-maturity non-identifiability and long-horizon variance risk

Working mathematical note. The arguments below are independently derived
using standard stochastic-calculus and statistical decision tools; priority
and originality relative to the full literature have not been established.
All claims concern the explicitly stated mathematical observation model.

## Setting

Under the risk-neutral measure, let

    dX_t = (r-q-V_t/2) dt + sqrt(V_t) dW_t
    dV_t = kappa(theta-V_t) dt + xi sqrt(V_t) dB_t
    d<W,B>_t = rho dt

where X=log(S), initial variance v>0, and the parameters are positive except
rho in (-1,1). Assume the discounted total-return stock is a true
martingale for the use of put-call parity. Compare two models with common
v, xi, rho, r, q and initial stock; only kappa and theta may differ.
Write a=kappa(theta-v), a'=kappa'(theta'-v), d=|kappa-kappa'|.
Couple their strong solutions using exactly the same W and B. No Feller
condition is needed for the proof below; the argument is local near a
strictly positive common starting variance.

## Proposition 1: nonasymptotic stability of vanilla quotes

Let M=max(v,theta') and

    Q(T) = |a-a'| T^2/2
          + d [|a'| T^3/6 + 4 xi sqrt(M) T^(5/2)/15].

Then any European put with strike K and maturity T satisfies

    |P-P'| <= K exp(-rT) [Q(T)/2 + sqrt(Q(T))].

The same inequality holds for calls by put-call parity. One can take the
smaller Q obtained by interchanging the two models.

**Proof.** Put D=V-V'. The square-root diffusion satisfies
(sqrt(V)-sqrt(V'))^2 <= |D|. The local time of D at zero vanishes:
by the occupation-density approximation its local time is bounded in the
limit by xi^2 times the integral of
1_{0<|D_s|<epsilon}|D_s|/(2 epsilon), which tends to zero by dominated
convergence. Applying Tanaka's formula, localizing the martingale and
passing to expectations using the standard finite CIR moments gives

    E|D_t| <= integral_0^t [|a-a'| + d E|V'_s-v|] ds.

Here the contribution -kappa|D_s| is nonpositive. Variation of constants
gives

    V'_s-v = (theta'-v)(1-exp(-kappa's))
           + xi integral_0^s exp(-kappa'(s-u)) sqrt(V'_u) dB_u.

Since E V'_u <= M, the absolute first moment is at most
|a'|s+xi sqrt(Ms), by the elementary exponential inequality and Itô
isometry. Integrating twice yields E integral_0^T |D_s| ds <= Q(T).
The coupled log-price difference satisfies

    X_T-X'_T = -1/2 integral_0^T D_s ds
                + integral_0^T (sqrt(V_s)-sqrt(V'_s)) dW_s.

The triangle inequality and Itô isometry bound its absolute first moment
by Q/2+sqrt(Q). The function x -> (K-exp(x))_+ is globally K-Lipschitz:
its derivative, wherever it exists, has magnitude at most K. Discount
and take expectations. QED.

If a=a', the displayed quote bound is O(T^(5/4)). It is a global coupling
bound, rather than a short-time expansion.

## Proposition 2: a sharper O(T^2) bound for matched drift

Assume a=a'. Fix eta in (0,1), lower corridor l=v(1-eta), upper
corridor u=v(1+eta), and let tau be the first exit of either variance
process. Let

    L = max(kappa max(|theta-l|,|theta-u|),
            kappa' max(|theta'-l|,|theta'-u|)).

For T such that eta*v > LT, the probability that either path exits by T
is bounded by

    e(T) = min(1, 4 exp(-(eta*v-LT)^2/(2 xi^2 u T))).

For a fixed T, put lambda=xi^2/(4l), and

    A = d exp(lambda*T/2) * 2 xi sqrt(2u)/3
    B = d exp(lambda*T/2) * sqrt(2) L/2.

Define

    H(T) = (2 A T^(5/2)/5 + B T^3/3)/2
           + sqrt((A^2 T^4/4 + 4 A B T^(9/2)/9 + B^2 T^5/5)/(4l)).

Then |P-P'| and |C-C'| are bounded above by

    K exp(-rT) [H(T)+e(T)].

**Proof.** Up to the common stopping time, each variance's drift has
magnitude <=L and its martingale quadratic variation is <=xi^2 u T.
Exit requires a displacement eta*v, hence a martingale displacement at
least eta*v-LT. The two-sided exponential martingale inequality and
union bound yield e(T).

Write D_s^stop=V_{s∧tau}-V'_{s∧tau}. The stopped reference displacement has
L2 norm <=sqrt(2)Ls+xi sqrt(2us) by the drift bound and isometry.
Since the drift matches initially, the difference drift inside the
corridor is -kappa D -(kappa-kappa')(V'-v). Also

    (sqrt(V)-sqrt(V'))^2 <= D^2/(4l).

Apply Itô's formula to (D^stop)^2. Discard the nonpositive -2 kappa term,
use Cauchy-Schwarz, then set f(s)=sqrt(E[(D_s^stop)^2]). This gives

    f'(s) <= lambda f(s)/2
             + d [sqrt(2)Ls + xi sqrt(2us)]

where division by f=0 is justified by applying the argument to
sqrt(E[D^2]+epsilon) and taking epsilon down to zero.
Integrating the differential inequality and using s<=T gives
f(s)<=A s^(3/2)+B s^2. The stopped log-price difference has first absolute
moment at most

    1/2 integral_0^T f(s) ds
    + sqrt(integral_0^T f(s)^2 ds/(4l)) = H(T)

with equality in the last expression referring to substitution of the
upper envelope for f. On no exit, the stopped and original log prices
coincide. On exit, each put payoff belongs to [0,K] so their difference
has magnitude at most K. Discount, combine the bounds and apply parity
for calls. QED.

For any fixed eta the exit probability is O(exp(-c/T)) as T decreases to
zero. Since H(T)=O(T^2), the bound is O(T^2), uniformly over strikes in a
fixed bounded set. The implementation takes the minimum of this bound
over several pre-specified corridors and the global bound of Proposition 1.
The rate is an upper bound; a matching lower asymptotic rate for exact
prices is NOT proved here (see SHARP_RATE.md for the matching lower bound
over a sqrt(T)-scaled near-money strike window).

## Proposition 3: minimax inference of a one-year variance target

The annualized fair continuous variance-swap strike in Heston is

    w_p(H) = E_p[1/H integral_0^H V_s ds]
           = v + a h(kappa,H)

where h(k,T)=integral_0^T (1-s/T) exp(-ks) ds. For a nonzero matched a,
two different mean-reversion rates produce different w_p(H) at every
fixed H>0, because h is strictly decreasing in k. Let Delta be their
nonzero absolute difference.

Observe n noisy vanilla quotes Y_i=C_i+epsilon_i with independent
epsilon_i~N(0,sigma_i^2), same known positive variances under both models.
For any estimator of w(H), the maximum absolute-error risk over these
two models is at least

    Delta * Phi(-D/2),
    D^2 = sum_i (C_i-C'_i)^2/sigma_i^2.

In fact equality holds in the two-model experiment when the two
hypotheses are known: choose the model with larger Gaussian likelihood
if D>0 (choose the midpoint target if D=0).
The classifier's two error probabilities are both Phi(-D/2). To see the lower bound,
sum the two absolute risks and integrate against the smaller density;
the pointwise triangle inequality gives Delta(1-TV), and maximum risk
is at least half that sum. For equal-covariance normals, whiten and
project onto the mean-difference direction; the total variation is
2 Phi(D/2)-1. Replacing each absolute price difference in D by a proven
upper bound yields a conservative **analytic** risk lower bound.
Alternatively Pinsker gives TV<=min(1,D/2).

**Consequence.** Fix H, the matched-drift pair and quote strikes in a
bounded set. Suppose maximum observed maturity is tau_n->0 and each
noise standard deviation is bounded away from zero. Proposition 2 gives
D^2=O(n tau_n^4). If n tau_n^4->0, the minimax absolute-error risk has
liminf at least Delta/2. More short-dated quotes are insufficient in this
asymptotic regime. This does not apply to a fixed maturity panel with
vanishing noise or to arbitrary real-market noise models. The thresholds
assume quote-noise standard deviations bounded away from zero; if noise
scales with the option premium (proportional to sqrt(tau) near the money),
the threshold n tau^4 becomes n tau^3.

For deterministic quote intervals of common half-width epsilon, if
every model quote difference is <=2 epsilon, midpoint quotes are
compatible with both parameter sets. The worst-case absolute error
from such observations is at least Delta/2 by the triangle inequality.

## Proposition 4: what exact variance instruments would identify

If v is known and w(T1), w(T2) are measured exactly at 0<T1<T2,
with nonzero common initial variance drift, then the drift parameters
kappa and theta are globally identified independently of xi and rho.

Indeed

    (w(T1)-v)/(w(T2)-v) = h(kappa,T1)/h(kappa,T2).

The right side is strictly increasing from T1/T2 (as k->0) to 1
(as k->infinity). To prove monotonicity, the derivative of log h(k,T)
in k equals minus the expectation of s under the probability density
proportional to (1-s/T) exp(-ks) on [0,T]. For T2>T1, the ratio of
the longer- to shorter-maturity unnormalized densities is strictly
increasing on [0,T1), with additional mass above T1. This implies strict
first-order stochastic dominance, and hence the longer density has
larger mean. Therefore the derivative of the log ratio is positive.
The endpoint limits follow directly from the integral or elementary
closed form. The ratio determines kappa uniquely, then
a=(w(T2)-v)/h(kappa,T2), and theta=v+a/kappa. If a=0 the expected
variance curve is constant and does not identify kappa; if v is not
known or observations are noisy the stated exact-identification result
does not directly apply. Vol-of-vol and correlation are not identified
by expected integrated variance instruments alone.

## Literature context

Forde, Jacquier and Lee (2012), [The Small-Time Smile and Term Structure
of Implied Volatility under the Heston Model](https://doi.org/10.1137/110830241),
derive refined short-expiry asymptotic expansions involving variance
drift parameters. The present note takes a different route: an explicit
shared-noise finite-time bound and a two-point decision-theoretic
consequence for a **long-horizon** target. A thorough priority search and
external mathematical review remain necessary before claiming novelty.

## Proposition 5: exact local-maturity identification of all five parameters

Suppose the exact continuum of European call prices is known for each
maturity in an interval (0,epsilon), with every strike K>0. The terminal
risk-neutral law at each such maturity is determined by the call curve
(its one-sided strike derivative recovers the survival function). In
particular the characteristic function of log(S_T/S_0) is known.
Assume v>0, xi>0, kappa>0 and theta>0. Then all five Heston parameters are
uniquely identified, including the zero initial-drift and zero-correlation
cases. This is an ideal exact-data result, not a well-conditioned procedure.

**Proof.** Let z=iu, A=(z^2-z)/2, beta=rho*xi and b=-kappa+beta*z.
The affine log transform is F(T,z)=C(T,z)+v D(T,z), where D(0)=C(0)=0,

    D' = A+bD+(xi^2/2)D^2
    C' = (r-q)z+kappa theta D.

For each fixed real u, the ODE is analytic in T near zero and the log
transform uses the unique branch continuous from F(0,z)=0.
Write F_j(z) for its jth maturity derivative at zero. Differentiating
the Riccati equation at zero gives

    D_1=A
    D_2=b A
    D_3=b^2 A+xi^2 A^2
    D_4=b^3 A+4 b xi^2 A^2.

Consequently

    F_1=(r-q)z+v A
    F_2/A=a+v beta z
    F_3/A=(a+v beta z)(-kappa+beta z)+v xi^2 A.

These polynomial identities are determined by their values along the
imaginary axis; division by A is an algebraic polynomial operation.
The coefficient of z^2 in F_1 determines v. The constant and linear
coefficients of F_2/A determine a and beta. The quadratic coefficient
of F_3/A is v(beta^2+xi^2/2), so xi>0 and rho=beta/xi are determined.

If a is nonzero, the constant coefficient of F_3/A equals -kappa a,
recovering kappa. If a=0 but beta is nonzero, the linear coefficient
equals -v kappa beta-v xi^2/2, also recovering kappa. Finally, if a=0
and beta=0, then theta=v and b=-kappa. In this case

    F_4=kappa theta D_3+v D_4=-3 v kappa xi^2 A^2.

This determines kappa because v and xi are positive. In every case,
theta=v+a/kappa. QED.

This proposition and Proposition 3 are compatible: exact derivatives
at zero carry enough information, but finite noisy observations become
poorly informative about those high-order derivatives. The proof does
not claim a fixed finite option panel is injective, and does not cover
xi=0 (where correlation has no effect on prices).
