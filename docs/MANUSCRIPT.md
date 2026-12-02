---
title: "Exact Identification and Noisy Short-Maturity Non-Identification in the Heston Model"
subtitle: "Sharp matched-pair separation, calibration uncertainty, and empirical design"
author: "Working research draft for Mushfiq Mahim"
date: "November 2026 — AI-assisted draft; not for submission"
geometry: margin=1in
fontsize: 11pt
---

# Abstract

We distinguish structural identification from statistical recovery of a long-horizon variance target in a stochastic-volatility model. Exact continuum option prices near zero maturity identify all five nondegenerate Heston parameters from at most four maturity derivatives of the log characteristic function. Nevertheless, matched-initial-drift models can have very small short-expiry vanilla price discrepancies while implying distinct long-horizon expected variance. We derive sharp orders for maximal price differences over a shrinking near-money strike window: $T^2$ with nonzero correlation and $T^{5/2}$ with zero correlation. An idealized two-hypothesis Gaussian observation model then yields critical sample-size scales $nT^4$ and $nT^5$. To address numerical uncertainty, we use outward interval evaluation and a centered five-dimensional derivative enclosure for Heston quadrature. Synthetic experiments, two Cboe demonstration snapshots and a development-locked July–December 2022 SPX study (48-quote budget, 84 test sessions) show that spreading a fixed quote budget across maturities lowers same-day held-out price error, measured in index points, mainly at maturities the short-only fit does not see. These results are conditional on specified assumptions; novelty, independent proof review and representative licensed empirical validation remain outstanding.

# 1. Introduction

Calibration is an inverse problem: a small objective value does not ensure a well-determined parameter vector or a well-determined unobserved financial payoff. The distinction is particularly important when available maturities are short relative to a target horizon. The Heston model offers a tractable setting for studying the relationship between exact information, noisy finite quotes and long-horizon quantities.

We focus on three questions. Which structural parameters are determined by exact local-maturity option data? At what rate can noisy short-maturity vanilla observations discriminate two distinct models whose variance dynamics initially agree? Can numerical price enclosure and maturity allocation reduce avoidable uncertainty? The first two questions admit analytical results; the third motivates computational experiments, not a universal optimal-design claim.

Short-time Heston implied-volatility expansions are classical (Forde, Jacquier and Lee, 2012). General near-ATM Edgeworth expansions (El Euch et al., 2019), moderate deviations (Friz et al., 2018), and calibration-risk work are closely related. In particular, the first small-time correction already contains variance-drift information. Our derivation is a matched-pair comparison combined with a finite-noise decision problem. Priority relative to higher-order uniform expansions is unresolved; see the companion `LITERATURE_REVIEW.md`.

# 2. Model and target

Under the risk-neutral measure let
$$
dX_t=(r-q-V_t/2)dt+\sqrt{V_t}dW_t,\qquad
dV_t=\kappa(\theta-V_t)dt+\xi\sqrt{V_t}dB_t,
$$
with $d\langle W,B\rangle_t=\rho dt$, $S_t=e^{X_t}$, initial variance $v>0$, $\kappa,\theta,\xi>0$, and $|\rho|<1$. Assume the discounted total-return stock is a true martingale. No Feller condition is required for the localized short-time arguments. Define $a=\kappa(\theta-v)$ and $\beta=\rho\xi$.

The annualized continuous variance-swap target at fixed horizon $H>0$ is
$$
w(H)=v+a h(\kappa,H),\qquad h(k,H)=\int_0^H(1-s/H)e^{-ks}ds.
$$
Two models with equal $v,a,\xi,\rho$ but different $\kappa$ therefore have different $w(H)$ whenever $a\ne0$, since $h$ decreases strictly. If $a=0$, the price-separation results below still hold but the variance-target gap is zero.

# 3. Structural identification

**Theorem 1.** Exact call curves at every positive strike and all maturities in a right neighborhood of zero determine $(v,\kappa,\theta,\xi,\rho)$ uniquely under the preceding assumptions.

**Proof.** The strike derivative of the call curve determines the terminal law and hence the characteristic function of $X_T-X_0$. Let $z=iu$, $A=(z^2-z)/2$, $b=-\kappa+\beta z$. The affine log transform $F=C+vD$ has Riccati equations
$$
D'=A+bD+\xi^2D^2/2,\quad C'=(r-q)z+\kappa\theta D,
$$
with zero initial values. Analyticity at maturity zero and the continuous logarithm give the derivatives $D_1=A$, $D_2=bA$, $D_3=b^2A+\xi^2A^2$, $D_4=b^3A+4b\xi^2A^2$. Thus
$$
F_1=(r-q)z+vA,\qquad F_2/A=a+v\beta z,
$$
$$
F_3/A=(a+v\beta z)(-\kappa+\beta z)+v\xi^2 A.
$$
The polynomials are determined by their values on the imaginary axis. Recover $v$ from the quadratic coefficient of $F_1$, then $a,\beta$ from $F_2/A$, and $\xi>0$ from the quadratic coefficient $v(\beta^2+\xi^2/2)$ of $F_3/A$. Set $\rho=\beta/\xi$.

If $a\ne0$, the constant coefficient of $F_3/A$ equals $-\kappa a$. If $a=0$ and $\beta\ne0$, the linear coefficient is $-v\kappa\beta-v\xi^2/2$. In the remaining case $a=\beta=0$, direct differentiation gives $F_4=-3v\kappa\xi^2A^2$, identifying $\kappa$. Finally $\theta=v+a/\kappa$. $\square$

This theorem concerns ideal exact continuum data, not injectivity of a fixed finite panel or stable differentiation of noisy data.

# 4. Matched-drift short-time separation

**Theorem 2.** Fix two models sharing $v,a,\xi,\rho$ and carry, but with $\delta=\kappa-\kappa'\ne0$. There is $L<\infty$ such that
$$
\sup_{|y|\le L}|C_T(S_0e^{y\sqrt T})-C'_T(S_0e^{y\sqrt T})|
=\Theta(T^\alpha),
$$
where $\alpha=2$ for $\beta\ne0$ and $\alpha=5/2$ for $\beta=0$. The corresponding upper bound holds uniformly over bounded strike sets. The constants may depend on the fixed pair.

## 4.1 Coupling upper bounds

Couple both models using identical Brownian drivers. Stop at the first exit $\tau$ of either variance from a fixed corridor $[l,u]$ with $0<l<v<u$. The drifts have absolute magnitude bounded by $L_0$ on this corridor. Exponential martingale bounds give exit probability $O(e^{-c/T})$: each exit requires a martingale displacement at least $\min(v-l,u-v)-L_0T$, with quadratic variation at most $\xi^2uT$.

On the corridor, the square-root diffusion is Lipschitz, with squared difference at most $(V-V')^2/(4l)$. The difference drift is $-\kappa(V-V')-\delta(V'-v)$. Write $f(s)=\|V_{s\wedge\tau}-V'_{s\wedge\tau}\|_2$. The stopped reference displacement has norm $O(s+\sqrt{s})$. Itô's formula, Cauchy–Schwarz and Gronwall yield $f(s)=O(s^{3/2})$. Division by $f$ can be justified by regularization with $\sqrt{f^2+\varepsilon}$. The stopped log-stock difference has absolute first moment bounded by
$$
\frac12\int_0^T f(s)ds+\left(\frac1{4l}\int_0^T f(s)^2ds\right)^{1/2}=O(T^2).
$$
The put payoff as a function of log stock is $K$-Lipschitz and bounded by $K$. The exit event contributes at most $K O(e^{-c/T})$. Discounting and applying parity prove the correlated upper bound.

For zero correlation, conditional on the variance path the option price is Black–Scholes with total variance $I=\int_0^T V_s ds$. Use stopped surrogates $I^*,I'^*\in[lT,uT]$, agreeing with originals on no exit. By the same moments, $\|I^*-vT\|_2+\|I'^*-vT\|_2=O(T^{3/2})$ and $\|I^*-I'^*\|_2=O(T^{5/2})$. Also $E(I-I')=O(T^3)$ by the matched first derivative of $EV_t$; the stopped expectation difference has the same order by the exit bound and finite moments. For the Black–Scholes put $B(x)$, differentiated in total variance, uniformly in strike, $\sup|B'|=O(T^{-1/2})$ and $\sup|B''|=O(T^{-3/2})$ on $[lT,uT]$. Linearization at $vT$ bounds the expected linear difference by $O(T^{5/2})$, and the difference of the two remainders by
$$
\sup|B''|\,E[|I^*-I'^*|(|I^*-vT|+|I'^*-vT|)]=O(T^{5/2}).
$$
The put error from exiting is exponentially small; parity completes the second upper bound.

## 4.2 Transform expansion and lower bound

Put $\epsilon=\sqrt T$, $w=iu$, $A_0=w^2/2$, $A_1=-w/2$, $b_0=\beta w$, and $c_0=\xi^2/2$. For the rescaled log return $(X_T-X_0)/\epsilon$ the Riccati equations on $s\in[0,1]$ are
$$
D'=A_0+\epsilon A_1+\epsilon b_0D+\epsilon^2(-\kappa D+c_0D^2),
$$
$$
C'=\epsilon(r-q)w+\epsilon^2(\kappa v+a)D.
$$
For each fixed $u$, analytic parameter dependence near the bounded solution $D=A_0s$ at $\epsilon=0$ gives Taylor coefficients. The first three are
$$
\begin{aligned}
D_0&=A_0s,\\
D_1&=A_1s+b_0A_0s^2/2,\\
D_2&=b_0A_1s^2/2+b_0^2A_0s^3/6-\kappa A_0s^2/2+c_0A_0^2s^3/3.
\end{aligned}
$$
The matched-drift cancellation removes the order-$\epsilon^2$ log-transform discrepancy. In the correlated case, coefficient matching in $D_3$ and $C_3$ yields
$$
F-F'=-\epsilon^3 v\delta\beta w^3/12+O(\epsilon^4).
$$
For $\beta=0$, the order-three term vanishes, and the fourth-order differences at $s=1$ are
$$
\begin{aligned}
D_4-D'_4&=\delta[(\kappa+\kappa')A_0/6-c_0A_0^2/3],\\
C_4-C'_4&=\delta[-(v(\kappa+\kappa')+a)A_0/6+vc_0A_0^2/12].
\end{aligned}
$$
Hence $F-F'=-\epsilon^4\delta(aw^2/12+v\xi^2w^4/32)+O(\epsilon^5)$. In each case the leading polynomial $P(w)$ is nonzero. If $m=3$ or $4$, respectively, the difference of characteristic functions divided by $\epsilon^m$ tends pointwise to $e^{-vu^2/2}P(iu)$.

Uniform Fourier domination does not require uniform analytic expansion: the stopped log-price estimate and $|e^{ix}-e^{iy}|\le |x-y|$ bound the correlated normalized difference by $C(1+|u|)$. In the uncorrelated case, apply the preceding integrated-variance linearization to $G(x)=\exp[(w^2/T-w/\sqrt T)x/2]$. Its first two derivative magnitudes are bounded by $|A_T|$ and $|A_T|^2$, where $A_T=(w^2/T-w/\sqrt T)/2$. The resulting bound after division by $T^2$ is $C(1+|u|^4)$.

For a smooth real compactly supported test $f$, Fourier inversion and dominated convergence now yield
$$
\epsilon^{-m}(Ef(Y_T)-E'f(Y'_T))\to
\frac1{2\pi}\int\widehat f(u)e^{-vu^2/2}P(iu)du,
$$
where $Y_T=(X_T-X_0)/\epsilon$. The inverse transform is a nonzero combination of derivatives of a Gaussian, so choose a real $f$ with nonzero limit and support in $[-L,L]$. Set $g_T(s)=f(\log(s/S_0)/\epsilon)$. Static replication gives $g_T(s)=\int(s-K)_+g_T''(K)dK$, and a change of variables shows $\int|g_T''|=O(1/\epsilon)$. Therefore the absolute expected-payoff discrepancy, of order $\epsilon^m$, is bounded above by the maximal call discrepancy on the stated strike window times $O(1/\epsilon)$. This proves the lower bound $\Omega(\epsilon^{m+1})$ and establishes the theorem. $\square$

# 5. Statistical consequences

Consider independent Gaussian observations $Y_i=C_i(p)+\sigma_i Z_i$, where $Z_i$ are independent standard normals and $\sigma_i$ are known and bounded away from zero. For a fixed matched-drift pair with nonzero variance-target difference $\Delta$, let $D^2=\sum_i(C_i-C_i')^2/\sigma_i^2$.

**Proposition 3.** The two-model minimax absolute-error risk equals $\Delta\Phi(-D/2)$.

The sum of risks is at least $\Delta(1-\mathrm{TV})$, by integrating the triangle inequality against the smaller of the two densities. Thus the maximum is at least half this sum. Whitening equal-covariance Gaussians and projecting onto the difference of their means gives $\mathrm{TV}=2\Phi(D/2)-1$. The equal-prior likelihood classifier attains the bound because its two error probabilities are equal; if $D=0$, return the midpoint.

With maximal maturity $\tau_n\downarrow0$ and bounded strikes, Theorem 2 implies $D^2=O(n\tau_n^{2\alpha})$. If that expression tends to zero, risk tends to $\Delta/2$. Under constant noise variance and ideal oracle access to repeated independent quotes at maximizing strikes, the lower bound supplies $D^2\ge c n\tau_n^{2\alpha}$, so risk tends to zero in the opposite regime. Hence the sharp oracle thresholds are $n\tau_n^4$ and $n\tau_n^5$. Repeated real quotes need not be independent; these results imply neither a general five-dimensional minimax rate nor practical sample complexity for a listed exchange.

An exact variance curve provides a contrasting experiment. Given $v$ and two exact expected-variance targets at $0<T_1<T_2$, with $a\ne0$, their deviations from $v$ have ratio $h(\kappa,T_1)/h(\kappa,T_2)$. This ratio increases strictly from $T_1/T_2$ to one: the derivative of its logarithm is the difference of means under densities proportional to $(1-s/T_j)e^{-\kappa s}$; the longer maturity has strictly larger mean by likelihood-ratio ordering and extra support. The ratio determines $\kappa$, then $a,\theta$.

# 6. Numerical enclosure and confidence projection

For known positive definite covariance $\Sigma$, exact mean prices $C(p)$ and Gaussian observations, the residual set
$$
\mathcal A(Y)=\{p:(Y-C(p))^\top\Sigma^{-1}(Y-C(p))\le\chi^2_{n,1-\gamma}\}
$$
contains the truth with probability $1-\gamma$. Projecting an outer cover onto $w(H)$ preserves that coverage. Numerical feasible-point searches are inner witnesses, not guaranteed outer confidence intervals.

For every convex parameter box $B$ consider the finite Simpson quadrature price $Q(p)$ on one common mesh. On supported Heston parameters the half-shift transform has controlled square-root and logarithm branches; specifically the implementation requires $\kappa-\rho\xi/2>0$ and verifies positive real parts of log operands. Forward interval automatic differentiation encloses $\partial_i Q$ in intervals $G_i$. With midpoint $m$, the fundamental theorem of calculus gives
$$
Q(B)\subset Q(m)+\sum_{i=1}^5 G_i(B_i-m_i).
$$
Intersect this with the natural interval evaluation and add outward a uniform analytic tail and quadrature budget. No derivative of the remainder is used. This is a mathematical enclosure conditional on correct outward elementary operations; the current mpmath interval backend is experimental and requires independent cross-checking.

The seven synthetic boxes in the centered-enclosure experiment showed width reductions of 10.24–84.83 times relative to direct interval evaluation. All 560 sampled reference prices were enclosed. These are local numerical experiments, not formal validation of the backend and not globally tight confidence regions. Subdivision and retained unresolved boxes are necessary on larger domains. Detailed assumptions and implementation are in `INTERVAL_CERTIFICATION.md` and `FOURIER_ERROR.md`.

# 7. Computational and market evidence

Synthetic log-log regressions produce slopes 2.005 and 2.497 in the correlated and uncorrelated cases, consistent with Theorem 2. These regressions are checks rather than proofs. Finite-library maximin quote allocation raises minimum pair information from 35.08 on a uniform grid to 143.66 for an eight-contract optimum; held-out continuous calibration nevertheless favors D-optimal selection. This negative transfer cautions against using a finite discrimination library as evidence of general estimation superiority.

Two official Cboe demonstration snapshots contain 1,516 usable SPX contracts after filtering, 378 held out. All models use a common holdout and training-derived parity carry. The equal-budget maturity-spread fits use five fixed-seed allocations and the same number of training contracts as short-only calibration. Pricing errors are measured in SPX index points.

| Holdout RMSE | 2016-01-04 | 2023-08-25 |
|:--|--:|--:|
| Short-only Heston | 5.2391 | 5.2565 |
| Equal-budget maturity-spread | 1.1541 | 2.0574 |
| Full Heston | 1.0990 | 2.0505 |
| Maturity-specific flat-vol Black–Scholes | 22.9159 | 33.5281 |

The equal-budget improvement is about 78% and 61% on these two dates. The 2023 full fit is inside quoted spreads for only about 15% of held-out contracts; market model misspecification is not resolved. There is no temporal forecast, trading-profit claim, or evidence of population-level improvement. The data are vendor demonstrations, not a licensed representative panel. A pre-specified multi-year protocol, including fixed time splits and date-level paired evaluation, is documented separately.

## 7.1. HistoricalData.net SPX pilot and whole-expiry follow-up

On 84 September–December 2022 sessions, the development-locked SPX AM
comparison gave mean daily common-holdout midpoint RMSE of 8.07 index
points for the short-only panel and 2.07 with training spread over
maturities. Both panels used 48 shape quotes and shared the same
expiry-specific parity references. The common holdout contained 19,052
quotes. The paired five-session block interval for the 6.00-point
improvement was [3.75, 8.38]. Mean daily inside-spread coverage was
19.24% and 18.29%, respectively. Every scored expiry was represented
in the spread panel. See [the pilot results](SPX_2022_RESULTS.md).

We subsequently held out entire expiries on the same archive. With
forwards estimated using other expiries only, mean daily RMSE decreased
from 7.66 to 1.87 at a hidden interior expiry and from 19.07 to 6.42 at
the longest eligible expiry. The paired five-session intervals for the
reductions were [4.16, 7.34] and [7.35, 18.47], respectively. The median
target maturities were 142 and 173 days. On the interior fold the spread
panel interpolates while the short panel extrapolates. Both extrapolate
at the longest eligible expiry. The dataset lacks quote-update times,
and the carry analysis uses a fixed 3% discount convention.
These are same-day pricing comparisons on one vendor sample.
See [the follow-up](SPX_EXPIRY_FOLLOWUP.md) for the two carry rules,
the complete metrics, and prior-art context in the pilot protocol.

## 7.2. Synthetic variance-width certificate

A joint interval calculation combines both standardized quote
residuals with the one-year variance target over shared Heston
parameter boxes. For the baseline center scenario, it gives an
outer spread-panel width of 0.00040328, below the verified short-panel
width lower bound of 0.00054382. This establishes at least a 25.8%
reduction for that domain and its fixed synthetic observations.
The higher-initial-variance center scenario remains unresolved.
The bounds are conditional on the interval pricing backend and
the stated domain and observation assumptions. See
[the joint quote study](BOX_CONFIDENCE_JOINT.md).

# 8. Limitations and next steps

The theoretical proofs need independent expert review, including localized moment estimates and the comparison to prior uniform ATM expansion results. The [budgeted five-parameter projection](BOX_CONFIDENCE.md) covers a specified rectangular domain under the stated arithmetic and statistical assumptions. Sharper global enclosures and independent validation of the interval backend remain open. Real-market noise, covariance, liquidity, and model misspecification complicate the Gaussian experiment. Representative data and publication permissions must be obtained before broader empirical claims. The manuscript remains an AI-assisted research working draft. Author review, reproduction and appropriate disclosure are required before submission.

# Selected references

- Heston, S. L. (1993). A closed-form solution for options with stochastic volatility. *Review of Financial Studies*. DOI: 10.1093/rfs/6.2.327.
- Forde, M., Jacquier, A., and Lee, R. (2012). The small-time smile and term structure of implied volatility under the Heston model. DOI: 10.1137/110830241.
- El Euch, O., Fukasawa, M., Gatheral, J., and Rosenbaum, M. (2019). Short-term at-the-money asymptotics under stochastic volatility models. DOI: 10.1137/18M1167565.
- Friz, P., Gerhold, S., and Pinter, A. (2018). Option pricing in the moderate deviations regime. DOI: 10.1111/mafi.12156.
- Cui, Y., del Baño Rollin, S., and Germano, G. (2017). Full and fast calibration of the Heston stochastic volatility model. https://eprints.lse.ac.uk/83754/.
- Detlefsen, K., and Härdle, W. (2006). Calibration risk for exotic options. DOI: 10.18452/3928.
- Guillaume, F., and Schoutens, W. (2012). Calibration risk: illustrations with the Heston model. DOI: 10.1007/s11147-011-9069-2.
