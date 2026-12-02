# Prior-art assessment (working, not a novelty certificate)

The search focuses on structural identification, short-time expansion coefficients, inverse-problem calibration risk, minimax decision theory and experimental design. A search cannot establish that a result is new. The proposed theorem must be compared term by term with existing formulas, not merely by title.

| Literature | Overlap and remaining question |
| --- | --- |
| [Heston (1993)](https://doi.org/10.1093/rfs/6.2.327) | Affine transform and model are classical; no novelty claimed for pricing or Riccati equations. |
| [Forde, Jacquier & Lee (2012)](https://doi.org/10.1137/110830241) | Short-time Heston implied volatility, including near-money Taylor coefficients. Their correction already contains drift/correlation information. Differencing the published linear log-moneyness correction for matched v, xi, rho and a gives a term proportional to minus beta times delta-kappa. The pointwise fixed-moneyness expansion alone does not justify a uniform shrinking-window price theorem. Establish precisely whether the uniformity and zero-correlation case follow from their results. |
| [El Euch, Fukasawa, Gatheral & Rosenbaum (2019)](https://doi.org/10.1137/18M1167565) | General ATM Edgeworth expansions are particularly close; comparison of required expansion order and remainder over bounded standardized strikes is essential before any priority claim. |
| [Friz, Gerhold & Pinter (2018)](https://doi.org/10.1111/mafi.12156) | Moderate-deviation pricing and distinction between strike asymptotic regimes. |
| [Cui, del Baño Rollin & Germano (2017)](https://eprints.lse.ac.uk/83754/) | Efficient Heston calibration, analytic gradients and numerical objective geometry; our centered interval gradient is a numerical enclosure, not a first analytic Heston gradient. |
| [Detlefsen & Härdle (2006)](https://doi.org/10.18452/3928), [Guillaume & Schoutens (2012)](https://doi.org/10.1007/s11147-011-9069-2) | Established calibration-risk studies, comparing calibration procedures and consequences; the general idea of calibration uncertainty is not new. |
| [Cont, calibration as inverse problem](https://doi.org/10.1002/9780470061602.eqf08002), [Dufour (2006)](https://doi.org/10.1016/j.jeconom.2005.06.007) | Unstable inverse problems and weak identification are classical. Distinguish exact identification, finite-sample confidence regions and fixed-pair separation. |
| [Attia et al. (2018)](https://arxiv.org/abs/1802.06517) | Goal-oriented experimental design already exists. Our finite-library worst-pair objective and failed out-of-library transfer are model-specific experiments. |

## Candidate contribution and necessary priority checks

1. Algebraic reconstruction from the first four exact maturity derivatives including both degeneracies: check stochastic-volatility identification papers and variants of affine-model cumulant inversion.
2. A single proof of sharp matched-drift vanilla quote separation orders in a bounded square-root-maturity moneyness window: compare directly with higher-order near-ATM expansions and uniform remainder results. Even if the rate is already implied by prior work, the explicit coupling proof and matched-pair application may be useful exposition.
3. Translation to the two-point variance-target minimax risk and oracle sampling threshold: the Gaussian testing identity is classical; only the Heston-specific application and assumptions are candidates for contribution.
4. Certified local interval gradients and numerical comparison: search validated quadrature, interval automatic differentiation and Heston-specific interval pricers. The mean-value form is a classical interval method.

Search topics explored: Heston exact parameter identification, short-maturity near-money expansion, Heston calibration uncertainty and risk, inverse calibration, goal-oriented design, weak-identification confidence sets. Follow-up: citation-chain and full-text search for each theorem, independent specialist proof review, and a dated comparison of precise assumptions and coefficients. The present draft makes no first-ever or publication-ready novelty claim.
