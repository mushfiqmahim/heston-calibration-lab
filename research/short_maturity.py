"""Compute explicit matched-drift witnesses and rigorous two-point lower bounds."""
import csv
import json
from pathlib import Path
import numpy as np
from hestonlab.pricing import Market,heston_calls,variance_swap
from hestonlab.identifiability import (put_call_difference_bound,gaussian_tv_upper,
                                       two_point_risk_lower,infer_mean_reversion,
                                       matched_drift_stopped_bound,gaussian_minimax_risk_lower)


def main():
    m=Market()
    p=[.04,.5,.10,.45,-.65]
    q=[.04,4.,.0475,.45,-.65]
    target_gap=abs(variance_swap(p)-variance_swap(q))
    out=Path("results")
    rows=[]
    for t in [.25/365,.5/365,1/365,2/365,5/365,10/365,20/365,40/365,90/365,.5,1.]:
        # Fixed nine near-the-money standardized log strikes; no data cherry-picking.
        strikes=m.spot*np.exp(np.linspace(-2,2,9)*np.sqrt(.04*t)+(m.rate-m.dividend)*t)
        prices=[heston_calls(m,strikes,t,x,512,1800.) for x in [p,q]]
        refine=[heston_calls(m,strikes,t,x,1024,3600.) for x in [p,q]]
        differences=np.abs(prices[0]-prices[1])
        errors=max(float(np.max(np.abs(a-b))) for a,b in zip(prices,refine))
        bound=np.array([put_call_difference_bound(p,q,t,k,m.rate) for k in strikes])
        tv_bound=gaussian_tv_upper(bound,.10)
        sharp=np.array([matched_drift_stopped_bound(p,q,t,k,m.rate) for k in strikes])
        sharp_tv=gaussian_tv_upper(sharp,.10)
        tv_numerical=gaussian_tv_upper(differences,.10)
        rows.append(dict(maturity=t,contracts=len(strikes),max_price_disagreement=float(differences.max()),
                         quadrature_refinement_difference=errors,max_theoretical_bound=float(bound.max()),
                         theoretical_tv_upper=tv_bound,numerical_pinsker=tv_numerical,
                         max_stopped_bound=float(sharp.max()),stopped_tv_upper=sharp_tv,
                         stopped_risk_lower=two_point_risk_lower(target_gap,sharp_tv),
                         exact_gaussian_risk_lower=gaussian_minimax_risk_lower(target_gap,sharp,.10),
                         rigorous_absolute_risk_lower=two_point_risk_lower(target_gap,tv_bound),
                         numerical_absolute_risk_lower=two_point_risk_lower(target_gap,tv_numerical)))
    with (out/"short_maturity.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    recovery=infer_mean_reversion(p[0],.5,1.,variance_swap(p,.5),variance_swap(p,1.))
    summary=dict(model_a=p,model_b=q,target_maturity=1.,target_values=[variance_swap(p),variance_swap(q)],
                 target_gap=target_gap,exact_variance_curve_recovery=list(recovery),
                 quote_noise_sd=.10,rows=rows)
    (out/"short_maturity.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":main()
