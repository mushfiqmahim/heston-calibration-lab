"""Compare finite scenario target-separation design with equal-budget baselines."""
import csv
import json
from itertools import product
from pathlib import Path
import numpy as np
from hestonlab.pricing import Market,heston_calls,variance_swap
from hestonlab.pair_design import pair_information,maximin_design,worst_two_point_risk
from hestonlab.calibration import encode,decode,jacobian,select


def library(vs,drifts,ks):
    return np.array([[v,k,v+a/k,.45,-.65] for v,a,k in product(vs,drifts,ks)])


def main():
    m=Market();rng=np.random.default_rng(809241)
    models=library([.03,.05,.08],[.015,.035],[.4,.8,1.5,3.,6.])
    test=library([.04,.065],[.025],[.6,1.1,2.2,4.5])
    k,t=np.meshgrid(np.arange(75.,126.,5.),[.02,.08,.25,.5,1.,2.]);k,t=k.ravel(),t.ravel()
    prices=np.asarray([heston_calls(m,k,t,p,320,360.) for p in models])
    target=np.asarray([variance_swap(p) for p in models])
    test_prices=np.asarray([heston_calls(m,k,t,p,320,360.) for p in test])
    test_targets=np.asarray([variance_swap(p) for p in test])
    sd=.10
    min_gap=.004
    info,gaps=pair_information(prices,target,sd,min_gap)
    budget=8
    optimized,diagnostics=maximin_design(info,budget,time_limit=30.)
    center=encode([.05,1.5,.05+.025/1.5,.45,-.65])
    j=jacobian(lambda x:heston_calls(m,k,t,decode(x),320,360.)/sd,center)
    g=jacobian(lambda x:variance_swap(decode(x)),center)
    grid=np.array([np.where((t==T)&(k==K))[0][0] for T,K in
                   [(.08,100),(.25,90),(.25,110),(.5,100),(1,85),(1,115),(2,90),(2,110)]])
    designs={"maximin":optimized,"uniform":grid,
             "d-optimal":select(j,[],budget,"d-optimal",rng),
             "c-optimal":select(j,[],budget,"c-optimal",rng,g),
             "near-atm":np.lexsort((-t,abs(k-100)))[:budget]}
    for i in range(20):designs[f"random-{i:02d}"]=rng.choice(len(k),budget,replace=False)
    # Same noise arrays for each competing design, fixed seed; finite-library MLE.
    errors=np.random.default_rng(81192).normal(0,sd,size=(len(models),100,len(k)))
    test_errors=np.random.default_rng(10394).normal(0,sd,size=(len(test),100,len(k)))
    rows=[]
    for name,ids in designs.items():
        def eval_rmse(truth_prices,truth_targets,noise):
            obs=truth_prices[:,None,ids]+noise[:,:,ids]
            sq=np.sum((obs[:,:,None,:]-prices[None,None,:,ids])**2,axis=-1)
            fitted=target[np.argmin(sq,axis=-1)]
            return float(np.sqrt(np.mean((fitted-truth_targets[:,None])**2)))
        rows.append(dict(method=name,min_pair_information=float(np.min(np.sum(info[:,ids],axis=1))),
                         worst_pair_risk_lower=worst_two_point_risk(info,gaps,ids),
                         in_library_rmse=eval_rmse(prices,target,errors),
                         heldout_parameter_rmse=eval_rmse(test_prices,test_targets,test_errors),
                         quotes=";".join(f"{t[i]:g}y@{k[i]:g}" for i in ids)))
    out=Path("results")
    with (out/"pair_design.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    fixed=[r for r in rows if not r["method"].startswith("random")]
    random=[r for r in rows if r["method"].startswith("random")]
    report=dict(library_models=len(models),heldout_models=len(test),candidate_quotes=len(k),
                target_separated_pairs=len(gaps),min_target_gap=min_gap,budget=budget,
                noise_sd=sd,optimization=diagnostics,fixed=fixed,
                random_mean={key:float(np.mean([r[key] for r in random])) for key in
                             ["min_pair_information","worst_pair_risk_lower","in_library_rmse","heldout_parameter_rmse"]})
    (out/"pair_design.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))


if __name__=="__main__":main()
