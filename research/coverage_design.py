"""Exploratory maturity coverage and fuller diffusion library after negative transfer."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.stats import qmc
from hestonlab.pricing import Market,heston_calls,variance_swap
from hestonlab.calibration import fit,encode,decode
from hestonlab.pair_design import pair_information,maximin_design
from research.pair_design import library


def main():
    out=Path("results")
    m=Market()
    k,t=np.meshgrid(np.arange(75.,126.,5.),[.02,.08,.25,.5,1.,2.]);k,t=k.ravel(),t.ravel()
    hk,ht=np.meshgrid(np.arange(77.5,123.,5.),[.15,.375,.75,1.5]);hk,ht=hk.ravel(),ht.ravel()
    unit=qmc.LatinHypercube(d=5,seed=335901).random(32)
    sample=qmc.scale(unit,[.025,.4,.01,.25,-.85],[.09,6.,.04,.85,.1])
    extended=np.array([[v,kap,v+a/kap,xi,rho] for v,kap,a,xi,rho in sample])
    models=np.vstack([library([.03,.05,.08],[.015,.035],[.4,.8,1.5,3.,6.]),extended])
    prices=np.array([heston_calls(m,k,t,p,320,360.) for p in models])
    targets=np.array([variance_swap(p) for p in models])
    info,gaps=pair_information(prices,targets,.10,.004)
    constraints=[(np.where(t<=.25)[0],2),(np.where((t>.25)&(t<=1))[0],2),(np.where(t>1)[0],2)]
    cov,diagnostic=maximin_design(info,8,time_limit=30.,coverage=constraints)
    unrestr,diagnostic_unrestr=maximin_design(info,8,time_limit=30.)
    with (out/"pair_design.csv").open() as f:baseline=list(csv.DictReader(f))
    designs={"extended-coverage":cov,"extended-unrestricted":unrestr}
    for row in baseline:
        if row["method"] not in ["maximin","uniform","d-optimal","c-optimal"]:continue
        indices=[]
        for val in row["quotes"].split(";"):
            mat,strike=val.split("y@")
            indices.append(int(np.flatnonzero((t==float(mat))&(k==float(strike)))[0]))
        designs[row["method"]]=indices
    # Fresh test parameters and noise, not used to choose quotes.
    test=[[.035,.75,.035+.018/.75,.55,-.5],
          [.072,2.7,.072+.028/2.7,.40,-.2],
          [.045,1.8,.045+.034/1.8,.73,-.72],
          [.058,4.1,.058+.013/4.1,.27,.08]]
    rng=np.random.default_rng(708210)
    noise=np.full(len(k),.10)
    rows=[]
    for i,p in enumerate(test):
        values=heston_calls(m,k,t,p,320,360.)
        held=heston_calls(m,hk,ht,p,320,360.)
        target=variance_swap(p)
        for rep in range(4):
            observed=values+rng.normal(0.,noise)
            starts=[encode([.05,1.5,.05+.025/1.5,.45,-.65]),rng.uniform(.1,.9,5)]
            for name,ids in designs.items():
                sol=fit(m,k,t,observed,noise,starts,ids,nodes=320,cutoff=360.)
                par=decode(sol.x)
                rows.append(dict(model=i,repeat=rep,method=name,variance_error=variance_swap(par)-target,
                    common_holdout_rmse=float(np.sqrt(np.mean((heston_calls(m,hk,ht,par,320,360.)-held)**2))),
                    success=bool(sol.success)))
        print("fresh model",i+1,flush=True)
    with (out/"coverage_design.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    metrics={}
    for key,ids in designs.items():
        a=[r for r in rows if r["method"]==key]
        metrics[key]=dict(fits=len(a),variance_rmse=float(np.sqrt(np.mean([r["variance_error"]**2 for r in a]))),
                          common_holdout_rmse=float(np.mean([r["common_holdout_rmse"] for r in a])),
                          success_fraction=float(np.mean([r["success"] for r in a])),
                          extended_min_pair_information=float(np.min(info[:,ids].sum(axis=1))),
                          quotes=[f"{t[i]:g}y@{k[i]:g}" for i in ids])
    report=dict(library_models=len(models),pairs=len(gaps),coverage=diagnostic,
                unrestricted=diagnostic_unrestr,metrics=metrics)
    (out/"coverage_design.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))


if __name__=="__main__":main()
