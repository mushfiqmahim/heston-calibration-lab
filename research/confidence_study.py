"""Finite-library coverage under correlated Gaussian quote errors."""
import csv
import gzip
import json
from pathlib import Path
import numpy as np
from hestonlab.pricing import Market,heston_calls,variance_swap
from hestonlab.uncertainty import residual_confidence,lr_calibration,lr_confidence,project_interval
from research.pair_design import library


def main():
    models=library([.03,.05,.08],[.015,.035],[.4,.8,1.5,3.,6.])
    held=library([.04,.065],[.025],[.6,1.1,2.2,4.5])
    all_models=np.vstack([models,held])
    m=Market()
    out=Path("results")
    k,t=np.meshgrid([90.,100.,110.],[.25,.5,1.,2.]);k,t=k.ravel(),t.ravel()
    p=np.array([heston_calls(m,k,t,x,320,360.) for x in all_models])
    target=np.array([variance_swap(x) for x in all_models])
    rng=np.random.default_rng(57511)
    rows=[]
    for label,ids in [("short",np.where(t<=.5)[0]),("full",np.arange(len(k)))]:
        # Positive correlation within expiry from a common quote shock; across
        # maturities independent, plus an independent contract shock.
        n=len(ids);sigma=.10
        cov=sigma**2*(.60*np.eye(n)+.40*(t[ids,None]==t[None,ids]))
        means=p[:len(models),ids]
        null=lr_calibration(means,cov,draws=1999,seed=15331+len(ids))
        for i,true in enumerate(p[:,ids]):
            for e in rng.multivariate_normal(np.zeros(n),cov,size=100):
                obs=true+e
                for method,mask in [
                    ("residual",residual_confidence(obs,means,cov)),
                    ("rank-lr",lr_confidence(obs,means,cov,null))]:
                    interval=project_interval(mask,target[:len(models)])
                    rows.append(dict(panel=label,model=i,group="library" if i<len(models) else "off_library",
                                     method=method,model_covered=bool(mask[i]) if i<len(models) else "",
                                     target_covered=bool(interval and interval[0]<=target[i]<=interval[1]),
                                     width=interval[1]-interval[0] if interval else "",empty=not bool(interval)))
    with gzip.open(out/"confidence_study.csv.gz","wt",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    result={}
    for panel in ["short","full"]:
        result[panel]={}
        for method in ["residual","rank-lr"]:
            result[panel][method]={}
            for group in ["library","off_library"]:
                a=[r for r in rows if r["panel"]==panel and r["method"]==method and r["group"]==group]
                result[panel][method][group]=dict(trials=len(a),
                    model_coverage=float(np.mean([r["model_covered"] for r in a])) if group=="library" else None,
                    target_coverage=float(np.mean([r["target_covered"] for r in a])),
                    mean_nonempty_width=float(np.mean([r["width"] for r in a if not r["empty"]])) if any(not r["empty"] for r in a) else None,
                    empty_fraction=float(np.mean([r["empty"] for r in a])))
    (out/"confidence_study.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))


if __name__=="__main__":main()
