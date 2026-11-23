"""Stress the scaled-transform coefficient on independently drawn model pairs."""
import csv
import json
from pathlib import Path
import numpy as np
from hestonlab.sharp_rate import leading_scaled_log_gap,scaled_log_transform


def main():
    rng=np.random.default_rng(250927)
    rows=[]
    for rho in [-.8,-.3,0.,.5]:
        for case in range(6):
            v=rng.uniform(.025,.08);xi=rng.uniform(.25,.7)
            k,kp=rng.uniform(.4,1.5),rng.uniform(2.,5.)
            a=0. if case==0 else rng.uniform(.01,.035)
            p=[v,k,v+a/k,xi,rho];q=[v,kp,v+a/kp,xi,rho]
            for u in [.8,1.3,2.]:
                exponent,target=leading_scaled_log_gap(p,q,u)
                for T in [.0002,.00005]:
                    gap=scaled_log_transform(p,T,u)-scaled_log_transform(q,T,u)
                    rel=abs(gap/T**(exponent/2)-target)/abs(target)
                    rows.append(dict(rho=rho,case=case,initial_drift=a,u=u,maturity=T,
                                     exponent=exponent,relative_error=float(rel)))
    path=Path("results")
    with (path/"sharp_rate_audit.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    summary={}
    for label,cond in [("correlated",lambda r:r["rho"]!=0),("uncorrelated",lambda r:r["rho"]==0)]:
        summary[label]={}
        for T in [.0002,.00005]:
            a=[r["relative_error"] for r in rows if cond(r) and r["maturity"]==T]
            summary[label][str(T)]={"checks":len(a),"median_relative_error":float(np.median(a)),
                                    "max_relative_error":float(max(a))}
    (path/"sharp_rate_audit.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":main()
