"""Evaluate previously chosen independent-noise designs under known correlation."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.special import ndtr
from hestonlab.pricing import Market,heston_calls,variance_swap
from hestonlab.uncertainty import whiten
from research.pair_design import library


def main():
    models=library([.03,.05,.08],[.015,.035],[.4,.8,1.5,3.,6.])
    k,t=np.meshgrid(np.arange(75.,126.,5.),[.02,.08,.25,.5,1.,2.]);k,t=k.ravel(),t.ravel()
    prices=np.array([heston_calls(Market(),k,t,p,320,360.) for p in models])
    targets=np.array([variance_swap(p) for p in models])
    i,j=np.triu_indices(len(models),1);gaps=abs(targets[i]-targets[j])
    keep=gaps>=.004;i,j,gaps=i[keep],j[keep],gaps[keep]
    with Path("results/pair_design.csv").open() as f:old=list(csv.DictReader(f))
    old=[r for r in old if not r["method"].startswith("random") or r["method"] in
         ["random-00","random-01","random-02"]]
    out={}
    for label,gamma,common in [("iid",0.,False),("expiry_40",.4,False),("expiry_80",.8,False),
                               ("global_40",.4,True)]:
        out[label]={}
        for row in old:
            ids=[]
            for val in row["quotes"].split(";"):
                mat,strike=val.split("y@")
                ids.append(int(np.flatnonzero((t==float(mat))&(k==float(strike)))[0]))
            t_sel=t[ids]
            shared=np.ones((len(ids),len(ids))) if common else (t_sel[:,None]==t_sel[None,:])
            cov=.1**2*((1-gamma)*np.eye(len(ids))+gamma*shared)
            difference=prices[i][:,ids]-prices[j][:,ids]
            d2=np.sum(whiten(difference,cov)**2,axis=1)
            out[label][row["method"]]=dict(min_pair_information=float(d2.min()),
                max_pair_risk=float(np.max(gaps*ndtr(-np.sqrt(d2)/2))))
    Path("results/correlated_design.json").write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out,indent=2))


if __name__=="__main__":main()
