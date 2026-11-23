"""Out-of-grid validation via full five-parameter Heston calibration."""
import csv
import json
from pathlib import Path
import numpy as np
from hestonlab.pricing import Market,heston_calls,variance_swap
from hestonlab.calibration import fit,encode,decode
from research.pair_design import library


def main():
    result=Path("results")
    with (result/"pair_design.csv").open() as f:designs=list(csv.DictReader(f))
    designs=[r for r in designs if not r["method"].startswith("random") or r["method"] in
             ["random-00","random-01","random-02"]]
    k,t=np.meshgrid(np.arange(75.,126.,5.),[.02,.08,.25,.5,1.,2.]);k,t=k.ravel(),t.ravel()
    hk,ht=np.meshgrid(np.arange(77.5,123.,5.),[.15,.375,.75,1.5]);hk,ht=hk.ravel(),ht.ravel()
    parsed={}
    for row in designs:
        ids=[]
        for s in row["quotes"].split(";"):
            maturity,strike=s.split("y@")
            ids.append(int(np.flatnonzero((t==float(maturity))&(k==float(strike)))[0]))
        parsed[row["method"]]=ids
    models=list(library([.04,.065],[.025],[.6,1.1,2.2,4.5]))
    off_diffusion=[[.04,.6,.04+.025/.6,.65,-.35],
                   [.065,2.2,.065+.025/2.2,.3,-.8],
                   [.04,4.5,.04+.025/4.5,.7,0.],
                   [.065,1.1,.065+.025/1.1,.35,-.45]]
    models.extend(off_diffusion)
    rng=np.random.default_rng(61922)
    market=Market()
    noise=np.full(len(k),.10)
    rows=[]
    for i,p in enumerate(models):
        group="matched_diffusion" if i<8 else "different_diffusion"
        clean=heston_calls(market,k,t,p,320,360.)
        held=heston_calls(market,hk,ht,p,320,360.)
        truth=variance_swap(p)
        for rep in range(3):
            obs=clean+rng.normal(0.,noise)
            starts=[encode([.05,1.5,.05+.025/1.5,.45,-.65]),rng.uniform(.1,.9,5)]
            for name,ids in parsed.items():
                sol=fit(market,k,t,obs,noise,starts,ids,nodes=320,cutoff=360.)
                q=decode(sol.x)
                rows.append(dict(model=i,group=group,repeat=rep,method=name,
                    target=truth,estimated=variance_swap(q),error=variance_swap(q)-truth,
                    train_rmse=float(np.sqrt(np.mean((heston_calls(market,k[ids],t[ids],q,320,360.)-obs[ids])**2))),
                    common_holdout_rmse=float(np.sqrt(np.mean((heston_calls(market,hk,ht,q,320,360.)-held)**2))),
                    success=bool(sol.success)))
        print("model",i+1,"of",len(models),flush=True)
    with (result/"pair_design_continuous.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    summary={}
    for group in ["all","matched_diffusion","different_diffusion"]:
        summary[group]={}
        for name in parsed:
            a=[r for r in rows if r["method"]==name and (group=="all" or group==r["group"])]
            summary[group][name]={"fits":len(a),"variance_rmse":float(np.sqrt(np.mean([r["error"]**2 for r in a]))),
                "mean_common_holdout_rmse":float(np.mean([r["common_holdout_rmse"] for r in a])),
                "success_fraction":float(np.mean([r["success"] for r in a]))}
    (result/"pair_design_continuous.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":main()
