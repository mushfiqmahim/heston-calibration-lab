"""Fit ordinary Heston to compensated-jump synthetic market quotes."""
import csv
import json
from pathlib import Path
import numpy as np
from hestonlab.pricing import Market,heston_calls,variance_swap
from hestonlab.calibration import fit,encode,decode
from hestonlab.misspecification import bates_calls,log_qv_target,log_contract_target


def main():
    rng=np.random.default_rng(291874)
    m=Market()
    k,t=np.meshgrid(np.arange(75.,126.,5.),[.25,.5,1.,2.]);k,t=k.ravel(),t.ravel()
    hk,ht=np.meshgrid(np.arange(77.5,123.,5.),[.375,.75,1.5]);hk,ht=hk.ravel(),ht.ravel()
    panels={"sparse":np.where((t<=.5)&(abs(k-100)<=5))[0],"full":np.arange(len(k))}
    regimes={"moderate":[.04,2.,.05,.45,-.65],"slow_reversion":[.06,.4,.025,.6,-.8]}
    rows=[]
    for regime,p in regimes.items():
        for jump_rate in [0.,.5,1.5]:
            mu,sd=-.10,.12
            clean=bates_calls(m,k,t,p,jump_rate,mu,sd)
            held=bates_calls(m,hk,ht,p,jump_rate,mu,sd)
            qv=log_qv_target(p,jump_rate,mu,sd)
            log_contract=log_contract_target(p,jump_rate,mu,sd)
            for rep in range(5):
                noise=np.full(len(k),.05)
                obs=clean+rng.normal(0.,noise)
                starts=[encode([.04,2.,.05,.45,-.65]),rng.uniform(.1,.9,5)]
                for name,ids in panels.items():
                    sol=fit(m,k,t,obs,noise,starts,ids,nodes=320,cutoff=360.)
                    par=decode(sol.x)
                    estimated=variance_swap(par)
                    rows.append(dict(regime=regime,jump_rate=jump_rate,repeat=rep,panel=name,
                        fit_success=bool(sol.success),target_qv=qv,target_log_contract=log_contract,
                        fitted_variance=estimated,qv_error=estimated-qv,
                        log_contract_error=estimated-log_contract,
                        train_rmse=float(np.sqrt(np.mean((heston_calls(m,k[ids],t[ids],par,320,360.)-obs[ids])**2))),
                        common_holdout_rmse=float(np.sqrt(np.mean((heston_calls(m,hk,ht,par,320,360.)-held)**2)))))
            print(regime,jump_rate,flush=True)
    out=Path("results/misspecification");out.mkdir(exist_ok=True)
    with (out/"trials.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    summary={}
    for panel in panels:
        summary[panel]={}
        for rate in [0.,.5,1.5]:
            data=[r for r in rows if r["jump_rate"]==rate and r["panel"]==panel]
            summary[panel][str(rate)]={"fits":len(data),"success_fraction":float(np.mean([r["fit_success"] for r in data])),
                "mean_train_rmse":float(np.mean([r["train_rmse"] for r in data])),
                "mean_holdout_rmse":float(np.mean([r["common_holdout_rmse"] for r in data])),
                "qv_rmse":float(np.sqrt(np.mean([r["qv_error"]**2 for r in data]))),
                "mean_qv_bias":float(np.mean([r["qv_error"] for r in data])),
                "mean_log_contract_bias":float(np.mean([r["log_contract_error"] for r in data]))}
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":main()
