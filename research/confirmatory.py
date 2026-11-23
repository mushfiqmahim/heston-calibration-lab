"""Frozen-design replication with disjoint common holdout and nested budgets."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
from hestonlab.pricing import Market,heston_calls,path_statistics
from hestonlab.calibration import fit,encode,decode,jacobian,select,ensemble_select

METHODS=("random","atm","uniform","d-optimal","c-optimal","ensemble")
BUDGETS=(12,18)
REGIMES={"moderate":[.04,2.,.05,.45,-.65],"high_vol":[.10,1.2,.075,.75,-.7],
         "slow_reversion":[.06,.4,.025,.6,-.8]}


def payoffs(m,p,z1,z2):
    terminal,avg,minimum=path_statistics(m,p,z1,z2)
    return np.exp(-m.rate)*np.stack([np.maximum(avg-100,0.),
                                    np.maximum(100-terminal,0.)*(minimum>85)],axis=1)


def grid_order(k,t,initial):
    """Freeze the original six spatially distributed additions; extend by maximin."""
    order=list(initial)
    for mat,strike in [(1,80),(1,100),(1,120),(2,80),(2,100),(2,120)]:
        order.append(int(np.where((t==mat)&(k==strike))[0][0]))
    xy=np.column_stack([(k-k.min())/np.ptp(k),np.log(t)/np.log(2)])
    while len(order)<max(BUDGETS):
        remaining=np.array(sorted(set(range(len(k)))-set(order)))
        distance=np.linalg.norm(xy[remaining,None,:]-xy[order][None,:,:],axis=2).min(axis=1)
        order.append(int(remaining[distance.argmax()]))
    return np.array(order)


def summarize(rows,seed):
    rng=np.random.default_rng(seed+74)
    summary={}
    for budget in BUDGETS:
        by_method={}
        relevant=[r for r in rows if r["budget"]==budget]
        for method in METHODS:
            a=[r for r in relevant if r["method"]==method]
            by_method[method]={"trials":len(a),
                "asian_rmse":float(np.sqrt(np.mean([r["asian_error"]**2 for r in a]))),
                "barrier_rmse":float(np.sqrt(np.mean([r["barrier_error"]**2 for r in a]))),
                "mean_common_holdout_rmse":float(np.mean([r["holdout_rmse"] for r in a])),
                "success_fraction":float(np.mean([r["success"] for r in a])),
                "median_runtime_seconds":float(np.median([r["fit_seconds"] for r in a]))}
        groups={}
        for r in relevant:
            groups.setdefault((r["regime"],r["noise"]),{}).setdefault(r["repeat"],{})[r["method"]]=r["asian_error"]
        samples=[]
        for group in groups.values():
            mat=np.array([[x[m] for m in METHODS] for x in group.values()])
            samples.append(mat[rng.integers(0,len(mat),(5000,len(mat)))])
        bootstrap=np.sqrt(np.mean(np.concatenate(samples,axis=1)**2,axis=1))
        target=METHODS.index("ensemble")
        for m in METHODS[:-1]:
            diff=bootstrap[:,target]-bootstrap[:,METHODS.index(m)]
            by_method[m]["ensemble_minus_method_95pct_bootstrap"]=np.quantile(diff,[.025,.975]).tolist()
        summary[str(budget)]=by_method
    return summary


def main():
    import time
    parser=argparse.ArgumentParser()
    parser.add_argument("--seed",type=int,default=720461)
    parser.add_argument("--repeats",type=int,default=5)
    parser.add_argument("--design-paths",type=int,default=4000)
    parser.add_argument("--eval-paths",type=int,default=12000)
    args=parser.parse_args()
    rng=np.random.default_rng(args.seed)
    ensemble_rng=np.random.default_rng(args.seed+1)
    m=Market()
    k,t=np.meshgrid(np.arange(75.,126.,5.),[.25,.5,1.,2.]);k,t=k.ravel(),t.ravel()
    hk,ht=np.meshgrid(np.arange(77.5,123.,5.),[.375,.75,1.5]);hk,ht=hk.ravel(),ht.ravel()
    initial=np.where((t<=.5)&(abs(k-100)<=5))[0]
    available=np.array(sorted(set(range(len(k)))-set(initial)))
    grid=grid_order(k,t,initial)
    atm=np.r_[initial,available[np.lexsort((t[available],abs(k[available]-100)))]]
    z1,z2=[rng.standard_normal((args.design_paths,64)) for _ in range(2)]
    e1,e2=[rng.standard_normal((args.eval_paths,64)) for _ in range(2)]
    rows=[]
    for label,p in REGIMES.items():
        clean=heston_calls(m,k,t,p)
        held_truth=heston_calls(m,hk,ht,p)
        truth=payoffs(m,p,e1,e2)
        for scale in [.05,.15]:
            noise=np.full(len(k),scale)
            for rep in range(args.repeats):
                obs=clean+rng.normal(0,noise)
                starts=[encode([.05,2.,.05,.5,-.5]),rng.uniform(.1,.9,5)]
                base=fit(m,k,t,obs,noise,starts,initial)
                def design(x):
                    return (jacobian(lambda u:heston_calls(m,k,t,decode(u))/noise,x),
                            jacobian(lambda u:payoffs(m,decode(u),z1,z2)[:,0].mean(),x))
                j,g=design(base.x)
                designs=[(j,g)]
                for _ in range(3):
                    perturbed=obs.copy()
                    perturbed[initial]+=ensemble_rng.normal(0.,noise[initial])
                    alt=fit(m,k,t,perturbed,noise,[base.x,starts[1]],initial)
                    designs.append(design(alt.x))
                n=max(BUDGETS)-len(initial)
                ordered={"random":select(j,initial,n,"random",rng),
                         "atm":atm,"uniform":grid,
                         "d-optimal":select(j,initial,n,"d-optimal",rng),
                         "c-optimal":select(j,initial,n,"c-optimal",rng,g),
                         "ensemble":ensemble_select(designs,initial,n)}
                for budget in BUDGETS:
                    for method,order in ordered.items():
                        ids=order[:budget]
                        start=time.perf_counter()
                        sol=fit(m,k,t,obs,noise,[base.x,*starts],ids)
                        par=decode(sol.x)
                        elapsed=time.perf_counter()-start
                        diff=payoffs(m,par,e1,e2)-truth
                        err=diff.mean(axis=0)
                        se=diff.std(axis=0,ddof=1)/np.sqrt(len(diff))
                        rows.append(dict(regime=label,noise=scale,repeat=rep,method=method,budget=budget,
                                         asian_error=err[0],barrier_error=err[1],
                                         asian_paired_se=se[0],barrier_paired_se=se[1],
                                         holdout_rmse=np.sqrt(np.mean((heston_calls(m,hk,ht,par)-held_truth)**2)),
                                         param_error=np.linalg.norm(sol.x-encode(p)),
                                         success=bool(sol.success),fit_seconds=elapsed,
                                         selected=";".join(map(str,ids))))
                print(label,scale,rep+1,flush=True)
    out=Path("results/confirmatory")
    out.mkdir(parents=True,exist_ok=True)
    with (out/"trials.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    summary=summarize(rows,args.seed)
    (out/"summary.json").write_text(json.dumps(dict(config=vars(args),metrics=summary),indent=2)+"\n")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    main()
