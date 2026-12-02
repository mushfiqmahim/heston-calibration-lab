"""Controlled synthetic experiment. Run from repo: python -m research.run_experiment."""
import argparse
import csv
import json
import platform
from pathlib import Path
import numpy as np
import scipy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from hestonlab.pricing import Market, heston_calls, asian_payoffs, implied_vol
from hestonlab.calibration import fit, encode, decode, jacobian, information, select, ensemble_select


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repeats", type=int, default=12)
    parser.add_argument("--paths", type=int, default=12000)
    parser.add_argument("--seed", type=int, default=20261123)
    parser.add_argument("--ensemble", action="store_true")
    parser.add_argument("--output", default="results")
    args = parser.parse_args()
    rng = np.random.default_rng(args.seed)
    out = Path(args.output)
    out.mkdir(parents=True,exist_ok=True)
    market = Market()
    k, t = np.meshgrid(np.arange(75.,126.,5.), [0.25,0.5,1.,2.])
    k, t = k.ravel(), t.ravel()
    initial = np.where((t<=0.5)&(abs(k-100)<=5))[0]
    # Fixed independent common random numbers: design and evaluation streams.
    z1, z2 = [rng.standard_normal((args.paths,64)) for _ in range(2)]
    e1, e2 = [rng.standard_normal((args.paths*2,64)) for _ in range(2)]
    truth_sets = {
        "moderate": np.array([.04,2.,.05,.45,-.65]),
        "high_vol": np.array([.10,1.2,.075,.75,-.7]),
    }
    records = []
    methods = ["random","atm","uniform","d-optimal","c-optimal"]
    if args.ensemble:
        methods.append("ensemble")
    ensemble_rng=np.random.default_rng(args.seed+1)
    for regime, p in truth_sets.items():
        clean = heston_calls(market,k,t,p)
        target_truth = asian_payoffs(market,p,e1,e2)
        for scale in [0.05,0.15]:
            noise = scale*np.ones(len(k))
            for rep in range(args.repeats):
                obs = clean+rng.normal(0.,noise)
                starts = [encode(np.array([.05,2.,.05,.5,-.5])),
                          rng.uniform(.1,.9,5)]
                base = fit(market,k,t,obs,noise,starts,initial)
                j = jacobian(lambda x: heston_calls(market,k,t,decode(x))/noise,base.x)
                g = jacobian(lambda x: asian_payoffs(market,decode(x),z1,z2).mean(),base.x)
                if args.ensemble:
                    designs=[(j,g)]
                    # Perturb only observed pilot quotes; no unobserved candidate prices used.
                    for _ in range(3):
                        perturbed=obs.copy()
                        perturbed[initial]+=ensemble_rng.normal(0.,noise[initial])
                        alt=fit(market,k,t,perturbed,noise,[base.x,starts[1]],initial)
                        designs.append((jacobian(lambda x: heston_calls(market,k,t,decode(x))/noise,alt.x),
                            jacobian(lambda x: asian_payoffs(market,decode(x),z1,z2).mean(),alt.x)))
                available = np.array(sorted(set(range(len(k)))-set(initial)))
                n_add = 6
                for method in methods:
                    if method == "atm":
                        picked = available[np.lexsort((t[available],abs(k[available]-100)))[:n_add]]
                        ids = np.r_[initial,picked]
                    elif method == "uniform":
                        chosen = []
                        for mat, strike in [(1,80),(1,100),(1,120),(2,80),(2,100),(2,120)]:
                            chosen.append(np.where((t==mat)&(k==strike))[0][0])
                        ids = np.r_[initial,chosen]
                    elif method=="ensemble":
                        ids=ensemble_select(designs,initial,n_add)
                    else:
                        ids = select(j,initial,n_add,method,rng,g)
                    sol = fit(market,k,t,obs,noise,[base.x,*starts],ids)
                    estimate = decode(sol.x)
                    payoff = asian_payoffs(market,estimate,e1,e2)
                    diff = payoff-target_truth
                    held = np.array(sorted(set(range(len(k)))-set(ids)))
                    cov = np.linalg.inv(information(jacobian(
                        lambda x: heston_calls(market,k,t,decode(x))/noise,sol.x),ids))
                    gradient = jacobian(lambda x: asian_payoffs(market,decode(x),z1,z2).mean(),sol.x)
                    records.append(dict(regime=regime,noise=scale,repeat=rep,method=method,
                        quotes=len(ids),asian_truth=target_truth.mean(),
                        asian_estimate=payoff.mean(),asian_error=diff.mean(),
                        paired_mc_se=diff.std(ddof=1)/np.sqrt(len(diff)),
                        local_target_se=np.sqrt(max(0.,gradient@cov@gradient)),
                        vanilla_holdout_rmse=np.sqrt(np.mean((heston_calls(
                            market,k[held],t[held],estimate)-clean[held])**2)),
                        parameter_scaled_error=np.linalg.norm(sol.x-encode(p)),
                        optimizer_success=bool(sol.success),selected=";".join(map(str,ids))))
                print(regime,scale,rep+1,flush=True)
    with (out/"trials.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(records[0]))
        writer.writeheader(); writer.writerows(records)
    summary={}
    for method in methods:
        rows=[r for r in records if r["method"]==method]
        summary[method]={
            "trials":len(rows),
            "asian_rmse":float(np.sqrt(np.mean([r["asian_error"]**2 for r in rows]))),
            "median_local_target_se":float(np.median([r["local_target_se"] for r in rows])),
            "mean_holdout_vanilla_rmse":float(np.mean([r["vanilla_holdout_rmse"] for r in rows])),
            "fit_success_fraction":float(np.mean([r["optimizer_success"] for r in rows])),
        }
    environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__)
    (out/"summary.json").write_text(json.dumps(dict(config=vars(args),environment=environment,metrics=summary),indent=2)+"\n")
    fig,ax=plt.subplots(figsize=(8,4))
    ax.bar(methods,[summary[m]["asian_rmse"] for m in methods],color="#246c93")
    ax.set_ylabel("Asian call valuation RMSE ($)")
    ax.set_title("Synthetic quote selection: equal 12-contract budget")
    fig.tight_layout();fig.savefig(out/"quote_selection.png",dpi=160);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4))
    p=truth_sets["moderate"]
    for maturity in np.unique(t):
        mask=t==maturity
        vols=[implied_vol(market,ki,maturity,ci) for ki,ci in zip(k[mask],heston_calls(market,k[mask],t[mask],p))]
        ax.plot(k[mask],vols,marker="o",label=f"T={maturity:g}y")
    ax.set(xlabel="Strike ($)",ylabel="Implied volatility",title="Synthetic Heston volatility smiles")
    ax.legend();fig.tight_layout();fig.savefig(out/"smiles.png",dpi=160)
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    main()
