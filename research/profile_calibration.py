"""Profile kappa to reveal observationally similar parameter sets."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from hestonlab.pricing import Market, heston_calls, asian_payoffs
from hestonlab.calibration import fit, encode, decode


def main():
    rng=np.random.default_rng(11472)
    market=Market()
    p=np.array([.04,2.,.05,.45,-.65])
    k,t=np.meshgrid(np.arange(75.,126.,5.),[.25,.5,1.,2.])
    k,t=k.ravel(),t.ravel()
    clean=heston_calls(market,k,t,p)
    noise=np.full(len(k),.10)
    obs=clean+rng.normal(0.,noise)
    x0=encode([.05,2.,.05,.5,-.5])
    z1,z2=[rng.standard_normal((24000,64)) for _ in range(2)]
    rows=[]
    for label,ids in [
        ("sparse",np.where((t<=.5)&(abs(k-100)<=5))[0]),
        ("full",np.arange(len(k)))
    ]:
        best=fit(market,k,t,obs,noise,[x0,rng.uniform(.1,.9,5)],ids)
        best_loss=float(best.fun@best.fun)
        reference=asian_payoffs(market,decode(best.x),z1,z2)
        free=np.array([0,2,3,4])
        for fixed in np.unique(np.r_[np.linspace(0,1,35),best.x[1]]):
            def expand(y):
                x=np.zeros(5);x[1]=fixed;x[free]=y
                return x
            def residual(y):
                return (heston_calls(market,k[ids],t[ids],decode(expand(y)))-obs[ids])/noise[ids]
            fits=[least_squares(residual,np.clip(start,1e-7,1-1e-7),bounds=(0.,1.),
                                max_nfev=180) for start in [best.x[free],x0[free]]]
            sol=min(fits,key=lambda s:s.fun@s.fun)
            par=decode(expand(sol.x))
            pay=asian_payoffs(market,par,z1,z2)
            diff=pay-reference
            rows.append(dict(design=label,kappa=par[1],v0=par[0],theta=par[2],
                             xi=par[3],rho=par[4],loss=float(sol.fun@sol.fun),
                             delta_loss=float(sol.fun@sol.fun-best_loss),
                             asian_price=float(pay.mean()),paired_se=float(diff.std(ddof=1)/np.sqrt(len(diff))),
                             fit_success=bool(sol.success)))
    out=Path("results")
    with (out/"profile.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    summary={}
    fig,axes=plt.subplots(1,2,figsize=(10,4))
    for label in ["sparse","full"]:
        items=[r for r in rows if r["design"]==label]
        accepted=[r for r in items if r["delta_loss"]<=3.84]
        summary[label]={"accepted_grid_points":len(accepted),
                        "kappa_range":[min(r["kappa"] for r in accepted),max(r["kappa"] for r in accepted)],
                        "asian_price_range":[min(r["asian_price"] for r in accepted),max(r["asian_price"] for r in accepted)]}
        axes[0].plot([r["kappa"] for r in items],[r["delta_loss"] for r in items],label=label)
        axes[1].plot([r["kappa"] for r in accepted],[r["asian_price"] for r in accepted],marker=".",label=label)
    axes[0].axhline(3.84,linestyle="--",color="gray")
    axes[0].set(xlabel="Mean reversion kappa",ylabel="Increase in weighted loss",ylim=(-.2,16))
    axes[1].set(xlabel="Mean reversion kappa",ylabel="Asian call price ($)")
    for ax in axes:ax.legend()
    fig.suptitle("Calibration profile: sparse versus full quote panel")
    fig.tight_layout();fig.savefig(out/"profile.png",dpi=160)
    (out/"profile_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    main()
