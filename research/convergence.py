"""Coupled time-step refinement for fixed monitoring dates and vanilla benchmark."""
from pathlib import Path
import csv
import numpy as np
from hestonlab.pricing import Market, heston_calls, path_statistics


def main():
    rng=np.random.default_rng(67008)
    n=24000
    fine=256
    z1,z2=[rng.standard_normal((n,fine)) for _ in range(2)]
    m=Market()
    rows=[]
    for label,p in [("moderate",[.04,2.,.05,.45,-.65]),("high_vol",[.10,1.2,.075,.75,-.7])]:
        benchmark=float(heston_calls(m,100.,1.,p))
        samples={}
        for steps in [64,128,256]:
            group=fine//steps
            a,b=[z.reshape(n,steps,group).sum(axis=2)/np.sqrt(group) for z in (z1,z2)]
            terminal,avg,minimum=path_statistics(m,p,a,b,monitor_every=steps//64)
            samples[steps]=np.exp(-m.rate)*np.stack([
                np.maximum(terminal-100,0.),np.maximum(avg-100,0.),
                np.maximum(100-terminal,0.)*(minimum>85)],axis=1)
        for steps,pay in samples.items():
            for i,kind in enumerate(["vanilla","asian","barrier"]):
                diff=pay[:,i]-samples[fine][:,i]
                rows.append(dict(regime=label,steps=steps,contract=kind,
                    price=pay[:,i].mean(),mc_se=pay[:,i].std(ddof=1)/np.sqrt(n),
                    diff_vs_256=diff.mean(),paired_se=diff.std(ddof=1)/np.sqrt(n),
                    analytic_vanilla=benchmark if i==0 else ""))
    with Path("results/convergence.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print("Saved 18 convergence observations.")


if __name__=="__main__":
    main()
