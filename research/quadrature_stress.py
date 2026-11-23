"""Stress the default quadrature on a bounded parameter sample."""
import csv
from pathlib import Path
import numpy as np
from hestonlab.pricing import Market,LOW,HIGH,heston_calls


def main():
    rng=np.random.default_rng(8491)
    k,t=np.meshgrid(np.arange(75.,126.,5.),[.05,.25,.5,1.,2.])
    rows=[]
    for i in range(60):
        p=LOW+(HIGH-LOW)*rng.uniform(size=5)
        a=heston_calls(Market(),k,t,p)
        b=heston_calls(Market(),k,t,p,320,360.)
        for maturity in np.unique(t):
            mask=t==maturity
            rows.append(dict(sample=i,maturity=maturity,max_abs_error=float(np.abs(a[mask]-b[mask]).max()),
                             v0=p[0],kappa=p[1],theta=p[2],xi=p[3],rho=p[4]))
    with Path("results/quadrature_stress.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    for maturity in np.unique(t):
        print(maturity,max(r["max_abs_error"] for r in rows if r["maturity"]==maturity))


if __name__=="__main__":main()
