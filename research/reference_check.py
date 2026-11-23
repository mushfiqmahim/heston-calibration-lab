"""Cross-check two different Heston characteristic and inversion implementations."""
import csv
from pathlib import Path
import numpy as np
from hestonlab.pricing import Market,heston_calls
from hestonlab.reference import lewis_calls


def main():
    cases={"moderate":[.04,2.,.05,.45,-.65],"high_vol":[.10,1.2,.075,.75,-.7],
           "low_vol":[.02,4.,.025,.22,-.35],"slow_reversion":[.06,.4,.025,.6,-.8]}
    market=Market(dividend=.012)
    strikes=np.arange(75.,126.,5.)
    rows=[]
    for name,p in cases.items():
        for t in [.25,.5,1.,2.]:
            fast=heston_calls(market,strikes,t,p)
            ref=lewis_calls(market,strikes,t,p)
            for k,a,b in zip(strikes,fast,ref):
                rows.append(dict(regime=name,maturity=t,strike=k,closed_form=a,ode_lewis=b,error=a-b))
            print(name,t,float(np.max(np.abs(fast-ref))),flush=True)
    with Path("results/reference_check.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print("Max absolute price difference:",max(abs(r["error"]) for r in rows))


if __name__=="__main__":
    main()
