"""Price enclosures tested at multiple precisions and model parameters."""
import json
from pathlib import Path
from hestonlab.pricing import Market,heston_calls
from hestonlab.interval_pricing import interval_call


def main():
    cases=[]
    m=Market(dividend=.01)
    for p,k,t in [([.04,2.,.05,.45,-.65],100.,.25),
                  ([.06,.4,.025,.6,-.8],75.,.25),
                  ([.04,.5,.10,.15,-.65],105.,.02),
                  ([.04,2.,.04,.45,0.],120.,2.)]:
        row=interval_call(m,k,t,p,tolerance=1e-5,dps=35)
        ref=float(heston_calls(m,k,t,p,1024,3000.))
        row.update(parameters=p,strike=k,maturity=t,refined_price=ref,
                   reference_inside=bool(row["lower"]<=ref<=row["upper"]))
        cases.append(row);print(row,flush=True)
    # Independent higher precision for the first contract.
    repeat=interval_call(m,100.,.25,cases[0]["parameters"],tolerance=1e-5,dps=50)
    Path("results/interval_pricing_check.json").write_text(
        json.dumps(dict(cases=cases,higher_precision_repeat=repeat),indent=2)+"\n")
    print("50-digit repeat",repeat,flush=True)


if __name__=="__main__":main()
