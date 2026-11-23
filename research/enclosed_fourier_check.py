"""Check analytic integration budgets against independently refined prices."""
import json
from pathlib import Path
from hestonlab.pricing import Market,heston_calls
from hestonlab.enclosed_fourier import lewis_simpson


def main():
    m=Market(dividend=.01)
    cases=[]
    for p,k,t in [([.04,2.,.05,.45,-.65],100.,.25),
                  ([.06,.4,.025,.6,-.8],75.,.25),
                  ([.04,.5,.1,.15,-.65],105.,.02),
                  ([.04,2.,.04,.45,0.],120.,2.)]:
        row=lewis_simpson(m,k,t,p,tolerance=1e-5)
        reference=float(heston_calls(m,k,t,p,1024,3000.))
        row.update(params=p,strike=k,maturity=t,refined_price=reference,
                   observed_difference=abs(reference-row["price"]))
        cases.append(row)
        print(k,t,row,flush=True)
    Path("results/enclosed_fourier_check.json").write_text(json.dumps(cases,indent=2)+"\n")


if __name__=="__main__":main()
