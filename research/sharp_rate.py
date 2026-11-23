"""Validate leading scaled-characteristic coefficients and vanilla gap exponents."""
import csv
import json
from pathlib import Path
import numpy as np
from hestonlab.pricing import Market,heston_calls
from hestonlab.sharp_rate import scaled_log_transform,leading_scaled_log_gap


def main():
    m=Market()
    out=Path("results")
    rows=[];summary={}
    for rho in [-.65,0.]:
        p=[.04,.5,.10,.45,rho];q=[.04,4.,.0475,.45,rho]
        label="correlated" if rho else "uncorrelated"
        exponent,coefficient=leading_scaled_log_gap(p,q,1.3)
        for days in [.125,.25,.5,1.,2.,4.,8.,16.]:
            t=days/365
            strikes=m.spot*np.exp(np.linspace(-3,3,25)*np.sqrt(.04*t)+(m.rate-m.dividend)*t)
            a,b=[heston_calls(m,strikes,t,x,768,4000.) for x in [p,q]]
            af,bf=[heston_calls(m,strikes,t,x,1024,5000.) for x in [p,q]]
            gap=scaled_log_transform(p,t,1.3,.03)-scaled_log_transform(q,t,1.3,.03)
            scaled=gap/t**(exponent/2)
            rows.append(dict(regime=label,maturity_days=days,
                max_vanilla_gap=float(np.max(np.abs(a-b))),
                max_refinement_difference=float(max(np.max(np.abs(a-af)),np.max(np.abs(b-bf)))),
                theoretical_price_order=(exponent+1)/2,
                scaled_transform_gap_real=float(scaled.real),scaled_transform_gap_imag=float(scaled.imag),
                leading_coefficient_real=float(coefficient.real),leading_coefficient_imag=float(coefficient.imag),
                coefficient_relative_error=float(abs(scaled-coefficient)/abs(coefficient))))
        data=[r for r in rows if r["regime"]==label][:4]
        slope=np.polyfit(np.log([r["maturity_days"] for r in data]),np.log([r["max_vanilla_gap"] for r in data]),1)[0]
        summary[label]={"predicted_order":(exponent+1)/2,"observed_loglog_slope":float(slope),
                        "smallest_maturity_coefficient_relative_error":data[0]["coefficient_relative_error"],
                        "smallest_maturity_price_gap":data[0]["max_vanilla_gap"]}
    with (out/"sharp_rate.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (out/"sharp_rate.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":main()
