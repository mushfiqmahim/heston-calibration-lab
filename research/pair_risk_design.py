"""Optimize the exact worst pairwise minimax-risk criterion."""
import json
from pathlib import Path
import numpy as np
from hestonlab.pricing import Market,heston_calls,variance_swap
from hestonlab.pair_design import pair_information,maximin_design,minimax_pair_risk_design,worst_two_point_risk
from research.pair_design import library


def main():
    models=library([.03,.05,.08],[.015,.035],[.4,.8,1.5,3.,6.])
    k,t=np.meshgrid(np.arange(75.,126.,5.),[.02,.08,.25,.5,1.,2.]);k,t=k.ravel(),t.ravel()
    p=np.array([heston_calls(Market(),k,t,m,320,360.) for m in models])
    w=np.array([variance_swap(m) for m in models])
    info,gaps=pair_information(p,w,.10,.004)
    maximin,_=maximin_design(info,8)
    ids,diagnostics=minimax_pair_risk_design(info,gaps,8,initial=maximin)
    report=dict(optimization=diagnostics,maximin_risk=worst_two_point_risk(info,gaps,maximin),
                minimax_pair_risk=worst_two_point_risk(info,gaps,ids),
                maximin_quotes=[f"{t[i]:g}y@{k[i]:g}" for i in maximin],
                minimax_quotes=[f"{t[i]:g}y@{k[i]:g}" for i in ids])
    Path("results/pair_risk_design.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))


if __name__=="__main__":main()
