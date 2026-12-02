"""Convert paired European option snapshots into forward-normalized observations."""
from collections import defaultdict
import csv
import numpy as np
from scipy.optimize import least_squares
from .pricing import Market,heston_calls
from .calibration import fit,encode,decode


def normalize_quotes(rows):
    """Require one synchronous European chain; infer discount and forward by parity."""
    expiries=defaultdict(dict)
    for row in rows:
        t,k,bid,ask=[float(row[n]) for n in ("maturity","strike","bid","ask")]
        side=row["type"].strip().upper()[:1]
        if not np.all(np.isfinite([t,k,bid,ask])) or not (.25<=t<=2 and k>0 and 0<bid<=ask):
            continue
        if side not in ("C","P"):continue
        key=(k,side)
        if key in expiries[t]:
            raise ValueError("duplicate maturity/strike/type; use one synchronous snapshot")
        expiries[t][key]=((bid+ask)/2,max((ask-bid)/2,.01),(ask-bid)/2)
    records=[]
    parity=[]
    for t,chain in sorted(expiries.items()):
        strikes=sorted({k for k,side in chain if (k,"C") in chain and (k,"P") in chain})
        held=set(strikes[2::4])
        k=np.asarray([strike for strike in strikes if strike not in held])
        if len(k)<5:continue
        diff=np.asarray([chain[(x,"C")][0]-chain[(x,"P")][0] for x in k])
        se=np.asarray([np.hypot(chain[(x,"C")][1],chain[(x,"P")][1]) for x in k])
        # Put-call parity C-P = discount * (F-K). Center strikes for conditioning.
        center=k.mean()
        design=np.column_stack([np.ones(len(k)),-(k-center)])
        initial=np.linalg.lstsq(design/se[:,None],diff/se,rcond=None)[0]
        start=np.array([initial[0],np.clip(initial[1],.5,1.2)])
        sol=least_squares(lambda x:(design@x-diff)/se,start,
                          bounds=([-np.inf,.5],[np.inf,1.2]),loss="soft_l1")
        discount=float(sol.x[1]);forward=float(center+sol.x[0]/discount)
        if forward<=0:continue
        parity.append(dict(maturity=t,pairs=len(k),forward=forward,discount=discount,
                           parity_mid_rmse=float(np.sqrt(np.mean((design@sol.x-diff)**2)))))
        for strike in strikes:
            ratio=strike/forward
            if not .7<=ratio<=1.3:continue
            side="P" if strike<forward else "C"
            mid,width,halfspread=chain[(strike,side)]
            call=mid+(discount*(forward-strike) if side=="P" else 0.)
            cp=call/(discount*forward)
            if not max(1-ratio,0)<cp<1:continue
            records.append(dict(maturity=t,strike=strike,ratio=ratio,
                                normalized_call=cp,weight_scale=max(width/(discount*forward),1e-6),
                                normalized_halfspread=halfspread/(discount*forward),
                                forward=forward,discount=discount,quote_side=side,
                                split="holdout" if strike in held else "train"))
    return records,parity


def calibrate_snapshot(rows):
    """Normalize one option snapshot, fit Heston on training quotes and score the holdout quotes."""
    records,parity=normalize_quotes(rows)
    if len(records)<12 or len(parity)<2:
        raise ValueError("insufficient usable paired quotes across maturities")
    t,k,c,sigma=[np.array([r[key] for r in records]) for key in
                 ("maturity","ratio","normalized_call","weight_scale")]
    holdout=np.array([i for i,r in enumerate(records) if r["split"]=="holdout"],dtype=int)
    train=np.array(sorted(set(range(len(t)))-set(holdout)))
    if len(train)<10 or len(holdout)==0:raise ValueError("insufficient holdout or training quotes")
    m=Market(spot=1.,rate=0.,dividend=0.)
    starts=[encode([.04,2.,.04,.5,-.6]),encode([.08,.5,.03,.7,-.7]),
            encode([.02,4.,.08,.25,-.3])]
    sol=fit(m,k,t,c,sigma,starts,train,nodes=320,cutoff=360.)
    pred=heston_calls(m,k,t,decode(sol.x),320,360.)
    refined=heston_calls(m,k,t,decode(sol.x),640,720.)
    for i,row in enumerate(records):
        row["model_normalized_call"]=float(pred[i])
        row["split"]="holdout" if i in holdout else "train"
    def rmse(ix):
        return float(np.sqrt(np.mean((pred[ix]-c[ix])**2)))
    return {"parameters":decode(sol.x).tolist(),"parameter_order":["v0","kappa","theta","xi","rho"],
            "optimizer_success":bool(sol.success),"train_quotes":len(train),"holdout_quotes":len(holdout),
            "train_normalized_rmse":rmse(train),"holdout_normalized_rmse":rmse(holdout),
            "max_normalized_quadrature_disagreement":float(np.max(np.abs(pred-refined))),
            "parity":parity,"records":records}


def read_snapshot(path):
    """Read an option snapshot CSV into a list of row dictionaries."""
    with open(path,newline="") as f:return list(csv.DictReader(f))
