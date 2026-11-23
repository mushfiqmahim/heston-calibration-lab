"""Stratified paired bootstrap of RMSE differences in the simulated experiment."""
import csv
import json
from pathlib import Path
import numpy as np


def main():
    results=Path("results")
    with (results/"trials.csv").open() as f: rows=list(csv.DictReader(f))
    groups={}
    for row in rows:
        condition=(row["regime"],row["noise"])
        groups.setdefault(condition,{}).setdefault(int(row["repeat"]),{})[row["method"]]=float(row["asian_error"])
    methods=sorted(next(iter(next(iter(groups.values())).values())))
    data=[np.array([[trial[m] for m in methods] for trial in group.values()]) for group in groups.values()]
    rng=np.random.default_rng(441)
    draws=np.concatenate([d[rng.integers(0,len(d),size=(5000,len(d)))] for d in data],axis=1)
    rmse=np.sqrt(np.mean(draws**2,axis=1))
    actual=np.sqrt(np.mean(np.concatenate(data)**2,axis=0))
    c=methods.index("c-optimal")
    report={}
    for i,m in enumerate(methods):
        if i==c: continue
        diff=rmse[:,c]-rmse[:,i]
        report[m]={"c_optimal_minus_baseline_rmse":float(actual[c]-actual[i]),
                   "bootstrap_percentiles_95":np.quantile(diff,[.025,.975]).tolist()}
    (results/"paired_bootstrap.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    main()
