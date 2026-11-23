"""Calibrate a user-provided, licensed, synchronous European option snapshot."""
import argparse
import json
from pathlib import Path
from hestonlab.market_data import read_snapshot,calibrate_snapshot


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("csv",help="maturity,strike,type,bid,ask; European option quotes only")
    p.add_argument("--output",default="market_fit.json")
    args=p.parse_args()
    result=calibrate_snapshot(read_snapshot(args.csv))
    Path(args.output).write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k!="records"},indent=2))


if __name__=="__main__":
    main()
