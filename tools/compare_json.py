"""Compare two JSON result files numerically, allowing floating-point noise.

Usage: python tools/compare_json.py expected.json actual.json [--rtol 1e-7] [--atol 1e-12]
       [--key-atol NAME=TOL ...]   looser absolute tolerance for named diagnostic fields
Exits non-zero if any value differs beyond tolerance or the structure changes.
"""
import argparse
import json
import math
import sys


def compare(a, b, path, rtol, atol, problems, key_atol=None, key=None):
    if isinstance(a, dict) and isinstance(b, dict):
        if a.keys() != b.keys():
            problems.append(f"{path}: keys differ")
        for k in a.keys() & b.keys():
            compare(a[k], b[k], f"{path}.{k}", rtol, atol, problems, key_atol, k)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            problems.append(f"{path}: length {len(a)} vs {len(b)}")
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, f"{path}[{i}]", rtol, atol, problems, key_atol, key)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        tol = (key_atol or {}).get(key, atol)
        if not math.isclose(a, b, rel_tol=rtol, abs_tol=tol):
            problems.append(f"{path}: {a} vs {b}")
    elif a != b:
        problems.append(f"{path}: {a!r} vs {b!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("expected")
    parser.add_argument("actual")
    parser.add_argument("--rtol", type=float, default=1e-7)
    parser.add_argument("--atol", type=float, default=1e-12)
    parser.add_argument("--key-atol", action="append", default=[], metavar="NAME=TOL")
    args = parser.parse_args()
    with open(args.expected) as f:
        expected = json.load(f)
    with open(args.actual) as f:
        actual = json.load(f)
    problems = []
    key_atol = {k: float(v) for k, v in (item.split("=", 1) for item in args.key_atol)}
    compare(expected, actual, "$", args.rtol, args.atol, problems, key_atol)
    for p in problems[:20]:
        print(p)
    print("OK: results reproduce within tolerance" if not problems
          else f"{len(problems)} values differ beyond tolerance")
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
