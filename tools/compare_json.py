"""Compare two JSON result files numerically, allowing floating-point noise.

Usage: python tools/compare_json.py expected.json actual.json [--rtol 1e-7] [--atol 1e-12]
Exits non-zero if any value differs beyond tolerance or the structure changes.
"""
import argparse
import json
import math
import sys


def compare(a, b, path, rtol, atol, problems):
    if isinstance(a, dict) and isinstance(b, dict):
        if a.keys() != b.keys():
            problems.append(f"{path}: keys differ")
        for k in a.keys() & b.keys():
            compare(a[k], b[k], f"{path}.{k}", rtol, atol, problems)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            problems.append(f"{path}: length {len(a)} vs {len(b)}")
        for i, (x, y) in enumerate(zip(a, b)):
            compare(x, y, f"{path}[{i}]", rtol, atol, problems)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        if not math.isclose(a, b, rel_tol=rtol, abs_tol=atol):
            problems.append(f"{path}: {a} vs {b}")
    elif a != b:
        problems.append(f"{path}: {a!r} vs {b!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("expected")
    parser.add_argument("actual")
    parser.add_argument("--rtol", type=float, default=1e-7)
    parser.add_argument("--atol", type=float, default=1e-12)
    args = parser.parse_args()
    with open(args.expected) as f:
        expected = json.load(f)
    with open(args.actual) as f:
        actual = json.load(f)
    problems = []
    compare(expected, actual, "$", args.rtol, args.atol, problems)
    for p in problems[:20]:
        print(p)
    print("OK: results reproduce within tolerance" if not problems
          else f"{len(problems)} values differ beyond tolerance")
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
