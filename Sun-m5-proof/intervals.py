"""Write rigorous fixed-point data and thresholds to the coverage checker."""

import sys
import json
from glob import glob
from trace_check import A, D, scale, loglo
from verify import primes_upto
from prime_table import C


def tables(top):
    tbl = {}
    for path in sorted(glob("primes-*.jsonl")):
        with open(path) as lines:
            for line in lines:
                p, r, rows, e, exc = json.loads(line)
                if p > top:
                    break
                if p in tbl:
                    raise ArithmeticError("duplicate prime")
                tbl[p] = (r, rows, e, exc)
    if sorted(tbl) != primes_upto(top):
        raise ArithmeticError("incomplete table")
    return tbl


def feed(top):
    tbl = tables(top)
    print(scale, C, D)
    for c in range(C + 1):
        # Logarithmic lower boundary rounded up, upper rounded down.
        lo = loglo(5 * c + 1) + 1 - loglo(5)
        hi = loglo(c + 1)
        print(lo, hi)
    for s in [0, 200, 1200, 2000, 3125]:
        power_limit = loglo(4000 * D * A**s) + 1
        if s == 0:
            power_limit = loglo((D * A + 120) ** 2) + 1
        print(s, power_limit)
    for p in sorted(tbl):
        r, rows, e, exc = tbl[p]
        if exc is None or len(rows) != r or r > 32:
            continue
        print(p, loglo(p), r, e, len(exc), *exc)
    print(0)


if __name__ == "__main__":
    feed(int(sys.argv[1]) if len(sys.argv) > 1 else 58000)
