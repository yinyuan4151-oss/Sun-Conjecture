"""Independent check of all eight weighted real-interval bounds.

Uses Decimal logarithms with outward error checks, its own tests of the
admissible (p,c), direct evaluation on the eight minimum cells, and a second
C++ traversal of all intervals in order of increasing exponent for each
fixed top digit. Only the Python standard library is needed here.
"""

from argparse import ArgumentParser
from bisect import bisect_right
from decimal import Decimal, getcontext
from functools import lru_cache
from glob import glob
import json
from math import isqrt
from pathlib import Path
import subprocess
import tempfile

SCALE = 10**12
getcontext().prec = 80
# start, stop, cells per unit, input length, output length, prime cap,
# digit cap, first minimum (scaled), expected minimum weight (x 1000).
STEPS = [
    (23, 200, 10000, 32, 200, 20000, 16, 23002900000000, 2846838),
    (23, 200, 10000, 200, 1200, 58000, 165, 27050600000000, 11990956),
    (23, 200, 50000, 1200, 2000, 58000, 1165, 29003000000000, 23135599),
    (23, 200, 50000, 2000, 3125, 58000, 1800, 29429100000000, 26699348),
    (23, 200, 50000, 3125, 0, 58000, 1800, 29429960000000, 1137254),
    (200, 97000, 40, 32, 200, 20000, 16, 44952775000000000, 6657025),
    (200, 97000, 400, 200, 3125, 58000, 150, 213202500000000, 26813472),
    (200, 97000, 200, 3125, 0, 58000, 32, 255780000000000, 6898632),
]


@lru_cache(maxsize=None)
def lp(t):
    if t == 1:
        return 0
    v = Decimal(t).ln() * SCALE
    assert v - int(v) > Decimal("1e-48")
    assert v - int(v) < 1 - Decimal("1e-48")
    return int(v)


def read():
    t = {}
    for file in glob("primes-*.jsonl"):
        for line in open(file):
            p, r, rows, b, bad = json.loads(line)
            if p > 58000:
                break
            assert p not in t
            assert len(rows) == r and r <= 20
            t[p] = r, b, set(bad)
    ps = [p for p in range(7, 58001) if all(p % z for z in range(2, isqrt(p) + 1))]
    assert sorted(t) == ps
    return t


def emit(table, out):
    print(len(STEPS), file=out)
    for start, stop, k, known, target, top, cap, witness, minimum in STEPS:
        step = SCALE // k
        assert step * k == SCALE and witness % step == 0
        assert start * SCALE <= witness < stop * SCALE
        offsets = [(lp(5 * c + 1) + 1 - lp(5), lp(c + 1)) for c in range(cap + 1)]
        lefts = [a for a, _ in offsets]
        expected = lp(4000 * 12000 * 3125**target) + 1
        if target == 0:
            expected = lp((12000 * 3125 + 120) ** 2) + 1
        assert minimum * 10**9 > expected
        print(start, stop, k, minimum, witness, len(offsets), file=out)
        for a, b in offsets:
            print(a, b, file=out)
        count = mass = 0
        for p in sorted(table):
            r, largest, bad = table[p]
            if p > top or (
                target == 0 and (p // 5 < 6000 or largest * (p - 1) <= 60000)
            ):
                continue
            good = [
                c
                for c in range(cap + 1)
                if c < p // 5
                and c not in bad
                and (c == 0 or c + r + 1 <= known)
                and (target != 0 or largest > max(1, c))
            ]
            if not good:
                continue
            lo = lp(p)
            wt = int(Decimal(p).ln() * 1000)
            assert wt == lo // 10**9
            print(lo, wt, len(good), *good, file=out)
            # Direct membership for a single cell with no range updates.
            # At most one exponent and one top digit can work.
            hit = 0
            m = witness // lo
            for ell in range(max(m - 1, 1), m + 2):
                c = bisect_right(lefts, witness - ell * (lo + 1)) - 1
                if c in good and witness + step <= ell * lo + offsets[c][1]:
                    hit += 1
            assert hit <= 1
            count += hit
            mass += wt * hit
        assert mass == minimum
        print(0, file=out)
        print(
            f"Direct minimum cell at {witness}. {count} primes. Weight x 1000 = {mass}.",
            flush=True,
        )


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cxx", default="c++")
    parser.add_argument("--sanitize", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise ValueError("Run this audit without -O so all checks are active.")
    with tempfile.TemporaryDirectory(prefix="sun-grid-") as td:
        root = Path(td)
        data = root / "data.txt"
        with data.open("w") as out:
            emit(read(), out)
        exe = root / "grid"
        cmd = [args.cxx, "-std=c++17", "-O3", "-Wall", "-Wextra"]
        if args.sanitize:
            cmd += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
        src = Path(__file__).with_suffix(".cpp")
        subprocess.run(cmd + [src, "-o", exe], check=True)
        with data.open() as inp:
            subprocess.run([exe], check=True, stdin=inp)
    print("Verified all grid weights and first minimum locations.")


if __name__ == "__main__":
    main()
