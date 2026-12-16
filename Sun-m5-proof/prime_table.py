"""Compute the finite-field data used in the power-sum argument.

Each line has p, number of distinct factors, reduced trace rows through
column 32, largest simple factor degree, and excluded top digits.
"""

import sys
import json
from time import monotonic
from verify import primes_upto, hg
from flint import nmod_mat, nmod_poly

C = 1800
L = 32


def traces(f, length):
    # For monic f, -x d(log f^*)/dx gives the power sums of its roots.
    h = f.reverse()
    a = -h.derivative().mul_low(h.inverse_series_trunc(length), length)
    return [int(a[i]) for i in range(length)]


def table_entry(p):
    h, _ = hg(p)
    q = p // 5
    f = h.reverse()
    lead, fs = f.factor()
    test = nmod_poly([int(lead)], p)
    for g, m in fs:
        test *= g**m
    if test != f:
        raise ArithmeticError("factorization")
    maximum = max((g.degree() for g, m in fs if m == 1), default=0)
    r = len(fs)
    cmax = min(q - 1, C)
    length = cmax + r + 1
    z = max(L, length)
    # Row j, column i is the (i+1)-st power sum.
    raw = [traces(g, z) for g, _ in fs]
    a, rank = nmod_mat([v[:L] for v in raw], p).rref()
    rows = [[int(y) for y in row] for row in a.tolist()[:rank]]
    if rank < r or r > L:
        return [p, r, rows, maximum, None]
    # Multiply by the top section P_c. Use H instead, then subtract
    # the few terms of H-P_c that affect the desired columns.
    coef = [int(h[i]) for i in range(length)]
    products = [nmod_poly(v, p).mul_low(h, length) for v in raw]
    b = [[int(t[i]) for i in range(length)] for t in products]
    exceptions = []
    # At indices c,...,c+r (zero-based) every trace from P_c is killed.
    # If the remaining r rows are independent, the original moments
    # through index c+r+1 determine all subsequent ones.
    for c in range(1, cmax + 1):
        sub = []
        for t, row in zip(b, raw):
            out = [t[c]]
            for i in range(1, r + 1):
                s = t[c + i]
                for j in range(i):
                    s -= row[j] * coef[c + i - j]
                out.append(s % p)
            sub.append(out)
        if nmod_mat(sub, p).rank() < r:
            exceptions.append(c)
    return [p, r, rows, maximum, exceptions]


def make(path, low, top, stride=1, offset=0):
    known = set()
    try:
        with open(path) as file:
            for line in file:
                known.add(json.loads(line)[0])
    except FileNotFoundError:
        pass
    t = monotonic()
    written = 0
    with open(path, "a") as output:
        for i, p in enumerate(primes_upto(top)):
            if p < low or i % stride != offset or p in known:
                continue
            entry = table_entry(p)
            output.write(json.dumps(entry, separators=(",", ":")) + "\n")
            output.flush()
            written += 1
            if written % 100 == 0 or written == 1:
                print(p, written, round(monotonic() - t, 1), flush=True)
    print("Done", written, round(monotonic() - t, 1), flush=True)


if __name__ == "__main__":
    make(sys.argv[1], *map(int, sys.argv[2:]))
