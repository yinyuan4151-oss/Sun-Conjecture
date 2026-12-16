"""Second construction of the finite-field data, using Rabin's test.

This code has its own coefficient formula, checks irreducibility of each
proposed factor, checks each power-sum generating function by multiplication,
and constructs the shifted rank matrices by a different convolution.
The only shared conventions with prime_table.py are the table format, the
32 columns and the range 1..1800 of the offsets to check.
"""

import json
import sys
from time import monotonic
from pathlib import Path
from math import isqrt
import verify  # includes the optional local package location
from flint import nmod_poly, nmod_mat
from rabin import rabin


def primes(top):
    for v in range(7, top + 1):
        if all(v % d for d in range(2, isqrt(v) + 1)):
            yield v


def independent_row(p):
    q = p // 5
    factorials = [1]
    for j in range(1, 5 * q + 1):
        factorials.append(factorials[-1] * j % p)
    coefficients = [
        factorials[5 * i] * pow(factorials[i], -5, p) % p for i in range(q + 1)
    ]
    H = nmod_poly(coefficients, p)
    f = H.reverse()
    lead, fs = f.factor()
    r = len(fs)
    cap = min(q - 1, 1800)
    L = max(32, cap + r + 1)
    V = []
    largest = 0
    product = nmod_poly([1], p)
    for i, (g, m) in enumerate(fs):
        if m <= 0 or g.degree() < 1 or int(g[g.degree()]) != 1 or not rabin(g):
            raise ArithmeticError(("irreducibility", p, i))
        if any(g == a for a, _ in fs[:i]):
            raise ArithmeticError(("repetition", p, i))
        product *= g**m
        if m == 1:
            largest = max(g.degree(), largest)
        a = g.reverse()
        v = (-a.derivative() * a.inverse_series_trunc(L)).truncate(L)
        if (a * v + a.derivative()).truncate(L):
            raise ArithmeticError(("trace identity", p, i))
        V.append(v)
    if product != f or int(lead) != 1:
        raise ArithmeticError(("product", p))
    base = nmod_mat([[int(v[j]) for j in range(32)] for v in V], p)
    E, rank = base.rref()
    rows = [[int(x) for x in row] for row in E.tolist()[:rank]]
    if rank < r or r > 32:
        return [p, r, rows, largest, None]
    # [x^(c+k)] P_c V equals [x^c] H floor(V/x^k).
    truncated = H.truncate(cap + 1)
    products = [
        [truncated.mul_low(v.right_shift(k), cap + 1) for k in range(r + 1)] for v in V
    ]
    exceptions = []
    for c in range(1, cap + 1):
        matrix = nmod_mat([[int(t[c]) for t in row] for row in products], p)
        if matrix.rank() != r:
            exceptions.append(c)
    return [p, r, rows, largest, exceptions]


def build(path, top, stride=1, offset=0):
    if not 0 <= offset < stride:
        raise ValueError("stride and offset")
    start = monotonic()
    count = 0
    known = set()
    if Path(path).exists():
        with open(path) as file:
            known = {json.loads(line)[0] for line in file}
    with open(path, "a") as output:
        for i, p in enumerate(primes(top)):
            if i % stride != offset or p in known:
                continue
            row = independent_row(p)
            output.write(json.dumps(row, separators=(",", ":")) + "\n")
            output.flush()
            count += 1
            if count % 100 == 0:
                print(
                    "offset",
                    offset,
                    "through",
                    p,
                    "time",
                    round(monotonic() - start, 1),
                    flush=True,
                )
    print(
        "offset", offset, "completed", count, round(monotonic() - start, 1), flush=True
    )


def compare(top, paths):
    from intervals import tables

    original = tables(top)
    done = set()
    for path in paths:
        with open(path) as file:
            for line in file:
                x = json.loads(line)
                p = x[0]
                if p > top:
                    continue
                if p in done or x != [p, *original[p]]:
                    raise ArithmeticError(("record", p))
                done.add(p)
    if sorted(done) != list(primes(top)) or len(done) != len(original):
        raise ArithmeticError("coverage")
    print(
        "Matched all",
        len(done),
        "records through",
        top,
        "using the second construction.",
    )


if __name__ == "__main__":
    if sys.argv[1] == "--compare":
        compare(int(sys.argv[2]), sys.argv[3:])
    else:
        build(sys.argv[1], *map(int, sys.argv[2:]))
