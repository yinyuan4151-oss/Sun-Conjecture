"""Independent check of the first 32 power sums by short linear forms.

The vector w=(W_2,...,W_5) satisfies |w_i| <= C*A^(i+2), i=0,1,2,3.
For each interval, find four independent integer rows b with
    b*w = 0 mod p  for the chosen primes p,
    C*sum_i |b_i| A^(i+2) < product(p).
Thus b*w vanishes over Z, forcing w=0. The rows are found by LLL
on a dual lattice. The final test uses only congruences, determinants,
and integer bounds. It does not use a lattice index or cofactor estimates.
"""

from decimal import Decimal, getcontext
from glob import glob
import json
from math import prod
from pathlib import Path
import sys
from time import monotonic

sys.path.insert(0, str(Path(__file__).resolve().parent / ".local-deps"))
from flint import fmpz_mat

A = 3125
C = 4000 * 12000
L = 4
SCALE = 10**12
getcontext().prec = 75
POWERS = [A ** (j + 2) for j in range(L)]
BOUND = C**L * prod(POWERS)
GOAL = 16**L * BOUND


def lower(t):
    if t <= 1:
        raise ValueError(t)
    x = Decimal(t).ln() * SCALE
    if not Decimal("1e-45") < x - int(x) < 1 - Decimal("1e-45"):
        raise ArithmeticError("log too close to boundary")
    return int(x)


def data():
    table = {}
    for name in glob("primes-*.jsonl"):
        for line in open(name):
            p, r, rows, _, _ = json.loads(line)
            if p > 20000 or len(rows) != r or not 1 <= r <= 7:
                continue
            if any(
                row[:r] != [int(j == i) for j in range(r)] for i, row in enumerate(rows)
            ):
                continue
            if p in table:
                raise ArithmeticError("duplicate prime")
            table[p] = [row[1 : L + 1] for row in rows[1:]]
    return [
        (p, lower(p), rows)
        for p, rows in sorted(table.items(), key=lambda x: (len(x[1]), -x[0]))
    ]


def find_forms(chosen, modulus):
    # Solve the dual congruences starting at the last coordinate.
    B = [[0] * L for _ in range(L)]
    for j in reversed(range(L)):
        cond = [(p, v[j]) for p, v in chosen if j < len(v)]
        m = prod(p for p, _ in cond)
        B[j][j] = m
        for p, v in cond:
            lift = (m // p) * pow(m // p, -1, p)
            for i in range(j + 1, L):
                B[i][j] -= lift * sum(v[k] * B[i][k] for k in range(j + 1, i + 1))
        for i in range(j + 1, L):
            B[i][j] %= m
    E = fmpz_mat([[b * a for b, a in zip(row, POWERS)] for row in B]).lll(delta=0.91)
    if not E.det():
        raise ArithmeticError("dependent linear forms")
    for row in E.tolist():
        if C * sum(map(abs, row)) >= modulus:
            return False
        if any(x % a for x, a in zip(row, POWERS)):
            raise ArithmeticError("nonintegral form")
        b = [int(x) // a for x, a in zip(row, POWERS)]
        for p, v in chosen:
            for s in v:
                if (b[0] * s[0] + b[1] * s[1] + b[2] * s[2] + b[3] * s[3]) % p:
                    raise ArithmeticError("nonorthogonal form")
    return True


def verify(start=23, stop=97000):
    primes = data()
    five = lower(5)
    counts = [0] * 30
    now = monotonic()

    def step(left, right, depth):
        weights = [1] * 7
        mod = 1
        score = 1
        chosen = []
        more = []
        for p, logp, rows in primes:
            # The largest exponent whose lower boundary is to
            # the left of this cell is the only exponent to test.
            ell = (left + five) // (logp + 1)
            if ell * logp <= right:
                continue
            r = 1 + len(rows)
            weights[r - 1] *= p
            if r <= L:
                if score >= GOAL:
                    more.append((p, rows))
                    continue
                mod *= p
                score *= p ** (L + 1 - r)
                chosen.append((p, rows))
        # After W_1 through W_5, use ranks <= 5 for W_6, <=6 for
        # W_7, and <=7 for all the rest through W_32.
        u = prod(weights[:5])
        if (
            u > C * A**6
            and u * weights[5] > C * A**7
            and u * weights[5] * weights[6] > C * A**32
            and score > BOUND
            and (
                find_forms(chosen, mod)
                or (more and find_forms(chosen + more, mod * prod(p for p, _ in more)))
            )
        ):
            counts[depth] += 1
            return
        mid = (left + right) // 2
        if mid == left or depth >= len(counts) - 1:
            raise ArithmeticError(("uncovered", left, right))
        step(left, mid, depth + 1)
        step(mid, right, depth + 1)

    for i in range(start, stop):
        step(i * SCALE, (i + 1) * SCALE, 0)
        if (i + 1) % 50000 == 0:
            print(
                "Through",
                i + 1,
                "cells",
                sum(counts),
                "seconds",
                round(monotonic() - now, 1),
                flush=True,
            )
    if sum(n << (len(counts) - i) for i, n in enumerate(counts)) != (
        stop - start
    ) << len(counts):
        raise ArithmeticError("cell coverage")
    print(
        "Cells by bisection depth:",
        counts[: 1 + max(i for i, c in enumerate(counts) if c)],
    )
    print(
        "Verified W_1 through W_32 by independent linear forms for",
        start,
        "<= log N <=",
        stop,
    )


if __name__ == "__main__":
    verify(*map(int, sys.argv[1:]))
