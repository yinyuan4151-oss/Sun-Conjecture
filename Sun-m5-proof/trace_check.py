"""Prove the moment identities up to 32 on the full range of log N."""

from verify import primes_upto
from time import monotonic
from glob import glob
import sys
from flint import fmpz_mat, arb, ctx
from math import prod, log
import json

A = 3125
D = 12000
scale = 10**12
ctx.prec = 100


def loglo(p):
    scaled = arb(p).log() * scale
    n = int(scaled.floor().unique_fmpz())
    if (p != 1 and not scaled > n) or not scaled < n + 1:
        raise ArithmeticError("logarithm is too close to a grid boundary")
    return n


def fetch(limit):
    data = {}
    for path in sorted(glob("primes-*.jsonl")):
        with open(path) as file:
            for line in file:
                p, n, rows, _, _ = json.loads(line)
                if p > limit:
                    break
                if len(rows) != n or n > 12 or not n:
                    continue
                if any(
                    row[j] != int(j == m)
                    for m, row in enumerate(rows)
                    for j in range(n)
                ):
                    continue
                if p in data:
                    raise ArithmeticError("duplicate prime")
                data[p] = rows
    if not set(data).issubset(primes_upto(limit)):
        raise ArithmeticError("invalid prime")
    return dict(sorted(data.items()))


def confirm_rows(L, primes, data, E):
    """Confirm the generated basis directly, independent of the CRT algorithm."""
    powers = [A ** (L - 1 - j) for j in range(L)]
    q = []
    for row in E:
        if any(x % k for x, k in zip(row, powers)):
            raise ArithmeticError("scale mismatch")
        q.append([int(x) // k for x, k in zip(row, powers)])
    index = 1
    for p in primes:
        rows = data[p]
        r = len(rows)
        index *= p ** (L - r)
        for row in q:
            for j in range(r, L):
                if (sum(row[i] * rows[i][j] for i in range(r)) - row[j]) % p:
                    raise ArithmeticError(("unmet trace congruence", p, j))
    if abs(fmpz_mat(q).det()) != index:
        raise ArithmeticError("lattice index")


def lattice(L, primes, data, audit=False):
    basis = [[0] * L for j in range(L)]
    det = 1
    # Form the triangular row basis by solving for each next coordinate.
    for i in range(L):
        system = [p for p in primes if len(data[p]) <= i]
        m = prod(system)
        det *= m
        basis[i][i] = m
        weights = [0] * i
        for p in system:
            a = (m // p) * pow(m // p, -1, p)
            for j, r in enumerate(data[p]):
                weights[j] += a * r[i]
        for j in range(i):
            basis[j][i] = sum(a * b for a, b in zip(weights[j:], basis[j][j:i])) % m
    v = [A ** (L - 1 - j) for j in range(L)]
    lattice = fmpz_mat([[a * b for a, b in zip(row, v)] for row in basis])
    t, transform = lattice.lll(delta=0.77, transform=True)
    if transform * lattice != t or abs(t.det()) != det * prod(v):
        raise ArithmeticError("determinant mismatch")
    reduced = t.tolist()
    rows = [sum(map(abs, row)) for row in reduced]
    bound = (prod(rows) // min(rows)) * L * D * 4000 * A ** (L + 1)
    if bound >= det * prod(v):
        return False
    if audit:
        confirm_rows(L, primes, data, reduced)
    return True


def short_list(L, sub, data, logs):
    # Floating-point scores only select candidates for exact checks.
    goal = L * (19 + 4 + 4.025 * (L + 3) + log(L)) + 10
    chosen = []
    for p in sub:
        chosen.append(p)
        goal -= (L - len(data[p])) * logs[p] / scale
        if goal < 0:
            break
    return chosen


def low_test(TOP, begin, stop, audit=False):
    if audit:
        print("Checking membership and index of every reduced basis.", flush=True)
    # Round all logarithms in the proof outwards.
    t0 = monotonic()
    table = fetch(TOP)
    keys = [p for p, rows in table.items() if len(rows) <= 12]
    data = {p: [r[1:] for r in table[p][1:]] for p in keys}
    logs = {p: loglo(p) for p in keys}
    W = loglo(5)
    rank = {p: len(table[p]) for p in keys}
    bounds = {m: loglo(D * 4000 * A**m) + 1 for m in range(6, 33)}
    counts = [0] * 16

    def cover(l, r):
        # every p used covers the entire real interval [l,r] in scaled coordinates
        active = []
        for p in keys:
            lo = logs[p]
            j = r // lo + 1
            if j * (lo + 1) - W <= l:
                active.append(p)
        mass = [0] * 13
        for p in active:
            mass[rank[p]] += logs[p]
        for i in range(2, 13):
            mass[i] += mass[i - 1]
        for L in (4, 5, 6, 7, 8, 9, 10, 11, 12):
            if mass[min(12, L + 1)] <= bounds[L + 2]:
                continue
            if (
                any(mass[i] <= bounds[i + 1] for i in range(L + 2, 12))
                or mass[12] <= bounds[32]
            ):
                continue
            avail = [p for p in active if rank[p] <= L]
            score = lambda p: (L + 1 - rank[p]) * logs[p]
            if sum(map(score, avail)) < scale * L * (19 + 4 * (L + 3)):
                continue
            avail.sort(key=score, reverse=True)
            ss = short_list(L, avail, data, logs)
            if lattice(L, ss, data, audit) or (
                len(ss) < len(avail) and lattice(L, avail[: len(ss) + 6], data, audit)
            ):
                counts[L] += 1
                return
        mid = (l + r) // 2
        if mid == l:
            raise ValueError(("uncovered", l / scale, r / scale))
        cover(l, mid)
        cover(mid, r)

    for i in range(begin, stop):
        cover(i * scale, (i + 1) * scale)
        if i % 50000 == 49999:
            print(
                "Through log N =", i + 1, counts, round(monotonic() - t0, 2), flush=True
            )
    print(
        "Verified proportionality through moment 32 for",
        begin,
        "<=log N<=",
        stop,
        counts,
        round(monotonic() - t0, 2),
    )


if __name__ == "__main__":
    low_test(20000, int(sys.argv[1]), int(sys.argv[2]), "--audit" in sys.argv[3:])
