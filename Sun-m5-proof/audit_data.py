"""Auxiliary checks of the stored finite-field and fixed-point data.

A complete re-factorization and recomputation of all the longer rank
tests, against the supplied tables, can be requested with --rebuild.
"""

from math import factorial
from argparse import ArgumentParser
from time import monotonic
from intervals import tables
from trace_check import A, D, scale, loglo
from prime_table import C, table_entry
from flint import nmod_mat, nmod_poly


# A second way to check floor(10^12 log x), using only Python integers.
# Reduce x to [1,2] using powers of 2. Here 0 <= a/b <= 1/3.
# In log((b+a)/(b-a)) the omitted tail after 40 terms is < 2^-110.
# The terms below are scaled by 2^100 and rounded down separately.
def series(a, b):
    top, bot = a, b
    numerator = a * a
    denominator = b * b
    value = 0
    for i in range(1, 80, 2):
        value += (top << 101) // (i * bot)
        top *= numerator
        bot *= denominator
    return value


LOG2 = series(1, 3)


def integer_log(x):
    if x == 1:
        return 0
    k = x.bit_length() - 1
    power = 1 << k
    # Work with the leading 120 bits to bound the numerator for large x.
    shift = max(k - 120, 0)
    power >>= shift
    a = x >> shift
    lo = k * LOG2 + series(a - power, a + power)
    hi = lo + (k + 1) * 42  # extra unit bounds the discarded low bits.
    if (lo * scale >> 100) != (hi * scale >> 100):
        raise ArithmeticError("integer log precision")
    return lo * scale >> 100


def rank_checks(data):
    # Direct Newton sums from factorials, independently of prime_table.py.
    a = [factorial(5 * j) // factorial(j) ** 5 for j in range(33)]
    t = [0]
    for j in range(1, 33):
        t.append(-j * a[j] - sum(a[k] * t[j - k] for k in range(1, j)))
    ranks = 0
    for p, (r, rows, e, excepted) in data.items():
        if not (0 <= e <= p // 5 and 1 <= r <= p // 5):
            raise ArithmeticError(("degree", p))
        reduced, rank = nmod_mat(rows, p).rref()
        if rank != len(rows) or reduced.tolist() != rows:
            raise ArithmeticError(("row reduction", p))
        if nmod_mat(rows + [[i % p for i in t[1:]]], p).rank() != rank:
            raise ArithmeticError(("power sums", p))
        if excepted is None:
            continue
        if rank != r or sorted(set(excepted)) != excepted:
            raise ArithmeticError(("table", p))
        # For all offsets fitting in 32 columns, check ranks again by
        # direct multiplication by the partial series, with no subtraction.
        traces = [nmod_poly(v, p) for v in rows]
        for c in range(1, min(32 - r, p // 5)):
            pc = nmod_poly([x % p for x in a[: c + 1]], p)
            w = [pc * v for v in traces]
            mat = nmod_mat([[int(z[c + i]) for i in range(r + 1)] for z in w], p)
            if (mat.rank() < r) != (c in excepted):
                raise ArithmeticError(("offset", p, c))
            ranks += 1
    print("Direct checks of shifted moment ranks:", ranks, flush=True)


def main():
    cmd = ArgumentParser()
    cmd.add_argument("--top", type=int, default=58000)
    cmd.add_argument("--rebuild", action="store_true")
    cmd.add_argument("--stride", type=int, default=1)
    cmd.add_argument("--offset", type=int, default=0)
    args = cmd.parse_args()
    if not (0 <= args.offset < args.stride):
        cmd.error("bad offset or stride")
    all_data = tables(args.top)
    data = {p: all_data[p] for p in sorted(all_data)[args.offset :: args.stride]}
    integers = set(data) | set(range(1, C + 2)) | {5 * c + 1 for c in range(C + 1)}
    integers.update(4000 * D * A**j for j in list(range(6, 33)) + [200, 1200, 2000, 3125])
    integers.add((D * A + 120) ** 2)
    for x in integers:
        if loglo(x) != integer_log(x):
            raise ArithmeticError("logarithm disagreement")
    print("Integer log checks:", len(integers), flush=True)
    rank_checks(data)
    print("Consistent prime records:", len(data), flush=True)
    if args.rebuild:
        t = monotonic()
        for i, p in enumerate(data, 1):
            if table_entry(p) != [p, *data[p]]:
                raise ArithmeticError(("full recomputation", p))
            if i % 100 == 0:
                print("Rebuilt", i, "through", p, round(monotonic() - t, 1), flush=True)
        print("Matched all", len(data), "recomputed records.", flush=True)


if __name__ == "__main__":
    main()
