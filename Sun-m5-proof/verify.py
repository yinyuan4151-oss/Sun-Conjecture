"""Exact checks for Sun's m=5 problem. Python 3.10+, python-flint 0.9.
See the proof, Section 2, for the local tests. No random choices affect the certificate.
"""

import sys
from bisect import bisect_right
from functools import lru_cache
from math import gcd, isqrt
from pathlib import Path
from time import monotonic

sys.path.insert(0, str(Path(__file__).resolve().parent / ".local-deps"))
from flint import nmod_poly
from rabin import rabin


def primes_upto(limit):
    live = bytearray([1]) * (limit + 1)
    for i in range(2, isqrt(limit) + 1):
        if live[i]:
            live[i * i :: i] = bytes((limit - i * i) // i + 1)
    return [i for i in range(7, limit + 1) if live[i]]


def hg(p):
    """H, G over F_p. w equals a_k with its p factors removed, mod p."""
    q, u = p // 5, 2 * p // 5
    inv = [0, 1]
    for j in range(2, p):
        inv.append(p - (p // j) * inv[p % j] % p)
    a, b = [1], [0]
    v, w = 0, 1
    for k in range(1, u + 1):
        i = 5 * k
        c = (i - 1) * (i - 2) * (i - 3) * (i - 4)
        if k == q + 1:
            c //= p
        w = w * 5 * c * inv[k] ** 4 % p
        if k <= q:
            v = (v + 5 * sum(inv[i - 4 : i]) - 4 * inv[k]) % p
            a.append(w)
            b.append(w * v % p)
        else:
            b.append(5 * w % p)
    return nmod_poly(a, p), nmod_poly(b, p)


@lru_cache(maxsize=None)
def good(p):
    h, g = hg(p)
    return h.gcd(h.derivative() * g).degree() == 0


def factor_degrees(f):
    lead, factors = f.factor()
    check = nmod_poly([int(lead)], f.modulus())
    for g, e in factors:
        if e < 1 or g.degree() < 1 or not rabin(g):
            raise ArithmeticError("finite-field irreducibility")
        check *= g**e
    if check != f:
        raise ArithmeticError("finite-field factorization")
    return [z.degree() for z, e in factors for _ in range(e)]


@lru_cache(maxsize=None)
def units(p):
    """All possible degrees of the factors coming from nonzero roots."""
    h, _ = hg(p)
    s = {0}
    for deg in factor_degrees(h):
        s.update([x + (p + 1) * deg for x in s])
    return sorted(s)


def parts(n, p):
    """Positive-slope edge lengths split into primitive lattice lengths."""
    m, r = divmod(n, p)
    q = p // 5
    lev = 5 * n // (p * p)
    # The last index with valuation at most j, from j=0 up to v_p(a_n).
    cut = [((j + 1) * p // 5) * p + q for j in range(lev)]
    prev = (lev * p * p - 1) // 5 - m * p
    for j in range(1, 6):
        # The final p-block may cross the level lev at residue prev+1.
        residue = max(j * p // 5, min(prev, (j + 1) * p // 5))
        cut.append(m * p + min(r, residue))
        if cut[-1] == n:
            break
    hull = []
    for j, x in enumerate(cut):
        while len(hull) >= 2:
            (a, b), (c, d) = hull[-2:]
            if (d - b) * (x - c) < (j - d) * (c - a):
                break
            hull.pop()
        hull.append((x, j))
    lengths = []
    for (a, b), (c, d) in zip(hull, hull[1:]):
        g = gcd(c - a, d - b)
        lengths.extend([(c - a) // g] * g)
    return lengths


def shifts(n, p):
    s = {0}
    for length in parts(n, p):
        s.update([a + length for a in s])
    return s


def local_candidates(n, p):
    # p^2 > n >= (floor(2p/5)+1)p, p good.
    t = units(p)
    for b in shifts(n, p):
        for a in t:
            if a + b > n // 2:
                break
            if a + b:
                yield a + b


def survives(d, t, residues, offsets, p):
    return (
        any((d - b) % (p + 1) == 0 and d - b in t for b in offsets)
        if d % (p + 1) in residues
        else False
    )


@lru_cache(maxsize=None)
def unit_set(p):
    return set(units(p))


def degree_test(n, primes):
    lo = bisect_right(primes, isqrt(n))
    hi = bisect_right(primes, isqrt(5 * n // 2))
    possible = None
    for j in range(hi - 1, lo - 1, -1):
        p = primes[j]
        if n < (2 * p // 5 + 1) * p or not good(p):
            continue
        if possible is None:
            possible = set(local_candidates(n, p))
        else:
            offsets = shifts(n, p)
            residues = {b % (p + 1) for b in offsets}
            t = unit_set(p)
            possible = {d for d in possible if survives(d, t, residues, offsets, p)}
        if not possible:
            return True
    return False


@lru_cache(maxsize=256)
def one_digit(p):
    h, _ = hg(p)
    s = 1
    for k in factor_degrees(h):
        s |= s << k
    return s


def simple_test(n, primes):
    # When 5n/2 < p < 5n, the only positive edge is primitive.
    possible = (1 << (n // 2 + 1)) - 2
    lo = bisect_right(primes, 5 * n // 2)
    for j in range(lo, len(primes)):
        p = primes[j]
        if p > 5 * n:
            break
        s = one_digit(p)
        possible &= s | (s << (n - p // 5))
        if not possible:
            return True
    # Other reductions of full degree, needed only for tiny n.
    for p in primes[bisect_right(primes, 5 * n) :][:100]:
        a = [1]
        for k in range(1, n + 1):
            i = 5 * k
            a.append(
                a[-1] * 5 * (i - 1) * (i - 2) * (i - 3) * (i - 4) * pow(k, -4, p) % p
            )
        s = 1
        for k in factor_degrees(nmod_poly(a, p)):
            s |= s << k
        possible &= s
        if not possible:
            return True
    return False


def disjoint(p, r):
    """Disjointness of A_p and A_r via the Chinese remainder theorem."""
    a, b = p + 1, r + 1
    g = gcd(a, b)
    inv = pow(a // g, -1, b // g)
    for l in [0, (2 * p // 5 - p // 5) * p]:
        for s in [0, (2 * r // 5 - r // 5) * r]:
            # l+ia=s+jb, 0<=i<=floor(p/5), 0<=j<=floor(r/5)
            if (s - l) % g:
                continue
            lo = max(l, s, 1)
            hi = min(l + (p // 5) * a, s + (r // 5) * b)
            x = l + a * (((s - l) // g * inv) % (b // g))
            if lo + (x - lo) % (a * (b // g)) <= hi:
                return False
    return True


@lru_cache(maxsize=400000)
def compatible(p, r):
    return disjoint(p, r)


def triangle(n, primes):
    """Return end of a certified interval [n,end], or n-1 if inconclusive."""
    act = []
    lo = bisect_right(primes, isqrt(5 * n // 3))
    hi = bisect_right(primes, isqrt(5 * n // 2))
    for i in range(hi - 1, lo - 1, -1):
        p = primes[i]
        q = p // 5
        r = n % p
        if r > q:
            continue
        u = 2 * p // 5
        if n < (u + 1) * p:
            continue
        last = min(n + q - r, (3 * p * p - 1) // 5, 2 * (u * p + q) - (p + 1) * q - 1)
        if last < n or not good(p):
            continue
        neighbors = 0
        for j, (a, end, mask) in enumerate(act):
            if compatible(a, p):
                pair = mask & neighbors
                if pair:
                    b = (pair & -pair).bit_length() - 1
                    return min(last, end, act[b][1])
                neighbors |= 1 << j
        act.append((p, last, neighbors))
    return n - 1


def check(limit, detailed=False):
    # Keep full prime lists for the single-index tests and the interval tests
    # in the first blocks. A sparse selection is sufficient for large N.
    ps = primes_upto(max(10000, isqrt(5 * limit // 2)))
    chosen = []
    for p in ps:
        if p < 18000 or p - chosen[-1] >= p // 1600:
            chosen.append(p)
    n = 2
    single = small = triples = bulk = 0
    nextmark = 10
    t = monotonic()
    while n <= limit:
        if detailed and n > nextmark:
            print(
                "covered through",
                nextmark,
                "elapsed",
                round(monotonic() - t, 1),
                flush=True,
            )
            nextmark *= 10
        last = triangle(n, chosen)
        if last >= n:
            triples += 1
            bulk += min(last, limit) - n + 1
            n = last + 1
            continue
        if degree_test(n, ps):
            single += 1
        elif simple_test(n, ps):
            small += 1
        else:
            raise RuntimeError(f"unresolved N={n}")
        n += 1
    if bulk + single + small != limit - 1:
        raise RuntimeError("coverage mismatch")
    print(f"Verified all 1 <= N <= {limit}.")
    print(f"Linear: 1. Single-digit test: {small}. Two-digit test: {single}.")
    print(f"Three-prime test: {bulk} indices in {triples} intervals.")
    print(f"Elapsed: {monotonic()-t:.1f} seconds.")


if __name__ == "__main__":
    check(int(sys.argv[1]) if len(sys.argv) > 1 else 10**10, True)
