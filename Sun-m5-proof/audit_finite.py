"""Extra checks against direct computations for the finite degree tests.

These diagnostics do not replace the full run of verify.py.
"""

from math import gcd, prod
from verify import primes_upto, hg, parts, disjoint


def strip(x, p):
    v = 0
    while x % p == 0:
        v += 1
        x //= p
    return x, v


def coefficients(p):
    # Compute valuations and residues with no digit or block identities.
    u = 1
    v = 0
    for k in range(p * p):
        if k > 0:
            a, r = strip(prod(range(5 * k - 4, 5 * k + 1)), p)
            b, s = strip(k**5, p)
            v += r - s
            u = u * a * pow(b, -1, p * p) % (p * p)
        yield v, u * p**v % (p * p)


def test_prime(p):
    # Check P_N mod p^2 and the entire lower hull as N varies.
    q, u = p // 5, 2 * p // 5
    h, g = hg(p)
    points = []
    a = []
    tested = 0
    for n, (v, res) in enumerate(coefficients(p)):
        a.append(res)
        if n <= q and int(h[n]) != res % p:
            raise ArithmeticError(("H", p, n))
        while len(points) >= 2:
            (x, y), (z, t) = points[-2:]
            if (z - x) * (v - t) > (n - z) * (t - y):
                break
            points.pop()
        points.append((n, v))
        i, j = divmod(n, p)
        expected = (
            (a[i] * (a[j] + p * i * int(g[j]))) % (p * p) if max(i, j) <= u else 0
        )
        if res != expected:
            raise ArithmeticError(("mod p^2", p, n))
        if n < (u + 1) * p:
            continue
        direct = []
        for (x, y), (z, t) in zip(points, points[1:]):
            if t == y:
                if z != q * (p + 1):
                    raise ArithmeticError(("horizontal edge", p, n))
                continue
            m = gcd(z - x, t - y)
            direct.extend([(z - x) // m] * m)
        if parts(n, p) != direct:
            raise ArithmeticError(("positive edges", p, n, direct, parts(n, p)))
        tested += 1
    return tested


def test_disjoint(primes):
    sets = {}
    count = 0
    for p in primes:
        q = p // 5
        z = {t * (p + 1) + b for b in [0, (2 * p // 5 - q) * p] for t in range(q + 1)}
        z.discard(0)
        for r, x in sets.items():
            if disjoint(p, r) != z.isdisjoint(x):
                raise ArithmeticError(("progressions", r, p))
            count += 1
        sets[p] = z
    return count


if __name__ == "__main__":
    ps = primes_upto(257)
    print("Full lower hulls checked:", sum(test_prime(p) for p in ps))
    print("Direct progression comparisons:", test_disjoint(primes_upto(2000)))
