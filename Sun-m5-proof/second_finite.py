"""Independent second proof of the finite range, using the tests of Section 2.

For each p, recover G by differencing two rows of factorial ratios modulo
p^2. Use reciprocal polynomials and test the degrees separately. Above the
factorization cutoff keep *all* multiples of p+1 on the horizontal edge.
For any cases left over by the C++ check, use only primes of full degree.
This script and its C++ companion do not import code from verify.py.
"""

from argparse import ArgumentParser
from math import isqrt
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory
from time import monotonic

sys.path.insert(0, str(Path(__file__).resolve().parent / ".local-deps"))
from flint import nmod_poly


def require(b, *values):
    if not b:
        raise ArithmeticError(values)


def prime(p):
    return p > 1 and all(p % t for t in range(2, isqrt(p) + 1))


def list_primes():
    last = 0
    for p in range(7, 158115):
        if p > 5000 and (p - last) * 800 < p:
            continue
        if prime(p):
            yield p
            last = p


def direct(p):
    # f is a_j and t is a_(p+j)/a_p. Both have unit denominators.
    # t-f is a multiple of p with quotient equal to G_j modulo p.
    mod = p * p
    f, t = 1, 1
    H, G = [1], [0]
    for j in range(1, 2 * p // 5 + 1):
        a = 5 * j
        b = a + 5 * p
        u = pow(j, -1, mod)
        v = u * (1 - p * u) % mod  # inverse of p+j
        f = f * a * (a - 1) * (a - 2) * (a - 3) * (a - 4) * pow(u, 5, mod) % mod
        t = t * b * (b - 1) * (b - 2) * (b - 3) * (b - 4) * pow(v, 5, mod) % mod
        require((t - f) % p == 0 and v * (p + j) % mod == 1, p, j)
        H.append(f % p)
        G.append((t - f) // p % p)
    h = nmod_poly(H, p)
    g = nmod_poly(G, p)
    require(h.degree() == p // 5, p)
    return h, g


def degrees(f):
    # Check the product and every distinct factor. A degree-b factor
    # has to split over F_(p^b) and have no root in a proper subfield.
    p = f.modulus()
    x = nmod_poly([0, 1], p)
    lead, fs = f.factor()
    total = nmod_poly([int(lead)], p)
    out = []
    for g, m in fs:
        b = g.degree()
        require(b > 0 and m > 0, p, b, m)
        out += [b] * m
        total *= g**m
        if b == 1:
            continue
        squares = [x.pow_mod(p, g)]
        for _ in range(1, b.bit_length()):
            squares.append(squares[-1].compose_mod(squares[-1], g))

        def xp(k):
            v = x
            for i in range(k.bit_length()):
                if (k >> i) & 1:
                    v = v.compose_mod(squares[i], g)
            return v

        require(xp(b) == x, p, b)
        for r in range(2, b + 1):
            if b % r == 0 and prime(r):
                require((xp(b // r) - x).gcd(g).degree() == 0, p, b, r)
    require(f == total and f.degree() == sum(out), p)
    return sorted(out)


def prepare(path):
    t0 = monotonic()
    n = made = 0
    for p in list_primes():
        h, g = direct(p)
        if h.gcd(g).degree() or h.gcd(h.derivative()).degree():
            continue
        n += 1
        ds = degrees(h.reverse()) if p <= 3000 else []
        made += bool(ds)
        print(p, len(ds), *ds, file=path)
        if n % 500 == 0:
            print(
                "Prepared",
                n,
                "primes through",
                p,
                round(monotonic() - t0, 1),
                flush=True,
            )
    print(0, file=path)
    print("Primes satisfying (2.3):", n, "with factorizations:", made, flush=True)


def full_degree(n):
    # Use only primes p > 5n here, avoiding the one-digit test.
    possible = set(range(1, 1 + n // 2))
    for p in range(10007, 13000):
        if not prime(p) or p <= 5 * n:
            continue
        facts = [1]
        for j in range(1, 5 * n + 1):
            facts.append(j * facts[-1] % p)
        poly = nmod_poly(
            [facts[5 * j] * pow(facts[j], -5, p) % p for j in range(n + 1)], p
        )
        sums = {0}
        for d in degrees(poly.reverse()):
            sums = sums.union({d + x for x in sums})
        possible.intersection_update(sums)
        if not possible:
            return
    raise ArithmeticError(("uncovered", n, possible))


def check(path, compiler="c++", sanitize=False):
    with TemporaryDirectory(prefix="sun-finite-") as td:
        exe = Path(td) / "check"
        src = Path(__file__).with_suffix(".cpp")
        cmd = [compiler, "-std=c++17", "-O3", "-Wall", "-Wextra"]
        if sanitize:
            cmd += ["-fsanitize=undefined", "-fno-sanitize-recover=all"]
        run(cmd + [src, "-o", exe], check=True)
        with open(path, "r") as inp:
            out = run([exe], stdin=inp, capture_output=True, text=True)
        print(out.stderr, end="", flush=True)
        out.check_returncode()
        left = [int(x) for x in out.stdout.split()]
        require(left == sorted(set(left)) and all(1 < x <= 2000 for x in left))
        for n in left:
            full_degree(n)
        print("Full-degree reductions:", len(left))
        print("Verified all 1 <= N <= 10000000000 by a second computation.")


if __name__ == "__main__":
    a = ArgumentParser(description=__doc__)
    a.add_argument("--cxx", default="c++")
    a.add_argument("--sanitize", action="store_true")
    opts = a.parse_args()
    with TemporaryDirectory(prefix="sun-certs-") as td:
        path = Path(td) / "primes.txt"
        with path.open("w") as out:
            prepare(out)
        check(path, opts.cxx, opts.sanitize)
