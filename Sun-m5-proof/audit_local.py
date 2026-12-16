"""Independent sample checks for Section 5 using modular polynomial arithmetic.

Compute the actual coefficient sequence and lift Eisenstein divisors of its
reciprocal. Check the exceptional pair, the factor composed of low groups,
and the complementary high groups at the predicted precisions.
The mathematical proof in the paper does not rely on these examples.
"""

import sys
from math import prod
from time import monotonic
from verify import primes_upto  # adds the optional local dependency location
from flint import fmpz_mod_poly_ctx

PREC = 56
MOD = 5**PREC
R = fmpz_mod_poly_ctx(MOD)
z = R.gen()


def val(x):
    if not x:
        return PREC
    t = 0
    while x % 5 == 0:
        x //= 5
        t += 1
    return t


def reciprocal(n):
    """Compute the actual coefficients (5j)!/(j!)^5 modulo 5^PREC."""
    a = [1]
    unit, order = 1, 0
    for i in range(1, n + 1):
        num = 5 * prod(5 * i - j for j in range(1, 5))
        den = i**4
        vn, vd = val(num), val(den)
        order += vn - vd
        unit = unit * (num // (5**vn)) * pow(den // (5**vd), -1, MOD) % MOD
        a.append(unit * 5**order % MOD)
    return R(a[::-1])


def scaled_inverse(g, q):
    """Find w,t with wg = 5^t modulo q, where q is Eisenstein.

    Write g/5^a = z^k U + 5 V, U a unit, with 0 <= k < h = deg q.
    If k>0 then z^(h-k) g/5^(a+1) is a unit as well, using q(z)=0.
    Invert that unit by Newton iteration in the quotient ring.
    """
    h = q.degree()
    s, k = min((val(int(b)), j) for j, b in enumerate(g))
    u = R([int(a) // 5**s for a in g])
    if k == 0:
        b, f = u, R(1)
    else:
        tail = R([int(a) // 5 for a in q.truncate(h)])
        b = -tail * u.right_shift(k) + R(
            [int(a) // 5 for a in u.truncate(k)]
        ).left_shift(h - k)
        s += 1
        f = z ** (h - k)
    a = R(pow(int(b[0]), -1, MOD))
    for _ in range((PREC * h).bit_length()):
        a = a.mul_mod(2 - b.mul_mod(a, q), q)
    w = f.mul_mod(a, q)
    if w.mul_mod(g, q) != R(5**s):
        raise ArithmeticError("scaled inverse")
    return w, s


def lift(f, q, min_accuracy=10):
    """Newton correction of the remainder of f divided by q."""
    for _ in range(32):
        g, e = divmod(f, q)
        ev = min((val(int(c)) for c in e), default=PREC)
        w, t = scaled_inverse(g % q, q)
        if ev >= max(2 * t + 5, min_accuracy + t):
            return q, ev - t
        if ev < t:
            raise ArithmeticError("loss of precision")
        delta = R([int(a) // 5**t for a in e]).mul_mod(w, q)
        q += delta
    raise ArithmeticError("no convergence")


def digits(j):
    s = 0
    while j:
        j, r = divmod(j, 5)
        s += r
    return s


def check_pair(h, high, r):
    k = h // 5
    n = (5 * high + 3) * h + r
    f = reciprocal(n)
    pair = R(1)
    accuracy = PREC
    for w in (2, 3):
        q, a = lift(f, z**h - 5 * pow(w, -1, 5), min_accuracy=25)
        accuracy = min(a, accuracy)
        pair *= q
    if any(val(int(x)) < accuracy for x in f % pair):
        raise ArithmeticError(("pair remainder", h, high, r))
    g = pair.reverse()
    wanted = 5 if r < k else 25
    if int(g[k]) % (5 * wanted) != 2 * wanted:
        raise ArithmeticError(("pair coefficient", h, high, r, int(g[k])))
    for j in range(1, r + 1):
        b = digits(j) + 1
        if accuracy < b or val(int(g[j])) < b:
            raise ArithmeticError(("pair lower coefficients", h, high, r, j))


def check_tail(K, high, groups):
    H = 5 * K
    L = high * H
    r = sum(h * len(ws) for h, ws in groups)
    n = L + r
    f = reciprocal(n)
    q = R(1)
    accuracy = PREC
    for h, ws in groups:
        for w in ws:
            g, a = lift(f, z**h - 5 * pow(w, -1, 5), min_accuracy=32)
            accuracy = min(a, accuracy)
            q *= g
    tail, rem = divmod(f, q)
    if any(val(int(c)) < accuracy for c in rem):
        raise ArithmeticError(("tail remainder", K, high, groups))
    value = int(f[r])
    b, a = val(L), val(K)
    bound = 4 * (b - a)
    # q and tail are reciprocals of C and D. f[r] is a_L.
    for j in range(1, r + 1):
        diff = int(q[r - j]) * value - int(f[r - j])
        want = digits(j) + bound + val(value)
        if accuracy < want or val(diff % MOD) < want:
            raise ArithmeticError(("low coefficients", K, high, groups, j))
        u = 0
        while 5 ** (u + 1) <= j:
            u += 1
        want = digits(j) + min(b - u, bound)
        if accuracy < want or val(int(tail[L - j])) < want:
            raise ArithmeticError(("tail coefficients", K, high, groups, j))
    if r >= K and val(int(tail[L - K])) != 1 + b - a:
        raise ArithmeticError(("tail leading term", K, high, groups))
    print("Tail passed. K =", K, "L =", L, "R =", r, "accuracy", accuracy, flush=True)


def pairs(large):
    for h in (5, 25, 125, 625, 3125):
        if h > 125 and not large:
            break
        k = h // 5
        for high in (0, 1, 2, 5, 7) if h <= 125 else (0, 1):
            sample = [0, k - 1, k, k + 1, 2 * k, 3 * k, h - 1]
            for r in range(h) if h <= 25 else sample:
                yield h, high, r


def tails(large):
    for K in (5, 25, 125, 625, 3125):
        if K > 125 and not large:
            break
        one, three = [1], [1, 2, 3]
        yield K, 1, [(K, one)]
        yield K, 1, [(K, three), (K // 5, one)]
        yield K, 2, [(K, one), (1, one)]
        if K <= 625:
            yield K, 5, [(K, three), (K // 5, three)]


def main():
    start = monotonic()
    large = "--large" in sys.argv
    count = 0
    for c in pairs(large):
        check_pair(*c)
        count += 1
        if count % 25 == 0:
            print(
                "Pair lifts",
                count,
                "last",
                c,
                "seconds",
                round(monotonic() - start, 1),
                flush=True,
            )
    print("Passed", count, "pair lifts.", flush=True)
    count = 0
    for c in tails(large):
        check_tail(*c)
        count += 1
    print("Passed", count, "tail checks.", flush=True)


if __name__ == "__main__":
    main()
