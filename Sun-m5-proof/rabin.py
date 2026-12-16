"""Rabin irreducibility test for polynomials over prime fields."""

from flint import nmod_poly


def distinct_divisors(n):
    t = 2
    while t * t <= n:
        if n % t == 0:
            yield t
            while n % t == 0:
                n //= t
        t += 1
    if n > 1:
        yield n


def rabin(f):
    n = f.degree()
    if n == 1:
        return True
    p = f.modulus()
    x = nmod_poly([0, 1], p)
    cache = {0: x, 1: x.pow_mod(p, f)}

    def frob(k):
        if k not in cache:
            z = frob(k // 2)
            t = z.compose_mod(z, f)
            if k % 2:
                t = t.pow_mod(p, f)
            cache[k] = t
        return cache[k]

    return frob(n) == x and all(
        (frob(n // l) - x).gcd(f).degree() == 0 for l in distinct_divisors(n)
    )
