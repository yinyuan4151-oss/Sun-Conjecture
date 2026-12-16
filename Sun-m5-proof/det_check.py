"""Exact numerical bounds in Sections 1 and 3.

All rational expressions use Fraction. Arb handles the logarithms.
The only inputs are the explicit parameters and the prime estimates
proved or cited in the text.
"""

from fractions import Fraction as F
from math import comb
import verify  # adds the optional local dependency location
from flint import arb, ctx

ctx.prec = 160

B = 13
beta = [
    F(x, 100)
    for x in (0, 51, 83, 107, 126, 143, 157, 169, 181, 191, 200, 209, 218, 226)
]
n_r = [comb(B - r + 2, 2) for r in range(B + 1)]
R_s = [sum(n_r[s:]) for s in range(B + 1)]
B_s = [sum(x * y for x, y in zip(n_r[s:], beta[s:])) for s in range(B + 1)]
R, B0 = R_s[0], B_s[0]
eps, eta = F(2, 10000), F(1, 10**6)
n, d0, A = 10**10, 12000, 3125


def require(test):
    if not test:
        raise ArithmeticError("determinant inequality")


def ball(x):
    q = F(x)
    return arb(q.numerator) / q.denominator


def weight(s, t):
    """The affine expression before taking the outer positive part."""
    loss = sum(n_r[r] * max(0, r * t / 5 - beta[r]) for r in range(1, s))
    return B_s[s] - s * R_s[s] * t / 5 - loss


def integral(s, a, c):
    pts = [5 * beta[r] / r for r in range(1, s)]
    pts = sorted({a, c, *(t for t in pts if a < t < c)})
    ans = F(0)
    for lo, hi in zip(pts, pts[1:]):
        l, r = weight(s, lo), weight(s, hi)
        require(l >= r)
        if l <= 0:
            break
        if r >= 0:
            ans += (l + r) * (hi - lo) / 2
        else:
            ans += l * l * (hi - lo) / (2 * (l - r))
    return ans


def preliminaries():
    require(arb(n).log() > 23)
    require(97000 - arb(97000).log() > arb(32 * d0).log() + d0 * arb(A).log())
    require(324 / (32 * arb(n).log()) < arb("0.5"))
    require(2 * A * 100 < 120 * n**12)
    require(F(n, 100) >= 10**8)
    require(F(195, 100) ** 2 < eps**2 * 10**8)
    require(F(195, 100) ** 2 < F(4, 10000) ** 2 * 24900000)
    require((1 + eta) * (400000 + 201) < (1 - F(4, 10000)) * (400000 + 399))
    for m in range(1, 401):
        pmin = F(n * 1000, 1000 * m + 399)
        require(pmin > 24900000 and pmin**2 > 5 * n + 4)
        prev = F(n, 2) if m == 1 else F(399 * n, 1000 * (m - 1) + 399) + 4 * (m - 1)
        require(prev + 5 < pmin)
    require(F(399, 400399) + F(1600, n) < F(1, 1000))
    require(F(n, 1000) < (F(n, 100) - 1) / 5)
    require(2 * arb(A).log() + arb(2).log() < 17)
    require(arb(400000).log() - 1 + (1 + arb(400000).log()) / 400000 < 12)
    require(4 * arb(2).log() + arb(2000).log() / arb(2000).sqrt() < 3)
    require(
        3 * (1 + arb(1001).log() / arb(2000).log())
        + arb(200).log()
        + 200 * arb(400000).log() / 400000
        < 12
    )
    require(200 >= 15 * B)


def check():
    preliminaries()
    require(beta == sorted(beta) and len(beta) == B + 1)
    require(B0 == F("527.26") and R == 560 and beta[-1] == F("2.26"))
    require(B0 + F(R, n) < 528)
    main = F(0)
    penalty = F(0)
    for m in range(100):
        a, c = F(1, m + 1), F(5, 5 * m + 1)
        for s in range(1, B + 1):
            main += (1 - eps) * integral(s, a, c) - (eps + eta) * a * max(
                0, weight(s, a)
            )
        penalty += m * ((1 + eta) * c - (1 - eps) * a)
    bounds = (main / B0, 4 * B * penalty / B0, 17 * sum(B_s[1:]) / B0)
    require(bounds[0] > F("6.071") and bounds[1] < F("0.319") and bounds[2] < 86)
    print("Main sum, projection coefficient, exclusion coefficient:")
    print(*[ball(t) for t in bounds])
    ratio = 1 + (F(R * n, 1000) + R * (R - 1) // 2) / (B0 * n)
    require(ratio < F("1.0012"))
    cols = sum(w * x**2 for w, x in zip(n_r, beta)) / B0
    require(arb(A).log() * ball(cols + F(1, n)) / 2 < arb("5.419"))
    require(arb(528 * n * (4 * (3 * n) ** 4) ** B).log() / n < arb("0.00001"))
    require(arb(2 * 2400).log() + 1 < 10)
    for dmin, rho, T, mean, upper, lower in [
        (d0, F(30000, n), F("0.044"), F("0.0221"), "6.015", "6.056"),
        (30000, F("0.001"), F("0.018"), F("0.0091"), "5.679", "5.979"),
    ]:
        require(F(R, n) + (B0 * n + R + R * (R - 1) // 2) / (n * dmin) < T)
        require(100 * T < 5 and 2 * beta[-1] + 5 * T + F(4 * B, n) < 5)
        require(beta[-1] + T + rho < F("2.4"))
        require(ratio * T / 2 < mean)
        u = ball(mean)
        arch = arb("5.419") + u * (13 + (5 * A / u).log()) + arb("0.01001")
        arith = B0 * n / (B0 * n + R) * (F("6.071") - F("0.319") * T - 86 * rho)
        require(arch < arb(upper) and arith > F(lower) and F(lower) > F(upper))
        print("Case starting at degree", dmin)
        print("Upper", arch)
        print("Lower", ball(arith))
    print("Verified determinant inequalities.")


if __name__ == "__main__":
    check()
