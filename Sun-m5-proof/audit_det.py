"""Independent lower sum for the prime weights in Section 3.7.

Only Python integers and fractions are used. Evaluate the sum of all 13
weights at the right endpoint of every mesh interval. The resulting
integral bound is conservative by monotonicity. This calculation does not
use the breakpoints or the exact integration in det_check.py.
"""

from fractions import Fraction as F
from math import comb

B = 13
beta = [0, 51, 83, 107, 126, 143, 157, 169, 181, 191, 200, 209, 218, 226]
counts = [comb(B - i + 2, 2) for i in range(B + 1)]
total = sum(n * b for n, b in zip(counts, beta))
slope = [sum(n * min(i, s) for i, n in enumerate(counts)) for s in range(B + 1)]
mesh = 50000
den = 100 * mesh


def weight(j):
    # At t=j/mesh compute den * sum_s w_s(t). Start at all capacities,
    # count min(r,s) shifts for each exponent r and remove the unused
    # nonnegative capacity at every r<s. Keep just positive answers.
    v = 0
    unused = 0
    for s in range(1, B + 1):
        value = mesh * total - 20 * j * slope[s] - unused
        if value <= 0:
            break  # values decrease with s
        v += value
        unused += counts[s] * max(0, mesh * beta[s] - 20 * j * s)
    return v


def check():
    area = charge = F(0)
    for m in range(100):
        a = F(mesh, m + 1)
        b = F(5 * mesh, 5 * m + 1)
        i, j = int(a), int(b)
        charge += a * weight(i)
        if i == j:
            area += (b - a) * weight(j + 1)
        else:
            area += (i + 1 - a) * weight(i + 1)
            area += sum(weight(k) for k in range(i + 2, j + 1))
            area += (b - j) * weight(j + 1)
    lo = F(999800 * area - 201 * charge, 10**6 * den * mesh)
    normalized = lo / F(total, 100)
    if normalized <= F(6071, 1000):
        raise ArithmeticError("prime bound")
    print("Prime weight / B_0, lower bound rounded down to 9 digits:")
    print(normalized.numerator * 10**9 // normalized.denominator, "/ 10^9")
    print("Verified the lower sum using right endpoints.")


if __name__ == "__main__":
    check()
