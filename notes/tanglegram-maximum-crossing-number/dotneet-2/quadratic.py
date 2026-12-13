"""Rational checks for the quadratic cut bound. Python 3.12, standard library.
Run python3 -I quadratic.py [max split size for optional small controls].
All interval endpoints are fractions. No constants from floating point.
"""

from fractions import Fraction as Q
from math import isqrt, comb
from functools import lru_cache
from itertools import product
import sys


class I:
    def __init__(self, a, b=None):
        self.a = Q(a)
        self.b = self.a if b is None else Q(b)
        assert self.a <= self.b

    def __neg__(self):
        return I(-self.b, -self.a)

    def __add__(self, b):
        if not isinstance(b, I):
            b = I(b)
        return I(self.a + b.a, self.b + b.b)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if not isinstance(b, I):
            b = I(b)
        ends = [x * y for x in (self.a, self.b) for y in (b.a, b.b)]
        return I(min(ends), max(ends))

    __rmul__ = __mul__

    def reciprocal(self):
        assert self.a > 0
        return I(1 / self.b, 1 / self.a)

    def __truediv__(self, b):
        if not isinstance(b, I):
            b = I(b)
        return self * b.reciprocal()

    def __rtruediv__(self, b):
        return self.reciprocal() * b

    def test(self, name, a, b):
        assert Q(a) < self.a and self.b < Q(b), name
        print(name, "in", self.a * 10**9 // 1, -(-self.b * 10**9 // 1), "in units of 1e-9")


def root(q):
    q = Q(q)
    n = 10**22
    p = isqrt(q.numerator * n * n // q.denominator)
    assert p * p <= q * n * n < (p + 1) ** 2
    return I(Q(p, n), Q(p + 1, n))


@lru_cache(None)
def smalllog(x):
    assert 1 <= x <= 2
    t = (x - 1) / (x + 1)
    assert 0 <= t <= Q(1, 3)
    v = 2 * sum(t ** (2 * i + 1) / (2 * i + 1) for i in range(28))
    scale = 10**23
    upper = v + 2 * t**57 / (57 * (1 - t * t))
    return I(Q(v * scale // 1, scale), Q(-(-upper * scale // 1), scale))


def log(x):
    if not isinstance(x, I):
        x = I(x)

    def at(q):
        assert q > 0
        n = 0
        while q >= 2:
            q /= 2
            n += 1
        while q < 1:
            q *= 2
            n -= 1
        return smalllog(q) + n * smalllog(Q(2))

    return I(at(x.a).a, at(x.b).b)


def scalar():
    c = root(2)
    v = Q(17, 20)
    rho = v * v
    A = 1 - rho + rho * log(rho)
    A.test("A", "0.042", "0.043")
    assert (2 * rho * log(2)).a > 1
    assert 2 - 1 / rho > Q(1, 2)
    r = Q(5, 2)
    z = r * r - 1

    def s(y):
        return root(rho + z / (y * y))

    def P(y):
        return v * log(y * (v + s(y))) - s(y)

    a, b = 13, 44
    F = 1 + Q(8, a) + Q(9, b)
    M = 1 - Q(7, 9 * a) - Q(2, 27 * b)
    J = P(a) - P(1) + Q(2, 9) * (P(b) - P(a) + 2 * v + z / (5 * v * b * b)) - r * M
    B = (s(1) - s(a) + Q(2, 9) * (s(a) - s(b))) / (2 * z) + 2 / (45 * v * b * b)
    J.test("J", "1.466", "1.467")
    B.test("B", "0.1504", "0.1505")
    q2 = B - 1 / c
    q1 = 2 * F - M + 2 * r * q2
    q0 = 2 * F * r + J + 11 * A / (18 * v) - z / c - Q("3.8") * F
    q2.test("quadratic", "-0.557", "-0.556")
    q1.test("linear", "-0.083", "0.083")
    q0.test("constant", "-0.032", "-0.029")
    bound = Q("3.8") + (q0 + q1 * q1 / (-4 * q2)) / F
    bound.test("uniform bound", "3.784", "3.785")
    Y = Q(61, 8)
    assert Y**4 < 3400
    w = root(1 + z / (Y * Y))
    J0 = P(Y) - P(1) + w - r
    B0 = (s(1) - s(Y)) / (2 * z) + 1 / (2 * Y * Y * w)
    J0.test("J0", "1.276", "1.277")
    B0.test("B0", "0.1551", "0.1552")
    q2 = B0 - 1 / (2 * c)
    q1 = 1 + 2 * r * q2
    q0 = 2 * r + J0 + A / (4 * v) - z / (2 * c)
    assert q2.b < 0
    result = (q0 + q1 * q1 / (-4 * q2)) / c
    result.test("finite bound at 61/8", "3.134", "3.136")
    assert Q("3.136") < Q("0.412") * Y
    assert (1 / (c * Y)).b < Q("0.412")
    # Use the elementary bounds from A for the tail after j=8.
    prefix = Q(1, 2) + sum(Q(comb(1 << j, 1 << (j - 1)), 2 << (1 << j)) for j in range(1, 9))
    assert (prefix + Q("1.36") * Q(2047, 2048) / root(512)).a > Q("1.412")
    assert (prefix + Q("1.363") / root(512)).b < Q("1.413")


def cut_control(n):
    # Integer cuts only. Scaled[s] is the exact maximum of the unnormalized
    # quantity in Section 3 times a common denominator, over all binary
    # trees of size s. It suffices to enumerate unordered root splits.
    from math import lcm

    rho = Q(17, 20) ** 2
    A = 1 - rho + rho * log(rho)
    scale = lcm(*range(1, n + 1))
    count = 0
    for T in range(1, n + 1):
        scaled = [s * s * (scale // T) for s in range(T + 1)]
        for s in range(T + 1, n + 1):
            scaled.append(
                max(
                    scaled[a] + scaled[s - a] + 2 * a * (s - a) * (scale // s)
                    for a in range(1, s // 2 + 1)
                )
            )
            z = Q(s, T)
            f = 2 - 1 / z if rho * z <= 1 else (1 + A + rho * log(z)).a
            assert Q(scaled[s], s * scale) <= f, (s, T)
            count += 1
    print("Checked Section 3 on", count, "size/cut pairs, all binary shapes")


def control(n):
    # Traverse raw integer color counts at a merge for every global
    # fraction in the range of (2), including fractions not compatible
    # with the enclosing tree. Test the exact quadratic by its endpoints
    # and conditional stationary point, not by a grid of fractions.
    checked = 0
    for total in range(2, n + 1):
        for x in range(1, total // 2 + 1):
            y = total - x
            for a, b in product(range(x + 1), range(y + 1)):
                # P(h,j)=(h^2-hj+j^2)*(j-alpha*h)^2/h.
                d = (a * y - x * b) ** 2
                terms = [(x, a, -1), (y, b, -1), (total, a + b, 1)]
                t = [
                    (h, j, k * (h * h - h * j + j * j) * (x * y * total // h)) for h, j, k in terms
                ]
                L = 2 * x * y * total * d
                u = sum(k * h * h for h, j, k in t) - L
                v = L - 2 * sum(k * h * j for h, j, k in t)
                w = sum(k * j * j for h, j, k in t)
                for r in (2, 9):
                    assert u * r * r + 11 * v * r + 121 * w >= 0
                if u > 0 and 4 * u <= -11 * v <= 18 * u:
                    assert 4 * u * w >= v * v
                checked += 1
    print("Checked (2) on", checked, "integer merges, all alpha in [2/11,9/11]")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    scalar()
    if len(sys.argv) > 1:
        n = int(sys.argv[1])
        control(n)
        cut_control(n)
