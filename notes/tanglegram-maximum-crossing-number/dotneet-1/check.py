"""Optional, standard-library checks of the 17 note.

Use python3 -I check.py 10.  Each record in rows(s) represents every group
tree having the same color totals, three sums of squares and determinant
multiset.  No assumption on the order or number of occupied groups.

This does not replace the analytic proof.  The local interpolation test
is exhaustive for s up to the requested cutoff at theta = 1/9.  It also
tests theta = 0 via the fair case.  The global calculation uses intervals
with rational endpoints.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, isqrt
from itertools import product
import sys

if not __debug__:
    raise RuntimeError("Assertions are required")


def root(x, upper=False):
    x = Q(x)
    scale = 10**15
    u = x * scale**2
    s = isqrt(u.numerator // u.denominator)
    return Q(s + int(upper and s * s != u), scale)


def atan(x, n):
    return sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(n))


# Alternating arctangent series in Machin's formula.
pi0 = 16 * atan(Q(1, 5), 14) - 4 * atan(Q(1, 239), 5)
pi1 = 16 * atan(Q(1, 5), 15) - 4 * atan(Q(1, 239), 4)
assert Q(314159, 100000) < pi0 < pi1 < Q(314160, 100000)
c0, c1 = root(2 / pi1), root(2 / pi0, True)
K0, K1 = c0 / (2 - root(2)), c1 / (2 - root(2, True))
assert Q("1.36") < K0 < K1 < Q("1.363")


@cache
def mu(s):
    if not s:
        return Q(0)
    s += s & 1
    return Q(s * comb(s, s // 2), 1 << s)


@cache
def T_const(s):
    # T(s)=s*C+T_const(s).
    j = s.bit_length() - 1
    u = 2**j
    at = -u * sum(mu(2**i) / 2 ** (i + 1) for i in range(j))
    return at + Q(s - u, u) * (at - mu(u))


cut = 1024
base = -T_const(cut) / cut
C0 = base + (1 - Q(1, 4 * cut)) * K0 / root(cut, True)
C1 = base + K1 / root(cut)
assert Q("1.4123") < C0 < C1 < Q("1.4124")


def numbers():
    assert -T_const(32) / 32 + Q(1363, 1000) / root(32) < root(2)
    assert (
        min(Q(80, 81) * (root(61) + root(39)) / 20, Q(8, 9) * root(61) / 10)
        > Q(692, 1000)
        > c1 * root(Q(3, 4), True)
    )
    assert max(
        Q(3, 2) * (C1 - K0 / root(2, True)),
        C1 / mu(5),
        (C1 - K0 * (root(17) - 4)) / mu(3),
        C1 - K0 * (root(2) - 1),
        C1 / 2,
        C1 - K0 * min((root(6) - root(2, True)) / 2, root(6) - root(3, True)),
    ) < Q(8, 9)
    assert root(5, True) + 2 < Q(81, 12)
    assert Q(3, 2) * (root(5, True) + 1) < Q(81, 16)
    assert 2 * root(Q(1, 5), True) / c0 < Q(6, 5) and root(5, True) / c0 < 3
    ln0 = 2 * sum(Q(1, (2 * k + 1) * 3 ** (2 * k + 1)) for k in range(12))
    ln1 = ln0 + 2 * Q(9, 8) * Q(1, 25 * 3**25)
    assert Q("0.693") < ln0 < ln1 < Q("0.694")
    # Separate the three integration intervals [2,16],[32,64],[64,infinity).
    first = Q(1, 2) - Q(1, 16) + 9 * (Q(1, 16) - Q(1, 32)) + Q(3, 128) * 9 * 4
    assert first == Q(25, 16) and first * 2 * Q(8, 25) == 1
    second = (
        3 * ln1
        - Q(7, 16)
        + Q(2, 9) * (2 * ln1 - Q(1, 32))
        + Q(2, 9) * Q(3, 128) * (64 * 4 - Q(4, 5))
    )
    J = 1 + (1 + Q(1, 2) + 2) / ln0 + 3 + Q(1, 2)
    assert second < Q("3.28") and J < Q("9.56")
    upper = 4 * (1 + Q(8, 25) * second) + 25 * J / (8 * root(12))
    assert upper < Q("16.804") < 17
    # Finite-size estimate at and above n=300000.
    assert Q("23.4") ** 4 < 300000
    assert sum(Q("2.46") ** i / factorial(i) for i in range(18)) > Q("11.7")
    finite = Q("1.415") * Q("4.46") + Q("0.817") * (Q(1, 2) + Q("2.46") / Q("0.693"))
    assert finite < Q("0.412") * Q("23.4")
    assert -T_const(512) / 512 + Q("1.36") * Q(2047, 2048) / root(512, True) > Q("1.412")
    print("upper ceil at scale 1e9", -(-(10**9) * upper // 1))
    print("C interval scaled by 1e9", C0 * 10**9 // 1, -(-C1 * 10**9 // 1))


@cache
def rows(s):
    # A single group with any count split, or a pair of smaller trees.
    out = {(a, a * a, (s - a) ** 2, s * s, ()) for a in range(s + 1)}
    for x in range(1, s // 2 + 1):
        y = s - x
        for a, aa, bb, mm, d in rows(x):
            for b, cc, dd, nn, e in rows(y):
                z = abs(y * a - x * b)
                q = tuple(sorted(d + e + ((z,) if z else ())))
                out.add((a + b, aa + cc, bb + dd, mm + nn, q))
    return out


@cache
def potential(a, aa, high):
    if aa == a * a:
        return a * (C1 if high else C0)
    if aa == a:
        return a * (C1 if high else C0) + T_const(a)
    return (K1 if high else K0) * root(aa, high)


def atom_counts(ds, signs):
    # Integer coefficients with denominator 2^len(ds) * 9^h, h biased signs.
    cur = {0: 1}
    for d, sgn in zip(ds, signs, strict=True):
        nxt = Counter()
        a, b = (1, 1) if sgn == 0 else (9 + sgn, 9 - sgn)
        for j, k in cur.items():
            nxt[j + d] += a * k
            nxt[j - d] += b * k
        cur = nxt
    return cur


@cache
def fair(ds):
    return Q(sum(abs(j) * k for j, k in atom_counts(ds, [0] * len(ds)).items()), 2 ** len(ds))


def signed_multisets(ds):
    def tri(t):
        for i in range(t + 1):
            for j in range(t + 1 - i):
                yield (-1,) * i + (0,) * (t - i - j) + (1,) * j

    for pattern in product(*(tri(m) for m in Counter(ds).values())):
        yield sum(pattern, ())


def test(s):
    tops = {}
    nsplit = 0
    for a, aa, bb, mm, ds in rows(s):
        b = s - a
        if not 0 < a <= b:
            continue
        if not ds:
            # Proportional children; the analytic inequality follows from
            # F(parent) having ratio K or C, and from homogeneity of the norm.
            assert s * s * aa == a * a * mm and s * s * bb == b * b * mm
            continue
        nsplit += 1
        distinct = mm == s
        if distinct:
            P = T_const(a) + T_const(b) - T_const(s)
        else:
            P = potential(a, aa, True) + potential(b, bb, True) - potential(s, mm, False)
        key = ds, distinct
        if key not in tops or P > tops[key]:
            tops[key] = P
        # The first part of (2), squared twice, with outward roundings.
        defect = root(aa, True) + root(bb, True) - root(mm)
        V = sum(i * i for i in ds)
        assert 3 * s * defect**4 <= 4 * a * a * V, (a, aa, bb, mm, ds)
    patterns = equal = 0
    for (ds, distinct), P in tops.items():
        assert P <= fair(ds)
        for signs in signed_multisets(ds):
            subset = tuple(d for i, d in zip(signs, ds) if i == 0)
            U = fair(subset)
            counts = atom_counts(ds, signs)
            total = sum(counts.values())
            assert total == 2 ** len(ds) * 9 ** (len(ds) - len(subset))
            shift = 0
            if not distinct:
                # The smallest weighted median minimizes shifted L1 exactly.
                acc = 0
                for j in sorted(counts):
                    acc += counts[j]
                    if 2 * acc >= total:
                        shift = j
                        break
            numerator = sum(abs(j - shift) * u for j, u in counts.items())
            delta = 81 * Q(numerator, total) - 79 * P - 2 * U
            assert delta >= 0, (s, ds, distinct, signs, delta)
            patterns += 1
            equal += delta == 0
    print(s, len(rows(s)), nsplit, len(tops), patterns, equal, flush=True)


if __name__ == "__main__":
    numbers()
    print("s records active distinct_tests bias_patterns equalities")
    for n in range(2, int(sys.argv[1]) + 1):
        test(n)
