"""Incidence graphs and paired Walsh matrices in two perfect tanglegrams.

dotneet with OpenAI Codex (gpt-6), CC BY-SA 4.0. The single interval is
for 131072 leaves. An additional check improves the 65536 example of
sturdy4days #6628. One external theorem, namely the exact 128-point
Sylvester norm, is used explicitly. See README.md for details.
"""

import base64
import json
import lzma
import struct
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import isqrt
from functools import cache
import numpy as np

# P10 comes from sturdy4days #5487, #6612 and #6628. P11 is new.
P10 = (
    0,
    1,
    2,
    4,
    8,
    16,
    32,
    64,
    128,
    256,
    512,
    905,
    492,
    442,
    248,
    203,
    534,
    552,
    688,
    879,
    141,
    162,
    387,
    212,
    759,
    993,
    65,
    767,
    106,
    346,
    922,
    916,
)
P11 = (
    0,
    1,
    2,
    4,
    8,
    16,
    32,
    64,
    128,
    256,
    512,
    1024,
    585,
    796,
    2038,
    1500,
    1478,
    664,
    254,
    626,
    313,
    709,
    1227,
    1405,
    1693,
    1062,
    431,
    1384,
    371,
    1507,
    1740,
    1418,
)


def character(n, a):
    """Bits of a Walsh column, with one for a minus sign."""
    return sum(1 << i for i in range(n) if (i & a).bit_count() % 2)


def paired(n, perm):
    """Stack two n-row Walsh blocks with both relative signs."""
    assert sorted(perm) == list(range(n))
    out = []
    for i, j in enumerate(perm):
        u, v = character(n, i), character(n, j)
        x = u | (v << n)
        out.extend((x, x ^ (((1 << n) - 1) << n)))
    return out


def score(r, cols, mask):
    return sum(abs(r - 2 * (v ^ mask).bit_count()) for v in cols)


def small(r, N):
    cols = list(range(1 << (r - 1))) * ((N // (2 * r)) >> (r - 1))
    values = [score(r, cols, mask) for mask in range(1 << r)]
    assert min(values) == max(values)
    return cols, 0, values[0]


def affine(points, d):
    """Fix the first d+1 signs and exhaust the other signs directly."""
    r = len(points)
    assert list(points[: d + 1]) == [0] + [1 << i for i in range(d)]
    assert min(points) >= 0 and max(points) < 1 << d
    cols = [
        sum(1 << i for i, p in enumerate(points) if (p & j).bit_count() % 2) for j in range(1 << d)
    ]
    signs = np.asarray(cols, dtype=np.uint32)
    m = 1 << (r - d - 1)
    value = -1
    for start in range(0, m, 8192):
        masks = np.arange(start, min(start + 8192, m), dtype=np.uint32) << (d + 1)
        dist = np.bitwise_count(masks[:, None] ^ signs).astype(np.int16)
        scores = np.abs(r - 2 * dist).sum(axis=1, dtype=np.int32)
        i = int(scores.argmax())
        if scores[i] > value:
            mask, value = int(masks[i]), int(scores[i])
    return cols, mask, value


def walsh(n, x):
    a = [1 - 2 * (x >> j & 1) for j in range(n)]
    step = 1
    while step < n:
        for j in range(n):
            if j & step:
                continue
            u, v = a[j], a[j + step]
            a[j] = u + v
            a[j + step] = u - v
        step *= 2
    return tuple(map(abs, a))


@cache
def small_spectra():
    # Normalization by linear characters fixes five sign bits. Translate
    # back in frequency, and forget the immaterial overall sign.
    free = [j for j in range(16) if j.bit_count() >= 2]
    lib = set()
    for s in range(1 << len(free)):
        v = walsh(16, sum(1 << j for i, j in enumerate(free) if (s >> i) & 1))
        lib.update(tuple(v[i ^ t] for i in range(16)) for t in range(16))
    assert len(lib) == 2261
    # A simultaneous affine permutation of frequencies preserves the
    # list of possible second spectra, so quotient only the first one.
    perms = [tuple(i ^ (1 << j) for i in range(16)) for j in range(4)]
    perms.extend(
        tuple(i ^ (((i >> k) & 1) << j) for i in range(16))
        for j, k in product(range(4), repeat=2)
        if j != k
    )
    left = set(lib)
    pairs = {}
    while left:
        x = left.pop()
        todo = [x]
        while todo:
            y = todo.pop()
            for p in perms:
                z = tuple(y[i] for i in p)
                assert z in lib
                if z in left:
                    left.remove(z)
                    todo.append(z)
        for y in lib:
            a = [u + v for u, v in zip(x, y, strict=True)]
            b = [abs(u - v) for u, v in zip(x, y, strict=True)]
            key = tuple(sorted(a + b, reverse=True))
            # Keep the difference within each natural Walsh pair.
            gaps = tuple(
                sorted((min(v, 8) - min(w, 8) for v, w in zip(a, b, strict=True)), reverse=True)
            )
            pairs.setdefault(key, set()).add(gaps)
    assert len(pairs) == 40
    assert all(len(x) == 32 and sum(t * t for t in x) == 1024 for x in pairs)
    return pairs


@cache
def twisted():
    # Every 4-variable quadratic plus the indicator of {0,1}.
    words = [0]
    for m in range(16):
        if m.bit_count() <= 2:
            f = sum(1 << j for j in range(16) if (j & m) == m)
            words += [x ^ f for x in words]
    assert len(words) == 2048
    return {tuple(sorted(walsh(16, x ^ 3), reverse=True)) for x in words}


def gf8(a, b):
    # The polynomial is X^3+X+1. The proof checks the resulting adjacency
    # identities directly, so it needs no finite field library.
    out = 0
    while b:
        if b & 1:
            out ^= a
        b >>= 1
        a <<= 1
        if a & 8:
            a ^= 11
    return out


def incidence(d):
    g = 32 // d

    def entry(i, j):
        u, v = i // g, j // g
        if d == 16:
            t = ((u & v).bit_count() % 2) ^ (u < 2) ^ (v < 2)
        elif d == 8:
            t = gf8(u, v) & 3
        else:
            assert d == 32
            t = 0
        return i % g ^ j % g == t

    rows = [{j for j in range(32) if entry(i, j)} for i in range(32)]
    assert all(len(r) == d for r in rows)
    for i, r in enumerate(rows):
        for j, s in enumerate(rows):
            assert (j in r) == (i in s)
            assert len(r & s) == (d if i == j else 0 if i // g == j // g else d // g)
    return rows


def minimum_squares(count, total):
    assert count > 0
    q, r = divmod(total, count)
    return count * q * q + (2 * q + 1) * r


def generic(x, y, d):
    # Layer cake in steps of 2. The graph is d-regular and g=32/d.
    g = 32 // d

    def variance(a):
        return g * a - minimum_squares(d, a)

    score = 0
    for k in range(0, 32, 2):
        a = sum(v > k for v in x)
        b = sum(v > k for v in y)
        err = isqrt(d * variance(a) * variance(b))
        common = max(0, d * (a + b - 32), (a * b - err + g - 1) // g)
        score += 4 * (d * (a + b) - common)
    return score


def two_levels(y, d, lib):
    # The first list is sixteen eights and sixteen zeros. In column j
    # the number of neighbors of the eights is d/2+v_j.
    base = d * sum(max(8, b) + b for b in y)
    z = [min(8, b) for b in y]
    if d == 16:
        # v_{2j}=-v_{2j+1}. Twice its first member is (H16 s)_j,
        # where s is ternary and has an even number of nonzero entries.
        best = 0
        for gaps in lib[y]:
            partial = isqrt(16 * 8 * sum(t * t for t in gaps))
            full = max(sum(a * b for a, b in zip(gaps, w, strict=True)) for w in twisted())
            best = max(best, partial, full)
        return base + best
    assert d == 8
    # Sum v_j=0 and sum v_j^2<=64. Optimize the totals within the at
    # most three equal-value groups by an exact integer relaxation.
    buckets = [(a, z.count(a)) for a in sorted(set(z))]
    assert 1 <= len(buckets) <= 3
    if len(buckets) == 1:
        return base
    best = 0
    (a, n), (b, m) = buckets[:2]
    r = isqrt(n * 64)
    t = isqrt(m * 64)
    for i in range(-r, r + 1):
        for j in range(-t, t + 1):
            cost = minimum_squares(n, i) + minimum_squares(m, j)
            gain = -2 * (a * i + b * j)
            if len(buckets) == 2:
                if i + j:
                    continue
            else:
                c, l = buckets[2]
                cost += minimum_squares(l, -i - j)
                gain += 2 * c * (i + j)
            if cost <= 64:
                best = max(best, gain)
    return base + best


def graph_upper(d, target):
    lib = small_spectra()
    flat = (8,) * 16 + (0,) * 16
    best = 0
    exceptions = 0
    for x, y in combinations_with_replacement(sorted(lib), 2):
        val = generic(x, y, d)
        if val > target:
            assert flat in (x, y)
            exceptions += 1
            val = two_levels(y if x == flat else x, d, lib)
        assert val <= target, (d, x, y, val)
        best = max(best, val)
    assert best == target
    return best, exceptions


def incidence64(d):
    rows = incidence(d)
    # The incidence graph may be relabeled separately on either side.
    a = b = list(range(32))
    if d == 16:
        top, bottom = 0x78887888, 0x3B7F0BBF
        # Graph vertex 2u+bit corresponds to Walsh index u+16*bit.
        a = b = [(i >> 1) + 16 * (i & 1) for i in range(32)]
    elif d == 8:
        top, bottom = 0x78887888, 0x58D602C0
        code = [(1, 0), (1, 0), (1, 0), (2, 0), (2, 0), (3, 0), (2, 1), (3, 1)]
        active = {
            4 * j + i
            for j, (h, s) in enumerate(code)
            for i in range(4)
            if ((h & i).bit_count() % 2) ^ s
        }
        assert len(active) == 16
        a = sorted(range(32), key=lambda i: (i not in active, i))
        a = [a.index(i) for i in range(32)]
        u = walsh(32, top)
        assert all(u[a[i]] == 8 * (i in active) for i in range(32))
        order = sorted(range(32), key=lambda j: sum(j in rows[i] for i in active))
        v = walsh(32, bottom)
        rank = sorted(range(32), key=lambda j: -v[j])
        b = [rank[order.index(j)] for j in range(32)]
    else:
        assert d == 32
        top, bottom = 0x9CA06CA0, 0x88887DB1
    assert sorted(a) == sorted(b) == list(range(32))
    target = {8: 3584, 16: 7008, 32: 13824}[d]
    bound, count = graph_upper(d, target)
    mask = top | (bottom << 32)

    def column(j):
        return sum(((i & j).bit_count() % 2) << i for i in range(32))

    cols = [
        column(a[i]) | ((column(b[j]) ^ bits) << 32)
        for i, r in enumerate(rows)
        for j in sorted(r)
        for bits in (0, (1 << 32) - 1)
    ]
    assert len(cols) == 64 * d
    assert sum(abs(64 - 2 * (mask ^ w).bit_count()) for w in cols) == bound
    return cols, mask, bound


def meet(k, p):
    """Find a shared nonconstant word of the two binary function spaces."""
    m = 2 * k - 1
    n = 1 << m
    full = (1 << n) - 1
    basis = [a for a in range(n) if a.bit_count() < k]
    assert len(basis) == n // 2
    piv = {}
    for side, perm in enumerate((range(n), p)):
        for mask in basis:
            col = sum(1 << i for i, j in enumerate(perm) if (j & mask) == mask)
            first = col if side == 0 else 0
            while col:
                j = col.bit_length()
                if j not in piv:
                    piv[j] = col, first
                    break
                a, b = piv[j]
                col ^= a
                first ^= b
            if not col and first not in (0, full):
                return first
    assert len(piv) == n - 1
    return 0


def paired_power(k):
    """Preserve the two exceptions while increasing binary rank."""
    assert k >= 2
    n = 1 << (2 * k - 1)
    half = n // 2
    p = [i if i in (0, half) else i ^ half for i in range(n)]
    for _ in range(half):
        pattern = meet(k, p)
        if not pattern:
            break
        for i in range(1, n):
            j = i & half
            if (pattern >> i ^ pattern >> j) & 1:
                p[i], p[j] = p[j], p[i]
                break
        else:
            raise AssertionError("shared half indicator")
    else:
        raise AssertionError("rank did not increase")
    assert sorted(p) == list(range(n))
    assert sum((i ^ j) < half for i, j in enumerate(p)) == 2
    return p


def bent_twice(k):
    n = 1 << (2 * k - 1)
    z = sum(1 << i for i in range(n) if sum((i >> (2 * a)) & 3 == 3 for a in range(k - 1)) % 2)
    return z | (z << n)


def checkrank(k, p):
    # A second check, with rows indexed by the actual matched frequencies.
    n = len(p)
    a = [j for j in range(n) if j.bit_count() < k]

    def mon(x):
        return sum(1 << i for i, t in enumerate(a) if (t & x) == t)

    rows = [(mon(i) << (n // 2)) | mon(p[i]) for i in range(n)]
    r = 0
    for i in range(n):
        pick = next((j for j in range(r, n) if rows[j] >> i & 1), None)
        if pick is None:
            continue
        rows[r], rows[pick] = rows[pick], rows[r]
        for j in range(r + 1, n):
            if rows[j] >> i & 1:
                rows[j] ^= rows[r]
        r += 1
    assert r == n - 1


def short_code(repeat):
    # Representatives up to complementation with XOR of the set bits zero.
    cols = []
    for x in range(0, 1 << 16, 2):
        h = 0
        for j in range(16):
            if x >> j & 1:
                h ^= j
        if not h:
            cols.append(x)
    assert len(cols) == 2048
    # Columns form a binary subspace. Check one mask from each coset.
    done = set()
    best = -1
    for i in range(1 << 16):
        if i in done:
            continue
        done.update(i ^ v for v in cols)
        b = score(16, cols, i)
        if b > best:
            best, x = b, i
    assert len(done) == 1 << 16 and best == 6440
    return cols * repeat, x, best * repeat


def middle128(repeat):
    # Maciej Nowicki and Eve, doi:10.5281/zenodo.22017544,
    # Theorem 1.1 (upper bound), Section 4 (attaining signs).
    bits = (
        "0001001001000110001010110000110110011000000011111010101010100000"
        "1000000100011110110101001010110011001111100000011110101111010100"
    )
    x = sum((b == "0") << i for i, b in enumerate(bits))
    w = walsh(128, x)
    assert len(bits) == 128 and sum(w) == 1360
    assert [w.count(i) for i in (6, 10, 14, 18)] == [40, 40, 36, 12]
    cols = [character(128, j) for j in range(128)]
    return cols * repeat, x, 1360 * repeat


def square256():
    # No external bound is needed here. The binary rank excludes
    # simultaneous complementary labels in the two half transforms.
    p = paired_power(4)
    checkrank(4, p)
    return paired(128, p), bent_twice(4), 4096 - 32


def tree(lo, hi):
    if lo + 1 == hi:
        return str(lo)
    mid = (lo + hi) // 2
    return "(" + tree(lo, mid) + "," + tree(mid, hi) + ")"


def layout(flips):
    order = [0]
    for k, row in enumerate(flips):
        assert len(row) == 1 << k and set(row) <= {"0", "1"}
        order = [2 * i + (b ^ int(row[i])) for i in order for b in (0, 1)]
    return order


def inversions(seq):
    N = len(seq)
    """Bottom-up mergesort counts crossings of the displayed layout."""
    count = 0
    step = 1
    while step < N:
        out = []
        for lo in range(0, N, 2 * step):
            left = lo
            right = mid = lo + step
            hi = mid + step
            while left < mid and right < hi:
                if seq[left] < seq[right]:
                    out.append(seq[left])
                    left += 1
                else:
                    out.append(seq[right])
                    right += 1
                    count += mid - left
            out.extend(seq[left:mid])
            out.extend(seq[right:hi])
        seq = out
        step *= 2
    assert seq == list(range(N))
    return count


def sign(blocks, k, u, v, HEIGHT):
    j = HEIGHT - 1 - k
    if k > j:
        u, v = v, u
    return (blocks[min(k, j)][0][v] >> u) & 1


def construct(blocks, HEIGHT):
    N = 1 << HEIGHT
    matching = []
    for x in range(N):
        y = 0
        for t in range(HEIGHT):
            bit = sign(blocks, HEIGHT - 1 - t, x >> (t + 1), y, HEIGHT)
            y = (y << 1) | (bit ^ ((x >> t) & 1))
        matching.append(y)
    # Depth sums HEIGHT and HEIGHT-1 on the actual matching.
    for k in range(HEIGHT + 1):
        cells = {(x >> (HEIGHT - k), y >> k) for x, y in enumerate(matching)}
        assert len(cells) == N
        if k == HEIGHT:
            continue
        t = HEIGHT - 1 - k
        for x, y in enumerate(matching):
            s = sign(blocks, k, x >> (t + 1), y >> (k + 1), HEIGHT)
            assert ((x >> t) ^ (y >> k)) & 1 == s
    return matching


def instance(HEIGHT):
    N = 1 << HEIGHT
    blocks = [small(r, N) for r in (1, 2, 4, 8)]
    rep = 1 << (HEIGHT - 16)
    blocks += [
        short_code(rep),
        affine(P11 if HEIGHT == 17 else P10, HEIGHT - 6),
        incidence64(8 * rep),
        middle128(2 * rep),
    ]
    if HEIGHT == 17:
        blocks.append(square256())
    left, right = [None] * HEIGHT, [None] * HEIGHT
    maxima = [None] * HEIGHT
    for k, (cols, mask, optimum) in enumerate(blocks):
        j = HEIGHT - 1 - k
        r = 1 << k
        assert 0 <= mask < (1 << r) and len(cols) == 1 << j
        assert all(0 <= c < (1 << r) for c in cols)
        assert score(r, cols, mask) == optimum
        rows = "".join(str((mask >> i) & 1) for i in range(r))
        columns = "".join(str(int(2 * (mask ^ c).bit_count() > r)) for c in cols)
        left[k], right[j] = rows, columns
        if k != j:
            left[j], right[k] = columns, rows
        maxima[k] = maxima[j] = optimum
    matching = construct(blocks, HEIGHT)
    value, rem = divmod(N * (N - 1) // 2 - sum(maxima), 2)
    assert rem == 0
    positions = {x: i for i, x in enumerate(layout(right))}
    assert inversions([positions[matching[x]] for x in layout(left)]) == value
    newick = tree(0, N) + ";"
    data = dict(
        L=newick,
        R=newick,
        matching=matching,
        left_flips=left,
        right_flips=right,
        layer_maxima=maxima,
    )

    digest = sha256(struct.pack(f"<{N}I", *matching)).hexdigest()
    data.update(n=N, value=value, matching_sha256=digest)
    print("n", N, "score", sum(maxima), "minimum", value, "layers", maxima, "matching", digest)
    return data


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    a = instance(17)
    b = instance(16)
    assert b["value"] > 1073637452
    records = [a, b]
    raw = json.dumps(records, separators=(",", ":")).encode("ascii")
    packed = base64.b64encode(lzma.compress(raw, preset=5)).decode("ascii")
    assert len(packed) < 985000
    assert json.loads(lzma.decompress(base64.b64decode(packed))) == records
    print(
        json.dumps(
            dict(json_xz_base64=packed, sha256=sha256(raw).hexdigest()), separators=(",", ":")
        )
    )
    print(json.dumps(dict(interval=[str(a["value"])] * 2)))


if __name__ == "__main__":
    main()
