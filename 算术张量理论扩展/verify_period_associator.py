"""Construct and check a rational even Drinfeld associator, in word coordinates.

Python standard library. The default cutoff is 6. Use --degree 8 for the
first nonunique lift, or --words for the exact rational coefficients.
The proof in period-associator.md concerns all degrees.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import factorial, gcd, lcm
import argparse


def valuation(k, p):
    assert k > 0
    a = 0
    while k % p == 0:
        k //= p
        a += 1
    return a


def bound(n):
    a = 1
    for p in range(2, n + 2):
        if any(p % j == 0 for j in range(2, p)):
            continue
        m = n // (p - 1)
        a *= p ** (m + valuation(factorial(m), p))
    return a


def clean(f):
    return {w: c for w, c in f.items() if c}


def combine(*terms):
    ans = defaultdict(int)
    for scalar, f in terms:
        for w, c in f.items():
            ans[w] += scalar * c
    return clean(ans)


def mul(f, g, maxdegree):
    ans = defaultdict(int)
    for w, c in f.items():
        for v, b in g.items():
            if len(w) + len(v) <= maxdegree:
                ans[w + v] += c * b
    return clean(ans)


def times(parts, n):
    ans = {"": 1}
    for p in parts:
        ans = mul(ans, p, n)
    return ans


def exp(f, n):
    assert "" not in f
    terms = [(1, {"": 1})]
    for k in range(1, n + 1):
        power = mul(terms[-1][1], f, n)
        if not power:
            break
        terms.append((Q(1, factorial(k)), power))
    return combine(*terms)


def piece(f, n):
    return {w: c for w, c in f.items() if len(w) == n}


def lyndon(w):
    return all(w < w[i:] for i in range(1, len(w)))


@lru_cache(None)
def bracket(w):
    assert lyndon(w)
    if len(w) == 1:
        return {w: 1}
    k = next(i for i in range(1, len(w)) if lyndon(w[i:]))
    a, b = bracket(w[:k]), bracket(w[k:])
    return combine((1, mul(a, b, len(w))), (-1, mul(b, a, len(w))))


# PBW order for t_4. The last strand d=t14,e=t24,f=t34 acts first.
# The remaining letters are a=t12, b=t23 and z=t12+t13+t23.
# z commutes with a,b; [z,d]=[d,e]+[d,f], and cyclically for e,f.
# Each step either reduces inversions or removes one of a,b,z.
PAIR = {"a": "de", "b": "ef", "z": "def"}


@lru_cache(maxsize=24000)
def prepend(t, w):
    if t in "def":
        return ((t + w, 1),)
    # t D B = D t B + [t,D] B for D in the last three letters.
    h = next((i for i, s in enumerate(w) if s in PAIR), len(w))
    leading = w + t if t == "z" else w[:h] + t + w[h:]
    out = defaultdict(int, {leading: 1})
    for j, s in enumerate(w[:h]):
        if s not in PAIR[t]:
            continue
        for u in PAIR[t]:
            if u != s:
                out[w[:j + 1] + u + w[j + 1:]] += 1
                out[w[:j] + u + w[j:]] -= 1
    return tuple(clean(out).items())


def from_last(t, f):
    acc = defaultdict(int)
    for w, c in f:
        for v, q in prepend(t, w):
            acc[v] += q * c
    return tuple(clean(acc).items())


@lru_cache(maxsize=32000)
def suffix(w):
    if not w:
        return (("", 1),)
    return from_last(w[0], suffix(w[1:]))


def normalize(f):
    out = defaultdict(int)
    scale = lcm(*(c.denominator for c in f.values()))
    for w, c in f.items():
        coeff = int(c * scale)
        terms = from_last(w[0], suffix(w[1:])) if len(w) >= 8 else suffix(w)
        for v, m in terms:
            out[v] += coeff * m
    return {k: Q(v, scale) for k, v in out.items() if v}


def sub(f, pair):
    # Each image is a tuple of signed single letters.
    images = dict(zip("xy", pair))
    out = defaultdict(int)
    for w, c in f.items():
        for letters in product(*(images[i] for i in w)):
            v = "".join(i[0] for i in letters)
            m = 1
            for _, b in letters:
                m *= b
            out[v] += m * c
    return clean(out)


def img(s):
    return tuple((c.lower(), -1 if c.isupper() else 1) for c in s)


def pairs(*args):
    return [(img(a), img(b)) for a, b in args]


# APS equations (11)-(13), with t13=z-a-b and Z=-x-y in the hexagon.
PENT = pairs(("a", "be"), ("zA", "f"), ("b", "f"), ("zB", "ef"), ("a", "b"))
HEXA = pairs(("XY", "x"), ("y", "XY"), ("x", "y"))
DUAL = pairs(("x", "y"), ("y", "x"))


def residual(f, n, linear=False):
    # When linear, f is homogeneous of positive degree n.
    # All other factors in the differential then contribute only 1.
    d = [sub(f, p) for p in DUAL]
    h = [sub(f, p) for p in HEXA]
    p = [sub(f, pair) for pair in PENT]
    if linear:
        dual = combine(*[(1, v) for v in d])
        hexag = combine(*[(1, v) for v in h])
        pent = combine(*[(1 if i < 2 else -1, v) for i, v in enumerate(p)])
    else:
        ex, ez, ey = (exp({c: Q(b, 2) for c, b in img(s)}, n)
                      for s in ("x", "XY", "y"))
        dual = piece(times(d, n), n)
        hexag = piece(times((ex, h[0], ez, h[1], ey, h[2]), n), n)
        pent = piece(combine((1, times(p[:2], n)), (-1, times(p[2:], n))), n)
    return {kind + w: c for kind, g in (("D", dual), ("H", hexag),
                                         ("P", normalize(pent))) for w, c in g.items()}


def row_reduce(cols, target):
    # Solve a tall system by reducing only the short list of independent rows.
    rows = defaultdict(dict)
    for j, col in enumerate(cols):
        for w, c in col.items():
            rows[w][j] = Q(c)
    for w, c in target.items():
        rows[w][-1] = Q(-c)
    pivots = {}
    for row in rows.values():
        while True:
            lead = min((k for k in row if k != -1), default=None)
            if lead is None:
                assert not row, "inconsistent equations"
                break
            if lead not in pivots:
                pivots[lead] = {i: v / row[lead] for i, v in row.items()}
                break
            row = combine((1, row), (-row[lead], pivots[lead]))
    free = sorted(set(range(len(cols))) - set(pivots))

    def solve(coords):
        result = dict(zip(free, coords))
        for j in sorted(pivots, reverse=True):
            r = pivots[j]
            result[j] = r.get(-1, 0) - sum(c * result[k] for k, c in r.items() if k > j)
        return [result[i] for i in range(len(cols))]

    assert len(free) <= 1, "cutoff exceeds the implemented congruence solver"
    return solve, len(free), len(rows)


def choose_lift(base, direction, n):
    """Solve A_n(base+t direction) integral, using one nonzero coordinate."""
    a = bound(n)
    if not direction:
        assert all((a * Q(v)).denominator == 1 for v in base.values())
        return Q(0)
    w = min(direction)
    scale = 1 / (a * Q(direction[w]))
    offset = -Q(base.get(w, 0)) / direction[w]
    res, mod = 0, 1
    for u in set(base) | set(direction):
        # Change the remaining coordinate t=offset+scale*(res+mod*k).
        f = a * Q(direction.get(u, 0))
        constant = a * Q(base.get(u, 0)) + f * (offset + scale * res)
        slope = f * scale * mod
        den = lcm(constant.denominator, slope.denominator)
        j, h = int(den * slope), -int(den * constant)
        common = gcd(j, den)
        assert h % common == 0
        nextmod = den // common
        if nextmod > 1:
            step = (h // common * pow(j // common, -1, nextmod)) % nextmod
            res += mod * step
            mod *= nextmod
    return offset + scale * (res if res <= mod // 2 else res - mod)


def check_group_like(f, limit):
    # Unshuffle coproduct: both subwords inherit their original order.
    delta = defaultdict(int)
    for w, c in f.items():
        for i in range(len(w) + 1):
            for cut in combinations(range(len(w)), i):
                a = "".join(w[j] for j in cut)
                b = "".join(w[j] for j in range(len(w)) if j not in cut)
                delta[a, b] += c
    for v, c in f.items():
        for w, d in f.items():
            if len(v) + len(w) <= limit:
                delta[v, w] -= c * d
    assert not clean(delta)


def check_presentation():
    edges = {(1, 2): {"a": 1}, (2, 3): {"b": 1},
             (1, 3): {"z": 1, "a": -1, "b": -1},
             (1, 4): {"d": 1}, (2, 4): {"e": 1}, (3, 4): {"f": 1}}
    for ij, v in edges.items():
        disjoint = [w for kl, w in edges.items() if not set(ij) & set(kl)]
        for h in set(range(1, 5)) - set(ij):
            disjoint.append(combine(*[(1, edges[tuple(sorted((i, h)))]) for i in ij]))
        for w in disjoint:
            assert not normalize(combine((1, mul(v, w, 2)), (-1, mul(w, v, 2))))


def construct(limit):
    check_presentation()
    logphi = {}
    for n in range(2, limit + 1, 2):
        trial = exp(logphi, n)
        fixed = residual(trial, n)
        basis = [bracket(w) for w in map("".join, product("xy", repeat=n)) if lyndon(w)]
        solve, nullity, rows = row_reduce([residual(v, n, True) for v in basis], fixed)

        def addition(t):
            return combine(*zip(solve([t]), basis))

        new = addition(0)
        start = combine((1, piece(trial, n)), (1, new))
        direction = combine((1, addition(1)), (-1, new))
        t = choose_lift(start, direction, n)
        logphi = combine((1, logphi), (1, addition(t)))
        phi = exp(logphi, n)
        den = lcm(*(Q(c).denominator for c in piece(phi, n).values()))
        assert den == bound(n)
        print(f"degree={n} Lie={len(basis)} equations={rows} free={nullity} "
              f"parameter={t} denominator={den}")
    phi = exp(logphi, limit)
    check_group_like(phi, limit)
    for n in range(1, limit + 1):
        assert not residual(phi, n), n
    print(f"checked through degree {limit}: coproduct, duality, hexagon, pentagon")
    return phi


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--degree", type=int, choices=(2, 4, 6, 8), default=6)
    parser.add_argument("--words", action="store_true")
    args = parser.parse_args()
    series = construct(args.degree)
    if args.words:
        for word, val in sorted(series.items(), key=lambda item: (len(item[0]), item[0])):
            print(word or "unit", val)
