"""Exact checks of cycle coverage, multiplicities and Euler factors. Standard library only."""
import argparse
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial, prod


def factor(n):
    out = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            j = 0
            while n % p == 0:
                j += 1
                n //= p
            out.append((p, j))
        p += 1
    if n > 1:
        out.append((n, 1))
    return tuple(out)


def stirling(h):
    c, S = [[1]], [[1]]
    for n in range(1, h + 1):
        for a, first in [(c, True), (S, False)]:
            b = a[-1] + [0]
            a.append([0] + [b[k - 1] + (n - 1 if first else k) * b[k] for k in range(1, n + 1)])
    return c, S


def hit_counts(fac, R, c, S):
    # Entry (r,k) is the total mass of samples hitting every one of k cycles.
    # Process the marked copies first and use the insertion probabilities in (3).
    states = {(0, 0): 1}
    for w, e in fac:
        local = {}
        for r in range(1, R + 1):
            for k in range(1, min(r, e) + 1):
                local[r, k] = w ** r * sum(comb(e - 1, j - 1) * S[r][j] * c[j][k]
                                           for j in range(k, min(r, e) + 1))
        nxt = {}
        for (a, i), x in states.items():
            for (b, j), y in local.items():
                if a + b <= R:
                    k = (a + b, i + j)
                    nxt[k] = nxt.get(k, 0) + comb(a + b, b) * x * y
        states = nxt
    return states


@lru_cache(None)
def shapes(e, cap):
    if e == 0:
        return ((),)
    return tuple((a,) + t for a in range(min(cap, e), 0, -1) for t in shapes(e - a, a))


def cycle_tables(fac):
    # Independent enumeration by the partitions of each exponent.
    if not fac:
        yield (), 1
        return
    (w, e), *tail = fac
    for shape in shapes(e, e):
        den = prod(shape) * prod(factorial(shape.count(a)) for a in set(shape))
        for other, d in cycle_tables(tail):
            yield tuple(w*a for a in shape) + other, den*d


def signed_subsets(labels):
    poly = {0: 1}
    for x in labels:
        tmp = poly.copy()
        for a, b in poly.items():
            tmp[a+x] = tmp.get(a+x, 0) - b
        poly = {a: b for a, b in tmp.items() if b}
    return poly.items()


def by_shape(fac, R):
    out = {}
    J = sum(w*e for w, e in fac)
    mass = Q(0)
    for labels, den in cycle_tables(fac):
        mass += Q(1, den)
        terms = signed_subsets(labels)
        for r in range(1, R+1):
            y = sum(b * (J-a)**r for a, b in terms)
            key = (r, len(labels))
            out[key] = out.get(key, 0) + Q(y, den)
    assert mass == 1
    return {k: int(x) for k, x in out.items() if x and x.denominator == 1}, all(
        x.denominator == 1 for x in out.values())


def euler_check(p, e, h, power):
    b = Q(1, p**power)
    alpha = Q(-1) if h % p == 0 else Q(1, p-2)
    G = [1]+[1-b]*e
    F = [1]+[-(1-b)*b**(j-1) for j in range(1, e+1)]
    kp = [1]+[alpha*(1-b)*b**(j-1) for j in range(1, e+1)]
    km = [1]+[-alpha*(1-b)]*e
    conv = lambda a, c: sum(a[i]*c[e-i] for i in range(e+1))
    assert conv(G, F) == 0
    assert conv(G, kp) == (1+alpha)*G[e]
    assert conv(F, km) == (1+alpha)*F[e]


def main():
    par = argparse.ArgumentParser(description=__doc__)
    par.add_argument("--limit", type=int, default=10000)
    par.add_argument("--order", type=int, default=12)
    args = par.parse_args()
    if args.order < 3 or args.limit < 2:
        par.error("order >= 3, limit >= 2")
    R = args.order
    c, S = stirling(R)
    seen = set()
    comparisons = 0
    for n in range(2, args.limit+1):
        fs = factor(n)
        for mark in (lambda p: 1, lambda p: 1 + p % 17):
            fac = tuple((mark(p), e) for p, e in fs)
            J = sum(w*e for w, e in fac)
            layers = hit_counts(fac, R, c, S)
            shape, integral = by_shape(fac, R)
            assert integral and layers == shape, (n, fac)
            terms = signed_subsets([w for w, e in fac])
            lam = fac[0][0] if len(fs) == 1 else 0
            prev = 0
            for r in range(1, R+1):
                P = sum(b*(J-a)**r for a, b in terms)
                F = sum(b*a**r for a, b in terms)
                assert P == sum(layers.get((r,k), 0) for k in range(1,r+1))
                assert F == sum((-1)**k * layers.get((r,k), 0) for k in range(1,r+1))
                odd = sum(layers.get((r,k), 0) for k in range(3,r+1,2))
                assert 2*odd == P-F-2*lam*J**(r-1)
                assert 0 <= prev*J <= odd
                prev = odd
                if r >= 3 and len(fs) >= 2:
                    D = P-(-1)**len(fs)*F
                    assert 0 <= D <= 2*odd
                    if all(e == 1 for _, e in fs):
                        assert D == 0
                comparisons += 1
        for p, e in fs:
            if (p,e) not in seen:
                for power in (1, 2):
                    for h in (2, 30, 210):
                        euler_check(p, e, h, power)
                seen.add((p,e))
    print("checked n=2..", args.limit, "orders=1..", R)
    print("sample mass and signed counts", comparisons, "local Euler tests", len(seen)*6)


if __name__ == "__main__":
    main()
