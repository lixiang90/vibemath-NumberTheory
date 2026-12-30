"""Exact identities and small prime data for the last four graph papers.
Run python -B -W error verify_graph_pairs.py. No external packages or files.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt
from random import Random
import json

if not __debug__:
    raise RuntimeError("Checks require assertions.")


def sieve(n):
    ok = bytearray(b"\x01") * (n + 1)
    ok[:2] = b"\x00\x00"
    for d in range(2, isqrt(n) + 1):
        if ok[d]:
            ok[d*d::d] = bytes((n - d*d)//d + 1)
    return ok


def shift_checks():
    rnd = Random(20261230)
    cases = collisions = 0
    for sign, c, q, y in product((-1, 1), range(-5, 6), range(3, 11), (41, 58)):
        h = (y if sign == -1 else 2) + c*q
        # Finite signed inputs, including incomplete first and last columns.
        f = {n: rnd.randrange(-3, 5) for n in range(2, y+1)}
        g = {n: rnd.randrange(-4, 4) for n in range(1, y-1)}
        v = {n: z*g.get(sign*n+h, 0) for n, z in f.items()}
        H = 7
        moved = Counter()
        for r in range(1, H+1):
            for n, z in v.items():
                moved[n-r*q] += z
        for a in range(q):
            m = sum(z for n, z in v.items() if n % q == a)
            u = [z for n, z in moved.items() if n % q == a]
            assert sum(u) == H*m
            assert (H*m)**2 <= (y//q + H+2)*sum(z*z for z in u)
        total = 0
        for t in range(1-H, H):
            vdot = sum(z*v.get(n+t*q, 0) for n, z in v.items())
            expanded = sum(z*f.get(n+t*q, 0)*g.get(sign*n+h, 0)
                           * g.get(sign*n+h+sign*t*q, 0) for n, z in f.items())
            assert vdot == expanded
            total += (H-abs(t))*expanded
            distinct = len({0, sign*c, t, t+sign*c}) == 4
            assert distinct == (c != 0 and t not in (0, c, -c))
            collisions += not distinct
            cases += 1
        assert total == sum(z*z for z in moved.values())
    return dict(slope_tests=cases, degenerate=collisions)


def two_column_checks():
    # Independent enumeration in original coordinates checks the signs,
    # reflection, clipping, the big-prime row and the small-shift row.
    X = 97
    ok = sieve(X)
    mass = lambda n: (n % 7 + 1)*ok[n] if 1 <= n <= X else 0
    count = 0
    for q, sign, h, y in product(range(3, 15), (-1, 1),
                                  (-17, 2, 18, 44, 80, 112), (24, 57, X)):
        for a in range(1, q):
            b = (sign*a + h) % q
            if a == b or gcd(a*b, q) != 1:
                continue
            f = [n for n in range(a, y+1, q) if ok[n]]
            g = [n for n in range(b, y+1, q) if ok[n]]
            inds = range(-100, 101)
            x = {i: (mass(a+q*i) if a+q*i <= y else 0)
                  - (mass(sign*(a+q*i)+h) if sign*(a+q*i)+h <= y else 0)
                 for i in inds}
            x = {i: z for i, z in x.items() if z}
            s = sum(mass(n) for n in f) - sum(mass(n) for n in g)
            assert sum(x.values()) == s
            # Count oriented differences in column indices, including t=0.
            r = Counter()
            for u, v in product(f, repeat=2):
                r[(v-u)//q] += mass(u)*mass(v)
            for u, v in product(g, repeat=2):
                r[sign*(v-u)//q] += mass(u)*mass(v)
            for u, v in product(f, g):
                assert (v-sign*u-h) % q == 0
                t = sign*(v-sign*u-h)//q
                r[t] -= mass(u)*mass(v)
                r[-t] -= mass(u)*mass(v)
            assert all(abs(t) <= 200 for t in r)
            assert sum(r.values()) == s*s
            e = sum(t*t for t in x.values())
            assert r[0] == e
            for p in (3, 5, 7):
                pin = p*sum(z for t, z in r.items() if t and t % p == 0)
                rhs = p*sum(sum(z for i, z in x.items() if i % p == k)**2
                            for k in range(p))
                assert pin + p*e == rhs >= s*s
            for H in (2, 4, 7):
                lhs = H*e + 2*sum((H-t)*r[t] for t in range(1, H))
                rhs = sum(sum(x.get(j, 0) for j in range(i, i+H))**2
                          for i in range(-100-H, 101))
                assert lhs == rhs
                assert lhs*(201+H-1) >= (H*s)**2
            count += 1
    return dict(graph_cases=count, prime_layers=3*count, short_tests=3*count)


def local_checks():
    def phi(d):
        return sum(gcd(a, d) == 1 for a in range(d))

    checks = signs = 0
    for p in (2, 3, 5, 7, 11, 13, 17, 19):
        cp = lambda n: p * (n % p == 0) - 1
        for h, c in product(range(p), range(1, p)):
            ave = sum(F(cp(h+c*t), p-1) for t in range(1, p))
            assert ave == -F(cp(h), p-1)
            avg = 1+ave/F((p-1)**2)
            expected = 1-F(1, (p-1)**2) if h == 0 else 1+F(1, (p-1)**3)
            assert avg == expected
            signs += 1
    for q, r in product(range(1, 19), range(1, 22)):
        pp = [p for p in range(2, r+1) if r % p == 0 and q % p and sieve(p)[p]]
        for a in range(1, q+1):
            if gcd(a, q) != 1:
                continue
            for i in range(r):
                u = a+q*i
                rho = F(q, phi(q))
                for p in pp:
                    rho *= 1-F(p*(u % p == 0)-1, p-1)
                assert rho == (F(q*r, phi(q*r)) if gcd(u, q*r) == 1 else 0)
                checks += 1
    return dict(lifted_densities=checks, averaged_factors=signs)


def real_pairs():
    X = 240240
    isp = sieve(X)
    lo, hi = X//4, 3*X//4
    primes = [n for n in range(lo, hi+1) if isp[n]]
    rows = []
    for q in (2730, 3432, 4620):
        for sign, h0 in [(1, 2), (-1, X)]:
            valid = {a for a in range(q) if gcd(a*(sign*a+h0), q) == 1}
            # Independent construction from all pairs in compatible columns.
            buckets = {}
            for n in primes:
                buckets.setdefault(n % q, []).append(n)
            direct = Counter()
            for a in valid:
                b = (sign*a+h0) % q
                for u, v in product(buckets.get(a, []), buckets.get(b, [])):
                    if u != v:
                        direct[(a, (v-sign*u-h0)//q)] += 1
            vals = []
            for c in (2, -2, 3, -3, 5, -5):
                via = Counter()
                for u in primes:
                    v = sign*u+h0+c*q
                    if lo <= v <= hi and isp[v] and v != u and u % q in valid:
                        via[u % q] += 1
                assert all(direct[a, c] == via[a] for a in valid)
                vals.append([c, sum(via.values()), len(via)])
            rows.append(dict(q=q, sigma=sign, h0=h0, classes=len(valid), shifts=vals))
    return rows


if __name__ == "__main__":
    print(json.dumps(dict(slopes=shift_checks(), signed=two_column_checks(),
                          local=local_checks(), true_pairs=real_pairs()),
                     sort_keys=True, indent=2))
