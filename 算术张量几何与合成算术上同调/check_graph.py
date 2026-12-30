"""Finite identities for the additive graph papers. Python 3.10+, standard library."""
from __future__ import annotations

import json
from fractions import Fraction as Rat
from functools import lru_cache
from itertools import product
from math import comb, gcd, lcm
from random import Random

if not __debug__:
    raise RuntimeError("Checks require Python assertions.")


@lru_cache(None)
def divisors(q):
    return tuple(x for x in range(1, q+1) if q % x == 0)


@lru_cache(None)
def units(q):
    return tuple(x for x in range(q) if gcd(x, q) == 1)


def phi(q):
    return len(units(q))


@lru_cache(None)
def mu(q):
    if q == 1:
        return 1
    return -sum(mu(d) for d in divisors(q) if d != q)


def ram(q, n):
    return sum(d*mu(q//d) for d in divisors(gcd(q, n)))


def primes(bound):
    return [p for p in range(2, bound+1) if len(divisors(p)) == 2]


# An edge (u,v,sgn,h,k) asks for x_v = sgn*x_u+h modulo p**k.
def count_by_layers(n, p, a, edges):
    levels = []
    for j in range(1, a+1):
        mod = p**j
        adj = [[] for _ in range(n)]
        for u, v, s, h, depth in edges:
            if depth >= j:
                adj[u].append((v, s, h))
                adj[v].append((u, s, -s*h))
        seen = set()
        comps = []
        for root in range(n):
            if root in seen:
                continue
            labels = {root: (1, 0)}
            stack = [root]
            negative = set()
            while stack:
                u = stack.pop()
                s0, t0 = labels[u]
                for v, s, h in adj[u]:
                    sv, tv = s*s0, (s*t0+h) % mod
                    if v not in labels:
                        labels[v] = (sv, tv)
                        stack.append(v)
                    else:
                        r, d = labels[v]
                        # r*z+d = sv*z+tv
                        if r == sv:
                            if d != tv:
                                return 0, 0
                        else:
                            negative.add(r*(tv-d) % mod)
            seen.update(labels)
            if len(negative) > 1:
                return 0, 0
            fixed = None
            if negative:
                b = negative.pop()
                if p == 2 and b % 2:
                    return 0, 0
                fixed = b//2 if p == 2 else b*pow(2, -1, mod) % mod
            comps.append((root, labels, fixed))
        levels.append(comps)
    levels.append([])
    all_count = unit_count = 1
    for j, comps in enumerate(levels[:-1], 1):
        mod = p**j
        for root, labels, fixed in comps:
            if p == 2:
                imposed = set()
                for child, _, pin in levels[j]:
                    if child in labels and pin is not None:
                        s, t = labels[child]
                        imposed.add(s*(pin-t) % mod)
                if len(imposed) > 1:
                    return 0, 0
                pin = next(iter(imposed), None)
            else:
                pin = fixed
            choices = p if pin is None else 1
            all_count *= choices
            if j == 1:
                forbidden = {(-s*t) % p for s, t in labels.values()}
                unit_count *= p-len(forbidden) if pin is None else int(pin not in forbidden)
            else:
                unit_count *= choices
    return all_count, unit_count


def count_direct(n, p, a, edges):
    constraints = [(u, v, s, h, p**k) for u, v, s, h, k in edges]
    total = good = 0
    for x in product(range(p**a), repeat=n):
        if all((x[v]-s*x[u]-h) % m == 0 for u, v, s, h, m in constraints):
            total += 1
            good += int(all(t % p for t in x))
    return total, good


def test_graphs():
    example = [(0, 0, -1, 0, 2), (1, 1, -1, 2, 2), (0, 1, 1, 0, 1)]
    assert count_by_layers(2, 2, 2, example) == count_direct(2, 2, 2, example) == (0, 0)
    example[1] = (1, 1, -1, 0, 2)
    assert count_by_layers(2, 2, 2, example) == count_direct(2, 2, 2, example) == (4, 0)
    rng = Random(20261230)
    cases, solvable, with_units = 2, 1, 0
    for n, p, a in [(3, 2, 3), (2, 2, 5), (3, 3, 2), (2, 5, 2), (4, 2, 2)]:
        for i in range(250):
            x = [rng.randrange(p**a) for _ in range(n)]
            edges = []
            for _ in range(rng.randint(0, 7)):
                u, v, s = rng.randrange(n), rng.randrange(n), rng.choice((-1, 1))
                depth = rng.randint(0, a)
                h = x[v]-s*x[u] if i % 3 == 0 else rng.randrange(-p**a, p**a)
                edges.append((u, v, s, h, depth))
            z = count_by_layers(n, p, a, edges)
            assert z == count_direct(n, p, a, edges), (p, n, edges, z)
            cases += 1
            solvable += int(z[0] != 0)
            with_units += int(z[1] != 0)
    return dict(cases=cases, solvable=solvable, with_units=with_units)


def test_units():
    # Check B_q on each conductor subspace without numerical eigenvalues.
    rows = orbits = 0
    for q in range(1, 46):
        uu = units(q)
        for f in divisors(q):
            mult = q//f
            ev = Rat(mu(mult)**2 * int(gcd(f, mult) == 1), mult)
            # E_f on unit coordinates by primitive conductor inversion.
            def proj(a, b):
                return sum(mu(f//d)*phi(d)
                           for d in divisors(f) if (a-b) % d == 0)
            # Both matrices are invariant under multiplication by units.
            for v in uu:
                lhs = sum(ram(q, 1-u)*proj(u, v) for u in uu)
                assert Rat(lhs, q) == ev*proj(1, v)
                rows += 1
        for n, m in product(range(q), repeat=2):
            assert sum(ram(q, n-u*m) for u in uu) == ram(q, n)*ram(q, m)
            orbits += 1
    return dict(rows=rows, orbital_averages=orbits)


# w(x) is the normalised beta(5,5) density at x-1, with support [1,2].
def density(x):
    return 630*(x-1)**4*(2-x)**4 if 1 < x < 2 else Rat(0)


def primitive(x, moment=0):
    t = min(Rat(1), max(Rat(0), x-1))
    return 630*sum((-1)**j*comb(4, j)*t**(5+j+k)/(5+j+k)
                   for j in range(5) for k in range(moment+1))


def W(x):
    return density(x/2)-density(x)


def F(x):
    return sum((W(x/k)/k for k in range(1, int(x)+1)), Rat(0))


def local_direct(q, t):
    return -sum((W(Rat(d, q))/q for d in divisors(abs(t))), Rat(0)) if t else Rat(0)


def test_fourier():
    assert primitive(Rat(2)) == 1 and primitive(Rat(2), 1) == Rat(3, 2)
    coeffs = triangles = shifts = 0
    for q in [3, 6, 11, 25]:
        K = 12
        for n in range(-K*q, K*q+1):
            z = -sum(Rat(ram(b, n), b*q)*F(Rat(abs(n), b*q)) for b in range(1, K+1))
            assert local_direct(q, n) == z
            coeffs += 1
    for x in (Rat(i, 8) for i in range(1, 129)):
        # Integrate the alternating interval formula and the two-scale formula.
        def tri(k):
            if k*x == 0:
                return Rat(0)
            return primitive(x/k) - k/x*primitive(x/k, 1)
        u = 2*sum((-1)**(k+1)*tri(k) for k in range(1, int(x)+1))
        v = 2*sum(tri(k)-2*tri(2*k) for k in range(1, int(x)+1))
        assert u == v and 0 <= u <= 1 and 1-u <= 2/x
        # Check the equivalent elementary formula before w-integration.
        y = 2*sum((-1)**(k+1)*(1-k/x) for k in range(1, int(x)+1))
        assert y == 1-min(x % 2, 2-x % 2)/x
        triangles += 1
    # For each rational translation, check the matched denominator dictionary.
    for r in [5, 7, 13]:
        for c in units(r):
            for s in range(1, 60):
                for a in units(s):
                    b = (Rat(a, s)-Rat(c, r)).denominator
                    if s % r:
                        assert b == r*s
                    if b % r:
                        assert s == r*b
                    shifts += 1
    return dict(fourier_coefficients=coeffs, triangular_profiles=triangles,
                translated_denominators=shifts)


def test_paths():
    K, p, r = 180, 17, 53
    def fractions(k):
        return {Rat(a, b) for b in range(1, k+1) for a in units(b)}
    def shift(A, x):
        return {(t+x) % 1 for t in A}
    central = fractions(K)
    last = fractions(K//r)
    checks = 0
    for i, j in [(1, 1), (p-1, 1), (1, r-1), (3, 11), (7, 41)]:
        t, u = Rat(i, p), Rat(j, r)
        m1, m2 = shift(central, t), shift(central, u)
        assert central & m1 & m2 == last
        assert ((t+u) % 1) in ((m1 & m2)-last)
        assert t in ((central & m1)-last)
        assert u in ((central & m2)-last)
        checks += 1
    return dict(central=len(central), final=len(last), triples=checks)


def quadratic_characters(f):
    f2 = f & -f
    if f2 not in (1, 4, 8) or not mu(f//f2):
        return
    odd = [p for p in primes(f) if f % p == 0 and p > 2]
    for t in ([1, -1] if f2 == 8 else [1]):
        def char(n, t=t):
            if gcd(n, f) > 1:
                return 0
            c = 1
            if f2 == 4 or (f2 == 8 and t == -1):
                c *= 1 if n % 4 == 1 else -1
            if f2 == 8:
                c *= 1 if n % 8 in (1, 7) else -1
            for p in odd:
                c *= 1 if pow(n, (p-1)//2, p) == 1 else -1
            return c
        yield char


def local_orientation(h, f):
    # Direct search for a compatible representative in a small ring.
    mod = lcm(8, f)
    r2 = 3 if h % 4 else (5 if h % 8 else 1)
    odd = [p for p in primes(f) if f % p == 0 and p > 2]
    for t in range(r2, mod, 8):
        if gcd(t, mod) == 1 and all(
            (pow(t, (p-1)//2, p) == 1) == (h % p == 0) for p in odd
        ):
            return t % f
    raise AssertionError((h, f))


def test_signs():
    signs = gauss = 0
    for f in range(3, 91):
        for chi in quadratic_characters(f):
            for h in range(2, 2*f+2, 2):
                v = local_orientation(h, f)
                assert chi(v)*ram(f, h) == abs(ram(f, h))
                signs += 1
            for b in range(f, 29, f):
                d = b//f
                for h, sig, u in product([2, 6, 8, 14], [1, -1], units(b)[:3]):
                    z = sum(chi(x)*chi(y)*ram(b, sig*(y-h)-u*x)
                            for x in units(b) for y in units(b))
                    ok = mu(d)**2 * int(gcd(d, f) == 1)
                    assert z == ok*chi(sig*u)*f*ram(b, h), (f, b, h, sig, u)
                    gauss += 1
    return dict(direction_signs=signs, paired_character_sums=gauss)


def test_lifts():
    cases = partial = 0
    for n in range(2, 10):
        for x in product((0, 1), repeat=n):
            y = [1-v for v in x]
            m = sum(x)
            for p in (2, 3, 5, 7):
                def VJ(z):
                    cols = [sum(z[i::p]) for i in range(p)]
                    diag = sum(a*a for a in z)
                    return p*sum(a*a for a in cols)-sum(z)**2, p*(sum(a*a for a in cols)-diag)
                vx, jx = VJ(x)
                vy, jy = VJ(y)
                assert min(vx, vy) >= 0 and jx+p*m-vx == m*m
                assert jx == 2*p*sum(x[i]*x[i+j] for j in range(p, n, p) for i in range(n-j))
                for target in (Rat(1, 3), Rat(n, 2), Rat(n)):
                    rho = target/n
                    z = (1-rho)*jx+rho*jy-target*(n-target)
                    err = (1-rho)*(vx-p*m)+rho*(vy-p*(n-m))
                    assert z == (m-target)**2+err
                cases += 1
                # Parseval variance of nonzero classes is at most additive variance.
                cols = [sum(x[i::p]) for i in range(p)]
                for removed in range(p):
                    rest = cols[:removed]+cols[removed+1:]
                    assert (p-1)*sum(k*k for k in rest)-sum(rest)**2 <= vx
                    partial += 1
    return dict(columns=cases, multiplicative_compressions=partial)


if __name__ == "__main__":
    print(json.dumps(dict(mixed_depth=test_graphs(), units=test_units(),
                          reciprocal=test_fourier(), paths=test_paths(),
                          signs=test_signs(), lifts=test_lifts()),
                     indent=2, sort_keys=True))
