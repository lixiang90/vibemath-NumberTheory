"""Small exact checks. No imports outside the standard library."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, lcm, prod


def subsets(t):
    return [s for j in range(len(t) + 1) for s in combinations(t, j)]


def divisors(n):
    return [d for d in range(1, n + 1) if not n % d]


def check_sieve():
    checks = 0
    for primes, D in [((3, 5, 7, 11), 35), ((2, 3, 5, 7, 11), 24),
                      ((3, 7, 11, 13), 77), ((2, 5, 7, 13), 48)]:
        S = subsets(primes)
        R = [s for s in S if prod(s) <= D]
        phi = lambda s: prod(p-1 for p in s)
        G = sum(F(1, phi(s)) for s in R)
        coeff = {}
        for s in R:
            d = prod(s)
            coeff[d] = ((-1)**len(s) * F(d, phi(s)) / G *
                        sum(F(1, phi(t)) for t in R if d * prod(t) <= D
                            and not set(s).intersection(t)))
            assert abs(coeff[d]) <= 1
        c = {prod(s): F(0) for s in S}
        for d, e in product(coeff, repeat=2):
            c[lcm(d, e)] += coeff[d] * coeff[e]
        weights = {}
        for s in S:
            v = sum((-1)**len(t) *
                    prod(1 if p in s else F(-1, p-1) for p in t)
                    for t in R) / G
            assert v == sum(b for d, b in coeff.items() if prod(s) % d == 0)
            prob = prod(F(1 if p in s else p-1, p) for p in primes)
            weights[s] = v*v*prob
        assert sum(weights.values()) == 1/G
        for t in S:
            d = prod(t)
            signed = sum(v/l for l, v in c.items() if not l % d)
            centered = sum(weights[s] * prod(1 if p in s else F(-1, p-1)
                                             for p in t) for s in S)
            assert signed == centered
            assert abs(signed) <= F(10**len(t), d) / G
            checks += 1
    return checks


def check_local():
    # Model the squarefree restriction only at three primes.  The local
    # probability is then an exact rational over this finite period.
    P = (2, 3, 5)
    period = prod(P)**2
    checks = 0
    for ell, a, b in product(map(prod, subsets(P)), repeat=3):
        if gcd(a, b) > 1 or gcd(ell, a*b) > 1:
            continue
        for xi in range(ell):
            if gcd(xi, ell) != 1:
                continue
            empirical = sum(k % ell == xi and gcd(k, a*b) == 1
                            and all(k % (p*p) for p in P)
                            for k in range(period))
            expect = (F(1, ell) *
                      prod(1-F(1, p*p) for p in P if ell % p) *
                      prod(F(p, p+1) for p in P if not (a*b) % p))
            assert F(empirical, period) == expect
            checks += 1
    return checks


def check_pairs_and_radicals():
    N = 1400
    primes = [p for p in range(2, N+1) if len(divisors(p)) == 2]
    factors = [tuple(p for p in primes if n % p == 0) for n in range(N+1)]
    rad = [prod(ps) for ps in factors]
    mu = [(-1)**len(ps) if rad[i] == i else 0 for i, ps in enumerate(factors)]
    pairs = reflect = full = 0
    table = {}
    for w in range(2, N+1):
        ds = divisors(w)
        for v, v2 in product(ds, repeat=2):
            g = gcd(v, v2)
            a, b, k = v//g, v2//g, w//lcm(v, v2)
            assert mu[v] * mu[v2] == mu[a]*mu[b]*mu[g]**2*(gcd(a*b, g) == 1)
            assert (mu[w//v] * mu[w//v2] ==
                    mu[a]*mu[b]*mu[k]**2*(gcd(a*b, k) == 1))
            pairs += 1
        f = lambda j: (3*j + 1)**3
        terms = {}
        for k in ds:
            terms[k] = sum(mu[k//v] * f(v//rad[v]) for v in divisors(k))
            if any(k % (p*p) for p in factors[k]):
                assert terms[k] == 0
            full += 1
        assert sum(terms.values()) == f(w//rad[w])
        # Use additive integer lengths to avoid floating point comparisons.
        P = factors[w]
        size = lambda ps: sum(p+2 for p in ps)
        Lambda = size(P) if len(P) == 1 else 0
        for d in (F(0), F(1, 2000), F(1, 1000), F(1, 3), F(3, 5)):
            a, b = (1-d)/2, (1+d)/2
            B = lambda z: sum((-1)**len(t) * max(F(0), z*size(P)-size(t))
                              for t in subsets(P))
            A, B1 = B(a), B(b)
            E, O = A+B1-Lambda, B1-A-d*Lambda
            assert A - (-1)**len(P)*B1 == Lambda
            assert not E or len(P) % 2 == 0
            assert not O or len(P) >= 3 and len(P) % 2
            if d == 0 and len(P) == 4:
                assert E <= 0
            if len(P) == 2:
                assert E == 2*min(a*size(P), P[0]+2)
            table[w, d] = A, B1, Lambda, E, O
            reflect += 1
    return pairs, full, reflect, table


def check_joint(tab):
    tests = 0
    for h, sign in [(2, 1), (30, 1), (-18, 1), (720, -1), (750, -1)]:
        edges = [(n, h+sign*n) for n in range(240, 481) if gcd(n, h) == 1]
        for d in (F(1, 2000), F(1, 1000), F(1, 3)):
            for e in (F(1, 2000), F(1, 1000), F(1, 3)):
                J = lambda i, j: sum(tab[n, d][i]*tab[m, e][j] for n, m in edges)
                # Index 0 is the lower cut, 1 the higher, 2 Lambda.
                ee = (sum(J(i, j) for i, j in product((0, 1), repeat=2))
                      - J(0, 2)-J(1, 2)-J(2, 0)-J(2, 1)+J(2, 2))
                oo = (J(1, 1)-J(1, 0)-J(0, 1)+J(0, 0)
                      - e*(J(1, 2)-J(0, 2))-d*(J(2, 1)-J(2, 0))+d*e*J(2, 2))
                assert (ee, oo) == (J(3, 3), J(4, 4))
                if d == e:
                    # Keep all finite-size terms, no asymptotic replacement.
                    H = sum((1-(2*i-1)*(2*j-1)/d)*J(i, j)
                            for i, j in product((0, 1), repeat=2))
                    assert (ee-oo/d == H-2*J(0, 2)-2*J(2, 0)+(1-d)*J(2, 2))
                tests += 1
    # Abstract bilinear form on two triples.  Set only the proved main
    # entries to 1, and vary the unknowns independently.
    synth = 0
    for d, e, U, V, P in product((F(1, 1000), F(1, 2000)), (F(1, 1000), F(1, 2000)),
                                (F(-1, 7), F(2, 5)), (F(-1, 9), F(4, 5)), (0, 1, 2)):
        M = ((1, 1, 1), (1, 1, 1+U), (1, 1+V, P))
        E, O = (1, 1, -1), lambda f: (-1, 1, -f)
        J = lambda l, r: sum(l[i]*M[i][j]*r[j] for i, j in product(range(3), repeat=2))
        assert J(E, E) == P-U-V
        assert (d*J(E, E)-J(O(d), E)-2*d)/(1-d) == U
        assert (e*J(E, E)-J(E, O(e))-2*e)/(1-e) == V
        assert J(O(d), O(e)) == d*e*P-e*U-d*V
        if d == e:
            assert (J(E, E)-J(O(d), O(e))/d)/(1-d) == P
        synth += 1
    return tests, synth


if __name__ == "__main__":
    assert __debug__, "Please run with assertions enabled."
    print("Selberg identities", check_sieve())
    print("local densities", check_local())
    pairs, full, reflections, table = check_pairs_and_radicals()
    print("divisor pairs", pairs, "radical corrections", full, "reflections", reflections)
    print("joint finite and synthetic matrices", *check_joint(table))
