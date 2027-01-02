"""Exact finite identities for the prime-tuple notes. Standard library only."""
from fractions import Fraction as F
from itertools import product, combinations
from math import comb, factorial, prod


def configurations():
    return [(0, 2), (0, 2, 6), (0, 4, 6), (0, 2, 6, 8), (0, 2, 4)]


def local_checks():
    P = [2, 3, 5, 7]
    q = prod(P)
    total = anchored = 0
    for H in configurations():
        k = len(H)
        nup = {p: len({h % p for h in H}) for p in P}
        brute = sum(all((n+h) % p for h in H for p in P) for n in range(q))
        assert brute == prod(p-nup[p] for p in P)
        for p in P:
            B = {b: [i for i, h in enumerate(H) if h % p == b]
                 for b in {h % p for h in H}}
            for sets in (1, 2):
                for trial in range(3):
                    a = [[F((i+1)*(trial+1)+s, 11+s) for i in range(k)]
                         for s in range(sets)]
                    # Products over an empty set equal one.
                    weight = lambda ids: prod(1-y[i] for y in a for i in ids)
                    theta = lambda n: weight([i for i, h in enumerate(H)
                                              if (n+h) % p == 0])
                    naive = sum(theta(n) for n in range(p))/F(p)
                    blocks = 1+sum(weight(I)-1 for I in B.values())/F(p)
                    assert naive == blocks
                    total += 1
                    for i, h in enumerate(H):
                        direct = sum(theta(n) for n in range(p) if (n+h) % p)/F(p-1)
                        main = 1+sum(weight(I)-1 for I in B.values() if i not in I)/F(p-1)
                        assert direct == main
                        anchored += 1
    return total, anchored


def parts(n):
    if not n:
        yield ()
    else:
        for i in range(1, n+1):
            for p in parts(n-i):
                yield (i,) + p


def rise(n, r):
    return prod(n+i for i in range(r))


def simplex_checks():
    # Integrate each monomial on the simplex by the Dirichlet integral.
    # Test f(t)=(u+1)t^u and the plain and signed laws as formal power series.
    N = 12
    tests = 0
    for n in range(1, N+1):
        plain = signed = F(0)
        marked = [F(0)]*4
        for a in parts(n):
            r = len(a)
            c = F((-1)**(n-r), factorial(r)*factorial(n-1)*prod(a))
            plain += c
            c *= (-1)**(r-1)
            signed += c
            for u in (1, 2, 3):
                tag = F((u+1)*sum(b*rise(n-b, u) for b in a), rise(n, u+1))
                marked[u] += c*(1-tag)
        assert plain == (n == 1)
        assert signed == F((-1)**(n-1), factorial(n-1))
        for u in (1, 2, 3):
            assert marked[u] == signed * F(u+1, u+n)
        tests += 5
    return tests


def reflection_checks():
    tests = 0
    for j in range(1, 9):
        # Positive integer lengths replace logarithms, for exact arithmetic.
        T = list(range(1, j+1))
        for q in [F(1, 2), F(2, 3), F(4, 5)]:
            v = prod(1-q**t for t in T)
            reflected = -prod(1-q**(-t) for t in T)
            assert reflected == (-1)**(j-1) * v/q**sum(T)
            cumulative = [0]*(sum(T)+1)
            for r in range(j+1):
                for I in combinations(T, r):
                    cumulative[sum(I)] += (-1)**r
            level = 0
            integral = F(0)
            for s, delta in enumerate(cumulative):
                level += delta
                integral += level*(q**s-q**(s+1))
            assert not level and integral == v
            tests += 1
    return tests


def probability_checks():
    tests = perturbed = 0
    for k in range(2, 8):
        rows = list(product((0, 1), repeat=k))
        pi = [F(j+1, 20) for j in range(k)]
        law = {v: prod(p if b else 1-p for b, p in zip(v, pi)) for v in rows}
        assert sum(law.values()) == 1
        shift = min(law.values())/2
        alt = {v: q+shift*(-1)**(k-sum(v)) for v, q in law.items()}
        assert sum(alt.values()) == 1 and min(alt.values()) > 0
        assert alt[(1,)*k] == prod(pi)+shift
        for i in range(k):
            for v in rows:
                if v[i]:
                    continue
                u = v[:i]+(1,)+v[i+1:]
                assert law[v]+law[u] == alt[v]+alt[u]
                perturbed += 1
        for v in rows:
            Z = k-sum(v)
            assert max(Z-1, 0) == Z-1+(Z == 0)
            weights = [F(2+i, 3) for i in range(k)]
            marked = [x*y for x, y in zip(v, weights)]
            assert max(Z-1, 0)*prod(weights) == (
                (k-1)*prod(weights)
                - sum(x*prod(weights[:i]+weights[i+1:]) for i, x in enumerate(marked))
                + prod(marked))
            tests += 1
    return tests, perturbed


def other_checks():
    tests = 0
    for n in range(1, 18):
        for y in (F(1, 29), F(4, 5), F(2, 5), F(1)):
            assert 1-sum((-1)**(m-1)*comb(n, m)*y**m
                         for m in range(1, n+1)) == (1-y)**n
            tests += 1
    a, b = F(17, 33), F(14, 27)
    assert F(3, 20)+F(33, 20)*a == 1 and F(15, 8)*a < 1
    assert F(1, 8)+F(27, 16)*b == 1 and 2*b-1 < F(1, 20)
    assert 2*a-1 == F(1, 33) and 2*b-1 == F(1, 27)
    return tests


if __name__ == "__main__":
    assert __debug__, "Enable assertions."
    print("CRT configurations", len(configurations()), "local averages and anchored", *local_checks())
    print("reflection and divisor integral", reflection_checks())
    print("simplex coefficients", simplex_checks())
    print("composite identities and marginal cancellations", *probability_checks())
    print("recovery identities", other_checks(), "two cutoff thresholds OK")
