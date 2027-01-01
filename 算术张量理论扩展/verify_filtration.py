"""Finite algebra for the conductor filtration and field-valued prime tests.

Each coordinate of (C2)^d is a separate artificial inertia group. There
are no actual prime sums here. Time is restricted to the zero slice.
The second test uses polynomial coefficients over Q, not a sampled matrix.
"""

from fractions import Fraction as Q
from itertools import product, permutations
from collections import Counter
from math import prod, factorial
from random import Random

from verify_support import rank


def signmask(k,x):
    return (-1)**((k&x).bit_count())


def conv(f,g):
    n = len(f)
    return [sum(f[x]*g[x^y] for x in range(n))/n for y in range(n)]


def test_characters():
    rng = Random(823988)
    ntests = 0
    for d in range(1,7):
        n = 1 << d
        for m in range(1,7):
            # Take integer roots so comparison needs no fractional powers.
            w = [2**(j+3) for j in range(d)]
            conductors = [w[j]*(2 if j == 0 else 1) for j in range(d)]
            roots = [rng.choice([-3,-2,0,1,2,4]) for _ in range(d)]
            amplitudes = [[Q(roots[j],conductors[j]) * (-1 if i==0 else 1)
                           for j in range(d)] for i in range(m)]
            f = None
            for a in amplitudes:
                h = [sum(signmask(1<<j,k)*a[j] for j in range(d)) for k in range(n)]
                assert sum(h)==0
                f = conv(f,h) if f else h
            for j in range(d):
                # Direct Haar average over the order-two inertia minus the unit.
                x = conductors[j]*(f[1<<j]-f[0])/2
                expected = Q(roots[j]**m,conductors[j]**(m-1))
                assert x == expected
                ntests += 1

        # Now use arbitrary mixtures, including simultaneous ramification.
        for _ in range(12):
            m = rng.randint(1,5)
            factors = []
            for i in range(m):
                coeff = [Q(rng.randint(-3,3),1+a) for a in range(n)]
                h = [sum(signmask(a,k)*coeff[a] for a in range(n))
                     for k in range(n)]
                f = conv(f,h) if i else h
                factors.append(coeff)
            for j in range(d):
                x = conductors[j]*(f[1<<j]-f[0])/2
                fourier = -conductors[j]*sum(
                    prod(b[a] for b in factors) for a in range(n) if a & (1<<j))
                assert x==fourier
                ntests += 1
    print("Direct inertia vs spectral coordinates",ntests)


def symbol(d,col):
    # The coefficient of every output tensor word is a polynomial.
    # Sorting the variable pairs puts its monomials in canonical order.
    return {(i,tuple(sorted(zip(i,col)))):1 for i in product(range(d),repeat=len(col))}


def verify_ideals():
    results = []
    for k in (2,3,4):
        r = k
        words = list(permutations(range(r)))
        ranks = []
        for d in range(1,k+1):
            columns = [symbol(d,col) for col in words]
            ranks.append(rank(columns))
            alternating = Counter()
            for word,c in zip(words, columns):
                eps = (-1)**sum(v>u for i,v in enumerate(word) for u in word[i+1:])
                for monomial in c:
                    alternating[monomial] += eps
            assert bool(any(alternating.values())) == (d>=k)
        assert ranks[0]==1 and ranks[-1]==factorial(k)
        assert ranks[-2]==factorial(k)-1
        results.append(ranks)
    assert results==[[1,2],[1,5,6],[1,14,23,24]]
    # Small tensor powers with repetitions. Only symmetric tensors are seen in one row.
    counts = 0
    for n in (2,3):
        for k in (2,3,4):
            words = list(product(range(n),repeat=k))
            assert rank([symbol(1,col) for col in words])==len(set(tuple(sorted(w)) for w in words))
            assert rank([symbol(n,col) for col in words])==n**k
            counts += 2
    print("Generic matrix ranks on multilinear words",results,
          "further rank checks",counts)


if __name__ == "__main__":
    test_characters()
    verify_ideals()
