"""Check the product packing formula and show small integer witnesses.

Run python -B omega_cubes.py. The finite rows use a fixed cutoff 45 for b,
not the asymptotic cutoff X**(1/2500).
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import prod, isqrt, gcd

PRIMES = (3, 5, 7, 11)


def group_edges(indices, local):
    # Each coordinate is used once as the active direction.
    for pos, active in enumerate(indices):
        for x in product(*(range(len(local[i])) for i in indices)):
            if x[pos] % 2 or x[pos]+1 >= len(local[active]):
                continue
            w = F(1)
            for j, i in enumerate(indices):
                arr, t = local[i], x[j]
                if j < pos:
                    w *= 0 if t % 2 else (arr[t]-arr[t+1])
                elif j == pos:
                    w *= arr[t+1]
                else:
                    w *= arr[t]
            if w > 0:
                yield dict(zip(indices, x)), active, w


def abstract(max_power, d):
    a = [[F(1)]+[F(p-1, (p-2)*p**j) for j in range(1, max_power+1)]
         for p in PRIMES]
    groups = [list(range(i, len(a), d)) for i in range(d)]
    total = prod(map(sum, a))
    prediction = total
    for g in groups:
        delta = prod(sum((-1)**j*t for j, t in enumerate(a[i]))/sum(a[i])
                     for i in g)
        prediction *= 1-delta
    used = defaultdict(F)
    for edges in product(*(list(group_edges(g, a)) for g in groups)):
        mass = prod(row[2] for row in edges)
        for signs in product((0, 1), repeat=d):
            q = [0]*len(a)
            for bit, (base, direction, weight) in zip(signs, edges):
                for i, power in base.items():
                    q[i] = power
                q[direction] += bit
            used[tuple(q)] += mass
    negative = F()
    for q in product(*(range(len(row)) for row in a)):
        cap = prod(row[t] for row, t in zip(a, q))
        assert 0 <= used[q] <= cap
        if all(sum(q[i] for i in g) % 2 for g in groups):
            negative += cap
    assert sum(used.values()) == prediction == 2**d*negative
    print("max power, d, coverage", max_power, d, str(prediction/total))


def factors(n):
    p, row = 2, []
    while p*p <= n:
        while n % p == 0:
            row.append(p)
            n //= p
        p += 1
    return row + ([n] if n > 1 else [])


def actual(X, h, sigma):
    # The second endpoint is prime, a stronger finite requirement than E_.19.
    prime = bytearray([1])*(X+1)
    prime[:2] = bytes(2)
    for p in range(2, isqrt(X)+1):
        if prime[p]:
            prime[p*p::p] = bytes((X-p*p)//p+1)
    seen = set()
    for bottom in (1, 3):
        cube = {}
        for i, j in product((0, 1), repeat=2):
            b = bottom*3**i*5**j
            assert b <= 45 and gcd(b, h) == 1
            for q in range((2*X//5)//b+1, (3*X//5)//b+1):
                n = b*q
                m = h+sigma*n
                if n not in seen and prime[q] and prime[m] and gcd(n*m, h) == 1:
                    break
            else:
                raise AssertionError((b, h))
            assert q*q > X and max(factors(n)) == q
            cube[i, j] = n, m, factors(n)
            seen.add(n)
        for i, j in product((0, 1), repeat=2):
            n, m, f = cube[i, j]
            assert h+sigma*n == m
            assert f[:-1] == sorted(factors(bottom)+[3]*i+[5]*j)
            assert (-1)**len(f) == (-1)**(len(factors(bottom))+1+i+j)
        print("h, sign, bottom", h, sigma, bottom, cube)
    assert len(seen) == 8


if __name__ == "__main__":
    for r in (1, 3):
        for d in (1, 2, 3):
            abstract(r, d)
    X = 2**20
    actual(X, 2, 1)
    actual(X, X, -1)
