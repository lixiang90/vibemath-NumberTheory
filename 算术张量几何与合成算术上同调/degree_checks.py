"""Finite checks of degree tables. Standard library, Python 3.10+."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, combinations
from math import gcd, isqrt, prod


def prime(x):
    if x < 2 or x % 2 == 0:
        return x == 2
    return all(x % i for i in range(3, isqrt(x)+1, 2))


def examples():
    # Exponents differ from those of the asymptotic six-label theorem.
    X = 10**9
    p, s, q, r, t, u = 13, 17, 5, 7, 19, 11
    assert all(map(prime, (p, s, q, r, t, u)))
    assert q < r < u < p < s < t
    a, b = p*s, q*r
    labels = ((a, b), (a*t, b), (a, b*t), (a, b*u), (a*t, b*u), (a, b*t*u))
    for sign, h in ((1, 2), (-1, X+2)):
        assert gcd(a*b*t*u, h) == 1
        used = set()
        for i, (A, B) in enumerate(labels):
            lo = X//(3*A)+1
            hi = 2*X//(3*A)
            # Scan the one progression for which h+sign*A*P is divisible by B.
            P0 = lo+((-sign*h*pow(A, -1, B)-lo) % B)
            for P in range(P0, hi+1, B):
                n = A*P
                m = h+sign*n
                R = m//B
                assert m == R*B and X//3 <= n <= 2*X//3
                if not (X//3 < m <= 2*X//3 and min(P, R) > t):
                    continue
                if prime(P) and prime(R) and gcd(n*m, h) == 1:
                    assert (n, m) not in used and gcd(n, m) == 1
                    used.add((n, m))
                    print(sign, h, i, A, B, P, R, n, m)
                    break
            else:
                raise AssertionError((sign, h, i))
        assert len(used) == 6


def difference_moment():
    primes = [p for p in range(5, 202) if prime(p)]
    layers = [[prod(t) for t in combinations(primes, j) if 11 <= prod(t) <= 201]
              for j in (1, 2, 3)]
    corr = [Counter(v-u for u in row for v in row) for row in layers]
    cases = zero = 0
    for a, b in ((1, 1), (1, 7), (3, 5), (9, 25), (5, 3), (11, 13)):
        assert gcd(a, b) == 1
        for U, C in zip(layers, corr):
            for V, D in zip(layers, corr):
                for sign in (-1, 1):
                    R = Counter(b*v-sign*a*u for u in U for v in V)
                    lhs = sum(x*x for x in R.values())-len(U)*len(V)
                    rhs = sum(C[b*t]*D[a*t] for t in range(-201, 202) if t)
                    assert lhs == rhs
                    zero += int(R[0] > 0)
                    cases += 1
    print("difference identities", cases, "with zero shift", zero)


def euler():
    count = 0
    for p in range(3, 10001, 2):
        if not prime(p):
            continue
        w = Q(p-1, p-2)
        c = 1-Q(1, (p-1)**2)
        assert 1+(w-1)/p == w*(1-Q(1, p))
        assert c*(1+(w-1)/p) == 1
        assert c*(1+(w*w-1)/p) == 1+Q(1, (p-1)*(p-2))
        count += 1
    print("Euler checks", count)


def position():
    # Signs of the six permutations. Every coordinate projection cancels.
    cells = {}
    for d in permutations((0, 1, 2)):
        sign = (-1)**sum(d[i] > d[j] for i, j in combinations(range(3), 2))
        v = tuple(x+y for x, y in zip((300, 330, 367), d))
        assert sum(v) == 1000 and v[0]+v[1] > 500
        cells[v] = sign
    assert len(cells) == 6 and sum(cells.values()) == 0
    for k in range(3):
        for z in {v[k] for v in cells}:
            assert sum(c for v, c in cells.items() if v[k] == z) == 0
    for a in range(1, 501):
        assert sum(c for v, c in cells.items() if min(v) >= a) == 0
        marked = Counter()
        for v, c in cells.items():
            for z in v:
                if z+a <= 500 and min(t for t in v if t != z) >= a:
                    marked[z] += c
        assert not any(marked.values())
    assert sum(cells[v] for v in cells if v[:2] == (300, 331)) == 1
    print("position checks", len(cells), "atoms,", 500, "cuts")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions are required")
    difference_moment()
    euler()
    position()
    examples()
