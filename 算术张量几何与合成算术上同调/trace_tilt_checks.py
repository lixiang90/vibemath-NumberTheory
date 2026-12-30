"""Local arithmetic in LIV and application XXIX. Python 3.9+, no packages.

Scale out exp(-beta/(p-1)). The remaining expressions are rational.
The finite bound here is a check of the first two terms, not a proof of a limit.
"""
from fractions import Fraction as F
from itertools import product

PRIMES = (17, 19, 23, 29, 31, 37, 43)
TILT = F(4, 3)


def enumerate_loads(p, h, shift):
    n = p - 1
    # 27 * 4n clears denominators in the tilted distribution.
    d = 108*n
    beta = F(1, 2) if not h else F(1)
    loads = [[0]*p for i in range(3)]
    count = 0
    for u in range(1, p):
        for a in range(p):
            if a == shift % p:
                continue
            v, w = (u+a) % p, (h-u+a) % p
            if v == 0 or w == 0:
                continue
            count += 1
            row = (u, v, w)
            hits = row.count(h)
            assert hits == ((w == a) + (w == 2*a % p) + (u == a))
            weight = (3 + n*(a == 0)) * 4**hits * 3**(3-hits)
            for i, b in enumerate(row):
                loads[i][b] += weight
            assert ((v-a) % p, (h-v+2*a) % p) == (u, w)
            assert ((h-w+a) % p, (h-w+2*a) % p) == (u, v)

    assert len({sum(row) for row in loads}) == 1
    for row in loads:
        errs = [abs(F(value*p*p, d*n*n) - 1 - beta/n)
                for value in row[1:]]
        assert max(errs) <= F(15, n)
        assert sum(errs) <= F(80, n)
    return count


def check_fixed_label(p, a):
    # Sum over u,w instead of h,u, independently of the root calculation.
    s = 0
    for u, w in product(range(1, p), repeat=2):
        v, h = (u+a) % p, (u+w-a) % p
        if v:
            s += TILT**((u, v, w).count(h))
    local = s*p/(p-1)**3
    if a == 0:
        rhs = F(p, p-1)
    else:
        rhs = F(p, (p-1)**3)*(p-2+TILT-1)*(p-1+2*(TILT-1))
    assert local == rhs
    assert abs(local - 1 - F(1, p)) <= F(5, p*p)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    cases = edges = labels = 0
    for p in PRIMES:
        for h, t in product(range(p), (2, -2)):
            edges += enumerate_loads(p, h, t)
            cases += 1
        for a in range(p):
            check_fixed_label(p, a)
            labels += 1
    print("tilted profiles:", cases, "legal edges:", edges)
    print("fixed-label factors:", labels)
