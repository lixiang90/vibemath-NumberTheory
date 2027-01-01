"""Exact sanity checks for frobenius-fields.md and frobenius-lifts.md.

Python 3.11+, NumPy. No network, no downloaded coefficients.
Run python -B verify_fields.py --limit 100000.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt, gcd
import numpy as np


def valuation(x, ell):
    assert x
    v = 0
    while x % ell == 0:
        x //= ell
        v += 1
    return v, x


def split(discriminant, ell):
    v, unit = valuation(discriminant, ell)
    if v % 2:
        return False
    if ell == 2:
        return unit % 8 == 1
    return pow(unit, (ell - 1) // 2, ell) == 1


def finite_test(ell, n):
    """Direct matrix test against the triangle method on a finite quotient."""
    modulus = ell**n
    units = [x for x in range(modulus) if x % ell]
    flag = Counter()
    for a in units:
        for d in units:
            if a == d:
                continue
            s = valuation(a - d, ell)[0]
            if 2*s < n:
                flag[(a*d) % modulus] += F(1, 2*ell**s)
    number = Counter()
    good = Counter()
    signed = Counter()
    for a, b, c, d in product(range(modulus), repeat=4):
        u = (a*d - b*c) % modulus
        if u % ell == 0:
            continue
        number[u] += 1
        disc = (a-d)**2 + 4*b*c
        # For ell=2 and a-d even, disc is determined modulo 2^(n+2).
        # For a-d odd and det odd it is 5 mod 8. We only test n >= 3.
        if not disc or valuation(disc, ell)[0] >= n or not split(disc, ell):
            continue
        good[u] += 1
        if ell == 2:
            perm = [(a*x+b*y) % 2 + 2*((c*x+d*y) % 2)
                    for x, y in ((1, 0), (0, 1), (1, 1))]
            inv = sum(perm[i] > perm[j] for j in range(3) for i in range(j))
            signed[u] += (-1)**inv
    assert len(number) == len(units)
    for u in units:
        assert F(good[u], number[u]) == flag[u]/len(units)
        assert signed[u] == 0
    j = (n-1)//2
    p = F(1, 2)*(1-F(ell, ell**2-1))
    tail = F(1, 2*ell**(2*j)*(ell**2-1))
    assert F(sum(good.values()), sum(number.values())) == p - tail
    print(f"GL2 mod {modulus}: {sum(number.values())} matrices, "
          f"{sum(good.values())} split with v(disc) < {n}, "
          f"probability {p-tail} + tail {tail} = {p}")


def line_test(ell, n):
    """Independently list every projective line, in the two disjoint charts."""
    m = ell**n
    lines = [(1, t) for t in range(m)] + [(t, 1) for t in range(0, m, ell)]
    count = 0
    for a, b, c, d in product(range(m), repeat=4):
        if (a*d-b*c) % ell == 0:
            continue
        total = F(0)
        for x, y in lines:
            vx, vy = a*x+b*y, c*x+d*y
            if (vx*y-vy*x) % m:
                continue
            eigen = vx if x == 1 else vy
            diff = (2*eigen-a-d) % m
            if diff:
                s = valuation(diff, ell)[0]
                if 2*s < n:
                    total += F(1, ell**s)
        disc = (a-d)**2 + 4*b*c
        yes = bool(disc and valuation(disc, ell)[0] < n and split(disc, ell))
        assert total == 2*yes, (ell, n, a, b, c, d, total)
        count += 1
    print(f"All invariant lines: {count} matrices mod {m}, {len(lines)} lines each")


def primes(limit):
    sieve = bytearray(b'\1')*(limit+1)
    sieve[0:2] = b'\0\0'
    for i in range(2, isqrt(limit)+1):
        if sieve[i]:
            sieve[i*i::i] = b'\0'*((limit-i*i)//i+1)
    return [i for i, val in enumerate(sieve) if val]


def traces(limit):
    """Count points of y^2+y=x^3-x, with a second count for small primes."""
    assert 37 <= limit <= 1_000_000
    x = np.arange(limit+1, dtype=np.int64)
    disc = 1 + 4*(x*x*x-x)
    square = x*x
    for p in primes(limit):
        if p == 37:
            continue
        if p == 2:
            a = -2
        else:
            sym = np.full(p, -1, dtype=np.int8)
            sym[0] = 0
            sym[square[1:(p+1)//2] % p] = 1
            a = -int(sym[disc[:p] % p].sum())
        if p < 400:
            alt = p - sum((j*j+j-i**3+i) % p == 0
                          for i in range(p) for j in range(p))
            assert a == alt
        assert a*a < 4*p
        yield p, a


def qmul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def star(x):
    a, b, c, d = x
    return a, -b, -c, -d


def scalar(x):
    return x, 0, 0, 0


def matrices(p, a, r, x, y, z):
    """Entries are doubled. Check the matrix in the Hurwitz order."""
    m = [[(a, x, y, z), scalar(r)], [scalar(-r), (a, -x, -y, -z)]]
    for i, j in product(range(2), repeat=2):
        assert len({t % 2 for t in m[i][j]}) == 1
        b = add(m[i][j], star(m[j][i]))
        n = add(qmul(m[i][0], star(m[j][0])), qmul(m[i][1], star(m[j][1])))
        assert b == scalar(2*a if i == j else 0)
        assert n == scalar(4*p if i == j else 0)
    if not r:
        u = m[0][0]
        assert add(u, star(u)) == scalar(2*a)
        assert qmul(u, star(u)) == scalar(4*p)


def two_squares(bound):
    table = {}
    for i in range(isqrt(bound)+1):
        for j in range(min(i, isqrt(bound-i*i))+1):
            table[i*i+j*j] = (i, j)
    return table


def three_squares(d, table):
    for i in range(isqrt(d)+1):
        if d-i*i in table:
            return (i, *table[d-i*i])
    return None


def witnesses(limit):
    # For odd trace and p=2 the fourth coordinate may require reordering.
    table = two_squares(4*limit)
    count, three = 0, 0
    for p in primes(limit):
        for a in range(-isqrt(4*p), isqrt(4*p)+1):
            d = 4*p-a*a
            if d <= 0:
                continue
            triple = three_squares(d, table)
            assert (triple is None) == split(-d, 2)
            if triple is not None:
                matrices(p, a, 0, *triple)
                three += 1
            else:
                v, odd = valuation(d, 2)
                assert v % 2 == 0 and odd % 8 == 7
                r = 2**(v//2)
                row = [r, *three_squares(d-r*r, table)]
                k = next(i for i, value in enumerate(row) if value % 2 == 0)
                row[0], row[k] = row[k], row[0]
                matrices(p, a, *row)
            count += 1
    print(f"Hasse range up to {limit}: {count} integral 2 by 2 lifts, "
          f"{three} scalar lifts with the specified polynomial")


def sample(limit):
    table = two_squares(4*limit)
    counts = Counter()
    rows = Counter()
    both = Counter()
    field_example = {}
    for p, a in traces(limit):
        d = 4*p-a*a
        if p in (2, 3, 5):
            assert a == {2: -2, 3: -3, 5: -2}[p]
        triple = three_squares(d, table)
        assert (triple is None) == split(-d, 2)
        if triple is not None:
            matrices(p, a, 0, *triple)
        else:
            v, odd = valuation(d, 2)
            assert v % 2 == 0 and odd % 8 == 7
            r = 2**(v//2)
            matrices(p, a, r, *three_squares(d-r*r, table))
        if a:
            field_example.setdefault(triple is not None, (p, a, d))
        if p <= 3:
            continue
        n2, n3, n37 = (not split(-d, ell) for ell in (2, 3, 37))
        counts['total'] += 1
        counts['N2'] += n2
        counts['N3'] += n3
        counts['N37'] += n37
        counts['N2 and N3'] += n2 and n3
        counts['N2 or N3'] += n2 or n3
        counts['N2 and N37'] += n2 and n37
        counts['a=0'] += a == 0
        rows[p % 8] += 1
        both[p % 8] += n2
    print(f"E 37.a1: p <= {limit}, except 2,3,37", dict(counts))
    print("N2 by p mod 8:", {k: (both[k], rows[k]) for k in sorted(rows)})
    print("first nonzero trace examples (p,a,4p-a^2)", field_example)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ap = ArgumentParser()
    ap.add_argument("--limit", type=int, default=100000)
    args = ap.parse_args()
    for pair in ((2, 4), (3, 2)):
        line_test(*pair)
    for pair in ((2, 5), (3, 3), (5, 2), (7, 2)):
        finite_test(*pair)
    witnesses(3000)
    sample(args.limit)
