"""Finite tests of the loop and descent constructions (standard library).

The interval test is exact. It uses an enclosing pair of rationals for
2**(1/d); it is not a replacement for the infinite separation lemma.
"""
from itertools import product, permutations
from fractions import Fraction as Q
from collections import Counter


def root_bracket(d):
    D = 10**24
    lo, hi = D, 2*D
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**d <= 2*D**d:
            lo = mid
        else:
            hi = mid
    assert lo**d <= 2*D**d < hi**d
    return Q(lo, D), Q(hi, D)


def intervals(d, n):
    lo, hi = root_bracket(d)
    lower = [1/(j+hi) for j in range(1, n+1)]
    upper = [1/(j+lo) for j in range(1, n+1)]
    # Finite uniform half-width for this box only.
    eps = Q(1, 10**16)
    checked = 0
    for r in product(range(n), repeat=d):
        if len(set(r)) == 1:
            continue
        a = sum(lower[i] for i in r[:-1])-(d-1)*upper[r[-1]]
        b = sum(upper[i] for i in r[:-1])-(d-1)*lower[r[-1]]
        assert a > d*eps or b < -d*eps, (d, r)
        checked += 1
    return checked


def phases():
    # t1 is solved by the return equation. All corrections are checked
    # before passing to complex exponentials, by integer arithmetic.
    count = 0
    for d in (2, 3, 4):
        for pre in product(range(-2, 3), repeat=d-1):
            k = pre + (-sum(pre),)
            for t in product(range(-1, 2), repeat=d):
                z = tuple(3*i-5 for i in range(d))
                y = tuple(z[i] + sum(t[i+1:]) for i in range(d))
                phase = sum(t[i]*sum(k[:i]) for i in range(d))
                assert sum(k[i]*(y[i]-z[i]) for i in range(d)) == phase
                count += 1
    return count


def mul(a, b):
    return tuple(a[i] for i in b)


def inverse(a):
    return tuple(a.index(i) for i in range(3))


def sheets():
    # F=Q(zeta_3), E=Q(cuberoot(2),zeta_3). For p=7 the two components
    # have return labels c and c^-1. A return with label c selects one.
    assert {x**3 % 7 for x in range(7)} == {0, 1, 6}
    assert [x for x in range(7) if (x*x+x+1) % 7 == 0] == [2, 4]
    c, e = (1, 2, 0), (0, 1, 2)
    G = list(permutations(e))
    even = {e, c, mul(c, c)}
    labels = Counter()
    for g in G:
        tag = mul(mul(g, c), inverse(g))
        labels[g not in even, tag] += 1
    assert labels == {(False, c): 3, (True, inverse(c)): 3}
    assert sum(x for (_, g), x in labels.items() if g == c) == 3
    # A common root at infinity is not two independent uniform roots.
    centered = [[Q(int(i == j), 2) - Q(1, 4) for i in range(2)] for j in range(2)]
    assert all(sum(row) == 0 for row in centered) and centered[0][0] == Q(1, 4)
    return len(labels)


def jump_counts():
    # Enumerate positive costs summing to d. A root group of cost x has
    # x independent frequencies; a high vertex of cost x has x+1.
    count = 0
    for d in range(4, 13):
        for mask in range(1 << (d-1)):
            s = [0] + [j for j in range(1, d) if mask >> (j-1) & 1] + [d]
            costs = [b-a for a, b in zip(s, s[1:])]
            if len(costs) >= 4:
                assert max(costs)+1 <= d-2
                count += 1
    return count


if __name__ == "__main__":
    total = sum(intervals(d, 7) for d in range(2, 6))
    print("OK:", total, "interval boxes,", phases(), "phase identities,",
          sheets(), "return labels,", jump_counts(), "cost partitions")
