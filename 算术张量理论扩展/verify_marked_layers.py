"""Finite checks for the two marked radical papers. Python standard library.

A partition of labels models independent continuous variables, repeated
exactly within their blocks. The support test here is symbolic. It does
not replace Lebesgue decomposition or limits by floating point sampling.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import prod
from random import Random

from verify_marked import ONE, R, inverse, times, add


def partitions(n):
    if n == 0:
        yield ()
        return
    for p in partitions(n-1):
        for j in range(max(p, default=-1)+2):
            yield p+(j,)


def relation(p):
    return frozenset((i,j) for i in range(len(p)) for j in range(i)
                     if p[i] == p[j])


def check_bands():
    # gamma_q lies in the product band B_p precisely if q refines p.
    comparisons = 0
    pieces = 0
    for n in range(1,7):
        parts = list(partitions(n))
        rel = [relation(p) for p in parts]
        assert len(set(rel)) == len(rel)
        # Bit masks act on the direct sum of the mutually singular gamma_q.
        P = {p:sum(1 << i for i,q in enumerate(rel) if q <= p) for p in rel}
        for p,q in product(rel,repeat=2):
            assert P[p] & P[q] == P[p & q]
            comparisons += 1
        for i,p in enumerate(rel):
            E = P[p]
            for q in rel:
                if q < p:
                    E &= ~P[q]
            assert E == 1 << i
            pieces += 1
    print("Product-band intersection checks",comparisons,
          "synchronous components",pieces)


def count_grid(d,N):
    # Independent convolution count, without enumerating the zero-sum grid.
    row = Counter({0:1})
    for _ in range(d):
        nxt = Counter()
        for s,c in row.items():
            for x in range(-N,N+1):
                nxt[s+x] += c
        row = nxt
    return row[0]


def grids():
    for d in range(3,7):
        for N in range(1,4):
            direct = sum(sum(word)==0 for word in product(range(-N,N+1), repeat=d))
            assert direct == count_grid(d,N)
    for N in range(1,24):
        assert count_grid(4,N)==(2*N+1)**2+2*sum(i*i for i in range(1,2*N+1))
    assert count_grid(4,8)==3281 and 2*5*17**2==2890
    print("Grid sizes for N=8 and d=4,5,6", [count_grid(d,8) for d in (4,5,6)])


def moment(F, weights):
    return sum(v*R(sum(x[0]*s for x,s in zip(row,weights))) for row,v in F.items())


def glue(F,H):
    # F and H use the removed internal point as their respective roots.
    # Choose the first external point as the new root. Counting measures
    # are used here, including on the group. No probabilities are inserted.
    result = {}
    for (u,x),(v,y) in product(F.items(),H.items()):
        z = inverse(u[0])
        row = tuple(times(g,z) for g in u+v)
        assert row[0] == ONE
        add(result,row,x*y/R(z[0]))
    return result


def random_table(rng,d):
    table = {}
    for _ in range(7):
        row = tuple((rng.randint(-2,2),rng.randrange(6)) for _ in range(d))
        add(table,row,Q(rng.choice([-3,-1,2,4])))
    return table


def moments():
    rng = Random(71031)
    checks = 0
    for d in range(4,9):
        for r in range(2,d-1):
            F,H = random_table(rng,r),random_table(rng,d-r)
            J = glue(F,H)
            for _ in range(25):
                s = [rng.randint(-3,3) for _ in range(d-1)]
                s.append(1-sum(s))
                assert moment(J,s) == moment(F,s[:r])*moment(H,s[r:])
                checks += 1
    print("Weighted S3 tree moment identities",checks)


def test_groups():
    total = 0
    for k in range(1,5):
        for d in product(range(1,4),repeat=k):
            for q in product(*(range(i+1) for i in d)):
                for a in range(sum(d)-sum(q)+1):
                    vertical = sum(d)-a
                    groups = sum(i>0 for i in q) + vertical-sum(q)
                    assert groups+a >= k
                    total += 1
    print("Horizontal and vertical group counts",total)


if __name__ == "__main__":
    check_bands()
    grids()
    moments()
    test_groups()
