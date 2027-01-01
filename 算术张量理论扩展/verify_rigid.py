"""Exact tests of formal cups, caps, loops and motivic series.

Pairing diagrams are evaluated by direct component traversal, with no
spectral formula. A separate calculation compares power traces with a
rational expression in a finite block. All computations are over Q.
"""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import permutations, product
from random import Random


def matchings(indices):
    if not indices:
        yield ()
        return
    i = indices[0]
    for k,j in enumerate(indices[1:],1):
        for m in matchings(indices[1:k]+indices[k+1:]):
            yield ((i,j),)+m


def combine(a,b,na,nb,nc,d):
    graph = defaultdict(list)
    for base,pairs in [(0,a[0]),(na,b[0])]:
        for x,y in pairs:
            graph[x+base].append(y+base)
            graph[y+base].append(x+base)
    outer = {x:x for x in range(na)}
    outer.update({na+nb+i:na+i for i in range(nc)})
    seen, edges = set(), []
    factor = a[1]*b[1]
    for root in graph:
        if root in seen:
            continue
        todo = [root]
        ends = []
        while todo:
            x = todo.pop()
            if x in seen:
                continue
            seen.add(x)
            if x in outer:
                ends.append(outer[x])
            todo.extend(graph[x])
        if ends:
            assert len(ends)==2
            edges.append(tuple(sorted(ends)))
        else:
            factor *= d
    return tuple(sorted(edges)),factor


def brauer():
    n = 0
    for d in (0,1,-3,Q(5,2)):
        assert combine((((0,1),),1),(((0,1),),1),0,2,0,d) == ((),d)
        # Add an identity strand to one side and cancel a cap against a cup.
        x = (((0,1),(2,3)),1)
        y = (((0,3),(1,2)),1)
        assert combine(x,x,1,3,1,d)==(((0,1),),1)
        assert combine(y,y,1,3,1,d)==(((0,1),),1)
        assert combine(x,y,1,3,1,d)==(((0,1),),d)
        for a,b,c,e in product(range(4),repeat=4):
            if (a+b)%2 or (b+c)%2 or (c+e)%2:
                continue
            diagrams = [list(matchings(list(range(m)))) for m in (a+b,b+c,c+e)]
            for i,j,k in product(*diagrams):
                left = combine(combine((i,1),(j,1),a,b,c,d),(k,1),a,c,e,d)
                right = combine((i,1),combine((j,1),(k,1),b,c,e,d),a,b,e,d)
                assert left==right
                n+=1
    print("Brauer associativity",n,"four dimensions and cup-cap identities")


def matmul(A,B):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]


def pmul(a,b,m):
    out = [0]*(m+1)
    for i,x in enumerate(a):
        for j,y in enumerate(b[:m+1-i]):
            out[i+j] += x*y
    return out


def determinant(M):
    n = len(M)
    d = [0]*(n+1)
    for p in permutations(range(n)):
        s = (-1)**sum(u>v for i,u in enumerate(p) for v in p[i+1:])
        summand = [s]
        for i,j in enumerate(p):
            summand = pmul(summand,[int(i==j),-M[i][j]],n)
        d = [x+y for x,y in zip(d,summand)]
    return d


def series():
    # Formal dimension d, odd spectral summand of size n and residual
    # dimension d-2+n. The two contributions cancel on the scalar part.
    rng = Random(8938)
    limit = 12
    count = 0
    for n,d,c in product(range(1,6),(-5,0,2,4,Q(3,2)),(-2,0,1,Q(2,3))):
        A = [[rng.randint(-4,4) for _ in range(n)] for _ in range(n)]
        B = [[x+c*(i==j) for j,x in enumerate(row)] for i,row in enumerate(A)]
        f, t, power = [Q(1)], [Q(0)], [[int(i==j) for j in range(n)] for i in range(n)]
        scalar = [Q(1)]
        residual = Q(d-2+n)
        for k in range(1,limit+1):
            power = matmul(power,B)
            t.append(residual*c**k - sum(power[i][i] for i in range(n)))
            f.append(sum(f[k-i]*t[i] for i in range(1,k+1))/k)
            scalar.append(scalar[-1]*c*(residual+k-1)/k)
        assert f == pmul(determinant(B),scalar,limit)
        count+=1
    print("Power trace vs determinant",count,"series to degree",limit)


if __name__ == "__main__":
    brauer()
    series()
