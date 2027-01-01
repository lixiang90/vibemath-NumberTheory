"""Cubic fivefold from five plane points. Exact linear algebra and point counts.

Polynomials on the plane are stored in z=1 coordinates and homogenized
to the indicated degree. No elliptic-curve group operations are needed.
"""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product
from math import gcd, lcm


def primitive(v):
    n = lcm(*(x.denominator for x in v))
    u = [int(x*n) for x in v]
    d = gcd(*u)
    return tuple(x//d for x in u)


def kernel(rows):
    a = [list(map(Q,r)) for r in rows]
    n = len(a[0])
    pivots = []
    for j in range(n):
        k = len(pivots)
        i = next((i for i in range(k,len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[k], a[i] = a[i], a[k]
        a[k] = [x/a[k][j] for x in a[k]]
        for b in range(len(a)):
            if b != k and a[b][j]:
                a[b] = [x-a[b][j]*y for x,y in zip(a[b],a[k])]
        pivots.append(j)
    for j in sorted(set(range(n))-set(pivots)):
        v = [Q(int(i==j)) for i in range(n)]
        for k,i in enumerate(pivots):
            v[i] = -a[k][j]
        z = primitive(v)
        assert all(sum(x*y for x,y in zip(z,r))==0 for r in rows)
        yield z


def print_poly(v,names):
    return " ".join(f"{x:+d}*{m}" for x,m in zip(v,names) if x)


def derive():
    pts = [(-1,-1),(-1,1),(0,-1),(0,1),(3,5)]
    assert all(y*y == x**3-x+1 for x,y in pts)
    def det(a,b,c):
        return (b[0]-a[0])*(c[1]-a[1])-(c[0]-a[0])*(b[1]-a[1])

    assert all(det(a,b,c) for a,b,c in combinations(pts,3))
    # Make x^3 the free coordinate defining the elliptic cubic.
    mon = [(i,d-i) for d in range(4) for i in range(d+1)]
    cubics = list(kernel([[x**i*y**j for i,j in mon] for x,y in pts]))
    eq = {(3,0):1,(0,2):-1,(1,0):-1,(0,0):1}
    E = tuple(eq.get(u,0) for u in mon)
    assert len(cubics)==5
    cubics = [a for a in cubics if not a[mon.index((3,0))]] + [E]
    assert len(cubics)==5 and len(list(kernel(cubics)))==5
    pairs = list(combinations_with_replacement(range(5),2))
    rows = {(i,j):[0]*15 for i in range(7) for j in range(7-i)}
    for k,(a,b) in enumerate(pairs):
        for (i,j),c in zip(mon,cubics[a]):
            for (h,l),d in zip(mon,cubics[b]):
                rows[i+h,j+l][k] += c*d
    quads = list(kernel(list(rows.values())))
    assert len(quads)==2
    for j,v in enumerate(cubics):
        print("s"+str(j), print_poly(v,[f"x^{i}y^{h}" for i,h in mon]))
    for j,v in enumerate(quads):
        print("q"+str(j), print_poly(v,["s"+str(a)+"s"+str(b) for a,b in pairs]))
    for p in [5,7,11,13,17,19]:
        if not all(det(a,b,c)%p for a,b,c in combinations(pts,3)):
            continue
        assert (4*(-1)**3+27)%p
        epts = 1+sum((y*y-x**3+x-1)%p==0 for x,y in product(range(p),repeat=2))
        def val(q,z):
            return sum(c*z[i]*z[j] for c,(i,j) in zip(q,pairs))%p
        def grad(q,z):
            r = [0]*5
            for c,(i,j) in zip(q,pairs):
                r[i] += c*z[j]
                r[j] += c*z[i]
            return r[:4]
        count = 0
        for xy in product(range(p),repeat=4):
            z = xy+(1,)
            if any(val(q,z) for q in quads):
                continue
            a,b = (grad(q,z) for q in quads)
            assert any((a[i]*b[j]-a[j]*b[i])%p for i,j in combinations(range(4),2))
            count += 1
        assert count == p*p+6*p+1-epts, (p,count,epts)
        print(f"p={p} #E={epts} #T={count} #Y={p*(p**4-count)}")


def offsets():
    n = 0
    for d0,t0,c0 in product(range(13),range(-12,13),range(8)):
        u = max(1,d0-t0,2*t0-d0)
        d,t = 3*u,2*u
        h0,g0 = d-t-d0+t0,2*t-d-2*t0+d0
        assert min(h0,g0) >= 0 and (d0+2*h0+g0,t0+h0+g0)==(d,t)
        for m in range(max(u+1,c0+1),max(u+1,c0+1)+12):
            g,c = m-u-1,2*m-u+1
            assert g>=0 and c>=c0+g+1
            assert (d+g+2*c-1,t+g+c)==(5*m,3*m)
            n += 1
    print(f"dimension/twist checks={n} (c0 is the post-normalization codimension)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("keep assertions enabled")
    offsets()
    derive()
