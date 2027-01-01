"""Discrete sanity checks of marked-cap recovery and point-difference tests.

Time is integral with R = 4^t. The return weights use artificial periods.
The AP term is supplied independently. These checks exercise the algebra,
not the equidistribution input or limits over rational primes.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import lcm
from random import Random

from verify_places import classes, group, inv, mul


def power(g,n):
    h = 0
    for _ in range(n % 6):
        h = mul[h][g]
    return h


def conjugate(g, h):
    return mul[mul[g][h]][inv[g]]


def law(g, j, inertia=(0,)):
    # Choice of the coset representative is immaterial.
    out = Counter()
    for h,i in product(range(6), inertia):
        out[conjugate(h,mul[i][power(g,j)])] += Q(1,6*len(inertia))
    return out


def convolution(P,Q0):
    f = Counter()
    for ((t,g),a),((s,h),b) in product(P.items(),Q0.items()):
        f[t+s,mul[g][h]] += a*b
    return f


def local(L,g,f,s, inertia=(0,), wild=0):
    value = Q(0)
    for (t,k),c in f.items():
        j,m = divmod(t+s,L)
        if m:
            continue
        if not j:
            weight = (law(g,j,inertia)[k]-int(k == 0))*(1+wild)
        else:
            weight = Q(4)**min(j*L,0)*law(g,j,inertia)[k]
        value += L * c * weight
    return value


def check_recovery():
    rng = Random(745714)
    shift = lcm(6,5,7)
    checks = 0
    ap = [rng.randrange(-5,6) for _ in range(5)]
    scale = Q(-5,7)
    P = {(t,g):Q(rng.randrange(-5,6)) for t in range(-2,3) for g in range(6)}
    recovered = {}
    for k in range(6):
        cap = {(i,k):b for i,b in enumerate((4,-5,1))}
        assert not sum(cap.values()) and not sum(v*4**t for (t,_),v in cap.items())
        f = convolution(P,cap)

        def read(L,g,s):
            return ap[s%5]+scale*Q(2)**(-s)*local(L,g,f,s)

        def clear(L,g,s):
            # Extrapolate on the positive tail at two congruent shifts.
            n = s%5 + 5*L+15
            delta = lcm(shift,6*L)
            alpha = Q(2)**(-delta)
            periodic = (read(L,g,n+delta) - alpha*read(L,g,n))/(1-alpha)
            assert periodic == ap[s%5]
            return Q(2)**s*(read(L,g,s)-periodic)

        for L in (11,13):
            for g in range(6):
                for a,u in product(range(1,7),range(-2,5)):
                    # Shift exactly one copy of the convolution into the slice.
                    x = clear(L,g,a*L-u)/L
                    wanted = scale * sum(m*f[u,h] for h,m in law(g,a).items())
                    assert x == wanted
                    checks += 1
        # Recover c P one time at a time by triangular deconvolution of the cap.
        for u in range(-2,3):
            p = inv[k]
            h = clear(13,0,13-u)/13
            recovered[u,p] = (h + 5*recovered.get((u-1,p),0)
                               - recovered.get((u-2,p),0))/4
    assert recovered == {h:scale*v for h,v in P.items()}
    selected = [g for g in range(6) if all(law(g,a)==law(g,1) for a in range(2,7))]
    assert selected == [0]
    # Read each local functional on isolated times using translated massless caps.
    stats = 0
    for L,g,I,w in [(11,1,(0,),0),(13,3,(0,),0),(17,1,(0,3,4),1)]:
        for j,k in product(range(-3,7),range(6)):
            cap = {(0,k):Q(1), (1,k):Q(-5,4), (2,k):Q(1,4)}
            assert local(L,g,cap,j*L,I,w) == local(L,g,{(0,k):1},j*L,I,w)
            stats += 1
        # Compute b_a in the 2D standard representation and compare Newton coefficients.
        def tr(a):
            return sum((classes[k]-1)*local(L,g,{(0,k):1},a*L,I,w)/L
                       for k in range(6))
        b = [tr(a) for a in range(7)]
        d0 = int(b[6])
        assert -b[0] == (2-d0)*(1+w)
        coeff = [Q(1)]
        for i in range(1,d0+1):
            coeff.append(sum((-1)**(a-1)*coeff[i-a]*b[a]
                             for a in range(1,i+1))/i)
        assert [v*(-1)**i for i,v in enumerate(coeff)] == (
            [1] if len(I)>1 else ([1,0,-1] if g == 1 else [1,1,1]))
    print("Exact AP/slice comparisons", checks, "unknown amplitudes recovered", len(P),
          "zero and nonzero return calibrations", stats)


def projective():
    # Check the actual projection to (W/[x])^2 in small characteristics.
    for p in (3,5,7):
        d = 5
        lines = set()
        for x in product(range(p),repeat=d):
            if not any(x):
                continue
            i = next(i for i,a in enumerate(x) if a)
            if x[i] != 1:
                continue
            remain = [j for j in range(d) if j != i]
            if all((x[j]*(j==k)+x[j]*x[k]) % p == 0 for j,k in product(remain, repeat=2)):
                lines.add(x)
        assert len(lines)==d*(d+1)//2
        assert all(sum(bool(a) for a in x)==1 or
                   (sum(bool(a) for a in x)==2 and not sum(x)%p) for x in lines)
        print(f"Field {p}, {sum(p**i for i in range(d))} projective points,",
              len(lines),"difference lines")


if __name__ == "__main__":
    check_recovery()
    projective()
