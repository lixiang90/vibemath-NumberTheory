"""Exact motion, orbit, change-of-level and single-prime inversion checks.

Use the discrete group Z x S3 with R(t)=2^t and twisted finite time circles.
No use of the continuum probability formula to generate the forward data.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial, prod
from random import Random

from verify_places import group, mul, inv

ONE = (0, 0)
sigma = 1  # a transposition
parity = tuple(sum(g[i] > g[j] for i in range(3) for j in range(i+1,3)) % 2
               for g in group)


def add(out, k, v):
    out[k] = out.get(k, 0) + v
    if not out[k]:
        del out[k]


def R(t):
    return Q(2) ** t


def times(a, b):
    return a[0] + b[0], mul[a[1]][b[1]]


def inverse(a):
    return -a[0], inv[a[1]]


def flip(P):
    return {inverse(a): v * R(a[0]) for a, v in P.items()}


@cache
def action(L, a, x):
    """Reduce (a*x) modulo right multiples of (L,sigma)."""
    t, g = times(a, x)
    q, u = divmod(t, L)
    return u, mul[g][sigma if q % 2 else 0]


def circle(L, n):
    return tuple(product(range(L), range(n)))


def closure(L, edges, n=6):
    # Counting coefficients.  Each term uses x_0 as cut point.
    X = circle(L, n)
    answer = {}
    for path in product(*(e.items() for e in edges)):
        h, values = zip(*path)
        t = sum(v[0] for v in h)
        if t % L:
            continue
        # All input weights are masses. The solved edge contributes its
        # density relative to normalized Haar, hence the factor |G|.
        mass = prod(values) * n * Q(-3 if t == 0 else R(min(0, t)), len(X))
        for root in X:
            x = root
            word = []
            for g in reversed(h):
                x = action(L, g, x)
                word.append(x)
            if x == root:
                add(answer, tuple(reversed(word)), mass)
    return answer


def lift_kernel(P):
    return {(t, g): val / Q(3) for (t, k), val in P.items()
            for g in range(6) if parity[g] == k}


def check_loops():
    rng = Random(71827)
    samples = lifts = 0
    for m in range(2, 7):
        for total in (-10, -5, 0, 5, 10):
            for rep in range(7):
                t = [rng.randrange(-4,5) for _ in range(m-1)]
                t.append(total-sum(t))
                # Ensure a return for at least one root and add unrelated labels.
                x = [rng.randrange(6) for _ in range(m)]
                h = [mul[x[i]][inv[x[i+1]]] for i in range(m-1)]
                h.append(mul[mul[x[-1]][sigma if total//5 % 2 else 0]][inv[x[0]]])
                edges = []
                for s, k in zip(t, h):
                    item = {(s, k): Q(2)}
                    item[(s+1, rng.randrange(6))] = Q(rng.choice([-1,1,3]))
                    edges.append(item)
                orig = closure(5, edges)
                assert orig
                rot = closure(5, edges[1:]+edges[:1])
                rev = closure(5, [flip(p) for p in reversed(edges)])
                assert rot == {a[1:]+a[:1]: v for a,v in orig.items()}
                assert rev == {a[:1]+tuple(reversed(a[1:])): v for a,v in orig.items()}
                samples += 1

                if rep == 0 and m <= 4:
                    low = [{(s, parity[k]): Q(1)} for s, k in zip(t,h)]
                    low_measure = closure(5, low, 2)
                    high = closure(5, [lift_kernel(p) for p in low])
                    assert high and len(high) == len(low_measure)*3**m
                    for key, val in high.items():
                        base = tuple((s, parity[k]) for s,k in key)
                        assert val * 3**m == low_measure[base]
                    lifts += 1
    print("Anchored S3 loops with rotation and reversal", samples,
          "independent fibre lifts", lifts)


def triple():
    """Each raw slot has zero unweighted mass but their diagonal average is nonzero."""
    raw = [((0,0),(1,1)), ((0,0),(1,2)), ((0,0),(1,3))]
    f = {}
    for j in product(range(2), repeat=3):
        z = [p[k] for p,k in zip(raw,j)]
        h = tuple(times(v,inverse(z[0])) for v in z)
        add(f, h, (-1)**sum(j) * R(z[0][0]))
    assert f
    for i,j in [(0,1), (0,2), (1,2)]:
        marginal = {}
        for h,v in f.items():
            add(marginal, times(h[i], inverse(h[j])), R(h[j][0])*v)
        assert not marginal
    return f


def anchor_all(L, h, X):
    """Sum the outputs from all roots, using independent root formulas."""
    ans = {}
    for hj in h:
        relative = [times(v, inverse(hj)) for v in h]
        for x in X:
            a = tuple(action(L,z,x) for z in relative)
            add(ans, a, R(hj[0]) / len(X))
    return ans


def dist(L, x, y):
    d = (x[0] - y[0]) % L
    return min(d, L-d)


@cache
def recover_h(L, T, x, y):
    candidates = [z for z in product(range(-T,T+1),range(6))
                  if action(L,z,x) == y]
    assert len(candidates) == 1
    return candidates[0]


def invert_measure(L, T, measure, part):
    b = len(part)
    # Independent samples on a discrete circle have integer gaps > 3T.
    eta = Q(factorial(b-1)*comb(L-3*b*T-1,b-1), L**(b-1))
    result = {}
    restricted_norm = 0
    for x, val in measure.items():
        if any(dist(L, x[u], x[v]) > T for block in part for u in block for v in block):
            continue
        roots = [x[B[0]] for B in part]
        if any(dist(L, a, d) <= 3*T for k,a in enumerate(roots) for d in roots[k+1:]):
            continue
        h = tuple(tuple(recover_h(L,T,x[B[0]],x[i]) for i in B) for B in part)
        weight = prod(sum(R(a[0]) for a in hs) for hs in h)
        add(result, h, val / (eta * weight))
        restricted_norm += abs(val)
    return result, restricted_norm


def check_recovery():
    T = 1
    partitions = [((0,1,2),(3,)), ((0,2,3),(1,)), ((0,1),(2,3))]
    tri = triple()
    forms = [{(h,(ONE,)): (i+1)*s for h,s in tri.items()} for i in range(2)]
    forms.append({((ONE,(1,2)),(ONE,(-1,3))): Q(-2),
                  ((ONE,(0,1)),(ONE,(0,0))): Q(4)})
    norm = sum(abs(v) * prod(sum(R(g[0]) for g in h) for h in hs)
               for f in forms for hs,v in f.items())
    for L in (8,11,15):
        X = circle(L,6)
        observed = {}
        for part, f in zip(partitions, forms):
            for h, v in f.items():
                a0 = anchor_all(L,h[0],X)
                a1 = anchor_all(L,h[1],X)
                for (x,w0),(y,w1) in product(a0.items(),a1.items()):
                    row = [None]*4
                    for i,p in zip(part[0]+part[1], x+y):
                        row[i] = p
                    add(observed,tuple(row),v*w0*w1)
        t = 0
        for part,f in zip(partitions, forms):
            answer, restricted = invert_measure(L,T,observed,part)
            assert f == answer
            t += restricted
        eta = Q(L-6*T-1,L)
        tv = sum(map(abs,observed.values()))
        assert t == eta * norm and t <= tv <= norm
        print(f"Circle L={L} atoms={len(observed)} recovered={len(forms)}",
              f"restrictedTV={t} TV={tv} norm={norm}")


def shift_points(L, row, U):
    return tuple(action(L,(1,0),x) if i in U else x for i,x in enumerate(row))


def differences_inverse(L,T,measure,part,cuts):
    """Separate the desired partition on a twisted circle, then invert on Z."""
    radius = T+len(cuts)
    assert 2*radius < L
    result = measure.copy()
    for U in cuts:
        for x,v in list(result.items()):
            add(result,shift_points(L,x,U),-v)
    # Decode only after cancelling all other components.
    f = {}
    for x,v in result.items():
        h = tuple(tuple(recover_h(L,radius,x[B[0]],x[i]) for i in B) for B in part)
        add(f,h,v)
    for U in reversed(cuts):
        target = {}
        direction = tuple(tuple(int(i in U)-int(B[0] in U) for i in B) for B in part)
        assert any(any(row) for row in direction)
        for h,v in f.items():
            for k in range(2*radius+1):
                y = tuple(tuple((t+k*u,g) for (t,g),u in zip(row,d))
                          for row,d in zip(h,direction))
                if any(abs(t)>radius for row in y for t,g in row):
                    break
                add(target,y,v)
        f = target
    return {h:v/prod(sum(R(t) for t,g in row) for row in h) for h,v in f.items()}


def check_differences():
    # Here 2T < L < 3bT. No pair of times can be more than 3T apart.
    T,L = 3,11
    X = circle(L,6)
    parts = [((0,1,2),(3,)), ((0,2,3),(1,)), ((0,1),(2,3))]
    cuts = [[{1},{0,1}], [{3},{0,1}], [{3},{1}]]
    tri = {tuple((T*t,g) for t,g in h):v for h,v in triple().items()}
    forms = [{(h,(ONE,)): (i+1)*v for h,v in tri.items()} for i in range(2)]
    forms.append({((ONE,(3,2)),(ONE,(-3,3))): Q(-2),
                  ((ONE,(-3,1)),(ONE,(3,5))): Q(4)})
    obs = {}
    for part,f in zip(parts,forms):
        for h,v in f.items():
            blocks = [anchor_all(L,row,X) for row in h]
            for (x,u),(y,w) in product(*(B.items() for B in blocks)):
                row = [None]*4
                for i,z in zip(part[0]+part[1], x+y):
                    row[i] = z
                add(obs,tuple(row),u*w*v)
    for part,f,us in zip(parts,forms,cuts):
        assert differences_inverse(L,T,obs,part,us) == f
    print("Overlapping partitions at T=3, L=11:",len(obs),"atoms,",len(forms),"exact inversions")
    # Finite analogue of the two-pair instability, with inclusive endpoints.
    for T in range(1,5):
        for L in range(2*T+1,2*T+7):
            gaps = [int(min(t,L-t)<=T) for t in range(L)]
            mass = sum(abs(x-y) for x,y in product(gaps,repeat=2))
            assert Q(mass,sum(gaps)*L) == 2*(1-Q(2*T+1,L))
    print("Two-pair variation identity: 24 tests")


def finite_blind_spot():
    periods = (2,3,5,7,11)
    f = {0: Q(1)}
    for L in periods:
        for scale in (1,R(-L)):
            for s,v in list(f.items()):
                add(f, s+L, -scale*v)
    assert f
    for L in periods:
        for exponent in (0,1):
            out = {}
            for s,v in f.items():
                add(out, s%L, v*R(s*exponent))
            assert not out
    print("Simultaneously invisible to", len(periods), "fixed periods in two orientations")


if __name__ == "__main__":
    check_loops()
    check_recovery()
    check_differences()
    finite_blind_spot()
