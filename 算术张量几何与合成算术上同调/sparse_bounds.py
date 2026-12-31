"""One-sided integer certificates for the 4 by 4 criterion. Python 3.10+."""
from array import array
from fractions import Fraction as Q
from collections import Counter

N, S = 10000, 10**12


def ceiling(x, y):
    return (x+y-1)//y


def bounds():
    # Bounds for S*b_j(v) at v=5,10. Only two consecutive rows needed.
    lo = array("q", [0])*N+array("q", [S])*(9*N+1)
    hi = lo[:]
    a, b, c, d = [0, 1], [0, 1], [0, 1], [0, 1]
    for j in range(2, 10):
        left, right = array("q", [0])*(10*N+1), array("q", [0])*(10*N+1)
        for i in range(j*N+1, 10*N+1):
            left[i] = left[i-1]+lo[i-N-1]//(i-N)
            right[i] = right[i-1]+ceiling(hi[i-N], i-1-N)
        lo, hi = left, right
        a.append(Q(lo[5*N], S))
        b.append(Q(hi[5*N], S))
        c.append(Q(lo[10*N], S))
        d.append(Q(hi[10*N], S))
    return a, b, c, d


def edges(v):
    # A weight on an edge (u,w) contributes once at each of its two vertices.
    t = {4: v[5], 3: v[4]-v[5], 2: v[3]-v[4]+v[5]}
    d = v[2]-t[2]
    e = Counter()
    for k in range(2, 6):
        for l in range(2, 5):
            e[(k, l), (k, l+1)] += v[k]*t[l]
    for k in range(2, 5):
        e[(k, 2), (k+1, 2)] += d*t[k]
    e[(3, 2), (3, 3)] -= d*d
    e[(2, 2), (3, 2)] += d*d
    e[(3, 3), (3, 4)] += d*d
    return e, d


def demo(v):
    e, d = edges(v)
    assert len(e) == 15 and min(e.values()) > 0
    sums = Counter()
    for (u, w), a in e.items():
        sums[u] += a
        sums[w] += a
    for k in range(2, 6):
        for l in range(2, 6):
            assert sums[k, l] == v[k]*v[l]+d*d*((k, l) == (3, 4))
    w = Q(99, 50)
    for cap in (Q(0), Q(3, 2), Q(33, 20), w):
        q = {p: (cap if sum(p) % 2 else w-cap) for p in sums}
        assert all(q[u]+q[t] == w for u, t in e)
        mass = sum(v[k]*v[l]*q[k, l] for k, l in sums)
        assert mass == w*sum(e.values())-cap*d*d
    print("edges", len(e), "incidences", len(sums), "equality cases", 4)


def verify():
    a, b, c, d = bounds()
    for j in range(2, 6):
        print("b", j, "times", S, int(c[j]*S), int(d[j]*S))
    sl, su = sum(c[2:6]), sum(d[2:6])
    dl, du = c[2]-d[3]+c[4]-d[5], d[2]-c[3]+d[4]-c[5]
    assert dl > 0 and c[4] > d[5] and c[3] > d[4] and c[5] > 0
    assert c[3]*(c[3]-d[4]+c[5]) > du**2
    F, f = 4*(1+b[3]), 4*(a[2]+a[4])
    tail = sum(d[6:])
    G = F*su-f+4*tail
    lower = f*sl-F*(1+tail)
    assert sl > Q(46065, 10000) and su < Q(46071, 10000)
    assert Q(9924, 10000) < dl <= du < Q(9929, 10000)
    assert G < Q(20339, 1000) and lower > Q(20149, 1000)
    assert 2*lower > Q(1814, 1000)*(su**2+du**2)
    print("cost lower", int(lower*S))
    print("weighted neighbor average lower per million", int(2*lower*10**6/(su**2+du**2)))
    print("sum lower, upper", int(sl*S), int(su*S))
    print("alternating lower, upper", int(dl*S), int(du*S))
    print("F upper, f lower, cost upper", int(F*S), int(f*S), ceiling(G.numerator*S, G.denominator))
    for cap, target in ((Q(3, 2), 166), (Q(33, 20), 18), (Q(83, 50), 8)):
        margin = Q(99, 100)*sl**2 + (Q(99, 100)-cap)*du**2-G
        assert margin*1000 > target
        print("cap", cap, "margin per million", int(margin*10**6))
    demo(c)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    verify()
