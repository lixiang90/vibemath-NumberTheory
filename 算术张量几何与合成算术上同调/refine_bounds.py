"""Integer enclosures for the refinement and marked-sieve notes. Python 3.10+."""
from array import array
from fractions import Fraction as Q

N, S = 10000, 10**12


def ceiling(x, y):
    return (x+y-1)//y


def bounds(index=6*N):
    # Bounds for S*b_j(v) at v=index/N,10 and b_3 at mesh points.
    lo = array("q", [0])*N+array("q", [S])*(9*N+1)
    hi = lo[:]
    a, b, c, d = [0, 1], [0, 1], [0, 1], [0, 1]
    for j in range(2, 10):
        left, right = array("q", [0])*(10*N+1), array("q", [0])*(10*N+1)
        for i in range(j*N+1, 10*N+1):
            left[i] = left[i-1]+lo[i-N-1]//(i-N)
            right[i] = right[i-1]+ceiling(hi[i-N], i-1-N)
        lo, hi = left, right
        if j == 3:
            b3 = hi
        a.append(Q(lo[index], S))
        b.append(Q(hi[index], S))
        c.append(Q(lo[10*N], S))
        d.append(Q(hi[10*N], S))
    return a, b, c, d, b3



def log_ratio(p, q, upper):
    # log(p/q) for 1 <= p/q <= 4, via 2*atanh. Integer scale S.
    assert 0 < q <= p <= 4*q
    x, y = p-q, p+q

    def rnd(a, b):
        return ceiling(a, b) if upper else a//b

    v, s = rnd(S*x, y), 0
    for r in range(1, 65, 2):
        s += rnd(v, r)
        v = rnd(v*x*x, y*y)
    return 2*s+(ceiling(2*v*y*y, 65*(y*y-x*x)) if upper else 0)


def gap_and_split(b3):
    D = 30000
    p2 = Q(log_ratio(2, 1, False), S)
    # Piecewise bound via 1/(x(1-x)) at the right of each slice
    p3 = Q(sum(log_ratio(2*i, D-2*i, False)*D//((i+1)*(D-i-1))
               for i in range(D//4, D//3)), S)

    def y_gap(r):
        return Q(sum(ceiling(log_ratio(D-(1+r)*i, r*i, True)*D, i*(D-i))
                     for i in range(D//10, ceiling(D, 2*r+1))), S)

    z_gap = Q(sum(ceiling(log_ratio((D-3*i)*(D-2*i), 2*D*i, True)*D, i*(D-i))
                  for i in range(D//10, D//6)), S)
    cross = Q(1, 72)
    assert 0 < p2 < p2+p3 < 1 and y_gap(2)+z_gap > y_gap(4)+cross
    loss3 = (1-p2-p3)*(y_gap(2)+z_gap)+(p2+p3)*(y_gap(4)+cross)
    gap4 = Q(sum(ceiling(b3[ceiling((D-i)*N, 2*i)]*D, i*(D-i))
                 for i in range(D//10, ceiling(D, 7))), S)
    last4 = Q(1500, 36*30**3)
    loss4 = (1-p2)*(gap4+last4)
    print("p2 p3 lower", *(int(x*10**6) for x in (p2, p3)))
    print("gaps upper", *(ceiling(x.numerator*10**6, x.denominator)
                           for x in (y_gap(2), z_gap, y_gap(4), cross, gap4, last4)))
    print("loss upper", *(ceiling(x.numerator*10**6, x.denominator)
                           for x in (loss3, loss4)))
    return loss3, loss4


def verify():
    a, b, c, d, b3 = bounds()
    l3, l4 = gap_and_split(b3)
    W3, W4 = c[3]-l3, c[4]-l4
    S34 = d[3]*d[4]
    cost = (2+6*6+10*24)*(6+10*24)
    print("weight lower", int(W3*10**6), int(W4*10**6))
    print("coefficient lower", int(2*W3*W4/S34*10**6), "cost", cost)
    assert W3 > Q(15336,10000) and W4 > Q(58988,100000)
    assert cost == 68388 and 2*W3*W4 > Q(176,100)*S34
    assert 2*W4 > Q(195,100)*d[4]
    assert (2*W4-Q(19,10)*d[4])/246 > Q(14,100000)
    for cap, target in ((Q(3,2),3900000), (Q(83,50),1500000), (Q(7,4),150000)):
        x = (2*W3*W4-cap*S34)/cost
        assert x*10**12 > target
        print("cap", cap, "P lower in trillionths", int(x*10**12))
    models(60000, a,b,c,d, (248,249,1842,1844), (950,951,1906,1908))
    models(77500, *bounds(77500)[:4], None, (1638,1640,1967,1969))
    models(90000, *bounds(90000)[:4], (1474,1476,1952,1954), None)


def models(index, a, b, c, d, As, Bs):
    ql, qu = 2*a[4]/d[4], 2*b[4]/c[4]
    al, au = sum(c[2:6]), sum(d[2:6])
    dl, du = c[2]-d[3]+c[4]-d[5], d[2]-c[3]+d[4]-c[5]
    yl = dl+2*(-b[2]+a[3]-b[4]+a[5])
    yu = du+2*(-a[2]+b[3]-a[4]+b[5])
    assert 0 < dl <= du and yl <= yu < 0
    zl = 2*(al**2+du*yl+dl**2*ql)/(au**2+du**2)
    zu = 2*(au**2+dl*yu+du**2*qu)/(al**2+dl**2)
    l = -(du+(-a[2]+b[3]-a[4]+b[5]))
    u = -(dl+(-b[2]+a[3]-b[4]+a[5]))
    ql2, qu2 = 2*(1-(1-a[3]/d[3])*(1-a[4]/d[4])), 2*(1-(1-b[3]/c[3])*(1-b[4]/c[4]))
    zlo = 2*(al**2-du**2+2*l*l+dl**2*ql2)/(au**2+du**2)
    zhi = 2*(au**2-dl**2+2*u*u+du**2*qu2)/(al**2+dl**2)
    assert 0 < l <= u and b[3] < c[3] and b[4] < c[4]
    for label, v, interval in (("A", (ql, qu, zl, zu), As), ("B", (ql2, qu2, zlo, zhi), Bs)):
        if interval is None:
            continue
        i, j, k, m = interval
        assert i < v[0]*1000 <= v[1]*1000 < j
        assert k < v[2]*1000 <= v[3]*1000 < m
        print(label, "level", Q(index-N,10*N), "q34 and Z per million",
              *(int(y*10**6) if r % 2 == 0 else ceiling(y.numerator*10**6, y.denominator)
                for r, y in enumerate(v)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    verify()
