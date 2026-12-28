"""Divisor reflection XIV-XVI. Integer bounds by default, optional NumPy trials.
Run: python -B verify_rough.py [--powers 12 15 18 20]
"""

from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as Q
from math import factorial, gcd, log

P = 10**18
N = 24000
MAX = 16
HALF = Q(1, 2)
BFI = Q(4, 7)


def ceildiv(a, b):
    return -(-a//b)


def display(r, up=False):
    scale = 10**8
    f = ceildiv if up else int.__floordiv__
    x = f(r.numerator*scale, r.denominator)
    return ('-' if x < 0 else '') + f'{abs(x)//scale}.{abs(x)%scale:08d}'


@dataclass(frozen=True)
class Bounds:
    lo: Q
    hi: Q

    def __post_init__(self):
        assert self.lo <= self.hi

    def __add__(self, b):
        return Bounds(self.lo+b.lo, self.hi+b.hi)

    def __sub__(self, b):
        return Bounds(self.lo-b.hi, self.hi-b.lo)

    def __mul__(self, b):
        assert self.lo >= 0 and b.lo >= 0
        return Bounds(self.lo*b.lo, self.hi*b.hi)

    def __str__(self):
        return '['+display(self.lo)+', '+display(self.hi, True)+']'


def exact(x):
    return Bounds(Q(x), Q(x))


ZERO, ONE = exact(0), exact(1)


def values_at(points):
    """b_1=1. b_k'(s)=b_{k-1}(s-1)/(s-1) from s=k to MAX.
    Rolling integer arrays contain scaled lower and upper values.
    """
    assert min(points) > 1 and max(points) <= MAX
    out = {x: [ZERO, ONE] for x in points}
    size = N*MAX+1
    lo, hi = [P]*size, [P]*size
    err = ceildiv(P, 2*N**3)
    for k in range(2, MAX+1):
        low, high = [0]*size, [0]*size
        j0 = (k-1)*N
        prev_l, prev_h = lo[j0]//j0, ceildiv(hi[j0], j0)
        s, t = 0, 0
        for j in range(j0+1, size-N):
            l, h = lo[j]//j, ceildiv(hi[j], j)
            s = max(0, s+(l+prev_l)//2-err)
            t += (h+prev_h+1)//2+err
            low[j+N], high[j+N] = s, t
            prev_l, prev_h = l, h
        lo, hi = low, high
        for x in points:
            u = x*N
            i, r = divmod(u.numerator, u.denominator)
            if x <= k:
                v = ZERO
            elif not r:
                v = Bounds(Q(lo[i], P), Q(hi[i], P))
            else:
                frac = u-i
                # |b_k''| <= 2 on this cell.
                e = Q(1, 4*N**2)
                l = (lo[i]*(1-frac)+lo[i+1]*frac)/P
                h = (hi[i]*(1-frac)+hi[i+1]*frac)/P
                v = Bounds(max(Q(0), l-e), h+e)
            out[x].append(v)
    return out


# u, v, k, l, level on the prime row, asserted strict lower bound
CASES = [
    (Q(1000,169), Q(1000,169), 3, 2, HALF, '0.007'),
    (Q(125,22), Q(125,22), 3, 2, BFI, '0.017'),
    (Q(26,3), Q(1000,231), 3, 2, HALF, '0.027'),
    (Q(26,3), Q(4), 3, 2, BFI, '0.025'),
    (Q(8), Q(8), 4, 4, HALF, '10.50'),
    (Q(17,2), Q(29,4), 4, 4, HALF, '9.97'),
    (Q(17,2), Q(13,2), 4, 4, BFI, '8.50'),
    (Q(10), Q(10), 6, 6, HALF, '20'),
    (Q(12), Q(12), 8, 8, HALF, '31'),
    (Q(16), Q(16), 10, 10, HALF, '62'),
]


def certify():
    args = {x for u, v, k, l, d, c in CASES for x in (u, v, u/2, v/2, v*d)}
    b = values_at(args)

    def part(x, lo, hi=MAX):
        return sum(b[x][lo:hi+1], ZERO)

    def linear(x, d=HALF):
        assert d*x >= 2
        factor = exact(2/d)
        return (factor*sum(b[x*d][2::2], ZERO),
                factor*sum(b[x*d][1::2], ZERO))

    for idx, (u, v, k, l, d, c) in enumerate(CASES):
        a, r = part(u, 2, k), part(u, k+1)
        z, t = part(v, 2, l), part(v, l+1)
        f, F = linear(u)
        g, G = linear(v, d)
        H = linear(v)[1]
        lower = f*z-G-H*r
        upper = F*z-g+exact(4)*t
        expected = a*z
        bias = expected-ONE
        error = max(upper.hi-bias.lo, bias.hi-lower.lo)
        print(f'u={u} v={v} k={k} l={l} d={d}')
        print('  lower', lower, 'upper', upper)
        print('  product', expected, 'U/product <=', display(upper.hi/expected.lo, True),
              'error <=', display(error, True))
        assert lower.lo > Q(c) and lower.hi < upper.lo
        if idx < 4:
            assert lower.lo > Q(['0.00738', '0.01780', '0.02718', '0.02570'][idx])
        if 4 <= idx <= 6:
            cap = Q(['11.613', '10.961', '9.299'][idx-4])
            rate = Q(['0.968', '0.961', '0.943'][idx-4])
            gap = Q(['0', '0.004', '0.009'][idx-4])
            assert upper.hi < cap and rate*expected.lo-cap > gap
        if idx >= 7:
            assert error < Q(['0.057', '0.0048', '0.00001942'][idx-7])
        if u == v == 8:
            for key, obj in [('mass',a), ('tail',r), ('f',f), ('F',F)]:
                print(' ', key, obj)
    u, s, w = 4000, 20, 1980
    eps = (u*u+2*u)*(Q(u, factorial(w))+Q(u*w, s*factorial(s-1)))
    # log(101/99) = 2*atanh(1/100), use geometric majorant after the first term.
    x = Q(1, 100)
    loss = 16*(x+x**3/(3*(1-x*x)))
    print('XVI eps <=', display(eps, True), 'total <=', display(loss+eps, True))
    assert eps < Q('0.00006') and loss+eps < Q('0.16007')
    ratio = Q(1)
    for p in range(7, 998):
        if all(p % r for r in range(2, p) if r*r <= p):
            ratio *= 1-Q(1, (p-1)**2)
    print('XVII partial product <=', display(ratio, True))
    assert Q('0.961')*ratio < Q('0.903')
    assert Q('0.943')*ratio < Q('0.886')
    return b

def check_small(n, u, k):
    """Trial division for independent checks of the smallest interval."""
    x = n
    p = 2
    fac = []
    while p*p <= x:
        while x % p == 0:
            x //= p
            fac.append(p)
        p += 1
    if x > 1:
        fac.append(x)
    return (2 <= len(fac) <= k and len(fac) == len(set(fac)) and
            fac[0]**u.numerator > n**u.denominator)


def root(x, a):
    """Floor of x**a by integer comparisons, for 0<a<1."""
    low, high, target = 1, x, x**a.numerator
    while low+1 < high:
        mid = (low+high)//2
        if mid**a.denominator <= target:
            low = mid
        else:
            high = mid
    return low


def reflect(x, tables):
    spf, omega, mu = tables
    z, cap = root(x, Q(1, 4000)), root(x, Q(99, 200))
    end = 2*x+2
    ids = np.arange(x, end+1, dtype=np.int64)
    h = np.zeros(end+1, dtype=np.int32)
    for d in range(1, cap+1):
        if mu[d]:
            h[d::d] += mu[d]
    h *= (mu[:end+1] != 0) & (spf[:end+1] > z)
    y = ((spf[:end+1] == np.arange(end+1)) |
         ((omega[:end+1] == 2) & (mu[:end+1] != 0) &
          (spf[:end+1] > cap))).astype(np.int32)
    r = h-y
    support = ids[r[ids] != 0]
    assert np.all(omega[support] >= 3) and np.all(spf[support] > z)
    product = support.copy()
    largest = np.zeros_like(product)
    while np.any(product > 1):
        use = product > 1
        largest[use] = spf[product[use]]
        product[use] //= largest[use]
    assert np.all(largest*cap <= support)
    return h, y, r, z, cap


def columns(x, sigma, spf, n, m, left, right, scale):
    # Missing indices (including non-coprime pairs) have weight zero
    # but are included in the denominators of the actual cells.
    offset = n-(x+1)
    a, b = np.log(n)*left, np.log(m)*right
    def proj(d):
        length, extra = divmod(x, d)
        assert length > 1
        count = np.full(d, length, dtype=np.int64)
        count[:extra] += 1
        ids = offset % d
        sa = np.bincount(ids, weights=a, minlength=d)
        sb = np.bincount(ids, weights=b, minlength=d)
        val = float(np.sum(sa*sb/count))
        if x == 4096:
            center = (a-sa[ids]/count[ids])*(b-sb[ids]/count[ids])
            missing = count-np.bincount(ids, minlength=d)
            full = float(center.sum()+np.sum(missing*sa*sb/count**2))
            assert abs(full+val-np.sum(a*b)) < 1e-8
        return val
    bound = max(7, int(x/log(x)**3))
    qs = [p for p in range(bound, 2*bound+1) if spf[p] == p]
    val = float(np.mean([proj(30*p) for p in qs]))
    print(f'  groups Q={bound} primes={len(qs)} B30/S={proj(30)/scale:.7f} '
          f'Bavg/S={val/scale:.7f} M/Bavg={np.sum(a*b)/val:.7f}')


def line(x, sigma, tables, cuts, reflected, b):
    h = 2 if sigma == 1 else 3*x
    spf, omega, mu = tables
    n = np.arange(x+1, 2*x+1, dtype=np.int64)
    m = h+sigma*n
    good = (np.gcd(n, h) == 1) & (mu[n] != 0) & (mu[m] != 0)
    n, m = n[good], m[good]
    pn, pm = (spf[n] == n).astype(np.int32), (spf[m] == m).astype(np.int32)
    wt = np.log(n)*np.log(m)/(x*ref.singular(h))

    def mass(v):
        return float(np.sum(wt*v))

    def split(z, u, limit):
        rough = (spf[z] > np.searchsorted(cuts[u], z, side='right')).astype(np.int32)
        return rough, rough*((omega[z] >= 2) & (omega[z] <= limit)), rough*(omega[z] > limit)

    pp, truth = int((pn*pm).sum()), mass(pn*pm)
    print(f'X={x} h={h} PP={pp} T/S={truth:.7f}')
    for j, (u, v, k, l, d, _) in enumerate(CASES):
        if d == BFI and sigma != 1:
            continue
        a, b1, r = split(n, u, k)
        c, b2, t = split(m, v, l)
        count = int((b1*b2).sum())
        assert np.array_equal(b1*b2-pn*pm, a*b2-pn*c+pn*t-r*b2)
        if x == 4096:
            test = sum(check_small(i, u, k) and check_small(h+sigma*i, v, l)
                       for i in range(x+1, 2*x+1) if gcd(i, h) == 1)
            assert test == count
        val = mass(b1*b2)
        model = sum(b[u][2:k+1], ZERO)*sum(b[v][2:l+1], ZERO)
        pred = float((model.lo+model.hi)/2)
        print(f'  {j+1:2d} count={count:7d} M/S={val:.7f} Z={val-pred+1:.7f}')
        if j == (6 if sigma == 1 else 5):
            columns(x, sigma, spf, n, m, b1, b2, x*ref.singular(h))
    a, y, r, z, cap = reflected
    assert np.array_equal(r[n]*r[m]-y[n]*y[m],
                          a[n]*a[m]-y[n]*a[m]-a[n]*y[m])
    print(f'  z={z} Zcut={cap} RR={mass(r[n]*r[m]):.7f} YY={mass(y[n]*y[m]):.7f}')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O for the assertion checks.')
    ap = ArgumentParser(description=__doc__)
    ap.add_argument('--powers', nargs='+', type=int, default=[])
    args = ap.parse_args()
    b = certify()
    if args.powers:
        import numpy as np
        import verify_reflection as ref
        ref.np = np
        assert min(args.powers) >= 11
        top = 2**(max(args.powers)+1)+2
        tables = ref.sieve(top)
        cuts = {s: ref.cutoffs(1/s, top)
                for s in {p for row in CASES for p in row[:2]}}
        for k in args.powers:
            x = 2**k
            reflected = reflect(x, tables)
            for sig in (1, -1):
                line(x, sig, tables, cuts, reflected, b)
