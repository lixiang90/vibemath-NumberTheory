"""Checks for 加法约束下的约数反射 VII--IX. Python 3.10+, NumPy.

--exact-only uses just the standard library. The arithmetic experiment is
independent of the earlier sieve and works on batches of square-free pairs.
"""
import argparse
from fractions import Fraction as Q
from math import gcd, isqrt, log, prod
import os

a = Q(249999, 10**6)
ncell = 64
standard = (Q(2694, 10000), Q(263, 20000), 64)
small = (Q(2705, 10000), Q(2705, 10000)-a, 77)


def log_interval(x):
    """Lower and upper bounds from the series for 2 atanh."""
    assert x >= 1
    t = (x-1)/(x+1)
    n = 36
    lo = sum(2*t**(2*j+1)/(2*j+1) for j in range(n))
    tail = 2*t**(2*n+1)/((2*n+1)*(1-t*t))
    return lo, lo+tail


def eliminate(rows):
    """Integer fraction-free elimination with an augmented last column."""
    n = len(rows)
    previous = 1
    for i in range(n):
        pivot = rows[i][i]
        assert pivot
        for j in range(i+1, n):
            x = rows[j][i]
            for k in range(i+1, n+1):
                num = rows[j][k]*pivot-rows[i][k]*x
                rows[j][k], rem = divmod(num, previous)
                assert rem == 0
            rows[j][i] = 0
        previous = pivot
    out = [Q(0)]*n
    for i in reversed(range(n)):
        row = rows[i]
        out[i] = Q(row[n]-sum(row[j]*out[j] for j in range(i+1, n)), row[i])
    return out


def kernel(parameters):
    alpha, width, cap = parameters
    n = ncell
    step = width/n
    ratio = step/a
    p, q = ratio.numerator, ratio.denominator
    # Solve for k_i/a. Indices of outer cells start at 1.
    rows = []
    for i in range(1, n+1):
        r = min(n, cap-i)
        row = [p*int(j <= r)+(q+r*p)*int(i == j) for j in range(1, n+1)]
        rows.append(row+[p*r])
    k = [Q(0)] + eliminate(rows)
    assert all(0 <= x <= ratio*n for x in k)
    c = 1/(a*a+a*step*sum(k))
    w = [a]+[step]*n
    edges = [a+i*step for i in range(n+1)]
    assert edges[-1] <= alpha
    grid = []
    for i, x in enumerate(k):
        row = []
        for j, y in enumerate(k):
            if not i or not j:
                v = x+y if i+j else Q(1)
            else:
                v = x+y-1 if i+j <= cap else Q(0)
            if v:
                assert max(edges[i], edges[j]) <= Q(3, 8)
                if parameters == standard:
                    assert edges[i]+edges[j] < Q(39, 76)
                else:
                    assert edges[i]+edges[j] <= Q(5249, 10000)
            row.append(c*v)
        grid.append(row)
    assert all(grid[i][j] == grid[j][i] for i in range(n+1) for j in range(n+1))
    r = [sum(x*y for x, y in zip(row, w)) for row in grid]
    assert r == [1/a]+[0]*n and sum(x*y for x, y in zip(r, w)) == 1
    energy = sum(w[i]*w[j]*v*v for i, row in enumerate(grid) for j, v in enumerate(row))
    assert energy == c
    b = c-2/a
    lo, hi = log_interval((1-alpha)/alpha)
    gap = 2*lo/a-b
    if parameters == standard:
        assert Q("7.97974") < b < Q("7.97975")
        assert Q("7.98138") < 2*lo/a < 2*hi/a < Q("7.98139")
        assert gap > Q("0.00163")
    else:
        assert Q("7.93580") < b < Q("7.93581")
        assert Q("7.93672") < 2*lo/a < 2*hi/a < Q("7.93674")
        assert gap > Q("0.00091")
    assert (hi-lo)*2/a < Q(1, 10**22)
    print(f"alpha={float(alpha):.4f}  b={float(b):.12f}  "
          f"gamma={float(gap):.12f}  exact row sums and norm OK")
    return [float(u) for u in edges], [[float(u) for u in row] for row in grid]


def exponents():
    j = Q(19, 400)
    eps = Q(1, 20000)
    assert 1-1/Q("1.0498") < j
    for r in (Q(1, 2), (1+j)/2+eps):
        ell = 2*r+j-1+eps
        b = 2*j+Q(1, 2)-3*r/2+2*ell
        powers = [3*j-Q(1, 2), 2*r+j-1-ell, 3*r/2+2*j-1-ell/2,
                  3*(j-ell)/2, b, b+(Q(1, 2)+j+6*r-3-8*ell)/8,
                  b+(10*r-4-14*ell)/8]
        assert max(powers) <= -eps
        print(f"r={r} maxima {max(powers)}  seven exponents {list(map(str, powers))}")
    # log(15) = 4 log(2) - log(16/15), use positive intervals.
    lo2, hi2 = log_interval(Q(2))
    hi15 = 4*hi2-log_interval(Q(16, 15))[0]
    assert -1+(1+hi15)/5+hi2/10 < -Q(1, 6)
    d = Q(39, 76)
    lo, hi = log_interval(4*d-1)
    opt = [8/d+2*t/(d*d)-8 for t in (lo, hi)]
    assert Q("7.9793163292") < opt[0] < opt[1] < Q("7.9793163293")
    print("continuous infimum %.12f" % float(opt[0]))


def sieve(top):
    spf = np.zeros(top+1, dtype=np.int32)
    omega = np.zeros(top+1, dtype=np.int8)
    mu = np.ones(top+1, dtype=np.int8)
    mu[0] = 0
    for p in range(2, top+1):
        if spf[p]:
            continue
        values = spf[p::p]
        values[values == 0] = p
        omega[p::p] += 1
        mu[p::p] *= -1
        if p*p <= top:
            mu[p*p::p*p] = 0
    for n in range(2, 2049):
        ds = [d for d in range(1, n+1) if n % d == 0]
        assert ds[1] == spf[n] and sum(int(mu[d]) for d in ds) == 0
        assert omega[n] == sum(d > 1 and d == spf[d] for d in ds)
    return spf, omega, mu


def cutoffs(alpha, top):
    """For integer m, count the integers p<=m^alpha by integer bisection."""
    u, v = alpha.numerator, alpha.denominator
    limits = []
    p = 1
    bound = top**u
    while p**v <= bound:
        z = p**v
        l, r = 0, top
        while r-l > 1:
            mid = (l+r)//2
            if mid**u < z:
                l = mid
            else:
                r = mid
        limits.append(r)
        p += 1
    return np.array(limits)


def prefix_values(x, mu, spf, omega):
    """Illustrative B=1, K=5, not the asymptotic parameter choice."""
    top = 2*x+2
    z = int(x**0.5/log(x))
    base = np.zeros(top+1, dtype=np.int32)
    mid = base.copy()
    for d in range(1, isqrt(top)+1):
        if mu[d]:
            if d <= z:
                base[d::d] += mu[d]
            mid[d*d::d] += mu[d]
    ids = np.arange(x+1, top+1)
    assert not np.any(mid[ids[(mu[ids] == 1)]])
    on = np.where(omega[:top+1] <= 5, mid, base)*(mu[:top+1] != 0)
    residual = on.copy()
    residual[ids] -= (spf[ids] == ids).astype(np.int32)
    nz = ids[residual[ids] != 0]
    assert np.all((omega[nz] >= 3) & (mu[nz] != 0))
    assert np.all((omega[nz] > 5) | (mu[nz] == -1))
    current = nz.copy()
    prime = np.zeros_like(nz)
    while np.any(current > 1):
        active = current > 1
        prime[active] = spf[current[active]]
        current[active] //= prime[active]
    assert np.all(prime*z <= nz)
    assert np.all((omega[nz] > 5) | (prime*prime < nz))
    return z, on, residual


def cells(ids, edges, mu):
    """Integrate each divisor step separately on the cells."""
    prev = np.r_[0., edges[:-1]]
    out = np.repeat((edges-prev)[None, :], len(ids), axis=0)
    ln = np.log(ids)
    for d in range(2, int(ids.max()**edges[-1])+2):
        if not mu[d]:
            continue
        idx = np.flatnonzero(ids % d == 0)
        u = log(d)/ln[idx]
        out[idx] += mu[d]*np.maximum(0., edges-np.maximum(prev, u[:, None]))
    return out


def singular(h):
    fac = []
    while h % 2 == 0:
        h //= 2
    p = 3
    while p*p <= h:
        if h % p == 0:
            fac.append((p-1)/(p-2))
            while h % p == 0:
                h //= p
        p += 2
    if h > 1:
        fac.append((h-1)/(h-2))
    return 1.3203236316937391*prod(fac)

def trial_class(n, alpha):
    """Independent trial divisions for the smallest window."""
    left = n
    factors = []
    p = 2
    while p*p <= left:
        while left % p == 0:
            factors.append(p)
            left //= p
        p += 1
    if left > 1:
        factors.append(left)
    if len(factors) == 1:
        return 0
    if len(factors) == 2 and factors[0] < factors[1]:
        if factors[0]**alpha.denominator > n**alpha.numerator:
            return 1
    return 2


def run(x, sigma, constants, tables, central):
    h = 2 if sigma == 1 else 3*x
    params = small if sigma == 1 else standard
    edges, mat, cuts = constants[params]
    spf, omega, mu = tables
    z, on, residual = central
    ns = np.arange(x+1, 2*x+1, dtype=np.int64)
    ms = h+sigma*ns
    good = (mu[ns] != 0) & (mu[ms] != 0) & (np.gcd(ns, h) == 1)
    pp = (spf[ns] == ns) & (spf[ms] == ms)
    assert not np.any(pp & ~good)
    ns, ms = ns[good], ms[good]
    s = x*singular(h)
    total = pstar = starp = notp = 0.
    ystar = stary = outside = 0.
    counts = np.zeros(4, dtype=np.int64)
    vals = np.zeros(4)
    corr = np.zeros(5)
    both3 = 0.
    for off in range(0, len(ns), 4096):
        n, m = ns[off:off+4096], ms[off:off+4096]
        wt = np.log(n)*np.log(m)
        pn, pm = spf[n] == n, spf[m] == m
        yn, ym = [p | ((omega[u] == 2) & (spf[u] > np.searchsorted(cuts, u, side="right")))
                  for p, u in ((pn, n), (pm, m))]
        a1, a2 = cells(n, edges, mu), cells(m, edges, mu)
        raw = np.sum((a1@mat)*a2, axis=1)
        assert np.allclose(raw[yn & ym], 1., atol=2e-11, rtol=0)
        assert np.allclose(raw[yn], a2[yn, 0]/float(a), atol=2e-11, rtol=0)
        assert np.allclose(raw[ym], a1[ym, 0]/float(a), atol=2e-11, rtol=0)
        square = wt*raw**2
        total += square.sum()
        pstar += square[pn].sum()
        starp += square[pm].sum()
        notp += square[~pn & ~pm].sum()
        ystar += square[yn].sum()
        stary += square[ym].sum()
        outside += square[~yn & ~ym].sum()
        for j, group in enumerate((pn & pm, pn & ym & ~pm, yn & ~pn & pm,
                                   yn & ~pn & ym & ~pm)):
            counts[j] += group.sum()
            vals[j] += wt[group].sum()
        corr += [np.dot(wt, v) for v in (on[n]*on[m], on[n]*pm, pn*on[m],
                                          residual[n]*residual[m], pn*pm)]
        both3 += np.dot(wt, residual[n]*residual[m]*((omega[n] == 3) & (omega[m] == 3)))
    assert counts[0] == pp.sum()
    if x == 4096:
        nat = [0]*4
        for i in range(x+1, 2*x+1):
            v = h+sigma*i
            if gcd(i, v) != 1:
                continue
            l, r = trial_class(i, params[0]), trial_class(v, params[0])
            if l < 2 and r < 2:
                nat[2*l+r] += 1
        assert counts.tolist() == nat
    if x == 32768 and sigma == 1:
        assert (residual[33495], residual[33497]) == (2, -2)
        print("  central sign check at 33495,33497: +2,-2")
    tol = 1e-10*s
    assert abs(notp-total+pstar+starp-vals[0]) < tol
    assert abs(outside-total+ystar+stary-vals.sum()) < tol
    hh, hp, ph, ee, truth = corr/s
    assert abs(ee-hh+hp+ph-truth) < 1e-10
    print(f"X={x} h={h} Z={z} count(PP,PD,DP,DD)={counts.tolist()}")
    print("  mass/S(PP,PD,DP,DD,all)  ", " ".join(f"{u/s:.7f}" for u in [*vals, vals.sum()]))
    print("  all2,comp2,out2,inc gap  ", " ".join(f"{u/s:.7f}" for u in
          (total, notp, outside, ystar+stary-total)))
    print(f"  HH={hh:.7f} HP={hp:.7f} PH={ph:.7f} EE={ee:.7f} 33={both3/s:.7f}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O to run assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--powers", nargs="+", type=int, default=[12, 15, 18])
    parser.add_argument("--exact-only", action="store_true")
    args = parser.parse_args()
    exponents()
    kernels = {u: kernel(u) for u in (standard, small)}
    if args.exact_only:
        raise SystemExit(0)
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"
    import numpy as np
    assert min(args.powers) >= 11
    top = 2**(max(args.powers)+1)+2
    tables = sieve(top)
    constants = {p: (np.asarray(edges), np.asarray(mat), cutoffs(p[0], top))
                 for p, (edges, mat) in kernels.items()}
    for power in args.powers:
        x = 2**power
        central = prefix_values(x, tables[2], tables[0], tables[1])
        for sigma in (1, -1):
            run(x, sigma, constants, tables, central)
