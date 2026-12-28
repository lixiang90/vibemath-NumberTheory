"""Checks for 加法约束下的约数反射 I--III and V. Python 3.10+, NumPy and SciPy.

The default run checks rational identities, the constrained least squares
problem and actual integer pairs. No conjectural input is used to form a
divisor vector. The twin-prime constant is used only in the printed ratios.
"""
import argparse
from fractions import Fraction as Q
from itertools import product
from math import prod, log, isqrt, ceil
import os

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
from scipy.linalg import solveh_banded

WIDTHS = np.array([2] + [1]*124 + [2], dtype=np.int64)
EDGES = np.r_[0, np.cumsum(WIDTHS)]
W = WIDTHS / 128.
SIZE = len(W)
S = EDGES/128.


def kernels():
    """Four times the two matrices is integral."""
    ids = np.arange(SIZE)
    path = 4*np.sign(ids[:, None] - ids[None, :])
    for i, s in enumerate(EDGES[1:-1]):
        numerator, denom = 4*s*(128-s), WIDTHS[i]*WIDTHS[i+1]
        assert numerator % denom == 0
        path[i, i+1] += numerator//denom
        path[i+1, i] = -path[i, i+1]
    minus = path[:, ::-1]
    plus = 4 - np.diag(512//WIDTHS)[:, ::-1]
    return minus, plus


def partitions(n, top=None):
    if not n:
        yield ()
        return
    for k in range(min(n, top or n), 0, -1):
        for tail in partitions(n-k, k):
            yield (k,)+tail


def exact_checks():
    dm, dp = kernels()
    assert EDGES[-1] == 128 and SIZE == 126
    for sign, matrix in ((-1, dm), (1, dp)):
        assert np.array_equal(matrix, matrix.T)
        assert np.array_equal(matrix[::-1, ::-1], sign*matrix)
        assert not np.any(matrix @ WIDTHS)
        for i, j in zip(*np.nonzero(4-matrix)):
            for x, y in product(EDGES[i:i+2], EDGES[j:j+2]):
                assert (not min(x, y) or
                        (max(x, y) == 128 and min(x, y) < 64) or
                        (max(x, y) <= 126 and x+y <= 130))
    assert (4-dm[0, 0], 4-dp[0, 0]) == (8, 0)

    # Ordered log partitions are unnecessary because the factors commute.
    # Use integer endpoints in units of 1/(128*total).
    total = 13
    patterns = list(partitions(total))
    rows, parity = [], []
    for parts in patterns:
        coeffs = [1]
        for k in parts:
            new = coeffs + [0]*k
            for j, value in enumerate(coeffs):
                new[j+k] -= value
            coeffs = new
        p = np.array([sum(c*max(0, int(s)*total-128*j)
                          for j, c in enumerate(coeffs)) for s in EDGES], dtype=np.int64)
        row = np.diff(p)
        sign = (-1)**(len(parts)+1)
        assert np.array_equal(row[::-1], sign*row)
        assert sum(row) == (128*total if len(parts) == 1 else 0)
        rows.append(row)
        parity.append(sign)
    rows = np.array(rows)
    p = np.array(parity)
    count = []
    for sign, matrix in ((-1, dm), (1, dp)):
        bound = SIZE**2*int(abs(rows).max())**2*int(abs(matrix).max())
        assert bound < 2**63
        readings = rows @ matrix @ rows.T
        assert not np.any(readings[p[:, None]*p[None, :] != sign])
        assert not np.any(readings[0]) and not np.any(readings[:, 0])
        count.append(int(np.count_nonzero(readings)))
    print(f"Grid: {SIZE} cells. Rational partitions: {len(rows)}; "
          f"ordered pairs: {len(rows)**2}; nonzero (-,+): {count}")
    for tag, matrix in (("minus", dm), ("plus", dp)):
        value = int(WIDTHS @ (matrix*matrix) @ WIDTHS)
        print(f"Independent energy {tag}: {Q(value, 128**2*16)}")


def small_flow():
    """Solve a non-tree example over Q and check the cycle condition."""
    w = [Q(x, 10) for x in (2, 1, 2, 2, 1, 2)]
    n = len(w)
    edges = [(i, j) for i in range(n) for j in range(i+1, min(i+3, n))]
    lap = [[Q(0) for _ in w] for _ in w]
    b = [Q(0) for _ in w]
    for i in range(n):
        for j in range(i+1, n):
            a = w[i]*w[j]
            if (i, j) in edges:
                lap[i][i] += a
                lap[j][j] += a
                lap[i][j] -= a
                lap[j][i] -= a
            else:
                b[i] += a
                b[j] -= a
    mat = [row[:-1] + [rhs] for row, rhs in zip(lap[:-1], b[:-1])]
    for j in range(n-1):
        pivot = mat[j][j]
        mat[j] = [x/pivot for x in mat[j]]
        for i in range(n-1):
            if i != j:
                mult = mat[i][j]
                mat[i] = [x-mult*y for x, y in zip(mat[i], mat[j])]
    v = [row[-1] for row in mat]+[Q(0)]
    assert all(sum(x*y for x, y in zip(row, v)) == z for row, z in zip(lap, b))
    flows = {(i, j): w[i]*w[j]*(v[i]-v[j]) for i, j in edges}
    for i in range(n-2):
        assert sum(flows[a, b]/(w[a]*w[b])*s for a, b, s in
                   ((i, i+1, 1), (i+1, i+2, 1), (i, i+2, -1))) == 0
    print("Six-vertex flow: all divergences and four independent cycles exact")


def best_grid(d):
    """delta=1/d, b=3/(4d), inner width=1/d^2. Minimize total energy."""
    assert d >= 40 and d % 4 == 0
    ends = 3*d//4
    weights = np.ones(d*d-2*ends+2, dtype=np.int64)
    weights[0] = weights[-1] = ends
    n = len(weights)
    edge = np.r_[0, np.cumsum(weights)]
    assert edge[-1] == d*d
    w = weights.astype(float)/d**2
    # The far part of sign(i-j) is fixed. A near entry will be v_i-v_j.
    rhs = w*(1.-(edge[1:]+edge[:-1])/d**2)
    far = 1.-np.dot(w, w)
    lap = np.zeros((d+1, n))
    for k in range(1, d+1):
        i = np.arange(n-k)
        cap = d + ends*((i == 0) | (i+k == n-1))
        i = i[edge[i+k+1]-edge[i] <= cap]
        j = i+k
        cost = w[i]*w[j]
        rhs[i] -= cost
        rhs[j] += cost
        far -= 2*cost.sum()
        lap[0, i] += cost
        lap[0, j] += cost
        lap[k, i] = -cost
    # Ground the last vertex. All edges of larger separation are fixed.
    v = np.r_[solveh_banded(lap[:, :-1], rhs[:-1], lower=True), 0.]
    residual = lap[0]*v
    variable = 0.
    for k in range(1, d+1):
        a = lap[k, :-k]
        residual[:-k] += a*v[k:]
        residual[k:] += a*v[:-k]
        variable -= 2*np.dot(a, (v[k:]-v[:-k])**2)
    assert np.max(abs(residual-rhs)) < 1e-10
    assert abs(variable-2*np.dot(rhs, v)) < 1e-8*variable
    return n, (far+variable)/d**3


def sieve(top):
    """Store the smallest prime divisor and the square-free and parity flags."""
    spf = np.arange(top+1, dtype=np.int32)
    for p in range(2, int(top**0.5)+1):
        if spf[p] == p:
            segment = spf[p*p::p]
            new = segment == np.arange(p*p, top+1, p, dtype=np.int32)
            segment[new] = p
    mu = np.ones(top+1, dtype=np.int8)
    mu[0] = 0
    for p in map(int, np.flatnonzero(spf[2:] == np.arange(2, top+1))+2):
        mu[p::p] *= -1
        if p*p <= top:
            mu[p*p::p*p] = 0
    return spf, mu


def records(numbers, spf):
    """B_i for a batch of square-free integers, via signed subset sums."""
    count = len(numbers)
    ln = np.log(numbers)
    hits = np.zeros((count, SIZE), dtype=float)
    partial = np.zeros_like(hits)
    row = np.arange(count)
    rest = numbers.copy()
    d = np.ones(count, dtype=np.int64)
    sign = np.ones(count, dtype=np.int8)

    # Each nonempty prefix of the increasing prime list creates all subsets
    # with this last element. Columns for d=n are never needed.
    hits[:, 0] = 1
    while len(row):
        prime = spf[rest]
        new = d*prime
        keep = new != numbers[row]
        rr = row[keep]
        ld = np.log(new[keep])
        idx = np.searchsorted(S, ld/ln[rr], side="right") - 1
        assert np.all((idx >= 0) & (idx < SIZE))
        np.add.at(hits, (rr, idx), -sign[keep])
        np.add.at(partial, (rr, idx), -sign[keep]*(ld-S[idx]*ln[rr]))
        rest = rest//prime
        more = rest > 1
        row = np.tile(row[more], 2)
        rest = np.tile(rest[more], 2)
        d = np.r_[d[more], new[more]]
        sign = np.r_[sign[more], -sign[more]]
    return hits.cumsum(axis=1)*W*ln[:, None] - partial


def batch_test(spf, mu):
    # Verify the sieve separately, including integers it classifies as zero.
    for n in range(1, 2049):
        divs = [d for d in range(1, n+1) if n % d == 0]
        assert sum(int(mu[d]) for d in divs) == int(n == 1)
        if n > 1:
            assert spf[n] == divs[1]
    numbers = np.flatnonzero(mu[2:2049])+2
    b = records(numbers, spf)
    worst = 0.
    for i, n in enumerate(numbers):
        d = np.arange(1, n+1)[n % np.arange(1, n+1) == 0]
        ref = np.maximum(0., S[:, None]*log(n) - np.log(d)) @ mu[d].astype(float)
        worst = max(worst, float(np.max(abs(np.diff(ref)-b[i]))))
    assert worst < 2e-12
    print(f"Direct divisor checks: {len(numbers)} rows, max difference {worst:.3g}")


def singular(h):
    # 2 times the twin prime constant, rounded. Positive even h only.
    assert h > 0 and h % 2 == 0
    correction = []
    while h % 2 == 0:
        h //= 2
    p = 3
    while p*p <= h:
        if h % p == 0:
            correction.append((p-1)/(p-2))
            while h % p == 0:
                h //= p
        p += 2
    if h > 1:
        correction.append((h-1)/(h-2))
    return 1.3203236316937391*prod(correction)


def layer_constants():
    """Integrate each b_i against da/(a(1-a)) by splitting at grid points."""
    alpha, beta = 1/3, 2/5
    def logit(z):
        return log(z/(1-z))
    bars = np.zeros(SIZE)
    for i in range(SIZE//2):
        s, t = S[i:i+2]
        lo, hi = max(s, alpha), min(t, beta)
        if lo < hi:
            bars[i] += -s*log(hi/lo)-(1-s)*log((1-hi)/(1-lo))
        if t < beta:
            bars[i] += (t-s)*(logit(beta)-logit(max(t, alpha)))
    bars = bars-bars[::-1]
    d = logit(beta)-logit(alpha)
    value = np.sum(bars**2/W)
    assert (2*alpha-1/256)*d*d <= value <= 2*beta*d*d
    return d*d, value


def layer_mask(spf):
    """Both strict rational exponent cutoffs, using integer comparisons."""
    p = spf.astype(np.int64)
    n = np.arange(len(p))
    q = n//np.maximum(1, p)
    idx = np.flatnonzero((q > p) & (p >= 2) & (spf[q] == q))
    out = np.zeros(len(p), dtype=bool)
    t, z = p[idx], n[idx]
    if isqrt(len(p))**5 < 2**63:
        out[idx] = (t**3 > z) & (t**5 < z**2)
    else:
        out[idx] = [int(a)**3 > int(b) and int(a)**5 < int(b)**2
                    for a, b in zip(t, z)]
    return out


def window_length(x):
    y = ceil(x**0.4)
    while (y-1)**5 >= x*x:
        y -= 1
    while y**5 < x*x:
        y += 1
    return y


def one_end(x, sigma, spf, mu, mask):
    """Use linear interpolation only inside a single cell of b(a)."""
    y = window_length(x)
    start = 1 if sigma > 0 else 3*x
    possible = np.flatnonzero(mask[x:2*x+y+1])+x
    u = 128*np.log(spf[possible].astype(float))/np.log(possible)
    left = np.floor(u).astype(int)-42
    t = u % 1
    cut = np.arange(42, 53)/128.
    b = np.minimum(W[:, None], np.maximum(0., cut-S[:-1, None]))
    b = b-b[::-1]
    transform = np.hstack([mat@b/4 for mat in kernels()])
    # Values on the eleven possible interpolation nodes, zero off square-free rows.
    table = np.zeros((x, transform.shape[1]))
    for lo in range(x+1, 2*x+1, 4096):
        ids = np.arange(lo, min(lo+4096, 2*x+1))
        ids = ids[mu[ids] != 0]
        if len(ids):
            table[ids-x-1] = records(ids, spf)@transform
    cs = []
    totals = np.zeros(2)
    direct = np.zeros(2)
    for h in range(start, start+y):
        n = sigma*(possible-h)
        inside = (n > x) & (n <= 2*x)
        cs.append(int(np.sum(spf[n[inside]] == n[inside])))
        active = np.flatnonzero(inside & (np.gcd(n, h) == 1))
        row = n[active]-x-1
        v = t[active]
        for j in (0, 1):
            col = left[active]+j*len(cut)
            val = table[row, col]*(1-v)+table[row, col+1]*v
            totals[j] += np.dot(val, np.log(possible[active]))
        if x <= 4096:
            sub = active[mu[n[active]] != 0]
            a, b = records(n[sub], spf), records(possible[sub], spf)
            for j, mat in enumerate(kernels()):
                direct[j] += np.sum((a@(mat/4))*b)
    if x <= 4096:
        assert np.max(abs(direct-totals)) < 1e-10*x*y
    assert not any(c for h, c in enumerate(cs, start) if h % 2)
    cm, cp = totals/(x*y)
    c = sum(cs)*log(x)**2/(x*y)
    print(f"one-end {x=} {start=} U-={cm:.8f} U+={cp:.8f} C*={c:.8f}")


def short_window(x, sigma, spf, mask):
    y = window_length(x)
    start = 1 if sigma == 1 else 3*x
    base = np.flatnonzero(mask[x+1:2*x+1])+x+1
    counts, weights = [], []
    point = None
    for h in range(start, start+y):
        if h % 2:
            continue
        end = h+sigma*base
        ok = mask[end] & (np.gcd(base, h) == 1)
        n, m = base[ok], end[ok]
        a, b = np.sort([np.log(spf[z].astype(float))/np.log(z)
                        for z in (n, m)], axis=0)
        assert np.all((1/3 < a) & (b < 2/5))
        u, v = 128*a, 128*b
        loss = np.where(np.floor(u) == np.floor(v),
                        (u % 1)*(1-v % 1)/64, 0.)
        assert np.all((0 <= loss) & (loss <= 1/256))
        weight = np.sum(np.log(n)*np.log(m)*(2*a-loss))
        counts.append(len(n))
        weights.append(weight)
        if point is None:
            point = (len(n), weight)
    assert point is not None
    count = sum(counts)*log(x)**2/(x*y)
    rate = sum(weights)/(x*y)
    threshold = layer_constants()[0]*x/(2*log(x)**2)
    above = np.count_nonzero(np.array(counts) >= threshold)
    print(f"window {x=} {start=} {y=} N*={count:.8f} V*={rate:.8f} "
          f"range={min(counts)}..{max(counts)} above={above}/{len(counts)}")
    return point


def experiment(x, h, sigma, spf, mu, mask):
    n = np.arange(x+1, 2*x+1)
    m = h+sigma*n
    both = (spf[n] == n) & (spf[m] == m)
    truth = np.dot(np.log(n[both]), np.log(m[both]))
    ok = (mu[n] != 0) & (mu[m] != 0) & (np.gcd(n, h) == 1)
    assert not np.any(both & ~ok)
    labels = np.flatnonzero(ok)
    assert np.any(ok & (spf[n] != n) & (spf[m] != m))
    delta = EDGES[1:-1]*(128.-EDGES[1:-1])/(WIDTHS[1:]*WIDTHS[:-1])
    rm = rp = cm = cp = value = 0.
    count = 0
    worst = 0.
    for start in range(0, len(labels), 2048):
        batch = labels[start:start+2048]
        p, q = n[batch], m[batch]
        a, b = records(p, spf), records(q, spf)[:, ::-1]
        for rows, ids in ((a, p), (b, q)):
            assert np.max(abs(rows[:, ::-1] + mu[ids, None]*rows)) < 1e-10
            assert np.max(abs(rows.sum(axis=1)-np.log(ids)*(ids == spf[ids]))) < 1e-10
        total = a.sum(axis=1)*b.sum(axis=1)
        strict_up = np.sum(a[:, :-1]*np.cumsum(b[:, :0:-1], axis=1)[:, ::-1], axis=1)
        diag = np.sum(a*b, axis=1)
        adjust = (a[:, :-1]*b[:, 1:]-a[:, 1:]*b[:, :-1]) @ delta
        lower = np.sum(a[:, 1:]*np.cumsum(b[:, :-1], axis=1), axis=1)
        neg = lower-strict_up+adjust
        pos = total-np.sum(a*b/W, axis=1)
        if start == 0:
            for mat, values in zip(kernels(), (neg, pos)):
                direct = np.sum(((a[:40] @ mat)/4)*b[:40, ::-1], axis=1)
                assert np.max(abs(direct-values[:40])) < 2e-9
        comp = (spf[p] != p) & (spf[q] != q)
        minus = comp & (mu[p] != mu[q])
        plus = comp & (mu[p] == mu[q])
        worst = max(worst, abs(neg[~minus]).max(initial=0), abs(pos[~plus]).max(initial=0))
        rm += neg[minus].sum()
        rp += pos[plus].sum()
        sub = mask[p] & mask[q]
        assert np.all(plus[sub]) and np.all(pos[sub] > 0)
        count += int(sub.sum())
        value += pos[sub].sum()
        cm += (2*strict_up + diag - adjust).sum()
        cp += np.sum(a*b/W)
    s = x*singular(h)
    assert worst < 1e-8
    assert max(abs(truth-rm-cm), abs(truth-rp-cp)) < 1e-8*s
    kind = "twin" if sigma > 0 else "Goldbach"
    print(f"{kind:9s} {x:8d} {both.sum():7d} {truth/s:10.6f} {rm/s:12.5f} "
          f"{rp/s:11.5f} {(rp-rm)/(2*s):12.5f} {worst:.2g}")
    print(f"layer {count=} V/S={value/s:.8f} (R+-V)/S={(rp-value)/s:.8f}")
    n0, v0 = short_window(x, sigma, spf, mask)
    assert n0 == count and abs(value-v0) < 1e-10*(1+value)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O to run assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--powers", nargs="+", type=int, default=[12, 15, 18])
    parser.add_argument("--denominators", nargs="+", type=int, default=[40, 64, 96, 128])
    opts = parser.parse_args()
    assert min(opts.powers) >= 10
    exact_checks()
    small_flow()
    for d in opts.denominators:
        cells, energy = best_grid(d)
        print(f"1/delta={d}, cells={cells}, delta^3 E_grid={energy:.9f}")
    xmax = 2**max(opts.powers)
    spf, mu = sieve(2*xmax+window_length(xmax)+4)
    batch_test(spf, mu)
    mask = layer_mask(spf)
    print("Window constants d0^2, v0:", *layer_constants())
    print("pair      X        count    T/S          R-/S        R+/S     (R+-R-)/2S  leakage")
    for power in opts.powers:
        x = 2**power
        experiment(x, 2, 1, spf, mu, mask)
        experiment(x, 3*x, -1, spf, mu, mask)
        for sigma in (1, -1):
            one_end(x, sigma, spf, mu, mask)
