"""Exact interval endpoints, arithmetic coefficients and residue counts.
Only the displayed ratios and the addition of class means use floating point.
"""
from array import array
from math import gcd, fsum

X = 327680
T = 4 * X
BINS = range(10, 18)
FIXED = 14


def cut(k):
    return T * 4**k // 5**k


def make_tables(qmax):
    spf = array("I", range(qmax + 1))
    for p in range(2, qmax+1):
        if spf[p] == p:
            for n in range(p*p, qmax+1, p):
                if spf[n] == n:
                    spf[n] = p
    mu = array("b", [0, 1])
    phi = array("I", [0, 1])
    for q in range(2, qmax+1):
        p = spf[q]
        a = q // p
        mu.append(0 if a % p == 0 else -mu[a])
        phi.append(phi[a] * (p if a % p == 0 else p-1))
    return spf, mu, phi


def divisors_sqfree(q, spf):
    ds = [1]
    while q != 1:
        p = spf[q]
        ds.extend([p*d for d in ds])
        q //= p
    return ds


def weights(k, lo, hi, mu):
    # Inclusive interval [lo,hi]. f+g counts 1+mu(d), g counts mu(d).
    pos = array("i", [0])* (hi-lo+1)
    sig = array("i", [0])* (hi-lo+1)
    for d in range(cut(k+1)+1, cut(k)+1):
        for n in range((-lo) % d, hi-lo+1, d):
            pos[n] += 1+mu[d]
            sig[n] += mu[d]
    return pos, sig


def run(h, direction, tables):
    spf, mu, phi = tables
    lo, hi = sorted((h+direction*(X+1), h+direction*2*X))
    assert hi-lo+1 == X and T//8 <= lo and hi <= 5*T//8
    pos, sig = weights(FIXED, lo, hi, mu)
    # Each prefix sum below is over a divisibility condition, not a class mean.
    totals = array("q", [0])
    for d in range(1, cut(BINS.start)+1):
        totals.append(sum(pos[(-lo) % d::d]))
    assert totals[1] == sum(pos)
    if direction == -1:
        sig.reverse()
    print("h", h, "sigma", direction, "K sum", totals[1])
    print("j   signed_Delta/x   raw/x    signed_pair/x    abs_Delta/x")
    for j in BINS:
        means, abs_errors = [], []
        raw = 0
        for q in range(cut(j+1)+1, cut(j)+1):
            if mu[q] == 0:
                continue
            b = gcd(q, h)
            r = q//b
            expected_num = sum(mu[d]*totals[b*d] for d in divisors_sqfree(r, spf))
            observed = sum(pos[(h-lo) % q::q])
            mean = expected_num/phi[r]
            means.append(mu[q]*mean)
            abs_errors.append(abs(observed-mean))
            raw += mu[q]*observed
        _, active = weights(j, X+1, 2*X, mu)
        pair = sum(a*b for a, b in zip(active, sig))
        target = pos if direction == 1 else reversed(pos)
        assert raw == sum(a*b for a, b in zip(active, target))
        vals = ((raw-fsum(means))/X, raw/X, pair/X, fsum(abs_errors)/X)
        print(j, *(f"{v:12.8f}" for v in vals))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    # 10 log(5/4)>log 8 and 18 log(5/4)<.32 log X.
    assert 5**10 > 8*4**10 and 5**(18*25) < 4**(18*25)*X**8
    tables = make_tables(cut(BINS.start))
    run(2, 1, tables)
    run(3*X, -1, tables)
