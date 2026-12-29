"""Resolve the finite-width product of the two prime sums for midpoint_lab.

The ranges on the log separation and the Gaussian are explicit cutoffs.
No zeta ordinates are read here. Use --compare to add a direct zero sum.
"""
import argparse
from functools import lru_cache
from math import ceil, exp, log, sqrt
from pathlib import Path
import numpy as np
from midpoint_lab import load_table, target, fast_readings

UCAP = 10
BCAP = 18


@lru_cache(maxsize=2)
def frequencies(limit):
    """Signed log frequencies with exact integer numerators and denominators."""
    flags = np.ones(limit+1, dtype=bool)
    flags[:2] = False
    for p in range(2, int(sqrt(limit))+1):
        if flags[p]:
            flags[p*p::p] = False
    lam = np.zeros(limit+1, dtype=float)
    i = np.flatnonzero(flags)
    lam[i] = np.log(i)
    for p in i[i*i <= limit]:
        x = int(p)**2
        while x <= limit:
            lam[x] = lam[p]
            x *= int(p)
    j = np.flatnonzero(lam)
    a = lam[j]/np.sqrt(j)
    one = np.ones_like(j)
    num = np.r_[one, j].astype(np.int64)
    den = np.r_[j[::-1], one].astype(np.int64)
    return num, den, np.log(num)-np.log(den), np.r_[a[::-1], a]


def gauss_poly(t, u, V):
    """V / sqrt(pi) integral of exp(-V^2(v-u)^2) (t^2-v^2) hhat(v)."""
    s2 = 1/(2*V*V+1)
    a = 1-s2
    m = a*u
    return sqrt(a)*np.exp(-a*u*u/2)*poly(t, m, s2)


def poly(t, m, s2):
    m2 = m*m+s2
    m4 = m**4+6*m*m*s2+3*s2*s2
    m6 = m**6+15*m**4*s2+45*m*m*s2**2+15*s2**3
    return (
            (t*t*(1-2*m2+m4/3)-(m2-2*m4+m6/3)))


@lru_cache(maxsize=10)
def density_nodes(T, V, nodes):
    from scipy.special import digamma, roots_legendre
    x, w = roots_legendre(nodes)
    d = 9*x
    omega = digamma(.25+.5j*(T+V*d)).real-log(np.pi)
    return d, 9*w*omega


def cross_term(T, V, n, m, sign, b=0, nodes=256):
    # One signed log frequency against the smooth gamma-factor density.
    num, den, x, coeff = frequencies(1700000)
    lam = log(n)+sign*log(m)
    t = (lam+b/V)/2
    near = np.flatnonzero(np.abs(V*(2*t-x)) < 20)
    if not len(near):
        return 0j
    d, w = density_nodes(T, V, nodes)
    a = V**2/(V**2+1)
    smooth = w*np.exp(-.5*(1+a)*d*d)
    result = 0j
    for i in near:
        h = t-x[i]
        mu = a*h+1j*V*d/(1+V**2)
        shifted = smooth*np.exp(1j*V*d*(t+a*h))
        integral = np.sum(shifted*poly(t, mu, 1/(1+V**2)))
        result -= (sqrt(a/np.pi)*coeff[i]*integral
                   * np.exp(1j*T*(lam-x[i])-.5*a*h*h))
    return result


def spectrum(T, V, n, m, sign, b=0, show=0):
    # Canonical orientation x >= y. The factor 1/2 remains on the diagonal.
    base_num, base_den = (n*m, 1) if sign == 1 else (n, m)
    lam = log(n)+sign*log(m)
    t = (lam+b/V)/2
    cap = ceil(exp(UCAP+abs(t)+BCAP/(2*V))) + 10
    limit = 1700000
    if cap > limit or max(base_num, base_den)*limit**2 >= 2**62:
        raise ValueError("increase cutoff or use larger integers")
    num, den, x, coeff = frequencies(limit)
    v = BCAP/V
    i = np.flatnonzero((x >= t-v/2-1e-12) & (x <= t+UCAP+v/2+1e-12))
    low = np.maximum(x[i]-2*UCAP, 2*t-v-x[i])
    high = np.minimum(x[i], 2*t+v-x[i])
    lo = np.searchsorted(x, low-1e-12)
    hi = np.searchsorted(x, high+1e-12, side="right")
    mult = np.maximum(hi-lo, 0)
    q = np.cumsum(mult)
    j = np.repeat(lo-q+mult, mult)+np.arange(q[-1])
    i = np.repeat(i, mult)
    # log of the exact rational. Do not subtract almost equal log frequencies.
    left = base_num*den[i]*den[j]
    right = base_den*num[i]*num[j]
    delta = np.log1p((left-right)/right)
    u = (x[i]-x[j])/2
    exact = left == right
    c = (np.where(i == j, .5, 1.)*coeff[i]*coeff[j]*gauss_poly(t, u, V)
         * np.exp(-((V*delta+b)**2)/4+1j*T*delta))
    if show:
        for k in np.argsort(-np.abs(c))[:show]:
            def label(r):
                return int(num[r]) if den[r] == 1 else -int(den[r])
            print("   ", label(i[k]), label(j[k]), "V delta",
                  f"{V*delta[k]:+.8f}", "term", f"{c[k]:+.11g}")
    return np.sum(c[exact]), np.sum(c[~exact]), len(c)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=Path("ordinates.npz"))
    ap.add_argument("--compare", action="store_true")
    ap.add_argument("--leaders", type=int, default=0)
    args = ap.parse_args()
    if args.compare:
        ticks, scale = load_table(args.data)
    for T, V in [(6000, 500), (22000, 2000), (65000, 6000)]:
        tests = [(3, 5, 1, 0), (3, 5, -1, 0), (6, 5, 1, 0), (9, 5, 1, 0)]
        if T == 65000:
            tests += [(3, 5, 1, b) for b in (1, 2, 3, 4, 6)]
            tests += [(n, n+2, 1, 0) for n in (11, 17, 19, 23, 29, 41, 53, 59, 71)]
        if args.compare:
            seen = fast_readings(ticks, scale, T, V, tests)
        for k, test in enumerate(tests):
            exact, nearby, size = spectrum(T, V, *test, show=args.leaders)
            ref = target(*test[:3])*exp(-test[3]**2/4)
            err = abs(seen[k][0]-exact-nearby) if args.compare else float("nan")
            cross = cross_term(T, V, *test)
            check = abs(cross-cross_term(T, V, *test, nodes=384))
            residual = abs(seen[k][0]-exact-nearby-cross) if args.compare else float("nan")
            print("expanded", T, *test, "pairs", size, "width shift",
                  f"{exact.real-ref:+.10g}", "other", f"{nearby:+.11g}",
                  "total", f"{exact+nearby:+.12g}", "error", f"{err:.6g}", "cross", f"{cross:+.10g}",
                  "quad", f"{check:.5g}", "refined", f"{residual:.6g}")


if __name__ == "__main__":
    main()
