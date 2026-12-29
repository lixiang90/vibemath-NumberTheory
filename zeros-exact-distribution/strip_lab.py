"""Independent tests of the two-strip Mellin transform.

python -B strip_lab.py
python -B strip_lab.py --zeros certified_brackets.json
Make the optional file using distance_lab.py --save certified_brackets.json.
Use Python 3.11+, numpy, scipy and sympy. The last test also needs python-flint.
The contour and inverse-transform computations are numerical diagnostics.
"""
import argparse
from math import log, pi, sqrt
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.interpolate import CubicSpline


def algebra():
    import sympy as s
    w, R, x, y = s.symbols("w R x y", real=True)
    H = (R*w/(R+w) - 3*w/(1+w)**2 + 2*w/(1+w)**3
         - 3*s.I*w**2/(1+w)**2 + w**2/(R*(1+w)**2))
    H0 = (w**3*(w+3)/(1+w)**3 + (1/R-3*s.I)*w**2/(1+w)**2
          - w**2/(R+w))
    hx = x**3*((R**2+1)*x + 3*R**2-2*R+1)/(R*(R+x)*(1+x)**3)
    hy = (2*y**3*(3*(1+y**2)-4*y)/(1+y**2)**3 + R*y**2/(R**2+y**2)
          - y**2*(1-y**2)/(R*(1+y**2)**2))
    for r in (H-H0, H.series(w, 0, 3).removeO()+3*s.I*w**2,
              s.re(H.subs(w, x))-hx, s.re(H.subs(w, s.I*y))-hy):
        assert s.cancel(r) == 0
    print("symbolic checks", 4)


def parameters(L, D):
    ell = log(L)
    assert ell*ell <= D <= L/2
    R = 1024*L/D
    a = sqrt(ell/D)
    return ell, R, a, log(R/a)/pi


def make_phi(L, D, C):
    ell, R, a, T = parameters(L, D)

    def h(w, e):
        return (w**3*(w+3)/(1+w)**3+(1/R-3j*e)*w**2/(1+w)**2
                - w**2/(R+w))

    def phi(s):
        v = np.exp(1j*pi*(s-.5))
        return C*ell*(s-1)**2-D/128*(h(a*v, 1)+h(a/v, -1))

    return phi, T


def saddle(L, D, C=10):
    phi, T = make_phi(L, D, C)
    ell = log(L)
    # Cauchy derivatives by a discrete circular average.
    w = np.exp(2j*pi*np.arange(64)/64)
    def derivative(s, j):
        v = phi(s+.05*w)
        return (v/w**j).mean().real*(1 if j == 1 else 2)/.05**j
    ratios = []
    logmins = []
    for f in (-.25, -.125, 0.):
        u = f*C*ell
        s0 = brentq(lambda s: derivative(s, 1)-u, .75, 1.)
        v = derivative(s0, 2)
        p0 = phi(s0).real
        assert v > 0
        def density(z):
            t = z/sqrt(v)
            return np.exp(phi(s0+1j*t)-p0-1j*t*u).real
        val, err = quad(density, 0., 16., epsabs=1e-12, epsrel=1e-12)
        ratio = val*sqrt(2/pi)
        ratios.append(ratio)
        logmins.append((1-s0)*u+p0-.5*log(2*pi*v)+log(ratio))
        assert err < 1e-9 and logmins[-1] > -C*ell
    # Gaussian removed. The large negative logarithm is kept in log scale.
    worst = -np.inf
    for e in (-1, 1):
        a = np.arange(1001)/1000 + 1j*e*T
        worst = max(worst, max(phi(a).real+C*ell*T*T)/L)
    assert worst < -3.
    print("saddle", L, D, "T", "%.6f"%T, "G/asym", *("%.9f"%r for r in ratios),
          "max log/L", "%.6f"%worst)


def prime_table(L, D, C, t, top):
    # FFT on the line Re s=1 evaluates exp(u) W(exp(u)) on a fine grid.
    phi, _ = make_phi(L, D, C)
    size, step = 65536, 1/64
    a = np.fft.fftfreq(size)*size*step
    ix = np.abs(a) <= 3
    h = np.zeros(size, dtype=complex)
    h[ix] = np.exp(phi(1+1j*a[ix]))
    G = np.fft.fftshift(np.fft.fft(h))*step/(2*pi)
    u = (np.arange(size)-size//2)*2*pi/(size*step)
    assert max(abs(G.imag)) < 1e-11
    interp = CubicSpline(u, G.real)
    yes = np.ones(top+1, bool)
    yes[:2] = False
    for p in range(2, int(sqrt(top))+1):
        if yes[p]:
            yes[p*p::p] = False
    primes = np.flatnonzero(yes)
    powers, weights = [primes], [np.log(primes)]
    for p in primes[primes <= int(sqrt(top))].tolist():
        b = p*p
        while b <= top:
            powers.append([b])
            weights.append([log(p)])
            b *= p
    n = np.concatenate(powers)
    z = np.log(n)-L
    return n, np.concatenate(weights)*np.exp((-1-1j*t)*z)*interp(z)


def contours(cache):
    from flint import acb, arb, acb_series, ctx, dirichlet_char
    from distance_lab import build_tables, Q_LIST
    tables = build_tables(cache)
    ctx.prec = 96
    L, D, C, t = 4., 2., 10., 4.
    phi, T = make_phi(L, D, C)
    n, b = prime_table(L, D, C, t, 2**23)
    cuts = (2**15, 2**19, 2**23)
    ell = arb(L).log()
    R, a, ii = arb(1024*L/D), (ell/D).sqrt(), acb(0, 1)
    def hc(w, sign):
        return (R*w/(R+w) - 3*w/(1+w)**2 + 2*w/(1+w)**3
                - 3*sign*ii*w**2/(1+w)**2 + w**2/(R*(1+w)**2))
    def kernel(s):
        v = (ii*arb.pi()*(s-.5)).exp()
        ph = C*ell*(s-1)**2-D/128*(hc(a*v, 1)+hc(a/v, -1))
        return (ph+L*(s+ii*t)).exp()/(2*arb.pi()*64)
    grids = []
    for sigma in (-.125, 1.125):
        ss = [acb(sigma, j/64) for j in range(-192, 193)]
        grids.append([(s+ii*t, kernel(s)) for s in ss])
    def integral(chi, grid):
        sm = acb(0)
        for z, v in grid:
            w = acb_series([z, 1], 2).dirichlet_l(chi)
            sm -= v*w[1]/w[0]
        return complex(sm)
    per = [0.] * len(cuts)
    err = uncut = bare = trunc = 0.
    count = 0
    for q in Q_LIST:
        sums = []
        for limit in cuts:
            j = n <= limit
            res = n[j] % q
            sums.append(np.bincount(res, b[j].real, minlength=q)
                        + 1j*np.bincount(res, b[j].imag, minlength=q))
        chars = []
        measures = []
        for m in range(2, q):
            chi = dirichlet_char(q, m)
            ch = np.array([complex(chi(x)) for x in range(q)])
            chars.append(ch[1:])
            g = tables[q, m]
            # The critical-line bound gives < 1e-375 per omitted point.
            g = g[abs(g-t) <= 8]
            near = abs(g-t) <= T
            count += int(near.sum())
            v = -np.exp(L*(.5+1j*g)+phi(.5+1j*(g-t)))
            assert np.isfinite(v).all()
            window = v[near].sum()
            left, right = (integral(chi, grid) for grid in grids)
            residue0 = -np.exp(phi(-1j*t)) if chi.parity() == 0 else 0.
            assert np.isfinite([left, right, residue0]).all()
            err = max(err, abs(left+window+residue0-right))
            trunc = max(trunc, abs(v[~near]).sum())
            uncut = max(uncut, abs(left+v.sum()+residue0-right))
            bare = max(bare, abs(window-right))
            measures.append([np.dot(ch, s)-right for s in sums])
        diff = np.array(chars).conj().T @ np.array(measures)/(q-1)
        per = np.maximum(per, abs(diff).max(axis=0))
    print("contours", len(tables), "window zeros", count, "bare", bare,
          "with correction", err, "wide", uncut, "outside l1", trunc)
    print("primitive AP truncation", list(zip(cuts, per.tolist())))
    assert err < 1e-8 and uncut < 1e-8 and per[-1] < 1e-3


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--zeros", help="optional dyadic brackets from distance_lab.py")
    args = parser.parse_args()
    algebra()
    for length in (1e3, 1e6, 1e12):
        for gap in (log(length)**2, length/2):
            saddle(length, gap)
    if args.zeros:
        contours(args.zeros)
