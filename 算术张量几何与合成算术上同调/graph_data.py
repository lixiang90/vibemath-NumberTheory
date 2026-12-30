"""Floating-point illustrations of additive graph intersections. Run with Python 3.10+.
Dependencies: numpy (1.26+), scipy (1.12+). See graph-checks.md for interpretation.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import json
import math

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.linalg import toeplitz

from check_graph import mu, phi, ram, units

if not __debug__:
    raise RuntimeError("Checks require Python assertions.")


def bump(x):
    x = np.asarray(x, float)
    z = np.zeros_like(x)
    good = (x > 1) & (x < 2)
    z[good] = np.exp(-1/((x[good]-1)*(2-x[good])))
    return z


KNOTS = np.linspace(1., 2., 2**17+1)
CUM = cumulative_simpson(bump(KNOTS), x=KNOTS, initial=0.)
NORMALIZER = CUM[-1].item()
CUM /= NORMALIZER


def w(x):
    return bump(x)/NORMALIZER


def W(x):
    return w(x/2.)-w(x)


def F(t):
    # -F(t) is the alternating sum w(t/j)/j.
    t = np.abs(t)
    out = np.zeros_like(t, dtype=float)
    for j in range(1, int(np.max(t))+1):
        ix = (t > j) & (t < 2*j)
        out[ix] += (-1)**j*w(t[ix]/j)/j
    return out


def E(t):
    t = np.asarray(t, float)
    assert np.min(t) >= 0
    out = np.zeros_like(t)
    for j in range(1, int(np.max(t))+1):
        out += (-1)**(j+1)*np.interp(t/j, KNOTS, CUM)
    return out


def D(t):
    y = np.abs(t)
    out = np.zeros_like(y, dtype=float)
    for j in range(1, int(np.max(y)*4)+1, 2):
        ix = (2*y < j) & (4*y > j)
        out[ix] += w(j/(2*y[ix]))/y[ix]
    return out


def spectral():
    # Fourier transform grid: t in [-256,256), spacing 1/256.
    n, step = 2**17, 1/256
    x = np.fft.fftfreq(n)*n*step
    y = np.fft.fftfreq(n, step)
    v = np.fft.fft(F(x))*step
    ix = np.abs(y) <= 8.
    err = float(np.max(np.abs(v[ix]-(D(y[ix])-1))))
    assert err < 1.e-7, err
    rows = []
    for q, h in [(8, 32), (16, 64), (32, 128), (32, 512)]:
        a = np.zeros(h+1)
        a[0] = 1.
        for d in range(q+1, 4*q):
            a[d::d] += W(d/q)/q
        b = -sum(np.array([ram(k, i) for i in range(h+1)], float) *
                 F(np.arange(h+1)/(k*q))/(k*q) for k in range(1, h//q+1))
        b[0] = -1.
        assert np.max(np.abs(a+b)) < 1.e-11
        ev = np.linalg.eigvalsh(toeplitz(a))
        rows.append([q, h, round(float(ev[0]), 9), round(float(ev[-1]), 9)])
    # Formula (14), complex sequence, complete and reduced fractions.
    q = 6.
    f = np.exp(1j*np.arange(63)**2)*np.arange(1., 64.)/64
    lhs, rhs, sums = 0., 0., [0.]
    for d in range(1, 800):
        r = np.zeros(d, complex)
        np.add.at(r, np.arange(len(f)) % d, f)
        cols = np.sum(np.abs(r)**2)
        z = d/q
        lhs += (.5*z*np.exp(-.5*z)-z*np.exp(-z))*cols/q
        value = d*cols-sum(sums[i] for i in range(1, d) if d % i == 0)
        sums.append(value)
        rhs += value/(2*q*q*(np.exp(z/2)+1))
    assert abs(lhs-rhs) < 1.e-10
    return dict(fourier_max_err=round(err, 14), integral_F=round(float(v[0].real), 12),
                A_eigenvalues=rows, positive_kernel=[round(float(z), 11) for z in (lhs, rhs)])


def prime_weights(X):
    b = np.ones(X+1, dtype=bool)
    b[:2] = False
    for d in range(2, math.isqrt(X)+1):
        if b[d]:
            b[d*d::d] = False
    f = np.zeros_like(b, float)
    f[b] = np.log(np.flatnonzero(b))
    return f


def common(X, K):
    n = np.arange(X+1)
    bsum = np.zeros(X+1)
    for b in range(1, K+1):
        if not mu(b):
            continue
        coeffs = np.array([mu(b)*ram(b, a)/phi(b) for a in range(b)])
        s = E(n*(K/(b*X)))
        bsum += coeffs[n % b]*(s+s[::-1])
    bsum[0] = 0.
    return bsum


def pairs(f, phi_x, h, sigma):
    X = len(f)-1
    lo, hi = (1, X-h) if sigma == 1 else (1, h-1)
    i = np.arange(lo, hi+1)
    j = h+sigma*i
    H = len(i)
    r = f-phi_x

    def form(u, v):
        return float(u[i] @ v[j])/H

    true = form(f, f)
    single, other, double = form(phi_x, f), form(f, phi_x), form(phi_x, phi_x)
    residual = form(r, r)
    assert abs(true-single-other+double-residual) < 1.e-10
    # Twin prime constant rounded at 14 decimal places.
    series = 2*.66016181584687
    m = h
    for p in range(3, h+1, 2):
        if m % p == 0 and f[p] != 0:
            series *= (p-1)/(p-2)
            while m % p == 0:
                m //= p
    return [round(z, 7) for z in (series, true, single, other, double, residual)]


def lifts(f):
    # Full endpoint, adjacent q. No asymptotic precision is presumed at this X.
    X = len(f)-1
    reports = []
    for q in (193, 200, 210, 223):
        N = (X+q-1)//q
        a = np.array(units(q))
        v = np.arange(1, X+1)
        m = np.bincount(v % q, f[1:], minlength=q)[a]
        diag = np.bincount(v % q, f[1:]**2, minlength=q)[a]
        var, J = [], []
        for p in (37, 41, 43, 47, 53, 59, 61):
            cols = np.bincount(v % (p*q), f[1:], minlength=p*q).reshape(p, q)[:, a]
            assert np.max(np.abs(cols.sum(axis=0)-m)) < 1.e-8
            sq = p*np.sum(cols*cols, axis=0)
            var.append(sq-m*m)
            j = np.zeros(len(a))
            for d in range(q*p, X, q*p):
                z = f[1:-d]*f[d+1:]
                j += 2*p*np.bincount(v[:-d] % q, z, minlength=q)[a]
            assert np.min(var[-1]) >= -1.e-7
            assert np.max(np.abs(j+p*diag-sq)) < 1.e-6
            J.append(j)
        J, var = np.array(J), np.array(var)
        mass_err = np.max(np.abs(m-X/phi(q)))/N
        Wq = np.max(np.median(np.abs(J-J.mean(axis=1, keepdims=True)), axis=0))/N**2
        reports.append([q, N, len(a), round(float(mass_err), 6), round(float(Wq), 6)])
    return reports


def experiment():
    X = 240240
    f = prime_weights(X)
    runs = []
    for K in (16, 64, 128):
        v = common(X, K)
        row = dict(K=K, logY=round(math.log(X/K), 7),
                   energy=round(float((f-v) @ (f-v))/X, 7),
                   twin=pairs(f, v, 2, 1), goldbach=pairs(f, v, X, -1))
        runs.append(row)
    return dict(X=X, primes=int(np.count_nonzero(f)), pairs=runs, lifts=lifts(f))


if __name__ == "__main__":
    print(json.dumps(dict(spectrum=spectral(), data=experiment()),
                     ensure_ascii=True, indent=2, sort_keys=True))
