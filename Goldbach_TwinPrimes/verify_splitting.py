"""Finite checks for XLIX-LIV. Python 3.10+, NumPy, mpmath. No tables of conjectural constants."""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import combinations, product
from math import prod, isqrt, exp, tanh, factorial

import numpy as np
from mpmath import stieltjes


def smallest(n):
    # Prime entries equal their index.
    s = np.arange(n + 1, dtype=np.int32)
    for p in range(2, isqrt(n) + 1):
        if s[p] == p:
            q = s[p*p::p]
            q[q == np.arange(p*p, n + 1, p)] = p
    return s


def factors(n, s):
    a = []
    while n > 1:
        p = int(s[n])
        j = 0
        while n % p == 0:
            j += 1
            n //= p
        a.append((p, j))
    return a


def conv(a, b):
    n = len(a) - 1
    c = [0] * (n + 1)
    for d in range(1, n + 1):
        if a[d]:
            for j in range(1, n // d + 1):
                if b[j]:
                    c[j*d] += a[d] * b[j]
    return c


def exact(n, r):
    s = smallest(n)
    div = [[] for _ in range(n + 1)]
    for i in range(1, n + 1):
        for j in range(i, n + 1, i):
            div[j].append(i)
    mu, lam, log = [[0] * (n + 1) for _ in range(3)]
    for i in range(1, n + 1):
        a = factors(i, s)
        mu[i] = (-1)**len(a) if all(j == 1 for p, j in a) else 0
        log[i] = sum((1 + p % 17) * j for p, j in a)
        if len(a) == 1:
            lam[i] = 1 + a[0][0] % 17
    c2 = conv(lam, lam)
    c3 = conv(c2, lam)
    lam2 = conv(mu, [j*j for j in log])
    mixed = conv(lam, lam2)
    for i in range(1, n + 1):
        assert lam2[i] == log[i] * lam[i] + c2[i]
        target = sum(mu[d]*(log[i] + 2*log[d])*log[i//d]**2 for d in div[i])
        assert target == lam[i]*log[i]**2 - 2*c3[i] == log[i]*lam2[i] - 2*mixed[i]

    # Rational formal powers. U and H need neither floating point nor zeta evaluation.
    u = [F(1)] * (r + 1)
    h = [F(0)] * (r + 1)
    for i in range(2, r + 1):
        a = factors(i, s)
        u[i] = prod(F(3 + p % 7, 2 + p % 7)**j for p, j in a)
        if len(a) == 1:
            h[i] = (u[i] - 1/u[i]) / a[0][1]
    layer = h
    odd = [F(0)] * (r + 1)
    for k in range(1, r.bit_length()):
        if k % 2:
            for i in range(1, r + 1):
                odd[i] += F(layer[i], factorial(k))
        layer = conv(layer, h)
    for i in range(1, r + 1):
        left = sum(mu[d]*(u[i//d]/u[d] - u[d]/u[i//d]) for d in div[i])/2
        assert odd[i] == left and odd[i] >= h[i]
    print("Selberg/cubic", n, "rational odd", r, "positive tail", sum(a > b for a, b in zip(odd, h)))

    # Deliberately tiny bands test ties and several divisors from one band.
    bands = [(5, 7), (11, 13), (17, 19), (23, 29), (31, 37), (41, 43)]
    occupied = [tuple(sum(i % p == 0 for p in z) for z in bands) for i in range(n + 1)]
    clean = [all(i % (p*p) for z in bands for p in z) for i in range(n + 1)]
    small = conv(mu, [v if i <= 4 else 0 for i, v in enumerate(log)])
    test = [i % 37 - 18 for i in range(n + 1)]
    for k in (1, 2, 3):
        options = [t for h0 in (0, 1) for t in combinations(range(h0, len(bands), 2), k)]

        def choose(i, add=()):
            return next((t for t in options if all(occupied[i][j] or j in add for j in t)), ())

        def weight(t, i):
            return F(int(choose(i, t) == t), prod(1 + occupied[i][j] for j in t))

        first = [0] * (n + 1)
        second = [0] * (n + 1)
        third = [0] * (n + 1)
        for t in options:
            for selected in product(*(bands[j] for j in t)):
                a = prod(selected)
                for b in range(1, n // a + 1):
                    i = a*b
                    if not clean[i]:
                        continue
                    w = weight(t, b)
                    first[i] += w
                    second[i] += (-1)**k * w * small[b]
                    third[i] += (-1)**k * sum(weight(t, d)*mu[d]*test[b//d] for d in div[b])
        total = good = ties = nonzero = 0
        for i in range(1, n + 1):
            if not clean[i]:
                continue
            g = int(bool(choose(i)))
            direct = sum(mu[q]*test[i//q] for q in div[i] if choose(q))
            assert first[i] == g and second[i] == g*small[i] and third[i] == direct
            total += 1
            good += g
            nonzero += direct != 0
            ties += any(occupied[i][j] > 1 for j in choose(i))
        print("marks", k, "clean", total, "marked", good, "ties", ties, "nonzero q-sum", nonzero)


def local_prediction(x, h, ps, ss):
    # Constants in LV. Stieltjes gamma_1 uses the conventional alternating sign.
    gamma = float(stieltjes(0))
    c = gamma
    e = gamma*gamma + 2*float(stieltjes(1))
    u = 0.
    sigma = 1.
    for p in map(int, ps):
        l = np.log(p)/(p-1)
        dl = -p*l*l
        if h % p == 0:
            sigma *= p/(p-1)
            c += l
            e -= dl
        else:
            sigma *= 1 - 1/(p-1)**2
            c -= l/(p-2)
            e += dl/(p-2)
            u -= (p-1)*(l/(p-2))**2
    grid, weights = np.polynomial.legendre.leggauss(32)
    j = np.log(x*(1.5+grid/2))
    prefactor = 3*x*sigma/ss
    first = prefactor*np.dot(weights, c/j)
    second = -prefactor*np.dot(weights, (c*c + e + u)/j**2)
    return c, first, second


def samples(x):
    s = smallest(2*x + 2)
    primes = np.nonzero(s == np.arange(len(s), dtype=np.int32))[0][2:]
    p = primes[primes > 2].astype(np.float64)
    base = 2 * np.prod(1 - (1/(p - 1))**2)
    print("X", x, "finite S(2)", "%.12f" % base)
    candidates = np.arange(x, 2*x+3, dtype=np.int32)
    mset = candidates[s[candidates] > 13]
    assert np.array_equal(mset[s[mset] == mset], primes[primes >= x])
    for label, n, m, ss in [("twin", mset - 2, mset, x*base),
                              ("sum", 3*x - mset, mset, 2*x*base)]:
        mask = (x < n) & (n <= 2*x)
        n, m = n[mask], m[mask]
        j, lm = np.log(n.astype(float)), np.log(m.astype(float))
        lm[s[m] != m] = 0
        prime = s[n] == n
        repeat = np.zeros_like(prime)
        terms = [1., 4., 16., 64.]
        omega = np.zeros_like(n)
        logs = np.ones_like(j)
        factors_t = [np.ones_like(j) for _ in terms]
        rem = n.copy()
        # delta = log(n/rad(n)), computed without subtraction
        delta = np.zeros_like(j)
        while np.any(rem > 1):
            idx = np.nonzero(rem > 1)[0]
            fp = s[rem[idx]]
            lp = np.log(fp.astype(float))
            logs[idx] *= lp
            omega[idx] += 1
            for acc, t in zip(factors_t, terms):
                acc[idx] *= -np.expm1(-t*lp/j[idx])
            rem[idx] //= fp
            tt = rem[idx] % fp == 0
            while np.any(tt):
                ii = idx[tt]
                repeat[ii] = True
                delta[ii] += lp[tt]
                rem[ii] //= fp[tt]
                tt = rem[idx] % fp == 0
        assert np.array_equal(prime, (omega == 1) & ~repeat)
        # Lambda^(*3) using three separate multiplicity cases.
        c3 = np.zeros_like(j)
        c3[omega == 3] = 6 * logs[omega == 3]
        c3[omega == 2] = (3 * logs * delta)[omega == 2]
        idx = omega == 1
        a = np.rint(j[idx] / logs[idx])
        c3[idx] = (a - 1)*(a - 2)/2 * logs[idx]**3
        wt = [2*c3/j**2]
        for acc, t in zip(factors_t, terms):
            b = 1 - 2*tanh(t/2)/t
            v = acc * (1 - np.where(omega % 2, -1., 1.)*np.exp(-t*delta/j))
            v[idx] -= 2*(-np.expm1(-t)) / a
            w = j*v/(t*b*(1 + exp(-t)))
            assert np.max(np.abs(w[prime]), initial=0) < 1.e-10 and w.min(initial=0) > -1.e-10
            w[prime] = 0
            wt.append(w)
        print(label, "pairs", int((prime & (lm > 0)).sum()), "eligible m", int((lm > 0).sum()),
              "T1/S", "%.8f" % (np.sum((lm*j)[prime])/ss))
        for cutoff in (13, 43):
            active = s[m] > cutoff
            low = primes[primes <= cutoff]
            model = prod(float(p)/(p-1) for p in low)
            c, f1, f2 = local_prediction(x, 2 if label == "twin" else 3*x, low, ss)
            m0 = np.sum(j[prime & active])*model/ss
            m3 = np.sum(wt[0][active])*model/ss
            r0 = (np.sum((lm*j)[prime])-np.sum(lm*wt[0]))/ss
            print("model", cutoff, "T W0 gap residual", "%.8f %.8f %.8f %.8f" %
                  (m0, m3, m0-m3, r0-m0+m3))
            print("pole", cutoff, "c, first, second, both, model-both",
                  "%.8f %.8f %.8f %.8f %.8f" % (c, f1, f2, f1+f2, m0-m3-f1-f2))
        for t, w in zip([0.] + terms, wt):
            moment = lm*w/ss
            print("%4g %.8f %.8f %.8f %.8f" % (t, moment.sum(), moment[repeat].sum(),
                  moment[(~repeat) & (omega == 3)].sum(), moment[(~repeat) & (omega >= 5)].sum()))


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("--powers", nargs="*", type=int, default=[14, 17, 20, 22])
    opt = ap.parse_args()
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    exact(20000, 2000)
    for power in opt.powers:
        if not 11 <= power <= 25:
            ap.error("use 11 through 25")
        samples(2**power)
