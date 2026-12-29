"""Finite, reproducible checks for the three midpoint notes.

Create the table first with make_ordinates.py. No files are downloaded.
The Gaussian experiment is a finite sum, not an error bound for a limit.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import exp, gcd, log, pi, sqrt
from pathlib import Path
import numpy as np


def base(j):
    """Base prime of j, or zero for a non-prime-power."""
    if j < 2:
        return 0
    p = 2
    while p*p <= j and j % p:
        p += 1
    if p*p > j:
        return j
    while not j % p:
        j //= p
    return p if j == 1 else 0


def check_resonances(bound=120):
    """Separate calculations with rationals, no numerical frequencies."""
    freqs = [Fraction(m) for m in range(2, bound+1) if base(m)]
    freqs = freqs + [1/u for u in freqs]
    d = defaultdict(set)
    for f, g in product(freqs, repeat=2):
        d[f*g].add((f, g))
    count = yes = 0
    for n, m in product(range(2, bound+1), repeat=2):
        if gcd(n, m) != 1:
            continue
        for w in (Fraction(m), Fraction(1, m)):
            expected = {(n, w), (w, n)} if base(n) and base(m) else set()
            if d[n*w] != expected:
                raise AssertionError((n, w, d[n*w], expected))
            count += 1
            yes += bool(expected)
    print("resonance sets", count, "nonempty", yes)


def load_table(path):
    with np.load(path, allow_pickle=False) as q:
        ticks = q["ticks"]
        scale = int(q["scale"])
        if (int(q["height"]) != 130000 or int(q["eps_ticks"]) != 2
                or scale != 10**13 or len(ticks) != int(q["count"])
                or len(ticks) != 184917 or not np.all(np.diff(ticks) > 4)):
            raise ValueError("unexpected zero table")
    return ticks, scale


def window(ticks, scale, T, V):
    if T-10*V < 0 or T+10*V > 130000:
        raise ValueError("window outside zero table")
    x = ticks - T*scale
    if np.any(np.abs(np.abs(x)-10*V*scale) <= 2):
        raise ArithmeticError("ambiguous height cutoff")
    return ticks[np.abs(x) < 10*V*scale]


def hhat(v):
    # h(d) = d^4 exp(-d^2/2) / (3 sqrt(2 pi)).
    return exp(-v*v/2)*(1-2*v*v+v**4/3)


def target(n, m, sign):
    if n < 2 or m < 2 or gcd(n, m) != 1:
        raise ValueError((n, m))
    if not (base(n) and base(m)):
        return 0.0
    v = (log(n)-sign*log(m))/2
    return (sign*log(n)*log(m)*log(base(n))*log(base(m))
            *hhat(v)/sqrt(n*m))


def rows_for_window(ticks, scale, T, V):
    z = window(ticks, scale, T, V)
    distance = 14*scale
    amp = 4*pi**1.5 / (3*sqrt(2*pi)*V)
    for k in range(1, len(z)):
        diff = z[k:] - z[:-k]
        if np.any(np.abs(diff-distance) <= 4):
            raise ArithmeticError("ambiguous gap cutoff")
        keep = diff < distance
        if not keep.any():
            break
        d = diff[keep].astype(float)/scale
        d2 = d*d
        t = (z[k:][keep]+z[:-k][keep]-2*T*scale).astype(float)/(2*scale)
        a = amp*np.exp(-(t/V)**2-d2/(4*V*V)-d2/2)*d2
        yield t, a*(12-9*d2+d2*d2), a*d2


def fast_readings(ticks, scale, T, V, tests):
    # The small detuning b/V is removed only from the center phase.
    data = list(rows_for_window(ticks, scale, T, V))
    s, a, c = (np.concatenate(x) for x in zip(*data))
    del data
    print("T,V,unordered pairs", T, V, len(s))
    res = []
    for n, m, sign, b in tests:
        lam = log(n)+sign*log(m)
        v = lam+b/V
        angle = v*s + lam*T
        w = a+(v*v/4)*c
        value = complex(np.sum(w*np.cos(angle)), np.sum(w*np.sin(angle)))
        predicted = target(n, m, sign)*exp(-b*b/4)
        res.append((value, predicted))
        print("mode", n, m, sign, b, "real, imag, line, distance",
              *(f"{x:.10g}" for x in
                (value.real, value.imag, predicted, abs(value-predicted))))
    return res


def enclose(ticks, scale, T, V):
    """Independent index order and ball arithmetic for four finite sums."""
    from flint import arb, ctx
    ctx.prec = 92
    z = list(map(int, window(ticks, scale, T, V)))
    ys = [arb(x, 2)/scale for x in z]
    tests = [(3, 5, 1), (3, 5, -1), (6, 5, 1), (9, 5, 1)]
    ls = [arb(n).log()+s*arb(m).log() for n, m, s in tests]
    factors = [v*v/4 for v in ls]
    re = [arb(0) for v in ls]
    im = [arb(0) for v in ls]
    pi0 = arb.pi()
    const = 4*pi0/(3*arb(2).sqrt()*V)
    cnt = 0
    wt = [(-((y-T)/V)**2/2).exp() for y in ys]
    for i, x in enumerate(z):
        for j in range(i+1, len(z)):
            diff = z[j]-x-14*scale
            if abs(diff) <= 4:
                raise ArithmeticError("ambiguous gap cutoff")
            if diff > 0:
                break
            cnt += 1
            p = (ys[j]+ys[i])/2
            d2 = (ys[j]-ys[i])**2
            u = const*wt[j]*wt[i]*(-d2/2).exp()*d2
            v = u*(12-9*d2+d2*d2)
            w = u*d2
            for k, lam in enumerate(ls):
                sn, cs = (lam*p).sin_cos()
                coeff = v+factors[k]*w
                re[k] += coeff*cs
                im[k] += coeff*sn
    print("ball computation T,V,pairs", T, V, cnt)
    for i, test in enumerate(tests):
        print(test, re[i], im[i], "comparison (float)", target(*test))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=Path("ordinates.npz"))
    ap.add_argument("--balls", action="store_true")
    ap.add_argument("--exact-only", action="store_true")
    args = ap.parse_args()
    check_resonances()
    if args.exact_only:
        return
    ticks, scale = load_table(args.data)
    if args.balls:
        enclose(ticks, scale, 65000, 6000)
        return
    for t, v in ((6000, 500), (22000, 2000), (65000, 6000)):
        tests = [(3, 5, 1, 0), (3, 5, -1, 0), (6, 5, 1, 0), (9, 5, 1, 0)]
        if t == 65000:
            tests += [(3, 5, 1, b) for b in (1, 2, 3, 4, 6)]
            tests += [(n, n+2, 1, 0) for n in (11, 17, 19, 23, 29, 41, 53, 59, 71)]
        fast_readings(ticks, scale, t, v, tests)


if __name__ == "__main__":
    main()
