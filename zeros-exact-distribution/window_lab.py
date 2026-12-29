"""Gaussian interpolation checks at finite zeta windows.

No prime table above the indicated small cutoff enters the zero weights.
The arithmetic comparison is done after each transform has been computed.
"""
import argparse
from math import comb, log, log1p, pi, sqrt, prod
from pathlib import Path
import numpy as np
from midpoint_lab import load_table, base


def small_table(z):
    primes = []
    for m in range(2, z+1):
        if all(m % p for p in primes if p*p <= m):
            primes.append(m)
    return primes


def candidate(m, primes):
    if m < 2:
        return False
    for p in primes:
        if m % p == 0:
            while m % p == 0:
                m //= p
            return m == 1
    return True


def local_offsets(n, H, primes):
    return [d for d in range(-H, H+1) if d and candidate(n+d, primes)]


def coefficients(n, s, ds, high=False):
    if high:
        from flint import arb
        one = arb(1)
        invs = [arb(s)/(n*(arb(1)+arb(d)/n).log()) for d in ds]
    else:
        one = 1.
        invs = [s/(n*log1p(d/n)) for d in ds]
    p = [one]
    for a in invs:
        p = [p[0]]+[p[j]-a*p[j-1] for j in range(1, len(p))]+[-p[-1]*a]
    evens = [prod(range(1, j, 2)) for j in range(0, len(p), 2)]
    q = [sum(p[j]*comb(j, k)*evens[(j-k)//2]
             for j in range(k, len(p), 2)) for k in range(len(p))]
    return p, q


def gauss_read(y, n, T, s, q):
    h = s/n
    z = h*(.5+1j*(y-T))
    poly = np.polynomial.polynomial.polyval(z, q)
    kernel = sqrt(2*pi*n)*h*poly*np.exp(.5*z*z+1j*log(n)*y)
    return -np.sum(kernel), np.sum(np.abs(kernel))


def arith(n, T, s, p, H):
    # Finite verification only. The local sieve is not used in this function.
    v = np.arange(max(2, n-4*H), n+4*H+1)
    lam = np.array([log(base(int(j)) or 1) for j in v])
    u = np.log1p((v-n)/n)
    w = n*u/s
    return np.sum(lam*np.exp(-.5*w*w-1j*T*u)*np.polynomial.polynomial.polyval(w, p))


def enclosed(ticks, scale, n, T, s, ds, radius):
    from flint import arb, acb, ctx
    ctx.prec = 118
    p, q = coefficients(n, s, ds, high=True)
    h, ln = arb(s)/n, arb(n).log()
    c = (2*arb.pi()*n).sqrt()*h
    total = acb(0)
    for x in ticks:
        if abs(int(x)-T*scale) >= radius*scale:
            continue
        g = arb(int(x), 2)/scale
        z = acb(h/2, (g-T)*h)
        poly = acb(q[-1])
        for a in reversed(q[:-1]):
            poly = poly*z+a
        total -= c*poly*(z*z/2+acb(0, ln*g)).exp()
    return total


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=Path("ordinates.npz"))
    ap.add_argument("--balls", action="store_true")
    ap.add_argument("--polish", action="store_true",
                    help="compute coefficients in Arb before floating Horner")
    ap.add_argument("--T", type=int, default=65000)
    ap.add_argument("--H", type=int, default=80)
    ap.add_argument("--s", type=int, default=6)
    ap.add_argument("--small", type=int, default=13)
    ap.add_argument("--radius", type=int, default=12000)
    ap.add_argument("--n", nargs="+", type=int,
                    default=[1009, 1019, 1021, 1331, 2021, 2027, 2029, 2209,
                             3001, 3011, 3125, 3581, 3583, 3599, 4001, 4003, 4096])
    args = ap.parse_args()
    T, H, s, radius = args.T, args.H, args.s, args.radius
    if min(H, s, radius) <= 0 or T-radius <= 0 or T+radius > 130000:
        raise ValueError("invalid cutoff")
    ticks, scale = load_table(args.data)
    dist = np.abs(ticks-T*scale)
    if np.min(np.abs(dist-radius*scale)) <= 2:
        raise ArithmeticError("ambiguous cutoff")
    keep = ticks[dist < radius*scale]
    ys = keep.astype(float)/scale
    primes = small_table(args.small)
    print("T H s radius zeros small", T, H, s, radius, len(ys), primes)
    for n in args.n:
        if n <= H+1:
            raise ValueError("use a center larger than H+1")
        ds = local_offsets(n, H, primes)
        p, q = coefficients(n, s, ds)
        if args.polish:
            from flint import ctx
            ctx.prec = 180
            u, v = coefficients(n, s, ds, high=True)
            p, q = [float(a.mid()) for a in u], [float(a.mid()) for a in v]
        value, cost = gauss_read(ys, n, T, s, q)
        naive, _ = gauss_read(ys, n, T, s, [1.])
        ref = log(base(n) or 1)
        a = arith(n, T, s, p, H)
        vals = [value.real, value.imag, ref, abs(value-ref), abs(naive-ref),
                abs(value-a), cost]
        print("row", n, len(ds), *(f"{x:.11g}" for x in vals), flush=True)
        if args.balls:
            print("ball", n, enclosed(keep, scale, n, T, s, ds, radius), flush=True)


if __name__ == "__main__":
    main()
