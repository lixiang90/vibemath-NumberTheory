"""Recover a whole interval with a Gaussian-smoothed box in frequency.

The weights use the generated zeta-ordinate cache and primes <= small.
Only the separate validation step computes a von Mangoldt table.
"""
import argparse
from pathlib import Path
import numpy as np
from scipy.special import erf
from scipy.linalg import cho_factor, cho_solve, eigvalsh
from threadpoolctl import threadpool_limits
from window_lab import small_table, candidate
from midpoint_lab import load_table


def positions(N, small):
    primes = small_table(small)
    return np.array([m for m in range(2, N+1) if candidate(m, primes)])


def on_window(ticks, scale, T, R):
    diff = ticks-T*scale
    if T-R <= 0 or T+R > 130000 or np.min(np.abs(np.abs(diff)-R*scale)) <= 2:
        raise ArithmeticError("window boundary")
    return diff[np.abs(diff) < R*scale]


def kernel(x, B, C):
    u = np.log(x)
    h = u[:, None]-u[None, :]
    return np.sinc(B*h/np.pi)*np.exp(-.5*(C*h)**2)


def column(x, diffs, scale, B, C):
    u = np.log(x)
    y = diffs.astype(float)/scale
    h = (y-.5j)/(np.sqrt(2)*C)
    b = B/(np.sqrt(2)*C)
    amp = np.pi/(2*B)*(erf(b+h)+erf(b-h))
    col = []
    for i in range(0, len(u), 64):
        col.extend(np.exp(1j*np.outer(u[i:i+64], y)) @ amp)
    return -np.sqrt(x)*np.array(col)


def truth(stop):
    flags = np.ones(stop+1, dtype=bool)
    flags[:2] = False
    for p in range(2, int(np.sqrt(stop))+1):
        if flags[p]:
            flags[p*p::p] = False
    answer = np.zeros(stop+1, dtype=float)
    for p in np.flatnonzero(flags):
        power = int(p)
        while power <= stop:
            answer[power] = np.log(p)
            power *= int(p)
    return answer, flags


def trial(data, N, X, T, B, C, R, small, extra=False):
    ticks, scale = data
    x = positions(N, small)
    d = on_window(ticks, scale, T, R)
    G = kernel(x, B, C)
    z = column(x, d, scale, B, C)
    eigen = eigvalsh(G)
    if eigen[0] < 1e-14:
        print("degenerate", N, B, C, R, small, eigen[0])
        return None
    fac = cho_factor(G)
    sol = cho_solve(fac, z)*np.exp(1j*T*np.log(x))
    full = np.zeros(X+1, dtype=complex)
    full[x[x <= X]] = sol[x <= X]
    ref, primes = truth(X)
    err = abs(full-ref)
    est = full.real > np.log(2)/2
    print("fit", N, X, T, B, C, R, small, "rows", len(x), len(d),
          "EV", f"{eigen[0]:.6g}", f"{eigen[-1]:.6g}",
          "maxerr", f"{err.max():.6g}", np.argmax(err),
          "median", f"{np.median(err[x[x<=X]]):.6g}",
          "support misses", np.count_nonzero(est != (ref > 0)), flush=True)
    if extra:
        inv = cho_solve(fac, np.eye(len(x)))[:np.count_nonzero(x <= X)]
        print("inverse row", np.max(np.sum(abs(inv), axis=1)))
        outer = np.arange(N+1, 3*N+1)
        h = np.log(outer[None, :]/x[:, None])
        # Loose bound ignoring all arithmetic support in the omitted interval.
        miss = np.exp(-.5*(C*h)**2)*np.minimum(1, 1/(B*h)) @ np.log(outer)
        print("boundary test", np.max(abs(inv) @ miss))
        for y in [X//2, X*3//4, X-200, X-100, X-50, X]:
            if y > 0:
                print("prefix", y, np.max(err[:y+1]))
    return full


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=Path("ordinates.npz"))
    ap.add_argument("--small", type=int, default=13)
    ap.add_argument("--N", type=int, default=5000)
    ap.add_argument("--X", type=int, default=4096)
    ap.add_argument("--T", type=int, default=65000)
    ap.add_argument("--B", type=int, default=3200)
    ap.add_argument("--C", type=int, default=80)
    ap.add_argument("--R", type=int, default=4000)
    ap.add_argument("--scan", action="store_true")
    args = ap.parse_args()
    data = load_table(args.data)
    if args.scan:
        for B in [2800, 3000, 3200, 3400, 3600]:
            for C in [40, 60, 80, 100]:
                trial(data, args.N, args.X, args.T, B, C, args.R, args.small)
    else:
        trial(data, args.N, args.X, args.T, args.B, args.C, args.R, args.small, True)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
