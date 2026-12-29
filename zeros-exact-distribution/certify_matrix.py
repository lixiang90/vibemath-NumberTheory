"""Interval and a posteriori checks for the default matrix_lab experiment.

Use --fresh-window 4 for a complete run without a precomputed ordinate file.
The matrix inverse is only a proposal. It is rounded to a dyadic matrix
and all subsequent checks use real/complex ball arithmetic.
"""
import argparse
from math import isqrt
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from threadpoolctl import threadpool_limits
from flint import acb, acb_mat, arb, arb_mat, ctx
from midpoint_lab import load_table
from matrix_lab import kernel, on_window, positions

N, X, T, B, C, R, Z = 5000, 4096, 65000, 3200, 80, 4000, 13


def max_upper(items):
    return max(x.upper() for x in items)


def exact_proposal(x, k):
    # A dyadic row for each of the requested (non-buffer) positions.
    with threadpool_limits(limits=1):
        approx = cho_solve(cho_factor(kernel(x, B, C)), np.eye(len(x)))[:k]
    scale = 2**48
    return arb_mat([[arb(round(float(v)*scale))/scale for v in row]
                    for row in approx])


def max_row_norm(m):
    return max_upper(sum(abs(m[i,j]) for j in range(m.ncols()))
                     for i in range(m.nrows()))


def check_matrix(H, x, logs, k):
    m = len(x)
    G = arb_mat(m, m)
    for i in range(m):
        G[i, i] = 1
        for j in range(i):
            u = logs[i]-logs[j]
            G[i, j] = G[j, i] = (B*u).sinc()*(-((C*u)**2)/2).exp()
    E = H*G
    for i in range(k):
        E[i, i] -= 1
    row, resid = max_row_norm(H), max_row_norm(E)
    HH = arb_mat([[abs(H[i,j]) for j in range(m)] for i in range(k)])
    # For every j>N use log j <= 10 j/N and ignore all divisibility.
    bound = []
    for a, t in zip(x, logs):
        dist = arb(N).log()-t
        cutoff = arb(1) if a == N else arb(1).min(1/(B*dist))
        bound.append([2000*cutoff*(-((C*dist)**2)/2).exp()])
    y = HH*arb_mat(bound)
    boundary = max_upper(y[i,0] for i in range(k))
    error = resid*arb(N).log()+boundary+row*arb("1e-13")
    print("row norm, residual, outside, total", row, resid, boundary, error, flush=True)
    if not error < arb("1.75e-6"):
        raise ArithmeticError("analytic error budget")
    return error


def solve_from_zeros(H, x, logs, diffs, scale, k):
    h = arb(2).sqrt()*C
    pi = arb.pi()
    freqs = []
    for u in diffs:
        v = arb(int(u), 2)/scale
        z = acb(v, -arb(1)/2)/h
        weight = pi/(2*B)*((B/h+z).erf()+(B/h-z).erf())
        freqs.append((v, weight))
    out = []
    tic = monotonic()
    for i, (a, t) in enumerate(zip(x, logs)):
        total = acb(0)
        for v, weight in freqs:
            sn, cs = (v*t).sin_cos()
            total += acb(cs, sn)*weight
        out.append([-arb(int(a)).sqrt()*total])
        if (i+1) % 200 == 0:
            print("interval rows", i+1, "seconds", round(monotonic()-tic, 2), flush=True)
    reduced = acb_mat(H)*acb_mat(out)
    recovered = [acb(0) for _ in range(X+1)]
    for i in range(k):
        recovered[x[i]] = reduced[i, 0]*acb(0, T*logs[i]).exp()
    return recovered


def applications(labels, powers):
    # Input is the classified data. This stage does not read the check sieve.
    from math import gcd
    flags = set(labels)
    twin = [p for p in labels if p+2 in flags]
    gc = {u:sum(p <= u//2 and u-p in flags for p in labels)
          for u in range(4, X+1, 2)}
    print("twin count", len(twin), "last", twin[-3:], "goldbach min",
          min(gc.values()), "at X", gc[X], "interval min",
          min((gc[u],u) for u in range(X//2, X+1, 2)), flush=True)
    wt = [arb(0) for _ in range(X+1)]
    for p in labels:
        u = p
        while u <= X:
            wt[u] = arb(p).log()
            u *= p
    if {i for i,v in enumerate(wt) if v > 0} != set(powers):
        raise ArithmeticError("power consistency")
    # Integer endpoints, rigorous real balls. No argmax certification needed.
    total = arb(0)
    for q in range(1, 257):
        units = [a for a in range(q) if gcd(a, q) == 1]
        inv = arb(1)/len(units)
        best = arb(0)
        for a in units:
            prefix = arb(0)
            for n in range(a or q, X+1, q):
                if wt[n] > 0:
                    best = best.max(abs(prefix-(n-1)*inv))
                    prefix += wt[n]
                    best = best.max(abs(prefix-n*inv))
            best = best.max(abs(prefix-X*inv))
        total += best
        if q in (32,64,69,128,256):
            if not total.rad() < arb("1e-18"):
                raise ArithmeticError("wide EH interval")
            print("EH q <=", q, "total", total, "ratio", total/X)


def fresh_window(jobs):
    # Count both ends on intervals, so a zero at an endpoint is not silently included.
    from concurrent.futures import ProcessPoolExecutor
    from make_ordinates import SCALE, ordinate_batch
    lo, hi = [(arb(y, "1e-6")).zeta_nzeros().unique_fmpz() for y in (T-R, T+R)]
    if lo is None or hi is None:
        raise ArithmeticError("ambiguous zero count")
    lo, hi = int(lo), int(hi)
    print("endpoint counts", lo, hi, flush=True)
    tasks = [(j, min(512, hi+1-j)) for j in range(lo+1, hi+1, 512)]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        ticks = np.array([t for a in pool.map(ordinate_batch, tasks) for t in a], dtype=np.int64)
    if len(ticks) != hi-lo or not np.all(np.diff(ticks) > 4):
        raise ArithmeticError("bad ordering or count")
    diffs = on_window(ticks, SCALE, T, R)
    if len(diffs) != hi-lo:
        raise ArithmeticError("bad range")
    return diffs, SCALE


def main(path, jobs):
    ctx.prec = 104
    ctx.threads = 1
    if jobs:
        d, scale = fresh_window(jobs)
    else:
        ticks, scale = load_table(path)
        d = on_window(ticks, scale, T, R)
    x = positions(N, Z)
    k = int(np.count_nonzero(x <= X))
    logs = [arb(int(a)).log() for a in x]
    print("locations, requested, ordinates", len(x), k, len(d), flush=True)
    H = exact_proposal(x, k)
    error = check_matrix(H, x, logs, k)
    recovered = solve_from_zeros(H, x, logs, d, scale, k)
    # No prime list above 13 has been used. A true power can be recognized
    # without testing its base for primality.
    proper = set()
    for i in range(2, isqrt(X)+1):
        p = i*i
        while p <= X:
            proper.add(p)
            p *= i
    labels = []
    powers, zeros = [], []
    threshold = arb(2).log()/2
    for n in range(2, X+1):
        re = recovered[n].real
        if re-error > threshold:
            powers.append(n)
            if n not in proper:
                labels.append(n)
        elif re+error < threshold:
            zeros.append(n)
        else:
            raise ArithmeticError("indeterminate at %d" % n)
    print("classified before comparison", len(labels), len(powers), len(zeros), flush=True)

    applications(labels, powers)
    # Independent exact check only after classification.
    from matrix_lab import truth
    _, primes = truth(X)
    if labels != np.flatnonzero(primes).tolist():
        raise AssertionError("prime labels")
    exact = [arb(0) for _ in range(X+1)]
    for p in labels:
        v = p
        while v <= X:
            exact[v] = arb(p).log()
            v *= p
    if powers != [j for j in range(2,X+1) if exact[j] > 0]:
        raise AssertionError("power labels")
    print("interval finite comparison",
          max_upper(abs(y-z) for y,z in zip(recovered, exact)), flush=True)
    for n in (2021, 2027, 2029, 2209, 3581, 3583, 3599, 4001, 4003, 4096):
        print("finite", n, recovered[n])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=Path("ordinates.npz"))
    ap.add_argument("--fresh-window", type=int, default=0, metavar="JOBS",
                    help="compute just the required zeros with JOBS workers; ignore --data")
    args = ap.parse_args()
    main(args.data, args.fresh_window)
