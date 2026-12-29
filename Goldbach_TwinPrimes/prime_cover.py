"""Numerical tests for the coverage weights on actual primes. Python, NumPy, Numba and mpmath."""
import argparse
import math
import numpy as np
import mpmath as mp
from numba import njit


@njit
def sieve(bound):
    f = np.zeros(bound+1, np.int32)
    for p in range(2, int(math.sqrt(bound))+1):
        if f[p] == 0:
            for k in range(p*p, bound+1, p):
                if f[k] == 0:
                    f[k] = p
    return f


@njit
def table(X, h, sigma, orders, f):
    lo, hi = (X, 2*X) if sigma == 1 else (X//3, 2*X//3)
    rows = np.zeros((len(orders), 15), np.float64)
    logX = math.log(X)
    # At these scales there are at most 10 distinct factors.
    logs = np.empty(1 << 11, np.float64)
    signs = np.empty(1 << 11, np.int64)
    logs[0] = 0.
    signs[0] = 1
    for n in range(lo+1, hi+1):
        m = h+sigma*n
        if m < 2 or f[m] != 0:
            continue
        x = n
        small = n
        big = 1
        w = math.log(m)
        J = math.log(n)
        subsets = 1
        count = 0
        squarefree = True
        while x > 1:
            p = f[x] or x
            small = min(small, p)
            big = p
            count += 1
            x //= p
            while x % p == 0:
                squarefree = False
                x //= p
            a = math.log(p)/J
            assert subsets*2 <= len(logs)
            for j in range(subsets):
                logs[j+subsets] = logs[j]+a
                signs[j+subsets] = -signs[j]
            subsets *= 2
        sign = 1 if count % 2 == 0 else -1
        large = big*big > n
        for i in range(len(orders)):
            r = orders[i]
            V = rows[i]
            V[0] += w
            if count == 1 and big == n:
                V[1] += w*J
            if squarefree and math.log(small) > logX/r:
                V[2] += w
                V[3] += sign*w
                if large:
                    V[4] += w
                    if sign < 0:
                        V[5] += w
            if count == 1:
                continue  # omit all prime powers in the W columns
            P, F = 0., 0.
            for j in range(subsets):
                t = logs[j]
                P += signs[j]*(1.-t)**r
                F += signs[j]*t**r
            D = P-sign*F
            assert -1.e-9 < D <= P-F+1.e-9 and -1.e-9 < P <= 1.+1.e-9
            if squarefree:
                assert abs(D) < 1.e-9
            W = w*J/(r-2)*(P-F)
            V[6] += W
            if large:
                V[7] += W
                V[8] += w*J/(r-2)*D
                if squarefree:
                    V[9] += W
                if count == 2 and not squarefree:
                    V[10] += W
                if math.log(big) > (2./3.)*J:
                    V[11] += W
                if math.log(big) > .75*J:
                    V[12] += W
                if not squarefree:
                    V[13] += W
                V[14] += w*J/(r-2)*(sign*F-F)
    return rows


def local_factors(h, s, primes):
    assert h % 2 == 0
    p = primes
    t = h % p == 0
    S = np.prod(p[t]/(p[t]-1))*np.prod(1.-1./(p[~t]-1)**2)
    alpha = np.full_like(p, -1.)
    alpha[~t] = 1./(p[~t]-2)
    b = np.exp(-s*np.log(p))
    K = np.prod(1.+alpha*(1.-b)/(p-b))
    return S, S*K/(s*float(mp.zeta(1+s)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--power", type=int, default=24, choices=range(16, 27))
    args = parser.parse_args()
    y = 10**6
    power = args.power
    datasets = [(2**(power-4), 2, 1), (2**power, 2, 1),
                (2**power, 2**power, -1), (9699690, 9699690, -1)]
    f = sieve(max(2**(power+1)+2, 9699690, y))
    primes = np.flatnonzero(f[2:y+1] == 0).astype(float) + 2
    print("X h sigma r M/H mu_bias big_rate odd_big_rate T1/(HS) W/(HC) Y/(HC) D/(HC) Ysf/(HC) Y23/(HC) Y34/(HC)")
    for X, h, sigma in datasets:
        L = math.log(X)
        orders = sorted(set((3, int(math.sqrt(L)), int(L**.75), int(L))))
        H = X if sigma == 1 else X/3
        rows = table(X, h, sigma, np.array(orders, np.int64), f)
        for r, row in zip(orders, rows):
            S, C = local_factors(h, r/L, primes)
            assert abs(row[7]-row[8]-row[14]) < 2.e-9*H
            assert abs(row[7]-row[9]-row[13]) < 2.e-9*H
            assert row[2] > 0
            vals = [row[2]/H, *(row[3:6]/row[2]), row[1]/(H*S),
                    *(row[[6,7,8,9,11,12]]/(H*C))]
            print(X, h, sigma, r, *(f"{v:.7f}" for v in vals))


if __name__ == "__main__":
    main()
