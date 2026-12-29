"""Compare integer layers, including the odd repeated-label contribution.
Keep prime_cover.py in the same directory. Requires NumPy, Numba and mpmath.
"""
import math
import numpy as np
from numba import njit
from prime_cover import sieve


@njit
def hit3(x, y, z, r):
    return 1.-(1.-x)**r-(1.-y)**r-(1.-z)**r+x**r+y**r+z**r


@njit
def run(X, h, sigma, sp):
    lo, hi = (X, 2*X) if sigma == 1 else (X//3, 2*X//3)
    r = int(math.log(X))
    w = math.log(r)
    assert w-math.sqrt(w) < 3 < w+math.sqrt(w) < 5
    out = np.zeros(10)
    mass = np.zeros(12)
    exponent = np.zeros(12, dtype=np.int64)
    dlog = np.zeros(4096)
    sign = np.ones(4096)
    for n in range(lo+1, hi+1):
        m = h+sigma*n
        if m < 2 or sp[m]:
            continue
        J = math.log(n)
        residual = n
        k, size = 0, 1
        repeat = False
        while residual > 1:
            p = sp[residual] or residual
            e = 0
            while residual % p == 0:
                e += 1
                residual //= p
            repeat = repeat or e >= 2
            assert k < 12
            exponent[k] = e
            mass[k] = math.log(p)/J
            for j in range(size):
                dlog[j+size] = dlog[j]+mass[k]
                sign[j+size] = -sign[j]
            size *= 2
            k += 1
        if k <= 1:
            continue
        scale = J/(r-2)*math.log(m)
        pp, qq = 0., 0.
        for j in range(size):
            pp += sign[j]*(1.-dlog[j])**r
            qq += sign[j]*dlog[j]**r
        if k % 2 == 1:
            qq = -qq
        D = scale*(pp-qq)
        out[0] += D
        if p*p <= n:
            continue
        M = math.log(p)/J
        F = M-.5
        WW = scale*(pp-(-1 if k % 2 else 1)*qq)
        W3, D3 = 0., 0.
        if k == 3:
            a, b, c = exponent[0], exponent[1], exponent[2]
            W3 = 2.*scale*hit3(a*mass[0], b*mass[1], c*mass[2], r)/(a*b*c)
            D3 = W3-2.*scale*qq
        elif k == 2:
            for i in range(2):
                e, t = exponent[i], exponent[1-i]
                for j in range(1, e):
                    W3 += scale*hit3(j*mass[i], (e-j)*mass[i], t*mass[1-i], r)/(j*(e-j)*t)
            D3 = W3
        assert -1.e-7 <= D3 <= D+1.e-7 and D3 <= W3+1.e-7 <= WW+2.e-7
        if not repeat:
            assert abs(D) < 1.e-7 and abs(D3) < 1.e-7
        out[1] += D
        out[2] += D*M
        out[3] += D*F
        out[4] += D3
        out[5] += D3*M
        out[6] += D3*F
        out[7] += W3*F
        out[8] += WW*F
        if repeat:
            out[9] += WW*F
    return out/(hi-lo)


if __name__ == "__main__":
    sp = sieve(2**25+2)
    print("X h r D D> D>M DF D3> D3>M D3F W3F WF repeatedWF")
    for X, h, sigma in ((2**20, 2, 1), (2**22, 2, 1), (2**24, 2, 1),
                        (2**24, 2**24, -1), (9699690, 9699690, -1)):
        x = run(X, h, sigma, sp)
        assert abs(x[2]-.5*x[1]-x[3]) < 1e-9
        assert abs(x[5]-.5*x[4]-x[6]) < 1e-9
        print(X, h, int(math.log(X)), *("%.8f"%v for v in x))
