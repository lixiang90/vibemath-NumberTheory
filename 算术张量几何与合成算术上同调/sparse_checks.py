"""Exact finite tests, independent of asymptotic statements. Python 3.10+."""
from collections import Counter
from fractions import Fraction as Q
from math import comb, factorial, isqrt
from sparse_bounds import bounds, edges


def laguerre(n, a):
    return sum(comb(n, j)*(-a)**j/factorial(j) for j in range(n+1))


def polynomial():
    count = 0
    for a in (Q(1, 32), Q(1, 4), Q(1, 2)):
        table = [laguerre(n, a) for n in range(41)]
        assert table[1] != table[3]
        assert all(abs(x) < 2 for x in table)
        for n in range(1, 40):
            assert (n+1)*table[n+1] == (2*n+1-a)*table[n]-n*table[n-1]
            count += 1
        # Product of e^(-z) and sum (az)^r/(r!)^2 gives the same coefficients.
        for n in range(41):
            q = sum((-1)**(n-r)*a**r/(factorial(n-r)*factorial(r)**2)
                    for r in range(n+1))
            assert q*factorial(n) == (-1)**n*table[n]
    print("Laguerre recursions", count, "power series coefficients", 3*41)


def shape(n, X):
    # Independent check by direct trial division, just for the first 4096 inputs
    k = 0
    for p in range(2, isqrt(n)+1):
        if n % p:
            continue
        if p**10 < X or n % (p*p) == 0:
            return 0
        n //= p
        k += 1
    if n > 1 and n**10 < X:
        return 0
    return k+int(n > 1)


def layers(X):
    # Strict upper bound X and threshold X^(1/10). 0 = not a member.
    count = bytearray(X)
    valid = bytearray([1])*X
    for p in range(2, X):
        if count[p]:
            continue
        for n in range(p, X, p):
            count[n] += 1
        step = p if p**10 < X else p*p
        if step < X:
            valid[step:X:step] = bytes((X-1)//step)
    for n in range(2, X):
        if not valid[n]:
            count[n] = 0
    for n in range(2, min(4098, X)):
        assert count[n] == shape(n, X)
    return count


def measurements(X, b):
    # X a power of two, so valid odd inputs are already coprime to h
    assert X & (X-1) == 0 and X >= 2**12
    f = layers(X)
    e, d = edges(b)
    for sign, h in ((1, 2), (-1, X)):
        R = Counter((f[n], f[h+sign*n]) for n in range(X//3+1, 2*X//3+1))
        M = sum(R[k, l] for k in range(2, 6) for l in range(2, 6))
        q = {(k, l): R[k, l]/(b[k]*b[l]) for k in range(2, 6) for l in range(2, 6)}
        assert M+d*d*q[3, 4] == sum(a*(q[u]+q[w]) for (u, w), a in e.items())
        # Check the exact sieve bookkeeping before applying any estimates.
        UA = sum(x for (k, l), x in R.items() if k and 2 <= l <= 5)
        PU = sum(x for (k, l), x in R.items() if k == 1 and l)
        PR = sum(x for (k, l), x in R.items() if k == 1 and l >= 6)
        RA = sum(x for (k, l), x in R.items() if k >= 6 and 2 <= l <= 5)
        assert M-R[1, 1] == UA-PU+PR-RA
        print("X, h, sign, prime pairs, composite box", X, h, sign, R[1, 1], M)
        for k in range(2, 6):
            print("row", k, *(R[k, l] for l in range(2, 6)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    polynomial()
    _, _, lb, _ = bounds()
    for scale in (2**16, 2**20):
        measurements(scale, lb)
