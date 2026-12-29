"""Rational certificates, simplex integrals and transition diagnostics.
Python 3.11+. Only the transition example uses mpmath.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt
from itertools import product
from functools import lru_cache


def primes(top):
    a = bytearray([1])*(top+1)
    for p in range(2, isqrt(top)+1):
        if a[p]:
            a[p*p::p] = bytes((top-p*p)//p+1)
    return [p for p in range(2, top+1) if a[p]]


def constants(top=100000):
    scale = 10**20
    lo = [scale, scale, 2*scale]
    hi = lo.copy()
    pp = primes(top)[1:]
    for p in pp:
        for j, (r, d) in enumerate(((1, p*(p-1)), (2, p*p-1), (1, (p-1)**2))):
            lo[j] = lo[j]*(d-r)//d
            hi[j] = (hi[j]*(d-r)+d-1)//d
    tails = [F(1, top), F(2, top), F(1, top-1)]
    low = [F(a, scale)*(1-b) for a, b in zip(lo, tails)]
    high = [F(a, scale) for a in hi]
    d0, d1 = low[0]-high[1], high[0]-low[1]
    print("odd primes", len(pp))
    for name, a, b in zip(("g", "q", "S", "d"), low+[d0], high+[d1]):
        print(name, "%.12f"%float(a), "%.12f"%float(b))
    # c(1/2)>1/20 amounts to exp(9/20)+1 > 2 exp(1/4).
    x, y = F(9, 20), F(1, 4)
    def partial(a):
        return sum(a**j/factorial(j) for j in range(9))
    assert partial(x)+1 > 2*(partial(y)+y**9/factorial(9)/(1-y/10))
    # Alternating series for exp(-t**2/2), pi < 22/7.
    integ = sum(F((-1)**j, (2*j+1)*2**j*factorial(j)) for j in range(4))
    assert integ > 0 and F(7, 11)*integ**2 > F(17, 25)**2
    lower = F(17, 25)*d0/(20*high[2])
    print("proved lower", lower, float(lower))
    assert lower > F(33, 10000)


def compositions(n, k):
    if k == 1:
        yield (n,)
    else:
        for j in range(1, n-k+2):
            for t in compositions(n-j, k-1):
                yield (j,)+t


@lru_cache(None)
def shift_integral(exps, u):
    # max coordinate is last, x_i>u on the first k-1 coordinates.
    # y_i = x_i-u, y_k=x_k-1/2, sum y = radius.
    k = len(exps)
    radius = F(1, 2)-(k-1)*u
    if radius <= 0:
        return F(0)
    shifts = (u,)*(k-1)+(F(1, 2),)
    ans = F(0)
    for powers in product(*(range(i+1) for i in exps)):
        w = radius**(sum(powers)+k-1)/factorial(sum(powers)+k-1)
        for a, b, h in zip(exps, powers, shifts):
            w *= comb(a, b)*h**(a-b)*factorial(b)
        ans += w
    return ans


def mass(r, k, u):
    ans = F(0)
    for j in compositions(r, k):
        x = F(2*k*factorial(r), (r-2)*factorial(k))
        for a in j:
            x /= factorial(a)
        exps = tuple(sorted(t-1 for t in j[:-1]))+(j[-1]-1,)
        ans += x*(shift_integral(exps, F(0))-shift_integral(exps, u))
    return ans


def layers():
    for r, k in ((3, 3), (5, 3), (5, 5), (8, 3), (8, 5), (8, 7)):
        a, b = mass(r, k, F(1, 100)), mass(r, k, F(1))
        print("layer", r, k, str(a), str(b), float(a), float(b))
        assert 0 < a <= b <= 1
        if (r, k) == (3, 3):
            assert a == F(147, 2500) and b == F(3, 4)
        if (r, k) == (5, 5):
            assert b == F(5, 576)


def transition():
    import mpmath as mp
    mp.mp.dps = 60
    def psi(x):
        return mp.exp(-mp.euler-mp.log(x)-mp.e1(x))
    points = list(map(mp.mpf, ("1", "1.5", "2")))
    M = mp.matrix([[1]*3]+[[psi(v*c) for v in points] for c in [1, 2]])
    p = mp.lu_solve(M, mp.matrix([1, 0, 0]))
    p /= sum(map(abs, p))
    z = M*p
    print("transition", mp.nstr(1-psi(1), 15), mp.nstr(list(p), 16))
    print("readings", mp.nstr([1-a for a in z], 18), "err", mp.nstr(max(abs(z[1]), abs(z[2])), 5))
    assert abs(z[0]) > mp.mpf("1e-5") and abs(z[1])+abs(z[2]) < mp.mpf("1e-52")


def fixed_quotient_check():
    # For d divisible by all tagged primes compare the divisor sum to
    # the exact valuations test, without prime number asymptotics.
    N = 10000
    mu = [1]*(N+1)
    for p in primes(N):
        for n in range(p, N+1, p):
            mu[n] *= -1
        for n in range(p*p, N+1, p*p):
            mu[n] = 0
    checks = 0
    for P in ((3,), (5,), (3, 5), (3, 5, 7), (5, 7, 11)):
        D = 1
        for p in P:
            D *= p
        vals = [0]*(N+1)
        for e in range(1, N//D+1):
            b = e
            for p in P:
                while b % p == 0:
                    b //= p
            if b == 1:
                for n in range(D*e, N+1, D*e):
                    vals[n] += mu[n//(D*e)]
        for n in range(1, N+1):
            exact = all(n % p == 0 and n % (p*p) != 0 for p in P)
            assert vals[n] == (mu[n//D] if exact else 0)
            checks += 1
    print("fixed quotient checks", checks)


if __name__ == "__main__":
    constants()
    layers()
    transition()
    fixed_quotient_check()
