"""Integer and rational checks for the positive weights of degree at most five."""
from fractions import Fraction as F
from math import factorial


def convolution(a, b):
    n = len(a)-1
    c = [0]*(n+1)
    for i in range(1, n+1):
        if a[i]:
            for j in range(1, n//i+1):
                c[i*j] += a[i]*b[j]
    return c


def moments(t):
    coeff = [0, 0, 3+3*t, -2-12*t, 15*t, -6*t]
    rising = [F(1)]
    gf = [F(0)]*6
    for j in range(1, 6):
        nxt = [F(0)]*(j+1)
        for k, u in enumerate(rising):
            nxt[k] += (j-1)*u
            nxt[k+1] += u
        rising = nxt
        for k, u in enumerate(rising):
            gf[k] += j*u*coeff[j]/factorial(j)
    assert gf == [0, 1, 0, -1+t/4, 0, -t/4]
    assert sum(gf) == 0 and sum(c*(2**k) for k, c in enumerate(gf)) == -6*(1+t)
    return -gf[3], -gf[5]


def verify(n, equal):
    mu = [1]*(n+1)
    d, log = [0]*(n+1), [0]*(n+1)
    for p in range(2, n+1):
        if log[p]:
            continue
        tag = 1 if equal else 1 + p % 17
        for i in range(p, n+1, p):
            mu[i] *= -1
        for i in range(p*p, n+1, p*p):
            mu[i] = 0
        r = p
        while r <= n:
            d[r] = tag
            for i in range(r, n+1, r):
                log[i] += tag
            r *= p

    j2, j3, j4, j5 = [convolution(mu, [x**k for x in log]) for k in range(2, 6)]
    d2 = convolution(d, d)
    d3 = convolution(d, d2)
    d5 = convolution(d2, d3)
    mixed = convolution(d2, [a*x*x for a, x in zip(d, log)])
    for t in [F(-1), F(0), F(1,3), F(1), F(3,2), F(2)]:
        p3, p5 = moments(t)
        num, den = t.numerator, t.denominator
        neg = 0
        first = None
        for i in range(2, n+1):
            x = log[i]
            # Clear J^4 and the common parameter denominator.
            left = (den*d[i]*x**4 - (3*den+3*num)*j2[i]*x**3
                    + (2*den+12*num)*j3[i]*x**2 - 15*num*j4[i]*x + 6*num*j5[i])
            right = (2*den-3*num)*d3[i]*x**2 + 15*num*mixed[i] + 6*num*d5[i]
            assert left == right
            if left < 0:
                neg += 1
                first = first or i
        assert (not neg) == (0 <= t <= F(3,2))
        print("equal" if equal else "varied", t, "masses", p3, p5,
              "negative", neg, "first", first)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    for use_equal in (True, False):
        verify(20000, use_equal)
