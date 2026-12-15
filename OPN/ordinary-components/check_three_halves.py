"""Algebra and small exact checks for the two notes. Requires SymPy.

This verifies identities and finite test cases only. It is not a formalization
of the height inequality, curve arguments or the classification of odd perfect
numbers with one large even exponent.
"""
import json
from math import isqrt

from sympy import I, Rational, cancel, expand, isprime, sqrt, symbols


def zero(expr):
    assert cancel(expand(expr)) == 0, expr


def symbolic():
    c, e, t, f, z, r, u = symbols("c e t f z r u")
    # f = p**b and t = p**(a-b).
    for R, H, C in [(r, f, f*f), (f*r, 1, 1)]:
        eq = (R*z*z-H*(c*t-e))**2 + 3*z*z - 4*e*f*r*z*z
        D = R*z*z-H*(c*t+e)
        zero(eq-D*D-3*z*z+4*c*e*C*t)
    # Boundary parameter U, cube and fourth power
    for j in (3, 4):
        Z = expand((u+I)**j-(u-I)**j)/(2*I)
        D = expand((u+I)**j+(u-I)**j)/2
        zero(D*D+Z*Z-(u*u+1)**j)
        if j == 3:
            y = sqrt(3)/3
            zero(Z.subs(u, y))
            zero(Z.subs(u, -y))
            zero(D.subs(u, y)+D.subs(u, -y))
            assert D.subs(u, y) != 0
        else:
            for y in (-1, 0, 1):
                zero(Z.subs(u, y))
            for h in (-1, 1):
                P = (u*u+1)/(u-h)
                V = D/(u-h)**2
                zero(P.subs(u, 0)-P.subs(u, -h))
                zero(V.subs(u, 0)-1)
                zero(V.subs(u, -h)+1)
            Q = (u+1/u)**2/4
            zero(e*D/(2*u*u)-2*e*(Q-2))
            zero((e*Z/(2*u*u))**2-16*e*e*(Q-1))
            zero(2*e*(Q-2)+e*Q*Q+e-e*(Q-1)*(Q+3))
            zero(4*(4*Rational(3, 16)*(Q+3)-3)-3*(Q-1))
    # Bookkeeping using u=|U|, h=v_3(E+1), n=|S|.
    n, h, j, T, w0, w1 = symbols("n h j T w0 w1")
    error = 2*(n+2)+3*h+j+T-(3*(u+h)+4+2*w0+w1-u)
    zero(error-(2*n-2*w0-w1+T-(2*u-j)))
    return True


def F(x):
    return x*x+x+1


def small_pairs():
    # Use all integers for both x and y. For each y in the finite window,
    # choose all possible p <= 199 and remove the exact power p**b.
    counts = {"first": 0, "second": 0, "b_zero": 0}
    sample = {}
    targets = {}
    limit = 2000
    for y in range(1, limit+1):
        e = 3 if F(y) % 3 == 0 else 1
        for p in range(7, 200, 6):
            if not isprime(p):
                continue
            b, r = 0, F(y)//e
            while r % p == 0:
                b, r = b+1, r//p
            if not isprime(r):
                continue
            for c in [1, 3]:
                for d in range(1, 9):
                    a = b+d
                    t, f = p**d, p**b
                    w = 4*c*f*t*r-3
                    v = isqrt(w)
                    if v*v != w:
                        continue
                    x = (v-1)//2
                    M, N = x-y, x+y+1
                    if N % r:
                        M, N = N, M
                    assert N % r == 0 and M % r and x > y
                    if b and N % p == 0:
                        name, z = "first", N//(f*r)
                        D, m = f*r*z*z-(c*t+e), d
                    else:
                        name, z = ("b_zero" if not b else "second"), N//r
                        D, m = r*z*z-f*(c*t+e), a+b
                    assert (c*t-e) % z == 0 and z % p
                    assert D*D+3*z*z == 4*c*e*p**m
                    counts[name] += 1
                    sample.setdefault(name, (x, y, p, a, b, r, c, e))
                    key = (p, c, e, a, b, name)
                    targets.setdefault(key, set()).add(r)
    assert all(len(H) <= 6 for H in targets.values())
    return {"counts": counts, "examples": sample}


def integer_checks():
    # Explicit constants used in the two spacing estimates.
    assert 3**20 < 13**11 and 2**2 < 13
    assert 3**4 < 13**2
    for s in range(1, 1001):
        assert 4*(6+12*((s+1)//2-1)) <= 24*s
        assert 4*((s+1)//2) <= 3*s + (s == 1)
        if s >= 11:
            assert 5*(s-2) >= 4*s
        else:
            assert (s+1)//2 <= 5
    # Cumulative layer duality for small integer thresholds
    for L in range(1, 501):
        assert 24*sum((L-s)*s for s in range(1, L)) == 4*(L**3-L)
    for p in (1, 3, 5, 7):
        for y in range(8):
            assert (4*(2*y+1)**2-3*(p*p-1)) % 8 == 4
    return True


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    print(json.dumps(dict(symbolic=symbolic(), integer_checks=integer_checks(),
                          finite_tests=small_pairs()), indent=2))
