"""Exact finite checks for XXXVI, XLV, XLVIII and L. Python 3.9+, no packages."""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product, combinations
from math import comb, prod


def check_tensor():
    # Compare coefficients in the joint mass function after changing the basis.
    total = 0
    for p in (7, 13, 17):
        for n in range(1, 7):
            for x in product((0, 1), repeat=n):
                a = 0
                for y in product((0, 1), repeat=n):
                    j = sum(y)
                    # Multiply through by p**n.
                    w = 1 if not j else (-1)**(j-1)*(j-1)
                    for flag, obs in zip(y, x):
                        w *= (2*obs-1) if flag else (1 if obs else p-1)
                    a += w
                expected = (p-n if sum(x) == 0 else int(sum(x) == 1))*p**(n-1)
                assert a == expected
                total += 1
    return total


def colour_check():
    # For k=2 compare averaging over all colourings to an independent expansion
    # into tuples of coordinates. Across the two squares no coordinate may recur.
    total = 0
    for point in ((2, 0, -1, 3), (-2, 3, -5, 7, 1), (0, 0, 0, 0, 0)):
        n = len(point)
        raw = 0
        for colours in product(range(4), repeat=n):
            z = [0]*4
            for i, v in enumerate(point):
                z[colours[i]] += v
            raw += sum(z[i]**2*z[j]**2 for i, j in combinations(range(4), 2))
        expanded = F(0)
        for a, b, c, d in product(range(n), repeat=4):
            if {a, b}.isdisjoint({c, d}):
                expanded += F(6*point[a]*point[b]*point[c]*point[d],
                              4**len({a, b, c, d}))
        assert expanded == F(raw, 4**n)
        total += 4**n
    return total


def local_ratios():
    total = 0
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        def local(n):
            # The two local von Mangoldt factors, and the completed H factor.
            if (n-1) % p == 0 or (n+1) % p == 0:
                return F(0)
            c = p-1 if n % p == 0 else -1
            return F(p, p-1)**2 * (1 + F(3*c, p+3))
        v = [local(n) for n in range(p)]
        for a in range(1, 5):
            actual = v[0] / sum(v) / p**(a-1)
            assert actual == F(4*p, p**a*(p+1))
            majorant = F(4, p**(a-1)*(p-1))*F(p, p+1)**2
            assert majorant/actual == F(p*p, p*p-1)
            total += 1
    return total


def convolution(a, b):
    out = [F(0)]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def derivative(a):
    return [j*a[j] for j in range(1, len(a))]


def shift(a, x):
    return [sum(F(c*comb(i, k)*x**(i-k)) for i, c in enumerate(a) if i >= k)
            for k in range(len(a))]


def cross_kernel():
    # Recover coefficients off the diagonal by power series away from a zero.
    total = 0
    polys = ([0, 0, 1], [-1, 0, 1], [1, -2, 1],
             [0, 1, -2, 1], [4, -4, 1], [1, 3, 2, 8])
    for a, b in product(polys, repeat=2):
        p = convolution(a, b)
        q = [u-v for u, v in zip(convolution(derivative(a), b),
                                 convolution(a, derivative(b)))]
        x = next(x for x in range(8) if shift(p, x)[0])
        p, q = shift(p, x), shift(q, x)
        dp = derivative(p)

        def recover(sign, n):
            # 2 P A' = (P'+Q) A. Solve recursively with A(x) set to 1.
            f = [F(1)]
            for j in range(n-1):
                rhs = sum((dp[i]+sign*q[i])*f[j-i] for i in range(j+1))
                other = sum(p[i]*(j+1-i)*f[j+1-i] for i in range(1, j+1))
                f.append((rhs/2-other)/((j+1)*p[0]))
            return shift(f, -x)
        u, v = recover(1, len(a)), recover(-1, len(b))
        assert all(p[0]*u[i]*v[j] == r*s
                   for i, r in enumerate(a) for j, s in enumerate(b))
        total += 1
    return total


def phase_check():
    # Small integer identities are exact. The two analytic bounds are sampled.
    with localcontext() as ctx:
        ctx.prec = 90
        for m in range(1, 15):
            coeff = {}
            r, s = 1, 1
            for j in range(m+1):
                v = -(-1)**j*comb(m, j)
                a = m+j
                if v >= 0:
                    r *= a**v
                else:
                    s *= a**(-v)
                for p in range(2, a+1):
                    while a % p == 0:
                        coeff[p] = coeff.get(p, 0) + v
                        a //= p
            assert F(r, s) == prod(F(p)**b for p, b in coeff.items())
            d = (Decimal(r)/Decimal(s)).ln()
            assert (Decimal(2)/9)**m/4 <= d <= Decimal(4)**(1-m)
    return m


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    print("tensor coefficients:", check_tensor())
    print("colourings:", colour_check())
    print("local ratios:", local_ratios())
    print("off-diagonal kernels:", cross_kernel())
    print("logarithmic differences:", phase_check())
