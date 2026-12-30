"""Exact margins in omega-sign-test.md and omega-hidden-pair.md.
Use python -B omega_sign_test.py next to omega_volume.py.
The last, finite check of the divisor formula does not prove a prime estimate.
"""

from fractions import Fraction as F
from omega_volume import volumes, interval, Q, require


def bounds(v, score, idx=0):
    lo = hi = 0
    for cells, pair in v.items():
        a, b = interval(pair[idx])
        w = score(*cells)
        lo += w * (a if w >= 0 else b)
        hi += w * (b if w >= 0 else a)
    return F(lo, Q), F(hi, Q)


def display(names, bounds_list):
    for name, (x, y) in zip(names, bounds_list):
        require(x <= y, (x, y))
        print(f"{name:18s}  {float(x): .12f}  {float(y): .12f}")


def rough_tests():
    lower = lambda j, k: 2 * int((j+k) % 2 == 0)
    v = volumes([24, 40], 120)
    H = bounds(v, lower, 1)
    sign = lambda j, k: (-1)**(j+k) * (3-2*j)
    loss = lambda j, k: max(0, 1 - sign(j, k) - 4 * int(j+k == 1))
    D = bounds(v, loss)
    Z = bounds(v, sign)
    B = H[0]-4*D[1], H[1]-4*D[0]
    display(["l_1/5", "cost", "mean Z", "4T + [Z]"], [H, D, Z, B])
    require(B[0] > F(".24778608") and D[1] < F(".343518587"), "first margin")
    require((B[0] - F(".24")) / 4 > F(".0019"), "first implication")
    d = bounds(v, lambda j, k: int(loss(j, k) > 0))
    e = bounds(v, lambda j, k: int((j, k) == (1, 1)))
    require(4*d[1] < H[0] and 4*(d[0]+e[0]) > H[1], "first sharpness")
    v = volumes([12, 43])
    H = bounds(v, lower, 1)
    mu = bounds(v, lambda j, k: 1)
    U = bounds(v, lambda j, k: int((j, k) == (0, 2)))
    A = bounds(v, lambda j, k: int((j, k) == (1, 2)))
    m = bounds(v, lambda j, k: int(j > 0)*(1 - 2*int(k == 2)))
    B = tuple(H[i] - 4*U[1-i] - 8*A[1-i] for i in (0, 1))
    C = tuple(B[i] - m[1-i] for i in (0, 1))
    display(["l_.12", "total", "U", "A", "mean Q", "T + [Q]", "margin"],
            [H, mu, U, A, m, B, C])
    require(B[0] > F("3.45060879") and C[0] > F(".06192107"), "second margin")
    require(C[0] - F(".06") > F(".0019") and C[1] < 1, "second implication")


def ordinary_profile(beta, degree=50):
    """u=log(1+t), J=int_0^t log(1+x)/(2+x) dx.
    For degree n>=1 the absolute coefficient in the latter integrand is
    a_n=(a_(n-1)+1/n)/2 <= 1. Bound both tails geometrically.
    """
    t = (1 - 2*beta)/beta
    require(0 < t < 1, "series radius")
    u = j = a = F(0)
    for n in range(1, degree+1):
        a = (a + F(1, n))/2
        u += (-1)**(n+1) * t**n/n
        j += (-1)**(n+1) * a * t**(n+1)/(n+1)
    eu = t**(degree+1)/(1-t)
    ej = eu*t/(degree+2)
    return (u-eu, u+eu), (j-ej, j+ej)


def profile_tests():
    for beta, alpha, quoted, margin in [
            (".42", ".10", "-1.22854", ".0143"),
            (".43", "1", "-.32529", ".0241"),
            (".44", "1.25", "-.03043", ".1587")]:
        print("beta, alpha", beta, alpha)
        b, a = F(beta), F(alpha)
        u, j = ordinary_profile(b)
        z = tuple(a-1-u[1-i]-2*a*j[1-i] for i in (0, 1))
        low = tuple(a-4*u[1-i]-8*a*j[1-i] for i in (0, 1))
        diff = tuple(1-3*u[1-i]-6*a*j[1-i] for i in (0, 1))
        display(["u", "J", "single mean", "T + [Z]", "tolerance"], [u, j, z, low, diff])
        require(max(abs(x - F(quoted)) for x in z) < F(".000005"), "mean")
        require(diff[0] > F(margin), "margin")
        if b == F(".44"):
            require(low[0] - F(".12") > F(".008"), "last implication")


def divisor_identity(limit=20000):
    """With X=2^20 measure all log weights in units log 2.
    Verify the identity as a formal linear combination of 1 and log(p)/log X:
    store the constant and the coefficients of each log prime separately.
    The central condition here is X^(1-beta/2)<m<X.
    """
    from collections import Counter
    from math import prod
    X = 2**20
    primes = bytearray([1])*(X+1)
    primes[0:2] = b"\x00\x00"
    for p in range(2, 1025):
        if primes[p]:
            primes[p*p::p] = bytes((X - p*p)//p+1)
    small = [p for p in range(2, 1025) if primes[p]]
    checked = 0
    seen = Counter()
    for m in range(X//2, X//2+limit):
        value = m
        factors = []
        for p in small:
            if p*p > value:
                break
            while value % p == 0:
                factors.append(p)
                value //= p
        if value > 1:
            factors.append(value)
        # beta=2/5, c0=1/5. Then X^beta=256, X^c0=16.
        prefix = [p for p in factors if p <= 256]
        b = prod(prefix)
        k = len(factors)-len(prefix)
        require(k <= 2 and (b > 2**16) == (k == 0), "residual rule")
        groups = sorted(set(prefix))
        # The two M_t functions have constant t and coefficient -1 per factor.
        # Normalize at primes: (5-alpha)*(M_beta-M_c0)+alpha*M_c0.
        vectors = [Counter(), Counter()]
        for mask in range(1 << len(groups)):
            chosen = [p for i, p in enumerate(groups) if (mask >> i) & 1]
            d, mu = prod(chosen), (-1)**len(chosen)
            for vec, cutoff, numerator in zip(vectors, (256, 16), (2, 1)):
                if d > cutoff:
                    continue
                vec[1] += numerator * mu
                for p in chosen:
                    vec[p] -= 5*mu
        sign = int(b > 1) * (1 if b > 2**16 else -1) * (-1)**(len(factors)+len(prefix))
        for alpha in (0, 1):
            rhs = Counter({1: 5*(int(bool(primes[m]))+int(b == 1 and k == 2))})
            if k == 2 and len(groups) == 1:
                rhs[groups[0]] += 10*alpha
            for p in set(vectors[0]) | set(vectors[1]) | set(rhs):
                five_F = (5-alpha)*vectors[0][p] + (2*alpha-5)*vectors[1][p]
                require((1-sign)*five_F == rhs[p], ("divisor", m, p, alpha))
            checked += 1
        seen[(b > 1, k)] += 1
    require(len(seen) == 5, seen)
    print("exact divisor checks", checked, "classes", sorted(seen.items()))


if __name__ == "__main__":
    rough_tests()
    profile_tests()
    divisor_identity()
