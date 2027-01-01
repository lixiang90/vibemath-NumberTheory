"""Exact formal logarithms for the signed sums. Use Python 3 without -O."""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, prod, lcm

# A sparse vector indexed by primes represents sum a_p log p.
@lru_cache(None)
def factors(n):
    assert n >= 1
    a, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            a[p] = a.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        a[n] = 1
    return a


@lru_cache(None)
def divisors(n):
    ds = [1]
    for p, a in factors(n).items():
        ds += [d * p**i for d in ds for i in range(1, a + 1)]
    return ds


def mu(n):
    a = factors(n)
    return 0 if 2 <= max(a.values(), default=0) else (-1)**len(a)


def phi(n):
    return prod(p**(k-1) * (p-1) for p, k in factors(n).items())


def combine(*terms):
    a = {}
    for c, v in terms:
        for p, j in v.items():
            a[p] = a.get(p, 0) + c * j
    return {p: j for p, j in a.items() if j}


def outer(v, w):
    # Keep the left and right log variables distinct.
    return {(p, q): a * b for p, a in v.items() for q, b in w.items()}


def selberg(D):
    G = sum(F(mu(r)**2, phi(r)) for r in range(1, D+1))
    w = {d: F(d*mu(d), phi(d))/G * sum(F(mu(r)**2, phi(r))
         for r in range(1, D//d+1) if gcd(r, d) == 1) for d in range(1, D+1)}
    assert w[1] == 1 and max(map(abs, w.values())) <= 1
    assert sum(w[d]*w[e]/lcm(d, e) for d in w for e in w) == 1/G
    return w


def endpoint(n, y, sieve):
    prime = n in factors(n)
    assert n > max(y, max(sieve)) > 1
    B, H, A, J = {}, {}, {}, {}
    for d in divisors(n):
        if d <= y:
            B = combine((1, B), (mu(d), factors(y)), (-mu(d), factors(d)))
        else:
            w = combine((1, factors(d)), (-1, factors(y)))
            H = combine((1, H), (mu(d), w))
            A = combine((1, A), (1, w))
            J = combine((1, J), (1+mu(d), w))
    # Check the complementary divisor representation independently.
    alt = combine(*[(mu(n//v), combine((1, factors(n)), (-1, factors(v*y))))
                    for v in divisors(n) if v*y < n])
    assert alt == H and J == combine((1, H), (1, A))
    theta = factors(n) if prime else {}
    R = factors(next(iter(factors(n)))) if len(factors(n)) == 1 and not prime else {}
    assert B == combine((1, theta), (1, R), (1, H))
    W = combine((sum(sieve.get(d, 0) for d in divisors(n))**2, factors(n)))
    K = combine((1, J), (0 if prime else 1, W))
    V = combine((1, W), (1, A))
    assert not prime or not K
    return B, H, theta, R, K, V


def paircheck(left, right):
    B, H, P, R, K, V = left
    b, h, p, r, k, v = right
    lhs = combine((1, outer(B, k)), (1, outer(K, b)),
                  (-1, outer(B, v)), (-1, outer(V, b)))
    rhs = combine((-2, outer(P, p)), (2, outer(H, h)),
                  (1, outer(R, h)), (1, outer(H, r)),
                  (-1, outer(R, p)), (-1, outer(P, r)))
    assert lhs == rhs
    return bool(outer(R, h) or outer(H, r) or outer(R, p) or outer(P, r))


def gramcheck(top):
    count = nonsq = 0
    for u in range(1, top+1):
        for v in divisors(u):
            for w in divisors(u):
                g = gcd(v, w)
                a, b, k = v//g, w//g, u//lcm(v, w)
                assert mu(u//v)*mu(u//w) == mu(a)*mu(b)*mu(k)**2*(gcd(k, a*b) == 1)
                count += 1
                nonsq += mu(k) == 0
    print("common divisor checks, repeated square in k:", count, nonsq)


def localcheck():
    cnt = nonunit = 0
    for t in (2, -6, 60, 600):
        for q in range(1, 121):
            b = gcd(t, q)
            for n in range(211, 281):
                actual = sum(1 for a in range(q) if gcd(a, q) == b and (n-a) % q == 0)
                lhs = F(actual, sum(1 for a in range(q) if gcd(a, q) == b))
                assert lhs == F(int(gcd(n, q) == b), phi(q//b))
                if mu(q):
                    def cp(p):
                        if t % p == 0:
                            return int(n % p == 0)
                        return F(int(n % p != 0), p-1)
                    assert lhs == prod(cp(p) for p in factors(q))
                cnt += 1
                nonunit += b > 1
    print("local class tests, nonunit tests:", cnt, nonunit)


def projection_check():
    # Uniform residues modulo 2*3*5*7. Group them by divisibility indicators.
    period = 210
    group_sizes = {}
    for u in range(period):
        mask = gcd(u, period)
        group_sizes[mask] = group_sizes.get(mask, 0) + 1
    count = strict = 0
    for t in (2, -4, 6, 30, 210):
        actual = [0]*period
        for r in range(1, 11):
            for u in range(period):
                actual[u] += mu(r) * int((u-t) % r == 0)
            energy = F(0)
            for mask, size in group_sizes.items():
                conditional = F(sum(actual[u] for u in range(period)
                                    if gcd(u, period) == mask), size)
                theory = sum(F(mu(q), phi(q//gcd(t, q))) for q in range(1, r+1)
                             if gcd(mask, q) == gcd(t, q))
                assert theory == conditional
                count += 1
                energy += size * theory**2
            direct = sum(v**2 for v in actual)
            assert energy <= direct
            strict += energy < direct
    assert strict > 0
    print("conditional means, strict energy contractions:", count, strict)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    endpoints = pairs = corrected = 0
    for x, y, D in [(180, 19, 5), (280, 35, 7), (400, 40, 9)]:
        c = selberg(D)
        tab = {n: endpoint(n, y, c) for n in range(x//2, 5*x//2+1)}
        endpoints += len(tab)
        for sign, shift in ((1, 2), (1, -4), (-1, 3*x), (-1, 7*x//2)):
            for n in range(x+1, 2*x+1):
                corrected += paircheck(tab[n], tab[sign*n+shift])
                pairs += 1
    print("endpoints, pairs, pairs with prime-power terms:", endpoints, pairs, corrected)
    assert corrected
    gramcheck(1200)
    localcheck()
    projection_check()
