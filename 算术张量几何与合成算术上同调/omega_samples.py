"""Small samples for omega-hidden-pair.md; never used to certify a limit.

All positions in (2X/5,3X/5] with first endpoint prime are included.
The singular series for the two choices of h is approximated by a fixed
product over primes <= 2**20. Use python -B omega_samples.py.
"""
from math import gcd, log, prod, fsum, isqrt, isclose


def primes(limit):
    s = bytearray([1])*(limit+1)
    s[:2] = bytes(2)
    for p in range(2, isqrt(limit)+1):
        if s[p]:
            s[p*p::p] = bytes((limit-p*p)//p+1)
    return s


def divisor_sum(t, prefix, L):
    # The square-free divisors contribute with their Mobius sign.
    terms = [(1, 1)]
    for p in sorted(set(prefix)):
        terms += [(d*p, -mu) for d, mu in terms]
    return fsum(mu*max(0., t-log(d)/L) for d, mu in terms)


def sample(X, h, sigma, sieve, small, S):
    L, beta, alpha = log(X), 11/25, 5/4
    c = 1-2*beta
    norm = S*(X/5)/(L*L)
    counts = [0, 0, 0, 0, 0]
    for n in range(2*X//5+1, 3*X//5+1):
        if not sieve[n] or gcd(n, h) != 1:
            continue
        m = h+sigma*n
        v = m
        factors = []
        for p in small:
            if p*p > v:
                break
            while v % p == 0:
                factors.append(p)
                v //= p
        if v > 1:
            factors.append(v)
        prefix = [p for p in factors if p**25 <= X**11]
        R = prod(prefix)
        k = len(factors)-len(prefix)
        assert k in (0, 1, 2) and (R**50 > X**39) == (k == 0)
        B = divisor_sum(beta, prefix, L)
        C = divisor_sum(c, prefix, L)
        F = (1-alpha*c)*(B-C)/(beta-c)+alpha*C
        lam = (-1)**(len(prefix)+len(factors))
        Z = F*lam*(1 if R**50 > X**39 else -1) if R > 1 else 0
        T = int(sieve[m])
        U = int(R == 1 and k == 2)
        A = log(prefix[0])/L if k == 2 and len(set(prefix)) == 1 else 0
        assert isclose(F, T+U+Z+2*alpha*A, abs_tol=1e-12)
        for j, val in enumerate((T, U, A, Z, F)):
            counts[j] += val
    print(X, h, int(counts[0]), *(f"{x/norm:.6f}" for x in counts))


if __name__ == "__main__":
    M = 2**20
    sieve = primes(M)
    small = [p for p in range(2, isqrt(M)+1) if sieve[p]]
    S = 2*prod(1-1/(p-1)**2 for p in range(3, M, 2) if sieve[p])
    print("truncated series", S)
    print("X h prime_pairs T U A Z F")
    for a in (14, 17, 20):
        X = 2**a
        sample(X, 2, 1, sieve, small, S)
        sample(X, X, -1, sieve, small, S)
