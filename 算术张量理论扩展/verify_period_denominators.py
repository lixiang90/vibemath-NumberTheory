"""Exact arithmetic tests of the local projections and sharp lower bounds."""
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, lcm, gcd


def primes(n):
    return [p for p in range(2,n+1) if all(p%d for d in range(2,p))]


def vp(a,p):
    assert a > 0
    r = 0
    while a % p == 0:
        r += 1
        a //= p
    return r


def primitive(p):
    return next(b for b in range(2,p*p)
                if b%p and len({pow(b, i, p*p) for i in range(p*(p-1))}) == p*(p-1))


@cache
def A(n):
    a = 1
    for p in primes(n+1):
        m = n//(p-1)
        a *= p**(m+vp(factorial(m),p))
    return a


def D(n):
    return (1 << (n//2))*A(n)


def bernoulli(n):
    bs = [Q(1)]
    for j in range(1,n+1):
        bs.append(-sum(Q(comb(j+1,k))*b for k,b in enumerate(bs))/(j+1))
    return bs


def witnesses(n, bs):
    def z(h):
        return -bs[h]/(2*factorial(h))

    def li(h):
        return (1-Q(2)**(1-h))*(-z(h))

    assert z(2)==-Q(1,24) and li(2)==Q(1,48)
    m = n//2
    path = [li(2)**m/factorial(m)/2**(n%2)]
    mzv = [z(2)**m/factorial(m)]
    for p in primes(n+1)[1:]:
        b,r = divmod(n,p-1)
        path.append(li(p-1)**b/factorial(b))
        if n%2==0:
            mzv.append(z(p-1)**b/factorial(b)*z(2)**(r//2))
    assert lcm(*(x.denominator for x in path)) == D(n)
    if n%2==0:
        assert lcm(*(x.denominator for x in mzv)) == A(n)
    # Bezout on the common lattice, including 1.
    assert gcd(D(n), *(int(x*D(n)) for x in path))==1
    if n%2==0:
        assert gcd(A(n), *(int(x*A(n)) for x in mzv))==1


def projection(limit):
    bs = bernoulli(limit)
    bases = {p: primitive(p) if p>2 else 3 for p in primes(limit+1)}
    vals = {p: 0 for p in bases}
    # Worst valuations in the improved 2-adic solve, no cancellation assumed.
    cost = [0]
    for n in range(1,limit+1):
        for p,b in bases.items():
            vals[p] += vp(b**n-1,p)
            assert vp(D(n),p) == vals[p]
        cost.append(vp(5**n-1,2) +
                    max(cost[n-h] - int(h==1) for h in range(1,n+1)))
        assert cost[-1] == vp(A(n),2)
        witnesses(n, bs)
        assert A(n) % factorial(n+1)==0
        assert A(n) % (2**n*factorial(n)) == 0
        if n%2==1:
            assert A(n-1) % (2**(n-1)*factorial(n)) == 0
        for h in range(n+1):
            for f in (A,D):
                assert f(n) % (f(h)*f(n-h)) == 0
    print(f"local projections and Bezout certificates through weight {limit} ({len(bases)} primes)")
    print("A_0..8", [A(n) for n in range(9)])
    print("D_0..8", [D(n) for n in range(9)])


def test_matrices(limit):
    # A family of upper triangular matrices with entries at the bound.
    # Store row i, column j multiplied by B_(j-i), so entries are integers.
    cases = 0
    for B in (A,D):
        for h in range(1,limit+1):
            for b in range(1,limit//h+1):
                assert B(b*h) % (B(h)**b*factorial(b)) == 0
                cases += 1
        for h in range(1,limit+1):
            x = [[Q(0) for _ in range(limit+1)] for _ in range(limit+1)]
            for j in range(limit+1):
                x[j][j] = 1
                for b in range(1,(limit-j)//h+1):
                    x[j][j+h*b] = Q((-1)**(b*j+h*b*(b-1)//2),
                                      B(h)**b*factorial(b))
            for j in range(limit+1):
                for i in range(j+1):
                    assert (x[i][j]*B(j-i)).denominator == 1
                    inverse = sum(x[i][k]*x[k][j]*(-1)**((j-k)//h)
                                  for k in range(i,j+1))
                    assert inverse == int(i==j)
    print(f"homogeneous exponential: {cases} divisibilities, {2*limit} inverse pairs")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("keep assertions enabled")
    projection(96)
    test_matrices(24)
