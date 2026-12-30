"""Independent checks for omega-energy.md and omega-cycles.md.

The second-moment bounds and finite permutation identities are exact.
First moments in the numerical table are Simpson approximations only.
Run python -B omega_energy.py.
"""
from math import factorial, comb, prod, sin, pi, fsum
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product


def atan_bound(q, n=26):
    assert n % 2 == 0
    v = sum(F((-1)**i, q**(2*i+1)*(2*i+1)) for i in range(n))
    return v, v+F(1, q**(2*n+1)*(2*n+1))


def energies(M=8000, top=70):
    # Explicit Machin and atanh enclosures.
    u, U = atan_bound(5)
    v, V = atan_bound(239)
    p, P = 16*u-4*V, 16*U-4*v
    assert 3 < p <= P < 4
    h = sum(F(2, (2*i+1)*3**(2*i+1)) for i in range(40))
    H = h + F(2, 81*3**81)*F(9, 8)
    E = {2: (4*h-2, 4*H-2)}
    # S_m = sum_{j<m}(m-j)/(2j+1). The running harmonic sum loses
    # less than m units, so S_m loses <= m(m+1)/2 units.
    scale = 10**42
    s = h0 = 0
    partial = {k: [0, 0] for k in range(4, top+1, 2)}
    for m in range(1, M+1):
        h0 += scale//(2*m-1)
        s += h0
        hi = s+m*(m+1)//2
        for k, pair in partial.items():
            den = (2*m+1)**(k+1)
            pair[0] += (s << (k+1))//den
            pair[1] += ((hi << (k+1))+den-1)//den
    for k, (a, b) in partial.items():
        tail = F(1, (k-2)*M**(k-2))  # S_m <= m^2
        E[k] = (8*F(a, scale)/P**2,
                8*(F(b, scale)+tail)/p**2)
    # Bound all even k after top by comparing with k=4 and zeta(3)<2.
    rest = 2*F(2, 3)**(top-2)*F(9, 5)
    lo = sum(a for a, b in E.values())
    hi = sum(b for a, b in E.values())+rest
    assert lo < 1 < hi and hi-lo < F(1, 10**8)
    print("sum with tails", float(lo), float(hi))
    return E


def first_moment(k, n=4000):
    dt = (pi/2)/n

    def fun(i):
        if i == 0:
            return float(k == 2)
        x = i*dt
        return x**k/sin(x)**2
    simpson = fun(0)+fun(n)+fsum((2+2*(i % 2))*fun(i) for i in range(1, n))
    return (-1)**(k//2-1)*2**k*dt/(3*pi*factorial(k))*simpson


def parts(n, lower=1):
    if not n:
        yield ()
    for i in range(lower, n+1):
        for t in parts(n-i, i):
            yield (i,)+t


def permutation_test(n):
    # Integer multiplicities throughout. Entries of marks are counts of
    # ways to select the same marked multiset from the list of cycles.
    denom = factorial(n)
    gram = [[0]*n for _ in range(n)]
    marks = defaultdict(lambda: [0, 0])
    seen = 0
    for part in parts(n):
        c = Counter(part)
        weight = denom//prod(x**r*factorial(r) for x, r in c.items())
        seen += weight
        f = [1]*n
        for size in part:
            for j in range(n-1, size-1, -1):
                f[j] -= f[j-size]
        parity = (-1)**len(part)
        assert all(f[n-1-j] == -parity*f[j] for j in range(n))
        assert sum(f) == n*int(len(part) == 1)
        for i in range(n):
            for j in range(n):
                gram[i][j] += weight*f[i]*f[j]
        for nums in product(*(range(r+1) for r in c.values())):
            picked = tuple(x for x, count in zip(c, nums) for _ in range(count))
            length = sum(picked)
            if not picked or length >= n-1:
                continue
            how = weight*prod(comb(r, j) for r, j in zip(c.values(), nums))
            for m in range(length+1, n):
                rec = marks[m, picked]
                rec[0] += how*sum(f[:m])
                rec[1] += how*sum(f[:m])*parity
    assert seen == denom
    assert all(gram[i][j] == denom*int(i == j)
               for i in range(n) for j in range(n))
    for (m, picked), (a, b) in marks.items():
        assert a == 0 and (2*m > n or b == 0)
    return len(marks)


if __name__ == "__main__":
    E = energies()
    for k in range(2, 13, 2):
        lo, hi = E[k]
        assert round(lo, 6) == round(hi, 6)
        print(k, f"{first_moment(k):.9f}", f"{float(lo):.10f}", f"{float(hi):.10f}")
    print("N=2..16, nonempty mark/cutoff tests",
          sum(permutation_test(n) for n in range(2, 17)))
