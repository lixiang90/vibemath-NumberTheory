"""Finite checks for the forbidden residue papers. Run python -B, with assertions."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt, log, prod

LIMIT = 200_000


def sieve(limit, rule):
    """A residue check starts at q**2, including the boundary."""
    mask = bytearray([1]) * (limit + 1)
    mask[0:2] = b"\0\0"
    small = []
    for q in range(2, isqrt(limit) + 1):
        if all(q % u for u in small if u * u <= q):
            small.append(q)
            first = q * q + rule.get(q, 0)
            if first <= limit:
                mask[first::q] = bytes(1 + (limit - first) // q)
    return mask, small


def check_members():
    a, primes = sieve(LIMIT, {})
    b, _ = sieve(LIMIT, {5: 1})
    c, _ = sieve(LIMIT, {5: 1, 7: 6, 11: 2})
    assert b[35] and not a[35] and a[31] and not b[31]
    for mask, rule in [(a, {}), (b, {5: 1}), (c, {5: 1, 7: 6, 11: 2})]:
        for n in range(2, 6001):
            assert mask[n] == all(n % p != rule.get(p, 0) for p in primes if p*p <= n)
    checked = 0
    for n in range(122, LIMIT + 1):
        m = n
        for p in (5, 7, 11):
            while m % p == 0:
                m //= p
        if m * m > n:
            ok = n % 5 != 1 and n % 7 != 6 and n % 11 != 2 and a[m]
            assert c[n] == ok
            checked += 1
    print("members", 5999*3, "finite quotient tests", checked)
    print("X primes A5 A5_7_11 diff(primes,A5) diff(A5,A5_7_11)")
    for x in (10000, 50000, 100000):
        seq = range(x+1, 2*x+1)
        print(x, *(sum(m[n] for n in seq) for m in (a,b,c)),
              sum(a[n] != b[n] for n in seq), sum(b[n] != c[n] for n in seq))
    return a, b, c


def deletion(mask):
    removed = set()
    for p in range(4, LIMIT+1):
        if mask[p] and mask[p-2]:
            removed.add(p)
    # Larger endpoints <= LIMIT can only correspond to targets <= 2 LIMIT.
    j = 2
    while 2**j <= 2*LIMIT:
        s = 2**j
        for n in range(s//2, min(s-2, LIMIT)+1):
            if mask[n] and mask[s-n]:
                removed.add(n)
        j += 1
    remain = {n for n in range(2,LIMIT+1) if mask[n] and n not in removed}
    assert all(n+2 not in remain for n in remain)
    for h in range(2,j):
        assert all(2**h - n not in remain for n in remain)
    print("deletion", LIMIT, len(removed), "kept", len(remain), "power range", 2, j-1)


def crt():
    # Test the local factors on actual complete periods and all possible centers.
    counts = 0
    for p in (2,3,5,7,11,13):
        for b in range(p):
            allowed = [i for i in range(p) if i != b]
            for sign in (1,-1):
                hist = Counter((j+sign*i) % p for i in allowed for j in allowed)
                s = [F(p * (p - 2 + (t == ((1+sign)*b) % p)), (p-1)**2)
                     for t in range(p)]
                assert sum(s) == p
                assert all(F(hist[t], (p-1)**2) == s[t]/p for t in range(p))
                assert sum(a*a for a in s)/p == 1 + F(1,(p-1)**3)
                counts += 1
    qs = (2,3,5,7)
    size = prod(qs)
    for a,b in product(range(5),range(7)):
        v = (0,0,a,b)
        full = [i for i in range(size) if all(i%p != r for p,r in zip(qs,v))]
        common = sum(all(i%p for p in qs) for i in full)
        assert F(common,len(full)) == prod(1-F(1,p-1) for p,r in zip(qs,v) if r)
        for sign in (1,-1):
            hist = Counter((j+sign*i) % size for i in full for j in full)
            assert F(sum(t*t for t in hist.values())*size,len(full)**4) == prod(
                1+F(1,(p-1)**3) for p in qs)
    print("local laws",counts,"CRT centers",35,"CRT energy laws",70)


def energy(masks):
    trials = 0
    for x in (80,160,320,640):
        interval = range(x+1,2*x+1)
        for mask in masks:
            e = [n for n in interval if mask[n]]
            a = Counter(u+v for u in e for v in e)
            d = Counter(u-v for u in e for v in e)
            assert d[0] == len(e)
            assert sum(i*i for i in a.values()) == sum(i*i for i in d.values())
            for t in range(2*x+1,4*x+2):
                assert sum(t-u in interval for u in interval) == max(0,x-abs(t-3*x-1))
            assert sum((x-abs(i))**2 for i in range(1-x,x)) == (2*x**3+x)//3
            trials += 1
    print("interval energy cases",trials)


def refresh(is_prime):
    # The probabilities used in the proof decrease already from p=5.
    tested = [p for p in range(5, len(is_prime)) if is_prime[p]]
    rates = [1 / log(log(5 * p))**2 for p in tested]
    assert 0 < rates[-1] <= rates[0] < 1
    assert all(b < a for a,b in zip(rates, rates[1:]))
    print("refresh probabilities", len(tested), "max", round(rates[0], 8))
    # Exact enumeration at a small cutoff with a rational resampling probability.
    x = 84
    qs = (5,7,11)
    assert isqrt(2*x) == 12
    prob = F(1,3)
    for sign,t in [(1,2),(-1,252)]:
        def second(n):
            return sign*n+t
        points = [n for n in range(x+1,2*x+1) if x < second(n) <= 2*x and is_prime[n]
                  and second(n) % 2 and second(n) % 3]
        def bad(n,p):
            return {n%p,second(n)%p}
        def law(p,r):
            return prob/p + (1-prob)*(r==0)
        def chance(n,p):
            return (1-prob)*(0 not in bad(n,p)) + prob*(1-F(len(bad(n,p)),p))
        theory = sum(prod(chance(n,p) for p in qs) for n in points)
        total,ev = F(0),F(0)
        outcomes = {}
        for w in product(*(range(p) for p in qs)):
            mass = prod(law(p,r) for p,r in zip(qs,w))
            z = sum(all(r not in bad(n,p) for p,r in zip(qs,w)) for n in points)
            outcomes[w] = z
            total += mass
            ev += z*mass
        assert total == 1 and ev == theory
        for k,p in enumerate(qs):
            influence = max(sum(r in bad(n,p) or u in bad(n,p) for n in points)
                            for r,u in product(range(p),repeat=2))
            for w,z in outcomes.items():
                for r in range(p):
                    assert abs(z-outcomes[w[:k]+(r,)+w[k+1:]]) <= influence
        print("refresh",sign,t,"candidates",len(points),"rules",len(outcomes),"expectation",ev)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so finite checks are enabled.")
    masks = check_members()
    deletion(masks[0])
    crt()
    energy(masks)
    refresh(masks[0])
