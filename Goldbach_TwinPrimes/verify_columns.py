"""Reproduce XIX--XXIV. Python 3.10+, standard library only."""
from fractions import Fraction as F
from itertools import product
from math import factorial, floor, fsum, gcd, isclose, isqrt, log, prod
from random import Random

if not __debug__:
    raise RuntimeError("Run without -O so that checks are active.")


def ceildiv(n, d):
    return -(-n // d)


def interval(lo, hi, digits=7):
    tens = 10**digits
    def show(n):
        return f"{n // tens}.{n % tens:0{digits}d}"
    return "[" + show(floor(lo*tens)) + ", " + show(-floor(-hi*tens)) + "]"


def dickman(n=16000, end=16):
    """Outward-rounded bounds at integer multiples of 1/n."""
    unit = 10**21
    lo = [unit] * (n + 1)
    hi = lo.copy()
    a = b = unit
    integrals = {n: (a, b)}
    err1 = ceildiv(unit, 2*n**3)
    err2 = ceildiv(unit, 6*n**3)
    for i in range(n+1, end*n+1):
        # Integral of rho(t-1)/t over this cell. Scale by unit.
        def step(v):
            return v[i-1-n]*i + v[i-n]*(i-1)
        den = 2*i*(i-1)
        lo.append(max(0, lo[-1] - ceildiv(step(hi), den) - err1))
        hi.append(min(hi[-1], hi[-1] - step(lo)//den + err1,
                      ceildiv(unit, factorial(i//n))))
        assert 0 <= lo[i] <= hi[i] <= unit
        a += max(0, (lo[i-1]+lo[i])//(2*n) - err2)
        b += ceildiv(hi[i-1]+hi[i], 2*n) + err2
        if i % (n//2) == 0:
            integrals[i] = (a, b)
    b += ceildiv(2*unit, factorial(end))

    def cdf(t):
        i = F(t)*n
        assert i.denominator == 1
        left, right = integrals[int(i)]
        return F(left, b), min(F(1), F(right, a))

    def mass(t, u):
        l, r = cdf(t)
        v, w = cdf(u)
        return v-r, w-l

    for t in [1, "1.5", 2, 3]:
        print("F", t, interval(*cdf(t)))
    for t, u in [(1, 2), (1, 10), ("1.5", 15)]:
        print("window", t, u, interval(*mass(t, u)))
    assert F(".561") < cdf(1)[0] < cdf(1)[1] < F(".562")
    assert cdf(3)[0] > F(".98") and mass(1, 2)[0] > F(".343")
    assert F(1, 102400)-F(2, factorial(9)) > F(1, 250000)
    assert F("10.50") - F("12.002")*cdf(1)[1] > F("3.75")
    assert F("11.410")*F(".98") - F("10.961")-F(".2") > F(".02")
    assert F("9.870")-F("9.299")-F(".55") > F(".02")


def exact_checks():
    count = 0
    for h, t in product(range(1, 100), range(1, 110)):
        x = F(h, t)
        rem = x - floor(x)
        kernel = 1 - rem*(1-rem)/x
        assert 0 <= kernel <= 1
        assert 2*sum(h-j*t for j in range(1, h//t+1)) == h*(x-kernel)
        count += 1
    print("triangular identities", count)

    # All pairs of binary arrays of length five and all ordered q-pairs.
    n = 5
    qs = range(2, 4)
    for left, right in product(range(1 << n), repeat=2):
        masks = []
        for q in qs:
            hit = 0
            for r in range(q):
                group = sum(1 << i for i in range(r, n, q))
                if group & left and group & right:
                    hit |= group
            masks.append(hit)
        truth = left & right
        assert all((m & truth) == truth for m in masks)
        got = sum(((m & k) ^ truth).bit_count() for m, k in product(masks, repeat=2))
        want = sum(sum((m >> i) & 1 for m in masks)**2
                   for i in range(n) if not ((truth >> i) & 1))
        assert got == want
    print("exhaustive bit arrays", 4**n)
    # Average the local factors for one genuine endpoint, including h divisible by p.
    for p, d, divides in product((2, 3, 5, 7, 11), (1, 2, 3), (False, True)):
        if p == 2 and not divides:
            continue
        gamma = F(1) if divides else F(p-2, p-1)
        avg = sum((gamma if 0 in js else 1) * F(p, p-1)**js.count(0)
                  for js in product(range(p), repeat=d)) / p**d
        assert avg == gamma*(1+F(1, p*(p-1)))**d + (1-gamma)*F(p-1, p)**d
        if d == 1:
            assert avg == 1 + (F(1, p-1) if divides else -F(1, (p-1)**2))/p
    print("local averages checked")


def sieve(n):
    flags = bytearray([1]) * (n+1)
    flags[:2] = b"\0\0"
    for p in range(2, isqrt(n)+1):
        if flags[p]:
            flags[p*p::p] = bytes((n-p*p)//p+1)
    return flags


PRIME = sieve(200000)
PRIMES = [i for i, ok in enumerate(PRIME) if ok]


def factors(q):
    out = []
    for p in PRIMES:
        if p*p > q:
            break
        if q % p == 0:
            out.append(p)
            while q % p == 0:
                q //= p
    if q > 1:
        out.append(q)
    return out


def loc(h, p):
    return 1/(p-1) if h % p == 0 else -1/(p-1)**2


def kappa2(h):
    def term(p):
        gamma = 1 if h % p == 0 else 1 - 1/(p-1)
        return gamma*(1 + 1/(p*(p-1)))**2 + (1-gamma)*(1-1/p)**2
    return 2*log(2)**2*prod(term(p) for p in PRIMES)


def model(h, k):
    """Euler products truncated at 200000, with k=H/Q."""
    assert abs(h) < len(PRIME)
    singular = prod(1+loc(h, p) for p in PRIMES)
    main = k*log(2)*prod(1+loc(h, p)/p for p in PRIMES)
    def term(j):
        v = min(2, k/j)
        return prod(1+loc(h, p) for p in factors(j)) * ((v-1)-j*(v*v-1)/(2*k))
    value = main-2*fsum(term(j) for j in range(1, floor(k)+1))
    return singular, value


def recover(x, left, right):
    n = len(left)
    base = floor(n / log(x)**(1/3))
    qs = Random(20261229).sample(range(base, 2*base), 32)
    results = []
    for values in (left, right):
        support = [i for i, v in enumerate(values) if PRIME[v]]
        votes = [0]*n
        for q in qs:
            for r in {i % q for i in support}:
                for i in range(r, n, q):
                    votes[i] += 1
        worst = max(votes[i] for i, v in enumerate(values) if not PRIME[v])
        assert [i for i, hits in enumerate(votes) if 4*hits >= 3*len(qs)] == support
        results.append(worst)
    print("  worst false votes out of 32", *results)


def samples(x, h, sign):
    a, b = (x, 2*x) if sign == 1 else (x//3, 2*x//3)
    n = b-a
    left = [a+1+i for i in range(n)]
    right = [h+sign*v for v in left]
    assert 0 < min(right) and max(max(left), max(right)) < len(PRIME)
    ii = [i for i, t in enumerate(left) if PRIME[t]]
    jj = [i for i, t in enumerate(right) if PRIME[t]]
    u = [log(t)*PRIME[t] for t in left]
    v = [log(t)*PRIME[t] for t in right]
    real = [bool(u[i] and v[i]) for i in range(n)]
    w = [log(t)*log(m) for t, m in zip(left, right)]
    diag = fsum(w[i] for i in range(n) if real[i])
    print(f"line X={x} h={h} sign={sign} H={n} pairs={sum(real)}")
    recover(x, left, right)

    for exp in (1, 2):
        q0 = floor(n/log(x)**exp)
        s, val = model(h, n/q0)
        terms = []
        for q in range(q0, 2*q0):
            # Use i=n'-(a+1) for the residue and test units after translating back.
            uu, vv = [0.0]*q, [0.0]*q
            for i in ii:
                uu[i % q] += u[i]
            for i in jj:
                vv[i % q] += v[i]
            ps = factors(q)
            phi = q
            for p in ps:
                phi -= phi//p
            mu = n/phi
            for r in range(q):
                if gcd(left[r], q) == 1:
                    uu[r] -= mu
                if gcd(right[r], q) == 1:
                    vv[r] -= mu
            c = fsum(z*t for z, t in zip(uu, vv))
            terms.append(c)
            if q in {q0, (3*q0)//2, 2*q0-1}:
                off = fsum(u[i]*(v[i-step] if i >= step else 0)
                           + u[i]*(v[i+step] if i+step < n else 0)
                           for step in range(q, n, q) for i in ii)
                mixed = fsum(u[i] for i in ii if gcd(right[i], q) == 1)
                mixed += fsum(v[i] for i in jj if gcd(left[i], q) == 1)
                units = q
                for p in ps:
                    units = (units//p)*(p-2+int(h % p == 0))
                assert isclose(c, diag+off-mu*mixed+mu**2*units, abs_tol=1e-7)
        cov = fsum(terms)/q0
        print(f"  B={exp} Q={q0} M/S={diag/(n*s):.6f} C/S={cov/(n*s):.6f}"
              f" W/s={val/s:.6f} residual={(cov-diag+n*val)/(n*s):+.6f}")

    for exp in (1/3, 1/2, 2/3):
        q0 = floor(n/log(x)**exp)
        hits = [0]*n
        for q in range(q0, 2*q0):
            occupied = {i % q for i in ii} & {i % q for i in jj}
            for r in occupied:
                for i in range(r, n, q):
                    hits[i] += 1
        assert all(hits[i] == q0 for i in range(n) if real[i])
        fake = [i for i in range(n) if not real[i]]
        def error(d):
            num = sum(hits[i]**d for i in fake)
            assert num * n**(d-1) >= sum(hits[i] for i in fake)**d
            return num / q0**d
        val = fsum(w[i]*hits[i]**2 for i in fake) / (q0*q0*n*s)
        if exp == 1/3:
            scale = log(x)**(1/3) / (n*q0*q0)
            one = scale*fsum(w[i]*hits[i]**2 for i in fake if u[i] or v[i])
            none = scale*fsum(w[i]*hits[i]**2 for i in fake if not (u[i] or v[i]))
            assert isclose(one + none, val*s*log(x)**(1/3))
            print(f"  one={one:.6f} none={none:.6f} kappa2={kappa2(h):.6f}")
        print(f"  B={exp:.3f} Q={q0} false=",
              *(f"{error(d):.4f}" for d in (1, 2, 3)), f"weighted2/S={val:.6f}")


if __name__ == "__main__":
    dickman()
    exact_checks()
    samples(8192, 2, 1)
    samples(30030, 30030, -1)
    samples(32768, 32768, -1)
