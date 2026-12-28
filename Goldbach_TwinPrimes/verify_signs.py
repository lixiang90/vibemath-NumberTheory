"""Checks for XXV--XXXI. Python 3.10+. Standard library, no project imports."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import fsum, gcd, isqrt, log, prod
from random import Random

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def sign_sum(entries, signs):
    return sum(signs[i]*signs[j] for i, j in entries)


def exhaustive():
    """All 1024 input pairs, all 32 sign vectors, all 4 block characters."""
    n = 5
    qs = (2, 3)
    qn = len(qs)
    for xx, yy in product(range(2**n), repeat=2):
        x = [(xx >> i) & 1 for i in range(n)]
        y = [(yy >> i) & 1 for i in range(n)]
        entries = []
        for q in qs:
            for r in range(q):
                left = [i for i in range(r, n, q) if x[i]]
                right = [i for i in range(r, n, q) if y[i]]
                if left and right:
                    entries.append((left[0], right[0]))
        diag = sum(i == j for i, j in entries)
        coeff = Counter(tuple(sorted((i, j))) for i, j in entries if i != j)
        varnum = sum(c*c for c in coeff.values())
        signs = [sign_sum(entries, eps) for eps in product((-1, 1), repeat=n)]
        assert sum(signs) == 2**n * diag
        assert sum((v-diag)**2 for v in signs) == 2**n * varnum
        if not (xx & yy):
            assert sorted(signs) == sorted(-v for v in signs)
        walsh = [[(-1)**((v & (i//qn)).bit_count()) for i in range(n)]
                 for v in range(4)]
        assert sum(sign_sum(entries, eps) for eps in walsh) == 4*diag
        for i in range(n):
            a = b = ab = u = p = e = 0
            for q in qs:
                left = {j for j in range(n) if (j-i) % q == 0 and x[j]}
                right = {j for j in range(n) if (j-i) % q == 0 and y[j]}
                a += len(left)
                b += len(right)
                ab += len(left)*len(right)
                left.discard(i)
                right.discard(i)
                e += len(left & right)
                p += len(left)*len(right)-len(left & right)
                u += len(left)*len(right)
            fx, fy = a-qn*x[i], b-qn*y[i]
            assert qn*ab-a*b == qn*(p+e)-fx*fy
            assert u == p+e
            for d in (2, 3):
                base = p**d + x[i]*((p+fy)**d-p**d) + y[i]*((p+fx)**d-p**d)
                delta = (qn+fx+fy+p)**d - (p+fy)**d - (p+fx)**d + p**d
                assert (ab-e)**d - base == x[i]*y[i]*delta
                assert ab**d-base >= x[i]*y[i]*qn**d
    print("exhaustive inputs", 4**n, "sign evaluations", 8**n)


def local_checks():
    count = 0
    for p in (2, 3, 5, 7, 11):
        for h in range(p):
            if p == 2 and h:
                continue
            z = 1-F(2-int(h == 0), p)
            b = 1-F(1, p)
            a = b + F(p, (p-1)**2)
            c = F(1, p-1) if not h else -F(1, (p-1)**2)
            # Each position averages over q and the two step residues.
            by_n = [F(sum(bool((n+j*q) % p and (n+h+k*q) % p)
                          for j, k, q in product(range(p), repeat=3)),
                      p*(p-1)**2) for n in range(p)]
            for d in (1, 2, 3):
                assert sum(v**d for v in by_n)/p == (1-z)*b**d + z*a**d
            # For d=2 condition on two q residues, with n invertible.
            gamma = 1 if not h else F(p-2, p-1)
            for q, v in product(range(p), repeat=2):
                num = sum(sum((n+h+j*q) % p != 0 for j in range(p)) *
                          sum((n+h+k*v) % p != 0 for k in range(p)) for n in range(1, p))
                r = (q == 0)+(v == 0)
                assert F(num, (p-1)**3) == (gamma if r else 1) / b**r
            val = sum(1+c*int(i*j*k % p == 0)
                      for i, j, k in product(range(p), repeat=3) if i or j)
            assert val / p**3 == b*b*(1+c/p)+2*b*(1+c)/p
            count += 1
    print("local (p,h) pairs", count)


def multiplicity_checks():
    """Verify the exact ordered-pair parametrization before integration."""
    h = 120
    for q0 in range(1, h+1):
        direct = [sum(t % q == 0 for q in range(q0, 2*q0))**2
                  for t in range(1, h+1)]
        grouped = [0]*h
        for a, b in product(range(1, h//q0+1), repeat=2):
            if gcd(a, b) != 1:
                continue
            for v in range((q0-1)//min(a, b)+1, (2*q0-1)//max(a, b)+1):
                for t in range(a*b*v, h+1, a*b*v):
                    grouped[t-1] += 1
        assert direct == grouped
    print("ordered multiplicities", h*h)


def sieve(n):
    flags = bytearray([1])*(n+1)
    flags[0] = flags[1] = 0
    for p in range(2, isqrt(n)+1):
        if flags[p]:
            flags[p*p::p] = bytes((n-p*p)//p+1)
    return flags


PRIME = sieve(200000)
PRIMES = [p for p, flag in enumerate(PRIME) if flag]


def constants(h):
    assert 0 < h < len(PRIME) and h % 2 == 0
    eta = 0.25
    var = lower = mean = 1.0
    for p in PRIMES:
        div = h % p == 0
        z = 1-(2-int(div))/p
        b = 1-1/p
        a = b+p/(p-1)**2
        c = 1/(p-1) if div else -1/(p-1)**2
        gamma = 1 if div else (p-2)/(p-1)
        eta *= (1-z)*b*b+z*a*a
        var *= b*b*(1+c/p)+2*b*(1+c)/p
        mean *= gamma*(1+1/(p*(p-1)))**2+(1-gamma)*b*b
        if not div:
            lower *= 1+c
    return eta, var, lower/2, mean*2*log(2)**2


def g1(j, k, length):
    """Integral over the reference location after averaging the two moduli."""
    knots = {F(0), F(1)}
    for s in (j, k):
        for b in (1, 2):
            a = F(abs(s)*b, 1)/length
            knots.add(min(F(1), max(F(0), 1-a if s > 0 else a)))
    def hit(s, r):
        return max(F(0), min(F(1), length*(1-r if s > 0 else r)/abs(s)-1))
    def poly(r):
        return hit(j, r)*hit(k, r)
    knots = sorted(knots)
    return sum((b-a)*(poly(a)+4*poly((a+b)/2)+poly(b))/6
               for a, b in zip(knots, knots[1:]))


def finite_first(h, q0, n, logx):
    length = F(n, q0)
    steps = [i for i in range(-(n//q0), n//q0+1) if i]
    def totient(v):
        return sum(gcd(i, abs(v)) == 1 for i in range(1, abs(v)+1))
    total = F(0)
    for j, k in product(steps, repeat=2):
        gamma = prod(F(p-2, p-1) for p in PRIMES if p <= abs(j*k) and j*k % p == 0 and h % p)
        total += g1(j, k, length)*gamma*F(abs(j*k), totient(j)*totient(k))
    return 2*n*float(total)/logx


def first_map(indices, q):
    first = {}
    for i in indices:
        first.setdefault(i % q, i)
    return first


def observations(x, h, step, exp, mode="original", trials=0):
    first, last = (x+1, 2*x) if step == 1 else (x//3+1, 2*x//3)
    n = last-first+1
    left = [i for i in range(n) if PRIME[first+i]]
    right = [i for i in range(n) if PRIME[h+step*(first+i)]]
    real = set(left) & set(right)
    if mode != "original":
        keep = set() if mode == "zero" else {min(real)}
        right = [i for i in right if i not in real-keep]
        real = set(left) & set(right)
        assert real == keep
    logx = log(x)
    q0 = int(n/logx**exp)
    length = n/q0
    hits = [0]*n
    diag = 0
    counts = Counter()
    for q in range(q0, 2*q0):
        l, r = first_map(left, q), first_map(right, q)
        for label in l.keys() & r.keys():
            i, j = l[label], r[label]
            if i == j:
                diag += 1
            else:
                counts[(min(i, j), max(i, j))] += 1
            for z in range(label, n, q):
                hits[z] += 1
    assert all(hits[i] == q0 for i in real)
    assert diag <= q0*len(real)
    var = sum(c*c for c in counts.values())/q0**2
    print(f"X={x} h={h} H={n} B={exp:.4f} Q={q0} K={length:.5f} {mode}"
          f" T0={len(real)} D0={diag/q0:.6f} V={var:.7f}")
    if mode == "original":
        eta, vc, low, mean = constants(h)
        single = set(left) ^ set(right)
        def weight(i):
            return log(first+i)*log(h+step*(first+i))*(hits[i]/q0)**2
        one = fsum(weight(i) for i in single)
        none = fsum(weight(i) for i in range(n) if i not in single and i not in real)
        b1 = finite_first(h, q0, n, logx)
        y = length**2/logx
        vmain = vc*log(2)**2*(length/logx)**2*log(length)
        print(f"  eta={eta:.7f} vc={vc:.7f} low={low:.7f} mean={mean:.7f} Vmain={vmain:.7f}")
        print(f"  E1={one:.4f} B1={b1:.4f} E0={none:.4f} B0={eta*n*y*y:.4f}")
    if trials:
        rng = Random(20261229)
        positives = zero = passed = total = squares = 0
        triples = [(i, j, k) for (i, j), k in counts.items()]
        for _ in range(trials):
            eps = [1 if rng.getrandbits(1) else -1 for i in range(n)]
            noise = sum(k*eps[i]*eps[j] for i, j, k in triples)
            positives += diag+noise > 0
            zero += diag+noise == 0
            passed += 2*(diag+noise) > q0
            total += noise
            squares += noise*noise
        print(f"  samples={trials} positive={positives} zero={zero} pass={passed}"
              f" avg={diag/q0+total/(q0*trials):.6f} second={squares/(trials*q0*q0):.7f}")


if __name__ == "__main__":
    exhaustive()
    local_checks()
    multiplicity_checks()
    for label in ("original", "zero", "one"):
        observations(1024, 2, 1, 2/3, label, 2048)
    for x, h, step in [(8192, 2, 1), (30030, 30030, -1), (32768, 32768, -1)]:
        observations(x, h, step, 1/3)
        observations(x, h, step, 2/3)
