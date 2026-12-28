"""Finite checks for XXXII--XXXVI. Python 3.10+, standard library only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, fsum, gcd, isqrt, log, prod, sqrt

if not __debug__:
    raise RuntimeError("Please run without -O.")


def marks():
    """Two colours, K0=2, six cells, two different prime labels per cell."""
    cells = tuple(range(6))
    groups = [cells[::2], cells[1::2]]

    def chosen(occupied):
        for group in groups:
            hit = [i for i in group if i in occupied]
            if len(hit) >= 2:
                return tuple(hit[:2])
        return ()

    choices = [t for g in groups for t in combinations(g, 2)]
    qualified = multiple = 0
    for mask in range(1 << 12):
        support = {i for i in range(12) if mask >> i & 1}
        counts = Counter(i // 2 for i in support)
        total, ways = F(0), 0
        for u, v in choices:
            for left in (2*u, 2*u+1):
                for right in (2*v, 2*v+1):
                    if left not in support or right not in support:
                        continue
                    rest = Counter(i // 2 for i in support - {left, right})
                    # Only the remaining integer and the chosen cells are known.
                    if chosen(set(rest) | {u, v}) == (u, v):
                        ways += 1
                        total += F(1, (1+rest[u])*(1+rest[v]))
        expected = any(sum(i in counts for i in g) >= 2 for g in groups)
        assert total == int(expected)
        if not expected:
            assert len(counts) <= 2
        qualified += expected
        multiple += ways > 1
    print("masks=4096 qualified=", qualified, "multiple=", multiple)


def mu_phi(r):
    t, mu, phi = r, 1, r
    for s in range(2, isqrt(r)+1):
        if t % s == 0:
            mu = -mu
            phi -= phi // s
            t //= s
            if t % s == 0:
                return 0, 0
    if t > 1:
        mu = -mu
        phi -= phi // t
    return mu, phi


def local():
    # c_r(n) by the divisor formula, separately from the residue average.
    cases = 0
    for r in range(1, 46):
        mu, phi = mu_phi(r)
        if not mu:
            continue
        units = [j for j in range(r) if gcd(r, j) == 1]
        assert phi == len(units)
        c = [sum(d*mu_phi(r//d)[0] for d in range(1, r+1)
                 if r % d == n % d == 0) for n in range(r)]
        for n, d in product(range(r), repeat=2):
            assert sum(c[(n-d*u) % r] for u in units) == c[n]*c[d]
            cases += 1
    affine = 0
    for s in (2, 3, 5, 7, 11, 13, 17, 19, 23):
        for a, h, sigma in product(range(3, 40, 2), range(-10, 11, 2), (-1, 1)):
            e = a*(h+2)-2
            good = sum(n*(a*sigma*n+e) % s != 0 for n in range(s))
            expected = F(s, s-1) if (a*e) % s == 0 else 1-F(1, (s-1)**2)
            assert F(good*s, (s-1)**2) == expected
            if (a-1) % s == 0:
                assert ((a*e) % s == 0) == (h % s == 0)
            affine += 1
    print("Ramanujan cases=", cases, "affine cases=", affine)


def sieve(limit):
    prime = bytearray(b"\x01") * (limit+1)
    prime[0:2] = b"\x00\x00"
    for p in range(2, isqrt(limit)+1):
        if prime[p]:
            prime[p*p::p] = bytes(limit//p-p+1)
    return prime


def factor_counts(prime, limit):
    big = bytearray(limit+1)
    distinct = bytearray(limit+1)
    largest = [1]*(limit+1)
    for s in range(2, limit+1):
        if not prime[s]:
            continue
        for j in range(s, limit+1, s):
            largest[j] = s
            distinct[j] += 1
        step = s
        while step <= limit:
            for j in range(step, limit+1, step):
                big[j] += 1
            step *= s
    # Check the recurrence allowing ties for the largest prime.
    for n in range(2, limit+1):
        q = largest[n]
        d = n//q
        assert prime[q] and n == d*q and largest[d] <= q
        assert big[n] == 1+big[d] and distinct[n] == distinct[d]+(d % q != 0)
    return big, distinct


def sign_stats(left, right, length):
    # Exact first and second moments, common signs for every modulus.
    Q = length//4
    diagonal = 0
    counts = Counter()
    for q in range(Q, 2*Q):
        first, second = {}, {}
        for i in left:
            first.setdefault(i % q, i)
        for i in right:
            second.setdefault(i % q, i)
        for r in first.keys() & second.keys():
            u, v = first[r], second[r]
            if u == v:
                diagonal += 1
            else:
                counts[min(u, v), max(u, v)] += 1
    t = len(set(left) & set(right))
    assert 0 <= diagonal <= Q*t
    return t, F(diagonal, Q), F(sum(v*v for v in counts.values()), Q*Q)


def trials():
    # A toy family for arithmetic checks. It is NOT a choice of H parameters.
    family = [u*v for u in (5, 7, 11, 13) for v in (17, 19, 23)
              if (u*v) % 6 == 1]
    print("toy a =", family)
    norm = sum(F(1, a) for a in family)
    maximum = 2**16
    prime = sieve(max(family)*(2*maximum+4))
    omega, distinct = factor_counts(prime, 3*maximum)
    singular = 2*prod(1-1/(s-1)**2 for s in range(3, 3*maximum) if prime[s])
    print("S2 cut =", f"{singular:.8f}")
    for power in (12, 14, 16):
        x = 1 << power
        for h, sigma, start, end, label in (
            (2, 1, x, 2*x, "shift"),
            (2*x, -1, 2*x//3, 4*x//3, "sum")):
            ns = range(start+1, end+1)
            ps = [n for n in ns if prime[n]]
            values = [h+sigma*n for n in ps]
            layers = Counter(omega[v] for v in values)
            free = Counter(omega[v] for v in values if omega[v] == distinct[v])
            mass = log(log(x)) if sigma == 1 else fsum(
                1/s for s in range(2, 3*x+1) if prime[s] and h % s)
            ratios = [layers[k]*log(x)**2*factorial(k-1)
                      / (singular*len(ns)*mass**(k-1)) for k in range(1, 5)]
            print(label, power, "k=1..4", [layers[k] for k in range(1, 5)],
                  "squarefree", [free[k] for k in range(1, 5)],
                  "ratios", " ".join(f"{v:.4f}" for v in ratios))
            pairs = {a: sum(prime[a*(m+2)-2] for m in values)
                     for a in family+[1]}
            assert pairs[1] == layers[1]
            average = sum(F(pairs[a], a) for a in family)/norm
            pairs[1] = 0
            assert sum(F(pairs[a], a) for a in family)/norm == average
            for m in values:
                assert all((a*(m+2)-2-m) % 6 == 0 for a in family)
            print("  a!=1", [pairs[a] for a in family],
                  "weighted", f"{float(average):.4f}")
            if power == 12:
                for k in (1, 2, 3):
                    ys = [n for n in ns if omega[h+sigma*n] == k]
                    t, mean, var = sign_stats(ps, ys, len(ns))
                    assert t == layers[k]
                    print("  signs", k, "T", t, "mean", str(mean),
                          f"{float(mean):.4f}", "sd", f"{sqrt(var):.5f}")


if __name__ == "__main__":
    marks()
    local()
    trials()
