"""Finite checks of divisor weights, the two endpoint identity, and conductors."""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, prod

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


def endpoint(u, T, z, R):
    assert T < u*z**R and u < T and u > z
    a = factors(u)
    prime = int(a == {u: 1})
    rough = int(min(a) >= z)
    L = factors(T)
    P = combine((prime, L))
    cut = {}
    D = {1: {}, -1: {}}
    for d in divisors(u):
        s = mu(d) * rough
        w = combine((1, L), (-1, factors(d)))
        if d*z**R <= T:
            cut = combine((1, cut), (s, w))
        elif d != u and s:
            assert not prime and z <= u // d < z**R
            D[s] = combine((1, D[s]), (1, w))
    signed = combine((1, D[1]), (-1, D[-1]))
    gap = combine((1, L), (-1, a))
    power = factors(min(a)) if len(a) == 1 and not prime else {}
    direct = combine((1, P), (-1, signed))
    recovered = combine((1, cut), (rough * mu(u) + prime, gap), (-rough, power))
    assert direct == recovered
    assert sum(mu(u//b) for b in divisors(u) if max(factors(b), default=1) < z) == rough * mu(u)
    # An auxiliary threshold is enough for the bilinear identity.
    U = combine((int(min(a) >= z+2), L))
    C = combine((1, U), (-1, P))
    return P, signed, direct, U, C, bool(D[1]), bool(D[-1])


def pair_checks():
    rows = pairs = squares = ties = 0
    signs = [[0, 0], [0, 0]]
    for x, z, R in [(400, 3, 4), (1875, 5, 4), (2187, 3, 5), (2240, 4, 4), (4200, 7, 4)]:
        T = 4*x
        cache = {}
        for u in range(x//2, 5*x//2+1):
            cache[u] = endpoint(u, T, z, R)
            rows += 1
            if min(factors(u)) >= z:
                squares += mu(u) == 0
                ties += sum(d*z**R == T and mu(d) != 0 for d in divisors(u))
        for sigma, h in [(1, 2), (1, -8), (-1, 2*(3*x//2)), (-1, 2*(7*x//4))]:
            for n in range(x+1, 2*x+1):
                m = sigma*n + h
                p, d, a, _, _, *lft = cache[n]
                q, e, b, u, c, *rgt = cache[m]
                lhs = combine((1, outer(p, q)), (-1, outer(d, e)))
                rhs = combine((1, outer(a, u)), (-1, outer(a, c)), (1, outer(d, b)))
                assert lhs == rhs
                pairs += 1
                for i in range(2):
                    for j in range(2):
                        signs[i][j] += lft[i] and rgt[j]
    assert all(map(all, signs)) and squares and ties
    print("endpoints, pairs, nonsquarefree rough, exact cutoffs:", rows, pairs, squares, ties)
    print("points with nonempty sign choices (overlap allowed):", signs)


def conductor_checks():
    checks = errors = 0
    for t in (2, -10, 620):
        weights = [(n, 1 + len(factors(n))) for n in range(211, 411)
                   if min(factors(n)) >= 5 and n not in factors(n)]
        # Squarefree family closed under divisors.
        moduli = [q for q in range(1, 241)
                  if mu(q) and gcd(q, t) == 1 and prod(p for p in factors(q) if p >= 5) <= 115]
        primitive, corrected = {1: 0}, {1: 0}
        for q in moduli[1:]:
            ds = divisors(q)
            # By CRT the primitive character kernel factors into nonprincipal kernels.
            def kernel(n, r):
                if gcd(n, r) != 1:
                    return 0
                return prod((p - 1) * int((n-t) % p == 0) - 1 for p in factors(r))
            main = sum(k for n, k in weights if gcd(q, n) == 1)
            delta = phi(q) * sum(k for n, k in weights if (n-t) % q == 0) - main
            primitive[q] = sum(k * kernel(n, q) for n, k in weights)
            correction = -sum(k * kernel(n, r) for r in ds if r > 1
                              for n, k in weights if gcd(n, q) != 1)
            corrected[q] = delta - correction
            assert F(delta, phi(q)) == F(sum(primitive[r] for r in ds) + correction, phi(q))
            assert primitive[q] == sum(mu(q//r)*corrected[r] for r in ds)
            checks += 1
            errors += correction != 0
    assert errors
    print("conductor tests, nonzero corrections:", checks, errors)


def triangular_checks():
    """Exact common increments, including padding primes inside the marked bands."""
    z, rough_tags = 5, ((5, 7), (11, 13))
    cells = [(i, j) for t in range(4) for i in range(t + 1) for j in (t-i,)]
    pairs = sorted(((i, k) for i in cells for k in cells if i <= k),
                   key=lambda e: sum(e[0]) + sum(e[1]))

    def tags(n):
        return tuple(sum(factors(n).get(p, 0) for p in band) for band in rough_tags)

    def vector(n):
        if min(factors(n), default=z) < z:
            return None, 0
        return tags(n), (-1) ** sum(factors(n).values())

    def table(h, l, b, scale, top):
        a = dict.fromkeys(pairs, 0)
        for n in range(1, top+1):
            u = scale*n
            if (u-b*scale) % l:
                continue
            i, s = vector(u)
            k, t = vector(u + h*scale)
            if s*t == 0:
                continue
            key = tuple(sorted((i, k)))
            if key in a:
                a[key] += s*t*(1 + (i == k))
        return a

    total = altered = 0
    for h, l, b in [(2, 1, 0), (4, 17, 7), (6, 17, 0)]:
        top = 2000
        base = table(h, l, b, 1, top)
        data = dict.fromkeys(pairs, F(0))
        masses = {}
        for q in [1, 5, 7, 11, 13, 35, 55, 77, 143, 19, 95]:
            d = 23
            assert gcd(q*d, l) == 1 and not any(tags(d))
            mass = F(4**len(factors(q)), q*d)
            step = tags(q)
            masses[step] = masses.get(step, 0) + mass
            observed = table(h, l, b, q*d, top)
            for key in pairs:
                data[key] += mass * observed[key]
        recovered = {}
        for i, k in pairs:
            residual = data[i, k]
            for v, mass in masses.items():
                if v == (0, 0):
                    continue
                lower = tuple(tuple(c-w for c, w in zip(cell, v)) for cell in (i, k))
                if min(lower[0]+lower[1]) >= 0:
                    residual -= mass * recovered[lower]
            recovered[i, k] = residual / masses[0, 0]
            assert recovered[i, k] == base[i, k]
            altered += residual != data[i, k]
            total += 1
    assert altered
    print("triangular inversions, nonzero off-diagonal contributions:", total, altered)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    pair_checks()
    conductor_checks()
    triangular_checks()
