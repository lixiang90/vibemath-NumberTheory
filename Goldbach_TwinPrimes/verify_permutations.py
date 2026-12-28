"""Exact checks for 加法约束下的约数反射 IV. Python 3.10+, standard library.

Large M in theorem 1 is not simulated. The S_8 example uses one Chebyshev
factor and tests every restriction to two edges of a permutation.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial, lcm, prod


def partitions(n, lower=1):
    if not n:
        yield ()
    for length in range(lower, n+1):
        for tail in partitions(n-length, length):
            yield (length,) + tail


def size(parts):
    return factorial(sum(parts))//prod(j**k*factorial(k)
                                       for j, k in Counter(parts).items())


def coefficients(parts):
    values = [1]
    for length in parts:
        new = values+[0]*length
        for i, value in enumerate(values):
            new[i+length] -= value
        values = new
    for i in range(1, len(values)):
        values[i] += values[i-1]
    assert values.pop() == 0
    return values


def gram(m):
    scale = factorial(m)
    mean = [0]*m
    matrix = [[0]*m for _ in range(m)]
    total = 0
    for parts in partitions(m):
        mult = size(parts)
        total += 1
        row = coefficients(parts)
        sign = (-1)**(len(parts)-1)
        assert row[::-1] == [sign*u for u in row]
        assert sum(row) == m*int(len(parts) == 1)
        for i, a in enumerate(row):
            if a:
                mean[i] += mult*a
                for j, b in enumerate(row):
                    matrix[i][j] += mult*a*b
    assert mean == [scale]+[0]*(m-1)
    assert all(matrix[i][j] == int(i == j)*scale for i in range(m) for j in range(m))
    return total


def cycles(perm):
    used = set()
    lengths = []
    for start in range(len(perm)):
        if start in used:
            continue
        j, length = start, 0
        while j not in used:
            used.add(j)
            length += 1
            j = perm[j]
        lengths.append(length)
    return tuple(sorted(lengths))


def chebyshev(d, x):
    a, b = Q(1), x
    for _ in range(d):
        a, b = b, 2*x*b-a
    return a


def check_example():
    m, degree = 8, 4
    scale = factorial(m)
    types = {p: size(p) for p in partitions(m)}
    def poly(x):
        return chebyshev(degree, Q(m+1-2*x, m-1))/chebyshev(degree, Q(m+1, m-1))
    raw = {p: poly(p.count(1)) for p in types}
    alpha = sum(raw[p]*w for p, w in types.items())/scale
    q = {p: (x-alpha)/(1-alpha) for p, x in raw.items()}
    f = {p: (-1)**(len(p)-1)*x for p, x in q.items()}
    assert max(map(abs, f.values())) == f[(m,)] == 1
    assert all(sum(g[p]*w for p, w in types.items()) == 0 for g in (q, f))
    # Every feasible pair of specified edges is tested. A single-edge
    # constraint is a disjoint union of these, including repeat queries.
    den = lcm(*(v.denominator for v in f.values()))
    numerator = {p: int(v*den) for p, v in f.items()}
    counts = Counter()
    sums = defaultdict(int)
    parity = defaultdict(int)
    pairs = list(combinations(range(m), 2))
    for perm in permutations(range(m)):
        p = cycles(perm)
        u = numerator[p]
        counts[p] += 1
        parity[(-1)**(len(p)-1)] += u
        for i, j in pairs:
            sums[i, j, perm[i], perm[j]] += u
    assert counts == types and dict(parity) == {-1: 0, 1: 0}
    assert len(sums) == len(pairs)*m*(m-1) and not any(sums.values())
    # Compute the modified probabilities for theta=-1 directly, by types.
    pi = {(p, r): (1-f[p]*f[r])*Q(a*b, scale**2)
          for p, a in types.items() for r, b in types.items()}
    assert min(pi.values()) == pi[(m,), (m,)] == 0 and sum(pi.values()) == 1
    for p, a in types.items():
        assert sum(pi[p, r] for r in types) == Q(a, scale)
    tv = sum(abs(u-Q(types[p]*types[r], scale**2))
             for (p, r), u in pi.items())/2
    assert tv == (sum(abs(f[p])*a for p, a in types.items())/scale)**2/2
    assert tv >= Q(1, m*m)
    d = [p for p in types if len(p) == 2 and m < 3*p[0] and 5*p[0] < 2*m]
    assert d == [(3, 5)] and pi[d[0], d[0]] == 0
    rows = {p: coefficients(p) for p in types}
    v = [sum(rows[p][i]*f[p]*a for p, a in types.items())/scale for i in range(m)]
    assert sum(v) == 1 and all(v[i] == 0 for i in range(m-degree-1))
    for i in range(m):
        for j in range(m):
            val = sum(u*rows[p][i]*rows[r][j] for (p, r), u in pi.items())
            assert val == int(i == j == 0)-v[i]*v[j]
    print(f"S_{m}: {scale} permutations, {len(types)} types, {len(sums)} "
          f"two-edge restrictions and both parity classes exact")
    print(f"degree={degree}, alpha={alpha}, denominator={den}, TV={tv} = {float(tv):.9f}")
    print("E[F f] =", " ".join(map(str, v)))
    print(f"Two full cycles: 1/{m*m} -> 0, two (3,5) types: "
          f"{Q(types[d[0]], scale)**2} -> 0")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O to run assertions.")
    total = sum(gram(m) for m in range(1, 25))
    print(f"M=1..24: {total} types checked, reversal, mass, mean and Gram exact")
    check_example()
