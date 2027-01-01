"""Finite checks for higher-weight.md and hodge-gap.md. Integers only."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, factorial, prod
from sympy import Matrix
from verify_cups import inertia


def polynomial(n, edges, q=1):
    # Signed permutation terms. A nontrivial cycle gets one trace of I_q.
    var = {(i, i): i for i in range(n)}
    for t, (i, j) in enumerate(edges, n):
        var[i, j] = var[j, i] = t
    P = Counter()
    for perm in permutations(range(n)):
        if any((i, j) not in var for i, j in enumerate(perm)):
            continue
        weight = (-1)**sum(x > y for x, y in combinations(perm, 2))
        seen = set()
        for i in range(n):
            if i not in seen and perm[i] != i:
                weight *= q
                j = i
                while j not in seen:
                    seen.add(j)
                    j = perm[j]
        P[tuple(sorted(var[i, j] for i, j in enumerate(perm)))] += weight
    return P


def derivative(P, word):
    result = {}
    for term, coeff in P.items():
        left = list(term)
        for v in word:
            c = left.count(v)
            if not c:
                break
            coeff *= c
            left.remove(v)
        else:
            result[tuple(left)] = coeff
    return result


def derivative_dimensions(P, n, d):
    dims = []
    for k in range(n+1):
        words = sorted({w for term in P for w in combinations(term, k)})
        assert all(0 <= i < d for w in words for i in w)
        rows = [derivative(P, w) for w in words]
        rows = [r for r in rows if r]
        index = sorted(set().union(*rows))
        dims.append(Matrix([[r.get(i, 0) for i in index] for r in rows]).to_DM().rank())
    return dims


def square_relations(edges, P):
    # (11), in coordinates of each 4-cycle.
    for i in range(4):
        assert not derivative(P, (i, i))
    for v, (i, j) in enumerate(edges, 4):
        assert not derivative(P, (v, i)) and not derivative(P, (v, j))
        assert derivative(P, (v, v)) == {w: -2*x for w, x in derivative(P, (i, j)).items()}
    # A squarefree remaining edge set permits diagonal indices on isolated vertices.
    words = Counter()
    for k in range(5):
        for chosen in combinations(edges, k):
            used = set().union(*chosen)
            words[k + 4 - len(used)] += 1
    assert max(words) == 4 and words[4] == 2


def four():
    all_edges = tuple(combinations(range(4), 2))
    hist = Counter()
    for mask in range(64):
        edges = [e for j, e in enumerate(all_edges) if mask >> j & 1]
        d = 4 + len(edges)
        P = polynomial(4, edges)
        D = sum(all(tuple(sorted((u, v))) in edges
                    for u in e for v in range(4) if v not in e)
                for e in all_edges if e not in edges)
        matches = sum(not set(e) & set(f) for e, f in combinations(edges, 2))
        h = 6 + 2*(len(edges)+D) + min(matches, 2)
        assert derivative_dimensions(P, 4, d) == [1, d, h, d, 1]
        middle = list(combinations_with_replacement(range(d), 2))
        jet = [()] + [(j,) for j in range(d)] + middle
        # Real congruence form after removing the degree-dependent complex
        # phases and positive powers of 2 in derivatives at z=w=i*o.
        at_unit = {}
        for w, coeff in P.items():
            for k in range(5):
                for t in set(combinations(w, k)):
                    if sum(v >= 4 for v in t) == sum(v >= 4 for v in w):
                        factor = prod(factorial(w.count(v))//factorial(w.count(v)-t.count(v))
                                      for v in set(t))
                        at_unit[t] = at_unit.get(t, 0)+coeff*factor
        def signature(rows):
            return inertia([[at_unit.get(tuple(sorted(a+b)), 0) for b in rows] for a in rows])
        assert signature(middle)[:2] == (h-(d-1+D), d-1+D)
        assert signature(jet)[:2] == (1+h-D, d+D)
        if D == 2:
            square_relations(edges, P)
        hist[D] += 1
    assert hist == {0: 55, 1: 6, 2: 3}
    print("All 64 labeled graphs. Counts by defect D:", dict(hist))


def complete():
    def choose(n, j):
        return comb(n, j) if 0 <= j <= n else 0

    for n in range(1, 7):
        edges = tuple(combinations(range(n), 2))
        h = derivative_dimensions(polynomial(n, edges), n, n+len(edges))
        assert h == [comb(n, j)**2 - choose(n, j-1)*choose(n, j+1) for j in range(n+1)]
        assert sum(h)*(n+2) == comb(2*n+2, n+1)
        print(f"Rank one at n={n}: {h}, total {sum(h)}")
    for n, expected in [(3, [1, 6, 6, 1]), (4, [1, 10, 21, 10, 1])]:
        edges = tuple(combinations(range(n), 2))
        assert derivative_dimensions(polynomial(n, edges, 2), n, n+len(edges)) == expected


def five():
    edges = tuple(combinations(range(5), 2))
    P = polynomial(5, edges, q=2)
    h = derivative_dimensions(P, 5, 5+len(edges))
    assert h == [1, 15, 55, 55, 15, 1]
    print("Five vertices, rank-two projection:", h, "total", sum(h))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    four()
    complete()
    five()
