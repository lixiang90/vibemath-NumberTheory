"""Finite checks for cycle-rr.md and spectral-rank.md. Python 3.10+, SymPy.
Run python verify_cycles.py without -O. No numerical data or network needed.
H[i*d:(i+1)*d, j*d:(j+1)*d] maps the space at j to the space at i.
All examples use exact integers, Gaussian integers, or rational coefficients.
"""
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod
from random import Random

import sympy as sp


def subsets(items):
    for size in range(len(items) + 1):
        yield from combinations(items, size)


def block(H, d, i, j):
    return H[i*d:(i+1)*d, j*d:(j+1)*d]


def put(H, d, i, j, a):
    H[i*d:(i+1)*d, j*d:(j+1)*d] = a
    H[j*d:(j+1)*d, i*d:(i+1)*d] = a.H


def trace_product(mats):
    return sp.expand(prod(mats, start=sp.eye(mats[0].rows)).trace())


def cycle_poly(w, H, d, multiplicity, vertices=None):
    """One block plus its conjugate (multiplicity 2), or a self-dual block (1)."""
    vertices = tuple(range(len(w)) if vertices is None else vertices)
    edges = {(i, j): block(H, d, i, j) for i in vertices for j in vertices}
    half = sp.Rational(multiplicity, 2)

    @lru_cache(None)
    def visit(v):
        if not v:
            return sp.Integer(1)
        i, rest = v[0], v[1:]
        ans = w[i] * visit(rest)
        for length in range(1, len(v)):
            for chain in permutations(rest, length):
                if chain[0] > chain[-1]:  # reverse traversal represents the same part
                    continue
                path = (i,) + chain + (i,)
                mats = [edges[x, y] for x, y in zip(path, path[1:])]
                if any(a.is_zero_matrix for a in mats):
                    continue
                tr = trace_product(mats)
                weight = half * tr if length == 1 else multiplicity * sp.re(tr)
                ans -= weight * visit(tuple(j for j in rest if j not in chain))
        return sp.expand(ans)

    return visit(vertices)


def principal_poly(w, H, d, multiplicity):
    """Independent principal-minor expansion in the ring with x_i^2 = 0."""
    n = len(w)
    coeff = {(): sp.Integer(1)}
    for v in list(subsets(range(n)))[1:]:
        raw = sum(H.extract(idx, idx).det()
                  for idx in product(*(range(i*d, (i+1)*d) for i in v)))
        if multiplicity == 2:
            coeff[v] = sp.expand(raw)
        else:
            assert multiplicity == 1
            cross = sum(coeff[t] * coeff[tuple(i for i in v if i not in t)]
                        for t in subsets(v) if t and t != v)
            coeff[v] = sp.expand((raw - cross) * sp.Rational(1, 2))
    return sp.expand(sum((-1)**len(v) * c * prod(w[i] for i in range(n) if i not in v)
                         for v, c in coeff.items()))


def quaternion(a, b, c, d):
    x, y = a + b*sp.I, c + d*sp.I
    return sp.Matrix([[x, y], [-sp.conjugate(y), sp.conjugate(x)]])


def mode(rng, kind):
    def z():
        return rng.randrange(-2, 3)
    if kind == 1:
        return quaternion(z(), z(), z(), z())
    return sp.Matrix(2, 2, [z() + sp.I*z() for _ in range(4)])


def dense_tests(rng):
    cases = 0
    for mult in [1, 2]:
        for n in [3, 4, 5, 6]:
            H = sp.zeros(2*n)
            for i, j in combinations(range(n), 2):
                put(H, 2, i, j, mode(rng, mult))
            w = [rng.randint(-3, 3) for _ in range(n)]
            assert cycle_poly(w, H, 2, mult) == principal_poly(w, H, 2, mult)
            # Rayleigh difference at signed real widths.
            def shifted(i, j):
                return cycle_poly([x + i*(v == 0) + j*(v == 1)
                                   for v, x in enumerate(w)], H, 2, mult)
            assert shifted(1, 0)*shifted(0, 1) >= shifted(0, 0)*shifted(1, 1)
            cases += 1
    return cases


def mixed_test(rng, m):
    # A cycle in a graph with chords, crossing edges and a complementary edge.
    n, d = m + 2, 2
    base = sp.zeros(d*n)
    def real():
        return sp.Matrix(2, 2, [rng.randrange(-2, 3) for _ in range(4)])
    for i, j in combinations(range(n), 2):
        put(base, d, i, j, real())
    w = [2*i-3 for i in range(n)]
    rest = cycle_poly(w, base, d, 2, range(m, n))
    assert rest != 0
    mu, nu = list(range(1, m+1)), list(range(3, m+3))
    paths = [real() for _ in range(m-1)]
    close = real()
    while trace_product([close.H] + paths[::-1]) == trace_product([close.H] + paths):
        paths = [real() for _ in range(m-1)]
    ordered = 2*trace_product([close.H] + paths[::-1])
    for marked in [False, True]:
        delta = 0
        for s in subsets(range(m)):
            H, widths = base.copy(), list(w)
            for i in s:
                if i == m-1 and marked:
                    widths[m-1] += 7
                    continue
                a, b, inc = (i, i+1, paths[i]) if i < m-1 else (0, m-1, close)
                put(H, d, b, a, block(H, d, b, a) + inc)
                widths[a] += mu[i]
                widths[b] += nu[i]
            delta += (-1)**(m-len(s)) * cycle_poly(widths, H, d, 2)
        expected = (7*prod(mu[:-1]) if marked else
                    prod(mu[:-1])*nu[-1] + prod(nu[:-1])*mu[-1] - ordered)
        assert delta == rest*expected, (m, marked, delta, rest*expected)


def rank_condition(B, k, d, mult):
    groups = list(subsets(range(k)))
    for left, right in product(groups, repeat=2):
        need = len(left) + len(right) - k
        if need <= 0:
            continue
        rows = [d*i+t for i in left for t in range(d)]
        cols = [d*j+t for j in right for t in range(d)]
        if mult * B.extract(rows, cols).rank() < 2*need:
            return False
    return True


def bipartite_length(B, k, d, mult):
    H = sp.zeros(2*k*d)
    H[:k*d, k*d:] = B
    H[k*d:, :k*d] = B.H
    return (-1)**k * cycle_poly([0]*(2*k), H, d, mult)


def permanent_tests():
    """Compare the two finite-orbit bounds with the actual coefficient."""
    rng = Random(12345)
    for _ in range(24):
        k, d = 3, 4
        modes = [sp.Matrix(k, k, [rng.randrange(-2, 3) for _ in range(k*k)])
                 for _ in range(d)]
        B = sp.zeros(k*d)
        E = sp.zeros(k)
        eta = sp.Integer(0)
        for i, j in product(range(k), repeat=2):
            a = [M[i, j] for M in modes]
            B[d*i:d*i+d, d*j:d*j+d] = sp.diag(*a)
            E[i, j] = sum(t*t for t in a)
            if E[i, j]:
                eta = max(eta, max(t*t for t in a) / E[i, j])
        lower = per = 0
        for sig in permutations(range(k)):
            per += prod(E[i, sig[i]] for i in range(k))
            for label in permutations(range(d), k):
                lower += prod(modes[label[i]][i, sig[i]]**2 for i in range(k))
        h = bipartite_length(B, k, d, 2)
        assert lower <= h <= factorial(k)*per
        assert abs(h-per) <= (prod(1+j*eta for j in range(k))-1)*per
    print("permanent and distinct-orbit bounds: 24 passed")


def paired_blocks(s, t):
    B = sp.zeros(4)
    for index, pair in enumerate(zip(s, t)):
        i, j = divmod(index, 2)
        B[2*i:2*i+2, 2*j:2*j+2] = sp.diag(*pair)
    return B


def rank_tests(rng):
    cases = positive = 0
    for bits in product(range(2), repeat=9):
        B = sp.Matrix(3, 3, bits)
        h = bipartite_length(B, 3, 1, 2)
        assert h == B.det()**2
        assert (h > 0) == rank_condition(B, 3, 1, 2)
        positive += int(bool(h > 0))
        cases += 1
    pairs = list(product(range(2), repeat=4))
    for a, b in product(pairs, repeat=2):
        B = paired_blocks(a, b)
        h = bipartite_length(B, 2, 2, 2)
        assert h >= 0 and (h > 0) == rank_condition(B, 2, 2, 2)
        positive += int(bool(h > 0))
        cases += 1
    for mult in [1, 2]:
        for k in [2, 3]:
            for _ in range(6):
                B = sp.zeros(2*k)
                for i, j in product(range(k), repeat=2):
                    if rng.randrange(4):
                        B[2*i:2*i+2, 2*j:2*j+2] = mode(rng, mult)
                h = bipartite_length(B, k, 2, mult)
                assert h >= 0 and (h > 0) == rank_condition(B, k, 2, mult)
                positive += int(bool(h > 0))
                cases += 1
    return cases, positive


def examples():
    triangle = []
    for phase in [1, sp.I, -1]:
        H = sp.ones(3) - sp.eye(3)
        put(H, 1, 0, 2, sp.Matrix([[phase]]))
        triangle.append(cycle_poly([0]*3, H, 1, 2))
    assert triangle == [-2, 0, 2]
    square = [bipartite_length(sp.Matrix([[1, 1], [1, t]]), 2, 1, 2)
              for t in (1, sp.I, -1)]
    assert square == [0, 2, 4]
    deficient = sp.zeros(9)
    for i, j in product(range(3), repeat=2):
        deficient[3*i:3*i+3, 3*j:3*j+3] = sp.diag(1, int(i == 2), int(i == 2))
    assert deficient.rank() == 3 and not rank_condition(deficient, 3, 3, 2)
    assert bipartite_length(deficient, 3, 3, 2) == 0
    for k, h in product(range(1, 4), range(1, 5)):
        B = sp.kronecker_product(sp.ones(k), sp.eye(h))
        assert bipartite_length(B, k, h, 2) == factorial(k)**2 * comb(h, k)
    print("triangle", triangle, "square", square)
    print("full support rank obstruction and 12 multiplicity tests passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please run without -O to enable the checks.")
    rng = Random(20261228)
    examples()
    print("principal-minor and Rayleigh tests:", dense_tests(rng))
    for size in [3, 4, 5]:
        mixed_test(rng, size)
    print("cycle and marked path differences: 6 passed")
    print("bipartite tests (total, positive):", rank_tests(rng))
    permanent_tests()
