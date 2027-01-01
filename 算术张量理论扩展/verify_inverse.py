"""Exact checks of the sharp projective-norm examples in trace-bounds.md."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial

from sympy import eye
from verify_cups import cup, edge, linear, monomial, plus, point, times


def coefficient(m, r, h):
    ell = m - h
    return F((-1)**ell * factorial(r + ell - 1) * factorial(h),
             factorial(r - 1) * factorial(m + r))


def inclusion():
    cells = 0
    for m, r in product(range(1, 25), range(1, 25)):
        coeff = [coefficient(m, r, m-ell) for ell in range(m+1)]
        assert all(coeff)
        for d in range(m+1):
            x = sum(comb(d, ell)*comb(m+r-d, m-ell)*coeff[ell]
                    for ell in range(d+1))
            assert factorial(r)*x == int(d == 0)
            cells += 1
    print(f"Subset inverse: 576 size pairs and {cells} incidence counts")


def example(m, r, root, odd):
    q = root**2
    n = 2*m + r + odd
    a = (m + 1)//2
    t = m + r - 2*a
    extra = [point(n, i) for i in range(2*m, 2*m+r)]
    spectator = monomial(n, (n-1, 2)) if odd else monomial(n)
    blocks, mixed = [], []
    for i in range(m):
        e, f = point(n, 2*i), point(n, 2*i+1)
        b = linear((F(1, 2*root), edge(n, 2*i, 2*i+1, eye(2*q))))
        L = plus(e, f, b)
        assert cup(L, L) == linear((F(3, 2), cup(e, f)))
        blocks.append(L)
        mixed.append(b)
    D = plus(*blocks, *extra, *([point(n, n-1)] if odd else []))
    data = times(n, [spectator, *[point(n, i) for i in range(2*a)], *extra[:t]])
    # Use one representative for each pair-swap orbit, as in the substitution.
    terms = []
    for powers in product(range(3), repeat=m):
        count = m - sum(powers)
        if not 0 <= count <= r:
            continue
        for sub in combinations(range(r), count):
            h = sum(powers[:a]) + sum(i < t for i in sub)
            coeff = coefficient(m, r, h) * F(4, 3)**a / 2**powers.count(2)
            factors = ([spectator] + [L for j, L in enumerate(blocks)
                                      for _ in range(powers[j])] + [extra[j] for j in sub])
            terms.append((coeff, times(n, factors)))
    answer = linear(*terms)
    assert times(n, [answer] + [D]*r) == data
    target = {w: x for w, x in answer.items() if all(i >= 2 for i in w[:2*m])}
    predicted = coefficient(m, r, a) * F(4, 3)**a
    assert target == linear((predicted, times(n, [spectator, *mixed])))
    # The matched coordinates on each pair are an orthogonal Schmidt expansion.
    assert sum(abs(x) for x in target.values()) == abs(predicted) * root**m


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    inclusion()
    cases = 0
    for m, r, root, odd in product(range(1, 4), range(1, 4), range(1, 4), (0, 1)):
        if (m == 3 and (root > 2 or r > 2)) or (m == 2 and root == r == 3):
            continue
        example(m, r, root, odd)
        cases += 1
    print(f"Full cup products of inverse examples: {cases} cases "
          "(k=2..7, r=1..3, quaternionic ranks 1, 4, 9)")
