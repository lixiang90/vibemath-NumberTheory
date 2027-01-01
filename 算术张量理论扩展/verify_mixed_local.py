"""Exact linear checks for the local obstructions in mixed-relaxation.md.

Use Python 3.10+ with its standard library. Coordinates in the target are
(p,u), (p,v), (q,u), (q,v) in that order. Ranks are over the rationals.
"""
from fractions import Fraction as Q
from itertools import product


def rank(columns):
    basis = {}
    for column in columns:
        v = [Q(x) for x in column]
        for p, b in sorted(basis.items()):
            if v[p]:
                v = [x - v[p]*y for x, y in zip(v, b)]
        p = next((i for i, x in enumerate(v) if x), None)
        if p is not None:
            basis[p] = [x/v[p] for x in v]
    return len(basis)


def check_pair(a, b, f):
    """V = T; W has arrows a, b from its top line, f maps V to W."""
    assert a != (0, 0)
    Z = (0, 0)
    x, bp, bq = a + b, tuple(-x for x in f) + Z, Z + tuple(-x for x in f)
    # Full differential, versus the one with p restored to the Euler product.
    full, restricted = [x, bp, bq], [x, bq]
    f_rank, s_rank = rank(full), rank(restricted)
    h1u, h2u = 3-f_rank, 4-f_rank
    h1s, h2s = 2-s_rank, 3-s_rank
    # H^0 Q_p, H^1 Q_p and the boundary of the local generator.
    r = rank([a, f])-1
    q0, q1 = 1-r, 1-r
    delta = rank(restricted + [bp])-s_rank if q0 else 0
    # Image in H^2(U) of those vectors whose p-component lies on the line a.
    domain = [a + Z, Z + (1, 0), Z + (0, 1)]
    comparison = rank(full + domain)-f_rank
    assert (h1u-h1s) + delta == q0
    assert delta + comparison == h2s
    assert comparison + q1 == h2u
    assert h1u - h2u == h1s - h2s == -1
    return h1s, h1u, q0, delta, h2s, comparison, h2u, q1


def acyclic_example():
    # T -> K -> 1. On the pure parts the two rows have rank profiles
    # (0,1,1) and (1,1,0), at one marked prime. K has monodromy 1.
    # At p the second row of the weak complex after restoring p is (0,1,0).
    # Rows in degree one ordered as (K top, T residue).
    # q is retained globally, so both q-residue coordinates occur.
    # Target coordinates are (1 top, K residue at p, K residue at q).
    # The p condition kills only the T residue at p in the source.
    top, p, q = (1, 1, 0), (0, -1, 0), (0, 0, -1)
    assert rank([top, p, q]) == 3
    assert 3-rank([top, q]) == 1
    # The local total complex at p is acyclic before passing to Q_p.
    assert rank([(1, 1), (0, -1)]) == 2


if __name__ == "__main__":
    u, v = (1, 0), (0, 1)
    witness = check_pair(u, v, u)
    assert witness == (0, 0, 1, 1, 1, 0, 1, 1)
    vectors = list(product(range(-1, 2), repeat=2))
    cases = [check_pair(a, b, f) for a, b, f in product(vectors, repeat=3)
             if a != (0, 0)]
    assert len(cases) == 648
    acyclic_example()
    print("OK:", len(cases), "local diagrams,",
          sum(t[3] for t in cases), "nonzero boundaries; witness", witness)
