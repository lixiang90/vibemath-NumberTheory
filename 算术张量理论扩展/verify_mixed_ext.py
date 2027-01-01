"""Independent small integral tests for the mixed extension complex.

Matrix entries are Python integers carried by NumPy object arrays.
The commuting operators here are finite test actions. They do not model
the full category of arithmetic correspondences.
"""
from itertools import combinations
from random import Random
import numpy as np

rng = Random(902107)


def rand(m, n):
    return np.array([[rng.randrange(-3, 4) for _ in range(n)] for _ in range(m)],
                    dtype=object)


def zero(m, n):
    return np.zeros((m, n), dtype=object)


def actions(n, r):
    N = np.triu(rand(n, n), 1)
    if n > 1:
        N[0, 1] = 1
    return [rng.randrange(1, 5)*N + rng.randrange(-2, 3)*(N@N) for _ in range(r)]


def equal(a, b):
    assert a.keys() == b.keys()
    for key in a:
        assert np.array_equal(a[key], b[key]), key


def form(r, degree, m, n):
    return {I: rand(m, n) for I in combinations(range(r), degree)}


def differential(B, A, f, degree):
    """Delete one index at a time; do not call cup()."""
    d = {}
    for I in combinations(range(len(A)), degree+1):
        value = zero(len(B[0]), len(A[0]))
        for j, i in enumerate(I):
            rest = I[:j] + I[j+1:]
            value += (-1)**j * (B[i]@f[rest] - f[rest]@A[i])
        d[I] = value
    return d


def cup(b, a):
    out = {}
    for I, u in b.items():
        for J, v in a.items():
            if set(I).intersection(J):
                continue
            k = tuple(sorted(I+J))
            sign = (-1)**sum(i > j for i in I for j in J)
            out[k] = out.get(k, 0) + sign*(u@v)
    return out


def add(x, y, sign=1):
    assert x.keys() == y.keys()
    return {i: x[i]+sign*y[i] for i in x}


def assert_vanishes(d):
    assert all(not a.any() for a in d.values())


def shuffle_checks():
    count = 0
    for r in range(1, 7):
        A, B, C, D = (actions(n, r) for n in (4, 3, 2, 3))
        for p in range(r+1):
            a = form(r, p, 3, 4)
            da = differential(B, A, a, p)
            assert_vanishes(differential(B, A, da, p+1))
            for q in range(r-p+1):
                b = form(r, q, 2, 3)
                db = differential(C, B, b, q)
                ba = cup(b, a)
                lhs = differential(C, A, ba, p+q)
                rhs = add(cup(db, a), cup(b, da), (-1)**q)
                equal(lhs, rhs)
                for t in range(r-p-q+1):
                    c = form(r, t, 3, 2)
                    equal(cup(c, ba), cup(cup(c, b), a))
                    count += 1
    return count


def block_checks():
    seen = 0
    for _ in range(60):
        m, u, n = 4, 3, 2
        S, T = actions(m, 2)
        a, b = rand(m, u), rand(u, n)
        x = zero(m, m)
        U = np.block([[S, a, T], [zero(u, m+u+m)], [zero(m, m+u+m)]])
        V = np.block([[T, zero(m, u), x], [zero(u, m+u+m)], [x, a, T]])
        assert not (U@V - V@U).any()
        assert np.array_equal(U@np.vstack((zero(m, n), b, zero(m, n))),
                              np.vstack((a@b, zero(u+m, n))))
        if (T@a).any():
            broken = V.copy()
            broken[-m:, m:m+u] = 0
            assert (U@broken - broken@U).any()
            seen += 1

        A, B, C = (actions(k, 2) for k in (4, 3, 2))
        f, g = rand(3, 4), rand(2, 3)
        da = differential(B, A, {(): f}, 0)
        db = differential(C, B, {(): g}, 0)
        # Choose a primitive of minus the Yoneda product and verify the
        # resulting 3-step object by multiplying ordinary block matrices.
        primitive = {k: -g@v for k, v in da.items()}
        assert_vanishes(add(differential(C, A, primitive, 1), cup(db, da)))
        E = [np.block([[C[i], db[i,], primitive[i,]],
                       [zero(3, 2), B[i], da[i,]],
                       [zero(4, 5), A[i]]]) for i in range(2)]
        assert not (E[0]@E[1] - E[1]@E[0]).any()
    assert seen > 50
    return seen


if __name__ == "__main__":
    print(f"OK: {shuffle_checks()} shuffle triples, 60 block tests,"
          f" {block_checks()} detected broken effacements")
