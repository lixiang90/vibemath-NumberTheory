"""Check the polynomial identities in mixed-determinant.md on local pairs.

Frobenius has eigenvalues a and 2a, a = +/-1. Monodromy goes from the
first space to the second. We substitute t=2z to stay in Z[z].
Run beside verify_mixed_local.py, which supplies rational column rank.
"""
from itertools import product
from verify_mixed_local import rank


def kernel2(C):
    """A basis of the kernel, computed from rows of a 2x2 column list."""
    if rank(C) == 2:
        return []
    rows = list(zip(*C))
    for x, y in rows:
        if x or y:
            return [(-y, x)]
    return [(1, 0), (0, 1)]


def image(B, u):
    return tuple(x*u[0]+y*u[1] for x, y in zip(*B))


def polynomial(weights):
    c = [1]
    for w in weights:
        c = [x-w*y for x, y in zip(c+[0], [0]+c)]
    return c


def check(A, C, L):
    # B=(A L; 0 C). Compute the snake image directly by lifting ker(C).
    B = [v+(0, 0) for v in A]+[x+y for x, y in zip(L, C)]
    lifts = [image(L, v) for v in kernel2(C)]
    z = rank(A+lifts)-rank(A)
    assert all(image(C, v) == (0, 0) for v in kernel2(C))
    assert 0 <= z <= 2
    # P = ker N at Phi; Q = coker N at Phi/2.
    for a in (1, -1):
        def spectra(X):
            n = len(X)
            h = n-rank(X)
            return [2*a]*h+[4*a]*n, [a]*n+[2*a]*h

        PA, QA = spectra(A)
        PB, QB = spectra(B)
        PC, QC = spectra(C)
        R = [2*a]*z
        assert polynomial(QB+R) == polynomial(QA+QC)
        assert polynomial(PB+R) == polynomial(PA+PC)
        assert polynomial(PB+[a]*4) == polynomial(QB+[4*a]*4)
        # At t=1 the defect sees the a=1 part only.
        values = polynomial(R)
        value_at_one = sum(c*2**(z-i) for i, c in enumerate(values))
        assert (value_at_one == 0) == (z > 0 and a == 1)
    return z


if __name__ == "__main__":
    blocks = [list(cols) for cols in product(list(product((0, 1), repeat=2)), repeat=2)]
    hist = [0, 0, 0]
    for triple in product(blocks, repeat=3):
        hist[check(*triple)] += 1
    assert sum(hist) == 4096 and hist[2] > 0
    print("OK: 8192 signed local diagrams, unsigned defect ranks 0,1,2:", hist)
