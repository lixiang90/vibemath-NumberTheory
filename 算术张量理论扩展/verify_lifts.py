"""Independent finite checks of the last ambiguous level and joint frames.

Python 3.11+ and SymPy. Does not use the factorization of the discriminant
or the norm test while enumerating the level collisions.
"""
from collections import Counter, defaultdict
from itertools import product
from math import isqrt
from sympy import I, Matrix, Rational as Q, conjugate, eye, simplify, sqrt, zeros


def hurwitz(p):
    """Norm p elements, using doubled coordinates in the Hurwitz order."""
    bound = isqrt(4*p)
    for parity in (0, 1):
        first = -bound + (bound+parity) % 2
        vals = range(first, bound+1, 2)
        pairs = defaultdict(list)
        for x, y in product(vals, repeat=2):
            pairs[x*x+y*y].append((x, y))
        for a, v in pairs.items():
            for z, w in pairs.get(4*p-a, ()):
                for x, y in v:
                    yield (x, y, z, w)


def residue(v, L):
    # Add L to *all* four residues modulo 2L if the first lies in [L,2L).
    a, b, c, d = v
    N = 2*L
    u = L if a % N >= L else 0
    return a % L, (b+u) % N, (c+u) % N, (d+u) % N


def collision(E, L):
    first = {}
    for v in E:
        u = first.setdefault(residue(v, L), v)
        if abs(u[0]) != abs(v[0]):
            assert all((i-j) % L == 0 for i, j in zip(u, v))
            assert len({((i-j)//L) % 2 for i, j in zip(u, v)}) == 1
            return u, v
    return None


def test_levels(lim=1000):
    counts = Counter()
    for p in range(13, lim+1):
        if any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        E = list(hurwitz(p))
        assert len(E) == len(set(E)) == 24*(p+1)
        counts["candidates"] += len(E)
        M = isqrt(4*p)
        assert len({residue(v, M+1) for v in E}) == len(E)
        a = 4*p-M*M
        while not a % 4:
            a //= 4
        predicted = M-int(a % 8 == 7)
        actual = next(L for L in range(M, 0, -1) if collision(E, L))
        assert actual == predicted
        counts["M" if actual == M else "M-1"] += 1
        if p == 107:
            assert actual == 19
            print("p=107, L=19, doubled coordinates:", collision(E, actual))
    print("Hurwitz test for primes in [13,", lim, "]:", dict(counts))


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g, a*g+c*e+d*f-b*h, a*h+d*e+b*g-c*f)


def frames():
    u = (-1, 1, 0, 0)
    v = (-Q(3, 2), 0, sqrt(3)/2, 0)
    w = (-1, 0, 0, 2)
    v2 = (-Q(3, 2), Q(1, 2), Q(1, 2), Q(1, 2))
    assert [sum(t*t for t in q) for q in (u, v, w, v2)] == [2, 3, 5, 3]
    assert [2*mul(x, y)[0] for x, y in [(u, v), (v, w), (u, w)]] == [3, 3, 2]
    T = 2*mul(mul(u, v), w)[0]
    S = 2*mul(mul(u, w), v)[0]
    gram = Matrix([q[1:] for q in (u, v, w)])
    assert T == -3-2*sqrt(3) and (T-S)**2 == 16*(gram*gram.T).det()
    assert 2*mul(mul(u, v2), w)[0] == int(2*mul(mul(u, v2), w)[0])
    print("Triple trace:", T, "with the Hurwitz choice:", 2*mul(mul(u, v2), w)[0])


def two_copies():
    # K=Q(i), B=K+Kj with j^2=-1. Work in its 2x2 complex representation.
    j = Matrix([[0, 1], [-1, 0]])
    i = Matrix.diag(I, -I)
    def cmplx(z):
        return Matrix.diag(z, conjugate(z))
    n = 0
    for x, y in product((0, 1, 1+I, 2-I, 3+4*I, -2*I), repeat=2):
        if not (x or y):
            continue
        C = Matrix([[x, y], [y, -conjugate(x)*y/conjugate(y)]]) if y else x*eye(2)
        a = simplify(x*conjugate(x)+y*conjugate(y))
        U = Matrix.diag(i, i)
        V = zeros(4)
        for r, s in product(range(2), repeat=2):
            V[2*r:2*r+2, 2*s:2*s+2] = cmplx(C[r, s])*j
        assert (V*V).applyfunc(simplify) == -a*eye(4)
        assert (V+V.H).applyfunc(simplify) == zeros(4)
        assert (U*V+V*U).applyfunc(simplify) == zeros(4)
        n += 1
    print("Two-copy embeddings respecting involution:", n)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    frames()
    two_copies()
    test_levels()
