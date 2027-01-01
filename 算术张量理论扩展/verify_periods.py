"""Exact tests for determinants.md, period-maps.md, spectral-periods.md,
rational-forms.md and abelian-periods.md. Python 3.11+ and SymPy.
"""
from itertools import combinations, permutations, product
from random import Random
from sympy import (Matrix, Rational as Q, diag, expand, eye, factor, I, linear_eq_to_matrix,
                   prod, simplify, sqrt, symbols, zeros)


def quaternion(a=1, b=1):
    # Squares of i and j are -a and -b. Matrices act on (1,i,j,ij).
    i = Matrix([[0, -a, 0, 0], [1, 0, 0, 0],
                [0, 0, 0, -a], [0, 0, 1, 0]])
    j = Matrix([[0, 0, -b, 0], [0, 0, 0, b],
                [1, 0, 0, 0], [0, -1, 0, 0]])
    G = diag(1, a, b, a*b)
    assert i*i == -a*eye(4) and j*j == -b*eye(4) and i*j == -j*i
    assert i.T*G == -G*i and j.T*G == -G*j
    return G, i, j, i*j


def symbolic():
    x, y, t, r, u, z = symbols("x y t r u z")
    h, D = r**2-2*u, r**2-3*u
    t, w = r*D, h*h-2*u*u
    assert expand(t*t-h**3+3*h*u*u-2*u**3) == 0
    assert expand(t**3+3*t*u*u*(h-2*u)+4*r*D*u**3-t*h**3) == 0
    # Condition (8) of determinants.md, with x=a^2, y=b.
    c = (y-x)/(1-x)
    gap = (1-2*c)*(1+c)**2 - x*(1-3*c)**2/(1-x)
    assert factor(gap*(1-x)**3 - 2*(1-y)**3+(1-3*y+2*x)**2) == 0
    assert factor(gap.subs({x: t*t/h**3, y: w/h**2})) == 0
    v = (z-1/z)/2
    delta = ((z+1/z)/2)**3-v**3
    assert factor(delta**2 - 1 - 9*v*v/4 - (1-z**-2)**2*(2+z**-2)/16) == 0
    # The coefficient of H in the five-cycle proof is nonzero.
    c = symbols("c")
    over = (1+c)*(1-2*c)/(1-3*c)
    assert factor(over-c-(1-c)**2/(1-3*c)) == 0
    print("Symbolic moment, Gram, strict-inequality and five-cycle identities: OK")


def involution(M, G):
    return G.inv()*M.T*G


def matrix4(d, y, U, h, G):
    # Ordered as center 0, then 1,2,3. The normalized star coefficients
    # in the first row are h*y, in the first column they are y.
    H = zeros(16)
    for i in range(4):
        H[4*i:4*i+4, 4*i:4*i+4] = d[i]*eye(4)
    for i in range(1, 4):
        H[4*i:4*i+4, :4] = y[0, i]*eye(4)
        H[:4, 4*i:4*i+4] = h*y[0, i]*eye(4)
    for (i, j), M in zip(((1, 2), (2, 3), (3, 1)), U):
        a = y[min(i, j), max(i, j)]
        H[4*j:4*j+4, 4*i:4*i+4] = a*M
        H[4*i:4*i+4, 4*j:4*j+4] = a*involution(M, G)
    metric = diag(G/h, G, G, G)
    assert H.T*metric == metric*H
    return H


def graph4(d, y, h, t, w):
    # Direct enumeration of all covers by disjoint undirected cycles.
    inds = range(4)
    f = prod(d)
    for i, j in combinations(inds, 2):
        f -= h*y[i, j]**2*prod(d[k] for k in inds if k not in (i, j))
    for i in range(1, 4):
        j, k = [l for l in range(1, 4) if l != i]
        f += h**2*y[0, i]**2*y[j, k]**2
    for i, j, k in combinations(inds, 3):
        f += 2*t*y[i, j]*y[j, k]*y[i, k]*d[6-i-j-k]
    for i, j, k in permutations((1, 2, 3)):
        if i < k:
            f -= 2*w*y[0, i]*y[0, k]*y[min(i, j), max(i, j)]*y[min(j, k), max(j, k)]
    return f


def rational_examples():
    rng = Random(37)
    params = [(2, 1), (3, 2), (3, 1), (5, 6), (7, 12), (Q(7, 5), Q(12, 25))]
    for r, u in params:
        r, u = Q(r), Q(u)
        h, D = r*r-2*u, r*r-3*u
        t, w = r*D, h*h-2*u*u
        G, i, j, k = quaternion(3, 2*D)
        V = (r*i/3+j+k/3, r*i/3-j+k/3, r*i/3-2*k/3)
        U = [(t*eye(4)+u*v)/h for v in V]
        assert all(involution(L, G)*L == h*eye(4) for L in U)
        for a, b in product(range(3), repeat=2):
            g = 4*D*int(a == b)-(h-2*u)
            assert V[a]*V[b]+V[b]*V[a] == -2*g*eye(4)
            if a != b:
                T = U[a]*U[b]
                assert (T+involution(T, G))*h == 2*w*eye(4)
        assert (U[2]*U[1]*U[0]).trace() == 4*t
        # Four projections and the three star edges force any commutant
        # to be the same 4x4 operator on each vertex. Compute its dimension.
        unknowns = symbols("z:16")
        Z = Matrix(4, 4, unknowns)
        A, _ = linear_eq_to_matrix([v for L in U for v in Z*L-L*Z], unknowns)
        assert 16-A.rank() == 4
        for _ in range(12):
            d = tuple(rng.randint(-4, 8) for j in range(4))
            y = {e: rng.randint(-3, 3) for e in combinations(range(4), 2)}
            M = matrix4(d, y, U, h, G)
            assert M.det() == graph4(d, y, h, t, w)**4
        print(f"r={r}, u={u}, h={h}, t={t}, w={w}, B=(-3,{-2*D}), "
              "commutant dimension 4, 12 exact determinants")


def other_frames():
    G, i, j, k = quaternion()
    unit = eye(4)
    rng = Random(127)
    # The rational Hamilton pencil in period-maps.md has h=2 and
    # nonstar blocks 1+i,1+j,1+k. An unequal rational pair is tested too.
    vectors = ((-7, -1, -1), (-1, 7, 1), (1, 1, -7))
    U2 = [Q(1, 125)*(91*unit+12*(a*i+b*j+c*k)) for a, b, c in vectors]
    for h, t, w, U in [(2, 2, 2, [unit+i, unit+j, unit+k]),
                       (1, Q(91, 125), Q(337, 625), U2)]:
        for _ in range(10):
            d = tuple(rng.randint(-4, 5) for j0 in range(4))
            y = {e: rng.randint(-3, 3) for e in combinations(range(4), 2)}
            assert matrix4(d, y, U, h, G).det() == graph4(d, y, h, t, w)**4
    print("Hamilton pencils for equal and unequal eigenvalues: 20 exact determinants")

    # Cubic realizations: it suffices to test their trilinear parts on a basis.
    for q in (2, 3, 4, 5, 9):
        a, s = 1/sqrt(q), sqrt(1-Q(1, q))
        linear = ((unit, j), (unit, j), (a*unit+s*i, a*j+s*k))
        for X, Y in linear:
            assert X.T*X == Y.T*Y == unit
            assert X.T*Y+Y.T*X == zeros(4)
        for x, y, z in product(range(2), repeat=3):
            W = linear[2][z]*linear[1][y]*linear[0][x]
            assert simplify(W.trace()/4 - a*(I**(x+y+z)).as_real_imag()[0]) == 0
    for x, y, z in product(range(2), repeat=3):
        W = (unit, k)[z]*(unit, j)[y]*(unit, i)[x]
        assert W.trace() == 4*int(x == y == z)
    print("Three-vertex real direct sum and complex spectral corners: 48 basis traces")

    # In rank two, first satisfy all triangular and star-four-cycle relations
    # on K5. The five-cycle products then contradict a common real part.
    axes = [unit, i, j, k]
    def edge(a, b):
        return unit + axes[b]*axes[a].T
    for a, b, c in permutations(range(4), 3):
        assert (edge(b, c)*edge(a, b)).trace() == 4
        assert (edge(c, a)*edge(b, c)*edge(a, b)).trace() == 8
    traces = [(edge(c, d)*edge(b, c)*edge(a, b)).trace()/4
              for a, b, c, d in permutations(range(4), 4)]
    assert traces.count(0) == traces.count(2) == 12
    print("K5 rank two: scaled five-cycle real parts {0:12, 2:12}, required 1")


def standard_abelian():
    # Complex representation of H. The opposite eigenspace of a right
    # quadratic action has the transposed graph variable in dual bases.
    i, j = diag(I, -I), Matrix([[0, 1], [-1, 0]])
    k = i*j
    rng = Random(37)

    def random_block():
        return sum((rng.randint(-2, 2)*v for v in (eye(2), i, j, k)), zeros(2))

    for _ in range(12):
        blocks = [random_block() for _ in range(3)]
        A, B, C = blocks
        x, y, z = [rng.randint(1, 6) for _ in range(3)]
        # Edges oriented as 1->2, 2->3, 3->1.
        X = Matrix.vstack(Matrix.hstack(x*eye(2), A.H, C),
                          Matrix.hstack(A, y*eye(2), B.H),
                          Matrix.hstack(C.H, B, z*eye(2)))
        moore = x*y*z - x*B.det() - y*C.det() - z*A.det() + (C*B*A).trace()
        assert expand(X.det()-moore**2) == 0
        S = diag(i, i, i) + 2*eye(6)
        Z, T = S, S + X
        # -psi pairs two opposite graph frames.
        psi = zeros(12)
        psi[:6, 6:], psi[6:, :6] = -eye(6), eye(6)
        frame = lambda M: Matrix.vstack(M, eye(6))
        plus = (frame(Z).T*psi*frame(T.T)).det()
        minus = (frame(Z.T).T*psi*frame(T)).det()
        assert expand(plus+minus - 2*moore**2) == 0

    # Over the first quaternionic coordinate the outer conjugation
    # exchanges the two idempotents and inverts the circle parameter.
    u = symbols("u", nonzero=True)
    E = (eye(2)+I*i)/2
    assert E*E == E and j*E.T*j.inv() == eye(2)-E
    singular = eye(2)+(u-1)*E
    opposite = eye(2)+(1/u-1)*(eye(2)-E)
    assert (opposite*singular.inv()-eye(2)/u).applyfunc(simplify) == zeros(2)
    # Commutators of upper and lower Hermitian translations give all
    # 36 real quaternion-matrix coordinates, already after complexification.
    hs = []
    for a in range(3):
        H = zeros(6)
        H[2*a:2*a+2, 2*a:2*a+2] = eye(2)
        hs.append(H)
    for a, b in combinations(range(3), 2):
        for v in (eye(2), i, j, k):
            H = zeros(6)
            H[2*a:2*a+2, 2*b:2*b+2] = v
            H[2*b:2*b+2, 2*a:2*a+2] = v.H
            hs.append(H)
    assert Matrix([list(A*B) for A, B in product(hs, repeat=2)]).to_DM().rank() == 36
    print("Abelian exterior powers: 12 pairings, circle weight -1, Lie bracket span 36")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    symbolic()
    rational_examples()
    other_frames()
    standard_abelian()
