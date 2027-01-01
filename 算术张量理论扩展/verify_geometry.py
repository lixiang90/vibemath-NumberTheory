"""Coordinate curvature, finite compact groups and invariant-tensor ranks.

Python 3.11+ and SymPy. The curvature calculation uses the metric and
Christoffel symbols, not the projected multiplication table in the proof.
"""
from itertools import combinations, permutations, product
from math import factorial
from sympy import Matrix, Rational as Q, I, eye, zeros, sqrt, simplify, diag


def multiply(d, e, limit=4):
    result = {}
    for a, x in d.items():
        for b, y in e.items():
            if len(a)+len(b) <= limit:
                key = tuple(sorted(a+b))
                result[key] = result.get(key, 0)+x*y
    return result


def curvature(a, b, c, t):
    # For X_12=xA, X_23=yB, X_13=zC, the numbers are |A|^2,|B|^2,
    # |C|^2 and (BA,C). c=0 means the third parameter is absent.
    # Shift all diagonal variables to 1. Variable numbers 0,1,2 are diagonal.
    n, x, y, z = (6 if c else 5), 3, 4, 5
    polynomial = {s: 1 for h in (1, 2, 3) for s in combinations(range(3), h)}
    for i, edge, weight in [(2, x, a), (0, y, b), (1, z, c)]:
        if weight:
            polynomial[edge, edge] = polynomial[i, edge, edge] = -weight
    if t:
        assert c
        polynomial[x, y, z] = 2*t
    # Build order-four Taylor coefficients of -log V.
    f, power = {}, {(): 1}
    for k in range(1, 5):
        power = multiply(power, polynomial)
        for key, v in power.items():
            f[key] = f.get(key, 0) + Q((-1)**k, k)*v

    def tensor(*idx):
        key = tuple(sorted(idx))
        m = f.get(key, 0)
        for i in set(key):
            m *= factorial(key.count(i))
        return m

    def g(*indices):
        return Matrix(n, n, lambda i, j: tensor(i, j, *indices))

    G, G1 = g(), g(x)
    inv = G.inv()
    inv1 = -inv*G1*inv
    # Levi-Civita matrices and their x derivatives in constant coordinates.
    conn = [inv*g(i)/2 for i in range(n)]
    deriv = [(inv1*g(i)+inv*g(i, x))/2 for i in range(n)]
    # R_ij = d_i Gamma_j - d_j Gamma_i + Gamma_i Gamma_j - Gamma_j Gamma_i.
    # The fourth-order terms cancel by symmetry, leaving the negative commutator.
    def R(i, j):
        return conn[j]*conn[i]-conn[i]*conn[j]
    Rxy = R(x, y)
    dR = (deriv[y]*conn[x]+conn[y]*deriv[x]
          - deriv[x]*conn[y]-conn[x]*deriv[y])
    # Covariant derivative of the (1,3) tensor. Account for all four slots.
    nabla = dR+conn[x]*Rxy-Rxy*conn[x]
    for i in range(n):
        nabla -= conn[x][i, x]*R(i, y)+conn[x][i, y]*R(x, i)
    got = 2*(G*nabla)[:3, y]
    gap = a*b-(Q(t*t, c) if c else 0)
    assert got == Matrix([gap, 0, -gap])
    return gap


def geometry():
    examples = [(1, 1, 0, 0), (1, 1, 1, 0), (1, 1, 2, 1),
                (1, 2, 2, 1), (2, 3, 1, 1), (2, 3, 3, -2)]
    gaps = [curvature(*case) for case in examples]
    for q in range(1, 13):
        assert curvature(q, q, q, q) == q*q-q
    print("Twice the curvature derivative:", gaps, "and q^2-q for q=1..12")


def compact():
    # One nontrivial Fourier orbit at a time; the trivial coefficient is 1.
    R = Matrix([[-Q(1, 2), -sqrt(3)/2], [sqrt(3)/2, -Q(1, 2)]])
    S = diag(1, -1)
    s3 = [R**k*S**j for k in range(3) for j in range(2)]
    z = (-1+I*sqrt(3))/2
    c3 = [Matrix([[z**k]]) for k in range(3)]
    u = diag(I, -I)
    v = Matrix([[0, 1], [-1, 0]])
    q8 = [a*M for a in (1, -1) for M in (eye(2), u, v, u*v)]
    for group, matrices in [
        (s3, [diag(Q(1, 32), Q(1, 64)), Matrix.ones(2, 2)/32]),
        (c3, [Matrix([[I/32]]), Matrix([[Q(1, 32)]])]),
        (q8, [diag(1+I, 1-I)/32, Matrix([[1, 1], [-1, 1]])/32])
    ]:
        d = group[0].rows
        assert matrices[0].is_diagonal() and len(set(matrices[0].diagonal())) == d
        assert all(t != 0 for t in matrices[1])
        for M in matrices:
            total, coeff = 0, zeros(d)
            for U in group:
                z = d*(M*U).trace()
                f = simplify(1+z+(z.conjugate() if d == 1 else 0))
                assert Q(3, 4) <= f <= Q(5, 4)
                total += f
                coeff += f*U.H
            assert simplify(total) == len(group)
            assert (coeff/len(group)-M).applyfunc(simplify) == zeros(d)
    a, b, c, d = 2+I, 1-I, 3+2*I, -I
    M = Matrix([[a, b], [c, d]])
    assert (v*M.T*v.inv() - M.trace()*eye(2)+M).applyfunc(simplify) == zeros(2)
    print("Finite Fourier inversion and positivity: S3, C3, Q8, two profiles each")


def pairings(S):
    if not S:
        yield ()
        return
    for j in S[1:]:
        for tail in pairings([v for v in S[1:] if v != j]):
            yield ((S[0], j),)+tail


def tensor(pairing, kind, m):
    p = len(pairing)
    terms = {}
    for labels in product(range(m), repeat=p):
        word = [0]*(2*p)
        s = 1
        for (i, j), a in zip(pairing, labels):
            word[i] = a
            if kind == "Sp":
                s *= (-1)**a
                word[j] = a ^ 1
            else:
                word[j] = a
        terms[tuple(word)] = s
    return terms


def rank(kind, m, p):
    if kind == "U":
        pp = (list(zip(range(p), a)) for a in permutations(range(p, 2*p)))
    else:
        pp = pairings(list(range(2*p)))
    # Expand directly in tensor coordinates before forming the Gram matrix.
    cols = [tensor(pairing, kind, m) for pairing in pp]
    count = len(cols)
    A = [[0]*count for _ in cols]
    for i, x in enumerate(cols):
        for j in range(i+1):
            y = cols[j]
            A[i][j] = A[j][i] = sum(x[k]*y[k] for k in x.keys() & y.keys())
    return Matrix(A).to_DM().rank(), count


def invariants():
    for kind in ("U", "O", "Sp"):
        for k in range(1, 4):
            m = k*(2 if kind == "Sp" else 1)
            a, b = rank(kind, m, k)
            r, s = rank(kind, m, k+1)
            assert a == b and r < s
            if kind in ("U", "Sp"):
                assert r == s-1
            print(f"{kind}({m}) at {2*k} and {2*k+2} slots: {a}/{b}, {r}/{s}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    geometry()
    compact()
    invariants()
