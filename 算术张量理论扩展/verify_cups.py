"""Exact finite tests for the mixed Lefschetz theorem, cycle weights and pencils.

Python 3.11+ and SymPy. All coefficients are integers or rationals.
No local data, network or upstream code is required.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, prod
from random import Random
from sympy import Matrix, eye, diag, zeros, symbols, Poly


# Letter 0 is the unit, 1 is top, 2+2p and 3+2p form a symplectic pair.
def degree(t):
    return sum(2 if a == 1 else int(a > 1) for a in t)


@lru_cache(None)
def basis(g, k):
    return tuple(w for w in product(*(range(2+2*x) for x in g)) if degree(w) == k)


def monomial(n, *items):
    t = [0]*n
    for i, a in items:
        t[i] = a
    return {tuple(t): 1}


def linear(*terms):
    ans = {}
    for c, v in terms:
        for t, x in v.items():
            ans[t] = ans.get(t, 0) + c*x
    return {t: x for t, x in ans.items() if x}


def plus(*vectors):
    return linear(*((1, v) for v in vectors))


def cupword(x, y):
    sign, lag, z = 1, 1, []
    for a, b in zip(x, y):
        if a >= 2:
            sign *= lag
        if b >= 2:
            lag *= -1
        if not a or not b:
            z.append(a+b)
        elif a == 1 or b == 1 or a ^ b != 1:
            return None, 0
        else:
            sign *= (-1)**a
            z.append(1)
    return tuple(z), sign


def cup(x, y):
    out = {}
    for a, c in x.items():
        for b, d in y.items():
            t, s = cupword(a, b)
            if s:
                out[t] = out.get(t, 0) + c*d*s
    return {t: v for t, v in out.items() if v}


def times(n, factors):
    z = monomial(n)
    for f in factors:
        z = cup(z, f)
    return z


def top(n, D):
    return times(n, [D]*n).get((1,)*n, 0)/F(factorial(n))


def point(n, i):
    return monomial(n, (i, 1))


def edge(n, i, j, A):
    # B_ij(A) = sum J u_i (Au)_j. A acts on the full complex basis.
    assert i < j
    d = {}
    for a in range(A.cols):
        for b in range(A.rows):
            if A[b, a]:
                w = [0]*n
                w[i], w[j] = 2+(a ^ 1), 2+b
                d[tuple(w)] = (-1)**a * int(A[b, a])
    return d


def element(g, d, blocks):
    n = len(g)
    ans = linear(*((d[i], point(n, i)) for i in range(n)))
    for (i, j), A in blocks.items():
        assert A.shape == (2*g[j], 2*g[i])
        ans = plus(ans, edge(n, i, j, A))
    return ans


def amp(A):
    return Matrix(2*A.rows, 2*A.cols, lambda i, j:
                  A[i//2, j//2] if i % 2 == j % 2 else 0)


def axes(g):
    return tuple(combinations(range(len(g)), 2))


def orient(A, i, j):
    return A[i, j] if i < j else A[j, i].T


def cycles(n):
    # Split a vertex set by the component containing its smallest vertex.
    def generate(S):
        if not S:
            yield ()
            return
        v, *R = S
        for l in range(len(R)+1):
            for tail in permutations(R, l):
                if l >= 2 and tail[0] > tail[-1]:
                    continue
                for rest in generate([i for i in R if i not in tail]):
                    yield ((v,)+tail,)+rest
    yield from generate(list(range(n)))


def cycle_value(d, A):
    def weight(C):
        if len(C) == 1:
            return d[C[0]]
        p = eye(orient(A, *C[:2]).cols)
        for i, j in zip(C, C[1:]+C[:1]):
            p = orient(A, i, j)*p
        return -p.trace() / (2 if len(C) == 2 else 1)
    return sum(prod(map(weight, group)) for group in cycles(len(d)))


def minor_average(g, d, R):
    """Independent coefficient extraction from the block determinant.

    For A_ij = R_ij tensor I_2, choose one coordinate per vertex uniformly.
    Multiplication by g_i on row i avoids irrational square roots.
    """
    n = len(g)
    value = 0
    for a in product(*(range(i) for i in g)):
        M = Matrix(n, n, lambda i, j: d[i] if i == j else
                   -g[i]*orient(R, j, i)[a[i], a[j]])
        value += M.det()
    return value/F(prod(g))


def check_volumes():
    rng = Random(3701)
    count = 0
    for g in ((1, 2), (2, 2, 2), (1, 2, 3, 2), (1, 2, 1, 2, 1)):
        n = len(g)
        for _ in range(5):
            d = tuple(rng.randint(-4, 4) for i in g)
            R = {(i, j): Matrix(g[j], g[i], lambda a, b: rng.randint(-2, 2))
                 for i, j in axes(g)}
            A = {ij: amp(m) for ij, m in R.items()}
            v = top(n, element(g, d, A))
            assert v == cycle_value(d, A) == minor_average(g, d, R)
            count += 1
    # Left multiplication by i and j on H in a real basis. Right i is J.
    I = Matrix([[0, -1, 0, 0], [1, 0, 0, 0],
                [0, 0, 0, 1], [0, 0, -1, 0]])
    K = Matrix([[0, 0, -1, 0], [0, 0, 0, -1],
                [1, 0, 0, 0], [0, 1, 0, 0]])
    assert I*K == -K*I and I**2 == K**2 == -eye(4)
    g = (2, 2, 2)
    for X, Y, sign in [(I, K, 1), (K, I, -1)]:
        d = (3, 3, 3)
        A = {(0, 1): X, (1, 2): Y, (0, 2): K*I}
        assert top(3, element(g, d, A)) == cycle_value(d, A) == 9-4*sign
        count += 1
    print("Volume and cycle checks:", count, "including two quaternion products")


def colored_bound():
    # Work with |A|=sqrt(q) * w, so every formula remains integral.
    W = Matrix([[0, 1, 2, 0, 1], [1, 0, 1, 2, 0], [2, 1, 0, 1, 2],
                [0, 2, 1, 0, 1], [1, 0, 2, 1, 0]])
    n = W.rows
    for q in (1, 2, 3, 4):
        g = (q,)*n
        A = {(i, j): W[i, j]*eye(2*q) for i, j in axes(g)}
        x = symbols("x")
        polynomial = Poly(cycle_value((x,)*n, A), x)
        assert polynomial.count_roots() == n  # distinct for this test graph
        cache = {}
        for h in range(1 << n):
            S = [i for i in range(n) if h >> i & 1]
            cache[h] = (x*eye(len(S))-q*W.extract(S, S)).det()
        expected = 0
        for colors in product(range(q), repeat=n):
            masks = [0]*q
            for i, a in enumerate(colors):
                masks[a] |= 1 << i
            expected += prod(cache[h] for h in masks)
        assert Poly(expected, x) == q**n*polynomial
    print("Coloring identity: q = 1,2,3,4, total", sum(i**n for i in range(1, 5)))


def check_pencil(n):
    # n=4 uses a vector, n=5 pairs that vector with the extra leg.
    E = [point(n, i) for i in range(n)]
    o = plus(*E)
    b = {(i, j): edge(n, i, j, eye(4)) for i in range(n) for j in range(i+1, n)}
    B = plus(*(v for (i, j), v in b.items() if j < 4))
    for x in range(n+1):
        assert top(n, linear((x, o), (-1, B))) == x**(n-3)*(x-2)**2*(x+4)
    u = [monomial(n, (i, 2)) if n == 4 else b[i, 4] for i in range(4)]
    R = (1, 2, 3)
    P1 = cup(u[0], plus(*E[1:4]))
    P2 = cup(E[0], plus(*u[1:4]))
    P3 = plus(*(cup(u[i], E[j]) for i, j in permutations(R, 2)))
    Q1 = cup(u[0], plus(*(b[ij] for ij in combinations(R, 2))))
    Q2 = plus(*(cup(u[i], b[0, j]) for i, j in permutations(R, 2)))
    Q3 = plus(*(cup(u[i], b[tuple(j for j in R if j != i)]) for i in R))
    p = linear((1, P2), (-1, P1))
    q = linear((1, Q3), (-1, Q1))
    s = linear((2, P1), (-1, P3), (-2, Q1), (1, Q2))
    assert Matrix([[v.get(t, 0) for v in (p, q, s)] for t in
                   set(p) | set(q) | set(s)]).rank() == 3
    assert cup(B, p) == cup(o, q)
    assert cup(B, q) == cup(o, linear((1, s), (-1, q)))
    assert cup(B, s) == cup(o, linear((1, s), (-2, p)))
    x = symbols("x")
    f = Matrix([[0, 0, -2], [1, -1, 0], [0, 1, 1]]).charpoly(x).as_poly()
    assert f.as_expr() == x**3-x+2 and f.discriminant() == -104
    print(f"Pencil {n-1} -> {n+1}: independent block, x^3 - x + 2, disc = -104")


def qmatrix(g, k, ds):
    # Top pairing with J of the complementary basis. No eigenvalue rounding.
    n = len(g)
    V = basis(g, k)
    idx = {t: j for j, t in enumerate(V)}
    T = times(n, ds)
    ans = [[0]*len(V) for _ in V]
    for i, t in enumerate(V):
        for h, a in cup({t: 1}, T).items():
            j = idx[tuple(1-z if z < 2 else z for z in h)]
            m = sum(z >= 2 for z in h)
            ans[i][j] = a * (-1)**((m*(m-1)+k*(k-1))//2)
    assert all(ans[i][j] == ans[j][i] for i, j in combinations(range(len(V)), 2))
    return ans


def inertia(A):
    """Exact symmetric fraction-free elimination, including 2D pivot cases."""
    M = [[int(t) for t in row] for row in A]
    assert M == A
    n = len(M)
    prev, pos, neg = 1, 0, 0
    for i in range(n):
        if not M[i][i]:
            v = next(((j, k) for j in range(i, n) for k in range(j, n)
                      if M[j][k]), None)
            if v is None:
                break
            j, k = v
            M[i], M[j] = M[j], M[i]
            for row in M:
                row[i], row[j] = row[j], row[i]
            if not M[i][i]:
                # Replace basis vector i by i+t*k with nonzero quadratic value.
                t = 1 if 2*M[i][k]+M[k][k] else -1
                for j in range(i, n):
                    M[i][j] += t*M[k][j]
                for j in range(i, n):
                    M[j][i] += t*M[j][k]
        pivot = M[i][i]
        assert pivot
        pos += pivot*prev > 0
        neg += pivot*prev < 0
        for j in range(i+1, n):
            v = M[j][i]
            for k in range(j, n):
                a, rem = divmod(pivot*M[j][k]-v*M[i][k], prev)
                assert rem == 0
                M[j][k] = M[k][j] = a
        prev = pivot
    return pos, neg, n-pos-neg


def signature(g, k):
    # Primitive positive, sign reverses on D_0 times degree k-2.
    if k < 0:
        return 0, 0, 0
    p = signature(g, k-2)[0]
    return len(basis(g, k))-p, p, 0


def instance(g, s):
    # A rank-two complete graph or a rank-one subgraph in higher-dimensional H.
    n = len(g)
    if g == (2,)*4:
        def frame(i):
            R = Matrix([[0, 1], [-1, 0]])
            T = diag(1, -1)
            return R**(s*i)*T**(s+i*s)
        A = {(i, j): amp(-2*frame(j)*frame(i).T) for i, j in axes(g)}
        d = 5
    else:
        def frame(i):
            return (-1)**(s*i)*eye(g[i])[:, (s+i) % g[i]]
        A = {(i, j): amp(-2*frame(j)*frame(i).T) for i, j in axes(g)}
        d = 3
    # The comparison form is negative on the all-ones vector.
    q = 2 if d == 5 else 1
    assert d*d < 4*q*(n-1)**2
    for size in range(1, n+1):
        for S in combinations(range(n), size):
            GS = tuple(g[i] for i in S)
            AS = {(i, j): A[S[i], S[j]] for i, j in axes(GS)}
            assert cycle_value([d]*size, AS) > 0
    return d, A


def check_signature(g):
    n = len(g)
    data = [instance(g, s) for s in range(n)]
    ds = [element(g, (d,)*n, A) for d, A in data]
    out = []
    for k in range(n):
        sig = inertia(qmatrix(g, k, ds[:n-k]))
        assert sig == signature(g, k)
        out.append(sig)
    print(f"Exact inertia for g={g}, degrees 0 to {n-1}:", out)


def reduce_form(g, k, ds):
    # Compute Schur complement directly from Q, retaining the X,Y pairing.
    V = basis(g, k)
    X = [i for i, v in enumerate(V) if v[0] == 0]
    W = [i for i, v in enumerate(V) if v[0] >= 2]
    Y = [i for i, v in enumerate(V) if v[0] == 1]
    M = Matrix(qmatrix(g, k, ds))
    assert M.extract(Y, W+Y).is_zero_matrix
    B = M.extract(X, W)
    return M.extract(X, X)-B*M.extract(W, W).inv()*B.T, M.extract(Y, X)


def check_schur(g, k):
    n = len(g)
    data = [instance(g, s) for s in range(n-k)]
    ds = [element(g, (d,)*n, A) for d, A in data]
    M, Y = reduce_form(g, k, ds)
    total = zeros(M.rows, M.cols)
    H = (1,)+g[1:]
    for a in range(g[0]):
        split = []
        for d, A in data:
            B = {(i, j): (m[:, 2*a:2*a+2] if not i else m)
                 for (i, j), m in A.items()}
            # In the rank-one case 5/2 goes to the active line and 1/2 to the other.
            assert g[0] == 2
            active = not B[0, 1].is_zero_matrix
            e = F(5, 2) if d == 5 or active else F(1, 2)
            v = element(H, (e,)+(d,)*(n-1), B)
            assert top(n, v) > 0
            split.append(v)
        S, pair = reduce_form(H, k, split)
        assert pair == Y
        total += S
    assert M == total
    P = Matrix.hstack(*Y.nullspace())
    Z = P.T*M*P
    den, N = Z.to_DM().clear_denoms(convert=True)
    assert den.to_sympy() > 0
    assert inertia(N.to_Matrix().tolist()) == (P.cols, 0, 0)
    print(f"Schur additivity for g={g}, k={k} on {M.rows} coordinates, "
          f"positive definite on {P.cols} primitive coordinates")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    check_volumes()
    colored_bound()
    check_pencil(4)
    check_pencil(5)
    for dims in [(2, 2, 2, 2), (2, 1, 1, 1, 1)]:
        check_signature(dims)
        check_schur(dims, len(dims)-2)
