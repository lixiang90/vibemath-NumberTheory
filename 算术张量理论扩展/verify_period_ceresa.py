"""Exact exterior algebra and finite symplectic cocycle checks, Python >=3.10.

The genus-three upper bound uses only necessary relations among transvections.
The lower bound uses Proposition 2 of period-modtwo.md, not a presentation.
No external dependencies.
"""
from collections import Counter
from itertools import combinations, permutations
from math import comb


def sign(t):
    return (-1) ** sum(a > b for a, b in combinations(t, 2))


def test_left_inverse(g):
    # Compute 6g w s rho iota on every basis vector of exterior degree 3.
    # In parallel compute 6g - 2 Q wedge c, then check the eigenvalue on QH.
    n = 2 * g
    triples = list(combinations(range(n), 3))

    def pair(a, b):
        return (-1)**a if (a ^ 1) == b else 0

    def add(d, t, r):
        if len(set(t)) == 3:
            d[tuple(sorted(t))] += r * sign(t)

    def q_wedge(c):
        d = Counter()
        for i in range(0, n, 2):
            add(d, (i, i+1, c), 1)
        return d

    Q = [q_wedge(i) for i in range(n)]
    cols = []
    for t in triples:
        a1 = Counter()
        for i, j, k in permutations(t):
            eps = sign((i, j, k))
            add(a1, (i, j, k), eps * g)
            # w(q tensor v) = 2Q wedge v
            for s, r in Q[k].items():
                a1[s] -= eps * pair(i, j) * r
        a2 = Counter({t: 6*g})
        for b in range(3):
            i, j, k = t[b:] + t[:b]
            for s, r in Q[k].items():
                a2[s] -= 2 * pair(i, j) * r
        assert a1 == a2
        cols.append(a1)
    for col in Q:
        y = Counter()
        for t, r in col.items():
            for s, m in cols[triples.index(t)].items():
                y[s] += m * r
        assert y == Counter({s: (4*g+2)*m for s, m in col.items()})
    return len(triples)


def bits(x):
    while x:
        v = x & -x
        yield v.bit_length() - 1
        x ^= v


def apply(cols, x):
    z = 0
    for j in bits(x):
        z ^= cols[j]
    return z


class Echelon:
    def __init__(self):
        self.pivots = {}

    def reduce(self, x):
        while x:
            i = x.bit_length() - 1
            if i not in self.pivots:
                break
            x ^= self.pivots[i]
        return x

    def add(self, x):
        y = self.reduce(x)
        if y:
            self.pivots[y.bit_length()-1] = y
        return y

    def null(self, n):
        for j in range(n):
            if j not in self.pivots:
                x = 1 << j
                for i in sorted(self.pivots):
                    if (x & self.pivots[i]).bit_count() % 2:
                        x |= 1 << i
                yield x

    def __len__(self):
        return len(self.pivots)


def transvection(v, x):
    pairing = sum((x >> (i ^ 1)) & 1 for i in bits(v)) % 2
    return x ^ (v if pairing else 0)


def transpose(cols, d):
    rows = [0] * d
    for i, col in enumerate(cols):
        for j in bits(col):
            rows[j] ^= 1 << i
    return rows


def wedge_module(g, vectors):
    n = 2*g
    triples = list(combinations(range(n), 3))
    index = {t: 1 << i for i, t in enumerate(triples)}
    q = Echelon()
    for a in range(n):
        h = sum(index[tuple(sorted((i, i+1, a)))]
                for i in range(0, n, 2) if a // 2 != i // 2)
        assert q.add(h)
    free = [j for j in range(len(triples)) if j not in q.pivots]
    d = len(free)
    assert d == comb(n, 3) - n

    def project(x):
        for i in sorted(q.pivots, reverse=True):
            if x & (1 << i):
                x ^= q.pivots[i]
        return sum(((x >> i) & 1) << j for j, i in enumerate(free))

    mats = {}
    for v in vectors:
        cols = []
        for t in triples:
            x = index[t]
            # Exterior cube of 1 + v <v, ->. Repeated v terms vanish.
            for z in range(3):
                if (v >> (t[z] ^ 1)) & 1:
                    for a in bits(v):
                        new = t[:z] + (a,) + t[z+1:]
                        x ^= index.get(tuple(sorted(new)), 0)
            cols.append(project(x))
        assert all(apply(cols, r) == 0 for r in q.pivots.values())
        M = tuple(cols[j] for j in free)
        assert all(apply(M, x) == 1 << i for i, x in enumerate(M))
        mats[v] = M
    return d, mats


def check_invariants(g):
    # Nonzero v supported on W, of Hamming weight <= 2, suffice.
    small = [sum(1 << i for i in t)
             for r in [1, 2] for t in combinations(range(2, 2*g), r)]
    d, mats = wedge_module(g, small)
    equations = Echelon()
    for M in mats.values():
        for i, row in enumerate(transpose(M, d)):
            equations.add(row ^ (1 << i))
    assert len(equations) == d
    return d - len(equations)


def cocycle():
    # Variables b_v for 63 transvections. Test each square and conjugation.
    vectors = range(1, 64)
    d, mats = wedge_module(3, vectors)
    rows = {v: transpose(M, d) for v, M in mats.items()}
    eq = Echelon()
    shift = lambda v: d * (v-1)
    for v in vectors:
        for i in range(d):
            eq.add((rows[v][i] ^ (1 << i)) << shift(v))
        for w in vectors:
            u = transvection(v, w)  # T_v T_w = T_u T_v
            for i in range(d):
                assert apply(mats[v], mats[w][i]) == apply(mats[u], mats[v][i])
                eq.add(((rows[u][i] ^ (1 << i)) << shift(v))
                       ^ (rows[v][i] << shift(w)) ^ (1 << (shift(u)+i)))
    nvar = d * 63
    cob = Echelon()
    for i in range(d):
        vector = sum((mats[v][i] ^ (1 << i)) << shift(v) for v in vectors)
        assert all((vector & r).bit_count() % 2 == 0 for r in eq.pivots.values())
        assert cob.add(vector)
    print(f"mod2 g=3 variables={nvar} rank={len(eq)} "
          f"allowed={nvar-len(eq)} boundaries={len(cob)}")
    assert nvar - len(eq) - len(cob) == 1
    # Proposition 2 provides a nonzero class. Hence any solution outside
    # the coboundaries is a cocycle differing from it by a coboundary.
    nonzero = next(t for t in eq.null(nvar) if cob.reduce(t))
    b = {v: (nonzero >> shift(v)) & ((1 << d)-1) for v in vectors}
    for v in vectors:
        assert apply(mats[v], b[v]) == b[v]
        for w in vectors:
            u = transvection(v, w)
            assert b[v] ^ apply(mats[v], b[w]) == b[u] ^ apply(mats[u], b[v])
    # Connected components under affine transvections.
    unvisited = set(range(1 << d))
    sizes = []
    while unvisited:
        stack = [unvisited.pop()]
        count = 0
        while stack:
            x = stack.pop()
            count += 1
            for v in vectors:
                y = apply(mats[v], x) ^ b[v]
                if y in unvisited:
                    unvisited.remove(y)
                    stack.append(y)
        sizes.append(count)
    print("affine orbit sizes", sorted(sizes))
    assert sorted(sizes) == [36, 1080, 1120, 3780, 4320, 6048]
    assert min(sizes) > 1 and sum(sizes) == 2**d
    return sorted(sizes)


def sparse_rank(vectors, p=101):
    """Rank modulo p; independence modulo p implies independence over Q."""
    elim = {}
    for v in vectors:
        v = {i:k % p for i,k in v.items() if k % p}
        while v:
            i = max(v)
            if i not in elim:
                inv = pow(v[i], -1, p)
                elim[i] = {j:k*inv % p for j,k in v.items()}
                break
            a = v[i]
            for j, k in elim[i].items():
                v[j] = (v.get(j, 0)-a*k) % p
                if not v[j]:
                    del v[j]
    return len(elim)


def test_bracket(g):
    n = 2*g
    q = {(j,j+1):1 for j in range(0,n,2)}
    # Gysin subspaces on three distinct slots, in the actual tensor product.
    cols = []
    for pos in range(3):
        for j in range(n):
            z = Counter()
            for i in range(n):
                indices = [i, i ^ 1]
                indices.insert(pos, j)
                z[tuple(indices)] += (-1)**i
            cols.append(z)
    assert sparse_rank(cols) == 3*n
    if g == 2:
        return
    # Apply (g-1)id - Q wedge c, then contract by each basis covector.
    images = [q]
    for t in combinations(range(n),3):
        pr = Counter({t:g-1})
        for j in range(3):
            a, b, c = t[j:]+t[:j]
            if a ^ 1 != b:
                continue
            for i, h in q:
                if c not in (i,h):
                    pr[tuple(sorted((c,i,h)))] -= sign((c,i,h))*(-1)**a
        parts = [Counter() for _ in range(n)]
        total = Counter()
        for triple, m in pr.items():
            for j in range(3):
                a,b,c = triple[j:]+triple[:j]
                parts[c][tuple(sorted((a,b)))] += m * (1 if a < b else -1)
                if a ^ 1 == b:
                    total[c] += m*(-1)**a
        assert all(y == 0 for y in total.values())
        images.extend(parts)
    assert sparse_rank(images) == comb(n, 2)
    return comb(n, 2)-1


if __name__ == "__main__":
    for genus in range(3, 8):
        ncols = test_left_inverse(genus)
        nfixed = check_invariants(genus)
        print(f"g={genus} triples={ncols} primitive={ncols-2*genus} "
              f"Sp(complement) fixed={nfixed}")
    cocycle()
    assert test_bracket(2) is None
    print("three-slot ranks g=2..7", [6*i for i in range(2,8)])
    print("central image ranks g=3..7", [test_bracket(i) for i in range(3,8)])
