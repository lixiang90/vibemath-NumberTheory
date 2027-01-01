"""Independent finite checks of the cycle product, pushforwards and projections.

The motion group is S3 with counting measure and R = 1.  The odd space
is two copies of the right regular representation, paired symplectically.
This is an algebra test, not a spectral model for Artin functions.
"""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations, product
from random import Random

group = tuple(permutations(range(3)))
mul = tuple(tuple(group.index(tuple(a[b[i]] for i in range(3)))
                  for b in group) for a in group)
inv = tuple(row.index(0) for row in mul)
classes = tuple(sum(i == g[i] for i in range(3)) for g in group)
places = tuple(sorted(set(classes)))
origin = places[0]


def add(out, key, value):
    out[key] = out.get(key, 0) + value
    if out[key] == 0:
        del out[key]


def linear(*terms):
    out = {}
    for scalar, vector in terms:
        for m, v in vector.items():
            add(out, m, scalar * v)
    return out


def horizontal(positions):
    if len(positions) < 2:
        return ()
    first = positions[min(positions)]
    return tuple((i, mul[h][inv[first]]) for i, h in sorted(positions.items()))


def edge(i, j, h):
    assert i != j
    return ((horizontal({i: h, j: 0}),), ())


def point(i, v):
    return (), ((i, v),)


def basis(m):
    return {m: 1}


def components(m):
    blocks, marks = m
    return sum(len(b) - 1 for b in blocks) + len(marks)


def unpack(m):
    edges = []
    for block in m[0]:
        (j, identity), *others = block
        assert not identity
        edges.extend((i, j, h) for i, h in others)
    return edges, list(m[1])


def reduce_graph(edges, marks):
    """Solve tree constraints, then evaluate the remaining holonomies."""
    adj = defaultdict(list)
    for i, v in marks:
        adj[i]
    for k, (i, j, h) in enumerate(edges):
        adj[j].append((i, h, k))
        adj[i].append((j, inv[h], k))
    blocks, pins = [], []
    handled = set()
    scalar = 1
    for root in sorted(adj):
        if root in handled:
            continue
        t, stack, visited, cycles = {root: 0}, [root], set(), []
        while stack:
            j = stack.pop()
            for i, h, k in adj[j]:
                if k in visited:
                    continue
                visited.add(k)
                predicted = mul[h][t[j]]
                if i in t:
                    cycles.append(mul[inv[t[i]]][predicted])
                else:
                    t[i] = predicted
                    stack.append(i)
        handled.update(t)
        labels = [v for i, v in marks if i in t]
        excess = len(cycles) + len(labels)
        if excess > 1:
            return {}
        if cycles:
            h, = cycles
            scalar *= 2 - 2 * len(group) * (h == 0)
            labels += [classes[h]]
        if labels:
            pins.extend((i, labels[0]) for i in t)
        elif len(t) > 1:
            blocks.append(horizontal(t))
    result = (tuple(sorted(blocks)), tuple(sorted(pins)))
    assert components(result) == len(edges) + len(marks)
    return {result: scalar}


@cache
def binary(left, right):
    e1, p1 = unpack(left)
    e2, p2 = unpack(right)
    return reduce_graph(e1 + e2, p1 + p2)


def cup(x, y):
    return linear(*((a*b, binary(i, j)) for i, a in x.items() for j, b in y.items()))


def push(x, i):
    out = {}
    for (blocks, pins), v in x.items():
        if i in dict(pins):
            newpins = tuple((k, p) for k, p in pins if k != i)
            add(out, (blocks, newpins), v)
            continue
        for block in blocks:
            d = dict(block)
            if i not in d:
                continue
            del d[i]
            new = tuple(sorted(b for b in blocks if b != block))
            if len(d) > 1:
                new = tuple(sorted(new + (horizontal(d),)))
            add(out, (new, pins), v)
            break
    return out


def identify(x, table):
    out = {}
    for m, a in x.items():
        edges, marks = unpack(m)
        new = reduce_graph([(table[i], table[j], h) for i, j, h in edges],
                           [(table[i], v) for i, v in marks])
        out = linear((1, out), (a, new))
    return out


def middle(x, *indices):
    for i in indices:
        o = basis(point(i, origin))
        x = linear((1, x), (-1, push(cup(x, o), i)), (-1, cup(o, push(x, i))))
    return x


def diff(i, place):
    return linear((1, basis(point(i, place))), (-1, basis(point(i, origin))))


def graded_mul(x, y):
    """Multiply directly in the graded tensor power of 1 + H + e."""
    out = {}
    for a, c in x.items():
        for b, d in y.items():
            sign = c * d
            word = []
            for i, (u, v) in enumerate(zip(a, b)):
                if v >= 2 and sum(w >= 2 for w in a[i+1:]) % 2:
                    sign = -sign
                if u == 0 or v == 0:
                    word.append(u + v)
                elif min(u, v) >= 2 and u ^ v == 1:
                    if u & 1:
                        sign = -sign
                    word.append(1)
                else:
                    break
            else:
                add(out, tuple(word), sign)
    return out


def graded_graph(n, edges, pins):
    vac = (0,) * n
    out = {vac: 1}
    for i, j, h in edges:
        assert i != j
        factor = {}
        def put(u, v, coef):
            a = list(vac)
            a[i], a[j] = u, v
            add(factor, tuple(a), coef)
        put(0, 1, 1)
        put(1, 0, 1)
        for x in range(len(group)):
            u = 2 + 2*x
            v = 2 + 2*mul[x][h]
            sign = 1 if i < j else -1
            put(u+1, v, sign)
            put(u, v+1, -sign)
        out = graded_mul(out, factor)
    for i, _ in pins:
        a = list(vac)
        a[i] = 1
        out = graded_mul(out, {tuple(a): 1})
    return out


def graded(n, coeff):
    return linear(*((v, graded_graph(n, *unpack(m))) for m, v in coeff.items()))


def check():
    rng = Random(142013)
    triples = absolute = projections = identifications = 0
    n = 3
    gens = [basis(edge(i, j, h)) for i, j in combinations(range(n), 2) for h in range(6)]
    gens += [basis(point(i, p)) for i in range(n) for p in places]
    gens += [basis(((), ()))]
    for x, y, z in product(gens, repeat=3):
        a = cup(cup(x, y), z)
        assert a == cup(x, cup(y, z))
        triples += 1
    for n in range(2, 7):
        for _ in range(440):
            m = rng.randrange(1, n + 2)
            edges = [(*rng.sample(range(n), 2), rng.randrange(6)) for _ in range(m)]
            pins = [(rng.randrange(n), rng.choice(places)) for _ in range(rng.randrange(3))]
            r = reduce_graph(edges, pins)
            left = reduce_graph(edges[:m//2], pins)
            right = reduce_graph(edges[m//2:], [])
            assert r == cup(left, right)
            table = [rng.randrange(max(1, n-1)) for _ in range(n)]
            assert identify(r, table) == cup(identify(left, table), identify(right, table))
            identifications += 1
            if n <= 4 or (n == 5 and m <= 3):
                assert graded(n, r) == graded_graph(n, edges, pins)
                absolute += 1
            j = rng.randrange(n)
            y = reduce_graph([e for e in edges if j not in e[:2]], [])
            assert push(cup(left, y), j) == cup(push(left, j), y)
            assert push(cup(right, y), j) == cup(push(right, j), y)
            projections += 2
            if n > 2:
                k = (j + 1) % n
                assert push(push(left, j), k) == push(push(left, k), j)

    # Test all trivalent kernels on the six-by-six relative coordinate grid.
    tri = 0
    for a, b in product(range(6), repeat=2):
        raw = cup(basis(edge(0, 2, a)), basis(edge(1, 2, b)))
        prim = middle(raw, 0, 1, 2)
        assert prim and not graded(3, prim)
        assert middle(prim, 0, 1, 2) == prim
        for p in places[1:]:
            assert push(cup(prim, diff(2, p)), 2) == cup(diff(0, p), diff(1, p))
        for g in range(1, 6):
            cap = linear((1, basis(edge(1, 0, g))), (-1, basis(edge(1, 0, 0))))
            actual = push(push(cup(prim, cap), 0), 1)
            expected = {}
            for elem, scale in [(g, 1), (0, -1)]:
                h = mul[mul[a][inv[b]]][elem]
                c = scale * (2 - 12 * (h == 0))
                expected = linear((1, expected), (c, diff(2, classes[h])))
            assert actual == expected
            tri += 1
    print("S3 graph products", triples, "associativity checks")
    print("Independent graded contractions", absolute, "projection identities", projections,
          "coordinate identifications", identifications)
    print("36 trivalent projections and point duplications,", tri, "zero-mass closures")


if __name__ == "__main__":
    check()
