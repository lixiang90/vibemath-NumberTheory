"""Exact residue-field and cyclotomic checks for the marked two-lift calculation."""
from itertools import product
from math import prod

import sympy as sp


P = 13
ORDER = P - 1
LOG = {pow(2, n, P): n for n in range(ORDER)}
Z = sp.Symbol("z")
PHI = sp.cyclotomic_poly(ORDER, Z)
DIRECTIONS = [(1, x) for x in range(P)] + [(0, 1)]


def check(value, name):
    if not value:
        raise ValueError(name)


def reduce_poly(f):
    return sp.rem(f, PHI, Z)


def norm(f):
    return sp.resultant(PHI, f, Z)


def places():
    for p, roots in [(13, (5, 3, 6)), (181, (81, 138, 144))]:
        found = [r for r in range(p) if (r**3 - r**2 - 2*r + 1) % p == 0]
        check(sorted(roots) == found, "splitting in the cubic base")
        for j, r in enumerate(roots):
            cycle = roots[j:] + roots[:j]
            check(all((2-a*a) % p == b for a, b in zip(cycle, cycle[1:]+cycle[:1])), "root cycle")
            signs = tuple(1 if pow((2*a-1) % p, (p-1)//2, p) == 1 else -1 for a in cycle)
            check(tuple(pow(2*a-1, 90, p) for a in cycle) == tuple(x % p for x in signs), "CRT marks")
            expected = (1, -1, -1) if p == 13 else (1, 1, 1)
            check(signs == expected[j:]+expected[:j], "relative Frobenius")
            print(f"p={p}, r={r}: {signs}")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b)) % P


def vector_covector_orbits():
    # Representatives are (e1, e2*) for pairing 0 and (e1, e1*) for pairing 1.
    # Scaling the covector gives the other nonzero pairings.
    orbits = [set(), set()]
    for a, b, c, d in product(range(P), repeat=4):
        det = (a*d - b*c) % P
        if not det:
            continue
        inv = pow(det, -1, P)
        for orbit, (l, m) in zip(orbits, [(-c, a), (d, -b)]):
            orbit.add(((a,c), (l*inv % P, m*inv % P)))
    for s, orbit in enumerate(orbits):
        per_vector = P - 1 if s == 0 else P
        check(len(orbit) == (P**2-1)*per_vector, "full GL2 orbit")
        check(all(dot(u, l) == s for u, l in orbit), "invariant pairing")


def row_basis(rows):
    """Return independent rows spanning the input rows over F_13."""
    echelon = {}
    basis = []
    for row in rows:
        v = [x % P for x in row]
        for j in sorted(echelon):
            m = v[j]
            v = [(a-m*b) % P for a, b in zip(v, echelon[j])]
        pivot = next((j for j, x in enumerate(v) if x), None)
        if pivot is not None:
            scale = pow(v[pivot], -1, P)
            echelon[pivot] = [x*scale % P for x in v]
            basis.append(row)
    return basis


def character_matrices():
    entries = [[LOG.get(dot(l, u)) for u in DIRECTIONS] for l in DIRECTIONS]
    for k in range(1, ORDER, 2):
        for i in range(P+1):
            for j in range(i, P+1):
                counts = [0]*ORDER
                for row in entries:
                    a, b = row[i], row[j]
                    if a is not None and b is not None:
                        counts[k*(b-a) % ORDER] += 1
                gram = reduce_poly(sum(n*Z**h for h, n in enumerate(counts)))
                check(gram == (P if i == j else 0), "Hermitian Gram matrix")
        rows = [[0 if n is None else pow(2, k*n, P) for n in row] for row in entries]
        rank = len(row_basis(rows))
        check(rank == k+1, "residue rank")
        print(f"k={k}: local Smith multiplicities (1,13) = ({rank},{P+1-rank})")


def three_columns():
    # GL2 is transitive on each of the five projective equality patterns.
    a, b, c = (1, 0), (0, 1), (1, 1)
    patterns = ((a,a,a), (a,a,b), (a,b,a), (b,a,a), (a,b,c))
    data = {}
    for k in (1, 3):
        for pattern in patterns:
            rows = [[pow(dot(l, u), k, P) for u in pattern] for l in DIRECTIONS]
            data[k, pattern] = row_basis(rows)
    checked = 0
    for ks in product((1, 3), repeat=3):
        for labels in product(patterns, repeat=3):
            rows_by_place = [data[k, block] for k, block in zip(ks, labels)]
            rows = [[prod(column) % P for column in zip(*triple)] for triple in product(*rows_by_place)]
            rank = len(row_basis(rows))
            distinct = len(set(zip(*labels)))
            changing = [v for v in range(3) if len(set(labels[v])) > 1]
            exceptional = distinct == 3 and len(changing) == 1 and ks[changing[0]] == 1
            check(rank == (2 if exceptional else distinct), "three-column tensor criterion")
            checked += 1
    print(f"Checked {checked} triples of local equality patterns and degrees.")


def direction_minor(row_labels):
    # A row is a triple of covectors, a column uses u_x=(1,x) at every place.
    def entry(row, x):
        values = [dot(l, (1, x)) for l in row]
        if 0 in values:
            return 0
        return Z**(sum(LOG[t] for t in values) % ORDER)
    matrix = sp.Matrix([[entry(row, x) for x in (0, 1, 2)] for row in row_labels])
    return reduce_poly(matrix.det())


def exact_minors():
    def affine_rows(blocks):
        return [tuple((1, y) for y in triple) for triple in zip(*blocks)]
    base = (0, 1, 2)
    single = direction_minor(affine_rows([base]))
    synchronized = direction_minor(affine_rows([base, base, base]))
    mixed = direction_minor(affine_rows([base, (0, 5, 3), (0, 5, 4)]))
    a, b = (1, 0), (0, 1)
    witness = direction_minor([(a,a,a), (b,a,a), (b,b,a)])
    for name, delta, exact, absolute_norm in [
        ("single", single, Z**3+2*Z**2-Z-1, 13),
        ("synchronized", synchronized, -2*Z**3, 16),
        ("two powers in a minor", mixed, 4*Z**3-Z**2-Z, 169),
        ("unit on the same columns", witness, Z**2-Z, 1),
    ]:
        check(delta == exact and norm(delta) == absolute_norm, name)
        print(f"{name}: {delta}, norm {norm(delta)}")
    check(mixed.subs(Z, 80) % 169 == 0 and PHI.subs(Z, 80) % 169 == 0, "lift at z=2")
    check([int(mixed.subs(Z, pow(2,k,P))) % P for k in (1,5,7,11)] == [0,3,5,3], "all conjugates")
    check(witness.subs(Z, 2) % P == 2, "unit minor in the chosen residue field")


if __name__ == "__main__":
    places()
    vector_covector_orbits()
    character_matrices()
    three_columns()
    exact_minors()
