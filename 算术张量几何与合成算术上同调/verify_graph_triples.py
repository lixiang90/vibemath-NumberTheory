"""Exact local certificates for mixed prime triples. Python standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd
import json


# Five slots u, v+, w+, v-, w-. Multiplicity follows a star when greater than 1.
MOD15 = [
    "12D2D 4E4E4*5 72121*6 78787*3 82EB8 8B8B8 8B8EB*2 DBDBD*4 DE1E1",
    "17474 1EBEB*2 42828 72288 D4747 D8BD1 DD1E2",
    "11E1E 22D2D 44B4B 77878 88787 BB4B4 DD2D2 EE1E1",
    "12121*3 1EDED 48181*2 481E7 4E7E7*3 72424 724BD 888BB 8BBBB*3 D2727*3 D8D8D*2 DE4E4*3",
    "17777 1BBBB 1EEEE 48282*2 714D1 D8EB2 DD4D4",
    "22187 44E4E 77BD2 B2D2D BB7B7 D1818*2 EE4E4",
    "12424*2 1E1E1*4 222BB 42D2D*2 48484*2 72727*2 78D8D*3 78DB1 BB8B8*2 BEBEB DB4B4 DB4E7 DE7E7*2",
    "11414 14747 4EBEB 7177D D2B82*2 D2BE8 DE8E8",
    "17B7B 22424 44242 77E7E 88D8D BEDED D1B1B E8181",
    "1B1B1*3 1B1E4 1E4E4*3 42187 48787*7 B2222 BBBBB BEEEE*2 D2D2D*5",
    "42222 488EE 77182 771D7 D4141 D41EB DB8EB*2",
    "11818 22727 47878 4DEDE 8B4E7 B2424 BE1E1 DDBDB",
    "1B4B4*3 42424*2 4E1E1*3 7B7B7*3 88282*2 882E8 BBEBE D2121*3 D8787*3 DEDED*3",
    "1E8E8*2 447E2 48BD1 D1144 D2222 D7777 DBBBB",
    "11B1B 11B72 4D2D2 88484 B2727 BE4E4 DDEDE E8787",
]


def verify_mod15():
    counts = []
    units = [u for u in range(15) if gcd(u, 15) == 1]
    assert len(MOD15) == 15 and len(units) == 8
    for x, text in enumerate(MOD15):
        total = Counter()
        n = 0
        for entry in text.split():
            code, _, repeated = entry.partition('*')
            multiplicity = int(repeated or 1)
            assert multiplicity > 0
            u, v, w, a, b = values = [int(s, 16) for s in code]
            for y, z in ((v, w), (a, b)):
                t = (y-u-2) % 15
                assert gcd(t, 15) == 1 and (z+u-x-t) % 15 == 0
            for val in values:
                total[val] += multiplicity
            n += multiplicity
        assert 5*n % 8 == 0 and total == {v: 5*n//8 for v in units}
        counts.append(n)
    return counts


def solve(mat, rhs):
    """Exact Gaussian elimination with a nonzero pivot at each step."""
    n = len(rhs)
    aug = [list(map(F, row)) + [F(b)] for row, b in zip(mat, rhs)]
    for col in range(n):
        pivot = next(i for i in range(col, n) if aug[i][col])
        aug[col], aug[pivot] = aug[pivot], aug[col]
        val = aug[col][col]
        aug[col] = [v/val for v in aug[col]]
        for i in range(n):
            if i == col or not aug[i][col]:
                continue
            multiple = aug[i][col]
            aug[i] = [v-multiple*w for v, w in zip(aug[i], aug[col])]
    return [row[n] for row in aug]


def local_weights(p, x):
    edges = [(u, (u+2+t) % p, (x-u+t) % p)
             for u, t in product(range(1, p), repeat=2)
             if (u+2+t) % p and (x-u+t) % p]
    labels = [(part, y) for part in range(3) for y in range(1, p)
              if not (part > 0 and y == p-1)]
    mat = [[int(edge[j] == y) for edge in edges] for j, y in labels]
    gram = [[sum(a*b for a, b in zip(u, v)) for v in mat] for u in mat]
    coeff = solve(gram, [1]*len(labels))
    w = [sum(c for c, value in zip(coeff, col) if value) for col in zip(*mat)]
    assert min(w) > F(1, 16)
    for j, y in product(range(3), range(1, p)):
        assert sum(v for e, v in zip(edges, w) if e[j] == y) == 1
    return min(w), len(edges)


def positions():
    # Each entry is (coefficient of the fixed endpoint, coefficient of P, constant).
    cases = 0
    for x in (100, 102, 104):
        for tau in (-1, 1):
            forms = [
                ((1, 2*tau, 2), (-1, 2*tau, x)),
                ((1, -2*tau, -2), (-1, 4*tau, x+2)),
                ((-1, 2*tau, x), (-1, 4*tau, x+2)),
            ]
            for u, t in product(range(1, 85), range(1, 27)):
                v, w = u+2+2*tau*t, x-u+2*tau*t
                for n, value, ab in zip((u, v, w), ((v, w), (u, w), (u, v)), forms):
                    assert tuple(a*n+b*t+c for a, b, c in ab) == value
                    assert abs(ab[0][0]*ab[1][1]-ab[1][0]*ab[0][1]) in (2, 4)
                    cases += 1
    return cases


def local_obstructions():
    a, b, c = (-5, -4, -3, -2), (1, 3, 0, 2), (1, 4, 2, 0)
    costs = []
    for u, t in product(range(1, 5), repeat=2):
        v, w = (u+2+t) % 5, (t-u) % 5
        if v and w:
            costs.append(a[u-1]+b[v-1]+c[w-1])
    assert min(costs) >= 0 and sum(a)+sum(b)+sum(c) == -1
    assert len(costs) == 10
    solutions = []
    for x, u, t in product(range(3), (1, 2), (1, 2)):
        row = [y % 3 for y in (u, u+2+t, x-u+t, u+2-t, x-u-t)]
        if 0 not in row:
            assert x == u == 1 and row.count(1) == 3
            solutions.append(row)
    assert len(solutions) == 2
    return {'mod5_costs': costs, 'one_label_patterns_mod3': solutions}


def cubic_check():
    # All local residue classes for p=2,3,5. Tile on the entire cyclic group.
    primes = [2, 3, 5]
    m, scale = 30, 8

    def moment(f):
        n = len(f)
        return F(sum(sum(f[x]*f[(x+h) % n]*f[(x+k) % n]*f[(x+h+k) % n]
                         for x in range(n))**2 for h, k in product(range(n), repeat=2)),
                 n**4)

    local = 0
    for p in primes:
        for i, j in product(range(8), repeat=2):
            if i >= j:
                continue
            joint = Counter()
            for x, h, k, t in product(range(p), repeat=4):
                forms = (x, x+h, x+k, x+h+k, x+t, x+t+h, x+t+k, x+t+h+k)
                joint[forms[i] % p, forms[j] % p] += 1
            assert len(joint) == p*p and set(joint.values()) == {p*p}
            local += 1
    out = {}
    # For R between 15 and 29 only d=30 remains in the difference.
    for R in (1, 3, 5, 10, 15, 29, 30):
        f = []
        for x in range(m):
            coeff = {1: F(1)}
            for p in primes:
                g = F(1-p*(x % p == 0), p-1)
                coeff.update({p*d: g*v for d, v in coeff.items()})
            v = 30*(gcd(x, 30) == 1)-scale*sum(t for d, t in coeff.items() if d <= R)
            assert v == scale*sum(t for d, t in coeff.items() if d > R)
            assert F(v).denominator == 1
            f.append(int(v))
        out[R] = str(moment(f)/scale**8)
    assert out[15] == out[29] and F(out[30]) == 0
    value = F(1)
    for p in primes:
        value *= moment([1-p] + [1]*(p-1))/(p-1)**8
    assert F(out[15]) == value
    return {'two_vertex_checks': local, 'cyclic_U3_eighth': out}


def greedy_two(x, h):
    from math import isqrt
    from random import Random
    mask = bytearray([1])*(x+1)
    mask[:2] = bytes(2)
    for p in range(2, isqrt(x)+1):
        if mask[p]:
            mask[p*p::p] = bytes(1+(x-p*p)//p)
    vs = [i for i in range(x//4, 3*x//4+1) if mask[i]]
    ts = [i for i in range(h//2, h+1) if mask[i]]
    gen = Random(31000+x)
    gen.shuffle(ts)
    gen.shuffle(vs)
    left, right = ts[:len(ts)//2], ts[len(ts)//2:]
    avail = set(vs)
    groups = []
    for u in vs:
        if u not in avail:
            continue
        choices = []
        for sign, pool in ((1, left), (-1, right)):
            for t in pool:
                v, w = u+2+2*sign*t, x-u+2*sign*t
                if (v in avail and w in avail and v != w and u not in (v, w)
                        and all(z not in (v, w) for z in choices[:2])):
                    choices.extend((v, w, t))
                    break
            else:
                break
        if len(choices) == 6:
            a, b, p, c, d, q = choices
            groups.append((u, a, b, c, d, p, q))
            avail.difference_update([u, a, b, c, d])
    assert groups
    seen = set()
    for u, a, b, c, d, p, q in groups:
        assert p in left and q in right and p != q
        assert a-u-2 == b+u-x == 2*p and c-u-2 == d+u-x == -2*q
        assert all(x//4 <= v <= 3*x//4 and mask[v] for v in (u, a, b, c, d))
        seen.update((u, a, b, c, d))
    assert len(seen) == 5*len(groups) == len(vs)-len(avail)
    return {'X': x, 'H': h, 'labels': len(ts), 'vertices': len(vs),
            'groups': len(groups), 'unused': len(avail), 'first': list(groups[0])}


if __name__ == '__main__':
    out = {'mod15_lengths': verify_mod15(), 'forms': positions(), 'gram': {}}
    for p in (7, 11, 13):
        tested = [local_weights(p, x) for x in range(p)]
        minimum = min(v for v, _ in tested)
        out['gram'][p] = {'systems': len(tested), 'min': str(minimum),
                          'edges': sum(n for _, n in tested)}
    out['obstructions'] = local_obstructions()
    out['cubic'] = cubic_check()
    out['two'] = [greedy_two(x, 6000) for x in (120000, 120004, 120008)]
    print(json.dumps(out, indent=2))
