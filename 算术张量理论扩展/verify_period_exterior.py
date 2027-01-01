"""Finite checks for the exterior-power and four-position arguments.

The last computation uses the bar complex of a finite quadratic dual.
All row reduction is over Q. No homological result on arbitrary exact
categories is inferred from the examples.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb


def sign(word):
    return (-1) ** sum(x > y for j, y in enumerate(word) for x in word[:j])


def common_basis():
    count = terms = 0
    for r, ell in product(range(1, 6), range(1, 7)):
        ranks = [0] * (ell - 1)
        all_alt = 0
        for w in product(range(r), repeat=ell):
            cut = [0] + [j for j in range(1, ell) if w[j-1] <= w[j]] + [ell]
            runs = [w[i:j] for i, j in zip(cut, cut[1:])]
            expansion = {sum(ss, ()): sign(w) * sign(sum(ss, ()))
                         for ss in product(*(permutations(seg) for seg in runs))}
            assert max(expansion) == w and expansion[w] == 1
            for j in range(ell-1):
                if w[j] <= w[j+1]:
                    continue
                ranks[j] += 1
                for v, c in expansion.items():
                    assert expansion[v[:j]+(v[j+1],v[j])+v[j+2:]] == -c
            if len(runs) == 1:
                all_alt += 1
                increasing = tuple(sorted(w))
                # Formula (10) only uses the single increasing coefficient.
                assert all(c == expansion[increasing]*sign(v)
                           for v, c in expansion.items())
            terms += len(expansion)
            count += 1
        assert all(s == comb(r, 2)*r**(ell-2) for s in ranks)
        assert all_alt == comb(r, ell)
    print(f"descent basis: {count} leading words, {terms} signed summands")


class Space:
    def __init__(self, rows):
        self.pivots = {}
        for row in rows:
            v = self.reduce(row)
            if v:
                i = min(v)
                self.pivots[i] = {k: x/v[i] for k, x in v.items()}

    def reduce(self, row):
        v = {k: Q(x) for k, x in row.items() if x}
        out = {}
        while v:
            i = min(v)
            if i not in self.pivots:
                out[i] = v.pop(i)
            else:
                f = v[i]
                for k, x in self.pivots[i].items():
                    z = v.get(k, 0) - f*x
                    if z:
                        v[k] = z
                    else:
                        v.pop(k, None)
        return out


def bar_profile(labels):
    """One sorted multiset of directions. Words are a, x_i, y_j, b.

    Take the dual quadratic relations in positions 01, 12 and 23.
    Their coefficient spaces are orthogonal to x1 a, y2 x1-y1 x2,
    b y1 respectively. Direction factors are adjacent antisymmetrizers.
    """
    words = sorted(set(permutations(labels)))
    basis = list(product(range(4), words))
    # coefficient paths indexed by 11,12,21,22
    orth = [[(2,), (3,)], [(0,), (1,2), (3,)], [(1,), (3,)]]
    rel = [[], [], []]
    for j in range(3):
        for w in words:
            if w[j] >= w[j+1]:
                continue
            w2 = w[:j]+(w[j+1],w[j])+w[j+2:]
            for block in orth[j]:
                rel[j].append({(k, v): c for k in block for v, c in [(w,1),(w2,-1)]})
    # A set S of retained cuts gives the tensor of |S|+1 dual-algebra factors.
    spaces, bases, dims = {}, {}, {}
    for k in range(4):
        for S in combinations(range(3), k):
            spaces[S] = Space(row for j in range(3) if j not in S for row in rel[j])
            bases[S] = [v for v in basis if v not in spaces[S].pivots]
        dims[k+1] = sum(len(v) for s, v in bases.items() if len(s)==k)
    ranks = {1: 0, 5: 0}
    prev = {}
    for k in (1, 2, 3):
        diff = {}
        for S, src in bases.items():
            if len(S) != k:
                continue
            for word in src:
                col = {}
                test = Counter()
                for j in range(k):
                    T = S[:j]+S[j+1:]
                    rem = spaces[T].reduce({word:(-1)**j})
                    col.update({(T,w): c for w,c in rem.items()})
                diff[S,word] = col
                if k > 1:
                    for pos, c in col.items():
                        for target, e in prev[pos].items():
                            test[target] += c*e
                    assert not any(test.values())
        ranks[k+1] = len(Space(diff.values()).pivots)
        prev = diff
    return tuple(dims[i]-ranks[i]-ranks[i+1] for i in range(1,5))


def main():
    if not __debug__:
        raise SystemExit("keep assertions enabled")
    common_basis()
    cache = {}
    for r in range(1, 10):
        total = [0]*4
        for m in combinations_with_replacement(range(r), 4):
            key = tuple(sorted(Counter(m).values()))
            if key not in cache:
                labels = tuple(i for i, n in enumerate(key) for _ in range(n))
                cache[key] = bar_profile(labels)
            total = [a+b for a, b in zip(total, cache[key])]
        # Top paths modulo the original relations have one basis element, 22.
        assert total == [0, 0, comb(r,4), comb(r,4)]
        print(f"directions={r} internal-degree-4 bar homology={total}")
    print("multiplicity profiles", sorted(cache))


if __name__ == "__main__":
    main()
