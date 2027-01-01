"""Exact, independent finite checks of the minimum-cover formula.

Patterns are the sets of windows that admit individual independent letters.
We compute the actual signed Cech matrices over Q and also total cocycles
with d theta_i = g_i in a free polynomial/exterior algebra.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import comb
from random import Random


def subsets(v, k):
    return tuple(sum(g) for g in combinations([1 << i for i in range(v)], k))


def each(m):
    while m:
        x = m & -m
        yield x
        m -= x


def join(xs):
    ans = 0
    for x in xs:
        ans |= x
    return ans


def sign(k):
    return 1 if k % 2 == 0 else -1


def parity(x, I):
    return sign(((x-1) & I).bit_count())


def rank(columns):
    basis = {}
    for column in columns:
        c = {u: Fraction(v) for u, v in column.items() if v}
        while c:
            i = min(c)
            a = c[i]
            if i not in basis:
                basis[i] = {k: v / a for k, v in c.items()}
                break
            for k, v in basis[i].items():
                c[k] = c.get(k, 0) - a*v
                if not c[k]:
                    del c[k]
    return len(basis)


@cache
def cech(r, patterns):
    e = (1 << r) - 1
    # Build the incidence matrix on allowed indices, including the empty one.
    levels = [[s for s in subsets(r, k) if all(s & a for a in patterns)]
              for k in range(r+1)]
    shapes = []
    before = 0
    for row in levels:
        columns = [{s|x: parity(x, s) for x in each(e ^ s)} for s in row]
        after = rank(columns)
        shapes.append(len(row)-before-after)
        before = after
    return tuple(shapes)


def minimum(r, letters):
    for k in range(1, len(letters)+1):
        for a in combinations(letters, k):
            if join(a) == (1 << r)-1:
                return k
    return len(letters) + 10


def relative_product(r, patterns):
    q = len(patterns)
    e = (1 << r) - 1
    private = [a & ~join(patterns[:i] + patterns[i+1:]) for i,a in enumerate(patterns)]
    assert all(private)
    choices = [[i for i,a in enumerate(patterns) if a & x] for x in each(e)]
    tested = 0
    for assignment in product(*choices):
        delta = Counter()
        top = {}
        for I in range(1 << r):
            u = [assignment[x.bit_length()-1] for x in each(I)]
            k = len(u)
            if len(set(u)) != k:
                continue
            perm = sign(sum(a > b for j,a in enumerate(u) for b in u[j+1:]))
            val = perm * sign(comb(k,2))
            J = sum(1 << a for a in u)
            # J indexes the exterior variables. Each complement letter is
            # the corresponding independent polynomial generator g_i.
            for x in each(e ^ I):
                delta[I|x,J] += parity(x,I) * val
            for y in each(J):
                delta[I,J^y] += sign(k)*parity(y,J)*val
            if k == q:
                top[I] = val
        assert not any(delta.values())
        for a in product(*(tuple(each(k)) for k in private)):
            perm = sign(sum(u > v for i,u in enumerate(a) for v in a[i+1:]))
            assert top[sum(a)] * perm * sign(comb(q,2)) == 1
        tested += 1
    return tested


def check():
    total = low = signs = families = 0
    rng = Random(12317)
    for r in range(1,7):
        e = (1 << r)-1
        if r <= 4:
            data = (g for n in range(1,min(5,e)+1)
                    for g in combinations(range(1,e+1),n))
        else:
            data = (tuple(sorted(rng.choices(range(1,e+1), k=rng.randint(1,6))))
                    for _ in range(240))
        for letters in data:
            q = minimum(r,letters)
            families += 1
            # For small lists test every exterior word. For large cases
            # check the full word and each word with one omitted letter.
            sizes = range(len(letters)+1) if r < 5 else (len(letters)-1,len(letters))
            for k in sizes:
                for word in combinations(letters,k):
                    h = cech(r,word)
                    assert all(v == 0 for v in h[:q])
                    assert all(v >= 0 for v in h)
                    if join(word) != e:
                        assert not any(h)
                    elif k == q:
                        assert h == tuple(int(i == q) for i in range(r+1))
                        low += 1
                        signs += relative_product(r,word)
                    total += 1
    # Pairwise-overlapping three windows, all three letters in one word.
    # Their proper-subcover nerve consists of three separate vertices.
    assert cech(3,(3,5,6)) == (0,0,2,0)
    # Any two identical windows have one independent primitive at minimum.
    assert cech(2,(3,)) == (0,1,0)
    assert cech(2,(1,2)) == (0,0,1)
    print("Window families", families, "signed complexes", total,
          "distinct matrices", cech.cache_info().currsize)
    print("Minimum covers",low,"total differential and orientation checks",signs)


if __name__ == "__main__":
    check()
