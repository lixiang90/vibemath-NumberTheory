"""Finite exact tests for descent, Fourier readout and finite refinements."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial


def energy(y, r):
    # r times the minimum over all real completions of size r
    return r*sum(t*t for t in y) + sum(y)**2


def test_pairs():
    counts = Counter()
    for q in (1, 2, 3):
        N = 9*q
        # Only sorted y: all row and comparison tests are symmetric in y.
        # Equal entries automatically pass to the seed set.
        for y in combinations(range(-N, N+1), 3):
            m = sum(y)
            if (min(y[1]-y[0], y[2]-y[1]) <= 6*q
                    or min(abs(2*z+m) for z in y) <= 8*q):
                counts["seed"] += 1
                continue
            e = energy(y, 2)
            rows = []
            for l in range(q):
                i = -m//2 + l
                j = -m-i
                rows.append(i)
                k = (i, j) + y
                total = sum(t*t for t in k)
                assert abs(i-j) <= 2*q and e == 2*total - (i-j)**2
                for a, b in list(combinations(range(len(k)), 2))[1:]:
                    f = energy([z for t, z in enumerate(k) if t not in (a, b)], 2)
                    assert f == 2*total-(k[a]-k[b])**2
                    assert f < e
                    counts["pair comparisons"] += 1
            # Arithmetic-progression evaluation of 1,t,...,t^(q-1)
            vdet = 1
            for x, z in combinations(rows, 2):
                vdet *= z-x
            prod = 1
            for i in range(1, q):
                prod *= factorial(i)
            assert vdet == prod
            counts["reconstructed"] += 1
    assert counts["reconstructed"] > 0
    print("two-variable descent", sorted(counts.items()))


def test_blocks():
    tests = 0
    for r in range(2, 6):
        n = 2*r+1
        for q in (1, 2, 4):
            space = 10*r*r*q
            for first in (0, 1, -2, 9):
                y = tuple(i*space+first for i in range(1, r+2))
                m = sum(y)
                assert all(abs(r*a+m) > 4*r**3*q for a in y)
                assert all(abs(a-b) > 4*r*r*q for a, b in combinations(y, 2))
                for l in product(range(q), repeat=r-1):
                    if sum(l) >= q:
                        continue
                    head = tuple(-m//r + j for j in l)
                    k = head + (-m-sum(head),) + y
                    assert len(k) == n and sum(k) == 0
                    assert max(abs(r*z+m) for z in k[:r]) <= r*r*q
                    e = energy(y, r)
                    assert r*sum(z*z for z in k) - e <= r**4*q*q
                    for f in combinations(range(n), r):
                        if f == tuple(range(r)):
                            continue
                        assert energy([x for i,x in enumerate(k) if i not in f], r) < e
                        tests += 1
    print("multi-variable strict comparisons", tests)


def test_modes():
    # Work in the character group algebra: labels are exponent tuples.
    # A0 has frequencies (-m,m) on (e,z), B0 has (k,-sum(k)).
    c = {k: Q((-1)**k[0] * (k[1]+1), 2**sum(k))
         for k in product(range(1, 6), repeat=3) if sum(k) != 7}
    # The factorization permits any nonzero splitting on each occupied row.
    a = {sum(k): Q(1, 1+sum(k)) for k in c}
    out = Counter()
    for m, v in a.items():
        for k, z in c.items():
            if m - sum(k) == 0:
                out[k+(-m,)] += v*z/a[sum(k)]
    assert out == Counter({k+(-sum(k),): z for k,z in c.items()})
    assert all(sum(w) == 0 and all(w) for w in out)
    # Refinement of one character. Count frequencies on each fibre
    # as a vector of coefficients modulo the all-ones relation.
    tests = 0
    for r in (1, 2, 3, 5, 7):
        for j in range(-100, 101):
            mult = Counter((b*j) % r for b in range(r))
            # The nonzero geometric sums are exactly the trivial fibres.
            if j % r:
                assert len(mult) > 1
                assert set(mult.values()) == {r // len(mult)}
                # Sum all h-th roots of unity, h=len(mult)>1, is zero.
                assert set(mult) == set(range(0, r, r//len(mult)))
            else:
                assert mult == {0:r}
            tests += 1
    for r, s in product(range(1, 6), repeat=2):
        for w, v in out.items():
            new_w = tuple(r*j for j in w)
            assert tuple(j//r for j in new_w) == w
            assert Q(r**len(w), (r*s)**len(w))*v == v/s**len(w)
    assert all(t**3 % 7 != 2 for t in range(7))
    assert 2**3 % 7 == 1 and (2*4) % 7 == 1
    print("character support", len(out), "fibre tests", tests)


if __name__ == "__main__":
    test_pairs()
    test_blocks()
    test_modes()
