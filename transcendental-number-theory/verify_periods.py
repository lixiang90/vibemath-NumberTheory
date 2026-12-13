"""Exact checks for Gamma ranks, Hodge rows and polylogarithm shuffles. Python standard library only.

No arguments: run finite regression tests. For a custom Gamma table use
    python verify_periods.py 1/14 3/14 5/14
For the complete primitive half-table at denominator 62 use
    python verify_periods.py --half 62
These are rational ranks, not numerical tests for transcendence.
"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import factorial, gcd, lcm, prod


def rank(rows):
    """Fraction-free row reduction, with primitive rows to limit growth."""
    pivots = {}
    for row in rows:
        row = list(row)
        for i in range(len(row)):
            a = row[i]
            if not a:
                continue
            if i not in pivots:
                pivots[i] = row
                break
            p = pivots[i]
            row = [p[i] * x - a * y for x, y in zip(row, p, strict=True)]
            common = gcd(*row)
            if common > 1:
                row = [x // common for x in row]
    return len(pivots)


def units(n):
    return [u for u in range(n) if gcd(u, n) == 1]


def factors(n):
    """Map each prime divisor to its full prime-power factor."""
    powers = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            powers[d] = powers.get(d, 1) * d
            n //= d
        d += 1
    if n > 1:
        powers[n] = n
    return powers


def phi(n):
    return prod(q - q // p for p, q in factors(n).items())


def centered(n, numerators):
    # Multiply the matrix in (1) by 2*n.
    return [[2 * (a * u % n) - n for a in numerators] for u in units(n)]


def gamma_ranks(xs):
    if any(not 0 < x < 1 for x in xs):
        raise ValueError("All Gamma arguments must be in (0,1)")
    n = lcm(*(x.denominator for x in xs))
    if n < 3:
        n *= 4
    rows = centered(n, [int(x * n) for x in xs])
    r = rank(rows)
    return r, rank(rows + [[1] * len(xs)]), 1 + r


def formal_relations(n):
    """Coefficient rows for reflection and prime multiplication modulo pi."""
    for a in range(1, n // 2 + 1):
        v = [0] * (n - 1)
        v[a - 1] += 1
        v[n - a - 1] += 1
        yield v
    for p in factors(n):
        m = n // p
        for a in range(1, m):
            v = [0] * (n - 1)
            v[p * a - 1] -= 1
            for b in range(a, n, m):
                v[b - 1] += 1
            yield v


def odd_quotient_count(n, generators):
    """Odd characters on U_n modulo the indicated generators, including n=1."""
    subgroup = {1 % n}
    for g in generators:
        t = 1 % n
        old = tuple(subgroup)
        while (t := t * g % n) not in subgroup:
            subgroup.update(x * t % n for x in old)
    if -1 % n in subgroup:
        return 0
    return phi(n) // (2 * len(subgroup))


def half_rank(n):
    powers = factors(n)
    r = 0
    full = True
    for k in range(len(powers) + 1):
        for subset in combinations(powers, k):
            m = n // prod(powers[p] for p in subset)
            lost = odd_quotient_count(m, subset)
            if k == 1 and lost:
                full = False
            r += (-1) ** k * lost
    return r, full


def check_denominator(n):
    group = units(n)
    expected = len(group) // 2
    all_rows = centered(n, range(1, n))
    assert rank(all_rows) == expected, n
    relations = list(formal_relations(n))
    assert rank(relations) == n - 1 - expected, n
    for v in relations:
        nz = [(i, a) for i, a in enumerate(v) if a]
        assert all(sum(a * row[i] for i, a in nz) == 0 for row in all_rows), n
    hodge = [[int(2 * (u * a % n) < n) for a in range(1, n) if 2 * a != n]
             for u in group]
    assert rank(hodge) == 1 + expected, n
    xs = [a for a in group if 2 * a < n]
    actual = rank(centered(n, xs))
    assert half_rank(n) == (actual, actual == expected), n
    return expected - actual


@cache
def shuffle(a, b):
    if not a or not b:
        return Counter({a + b: 1})
    result = Counter()
    for first, left, right in [(a[0], a[1:], b), (b[0], a, b[1:])]:
        for suffix, mult in shuffle(left, right).items():
            result[first + suffix] += mult
    return result


def partitions(n, bound):
    if n == 0:
        yield ()
    for i in range(min(n, bound), 0, -1):
        for rest in partitions(n - i, i):
            yield (i, *rest)


def check_shuffle(max_weight):
    leaders = set()
    for n in range(max_weight + 1):
        for parts in partitions(n, n):
            blocks = ["A" + "B" * (j - 1) for j in parts]
            counts = Counter({"": 1})
            for block in blocks:
                merged = Counter()
                for w, mult in counts.items():
                    for s, num in shuffle(w, block).items():
                        merged[s] += mult * num
                counts = merged
            leader = max(counts)
            assert leader == "".join(blocks) and leader not in leaders, parts
            assert counts[leader] == prod(factorial(v) for v in Counter(parts).values()), parts
            leaders.add(leader)
    return len(leaders)


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O to keep assertions enabled")
    losses = {n: loss for n in range(3, 97) if (loss := check_denominator(n))}
    assert losses[14] == 1 and losses[62] == 3
    assert all(x == y + z for x, y, z in centered(14, [1, 3, 5]))
    assert gamma_ranks([Fraction(a, 14) for a in (1, 3, 5)]) == (2, 3, 3)
    assert gamma_ranks([Fraction(1, 2)]) == (0, 1, 1)
    assert gamma_ranks([Fraction(1, 3), Fraction(2, 3)]) == (1, 2, 2)
    cross = [Fraction(a, q) for q in (3, 4, 5, 7) for a in units(q) if 2 * a < q]
    assert gamma_ranks(cross) == (7, 7, 8)
    assert rank(centered(840, [int(x * 840) for x in cross])) == 7
    print("N=3..96: full table, Hodge rows, formal relations and half-ranks OK")
    print("Deficient primitive half-tables (N:loss)", losses)
    print("Mixed denominators 3,4,5,7 and lift 420->840 OK")
    print("Shuffle leaders at weights 0..10:", check_shuffle(10))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("x", nargs="*", type=Fraction, help="Gamma arguments in (0,1)")
    parser.add_argument("--half", type=int, metavar="N", help="test all reduced a/N with a<N/2")
    args = parser.parse_args()
    if args.half is not None:
        if args.x or args.half < 3:
            parser.error("--half needs N >= 3 and no individual arguments")
        dimension, independent = half_rank(args.half)
        size = phi(args.half) // 2
        print(f"N={args.half}  size={size}  centered rank={dimension}  "
              f"loss={size - dimension}  full={independent}")
    elif args.x:
        relative, alone, together = gamma_ranks(args.x)
        print("Gamma rank over the field containing pi:", relative)
        print("Gamma rank without pi:", alone)
        print("Rank including pi:", together)
    else:
        verify()
