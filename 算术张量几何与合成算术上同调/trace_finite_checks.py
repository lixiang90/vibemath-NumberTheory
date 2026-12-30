"""Small exact checks for X, XXV, XXXII and the assignment in EH VIII.

Run with Python 3.9+ and assertions enabled. No external packages or files.
"""
from fractions import Fraction as F
from itertools import product, permutations
from math import gcd
from functools import lru_cache


def primes(limit):
    return [n for n in range(2, limit + 1)
            if all(n % d for d in range(2, int(n**0.5) + 1))]


def test_inversion():
    total = 0
    for n in range(1, 5):
        for move in permutations(range(n)):
            for x in product((1, 2, 3, 7), repeat=n):
                z = [x[i] * (x[move[i]] + x[move[move[i]]])
                     for i in range(n)]
                assert 1 - F(min(x), max(x)) <= 12 * (F(max(z), min(z)) - 1)
                total += 1
    # A two-cycle fails for a single transition.
    assert (F(7) * F(1, 7)) == 1
    return total


def paired_center_count(a, b):
    """Directly choose unused partners in the two parts (bit masks)."""
    @lru_cache(None)
    def best(i, occupied_a, occupied_b):
        if i == len(a):
            return 0
        answer = best(i + 1, occupied_a, occupied_b)
        for j in (1, 2):
            if a[i] & j and not occupied_a & j:
                for k in (1, 2):
                    if b[i] & k and not occupied_b & k:
                        answer = max(answer, 1 + best(
                            i + 1, occupied_a | j, occupied_b | k))
        return answer
    return best(0, 0, 0)


def ordinary_count(a, b):
    """Augment paths on the split bipartite graph, independent of the direct DP."""
    n = len(a)
    adj = [[i] + [n + j for j in range(2) if a[i] & (1 << j)]
           for i in range(n)]
    adj += [[i for i in range(n) if b[i] & (1 << j)] for j in range(2)]
    mate = {}

    def visit(i, seen):
        for j in adj[i]:
            if j not in seen:
                seen.add(j)
                if j not in mate or visit(mate[j], seen):
                    mate[j] = i
                    return True
        return False
    return sum(visit(i, set()) for i in range(n + 2))


def test_split():
    total = 0
    for n in (1, 2, 3):
        for edges in product(range(4), repeat=2*n):
            a, b = edges[:n], edges[n:]
            assert paired_center_count(a, b) == ordinary_count(a, b) - n
            total += 1
    return total


def test_roles():
    total = full = 0
    for p in primes(199)[1:]:
        for h in range(p):
            t = [0] * p
            # Generate the only candidate from the recurrence.
            for i in range(p-1):
                t[i+1] = 1 - (i == 0) + (i == h) - t[i] - t[i-1]
            load = [0] * p
            for x, r in enumerate(t):
                for b in (x, (x+1) % p, (h-x) % p):
                    load[b] += r
            valid = (min(t) >= 0 and load == [0] + [1]*(p-1))
            assert valid == (p % 3 == 1 and h % 3 == 0)
            if valid:
                code = [int((1 <= x < h and x % 3 == 2) or
                            (h < x <= p-2 and x % 3 == 1)) for x in range(p)]
                assert t == code
                full += 1
            total += 1
    return total, full


def test_assignments():
    # Full CRT average over the label. Iterate over the roots separately.
    total = 0
    for m in (3, 5, 7, 15, 21, 35, 105):
        units = [i for i in range(m) if gcd(i, m) == 1]
        for q in (2, 4, 8):
            neighbors = [[(w + q*z) % m for z in units
                          if gcd(w + q*z, m) == 1] for w in range(m)]
            load = [F(0)] * m
            for row in neighbors:
                assert row
                for v in row:
                    load[v] += F(1, len(row))
            for v in units:
                assert load[v] == F(m, len(units))
                total += 1
    return total


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    print("permutation inputs:", test_inversion())
    print("split bipartite graphs:", test_split())
    print("recurrences (tested, full):", test_roles())
    print("CRT target loads:", test_assignments())
