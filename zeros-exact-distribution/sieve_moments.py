"""Exact finite checks for the independent residue model and centered moments (IX)."""
from collections import Counter
from fractions import Fraction as F
from math import comb, gcd, prod


def simulate(offsets, bands, modulus, start, length):
    primes = sum(bands, ())
    assert all(gcd(modulus, p) == 1 for p in primes)
    d = len(offsets)
    all_bits = (1 << d) - 1
    # For a uniform class there are p-d ways to miss all offsets, one to hit each.
    states = Counter({all_bits: 1})
    for p in primes:
        assert len({i % p for i in offsets}) == d
        nxt = Counter()
        for mask, count in states.items():
            nxt[mask] += count*(p-d)
            for i in range(d):
                nxt[mask & ~(1 << i)] += count
        states = nxt
    den = prod(primes)
    assert sum(states.values()) == den

    def joint(mask):
        return sum(c for m, c in states.items() if m & mask == mask)

    probs = [F(joint(mask), den) for mask in range(1 << d)]
    for i, p0 in enumerate(probs):
        assert p0 == F(prod(p-i.bit_count() for p in primes), den)
        for j in range(1 << d):
            if not i & j:
                assert probs[i | j] <= p0*probs[j]

    actual = Counter()
    pattern_cache = {}
    for i in range(length):
        n = start + modulus*i
        hits = tuple(tuple(sum(1 << j for j, t in enumerate(offsets) if (n+t) % p == 0)
                           for p in band) for band in bands)
        if hits not in pattern_cache:
            surviving = all_bits
            for row in hits:
                for mask in row:
                    surviving &= ~mask
            pattern_cache[hits] = surviving
        actual[pattern_cache[hits]] += 1

    # Verify Bonferroni bracketing for every possible list of hit counts per band.
    from itertools import product
    for counts in product(*(range(len(band)+1) for band in bands)):
        upper = [1-c+comb(c, 2) for c in counts]
        slack = [comb(c, 3) for c in counts]
        diff = prod(upper)-int(not any(counts))
        assert 0 <= diff <= sum(v*prod(upper[:i]+upper[i+1:]) for i, v in enumerate(slack))

    obs = [F(sum(c for a, c in actual.items() if a & i == i), length) for i in range(1 << d)]
    mu = d*probs[1]
    eps = max(abs(p-q) for p, q in zip(probs, obs))
    print("offsets", d, "period", den, "length", length, "mu", mu)
    print("worst joint error", eps, float(eps))
    print("model counts", sorted(Counter({k: sum(c for a, c in states.items() if a.bit_count() == k)
                                         for k in range(d+1)}).items()))
    for k in range(1, 4):
        ideal = sum(c*(a.bit_count()-mu)**(2*k) for a, c in states.items())/den
        measured = sum(c*(a.bit_count()-mu)**(2*k) for a, c in actual.items())/length
        assert abs(ideal-measured) <= eps*(d+mu)**(2*k)
        if length == den:
            assert eps == 0 and ideal == measured
        print("moment", 2*k, "model %.9f measured %.9f" % (ideal, measured))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    simulate((-2, -1, 1, 2), ((11, 13), (17, 19)), 30, 17, 11*13*17*19)
    simulate((-4, -3, -2, -1, 1, 2, 3, 4), ((17, 19, 23), (29, 31, 37)), 30, 17, 4096)
