"""Independent numerical cross-check of the December proof (requires SymPy).

No code or factor tables from the main checker are imported. Branch on B
when a new target appears, and sum a rectangle plus two infinite strips.
"""

import json
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import gcd, isqrt, prod
from pathlib import Path

import sympy as sp


def primes(low, high):
    return list(map(int, sp.primerange(low, high)))


def output(p):
    return (p**3-1)//(p-1)


@cache
def factors(x):
    return frozenset(map(int, sp.factorint(x)))


@cache
def single(x):
    power = sp.perfect_power(x)
    q = int(power[0]) if power else x
    return q if sp.isprime(q) else None


def visitor(seed, receiver=None):
    """Compute possible B and all forced vertices by recursive assignment."""
    def visit(pending, assigned, b):
        support = assigned | ({b} if b else set())
        y = 1
        for p in pending:
            y *= output(p)
        for q in support | {3}:
            while y % q == 0:
                y //= q
        if y == 1:
            assert b is not None, ("closed without B", seed, assigned)
            yield b, assigned | {seed}
            return
        if gcd(y, 7*13*19*31*37*43*61*67) > 1:
            return
        free = 3-len(assigned)+int(b is None)
        if free == 0:
            return
        if free == 1:
            q = single(y)
            if not q:
                return
            new = {q}
        else:
            new = factors(y)
        if len(new) > free:
            return
        assert all(q >= 73 and q % 3 == 1 for q in new)
        if b is None:
            for r in new:
                others = new-{r}
                yield from visit(others, assigned | others, r)
        if len(assigned | new) <= 3:
            yield from visit(new, assigned | new, b)

    assigned = {seed} if seed % 3 == 1 else set()
    return dict(visit({seed}, assigned, receiver))


def lim(p):
    return F(p, p-1)


@cache
def mass(a, b, cut):
    # Sum 0<=i,j<9 pointwise. The complement is i>=9 OR (i<9 and j>=9).
    x, y = isqrt(a), isqrt(b)
    n = 9
    v = sum(F(1, max(cut-1, x**i*y**j-2)) for i, j in product(range(n), repeat=2)
            if i+j)
    v += lim(x)*lim(y)/(x**n-2)
    v += lim(y)*sum(F(1, x**i*y**n-2) for i in range(n))
    assert 0 < v < 1
    return v


def bounds(b, chosen, forced, cut):
    one = [p for p in chosen if p % 3 == 1]
    m = mass(min(one + [cut]), b, cut)
    high = F(121, 81)*F(6, 5)*F(11, 10)*lim(b)
    high *= prod(map(lim, chosen))*lim(cut)**(10-len(one))/(1-m)
    low = F(121, 81)*F(6, 5)*F(sum(b**k for k in range(5)), b**4)
    low *= prod(F(output(p), p**2) for p in forced)
    return low, high


TS = [t for t in primes(73, 20000) if t % 3 == 2]


def cases(b, table, cut):
    for i in range(len(table)+1):
        for subset in combinations(sorted(table), i):
            forced = set().union(*(table[q] for q in subset))
            if {q for q in forced if q < cut} != set(subset):
                continue
            lower, upper = bounds(b, subset, forced, cut)
            if upper*lim(83) < 2 or lower*F(16105, 14641) >= 2:
                continue
            if upper*lim(20000) >= 2:
                yield subset, None
                continue
            choices = []
            for t in TS:
                if upper*lim(t) < 2:
                    break
                if t in forced:
                    continue
                if all(sp.n_order(x, 11) % 2 == 0 for x in (b, t)):
                    continue
                can5 = 3221 in forced or t == 3221
                if not can5 and b % 5 != 1 and t % 5 != 1:
                    continue
                k = 4 if can5 else 6
                if lower*F(11**(k+1)-1, 10*11**k)*F(t**5-1, (t-1)*t**4) < 2:
                    choices.append(t)
            if choices:
                yield subset, choices


def main():
    if not __debug__:
        raise RuntimeError("Do not run this cross-check with -O.")
    path = Path(__file__).with_name("research_round_20261212_certificate.json")
    cert = json.loads(path.read_text(encoding="utf8"))
    assert bounds(10000, [], [], 10000)[1]*lim(83) < 2
    index = {}
    for p in primes(73, 10000):
        for b, closure in visitor(p).items():
            index.setdefault(b, {})[p] = closure
    saved = {(b, p): set(seq) for b, p, seq in cert["small_closures"]}
    assert {(b, p): seq for b in index for p, seq in index[b].items()} == saved
    bases = set(index) | {p for p in primes(73, 10000) if p % 3 == 1}
    prev = 10000
    for cut, stage in zip((10000, 30000, 100000, 200000), cert["stages"], strict=True):
        assert cut == stage["cut"]
        for p in primes(prev, cut):
            for b in bases-{p}:
                assert not visitor(p, b), (p, b)
        remaining = {(b, small): ts for b in bases for small, ts in
                     cases(b, index.get(b, {}), cut)}
        recorded = {(r["B"], tuple(r["small"])): r["T"] for r in stage["cases"]}
        for key, ts in remaining.items():
            assert key in recorded
            assert recorded[key] is None or (ts is not None and set(ts) <= set(recorded[key]))
        bases = {b for b, small in remaining}
        print(f"Independent cut {cut}, {len(bases)} B values", flush=True)
        prev = cut
    assert remaining == recorded
    witnesses = {(r["B"], r["T"], r["source"]): r for r in cert["last_obstructions"]}
    for (b, small), ts in remaining.items():
        for t in ts:
            if b == 73:
                assert not small and sp.n_order(b, 11) % 2 == 0
                d = int(sp.n_order(t, 11))
                assert d in (1, 5)
                base = 0 if d == 1 else sp.multiplicity(11, t**d-1)
                if t == 3221:
                    assert d == 5 and t % 5 == 1
                k = (4 if t == 3221 else 2)-base
                r = witnesses[b, t, t]["missing_prime"]
                assert sp.isprime(r) and r < prev and r not in (3, 5, 11, b, t)
                assert sum(pow(t, j, r) for j in range(11**k)) % r == 0
            else:
                assert b == 19441 and t == 101 and small == (241,)
                assert all(sp.n_order(x, 31) == 5 for x in (b, t))
    print("Independent closure and final witnesses verified.")


if __name__ == "__main__":
    main()
