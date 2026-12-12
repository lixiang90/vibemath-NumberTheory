"""Three R-sources in W=1 and the unvisited high prime case in W=0.

Replay: python -B -S verify_research_round_20261212.py
Only --write-certificate needs SymPy, to discover some factor lists.
See five-high-components.md for the reduction and the infinite tails.
"""

import argparse
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations
import json
import sys
from math import gcd, isqrt, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
RESULT = ROOT / "research_round_20261212_certificate.json"
HINTS = ROOT / "research_round_20261212_factors.json"
CUTS = (10000, 30000, 100000, 200000)
T_LIMIT = 20000
CORE = F(1331, 675)
ABSENT = (7, 13, 19, 31, 37, 43, 61, 67)


def sieve(stop):
    flags = bytearray(b"\x01") * stop
    flags[:2] = b"\0\0"
    for p in range(2, isqrt(stop - 1) + 1):
        if flags[p]:
            flags[p*p::p] = bytes(len(range(p*p, stop, p)))
    return [p for p, flag in enumerate(flags) if flag]


PRIMES = sieve(max(CUTS))
SEEDS = [p for p in PRIMES if p >= 73]
T_PRIMES = [p for p in SEEDS if p % 3 == 2 and p < T_LIMIT]
TRIAL_MAX = 10**10


def R(x):
    return x*x + x + 1


def h(x, e):
    return F(x**(e+1)-1, (x-1)*x**e)


def limit(x):
    return F(x, x-1)


def ratio(x):
    return [x.numerator, x.denominator]


class Arithmetic:
    """The only external hints are sorted prime factors, with repetitions.

    A singleton list [n] above the trial bound requires a full n-1 Lucas
    proof. Every recursive use is on a smaller number.
    """

    def __init__(self, hints=None):
        self.build = hints is None
        self.hints = {} if self.build else hints
        self.used = set()

    @cache
    def factors(self, n):
        assert n >= 2
        if n <= TRIAL_MAX:
            m = n
            row = []
            for q in PRIMES:
                if q*q > m:
                    break
                while m % q == 0:
                    row.append(q)
                    m //= q
            if m > 1:
                row.append(m)
            return tuple(row)

        key = str(n)
        if self.build:
            from sympy import factorint
            self.hints[key] = sorted(int(q) for q, k in factorint(n).items()
                                     for _ in range(k))
        self.used.add(key)
        row = self.hints[key]
        assert row and row == sorted(row) and prod(row) == n
        assert all(type(q) is int and q >= 2 for q in row)
        if row != [n]:
            assert all(q < n and self.factors(q) == (q,) for q in set(row))
        else:
            # A unit of order n-1 implies n is prime.
            qs = set(self.factors(n-1))
            assert any(pow(g, n-1, n) == 1 and
                       all(pow(g, (n-1)//q, n) != 1 for q in qs)
                       for g in range(2, 1001)), n
        return tuple(row)

    @cache
    def targets(self, y):
        # No divisor of y can be an absent prime, even if B is unknown.
        if gcd(y, prod(ABSENT)) != 1:
            return ()
        row = tuple(sorted(set(self.factors(y))))
        assert all(r >= 73 and r % 3 == 1 for r in row)
        return row


@cache
def kernel(y):
    """If y is a positive power of one prime >=73, return that prime.

    The fallback may be composite. It is only used conditionally, and a
    failed Fermat test can disprove it. Never certify primality this way.
    """
    assert y > 1
    base = y
    for k in PRIMES:
        if 73**k > base:
            break
        while 73**k <= base:
            lo, hi = 73, 1 << ((base.bit_length()+k-1)//k)
            while lo+1 < hi:
                mid = (lo+hi)//2
                if mid**k <= base:
                    lo = mid
                else:
                    hi = mid
            if lo**k != base:
                break
            base = lo
    if base >= 73 and base % 3 == 1 and pow(2, base-1, base) == 1:
        return base
    return None


def residual(x, nodes, b):
    y = R(x)
    for q in (3, *nodes, b):
        if q is None:
            continue
        while y % q == 0:
            y //= q
    return y


def trace(p, b, arith):
    """Force R with B=b. There are three other available 1 mod 3 nodes."""
    assert p != b
    nodes = {p} if p % 3 == 1 else set()
    queue = [p]
    for x in queue:
        y = residual(x, nodes, b)
        if y == 1:
            continue
        free = 3-len(nodes)
        if free == 0:
            return None
        if free == 1:
            r = kernel(y)
            if r is None:
                return None
            new = (r,)
        else:
            new = arith.targets(y)
            if not new or len(new) > free:
                return None
        nodes.update(new)
        queue.extend(new)
    return tuple(queue)


def first_hits(p, arith):
    """All possible first encounters with B. Re-run each from p afterwards."""
    nodes = {p} if p % 3 == 1 else set()
    queue = [p]
    candidates = set()
    for x in queue:
        y = residual(x, nodes, None)
        if y == 1:
            continue
        free = 3-len(nodes)
        if free == 0:
            r = kernel(y)  # only B could receive the entire remainder
            if r is not None:
                candidates.add(r)
            return candidates
        new = arith.targets(y)
        if not new or len(new) > free+1:
            return candidates
        candidates.update(new)
        if len(new) > free:
            return candidates
        nodes.update(new)
        queue.extend(new)
    # A closed block with no B would invalidate this reduction.
    raise AssertionError(("uncovered seed", p, queue))


def initial_index(arith):
    index = defaultdict(dict)
    trials = 0
    for p in SEEDS:
        if p >= CUTS[0]:
            break
        for b in sorted(first_hits(p, arith)):
            trials += 1
            forced = trace(p, b, arith)
            if forced:
                index[b][p] = forced
    return index, trials


def tail(a, b, cut):
    """Upper bound on sum log h(p^2) for p>=cut, R(p)=A^i B^j.

    A>=a, B>=b. The two axes and the positive quadrant are disjoint.
    Each early term costs at most 1/(cut-1). Sum all later terms.
    """
    x, y = isqrt(a), isqrt(b)

    def row(m, step):
        total = F()
        while m < cut+1:
            total += F(1, cut-1)
            m *= step
        return total + limit(step)/(m-2)

    total = row(x, x) + row(y, y)
    m = x*y
    while m < cut+1:
        total += row(m, y)
        m *= x
    return total + limit(x)*limit(y)/(m-2)


def upper(b, small, cut):
    # Allow three R-sources, up to six ordinary primes hitting ordinary
    # targets, and one additional high prime >= cut in W=0. In W=1
    # there are just two ordinary targets, and A is itself an R-source.
    ones = [p for p in small if p % 3 == 1]
    assert len(ones) <= 3
    mass = tail(min(ones, default=cut), b, cut)
    assert 0 < mass < 1
    return (CORE*limit(b)*prod(map(limit, small))
            * limit(cut)**(10-len(ones))/(1-mass))


def options(b, rows, cut):
    """Return an overcover of the possible exact small subsets and T.

    None for T means the entire subset is carried forward. In particular
    T_LIMIT is not an assumption on T.
    """
    cases = []
    for size in range(len(rows)+1):
        for small in combinations(sorted(rows), size):
            forced = {q for p in small for q in rows[p]}
            if any(q < cut and q not in small for q in forced):
                continue
            lo = h(3, 4)*h(5, 1)*h(b, 4)*prod(h(p, 2) for p in forced)
            hi = upper(b, small, cut)
            if lo*h(11, 4) >= 2 or hi*limit(83) < 2:
                continue
            if hi*limit(T_LIMIT) >= 2:
                cases.append({"B": b, "small": list(small), "T": None})
                continue
            choices = []
            for t in T_PRIMES:
                if hi*limit(t) < 2:
                    break
                if t in small:
                    continue
                # A is not a supplier of 5 or 11. For 11 we still
                # need a supplier beyond the two units from 3^4.
                if pow(b, 5, 11) != 1 and pow(t, 5, 11) != 1:
                    continue
                can_use_11 = t == 3221 or 3221 in small
                if not can_use_11 and b % 5 != 1 and t % 5 != 1:
                    continue
                if lo*h(11, 4 if can_use_11 else 6)*h(t, 4) < 2:
                    choices.append(t)
            if choices:
                cases.append({"B": b, "small": list(small), "T": choices})
    return cases


def stages(arith):
    cut = CUTS[0]
    universal = upper(cut, (), cut)*limit(83)
    assert universal < 2
    index, trials = initial_index(arith)
    base_set = sorted({p for p in SEEDS if p < cut and p % 3 == 1} | set(index))
    info = {"all_large_upper": ratio(universal), "first_hit_trials": trials,
            "initial_B_count": len(base_set),
            "small_closures": [[b, p, list(seq)] for b in sorted(index)
                               for p, seq in sorted(index[b].items())]}
    history = []
    for i, cut in enumerate(CUTS):
        incoming = len(base_set)
        extra = []
        count = 0
        if i:
            more = [p for p in SEEDS if CUTS[i-1] <= p < cut]
            for b in base_set:
                for p in more:
                    if p == b:
                        continue
                    count += 1
                    forced = trace(p, b, arith)
                    if forced:
                        index[b][p] = forced
                        extra.append([b, p, list(forced)])
        cases = [row for b in base_set for row in options(b, index[b], cut)]
        # Revisit every subset at the finer cut, even on retained B's.
        base_set = sorted({row["B"] for row in cases})
        history.append({"cut": cut, "seed_count": sum(p < cut for p in SEEDS),
                        "incoming_B": incoming, "added_traces": count,
                        "new_survivors": extra, "remaining_B": len(base_set),
                        "cases": cases})
    info["stages"] = history
    return info, cases


# Each witness divides the indicated mandatory layer of T but is absent.
MISSING = {2711: 60127, 2861: 23, 3041: 353, 3191: 13399,
           3221: 3389, 3371: 23, 3491: 23}


def five(x):
    return x**4 + x**3 + x*x + x + 1


def last_cases(cases, arith):
    closed = []
    for row in cases:
        b, small = row["B"], row["small"]
        assert row["T"] and 3221 not in small
        for t in row["T"]:
            if b == 73:
                # Only T can make up a_11 - 2. If its order is five,
                # v_11(sigma) = 1 + v_11(n_T) on these rows.
                assert not small and pow(b, 5, 11) != 1
                assert pow(t, 5, 11) == 1
                if t % 11 != 1:
                    assert five(t) % 11 == 0 and five(t) % 121 != 0
                layer = 11
                if t == 3221:
                    # T also supplies 5, so a_11 cannot be 4.
                    assert t % 11 != 1 and t % 5 == 1
                    layer = 121
                r = MISSING[t]
                assert r < CUTS[-1] and r not in (3, 5, 11, b, t)
                assert arith.factors(r) == (r,)
                assert pow(t, layer, r) == 1 and pow(t, layer//11, r) != 1
                closed.append({"B": b, "T": t, "source": t,
                               "mandatory_index_divisor": layer, "missing_prime": r})
            else:
                assert b == 19441 and t == 101 and small == [241]
                sources = [x for x in [b, t] if x % 5 == 1]
                assert sources == [b, t]
                for x in sources:
                    assert five(x) % 31 == 0
                    closed.append({"B": b, "T": t, "source": x,
                                   "mandatory_index_divisor": 5, "missing_prime": 31})
    return closed


def recompute(arith):
    assert PRIMES[-1]**2 > TRIAL_MAX
    assert R(11) == 7*19 and h(3, 4)*h(5, 1)*h(11, 2)*h(7, 2) > 2
    assert h(3, 4)*h(5, 1)*h(11, 4)*h(71, 2) > 2
    assert CORE == h(3, 4)*h(5, 1)*limit(11)
    assert [p for p in PRIMES if p < 73 and p % 3 == 1] == list(ABSENT)
    assert T_PRIMES[0] == 83 and five(11) == 5*3221 and 3221 in SEEDS
    info, cases = stages(arith)
    assert cases
    closed = last_cases(cases, arith)
    assert arith.used == set(arith.hints)
    bound = R(SEEDS[-1])
    for _ in range(3):
        bound = R(bound)//3
    return {"model": "t=4,q^alpha=5,K=5,m=2",
            "direct_lemma_assumes": "A supplies neither 5 nor 11 and, in W0 only, is large and unreachable from small ordinary primes",
            "integer_factor_rows": len(arith.used), **info,
            "last_obstructions": closed,
            "excluded_W1_with_20261120": True,
            "W0_nonsupplier": {"cut": CUTS[-1], "max_edges": 4,
                               "upper": bound, "upper_bits": bound.bit_length()},
            "entire_m2_excluded": False, "global_finiteness_proved": False,
            "global_nonexistence_proved": False}


def replay_prior():
    # The historical verifiers import one another by their original module names.
    sys.path.insert(0, str(ROOT / "prior"))
    try:
        import verify_research_round_20261120 as prior
        previous = prior.recompute()
    finally:
        sys.path.pop(0)
    assert previous == json.loads(prior.CERTIFICATE.read_text(encoding="utf8"))
    assert previous["model"] == "t=4,q^alpha=5,K=5,m=2,W=1"
    assert previous["remaining_linear_index"] == "3*ell with prime ell >= 13"
    assert previous["excluded_n_A"] == [15, 21, 33]


def main():
    if not __debug__:
        raise RuntimeError("Assertions are required. Run without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-certificate", action="store_true")
    parser.add_argument("--lemma-only", action="store_true",
                        help="Check just the new non-supplier lemma.")
    args = parser.parse_args()
    if not args.lemma_only:
        replay_prior()
    hints = None if args.write_certificate else json.loads(HINTS.read_text(encoding="utf8"))
    arith = Arithmetic(hints)
    result = recompute(arith)
    if args.write_certificate:
        HINTS.write_text(json.dumps(arith.hints, sort_keys=True) + "\n", encoding="utf8")
        RESULT.write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    elif result != json.loads(RESULT.read_text(encoding="utf8")):
        raise SystemExit("Certificate differs from replay.")
    for row in result["stages"]:
        print(f"cut {row['cut']}: {row['incoming_B']} -> {row['remaining_B']} B values")
    print(f"Verified {len(result['last_obstructions'])} final source exclusions.")
    print("W=0 non-supplier reachability verified. W=0 remains open.")
    print("Non-supplier lemma only." if args.lemma_only else
          "W=1 excluded in the stated model. Global existence remains open.")


if __name__ == "__main__":
    main()
