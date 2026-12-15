"""Order, coalescing divisor-sum chains, and optional 2850-smooth replay.

No third-party packages. The witness check is independent of the search and
of the previous sieve. For the smooth corollary use --replay with the three
previous chain certificates, optionally also --sieve path/to/sieve.tsv.
"""
import argparse
import json
import sys
from math import gcd, isqrt
from pathlib import Path

P = 2383
D = P**4
K = 7_460_607_329
Q = 481_172_000_374_611_170_532_419
HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def small_prime(t):
    return t >= 2 and all(t % j for j in range(2, isqrt(t)+1))


def F(t):
    return t*t+t+1


def verify_witness(q=Q, k=K):
    require(small_prime(P) and D == 32_247_508_758_721, "prime-power index")
    require(q == 2*k*D+1 and 1 < q < (D+1)**2, "size or progression")
    b = pow(3, D//P, q)
    require(pow(b, P, q) == 1 and gcd(b-1, q) == 1, "order at every prime divisor")
    # For each prime l | q, ord_l(3) = P^4, so l >= D+1 > sqrt(q).
    # This already proves q is prime, with no probable-prime test.
    require(q == Q and b == 17_766_998_319_560_482_103_190, "published witness")
    require(all(small_prime(t) for t in (31, 79, 331, 7)), "small primes")
    forced = (q, 31, 79, 331, 7)
    require(len(set(forced)) == 5 and all(t % 4 == 3 for t in forced), "Euler roles")
    require(F(q) % (31*79) == 0 and F(31) == 3*331, "first links")
    require(F(79) == 3*7**2*43 and F(331) == 3*7*5233, "last links")
    require(F(79)*F(331) % 7**3 == 0 and F(79)*F(331) % 7**4 != 0, "7-adic count")
    require(P**14 % D == P**15 % D == 0, "indices")
    return {"prime": q, "order": D, "k": k, "residue_one_level_lower": b,
            "gcd": gcd(b-1, q), "residue_at_order": pow(3, D, q),
            "q_mod_31": q % 31, "q_mod_79": q % 79, "incoming_at_7": 3,
            "allowed_at_7_if_all_five_are_ordinary": 2, "excluded_v2383_at_least": 4}


def enumerate_by_divisibility(forbidden):
    """Visit admissible integers by adjoining primes in nondecreasing order."""
    allowed = [p for p in range(2, 2851) if small_prime(p) and p not in forbidden]
    # These divisors ensure the search tree has finite depth.
    for p in allowed:
        require(any(p**e in forbidden for e in range(2, 32)), "unbounded valuation")
    children = {p: [n for n in forbidden if n % p == 0] for p in allowed}
    values = []

    def extend(m, lo):
        values.append(m)
        for i in range(lo, len(allowed)):
            p = allowed[i]
            v = m*p
            # Every newly violated divisibility condition must involve p.
            if all(v % d for d in children[p]):
                extend(v, i)

    extend(1, 0)
    return sorted(values)


def verify_smooth(base, sieve):
    sys.path.insert(0, str(base.resolve()))
    from verify_shared import replay
    from verify_weighted_prefix import A
    from smooth_products import surviving_products

    prior = replay(base, sieve)
    require(A == 261*10**18 and prior["after_weighted_bound"] == 14, "old bound")
    old = sorted([2383**j for j in range(7, 16)] +
                 [2579*2383**j for j in range(6, 11)])
    require(old == sorted(map(int, json.loads((base/"shared-candidates.json").read_text(
        encoding="utf8"))["values"])), "previous families")
    require(all(v % D == 0 for v in old), "candidate not covered")
    indices = {2, D}
    for stem in ("index", "smooth", "shared"):
        graph = json.loads((base/(stem+"-chains.json")).read_text(encoding="utf8"))
        indices.update(map(int, graph["roots"]))
        indices.update(map(int, graph.get("extra_indices", {})))
    primes = [p for p in range(2, 2851) if small_prime(p)]
    vals = enumerate_by_divisibility(indices)
    require(vals == sorted(v for v, _ in surviving_products(primes, indices)),
            "two enumerations disagree")
    require(len(vals) == 736 and vals[-1] == 2521**5*2557 == 260372406093854508757,
            "unexpected maximum or number of products")
    require(vals[-1] < A+1 and small_prime(2851), "smooth cutoff")
    return {"old_after_bound": len(old), "products_including_one_before_bound": len(vals),
            "largest_product": vals[-1], "excluded_A_at_most": A,
            "after_bound": 0, "least_possible_largest_prime_factor": 2851,
            "weighted_estimate": prior["weighted_estimate"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true", help="also prove the smooth corollary")
    parser.add_argument("--baseline", type=Path, default=HERE)
    parser.add_argument("--sieve", type=Path, help="original sieve.tsv, implies --replay")
    args = parser.parse_args()
    result = {"witness": verify_witness()}
    if args.replay or args.sieve:
        result["smooth"] = verify_smooth(args.baseline, args.sieve)
    print(json.dumps(result, indent=2))
