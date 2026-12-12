"""Independent stdlib replay of exceptional receiver inversion records.

Derived P and B are used only conditionally: an actual exceptional chain makes
them prime. Every closure is a necessary arithmetic failure under that condition.
The checker does not import the discovery module or invoke a factoring engine.
"""
from collections import Counter
from math import gcd, isqrt, prod
from pathlib import Path
import copy
import json

from verify_opn_branch_sieve import prime64

ROOT = Path(__file__).resolve().parent


def valuation(n, q):
    e = 0
    while n % q == 0:
        n //= q
        e += 1
    return e


def exact_order(A, B, row):
    d = row["order"]
    fs = {int(p): e for p, e in row["order_factors"].items()}
    assert all(p < 2**64 and prime64(p) and e >= 1 for p, e in fs.items())
    assert prod(p**e for p, e in fs.items()) == d
    assert (B-1) % d == 0 and pow(A, d, B) == 1
    assert all(pow(A, d//p, B) != 1 for p in fs)
    return d, fs


def verify_chain_case(receiver, role, minimum_A, row):
    e = row["e"]
    assert e in (1, 2) and row["closed"] is True
    rule = row["rule"]
    if role == "A":
        A = receiver
        if rule == "receiver_residue_violation":
            assert A % 3 != 1
            return
        assert A % 3 == 1
        P = (A*A+A+1)//3
        value = (P*P+P+1)//3
        if rule == "forward_nonsquare":
            assert e == 2 and row["value"] == value
            root = row["floor_sqrt"]
            assert root*root < value < (root+1)**2
            return
        B = value if e == 1 else isqrt(value)
        assert B**e == value
    else:
        assert role == "B"
        B = receiver
        discriminant = 12*B**e-3
        root = isqrt(discriminant)
        if rule == "inverse_nonsquare" and row["stage"] == "P":
            assert row["discriminant"] == discriminant
            assert row["floor_sqrt"] == root and root*root < discriminant < (root+1)**2
            return
        assert root*root == discriminant
        P = (root-1)//2
        discriminant = 12*P-3
        root = isqrt(discriminant)
        if rule == "inverse_nonsquare" and row["stage"] == "A":
            assert row["P"] == P and row["discriminant"] == discriminant
            assert row["floor_sqrt"] == root and root*root < discriminant < (root+1)**2
            return
        assert root*root == discriminant
        A = (root-1)//2
    assert row["A"] == A and row["P"] == P and row["B"] == B
    assert A*A+A+1 == 3*P and P*P+P+1 == 3*B**e
    if rule == "chain_scope_violation":
        assert A < minimum_A or any(x % 3 != 1 for x in (A, P, B))
        return
    assert A >= minimum_A and all(x % 3 == 1 for x in (A, P, B))
    if rule == "chain_size_violation":
        # e=2 gives B~P/sqrt(3)<P. Only A<P and A<B are valid necessary bounds.
        assert not (A < P and A < B) or len({A, P, B}) != 3
        return
    assert A < P and A < B and len({A, P, B}) == 3
    if rule == "composite_chain_target":
        target = {"A": A, "P": P, "B": B}[row["target"]]
        divisor = row["factor"]
        assert 1 < divisor < target and target % divisor == 0
        return
    n = B-1
    if rule == "noncoprime_prime_targets":
        assert gcd(A, B) != 1
        return
    if rule == "fermat_failure":
        assert pow(A, n, B) != 1
        return
    # Conditional on the exceptional chain B is prime, so its order divides B-1.
    assert gcd(A, B) == 1 and pow(A, n, B) == 1
    if rule == "even_order":
        assert pow(A, n//2**valuation(n, 2), B) != 1
    elif rule == "no_three_in_Bminus1":
        assert n % 3 != 0
    elif rule == "order_coprime_three":
        assert n % 3 == 0 and pow(A, n//3**valuation(n, 3), B) == 1
    elif rule == "excess_three_order":
        assert n % 3 == 0 and pow(A, 3*(n//3**valuation(n, 3)), B) != 1
    elif rule == "nonthree_prime_square_order":
        q = row["q"]
        assert q not in (2, 3) and prime64(q)
        vq = valuation(n, q)
        assert vq >= 2 and pow(A, (n//q**vq)*q, B) != 1
    elif rule == "coprime_nonthree_blocks":
        blocks = row["blocks"]
        assert len(blocks) == 2 and gcd(*blocks) == 1
        for block in blocks:
            assert block > 1 and gcd(block, 6) == 1 and n % block == 0
            assert pow(A, n//block, B) != 1
    elif rule == "incompatible_exact_order":
        d, factors = exact_order(A, B, row)
        ell = d//3 if d % 3 == 0 else 0
        if ell >= 2**64:
            # Its complete order factorization already has only <2^64 primes.
            assert sum(v - (1 if p == 3 else 0) for p, v in factors.items()) != 1
        else:
            assert ell < 5 or ell % 2 == 0 or not prime64(ell)
    elif rule in ("primitive_valuation_degree_gap", "primitive_valuation_exact_gap"):
        d, _ = exact_order(A, B, row)
        ell, v = row["ell"], row["valuation"]
        assert ell >= 5 and prime64(ell) and d == 3*ell and v >= 1
        assert pow(A, d, B**v) == 1 and pow(A, d, B**(v+1)) != 1
        if rule == "primitive_valuation_degree_gap":
            assert 2*ell-2 >= 4*v+1
            # H>A^(2ell-2)/3>A^(4v)>B^v, since B<A^4 and A>=73.
            assert B < A**4
        else:
            H = (A**(2*ell)+A**ell+1)//(A*A+A+1)
            assert row["H"] == H and H != B**v
    else:
        raise AssertionError("unsupported or open closure: " + rule)


def verify_record(record):
    assert record["role"] in ("A", "B") and record["minimum_A"] == 10000
    assert record["receiver"] > 1 and record["closed"] is True
    assert [r["e"] for r in record["cases"]] == [1, 2]
    for row in record["cases"]:
        verify_chain_case(record["receiver"], record["role"], 10000, row)


def verify_pool(pool_data, data):
    pool = sorted(set(pool_data["prime_pool"]) | set(pool_data.get("blocks", [])))
    assert data["model"] == "exceptional pure chain,A>=10000"
    assert data["receiver_pool_size"] == len(pool) == 796
    expected = []
    for receiver in pool:
        if receiver % 3 != 1:
            continue
        if receiver >= 10000:
            expected.append((receiver, "A"))
        if receiver > 19000000:
            expected.append((receiver, "B"))
    assert [(r["receiver"], r["role"]) for r in data["records"]] == expected
    assert data["all_records_closed"] is True
    for record in data["records"]:
        verify_record(record)
    counts = dict(Counter(c["rule"] for record in data["records"] for c in record["cases"]))
    assert data["rule_counts"] == counts
    return {"verified": True, "receiver_pool_size": len(pool), "role_records": len(expected),
            "A_role_records": sum(role == "A" for _, role in expected),
            "B_role_records": sum(role == "B" for _, role in expected),
            "e_branches_closed": 2*len(expected), "rule_counts": counts,
            "derived_primality_assumed_only_conditionally": True,
            "imposed_unknown_exponent_ceiling": None,
            "pool_covers_all_exceptional_chains_reproved_here": False}


def main():
    pool = json.loads((ROOT / "research_round_20261024d_exception_cover_factors.json").read_text())
    data = json.loads((ROOT / "research_round_20261024d_exception_inverse_pool.json").read_text())
    result = verify_pool(pool, data)
    checks = {}
    for name, mutate in (
        ("missing_role_record", lambda x: x["records"].pop()),
        ("missing_e_branch", lambda x: x["records"][0]["cases"].pop()),
        ("forged_composite_witness", lambda x: next(c for r in x["records"] for c in r["cases"] if c["rule"] == "composite_chain_target").update(factor=1)),
        ("false_prime_chain_closed", lambda x: next(c for r in x["records"] for c in r["cases"] if c["rule"] == "even_order").update(rule="order_coprime_three")),
    ):
        bad = copy.deepcopy(data)
        mutate(bad)
        rejected = False
        try:
            verify_pool(pool, bad)
        except AssertionError:
            rejected = True
        assert rejected, name
        checks[name] = "rejected"
    result["negative_checks_passed"] = len(checks)
    (ROOT / "research_round_20261024d_exception_inverse_verified.json").write_text(json.dumps(result, indent=2)+"\n")
    (ROOT / "research_round_20261024d_exception_inverse_negative_checks.json").write_text(json.dumps(checks, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
