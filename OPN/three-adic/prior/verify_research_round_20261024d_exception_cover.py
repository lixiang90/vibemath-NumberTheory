"""Independent stdlib replay of the complete W1 pure-chain receiver cover.

Checks every ordinary start, every possible high-target break integer, their
complete factorization, all prime certificates, the exact infinite-tail quota,
and every forward/inverse receiver branch. No new factoring/search is used.
"""
from fractions import Fraction as F
from math import gcd, isqrt, prod
from pathlib import Path
import hashlib
import json

from verify_opn_branch_sieve import prime64
from verify_remaining_k4 import replay, delta

ROOT = Path(__file__).resolve().parent


def verify_cover(data, check_inverse=True):
    assert data["model"] == "t=4,q^alpha=5,K=5,m=2,W=1,exceptional_linear_pure_chain"
    assert data["imposed_unknown_exponent_ceiling"] is None
    assert data["entire_W1_excluded"] is False
    from research_round_20261024d_linear import verify as verify_linear
    lower_source_path = ROOT / "research_round_20261024d_linear.json"
    lower_source_result = verify_linear(json.loads(lower_source_path.read_text()))
    assert lower_source_result["exceptional_source_necessary_lower"] == 10000
    assert data["cut"] == 3001 and data["ordinary_limit"] == 2
    assert data["small_tail_count"] == 5
    assert data["required_total_occupation_split"] == [1, 2]
    # The C_total=1 vs C_total>=2 quota split is proved in the note.
    A, B = data["minimum_A"], data["minimum_B"]
    P, r = data["minimum_P"], data["minimum_forced_ordinary2_r"]
    assert A == 10000 and B == 19000000
    assert P == (A*A+A+1)//3 == 33336667 and r == P-A-1 == 33326666
    assert 27*B*B < A**4
    mass = delta(isqrt(A), isqrt(B))
    finite = F(1331,675)*F(83,82)*F(A,A-1)*F(B,B-1)
    finite *= F(P*P+P+1,P*P)*F(r,r-1)*F(3001,3000)**5
    upper = finite/(1-mass)
    assert data["quota"] == {"mass": [mass.numerator,mass.denominator],
                             "finite": [finite.numerator,finite.denominator],
                             "upper": [upper.numerator,upper.denominator]}
    assert upper < 2
    large = set()
    for node in data["prime_nodes"]:
        n = node["p"]
        fs = {int(p):e for p,e in node["p_minus_1_factors"].items()}
        assert n >= 2**64 and all(e >= 1 and prime64(p) for p,e in fs.items())
        assert prod(p**e for p,e in fs.items()) == n-1
        assert set(map(int,node["bases"])) == set(fs)
        for p in fs:
            a = node["bases"][str(p)]
            assert 1 < a < n and pow(a,n-1,n) == 1
            assert gcd(pow(a,(n-1)//p,n)-1,n) == 1
        assert n not in large
        large.add(n)
    assert len(large) == 7
    rows = data["rows"]
    assert [row["p"] for row in rows] == [p for p in range(73,3001) if prime64(p)]
    assert len(rows) == 410
    assert all(not row.get("unresolved") and replay(row,(),limit=2)[0] for row in rows)
    outputs = sorted({step["sigma"] for row in rows for step in row["trace"]})
    assert data["output_integers"] == outputs and len(outputs) == 691
    assert [row["n"] for row in data["decompositions"]] == outputs
    pool = set()
    for row in data["decompositions"]:
        fs = {int(p):e for p,e in row["factors"].items()}
        assert row["cofactor"] == 1
        assert all(e >= 1 and (p in large or (p < 2**64 and prime64(p))) for p,e in fs.items())
        assert prod(p**e for p,e in fs.items()) == row["n"]
        pool.update(fs)
    assert data["blocks"] == [] and sorted(pool) == data["prime_pool"] and len(pool) == 796
    expected = {(p,"A") for p in pool if p % 3 == 1 and p >= A}
    expected |= {(p,"B") for p in pool if p % 3 == 1 and p >= B}
    assert len(expected) == 718
    inverse_result = None
    if check_inverse:
        from verify_opn_exception_inverse import verify_record
        inverse_path = ROOT / data["inverse_certificate"]
        inverse = json.loads(inverse_path.read_text())
        assert inverse["receiver_pool_size"] == len(pool)
        actual = [(row["receiver"],row["role"]) for row in inverse["records"]]
        assert len(actual) == len(set(actual)) and set(actual) == expected
        for row in inverse["records"]:
            assert row["minimum_A"] == 10000
            verify_record(row)
        inverse_result = {"records": len(actual), "e_branches": 2*len(actual),
                          "sha256": hashlib.sha256(inverse_path.read_bytes()).hexdigest()}
    return {"verified": True, "ordinary_start_rows": len(rows),
            "complete_high_break_integers": len(outputs), "certified_receiver_primes": len(pool),
            "large_prime_certificates": len(large), "unfactored_blocks": 0,
            "quota_upper_decimal": float(upper), "inverse_replay": inverse_result,
            "lower_source_dependency_sha256": hashlib.sha256(lower_source_path.read_bytes()).hexdigest(),
            "entire_exceptional_pure_chain_excluded": check_inverse,
            "entire_W1_excluded": False, "unknown_exponent_ceiling_imposed": None}


if __name__ == "__main__":
    path = ROOT / "research_round_20261024d_exception_cover_certificates.json"
    result = verify_cover(json.loads(path.read_text()))
    (ROOT / "research_round_20261024d_exception_cover_verified.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))
