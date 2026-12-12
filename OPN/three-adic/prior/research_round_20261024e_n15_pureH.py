"""Independent stdlib replay of the entire n15 pure-H Ctotal=2 exclusion."""
from copy import deepcopy
from math import gcd, isqrt, prod
from pathlib import Path
import json

from verify_opn_branch_sieve import prime64

ROOT = Path(__file__).resolve().parent


def norm_constant(v):
    previous, current = 2, 378
    for _ in range(1, v):
        previous, current = current, 378*current-37908*previous
    return 729**v+52**v-current


def verify(data, check_single_ordinary_dependency=True):
    assert data["model"] == "nA15,pureH,Ctotal2,R=3PQ"
    assert data["minimum_A"] == 1000 and data["minimum_ordinary_PQ"] == 73
    assert data["unknown_exponent_ceiling_imposed"] is None
    assert data["entire_nA15_excluded"] is False
    assert data["entire_pureH_Ctotal2_excluded"] is True
    assert data["minimum_B_for_e1"] == (73*73+73+1)//3 == 1801
    assert data["minimum_B_for_e2"] == 241
    assert not prime64(121) and 121 == 11**2 and prime64(241)
    assert data["e1_v_upper"] == 11 and data["e2_v_upper"] == 19
    # A<30 B^e and B^v=H(A)<A^8. These exact integer inequalities prove
    # v<12 for e1 and v<21 for e2, so odd v has the stated bounds.
    assert 1801**4 > 30**8 and 241**5 > 30**8
    assert isqrt(24)**2 < 24 < (isqrt(24)+1)**2
    assert isqrt(105)**2 < 105 < (isqrt(105)+1)**2
    assert data["norm_quadratic_low_to_high"] == [52, -378, 729]
    # Normalization eliminating P: t=3P obeys t^2+t+1=0 modA,
    # while 27z=6P+8=2t+8. Thus (27z-8)^2+2(27z-8)+4=0.
    assert [64-16+4, -432+54, 729] == [52, -378, 729]
    certified = set()
    for row in data["prime_nodes"]:
        p = row["p"]
        assert p >= 2**64 and p not in certified
        fs = {int(q): e for q, e in row["p_minus_1_factors"].items()}
        assert all(e >= 1 and (q in certified or (q < 2**64 and prime64(q))) for q, e in fs.items())
        assert prod(q**e for q, e in fs.items()) == p-1
        assert set(map(int, row["bases"])) == set(fs)
        for q in fs:
            a = row["bases"][str(q)]
            assert 1 < a < p and pow(a, p-1, p) == 1
            assert gcd(pow(a, (p-1)//q, p)-1, p) == 1
        certified.add(p)
    assert len(certified) == 4
    rows = data["norm_rows"]
    assert [row["v"] for row in rows] == list(range(1, 20, 2))
    count = 0
    for row in rows:
        v = row["v"]
        value = norm_constant(v)
        assert row["norm_constant"] == value
        fs = {int(p): e for p, e in row["factors"].items()}
        assert all(e >= 1 and (p in certified or (p < 2**64 and prime64(p))) for p, e in fs.items())
        assert prod(p**e for p, e in fs.items()) == value
        expected = sorted(p for p in fs if p >= 1000 and p % 3 == 1)
        assert [r["A"] for r in row["candidates"]] == expected
        for candidate in row["candidates"]:
            A, root = candidate["A"], candidate["root_floor"]
            numerator, denominator = A**10+A**5+1, A*A+A+1
            assert numerator % denominator == 0
            H = numerator//denominator
            assert root**v < H < (root+1)**v
            count += 1
    assert count == 32
    dependency = None
    if check_single_ordinary_dependency:
        from research_round_20261024e_n15 import verify as verify_support
        dependency = verify_support(json.loads((ROOT / "research_round_20261024e_n15.json").read_text()))
        assert dependency["pure_H_Ctotal2_single_ordinary_layer_closed"] is True
    return {"verified": True, "odd_exponents_derived_finite_range": [1, 19],
            "norm_constants_completely_factored": len(rows), "large_prime_nodes": len(certified),
            "complete_candidate_A_v_pairs_excluded": count, "unfactored_blocks": 0,
            "single_ordinary_dependency_replayed": dependency is not None,
            "entire_pureH_Ctotal2_excluded": check_single_ordinary_dependency,
            "entire_nA15_excluded": False, "unknown_exponent_ceiling_imposed": None}


def main():
    path = ROOT / "research_round_20261024e_n15_pureH.json"
    data = json.loads(path.read_text())
    result = verify(data)
    cases = []
    def reject(name, mutate):
        other = deepcopy(data)
        mutate(other)
        try:
            verify(other, check_single_ordinary_dependency=False)
        except AssertionError:
            cases.append({"case": name, "rejected": True})
        else:
            raise AssertionError("corrupt certificate accepted: " + name)
    reject("missing_odd_exponent", lambda d: d["norm_rows"].pop())
    reject("missing_prime_factor", lambda d: d["norm_rows"][1]["factors"].pop("1051"))
    reject("missing_large_prime_node", lambda d: d["prime_nodes"].pop())
    reject("missing_candidate_pair", lambda d: d["norm_rows"][1]["candidates"].pop())
    reject("forged_power_interval", lambda d: d["norm_rows"][1]["candidates"][0].__setitem__("root_floor", 1))
    reject("false_entire_n15_closed", lambda d: d.__setitem__("entire_nA15_excluded", True))
    result["negative_checks"] = cases
    path.with_name(path.stem+"_verified.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
