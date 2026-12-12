"""Independent stdlib verification of the general three-target W20 exclusion.

The infinite-range argument is in the accompanying Markdown note. This file
replays the polynomial identities and all finite prime/discriminant exceptions.
It does not assume t=4, Euler prime5, K=5, or a Nagell classification.
"""
from math import isqrt
from pathlib import Path
import copy
import json

from verify_opn_branch_sieve import prime64
from verify_research_round_20261024c_W20 import add, mul, Q, evaluate

ROOT = Path(__file__).resolve().parent


def valuation(n, p):
    e = 0
    while n % p == 0:
        n //= p
        e += 1
    return e


def check_root(row, target_key, value):
    discriminant = 4*value-3
    assert row["discriminant"] == discriminant
    root = row["floor_sqrt"]
    assert root == isqrt(discriminant)
    expected = (root-1)//2 if root*root == discriminant else None
    assert row[target_key] == expected
    return expected


def verify(data):
    assert data["model"] == "arbitrary odd perfect N with exactly three 1mod3 prime divisors"
    assert data["source"] == {"nonEuler": True, "residue_mod3": 1, "v3_index_lower": 2}
    assert data["additional_requirement"] == "at least one of the other two 1mod3 components is an exact ordinary square"
    assert data["other_target_may_be_Euler_or_ordinary"] is True
    assert data["imposed_K_bound"] is None and data["imposed_v3_N_bound"] is None
    assert data["imposed_unknown_exponent_ceiling"] is None
    assert data["derived_source_index"] == 9
    polynomials = {name: list(reversed(row)) for name, row in data["polynomials_high_to_low"].items()}
    R, S = polynomials["R"], polynomials["S"]
    assert R == [1, 1, 1] and S == [1, 0, 0, 1, 0, 0, 1]
    assert add(mul(polynomials["U1"], R), Q(S)) == [27]
    assert add(mul(polynomials["U2"], S), mul(polynomials["V2"], Q(R))) == [176529]
    assert data["bezout_constants"] == [27, 176529]
    assert data["second_constant_factors"] == {"3": 1, "19": 2, "163": 1}
    assert 176529 == 3 * 19**2 * 163
    lower = data["general_source_prime_lower"]
    assert lower == 7 and evaluate(S, lower) == data["S_at_source_prime_lower"] == 117993
    assert [r["B"] for r in data["remaining_prime_cases"]] == [19, 163]
    discriminant_checks = 0
    for row in data["remaining_prime_cases"]:
        B = row["B"]
        assert prime64(B) and B % 3 == 1
        e_upper = valuation(176529, B)
        assert e_upper == row["valuation_of_constant"] == row["e_upper"]
        assert row["i_lower"] == e_upper+1
        assert evaluate(S, lower) > 3*B**e_upper
        assert [cell["e"] for cell in row["e_cases"]] == list(range(1, e_upper+1))
        for cell in row["e_cases"]:
            C = check_root(cell, "C", 3*B**cell["e"])
            discriminant_checks += 1
            assert C is None or (B == 19 and cell["e"] == 1 and C == 7)
        if B == 19:
            assert [cell["j"] for cell in row["C7_source_cases"]] == [1, 2]
            for cell in row["C7_source_cases"]:
                assert cell["R_value"] == 3*7**cell["j"]
                A = check_root(cell, "A", cell["R_value"])
                discriminant_checks += 1
                assert A is None or (A == 4 and not prime64(A))
    exceptional = data["exceptional_source_A13"]
    assert exceptional["R"] == evaluate(R, 13) == 183
    assert exceptional["S"] == evaluate(S, 13) == 4829007
    assert exceptional["target_primes"] == [61, 1609669]
    assert all(prime64(p) for p in exceptional["target_primes"])
    assert exceptional["R"] == 3*61 and exceptional["S"] == 3*1609669
    assert [r["C"] for r in exceptional["ordinary_target_cases"]] == [61, 1609669]
    for row in exceptional["ordinary_target_cases"]:
        C, target = row["C"], row["forced_new_prime"]
        assert prime64(target) and target % 3 == 1
        assert evaluate(R, C) % target == 0
        assert target not in {13, 61, 1609669}
    assert data["new_external_classification_used"] is False
    assert data["entire_OPN_excluded"] is False
    return {"verified": True,
            "general_structure_excluded": "R1=3, a nonEuler 1mod3 source has v3(index)>=2, another 1mod3 component is ordinary",
            "integer_polynomial_identities_checked": 2,
            "finite_discriminant_checks": discriminant_checks,
            "A13_ordinary_cases_checked": 2,
            "fixed_K_or_v3_N_assumed": False,
            "new_Nagell_dependency": False,
            "entire_OPN_excluded": False}


def main():
    path = ROOT / "research_round_20261024c_W20_general.json"
    data = json.loads(path.read_text())
    result = verify(data)
    negative_checks = 0
    bad = copy.deepcopy(data)
    bad["exceptional_source_A13"]["ordinary_target_cases"].pop()
    try:
        verify(bad)
    except AssertionError:
        negative_checks += 1
    bad = copy.deepcopy(data)
    bad["remaining_prime_cases"][0]["e_cases"][1]["floor_sqrt"] += 1
    try:
        verify(bad)
    except AssertionError:
        negative_checks += 1
    assert negative_checks == 2
    result["negative_checks_passed"] = negative_checks
    (ROOT / "research_round_20261024c_W20_general_verified.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
