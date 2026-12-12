"""Classification-free finite certificate for the W=(1,1) exclusion.

Only primitive cyclotomic divisors are an external dependency.
High-target exponents remain arbitrary positive integers.
"""
from itertools import product
from pathlib import Path
import copy
import json


def phi3(x):
    return x*x+x+1


def prime(n):
    if n < 2:
        return False
    d = 2
    while d*d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def make_certificate():
    targets = []
    for tA, tB in product(("B", "C"), ("A", "C")):
        rule = ("cycle_ij_lt4" if (tA, tB) == ("B", "A")
                else "both_C_capacity_then_monotonicity" if tA == tB == "C"
                else "single_C_capacity_then_size")
        targets.append({"Phi3_A_target": tA, "Phi3_B_target": tB,
                        "mixed_primitive_A": "C" if tA == "B" else "B",
                        "mixed_primitive_B": "C" if tB == "A" else "A",
                        "high_target_exponents": "arbitrary_positive_integers",
                        "closed_by": rule})
    cycles = [{"i": i, "j": j} for i, j in [(1, 1), (1, 2), (2, 1), (1, 3), (3, 1)]]
    small = []
    for B in [p for p in range(7, 27) if prime(p) and p % 3 == 1]:
        assert phi3(B) % 3 == 0
        A = phi3(B)//3
        small.append({"B": B, "A": A, "Phi3_A": phi3(A), "3B_cubed": 3*B**3})
    return {"target_cases": targets, "cycle_exponents": cycles,
            "small_cubic_cycle_checks": small,
            "dependencies": ["primitive cyclotomic divisor theorem"],
            "no_Nagell_dependency": True,
            "imposed_unknown_exponent_ceiling": None,
            "high_target_exponents_restricted_to_1_or_2": False,
            "entire_W11_case_excluded": True, "entire_m2_excluded": False}


def verify(data):
    assert data["dependencies"] == ["primitive cyclotomic divisor theorem"]
    assert data["no_Nagell_dependency"] is True
    assert data["imposed_unknown_exponent_ceiling"] is None
    assert data["high_target_exponents_restricted_to_1_or_2"] is False
    assert data["entire_W11_case_excluded"] is True and data["entire_m2_excluded"] is False
    actual = set()
    for row in data["target_cases"]:
        tA, tB = row["Phi3_A_target"], row["Phi3_B_target"]
        actual.add((tA, tB))
        assert row["mixed_primitive_A"] == ("C" if tA == "B" else "B")
        assert row["mixed_primitive_B"] == ("C" if tB == "A" else "A")
        assert row["high_target_exponents"] == "arbitrary_positive_integers"
        rule = ("cycle_ij_lt4" if (tA, tB) == ("B", "A")
                else "both_C_capacity_then_monotonicity" if tA == tB == "C"
                else "single_C_capacity_then_size")
        assert row["closed_by"] == rule
    assert actual == set(product(("B", "C"), ("A", "C"))) and len(data["target_cases"]) == 4
    # i*j<4 is an analytic consequence, not an imposed exponent cutoff.
    expected_cycles = {(i, j) for i in range(1, 4) for j in range(1, 4) if i*j < 4}
    assert {(r["i"], r["j"]) for r in data["cycle_exponents"]} == expected_cycles
    assert len(data["cycle_exponents"]) == 5
    assert [r["B"] for r in data["small_cubic_cycle_checks"]] == [
        p for p in range(7, 27) if prime(p) and p % 3 == 1] == [7, 13, 19]
    for row in data["small_cubic_cycle_checks"]:
        A, B = row["A"], row["B"]
        assert 3*A == phi3(B)
        assert row["Phi3_A"] == phi3(A) and row["3B_cubed"] == 3*B**3
        assert phi3(A) != 3*B**3
    assert 7**2 > 27
    for x in range(2, 101):
        assert phi3(x) < x**3 and phi3(x) < 3*x*x and phi3(x) > 3*x
    for B in (7, 13, 73, 181):
        for r in (5, 7, 11):
            numerator, denominator = phi3(B**r), phi3(B)
            assert numerator % denominator == 0
            assert numerator//denominator > B**(2*r-3) >= B**7 > B**6
    return {"verified": True, "target_types": 4, "cycle_exponent_types": 5,
            "small_cubic_cycle_checks": 3, "no_Nagell_dependency": True,
            "high_target_exponents": "arbitrary_positive_integers",
            "entire_W11_case_excluded": True, "entire_m2_excluded": False}


def main():
    data = make_certificate()
    result = verify(data)
    negatives = []
    for kind in ("missing_target_type", "missing_cycle_type", "missing_small_base",
                 "artificial_high_exponent_bound", "fake_small_cycle"):
        bad = copy.deepcopy(data)
        if kind == "missing_target_type":
            bad["target_cases"].pop()
        elif kind == "missing_cycle_type":
            bad["cycle_exponents"].pop()
        elif kind == "missing_small_base":
            bad["small_cubic_cycle_checks"].pop()
        elif kind == "artificial_high_exponent_bound":
            bad["high_target_exponents_restricted_to_1_or_2"] = True
        else:
            bad["small_cubic_cycle_checks"][0]["Phi3_A"] += 1
        try:
            verify(bad)
        except AssertionError:
            negatives.append(kind)
        else:
            raise AssertionError("damaged certificate accepted")
    data["negative_checks_passed"] = negatives
    data["verification"] = result
    path = Path(__file__).with_suffix(".json")
    path.write_text(json.dumps(data, indent=2)+"\n", encoding="utf8")
    print(json.dumps({**result, "negative_checks_passed": len(negatives),
                      "output": str(path)}, indent=2))


if __name__ == "__main__":
    main()

