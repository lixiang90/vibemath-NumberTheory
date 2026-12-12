"""Exact power-gap audit for the two exceptional linear indices 5 and 11.

No new power classification is used. Finite source intervals are derived from
an infinite-range adjacent-power bound, not imposed search ceilings.
"""
from pathlib import Path
from math import isqrt
from collections import Counter
import copy
import json

from verify_opn_branch_sieve import prime64


def R(x):
    return x*x+x+1


def H_value(A, ell):
    numerator, denominator = R(A**ell), R(A)
    assert numerator % denominator == 0
    return numerator//denominator


def strip_power(H, B):
    v = 0
    while H % B == 0:
        H //= B
        v += 1
    return v, H


def thresholds(ell, e):
    s = (ell-1)//2
    exponent = s+1 if e == 1 else ell
    bound = 27**exponent
    threshold = isqrt(isqrt(bound))+1
    return bound, threshold


def finite_row(A, ell, e):
    row = {"A": A}
    if not prime64(A):
        return {**row, "rule": "A_composite"}
    P = R(A)//3
    row["P"] = P
    if not prime64(P):
        return {**row, "rule": "P_composite"}
    M = R(P)//3
    row["M"] = M
    if e == 2:
        root = isqrt(M)
        if root*root != M:
            return {**row, "rule": "M_not_square", "floor_sqrt_M": root}
        B = root
    else:
        B = M
    row["B"] = B
    if not prime64(B):
        return {**row, "rule": "B_composite"}
    H = H_value(A, ell)
    v, rem = strip_power(H, B)
    assert rem > 1, (A, P, B, ell, e, v)
    return {**row, "rule": "H_not_B_power", "H": H, "B_valuation": v,
            "stripped_remainder": rem}


def build():
    cases = []
    for ell in (5, 11):
        for e in (1, 2):
            bound, threshold = thresholds(ell, e)
            rows = [finite_row(A, ell, e) for A in range(73, threshold, 6)]
            cases.append({"ell": ell, "e": e, "fourth_power_bound": bound,
                          "infinite_gap_from_A": threshold,
                          "rows": rows})
    return {"scope": "R(A)=3P, R(P)=3B^e, Phi_(3ell)(A)=B^v, prime A,P,B",
            "A_min": 73, "ell_cases": [5, 11], "e_cases": [1, 2],
            "v_imposed_ceiling": None, "new_power_classification_used": False,
            "cases": cases, "entire_ell5_ell11_exception_excluded": True,
            "entire_linear_shape_excluded": False}


def verify(data):
    assert data["scope"] == "R(A)=3P, R(P)=3B^e, Phi_(3ell)(A)=B^v, prime A,P,B"
    assert data["A_min"] == 73 and data["ell_cases"] == [5, 11] and data["e_cases"] == [1, 2]
    assert data["v_imposed_ceiling"] is None and data["new_power_classification_used"] is False
    assert [(c["ell"], c["e"]) for c in data["cases"]] == [(5, 1), (5, 2), (11, 1), (11, 2)]
    # The uniform lower gap uses q^s <= (3/16)^2 < 1/2 <= 1-1/A.
    assert 2*9 < 256
    counts = Counter()
    prime_chain_cases = []
    for case in data["cases"]:
        ell, e = case["ell"], case["e"]
        bound, threshold = thresholds(ell, e)
        assert case["fourth_power_bound"] == bound
        assert case["infinite_gap_from_A"] == threshold
        assert (threshold-1)**4 <= bound < threshold**4
        expected = list(range(73, threshold, 6))
        assert [r["A"] for r in case["rows"]] == expected
        for row in case["rows"]:
            A = row["A"]
            assert A % 6 == 1 and 73 <= A < threshold
            rule = row["rule"]
            counts[f"ell{ell}_e{e}:{rule}"] += 1
            if rule == "A_composite":
                assert not prime64(A)
                continue
            assert prime64(A)
            P = R(A)//3
            assert row["P"] == P and 3*P == R(A) and P % 3 == 1
            if rule == "P_composite":
                assert not prime64(P)
                continue
            assert prime64(P)
            M = R(P)//3
            assert row["M"] == M and 3*M == R(P)
            assert 27*M > A**4 and 27*M < (A+1)**4
            if rule == "M_not_square":
                assert e == 2
                root = row["floor_sqrt_M"]
                assert root*root < M < (root+1)**2
                continue
            B = row["B"]
            assert B**e == M
            if rule == "B_composite":
                assert not prime64(B)
                continue
            assert rule == "H_not_B_power" and prime64(B)
            H = H_value(A, ell)
            assert H == row["H"]
            v, rem = row["B_valuation"], row["stripped_remainder"]
            assert v >= 0 and rem > 1 and rem % B and B**v*rem == H
            # Independent exact checks of the analytic H bracket.
            degree = 2*ell-2
            assert H < A**degree
            assert A*H > (A-1)*A**degree
            prime_chain_cases.append({"ell": ell, "e": e, "A": A, "P": P, "B": B,
                                      "B_valuation_in_H": v})
    assert data["entire_ell5_ell11_exception_excluded"] is True
    assert data["entire_linear_shape_excluded"] is False
    return {"verified": True, "finite_source_rows": sum(len(c["rows"]) for c in data["cases"]),
            "derived_thresholds": [{"ell": c["ell"], "e": c["e"], "A": c["infinite_gap_from_A"]}
                                   for c in data["cases"]],
            "rule_counts": dict(counts), "prime_chain_cases": prime_chain_cases,
            "entire_ell5_ell11_exception_excluded": True,
            "entire_linear_shape_excluded": False,
            "new_power_classification_used": False, "v_imposed_ceiling": None}


def main():
    data = build()
    result = verify(data)
    negative = 0
    for kind in ("missing_e_case", "missing_source", "fake_threshold", "fake_global_claim"):
        bad = copy.deepcopy(data)
        if kind == "missing_e_case":
            bad["cases"].pop()
        elif kind == "missing_source":
            bad["cases"][2]["rows"].pop()
        elif kind == "fake_threshold":
            bad["cases"][3]["infinite_gap_from_A"] -= 1
        else:
            bad["entire_linear_shape_excluded"] = True
        try:
            verify(bad)
        except AssertionError:
            negative += 1
        else:
            raise AssertionError("damaged certificate accepted")
    data["verification"] = result
    data["negative_checks_passed"] = negative
    path = Path(__file__).with_suffix(".json")
    path.write_text(json.dumps(data, indent=2)+"\n", encoding="utf8")
    print(json.dumps({**result, "negative_checks_passed": negative, "output": str(path)}, indent=2))


if __name__ == "__main__":
    main()

