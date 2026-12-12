"""Exact small-support implications for a hypothetical odd perfect number.

No search result below asserts that odd perfect numbers exist or do not exist.
The general implications are proved in small_support_notes.tex; this script
checks each rational comparison, factor identity, and multiplicative order.
Only the Python standard library is required.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, prod
import json


def sigma(p, a):
    return (p ** (a + 1) - 1) // (p - 1)


def h(p, a):
    return Q(sigma(p, a), p ** a)


def H(components):
    return prod((h(p, a) for p, a in components), start=Q(1))


def isprime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def order(p, ell):
    assert isprime(ell) and p % ell
    x = 1
    for d in range(1, ell):
        x = x * p % ell
        if x == 1:
            return d
    raise AssertionError("Fermat failed")


def row(components, relation):
    value = H(components)
    assert (value > 2) if relation == ">2" else (value < 2)
    out = {"components": components, "abundance": str(value),
           "relation": relation}
    if value < 2:
        out["outside_prime_strictly_greater_than"] = str(value / (2 - value))
    return out


def all_squared_lower(support, permitted_eulers=None):
    base = H([(p, 2) for p in support])
    eligible = [p for p in support if p % 4 == 1]
    if permitted_eulers is not None:
        eligible = [p for p in eligible if p in permitted_eulers]
    candidates = [(None, base)] + [(q, base * h(q, 1) / h(q, 2))
                                 for q in eligible]
    q, value = min(candidates, key=lambda pair: pair[1])
    return {"support": list(support), "Euler_minimizer": q,
            "minimum_abundance": str(value)}


def missing_order_rows(p, threshold, exceptions):
    rows = []
    for ell in range(3, threshold, 2):
        if isprime(ell) and ell not in exceptions:
            d = order(p, ell)
            if d % 2 == 1:
                rows.append({"missing_prime": ell, "order": d,
                             "forbidden": (f"{ell} divides a+1" if d == 1
                                           else f"{d} divides a+1")})
    return rows


def main():
    # Basic support exclusions; exponents above these minima only increase h.
    basic = row([(3, 2), (5, 1), (7, 2)], ">2")
    support15 = []
    for extra in (13, 17, 19):
        entry = all_squared_lower((3, 5, 11, extra))
        assert Q(entry["minimum_abundance"]) > 2
        support15.append(entry)

    case15 = {
        "assumption": "3*5*11 divides N",
        "forced": {"Euler_prime": 5, "Euler_exponent": 1,
                   "v3_at_least": 4, "v11_at_least": 4,
                   "outside_support_primes_at_least": 73},
        "q_not_5_a3_ge4_contradiction": row([(3, 4), (5, 2), (11, 2)], ">2"),
        "q5_alpha_ge5_contradiction": row([(3, 4), (5, 5), (11, 2)], ">2"),
        "new_minimum_abundance": row([(3, 4), (5, 1), (11, 4)], "<2"),
        "outside_prime_71_exclusion": row([(3, 4), (5, 1), (11, 4), (71, 2)], ">2"),
        "outside_prime_73_not_excluded_by_abundance_alone": row([(3, 4), (5, 1), (11, 4), (73, 2)], "<2"),
        "a3_plus1_coprime_to": 3 * 11 * 23 * 29,
        "a11_plus1_coprime_to": 21,
        "v5_a11_plus1_at_most": 1,
        "35_does_not_divide_a3_plus1": True,
        "a3_missing_order_certificate": missing_order_rows(3, 73, {3, 5, 11}),
        "a11_missing_order_certificate": missing_order_rows(11, 73, {3, 5, 11}),
    }
    assert sigma(3, 2) == 13
    assert sigma(11, 2) == 7 * 19
    assert [(x["missing_prime"], x["order"]) for x in case15["a3_missing_order_certificate"]] == [(13, 3), (23, 11), (47, 23), (59, 29), (71, 35)]
    assert [(x["missing_prime"], x["order"]) for x in case15["a11_missing_order_certificate"]] == [(7, 3), (19, 3), (43, 7)]

    S21 = (3, 7, 11, 13)
    base = H([(p, 2) for p in S21])
    assert base == Q(22021, 11011)
    raised = [row([(p, 4 if p == raised_p else 2) for p in S21], ">2")
              for raised_p in S21]
    assert sigma(7, 2) == 3 * 19
    assert sigma(11, 4) == 5 * 3221
    assert sigma(11, 6) == 43 * 45319
    assert sigma(11, 8) == 7 * 19 * 1772893
    case21 = {
        "assumption": "3*7*11*13 divides N",
        "forced": {"Euler_prime": 13, "Euler_exponent": 1,
                   "v3_exact": 2, "v7_at_least": 4,
                   "v11_at_least": 10,
                   "outside_support_primes_at_least": 541},
        "Euler_outside_support_all_raised_cases": raised,
        "Euler_outside_support_forced_19_contradiction": row([(p, 2) for p in S21 + (19,)], ">2"),
        "alpha13_ge5_contradiction": row([(3, 2), (7, 2), (11, 2), (13, 5)], ">2"),
        "a3_ge4_contradiction": row([(3, 4), (7, 2), (11, 2), (13, 1)], ">2"),
        "initial_minimum_abundance": row([(3, 2), (7, 2), (11, 2), (13, 1)], "<2"),
        "new_minimum_abundance": row([(3, 2), (7, 4), (11, 10), (13, 1)], "<2"),
        "outside_prime_523_exclusion": row([(3, 2), (7, 4), (11, 10), (13, 1), (523, 2)], ">2"),
        "outside_prime_541_not_excluded_by_abundance_alone": row([(3, 2), (7, 4), (11, 10), (13, 1), (541, 2)], "<2"),
        "Euler_13_budget_exhausted_by_3_squared": True,
        "a7_missing_order_certificate": missing_order_rows(7, 541, set(S21)),
        "a11_missing_order_certificate": missing_order_rows(11, 541, set(S21)),
    }
    assert order(11, 523) == 29

    # In the 35 class, 3 is absent. Thus q=1 mod12, q !=5, and every
    # non-Euler p=1 mod3 has exponent>=4; q=13 gives the least abundance.
    S35 = (5, 7, 11, 13, 17, 19, 23)
    min_components35 = [(p, 1 if p == 13 else (4 if p % 3 == 1 else 2))
                        for p in S35]
    min35 = H(min_components35)
    outside_q = H([(p, 4 if p % 3 == 1 else 2) for p in S35])
    assert min35 < outside_q
    assert [p for p in S35 if p % 12 == 1] == [13]
    case35 = {
        "assumption": "5*7 divides N",
        "forced": {"3_absent": True, "Euler_prime_mod12": 1,
                   "Euler_exponent_mod12": [1, 9], "Euler_prime_not_5": True,
                   "v7_at_least": 4, "v7_mod6_not": 2},
        "pair_minimum_abundance": row([(5, 2), (7, 4)], "<2"),
        "at_least_one_of_11_13_17_19_23_absent": row(min_components35, ">2"),
    }
    S3315 = (3, 5, 13, 17)
    euler_rejected = []
    for q in (None, 13, 17):
        euler_rejected.append(row([(p, 1 if p == q else 2) for p in S3315], ">2"))
    assert sigma(13, 2) == 3 * 61
    assert sigma(17, 2) == 307
    assert isprime(419) and all(not isprime(p) for p in range(410, 419))
    case3315 = {
        "assumption": "3*5*13*17 divides N",
        "forced": {"Euler_prime": 5, "Euler_exponent": 1,
                   "v3_exact": 2, "v13_at_least": 4,
                   "v17_at_least": 4,
                   "outside_support_primes_at_least": 419},
        "other_Euler_locations_excluded": euler_rejected,
        "alpha5_ge5_contradiction": row([(3, 2), (5, 5), (13, 2), (17, 2)], ">2"),
        "a3_ge4_contradiction": row([(3, 4), (5, 1), (13, 2), (17, 2)], ">2"),
        "a13_exact2_forced61_contradiction": row([(3, 2), (5, 1), (13, 2), (17, 2), (61, 2)], ">2"),
        "a17_exact2_forced307_contradiction": row([(3, 2), (5, 1), (13, 2), (17, 2), (307, 2)], ">2"),
        "new_minimum_abundance": row([(3, 2), (5, 1), (13, 4), (17, 4)], "<2"),
        "outside_prime_419_not_excluded_by_abundance_alone": row([(3, 2), (5, 1), (13, 4), (17, 4), (419, 2)], "<2"),
        "a13_missing_order_certificate": missing_order_rows(13, 419, set(S3315)),
        "a17_missing_order_certificate": missing_order_rows(17, 419, set(S3315)),
    }
    output = {"basic_105_exclusion": basic,
              "15_11_small_support_exclusions": support15,
              "15_11_structural_class": case15,
              "21_11_13_structural_class": case21,
              "35_class": case35,
              "15_13_17_structural_class": case3315}
    with open("small_support_certificates.json", "w", encoding="utf-8") as stream:
        json.dump(output, stream, ensure_ascii=False, indent=2)
    print("Exact small-support certificates passed; wrote small_support_certificates.json")


if __name__ == "__main__":
    main()
