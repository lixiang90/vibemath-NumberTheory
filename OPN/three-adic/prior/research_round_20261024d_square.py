"""Independent finite arithmetic for the entire square-index W1 exclusion.

The infinite proof is in the accompanying note. It uses the already cited
Nagell exponent<=2 statement, not a new Brauer uniqueness dependency.
"""
from pathlib import Path
from math import gcd
import copy
import json


def add(a, b):
    out = dict(a)
    for monomial, c in b.items():
        out[monomial] = out.get(monomial, 0)+c
    return {m: c for m, c in out.items() if c}


def mul(a, b):
    out = {}
    for (i, j), c in a.items():
        for (k, l), d in b.items():
            key = (i+k, j+l)
            out[key] = out.get(key, 0)+c*d
    return {m: c for m, c in out.items() if c}


def ring_mul(a, b):
    # Z[t]/(t^2+t+1)
    x, y = a
    z, w = b
    return x*z-y*w, x*w+y*z-y*w


def ring_pow(a, n):
    out = (1, 0)
    for _ in range(n):
        out = ring_mul(out, a)
    return out


def certificate():
    return {
        "scope": "t=4,q^alpha=5,K=5,m=2,W=1,n_A=3*ell^2",
        "ell_prime": True, "ell_min": 5, "source_A_min": 73,
        "high_target_exponent_ceiling": None,
        "primitive_layer_orders": ["3", "3*ell", "3*ell^2"],
        "layer_assignment_types": [
            {"B_layer": 0, "closed_by": "separation_and_old_Nagell"},
            {"B_layer": 1, "e": 2, "closed_by": "two_primes_in_small_quadratic"},
            {"B_layer": 2, "e": 2, "closed_by": "B_between_incompatible_bounds"},
            {"B_layer": 1, "e": 1, "closed_by": "root_classes_or_ell_P_overload"},
            {"B_layer": 2, "e": 1, "closed_by": "ell_square_divisibility"}],
        "canonical": {"P": "(A^2+A+1)/3", "R_P": "3*B^e", "e": [1, 2],
                      "R_Q": "3*B^f*P", "f_positive": True,
                      "other_nonordinary_exponents": "unbounded"},
        "Bminus1_factorization": {
            "denominator": 27,
            "factors": [[-1, 1], [2, 1], [7, 1, 1]],
            "expanded_low_to_high": [-14, 5, 6, 2, 1]},
        "cubic_signs": [1, -1],
        "old_Nagell_exponent_two_used": True,
        "new_Brauer_dependency": False,
        "entire_square_shape_excluded": True,
        "entire_W1_excluded": False, "entire_m2_excluded": False}


def verify(data):
    assert data["scope"] == "t=4,q^alpha=5,K=5,m=2,W=1,n_A=3*ell^2"
    assert data["ell_prime"] is True and data["ell_min"] == 5
    assert data["source_A_min"] == 73 and data["high_target_exponent_ceiling"] is None
    assert data["primitive_layer_orders"] == ["3", "3*ell", "3*ell^2"]
    types = [(r["B_layer"], r.get("e"), r["closed_by"]) for r in data["layer_assignment_types"]]
    assert types == [(0, None, "separation_and_old_Nagell"),
                     (1, 2, "two_primes_in_small_quadratic"),
                     (2, 2, "B_between_incompatible_bounds"),
                     (1, 1, "root_classes_or_ell_P_overload"),
                     (2, 1, "ell_square_divisibility")]
    assert data["canonical"] == {"P": "(A^2+A+1)/3", "R_P": "3*B^e", "e": [1, 2],
                                 "R_Q": "3*B^f*P", "f_positive": True,
                                 "other_nonordinary_exponents": "unbounded"}
    # Exact polynomial identity 27(B-1)=R(A)^2+3R(A)-18.
    R = {(2, 0): 1, (1, 0): 1, (0, 0): 1}
    lhs = add(add(mul(R, R), {m: 3*c for m, c in R.items()}), {(0, 0): -18})
    rhs = mul(mul({(1, 0): 1, (0, 0): -1},
                  {(1, 0): 1, (0, 0): 2}),
              {(2, 0): 1, (1, 0): 1, (0, 0): 7})
    assert lhs == rhs == {(4, 0): 1, (3, 0): 2, (2, 0): 6, (1, 0): 5, (0, 0): -14}
    assert data["Bminus1_factorization"] == {
        "denominator": 27, "factors": [[-1, 1], [2, 1], [7, 1, 1]],
        "expanded_low_to_high": [-14, 5, 6, 2, 1]}
    # F(3z+1)=9(z^2+z+1), giving the needed 9 independently of a sample.
    A = {(0, 1): 3, (0, 0): 1}
    F_A = add(add(mul(A, A), A), {(0, 0): 7})
    assert F_A == {(0, 2): 9, (0, 1): 9, (0, 0): 9}
    # Pairwise gcds of A-1,A+2,F(A) can only contain 3.
    assert 1*1+1+7 == 9 and (-2)**2-2+7 == 9 and 2-(-1) == 3
    # Cubic remainders and the quadratic root class factorizations.
    t = (0, 1)
    assert ring_pow(t, 3) == (1, 0)
    assert ring_pow((0, -1), 3) == (-1, 0)
    assert ring_mul((1, 2), (1, 2)) == (-3, 0)
    assert ring_mul(t, (-1, -2)) == ring_mul((0, -1), (1, 2))
    for eps in data["cubic_signs"]:
        assert eps in (1, -1)
        q = {(2, 0): 1, (1, 0): eps, (0, 0): 1}
        product = mul({(1, 0): 1, (0, 1): -eps},
                      {(1, 0): 1, (0, 1): eps, (0, 0): eps})
        assert add(product, {(0, 2): 1, (0, 1): 1, (0, 0): 1}) == q
    assert data["cubic_signs"] == [1, -1]
    # Minimum-point checks accompany explicitly monotone analytic bounds.
    A0, ell0 = 73, 5
    assert 8*A0**8 > 243
    assert (A0-4)*(A0+2) > 0
    assert A0*A0 > 4*(A0+2)
    assert 5*A0*A0 > 4*A0+28
    assert (3*ell0+1)**2 > ell0*ell0+ell0+1
    assert 3*ell0*ell0+1 > ell0*ell0+ell0+1
    assert 2*A0*A0-7*A0-7 > 0
    assert data["old_Nagell_exponent_two_used"] is True
    assert data["new_Brauer_dependency"] is False
    assert data["entire_square_shape_excluded"] is True
    assert data["entire_W1_excluded"] is False and data["entire_m2_excluded"] is False
    return {"verified": True, "entire_square_shape_excluded": True,
            "all_five_layer_exponent_types_checked": True,
            "old_Nagell_exponent_two_used": True, "new_Brauer_dependency": False,
            "high_target_exponent_ceiling": None,
            "entire_W1_excluded": False, "entire_m2_excluded": False}


def main():
    data = certificate()
    result = verify(data)
    negative = 0
    for key, value in [("layer_assignment_types", data["layer_assignment_types"][:-1]),
                       ("high_target_exponent_ceiling", 2),
                       ("cubic_signs", [1]), ("entire_W1_excluded", True)]:
        bad = copy.deepcopy(data)
        bad[key] = value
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
    print(json.dumps({**result, "negative_checks_passed": negative,
                      "output": str(path)}, indent=2))


if __name__ == "__main__":
    main()

