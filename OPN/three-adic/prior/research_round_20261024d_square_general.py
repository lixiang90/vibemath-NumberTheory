"""Independent exact arithmetic for the A=13 exception to the square theorem.

The infinite proof is in the accompanying note. No factorization of the large
cofactor is assumed: its prime factors are classified by the cyclotomic order
lemma. This supplements, and does not modify, the model square certificate.
"""
from math import prod
from pathlib import Path
import copy
import json

from research_round_20261024d_square import verify as verify_model
from verify_opn_branch_sieve import prime64

ROOT = Path(__file__).resolve().parent


def certificate():
    A, ell = 13, 61
    layer = (A**(2*ell) + A**ell + 1) // (A*A+A+1)
    rem = layer
    valuations = {}
    for p in (61, 367):
        e = 0
        while rem % p == 0:
            rem //= p
            e += 1
        valuations[str(p)] = e
    return {
        "scope": "exactly four 1mod3 primes, at least two ordinary; n_A=3*ell^2",
        "model_square_certificate": "research_round_20261024d_square.json",
        "exceptional_source": 13,
        "first_layer": {"3": 1, "61": 1},
        "first_target_ordinary": {
            "ordinary_source": 61, "outputs": {"3": 1, "13": 1, "97": 1},
            "new_target": 97, "new_target_order": 96,
            "order_prime_divisors": [2, 3], "contradiction": "even_order_in_odd_index"},
        "first_target_arbitrary": {
            "B": 61, "nonshared_ell": "ordinary_layer_values_are_powers_congruent_to_1_mod_13",
            "shared_ell": 61, "shared_layer_index": 183,
            "primitive_witness": 367, "primitive_order": 183,
            "layer_value": layer, "valuations": valuations, "remaining_cofactor": rem,
            "remaining_cofactor_factorization": None,
            "required_distinct_targets": 4, "available_distinct_targets": 3},
        "old_Nagell_exponent_two_used": True,
        "general_square_shape_excluded": True,
        "entire_W1_excluded": False,
        "unknown_exponent_ceiling": None}


def verify(data):
    assert data["scope"] == "exactly four 1mod3 primes, at least two ordinary; n_A=3*ell^2"
    assert data["model_square_certificate"] == "research_round_20261024d_square.json"
    model = json.loads((ROOT / data["model_square_certificate"]).read_text(encoding="utf8"))
    assert verify_model(model)["entire_square_shape_excluded"]
    assert data["exceptional_source"] == 13
    assert data["first_layer"] == {"3": 1, "61": 1}
    assert 13**2+13+1 == 3*61
    ordinary = data["first_target_ordinary"]
    assert ordinary == {"ordinary_source": 61, "outputs": {"3": 1, "13": 1, "97": 1},
                        "new_target": 97, "new_target_order": 96,
                        "order_prime_divisors": [2, 3],
                        "contradiction": "even_order_in_odd_index"}
    assert all(prime64(p) for p in (13, 61, 97, 367))
    assert 61**2+61+1 == 3*13*97
    assert pow(13, 96, 97) == 1
    assert all(pow(13, 96//r, 97) != 1 for r in (2, 3))
    high = data["first_target_arbitrary"]
    assert high["B"] == high["shared_ell"] == 61
    assert high["nonshared_ell"] == "ordinary_layer_values_are_powers_congruent_to_1_mod_13"
    assert high["shared_layer_index"] == high["primitive_order"] == 183
    assert high["primitive_witness"] == 367
    assert pow(13, 183, 367) == 1
    assert all(pow(13, 183//r, 367) != 1 for r in (3, 61))
    layer = high["layer_value"]
    assert layer*183 == 13**122+13**61+1
    assert high["valuations"] == {"61": 1, "367": 1}
    cofactor = high["remaining_cofactor"]
    assert layer == 61*367*cofactor
    assert cofactor > 1 and cofactor % 61 and cofactor % 367
    assert high["remaining_cofactor_factorization"] is None
    assert (high["required_distinct_targets"], high["available_distinct_targets"]) == (4, 3)
    # The universal inequalities used away from the exceptional source hold
    # already at A=7. Their monotonic algebraic forms are proved in the note.
    A = 7
    assert 8*A**8 > 243
    assert (A-4)*(A+2) > 0
    assert A*A > 4*(A+2)
    assert 5*A*A > 4*A+28
    assert 2*A*A-7*A-7 > 0
    assert data["old_Nagell_exponent_two_used"] is True
    assert data["general_square_shape_excluded"] is True
    assert data["entire_W1_excluded"] is False
    assert data["unknown_exponent_ceiling"] is None
    return {"verified": True, "general_square_shape_excluded": True,
            "A13_ordinary_branch_order": 96,
            "A13_shared_branch_distinct_targets_lower": 4,
            "large_cofactor_factored": False,
            "unknown_exponent_ceiling": None, "entire_W1_excluded": False}


def main():
    data = certificate()
    result = verify(data)
    negative = 0
    for path, bad_value in [(('first_target_ordinary', 'new_target_order'), 3),
                            (('first_target_arbitrary', 'remaining_cofactor'), 1),
                            (('first_target_arbitrary', 'required_distinct_targets'), 3),
                            (('entire_W1_excluded',), True)]:
        bad = copy.deepcopy(data)
        cursor = bad
        for key in path[:-1]:
            cursor = cursor[key]
        cursor[path[-1]] = bad_value
        try:
            verify(bad)
        except AssertionError:
            negative += 1
        else:
            raise AssertionError("damaged certificate accepted")
    result['negative_checks_passed'] = negative
    (ROOT / 'research_round_20261024d_square_general.json').write_text(
        json.dumps(data, indent=2)+'\n', encoding='utf8')
    (ROOT / 'research_round_20261024d_square_general_verified.json').write_text(
        json.dumps(result, indent=2)+'\n', encoding='utf8')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
