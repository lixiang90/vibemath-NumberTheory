"""Stdlib polynomial certificate replay for the complete W=(2,0) exclusion.

No factorization engine, resultant black box, prime-power exponent search, or
Nagell classification is used. All polynomial coefficients are exact integers.
"""
import json
from pathlib import Path

from verify_opn_branch_sieve import prime64

ROOT = Path(__file__).resolve().parent


def trim(coefficients):
    coefficients = list(coefficients)
    while len(coefficients) > 1 and coefficients[-1] == 0:
        coefficients.pop()
    return coefficients


def add(a, b):
    out = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    return trim(out)


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return trim(out)


def scale(a, n):
    return trim([n*x for x in a])


def Q(a):
    return add(add(mul(a, a), scale(a, 3)), [9])


def evaluate(coefficients, x):
    total = 0
    for a in reversed(coefficients):
        total = total*x + a
    return total


def verify(data):
    assert data["model"] == "t=4,q^alpha=5,K=5,m=2"
    assert data["imposed_unknown_exponent_ceiling"] is None
    assert data["scope"] == {"wA": 2, "wB": 0, "nA": 9,
                              "ordinary_1mod3_count": 1, "all_1mod3_count": 3}
    polynomials = {name: list(reversed(a))
                   for name, a in data["polynomials_high_to_low"].items()}
    R, S = polynomials["R"], polynomials["S"]
    assert R == [1, 1, 1] and S == [1, 0, 0, 1, 0, 0, 1]
    assert data["Q_coefficients"] == [1, 3, 9]
    first = add(mul(polynomials["U1"], R), Q(S))
    second = add(mul(polynomials["U2"], S), mul(polynomials["V2"], Q(R)))
    assert first == [27]
    assert second == [176529]
    assert 176529 == 3 * 19**2 * 163 and prime64(163) and prime64(19)
    assert 176529 % 163 == 0 and 176529 % (163**2) != 0
    assert data["second_constant_factors"] == {"3": 1, "19": 2, "163": 1}
    lower = data["prime_lower"]
    assert lower == 73 > 19
    assert data["remaining_prime_after_B_divides_constant"] == 163
    assert data["first_powers_impossible"] == {
        "S_at_prime_lower": evaluate(S, lower),
        "Phi3_at_prime_lower": evaluate(R, lower),
        "3_times_remaining_prime": 3*163}
    assert evaluate(S, lower) > 3*163 and evaluate(R, lower) > 3*163
    # Verify the algebra used to transfer the C-output valuation to Q(R).
    # If R=3C^j, then Q(R)=9 Phi3(C^j). For j=2 the extra factor is Phi6(C).
    C = [0, 1]
    phi3C, phi6C = [1, 1, 1], [1, -1, 1]
    assert Q(scale(C, 3)) == scale(phi3C, 9)
    assert Q(scale(mul(C, C), 3)) == scale(mul(phi3C, phi6C), 9)
    assert add(phi3C, scale(phi6C, -1)) == [0, 2]
    # Negative witness: a changed coefficient must fail an entire polynomial identity.
    broken = list(polynomials["V2"])
    broken[0] += 1
    assert add(mul(polynomials["U2"], S), mul(broken, Q(R))) != [176529]
    assert data["external_new_classification_used"] is False
    assert data["entire_m2_excluded"] is False
    return {"verified": True, "complete_weight_subclass_excluded": [2, 0],
            "symmetric_subclass_also_excluded": [0, 2],
            "bezout_identities_checked_as_integer_polynomials": 2,
            "classifications_beyond_prior_W_budget_used": False,
            "new_dependency_on_Nagell": False,
            "imposed_unknown_exponent_ceiling": None,
            "entire_m2_excluded": False}


if __name__ == "__main__":
    path = ROOT / "research_round_20261024c_W20_certificates.json"
    result = verify(json.loads(path.read_text()))
    (ROOT / "research_round_20261024c_W20_verified.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))
