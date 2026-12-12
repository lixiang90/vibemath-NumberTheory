"""Stdlib arithmetic checks for the fixed-K conditional finiteness reductions.

Infinite arguments and imported S-unit theorems are stated in the Markdown.
Finite algebra and examples here do not substitute for those theorems.
"""
from copy import deepcopy
from fractions import Fraction
from pathlib import Path
import json

from verify_opn_branch_sieve import prime64

ROOT = Path(__file__).resolve().parent


def F(j):
    assert isinstance(j, int) and j >= 0
    return (0, 1, 62)[j] if j <= 2 else 2**(9*j+16)


def G(j):
    assert isinstance(j, int) and j >= 0
    return (0, 1)[j] if j <= 1 else 2**(9*j+8)


def valuation(n, p):
    result = 0
    while n % p == 0:
        n //= p
        result += 1
    return result


def certificate():
    toys = []
    for M in (4, 6, 8, 10, 20, 40):
        ps, p = [], 100*M+1
        while len(ps) < M:
            if p % 3 == 1 and prime64(p):
                ps.append(p)
            p += 1
        toys.append({"M": M, "ordinary_primes": ps,
                     "K": 1, "u": M, "t": M, "is_perfect": False})
    return {
        "model": "general_OPN_K_conditional_finiteness",
        "K_only_finiteness_proved": False,
        "external_S_unit_theorem_reproved": False,
        "rank_rows": [{"j": j, "terminal_rank": j,
                       "orientations": 2**j, "BS_log2_bound": 8*(j+1),
                       "uniform_G_log2": 9*j+8, "F": F(j), "G": G(j)}
                      for j in range(13)],
        "internal_L_equals_global_C0": True,
        # Coefficients in K,z,u,L,F,b0, with the common constant +1 omitted.
        "r_internal_coefficients": [1, 1, 3, -1, 1, 0],
        "r_terminal_coefficients": [1, 1, 2, 0, 1, 1],
        # u=b0+b1+b2+h; 2u-L_min=3b0+2b1+b2-u.
        "thin_capacity_slack_coefficients_b0_b1_b2_h": [2, 1, 0, -1],
        "thin_bound_coefficients_b0_b1_b2": [3, 2, 1],
        "explicit_conditional_R_coefficients_K0_G_B_F_constant": [1, 7, 4, 1, 2],
        "same_pure_target_discriminants": [24, 105],
        "height_rows": [{"D": D, "reverse_ball_upper": 2**(D+1)-1}
                        for D in range(13)],
        "toy_examples": toys,
        "toy_uniform_abundancy_upper": [2100, 1287],
        "entire_OPN_finiteness_proved": False}


def verify(data):
    assert data["model"] == "general_OPN_K_conditional_finiteness"
    assert data["K_only_finiteness_proved"] is False
    assert data["external_S_unit_theorem_reproved"] is False
    assert data["entire_OPN_finiteness_proved"] is False
    rows = data["rank_rows"]
    assert [r["j"] for r in rows] == list(range(13))
    for row in rows:
        j = row["j"]
        assert row["terminal_rank"] == j
        assert row["orientations"] == 2**j
        assert row["BS_log2_bound"] == 8*(j+1)
        assert row["uniform_G_log2"] == j+8*(j+1) == 9*j+8
        assert row["F"] == F(j) and row["G"] == G(j)
        assert G(j) <= 2**(9*j+8)
    assert data["internal_L_equals_global_C0"] is True
    assert data["r_internal_coefficients"] == [1, 1, 3, -1, 1, 0]
    assert data["r_terminal_coefficients"] == [1, 1, 2, 0, 1, 1]
    # Check the universal linear identity, not just selected degree samples.
    twice_u = [2, 2, 2, 2]
    minimum_L = [0, 1, 2, 3]
    slack = [x-y for x, y in zip(twice_u, minimum_L)]
    assert slack == data["thin_capacity_slack_coefficients_b0_b1_b2_h"] == [2, 1, 0, -1]
    thin = data["thin_bound_coefficients_b0_b1_b2"]
    assert thin == [3, 2, 1]
    assert [thin[0]-1, thin[1]-1, thin[2]-1, -1] == slack
    assert data["explicit_conditional_R_coefficients_K0_G_B_F_constant"] == [1, 7, 4, 1, 2]
    for K0 in range(9):
        for B in range(6):
            gamma, phi = G(K0+1), F(K0+1)
            U = 3*gamma+2*B
            assert K0+2+2*U+gamma+phi == K0+2+7*gamma+4*B+phi
    assert data["same_pure_target_discriminants"] == [24, 105]
    assert 4**2 < 24 < 5**2 and 10**2 < 105 < 11**2
    heights = data["height_rows"]
    assert [r["D"] for r in heights] == list(range(13))
    for row in heights:
        D = row["D"]
        assert row["reverse_ball_upper"] == sum(2**d for d in range(D+1)) == 2**(D+1)-1
    assert data["toy_uniform_abundancy_upper"] == [2100, 1287]
    assert Fraction(14, 13)*Fraction(3, 2)*Fraction(100, 99) == Fraction(2100, 1287) < 2
    assert [r["M"] for r in data["toy_examples"]] == [4, 6, 8, 10, 20, 40]
    toy_count = 0
    for row in data["toy_examples"]:
        M, ps = row["M"], row["ordinary_primes"]
        assert M >= 4 and M % 2 == 0 and len(ps) == len(set(ps)) == M
        assert all(p > 100*M and p % 3 == 1 and prime64(p) for p in ps)
        N = 13*3**M
        sigma = 14*((3**(M+1)-1)//2)
        for p in ps:
            N *= p*p
            sigma *= p*p+p+1
            assert valuation(p*p+p+1, 3) == 1
        assert row["K"] == 1 and row["u"] == row["t"] == M
        assert valuation(N, 3) == valuation(sigma, 3) == M
        assert row["is_perfect"] is False and sigma < 2*N
        assert Fraction(sigma, N) < Fraction(2100, 1287)
        toy_count += 1
    return {"verified": True, "rank_constant_rows": len(rows),
            "universal_linear_capacity_identity_checked": True,
            "L_is_same_as_C0": True, "toy_Euler_form_K1_examples": toy_count,
            "same_pure_target_discriminants_checked": [24, 105],
            "K_only_finiteness_proved": False, "entire_OPN_finiteness_proved": False,
            "external_unit_equation_theorem_reproved": False,
            "arithmetic_samples_are_not_infinite_theorem_proofs": True}


def main():
    path = ROOT / "research_round_20261025_K_finiteness.json"
    if not path.exists():
        path.write_text(json.dumps(certificate(), indent=2)+"\n")
    data = json.loads(path.read_text())
    result = verify(data)
    checks = []
    def reject(name, mutate):
        other = deepcopy(data)
        mutate(other)
        try:
            verify(other)
        except AssertionError:
            checks.append({"case": name, "rejected": True})
        else:
            raise AssertionError("corruption accepted: "+name)
    reject("wrong_terminal_rank", lambda d: d["rank_rows"][2].__setitem__("terminal_rank", 3))
    reject("wrong_G1", lambda d: d["rank_rows"][1].__setitem__("G", 2))
    reject("omit_internal_capacity", lambda d: d["r_internal_coefficients"].__setitem__(3, 0))
    reject("wrong_thin_row_coefficient", lambda d: d["thin_bound_coefficients_b0_b1_b2"].__setitem__(1, 1))
    reject("false_K_only_finiteness", lambda d: d.__setitem__("K_only_finiteness_proved", True))
    reject("wrong_toy_3_valuation", lambda d: d["toy_examples"][0].__setitem__("t", 6))
    reject("finite_samples_called_theorem_proof", lambda d: d.__setitem__("external_S_unit_theorem_reproved", True))
    result["negative_checks"] = checks
    path.with_name(path.stem+"_verified.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
