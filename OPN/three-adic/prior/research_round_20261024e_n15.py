"""Exact stdlib certificates for three infinite support exclusions at n_A=15.

The infinite arguments are in the matching Markdown. This checks all support
allocations, integer Bezout identities, finite residual targets, and the older
Phi_15 nonsquare identity. It does not claim the full n_A=15 class is closed.
"""
from copy import deepcopy
from itertools import combinations, permutations
from math import isqrt, prod
from pathlib import Path
import json

from verify_opn_branch_sieve import prime64

ROOT = Path(__file__).resolve().parent


def add(a, b):
    out = [0] * max(len(a), len(b))
    for i, c in enumerate(a):
        out[i] += c
    for i, c in enumerate(b):
        out[i] += c
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, c in enumerate(a):
        for j, d in enumerate(b):
            out[i+j] += c*d
    return add(out, [0])


def scale(a, c):
    return add([c*x for x in a], [0])


def evaluate(a, x):
    out = 0
    for c in reversed(a):
        out = out*x + c
    return out


def rem(a, b):
    out = a[:]
    while len(out) >= len(b):
        assert b[-1] == 1
        k, c = len(out)-len(b), out[-1]
        out = add(out, [0]*k + scale(b, -c))
    return out


def support_allocations():
    labels = ("B", "P", "Q")
    subsets = [set(c) for k in (1, 2, 3) for c in combinations(labels, k)]
    rows = []
    for low in subsets:
        for high in subsets:
            if low & high:
                continue
            if "B" not in low | high:
                rule = "B_absent_from_both_layers"
            elif "B" in low and len(low) > 1:
                rule = "mixed_low_layer"
            elif "B" in high and len(high) > 1:
                rule = "mixed_high_layer"
            else:
                rule = "remaining_pure_B_layer"
            rows.append({"R0": sorted(low), "H": sorted(high), "rule": rule})
    return rows


def certificate():
    return {
        "model": "t=4,q^alpha=5,K=5,m=2,W=1,nA=15",
        "minimum_A": 1000,
        "minimum_other_1_target": 73,
        "support_allocations": support_allocations(),
        "third_layer_singletons": [dict(zip(("R0", "H", "G1"), p))
                                     for p in permutations(("B", "P", "Q"))],
        "bridge_identity": {
            "U_high_to_low": [-134795, 82771, 658331, 2387179],
            "V_high_to_low": [134795, -487156, -410018, 1474944, 2363278,
                                -5633867, -6768039, 17942671],
            "constant": 235641902,
            "constant_factors": {"2": 1, "61": 1, "631": 1, "3061": 1}},
        "bridge_receiver_trials": [
            {"B": b, "e": e, "discriminant": 12*b**e-3,
             "square_root_floor": isqrt(12*b**e-3),
             "P_if_square": (isqrt(12*b**e-3)-1)//2
                 if isqrt(12*b**e-3)**2 == 12*b**e-3 else None}
            for b in (631, 3061) for e in (1, 2)],
        "mixed_high_residuals": [
            {"Q": 631, "sigma_factors": {"3": 1, "307": 1, "433": 1}},
            {"Q": 3061, "sigma_factors": {"3": 1, "7": 1, "446323": 1}}],
        "third_identity": {
            "U_high_to_low": [916, 2049, 1695, 22272, 42198, 67501],
            "V_high_to_low": [-916, -217, 1487, -23679],
            "constant": 683155,
            "constant_factors": {"5": 1, "11": 1, "12421": 1}},
        "third_residual": {"Q": 12421,
                            "sigma_factors": {"3": 1, "37": 1, "313": 1, "4441": 1}},
        "pure_H_C2_single_ordinary_closed": True,
        "second_bridge_identity": {
            "U_high_to_low": [5564434800281196990, 19981992876755834283,
                51977505526479756784, 1496031483211694883, -88441809221416907499,
                -747955843939704864453, -1815585459791548550152, -4161599348732568427699],
            "V_high_to_low": [-5564434800281196990, 7840181124650150667,
                25674719656174626671, 5966045833446645215, -19182180211881293275,
                -200597959269463342054, -186823113569384713668, 871683226261209386769],
            "constant": 1084570750251517955646782,
            "constant_factors": {"2": 1, "31": 1, "9511": 1, "576151": 1,
                                  "3192299990401": 1}},
        "second_bridge_receiver_trials": [
            {"B": 3192299990401, "e": e,
             "discriminant": 12*3192299990401**e-3,
             "square_root_floor": isqrt(12*3192299990401**e-3)} for e in (1, 2)],
        "second_bridge_reverse_A": {"A": 1249, "R_factors": {"3": 1, "73": 1, "7129": 1}},
        "remaining_layer_forms": ["R0=B^i (i=1 or 2)", "H=B^v (v odd)"],
        "Phi5_has_no_1mod3_prime_target": True,
        "Phi5_ordinary_2mod3_targets_preserved": True,
        "entire_nA15_excluded": False,
        "unknown_exponent_ceiling_imposed": None}


def verify(data):
    assert data["model"] == "t=4,q^alpha=5,K=5,m=2,W=1,nA=15"
    assert data["minimum_A"] == 1000 and data["minimum_other_1_target"] == 73
    assert data["unknown_exponent_ceiling_imposed"] is None
    assert data["entire_nA15_excluded"] is False
    assert data["Phi5_has_no_1mod3_prime_target"] is True
    assert data["Phi5_ordinary_2mod3_targets_preserved"] is True
    assert data["remaining_layer_forms"] == ["R0=B^i (i=1 or 2)", "H=B^v (v odd)"]
    R, G = [1, 1, 1], [1, 1, 1, 1, 1]
    H = [1, -1, 0, 1, -1, 1, 0, -1, 1]
    assert mul(R, H) == [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]
    assert mul([-1, 1], G) == [-1, 0, 0, 0, 0, 1]
    assert rem(H, R) == [0, -5] and rem(G, R) == [1, 1]
    # The two coprime 3-related supports have exactly twelve allocations.
    rows = support_allocations()
    assert len(rows) == 12 and data["support_allocations"] == rows
    assert sum(r["rule"] == "remaining_pure_B_layer" for r in rows) == 6
    assert data["third_layer_singletons"] == [dict(zip(("R0", "H", "G1"), p))
                                             for p in permutations(("B", "P", "Q"))]
    # Correct normalization: R=3 P^j, Phi3(P)=3 B^e implies F=R^2+3R+9.
    F = add(add(mul(R, R), scale(R, 3)), [9])
    assert F == [13, 5, 6, 2, 1]
    node = data["bridge_identity"]
    assert add(mul(list(reversed(node["U_high_to_low"])), H),
               mul(list(reversed(node["V_high_to_low"])), F)) == [node["constant"]]
    fs = {int(p): e for p, e in node["constant_factors"].items()}
    assert fs == {2: 1, 61: 1, 631: 1, 3061: 1}
    assert prod(p**e for p, e in fs.items()) == node["constant"]
    assert all(prime64(p) for p in fs)
    # Under H=B^v, odd v implies B=1 mod8. In particular no prime in the
    # first bridge constant can divide Phi3(P), so P must output to Q.
    assert all(evaluate(H, a) % 8 == 1 for a in (1, 3, 5, 7))
    assert all(p % 8 != 1 for p in (61, 631, 3061))
    assert data["pure_H_C2_single_ordinary_closed"] is True
    K = add(add(mul(F, F), scale(F, 27)), [729])
    node = data["second_bridge_identity"]
    assert add(mul(list(reversed(node["U_high_to_low"])), H),
               mul(list(reversed(node["V_high_to_low"])), K)) == [node["constant"]]
    fs = {int(p): e for p, e in node["constant_factors"].items()}
    assert fs == {2: 1, 31: 1, 9511: 1, 576151: 1, 3192299990401: 1}
    assert prod(p**e for p, e in fs.items()) == node["constant"]
    assert all(prime64(p) for p in fs)
    Bs = [p for p in fs if p >= 73 and p % 3 == 1 and p % 8 == 1]
    assert Bs == [3192299990401]
    expected = []
    for B in Bs:
        for e in (1, 2):
            d = 12*B**e-3
            s = isqrt(d)
            assert s*s != d
            expected.append({"B": B, "e": e, "discriminant": d, "square_root_floor": s})
    assert data["second_bridge_receiver_trials"] == expected
    row = data["second_bridge_reverse_A"]
    assert row["A"] == 1249 and prime64(1249)
    assert 13**2+13*27+27**2 == 1249
    fs = {int(p): e for p, e in row["R_factors"].items()}
    assert fs == {3: 1, 73: 1, 7129: 1}
    assert prod(p**e for p, e in fs.items()) == evaluate(R, 1249)
    assert all(prime64(p) for p in fs)
    expected = []
    fs = {int(p): e for p, e in data["bridge_identity"]["constant_factors"].items()}
    for B in sorted(p for p in fs if p >= 73 and p % 3 == 1):
        for e in (1, 2):
            d = 12*B**e-3
            s = isqrt(d)
            P = (s-1)//2 if s*s == d else None
            assert P is None or P < 73
            expected.append({"B": B, "e": e, "discriminant": d,
                             "square_root_floor": s, "P_if_square": P})
    assert data["bridge_receiver_trials"] == expected
    # Mixed-H finite residuals: 3061 has absent7; 631 requires two small
    # non3 targets, while A>=1000 and its sole other ordinary P>577.
    assert [r["Q"] for r in data["mixed_high_residuals"]] == [631, 3061]
    for row in data["mixed_high_residuals"]:
        fs = {int(p): e for p, e in row["sigma_factors"].items()}
        assert prod(p**e for p, e in fs.items()) == row["Q"]**2+row["Q"]+1
        assert all(prime64(p) and e >= 1 for p, e in fs.items())
    assert (1000*1000+1000+1)//3 > 577**2
    assert 73**8 > 27 and 73**4 > 9
    assert prod([2, 3**2, 7]) == 126
    # The third 1mod3 layer yields Q|G and Q|R^3-27.
    J = add(mul(mul(R, R), R), [-27])
    node = data["third_identity"]
    assert add(mul(list(reversed(node["U_high_to_low"])), G),
               mul(list(reversed(node["V_high_to_low"])), J)) == [node["constant"]]
    fs = {int(p): e for p, e in node["constant_factors"].items()}
    assert fs == {5: 1, 11: 1, 12421: 1}
    assert prod(p**e for p, e in fs.items()) == node["constant"]
    assert all(prime64(p) for p in fs)
    row = data["third_residual"]
    assert row["Q"] == 12421
    fs = {int(p): e for p, e in row["sigma_factors"].items()}
    assert fs == {3: 1, 37: 1, 313: 1, 4441: 1}
    assert prod(p**e for p, e in fs.items()) == 12421**2+12421+1
    assert all(prime64(p) for p in fs)
    # Independent integer identity for Phi15 nonsquare, all odd x>=7.
    Pnum = [-37, 56, -16, -64, 128]
    gap = add(scale(H, 16384), scale(mul(Pnum, Pnum), -1))
    assert gap == [15015, -12240, -4320, 13440]
    residues = sorted({evaluate(Pnum, r) % 128 for r in range(1, 128, 2)})
    assert residues == [3, 19, 35, 51, 67, 83, 99, 115]
    assert min(128-r for r in residues) == 13 and 105 < 26*(7-1)
    def shift7(p):
        out, power = [0], [1]
        for c in p:
            out = add(out, scale(power, c))
            power = mul(power, [7, 1])
        return out
    assert all(c > 0 for c in shift7(gap))
    assert all(c > 0 for c in shift7([-15015, 12240, 4320]))
    assert all(c > 0 for c in shift7([-37, 56, -16, 64]))
    return {"verified": True, "two_layer_support_allocations": 12,
            "infinite_mixed_or_B_absent_support_allocations_excluded": 6,
            "pure_B_bridge_receiver_branches_excluded": 4,
            "third_1mod3_layer_allocations_excluded": 6,
            "pure_H_Ctotal2_single_ordinary_layer_closed": True,
            "Phi5_has_no_1mod3_prime_target": True,
            "Phi5_ordinary_2mod3_targets_preserved": True,
            "entire_nA15_excluded": False, "unknown_exponent_ceiling_imposed": None}


def main():
    path = ROOT / "research_round_20261024e_n15.json"
    if not path.exists():
        path.write_text(json.dumps(certificate(), indent=2) + "\n")
    data = json.loads(path.read_text())
    result = verify(data)
    cases = []
    def reject(name, mutate):
        other = deepcopy(data)
        mutate(other)
        try:
            verify(other)
        except AssertionError:
            cases.append({"case": name, "rejected": True})
        else:
            raise AssertionError("corrupt certificate accepted: " + name)
    reject("missing_support_allocation", lambda d: d["support_allocations"].pop())
    reject("missing_bridge_B_branch", lambda d: d["bridge_receiver_trials"].pop())
    reject("wrong_cleared_denominator_polynomial", lambda d: d["bridge_identity"]["V_high_to_low"].__setitem__(0, 134796))
    reject("missing_third_layer_allocation", lambda d: d["third_layer_singletons"].pop())
    reject("missing_second_bridge_branch", lambda d: d["second_bridge_receiver_trials"].pop())
    reject("ordinary2_targets_incorrectly_removed", lambda d: d.__setitem__("Phi5_ordinary_2mod3_targets_preserved", False))
    reject("false_entire_n15_closed", lambda d: d.__setitem__("entire_nA15_excluded", True))
    result["negative_checks"] = cases
    path.with_name(path.stem+"_verified.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
