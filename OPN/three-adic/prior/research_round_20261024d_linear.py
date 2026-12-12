"""Standard-library checks for W=1, n_A=3 ell structural reductions.

The checker covers all support allocations, exact occupation counts, the
Phi_15 nonsquare identity, and complete exceptional pure chains A<10000.
It does not search or cap an unknown index/exponent.
"""
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path
import json

from verify_opn_branch_sieve import prime64
from verify_research_round_20261024c_W20 import add, mul, scale, evaluate

ROOT = Path(__file__).resolve().parent


def allocations():
    labels = ("B", "P", "Q")
    subsets = [frozenset(c) for size in (1, 2, 3) for c in combinations(labels, size)]
    out = []
    for shared in (None, "B", "P", "Q"):
        for low in subsets:
            if shared is not None and shared not in low:
                continue
            for high in subsets:
                if low & high:
                    continue
                c = len(low & {"P", "Q"}) + len(high & {"P", "Q"})
                c += int(shared in ("P", "Q"))
                if c <= 4:
                    out.append({"shared": shared, "R_support": sorted(low),
                                "Hstar_support": sorted(high), "occupation_lower": c})
    return out


def check_order(row):
    A, B, d = row["A"], row["B"], row["order"]
    factors = {int(p): e for p, e in row["order_factors"].items()}
    assert all(prime64(p) and e >= 1 for p, e in factors.items())
    assert prod(p**e for p, e in factors.items()) == d
    assert (B-1) % d == 0 and pow(A, d, B) == 1
    assert all(pow(A, d//p, B) != 1 for p in factors)
    ell = d//3 if d % 3 == 0 else None
    admissible = ell is not None and ell >= 5 and ell % 2 and prime64(ell)
    assert not admissible


def verify(data):
    assert data["model"] == "t=4,q^alpha=5,K=5,m=2,W=1,nA=3ell"
    assert data["imposed_unknown_exponent_ceiling"] is None
    actual = allocations()
    assert actual == data["support_allocations"]
    assert all(len(row["R_support"]) == 1 or len(row["Hstar_support"]) == 1 for row in actual)
    weakest = [r for r in actual if r["occupation_lower"] == 1]
    expected = []
    for ordinary in ("P", "Q"):
        expected.extend([
            {"shared": None, "R_support": ["B"], "Hstar_support": [ordinary], "occupation_lower": 1},
            {"shared": None, "R_support": [ordinary], "Hstar_support": ["B"], "occupation_lower": 1},
            {"shared": "B", "R_support": ["B"], "Hstar_support": [ordinary], "occupation_lower": 1}])
    key = lambda r: (str(r["shared"]), str(r["R_support"]), str(r["Hstar_support"]))
    assert sorted(weakest, key=key) == sorted(expected, key=key)
    assert all(row["occupation_lower"] >= 2 for row in actual if row["shared"] in ("P", "Q"))
    for C in range(1, 5):
        assert data["occupation_bounds"][str(C)] == {
            "omega_upper": 74-C, "nonmixed_ordinary_upper": 8-C}
    # The primitive-coprime assertion is infinite-range; this checks its arithmetic implementation.
    sample_count = 0
    for A in range(73, 501):
        if A % 3 != 1 or not prime64(A):
            continue
        R0 = (A*A+A+1)//3
        for ell in (5, 7, 11, 13, 17, 19, 23, 29, 31):
            H = (A**(2*ell)+A**ell+1)//(A*A+A+1)
            epsilon = int(R0 % ell == 0)
            assert gcd(R0, H//ell**epsilon) == 1
            assert H % ell == 0 if epsilon else H % ell != 0
            if epsilon:
                assert H % (ell*ell) != 0
            assert H//ell**epsilon > 1
            middle = (A**ell-1)//(A-1)
            assert gcd(middle, (A*A+A+1)*H) == 1
            sample_count += 1
    # Exact quartic identity yields ell | (A-1)(A+2)(A^2+A+7) in the exception.
    R = [1, 1, 1]
    G = mul(mul([-1, 1], [2, 1]), [7, 1, 1])
    assert G == add(add(mul(R, R), scale(R, 3)), [-18])
    assert 73**2 > 27 and 73**8 > 27
    # The side lemma Phi_15(x) nonsquare for all odd x>=7 uses an exact square-root approximation.
    F = [1, -1, 0, 1, -1, 1, 0, -1, 1]
    Pnum = [-37, 56, -16, -64, 128]
    gap = add(scale(F, 16384), scale(mul(Pnum, Pnum), -1))
    assert gap == [15015, -12240, -4320, 13440]
    residues = sorted({evaluate(Pnum, r) % 128 for r in range(1, 128, 2)})
    assert residues == [3, 19, 35, 51, 67, 83, 99, 115]
    assert min(128-r for r in residues) == 13 and 105 < 26*(7-1)
    # All coefficients after translating x=7+y are positive for the requisite inequalities.
    def shift7(p):
        out = [0]
        power = [1]
        for c in p:
            out = add(out, scale(power, c))
            power = mul(power, [7, 1])
        return out
    assert all(c > 0 for c in shift7(gap))
    assert all(c > 0 for c in shift7([ -15015, 12240, 4320]))
    assert all(c > 0 for c in shift7([-37, 56, -16, 64]))
    # Complete conditional interval, not a bound imposed on the general theorem.
    bound = data["exceptional_source_interval_upper_exclusive"]
    assert bound == 10000
    expected_chains = []
    for A in range(73, bound):
        if A % 3 != 1 or not prime64(A):
            continue
        P = (A*A+A+1)//3
        if not prime64(P):
            continue
        value = (P*P+P+1)//3
        for e in (1, 2):
            B = value if e == 1 else isqrt(value)
            if B**e == value and prime64(B):
                expected_chains.append((A, P, B, e))
    assert [(r["A"], r["P"], r["B"], r["e"]) for r in data["exceptional_chains"]] == expected_chains
    assert len(expected_chains) == 16
    for row in data["exceptional_chains"]:
        check_order(row)
    assert data["entire_W1_excluded"] is False
    return {"verified": True, "support_allocations_checked": len(actual),
            "weak_boundary_allocations": len(weakest),
            "cyclotomic_gcd_samples": sample_count,
            "complete_exceptional_chains_below10000_excluded": len(expected_chains),
            "exceptional_source_necessary_lower": 10000,
            "Phi15_nonsquare_identity_checked": True,
            "entire_W1_excluded": False, "unknown_exponent_ceiling_imposed": None}


if __name__ == "__main__":
    path = ROOT / "research_round_20261024d_linear.json"
    result = verify(json.loads(path.read_text()))
    path.with_name(path.stem + "_verified.json").write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps(result, indent=2))
