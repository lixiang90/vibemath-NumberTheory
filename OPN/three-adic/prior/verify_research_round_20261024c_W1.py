"""Standard-library replay of the entire W=1,A=313 conditional exclusion.

The analytic source count uses the established n=3 pure-output classification;
the new primitive-occupancy and return lemmas have independent proofs in the note.
"""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import json

from verify_remaining_k4 import replay
from verify_opn_branch_sieve import prime64, h
from verify_opn_analytic import small_primes
from verify_opn_mixed_lattice import verify_mass_certificate

ROOT = Path(__file__).resolve().parent


def verify(data):
    assert data["model"] == "t=4,q^alpha=5,K=5,m=2,W=1,A=313"
    assert data["unknown_exponent_ceiling"] is None
    assert data["mixed_index_truncation"] is None
    assert data["entire_W1_excluded"] is False
    A, B, cut = data["A"], data["B"], data["cut"]
    assert A == 313 and B == 181 and cut >= 73
    assert all(prime64(p) for p in (A, B, 79, 139))
    forcing = data["B_forcing"]
    assert forcing["Phi3_A"] == {"3": 1, "181": 2}
    assert A*A+A+1 == 3*181**2
    assert forcing["Phi3_181"] == {"3": 1, "79": 1, "139": 1}
    assert 181**2+181+1 == 3*79*139
    assert forcing["bad_ordinary_outputs"] == [[79, 7], [139, 13]]
    assert (79*79+79+1) % 7 == 0 and (139*139+139+1) % 13 == 0
    # The model itself excludes 7 and forces exponent >=4 at 11.
    assert h(3, 4)*h(5, 1)*h(7, 2) > 2
    assert 3**4+3**3+3**2+3+1 == 11**2
    assert 11*11+11+1 == 7*19
    base_lower = h(3, 4)*h(5, 1)*h(11, 4)
    assert all(base_lower*h(p, 2) > 2 for p in small_primes(7, 73) if p != 11)
    assert data["ordinary_one_mod3_upper"] == 2
    assert data["high_to_ordinary_capacity_lower"] == 1
    assert data["finite_nonmixed_ordinary_upper"] == 2+(2*2-1)+2 == 7
    assert data["occupation_counts"] == {
        "nA=3ell": {"C": 1, "omega_upper": 73, "nonmixed_upper": 7},
        "nA=3ell2": {"C": 2, "omega_upper": 72, "nonmixed_upper": 6}}
    rows = data["rows"]
    assert [r["p"] for r in rows] == [p for p in small_primes(73, cut) if p not in {A, B}]
    assert all(not r.get("unresolved") and replay(r, {A, B}, limit=2)[0] for r in rows)
    assert data["allowed"] == []
    T = data["T_lower"]
    assert T == 191 and prime64(T) and T % 3 == 2
    required = [p for p in small_primes(83, T) if p % 3 == 2]
    assert [r["p"] for r in data["excluded_small_T"]] == required
    low = base_lower*h(A, 4)*h(B, 4)
    for rec in data["excluded_small_T"]:
        actual = low*h(rec["p"], 4)
        assert actual == F(*rec["lower"]) > 2
    mc = data["mass_certificate"]
    assert (mc["A"], mc["B"]) == tuple(sorted((A, B)))
    mass = verify_mass_certificate(mc)
    finite = F(1331, 675)*F(A, A-1)*F(B, B-1)*F(T, T-1)*F(cut, cut-1)**7
    upper = finite/(1-mass)
    assert F(*data["finite_upper"]) == finite
    assert F(*data["upper"]) == upper < 2
    square_upper = upper/F(cut, cut-1)
    assert F(*data["square_shape_upper"]) == square_upper < 2
    assert data["closed"] is True
    return {"verified": True, "scope": data["model"], "ordinary_rows": len(rows),
            "ordinary_cut": cut, "B_forced": B, "T_lower": T,
            "upper": [upper.numerator, upper.denominator], "upper_decimal": float(upper),
            "square_shape_upper_decimal": float(square_upper),
            "entire_A313_W1_excluded": True, "entire_W1_excluded": False,
            "unknown_exponent_ceiling": None, "mixed_index_truncation": None}


if __name__ == "__main__":
    certificate = ROOT / "research_round_20261024c_W1_certificates.json"
    result = verify(json.loads(certificate.read_text(encoding="utf8")))
    (ROOT / "research_round_20261024c_W1_verified.json").write_text(
        json.dumps(result, indent=2)+"\n", encoding="utf8")
    print(json.dumps(result, indent=2))
