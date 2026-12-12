"""Independent standard-library verifier for complete mixed-source mass bounds.

No imports from the discovery module, no factoring, no truncation of indices.
The cited application is to sum(log(sigma(p^2)/p^2)) over prime sources whose
entire Phi_3 output is supported on two fixed distinct primes A and B.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt
import json


def _small_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n)+1))


def verify_mass_certificate(data):
    """Return the certified rational upper bound for the whole infinite sum."""
    assert data["method"] == "periodic_square_filters_and_exact_holes"
    assert data["mixed_index_truncation"] is None
    A, B, a, b = (data[k] for k in ("A", "B", "a", "b"))
    assert 4 < A < B and a == isqrt(A) and b == isqrt(B)
    moduli = data["moduli"]
    assert len(set(moduli)) == len(moduli)
    assert all(_small_prime(m) for m in moduli)
    pa, pb = data["period_A"], data["period_B"]
    assert pa >= 1 and pb >= 1
    # A base equal to a filter prime is identically zero for exponents >=1.
    for m in moduli:
        assert A % m == 0 or (gcd(A, m) == 1 and pow(A, pa, m) == 1)
        assert B % m == 0 or (gcd(B, m) == 1 and pow(B, pb, m) == 1)
    squares = {m: {x*x % m for x in range(m)} for m in moduli}
    xweights = [a**(pa-i) for i in range(1, pa+1)]
    yweights = [b**(pb-j) for j in range(1, pb+1)]
    left = {m: [pow(A, i, m) for i in range(1, pa+1)] for m in moduli}
    right = {m: [pow(B, j, m) for j in range(1, pb+1)] for m in moduli}
    numerator, count = 0, 0
    for i in range(pa):
        for j in range(pb):
            if all((4*left[m][i]*right[m][j]-3) % m in squares[m] for m in moduli):
                numerator += xweights[i]*yweights[j]
                count += 1
    weight = F(numerator, (a**pa-1)*(b**pb-1))
    assert data["allowed_period_cells"] == count
    assert F(*data["periodic_weight"]) == weight
    removed, seen = F(0), set()
    for cell in data["deleted_cells"]:
        i, j, root = (cell[k] for k in ("i", "j", "floor_sqrt"))
        assert i >= 1 and j >= 1 and (i, j) not in seen
        seen.add((i, j))
        disc = 4*A**i*B**j-3
        assert root*root < disc < (root+1)**2
        # Avoid subtracting a cell already removed by an infinite residue class.
        assert all(disc % m in squares[m] for m in moduli)
        removed += F(1, a**i*b**j)
    residual = weight-removed
    assert residual >= 0
    mass = F(a*b, a*b-2)*residual
    assert F(*data["mass"]) == mass
    return mass


def verify_mass(data):
    return verify_mass_certificate(data)


if __name__ == "__main__":
    import argparse
    from pathlib import Path
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("certificate")
    args = ap.parse_args()
    data = json.loads(Path(args.certificate).read_text(encoding="utf8"))
    mass = verify_mass_certificate(data)
    print(json.dumps({"verified": True, "mass": [mass.numerator, mass.denominator],
                      "decimal": float(mass)}, indent=2))
