"""Replay the three short-index exclusions with exact integer arithmetic.

Run with Python's standard library. The October verifier supplies the support
classification and the certified ordinary chains. Infinite arguments used to
reduce to the finite checks are in research_round_20261120.md.
"""

import argparse
import json
from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path

import verify_research_round_20261024e as october
from verify_configuration_i_closure import primes_small, proper_power, strip
from verify_remaining_k4 import delta
from verify_research_round_20261024e_n21_low_cover import phi, read as read_pool


CERTIFICATE = Path(__file__).with_name("research_round_20261120_certificate.json")
ELLS = (5, 7, 11)
ORDINARY_CUT = 6001
B_CUT = 1500
EXPONENT_PERIOD = 55440


def high_layer(a, ell):
    """Phi_(3*ell)(a) for a prime ell other than 3, including a = 1."""
    value, remainder = divmod(phi(a**ell), phi(a))
    assert remainder == 0
    return value


def check_low_pairs(open_bases, seeds):
    # An actual small ordinary seed forces a 1 mod 3 ordinary prime r | s.
    # If r does not divide H, only the other ordinary prime is available to H.
    bound = phi(max(seeds))
    rows = []
    for ell in ELLS:
        for a in open_bases[str(3 * ell)]:
            b, remainder = divmod(phi(a), 3)
            assert remainder == 0
            high = high_layer(a, ell)
            assert high > 1 and isqrt(high)**2 != high
            checked = 0
            for p in seeds:
                if p in (a, b):
                    continue  # The seed furnished by the abundance bound is ordinary.
                witness = p if p % 3 == 1 else strip(strip(phi(p), a), b)
                assert 1 < witness <= bound and gcd(witness, high) == 1, (ell, a, p)
                checked += 1

            # Under the candidate hypotheses H would itself be the second prime.
            residual, remainder = divmod(phi(high), 3)
            assert remainder == 0 and gcd(residual, 3 * a * b * high) == 1
            assert residual > bound**2, (ell, a)
            rows.append({"n_A": 3 * ell, "A": a, "B": b, "H": high,
                         "ordinary_seeds_checked": checked,
                         "residual_decimal_digits": len(str(residual))})
    return {"small_ordinary_target_upper": bound, "pairs": rows,
            "seed_pair_checks": sum(row["ordinary_seeds_checked"] for row in rows)}


def high_base_cover(pool, small_primes):
    # If A >= 6001 and B >= 1500, an ordinary prime below 6001 must occur.
    # The mixed tail is the full double geometric series from the October notes.
    mass = delta(isqrt(ORDINARY_CUT), isqrt(B_CUT))
    tail_factor = Fraction(ORDINARY_CUT, ORDINARY_CUT - 1)
    upper = (Fraction(1331, 675) * Fraction(83, 82) * tail_factor
             * Fraction(B_CUT, B_CUT - 1) * tail_factor**5 / (1 - mass))
    assert 0 < mass < 1 and upper < 2

    a_candidates = sorted(a for a in pool | set(small_primes) if a >= 1000 and a % 3 == 1)
    for ell in ELLS:
        for a in a_candidates:
            assert not proper_power(high_layer(a, ell)), (ell, a)
    # v=1 is excluded analytically. All remaining H must be proper powers.
    # The pool also contains primes below 73, eliminated by the original model.
    b_candidates = pool | {p for p in small_primes if 73 <= p < B_CUT}
    cover = {"abundance_upper": [upper.numerator, upper.denominator],
             "A_lower_cut": ORDINARY_CUT, "B_lower_cut": B_CUT,
             "A_bases_checked_per_index": len(a_candidates),
             "A_values_that_gave_a_proper_power": 0}
    return b_candidates, cover


def first_excluding_modulus(b, images):
    """Discard exponent congruence classes, keeping the same exponent at every prime."""
    survivors = range(1, EXPONENT_PERIOD, 2)
    for prime, image in images.items():
        if b == prime:
            continue  # Fermat periodicity below needs a unit.
        period = prime - 1
        allowed = {e for e in range(period) if pow(b, e, prime) in image}
        survivors = [e for e in survivors if e % period in allowed]
        if not survivors:
            return prime
    raise AssertionError(f"open modular case for B={b}, e={survivors[:10]}")


def check_high_residues(b_candidates, small_primes):
    moduli = [p for p in small_primes if EXPONENT_PERIOD % (p - 1) == 0]
    cases = []
    for ell in ELLS:
        # Nonsquareness in the October proof makes v odd. H is 1 mod 8 on odd A.
        assert all(high_layer(a, ell) % 8 == 1 for a in (1, 3, 5, 7))
        bases = sorted(b for b in b_candidates if b >= 73 and (b - 1) % (24 * ell) == 0)
        images = {p: {high_layer(a, ell) % p for a in range(1, p)} for p in moduli}
        by_last_prime = {}
        for b in bases:
            prime = first_excluding_modulus(b, images)
            by_last_prime.setdefault(prime, []).append(b)
        cases.append({"n_A": 3 * ell, "B_candidates": len(bases),
                      "B_by_last_modulus": {str(p): by_last_prime[p] for p in sorted(by_last_prime)},
                      "surviving_B": []})
    return {"exponent_period": EXPONENT_PERIOD, "odd_exponent_classes": EXPONENT_PERIOD // 2,
            "available_prime_moduli": moduli, "cases": cases}


def first_sieve_for_index_39():
    """A unit class is forbidden if an absent prime divides sigma(A^38)."""
    forbidden = {}
    for prime in primes_small(7, 73):
        if prime == 11:
            continue
        bad = [a for a in range(1, prime)
               if sum(pow(a, j, prime) for j in range(39)) % prime == 0]
        if bad:
            forbidden[prime] = bad
    all_units = prod(p - 1 for p in forbidden)
    survivors = prod(p - 1 - len(residues) for p, residues in forbidden.items())
    return {"modulus": prod(forbidden), "reduced_classes": all_units,
            "surviving_classes": survivors, "entire_n_A_39_excluded": False,
            "forbidden_unit_classes": {str(p): bad for p, bad in forbidden.items()}}


def recompute():
    if not __debug__:
        raise RuntimeError("Run without -O so the repository's arithmetic assertions are active.")
    prior = october.verify(october.read("research_round_20261024e_certificates.json"))
    assert prior["verified"] and prior["nonmixed_ordinary_upper"] == [5, 5, 5]
    assert prior["model"] == "t=4,q^alpha=5,K=5,m=2,W=1"
    pool = set(read_pool("_factors.json")["prime_pool"])
    assert len(pool) == prior["pure_low_receiver_pool"] == 937
    # The previous verifier replays the generic chains for every one of these seeds.
    small_primes = primes_small(2, ORDINARY_CUT)
    seeds = [p for p in small_primes if p >= 73]
    assert seeds == [row["p"] for row in read_pool("_seed.json")["rows"]]
    # Confirm that the exact remaining pairs all use i=1 before recovering B from A.
    previous_pairs = read_pool("_final_pairs.json")["records"]
    for ell in ELLS:
        opened = [r for r in previous_pairs if r["ell"] == ell and r["proof"]["rule"] == "open"]
        assert [r["A"] for r in opened] == prior["open_low_pure_A"][str(3 * ell)]
        assert all(r["i"] == 1 and phi(r["A"]) == 3 * r["B"] for r in opened)

    # Integer obstructions for the single low ordinary target in the v=1 proof.
    assert 27**3 - 13**3 == 2 * 7 * 1249 and phi(1249) == 3 * 73 * 7129
    assert 629**2 - 3 * 51**2 == 2 * 11 * 17**2 * 61
    low = check_low_pairs(prior["open_low_pure_A"], seeds)
    b_candidates, cover = high_base_cover(pool, small_primes)
    modular = check_high_residues(b_candidates, small_primes)
    return {"model": prior["model"], "excluded_n_A": [3 * ell for ell in ELLS],
            "remaining_linear_index": "3*ell with prime ell >= 13",
            "whole_W1_excluded": False, "global_finiteness_proved": False,
            "global_nonexistence_proved": False, "ordinary_seed_count": len(seeds),
            "low_layer": low, "high_base_cover": cover, "high_modular_sieve": modular,
            "next_index": first_sieve_for_index_39()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-certificate", action="store_true")
    args = parser.parse_args()
    result = recompute()
    if args.write_certificate:
        CERTIFICATE.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    elif result != json.loads(CERTIFICATE.read_text(encoding="utf-8")):
        raise SystemExit("Certificate differs from the complete replay.")
    print(f"Verified indices {result['excluded_n_A']}; "
          f"{len(result['low_layer']['pairs'])} remaining low pairs excluded; "
          f"high base counts {[r['B_candidates'] for r in result['high_modular_sieve']['cases']]}; "
          "whole W1 and global existence remain open.")
