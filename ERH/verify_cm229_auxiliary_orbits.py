"""Exact checks for the two CM hosts over the cubic field of discriminant 229."""

from itertools import permutations, product
from math import gcd, isqrt


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def certify_prime(candidate, known_prime):
    """One-factor Pocklington certificate with witness 2 and known prime q."""
    check((candidate - 1) % known_prime == 0, "q must divide n - 1")
    check(known_prime**2 > candidate, "q must exceed sqrt(n)")
    check(pow(2, candidate - 1, candidate) == 1, "Fermat congruence")
    residue = pow(2, (candidate - 1) // known_prime, candidate)
    check(gcd(residue - 1, candidate) == 1, "Pocklington gcd")


def cubic(t):
    return t**3 - 4 * t + 1


def auxiliary_norm():
    modulus = 18480 * 229
    offset = 7 * modulus + modulus // 2 - 1
    norm = offset**3 - 4 * offset * modulus**2 - modulus**3
    check(norm == 29624443354430819155799, "norm in the cubic field")
    check(gcd(norm, 229 * modulus) == 1, "ramification and modulus")
    for left, right in [(-3, -2), (0, 1), (1, 2)]:
        check(cubic(left) * cubic(right) < 0, "root isolation")
        check(offset + modulus * left > 0, "total positivity")
    small_prime = 183161221
    check(all(small_prime % t for t in range(2, isqrt(small_prime) + 1)),
          "trial-division base prime")
    middle_prime = 38725044311147
    certify_prime(middle_prime, small_prime)
    certify_prime(norm, middle_prime)
    root = -offset * pow(modulus, -1, norm) % norm
    check(cubic(root) % norm == 0, "residue root")
    check((3 * root**2 - 4) % norm != 0, "simple residue root")
    return offset, modulus, norm


def marked_orbit_sizes(flips):
    """Let S3 permute the rows, then apply the allowed sign flips."""
    signs = list(product((-1, 1), repeat=3))
    remaining = set(product(signs, range(3)))
    sizes = []
    while remaining:
        labels, mark = min(remaining)
        orbit = set()
        for order in permutations(range(3)):
            for flip in flips:
                image = tuple(flip[j] * labels[order[j]] for j in range(3))
                orbit.add((image, order.index(mark)))
        check(orbit <= remaining, "the computed orbits must be disjoint")
        remaining -= orbit
        sizes.append(len(orbit))
    return sorted(sizes)


if __name__ == "__main__":
    offset, modulus, norm = auxiliary_norm()
    original = marked_orbit_sizes([(-1,) * 3, (1,) * 3])
    auxiliary = marked_orbit_sizes(list(product((-1, 1), repeat=3)))
    check(original == [6, 6, 12] and auxiliary == [24], "pointed CM types")
    print(f"Q = {modulus}, delta = {offset} + {modulus}*u")
    print(f"Certified prime norm = {norm}")
    print(f"Marked orbit sizes: F(i) {original}, auxiliary CM field {auxiliary}")
