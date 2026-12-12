"""Recover a missing prime power from a factored core, with no exponent cap.

Example: python -B -S opn_completion.py 3^2 7^2 11^2 13^2
The CLI assumes an odd square core and attempts to complete its Euler factor.
"""

import argparse
from dataclasses import dataclass
from math import gcd
from typing import Callable

from prior.verify_configuration_i_closure import prime64


@dataclass(frozen=True)
class Completion:
    base: int
    exponent: int
    status: str


def residual(m, sigma_m):
    """For any completion M*C with gcd(M,C)=1, D|C and U|sigma(C)."""
    if m < 1 or sigma_m < 1:
        raise ValueError("Expected positive M and sigma(M).")
    g = gcd(2*m, sigma_m)
    return 2*m//g, sigma_m//g


def last_power(u, d):
    """Invert u/d = h(p^a) in lowest terms. Primality is checked separately."""
    if not 1 < d < u or gcd(u, d) != 1:
        return None
    p, rem = divmod(u-1, u-d)
    if rem or p < 2:
        return None
    a, power = 0, d
    while power % p == 0:
        power //= p
        a += 1
    if power != 1 or a == 0 or (p*d-1)//(p-1) != u:
        return None
    return p, a


def euler_completion(core: dict[int, int],
                     certify: Callable[[int], bool | None] | None = None):
    """Return a unique completion, a pending prime proof, or an exclusion.

    certify must return True only for proved primes, False only for proved
    composites, and None for undecided numbers. The callback is only needed
    at or above 2**64. The caller supplies distinct bases through a mapping.
    """
    m = sigma_m = 1
    pending = False

    def prime(q):
        if q < 2**64:
            return prime64(q)
        return certify(q) if certify else None

    for p, a in core.items():
        if type(p) is not int or type(a) is not int or p <= 2 or p % 2 == 0 or a <= 0 or a % 2:
            raise ValueError("Use odd prime bases and positive even exponents.")
        proof = prime(p)
        if proof is False:
            raise ValueError("Composite base in the supplied core.")
        pending |= proof is None
        m *= p**a
        sigma_m *= (p**(a+1)-1)//(p-1)
    u, d = residual(m, sigma_m)
    if gcd(m, d) > 1:
        return None
    pair = last_power(u, d)
    if pair is None:
        return None
    q, alpha = pair
    if q % 4 != 1 or alpha % 4 != 1:
        return None
    proof = prime(q)
    if proof is False:
        return Completion(q, alpha, "composite Euler base, rejected")
    if sigma_m*((q**(alpha+1)-1)//(q-1)) != 2*m*q**alpha:
        raise ArithmeticError("Failed the integer completion identity.")
    if proof is None or pending:
        return Completion(q, alpha, "pending primality proof, unverified")
    return Completion(q, alpha, "verified odd perfect number")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("components", nargs="+", metavar="p^a")
    entries = parser.parse_args().components
    factors = {}
    for component in entries:
        p, a = map(int, component.split("^"))
        if p in factors:
            parser.error("Duplicate base")
        factors[p] = a
    result = euler_completion(factors)
    print(result if result else "No Euler completion for this core.")
