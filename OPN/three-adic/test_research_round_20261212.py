"""Regression and failure-path checks. Run with python -B -S -m unittest ..."""

from fractions import Fraction
from math import gcd
import unittest

import opn_completion as completion
import verify_research_round_20261212 as proof


class TestCompletion(unittest.TestCase):
    def test_prime_power_inverse(self):
        for p in (2, 3, 5, 41, 101):
            for e in (1, 2, 5, 38, 501):
                d = p**e
                u = (p*d-1)//(p-1)
                self.assertEqual(completion.last_power(u, d), (p, e))
        self.assertIsNone(completion.last_power(11, 9))
        self.assertIsNone(completion.last_power(6, 4))

    def test_known_even_perfects_as_arithmetic_controls(self):
        for k in (2, 3, 5, 7, 13, 17, 19):
            u, d = completion.residual(2**(k-1), 2**k-1)
            self.assertEqual(completion.last_power(u, d), (2**k-1, 1))
            u, d = completion.residual(2**k-1, 2**k)
            self.assertEqual(completion.last_power(u, d), (2, k-1))

    def test_spoof(self):
        result = completion.euler_completion({3: 2, 7: 2, 11: 2, 13: 2})
        self.assertEqual((result.base, result.exponent), (19*19*61, 1))
        self.assertIn("rejected", result.status)
        self.assertIsNone(completion.euler_completion({3: 4, 11: 4}))
        with self.assertRaises(ValueError):
            completion.euler_completion({9: 2})


class TestCoverage(unittest.TestCase):
    def test_pure_prime_powers(self):
        for p in (73, 181, 3169, 982461651511):
            for e in (1, 2, 3, 4, 5, 11, 12, 49):
                self.assertEqual(proof.kernel(p**e), p)
        self.assertIsNone(proof.kernel(73*181))

    def test_first_hit_and_later_hit(self):
        arith = proof.Arithmetic({})
        self.assertIn(3169, proof.first_hits(97, arith))
        self.assertIn(3348577, proof.first_hits(97, arith))
        self.assertEqual(proof.trace(97, 3169, arith), (97,))
        self.assertEqual(proof.trace(97, 3348577, arith), (97, 3169))
        self.assertEqual(proof.trace(241, 19441, arith), (241,))
        self.assertIsNone(proof.trace(241, 73, arith))

    def test_tail_includes_rays(self):
        for a, b, c in ((100, 81, 10000), (10000, 10000, 10000),
                        (200000, 73, 200000), (241, 19441, 200000)):
            x, y = proof.isqrt(a), proof.isqrt(b)
            subtotal = sum(Fraction(1, max(c-1, x**i*y**j-2))
                           for i in range(11) for j in range(11) if i+j)
            self.assertLess(subtotal, proof.tail(a, b, c))

    def test_bad_factor_hint(self):
        n = 101**5
        for row in ([101, 101], [101, 101**4]):
            with self.assertRaises(AssertionError):
                proof.Arithmetic({str(n): row}).factors(n)

    def test_open_T_is_retained(self):
        self.assertIsNone(proof.options(73, {}, 10000)[0]["T"])
        self.assertEqual(proof.options(73, {}, 200000)[0]["T"], sorted(proof.MISSING))
        with self.assertRaises(AssertionError):
            proof.last_cases([{"B": 73, "T": None, "small": []}], proof.Arithmetic({}))

    def test_small_target_coverage(self):
        row = {"B": 73, "T": [3221], "small": []}
        closed = proof.last_cases([row], proof.Arithmetic({}))
        self.assertEqual(closed[0]["mandatory_index_divisor"], 121)
        self.assertEqual(pow(3221, 121, 3389), 1)
        self.assertNotEqual(pow(3221, 11, 3389), 1)
        self.assertEqual(gcd(proof.five(101), proof.five(19441)) % 31, 0)


if __name__ == "__main__":
    unittest.main()
