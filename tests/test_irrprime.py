import unittest
from fractions import Fraction
from math import exp, log, pi

from irrprime.core import (
    bernoulli_exact, bernoulli_mod_p, bound_shape, chebyshev_psi,
    chebyshev_theta, counting_I, euler_product_zeta2, heuristic_I,
    index_histogram, irregular_pairs_exact, irregular_pairs_mod,
    is_prime_mr, primes_upto, small_prime_factors,
    solve_bound_shape_log10, von_staudt_clausen_denominator,
    zeta_even_coefficient,
)

B = bernoulli_exact(500)
PAIRS = irregular_pairs_exact(B, 500)


class TestBernoulli(unittest.TestCase):
    def test_known_values(self):
        known = {0: Fraction(1), 1: Fraction(-1, 2), 2: Fraction(1, 6),
                 4: Fraction(-1, 30), 6: Fraction(1, 42),
                 8: Fraction(-1, 30), 10: Fraction(5, 66),
                 12: Fraction(-691, 2730), 14: Fraction(7, 6),
                 16: Fraction(-3617, 510), 18: Fraction(43867, 798),
                 20: Fraction(-174611, 330)}
        for k, v in known.items():
            self.assertEqual(B[k], v, k)

    def test_odd_vanish(self):
        for k in range(3, 200, 2):
            self.assertEqual(B[k], 0, k)

    def test_von_staudt_clausen(self):
        for k in range(2, 300, 2):
            self.assertEqual(B[k].denominator,
                             von_staudt_clausen_denominator(k), k)

    def test_mod_p_agrees_with_exact(self):
        for p in primes_upto(200):
            if p < 5:
                continue
            b = bernoulli_mod_p(p)
            for k in range(0, p - 1):
                if B[k].denominator % p:
                    continue
                expect = (B[k].numerator *
                          pow(B[k].denominator, p - 2, p)) % p
                self.assertEqual(b[k], expect, (p, k))


class TestIrregular(unittest.TestCase):
    def test_first_irregular_primes(self):
        first = sorted(PAIRS)[:8]
        self.assertEqual(first, [37, 59, 67, 101, 103, 131, 149, 157])

    def test_known_pairs(self):
        self.assertEqual(PAIRS[37], [32])
        self.assertEqual(PAIRS[59], [44])
        self.assertEqual(PAIRS[67], [58])
        self.assertEqual(PAIRS[157], [62, 110])
        self.assertEqual(PAIRS[491], [292, 336, 338])

    def test_counting(self):
        self.assertEqual(counting_I(PAIRS, 100), 3)
        self.assertEqual(counting_I(PAIRS, 200), 8)
        self.assertEqual(counting_I(PAIRS, 500), 28)
        self.assertEqual(len(primes_upto(500)), 95)

    def test_mod_oracle_agrees(self):
        for p in primes_upto(500):
            self.assertEqual(irregular_pairs_mod(p), PAIRS.get(p, []), p)

    def test_index_histogram(self):
        hist = index_histogram(PAIRS, 500)
        self.assertEqual(sum(hist.values()), 95)
        self.assertEqual(hist[0], 95 - 28)
        self.assertEqual(hist[3], 1)          # only 491 up to 500
        self.assertEqual(sum(i * c for i, c in hist.items()), 34)

    def test_double_counting_identity(self):
        # sum over p of i(p) == sum over even k of #{p<=500: p|num B_k,
        # p >= k+3}; the two sides count the same pairs.
        by_p = sum(len(v) for v in PAIRS.values())
        by_k = 0
        for k in range(2, 498, 2):
            by_k += sum(1 for p in primes_upto(500)
                        if p >= k + 3 and B[k].numerator % p == 0)
        self.assertEqual(by_p, by_k)

    def test_kummer_congruence(self):
        # B_{k+(p-1)} == B_k (mod p) when (p-1) does not divide k;
        # e.g. 37 | num B_32 and num B_68 = B_{32+36}.
        self.assertEqual(B[32].numerator % 37, 0)
        self.assertEqual(B[68].numerator % 37, 0)
        for p in (37, 59, 101):
            b = bernoulli_mod_p(p)
            for k in range(2, p - 2, 2):
                if b[k] == 0:
                    # same residue class one period up, via exact B
                    k2 = k + (p - 1)
                    if k2 <= 500:
                        self.assertEqual(B[k2].numerator % p, 0, (p, k))

    def test_numerator_small_factors(self):
        facs, cof = small_prime_factors(B[12].numerator)
        self.assertEqual((facs, cof), ([], 691))
        self.assertTrue(is_prime_mr(cof))
        facs, cof = small_prime_factors(B[32].numerator)
        self.assertIn(37, facs)
        facs, cof = small_prime_factors(B[20].numerator)
        self.assertEqual(facs, [283])
        self.assertEqual(cof, 617)

    def test_miller_rabin(self):
        self.assertTrue(is_prime_mr(691))
        self.assertFalse(is_prime_mr(691 * 617))
        self.assertTrue(is_prime_mr(2 ** 61 - 1))
        self.assertFalse(is_prime_mr(2 ** 61 - 1 + 2))


class TestIngredients(unittest.TestCase):
    def test_zeta_even_coefficients(self):
        self.assertEqual(zeta_even_coefficient(1), Fraction(1, 6))
        self.assertEqual(zeta_even_coefficient(2), Fraction(1, 90))
        self.assertEqual(zeta_even_coefficient(3), Fraction(1, 945))
        self.assertEqual(zeta_even_coefficient(4), Fraction(1, 9450))

    def test_euler_product_approaches_zeta2(self):
        approx = float(euler_product_zeta2(200))
        self.assertLess(abs(approx - pi ** 2 / 6), 0.01)
        self.assertLess(approx, pi ** 2 / 6)   # partial product below

    def test_chebyshev(self):
        self.assertLess(chebyshev_theta(1000), chebyshev_psi(1000))
        self.assertAlmostEqual(chebyshev_theta(10000) / 10000, 1.0,
                               delta=0.05)
        self.assertAlmostEqual(chebyshev_psi(10000) / 10000, 1.0,
                               delta=0.05)


class TestBoundShape(unittest.TestCase):
    def test_shape_values(self):
        self.assertAlmostEqual(bound_shape(100), 0.836, delta=0.001)
        self.assertAlmostEqual(bound_shape(500), 1.122, delta=0.001)
        self.assertAlmostEqual(bound_shape(1000), 1.219, delta=0.001)

    def test_shape_far_below_actual(self):
        # At every feasible x the shape (without the unknown o(1))
        # is orders of magnitude below the true I(x).
        self.assertLess(bound_shape(500), counting_I(PAIRS, 500) / 10)

    def test_solve_shape(self):
        log10x = solve_bound_shape_log10(2)
        x = 10 ** log10x
        self.assertAlmostEqual(bound_shape(x), 2.0, delta=0.01)
        # shape = 10 needs an astronomically large x
        self.assertGreater(solve_bound_shape_log10(10), 60)

    def test_heuristic_proportion(self):
        self.assertAlmostEqual(1 - exp(-0.5), 0.3935, delta=0.0001)
        # heuristic I(500) is the right order, bound shape is not
        self.assertGreater(heuristic_I(500), 10 * bound_shape(500))
        self.assertLess(abs(log(heuristic_I(500) / 28)), 1.0)


if __name__ == "__main__":
    unittest.main()
