import random
import unittest
from fractions import Fraction
from math import gcd

from tripoint_lab.core import (
    GF,
    augmented_matrix,
    condition_iv,
    construct_star_partner,
    count_zeros,
    count_zeros_bruteforce,
    count_zeros_distribution,
    diagonal_count,
    exponent_matrices,
    find_irreducible,
    kernel_mod,
    lambda_solution,
    mh_terms,
    normalized_error,
    prop311_bound,
    prop311_conditions,
    prop39_identity,
    resolve_terms,
    singular_points,
    star_equivalent,
    theorem37_bound,
    theorem37_conditions,
    theorem57_bound,
    triangular_degree,
    triangular_terms,
    value_distribution,
)


def tri(field, coeffs, a, b, d):
    return resolve_terms(field, triangular_terms(coeffs, a, b, d))


class TestFields(unittest.TestCase):
    def test_prime_field(self):
        f = GF(7)
        self.assertEqual(f.q, 7)
        self.assertEqual(f.mul(3, 5), 1)
        self.assertEqual(f.inv(3), 5)
        self.assertEqual(f.neg(3), 4)

    def test_extension_field_axioms(self):
        for p, r in [(2, 3), (3, 2), (2, 4), (5, 2)]:
            f = GF(p, r)
            for x in f.elements():
                self.assertEqual(f.add(x, f.neg(x)), 0)
                if x:
                    self.assertEqual(f.mul(x, f.inv(x)), 1)
                    self.assertEqual(f.power(x, f.q - 1), 1)
            for x in f.elements():
                for y in f.elements():
                    self.assertEqual(f.mul(x, y), f.mul(y, x))
                    self.assertEqual(f.add(x, y), f.add(y, x))

    def test_irreducible_polynomials(self):
        self.assertEqual(find_irreducible(2, 2), [1, 1, 1])
        self.assertEqual(find_irreducible(2, 3), [1, 0, 1, 1])
        self.assertEqual(find_irreducible(3, 2), [1, 0, 1])

    def test_generator_order(self):
        for p, r in [(7, 1), (2, 3), (3, 2), (5, 2)]:
            f = GF(p, r)
            g = f.generator
            self.assertIsNotNone(g)
            seen = {f.power(g, k) for k in range(f.q - 1)}
            self.assertEqual(seen, set(f.nonzero()))

    def test_frobenius(self):
        f = GF(2, 4)
        for x in f.elements():
            self.assertEqual(f.power(x, 16), x)
            for y in f.elements():
                self.assertEqual(f.power(f.add(x, y), 2),
                                 f.add(f.power(x, 2), f.power(y, 2)))


class TestOracles(unittest.TestCase):
    def test_oracles_agree_random(self):
        rng = random.Random(42)
        for q in (5, 7, 11):
            f = GF(q)
            for _ in range(15):
                d = [[rng.randint(1, 5) for _ in range(i + 1)]
                     for i in range(3)]
                coeffs = [rng.randint(1, q - 1) for _ in range(3)]
                a, b = rng.randint(1, q - 1), rng.randint(0, q - 1)
                terms = tri(f, coeffs, a, b, d)
                self.assertEqual(count_zeros_bruteforce(f, terms, 3),
                                 count_zeros_distribution(f, terms, 3))
                self.assertEqual(
                    count_zeros_bruteforce(f, terms, 3, True),
                    count_zeros_distribution(f, terms, 3, True))

    def test_diagonal_count_matches_bruteforce(self):
        f = GF(13)
        self.assertEqual(diagonal_count(f, [1, 2, 3], 1, [2, 3, 4]), 156)
        terms = resolve_terms(f, mh_terms([1, 2, 3], 1, 0,
                                          [2, 3, 4], [1, 1, 1]))
        self.assertEqual(count_zeros(f, terms, 3), 156)

    def test_value_distribution_spike(self):
        # x_1 = 0 forces F = a: the value a gets at least q^{n-1} hits
        f = GF(13)
        terms = tri(f, [1, 1, 1], 1, 1, [[2], [1, 3], [2, 1, 2]])
        hist = value_distribution(f, terms, 3)
        self.assertEqual(sum(hist.values()), 13 ** 3)
        self.assertGreaterEqual(hist[1], 13 ** 2)
        self.assertEqual(hist.get(0, 0), count_zeros(f, terms, 3))

    def test_a_sweep_mean_exact(self):
        # summing N over all a in F_q counts every x exactly once
        f = GF(11)
        d = [[2], [1, 2], [1, 1, 2]]
        total = sum(count_zeros(f, tri(f, [1, 1, 1], a, 1, d), 3)
                    for a in range(11))
        self.assertEqual(total, 11 ** 3)


class TestPaperExamples(unittest.TestCase):
    def test_example_61(self):
        d = [[4], [2, 2], [2, 1, 1]]
        for q, expected in [(5, 16), (7, 36), (11, 100), (13, 144),
                            (17, 324), (19, 324)]:
            f = GF(q)
            cond = theorem37_conditions(f, [1, 1, 1], 1, 0, d)
            self.assertEqual(cond, {"i": False, "ii": False,
                                    "iii": True, "iv": False})
            self.assertEqual(count_zeros(f, tri(f, [1, 1, 1], 1, 0, d), 3),
                             expected)

    def test_example_62(self):
        f = GF(5)
        d = [[1], [1, 3], [2, 1, 1]]
        cond = theorem37_conditions(f, [1, 1, 1], 1, 2, d)
        self.assertTrue(cond["ii"])
        self.assertFalse(cond["iv"])
        self.assertEqual(lambda_solution(d),
                         [Fraction(-1), Fraction(0), Fraction(1)])
        self.assertEqual(count_zeros(f, tri(f, [1, 1, 1], 1, 2, d), 3), 22)

    def test_example_63(self):
        f = GF(13)
        d = [[2], [1, 3], [2, 2, 2]]
        cond = theorem37_conditions(f, [1, 1, 1], 1, 1, d)
        self.assertTrue(cond["iv"])
        self.assertFalse(cond["ii"])
        self.assertEqual(lambda_solution(d),
                         [Fraction(0), Fraction(0), Fraction(1, 2)])
        self.assertEqual(count_zeros(f, tri(f, [1, 1, 1], 1, 1, d), 3), 146)

    def test_example_64_star(self):
        f = GF(7)
        d = [[5], [5, 5], [20, 25, 5]]
        t_f = tri(f, [1, 1, 1], 1, 1, d)
        t_g = resolve_terms(f, mh_terms([1, 1, 1], 1, 1,
                                        [5, 5, 5], [1, 2, 1]))
        self.assertTrue(star_equivalent(f, t_f, t_g, 3))
        self.assertEqual(count_zeros(f, t_f, 3), 48)
        self.assertEqual(count_zeros(f, t_g, 3), 54)
        self.assertEqual(count_zeros(f, t_f, 3, True),
                         count_zeros(f, t_g, 3, True))
        w, u = construct_star_partner(f, [1, 1, 1], 1, 1, d, [5, 5, 5])
        self.assertEqual(w, [1, 2, 1])
        self.assertEqual(u, [[1, 1, 4], [0, 1, 5], [0, 0, 1]])

    def test_example_65_star_f4(self):
        f = GF(2, 2)
        d = [[2], [1, 1], [3, 3, 3]]
        t_f = tri(f, [1, 1, 1], 1, 1, d)
        t_g = resolve_terms(f, mh_terms([1, 1, 1], 1, 1,
                                        [2, 4, 6], [2, 2, 2]))
        self.assertTrue(star_equivalent(f, t_f, t_g, 3))
        self.assertTrue(condition_iv(d, 1))
        self.assertEqual(lambda_solution(d),
                         [Fraction(0), Fraction(0), Fraction(1, 3)])
        self.assertEqual(count_zeros(f, t_f, 3), 12)
        self.assertEqual(count_zeros(f, t_g, 3), 13)
        self.assertEqual(count_zeros(f, t_f, 3, True), 6)
        self.assertEqual(count_zeros(f, t_g, 3, True), 6)


class TestConditionsAndBounds(unittest.TestCase):
    def test_lambda_solves_system(self):
        rng = random.Random(3)
        for _ in range(50):
            d = [[rng.randint(1, 6) for _ in range(i + 1)]
                 for i in range(4)]
            lam = lambda_solution(d)
            for i in range(4):
                s = sum(lam[j] * d[j][i] for j in range(i, 4))
                self.assertEqual(s, 1)

    def test_theorem37_bound_holds_on_grid(self):
        for q in (5, 7):
            f = GF(q)
            checked = 0
            for d in exponent_matrices(3, 3):
                for b in (0, 1):
                    if not any(theorem37_conditions(
                            f, [1, 1, 1], 1, b, d).values()):
                        continue
                    n_zeros = count_zeros(f, tri(f, [1, 1, 1], 1, b, d), 3)
                    bound = theorem37_bound(q, 3, triangular_degree(d))
                    self.assertLessEqual(abs(n_zeros - q * q), bound)
                    checked += 1
            self.assertGreater(checked, 100)

    def test_prop311_bound_and_counterexample(self):
        # F = X_1^2 + X_1 X_2 + 1 - X_1 X_2 = X_1^2 + 1: conditions
        # fail (d_22 = 1) and |N - q| = q, far above the bound 3
        d = [[2], [1, 1]]
        for q, expected in [(7, 0), (13, 26), (19, 0), (29, 58)]:
            f = GF(q)
            self.assertFalse(any(prop311_conditions(d, 1).values()))
            n_zeros = count_zeros(f, tri(f, [1, 1], 1, 1, d), 2)
            self.assertEqual(n_zeros, expected)
            self.assertGreater(abs(n_zeros - q), prop311_bound(q, 2))

    def test_prop311_holds_when_conditions_hold(self):
        f = GF(11)
        checked = 0
        for d in exponent_matrices(2, 4):
            for b in (0, 1):
                if not any(prop311_conditions(d, b).values()):
                    continue
                n_zeros = count_zeros(f, tri(f, [1, 1], 1, b, d), 2)
                self.assertLessEqual(
                    abs(n_zeros - 11),
                    prop311_bound(11, triangular_degree(d)))
                checked += 1
        self.assertGreater(checked, 50)

    def test_prop39_identity(self):
        rng = random.Random(5)
        f = GF(7)
        for _ in range(10):
            d = [[rng.randint(1, 4) for _ in range(i + 1)]
                 for i in range(3)]
            n_zeros, n_star, rhs = prop39_identity(
                f, [1, 2, 3], 1, rng.randint(0, 6), d)
            self.assertEqual(n_star, rhs)
            self.assertLessEqual(n_star, n_zeros)

    def test_theorem57_bound_regime(self):
        # q >= 4 e^2, b = 0, F *-equivalent to diagonal degree e
        rng = random.Random(11)
        q, e = 17, 2
        f = GF(q)
        q1 = q - 1
        for _ in range(6):
            u = [[0] * 3 for _ in range(3)]
            for i in range(3):
                u[i][i] = rng.choice([m for m in range(q1)
                                      if gcd(m, q1) == 1])
                for j in range(i + 1, 3):
                    u[i][j] = rng.randrange(q1)
            d = [[0] * (i + 1) for i in range(3)]
            for j in range(3):
                for i in range(j + 1):
                    v = (u[i][j] * e) % q1
                    d[j][i] = v if v else q1
            n_zeros = count_zeros(f, tri(f, [1, 1, 1], 1, 0, d), 3)
            self.assertLessEqual(abs(n_zeros - q * q),
                                 theorem57_bound(q, 3, e, True))


class TestStarEquivalence(unittest.TestCase):
    def test_kernel_definition(self):
        f = GF(7)
        d = [[5], [5, 5], [20, 25, 5]]
        t_f = tri(f, [1, 1, 1], 1, 1, d)
        mat = augmented_matrix(t_f, 3)
        self.assertEqual(len(mat), 4)
        self.assertEqual(mat[0], [1] * 5)
        ker = kernel_mod(mat, 6)
        self.assertIn((0, 0, 0, 0, 0), ker)

    def test_constructed_partners_share_nstar_not_n(self):
        rng = random.Random(7)
        f = GF(13)
        q1 = 12
        unequal_n = 0
        for _ in range(15):
            e = [rng.randint(2, 5)] * 3
            u = [[0] * 3 for _ in range(3)]
            for i in range(3):
                u[i][i] = rng.choice([m for m in range(q1)
                                      if gcd(m, q1) == 1])
                for j in range(i + 1, 3):
                    u[i][j] = rng.randrange(q1)
            d = [[0] * (i + 1) for i in range(3)]
            for j in range(3):
                for i in range(j + 1):
                    v = (u[i][j] * e[j]) % q1
                    d[j][i] = v if v else q1
            got = construct_star_partner(f, [1, 2, 3], 1, 1, d, e)
            self.assertIsNotNone(got)
            w, _ = got
            t_f = tri(f, [1, 2, 3], 1, 1, d)
            t_g = resolve_terms(f, mh_terms([1, 2, 3], 1, 1, e, w))
            self.assertTrue(star_equivalent(f, t_f, t_g, 3))
            self.assertEqual(count_zeros(f, t_f, 3, True),
                             count_zeros(f, t_g, 3, True))
            if count_zeros(f, t_f, 3) != count_zeros(f, t_g, 3):
                unequal_n += 1
        self.assertGreater(unequal_n, 0)

    def test_partner_impossible_when_gcd_mismatch(self):
        # Example 6.3 obstruction: gcd(d_11,12)=2, gcd(d_12,d_22,12)=1
        f = GF(13)
        d = [[2], [1, 3], [2, 2, 2]]
        for e in range(1, 13):
            self.assertIsNone(
                construct_star_partner(f, [1, 1, 1], 1, 1, d, [e] * 3))


class TestPhenomena(unittest.TestCase):
    def test_fixed_f_error_plus_two_q_1_mod_4(self):
        d = [[2], [1, 3], [2, 1, 2]]
        for q in (5, 13, 17, 29, 37, 41):
            f = GF(q)
            n_zeros = count_zeros(f, tri(f, [1, 1, 1], 1, 1, d), 3)
            self.assertEqual(n_zeros - q * q, 2)
        for q in (7, 11, 19, 23):
            f = GF(q)
            n_zeros = count_zeros(f, tri(f, [1, 1, 1], 1, 1, d), 3)
            self.assertLess(n_zeros - q * q, 0)

    def test_no_zero_examples_exist(self):
        f = GF(5)
        d = [[2], [1, 2], [1, 1, 1]]
        self.assertEqual(count_zeros(f, tri(f, [1, 1, 1], 2, 1, d), 3), 0)
        # condition (iv) holds, yet N = 0: at q = 5 the Theorem 3.7
        # bound is far larger than q^2, so it cannot force existence
        cond = theorem37_conditions(f, [1, 1, 1], 2, 1, d)
        self.assertTrue(cond["iv"])
        self.assertGreater(theorem37_bound(5, 3, 3), 25)

    def test_classic_markoff_hurwitz(self):
        for n, q, expected in [(3, 7, 64), (3, 13, 118), (4, 7, 496),
                               (5, 5, 346)]:
            f = GF(q)
            terms = resolve_terms(
                f, mh_terms([1] * n, 1, 1, [2] * n, [1] * n))
            self.assertEqual(count_zeros(f, terms, n), expected)

    def test_singular_points_examples_smooth(self):
        f = GF(13)
        terms = tri(f, [1, 1, 1], 1, 1, [[2], [1, 3], [2, 2, 2]])
        self.assertEqual(singular_points(f, terms, 3), 0)

    def test_normalized_error_scale(self):
        self.assertAlmostEqual(normalized_error(146, 13, 3),
                               23 / 13 ** 1.5)

    def test_exponent_matrices_count(self):
        self.assertEqual(len(list(exponent_matrices(3, 3))), 3 ** 6)
        self.assertEqual(len(list(exponent_matrices(2, 5))), 5 ** 3)


if __name__ == "__main__":
    unittest.main()
