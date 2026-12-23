import unittest
from fractions import Fraction
from itertools import product

from coinrace.core import (
    borders, distribution, expected_wait, find_cycles, moments, parse,
    margin_matrix, profile, profiles_of_length, race_exact, race_float,
    race_from_pmfs, race_margin_integral,
    transitions,
)


class TestProfile(unittest.TestCase):
    def test_borders_and_profile(self):
        self.assertEqual(borders("01010"), [1, 3, 5])
        self.assertEqual(profile("01010"), ((1, 0), (3, 1), (5, 2)))
        self.assertEqual(profile("0000"), ((1, 0), (2, 0), (3, 0), (4, 0)))
        self.assertEqual(profile("0001"), ((4, 1),))

    def test_transitions_complete_word(self):
        table = transitions("0011")
        self.assertEqual(table[3][1], 4)
        self.assertEqual(table[0][0], 1)
        self.assertEqual(table[0][1], 0)

    def test_profile_counts(self):
        # number of distinct profiles by length (census)
        expected = {2: 3, 3: 6, 4: 10, 5: 18, 6: 27, 7: 42, 8: 62}
        for n, count in expected.items():
            self.assertEqual(len(profiles_of_length(n)), count, n)

    def test_same_profile_same_distribution(self):
        # the profile determines the waiting-time distribution exactly
        for n in range(2, 8):
            groups = {}
            for w in product((0, 1), repeat=n):
                groups.setdefault(profile(w), []).append(w)
            for prof, words in groups.items():
                ref, _ = distribution(words[0], Fraction(1, 3), 40)
                for w in words[1:]:
                    pmf, _ = distribution(w, Fraction(1, 3), 40)
                    self.assertEqual(pmf, ref, (prof, w))


class TestMoments(unittest.TestCase):
    def test_expected_wait_formula(self):
        for w in product((0, 1), repeat=6):
            for p in (Fraction(1, 2), Fraction(1, 3), Fraction(2, 5)):
                mean, _ = moments(w, p)
                self.assertEqual(mean, expected_wait(w, p), (w, p))

    def test_fair_coin_classic(self):
        # E[T] = sum 2^k over borders; HHHH waits 30, HTHT waits 20
        self.assertEqual(expected_wait("1111", Fraction(1, 2)), 30)
        self.assertEqual(expected_wait("1010", Fraction(1, 2)), 20)
        self.assertEqual(expected_wait("1000", Fraction(1, 2)), 16)

    def test_variance_positive_and_border_effect(self):
        mean_a, second_a = moments("0000", Fraction(1, 2))
        mean_b, second_b = moments("0001", Fraction(1, 2))
        self.assertGreater(second_a - mean_a ** 2, 0)
        self.assertGreater(mean_a, mean_b)


class TestRace(unittest.TestCase):
    def test_race_sums_to_one_exact(self):
        for u, v in [("0011", "1100"), ("010", "00100"), ("000", "111")]:
            win, lose, tie = race_exact(u, v, Fraction(1, 3))
            self.assertEqual(win + lose + tie, 1)
            self.assertGreater(tie, 0)

    def test_identical_words_tie_symmetry(self):
        win, lose, tie = race_exact("00101", "00101", Fraction(2, 5))
        self.assertEqual(win, lose)
        self.assertEqual(2 * win + tie, 1)

    def test_complement_symmetry(self):
        # flipping all bits swaps p and 1-p
        a = race_exact("0011", "0101", Fraction(1, 4))
        b = race_exact("1100", "1010", Fraction(3, 4))
        self.assertEqual(a, b)

    def test_race_matches_distribution_convolution(self):
        u, v, p = "00110", "01001", Fraction(1, 3)
        pmf_u, tail_u = distribution(u, float(p), 1500)
        pmf_v, tail_v = distribution(v, float(p), 1500)
        self.assertLess(tail_u + tail_v, 1e-12)
        approx = race_from_pmfs(pmf_u, pmf_v)
        exact = race_exact(u, v, p)
        for got, want in zip(approx, exact):
            self.assertAlmostEqual(got, float(want), places=10)

    def test_race_float_matches_exact(self):
        exact = race_exact("001100", "100001", Fraction(3, 10))
        (win, lose, tie), residual = race_float("001100", "100001", 0.3)
        self.assertLess(residual, 1e-12)
        for got, want in zip((win, lose, tie), exact):
            self.assertAlmostEqual(got, float(want), places=12)

    def test_shorter_mean_usually_wins_fair_equal_length(self):
        # census n=6, p=1/2: beat order agrees with mean order on profiles
        profs = profiles_of_length(6)
        reps = [rep for rep, _ in profs.values()]
        means = [expected_wait(w, Fraction(1, 2)) for w in reps]
        for i, u in enumerate(reps):
            for j, v in enumerate(reps):
                if means[i] < means[j]:
                    (win, lose, _), _ = race_float(u, v, 0.5)
                    self.assertGreater(win, lose, (u, v))


    def test_margin_integral_matches_exact(self):
        for u, v, p in [("001100", "100001", Fraction(3, 10)),
                        ("0101", "0011", Fraction(1, 4)),
                        ("0001100", "1000001", Fraction(2, 5))]:
            win, lose, _ = race_exact(u, v, p)
            got = race_margin_integral(u, v, float(p))
            self.assertAlmostEqual(got, float(win - lose), places=12)

    def test_margin_matrix_antisymmetric(self):
        profs = list(profiles_of_length(6).keys())
        D = margin_matrix(profs, 0.3, nlog=4000)
        for i in range(len(profs)):
            self.assertEqual(D[i][i], 0.0)
            for j in range(len(profs)):
                self.assertAlmostEqual(D[i][j], -D[j][i], places=15)


class TestCycles(unittest.TestCase):
    def test_find_cycles(self):
        beat = [[False, True, False],
                [False, False, True],
                [True, False, False]]
        self.assertEqual(find_cycles(beat, 3), [(0, 1, 2)])
        beat[2][0] = False
        self.assertEqual(find_cycles(beat, 3), [])

    def test_no_equal_length_cycle_n6_biased(self):
        # census (float solves, margins checked in benchmark): no 3-cycle among length-6 profiles at p=1/3
        profs = profiles_of_length(6)
        reps = [rep for rep, _ in profs.values()]
        m = len(reps)
        beat = [[False] * m for _ in range(m)]
        for i in range(m):
            for j in range(m):
                if i != j:
                    (win, lose, _), _ = race_float(reps[i], reps[j], 1 / 3)
                    beat[i][j] = win > lose
        self.assertEqual(find_cycles(beat, 3), [])


if __name__ == "__main__":
    unittest.main()
