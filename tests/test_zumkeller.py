import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import zumkeller_signed_binary as Z  # noqa: E402


class TestZumkeller(unittest.TestCase):
    def test_known_values(self):
        self.assertTrue(Z.zum_brute(6))
        self.assertTrue(Z.zum_brute(12))
        self.assertFalse(Z.zum_brute(748))
        self.assertTrue(Z.abundant(748))
        self.assertEqual(Z.split_from_signs(2, 3, {1: -3, 3: 1}), ([2, 12], [1, 3, 4, 6]))
        self.assertEqual(Z.AZP(187), (2, 3, 3))
        self.assertEqual(Z.AZP(88173), (1, 2, 3))

    def test_decision_against_brute_force(self):
        for n in range(2, 2001, 2):
            self.assertEqual(Z.is_zum(n), Z.zum_brute(n), n)

    def test_two_prime_test(self):
        PR = Z.primes_up_to(120)
        for L in range(1, 16, 2):
            for i, q in enumerate(PR):
                if q <= L:
                    continue
                for r in PR[i + 1:]:
                    self.assertEqual(Z.two_prime_fast(L, q, r), Z.signed_zero_brute(q * r, L), (L, q, r))

    def test_table1_small(self):
        self.assertEqual(Z.table1(2), (7, 3, [(11, 17)]))
        N, ab, non = Z.table1(4)
        self.assertEqual((N, ab, len(non), non[:3]), (31, 81, 7, [(37, 173), (43, 101), (43, 107)]))

    def test_fibonacci(self):
        self.assertEqual(Z.fib(12), 144)
        self.assertEqual(len(str(Z.fib(372))), 78)
        self.assertEqual(Z.fib(372) % (144 * 557 * 2417), 0)

    def test_quick_run(self):
        Z.RESULTS.clear()
        Z.run(True)
        self.assertTrue(Z.RESULTS and all(Z.RESULTS))


if __name__ == '__main__':
    unittest.main()
