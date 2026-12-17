import itertools
import random
import unittest

from carry_free_circulant import closed_walks, cyclic_power


def naive(values, exponent):
    m = len(values)
    a = [1] + [0] * (m - 1)
    for _ in range(exponent):
        b = [0] * m
        for i, x in enumerate(a):
            for j, y in enumerate(values):
                b[(i+j)%m] += x*y
        a = b
    return tuple(a)


class CyclicPowerTests(unittest.TestCase):
    def test_exhaustive(self):
        for m in range(1, 6):
            for a in itertools.product(range(3), repeat=m):
                for e in range(6):
                    self.assertEqual(cyclic_power(a, e), naive(a, e))

    def test_seeded_differential(self):
        r = random.Random(360)
        for _ in range(800):
            a = [r.randrange(1 << r.randrange(1, 20)) for _ in range(r.randrange(1, 30))]
            e = r.randrange(11)
            result = cyclic_power(a, e)
            self.assertEqual(result, naive(a, e))
            self.assertEqual(sum(result), sum(a)**e)

    def test_long_wrap_and_large_integer(self):
        a = [0, (1 << 521) + 617, 0, 0, 19]
        self.assertEqual(cyclic_power(iter(a), 17), naive(a, 17))
        self.assertEqual(cyclic_power([7], 31), (7**31,))

    def test_zero_and_identity(self):
        self.assertEqual(cyclic_power([0, 0, 0], 0), (1, 0, 0))
        self.assertEqual(cyclic_power([0, 0, 0], 3), (0, 0, 0))
        self.assertEqual(cyclic_power([1, 5, 12], 1), (1, 5, 12))

    def test_validation(self):
        for a, e in (([], 0), ([1], -1), ([1, -2], 0)):
            with self.assertRaises(ValueError):
                cyclic_power(a, e)
        with self.assertRaises(TypeError):
            cyclic_power([1.5], 2)

    def test_walks_against_direct_state_counts(self):
        for a in ([0,1,1], [2,0,1,0,4], [1]):
            for e in range(7):
                self.assertEqual(closed_walks(a, e), len(a)*naive(a, e)[0])
