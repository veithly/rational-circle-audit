from fractions import Fraction as Q
from itertools import product
from unittest import TestCase

from circle_audit import Counts, repeated_roots


def mul(p, q):
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def power(p, n):
    out = [1]
    for _ in range(n):
        out = mul(out, p)
    return out


class CircleTests(TestCase):
    def test_input(self):
        for p in ([], [0], [0, 0]):
            with self.assertRaises(ValueError):
                repeated_roots(p)
        for p in ([1.0], [True], ["1"], [1j]):
            with self.assertRaises(TypeError):
                repeated_roots(p)

    def test_constants_and_simple(self):
        for p in ([2], [1, 0, 0], [0, 1], [1, 2], [-1] + [0] * 47 + [1]):
            self.assertEqual(repeated_roots(iter(p)), Counts(0, 0, 0))

    def test_endpoint_multiplicities(self):
        p = mul(power([0, 1], 16), mul(power([1, 1], 3), power([-1, 1], 5)))
        self.assertEqual(repeated_roots(p), Counts(1, 2, 0))

    def test_nonintegral_trace(self):
        # 2x²+x+2 has unit roots even though their trace is not an integer.
        p = power([Q(1, 3), Q(1, 6), Q(1, 3)], 4)
        self.assertEqual(repeated_roots(p), Counts(0, 2, 0))

    def test_reciprocal_is_not_enough(self):
        for r in ([1, -4, 1], [1, 0, 3, 0, 1], [1, 0, 0, 0, 1, 0, 0, 0, 1]):
            expected = 8 if len(r) == 9 else 0
            self.assertEqual(repeated_roots(power(r, 2)), Counts(0, expected, len(r) - 1 - expected))

    def test_near_endpoints(self):
        for sign in [-1, 1]:
            for offset in [-1, 1]:
                t = sign * (2 + Q(offset, 10**80))
                p = [1, -t, 1]
                expected = Counts(0, 2, 0) if offset < 0 else Counts(0, 0, 2)
                self.assertEqual(repeated_roots(power(p, 2)), expected)

    def test_every_factor_subset(self):
        # Pairwise disjoint root sets, including both signs, zero, unequal
        # multiplicities, a non-reciprocal factor and a complex trace pair.
        parts = [
            ([0, 1], (1, 0, 0)), ([1, 1], (0, 1, 0)), ([-1, 1], (0, 1, 0)),
            ([1, 0, 1], (0, 2, 0)), ([3, -2, 3], (0, 2, 0)),
            ([1, -3, 1], (0, 0, 2)), ([1, 0, 3, 0, 1], (0, 0, 4)),
            ([2, 1], (0, 0, 1)),
        ]
        for flags in product((0, 1), repeat=len(parts)):
            coeff, counts = [-3, 1], [0, 0, 0]
            for i, ((factor, tally), on) in enumerate(zip(parts, flags)):
                if on:
                    coeff = mul(coeff, power(factor, 2 + i % 2))
                    counts = [a + b for a, b in zip(counts, tally)]
            got = repeated_roots(coeff)
            self.assertEqual(got, Counts(*counts), flags)
            self.assertEqual(got.total, sum(counts))
