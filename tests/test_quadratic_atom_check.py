"""Compare the divisor search with exhaustive multiplication of pairs."""

import json
from itertools import product
from math import isqrt
from pathlib import Path
import subprocess
import sys
import unittest

from quadratic_atom_check import Order, Result


def matrix(t, u, z):
    """Columns are the coefficients of z*1 and z*w in the basis (1, w)."""
    a, b = z
    return ((a, u * b), (b, a + t * b))


def determinant(t, u, z):
    (a, b), (c, d) = matrix(t, u, z)
    return a * d - b * c


def apply(t, u, x, y):
    return tuple(row[0] * y[0] + row[1] * y[1] for row in matrix(t, u, x))


def all_products(t, u, max_norm):
    """Independent oracle: enumerate BOTH factors, never divide or conjugate."""
    # In these particular bases, N(a,b) >= (a^2 + b^2)/2 by 2|ab| <= a^2 + b^2.
    # Each nonunit factor has norm <= max_norm/2. A square box thus suffices.
    assert abs(t) <= 1 and u <= -1
    bound = isqrt(max_norm)
    factors = []
    for z in product(range(-bound, bound + 1), repeat=2):
        n = determinant(t, u, z)
        if 2 <= n <= max_norm // 2:
            factors.append((z, n))
    return {
        apply(t, u, x, y)
        for x, nx in factors
        for y, ny in factors
        if nx * ny <= max_norm
    }


class AtomTests(unittest.TestCase):
    def assert_witness(self, order, z, result):
        t, u = order.t, order.u
        self.assertEqual(result.status, "reducible")
        self.assertIsNotNone(result.factors)
        x, y = result.factors
        self.assertEqual(apply(t, u, x, y), z)
        self.assertGreater(determinant(t, u, x), 1)
        self.assertGreater(determinant(t, u, y), 1)

    def test_exhaustive_pair_oracle(self):
        targets = list(product(range(-6, 7), repeat=2))
        for t, u in [(0, -1), (0, -2), (0, -5), (0, -8), (-1, -1), (1, -4)]:
            order = Order(t, u)
            limit = max(determinant(t, u, z) for z in targets)
            reducible = all_products(t, u, limit)
            for z in targets:
                with self.subTest(order=order, z=z):
                    n = determinant(t, u, z)
                    result = order.check(z)
                    self.assertEqual(result.norm, n)
                    if z in reducible:
                        self.assert_witness(order, z, result)
                    else:
                        status = {0: "zero", 1: "unit"}.get(n, "irreducible")
                        self.assertEqual(result, Result(status, n))

    def test_gaussian_integers(self):
        order = Order(0, -1)
        self.assertEqual(order.check((3, 0)), Result("irreducible", 9))
        self.assertEqual(
            order.check((5, 0)), Result("reducible", 25, ((2, 1), (2, -1)))
        )
        for z in [(0, 1), (0, -1), (1, 0), (-1, 0)]:
            self.assertEqual(order.check(z), Result("unit", 1))

    def test_nonunique_factorization(self):
        order = Order(0, -5)
        for x, y in [((2, 0), (3, 0)), ((1, 1), (1, -1))]:
            self.assertEqual(order.multiply(x, y), (6, 0))
            self.assertEqual(order.check(x).status, "irreducible")
            self.assertEqual(order.check(y).status, "irreducible")
        self.assert_witness(order, (6, 0), order.check((6, 0)))

    def test_norm_divisibility_does_not_suffice(self):
        order = Order(0, -8)
        # N(2) = 4 divides 76, but (2 + 3*w)/2 is not in this order.
        self.assertEqual(order.check((2, 3)), Result("irreducible", 76))

    def test_exact_boundaries(self):
        # Equal factor norms and zero radius in a row of the search ellipse.
        self.assertEqual(
            Order(0, -3).check((-3, 0)), Result("reducible", 9, ((0, 1), (0, 1)))
        )
        self.assertEqual(
            Order(0, -16).check((4, 0)), Result("reducible", 16, ((2, 0), (2, 0)))
        )

    def test_shifted_bases(self):
        # w' = w + k, so (a,b) becomes (a-k*b,b). Large shifts test exact rounding.
        for t, u in [(0, -1), (-1, -1), (1, -5)]:
            original = Order(t, u)
            for k in [3, -9, 10**160 + 7, -(10**160 + 7)]:
                shifted = Order(t + 2 * k, u - t * k - k * k)
                self.assertEqual(shifted.discriminant, original.discriminant)
                for a, b in product(range(-3, 4), repeat=2):
                    z = a - k * b, b
                    expected = original.check((a, b))
                    actual = shifted.check(z)
                    self.assertEqual(actual.norm, expected.norm)
                    self.assertEqual(actual.status, expected.status)
                    if actual.status == "reducible":
                        self.assert_witness(shifted, z, actual)

    def test_constructed_products(self):
        for t, u in [(0, -1), (1, -2), (-1, -3), (-4, -6), (7, -20), (0, -27)]:
            order = Order(t, u)
            for i in range(1, 51):
                x, y = (i + 10, i % 5 - 2), (i % 7 + 10, i % 3 - 1)
                z = apply(t, u, x, y)
                self.assertEqual(order.multiply(x, y), z)
                self.assertEqual(order.multiply(z, order.conjugate(z)), (order.norm(z), 0))
                self.assert_witness(order, z, order.check(z))

    def test_invalid_inputs(self):
        for t, u in [(0, 0), (2, -1), (3, -1), (0, 2)]:
            with self.assertRaises(ValueError):
                Order(t, u)
        for t, u in [(False, -1), (0, -1.0), ("0", -1)]:
            with self.assertRaises(TypeError):
                Order(t, u)
        order = Order(1, -1)
        for z in [None, (0,), (1, 2, 3), (True, 0), (2, 0.5), [1, 1]]:
            with self.assertRaises(TypeError):
                order.check(z)


class CliTests(unittest.TestCase):
    def invoke(self, *args):
        return subprocess.run(
            [sys.executable, "-B", "-m", "quadratic_atom_check", *args],
            text=True,
            capture_output=True,
            cwd=Path(__file__).resolve().parents[1],
        )

    def test_json(self):
        process = self.invoke("0", "-1", "5", "0", "--json")
        self.assertEqual(process.returncode, 0, process.stderr)
        self.assertEqual(
            json.loads(process.stdout),
            {"status": "reducible", "norm": 25, "factors": [[2, 1], [2, -1]]},
        )

    def test_human(self):
        process = self.invoke("0", "-1", "3", "0")
        self.assertEqual(process.returncode, 0, process.stderr)
        self.assertEqual(process.stdout.strip(), "irreducible (norm 9)")

    def test_errors(self):
        for args in [("0", "1", "2", "0"), ("0", "-1", "x", "0"), ("0",)]:
            process = self.invoke(*args)
            self.assertEqual(process.returncode, 2)
            self.assertIn("error:", process.stderr)
            self.assertNotIn("Traceback", process.stderr)


if __name__ == "__main__":
    unittest.main()
