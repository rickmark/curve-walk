import json
import unittest
from pathlib import Path

from generate import (
    PRIME_CONGRUENCE,
    cornacchia,
    curve_order,
    derive_parameters,
    derive_prime,
    embedding_degree,
    lift_x,
    prime_order_coefficients,
    published_coefficients,
    sextic_traces,
    text_integer,
    verify_parameters,
)
from walk import number

K1 = json.loads(Path(__file__).with_name("k1.json").read_text())
SAMPLE = (
    b"A pinned octet string stands in for a published artifact. Its only job is to "
    b"be fixed before the parameters exist, so that a reader can check the digest "
    b"and then check the arithmetic.\n"
)


class FieldArithmeticTests(unittest.TestCase):
    def test_cornacchia_matches_published_k1_fields(self):
        for name, curve in K1["curves"].items():
            with self.subTest(curve=name):
                p = number(curve["p"])
                L, M = cornacchia(p)
                self.assertEqual(L * L + 27 * M * M, 4 * p)

    def test_sextic_traces_are_six_and_within_hasse(self):
        p = number(K1["curves"]["secp256k1"]["p"])
        traces = sextic_traces(p)
        self.assertEqual(len(traces), 6)
        for trace in traces:
            self.assertLessEqual(abs(trace), 2 * int(p**0.5) + 2)

    def test_cornacchia_rejects_p_congruent_2_mod_3(self):
        self.assertIsNone(cornacchia(11))


class PublishedCurveTests(unittest.TestCase):
    def test_curve_order_reproduces_published_orders(self):
        for name, curve in K1["curves"].items():
            with self.subTest(curve=name):
                p, b, n = (number(curve[key]) for key in ("p", "b", "n"))
                self.assertEqual(curve_order(p, b), n)

    def test_published_fields_are_one_mod_21(self):
        for name, curve in K1["curves"].items():
            with self.subTest(curve=name):
                self.assertEqual(number(curve["p"]) % PRIME_CONGRUENCE, 1)

    def test_smallest_prime_order_b_matches_published(self):
        rows = published_coefficients(K1)
        self.assertEqual(rows["secp160k1"]["smallest"], 7)
        self.assertEqual(rows["secp192k1"]["smallest"], 3)
        self.assertEqual(rows["secp256k1"]["smallest"], 7)
        for name in ("secp160k1", "secp192k1", "secp256k1"):
            self.assertTrue(rows[name]["matches"], name)

    def test_secp224k1_smallest_is_isomorphic_to_published(self):
        row = published_coefficients(K1)["secp224k1"]
        self.assertEqual(row["smallest"], 2)
        self.assertEqual(row["published"], 5)
        self.assertFalse(row["matches"])
        self.assertTrue(row["isomorphic_to_published"])

    def test_published_curves_have_high_embedding_degree(self):
        for name, curve in K1["curves"].items():
            with self.subTest(curve=name):
                p, n = number(curve["p"]), number(curve["n"])
                self.assertIsNone(embedding_degree(p, n))


class SmallCurveTests(unittest.TestCase):
    @staticmethod
    def brute_force_order(p, b):
        """Count E(F_p) directly, including the point at infinity."""
        squares = {}
        for y in range(p):
            squares.setdefault(y * y % p, 0)
            squares[y * y % p] += 1
        return 1 + sum(squares.get((pow(x, 3, p) + b) % p, 0) for x in range(p))

    def test_curve_order_matches_a_direct_count(self):
        for p in (7, 13, 31, 43, 61):
            for b in range(1, 7):
                with self.subTest(p=p, b=b):
                    self.assertEqual(curve_order(p, b), self.brute_force_order(p, b))

    def test_prime_order_coefficients_matches_a_direct_count(self):
        from walk import is_probable_prime

        for p in (13, 31, 43):
            expected = [
                b for b in range(1, 7) if is_probable_prime(self.brute_force_order(p, b))
            ]
            with self.subTest(p=p):
                self.assertEqual(prime_order_coefficients(p, maximum=6), expected)

    def test_lift_x_returns_even_y_on_the_curve(self):
        p, b = 7, 3
        increments, x, y = lift_x(2, p, b)
        self.assertEqual(y % 2, 0)
        self.assertEqual((y * y - pow(x, 3, p) - b) % p, 0)
        self.assertGreaterEqual(increments, 0)

    def test_lift_x_raises_past_its_limit(self):
        with self.assertRaises(ValueError):
            lift_x(0, 7, 3, limit=0)


class DerivationTests(unittest.TestCase):
    def test_text_integer_keeps_leading_zero_bytes_significant(self):
        self.assertEqual(text_integer(b"\x00\x01"), 1)
        self.assertEqual(text_integer(b"\x01").bit_length(), 1)
        self.assertNotEqual(text_integer(b"ab"), text_integer(b"ba"))

    def test_derive_prime_accepts_only_the_declared_shape(self):
        accepted = derive_prime(0, 160)
        self.assertEqual(accepted["p"], 2**160 - 2**32 - accepted["c"])
        self.assertEqual(accepted["p"] % PRIME_CONGRUENCE, 1)
        self.assertTrue(accepted["coefficients"])
        self.assertEqual(accepted["increments"], accepted["c"])

    def test_derive_prime_respects_its_step_limit(self):
        with self.assertRaises(ValueError):
            derive_prime(0, 160, step_limit=1)

    def test_derived_parameters_pass_every_check(self):
        result = derive_parameters(SAMPLE, 160)
        self.assertTrue(all(result["checks"].values()), result["checks"])
        self.assertEqual(result["c0"], text_integer(SAMPLE) % 2**32)
        self.assertEqual(result["b"], result["prime_order_coefficients"][0])
        self.assertEqual(result["h"], 1)
        self.assertEqual(result["octets"] * 8, result["bits"])

    def test_derivation_is_deterministic(self):
        first = derive_parameters(SAMPLE, 160)
        second = derive_parameters(SAMPLE, 160)
        self.assertEqual(first["p"], second["p"])
        self.assertEqual((first["gx"], first["gy"]), (second["gx"], second["gy"]))

    def test_one_byte_change_moves_every_parameter(self):
        other = derive_parameters(SAMPLE[:-1], 160)
        base = derive_parameters(SAMPLE, 160)
        self.assertNotEqual(base["p"], other["p"])
        self.assertNotEqual(base["hx"], other["hx"])

    def test_verify_parameters_rejects_a_tampered_generator(self):
        result = derive_parameters(SAMPLE, 160)
        result["gx"] = (result["gx"] + 1) % result["p"]
        self.assertFalse(verify_parameters(result)["g_is_double_of_h"])


if __name__ == "__main__":
    unittest.main()
