"""Tests for the FIPS 186-4 domain parameter routines."""

import hashlib
import os
import unittest

import fips186
from fips186 import (
    DomainParameters,
    derive,
    generate_g,
    generate_pq,
    validate_g,
    validate_pq,
)

SAMPLE = os.path.join(os.path.dirname(__file__), "samples", "yellow-wallpaper-1952.txt")

# Known answers for the pinned artifact, L = 1024, N = 160. These are the
# numbers quoted in the write-up; they pin both hash variants, the declared
# seed-increment rule and the counter.
PINNED = {
    "sha1": {
        "seed_increments": 39,
        "counter": 401,
        "q": 0x918C9FC275F48AC734B2D8F9189D85BE0151C45D,
    },
    "sha256": {
        "seed_increments": 128,
        "counter": 125,
        "q": 0x94E11DDE8EACCB280A97B6A01D40090750C8AA17,
    },
}


def _seed() -> bytes:
    with open(SAMPLE, "rb") as handle:
        return handle.read()


class TestApprovedPairs(unittest.TestCase):
    def test_rejects_unapproved_ln(self):
        with self.assertRaises(ValueError):
            generate_pq(b"x" * 32, L=1024, N=256)

    def test_rejects_short_seed(self):
        with self.assertRaises(ValueError):
            generate_pq(b"short", L=1024, N=160)

    def test_rejects_hash_narrower_than_n(self):
        with self.assertRaises(ValueError):
            generate_pq(b"x" * 32, L=2048, N=256, hash_name="sha1")


class TestGenerationFromSmallSeed(unittest.TestCase):
    """A 32-octet seed exercises the same code path cheaply."""

    @classmethod
    def setUpClass(cls):
        cls.params = generate_g(generate_pq(b"curve-walk fips186 test seed...."))

    def test_sizes_and_divisibility(self):
        self.assertEqual(self.params.p.bit_length(), 1024)
        self.assertEqual(self.params.q.bit_length(), 160)
        self.assertEqual((self.params.p - 1) % self.params.q, 0)

    def test_counter_within_bound(self):
        self.assertLess(self.params.counter, 4 * 1024)

    def test_generator_has_order_q(self):
        self.assertEqual(pow(self.params.g, self.params.q, self.params.p), 1)
        self.assertGreaterEqual(self.params.g, 2)

    def test_validation_routines_accept(self):
        self.assertTrue(validate_pq(self.params))
        self.assertTrue(validate_g(self.params))

    def test_validation_rejects_tampered_p(self):
        bad = DomainParameters(**{**self.params.__dict__, "p": self.params.p + 2})
        self.assertFalse(validate_pq(bad))

    def test_validation_rejects_tampered_q(self):
        bad = DomainParameters(**{**self.params.__dict__, "q": self.params.q + 2})
        self.assertFalse(validate_pq(bad))

    def test_validation_rejects_wrong_counter(self):
        wrong = (self.params.counter + 1) % (4 * 1024)
        bad = DomainParameters(**{**self.params.__dict__, "counter": wrong})
        self.assertFalse(validate_pq(bad))

    def test_validation_rejects_counter_out_of_range(self):
        bad = DomainParameters(**{**self.params.__dict__, "counter": 4 * 1024})
        self.assertFalse(validate_pq(bad))

    def test_validation_rejects_tampered_g(self):
        bad = DomainParameters(**{**self.params.__dict__, "g": self.params.g * 2 % self.params.p})
        self.assertFalse(validate_g(bad))

    def test_validation_rejects_wrong_g_count(self):
        bad = DomainParameters(**{**self.params.__dict__, "g_count": self.params.g_count + 1})
        self.assertFalse(validate_g(bad))

    def test_generation_is_deterministic(self):
        again = generate_pq(b"curve-walk fips186 test seed....")
        self.assertEqual((again.p, again.q, again.counter, again.seed_increments),
                         (self.params.p, self.params.q, self.params.counter,
                          self.params.seed_increments))


class TestSeedIncrementRule(unittest.TestCase):
    def test_increment_wraps_within_seedlen(self):
        seed = b"\xff" * 4
        self.assertEqual(fips186._seed_plus(seed, 1), b"\x00" * 4)

    def test_recorded_seed_is_the_incremented_one(self):
        seed = b"curve-walk fips186 test seed...."
        params = generate_pq(seed)
        if params.seed_increments:
            self.assertNotEqual(params.seed, seed)
            self.assertEqual(params.seed, fips186._seed_plus(seed, params.seed_increments))
        self.assertTrue(validate_pq(params))


class TestPinnedArtifact(unittest.TestCase):
    """Known answers for the 50,637-octet public-domain extract."""

    @classmethod
    def setUpClass(cls):
        if not os.path.exists(SAMPLE):
            raise unittest.SkipTest("sample text not present")
        cls.seed = _seed()

    def test_seed_digest(self):
        self.assertEqual(
            hashlib.sha256(self.seed).hexdigest(),
            "d366ed8be912dddf3e942d2b3db6e8e1c9f42a22b6b230dadfd913d32a17db75",
        )
        self.assertEqual(len(self.seed) * 8, 405096)

    def test_known_answers_and_validation(self):
        for name, expected in PINNED.items():
            with self.subTest(hash=name):
                out = derive(self.seed, 1024, 160, name)
                self.assertEqual(out["seed_increments"], expected["seed_increments"])
                self.assertEqual(out["counter"], expected["counter"])
                self.assertEqual(out["q"], hex(expected["q"]))
                self.assertTrue(all(out["checks"][k] for k in (
                    "validate_pq_A_1_1_3", "validate_g_A_2_4",
                    "p_minus_1_divisible_by_q", "g_order_is_q")))
                # The seed that validates is not the text: it is the text plus
                # the recorded increments.
                self.assertFalse(out["checks"]["seed_is_the_original"])


if __name__ == "__main__":
    unittest.main()
