#!/usr/bin/env python3
"""FIPS 186-4 DSA domain parameter generation from a pinned seed.

Implements the four appendix routines that matter for provenance:

  A.1.1.2  Generation of the probable primes p and q using an approved hash
  A.1.1.3  Validation of generated probable primes p and q
  A.2.3    Verifiable canonical generation of the generator g
  A.2.4    Validation routine when the canonical generation method was used

The point of running these with a large pinned text as the
``domain_parameter_seed`` is comparative. FIPS 186-4 bounds ``seedlen`` only
from below (``seedlen >= N``), so a 405,096-bit seed is permitted; the hash
compresses it to one digest immediately, so the size does no work. What the
procedure does give, and what SEC 2 never published for its base points, is a
validation routine: anyone holding the seed can recompute p, q and g and check
them. That verifiability is about the *derivation*, not about the seed. Where
the seed came from is outside the standard entirely.

One deviation is declared here because the standard leaves it open. A.1.1.2
step 5 says that if q is composite you obtain a *new random* seed and start
over, which a fixed published seed cannot do. This module instead increments
the seed as a big-endian integer modulo ``2**seedlen`` and reports how many
increments were needed, so the rule is deterministic and auditable. The
consequence is worth stating plainly: the seed that validates is the
incremented one, not the original text, and nothing in A.1.1.3 reveals that
the publisher walked to it.

Numbers generated here are illustrations. 1,024-bit finite-field DSA is
deprecated (Logjam), and nothing in this file should be used for keys.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from dataclasses import dataclass, asdict
from typing import Callable, Optional

from walk import is_probable_prime

# FIPS 186-4 Table in A.1.1.2: the approved (L, N) pairs.
APPROVED_LN = ((1024, 160), (2048, 224), (2048, 256), (3072, 256))

HASHES: dict[str, Callable[[], "hashlib._Hash"]] = {
    "sha1": hashlib.sha1,
    "sha224": hashlib.sha224,
    "sha256": hashlib.sha256,
    "sha384": hashlib.sha384,
    "sha512": hashlib.sha512,
}


@dataclass
class DomainParameters:
    """One generated parameter set, with everything a validator needs."""

    L: int
    N: int
    hash_name: str
    p: int
    q: int
    g: Optional[int]
    seed: bytes
    counter: int
    seed_increments: int
    g_index: Optional[int] = None
    g_count: Optional[int] = None

    def to_json(self) -> dict:
        d = asdict(self)
        d["seed"] = {
            "octets": len(self.seed),
            "bits": len(self.seed) * 8,
            "sha256": hashlib.sha256(self.seed).hexdigest(),
        }
        for key in ("p", "q", "g"):
            if d[key] is not None:
                d[key] = hex(d[key])
        return d


def _seed_plus(seed: bytes, delta: int) -> bytes:
    """``(domain_parameter_seed + delta) mod 2**seedlen`` as seedlen bits."""
    n = len(seed)
    value = (int.from_bytes(seed, "big") + delta) % (1 << (n * 8))
    return value.to_bytes(n, "big")


def _hash_int(hashfn, data: bytes) -> int:
    return int.from_bytes(hashfn(data).digest(), "big")


def generate_pq(
    seed: bytes,
    L: int = 1024,
    N: int = 160,
    hash_name: str = "sha256",
    max_seed_increments: int = 4096,
) -> DomainParameters:
    """FIPS 186-4 A.1.1.2, with the declared seed-increment rule above."""
    if (L, N) not in APPROVED_LN:
        raise ValueError(f"(L, N) = ({L}, {N}) is not an approved pair")
    hashfn = HASHES[hash_name]
    outlen = hashfn().digest_size * 8
    if outlen < N:
        raise ValueError(f"{hash_name} gives outlen {outlen} < N {N}")
    if len(seed) * 8 < N:
        raise ValueError("seedlen must be at least N bits")

    n = -(-L // outlen) - 1          # ceil(L / outlen) - 1
    b = L - 1 - n * outlen

    for increments in range(max_seed_increments):
        current = _seed_plus(seed, increments)
        U = _hash_int(hashfn, current) % (1 << (N - 1))
        q = (1 << (N - 1)) + U + 1 - (U % 2)
        if not is_probable_prime(q):
            continue
        offset = 1
        for counter in range(4 * L):
            W = 0
            for j in range(n + 1):
                V = _hash_int(hashfn, _seed_plus(current, offset + j))
                if j == n:
                    V %= 1 << b
                W += V << (j * outlen)
            X = W + (1 << (L - 1))
            c = X % (2 * q)
            p = X - (c - 1)
            if p >= (1 << (L - 1)) and is_probable_prime(p):
                return DomainParameters(
                    L=L, N=N, hash_name=hash_name, p=p, q=q, g=None,
                    seed=current, counter=counter, seed_increments=increments,
                )
            offset += n + 1
    raise RuntimeError(f"no (p, q) within {max_seed_increments} seed increments")


def validate_pq(params: DomainParameters) -> bool:
    """FIPS 186-4 A.1.1.3. Recomputes p and q from the seed and compares."""
    L, N = params.L, params.N
    if (L, N) not in APPROVED_LN:
        return False
    if params.counter > 4 * L - 1:
        return False
    hashfn = HASHES[params.hash_name]
    outlen = hashfn().digest_size * 8
    n = -(-L // outlen) - 1
    b = L - 1 - n * outlen

    U = _hash_int(hashfn, params.seed) % (1 << (N - 1))
    computed_q = (1 << (N - 1)) + U + 1 - (U % 2)
    if computed_q != params.q or not is_probable_prime(params.q):
        return False

    offset = params.counter * (n + 1) + 1
    W = 0
    for j in range(n + 1):
        V = _hash_int(hashfn, _seed_plus(params.seed, offset + j))
        if j == n:
            V %= 1 << b
        W += V << (j * outlen)
    X = W + (1 << (L - 1))
    c = X % (2 * params.q)
    computed_p = X - (c - 1)
    if computed_p != params.p or params.p < (1 << (L - 1)):
        return False
    return is_probable_prime(params.p)


def _ggen_input(seed: bytes, index: int, count: int) -> bytes:
    return seed + b"ggen" + bytes([index]) + count.to_bytes(2, "big")


def generate_g(params: DomainParameters, index: int = 1) -> DomainParameters:
    """FIPS 186-4 A.2.3, verifiable canonical generation of the generator."""
    if not 0 <= index <= 0xFF:
        raise ValueError("index is one octet")
    hashfn = HASHES[params.hash_name]
    e = (params.p - 1) // params.q
    for count in range(1, 1 << 16):
        W = _hash_int(hashfn, _ggen_input(params.seed, index, count))
        g = pow(W, e, params.p)
        if g >= 2:
            params.g, params.g_index, params.g_count = g, index, count
            return params
    raise RuntimeError("no g")


def validate_g(params: DomainParameters) -> bool:
    """FIPS 186-4 A.2.4, for a g produced by the canonical method."""
    if params.g is None or params.g_count is None or params.g_index is None:
        return False
    if not 2 <= params.g <= params.p - 1:
        return False
    if pow(params.g, params.q, params.p) != 1:
        return False
    hashfn = HASHES[params.hash_name]
    e = (params.p - 1) // params.q
    W = _hash_int(hashfn, _ggen_input(params.seed, params.g_index, params.g_count))
    return pow(W, e, params.p) == params.g


def derive(seed: bytes, L: int = 1024, N: int = 160, hash_name: str = "sha256") -> dict:
    """Generate (p, q, g) from one seed and run both validation routines."""
    params = generate_g(generate_pq(seed, L, N, hash_name))
    out = params.to_json()
    out["checks"] = {
        "validate_pq_A_1_1_3": validate_pq(params),
        "validate_g_A_2_4": validate_g(params),
        "p_minus_1_divisible_by_q": (params.p - 1) % params.q == 0,
        "g_order_is_q": pow(params.g, params.q, params.p) == 1,
        "seed_is_the_original": params.seed == seed,
    }
    return out


def main(argv: Optional[list[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("seed_file", help="file whose octets are the domain_parameter_seed")
    ap.add_argument("--L", type=int, default=1024)
    ap.add_argument("--N", type=int, default=160)
    ap.add_argument("--hash", dest="hash_name", default="sha256", choices=sorted(HASHES))
    args = ap.parse_args(argv)
    with open(args.seed_file, "rb") as handle:
        seed = handle.read()
    print(json.dumps(derive(seed, args.L, args.N, args.hash_name), indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
