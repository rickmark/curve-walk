"""Derive SEC 2 `k1`-shaped domain parameters forward from a pinned octet string.

The division walks in walk.py read a published generator backwards. This module
runs the other direction: it takes a byte string that a reader can pin by digest,
reduces it into a field, and produces a complete prime-order parameter set
(p, a = 0, b, G, n, h = 1) under a rule whose every criterion is fixed in advance.

    c0 = N mod 2^32, N the big-endian integer of the octets
    p  = 2^w - 2^32 - c, the first c >= c0 that is prime, is 1 mod 21, and
         admits some b <= 30 giving y^2 = x^3 + b prime order
    b  = the smallest such coefficient
    H  = the lift of x0 = N mod p by try-and-increment, with even y
    G  = 2H, n = #E(F_p), h = 1

Because a = 0 the curve has j = 0 and complex multiplication by Q(sqrt(-3)), so
solving 4p = L^2 + 27 M^2 by Cornacchia gives the six sextic-twist traces in
closed form and no point-counting algorithm is needed.

Applied to the four published `k1` fields the same rule returns the published
coefficients (see --sec2-coefficients): 7, 3, 2 and 7 against 7, 3, 5 and 7, the
one difference being the known isomorphism on secp224k1, where 5/2 is a sixth
power so b = 2 and b = 5 share one prime order. In this family the prime is
nearly forced by its shape and the coefficient by the rule; the base point is the
only parameter with real freedom in it.

Variable-time research code. Parameters produced here are illustrative: they
carry no twist-security, no cofactor diversity and no review. Never use them for
keys.

Rule and discussion: https://rickmark.me/blog/pinning-a-generator-to-a-book/
"""
import argparse
import hashlib
import json
import random
from math import isqrt
from pathlib import Path

from walk import (
    _make_ec_ops,
    decompose_poly,
    is_probable_prime,
    number,
    phi9_remainder,
    sqrt_mod_p,
)

# The SEC 2 `k1` fields satisfy the stronger p = 1 mod 21, not only the
# complex-multiplication requirement p = 1 mod 3.
PRIME_CONGRUENCE = 21
DEFAULT_MAX_B = 30
DEFAULT_EMBEDDING_BOUND = 100


def text_integer(data):
    """Read an octet string as a big-endian unsigned integer, zeros significant."""
    return int.from_bytes(data, "big")


def cornacchia(p, d=27):
    """Solve 4p = L^2 + d*M^2 for prime p, returning (L, M) or None.

    Modified Cornacchia (Cohen, Algorithm 1.5.3) for discriminant -d.
    """
    root = sqrt_mod_p(-d, p)
    if root is None:
        return None
    bound = isqrt(4 * p)
    for candidate in (root, p - root):
        # CRT the root of -d mod p with the odd root of -d mod 4.
        x = candidate if (candidate + d) % 2 == 0 else candidate + p
        a, b = 2 * p, x % (2 * p)
        while b > bound or b * b > 4 * p:
            a, b = b, a % b
        remainder = 4 * p - b * b
        if remainder % d:
            continue
        square = remainder // d
        m = isqrt(square)
        if m * m == square:
            return abs(b), m
    return None


def sextic_traces(p):
    """Return the six possible traces of j = 0 curves over F_p (p = 1 mod 3)."""
    solution = cornacchia(p)
    if solution is None:
        raise ValueError("4p = L^2 + 27 M^2 has no solution; p must be 1 mod 3")
    L, M = solution
    if L * L + 27 * M * M != 4 * p:
        raise ValueError("Cornacchia returned an invalid representation")
    if L % 3 != 1:
        L = -L
    halves = ((L + 9 * M) // 2, (L - 9 * M) // 2)
    return sorted({L, -L, halves[0], -halves[0], halves[1], -halves[1]})


def random_point(p, b, rng):
    """Return a uniformly chosen affine point of y^2 = x^3 + b over F_p."""
    while True:
        x = rng.randrange(p)
        y = sqrt_mod_p((pow(x, 3, p) + b) % p, p)
        if y is not None:
            return x, y


# Below this bound a direct character-sum is both exact and faster than
# distinguishing six candidate traces by scalar multiplication.
DIRECT_COUNT_BOUND = 1 << 16


def direct_order(p, b):
    """Return #E(F_p) by summing Legendre symbols; exact, for small p only."""
    total = 1
    for x in range(p):
        rhs = (pow(x, 3, p) + b) % p
        if rhs == 0:
            total += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            total += 2
    return total


def curve_order(p, b, traces=None, rounds=8, seed=0):
    """Return #E(F_p) for y^2 = x^3 + b by identifying its sextic-twist trace."""
    if p < DIRECT_COUNT_BOUND:
        return direct_order(p, b)
    if traces is None:
        traces = sextic_traces(p)
    candidates = [p + 1 - trace for trace in traces]
    if len(candidates) == 1:
        return candidates[0]
    # Jacobian coordinates: one inversion-free ladder per candidate, which is
    # what makes a 1,024-bit width finish in minutes rather than hours.
    mul_jac = _make_ec_ops(p, 0)[4]
    rng = random.Random(seed)
    for _ in range(rounds):
        x, y = random_point(p, b, rng)
        candidates = [n for n in candidates if mul_jac(n, (x, y, 1))[2] == 0]
        if len(candidates) == 1:
            break
    if not candidates:
        raise ValueError("no sextic-twist order annihilates the sampled points")
    return candidates[0]


def prime_order_coefficients(p, traces=None, maximum=DEFAULT_MAX_B):
    """Return every b in 1..maximum for which y^2 = x^3 + b has prime order."""
    if traces is None:
        traces = sextic_traces(p)
    found = []
    for b in range(1, maximum + 1):
        if b % p == 0:
            continue
        if is_probable_prime(curve_order(p, b, traces)):
            found.append(b)
    return found


def embedding_degree(p, n, maximum=DEFAULT_EMBEDDING_BOUND):
    """Return the smallest k <= maximum with p^k = 1 mod n, else None (MOV check)."""
    power = p % n
    for k in range(1, maximum + 1):
        if power == 1:
            return k
        power = power * p % n
    return None


def lift_x(x0, p, b, limit=4096):
    """Try-and-increment from x0 to the first x-coordinate on y^2 = x^3 + b.

    Returns (increments, x, y) with y even. About half of all field elements are
    x-coordinates, so the expected number of increments is one.
    """
    for i in range(limit):
        x = (x0 + i) % p
        y = sqrt_mod_p((pow(x, 3, p) + b) % p, p)
        if y is not None:
            return i, x, (p - y if y % 2 else y)
    raise ValueError("no x-coordinate within the increment limit")


def derive_prime(c0, width, maximum_b=DEFAULT_MAX_B, step_limit=1 << 20):
    """Return the first accepted (c, p, traces, coefficients) at or above c0.

    A candidate is accepted when p = 2^width - 2^32 - c is an odd prime above 3,
    p = 1 mod PRIME_CONGRUENCE, and some b <= maximum_b gives prime order.
    """
    c = c0
    primes_tested = 0
    while c - c0 <= step_limit:
        p = 2**width - 2**32 - c
        if p > 3 and p % 2 and p % PRIME_CONGRUENCE == 1 and is_probable_prime(p):
            primes_tested += 1
            traces = sextic_traces(p)
            coefficients = prime_order_coefficients(p, traces, maximum_b)
            if coefficients:
                return {
                    "c": c,
                    "p": p,
                    "traces": traces,
                    "coefficients": coefficients,
                    "increments": c - c0,
                    "primes_tested": primes_tested,
                }
        c += 1
    raise ValueError("no accepted prime within the step limit")


def derive_parameters(data, width, maximum_b=DEFAULT_MAX_B, step_limit=1 << 20):
    """Derive a complete prime-order parameter set from pinned octets."""
    N = text_integer(data)
    c0 = N % 2**32
    accepted = derive_prime(c0, width, maximum_b, step_limit)
    p, traces = accepted["p"], accepted["traces"]
    b = accepted["coefficients"][0]
    n = curve_order(p, b, traces)
    x0 = N % p
    increments, hx, hy = lift_x(x0, p, b)
    add, mul = _make_ec_ops(p, 0)[:2]
    gx, gy = add((hx, hy), (hx, hy))
    result = {
        "width": width,
        "sha256": hashlib.sha256(data).hexdigest(),
        "octets": len(data),
        "bits": len(data) * 8,
        "c0": c0,
        "c": accepted["c"],
        "prime_increments": accepted["increments"],
        "primes_tested": accepted["primes_tested"],
        "p": p,
        "a": 0,
        "b": b,
        "prime_order_coefficients": accepted["coefficients"],
        "x0": x0,
        "lift_increments": increments,
        "hx": hx,
        "hy": hy,
        "gx": gx,
        "gy": gy,
        "n": n,
        "h": 1,
        "twist_orders": sorted(p + 1 - trace for trace in traces),
        "phi9_remainder": phi9_remainder(hx),
        "poly": decompose_poly(hx),
    }
    result["checks"] = verify_parameters(result)
    return result


def verify_parameters(result):
    """Re-derive every claim in a parameter set from p, b, H and n alone."""
    p, b, n = result["p"], result["b"], result["n"]
    hx, hy, gx, gy = result["hx"], result["hy"], result["gx"], result["gy"]
    add, mul = _make_ec_ops(p, 0)[:2]
    H = (hx, hy)
    order_bound = isqrt(p) * 2
    return {
        "p_prime": is_probable_prime(p),
        "p_congruent_1_mod_21": p % PRIME_CONGRUENCE == 1,
        "p_solinas_shape": p == 2 ** result["width"] - 2**32 - result["c"],
        "nonsingular": bool((27 * b * b) % p),
        "h_on_curve": (hy * hy - pow(hx, 3, p) - b) % p == 0,
        "h_even_y": hy % 2 == 0,
        "g_is_double_of_h": add(H, H) == (gx, gy),
        "n_prime": is_probable_prime(n),
        "n_annihilates_g": mul(n, (gx, gy)) is None,
        "hasse_interval": abs(n - (p + 1)) <= order_bound,
        "cofactor_one": result["h"] == 1,
        "not_anomalous": n != p,
        "embedding_degree_above_bound": embedding_degree(p, n) is None,
        "x0_is_projection": result["x0"] == result["x0"] % p,
        "lift_from_x0": (result["hx"] - result["x0"] - result["lift_increments"]) % p == 0,
    }


def published_coefficients(config, maximum=DEFAULT_MAX_B):
    """Compare the smallest prime-order b with each published b in a walk config."""
    rows = {}
    for name, curve in config["curves"].items():
        p = number(curve["p"])
        if number(curve["a"]) != 0:
            continue
        traces = sextic_traces(p)
        coefficients = prime_order_coefficients(p, traces, maximum)
        published = number(curve["b"])
        rows[name] = {
            "prime_order_coefficients": coefficients,
            "smallest": coefficients[0] if coefficients else None,
            "published": published,
            "matches": bool(coefficients) and coefficients[0] == published,
            "published_order": curve_order(p, published, traces),
            "smallest_order": curve_order(p, coefficients[0], traces) if coefficients else None,
        }
        rows[name]["isomorphic_to_published"] = (
            rows[name]["smallest_order"] == rows[name]["published_order"]
        )
    return rows


def _hex_tree(value):
    if isinstance(value, bool) or value is None:
        return value
    if isinstance(value, int):
        return hex(value) if value > 0xFFFF else value
    if isinstance(value, list):
        return [_hex_tree(item) for item in value]
    if isinstance(value, dict):
        return {key: _hex_tree(item) for key, item in value.items()}
    return value


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, nargs="?", help="file of pinned octets")
    parser.add_argument(
        "--width",
        type=int,
        action="append",
        dest="widths",
        help="field width in bits; repeat for several (default 256)",
    )
    parser.add_argument("--max-b", type=int, default=DEFAULT_MAX_B)
    parser.add_argument("--step-limit", type=number, default=1 << 20)
    parser.add_argument(
        "--sec2-coefficients",
        type=Path,
        nargs="?",
        const=Path(__file__).with_name("k1.json"),
        help="instead, check the smallest-prime-order rule against a published config",
    )
    args = parser.parse_args()
    try:
        if args.sec2_coefficients is not None:
            config = json.loads(args.sec2_coefficients.read_text())
            for name, row in published_coefficients(config, args.max_b).items():
                print(name, json.dumps(_hex_tree(row)))
        else:
            if args.source is None:
                parser.error("a source file is required unless --sec2-coefficients is given")
            data = args.source.read_bytes()
            for width in args.widths or [256]:
                result = derive_parameters(data, width, args.max_b, args.step_limit)
                print(width, json.dumps(_hex_tree(result)))
    except (OSError, KeyError, ValueError, TypeError) as error:
        parser.error(str(error))
