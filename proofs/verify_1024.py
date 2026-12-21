#!/usr/bin/env python3
"""Independently replay the concrete 1024-bit and CRT claims in the paper.

This script does not import walk.py. PARI/GP 2.17+ checks the committed ECPP
certificates and computes both curve orders; Python checks points and lifts.
"""

import json
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent
PROOFS = ROOT / "proofs"


def integer(value):
    return int(value, 0) if isinstance(value, str) else value


def add(left, right, p, a):
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if x1 == x2:
        slope = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    return x3, (slope * (x1 - x3) - y1) % p


def multiply(k, point, p, a):
    result = None
    while k:
        if k & 1:
            result = add(result, point, p, a)
        point = add(point, point, p, a)
        k >>= 1
    return result


def on_curve(point, p, a, b):
    x, y = point
    return 0 <= x < p and 0 <= y < p and (y * y - x**3 - a * x - b) % p == 0


def even_root(rhs, p):
    """Tonelli-Shanks, with Euler's criterion before extraction."""
    rhs %= p
    if rhs == 0:
        return 0
    if pow(rhs, (p - 1) // 2, p) != 1:
        return None
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    if s == 1:
        root = pow(rhs, (p + 1) // 4, p)
    else:
        z = 2
        while pow(z, (p - 1) // 2, p) != p - 1:
            z += 1
        c, t, root, m = pow(z, q, p), pow(rhs, q, p), pow(rhs, (q + 1) // 2, p), s
        while t != 1:
            i, square = 1, t * t % p
            while square != 1:
                square = square * square % p
                i += 1
            factor = pow(c, 1 << (m - i - 1), p)
            root = root * factor % p
            t = t * factor * factor % p
            c = factor * factor % p
            m = i
    assert root * root % p == rhs
    return root if root % 2 == 0 else p - root


def crt(residues):
    modulus = 1
    for _, prime in residues:
        modulus *= prime
    value = 0
    for residue, prime in residues:
        part = modulus // prime
        value += residue * part * pow(part, -1, prime)
    return value % modulus, modulus


def phi9_remainder(value):
    divisor = (1 << 6) | (1 << 3) | 1
    while value.bit_length() > 6:
        value ^= divisor << (value.bit_length() - 7)
    return value


def pari_certificate_and_order(p, n):
    # The certificate subject is checked separately from certificate validity.
    script = f"""default(parisizemax,1073741824)
allocatemem(134217728)
p={p};
n={n};
pc=read("proofs/p1024.pari.cert");
nc=read("proofs/n1024.pari.cert");
if(pc[1][1]!=p || !primecertisvalid(pc), error("p certificate failed"));
if(nc[1][1]!=n || !primecertisvalid(nc), error("n certificate failed"));
if(ellcard(ellinit([0,0,0,0,7],p))!=n, error("E7 order mismatch"));
if(ellcard(ellinit([0,0,0,0,3],p))!=n, error("E3 order mismatch"));
print("PARI_CERTIFICATES_AND_ORDERS_VERIFIED")
\\q
"""
    run = subprocess.run(
        ["gp", "-q", "-f"], input=script, text=True, capture_output=True,
        cwd=ROOT, timeout=120, check=False,
    )
    if run.returncode or "PARI_CERTIFICATES_AND_ORDERS_VERIFIED" not in run.stdout:
        raise RuntimeError(f"PARI replay failed: {run.stdout[-1000:]} {run.stderr[-1000:]}")


def main():
    paper = json.loads((PROOFS / "paper_1024.json").read_text())
    k1 = json.loads((ROOT / "k1.json").read_text())
    r1 = json.loads((ROOT / "r1.json").read_text())
    p1024 = 2**1024 - 2**32 - 729761
    n1024 = integer(paper["n"])
    t166 = integer(paper["T166"])
    assert paper["p_formula"] == "2^1024 - 2^32 - 729761"
    assert p1024.bit_length() == n1024.bit_length() == 1024

    # Derive all four observed half-points from SEC 2 generators in k1.json.
    residues = []
    for name, data in k1["curves"].items():
        p, a, b, n = (integer(data[key]) for key in ("p", "a", "b", "n"))
        generator = (integer(data["gx"]), integer(data["gy"]))
        assert on_curve(generator, p, a, b)
        half = multiply((n + 1) // 2, generator, p, a)
        assert half is not None and half[1] % 2 == 0
        assert add(half, half, p, a) == generator
        if name in ("secp224k1", "secp256k1"):
            assert half[0] == t166
        if name in ("secp160k1", "secp192k1"):
            assert even_root(pow(t166, 3, p) + b, p) is not None
        residue = (half[0] - t166) * pow(2**168, -1, p) % p
        residues.append((residue, p))

    d0, moduli_product = crt(residues)
    s0 = d0 * 2**168 + t166
    assert s0 == integer(k1["S"])
    s_star = s0 + paper["k"] * moduli_product * 2**168
    assert s_star % 2**168 == t166
    assert phi9_remainder(t166) == phi9_remainder(s_star) == 0
    assert s_star < p1024
    assert s0 + (2**24 - 1) * moduli_product * 2**168 < p1024
    assert s0 + 2**24 * moduli_product * 2**168 >= p1024
    primes = {name: integer(data["p"]) for name, data in k1["curves"].items()}
    product_224_256 = primes["secp224k1"] * primes["secp256k1"]
    assert d0 % product_224_256 == 0
    q_star = (d0 + paper["k"] * moduli_product) // product_224_256
    assert q_star.bit_length() == 366
    p160, p192, p224, p256 = (primes[f"secp{width}k1"] for width in (160, 192, 224, 256))
    z = 16
    r1024_256 = (z**8 + 977) ** 4 - z**8 - 729761
    delta_q = z**16 + 21391 * z**8 + 2 * 4553 + 1
    # Section 3.4, equation (13): exact identity only, not a security proof.
    lattice_expression = (
        11316 * p160 * p192 + 1865072267 * p160**2
        + 1848158453 * z**8 * p256
        + 1037248187 * (p192**2 - p160 * p224)
        + 808326659 * p256 - 27994263 * p224 - 5008460 * p192
        + 70090999 * p160 - 1503760917 * r1024_256
        + 1230466859 * z**24 + 1623465996 * delta_q
        + 1361697860 * z**8 + 2818301
    )
    assert q_star == lattice_expression

    # Reproduce the paper's specific *selection rule*: Phi9 plus the five
    # NIST r1 quadratic-residue tests. It selects k=11316 from smaller lifts.
    nist_names = ("secp192r1", "secp224r1", "secp256r1", "secp384r1", "secp521r1")
    def selected(k):
        candidate = s0 + k * moduli_product * 2**168
        if phi9_remainder(candidate):
            return False
        for name in nist_names:
            curve = r1["curves"][name]
            p, a, b = (integer(curve[key]) for key in ("p", "a", "b"))
            x = candidate % p
            rhs = (pow(x, 3, p) + a * x + b) % p
            if rhs == 0 or pow(rhs, (p - 1) // 2, p) != 1:
                return False
        return True
    assert next(k for k in range(paper["k"] + 1) if selected(k)) == paper["k"]

    # The 1024-bit point data are copied verbatim from the cited paper.
    for model in ("b7", "b3"):
        data = paper[model]
        h = tuple(integer(data["H"][axis]) for axis in ("x", "y"))
        g = tuple(integer(data["G"][axis]) for axis in ("x", "y"))
        assert on_curve(h, p1024, 0, data["b"])
        assert on_curve(g, p1024, 0, data["b"])
        assert h[1] % 2 == 0 and add(h, h, p1024, 0) == g
        assert multiply(n1024, h, p1024, 0) is None
        assert h[0] == (s_star if model == "b7" else t166)
    assert pow(7 * pow(3, -1, p1024) % p1024, (p1024 - 1) // 6, p1024) == 1

    # These r1 checks establish point/order compatibility, not generator provenance.
    for name, data in r1["curves"].items():
        p, a, b, n = (integer(data[key]) for key in ("p", "a", "b", "n"))
        x = s_star % p
        y = even_root(pow(x, 3, p) + a * x + b, p)
        assert y is not None, name
        assert on_curve((x, y), p, a, b)
        assert multiply(n, (x, y), p, a) is None, name

    pari_certificate_and_order(p1024, n1024)
    print("Verified: p and n ECPP certificates; #E7=#E3=n; 4 k1 half-points; CRT and Phi9; first qualifying k=11316; equation (13); 2 published 1024-bit point pairs; 6 r1 point/order projections")


if __name__ == "__main__":
    main()
