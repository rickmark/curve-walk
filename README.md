# curve-walk

Elliptic curve generator multiplication/division walk toolkit and digit-polynomial structural auditor for comparing the SEC 2 prime Koblitz (`k1`) family against the NIST/SECG verifiably-random (`r1`) family.

> **Research code notice:** All field and scalar arithmetic in this repository is variable-time and intended strictly for public-parameter provenance analysis—never for secret-key cryptographic operations.

---

## Background

On all four SEC 2 prime-field Koblitz curves (`secp160k1`, `secp192k1`, `secp224k1`, `secp256k1`), dividing the published generator $G$ by $2$ in the prime-order subgroup ($H = [2^{-1} \bmod q]G$, so $[2]H = G$) yields $x$-coordinates sharing an identical 19-byte (152-bit) interior block $B$:

$$P(z) = D z^{42} + A z^{39} + B z + C, \qquad x(H) = P(16)$$

| Curve | $x(G/2)$ | $D$ | $A$ (12b) | Shared 152-bit block $B$ | $C$ (4b) | $\Phi_9(u)$ rem |
|---|---|---|---|---|---|---:|
| `secp160k1` | `0x48ce563f89a0ed9414f5aa28ad0d96d6795f9c62` | `0x0` | `0x004` | `0x8ce563f89a0ed9414f5aa28ad0d96d6795f9c6` | `0x2` | `0x21` |
| `secp192k1` | `0x554123b78ce563f89a0ed9414f5aa28ad0d96d6795f9c66` | `0x55412` | `0x3b7` | `0x8ce563f89a0ed9414f5aa28ad0d96d6795f9c6` | `0x6` | `0x1b` |
| `secp224k1` | `0x3b78ce563f89a0ed9414f5aa28ad0d96d6795f9c63` | `0x0` | `0x3b7` | `0x8ce563f89a0ed9414f5aa28ad0d96d6795f9c6` | `0x3` | `0x0` |
| `secp256k1` | `0x3b78ce563f89a0ed9414f5aa28ad0d96d6795f9c63` | `0x0` | `0x3b7` | `0x8ce563f89a0ed9414f5aa28ad0d96d6795f9c6` | `0x3` | `0x0` |

`curve-walk` tests whether analogous division-point structure ($H = G/N$, $H = G/(N\cdot b)$, or $H = G/2^N$) exists on the matched-size `r1` curves (`secp160r1`, `secp192r1`, `secp224r1`, `secp256r1`, `secp384r1`, `secp521r1`), including transformations involving each curve's verifiably-random constant $b$.

---

## Separating the Mathematical Claims

`walk.py` evaluates five distinct properties independently—establishing the first two (or hitting 16-bit $(A, C)$ framing) does **not** establish a common polynomial construction:

1. **Curve validity**: $p > 3$ is prime, $4a^3 + 27b^2 \not\equiv 0 \pmod p$, and $H = (x_H, y_H)$ is a finite point on $E: y^2 = x^3 + ax + b \pmod p$.
2. **Group & division validity**: $H \in \langle G \rangle$ ($[q]H = \mathcal{O}$), $\gcd(n, q) = 1$, and $[n]H = G$ **including the exact $y$-coordinate sign**.
3. **Digit-polynomial validity ($P(16)$)**: Separates 16-bit framing $(A=\text{0x3b7}, C=\text{0x3})$ from the 152-bit shared block $B$ and from post-hoc CRT integers:
   - $S_{\text{old}}$ (`S` in `k1.json`): CRT lift across $(p_{160k1}, p_{192k1}, p_{224k1}, p_{256k1}, 16^{42})$ pinned to $S_0 = \text{0x3b78ce563f89a0ed9414f5aa28ad0d96d6795f9c63} \pmod{16^{42}}$.
   - $S_{\text{new}} = S_{\text{old}} + 2 \prod p_{k1}$ (`S_new` in `r1.json`): preserves all four `k1` half-point projections while lifting to a valid curve point (`QR = True`) on all six `r1` curves, at the cost of altering $P(16)$'s low-168-bit coefficients ($A = \text{0x857}, C = \text{0x1}$).
4. **Binary cyclotomic remainder**: Computes $x(u) \bmod \Phi_9(u)$ where $\Phi_9(u) = u^6 + u^3 + 1 \in \mathbb{F}_2[u]$ as an observational field.
5. **Cross-curve common-construction audit**: Checks whether matched curves share a common 152-bit block $B$ at a uniform divisor (as `k1` does at $n=2$) rather than requiring individually fitted divisors $N_i$ with independent $B_i$.

---

## Empirical Findings on `r1` Curves

### 1. Distinct Prime Fields ($p_{k1} \neq p_{r1}$)
None of the matched-size `k1` and `r1` curves share the same prime field $\mathbb{F}_p$ (note `secp160k1` shares its prime with `secp160r2`, not `secp160r1`, and $p_{192r1} \equiv 2 \pmod 3$ would render $y^2 = x^3 + b$ supersingular). Furthermore, $x(G_{192k1}/2)$ and $x(G_{224k1}/2) = S_0$ are quadratic non-residues on `secp192r1` and `secp224r1`, so no scalar multiple or division of $G_{r1}$ can ever produce those $x$-coordinates.

### 2. First Framing Matches $(A = \text{0x3b7}, C = \text{0x3})$
Hitting the 16-bit $(A, C)$ framing occurs at the expected $\sim 2^{16} = 65{,}536$ random-hit rate, with independent, unshared 152-bit $B$ blocks on every curve:

| Curve | Sequential division $G/N$ | Power-of-two division $G/2^N$ | Shared 152-bit $B$? |
|---|---:|---:|---|
| `secp160r1` | Impossible in $[0, p)$ ($p < 2^{160}$; matches `160k1`'s $(A=\text{0x4}, C=\text{0x2})$ at $N=172$) | Impossible in $[0, p)$ | No |
| `secp192r1` | $N = 51{,}697$ (matches `192k1`'s $(A=\text{0x3b7}, C=\text{0x6})$ at $N = 60{,}833$) | $2^{258778}$ | No |
| `secp224r1` | $N = 42{,}453$ | $2^{69967}$ | No |
| `secp256r1` | $N = 107{,}393$ | $2^{9851}$ | No |
| `secp384r1` | $N = 41{,}262$ | $2^{14857}$ | No |
| `secp521r1` | $N = 41{,}931$ | $2^{72217}$ | No |

### 3. 45.32-Billion-Division Dual-Stream C++ Scan (`results/`)
Using the multi-threaded native scanner (`cpp/r1_div_scan.cpp`), we scanned **$N = 1 \dots 5{,}664{,}402{,}432$** simultaneously across both $H = G/N$ and $H = G/(N\cdot b)$ on `secp160r1`, `secp192r1`, `secp224r1`, and `secp256r1` (**45,315,219,456** verified point divisions over 22.6 hours):

- **0 exact matches** against $S_{\text{new}} \bmod p$, $S_0 \bmod p$, $x(G_{k1}/2)$, $B_{k1}$, $B_{S_{\text{new}}}$, or any of 14 modular/integer division-by-$b$ target $B$ constants ($(S_{\text{new}}\cdot b^{-1})\bmod p$, $(S_0\cdot b^{-1})\bmod p$, $(B_{k1}\cdot b^{-1})\bmod p$, $S_{\text{new}} \mathbin{//} b$, $(S_{\text{new}} \mathbin{//} b)\bmod p$, $S_{\text{old}} \mathbin{//} b$, $(S_{\text{old}} \mathbin{//} b)\bmod p$).
- **0 exact matches or cross-curve 152-bit $B$ collisions** across 8,388,608 indexed framing invariants for both raw $x(H)$ and field-divided $(x(H)\cdot b^{-1})\bmod p$.
- **0 hits** with $D = 0$ ($x < 2^{168}$) on `secp192r1`, `secp224r1`, or `secp256r1` (best minimum-$D$ records reached 17 leading zero bits across all three curves, matching uniform random expectation for $\sim 5.66\times 10^9 \approx 2^{32.4}$ trials with 16-bit $(A,C)$ filtering: $32.4 + 1 - 16 \approx 17.4$ bits).

Full telemetry and record events are archived in [`results/r1_dual_stream_5.66B_status.json`](results/r1_dual_stream_5.66B_status.json) and [`results/r1_dual_stream_5.66B_events.jsonl`](results/r1_dual_stream_5.66B_events.jsonl).

---

## Forward Generator Path (`generate.py`)

The walks above read a published generator backwards. `generate.py` runs the other direction: from a byte string that a reader can pin by digest to a complete prime-order parameter set, under a rule whose every criterion is fixed before the input is read.

```
c0 = N mod 2^32                 N = the big-endian integer of the octets
p  = 2^w - 2^32 - c             first c >= c0 that is prime, is 1 mod 21, and
                                admits some b <= 30 of prime order
a  = 0, b = the smallest such coefficient
H  = lift of x0 = N mod p by try-and-increment, even y
G  = 2H,  n = #E(F_p),  h = 1
```

No point counting is required. Because `a = 0` the curve has $j = 0$ and complex multiplication by $\mathbb{Q}(\sqrt{-3})$, so Cornacchia on $4p = L^2 + 27M^2$ gives the six sextic-twist traces in closed form and a few scalar multiplications identify which belongs to a given `b`. A four-width derivation runs in about a minute of pure Python.

### The rule reproduces SEC 2's published coefficients

`--sec2-coefficients` applies the smallest-prime-order rule to the four published `k1` fields:

| Curve | prime-order $b \le 30$ | smallest | published |
|---|---|---:|---:|
| `secp160k1` | 7, 12, 15, 19 | 7 | 7 |
| `secp192k1` | 3, 11, 14, 20, 24, 26 | 3 | 3 |
| `secp224k1` | 2, 5, 6, 15, 18 | 2 | 5 |
| `secp256k1` | 7, 12, 20, 23, 26 | 7 | 7 |

The single disagreement is the known isomorphism: on `secp224k1`, $5 \cdot 2^{-1}$ is a sixth power, so $y^2 = x^3 + 2$ and $y^2 = x^3 + 5$ are $\mathbb{F}_p$-isomorphic of identical prime order, and no distinct prime-order curve at $b = 2$ was passed over. In this family the prime is nearly forced by its Solinas shape, the coefficient is forced by the rule, and the order and cofactor follow—leaving the base point as the only parameter with real freedom in it, and the only one with no published derivation.

### Pinning the input (`epub_text.py`)

A derivation that pins its input by digest has to pin the exact octets it reduces, so container-to-text extraction belongs in the specification rather than in a reader's text editor. `epub_text.py` writes that step out: spine order from the OPF, head/script/style/title dropped, a new line at each block boundary, horizontal whitespace collapsed, then an explicit substitution table and NFKD down to ASCII, failing loudly rather than dropping anything.

The worked example's pinned artifact is republished here, so that the octets the derivation reduces are themselves content-addressed:

| Artifact | Octets | SHA-256 |
|---|---:|---|
| `samples/yellow-wallpaper-1952.txt` | 50,637 | `d366ed8be912dddf3e942d2b3db6e8e1c9f42a22b6b230dadfd913d32a17db75` |

It is the ASCII extraction of Project Gutenberg's EPUB of Charlotte Perkins Gilman's *The Yellow Wallpaper* ([etext 1952](https://www.gutenberg.org/ebooks/1952), container SHA-256 `8583beb8b65f32a4d1147a2ef2dc189507e9e4360be6f90616f98518b2a18148`), whole, Project Gutenberg licence header included: trimming front or back matter would mean choosing where to trim.

**Parameters produced this way are illustrative.** They carry no twist-security analysis and no review; never use them for keys. Discussion and a worked example: [Pinning a Generator to a Book](https://rickmark.me/blog/pinning-a-generator-to-a-book/).

---

## Usage

### Python CLI (`walk.py` — zero external dependencies, Python 3.9+)

```bash
# 1. Verify the four SEC 2 k1 half-point projections from k1.json
python3 walk.py k1.json

# 2. Audit k1 shared-B common construction and CRT distinction
python3 walk.py k1.json --mode requirements --direction div --criterion shared_b --limit 4 --audit-family

# 3. Sequential integer division G, G/2, G/3, ... on r1 curves until (A=0x3b7, C=0x3)
python3 walk.py r1.json --mode requirements --direction div --step-mode divisor --criterion framing --limit 110000 --audit-family

# 4. Fast batched power-of-two division G / 2^N across r1 curves up to 300,000 halvings
python3 walk.py r1.json --mode requirements --direction div --step-mode power --criterion framing --limit 300000 --audit-family

# 5. Run the unit test suite
python3 -m unittest -v

# 6. Check the smallest-prime-order rule against the published k1 coefficients
python3 generate.py --sec2-coefficients

# 7. Extract pinned ASCII octets from an EPUB, then derive four widths from them
python3 epub_text.py book.epub --out text.txt
python3 generate.py text.txt --width 160 --width 192 --width 224 --width 256

# 8. Any width the model can reach; 1024 takes about 75 seconds
python3 generate.py text.txt --width 1024
```

Order identification tests each of the six sextic-twist traces by annihilation,
so it costs one scalar multiplication per candidate per random point. Those
ladders run in Jacobian coordinates (`walk.mul_small_jac`), which keeps a
field inversion out of every group operation and is what makes a 1,024-bit
width finish in a minute rather than hours.

## FIPS 186-4 Domain Parameters From the Same Seed (`fips186.py`)

For comparison with the curve derivation, `fips186.py` implements the four
FIPS 186-4 appendix routines that bear on provenance: A.1.1.2 (generate the
probable primes `p` and `q`), A.1.1.3 (validate them), A.2.3 (verifiable
canonical generation of `g`) and A.2.4 (validate it). The seed is any file's
octets. FIPS bounds `seedlen` only from below (`seedlen >= N`), so the
50,637-octet extract in `samples/` is a permitted `domain_parameter_seed` —
and the hash compresses it to one digest immediately, so its size does no
work.

One deviation is declared in the module docstring because the standard leaves
it open: A.1.1.2 step 5 says that a composite `q` sends you back for a *new
random* seed, which a fixed published seed cannot do, so this implementation
increments the seed modulo `2^seedlen` and records how many increments were
needed. The recorded seed is therefore the incremented one, and A.1.1.3 cannot
tell that the publisher walked to it.

Results for the pinned artifact at L = 1024, N = 160 (both validate):

| hash | seed increments | counter | q |
| --- | ---: | ---: | --- |
| SHA-1 | 39 | 401 | `0x918c9fc275f48ac734b2d8f9189d85be0151c45d` |
| SHA-256 | 128 | 125 | `0x94e11dde8eaccb280a97b6a01d40090750c8aa17` |

1,024-bit finite-field DSA is deprecated (Logjam); these are illustrations,
never for keys.

```bash
python3 fips186.py samples/yellow-wallpaper-1952.txt --hash sha256
```

### Native Multi-Threaded C++17 Scanner (`cpp/r1_div_scan.cpp`)

Requires a C++17 compiler with 128-bit integer support (`clang++` or `g++` on 64-bit ARM64 / x86_64):

```bash
# Build and run startup self-tests + unit tests
make test

# Launch a multi-core dual-stream (G/N and G/(N*b)) scan with live JSON checkpoints
./cpp/r1_div_scan --out-dir . --threads 16
```

At startup, `r1_div_scan` verifies 13 exact 256-bit point-division and modular-division test vectors against OpenSSL/Python before scanning, and writes periodic progress to `r1_status.json` and record/match events to `r1_events.jsonl`.

---

## License

Released under the [MIT License](LICENSE).
