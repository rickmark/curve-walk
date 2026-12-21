# Replaying the 1,024-bit construction

The input in `paper_1024.json` transcribes the proposed curve's order and two
point pairs from the [working paper](https://rickmark.me/research/unified-1024-bit-koblitz-construction/).
The four standardized generators and six r1 parameters come from the existing
`k1.json` and `r1.json`. The checker imports no arithmetic from `walk.py`.

Run `make verify-paper` from the repository root. It requires Python 3.9+ and
PARI/GP 2.17+ (`gp` on `PATH`). This command:

1. Verifies the committed PARI ECPP certificates' subjects and validity for
   `p = 2^1024 - 2^32 - 729761` and the transcribed `n`.
2. Computes `#E_7(F_p)` and `#E_3(F_p)` using PARI `ellcard` and checks both
   equal the certified prime `n`.
3. Independently halves all four SEC 2 k1 generators, reconstructs the
   low-168-bit-pinned CRT lift, and verifies the proposed `S_star` and its
   binary `Phi_9` remainder.
4. Replays the stated five-NIST-curve selection rule and checks that its
   first qualifying nonnegative lift is `k = 11316`.
5. Checks both proposed 1,024-bit `H` and `G` pairs on their curves, including
   even `y(H)`, `2H = G`, and `nH = O`.
6. Checks that `S_star` lifts to a nonzero point annihilated by the published
   group order on each of the six r1 curves, and checks the exact identity in
   equation (13).

The ECPP certificates were generated with PARI/GP 2.17.3 on 2026-12-21 using
`primecert(p, 0)` and `primecert(n, 0)` and then checked with
`primecertisvalid`. FactorDB listed [the field modulus](https://factordb.com/api?id=1100000016600703251)
and [the group order](https://factordb.com/api?id=1100000016600706019)
as `PRP` when fetched that day. The committed certificates supply the stronger
primality evidence used here. To regenerate either certificate in PARI, use
`primecert(value, 0)`; `verify_1024.py` checks the committed certificates
without repeating that generation step.

These checks establish mathematical consistency of the stated parameters.
The CRT lift is computed from the observed SEC 2 generators. A valid r1 point
has an unspecified discrete logarithm relative to each published generator.
The checks do not establish historical provenance, a TRNG source, an ITAR
escrow mechanism, or the absence of an ECDLP weakness. Equation (13) is an
integer identity; its 13 signed 32-bit coefficients do not compress the
366-bit quotient or certify a lattice-security bound.
