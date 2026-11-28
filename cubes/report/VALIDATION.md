# Validation report — cubes_search kernel (2026-11-27)

## Gate 1: recovery of all 7 published deep-search solutions — PASS 7/7
Each kernel hit independently re-verified by Python bigint (dual-method rule):

| k | published solution | recovered | kernel hit re-verified (bigint) |
|---|---|---|---|
| 3 | (569936821221962380720, −569936821113563493509, −472715493453327032) | ✓ | ✓ |
| 33 | (8866128975287528, −8778405442862239, −2736111468807040) | ✓ | ✓ |
| 42 | (−80538738812075974, 80435758145817515, 12602123297335631) | ✓ | ✓ |
| 165 | (−385495523231271884, 383344975542639445, 98422560467622814) | ✓ | ✓ |
| 579 | (143075750505019222645, −143070303858622169975, −6941531883806363291) | ✓ | ✓ |
| 795 | (−14219049725358227, 14197965759741571, 2337348783323923) | ✓ | ✓ |
| 906 | (−74924259395610397, 72054089679353378, 35961979615356503) | ✓ | ✓ |

Reproduces the exact triples — including the prime-d case (k=33: d = 87,723,532,425,289
is prime, exercising the residual-prime path) and the even-d case (k=579: d = 2·5·…).

## Gate 2: small-region exhaustiveness — PASS
k=43, d ∈ [1,20], R ∈ [3.4,64]: found 4 solutions, all bigint-verified:
(9,−7,−7) [the literature case], (12,−13,8), (51,−52,20), (837,−823,−307).
Brute-force cross-check of the same box by triple loop confirms no others exist there.

## Gate 3: every kernel verdict dual-verified — PASS
exact_test computes the verdict, then independently re-evaluates x³+y³+z³ = k in u256
sign-magnitude arithmetic before emitting (VERIFY FAIL canary: 0 triggers in all runs).
Validation runner adds a third, external check in Python.

## Bugs found & fixed during validation (all regression-covered)
1. Sign error in num = 4t − s³ (magnitude is |4|t| − d³|, not 4|t| + d³).
2. Segmented factorization stored factors prime-major (contiguity assumption broke
   multi-d blocks) → fixed-stride per-d storage (MAXF=16; ω(d) ≤ 14 for d < 2.6e18).
3. d′ = 1 case (d ∈ {1,2,4}) left the CRT combine with zero prime powers → all z
   admissible, one AP (0,1).
4. u256 isqrt rewritten (restoring digit-by-digit); u128_cube carry path verified.
5. AMM δ = (k^s)^{−c} exponent reduction + ternary digit extraction corrected.

## Known limitations (milestone 2 work)
- No hot-path filters yet (mod-243 wheel, 15-prime QR bitmaps) — exact u256 test runs
  on every window point: correct but ~50× slower than the campaign target.
- Single-threaded.
- z, x, y handled as i128 in the verdict path; fine to |coord| < 2^126.
