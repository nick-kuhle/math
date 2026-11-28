# Known state — sums of three cubes x³+y³+z³ = k (as of 2026-11-27)

## The problem
Mordell (1953/54): does x³+y³+z³ = k have integer solutions for each k ≢ ±4 (mod 9)?
Cubes are {0,±1} mod 9, so k ≡ ±4 (mod 9) is impossible; all other k are open in principle.

## Open k ≤ 1000 (7 values)
114, 390, 627, 633, 732, 921, 975 — all ≡ 3 or 6 (mod 9).
(k=375 additionally has no KNOWN primitive solution, but is not in the "open" lists.)

## ρ_sol table (Booker–Sutherland, PNAS 2021, Table 1) — OUR TARGET PRIORITY
E[#solutions with height ≤ B] = ρ_sol(k)·ln B (Heath-Brown conjecture).

| k  | ρ_sol     | e(10^15) | n(10^15) | status |
|----|-----------|----------|----------|--------|
| 627| 0.129565  | 4.475    | 0        | OPEN — highest density, most overdue (Poisson P(0)≈1.1%) |
| 633| 0.079660  | 2.751    | 0        | OPEN — 2nd |
| 732| 0.063137  | 2.181    | 0        | OPEN — 3rd |
| 114| 0.058459  | 2.019    | 0        | OPEN — 4th; COMPETITION (see below) |
| 921| 0.044142  | 1.525    | 0        | OPEN |
| 975| 0.038722  | 1.337    | 0        | OPEN |
| 390| 0.032935  | 1.138    | 0        | OPEN — lowest density |

Strategy: k=627 first (2.2× k=114's odds per point), then 633, 732. 114 is contested.

## Published deep-search solutions (kernel regression targets — all verified exactly)
| k | (x, y, z) | max | coord | d=|x+y| | R=z/d |
|---|---|---|---|---|
| 3 | (569936821221962380720, −569936821113563493509, −472715493453327032) | 5.7e20 | 1.084e11 | 4.36e6 |
| 33 | (8866128975287528, −8778405442862239, −2736111468807040) | 8.9e15 | 8.772e13 | 31.2 |
| 42 | (−80538738812075974, 80435758145817515, 12602123297335631) | 8.1e16 | 1.030e14 | 122.4 |
| 165 | (−385495523231271884, 383344975542639445, 98422560467622814) | 3.85e17 | 2.151e15 | 45.8 |
| 579 | (143075750505019222645, −143070303858622169975, −6941531883806363291) | 1.43e20 | 5.447e15 | 1274.5 |
| 795 | (−14219049725358227, 14197965759741571, 2337348783323923) | 1.4e16 | 2.108e13 | 110.9 |
| 906 | (−74924259395610397, 72054089679353378, 35961979615356503) | 7.5e16 | 2.870e15 | 12.5 |

(165 and 906 from Booker–Sutherland round 1; 579 from round 3. NOTE: PDF text extraction
flattens superscripts — 579's x is 143075750505019222645, NOT ...6453.)

## Method (Booker–Sutherland "On a question of Mordell", PNAS 118 (2021) e202222377118)
Fold: s = x+y, v = x−y → v² = (4(k−z³) − s³)/(3s), x,y = (s±v)/2.
d = |s|, sign(s) = sign(k−z³); normalise z = min |coordinate|; R = z/d > 1/α, α = 2^(1/3)−1 = 0.2599…
Height relation: H = max(|x|,|y|) ≈ d·R^(3/2)/√3.
Acceptance: 3s | (4t−s³) [t = k−z³]; v² = (4t−s³)/(3s) ≥ 0 exact square; s ≡ v (mod 2);
independent re-verification x³+y³+z³ = k in exact arithmetic. No floats in the verdict path.
Sieve: z³ ≡ k (mod d′), d′ = d/gcd(d,4); cube roots via AMM + Hensel + CRT; mod-243 wheel;
15 small-prime QR bitmaps (5..61); survivors → u256 isqrt. Measured rejection 1:5e5.
Cost: per-d setup (segmented factorisation to √d_max + cube roots) dominates;
runtime ∝ ρ_ap·dmax at fixed R (their Remark 2.2). Optimum R ≈ 64 for dmax ≥ 2^50 (their Table 3).
Hit density per (d,z) point: P ≈ √(3d)/(4z^(3/2)) = √3/(4R^(3/2)d) → E over [d0,d1]×[R1,R2]
≈ (√3/2)(R1^(−1/2) − R2^(−1/2))·ln(d1/d0)·(k-factor). Low R, big d = best per point.

## Coverage map (all k ≤ 1000) — from DESIGN.md survey (2026-11-23) + BS paper
- C1: z ≤ 1e17, ALL d — BS round 1 (Charity Engine, exhaustive for all 11 then-open k).
- C2: z ≤ 1e19, d ≤ 1.8519e17 (= zmax/54) — BS round 3 (partial; found 579; covered all 8 then-open k).
- C3: d ≤ 100 unconditional, d ≤ 20000 under GRH — BS Remark 3.8 (3-isogeny descent, k=114).
- C4: d ∈ (1.8519e17, 1.4815e18], R ∈ [3.85, 4096] — "Math Gambling" volunteer campaign
  2025–26: SPARSE sampling (~7.7e5 tasks of a ~1e12 task space), targets 114 + 6 other open k.
  Convention: treat as claimed.
- C5: max ≤ 1e15 — Huisman/Elsenhans-Jahnel (subsumed).
- Huisman 2016: max ≤ 1e15; Elsenhans–Jahnel 2009 (LLL): max ≤ 1e14; Booker 2019: min ≤ 1e16.

## Virgin regions (contiguous scans)
- V1: d > 1.4815e18, R ∈ [3.4, 64]  — H ≥ 5.4e18. Best per-point density (P ≈ 4.7e-20 at corner).
  ★ OUR REGION for k ∈ {627, 633, 732, 921, 975, 390}: uncontested (k114 project works V1 for k=114 only).
- V2: d ≤ 1.8519e17, z > 1e19 (R > 54) — lower per-point density, huge point counts.
- V3: R > 4096 inside C4 shells — thin, expensive.
- V4: d > 1.4815e18, R > 64 — thin bands.
- Round-3 gap note: z ≤ 1e19, d ∈ (1.8519e17, αz] untouched by C2; C4 samples part of it (treat claimed).

## Competition
- baiweichihu/three-cubes-k114 (GitHub, Nov 2026): Rust kernel, contiguous scans of V1 for k=114
  (default d ∈ [1.4815e18, 2e18), R ≤ 64). "Finding 114 is not the success criterion."
  Their engine: u256, mod-243 wheel, 15 QR bitmaps, AMM/Hensel/CRT cube roots, resumable manifests.
  Their measured throughput: 2.8e6 d/s at d~1e12, 3.8e5 d/s at d~1.5e18 (8 threads).
  Their odds estimate: ~3.4e-7/year/laptop at target scale. Honesty: region choice ≠ odds.
- Math Gambling console (../k=114): sparse volunteer sampling of C4.
- NOBODY is running contiguous scans of V1 for k ∈ {627, 633, 732, 921, 975, 390}. ← OURS.

## Odds (honest)
E ≈ c(k)·ln(d1/d0) with c(627) ≈ 2.2×c(114). Sandbox (2 cores) ≈ 1e5 d/s at target scale →
Δd ≈ 3e12/year → E(627, one year) ≈ 2e-7. It is a lottery ticket per unit compute.
Deliverables that stand regardless: validated engine, certified coverage manifests
(non-overlapping with all published/claimed regions), bound-extension report, staged scaling.

## Our hardware (current sandbox)
2 cores, 1 GB RAM, gcc 14.2, Python 3.13. Base sieve primes to √(2.6e18) = 1.61e9 → ~100 MB odd-bitset
(need to fit in 1 GB — fine). u256 hand-rolled; no GMP in hot path.

## References (workspace)
- references/booker_sutherland_mordell.pdf + .txt — BS paper (method, Table 1, Table 2, solutions).
- coverage/method synthesis from baiweichihu/three-cubes-k114 docs/DESIGN.md (fetched 2026-11-27).
- MIT slides: math.mit.edu/~drew/ANTSXIV/BookerSlides.pdf (25× optimisations, O(B^{1+ε}) divisor method).
