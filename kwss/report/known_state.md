# k-Wall–Sun–Sun Prime Hunt — Literature & Known-State Map (2026-11-22)

## Definition (pinned to sources)
k-Wall–Sun–Sun prime (OEIS A271782, Wikipedia "Wall–Sun–Sun prime", §Generalizations):
prime p with p² | F_k(π_k(p)), where F_k(n) = U_n(k,−1) is the Lucas sequence of the
first kind with (P,Q) = (k,−1), D = k²+4, and π_k(p) the Pisano period of F_k mod p.
For p ≠ 2, p ∤ D, equivalently p² | F_k(p − (D/p)) (Legendre symbol).
For p | D and p = 2, the reference PARI program (Alekseyev/Chen) uses n = p − kronecker(D,p)
with kronecker = 0 → n = p. Our engine implements exactly this convention.
Third equivalent form: V_p(k,−1) ≡ k (mod p²).

## Prior results (must not be re-claimed as new)
- A271782 (approved): smallest k-WSS for k=2..10: 13, 241, 2, 3, 191, 5, 2, 3, 2683.
- Mathar (2016): a(12)..a(16) = 2, 3, 3, 29, 2; a(18)..a(33) = 3, 11, 2, 23, 3, 3, 2, 5, 79, 3, 2, 7, 23, 3, 2, 239; a(36)..a(38) = 2, 7, 17; a(40), a(41) = 2, 3; a(43)..a(46) = 5, 2, 3, 41.
- Alekseyev (2016): a(17) = 1192625911, a(35) = 153794959, a(39) = 30132289567, a(47)..a(50) = 139703, 2, 3, 3. If they exist, a(11), a(34), a(42) > 10^12.
- Eric Chen (2019): table a(1..1024) "0 if unknown, searched up to 2^22" (a271782_1.txt);
  lists of ODD k-WSS primes ≤ 2^20 for k = 1..1024 (a271782.txt). Rules stated:
  a(n)=2 iff 4|n; a(n)=3 iff n ≡ 5,9,13,14,18,22,23,27,31 (mod 36).
- Pell–Wieferich (= 2-WSS, OEIS A238736): 13, 31, 1546463; no others below 10^9.
- Fibonacci WSS (k=1): none below 2^64 ≈ 1.8×10^19 (PrimeGrid, Dec 2022). Open problem.
- Near-WSS (k=1, A347565): |A|=1 cases 17, 251, 733, 1063, 123863, 1677209, ... (a dozen known).
- Falcon & Plaza (2009), k-Fibonacci mod m — general background.

## Open ground identified by this mission (2026-11-22)
1. Zeros of Chen's table (k ≤ 1024 not covered by Alekseyev's comments): searched only to 2^22.
   k = 55, 65, 129, 142, 146, 174, 177, 178, 179, 197, 205, 209, 215, 219, 227, 241, 267, 291,
   303, 305, 334, 353, 362, 390, 395, 399, 431, 467, 474, 523, 533, 555, 561, 579, 595, 619,
   642, 646, 665, 703, 713, 754, 803, 817, 834, 854, 863, 910, 921, 937, 942, 953, 962, 991, 1010
   (plus 11, 34, 42 known > 10^12 and 17, 35, 39 known from Alekseyev — validation targets).
2. Odd k-WSS lists for k ≤ 1024 published only ≤ 2^20; everything in (2^20, …] is unpublished.
3. k = 2 beyond 10^9 (range (10^9, 2^32] never published).
4. k > 1024 unsearched entirely.

## This mission's engine & validation
- Engine: src/kwss_search.c (segmented sieve + matrix binary exponentiation mod p²,
  overflow-safe u128 mulmod/addmod, independent U_iter cross-check per candidate,
  WARN canary for the law of appearance). Bound: p < 2^32.
- Validation: EXACT match on all 1023 rows of Chen's odd lists (k=2..1024, ≤ 2^20);
  p=2 rule 1023/1023; k=1 run finds 0 candidates (consistent with PrimeGrid 2^64);
  overflow region (3.5e9, 3.5e9+2000] cross-checked vs Python big-int: 89/89 exact.
- Cross-checked known values: 13/31/1546463 (k=2), 241 (k=3), 2/3 (k=4), 3/11 (k=5),
  191/643/134339 (k=6), 5 (k=7), 2 (k=8), 3 (k=9), 2683 (k=10), all A271782 entries.

## Structure theory established by this mission (see report §4)
- Theorem 1: 2 is k-WSS ⟺ 4 | k. (Explains FORMULA a(4n)=2.)
- Theorem 2: 3 is k-WSS ⟺ k ≡ 0, 4, 5 (mod 9). Corollary: a(k)=3 as smallest ⟺
  k mod 36 ∈ {5,9,13,14,18,22,23,27,31} — PROVES Eric Chen's empirical rule.
- Theorem 3: for fixed odd prime p, {k : p is k-WSS} is a union of residue classes mod p²;
  computed exactly: S_3 = {0,4,5}/9; S_5 = {0,7,18}/25; S_7 = {0,12,20,24,25,29,37}/49;
  S_11 = {0,5,18,19,24,43,78,97,102,103,116}/121; S_13 = {0,2,14,45,70,82,87,99,124,155,167}/169.
  All verified against Chen's lists: 1023/1023 for p=3,5,7.
- Lemma: k ≡ 0 (mod p²) ⟹ p is k-WSS (n = p−1 even, U_{p−1}(0,−1) = 0).
