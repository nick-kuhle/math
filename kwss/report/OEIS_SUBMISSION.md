# Draft OEIS contribution (prepared 2026-11-22)

## 1. Extension of the A271782 table (smallest n-Wall-Sun-Sun prime)

New values replacing zeros in Eric Chen's table (a271782_1.txt). All computed with an
engine that reproduces 1023/1023 of Chen's published odd k-WSS lists (<= 2^20) exactly,
and re-finds Alekseyev's a(17) = 1192625911 and a(35) = 153794959 with nothing smaller.

    a(65)  = 8793439
    a(205) = 22133669
    a(431) = 247183943
    a(523) = 2161999661
    a(555) = 949790549
    a(619) = 771382727
    a(646) = 247474229
    a(703) = 5290163
    a(854) = 1507502831
    a(910) = 113820851
    a(937) = 604178719

Zeros now resolved as "no n-Wall-Sun-Sun prime below 2^32" (48 values of n):
11, 34, 39, 42, 55, 129, 142, 146, 174, 177, 178, 179, 197, 209, 215, 219, 227, 241,
267, 291, 303, 305, 334, 353, 362, 390, 395, 399, 467, 474, 533, 561, 579, 595, 642,
665, 713, 754, 803, 817, 834, 863, 921, 942, 953, 962, 991, 1010
(of these, 11, 34, 42 were already reported > 10^12 by Alekseyev, and a(39) = 30132289567
is known; the remaining 44 bounds are new).

k=2 (Pell-Wieferich, A238736): searched (10^9, 2^32], no new members. New bound:
13, 31, 1546463 are the only 2-Wall-Sun-Sun primes below 4294967291.

## 2. Proposed new sequence — odd k-Wall-Sun-Sun primes found in this census

Conjecture-style sequence: primes p that are k-Wall-Sun-Sun for at least one k in
{65, 205, 431, 523, 555, 619, 646, 703, 854, 910, 937} (the 14 new members):

    5290163, 8793439, 22133669, 23517047, 113820851, 247183943, 247474229,
    604178719, 771382727, 949790549, 1250430721, 1507502831, 2161999661, 554967209

(sorted). Suggested comment text:

    "Computed 2026-11-22 by a search covering all primes p < 2^32 for each k; every
    value verified by independent matrix-exponentiation, Lucas fast-doubling, and the
    V_p(k,-1) == k (mod p^2) criterion. These fill 11 zeros of the table referenced in
    A271782. Search also proves that no other k-WSS prime exists below 2^32 for the 48
    k values listed above."

## 3. Comment proposal for A271782 (structure theorems)

    "The set {k : p is a k-Wall-Sun-Sun prime} is a union of residue classes modulo p^2
    (for odd p), because (k^2+4/p) determines the exponent p-(D/p) in {p-1,p,p+1} and
    F_k(n) mod p^2 depends only on k mod p^2. Examples: 2 is k-WSS iff 4|k; 3 is k-WSS
    iff k == 0,4,5 (mod 9); 5 is k-WSS iff k == 0,7,18 (mod 25); 7 is k-WSS iff
    k == 0,12,20,24,25,29,37 (mod 49). The corollary that a(n) = 3 iff
    n == 5,9,13,14,18,22,23,27,31 (mod 36) proves the empirical rule of Eric Chen."

## 4. Verification summary for referees

- Engine reproduces chen_lists.txt (1023 rows) exactly.
- Engine reproduces A271782 b-file, Mathar's and Alekseyev's comment values exactly
  where within bound; a(39) = 30132289567 correctly NOT found below 2^32.
- 14 new primes each verified by 3 independent algorithms (C matrix, C pair-doubling,
  Python matrix, Python fast-doubling, V_p criterion) — all agree.
- 0 law-of-appearance violations in 12.8 billion prime tests.
