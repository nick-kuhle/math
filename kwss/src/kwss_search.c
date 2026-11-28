/* k-Wall-Sun-Sun prime search engine (segmented, p < 2^32).
 * Definition (OEIS A271782, matching Alekseyev/Chen PARI): p is k-WSS iff
 *   p^2 | U_{p - kronecker(k^2+4, p)}(k,-1),  U_{n+1} = k*U_n + U_{n-1},
 *   with n = p when p | D (includes p=2, D always even).
 * U computed by 2x2 matrix binary exponentiation mod p^2 (u64 modulus, u128 muls),
 * cross-checked with independent pair-doubling for every candidate.
 *
 * usage: ./kwss_search <k> <lo> <hi> [near_thresh] [progress_step]
 *   searches odd primes p in (lo, hi]; CANDIDATE/NEAR/WARN lines on stdout;
 *   SUMMARY line at end. exit 0.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <math.h>
#include <time.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef int64_t i64;

static u64 mulmod(u64 a, u64 b, u64 m) {
    return (u64)(((u128)a * b) % m);   /* product < 2^128 always fits */
}
static u64 addmod(u64 x, u64 y, u64 m) {
    return (u64)(((u128)x + y) % m);   /* sum in 128 bits: never wraps */
}

static u64 U_mod(u64 k, u64 n, u64 m) {
    if (n == 0) return 0;
    u64 ra = 1 % m, rb = 0, rc = 0, rd = 1 % m;
    u64 ba = k % m, bb = 1 % m, bc = 1 % m, bd = 0;
    while (n > 0) {
        if (n & 1) {
            u64 na = addmod(mulmod(ra,ba,m), mulmod(rb,bc,m), m);
            u64 nb = addmod(mulmod(ra,bb,m), mulmod(rb,bd,m), m);
            u64 nc = addmod(mulmod(rc,ba,m), mulmod(rd,bc,m), m);
            u64 nd = addmod(mulmod(rc,bb,m), mulmod(rd,bd,m), m);
            ra = na; rb = nb; rc = nc; rd = nd;
        }
        u64 na = addmod(mulmod(ba,ba,m), mulmod(bb,bc,m), m);
        u64 nb = addmod(mulmod(ba,bb,m), mulmod(bb,bd,m), m);
        u64 nc = addmod(mulmod(bc,ba,m), mulmod(bd,bc,m), m);
        u64 nd = addmod(mulmod(bc,bb,m), mulmod(bd,bd,m), m);
        ba = na; bb = nb; bc = nc; bd = nd;
        n >>= 1;
    }
    return rb;
}

/* Independent implementation: pair doubling (U_c, U_{c+1}) for Q=-1.
 * U_{2c} = U_c*(2*U_{c+1} - k*U_c), U_{2c+1} = U_{c+1}^2 + U_c^2 */
static u64 U_iter(u64 k, u64 n, u64 m) {
    if (n == 0) return 0;
    u64 Uk = k % m;
    u64 Uc = 0, Uc1 = 1 % m;
    int first = 1;
    for (int i = 63; i >= 0; i--) {
        u64 bit = (n >> i) & 1;
        if (first && !bit) continue;
        first = 0;
        u64 t = mulmod(Uk, Uc, m);
        u64 s = (u64)((((u128)2 * Uc1 + m - t)) % m);
        u64 U2c  = mulmod(Uc, s, m);
        u64 U2c1 = addmod(mulmod(Uc1, Uc1, m), mulmod(Uc, Uc, m), m);
        if (bit == 0) { Uc = U2c; Uc1 = U2c1; }
        else {
            Uc  = U2c1;
            Uc1 = addmod(mulmod(Uk, U2c1, m), U2c, m);
        }
    }
    return Uc;
}

static int legendre_D(u64 D, u64 p) { /* p odd prime; 0 if p|D */
    u64 d = D % p;
    if (d == 0) return 0;
    u64 r = 1, b = d, e = (p-1)/2;
    while (e) {
        if (e & 1) r = (u64)((u128)r*b % p);
        b = (u64)((u128)b*b % p);
        e >>= 1;
    }
    return (r == 1) ? 1 : -1;
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "usage: %s <k> <lo> <hi> [near_thresh] [progress_step]\n", argv[0]);
        return 1;
    }
    u64 k = strtoull(argv[1], NULL, 10);
    u64 lo = strtoull(argv[2], NULL, 10);
    u64 hi = strtoull(argv[3], NULL, 10);
    i64 nearT = (argc > 4) ? strtoll(argv[4], NULL, 10) : 10;
    u64 prog  = (argc > 5) ? strtoull(argv[5], NULL, 10) : 0;
    u64 D = k*k + 4;
    if (hi > 4294967291ULL) { fprintf(stderr, "hi must be <= 4294967291 (u64 modulus limit)\n"); return 1; }

    /* p=2 special */
    if (lo < 2 && hi >= 2) {
        u64 v = U_mod(k, 2, 4);
        if (v == 0) printf("CANDIDATE k=%" PRIu64 " p=2 D=%" PRIu64 " eps=0 n=2 U_mod_4=0 CROSS=U_mod\n", k, D);
    }

    /* small primes up to sqrt(hi) */
    u64 r = (u64)sqrt((long double)hi) + 1;
    u64 *spr = malloc(sizeof(u64)*(r+2)); u64 nspr = 0;
    {
        unsigned char *sm = calloc(r+2, 1);
        for (u64 i = 2; i <= r; i++) {
            if (!sm[i]) {
                spr[nspr++] = i;
                if (i <= r/i) for (u64 j = i*i; j <= r; j += i) sm[j] = 1;
            }
        }
        free(sm);
    }

    clock_t t0 = clock();
    u64 ncand = 0, nnear = 0, warn = 0, ntested = 0;
    const u64 SEG = 1u << 20; /* 1M odd numbers per segment => ~8MB flag */
    u64 start = (lo < 2) ? 3 : (lo % 2 ? lo : lo+1);
    if (start < 3) start = 3;

    for (u64 seg_lo = start; seg_lo <= hi; seg_lo += 2*SEG) {
        u64 seg_hi = seg_lo + 2*SEG - 2; if (seg_hi > hi) seg_hi = hi;
        u64 n = (seg_hi - seg_lo)/2 + 1;
        unsigned char *bs = calloc(n, 1);
        for (u64 t = 0; t < nspr; t++) {
            u64 p = spr[t];
            if (p == 2) continue; /* odd-only sieve: even p would mis-mark */
            if (p*p > seg_hi) break;
            u64 st = ((seg_lo + p - 1)/p)*p;
            if (st < p*p) st = p*p;
            if (st % 2 == 0) st += p;
            for (u64 x = st; x <= seg_hi; x += 2*p) bs[(x-seg_lo)/2] = 1;
        }
        for (u64 i = 0; i < n; i++) {
            if (bs[i]) continue;
            u64 p = seg_lo + 2*i;
            if (p <= lo || p > hi) continue;
            ntested++;
            int eps = legendre_D(D, p);
            u64 nn = (eps == 0) ? p : (u64)((i64)p - eps);
            u64 m = p*p;
            u64 v = U_mod(k, nn, m);
            if (v % p != 0) {
                printf("WARN k=%" PRIu64 " p=%" PRIu64 " eps=%d v%%p=%" PRIu64 "\n", k, p, eps, v % p);
                warn++;
            } else if (v == 0) {
                u64 v2 = U_iter(k, nn, m);
                printf("CANDIDATE k=%" PRIu64 " p=%" PRIu64 " D=%" PRIu64 " eps=%d n=%" PRIu64 " U=0 CROSS=%s\n",
                       k, p, D, eps, nn, (v2 == 0 ? "U_iter-ok" : "U_iter-FAIL"));
                fflush(stdout);
                ncand++;
            } else {
                u64 A = v / p;
                u64 sA = (A <= p - A) ? A : p - A;
                if ((i64)sA <= nearT) {
                    printf("NEAR k=%" PRIu64 " p=%" PRIu64 " A=%" PRIu64 " signedA=%s%" PRIu64 "\n",
                           k, p, A, (A <= p-A ? "" : "-"), sA);
                    fflush(stdout);
                    nnear++;
                }
            }
            if (prog && ntested % prog == 0) {
                double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
                fprintf(stderr, "progress k=%" PRIu64 ": %" PRIu64 " primes, %.1f cpu-s\n", k, ntested, el);
            }
        }
        free(bs);
        if (seg_hi == hi) break;
    }
    double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
    printf("SUMMARY k=%" PRIu64 " range=(%" PRIu64 ",%" PRIu64 "] tested=%" PRIu64
           " candidates=%" PRIu64 " near=%" PRIu64 " warn=%" PRIu64 " cpu_s=%.2f\n",
           k, lo, hi, ntested, ncand, nnear, warn, el);
    free(spr);
    return 0;
}
