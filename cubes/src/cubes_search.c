/* cubes_search.c — search kernel for x^3 + y^3 + z^3 = k (Booker–Sutherland fold).
 *
 * Parametrization: s = x + y, v = x - y  =>  v^2 = (4(k - z^3) - s^3) / (3s).
 * d = |s|, sign(s) = sign(k - z^3).  Normal scan: z is the min |coordinate|,
 * R = |z| / d in [rlo, rhi] with R > 1/alpha, alpha = 2^(1/3) - 1.
 *
 * Per d: factor d (segmented), solve z^3 = k (mod d'), d' = d/gcd(d,4),
 * as a union of arithmetic progressions z = a + m*q (m | d'); walk q over the
 * |z| window; exact test 3s | (4t - s^3), v^2 = quotient a perfect square,
 * s = v (mod 2); independent exact re-verification.  Integer arithmetic only.
 *
 * Milestone 1 (this file): correctness-first kernel + manifests.  No floats in
 * the verdict path.  Filters (243-wheel, QR bitmaps) come in milestone 2.
 *
 * Usage:
 *   cubes_search --k K --dlo A --dhi B --rlo R1 --rhi R2 [--block N]
 *                [--threads T] [--outdir DIR] [--tag NAME]
 *
 * Output: outdir/hits.jsonl, outdir/progress.log, outdir/manifest.json.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <inttypes.h>
#include <math.h>
#include <time.h>
#include <unistd.h>
#include <pthread.h>

typedef unsigned __int128 u128;
typedef __int128 i128;
typedef uint64_t u64;
typedef int64_t  i64;
typedef uint32_t u32;

/* ---------------- u256 (sign-magnitude helpers where needed) ---------------- */
typedef struct { u64 w[4]; } u256;   /* little-endian limbs: w[0] + w[1]2^64 + ... */

static u256 u256_from_u64(u64 x){ u256 r = {{x,0,0,0}}; return r; }
static int  u256_is_zero(u256 a){ return !(a.w[0]|a.w[1]|a.w[2]|a.w[3]); }
static int  u256_cmp(u256 a, u256 b){
    for (int i = 3; i >= 0; i--) { if (a.w[i] < b.w[i]) return -1; if (a.w[i] > b.w[i]) return 1; }
    return 0;
}
static u256 u256_add(u256 a, u256 b){
    u256 r; u64 carry = 0;
    for (int i = 0; i < 4; i++) {
        u128 s = (u128)a.w[i] + b.w[i] + carry;
        r.w[i] = (u64)s; carry = (u64)(s >> 64);
    }
    return r;
}
static u256 u256_sub(u256 a, u256 b){ /* assumes a >= b */
    u256 r; u64 borrow = 0;
    for (int i = 0; i < 4; i++) {
        u128 d = (u128)a.w[i] - b.w[i] - borrow;
        r.w[i] = (u64)d; borrow = (d >> 64) ? 1 : 0;
    }
    return r;
}
static u256 u256_mul_u64(u256 a, u64 m){
    u256 r; u64 carry = 0;
    for (int i = 0; i < 4; i++) {
        u128 p = (u128)a.w[i] * m + carry;
        r.w[i] = (u64)p; carry = (u64)(p >> 64);
    }
    return r;
}
static u256 u256_shl(u256 a, int n){ /* n < 64 */
    u256 r; u64 carry = 0;
    for (int i = 0; i < 4; i++) { r.w[i] = (a.w[i] << n) | carry; carry = (n ? (a.w[i] >> (64 - n)) : 0); }
    return r;
}
/* q = a / m, rem returned in *rem; m != 0 */
static u256 u256_div_u64(u256 a, u64 m, u64 *rem){
    u256 q; u128 r = 0;
    for (int i = 3; i >= 0; i--) {
        u128 cur = (r << 64) | a.w[i];
        q.w[i] = (u64)(cur / m);
        r = cur % m;
    }
    *rem = (u64)r;
    return q;
}
/* floor(sqrt(a)) for a < 2^256, result < 2^128 — restoring digit-by-digit */
static u256 u256_shr1(u256 a){
    u256 r;
    r.w[0] = (a.w[0] >> 1) | (a.w[1] << 63);
    r.w[1] = (a.w[1] >> 1) | (a.w[2] << 63);
    r.w[2] = (a.w[2] >> 1) | (a.w[3] << 63);
    r.w[3] = a.w[3] >> 1;
    return r;
}
static u128 u256_isqrt(u256 x){
    u256 rem = u256_from_u64(0), root = u256_from_u64(0);
    /* leading zero bit-pairs are exact no-ops in the recurrence -- skip them:
     * shift x so its top significant bit sits at position 2*iters-1..2*iters-2,
     * run only the significant iterations, result needs NO rescaling. */
    int bitlen = 0;
    for (int i = 3; i >= 0; i--) if (x.w[i]) { bitlen = i*64 + 64 - __builtin_clzll(x.w[i]); break; }
    if (bitlen == 0) return 0;
    int iters = (bitlen + 1) / 2;      /* significant bit-pairs */
    if (iters > 128) iters = 128;
    int skip = 128 - iters;
    while (skip >= 32) { x = u256_shl(x, 62); skip -= 31; }
    if (skip > 0) x = u256_shl(x, 2 * skip);
    for (int i = 0; i < iters; i++) {
        root = u256_shl(root, 1);
        u64 top2 = x.w[3] >> 62;
        x = u256_shl(x, 2);
        rem = u256_shl(rem, 2);
        rem.w[0] |= top2;
        if (u256_cmp(root, rem) < 0) {
            rem = u256_sub(rem, root);
            rem = u256_sub(rem, u256_from_u64(1));
            root = u256_add(root, u256_from_u64(2));
        }
    }
    u256 r = u256_shr1(root);
    return (u128)r.w[0] | ((u128)r.w[1] << 64);
}
/* u128 helpers */
static u128 u128_mul64(u64 a, u64 b){ return (u128)a * b; }
static u64  u128_low(u128 x){ return (u64)x; }
static u64  u128_high(u128 x){ return (u64)(x >> 64); }
/* cube of u128 value a (< 2^70 in practice) as u256 */
static u256 u128_cube(u128 a){
    u256 sq;
    u64 a0 = u128_low(a), a1 = u128_high(a);
    /* a^2 */
    u128 p00 = u128_mul64(a0, a0);
    u128 p01 = u128_mul64(a0, a1);
    u128 p11 = u128_mul64(a1, a1);
    u64 s0 = u128_low(p00);
    u128 mid = (u128)u128_high(p00) + u128_low(p01) + u128_low(p01);
    u128 hi  = (u128)p11 + u128_high(p01) + u128_high(p01) + (mid >> 64);
    sq.w[0] = s0; sq.w[1] = u128_low(mid); sq.w[2] = u128_low(hi); sq.w[3] = u128_high(hi);
    /* a^3 = a^2 * a */
    u256 r; u64 carry = 0;
    u64 b[2] = { a0, a1 };
    u64 out[4] = {0,0,0,0};
    for (int i = 0; i < 2; i++) {
        carry = 0;
        for (int j = 0; j < 4; j++) {
            u128 p = (u128)sq.w[j] * b[i] + out[i+j] + carry;
            out[i+j] = (u64)p; carry = (u64)(p >> 64);
        }
        if (i + 4 < 4) out[i+4] = carry;
    }
    r.w[0]=out[0]; r.w[1]=out[1]; r.w[2]=out[2]; r.w[3]=out[3];
    return r;
}

/* ---------------- modular arithmetic ---------------- */
static u64 mulmod64(u64 a, u64 b, u64 m){ return (u64)((u128)a * b % m); }
static u64 addmod64(u64 a, u64 b, u64 m){ u64 r = a + b; return (r >= m || r < a) ? r - m : r; }
static u64 powmod64(u64 a, u64 e, u64 m){
    u64 r = 1; a %= m;
    while (e) { if (e & 1) r = mulmod64(r, a, m); a = mulmod64(a, a, m); e >>= 1; }
    return r;
}
static u64 invmod64(u64 a, u64 m){ /* gcd(a,m)=1 */
    i64 t = 0, nt = 1, r = (i64)m, nr = (i64)(a % m);
    while (nr) { i64 q = r / nr; i64 tmp = nt; nt = t - q * nt; t = tmp; tmp = nr; nr = r - q * nr; r = tmp; }
    if (r > 1) return 0;
    if (t < 0) t += m;
    return (u64)t;
}

/* ---------------- base sieve + segmented factorisation ---------------- */
typedef struct { u64 *bits; u64 lim; u64 nprimes; u32 *primes; } base_sieve_t;

static base_sieve_t *base_sieve_build(u64 lim){
    base_sieve_t *S = calloc(1, sizeof *S);
    S->lim = lim;
    u64 nbits = lim / 2 + 1;                 /* odd-only: bit i <-> 2i+1 */
    S->bits = calloc((nbits + 63) / 64, 8);
    for (u64 i = 1; 2*i+1 <= lim; i++) {
        if ((S->bits[i>>6] >> (i&63)) & 1) continue;
        u64 p = 2*i+1;
        if (p > lim / p) continue;
        for (u64 j = p*p; j <= lim; j += 2*p) { u64 k = j/2; S->bits[k>>6] |= 1ull << (k&63); }
    }
    u64 cap = lim / 10 + 100;
    S->primes = malloc(cap * 4);
    S->nprimes = 0;
    if (lim >= 2) S->primes[S->nprimes++] = 2;
    for (u64 i = 1; 2*i+1 <= lim; i++)
        if (!((S->bits[i>>6] >> (i&63)) & 1))
            S->primes[S->nprimes++] = (u32)(2*i+1);
    return S;
}

/* factor every d in [lo, hi]; store factor lists per d.
 * fac_off[d-lo] indexes into fac_p/fac_e; fac_cnt[d-lo] factors. */
#define MAXF 16   /* max distinct (p,e) pairs per d: omega(d) <= 14 for d < 2.6e18 */
typedef struct {
    u32 *fac_p; u32 *fac_e; u32 *fac_cnt; u64 *resid; u32 *resid_e;
    u64 nd;
} block_facts_t;

static block_facts_t *factor_block(base_sieve_t *S, u64 lo, u64 hi, u64 *scratch){
    u64 nd = hi - lo + 1;
    block_facts_t *B = calloc(1, sizeof *B);
    B->nd = nd;
    B->fac_cnt = calloc(nd, 4);
    B->resid   = calloc(nd, 8);
    B->resid_e = calloc(nd, 4);
    B->fac_p = calloc(nd * MAXF, 4);
    B->fac_e = calloc(nd * MAXF, 4);
    for (u64 i = 0; i < nd; i++) scratch[i] = lo + i;
    for (u64 pi = 0; pi < S->nprimes; pi++) {
        u64 p = S->primes[pi];
        if (p * p > hi) break;
        u64 first = (lo + p - 1) / p * p;
        for (u64 m2 = first; m2 <= hi; m2 += p) {
            u64 i = m2 - lo;
            u32 e = 0;
            while (scratch[i] % p == 0) { scratch[i] /= p; e++; }
            if (e && B->fac_cnt[i] < MAXF) {
                u64 slot = i * MAXF + B->fac_cnt[i];
                B->fac_p[slot] = (u32)p; B->fac_e[slot] = e;
                B->fac_cnt[i]++;
            }
        }
    }
    for (u64 i = 0; i < nd; i++) { B->resid[i] = scratch[i]; B->resid_e[i] = scratch[i] > 1; }
    return B;
}

/* ---------------- cube roots z^3 = k (mod p^e) ---------------- */
/* returns number of solution classes written to (a[], m[]) with z = a + m*q,
 * each 0 <= a < m, m | p^e.  cap = max entries. */
static int cbrt_prime_power(u64 p, u32 e, u64 k, u64 *a, u64 *m, int cap);

/* root of z^3 = kk (mod p^e), p odd, p not dividing kk; p % 3 == 2: unique root */
static u64 cbrt_unit_bijective(u64 p, u32 e, u64 kk){
    u64 pe = 1; for (u32 i = 0; i < e; i++) pe *= p;
    u64 phi = pe / p * (p - 1);
    u64 u = invmod64(3 % phi, phi);           /* 3u = 1 mod phi */
    return powmod64(kk % pe, u, pe);
}
/* AMM cube root mod p (p % 3 == 1), returns 0 if none.  roots r, r*w, r*w^2 out. */
static u64 cbrt_amm(u64 p, u64 kk, u64 *roots3){
    u64 pm1 = p - 1, t = 0, s = pm1;
    while (s % 3 == 0) { s /= 3; t++; }
    /* kk must be a cubic residue */
    if (powmod64(kk, pm1 / 3, p) != 1) return 0;
    u64 u = invmod64(3 % s, s);              /* 3u = 1 mod s */
    u64 b = powmod64(kk, u, p);              /* b^3 = kk * (kk^s)^c */
    u64 c = (3 * u - 1) / s;
    u64 cmod = (u64)((u128)c % (p - 1));
    u64 negc = (p - 1 - cmod) % (p - 1);
    u64 delta = powmod64(powmod64(kk, s, p), negc, p);   /* (kk^s)^(-c) */
    /* delta = (kk^s)^(-c): now solve y^3 = delta in <eta> of order 3^t */
    /* find eta = h^s of order 3^t */
    u64 eta = 0, omega = 0;
    for (u64 h = 2; h < p; h++) {
        u64 cand = powmod64(h, s, p);
        if (powmod64(cand, pm1 / 3, p) != 1) { eta = cand; break; }
    }
    if (!eta) return 0;
    omega = powmod64(eta, 1, p);
    for (u64 i = 1; i < t; i++) omega = powmod64(omega, 3, p);   /* eta^(3^(t-1)) */
    /* ternary digit extraction of e with delta = eta^e */
    u64 e_val = 0, dc = delta, weight = 1;
    for (u32 i = 0; i < t; i++) {
        u64 exp = 1; for (u32 j = 0; j < t - 1 - i; j++) exp *= 3;
        u64 h = powmod64(dc, exp, p);
        u64 ei = 0; u64 w = 1;
        for (ei = 0; ei < 3; ei++) { if (w == h) break; w = mulmod64(w, omega, p); }
        if (ei == 3) return 0;
        e_val += ei * weight;
        if (ei) {
            u64 f = powmod64(eta, (u64)((u128)ei * weight % (p - 1)), p);
            dc = mulmod64(dc, invmod64(f, p), p);
        }
        weight *= 3;
    }
    if (e_val % 3) return 0;
    u64 y = powmod64(eta, e_val / 3, p);
    u64 r = mulmod64(b, y, p);
    roots3[0] = r;
    roots3[1] = mulmod64(r, omega, p);
    roots3[2] = mulmod64(r, mulmod64(omega, omega, p), p);
    return 3;
}
/* Hensel lift root r0 mod p -> mod p^e (p odd, r0^3 = kk mod p, 3 r0^2 != 0 mod p) */
static u64 hensel_lift(u64 p, u32 e, u64 kk, u64 r0){
    u64 pe = p, r = r0;
    for (u32 j = 1; j < e; j++) {
        u64 pe_next = pe * p;
        /* f(r) = r^3 - kk; t = -(f(r)/pe) * inv(3r^2) mod p */
        u64 fr = (u64)((u128)r * r % pe_next * r % pe_next);
        u64 kkmod = kk % pe_next;
        u64 f = (fr + pe_next - kkmod) % pe_next;
        u64 fj = f / pe;                      /* exact */
        u64 deriv = (u64)((u128)3 % pe_next * r % pe_next * r % pe_next);
        u64 dj = (deriv / pe) % p;
        u64 inv = invmod64(dj, p);
        u64 t = (p - (u64)((u128)fj * inv % p)) % p;
        r += t * pe;
        pe = pe_next;
    }
    return r;
}
static int cbrt_prime_power(u64 p, u32 e, u64 k, u64 *a, u64 *m, int cap){
    if (p == 3) {
        /* cube map is the identity mod 3; branch-and-lift.  Rare for our k
         * (3 | d is impossible when k = 3,6 mod 9), but handle mod 3^e. */
        u64 pe = 1; for (u32 i = 0; i < e; i++) pe *= 3;
        int n = 0;
        for (u64 r = 0; r < pe && n < cap; r++) {
            u64 c = (u64)((u128)r * r % pe * r % pe);
            if (c == k % pe) { a[n] = r; m[n] = 1; n++; }   /* m=1: z = r + 1*q over mod pe handled via CRT on class mod pe */
        }
        /* normalise: each solution is a class mod pe */
        for (int i = 0; i < n; i++) m[i] = pe;
        return n;
    }
    u64 v = 0, kk = k;
    while (kk % p == 0) { kk /= p; v++; }     /* v = v_p(k) */
    u64 pe = 1; for (u32 i = 0; i < e; i++) pe *= p;
    if (v == 0) {
        /* unit case */
        if (p % 3 == 2) {
            u64 r = cbrt_unit_bijective(p, e, k);
            a[0] = r; m[0] = pe; return 1;
        } else {
            u64 roots3[3];
            u64 n = cbrt_amm(p, k % p, roots3);
            if (!n) return 0;
            int cnt = 0;
            for (u64 i = 0; i < n && cnt < cap; i++) {
                a[cnt] = hensel_lift(p, e, k, roots3[i]); m[cnt] = pe; cnt++;
            }
            return cnt;
        }
    }
    /* p | k */
    if (v % 3 != 0) {
        if (v < e) return 0;                  /* no solutions */
        u64 w = (e + 2) / 3;                  /* ceil(e/3) */
        u64 mw = 1; for (u32 i = 0; i < w; i++) mw *= p;
        a[0] = 0; m[0] = mw; return 1;        /* z = 0 mod p^w */
    }
    /* v = 3 w0 */
    u64 w0 = v / 3;
    if (3 * w0 >= e) { u64 mw = 1; for (u32 i = 0; i < w0; i++) mw *= p; a[0] = 0; m[0] = mw; return 1; }
    u32 e2 = (u32)(e - 3 * w0);
    u64 sub_a[8], sub_m[8];
    int n = cbrt_prime_power(p, e2, kk, sub_a, sub_m, 8);
    int cnt = 0;
    for (int i = 0; i < n && cnt < cap; i++) {
        u64 mw = 1; for (u32 j = 0; j < w0; j++) mw *= p;
        a[cnt] = sub_a[i] * mw; m[cnt] = sub_m[i] * mw; cnt++;
    }
    return cnt;
}

/* combine classes across distinct prime powers (CRT on (a_i, m_i)) -> classes (A, M) mod d' */
typedef struct { u64 A, M; } ap_t;
static int crt_combine(ap_t *in, int n, ap_t *out, int cap){
    /* iterative CRT: maintain list of (A mod M) */
    ap_t cur[256]; int ncur = 0;
    if (n == 0) return 0;
    /* start with first prime power's classes */
    /* we pass in classes grouped per prime power already expanded; do full product */
    /* input format: in[] holds ALL classes from all prime powers; M's may share factors
     * only within a prime, which we already resolved.  Product CRT: */
    /* Simpler: recursion over prime powers is done by caller expanding; here we
     * assume in[i].M are pairwise coprime... NOT true in general (same prime split
     * into multiple classes with same M).  So do it properly: */
    /* We'll handle combine in solver_curve() with grouping.  This function does
     * pairwise coprime CRT across a list of (a,m). */
    cur[0].A = in[0].A % in[0].M; cur[0].M = in[0].M; ncur = 1;
    for (int i = 1; i < n; i++) {
        int nn = 0;
        for (int j = 0; j < ncur && nn < cap; j++) {
            /* solve x = cur[j].A (mod cur[j].M), x = in[i].A (mod in[i].M) */
            u64 M1 = cur[j].M, M2 = in[i].M;
            u64 g, s1;
            /* inv of M1 mod M2 (may fail if not coprime -> skip; caller guarantees) */
            u64 inv = invmod64(M1 % M2, M2);
            if (inv == 0 && M2 > 1 && (M1 % M2 != 0)) continue;
            u64 diff = (in[i].A + M2 - cur[j].A % M2) % M2;
            u64 t = (u64)((u128)diff * inv % M2);
            u64 A = cur[j].A + (u64)((u128)t * (M1 % (u64)-1 ? M1 : M1)); /* careful below */
            /* do A = cur.A + t*M1 in u128 then reduce mod M1*M2 */
            u128 Afull = (u128)cur[j].A + (u128)t * M1;
            u128 Mfull = (u128)M1 * M2;
            A = (u64)(Afull % Mfull);
            out[nn].A = A; out[nn].M = (u64)Mfull; nn++;
            (void)g; (void)s1;
        }
        ncur = nn;
        for (int j = 0; j < ncur; j++) cur[j] = out[j];
    }
    for (int j = 0; j < ncur; j++) out[j] = cur[j];
    return ncur;
}

/* ---------------- 15-prime quadratic-residue pre-filter ---------------- */
/* v^2 = num/(3s)  =>  num*3s = (3sv)^2 must be a QR mod p for every p (or 0).
 * num = 4(k - z^3) - s^3, so f(z) = 3s*num = 12sk - 3s^4 - 12 s z^3 (mod p).
 * For fixed p and s mod p, the set of z mod p that pass is precomputed as a u64 bitmap. */
#define NQR 15
static const u32 qr_p[NQR] = {5,7,11,13,17,19,23,31,37,41,43,47,53,59,61};
static u64 qr_mask[NQR][61];       /* qr_mask[i][s mod p] : bit z mod p */
static u32 qr_k_mod[NQR];          /* k mod p */

static void qr_build(u64 k){
    for (int i = 0; i < NQR; i++) {
        u32 p = qr_p[i];
        qr_k_mod[i] = (u32)(k % p);
        for (u32 sm = 0; sm < p; sm++) {
            u64 mask = 0;
            u32 sm2 = (u32)((u64)sm * sm % p), sm3 = (u32)((u64)sm2 * sm % p), sm4 = (u32)((u64)sm3 * sm % p);
            u32 c0 = (u32)(((u64)12 * sm * qr_k_mod[i] + 3ull * p * p - 3ull * sm4) % p);
            for (u32 z = 0; z < p; z++) {
                u32 z3 = (u32)((u64)z * z % p * z % p);
                u32 f = (u32)((c0 + 3ull * p * p - 12ull * sm % p * z3 % p) % p);
                int ok;
                if (f == 0) ok = 1;
                else {
                    u32 ls = (u32)powmod64(f, (p - 1) / 2, p);
                    ok = (ls == 1);
                }
                if (ok) mask |= 1ull << z;
            }
            qr_mask[i][sm] = mask;
        }
    }
}

/* ---------------- u128 printing ---------------- */
static void fmt_u128(char *buf, u128 v){
    char tmp[40]; int n = 0;
    if (v == 0) { buf[0] = '0'; buf[1] = 0; return; }
    while (v) { tmp[n++] = '0' + (int)(v % 10); v /= 10; }
    for (int i = 0; i < n; i++) buf[i] = tmp[n - 1 - i];
    buf[n] = 0;
}

/* ---------------- the exact acceptance test ---------------- */
/* z given as magnitude + sign.  sign(s) = sign(k - z^3) is derived here.
 * On hit, outputs signed x, y, z as i128. */
static int exact_test(u64 k, u64 d, i64 zsign, u128 zmag,
                     i128 *xo, i128 *yo, i128 *zo){
    u256 z3 = u128_cube(zmag);
    /* t = k - z^3 (signed) */
    u256 tmag; int tneg;
    if (zsign > 0) {
        if (u256_cmp(z3, u256_from_u64(k)) <= 0) { tmag = u256_sub(u256_from_u64(k), z3); tneg = 0; }
        else { tmag = u256_sub(z3, u256_from_u64(k)); tneg = 1; }
    } else {
        tmag = u256_add(z3, u256_from_u64(k)); tneg = 0;
    }
    if (u256_is_zero(tmag)) return 0;
    int ssign = tneg ? -1 : 1;                 /* sign(s) forced */
    u256 s3 = u128_cube((u128)d);
    u256 four_t = u256_mul_u64(tmag, 4);
    /* num = 4t - s^3; with s = ssign*d and t = (tneg?-1:1)*tmag, ssign = tneg?-1:+1:
     * num = (tneg ? s3 - 4tmag : 4tmag - s3).  magnitude = |4tmag - s3|. */
    u256 num; int numneg;
    if (u256_cmp(four_t, s3) >= 0) { num = u256_sub(four_t, s3); numneg = tneg; }
    else { num = u256_sub(s3, four_t); numneg = !tneg; }
    /* v^2 = num / (3s) >= 0 requires sign(num) = ssign */
    if (numneg != tneg) return 0;
    u64 den = 3 * d;
    u64 rem;
    u256 q = u256_div_u64(num, den, &rem);
    if (rem) return 0;
    u128 v = u256_isqrt(q);
    /* recompute v^2 */
    u256 vsq;
    { u64 v0 = (u64)v, v1 = (u64)(v >> 64);
      u128 p00 = u128_mul64(v0,v0), p01 = u128_mul64(v0,v1), p11 = u128_mul64(v1,v1);
      u64 s0 = (u64)p00;
      u128 mid = (u128)(p00 >> 64) + 2*(u128)(u64)p01;
      u128 hi  = (u128)p11 + 2*(u128)(p01 >> 64) + (mid >> 64);
      vsq.w[0]=s0; vsq.w[1]=(u64)mid; vsq.w[2]=(u64)hi; vsq.w[3]=(u64)(hi >> 64); }
    if (u256_cmp(vsq, q) != 0) return 0;
    /* parity: s = v (mod 2) */
    if ((d & 1) != ((u64)v & 1)) return 0;
    /* x, y = (s +- v)/2, s = ssign * d */
    i128 s = (ssign > 0) ? (i128)d : -(i128)d;
    i128 x = (s + (i128)v) / 2, y = (s - (i128)v) / 2;
    /* independent exact re-verification x^3 + y^3 + z^3 == k */
    {
        u128 xa = x < 0 ? (u128)(-x) : (u128)x;
        u128 ya = y < 0 ? (u128)(-y) : (u128)y;
        u256 X3 = u128_cube(xa), Y3 = u128_cube(ya), Z3 = z3;
        u256 acc = u256_from_u64(0); int accneg = 0;
        #define ADD_SIGNED(mag, neg) do { \
            if ((neg) == accneg) acc = u256_add(acc, mag); \
            else { if (u256_cmp(acc, mag) >= 0) { acc = u256_sub(acc, mag); } \
                   else { acc = u256_sub(mag, acc); accneg = (neg); } } } while(0)
        ADD_SIGNED(X3, x < 0); ADD_SIGNED(Y3, y < 0); ADD_SIGNED(Z3, zsign < 0);
        #undef ADD_SIGNED
        if (accneg || u256_cmp(acc, u256_from_u64(k)) != 0) {
            fprintf(stderr, "VERIFY FAIL (kernel bug)\n");
            return 0;
        }
    }
    *xo = x; *yo = y; *zo = (zsign < 0) ? -(i128)zmag : (i128)zmag;
    return 1;
}

/* ---------------- curve solver: z^3 = k (mod d') as APs ---------------- */
static int solve_curve(u64 d, u64 k, block_facts_t *B, u64 di, ap_t *aps, int apcap){
    /* d' = d / gcd(d,4) */
    u64 g = (d % 4 == 0) ? 4 : ((d % 2 == 0) ? 2 : 1);
    u64 dprime = d / g;
    /* factor d': use B's factors of d, adjusting 2s; plus residual prime */
    /* prime powers of d' */
    u64 pps[32][2]; int npp = 0;            /* (p, e) */
    for (u32 i = 0; i < B->fac_cnt[di]; i++) {
        u64 p = B->fac_p[di * MAXF + i]; u32 e = B->fac_e[di * MAXF + i];
        if (p == 2) {
            u32 keep = e - ((g == 4) ? 2 : (g == 2 ? 1 : 0));
            if (keep > 0 && keep < 63) { pps[npp][0] = 2; pps[npp][1] = keep; npp++; }
        } else { pps[npp][0] = p; pps[npp][1] = e; npp++; }
    }
    if (B->resid[di] > 1) { pps[npp][0] = B->resid[di]; pps[npp][1] = B->resid_e[di] ? 1 : 1; npp++; }
    if (npp == 0) { aps[0].A = 0; aps[0].M = 1; return 1; }   /* d' = 1: all z admissible */
    /* per prime power -> classes */
    ap_t groups[32][16]; int gcnt[32];
    for (int i = 0; i < npp; i++) {
        u64 aa[16], mm[16];
        int n = cbrt_prime_power(pps[i][0], pps[i][1], k, aa, mm, 16);
        if (n == 0) return 0;
        for (int j = 0; j < n; j++) { groups[i][j].A = aa[j]; groups[i][j].M = mm[j]; }
        gcnt[i] = n;
    }
    /* combine: Cartesian product with pairwise CRT (prime powers coprime across i;
     * within one i, classes are disjoint residue sets -> each becomes separate AP) */
    ap_t cur[256]; int ncur = 0;
    cur[0].A = groups[0][0].A % groups[0][0].M; cur[0].M = groups[0][0].M; ncur = 1;
    /* seed with all classes of prime 0 */
    ncur = gcnt[0];
    for (int j = 0; j < gcnt[0]; j++) cur[j] = groups[0][j];
    for (int i = 1; i < npp; i++) {
        int nn = 0;
        for (int j = 0; j < ncur; j++) {
            for (int l = 0; l < gcnt[i] && nn < apcap; l++) {
                u64 M1 = cur[j].M, M2 = groups[i][l].M;
                u64 inv = invmod64(M1 % M2, M2);
                if (M2 > 1 && inv == 0) continue;
                u64 diff = (groups[i][l].A + M2 - cur[j].A % M2) % M2;
                u64 t = (u64)((u128)diff * inv % M2);
                u128 Afull = (u128)cur[j].A + (u128)t * M1;
                u128 Mfull = (u128)M1 * M2;
                if (Mfull != dprime) { /* must be consistent */ }
                aps[nn].A = (u64)(Afull % Mfull); aps[nn].M = (u64)Mfull; nn++;
            }
        }
        ncur = nn;
        for (int j = 0; j < ncur; j++) cur[j] = aps[j];
    }
    for (int j = 0; j < ncur; j++) aps[j] = cur[j];
    return ncur;
}

/* ---------------- worker: scan a d-block ---------------- */
typedef struct {
    u64 k; double rlo, rhi;
    base_sieve_t *S;
    FILE *fhit; FILE *fprog;
    pthread_mutex_t *mtx;
    u64 *counter_d; u64 *counter_pts; u64 *counter_exact; u64 *counter_hits; u64 *counter_filt;
} worker_t;

static i128 flr_div(i128 a, i128 b){ /* floor(a/b), b > 0 */
    i128 q = a / b;
    if (a % b != 0 && a < 0) q--;
    return q;
}
static i128 ceil_div(i128 a, i128 b){ /* ceil(a/b), b > 0 */
    i128 q = a / b;
    if (a % b != 0 && a > 0) q++;
    return q;
}

static void scan_block(worker_t *W, u64 lo, u64 hi){
    u64 nd = hi - lo + 1;
    u64 *scratch = malloc(nd * 8);
    block_facts_t *B = factor_block(W->S, lo, hi, scratch);
    ap_t aps[256];
    char zb[44], xb[44], yb[44];
    for (u64 di = 0; di < nd; di++) {
        u64 d = lo + di;
        (*W->counter_d)++;
        int naps = solve_curve(d, W->k, B, di, aps, 256);
        if (getenv("CUBES_DEBUG")) {
            fprintf(stderr, "[dbg] d=%" PRIu64 " naps=%d\n", d, naps);
            for (int i = 0; i < naps; i++) fprintf(stderr, "[dbg]   ap A=%" PRIu64 " M=%" PRIu64 "\n", aps[i].A, aps[i].M);
        }
        if (naps == 0) continue;
        /* |z| window */
        u128 zl = (u128)((long double)W->rlo * (long double)d) + 1;
        u128 zh = (u128)((long double)W->rhi * (long double)d);
        if (zh < zl || zh > ((u128)1 << 126)) continue;
        for (int ai = 0; ai < naps; ai++) {
            u64 A = aps[ai].A, M = aps[ai].M;
            /* QR pre-filter per-prime state */
            u32 smod[NQR], mmod[NQR], zmod[NQR], skip_p[NQR];
            for (int i = 0; i < NQR; i++) {
                u32 p = qr_p[i];
                mmod[i] = (u32)(M % p);
                smod[i] = (u32)(d % p);
            }
            for (int sgn = -1; sgn <= 1; sgn += 2) {
                i128 wlo = (sgn > 0) ? (i128)zl : -(i128)zh;
                i128 whi = (sgn > 0) ? (i128)zh : -(i128)zl;
                i128 qlo = ceil_div(wlo - (i128)A, (i128)M);
                i128 qhi = flr_div(whi - (i128)A, (i128)M);
                if (qhi < qlo) continue;
                /* s = sign(k - z^3) * d: for z > 0 (window has z^3 > k) s = -d; for z < 0, s = +d */
                int filter_on = (d >= 3);   /* |z| <= 10 possible only for d <= 2: trust exact_test */
                for (int i = 0; i < NQR; i++) {
                    u32 p = qr_p[i];
                    u32 sgn_mod = (sgn > 0) ? (smod[i] ? p - smod[i] : 0) : smod[i];
                    skip_p[i] = (sgn_mod == 0);
                    u32 q0 = (u32)(((qlo % p) + p) % p);
                    zmod[i] = (u32)(((u64)(A % p) + (u64)q0 * mmod[i]) % p);
                    smod[i] = sgn_mod;
                }
                for (i128 q = qlo; q <= qhi; q++) {
                    (*W->counter_pts)++;
                    /* QR filter: all 15 bitmaps must pass (advance residues after test) */
                    int pass = filter_on ? 1 : 1;
                    if (filter_on)
                    for (int i = 0; i < NQR; i++) {
                        if (skip_p[i]) continue;
                        if (!((qr_mask[i][smod[i]] >> zmod[i]) & 1)) { pass = 0; break; }
                    }
                    for (int i = 0; i < NQR; i++) {
                        u32 p = qr_p[i], z2 = zmod[i] + mmod[i];
                        zmod[i] = z2 >= p ? z2 - p : z2;
                    }
                    if (!pass) { (*W->counter_filt)++; continue; }
                    i128 z = (i128)A + q * (i128)M;
                    i64 zsign = z < 0 ? -1 : 1;
                    u128 zmag = z < 0 ? (u128)(-z) : (u128)z;
                    i128 x, y, zz;
                    if (exact_test(W->k, d, zsign, zmag, &x, &y, &zz)) {
                        (*W->counter_exact)++;
                        fmt_u128(zb, z < 0 ? (u128)(-z) : (u128)z);
                        fmt_u128(xb, x < 0 ? (u128)(-x) : (u128)x);
                        fmt_u128(yb, y < 0 ? (u128)(-y) : (u128)y);
                        pthread_mutex_lock(W->mtx);
                        fprintf(W->fhit, "{\"k\":%" PRIu64 ",\"d\":%" PRIu64 ",\"x\":\"%s%s\",\"y\":\"%s%s\",\"z\":\"%s%s\"}\n",
                                W->k, d,
                                x < 0 ? "-" : "", xb,
                                y < 0 ? "-" : "", yb,
                                z < 0 ? "-" : "", zb);
                        fflush(W->fhit);
                        (*W->counter_hits)++;
                        fprintf(stderr, "[HIT] k=%" PRIu64 " d=%" PRIu64 " x=%s%s y=%s%s z=%s%s\n",
                                W->k, d, x<0?"-":"", xb, y<0?"-":"", yb, z<0?"-":"", zb);
                        pthread_mutex_unlock(W->mtx);
                    }
                }
            }
        }
    }
    free(B->fac_p); free(B->fac_e); free(B->fac_cnt);
    free(B->resid); free(B->resid_e); free(B);
    free(scratch);
}

/* ---------------- main ---------------- */
int main(int argc, char **argv){
    u64 k = 0, dlo = 0, dhi = 0; double rlo = 3.4, rhi = 64;
    u64 block = 1000000; int nthreads = 1;
    const char *outdir = "runs/default"; const char *tag = "run";
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--k")) k = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "--dlo")) dlo = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "--dhi")) dhi = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "--rlo")) rlo = atof(argv[++i]);
        else if (!strcmp(argv[i], "--rhi")) rhi = atof(argv[++i]);
        else if (!strcmp(argv[i], "--block")) block = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "--threads")) nthreads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--outdir")) outdir = argv[++i];
        else if (!strcmp(argv[i], "--tag")) tag = argv[++i];
        else { fprintf(stderr, "unknown arg %s\n", argv[i]); return 1; }
    }
    if (!k || !dhi || dhi < dlo) { fprintf(stderr, "need --k, --dlo, --dhi\n"); return 1; }
    qr_build(k);
    char cmd[512]; snprintf(cmd, sizeof cmd, "mkdir -p %s", outdir); system(cmd);
    char path[512];
    snprintf(path, sizeof path, "%s/hits.jsonl", outdir);
    FILE *fhit = fopen(path, "a");
    snprintf(path, sizeof path, "%s/progress.log", outdir);
    FILE *fprog = fopen(path, "a");
    /* base sieve to sqrt(dhi) */
    u64 lim = (u64)sqrt((long double)dhi) + 2;
    fprintf(stderr, "[cubes] building base sieve to %'" PRIu64 " ...\n", lim);
    base_sieve_t *S = base_sieve_build(lim);
    fprintf(stderr, "[cubes] %" PRIu64 " primes\n", S->nprimes);
    pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
    u64 c_d = 0, c_pts = 0, c_exact = 0, c_hits = 0, c_filt = 0;
    time_t t0 = time(0);
    /* single-threaded loop over blocks (threads milestone 2) */
    for (u64 lo = dlo; lo <= dhi; lo += block) {
        u64 hi = lo + block - 1; if (hi > dhi) hi = dhi;
        worker_t W = { k, rlo, rhi, S, fhit, fprog, &mtx, &c_d, &c_pts, &c_exact, &c_hits, &c_filt };
        scan_block(&W, lo, hi);
        time_t t1 = time(0);
        fprintf(fprog, "block d=[%" PRIu64 ",%" PRIu64 "] done %lds d=%" PRIu64 " pts=%" PRIu64 " exact=%" PRIu64 " hits=%" PRIu64 "\n",
                lo, hi, (long)(t1 - t0), c_d, c_pts, c_exact, c_hits);
        fflush(fprog);
        fprintf(stderr, "[cubes] d=[%'" PRIu64 ",%'" PRIu64 "] d/s=%.0f pts=%'" PRIu64 " hits=%'" PRIu64 "\n",
                lo, hi, c_d / (double)(t1 - t0 + 1), c_pts, c_hits);
    }
    snprintf(path, sizeof path, "%s/manifest.json", outdir);
    FILE *fm = fopen(path, "w");
    fprintf(fm, "{\"k\":%" PRIu64 ",\"dlo\":%" PRIu64 ",\"dhi\":%" PRIu64 ",\"rlo\":%.6f,\"rhi\":%.6f,"
                "\"d_scanned\":%" PRIu64 ",\"points\":%" PRIu64 ",\"filtered\":%" PRIu64 ",\"exact_tests\":%" PRIu64 ",\"hits\":%" PRIu64 ",\"wall_s\":%ld}\n",
            k, dlo, dhi, rlo, rhi, c_d, c_pts, c_filt, c_exact, c_hits, (long)(time(0) - t0));
    fclose(fm); fclose(fhit); fclose(fprog);
    fprintf(stderr, "[cubes] ALL DONE d=%'" PRIu64 " pts=%'" PRIu64 " exact=%'" PRIu64 " hits=%'" PRIu64 " wall=%lds\n",
            c_d, c_pts, c_exact, c_hits, (long)(time(0) - t0));
    return 0;
}
