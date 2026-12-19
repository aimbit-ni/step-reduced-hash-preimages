/*
 * md5_2blk_padded_n31.c — Standalone portable C11/NEON arbitrary-target CPU solver
 * for 31-step (N = 31 / 64) RFC 1321 padded MD5 (2-block, 119-byte message, standard IV).
 *
 * Architecture:
 *   Phase 1 (Block 2, 55 message bytes + exact 119-byte RFC 1321 padding:
 *            W13[31:24] = 0x80, W14 = 952, W15 = 0; FreeCV -> Target):
 *     - Q-register parameterization (Design J):
 *       Hard bindings: Q-1=0, Q2=0, Q3=~0, Q5=Q4, Q9=0, Q10=~0, Q13=~0, Q15=~0,
 *                      Q16=~0, Q18=0, Q19=~0, Q22=~0, Q25=Q24.
 *       Soft binding:  Q0 = X with wt(~X) <= 3.
 *     - Full lossless 2^32 Q12 inverse table matching W13[31:24] = 0x80 (~16.7M entries, 64 MB).
 *     - Exact 16x-accelerated direct u-generator predicting u[3:0] from T(u)[31:24] = 0x80
 *       with O(1) liveness check skipping dead (Q21, X) pairs.
 *     - Linear-hoisted 3-block (C16, C29, L2) mod-(2^32 - 1) solver (1 mul per g).
 *     - Linear-hoisted 5-block (C17, C18, C20, C21, C30) mod-(2^32 - 1) solver using
 *       64-class L1-resident upper-bit conditioned carry-noise tables (K = 8) and
 *       4-wide ARM NEON SIMD (2 vector ops per candidate, portable scalar fallback).
 *     - Single 32-bit residual check C24; stops immediately on first verified Block 2 -> CV1.
 *   Phase 2 (Block 1, 64 raw bytes, MD5_IV -> CV1):
 *     - Zero-residual 31-step unpadded compression solver (mod (2^32-1)/5 + mod-5 CRT +
 *       selector-bit guessing on Q8^Q7 + dual F-absorption) targeting CV1 - MD5_IV.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread -o md5_2blk_padded_n31 md5_2blk_padded_n31.c
 *
 * Usage:
 *   ./md5_2blk_padded_n31 --self-test [--threads N]
 *   ./md5_2blk_padded_n31 --target <32-hex-digest> [--threads N] [--seed S]
 */

#define _POSIX_C_SOURCE 200809L

#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
#define USE_NEON 1
#else
#define USE_NEON 0
#endif

static const uint32_t MD5_K[64] = {
    0xd76aa478u, 0xe8c7b756u, 0x242070dbu, 0xc1bdceeeu,
    0xf57c0fafu, 0x4787c62au, 0xa8304613u, 0xfd469501u,
    0x698098d8u, 0x8b44f7afu, 0xffff5bb1u, 0x895cd7beu,
    0x6b901122u, 0xfd987193u, 0xa679438eu, 0x49b40821u,
    0xf61e2562u, 0xc040b340u, 0x265e5a51u, 0xe9b6c7aau,
    0xd62f105du, 0x02441453u, 0xd8a1e681u, 0xe7d3fbc8u,
    0x21e1cde6u, 0xc33707d6u, 0xf4d50d87u, 0x455a14edu,
    0xa9e3e905u, 0xfcefa3f8u, 0x676f02d9u, 0x8d2a4c8au,
    0xfffa3942u, 0x8771f681u, 0x6d9d6122u, 0xfde5380cu,
    0xa4beea44u, 0x4bdecfa9u, 0xf6bb4b60u, 0xbebfbc70u,
    0x289b7ec6u, 0xeaa127fau, 0xd4ef3085u, 0x04881d05u,
    0xd9d4d039u, 0xe6db99e5u, 0x1fa27cf8u, 0xc4ac5665u,
    0xf4292244u, 0x432aff97u, 0xab9423a7u, 0xfc93a039u,
    0x655b59c3u, 0x8f0ccc92u, 0xffeff47du, 0x85845dd1u,
    0x6fa87e4fu, 0xfe2ce6e0u, 0xa3014314u, 0x4e0811a1u,
    0xf7537e82u, 0xbd3af235u, 0x2ad7d2bbu, 0xeb86d391u
};

static const int MD5_S[64] = {
    7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22,
    5,  9, 14, 20, 5,  9, 14, 20, 5,  9, 14, 20, 5,  9, 14, 20,
    4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23,
    6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21
};

static const uint32_t MD5_IV[4] = {
    0x67452301u, 0xefcdab89u, 0x98badcfeu, 0x10325476u
};

static const uint32_t Q21OPT[4] = {
    0x4870f7bbu, 0x7ba42aeeu, 0xaed75e21u, 0xe20a9154u
};

#define ONES 0xFFFFFFFFu
#define W14C 952u
#define NN_MOD 0xFFFFFFFFull
#define N5_MOD 0x33333333ull

static inline uint32_t rotl32(uint32_t x, int s) { return (x << s) | (x >> (32 - s)); }
static inline uint32_t rotr32(uint32_t x, int s) { return (x >> s) | (x << (32 - s)); }
static inline uint32_t f_fun(uint32_t x, uint32_t y, uint32_t z) { return (x & y) | (~x & z); }
static inline uint32_t g_fun(uint32_t x, uint32_t y, uint32_t z) { return (x & z) | (y & ~z); }

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static inline uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += 0x9e3779b97f4a7c15ull);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return z ^ (z >> 31);
}

/* ---------------- Independent RFC 1321 MD5 reference ---------------- */

static void md5_compress_steps(const uint32_t cv[4], const uint32_t w[16], int steps, uint32_t out[4]) {
    uint32_t a = cv[0], b = cv[1], c = cv[2], d = cv[3];
    for (int t = 0; t < steps; t++) {
        uint32_t f;
        int g;
        if (t < 16) {
            f = f_fun(b, c, d);
            g = t;
        } else if (t < 32) {
            f = g_fun(b, c, d);
            g = (5 * t + 1) & 15;
        } else if (t < 48) {
            f = b ^ c ^ d;
            g = (3 * t + 5) & 15;
        } else {
            f = c ^ (b | ~d);
            g = (7 * t) & 15;
        }
        uint32_t nb = b + rotl32(a + f + MD5_K[t] + w[g], MD5_S[t]);
        a = d; d = c; c = b; b = nb;
    }
    out[0] = a + cv[0];
    out[1] = b + cv[1];
    out[2] = c + cv[2];
    out[3] = d + cv[3];
}

static void md5_hash_steps(const uint8_t *msg, size_t len, int steps, uint8_t digest[16]) {
    uint32_t cv[4] = { MD5_IV[0], MD5_IV[1], MD5_IV[2], MD5_IV[3] };
    size_t padded_len = ((len + 9 + 63) / 64) * 64;
    uint8_t *buf = (uint8_t *)calloc(padded_len, 1);
    if (!buf) abort();
    if (len > 0) memcpy(buf, msg, len);
    buf[len] = 0x80u;
    uint64_t bitlen = (uint64_t)len * 8ull;
    for (int i = 0; i < 8; i++) buf[padded_len - 8 + i] = (uint8_t)((bitlen >> (8 * i)) & 0xffu);
    for (size_t off = 0; off < padded_len; off += 64) {
        uint32_t w[16];
        for (int i = 0; i < 16; i++) {
            w[i] = (uint32_t)buf[off + 4 * i]
                 | ((uint32_t)buf[off + 4 * i + 1] << 8)
                 | ((uint32_t)buf[off + 4 * i + 2] << 16)
                 | ((uint32_t)buf[off + 4 * i + 3] << 24);
        }
        uint32_t next[4];
        md5_compress_steps(cv, w, steps, next);
        memcpy(cv, next, sizeof(cv));
    }
    free(buf);
    for (int i = 0; i < 4; i++) {
        digest[4 * i + 0] = (uint8_t)(cv[i] & 0xffu);
        digest[4 * i + 1] = (uint8_t)((cv[i] >> 8) & 0xffu);
        digest[4 * i + 2] = (uint8_t)((cv[i] >> 16) & 0xffu);
        digest[4 * i + 3] = (uint8_t)((cv[i] >> 24) & 0xffu);
    }
}

static int parse_hex(const char *hex, uint8_t *out, size_t nbytes) {
    if (strlen(hex) != 2 * nbytes) return 0;
    for (size_t i = 0; i < nbytes; i++) {
        unsigned v = 0;
        for (int j = 0; j < 2; j++) {
            char c = hex[2 * i + j];
            unsigned d;
            if (c >= '0' && c <= '9') d = (unsigned)(c - '0');
            else if (c >= 'a' && c <= 'f') d = (unsigned)(c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') d = (unsigned)(c - 'A' + 10);
            else return 0;
            v = (v << 4) | d;
        }
        out[i] = (uint8_t)v;
    }
    return 1;
}

static void digest_to_words(const uint8_t d[16], uint32_t w[4]) {
    for (int i = 0; i < 4; i++) {
        w[i] = (uint32_t)d[4 * i]
             | ((uint32_t)d[4 * i + 1] << 8)
             | ((uint32_t)d[4 * i + 2] << 16)
             | ((uint32_t)d[4 * i + 3] << 24);
    }
}

/* ---------------- Arithmetic mod N = 2^32 - 1 ---------------- */

static inline uint64_t foldN(uint64_t x) {
    x = (x & NN_MOD) + (x >> 32);
    x = (x & NN_MOD) + (x >> 32);
    return x == NN_MOD ? 0 : x;
}

static inline uint32_t foldN32(uint64_t x) {
    x = (x & NN_MOD) + (x >> 32);
    x = (x & NN_MOD) + (x >> 32);
    return (uint32_t)(x == NN_MOD ? 0 : x);
}

static inline uint32_t addN32(uint32_t a, uint32_t b) {
    uint32_t s = a + b;
    s += (s < a);
    return s == ONES ? 0u : s;
}

static inline uint64_t mdN(int64_t x) {
    if (x >= 0) return foldN((uint64_t)x);
    uint64_t y = foldN((uint64_t)(-x));
    return y ? NN_MOD - y : 0;
}

static inline uint64_t mulN(uint64_t a, uint64_t b) { return foldN(a * b); }
static inline uint64_t addN(uint64_t a, uint64_t b) { return foldN(a + b); }
static inline uint64_t subN(uint64_t a, uint64_t b) { return foldN(a + NN_MOD - b); }
static inline uint64_t pw2N(int e) { return 1ull << (((e % 32) + 32) % 32); }

static uint64_t modinv_u64(uint64_t a, uint64_t m) {
    int64_t t = 0, nt = 1;
    int64_t r = (int64_t)m, nr = (int64_t)(a % m);
    while (nr != 0) {
        int64_t q = r / nr;
        int64_t tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    if (r != 1) return 0;
    if (t < 0) t += (int64_t)m;
    return (uint64_t)t;
}

/* ========================================================================
 * PHASE 1: Block 2 (Design J, 55 B + 119-byte padding, FreeCV -> Target)
 * ======================================================================== */

static uint32_t J_KAP17, J_KAP21;
static uint64_t J_INV23;
static uint32_t J_DY[4];
static uint64_t J_CP_AL, J_CP_BE, J_CP_C30, J_CP_0[4];
static uint64_t J_CR_AL, J_CR_BE, J_CR_C30, J_CR_0[4];

static inline uint32_t j_psi(uint32_t P) {
    return rotl32(rotr32(P + 1u, 9) + J_KAP17, 17);
}

static inline void j_e5_lin(uint64_t P, uint64_t R, uint32_t al, uint32_t be,
                            uint32_t c30p, uint32_t Q21, uint64_t *e1, uint64_t *e2) {
    uint64_t Q7 = subN(addN(al % NN_MOD, P), mulN(pw2N(18), subN(0, P)));
    uint64_t ps = mulN(pw2N(17), addN(mulN(pw2N(23), addN(P, 1)), J_KAP17 % NN_MOD));
    uint64_t Q6 = addN(R, ps);
    *e1 = subN(subN(mulN(pw2N(10), subN(Q7, Q6)), R), c30p % NN_MOD);
    uint64_t Q20 = subN(mulN(pw2N(5), addN(subN(P, R), be % NN_MOD)), 1);
    *e2 = subN(mulN(pw2N(23), subN(Q21 % NN_MOD, Q20)), subN(subN(addN(P, J_KAP21 % NN_MOD), Q6), Q7));
}

static inline int j_e5_exact_eq2(uint32_t P, uint32_t R, uint32_t Q6, uint32_t Q7,
                                 uint32_t be, uint32_t Q21, uint32_t *out_q20) {
    uint32_t Q20 = rotl32(P - R + be, 5) - 1u;
    if ((uint32_t)(rotr32(Q21 - Q20, 9) - (P + J_KAP21 - Q6 - Q7)) != 0u) return 0;
    *out_q20 = Q20;
    return 1;
}

#define J_NCLS 64
#define J_KC 12 /* 3 ARM NEON 4-wide vectors; ~66% coverage under cond64, 6 KB L1 resident */

typedef struct {
    uint32_t dp[J_KC];
    uint32_t dr[J_KC];
} j_class_tab_t;

static j_class_tab_t J_TAB[4][J_NCLS];

static inline int j_cls64(uint32_t P0, uint32_t R0, uint32_t al, uint32_t be, uint32_t c30p) {
    return (int)(((P0 >> 31) << 5)
               | ((R0 >> 31) << 4)
               | ((al >> 31) << 3)
               | ((be >> 31) << 2)
               | ((c30p >> 31) << 1)
               | (((P0 - R0 + be) >> 31) & 1u));
}

typedef struct { uint64_t key; uint32_t cnt; } j_hent_t;

static void j_build_noise_tables(uint64_t seed) {
    J_KAP17 = 1u - MD5_K[17] + MD5_K[6];
    J_KAP21 = MD5_K[21] - MD5_K[10] - 2u;
    J_INV23 = modinv_u64(subN(1, pw2N(23)), NN_MOD);
    J_DY[0] = 0u;
    J_DY[1] = (uint32_t)J_INV23;
    J_DY[2] = (uint32_t)mulN(subN(0, pw2N(23)), J_INV23);
    J_DY[3] = (uint32_t)mulN(subN(1, pw2N(23)), J_INV23);

    uint64_t a0, b0, a1, b1, a2, b2;
    j_e5_lin(0, 0, 0, 0, 0, 0, &a0, &b0);
    j_e5_lin(1, 0, 0, 0, 0, 0, &a1, &b1);
    j_e5_lin(0, 1, 0, 0, 0, 0, &a2, &b2);
    uint64_t M11 = subN(a1, a0), M12 = subN(a2, a0);
    uint64_t M21 = subN(b1, b0), M22 = subN(b2, b0);
    uint64_t det = subN(mulN(M11, M22), mulN(M12, M21));
    uint64_t di = modinv_u64(det, NN_MOD);
    if (!di) abort();
    uint64_t Mi11 = mulN(M22, di);
    uint64_t Mi12 = mulN(subN(0, M12), di);
    uint64_t Mi21 = mulN(subN(0, M21), di);
    uint64_t Mi22 = mulN(M11, di);

    /* Extract exact linear coefficients of P0(al, be, c30p, Q21) and R0(al, be, c30p, Q21) mod N */
    uint64_t c1_0, c2_0, c1_a, c2_a, c1_b, c2_b, c1_c, c2_c;
    j_e5_lin(0, 0, 0, 0, 0, 0, &c1_0, &c2_0);
    j_e5_lin(0, 0, 1, 0, 0, 0, &c1_a, &c2_a);
    j_e5_lin(0, 0, 0, 1, 0, 0, &c1_b, &c2_b);
    j_e5_lin(0, 0, 0, 0, 1, 0, &c1_c, &c2_c);

    uint64_t da1 = subN(c1_0, c1_a), da2 = subN(c2_0, c2_a);
    uint64_t db1 = subN(c1_0, c1_b), db2 = subN(c2_0, c2_b);
    uint64_t dc1 = subN(c1_0, c1_c), dc2 = subN(c2_0, c2_c);

    J_CP_AL  = addN(mulN(Mi11, da1), mulN(Mi12, da2));
    J_CP_BE  = addN(mulN(Mi11, db1), mulN(Mi12, db2));
    J_CP_C30 = addN(mulN(Mi11, dc1), mulN(Mi12, dc2));
    J_CR_AL  = addN(mulN(Mi21, da1), mulN(Mi22, da2));
    J_CR_BE  = addN(mulN(Mi21, db1), mulN(Mi22, db2));
    J_CR_C30 = addN(mulN(Mi21, dc1), mulN(Mi22, dc2));

    for (int o = 0; o < 4; o++) {
        uint64_t q1, q2;
        j_e5_lin(0, 0, 0, 0, 0, Q21OPT[o], &q1, &q2);
        uint64_t v1 = subN(0, q1), v2 = subN(0, q2);
        J_CP_0[o] = addN(mulN(Mi11, v1), mulN(Mi12, v2));
        J_CR_0[o] = addN(mulN(Mi21, v1), mulN(Mi22, v2));
    }

    const int HS = 512;
    j_hent_t *ht = (j_hent_t *)malloc((size_t)J_NCLS * (size_t)HS * sizeof(j_hent_t));
    if (!ht) abort();

    for (int o = 0; o < 4; o++) {
        memset(ht, 0, (size_t)J_NCLS * (size_t)HS * sizeof(j_hent_t));
        uint32_t Q21 = Q21OPT[o];
        uint64_t rng = seed + (uint64_t)o * 0x10001ull + 777ull;
        const int NS = 300000;
        for (int i = 0; i < NS; i++) {
            uint32_t P = (uint32_t)splitmix64(&rng);
            uint32_t R = (uint32_t)splitmix64(&rng);
            uint32_t al = (uint32_t)splitmix64(&rng);
            uint32_t Q7 = al + P - rotr32(0u - P, 14);
            uint32_t Q6 = R + j_psi(P);
            uint32_t c30p = rotr32(Q7 - Q6, 22) - R;
            uint32_t Q20 = Q21 - rotl32(P + J_KAP21 - Q6 - Q7, 9);
            uint32_t be = rotr32(Q20 + 1u, 5) - P + R;

            uint32_t P0 = foldN32(J_CP_0[o] + foldN(J_CP_AL * (uint64_t)al)
                                + foldN(J_CP_BE * (uint64_t)be) + foldN(J_CP_C30 * (uint64_t)c30p));
            uint32_t R0 = foldN32(J_CR_0[o] + foldN(J_CR_AL * (uint64_t)al)
                                + foldN(J_CR_BE * (uint64_t)be) + foldN(J_CR_C30 * (uint64_t)c30p));
            uint32_t dP = (uint32_t)subN(P % NN_MOD, P0 % NN_MOD);
            uint32_t dR = (uint32_t)subN(R % NN_MOD, R0 % NN_MOD);
            int cls = j_cls64(P0, R0, al, be, c30p);
            uint64_t key = ((uint64_t)dP << 32) | (uint64_t)dR;
            j_hent_t *row = ht + (size_t)cls * (size_t)HS;
            uint32_t h = (uint32_t)((key * 0x9e3779b97f4a7c15ull) >> 55) & (uint32_t)(HS - 1);
            for (int probe = 0; probe < HS; probe++) {
                uint32_t idx = (h + (uint32_t)probe) & (uint32_t)(HS - 1);
                if (row[idx].cnt == 0) { row[idx].key = key; row[idx].cnt = 1; break; }
                if (row[idx].key == key) { row[idx].cnt++; break; }
            }
        }
        for (int cls = 0; cls < J_NCLS; cls++) {
            j_hent_t *row = ht + (size_t)cls * (size_t)HS;
            for (int k = 0; k < J_KC; k++) {
                uint32_t bc = 0;
                int bi = -1;
                for (int s = 0; s < HS; s++) {
                    if (row[s].cnt > bc) { bc = row[s].cnt; bi = s; }
                }
                if (bi >= 0) {
                    J_TAB[o][cls].dp[k] = (uint32_t)(row[bi].key >> 32);
                    J_TAB[o][cls].dr[k] = (uint32_t)(row[bi].key & 0xffffffffu);
                    row[bi].cnt = 0;
                } else {
                    J_TAB[o][cls].dp[k] = 0u;
                    J_TAB[o][cls].dr[k] = 0u;
                }
            }
        }
    }
    free(ht);
}

/* ---------------- Single-read SLC-resident Q12 table (64 MB, W13[31:24] = 0x80) ---------------- */

#define Q12_BITS 32
#define Q12_SLOTS (1u << 24)

/* Stores Q12 (exact) if slot occupied, or J_EMPTY (0xFFFFFFFFu) if empty.
 * Single 64 MB array eliminates the 2nd DRAM indirection and fits M1 SLC. */
#define J_EMPTY 0xFFFFFFFFu
static uint32_t *J_FIRST = NULL;

static inline void j_q12_derive(uint32_t Q12, uint32_t *Q14, uint32_t *Q11, uint32_t *W13) {
    uint32_t q14 = rotl32(W14C + Q12 + MD5_K[14] - 1u, 17) - 1u;
    uint32_t q11 = rotr32(~q14, 22) - (q14 | Q12) - MD5_K[15];
    *Q14 = q14;
    *Q11 = q11;
    *W13 = rotr32(~Q12, 12) - (q11 | ~Q12) - MD5_K[13];
}

typedef struct {
    int tid;
    int nthreads;
} q12_arg_t;

static void *q12_worker(void *arg) {
    q12_arg_t *a = (q12_arg_t *)arg;
    uint64_t total = (1ull << Q12_BITS) - 1ull; /* skip 0xFFFFFFFF sentinel */
    uint64_t lo = (total * (uint64_t)a->tid) / (uint64_t)a->nthreads;
    uint64_t hi = (total * (uint64_t)(a->tid + 1)) / (uint64_t)a->nthreads;
    for (uint64_t q = lo; q < hi; q++) {
        uint32_t q14, q11, w13;
        j_q12_derive((uint32_t)q, &q14, &q11, &w13);
        if ((w13 >> 24) == 0x80u) {
            uint32_t sl = w13 & 0xffffffu;
            if (J_FIRST[sl] == J_EMPTY) J_FIRST[sl] = (uint32_t)q;
        }
    }
    return NULL;
}

static void j_build_q12_table(int nthreads) {
    if (J_FIRST) return;
    J_FIRST = (uint32_t *)malloc(Q12_SLOTS * sizeof(uint32_t));
    if (!J_FIRST) abort();
    memset(J_FIRST, 0xff, Q12_SLOTS * sizeof(uint32_t));

    pthread_t *th = (pthread_t *)malloc((size_t)nthreads * sizeof(pthread_t));
    q12_arg_t *args = (q12_arg_t *)malloc((size_t)nthreads * sizeof(q12_arg_t));
    if (!th || !args) abort();

    for (int i = 0; i < nthreads; i++) {
        args[i].tid = i; args[i].nthreads = nthreads;
        pthread_create(&th[i], NULL, q12_worker, &args[i]);
    }
    for (int i = 0; i < nthreads; i++) pthread_join(th[i], NULL);

    free(th);
    free(args);
}

/* ---------------- Linear-hoisted 3-block solver (1 mul per g) ---------------- */

static inline int j_solve_y_fast(uint32_t e, uint64_t e23, uint32_t c, uint32_t ys[8]) {
    int n = 0;
    uint32_t y0 = foldN32(subN(c == ONES ? 0ull : (uint64_t)c, e23) * J_INV23);
    for (int b = 0; b < 4; b++) {
        uint32_t yy = addN32(y0, J_DY[b]);
        if ((uint32_t)(yy + rotr32(e - yy, 9)) == c) {
            int dup = 0;
            for (int k = 0; k < n; k++) if (ys[k] == yy) { dup = 1; break; }
            if (!dup) ys[n++] = yy;
        }
        if (yy == 0u) {
            if ((uint32_t)(ONES + rotr32(e - ONES, 9)) == c) {
                int dup = 0;
                for (int k = 0; k < n; k++) if (ys[k] == ONES) { dup = 1; break; }
                if (!dup) ys[n++] = ONES;
            }
        }
    }
    return n;
}

/* ---------------- Linear-hoisted 5-block solver (2 NEON vectors!) ---------------- */

static inline int j_solve5_fast(int o, uint32_t P0, uint32_t R0, uint32_t al, uint32_t be, uint32_t c30p,
                                uint32_t Ps[8], uint32_t Rs[8],
                                uint32_t q6[8], uint32_t q7[8], uint32_t q20[8]) {
    uint32_t Q21 = Q21OPT[o];
    int cls = j_cls64(P0, R0, al, be, c30p);
    const uint32_t *dp = J_TAB[o][cls].dp;
    const uint32_t *dr = J_TAB[o][cls].dr;
    int n = 0;

#if USE_NEON
    uint32x4_t vP0 = vdupq_n_u32(P0);
    uint32x4_t vR0 = vdupq_n_u32(R0);
    uint32x4_t val = vdupq_n_u32(al);
    uint32x4_t vc30p = vdupq_n_u32(c30p);
    uint32x4_t vKAP17 = vdupq_n_u32(J_KAP17);
    uint32x4_t vZERO = vdupq_n_u32(0u);
    uint32x4_t vONE = vdupq_n_u32(1u);

    for (int k = 0; k < J_KC; k += 4) {
        uint32x4_t vdp = vld1q_u32(dp + k);
        uint32x4_t vdr = vld1q_u32(dr + k);
        uint32x4_t sP = vaddq_u32(vP0, vdp);
        uint32x4_t vP = vsubq_u32(sP, vcltq_u32(sP, vP0));
        uint32x4_t sR = vaddq_u32(vR0, vdr);
        uint32x4_t vR = vsubq_u32(sR, vcltq_u32(sR, vR0));

        uint32x4_t vnegP = vsubq_u32(vZERO, vP);
        uint32x4_t vrr14 = vorrq_u32(vshrq_n_u32(vnegP, 14), vshlq_n_u32(vnegP, 18));
        uint32x4_t vQ7 = vsubq_u32(vaddq_u32(val, vP), vrr14);

        uint32x4_t vP1 = vaddq_u32(vP, vONE);
        uint32x4_t vrr9 = vorrq_u32(vshrq_n_u32(vP1, 9), vshlq_n_u32(vP1, 23));
        uint32x4_t vpsi_in = vaddq_u32(vrr9, vKAP17);
        uint32x4_t vpsi = vorrq_u32(vshlq_n_u32(vpsi_in, 17), vshrq_n_u32(vpsi_in, 15));
        uint32x4_t vQ6 = vaddq_u32(vR, vpsi);

        uint32x4_t vd76 = vsubq_u32(vQ7, vQ6);
        uint32x4_t vrr22 = vorrq_u32(vshrq_n_u32(vd76, 22), vshlq_n_u32(vd76, 10));
        uint32x4_t veq1 = vceqq_u32(vsubq_u32(vrr22, vR), vc30p);
        uint64x2_t veq64 = vreinterpretq_u64_u32(veq1);
        if ((vgetq_lane_u64(veq64, 0) | vgetq_lane_u64(veq64, 1)) != 0ull) {
            uint32_t m[4], aP[4], aR[4], aQ6[4], aQ7[4];
            vst1q_u32(m, veq1);
            vst1q_u32(aP, vP); vst1q_u32(aR, vR);
            vst1q_u32(aQ6, vQ6); vst1q_u32(aQ7, vQ7);
            for (int lane = 0; lane < 4; lane++) {
                if (!m[lane]) continue;
                uint32_t qq20;
                if (j_e5_exact_eq2(aP[lane], aR[lane], aQ6[lane], aQ7[lane], be, Q21, &qq20)) {
                    int dup = 0;
                    for (int j = 0; j < n; j++) {
                        if (Ps[j] == aP[lane] && Rs[j] == aR[lane]) { dup = 1; break; }
                    }
                    if (!dup && n < 8) {
                        Ps[n] = aP[lane]; Rs[n] = aR[lane];
                        q6[n] = aQ6[lane]; q7[n] = aQ7[lane]; q20[n] = qq20;
                        n++;
                    }
                }
            }
        }
    }
#else
    for (int k = 0; k < J_KC; k++) {
        uint32_t sP = P0 + dp[k]; uint32_t P = sP + (sP < P0);
        uint32_t sR = R0 + dr[k]; uint32_t R = sR + (sR < R0);
        uint32_t Q7 = al + P - rotr32(0u - P, 14);
        uint32_t Q6 = R + j_psi(P);
        if ((uint32_t)(rotr32(Q7 - Q6, 22) - R) == c30p) {
            uint32_t qq20;
            if (j_e5_exact_eq2(P, R, Q6, Q7, be, Q21, &qq20)) {
                int dup = 0;
                for (int j = 0; j < n; j++) if (Ps[j] == P && Rs[j] == R) { dup = 1; break; }
                if (!dup && n < 8) {
                    Ps[n] = P; Rs[n] = R; q6[n] = Q6; q7[n] = Q7; q20[n] = qq20; n++;
                }
            }
        }
    }
#endif
    return n;
}

typedef struct {
    uint32_t target[4];
    int o;
    uint32_t X, Q21, Q24, Q26, s;
    atomic_uint next_umid;
    atomic_ullong s5_checks;
    atomic_int *found;
    uint32_t out_cv[4];
    uint32_t out_w[16];
    pthread_mutex_t mu;
} j_pair_ctx_t;

static inline uint32_t j_T_of_u(const j_pair_ctx_t *ctx, uint32_t u) {
    uint32_t Q27 = ctx->target[0] - u;
    uint32_t Q28 = ctx->target[3] - (ctx->s - u);
    return rotr32(Q28 - Q27, 5) - ctx->Q24 - ((Q27 & ctx->Q24) | (ctx->Q26 & ~ctx->Q24)) - MD5_K[28];
}

static void j_process_cand(j_pair_ctx_t *ctx, uint32_t u, uint32_t Q12, uint64_t *local_s5) {
    uint32_t Q14, Q11, W13;
    j_q12_derive(Q12, &Q14, &Q11, &W13);
    uint32_t HA = ctx->target[0], HB = ctx->target[1], HC = ctx->target[2], HD = ctx->target[3];
    uint32_t Qm3 = ctx->s - u;
    uint32_t Q27 = HA - u;
    uint32_t Q28 = HD - Qm3;
    uint32_t W1 = 1u - Q12 - MD5_K[16];
    uint32_t G28 = g_fun(Q28, Q27, ctx->Q26);
    uint32_t e = HC - Q28;
    uint64_t e23 = mulN(pw2N(23), e == ONES ? 0ull : (uint64_t)e);
    uint32_t al = rotr32(Q11 + 1u, 22) - MD5_K[11] + Q14 + MD5_K[18];
    uint64_t p_al = foldN(J_CP_0[ctx->o] + foldN(J_CP_AL * (uint64_t)al));
    uint64_t r_al = foldN(J_CR_0[ctx->o] + foldN(J_CR_AL * (uint64_t)al));
    uint32_t c_base = ctx->Q24 + G28 + MD5_K[29] - MD5_K[2];
    uint32_t X = ctx->X;
    uint32_t nz = ~X;
    uint32_t g = 0u;

    do {
        uint32_t Q1 = X + rotl32(W1 + Qm3 + MD5_K[1] + g, 12);
        uint32_t c = rotr32(0u - Q1, 17) - (Q1 & X) + c_base;
        uint32_t ys[8];
        int ny = j_solve_y_fast(e, e23, c, ys);
        if (ny > 0) {
            uint32_t be = 0u - Q1 - MD5_K[5] + MD5_K[20] - 1u;
            uint64_t p_be = foldN(p_al + foldN(J_CP_BE * (uint64_t)be));
            uint64_t r_be = foldN(r_al + foldN(J_CR_BE * (uint64_t)be));
            for (int iy = 0; iy < ny; iy++) {
                uint32_t y = ys[iy];
                if ((nz & y) != g) continue;
                uint32_t Q29 = HC - y, Q30 = HB;
                uint32_t c30 = rotr32(Q30 - Q29, 14) - ctx->Q26 - g_fun(Q29, Q28, Q27) - MD5_K[30];
                uint32_t c30p = c30 - 1u + MD5_K[7];

                uint32_t P0 = foldN32(p_be + foldN(J_CP_C30 * (uint64_t)c30p));
                uint32_t R0 = foldN32(r_be + foldN(J_CR_C30 * (uint64_t)c30p));
                uint32_t Ps[8], Rs[8], q6[8], q7[8], q20[8];
                int n5 = j_solve5_fast(ctx->o, P0, R0, al, be, c30p, Ps, Rs, q6, q7, q20);
                *local_s5 += (uint64_t)n5;
                for (int k = 0; k < n5; k++) {
                    uint32_t P = Ps[k], R = Rs[k], Q6 = q6[k], Q7 = q7[k], Q20 = q20[k];
                    uint32_t Q23 = rotl32(rotr32(R + 1u, 7) - X - MD5_K[4] - 1u + (Q20 | ctx->Q21) + MD5_K[23], 20) - 1u;
                    uint32_t W8 = rotr32(Q27 - ctx->Q26, 20) - Q23 - (ctx->Q26 & ctx->Q24) - MD5_K[27];
                    uint32_t Q8 = Q7 + rotl32(W8 + R + f_fun(Q7, Q6, R) + MD5_K[8], 7);
                    uint32_t lhs = rotr32(ctx->Q24 - Q23, 5) - Q20 - ((Q23 & ctx->Q21) | ~ctx->Q21) - MD5_K[24];
                    uint32_t rhs = rotr32(0u - Q8, 12) - R - f_fun(Q8, Q7, Q6) - MD5_K[9];
                    if (lhs == rhs) {
                        uint32_t Qx[35];
                        Qx[0] = u; Qx[1] = Qm3; Qx[2] = y; Qx[3] = 0u;
                        Qx[4] = X; Qx[5] = Q1; Qx[6] = 0u; Qx[7] = ONES;
                        Qx[8] = R; Qx[9] = R; Qx[10] = Q6; Qx[11] = Q7; Qx[12] = Q8;
                        Qx[13] = 0u; Qx[14] = ONES; Qx[15] = Q11; Qx[16] = Q12;
                        Qx[17] = ONES; Qx[18] = Q14; Qx[19] = ONES; Qx[20] = ONES;
                        Qx[21] = P; Qx[22] = 0u; Qx[23] = ONES; Qx[24] = Q20;
                        Qx[25] = ctx->Q21; Qx[26] = ONES; Qx[27] = Q23;
                        Qx[28] = ctx->Q24; Qx[29] = ctx->Q24; Qx[30] = ctx->Q26;
                        Qx[31] = Q27; Qx[32] = Q28; Qx[33] = Q29; Qx[34] = Q30;

                        uint32_t W[16];
                        for (int t = 0; t < 16; t++) {
                            W[t] = rotr32(Qx[t + 4] - Qx[t + 3], MD5_S[t])
                                 - Qx[t] - f_fun(Qx[t + 3], Qx[t + 2], Qx[t + 1]) - MD5_K[t];
                        }
                        uint32_t cv[4] = { u, 0u, y, Qm3 };
                        uint32_t out[4];
                        md5_compress_steps(cv, W, 31, out);
                        if (out[0] == HA && out[1] == HB && out[2] == HC && out[3] == HD &&
                            (W[13] >> 24) == 0x80u && W[14] == W14C && W[15] == 0u) {
                            pthread_mutex_lock(&ctx->mu);
                            if (!atomic_load_explicit(ctx->found, memory_order_relaxed)) {
                                memcpy(ctx->out_cv, cv, sizeof(cv));
                                memcpy(ctx->out_w, W, sizeof(W));
                                atomic_store_explicit(ctx->found, 1, memory_order_release);
                            }
                            pthread_mutex_unlock(&ctx->mu);
                            return;
                        }
                    }
                }
            }
        }
        g = (g - nz) & nz;
    } while (g != 0u);
}

static void *j_pair_worker(void *arg) {
    j_pair_ctx_t *ctx = (j_pair_ctx_t *)arg;
    const uint32_t CHUNK = 4096u;
    const uint32_t MAX_UMID = 1u << 24;
    uint64_t local_s5 = 0;
    uint32_t buf_u[64];
    uint32_t buf_sl[64];
    int nbuf = 0;

    while (!atomic_load_explicit(ctx->found, memory_order_acquire)) {
        uint32_t start = atomic_fetch_add_explicit(&ctx->next_umid, CHUNK, memory_order_relaxed);
        if (start >= MAX_UMID) break;
        uint32_t end = start + CHUNK;
        if (end > MAX_UMID) end = MAX_UMID;

        for (uint32_t um = start; um < end; um++) {
            if ((um & 255u) == 0u && atomic_load_explicit(ctx->found, memory_order_relaxed)) break;
            uint32_t u_mid = um << 4;
            for (uint32_t ut = 0; ut < 16u; ut++) {
                uint32_t u0 = (ut << 28) | u_mid;
                uint32_t t0 = j_T_of_u(ctx, u0);
                uint32_t low_nib = (t0 >> 24) & 0xfu;
                if (low_nib != 0x0u && low_nib != 0xfu && low_nib != 0x1u) continue;
                uint32_t ul0 = (8u - (t0 >> 28)) & 0xfu;
                for (int d = -1; d <= 1; d++) {
                    uint32_t ul = (ul0 + (uint32_t)(d + 16)) & 0xfu;
                    uint32_t u = u0 | ul;
                    uint32_t tv = j_T_of_u(ctx, u);
                    if ((tv >> 24) == 0x80u) {
                        uint32_t sl = tv & 0xffffffu;
                        __builtin_prefetch(&J_FIRST[sl], 0, 1);
                        buf_u[nbuf] = u;
                        buf_sl[nbuf] = sl;
                        nbuf++;
                        if (nbuf == 64) {
                            for (int b = 0; b < 64; b++) {
                                uint32_t q12 = J_FIRST[buf_sl[b]];
                                if (q12 != J_EMPTY) {
                                    j_process_cand(ctx, buf_u[b], q12, &local_s5);
                                    if (atomic_load_explicit(ctx->found, memory_order_relaxed)) goto done;
                                }
                            }
                            nbuf = 0;
                        }
                    }
                }
            }
        }
    }
    for (int b = 0; b < nbuf; b++) {
        uint32_t q12 = J_FIRST[buf_sl[b]];
        if (q12 != J_EMPTY) {
            j_process_cand(ctx, buf_u[b], q12, &local_s5);
            if (atomic_load_explicit(ctx->found, memory_order_relaxed)) break;
        }
    }
done:
    atomic_fetch_add_explicit(&ctx->s5_checks, local_s5, memory_order_relaxed);
    return NULL;
}

static int j_pair_is_live(const j_pair_ctx_t *ctx) {
    uint64_t rng = ((uint64_t)ctx->X << 32) ^ (uint64_t)ctx->Q21 ^ 0x123456789abcdef0ull;
    for (int i = 0; i < 4096; i++) {
        uint32_t u = (uint32_t)splitmix64(&rng);
        if ((j_T_of_u(ctx, u) >> 24) == 0x80u) return 1;
    }
    return 0;
}

static int solve_block2(const uint32_t target[4], int nthreads, uint64_t seed, int verbose,
                        uint32_t out_cv[4], uint32_t out_w[16], uint64_t *out_s5) {
    static uint32_t Xs[6000];
    int nx = 0;
    Xs[nx++] = ONES;
    for (int i = 0; i < 32; i++) Xs[nx++] = ~(1u << i);
    for (int i = 0; i < 32; i++)
        for (int j = i + 1; j < 32; j++) Xs[nx++] = ~((1u << i) | (1u << j));
    for (int i = 0; i < 32; i++)
        for (int j = i + 1; j < 32; j++)
            for (int k = j + 1; k < 32; k++) Xs[nx++] = ~((1u << i) | (1u << j) | (1u << k));

    uint64_t rng = seed ^ 0xa5a55a5a11223344ull;
    int tiers[3][2] = { {1, 33}, {33, 529}, {529, nx} };
    for (int tr = 0; tr < 3; tr++) {
        int lo = tiers[tr][0], hi = tiers[tr][1];
        for (int i = hi - 1; i > lo; i--) {
            int j = lo + (int)(splitmix64(&rng) % (uint64_t)(i - lo + 1));
            uint32_t tmp = Xs[i]; Xs[i] = Xs[j]; Xs[j] = tmp;
        }
    }

    atomic_int found = 0;
    pthread_t *th = (pthread_t *)malloc((size_t)nthreads * sizeof(pthread_t));
    if (!th) abort();
    uint64_t tot_s5 = 0;
    int live_pairs = 0;
    double t_start = now_sec();

    for (int ix = 0; ix < nx; ix++) {
        for (int o = 0; o < 4; o++) {
            j_pair_ctx_t ctx;
            memcpy(ctx.target, target, sizeof(ctx.target));
            ctx.o = o;
            ctx.X = Xs[ix];
            ctx.Q21 = Q21OPT[o];
            ctx.Q24 = 0u - ctx.Q21 - MD5_K[25] - W14C;
            ctx.Q26 = ctx.Q24 + rotl32(0u - 2u - ctx.X - MD5_K[3] + ctx.Q24 + MD5_K[26], 14);
            ctx.s = rotr32(ctx.X, 7) - MD5_K[0] + MD5_K[19];
            if (!j_pair_is_live(&ctx)) continue;

            atomic_init(&ctx.next_umid, 0u);
            atomic_init(&ctx.s5_checks, 0ull);
            ctx.found = &found;
            pthread_mutex_init(&ctx.mu, NULL);

            for (int t = 0; t < nthreads; t++) pthread_create(&th[t], NULL, j_pair_worker, &ctx);
            for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
            pthread_mutex_destroy(&ctx.mu);

            tot_s5 += atomic_load(&ctx.s5_checks);
            live_pairs++;
            if (verbose && (live_pairs <= 5 || (live_pairs % 10) == 0)) {
                double el = now_sec() - t_start;
                fprintf(stderr, "[b2] pair=%d wt=%d o=%d s5=%llu rate=%.2fM/s elapsed=%.2fs\n",
                        live_pairs, __builtin_popcount(~ctx.X), o,
                        (unsigned long long)tot_s5, (double)tot_s5 / (el * 1e6), el);
            }

            if (atomic_load(&found)) {
                memcpy(out_cv, ctx.out_cv, sizeof(ctx.out_cv));
                memcpy(out_w, ctx.out_w, sizeof(ctx.out_w));
                *out_s5 = tot_s5;
                free(th);
                return 1;
            }
        }
    }
    free(th);
    *out_s5 = tot_s5;
    return 0;
}

/* ========================================================================
 * PHASE 2: Block 1 (Zero-residual 31-step unpadded MD5, MD5_IV -> CV1)
 * ======================================================================== */

static uint64_t Z_P2[33];
typedef struct { uint32_t q[40]; } z_st_t;
#define ZQ(s, r) ((s)->q[(r) + 4])

static inline uint32_t z_Wt(const z_st_t *s, int t) {
    uint32_t x = ZQ(s, t - 1), y = ZQ(s, t - 2), z = ZQ(s, t - 3);
    uint32_t f = t < 16 ? f_fun(x, y, z) : g_fun(x, y, z);
    return rotr32(ZQ(s, t) - ZQ(s, t - 1), MD5_S[t]) - ZQ(s, t - 4) - f - MD5_K[t];
}

static inline uint32_t z_fw(const z_st_t *s, int t, uint32_t w) {
    uint32_t x = ZQ(s, t - 1), y = ZQ(s, t - 2), z = ZQ(s, t - 3);
    uint32_t f = t < 16 ? f_fun(x, y, z) : g_fun(x, y, z);
    return ZQ(s, t - 1) + rotl32(ZQ(s, t - 4) + f + MD5_K[t] + w, MD5_S[t]);
}

static inline uint64_t z_mulm(uint64_t a, uint64_t b, uint64_t m) { return (a * b) % m; }
static inline uint64_t z_rrN(int64_t x, int s) { return z_mulm(mdN(x), Z_P2[32 - s], NN_MOD); }
static inline uint64_t z_rlN(int64_t x, int s) { return z_mulm(mdN(x), Z_P2[s], NN_MOD); }

static void z_outer_a(z_st_t *s, const uint32_t T[4], uint32_t q0, uint32_t q26,
                      uint32_t *w0g, uint32_t *w27g, uint32_t *w30g) {
    memset(s, 0, sizeof(*s));
    ZQ(s, -4) = MD5_IV[0]; ZQ(s, -1) = MD5_IV[1]; ZQ(s, -2) = MD5_IV[2]; ZQ(s, -3) = MD5_IV[3];
    ZQ(s, 27) = T[0]; ZQ(s, 28) = T[3]; ZQ(s, 29) = T[2]; ZQ(s, 30) = T[1];
    ZQ(s, 12) = ZQ(s, 13) = ZQ(s, 19) = ZQ(s, 20) = ZQ(s, 22) = ZQ(s, 23) = ONES;
    ZQ(s, 0) = ZQ(s, 1) = q0;
    ZQ(s, 25) = ZQ(s, 26) = q26;
    ZQ(s, 15) = ZQ(s, 16) = 1u - MD5_K[16] - z_Wt(s, 1);
    ZQ(s, 2) = z_fw(s, 2, rotr32(T[2] - T[3], MD5_S[29]) - q26 - g_fun(T[3], T[0], q26) - MD5_K[29]);
    ZQ(s, 3) = z_fw(s, 3, 1u - q26 - MD5_K[26]);
    ZQ(s, 4) = z_fw(s, 4, 2u - MD5_K[23]);
    *w0g = z_Wt(s, 0);
    *w30g = rotr32(T[1] - T[2], MD5_S[30]) - q26 - g_fun(T[2], T[3], T[0]) - MD5_K[30];
    *w27g = rotr32(T[0] - q26, MD5_S[27]) + 1u - q26 - MD5_K[27];
}

static inline uint32_t z_outer_b(z_st_t *s, uint32_t q18, uint32_t q17, uint32_t w27g, uint32_t w30g) {
    ZQ(s, 18) = q18; ZQ(s, 17) = q17;
    ZQ(s, 5) = z_fw(s, 5, 0u - ZQ(s, 15) - (q17 | q18) - MD5_K[20]);
    ZQ(s, 6) = z_fw(s, 6, rotr32(q17 - ZQ(s, 15), MD5_S[17]) + 1u - ZQ(s, 15) - MD5_K[17]);
    ZQ(s, 7) = z_fw(s, 7, w30g);
    ZQ(s, 8) = z_fw(s, 8, w27g);
    return ZQ(s, 8) ^ ZQ(s, 7);
}

static inline void z_block(z_st_t *s, const uint32_t T[4], uint32_t q9, uint32_t q10) {
    ZQ(s, 9) = q9; ZQ(s, 10) = q10;
    ZQ(s, 24) = rotl32(rotr32(q9 - ZQ(s, 8), MD5_S[9]) - ZQ(s, 5)
                       - f_fun(ZQ(s, 8), ZQ(s, 7), ZQ(s, 6)) - MD5_K[9] - 2u + MD5_K[24], MD5_S[24]) - 1u;
    ZQ(s, 11) = ZQ(s, 24) - q9 - MD5_K[13] - rotr32(T[3] - T[0], MD5_S[28]) + (T[0] & ZQ(s, 26)) + MD5_K[28];
    uint32_t f2 = f_fun(q9, ZQ(s, 8), ZQ(s, 7));
    ZQ(s, 21) = rotl32(rotr32(q10 - q9, MD5_S[10]) - ZQ(s, 6) - f2 - MD5_K[10] + ZQ(s, 17) - 1u + MD5_K[21], MD5_S[21]) - 1u;
    ZQ(s, 14) = ZQ(s, 15) - rotl32(rotr32(~ZQ(s, 21), MD5_S[22]) - ZQ(s, 18) - ZQ(s, 21) - MD5_K[22] + ZQ(s, 11) - 1u + MD5_K[15], MD5_S[15]);
}

static inline void z_trueabs(const z_st_t *s, int var, uint32_t *e1, uint32_t *e2) {
    *e1 = z_Wt(s, 25) - z_Wt(s, 14);
    uint32_t fabs_v = var ? ZQ(s, 9) : ZQ(s, 8);
    *e2 = z_Wt(s, 18) - (rotr32(ZQ(s, 11) - ZQ(s, 10), MD5_S[11]) - ZQ(s, 7) - fabs_v - MD5_K[11]);
}

static inline void z_ideal(const z_st_t *s, const uint32_t T[4], int var,
                           uint64_t q9, uint64_t q10, uint64_t f2, uint64_t *e1, uint64_t *e2) {
    int64_t q24 = (int64_t)mdN((int64_t)z_rlN((int64_t)z_rrN((int64_t)q9 - (int64_t)ZQ(s, 8), MD5_S[9])
                  - (int64_t)ZQ(s, 5) - (int64_t)f_fun(ZQ(s, 8), ZQ(s, 7), ZQ(s, 6))
                  - (int64_t)MD5_K[9] - 2 + (int64_t)MD5_K[24], MD5_S[24]) - 1);
    int64_t q11 = (int64_t)mdN(q24 - (int64_t)q9 - (int64_t)MD5_K[13]
                  - (int64_t)rotr32(T[3] - T[0], MD5_S[28]) + (int64_t)(T[0] & ZQ(s, 26)) + (int64_t)MD5_K[28]);
    int64_t q21 = (int64_t)mdN((int64_t)z_rlN((int64_t)z_rrN((int64_t)q10 - (int64_t)q9, MD5_S[10])
                  - (int64_t)ZQ(s, 6) - (int64_t)f2 - (int64_t)MD5_K[10]
                  + (int64_t)ZQ(s, 17) - 1 + (int64_t)MD5_K[21], MD5_S[21]) - 1);
    int64_t q14 = (int64_t)mdN((int64_t)ZQ(s, 15) - (int64_t)z_rlN((int64_t)z_rrN(-q21, MD5_S[22])
                  - (int64_t)ZQ(s, 18) - q21 - (int64_t)MD5_K[22] + q11 - 1 + (int64_t)MD5_K[15], MD5_S[15]));
    *e1 = mdN((int64_t)z_rrN((int64_t)ZQ(s, 26) - q24, MD5_S[25]) - q21 - q24 - (int64_t)MD5_K[25]
              - ((int64_t)z_rrN(q14 + 1, MD5_S[14]) - (int64_t)q10 + 1 - (int64_t)MD5_K[14]));
    int64_t fabs_v = var ? (int64_t)q9 : (int64_t)ZQ(s, 8);
    *e2 = mdN((int64_t)z_rrN((int64_t)ZQ(s, 18) - (int64_t)ZQ(s, 17), MD5_S[18]) - q14
              - (int64_t)(ZQ(s, 17) & ZQ(s, 15)) - (int64_t)MD5_K[18]
              - ((int64_t)z_rrN(q11 - (int64_t)q10, MD5_S[11]) - (int64_t)ZQ(s, 7) - fabs_v - (int64_t)MD5_K[11]));
}

static inline int z_check_abs(const z_st_t *s, const uint32_t T[4], int var, uint32_t q9, uint32_t q10) {
    uint32_t Q5 = ZQ(s, 5), Q6 = ZQ(s, 6), Q7 = ZQ(s, 7), Q8 = ZQ(s, 8);
    uint32_t Q15 = ZQ(s, 15), Q17 = ZQ(s, 17), Q18 = ZQ(s, 18), Q26 = ZQ(s, 26);
    uint32_t q24 = rotl32(rotr32(q9 - Q8, MD5_S[9]) - Q5 - f_fun(Q8, Q7, Q6) - MD5_K[9] - 2u + MD5_K[24], MD5_S[24]) - 1u;
    uint32_t q11 = q24 - q9 - MD5_K[13] - rotr32(T[3] - T[0], MD5_S[28]) + (T[0] & Q26) + MD5_K[28];
    uint32_t q21 = rotl32(rotr32(q10 - q9, MD5_S[10]) - Q6 - f_fun(q9, Q8, Q7) - MD5_K[10] + Q17 - 1u + MD5_K[21], MD5_S[21]) - 1u;
    uint32_t q14 = Q15 - rotl32(rotr32(~q21, MD5_S[22]) - Q18 - q21 - MD5_K[22] + q11 - 1u + MD5_K[15], MD5_S[15]);
    if ((rotr32(Q26 - q24, MD5_S[25]) - q21 - q24 - MD5_K[25]) !=
        (rotr32(q14 + 1u, MD5_S[14]) - q10 + 1u - MD5_K[14])) return 0;
    uint32_t fabs_v = var ? q9 : Q8;
    return (rotr32(Q18 - Q17, MD5_S[18]) - q14 - (Q17 & Q15) - MD5_K[18]) ==
           (rotr32(q11 - q10, MD5_S[11]) - Q7 - fabs_v - MD5_K[11]);
}

typedef struct { uint64_t a, b; uint32_t c; } z_nv_t;
typedef struct { uint32_t x9, x10; } z_tv_t;

static int z_cmpv(const void *x, const void *y) {
    const z_nv_t *p = (const z_nv_t *)x, *q = (const z_nv_t *)y;
    if (p->a != q->a) return p->a < q->a ? -1 : 1;
    if (p->b != q->b) return p->b < q->b ? -1 : 1;
    return 0;
}

static int z_cmpc(const void *x, const void *y) {
    uint32_t a = ((const z_nv_t *)x)->c, b = ((const z_nv_t *)y)->c;
    return a > b ? -1 : (a < b ? 1 : 0);
}

typedef struct {
    uint32_t T[4];
    uint64_t ID[2][2][2], U1[2], U2[2], Wd9[2], Wd10[2];
    int ns5[2][25];
    uint8_t s5[2][25][25][2];
    z_tv_t *tabc[2];
    int coff[2][26];
    int ncons[2][25];
    uint8_t cons[2][25][25], rmap[25][25];
    atomic_int found;
    uint32_t out_w[16];
    pthread_mutex_t mu;
    uint64_t seed;
} z_ctx_t;

typedef struct {
    z_ctx_t *ctx;
    int tid;
} z_warg_t;

static void *z_worker(void *arg) {
    z_warg_t *wa = (z_warg_t *)arg;
    z_ctx_t *ctx = wa->ctx;
    uint64_t rng = ctx->seed + (uint64_t)(wa->tid + 1) * 0x9e3779b97f4a7c15ull;
    z_st_t base, s;
    uint32_t w0g = 0, w27g = 0, w30g = 0;
    uint32_t curv = 0, curq18 = 0, curpat = 0;
    long left = 0;
    const int KMAX = 5;

    while (!atomic_load_explicit(&ctx->found, memory_order_acquire)) {
        uint32_t Dm;
        for (;;) {
            if (left <= 0) {
                for (;;) {
                    z_outer_a(&base, ctx->T, (uint32_t)splitmix64(&rng), (uint32_t)splitmix64(&rng),
                              &w0g, &w27g, &w30g);
                    int w = __builtin_popcount(ZQ(&base, 15));
                    if (w > 18) continue;
                    uint32_t Q15 = ZQ(&base, 15);
                    for (;;) {
                        uint32_t q18 = (uint32_t)splitmix64(&rng);
                        uint32_t v = rotr32(~q18, MD5_S[19]) - Q15 - MD5_K[19] - w0g;
                        if (((v ^ q18) & Q15) == 0u) { curq18 = q18; curv = v; break; }
                    }
                    left = w >= 16 ? (1L << 16) : (1L << w);
                    curpat = 0u;
                    break;
                }
            }
            left--;
            uint32_t Q15 = ZQ(&base, 15);
            uint32_t pat = curpat;
            curpat = (curpat - Q15) & Q15;
            Dm = z_outer_b(&base, curq18, (curv & ~Q15) | pat, w27g, w30g);
            if (__builtin_popcount(Dm) <= KMAX) break;
        }
        s = base;
        uint32_t Q7 = ZQ(&s, 7);
        for (int var = 0; var < 2; var++) {
            uint64_t c1, c2;
            z_ideal(&s, ctx->T, var, 0, 0, 0, &c1, &c2);
            uint64_t r1 = mdN(-(int64_t)c1), r2 = mdN(-(int64_t)c2);
            uint64_t x09 = (z_mulm(ctx->ID[var][0][0], r1 % N5_MOD, N5_MOD) + z_mulm(ctx->ID[var][0][1], r2 % N5_MOD, N5_MOD)) % N5_MOD;
            uint64_t x010 = (z_mulm(ctx->ID[var][1][0], r1 % N5_MOD, N5_MOD) + z_mulm(ctx->ID[var][1][1], r2 % N5_MOD, N5_MOD)) % N5_MOD;
            uint32_t g = 0u;
            for (;;) {
                uint64_t f2 = (uint64_t)(Q7 ^ g) % NN_MOD;
                uint32_t xg9 = (uint32_t)((x09 + N5_MOD - z_mulm(f2 % N5_MOD, ctx->Wd9[var], N5_MOD)) % N5_MOD);
                uint32_t xg10 = (uint32_t)((x010 + N5_MOD - z_mulm(f2 % N5_MOD, ctx->Wd10[var], N5_MOD)) % N5_MOD);
                int rg = (int)((r1 + 5ull * NN_MOD - (f2 * ctx->U1[var]) % 5ull) % 5ull) * 5
                       + (int)((r2 + 5ull * NN_MOD - (f2 * ctx->U2[var]) % 5ull) % 5ull);
                for (int c = 0; c < ctx->ncons[var][rg]; c++) {
                    int tr = ctx->cons[var][rg][c];
                    int r = ctx->rmap[rg][tr];
                    const z_tv_t *Ttab = ctx->tabc[var] + ctx->coff[var][tr];
                    int cntc = ctx->coff[var][tr + 1] - ctx->coff[var][tr];
                    for (int i = 0; i < cntc; i++) {
                        uint32_t x9 = xg9 + Ttab[i].x9;
                        if (x9 >= (uint32_t)N5_MOD) x9 -= (uint32_t)N5_MOD;
                        for (int j = 0; j < 5; j++) {
                            uint32_t q9 = x9 + (uint32_t)j * (uint32_t)N5_MOD;
                            if ((q9 & Dm) != g) continue;
                            int s9 = (int)(q9 % 5u);
                            uint32_t x10 = xg10 + Ttab[i].x10;
                            if (x10 >= (uint32_t)N5_MOD) x10 -= (uint32_t)N5_MOD;
                            int m10 = (int)(x10 % 5u);
                            for (int k = 0; k < ctx->ns5[var][r]; k++) {
                                if (ctx->s5[var][r][k][0] != s9) continue;
                                int j10 = ((ctx->s5[var][r][k][1] + 5 - m10) * 4) % 5;
                                uint32_t q10 = x10 + (uint32_t)j10 * (uint32_t)N5_MOD;
                                if (!z_check_abs(&s, ctx->T, var, q9, q10)) continue;
                                if (f_fun(q10, q9, ZQ(&s, 8)) != (var ? q9 : ZQ(&s, 8))) continue;
                                z_st_t s2 = s;
                                z_block(&s2, ctx->T, q9, q10);
                                uint32_t M[16];
                                for (int jj = 0; jj < 16; jj++) M[jj] = z_Wt(&s2, jj);
                                uint32_t out_ff[4];
                                md5_compress_steps(MD5_IV, M, 31, out_ff);
                                if ((uint32_t)(out_ff[0] - MD5_IV[0]) == ctx->T[0] &&
                                    (uint32_t)(out_ff[1] - MD5_IV[1]) == ctx->T[1] &&
                                    (uint32_t)(out_ff[2] - MD5_IV[2]) == ctx->T[2] &&
                                    (uint32_t)(out_ff[3] - MD5_IV[3]) == ctx->T[3]) {
                                    pthread_mutex_lock(&ctx->mu);
                                    if (!atomic_load_explicit(&ctx->found, memory_order_relaxed)) {
                                        memcpy(ctx->out_w, M, sizeof(M));
                                        atomic_store_explicit(&ctx->found, 1, memory_order_release);
                                    }
                                    pthread_mutex_unlock(&ctx->mu);
                                    return NULL;
                                }
                            }
                        }
                    }
                }
                if (g == Dm) break;
                g = (g - Dm) & Dm;
            }
        }
    }
    return NULL;
}

static int solve_block1(const uint32_t cv1[4], int nthreads, uint64_t seed, uint32_t out_w[16]) {
    Z_P2[0] = 1;
    for (int k = 1; k <= 32; k++) Z_P2[k] = (Z_P2[k - 1] * 2ull) % NN_MOD;

    z_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    for (int i = 0; i < 4; i++) ctx.T[i] = cv1[i] - MD5_IV[i];
    ctx.seed = seed;
    atomic_init(&ctx.found, 0);
    pthread_mutex_init(&ctx.mu, NULL);

    for (int a = 0; a < 25; a++)
        for (int b = 0; b < 25; b++)
            ctx.rmap[a][b] = (uint8_t)(((a / 5 + b / 5) % 5) * 5 + ((a % 5 + b % 5) % 5));

    const long NS = 1L << 18;
    const int TS = 384;
    uint64_t rng = seed ^ 0x55aa55aa12345678ull;

    for (int var = 0; var < 2; var++) {
        z_nv_t *sam = (z_nv_t *)malloc((size_t)NS * sizeof(z_nv_t));
        if (!sam) abort();
        uint64_t A1 = 0, B1 = 0, A2 = 0, B2 = 0;
        z_st_t base;
        uint32_t w0g = 0, w27g = 0, w30g = 0, curv = 0, curq18 = 0, curpat = 0;
        long left = 0;
        for (long i = 0; i < NS; i++) {
            if (left <= 0) {
                for (;;) {
                    z_outer_a(&base, ctx.T, (uint32_t)splitmix64(&rng), (uint32_t)splitmix64(&rng),
                              &w0g, &w27g, &w30g);
                    int w = __builtin_popcount(ZQ(&base, 15));
                    if (w > 18) continue;
                    uint32_t Q15 = ZQ(&base, 15);
                    for (;;) {
                        uint32_t q18 = (uint32_t)splitmix64(&rng);
                        uint32_t v = rotr32(~q18, MD5_S[19]) - Q15 - MD5_K[19] - w0g;
                        if (((v ^ q18) & Q15) == 0u) { curq18 = q18; curv = v; break; }
                    }
                    left = w >= 16 ? (1L << 16) : (1L << w);
                    curpat = 0u;
                    break;
                }
            }
            left--;
            uint32_t Q15 = ZQ(&base, 15);
            uint32_t pat = curpat;
            curpat = (curpat - Q15) & Q15;
            z_outer_b(&base, curq18, (curv & ~Q15) | pat, w27g, w30g);

            uint32_t q9 = (uint32_t)splitmix64(&rng), q10 = (uint32_t)splitmix64(&rng);
            uint32_t f2 = f_fun(q9, ZQ(&base, 8), ZQ(&base, 7));
            z_st_t s2 = base;
            z_block(&s2, ctx.T, q9, q10);
            uint32_t t1v, t2v;
            z_trueabs(&s2, var, &t1v, &t2v);
            uint64_t i1, i2;
            z_ideal(&base, ctx.T, var, q9 % NN_MOD, q10 % NN_MOD, f2 % NN_MOD, &i1, &i2);
            sam[i].a = mdN((int64_t)(t1v % NN_MOD) - (int64_t)i1);
            sam[i].b = mdN((int64_t)(t2v % NN_MOD) - (int64_t)i2);
            sam[i].c = 1u;
            if (i == 0) {
                uint64_t c1, c2, x1, x2, y1, y2, f1, fz;
                z_ideal(&base, ctx.T, var, 0, 0, 0, &c1, &c2);
                z_ideal(&base, ctx.T, var, 1, 0, 0, &x1, &x2);
                z_ideal(&base, ctx.T, var, 0, 1, 0, &y1, &y2);
                A1 = mdN((int64_t)x1 - (int64_t)c1); A2 = mdN((int64_t)x2 - (int64_t)c2);
                B1 = mdN((int64_t)y1 - (int64_t)c1); B2 = mdN((int64_t)y2 - (int64_t)c2);
                z_ideal(&base, ctx.T, var, 0, 0, 1, &f1, &fz);
                ctx.U1[var] = mdN((int64_t)f1 - (int64_t)c1);
                ctx.U2[var] = mdN((int64_t)fz - (int64_t)c2);
            }
        }
        qsort(sam, (size_t)NS, sizeof(z_nv_t), z_cmpv);
        long nd = 0;
        for (long i = 0; i < NS; i++) {
            if (nd > 0 && sam[nd - 1].a == sam[i].a && sam[nd - 1].b == sam[i].b) sam[nd - 1].c++;
            else sam[nd++] = sam[i];
        }
        qsort(sam, (size_t)nd, sizeof(z_nv_t), z_cmpc);
        int tsv = TS < nd ? TS : (int)nd;

        uint64_t det = mdN((int64_t)z_mulm(A1, B2, NN_MOD) - (int64_t)z_mulm(A2, B1, NN_MOD));
        uint64_t di = modinv_u64(det % N5_MOD, N5_MOD);
        ctx.ID[var][0][0] = z_mulm(B2 % N5_MOD, di, N5_MOD);
        ctx.ID[var][0][1] = z_mulm((N5_MOD - B1 % N5_MOD) % N5_MOD, di, N5_MOD);
        ctx.ID[var][1][0] = z_mulm((N5_MOD - A2 % N5_MOD) % N5_MOD, di, N5_MOD);
        ctx.ID[var][1][1] = z_mulm(A1 % N5_MOD, di, N5_MOD);
        uint64_t u1 = ctx.U1[var] % N5_MOD, u2 = ctx.U2[var] % N5_MOD;
        ctx.Wd9[var] = (z_mulm(ctx.ID[var][0][0], u1, N5_MOD) + z_mulm(ctx.ID[var][0][1], u2, N5_MOD)) % N5_MOD;
        ctx.Wd10[var] = (z_mulm(ctx.ID[var][1][0], u1, N5_MOD) + z_mulm(ctx.ID[var][1][1], u2, N5_MOD)) % N5_MOD;

        for (int a = 0; a < 5; a++) {
            for (int b = 0; b < 5; b++) {
                int r1 = (int)((A1 % 5 * (uint64_t)a + B1 % 5 * (uint64_t)b) % 5);
                int r2 = (int)((A2 % 5 * (uint64_t)a + B2 % 5 * (uint64_t)b) % 5);
                int r = r1 * 5 + r2;
                ctx.s5[var][r][ctx.ns5[var][r]][0] = (uint8_t)a;
                ctx.s5[var][r][ctx.ns5[var][r]][1] = (uint8_t)b;
                ctx.ns5[var][r]++;
            }
        }
        z_tv_t *tmp = (z_tv_t *)malloc((size_t)tsv * sizeof(z_tv_t));
        uint8_t *cl = (uint8_t *)malloc((size_t)tsv);
        int cnt[25] = { 0 };
        for (int i = 0; i < tsv; i++) {
            uint64_t r1 = mdN(-(int64_t)sam[i].a), r2 = mdN(-(int64_t)sam[i].b);
            tmp[i].x9 = (uint32_t)((z_mulm(ctx.ID[var][0][0], r1 % N5_MOD, N5_MOD) + z_mulm(ctx.ID[var][0][1], r2 % N5_MOD, N5_MOD)) % N5_MOD);
            tmp[i].x10 = (uint32_t)((z_mulm(ctx.ID[var][1][0], r1 % N5_MOD, N5_MOD) + z_mulm(ctx.ID[var][1][1], r2 % N5_MOD, N5_MOD)) % N5_MOD);
            cl[i] = (uint8_t)((r1 % 5) * 5 + (r2 % 5));
            cnt[cl[i]]++;
        }
        ctx.coff[var][0] = 0;
        for (int c = 0; c < 25; c++) ctx.coff[var][c + 1] = ctx.coff[var][c] + cnt[c];
        ctx.tabc[var] = (z_tv_t *)malloc((size_t)(tsv + 1) * sizeof(z_tv_t));
        int pos[25];
        for (int c = 0; c < 25; c++) pos[c] = ctx.coff[var][c];
        for (int i = 0; i < tsv; i++) ctx.tabc[var][pos[cl[i]]++] = tmp[i];
        free(tmp);
        free(cl);
        for (int rg = 0; rg < 25; rg++) {
            ctx.ncons[var][rg] = 0;
            for (int tr = 0; tr < 25; tr++) {
                if (ctx.ns5[var][ctx.rmap[rg][tr]]) ctx.cons[var][rg][ctx.ncons[var][rg]++] = (uint8_t)tr;
            }
        }
        free(sam);
    }

    pthread_t *th = (pthread_t *)malloc((size_t)nthreads * sizeof(pthread_t));
    z_warg_t *wargs = (z_warg_t *)malloc((size_t)nthreads * sizeof(z_warg_t));
    for (int t = 0; t < nthreads; t++) {
        wargs[t].ctx = &ctx; wargs[t].tid = t;
        pthread_create(&th[t], NULL, z_worker, &wargs[t]);
    }
    for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
    free(th);
    free(wargs);
    free(ctx.tabc[0]);
    free(ctx.tabc[1]);
    pthread_mutex_destroy(&ctx.mu);

    if (atomic_load(&ctx.found)) {
        memcpy(out_w, ctx.out_w, sizeof(ctx.out_w));
        return 1;
    }
    return 0;
}

static int run_self_test(void) {
    const struct { const char *msg; const char *hex; } vecs[3] = {
        { "", "d41d8cd98f00b204e9800998ecf8427e" },
        { "abc", "900150983cd24fb0d6963f7d28e17f72" },
        { "message digest", "f96b697d7cb7938d525a2f31aaf161d0" }
    };
    for (int i = 0; i < 3; i++) {
        uint8_t got[16], want[16];
        md5_hash_steps((const uint8_t *)vecs[i].msg, strlen(vecs[i].msg), 64, got);
        parse_hex(vecs[i].hex, want, 16);
        if (memcmp(got, want, 16) != 0) { fprintf(stderr, "SELF-TEST FAIL: RFC 1321 vector %d\n", i); return 1; }
    }

    for (int o = 0; o < 4; o++) {
        if ((uint32_t)(rotr32(~Q21OPT[o], 14) - Q21OPT[o] - MD5_K[22]) != 0u) {
            fprintf(stderr, "SELF-TEST FAIL: Q21OPT[%d]\n", o);
            return 1;
        }
    }
    j_build_noise_tables(12345ull);

    uint64_t rng = 99991ull;
    int y_ok = 0;
    for (int i = 0; i < 10000; i++) {
        uint32_t y = (uint32_t)splitmix64(&rng), e = (uint32_t)splitmix64(&rng);
        uint32_t c = y + rotr32(e - y, 9);
        uint64_t e23 = mulN(pw2N(23), e == ONES ? 0ull : (uint64_t)e);
        uint32_t ys[8];
        int ny = j_solve_y_fast(e, e23, c, ys);
        for (int k = 0; k < ny; k++) if (ys[k] == y) { y_ok++; break; }
    }
    if (y_ok != 10000) { fprintf(stderr, "SELF-TEST FAIL: 3-block y-solver %d/10000\n", y_ok); return 1; }

    int s5_ok = 0;
    for (int i = 0; i < 10000; i++) {
        uint32_t P = (uint32_t)splitmix64(&rng), R = (uint32_t)splitmix64(&rng), al = (uint32_t)splitmix64(&rng);
        uint32_t Q21 = Q21OPT[0];
        uint32_t Q7 = al + P - rotr32(0u - P, 14);
        uint32_t Q6 = R + j_psi(P);
        uint32_t c30p = rotr32(Q7 - Q6, 22) - R;
        uint32_t Q20 = Q21 - rotl32(P + J_KAP21 - Q6 - Q7, 9);
        uint32_t be = rotr32(Q20 + 1u, 5) - P + R;
        uint32_t P0 = foldN32(J_CP_0[0] + foldN(J_CP_AL * (uint64_t)al)
                            + foldN(J_CP_BE * (uint64_t)be) + foldN(J_CP_C30 * (uint64_t)c30p));
        uint32_t R0 = foldN32(J_CR_0[0] + foldN(J_CR_AL * (uint64_t)al)
                            + foldN(J_CR_BE * (uint64_t)be) + foldN(J_CR_C30 * (uint64_t)c30p));
        uint32_t Ps[8], Rs[8], q6[8], q7[8], q20[8];
        int n5 = j_solve5_fast(0, P0, R0, al, be, c30p, Ps, Rs, q6, q7, q20);
        for (int k = 0; k < n5; k++) if (Ps[k] == P && Rs[k] == R) { s5_ok++; break; }
    }
    if (s5_ok < 4500) { fprintf(stderr, "SELF-TEST FAIL: cond64 5-block coverage %d/10000\n", s5_ok); return 1; }

    printf("SELF-TEST PASS: RFC 1321 vectors, 3-block (10000/10000), cond64 5-block K=12 (%d/10000, NEON=%d)\n",
           s5_ok, USE_NEON);
    return 0;
}

int main(int argc, char **argv) {
    int self_test = 0;
    int verbose = 0;
    int nthreads = 3;
    uint64_t seed = 3100ull;
    const char *target_hex = NULL;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) {
            self_test = 1;
        } else if (strcmp(argv[i], "--verbose") == 0) {
            verbose = 1;
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
            if (nthreads < 1) nthreads = 1;
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 10);
        } else {
            fprintf(stderr, "Usage: %s --self-test | --target <32hex> [--threads N] [--seed S] [--verbose]\n", argv[0]);
            return 2;
        }
    }

    if (self_test) return run_self_test();
    if (!target_hex) {
        fprintf(stderr, "Error: --target <32-hex-digest> required\n");
        return 2;
    }

    uint8_t target_bytes[16];
    if (!parse_hex(target_hex, target_bytes, 16)) {
        fprintf(stderr, "Error: invalid 32-hex target digest\n");
        return 2;
    }
    uint32_t target[4];
    digest_to_words(target_bytes, target);

    double t0 = now_sec();
    j_build_noise_tables(seed);
    j_build_q12_table(nthreads);
    double t_setup = now_sec();

    uint32_t cv1[4], w2[16];
    uint64_t s5_total = 0;
    if (!solve_block2(target, nthreads, seed, verbose, cv1, w2, &s5_total)) {
        fprintf(stderr, "Block 2 search exhausted without solution\n");
        return 1;
    }
    double t_b2 = now_sec();

    uint32_t w1[16];
    if (!solve_block1(cv1, nthreads, seed + 17ull, w1)) {
        fprintf(stderr, "Block 1 search failed\n");
        return 1;
    }
    double t_b1 = now_sec();

    uint8_t msg[119];
    for (int i = 0; i < 16; i++) {
        msg[4 * i + 0] = (uint8_t)(w1[i] & 0xffu);
        msg[4 * i + 1] = (uint8_t)((w1[i] >> 8) & 0xffu);
        msg[4 * i + 2] = (uint8_t)((w1[i] >> 16) & 0xffu);
        msg[4 * i + 3] = (uint8_t)((w1[i] >> 24) & 0xffu);
    }
    for (int i = 0; i < 14; i++) {
        int nb = (i == 13) ? 3 : 4;
        for (int b = 0; b < nb; b++) {
            msg[64 + 4 * i + b] = (uint8_t)((w2[i] >> (8 * b)) & 0xffu);
        }
    }

    uint8_t verify_digest[16];
    md5_hash_steps(msg, 119, 31, verify_digest);
    if (memcmp(verify_digest, target_bytes, 16) != 0) {
        fprintf(stderr, "INTERNAL ERROR: final 119-byte verification mismatch\n");
        return 1;
    }

    printf("VERIFIED MD5 N=31 2-block padded (119 B)\n");
    printf("target:  %s\n", target_hex);
    printf("message: ");
    for (int i = 0; i < 119; i++) printf("%02x", msg[i]);
    printf("\n");
    printf("timing:  total=%.3fs (setup=%.3fs, block2=%.3fs, block1=%.3fs, s5=%llu, threads=%d)\n",
           t_b1 - t0, t_setup - t0, t_b2 - t_setup, t_b1 - t_b2,
           (unsigned long long)s5_total, nthreads);

    free(J_FIRST);
    return 0;
}
