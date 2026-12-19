/*
 * Standalone C11 preimage solver for 19-step FIPS 180-4 SHA-256 (2-block padded, 119 bytes).
 *
 * Method (two-register (A, E) decoupling + Maj/Ch collapse + exact (A4 & ~A3 == 0)
 *         cancellation + H(x) = sigma0(x) - x lookup table):
 *   Canonical registers A[-3..19], E[-3..19] satisfy:
 *     E[j] = A[j] + A[j-4] - Sigma0(A[j-1]) - Maj(A[j-1], A[j-2], A[j-3]),
 *     W[i] = A[i+1] - Sigma0(A[i]) - Maj(A[i], A[i-1], A[i-2])
 *            - E[i-3] - Sigma1(E[i]) - Ch(E[i], E[i-1], E[i-2]) - K[i].
 *
 *   Setting A[5] = A[6] = 0 and solving A[9], A[10] linearly for E[9] = E[10] = 0xFFFFFFFF:
 *     - W[11] = C11 - A[4] (exact),
 *     - W[10] = C10 - A[3] (exact, via A[5]=A[6]=0 killing A[4] in E[7] and E[10]=~0 killing E[8]),
 *     - W[9]  = C9  - A[2] - A[4] + (A[4] & A[3]), which reduces EXACTLY to C9 - A[2] whenever
 *       (A[4] & ~A[3]) == 0 (probability (3/4)^32 = 2^-13.28, zero carries).
 *
 *   Under this cancellation, eq16, eq17, eq18 decouple into three sequential inversions of
 *   H(x) = sigma0(x) - x (mod 2^32):
 *     eq16: H(W[1]) = K16 - W[0](A[1]) + g1(A[1])           -> W[1], A[2] = W[1] + g1
 *     eq17: H(W[2]) = K17 - W[1]       + g2(A[1], A[2])     -> W[2], A[3] = W[2] + g2
 *     eq18: H(W[3]) = K18 - W[2]       + g3(A[1], A[2], A[3]) -> W[3], A[4] = W[3] + g3
 *   followed by the exact check (A[4] & ~A[3]) == 0.
 *
 *   Phase 1 (Block 2, FreeCV -> T, exact 119-byte padding W[13]&0xFF=0x80, W[14]=0, W[15]=952):
 *     A[14]&0xFF, A[15], A[16] solve linearly from padding; CV1 = T - state_19.
 *   Phase 2 (Block 1, FIPS 180-4 IV -> CV1, unpadded 64 bytes):
 *     Backward E-peel fixes A[15..12]; same decoupled solver recovers W0[0..15].
 *
 * Build:
 *   cc -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread sha256_n19.c -o sha256_n19
 *
 * Usage:
 *   ./sha256_n19 --self-test
 *   ./sha256_n19 <64-hex-target> [--threads T] [--seed S] [--tab-bits B]
 */

#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <inttypes.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const uint32_t SHA256_IV[8] = {
    0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
    0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u
};

static const uint32_t SHA256_K[64] = {
    0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u,
    0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
    0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u,
    0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
    0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu,
    0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
    0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u,
    0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
    0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u,
    0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
    0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u,
    0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
    0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u,
    0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
    0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u,
    0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u
};

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}

static inline uint32_t S0(uint32_t x) {
    return rotr32(x, 2) ^ rotr32(x, 13) ^ rotr32(x, 22);
}

static inline uint32_t S1(uint32_t x) {
    return rotr32(x, 6) ^ rotr32(x, 11) ^ rotr32(x, 25);
}

static inline uint32_t s0(uint32_t x) {
    return rotr32(x, 7) ^ rotr32(x, 18) ^ (x >> 3);
}

static inline uint32_t s1(uint32_t x) {
    return rotr32(x, 17) ^ rotr32(x, 19) ^ (x >> 10);
}

static inline uint32_t ch32(uint32_t x, uint32_t y, uint32_t z) {
    return (x & y) ^ ((~x) & z);
}

static inline uint32_t maj32(uint32_t x, uint32_t y, uint32_t z) {
    return (x & y) ^ (x & z) ^ (y & z);
}

static inline uint32_t H_map(uint32_t x) {
    return s0(x) - x;
}

static double wall_seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static void sha256_compress_steps(const uint32_t cv[8], const uint32_t w16[16], int steps, uint32_t out[8]) {
    uint32_t W[64];
    for (int i = 0; i < 16; i++) W[i] = w16[i];
    for (int i = 16; i < steps; i++) {
        W[i] = s1(W[i - 2]) + W[i - 7] + s0(W[i - 15]) + W[i - 16];
    }
    uint32_t a = cv[0], b = cv[1], c = cv[2], d = cv[3];
    uint32_t e = cv[4], f = cv[5], g = cv[6], h = cv[7];
    for (int i = 0; i < steps; i++) {
        uint32_t t1 = h + S1(e) + ch32(e, f, g) + SHA256_K[i] + W[i];
        uint32_t t2 = S0(a) + maj32(a, b, c);
        h = g; g = f; f = e; e = d + t1;
        d = c; c = b; b = a; a = t1 + t2;
    }
    out[0] = cv[0] + a; out[1] = cv[1] + b; out[2] = cv[2] + c; out[3] = cv[3] + d;
    out[4] = cv[4] + e; out[5] = cv[5] + f; out[6] = cv[6] + g; out[7] = cv[7] + h;
}

static void sha256_full_hash_steps(const uint8_t *msg, size_t len, int steps, uint32_t out[8]) {
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, len);
    buf[len] = 0x80u;
    size_t nblocks = (len + 9 <= 64) ? 1 : 2;
    uint64_t bitlen = (uint64_t)len * 8u;
    size_t total = nblocks * 64;
    for (int i = 0; i < 8; i++) {
        buf[total - 1 - i] = (uint8_t)(bitlen >> (8 * i));
    }
    uint32_t cv[8];
    memcpy(cv, SHA256_IV, sizeof(cv));
    for (size_t b = 0; b < nblocks; b++) {
        uint32_t w[16];
        for (int i = 0; i < 16; i++) {
            size_t off = b * 64 + (size_t)i * 4;
            w[i] = ((uint32_t)buf[off] << 24) | ((uint32_t)buf[off + 1] << 16) |
                   ((uint32_t)buf[off + 2] << 8) | (uint32_t)buf[off + 3];
        }
        uint32_t nxt[8];
        sha256_compress_steps(cv, w, steps, nxt);
        memcpy(cv, nxt, sizeof(cv));
    }
    memcpy(out, cv, sizeof(cv));
}

/* ============================================================================
 * Direct-mapped lookup table for H(x) = s0(x) - x
 * Default: 2^27 entries (512 MB), 2.5 * 2^27 inserts (~91.8% bucket fill).
 * ============================================================================ */

static uint32_t *build_H_table(unsigned bits, uint32_t *out_mask) {
    size_t sz = (size_t)1u << bits;
    uint32_t mask = (uint32_t)(sz - 1u);
    uint32_t *tab = (uint32_t *)calloc(sz, sizeof(uint32_t));
    if (!tab) return NULL;
    uint64_t total = (uint64_t)sz * 5u / 2u;
    if (total > (1ULL << 32)) total = (1ULL << 32);
    uint32_t x = 0x243F6A88u;
    for (uint64_t i = 0; i < total; i++) {
        x += 0x9E3779B1u;
        uint32_t y = H_map(x);
        tab[y & mask] = x;
    }
    *out_mask = mask;
    return tab;
}

/* ============================================================================
 * Shared 19-step decoupled inner-loop solver (used by both Block 2 and Block 1)
 * ============================================================================ */

static inline uint32_t calc_E19(const uint32_t A[23], int j) {
    return A[j + 3] + A[j - 1] - S0(A[j + 2]) - maj32(A[j + 2], A[j + 1], A[j]);
}

static inline uint32_t calc_W19(const uint32_t A[23], const uint32_t E[23], int i) {
    return A[i + 4] - S0(A[i + 3]) - maj32(A[i + 3], A[i + 2], A[i + 1])
           - E[i] - S1(E[i + 3]) - ch32(E[i + 3], E[i + 2], E[i + 1]) - SHA256_K[i];
}

typedef struct {
    uint32_t CV[8];
    uint32_t T[8];
    uint32_t A[23]; /* A[k+3] = A_k for k in -3..19 */
    uint32_t E[23]; /* E[k+3] = E_k for k in -3..19 */
    uint32_t K16, K17, K18;
    uint32_t c_W0, c_E1, c_g1, c_g2, c_g3;
    bool check_pad;
    const uint32_t *htab;
    uint32_t hmask;
    atomic_int *found;
    atomic_uint_fast64_t *tested;
    int tid, nthreads;
    uint32_t out_w[16];
    bool hit;
} N19Ctx;

static void n19_finalize_ctx(N19Ctx *ctx) {
    const uint32_t *A = ctx->A;
    const uint32_t *E = ctx->E;

    uint32_t W14 = calc_W19(A, E, 14);
    uint32_t W15 = calc_W19(A, E, 15);
    uint32_t W16 = calc_W19(A, E, 16);
    uint32_t W17 = calc_W19(A, E, 17);
    uint32_t W18 = calc_W19(A, E, 18);

    /* A[5]=A[8]=0, A[6]=A[9]=0, E[9]=E[12]=~0, E[10]=E[13]=~0 */
    uint32_t C_E8 = A[11] - S0(A[10]); /* A[8] - S0(A[7]) */
    uint32_t C11 = A[15] - S0(A[14]) - maj32(A[14], A[13], A[12])
                   - C_E8 - S1(E[14]) - ch32(E[14], E[13], E[12]) - SHA256_K[11];
    uint32_t C10 = A[14] - S0(A[13]) - maj32(A[13], A[12], A[11])
                   - A[10] - S1(E[13]) - E[12] - SHA256_K[10];
    uint32_t C9  = A[13] - S0(A[12]) - maj32(A[12], A[11], A[10])
                   - S1(E[12]) - C_E8 - SHA256_K[9];

    ctx->K16 = W16 - s1(W14) - C9;
    ctx->K17 = W17 - s1(W15) - C10;
    ctx->K18 = W18 - s1(W16) - C11;

    ctx->c_W0 = 0u - S0(A[3]) - maj32(A[3], A[2], A[1])
                - E[0] - S1(E[3]) - ch32(E[3], E[2], E[1]) - SHA256_K[0];
    ctx->c_E1 = A[0] - S0(A[3]) - maj32(A[3], A[2], A[1]);
    ctx->c_g1 = E[1] + SHA256_K[1];
    ctx->c_g2 = E[2] + SHA256_K[2];
    ctx->c_g3 = E[3] + SHA256_K[3];
}

static void n19_prepare_block2(N19Ctx *ctx, const uint32_t T[8], uint64_t *rng) {
    memset(ctx, 0, sizeof(*ctx));
    memcpy(ctx->T, T, sizeof(ctx->T));
    ctx->check_pad = true;
    uint32_t *A = ctx->A;
    uint32_t *E = ctx->E;

    A[8] = 0u; /* A[5] = 0 */
    A[9] = 0u; /* A[6] = 0 */
    A[10] = (uint32_t)splitmix64(rng); /* A[7] */
    A[11] = (uint32_t)splitmix64(rng); /* A[8] */
    /* E[9] = ~0 -> A[9] */
    A[12] = 0xFFFFFFFFu + S0(A[11]) + maj32(A[11], A[10], 0u);
    /* E[10] = ~0 -> A[10] */
    A[13] = 0xFFFFFFFFu + S0(A[12]) + maj32(A[12], A[11], A[10]);
    A[14] = (uint32_t)splitmix64(rng); /* A[11] */
    A[15] = (uint32_t)splitmix64(rng); /* A[12] */
    A[16] = (uint32_t)splitmix64(rng); /* A[13] */
    for (int j = 9; j <= 13; j++) E[j + 3] = calc_E19(A, j);

    /* W[13] & 0xFF == 0x80 -> A[14] & 0xFF */
    uint32_t w13_no_a14 = 0u - S0(A[16]) - maj32(A[16], A[15], A[14])
                          - E[13] - S1(E[16]) - ch32(E[16], E[15], E[14]) - SHA256_K[13];
    uint32_t a14_hi = (uint32_t)(splitmix64(rng) & 0xFFFFFFu);
    A[17] = (a14_hi << 8) | ((0x80u - w13_no_a14) & 0xFFu);
    E[17] = calc_E19(A, 14);

    /* W[14] == 0 -> A[15] */
    A[18] = S0(A[17]) + maj32(A[17], A[16], A[15])
            + E[14] + S1(E[17]) + ch32(E[17], E[16], E[15]) + SHA256_K[14];
    E[18] = calc_E19(A, 15);

    /* W[15] == 952 -> A[16] */
    A[19] = 952u + S0(A[18]) + maj32(A[18], A[17], A[16])
            + E[15] + S1(E[18]) + ch32(E[18], E[17], E[16]) + SHA256_K[15];
    E[19] = calc_E19(A, 16);

    A[20] = (uint32_t)splitmix64(rng); /* A[17] */
    A[21] = (uint32_t)splitmix64(rng); /* A[18] */
    A[22] = (uint32_t)splitmix64(rng); /* A[19] */
    E[20] = calc_E19(A, 17);
    E[21] = calc_E19(A, 18);
    E[22] = calc_E19(A, 19);

    /* Feed-forward determines CV1 = (A[0..-3], E[0..-3]) */
    for (int k = 0; k < 4; k++) {
        A[3 - k] = T[k] - A[22 - k];
        E[3 - k] = T[4 + k] - E[22 - k];
        ctx->CV[k]     = A[3 - k];
        ctx->CV[4 + k] = E[3 - k];
    }
    n19_finalize_ctx(ctx);
}

static void n19_prepare_block1(N19Ctx *ctx, const uint32_t CV1[8], uint64_t *rng) {
    memset(ctx, 0, sizeof(*ctx));
    memcpy(ctx->CV, SHA256_IV, sizeof(ctx->CV));
    memcpy(ctx->T, CV1, sizeof(ctx->T));
    ctx->check_pad = false;
    uint32_t *A = ctx->A;
    uint32_t *E = ctx->E;

    for (int k = 0; k < 4; k++) {
        A[3 - k] = SHA256_IV[k];
        E[3 - k] = SHA256_IV[4 + k];
        A[22 - k] = CV1[k] - SHA256_IV[k];
        E[22 - k] = CV1[4 + k] - SHA256_IV[4 + k];
    }
    /* Backward E-peel fixes A[15..12] (indices 18..15) */
    for (int i = 18; i >= 15; i--) {
        A[i] = E[i + 4] - A[i + 4] + S0(A[i + 3]) + maj32(A[i + 3], A[i + 2], A[i + 1]);
    }
    A[8] = 0u; /* A[5] = 0 */
    A[9] = 0u; /* A[6] = 0 */
    A[10] = (uint32_t)splitmix64(rng); /* A[7] */
    A[11] = (uint32_t)splitmix64(rng); /* A[8] */
    A[12] = 0xFFFFFFFFu + S0(A[11]) + maj32(A[11], A[10], 0u);
    A[13] = 0xFFFFFFFFu + S0(A[12]) + maj32(A[12], A[11], A[10]);
    A[14] = (uint32_t)splitmix64(rng); /* A[11] */
    for (int j = 9; j <= 15; j++) E[j + 3] = calc_E19(A, j);
    n19_finalize_ctx(ctx);
}

#define PREF_DIST 16u

static void *n19_worker(void *arg) {
    N19Ctx *ctx = (N19Ctx *)arg;
    const uint32_t *htab = ctx->htab;
    const uint32_t hmask = ctx->hmask;
    const uint32_t A0 = ctx->A[3], Am1 = ctx->A[2], Am2 = ctx->A[1];
    const uint32_t E0 = ctx->E[3], Em1 = ctx->E[2];
    const uint32_t K16 = ctx->K16, K17 = ctx->K17, K18 = ctx->K18;
    const uint32_t c_W0 = ctx->c_W0, c_E1 = ctx->c_E1;
    const uint32_t c_g1 = ctx->c_g1, c_g2 = ctx->c_g2, c_g3 = ctx->c_g3;

    uint64_t total = 1ULL << 32;
    uint64_t chunk = (total + (uint64_t)ctx->nthreads - 1u) / (uint64_t)ctx->nthreads;
    uint64_t lo = (uint64_t)ctx->tid * chunk;
    uint64_t hi = lo + chunk;
    if (hi > total) hi = total;

    /* Small ring buffer to prefetch DRAM table lookups PREF_DIST steps ahead */
    uint32_t buf_a1[PREF_DIST], buf_e1[PREF_DIST], buf_s0m[PREF_DIST], buf_g1[PREF_DIST], buf_y1[PREF_DIST];

    uint64_t local_cnt = 0;
    uint64_t fill_end = lo + PREF_DIST;
    if (fill_end > hi) fill_end = hi;
    for (uint64_t it = lo; it < fill_end; it++) {
        uint32_t slot = (uint32_t)(it - lo);
        uint32_t a1 = (uint32_t)it;
        uint32_t w0 = a1 + c_W0;
        uint32_t e1 = a1 + c_E1;
        uint32_t s0m = S0(a1) + maj32(a1, A0, Am1);
        uint32_t g1 = s0m + S1(e1) + ch32(e1, E0, Em1) + c_g1;
        uint32_t y1 = K16 - w0 + g1;
        buf_a1[slot] = a1; buf_e1[slot] = e1; buf_s0m[slot] = s0m; buf_g1[slot] = g1; buf_y1[slot] = y1;
        __builtin_prefetch(&htab[y1 & hmask], 0, 0);
    }

    for (uint64_t iter = lo; iter < hi; iter++) {
        if ((local_cnt & 0xFFFFu) == 0u && atomic_load_explicit(ctx->found, memory_order_relaxed)) {
            break;
        }
        uint32_t slot = (uint32_t)((iter - lo) & (PREF_DIST - 1u));
        uint32_t a1  = buf_a1[slot];
        uint32_t e1  = buf_e1[slot];
        uint32_t s0m = buf_s0m[slot];
        uint32_t g1  = buf_g1[slot];
        uint32_t y1  = buf_y1[slot];

        /* Enqueue next prefetch */
        uint64_t nxt = iter + PREF_DIST;
        if (nxt < hi) {
            uint32_t na1 = (uint32_t)nxt;
            uint32_t nw0 = na1 + c_W0;
            uint32_t ne1 = na1 + c_E1;
            uint32_t ns0m = S0(na1) + maj32(na1, A0, Am1);
            uint32_t ng1 = ns0m + S1(ne1) + ch32(ne1, E0, Em1) + c_g1;
            uint32_t ny1 = K16 - nw0 + ng1;
            buf_a1[slot] = na1; buf_e1[slot] = ne1; buf_s0m[slot] = ns0m; buf_g1[slot] = ng1; buf_y1[slot] = ny1;
            __builtin_prefetch(&htab[ny1 & hmask], 0, 0);
        }

        local_cnt++;
        uint32_t w1 = htab[y1 & hmask];
        if (H_map(w1) == y1) {
            uint32_t a2 = w1 + g1;
            uint32_t e2 = a2 + Am2 - s0m;
            uint32_t s0m2 = S0(a2) + maj32(a2, a1, A0);
            uint32_t g2 = s0m2 + S1(e2) + ch32(e2, e1, E0) + c_g2;
            uint32_t y2 = K17 - w1 + g2;
            uint32_t w2 = htab[y2 & hmask];
            if (H_map(w2) == y2) {
                uint32_t a3 = w2 + g2;
                uint32_t e3 = a3 + Am1 - s0m2;
                uint32_t g3 = S0(a3) + maj32(a3, a2, a1) + S1(e3) + ch32(e3, e2, e1) + c_g3;
                uint32_t y3 = K18 - w2 + g3;
                uint32_t w3 = htab[y3 & hmask];
                if (H_map(w3) == y3) {
                    uint32_t a4 = w3 + g3;
                    if ((a4 & (~a3)) == 0u) {
                        uint32_t A[23], E[23];
                        memcpy(A, ctx->A, sizeof(A));
                        memcpy(E, ctx->E, sizeof(E));
                        A[4] = a1; A[5] = a2; A[6] = a3; A[7] = a4;
                        for (int j = 1; j <= 8; j++) E[j + 3] = calc_E19(A, j);
                        uint32_t w[16];
                        for (int i = 0; i < 16; i++) w[i] = calc_W19(A, E, i);
                        uint32_t chk[8];
                        sha256_compress_steps(ctx->CV, w, 19, chk);
                        bool pad_ok = !ctx->check_pad ||
                            ((w[13] & 0xFFu) == 0x80u && w[14] == 0u && w[15] == 952u);
                        if (pad_ok && memcmp(chk, ctx->T, sizeof(chk)) == 0) {
                            int expected = 0;
                            if (atomic_compare_exchange_strong(ctx->found, &expected, 1)) {
                                memcpy(ctx->out_w, w, sizeof(w));
                                ctx->hit = true;
                            }
                            break;
                        }
                    }
                }
            }
        }
    }
    atomic_fetch_add_explicit(ctx->tested, local_cnt, memory_order_relaxed);
    return NULL;
}

static bool run_n19_phase(bool is_block2, const uint32_t target[8],
                          const uint32_t *htab, uint32_t hmask, int nthreads, uint64_t *rng,
                          uint32_t out_cv[8], uint32_t out_w[16], uint64_t *out_tested) {
    uint64_t total_tested = 0;
    for (int round = 0; round < 32; round++) {
        N19Ctx base;
        if (is_block2) n19_prepare_block2(&base, target, rng);
        else           n19_prepare_block1(&base, target, rng);
        base.htab = htab;
        base.hmask = hmask;

        atomic_int found = 0;
        atomic_uint_fast64_t tested = 0;
        N19Ctx *ctxs = (N19Ctx *)calloc((size_t)nthreads, sizeof(N19Ctx));
        pthread_t *th = (pthread_t *)calloc((size_t)nthreads, sizeof(pthread_t));
        for (int t = 0; t < nthreads; t++) {
            ctxs[t] = base;
            ctxs[t].found = &found;
            ctxs[t].tested = &tested;
            ctxs[t].tid = t;
            ctxs[t].nthreads = nthreads;
            pthread_create(&th[t], NULL, n19_worker, &ctxs[t]);
        }
        bool ok = false;
        for (int t = 0; t < nthreads; t++) {
            pthread_join(th[t], NULL);
            if (ctxs[t].hit) {
                memcpy(out_w, ctxs[t].out_w, 16 * sizeof(uint32_t));
                if (out_cv) memcpy(out_cv, base.CV, 8 * sizeof(uint32_t));
                ok = true;
            }
        }
        total_tested += atomic_load(&tested);
        free(ctxs);
        free(th);
        if (ok) {
            *out_tested = total_tested;
            return true;
        }
    }
    *out_tested = total_tested;
    return false;
}

static bool parse_hex_target(const char *hex, uint32_t T[8]) {
    if (strlen(hex) != 64) return false;
    for (int i = 0; i < 8; i++) {
        uint32_t v = 0;
        for (int j = 0; j < 8; j++) {
            char c = hex[i * 8 + j];
            uint32_t d;
            if (c >= '0' && c <= '9') d = (uint32_t)(c - '0');
            else if (c >= 'a' && c <= 'f') d = (uint32_t)(c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') d = (uint32_t)(c - 'A' + 10);
            else return false;
            v = (v << 4) | d;
        }
        T[i] = v;
    }
    return true;
}

static bool self_test(void) {
    /* 1. Full 64-step FIPS 180-4 SHA-256("abc") */
    uint32_t d[8];
    sha256_full_hash_steps((const uint8_t *)"abc", 3, 64, d);
    const uint32_t exp[8] = {
        0xba7816bfu, 0x8f01cfeau, 0x414140deu, 0x5dae2223u,
        0xb00361a3u, 0x96177a9cu, 0xb410ff61u, 0xf20015adu
    };
    if (memcmp(d, exp, sizeof(d)) != 0) {
        fprintf(stderr, "SELF-TEST FAIL: SHA-256(abc) mismatch\n");
        return false;
    }
    /* 2. Verify Block 2 and Block 1 exact decoupling & (A4 & ~A3 == 0) cancellation */
    uint32_t T[8] = {0x11111111u, 0x22222222u, 0x33333333u, 0x44444444u,
                     0x55555555u, 0x66666666u, 0x77777777u, 0x88888888u};
    uint64_t rng = 0x191919191919ULL;
    N19Ctx b2;
    n19_prepare_block2(&b2, T, &rng);
    uint32_t A[23], E[23];
    memcpy(A, b2.A, sizeof(A));
    memcpy(E, b2.E, sizeof(E));
    A[4] = 0x12345678u; A[5] = 0x9ABCDEF0u; A[6] = 0xF0F0F0F0u; A[7] = 0xA0A0A0A0u; /* A4 & ~A3 == 0 */
    for (int j = 1; j <= 8; j++) E[j + 3] = calc_E19(A, j);
    uint32_t w[19];
    for (int i = 0; i < 19; i++) w[i] = calc_W19(A, E, i);
    uint32_t e1 = A[4] + b2.c_E1;
    uint32_t s0m1 = S0(A[4]) + maj32(A[4], A[3], A[2]);
    uint32_t g1 = s0m1 + S1(e1) + ch32(e1, E[3], E[2]) + b2.c_g1;
    uint32_t g2 = S0(A[5]) + maj32(A[5], A[4], A[3]) + S1(E[5]) + ch32(E[5], E[4], E[3]) + b2.c_g2;
    uint32_t g3 = S0(A[6]) + maj32(A[6], A[5], A[4]) + S1(E[6]) + ch32(E[6], E[5], E[4]) + b2.c_g3;
    if ((w[13] & 0xFFu) != 0x80u || w[14] != 0u || w[15] != 952u ||
        w[0] != A[4] + b2.c_W0 || w[1] != A[5] - g1 || w[2] != A[6] - g2 || w[3] != A[7] - g3 ||
        ((w[16] - s1(w[14]) - w[9] - s0(w[1]) - w[0]) != (b2.K16 - w[0] + g1 - H_map(w[1]))) ||
        ((w[17] - s1(w[15]) - w[10] - s0(w[2]) - w[1]) != (b2.K17 - w[1] + g2 - H_map(w[2]))) ||
        ((w[18] - s1(w[16]) - w[11] - s0(w[3]) - w[2]) != (b2.K18 - w[2] + g3 - H_map(w[3])))) {
        fprintf(stderr, "SELF-TEST FAIL: Block 2 algebra mismatch\n");
        return false;
    }
    N19Ctx b1;
    n19_prepare_block1(&b1, b2.CV, &rng);
    memcpy(A, b1.A, sizeof(A));
    memcpy(E, b1.E, sizeof(E));
    A[4] = 0x13579BDFu; A[5] = 0x2468ACE0u; A[6] = 0xFF00FF00u; A[7] = 0x5500AA00u; /* A4 & ~A3 == 0 */
    for (int j = 1; j <= 8; j++) E[j + 3] = calc_E19(A, j);
    for (int i = 0; i < 19; i++) w[i] = calc_W19(A, E, i);
    e1 = A[4] + b1.c_E1;
    s0m1 = S0(A[4]) + maj32(A[4], A[3], A[2]);
    g1 = s0m1 + S1(e1) + ch32(e1, E[3], E[2]) + b1.c_g1;
    g2 = S0(A[5]) + maj32(A[5], A[4], A[3]) + S1(E[5]) + ch32(E[5], E[4], E[3]) + b1.c_g2;
    g3 = S0(A[6]) + maj32(A[6], A[5], A[4]) + S1(E[6]) + ch32(E[6], E[5], E[4]) + b1.c_g3;
    if (w[0] != A[4] + b1.c_W0 || w[1] != A[5] - g1 || w[2] != A[6] - g2 || w[3] != A[7] - g3 ||
        ((w[16] - s1(w[14]) - w[9] - s0(w[1]) - w[0]) != (b1.K16 - w[0] + g1 - H_map(w[1]))) ||
        ((w[17] - s1(w[15]) - w[10] - s0(w[2]) - w[1]) != (b1.K17 - w[1] + g2 - H_map(w[2]))) ||
        ((w[18] - s1(w[16]) - w[11] - s0(w[3]) - w[2]) != (b1.K18 - w[2] + g3 - H_map(w[3])))) {
        fprintf(stderr, "SELF-TEST FAIL: Block 1 algebra mismatch\n");
        return false;
    }
    printf("SELF-TEST PASS: FIPS 180-4 SHA-256(abc), 19-step Block 2 & Block 1 decoupling + cancellation\n");
    return true;
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--self-test") == 0) {
        return self_test() ? 0 : 1;
    }
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <64-hex-target> [--threads T] [--seed S] [--tab-bits B]\n", argv[0]);
        fprintf(stderr, "       %s --self-test\n", argv[0]);
        return 2;
    }
    uint32_t T[8];
    if (!parse_hex_target(argv[1], T)) {
        fprintf(stderr, "Invalid 64-hex target: %s\n", argv[1]);
        return 2;
    }
    int nthreads = 3;
    uint64_t seed = 0x2026121800000019ULL;
    unsigned tab_bits = 27u; /* 512 MB */
    for (int i = 2; i < argc; i++) {
        if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 0);
        } else if (strcmp(argv[i], "--tab-bits") == 0 && i + 1 < argc) {
            tab_bits = (unsigned)atoi(argv[++i]);
        }
    }
    if (nthreads < 1) nthreads = 1;
    if (tab_bits < 16u || tab_bits > 28u) {
        fprintf(stderr, "tab-bits must be in [16, 28]\n");
        return 2;
    }

    double t0 = wall_seconds();
    uint32_t hmask = 0;
    uint32_t *htab = build_H_table(tab_bits, &hmask);
    if (!htab) {
        fprintf(stderr, "Allocation failed for 2^%u entries\n", tab_bits);
        return 1;
    }
    double t1 = wall_seconds();
    fprintf(stderr, "[Table] built 2^%u entries (%zu MB) in %.3fs\n",
            tab_bits, ((size_t)1u << tab_bits) * sizeof(uint32_t) / (1024u * 1024u), t1 - t0);

    uint64_t rng = seed;
    uint32_t cv1[8], w1[16], w0[16];
    uint64_t b2_tested = 0, b1_tested = 0;

    if (!run_n19_phase(true, T, htab, hmask, nthreads, &rng, cv1, w1, &b2_tested)) {
        fprintf(stderr, "Block 2 failed after 32 rounds\n");
        free(htab);
        return 1;
    }
    double t2 = wall_seconds();
    fprintf(stderr, "[Block 2] solved in %.3fs (%" PRIu64 " candidates, %.1f M/s)\n",
            t2 - t1, b2_tested, (double)b2_tested / ((t2 - t1) * 1e6));

    if (!run_n19_phase(false, cv1, htab, hmask, nthreads, &rng, NULL, w0, &b1_tested)) {
        fprintf(stderr, "Block 1 failed after 32 rounds\n");
        free(htab);
        return 1;
    }
    double t3 = wall_seconds();
    fprintf(stderr, "[Block 1] solved in %.3fs (%" PRIu64 " candidates, %.1f M/s)\n",
            t3 - t2, b1_tested, (double)b1_tested / ((t3 - t2) * 1e6));
    free(htab);

    uint8_t msg[119];
    for (int i = 0; i < 16; i++) {
        msg[i * 4 + 0] = (uint8_t)(w0[i] >> 24);
        msg[i * 4 + 1] = (uint8_t)(w0[i] >> 16);
        msg[i * 4 + 2] = (uint8_t)(w0[i] >> 8);
        msg[i * 4 + 3] = (uint8_t)(w0[i]);
    }
    for (int i = 0; i < 13; i++) {
        msg[64 + i * 4 + 0] = (uint8_t)(w1[i] >> 24);
        msg[64 + i * 4 + 1] = (uint8_t)(w1[i] >> 16);
        msg[64 + i * 4 + 2] = (uint8_t)(w1[i] >> 8);
        msg[64 + i * 4 + 3] = (uint8_t)(w1[i]);
    }
    msg[64 + 52] = (uint8_t)(w1[13] >> 24);
    msg[64 + 53] = (uint8_t)(w1[13] >> 16);
    msg[64 + 54] = (uint8_t)(w1[13] >> 8);

    uint32_t full_out[8];
    sha256_full_hash_steps(msg, 119, 19, full_out);
    if (memcmp(full_out, T, sizeof(full_out)) != 0) {
        fprintf(stderr, "INTERNAL VERIFY ERROR!\n");
        return 1;
    }

    printf("TARGET=");
    for (int i = 0; i < 8; i++) printf("%08x", T[i]);
    printf("\nMSG119=");
    for (int i = 0; i < 119; i++) printf("%02x", msg[i]);
    printf("\nTIME_S=%.3f (tab=%.3fs B2=%.3fs B1=%.3fs)\n",
           t3 - t0, t1 - t0, t2 - t1, t3 - t2);
    return 0;
}
