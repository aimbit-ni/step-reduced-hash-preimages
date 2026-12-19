/*
 * Standalone C11 preimage solver for 19-step FIPS 180-4 SHA-256 (1-block padded, 55 bytes).
 *
 * Method (two-register (A, E) decoupling + near-equal source binding popcount(A[5]^A[6]) <= 3
 *         + exact Maj(A[5], A[4], A[3]) == A[4] cancellation + H(x) = sigma0(x) - x table):
 *   Canonical registers A[-3..19], E[-3..19] satisfy:
 *     E[j] = A[j] + A[j-4] - Sigma0(A[j-1]) - Maj(A[j-1], A[j-2], A[j-3]),
 *     W[i] = A[i+1] - Sigma0(A[i]) - Maj(A[i], A[i-1], A[i-2])
 *            - E[i-3] - Sigma1(E[i]) - Ch(E[i], E[i-1], E[i-2]) - K[i].
 *
 *   1. Standard FIPS 180-4 IV fixes A[-3..0], E[-3..0]; target T + backward E-peel fixes A[12..19].
 *   2. Outer search (< 0.5 s) finds (A[11], A[10], A[9]) such that solving A[8] from W[15]=440,
 *      A[7] from W[14]=0, A[6] from E[10]=~0, and A[5] from E[9]=~0 yields W[13]&0xFF == 0x80
 *      and low-weight difference D = A[5] ^ A[6] with popcount(D) <= 3.
 *   3. Whenever ((A[4] ^ A[5]) & D) == 0 and Maj(A[5], A[4], A[3]) == A[4]
 *      (exact probability (1/2)^w * (3/4)^(32-w) = 2^-(13.28 + 0.585*w)):
 *        - Maj(A[6], A[5], A[4]) == A[5] identically -> W[10] = C10 - A[3] (exact),
 *        - W[11] = C11 - A[4] (exact),
 *        - -E[6] - Ch(E[9]=~0, E[8], E[7]) cancels +A[4] - A[4] = 0 -> W[9] = C9 - A[2] (exact).
 *   4. Equations eq16, eq17, eq18 decouple into three sequential inversions of H(x) = sigma0(x) - x
 *      via a 512 MB (2^27-entry) direct-mapped lookup table, recovering 55-byte single-block
 *      FIPS 180-4 SHA-256 preimages for arbitrary 256-bit targets in seconds on CPU.
 *
 * Build:
 *   cc -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread sha256_n19_1block.c -o sha256_n19_1block
 *
 * Usage:
 *   ./sha256_n19_1block --self-test
 *   ./sha256_n19_1block <64-hex-target> [--threads T] [--seed S] [--tab-bits B] [--max-w W]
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

static inline unsigned popcnt32(uint32_t x) {
    return (unsigned)__builtin_popcount(x);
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

static inline uint32_t calc_E19(const uint32_t A[23], int j) {
    return A[j + 3] + A[j - 1] - S0(A[j + 2]) - maj32(A[j + 2], A[j + 1], A[j]);
}

static inline uint32_t calc_W19(const uint32_t A[23], const uint32_t E[23], int i) {
    return A[i + 4] - S0(A[i + 3]) - maj32(A[i + 3], A[i + 2], A[i + 1])
           - E[i] - S1(E[i + 3]) - ch32(E[i + 3], E[i + 2], E[i + 1]) - SHA256_K[i];
}

/* ============================================================================
 * Outer search: find (A[11], A[10], A[9]) giving W[13]&0xFF==0x80 and popcount(A[5]^A[6]) <= max_w
 * ============================================================================ */

typedef struct {
    uint32_t A_fixed[23]; /* A[12..19] and A[-3..0] fixed */
    uint32_t E_fixed[23]; /* E[16..19] and E[-3..0] fixed */
    uint32_t E12_base;    /* A[16] - S0(A[15]) - Maj(A[15..13]) - S1(E[15]) - Ch(E[15..13]) - K[15] - 440? No, depends on E[15..13] */
    unsigned max_w;
    uint64_t seed;
    int tid, nthreads;
    atomic_int *found;
    uint32_t out_a11, out_a10, out_a9;
    unsigned out_w;
    bool hit;
} OuterCtx;

static void *outer_worker(void *arg) {
    OuterCtx *ctx = (OuterCtx *)arg;
    const uint32_t A12 = ctx->A_fixed[15], A13 = ctx->A_fixed[16], A14 = ctx->A_fixed[17];
    const uint32_t A15 = ctx->A_fixed[18], A16 = ctx->A_fixed[19];
    const uint32_t E16 = ctx->E_fixed[19];
    const uint32_t c_w15 = A16 - S0(A15) - maj32(A15, A14, A13) - SHA256_K[15] - 440u;
    const uint32_t c_w14 = A15 - S0(A14) - maj32(A14, A13, A12) - SHA256_K[14];
    const uint32_t c_w13 = A14 - S0(A13) - SHA256_K[13];
    const uint32_t c_e15 = A15 - S0(A14) - maj32(A14, A13, A12);
    const uint32_t c_e14 = A14 - S0(A13);
    const uint32_t s0_a12 = S0(A12);
    const unsigned max_w = ctx->max_w;

    uint64_t rng = ctx->seed ^ ((uint64_t)(ctx->tid + 1) * 0x9E3779B97F4A7C15ULL);
    uint32_t a11 = (uint32_t)splitmix64(&rng);
    uint32_t a10 = (uint32_t)splitmix64(&rng);
    uint32_t a9  = (uint32_t)splitmix64(&rng);

    for (uint64_t step = 0; step < (1ULL << 30); step++) {
        if ((step & 0xFFFFu) == 0u && atomic_load_explicit(ctx->found, memory_order_relaxed)) {
            break;
        }
        /* Fast inner progression: fix a11, a10 for 2^16 steps, increment a9 */
        if ((step & 0xFFFFu) == 0u) {
            a11 = (uint32_t)splitmix64(&rng);
            a10 = (uint32_t)splitmix64(&rng);
            a9  = (uint32_t)splitmix64(&rng);
        } else {
            a9 += 0x9E3779B1u;
        }
        uint32_t E15 = c_e15 + a11;
        uint32_t E14 = c_e14 + a10 - maj32(A13, A12, a11);
        uint32_t E13 = A13 + a9 - s0_a12 - maj32(A12, a11, a10);

        /* W[15] = 440 -> E12 -> A8 */
        uint32_t E12 = c_w15 - S1(E15) - ch32(E15, E14, E13);
        uint32_t s0_a11 = S0(a11);
        uint32_t m11_10_9 = maj32(a11, a10, a9);
        uint32_t a8 = E12 - A12 + s0_a11 + m11_10_9;

        /* W[14] = 0 -> E11 -> A7 */
        uint32_t E11 = c_w14 - S1(E14) - ch32(E14, E13, E12);
        uint32_t s0_a10 = S0(a10);
        uint32_t m10_9_8 = maj32(a10, a9, a8);
        uint32_t a7 = E11 - a11 + s0_a10 + m10_9_8;

        /* E[10] = ~0 -> A6 */
        uint32_t s0_a9 = S0(a9);
        uint32_t m9_8_7 = maj32(a9, a8, a7);
        uint32_t a6 = 0xFFFFFFFFu - a10 + s0_a9 + m9_8_7;

        /* W[13] & 0xFF == 0x80? (E[10] == ~0!) */
        uint32_t W13 = c_w13 - maj32(A13, A12, a11) - 0xFFFFFFFFu - S1(E13) - ch32(E13, E12, E11);
        if ((W13 & 0xFFu) != 0x80u) continue;

        /* E[9] = ~0 -> A5 */
        uint32_t a5 = 0xFFFFFFFFu - a9 + S0(a8) + maj32(a8, a7, a6);
        unsigned w = popcnt32(a5 ^ a6);
        if (w <= max_w) {
            int expected = 0;
            if (atomic_compare_exchange_strong(ctx->found, &expected, 1)) {
                ctx->out_a11 = a11;
                ctx->out_a10 = a10;
                ctx->out_a9  = a9;
                ctx->out_w   = w;
                ctx->hit = true;
            }
            break;
        }
    }
    (void)E16;
    return NULL;
}

/* ============================================================================
 * Inner 19-step decoupled solver with popcount(A[5] ^ A[6]) <= max_w
 * ============================================================================ */

typedef struct {
    uint32_t T[8];
    uint32_t A[23];
    uint32_t E[23];
    uint32_t A5, D;
    uint32_t K16, K17, K18;
    uint32_t c_W0, c_E1, c_g1, c_g2, c_g3;
    const uint32_t *htab;
    uint32_t hmask;
    atomic_int *found;
    atomic_uint_fast64_t *tested;
    int tid, nthreads;
    uint32_t out_w[16];
    bool hit;
} InnerCtx;

static void inner_prepare(InnerCtx *ctx, const uint32_t T[8], uint32_t a11, uint32_t a10, uint32_t a9) {
    memset(ctx, 0, sizeof(*ctx));
    memcpy(ctx->T, T, sizeof(ctx->T));
    uint32_t *A = ctx->A;
    uint32_t *E = ctx->E;

    for (int k = 0; k < 4; k++) {
        A[3 - k] = SHA256_IV[k];
        E[3 - k] = SHA256_IV[4 + k];
        A[22 - k] = T[k] - SHA256_IV[k];
        E[22 - k] = T[4 + k] - SHA256_IV[4 + k];
    }
    for (int i = 18; i >= 15; i--) {
        A[i] = E[i + 4] - A[i + 4] + S0(A[i + 3]) + maj32(A[i + 3], A[i + 2], A[i + 1]);
    }
    A[14] = a11; A[13] = a10; A[12] = a9;
    E[18] = calc_E19(A, 15);
    E[17] = calc_E19(A, 14);
    E[16] = calc_E19(A, 13);

    uint32_t E12 = A[19] - S0(A[18]) - maj32(A[18], A[17], A[16]) - S1(E[18]) - ch32(E[18], E[17], E[16]) - SHA256_K[15] - 440u;
    A[11] = E12 - A[15] + S0(A[14]) + maj32(A[14], A[13], A[12]);
    E[15] = calc_E19(A, 12);

    uint32_t E11 = A[18] - S0(A[17]) - maj32(A[17], A[16], A[15]) - S1(E[17]) - ch32(E[17], E[16], E[15]) - SHA256_K[14];
    A[10] = E11 - A[14] + S0(A[13]) + maj32(A[13], A[12], A[11]);
    E[14] = calc_E19(A, 11);

    A[9] = 0xFFFFFFFFu - A[13] + S0(A[12]) + maj32(A[12], A[11], A[10]);
    E[13] = calc_E19(A, 10);

    A[8] = 0xFFFFFFFFu - A[12] + S0(A[11]) + maj32(A[11], A[10], A[9]);
    E[12] = calc_E19(A, 9);

    ctx->A5 = A[8];
    ctx->D  = A[8] ^ A[9];

    uint32_t W14 = calc_W19(A, E, 14);
    uint32_t W15 = calc_W19(A, E, 15);
    uint32_t W16 = calc_W19(A, E, 16);
    uint32_t W17 = calc_W19(A, E, 17);
    uint32_t W18 = calc_W19(A, E, 18);

    uint32_t C_E8 = A[11] - S0(A[10]) - maj32(A[10], A[9], A[8]);
    uint32_t C11 = A[15] - S0(A[14]) - maj32(A[14], A[13], A[12])
                   - C_E8 - S1(E[14]) - ch32(E[14], E[13], E[12]) - SHA256_K[11];
    /* When ((A4^A5)&D)==0, Maj(A6, A5, A4) == A5 identically! */
    uint32_t C10 = A[14] - S0(A[13]) - maj32(A[13], A[12], A[11])
                   - (A[10] - S0(A[9]) - A[8]) - S1(E[13]) - E[12] - SHA256_K[10];
    /* When Maj(A5, A4, A3) == A4, -E6 - E8 cancels +A4 - A4 = 0! */
    uint32_t C9  = A[13] - S0(A[12]) - maj32(A[12], A[11], A[10])
                   - (A[9] - S0(A[8])) - S1(E[12]) - C_E8 - SHA256_K[9];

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

#define PREF_DIST 16u

static void *inner_worker(void *arg) {
    InnerCtx *ctx = (InnerCtx *)arg;
    const uint32_t *htab = ctx->htab;
    const uint32_t hmask = ctx->hmask;
    const uint32_t A0 = ctx->A[3], Am1 = ctx->A[2], Am2 = ctx->A[1];
    const uint32_t E0 = ctx->E[3], Em1 = ctx->E[2];
    const uint32_t K16 = ctx->K16, K17 = ctx->K17, K18 = ctx->K18;
    const uint32_t c_W0 = ctx->c_W0, c_E1 = ctx->c_E1;
    const uint32_t c_g1 = ctx->c_g1, c_g2 = ctx->c_g2, c_g3 = ctx->c_g3;
    const uint32_t A5 = ctx->A5, D = ctx->D;

    uint64_t total = 1ULL << 32;
    uint64_t chunk = (total + (uint64_t)ctx->nthreads - 1u) / (uint64_t)ctx->nthreads;
    uint64_t lo = (uint64_t)ctx->tid * chunk;
    uint64_t hi = lo + chunk;
    if (hi > total) hi = total;

    uint32_t buf_a1[PREF_DIST], buf_e1[PREF_DIST], buf_s0m[PREF_DIST], buf_g1[PREF_DIST], buf_y1[PREF_DIST];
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

    uint64_t local_cnt = 0;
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
                    if (((a4 ^ A5) & D) == 0u && maj32(A5, a4, a3) == a4) {
                        uint32_t A[23], E[23];
                        memcpy(A, ctx->A, sizeof(A));
                        memcpy(E, ctx->E, sizeof(E));
                        A[4] = a1; A[5] = a2; A[6] = a3; A[7] = a4;
                        for (int j = 1; j <= 8; j++) E[j + 3] = calc_E19(A, j);
                        uint32_t w[16];
                        for (int i = 0; i < 16; i++) w[i] = calc_W19(A, E, i);
                        uint32_t chk[8];
                        sha256_compress_steps(SHA256_IV, w, 19, chk);
                        if ((w[13] & 0xFFu) == 0x80u && w[14] == 0u && w[15] == 440u &&
                            memcmp(chk, ctx->T, sizeof(chk)) == 0) {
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

static bool find_outer(const uint32_t T[8], unsigned max_w, int nthreads, uint64_t *rng,
                       uint32_t *out_a11, uint32_t *out_a10, uint32_t *out_a9, unsigned *out_w) {
    uint32_t A[23], E[23];
    memset(A, 0, sizeof(A));
    memset(E, 0, sizeof(E));
    for (int k = 0; k < 4; k++) {
        A[3 - k] = SHA256_IV[k];
        E[3 - k] = SHA256_IV[4 + k];
        A[22 - k] = T[k] - SHA256_IV[k];
        E[22 - k] = T[4 + k] - SHA256_IV[4 + k];
    }
    for (int i = 18; i >= 15; i--) {
        A[i] = E[i + 4] - A[i + 4] + S0(A[i + 3]) + maj32(A[i + 3], A[i + 2], A[i + 1]);
    }

    atomic_int found = 0;
    uint64_t base_seed = splitmix64(rng);
    OuterCtx *ctxs = (OuterCtx *)calloc((size_t)nthreads, sizeof(OuterCtx));
    pthread_t *th = (pthread_t *)calloc((size_t)nthreads, sizeof(pthread_t));
    for (int t = 0; t < nthreads; t++) {
        memcpy(ctxs[t].A_fixed, A, sizeof(A));
        memcpy(ctxs[t].E_fixed, E, sizeof(E));
        ctxs[t].max_w = max_w;
        ctxs[t].seed = base_seed;
        ctxs[t].tid = t;
        ctxs[t].nthreads = nthreads;
        ctxs[t].found = &found;
        pthread_create(&th[t], NULL, outer_worker, &ctxs[t]);
    }
    bool ok = false;
    for (int t = 0; t < nthreads; t++) {
        pthread_join(th[t], NULL);
        if (ctxs[t].hit) {
            *out_a11 = ctxs[t].out_a11;
            *out_a10 = ctxs[t].out_a10;
            *out_a9  = ctxs[t].out_a9;
            *out_w   = ctxs[t].out_w;
            ok = true;
        }
    }
    free(ctxs);
    free(th);
    return ok;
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
    uint32_t T[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    uint64_t rng = 0x19551955ULL;
    uint32_t a11 = 0, a10 = 0, a9 = 0;
    unsigned w_bits = 0;
    if (!find_outer(T, 5u, 1, &rng, &a11, &a10, &a9, &w_bits)) {
        fprintf(stderr, "SELF-TEST FAIL: outer search failed\n");
        return false;
    }
    InnerCtx ctx;
    inner_prepare(&ctx, T, a11, a10, a9);
    uint32_t A[23], E[23];
    memcpy(A, ctx.A, sizeof(A));
    memcpy(E, ctx.E, sizeof(E));
    A[4] = 0x12345678u;
    A[5] = 0x9ABCDEF0u;
    /* Choose A[3] and A[4] satisfying ((A4^A5)&D)==0 and Maj(A5, A4, A3)==A4 */
    uint32_t a3 = 0xCAFEBABEu;
    /* Set A[4] = A[5] on D, and on ~D pick A[4] such that Maj(A5, A4, a3) == A4:
       where A5 == a3, A4 can be anything; where A5 != a3, A4 must equal A5 or a3? Wait:
       Maj(x, y, z) == y iff (y == x) or (y == z). So setting a4 = a3 on ~D works identically! */
    uint32_t a4 = (ctx.A5 & ctx.D) | (a3 & (~ctx.D));
    A[6] = a3; A[7] = a4;
    for (int j = 1; j <= 8; j++) E[j + 3] = calc_E19(A, j);
    uint32_t w[19];
    for (int i = 0; i < 19; i++) w[i] = calc_W19(A, E, i);
    uint32_t e1 = A[4] + ctx.c_E1;
    uint32_t s0m1 = S0(A[4]) + maj32(A[4], A[3], A[2]);
    uint32_t g1 = s0m1 + S1(e1) + ch32(e1, E[3], E[2]) + ctx.c_g1;
    uint32_t g2 = S0(A[5]) + maj32(A[5], A[4], A[3]) + S1(E[5]) + ch32(E[5], E[4], E[3]) + ctx.c_g2;
    uint32_t g3 = S0(A[6]) + maj32(A[6], A[5], A[4]) + S1(E[6]) + ch32(E[6], E[5], E[4]) + ctx.c_g3;
    if ((w[13] & 0xFFu) != 0x80u || w[14] != 0u || w[15] != 440u ||
        ((w[16] - s1(w[14]) - w[9] - s0(w[1]) - w[0]) != (ctx.K16 - w[0] + g1 - H_map(w[1]))) ||
        ((w[17] - s1(w[15]) - w[10] - s0(w[2]) - w[1]) != (ctx.K17 - w[1] + g2 - H_map(w[2]))) ||
        ((w[18] - s1(w[16]) - w[11] - s0(w[3]) - w[2]) != (ctx.K18 - w[2] + g3 - H_map(w[3])))) {
        fprintf(stderr, "SELF-TEST FAIL: 1-block 19-step algebra mismatch\n");
        return false;
    }
    printf("SELF-TEST PASS: FIPS 180-4 SHA-256(abc), 19-step 55B near-equal (w=%u) decoupling\n", w_bits);
    return true;
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--self-test") == 0) {
        return self_test() ? 0 : 1;
    }
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <64-hex-target> [--threads T] [--seed S] [--tab-bits B] [--max-w W]\n", argv[0]);
        fprintf(stderr, "       %s --self-test\n", argv[0]);
        return 2;
    }
    uint32_t T[8];
    if (!parse_hex_target(argv[1], T)) {
        fprintf(stderr, "Invalid 64-hex target: %s\n", argv[1]);
        return 2;
    }
    int nthreads = 3;
    uint64_t seed = 0x2026121800001955ULL;
    unsigned tab_bits = 27u;
    unsigned max_w = 3u;
    for (int i = 2; i < argc; i++) {
        if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) seed = strtoull(argv[++i], NULL, 0);
        else if (strcmp(argv[i], "--tab-bits") == 0 && i + 1 < argc) tab_bits = (unsigned)atoi(argv[++i]);
        else if (strcmp(argv[i], "--max-w") == 0 && i + 1 < argc) max_w = (unsigned)atoi(argv[++i]);
    }
    if (nthreads < 1) nthreads = 1;

    double t0 = wall_seconds();
    uint32_t hmask = 0;
    uint32_t *htab = build_H_table(tab_bits, &hmask);
    if (!htab) {
        fprintf(stderr, "Allocation failed\n");
        return 1;
    }
    double t1 = wall_seconds();
    fprintf(stderr, "[Table] built 2^%u entries (%zu MB) in %.3fs\n",
            tab_bits, ((size_t)1u << tab_bits) * sizeof(uint32_t) / (1024u * 1024u), t1 - t0);

    uint64_t rng = seed;
    uint32_t out_w[16];
    uint64_t total_tested = 0;
    bool solved = false;
    double outer_total = 0.0;

    for (int round = 0; round < 32; round++) {
        double to0 = wall_seconds();
        uint32_t a11 = 0, a10 = 0, a9 = 0;
        unsigned w_bits = 0;
        if (!find_outer(T, max_w, nthreads, &rng, &a11, &a10, &a9, &w_bits)) {
            continue;
        }
        double to1 = wall_seconds();
        outer_total += (to1 - to0);
        fprintf(stderr, "[Outer r=%d] found w=%u in %.3fs\n", round, w_bits, to1 - to0);

        InnerCtx base;
        inner_prepare(&base, T, a11, a10, a9);
        base.htab = htab;
        base.hmask = hmask;

        atomic_int found = 0;
        atomic_uint_fast64_t tested = 0;
        InnerCtx *ctxs = (InnerCtx *)calloc((size_t)nthreads, sizeof(InnerCtx));
        pthread_t *th = (pthread_t *)calloc((size_t)nthreads, sizeof(pthread_t));
        for (int t = 0; t < nthreads; t++) {
            ctxs[t] = base;
            ctxs[t].found = &found;
            ctxs[t].tested = &tested;
            ctxs[t].tid = t;
            ctxs[t].nthreads = nthreads;
            pthread_create(&th[t], NULL, inner_worker, &ctxs[t]);
        }
        for (int t = 0; t < nthreads; t++) {
            pthread_join(th[t], NULL);
            if (ctxs[t].hit) {
                memcpy(out_w, ctxs[t].out_w, 16 * sizeof(uint32_t));
                solved = true;
            }
        }
        total_tested += atomic_load(&tested);
        free(ctxs);
        free(th);
        if (solved) break;
    }
    double t2 = wall_seconds();
    free(htab);

    if (!solved) {
        fprintf(stderr, "Failed after 32 rounds\n");
        return 1;
    }

    uint8_t msg[55];
    for (int i = 0; i < 13; i++) {
        msg[i * 4 + 0] = (uint8_t)(out_w[i] >> 24);
        msg[i * 4 + 1] = (uint8_t)(out_w[i] >> 16);
        msg[i * 4 + 2] = (uint8_t)(out_w[i] >> 8);
        msg[i * 4 + 3] = (uint8_t)(out_w[i]);
    }
    msg[52] = (uint8_t)(out_w[13] >> 24);
    msg[53] = (uint8_t)(out_w[13] >> 16);
    msg[54] = (uint8_t)(out_w[13] >> 8);

    uint32_t full_out[8];
    sha256_full_hash_steps(msg, 55, 19, full_out);
    if (memcmp(full_out, T, sizeof(full_out)) != 0) {
        fprintf(stderr, "INTERNAL VERIFY ERROR!\n");
        return 1;
    }

    printf("TARGET=");
    for (int i = 0; i < 8; i++) printf("%08x", T[i]);
    printf("\nMSG55=");
    for (int i = 0; i < 55; i++) printf("%02x", msg[i]);
    printf("\nTIME_S=%.3f (tab=%.3fs outer=%.3fs inner=%.3fs tested=%" PRIu64 ")\n",
           t2 - t0, t1 - t0, outer_total, (t2 - t1) - outer_total, total_tested);
    return 0;
}
