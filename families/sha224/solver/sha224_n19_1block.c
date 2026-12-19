/*
 * Standalone C11 preimage solver for 19-step FIPS 180-4 SHA-224 (1-block padded, 55 bytes).
 *
 * Algebraic method:
 *   Two-register (A, E) decoupling + SHA-224 H[7] truncation (E[16] and A[12] free)
 *   + near-equal source binding popcount(A[5] ^ A[6]) <= 2 + exact Maj(A[5], A[4], A[3]) == A[4]
 *   cancellation + direct-mapped H(x) = sigma0(x) - x (mod 2^32) lookup table (2^27 entries, 512 MB).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread sha224_n19_1block.c -o sha224_n19_1block
 *
 * Usage:
 *   ./sha224_n19_1block --self-test
 *   ./sha224_n19_1block --target <56-hex> [--threads 3] [--seed 1] [--max-w 2]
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

static const uint32_t SHA224_IV[8] = {
    0xc1059ed8u, 0x367cd507u, 0x3070dd17u, 0xf70e5939u,
    0xffc00b31u, 0x68581511u, 0x64f98fa7u, 0xbefa4fa4u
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

static inline uint32_t rotr32(uint32_t x, unsigned n) { return (x >> n) | (x << (32u - n)); }
static inline uint32_t S0(uint32_t x) { return rotr32(x, 2) ^ rotr32(x, 13) ^ rotr32(x, 22); }
static inline uint32_t S1(uint32_t x) { return rotr32(x, 6) ^ rotr32(x, 11) ^ rotr32(x, 25); }
static inline uint32_t s0(uint32_t x) { return rotr32(x, 7) ^ rotr32(x, 18) ^ (x >> 3); }
static inline uint32_t s1(uint32_t x) { return rotr32(x, 17) ^ rotr32(x, 19) ^ (x >> 10); }
static inline uint32_t ch32(uint32_t x, uint32_t y, uint32_t z) { return (x & y) ^ ((~x) & z); }
static inline uint32_t maj32(uint32_t x, uint32_t y, uint32_t z) { return (x & y) ^ (x & z) ^ (y & z); }
static inline uint32_t H_map(uint32_t x) { return s0(x) - x; }
static inline unsigned popcnt32(uint32_t x) { return (unsigned)__builtin_popcount(x); }

static double wall_sec(void) {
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

static void sha224_hash_steps(const uint8_t *msg, size_t len, int steps, uint32_t out7[7]) {
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, len);
    buf[len] = 0x80u;
    size_t nblocks = (len + 9 <= 64) ? 1 : 2;
    uint64_t bitlen = (uint64_t)len * 8ULL;
    size_t total = nblocks * 64;
    for (int i = 0; i < 8; ++i) buf[total - 1 - i] = (uint8_t)(bitlen >> (8 * i));

    uint32_t cv[8];
    memcpy(cv, SHA224_IV, sizeof(cv));
    for (size_t b = 0; b < nblocks; ++b) {
        uint32_t W[64];
        for (int i = 0; i < 16; ++i) {
            size_t off = b * 64 + (size_t)i * 4;
            W[i] = ((uint32_t)buf[off] << 24) | ((uint32_t)buf[off + 1] << 16)
                 | ((uint32_t)buf[off + 2] << 8) | (uint32_t)buf[off + 3];
        }
        for (int i = 16; i < steps; ++i) W[i] = s1(W[i - 2]) + W[i - 7] + s0(W[i - 15]) + W[i - 16];
        uint32_t a = cv[0], b0 = cv[1], c = cv[2], d = cv[3];
        uint32_t e = cv[4], f = cv[5], g = cv[6], h = cv[7];
        for (int i = 0; i < steps; ++i) {
            uint32_t t1 = h + S1(e) + ch32(e, f, g) + SHA256_K[i] + W[i];
            uint32_t t2 = S0(a) + maj32(a, b0, c);
            h = g; g = f; f = e; e = d + t1;
            d = c; c = b0; b0 = a; a = t1 + t2;
        }
        cv[0] += a; cv[1] += b0; cv[2] += c; cv[3] += d;
        cv[4] += e; cv[5] += f;  cv[6] += g; cv[7] += h;
    }
    for (int i = 0; i < 7; ++i) out7[i] = cv[i];
}

static uint32_t *build_H_table(unsigned bits, uint32_t *out_mask) {
    size_t sz = (size_t)1u << bits;
    uint32_t mask = (uint32_t)(sz - 1u);
    uint32_t *tab = (uint32_t *)calloc(sz, sizeof(uint32_t));
    if (!tab) return NULL;
    uint64_t total = (uint64_t)sz * 5u / 2u;
    if (total > (1ULL << 32)) total = (1ULL << 32);
    uint32_t x = 0x243F6A88u;
    for (uint64_t i = 0; i < total; ++i) {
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

typedef struct {
    uint32_t A_fixed[23]; /* A[13..19] and A[-3..0] fixed; A[12] FREE! */
    unsigned max_w;
    uint64_t seed;
    int tid;
    atomic_int *found;
    uint32_t out_a12, out_a11, out_a10, out_a9;
    unsigned out_w;
    bool hit;
} OuterCtx;

static void *outer_worker(void *arg) {
    OuterCtx *ctx = (OuterCtx *)arg;
    const uint32_t A13 = ctx->A_fixed[16], A14 = ctx->A_fixed[17];
    const uint32_t A15 = ctx->A_fixed[18], A16 = ctx->A_fixed[19];
    const uint32_t c_w15 = A16 - S0(A15) - maj32(A15, A14, A13) - SHA256_K[15] - 440u;
    const uint32_t c_w14_base = A15 - S0(A14) - SHA256_K[14];
    const uint32_t c_w13_base = A14 - S0(A13) - SHA256_K[13];
    const uint32_t c_e15_base = A15 - S0(A14);
    const uint32_t c_e14_base = A14 - S0(A13);
    const unsigned max_w = ctx->max_w;

    uint64_t rng = ctx->seed ^ ((uint64_t)(ctx->tid + 1) * 0x9E3779B97F4A7C15ULL);
    uint32_t a12 = 0, a11 = 0, a10 = 0, a9 = 0;
    uint32_t m14_13_12 = 0, c_e15 = 0, c_w14 = 0, s0_a12 = 0;

    for (uint64_t step = 0; step < (1ULL << 30); ++step) {
        if ((step & 0xFFFFu) == 0u) {
            if (atomic_load_explicit(ctx->found, memory_order_relaxed)) break;
            a12 = (uint32_t)splitmix64(&rng);
            a11 = (uint32_t)splitmix64(&rng);
            a10 = (uint32_t)splitmix64(&rng);
            a9  = (uint32_t)splitmix64(&rng);
            m14_13_12 = maj32(A14, A13, a12);
            c_e15 = c_e15_base - m14_13_12;
            c_w14 = c_w14_base - m14_13_12;
            s0_a12 = S0(a12);
        } else {
            a9 += 0x9E3779B1u;
        }
        uint32_t E15 = c_e15 + a11;
        uint32_t E14 = c_e14_base + a10 - maj32(A13, a12, a11);
        uint32_t E13 = A13 + a9 - s0_a12 - maj32(a12, a11, a10);

        uint32_t E12 = c_w15 - S1(E15) - ch32(E15, E14, E13);
        uint32_t a8 = E12 - a12 + S0(a11) + maj32(a11, a10, a9);

        uint32_t E11 = c_w14 - S1(E14) - ch32(E14, E13, E12);
        uint32_t a7 = E11 - a11 + S0(a10) + maj32(a10, a9, a8);

        uint32_t a6 = 0xFFFFFFFFu - a10 + S0(a9) + maj32(a9, a8, a7);

        uint32_t W13 = c_w13_base - maj32(A13, a12, a11) - 0xFFFFFFFFu - S1(E13) - ch32(E13, E12, E11);
        if ((W13 & 0xFFu) != 0x80u) continue;

        uint32_t a5 = 0xFFFFFFFFu - a9 + S0(a8) + maj32(a8, a7, a6);
        unsigned w = popcnt32(a5 ^ a6);
        if (w <= max_w) {
            int expected = 0;
            if (atomic_compare_exchange_strong(ctx->found, &expected, 1)) {
                ctx->out_a12 = a12; ctx->out_a11 = a11;
                ctx->out_a10 = a10; ctx->out_a9  = a9;
                ctx->out_w   = w;
                ctx->hit = true;
            }
            break;
        }
    }
    return NULL;
}

typedef struct {
    uint32_t T[7];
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
    uint8_t out_msg[55];
    bool hit;
} InnerCtx;

static void inner_prepare(InnerCtx *ctx, const uint32_t T[7], uint32_t a12, uint32_t a11, uint32_t a10, uint32_t a9) {
    memset(ctx, 0, sizeof(*ctx));
    memcpy(ctx->T, T, sizeof(ctx->T));
    uint32_t *A = ctx->A;
    uint32_t *E = ctx->E;
    for (int k = 0; k < 4; ++k) {
        A[3 - k] = SHA224_IV[k];
        E[3 - k] = SHA224_IV[4 + k];
        A[22 - k] = T[k] - SHA224_IV[k];
    }
    for (int k = 0; k < 3; ++k) {
        E[22 - k] = T[4 + k] - SHA224_IV[4 + k];
    }
    /* Backward E-peel fixes A[15..13] (indices 18..16) */
    for (int i = 18; i >= 16; --i) {
        A[i] = E[i + 4] - A[i + 4] + S0(A[i + 3]) + maj32(A[i + 3], A[i + 2], A[i + 1]);
    }
    A[15] = a12; A[14] = a11; A[13] = a10; A[12] = a9;
    E[19] = calc_E19(A, 16);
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
    uint32_t C10 = A[14] - S0(A[13]) - maj32(A[13], A[12], A[11])
                   - (A[10] - S0(A[9]) - A[8]) - S1(E[13]) - E[12] - SHA256_K[10];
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
    for (uint64_t it = lo; it < fill_end; ++it) {
        uint32_t slot = (uint32_t)(it - lo);
        uint32_t a1 = (uint32_t)it;
        uint32_t w0 = a1 + c_W0, e1 = a1 + c_E1;
        uint32_t s0m = S0(a1) + maj32(a1, A0, Am1);
        uint32_t g1 = s0m + S1(e1) + ch32(e1, E0, Em1) + c_g1;
        uint32_t y1 = K16 - w0 + g1;
        buf_a1[slot] = a1; buf_e1[slot] = e1; buf_s0m[slot] = s0m; buf_g1[slot] = g1; buf_y1[slot] = y1;
        __builtin_prefetch(&htab[y1 & hmask], 0, 0);
    }

    uint64_t local_cnt = 0;
    for (uint64_t iter = lo; iter < hi; ++iter) {
        if ((local_cnt & 0xFFFFu) == 0u && atomic_load_explicit(ctx->found, memory_order_relaxed)) break;
        uint32_t slot = (uint32_t)((iter - lo) & (PREF_DIST - 1u));
        uint32_t a1 = buf_a1[slot], e1 = buf_e1[slot], s0m = buf_s0m[slot], g1 = buf_g1[slot], y1 = buf_y1[slot];

        uint64_t nxt = iter + PREF_DIST;
        if (nxt < hi) {
            uint32_t na1 = (uint32_t)nxt;
            uint32_t nw0 = na1 + c_W0, ne1 = na1 + c_E1;
            uint32_t ns0m = S0(na1) + maj32(na1, A0, Am1);
            uint32_t ng1 = ns0m + S1(ne1) + ch32(ne1, E0, Em1) + c_g1;
            uint32_t ny1 = K16 - nw0 + ng1;
            buf_a1[slot] = na1; buf_e1[slot] = ne1; buf_s0m[slot] = ns0m; buf_g1[slot] = ng1; buf_y1[slot] = ny1;
            __builtin_prefetch(&htab[ny1 & hmask], 0, 0);
        }

        ++local_cnt;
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
                        for (int j = 1; j <= 8; ++j) E[j + 3] = calc_E19(A, j);
                        uint32_t w[16];
                        for (int i = 0; i < 16; ++i) w[i] = calc_W19(A, E, i);
                        if ((w[13] & 0xFFu) == 0x80u && w[14] == 0u && w[15] == 440u) {
                            uint8_t blk[64];
                            for (int i = 0; i < 16; ++i) {
                                blk[4*i]     = (uint8_t)(w[i] >> 24);
                                blk[4*i + 1] = (uint8_t)(w[i] >> 16);
                                blk[4*i + 2] = (uint8_t)(w[i] >> 8);
                                blk[4*i + 3] = (uint8_t)(w[i]);
                            }
                            uint32_t chk[7];
                            sha224_hash_steps(blk, 55, 19, chk);
                            if (memcmp(chk, ctx->T, sizeof(chk)) == 0) {
                                int expected = 0;
                                if (atomic_compare_exchange_strong(ctx->found, &expected, 1)) {
                                    memcpy(ctx->out_msg, blk, 55);
                                    ctx->hit = true;
                                }
                                break;
                            }
                        }
                    }
                }
            }
        }
    }
    atomic_fetch_add_explicit(ctx->tested, local_cnt, memory_order_relaxed);
    return NULL;
}

static bool find_outer(const uint32_t T[7], unsigned max_w, int nthreads, uint64_t *rng,
                       uint32_t *out_a12, uint32_t *out_a11, uint32_t *out_a10, uint32_t *out_a9, unsigned *out_w) {
    uint32_t A[23], E[23];
    memset(A, 0, sizeof(A));
    memset(E, 0, sizeof(E));
    for (int k = 0; k < 4; ++k) {
        A[3 - k] = SHA224_IV[k];
        E[3 - k] = SHA224_IV[4 + k];
        A[22 - k] = T[k] - SHA224_IV[k];
    }
    for (int k = 0; k < 3; ++k) E[22 - k] = T[4 + k] - SHA224_IV[4 + k];
    for (int i = 18; i >= 16; --i) {
        A[i] = E[i + 4] - A[i + 4] + S0(A[i + 3]) + maj32(A[i + 3], A[i + 2], A[i + 1]);
    }

    atomic_int found = 0;
    pthread_t tids[3];
    OuterCtx ctxs[3];
    uint64_t base_seed = splitmix64(rng);
    for (int t = 0; t < nthreads; ++t) {
        memset(&ctxs[t], 0, sizeof(ctxs[t]));
        memcpy(ctxs[t].A_fixed, A, sizeof(A));
        ctxs[t].max_w = max_w;
        ctxs[t].seed = base_seed;
        ctxs[t].tid = t;
        ctxs[t].found = &found;
        pthread_create(&tids[t], NULL, outer_worker, &ctxs[t]);
    }
    for (int t = 0; t < nthreads; ++t) pthread_join(tids[t], NULL);
    for (int t = 0; t < nthreads; ++t) {
        if (ctxs[t].hit) {
            *out_a12 = ctxs[t].out_a12; *out_a11 = ctxs[t].out_a11;
            *out_a10 = ctxs[t].out_a10; *out_a9  = ctxs[t].out_a9;
            *out_w   = ctxs[t].out_w;
            return true;
        }
    }
    return false;
}

static bool parse_hex_target(const char *hex, uint32_t out[7]) {
    if (strlen(hex) != 56) return false;
    for (int i = 0; i < 7; ++i) {
        uint32_t v = 0;
        for (int j = 0; j < 8; ++j) {
            char c = hex[i * 8 + j];
            uint32_t d;
            if (c >= '0' && c <= '9') d = (uint32_t)(c - '0');
            else if (c >= 'a' && c <= 'f') d = (uint32_t)(c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') d = (uint32_t)(c - 'A' + 10);
            else return false;
            v = (v << 4) | d;
        }
        out[i] = v;
    }
    return true;
}

static bool check_official_vectors(void) {
    uint32_t d[7], w[7];
    sha224_hash_steps((const uint8_t *)"", 0, 64, d);
    parse_hex_target("d14a028c2a3a2bc9476102bb288234c415a2b01f828ea62ac5b3e42f", w);
    if (memcmp(d, w, sizeof(d)) != 0) return false;
    sha224_hash_steps((const uint8_t *)"abc", 3, 64, d);
    parse_hex_target("23097d223405d8228642a477bda255b32aadbce4bda0b3f7e36c9da7", w);
    if (memcmp(d, w, sizeof(d)) != 0) return false;
    return true;
}

int main(int argc, char **argv) {
    if (!check_official_vectors()) {
        fprintf(stderr, "FATAL: official FIPS 180-4 SHA-224 vectors failed!\n");
        return 1;
    }
    bool self_test = false;
    const char *target_hex = NULL;
    int threads = 3;
    uint64_t seed = 1ULL;
    unsigned max_w = 2u;
    unsigned tab_bits = 27u;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--self-test") == 0) self_test = true;
        else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) threads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) seed = strtoull(argv[++i], NULL, 10);
        else if (strcmp(argv[i], "--max-w") == 0 && i + 1 < argc) max_w = (unsigned)atoi(argv[++i]);
        else if (strcmp(argv[i], "--tab-bits") == 0 && i + 1 < argc) tab_bits = (unsigned)atoi(argv[++i]);
        else if (argv[i][0] != '-' && !target_hex) target_hex = argv[i];
    }
    if (self_test) target_hex = "00000000000000000000000000000000000000000000000000000000";
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <56-hex> [--threads 3] [--seed 1]\n", argv[0]);
        return 1;
    }
    if (threads < 1) threads = 1;
    if (threads > 3) threads = 3;

    uint32_t target[7];
    if (!parse_hex_target(target_hex, target)) {
        fprintf(stderr, "Invalid 56-hex target.\n");
        return 1;
    }

    double t_all = wall_sec();
    uint32_t hmask = 0;
    uint32_t *htab = build_H_table(tab_bits, &hmask);
    if (!htab) { fprintf(stderr, "OOM building H table.\n"); return 1; }
    double t_solve = wall_sec();

    uint64_t rng = seed ^ 0xD1B54A32D192ED03ULL;
    uint64_t total_tested = 0;
    uint8_t out_msg[55];
    bool solved = false;
    unsigned hit_w = 0;

    for (int attempt = 0; attempt < 64 && !solved; ++attempt) {
        uint32_t a12, a11, a10, a9;
        unsigned w = 0;
        if (!find_outer(target, max_w, threads, &rng, &a12, &a11, &a10, &a9, &w)) continue;
        InnerCtx base;
        inner_prepare(&base, target, a12, a11, a10, a9);

        atomic_int found = 0;
        atomic_uint_fast64_t tested = 0;
        pthread_t tids[3];
        InnerCtx ctxs[3];
        for (int t = 0; t < threads; ++t) {
            ctxs[t] = base;
            ctxs[t].htab = htab;
            ctxs[t].hmask = hmask;
            ctxs[t].found = &found;
            ctxs[t].tested = &tested;
            ctxs[t].tid = t;
            ctxs[t].nthreads = threads;
            ctxs[t].hit = false;
            pthread_create(&tids[t], NULL, inner_worker, &ctxs[t]);
        }
        for (int t = 0; t < threads; ++t) pthread_join(tids[t], NULL);
        total_tested += atomic_load(&tested);
        for (int t = 0; t < threads; ++t) {
            if (ctxs[t].hit) {
                memcpy(out_msg, ctxs[t].out_msg, 55);
                hit_w = w;
                solved = true;
                break;
            }
        }
    }
    double dt_solve = wall_sec() - t_solve;
    double dt_total = wall_sec() - t_all;
    free(htab);
    if (!solved) { fprintf(stderr, "No solution found.\n"); return 1; }

    printf("STATUS: PASS\n");
    printf("FAMILY: sha224\n");
    printf("STEPS: 19\n");
    printf("TARGET: %s\n", target_hex);
    printf("MESSAGE_HEX: ");
    for (int i = 0; i < 55; ++i) printf("%02x", out_msg[i]);
    printf("\n");
    printf("SOLVE_SEC: %.3f\n", dt_solve);
    printf("TOTAL_SEC: %.3f\n", dt_total);
    printf("TRIALS: %" PRIu64 "\n", total_tested);
    printf("W_DIST: %u\n", hit_w);
    return 0;
}
