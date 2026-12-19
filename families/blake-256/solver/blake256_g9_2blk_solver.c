/*
 * blake256_g9_2blk_solver.c — Standalone portable C11 CPU solver for
 * 9G (1.125-round, 9G / 112G) SHA-3 finalist BLAKE-256 (2-block padded, 119 B,
 * standard IV, salt = 0, big-endian, official SHA-3 bit-length padding + counter t).
 *
 * Algebraic method (1 residual 32-bit check per block, ~2-5 s total on 3T CPU):
 *   - Block 2 (Free CV -> Target, 119 B exact padding: M14=0, M15=952, M13&0xFF=0x81, t=952):
 *       Fixes 14 outer words (including m_13 = 0xXXXXXX81 for 100% valid padding) and sweeps
 *       the single 32-bit variable t0_a1 over [0, 2^32) in an 11-operation inner loop
 *       checking FIN_4: (v0_4 ^ v3_4 ^ v3_12) == T[4], yielding CV[0..7] and M2[0..15].
 *   - Block 1 (Standard IV -> arbitrary 256-bit CV, 64 B, t=512):
 *       Fixes 8 outer words and sweeps v2_7 over [0, 2^32) in a 23-operation inner loop
 *       checking G5.2: (v1_12 ^ t5_a1) == rotl32(t5_d1, 16u), yielding M1[0..15].
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread blake256_g9_2blk_solver.c -o blake256_g9_2blk_solver
 *
 * Usage:
 *   ./blake256_g9_2blk_solver --self-test
 *   ./blake256_g9_2blk_solver --target <64-hex> [--threads 3] [--seed 1]
 */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const uint32_t IV256[8] = {
    0x6A09E667u, 0xBB67AE85u, 0x3C6EF372u, 0xA54FF53Au,
    0x510E527Fu, 0x9B05688Cu, 0x1F83D9ABu, 0x5BE0CD19u
};

static const uint32_t C256[16] = {
    0x243F6A88u, 0x85A308D3u, 0x13198A2Eu, 0x03707344u,
    0xA4093822u, 0x299F31D0u, 0x082EFA98u, 0xEC4E6C89u,
    0x452821E6u, 0x38D01377u, 0xBE5466CFu, 0x34E90C6Cu,
    0xC0AC29B7u, 0xC97C50DDu, 0x3F84D5B5u, 0xB5470917u
};

static const uint8_t SIGMA[10][16] = {
    { 0,  1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 13, 14, 15},
    {14, 10,  4,  8,  9, 15, 13,  6,  1, 12,  0,  2, 11,  7,  5,  3},
    {11,  8, 12,  0,  5,  2, 15, 13, 10, 14,  3,  6,  7,  1,  9,  4},
    { 7,  9,  3,  1, 13, 12, 11, 14,  2,  6,  5, 10,  4,  0, 15,  8},
    { 9,  0,  5,  7,  2,  4, 10, 15, 14,  1, 11, 12,  6,  8,  3, 13},
    { 2, 12,  6, 10,  0, 11,  8,  3,  4, 13,  7,  5, 15, 14,  1,  9},
    {12,  5,  1, 15, 14, 13,  4, 10,  0,  7,  6,  3,  9,  2,  8, 11},
    {13, 11,  7, 14, 12,  1,  3,  9,  5,  0, 15,  4,  8,  6,  2, 10},
    { 6, 15, 14,  9, 11,  3,  0,  8, 12,  2, 13,  7,  1,  4, 10,  5},
    {10,  2,  8,  4,  7,  6,  1,  5, 15, 11,  9, 14,  3, 12, 13,  0}
};

static inline uint32_t rotr32(uint32_t x, unsigned n) { return (x >> n) | (x << (32u - n)); }
static inline uint32_t rotl32(uint32_t x, unsigned n) { return (x << n) | (x >> (32u - n)); }

static inline uint32_t load_be32(const uint8_t *p) {
    return ((uint32_t)p[0] << 24) | ((uint32_t)p[1] << 16) |
           ((uint32_t)p[2] << 8)  | ((uint32_t)p[3]);
}

static inline void store_be32(uint8_t *p, uint32_t v) {
    p[0] = (uint8_t)((v >> 24) & 0xFFu);
    p[1] = (uint8_t)((v >> 16) & 0xFFu);
    p[2] = (uint8_t)((v >> 8)  & 0xFFu);
    p[3] = (uint8_t)(v & 0xFFu);
}

static inline void g256(uint32_t v[16], int a, int b, int c, int d,
                        uint32_t m0, uint32_t c1, uint32_t m1, uint32_t c0) {
    v[a] = v[a] + v[b] + (m0 ^ c1);
    v[d] = rotr32(v[d] ^ v[a], 16u);
    v[c] = v[c] + v[d];
    v[b] = rotr32(v[b] ^ v[c], 12u);
    v[a] = v[a] + v[b] + (m1 ^ c0);
    v[d] = rotr32(v[d] ^ v[a], 8u);
    v[c] = v[c] + v[d];
    v[b] = rotr32(v[b] ^ v[c], 7u);
}

static void blake256_hash_gsteps(const uint8_t *msg, size_t len, int g_steps, uint8_t out[32]) {
    static const int GROUPS[8][4] = {
        {0, 4,  8, 12}, {1, 5,  9, 13}, {2, 6, 10, 14}, {3, 7, 11, 15},
        {0, 5, 10, 15}, {1, 6, 11, 12}, {2, 7,  8, 13}, {3, 4,  9, 14}
    };
    uint8_t buf[192];
    size_t rem = len % 64;
    size_t nblk = (len / 64) + ((rem <= 55) ? 1 : 2);
    memset(buf, 0, nblk * 64);
    if (len > 0) memcpy(buf, msg, len);
    if (rem == 55) {
        buf[len] = 0x81u;
    } else {
        buf[len] = 0x80u;
        buf[nblk * 64 - 9] = 0x01u;
    }
    uint64_t bitlen = (uint64_t)len * 8ULL;
    store_be32(buf + nblk * 64 - 8, (uint32_t)(bitlen >> 32));
    store_be32(buf + nblk * 64 - 4, (uint32_t)(bitlen & 0xFFFFFFFFULL));

    uint32_t h[8];
    memcpy(h, IV256, sizeof(h));
    int steps = (g_steps > 112) ? 112 : g_steps;
    for (size_t blk = 0; blk < nblk; blk++) {
        uint32_t m[16];
        for (int i = 0; i < 16; i++) m[i] = load_be32(buf + blk * 64 + (size_t)i * 4);
        size_t start_b = blk * 64;
        uint64_t t = (start_b >= len) ? 0ULL : (uint64_t)((len < (blk + 1) * 64) ? len : (blk + 1) * 64) * 8ULL;
        uint32_t t0 = (uint32_t)(t & 0xFFFFFFFFULL);
        uint32_t t1 = (uint32_t)(t >> 32);
        uint32_t v[16];
        for (int i = 0; i < 8; i++) v[i] = h[i];
        v[8]  = C256[0];      v[9]  = C256[1];      v[10] = C256[2];      v[11] = C256[3];
        v[12] = t0 ^ C256[4]; v[13] = t0 ^ C256[5]; v[14] = t1 ^ C256[6]; v[15] = t1 ^ C256[7];
        for (int g = 0; g < steps; g++) {
            const uint8_t *s = SIGMA[(g / 8) % 10];
            int gi = g % 8;
            int i0 = s[2 * gi], i1 = s[2 * gi + 1];
            g256(v, GROUPS[gi][0], GROUPS[gi][1], GROUPS[gi][2], GROUPS[gi][3],
                 m[i0], C256[i1], m[i1], C256[i0]);
        }
        for (int i = 0; i < 8; i++) h[i] ^= v[i] ^ v[i + 8];
    }
    for (int i = 0; i < 8; i++) store_be32(out + 4 * i, h[i]);
}

static inline uint64_t splitmix64(uint64_t *state) {
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

/* ==================== BLOCK 2 (Free CV -> Target, 119B padded, t=952) ==================== */

typedef struct {
    uint32_t T[8];
    uint32_t v0_8, v0_12;
    uint32_t rot_t0_b1_12, v1_8, rot_t5_d1_16;
    uint32_t v1_1_plus_v1_6, t8_a1_plus_b1, t8_d1, t8_c1, t8_b1;
    uint32_t t0_b1, v2_1, t5_b1, t4_a1, v1_5;
    uint32_t v0_1, v0_2, v0_3, v0_5, v0_6, v0_7;
    uint32_t m_2, m_3, m_4, m_5, m_6, m_7, m_9, m_12, m_13, m_14, m_15;
} B2Outer;

static void init_b2_outer(B2Outer *o, const uint32_t T[8], uint64_t seed) {
    uint64_t st = seed;
    memcpy(o->T, T, sizeof(o->T));

    const uint32_t v0_8  = C256[0], v0_9 = C256[1], v0_10 = C256[2], v0_11 = C256[3];
    const uint32_t v0_12 = 952u ^ C256[4], v0_13 = 952u ^ C256[5];
    const uint32_t v0_14 = C256[6], v0_15 = C256[7];
    const uint32_t m_14  = 0u, m_15 = 952u;

    uint32_t m_13  = ((uint32_t)splitmix64(&st) & 0xFFFFFF00u) | 0x81u;
    uint32_t t1_d1 = (uint32_t)splitmix64(&st);
    uint32_t t2_a1 = (uint32_t)splitmix64(&st);
    uint32_t v1_10 = (uint32_t)splitmix64(&st);
    uint32_t t4_d1 = (uint32_t)splitmix64(&st);
    uint32_t t4_b1 = (uint32_t)splitmix64(&st);
    uint32_t t1_b1 = (uint32_t)splitmix64(&st);
    uint32_t v2_15 = (uint32_t)splitmix64(&st);
    uint32_t v2_2  = (uint32_t)splitmix64(&st);
    uint32_t t6_c1 = (uint32_t)splitmix64(&st);
    uint32_t t2_b1 = (uint32_t)splitmix64(&st);
    uint32_t t3_d1 = (uint32_t)splitmix64(&st);
    uint32_t t5_d1 = (uint32_t)splitmix64(&st);
    uint32_t t7_c1 = (uint32_t)splitmix64(&st);

    uint32_t t1_a1 = rotl32(t1_d1, 16u) ^ v0_13;
    uint32_t t1_c1 = v0_9 + t1_d1;
    uint32_t t2_d1 = rotr32(v0_14 ^ t2_a1, 16u);
    uint32_t t2_c1 = v0_10 + t2_d1;
    uint32_t v1_14 = v1_10 - t2_c1;
    uint32_t v1_2  = rotl32(v1_14, 8u) ^ t2_d1;
    uint32_t t4_c1 = v1_10 + t4_d1;
    uint32_t v1_5  = rotl32(t4_b1, 12u) ^ t4_c1;
    uint32_t v0_5  = rotl32(t1_b1, 12u) ^ t1_c1;
    uint32_t v1_9  = rotl32(v1_5, 7u) ^ t1_b1;
    uint32_t v1_13 = v1_9 - t1_c1;
    uint32_t v1_1  = rotl32(v1_13, 8u) ^ t1_d1;
    uint32_t m_3   = (v1_1 - t1_a1 - t1_b1) ^ C256[2];
    uint32_t v2_0  = rotl32(v2_15, 8u) ^ t4_d1;
    uint32_t v2_10 = t4_c1 + v2_15;
    uint32_t v2_5  = rotr32(t4_b1 ^ v2_10, 7u);
    uint32_t v2_13 = T[5] ^ v0_5 ^ v2_5;
    uint32_t t6_d1 = rotl32(v2_13, 8u) ^ v2_2;
    uint32_t v0_2  = T[2] ^ v2_2 ^ v2_10;
    uint32_t t6_a1 = rotl32(t6_d1, 16u) ^ v1_13;
    uint32_t t6_b1 = v2_2 - t6_a1 - (m_13 ^ C256[12]);
    uint32_t v1_8  = t6_c1 - t6_d1;
    uint32_t v1_7  = rotl32(t6_b1, 12u) ^ t6_c1;
    uint32_t v2_8  = t6_c1 + v2_13;
    uint32_t v2_7  = rotr32(t6_b1 ^ v2_8, 7u);
    uint32_t v0_7  = T[7] ^ v2_7 ^ v2_15;
    uint32_t m_12  = (t6_a1 - v1_2 - v1_7) ^ C256[13];
    uint32_t v0_6  = rotl32(t2_b1, 12u) ^ t2_c1;
    uint32_t m_5   = (v1_2 - t2_a1 - t2_b1) ^ C256[4];
    uint32_t v1_6  = rotr32(t2_b1 ^ v1_10, 7u);
    uint32_t m_4   = (t2_a1 - v0_2 - v0_6) ^ C256[5];
    uint32_t t3_a1 = rotl32(t3_d1, 16u) ^ v0_15;
    uint32_t t3_c1 = v0_11 + t3_d1;
    uint32_t t3_b1 = rotr32(v0_7 ^ t3_c1, 12u);
    uint32_t v1_11 = rotl32(v1_7, 7u) ^ t3_b1;
    uint32_t v1_15 = v1_11 - t3_c1;
    uint32_t t4_a1 = rotl32(t4_d1, 16u) ^ v1_15;
    uint32_t m_9   = (v2_0 - t4_a1 - t4_b1) ^ C256[8];
    uint32_t v1_3  = rotl32(v1_15, 8u) ^ t3_d1;
    uint32_t m_7   = (v1_3 - t3_a1 - t3_b1) ^ C256[6];
    uint32_t t5_c1 = v1_11 + t5_d1;
    uint32_t t5_b1 = rotr32(v1_6 ^ t5_c1, 12u);
    uint32_t t7_d1 = t7_c1 - v1_9;
    uint32_t t7_a1 = rotl32(t7_d1, 16u) ^ v1_14;
    uint32_t v1_4  = t7_a1 - v1_3 - (m_14 ^ C256[15]);
    uint32_t t7_b1 = rotr32(v1_4 ^ t7_c1, 12u);
    uint32_t v2_3  = t7_a1 + t7_b1 + (m_15 ^ C256[14]);
    uint32_t v2_14 = rotr32(t7_d1 ^ v2_3, 8u);
    uint32_t v2_9  = t7_c1 + v2_14;
    uint32_t v2_4  = rotr32(t7_b1 ^ v2_9, 7u);
    uint32_t t8_a1 = v2_0 + v2_4 + (m_14 ^ C256[10]);
    uint32_t v2_6  = T[6] ^ v0_6 ^ v2_14;
    uint32_t t0_b1 = rotl32(v1_4, 7u) ^ v1_8;
    uint32_t v2_11 = rotl32(v2_6, 7u) ^ t5_b1;
    uint32_t v0_3  = T[3] ^ v2_3 ^ v2_11;
    uint32_t m_6   = (t3_a1 - v0_3 - v0_7) ^ C256[7];
    uint32_t v2_12 = v2_11 - t5_c1;
    uint32_t t8_d1 = rotr32(v2_12 ^ t8_a1, 16u);
    uint32_t t8_c1 = v2_8 + t8_d1;
    uint32_t t8_b1 = rotr32(v2_4 ^ t8_c1, 12u);
    uint32_t v2_1  = rotl32(v2_12, 8u) ^ t5_d1;
    uint32_t v0_1  = T[1] ^ v2_1 ^ v2_9;
    uint32_t m_2   = (t1_a1 - v0_1 - v0_5) ^ C256[3];

    o->v0_8 = v0_8; o->v0_12 = v0_12;
    o->rot_t0_b1_12 = rotl32(t0_b1, 12u);
    o->v1_8 = v1_8;
    o->rot_t5_d1_16 = rotl32(t5_d1, 16u);
    o->v1_1_plus_v1_6 = v1_1 + v1_6;
    o->t8_a1_plus_b1 = t8_a1 + t8_b1;
    o->t8_d1 = t8_d1; o->t8_c1 = t8_c1; o->t8_b1 = t8_b1;
    o->t0_b1 = t0_b1; o->v2_1 = v2_1; o->t5_b1 = t5_b1; o->t4_a1 = t4_a1; o->v1_5 = v1_5;
    o->v0_1 = v0_1; o->v0_2 = v0_2; o->v0_3 = v0_3; o->v0_5 = v0_5; o->v0_6 = v0_6; o->v0_7 = v0_7;
    o->m_2 = m_2; o->m_3 = m_3; o->m_4 = m_4; o->m_5 = m_5; o->m_6 = m_6; o->m_7 = m_7;
    o->m_9 = m_9; o->m_12 = m_12; o->m_13 = m_13; o->m_14 = m_14; o->m_15 = m_15;
}

typedef struct {
    const B2Outer *o;
    int tid;
    int nthreads;
    atomic_int *found;
    atomic_uint_fast64_t *evals;
    uint32_t win_cv[8];
    uint32_t win_m[16];
    int won;
} B2Worker;

static void *b2_worker_fn(void *argp) {
    B2Worker *w = (B2Worker *)argp;
    const B2Outer *o = w->o;
    const uint32_t v0_8 = o->v0_8, v0_12 = o->v0_12;
    const uint32_t rot_t0_b1_12 = o->rot_t0_b1_12, v1_8 = o->v1_8;
    const uint32_t rot_t5_d1_16 = o->rot_t5_d1_16;
    const uint32_t v1_1_plus_v1_6 = o->v1_1_plus_v1_6;
    const uint32_t t8_a1_plus_b1 = o->t8_a1_plus_b1;
    const uint32_t t8_d1 = o->t8_d1, t8_c1 = o->t8_c1, t8_b1 = o->t8_b1;
    const uint32_t T4 = o->T[4];
    const uint32_t C11_xor_C14 = C256[11] ^ C256[14];

    uint64_t total = 1ULL << 32;
    uint64_t chunk = (total + (uint64_t)w->nthreads - 1ULL) / (uint64_t)w->nthreads;
    uint64_t start = (uint64_t)w->tid * chunk;
    uint64_t end = start + chunk;
    if (end > total) end = total;

    uint64_t cnt = 0;
    for (uint64_t idx = start; idx < end; idx++) {
        if ((cnt & 0x3FFFFULL) == 0ULL &&
            atomic_load_explicit(w->found, memory_order_relaxed)) break;
        cnt++;
        uint32_t t0_a1 = (uint32_t)idx;
        uint32_t t0_d1 = rotr32(v0_12 ^ t0_a1, 16u);
        uint32_t t0_c1 = v0_8 + t0_d1;
        uint32_t v0_4  = rot_t0_b1_12 ^ t0_c1;
        uint32_t v1_12 = v1_8 - t0_c1;
        uint32_t t5_a1 = rot_t5_d1_16 ^ v1_12;
        uint32_t v3_0  = t8_a1_plus_b1 + ((t5_a1 - v1_1_plus_v1_6) ^ C11_xor_C14);
        uint32_t v3_12 = rotr32(t8_d1 ^ v3_0, 8u);
        uint32_t v3_8  = t8_c1 + v3_12;
        uint32_t v3_4  = rotr32(t8_b1 ^ v3_8, 7u);
        if ((v0_4 ^ v3_4 ^ v3_12) == T4) {
            uint32_t m_10 = (t5_a1 - v1_1_plus_v1_6) ^ C256[11];
            uint32_t m_11 = (o->v2_1 - t5_a1 - o->t5_b1) ^ C256[10];
            uint32_t v1_0 = rotl32(v1_12, 8u) ^ t0_d1;
            uint32_t m_8  = (o->t4_a1 - v1_0 - o->v1_5) ^ C256[9];
            uint32_t v0_0 = o->T[0] ^ v3_0 ^ v3_8;
            uint32_t m_0  = (t0_a1 - v0_0 - v0_4) ^ C256[1];
            uint32_t m_1  = (v1_0 - t0_a1 - o->t0_b1) ^ C256[0];

            w->win_cv[0] = v0_0; w->win_cv[1] = o->v0_1; w->win_cv[2] = o->v0_2; w->win_cv[3] = o->v0_3;
            w->win_cv[4] = v0_4; w->win_cv[5] = o->v0_5; w->win_cv[6] = o->v0_6; w->win_cv[7] = o->v0_7;
            w->win_m[0] = m_0; w->win_m[1] = m_1; w->win_m[2] = o->m_2; w->win_m[3] = o->m_3;
            w->win_m[4] = o->m_4; w->win_m[5] = o->m_5; w->win_m[6] = o->m_6; w->win_m[7] = o->m_7;
            w->win_m[8] = m_8; w->win_m[9] = o->m_9; w->win_m[10] = m_10; w->win_m[11] = m_11;
            w->win_m[12] = o->m_12; w->win_m[13] = o->m_13; w->win_m[14] = o->m_14; w->win_m[15] = o->m_15;
            w->won = 1;
            atomic_store_explicit(w->found, 1, memory_order_relaxed);
            break;
        }
    }
    atomic_fetch_add_explicit(w->evals, cnt, memory_order_relaxed);
    return NULL;
}

static int solve_block2(const uint32_t T[8], int nthreads, uint64_t seed,
                        uint32_t cv_out[8], uint32_t M2_out[16], uint64_t *evals_out) {
    uint64_t tot = 0;
    for (uint64_t ep = 0; ep < 32ULL; ep++) {
        B2Outer o;
        init_b2_outer(&o, T, seed ^ (ep * 0x9E3779B97F4A7C15ULL) ^ 0x123456789ABCDEF0ULL);
        atomic_int found = 0;
        atomic_uint_fast64_t ev = 0;
        pthread_t th[3];
        B2Worker wa[3];
        for (int t = 0; t < nthreads; t++) {
            memset(&wa[t], 0, sizeof(wa[t]));
            wa[t].o = &o; wa[t].tid = t; wa[t].nthreads = nthreads;
            wa[t].found = &found; wa[t].evals = &ev;
            pthread_create(&th[t], NULL, b2_worker_fn, &wa[t]);
        }
        for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
        tot += atomic_load(&ev);
        for (int t = 0; t < nthreads; t++) {
            if (wa[t].won) {
                memcpy(cv_out, wa[t].win_cv, 32);
                memcpy(M2_out, wa[t].win_m, 64);
                *evals_out = tot;
                return 1;
            }
        }
    }
    *evals_out = tot;
    return 0;
}

/* ==================== BLOCK 1 (Standard IV -> arbitrary 256-bit CV, t=512) ==================== */

typedef struct {
    uint32_t v0[16];
    uint32_t D[8];
    uint32_t v2_8, v1_7, v2_0, v1_10, v1_15, v1_9, v1_2;
    uint32_t rot_v1_4_7, rot_t5_d1_16, v1_6_plus_m10_c11;
    uint32_t v2_1, t5_b1;
    uint32_t m_4, m_5, m_6, m_7, m_10, m_14, m_15;
} B1Outer;

static void init_b1_outer(B1Outer *o, const uint32_t CV[8], uint64_t seed) {
    uint64_t st = seed;
    for (int i = 0; i < 8; i++) {
        o->v0[i] = IV256[i];
        o->D[i]  = CV[i] ^ IV256[i];
    }
    o->v0[8]  = C256[0];        o->v0[9]  = C256[1];
    o->v0[10] = C256[2];        o->v0[11] = C256[3];
    o->v0[12] = 512u ^ C256[4]; o->v0[13] = 512u ^ C256[5];
    o->v0[14] = C256[6];        o->v0[15] = C256[7];

    const uint32_t *v0 = o->v0;
    const uint32_t *D  = o->D;

    uint32_t v3_8  = (uint32_t)splitmix64(&st);
    uint32_t v2_11 = (uint32_t)splitmix64(&st);
    uint32_t v3_12 = (uint32_t)splitmix64(&st);
    uint32_t m_4   = (uint32_t)splitmix64(&st);
    uint32_t v1_10 = (uint32_t)splitmix64(&st);
    uint32_t m_6   = (uint32_t)splitmix64(&st);
    uint32_t v2_6  = (uint32_t)splitmix64(&st);
    uint32_t m_15  = (uint32_t)splitmix64(&st);

    /* G2 (2,6,10,14; m4^C5, m5^C4) */
    uint32_t t2_a1 = v0[2] + v0[6] + (m_4 ^ C256[5]);
    uint32_t t2_d1 = rotr32(v0[14] ^ t2_a1, 16u);
    uint32_t t2_c1 = v0[10] + t2_d1;
    uint32_t t2_b1 = rotr32(v0[6] ^ t2_c1, 12u);
    uint32_t v1_14 = v1_10 - t2_c1;
    uint32_t v1_6  = rotr32(t2_b1 ^ v1_10, 7u);
    uint32_t v1_2  = t2_d1 ^ rotl32(v1_14, 8u);
    uint32_t m_5   = (v1_2 - t2_a1 - t2_b1) ^ C256[4];

    /* G3 first half (3,7,11,15; m6^C7, m7^C6) */
    uint32_t t3_a1 = v0[3] + v0[7] + (m_6 ^ C256[7]);
    uint32_t t3_d1 = rotr32(v0[15] ^ t3_a1, 16u);
    uint32_t t3_c1 = v0[11] + t3_d1;
    uint32_t t3_b1 = rotr32(v0[7] ^ t3_c1, 12u);

    uint32_t v3_0  = v3_8 ^ D[0];
    uint32_t v2_3  = v2_11 ^ D[3];
    uint32_t v3_4  = v3_12 ^ D[4];
    uint32_t v2_14 = v2_6 ^ D[6];

    /* G5 partial */
    uint32_t t5_b1 = rotl32(v2_6, 7u) ^ v2_11;
    uint32_t t5_c1 = rotl32(t5_b1, 12u) ^ v1_6;
    uint32_t v2_12 = v2_11 - t5_c1;

    /* G8 (0,4,8,12; m14^C10, m10^C14) */
    uint32_t t8_c1 = v3_8 - v3_12;
    uint32_t t8_d1 = rotl32(v3_12, 8u) ^ v3_0;
    uint32_t t8_b1 = rotl32(v3_4, 7u) ^ v3_8;
    uint32_t v2_8  = t8_c1 - t8_d1;
    uint32_t v2_4  = rotl32(t8_b1, 12u) ^ t8_c1;
    uint32_t t8_a1 = rotl32(t8_d1, 16u) ^ v2_12;
    uint32_t m_10  = (v3_0 - t8_a1 - t8_b1) ^ C256[14];

    /* G7 (3,4,9,14; m14^C15, m15^C14) */
    uint32_t t7_d1 = rotl32(v2_14, 8u) ^ v2_3;
    uint32_t t7_a1 = rotl32(t7_d1, 16u) ^ v1_14;
    uint32_t t7_b1 = v2_3 - t7_a1 - (m_15 ^ C256[14]);
    uint32_t v2_9  = rotl32(v2_4, 7u) ^ t7_b1;
    uint32_t v2_1  = v2_9 ^ D[1];
    uint32_t t7_c1 = v2_9 - v2_14;
    uint32_t v1_9  = t7_c1 - t7_d1;
    uint32_t v1_4  = rotl32(t7_b1, 12u) ^ t7_c1;

    /* G5 & G3 completion */
    uint32_t t5_d1 = rotl32(v2_12, 8u) ^ v2_1;
    uint32_t v1_11 = t5_c1 - t5_d1;
    uint32_t v1_15 = v1_11 - t3_c1;
    uint32_t v1_7  = rotr32(t3_b1 ^ v1_11, 7u);
    uint32_t v1_3  = t3_d1 ^ rotl32(v1_15, 8u);
    uint32_t m_7   = (v1_3 - t3_a1 - t3_b1) ^ C256[6];

    uint32_t m_14  = (t7_a1 - v1_3 - v1_4) ^ C256[15];
    uint32_t v2_0  = t8_a1 - v2_4 - (m_14 ^ C256[10]);

    o->v2_8 = v2_8; o->v1_7 = v1_7; o->v2_0 = v2_0; o->v1_10 = v1_10;
    o->v1_15 = v1_15; o->v1_9 = v1_9; o->v1_2 = v1_2;
    o->rot_v1_4_7 = rotl32(v1_4, 7u);
    o->rot_t5_d1_16 = rotl32(t5_d1, 16u);
    o->v1_6_plus_m10_c11 = v1_6 + (m_10 ^ C256[11]);
    o->v2_1 = v2_1; o->t5_b1 = t5_b1;
    o->m_4 = m_4; o->m_5 = m_5; o->m_6 = m_6; o->m_7 = m_7;
    o->m_10 = m_10; o->m_14 = m_14; o->m_15 = m_15;
}

typedef struct {
    const B1Outer *o;
    int tid;
    int nthreads;
    atomic_int *found;
    atomic_uint_fast64_t *evals;
    uint32_t win_m[16];
    int won;
} B1Worker;

static void *b1_worker_fn(void *argp) {
    B1Worker *w = (B1Worker *)argp;
    const B1Outer *o = w->o;
    const uint32_t v0_0 = o->v0[0], v0_1 = o->v0[1], v0_4 = o->v0[4], v0_5 = o->v0[5];
    const uint32_t v0_8 = o->v0[8], v0_9 = o->v0[9], v0_12 = o->v0[12], v0_13 = o->v0[13];
    const uint32_t D2 = o->D[2], D5 = o->D[5], D7 = o->D[7];
    const uint32_t v2_8 = o->v2_8, v1_7 = o->v1_7, v2_0 = o->v2_0;
    const uint32_t v1_10 = o->v1_10, v1_15 = o->v1_15, v1_9 = o->v1_9;
    const uint32_t rot_v1_4_7 = o->rot_v1_4_7, rot_t5_d1_16 = o->rot_t5_d1_16;
    const uint32_t v1_6_plus_m10_c11 = o->v1_6_plus_m10_c11;

    uint64_t total = 1ULL << 32;
    uint64_t chunk = (total + (uint64_t)w->nthreads - 1ULL) / (uint64_t)w->nthreads;
    uint64_t start = (uint64_t)w->tid * chunk;
    uint64_t end = start + chunk;
    if (end > total) end = total;

    uint64_t cnt = 0;
    for (uint64_t idx = start; idx < end; idx++) {
        if ((cnt & 0x3FFFFULL) == 0ULL &&
            atomic_load_explicit(w->found, memory_order_relaxed)) break;
        cnt++;
        uint32_t v2_7  = (uint32_t)idx;
        uint32_t v2_15 = v2_7 ^ D7;
        uint32_t t6_b1 = rotl32(v2_7, 7u) ^ v2_8;
        uint32_t t6_c1 = rotl32(t6_b1, 12u) ^ v1_7;
        uint32_t v2_13 = v2_8 - t6_c1;
        uint32_t v2_5  = v2_13 ^ D5;

        uint32_t t4_d1 = rotl32(v2_15, 8u) ^ v2_0;
        uint32_t t4_c1 = v1_10 + t4_d1;
        uint32_t v2_10 = t4_c1 + v2_15;
        uint32_t t4_b1 = rotl32(v2_5, 7u) ^ v2_10;
        uint32_t v1_5  = rotl32(t4_b1, 12u) ^ t4_c1;
        uint32_t v2_2  = v2_10 ^ D2;

        uint32_t t6_d1 = rotl32(v2_13, 8u) ^ v2_2;
        uint32_t v1_8  = t6_c1 - t6_d1;

        uint32_t t0_b1 = rot_v1_4_7 ^ v1_8;
        uint32_t t0_c1 = rotl32(t0_b1, 12u) ^ v0_4;
        uint32_t v1_12 = v1_8 - t0_c1;

        uint32_t t1_b1 = rotl32(v1_5, 7u) ^ v1_9;
        uint32_t t1_c1 = rotl32(t1_b1, 12u) ^ v0_5;
        uint32_t v1_13 = v1_9 - t1_c1;
        uint32_t t1_d1 = t1_c1 - v0_9;
        uint32_t v1_1  = t1_d1 ^ rotl32(v1_13, 8u);

        uint32_t t5_a1 = v1_1 + v1_6_plus_m10_c11;
        if ((v1_12 ^ t5_a1) == rot_t5_d1_16) {
            uint32_t t4_a1 = rotl32(t4_d1, 16u) ^ v1_15;
            uint32_t m_9   = (v2_0 - t4_a1 - t4_b1) ^ C256[8];
            uint32_t t6_a1 = rotl32(t6_d1, 16u) ^ v1_13;
            uint32_t m_13  = (v2_2 - t6_a1 - t6_b1) ^ C256[12];
            uint32_t m_11  = (o->v2_1 - t5_a1 - o->t5_b1) ^ C256[10];
            uint32_t m_12  = (t6_a1 - o->v1_2 - v1_7) ^ C256[13];
            uint32_t t0_d1 = t0_c1 - v0_8;
            uint32_t v1_0  = t0_d1 ^ rotl32(v1_12, 8u);
            uint32_t t1_a1 = rotl32(t1_d1, 16u) ^ v0_13;
            uint32_t m_3   = (v1_1 - t1_a1 - t1_b1) ^ C256[2];
            uint32_t m_8   = (t4_a1 - v1_0 - v1_5) ^ C256[9];
            uint32_t t0_a1 = rotl32(t0_d1, 16u) ^ v0_12;
            uint32_t m_1   = (v1_0 - t0_a1 - t0_b1) ^ C256[0];
            uint32_t m_2   = (t1_a1 - v0_1 - v0_5) ^ C256[3];
            uint32_t m_0   = (t0_a1 - v0_0 - v0_4) ^ C256[1];

            w->win_m[0] = m_0; w->win_m[1] = m_1; w->win_m[2] = m_2; w->win_m[3] = m_3;
            w->win_m[4] = o->m_4; w->win_m[5] = o->m_5; w->win_m[6] = o->m_6; w->win_m[7] = o->m_7;
            w->win_m[8] = m_8; w->win_m[9] = m_9; w->win_m[10] = o->m_10; w->win_m[11] = m_11;
            w->win_m[12] = m_12; w->win_m[13] = m_13; w->win_m[14] = o->m_14; w->win_m[15] = o->m_15;
            w->won = 1;
            atomic_store_explicit(w->found, 1, memory_order_relaxed);
            break;
        }
    }
    atomic_fetch_add_explicit(w->evals, cnt, memory_order_relaxed);
    return NULL;
}

static int solve_block1(const uint32_t CV[8], int nthreads, uint64_t seed,
                        uint32_t M1_out[16], uint64_t *evals_out) {
    uint64_t tot = 0;
    for (uint64_t ep = 0; ep < 32ULL; ep++) {
        B1Outer o;
        init_b1_outer(&o, CV, seed ^ (ep * 0xBF58476D1CE4E5B9ULL) ^ 0xFEDCBA9876543210ULL);
        atomic_int found = 0;
        atomic_uint_fast64_t ev = 0;
        pthread_t th[3];
        B1Worker wa[3];
        for (int t = 0; t < nthreads; t++) {
            memset(&wa[t], 0, sizeof(wa[t]));
            wa[t].o = &o; wa[t].tid = t; wa[t].nthreads = nthreads;
            wa[t].found = &found; wa[t].evals = &ev;
            pthread_create(&th[t], NULL, b1_worker_fn, &wa[t]);
        }
        for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
        tot += atomic_load(&ev);
        for (int t = 0; t < nthreads; t++) {
            if (wa[t].won) {
                memcpy(M1_out, wa[t].win_m, 64);
                *evals_out = tot;
                return 1;
            }
        }
    }
    *evals_out = tot;
    return 0;
}

static int solve_full_2blk(const uint8_t target[32], int nthreads, uint64_t seed,
                           uint8_t msg[119], double *tb2, double *tb1,
                           uint64_t *ev2, uint64_t *ev1) {
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 3) nthreads = 3;
    uint32_t T[8], CV[8], M1[16], M2[16];
    for (int i = 0; i < 8; i++) T[i] = load_be32(target + 4 * i);

    double t0 = now_sec();
    if (!solve_block2(T, nthreads, seed, CV, M2, ev2)) return 0;
    *tb2 = now_sec() - t0;

    double t1 = now_sec();
    if (!solve_block1(CV, nthreads, seed + 777ULL, M1, ev1)) return 0;
    *tb1 = now_sec() - t1;

    uint8_t full[128];
    for (int i = 0; i < 16; i++) {
        store_be32(full + 4 * i, M1[i]);
        store_be32(full + 64 + 4 * i, M2[i]);
    }
    memcpy(msg, full, 119);
    uint8_t check[32];
    blake256_hash_gsteps(msg, 119, 9, check);
    return memcmp(check, target, 32) == 0;
}

static int parse_hex(const char *hex, uint8_t *out, size_t nbytes) {
    if (strlen(hex) != nbytes * 2) return -1;
    for (size_t i = 0; i < nbytes; i++) {
        unsigned hi, lo;
        char c0 = hex[2 * i], c1 = hex[2 * i + 1];
        if (c0 >= '0' && c0 <= '9') hi = (unsigned)(c0 - '0');
        else if (c0 >= 'a' && c0 <= 'f') hi = (unsigned)(c0 - 'a' + 10);
        else if (c0 >= 'A' && c0 <= 'F') hi = (unsigned)(c0 - 'A' + 10);
        else return -1;
        if (c1 >= '0' && c1 <= '9') lo = (unsigned)(c1 - '0');
        else if (c1 >= 'a' && c1 <= 'f') lo = (unsigned)(c1 - 'a' + 10);
        else if (c1 >= 'A' && c1 <= 'F') lo = (unsigned)(c1 - 'A' + 10);
        else return -1;
        out[i] = (uint8_t)((hi << 4) | lo);
    }
    return 0;
}

static int self_test(int nthreads) {
    uint8_t dig[32], want[32];
    blake256_hash_gsteps((const uint8_t *)"", 0, 112, dig);
    parse_hex("716f6e863f744b9ac22c97ec7b76ea5f5908bc5b2f67c61510bfc4751384ea7a", want, 32);
    if (memcmp(dig, want, 32) != 0) {
        fprintf(stderr, "FAIL: full 14R BLAKE-256 empty vector mismatch\n");
        return 1;
    }
    blake256_hash_gsteps((const uint8_t *)"abc", 3, 112, dig);
    parse_hex("1833a9fa7cf4086bd5fda73da32e5a1d75b4c3f89d5c436369f9d78bb2da5c28", want, 32);
    if (memcmp(dig, want, 32) != 0) {
        fprintf(stderr, "FAIL: full 14R BLAKE-256 'abc' vector mismatch\n");
        return 1;
    }
    const char *fox = "The quick brown fox jumps over the lazy dog";
    blake256_hash_gsteps((const uint8_t *)fox, strlen(fox), 112, dig);
    parse_hex("7576698ee9cad30173080678e5965916adbb11cb5245d386bf1ffda1cb26c9d7", want, 32);
    if (memcmp(dig, want, 32) != 0) {
        fprintf(stderr, "FAIL: full 14R BLAKE-256 fox vector mismatch\n");
        return 1;
    }

    uint8_t tgt[32], msg[119], d9[32], d8[32], d10[32], df[32], msgf[119];
    memset(tgt, 0, sizeof(tgt));
    double tb2 = 0.0, tb1 = 0.0;
    uint64_t ev2 = 0, ev1 = 0;
    if (!solve_full_2blk(tgt, nthreads, 1ULL, msg, &tb2, &tb1, &ev2, &ev1)) {
        fprintf(stderr, "FAIL: 9G BLAKE-256 2-block solve failed\n");
        return 1;
    }
    blake256_hash_gsteps(msg, 119, 9, d9);
    blake256_hash_gsteps(msg, 119, 8, d8);
    blake256_hash_gsteps(msg, 119, 10, d10);
    memcpy(msgf, msg, 119);
    msgf[0] ^= 1u;
    blake256_hash_gsteps(msgf, 119, 9, df);
    if (memcmp(d9, tgt, 32) != 0 || memcmp(d8, tgt, 32) == 0 ||
        memcmp(d10, tgt, 32) == 0 || memcmp(df, tgt, 32) == 0) {
        fprintf(stderr, "FAIL: 9G BLAKE-256 2-block verification/controls failed\n");
        return 1;
    }
    printf("SELF-TEST PASS (SHA-3 BLAKE-256 14R/112G vectors + 9G 2-block 119B solved in %.3fs [b2=%.3fs, b1=%.3fs])\n",
           tb2 + tb1, tb2, tb1);
    return 0;
}

int main(int argc, char **argv) {
    int do_self_test = 0;
    const char *target_hex = NULL;
    int nthreads = 3;
    uint64_t seed = 1ULL;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) do_self_test = 1;
        else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) seed = strtoull(argv[++i], NULL, 0);
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 3) nthreads = 3;
    if (do_self_test) return self_test(nthreads);
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <64-hex> [--threads 3] [--seed 1]\n", argv[0]);
        return 2;
    }
    uint8_t tgt[32], msg[119];
    if (parse_hex(target_hex, tgt, 32) != 0) {
        fprintf(stderr, "Invalid 64-hex target\n");
        return 2;
    }
    double tb2 = 0.0, tb1 = 0.0;
    uint64_t ev2 = 0, ev1 = 0;
    if (!solve_full_2blk(tgt, nthreads, seed, msg, &tb2, &tb1, &ev2, &ev1)) {
        fprintf(stderr, "No solution found\n");
        return 1;
    }
    printf("HIT mode=padded_full_hash g_steps=9 message_bytes=119 target=%s time=%.3fs b2=%.3fs b1=%.3fs ev2=%" PRIu64 " ev1=%" PRIu64 " threads=%d\n",
           target_hex, tb2 + tb1, tb2, tb1, ev2, ev1, nthreads);
    printf("MESSAGE_HEX=");
    for (int i = 0; i < 119; i++) printf("%02x", msg[i]);
    printf("\n");
    return 0;
}
