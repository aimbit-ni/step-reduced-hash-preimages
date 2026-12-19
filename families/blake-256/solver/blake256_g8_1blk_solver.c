/*
 * blake256_g8_1blk_solver.c — Standalone portable C11 CPU solver for
 * 8G (1.0-round, 8G / 112G) SHA-3 finalist BLAKE-256 (1-block padded, 55 B,
 * standard IV, salt = 0, big-endian, official SHA-3 bit-length padding + counter t = 440).
 *
 * Algebraic method (O(1) 256-step Stage 1 + 16-op v2_13-sweep Stage 2, ~1-2 s on 3T CPU):
 *   - Fixes 6 outer words (including m_13 = 0xXXXXXX81 for 100% valid 55 B padding, M14=0, M15=440).
 *   - Stage 1 solves G3.7: t3_c1 + rotr32((t3_c1 - v0_11) ^ v1_3, 8u) == v1_11 in 256 steps
 *     (exact 8-bit carry propagation, < 1 microsecond).
 *   - Stage 2 sweeps v2_13 over [0, 2^32) in a 16-operation inner loop checking G1.7:
 *     (t1_c1 + v1_13) == v1_9, then reconstructs all 16 message words directly.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread blake256_g8_1blk_solver.c -o blake256_g8_1blk_solver
 *
 * Usage:
 *   ./blake256_g8_1blk_solver --self-test
 *   ./blake256_g8_1blk_solver --target <64-hex> [--threads 3] [--seed 1]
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

/* Exact 256-step solver for x + rotr32((x - A) ^ B, 8) == Y (mod 2^32).
 * Let d = x - A, so x = d + A, and we want (d + A) + rotr32(d ^ B, 8) == Y.
 * Guessing the low byte d0 of d determines top byte of rotr32(d ^ B, 8) AND low byte x0 = (d0 + A0),
 * which determines byte 0 of rotr32(d ^ B, 8) = d1 ^ B1 -> d1 -> byte 1 -> d2 -> byte 2 -> d3!
 */
static int solve_stage1_t3c1(uint32_t A, uint32_t B, uint32_t Y, uint32_t sols[4]) {
    int n = 0;
    uint32_t a0 = A & 0xFFu, a1 = (A >> 8) & 0xFFu, a2 = (A >> 16) & 0xFFu;
    uint32_t b1 = (B >> 8) & 0xFFu, b2 = (B >> 16) & 0xFFu, b3 = (B >> 24) & 0xFFu;
    uint32_t y0 = Y & 0xFFu, y1 = (Y >> 8) & 0xFFu, y2 = (Y >> 16) & 0xFFu;
    for (uint32_t d0 = 0; d0 < 256u; d0++) {
        uint32_t sx0 = d0 + a0;
        uint32_t x0 = sx0 & 0xFFu, cx1 = sx0 >> 8;
        uint32_t r0 = (y0 - x0) & 0xFFu;
        uint32_t cy1 = (x0 + r0) >> 8;
        uint32_t d1 = r0 ^ b1;

        uint32_t sx1 = d1 + a1 + cx1;
        uint32_t x1 = sx1 & 0xFFu, cx2 = sx1 >> 8;
        uint32_t r1 = (y1 - x1 - cy1) & 0xFFu;
        uint32_t cy2 = (x1 + r1 + cy1) >> 8;
        uint32_t d2 = r1 ^ b2;

        uint32_t sx2 = d2 + a2 + cx2;
        uint32_t x2 = sx2 & 0xFFu;
        uint32_t r2 = (y2 - x2 - cy2) & 0xFFu;
        uint32_t d3 = r2 ^ b3;

        uint32_t d = d0 | (d1 << 8) | (d2 << 16) | (d3 << 24);
        uint32_t x = d + A;
        if (x + rotr32((x - A) ^ B, 8u) == Y) {
            if (n < 4) sols[n++] = x;
        }
    }
    return n;
}

typedef struct {
    uint32_t v0[16];
    uint32_t D[8];
    uint32_t v2_8, v1_7, v2_0, v1_10, v1_9, v1_15, v1_4, v1_2, v1_6;
    uint32_t v2_1, t5_b1, t5_d1;
    uint32_t m_4, m_5, m_6, m_7, m_13, m_14, m_15;
} Outer8;

static int init_outer8(Outer8 *o, const uint8_t target[32], uint64_t *st) {
    for (int i = 0; i < 8; i++) {
        o->v0[i] = IV256[i];
        o->D[i]  = load_be32(target + 4 * i) ^ IV256[i];
    }
    o->v0[8]  = C256[0];        o->v0[9]  = C256[1];
    o->v0[10] = C256[2];        o->v0[11] = C256[3];
    o->v0[12] = 440u ^ C256[4]; o->v0[13] = 440u ^ C256[5];
    o->v0[14] = C256[6];        o->v0[15] = C256[7];

    const uint32_t *v0 = o->v0;
    const uint32_t *D  = o->D;
    const uint32_t m_14 = 0u, m_15 = 440u;

    for (int tries = 0; tries < 256; tries++) {
        uint32_t m_13  = ((uint32_t)splitmix64(st) & 0xFFFFFF00u) | 0x81u;
        uint32_t v2_3  = (uint32_t)splitmix64(st);
        uint32_t t2_a1 = (uint32_t)splitmix64(st);
        uint32_t v2_14 = (uint32_t)splitmix64(st);
        uint32_t v2_0  = (uint32_t)splitmix64(st);
        uint32_t v1_10 = (uint32_t)splitmix64(st);

        uint32_t v2_11 = D[3] ^ v2_3;
        uint32_t m_4   = (t2_a1 - v0[2] - v0[6]) ^ C256[5];
        uint32_t t2_d1 = rotr32(v0[14] ^ t2_a1, 16u);
        uint32_t t2_c1 = v0[10] + t2_d1;
        uint32_t t2_b1 = rotr32(v0[6] ^ t2_c1, 12u);
        uint32_t t7_d1 = rotl32(v2_14, 8u) ^ v2_3;
        uint32_t v2_6  = D[6] ^ v2_14;
        uint32_t t5_b1 = rotl32(v2_6, 7u) ^ v2_11;
        uint32_t v2_8  = D[0] ^ v2_0;

        uint32_t v1_14 = v1_10 - t2_c1;
        uint32_t v1_6  = rotr32(t2_b1 ^ v1_10, 7u);
        uint32_t t5_c1 = rotl32(t5_b1, 12u) ^ v1_6;
        uint32_t v2_12 = v2_11 - t5_c1;
        uint32_t t7_a1 = rotl32(t7_d1, 16u) ^ v1_14;
        uint32_t t7_b1 = v2_3 - t7_a1 - (m_15 ^ C256[14]);
        uint32_t v2_4  = D[4] ^ v2_12;
        uint32_t v1_2  = rotl32(v1_14, 8u) ^ t2_d1;
        uint32_t v2_9  = rotl32(v2_4, 7u) ^ t7_b1;
        uint32_t v2_1  = D[1] ^ v2_9;
        uint32_t m_5   = (v1_2 - t2_a1 - t2_b1) ^ C256[4];
        uint32_t t5_d1 = rotl32(v2_12, 8u) ^ v2_1;
        uint32_t t7_c1 = v2_9 - v2_14;
        uint32_t v1_11 = t5_c1 - t5_d1;
        uint32_t v1_9  = t7_c1 - t7_d1;
        uint32_t v1_4  = rotl32(t7_b1, 12u) ^ t7_c1;
        uint32_t v1_3  = t7_a1 - v1_4 - (m_14 ^ C256[15]);

        uint32_t sols[4];
        int ns = solve_stage1_t3c1(v0[11], v1_3, v1_11, sols);
        if (ns == 0) continue;

        uint32_t t3_c1 = sols[0];
        uint32_t t3_d1 = t3_c1 - v0[11];
        uint32_t t3_b1 = rotr32(v0[7] ^ t3_c1, 12u);
        uint32_t v1_15 = rotr32(t3_d1 ^ v1_3, 8u);
        uint32_t v1_7  = rotr32(t3_b1 ^ v1_11, 7u);
        uint32_t t3_a1 = rotl32(t3_d1, 16u) ^ v0[15];
        uint32_t m_7   = (v1_3 - t3_a1 - t3_b1) ^ C256[6];
        uint32_t m_6   = (t3_a1 - v0[3] - v0[7]) ^ C256[7];

        o->v2_8 = v2_8; o->v1_7 = v1_7; o->v2_0 = v2_0; o->v1_10 = v1_10;
        o->v1_9 = v1_9; o->v1_15 = v1_15; o->v1_4 = v1_4; o->v1_2 = v1_2; o->v1_6 = v1_6;
        o->v2_1 = v2_1; o->t5_b1 = t5_b1; o->t5_d1 = t5_d1;
        o->m_4 = m_4; o->m_5 = m_5; o->m_6 = m_6; o->m_7 = m_7;
        o->m_13 = m_13; o->m_14 = m_14; o->m_15 = m_15;
        return 1;
    }
    return 0;
}

typedef struct {
    const Outer8 *o;
    int tid;
    int nthreads;
    atomic_int *found;
    atomic_uint_fast64_t *evals;
    uint32_t win_m[16];
    int won;
} Worker8;

static void *worker8_fn(void *argp) {
    Worker8 *w = (Worker8 *)argp;
    const Outer8 *o = w->o;
    const uint32_t v2_8 = o->v2_8, v1_7 = o->v1_7, v2_0 = o->v2_0;
    const uint32_t v1_10 = o->v1_10, v1_9 = o->v1_9;
    const uint32_t D2 = o->D[2], D5 = o->D[5], D7 = o->D[7];
    const uint32_t v0_5 = o->v0[5];
    const uint32_t m13_xor_c12 = o->m_13 ^ C256[12];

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
        uint32_t v2_13 = (uint32_t)idx;
        uint32_t t6_c1 = v2_8 - v2_13;
        uint32_t v2_5  = D5 ^ v2_13;
        uint32_t t6_b1 = rotr32(v1_7 ^ t6_c1, 12u);
        uint32_t v2_7  = rotr32(t6_b1 ^ v2_8, 7u);
        uint32_t v2_15 = D7 ^ v2_7;
        uint32_t t4_d1 = rotl32(v2_15, 8u) ^ v2_0;
        uint32_t t4_c1 = v1_10 + t4_d1;
        uint32_t v2_10 = t4_c1 + v2_15;
        uint32_t t4_b1 = rotl32(v2_5, 7u) ^ v2_10;
        uint32_t v2_2  = D2 ^ v2_10;
        uint32_t v1_5  = rotl32(t4_b1, 12u) ^ t4_c1;
        uint32_t t6_a1 = v2_2 - t6_b1 - m13_xor_c12;
        uint32_t t6_d1 = rotl32(v2_13, 8u) ^ v2_2;
        uint32_t t1_b1 = rotl32(v1_5, 7u) ^ v1_9;
        uint32_t v1_13 = rotl32(t6_d1, 16u) ^ t6_a1;
        uint32_t t1_c1 = rotl32(t1_b1, 12u) ^ v0_5;

        if (t1_c1 + v1_13 == v1_9) {
            uint32_t t4_a1 = rotl32(t4_d1, 16u) ^ o->v1_15;
            uint32_t m_9   = (v2_0 - t4_a1 - t4_b1) ^ C256[8];
            uint32_t m_12  = (t6_a1 - o->v1_2 - v1_7) ^ C256[13];
            uint32_t v1_8  = t6_c1 - t6_d1;
            uint32_t t0_b1 = rotl32(o->v1_4, 7u) ^ v1_8;
            uint32_t t0_c1 = rotl32(t0_b1, 12u) ^ o->v0[4];
            uint32_t v1_12 = v1_8 - t0_c1;
            uint32_t t1_d1 = t1_c1 - o->v0[9];
            uint32_t v1_1  = rotl32(v1_13, 8u) ^ t1_d1;
            uint32_t t5_a1 = rotl32(o->t5_d1, 16u) ^ v1_12;
            uint32_t m_11  = (o->v2_1 - t5_a1 - o->t5_b1) ^ C256[10];
            uint32_t t0_d1 = t0_c1 - o->v0[8];
            uint32_t v1_0  = rotl32(v1_12, 8u) ^ t0_d1;
            uint32_t t1_a1 = rotl32(t1_d1, 16u) ^ o->v0[13];
            uint32_t m_3   = (v1_1 - t1_a1 - t1_b1) ^ C256[2];
            uint32_t m_8   = (t4_a1 - v1_0 - v1_5) ^ C256[9];
            uint32_t m_10  = (t5_a1 - v1_1 - o->v1_6) ^ C256[11];
            uint32_t t0_a1 = rotl32(t0_d1, 16u) ^ o->v0[12];
            uint32_t m_1   = (v1_0 - t0_a1 - t0_b1) ^ C256[0];
            uint32_t m_2   = (t1_a1 - o->v0[1] - o->v0[5]) ^ C256[3];
            uint32_t m_0   = (t0_a1 - o->v0[0] - o->v0[4]) ^ C256[1];

            w->win_m[0] = m_0; w->win_m[1] = m_1; w->win_m[2] = m_2; w->win_m[3] = m_3;
            w->win_m[4] = o->m_4; w->win_m[5] = o->m_5; w->win_m[6] = o->m_6; w->win_m[7] = o->m_7;
            w->win_m[8] = m_8; w->win_m[9] = m_9; w->win_m[10] = m_10; w->win_m[11] = m_11;
            w->win_m[12] = m_12; w->win_m[13] = o->m_13; w->win_m[14] = o->m_14; w->win_m[15] = o->m_15;
            w->won = 1;
            atomic_store_explicit(w->found, 1, memory_order_relaxed);
            break;
        }
    }
    atomic_fetch_add_explicit(w->evals, cnt, memory_order_relaxed);
    return NULL;
}

static int solve_blake256_g8_1blk(const uint8_t target[32], int nthreads, uint64_t seed,
                                  uint8_t msg[55], uint64_t *evals_out) {
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 3) nthreads = 3;
    uint64_t st = seed ^ 0x3C6EF372FE94F82BULL;
    if (st == 0) st = 1;
    uint64_t tot = 0;

    for (int ep = 0; ep < 32; ep++) {
        Outer8 o;
        if (!init_outer8(&o, target, &st)) continue;
        atomic_int found = 0;
        atomic_uint_fast64_t ev = 0;
        pthread_t th[3];
        Worker8 wa[3];
        for (int t = 0; t < nthreads; t++) {
            memset(&wa[t], 0, sizeof(wa[t]));
            wa[t].o = &o; wa[t].tid = t; wa[t].nthreads = nthreads;
            wa[t].found = &found; wa[t].evals = &ev;
            pthread_create(&th[t], NULL, worker8_fn, &wa[t]);
        }
        for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
        tot += atomic_load(&ev);
        for (int t = 0; t < nthreads; t++) {
            if (wa[t].won) {
                uint8_t full[64];
                for (int i = 0; i < 16; i++) store_be32(full + 4 * i, wa[t].win_m[i]);
                memcpy(msg, full, 55);
                uint8_t check[32];
                blake256_hash_gsteps(msg, 55, 8, check);
                if (memcmp(check, target, 32) == 0) {
                    *evals_out = tot;
                    return 1;
                }
            }
        }
    }
    *evals_out = tot;
    return 0;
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
    uint8_t tgt[32], msg[55], d8[32], d7[32], d9[32], df[32], msgf[55];
    memset(tgt, 0, sizeof(tgt));
    uint64_t ev = 0;
    double t0 = now_sec();
    if (!solve_blake256_g8_1blk(tgt, nthreads, 1ULL, msg, &ev)) {
        fprintf(stderr, "FAIL: 8G BLAKE-256 1-block solve failed\n");
        return 1;
    }
    double dt = now_sec() - t0;
    blake256_hash_gsteps(msg, 55, 8, d8);
    blake256_hash_gsteps(msg, 55, 7, d7);
    blake256_hash_gsteps(msg, 55, 9, d9);
    memcpy(msgf, msg, 55);
    msgf[0] ^= 1u;
    blake256_hash_gsteps(msgf, 55, 8, df);
    if (memcmp(d8, tgt, 32) != 0 || memcmp(d7, tgt, 32) == 0 ||
        memcmp(d9, tgt, 32) == 0 || memcmp(df, tgt, 32) == 0) {
        fprintf(stderr, "FAIL: 8G BLAKE-256 1-block verification/controls failed\n");
        return 1;
    }
    printf("SELF-TEST PASS (SHA-3 BLAKE-256 14R/112G vectors + 8G 1-block 55B solved in %.3fs, evals=%" PRIu64 ")\n",
           dt, ev);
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
    uint8_t tgt[32], msg[55];
    if (parse_hex(target_hex, tgt, 32) != 0) {
        fprintf(stderr, "Invalid 64-hex target\n");
        return 2;
    }
    uint64_t ev = 0;
    double t0 = now_sec();
    if (!solve_blake256_g8_1blk(tgt, nthreads, seed, msg, &ev)) {
        fprintf(stderr, "No solution found\n");
        return 1;
    }
    double dt = now_sec() - t0;
    printf("HIT mode=padded_full_hash g_steps=8 message_bytes=55 target=%s time=%.3fs evals=%" PRIu64 " threads=%d\n",
           target_hex, dt, ev, nthreads);
    printf("MESSAGE_HEX=");
    for (int i = 0; i < 55; i++) printf("%02x", msg[i]);
    printf("\n");
    return 0;
}
