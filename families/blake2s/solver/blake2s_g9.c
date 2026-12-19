/*
 * Standalone C11 arbitrary-target preimage solver for 9G (1.125-round) RFC 7693 BLAKE2s-256
 * (1 full round + Round 2 Column-0 G-function: G(v, 0, 4, 8, 12, m[14], m[10])).
 *
 * Algebraic method (23-operation inner loop, 1 residual 32-bit equation G5.2):
 *   Unlike BLAKE3 (where R1 Col 0 reuses R0-column words m[2],m[6]), RFC 7693 SIGMA[1] schedules
 *   (m[14], m[10]) into R1 Col 0 — both originating from R0 diagonals — inducing a minimal 1-word
 *   algebraic cycle (G5.2: v1_12 ^ t5_a1 == rotl32(t5_d1, 16)).
 *   Fixing 8 outer variables (v3_8, v2_11, v3_12, m_4, v1_10, m_6, v2_6, m_15) determines
 *   G2, G3, G7, G8, and half of G5 once; sweeping the single 32-bit inner variable v2_7 evaluates
 *   the residual check in 23 elementary integer operations (~1-3 seconds on 3 CPU threads).
 *
 * Build: cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread blake2s_g9.c -o blake2s_g9
 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const uint32_t IV32[8] = {
    0x6A09E667u, 0xBB67AE85u, 0x3C6EF372u, 0xA54FF53Au,
    0x510E527Fu, 0x9B05688Cu, 0x1F83D9ABu, 0x5BE0CD19u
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

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}

static inline uint32_t rotl32(uint32_t x, unsigned n) {
    return (x << n) | (x >> (32u - n));
}

static inline void G32(uint32_t *v, int a, int b, int c, int d, uint32_t x, uint32_t y) {
    v[a] = v[a] + v[b] + x;
    v[d] = rotr32(v[d] ^ v[a], 16u);
    v[c] = v[c] + v[d];
    v[b] = rotr32(v[b] ^ v[c], 12u);
    v[a] = v[a] + v[b] + y;
    v[d] = rotr32(v[d] ^ v[a], 8u);
    v[c] = v[c] + v[d];
    v[b] = rotr32(v[b] ^ v[c], 7u);
}

static void blake2s_hash_gsteps(const uint8_t *data, size_t len, int g_steps, uint8_t out[32]) {
    static const int GROUPS[8][4] = {
        {0, 4,  8, 12}, {1, 5,  9, 13}, {2, 6, 10, 14}, {3, 7, 11, 15},
        {0, 5, 10, 15}, {1, 6, 11, 12}, {2, 7,  8, 13}, {3, 4,  9, 14}
    };
    uint32_t h[8];
    for (int i = 0; i < 8; i++) h[i] = IV32[i];
    h[0] ^= 0x01010020u;

    size_t nblocks = (len == 0) ? 1 : ((len + 63) / 64);
    for (size_t blk = 0; blk < nblocks; blk++) {
        uint8_t buf[64];
        memset(buf, 0, sizeof(buf));
        size_t off = blk * 64;
        size_t take = (len > off) ? ((len - off > 64) ? 64 : (len - off)) : 0;
        if (take > 0) memcpy(buf, data + off, take);
        uint64_t t = (uint64_t)(off + take);

        uint32_t m[16];
        for (int i = 0; i < 16; i++) {
            m[i] = ((uint32_t)buf[4 * i]) |
                   ((uint32_t)buf[4 * i + 1] << 8) |
                   ((uint32_t)buf[4 * i + 2] << 16) |
                   ((uint32_t)buf[4 * i + 3] << 24);
        }

        uint32_t v[16];
        for (int i = 0; i < 8; i++) {
            v[i] = h[i];
            v[i + 8] = IV32[i];
        }
        v[12] ^= (uint32_t)(t & 0xFFFFFFFFu);
        v[13] ^= (uint32_t)(t >> 32);
        if (blk + 1 == nblocks) v[14] ^= 0xFFFFFFFFu;

        for (int g = 0; g < g_steps; g++) {
            int r = g / 8;
            int gi = g % 8;
            const uint8_t *s = SIGMA[r % 10];
            G32(v, GROUPS[gi][0], GROUPS[gi][1], GROUPS[gi][2], GROUPS[gi][3],
                m[s[2 * gi]], m[s[2 * gi + 1]]);
        }
        for (int i = 0; i < 8; i++) h[i] ^= v[i] ^ v[i + 8];
    }

    for (int i = 0; i < 8; i++) {
        out[4 * i]     = (uint8_t)(h[i] & 0xFFu);
        out[4 * i + 1] = (uint8_t)((h[i] >> 8) & 0xFFu);
        out[4 * i + 2] = (uint8_t)((h[i] >> 16) & 0xFFu);
        out[4 * i + 3] = (uint8_t)((h[i] >> 24) & 0xFFu);
    }
}

static uint64_t splitmix64(uint64_t *state) {
    uint64_t z = (*state += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

typedef struct {
    uint32_t v0[16];
    uint32_t D[8];
    /* Outer constants */
    uint32_t v2_8, v1_7, v2_0, v1_10, v1_15, v1_9, v1_2;
    uint32_t rot_v1_4_7, rot_t5_d1_16, v1_6_plus_m10;
    uint32_t v2_1, t5_b1;
    uint32_t m_4, m_5, m_6, m_7, m_10, m_14, m_15;
    /* Shared coordination */
    atomic_int found;
    pthread_mutex_t lock;
    uint32_t found_m[16];
    uint64_t total_evals;
} SharedCtx;

typedef struct {
    SharedCtx *ctx;
    int tid;
    int nthreads;
    uint64_t seed_base;
} WorkerArg;

static void init_outer(SharedCtx *ctx, uint64_t outer_seed) {
    uint64_t st = outer_seed;
    uint32_t v3_8  = (uint32_t)splitmix64(&st);
    uint32_t v2_11 = (uint32_t)splitmix64(&st);
    uint32_t v3_12 = (uint32_t)splitmix64(&st);
    uint32_t m_4   = (uint32_t)splitmix64(&st);
    uint32_t v1_10 = (uint32_t)splitmix64(&st);
    uint32_t m_6   = (uint32_t)splitmix64(&st);
    uint32_t v2_6  = (uint32_t)splitmix64(&st);
    uint32_t m_15  = (uint32_t)splitmix64(&st);

    const uint32_t *v0 = ctx->v0;
    const uint32_t *D  = ctx->D;

    /* G2 (2,6,10,14; m4, m5) */
    uint32_t t2_a1 = v0[2] + v0[6] + m_4;
    uint32_t t2_d1 = rotr32(v0[14] ^ t2_a1, 16u);
    uint32_t t2_c1 = v0[10] + t2_d1;
    uint32_t t2_b1 = rotr32(v0[6] ^ t2_c1, 12u);
    uint32_t v1_14 = v1_10 - t2_c1;
    uint32_t v1_6  = rotr32(t2_b1 ^ v1_10, 7u);
    uint32_t v1_2  = t2_d1 ^ rotl32(v1_14, 8u);
    uint32_t m_5   = v1_2 - t2_a1 - t2_b1;

    /* G3 first half */
    uint32_t t3_a1 = v0[3] + v0[7] + m_6;
    uint32_t t3_d1 = rotr32(v0[15] ^ t3_a1, 16u);
    uint32_t t3_c1 = v0[11] + t3_d1;
    uint32_t t3_b1 = rotr32(v0[7] ^ t3_c1, 12u);

    /* Finalization */
    uint32_t v3_0  = v3_8 ^ D[0];
    uint32_t v2_3  = v2_11 ^ D[3];
    uint32_t v3_4  = v3_12 ^ D[4];
    uint32_t v2_14 = v2_6 ^ D[6];

    /* G5 partial */
    uint32_t t5_b1 = rotl32(v2_6, 7u) ^ v2_11;
    uint32_t t5_c1 = rotl32(t5_b1, 12u) ^ v1_6;
    uint32_t v2_12 = v2_11 - t5_c1;

    /* G8 (0,4,8,12; m14, m10) */
    uint32_t t8_c1 = v3_8 - v3_12;
    uint32_t t8_d1 = rotl32(v3_12, 8u) ^ v3_0;
    uint32_t t8_b1 = rotl32(v3_4, 7u) ^ v3_8;
    uint32_t v2_8  = t8_c1 - t8_d1;
    uint32_t v2_4  = rotl32(t8_b1, 12u) ^ t8_c1;
    uint32_t t8_a1 = rotl32(t8_d1, 16u) ^ v2_12;
    uint32_t m_10  = v3_0 - t8_a1 - t8_b1;

    /* G7 (3,4,9,14; m14, m15) */
    uint32_t t7_d1 = rotl32(v2_14, 8u) ^ v2_3;
    uint32_t t7_a1 = rotl32(t7_d1, 16u) ^ v1_14;
    uint32_t t7_b1 = v2_3 - t7_a1 - m_15;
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
    uint32_t m_7   = v1_3 - t3_a1 - t3_b1;

    uint32_t m_14  = t7_a1 - v1_3 - v1_4;
    uint32_t v2_0  = t8_a1 - v2_4 - m_14;

    ctx->v2_8 = v2_8;
    ctx->v1_7 = v1_7;
    ctx->v2_0 = v2_0;
    ctx->v1_10 = v1_10;
    ctx->v1_15 = v1_15;
    ctx->v1_9 = v1_9;
    ctx->v1_2 = v1_2;
    ctx->rot_v1_4_7 = rotl32(v1_4, 7u);
    ctx->rot_t5_d1_16 = rotl32(t5_d1, 16u);
    ctx->v1_6_plus_m10 = v1_6 + m_10;
    ctx->v2_1 = v2_1;
    ctx->t5_b1 = t5_b1;
    ctx->m_4 = m_4;
    ctx->m_5 = m_5;
    ctx->m_6 = m_6;
    ctx->m_7 = m_7;
    ctx->m_10 = m_10;
    ctx->m_14 = m_14;
    ctx->m_15 = m_15;
}

static void *worker_fn(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    SharedCtx *ctx = wa->ctx;

    /* Each thread tries its own independent outer state on each 2^32 epoch if needed,
       or splits the 2^32 inner loop for epoch 0 so 3 threads finish 1 full epoch in ~1s. */
    const uint32_t v0_0 = ctx->v0[0], v0_1 = ctx->v0[1], v0_4 = ctx->v0[4], v0_5 = ctx->v0[5];
    const uint32_t v0_8 = ctx->v0[8], v0_9 = ctx->v0[9], v0_12 = ctx->v0[12], v0_13 = ctx->v0[13];
    const uint32_t D2 = ctx->D[2], D5 = ctx->D[5], D7 = ctx->D[7];

    uint64_t local_evals = 0;
    for (uint64_t epoch = 0; epoch < 64 && !atomic_load_explicit(&ctx->found, memory_order_relaxed); epoch++) {
        SharedCtx local_outer = *ctx;
        if (epoch > 0) {
            init_outer(&local_outer, wa->seed_base ^ (epoch * 0x9E3779B97F4A7C15ull));
        }

        const uint32_t v2_8 = local_outer.v2_8;
        const uint32_t v1_7 = local_outer.v1_7;
        const uint32_t v2_0 = local_outer.v2_0;
        const uint32_t v1_10 = local_outer.v1_10;
        const uint32_t v1_15 = local_outer.v1_15;
        const uint32_t v1_9 = local_outer.v1_9;
        const uint32_t rot_v1_4_7 = local_outer.rot_v1_4_7;
        const uint32_t rot_t5_d1_16 = local_outer.rot_t5_d1_16;
        const uint32_t v1_6_plus_m10 = local_outer.v1_6_plus_m10;

        uint64_t total_space = 1ull << 32;
        uint64_t chunk = (total_space + (uint64_t)wa->nthreads - 1) / (uint64_t)wa->nthreads;
        uint64_t start = (uint64_t)wa->tid * chunk;
        uint64_t end = start + chunk;
        if (end > total_space) end = total_space;

        for (uint64_t idx = start; idx < end; idx++) {
            if ((idx & 0x3FFFFFull) == 0 && atomic_load_explicit(&ctx->found, memory_order_relaxed)) {
                break;
            }
            uint32_t v2_7 = (uint32_t)idx;
            local_evals++;

            /* 23-operation inner loop */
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

            uint32_t t5_a1 = v1_1 + v1_6_plus_m10;
            if ((v1_12 ^ t5_a1) == rot_t5_d1_16) {
                /* Recover full 16 message words */
                uint32_t t4_a1 = rotl32(t4_d1, 16u) ^ v1_15;
                uint32_t m_9   = v2_0 - t4_a1 - t4_b1;
                uint32_t t6_a1 = rotl32(t6_d1, 16u) ^ v1_13;
                uint32_t m_13  = v2_2 - t6_a1 - t6_b1;
                uint32_t m_11  = local_outer.v2_1 - t5_a1 - local_outer.t5_b1;
                uint32_t m_12  = t6_a1 - local_outer.v1_2 - v1_7;
                uint32_t t0_d1 = t0_c1 - v0_8;
                uint32_t v1_0  = t0_d1 ^ rotl32(v1_12, 8u);
                uint32_t t1_a1 = rotl32(t1_d1, 16u) ^ v0_13;
                uint32_t m_3   = v1_1 - t1_a1 - t1_b1;
                uint32_t m_8   = t4_a1 - v1_0 - v1_5;
                uint32_t t0_a1 = rotl32(t0_d1, 16u) ^ v0_12;
                uint32_t m_1   = v1_0 - t0_a1 - t0_b1;
                uint32_t m_2   = t1_a1 - v0_1 - v0_5;
                uint32_t m_0   = t0_a1 - v0_0 - v0_4;

                pthread_mutex_lock(&ctx->lock);
                if (!atomic_load_explicit(&ctx->found, memory_order_relaxed)) {
                    ctx->found_m[0]  = m_0;  ctx->found_m[1]  = m_1;
                    ctx->found_m[2]  = m_2;  ctx->found_m[3]  = m_3;
                    ctx->found_m[4]  = local_outer.m_4;  ctx->found_m[5]  = local_outer.m_5;
                    ctx->found_m[6]  = local_outer.m_6;  ctx->found_m[7]  = local_outer.m_7;
                    ctx->found_m[8]  = m_8;  ctx->found_m[9]  = m_9;
                    ctx->found_m[10] = local_outer.m_10; ctx->found_m[11] = m_11;
                    ctx->found_m[12] = m_12; ctx->found_m[13] = m_13;
                    ctx->found_m[14] = local_outer.m_14; ctx->found_m[15] = local_outer.m_15;
                    atomic_store_explicit(&ctx->found, 1, memory_order_release);
                }
                pthread_mutex_unlock(&ctx->lock);
                break;
            }
        }
    }

    pthread_mutex_lock(&ctx->lock);
    ctx->total_evals += local_evals;
    pthread_mutex_unlock(&ctx->lock);
    return NULL;
}

static int solve_blake2s_g9(const uint8_t target[32], uint64_t seed, int nthreads,
                            uint8_t msg[64], uint64_t *evals_out) {
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 3) nthreads = 3;

    SharedCtx ctx;
    memset(&ctx, 0, sizeof(ctx));
    uint32_t h0[8];
    for (int i = 0; i < 8; i++) h0[i] = IV32[i];
    h0[0] ^= 0x01010020u;
    for (int i = 0; i < 8; i++) {
        ctx.v0[i] = h0[i];
        ctx.v0[i + 8] = IV32[i];
    }
    ctx.v0[12] ^= 64u;
    ctx.v0[14] ^= 0xFFFFFFFFu;

    for (int i = 0; i < 8; i++) {
        uint32_t ti = ((uint32_t)target[4 * i]) |
                      ((uint32_t)target[4 * i + 1] << 8) |
                      ((uint32_t)target[4 * i + 2] << 16) |
                      ((uint32_t)target[4 * i + 3] << 24);
        ctx.D[i] = ti ^ h0[i];
    }

    init_outer(&ctx, seed ^ 0x123456789ABCDEF0ull);
    atomic_init(&ctx.found, 0);
    pthread_mutex_init(&ctx.lock, NULL);

    pthread_t th[3];
    WorkerArg args[3];
    for (int i = 0; i < nthreads; i++) {
        args[i].ctx = &ctx;
        args[i].tid = i;
        args[i].nthreads = nthreads;
        args[i].seed_base = seed ^ 0x123456789ABCDEF0ull ^ ((uint64_t)(i + 1) * 0xBF58476D1CE4E5B9ull);
        pthread_create(&th[i], NULL, worker_fn, &args[i]);
    }
    for (int i = 0; i < nthreads; i++) pthread_join(th[i], NULL);
    pthread_mutex_destroy(&ctx.lock);

    if (evals_out) *evals_out = ctx.total_evals;
    if (!atomic_load(&ctx.found)) return -1;

    for (int i = 0; i < 16; i++) {
        msg[4 * i]     = (uint8_t)(ctx.found_m[i] & 0xFFu);
        msg[4 * i + 1] = (uint8_t)((ctx.found_m[i] >> 8) & 0xFFu);
        msg[4 * i + 2] = (uint8_t)((ctx.found_m[i] >> 16) & 0xFFu);
        msg[4 * i + 3] = (uint8_t)((ctx.found_m[i] >> 24) & 0xFFu);
    }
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

static void print_hex(const uint8_t *buf, size_t nbytes) {
    for (size_t i = 0; i < nbytes; i++) printf("%02x", buf[i]);
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static int self_test(int nthreads) {
    uint8_t digest[32], expected[32];
    blake2s_hash_gsteps((const uint8_t *)"", 0, 80, digest);
    parse_hex("69217a3079908094e11121d042354a7c1f55b6482ca1a51e1b250dfd1ed0eef9", expected, 32);
    if (memcmp(digest, expected, 32) != 0) {
        fprintf(stderr, "FAIL: full-round BLAKE2s empty vector mismatch\n");
        return 1;
    }
    blake2s_hash_gsteps((const uint8_t *)"abc", 3, 80, digest);
    parse_hex("508c5e8c327c14e2e1a72ba34eeb452f37458b209ed63a294d999b4c86675982", expected, 32);
    if (memcmp(digest, expected, 32) != 0) {
        fprintf(stderr, "FAIL: full-round BLAKE2s 'abc' vector mismatch\n");
        return 1;
    }

    uint8_t target[32], msg[64], check[32];
    memset(target, 0, sizeof(target));
    uint64_t evals = 0;
    double t0 = now_sec();
    if (solve_blake2s_g9(target, 1ull, nthreads, msg, &evals) != 0) {
        fprintf(stderr, "FAIL: 9G BLAKE2s solve failed\n");
        return 1;
    }
    double dt = now_sec() - t0;
    blake2s_hash_gsteps(msg, 64, 9, check);
    if (memcmp(check, target, 32) != 0) {
        fprintf(stderr, "FAIL: 9G BLAKE2s verification failed\n");
        return 1;
    }
    printf("SELF-TEST PASS (official 10-round/80G vectors + 9G/1.125R preimage solved in %.3f s, %llu evals, %d threads)\n",
           dt, (unsigned long long)evals, nthreads);
    return 0;
}

int main(int argc, char **argv) {
    const char *target_hex = NULL;
    uint64_t seed = 1ull;
    int nthreads = 3;
    int do_self_test = 0;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) {
            do_self_test = 1;
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 0);
        } else {
            fprintf(stderr, "Usage: %s [--self-test] [--target <64-hex>] [--threads <1..3>] [--seed <n>]\n", argv[0]);
            return 1;
        }
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 3) nthreads = 3;

    if (do_self_test) return self_test(nthreads);
    if (!target_hex) {
        fprintf(stderr, "Missing --target <64-hex> or --self-test\n");
        return 1;
    }

    uint8_t target[32], msg[64], check[32];
    if (parse_hex(target_hex, target, 32) != 0) {
        fprintf(stderr, "Invalid 32-byte hex target\n");
        return 1;
    }

    uint64_t evals = 0;
    double t0 = now_sec();
    if (solve_blake2s_g9(target, seed, nthreads, msg, &evals) != 0) {
        fprintf(stderr, "No solution found in search epochs\n");
        return 1;
    }
    double dt = now_sec() - t0;

    blake2s_hash_gsteps(msg, 64, 9, check);
    if (memcmp(check, target, 32) != 0) {
        fprintf(stderr, "Internal error: verification mismatch\n");
        return 1;
    }

    printf("target="); print_hex(target, 32); printf("\n");
    printf("preimage="); print_hex(msg, 64); printf("\n");
    printf("digest="); print_hex(check, 32); printf("\n");
    printf("rounds=1.125 g_steps=9 elapsed_sec=%.6f evals=%llu threads=%d\n",
           dt, (unsigned long long)evals, nthreads);
    return 0;
}
