/*
 * Standalone CPU Preimage Solver for 22-Step HAS-160 (TTAS.KO-12.0011/R1)
 * Setting: 1-Block Standard-Padded 55-Byte Message, Standard IV, Arbitrary 160-Bit Target
 *
 * Algebraic Method:
 *   Q-register parameterization with 4 Round-1 constant bindings:
 *     Q3 = 0, Q8 = 0, Q9 = 0xffffffff, Q12 = 0xffffffff.
 *   - Stage 0 (O(1)): Select outer registers (Q0, Q1, Q2, Q4), determining
 *     X18, X0, X1, X2, X3, X16, and solving Q16 backward from Round-2 step 21.
 *   - Stage 1 (~256 trials): Select Q15 so backward inversion of steps 19 (X15=0),
 *     18 (X14=440), and 17 yields exact padding top byte X13[31:24] = 0x80,
 *     and determine X22 from Round-2 step 20.
 *   - Stage 2 (2^32 loop over Q5): Explicitly resolve X19 -> X12 -> Q11 -> X11 ->
 *     X4 -> Q6 -> Q10 -> (X8, X10, X17) -> X9 -> Q7 -> (X5, X6, X7), leaving
 *     only the single 32-bit XOR check X4 ^ X5 ^ X6 ^ X7 == X17.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread has160_n22_1blk_solver.c -o has160_n22_1blk_solver
 */

#define _POSIX_C_SOURCE 200809L

#include <inttypes.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const uint32_t HAS160_IV[5] = {
    0x67452301u, 0xEFCDAB89u, 0x98BADCFEu, 0x10325476u, 0xC3D2E1F0u
};

static const unsigned S1[20] = {
    5, 11, 7, 15, 6, 13, 8, 14, 7, 12, 9, 11, 8, 15, 6, 12, 9, 14, 5, 13
};

static const unsigned S2[4] = { 10, 17, 25, 30 };

static const uint32_t RK[4] = {
    0x00000000u, 0x5A827999u, 0x6ED9EBA1u, 0x8F1BBCDCu
};

static const unsigned MSG_IDX[22] = {
    18, 0, 1, 2, 3, 19, 4, 5, 6, 7, 16, 8, 9, 10, 11, 17, 12, 13, 14, 15,
    22, 3
};

static inline uint32_t rotl32(uint32_t x, unsigned n) {
    return (x << n) | (x >> (32u - n));
}

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static void has160_n22_hash55(const uint8_t msg55[55], uint32_t out[5]) {
    uint8_t blk[64];
    memcpy(blk, msg55, 55);
    blk[55] = 0x80u;
    memset(blk + 56, 0, 8);
    blk[56] = (uint8_t)(440u & 0xFFu);
    blk[57] = (uint8_t)((440u >> 8) & 0xFFu);

    uint32_t X[23];
    for (int i = 0; i < 16; i++) {
        X[i] = ((uint32_t)blk[4 * i]) |
               ((uint32_t)blk[4 * i + 1] << 8) |
               ((uint32_t)blk[4 * i + 2] << 16) |
               ((uint32_t)blk[4 * i + 3] << 24);
    }
    X[16] = X[0] ^ X[1] ^ X[2] ^ X[3];
    X[17] = X[4] ^ X[5] ^ X[6] ^ X[7];
    X[18] = X[8] ^ X[9] ^ X[10] ^ X[11];
    X[19] = X[12] ^ X[13] ^ X[14] ^ X[15];
    X[20] = X[3] ^ X[6] ^ X[9] ^ X[12];
    X[21] = X[2] ^ X[5] ^ X[8] ^ X[15];
    X[22] = X[1] ^ X[4] ^ X[11] ^ X[14];

    uint32_t st[5];
    for (int i = 0; i < 5; i++) st[i] = HAS160_IV[i];

    for (unsigned t = 0; t < 22; t++) {
        unsigned off = (50u - t) % 5u;
        unsigned ia = off;
        unsigned ib = (off + 1u) % 5u;
        unsigned ic = (off + 2u) % 5u;
        unsigned id = (off + 3u) % 5u;
        unsigned ie = (off + 4u) % 5u;
        uint32_t a = st[ia], b = st[ib], c = st[ic], d = st[id], e = st[ie];
        unsigned rnd = t / 20u;
        uint32_t f = (rnd == 0u) ? (d ^ (b & (c ^ d))) : (b ^ c ^ d);
        st[ie] = e + rotl32(a, S1[t % 20u]) + f + X[MSG_IDX[t]] + RK[rnd];
        st[ib] = rotl32(b, S2[rnd]);
    }
    for (int i = 0; i < 5; i++) out[i] = HAS160_IV[i] + st[i];
}

typedef struct {
    /* Precomputed constants for a single Q5 space */
    uint32_t target[5];
    uint32_t Q0, Q1, Q2, Q4, Q13, Q14, Q15, Q16, Q17, Q18, Q19, Q20, Q21;
    uint32_t tQ0, tQ1, tQ2, tQ4, tQ13, tQ14, tQ15, tQ16, tQ17, tQ18, tQ19;
    uint32_t X0, X1, X2, X3, X13, X16, X18, X22;

    /* Derived inner-loop constants */
    uint32_t c_x19_sub;   /* tQ0 + rotl(Q4, 13) + tQ1 */
    uint32_t c_x13_14_15; /* X13 ^ 440 ^ 0 */
    uint32_t c_tq11_base; /* Q16 - rotl(Q15, 9) - IF(Q14, tQ13, ~0) */
    uint32_t c_x11_base;  /* Q14 - ~0 - rotl(Q13, 6) */
    uint32_t c_x22_1_14;  /* X22 ^ X1 ^ 440 */
    uint32_t c_q6_base;   /* tQ1 + IF(Q4, 0, tQ2) */
    uint32_t c_q10_base;  /* rotl(~0, 9) + X16 */
    uint32_t c_x10_base;  /* Q13 - rotl(~0, 15) */
    uint32_t c_x17_base;  /* Q15 - rotl(Q14, 12) */
    uint32_t c_x5_base;   /* tQ2 */
} SpaceCtx;

static bool build_space(SpaceCtx *ctx, const uint32_t target[5], uint64_t *rng) {
    for (int i = 0; i < 5; i++) ctx->target[i] = target[i];

    const uint32_t qm1 = HAS160_IV[0];
    const uint32_t qm2 = HAS160_IV[1];
    const uint32_t tqm5 = HAS160_IV[4];
    const uint32_t tqm4 = HAS160_IV[3];
    const uint32_t tqm3 = HAS160_IV[2];
    const uint32_t tqm2 = rotl32(qm2, 10);
    const uint32_t tqm1 = rotl32(qm1, 10);

    uint32_t st_end[5];
    for (int i = 0; i < 5; i++) st_end[i] = target[i] - HAS160_IV[i];

    ctx->tQ19 = st_end[0]; ctx->Q19 = rotr32(ctx->tQ19, 17);
    ctx->tQ18 = st_end[1]; ctx->Q18 = rotr32(ctx->tQ18, 17);
    ctx->tQ17 = st_end[2]; ctx->Q17 = rotr32(ctx->tQ17, 10);
    ctx->Q21  = st_end[3];
    ctx->Q20  = st_end[4];

    /* Stage 0: Random outer registers Q0, Q1, Q2, Q4 (Q3=0, Q8=0, Q9=~0, Q12=~0) */
    ctx->Q0 = (uint32_t)splitmix64(rng); ctx->tQ0 = rotl32(ctx->Q0, 10);
    ctx->Q1 = (uint32_t)splitmix64(rng); ctx->tQ1 = rotl32(ctx->Q1, 10);
    ctx->Q2 = (uint32_t)splitmix64(rng); ctx->tQ2 = rotl32(ctx->Q2, 10);
    ctx->Q4 = (uint32_t)splitmix64(rng); ctx->tQ4 = rotl32(ctx->Q4, 10);

    /* Steps 0..4 -> X18, X0, X1, X2, X3 */
    ctx->X18 = ctx->Q0 - tqm5 - rotl32(qm1, 5) - (tqm4 ^ (qm2 & (tqm3 ^ tqm4)));
    ctx->X0  = ctx->Q1 - tqm4 - rotl32(ctx->Q0, 11) - (tqm3 ^ (qm1 & (tqm2 ^ tqm3)));
    ctx->X1  = ctx->Q2 - tqm3 - rotl32(ctx->Q1, 7) - (tqm2 ^ (ctx->Q0 & (tqm1 ^ tqm2)));
    ctx->X2  = 0u - tqm2 - rotl32(ctx->Q2, 15) - (tqm1 ^ (ctx->Q1 & (ctx->tQ0 ^ tqm1)));
    ctx->X3  = ctx->Q4 - tqm1 - 0u - (ctx->tQ0 ^ (ctx->Q2 & (ctx->tQ1 ^ ctx->tQ0)));
    ctx->X16 = ctx->X0 ^ ctx->X1 ^ ctx->X2 ^ ctx->X3;

    /* Round-2 step 21 (X3) -> Q16 */
    uint32_t f21 = ctx->Q19 ^ ctx->tQ18 ^ ctx->tQ17;
    ctx->tQ16 = ctx->Q21 - rotl32(ctx->Q20, 11) - f21 - ctx->X3 - RK[1];
    ctx->Q16  = rotr32(ctx->tQ16, 10);

    /* Stage 1 (~256 tries): find Q15 such that step 17 yields X13[31:24] == 0x80 */
    uint32_t base_q15 = (uint32_t)splitmix64(rng);
    bool found_pad = false;
    for (uint32_t tries = 0; tries < 65536u; tries++) {
        uint32_t q15 = base_q15 + tries * 0x9E3779B9u;
        uint32_t tq15 = rotl32(q15, 10);
        /* Step 19 (X15 = 0) -> Q14 */
        uint32_t f19 = tq15 ^ (ctx->Q17 & (ctx->tQ16 ^ tq15));
        uint32_t tq14 = ctx->Q19 - rotl32(ctx->Q18, 13) - f19;
        uint32_t q14 = rotr32(tq14, 10);
        /* Step 18 (X14 = 440) -> Q13 */
        uint32_t f18 = tq14 ^ (ctx->Q16 & (tq15 ^ tq14));
        uint32_t tq13 = ctx->Q18 - rotl32(ctx->Q17, 5) - f18 - 440u;
        uint32_t q13 = rotr32(tq13, 10);
        /* Step 17 -> X13 */
        uint32_t f17 = tq13 ^ (q15 & (tq14 ^ tq13));
        uint32_t x13 = ctx->Q17 - 0xFFFFFFFFu - rotl32(ctx->Q16, 14) - f17;
        if ((x13 >> 24) == 0x80u) {
            ctx->Q15 = q15; ctx->tQ15 = tq15;
            ctx->Q14 = q14; ctx->tQ14 = tq14;
            ctx->Q13 = q13; ctx->tQ13 = tq13;
            ctx->X13 = x13;
            uint32_t f20 = ctx->Q18 ^ ctx->tQ17 ^ ctx->tQ16;
            ctx->X22 = ctx->Q20 - tq15 - rotl32(ctx->Q19, 5) - f20 - RK[1];
            found_pad = true;
            break;
        }
    }
    if (!found_pad) return false;

    /* Precompute inner-loop constants */
    ctx->c_x19_sub   = ctx->tQ0 + rotl32(ctx->Q4, 13) + ctx->tQ1;
    ctx->c_x13_14_15 = ctx->X13 ^ 440u;
    uint32_t f16     = 0xFFFFFFFFu ^ (ctx->Q14 & (ctx->tQ13 ^ 0xFFFFFFFFu));
    ctx->c_tq11_base = ctx->Q16 - rotl32(ctx->Q15, 9) - f16;
    ctx->c_x11_base  = ctx->Q14 - 0xFFFFFFFFu - rotl32(ctx->Q13, 6);
    ctx->c_x22_1_14  = ctx->X22 ^ ctx->X1 ^ 440u;
    uint32_t f6      = ctx->tQ2 ^ (ctx->Q4 & (0u ^ ctx->tQ2));
    ctx->c_q6_base   = ctx->tQ1 + f6;
    ctx->c_q10_base  = 0xFFFFFFFFu + ctx->X16; /* rotl(~0, 9) == ~0 */
    ctx->c_x10_base  = ctx->Q13 - 0u - 0xFFFFFFFFu; /* tQ8=0, rotl(Q12=~0, 15)=~0 */
    ctx->c_x17_base  = ctx->Q15 - rotl32(ctx->Q14, 12);
    ctx->c_x5_base   = ctx->tQ2;
    return true;
}

static bool reconstruct_and_verify(const SpaceCtx *ctx, uint32_t Q5, uint8_t msg55[55]) {
    const uint32_t tQ5 = rotl32(Q5, 10);
    const uint32_t X19 = Q5 - ctx->c_x19_sub;
    const uint32_t X12 = X19 ^ ctx->c_x13_14_15;
    const uint32_t tQ11 = ctx->c_tq11_base - X12;
    const uint32_t Q11 = rotr32(tQ11, 10);
    const uint32_t X11 = ctx->c_x11_base - tQ11;
    const uint32_t X4 = ctx->c_x22_1_14 ^ X11;
    const uint32_t Q6 = ctx->c_q6_base + rotl32(Q5, 8) + X4;
    const uint32_t tQ6 = rotl32(Q6, 10);
    const uint32_t Q10 = tQ5 + ctx->c_q10_base + tQ6;
    const uint32_t tQ10 = rotl32(Q10, 10);
    const uint32_t X8 = Q11 - tQ6 - rotl32(Q10, 11);
    const uint32_t f13 = tQ10 | ~Q11; /* IF(Q11, tQ10, ~0) */
    const uint32_t X10 = ctx->c_x10_base - f13;
    const uint32_t f15 = tQ11 | ctx->Q13; /* IF(Q13, ~0, tQ11) */
    const uint32_t X17 = ctx->c_x17_base - tQ10 - f15;
    const uint32_t X9 = ctx->X18 ^ X8 ^ X10 ^ X11;
    const uint32_t tQ7 = 0xFFFFFFFFu - rotl32(Q11, 8) - Q10 - X9;
    const uint32_t Q7 = rotr32(tQ7, 10);
    const uint32_t f7 = Q5 & ctx->tQ4; /* IF(Q5, tQ4, 0) */
    const uint32_t X5 = Q7 - ctx->c_x5_base - rotl32(Q6, 14) - f7;
    const uint32_t f8 = ctx->tQ4 ^ (Q6 & (tQ5 ^ ctx->tQ4));
    const uint32_t X6 = 0u - rotl32(Q7, 7) - f8;
    const uint32_t f9 = tQ5 ^ (Q7 & (tQ6 ^ tQ5));
    const uint32_t X7 = 0xFFFFFFFFu - ctx->tQ4 - f9;

    if ((X4 ^ X5 ^ X6 ^ X7) != X17) return false;

    uint32_t words[16] = {
        ctx->X0, ctx->X1, ctx->X2, ctx->X3,
        X4, X5, X6, X7,
        X8, X9, X10, X11,
        X12, ctx->X13, 440u, 0u
    };
    if ((words[13] >> 24) != 0x80u) return false;

    for (int i = 0; i < 14; i++) {
        for (int b = 0; b < 4; b++) {
            int pos = 4 * i + b;
            if (pos < 55) msg55[pos] = (uint8_t)((words[i] >> (8 * b)) & 0xFFu);
        }
    }

    uint32_t digest[5];
    has160_n22_hash55(msg55, digest);
    for (int i = 0; i < 5; i++) {
        if (digest[i] != ctx->target[i]) return false;
    }
    return true;
}

typedef struct {
    const SpaceCtx *ctx;
    uint32_t start;
    uint32_t end;
    _Atomic bool *found;
    _Atomic uint64_t *total_iters;
    uint32_t hit_q5;
    bool hit_local;
} WorkerArg;

static void *worker_run(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    const SpaceCtx *c = wa->ctx;

    const uint32_t c_x19_sub   = c->c_x19_sub;
    const uint32_t c_x13_14_15 = c->c_x13_14_15;
    const uint32_t c_tq11_base = c->c_tq11_base;
    const uint32_t c_x11_base  = c->c_x11_base;
    const uint32_t c_x22_1_14  = c->c_x22_1_14;
    const uint32_t c_q6_base   = c->c_q6_base;
    const uint32_t c_q10_base  = c->c_q10_base;
    const uint32_t c_x10_base  = c->c_x10_base;
    const uint32_t c_x17_base  = c->c_x17_base;
    const uint32_t c_x5_base   = c->c_x5_base;
    const uint32_t Q13         = c->Q13;
    const uint32_t X18         = c->X18;
    const uint32_t tQ4         = c->tQ4;

    uint64_t local_cnt = 0;
    const uint32_t chunk = 1u << 16;

    for (uint32_t base = wa->start; base < wa->end; ) {
        if (atomic_load_explicit(wa->found, memory_order_relaxed)) break;
        uint32_t rem = wa->end - base;
        uint32_t lim = base + (rem < chunk ? rem : chunk);

        for (uint32_t Q5 = base; Q5 < lim; Q5++) {
            const uint32_t tQ5 = rotl32(Q5, 10);
            const uint32_t X19 = Q5 - c_x19_sub;
            const uint32_t X12 = X19 ^ c_x13_14_15;
            const uint32_t tQ11 = c_tq11_base - X12;
            const uint32_t Q11 = rotr32(tQ11, 10);
            const uint32_t X11 = c_x11_base - tQ11;
            const uint32_t X4 = c_x22_1_14 ^ X11;
            const uint32_t Q6 = c_q6_base + rotl32(Q5, 8) + X4;
            const uint32_t tQ6 = rotl32(Q6, 10);
            const uint32_t Q10 = tQ5 + c_q10_base + tQ6;
            const uint32_t tQ10 = rotl32(Q10, 10);
            const uint32_t X8 = Q11 - tQ6 - rotl32(Q10, 11);
            const uint32_t X10 = c_x10_base - (tQ10 | ~Q11);
            const uint32_t X17 = c_x17_base - tQ10 - (tQ11 | Q13);
            const uint32_t X9 = X18 ^ X8 ^ X10 ^ X11;
            const uint32_t tQ7 = 0xFFFFFFFFu - rotl32(Q11, 8) - Q10 - X9;
            const uint32_t Q7 = rotr32(tQ7, 10);
            const uint32_t X5 = Q7 - c_x5_base - rotl32(Q6, 14) - (Q5 & tQ4);
            const uint32_t X6 = 0u - rotl32(Q7, 7) - (tQ4 ^ (Q6 & (tQ5 ^ tQ4)));
            const uint32_t X7 = 0xFFFFFFFFu - tQ4 - (tQ5 ^ (Q7 & (tQ6 ^ tQ5)));

            if (__builtin_expect((X4 ^ X5 ^ X6 ^ X7) == X17, 0)) {
                wa->hit_q5 = Q5;
                wa->hit_local = true;
                atomic_store_explicit(wa->found, true, memory_order_relaxed);
                local_cnt += (uint64_t)(Q5 - base) + 1u;
                atomic_fetch_add_explicit(wa->total_iters, local_cnt, memory_order_relaxed);
                return NULL;
            }
        }
        local_cnt += (uint64_t)(lim - base);
        if (lim == 0u) break; /* uint32 wrap guard */
        base = lim;
    }

    atomic_fetch_add_explicit(wa->total_iters, local_cnt, memory_order_relaxed);
    return NULL;
}

static bool solve_target(const uint32_t target[5], int nthreads, uint64_t seed,
                         uint8_t msg55[55], uint64_t *out_iters, int *out_space) {
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 3) nthreads = 3;

    uint64_t rng = seed ^ ((uint64_t)target[0] << 32) ^ target[1] ^ 0xA5A55A5A12345678ULL;
    _Atomic uint64_t total_iters = 0;

    for (int sp = 0; sp < 10000; sp++) {
        SpaceCtx ctx;
        if (!build_space(&ctx, target, &rng)) continue;

        _Atomic bool found = false;
        pthread_t th[3];
        WorkerArg args[3];

        /* Partition [0, 2^32 - 1] cleanly across nthreads without overflow */
        uint64_t total_space = 1ULL << 32;
        for (int t = 0; t < nthreads; t++) {
            uint64_t s = (total_space * (uint64_t)t) / (uint64_t)nthreads;
            uint64_t e = (total_space * (uint64_t)(t + 1)) / (uint64_t)nthreads;
            if (e > 0xFFFFFFFFULL) e = 0xFFFFFFFFULL;
            args[t].ctx = &ctx;
            args[t].start = (uint32_t)s;
            args[t].end = (uint32_t)e;
            args[t].found = &found;
            args[t].total_iters = &total_iters;
            args[t].hit_q5 = 0;
            args[t].hit_local = false;
            pthread_create(&th[t], NULL, worker_run, &args[t]);
        }
        for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);

        for (int t = 0; t < nthreads; t++) {
            if (args[t].hit_local) {
                if (reconstruct_and_verify(&ctx, args[t].hit_q5, msg55)) {
                    *out_iters = atomic_load(&total_iters);
                    *out_space = sp;
                    return true;
                }
            }
        }
    }
    return false;
}

static bool parse_hex_target(const char *hex, uint32_t out[5]) {
    if (strlen(hex) != 40) return false;
    uint8_t bytes[20];
    for (int i = 0; i < 20; i++) {
        unsigned int v = 0;
        if (sscanf(hex + 2 * i, "%2x", &v) != 1) return false;
        bytes[i] = (uint8_t)v;
    }
    for (int i = 0; i < 5; i++) {
        out[i] = ((uint32_t)bytes[4 * i]) |
                 ((uint32_t)bytes[4 * i + 1] << 8) |
                 ((uint32_t)bytes[4 * i + 2] << 16) |
                 ((uint32_t)bytes[4 * i + 3] << 24);
    }
    return true;
}

static void print_hex(const uint8_t *buf, size_t n) {
    for (size_t i = 0; i < n; i++) printf("%02x", buf[i]);
}

static int run_self_test(int nthreads) {
    /* Verify known 22-step digest of "abc" (length 3 -> not 55B, so verify 55B vector directly) */
    uint8_t sample[55];
    for (int i = 0; i < 55; i++) sample[i] = (uint8_t)i;
    uint32_t target[5];
    has160_n22_hash55(sample, target);

    uint8_t recovered[55];
    uint64_t iters = 0;
    int space = 0;
    double t0 = now_sec();
    bool ok = solve_target(target, nthreads, 0x13579BDF2468ACE0ULL, recovered, &iters, &space);
    double dt = now_sec() - t0;

    if (!ok) {
        fprintf(stderr, "SELF-TEST FAIL: no solution found\n");
        return 1;
    }
    uint32_t check[5];
    has160_n22_hash55(recovered, check);
    for (int i = 0; i < 5; i++) {
        if (check[i] != target[i]) {
            fprintf(stderr, "SELF-TEST FAIL: digest mismatch\n");
            return 1;
        }
    }
    printf("SELF-TEST PASS (HAS-160 N=22 1-blk 55B): time=%.3fs spaces=%d iters=%" PRIu64 " rate=%.1fM/s\n",
           dt, space + 1, iters, (double)iters / (dt * 1e6));
    printf("MESSAGE_HEX=");
    print_hex(recovered, 55);
    printf("\n");
    return 0;
}

int main(int argc, char **argv) {
    const char *target_hex = NULL;
    int nthreads = 3;
    uint64_t seed = 0x2026121900000001ULL;
    bool self_test = false;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) {
            self_test = true;
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 0);
        } else {
            fprintf(stderr, "Usage: %s [--self-test] [--target <40-hex>] [--threads <1..3>] [--seed <u64>]\n", argv[0]);
            return 2;
        }
    }

    if (self_test) return run_self_test(nthreads);
    if (!target_hex) {
        fprintf(stderr, "Error: --target <40-hex> or --self-test required\n");
        return 2;
    }

    uint32_t target[5];
    if (!parse_hex_target(target_hex, target)) {
        fprintf(stderr, "Error: invalid 40-hex target\n");
        return 2;
    }

    uint8_t msg55[55];
    uint64_t iters = 0;
    int space = 0;
    double t0 = now_sec();
    bool ok = solve_target(target, nthreads, seed, msg55, &iters, &space);
    double dt = now_sec() - t0;
    if (!ok) {
        fprintf(stderr, "SOLVE FAIL\n");
        return 1;
    }
    printf("SOLVED HAS-160 N=22 1-blk 55B: time=%.3fs spaces=%d iters=%" PRIu64 " rate=%.1fM/s\n",
           dt, space + 1, iters, (double)iters / (dt * 1e6));
    printf("TARGET_HEX=%s\n", target_hex);
    printf("MESSAGE_HEX=");
    print_hex(msg55, 55);
    printf("\n");
    return 0;
}
