/*
 * Standalone CPU Preimage Solver for 23-Step HAS-160 (TTAS.KO-12.0011/R1)
 * Setting: Unpadded 64-Byte Compression Function, Standard IV, Arbitrary 160-Bit Target
 *
 * Algebraic Method:
 *   Canonical Q-register parameterization with 9 Round-1 bindings:
 *     Q4 = Q5 = Q7 = Q13 = Q16 = Q17 = 0xFFFFFFFF, Q8 = Q12 = 0, Q1 = Q0.
 *   - Outer Stage (O(1)):
 *     From Target - IV, recover Q18..Q22, X6 (Step 22) -> Q3 (Step 8), X3 (Step 21) -> Q0 (=Q1, Step 4).
 *     For any free outer register Q6, compute X4 (Step 6) and solve Q2 (Step 7) so that
 *     X4 ^ X5 ^ X6 == 0 identically (Zero-Collapse of XOR_X17), turning X17 = X4 ^ X5 ^ X6 ^ X7
 *     into the exact additive linear equation X17 == X7.
 *   - Inner Stage (2^32 loop over Q15, < 1 KB RAM):
 *     Given Q15, compute X14, X22, and X11 = X1 ^ X4 ^ X14 ^ X22.
 *     Eliminating (Q10, Q14) across Step 10 (X16), Step 14 (X11), and X17 == X7 modulo N = 2^32 - 1
 *     yields the 1x1 ring congruence:
 *       lambda * Q9 == rhs_ring + nu (mod 2^32 - 1),  lambda = 1 + 2^19 + 2^22 + 2^31, gcd(lambda, N) = 3,
 *     where the single dominant carry-noise residue nu = 4097 covers ~43.8% of all solutions.
 *     Testing only rhs_ring % 3 == 1 (nu = 4097) lifts 3 CRT roots Q9, recovers (Q10, Q14),
 *     verifies Q15_chk == Q15, solves Q11 linearly from XOR_X19, and checks only XOR_X18.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread has160_n23_unpad_solver.c -o has160_n23_unpad_solver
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

static const unsigned MSG_IDX[23] = {
    18, 0, 1, 2, 3, 19, 4, 5, 6, 7, 16, 8, 9, 10, 11, 17, 12, 13, 14, 15,
    22, 3, 6
};

/* Ring constants: N = 2^32 - 1 = 3 * 1431655765, lambda = 1 + 2^19 + 2^22 + 2^31 = 3 * 717400747 */
static const uint32_t MODN3 = 1431655765u;
static const uint32_t INV_LAM3 = 1296139193u; /* (717400747)^{-1} mod 1431655765 */

static inline uint32_t rotl32(uint32_t x, unsigned n) {
    return (x << n) | (x >> (32u - n));
}

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}

static inline uint32_t if32(uint32_t b, uint32_t c, uint32_t d) {
    return d ^ (b & (c ^ d));
}

static inline uint32_t modN_u64(uint64_t x) {
    uint64_t s = (x & 0xFFFFFFFFULL) + (x >> 32);
    s = (s & 0xFFFFFFFFULL) + (s >> 32);
    return (s == 0xFFFFFFFFULL) ? 0u : (uint32_t)s;
}

static inline uint32_t mod_modn3(uint64_t x) {
    uint32_t r = modN_u64(x);
    if (r >= 2u * MODN3) r -= 2u * MODN3;
    else if (r >= MODN3) r -= MODN3;
    return r;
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

static void has160_compress_n23(const uint32_t cv[5], const uint8_t blk[64], uint32_t out[5]) {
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
    for (int i = 0; i < 5; i++) st[i] = cv[i];

    for (unsigned t = 0; t < 23; t++) {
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
    for (int i = 0; i < 5; i++) out[i] = cv[i] + st[i];
}

typedef struct {
    uint32_t target[5];
    uint32_t Q0, Q2, Q3, Q6, tQ6;
    uint32_t X0, X1, X2, X3, X4, X5, X6, X16, X18, X19;
    uint32_t c16, c14, c20, c15, cx7;
    uint32_t c_x1_x4;
    uint32_t c_ring_4097; /* (c_ring + 4097) mod (2^32 - 1) */
} SpaceCtx;

static void build_space(SpaceCtx *ctx, const uint32_t target[5], uint32_t q6) {
    for (int i = 0; i < 5; i++) ctx->target[i] = target[i];

    const uint32_t qm1  = HAS160_IV[0];
    const uint32_t qm2  = HAS160_IV[1];
    const uint32_t tqm5 = HAS160_IV[4];
    const uint32_t tqm4 = HAS160_IV[3];
    const uint32_t tqm3 = HAS160_IV[2];
    const uint32_t tqm2 = rotl32(qm2, 10);
    const uint32_t tqm1 = rotl32(qm1, 10);

    uint32_t st_end[5];
    for (int i = 0; i < 5; i++) st_end[i] = target[i] - HAS160_IV[i];

    uint32_t tQ19 = st_end[0], Q19 = rotr32(tQ19, 17);
    uint32_t tQ18 = st_end[1], Q18 = rotr32(tQ18, 17);
    uint32_t Q22  = st_end[2];
    uint32_t Q21  = st_end[3];
    uint32_t tQ20 = st_end[4], Q20 = rotr32(tQ20, 17);

    /* Step 22 -> X6 -> Step 8 -> Q3 */
    uint32_t X6 = Q22 - 0xFFFFFFFFu - rotl32(Q21, S1[2]) - (Q20 ^ tQ19 ^ tQ18) - RK[1];
    uint32_t tQ3 = 0u - 0xFFFFFFFFu - 0xFFFFFFFFu - X6;
    uint32_t Q3 = rotr32(tQ3, 10);

    /* Step 21 -> X3 -> Step 4 -> Q0 (= Q1) */
    uint32_t X3 = Q21 - 0xFFFFFFFFu - rotl32(Q20, S1[1]) - (Q19 ^ tQ18 ^ 0xFFFFFFFFu) - RK[1];
    uint32_t tQ0 = 0xFFFFFFFFu - tqm1 - rotl32(Q3, S1[4]) - X3;
    uint32_t Q0 = rotr32(tQ0, 10);

    /* Free outer Q6 -> X4, X5 = X4 ^ X6 -> Q2 (exact X4 ^ X5 ^ X6 == 0!) */
    uint32_t tQ6 = rotl32(q6, 10);
    uint32_t X4 = q6 - tQ0 - 0xFFFFFFFFu - tQ3;
    uint32_t X5 = X4 ^ X6;
    uint32_t tQ2 = (0u - X5) - rotl32(q6, S1[7]);
    uint32_t Q2 = rotr32(tQ2, 10);

    uint32_t X18 = Q0 - tqm5 - rotl32(qm1, 5) - if32(qm2, tqm3, tqm4);
    uint32_t X0  = Q0 - tqm4 - rotl32(Q0, 11) - if32(qm1, tqm2, tqm3);
    uint32_t X1  = Q2 - tqm3 - rotl32(Q0, 7)  - if32(Q0, tqm1, tqm2);
    uint32_t X2  = Q3 - tqm2 - rotl32(Q2, 15) - if32(Q0, tQ0, tqm1);
    uint32_t X19 = 0xFFFFFFFFu - tQ0 - 0xFFFFFFFFu - if32(Q3, tQ2, tQ0);
    uint32_t X16 = X0 ^ X1 ^ X2 ^ X3;

    uint32_t c16 = 0xFFFFFFFFu + tQ6 + X16;
    uint32_t c14 = Q18 - 0xFFFFFFFFu - 0xFFFFFFFFu;
    uint32_t c20 = Q20 - rotl32(Q19, S1[0]) - (Q18 ^ 0xFFFFFFFFu ^ 0xFFFFFFFFu) - RK[1];
    uint32_t c15 = Q19 - rotl32(Q18, S1[19]) - 0xFFFFFFFFu;
    uint32_t cx7 = 1u - tQ6;

    uint32_t r10_c16 = rotl32(c16, 10);
    uint32_t r22_c16 = rotl32(c16, 22);
    /* rhs_ring = a - 2^12 * b - r10_c16 - r22_c16 (mod N) */
    uint32_t c_ring = modN_u64((uint64_t)(0xFFFFFFFFu - r10_c16) + (uint64_t)(0xFFFFFFFFu - r22_c16));
    uint32_t c_ring_4097 = modN_u64((uint64_t)c_ring + 4097ULL);

    ctx->Q0 = Q0; ctx->Q2 = Q2; ctx->Q3 = Q3; ctx->Q6 = q6; ctx->tQ6 = tQ6;
    ctx->X0 = X0; ctx->X1 = X1; ctx->X2 = X2; ctx->X3 = X3;
    ctx->X4 = X4; ctx->X5 = X5; ctx->X6 = X6;
    ctx->X16 = X16; ctx->X18 = X18; ctx->X19 = X19;
    ctx->c16 = c16; ctx->c14 = c14; ctx->c20 = c20; ctx->c15 = c15; ctx->cx7 = cx7;
    ctx->c_x1_x4 = X1 ^ X4;
    ctx->c_ring_4097 = c_ring_4097;
}

static bool reconstruct_and_verify(const SpaceCtx *c, uint32_t q15, uint32_t q9, uint8_t blk64[64]) {
    uint32_t tq15 = rotl32(q15, 10);
    uint32_t x14 = c->c14 - tq15;
    uint32_t x22 = c->c20 - tq15;
    uint32_t x11 = c->c_x1_x4 ^ x14 ^ x22;

    uint32_t q10 = rotl32(q9, 9) + c->c16;
    uint32_t tq10 = rotl32(q10, 10);
    uint32_t tq9 = rotl32(q9, 10);
    uint32_t q14 = x11 + tq9 + 0xFFFFFFFFu + tq10;
    uint32_t x7 = q9 + c->cx7;
    if (x7 + tq10 + rotl32(q14, 12) != q15) return false;

    uint32_t tq14 = rotl32(q14, 10);
    uint32_t x13 = (q15 & ~tq14) + 1u;
    uint32_t x15 = c->c15 - tq14;
    uint32_t x12 = c->X19 ^ x13 ^ x14 ^ x15;
    uint32_t tq11 = 0xFFFFFFFFu - rotl32(q15, 9) - q14 - x12;
    uint32_t q11 = rotr32(tq11, 10);

    uint32_t x8 = q11 - c->tQ6 - rotl32(q10, 11) - (~q9);
    uint32_t x9 = 1u - rotl32(q11, 8) - (q10 & tq9);
    uint32_t x10 = 0xFFFFFFFFu - if32(q11, tq10, tq9);
    if ((x8 ^ x9 ^ x10 ^ x11) != c->X18) return false;

    uint32_t words[16] = {
        c->X0, c->X1, c->X2, c->X3,
        c->X4, c->X5, c->X6, x7,
        x8, x9, x10, x11,
        x12, x13, x14, x15
    };
    for (int i = 0; i < 16; i++) {
        blk64[4 * i + 0] = (uint8_t)(words[i] & 0xFFu);
        blk64[4 * i + 1] = (uint8_t)((words[i] >> 8) & 0xFFu);
        blk64[4 * i + 2] = (uint8_t)((words[i] >> 16) & 0xFFu);
        blk64[4 * i + 3] = (uint8_t)((words[i] >> 24) & 0xFFu);
    }
    uint32_t chk[5];
    has160_compress_n23(HAS160_IV, blk64, chk);
    for (int i = 0; i < 5; i++) {
        if (chk[i] != c->target[i]) return false;
    }
    return true;
}

typedef struct {
    const SpaceCtx *ctx;
    uint32_t start;
    uint32_t end;
    _Atomic bool *found;
    _Atomic uint64_t *total_iters;
    uint32_t hit_q15;
    uint32_t hit_q9;
    bool hit_local;
} WorkerArg;

static void *worker_run(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    const SpaceCtx *c = wa->ctx;

    const uint32_t c14 = c->c14;
    const uint32_t c20 = c->c20;
    const uint32_t c16 = c->c16;
    const uint32_t c15 = c->c15;
    const uint32_t cx7 = c->cx7;
    const uint32_t c_x1_x4 = c->c_x1_x4;
    const uint32_t c_ring_4097 = c->c_ring_4097;
    const uint32_t X18 = c->X18;
    const uint32_t X19 = c->X19;
    const uint32_t tQ6 = c->tQ6;

    uint64_t local_cnt = 0;
    const uint32_t chunk = 1u << 16;

    for (uint32_t base = wa->start; base < wa->end; ) {
        if (atomic_load_explicit(wa->found, memory_order_relaxed)) break;
        uint32_t rem = wa->end - base;
        uint32_t lim = base + (rem < chunk ? rem : chunk);

        for (uint32_t q15 = base; q15 < lim; q15++) {
            uint32_t tq15 = rotl32(q15, 10);
            uint32_t x14 = c14 - tq15;
            uint32_t x22 = c20 - tq15;
            uint32_t x11 = c_x1_x4 ^ x14 ^ x22;

            uint32_t a = q15 - cx7;
            uint32_t r12_b = rotl32(x11 - 1u, 12);
            /* val = (a + (N - r12_b) + c_ring + 4097) mod N */
            uint32_t val = modN_u64((uint64_t)a + (uint64_t)(0xFFFFFFFFu - r12_b) + (uint64_t)c_ring_4097);

            /* Fast divisibility by 3: q = val / 3, check 3*q == val */
            uint32_t q3 = (uint32_t)(((uint64_t)val * 0xAAAAAAABULL) >> 33);
            if (q3 * 3u != val) continue;

            uint32_t u0 = mod_modn3((uint64_t)q3 * (uint64_t)INV_LAM3);

            /* Test all 3 CRT roots u0, u0 + MODN3, u0 + 2*MODN3 */
            uint32_t u = u0;
            for (int r = 0; r < 3; r++, u += MODN3) {
                uint32_t q10 = rotl32(u, 9) + c16;
                uint32_t tq10 = rotl32(q10, 10);
                uint32_t tq9 = rotl32(u, 10);
                uint32_t q14 = x11 + tq9 + 0xFFFFFFFFu + tq10;
                uint32_t x7 = u + cx7;
                if (x7 + tq10 + rotl32(q14, 12) != q15) continue;

                uint32_t tq14 = rotl32(q14, 10);
                uint32_t x13 = (q15 & ~tq14) + 1u;
                uint32_t x15 = c15 - tq14;
                uint32_t x12 = X19 ^ x13 ^ x14 ^ x15;
                uint32_t tq11 = 0xFFFFFFFFu - rotl32(q15, 9) - q14 - x12;
                uint32_t q11 = rotr32(tq11, 10);

                uint32_t x8 = q11 - tQ6 - rotl32(q10, 11) - (~u);
                uint32_t x9 = 1u - rotl32(q11, 8) - (q10 & tq9);
                uint32_t x10 = 0xFFFFFFFFu - if32(q11, tq10, tq9);
                if (__builtin_expect((x8 ^ x9 ^ x10 ^ x11) == X18, 0)) {
                    wa->hit_q15 = q15;
                    wa->hit_q9 = u;
                    wa->hit_local = true;
                    atomic_store_explicit(wa->found, true, memory_order_relaxed);
                    local_cnt += (uint64_t)(q15 - base) + 1u;
                    atomic_fetch_add_explicit(wa->total_iters, local_cnt, memory_order_relaxed);
                    return NULL;
                }
            }
        }
        local_cnt += (uint64_t)(lim - base);
        if (lim == 0u) break;
        base = lim;
    }

    atomic_fetch_add_explicit(wa->total_iters, local_cnt, memory_order_relaxed);
    return NULL;
}

static bool solve_target(const uint32_t target[5], int nthreads, uint64_t seed,
                         uint8_t blk64[64], uint64_t *out_iters, int *out_spaces) {
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 3) nthreads = 3;

    uint64_t rng = seed ^ ((uint64_t)target[0] << 32) ^ target[1] ^ 0x2026121900000023ULL;
    _Atomic uint64_t total_iters = 0;

    for (int sp = 0; sp < 64; sp++) {
        SpaceCtx ctx;
        /* Pick outer Q6 with small c16 (< 0x04000000) so rotl(Q9,9)+c16 rarely carries
         * and the single dominant carry-noise residue nu = 4097 achieves ~48% coverage! */
        for (;;) {
            uint32_t q6 = (uint32_t)splitmix64(&rng);
            build_space(&ctx, target, q6);
            if (ctx.c16 < 0x04000000u) break;
        }

        _Atomic bool found = false;
        pthread_t th[3];
        WorkerArg args[3];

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
            args[t].hit_q15 = 0;
            args[t].hit_q9 = 0;
            args[t].hit_local = false;
            pthread_create(&th[t], NULL, worker_run, &args[t]);
        }
        for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);

        for (int t = 0; t < nthreads; t++) {
            if (args[t].hit_local) {
                if (reconstruct_and_verify(&ctx, args[t].hit_q15, args[t].hit_q9, blk64)) {
                    *out_iters = atomic_load(&total_iters);
                    *out_spaces = sp + 1;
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
    /* Verify ring inverse identity first */
    if (((uint64_t)717400747ULL * (uint64_t)INV_LAM3) % (uint64_t)MODN3 != 1ULL) {
        fprintf(stderr, "SELF-TEST FAIL: INV_LAM3 mismatch\n");
        return 1;
    }
    uint32_t zero_t[5] = { 0, 0, 0, 0, 0 };
    uint8_t blk64[64];
    uint64_t iters = 0;
    int spaces = 0;
    double t0 = now_sec();
    bool ok = solve_target(zero_t, nthreads, 2300ULL, blk64, &iters, &spaces);
    double dt = now_sec() - t0;
    if (!ok) {
        fprintf(stderr, "SELF-TEST FAIL: no solution found\n");
        return 1;
    }
    uint32_t chk[5];
    has160_compress_n23(HAS160_IV, blk64, chk);
    for (int i = 0; i < 5; i++) {
        if (chk[i] != 0u) {
            fprintf(stderr, "SELF-TEST FAIL: digest mismatch\n");
            return 1;
        }
    }
    printf("SELF-TEST PASS (HAS-160 N=23 unpadded 64B): time=%.3fs spaces=%d iters=%" PRIu64 " rate=%.1fM/s\n",
           dt, spaces, iters, (double)iters / (dt * 1e6));
    printf("BLOCK64_HEX=");
    print_hex(blk64, 64);
    printf("\n");
    return 0;
}

int main(int argc, char **argv) {
    const char *target_hex = NULL;
    int nthreads = 3;
    uint64_t seed = 2301ULL;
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

    uint8_t blk64[64];
    uint64_t iters = 0;
    int spaces = 0;
    double t0 = now_sec();
    bool ok = solve_target(target, nthreads, seed, blk64, &iters, &spaces);
    double dt = now_sec() - t0;
    if (!ok) {
        fprintf(stderr, "SOLVE FAIL\n");
        return 1;
    }
    printf("SOLVED HAS-160 N=23 unpadded 64B: time=%.3fs spaces=%d iters=%" PRIu64 " rate=%.1fM/s\n",
           dt, spaces, iters, (double)iters / (dt * 1e6));
    printf("TARGET_HEX=%s\n", target_hex);
    printf("BLOCK64_HEX=");
    print_hex(blk64, 64);
    printf("\n");
    return 0;
}
