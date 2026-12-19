/*
 * Standalone C11 arbitrary-target preimage solver for 22-step FIPS 180 (1993) SHA-0
 * compression (1-block 64-byte unpadded, standard FIPS 180 IV, full 5-word
 * feed-forward, arbitrary 160-bit target).
 *
 * Algebraic Method — W[6] == W[4] (K20_rhs == 0) Schedule Resonance + Y_VALID Precomputation:
 *   Canonical Q-register parameterization Q[-4..22] under FIPS 180 SHA-0's unrotated
 *   message schedule W[i] = W[i-3] ^ W[i-8] ^ W[i-14] ^ W[i-16] with active set
 *   V = {Q[1], Q[2], Q[5], Q[7], Q[10], Q[15]} and frozen registers:
 *     Q[3]=Q[4]=~0, Q[6]=0, Q[8]=Q[9]=q8, Q[11]=0, Q[12]=~0, Q[13]=Q[14]=q13,
 *     Q[16]=0, Q[17]=~0.
 *   1. W[12], W[13], W[16], W[17], W[18], W[20], W[21] are constants of (T, q8, q13).
 *   2. Solving K20_rhs == 0 (W[12] == W[20] ^ W[17]) fixes q8 in O(1) for
 *      2^31 choices of q13 (2^32 exact (q8, q13) pairs), collapsing eq20 to:
 *        W[6] == W[4]  <=>  Q[7] - Q[5] == -ROTL(IV[0], 30) = 0xA62EB740 (mod 2^32),
 *      which holds IDENTICALLY for every Q[2] (zero loss).
 *   3. Precomputing all 293,885 values y = Q[5] satisfying (~(y + 0xA62EB740) & ROTL(y, 30)) == 0
 *      (5.61 MB table, built in ~6 ms, completely target-independent) collapses W[8] to
 *      an exact constant (eliminating the 2^{-13.28} soft-Ch penalty from the inner loop).
 *   4. For each (q8, q13) and each y in Y_VALID (with x = y + 0xA62EB740):
 *        eq21 -> Q[1]  (O(1), 100% probability for arbitrary K21_rhs = W[21] ^ W[18] ^ W[13])
 *        eq16 -> Q[2]  (O(1))
 *        eq19 -> Q[15] (O(1))
 *        eq18 -> Q[10] (O(1))
 *      leaving only the single 32-bit eq17 check (W[14] ^ W[9] ^ W[3] ^ W[1] == W[17],
 *      expected 2^32.0 candidates, ~2-5 s on 8T Apple M1 Max).
 *
 * Build:
 *   cc -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread sha0_n22_resonance_solver.c -o sha0_n22_resonance_solver
 *
 * Usage:
 *   ./sha0_n22_resonance_solver --self-test
 *   ./sha0_n22_resonance_solver <40-hex-target> [--threads T] [--seed S]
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

static const uint32_t SHA0_IV[5] = {
    0x67452301u, 0xEFCDAB89u, 0x98BADCFEu, 0x10325476u, 0xC3D2E1F0u
};
static const uint32_t K0 = 0x5A827999u;
static const uint32_t K1 = 0x6ED9EBA1u;
static const uint32_t K2 = 0x8F1BBCDCu;
static const uint32_t K3 = 0xCA62C1D6u;
static const uint32_t DELTA_IV0 = 0xA62EB740u; /* (-ROTL(SHA0_IV[0], 30)) mod 2^32 */

static inline uint32_t rotl32(uint32_t x, unsigned n) { return (x << n) | (x >> (32u - n)); }
static inline uint32_t rotr32(uint32_t x, unsigned n) { return (x >> n) | (x << (32u - n)); }
static inline uint32_t ch32(uint32_t x, uint32_t y, uint32_t z) { return (x & y) | ((~x) & z); }
static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static double wall_seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void sha0_compress_steps(const uint32_t cv[5], const uint32_t w16[16], int steps, uint32_t out[5]) {
    uint32_t W[80];
    for (int i = 0; i < 16; i++) W[i] = w16[i];
    for (int i = 16; i < steps; i++) {
        W[i] = W[i - 3] ^ W[i - 8] ^ W[i - 14] ^ W[i - 16];
    }
    uint32_t a = cv[0], b = cv[1], c = cv[2], d = cv[3], e = cv[4];
    for (int i = 0; i < steps; i++) {
        uint32_t f, k;
        if (i < 20) { f = ch32(b, c, d); k = K0; }
        else if (i < 40) { f = b ^ c ^ d; k = K1; }
        else if (i < 60) { f = (b & c) | (b & d) | (c & d); k = K2; }
        else { f = b ^ c ^ d; k = K3; }
        uint32_t t = rotl32(a, 5) + f + e + k + W[i];
        e = d; d = c; c = rotl32(b, 30); b = a; a = t;
    }
    out[0] = cv[0] + a; out[1] = cv[1] + b; out[2] = cv[2] + c;
    out[3] = cv[3] + d; out[4] = cv[4] + e;
}

typedef struct {
    uint32_t y;
    uint32_t r5_x;
    uint32_t r5_y;
    uint32_t r30_x;
    uint32_t r30_y;
} YEntry;

typedef struct {
    uint8_t k, c, yk, yk1;
    uint32_t yval;
} YFrame;

static YEntry *build_y_valid(size_t *out_len) {
    YEntry *arr = malloc(300000 * sizeof(YEntry));
    size_t n = 0;
    YFrame st[64];
    for (uint8_t y0 = 0; y0 < 2; y0++) {
        for (uint8_t y1 = 0; y1 < 2; y1++) {
            int sp = 0;
            st[sp++] = (YFrame){0, 0, y0, y1, (uint32_t)y0 | ((uint32_t)y1 << 1)};
            while (sp > 0) {
                YFrame f = st[--sp];
                uint8_t k = f.k;
                if (k == 32) {
                    uint32_t y = f.yval;
                    uint32_t x = y + DELTA_IV0;
                    arr[n++] = (YEntry){y, rotl32(x, 5), rotl32(y, 5), rotl32(x, 30), rotl32(y, 30)};
                    continue;
                }
                uint8_t dk = (uint8_t)((DELTA_IV0 >> k) & 1u);
                uint8_t xk = f.yk ^ dk ^ f.c;
                uint8_t nc = (uint8_t)((f.yk + dk + f.c) >> 1);
                if (k < 30) {
                    st[sp++] = (YFrame){(uint8_t)(k + 1), nc, f.yk1, 0u, f.yval};
                    if (xk == 1u) {
                        st[sp++] = (YFrame){(uint8_t)(k + 1), nc, f.yk1, 1u, f.yval | (1u << (k + 2))};
                    }
                } else if (k == 30) {
                    if (xk == 1u || y0 == 0u) {
                        st[sp++] = (YFrame){(uint8_t)(k + 1), nc, f.yk1, y0, f.yval};
                    }
                } else {
                    if (xk == 1u || y1 == 0u) {
                        st[sp++] = (YFrame){(uint8_t)(k + 1), nc, f.yk1, y1, f.yval};
                    }
                }
            }
        }
    }
    *out_len = n;
    return arr;
}

typedef struct {
    uint32_t T[5];
    uint32_t Q18, Q19, Q20, Q21, Q22;
    uint32_t W20, W21;
    uint32_t r30_A0, r30_B0, c_W0, c_Q2, c_B20, c_D21, c_W3, c_Q15, c_W1;
    const YEntry *y_arr;
    size_t y_len;
    uint64_t seed;
    int tid, nthreads;
    atomic_int *found;
    atomic_uint_fast64_t *tested;
    uint32_t out_w16[16];
    bool hit;
} WorkerCtx;

static void *worker(void *arg) {
    WorkerCtx *ctx = (WorkerCtx *)arg;
    const uint32_t Q18 = ctx->Q18, Q19 = ctx->Q19;
    const uint32_t W20 = ctx->W20, W21 = ctx->W21;
    const uint32_t r30_A0 = ctx->r30_A0, r30_B0 = ctx->r30_B0;
    const uint32_t c_W0 = ctx->c_W0, c_Q2 = ctx->c_Q2, c_B20 = ctx->c_B20;
    const uint32_t c_D21 = ctx->c_D21, c_W3 = ctx->c_W3, c_Q15 = ctx->c_Q15, c_W1 = ctx->c_W1;
    const YEntry *y_arr = ctx->y_arr;
    const size_t y_len = ctx->y_len;

    uint64_t rng = ctx->seed ^ ((uint64_t)ctx->tid * 0x9E3779B97F4A7C15ULL + 1ULL);
    uint64_t local_tested = 0;

    while (!atomic_load_explicit(ctx->found, memory_order_relaxed)) {
        uint32_t q13 = (uint32_t)splitmix64(&rng);
        uint32_t r30_q13 = rotl32(q13, 30);
        uint32_t W17 = Q18 - 0xFFFFFFFFu - r30_q13 - r30_q13 - K0;
        uint32_t target_W12 = W20 ^ W17;
        uint32_t diff = (q13 + 1u - K0) - target_W12;
        if (diff & 1u) continue;

        uint32_t W16 = 0xFFFFFFFFu - 0u - r30_q13 - 0xFFFFFFFFu - K0;
        uint32_t W18 = Q19 - rotl32(Q18, 5) - 0u - r30_q13 - K0;
        uint32_t c_W15 = 0u - ch32(q13, r30_q13, 0xFFFFFFFFu) - K0;
        uint32_t c_W14 = 0u - rotl32(q13, 5) - ch32(q13, 0xFFFFFFFFu, 0u) - K0;

        for (uint32_t hi = 0; hi < 2; hi++) {
            if (atomic_load_explicit(ctx->found, memory_order_relaxed)) break;
            uint32_t r30_q8 = (diff >> 1) | (hi << 31);
            uint32_t q8 = rotr32(r30_q8, 30);

            uint32_t W8  = q8 - rotl32(q8, 5) - 0u - 0xFFFFFFFFu - K0;
            uint32_t W13 = q13 - rotl32(q13, 5) - 0u - r30_q8 - K0;
            uint32_t w16_13_8 = W16 ^ W13 ^ W8;
            uint32_t K21_rhs = W21 ^ W18 ^ W13;
            uint32_t C21 = q8 - 0xFFFFFFFFu - 0xFFFFFFFFu - K0;
            uint32_t c_W11 = 0xFFFFFFFFu - r30_q8 - K0;
            uint32_t c_W9  = 0u - rotl32(q8, 5) - K0;
            uint32_t q8_and_r30q8 = q8 & r30_q8;
            uint32_t not_q8 = ~q8;

            for (size_t i = 0; i < y_len; i++) {
                const YEntry e = y_arr[i];
                uint32_t D21 = ((C21 - e.r5_x) ^ K21_rhs) + e.r5_y;
                uint32_t r30_q1 = c_D21 - D21;
                uint32_t q1 = rotr32(r30_q1, 30);

                uint32_t W0 = q1 + c_W0;
                uint32_t W2 = w16_13_8 ^ W0;
                uint32_t q2 = rotr32(c_Q2 - ch32(q1, r30_A0, r30_B0) - W2, 5);
                uint32_t r30_q2 = rotl32(q2, 30);

                uint32_t W3 = c_W3 - ch32(q2, r30_q1, r30_A0);
                uint32_t W5 = D21 - e.r5_y;
                uint32_t W11 = c_W11 - e.r30_x;
                uint32_t W19 = W16 ^ W11 ^ W5 ^ W3;
                uint32_t q15 = rotr32(c_Q15 - W19, 30);

                uint32_t W4 = e.y + c_B20 - r30_q2;
                uint32_t W15 = c_W15 - rotl32(q15, 5);
                uint32_t W10 = W18 ^ W15 ^ W4 ^ W2;
                uint32_t f10 = q8_and_r30q8 | (not_q8 & e.r30_x);
                uint32_t q10 = rotr32(0u - f10 - K0 - W10, 5);

                uint32_t W1 = q2 - rotl32(q1, 5) + c_W1;
                uint32_t W9 = q10 + c_W9 - (q8 & e.r30_x) - e.r30_y;
                uint32_t W14 = q15 + c_W14 - rotl32(q10, 30);
                local_tested++;

                if (__builtin_expect((W14 ^ W9 ^ W3 ^ W1) == W17, 0)) {
                    uint32_t w16[16];
                    w16[0] = W0; w16[1] = W1; w16[2] = W2; w16[3] = W3;
                    w16[4] = W4; w16[5] = W5;
                    w16[6] = W4;
                    w16[7] = C21 - e.r5_x;
                    w16[8] = W8; w16[9] = W9; w16[10] = W10; w16[11] = W11;
                    w16[12] = target_W12; w16[13] = W13; w16[14] = W14; w16[15] = W15;
                    uint32_t chk[5];
                    sha0_compress_steps(SHA0_IV, w16, 22, chk);
                    if (memcmp(chk, ctx->T, sizeof(chk)) == 0) {
                        int exp = 0;
                        if (atomic_compare_exchange_strong(ctx->found, &exp, 1)) {
                            memcpy(ctx->out_w16, w16, sizeof(w16));
                            ctx->hit = true;
                        }
                        goto done;
                    }
                }
            }
        }
    }
done:
    atomic_fetch_add_explicit(ctx->tested, local_tested, memory_order_relaxed);
    return NULL;
}

static bool self_test(void) {
    /* 1. Full 80-step FIPS 180 (1993) SHA-0("abc") */
    uint32_t w_abc[16];
    memset(w_abc, 0, sizeof(w_abc));
    w_abc[0] = 0x61626380u;
    w_abc[15] = 24u;
    uint32_t d[5];
    sha0_compress_steps(SHA0_IV, w_abc, 80, d);
    const uint32_t exp[5] = {0x0164B8A9u, 0x14CD2A5Eu, 0x74C4F7FFu, 0x082C4D97u, 0xF1EDF880u};
    if (memcmp(d, exp, sizeof(d)) != 0) {
        fprintf(stderr, "SELF-TEST FAIL: SHA-0(abc) mismatch\n");
        return false;
    }
    /* 2. Y_VALID count & algebraic check */
    size_t y_len = 0;
    YEntry *y_arr = build_y_valid(&y_len);
    if (y_len != 293885u) {
        fprintf(stderr, "SELF-TEST FAIL: Y_VALID len=%zu != 293885\n", y_len);
        free(y_arr);
        return false;
    }
    for (size_t i = 0; i < y_len; i++) {
        uint32_t y = y_arr[i].y;
        uint32_t x = y + DELTA_IV0;
        if (((~x) & rotl32(y, 30)) != 0u) {
            fprintf(stderr, "SELF-TEST FAIL: Y_VALID[%zu] invalid\n", i);
            free(y_arr);
            return false;
        }
    }
    free(y_arr);
    printf("SELF-TEST PASS: FIPS 180 SHA-0(abc) 80-step & Y_VALID (293885 exact entries)\n");
    return true;
}

static bool parse_hex_target(const char *hex, uint32_t T[5]) {
    if (strlen(hex) != 40) return false;
    for (int i = 0; i < 5; i++) {
        uint32_t v = 0;
        for (int j = 0; j < 8; j++) {
            char c = hex[i * 8 + j];
            uint32_t d = (c >= '0' && c <= '9') ? (uint32_t)(c - '0') :
                         (c >= 'a' && c <= 'f') ? (uint32_t)(c - 'a' + 10) :
                         (c >= 'A' && c <= 'F') ? (uint32_t)(c - 'A' + 10) : 99u;
            if (d == 99u) return false;
            v = (v << 4) | d;
        }
        T[i] = v;
    }
    return true;
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--self-test") == 0) {
        return self_test() ? 0 : 1;
    }
    const char *target_str = NULL;
    int nthreads = 8;
    uint64_t seed = 0x2026121900000022ULL;
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) seed = strtoull(argv[++i], NULL, 0);
        else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_str = argv[++i];
        else if (argv[i][0] != '-' && target_str == NULL) target_str = argv[i];
    }
    if (!target_str) {
        fprintf(stderr, "Usage: %s <40-hex-target> [--threads T] [--seed S]\n", argv[0]);
        fprintf(stderr, "       %s --self-test\n", argv[0]);
        return 2;
    }
    uint32_t T[5];
    if (!parse_hex_target(target_str, T)) {
        fprintf(stderr, "Invalid 40-hex target\n");
        return 2;
    }
    if (nthreads < 1) nthreads = 1;

    double t0 = wall_seconds();
    size_t y_len = 0;
    YEntry *y_arr = build_y_valid(&y_len);
    double t_prep = wall_seconds();
    fprintf(stderr, "[Init] Built Y_VALID (%zu entries, %.2f MB) in %.4fs\n",
            y_len, (double)(y_len * sizeof(YEntry)) / (1024.0 * 1024.0), t_prep - t0);

    WorkerCtx base;
    memset(&base, 0, sizeof(base));
    memcpy(base.T, T, sizeof(T));
    base.Q18 = rotr32(T[4] - SHA0_IV[4], 30);
    base.Q19 = rotr32(T[3] - SHA0_IV[3], 30);
    base.Q20 = rotr32(T[2] - SHA0_IV[2], 30);
    base.Q21 = T[1] - SHA0_IV[1];
    base.Q22 = T[0] - SHA0_IV[0];
    base.W20 = base.Q21 - rotl32(base.Q20, 5) - (base.Q19 ^ rotl32(base.Q18, 30) ^ 0xFFFFFFFFu) - 0u - K1;
    base.W21 = base.Q22 - rotl32(base.Q21, 5) - (base.Q20 ^ rotl32(base.Q19, 30) ^ rotl32(base.Q18, 30)) - 0xFFFFFFFFu - K1;
    base.r30_A0 = rotl32(SHA0_IV[0], 30);
    base.r30_B0 = rotl32(SHA0_IV[1], 30);
    base.c_W0 = 0u - rotl32(SHA0_IV[0], 5) - ch32(SHA0_IV[1], SHA0_IV[2], SHA0_IV[3]) - SHA0_IV[4] - K0;
    base.c_Q2 = 0xFFFFFFFFu - SHA0_IV[2] - K0;
    base.c_B20 = 0u - 0xFFFFFFFFu - base.r30_A0 - K0;
    base.c_D21 = 0u - 0xFFFFFFFFu - K0;
    base.c_W3 = 0u - base.r30_B0 - K0;
    base.c_Q15 = base.Q20 - rotl32(base.Q19, 5) - ch32(base.Q18, 0xFFFFFFFFu, 0u) - K0;
    base.c_W1 = 0u - ch32(SHA0_IV[0], base.r30_B0, SHA0_IV[2]) - SHA0_IV[3] - K0;
    base.y_arr = y_arr;
    base.y_len = y_len;
    base.seed = seed;

    atomic_int found = 0;
    atomic_uint_fast64_t tested = 0;
    WorkerCtx *ctxs = calloc((size_t)nthreads, sizeof(WorkerCtx));
    pthread_t *th = calloc((size_t)nthreads, sizeof(pthread_t));
    for (int t = 0; t < nthreads; t++) {
        ctxs[t] = base;
        ctxs[t].tid = t; ctxs[t].nthreads = nthreads;
        ctxs[t].found = &found; ctxs[t].tested = &tested;
        pthread_create(&th[t], NULL, worker, &ctxs[t]);
    }
    uint32_t hit_w16[16];
    bool ok = false;
    for (int t = 0; t < nthreads; t++) {
        pthread_join(th[t], NULL);
        if (ctxs[t].hit) { memcpy(hit_w16, ctxs[t].out_w16, sizeof(hit_w16)); ok = true; }
    }
    double t1 = wall_seconds();
    uint64_t tot = atomic_load(&tested);
    free(ctxs); free(th); free(y_arr);
    if (!ok) { fprintf(stderr, "No hit\n"); return 1; }

    printf("TARGET=");
    for (int i = 0; i < 5; i++) printf("%08x", T[i]);
    printf("\nBLOCK64=");
    for (int i = 0; i < 16; i++) printf("%08x", hit_w16[i]);
    printf("\nTIME_S=%.3f CANDIDATES=%" PRIu64 " RATE_BS=%.2f\n",
           t1 - t0, tot, (double)tot / ((t1 - t0) * 1e9));
    return 0;
}
