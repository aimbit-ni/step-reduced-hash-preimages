/*
 * Standalone CPU Preimage Solver for 13-Step RIPEMD-160 Compression Function
 * (N = 13 / 80 per branch = 26 / 160 total steps, 64-byte block, Standard IV,
 *  arbitrary 160-bit target).
 *
 * Algebraic Method (Zero Bindings, Single 32-Bit Residual Check -> 2^32):
 *   - Outer setup (O(1), 11 free 32-bit words, zero register bindings):
 *     Choose M9, L0 (-> M0), R1, R12 (-> L8 via O3), L4, R0 (-> M5),
 *     M7 (-> R2, R3, R4), R5 (-> M2), M6, M1 (-> L1, L2), R6 (-> M11).
 *   - Inner sweep over R7 (2^32 values, ~35 scalar register-only ops/iter):
 *     R7 -> M4 -> L3 -> L5 -> L6 -> L7 -> M8 -> L9 -> R8(O2) -> R9
 *        -> L10(O1) -> L11 -> R10(O0) -> R11(from R12, M1),
 *     checking only Right step R11 (M8):
 *       rotl(tR6 + f4(R10, R9, tR8) + M8 + KR0, 11) + tR7 == R11.
 *   - Post-hit (O(1)):
 *     Compute L12 from O4 and all 6 unshared message words
 *     M[3], M[10], M[12] (Left-only) and M[14], M[13], M[15] (Right-only).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread ripemd160_n13_compress_solver.c -o ripemd160_n13_compress_solver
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

static const uint32_t RMD160_IV[5] = {
    0x67452301u, 0xEFCDAB89u, 0x98BADCFEu, 0x10325476u, 0xC3D2E1F0u
};

static const uint32_t KR0 = 0x50A28BE6u;
static const unsigned RL[13] = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 };
static const unsigned RR[13] = { 5, 14, 7, 0, 9, 2, 11, 4, 13, 6, 15, 8, 1 };
static const unsigned SL[13] = { 11, 14, 15, 12, 5, 8, 7, 9, 11, 13, 14, 15, 6 };
static const unsigned SR[13] = { 8, 9, 9, 11, 13, 15, 15, 5, 7, 7, 8, 11, 14 };

static inline uint32_t rotl32(uint32_t x, unsigned n) {
    return (x << n) | (x >> (32u - n));
}

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}

static inline uint32_t f4(uint32_t b, uint32_t c, uint32_t d) {
    return b ^ (c | ~d);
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

static void rmd160_n13_compress(const uint32_t H[5], const uint32_t X[16], uint32_t out[5]) {
    uint32_t al = H[0], bl = H[1], cl = H[2], dl = H[3], el = H[4];
    uint32_t ar = H[0], br = H[1], cr = H[2], dr = H[3], er = H[4];
    for (unsigned t = 0; t < 13u; t++) {
        uint32_t tl = rotl32(al + (bl ^ cl ^ dl) + X[RL[t]], SL[t]) + el;
        al = el; el = dl; dl = rotl32(cl, 10); cl = bl; bl = tl;

        uint32_t tr = rotl32(ar + f4(br, cr, dr) + X[RR[t]] + KR0, SR[t]) + er;
        ar = er; er = dr; dr = rotl32(cr, 10); cr = br; br = tr;
    }
    out[0] = H[1] + cl + dr;
    out[1] = H[2] + dl + er;
    out[2] = H[3] + el + ar;
    out[3] = H[4] + al + br;
    out[4] = H[0] + bl + cr;
}

static void words_to_bytes(const uint32_t X[16], uint8_t out[64]) {
    for (int i = 0; i < 16; i++) {
        out[4 * i]     = (uint8_t)(X[i] & 0xFFu);
        out[4 * i + 1] = (uint8_t)((X[i] >> 8) & 0xFFu);
        out[4 * i + 2] = (uint8_t)((X[i] >> 16) & 0xFFu);
        out[4 * i + 3] = (uint8_t)((X[i] >> 24) & 0xFFu);
    }
}

typedef struct {
    uint32_t target[5];
    /* State arrays offset by +5: idx k in -5..12 stored at k+5 in 0..17 */
    uint32_t L[18], tL[18];
    uint32_t R[18], tR[18];
    uint32_t M[16]; /* M0, M1, M2, M5, M6, M7, M9, M11 precomputed */

    /* Hot inner-loop constants */
    uint32_t tR3;
    uint32_t c_r7_sub;    /* tR2 + f4(R6, R5, tR4) + KR0 */
    uint32_t c_l4_base;   /* rotr(L4 - tL0, 5) - tLm1 */
    uint32_t c_l4_xor;    /* L2 ^ tL1 */
    uint32_t c_l5_add;    /* tL0 + M5 */
    uint32_t c_l5_xor;    /* L4 ^ tL2 */
    uint32_t tL1;
    uint32_t c_l6_add;    /* tL1 + M6 */
    uint32_t tL2;
    uint32_t L4;
    uint32_t c_l7_add;    /* tL2 + M7 */
    uint32_t tL4;
    uint32_t c_l8_base;   /* rotr(L8 - tL4, 11) */
    uint32_t c_l9_add;    /* tL4 + M9 */
    uint32_t L8;
    uint32_t tL8;
    uint32_t c_o2;        /* T2 - IV3 */
    uint32_t c_r9_add;    /* tR4 + M6 + KR0 */
    uint32_t tR5;
    uint32_t tR6;
    uint32_t c_o1;        /* T1 - IV2 */
    uint32_t M11;
    uint32_t c_o0;        /* T0 - IV1 */
    uint32_t R12;
    uint32_t c_r12_sub;   /* M1 + KR0 */
    uint32_t c_r11_add;   /* tR6 + KR0 */
} SpaceCtx;

static void build_space(SpaceCtx *c, const uint32_t target[5], uint64_t *rng) {
    for (int i = 0; i < 5; i++) c->target[i] = target[i];
    memset(c->L, 0, sizeof(c->L));
    memset(c->tL, 0, sizeof(c->tL));
    memset(c->R, 0, sizeof(c->R));
    memset(c->tR, 0, sizeof(c->tR));
    memset(c->M, 0, sizeof(c->M));

    /* IV mapping: -5=H0, -4=H4, -3=H3, -2=H2, -1=H1 */
    c->tL[0] = RMD160_IV[0];
    c->tL[1] = RMD160_IV[4];
    c->tL[2] = RMD160_IV[3];
    c->L[3]  = RMD160_IV[2]; c->tL[3] = rotl32(c->L[3], 10);
    c->L[4]  = RMD160_IV[1]; c->tL[4] = rotl32(c->L[4], 10);

    c->tR[0] = RMD160_IV[0];
    c->tR[1] = RMD160_IV[4];
    c->tR[2] = RMD160_IV[3];
    c->R[3]  = RMD160_IV[2]; c->tR[3] = rotl32(c->R[3], 10);
    c->R[4]  = RMD160_IV[1]; c->tR[4] = rotl32(c->R[4], 10);

    /* 11 free outer choices (zero bindings!) */
    c->M[9]   = (uint32_t)splitmix64(rng);
    c->L[5]   = (uint32_t)splitmix64(rng); c->tL[5] = rotl32(c->L[5], 10); /* L0 */
    c->M[0]   = rotr32(c->L[5] - c->tL[1], SL[0]) - c->tL[0] - (c->L[4] ^ c->L[3] ^ c->tL[2]);

    c->R[6]   = (uint32_t)splitmix64(rng); c->tR[6] = rotl32(c->R[6], 10); /* R1 */
    c->R[17]  = (uint32_t)splitmix64(rng); c->tR[17] = rotl32(c->R[17], 10); /* R12 */
    /* O3: T3 = IV4 + tL8 + R12 */
    c->tL[13] = target[3] - RMD160_IV[4] - c->R[17];
    c->L[13]  = rotr32(c->tL[13], 10); /* L8 */

    c->L[9]   = (uint32_t)splitmix64(rng); c->tL[9] = rotl32(c->L[9], 10); /* L4 */
    c->R[5]   = (uint32_t)splitmix64(rng); c->tR[5] = rotl32(c->R[5], 10); /* R0 */
    c->M[5]   = rotr32(c->R[5] - c->tR[1], SR[0]) - c->tR[0] - f4(c->R[4], c->R[3], c->tR[2]) - KR0;

    c->M[7]   = (uint32_t)splitmix64(rng);
    /* R2 (M7) */
    c->R[7]   = rotl32(c->tR[2] + f4(c->R[6], c->R[5], c->tR[4]) + c->M[7] + KR0, SR[2]) + c->tR[3];
    c->tR[7]  = rotl32(c->R[7], 10);
    /* R3 (M0) */
    c->R[8]   = rotl32(c->tR[3] + f4(c->R[7], c->R[6], c->tR[5]) + c->M[0] + KR0, SR[3]) + c->tR[4];
    c->tR[8]  = rotl32(c->R[8], 10);
    /* R4 (M9) */
    c->R[9]   = rotl32(c->tR[4] + f4(c->R[8], c->R[7], c->tR[6]) + c->M[9] + KR0, SR[4]) + c->tR[5];
    c->tR[9]  = rotl32(c->R[9], 10);

    c->R[10]  = (uint32_t)splitmix64(rng); c->tR[10] = rotl32(c->R[10], 10); /* R5 */
    c->M[2]   = rotr32(c->R[10] - c->tR[6], SR[5]) - c->tR[5] - f4(c->R[9], c->R[8], c->tR[7]) - KR0;

    c->M[6]   = (uint32_t)splitmix64(rng);
    c->M[1]   = (uint32_t)splitmix64(rng);
    /* L1 (M1) */
    c->L[6]   = rotl32(c->tL[1] + (c->L[5] ^ c->L[4] ^ c->tL[3]) + c->M[1], SL[1]) + c->tL[2];
    c->tL[6]  = rotl32(c->L[6], 10);
    /* L2 (M2) */
    c->L[7]   = rotl32(c->tL[2] + (c->L[6] ^ c->L[5] ^ c->tL[4]) + c->M[2], SL[2]) + c->tL[3];
    c->tL[7]  = rotl32(c->L[7], 10);

    c->R[11]  = (uint32_t)splitmix64(rng); c->tR[11] = rotl32(c->R[11], 10); /* R6 */
    c->M[11]  = rotr32(c->R[11] - c->tR[7], SR[6]) - c->tR[6] - f4(c->R[10], c->R[9], c->tR[8]) - KR0;

    /* Precompute hot constants */
    c->tR3       = c->tR[8];
    c->c_r7_sub  = c->tR[7] + f4(c->R[11], c->R[10], c->tR[9]) + KR0;
    c->c_l4_base = rotr32(c->L[9] - c->tL[5], SL[4]) - c->tL[4];
    c->c_l4_xor  = c->L[7] ^ c->tL[6];
    c->c_l5_add  = c->tL[5] + c->M[5];
    c->c_l5_xor  = c->L[9] ^ c->tL[7];
    c->tL1       = c->tL[6];
    c->c_l6_add  = c->tL[6] + c->M[6];
    c->tL2       = c->tL[7];
    c->L4        = c->L[9];
    c->c_l7_add  = c->tL[7] + c->M[7];
    c->tL4       = c->tL[9];
    c->c_l8_base = rotr32(c->L[13] - c->tL[9], SL[8]);
    c->c_l9_add  = c->tL[9] + c->M[9];
    c->L8        = c->L[13];
    c->tL8       = c->tL[13];
    c->c_o2      = target[2] - RMD160_IV[3];
    c->c_r9_add  = c->tR[9] + c->M[6] + KR0;
    c->tR5       = c->tR[10];
    c->tR6       = c->tR[11];
    c->c_o1      = target[1] - RMD160_IV[2];
    c->M11       = c->M[11];
    c->c_o0      = target[0] - RMD160_IV[1];
    c->R12       = c->R[17];
    c->c_r12_sub = c->M[1] + KR0;
    c->c_r11_add = c->tR[11] + KR0;
}

static bool reconstruct_and_verify(const SpaceCtx *c, uint32_t R7, uint32_t out_M[16]) {
    uint32_t L[18], tL[18], R[18], tR[18];
    memcpy(L, c->L, sizeof(L));
    memcpy(tL, c->tL, sizeof(tL));
    memcpy(R, c->R, sizeof(R));
    memcpy(tR, c->tR, sizeof(tR));
    for (int i = 0; i < 16; i++) out_M[i] = c->M[i];

    R[12] = R7; tR[12] = rotl32(R7, 10);
    out_M[4] = rotr32(R7 - c->tR3, 5) - c->c_r7_sub;

    L[8]  = (c->c_l4_base - out_M[4]) ^ c->c_l4_xor; tL[8] = rotl32(L[8], 10);
    L[10] = rotl32(c->c_l5_add + (c->c_l5_xor ^ L[8]), 8) + c->tL1; tL[10] = rotl32(L[10], 10);
    L[11] = rotl32(c->c_l6_add + (L[10] ^ c->L4 ^ tL[8]), 7) + c->tL2; tL[11] = rotl32(L[11], 10);
    L[12] = rotl32(c->c_l7_add + (L[11] ^ L[10] ^ c->tL4), 9) + tL[8]; tL[12] = rotl32(L[12], 10);
    out_M[8] = c->c_l8_base - tL[8] - (L[12] ^ L[11] ^ tL[10]);

    L[14] = rotl32(c->c_l9_add + (c->L8 ^ L[12] ^ tL[11]), 13) + tL[10]; tL[14] = rotl32(L[14], 10);
    tR[13] = c->c_o2 - tL[14]; R[13] = rotr32(tR[13], 10);

    R[14] = rotl32(c->c_r9_add + f4(R[13], R7, c->tR6), 7) + c->tR5; tR[14] = rotl32(R[14], 10);
    tL[15] = c->c_o1 - tR[14]; L[15] = rotr32(tL[15], 10);

    L[16] = rotl32(tL[11] + (L[15] ^ L[14] ^ c->tL8) + c->M11, 15) + tL[12]; tL[16] = rotl32(L[16], 10);
    tR[15] = c->c_o0 - L[16]; R[15] = rotr32(tR[15], 10);

    R[16] = (rotr32(c->R12 - tR[13], 14) - tR[12] - c->c_r12_sub) ^ (R[15] | ~tR[14]);
    tR[16] = rotl32(R[16], 10);

    /* O4: T4 = IV0 + L12 + R11 */
    L[17] = c->target[4] - RMD160_IV[0] - R[16];
    tL[17] = rotl32(L[17], 10);

    /* 3 Left-only words: M3 (L3), M10 (L10), M12 (L12) */
    const unsigned l_only[3] = { 3, 10, 12 };
    for (int i = 0; i < 3; i++) {
        unsigned t = l_only[i];
        unsigned k = t + 5u;
        out_M[RL[t]] = rotr32(L[k] - tL[k - 4u], SL[t]) - tL[k - 5u]
                       - (L[k - 1u] ^ L[k - 2u] ^ tL[k - 3u]);
    }
    /* 3 Right-only words: M14 (R1), M13 (R8), M15 (R10) */
    const unsigned r_only[3] = { 1, 8, 10 };
    for (int i = 0; i < 3; i++) {
        unsigned t = r_only[i];
        unsigned k = t + 5u;
        out_M[RR[t]] = rotr32(R[k] - tR[k - 4u], SR[t]) - tR[k - 5u]
                       - f4(R[k - 1u], R[k - 2u], tR[k - 3u]) - KR0;
    }

    uint32_t chk[5];
    rmd160_n13_compress(RMD160_IV, out_M, chk);
    for (int i = 0; i < 5; i++) {
        if (chk[i] != c->target[i]) return false;
    }
    return true;
}

typedef struct {
    const SpaceCtx *ctx;
    uint32_t start, end;
    _Atomic bool *found;
    _Atomic uint64_t *iters;
    uint32_t hit_R7;
    bool hit_local;
} WorkerArg;

static void *worker_fn(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    const SpaceCtx *c = wa->ctx;

    const uint32_t tR3       = c->tR3;
    const uint32_t c_r7_sub  = c->c_r7_sub;
    const uint32_t c_l4_base = c->c_l4_base;
    const uint32_t c_l4_xor  = c->c_l4_xor;
    const uint32_t c_l5_add  = c->c_l5_add;
    const uint32_t c_l5_xor  = c->c_l5_xor;
    const uint32_t tL1       = c->tL1;
    const uint32_t c_l6_add  = c->c_l6_add;
    const uint32_t tL2       = c->tL2;
    const uint32_t L4        = c->L4;
    const uint32_t c_l7_add  = c->c_l7_add;
    const uint32_t tL4       = c->tL4;
    const uint32_t c_l8_base = c->c_l8_base;
    const uint32_t c_l9_add  = c->c_l9_add;
    const uint32_t L8        = c->L8;
    const uint32_t tL8       = c->tL8;
    const uint32_t c_o2      = c->c_o2;
    const uint32_t c_r9_add  = c->c_r9_add;
    const uint32_t tR5       = c->tR5;
    const uint32_t ntR6      = ~c->tR6;
    const uint32_t c_o1      = c->c_o1;
    const uint32_t M11       = c->M11;
    const uint32_t c_o0      = c->c_o0;
    const uint32_t R12       = c->R12;
    const uint32_t c_r12_sub = c->c_r12_sub;
    const uint32_t c_r11_add = c->c_r11_add;

    uint64_t local_cnt = 0;
    const uint32_t chunk = 1u << 16;

    for (uint32_t base_i = wa->start; base_i < wa->end; ) {
        if (atomic_load_explicit(wa->found, memory_order_relaxed)) break;
        uint32_t rem = wa->end - base_i;
        uint32_t lim = base_i + (rem < chunk ? rem : chunk);

        for (uint32_t R7 = base_i; R7 < lim; R7++) {
            const uint32_t tR7 = rotl32(R7, 10);
            const uint32_t M4  = rotr32(R7 - tR3, 5) - c_r7_sub;

            const uint32_t L3  = (c_l4_base - M4) ^ c_l4_xor;
            const uint32_t tL3 = rotl32(L3, 10);
            const uint32_t L5  = rotl32(c_l5_add + (c_l5_xor ^ L3), 8) + tL1;
            const uint32_t tL5 = rotl32(L5, 10);
            const uint32_t L6  = rotl32(c_l6_add + (L5 ^ L4 ^ tL3), 7) + tL2;
            const uint32_t tL6 = rotl32(L6, 10);
            const uint32_t L7  = rotl32(c_l7_add + (L6 ^ L5 ^ tL4), 9) + tL3;
            const uint32_t tL7 = rotl32(L7, 10);

            const uint32_t M8  = c_l8_base - tL3 - (L7 ^ L6 ^ tL5);
            const uint32_t L9  = rotl32(c_l9_add + (L8 ^ L7 ^ tL6), 13) + tL5;
            const uint32_t tL9 = rotl32(L9, 10);

            const uint32_t tR8 = c_o2 - tL9;
            const uint32_t R8  = rotr32(tR8, 10);

            const uint32_t R9  = rotl32(c_r9_add + (R8 ^ (R7 | ntR6)), 7) + tR5;
            const uint32_t tR9 = rotl32(R9, 10);

            const uint32_t tL10 = c_o1 - tR9;
            const uint32_t L10  = rotr32(tL10, 10);

            const uint32_t L11 = rotl32(tL6 + (L10 ^ L9 ^ tL8) + M11, 15) + tL7;

            const uint32_t tR10 = c_o0 - L11;
            const uint32_t R10  = rotr32(tR10, 10);

            const uint32_t R11_a = (rotr32(R12 - tR8, 14) - tR7 - c_r12_sub) ^ (R10 | ~tR9);
            const uint32_t R11_b = rotl32(c_r11_add + (R10 ^ (R9 | ~tR8)) + M8, 11) + tR7;

            if (__builtin_expect(R11_a == R11_b, 0)) {
                wa->hit_R7 = R7;
                wa->hit_local = true;
                atomic_store_explicit(wa->found, true, memory_order_relaxed);
                local_cnt += (uint64_t)(R7 - base_i) + 1u;
                atomic_fetch_add_explicit(wa->iters, local_cnt, memory_order_relaxed);
                return NULL;
            }
        }
        local_cnt += (uint64_t)(lim - base_i);
        if (lim == 0u) break;
        base_i = lim;
    }

    atomic_fetch_add_explicit(wa->iters, local_cnt, memory_order_relaxed);
    return NULL;
}

static bool solve_target(const uint32_t target[5], int nthreads, uint64_t seed,
                         uint32_t out_M[16], uint64_t *out_iters, int *out_sp) {
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 3) nthreads = 3;
    uint64_t rng = seed ^ ((uint64_t)target[0] << 32) ^ target[4] ^ 0x16013A5A9E3779B9ULL;
    _Atomic uint64_t total_iters = 0;

    for (int sp = 0; sp < 10000; sp++) {
        SpaceCtx ctx;
        build_space(&ctx, target, &rng);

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
            args[t].iters = &total_iters;
            args[t].hit_R7 = 0;
            args[t].hit_local = false;
            pthread_create(&th[t], NULL, worker_fn, &args[t]);
        }
        for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);

        for (int t = 0; t < nthreads; t++) {
            if (args[t].hit_local) {
                if (reconstruct_and_verify(&ctx, args[t].hit_R7, out_M)) {
                    *out_iters = atomic_load(&total_iters);
                    *out_sp = sp + 1;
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
    uint32_t target[5] = { 0, 0, 0, 0, 0 };
    uint32_t M[16];
    uint64_t iters = 0;
    int sp = 0;

    double t0 = now_sec();
    if (!solve_target(target, nthreads, 0x13131313ABCDEF01ULL, M, &iters, &sp)) {
        fprintf(stderr, "SELF-TEST FAIL\n");
        return 1;
    }
    double dt = now_sec() - t0;

    uint32_t chk[5];
    rmd160_n13_compress(RMD160_IV, M, chk);
    for (int i = 0; i < 5; i++) {
        if (chk[i] != target[i]) {
            fprintf(stderr, "SELF-TEST FAIL: digest mismatch\n");
            return 1;
        }
    }
    uint8_t blk[64];
    words_to_bytes(M, blk);
    printf("SELF-TEST PASS (RIPEMD-160 N=13 compress 64B, zero target): time=%.3fs spaces=%d iters=%" PRIu64 " rate=%.1fM/s\n",
           dt, sp, iters, (double)iters / (dt * 1e6));
    printf("MESSAGE_HEX=");
    print_hex(blk, 64);
    printf("\n");
    return 0;
}

int main(int argc, char **argv) {
    const char *target_hex = NULL;
    int nthreads = 3;
    uint64_t seed = 0x2026121900000160ULL;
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
            return 1;
        }
    }

    if (self_test) return run_self_test(nthreads);
    if (!target_hex) {
        fprintf(stderr, "Error: provide --target <40-hex> or --self-test\n");
        return 1;
    }

    uint32_t target[5];
    if (!parse_hex_target(target_hex, target)) {
        fprintf(stderr, "Error: invalid 40-hex target\n");
        return 1;
    }

    uint32_t M[16];
    uint64_t iters = 0;
    int sp = 0;
    double t0 = now_sec();
    if (!solve_target(target, nthreads, seed, M, &iters, &sp)) {
        fprintf(stderr, "FAIL: no solution found\n");
        return 1;
    }
    double dt = now_sec() - t0;

    uint8_t blk[64];
    words_to_bytes(M, blk);
    printf("SOLVED RIPEMD-160 N=13 compress 64B: time=%.3fs spaces=%d iters=%" PRIu64 " rate=%.1fM/s\n",
           dt, sp, iters, (double)iters / (dt * 1e6));
    printf("TARGET_HEX=%s\n", target_hex);
    printf("MESSAGE_HEX=");
    print_hex(blk, 64);
    printf("\n");
    return 0;
}
