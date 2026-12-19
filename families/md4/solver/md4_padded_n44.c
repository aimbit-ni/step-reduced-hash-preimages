/*
 * md4_padded_n44.c
 *
 * Standalone C11 + ARM64 NEON solver for 119-byte (2-block) RFC 1320 padded
 * step-reduced MD4 full-hash preimages up to N = 44 steps (91.67% of full MD4!).
 *
 * Algebraic construction (G44W-PAD, +4 steps over N = 40):
 *   Phase 1 (Block 2, M2, FreeCV):
 *     11 Round-1 bindings:
 *       Q0=~0, Q1=0, Q2=0, Q4=0, Q5=~0, Q6=~0, Q8=0, Q9=~0, Q10=~0, Q12=0,
 *       Q13 = ROTL(0x7FFFFFFF, 7) = 0xFFFFFFBF  (~Q13 = 0x00000040, single bit 6!)
 *       Q14 = ROTL(951, 11)                     (exact whenever (Q11 & 0x40) == 0!)
 *     This fixes 10 message words identically:
 *       W4=1, W5=~0, W6=~0, W8=1, W9=1, W10=0, W12=1,
 *       W13 = 0x80000001  (exact RFC 1320 0x80 byte at M2[55]!),
 *       W14 = 952         (exact 119*8 bit length!),
 *       W15 = 0.
 *     Fixing (w0, w1, w2) parameterizes CV1(b0) = (a0, b0, c0, d0) by 1 word b0:
 *       d0 = -w1 - b0,  c0 = -w2 - b0,  a0 = ~0 - w0 - F(b0, c0, d0).
 *     The forward chain Q15 -> Q16..Q27_fwd (steps 16..27, 2^31 valid Q15 with
 *     Q11[6]=0) and backward chain b0 -> Q43..Q28 -> Q27_bwd (steps N-1..31,
 *     2^32 values of b0) decouple completely at Q27!
 *     Bucketed L2-resident Meet-in-the-Middle joins Q27_fwd == Q27_bwd (~2^31
 *     exact matches per (w0,w1,w2) round), reconstructs W11, W7, W3 from steps
 *     30, 29, 28, and checks the single 32-bit closing equation Q3->Q7->Q11.
 *
 *   Phase 2 (Block 1, M1, IV -> CV1):
 *     Standard G44W (11 Round-1 bindings, 2^32.0 4-lane NEON sweep, ~2 s on M1 Max)
 *     solves MD4_N_rolling(IV, M1) == CV1 for the recovered CV1.
 *
 * Build (Apple Silicon / ARM64):
 *   cc -std=c11 -O3 -mcpu=native -Wall -Wextra -Werror md4_padded_n44.c -lpthread -o md4_padded_n44
 * Build (portable x86-64 / scalar):
 *   cc -std=c11 -O3 -Wall -Wextra -Werror md4_padded_n44.c -lpthread -o md4_padded_n44
 *
 * Usage:
 *   ./md4_padded_n44 <steps:40..44> <target_32hex> [threads=8] [nslice_bits=3] [max_rounds=16]
 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <pthread.h>
#include <stdatomic.h>

#if defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
#define USE_NEON 1
#else
#define USE_NEON 0
#endif

static inline uint32_t rotl32(uint32_t x, int s) { return (x << s) | (x >> (32 - s)); }
static inline uint32_t rotr32(uint32_t x, int s) { return (x >> s) | (x << (32 - s)); }
static inline uint32_t F_fn(uint32_t x, uint32_t y, uint32_t z) { return (x & y) | ((~x) & z); }
static inline uint32_t MAJ_fn(uint32_t x, uint32_t y, uint32_t z) { return (x & y) | (x & z) | (y & z); }
static inline uint32_t H_fn(uint32_t x, uint32_t y, uint32_t z) { return x ^ y ^ z; }

#if USE_NEON
#define vrotl32(x, s) vsriq_n_u32(vshlq_n_u32((x), (s)), (x), 32 - (s))
#define vrotr32(x, s) vsliq_n_u32(vshrq_n_u32((x), (s)), (x), 32 - (s))
static inline uint32x4_t vF(uint32x4_t x, uint32x4_t y, uint32x4_t z) {
    return vbslq_u32(x, y, z);
}
static inline uint32x4_t vMAJ(uint32x4_t x, uint32x4_t y, uint32x4_t z) {
    return vorrq_u32(vandq_u32(x, y), vandq_u32(vorrq_u32(x, y), z));
}
static inline uint32x4_t vH(uint32x4_t x, uint32x4_t y, uint32x4_t z) {
    return veorq_u32(veorq_u32(x, y), z);
}
#endif

static const uint32_t MD4_IV[4] = {0x67452301u, 0xefcdab89u, 0x98badcfeu, 0x10325476u};
static const uint32_t K2 = 0x5A827999u;
static const uint32_t K3 = 0x6ED9EBA1u;
static const int MD4_S[48] = {
    3,7,11,19, 3,7,11,19, 3,7,11,19, 3,7,11,19,
    3,5,9,13,  3,5,9,13,  3,5,9,13,  3,5,9,13,
    3,9,11,15, 3,9,11,15, 3,9,11,15, 3,9,11,15
};
static const int MD4_G[48] = {
    0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,
    0,4,8,12,1,5,9,13,2,6,10,14,3,7,11,15,
    0,8,4,12,2,10,6,14,1,9,5,13,3,11,7,15
};

static double now_sec(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void md4_compress_rolling_ref(const uint32_t W[16], int steps, const uint32_t cv[4], uint32_t out[4]) {
    uint32_t a = cv[0], b = cv[1], c = cv[2], d = cv[3];
    for (int i = 0; i < steps; i++) {
        uint32_t f, k;
        if (i < 16) { f = F_fn(b, c, d); k = 0; }
        else if (i < 32) { f = MAJ_fn(b, c, d); k = K2; }
        else { f = H_fn(b, c, d); k = K3; }
        uint32_t t = rotl32(a + f + W[MD4_G[i]] + k, MD4_S[i]);
        a = d; d = c; c = b; b = t;
    }
    out[0] = a + cv[0]; out[1] = b + cv[1]; out[2] = c + cv[2]; out[3] = d + cv[3];
}

/* ============================================================================
 * PHASE 1: G44W-PAD Bucketed L2-Resident MITM for Block 2 (M2) + Free CV1
 * ============================================================================ */
#define Q13_PAD  0xFFFFFFBFu
#define Q14_PAD  ((951u << 11) | (951u >> 21))   /* rotl32(951, 11) = 0x001db800 */
#define C14_13   (Q14_PAD & Q13_PAD)
#define W13_PAD  0x80000001u
#define W14_PAD  952u
#define NBUCK    256      /* mini-buckets per slice (L2-resident!) */
#define MAX_THR  16

typedef struct { uint32_t q27, val; } pair_t;

typedef struct {
    int nsteps, nthreads, slice_bits, slice_id;
    uint32_t w0, w1, w2;
    uint32_t target[4];
    /* Global per-bucket buffers for Q15 and b0 */
    pair_t *q15_buf[NBUCK];
    size_t  q15_cnt[NBUCK], q15_cap[NBUCK];
    pair_t *b0_buf[NBUCK];
    size_t  b0_cnt[NBUCK], b0_cap[NBUCK];
    /* Thread-local staging counts */
    pair_t *q15_thr[MAX_THR][NBUCK];
    size_t  q15_tcnt[MAX_THR][NBUCK], q15_tcap[MAX_THR][NBUCK];
    pair_t *b0_thr[MAX_THR][NBUCK];
    size_t  b0_tcnt[MAX_THR][NBUCK], b0_tcap[MAX_THR][NBUCK];
    /* Result */
    atomic_int found;
    atomic_uint_fast64_t total_matches;
    uint32_t sol_cv1[4], sol_W2[16];
} mitm_ctx_t;

typedef struct { mitm_ctx_t *C; int tid; } mitm_arg_t;

static inline void push_pair(pair_t **arr, size_t *cnt, size_t *cap, uint32_t q27, uint32_t val) {
    if (*cnt == *cap) {
        size_t nc = (*cap == 0) ? 65536 : (*cap * 2);
        pair_t *p = (pair_t *)realloc(*arr, nc * sizeof(pair_t));
        if (!p) { fprintf(stderr, "OOM\n"); exit(1); }
        *arr = p; *cap = nc;
    }
    (*arr)[(*cnt)++] = (pair_t){ q27, val };
}

/* Forward Q15 -> Q27_fwd (steps 16..27) */
static inline uint32_t fwd_q15_scalar(uint32_t q15, uint32_t w0, uint32_t w1, uint32_t w2,
                                      uint32_t *q24_o, uint32_t *q25_o, uint32_t *q26_o) {
    uint32_t q12 = 0u, q13 = Q13_PAD, q14 = Q14_PAD;
    uint32_t q16 = rotl32(q12 + MAJ_fn(q15, q14, q13) + w0 + K2, 3);
    uint32_t q17 = rotl32(q13 + MAJ_fn(q16, q15, q14) + 1u + K2, 5);
    uint32_t q18 = rotl32(q14 + MAJ_fn(q17, q16, q15) + 1u + K2, 9);
    uint32_t q19 = rotl32(q15 + MAJ_fn(q18, q17, q16) + 1u + K2, 13);
    uint32_t q20 = rotl32(q16 + MAJ_fn(q19, q18, q17) + w1 + K2, 3);
    uint32_t q21 = rotl32(q17 + MAJ_fn(q20, q19, q18) + 0xFFFFFFFFu + K2, 5);
    uint32_t q22 = rotl32(q18 + MAJ_fn(q21, q20, q19) + 1u + K2, 9);
    uint32_t q23 = rotl32(q19 + MAJ_fn(q22, q21, q20) + W13_PAD + K2, 13);
    uint32_t q24 = rotl32(q20 + MAJ_fn(q23, q22, q21) + w2 + K2, 3);
    uint32_t q25 = rotl32(q21 + MAJ_fn(q24, q23, q22) + 0xFFFFFFFFu + K2, 5);
    uint32_t q26 = rotl32(q22 + MAJ_fn(q25, q24, q23) + 0u + K2, 9);
    uint32_t q27 = rotl32(q23 + MAJ_fn(q26, q25, q24) + W14_PAD + K2, 13);
    if (q24_o) *q24_o = q24;
    if (q25_o) *q25_o = q25;
    if (q26_o) *q26_o = q26;
    return q27;
}

/* Backward b0 -> Q27_bwd (steps nsteps-1..31) */
static inline uint32_t bwd_b0_scalar(uint32_t b0, int nsteps, uint32_t w0, uint32_t w1, uint32_t w2,
                                     const uint32_t target[4],
                                     uint32_t *q28_o, uint32_t *q29_o, uint32_t *q30_o) {
    uint32_t d0 = (uint32_t)(0u - w1 - b0);
    uint32_t c0 = (uint32_t)(0u - w2 - b0);
    uint32_t a0 = (uint32_t)(0xFFFFFFFFu - w0 - F_fn(b0, c0, d0));
    /* rolling state after nsteps: (Q[n-4], Q[n-1], Q[n-2], Q[n-3]) = target - cv1 */
    uint32_t Q[44];
    Q[nsteps - 4] = target[0] - a0;
    Q[nsteps - 1] = target[1] - b0;
    Q[nsteps - 2] = target[2] - c0;
    Q[nsteps - 3] = target[3] - d0;
    const uint32_t W3[12] = { w0, 1u, 1u, 1u, w2, 0u, 0xFFFFFFFFu, W14_PAD, w1, 1u, 0xFFFFFFFFu, W13_PAD };
    for (int i = nsteps - 1; i >= 32; i--) {
        Q[i - 4] = rotr32(Q[i], MD4_S[i]) - H_fn(Q[i - 1], Q[i - 2], Q[i - 3]) - W3[i - 32] - K3;
    }
    uint32_t q27 = rotr32(Q[31], 13) - MAJ_fn(Q[30], Q[29], Q[28]) - K2;
    if (q28_o) *q28_o = Q[28];
    if (q29_o) *q29_o = Q[29];
    if (q30_o) *q30_o = Q[30];
    return q27;
}

static void *pass_q15_worker(void *arg) {
    mitm_arg_t *A = (mitm_arg_t *)arg;
    mitm_ctx_t *C = A->C;
    int tid = A->tid;
    int sshift = 32 - C->slice_bits;
    int bshift = sshift - 8;
    uint32_t want = (uint32_t)C->slice_id;
    /* Enumerate q11 with bit 6 == 0: 2^31 values = 2^30 pairs of (lo6, hi25)
     * Easier: iterate idx in [0, 2^31), q11 = ((idx & ~0x3Fu) << 1) | (idx & 0x3Fu);
     * q15 = rotl32(q11 + C14_13, 19). */
    uint64_t total = 1ULL << 31;
    uint64_t lo = (total * (uint64_t)tid) / (uint64_t)C->nthreads;
    uint64_t hi = (total * (uint64_t)(tid + 1)) / (uint64_t)C->nthreads;

#if USE_NEON
    uint32x4_t vq12 = vdupq_n_u32(0u);
    uint32x4_t vq13 = vdupq_n_u32(Q13_PAD);
    uint32x4_t vq14 = vdupq_n_u32(Q14_PAD);
    uint32x4_t vc16 = vdupq_n_u32(C->w0 + K2);
    uint32x4_t vc17 = vdupq_n_u32(Q13_PAD + 1u + K2);
    uint32x4_t vc18 = vdupq_n_u32(Q14_PAD + 1u + K2);
    uint32x4_t vc19 = vdupq_n_u32(1u + K2);
    uint32x4_t vc20 = vdupq_n_u32(C->w1 + K2);
    uint32x4_t vc21 = vdupq_n_u32(0xFFFFFFFFu + K2);
    uint32x4_t vc22 = vdupq_n_u32(1u + K2);
    uint32x4_t vc23 = vdupq_n_u32(W13_PAD + K2);
    uint32x4_t vc24 = vdupq_n_u32(C->w2 + K2);
    uint32x4_t vc25 = vdupq_n_u32(0xFFFFFFFFu + K2);
    uint32x4_t vc26 = vdupq_n_u32(0u + K2);
    uint32x4_t vc27 = vdupq_n_u32(W14_PAD + K2);
    uint32x4_t vc1413 = vdupq_n_u32(C14_13);
    const uint32_t lane_add[4] = {0, 1, 2, 3};
    uint32x4_t vla = vld1q_u32(lane_add);
    uint32x4_t vmask_lo = vdupq_n_u32(0x3Fu);
    uint32x4_t vmask_hi = vdupq_n_u32(~0x3Fu);

    uint64_t idx = lo;
    for (; idx + 4 <= hi; idx += 4) {
        uint32x4_t vi = vaddq_u32(vdupq_n_u32((uint32_t)idx), vla);
        uint32x4_t vq11 = vorrq_u32(vshlq_n_u32(vandq_u32(vi, vmask_hi), 1), vandq_u32(vi, vmask_lo));
        uint32x4_t vq15 = vrotl32(vaddq_u32(vq11, vc1413), 19);

        uint32x4_t vq16 = vrotl32(vaddq_u32(vaddq_u32(vq12, vMAJ(vq15, vq14, vq13)), vc16), 3);
        uint32x4_t vq17 = vrotl32(vaddq_u32(vMAJ(vq16, vq15, vq14), vc17), 5);
        uint32x4_t vq18 = vrotl32(vaddq_u32(vMAJ(vq17, vq16, vq15), vc18), 9);
        uint32x4_t vq19 = vrotl32(vaddq_u32(vaddq_u32(vq15, vMAJ(vq18, vq17, vq16)), vc19), 13);
        uint32x4_t vq20 = vrotl32(vaddq_u32(vaddq_u32(vq16, vMAJ(vq19, vq18, vq17)), vc20), 3);
        uint32x4_t vq21 = vrotl32(vaddq_u32(vaddq_u32(vq17, vMAJ(vq20, vq19, vq18)), vc21), 5);
        uint32x4_t vq22 = vrotl32(vaddq_u32(vaddq_u32(vq18, vMAJ(vq21, vq20, vq19)), vc22), 9);
        uint32x4_t vq23 = vrotl32(vaddq_u32(vaddq_u32(vq19, vMAJ(vq22, vq21, vq20)), vc23), 13);
        uint32x4_t vq24 = vrotl32(vaddq_u32(vaddq_u32(vq20, vMAJ(vq23, vq22, vq21)), vc24), 3);
        uint32x4_t vq25 = vrotl32(vaddq_u32(vaddq_u32(vq21, vMAJ(vq24, vq23, vq22)), vc25), 5);
        uint32x4_t vq26 = vrotl32(vaddq_u32(vaddq_u32(vq22, vMAJ(vq25, vq24, vq23)), vc26), 9);
        uint32x4_t vq27 = vrotl32(vaddq_u32(vaddq_u32(vq23, vMAJ(vq26, vq25, vq24)), vc27), 13);

        uint32_t r27[4], r15[4];
        vst1q_u32(r27, vq27); vst1q_u32(r15, vq15);
        for (int k = 0; k < 4; k++) {
            if ((r27[k] >> sshift) == want) {
                int bk = (int)((r27[k] >> bshift) & 0xFFu);
                push_pair(&C->q15_thr[tid][bk], &C->q15_tcnt[tid][bk], &C->q15_tcap[tid][bk], r27[k], r15[k]);
            }
        }
    }
    for (; idx < hi; idx++) {
        uint32_t q11 = (uint32_t)(((idx & ~0x3FULL) << 1) | (idx & 0x3FULL));
        uint32_t q15 = rotl32(q11 + C14_13, 19);
        uint32_t q27 = fwd_q15_scalar(q15, C->w0, C->w1, C->w2, NULL, NULL, NULL);
        if ((q27 >> sshift) == want) {
            int bk = (int)((q27 >> bshift) & 0xFFu);
            push_pair(&C->q15_thr[tid][bk], &C->q15_tcnt[tid][bk], &C->q15_tcap[tid][bk], q27, q15);
        }
    }
#else
    for (uint64_t idx = lo; idx < hi; idx++) {
        uint32_t q11 = (uint32_t)(((idx & ~0x3FULL) << 1) | (idx & 0x3FULL));
        uint32_t q15 = rotl32(q11 + C14_13, 19);
        uint32_t q27 = fwd_q15_scalar(q15, C->w0, C->w1, C->w2, NULL, NULL, NULL);
        if ((q27 >> sshift) == want) {
            int bk = (int)((q27 >> bshift) & 0xFFu);
            push_pair(&C->q15_thr[tid][bk], &C->q15_tcnt[tid][bk], &C->q15_tcap[tid][bk], q27, q15);
        }
    }
#endif
    return NULL;
}

static void *pass_b0_worker(void *arg) {
    mitm_arg_t *A = (mitm_arg_t *)arg;
    mitm_ctx_t *C = A->C;
    int tid = A->tid;
    int sshift = 32 - C->slice_bits;
    int bshift = sshift - 8;
    uint32_t want = (uint32_t)C->slice_id;
    uint64_t total = 1ULL << 32;
    uint64_t lo = (total * (uint64_t)tid) / (uint64_t)C->nthreads;
    uint64_t hi = (total * (uint64_t)(tid + 1)) / (uint64_t)C->nthreads;

#if USE_NEON
    const uint32_t W3[12] = { C->w0, 1u, 1u, 1u, C->w2, 0u, 0xFFFFFFFFu, W14_PAD, C->w1, 1u, 0xFFFFFFFFu, W13_PAD };
    uint32x4_t vW3K[12];
    for (int i = 0; i < 12; i++) vW3K[i] = vdupq_n_u32(W3[i] + K3);
    uint32x4_t vK2 = vdupq_n_u32(K2);
    uint32x4_t vw0m = vdupq_n_u32(0xFFFFFFFFu - C->w0);
    uint32x4_t vnw1 = vdupq_n_u32(0u - C->w1);
    uint32x4_t vnw2 = vdupq_n_u32(0u - C->w2);
    uint32x4_t vt0 = vdupq_n_u32(C->target[0]), vt1 = vdupq_n_u32(C->target[1]);
    uint32x4_t vt2 = vdupq_n_u32(C->target[2]), vt3 = vdupq_n_u32(C->target[3]);
    const uint32_t lane_add[4] = {0, 1, 2, 3};
    uint32x4_t vla = vld1q_u32(lane_add);

    uint64_t idx = lo;
    for (; idx + 4 <= hi; idx += 4) {
        uint32x4_t vb0 = vaddq_u32(vdupq_n_u32((uint32_t)idx), vla);
        uint32x4_t vd0 = vsubq_u32(vnw1, vb0);
        uint32x4_t vc0 = vsubq_u32(vnw2, vb0);
        uint32x4_t va0 = vsubq_u32(vw0m, vF(vb0, vc0, vd0));

        uint32x4_t Q[44];
        int n = C->nsteps;
        Q[n - 4] = vsubq_u32(vt0, va0);
        Q[n - 1] = vsubq_u32(vt1, vb0);
        Q[n - 2] = vsubq_u32(vt2, vc0);
        Q[n - 3] = vsubq_u32(vt3, vd0);
        for (int i = n - 1; i >= 32; i--) {
            uint32x4_t r;
            switch (MD4_S[i]) {
                case 3:  r = vrotr32(Q[i], 3);  break;
                case 9:  r = vrotr32(Q[i], 9);  break;
                case 11: r = vrotr32(Q[i], 11); break;
                default: r = vrotr32(Q[i], 15); break;
            }
            Q[i - 4] = vsubq_u32(vsubq_u32(r, vH(Q[i - 1], Q[i - 2], Q[i - 3])), vW3K[i - 32]);
        }
        uint32x4_t vq27 = vsubq_u32(vsubq_u32(vrotr32(Q[31], 13), vMAJ(Q[30], Q[29], Q[28])), vK2);
        uint32_t r27[4], rb0[4];
        vst1q_u32(r27, vq27); vst1q_u32(rb0, vb0);
        for (int k = 0; k < 4; k++) {
            if ((r27[k] >> sshift) == want) {
                int bk = (int)((r27[k] >> bshift) & 0xFFu);
                push_pair(&C->b0_thr[tid][bk], &C->b0_tcnt[tid][bk], &C->b0_tcap[tid][bk], r27[k], rb0[k]);
            }
        }
    }
    for (; idx < hi; idx++) {
        uint32_t b0 = (uint32_t)idx;
        uint32_t q27 = bwd_b0_scalar(b0, C->nsteps, C->w0, C->w1, C->w2, C->target, NULL, NULL, NULL);
        if ((q27 >> sshift) == want) {
            int bk = (int)((q27 >> bshift) & 0xFFu);
            push_pair(&C->b0_thr[tid][bk], &C->b0_tcnt[tid][bk], &C->b0_tcap[tid][bk], q27, b0);
        }
    }
#else
    for (uint64_t idx = lo; idx < hi; idx++) {
        uint32_t b0 = (uint32_t)idx;
        uint32_t q27 = bwd_b0_scalar(b0, C->nsteps, C->w0, C->w1, C->w2, C->target, NULL, NULL, NULL);
        if ((q27 >> sshift) == want) {
            int bk = (int)((q27 >> bshift) & 0xFFu);
            push_pair(&C->b0_thr[tid][bk], &C->b0_tcnt[tid][bk], &C->b0_tcap[tid][bk], q27, b0);
        }
    }
#endif
    return NULL;
}

static void *join_worker(void *arg) {
    mitm_arg_t *A = (mitm_arg_t *)arg;
    mitm_ctx_t *C = A->C;
    int tid = A->tid;
    uint64_t local_matches = 0;

    /* Per-thread reusable open-addressed hash table (size = 2^(29 - slice_bits - 8 + 1) = 2^(22 - slice_bits)) */
    /* For slice_bits=3: ~1M q15 entries/bucket -> 2^21 slots = 16 MB; for slice_bits=4: ~524k -> 2^20 slots = 8 MB */
    size_t tbits = (size_t)(24 - C->slice_bits);
    if (tbits < 18) tbits = 18;
    size_t tsize = 1ULL << tbits;
    uint32_t tmask = (uint32_t)(tsize - 1);
    uint32_t *ht_key = (uint32_t *)malloc(tsize * sizeof(uint32_t));
    uint32_t *ht_val = (uint32_t *)malloc(tsize * sizeof(uint32_t));
    uint8_t  *ht_occ = (uint8_t  *)malloc(tsize);
    if (!ht_key || !ht_val || !ht_occ) { fprintf(stderr, "OOM ht\n"); exit(1); }

    for (int bk = tid; bk < NBUCK; bk += C->nthreads) {
        if (atomic_load_explicit(&C->found, memory_order_relaxed)) break;
        memset(ht_occ, 0, tsize);
        /* Insert all Q15 entries from all threads for mini-bucket bk */
        for (int t = 0; t < C->nthreads; t++) {
            const pair_t *arr = C->q15_thr[t][bk];
            size_t n = C->q15_tcnt[t][bk];
            for (size_t i = 0; i < n; i++) {
                uint32_t k = arr[i].q27;
                uint32_t h = (k * 0x9E3779B1u) >> (32 - tbits);
                while (ht_occ[h]) h = (h + 1u) & tmask;
                ht_occ[h] = 1; ht_key[h] = k; ht_val[h] = arr[i].val;
            }
        }
        /* Probe all b0 entries from all threads for mini-bucket bk */
        for (int t = 0; t < C->nthreads; t++) {
            if (atomic_load_explicit(&C->found, memory_order_relaxed)) break;
            const pair_t *arr = C->b0_thr[t][bk];
            size_t n = C->b0_tcnt[t][bk];
            for (size_t i = 0; i < n; i++) {
                uint32_t k = arr[i].q27;
                uint32_t h = (k * 0x9E3779B1u) >> (32 - tbits);
                while (ht_occ[h]) {
                    if (ht_key[h] == k) {
                        local_matches++;
                        uint32_t q15 = ht_val[h], b0 = arr[i].val;
                        uint32_t q24, q25, q26, q28, q29, q30;
                        uint32_t q27f = fwd_q15_scalar(q15, C->w0, C->w1, C->w2, &q24, &q25, &q26);
                        uint32_t q27b = bwd_b0_scalar(b0, C->nsteps, C->w0, C->w1, C->w2, C->target, &q28, &q29, &q30);
                        (void)q27b;
                        uint32_t w11 = rotr32(q30, 9) - q26 - MAJ_fn(q29, q28, q27f) - K2;
                        uint32_t w7  = rotr32(q29, 5) - q25 - MAJ_fn(q28, q27f, q26) - K2;
                        uint32_t w3  = rotr32(q28, 3) - q24 - MAJ_fn(q27f, q26, q25) - K2;
                        uint32_t q3  = rotl32(b0 + 0xFFFFFFFFu + w3, 19);
                        uint32_t q7  = rotl32(q3 + 0xFFFFFFFFu + w7, 19);
                        uint32_t q11 = rotl32(q7 + 0xFFFFFFFFu + w11, 19);
                        uint32_t q11_t = rotr32(q15, 19) - C14_13;
                        if (q11 == q11_t && (q11 & 0x40u) == 0u) {
                            uint32_t d0 = 0u - C->w1 - b0;
                            uint32_t c0 = 0u - C->w2 - b0;
                            uint32_t a0 = 0xFFFFFFFFu - C->w0 - F_fn(b0, c0, d0);
                            uint32_t cv1[4] = { a0, b0, c0, d0 };
                            uint32_t W2[16] = { C->w0, C->w1, C->w2, w3, 1u, 0xFFFFFFFFu, 0xFFFFFFFFu, w7,
                                                1u, 1u, 0u, w11, 1u, W13_PAD, W14_PAD, 0u };
                            uint32_t chk[4];
                            md4_compress_rolling_ref(W2, C->nsteps, cv1, chk);
                            if (chk[0] == C->target[0] && chk[1] == C->target[1] &&
                                chk[2] == C->target[2] && chk[3] == C->target[3]) {
                                int expected = 0;
                                if (atomic_compare_exchange_strong(&C->found, &expected, 1)) {
                                    memcpy(C->sol_cv1, cv1, sizeof cv1);
                                    memcpy(C->sol_W2, W2, sizeof W2);
                                }
                            }
                        }
                    }
                    h = (h + 1u) & tmask;
                }
            }
        }
    }
    atomic_fetch_add(&C->total_matches, local_matches);
    free(ht_key); free(ht_val); free(ht_occ);
    return NULL;
}

static int solve_phase1_m2(int nsteps, const uint32_t target[4], int nthreads, int slice_bits,
                           int max_rounds, uint32_t out_cv1[4], uint32_t out_W2[16]) {
    mitm_ctx_t C;
    memset(&C, 0, sizeof C);
    C.nsteps = nsteps; C.nthreads = nthreads; C.slice_bits = slice_bits;
    memcpy(C.target, target, 16);
    int nslices = 1 << slice_bits;
    pthread_t th[MAX_THR]; mitm_arg_t args[MAX_THR];

    double t0 = now_sec();
    for (int rnd = 0; rnd < max_rounds && !atomic_load(&C.found); rnd++) {
        C.w0 = (uint32_t)(rnd * 0x9E3779B9u);
        C.w1 = (uint32_t)(rnd * 0x85EBCA6Bu);
        C.w2 = (uint32_t)(rnd * 0xC2B2AE35u);
        for (int sl = 0; sl < nslices && !atomic_load(&C.found); sl++) {
            C.slice_id = sl;
            for (int t = 0; t < nthreads; t++)
                for (int bk = 0; bk < NBUCK; bk++) { C.q15_tcnt[t][bk] = 0; C.b0_tcnt[t][bk] = 0; }

            double ts = now_sec();
            for (int t = 0; t < nthreads; t++) { args[t] = (mitm_arg_t){ &C, t }; pthread_create(&th[t], NULL, pass_q15_worker, &args[t]); }
            for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
            double t1 = now_sec();
            for (int t = 0; t < nthreads; t++) { pthread_create(&th[t], NULL, pass_b0_worker, &args[t]); }
            for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
            double t2 = now_sec();
            for (int t = 0; t < nthreads; t++) { pthread_create(&th[t], NULL, join_worker, &args[t]); }
            for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
            double t3 = now_sec();

            printf("[Phase1 M2] rnd=%d sl=%d/%d  q15=%.2fs b0=%.2fs join=%.2fs  cum_matches=%.3fB  elapsed=%.2fs\n",
                   rnd, sl + 1, nslices, t1 - ts, t2 - t1, t3 - t2,
                   (double)atomic_load(&C.total_matches) * 1e-9, t3 - t0);
            fflush(stdout);
        }
    }
    for (int t = 0; t < nthreads; t++)
        for (int bk = 0; bk < NBUCK; bk++) { free(C.q15_thr[t][bk]); free(C.b0_thr[t][bk]); }
    if (atomic_load(&C.found)) {
        memcpy(out_cv1, C.sol_cv1, 16);
        memcpy(out_W2, C.sol_W2, 64);
        return 1;
    }
    return 0;
}

/* ============================================================================
 * PHASE 2: Standard G44W (1-block unpadded rolling_with_feedforward, IV -> CV1)
 * ============================================================================ */
typedef struct {
    int nsteps, nthreads;
    uint32_t cv1[4];
    uint32_t w0, w1, w2;
    uint32_t q14, w14;
    uint32_t q28, q29, q30, q31;
    atomic_int found;
    uint32_t sol_W1[16];
} p2_ctx_t;

typedef struct { p2_ctx_t *C; int tid; } p2_arg_t;

static void *p2_worker(void *arg) {
    p2_arg_t *A = (p2_arg_t *)arg;
    p2_ctx_t *C = A->C;
    int tid = A->tid;
    uint64_t total = 1ULL << 32;
    uint64_t lo = (total * (uint64_t)tid) / (uint64_t)C->nthreads;
    uint64_t hi = (total * (uint64_t)(tid + 1)) / (uint64_t)C->nthreads;
    uint32_t b0 = MD4_IV[1];

#if USE_NEON
    uint32x4_t vq12 = vdupq_n_u32(0u), vq13 = vdupq_n_u32(0xFFFFFFFFu), vq14 = vdupq_n_u32(C->q14);
    uint32x4_t vc16 = vdupq_n_u32(C->w0 + K2);
    uint32x4_t vc17 = vdupq_n_u32(0xFFFFFFFFu + 1u + K2);
    uint32x4_t vc18 = vdupq_n_u32(C->q14 + 1u + K2);
    uint32x4_t vc19 = vdupq_n_u32(1u + K2);
    uint32x4_t vc20 = vdupq_n_u32(C->w1 + K2);
    uint32x4_t vc21 = vdupq_n_u32(0xFFFFFFFFu + K2);
    uint32x4_t vc22 = vdupq_n_u32(1u + K2);
    uint32x4_t vc23 = vdupq_n_u32(1u + K2);
    uint32x4_t vc24 = vdupq_n_u32(C->w2 + K2);
    uint32x4_t vc25 = vdupq_n_u32(0xFFFFFFFFu + K2);
    uint32x4_t vc26 = vdupq_n_u32(0u + K2);
    uint32x4_t vc27 = vdupq_n_u32(C->w14 + K2);
    uint32x4_t vq28 = vdupq_n_u32(C->q28), vq29 = vdupq_n_u32(C->q29);
    uint32x4_t vr28 = vdupq_n_u32(rotr32(C->q28, 3) - K2);
    uint32x4_t vr29 = vdupq_n_u32(rotr32(C->q29, 5) - K2);
    uint32x4_t vr30 = vdupq_n_u32(rotr32(C->q30, 9) - K2);
    uint32x4_t vr31 = vdupq_n_u32(rotr32(C->q31, 13) - MAJ_fn(C->q30, C->q29, C->q28) - K2);
    uint32x4_t vb0m1 = vdupq_n_u32(b0 + 0xFFFFFFFFu);
    uint32x4_t vm1 = vdupq_n_u32(0xFFFFFFFFu);
    const uint32_t lane_add[4] = {0, 1, 2, 3};
    uint32x4_t vla = vld1q_u32(lane_add);

    for (uint64_t idx = lo; idx < hi; idx += 4) {
        if ((idx & 0xFFFFFu) == 0 && atomic_load_explicit(&C->found, memory_order_relaxed)) break;
        uint32x4_t vq15 = vaddq_u32(vdupq_n_u32((uint32_t)idx), vla);
        uint32x4_t vq16 = vrotl32(vaddq_u32(vaddq_u32(vq12, vMAJ(vq15, vq14, vq13)), vc16), 3);
        uint32x4_t vq17 = vrotl32(vaddq_u32(vMAJ(vq16, vq15, vq14), vc17), 5);
        uint32x4_t vq18 = vrotl32(vaddq_u32(vMAJ(vq17, vq16, vq15), vc18), 9);
        uint32x4_t vq19 = vrotl32(vaddq_u32(vaddq_u32(vq15, vMAJ(vq18, vq17, vq16)), vc19), 13);
        uint32x4_t vq20 = vrotl32(vaddq_u32(vaddq_u32(vq16, vMAJ(vq19, vq18, vq17)), vc20), 3);
        uint32x4_t vq21 = vrotl32(vaddq_u32(vaddq_u32(vq17, vMAJ(vq20, vq19, vq18)), vc21), 5);
        uint32x4_t vq22 = vrotl32(vaddq_u32(vaddq_u32(vq18, vMAJ(vq21, vq20, vq19)), vc22), 9);
        uint32x4_t vq23 = vrotl32(vaddq_u32(vaddq_u32(vq19, vMAJ(vq22, vq21, vq20)), vc23), 13);
        uint32x4_t vq24 = vrotl32(vaddq_u32(vaddq_u32(vq20, vMAJ(vq23, vq22, vq21)), vc24), 3);
        uint32x4_t vq25 = vrotl32(vaddq_u32(vaddq_u32(vq21, vMAJ(vq24, vq23, vq22)), vc25), 5);
        uint32x4_t vq26 = vrotl32(vaddq_u32(vaddq_u32(vq22, vMAJ(vq25, vq24, vq23)), vc26), 9);
        uint32x4_t vq27 = vrotl32(vaddq_u32(vaddq_u32(vq23, vMAJ(vq26, vq25, vq24)), vc27), 13);

        uint32x4_t vw3  = vsubq_u32(vsubq_u32(vr28, vq24), vMAJ(vq27, vq26, vq25));
        uint32x4_t vw7  = vsubq_u32(vsubq_u32(vr29, vq25), vMAJ(vq28, vq27, vq26));
        uint32x4_t vw11 = vsubq_u32(vsubq_u32(vr30, vq26), vMAJ(vq29, vq28, vq27));
        uint32x4_t vw15 = vsubq_u32(vr31, vq27);

        uint32x4_t vq3  = vrotl32(vaddq_u32(vb0m1, vw3), 19);
        uint32x4_t vq7  = vrotl32(vaddq_u32(vaddq_u32(vq3, vm1), vw7), 19);
        uint32x4_t vq11 = vrotl32(vaddq_u32(vaddq_u32(vq7, vm1), vw11), 19);
        uint32x4_t vchk = vsubq_u32(vsubq_u32(vrotr32(vq15, 19), vq11), vq14);
        uint32x4_t vcmp = vceqq_u32(vw15, vchk);
        if (vmaxvq_u32(vcmp)) {
            uint32_t m[4], r3[4], r7[4], r11[4], r15[4];
            vst1q_u32(m, vcmp); vst1q_u32(r3, vw3); vst1q_u32(r7, vw7); vst1q_u32(r11, vw11); vst1q_u32(r15, vw15);
            for (int k = 0; k < 4; k++) {
                if (!m[k]) continue;
                uint32_t W1[16] = { C->w0, C->w1, C->w2, r3[k], 1u, 0xFFFFFFFFu, 0xFFFFFFFFu, r7[k],
                                    1u, 1u, 0u, r11[k], 1u, 1u, C->w14, r15[k] };
                uint32_t out[4];
                md4_compress_rolling_ref(W1, C->nsteps, MD4_IV, out);
                if (out[0] == C->cv1[0] && out[1] == C->cv1[1] && out[2] == C->cv1[2] && out[3] == C->cv1[3]) {
                    int exp = 0;
                    if (atomic_compare_exchange_strong(&C->found, &exp, 1)) memcpy(C->sol_W1, W1, sizeof W1);
                }
            }
        }
    }
#else
    for (uint64_t idx = lo; idx < hi; idx++) {
        if ((idx & 0xFFFFFu) == 0 && atomic_load_explicit(&C->found, memory_order_relaxed)) break;
        uint32_t q15 = (uint32_t)idx, q12 = 0u, q13 = 0xFFFFFFFFu, q14 = C->q14;
        uint32_t q16 = rotl32(q12 + MAJ_fn(q15, q14, q13) + C->w0 + K2, 3);
        uint32_t q17 = rotl32(q13 + MAJ_fn(q16, q15, q14) + 1u + K2, 5);
        uint32_t q18 = rotl32(q14 + MAJ_fn(q17, q16, q15) + 1u + K2, 9);
        uint32_t q19 = rotl32(q15 + MAJ_fn(q18, q17, q16) + 1u + K2, 13);
        uint32_t q20 = rotl32(q16 + MAJ_fn(q19, q18, q17) + C->w1 + K2, 3);
        uint32_t q21 = rotl32(q17 + MAJ_fn(q20, q19, q18) + 0xFFFFFFFFu + K2, 5);
        uint32_t q22 = rotl32(q18 + MAJ_fn(q21, q20, q19) + 1u + K2, 9);
        uint32_t q23 = rotl32(q19 + MAJ_fn(q22, q21, q20) + 1u + K2, 13);
        uint32_t q24 = rotl32(q20 + MAJ_fn(q23, q22, q21) + C->w2 + K2, 3);
        uint32_t q25 = rotl32(q21 + MAJ_fn(q24, q23, q22) + 0xFFFFFFFFu + K2, 5);
        uint32_t q26 = rotl32(q22 + MAJ_fn(q25, q24, q23) + 0u + K2, 9);
        uint32_t q27 = rotl32(q23 + MAJ_fn(q26, q25, q24) + C->w14 + K2, 13);
        uint32_t w3  = rotr32(C->q28, 3) - q24 - MAJ_fn(q27, q26, q25) - K2;
        uint32_t w7  = rotr32(C->q29, 5) - q25 - MAJ_fn(C->q28, q27, q26) - K2;
        uint32_t w11 = rotr32(C->q30, 9) - q26 - MAJ_fn(C->q29, C->q28, q27) - K2;
        uint32_t w15 = rotr32(C->q31, 13) - q27 - MAJ_fn(C->q30, C->q29, C->q28) - K2;
        uint32_t q3  = rotl32(b0 + 0xFFFFFFFFu + w3, 19);
        uint32_t q7  = rotl32(q3 + 0xFFFFFFFFu + w7, 19);
        uint32_t q11 = rotl32(q7 + 0xFFFFFFFFu + w11, 19);
        if (w15 == rotr32(q15, 19) - q11 - q14) {
            uint32_t W1[16] = { C->w0, C->w1, C->w2, w3, 1u, 0xFFFFFFFFu, 0xFFFFFFFFu, w7,
                                1u, 1u, 0u, w11, 1u, 1u, C->w14, w15 };
            uint32_t out[4]; md4_compress_rolling_ref(W1, C->nsteps, MD4_IV, out);
            if (out[0] == C->cv1[0] && out[1] == C->cv1[1] && out[2] == C->cv1[2] && out[3] == C->cv1[3]) {
                int exp = 0;
                if (atomic_compare_exchange_strong(&C->found, &exp, 1)) memcpy(C->sol_W1, W1, sizeof W1);
            }
        }
    }
#endif
    return NULL;
}

static int solve_phase2_m1(int nsteps, const uint32_t cv1[4], int nthreads, uint32_t out_W1[16]) {
    p2_ctx_t C; memset(&C, 0, sizeof C);
    C.nsteps = nsteps; C.nthreads = nthreads;
    memcpy(C.cv1, cv1, 16);
    uint32_t a0 = MD4_IV[0], b0 = MD4_IV[1], c0 = MD4_IV[2], d0 = MD4_IV[3];
    C.w0 = 0xFFFFFFFFu - a0 - F_fn(b0, c0, d0);
    C.w1 = 0u - d0 - b0;
    C.w2 = 0u - c0 - b0;

    pthread_t th[MAX_THR]; p2_arg_t args[MAX_THR];
    double t0 = now_sec();
    for (int outer = 0; outer < 32 && !atomic_load(&C.found); outer++) {
        C.q14 = (uint32_t)(outer * 0x9E3779B9u + 0x12345678u);
        C.w14 = rotr32(C.q14, 11) + 1u;
        uint32_t Q[44];
        Q[nsteps - 4] = cv1[0] - a0;
        Q[nsteps - 1] = cv1[1] - b0;
        Q[nsteps - 2] = cv1[2] - c0;
        Q[nsteps - 3] = cv1[3] - d0;
        const uint32_t W3[12] = { C.w0, 1u, 1u, 1u, C.w2, 0u, 0xFFFFFFFFu, C.w14, C.w1, 1u, 0xFFFFFFFFu, 1u };
        for (int i = nsteps - 1; i >= 32; i--)
            Q[i - 4] = rotr32(Q[i], MD4_S[i]) - H_fn(Q[i - 1], Q[i - 2], Q[i - 3]) - W3[i - 32] - K3;
        C.q28 = Q[28]; C.q29 = Q[29]; C.q30 = Q[30]; C.q31 = Q[31];
        for (int t = 0; t < nthreads; t++) { args[t] = (p2_arg_t){ &C, t }; pthread_create(&th[t], NULL, p2_worker, &args[t]); }
        for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
        printf("[Phase2 M1] outer=%d elapsed=%.2fs found=%d\n", outer, now_sec() - t0, atomic_load(&C.found));
        fflush(stdout);
    }
    if (atomic_load(&C.found)) { memcpy(out_W1, C.sol_W1, 64); return 1; }
    return 0;
}

static int parse_hex32(const char *s, uint32_t out[4]) {
    if (strlen(s) != 32) return 0;
    uint8_t b[16];
    for (int i = 0; i < 16; i++) {
        unsigned v = 0;
        if (sscanf(s + 2 * i, "%2x", &v) != 1) return 0;
        b[i] = (uint8_t)v;
    }
    for (int i = 0; i < 4; i++)
        out[i] = (uint32_t)b[4*i] | ((uint32_t)b[4*i+1] << 8) | ((uint32_t)b[4*i+2] << 16) | ((uint32_t)b[4*i+3] << 24);
    return 1;
}

static int self_test(void) {
    /* 1. Full 48-step RFC 1320 vector "abc" -> a448017aaf21d8525fc10ae87aa6729d */
    uint32_t W_abc[16] = {0}, out_abc[4], want_abc[4];
    W_abc[0] = 0x80636261u;
    W_abc[14] = 24u;
    md4_compress_rolling_ref(W_abc, 48, MD4_IV, out_abc);
    parse_hex32("a448017aaf21d8525fc10ae87aa6729d", want_abc);
    if (memcmp(out_abc, want_abc, 16) != 0) {
        fprintf(stderr, "SELF-TEST FAILED: RFC 1320 'abc' mismatch\n");
        return 1;
    }
    /* 2. Verify N=44 119-byte 2-block padded witness (+ N=43, N=45 negative controls) */
    const char *m_hex =
        "000000000100000079777777c64b222101000000ffffffffffffffffe9fe44aa"
        "01000000010000000000000041af93730100000001000000599b7d74ae2f4a87"
        "0000000000000000000000007e7d6adf01000000ffffffffffffffff2db6274a"
        "0100000001000000000000000bc8a5af01000000010000";
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    for (int i = 0; i < 119; i++) {
        unsigned v = 0;
        sscanf(m_hex + 2 * i, "%2x", &v);
        buf[i] = (uint8_t)v;
    }
    buf[119] = 0x80u;
    uint32_t W1[16], W2[16];
    for (int i = 0; i < 16; i++) {
        W1[i] = (uint32_t)buf[4*i] | ((uint32_t)buf[4*i+1]<<8) | ((uint32_t)buf[4*i+2]<<16) | ((uint32_t)buf[4*i+3]<<24);
        W2[i] = (uint32_t)buf[64+4*i] | ((uint32_t)buf[64+4*i+1]<<8) | ((uint32_t)buf[64+4*i+2]<<16) | ((uint32_t)buf[64+4*i+3]<<24);
    }
    W2[14] = 952u; W2[15] = 0u;
    uint32_t tg[4], c1[4], c2[4], c1m[4], c2m[4], c1p[4], c2p[4];
    parse_hex32("979fa0778ba9c80c7c301b3ec3e57c60", tg);
    md4_compress_rolling_ref(W1, 44, MD4_IV, c1); md4_compress_rolling_ref(W2, 44, c1, c2);
    md4_compress_rolling_ref(W1, 43, MD4_IV, c1m); md4_compress_rolling_ref(W2, 43, c1m, c2m);
    md4_compress_rolling_ref(W1, 45, MD4_IV, c1p); md4_compress_rolling_ref(W2, 45, c1p, c2p);
    if (memcmp(c2, tg, 16) != 0 || memcmp(c2m, tg, 16) == 0 || memcmp(c2p, tg, 16) == 0) {
        fprintf(stderr, "SELF-TEST FAILED: N=44 padded witness mismatch\n");
        return 1;
    }
    printf("md4_padded_n44 self-test OK (RFC 1320 + N=44 119B G44W-PAD verified, NEON=%d)\n", USE_NEON);
    return 0;
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--self-test") == 0) return self_test();
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <steps:40..44> <target_32hex> [threads=8] [slice_bits=3] [max_rounds=16]\n", argv[0]);
        fprintf(stderr, "       %s --self-test\n", argv[0]);
        return 1;
    }
    int nsteps = atoi(argv[1]);
    if (nsteps < 40 || nsteps > 44) { fprintf(stderr, "steps must be 40..44\n"); return 1; }
    uint32_t target[4];
    if (!parse_hex32(argv[2], target)) { fprintf(stderr, "invalid 32-hex target\n"); return 1; }
    int nthreads = (argc > 3) ? atoi(argv[3]) : 8;
    int slice_bits = (argc > 4) ? atoi(argv[4]) : 3;
    int max_rounds = (argc > 5) ? atoi(argv[5]) : 16;
    if (nthreads < 1) nthreads = 1;
    if (nthreads > MAX_THR) nthreads = MAX_THR;

    printf("=== MD4 Padded 119B (2-block) G44W-PAD Solver | N=%d | target=%s | thr=%d | slices=%d ===\n",
           nsteps, argv[2], nthreads, 1 << slice_bits);
    fflush(stdout);

    double t_start = now_sec();
    uint32_t cv1[4], W2[16], W1[16];
    if (!solve_phase1_m2(nsteps, target, nthreads, slice_bits, max_rounds, cv1, W2)) {
        printf("PHASE 1 FAILED within %d rounds\n", max_rounds); return 2;
    }
    double t_p1 = now_sec() - t_start;
    printf("[Phase1 OK in %.2fs] CV1=%08x %08x %08x %08x\n", t_p1, cv1[0], cv1[1], cv1[2], cv1[3]);
    fflush(stdout);

    if (!solve_phase2_m1(nsteps, cv1, nthreads, W1)) {
        printf("PHASE 2 FAILED\n"); return 3;
    }
    double t_tot = now_sec() - t_start;

    /* Final end-to-end verification in C */
    uint32_t c1[4], c2[4];
    md4_compress_rolling_ref(W1, nsteps, MD4_IV, c1);
    md4_compress_rolling_ref(W2, nsteps, c1, c2);
    if (memcmp(c2, target, 16) != 0 || (W2[13] >> 24) != 0x80u || W2[14] != 952u || W2[15] != 0u) {
        printf("INTERNAL VERIFY FAILED!\n"); return 4;
    }

    uint8_t msg[119];
    for (int i = 0; i < 16; i++) {
        msg[4*i+0] = (uint8_t)(W1[i]);
        msg[4*i+1] = (uint8_t)(W1[i] >> 8);
        msg[4*i+2] = (uint8_t)(W1[i] >> 16);
        msg[4*i+3] = (uint8_t)(W1[i] >> 24);
    }
    for (int i = 0; i < 13; i++) {
        msg[64+4*i+0] = (uint8_t)(W2[i]);
        msg[64+4*i+1] = (uint8_t)(W2[i] >> 8);
        msg[64+4*i+2] = (uint8_t)(W2[i] >> 16);
        msg[64+4*i+3] = (uint8_t)(W2[i] >> 24);
    }
    msg[116] = (uint8_t)(W2[13]);
    msg[117] = (uint8_t)(W2[13] >> 8);
    msg[118] = (uint8_t)(W2[13] >> 16);

    printf("SOLVED N=%d PADDED-119B in %.3fs (Phase1=%.3fs, Phase2=%.3fs)!\n", nsteps, t_tot, t_p1, t_tot - t_p1);
    printf("msg_hex=");
    for (int i = 0; i < 119; i++) printf("%02x", msg[i]);
    printf("\n");
    return 0;
}
