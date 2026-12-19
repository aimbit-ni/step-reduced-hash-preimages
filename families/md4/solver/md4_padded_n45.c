/*
 * md4_padded_n45.c
 *
 * Standalone C11 + ARM64 NEON solver for 45-step MD4 2-block padded full-hash
 * preimages (119 bytes, standard RFC 1320 Merkle-Damgard padding, 93.75% of
 * 48-step MD4, arbitrary 128-bit targets).
 *
 * Algebraic construction (G45W-PAD + G45W-MITM, two 2^32.0 MITM phases):
 *   Phase 1 (Block 2, M2, 119-byte padded, FreeCV -> target):
 *     Set d0 = c0 (arbitrary constants a0, c0; only b0 free) and impose the 11
 *     Round-1 bindings Q0=0, Q1=~0, Q2=~0, Q4=0, Q5=~0, Q6=~0, Q8=0, Q9=~0,
 *     Q10=~0, Q12=0, Q13 = ROTL(0x7FFFFFFF, 7) = 0xFFFFFFBF (~Q13 = 0x40), and
 *     Q14 = ROTL(951, 11). Whenever (Q11 & 0x40) == 0 (50% density), this fixes
 *     13 message words identically independent of (b0, Q3, Q7, Q11):
 *       W0 = -a0 - c0, W1 = ~0 - 2*c0, W2 = ~0 - c0,
 *       W4=1, W5=1, W6=0, W8=1, W9=1, W10=0, W12=1,
 *       W13 = 0x80000001 (exact 0x80 byte at M2[55]),
 *       W14 = 952 (exact 119*8 bit length), W15 = 0.
 *     Under N = 45 rolling_with_feedforward, Q41 = Ta - a0, Q42 = Td - c0,
 *     Q43 = Tc - c0 are constants and only Q44 = Tb - b0 depends on b0.
 *     - Forward arm (2^31 valid Q15 with Q11[6]=0): steps 16..27 -> Q27_fwd.
 *     - Backward arm (2^32 values of Q40): steps 43..32 and step 31 (W15=0) -> Q27_bwd.
 *     Flat-slab L2-resident bucketed MITM joins Q27_fwd == Q27_bwd (~2^31 matches
 *     per (a0, c0) round), recovers (W11, W7, W3) from steps 30..28, solves
 *     Q44 and b0 = Tb - Q44 from step 44, peels Round-1 steps 3, 7, 11, and
 *     checks the single 32-bit closing equation Q11 == ROTR(Q15, 19) - (Q14 & Q13).
 *
 *   Phase 2 (Block 1, M1, 64-byte unpadded, standard MD4 IV -> CV1):
 *     G45W-MITM (step-28 decoupled bucketed MITM, ~2^32.0 matches/round) solves
 *     MD4_45_rolling(MD4_IV, M1) == CV1 = (a0, b0, c0, c0).
 *
 * Build (Apple Silicon / ARM64):
 *   cc -std=c11 -O3 -mcpu=native -Wall -Wextra -Wpedantic -pthread md4_padded_n45.c -o md4_padded_n45
 * Build (portable x86-64 / scalar):
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread md4_padded_n45.c -o md4_padded_n45
 *
 * Usage:
 *   ./md4_padded_n45 --self-test
 *   ./md4_padded_n45 <target_32hex> [threads=8] [slice_bits=4] [max_rounds=16] [seed=0]
 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <inttypes.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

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
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void md4_compress_rolling_ref(const uint32_t W[16], int steps, const uint32_t cv[4], uint32_t out[4]) {
    uint32_t a = cv[0], b = cv[1], c = cv[2], d = cv[3];
    for (int i = 0; i < steps; i++) {
        uint32_t f, k;
        if (i < 16) { f = F_fn(b, c, d); k = 0u; }
        else if (i < 32) { f = MAJ_fn(b, c, d); k = K2; }
        else { f = H_fn(b, c, d); k = K3; }
        uint32_t t = rotl32(a + f + W[MD4_G[i]] + k, MD4_S[i]);
        a = d; d = c; c = b; b = t;
    }
    out[0] = a + cv[0]; out[1] = b + cv[1]; out[2] = c + cv[2]; out[3] = d + cv[3];
}

static void md4_padded_ref(const uint8_t *msg, size_t len, int steps, uint32_t out[4]) {
    uint8_t buf[128];
    memset(buf, 0, sizeof buf);
    memcpy(buf, msg, len);
    buf[len] = 0x80u;
    size_t nblocks = (len + 9 <= 64) ? 1 : 2;
    uint64_t bitlen = (uint64_t)len * 8u;
    size_t total = nblocks * 64;
    for (int i = 0; i < 8; i++) buf[total - 8 + (size_t)i] = (uint8_t)(bitlen >> (8 * i));
    uint32_t cv[4];
    memcpy(cv, MD4_IV, sizeof cv);
    for (size_t b = 0; b < nblocks; b++) {
        uint32_t W[16];
        for (int i = 0; i < 16; i++) {
            size_t off = b * 64 + (size_t)i * 4;
            W[i] = (uint32_t)buf[off] | ((uint32_t)buf[off + 1] << 8) |
                   ((uint32_t)buf[off + 2] << 16) | ((uint32_t)buf[off + 3] << 24);
        }
        uint32_t nxt[4];
        md4_compress_rolling_ref(W, steps, cv, nxt);
        memcpy(cv, nxt, sizeof cv);
    }
    memcpy(out, cv, sizeof cv);
}

#define NBUCK   256
#define MAX_THR 16

typedef struct { uint32_t key, val; } pair_t;

static inline pair_t *tb_ptr(pair_t *slab, size_t cap, int tid, int bk) {
    return slab + ((size_t)tid * NBUCK + (size_t)bk) * cap;
}

/* ============================================================================
 * PHASE 1: G45W-PAD Flat-Slab Bucketed MITM for Block 2 (M2, 119B padded)
 * ============================================================================ */
#define Q13_PAD 0xFFFFFFBFu
#define Q14_PAD ((951u << 11) | (951u >> 21))
#define C14_13  (Q14_PAD & Q13_PAD)
#define W13_PAD 0x80000001u
#define W14_PAD 952u

typedef struct {
    int nthreads, slice_bits, slice_id;
    uint32_t target[4];
    uint32_t a0, c0;
    uint32_t w0, w1, w2;
    uint32_t Q41, Q42, Q43;
    pair_t *q15_slab, *q40_slab;
    size_t per_tb_cap;
    size_t q15_cnt[MAX_THR][NBUCK];
    size_t q40_cnt[MAX_THR][NBUCK];
    atomic_int found;
    atomic_uint_fast64_t total_matches;
    uint32_t sol_cv1[4], sol_W2[16];
} p1_ctx_t;

typedef struct { p1_ctx_t *C; int tid; } p1_arg_t;

static inline uint32_t p1_fwd_q15_scalar(uint32_t q15, const p1_ctx_t *C,
                                         uint32_t *q24_o, uint32_t *q25_o, uint32_t *q26_o) {
    uint32_t q12 = 0u, q13 = Q13_PAD, q14 = Q14_PAD;
    uint32_t q16 = rotl32(q12 + MAJ_fn(q15, q14, q13) + C->w0 + K2, 3);
    uint32_t q17 = rotl32(q13 + MAJ_fn(q16, q15, q14) + 1u + K2, 5);
    uint32_t q18 = rotl32(q14 + MAJ_fn(q17, q16, q15) + 1u + K2, 9);
    uint32_t q19 = rotl32(q15 + MAJ_fn(q18, q17, q16) + 1u + K2, 13);
    uint32_t q20 = rotl32(q16 + MAJ_fn(q19, q18, q17) + C->w1 + K2, 3);
    uint32_t q21 = rotl32(q17 + MAJ_fn(q20, q19, q18) + 1u + K2, 5);
    uint32_t q22 = rotl32(q18 + MAJ_fn(q21, q20, q19) + 1u + K2, 9);
    uint32_t q23 = rotl32(q19 + MAJ_fn(q22, q21, q20) + W13_PAD + K2, 13);
    uint32_t q24 = rotl32(q20 + MAJ_fn(q23, q22, q21) + C->w2 + K2, 3);
    uint32_t q25 = rotl32(q21 + MAJ_fn(q24, q23, q22) + 0u + K2, 5);
    uint32_t q26 = rotl32(q22 + MAJ_fn(q25, q24, q23) + 0u + K2, 9);
    uint32_t q27 = rotl32(q23 + MAJ_fn(q26, q25, q24) + W14_PAD + K2, 13);
    if (q24_o) *q24_o = q24;
    if (q25_o) *q25_o = q25;
    if (q26_o) *q26_o = q26;
    return q27;
}

static inline uint32_t p1_bwd_q40_scalar(uint32_t q40, const p1_ctx_t *C,
                                         uint32_t *q28_o, uint32_t *q29_o, uint32_t *q30_o) {
    uint32_t q43 = C->Q43, q42 = C->Q42, q41 = C->Q41;
    uint32_t q39 = rotr32(q43, 15) - H_fn(q42, q41, q40) - W13_PAD - K3;
    uint32_t q38 = rotr32(q42, 11) - H_fn(q41, q40, q39) - 1u - K3;
    uint32_t q37 = rotr32(q41,  9) - H_fn(q40, q39, q38) - 1u - K3;
    uint32_t q36 = rotr32(q40,  3) - H_fn(q39, q38, q37) - C->w1 - K3;
    uint32_t q35 = rotr32(q39, 15) - H_fn(q38, q37, q36) - W14_PAD - K3;
    uint32_t q34 = rotr32(q38, 11) - H_fn(q37, q36, q35) - 0u - K3;
    uint32_t q33 = rotr32(q37,  9) - H_fn(q36, q35, q34) - 0u - K3;
    uint32_t q32 = rotr32(q36,  3) - H_fn(q35, q34, q33) - C->w2 - K3;
    uint32_t q31 = rotr32(q35, 15) - H_fn(q34, q33, q32) - 1u - K3;
    uint32_t q30 = rotr32(q34, 11) - H_fn(q33, q32, q31) - 1u - K3;
    uint32_t q29 = rotr32(q33,  9) - H_fn(q32, q31, q30) - 1u - K3;
    uint32_t q28 = rotr32(q32,  3) - H_fn(q31, q30, q29) - C->w0 - K3;
    uint32_t q27 = rotr32(q31, 13) - MAJ_fn(q30, q29, q28) - K2;
    if (q28_o) *q28_o = q28;
    if (q29_o) *q29_o = q29;
    if (q30_o) *q30_o = q30;
    return q27;
}

static void *p1_pass_q15_worker(void *arg) {
    p1_arg_t *A = (p1_arg_t *)arg;
    p1_ctx_t *C = A->C;
    int tid = A->tid;
    int sshift = 32 - C->slice_bits, bshift = sshift - 8;
    uint32_t want = (uint32_t)C->slice_id;
    size_t cap = C->per_tb_cap;
    uint64_t total = 1ULL << 31;
    uint64_t lo = (total * (uint64_t)tid) / (uint64_t)C->nthreads;
    uint64_t hi = (total * (uint64_t)(tid + 1)) / (uint64_t)C->nthreads;

#if USE_NEON
    uint32x4_t vq13 = vdupq_n_u32(Q13_PAD), vq14 = vdupq_n_u32(Q14_PAD);
    uint32x4_t vc16 = vdupq_n_u32(C->w0 + K2);
    uint32x4_t vc17 = vdupq_n_u32(Q13_PAD + 1u + K2);
    uint32x4_t vc18 = vdupq_n_u32(Q14_PAD + 1u + K2);
    uint32x4_t vc19 = vdupq_n_u32(1u + K2);
    uint32x4_t vc20 = vdupq_n_u32(C->w1 + K2);
    uint32x4_t vc21 = vdupq_n_u32(1u + K2);
    uint32x4_t vc22 = vdupq_n_u32(1u + K2);
    uint32x4_t vc23 = vdupq_n_u32(W13_PAD + K2);
    uint32x4_t vc24 = vdupq_n_u32(C->w2 + K2);
    uint32x4_t vc25 = vdupq_n_u32(K2);
    uint32x4_t vc26 = vdupq_n_u32(K2);
    uint32x4_t vc27 = vdupq_n_u32(W14_PAD + K2);
    uint32x4_t vc1413 = vdupq_n_u32(C14_13);
    const uint32_t la[4] = {0, 1, 2, 3};
    uint32x4_t vla = vld1q_u32(la);
    uint32x4_t vmask_lo = vdupq_n_u32(0x3Fu);
    uint32x4_t vmask_hi = vdupq_n_u32(~0x3Fu);

    uint64_t idx = lo;
    for (; idx + 4 <= hi; idx += 4) {
        uint32x4_t vi = vaddq_u32(vdupq_n_u32((uint32_t)idx), vla);
        uint32x4_t vq11 = vorrq_u32(vshlq_n_u32(vandq_u32(vi, vmask_hi), 1), vandq_u32(vi, vmask_lo));
        uint32x4_t vq15 = vrotl32(vaddq_u32(vq11, vc1413), 19);

        uint32x4_t vq16 = vrotl32(vaddq_u32(vMAJ(vq15, vq14, vq13), vc16), 3);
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
        vst1q_u32(r27, vq27);
        vst1q_u32(r15, vq15);
        for (int k = 0; k < 4; k++) {
            if ((r27[k] >> sshift) == want) {
                int bk = (int)((r27[k] >> bshift) & 0xFFu);
                size_t c = C->q15_cnt[tid][bk];
                if (c < cap) {
                    tb_ptr(C->q15_slab, cap, tid, bk)[c] = (pair_t){ r27[k], r15[k] };
                    C->q15_cnt[tid][bk] = c + 1;
                }
            }
        }
    }
    for (; idx < hi; idx++) {
        uint32_t q11 = (uint32_t)(((idx & ~0x3FULL) << 1) | (idx & 0x3FULL));
        uint32_t q15 = rotl32(q11 + C14_13, 19);
        uint32_t q27 = p1_fwd_q15_scalar(q15, C, NULL, NULL, NULL);
        if ((q27 >> sshift) == want) {
            int bk = (int)((q27 >> bshift) & 0xFFu);
            size_t c = C->q15_cnt[tid][bk];
            if (c < cap) {
                tb_ptr(C->q15_slab, cap, tid, bk)[c] = (pair_t){ q27, q15 };
                C->q15_cnt[tid][bk] = c + 1;
            }
        }
    }
#else
    for (uint64_t idx = lo; idx < hi; idx++) {
        uint32_t q11 = (uint32_t)(((idx & ~0x3FULL) << 1) | (idx & 0x3FULL));
        uint32_t q15 = rotl32(q11 + C14_13, 19);
        uint32_t q27 = p1_fwd_q15_scalar(q15, C, NULL, NULL, NULL);
        if ((q27 >> sshift) == want) {
            int bk = (int)((q27 >> bshift) & 0xFFu);
            size_t c = C->q15_cnt[tid][bk];
            if (c < cap) {
                tb_ptr(C->q15_slab, cap, tid, bk)[c] = (pair_t){ q27, q15 };
                C->q15_cnt[tid][bk] = c + 1;
            }
        }
    }
#endif
    return NULL;
}

static void *p1_pass_q40_worker(void *arg) {
    p1_arg_t *A = (p1_arg_t *)arg;
    p1_ctx_t *C = A->C;
    int tid = A->tid;
    int sshift = 32 - C->slice_bits, bshift = sshift - 8;
    uint32_t want = (uint32_t)C->slice_id;
    size_t cap = C->per_tb_cap;
    uint64_t total = 1ULL << 32;
    uint64_t lo = (total * (uint64_t)tid) / (uint64_t)C->nthreads;
    uint64_t hi = (total * (uint64_t)(tid + 1)) / (uint64_t)C->nthreads;

#if USE_NEON
    uint32x4_t vQ41 = vdupq_n_u32(C->Q41);
    uint32x4_t v42x41 = vdupq_n_u32(C->Q42 ^ C->Q41);
    uint32x4_t vr43 = vdupq_n_u32(rotr32(C->Q43, 15) - (W13_PAD + K3));
    uint32x4_t vr42 = vdupq_n_u32(rotr32(C->Q42, 11) - (1u + K3));
    uint32x4_t vr41 = vdupq_n_u32(rotr32(C->Q41,  9) - (1u + K3));
    uint32x4_t vw36 = vdupq_n_u32(C->w1 + K3);
    uint32x4_t vw35 = vdupq_n_u32(W14_PAD + K3);
    uint32x4_t vw34 = vdupq_n_u32(K3);
    uint32x4_t vw33 = vdupq_n_u32(K3);
    uint32x4_t vw32 = vdupq_n_u32(C->w2 + K3);
    uint32x4_t vw31 = vdupq_n_u32(1u + K3);
    uint32x4_t vw30 = vdupq_n_u32(1u + K3);
    uint32x4_t vw29 = vdupq_n_u32(1u + K3);
    uint32x4_t vw28 = vdupq_n_u32(C->w0 + K3);
    uint32x4_t vK2  = vdupq_n_u32(K2);
    const uint32_t la[4] = {0, 1, 2, 3};
    uint32x4_t vla = vld1q_u32(la);

    uint64_t idx = lo;
    for (; idx + 4 <= hi; idx += 4) {
        uint32x4_t q40 = vaddq_u32(vdupq_n_u32((uint32_t)idx), vla);
        uint32x4_t q39 = vsubq_u32(vr43, veorq_u32(v42x41, q40));
        uint32x4_t q38 = vsubq_u32(vr42, vH(vQ41, q40, q39));
        uint32x4_t q37 = vsubq_u32(vr41, vH(q40, q39, q38));
        uint32x4_t q36 = vsubq_u32(vsubq_u32(vrotr32(q40,  3), vH(q39, q38, q37)), vw36);
        uint32x4_t q35 = vsubq_u32(vsubq_u32(vrotr32(q39, 15), vH(q38, q37, q36)), vw35);
        uint32x4_t q34 = vsubq_u32(vsubq_u32(vrotr32(q38, 11), vH(q37, q36, q35)), vw34);
        uint32x4_t q33 = vsubq_u32(vsubq_u32(vrotr32(q37,  9), vH(q36, q35, q34)), vw33);
        uint32x4_t q32 = vsubq_u32(vsubq_u32(vrotr32(q36,  3), vH(q35, q34, q33)), vw32);
        uint32x4_t q31 = vsubq_u32(vsubq_u32(vrotr32(q35, 15), vH(q34, q33, q32)), vw31);
        uint32x4_t q30 = vsubq_u32(vsubq_u32(vrotr32(q34, 11), vH(q33, q32, q31)), vw30);
        uint32x4_t q29 = vsubq_u32(vsubq_u32(vrotr32(q33,  9), vH(q32, q31, q30)), vw29);
        uint32x4_t q28 = vsubq_u32(vsubq_u32(vrotr32(q32,  3), vH(q31, q30, q29)), vw28);
        uint32x4_t q27 = vsubq_u32(vsubq_u32(vrotr32(q31, 13), vMAJ(q30, q29, q28)), vK2);

        uint32_t rk[4];
        vst1q_u32(rk, q27);
        for (int k = 0; k < 4; k++) {
            if ((rk[k] >> sshift) == want) {
                int bk = (int)((rk[k] >> bshift) & 0xFFu);
                size_t c = C->q40_cnt[tid][bk];
                if (c < cap) {
                    tb_ptr(C->q40_slab, cap, tid, bk)[c] = (pair_t){ rk[k], (uint32_t)idx + (uint32_t)k };
                    C->q40_cnt[tid][bk] = c + 1;
                }
            }
        }
    }
    for (; idx < hi; idx++) {
        uint32_t q27 = p1_bwd_q40_scalar((uint32_t)idx, C, NULL, NULL, NULL);
        if ((q27 >> sshift) == want) {
            int bk = (int)((q27 >> bshift) & 0xFFu);
            size_t c = C->q40_cnt[tid][bk];
            if (c < cap) {
                tb_ptr(C->q40_slab, cap, tid, bk)[c] = (pair_t){ q27, (uint32_t)idx };
                C->q40_cnt[tid][bk] = c + 1;
            }
        }
    }
#else
    for (uint64_t idx = lo; idx < hi; idx++) {
        uint32_t q27 = p1_bwd_q40_scalar((uint32_t)idx, C, NULL, NULL, NULL);
        if ((q27 >> sshift) == want) {
            int bk = (int)((q27 >> bshift) & 0xFFu);
            size_t c = C->q40_cnt[tid][bk];
            if (c < cap) {
                tb_ptr(C->q40_slab, cap, tid, bk)[c] = (pair_t){ q27, (uint32_t)idx };
                C->q40_cnt[tid][bk] = c + 1;
            }
        }
    }
#endif
    return NULL;
}

static void *p1_join_worker(void *arg) {
    p1_arg_t *A = (p1_arg_t *)arg;
    p1_ctx_t *C = A->C;
    int tid = A->tid;
    uint64_t local_matches = 0;
    size_t cap = C->per_tb_cap;

    size_t tbits = (size_t)(24 - C->slice_bits);
    if (tbits < 18) tbits = 18;
    size_t tsize = 1ULL << tbits;
    uint32_t tmask = (uint32_t)(tsize - 1);
    uint32_t *ht_key = (uint32_t *)malloc(tsize * sizeof(uint32_t));
    uint32_t *ht_val = (uint32_t *)malloc(tsize * sizeof(uint32_t));
    uint8_t  *ht_occ = (uint8_t  *)malloc(tsize);
    if (!ht_key || !ht_val || !ht_occ) { fprintf(stderr, "OOM p1 ht\n"); exit(1); }

    const uint32_t h43_42_41_k3 = H_fn(C->Q43, C->Q42, C->Q41) + K3;
    const uint32_t Tb = C->target[1];

    for (int bk = tid; bk < NBUCK; bk += C->nthreads) {
        if (atomic_load_explicit(&C->found, memory_order_relaxed)) break;
        memset(ht_occ, 0, tsize);
        for (int t = 0; t < C->nthreads; t++) {
            const pair_t *arr = tb_ptr(C->q15_slab, cap, t, bk);
            size_t n = C->q15_cnt[t][bk];
            for (size_t i = 0; i < n; i++) {
                uint32_t k = arr[i].key;
                uint32_t h = (k * 0x9E3779B1u) >> (32 - tbits);
                while (ht_occ[h]) h = (h + 1u) & tmask;
                ht_occ[h] = 1; ht_key[h] = k; ht_val[h] = arr[i].val;
            }
        }
        for (int t = 0; t < C->nthreads; t++) {
            if (atomic_load_explicit(&C->found, memory_order_relaxed)) break;
            const pair_t *arr = tb_ptr(C->q40_slab, cap, t, bk);
            size_t n = C->q40_cnt[t][bk];
            for (size_t i = 0; i < n; i++) {
                uint32_t k = arr[i].key;
                uint32_t h = (k * 0x9E3779B1u) >> (32 - tbits);
                while (ht_occ[h]) {
                    if (ht_key[h] == k) {
                        local_matches++;
                        uint32_t q15 = ht_val[h], q40 = arr[i].val;
                        uint32_t q24, q25, q26, q28, q29, q30;
                        uint32_t q27f = p1_fwd_q15_scalar(q15, C, &q24, &q25, &q26);
                        (void)p1_bwd_q40_scalar(q40, C, &q28, &q29, &q30);
                        uint32_t w11 = rotr32(q30, 9) - q26 - MAJ_fn(q29, q28, q27f) - K2;
                        uint32_t w7  = rotr32(q29, 5) - q25 - MAJ_fn(q28, q27f, q26) - K2;
                        uint32_t w3  = rotr32(q28, 3) - q24 - MAJ_fn(q27f, q26, q25) - K2;
                        uint32_t q44 = rotl32(q40 + h43_42_41_k3 + w3, 3);
                        uint32_t b0  = Tb - q44;
                        uint32_t q3  = rotl32(b0 + 0xFFFFFFFFu + w3, 19);
                        uint32_t q7  = rotl32(q3 + 0xFFFFFFFFu + w7, 19);
                        uint32_t q11 = rotl32(q7 + 0xFFFFFFFFu + w11, 19);
                        uint32_t q11_t = rotr32(q15, 19) - C14_13;
                        if (q11 == q11_t && (q11 & 0x40u) == 0u) {
                            uint32_t cv1[4] = { C->a0, b0, C->c0, C->c0 };
                            uint32_t W2[16] = {
                                C->w0, C->w1, C->w2, w3, 1u, 1u, 0u, w7,
                                1u, 1u, 0u, w11, 1u, W13_PAD, W14_PAD, 0u
                            };
                            uint32_t chk[4];
                            md4_compress_rolling_ref(W2, 45, cv1, chk);
                            if (memcmp(chk, C->target, 16) == 0) {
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

static int solve_phase1_m2(const uint32_t target[4], int nthreads, int slice_bits,
                           int max_rounds, uint32_t seed,
                           uint32_t out_cv1[4], uint32_t out_W2[16]) {
    p1_ctx_t C;
    memset(&C, 0, sizeof C);
    C.nthreads = nthreads;
    C.slice_bits = slice_bits;
    memcpy(C.target, target, 16);

    int nslices = 1 << slice_bits;
    size_t avg_per_tb = ((size_t)1ULL << 32) / ((size_t)nslices * NBUCK * (size_t)nthreads);
    C.per_tb_cap = avg_per_tb + avg_per_tb / 4 + 4096;
    size_t slab_pairs = (size_t)nthreads * NBUCK * C.per_tb_cap;
    C.q15_slab = (pair_t *)malloc(slab_pairs * sizeof(pair_t));
    C.q40_slab = (pair_t *)malloc(slab_pairs * sizeof(pair_t));
    if (!C.q15_slab || !C.q40_slab) { fprintf(stderr, "OOM p1 slabs\n"); exit(1); }

    pthread_t th[MAX_THR];
    p1_arg_t args[MAX_THR];
    double t0 = now_sec();

    for (int rnd = 0; rnd < max_rounds && !atomic_load(&C.found); rnd++) {
        uint32_t r = (uint32_t)rnd + seed;
        C.a0 = 0x01234567u + r * 0x9E3779B9u;
        C.c0 = 0xFEDCBA98u + r * 0x85EBCA6Bu;
        C.w0 = 0u - C.a0 - C.c0;
        C.w1 = 0xFFFFFFFFu - C.c0 - C.c0;
        C.w2 = 0xFFFFFFFFu - C.c0;
        C.Q41 = target[0] - C.a0;
        C.Q42 = target[3] - C.c0;
        C.Q43 = target[2] - C.c0;

        for (int sl = 0; sl < nslices && !atomic_load(&C.found); sl++) {
            C.slice_id = sl;
            memset(C.q15_cnt, 0, sizeof C.q15_cnt);
            memset(C.q40_cnt, 0, sizeof C.q40_cnt);
            double ts = now_sec();
            for (int t = 0; t < nthreads; t++) {
                args[t] = (p1_arg_t){ &C, t };
                pthread_create(&th[t], NULL, p1_pass_q15_worker, &args[t]);
            }
            for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
            double t1 = now_sec();
            for (int t = 0; t < nthreads; t++) pthread_create(&th[t], NULL, p1_pass_q40_worker, &args[t]);
            for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
            double t2 = now_sec();
            for (int t = 0; t < nthreads; t++) pthread_create(&th[t], NULL, p1_join_worker, &args[t]);
            for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
            double t3 = now_sec();

            fprintf(stderr, "[Phase1 M2] rnd=%d sl=%d/%d  q15=%.2fs q40=%.2fs join=%.2fs  matches=%.3fB  elapsed=%.2fs\n",
                    rnd, sl + 1, nslices, t1 - ts, t2 - t1, t3 - t2,
                    (double)atomic_load(&C.total_matches) * 1e-9, t3 - t0);
        }
    }
    free(C.q15_slab);
    free(C.q40_slab);
    if (atomic_load(&C.found)) {
        memcpy(out_cv1, C.sol_cv1, 16);
        memcpy(out_W2, C.sol_W2, 64);
        return 1;
    }
    return 0;
}

/* ============================================================================
 * PHASE 2: G45W-MITM Flat-Slab Bucketed MITM for Block 1 (M1, IV -> CV1)
 * ============================================================================ */
typedef struct {
    int nthreads, slice_bits, slice_id;
    uint32_t target[4];
    uint32_t w0, w1, w2;
    uint32_t q14, w14;
    uint32_t Q44, Q43, Q42, Q41, C40_base;
    pair_t *q15_slab, *w3_slab;
    size_t per_tb_cap;
    size_t q15_cnt[MAX_THR][NBUCK];
    size_t w3_cnt[MAX_THR][NBUCK];
    atomic_int found;
    atomic_uint_fast64_t total_matches;
    uint32_t sol_W1[16];
} p2_ctx_t;

typedef struct { p2_ctx_t *C; int tid; } p2_arg_t;

static inline uint32_t p2_fwd_q15_scalar(uint32_t q15, const p2_ctx_t *C,
                                         uint32_t *q24_o, uint32_t *q25_o, uint32_t *q26_o, uint32_t *q27_o) {
    uint32_t q12 = 0u, q13 = 0xFFFFFFFFu, q14 = C->q14;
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
    if (q24_o) *q24_o = q24;
    if (q25_o) *q25_o = q25;
    if (q26_o) *q26_o = q26;
    if (q27_o) *q27_o = q27;
    return q24 + MAJ_fn(q27, q26, q25) + K2;
}

static inline uint32_t p2_bwd_w3_scalar(uint32_t w3, const p2_ctx_t *C,
                                        uint32_t *q28_o, uint32_t *q29_o, uint32_t *q30_o, uint32_t *q31_o) {
    uint32_t q43 = C->Q43, q42 = C->Q42, q41 = C->Q41;
    uint32_t q40 = C->C40_base - w3;
    uint32_t q39 = rotr32(q43, 15) - H_fn(q42, q41, q40) - 1u - K3;
    uint32_t q38 = rotr32(q42, 11) - H_fn(q41, q40, q39) - 0xFFFFFFFFu - K3;
    uint32_t q37 = rotr32(q41,  9) - H_fn(q40, q39, q38) - 1u - K3;
    uint32_t q36 = rotr32(q40,  3) - H_fn(q39, q38, q37) - C->w1 - K3;
    uint32_t q35 = rotr32(q39, 15) - H_fn(q38, q37, q36) - C->w14 - K3;
    uint32_t q34 = rotr32(q38, 11) - H_fn(q37, q36, q35) - 0xFFFFFFFFu - K3;
    uint32_t q33 = rotr32(q37,  9) - H_fn(q36, q35, q34) - 0u - K3;
    uint32_t q32 = rotr32(q36,  3) - H_fn(q35, q34, q33) - C->w2 - K3;
    uint32_t q31 = rotr32(q35, 15) - H_fn(q34, q33, q32) - 1u - K3;
    uint32_t q30 = rotr32(q34, 11) - H_fn(q33, q32, q31) - 1u - K3;
    uint32_t q29 = rotr32(q33,  9) - H_fn(q32, q31, q30) - 1u - K3;
    uint32_t q28 = rotr32(q32,  3) - H_fn(q31, q30, q29) - C->w0 - K3;
    if (q28_o) *q28_o = q28;
    if (q29_o) *q29_o = q29;
    if (q30_o) *q30_o = q30;
    if (q31_o) *q31_o = q31;
    return rotr32(q28, 3) - w3;
}

static void *p2_pass_q15_worker(void *arg) {
    p2_arg_t *A = (p2_arg_t *)arg;
    p2_ctx_t *C = A->C;
    int tid = A->tid;
    int sshift = 32 - C->slice_bits, bshift = sshift - 8;
    uint32_t want = (uint32_t)C->slice_id;
    size_t cap = C->per_tb_cap;
    uint64_t total = 1ULL << 32;
    uint64_t lo = (total * (uint64_t)tid) / (uint64_t)C->nthreads;
    uint64_t hi = (total * (uint64_t)(tid + 1)) / (uint64_t)C->nthreads;

#if USE_NEON
    uint32x4_t vq13 = vdupq_n_u32(0xFFFFFFFFu), vq14 = vdupq_n_u32(C->q14);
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
    uint32x4_t vc26 = vdupq_n_u32(K2);
    uint32x4_t vc27 = vdupq_n_u32(C->w14 + K2);
    uint32x4_t vK2  = vdupq_n_u32(K2);
    const uint32_t la[4] = {0, 1, 2, 3};
    uint32x4_t vla = vld1q_u32(la);

    uint64_t idx = lo;
    for (; idx + 4 <= hi; idx += 4) {
        uint32x4_t vq15 = vaddq_u32(vdupq_n_u32((uint32_t)idx), vla);
        uint32x4_t vq16 = vrotl32(vaddq_u32(vMAJ(vq15, vq14, vq13), vc16), 3);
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
        uint32x4_t vrhs = vaddq_u32(vaddq_u32(vq24, vMAJ(vq27, vq26, vq25)), vK2);

        uint32_t rk[4];
        vst1q_u32(rk, vrhs);
        for (int k = 0; k < 4; k++) {
            if ((rk[k] >> sshift) == want) {
                int bk = (int)((rk[k] >> bshift) & 0xFFu);
                size_t c = C->q15_cnt[tid][bk];
                if (c < cap) {
                    tb_ptr(C->q15_slab, cap, tid, bk)[c] = (pair_t){ rk[k], (uint32_t)idx + (uint32_t)k };
                    C->q15_cnt[tid][bk] = c + 1;
                }
            }
        }
    }
    for (; idx < hi; idx++) {
        uint32_t rhs = p2_fwd_q15_scalar((uint32_t)idx, C, NULL, NULL, NULL, NULL);
        if ((rhs >> sshift) == want) {
            int bk = (int)((rhs >> bshift) & 0xFFu);
            size_t c = C->q15_cnt[tid][bk];
            if (c < cap) {
                tb_ptr(C->q15_slab, cap, tid, bk)[c] = (pair_t){ rhs, (uint32_t)idx };
                C->q15_cnt[tid][bk] = c + 1;
            }
        }
    }
#else
    for (uint64_t idx = lo; idx < hi; idx++) {
        uint32_t rhs = p2_fwd_q15_scalar((uint32_t)idx, C, NULL, NULL, NULL, NULL);
        if ((rhs >> sshift) == want) {
            int bk = (int)((rhs >> bshift) & 0xFFu);
            size_t c = C->q15_cnt[tid][bk];
            if (c < cap) {
                tb_ptr(C->q15_slab, cap, tid, bk)[c] = (pair_t){ rhs, (uint32_t)idx };
                C->q15_cnt[tid][bk] = c + 1;
            }
        }
    }
#endif
    return NULL;
}

static void *p2_pass_w3_worker(void *arg) {
    p2_arg_t *A = (p2_arg_t *)arg;
    p2_ctx_t *C = A->C;
    int tid = A->tid;
    int sshift = 32 - C->slice_bits, bshift = sshift - 8;
    uint32_t want = (uint32_t)C->slice_id;
    size_t cap = C->per_tb_cap;
    uint64_t total = 1ULL << 32;
    uint64_t lo = (total * (uint64_t)tid) / (uint64_t)C->nthreads;
    uint64_t hi = (total * (uint64_t)(tid + 1)) / (uint64_t)C->nthreads;

#if USE_NEON
    uint32x4_t vQ41 = vdupq_n_u32(C->Q41);
    uint32x4_t vC40 = vdupq_n_u32(C->C40_base);
    uint32x4_t v42x41 = vdupq_n_u32(C->Q42 ^ C->Q41);
    uint32x4_t vr43 = vdupq_n_u32(rotr32(C->Q43, 15) - (1u + K3));
    uint32x4_t vr42 = vdupq_n_u32(rotr32(C->Q42, 11) - (0xFFFFFFFFu + K3));
    uint32x4_t vr41 = vdupq_n_u32(rotr32(C->Q41,  9) - (1u + K3));
    uint32x4_t vw36 = vdupq_n_u32(C->w1 + K3);
    uint32x4_t vw35 = vdupq_n_u32(C->w14 + K3);
    uint32x4_t vw34 = vdupq_n_u32(0xFFFFFFFFu + K3);
    uint32x4_t vw33 = vdupq_n_u32(K3);
    uint32x4_t vw32 = vdupq_n_u32(C->w2 + K3);
    uint32x4_t vw31 = vdupq_n_u32(1u + K3);
    uint32x4_t vw30 = vdupq_n_u32(1u + K3);
    uint32x4_t vw29 = vdupq_n_u32(1u + K3);
    uint32x4_t vw28 = vdupq_n_u32(C->w0 + K3);
    const uint32_t la[4] = {0, 1, 2, 3};
    uint32x4_t vla = vld1q_u32(la);

    uint64_t idx = lo;
    for (; idx + 4 <= hi; idx += 4) {
        uint32x4_t vw3 = vaddq_u32(vdupq_n_u32((uint32_t)idx), vla);
        uint32x4_t q40 = vsubq_u32(vC40, vw3);
        uint32x4_t q39 = vsubq_u32(vr43, veorq_u32(v42x41, q40));
        uint32x4_t q38 = vsubq_u32(vr42, vH(vQ41, q40, q39));
        uint32x4_t q37 = vsubq_u32(vr41, vH(q40, q39, q38));
        uint32x4_t q36 = vsubq_u32(vsubq_u32(vrotr32(q40,  3), vH(q39, q38, q37)), vw36);
        uint32x4_t q35 = vsubq_u32(vsubq_u32(vrotr32(q39, 15), vH(q38, q37, q36)), vw35);
        uint32x4_t q34 = vsubq_u32(vsubq_u32(vrotr32(q38, 11), vH(q37, q36, q35)), vw34);
        uint32x4_t q33 = vsubq_u32(vsubq_u32(vrotr32(q37,  9), vH(q36, q35, q34)), vw33);
        uint32x4_t q32 = vsubq_u32(vsubq_u32(vrotr32(q36,  3), vH(q35, q34, q33)), vw32);
        uint32x4_t q31 = vsubq_u32(vsubq_u32(vrotr32(q35, 15), vH(q34, q33, q32)), vw31);
        uint32x4_t q30 = vsubq_u32(vsubq_u32(vrotr32(q34, 11), vH(q33, q32, q31)), vw30);
        uint32x4_t q29 = vsubq_u32(vsubq_u32(vrotr32(q33,  9), vH(q32, q31, q30)), vw29);
        uint32x4_t q28 = vsubq_u32(vsubq_u32(vrotr32(q32,  3), vH(q31, q30, q29)), vw28);
        uint32x4_t vlhs = vsubq_u32(vrotr32(q28, 3), vw3);

        uint32_t rk[4];
        vst1q_u32(rk, vlhs);
        for (int k = 0; k < 4; k++) {
            if ((rk[k] >> sshift) == want) {
                int bk = (int)((rk[k] >> bshift) & 0xFFu);
                size_t c = C->w3_cnt[tid][bk];
                if (c < cap) {
                    tb_ptr(C->w3_slab, cap, tid, bk)[c] = (pair_t){ rk[k], (uint32_t)idx + (uint32_t)k };
                    C->w3_cnt[tid][bk] = c + 1;
                }
            }
        }
    }
    for (; idx < hi; idx++) {
        uint32_t lhs = p2_bwd_w3_scalar((uint32_t)idx, C, NULL, NULL, NULL, NULL);
        if ((lhs >> sshift) == want) {
            int bk = (int)((lhs >> bshift) & 0xFFu);
            size_t c = C->w3_cnt[tid][bk];
            if (c < cap) {
                tb_ptr(C->w3_slab, cap, tid, bk)[c] = (pair_t){ lhs, (uint32_t)idx };
                C->w3_cnt[tid][bk] = c + 1;
            }
        }
    }
#else
    for (uint64_t idx = lo; idx < hi; idx++) {
        uint32_t lhs = p2_bwd_w3_scalar((uint32_t)idx, C, NULL, NULL, NULL, NULL);
        if ((lhs >> sshift) == want) {
            int bk = (int)((lhs >> bshift) & 0xFFu);
            size_t c = C->w3_cnt[tid][bk];
            if (c < cap) {
                tb_ptr(C->w3_slab, cap, tid, bk)[c] = (pair_t){ lhs, (uint32_t)idx };
                C->w3_cnt[tid][bk] = c + 1;
            }
        }
    }
#endif
    return NULL;
}

static void *p2_join_worker(void *arg) {
    p2_arg_t *A = (p2_arg_t *)arg;
    p2_ctx_t *C = A->C;
    int tid = A->tid;
    uint64_t local_matches = 0;
    size_t cap = C->per_tb_cap;

    size_t tbits = (size_t)(25 - C->slice_bits);
    if (tbits < 18) tbits = 18;
    size_t tsize = 1ULL << tbits;
    uint32_t tmask = (uint32_t)(tsize - 1);
    uint32_t *ht_key = (uint32_t *)malloc(tsize * sizeof(uint32_t));
    uint32_t *ht_val = (uint32_t *)malloc(tsize * sizeof(uint32_t));
    uint8_t  *ht_occ = (uint8_t  *)malloc(tsize);
    if (!ht_key || !ht_val || !ht_occ) { fprintf(stderr, "OOM p2 ht\n"); exit(1); }

    uint32_t b0 = MD4_IV[1];
    for (int bk = tid; bk < NBUCK; bk += C->nthreads) {
        if (atomic_load_explicit(&C->found, memory_order_relaxed)) break;
        memset(ht_occ, 0, tsize);
        for (int t = 0; t < C->nthreads; t++) {
            const pair_t *arr = tb_ptr(C->q15_slab, cap, t, bk);
            size_t n = C->q15_cnt[t][bk];
            for (size_t i = 0; i < n; i++) {
                uint32_t k = arr[i].key;
                uint32_t h = (k * 0x9E3779B1u) >> (32 - tbits);
                while (ht_occ[h]) h = (h + 1u) & tmask;
                ht_occ[h] = 1; ht_key[h] = k; ht_val[h] = arr[i].val;
            }
        }
        for (int t = 0; t < C->nthreads; t++) {
            if (atomic_load_explicit(&C->found, memory_order_relaxed)) break;
            const pair_t *arr = tb_ptr(C->w3_slab, cap, t, bk);
            size_t n = C->w3_cnt[t][bk];
            for (size_t i = 0; i < n; i++) {
                uint32_t k = arr[i].key;
                uint32_t h = (k * 0x9E3779B1u) >> (32 - tbits);
                while (ht_occ[h]) {
                    if (ht_key[h] == k) {
                        local_matches++;
                        uint32_t q15 = ht_val[h], w3 = arr[i].val;
                        uint32_t q24, q25, q26, q27, q28, q29, q30, q31;
                        (void)p2_fwd_q15_scalar(q15, C, &q24, &q25, &q26, &q27);
                        (void)p2_bwd_w3_scalar(w3, C, &q28, &q29, &q30, &q31);
                        uint32_t w7  = rotr32(q29, 5)  - q25 - MAJ_fn(q28, q27, q26) - K2;
                        uint32_t w11 = rotr32(q30, 9)  - q26 - MAJ_fn(q29, q28, q27) - K2;
                        uint32_t w15 = rotr32(q31, 13) - q27 - MAJ_fn(q30, q29, q28) - K2;
                        uint32_t q3  = rotl32(b0 + 0xFFFFFFFFu + w3, 19);
                        uint32_t q7  = rotl32(q3 + 0xFFFFFFFFu + w7, 19);
                        uint32_t q11 = rotl32(q7 + 0xFFFFFFFFu + w11, 19);
                        if (w15 == rotr32(q15, 19) - q11 - C->q14) {
                            uint32_t W1[16] = {
                                C->w0, C->w1, C->w2, w3, 1u, 0xFFFFFFFFu, 0xFFFFFFFFu, w7,
                                1u, 1u, 0u, w11, 1u, 1u, C->w14, w15
                            };
                            uint32_t chk[4];
                            md4_compress_rolling_ref(W1, 45, MD4_IV, chk);
                            if (memcmp(chk, C->target, 16) == 0) {
                                int exp = 0;
                                if (atomic_compare_exchange_strong(&C->found, &exp, 1)) {
                                    memcpy(C->sol_W1, W1, sizeof W1);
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

static int solve_phase2_m1(const uint32_t cv1[4], int nthreads, int slice_bits,
                           int max_rounds, uint32_t seed, uint32_t out_W1[16]) {
    p2_ctx_t C;
    memset(&C, 0, sizeof C);
    C.nthreads = nthreads;
    C.slice_bits = slice_bits;
    memcpy(C.target, cv1, 16);

    C.w0 = 0xFFFFFFFFu - MD4_IV[0] - F_fn(MD4_IV[1], MD4_IV[2], MD4_IV[3]);
    C.w1 = 0u - MD4_IV[3] - F_fn(0xFFFFFFFFu, MD4_IV[1], MD4_IV[2]);
    C.w2 = 0u - MD4_IV[2] - F_fn(0u, 0xFFFFFFFFu, MD4_IV[1]);
    C.Q41 = cv1[0] - MD4_IV[0];
    C.Q44 = cv1[1] - MD4_IV[1];
    C.Q43 = cv1[2] - MD4_IV[2];
    C.Q42 = cv1[3] - MD4_IV[3];
    C.C40_base = rotr32(C.Q44, 3) - H_fn(C.Q43, C.Q42, C.Q41) - K3;

    int nslices = 1 << slice_bits;
    size_t avg_per_tb = ((size_t)1ULL << 32) / ((size_t)nslices * NBUCK * (size_t)nthreads);
    C.per_tb_cap = avg_per_tb + avg_per_tb / 4 + 4096;
    size_t slab_pairs = (size_t)nthreads * NBUCK * C.per_tb_cap;
    C.q15_slab = (pair_t *)malloc(slab_pairs * sizeof(pair_t));
    C.w3_slab  = (pair_t *)malloc(slab_pairs * sizeof(pair_t));
    if (!C.q15_slab || !C.w3_slab) { fprintf(stderr, "OOM p2 slabs\n"); exit(1); }

    pthread_t th[MAX_THR];
    p2_arg_t args[MAX_THR];
    double t0 = now_sec();

    for (int rnd = 0; rnd < max_rounds && !atomic_load(&C.found); rnd++) {
        C.q14 = 0x13579BDFu + ((uint32_t)rnd + seed) * 0x9E3779B9u;
        C.w14 = rotr32(C.q14, 11) + 1u;

        for (int sl = 0; sl < nslices && !atomic_load(&C.found); sl++) {
            C.slice_id = sl;
            memset(C.q15_cnt, 0, sizeof C.q15_cnt);
            memset(C.w3_cnt,  0, sizeof C.w3_cnt);
            double ts = now_sec();
            for (int t = 0; t < nthreads; t++) {
                args[t] = (p2_arg_t){ &C, t };
                pthread_create(&th[t], NULL, p2_pass_q15_worker, &args[t]);
            }
            for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
            double t1 = now_sec();
            for (int t = 0; t < nthreads; t++) pthread_create(&th[t], NULL, p2_pass_w3_worker, &args[t]);
            for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
            double t2 = now_sec();
            for (int t = 0; t < nthreads; t++) pthread_create(&th[t], NULL, p2_join_worker, &args[t]);
            for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
            double t3 = now_sec();

            fprintf(stderr, "[Phase2 M1] rnd=%d sl=%d/%d  q15=%.2fs w3=%.2fs join=%.2fs  matches=%.3fB  elapsed=%.2fs\n",
                    rnd, sl + 1, nslices, t1 - ts, t2 - t1, t3 - t2,
                    (double)atomic_load(&C.total_matches) * 1e-9, t3 - t0);
        }
    }
    free(C.q15_slab);
    free(C.w3_slab);
    if (atomic_load(&C.found)) {
        memcpy(out_W1, C.sol_W1, 64);
        return 1;
    }
    return 0;
}

/* ============================================================================
 * CLI & Self-Test
 * ============================================================================ */
static int parse_hex32(const char *s, uint32_t out[4]) {
    if (strlen(s) != 32) return 0;
    uint8_t b[16];
    for (int i = 0; i < 16; i++) {
        unsigned v = 0;
        if (sscanf(s + 2 * i, "%2x", &v) != 1) return 0;
        b[i] = (uint8_t)v;
    }
    for (int i = 0; i < 4; i++) {
        out[i] = (uint32_t)b[4 * i] | ((uint32_t)b[4 * i + 1] << 8) |
                 ((uint32_t)b[4 * i + 2] << 16) | ((uint32_t)b[4 * i + 3] << 24);
    }
    return 1;
}

static int self_test(void) {
    /* 1. Full 48-step RFC 1320 vector "abc" -> a448017aaf21d8525fc10ae87aa6729d */
    uint32_t out[4], want[4];
    md4_padded_ref((const uint8_t *)"abc", 3, 48, out);
    parse_hex32("a448017aaf21d8525fc10ae87aa6729d", want);
    if (memcmp(out, want, 16) != 0) {
        fprintf(stderr, "SELF-TEST FAILED: RFC 1320 'abc' mismatch\n");
        return 1;
    }
    /* 2. Planted Phase-1 G45W-PAD MITM algebraic identity test */
    p1_ctx_t C;
    memset(&C, 0, sizeof C);
    C.a0 = 0x01234567u; C.c0 = 0xFEDCBA98u;
    C.w0 = 0u - C.a0 - C.c0;
    C.w1 = 0xFFFFFFFFu - C.c0 - C.c0;
    C.w2 = 0xFFFFFFFFu - C.c0;
    uint32_t b0 = 0x13579BDFu, q3 = 0x2468ACE0u, q7 = 0xCAFEBABEu, q11 = 0xDEADBEEFu & ~0x40u;
    uint32_t q15 = rotl32(q11 + C14_13, 19);
    uint32_t w3 = rotr32(q3, 19) - b0 - 0xFFFFFFFFu;
    uint32_t w7 = rotr32(q7, 19) - q3 - 0xFFFFFFFFu;
    uint32_t w11 = rotr32(q11, 19) - q7 - 0xFFFFFFFFu;
    uint32_t W2[16] = { C.w0, C.w1, C.w2, w3, 1u, 1u, 0u, w7, 1u, 1u, 0u, w11, 1u, W13_PAD, W14_PAD, 0u };
    uint32_t cv1[4] = { C.a0, b0, C.c0, C.c0 };
    md4_compress_rolling_ref(W2, 45, cv1, C.target);
    C.Q41 = C.target[0] - C.a0;
    C.Q42 = C.target[3] - C.c0;
    C.Q43 = C.target[2] - C.c0;
    uint32_t q44 = C.target[1] - b0;
    uint32_t q40 = rotr32(q44, 3) - H_fn(C.Q43, C.Q42, C.Q41) - w3 - K3;
    uint32_t q24, q25, q26, q28, q29, q30;
    uint32_t q27f = p1_fwd_q15_scalar(q15, &C, &q24, &q25, &q26);
    uint32_t q27b = p1_bwd_q40_scalar(q40, &C, &q28, &q29, &q30);
    uint32_t w11_r = rotr32(q30, 9) - q26 - MAJ_fn(q29, q28, q27f) - K2;
    uint32_t w7_r  = rotr32(q29, 5) - q25 - MAJ_fn(q28, q27f, q26) - K2;
    uint32_t w3_r  = rotr32(q28, 3) - q24 - MAJ_fn(q27f, q26, q25) - K2;
    if (q27f != q27b || w3_r != w3 || w7_r != w7 || w11_r != w11) {
        fprintf(stderr, "SELF-TEST FAILED: G45W-PAD planted identity mismatch\n");
        return 1;
    }
    printf("md4_padded_n45 self-test OK (RFC 1320 + G45W-PAD planted MITM verified, NEON=%d)\n", USE_NEON);
    return 0;
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--self-test") == 0) return self_test();
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <target_32hex> [threads=8] [slice_bits=4] [max_rounds=16] [seed=0]\n", argv[0]);
        fprintf(stderr, "       %s --self-test\n", argv[0]);
        return 1;
    }
    uint32_t target[4];
    if (!parse_hex32(argv[1], target)) {
        fprintf(stderr, "invalid 32-hex target\n");
        return 1;
    }
    int nthreads = (argc > 2) ? atoi(argv[2]) : 8;
    int slice_bits = (argc > 3) ? atoi(argv[3]) : 4;
    int max_rounds = (argc > 4) ? atoi(argv[4]) : 16;
    uint32_t seed = (argc > 5) ? (uint32_t)strtoul(argv[5], NULL, 0) : 0u;
    if (nthreads < 1) nthreads = 1;
    if (nthreads > MAX_THR) nthreads = MAX_THR;

    uint32_t cv1[4], W2[16], W1[16];
    double t0 = now_sec();
    if (!solve_phase1_m2(target, nthreads, slice_bits, max_rounds, seed, cv1, W2)) {
        fprintf(stderr, "Phase 1 (Block 2) failed after %d rounds\n", max_rounds);
        return 2;
    }
    double t1 = now_sec();
    fprintf(stderr, "Phase 1 solved in %.3fs -> CV1=%08x %08x %08x %08x\n",
            t1 - t0, cv1[0], cv1[1], cv1[2], cv1[3]);

    if (!solve_phase2_m1(cv1, nthreads, slice_bits, max_rounds, seed, W1)) {
        fprintf(stderr, "Phase 2 (Block 1) failed after %d rounds\n", max_rounds);
        return 3;
    }
    double t2 = now_sec();

    /* Assemble 119-byte message (little-endian words) */
    uint8_t msg[119];
    for (int i = 0; i < 16; i++) {
        msg[4 * i + 0] = (uint8_t)(W1[i]);
        msg[4 * i + 1] = (uint8_t)(W1[i] >> 8);
        msg[4 * i + 2] = (uint8_t)(W1[i] >> 16);
        msg[4 * i + 3] = (uint8_t)(W1[i] >> 24);
    }
    for (int i = 0; i < 13; i++) {
        msg[64 + 4 * i + 0] = (uint8_t)(W2[i]);
        msg[64 + 4 * i + 1] = (uint8_t)(W2[i] >> 8);
        msg[64 + 4 * i + 2] = (uint8_t)(W2[i] >> 16);
        msg[64 + 4 * i + 3] = (uint8_t)(W2[i] >> 24);
    }
    msg[64 + 52] = (uint8_t)(W2[13]);
    msg[64 + 53] = (uint8_t)(W2[13] >> 8);
    msg[64 + 54] = (uint8_t)(W2[13] >> 16);

    uint32_t full_out[4];
    md4_padded_ref(msg, 119, 45, full_out);
    if (memcmp(full_out, target, 16) != 0) {
        fprintf(stderr, "INTERNAL VERIFY ERROR!\n");
        return 4;
    }

    printf("TARGET=%s\n", argv[1]);
    printf("MSG119=");
    for (int i = 0; i < 119; i++) printf("%02x", msg[i]);
    printf("\nTIME_S=%.3f (P1=%.3fs P2=%.3fs)\n", t2 - t0, t1 - t0, t2 - t1);
    return 0;
}
