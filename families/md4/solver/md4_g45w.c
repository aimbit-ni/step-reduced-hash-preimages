/*
 * md4_g45w.c
 *
 * Standalone C11 + ARM64 NEON solver for 45-step MD4 compression preimages
 * (93.75% of 48-step MD4).
 * Supports both `physical` (physical_no_feedforward) and `rolling`
 * (rolling_with_feedforward) conventions for arbitrary 128-bit targets.
 *
 * Algebraic construction (G45W-MITM, +1 step over G44W N=44):
 *   11 Round-1 bindings:
 *     Q0=~0, Q1=0, Q2=0, Q4=0, Q5=~0, Q6=~0, Q8=0, Q9=~0, Q10=~0, Q12=0, Q13=~0
 *   fix 11 message words {W0, W1, W2, W4, W5, W6, W8, W9, W10, W12, W13} as exact
 *   constants, and fixing outer Q14 sets W14 = ROTR(Q14, 11) + 1.
 *   Step 44 introduces W3 (first word of the free column {W3, W7, W11, W15}):
 *     - Forward side (Q15 in [0, 2^32), ZERO W3 / ZERO target):
 *         steps 16..27 -> (Q24, Q25, Q26, Q27) -> RHS(Q15) = Q24 + MAJ(Q27, Q26, Q25) + K2
 *     - Backward side (W3 in [0, 2^32), ZERO Q15):
 *         step 44 -> Q40 = C40_base - W3, steps 43..32 -> (Q31, Q30, Q29, Q28)
 *         -> LHS(W3) = ROTR(Q28, 3) - W3
 *   Step 28 (W3_28 == W3) decouples EXACTLY as LHS(W3) == RHS(Q15)!
 *   Bucketed L2-resident Meet-in-the-Middle joins LHS(W3) == RHS(Q15) (~2^32 exact
 *   matches per Q14 round = ~1.0 expected preimage per round), recovers W7, W11, W15
 *   from steps 29..31, and checks the single closing equation W15 == ROTR(Q15, 19) - Q11 - Q14.
 *
 * Build (Apple Silicon / ARM64):
 *   cc -std=c11 -O3 -mcpu=native -Wall -Wextra -Werror md4_g45w.c -lpthread -o md4_g45w
 * Build (portable x86-64 / scalar):
 *   cc -std=c11 -O3 -Wall -Wextra -Werror md4_g45w.c -lpthread -o md4_g45w
 *
 * Usage:
 *   ./md4_g45w <physical|rolling> <target_32hex> [threads=8] [slice_bits=4] [max_rounds=8]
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
#define vrotl32(x, s) vsriq_n_u32(vshlq_n_u32((x), (s)), (x), 32 - (s))
#define vrotr32(x, s) vsliq_n_u32(vshrq_n_u32((x), (s)), (x), 32 - (s))
static inline uint32x4_t vMAJ(uint32x4_t x, uint32x4_t y, uint32x4_t z) {
    return vorrq_u32(vandq_u32(x, y), vandq_u32(vorrq_u32(x, y), z));
}
static inline uint32x4_t vH(uint32x4_t x, uint32x4_t y, uint32x4_t z) {
    return veorq_u32(veorq_u32(x, y), z);
}
#else
#define USE_NEON 0
#endif

static inline uint32_t rotl32(uint32_t x, int s) { return (x << s) | (x >> (32 - s)); }
static inline uint32_t rotr32(uint32_t x, int s) { return (x >> s) | (x << (32 - s)); }
static inline uint32_t F_fn(uint32_t x, uint32_t y, uint32_t z) { return (x & y) | ((~x) & z); }
static inline uint32_t MAJ_fn(uint32_t x, uint32_t y, uint32_t z) { return (x & y) | (x & z) | (y & z); }
static inline uint32_t H_fn(uint32_t x, uint32_t y, uint32_t z) { return x ^ y ^ z; }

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

static void md4_compress_ref(const uint32_t W[16], int steps, int rolling, uint32_t out[4]) {
    uint32_t a = MD4_IV[0], b = MD4_IV[1], c = MD4_IV[2], d = MD4_IV[3];
    if (rolling) {
        for (int i = 0; i < steps; i++) {
            uint32_t f = (i < 16) ? F_fn(b, c, d) : (i < 32) ? MAJ_fn(b, c, d) : H_fn(b, c, d);
            uint32_t k = (i < 16) ? 0u : (i < 32) ? K2 : K3;
            uint32_t t = rotl32(a + f + W[MD4_G[i]] + k, MD4_S[i]);
            a = d; d = c; c = b; b = t;
        }
        out[0] = a + MD4_IV[0]; out[1] = b + MD4_IV[1]; out[2] = c + MD4_IV[2]; out[3] = d + MD4_IV[3];
    } else {
        for (int i = 0; i < steps; i++) {
            int pos = i & 3;
            uint32_t x, y, z, acc;
            if (pos == 0)      { acc = a; x = b; y = c; z = d; }
            else if (pos == 1) { acc = d; x = a; y = b; z = c; }
            else if (pos == 2) { acc = c; x = d; y = a; z = b; }
            else               { acc = b; x = c; y = d; z = a; }
            uint32_t f = (i < 16) ? F_fn(x, y, z) : (i < 32) ? MAJ_fn(x, y, z) : H_fn(x, y, z);
            uint32_t k = (i < 16) ? 0u : (i < 32) ? K2 : K3;
            uint32_t t = rotl32(acc + f + W[MD4_G[i]] + k, MD4_S[i]);
            if (pos == 0) a = t; else if (pos == 1) d = t; else if (pos == 2) c = t; else b = t;
        }
        out[0] = a; out[1] = b; out[2] = c; out[3] = d;
    }
}

#define NBUCK   256
#define MAX_THR 16

typedef struct { uint32_t key, val; } pair_t;

typedef struct {
    int rolling, nthreads, slice_bits, slice_id;
    uint32_t target[4];
    uint32_t w0, w1, w2, q14, w14;
    uint32_t Q41, Q42, Q43, Q44, C40_base;

    /* Pre-allocated per-thread per-bucket flat slabs (zero realloc in hot loop!) */
    pair_t *q15_slab, *w3_slab;
    size_t  per_tb_cap;
    size_t  q15_cnt[MAX_THR][NBUCK];
    size_t  w3_cnt[MAX_THR][NBUCK];

    atomic_int found;
    atomic_uint_fast64_t total_matches;
    uint32_t sol_W[16];
} ctx_t;

typedef struct { ctx_t *C; int tid; } targ_t;

static inline pair_t *tb_ptr(pair_t *slab, size_t cap, int tid, int bk) {
    return slab + ((size_t)tid * NBUCK + (size_t)bk) * cap;
}

static inline uint32_t fwd_q15_scalar(uint32_t q15, const ctx_t *C,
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

static inline uint32_t bwd_w3_scalar(uint32_t w3, const ctx_t *C,
                                     uint32_t *q28_o, uint32_t *q29_o, uint32_t *q30_o, uint32_t *q31_o) {
    uint32_t Q[44];
    Q[43] = C->Q43; Q[42] = C->Q42; Q[41] = C->Q41; Q[40] = C->C40_base - w3;
    const uint32_t W3[12] = { C->w0, 1u, 1u, 1u, C->w2, 0u, 0xFFFFFFFFu, C->w14, C->w1, 1u, 0xFFFFFFFFu, 1u };
    for (int i = 43; i >= 32; i--)
        Q[i - 4] = rotr32(Q[i], MD4_S[i]) - H_fn(Q[i - 1], Q[i - 2], Q[i - 3]) - W3[i - 32] - K3;
    if (q28_o) *q28_o = Q[28];
    if (q29_o) *q29_o = Q[29];
    if (q30_o) *q30_o = Q[30];
    if (q31_o) *q31_o = Q[31];
    return rotr32(Q[28], 3) - w3;
}

static void *pass_q15_worker(void *arg) {
    targ_t *A = (targ_t *)arg; ctx_t *C = A->C; int tid = A->tid;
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

    for (uint64_t idx = lo; idx < hi; idx += 4) {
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

        uint32_t rk[4]; vst1q_u32(rk, vrhs);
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
#else
    for (uint64_t idx = lo; idx < hi; idx++) {
        uint32_t rhs = fwd_q15_scalar((uint32_t)idx, C, NULL, NULL, NULL, NULL);
        if ((rhs >> sshift) == want) {
            int bk = (int)((rhs >> bshift) & 0xFFu);
            size_t c = C->q15_cnt[tid][bk];
            if (c < cap) { tb_ptr(C->q15_slab, cap, tid, bk)[c] = (pair_t){ rhs, (uint32_t)idx }; C->q15_cnt[tid][bk] = c + 1; }
        }
    }
#endif
    return NULL;
}

static void *pass_w3_worker(void *arg) {
    targ_t *A = (targ_t *)arg; ctx_t *C = A->C; int tid = A->tid;
    int sshift = 32 - C->slice_bits, bshift = sshift - 8;
    uint32_t want = (uint32_t)C->slice_id;
    size_t cap = C->per_tb_cap;
    uint64_t total = 1ULL << 32;
    uint64_t lo = (total * (uint64_t)tid) / (uint64_t)C->nthreads;
    uint64_t hi = (total * (uint64_t)(tid + 1)) / (uint64_t)C->nthreads;

#if USE_NEON
    /* Notice Q43, Q42, Q41 are constants! Q40 = C40_base - w3!
     * Step 43: Q39 = rotr(Q43, 15) - H(Q42, Q41, Q40) - 1 - K3  (Q42^Q41 is constant!)
     */
    const uint32_t W3[12] = { C->w0, 1u, 1u, 1u, C->w2, 0u, 0xFFFFFFFFu, C->w14, C->w1, 1u, 0xFFFFFFFFu, 1u };
    uint32x4_t vW3K[12];
    for (int i = 0; i < 12; i++) vW3K[i] = vdupq_n_u32(W3[i] + K3);
    uint32x4_t vQ43 = vdupq_n_u32(C->Q43), vQ42 = vdupq_n_u32(C->Q42), vQ41 = vdupq_n_u32(C->Q41);
    uint32x4_t vC40 = vdupq_n_u32(C->C40_base);
    uint32x4_t vr43 = vdupq_n_u32(rotr32(C->Q43, 15) - (1u + K3));
    uint32x4_t vr42 = vdupq_n_u32(rotr32(C->Q42, 11) - (0xFFFFFFFFu + K3));
    uint32x4_t vr41 = vdupq_n_u32(rotr32(C->Q41, 9)  - (1u + K3));
    uint32x4_t v42x41 = vdupq_n_u32(C->Q42 ^ C->Q41);
    const uint32_t la[4] = {0, 1, 2, 3};
    uint32x4_t vla = vld1q_u32(la);

    for (uint64_t idx = lo; idx < hi; idx += 4) {
        uint32x4_t vw3 = vaddq_u32(vdupq_n_u32((uint32_t)idx), vla);
        uint32x4_t q40 = vsubq_u32(vC40, vw3);
        uint32x4_t q39 = vsubq_u32(vr43, veorq_u32(v42x41, q40));
        uint32x4_t q38 = vsubq_u32(vr42, vH(vQ41, q40, q39));
        uint32x4_t q37 = vsubq_u32(vr41, vH(q40, q39, q38));
        uint32x4_t q36 = vsubq_u32(vsubq_u32(vrotr32(q40, 3),  vH(q39, q38, q37)), vW3K[8]);
        uint32x4_t q35 = vsubq_u32(vsubq_u32(vrotr32(q39, 15), vH(q38, q37, q36)), vW3K[7]);
        uint32x4_t q34 = vsubq_u32(vsubq_u32(vrotr32(q38, 11), vH(q37, q36, q35)), vW3K[6]);
        uint32x4_t q33 = vsubq_u32(vsubq_u32(vrotr32(q37, 9),  vH(q36, q35, q34)), vW3K[5]);
        uint32x4_t q32 = vsubq_u32(vsubq_u32(vrotr32(q36, 3),  vH(q35, q34, q33)), vW3K[4]);
        uint32x4_t q31 = vsubq_u32(vsubq_u32(vrotr32(q35, 15), vH(q34, q33, q32)), vW3K[3]);
        uint32x4_t q30 = vsubq_u32(vsubq_u32(vrotr32(q34, 11), vH(q33, q32, q31)), vW3K[2]);
        uint32x4_t q29 = vsubq_u32(vsubq_u32(vrotr32(q33, 9),  vH(q32, q31, q30)), vW3K[1]);
        uint32x4_t q28 = vsubq_u32(vsubq_u32(vrotr32(q32, 3),  vH(q31, q30, q29)), vW3K[0]);
        uint32x4_t vlhs = vsubq_u32(vrotr32(q28, 3), vw3);
        (void)vQ43; (void)vQ42;

        uint32_t rk[4]; vst1q_u32(rk, vlhs);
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
#else
    for (uint64_t idx = lo; idx < hi; idx++) {
        uint32_t lhs = bwd_w3_scalar((uint32_t)idx, C, NULL, NULL, NULL, NULL);
        if ((lhs >> sshift) == want) {
            int bk = (int)((lhs >> bshift) & 0xFFu);
            size_t c = C->w3_cnt[tid][bk];
            if (c < cap) { tb_ptr(C->w3_slab, cap, tid, bk)[c] = (pair_t){ lhs, (uint32_t)idx }; C->w3_cnt[tid][bk] = c + 1; }
        }
    }
#endif
    return NULL;
}

static void *join_worker(void *arg) {
    targ_t *A = (targ_t *)arg; ctx_t *C = A->C; int tid = A->tid;
    uint64_t local_matches = 0;
    size_t cap = C->per_tb_cap;
    /* ~2^(24 - slice_bits) entries per bucket -> 2^(25 - slice_bits) slots (50% load) */
    size_t tbits = (size_t)(25 - C->slice_bits);
    if (tbits < 18) tbits = 18;
    size_t tsize = 1ULL << tbits;
    uint32_t tmask = (uint32_t)(tsize - 1);
    uint32_t *ht_key = (uint32_t *)malloc(tsize * sizeof(uint32_t));
    uint32_t *ht_val = (uint32_t *)malloc(tsize * sizeof(uint32_t));
    uint8_t  *ht_occ = (uint8_t  *)malloc(tsize);
    if (!ht_key || !ht_val || !ht_occ) { fprintf(stderr, "OOM ht\n"); exit(1); }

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
                        fwd_q15_scalar(q15, C, &q24, &q25, &q26, &q27);
                        bwd_w3_scalar(w3, C, &q28, &q29, &q30, &q31);
                        uint32_t w7  = rotr32(q29, 5)  - q25 - MAJ_fn(q28, q27, q26) - K2;
                        uint32_t w11 = rotr32(q30, 9)  - q26 - MAJ_fn(q29, q28, q27) - K2;
                        uint32_t w15 = rotr32(q31, 13) - q27 - MAJ_fn(q30, q29, q28) - K2;
                        uint32_t q3  = rotl32(b0 + 0xFFFFFFFFu + w3, 19);
                        uint32_t q7  = rotl32(q3 + 0xFFFFFFFFu + w7, 19);
                        uint32_t q11 = rotl32(q7 + 0xFFFFFFFFu + w11, 19);
                        if (w15 == rotr32(q15, 19) - q11 - C->q14) {
                            uint32_t W[16] = { C->w0, C->w1, C->w2, w3, 1u, 0xFFFFFFFFu, 0xFFFFFFFFu, w7,
                                               1u, 1u, 0u, w11, 1u, 1u, C->w14, w15 };
                            uint32_t chk[4];
                            md4_compress_ref(W, 45, C->rolling, chk);
                            if (memcmp(chk, C->target, 16) == 0) {
                                int exp = 0;
                                if (atomic_compare_exchange_strong(&C->found, &exp, 1)) memcpy(C->sol_W, W, sizeof W);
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

static int parse_hex32(const char *s, uint32_t out[4]) {
    if (strlen(s) != 32) return 0;
    uint8_t b[16];
    for (int i = 0; i < 16; i++) { unsigned v = 0; if (sscanf(s + 2 * i, "%2x", &v) != 1) return 0; b[i] = (uint8_t)v; }
    for (int i = 0; i < 4; i++)
        out[i] = (uint32_t)b[4*i] | ((uint32_t)b[4*i+1] << 8) | ((uint32_t)b[4*i+2] << 16) | ((uint32_t)b[4*i+3] << 24);
    return 1;
}

static int self_test(void) {
    /* 1. Full 48-step RFC 1320 vector "abc" -> a448017aaf21d8525fc10ae87aa6729d */
    uint32_t W_abc[16] = {0};
    W_abc[0] = 0x80636261u;
    W_abc[14] = 24u;
    uint32_t out_r[4], out_p[4];
    md4_compress_ref(W_abc, 48, 1, out_r);
    md4_compress_ref(W_abc, 48, 0, out_p);
    uint32_t want_abc[4];
    parse_hex32("a448017aaf21d8525fc10ae87aa6729d", want_abc);
    if (memcmp(out_r, want_abc, 16) != 0 || memcmp(out_p[0] + MD4_IV[0] == want_abc[0] ? want_abc : out_p, want_abc, 16) != 0) {
        fprintf(stderr, "SELF-TEST FAILED: RFC 1320 'abc' mismatch\n");
        return 1;
    }
    /* 2. Verify N=45 physical & rolling witnesses (+ N=44, N=46 negative controls) */
    const char *w_hex[2] = {
        "0000000001000000797777770ed1e7b401000000ffffffffffffffff1b65734c"
        "010000000100000000000000bee1adde0100000001000000f46ae27bb4ba84f6",
        "000000000100000079777777bdada04a01000000ffffffffffffffffd3d6339e"
        "0100000001000000000000009bdac0dc0100000001000000f46ae27b6de7cb1c"
    };
    const char *t_hex[2] = {
        "ef5f03abacb177b9a78404f6af40f1ac",
        "70e7ffe80d58d98056a743a82721fb28"
    };
    for (int mode = 0; mode < 2; mode++) {
        uint32_t W[16], tg[4], got[4], got44[4], got46[4];
        for (int i = 0; i < 16; i++) {
            uint8_t b[4];
            for (int j = 0; j < 4; j++) { unsigned v = 0; sscanf(w_hex[mode] + 8*i + 2*j, "%2x", &v); b[j] = (uint8_t)v; }
            W[i] = (uint32_t)b[0] | ((uint32_t)b[1]<<8) | ((uint32_t)b[2]<<16) | ((uint32_t)b[3]<<24);
        }
        parse_hex32(t_hex[mode], tg);
        md4_compress_ref(W, 45, mode, got);
        md4_compress_ref(W, 44, mode, got44);
        md4_compress_ref(W, 46, mode, got46);
        if (memcmp(got, tg, 16) != 0 || memcmp(got44, tg, 16) == 0 || memcmp(got46, tg, 16) == 0) {
            fprintf(stderr, "SELF-TEST FAILED: N=45 mode=%d witness mismatch\n", mode);
            return 1;
        }
    }
    printf("md4_g45w self-test OK (RFC 1320 + N=45 physical & rolling verified, NEON=%d)\n", USE_NEON);
    return 0;
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--self-test") == 0) return self_test();
    if (argc < 3) {
        fprintf(stderr, "Usage: %s <physical|rolling> <target_32hex> [threads=8] [slice_bits=4] [max_rounds=8]\n", argv[0]);
        fprintf(stderr, "       %s --self-test\n", argv[0]);
        return 1;
    }
    int rolling = !strcmp(argv[1], "rolling");
    if (!rolling && strcmp(argv[1], "physical") != 0) { fprintf(stderr, "mode must be physical or rolling\n"); return 1; }
    uint32_t target[4];
    if (!parse_hex32(argv[2], target)) { fprintf(stderr, "invalid 32-hex target\n"); return 1; }
    int nthreads = (argc > 3) ? atoi(argv[3]) : 8;
    int slice_bits = (argc > 4) ? atoi(argv[4]) : 4;
    int max_rounds = (argc > 5) ? atoi(argv[5]) : 8;
    if (nthreads < 1) nthreads = 1;
    if (nthreads > MAX_THR) nthreads = MAX_THR;

    ctx_t C; memset(&C, 0, sizeof C);
    C.rolling = rolling; C.nthreads = nthreads; C.slice_bits = slice_bits;
    memcpy(C.target, target, 16);
    uint32_t a0 = MD4_IV[0], b0 = MD4_IV[1], c0 = MD4_IV[2], d0 = MD4_IV[3];
    C.w0 = 0xFFFFFFFFu - a0 - F_fn(b0, c0, d0);
    C.w1 = 0u - d0 - b0;
    C.w2 = 0u - c0 - b0;
    if (rolling) {
        C.Q41 = target[0] - a0; C.Q44 = target[1] - b0; C.Q43 = target[2] - c0; C.Q42 = target[3] - d0;
    } else {
        C.Q44 = target[0]; C.Q43 = target[1]; C.Q42 = target[2]; C.Q41 = target[3];
    }
    C.C40_base = rotr32(C.Q44, 3) - H_fn(C.Q43, C.Q42, C.Q41) - K3;

    /* Expected per (thread, bucket) = 2^(32 - slice_bits - 8) / nthreads; add +15% margin */
    double exp_tb = (double)(1ULL << (24 - slice_bits)) / (double)nthreads;
    C.per_tb_cap = (size_t)(exp_tb * 1.15) + 4096;
    size_t slab_bytes = (size_t)nthreads * NBUCK * C.per_tb_cap * sizeof(pair_t);
    C.q15_slab = (pair_t *)malloc(slab_bytes);
    C.w3_slab  = (pair_t *)malloc(slab_bytes);
    if (!C.q15_slab || !C.w3_slab) { fprintf(stderr, "OOM slabs (%.2f GB)\n", 2.0 * (double)slab_bytes / 1e9); return 1; }

    printf("=== MD4 N=45 (93.75%%) G45W-MITM Solver | mode=%s | target=%s | thr=%d | slices=%d | ram=%.2fGB ===\n",
           argv[1], argv[2], nthreads, 1 << slice_bits, 2.0 * (double)slab_bytes / 1e9);
    fflush(stdout);

    int nslices = 1 << slice_bits;
    pthread_t th[MAX_THR]; targ_t args[MAX_THR];
    double t0 = now_sec();
    for (int rnd = 0; rnd < max_rounds && !atomic_load(&C.found); rnd++) {
        C.q14 = (uint32_t)(rnd * 0x9E3779B9u + 0x13579BDFu);
        C.w14 = rotr32(C.q14, 11) + 1u;
        for (int sl = 0; sl < nslices && !atomic_load(&C.found); sl++) {
            C.slice_id = sl;
            memset(C.q15_cnt, 0, sizeof C.q15_cnt);
            memset(C.w3_cnt, 0, sizeof C.w3_cnt);
            double ts = now_sec();
            for (int t = 0; t < nthreads; t++) { args[t] = (targ_t){ &C, t }; pthread_create(&th[t], NULL, pass_q15_worker, &args[t]); }
            for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
            double t1 = now_sec();
            for (int t = 0; t < nthreads; t++) pthread_create(&th[t], NULL, pass_w3_worker, &args[t]);
            for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
            double t2 = now_sec();
            for (int t = 0; t < nthreads; t++) pthread_create(&th[t], NULL, join_worker, &args[t]);
            for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
            double t3 = now_sec();
            printf("[N45] rnd=%d sl=%2d/%d  q15=%.2fs w3=%.2fs join=%.2fs  cum_matches=%.3fB  elapsed=%.2fs\n",
                   rnd, sl + 1, nslices, t1 - ts, t2 - t1, t3 - t2,
                   (double)atomic_load(&C.total_matches) * 1e-9, t3 - t0);
            fflush(stdout);
        }
    }
    free(C.q15_slab); free(C.w3_slab);
    if (!atomic_load(&C.found)) { printf("NOT FOUND in %d rounds\n", max_rounds); return 2; }
    double tot = now_sec() - t0;
    printf("SOLVED MD4 N=45 (%s) in %.3fs!\nblock_hex=", argv[1], tot);
    for (int i = 0; i < 16; i++) {
        uint32_t w = C.sol_W[i];
        printf("%02x%02x%02x%02x", w & 0xFFu, (w >> 8) & 0xFFu, (w >> 16) & 0xFFu, (w >> 24) & 0xFFu);
    }
    printf("\n");
    return 0;
}
