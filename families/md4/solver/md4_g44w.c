/*
 * md4_g44w.c — Standalone portable C11 (+ ARM64 NEON 4-lane SIMD) 2^32.0
 * algebraic preimage solver for 40- to 44-step MD4 compression
 * (both physical_no_feedforward and rolling_with_feedforward).
 *
 * Algebraic family G44W (11 Round-1 bindings):
 *   Q0  = ~0, Q1 = Q2 = 0,
 *   Q4  = 0,  Q5 = ~0, Q6  = ~0,
 *   Q8  = 0,  Q9 = ~0, Q10 = ~0,
 *   Q12 = 0,  Q13 = ~0
 *
 * These 11 bindings fix 11 message words identically independent of Q3,Q7,Q11:
 *   W0, W1, W2, W4, W5, W6, W8, W9, W10, W12, W13
 * Because Round-3 steps 40..43 consume W1, W9, W5, W13 (all fixed constants),
 * steps (N-1)..40 peel backward deterministically to Q36..Q39 for any
 * N in {40, 41, 42, 43, 44}.
 *
 * Outer sweep Q14 fixes W14 = ROTR(Q14, 11) + 1 and peels steps 39..32
 * backward to Q35..Q28. Inner sweep Q15 (4-lane ARM64 NEON or scalar C11)
 * evaluates Round-2 steps 16..27 forward, solves W3, W7, W11, W15_31 from
 * steps 28..31, recovers Q3, Q7, Q11 from Round-1 steps 3, 7, 11, and checks
 * the single 32-bit equation W15_31 == ROTR(Q15, 19) - Q11 - Q14.
 *
 * Build:
 *   cc -O3 -Wall -Wextra -Wpedantic -std=c11 -pthread md4_g44w.c -o md4_g44w
 *
 * Usage:
 *   ./md4_g44w --self-test
 *   ./md4_g44w <steps:40..44> <physical|rolling> <target_hex32> [threads=8] [seed=1]
 */
#define _POSIX_C_SOURCE 200809L

#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(__aarch64__)
#include <arm_neon.h>
#endif

static inline uint32_t rotl32(uint32_t x, int s) { return (x << s) | (x >> (32 - s)); }
static inline uint32_t rotr32(uint32_t x, int s) { return (x >> s) | (x << (32 - s)); }
static inline uint32_t F_fn(uint32_t x, uint32_t y, uint32_t z) { return (x & y) | (~x & z); }
static inline uint32_t G_fn(uint32_t x, uint32_t y, uint32_t z) { return (x & y) | (x & z) | (y & z); }
static inline uint32_t H_fn(uint32_t x, uint32_t y, uint32_t z) { return x ^ y ^ z; }

#if defined(__aarch64__)
#define VROTL(x, s) vsriq_n_u32(vshlq_n_u32((x), (s)), (x), (32 - (s)))
#define VROTR(x, s) vsriq_n_u32(vshlq_n_u32((x), (32 - (s))), (x), (s))
static inline uint32x4_t vG_fn(uint32x4_t x, uint32x4_t y, uint32x4_t z) {
    return vbslq_u32(veorq_u32(x, y), z, x);
}
#endif

static const uint32_t IV_A = 0x67452301u;
static const uint32_t IV_B = 0xEFCDAB89u;
static const uint32_t IV_C = 0x98BADCFEu;
static const uint32_t IV_D = 0x10325476u;
static const uint32_t K1   = 0x5A827999u;
static const uint32_t K2   = 0x6ED9EBA1u;

static const int W_IDX[48] = {
    0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,
    0,4,8,12,1,5,9,13,2,6,10,14,3,7,11,15,
    0,8,4,12,2,10,6,14,1,9,5,13,3,11,7,15
};
static const int SHIFTS[48] = {
    3,7,11,19,3,7,11,19,3,7,11,19,3,7,11,19,
    3,5,9,13,3,5,9,13,3,5,9,13,3,5,9,13,
    3,9,11,15,3,9,11,15,3,9,11,15,3,9,11,15
};

typedef struct {
    int steps;
    int rolling;
    uint32_t target[4];
    uint32_t q0_val, q1_val;
    uint32_t Wc[16];
    uint32_t Qhigh[48];
    uint32_t q14_start;
    int tid;
    int nthreads;
    atomic_int *found;
    uint32_t sol_W[16];
    uint64_t evals;
} WorkerCtx;

static void forward_md4(const uint32_t W[16], int steps, int rolling, uint32_t out[4]) {
    uint32_t a = IV_A, b = IV_B, c = IV_C, d = IV_D;
    for (int s = 0; s < steps; s++) {
        int r = s >> 4;
        uint32_t k = (r == 0) ? 0u : ((r == 1) ? K1 : K2);
        uint32_t w = W[W_IDX[s]];
        int sh = SHIFTS[s];
        if (rolling) {
            uint32_t f = (r == 0) ? F_fn(b, c, d) : ((r == 1) ? G_fn(b, c, d) : H_fn(b, c, d));
            uint32_t t = rotl32(a + f + w + k, sh);
            a = d; d = c; c = b; b = t;
        } else {
            int pos = s & 3;
            if (pos == 0) {
                uint32_t f = (r == 0) ? F_fn(b, c, d) : ((r == 1) ? G_fn(b, c, d) : H_fn(b, c, d));
                a = rotl32(a + f + w + k, sh);
            } else if (pos == 1) {
                uint32_t f = (r == 0) ? F_fn(a, b, c) : ((r == 1) ? G_fn(a, b, c) : H_fn(a, b, c));
                d = rotl32(d + f + w + k, sh);
            } else if (pos == 2) {
                uint32_t f = (r == 0) ? F_fn(d, a, b) : ((r == 1) ? G_fn(d, a, b) : H_fn(d, a, b));
                c = rotl32(c + f + w + k, sh);
            } else {
                uint32_t f = (r == 0) ? F_fn(c, d, a) : ((r == 1) ? G_fn(c, d, a) : H_fn(c, d, a));
                b = rotl32(b + f + w + k, sh);
            }
        }
    }
    if (rolling) {
        out[0] = a + IV_A; out[1] = b + IV_B; out[2] = c + IV_C; out[3] = d + IV_D;
    } else {
        out[0] = a; out[1] = b; out[2] = c; out[3] = d;
    }
}

static void init_g44w_constants(uint32_t Wc[16]) {
    uint32_t Qinit[20];
    memset(Qinit, 0, sizeof(Qinit));
    memset(Wc, 0, 16 * sizeof(uint32_t));
    Qinit[0] = IV_A; Qinit[1] = IV_D; Qinit[2] = IV_C; Qinit[3] = IV_B;
    Qinit[4+0] = 0xFFFFFFFFu; Qinit[4+1] = 0u; Qinit[4+2] = 0u;
    Qinit[4+4] = 0u;  Qinit[4+5] = 0xFFFFFFFFu; Qinit[4+6] = 0xFFFFFFFFu;
    Qinit[4+8] = 0u;  Qinit[4+9] = 0xFFFFFFFFu; Qinit[4+10] = 0xFFFFFFFFu;
    Qinit[4+12] = 0u; Qinit[4+13] = 0xFFFFFFFFu;
    const int fixed_idx[] = {0,1,2,4,5,6,8,9,10,12,13};
    for (size_t k = 0; k < sizeof(fixed_idx) / sizeof(fixed_idx[0]); k++) {
        int i = fixed_idx[k];
        Wc[i] = rotr32(Qinit[4+i], SHIFTS[i]) - Qinit[i] - F_fn(Qinit[3+i], Qinit[2+i], Qinit[1+i]);
    }
}

static void peel_high_q(int steps, int rolling, const uint32_t target[4], const uint32_t Wc[16], uint32_t Qhigh[48]) {
    memset(Qhigh, 0, 48 * sizeof(uint32_t));
    if (rolling) {
        Qhigh[steps - 4] = target[0] - IV_A;
        Qhigh[steps - 3] = target[3] - IV_D;
        Qhigh[steps - 2] = target[2] - IV_C;
        Qhigh[steps - 1] = target[1] - IV_B;
    } else {
        for (int s = steps - 4; s < steps; s++) {
            int pos = s & 3;
            if (pos == 0) Qhigh[s] = target[0];
            else if (pos == 1) Qhigh[s] = target[3];
            else if (pos == 2) Qhigh[s] = target[2];
            else Qhigh[s] = target[1];
        }
    }
    for (int s = steps - 1; s >= 40; s--) {
        uint32_t w = Wc[W_IDX[s]];
        Qhigh[s - 4] = rotr32(Qhigh[s], SHIFTS[s]) - H_fn(Qhigh[s-1], Qhigh[s-2], Qhigh[s-3]) - w - K2;
    }
}

static void *worker_fn(void *arg) {
    WorkerCtx *ctx = (WorkerCtx *)arg;
    const uint32_t W0 = ctx->Wc[0], W1 = ctx->Wc[1], W2 = ctx->Wc[2];
    const uint32_t W4 = ctx->Wc[4], W5 = ctx->Wc[5], W6 = ctx->Wc[6];
    const uint32_t W8 = ctx->Wc[8], W9 = ctx->Wc[9], W10 = ctx->Wc[10];
    const uint32_t W12 = ctx->Wc[12], W13 = ctx->Wc[13];
    const uint32_t q0 = ctx->q0_val, q1 = ctx->q1_val, q2 = ctx->q1_val;
    const uint32_t Q36 = ctx->Qhigh[36], Q37 = ctx->Qhigh[37], Q38 = ctx->Qhigh[38], Q39 = ctx->Qhigh[39];
    const uint32_t ivb_f3 = IV_B + F_fn(q2, q1, q0);
    const uint32_t k1_w0 = W0 + K1, k1_w4 = W4 + K1, k1_w8 = W8 + K1, k1_w12 = W12 + K1;
    const uint32_t k1_w1 = W1 + K1, k1_w5 = W5 + K1, k1_w9 = W9 + K1, k1_w13 = W13 + K1;
    const uint32_t k1_w2 = W2 + K1, k1_w6 = W6 + K1, k1_w10 = W10 + K1;

    uint64_t local_evals = 0;

#if defined(__aarch64__)
    const uint32x4_t vk1_w0 = vdupq_n_u32(k1_w0), vk1_w4_m1 = vdupq_n_u32(k1_w4 - 1u);
    const uint32x4_t vk1_w12 = vdupq_n_u32(k1_w12);
    const uint32x4_t vk1_w1 = vdupq_n_u32(k1_w1), vk1_w5 = vdupq_n_u32(k1_w5);
    const uint32x4_t vk1_w9 = vdupq_n_u32(k1_w9), vk1_w13 = vdupq_n_u32(k1_w13);
    const uint32x4_t vk1_w2 = vdupq_n_u32(k1_w2), vk1_w6 = vdupq_n_u32(k1_w6);
    const uint32x4_t vk1_w10 = vdupq_n_u32(k1_w10);
    const uint32x4_t vivb_f3 = vdupq_n_u32(ivb_f3);
    const uint32x4_t vm1 = vdupq_n_u32(0xFFFFFFFFu);
    const uint32_t lane_init[4] = {0u, 1u, 2u, 3u};
    const uint32x4_t vstep4 = vdupq_n_u32(4u);
#endif

    for (uint32_t outer = (uint32_t)ctx->tid; ; outer += (uint32_t)ctx->nthreads) {
        if (atomic_load_explicit(ctx->found, memory_order_relaxed)) break;
        uint32_t q14 = ctx->q14_start + outer * 0x9E3779B9u;
        uint32_t w14 = rotr32(q14, 11) + 1u;
        uint32_t q35 = rotr32(Q39, 15) - H_fn(Q38, Q37, Q36) - w14 - K2;
        uint32_t q34 = rotr32(Q38, 11) - H_fn(Q37, Q36, q35) - W6  - K2;
        uint32_t q33 = rotr32(Q37, 9)  - H_fn(Q36, q35, q34) - W10 - K2;
        uint32_t q32 = rotr32(Q36, 3)  - H_fn(q35, q34, q33) - W2  - K2;
        uint32_t q31 = rotr32(q35, 15) - H_fn(q34, q33, q32) - W12 - K2;
        uint32_t q30 = rotr32(q34, 11) - H_fn(q33, q32, q31) - W4  - K2;
        uint32_t q29 = rotr32(q33, 9)  - H_fn(q32, q31, q30) - W8  - K2;
        uint32_t q28 = rotr32(q32, 3)  - H_fn(q31, q30, q29) - W0  - K2;

        uint32_t r28 = rotr32(q28, 3)  - K1;
        uint32_t r29 = rotr32(q29, 5)  - K1;
        uint32_t r30 = rotr32(q30, 9)  - K1;
        uint32_t r31_g = rotr32(q31, 13) - K1 - G_fn(q30, q29, q28);
        uint32_t k1_w14 = w14 + K1;

#if defined(__aarch64__)
        const uint32x4_t vq14 = vdupq_n_u32(q14);
        const uint32x4_t vq14_k8 = vdupq_n_u32(q14 + k1_w8);
        const uint32x4_t vk1_w14 = vdupq_n_u32(k1_w14);
        const uint32x4_t vq28 = vdupq_n_u32(q28), vq29 = vdupq_n_u32(q29);
        const uint32x4_t vr28 = vdupq_n_u32(r28), vr29 = vdupq_n_u32(r29);
        const uint32x4_t vr30 = vdupq_n_u32(r30), vr31_g = vdupq_n_u32(r31_g);
        uint32x4_t vq15 = vaddq_u32(vdupq_n_u32(outer * 0x85EBCA6Bu), vld1q_u32(lane_init));

        for (uint32_t i = 0; i < (1u << 18); i++) {
            if ((i & 0x3FFFu) == 0 && atomic_load_explicit(ctx->found, memory_order_relaxed)) {
                ctx->evals = local_evals;
                return NULL;
            }
            uint32x4_t q16 = VROTL(vaddq_u32(vorrq_u32(vq15, vq14), vk1_w0), 3);
            uint32x4_t q17 = VROTL(vaddq_u32(vG_fn(q16, vq15, vq14), vk1_w4_m1), 5);
            uint32x4_t q18 = VROTL(vaddq_u32(vG_fn(q17, q16, vq15), vq14_k8), 9);
            uint32x4_t q19 = VROTL(vaddq_u32(vaddq_u32(vq15, vG_fn(q18, q17, q16)), vk1_w12), 13);
            uint32x4_t q20 = VROTL(vaddq_u32(vaddq_u32(q16, vG_fn(q19, q18, q17)), vk1_w1), 3);
            uint32x4_t q21 = VROTL(vaddq_u32(vaddq_u32(q17, vG_fn(q20, q19, q18)), vk1_w5), 5);
            uint32x4_t q22 = VROTL(vaddq_u32(vaddq_u32(q18, vG_fn(q21, q20, q19)), vk1_w9), 9);
            uint32x4_t q23 = VROTL(vaddq_u32(vaddq_u32(q19, vG_fn(q22, q21, q20)), vk1_w13), 13);
            uint32x4_t q24 = VROTL(vaddq_u32(vaddq_u32(q20, vG_fn(q23, q22, q21)), vk1_w2), 3);
            uint32x4_t q25 = VROTL(vaddq_u32(vaddq_u32(q21, vG_fn(q24, q23, q22)), vk1_w6), 5);
            uint32x4_t q26 = VROTL(vaddq_u32(vaddq_u32(q22, vG_fn(q25, q24, q23)), vk1_w10), 9);
            uint32x4_t q27 = VROTL(vaddq_u32(vaddq_u32(q23, vG_fn(q26, q25, q24)), vk1_w14), 13);

            uint32x4_t vw3  = vsubq_u32(vsubq_u32(vr28, q24), vG_fn(q27, q26, q25));
            uint32x4_t vw7  = vsubq_u32(vsubq_u32(vr29, q25), vG_fn(vq28, q27, q26));
            uint32x4_t vw11 = vsubq_u32(vsubq_u32(vr30, q26), vG_fn(vq29, vq28, q27));
            uint32x4_t vw15_31 = vsubq_u32(vr31_g, q27);

            uint32x4_t vq3  = VROTL(vaddq_u32(vivb_f3, vw3), 19);
            uint32x4_t vq7  = VROTL(vaddq_u32(vaddq_u32(vq3, vm1), vw7), 19);
            uint32x4_t vq11 = VROTL(vaddq_u32(vaddq_u32(vq7, vm1), vw11), 19);
            uint32x4_t vw15_15 = vsubq_u32(vsubq_u32(VROTR(vq15, 19), vq11), vq14);

            uint32x4_t eq = vceqq_u32(vw15_31, vw15_15);
            local_evals += 4;
            if (vmaxvq_u32(eq) != 0) {
                uint32_t eq_a[4], w3_a[4], w7_a[4], w11_a[4], w15_a[4];
                vst1q_u32(eq_a, eq);
                vst1q_u32(w3_a, vw3);
                vst1q_u32(w7_a, vw7);
                vst1q_u32(w11_a, vw11);
                vst1q_u32(w15_a, vw15_31);
                for (int l = 0; l < 4; l++) {
                    if (!eq_a[l]) continue;
                    uint32_t W[16];
                    memcpy(W, ctx->Wc, sizeof(W));
                    W[3] = w3_a[l]; W[7] = w7_a[l]; W[11] = w11_a[l]; W[14] = w14; W[15] = w15_a[l];
                    uint32_t chk[4];
                    forward_md4(W, ctx->steps, ctx->rolling, chk);
                    if (chk[0] == ctx->target[0] && chk[1] == ctx->target[1] &&
                        chk[2] == ctx->target[2] && chk[3] == ctx->target[3]) {
                        if (atomic_exchange(ctx->found, 1) == 0) memcpy(ctx->sol_W, W, sizeof(W));
                        ctx->evals = local_evals;
                        return NULL;
                    }
                }
            }
            vq15 = vaddq_u32(vq15, vstep4);
        }
#else
        for (uint32_t i = 0; i < (1u << 20); i++) {
            if ((i & 0xFFFFu) == 0 && atomic_load_explicit(ctx->found, memory_order_relaxed)) {
                ctx->evals = local_evals;
                return NULL;
            }
            uint32_t q15 = (outer * 0x85EBCA6Bu) + i;
            uint32_t q16 = rotl32((q15 | q14) + k1_w0, 3);
            uint32_t q17 = rotl32(0xFFFFFFFFu + G_fn(q16, q15, q14) + k1_w4, 5);
            uint32_t q18 = rotl32(q14 + G_fn(q17, q16, q15) + k1_w8, 9);
            uint32_t q19 = rotl32(q15 + G_fn(q18, q17, q16) + k1_w12, 13);
            uint32_t q20 = rotl32(q16 + G_fn(q19, q18, q17) + k1_w1, 3);
            uint32_t q21 = rotl32(q17 + G_fn(q20, q19, q18) + k1_w5, 5);
            uint32_t q22 = rotl32(q18 + G_fn(q21, q20, q19) + k1_w9, 9);
            uint32_t q23 = rotl32(q19 + G_fn(q22, q21, q20) + k1_w13, 13);
            uint32_t q24 = rotl32(q20 + G_fn(q23, q22, q21) + k1_w2, 3);
            uint32_t q25 = rotl32(q21 + G_fn(q24, q23, q22) + k1_w6, 5);
            uint32_t q26 = rotl32(q22 + G_fn(q25, q24, q23) + k1_w10, 9);
            uint32_t q27 = rotl32(q23 + G_fn(q26, q25, q24) + k1_w14, 13);

            uint32_t w3  = r28 - q24 - G_fn(q27, q26, q25);
            uint32_t w7  = r29 - q25 - G_fn(q28, q27, q26);
            uint32_t w11 = r30 - q26 - G_fn(q29, q28, q27);
            uint32_t w15_31 = r31_g - q27;

            uint32_t q3  = rotl32(ivb_f3 + w3, 19);
            uint32_t q7  = rotl32(q3 + 0xFFFFFFFFu + w7, 19);
            uint32_t q11 = rotl32(q7 + 0xFFFFFFFFu + w11, 19);
            uint32_t w15_15 = rotr32(q15, 19) - q11 - q14;

            local_evals++;
            if (w15_31 == w15_15) {
                uint32_t W[16];
                memcpy(W, ctx->Wc, sizeof(W));
                W[3] = w3; W[7] = w7; W[11] = w11; W[14] = w14; W[15] = w15_31;
                uint32_t chk[4];
                forward_md4(W, ctx->steps, ctx->rolling, chk);
                if (chk[0] == ctx->target[0] && chk[1] == ctx->target[1] &&
                    chk[2] == ctx->target[2] && chk[3] == ctx->target[3]) {
                    if (atomic_exchange(ctx->found, 1) == 0) memcpy(ctx->sol_W, W, sizeof(W));
                    ctx->evals = local_evals;
                    return NULL;
                }
            }
        }
#endif
    }
    ctx->evals = local_evals;
    return NULL;
}

static int parse_hex32_le(const char *hex, uint32_t out[4]) {
    if (strlen(hex) != 32) return -1;
    uint8_t b[16];
    for (int i = 0; i < 16; i++) {
        unsigned v;
        if (sscanf(hex + 2 * i, "%02x", &v) != 1) return -1;
        b[i] = (uint8_t)v;
    }
    for (int i = 0; i < 4; i++) {
        out[i] = (uint32_t)b[4*i] | ((uint32_t)b[4*i+1] << 8) |
                 ((uint32_t)b[4*i+2] << 16) | ((uint32_t)b[4*i+3] << 24);
    }
    return 0;
}

static int run_self_test(void) {
    uint32_t Wc[16];
    init_g44w_constants(Wc);

    /* 1. Verify planted G44W backward/forward recovery across N = 40..44 (both conventions) */
    for (int steps = 40; steps <= 44; steps++) {
        for (int rolling = 0; rolling <= 1; rolling++) {
            uint32_t W[16];
            memcpy(W, Wc, sizeof(W));
            uint32_t q14 = 0x13579BDFu ^ (uint32_t)steps;
            uint32_t q15 = 0x2468ACE0u ^ (uint32_t)rolling;
            uint32_t q3 = 0xDEADBEEFu, q7 = 0xCAFEBABEu, q11 = 0xFEEDFACEu;
            W[3]  = rotr32(q3, 19)  - IV_B - F_fn(0u, 0u, 0xFFFFFFFFu);
            W[7]  = rotr32(q7, 19)  - q3   - 0xFFFFFFFFu;
            W[11] = rotr32(q11, 19) - q7   - 0xFFFFFFFFu;
            W[14] = rotr32(q14, 11) + 1u;
            W[15] = rotr32(q15, 19) - q11  - q14;

            uint32_t digest[4];
            forward_md4(W, steps, rolling, digest);

            uint32_t Qhigh[48];
            peel_high_q(steps, rolling, digest, Wc, Qhigh);

            uint32_t q35 = rotr32(Qhigh[39], 15) - H_fn(Qhigh[38], Qhigh[37], Qhigh[36]) - W[14] - K2;
            uint32_t q34 = rotr32(Qhigh[38], 11) - H_fn(Qhigh[37], Qhigh[36], q35) - W[6]  - K2;
            uint32_t q33 = rotr32(Qhigh[37], 9)  - H_fn(Qhigh[36], q35, q34) - W[10] - K2;
            uint32_t q32 = rotr32(Qhigh[36], 3)  - H_fn(q35, q34, q33) - W[2]  - K2;
            uint32_t q31 = rotr32(q35, 15) - H_fn(q34, q33, q32) - W[12] - K2;
            uint32_t q30 = rotr32(q34, 11) - H_fn(q33, q32, q31) - W[4]  - K2;
            uint32_t q29 = rotr32(q33, 9)  - H_fn(q32, q31, q30) - W[8]  - K2;
            uint32_t q28 = rotr32(q32, 3)  - H_fn(q31, q30, q29) - W[0]  - K2;

            uint32_t q16 = rotl32((q15 | q14) + W[0] + K1, 3);
            uint32_t q17 = rotl32(0xFFFFFFFFu + G_fn(q16, q15, q14) + W[4] + K1, 5);
            uint32_t q18 = rotl32(q14 + G_fn(q17, q16, q15) + W[8] + K1, 9);
            uint32_t q19 = rotl32(q15 + G_fn(q18, q17, q16) + W[12] + K1, 13);
            uint32_t q20 = rotl32(q16 + G_fn(q19, q18, q17) + W[1] + K1, 3);
            uint32_t q21 = rotl32(q17 + G_fn(q20, q19, q18) + W[5] + K1, 5);
            uint32_t q22 = rotl32(q18 + G_fn(q21, q20, q19) + W[9] + K1, 9);
            uint32_t q23 = rotl32(q19 + G_fn(q22, q21, q20) + W[13] + K1, 13);
            uint32_t q24 = rotl32(q20 + G_fn(q23, q22, q21) + W[2] + K1, 3);
            uint32_t q25 = rotl32(q21 + G_fn(q24, q23, q22) + W[6] + K1, 5);
            uint32_t q26 = rotl32(q22 + G_fn(q25, q24, q23) + W[10] + K1, 9);
            uint32_t q27 = rotl32(q23 + G_fn(q26, q25, q24) + W[14] + K1, 13);

            uint32_t w3_rec  = rotr32(q28, 3)  - K1 - q24 - G_fn(q27, q26, q25);
            uint32_t w7_rec  = rotr32(q29, 5)  - K1 - q25 - G_fn(q28, q27, q26);
            uint32_t w11_rec = rotr32(q30, 9)  - K1 - q26 - G_fn(q29, q28, q27);
            uint32_t w15_rec = rotr32(q31, 13) - K1 - q27 - G_fn(q30, q29, q28);
            if (w3_rec != W[3] || w7_rec != W[7] || w11_rec != W[11] || w15_rec != W[15]) {
                fprintf(stderr, "SELF-TEST FAIL at steps=%d rolling=%d\n", steps, rolling);
                return 1;
            }
        }
    }

    /* 2. Verify a live N=44 physical preimage from preimages.json */
    const uint32_t known_W[16] = {
        0x00000000u, 0x00000001u, 0x77777779u, 0xee8c385eu,
        0x00000001u, 0xffffffffu, 0xffffffffu, 0xe9928f49u,
        0x00000001u, 0x00000001u, 0x00000000u, 0x46a81f68u,
        0x00000001u, 0x00000001u, 0xccbdbacbu, 0x4d6548fau
    };
    uint32_t got[4], want[4];
    forward_md4(known_W, 44, 0, got);
    parse_hex32_le("7144f953125938380e55732998ce9713", want);
    if (memcmp(got, want, sizeof(got)) != 0) {
        fprintf(stderr, "SELF-TEST FAIL on known N=44 physical vector\n");
        return 1;
    }
    printf("md4_g44w self-test OK: G44W algebraic peel verified for N=40..44 (physical & rolling) + N=44 witness\n");
    return 0;
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--self-test") == 0) {
        return run_self_test();
    }
    if (argc < 4) {
        fprintf(stderr, "Usage:\n  %s --self-test\n  %s <steps:40..44> <physical|rolling> <target_hex32> [threads=8] [seed=1]\n",
                argv[0], argv[0]);
        return 1;
    }
    int steps = atoi(argv[1]);
    if (steps < 40 || steps > 44) { fprintf(stderr, "steps must be 40..44\n"); return 1; }
    int rolling = (strcmp(argv[2], "rolling") == 0) ? 1 : 0;
    uint32_t target[4];
    if (parse_hex32_le(argv[3], target) != 0) { fprintf(stderr, "invalid 32-hex target\n"); return 1; }
    int nthreads = (argc >= 5) ? atoi(argv[4]) : 8;
    uint32_t seed = (argc >= 6) ? (uint32_t)strtoul(argv[5], NULL, 0) : 1u;

    uint32_t Wc[16];
    init_g44w_constants(Wc);

    uint32_t Qhigh[48];
    peel_high_q(steps, rolling, target, Wc, Qhigh);

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    atomic_int found = 0;
    pthread_t *th = (pthread_t *)calloc((size_t)nthreads, sizeof(pthread_t));
    WorkerCtx *ctxs = (WorkerCtx *)calloc((size_t)nthreads, sizeof(WorkerCtx));
    for (int t = 0; t < nthreads; t++) {
        ctxs[t].steps = steps;
        ctxs[t].rolling = rolling;
        memcpy(ctxs[t].target, target, sizeof(target));
        ctxs[t].q0_val = 0xFFFFFFFFu;
        ctxs[t].q1_val = 0u;
        memcpy(ctxs[t].Wc, Wc, sizeof(Wc));
        memcpy(ctxs[t].Qhigh, Qhigh, sizeof(Qhigh));
        ctxs[t].q14_start = seed * 0x9E3779B9u + 0x12345678u;
        ctxs[t].tid = t;
        ctxs[t].nthreads = nthreads;
        ctxs[t].found = &found;
        pthread_create(&th[t], NULL, worker_fn, &ctxs[t]);
    }
    uint64_t total_evals = 0;
    uint32_t sol[16] = {0};
    int got = 0;
    for (int t = 0; t < nthreads; t++) {
        pthread_join(th[t], NULL);
        total_evals += ctxs[t].evals;
        if (!got) {
            uint32_t chk[4];
            forward_md4(ctxs[t].sol_W, steps, rolling, chk);
            if (chk[0] == target[0] && chk[1] == target[1] && chk[2] == target[2] && chk[3] == target[3]) {
                memcpy(sol, ctxs[t].sol_W, sizeof(sol));
                got = 1;
            }
        }
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double dt = (double)(t1.tv_sec - t0.tv_sec) + (double)(t1.tv_nsec - t0.tv_nsec) * 1e-9;

    if (!got) { free(th); free(ctxs); fprintf(stderr, "NOT FOUND\n"); return 2; }
    uint8_t msg[64];
    for (int i = 0; i < 16; i++) {
        msg[4*i]   = (uint8_t)(sol[i] & 0xFFu);
        msg[4*i+1] = (uint8_t)((sol[i] >> 8) & 0xFFu);
        msg[4*i+2] = (uint8_t)((sol[i] >> 16) & 0xFFu);
        msg[4*i+3] = (uint8_t)((sol[i] >> 24) & 0xFFu);
    }
    printf("FOUND steps=%d mode=%s target=%s time=%.3fs evals=%llu rate=%.2fB/s msg=",
           steps, rolling ? "md4-compress-rolling" : "md4-compress-physical",
           argv[3], dt, (unsigned long long)total_evals, (double)total_evals / dt / 1e9);
    for (int i = 0; i < 64; i++) printf("%02x", msg[i]);
    printf("\n");
    free(th); free(ctxs);
    return 0;
}
