#include "md4_common.h"

#include <inttypes.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(__ARM_NEON) && defined(__aarch64__)
#include <arm_neon.h>
#define USE_NEON 1
#else
#define USE_NEON 0
#endif

static double now_sec(void) {
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static inline uint32_t popcount32(uint32_t x) {
    x -= (x >> 1) & 0x55555555u;
    x = (x & 0x33333333u) + ((x >> 2) & 0x33333333u);
    x = (x + (x >> 4)) & 0x0f0f0f0fu;
    return (x * 0x01010101u) >> 24;
}

static void md4_compress_mode(const uint32_t w[16], unsigned steps, int rolling,
                              const uint32_t iv[4], uint32_t out[4]) {
    if (rolling) {
        md4_compress_rolling(w, steps, iv, out);
    } else {
        md4_compress_physical(w, steps, iv, out);
    }
}

static void setup_target_peel(const uint32_t target[4], const uint32_t iv[4],
                              unsigned steps, int rolling, uint32_t c,
                              uint32_t *out_Q32, uint32_t *out_Q33,
                              uint32_t *out_Q34, uint32_t *out_Q35,
                              uint32_t *out_Wc3, uint32_t *out_Wc5, uint32_t *out_Wc9) {
    uint32_t Wc3 = rotr32(c, 3u) - 2u * c - MD4_K2;
    uint32_t Wc5 = rotr32(c, 5u) - 2u * c - MD4_K2;
    uint32_t Wc9 = rotr32(c, 9u) - 2u * c - MD4_K2;
    *out_Wc3 = Wc3;
    *out_Wc5 = Wc5;
    *out_Wc9 = Wc9;

    uint32_t tA = target[0], tB = target[1], tC = target[2], tD = target[3];
    if (rolling) {
        tA -= iv[0];
        tB -= iv[1];
        tC -= iv[2];
        tD -= iv[3];
    }

    if (steps == 36u) {
        *out_Q32 = tA;
        *out_Q35 = tB;
        *out_Q34 = tC;
        *out_Q33 = tD;
    } else if (steps == 37u) {
        uint32_t Q33, Q34, Q35, Q36;
        if (!rolling) {
            Q36 = tA; Q35 = tB; Q34 = tC; Q33 = tD;
        } else {
            Q33 = tA; Q36 = tB; Q35 = tC; Q34 = tD;
        }
        *out_Q33 = Q33;
        *out_Q34 = Q34;
        *out_Q35 = Q35;
        *out_Q32 = rotr32(Q36, 3u) - (Q35 ^ Q34 ^ Q33) - MD4_K3 - Wc3;
    } else if (steps == 38u) {
        uint32_t Q34, Q35, Q36, Q37;
        if (!rolling) {
            Q36 = tA; Q35 = tB; Q34 = tC; Q37 = tD;
        } else {
            Q34 = tA; Q37 = tB; Q36 = tC; Q35 = tD;
        }
        *out_Q34 = Q34;
        *out_Q35 = Q35;
        uint32_t Q33 = rotr32(Q37, 9u) - (Q36 ^ Q35 ^ Q34) - MD4_K3 - Wc9;
        *out_Q33 = Q33;
        *out_Q32 = rotr32(Q36, 3u) - (Q35 ^ Q34 ^ Q33) - MD4_K3 - Wc3;
    } else {
        uint32_t Q35, Q36, Q37, Q38;
        if (!rolling) {
            Q36 = tA; Q35 = tB; Q38 = tC; Q37 = tD;
        } else {
            Q35 = tA; Q38 = tB; Q37 = tC; Q36 = tD;
        }
        *out_Q35 = Q35;
        uint32_t Q34 = rotr32(Q38, 11u) - (Q37 ^ Q36 ^ Q35) - MD4_K3 - Wc5;
        uint32_t Q33 = rotr32(Q37, 9u)  - (Q36 ^ Q35 ^ Q34) - MD4_K3 - Wc9;
        uint32_t Q32 = rotr32(Q36, 3u)  - (Q35 ^ Q34 ^ Q33) - MD4_K3 - Wc3;
        *out_Q34 = Q34;
        *out_Q33 = Q33;
        *out_Q32 = Q32;
    }
}

typedef struct {
    unsigned steps;
    int rolling;
    int stop_on_hit;
    int json_out;
    uint32_t iv[4];
    uint32_t target[4];
    uint32_t anchor;
    uint32_t max_q15_free_pow;
    uint32_t offset;
    uint32_t Q32, Q33, Q34, Q35;
    uint32_t Wc3, Wc5, Wc9;
    uint64_t start_idx, end_idx;
    atomic_uint_fast64_t next_pos;
    atomic_uint_fast64_t evals;
    atomic_uint_fast64_t surv;
    atomic_uint_fast64_t cands;
    atomic_int stop;
    pthread_mutex_t lock;
    uint64_t hits;
} n36_39_ctx_t;

static inline int dp_feasible_scalar(uint32_t A, uint32_t B, uint32_t Y, uint32_t c) {
    uint32_t cY = c ^ Y;
    uint32_t X = A ^ cY;
    uint32_t Z = B ^ Y;
    uint32_t E = ~cY;
    uint32_t M = (E & c) | (~E & B);
    uint32_t nA = ~A;
    uint32_t G = nA & M;
    uint32_t K = nA | M;
    G |= K & (G << 1);  K &= (K << 1);
    G |= K & (G << 2);  K &= (K << 2);
    G |= K & (G << 4);  K &= (K << 4);
    G |= K & (G << 8);  K &= (K << 8);
    G |= K & (G << 16);
    uint32_t bor_vec = G << 1;
    return (Z & ~(X ^ bor_vec)) == 0u;
}

#if USE_NEON
static inline uint32x4_t vrl_3(uint32x4_t x)  { return vsriq_n_u32(vshlq_n_u32(x, 3),  x, 29); }
static inline uint32x4_t vrl_7(uint32x4_t x)  { return vsriq_n_u32(vshlq_n_u32(x, 7),  x, 25); }
static inline uint32x4_t vrl_11(uint32x4_t x) { return vsriq_n_u32(vshlq_n_u32(x, 11), x, 21); }
static inline uint32x4_t vrl_13(uint32x4_t x) { return vsriq_n_u32(vshlq_n_u32(x, 13), x, 19); }
static inline uint32x4_t vrl_19(uint32x4_t x) { return vsriq_n_u32(vshlq_n_u32(x, 19), x, 13); }
#endif

static void emit_n36_39_hit(n36_39_ctx_t *ctx, uint32_t q31, const uint32_t w_buf[16]) {
    pthread_mutex_lock(&ctx->lock);
    if (ctx->stop_on_hit && atomic_load_explicit(&ctx->stop, memory_order_relaxed)) {
        pthread_mutex_unlock(&ctx->lock);
        return;
    }

    uint32_t out[4];
    md4_compress_mode(w_buf, ctx->steps, ctx->rolling, ctx->iv, out);
    if (memcmp(out, ctx->target, sizeof(out)) != 0) {
        fprintf(stderr, "INTERNAL ERROR: N36-39 reconstructed block failed forward check (q31=0x%08x)\n", q31);
        pthread_mutex_unlock(&ctx->lock);
        abort();
    }

    char block_hex[129];
    format_words_le_hex(w_buf, 16u, block_hex);
    ctx->hits++;

    if (ctx->json_out) {
        printf("{\"type\":\"hit\",\"steps\":%u,\"mode\":\"%s\",\"q31\":\"0x%08x\","
               "\"anchor\":\"0x%08x\",\"block_hex\":\"%s\"}\n",
               ctx->steps,
               ctx->rolling ? "rolling_with_feedforward" : "physical_no_feedforward",
               q31, ctx->anchor, block_hex);
    } else {
        printf("HIT steps=%u mode=%s q31=0x%08x anchor=0x%08x block=%s\n",
               ctx->steps,
               ctx->rolling ? "rolling_with_feedforward" : "physical_no_feedforward",
               q31, ctx->anchor, block_hex);
    }
    fflush(stdout);

    if (ctx->stop_on_hit) {
        atomic_store_explicit(&ctx->stop, 1, memory_order_relaxed);
    }
    pthread_mutex_unlock(&ctx->lock);
}

static int solve_survivor(n36_39_ctx_t *ctx, uint32_t Q31,
                          uint32_t W0, uint32_t W4, uint32_t W8, uint32_t W12,
                          uint32_t Q9, uint32_t Q10, uint32_t Q11, uint32_t Q12,
                          uint32_t A, uint32_t B, uint32_t Y,
                          uint32_t max_free_enum, uint64_t *cands_out) {
    uint32_t c = ctx->anchor;
    uint32_t cY = c ^ Y;
    uint32_t X = A ^ cY;
    uint32_t Z = B ^ Y;
    uint32_t E = ~cY;
    uint32_t M = (E & c) | (~E & B);
    uint32_t nA = ~A;
    uint32_t G = nA & M;
    uint32_t K = nA | M;
    G |= K & (G << 1);  K &= (K << 1);
    G |= K & (G << 2);  K &= (K << 2);
    G |= K & (G << 4);  K &= (K << 4);
    G |= K & (G << 8);  K &= (K << 8);
    G |= K & (G << 16);
    uint32_t bor_vec = G << 1;
    if ((Z & ~(X ^ bor_vec)) != 0u) return 0;

    uint32_t xb = X ^ bor_vec;
    uint32_t free_mask = E & ~xb;
    uint32_t branch_mask = (~E) & ~xb;
    uint32_t q15_base = B & ~(free_mask | branch_mask);
    uint32_t q13_base = (E & (A ^ c ^ bor_vec)) | ((~E) & xb & B);

    uint32_t K19 = c + MD4_K2 + W12;
    uint32_t target_sum = rotr32(Q31, 13u) - c - MD4_K2;
    uint32_t w13_sub = Q9 + md4_if(Q12, Q11, Q10);
    uint32_t y_rot11 = rotr32(Y, 11u) - Q10;

    uint64_t cands = 0;
    uint32_t W_buf[16];
    W_buf[0] = W0;  W_buf[1] = ctx->Wc3; W_buf[2] = ctx->Wc3;  W_buf[3] = ctx->Wc3;
    W_buf[4] = W4;  W_buf[5] = ctx->Wc5; W_buf[6] = ctx->Wc5;  W_buf[7] = ctx->Wc5;
    W_buf[8] = W8;  W_buf[9] = ctx->Wc9; W_buf[10] = ctx->Wc9; W_buf[11] = ctx->Wc9;
    W_buf[12] = W12;

#if USE_NEON
    uint32_t nfree = popcount32(free_mask);
    uint32_t rem_free = free_mask;
    uint32x4_t v_off = vdupq_n_u32(0u);
    uint64_t nsub_vec = 0;
    if (nfree >= 2u) {
        uint32_t b0 = free_mask & (0u - free_mask);
        rem_free ^= b0;
        uint32_t b1 = rem_free & (0u - rem_free);
        rem_free ^= b1;
        uint32_t offs[4] = {0u, b0, b1, b0 | b1};
        v_off = vld1q_u32(offs);
        nsub_vec = 1ull << (nfree - 2u);
    }
    uint32x4_t v_K19 = vdupq_n_u32(K19);
    uint32x4_t v_target_sum = vdupq_n_u32(target_sum);
#endif

    uint32_t bsub = branch_mask;
    int hit_any = 0;
    do {
        uint32_t q13 = q13_base | bsub;
        uint32_t q15_b = q15_base | (branch_mask ^ bsub);
        uint32_t W13 = rotr32(q13, 7u) - w13_sub;
        uint32_t W14 = y_rot11 - md4_if(q13, Q12, Q11);
        uint32_t if12 = md4_if(Y, q13, Q12);
        uint32_t K23 = c + MD4_K2 + W13;
        uint32_t K27 = c + MD4_K2 + W14;
        uint32_t K15 = Q11 + if12;

#if USE_NEON
        if (nfree >= 2u) {
            uint32x4_t v_K23 = vdupq_n_u32(K23);
            uint32x4_t v_K27 = vdupq_n_u32(K27);
            uint32x4_t v_K15 = vdupq_n_u32(K15);
            if (cands + 4ull * nsub_vec <= (uint64_t)max_free_enum) {
                uint32x4_t v_any = vdupq_n_u32(0u);
                uint32_t sub = rem_free;
                do {
                    uint32x4_t v_q15 = vorrq_u32(vdupq_n_u32(q15_b | sub), v_off);
                    uint32x4_t v_W15 = vsubq_u32(vrl_13(v_q15), v_K15);
                    uint32x4_t v_Q19 = vrl_13(vaddq_u32(v_q15, v_K19));
                    uint32x4_t v_Q23 = vrl_13(vaddq_u32(v_Q19, v_K23));
                    uint32x4_t v_Q27 = vrl_13(vaddq_u32(v_Q23, v_K27));
                    uint32x4_t v_eq  = vceqq_u32(vaddq_u32(v_Q27, v_W15), v_target_sum);
                    v_any = vorrq_u32(v_any, v_eq);
                    sub = (sub - 1u) & rem_free;
                } while (sub != rem_free);
                cands += 4ull * nsub_vec;
                if (vmaxvq_u32(v_any) != 0u) {
                    sub = rem_free;
                    do {
                        uint32x4_t v_q15 = vorrq_u32(vdupq_n_u32(q15_b | sub), v_off);
                        uint32x4_t v_W15 = vsubq_u32(vrl_13(v_q15), v_K15);
                        uint32x4_t v_Q19 = vrl_13(vaddq_u32(v_q15, v_K19));
                        uint32x4_t v_Q23 = vrl_13(vaddq_u32(v_Q19, v_K23));
                        uint32x4_t v_Q27 = vrl_13(vaddq_u32(v_Q23, v_K27));
                        uint32x4_t v_eq  = vceqq_u32(vaddq_u32(v_Q27, v_W15), v_target_sum);
                        if (vmaxvq_u32(v_eq) != 0u) {
                            uint32_t eq_arr[4], w15_arr[4];
                            vst1q_u32(eq_arr, v_eq);
                            vst1q_u32(w15_arr, v_W15);
                            for (int ln = 0; ln < 4; ln++) {
                                if (eq_arr[ln]) {
                                    W_buf[13] = W13;
                                    W_buf[14] = W14;
                                    W_buf[15] = w15_arr[ln];
                                    emit_n36_39_hit(ctx, Q31, W_buf);
                                    hit_any = 1;
                                    if (ctx->stop_on_hit) {
                                        *cands_out += cands;
                                        return 1;
                                    }
                                }
                            }
                        }
                        sub = (sub - 1u) & rem_free;
                    } while (sub != rem_free);
                }
            } else {
                uint32_t sub = rem_free;
                do {
                    uint32x4_t v_q15 = vorrq_u32(vdupq_n_u32(q15_b | sub), v_off);
                    uint32x4_t v_W15 = vsubq_u32(vrl_13(v_q15), v_K15);
                    uint32x4_t v_Q19 = vrl_13(vaddq_u32(v_q15, v_K19));
                    uint32x4_t v_Q23 = vrl_13(vaddq_u32(v_Q19, v_K23));
                    uint32x4_t v_Q27 = vrl_13(vaddq_u32(v_Q23, v_K27));
                    uint32x4_t v_eq  = vceqq_u32(vaddq_u32(v_Q27, v_W15), v_target_sum);
                    cands += 4ull;
                    if (vmaxvq_u32(v_eq) != 0u) {
                        uint32_t eq_arr[4], w15_arr[4];
                        vst1q_u32(eq_arr, v_eq);
                        vst1q_u32(w15_arr, v_W15);
                        for (int ln = 0; ln < 4; ln++) {
                            if (eq_arr[ln]) {
                                W_buf[13] = W13;
                                W_buf[14] = W14;
                                W_buf[15] = w15_arr[ln];
                                emit_n36_39_hit(ctx, Q31, W_buf);
                                hit_any = 1;
                                if (ctx->stop_on_hit) {
                                    *cands_out += cands;
                                    return 1;
                                }
                            }
                        }
                    }
                    if (cands >= max_free_enum) {
                        *cands_out += cands;
                        return hit_any;
                    }
                    sub = (sub - 1u) & rem_free;
                } while (sub != rem_free);
            }
        } else
#endif
        {
            uint32_t sub = free_mask;
            do {
                uint32_t q15 = q15_b | sub;
                uint32_t W15 = rotr32(q15, 19u) - K15;
                uint32_t Q19 = rotl32(q15 + K19, 13u);
                uint32_t Q23 = rotl32(Q19 + K23, 13u);
                uint32_t Q27 = rotl32(Q23 + K27, 13u);
                cands++;
                if (Q27 + W15 == target_sum) {
                    W_buf[13] = W13;
                    W_buf[14] = W14;
                    W_buf[15] = W15;
                    emit_n36_39_hit(ctx, Q31, W_buf);
                    hit_any = 1;
                    if (ctx->stop_on_hit) {
                        *cands_out += cands;
                        return 1;
                    }
                }
                if (cands >= max_free_enum) {
                    *cands_out += cands;
                    return hit_any;
                }
                sub = (sub - 1u) & free_mask;
            } while (sub != free_mask);
        }

        if (cands >= max_free_enum) break;
        bsub = (bsub - 1u) & branch_mask;
    } while (bsub != branch_mask);

    *cands_out += cands;
    return hit_any;
}

static int eval_single_q31(n36_39_ctx_t *ctx, uint32_t Q31,
                           uint32_t c_base_w0, uint32_t c_base_w8,
                           uint32_t c_base_w4, uint32_t c_base_w12,
                           uint32_t q32_c, uint32_t q33_32,
                           uint32_t c_Y_base, uint32_t c_A_base, uint32_t c_B_base,
                           uint32_t max_enum, uint64_t *surv_acc, uint64_t *cands_acc) {
    uint32_t Wc3 = ctx->Wc3, Wc5 = ctx->Wc5, Wc9 = ctx->Wc9;
    const uint32_t *iv = ctx->iv;
    uint32_t W0  = c_base_w0 - Q31;
    uint32_t W8  = c_base_w8 - (q32_c ^ Q31);
    uint32_t W4  = c_base_w4 - (q33_32 ^ Q31);
    uint32_t W12 = c_base_w12 - Q31;

    uint32_t Q0  = rotl32(iv[0] + md4_if(iv[1], iv[2], iv[3]) + W0,  3u);
    uint32_t Q1  = rotl32(iv[3] + md4_if(Q0, iv[1], iv[2])    + Wc3, 7u);
    uint32_t Q2  = rotl32(iv[2] + md4_if(Q1, Q0, iv[1])       + Wc3, 11u);
    uint32_t Q3  = rotl32(iv[1] + md4_if(Q2, Q1, Q0)          + Wc3, 19u);
    uint32_t Q4  = rotl32(Q0    + md4_if(Q3, Q2, Q1)          + W4,  3u);
    uint32_t Q5  = rotl32(Q1    + md4_if(Q4, Q3, Q2)          + Wc5, 7u);
    uint32_t Q6  = rotl32(Q2    + md4_if(Q5, Q4, Q3)          + Wc5, 11u);
    uint32_t Q7  = rotl32(Q3    + md4_if(Q6, Q5, Q4)          + Wc5, 19u);
    uint32_t Q8  = rotl32(Q4    + md4_if(Q7, Q6, Q5)          + W8,  3u);
    uint32_t Q9  = rotl32(Q5    + md4_if(Q8, Q7, Q6)          + Wc9, 7u);
    uint32_t Q10 = rotl32(Q6    + md4_if(Q9, Q8, Q7)          + Wc9, 11u);
    uint32_t Q11 = rotl32(Q7    + md4_if(Q10, Q9, Q8)         + Wc9, 19u);
    uint32_t Q12 = rotl32(Q8    + md4_if(Q11, Q10, Q9)        + W12, 3u);

    uint32_t Y = c_Y_base - W8;
    uint32_t A = c_A_base - W4;
    uint32_t B = c_B_base - Q12 - W0;

    if (!dp_feasible_scalar(A, B, Y, ctx->anchor)) return 0;
    (*surv_acc)++;
    return solve_survivor(ctx, Q31, W0, W4, W8, W12, Q9, Q10, Q11, Q12, A, B, Y, max_enum, cands_acc);
}

#define N36_39_CHUNK (1ULL << 18)

static void *n36_39_worker(void *arg) {
    n36_39_ctx_t *ctx = (n36_39_ctx_t *)arg;
    uint32_t Q32 = ctx->Q32, Q33 = ctx->Q33, Q34 = ctx->Q34, Q35 = ctx->Q35;
    uint32_t c = ctx->anchor;
#if USE_NEON
    uint32_t Wc3 = ctx->Wc3, Wc5 = ctx->Wc5, Wc9 = ctx->Wc9;
    const uint32_t *iv = ctx->iv;
#endif
    uint32_t q32_c = Q32 ^ c, q33_32 = Q33 ^ Q32, q34_33_32 = Q34 ^ Q33 ^ Q32;
    uint32_t c_base_w0  = rotr32(Q32, 3u)  - c - MD4_K3;
    uint32_t c_base_w8  = rotr32(Q33, 9u)  - c - MD4_K3;
    uint32_t c_base_w4  = rotr32(Q34, 11u) - c - MD4_K3;
    uint32_t c_base_w12 = rotr32(Q35, 15u) - q34_33_32 - MD4_K3;
    uint32_t c_Y_base   = rotr32(c, 9u) - c - MD4_K2;
    uint32_t c_A_base   = rotr32(c, 5u) - MD4_K2;
    uint32_t c_B_base   = rotr32(c, 3u) - MD4_K2;
    uint32_t max_enum   = 1u << (ctx->max_q15_free_pow < 30u ? ctx->max_q15_free_pow : 30u);

#if USE_NEON
    const uint32x4_t v_iv0_if = vdupq_n_u32(iv[0] + md4_if(iv[1], iv[2], iv[3]));
    const uint32x4_t v_iv1 = vdupq_n_u32(iv[1]);
    const uint32x4_t v_iv2 = vdupq_n_u32(iv[2]);
    const uint32x4_t v_iv3 = vdupq_n_u32(iv[3]);
    const uint32x4_t v_Wc3 = vdupq_n_u32(Wc3), v_Wc5 = vdupq_n_u32(Wc5), v_Wc9 = vdupq_n_u32(Wc9);
    const uint32x4_t v_bw0 = vdupq_n_u32(c_base_w0), v_bw8 = vdupq_n_u32(c_base_w8);
    const uint32x4_t v_bw4 = vdupq_n_u32(c_base_w4), v_bw12 = vdupq_n_u32(c_base_w12);
    const uint32x4_t v_q32c = vdupq_n_u32(q32_c), v_q3332 = vdupq_n_u32(q33_32);
    const uint32x4_t v_Yb = vdupq_n_u32(c_Y_base), v_Ab = vdupq_n_u32(c_A_base), v_Bb = vdupq_n_u32(c_B_base);
    const uint32x4_t v_c = vdupq_n_u32(c);
    const uint32x4_t v_all1 = vdupq_n_u32(0xFFFFFFFFu);
    const uint32x4_t v_zero = vdupq_n_u32(0u);
    static const uint32_t lane_offs[4] = {0u, 1u, 2u, 3u};
    const uint32x4_t v_l0 = vld1q_u32(lane_offs);
    const uint32x4_t v_four = vdupq_n_u32(4u);
#endif

    uint64_t evals = 0, surv = 0, cands = 0;

    for (;;) {
        if (ctx->stop_on_hit && atomic_load_explicit(&ctx->stop, memory_order_relaxed)) break;
        uint64_t pos = atomic_fetch_add_explicit(&ctx->next_pos, N36_39_CHUNK, memory_order_relaxed);
        if (pos >= ctx->end_idx) break;
        uint64_t chunk_end = pos + N36_39_CHUNK;
        if (chunk_end > ctx->end_idx) chunk_end = ctx->end_idx;

        uint64_t idx = pos;
#if USE_NEON
        while (idx + 8ull <= chunk_end) {
            if ((idx & 0xFFFFu) == 0u && ctx->stop_on_hit &&
                atomic_load_explicit(&ctx->stop, memory_order_relaxed)) {
                goto done_chunk;
            }
            uint32x4_t q31_0 = vaddq_u32(vdupq_n_u32((uint32_t)idx + ctx->offset), v_l0);
            uint32x4_t q31_1 = vaddq_u32(q31_0, v_four);

            uint32x4_t W0_0  = vsubq_u32(v_bw0, q31_0);
            uint32x4_t W0_1  = vsubq_u32(v_bw0, q31_1);

            #define STEP_IF(q_m4, x, y, z, wv, rot) \
                vrl_##rot(vaddq_u32(vaddq_u32((q_m4), vbslq_u32((x), (y), (z))), (wv)))

            uint32x4_t Q0_0 = vrl_3(vaddq_u32(v_iv0_if, W0_0));
            uint32x4_t Q0_1 = vrl_3(vaddq_u32(v_iv0_if, W0_1));

            uint32x4_t Q1_0 = STEP_IF(v_iv3, Q0_0, v_iv1, v_iv2, v_Wc3, 7);
            uint32x4_t Q1_1 = STEP_IF(v_iv3, Q0_1, v_iv1, v_iv2, v_Wc3, 7);

            uint32x4_t Q2_0 = STEP_IF(v_iv2, Q1_0, Q0_0, v_iv1, v_Wc3, 11);
            uint32x4_t Q2_1 = STEP_IF(v_iv2, Q1_1, Q0_1, v_iv1, v_Wc3, 11);

            uint32x4_t Q3_0 = STEP_IF(v_iv1, Q2_0, Q1_0, Q0_0, v_Wc3, 19);
            uint32x4_t Q3_1 = STEP_IF(v_iv1, Q2_1, Q1_1, Q0_1, v_Wc3, 19);

            uint32x4_t W4_0  = vsubq_u32(v_bw4, veorq_u32(v_q3332, q31_0));
            uint32x4_t W4_1  = vsubq_u32(v_bw4, veorq_u32(v_q3332, q31_1));

            uint32x4_t Q4_0 = STEP_IF(Q0_0, Q3_0, Q2_0, Q1_0, W4_0, 3);
            uint32x4_t Q4_1 = STEP_IF(Q0_1, Q3_1, Q2_1, Q1_1, W4_1, 3);

            uint32x4_t Q5_0 = STEP_IF(Q1_0, Q4_0, Q3_0, Q2_0, v_Wc5, 7);
            uint32x4_t Q5_1 = STEP_IF(Q1_1, Q4_1, Q3_1, Q2_1, v_Wc5, 7);

            uint32x4_t Q6_0 = STEP_IF(Q2_0, Q5_0, Q4_0, Q3_0, v_Wc5, 11);
            uint32x4_t Q6_1 = STEP_IF(Q2_1, Q5_1, Q4_1, Q3_1, v_Wc5, 11);

            uint32x4_t Q7_0 = STEP_IF(Q3_0, Q6_0, Q5_0, Q4_0, v_Wc5, 19);
            uint32x4_t Q7_1 = STEP_IF(Q3_1, Q6_1, Q5_1, Q4_1, v_Wc5, 19);

            uint32x4_t W8_0  = vsubq_u32(v_bw8, veorq_u32(v_q32c, q31_0));
            uint32x4_t W8_1  = vsubq_u32(v_bw8, veorq_u32(v_q32c, q31_1));

            uint32x4_t Q8_0 = STEP_IF(Q4_0, Q7_0, Q6_0, Q5_0, W8_0, 3);
            uint32x4_t Q8_1 = STEP_IF(Q4_1, Q7_1, Q6_1, Q5_1, W8_1, 3);

            uint32x4_t Q9_0 = STEP_IF(Q5_0, Q8_0, Q7_0, Q6_0, v_Wc9, 7);
            uint32x4_t Q9_1 = STEP_IF(Q5_1, Q8_1, Q7_1, Q6_1, v_Wc9, 7);

            uint32x4_t Q10_0 = STEP_IF(Q6_0, Q9_0, Q8_0, Q7_0, v_Wc9, 11);
            uint32x4_t Q10_1 = STEP_IF(Q6_1, Q9_1, Q8_1, Q7_1, v_Wc9, 11);

            uint32x4_t Q11_0 = STEP_IF(Q7_0, Q10_0, Q9_0, Q8_0, v_Wc9, 19);
            uint32x4_t Q11_1 = STEP_IF(Q7_1, Q10_1, Q9_1, Q8_1, v_Wc9, 19);

            uint32x4_t W12_0 = vsubq_u32(v_bw12, q31_0);
            uint32x4_t W12_1 = vsubq_u32(v_bw12, q31_1);

            uint32x4_t Q12_0 = STEP_IF(Q8_0, Q11_0, Q10_0, Q9_0, W12_0, 3);
            uint32x4_t Q12_1 = STEP_IF(Q8_1, Q11_1, Q10_1, Q9_1, W12_1, 3);
            #undef STEP_IF

            #define CHECK_QUAD(k) do { \
                uint32x4_t Yv = vsubq_u32(v_Yb, W8_##k); \
                uint32x4_t Av = vsubq_u32(v_Ab, W4_##k); \
                uint32x4_t Bv = vsubq_u32(vsubq_u32(v_Bb, Q12_##k), W0_##k); \
                uint32x4_t cY = veorq_u32(v_c, Yv); \
                uint32x4_t Xv = veorq_u32(Av, cY); \
                uint32x4_t Zv = veorq_u32(Bv, Yv); \
                uint32x4_t Mv = vbslq_u32(cY, Bv, v_c); \
                uint32x4_t nAv = veorq_u32(Av, v_all1); \
                uint32x4_t Gv = vandq_u32(nAv, Mv); \
                uint32x4_t Kv = vorrq_u32(nAv, Mv); \
                Gv = vorrq_u32(Gv, vandq_u32(Kv, vshlq_n_u32(Gv, 1))); \
                Kv = vandq_u32(Kv, vshlq_n_u32(Kv, 1)); \
                Gv = vorrq_u32(Gv, vandq_u32(Kv, vshlq_n_u32(Gv, 2))); \
                Kv = vandq_u32(Kv, vshlq_n_u32(Kv, 2)); \
                Gv = vorrq_u32(Gv, vandq_u32(Kv, vshlq_n_u32(Gv, 4))); \
                Kv = vandq_u32(Kv, vshlq_n_u32(Kv, 4)); \
                Gv = vorrq_u32(Gv, vandq_u32(Kv, vshlq_n_u32(Gv, 8))); \
                Kv = vandq_u32(Kv, vshlq_n_u32(Kv, 8)); \
                Gv = vorrq_u32(Gv, vandq_u32(Kv, vshlq_n_u32(Gv, 16))); \
                uint32x4_t borv = vshlq_n_u32(Gv, 1); \
                uint32x4_t fail = vbicq_u32(Zv, veorq_u32(Xv, borv)); \
                uint32x4_t alive = vceqq_u32(fail, v_zero); \
                if (vmaxvq_u32(alive) != 0u) { \
                    uint32_t al_a[4], q31_a[4], w0_a[4], w4_a[4], w8_a[4], w12_a[4]; \
                    uint32_t q9_a[4], q10_a[4], q11_a[4], q12_a[4], a_a[4], b_a[4], y_a[4]; \
                    vst1q_u32(al_a, alive); vst1q_u32(q31_a, q31_##k); \
                    vst1q_u32(w0_a, W0_##k); vst1q_u32(w4_a, W4_##k); \
                    vst1q_u32(w8_a, W8_##k); vst1q_u32(w12_a, W12_##k); \
                    vst1q_u32(q9_a, Q9_##k); vst1q_u32(q10_a, Q10_##k); \
                    vst1q_u32(q11_a, Q11_##k); vst1q_u32(q12_a, Q12_##k); \
                    vst1q_u32(a_a, Av); vst1q_u32(b_a, Bv); vst1q_u32(y_a, Yv); \
                    for (int ln = 0; ln < 4; ln++) { \
                        if (al_a[ln]) { \
                            surv++; \
                            if (solve_survivor(ctx, q31_a[ln], w0_a[ln], w4_a[ln], w8_a[ln], w12_a[ln], \
                                               q9_a[ln], q10_a[ln], q11_a[ln], q12_a[ln], \
                                               a_a[ln], b_a[ln], y_a[ln], max_enum, &cands)) { \
                                if (ctx->stop_on_hit) goto done_chunk; \
                            } \
                        } \
                    } \
                } \
            } while (0)

            CHECK_QUAD(0);
            CHECK_QUAD(1);
            #undef CHECK_QUAD

            evals += 8ull;
            idx += 8ull;
        }
#endif

        for (; idx < chunk_end; idx++) {
            if ((idx & 0xFFFFu) == 0u && ctx->stop_on_hit &&
                atomic_load_explicit(&ctx->stop, memory_order_relaxed)) {
                break;
            }
            evals++;
            if (eval_single_q31(ctx, (uint32_t)idx + ctx->offset, c_base_w0, c_base_w8, c_base_w4,
                                c_base_w12, q32_c, q33_32, c_Y_base, c_A_base, c_B_base,
                                max_enum, &surv, &cands)) {
                if (ctx->stop_on_hit) break;
            }
        }
    }

#if USE_NEON
done_chunk:
#endif
    atomic_fetch_add_explicit(&ctx->evals, evals, memory_order_relaxed);
    atomic_fetch_add_explicit(&ctx->surv, surv, memory_order_relaxed);
    atomic_fetch_add_explicit(&ctx->cands, cands, memory_order_relaxed);
    return NULL;
}

static int ref_dp_feasible(uint32_t A, uint32_t B, uint32_t Y, uint32_t c) {
    unsigned reach = 1u;
    for (int bit = 0; bit < 32; bit++) {
        uint32_t ai = (A >> bit) & 1u, bi = (B >> bit) & 1u, yi = (Y >> bit) & 1u, ci = (c >> bit) & 1u;
        unsigned nreach = 0u;
        for (int bor = 0; bor < 2; bor++) {
            if (!(reach & (1u << bor))) continue;
            for (uint32_t q15i = 0; q15i < 2; q15i++) {
                uint32_t maj_c = (ci & q15i) | (ci & yi) | (q15i & yi);
                int d = (int)ai - (int)maj_c - bor;
                uint32_t q13i = (uint32_t)d & 1u;
                unsigned nb = (d < 0) ? 2u : 1u;
                uint32_t mb = (q15i & yi) | (q15i & q13i) | (yi & q13i);
                if (mb == bi) nreach |= nb;
            }
        }
        reach = nreach;
        if (!reach) return 0;
    }
    return 1;
}

int n36_39_self_test(void) {
    const uint32_t iv[4] = {MD4_IV_A, MD4_IV_B, MD4_IV_C, MD4_IV_D};
    uint32_t Wtest[16];
    for (int i = 0; i < 16; i++) Wtest[i] = 0x12345678u * (uint32_t)(i + 1);
    uint32_t p36[4], r36[4], p48[4], r48[4];
    md4_compress_physical(Wtest, 36u, iv, p36);
    md4_compress_rolling(Wtest, 36u, iv, r36);
    md4_compress_physical(Wtest, 48u, iv, p48);
    md4_compress_rolling(Wtest, 48u, iv, r48);
    for (int i = 0; i < 4; i++) {
        if (p36[i] + iv[i] != r36[i] || p48[i] + iv[i] != r48[i]) {
            fprintf(stderr, "N36-39 physical vs rolling mismatch\n");
            return -1;
        }
    }

    uint32_t rng = 0x12345678u;
    for (int t = 0; t < 50000; t++) {
        rng = rng * 1664525u + 1013904223u; uint32_t A = rng;
        rng = rng * 1664525u + 1013904223u; uint32_t B = rng;
        rng = rng * 1664525u + 1013904223u; uint32_t Y = rng;
        rng = rng * 1664525u + 1013904223u; uint32_t c = rng;
        if (dp_feasible_scalar(A, B, Y, c) != ref_dp_feasible(A, B, Y, c)) {
            fprintf(stderr, "N36-39 dp_feasible mismatch\n");
            return -1;
        }
    }

    /* Known N39 compression hit verification */
    {
        uint32_t target[4], w[16], out[4];
        if (parse_hex_words_le("b72233e2e8acad8cfef6ea69f736b5e0", 4u, target) != 0) return -1;
        if (parse_hex_words_le("a9f7ed7d65867dc565867dc565867dc5d5f13c9b65867dad65867dad65867dad"
                               "173680236586fda56586fda56586fda5370cd169bfd1c438febcca2faa25fa0d",
                               16u, w) != 0) return -1;
        md4_compress_physical(w, 39u, iv, out);
        if (memcmp(out, target, sizeof(target)) != 0) {
            fprintf(stderr, "N39 self-test block failed\n");
            return -1;
        }
    }

    uint32_t anchors[2] = {0u, 0x13579bdfu};
    for (int ai = 0; ai < 2; ai++) {
        uint32_t c = anchors[ai];
        uint32_t Wc3 = rotr32(c, 3u) - 2u * c - MD4_K2;
        uint32_t Wc5 = rotr32(c, 5u) - 2u * c - MD4_K2;
        uint32_t Wc9 = rotr32(c, 9u) - 2u * c - MD4_K2;
        uint32_t W[16] = {0x12340001u, Wc3, Wc3, Wc3, 0x23450002u, Wc5, Wc5, Wc5,
                          0x34560003u, Wc9, Wc9, Wc9, 0x45670004u, 0x11111111u, 0x22222222u, 0x33333333u};
        static const int G_IDX[40] = {
            0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,
            0,4,8,12,1,5,9,13,2,6,10,14,3,7,11,15,
            0,8,4,12,2,10,6,14
        };
        static const int S_ROT[40] = {
            3,7,11,19,3,7,11,19,3,7,11,19,3,7,11,19,
            3,5,9,13,3,5,9,13,3,5,9,13,3,5,9,13,
            3,9,11,15,3,9,11,15
        };
        for (unsigned N = 36u; N <= 39u; N++) {
            for (int m = 0; m < 2; m++) {
                uint32_t qtrace[40], Q[44];
                Q[0] = iv[0]; Q[1] = iv[3]; Q[2] = iv[2]; Q[3] = iv[1];
                for (unsigned i = 0; i < N; i++) {
                    uint32_t f = (i < 16u) ? md4_if(Q[i+3], Q[i+2], Q[i+1])
                               : (i < 32u) ? md4_maj(Q[i+3], Q[i+2], Q[i+1])
                                           : (Q[i+3] ^ Q[i+2] ^ Q[i+1]);
                    uint32_t k = (i < 16u) ? 0u : (i < 32u) ? MD4_K2 : MD4_K3;
                    if (i >= 16u && i < 32u && (i & 3u) != 3u) Q[i+4] = c;
                    else Q[i+4] = rotl32(Q[i] + f + W[G_IDX[i]] + k, (unsigned)S_ROT[i]);
                    qtrace[i] = Q[i+4];
                }
                uint32_t tgt[4];
                if (m == 0) {
                    uint32_t slot[4] = {qtrace[32], qtrace[35], qtrace[34], qtrace[33]};
                    for (unsigned i = 36u; i < N; i++) {
                        unsigned p = i & 3u;
                        if (p == 0u) slot[0] = qtrace[i];
                        else if (p == 3u) slot[1] = qtrace[i];
                        else if (p == 2u) slot[2] = qtrace[i];
                        else slot[3] = qtrace[i];
                    }
                    memcpy(tgt, slot, 16);
                } else {
                    tgt[0] = qtrace[N-4] + iv[0]; tgt[1] = qtrace[N-1] + iv[1];
                    tgt[2] = qtrace[N-2] + iv[2]; tgt[3] = qtrace[N-3] + iv[3];
                }
                uint32_t p32, p33, p34, p35, pw3, pw5, pw9;
                setup_target_peel(tgt, iv, N, m, c, &p32, &p33, &p34, &p35, &pw3, &pw5, &pw9);
                if (p32 != qtrace[32] || p33 != qtrace[33] || p34 != qtrace[34] || p35 != qtrace[35]) {
                    fprintf(stderr, "N36-39 peel mismatch N=%u\n", N);
                    return -1;
                }
            }
        }
    }

    return 0;
}

int n36_39_run(unsigned steps, int rolling, const uint32_t target[4],
               const uint32_t iv[4], uint32_t anchor0, int anchor_explicit,
               unsigned max_anchors, uint64_t seed, uint64_t start, uint64_t end,
               unsigned threads, int find_all, int json_out) {
    n36_39_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.steps = steps;
    ctx.rolling = rolling;
    ctx.stop_on_hit = !find_all;
    ctx.json_out = json_out;
    memcpy(ctx.iv, iv, 16);
    memcpy(ctx.target, target, 16);
    ctx.max_q15_free_pow = 22u;
    ctx.start_idx = start;
    ctx.end_idx = end;
    ctx.offset = (start == 0 && end == 0x100000000ULL && seed != 0)
                 ? (uint32_t)splitmix64(seed ^ 0xa5a5a5a55a5a5a5aULL)
                 : 0u;
    pthread_mutex_init(&ctx.lock, NULL);

    uint32_t base_anchor = (!anchor_explicit && seed != 0 && anchor0 == 0)
                           ? (uint32_t)splitmix64(seed)
                           : anchor0;
    unsigned attempts = (anchor_explicit || find_all) ? 1u : max_anchors;

    double t0 = now_sec();
    uint64_t total_evals = 0;
    uint64_t total_hits = 0;

    for (unsigned ai = 0; ai < attempts; ai++) {
        uint32_t c = base_anchor + (uint32_t)ai * 0x9e3779b9u;
        ctx.anchor = c;
        setup_target_peel(target, iv, steps, rolling, c,
                          &ctx.Q32, &ctx.Q33, &ctx.Q34, &ctx.Q35,
                          &ctx.Wc3, &ctx.Wc5, &ctx.Wc9);
        atomic_init(&ctx.next_pos, start);
        atomic_init(&ctx.evals, 0);
        atomic_init(&ctx.surv, 0);
        atomic_init(&ctx.cands, 0);
        atomic_init(&ctx.stop, 0);
        ctx.hits = 0;

        if (threads <= 1u) {
            n36_39_worker(&ctx);
        } else {
            pthread_t *tids = (pthread_t *)calloc(threads, sizeof(pthread_t));
            if (!tids) {
                fprintf(stderr, "out of memory\n");
                pthread_mutex_destroy(&ctx.lock);
                return 2;
            }
            for (unsigned i = 0; i < threads; i++) {
                if (pthread_create(&tids[i], NULL, n36_39_worker, &ctx) != 0) {
                    fprintf(stderr, "pthread_create failed\n");
                    free(tids);
                    pthread_mutex_destroy(&ctx.lock);
                    return 2;
                }
            }
            for (unsigned i = 0; i < threads; i++) {
                pthread_join(tids[i], NULL);
            }
            free(tids);
        }

        total_evals += atomic_load_explicit(&ctx.evals, memory_order_relaxed);
        total_hits += ctx.hits;
        if (ctx.hits > 0 && !find_all) {
            break;
        }
    }

    double elapsed = now_sec() - t0;
    double rate = (elapsed > 0.0) ? ((double)total_evals / elapsed) : 0.0;

    if (json_out) {
        printf("{\"type\":\"summary\",\"steps\":%u,\"mode\":\"%s\",\"threads\":%u,\"hits\":%llu,"
               "\"evals\":%llu,\"seconds\":%.6f,\"rate\":%.0f}\n",
               steps, rolling ? "rolling_with_feedforward" : "physical_no_feedforward",
               threads, (unsigned long long)total_hits, (unsigned long long)total_evals, elapsed, rate);
    } else {
        printf("SUMMARY steps=%u mode=%s threads=%u hits=%llu evals=%llu seconds=%.6f rate=%.2fM/s\n",
               steps, rolling ? "rolling_with_feedforward" : "physical_no_feedforward",
               threads, (unsigned long long)total_hits, (unsigned long long)total_evals, elapsed, rate / 1e6);
    }

    pthread_mutex_destroy(&ctx.lock);
    return (total_hits > 0) ? 0 : 1;
}
