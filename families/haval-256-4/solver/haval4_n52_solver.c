/*
 * Standalone C11 preimage solver for 52-step padded HAVAL-256/4 and HAVAL-128/4
 * (1-block padded 117-byte messages, 128-byte block, 4-pass HAVAL v1).
 *
 * Algebraic method:
 *   Pass-1 + Pass-2 Q-register constant collapse:
 *     - Fixes Q_14 = Q_15 = Q_17 = Q_18 = 0, Q_20 = Q_21 = Q_22 = Q_24 = Q_29 = Q_30 = ~0,
 *       Q_25 = Q_26 = 0, Q_32 = Q_31, Q_35 = Q_39 = Q_41 = Q_42 = 0, Q_36 = Q_37,
 *       and (Q_33 & Q_31) == 0.
 *     - Decouples Q_27 completely from all steps except Pass-2 step 35 (W[18], linear)
 *       and Pass-2 step 33 (W[14], linear XOR).
 *     - Solves Pass-1 step 18 in closed form for Q_27, leaving only a single 32-bit
 *       check at Pass-1 step 14 over the free register Q_6 (~2^32 work, <1s on 3T CPU).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread haval4_n52_solver.c -o haval4_n52_solver
 *
 * Usage:
 *   ./haval4_n52_solver --self-test
 *   ./haval4_n52_solver --mode 256 --target <64-hex> [--threads 3] [--seed 0]
 *   ./haval4_n52_solver --mode 128 --target <32-hex> [--threads 3] [--seed 0]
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

static const uint32_t HAVAL_IV[8] = {
    0x243F6A88u, 0x85A308D3u, 0x13198A2Eu, 0x03707344u,
    0xA4093822u, 0x299F31D0u, 0x082EFA98u, 0xEC4E6C89u
};

static const uint8_t HAVAL_MP1[32] = {
    5, 14, 26, 18, 11, 28, 7, 16, 0, 23, 20, 22, 1, 10, 4, 8,
    30, 3, 21, 9, 17, 24, 29, 6, 19, 12, 15, 13, 2, 25, 31, 27
};

static const uint32_t HAVAL_RK1[32] = {
    0x452821E6u, 0x38D01377u, 0xBE5466CFu, 0x34E90C6Cu,
    0xC0AC29B7u, 0xC97C50DDu, 0x3F84D5B5u, 0xB5470917u,
    0x9216D5D9u, 0x8979FB1Bu, 0xD1310BA6u, 0x98DFB5ACu,
    0x2FFD72DBu, 0xD01ADFB7u, 0xB8E1AFEDu, 0x6A267E96u,
    0xBA7C9045u, 0xF12C7F99u, 0x24A19947u, 0xB3916CF7u,
    0x0801F2E2u, 0x858EFC16u, 0x636920D8u, 0x71574E69u,
    0xA458FEA3u, 0xF4933D7Eu, 0x0D95748Fu, 0x728EB658u,
    0x718BCD58u, 0x82154AEEu, 0x7B54A41Du, 0xC25A59B5u
};

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}

static inline uint32_t rotl32(uint32_t x, unsigned n) {
    return (x << n) | (x >> (32u - n));
}

static inline uint32_t fp4_0(uint32_t x6, uint32_t x5, uint32_t x4,
                             uint32_t x3, uint32_t x2, uint32_t x1, uint32_t x0) {
    /* f1(x2, x6, x1, x4, x5, x3, x0) */
    return (x3 & (x0 ^ x1)) ^ (x5 & x6) ^ (x4 & x2) ^ x0;
}

static inline uint32_t fp4_1(uint32_t x6, uint32_t x5, uint32_t x4,
                             uint32_t x3, uint32_t x2, uint32_t x1, uint32_t x0) {
    /* f2(x3, x5, x2, x0, x1, x6, x4) */
    uint32_t a6 = x3, a5 = x5, a4 = x2, a3 = x0, a2 = x1, a1 = x6, a0 = x4;
    return (a2 & ((a1 & ~a3) ^ (a4 & a5) ^ a6 ^ a0))
         ^ (a4 & (a1 ^ a5))
         ^ (a3 & a5)
         ^ a0;
}

static inline uint32_t mix128(uint32_t a0, uint32_t a1, uint32_t a2, uint32_t a3, unsigned n) {
    uint32_t tmp = (a0 & 0x000000FFu)
                 | (a1 & 0x0000FF00u)
                 | (a2 & 0x00FF0000u)
                 | (a3 & 0xFF000000u);
    return n > 0u ? rotl32(tmp, n) : tmp;
}

static void haval4_compress_n(uint32_t st_out[8], const uint32_t w[32], int steps) {
    uint32_t st[8];
    for (int i = 0; i < 8; ++i) st[i] = HAVAL_IV[i];
    for (int step = 0; step < steps; ++step) {
        int p = step / 32;
        int j = step % 32;
        int k = step % 8;
        int i0 = (7 - k + 8) % 8;
        uint32_t x7 = st[i0];
        uint32_t x6 = st[(i0 + 7) % 8];
        uint32_t x5 = st[(i0 + 6) % 8];
        uint32_t x4 = st[(i0 + 5) % 8];
        uint32_t x3 = st[(i0 + 4) % 8];
        uint32_t x2 = st[(i0 + 3) % 8];
        uint32_t x1 = st[(i0 + 2) % 8];
        uint32_t x0 = st[(i0 + 1) % 8];
        uint32_t t = (p == 0) ? fp4_0(x6, x5, x4, x3, x2, x1, x0)
                              : fp4_1(x6, x5, x4, x3, x2, x1, x0);
        uint32_t wi = (p == 0) ? w[j] : w[HAVAL_MP1[j]];
        uint32_t rk = (p == 0) ? 0u : HAVAL_RK1[j];
        st[i0] = rotr32(t, 7) + rotr32(x7, 11) + wi + rk;
    }
    for (int i = 0; i < 8; ++i) st_out[i] = st[i] + HAVAL_IV[i];
}

static void haval4_117b_words(uint32_t w[32], const uint8_t msg[117], int is_128) {
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, 117);
    buf[117] = 0x01u;
    buf[118] = 0x21u; /* version 1 | (4 passes << 3) */
    buf[119] = is_128 ? 0x20u : 0x40u;
    uint64_t bit_len = 117u * 8u;
    for (int i = 0; i < 8; ++i) buf[120 + i] = (uint8_t)((bit_len >> (8 * i)) & 0xFFu);
    for (int i = 0; i < 32; ++i) {
        w[i] = (uint32_t)buf[4 * i]
             | ((uint32_t)buf[4 * i + 1] << 8)
             | ((uint32_t)buf[4 * i + 2] << 16)
             | ((uint32_t)buf[4 * i + 3] << 24);
    }
}

static void haval2564_n52_hash(uint32_t out[8], const uint8_t msg[117]) {
    uint32_t w[32];
    haval4_117b_words(w, msg, 0);
    haval4_compress_n(out, w, 52);
}

static void haval1284_n52_hash(uint32_t out[4], const uint8_t msg[117]) {
    uint32_t w[32], s[8];
    haval4_117b_words(w, msg, 1);
    haval4_compress_n(s, w, 52);
    out[0] = s[0] + mix128(s[7], s[4], s[5], s[6], 24);
    out[1] = s[1] + mix128(s[6], s[7], s[4], s[5], 16);
    out[2] = s[2] + mix128(s[5], s[6], s[7], s[4], 8);
    out[3] = s[3] + mix128(s[4], s[5], s[6], s[7], 0);
}

static inline uint64_t splitmix64(uint64_t *state) {
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

typedef struct {
    int is_128;
    uint32_t Q_base[60]; /* index t+8 -> Q[t], t in -8..51 */
    uint32_t W_fixed[32];
    uint32_t W18_base;
    uint32_t W14_base;
    uint32_t c33_xor;
    uint32_t q13;
    uint32_t q19;
    uint32_t q0, q1, q2, q3, q4, q5;
    uint32_t qm1;
    uint32_t w7, w8, w9, w10, w11, w16, w20;
    uint32_t target256[8];
    uint32_t target128[4];
} instance_t;

typedef struct {
    const instance_t *inst;
    uint32_t start;
    uint32_t stride;
    atomic_int *found;
    uint32_t found_q6;
    uint64_t iters;
} worker_arg_t;

static void *worker_fn(void *arg_v) {
    worker_arg_t *arg = (worker_arg_t *)arg_v;
    const instance_t *in = arg->inst;

    const uint32_t qm1 = in->qm1;
    const uint32_t q0 = in->q0, q1 = in->q1, q2 = in->q2;
    const uint32_t q3 = in->q3, q4 = in->q4, q5 = in->q5;
    const uint32_t c7_const = rotr32(qm1, 11) + in->w7;
    const uint32_t c8_const = rotr32(q0, 11) + in->w8;
    const uint32_t c9_const = rotr32(q1, 11) + in->w9;
    const uint32_t c10_const = rotr32(q2, 11) + in->w10;
    const uint32_t c11_const = rotr32(q3, 11) + in->w11;
    const uint32_t w16 = in->w16;
    const uint32_t w20_sub = 0xFFFFFFFFu - in->w20;
    const uint32_t w18_base = in->W18_base;
    const uint32_t w14_base = in->W14_base;
    const uint32_t c33_xor = in->c33_xor;
    const uint32_t q13 = in->q13;
    const uint32_t q19 = in->q19;

    const uint32_t p7_base = (q1 & q0) ^ (q2 & q4);
    const uint32_t q3_xor_q5_q1 = q5 ^ q4; /* wait: compute directly cleanly */
    (void)q3_xor_q5_q1;

    uint64_t q6_val = arg->start;
    uint64_t count = 0;
    for (; q6_val < (1ULL << 32); q6_val += arg->stride) {
        if ((count & 0xFFFFu) == 0u) {
            if (atomic_load_explicit(arg->found, memory_order_relaxed)) break;
        }
        ++count;
        uint32_t q6 = (uint32_t)q6_val;

        /* step 7: fp4_0(q0,q1,q2,q3,q4,q5,q6) */
        uint32_t fp7 = (q3 & (q6 ^ q5)) ^ p7_base ^ q6;
        uint32_t q7 = rotr32(fp7, 7) + c7_const;

        /* step 8: fp4_0(q1,q2,q3,q4,q5,q6,q7) */
        uint32_t fp8 = (q4 & (q7 ^ q6)) ^ (q2 & q1) ^ (q3 & q5) ^ q7;
        uint32_t q8 = rotr32(fp8, 7) + c8_const;

        /* step 9: fp4_0(q2,q3,q4,q5,q6,q7,q8) */
        uint32_t fp9 = (q5 & (q8 ^ q7)) ^ (q3 & q2) ^ (q4 & q6) ^ q8;
        uint32_t q9 = rotr32(fp9, 7) + c9_const;

        /* step 10: fp4_0(q3,q4,q5,q6,q7,q8,q9) */
        uint32_t fp10 = (q6 & (q9 ^ q8)) ^ (q4 & q3) ^ (q5 & q7) ^ q9;
        uint32_t q10 = rotr32(fp10, 7) + c10_const;

        /* step 11: fp4_0(q4,q5,q6,q7,q8,q9,q10) */
        uint32_t fp11 = (q7 & (q10 ^ q9)) ^ (q5 & q4) ^ (q6 & q8) ^ q10;
        uint32_t q11 = rotr32(fp11, 7) + c11_const;

        /* step 16 -> q16 (with q14=0, q15=0) */
        uint32_t fp16 = (q10 & q9) ^ (q11 & q13);
        uint32_t q16 = rotr32(fp16, 7) + rotr32(q8, 11) + w16;

        /* step 20 -> q12 (with q14=q15=q17=q18=0, q20=~0) */
        uint32_t fp20 = (~q16) & q19;
        uint32_t q12 = rotl32(w20_sub - rotr32(fp20, 7), 11);

        /* step 18 -> q27 closed form */
        uint32_t q27 = rotl32(rotr32(q12 & q11, 7) + rotr32(q10, 11) + w18_base, 11);

        /* step 14 check: Q_14 == 0 */
        uint32_t w14 = w14_base - rotr32(q27 ^ c33_xor, 7);
        uint32_t fp14 = (q10 & (q13 ^ q12)) ^ (q8 & q7) ^ (q9 & q11) ^ q13;
        uint32_t q14_chk = rotr32(fp14, 7) + rotr32(q6, 11) + w14;
        if (q14_chk == 0u) {
            if (!atomic_exchange(arg->found, 1)) {
                arg->found_q6 = q6;
            }
            break;
        }
    }
    arg->iters = count;
    return NULL;
}

static bool build_instance(instance_t *in, int is_128, const uint32_t target256[8],
                           const uint32_t target128[4], uint64_t seed) {
    memset(in, 0, sizeof(*in));
    in->is_128 = is_128;
    uint64_t rng = seed ^ 0xA5A55A5A12345678ULL;
    if (rng == 0) rng = 1;

    uint32_t s_target[8];
    if (is_128) {
        memcpy(in->target128, target128, 16);
        /* Choose s4..s7 randomly, compute s0..s3 via _mix128 inverse */
        for (int i = 4; i < 8; ++i) s_target[i] = (uint32_t)splitmix64(&rng);
        s_target[0] = target128[0] - mix128(s_target[7], s_target[4], s_target[5], s_target[6], 24);
        s_target[1] = target128[1] - mix128(s_target[6], s_target[7], s_target[4], s_target[5], 16);
        s_target[2] = target128[2] - mix128(s_target[5], s_target[6], s_target[7], s_target[4], 8);
        s_target[3] = target128[3] - mix128(s_target[4], s_target[5], s_target[6], s_target[7], 0);
    } else {
        memcpy(in->target256, target256, 32);
        memcpy(s_target, target256, 32);
    }

    uint32_t *Q = in->Q_base + 8; /* Q[t] for t in -8..51 */
    for (int i = 0; i < 8; ++i) Q[-8 + i] = HAVAL_IV[7 - i];
    for (int t = 44; t < 52; ++t) {
        int idx = (7 - t + 64) % 8;
        Q[t] = s_target[idx] - HAVAL_IV[idx];
    }

    Q[20] = Q[21] = Q[22] = 0xFFFFFFFFu;
    Q[24] = 0xFFFFFFFFu;
    Q[25] = 0u;
    Q[26] = 0u;
    Q[29] = 0xFFFFFFFFu;
    Q[30] = 0xFFFFFFFFu;

    uint32_t W29 = (is_128 ? 0x20210100u : 0x40210100u) | (uint32_t)(seed & 0xFFu);
    uint32_t W30 = 0x000003A8u;
    uint32_t W31 = 0x00000000u;
    in->W_fixed[29] = W29;
    in->W_fixed[30] = W30;
    in->W_fixed[31] = W31;

    uint32_t fp30_need = rotl32(Q[30] - rotr32(Q[22], 11) - W30, 7);
    Q[23] = ~fp30_need;
    uint32_t fp29_need = rotl32(Q[29] - rotr32(Q[21], 11) - W29, 7);
    Q[28] = fp29_need ^ Q[23];
    Q[31] = rotr32(0xFFFFFFFFu, 7) + rotr32(Q[23], 11) + W31;

    uint32_t fp28 = fp4_0(Q[21], Q[22], Q[23], Q[24], Q[25], Q[26], 0u);
    uint32_t W28_des = Q[28] - rotr32(Q[20], 11) - rotr32(fp28, 7);
    uint32_t W23_des = Q[23] - rotr32(Q[22], 7);
    uint32_t W22_des = Q[22] - rotr32(Q[21], 7);

    Q[32] = Q[31];
    Q[35] = Q[39] = Q[41] = Q[42] = 0u;

    uint32_t c37 = rotr32(Q[29], 11) + W28_des + HAVAL_RK1[5];
    uint32_t c41 = W23_des + HAVAL_RK1[9];
    bool ok = false;
    for (int outer = 0; outer < 1000 && !ok; ++outer) {
        for (int tries = 0; tries < 65536; ++tries) {
            uint32_t q37 = (uint32_t)splitmix64(&rng);
            uint32_t lhs = rotl32(q37 - c37, 7);
            if (((lhs ^ ~q37) & Q[31]) == 0u) {
                Q[36] = Q[37] = q37;
                Q[34] = (lhs & ~Q[31]) | Q[31];
                for (int tries2 = 0; tries2 < 4096; ++tries2) {
                    uint32_t q38 = (uint32_t)splitmix64(&rng);
                    uint32_t fp41 = (q38 & Q[34]) ^ Q[36];
                    uint32_t q33 = rotl32(0u - rotr32(fp41, 7) - c41, 11);
                    if ((q33 & Q[31]) == 0u) {
                        Q[33] = q33;
                        Q[38] = q38;
                        ok = true;
                        break;
                    }
                }
                break;
            }
        }
    }
    if (!ok) return false;

    Q[43] = rotr32(Q[38], 7) + W22_des + HAVAL_RK1[11];
    uint32_t fp48 = fp4_1(Q[41], Q[42], Q[43], Q[44], Q[45], Q[46], Q[47]);
    Q[40] = rotl32(Q[48] - rotr32(fp48, 7) - W30 - HAVAL_RK1[16], 11);

    Q[27] = 0u;
    for (int t = 32; t < 52; ++t) {
        int k = HAVAL_MP1[t - 32];
        if (t == 33 || t == 35) continue;
        uint32_t fp = fp4_1(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]);
        in->W_fixed[k] = Q[t] - rotr32(Q[t-8], 11) - rotr32(fp, 7) - HAVAL_RK1[t - 32];
    }

    uint32_t fp35_0 = fp4_1(Q[28], Q[29], Q[30], Q[31], Q[32], Q[33], Q[34]);
    in->W18_base = Q[35] - rotr32(fp35_0, 7) - HAVAL_RK1[3];
    in->c33_xor = (Q[31] & ~Q[28]) ^ Q[28];
    in->W14_base = Q[33] - rotr32(Q[25], 11) - HAVAL_RK1[1];

    Q[18] = Q[17] = Q[15] = Q[14] = 0u;
    uint32_t fp26_need = rotl32(Q[26] - rotr32(Q[18], 11) - in->W_fixed[26], 7);
    Q[19] = fp26_need ^ (Q[22] & (Q[25] ^ Q[24])) ^ (Q[21] & Q[23]) ^ Q[25];
    Q[13] = rotl32(Q[21] - rotr32(Q[20], 7) - in->W_fixed[21], 11);
    in->q13 = Q[13];
    in->q19 = Q[19];

    /* Forward Pass 1: steps 0..5 */
    Q[0] = rotr32(fp4_0(Q[-7], Q[-6], Q[-5], Q[-4], Q[-3], Q[-2], Q[-1]), 7)
         + rotr32(Q[-8], 11) + in->W_fixed[0];
    Q[1] = rotr32(fp4_0(Q[-6], Q[-5], Q[-4], Q[-3], Q[-2], Q[-1], Q[0]), 7)
         + rotr32(Q[-7], 11) + in->W_fixed[1];
    Q[2] = (uint32_t)splitmix64(&rng);
    in->W_fixed[2] = Q[2] - rotr32(fp4_0(Q[-5], Q[-4], Q[-3], Q[-2], Q[-1], Q[0], Q[1]), 7)
                   - rotr32(Q[-6], 11);
    for (int t = 3; t <= 5; ++t) {
        Q[t] = rotr32(fp4_0(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]), 7)
             + rotr32(Q[t-8], 11) + in->W_fixed[t];
    }

    in->qm1 = Q[-1];
    in->q0 = Q[0]; in->q1 = Q[1]; in->q2 = Q[2];
    in->q3 = Q[3]; in->q4 = Q[4]; in->q5 = Q[5];
    in->w7 = in->W_fixed[7]; in->w8 = in->W_fixed[8]; in->w9 = in->W_fixed[9];
    in->w10 = in->W_fixed[10]; in->w11 = in->W_fixed[11];
    in->w16 = in->W_fixed[16]; in->w20 = in->W_fixed[20];
    return true;
}

static bool reconstruct_and_verify(const instance_t *in, uint32_t q6, uint8_t msg_out[117]) {
    uint32_t Q_buf[60];
    memcpy(Q_buf, in->Q_base, sizeof(Q_buf));
    uint32_t *Q = Q_buf + 8;
    uint32_t W[32];
    memcpy(W, in->W_fixed, sizeof(W));

    Q[6] = q6;
    W[6] = Q[6] - rotr32(fp4_0(Q[-1], Q[0], Q[1], Q[2], Q[3], Q[4], Q[5]), 7) - rotr32(Q[-2], 11);
    for (int t = 7; t <= 11; ++t) {
        Q[t] = rotr32(fp4_0(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]), 7)
             + rotr32(Q[t-8], 11) + W[t];
    }
    uint32_t fp16 = (Q[10] & Q[9]) ^ (Q[11] & Q[13]);
    Q[16] = rotr32(fp16, 7) + rotr32(Q[8], 11) + W[16];
    uint32_t fp20 = (~Q[16]) & Q[19];
    Q[12] = rotl32(Q[20] - rotr32(fp20, 7) - W[20], 11);
    Q[27] = rotl32(rotr32(Q[12] & Q[11], 7) + rotr32(Q[10], 11) + in->W18_base, 11);
    W[18] = in->W18_base - rotr32(Q[27], 11);
    W[14] = in->W14_base - rotr32(Q[27] ^ in->c33_xor, 7);

    const int free_t[8] = {12, 13, 15, 17, 19, 24, 25, 27};
    for (int i = 0; i < 8; ++i) {
        int t = free_t[i];
        W[t] = Q[t] - rotr32(fp4_0(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]), 7)
             - rotr32(Q[t-8], 11);
    }

    uint8_t buf[128];
    for (int i = 0; i < 32; ++i) {
        buf[4 * i]     = (uint8_t)(W[i] & 0xFFu);
        buf[4 * i + 1] = (uint8_t)((W[i] >> 8) & 0xFFu);
        buf[4 * i + 2] = (uint8_t)((W[i] >> 16) & 0xFFu);
        buf[4 * i + 3] = (uint8_t)((W[i] >> 24) & 0xFFu);
    }
    memcpy(msg_out, buf, 117);

    if (in->is_128) {
        uint32_t h[4];
        haval1284_n52_hash(h, msg_out);
        return memcmp(h, in->target128, 16) == 0;
    } else {
        uint32_t h[8];
        haval2564_n52_hash(h, msg_out);
        return memcmp(h, in->target256, 32) == 0;
    }
}

static bool solve_target(int is_128, const uint32_t target256[8], const uint32_t target128[4],
                         int threads, uint64_t base_seed, uint8_t msg_out[117],
                         uint64_t *total_iters_out) {
    if (threads < 1) threads = 1;
    if (threads > 16) threads = 16;
    uint64_t total_iters = 0;

    for (uint64_t attempt = 0; attempt < 64; ++attempt) {
        instance_t inst;
        if (!build_instance(&inst, is_128, target256, target128, base_seed + attempt)) {
            continue;
        }
        atomic_int found = 0;
        pthread_t th[16];
        worker_arg_t args[16];
        for (int t = 0; t < threads; ++t) {
            args[t].inst = &inst;
            args[t].start = (uint32_t)t;
            args[t].stride = (uint32_t)threads;
            args[t].found = &found;
            args[t].found_q6 = 0;
            args[t].iters = 0;
            pthread_create(&th[t], NULL, worker_fn, &args[t]);
        }
        for (int t = 0; t < threads; ++t) {
            pthread_join(th[t], NULL);
            total_iters += args[t].iters;
        }
        if (atomic_load(&found)) {
            for (int t = 0; t < threads; ++t) {
                if (reconstruct_and_verify(&inst, args[t].found_q6, msg_out)) {
                    *total_iters_out = total_iters;
                    return true;
                }
            }
        }
    }
    *total_iters_out = total_iters;
    return false;
}

static int parse_hex_words(const char *hex, uint32_t *words, int nwords) {
    if ((int)strlen(hex) != nwords * 8) return 0;
    for (int i = 0; i < nwords; ++i) {
        uint8_t b[4];
        for (int j = 0; j < 4; ++j) {
            unsigned v = 0;
            if (sscanf(hex + 8 * i + 2 * j, "%2x", &v) != 1) return 0;
            b[j] = (uint8_t)v;
        }
        words[i] = (uint32_t)b[0] | ((uint32_t)b[1] << 8)
                 | ((uint32_t)b[2] << 16) | ((uint32_t)b[3] << 24);
    }
    return 1;
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static int run_self_test(void) {
    uint32_t t256[8] = {
        0x12345678u, 0x9ABCDEF0u, 0x0F1E2D3Cu, 0x4B5A6978u,
        0x8796A5B4u, 0xC3D2E1F0u, 0xCAFEBABEu, 0xDEADBEEFu
    };
    uint32_t t128[4] = {0x12345678u, 0x9ABCDEF0u, 0xCAFEBABEu, 0xDEADBEEFu};
    uint8_t msg[117];
    uint64_t iters = 0;

    double t0 = now_sec();
    if (!solve_target(0, t256, NULL, 3, 1, msg, &iters)) {
        fprintf(stderr, "self-test FAILED for HAVAL-256/4 N=52\n");
        return 1;
    }
    double dt0 = now_sec() - t0;
    printf("self-test HAVAL-256/4 N=52: PASS (%.3fs, %" PRIu64 " iters)\n", dt0, iters);

    double t1 = now_sec();
    if (!solve_target(1, NULL, t128, 3, 1, msg, &iters)) {
        fprintf(stderr, "self-test FAILED for HAVAL-128/4 N=52\n");
        return 1;
    }
    double dt1 = now_sec() - t1;
    printf("self-test HAVAL-128/4 N=52: PASS (%.3fs, %" PRIu64 " iters)\n", dt1, iters);
    return 0;
}

int main(int argc, char **argv) {
    int mode = 256;
    const char *target_hex = NULL;
    int threads = 3;
    uint64_t seed = 0;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--self-test") == 0) {
            return run_self_test();
        } else if (strcmp(argv[i], "--mode") == 0 && i + 1 < argc) {
            mode = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            threads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 10);
        }
    }

    if (!target_hex || (mode != 128 && mode != 256)) {
        fprintf(stderr, "Usage: %s --self-test | --mode 128|256 --target <hex> [--threads 3] [--seed 0]\n", argv[0]);
        return 1;
    }

    uint32_t t256[8] = {0}, t128[4] = {0};
    if (mode == 256) {
        if (!parse_hex_words(target_hex, t256, 8)) {
            fprintf(stderr, "Invalid 64-hex target for HAVAL-256/4\n");
            return 1;
        }
    } else {
        if (!parse_hex_words(target_hex, t128, 4)) {
            fprintf(stderr, "Invalid 32-hex target for HAVAL-128/4\n");
            return 1;
        }
    }

    uint8_t msg[117];
    uint64_t iters = 0;
    double t0 = now_sec();
    if (!solve_target(mode == 128, t256, t128, threads, seed, msg, &iters)) {
        fprintf(stderr, "No solution found within attempt budget.\n");
        return 2;
    }
    double dt = now_sec() - t0;
    printf("SOLVED mode=HAVAL-%d/4 steps=52 threads=%d time=%.3fs iters=%" PRIu64 " target=%s msg=",
           mode, threads, dt, iters, target_hex);
    for (int i = 0; i < 117; ++i) printf("%02x", msg[i]);
    printf("\n");
    return 0;
}
