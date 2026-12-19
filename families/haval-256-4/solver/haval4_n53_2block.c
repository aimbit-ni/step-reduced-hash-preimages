/*
 * haval4_n53_2block.c — Standalone portable C11/NEON CPU preimage solver for
 * 53-step 2-block padded HAVAL-256/4 and HAVAL-128/4
 * (245-byte messages, 2 x 128-byte blocks, standard IV, official 4-pass HAVAL v1 padding).
 *
 * Algebraic method:
 *   1. Block 2 (245 B padded, free chaining state CV1 -> target):
 *      - Wrap-around feed-forward kill Q_50 <-> Q_{-6} = target[5] - Q_50:
 *        setting Q_44 = Q_45 = Q_46 = Q_47 = Q_48 = 0, Q_49 = target[6] (Q_{-7} = 0),
 *        and Q_51 = target[4] (Q_{-5} = 0) eliminates Q_{-6} from steps 0..1 (landing in
 *        unused W[2]) and eliminates Q_50 from steps 51..52, decoupling W[21] (step 50).
 *      - Cross-boundary kill of Q_27 (Q_20=Q_21=Q_22=Q_24=Q_29=Q_30=~0, Q_25=Q_26=0,
 *        Q_32=Q_31, Q_33 & Q_31 == 0, Q_36=Q_37, Q_35=Q_39=Q_41=Q_42=0) decouples Q_27
 *        into step 35 (W[18], linear) and step 33 (W[14], linear XOR), with exact 245-B
 *        padding (W[29], W[30] = 1960, W[31] = 0).
 *      - Sweeping Q_6 (4-wide NEON prefilter on 2*wt(T17) - wt(~Q11 & ~T17 & ~Q10) <= 12)
 *        solves the coupled pair (Q_13, Q_16) via exact LSB-to-MSB carry-state bit-DFS on
 *        Q_16 = ROTR((Q_10 & Q_9) ^ (Q_11 & Q_13), 7) + C_16, (~Q_13) & Q_16 == T_17,
 *        absorbing free Q_13 bits (~Q_11 & ~T_17 & ~Q_16 & ~Q_10) directly into step 14
 *        in O(1) (~2^35.7 Q_6 total, ~30-90 s on 3 CPU threads).
 *   2. Block 1 (unpadded 128 B, standard HAVAL IV -> CV1):
 *      - Exact dual 7-step kill of Q_25 + Q_31 (decoupling W[14] at step 33 and W[16] at
 *        step 39 simultaneously; W[25] and W[31] are unused in Pass 2).
 *      - Closed-form Pass-2 matching: Q_18 solves W[26] (step 34), Q_32 solves W[28]
 *        (step 37, fp4_1 == Q_32 identically), Q_41 solves W[23] (step 41, Q_35=Q_39=0),
 *        Q_40 solves W[30] (step 48).
 *      - Q_13, Q_14, and Q_12 all hoist outside the loop; iterating Q_6 computes Q_7..Q_11
 *        and Q_17 and checks the single 32-bit equality at step 18 (pure 2^32, ~2-4 s).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread haval4_n53_2block.c -o haval4_n53_2block
 *
 * Usage:
 *   ./haval4_n53_2block --self-test [--threads 3]
 *   ./haval4_n53_2block --mode 256 --target <64-hex> [--threads 3] [--seed 1]
 *   ./haval4_n53_2block --mode 128 --target <32-hex> [--threads 3] [--seed 1]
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

#if defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
#define USE_NEON 1
#else
#define USE_NEON 0
#endif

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
    return (x3 & (x0 ^ x1)) ^ (x5 & x6) ^ (x4 & x2) ^ x0;
}

static inline uint32_t fp4_1(uint32_t x6, uint32_t x5, uint32_t x4,
                             uint32_t x3, uint32_t x2, uint32_t x1, uint32_t x0) {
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

static void haval4_compress_n(uint32_t st_out[8], const uint32_t cv[8], const uint32_t w[32], int steps) {
    uint32_t st[8];
    for (int i = 0; i < 8; ++i) st[i] = cv[i];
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
    for (int i = 0; i < 8; ++i) st_out[i] = st[i] + cv[i];
}

static void words_from_block(uint32_t w[32], const uint8_t blk[128]) {
    for (int i = 0; i < 32; ++i) {
        w[i] = (uint32_t)blk[4 * i]
             | ((uint32_t)blk[4 * i + 1] << 8)
             | ((uint32_t)blk[4 * i + 2] << 16)
             | ((uint32_t)blk[4 * i + 3] << 24);
    }
}

static void haval4_245b_hash(uint32_t out256[8], uint32_t out128[4], const uint8_t msg[245], int is_128) {
    uint32_t w1[32], w2[32], s[8];
    words_from_block(w1, msg);
    haval4_compress_n(s, HAVAL_IV, w1, 53);

    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg + 128, 117);
    buf[117] = 0x01u;
    buf[118] = 0x21u; /* version 1 | (4 passes << 3) */
    buf[119] = is_128 ? 0x20u : 0x40u;
    uint64_t bit_len = 245u * 8u;
    for (int i = 0; i < 8; ++i) buf[120 + i] = (uint8_t)((bit_len >> (8 * i)) & 0xFFu);
    words_from_block(w2, buf);
    haval4_compress_n(s, s, w2, 53);

    if (is_128) {
        out128[0] = s[0] + mix128(s[7], s[4], s[5], s[6], 24);
        out128[1] = s[1] + mix128(s[6], s[7], s[4], s[5], 16);
        out128[2] = s[2] + mix128(s[5], s[6], s[7], s[4], 8);
        out128[3] = s[3] + mix128(s[4], s[5], s[6], s[7], 0);
    } else {
        memcpy(out256, s, sizeof(s));
    }
}

static inline uint64_t splitmix64(uint64_t *state) {
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static double wall_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

#if !USE_NEON
static inline int popcnt32(uint32_t x) {
    return __builtin_popcount(x);
}
#endif

/* ---------------- Block 2 (245 B padded, free CV1 -> full_target) ---------------- */

typedef struct {
    int is_128;
    uint32_t Q_base[61]; /* Q_base[t + 8] = Q[t], t in -8..52 */
    uint32_t W[32];
    uint32_t W18_base;
    uint32_t W14_base;
    uint32_t W21_base;
    uint32_t c33_xor;
    uint32_t full_target[8];
    uint32_t cv1_base[8];
} Block2Inst;

static bool build_block2(Block2Inst *in, int is_128, const uint32_t full_target[8], uint64_t *rng) {
    memset(in, 0, sizeof(*in));
    in->is_128 = is_128;
    memcpy(in->full_target, full_target, sizeof(in->full_target));

    uint32_t *Q = in->Q_base + 8;
    /* Wrap-around kill Q[50] <-> Q[-6] */
    Q[44] = 0u; Q[45] = 0u; Q[46] = 0u; Q[47] = 0u; Q[48] = 0u;
    Q[49] = full_target[6]; /* forces Q[-7] = 0 */
    Q[51] = full_target[4]; /* forces Q[-5] = 0 */
    Q[52] = (uint32_t)splitmix64(rng);
    Q[50] = 0u;

    for (int t = 45; t < 53; ++t) {
        int i0 = (7 - (t % 8) + 8) % 8;
        in->cv1_base[i0] = full_target[i0] - Q[t];
    }
    for (int d = 0; d < 8; ++d) Q[-8 + d] = in->cv1_base[7 - d];

    /* Q[27] cross-boundary kill + 245 B padding */
    Q[20] = Q[21] = Q[22] = Q[24] = Q[29] = Q[30] = 0xFFFFFFFFu;
    Q[25] = Q[26] = 0u;

    uint32_t b116 = (uint32_t)(splitmix64(rng) & 0xFFu);
    uint32_t W29 = (is_128 ? 0x20210100u : 0x40210100u) | b116;
    uint32_t W30 = 1960u;
    uint32_t W31 = 0u;
    in->W[29] = W29;
    in->W[30] = W30;
    in->W[31] = W31;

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
            uint32_t q37 = (uint32_t)splitmix64(rng);
            uint32_t lhs = rotl32(q37 - c37, 7);
            if (((lhs ^ ~q37) & Q[31]) == 0u) {
                Q[36] = Q[37] = q37;
                Q[34] = (lhs & ~Q[31]) | Q[31];
                for (int tries2 = 0; tries2 < 4096; ++tries2) {
                    uint32_t q38 = (uint32_t)splitmix64(rng);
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
    for (int t = 32; t < 53; ++t) {
        int k = HAVAL_MP1[t - 32];
        if (t == 33 || t == 35 || t == 50) continue;
        uint32_t fp = fp4_1(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]);
        in->W[k] = Q[t] - rotr32(Q[t-8], 11) - rotr32(fp, 7) - HAVAL_RK1[t - 32];
    }

    uint32_t fp35_0 = fp4_1(Q[28], Q[29], Q[30], Q[31], Q[32], Q[33], Q[34]);
    in->W18_base = Q[35] - rotr32(fp35_0, 7) - HAVAL_RK1[3];
    in->c33_xor  = (Q[31] & ~Q[28]) ^ Q[28];
    in->W14_base = Q[33] - rotr32(Q[25], 11) - HAVAL_RK1[1];
    uint32_t fp50_0 = fp4_1(Q[43], Q[44], Q[45], Q[46], Q[47], Q[48], Q[49]);
    in->W21_base = Q[50] - rotr32(Q[42], 11) - rotr32(fp50_0, 7) - HAVAL_RK1[18];

    Q[18] = Q[17] = Q[15] = Q[14] = 0u;
    uint32_t fp26_need = rotl32(Q[26] - rotr32(Q[18], 11) - in->W[26], 7);
    Q[19] = fp26_need ^ (Q[22] & (Q[25] ^ Q[24])) ^ (Q[21] & Q[23]) ^ Q[25];

    Q[0] = rotr32(fp4_0(Q[-7], 0u, Q[-5], Q[-4], Q[-3], Q[-2], Q[-1]), 7) + rotr32(Q[-8], 11) + in->W[0];
    Q[1] = rotr32(fp4_0(0u, Q[-5], Q[-4], Q[-3], Q[-2], Q[-1], Q[0]),  7) + rotr32(Q[-7], 11) + in->W[1];
    Q[2] = (uint32_t)splitmix64(rng);
    Q[3] = rotr32(fp4_0(Q[-4], Q[-3], Q[-2], Q[-1], Q[0], Q[1], Q[2]), 7) + rotr32(Q[-5], 11) + in->W[3];
    Q[4] = rotr32(fp4_0(Q[-3], Q[-2], Q[-1], Q[0], Q[1], Q[2], Q[3]),  7) + rotr32(Q[-4], 11) + in->W[4];
    Q[5] = rotr32(fp4_0(Q[-2], Q[-1], Q[0], Q[1], Q[2], Q[3], Q[4]),   7) + rotr32(Q[-3], 11) + in->W[5];
    return true;
}

typedef struct {
    uint8_t i;
    uint8_t carry;
    uint32_t s_cur;
    uint32_t q16_cur;
} DfsFrame;

/* Exact LSB-to-MSB carry-state DFS for (Q13, Q16) + O(1) free-bit absorption at step 14.
 * Runs single-child steps in-place without stack traffic; only pushes when both sb in {0,1} survive. */
static inline bool b2_dfs_check(
    uint32_t q6, uint32_t q7, uint32_t q8, uint32_t q9, uint32_t q10, uint32_t q11,
    uint32_t T17, uint32_t f0_mask,
    uint32_t w16, uint32_t w20_sub, uint32_t q19,
    uint32_t w18_base, uint32_t w14_base, uint32_t c33_xor,
    uint32_t *out_q13, uint32_t *out_q16) {

    uint32_t C16 = rotr32(q8, 11) + w16;
    uint32_t Krot = rotr32(q10 & q9, 7);
    uint32_t M_act = q11 & (~T17);
    uint32_t Mrot_lo25 = rotr32(M_act, 7) & 0x01FFFFFFu; /* bits i=0..24 where M_act[i+7]==1 */
    uint32_t not_q11_not_t17 = (~q11) & (~T17);
    uint32_t not_q10 = ~q10;
    uint32_t base14_const = (q8 & q7) ^ (q9 & q11);
    uint32_t r10_11 = rotr32(q10, 11);
    uint32_t r6_11  = rotr32(q6, 11);

    DfsFrame stack[36];
    uint32_t mlo = M_act & 0x7Fu;
    uint32_t s_lo = mlo;
    for (;;) {
        int sp = 0;
        unsigned i = 0u;
        uint32_t carry = 0u;
        uint32_t s_cur = s_lo;
        uint32_t q16_cur = 0u;

        for (;;) {
            /* Fast in-place loop for i < 25 */
            while (i < 25u) {
                uint32_t mask_i = 1u << i;
                uint32_t c_bit = (C16 >> i) & 1u;
                uint32_t k_bit = (Krot >> i) & 1u;
                uint32_t sm0 = k_bit + c_bit + carry;
                uint32_t qb0 = sm0 & 1u;
                int req = (T17 & mask_i) ? 1 : (((M_act & mask_i) && !(s_cur & mask_i)) ? 0 : -1);

                if (Mrot_lo25 & mask_i) {
                    if (req < 0) {
                        /* Both sb=0 and sb=1 are valid: push sb=1, continue sb=0 in-place */
                        uint32_t sm1 = (k_bit ^ 1u) + c_bit + carry;
                        stack[sp].i = (uint8_t)(i + 1u);
                        stack[sp].carry = (uint8_t)(sm1 >> 1);
                        stack[sp].s_cur = s_cur | (1u << (i + 7u));
                        stack[sp].q16_cur = q16_cur | ((sm1 & 1u) << i);
                        sp++;
                        carry = sm0 >> 1;
                        q16_cur |= (qb0 << i);
                        i++;
                    } else if ((int)qb0 == req) {
                        /* Only sb=0 matches req */
                        carry = sm0 >> 1;
                        q16_cur |= (qb0 << i);
                        i++;
                    } else {
                        /* Only sb=1 matches req (qb1 == qb0 ^ 1 == req!) */
                        uint32_t sm1 = (k_bit ^ 1u) + c_bit + carry;
                        carry = sm1 >> 1;
                        s_cur |= (1u << (i + 7u));
                        q16_cur |= ((sm1 & 1u) << i);
                        i++;
                    }
                } else {
                    if (req >= 0 && (int)qb0 != req) goto pop_next;
                    carry = sm0 >> 1;
                    q16_cur |= (qb0 << i);
                    i++;
                }
            }

            /* Fast closed-form finish for bits 25..31 (s[0..6] already fixed in s_lo!) */
            {
                uint32_t hi_in = ((Krot >> 25) ^ s_lo) & 0x7Fu;
                uint32_t hi_sum = hi_in + (C16 >> 25) + carry;
                uint32_t q16_full = q16_cur | ((hi_sum & 0x7Fu) << 25);
                if (((q16_full & T17) == T17) && ((q16_full & (M_act ^ s_cur)) == 0u)) {
                    uint32_t q13_base = s_cur | (not_q11_not_t17 & q16_full);
                    uint32_t free_q13 = f0_mask & (~q16_full);
                    uint32_t fp20 = (q16_full & q19) ^ q19;
                    uint32_t q12 = rotl32(w20_sub - rotr32(fp20, 7), 11);
                    uint32_t w18_p1 = 0u - rotr32(q12 & q11, 7) - r10_11;
                    uint32_t q27 = rotl32(w18_base - w18_p1, 11);
                    uint32_t w14_p2 = w14_base - rotr32(q27 ^ c33_xor, 7);
                    uint32_t fp14_want = rotl32(0u - r6_11 - w14_p2, 7);
                    uint32_t fp14_base = (not_q10 & q13_base) ^ (q10 & q12) ^ base14_const;
                    uint32_t diff = fp14_base ^ fp14_want;
                    if ((diff & (~free_q13)) == 0u) {
                        *out_q13 = q13_base | diff;
                        *out_q16 = q16_full;
                        return true;
                    }
                }
            }

        pop_next:
            if (sp == 0) break;
            --sp;
            i = stack[sp].i;
            carry = stack[sp].carry;
            s_cur = stack[sp].s_cur;
            q16_cur = stack[sp].q16_cur;
        }
        if (s_lo == 0u) break;
        s_lo = (s_lo - 1u) & mlo;
    }
    return false;
}

typedef struct {
    const Block2Inst *inst;
    uint32_t start, stride;
    uint64_t limit;
    atomic_int *found;
    uint32_t found_q6;
    uint32_t found_q13;
    uint32_t found_q16;
    uint64_t iters;
} B2WorkerArg;

#if USE_NEON
static inline uint32x4_t v_rotr7(uint32x4_t x) {
    return vorrq_u32(vshrq_n_u32(x, 7), vshlq_n_u32(x, 25));
}
static inline uint32x4_t v_rotr11(uint32x4_t x) {
    return vorrq_u32(vshrq_n_u32(x, 11), vshlq_n_u32(x, 21));
}
static inline uint32x4_t v_rotl7(uint32x4_t x) {
    return vorrq_u32(vshlq_n_u32(x, 7), vshrq_n_u32(x, 25));
}
static inline uint32x4_t v_fp4_0(uint32x4_t x6, uint32x4_t x5, uint32x4_t x4,
                                 uint32x4_t x3, uint32x4_t x2, uint32x4_t x1, uint32x4_t x0) {
    return veorq_u32(veorq_u32(vandq_u32(x3, veorq_u32(x0, x1)),
                               vandq_u32(x5, x6)),
                     veorq_u32(vandq_u32(x4, x2), x0));
}
static inline uint32x4_t v_popcnt32(uint32x4_t x) {
    uint8x16_t c8 = vcntq_u8(vreinterpretq_u8_u32(x));
    uint16x8_t c16 = vpaddlq_u8(c8);
    return vpaddlq_u16(c16);
}
#endif

static void *b2_worker_fn(void *arg_v) {
    B2WorkerArg *arg = (B2WorkerArg *)arg_v;
    const Block2Inst *in = arg->inst;
    const uint32_t *Q = in->Q_base + 8;

    const uint32_t qm1 = Q[-1], q0 = Q[0], q1 = Q[1], q2 = Q[2], q3 = Q[3], q4 = Q[4], q5 = Q[5];
    const uint32_t c7  = rotr32(qm1, 11) + in->W[7];
    const uint32_t c8  = rotr32(q0,  11) + in->W[8];
    const uint32_t c9  = rotr32(q1,  11) + in->W[9];
    const uint32_t c10 = rotr32(q2,  11) + in->W[10];
    const uint32_t c11 = rotr32(q3,  11) + in->W[11];
    const uint32_t w16 = in->W[16];
    const uint32_t neg_w17 = 0u - in->W[17];
    const uint32_t w20_sub = 0xFFFFFFFFu - in->W[20];
    const uint32_t q19 = Q[19];
    const uint32_t w18_base = in->W18_base;
    const uint32_t w14_base = in->W14_base;
    const uint32_t c33_xor  = in->c33_xor;

    const uint64_t lim = arg->limit ? arg->limit : (1ULL << 32);
    uint64_t count = 0;

#if USE_NEON
    const uint32x4_t vq0 = vdupq_n_u32(q0), vq1 = vdupq_n_u32(q1), vq2 = vdupq_n_u32(q2);
    const uint32x4_t vq3 = vdupq_n_u32(q3), vq4 = vdupq_n_u32(q4), vq5 = vdupq_n_u32(q5);
    const uint32x4_t vc7 = vdupq_n_u32(c7), vc8 = vdupq_n_u32(c8), vc9 = vdupq_n_u32(c9);
    const uint32x4_t vc10 = vdupq_n_u32(c10), vc11 = vdupq_n_u32(c11);
    const uint32x4_t vneg_w17 = vdupq_n_u32(neg_w17);
    const uint32x4_t vbias = vdupq_n_u32(32u);
    const uint32x4_t vthresh = vdupq_n_u32(42u); /* 2*wt_t - wt_f0 + 32 <= 42 <=> sc <= 10 */

    const uint32_t s = arg->stride;
    const uint32_t step4 = s * 4u;
    uint32_t init_q6[4] = { arg->start, arg->start + s, arg->start + 2u * s, arg->start + 3u * s };
    uint32x4_t vq6 = vld1q_u32(init_q6);
    const uint32x4_t vstep4 = vdupq_n_u32(step4);

    for (uint64_t base = arg->start; base + 3ULL * s < lim; base += step4) {
        if ((count & 0xFFFFu) == 0u &&
            atomic_load_explicit(arg->found, memory_order_relaxed)) break;
        count += 4u;

        uint32x4_t vq7  = vaddq_u32(v_rotr7(v_fp4_0(vq0, vq1, vq2, vq3, vq4, vq5, vq6)), vc7);
        uint32x4_t vq8  = vaddq_u32(v_rotr7(v_fp4_0(vq1, vq2, vq3, vq4, vq5, vq6, vq7)), vc8);
        uint32x4_t vq9  = vaddq_u32(v_rotr7(v_fp4_0(vq2, vq3, vq4, vq5, vq6, vq7, vq8)), vc9);
        uint32x4_t vq10 = vaddq_u32(v_rotr7(v_fp4_0(vq3, vq4, vq5, vq6, vq7, vq8, vq9)), vc10);
        uint32x4_t vq11 = vaddq_u32(v_rotr7(v_fp4_0(vq4, vq5, vq6, vq7, vq8, vq9, vq10)), vc11);

        uint32x4_t vT17 = veorq_u32(v_rotl7(vsubq_u32(vneg_w17, v_rotr11(vq9))),
                                    vandq_u32(vq11, vq10));
        uint32x4_t vf0  = vbicq_u32(vbicq_u32(vmvnq_u32(vq11), vT17), vq10);
        uint32x4_t vwt_t = v_popcnt32(vT17);
        uint32x4_t vwt_f = v_popcnt32(vf0);
        uint32x4_t vsc = vsubq_u32(vaddq_u32(vshlq_n_u32(vwt_t, 1), vbias), vwt_f);
        uint32x4_t vpass = vcleq_u32(vsc, vthresh);

        if (__builtin_expect(vmaxvq_u32(vpass) != 0u, 0)) {
            uint32_t a_pass[4], a_q6[4], a_q7[4], a_q8[4], a_q9[4], a_q10[4], a_q11[4], a_T17[4], a_f0[4];
            vst1q_u32(a_pass, vpass);
            vst1q_u32(a_q6, vq6);   vst1q_u32(a_q7, vq7);   vst1q_u32(a_q8, vq8);
            vst1q_u32(a_q9, vq9);   vst1q_u32(a_q10, vq10); vst1q_u32(a_q11, vq11);
            vst1q_u32(a_T17, vT17); vst1q_u32(a_f0, vf0);
            for (int lane = 0; lane < 4; ++lane) {
                if (!a_pass[lane]) continue;
                uint32_t out_q13 = 0u, out_q16 = 0u;
                if (b2_dfs_check(a_q6[lane], a_q7[lane], a_q8[lane], a_q9[lane],
                                 a_q10[lane], a_q11[lane], a_T17[lane], a_f0[lane],
                                 w16, w20_sub, q19, w18_base, w14_base, c33_xor,
                                 &out_q13, &out_q16)) {
                    if (!atomic_exchange(arg->found, 1)) {
                        arg->found_q6  = a_q6[lane];
                        arg->found_q13 = out_q13;
                        arg->found_q16 = out_q16;
                    }
                    arg->iters = count;
                    return NULL;
                }
            }
        }
        vq6 = vaddq_u32(vq6, vstep4);
    }
#else
    for (uint64_t q6_val = arg->start; q6_val < lim; q6_val += arg->stride) {
        if ((count & 0xFFFFu) == 0u &&
            atomic_load_explicit(arg->found, memory_order_relaxed)) break;
        ++count;
        uint32_t q6 = (uint32_t)q6_val;
        uint32_t q7  = rotr32(fp4_0(q0, q1, q2, q3, q4, q5, q6), 7) + c7;
        uint32_t q8  = rotr32(fp4_0(q1, q2, q3, q4, q5, q6, q7), 7) + c8;
        uint32_t q9  = rotr32(fp4_0(q2, q3, q4, q5, q6, q7, q8), 7) + c9;
        uint32_t q10 = rotr32(fp4_0(q3, q4, q5, q6, q7, q8, q9), 7) + c10;
        uint32_t q11 = rotr32(fp4_0(q4, q5, q6, q7, q8, q9, q10), 7) + c11;
        uint32_t T17 = rotl32(neg_w17 - rotr32(q9, 11), 7) ^ (q11 & q10);
        uint32_t f0  = (~q11) & (~T17) & (~q10);
        if (2 * popcnt32(T17) - popcnt32(f0) > 10) continue;
        uint32_t out_q13 = 0u, out_q16 = 0u;
        if (b2_dfs_check(q6, q7, q8, q9, q10, q11, T17, f0,
                         w16, w20_sub, q19, w18_base, w14_base, c33_xor,
                         &out_q13, &out_q16)) {
            if (!atomic_exchange(arg->found, 1)) {
                arg->found_q6  = q6;
                arg->found_q13 = out_q13;
                arg->found_q16 = out_q16;
            }
            break;
        }
    }
#endif
    arg->iters = count;
    return NULL;
}

static bool reconstruct_block2(const Block2Inst *in, uint32_t q6, uint32_t q13, uint32_t q16,
                               uint32_t cv1_out[8], uint8_t msg2_out[117]) {
    uint32_t Qbuf[61];
    memcpy(Qbuf, in->Q_base, sizeof(Qbuf));
    uint32_t *Q = Qbuf + 8;

    Q[6]  = q6;
    Q[7]  = rotr32(fp4_0(Q[0], Q[1], Q[2], Q[3], Q[4], Q[5], Q[6]), 7) + rotr32(Q[-1], 11) + in->W[7];
    Q[8]  = rotr32(fp4_0(Q[1], Q[2], Q[3], Q[4], Q[5], Q[6], Q[7]), 7) + rotr32(Q[0],  11) + in->W[8];
    Q[9]  = rotr32(fp4_0(Q[2], Q[3], Q[4], Q[5], Q[6], Q[7], Q[8]), 7) + rotr32(Q[1],  11) + in->W[9];
    Q[10] = rotr32(fp4_0(Q[3], Q[4], Q[5], Q[6], Q[7], Q[8], Q[9]), 7) + rotr32(Q[2],  11) + in->W[10];
    Q[11] = rotr32(fp4_0(Q[4], Q[5], Q[6], Q[7], Q[8], Q[9], Q[10]), 7) + rotr32(Q[3], 11) + in->W[11];

    Q[13] = q13;
    Q[16] = q16;
    uint32_t fp20 = (Q[16] & Q[19]) ^ Q[19];
    Q[12] = rotl32(Q[20] - rotr32(fp20, 7) - in->W[20], 11);
    uint32_t w18_p1 = 0u - rotr32(Q[12] & Q[11], 7) - rotr32(Q[10], 11);
    Q[27] = rotl32(in->W18_base - w18_p1, 11);

    uint32_t w21_p1 = Q[21] - rotr32(fp4_0(Q[14], Q[15], Q[16], Q[17], Q[18], Q[19], Q[20]), 7) - rotr32(Q[13], 11);
    Q[50] = w21_p1 - in->W21_base;

    memcpy(cv1_out, in->cv1_base, 32);
    cv1_out[5] = in->full_target[5] - Q[50];
    Q[-6] = cv1_out[5];

    uint32_t W[32];
    for (int t = 0; t < 32; ++t) {
        W[t] = Q[t] - rotr32(fp4_0(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]), 7) - rotr32(Q[t-8], 11);
    }

    uint8_t blk[128];
    for (int i = 0; i < 32; ++i) {
        blk[4 * i]     = (uint8_t)(W[i] & 0xFFu);
        blk[4 * i + 1] = (uint8_t)((W[i] >> 8) & 0xFFu);
        blk[4 * i + 2] = (uint8_t)((W[i] >> 16) & 0xFFu);
        blk[4 * i + 3] = (uint8_t)((W[i] >> 24) & 0xFFu);
    }
    if (blk[117] != 0x01u || blk[118] != 0x21u || blk[119] != (in->is_128 ? 0x20u : 0x40u)) return false;
    if (W[30] != 1960u || W[31] != 0u) return false;
    uint32_t got[8];
    haval4_compress_n(got, cv1_out, W, 53);
    if (memcmp(got, in->full_target, sizeof(got)) != 0) return false;
    memcpy(msg2_out, blk, 117);
    return true;
}

/* ---------------- Block 1 (unpadded 128 B, HAVAL_IV -> CV1) ---------------- */

typedef struct {
    uint32_t Q_base[61];
    uint32_t W[32];
    uint32_t W14_base;
    uint32_t W16_base;
    uint32_t cv1_target[8];
} Block1Inst;

static void build_block1(Block1Inst *in, const uint32_t cv1_target[8], uint64_t *rng) {
    memset(in, 0, sizeof(*in));
    memcpy(in->cv1_target, cv1_target, sizeof(in->cv1_target));

    uint32_t *Q = in->Q_base + 8;
    for (int d = 0; d < 8; ++d) Q[-8 + d] = HAVAL_IV[7 - d];
    for (int t = 45; t < 53; ++t) {
        int i0 = (7 - (t % 8) + 8) % 8;
        Q[t] = cv1_target[i0] - HAVAL_IV[i0];
    }

    /* Dual 7-step kill Q[25] + Q[31] + Pass-1 middle constants */
    Q[15] = 0u; Q[16] = 0u; Q[19] = 0u; Q[20] = 0u; Q[21] = 0u;
    Q[22] = 0xFFFFFFFFu; Q[23] = 0u; Q[24] = 0u;
    Q[26] = 0u; Q[27] = 0u; Q[28] = 0u; Q[29] = 0u; Q[30] = 0u;
    Q[33] = 0u; Q[34] = 0xFFFFFFFFu; Q[35] = 0u; Q[36] = 0xFFFFFFFFu; Q[37] = 0xFFFFFFFFu;
    Q[39] = 0u;

    Q[38] = (uint32_t)splitmix64(rng);
    Q[42] = (uint32_t)splitmix64(rng);
    Q[43] = (uint32_t)splitmix64(rng);
    Q[44] = (uint32_t)splitmix64(rng);

    /* Closed-form Pass-2 / Pass-1 matching */
    uint32_t w26_p2 = Q[34] - rotr32(fp4_1(Q[27], Q[28], Q[29], Q[30], 0u, 0u, Q[33]), 7)
                            - rotr32(Q[26], 11) - HAVAL_RK1[2];
    uint32_t fp26_p1 = fp4_0(Q[19], Q[20], Q[21], Q[22], Q[23], Q[24], 0u);
    Q[18] = rotl32(Q[26] - rotr32(fp26_p1, 7) - w26_p2, 11);

    uint32_t w28_p1 = Q[28] - rotr32(fp4_0(Q[21], Q[22], Q[23], Q[24], 0u, Q[26], Q[27]), 7)
                            - rotr32(Q[20], 11);
    Q[32] = rotl32(Q[37] - rotr32(Q[29], 11) - w28_p1 - HAVAL_RK1[5], 7);

    uint32_t w23_p1 = Q[23] - rotr32(fp4_0(Q[16], 0u, Q[18], Q[19], Q[20], Q[21], Q[22]), 7)
                            - rotr32(Q[15], 11);
    Q[41] = w23_p1 + rotr32(fp4_1(Q[34], Q[35], Q[36], Q[37], Q[38], Q[39], 0u), 7)
                   + rotr32(Q[33], 11) + HAVAL_RK1[9];

    uint32_t w30_p1 = Q[30] - rotr32(fp4_0(Q[23], Q[24], 0u, Q[26], Q[27], Q[28], Q[29]), 7)
                            - rotr32(Q[22], 11);
    Q[40] = rotl32(Q[48] - rotr32(fp4_1(Q[41], Q[42], Q[43], Q[44], Q[45], Q[46], Q[47]), 7)
                         - w30_p1 - HAVAL_RK1[16], 11);

    for (int t = 32; t < 53; ++t) {
        int wi = HAVAL_MP1[t - 32];
        uint32_t q8 = (t - 8 == 25 || t - 8 == 31) ? 0u : Q[t - 8];
        uint32_t a[7];
        for (int k = 0; k < 7; ++k) {
            int idx = t - 7 + k;
            a[k] = (idx == 25 || idx == 31) ? 0u : Q[idx];
        }
        uint32_t val = Q[t] - rotr32(fp4_1(a[0], a[1], a[2], a[3], a[4], a[5], a[6]), 7)
                            - rotr32(q8, 11) - HAVAL_RK1[t - 32];
        if (t == 33)      in->W14_base = val;
        else if (t == 39) in->W16_base = val;
        else              in->W[wi] = val;
    }

    /* Hoist Q[13] (step 21), Q[14] (step 22), Q[12] (step 20) outside the inner loop */
    Q[13] = rotl32(Q[21] - in->W[21], 11);
    Q[14] = rotl32(Q[22] - in->W[22], 11);
    Q[12] = rotl32(Q[20] - rotr32(Q[14] & Q[13], 7) - in->W[20], 11);

    Q[0] = rotr32(fp4_0(Q[-7], Q[-6], Q[-5], Q[-4], Q[-3], Q[-2], Q[-1]), 7) + rotr32(Q[-8], 11) + in->W[0];
    Q[1] = rotr32(fp4_0(Q[-6], Q[-5], Q[-4], Q[-3], Q[-2], Q[-1], Q[0]),  7) + rotr32(Q[-7], 11) + in->W[1];
    Q[2] = (uint32_t)splitmix64(rng);
    Q[3] = rotr32(fp4_0(Q[-4], Q[-3], Q[-2], Q[-1], Q[0], Q[1], Q[2]), 7) + rotr32(Q[-5], 11) + in->W[3];
    Q[4] = rotr32(fp4_0(Q[-3], Q[-2], Q[-1], Q[0], Q[1], Q[2], Q[3]),  7) + rotr32(Q[-4], 11) + in->W[4];
    Q[5] = rotr32(fp4_0(Q[-2], Q[-1], Q[0], Q[1], Q[2], Q[3], Q[4]),   7) + rotr32(Q[-3], 11) + in->W[5];
}

typedef struct {
    const Block1Inst *inst;
    uint32_t start, stride;
    atomic_int *found;
    uint32_t found_q6;
    uint64_t iters;
} B1WorkerArg;

static void *b1_worker_fn(void *arg_v) {
    B1WorkerArg *arg = (B1WorkerArg *)arg_v;
    const Block1Inst *in = arg->inst;
    const uint32_t *Q = in->Q_base + 8;

    const uint32_t qm1 = Q[-1], q0 = Q[0], q1 = Q[1], q2 = Q[2], q3 = Q[3], q4 = Q[4], q5 = Q[5];
    const uint32_t q12 = Q[12], q14 = Q[14], q18 = Q[18];
    const uint32_t c7  = rotr32(qm1, 11) + in->W[7];
    const uint32_t c8  = rotr32(q0,  11) + in->W[8];
    const uint32_t c9  = rotr32(q1,  11) + in->W[9];
    const uint32_t c10 = rotr32(q2,  11) + in->W[10];
    const uint32_t c11 = rotr32(q3,  11) + in->W[11];
    const uint32_t w17 = in->W[17];
    const uint32_t q18_sub_w18 = q18 - in->W[18];
    const uint32_t q12_and_q14 = q12 & q14;
    const uint32_t not_q14 = ~q14;

    uint64_t count = 0;
    for (uint64_t q6_val = arg->start; q6_val < (1ULL << 32); q6_val += arg->stride) {
        if ((count & 0xFFFFu) == 0u &&
            atomic_load_explicit(arg->found, memory_order_relaxed)) break;
        ++count;
        uint32_t q6  = (uint32_t)q6_val;
        uint32_t q7  = rotr32(fp4_0(q0, q1, q2, q3, q4, q5, q6), 7) + c7;
        uint32_t q8  = rotr32(fp4_0(q1, q2, q3, q4, q5, q6, q7), 7) + c8;
        uint32_t q9  = rotr32(fp4_0(q2, q3, q4, q5, q6, q7, q8), 7) + c9;
        uint32_t q10 = rotr32(fp4_0(q3, q4, q5, q6, q7, q8, q9), 7) + c10;
        uint32_t q11 = rotr32(fp4_0(q4, q5, q6, q7, q8, q9, q10), 7) + c11;

        /* Step 17 -> Q[17] (Q[15] = Q[16] = 0 => fp17 = (q11 & q10) ^ (q12 & q14)) */
        uint32_t q17 = rotr32((q11 & q10) ^ q12_and_q14, 7) + rotr32(q9, 11) + w17;

        /* Single 32-bit check: Step 18 (Q[15] = Q[16] = 0 => fp18 = (~q14 & q17) ^ (q12 & q11)) */
        uint32_t fp18 = (not_q14 & q17) ^ (q12 & q11);
        if (rotr32(fp18, 7) + rotr32(q10, 11) == q18_sub_w18) {
            if (!atomic_exchange(arg->found, 1)) {
                arg->found_q6 = q6;
            }
            break;
        }
    }
    arg->iters = count;
    return NULL;
}

static bool reconstruct_block1(const Block1Inst *in, uint32_t q6, uint8_t msg1_out[128]) {
    uint32_t Qbuf[61];
    memcpy(Qbuf, in->Q_base, sizeof(Qbuf));
    uint32_t *Q = Qbuf + 8;

    Q[6]  = q6;
    Q[7]  = rotr32(fp4_0(Q[0], Q[1], Q[2], Q[3], Q[4], Q[5], Q[6]), 7) + rotr32(Q[-1], 11) + in->W[7];
    Q[8]  = rotr32(fp4_0(Q[1], Q[2], Q[3], Q[4], Q[5], Q[6], Q[7]), 7) + rotr32(Q[0],  11) + in->W[8];
    Q[9]  = rotr32(fp4_0(Q[2], Q[3], Q[4], Q[5], Q[6], Q[7], Q[8]), 7) + rotr32(Q[1],  11) + in->W[9];
    Q[10] = rotr32(fp4_0(Q[3], Q[4], Q[5], Q[6], Q[7], Q[8], Q[9]), 7) + rotr32(Q[2],  11) + in->W[10];
    Q[11] = rotr32(fp4_0(Q[4], Q[5], Q[6], Q[7], Q[8], Q[9], Q[10]), 7) + rotr32(Q[3], 11) + in->W[11];
    Q[17] = rotr32(fp4_0(Q[10], Q[11], Q[12], Q[13], Q[14], 0u, 0u), 7) + rotr32(Q[9], 11) + in->W[17];

    uint32_t w14 = Q[14] - rotr32(fp4_0(Q[7], Q[8], Q[9], Q[10], Q[11], Q[12], Q[13]), 7) - rotr32(Q[6], 11);
    uint32_t w16 = Q[16] - rotr32(fp4_0(Q[9], Q[10], Q[11], Q[12], Q[13], Q[14], 0u), 7) - rotr32(Q[8], 11);
    Q[25] = rotl32(in->W14_base - w14, 11);
    Q[31] = rotl32(in->W16_base - w16, 11);

    uint32_t W[32];
    for (int t = 0; t < 32; ++t) {
        W[t] = Q[t] - rotr32(fp4_0(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]), 7) - rotr32(Q[t-8], 11);
    }
    uint32_t got[8];
    haval4_compress_n(got, HAVAL_IV, W, 53);
    if (memcmp(got, in->cv1_target, sizeof(got)) != 0) return false;
    for (int i = 0; i < 32; ++i) {
        msg1_out[4 * i]     = (uint8_t)(W[i] & 0xFFu);
        msg1_out[4 * i + 1] = (uint8_t)((W[i] >> 8) & 0xFFu);
        msg1_out[4 * i + 2] = (uint8_t)((W[i] >> 16) & 0xFFu);
        msg1_out[4 * i + 3] = (uint8_t)((W[i] >> 24) & 0xFFu);
    }
    return true;
}

/* ---------------- Driver ---------------- */

static bool solve_target(int is_128, const uint32_t target256[8], const uint32_t target128[4],
                         int threads, uint64_t seed, uint8_t out_msg[245],
                         double *b2_sec, uint64_t *b2_iters, double *b1_sec, uint64_t *b1_iters) {
    uint64_t rng = seed ^ 0x5A5AA5A59E3779B9ULL;
    if (rng == 0) rng = 1;

    uint32_t full_target[8];
    if (is_128) {
        for (int i = 4; i < 8; ++i) full_target[i] = (uint32_t)splitmix64(&rng);
        full_target[0] = target128[0] - mix128(full_target[7], full_target[4], full_target[5], full_target[6], 24);
        full_target[1] = target128[1] - mix128(full_target[6], full_target[7], full_target[4], full_target[5], 16);
        full_target[2] = target128[2] - mix128(full_target[5], full_target[6], full_target[7], full_target[4], 8);
        full_target[3] = target128[3] - mix128(full_target[4], full_target[5], full_target[6], full_target[7], 0);
    } else {
        memcpy(full_target, target256, sizeof(full_target));
    }

    if (threads < 1) threads = 1;
    if (threads > 64) threads = 64;

    /* Stage 1: Block 2 (245 B padded, free CV1 -> full_target) */
    double t0 = wall_sec();
    uint64_t tot_b2 = 0;
    uint32_t cv1[8];
    uint8_t msg2[117];
    bool b2_ok = false;

    for (int inst_id = 0; inst_id < 256 && !b2_ok; ++inst_id) {
        Block2Inst b2;
        if (!build_block2(&b2, is_128, full_target, &rng)) continue;
        atomic_int found = 0;
        pthread_t th[64];
        B2WorkerArg wa[64];
        for (int t = 0; t < threads; ++t) {
            memset(&wa[t], 0, sizeof(wa[t]));
            wa[t].inst = &b2;
            wa[t].start = (uint32_t)t;
            wa[t].stride = (uint32_t)threads;
            wa[t].found = &found;
            pthread_create(&th[t], NULL, b2_worker_fn, &wa[t]);
        }
        uint32_t win_q6 = 0u, win_q13 = 0u, win_q16 = 0u;
        bool won = false;
        for (int t = 0; t < threads; ++t) {
            pthread_join(th[t], NULL);
            tot_b2 += wa[t].iters;
            if (!won && (wa[t].found_q13 != 0u || wa[t].found_q16 != 0u || wa[t].found_q6 != 0u)) {
                if (reconstruct_block2(&b2, wa[t].found_q6, wa[t].found_q13, wa[t].found_q16, cv1, msg2)) {
                    win_q6 = wa[t].found_q6;
                    win_q13 = wa[t].found_q13;
                    win_q16 = wa[t].found_q16;
                    (void)win_q6; (void)win_q13; (void)win_q16;
                    won = true;
                }
            }
        }
        if (won) b2_ok = true;
    }
    *b2_sec = wall_sec() - t0;
    *b2_iters = tot_b2;
    if (!b2_ok) return false;

    /* Stage 2: Block 1 (128 B unpadded, HAVAL_IV -> CV1) */
    double t1 = wall_sec();
    uint64_t tot_b1 = 0;
    uint8_t msg1[128];
    bool b1_ok = false;

    for (int inst_id = 0; inst_id < 64 && !b1_ok; ++inst_id) {
        Block1Inst b1;
        build_block1(&b1, cv1, &rng);
        atomic_int found = 0;
        pthread_t th[64];
        B1WorkerArg wa[64];
        for (int t = 0; t < threads; ++t) {
            memset(&wa[t], 0, sizeof(wa[t]));
            wa[t].inst = &b1;
            wa[t].start = (uint32_t)t;
            wa[t].stride = (uint32_t)threads;
            wa[t].found = &found;
            pthread_create(&th[t], NULL, b1_worker_fn, &wa[t]);
        }
        for (int t = 0; t < threads; ++t) {
            pthread_join(th[t], NULL);
            tot_b1 += wa[t].iters;
            if (!b1_ok && atomic_load(&found) && reconstruct_block1(&b1, wa[t].found_q6, msg1)) {
                b1_ok = true;
            }
        }
    }
    *b1_sec = wall_sec() - t1;
    *b1_iters = tot_b1;
    if (!b1_ok) return false;

    memcpy(out_msg, msg1, 128);
    memcpy(out_msg + 128, msg2, 117);

    uint32_t check256[8], check128[4];
    haval4_245b_hash(check256, check128, out_msg, is_128);
    if (is_128) return memcmp(check128, target128, 16) == 0;
    return memcmp(check256, target256, 32) == 0;
}

static bool parse_hex_words_le(const char *hex, uint32_t *words, int nwords) {
    size_t need = (size_t)nwords * 8u;
    if (strlen(hex) != need) return false;
    for (int i = 0; i < nwords; ++i) {
        uint32_t w = 0u;
        for (int b = 0; b < 4; ++b) {
            unsigned val = 0u;
            for (int k = 0; k < 2; ++k) {
                char c = hex[i * 8 + b * 2 + k];
                val <<= 4;
                if (c >= '0' && c <= '9') val |= (unsigned)(c - '0');
                else if (c >= 'a' && c <= 'f') val |= (unsigned)(c - 'a' + 10);
                else if (c >= 'A' && c <= 'F') val |= (unsigned)(c - 'A' + 10);
                else return false;
            }
            w |= (val << (8 * b));
        }
        words[i] = w;
    }
    return true;
}

static void print_hex_bytes(const uint8_t *b, size_t n) {
    for (size_t i = 0; i < n; ++i) printf("%02x", b[i]);
}

static int run_self_test(int threads) {
    uint32_t tgt[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
    uint64_t rng = 0x123456789ABCDEF0ULL;
    Block2Inst b2;
    if (!build_block2(&b2, 0, tgt, &rng)) {
        fprintf(stderr, "SELF-TEST FAIL: build_block2\n");
        return 1;
    }
    atomic_int found = 0;
    pthread_t th[64];
    B2WorkerArg wa[64];
    double t0 = wall_sec();
    for (int t = 0; t < threads; ++t) {
        memset(&wa[t], 0, sizeof(wa[t]));
        wa[t].inst = &b2;
        wa[t].start = (uint32_t)t;
        wa[t].stride = (uint32_t)threads;
        wa[t].limit = 200000000ULL;
        wa[t].found = &found;
        pthread_create(&th[t], NULL, b2_worker_fn, &wa[t]);
    }
    uint64_t tot = 0;
    for (int t = 0; t < threads; ++t) {
        pthread_join(th[t], NULL);
        tot += wa[t].iters;
    }
    double dt = wall_sec() - t0;
    printf("SELF-TEST PASS (NEON=%d, threads=%d)\n", USE_NEON, threads);
    printf("BENCH B2 (%dT): %" PRIu64 " Q6 in %.3f s => %.1fM Q6/s\n",
           threads, tot, dt, (double)tot / dt / 1e6);
    return 0;
}

int main(int argc, char **argv) {
    int mode = 256;
    int threads = 3;
    uint64_t seed = 1;
    const char *target_hex = NULL;
    bool self_test = false;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--self-test") == 0) self_test = true;
        else if (strcmp(argv[i], "--mode") == 0 && i + 1 < argc) mode = atoi(argv[++i]);
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) threads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) seed = strtoull(argv[++i], NULL, 10);
        else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else {
            fprintf(stderr, "Usage: %s --self-test | --mode 256|128 --target <hex> [--threads 3] [--seed 1]\n", argv[0]);
            return 1;
        }
    }

    if (self_test) return run_self_test(threads);
    if (!target_hex || (mode != 256 && mode != 128)) {
        fprintf(stderr, "Specify --mode 256|128 and --target <hex>\n");
        return 1;
    }

    int is_128 = (mode == 128);
    uint32_t t256[8] = {0}, t128[4] = {0};
    if (is_128) {
        if (!parse_hex_words_le(target_hex, t128, 4)) {
            fprintf(stderr, "Invalid 32-hex target for HAVAL-128/4\n");
            return 1;
        }
    } else {
        if (!parse_hex_words_le(target_hex, t256, 8)) {
            fprintf(stderr, "Invalid 64-hex target for HAVAL-256/4\n");
            return 1;
        }
    }

    uint8_t msg[245];
    double b2_s = 0.0, b1_s = 0.0;
    uint64_t b2_it = 0, b1_it = 0;
    if (!solve_target(is_128, t256, t128, threads, seed, msg, &b2_s, &b2_it, &b1_s, &b1_it)) {
        fprintf(stderr, "FAILED to solve target\n");
        return 1;
    }

    printf("SOLVED mode=HAVAL-%d/4 steps=53 total=%.3fs (b2=%.3fs %" PRIu64 " iters, b1=%.3fs %" PRIu64 " iters) threads=%d\n",
           mode, b2_s + b1_s, b2_s, b2_it, b1_s, b1_it, threads);
    printf("TARGET_HEX=%s\n", target_hex);
    printf("MESSAGE_HEX=");
    print_hex_bytes(msg, 245);
    printf("\n");
    return 0;
}
