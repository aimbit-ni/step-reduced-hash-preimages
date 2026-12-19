/*
 * Standalone C11 preimage solver for 53-step 2-block padded HAVAL-256/5 and HAVAL-128/5
 * (245-byte messages, 2 x 128-byte blocks, standard IV, official 5-pass HAVAL v1 padding).
 *
 * Algebraic method:
 *   1. Block 2 (245 B padded, free chaining state CV1 -> target):
 *      - Exact 7-step cross-boundary kill of Q_25 (decoupling W[14] at step 33 while leaving
 *        Q_29, Q_30, Q_31 free to solve PAD29, W[30] = 1960, W[31] = 0 in O(1)).
 *      - Wrap-around feed-forward kill Q_50 <-> Q_{-6} = target[5] - Q_50:
 *        setting Q_{-5} = 0 (Q_51 = target[4]), Q_{-2} = ~0 (Q_46 = target[1] - ~0), and
 *        Q_47 = Q_48 = Q_49 = 0 eliminates Q_{-6} from steps 0..1 (landing in unused W[2])
 *        and eliminates Q_50 from steps 51..52, decoupling W[21] (step 50) completely.
 *      - With Q_36 = Q_38 = 0, Q_41 solves W[23] = 0 and Q_40 solves step 48 (W[30] = 1960)
 *        in O(1). All Pass-2 words freeze outside the loop; iterating Q_6 peels (16->12,
 *        20->14, 22->19, 17->17) and checks the single 32-bit equality at step 18.
 *   2. Block 1 (unpadded 128 B, standard HAVAL IV -> CV1):
 *      - Exact dual 7-step kill of Q_25 + Q_27 (decoupling W[14] at step 33 and W[18] at
 *        step 35 simultaneously; W[25] and W[27] are unused in Pass 2).
 *      - Q_34 solves W[26], Q_37 solves W[28], Q_41 solves W[23] = 1, Q_40 solves step 48
 *        (W[30] == W[30]_P1). Q_14 and Q_13 hoist outside the loop; iterating Q_6 peels
 *        (16->12, 17->17) and checks the single 32-bit equality at step 20.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread haval5_n53_2block.c -o haval5_n53_2block
 *
 * Usage:
 *   ./haval5_n53_2block --self-test [--threads 3]
 *   ./haval5_n53_2block --mode 256 --target <64-hex> [--threads 3] [--seed 1]
 *   ./haval5_n53_2block --mode 128 --target <32-hex> [--threads 3] [--seed 1]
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

static inline uint32_t fp5_1(uint32_t x6, uint32_t x5, uint32_t x4,
                             uint32_t x3, uint32_t x2, uint32_t x1, uint32_t x0) {
    return (x2 & (x6 ^ x1)) ^ (x5 & x4) ^ (x0 & x3) ^ x6;
}

static inline uint32_t fp5_2(uint32_t x6, uint32_t x5, uint32_t x4,
                             uint32_t x3, uint32_t x2, uint32_t x1, uint32_t x0) {
    return (x3 & ((x4 & ~x0) ^ (x1 & x2) ^ x6 ^ x5))
         ^ (x1 & (x4 ^ x2))
         ^ (x0 & x2)
         ^ x5;
}

static inline uint32_t mix128(uint32_t a0, uint32_t a1, uint32_t a2, uint32_t a3, unsigned n) {
    uint32_t tmp = (a0 & 0x000000FFu)
                 | (a1 & 0x0000FF00u)
                 | (a2 & 0x00FF0000u)
                 | (a3 & 0xFF000000u);
    return n > 0u ? rotl32(tmp, n) : tmp;
}

static void haval5_compress_n(uint32_t st_out[8], const uint32_t cv[8], const uint32_t w[32], int steps) {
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
        uint32_t t = (p == 0) ? fp5_1(x6, x5, x4, x3, x2, x1, x0)
                              : fp5_2(x6, x5, x4, x3, x2, x1, x0);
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

static void haval5_245b_hash(uint32_t out256[8], uint32_t out128[4], const uint8_t msg[245], int is_128) {
    uint32_t w1[32], w2[32], s[8];
    words_from_block(w1, msg);
    haval5_compress_n(s, HAVAL_IV, w1, 53);

    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg + 128, 117);
    buf[117] = 0x01u;
    buf[118] = 0x29u; /* version 1 | (5 passes << 3) */
    buf[119] = is_128 ? 0x20u : 0x40u;
    uint64_t bit_len = 245u * 8u;
    for (int i = 0; i < 8; ++i) buf[120 + i] = (uint8_t)((bit_len >> (8 * i)) & 0xFFu);
    words_from_block(w2, buf);
    haval5_compress_n(s, s, w2, 53);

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

/* ---------------- Block 2 (245 B padded, free CV1 -> full_target) ---------------- */

typedef struct {
    int is_128;
    uint32_t Q_base[61]; /* Q_base[t + 8] = Q[t], t in -8..52 */
    uint32_t W[32];
    uint32_t W14_base;
    uint32_t W21_base;
    uint32_t full_target[8];
    uint32_t cv1_base[8];
} Block2Inst;

static void build_block2(Block2Inst *in, int is_128, const uint32_t full_target[8], uint64_t *rng) {
    memset(in, 0, sizeof(*in));
    in->is_128 = is_128;
    memcpy(in->full_target, full_target, sizeof(in->full_target));

    uint32_t *Q = in->Q_base + 8;
    /* Wrap-around kill Q[50] <-> Q[-6] */
    Q[47] = 0u;
    Q[48] = 0u;
    Q[49] = 0u;
    Q[51] = full_target[4];               /* forces Q[-5] = 0 */
    Q[46] = full_target[1] - 0xFFFFFFFFu; /* forces Q[-2] = ~0 */
    Q[45] = (uint32_t)splitmix64(rng);
    Q[52] = (uint32_t)splitmix64(rng);
    Q[50] = 0u;

    for (int t = 45; t < 53; ++t) {
        int i0 = (7 - (t % 8) + 8) % 8;
        in->cv1_base[i0] = full_target[i0] - Q[t];
    }
    for (int d = 0; d < 8; ++d) Q[-8 + d] = in->cv1_base[7 - d];

    /* Fixed constants for Q[25] kill + Pass-1 middle peel */
    Q[13] = 0u; Q[15] = 0xFFFFFFFFu; Q[16] = 0u; Q[18] = 0u;
    Q[20] = 0u; Q[21] = 0u; Q[22] = 0u; Q[23] = 0xFFFFFFFFu;
    Q[24] = 0u; Q[26] = 0u; Q[28] = 0u;
    Q[36] = 0u; Q[38] = 0u;

    Q[27] = (uint32_t)splitmix64(rng);
    Q[32] = (uint32_t)splitmix64(rng);
    Q[33] = (uint32_t)splitmix64(rng);
    Q[35] = (uint32_t)splitmix64(rng);
    Q[39] = (uint32_t)splitmix64(rng);
    Q[42] = (uint32_t)splitmix64(rng);
    Q[43] = (uint32_t)splitmix64(rng);
    Q[44] = (uint32_t)splitmix64(rng);

    uint32_t b116 = (uint32_t)(splitmix64(rng) & 0xFFu);
    uint32_t pad29 = (is_128 ? 0x20290100u : 0x40290100u) | b116;

    Q[29] = pad29 + rotr32(fp5_1(Q[22], Q[23], Q[24], 0u, Q[26], Q[27], Q[28]), 7) + rotr32(Q[21], 11);
    Q[30] = 1960u + rotr32(fp5_1(Q[23], Q[24], 0u, Q[26], Q[27], Q[28], Q[29]), 7) + rotr32(Q[22], 11);
    Q[31] = 0u    + rotr32(fp5_1(Q[24], 0u, Q[26], Q[27], Q[28], Q[29], Q[30]), 7) + rotr32(Q[23], 11);

    uint32_t w26 = Q[26] - rotr32(fp5_1(0u, Q[20], Q[21], Q[22], Q[23], Q[24], 0u), 7) - rotr32(Q[18], 11);
    Q[34] = w26 + rotr32(fp5_2(Q[27], Q[28], Q[29], Q[30], Q[31], Q[32], Q[33]), 7) + rotr32(Q[26], 11) + HAVAL_RK1[2];

    uint32_t w28 = Q[28] - rotr32(fp5_1(Q[21], Q[22], Q[23], Q[24], 0u, Q[26], Q[27]), 7) - rotr32(Q[20], 11);
    Q[37] = w28 + rotr32(fp5_2(Q[30], Q[31], Q[32], Q[33], Q[34], Q[35], Q[36]), 7) + rotr32(Q[29], 11) + HAVAL_RK1[5];

    /* W[23]_P1 == 0 identically (Q[23] = ~0, Q[15] = ~0, fp5_1(0, q17, 0, q19, 0, 0, 0) = 0) */
    Q[41] = 0u + rotr32(fp5_2(Q[34], Q[35], Q[36], Q[37], Q[38], Q[39], 0u), 7) + rotr32(Q[33], 11) + HAVAL_RK1[9];
    Q[40] = rotl32(Q[48] - rotr32(fp5_2(Q[41], Q[42], Q[43], Q[44], Q[45], Q[46], Q[47]), 7) - 1960u - HAVAL_RK1[16], 11);

    for (int t = 32; t < 53; ++t) {
        int wi = HAVAL_MP1[t - 32];
        uint32_t q8 = (t - 8 == 25 || t - 8 == 50) ? 0u : Q[t - 8];
        uint32_t a[7];
        for (int k = 0; k < 7; ++k) {
            int idx = t - 7 + k;
            a[k] = (idx == 25 || idx == 50) ? 0u : Q[idx];
        }
        uint32_t val = Q[t] - rotr32(fp5_2(a[0], a[1], a[2], a[3], a[4], a[5], a[6]), 7) - rotr32(q8, 11) - HAVAL_RK1[t - 32];
        if (t == 33)      in->W14_base = val;
        else if (t == 50) in->W21_base = val;
        else              in->W[wi] = val;
    }
    in->W[29] = pad29;
    in->W[30] = 1960u;
    in->W[31] = 0u;

    /* Forward Pass-1 prefix Q[0..5] (Q[-6] is killed in steps 0 and 1!) */
    Q[0] = rotr32(fp5_1(Q[-7], 0u, Q[-5], Q[-4], Q[-3], Q[-2], Q[-1]), 7) + rotr32(Q[-8], 11) + in->W[0];
    Q[1] = rotr32(fp5_1(0u, Q[-5], Q[-4], Q[-3], Q[-2], Q[-1], Q[0]),  7) + rotr32(Q[-7], 11) + in->W[1];
    Q[2] = (uint32_t)splitmix64(rng);
    Q[3] = rotr32(fp5_1(Q[-4], Q[-3], Q[-2], Q[-1], Q[0], Q[1], Q[2]), 7) + rotr32(Q[-5], 11) + in->W[3];
    Q[4] = rotr32(fp5_1(Q[-3], Q[-2], Q[-1], Q[0], Q[1], Q[2], Q[3]),  7) + rotr32(Q[-4], 11) + in->W[4];
    Q[5] = rotr32(fp5_1(Q[-2], Q[-1], Q[0], Q[1], Q[2], Q[3], Q[4]),   7) + rotr32(Q[-3], 11) + in->W[5];
}

typedef struct {
    const Block2Inst *inst;
    uint32_t start, stride;
    atomic_int *found;
    uint32_t found_q6;
    uint64_t iters;
} B2WorkerArg;

static void *b2_worker_fn(void *arg_v) {
    B2WorkerArg *arg = (B2WorkerArg *)arg_v;
    const Block2Inst *in = arg->inst;
    const uint32_t *Q = in->Q_base + 8;

    const uint32_t qm1 = Q[-1], q0 = Q[0], q1 = Q[1], q2 = Q[2], q3 = Q[3], q4 = Q[4], q5 = Q[5];
    const uint32_t c_q7  = rotr32(qm1, 11) + in->W[7];
    const uint32_t c_q8  = rotr32(q0,  11) + in->W[8];
    const uint32_t c_q9  = rotr32(q1,  11) + in->W[9];
    const uint32_t c_q10 = rotr32(q2,  11) + in->W[10];
    const uint32_t c_q11 = rotr32(q3,  11) + in->W[11];

    const uint32_t neg_w16 = 0u - in->W[16];
    const uint32_t neg_w20 = 0u - in->W[20];
    const uint32_t w17     = in->W[17];
    const uint32_t neg_w18 = 0u - in->W[18];

    uint64_t q6_val = arg->start;
    uint64_t count = 0;
    for (; q6_val < (1ULL << 32); q6_val += arg->stride) {
        if ((count & 0xFFFFu) == 0u) {
            if (atomic_load_explicit(arg->found, memory_order_relaxed)) break;
        }
        ++count;
        uint32_t q6 = (uint32_t)q6_val;

        uint32_t q7  = rotr32(fp5_1(q0, q1, q2, q3, q4, q5, q6), 7) + c_q7;
        uint32_t q8  = rotr32(fp5_1(q1, q2, q3, q4, q5, q6, q7), 7) + c_q8;
        uint32_t q9  = rotr32(fp5_1(q2, q3, q4, q5, q6, q7, q8), 7) + c_q9;
        uint32_t q10 = rotr32(fp5_1(q3, q4, q5, q6, q7, q8, q9), 7) + c_q10;
        uint32_t q11 = rotr32(fp5_1(q4, q5, q6, q7, q8, q9, q10), 7) + c_q11;

        uint32_t q12 = rotl32(neg_w16 - rotr32(q8, 11), 7) ^ (q10 & q11) ^ q9;
        uint32_t q14 = rotl32(neg_w20 - rotr32(q12, 11), 7);
        /* step 17: fp5_1(q10, q11, q12, 0, q14, ~0, 0) = (q14 & ~q10) ^ (q11 & q12) ^ q10 */
        uint32_t fp17 = (q14 & ~q10) ^ (q11 & q12) ^ q10;
        uint32_t q17 = rotr32(fp17, 7) + rotr32(q9, 11) + w17;

        /* Single 32-bit check: step 18 (Q[18] == 0) */
        uint32_t fp18 = fp5_1(q11, q12, 0u, q14, 0xFFFFFFFFu, 0u, q17);
        if (rotr32(fp18, 7) + rotr32(q10, 11) == neg_w18) {
            if (!atomic_exchange(arg->found, 1)) {
                arg->found_q6 = q6;
            }
            break;
        }
    }
    arg->iters = count;
    return NULL;
}

static bool reconstruct_block2(const Block2Inst *in, uint32_t q6, uint32_t cv1_out[8], uint8_t msg2_out[117]) {
    uint32_t Qbuf[61];
    memcpy(Qbuf, in->Q_base, sizeof(Qbuf));
    uint32_t *Q = Qbuf + 8;

    Q[6]  = q6;
    Q[7]  = rotr32(fp5_1(Q[0], Q[1], Q[2], Q[3], Q[4], Q[5], Q[6]), 7) + rotr32(Q[-1], 11) + in->W[7];
    Q[8]  = rotr32(fp5_1(Q[1], Q[2], Q[3], Q[4], Q[5], Q[6], Q[7]), 7) + rotr32(Q[0],  11) + in->W[8];
    Q[9]  = rotr32(fp5_1(Q[2], Q[3], Q[4], Q[5], Q[6], Q[7], Q[8]), 7) + rotr32(Q[1],  11) + in->W[9];
    Q[10] = rotr32(fp5_1(Q[3], Q[4], Q[5], Q[6], Q[7], Q[8], Q[9]), 7) + rotr32(Q[2],  11) + in->W[10];
    Q[11] = rotr32(fp5_1(Q[4], Q[5], Q[6], Q[7], Q[8], Q[9], Q[10]), 7) + rotr32(Q[3], 11) + in->W[11];

    Q[12] = rotl32(0u - rotr32(Q[8], 11) - in->W[16], 7) ^ (Q[10] & Q[11]) ^ Q[9];
    Q[14] = rotl32(0u - rotr32(Q[12], 11) - in->W[20], 7);
    Q[19] = ~rotl32(0u - rotr32(Q[14], 11) - in->W[22], 7);
    Q[17] = rotr32(fp5_1(Q[10], Q[11], Q[12], Q[13], Q[14], Q[15], Q[16]), 7) + rotr32(Q[9], 11) + in->W[17];

    uint32_t w14 = Q[14] - rotr32(fp5_1(Q[7], Q[8], Q[9], Q[10], Q[11], Q[12], Q[13]), 7) - rotr32(Q[6], 11);
    Q[25] = rotl32(in->W14_base - w14, 11);

    uint32_t w21 = Q[21] - rotr32(fp5_1(Q[14], Q[15], Q[16], Q[17], Q[18], Q[19], Q[20]), 7) - rotr32(Q[13], 11);
    Q[50] = w21 - in->W21_base;

    memcpy(cv1_out, in->cv1_base, sizeof(in->cv1_base));
    cv1_out[5] = in->full_target[5] - Q[50];
    Q[-6] = cv1_out[5];

    uint32_t W[32];
    for (int t = 0; t < 32; ++t) {
        W[t] = Q[t] - rotr32(fp5_1(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]), 7) - rotr32(Q[t-8], 11);
    }
    uint8_t blk[128];
    for (int i = 0; i < 32; ++i) {
        blk[4 * i]     = (uint8_t)(W[i] & 0xFFu);
        blk[4 * i + 1] = (uint8_t)((W[i] >> 8) & 0xFFu);
        blk[4 * i + 2] = (uint8_t)((W[i] >> 16) & 0xFFu);
        blk[4 * i + 3] = (uint8_t)((W[i] >> 24) & 0xFFu);
    }
    if (blk[117] != 0x01u || blk[118] != 0x29u || blk[119] != (in->is_128 ? 0x20u : 0x40u)) return false;
    if (W[30] != 1960u || W[31] != 0u) return false;
    uint32_t got[8];
    haval5_compress_n(got, cv1_out, W, 53);
    if (memcmp(got, in->full_target, sizeof(got)) != 0) return false;
    memcpy(msg2_out, blk, 117);
    return true;
}

/* ---------------- Block 1 (unpadded 128 B, HAVAL_IV -> CV1) ---------------- */

typedef struct {
    uint32_t Q_base[61];
    uint32_t W[32];
    uint32_t W14_base;
    uint32_t W18_base;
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

    /* Dual 7-step kill Q[25] + Q[27] + Pass-1 middle constants */
    Q[15] = 0xFFFFFFFFu; Q[16] = 0u; Q[18] = 0u; Q[19] = 0u; Q[20] = 0u;
    Q[21] = 0u; Q[22] = 0u; Q[23] = 0u; Q[24] = 0u;
    Q[26] = 0u; Q[28] = 0u; Q[29] = 0xFFFFFFFFu; Q[30] = 0u;
    Q[36] = 0u; Q[38] = 0u;

    Q[31] = (uint32_t)splitmix64(rng);
    Q[32] = (uint32_t)splitmix64(rng);
    Q[33] = (uint32_t)splitmix64(rng);
    Q[35] = (uint32_t)splitmix64(rng);
    Q[39] = (uint32_t)splitmix64(rng);
    Q[42] = (uint32_t)splitmix64(rng);
    Q[43] = (uint32_t)splitmix64(rng);
    Q[44] = (uint32_t)splitmix64(rng);

    uint32_t w26 = Q[26] - rotr32(fp5_1(Q[19], Q[20], Q[21], Q[22], Q[23], Q[24], 0u), 7) - rotr32(Q[18], 11);
    Q[34] = w26 + rotr32(fp5_2(0u, Q[28], Q[29], Q[30], Q[31], Q[32], Q[33]), 7) + rotr32(Q[26], 11) + HAVAL_RK1[2];

    uint32_t w28 = Q[28] - rotr32(fp5_1(Q[21], Q[22], Q[23], Q[24], 0u, Q[26], 0u), 7) - rotr32(Q[20], 11);
    Q[37] = w28 + rotr32(fp5_2(Q[30], Q[31], Q[32], Q[33], Q[34], Q[35], Q[36]), 7) + rotr32(Q[29], 11) + HAVAL_RK1[5];

    /* W[23]_P1 == 1 identically (Q[23]=0, Q[15]=~0, fp=0) */
    uint32_t w23 = 0u - rotr32(0xFFFFFFFFu, 11); /* == 1u */
    Q[41] = w23 + rotr32(fp5_2(Q[34], Q[35], Q[36], Q[37], Q[38], Q[39], 0u), 7) + rotr32(Q[33], 11) + HAVAL_RK1[9];

    uint32_t w30 = Q[30] - rotr32(fp5_1(Q[23], Q[24], 0u, Q[26], 0u, Q[28], Q[29]), 7) - rotr32(Q[22], 11);
    Q[40] = rotl32(Q[48] - rotr32(fp5_2(Q[41], Q[42], Q[43], Q[44], Q[45], Q[46], Q[47]), 7) - w30 - HAVAL_RK1[16], 11);

    for (int t = 32; t < 53; ++t) {
        int wi = HAVAL_MP1[t - 32];
        uint32_t q8 = (t - 8 == 25 || t - 8 == 27) ? 0u : Q[t - 8];
        uint32_t a[7];
        for (int k = 0; k < 7; ++k) {
            int idx = t - 7 + k;
            a[k] = (idx == 25 || idx == 27) ? 0u : Q[idx];
        }
        uint32_t val = Q[t] - rotr32(fp5_2(a[0], a[1], a[2], a[3], a[4], a[5], a[6]), 7) - rotr32(q8, 11) - HAVAL_RK1[t - 32];
        if (t == 33)      in->W14_base = val;
        else if (t == 35) in->W18_base = val;
        else              in->W[wi] = val;
    }

    /* Hoist Q[14] (from step 22) and Q[13] (from step 21) outside the inner loop! */
    Q[14] = rotl32(0u - rotr32(0xFFFFFFFFu, 7) - in->W[22], 11);
    Q[13] = rotl32(0u - rotr32(Q[14], 7) - in->W[21], 11);

    Q[0] = rotr32(fp5_1(Q[-7], Q[-6], Q[-5], Q[-4], Q[-3], Q[-2], Q[-1]), 7) + rotr32(Q[-8], 11) + in->W[0];
    Q[1] = rotr32(fp5_1(Q[-6], Q[-5], Q[-4], Q[-3], Q[-2], Q[-1], Q[0]),  7) + rotr32(Q[-7], 11) + in->W[1];
    Q[2] = (uint32_t)splitmix64(rng);
    Q[3] = rotr32(fp5_1(Q[-4], Q[-3], Q[-2], Q[-1], Q[0], Q[1], Q[2]), 7) + rotr32(Q[-5], 11) + in->W[3];
    Q[4] = rotr32(fp5_1(Q[-3], Q[-2], Q[-1], Q[0], Q[1], Q[2], Q[3]),  7) + rotr32(Q[-4], 11) + in->W[4];
    Q[5] = rotr32(fp5_1(Q[-2], Q[-1], Q[0], Q[1], Q[2], Q[3], Q[4]),   7) + rotr32(Q[-3], 11) + in->W[5];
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
    const uint32_t q13 = Q[13], q14 = Q[14];
    const uint32_t c_q7  = rotr32(qm1, 11) + in->W[7];
    const uint32_t c_q8  = rotr32(q0,  11) + in->W[8];
    const uint32_t c_q9  = rotr32(q1,  11) + in->W[9];
    const uint32_t c_q10 = rotr32(q2,  11) + in->W[10];
    const uint32_t c_q11 = rotr32(q3,  11) + in->W[11];

    const uint32_t neg_w16 = 0u - in->W[16];
    const uint32_t w17     = in->W[17];
    const uint32_t neg_w20 = 0u - in->W[20];
    const uint32_t q13_and_q14 = q13 & q14;
    const uint32_t not_q13 = ~q13;

    uint64_t q6_val = arg->start;
    uint64_t count = 0;
    for (; q6_val < (1ULL << 32); q6_val += arg->stride) {
        if ((count & 0xFFFFu) == 0u) {
            if (atomic_load_explicit(arg->found, memory_order_relaxed)) break;
        }
        ++count;
        uint32_t q6 = (uint32_t)q6_val;

        uint32_t q7  = rotr32(fp5_1(q0, q1, q2, q3, q4, q5, q6), 7) + c_q7;
        uint32_t q8  = rotr32(fp5_1(q1, q2, q3, q4, q5, q6, q7), 7) + c_q8;
        uint32_t q9  = rotr32(fp5_1(q2, q3, q4, q5, q6, q7, q8), 7) + c_q9;
        uint32_t q10 = rotr32(fp5_1(q3, q4, q5, q6, q7, q8, q9), 7) + c_q10;
        uint32_t q11 = rotr32(fp5_1(q4, q5, q6, q7, q8, q9, q10), 7) + c_q11;

        uint32_t q12 = rotl32(neg_w16 - rotr32(q8, 11), 7) ^ (q9 & not_q13) ^ q13_and_q14 ^ (q10 & q11);
        uint32_t fp17 = fp5_1(q10, q11, q12, q13, q14, 0xFFFFFFFFu, 0u);
        uint32_t q17 = rotr32(fp17, 7) + rotr32(q9, 11) + w17;

        /* Single 32-bit check: step 20 (Q[20] == 0) */
        /* fp5_1(q13, q14, ~0, 0, q17, 0, 0) = (q17 & q13) ^ q14 ^ q13 */
        uint32_t fp20 = (q17 & q13) ^ q14 ^ q13;
        if (rotr32(fp20, 7) + rotr32(q12, 11) == neg_w20) {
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
    Q[7]  = rotr32(fp5_1(Q[0], Q[1], Q[2], Q[3], Q[4], Q[5], Q[6]), 7) + rotr32(Q[-1], 11) + in->W[7];
    Q[8]  = rotr32(fp5_1(Q[1], Q[2], Q[3], Q[4], Q[5], Q[6], Q[7]), 7) + rotr32(Q[0],  11) + in->W[8];
    Q[9]  = rotr32(fp5_1(Q[2], Q[3], Q[4], Q[5], Q[6], Q[7], Q[8]), 7) + rotr32(Q[1],  11) + in->W[9];
    Q[10] = rotr32(fp5_1(Q[3], Q[4], Q[5], Q[6], Q[7], Q[8], Q[9]), 7) + rotr32(Q[2],  11) + in->W[10];
    Q[11] = rotr32(fp5_1(Q[4], Q[5], Q[6], Q[7], Q[8], Q[9], Q[10]), 7) + rotr32(Q[3], 11) + in->W[11];

    Q[12] = rotl32(0u - rotr32(Q[8], 11) - in->W[16], 7) ^ (Q[13] & (Q[9] ^ Q[14])) ^ (Q[10] & Q[11]) ^ Q[9];
    Q[17] = rotr32(fp5_1(Q[10], Q[11], Q[12], Q[13], Q[14], Q[15], Q[16]), 7) + rotr32(Q[9], 11) + in->W[17];

    uint32_t w14 = Q[14] - rotr32(fp5_1(Q[7], Q[8], Q[9], Q[10], Q[11], Q[12], Q[13]), 7) - rotr32(Q[6], 11);
    Q[25] = rotl32(in->W14_base - w14, 11);

    uint32_t w18 = Q[18] - rotr32(fp5_1(Q[11], Q[12], Q[13], Q[14], Q[15], Q[16], Q[17]), 7) - rotr32(Q[10], 11);
    Q[27] = rotl32(in->W18_base - w18, 11);

    uint32_t W[32];
    for (int t = 0; t < 32; ++t) {
        W[t] = Q[t] - rotr32(fp5_1(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]), 7) - rotr32(Q[t-8], 11);
    }
    uint32_t got[8];
    haval5_compress_n(got, HAVAL_IV, W, 53);
    if (memcmp(got, in->cv1_target, sizeof(got)) != 0) return false;
    for (int i = 0; i < 32; ++i) {
        msg1_out[4 * i]     = (uint8_t)(W[i] & 0xFFu);
        msg1_out[4 * i + 1] = (uint8_t)((W[i] >> 8) & 0xFFu);
        msg1_out[4 * i + 2] = (uint8_t)((W[i] >> 16) & 0xFFu);
        msg1_out[4 * i + 3] = (uint8_t)((W[i] >> 24) & 0xFFu);
    }
    return true;
}

static bool solve_target(int is_128, const uint32_t target256[8], const uint32_t target128[4],
                         int threads, uint64_t seed, uint8_t out_msg[245],
                         double *b2_sec, uint64_t *b2_iters, double *b1_sec, uint64_t *b1_iters) {
    if (threads < 1) threads = 1;
    if (threads > 3) threads = 3;
    uint64_t rng = seed ^ 0x9E3779B97F4A7C15ULL;

    uint32_t full_s[8];
    if (is_128) {
        for (int i = 4; i < 8; ++i) full_s[i] = (uint32_t)splitmix64(&rng);
        full_s[0] = target128[0] - mix128(full_s[7], full_s[4], full_s[5], full_s[6], 24);
        full_s[1] = target128[1] - mix128(full_s[6], full_s[7], full_s[4], full_s[5], 16);
        full_s[2] = target128[2] - mix128(full_s[5], full_s[6], full_s[7], full_s[4], 8);
        full_s[3] = target128[3] - mix128(full_s[4], full_s[5], full_s[6], full_s[7], 0);
    } else {
        memcpy(full_s, target256, sizeof(full_s));
    }

    /* Phase 1: Solve Block 2 -> (CV1, msg[128..244]) */
    uint32_t cv1[8];
    bool b2_ok = false;
    uint64_t tot2 = 0;
    double t2_0 = wall_sec();
    for (int attempt = 0; attempt < 32 && !b2_ok; ++attempt) {
        Block2Inst inst;
        build_block2(&inst, is_128, full_s, &rng);
        atomic_int found = 0;
        pthread_t tids[3];
        B2WorkerArg args[3];
        for (int t = 0; t < threads; ++t) {
            args[t].inst = &inst;
            args[t].start = (uint32_t)t;
            args[t].stride = (uint32_t)threads;
            args[t].found = &found;
            args[t].found_q6 = 0;
            args[t].iters = 0;
            pthread_create(&tids[t], NULL, b2_worker_fn, &args[t]);
        }
        for (int t = 0; t < threads; ++t) {
            pthread_join(tids[t], NULL);
            tot2 += args[t].iters;
        }
        if (atomic_load(&found)) {
            for (int t = 0; t < threads; ++t) {
                if (reconstruct_block2(&inst, args[t].found_q6, cv1, out_msg + 128)) {
                    b2_ok = true;
                    break;
                }
            }
        }
    }
    *b2_sec = wall_sec() - t2_0;
    *b2_iters = tot2;
    if (!b2_ok) return false;

    /* Phase 2: Solve Block 1 (HAVAL_IV -> CV1) -> msg[0..127] */
    bool b1_ok = false;
    uint64_t tot1 = 0;
    double t1_0 = wall_sec();
    for (int attempt = 0; attempt < 32 && !b1_ok; ++attempt) {
        Block1Inst inst;
        build_block1(&inst, cv1, &rng);
        atomic_int found = 0;
        pthread_t tids[3];
        B1WorkerArg args[3];
        for (int t = 0; t < threads; ++t) {
            args[t].inst = &inst;
            args[t].start = (uint32_t)t;
            args[t].stride = (uint32_t)threads;
            args[t].found = &found;
            args[t].found_q6 = 0;
            args[t].iters = 0;
            pthread_create(&tids[t], NULL, b1_worker_fn, &args[t]);
        }
        for (int t = 0; t < threads; ++t) {
            pthread_join(tids[t], NULL);
            tot1 += args[t].iters;
        }
        if (atomic_load(&found)) {
            for (int t = 0; t < threads; ++t) {
                if (reconstruct_block1(&inst, args[t].found_q6, out_msg)) {
                    b1_ok = true;
                    break;
                }
            }
        }
    }
    *b1_sec = wall_sec() - t1_0;
    *b1_iters = tot1;
    if (!b1_ok) return false;

    /* Final end-to-end 2-block verification */
    uint32_t got256[8] = {0}, got128[4] = {0};
    haval5_245b_hash(got256, got128, out_msg, is_128);
    if (is_128) return memcmp(got128, target128, sizeof(got128)) == 0;
    return memcmp(got256, target256, sizeof(got256)) == 0;
}

static bool parse_hex_words_le(const char *hex, uint32_t *out, int nwords) {
    if ((int)strlen(hex) != nwords * 8) return false;
    for (int i = 0; i < nwords; ++i) {
        uint8_t b[4];
        for (int j = 0; j < 4; ++j) {
            unsigned v = 0;
            if (sscanf(hex + i * 8 + j * 2, "%2x", &v) != 1) return false;
            b[j] = (uint8_t)v;
        }
        out[i] = (uint32_t)b[0] | ((uint32_t)b[1] << 8)
               | ((uint32_t)b[2] << 16) | ((uint32_t)b[3] << 24);
    }
    return true;
}

int main(int argc, char **argv) {
    bool self_test = false;
    int mode = 256;
    const char *target_hex = NULL;
    int threads = 3;
    uint64_t seed = 1ULL;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--self-test") == 0) self_test = true;
        else if (strcmp(argv[i], "--mode") == 0 && i + 1 < argc) mode = atoi(argv[++i]);
        else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) threads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) seed = strtoull(argv[++i], NULL, 10);
    }

    if (self_test) {
        uint32_t z8[8] = {0}, z4[4] = {0};
        uint8_t msg[245];
        double s2 = 0.0, s1 = 0.0;
        uint64_t i2 = 0, i1 = 0;
        if (!solve_target(0, z8, z4, threads, 1ULL, msg, &s2, &i2, &s1, &i1)) return 1;
        printf("SELF_TEST HAVAL-256/5 N=53 (245B, 2-block): PASS (%.3f s = B2 %.3f s [%" PRIu64 "] + B1 %.3f s [%" PRIu64 "])\n",
               s2 + s1, s2, i2, s1, i1);
        if (!solve_target(1, z8, z4, threads, 1ULL, msg, &s2, &i2, &s1, &i1)) return 1;
        printf("SELF_TEST HAVAL-128/5 N=53 (245B, 2-block): PASS (%.3f s = B2 %.3f s [%" PRIu64 "] + B1 %.3f s [%" PRIu64 "])\n",
               s2 + s1, s2, i2, s1, i1);
        return 0;
    }

    if (!target_hex || (mode != 256 && mode != 128)) {
        fprintf(stderr, "Usage: %s --self-test | --mode 256|128 --target <hex> [--threads 3] [--seed 1]\n", argv[0]);
        return 1;
    }

    uint32_t t256[8] = {0}, t128[4] = {0};
    if (mode == 256) {
        if (!parse_hex_words_le(target_hex, t256, 8)) { fprintf(stderr, "Invalid 64-hex target.\n"); return 1; }
    } else {
        if (!parse_hex_words_le(target_hex, t128, 4)) { fprintf(stderr, "Invalid 32-hex target.\n"); return 1; }
    }

    uint8_t msg[245];
    double s2 = 0.0, s1 = 0.0;
    uint64_t i2 = 0, i1 = 0;
    if (!solve_target(mode == 128, t256, t128, threads, seed, msg, &s2, &i2, &s1, &i1)) {
        fprintf(stderr, "Solve failed.\n");
        return 1;
    }
    printf("STATUS: PASS\n");
    printf("FAMILY: %s\n", mode == 128 ? "haval1285" : "haval2565");
    printf("STEPS: 53\n");
    printf("LEN: 245\n");
    printf("TARGET: %s\n", target_hex);
    printf("MESSAGE_HEX: ");
    for (int i = 0; i < 245; ++i) printf("%02x", msg[i]);
    printf("\n");
    printf("WALL_SEC: %.3f\n", s2 + s1);
    printf("B2_SEC: %.3f\n", s2);
    printf("B2_ITERS: %" PRIu64 "\n", i2);
    printf("B1_SEC: %.3f\n", s1);
    printf("B1_ITERS: %" PRIu64 "\n", i1);
    printf("RATE_M_S: %.2f\n", (double)(i2 + i1) / ((s2 + s1) * 1e6));
    return 0;
}
