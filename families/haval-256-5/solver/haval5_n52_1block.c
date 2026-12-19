/*
 * Standalone C11 preimage solver for 52-step padded HAVAL-256/5 and HAVAL-128/5
 * (1-block padded 117-byte messages, 128-byte block, 5-pass HAVAL v1).
 *
 * Algebraic method:
 *   1. Exact 7-step cross-boundary kill of Q_25 (Q_21 = Q_22 = Q_24 = Q_26 = Q_28 = 0)
 *      in Pass 1 (FP5_1) and Pass 2 (FP5_2): Q_25 disappears from steps 26..32 completely,
 *      appearing ONLY in W[25] (unused until step 61) and linearly (-ROTR(Q_25, 11)) in
 *      Pass-2 step 33 (W[14]), thereby decoupling W[14] completely for all N <= 61.
 *   2. Exact O(1) boundary & Pass-2 setup (<10 us):
 *      Fixing Q_13=~0, Q_15=0, Q_16=~0, Q_18=0, Q_20=~0, Q_23=~0 makes W[23]_P1 == ~0
 *      identically; Q_29, Q_30, Q_31 solve exact 117-byte padding (PAD29, W[30]=936, W[31]=0);
 *      Q_34, Q_37 solve W[26], W[28]; Q_36=Q_38=0 kills Q_40 in step 41 so Q_41 solves
 *      W[23]=~0 and step 48 (W[30]=936) solves Q_40 linearly in O(1).
 *   3. Zero Pass-2 recomputation inside the inner loop:
 *      All Pass-2 words W[0..23] (except free W[2], W[6], W[14], W[17]) and prefix Q[0..5]
 *      are frozen outside the loop. Iterating Q_6 in 0..2^32-1 evaluates Q_7..Q_11, peels
 *      4 closed-form XOR/ROTL steps (step 16 -> Q_14, step 21 -> Q_17, step 22 -> Q_19,
 *      step 18 -> Q_12), and checks the single 32-bit equality at step 20 (~1-3 s on 3T CPU).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread haval5_n52_1block.c -o haval5_n52_1block
 *
 * Usage:
 *   ./haval5_n52_1block --self-test
 *   ./haval5_n52_1block --mode 256 --target <64-hex> [--threads 3] [--seed 1]
 *   ./haval5_n52_1block --mode 128 --target <32-hex> [--threads 3] [--seed 1]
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
    /* F1(x3, x4, x1, x0, x5, x2, x6) */
    return (x2 & (x6 ^ x1)) ^ (x5 & x4) ^ (x0 & x3) ^ x6;
}

static inline uint32_t fp5_2(uint32_t x6, uint32_t x5, uint32_t x4,
                             uint32_t x3, uint32_t x2, uint32_t x1, uint32_t x0) {
    /* F2(x6, x2, x1, x0, x3, x4, x5) */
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

static void haval5_compress_n(uint32_t st_out[8], const uint32_t w[32], int steps) {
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
        uint32_t t = (p == 0) ? fp5_1(x6, x5, x4, x3, x2, x1, x0)
                              : fp5_2(x6, x5, x4, x3, x2, x1, x0);
        uint32_t wi = (p == 0) ? w[j] : w[HAVAL_MP1[j]];
        uint32_t rk = (p == 0) ? 0u : HAVAL_RK1[j];
        st[i0] = rotr32(t, 7) + rotr32(x7, 11) + wi + rk;
    }
    for (int i = 0; i < 8; ++i) st_out[i] = st[i] + HAVAL_IV[i];
}

static void haval5_117b_words(uint32_t w[32], const uint8_t msg[117], int is_128) {
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, 117);
    buf[117] = 0x01u;
    buf[118] = 0x29u; /* version 1 | (5 passes << 3) */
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

static void haval2565_n52_hash(uint32_t out[8], const uint8_t msg[117]) {
    uint32_t w[32];
    haval5_117b_words(w, msg, 0);
    haval5_compress_n(out, w, 52);
}

static void haval1285_n52_hash(uint32_t out[4], const uint8_t msg[117]) {
    uint32_t w[32], s[8];
    haval5_117b_words(w, msg, 1);
    haval5_compress_n(s, w, 52);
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

static double wall_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

typedef struct {
    int is_128;
    uint32_t Q_base[60]; /* index t+8 -> Q[t], t in -8..51 */
    uint32_t W[32];
    uint32_t W14_base;
    uint32_t target256[8];
    uint32_t target128[4];
} Instance;

static void build_instance(Instance *in, int is_128, const uint32_t target256[8],
                           const uint32_t target128[4], uint64_t *rng) {
    memset(in, 0, sizeof(*in));
    in->is_128 = is_128;
    if (is_128) memcpy(in->target128, target128, sizeof(in->target128));
    else        memcpy(in->target256, target256, sizeof(in->target256));

    uint32_t full_s[8];
    if (is_128) {
        for (int i = 4; i < 8; ++i) full_s[i] = (uint32_t)splitmix64(rng);
        full_s[0] = target128[0] - mix128(full_s[7], full_s[4], full_s[5], full_s[6], 24);
        full_s[1] = target128[1] - mix128(full_s[6], full_s[7], full_s[4], full_s[5], 16);
        full_s[2] = target128[2] - mix128(full_s[5], full_s[6], full_s[7], full_s[4], 8);
        full_s[3] = target128[3] - mix128(full_s[4], full_s[5], full_s[6], full_s[7], 0);
    } else {
        memcpy(full_s, target256, sizeof(full_s));
    }

    uint32_t *Q = in->Q_base + 8;
    for (int d = 0; d < 8; ++d) Q[-8 + d] = HAVAL_IV[7 - d];
    for (int t = 44; t < 52; ++t) {
        int i0 = (7 - (t % 8) + 8) % 8;
        Q[t] = full_s[i0] - HAVAL_IV[i0];
    }

    /* Fixed constants from Q25-kill N=52 */
    Q[13] = 0xFFFFFFFFu; Q[15] = 0u; Q[16] = 0xFFFFFFFFu;
    Q[18] = 0u; Q[20] = 0xFFFFFFFFu; Q[21] = 0u; Q[22] = 0u;
    Q[23] = 0xFFFFFFFFu; Q[24] = 0u; Q[26] = 0u; Q[28] = 0u;
    Q[36] = 0u; Q[38] = 0u;

    /* Free random Pass-2 registers */
    Q[27] = (uint32_t)splitmix64(rng);
    Q[32] = (uint32_t)splitmix64(rng);
    Q[33] = (uint32_t)splitmix64(rng);
    Q[35] = (uint32_t)splitmix64(rng);
    Q[39] = (uint32_t)splitmix64(rng);
    Q[42] = (uint32_t)splitmix64(rng);
    Q[43] = (uint32_t)splitmix64(rng);

    uint32_t b116 = (uint32_t)(splitmix64(rng) & 0xFFu);
    uint32_t pad29 = (is_128 ? 0x20290100u : 0x40290100u) | b116;

    /* O(1) exact boundary & Pass-2 solves */
    Q[29] = pad29 + rotr32(fp5_1(Q[22], Q[23], Q[24], 0u, Q[26], Q[27], Q[28]), 7) + rotr32(Q[21], 11);
    Q[30] = 936u  + rotr32(fp5_1(Q[23], Q[24], 0u, Q[26], Q[27], Q[28], Q[29]), 7) + rotr32(Q[22], 11);
    Q[31] = 0u    + rotr32(fp5_1(Q[24], 0u, Q[26], Q[27], Q[28], Q[29], Q[30]), 7) + rotr32(Q[23], 11);

    uint32_t w26 = Q[26] - rotr32(fp5_1(0u, Q[20], Q[21], Q[22], Q[23], Q[24], 0u), 7) - rotr32(Q[18], 11);
    Q[34] = w26 + rotr32(fp5_2(Q[27], Q[28], Q[29], Q[30], Q[31], Q[32], Q[33]), 7) + rotr32(Q[26], 11) + HAVAL_RK1[2];

    uint32_t w28 = Q[28] - rotr32(fp5_1(Q[21], Q[22], Q[23], Q[24], 0u, Q[26], Q[27]), 7) - rotr32(Q[20], 11);
    Q[37] = w28 + rotr32(fp5_2(Q[30], Q[31], Q[32], Q[33], Q[34], Q[35], Q[36]), 7) + rotr32(Q[29], 11) + HAVAL_RK1[5];

    /* Q[36]=Q[38]=0 kills Q[40] in step 41 -> Q[41] solves W[23] == ~0 */
    Q[41] = 0xFFFFFFFFu + rotr32(fp5_2(Q[34], Q[35], Q[36], Q[37], Q[38], Q[39], 0u), 7) + rotr32(Q[33], 11) + HAVAL_RK1[9];

    /* Step 48 (W[30] == 936) -> solves Q[40] linearly (-ROTR(Q[40], 11)) */
    Q[40] = rotl32(Q[48] - rotr32(fp5_2(Q[41], Q[42], Q[43], Q[44], Q[45], Q[46], Q[47]), 7) - 936u - HAVAL_RK1[16], 11);

    /* Compute all Pass-2 words once */
    for (int t = 32; t < 52; ++t) {
        int wi = HAVAL_MP1[t - 32];
        uint32_t q7 = (t - 8 == 25) ? 0u : Q[t - 8];
        uint32_t a[7];
        for (int k = 0; k < 7; ++k) a[k] = (t - 7 + k == 25) ? 0u : Q[t - 7 + k];
        uint32_t val = Q[t] - rotr32(fp5_2(a[0], a[1], a[2], a[3], a[4], a[5], a[6]), 7) - rotr32(q7, 11) - HAVAL_RK1[t - 32];
        if (t == 33) in->W14_base = val;
        else         in->W[wi] = val;
    }
    in->W[29] = pad29;
    in->W[30] = 936u;
    in->W[31] = 0u;

    /* Precompute Pass-1 prefix Q[0..5] (with Q[2] = random) */
    Q[0] = rotr32(fp5_1(Q[-7], Q[-6], Q[-5], Q[-4], Q[-3], Q[-2], Q[-1]), 7) + rotr32(Q[-8], 11) + in->W[0];
    Q[1] = rotr32(fp5_1(Q[-6], Q[-5], Q[-4], Q[-3], Q[-2], Q[-1], Q[0]),  7) + rotr32(Q[-7], 11) + in->W[1];
    Q[2] = (uint32_t)splitmix64(rng);
    in->W[2] = Q[2] - rotr32(fp5_1(Q[-5], Q[-4], Q[-3], Q[-2], Q[-1], Q[0], Q[1]), 7) - rotr32(Q[-6], 11);
    Q[3] = rotr32(fp5_1(Q[-4], Q[-3], Q[-2], Q[-1], Q[0], Q[1], Q[2]), 7) + rotr32(Q[-5], 11) + in->W[3];
    Q[4] = rotr32(fp5_1(Q[-3], Q[-2], Q[-1], Q[0], Q[1], Q[2], Q[3]),  7) + rotr32(Q[-4], 11) + in->W[4];
    Q[5] = rotr32(fp5_1(Q[-2], Q[-1], Q[0], Q[1], Q[2], Q[3], Q[4]),   7) + rotr32(Q[-3], 11) + in->W[5];
}

typedef struct {
    const Instance *inst;
    uint32_t start, stride;
    atomic_int *found;
    uint32_t found_q6;
    uint64_t iters;
} WorkerArg;

static void *worker_fn(void *arg_v) {
    WorkerArg *arg = (WorkerArg *)arg_v;
    const Instance *in = arg->inst;
    const uint32_t *Q = in->Q_base + 8;

    const uint32_t qm1 = Q[-1], q0 = Q[0], q1 = Q[1], q2 = Q[2], q3 = Q[3], q4 = Q[4], q5 = Q[5];
    const uint32_t c_q7  = rotr32(qm1, 11) + in->W[7];
    const uint32_t c_q8  = rotr32(q0,  11) + in->W[8];
    const uint32_t c_q9  = rotr32(q1,  11) + in->W[9];
    const uint32_t c_q10 = rotr32(q2,  11) + in->W[10];
    const uint32_t c_q11 = rotr32(q3,  11) + in->W[11];

    const uint32_t c_w16 = 0xFFFFFFFFu - in->W[16];
    const uint32_t c_q17 = rotl32(1u - in->W[21], 7);
    const uint32_t neg_w22 = 0u - in->W[22];
    const uint32_t neg_w18 = 0u - in->W[18];
    const uint32_t want_w20 = 0xFFFFFFFFu - in->W[20];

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

        /* 4 closed-form peel steps */
        uint32_t q14 = rotl32(c_w16 - rotr32(q8, 11), 7) ^ (q10 & q11);
        uint32_t q17 = c_q17 ^ q14;
        uint32_t q19 = rotl32(neg_w22 - rotr32(q14, 11), 7) ^ q17;
        uint32_t q12 = rotl32(neg_w18 - rotr32(q10, 11), 7) ^ (q17 & q14) ^ q11;

        /* Single 32-bit check: step 20 */
        uint32_t lhs = rotr32(~(q17 ^ q19), 7) + rotr32(q12, 11);
        if (lhs == want_w20) {
            if (!atomic_exchange(arg->found, 1)) {
                arg->found_q6 = q6;
            }
            break;
        }
    }
    arg->iters = count;
    return NULL;
}

static bool reconstruct_msg(const Instance *in, uint32_t q6, uint8_t msg[117]) {
    uint32_t Qbuf[60];
    memcpy(Qbuf, in->Q_base, sizeof(Qbuf));
    uint32_t *Q = Qbuf + 8;

    Q[6]  = q6;
    Q[7]  = rotr32(fp5_1(Q[0], Q[1], Q[2], Q[3], Q[4], Q[5], Q[6]), 7) + rotr32(Q[-1], 11) + in->W[7];
    Q[8]  = rotr32(fp5_1(Q[1], Q[2], Q[3], Q[4], Q[5], Q[6], Q[7]), 7) + rotr32(Q[0],  11) + in->W[8];
    Q[9]  = rotr32(fp5_1(Q[2], Q[3], Q[4], Q[5], Q[6], Q[7], Q[8]), 7) + rotr32(Q[1],  11) + in->W[9];
    Q[10] = rotr32(fp5_1(Q[3], Q[4], Q[5], Q[6], Q[7], Q[8], Q[9]), 7) + rotr32(Q[2],  11) + in->W[10];
    Q[11] = rotr32(fp5_1(Q[4], Q[5], Q[6], Q[7], Q[8], Q[9], Q[10]), 7) + rotr32(Q[3], 11) + in->W[11];

    Q[14] = rotl32(0xFFFFFFFFu - rotr32(Q[8], 11) - in->W[16], 7) ^ (Q[10] & Q[11]);
    Q[17] = rotl32(1u - in->W[21], 7) ^ Q[14];
    Q[19] = rotl32(0u - rotr32(Q[14], 11) - in->W[22], 7) ^ Q[17];
    Q[12] = rotl32(0u - rotr32(Q[10], 11) - in->W[18], 7) ^ (Q[17] & Q[14]) ^ Q[11];

    /* Compute W[14] from Pass 1, then solve Q[25] from step 33! */
    uint32_t w14 = Q[14] - rotr32(fp5_1(Q[7], Q[8], Q[9], Q[10], Q[11], Q[12], Q[13]), 7) - rotr32(Q[6], 11);
    Q[25] = rotl32(in->W14_base - w14, 11);

    /* Recompute all 32 Pass-1 words W[0..31] */
    uint32_t W[32];
    for (int t = 0; t < 32; ++t) {
        W[t] = Q[t] - rotr32(fp5_1(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]), 7) - rotr32(Q[t-8], 11);
    }
    uint8_t blk[128];
    for (int i = 0; i < 32; ++i) {
        blk[4*i]     = (uint8_t)(W[i] & 0xFFu);
        blk[4*i + 1] = (uint8_t)((W[i] >> 8) & 0xFFu);
        blk[4*i + 2] = (uint8_t)((W[i] >> 16) & 0xFFu);
        blk[4*i + 3] = (uint8_t)((W[i] >> 24) & 0xFFu);
    }
    if (blk[117] != 0x01u || blk[118] != 0x29u || blk[119] != (in->is_128 ? 0x20u : 0x40u)) return false;
    memcpy(msg, blk, 117);
    if (in->is_128) {
        uint32_t got[4];
        haval1285_n52_hash(got, msg);
        return memcmp(got, in->target128, sizeof(got)) == 0;
    } else {
        uint32_t got[8];
        haval2565_n52_hash(got, msg);
        return memcmp(got, in->target256, sizeof(got)) == 0;
    }
}

static bool solve_target(int is_128, const uint32_t target256[8], const uint32_t target128[4],
                         int threads, uint64_t seed, uint8_t out_msg[117], double *out_sec, uint64_t *out_iters) {
    if (threads < 1) threads = 1;
    if (threads > 3) threads = 3;
    uint64_t rng = seed ^ 0x9E3779B97F4A7C15ULL;
    uint64_t total_iters = 0;
    double t0 = wall_sec();

    for (int attempt = 0; attempt < 32; ++attempt) {
        Instance inst;
        build_instance(&inst, is_128, target256, target128, &rng);
        atomic_int found = 0;
        pthread_t tids[3];
        WorkerArg args[3];
        for (int t = 0; t < threads; ++t) {
            args[t].inst = &inst;
            args[t].start = (uint32_t)t;
            args[t].stride = (uint32_t)threads;
            args[t].found = &found;
            args[t].found_q6 = 0;
            args[t].iters = 0;
            pthread_create(&tids[t], NULL, worker_fn, &args[t]);
        }
        for (int t = 0; t < threads; ++t) {
            pthread_join(tids[t], NULL);
            total_iters += args[t].iters;
        }
        if (atomic_load(&found)) {
            for (int t = 0; t < threads; ++t) {
                if (reconstruct_msg(&inst, args[t].found_q6, out_msg)) {
                    *out_sec = wall_sec() - t0;
                    *out_iters = total_iters;
                    return true;
                }
            }
        }
    }
    return false;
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
        out[i] = (uint32_t)b[0] | ((uint32_t)b[1] << 8) | ((uint32_t)b[2] << 16) | ((uint32_t)b[3] << 24);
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
        uint8_t msg[117];
        double sec = 0.0; uint64_t iters = 0;
        if (!solve_target(0, z8, z4, threads, 1ULL, msg, &sec, &iters)) return 1;
        printf("SELF_TEST HAVAL-256/5 N=52: PASS (%.3f s, %" PRIu64 " iters, %.2f M/s)\n",
               sec, iters, (double)iters / (sec * 1e6));
        if (!solve_target(1, z8, z4, threads, 1ULL, msg, &sec, &iters)) return 1;
        printf("SELF_TEST HAVAL-128/5 N=52: PASS (%.3f s, %" PRIu64 " iters, %.2f M/s)\n",
               sec, iters, (double)iters / (sec * 1e6));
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

    uint8_t msg[117];
    double sec = 0.0; uint64_t iters = 0;
    if (!solve_target(mode == 128, t256, t128, threads, seed, msg, &sec, &iters)) {
        fprintf(stderr, "Solve failed.\n");
        return 1;
    }
    printf("STATUS: PASS\n");
    printf("FAMILY: %s\n", mode == 128 ? "haval1285" : "haval2565");
    printf("STEPS: 52\n");
    printf("TARGET: %s\n", target_hex);
    printf("MESSAGE_HEX: ");
    for (int i = 0; i < 117; ++i) printf("%02x", msg[i]);
    printf("\n");
    printf("WALL_SEC: %.3f\n", sec);
    printf("ITERS: %" PRIu64 "\n", iters);
    printf("RATE_M_S: %.2f\n", (double)iters / (sec * 1e6));
    return 0;
}
