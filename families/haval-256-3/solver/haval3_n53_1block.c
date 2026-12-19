/*
 * Standalone C11 preimage solver for 53-step padded HAVAL-256/3 and HAVAL-128/3
 * (1-block padded 117-byte messages, 128-byte block, 3-pass HAVAL v1).
 *
 * Algebraic method:
 *   Exact 7-step Pass-2 decoupling of Q_35 (Q_30=0, Q_32=~0, Q_33=Q_34=0,
 *   Q_36=~0, Q_37=0, Q_38=Q_39=~0) into W[18] (+Q_35) and W[22] (-ROTR(Q_35, 11)),
 *   combined with Pass-1 middle collapse (Q_13=~0, Q_15=Q_18=Q_20..23=Q_25=0),
 *   exact Q_0=0 (via Q_40) + Q_2=~0 -> O(1) Q_6 solve for Q_8=0, and O(1) Q_43 solve
 *   from step 48 (W[30]=936) across all 2^32 values of the free Pass-2 register Q_44.
 *   All 52/53 steps and exact 117-byte padding hold identically; the inner loop checks
 *   only the single 32-bit equality W[22]_P1 == W[22]_P2 (~2^32 work, CPU seconds on 3T).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread haval3_n53_1block.c -o haval3_n53_1block
 *
 * Usage:
 *   ./haval3_n53_1block --self-test
 *   ./haval3_n53_1block --mode 256 --target <64-hex> [--threads 3] [--seed 0]
 *   ./haval3_n53_1block --mode 128 --target <32-hex> [--threads 3] [--seed 0]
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

/* Target-independent universal Q_26 tuples satisfying PAD29/PAD30/PAD31/W[26]/W[28] simultaneously */
static const uint32_t VALID_Q26_256[32] = {
    0x01E731E7u, 0x022F2A09u, 0x0253261Au, 0x0277222Bu,
    0x0626BAF7u, 0x064AB708u, 0x066EB319u, 0x0692AF2Au,
    0x09FA4FD4u, 0x0A1E4BE5u, 0x0A4247F6u, 0x0A664407u,
    0x0FA9B0A0u, 0x0FCDACB1u, 0x0FF1A8C2u, 0x1015A4D3u,
    0x1359496Cu, 0x137D457Du, 0x13A1418Eu, 0x13C53D9Fu,
    0x13E939B0u, 0x140D35C1u, 0x1774D66Bu, 0x1798D27Cu,
    0x17BCCE8Du, 0x17E0CA9Eu, 0x1B90636Au, 0x1BB45F7Bu,
    0x1BD85B8Cu, 0x1F1C0025u, 0x20D3D003u, 0x211BC825u
};

static const uint32_t VALID_Q26_128[32] = {
    0x02931F1Au, 0x02B71B2Bu, 0x02DB173Cu, 0x02FF134Du,
    0x068AB008u, 0x06AEAC19u, 0x06D2A82Au, 0x06F6A43Bu,
    0x0A3A48D4u, 0x0A5E44E5u, 0x0A8240F6u, 0x0AA63D07u,
    0x0ACA3918u, 0x0AEE3529u, 0x1031A1C2u, 0x10559DD3u,
    0x107999E4u, 0x142932B0u, 0x144D2EC1u, 0x14712AD2u,
    0x149526E3u, 0x17FCC78Du, 0x1820C39Eu, 0x1844BFAFu,
    0x1868BBC0u, 0x188CB7D1u, 0x1BAC6059u, 0x1BF4587Bu,
    0x1C18548Cu, 0x1C604CAEu, 0x21A3B947u, 0x21C7B558u
};

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}
static inline uint32_t rotl32(uint32_t x, unsigned n) {
    return (x << n) | (x >> (32u - n));
}

static inline uint32_t fp3_0(uint32_t x6, uint32_t x5, uint32_t x4,
                             uint32_t x3, uint32_t x2, uint32_t x1, uint32_t x0) {
    /* F1(x1, x0, x3, x5, x6, x2, x4) */
    return (x2 & (x4 ^ x3)) ^ (x6 & x0) ^ (x5 & x1) ^ x4;
}

static inline uint32_t fp3_1(uint32_t x6, uint32_t x5, uint32_t x4,
                             uint32_t x3, uint32_t x2, uint32_t x1, uint32_t x0) {
    /* F2(x4, x2, x1, x0, x5, x3, x6) */
    return (x5 & ((x3 & ~x0) ^ (x1 & x2) ^ x4 ^ x6))
         ^ (x1 & (x3 ^ x2))
         ^ (x0 & x2)
         ^ x6;
}

static inline uint32_t mix128(uint32_t a0, uint32_t a1, uint32_t a2, uint32_t a3, unsigned n) {
    uint32_t tmp = (a0 & 0x000000FFu)
                 | (a1 & 0x0000FF00u)
                 | (a2 & 0x00FF0000u)
                 | (a3 & 0xFF000000u);
    return n > 0u ? rotl32(tmp, n) : tmp;
}

static void haval3_compress_n(uint32_t st_out[8], const uint32_t w[32], int steps) {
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
        uint32_t t = (p == 0) ? fp3_0(x6, x5, x4, x3, x2, x1, x0)
                              : fp3_1(x6, x5, x4, x3, x2, x1, x0);
        uint32_t wi = (p == 0) ? w[j] : w[HAVAL_MP1[j]];
        uint32_t rk = (p == 0) ? 0u : HAVAL_RK1[j];
        st[i0] = rotr32(t, 7) + rotr32(x7, 11) + wi + rk;
    }
    for (int i = 0; i < 8; ++i) st_out[i] = st[i] + HAVAL_IV[i];
}

static void haval3_117b_words(uint32_t w[32], const uint8_t msg[117], int is_128) {
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, 117);
    buf[117] = 0x01u;
    buf[118] = 0x19u; /* version 1 | (3 passes << 3) */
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

static void haval2563_n53_hash(uint32_t out[8], const uint8_t msg[117]) {
    uint32_t w[32];
    haval3_117b_words(w, msg, 0);
    haval3_compress_n(out, w, 53);
}

static void haval1283_n53_hash(uint32_t out[4], const uint8_t msg[117]) {
    uint32_t w[32], s[8];
    haval3_117b_words(w, msg, 1);
    haval3_compress_n(s, w, 53);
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
    uint32_t Q_base[61]; /* index t+8 -> Q[t], t in -8..52 */
    uint32_t W_const[32];
    uint32_t W18_base;
    uint32_t w22_sub;    /* -ROTR(fp3_1(36..42), 7) - RK1[11] */
    uint32_t fp48_need;
    uint32_t target256[8];
    uint32_t target128[4];
} instance_t;

typedef struct {
    const instance_t *inst;
    uint32_t start;
    uint32_t stride;
    atomic_int *found;
    uint32_t found_q44;
    uint64_t iters;
} worker_arg_t;

static void *worker_fn(void *arg_v) {
    worker_arg_t *arg = (worker_arg_t *)arg_v;
    const instance_t *in = arg->inst;
    const uint32_t *Q = in->Q_base + 8;

    const uint32_t qm7 = Q[-7], qm6 = Q[-6], qm5 = Q[-5], qm4 = Q[-4];
    const uint32_t qm3 = Q[-3], qm2 = Q[-2], qm1 = Q[-1];
    const uint32_t q36 = Q[36], q37 = Q[37], q38 = Q[38], q39 = Q[39];
    const uint32_t q40 = Q[40], q41 = Q[41], q42 = Q[42];
    const uint32_t q45 = Q[45], q46 = Q[46], q47 = Q[47], q48 = Q[48];
    const uint32_t q49 = Q[49], q50 = Q[50], q51 = Q[51], q52 = Q[52];

    const uint32_t w5 = in->W_const[5], w7 = in->W_const[7];
    const uint32_t w11 = in->W_const[11], w14 = in->W_const[14];
    const uint32_t w16 = in->W_const[16], w20 = in->W_const[20];
    const uint32_t w18_base = in->W18_base;
    const uint32_t w22_sub = in->w22_sub;
    const uint32_t fp48_need = in->fp48_need;

    /* Precomputed constants for Pass-2 steps 44..52 */
    const uint32_t c_w1  = 0u - rotr32(q36, 11) - HAVAL_RK1[12];
    const uint32_t c_w10 = q45 - rotr32(q37, 11) - HAVAL_RK1[13];
    const uint32_t c_w4  = q46 - rotr32(q38, 11) - HAVAL_RK1[14];
    const uint32_t c_w8  = q47 - rotr32(q39, 11) - HAVAL_RK1[15];
    const uint32_t c_w3  = q49 - rotr32(q41, 11) - HAVAL_RK1[17];
    const uint32_t c_w21 = q50 - rotr32(q42, 11) - HAVAL_RK1[18];
    const uint32_t c_w9  = q51 - HAVAL_RK1[19];
    const uint32_t c_w17 = q52 - HAVAL_RK1[20];

    /* Precomputed constants for Pass-1 steps */
    const uint32_t fp1_const = rotr32(fp3_0(qm6, qm5, qm4, qm3, qm2, qm1, 0u), 7) + rotr32(qm7, 11);
    const uint32_t r_qm5_11 = rotr32(qm5, 11);
    const uint32_t r_qm4_11 = rotr32(qm4, 11);
    const uint32_t r_qm3_11 = rotr32(qm3, 11);
    const uint32_t r_qm1_11_w7 = rotr32(qm1, 11) + w7;
    const uint32_t c_fp48_base = ((q45 & q46) ^ (q46 & q45) ^ (q47 & q45)) ^ (q46 & q45); /* computed directly below */
    (void)c_fp48_base;
    /* fp3_1(q41, ~0, 0, q44, q45, q46, q47):
     * a2=~0, a4=q46, a5=q45, a3=q47, a1=q44, a6=0, a0=q41
     * = (q44 & ~q47) ^ (q46 & q45) ^ q41 ^ (q46 & (q44 ^ q45)) ^ (q47 & q45) ^ q41
     * = (q44 & (~q47 ^ q46)) ^ (q47 & q45) */
    const uint32_t m48_q44 = (~q47) ^ q46;
    const uint32_t c48_xor = (q47 & q45) ^ fp48_need;

    /* Precomputed step 44 fp3_1(37=0, 38=~0, 39=~0, 40, 41, 42=~0, 43):
     * x6=0, x5=~0, x4=~0, x3=q40, x2=q41, x1=~0, x0=q43
     * = ((q40 & ~q43) ^ q41 ^ ~0) ^ (q40 ^ q41) ^ (q43 & q41)
     * Simplify directly via fp3_1! */

    uint64_t q44_val = arg->start;
    uint64_t count = 0;
    for (; q44_val < (1ULL << 32); q44_val += arg->stride) {
        if ((count & 0xFFFFu) == 0u) {
            if (atomic_load_explicit(arg->found, memory_order_relaxed)) break;
        }
        ++count;
        uint32_t q44 = (uint32_t)q44_val;

        /* Step 48 -> Q_43 closed form */
        uint32_t q43 = (q44 & m48_q44) ^ c48_xor;

        /* Pass-2 words depending on q43, q44 */
        uint32_t w1  = q44 + c_w1 - rotr32(fp3_1(q37, q38, q39, q40, q41, q42, q43), 7);
        uint32_t w10 = c_w10 - rotr32(fp3_1(q38, q39, q40, q41, q42, q43, q44), 7);
        uint32_t w4  = c_w4  - rotr32(fp3_1(q39, q40, q41, q42, q43, q44, q45), 7);
        uint32_t w8  = c_w8  - rotr32(fp3_1(q40, q41, q42, q43, q44, q45, q46), 7);
        uint32_t w3  = c_w3  - rotr32(fp3_1(q42, q43, q44, q45, q46, q47, q48), 7);
        uint32_t w21 = c_w21 - rotr32(fp3_1(q43, q44, q45, q46, q47, q48, q49), 7);
        uint32_t w9  = c_w9  - rotr32(q43, 11) - rotr32(fp3_1(q44, q45, q46, q47, q48, q49, q50), 7);
        uint32_t w17 = c_w17 - rotr32(q44, 11) - rotr32(fp3_1(q45, q46, q47, q48, q49, q50, q51), 7);

        /* Pass-1 forward: q0=0, q1, q2=~0, q3, q4, q5, q7, solve q6 from q8=0 */
        uint32_t q1 = fp1_const + w1;
        uint32_t q3 = rotr32(fp3_0(qm4, qm3, qm2, qm1, 0u, q1, 0xFFFFFFFFu), 7) + r_qm5_11 + w3;
        uint32_t q4 = rotr32(fp3_0(qm3, qm2, qm1, 0u, q1, 0xFFFFFFFFu, q3), 7) + r_qm4_11 + w4;
        uint32_t q5 = rotr32(fp3_0(qm2, qm1, 0u, q1, 0xFFFFFFFFu, q3, q4), 7) + r_qm3_11 + w5;
        uint32_t q7 = rotr32(fp3_0(0u, q1, 0xFFFFFFFFu, q3, q4, q5, 0u), 7) + r_qm1_11_w7;
        uint32_t q6 = fp3_0(q1, 0xFFFFFFFFu, q3, q4, q5, 0u, q7) ^ rotl32(0u - w8, 7);

        /* Steps 9, 10, 11 (q8 = 0) */
        uint32_t q9  = rotr32(fp3_0(0xFFFFFFFFu, q3, q4, q5, q6, q7, 0u), 7) + rotr32(q1, 11) + w9;
        uint32_t q10 = rotr32(fp3_0(q3, q4, q5, q6, q7, 0u, q9), 7) + 0xFFFFFFFFu + w10;
        uint32_t q11 = rotr32(fp3_0(q4, q5, q6, q7, 0u, q9, q10), 7) + rotr32(q3, 11) + w11;

        /* 6-step N=53 Pass-1 middle solve (q13=~0, q15=0, q18=0, q20=q21=q22=0) */
        uint32_t q14 = rotr32((q11 & (q9 ^ q10)) ^ q7 ^ q9, 7) + rotr32(q6, 11) + w14;
        uint32_t q16 = rotl32(1u - w21, 7);
        uint32_t q12 = rotl32(q16 - w16, 7) ^ (q10 & q14);
        uint32_t q17 = rotr32((q14 & ~q12) ^ (q10 & q16) ^ q12, 7) + rotr32(q9, 11) + w17;
        uint32_t w18 = 0u - rotr32(q10, 11) - rotr32((q11 & q17) ^ (q12 & q16) ^ 0xFFFFFFFFu, 7);
        uint32_t q35 = w18 - w18_base;
        uint32_t q19 = rotl32(0u - rotr32(q12, 11) - w20, 7) ^ (q17 & q16);

        /* Single 32-bit check: step 22 (W[22]_P1 == W[22]_P2) */
        /* FP3_1(15=0, 16, 17, 18=0, 19, 20=0, 21=0) = (q19 & q17) ^ q17 = (~q19) & q17 */
        uint32_t w22_p1 = 0u - rotr32(q14, 11) - rotr32((~q19) & q17, 7);
        uint32_t w22_p2 = q43 + w22_sub - rotr32(q35, 11);
        if (w22_p1 == w22_p2) {
            if (!atomic_exchange(arg->found, 1)) {
                arg->found_q44 = q44;
            }
            break;
        }
    }
    arg->iters = count;
    return NULL;
}

static bool build_instance(instance_t *in, int is_128, const uint32_t target256[8],
                           const uint32_t target128[4], uint64_t attempt, uint64_t seed) {
    memset(in, 0, sizeof(*in));
    in->is_128 = is_128;
    uint64_t rng = (seed ^ (attempt * 0x9E3779B97F4A7C15ULL)) ^ 0xA5A55A5A53000003ULL;
    if (rng == 0) rng = 1;

    uint32_t s_target[8];
    if (is_128) {
        memcpy(in->target128, target128, 16);
        for (int i = 4; i < 8; ++i) s_target[i] = (uint32_t)splitmix64(&rng);
        s_target[0] = target128[0] - mix128(s_target[7], s_target[4], s_target[5], s_target[6], 24);
        s_target[1] = target128[1] - mix128(s_target[6], s_target[7], s_target[4], s_target[5], 16);
        s_target[2] = target128[2] - mix128(s_target[5], s_target[6], s_target[7], s_target[4], 8);
        s_target[3] = target128[3] - mix128(s_target[4], s_target[5], s_target[6], s_target[7], 0);
    } else {
        memcpy(in->target256, target256, 32);
        memcpy(s_target, target256, 32);
    }

    uint32_t *Q = in->Q_base + 8;
    for (int i = 0; i < 8; ++i) Q[-8 + i] = HAVAL_IV[7 - i];
    for (int t = 45; t < 53; ++t) {
        int idx = (7 - t + 64) % 8;
        Q[t] = s_target[idx] - HAVAL_IV[idx];
    }

    /* Q_35 7-step Pass-2 kill */
    Q[30] = 0u;
    Q[32] = 0xFFFFFFFFu;
    Q[33] = 0u;
    Q[34] = 0u;
    Q[36] = 0xFFFFFFFFu;
    Q[37] = 0u;
    Q[38] = 0xFFFFFFFFu;
    Q[39] = 0xFFFFFFFFu;

    /* Pass-1 middle constants */
    Q[13] = 0xFFFFFFFFu;
    Q[15] = 0u; Q[18] = 0u;
    Q[20] = 0u; Q[21] = 0u; Q[22] = 0u; Q[23] = 0u; Q[25] = 0u;

    /* Universal padding-valid boundary Q_24..Q_31 */
    uint32_t q26 = is_128 ? VALID_Q26_128[(seed + attempt) & 31u]
                          : VALID_Q26_256[(seed + attempt) & 31u];
    Q[28] = 0xFFFFFFFFu;
    Q[26] = q26;
    Q[29] = rotl32(0u - rotr32(q26, 11) - HAVAL_RK1[2] - q26, 7);
    Q[31] = rotl32(1u - rotr32(Q[29], 11) - HAVAL_RK1[5], 7);
    Q[27] = rotl32(Q[31], 7);
    Q[24] = (Q[27] & q26) ^ rotl32((uint32_t)(-936), 7);

    /* Q_40 so Q_0 == 0 */
    uint32_t fp0 = fp3_0(Q[-7], Q[-6], Q[-5], Q[-4], Q[-3], Q[-2], Q[-1]);
    uint32_t w0_need = 0u - rotr32(fp0, 7) - rotr32(Q[-8], 11);
    uint32_t fp40 = fp3_1(Q[33], Q[34], 0u, Q[36], Q[37], Q[38], Q[39]);
    Q[40] = w0_need + rotr32(Q[32], 11) + rotr32(fp40, 7) + HAVAL_RK1[8];

    /* Q_41 so step 41 (W[23]) == 0 */
    uint32_t fp41 = fp3_1(Q[34], 0u, Q[36], Q[37], Q[38], Q[39], Q[40]);
    Q[41] = rotr32(Q[33], 11) + rotr32(fp41, 7) + HAVAL_RK1[9];
    Q[42] = 0xFFFFFFFFu;

    /* Precompute Pass-2 constant words (steps 32..42 except 35) */
    for (int t = 32; t <= 42; ++t) {
        if (t == 35) continue;
        uint32_t fp = fp3_1(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]);
        in->W_const[HAVAL_MP1[t - 32]] = Q[t] - rotr32(Q[t-8], 11) - rotr32(fp, 7) - HAVAL_RK1[t - 32];
    }
    in->W18_base = 0u - rotr32(Q[27], 11)
                 - rotr32(fp3_1(Q[28], Q[29], Q[30], Q[31], Q[32], Q[33], Q[34]), 7)
                 - HAVAL_RK1[3];
    in->w22_sub = 0u - rotr32(fp3_1(Q[36], Q[37], Q[38], Q[39], Q[40], Q[41], Q[42]), 7) - HAVAL_RK1[11];
    in->fp48_need = rotl32(Q[48] - rotr32(Q[40], 11) - 936u - HAVAL_RK1[16], 7);
    return true;
}

static bool reconstruct_and_verify(const instance_t *in, uint32_t q44, uint8_t msg_out[117]) {
    uint32_t Q_buf[61];
    memcpy(Q_buf, in->Q_base, sizeof(Q_buf));
    uint32_t *Q = Q_buf + 8;
    uint32_t W[32];
    memcpy(W, in->W_const, sizeof(W));

    Q[44] = q44;
    uint32_t fp48_0 = fp3_1(Q[41], Q[42], 0u, Q[44], Q[45], Q[46], Q[47]);
    Q[43] = fp48_0 ^ in->fp48_need;

    for (int t = 44; t < 53; ++t) {
        if (t == 48) continue;
        uint32_t fp = fp3_1(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]);
        W[HAVAL_MP1[t - 32]] = Q[t] - rotr32(Q[t-8], 11) - rotr32(fp, 7) - HAVAL_RK1[t - 32];
    }

    Q[0] = 0u;
    Q[1] = rotr32(fp3_0(Q[-6], Q[-5], Q[-4], Q[-3], Q[-2], Q[-1], 0u), 7) + rotr32(Q[-7], 11) + W[1];
    Q[2] = 0xFFFFFFFFu;
    for (int t = 3; t <= 5; ++t) {
        Q[t] = rotr32(fp3_0(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]), 7)
             + rotr32(Q[t-8], 11) + W[t];
    }
    Q[7] = rotr32(fp3_0(Q[0], Q[1], Q[2], Q[3], Q[4], Q[5], 0u), 7) + rotr32(Q[-1], 11) + W[7];
    Q[6] = fp3_0(Q[1], Q[2], Q[3], Q[4], Q[5], 0u, Q[7]) ^ rotl32(0u - W[8], 7);
    Q[8] = 0u;
    for (int t = 9; t <= 11; ++t) {
        Q[t] = rotr32(fp3_0(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]), 7)
             + rotr32(Q[t-8], 11) + W[t];
    }

    Q[14] = rotr32(fp3_0(Q[7], Q[8], Q[9], Q[10], Q[11], 0u, Q[13]), 7) + rotr32(Q[6], 11) + W[14];
    Q[16] = rotl32(1u - W[21], 7);
    Q[12] = rotl32(Q[16] - W[16], 7) ^ (Q[10] & Q[14]);
    Q[17] = rotr32(fp3_0(Q[10], Q[11], Q[12], Q[13], Q[14], Q[15], Q[16]), 7) + rotr32(Q[9], 11) + W[17];
    W[18] = Q[18] - rotr32(Q[10], 11) - rotr32(fp3_0(Q[11], Q[12], Q[13], Q[14], Q[15], Q[16], Q[17]), 7);
    Q[35] = W[18] - in->W18_base;
    Q[19] = rotl32(0u - rotr32(Q[12], 11) - W[20], 7) ^ (Q[17] & Q[16]);
    W[22] = Q[43] + in->w22_sub - rotr32(Q[35], 11);

    /* Free Pass-1 words: 2, 6, 12, 13, 15, 19, 24, 25, 27 + padding 29, 30, 31 */
    const int rem_t[12] = {2, 6, 12, 13, 15, 19, 24, 25, 27, 29, 30, 31};
    for (int i = 0; i < 12; ++i) {
        int t = rem_t[i];
        W[t] = Q[t] - rotr32(fp3_0(Q[t-7], Q[t-6], Q[t-5], Q[t-4], Q[t-3], Q[t-2], Q[t-1]), 7)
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
        haval1283_n53_hash(h, msg_out);
        return memcmp(h, in->target128, 16) == 0;
    } else {
        uint32_t h[8];
        haval2563_n53_hash(h, msg_out);
        return memcmp(h, in->target256, 32) == 0;
    }
}

static bool solve_target(int is_128, const uint32_t target256[8], const uint32_t target128[4],
                         int threads, uint64_t base_seed, uint8_t msg_out[117],
                         uint64_t *total_iters_out) {
    if (threads < 1) threads = 1;
    if (threads > 16) threads = 16;
    uint64_t total_iters = 0;

    for (uint64_t attempt = 0; attempt < 32; ++attempt) {
        instance_t inst;
        build_instance(&inst, is_128, target256, target128, attempt, base_seed);

        atomic_int found = 0;
        pthread_t th[16];
        worker_arg_t args[16];
        for (int t = 0; t < threads; ++t) {
            args[t].inst = &inst;
            args[t].start = (uint32_t)t;
            args[t].stride = (uint32_t)threads;
            args[t].found = &found;
            args[t].found_q44 = 0;
            args[t].iters = 0;
            pthread_create(&th[t], NULL, worker_fn, &args[t]);
        }
        for (int t = 0; t < threads; ++t) {
            pthread_join(th[t], NULL);
            total_iters += args[t].iters;
        }
        if (atomic_load(&found)) {
            for (int t = 0; t < threads; ++t) {
                if (reconstruct_and_verify(&inst, args[t].found_q44, msg_out)) {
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
        fprintf(stderr, "self-test FAILED for HAVAL-256/3 N=53\n");
        return 1;
    }
    double dt0 = now_sec() - t0;
    printf("self-test HAVAL-256/3 N=53 (117B, 3T): PASS (%.3fs, %" PRIu64 " iters)\n", dt0, iters);

    double t1 = now_sec();
    if (!solve_target(1, NULL, t128, 3, 1, msg, &iters)) {
        fprintf(stderr, "self-test FAILED for HAVAL-128/3 N=53\n");
        return 1;
    }
    double dt1 = now_sec() - t1;
    printf("self-test HAVAL-128/3 N=53 (117B, 3T): PASS (%.3fs, %" PRIu64 " iters)\n", dt1, iters);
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
            fprintf(stderr, "Invalid 64-hex target for HAVAL-256/3\n");
            return 1;
        }
    } else {
        if (!parse_hex_words(target_hex, t128, 4)) {
            fprintf(stderr, "Invalid 32-hex target for HAVAL-128/3\n");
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
    printf("SOLVED mode=HAVAL-%d/3 steps=53 len=117 threads=%d time=%.3fs iters=%" PRIu64 " target=%s msg=",
           mode, threads, dt, iters, target_hex);
    for (int i = 0; i < 117; ++i) printf("%02x", msg[i]);
    printf("\n");
    return 0;
}
