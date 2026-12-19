/*
 * Standalone C11 preimage solver for 21-step FIPS 180-4 SHA-1 (padded_full_hash, 119 bytes, 2 blocks).
 *
 * Method (two independent 2^32 phases, < 1 KB RAM, zero external dependencies):
 *   Phase 1 (Block 2, FreeCV -> T, exact 119-byte FIPS 180-4 padding):
 *     Canonical Q-register parameterization Q[-4..21] where
 *       CV1 = (Q[0], Q[-1], ROTL(Q[-2],30), ROTL(Q[-3],30), ROTL(Q[-4],30)),
 *       W[i] = Q[i+1] - ROTL(Q[i],5) - f_i(Q[i-1], ROTL(Q[i-2],30), ROTL(Q[i-3],30)) - ROTL(Q[i-4],30) - K_i.
 *     Collapsing Round-1 IF multiplexers via Q[0]=0, Q[1]=Q[2]=~0, Q[5]=Q[6]=~0, Q[8]=0, Q[9]=~0,
 *     Q[10]=Q[11] (chosen so W[13]&0xFF==0x80), Q[13]=0, Q[14]=~0, Q[-2]=Q[-3], and solving
 *     Q[15], Q[16] analytically from W[14]=0, W[15]=952 leaves 5 free registers F = {B0, Q3, Q4, Q7, Q12}.
 *     Sweeping Q[3] resolves Q[4] (eq18), Q[12] (eq16), B0=Q[-1] (eq17), and Q[7] (eq19) in O(1)
 *     exact linear steps, leaving only the single 32-bit eq20 check (expected 2^32 trials).
 *
 *   Phase 2 (Block 1, standard FIPS 180-4 IV -> CV1, unpadded 64 bytes):
 *     With Q[3]=Q[4]=~0, Q[6]=0, Q[7]=~0, Q[8]=Q[9], Q[11]=0, Q[12]=~0, Q[13]=Q[14], Q[16]=0,
 *     the 5 free registers F = {Q1, Q2, Q5, Q10, Q15} peel in O(1) exact linear steps from seed Q[1]:
 *       eq16 -> Q[2], eq20 -> Q[5], eq19 -> Q[15], eq18 -> Q[10],
 *     leaving only the single 32-bit eq17 check (expected 2^32 trials).
 *
 * Build:
 *   cc -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread sha1_n21.c -o sha1_n21
 *
 * Usage:
 *   ./sha1_n21 --self-test
 *   ./sha1_n21 <40-hex-target> [--threads T] [--seed S]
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

static const uint32_t SHA1_IV[5] = {
    0x67452301u, 0xEFCDAB89u, 0x98BADCFEu, 0x10325476u, 0xC3D2E1F0u
};

static const uint32_t K0 = 0x5A827999u;
static const uint32_t K1 = 0x6ED9EBA1u;
static const uint32_t K2 = 0x8F1BBCDCu;
static const uint32_t K3 = 0xCA62C1D6u;

static inline uint32_t rotl32(uint32_t x, unsigned n) {
    return (x << n) | (x >> (32u - n));
}

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}

static inline uint32_t ch32(uint32_t x, uint32_t y, uint32_t z) {
    return (x & y) | ((~x) & z);
}

static double wall_seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void sha1_compress_steps(const uint32_t cv[5], const uint32_t w16[16], int steps, uint32_t out[5]) {
    uint32_t W[80];
    for (int i = 0; i < 16; i++) W[i] = w16[i];
    for (int i = 16; i < steps; i++) {
        W[i] = rotl32(W[i - 3] ^ W[i - 8] ^ W[i - 14] ^ W[i - 16], 1);
    }
    uint32_t a = cv[0], b = cv[1], c = cv[2], d = cv[3], e = cv[4];
    for (int i = 0; i < steps; i++) {
        uint32_t f, k;
        if (i < 20) {
            f = ch32(b, c, d);
            k = K0;
        } else if (i < 40) {
            f = b ^ c ^ d;
            k = K1;
        } else if (i < 60) {
            f = (b & c) | (b & d) | (c & d);
            k = K2;
        } else {
            f = b ^ c ^ d;
            k = K3;
        }
        uint32_t t = rotl32(a, 5) + f + e + k + W[i];
        e = d;
        d = c;
        c = rotl32(b, 30);
        b = a;
        a = t;
    }
    out[0] = cv[0] + a;
    out[1] = cv[1] + b;
    out[2] = cv[2] + c;
    out[3] = cv[3] + d;
    out[4] = cv[4] + e;
}

static void sha1_full_hash_steps(const uint8_t *msg, size_t len, int steps, uint32_t out[5]) {
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, len);
    buf[len] = 0x80u;
    size_t nblocks = (len + 9 <= 64) ? 1 : 2;
    uint64_t bitlen = (uint64_t)len * 8u;
    size_t total = nblocks * 64;
    for (int i = 0; i < 8; i++) {
        buf[total - 1 - i] = (uint8_t)(bitlen >> (8 * i));
    }
    uint32_t cv[5];
    memcpy(cv, SHA1_IV, sizeof(cv));
    for (size_t b = 0; b < nblocks; b++) {
        uint32_t w[16];
        for (int i = 0; i < 16; i++) {
            size_t off = b * 64 + (size_t)i * 4;
            w[i] = ((uint32_t)buf[off] << 24) | ((uint32_t)buf[off + 1] << 16) |
                   ((uint32_t)buf[off + 2] << 8) | (uint32_t)buf[off + 3];
        }
        uint32_t nxt[5];
        sha1_compress_steps(cv, w, steps, nxt);
        memcpy(cv, nxt, sizeof(cv));
    }
    memcpy(out, cv, sizeof(cv));
}

static uint32_t step_W_from_Q(const uint32_t Q[26], int i) {
    /* Q_arr[k + 4] holds Q[k] for k in -4..21 */
    uint32_t qp1 = Q[i + 5];
    uint32_t q0  = Q[i + 4];
    uint32_t qm1 = Q[i + 3];
    uint32_t qm2 = rotl32(Q[i + 2], 30);
    uint32_t qm3 = rotl32(Q[i + 1], 30);
    uint32_t qm4 = rotl32(Q[i + 0], 30);
    uint32_t f = (i < 20) ? ch32(qm1, qm2, qm3) : (qm1 ^ qm2 ^ qm3);
    uint32_t k = (i < 20) ? K0 : K1;
    return qp1 - rotl32(q0, 5) - f - qm4 - k;
}

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

/* ============================================================================
 * Phase 1: Block 2 (FreeCV -> T, exact 119-byte FIPS 180-4 padding)
 * ============================================================================ */

typedef struct {
    uint32_t T[5];
    uint32_t Qm4, Qm2, Q11, Q15, Q16, Q17, Q18, Q19, Q21;
    uint32_t W0, W1, W9, W10, W13, W17, W18;
    uint32_t c_W2, c_Q4, c_W8, c_Q12, c_B0, c_Q7, c_W19;
    uint32_t c_W5, c_W6, c_W12, c_W20;
    uint32_t r18_xor_952_xor_W10;
    uint32_t w13_xor_w0;
    uint32_t w3_const;
    uint32_t r17_xor_w17_const;
    atomic_int *found;
    atomic_uint_fast64_t *tested;
    int tid, nthreads;
    uint32_t out_cv1[5];
    uint32_t out_w1[16];
    bool hit;
} Block2Ctx;

static void block2_prepare(Block2Ctx *ctx, const uint32_t T[5], uint32_t qm2, uint32_t qm4, uint32_t q11_hi24) {
    memcpy(ctx->T, T, sizeof(ctx->T));
    ctx->Qm2 = qm2;
    ctx->Qm4 = qm4;
    uint32_t r30_q11 = (q11_hi24 << 8) | ((uint32_t)(0u - 0x80u - K0) & 0xFFu);
    uint32_t Q11 = rotr32(r30_q11, 30);
    uint32_t Q10 = Q11;
    uint32_t Q15 = 0xFFFFFFFFu + r30_q11 + r30_q11 + K0;
    uint32_t Q16 = 952u + rotl32(Q15, 5) + r30_q11 + K0;
    uint32_t Q21 = T[0]; /* Q[0] = 0 */
    uint32_t Q19 = rotr32(T[2] - rotl32(qm2, 30), 30);
    uint32_t Q18 = rotr32(T[3] - rotl32(qm2, 30), 30);
    uint32_t Q17 = rotr32(T[4] - rotl32(qm4, 30), 30);

    ctx->Q11 = Q11;
    ctx->Q15 = Q15;
    ctx->Q16 = Q16;
    ctx->Q17 = Q17;
    ctx->Q18 = Q18;
    ctx->Q19 = Q19;
    ctx->Q21 = Q21;

    uint32_t Q[26];
    memset(Q, 0, sizeof(Q));
    Q[0] = qm4; Q[1] = qm2; Q[2] = qm2; Q[3] = 0; Q[4] = 0;
    Q[5] = 0xFFFFFFFFu; Q[6] = 0xFFFFFFFFu;
    Q[9] = 0xFFFFFFFFu; Q[10] = 0xFFFFFFFFu;
    Q[12] = 0; Q[13] = 0xFFFFFFFFu;
    Q[14] = Q10; Q[15] = Q11;
    Q[17] = 0; Q[18] = 0xFFFFFFFFu;
    Q[19] = Q15; Q[20] = Q16; Q[21] = Q17; Q[22] = Q18; Q[23] = Q19; Q[25] = Q21;

    uint32_t W0  = 0xFFFFFFFFu - 0u - rotl32(qm2, 30) - rotl32(qm4, 30) - K0;
    uint32_t W1  = 0xFFFFFFFFu - 0xFFFFFFFFu - rotl32(qm2, 30) - rotl32(qm2, 30) - K0;
    uint32_t W9  = Q10 - 0xFFFFFFFFu - 0xFFFFFFFFu - 0xFFFFFFFFu - K0;
    uint32_t W10 = Q11 - rotl32(Q10, 5) - 0u - 0xFFFFFFFFu - K0;
    uint32_t W13 = 0xFFFFFFFFu - 0u - r30_q11 - 0xFFFFFFFFu - K0;
    uint32_t W17 = step_W_from_Q(Q, 17);
    uint32_t W18 = step_W_from_Q(Q, 18);

    ctx->W0 = W0; ctx->W1 = W1; ctx->W9 = W9; ctx->W10 = W10;
    ctx->W13 = W13; ctx->W17 = W17; ctx->W18 = W18;

    /* Precompute inner-loop constants */
    ctx->c_W2 = 0u - 0xFFFFFFFFu - rotl32(qm2, 30) - K0;
    ctx->r18_xor_952_xor_W10 = rotr32(W18, 1) ^ 952u ^ W10;
    ctx->c_Q4 = 0xFFFFFFFFu - 0xFFFFFFFFu - K0; /* = -K0 */
    ctx->c_W8 = 0xFFFFFFFFu - 0u - 0xFFFFFFFFu - K0; /* = -K0 */
    ctx->w13_xor_w0 = W13 ^ W0;

    uint32_t f16 = ch32(Q15, 0xFFFFFFFFu, 0u);
    ctx->c_Q12 = Q17 - rotl32(Q16, 5) - f16 - K0;

    ctx->w3_const = rotr32(W17, 1) ^ W9 ^ W1;
    ctx->c_B0 = 0u - 0xFFFFFFFFu - K0 - ctx->w3_const;

    uint32_t f19 = ch32(Q18, rotl32(Q17, 30), rotl32(Q16, 30));
    ctx->c_W19 = 0u - rotl32(Q19, 5) - f19 - rotl32(Q15, 30) - K0;

    uint32_t f11 = ch32(Q10, 0xFFFFFFFFu, 0u);
    ctx->c_Q7 = 0u - rotl32(Q11, 5) - f11 - K0;

    /* W[5] = Q[6] - R5(Q[5]) - IF(Q[4], R30(Q[3]), R30(Q[2]=~0)) - R30(Q[1]=~0) - K0 */
    ctx->c_W5 = 0xFFFFFFFFu - 0xFFFFFFFFu - 0xFFFFFFFFu - K0; /* = 1 - K0 */
    /* W[6] = Q[7] - R5(Q[6]=~0) - IF(Q[5]=~0, R30(Q[4]), R30(Q[3])) - R30(Q[2]=~0) - K0 */
    ctx->c_W6 = 0u - 0xFFFFFFFFu - 0xFFFFFFFFu - K0;
    /* W[12] = Q[13](0) - R5(Q[12]) - IF(Q[11], R30(Q[10]), R30(Q[9]=~0)) - R30(Q[8]=0) - K0 */
    uint32_t f12 = ch32(Q11, r30_q11, 0xFFFFFFFFu);
    ctx->c_W12 = 0u - f12 - K0;
    /* W[20] = Q[21] - R5(Q[20]) - (Q[19] ^ R30(Q[18]) ^ R30(Q[17])) - R30(Q[16]) - K1 */
    ctx->c_W20 = Q21 - (Q19 ^ rotl32(Q18, 30) ^ rotl32(Q17, 30)) - rotl32(Q16, 30) - K1;
}

static void *block2_worker(void *arg) {
    Block2Ctx *ctx = (Block2Ctx *)arg;
    const uint32_t c_W2 = ctx->c_W2;
    const uint32_t r18_952_10 = ctx->r18_xor_952_xor_W10;
    const uint32_t c_Q4 = ctx->c_Q4;
    const uint32_t c_W8 = ctx->c_W8;
    const uint32_t w13_w0 = ctx->w13_xor_w0;
    const uint32_t c_Q12 = ctx->c_Q12;
    const uint32_t w3_const = ctx->w3_const;
    const uint32_t c_B0 = ctx->c_B0;
    const uint32_t T1 = ctx->T[1];
    const uint32_t c_W19 = ctx->c_W19;
    const uint32_t c_Q7 = ctx->c_Q7;
    const uint32_t c_W5 = ctx->c_W5;
    const uint32_t c_W6 = ctx->c_W6;
    const uint32_t c_W12 = ctx->c_W12;
    const uint32_t c_W20 = ctx->c_W20;
    const uint32_t W17 = ctx->W17;

    uint64_t total = 1ULL << 32;
    uint64_t chunk = (total + (uint64_t)ctx->nthreads - 1u) / (uint64_t)ctx->nthreads;
    uint64_t lo = (uint64_t)ctx->tid * chunk;
    uint64_t hi = lo + chunk;
    if (hi > total) hi = total;

    uint64_t local_cnt = 0;
    for (uint64_t iter = lo; iter < hi; iter++) {
        if ((local_cnt & 0xFFFFu) == 0u && atomic_load_explicit(ctx->found, memory_order_relaxed)) {
            break;
        }
        uint32_t q3 = (uint32_t)iter;
        uint32_t W2 = q3 + c_W2;
        uint32_t W4 = r18_952_10 ^ W2;
        uint32_t q4 = rotr32(c_Q4 - W4, 5);
        uint32_t r30_q4 = rotl32(q4, 30);
        uint32_t W8 = c_W8 - r30_q4;
        uint32_t W16 = rotl32(w13_w0 ^ W8 ^ W2, 1);
        uint32_t q12 = rotr32(c_Q12 - W16, 30);
        uint32_t qm1 = rotr32(q4 - rotl32(q3, 5) + c_B0, 30);
        uint32_t q20 = T1 - qm1;
        uint32_t W19 = q20 + c_W19;
        uint32_t f5 = ch32(q4, rotl32(q3, 30), 0xFFFFFFFFu);
        uint32_t W5 = c_W5 - f5;
        uint32_t W11 = rotr32(W19, 1) ^ W16 ^ W5 ^ w3_const;
        uint32_t q7 = rotr32(q12 + c_Q7 - W11, 30);

        uint32_t W6 = q7 + c_W6 - r30_q4;
        uint32_t W12 = c_W12 - rotl32(q12, 5);
        uint32_t W20 = c_W20 - rotl32(q20, 5);
        uint32_t exp20 = rotl32(W17 ^ W12 ^ W6 ^ W4, 1);
        local_cnt++;

        if (W20 == exp20) {
            /* Full reconstruction & verification */
            uint32_t Q[26];
            Q[0] = ctx->Qm4; Q[1] = ctx->Qm2; Q[2] = ctx->Qm2; Q[3] = qm1; Q[4] = 0u;
            Q[5] = 0xFFFFFFFFu; Q[6] = 0xFFFFFFFFu; Q[7] = q3; Q[8] = q4;
            Q[9] = 0xFFFFFFFFu; Q[10] = 0xFFFFFFFFu; Q[11] = q7; Q[12] = 0u; Q[13] = 0xFFFFFFFFu;
            Q[14] = ctx->Q11; Q[15] = ctx->Q11; Q[16] = q12; Q[17] = 0u; Q[18] = 0xFFFFFFFFu;
            Q[19] = ctx->Q15; Q[20] = ctx->Q16; Q[21] = ctx->Q17; Q[22] = ctx->Q18;
            Q[23] = ctx->Q19; Q[24] = q20; Q[25] = ctx->Q21;

            uint32_t w1[16];
            for (int i = 0; i < 16; i++) w1[i] = step_W_from_Q(Q, i);
            uint32_t cv1[5] = {
                Q[4], Q[3], rotl32(Q[2], 30), rotl32(Q[1], 30), rotl32(Q[0], 30)
            };
            uint32_t chk[5];
            sha1_compress_steps(cv1, w1, 21, chk);
            if ((w1[13] & 0xFFu) == 0x80u && w1[14] == 0u && w1[15] == 952u &&
                memcmp(chk, ctx->T, sizeof(chk)) == 0) {
                int expected = 0;
                if (atomic_compare_exchange_strong(ctx->found, &expected, 1)) {
                    memcpy(ctx->out_cv1, cv1, sizeof(cv1));
                    memcpy(ctx->out_w1, w1, sizeof(w1));
                    ctx->hit = true;
                }
                break;
            }
        }
    }
    atomic_fetch_add_explicit(ctx->tested, local_cnt, memory_order_relaxed);
    return NULL;
}

static bool solve_block2(const uint32_t T[5], int nthreads, uint64_t *rng,
                         uint32_t out_cv1[5], uint32_t out_w1[16], uint64_t *out_tested) {
    uint64_t total_tested = 0;
    for (int round = 0; round < 32; round++) {
        uint32_t qm2 = (uint32_t)splitmix64(rng);
        uint32_t qm4 = (uint32_t)splitmix64(rng);
        uint32_t q11_hi24 = (uint32_t)(splitmix64(rng) & 0xFFFFFFu);

        Block2Ctx base;
        memset(&base, 0, sizeof(base));
        block2_prepare(&base, T, qm2, qm4, q11_hi24);

        atomic_int found = 0;
        atomic_uint_fast64_t tested = 0;
        Block2Ctx *ctxs = calloc((size_t)nthreads, sizeof(Block2Ctx));
        pthread_t *th = calloc((size_t)nthreads, sizeof(pthread_t));
        for (int t = 0; t < nthreads; t++) {
            ctxs[t] = base;
            ctxs[t].found = &found;
            ctxs[t].tested = &tested;
            ctxs[t].tid = t;
            ctxs[t].nthreads = nthreads;
            pthread_create(&th[t], NULL, block2_worker, &ctxs[t]);
        }
        bool ok = false;
        for (int t = 0; t < nthreads; t++) {
            pthread_join(th[t], NULL);
            if (ctxs[t].hit) {
                memcpy(out_cv1, ctxs[t].out_cv1, 5 * sizeof(uint32_t));
                memcpy(out_w1, ctxs[t].out_w1, 16 * sizeof(uint32_t));
                ok = true;
            }
        }
        total_tested += atomic_load(&tested);
        free(ctxs);
        free(th);
        if (ok) {
            *out_tested = total_tested;
            return true;
        }
    }
    *out_tested = total_tested;
    return false;
}

/* ============================================================================
 * Phase 2: Block 1 (FIPS 180-4 IV -> CV1, unpadded 64 bytes)
 * ============================================================================ */

typedef struct {
    uint32_t CV1[5];
    uint32_t Q8, Q13, Q17, Q18, Q19, Q20, Q21;
    uint32_t r30_A0, r30_B0, r30_Qm2, r30_Qm3;
    uint32_t W11, W12, W13, W16, W17, W20;
    uint32_t c_W0, r16_13_8, c_Q2;
    uint32_t c_W6, r20_17_12, c_Q5;
    uint32_t c_W3, c_W5, c_Q15, c_W1;
    uint32_t c_c14, c_c9, w16_xor_w11, r17;
    uint32_t c_W10, c_W15, c_W18;
    atomic_int *found;
    atomic_uint_fast64_t *tested;
    int tid, nthreads;
    uint32_t out_w0[16];
    bool hit;
} Block1Ctx;

static void block1_prepare(Block1Ctx *ctx, const uint32_t CV1[5], uint32_t q8, uint32_t q13) {
    memcpy(ctx->CV1, CV1, sizeof(ctx->CV1));
    ctx->Q8 = q8;
    ctx->Q13 = q13;

    uint32_t Qm4 = rotr32(SHA1_IV[4], 30);
    uint32_t Qm3 = rotr32(SHA1_IV[3], 30);
    uint32_t Qm2 = rotr32(SHA1_IV[2], 30);
    uint32_t Qm1 = SHA1_IV[1];
    uint32_t Q0  = SHA1_IV[0];

    uint32_t Q21 = CV1[0] - SHA1_IV[0];
    uint32_t Q20 = CV1[1] - SHA1_IV[1];
    uint32_t Q19 = rotr32(CV1[2] - SHA1_IV[2], 30);
    uint32_t Q18 = rotr32(CV1[3] - SHA1_IV[3], 30);
    uint32_t Q17 = rotr32(CV1[4] - SHA1_IV[4], 30);

    ctx->Q17 = Q17; ctx->Q18 = Q18; ctx->Q19 = Q19; ctx->Q20 = Q20; ctx->Q21 = Q21;
    ctx->r30_A0  = rotl32(Q0, 30);
    ctx->r30_B0  = rotl32(Qm1, 30);
    ctx->r30_Qm2 = SHA1_IV[2];
    ctx->r30_Qm3 = SHA1_IV[3];

    uint32_t r30_q8  = rotl32(q8, 30);
    uint32_t r30_q13 = rotl32(q13, 30);

    uint32_t W16 = Q17 - 0u - r30_q13 - 0xFFFFFFFFu - K0;
    uint32_t W13 = q13 - rotl32(q13, 5) - 0u - r30_q8 - K0;
    uint32_t W8  = q8  - rotl32(q8, 5) - 0u - 0xFFFFFFFFu - K0;
    uint32_t W17 = Q18 - rotl32(Q17, 5) - r30_q13 - r30_q13 - K0;
    uint32_t W12 = q13 - 0xFFFFFFFFu - r30_q8 - r30_q8 - K0;
    uint32_t W11 = 0xFFFFFFFFu - 0u - r30_q8 - 0xFFFFFFFFu - K0;
    uint32_t W20 = Q21 - rotl32(Q20, 5) - (Q19 ^ rotl32(Q18, 30) ^ rotl32(Q17, 30)) - 0u - K1;

    ctx->W11 = W11; ctx->W12 = W12; ctx->W13 = W13;
    ctx->W16 = W16; ctx->W17 = W17; ctx->W20 = W20;

    uint32_t f0 = ch32(Qm1, SHA1_IV[2], SHA1_IV[3]);
    ctx->c_W0 = 0u - rotl32(Q0, 5) - f0 - SHA1_IV[4] - K0;
    ctx->r16_13_8 = rotr32(W16, 1) ^ W13 ^ W8;
    ctx->c_Q2 = 0xFFFFFFFFu - SHA1_IV[2] - K0;

    ctx->c_W6 = 0xFFFFFFFFu - 0u - 0xFFFFFFFFu - K0;
    ctx->r20_17_12 = rotr32(W20, 1) ^ W17 ^ W12;
    ctx->c_Q5 = 0xFFFFFFFFu + ctx->r30_A0 + K0;

    ctx->c_W3 = 0u - ctx->r30_B0 - K0;
    ctx->c_W5 = 0u - 0xFFFFFFFFu - K0;
    uint32_t f19 = ch32(Q18, rotl32(Q17, 30), 0u);
    ctx->c_Q15 = Q20 - rotl32(Q19, 5) - f19 - K0;
    ctx->w16_xor_w11 = W16 ^ W11;

    uint32_t f1 = ch32(Q0, ctx->r30_B0, SHA1_IV[2]);
    ctx->c_W1 = 0u - f1 - SHA1_IV[3] - K0;
    ctx->r17 = rotr32(W17, 1);

    uint32_t f14 = ch32(q13, 0xFFFFFFFFu, 0u);
    ctx->c_c14 = 0u - rotl32(q13, 5) - f14 - K0;
    uint32_t f9 = ch32(q8, 0xFFFFFFFFu, 0u);
    ctx->c_c9 = rotl32(q8, 5) + f9 + K0;

    /* For eq18 check: W[18] == ROTL(W[15] ^ W[10] ^ W[4] ^ W[2], 1)
     * W[18] = Q[19] - R5(Q[18]) - IF(Q[17], R30(Q[16]=0), R30(Q[15])) - R30(Q[14]) - K0
     * W[15] = Q[16](0) - R5(Q[15]) - IF(Q[14], R30(Q[13]), R30(Q[12]=~0)) - R30(Q[11]=0) - K0
     * W[10] = Q[11](0) - R5(Q[10]) - IF(Q[9], R30(Q[8]), R30(Q[7]=~0)) - R30(Q[6]=0) - K0 */
    ctx->c_W18 = Q19 - rotl32(Q18, 5) - r30_q13 - K0;
    uint32_t f15 = ch32(q13, r30_q13, 0xFFFFFFFFu);
    ctx->c_W15 = 0u - f15 - K0;
    uint32_t f10 = ch32(q8, r30_q8, 0xFFFFFFFFu);
    ctx->c_W10 = 0u - f10 - K0;
    (void)Qm4; (void)Qm3; (void)Qm2;
}

static void *block1_worker(void *arg) {
    Block1Ctx *ctx = (Block1Ctx *)arg;
    const uint32_t c_W0 = ctx->c_W0;
    const uint32_t r16_13_8 = ctx->r16_13_8;
    const uint32_t r30_A0 = ctx->r30_A0;
    const uint32_t r30_B0 = ctx->r30_B0;
    const uint32_t c_Q2 = ctx->c_Q2;
    const uint32_t c_W6 = ctx->c_W6;
    const uint32_t r20_17_12 = ctx->r20_17_12;
    const uint32_t c_Q5 = ctx->c_Q5;
    const uint32_t c_W3 = ctx->c_W3;
    const uint32_t c_W5 = ctx->c_W5;
    const uint32_t w16_w11 = ctx->w16_xor_w11;
    const uint32_t c_Q15 = ctx->c_Q15;
    const uint32_t c_W1 = ctx->c_W1;
    const uint32_t r17 = ctx->r17;
    const uint32_t c_c14 = ctx->c_c14;
    const uint32_t c_c9 = ctx->c_c9;
    const uint32_t c_W18 = ctx->c_W18;
    const uint32_t c_W15 = ctx->c_W15;
    const uint32_t c_W10 = ctx->c_W10;
    const uint32_t not_Q17 = ~ctx->Q17;

    uint64_t total = 1ULL << 32;
    uint64_t chunk = (total + (uint64_t)ctx->nthreads - 1u) / (uint64_t)ctx->nthreads;
    uint64_t lo = (uint64_t)ctx->tid * chunk;
    uint64_t hi = lo + chunk;
    if (hi > total) hi = total;

    uint64_t local_cnt = 0;
    for (uint64_t iter = lo; iter < hi; iter++) {
        if ((local_cnt & 0xFFFFu) == 0u && atomic_load_explicit(ctx->found, memory_order_relaxed)) {
            break;
        }
        uint32_t q1 = (uint32_t)iter;
        uint32_t W0 = q1 + c_W0;
        uint32_t W2 = r16_13_8 ^ W0;
        uint32_t f2 = ch32(q1, r30_A0, r30_B0);
        uint32_t q2 = rotr32(c_Q2 - f2 - W2, 5);
        uint32_t r30_q2 = rotl32(q2, 30);

        uint32_t W6 = c_W6 - r30_q2;
        uint32_t W4 = r20_17_12 ^ W6;
        uint32_t q5 = W4 + r30_q2 + c_Q5;

        uint32_t f3 = ch32(q2, rotl32(q1, 30), r30_A0);
        uint32_t W3 = c_W3 - f3;
        uint32_t W5 = c_W5 - rotl32(q5, 5) - rotl32(q1, 30);
        uint32_t W19 = rotl32(w16_w11 ^ W5 ^ W3, 1);
        uint32_t q15 = rotr32(c_Q15 - W19, 30);

        uint32_t W18 = c_W18 - (not_Q17 & rotl32(q15, 30));
        uint32_t W15 = c_W15 - rotl32(q15, 5);
        uint32_t W10 = rotr32(W18, 1) ^ W15 ^ W4 ^ W2;
        uint32_t q10 = rotr32(c_W10 - W10, 5);

        uint32_t W1 = q2 - rotl32(q1, 5) + c_W1;
        uint32_t rhs17 = r17 ^ W3 ^ W1;
        uint32_t c14 = q15 + c_c14;
        uint32_t c9 = c_c9 + rotl32(q5, 30);
        local_cnt++;

        if (((c14 - rotl32(q10, 30)) ^ (q10 - c9)) == rhs17) {
            uint32_t Q[26];
            Q[0] = rotr32(SHA1_IV[4], 30);
            Q[1] = rotr32(SHA1_IV[3], 30);
            Q[2] = rotr32(SHA1_IV[2], 30);
            Q[3] = SHA1_IV[1];
            Q[4] = SHA1_IV[0];
            Q[5] = q1; Q[6] = q2; Q[7] = 0xFFFFFFFFu; Q[8] = 0xFFFFFFFFu;
            Q[9] = q5; Q[10] = 0u; Q[11] = 0xFFFFFFFFu; Q[12] = ctx->Q8; Q[13] = ctx->Q8;
            Q[14] = q10; Q[15] = 0u; Q[16] = 0xFFFFFFFFu; Q[17] = ctx->Q13; Q[18] = ctx->Q13;
            Q[19] = q15; Q[20] = 0u; Q[21] = ctx->Q17; Q[22] = ctx->Q18;
            Q[23] = ctx->Q19; Q[24] = ctx->Q20; Q[25] = ctx->Q21;

            uint32_t w0[16];
            for (int i = 0; i < 16; i++) w0[i] = step_W_from_Q(Q, i);
            uint32_t chk[5];
            sha1_compress_steps(SHA1_IV, w0, 21, chk);
            if (memcmp(chk, ctx->CV1, sizeof(chk)) == 0) {
                int expected = 0;
                if (atomic_compare_exchange_strong(ctx->found, &expected, 1)) {
                    memcpy(ctx->out_w0, w0, sizeof(w0));
                    ctx->hit = true;
                }
                break;
            }
        }
    }
    atomic_fetch_add_explicit(ctx->tested, local_cnt, memory_order_relaxed);
    return NULL;
}

static bool solve_block1(const uint32_t CV1[5], int nthreads, uint64_t *rng,
                         uint32_t out_w0[16], uint64_t *out_tested) {
    uint64_t total_tested = 0;
    for (int round = 0; round < 32; round++) {
        uint32_t q8  = (uint32_t)splitmix64(rng);
        uint32_t q13 = (uint32_t)splitmix64(rng);

        Block1Ctx base;
        memset(&base, 0, sizeof(base));
        block1_prepare(&base, CV1, q8, q13);

        atomic_int found = 0;
        atomic_uint_fast64_t tested = 0;
        Block1Ctx *ctxs = calloc((size_t)nthreads, sizeof(Block1Ctx));
        pthread_t *th = calloc((size_t)nthreads, sizeof(pthread_t));
        for (int t = 0; t < nthreads; t++) {
            ctxs[t] = base;
            ctxs[t].found = &found;
            ctxs[t].tested = &tested;
            ctxs[t].tid = t;
            ctxs[t].nthreads = nthreads;
            pthread_create(&th[t], NULL, block1_worker, &ctxs[t]);
        }
        bool ok = false;
        for (int t = 0; t < nthreads; t++) {
            pthread_join(th[t], NULL);
            if (ctxs[t].hit) {
                memcpy(out_w0, ctxs[t].out_w0, 16 * sizeof(uint32_t));
                ok = true;
            }
        }
        total_tested += atomic_load(&tested);
        free(ctxs);
        free(th);
        if (ok) {
            *out_tested = total_tested;
            return true;
        }
    }
    *out_tested = total_tested;
    return false;
}

/* ============================================================================
 * CLI & Self-Test
 * ============================================================================ */

static bool parse_hex_target(const char *hex, uint32_t T[5]) {
    if (strlen(hex) != 40) return false;
    for (int i = 0; i < 5; i++) {
        uint32_t v = 0;
        for (int j = 0; j < 8; j++) {
            char c = hex[i * 8 + j];
            uint32_t d;
            if (c >= '0' && c <= '9') d = (uint32_t)(c - '0');
            else if (c >= 'a' && c <= 'f') d = (uint32_t)(c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') d = (uint32_t)(c - 'A' + 10);
            else return false;
            v = (v << 4) | d;
        }
        T[i] = v;
    }
    return true;
}

static bool self_test(void) {
    /* 1. Full 80-step FIPS 180-4 SHA-1("abc") */
    uint32_t d[5];
    sha1_full_hash_steps((const uint8_t *)"abc", 3, 80, d);
    const uint32_t exp[5] = {0xA9993E36u, 0x4706816Au, 0xBA3E2571u, 0x7850C26Cu, 0x9CD0D89Du};
    if (memcmp(d, exp, sizeof(d)) != 0) {
        fprintf(stderr, "SELF-TEST FAIL: SHA-1(abc) mismatch\n");
        return false;
    }
    /* 2. Verify Block 1 algebra (eq16, eq18, eq19, eq20 all hold identically for any q1) */
    uint32_t CV1[5] = {0x00000000u, 0x11223344u, 0x55667788u, 0x55667788u, 0x99AABBCCu};
    Block1Ctx b1;
    memset(&b1, 0, sizeof(b1));
    block1_prepare(&b1, CV1, 0x12345678u, 0xCAFEBABEu);
    uint32_t q1 = 0x01020304u;
    uint32_t b1_W0 = q1 + b1.c_W0;
    uint32_t b1_W2 = b1.r16_13_8 ^ b1_W0;
    uint32_t b1_q2 = rotr32(b1.c_Q2 - ch32(q1, b1.r30_A0, b1.r30_B0) - b1_W2, 5);
    uint32_t b1_r30_q2 = rotl32(b1_q2, 30);
    uint32_t b1_W6 = b1.c_W6 - b1_r30_q2;
    uint32_t b1_W4 = b1.r20_17_12 ^ b1_W6;
    uint32_t b1_q5 = b1_W4 + b1_r30_q2 + b1.c_Q5;
    uint32_t b1_W3 = b1.c_W3 - ch32(b1_q2, rotl32(q1, 30), b1.r30_A0);
    uint32_t b1_W5 = b1.c_W5 - rotl32(b1_q5, 5) - rotl32(q1, 30);
    uint32_t b1_W19 = rotl32(b1.w16_xor_w11 ^ b1_W5 ^ b1_W3, 1);
    uint32_t b1_q15 = rotr32(b1.c_Q15 - b1_W19, 30);
    uint32_t b1_W18 = b1.c_W18 - ((~b1.Q17) & rotl32(b1_q15, 30));
    uint32_t b1_W15 = b1.c_W15 - rotl32(b1_q15, 5);
    uint32_t b1_W10 = rotr32(b1_W18, 1) ^ b1_W15 ^ b1_W4 ^ b1_W2;
    uint32_t b1_q10 = rotr32(b1.c_W10 - b1_W10, 5);
    uint32_t Q1a[26] = {
        rotr32(SHA1_IV[4], 30), rotr32(SHA1_IV[3], 30), rotr32(SHA1_IV[2], 30), SHA1_IV[1], SHA1_IV[0],
        q1, b1_q2, 0xFFFFFFFFu, 0xFFFFFFFFu, b1_q5, 0u, 0xFFFFFFFFu, b1.Q8, b1.Q8,
        b1_q10, 0u, 0xFFFFFFFFu, b1.Q13, b1.Q13, b1_q15, 0u, b1.Q17, b1.Q18, b1.Q19, b1.Q20, b1.Q21
    };
    uint32_t w0_t[21];
    for (int i = 0; i < 21; i++) w0_t[i] = step_W_from_Q(Q1a, i);
    if (w0_t[16] != rotl32(w0_t[13] ^ w0_t[8] ^ w0_t[2] ^ w0_t[0], 1) ||
        w0_t[18] != rotl32(w0_t[15] ^ w0_t[10] ^ w0_t[4] ^ w0_t[2], 1) ||
        w0_t[19] != rotl32(w0_t[16] ^ w0_t[11] ^ w0_t[5] ^ w0_t[3], 1) ||
        w0_t[20] != rotl32(w0_t[17] ^ w0_t[12] ^ w0_t[6] ^ w0_t[4], 1)) {
        fprintf(stderr, "SELF-TEST FAIL: Block 1 identity mismatch\n");
        return false;
    }
    /* 3. Verify Block 2 algebra matches 4/5 output words and exact 119B padding */
    uint32_t T[5] = {0x12345678u, 0x9ABCDEF0u, 0x11223344u, 0x55667788u, 0xAABBCCDDu};
    Block2Ctx b2;
    memset(&b2, 0, sizeof(b2));
    block2_prepare(&b2, T, 0x13579BDFu, 0x2468ACE0u, 0x424242u);
    uint32_t q3 = 0xDEADBEEFu;
    uint32_t W2 = q3 + b2.c_W2;
    uint32_t W4 = b2.r18_xor_952_xor_W10 ^ W2;
    uint32_t q4 = rotr32(b2.c_Q4 - W4, 5);
    uint32_t W8 = b2.c_W8 - rotl32(q4, 30);
    uint32_t W16 = rotl32(b2.w13_xor_w0 ^ W8 ^ W2, 1);
    uint32_t q12 = rotr32(b2.c_Q12 - W16, 30);
    uint32_t qm1 = rotr32(q4 - rotl32(q3, 5) + b2.c_B0, 30);
    uint32_t q20 = T[1] - qm1;
    uint32_t W19 = q20 + b2.c_W19;
    uint32_t W5 = b2.c_W5 - ch32(q4, rotl32(q3, 30), 0xFFFFFFFFu);
    uint32_t W11 = rotr32(W19, 1) ^ W16 ^ W5 ^ b2.w3_const;
    uint32_t q7 = rotr32(q12 + b2.c_Q7 - W11, 30);
    uint32_t Q[26] = {
        b2.Qm4, b2.Qm2, b2.Qm2, qm1, 0u,
        0xFFFFFFFFu, 0xFFFFFFFFu, q3, q4,
        0xFFFFFFFFu, 0xFFFFFFFFu, q7, 0u, 0xFFFFFFFFu,
        b2.Q11, b2.Q11, q12, 0u, 0xFFFFFFFFu,
        b2.Q15, b2.Q16, b2.Q17, b2.Q18, b2.Q19, q20, b2.Q21
    };
    uint32_t w1[16];
    for (int i = 0; i < 16; i++) w1[i] = step_W_from_Q(Q, i);
    uint32_t cv1[5] = {Q[4], Q[3], rotl32(Q[2], 30), rotl32(Q[1], 30), rotl32(Q[0], 30)};
    uint32_t chk[5];
    sha1_compress_steps(cv1, w1, 21, chk);
    if ((w1[13] & 0xFFu) != 0x80u || w1[14] != 0u || w1[15] != 952u ||
        chk[1] != T[1] || chk[2] != T[2] || chk[3] != T[3] || chk[4] != T[4]) {
        fprintf(stderr, "SELF-TEST FAIL: Block 2 identity mismatch\n");
        return false;
    }
    printf("SELF-TEST PASS: FIPS 180-4 SHA-1(abc), Block 1 algebra, Block 2 algebra\n");
    return true;
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--self-test") == 0) {
        return self_test() ? 0 : 1;
    }
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <40-hex-target> [--threads T] [--seed S]\n", argv[0]);
        fprintf(stderr, "       %s --self-test\n", argv[0]);
        return 2;
    }
    uint32_t T[5];
    if (!parse_hex_target(argv[1], T)) {
        fprintf(stderr, "Invalid 40-hex target: %s\n", argv[1]);
        return 2;
    }
    int nthreads = 8;
    uint64_t seed = 0x2026121800000021ULL;
    for (int i = 2; i < argc; i++) {
        if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 0);
        }
    }
    if (nthreads < 1) nthreads = 1;

    uint64_t rng = seed;
    uint32_t cv1[5], w1[16], w0[16];
    uint64_t b2_tested = 0, b1_tested = 0;

    double t0 = wall_seconds();
    if (!solve_block2(T, nthreads, &rng, cv1, w1, &b2_tested)) {
        fprintf(stderr, "Block 2 failed after 32 rounds\n");
        return 1;
    }
    double t1 = wall_seconds();
    fprintf(stderr, "[Block 2] solved in %.3fs (%" PRIu64 " candidates, %.2f B/s) CV1=%08x%08x%08x%08x%08x\n",
            t1 - t0, b2_tested, (double)b2_tested / ((t1 - t0) * 1e9),
            cv1[0], cv1[1], cv1[2], cv1[3], cv1[4]);

    if (!solve_block1(cv1, nthreads, &rng, w0, &b1_tested)) {
        fprintf(stderr, "Block 1 failed after 32 rounds\n");
        return 1;
    }
    double t2 = wall_seconds();
    fprintf(stderr, "[Block 1] solved in %.3fs (%" PRIu64 " candidates, %.2f B/s)\n",
            t2 - t1, b1_tested, (double)b1_tested / ((t2 - t1) * 1e9));

    /* Assemble 119-byte message (big-endian words) */
    uint8_t msg[119];
    for (int i = 0; i < 16; i++) {
        msg[i * 4 + 0] = (uint8_t)(w0[i] >> 24);
        msg[i * 4 + 1] = (uint8_t)(w0[i] >> 16);
        msg[i * 4 + 2] = (uint8_t)(w0[i] >> 8);
        msg[i * 4 + 3] = (uint8_t)(w0[i]);
    }
    for (int i = 0; i < 13; i++) {
        msg[64 + i * 4 + 0] = (uint8_t)(w1[i] >> 24);
        msg[64 + i * 4 + 1] = (uint8_t)(w1[i] >> 16);
        msg[64 + i * 4 + 2] = (uint8_t)(w1[i] >> 8);
        msg[64 + i * 4 + 3] = (uint8_t)(w1[i]);
    }
    msg[64 + 52] = (uint8_t)(w1[13] >> 24);
    msg[64 + 53] = (uint8_t)(w1[13] >> 16);
    msg[64 + 54] = (uint8_t)(w1[13] >> 8);

    uint32_t full_out[5];
    sha1_full_hash_steps(msg, 119, 21, full_out);
    if (memcmp(full_out, T, sizeof(full_out)) != 0) {
        fprintf(stderr, "INTERNAL VERIFY ERROR!\n");
        return 1;
    }

    printf("TARGET=");
    for (int i = 0; i < 5; i++) printf("%08x", T[i]);
    printf("\nMSG119=");
    for (int i = 0; i < 119; i++) printf("%02x", msg[i]);
    printf("\nTIME_S=%.3f (B2=%.3fs B1=%.3fs)\n", t2 - t0, t1 - t0, t2 - t1);
    return 0;
}
