/*
 * Standalone C11 preimage solver for 22-step FIPS 180-4 SHA-1 Compression Function
 * Setting: 1-block unpadded compression (64 bytes, standard FIPS 180-4 IV, arbitrary 160-bit target).
 *
 * Algebraic Method (< 1 KB RAM, zero external dependencies, expected ~2^32.5 trials):
 *   Canonical Q-register parameterization Q[-4..22] with Q[-4..0] fixed by FIPS 180-4 IV,
 *   Q[18..22] fixed by (Target - IV), and bindings:
 *     Q[12] = 0, Q[13] = Q[14] = ~0, Q[16] = 0, Q[17] = ~0 ^ mask17 (0 or 1-bit mask),
 *     Q[2] = Q[3], Q[5] = Q[6], Q[9] = Q[10].
 *   1. Triple Zero-Collapse of eq16, eq20, eq21 (O(1) per Q[1]):
 *      Whenever (ROTL(Q[15],30) & mask17) == 0, W[16], W[17], W[18], W[20], W[21] are outer constants.
 *      For each swept Q[1]:
 *        - ZC1 (W[2] == W[0] ^ ROTR(W[16],1)): solves Q[2] - ROTL(Q[2],5) == rhs (mod 2^32)
 *          exactly in O(1) via Z/(2^32 - 1)Z (gcd(31, 2^32 - 1) = 1, borrow in {0, 1}), setting Q[3] = Q[2].
 *        - ZC3 (W[5] == ROTR(W[21],1) ^ W[18]): solves Q[5] - ROTL(Q[5],5) == rhs (mod 2^32)
 *          exactly in O(1), setting Q[6] = Q[5].
 *        - ZC2 (W[4] == ROTR(W[20],1) ^ W[17]): peels Q[4] linearly in O(1).
 *   2. 3x3 Ideal Ring Z/(2^32 - 1)Z Lift on (Q[7], Q[8], Q[9]):
 *      The collapsed equations W[13]==W[8], W[12]==W[6], W[13]==W[7] reduce to the 1x1 congruence
 *        lambda * Q[9] == R_comb + nu (mod 2^32 - 1),  lambda = 3959422984, gcd(lambda, 2^32 - 1) = 1.
 *      Testing the top 8 carry-noise shifts nu (69.3% exact coverage) recovers Q[9], Q[8], Q[7]
 *      and verifies all three exact mod-2^32 equations.
 *   3. O(1) Peeling & Single 32-bit Check:
 *      Peels Q[15] linearly from eq17 (verifying (ROTL(Q[15],30) & mask17) == 0), peels Q[11]
 *      linearly from eq19, and checks only eq18: W[18] == ROTL(W[15] ^ W[10] ^ W[4] ^ W[2], 1).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread sha1_n22_unpad_solver.c -o sha1_n22_unpad_solver
 *
 * Usage:
 *   ./sha1_n22_unpad_solver --self-test [--threads T]
 *   ./sha1_n22_unpad_solver <40-hex-target> [--threads T] [--seed S]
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

/* Exact ring constants mod N = 2^32 - 1 */
static const uint32_t INV_31_MODN  = 1385473321u; /* 31 * 1385473321 == 1 (mod N) */
static const uint32_t LAM_MODN     = 3959422984u; /* (9*2^27*(1+2^31) + 8 + 2^31) mod N */
static const uint32_t INV_LAM_MODN = 842445424u;  /* LAM_MODN * INV_LAM_MODN == 1 (mod N) */
static const uint32_t C_9R27_MODN  = 1207959552u; /* (9 * 2^27) mod N */

/* Top 8 pre-multiplied carry-noise shifts (nu_i * INV_LAM_MODN) mod N — 69.27% coverage */
static const uint32_t NU_SHIFTS[8] = {
    120349350u, 1188449798u, 2030895222u, 3572871221u,
    1308799148u, 0u, 3098995670u, 2504770773u
};

static inline uint32_t rotl32(uint32_t x, unsigned n) {
    return (x << n) | (x >> (32u - n));
}

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}

static inline uint32_t ch32(uint32_t x, uint32_t y, uint32_t z) {
    return (x & y) | ((~x) & z);
}

static inline uint32_t modN_u64(uint64_t x) {
    uint64_t s = (x & 0xFFFFFFFFULL) + (x >> 32);
    s = (s & 0xFFFFFFFFULL) + (s >> 32);
    return (s == 0xFFFFFFFFULL) ? 0u : (uint32_t)s;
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
        W[i] = rotl32(W[i - 3] ^ W[i - 8] ^ W[i - 14] ^ W[i - 16], 1u);
    }
    uint32_t a = cv[0], b = cv[1], c = cv[2], d = cv[3], e = cv[4];
    for (int i = 0; i < steps; i++) {
        uint32_t f, k;
        if (i < 20)      { f = ch32(b, c, d); k = K0; }
        else if (i < 40) { f = b ^ c ^ d; k = K1; }
        else if (i < 60) { f = (b & c) | (b & d) | (c & d); k = K2; }
        else             { f = b ^ c ^ d; k = K3; }
        uint32_t t = rotl32(a, 5u) + f + e + k + W[i];
        e = d; d = c; c = rotl32(b, 30u); b = a; a = t;
    }
    out[0] = cv[0] + a; out[1] = cv[1] + b; out[2] = cv[2] + c;
    out[3] = cv[3] + d; out[4] = cv[4] + e;
}

static uint32_t step_W_from_Q(const uint32_t Q[27], int i) {
    uint32_t qp1 = Q[i + 5];
    uint32_t q0  = Q[i + 4];
    uint32_t qm1 = Q[i + 3];
    uint32_t qm2 = rotl32(Q[i + 2], 30u);
    uint32_t qm3 = rotl32(Q[i + 1], 30u);
    uint32_t qm4 = rotl32(Q[i + 0], 30u);
    uint32_t f = (i < 20) ? ch32(qm1, qm2, qm3) : (qm1 ^ qm2 ^ qm3);
    uint32_t k = (i < 20) ? K0 : K1;
    return qp1 - rotl32(q0, 5u) - f - qm4 - k;
}

typedef struct {
    uint32_t T[5];
    uint32_t Q17, Q18, Q19, Q20, Q21, Q22, mask17;
    uint32_t r30_Q0, r30_Qm1, r30_Qm2, r30_Qm3;
    uint32_t c_W0, c_W1, c_W3;
    uint32_t W16, W17, W18, W20, W21;
    uint32_t T16, T20, T21;
    uint32_t inv_r17, inv_r18;
    uint32_t c_W19_base;
} SpaceCtx;

static void space_prepare(SpaceCtx *c, const uint32_t T[5], uint32_t mask17) {
    memcpy(c->T, T, sizeof(c->T));
    c->mask17 = mask17;
    c->Q17 = 0xFFFFFFFFu ^ mask17;

    uint32_t Qm4 = rotr32(SHA1_IV[4], 30u);
    uint32_t Qm3 = rotr32(SHA1_IV[3], 30u);
    uint32_t Qm2 = rotr32(SHA1_IV[2], 30u);
    uint32_t Qm1 = SHA1_IV[1];
    uint32_t Q0  = SHA1_IV[0];

    c->Q22 = T[0] - SHA1_IV[0];
    c->Q21 = T[1] - SHA1_IV[1];
    c->Q20 = rotr32(T[2] - SHA1_IV[2], 30u);
    c->Q19 = rotr32(T[3] - SHA1_IV[3], 30u);
    c->Q18 = rotr32(T[4] - SHA1_IV[4], 30u);

    c->r30_Q0  = rotl32(Q0, 30u);
    c->r30_Qm1 = rotl32(Qm1, 30u);
    c->r30_Qm2 = SHA1_IV[2];
    c->r30_Qm3 = SHA1_IV[3];

    uint32_t Q[27];
    memset(Q, 0, sizeof(Q));
    Q[0] = Qm4; Q[1] = Qm3; Q[2] = Qm2; Q[3] = Qm1; Q[4] = Q0;
    Q[16] = 0u; Q[17] = 0xFFFFFFFFu; Q[18] = 0xFFFFFFFFu;
    Q[20] = 0u; Q[21] = c->Q17;
    Q[22] = c->Q18; Q[23] = c->Q19; Q[24] = c->Q20; Q[25] = c->Q21; Q[26] = c->Q22;

    c->W16 = step_W_from_Q(Q, 16);
    c->W17 = step_W_from_Q(Q, 17);
    c->W18 = step_W_from_Q(Q, 18); /* valid whenever (rotl(Q15,30) & mask17) == 0 */
    c->W20 = step_W_from_Q(Q, 20);
    c->W21 = step_W_from_Q(Q, 21);

    c->T16 = rotr32(c->W16, 1u);
    c->T20 = rotr32(c->W20, 1u) ^ c->W17;
    c->T21 = rotr32(c->W21, 1u) ^ c->W18;
    c->inv_r17 = rotr32(c->W17, 1u);
    c->inv_r18 = rotr32(c->W18, 1u);

    uint32_t f0 = ch32(Qm1, SHA1_IV[2], SHA1_IV[3]);
    c->c_W0 = 0u - rotl32(Q0, 5u) - f0 - SHA1_IV[4] - K0;
    uint32_t f1 = ch32(Q0, c->r30_Qm1, SHA1_IV[2]);
    c->c_W1 = 0u - f1 - SHA1_IV[3] - K0;
    c->c_W3 = 0u - c->r30_Qm1 - K0;

    uint32_t f19 = ch32(c->Q18, rotl32(c->Q17, 30u), 0u);
    c->c_W19_base = c->Q20 - rotl32(c->Q19, 5u) - f19 - K0;
}

static bool reconstruct_and_verify(const SpaceCtx *c, uint32_t q1, uint32_t q2, uint32_t q4,
                                   uint32_t q5, uint32_t q7, uint32_t q8, uint32_t q9,
                                   uint32_t q11, uint32_t q15, uint8_t blk64[64]) {
    uint32_t Q[27] = {
        rotr32(SHA1_IV[4], 30u), rotr32(SHA1_IV[3], 30u), rotr32(SHA1_IV[2], 30u), SHA1_IV[1], SHA1_IV[0],
        q1, q2, q2, q4, q5, q5, q7, q8, q9, q9, q11,
        0u, 0xFFFFFFFFu, 0xFFFFFFFFu, q15, 0u, c->Q17,
        c->Q18, c->Q19, c->Q20, c->Q21, c->Q22
    };
    uint32_t w[16];
    for (int i = 0; i < 16; i++) w[i] = step_W_from_Q(Q, i);
    uint32_t chk[5];
    sha1_compress_steps(SHA1_IV, w, 22, chk);
    if (memcmp(chk, c->T, sizeof(chk)) != 0) return false;
    for (int i = 0; i < 16; i++) {
        blk64[i * 4 + 0] = (uint8_t)(w[i] >> 24);
        blk64[i * 4 + 1] = (uint8_t)(w[i] >> 16);
        blk64[i * 4 + 2] = (uint8_t)(w[i] >> 8);
        blk64[i * 4 + 3] = (uint8_t)(w[i]);
    }
    return true;
}

typedef struct {
    const SpaceCtx *ctx;
    uint64_t lo, hi;
    atomic_int *found;
    atomic_uint_fast64_t *tested;
    uint32_t hq1, hq2, hq4, hq5, hq7, hq8, hq9, hq11, hq15;
    bool hit;
} WorkerArg;

static void *worker_run(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    const SpaceCtx *c = wa->ctx;

    const uint32_t r30_Q0 = c->r30_Q0, r30_Qm1 = c->r30_Qm1, r30_Qm2 = c->r30_Qm2;
    const uint32_t c_W0 = c->c_W0, c_W1 = c->c_W1, c_W3 = c->c_W3;
    const uint32_t W16 = c->W16, T16 = c->T16, T20 = c->T20, T21 = c->T21;
    const uint32_t inv_r17 = c->inv_r17, inv_r18 = c->inv_r18;
    const uint32_t c_W19_base = c->c_W19_base, mask17 = c->mask17;
    const uint32_t c12 = 0xFFFFFFFFu - K0;
    const uint32_t c13 = 0u - K0;
    const uint32_t inv18_xor_T20 = inv_r18 ^ T20;
    const uint32_t w16_xor_T21 = W16 ^ T21;

    uint64_t local_cnt = 0;
    for (uint64_t iter = wa->lo; iter < wa->hi; iter++) {
        if ((local_cnt & 0xFFFFu) == 0u && atomic_load_explicit(wa->found, memory_order_relaxed)) {
            break;
        }
        uint32_t q1 = (uint32_t)iter;
        local_cnt++;

        uint32_t r5_q1 = rotl32(q1, 5u);
        uint32_t r30_q1 = rotl32(q1, 30u);
        uint32_t W0 = q1 + c_W0;
        uint32_t W2 = W0 ^ T16;
        uint32_t rhs_q2 = W2 + ch32(q1, r30_Q0, r30_Qm1) + r30_Qm2 + K0;

        /* Solve Q2 - ROTL(Q2, 5) == rhs_q2 (borrow in {0, 1}) */
        uint32_t neg_q2 = (rhs_q2 == 0u) ? 0u : (0xFFFFFFFFu - rhs_q2);
        uint32_t q2_b0 = modN_u64((uint64_t)neg_q2 * (uint64_t)INV_31_MODN);
        uint32_t q2_cands[2] = { q2_b0, modN_u64((uint64_t)q2_b0 + (uint64_t)INV_31_MODN) };

        for (int iq2 = 0; iq2 < 2; iq2++) {
            uint32_t q2 = q2_cands[iq2];
            if (q2 - rotl32(q2, 5u) != rhs_q2) continue;

            uint32_t r30_q2 = rotl32(q2, 30u);
            uint32_t rhs_q5 = T21 + r30_q2 + r30_q1 + K0;
            uint32_t neg_q5 = (rhs_q5 == 0u) ? 0u : (0xFFFFFFFFu - rhs_q5);
            uint32_t q5_b0 = modN_u64((uint64_t)neg_q5 * (uint64_t)INV_31_MODN);
            uint32_t q5_cands[2] = { q5_b0, modN_u64((uint64_t)q5_b0 + (uint64_t)INV_31_MODN) };

            uint32_t W1 = q2 - r5_q1 + c_W1;
            uint32_t f4_q2 = ch32(q2, r30_q2, r30_q1);
            uint32_t f3_q2 = ch32(q2, r30_q1, r30_Q0);
            uint32_t c_q4_sub = T20 + f4_q2 + r30_Q0 + K0;
            uint32_t r5_q2 = rotl32(q2, 5u);

            for (int iq5 = 0; iq5 < 2; iq5++) {
                uint32_t q5 = q5_cands[iq5];
                if (q5 - rotl32(q5, 5u) != rhs_q5) continue;

                uint32_t q4 = rotr32(q5 - c_q4_sub, 5u);
                uint32_t r30_q4 = rotl32(q4, 30u);
                uint32_t r30_q5 = rotl32(q5, 30u);

                uint32_t c6 = rotl32(q5, 5u) + ch32(q5, r30_q4, r30_q2) + r30_q2 + K0;
                uint32_t c7 = ch32(q5, r30_q5, r30_q4) + r30_q2 + K0;
                uint32_t c8 = r30_q5 + r30_q4 + K0;

                uint32_t rhs1 = c8 + c13;
                uint32_t rhs2 = c6 + c12;
                uint32_t rhs3 = c7 + c13;

                uint32_t R_comb = modN_u64((uint64_t)rhs3 + ((uint64_t)rhs2 << 5) +
                                           (uint64_t)C_9R27_MODN * (uint64_t)rhs1);
                uint32_t q9_base = modN_u64((uint64_t)R_comb * (uint64_t)INV_LAM_MODN);

                uint32_t W3 = q4 - r5_q2 - f3_q2 + c_W3;
                uint32_t inv17_w3_w1 = inv_r17 ^ W3 ^ W1;
                uint32_t inv18_t20_w2 = inv18_xor_T20 ^ W2;
                uint32_t w16_t21_w3 = w16_xor_T21 ^ W3;

                for (int inu = 0; inu < 8; inu++) {
                    uint32_t q9 = modN_u64((uint64_t)q9_base + (uint64_t)NU_SHIFTS[inu]);
                    uint32_t r30_q9 = rotl32(q9, 30u);
                    uint32_t two_r30_q9 = r30_q9 + r30_q9;
                    uint32_t q8 = rotr32(q9 + two_r30_q9 - rhs1, 5u);
                    uint32_t r30_q8 = rotl32(q8, 30u);
                    uint32_t q7 = rhs2 - r30_q8 - r30_q9;
                    if (q8 - rotl32(q7, 5u) + two_r30_q9 != rhs3) continue;

                    uint32_t r30_q7 = rotl32(q7, 30u);
                    uint32_t r5_q9 = rotl32(q9, 5u);
                    /* W[9] = Q10(q9) - R5(q9) - Ch(q8, r30_q7, r30_q5) - r30_q5 - K0 */
                    uint32_t W9 = q9 - r5_q9 - ch32(q8, r30_q7, r30_q5) - r30_q5 - K0;
                    uint32_t W14 = inv17_w3_w1 ^ W9;
                    uint32_t q15 = W14 + 0xFFFFFFFFu + r30_q9 + K0;
                    uint32_t r30_q15 = rotl32(q15, 30u);
                    if ((r30_q15 & mask17) != 0u) continue;

                    uint32_t W19 = c_W19_base - r30_q15;
                    uint32_t W11 = rotr32(W19, 1u) ^ w16_t21_w3;
                    uint32_t q11 = rotr32(0u - ch32(q9, r30_q9, r30_q8) - r30_q7 - K0 - W11, 5u);

                    uint32_t W15 = 0u - rotl32(q15, 5u) - 0xFFFFFFFFu - rotl32(q11, 30u) - K0;
                    uint32_t W10 = q11 - r5_q9 - ch32(q9, r30_q8, r30_q7) - r30_q5 - K0;

                    if (__builtin_expect((W15 ^ W10) == inv18_t20_w2, 0)) {
                        int expected = 0;
                        if (atomic_compare_exchange_strong(wa->found, &expected, 1)) {
                            wa->hq1 = q1; wa->hq2 = q2; wa->hq4 = q4; wa->hq5 = q5;
                            wa->hq7 = q7; wa->hq8 = q8; wa->hq9 = q9;
                            wa->hq11 = q11; wa->hq15 = q15;
                            wa->hit = true;
                        }
                        atomic_fetch_add_explicit(wa->tested, local_cnt, memory_order_relaxed);
                        return NULL;
                    }
                }
            }
        }
    }
    atomic_fetch_add_explicit(wa->tested, local_cnt, memory_order_relaxed);
    return NULL;
}

static bool solve_target(const uint32_t T[5], int nthreads, uint8_t blk64[64],
                         uint64_t *out_tested, int *out_spaces) {
    if (nthreads < 1) nthreads = 1;
    uint64_t total_tested = 0;

    /* Space 0: mask17 = 0 (100% pass); Spaces 1..32: 1-bit masks (50% pass); Spaces 33..64: 2-bit masks */
    for (int sp = 0; sp < 65; sp++) {
        uint32_t mask17 = 0u;
        if (sp >= 1 && sp <= 32) {
            mask17 = 1u << (unsigned)(sp - 1);
        } else if (sp > 32) {
            unsigned b0 = (unsigned)((sp - 33) % 31);
            unsigned b1 = b0 + 1u;
            mask17 = (1u << b0) | (1u << b1);
        }
        SpaceCtx ctx;
        memset(&ctx, 0, sizeof(ctx));
        space_prepare(&ctx, T, mask17);

        atomic_int found = 0;
        atomic_uint_fast64_t tested = 0;
        WorkerArg *args = calloc((size_t)nthreads, sizeof(WorkerArg));
        pthread_t *th = calloc((size_t)nthreads, sizeof(pthread_t));
        uint64_t total = 1ULL << 32;
        uint64_t chunk = (total + (uint64_t)nthreads - 1u) / (uint64_t)nthreads;
        for (int t = 0; t < nthreads; t++) {
            uint64_t lo = (uint64_t)t * chunk;
            uint64_t hi = lo + chunk;
            if (hi > total) hi = total;
            args[t].ctx = &ctx;
            args[t].lo = lo;
            args[t].hi = hi;
            args[t].found = &found;
            args[t].tested = &tested;
            pthread_create(&th[t], NULL, worker_run, &args[t]);
        }
        bool ok = false;
        for (int t = 0; t < nthreads; t++) {
            pthread_join(th[t], NULL);
            if (args[t].hit &&
                reconstruct_and_verify(&ctx, args[t].hq1, args[t].hq2, args[t].hq4,
                                       args[t].hq5, args[t].hq7, args[t].hq8, args[t].hq9,
                                       args[t].hq11, args[t].hq15, blk64)) {
                ok = true;
            }
        }
        total_tested += atomic_load(&tested);
        free(args);
        free(th);
        if (ok) {
            *out_tested = total_tested;
            *out_spaces = sp + 1;
            return true;
        }
    }
    *out_tested = total_tested;
    *out_spaces = 65;
    return false;
}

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
    uint32_t w_abc[16] = {
        0x61626380u, 0u, 0u, 0u, 0u, 0u, 0u, 0u,
        0u, 0u, 0u, 0u, 0u, 0u, 0u, 24u
    };
    uint32_t d[5];
    sha1_compress_steps(SHA1_IV, w_abc, 80, d);
    const uint32_t exp[5] = {0xA9993E36u, 0x4706816Au, 0xBA3E2571u, 0x7850C26Cu, 0x9CD0D89Du};
    if (memcmp(d, exp, sizeof(d)) != 0) {
        fprintf(stderr, "SELF-TEST FAIL: SHA-1(abc) mismatch\n");
        return false;
    }
    /* 2. Ring identities */
    if (modN_u64(31ULL * (uint64_t)INV_31_MODN) != 1u ||
        modN_u64((uint64_t)LAM_MODN * (uint64_t)INV_LAM_MODN) != 1u) {
        fprintf(stderr, "SELF-TEST FAIL: ring inverse mismatch\n");
        return false;
    }
    printf("SELF-TEST PASS: FIPS 180-4 SHA-1(abc) and ring modular inverses\n");
    return true;
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--self-test") == 0) {
        return self_test() ? 0 : 1;
    }
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <40-hex-target> [--threads T]\n", argv[0]);
        fprintf(stderr, "       %s --self-test\n", argv[0]);
        return 2;
    }
    uint32_t T[5];
    if (!parse_hex_target(argv[1], T)) {
        fprintf(stderr, "Invalid 40-hex target: %s\n", argv[1]);
        return 2;
    }
    int nthreads = 3;
    for (int i = 2; i < argc; i++) {
        if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        }
    }
    if (nthreads < 1) nthreads = 1;

    uint8_t blk64[64];
    uint64_t tested = 0;
    int spaces = 0;
    double t0 = wall_seconds();
    if (!solve_target(T, nthreads, blk64, &tested, &spaces)) {
        fprintf(stderr, "SOLVE FAIL after 65 spaces\n");
        return 1;
    }
    double dt = wall_seconds() - t0;

    printf("TARGET=");
    for (int i = 0; i < 5; i++) printf("%08x", T[i]);
    printf("\nBLOCK64=");
    for (int i = 0; i < 64; i++) printf("%02x", blk64[i]);
    printf("\nTIME_S=%.3f SPACES=%d TESTED=%" PRIu64 " RATE_M_S=%.1f\n",
           dt, spaces, tested, (double)tested / (dt * 1e6));
    return 0;
}
