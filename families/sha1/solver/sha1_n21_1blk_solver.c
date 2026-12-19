/*
 * Standalone C11 preimage solver for 21-step FIPS 180-4 SHA-1
 * Setting: 1-block standard-padded full hash (55 bytes, standard IV, arbitrary 160-bit target).
 *
 * Algebraic Method (< 1 KB RAM, zero external dependencies, expected 2^32 trials):
 *   Canonical Q-register parameterization Q[-4..21] where Q[-4..0] is fixed by FIPS 180-4 IV,
 *   Q[17..21] is fixed by (Target - IV), and
 *     W[i] = Q[i+1] - ROTL(Q[i],5) - f_i(Q[i-1], ROTL(Q[i-2],30), ROTL(Q[i-3],30)) - ROTL(Q[i-4],30) - K_i.
 *   1. Exact 55-byte padding (W[13] & 0xFF == 0x80, W[14] == 0, W[15] == 440):
 *      With Q[8]=0, Q[9]=~0, Q[10]=Q[11] (low byte of ROTL(Q[11],30) fixed so W[13]&0xFF==0x80),
 *      Q[13]=0, Q[14]=~0, solving Q[15] (from W[14]=0) and Q[16] (from W[15]=440) analytically
 *      fixes W[13..15] and W[17..20] as outer constants independent of all inner registers.
 *   2. Zero-Collapse of eq18 (W[4] == W[2]):
 *      Setting Q[5]=Q[6]=C5 with ROTL(C5,30) chosen so W[10] == ROTR(W[18],1) ^ 440 collapses
 *      eq18 identically to the purely additive equation W[4] == W[2], while also decoupling
 *      W[8] and W[9] from Q[7].
 *   3. Ideal Ring Z/(2^32 - 1)Z Lift on (Q[3], Q[4]):
 *      Setting Q[2]=Q[1] and sweeping Q[1] determines W[0], W[1], and W[3] (via eq17),
 *      yielding Q[4] = ROTL(Q[3],5) + A and Q[3] + ROTL(Q[4],5) == D - B (mod 2^32).
 *      Reducing modulo N = 2^32 - 1 gives (1 + 2^10) * Q[3] == rhs_N + nu (mod N) with
 *      gcd(1025, N) = 5 and exact 2-bit carry noise nu in {0, 1, 32, 33}. Since {0,1,32,33} mod 5
 *      are distinct, at most one nu is divisible by 5 per Q[1], lifting 5 CRT roots in O(1)
 *      with 100% coverage of all exact solutions (~1.00 exact (Q[3], Q[4]) per Q[1]).
 *   4. O(1) Peeling & Single 32-bit Check:
 *      Each exact (Q[3], Q[4]) peels Q[12] (eq16) and Q[7] (eq19) linearly in O(1),
 *      leaving only the single 32-bit eq20 check W[20] == ROTL(W[17] ^ W[12] ^ W[6] ^ W[4], 1).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread sha1_n21_1blk_solver.c -o sha1_n21_1blk_solver
 *
 * Usage:
 *   ./sha1_n21_1blk_solver --self-test [--threads T]
 *   ./sha1_n21_1blk_solver <40-hex-target> [--threads T] [--seed S]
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

/* Ring constants: N = 2^32 - 1 = 5 * 858993459, 1 + 2^10 = 1025 = 5 * 205 */
static const uint32_t MODN5 = 858993459u;
static const uint32_t INV_205_MODN5 = 4190212u; /* 205 * 4190212 == 1 (mod 858993459) */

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

static inline uint32_t mod_modn5(uint64_t x) {
    uint32_t r = modN_u64(x);
    /* r in [0, 5*MODN5 - 1]; subtract multiples of MODN5 */
    uint32_t q = (uint32_t)(((uint64_t)r * 0xCCCCCCCDULL) >> 34);
    /* Wait: q = floor(r / 5) is NOT floor(r / MODN5); use direct compare! */
    (void)q;
    if (r >= 4u * MODN5) r -= 4u * MODN5;
    else if (r >= 3u * MODN5) r -= 3u * MODN5;
    else if (r >= 2u * MODN5) r -= 2u * MODN5;
    else if (r >= MODN5) r -= MODN5;
    return r;
}

static double wall_seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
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
        uint32_t t = rotl32(a, 5u) + f + e + k + W[i];
        e = d;
        d = c;
        c = rotl32(b, 30u);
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
    uint32_t C5, Q11, Q15, Q16, Q17, Q18, Q19, Q20, Q21;
    uint32_t r30_Q0, r30_Qm1;
    uint32_t c_W0, c_W1, const17;
    uint32_t c_A, c_B, c_D;
    uint32_t c_W8, W13, c_Q12;
    uint32_t c_W5, inv_r19, c_Q7;
    uint32_t c_W6, c_W12, inv_r20_xor_W17;
} SpaceCtx;

static void space_prepare(SpaceCtx *ctx, const uint32_t T[5], uint32_t q11_hi24) {
    memcpy(ctx->T, T, sizeof(ctx->T));

    uint32_t Qm4 = rotr32(SHA1_IV[4], 30u);
    uint32_t Qm3 = rotr32(SHA1_IV[3], 30u);
    uint32_t Qm2 = rotr32(SHA1_IV[2], 30u);
    uint32_t Qm1 = SHA1_IV[1];
    uint32_t Q0  = SHA1_IV[0];

    uint32_t Q21 = T[0] - SHA1_IV[0];
    uint32_t Q20 = T[1] - SHA1_IV[1];
    uint32_t Q19 = rotr32(T[2] - SHA1_IV[2], 30u);
    uint32_t Q18 = rotr32(T[3] - SHA1_IV[3], 30u);
    uint32_t Q17 = rotr32(T[4] - SHA1_IV[4], 30u);

    uint32_t r30_q11 = (q11_hi24 << 8) | ((uint32_t)(0u - 0x80u - K0) & 0xFFu);
    uint32_t Q11 = rotr32(r30_q11, 30u);
    uint32_t Q10 = Q11;
    uint32_t Q15 = 0xFFFFFFFFu + r30_q11 + r30_q11 + K0;
    uint32_t Q16 = 440u + rotl32(Q15, 5u) + r30_q11 + K0;

    uint32_t Q[26];
    memset(Q, 0, sizeof(Q));
    Q[0] = Qm4; Q[1] = Qm3; Q[2] = Qm2; Q[3] = Qm1; Q[4] = Q0;
    Q[12] = 0u; Q[13] = 0xFFFFFFFFu; Q[14] = Q10; Q[15] = Q11;
    Q[17] = 0u; Q[18] = 0xFFFFFFFFu;
    Q[19] = Q15; Q[20] = Q16; Q[21] = Q17; Q[22] = Q18;
    Q[23] = Q19; Q[24] = Q20; Q[25] = Q21;

    uint32_t W13 = step_W_from_Q(Q, 13);
    uint32_t W17 = step_W_from_Q(Q, 17);
    uint32_t W18 = step_W_from_Q(Q, 18);
    uint32_t W19 = step_W_from_Q(Q, 19);
    uint32_t W20 = step_W_from_Q(Q, 20);

    /* Zero-collapse eq18: W[10] == rotr32(W18, 1) ^ 440 -> W[4] == W[2] */
    uint32_t want_W10 = rotr32(W18, 1u) ^ 440u;
    uint32_t r30_c5 = Q11 - rotl32(Q11, 5u) - K0 - want_W10;
    uint32_t C5 = rotr32(r30_c5, 30u);
    Q[9] = C5; Q[10] = C5;
    uint32_t W9 = step_W_from_Q(Q, 9);

    ctx->C5 = C5; ctx->Q11 = Q11; ctx->Q15 = Q15; ctx->Q16 = Q16;
    ctx->Q17 = Q17; ctx->Q18 = Q18; ctx->Q19 = Q19; ctx->Q20 = Q20; ctx->Q21 = Q21;
    ctx->r30_Q0  = rotl32(Q0, 30u);
    ctx->r30_Qm1 = rotl32(Qm1, 30u);

    uint32_t f0 = ch32(Qm1, SHA1_IV[2], SHA1_IV[3]);
    ctx->c_W0 = 0u - rotl32(Q0, 5u) - f0 - SHA1_IV[4] - K0;
    uint32_t f1 = ch32(Q0, ctx->r30_Qm1, SHA1_IV[2]);
    ctx->c_W1 = 0u - f1 - SHA1_IV[3] - K0;
    ctx->const17 = rotr32(W17, 1u) ^ W9;

    ctx->c_A = ctx->r30_Qm1 + K0;
    ctx->c_B = 0u - SHA1_IV[2] - K0;
    ctx->c_D = C5 - ctx->r30_Q0 - K0;

    ctx->c_W8 = 0xFFFFFFFFu - r30_c5 - K0;
    ctx->W13 = W13;
    uint32_t f16 = ch32(Q15, 0xFFFFFFFFu, 0u);
    ctx->c_Q12 = Q17 - rotl32(Q16, 5u) - f16 - K0;

    ctx->c_W5 = C5 - rotl32(C5, 5u) - K0;
    ctx->inv_r19 = rotr32(W19, 1u);
    uint32_t f11 = ch32(Q10, 0xFFFFFFFFu, 0u);
    ctx->c_Q7 = 0u - rotl32(Q11, 5u) - f11 - K0;

    ctx->c_W6 = 0u - rotl32(C5, 5u) - K0;
    uint32_t f12 = ch32(Q11, r30_q11, 0xFFFFFFFFu);
    ctx->c_W12 = 0u - f12 - K0;
    ctx->inv_r20_xor_W17 = rotr32(W20, 1u) ^ W17;
}

static bool reconstruct_and_verify(const SpaceCtx *ctx, uint32_t q1, uint32_t q3, uint32_t q4,
                                   uint32_t q7, uint32_t q12, uint8_t msg55[55]) {
    uint32_t Q[26];
    Q[0]  = rotr32(SHA1_IV[4], 30u);
    Q[1]  = rotr32(SHA1_IV[3], 30u);
    Q[2]  = rotr32(SHA1_IV[2], 30u);
    Q[3]  = SHA1_IV[1];
    Q[4]  = SHA1_IV[0];
    Q[5]  = q1; Q[6] = q1; Q[7] = q3; Q[8] = q4;
    Q[9]  = ctx->C5; Q[10] = ctx->C5; Q[11] = q7; Q[12] = 0u; Q[13] = 0xFFFFFFFFu;
    Q[14] = ctx->Q11; Q[15] = ctx->Q11; Q[16] = q12; Q[17] = 0u; Q[18] = 0xFFFFFFFFu;
    Q[19] = ctx->Q15; Q[20] = ctx->Q16; Q[21] = ctx->Q17; Q[22] = ctx->Q18;
    Q[23] = ctx->Q19; Q[24] = ctx->Q20; Q[25] = ctx->Q21;

    uint32_t w[16];
    for (int i = 0; i < 16; i++) w[i] = step_W_from_Q(Q, i);
    if ((w[13] & 0xFFu) != 0x80u || w[14] != 0u || w[15] != 440u) return false;

    for (int i = 0; i < 13; i++) {
        msg55[i * 4 + 0] = (uint8_t)(w[i] >> 24);
        msg55[i * 4 + 1] = (uint8_t)(w[i] >> 16);
        msg55[i * 4 + 2] = (uint8_t)(w[i] >> 8);
        msg55[i * 4 + 3] = (uint8_t)(w[i]);
    }
    msg55[52] = (uint8_t)(w[13] >> 24);
    msg55[53] = (uint8_t)(w[13] >> 16);
    msg55[54] = (uint8_t)(w[13] >> 8);

    uint32_t chk[5];
    sha1_full_hash_steps(msg55, 55, 21, chk);
    return memcmp(chk, ctx->T, sizeof(chk)) == 0;
}

typedef struct {
    const SpaceCtx *ctx;
    uint64_t lo, hi;
    atomic_int *found;
    atomic_uint_fast64_t *tested;
    uint32_t hit_q1, hit_q3, hit_q4, hit_q7, hit_q12;
    bool hit;
} WorkerArg;

static void *worker_run(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    const SpaceCtx *c = wa->ctx;

    const uint32_t r30_Q0 = c->r30_Q0;
    const uint32_t r30_Qm1 = c->r30_Qm1;
    const uint32_t c_W0 = c->c_W0;
    const uint32_t c_W1 = c->c_W1;
    const uint32_t const17 = c->const17;
    const uint32_t c_A = c->c_A;
    const uint32_t c_B = c->c_B;
    const uint32_t c_D = c->c_D;
    const uint32_t c_W8 = c->c_W8;
    const uint32_t W13 = c->W13;
    const uint32_t c_Q12 = c->c_Q12;
    const uint32_t c_W5 = c->c_W5;
    const uint32_t inv_r19 = c->inv_r19;
    const uint32_t c_Q7 = c->c_Q7;
    const uint32_t c_W6 = c->c_W6;
    const uint32_t c_W12 = c->c_W12;
    const uint32_t inv_r20_W17 = c->inv_r20_xor_W17;
    const uint32_t C5 = c->C5;

    static const uint32_t NU_BY_REM5[5] = { 0u, 0xFFFFFFFFu, 33u, 32u, 1u };

    uint64_t local_cnt = 0;
    for (uint64_t iter = wa->lo; iter < wa->hi; iter++) {
        if ((local_cnt & 0xFFFFu) == 0u && atomic_load_explicit(wa->found, memory_order_relaxed)) {
            break;
        }
        uint32_t q1 = (uint32_t)iter;
        uint32_t r5_q1 = rotl32(q1, 5u);
        uint32_t r30_q1 = rotl32(q1, 30u);

        uint32_t W0 = q1 + c_W0;
        uint32_t W1 = q1 - r5_q1 + c_W1;
        uint32_t W3 = const17 ^ W1;

        uint32_t A = W3 + ch32(q1, r30_q1, r30_Q0) + c_A;
        uint32_t B = c_B - r5_q1 - ch32(q1, r30_Q0, r30_Qm1);
        uint32_t D = c_D - r30_q1;

        uint32_t rhs32 = D - B;
        uint32_t rhsN = modN_u64((uint64_t)rhs32 + (uint64_t)(0xFFFFFFFFu - rotl32(A, 5u)));

        /* Fast rhsN % 5 via magic multiply */
        uint32_t q5 = (uint32_t)(((uint64_t)rhsN * 0xCCCCCCCDULL) >> 34);
        uint32_t rem5 = rhsN - q5 * 5u;
        uint32_t nu = NU_BY_REM5[rem5];
        local_cnt++;
        if (nu == 0xFFFFFFFFu) continue;

        uint32_t v = modN_u64((uint64_t)rhsN + (uint64_t)nu);
        uint32_t v_div5 = (uint32_t)(((uint64_t)v * 0xCCCCCCCDULL) >> 34);
        uint32_t u0 = mod_modn5((uint64_t)v_div5 * (uint64_t)INV_205_MODN5);

        uint32_t w13_xor_w0 = W13 ^ W0;
        uint32_t inv19_xor_w3 = inv_r19 ^ W3;

        uint32_t q3 = u0;
        for (int r = 0; r < 5; r++, q3 += MODN5) {
            uint32_t q4 = rotl32(q3, 5u) + A;
            if (q3 + rotl32(q4, 5u) != rhs32) continue;

            uint32_t W2 = q3 + B; /* == W4 identically */
            uint32_t r30_q4 = rotl32(q4, 30u);
            uint32_t W8 = c_W8 - r30_q4;
            uint32_t W16 = rotl32(w13_xor_w0 ^ W8 ^ W2, 1u);
            uint32_t q12 = rotr32(c_Q12 - W16, 30u);

            uint32_t r30_q3 = rotl32(q3, 30u);
            uint32_t W5 = c_W5 - ch32(q4, r30_q3, r30_q1) - r30_q1;
            uint32_t W11 = inv19_xor_w3 ^ W16 ^ W5;
            uint32_t q7 = rotr32(q12 + c_Q7 - W11, 30u);

            uint32_t W6 = q7 + c_W6 - ch32(C5, r30_q4, r30_q3) - r30_q1;
            uint32_t W12 = c_W12 - rotl32(q12, 5u);

            if (__builtin_expect((W12 ^ W6 ^ W2) == inv_r20_W17, 0)) {
                int expected = 0;
                if (atomic_compare_exchange_strong(wa->found, &expected, 1)) {
                    wa->hit_q1 = q1;
                    wa->hit_q3 = q3;
                    wa->hit_q4 = q4;
                    wa->hit_q7 = q7;
                    wa->hit_q12 = q12;
                    wa->hit = true;
                }
                atomic_fetch_add_explicit(wa->tested, local_cnt, memory_order_relaxed);
                return NULL;
            }
        }
    }
    atomic_fetch_add_explicit(wa->tested, local_cnt, memory_order_relaxed);
    return NULL;
}

static bool solve_target(const uint32_t T[5], int nthreads, uint64_t seed,
                         uint8_t msg55[55], uint64_t *out_tested, int *out_spaces) {
    if (nthreads < 1) nthreads = 1;
    uint64_t rng = seed ^ ((uint64_t)T[0] << 32) ^ T[1] ^ 0x2026121900001021ULL;
    uint64_t total_tested = 0;

    for (int sp = 0; sp < 64; sp++) {
        uint32_t q11_hi24 = (uint32_t)(splitmix64(&rng) & 0xFFFFFFu);
        SpaceCtx ctx;
        memset(&ctx, 0, sizeof(ctx));
        space_prepare(&ctx, T, q11_hi24);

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
                reconstruct_and_verify(&ctx, args[t].hit_q1, args[t].hit_q3,
                                       args[t].hit_q4, args[t].hit_q7, args[t].hit_q12, msg55)) {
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
    *out_spaces = 64;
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
    uint32_t d[5];
    sha1_full_hash_steps((const uint8_t *)"abc", 3, 80, d);
    const uint32_t exp[5] = {0xA9993E36u, 0x4706816Au, 0xBA3E2571u, 0x7850C26Cu, 0x9CD0D89Du};
    if (memcmp(d, exp, sizeof(d)) != 0) {
        fprintf(stderr, "SELF-TEST FAIL: SHA-1(abc) mismatch\n");
        return false;
    }
    /* 2. Ring modular inverse identity */
    if (((uint64_t)205ULL * (uint64_t)INV_205_MODN5) % (uint64_t)MODN5 != 1ULL) {
        fprintf(stderr, "SELF-TEST FAIL: ring inverse mismatch\n");
        return false;
    }
    /* 3. Verify 1-block N=21 algebra (padding + eq16..eq19 hold identically) */
    uint32_t T[5] = {0x12345678u, 0x9ABCDEF0u, 0x11223344u, 0x55667788u, 0xAABBCCDDu};
    SpaceCtx c;
    memset(&c, 0, sizeof(c));
    space_prepare(&c, T, 0x424242u);
    static const uint32_t NU_BY_REM5[5] = { 0u, 0xFFFFFFFFu, 33u, 32u, 1u };
    int checked = 0;
    for (uint32_t q1 = 0; q1 < 100u; q1++) {
        uint32_t r5_q1 = rotl32(q1, 5u), r30_q1 = rotl32(q1, 30u);
        uint32_t W0 = q1 + c.c_W0;
        uint32_t W1 = q1 - r5_q1 + c.c_W1;
        uint32_t W3 = c.const17 ^ W1;
        uint32_t A = W3 + ch32(q1, r30_q1, c.r30_Q0) + c.c_A;
        uint32_t B = c.c_B - r5_q1 - ch32(q1, c.r30_Q0, c.r30_Qm1);
        uint32_t D = c.c_D - r30_q1;
        uint32_t rhs32 = D - B;
        uint32_t rhsN = modN_u64((uint64_t)rhs32 + (uint64_t)(0xFFFFFFFFu - rotl32(A, 5u)));
        uint32_t nu = NU_BY_REM5[rhsN % 5u];
        if (nu == 0xFFFFFFFFu) continue;
        uint32_t v = modN_u64((uint64_t)rhsN + (uint64_t)nu);
        uint32_t u0 = mod_modn5((uint64_t)(v / 5u) * (uint64_t)INV_205_MODN5);
        for (int r = 0; r < 5; r++) {
            uint32_t q3 = u0 + (uint32_t)r * MODN5;
            uint32_t q4 = rotl32(q3, 5u) + A;
            if (q3 + rotl32(q4, 5u) != rhs32) continue;
            uint32_t W2 = q3 + B;
            uint32_t W8 = c.c_W8 - rotl32(q4, 30u);
            uint32_t W16 = rotl32(c.W13 ^ W0 ^ W8 ^ W2, 1u);
            uint32_t q12 = rotr32(c.c_Q12 - W16, 30u);
            uint32_t W5 = c.c_W5 - ch32(q4, rotl32(q3, 30u), r30_q1) - r30_q1;
            uint32_t W11 = c.inv_r19 ^ W3 ^ W16 ^ W5;
            uint32_t q7 = rotr32(q12 + c.c_Q7 - W11, 30u);
            uint32_t Q[26] = {
                rotr32(SHA1_IV[4], 30u), rotr32(SHA1_IV[3], 30u), rotr32(SHA1_IV[2], 30u), SHA1_IV[1], SHA1_IV[0],
                q1, q1, q3, q4, c.C5, c.C5, q7, 0u, 0xFFFFFFFFu, c.Q11, c.Q11, q12, 0u, 0xFFFFFFFFu,
                c.Q15, c.Q16, c.Q17, c.Q18, c.Q19, c.Q20, c.Q21
            };
            uint32_t ws[21];
            for (int i = 0; i < 21; i++) ws[i] = step_W_from_Q(Q, i);
            if ((ws[13] & 0xFFu) != 0x80u || ws[14] != 0u || ws[15] != 440u ||
                ws[16] != rotl32(ws[13] ^ ws[8] ^ ws[2] ^ ws[0], 1u) ||
                ws[17] != rotl32(ws[14] ^ ws[9] ^ ws[3] ^ ws[1], 1u) ||
                ws[18] != rotl32(ws[15] ^ ws[10] ^ ws[4] ^ ws[2], 1u) ||
                ws[19] != rotl32(ws[16] ^ ws[11] ^ ws[5] ^ ws[3], 1u)) {
                fprintf(stderr, "SELF-TEST FAIL: 1-block N=21 algebra mismatch\n");
                return false;
            }
            checked++;
        }
    }
    if (checked < 50) {
        fprintf(stderr, "SELF-TEST FAIL: too few lifted roots (%d)\n", checked);
        return false;
    }
    printf("SELF-TEST PASS: FIPS 180-4 SHA-1(abc), ring inverse, 1-block N=21 algebra (%d exact lifts)\n", checked);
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
    int nthreads = 3;
    uint64_t seed = 0x2026121900001021ULL;
    for (int i = 2; i < argc; i++) {
        if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 0);
        }
    }
    if (nthreads < 1) nthreads = 1;

    uint8_t msg55[55];
    uint64_t tested = 0;
    int spaces = 0;
    double t0 = wall_seconds();
    if (!solve_target(T, nthreads, seed, msg55, &tested, &spaces)) {
        fprintf(stderr, "SOLVE FAIL after 64 spaces\n");
        return 1;
    }
    double dt = wall_seconds() - t0;

    uint32_t chk[5];
    sha1_full_hash_steps(msg55, 55, 21, chk);
    if (memcmp(chk, T, sizeof(chk)) != 0) {
        fprintf(stderr, "INTERNAL VERIFY ERROR!\n");
        return 1;
    }

    printf("TARGET=");
    for (int i = 0; i < 5; i++) printf("%08x", T[i]);
    printf("\nMSG55=");
    for (int i = 0; i < 55; i++) printf("%02x", msg55[i]);
    printf("\nTIME_S=%.3f SPACES=%d TESTED=%" PRIu64 " RATE_M_S=%.1f\n",
           dt, spaces, tested, (double)tested / (dt * 1e6));
    return 0;
}
