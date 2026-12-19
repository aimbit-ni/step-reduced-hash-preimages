/*
 * Standalone CPU Preimage Solver for 23-Step HAS-160 (TTAS.KO-12.0011/R1)
 * Setting: 2-Block Standard-Padded Full Hash (119 bytes, standard IV, arbitrary 160-bit target).
 *
 * Algebraic Method (< 1 KB RAM, zero external dependencies, two CPU-seconds phases):
 *   Phase 1 (Block 2, FreeCV -> Target, exact 119-byte little-endian Merkle-Damgard padding):
 *     Canonical Q-register parameterization with Round-1 bindings:
 *       Q4 = Q5 = Q13 = Q14 = 0xFFFFFFFF, Q7 = Q12 = Q16 = 0, Q17 = 0x7FFFFFFF, Q1 = Q0.
 *     1. Exact 119-byte padding (X13 = 0x80000000, X14 = 952, X15 = 0):
 *        Step 18 fixes Q18 (and Q[-2] = T[1] - ROTL(Q18,17)), Step 19 fixes Q19 (and
 *        Q[-1] = T[0] - ROTL(Q19,17)) whenever bit 31 of ROTL(Q15,10) is 0 (50% density),
 *        and Step 17 yields X13 = 0x7FFFFFFF - (~0) = 0x80000000 identically.
 *     2. Double Zero-Collapse (X4 = 0, X1 = 952 -> X22 == X11, and X5 == X6 -> X17 == X7):
 *        For outer (Q20, Q21) and swept Q3, Step 21 -> X3 -> Q0(=Q1), setting X4 = 0 fixes
 *        Q6 linearly, and equating Step 2 (X1 = 952) with Step 7 == Step 22 (X5 = X6) yields
 *        Q2 - ROTL(Q2,10) == rhs (mod 2^32), solved exactly in O(1) via Z/(2^32 - 1)Z
 *        (gcd(2^10 - 1, 2^32 - 1) = 3, borrow in {0, 1}), fixing Q22, X6, Q8, X16, X18, X19.
 *     3. Ideal Ring Z/(2^32 - 1)Z Lift on (Q9, Q10, Q15):
 *        Eliminating (Q9, Q15) across X17 == X7 and X22 == X11 yields
 *        (2^20 - 2^10) * Q10 == c20 - ROTL(c17,10) + k1*2^10 - k2 (mod 2^32 - 1),
 *        lifting Q10 via CRT (gcd = 3) for dominant carry-noise pairs (k1,k2) in {(1,1),(1,2),(0,1),(2,2)},
 *        peeling Q9 (Step 10), Q15 (Step 15, verifying bit 31 of tQ15 == 0), and Q11 (Step 16),
 *        leaving only the single 32-bit check X8 ^ X9 ^ X10 ^ X11 == X18.
 *
 *   Phase 2 (Block 1, HAS160_IV -> CV1, unpadded 64 bytes):
 *     With Q4 = Q5 = Q7 = Q13 = Q16 = Q17 = 0xFFFFFFFF, Q8 = Q12 = 0, Q1 = Q0,
 *     zero-collapse X4 ^ X5 ^ X6 == 0 (X17 == X7), and 3x3 ring-mod-(2^32 - 1) lift on
 *     (Q9, Q10, Q14) (lambda = 1 + 2^19 + 2^22 + 2^31, gcd = 3, nu = 4097, c16 < 0x04000000),
 *     sweeping Q15 peels Q11 (X19) and checks only X8 ^ X9 ^ X10 ^ X11 == X18.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread has160_n23_2blk_solver.c -o has160_n23_2blk_solver
 *
 * Usage:
 *   ./has160_n23_2blk_solver --self-test [--threads T]
 *   ./has160_n23_2blk_solver <40-hex-target> [--threads T] [--seed S]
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

static const uint32_t HAS160_IV[5] = {
    0x67452301u, 0xEFCDAB89u, 0x98BADCFEu, 0x10325476u, 0xC3D2E1F0u
};

static const unsigned S1[20] = {
    5, 11, 7, 15, 6, 13, 8, 14, 7, 12, 9, 11, 8, 15, 6, 12, 9, 14, 5, 13
};

static const unsigned S2[4] = { 10, 17, 25, 30 };

static const uint32_t RK[4] = {
    0x00000000u, 0x5A827999u, 0x6ED9EBA1u, 0x8F1BBCDCu
};

static const unsigned MSG_IDX[80] = {
    18, 0, 1, 2, 3, 19, 4, 5, 6, 7, 16, 8, 9, 10, 11, 17, 12, 13, 14, 15,
    22, 3, 6, 9, 12, 23, 15, 2, 5, 8, 20, 11, 14, 1, 4, 21, 7, 10, 13, 0,
    26, 12, 5, 14, 7, 27, 0, 9, 2, 11, 24, 4, 13, 6, 15, 25, 8, 1, 10, 3,
    30, 7, 2, 13, 8, 31, 3, 14, 9, 4, 28, 15, 10, 5, 0, 29, 11, 6, 1, 12
};

/* Ring constants modulo N = 2^32 - 1 = 3 * 1431655765 */
static const uint32_t MODN3 = 1431655765u;
static const uint32_t INV_341_MODN3 = 1427457361u;  /* 341 * 1427457361 == 1 (mod MODN3) */
static const uint32_t INV_LAM3 = 1296139193u;       /* 717400747 * 1296139193 == 1 (mod MODN3) */

static inline uint32_t rotl32(uint32_t x, unsigned n) {
    return (x << n) | (x >> (32u - n));
}

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}

static inline uint32_t if32(uint32_t b, uint32_t c, uint32_t d) {
    return d ^ (b & (c ^ d));
}

static inline uint32_t modN_u64(uint64_t x) {
    uint64_t s = (x & 0xFFFFFFFFULL) + (x >> 32);
    s = (s & 0xFFFFFFFFULL) + (s >> 32);
    return (s == 0xFFFFFFFFULL) ? 0u : (uint32_t)s;
}

static inline uint32_t mod_modn3(uint64_t x) {
    uint32_t r = modN_u64(x);
    if (r >= 2u * MODN3) r -= 2u * MODN3;
    else if (r >= MODN3) r -= MODN3;
    return r;
}

static double wall_seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static inline uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static void has160_compress_steps(const uint32_t cv[5], const uint8_t blk[64], int steps, uint32_t out[5]) {
    uint32_t X[32];
    for (int i = 0; i < 16; i++) {
        X[i] = ((uint32_t)blk[4 * i]) |
               ((uint32_t)blk[4 * i + 1] << 8) |
               ((uint32_t)blk[4 * i + 2] << 16) |
               ((uint32_t)blk[4 * i + 3] << 24);
    }
    X[16] = X[0] ^ X[1] ^ X[2] ^ X[3];
    X[17] = X[4] ^ X[5] ^ X[6] ^ X[7];
    X[18] = X[8] ^ X[9] ^ X[10] ^ X[11];
    X[19] = X[12] ^ X[13] ^ X[14] ^ X[15];
    X[20] = X[3] ^ X[6] ^ X[9] ^ X[12];
    X[21] = X[2] ^ X[5] ^ X[8] ^ X[15];
    X[22] = X[1] ^ X[4] ^ X[11] ^ X[14];
    X[23] = X[0] ^ X[7] ^ X[10] ^ X[13];
    X[24] = X[5] ^ X[7] ^ X[12] ^ X[14];
    X[25] = X[0] ^ X[2] ^ X[9] ^ X[11];
    X[26] = X[4] ^ X[6] ^ X[13] ^ X[15];
    X[27] = X[1] ^ X[3] ^ X[8] ^ X[10];
    X[28] = X[2] ^ X[7] ^ X[8] ^ X[13];
    X[29] = X[3] ^ X[4] ^ X[9] ^ X[14];
    X[30] = X[0] ^ X[5] ^ X[10] ^ X[15];
    X[31] = X[1] ^ X[6] ^ X[11] ^ X[12];

    uint32_t st[5];
    for (int i = 0; i < 5; i++) st[i] = cv[i];
    for (int t = 0; t < steps; t++) {
        unsigned off = (unsigned)((100 - t) % 5);
        unsigned ia = off, ib = (off + 1u) % 5u, ic = (off + 2u) % 5u,
                 id = (off + 3u) % 5u, ie = (off + 4u) % 5u;
        uint32_t a = st[ia], b = st[ib], c = st[ic], d = st[id], e = st[ie];
        unsigned rnd = (unsigned)(t / 20);
        uint32_t f;
        if (rnd == 0u) f = if32(b, c, d);
        else if (rnd == 2u) f = c ^ (b | (~d));
        else f = b ^ c ^ d;
        st[ie] = e + rotl32(a, S1[t % 20]) + f + X[MSG_IDX[t]] + RK[rnd];
        st[ib] = rotl32(b, S2[rnd]);
    }
    for (int i = 0; i < 5; i++) out[i] = cv[i] + st[i];
}

static void has160_full_hash_steps(const uint8_t *msg, size_t len, int steps, uint32_t out[5]) {
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, len);
    buf[len] = 0x80u;
    size_t nblocks = (len + 9 <= 64) ? 1 : 2;
    uint64_t bitlen = (uint64_t)len * 8u;
    size_t total = nblocks * 64;
    for (int i = 0; i < 8; i++) {
        buf[total - 8 + i] = (uint8_t)(bitlen >> (8 * i));
    }
    uint32_t cv[5];
    memcpy(cv, HAS160_IV, sizeof(cv));
    for (size_t b = 0; b < nblocks; b++) {
        uint32_t nxt[5];
        has160_compress_steps(cv, buf + b * 64, steps, nxt);
        memcpy(cv, nxt, sizeof(cv));
    }
    memcpy(out, cv, sizeof(cv));
}

/* ============================================================================
 * Phase 1: Block 2 (FreeCV -> Target, exact 119-byte little-endian padding)
 * ============================================================================ */

typedef struct {
    uint32_t T[5];
    uint32_t Qm1, Qm2, tQm1, tQm2, tQm4, tQm5;
    uint32_t Q18, Q19, Q20, Q21;
    uint32_t X3, c20, K_22;
    uint32_t c_tQ0, c_KA, c_X18_sub;
} B2Ctx;

static void b2_prepare(B2Ctx *c, const uint32_t T[5], uint32_t Q20, uint32_t Q21) {
    memcpy(c->T, T, sizeof(c->T));
    const uint32_t Q17 = 0x7FFFFFFFu;
    const uint32_t tQ17 = rotl32(Q17, 10u);

    uint32_t Q18 = 0xFFFFFFFFu + rotl32(Q17, 5u) + 0xFFFFFFFFu + 952u;
    uint32_t tQ18 = rotl32(Q18, 17u);
    uint32_t Qm2 = T[1] - tQ18;
    uint32_t tQm2 = rotl32(Qm2, 10u);

    uint32_t Q19 = 0xFFFFFFFFu + rotl32(Q18, 13u);
    uint32_t tQ19 = rotl32(Q19, 17u);
    uint32_t Qm1 = T[0] - tQ19;
    uint32_t tQm1 = rotl32(Qm1, 10u);

    uint32_t tQ20 = rotl32(Q20, 17u);
    uint32_t tQm5 = T[4] - tQ20;
    uint32_t tQm4 = T[3] - Q21;

    uint32_t X3  = Q21 - rotl32(Q20, S1[1]) - (Q19 ^ tQ18 ^ tQ17) - RK[1];
    uint32_t c20 = Q20 - rotl32(Q19, S1[0]) - (Q18 ^ tQ17) - RK[1];
    uint32_t K_22 = 0u - tQ17 - rotl32(Q21, S1[2]) - (Q20 ^ tQ19 ^ tQ18) - RK[1];

    c->Qm1 = Qm1; c->Qm2 = Qm2; c->tQm1 = tQm1; c->tQm2 = tQm2;
    c->tQm4 = tQm4; c->tQm5 = tQm5;
    c->Q18 = Q18; c->Q19 = Q19; c->Q20 = Q20; c->Q21 = Q21;
    c->X3 = X3; c->c20 = c20; c->K_22 = K_22;
    c->c_tQ0 = 0xFFFFFFFFu - tQm1 - X3;
    c->c_KA  = 952u + T[2];
    c->c_X18_sub = tQm5 + rotl32(Qm1, S1[0]);
}

static bool b2_reconstruct_and_verify(const B2Ctx *c, uint32_t q3, uint32_t Q2, uint32_t Q10,
                                      uint32_t out_cv1[5], uint8_t out_blk1[64]) {
    uint32_t tQ3 = rotl32(q3, 10u);
    uint32_t tQ0 = c->c_tQ0 - rotl32(q3, S1[4]);
    uint32_t Q0 = rotr32(tQ0, 10u);
    uint32_t Q6 = tQ0 + 0xFFFFFFFFu + tQ3;
    uint32_t tQ6 = rotl32(Q6, 10u);

    uint32_t K_A = c->c_KA + rotl32(Q0, S1[2]) + if32(Q0, c->tQm1, c->tQm2);
    uint32_t Q22 = K_A - Q2;
    uint32_t tQm3 = c->T[2] - Q22;
    uint32_t tQ2 = rotl32(Q2, 10u);
    uint32_t X6 = Q22 + c->K_22;
    uint32_t X5 = 0u - tQ2 - rotl32(Q6, S1[7]) - 0xFFFFFFFFu;
    if (X5 != X6) return false;

    uint32_t Q8 = tQ3 + 0xFFFFFFFFu + X6;
    uint32_t tQ8 = rotl32(Q8, 10u);

    uint32_t X18 = Q0 - c->c_X18_sub - if32(c->Qm2, tQm3, c->tQm4);
    uint32_t X0  = Q0 - c->tQm4 - rotl32(Q0, S1[1]) - if32(c->Qm1, c->tQm2, tQm3);
    uint32_t X1  = 952u;
    uint32_t X2  = q3 - c->tQm2 - rotl32(Q2, S1[3]) - if32(Q0, tQ0, c->tQm1);
    uint32_t X19 = 0xFFFFFFFFu - tQ0 - 0xFFFFFFFFu - if32(q3, tQ2, tQ0);
    uint32_t X16 = X0 ^ X1 ^ X2 ^ c->X3;

    uint32_t c16 = 0xFFFFFFFFu + ((~Q8) & tQ6) + X16;
    uint32_t c17 = 1u - rotl32(Q8, S1[9]);

    uint32_t tQ10 = rotl32(Q10, 10u);
    uint32_t Q9 = rotr32(Q10 - c16, 9u);
    uint32_t tQ9 = rotl32(Q9, 10u);
    uint32_t Q15 = Q9 + tQ10 + c17;
    uint32_t tQ15 = rotl32(Q15, 10u);
    if (tQ9 + tQ10 + c->c20 != tQ15) return false;
    if ((tQ15 & 0x80000000u) != 0u) return false;

    uint32_t X13 = 0x80000000u;
    uint32_t X12 = X19 ^ X13 ^ 952u;
    uint32_t tQ11 = 0u - rotl32(Q15, S1[16]) - 0xFFFFFFFFu - X12;
    uint32_t Q11 = rotr32(tQ11, 10u);

    uint32_t X7  = Q9 - 0xFFFFFFFFu - rotl32(Q8, S1[9]) - 0xFFFFFFFFu;
    uint32_t X8  = Q11 - tQ6 - rotl32(Q10, S1[11]) - (Q9 & tQ8);
    uint32_t X9  = 0u - rotl32(Q11, S1[12]) - if32(Q10, tQ9, tQ8);
    uint32_t X10 = 0xFFFFFFFFu - tQ8 - if32(Q11, tQ10, tQ9);
    uint32_t X11 = 0u - tQ9 - tQ10;
    if ((X8 ^ X9 ^ X10 ^ X11) != X18) return false;

    uint32_t words[16] = {
        X0, X1, X2, c->X3, 0u, X5, X6, X7,
        X8, X9, X10, X11, X12, X13, 952u, 0u
    };
    for (int i = 0; i < 16; i++) {
        out_blk1[4 * i + 0] = (uint8_t)(words[i] & 0xFFu);
        out_blk1[4 * i + 1] = (uint8_t)((words[i] >> 8) & 0xFFu);
        out_blk1[4 * i + 2] = (uint8_t)((words[i] >> 16) & 0xFFu);
        out_blk1[4 * i + 3] = (uint8_t)((words[i] >> 24) & 0xFFu);
    }
    uint32_t cv1[5] = { c->Qm1, c->Qm2, tQm3, c->tQm4, c->tQm5 };
    uint32_t chk[5];
    has160_compress_steps(cv1, out_blk1, 23, chk);
    if (memcmp(chk, c->T, sizeof(chk)) != 0) return false;
    memcpy(out_cv1, cv1, sizeof(cv1));
    return true;
}

typedef struct {
    const B2Ctx *ctx;
    uint64_t lo, hi;
    atomic_int *found;
    atomic_uint_fast64_t *tested;
    uint32_t hit_q3, hit_q2, hit_q10;
    bool hit;
} B2WorkerArg;

static void *b2_worker(void *arg) {
    B2WorkerArg *wa = (B2WorkerArg *)arg;
    const B2Ctx *c = wa->ctx;

    const uint32_t T2 = c->T[2];
    const uint32_t Qm1 = c->Qm1, Qm2 = c->Qm2;
    const uint32_t tQm1 = c->tQm1, tQm2 = c->tQm2, tQm4 = c->tQm4;
    const uint32_t X3 = c->X3, c20 = c->c20, K_22 = c->K_22;
    const uint32_t c_tQ0 = c->c_tQ0, c_KA = c->c_KA, c_X18_sub = c->c_X18_sub;
    const uint32_t x1_xor_x3 = 952u ^ X3;

    uint64_t local_cnt = 0;
    for (uint64_t iter = wa->lo; iter < wa->hi; iter++) {
        if ((local_cnt & 0xFFFFu) == 0u && atomic_load_explicit(wa->found, memory_order_relaxed)) {
            break;
        }
        uint32_t q3 = (uint32_t)iter;
        local_cnt++;

        uint32_t tQ3 = rotl32(q3, 10u);
        uint32_t tQ0 = c_tQ0 - rotl32(q3, 6u);
        uint32_t Q0 = rotr32(tQ0, 10u);
        uint32_t Q6 = tQ0 + 0xFFFFFFFFu + tQ3;
        uint32_t tQ6 = rotl32(Q6, 10u);

        uint32_t K_A = c_KA + rotl32(Q0, 7u) + if32(Q0, tQm1, tQm2);
        uint32_t K_7 = 1u - rotl32(Q6, 14u);
        uint32_t rhs_q2 = K_A + K_22 - K_7;

        /* Solve Q2 - ROTL(Q2, 10) == rhs_q2 (mod 2^32) via borrow in {0, 1} */
        uint32_t neg_rhs = (rhs_q2 == 0u) ? 0u : (0xFFFFFFFFu - rhs_q2);
        uint32_t q_neg = (uint32_t)(((uint64_t)neg_rhs * 0xAAAAAAABULL) >> 33);
        uint32_t rem3 = neg_rhs - q_neg * 3u;
        uint32_t val_q2;
        if (rem3 == 0u) {
            val_q2 = neg_rhs; /* borrow = 0 */
        } else if (rem3 == 2u) {
            val_q2 = modN_u64((uint64_t)neg_rhs + 1ULL); /* borrow = 1 */
        } else {
            continue; /* rem3 == 1: neither borrow=0 nor borrow=1 divisible by 3 */
        }
        uint32_t q_v = (uint32_t)(((uint64_t)val_q2 * 0xAAAAAAABULL) >> 33);
        uint32_t u0_q2 = mod_modn3((uint64_t)q_v * (uint64_t)INV_341_MODN3);

        uint32_t Q2 = u0_q2;
        for (int rq2 = 0; rq2 < 3; rq2++, Q2 += MODN3) {
            uint32_t tQ2 = rotl32(Q2, 10u);
            if (Q2 - tQ2 != rhs_q2) continue;

            uint32_t Q22 = K_A - Q2;
            uint32_t tQm3 = T2 - Q22;
            uint32_t X6 = Q22 + K_22;
            uint32_t Q8 = tQ3 + 0xFFFFFFFFu + X6;
            uint32_t tQ8 = rotl32(Q8, 10u);

            uint32_t X18 = Q0 - c_X18_sub - if32(Qm2, tQm3, tQm4);
            uint32_t X0  = Q0 - tQm4 - rotl32(Q0, 11u) - if32(Qm1, tQm2, tQm3);
            uint32_t X2  = q3 - tQm2 - rotl32(Q2, 15u) - if32(Q0, tQ0, tQm1);
            uint32_t X19 = 0u - tQ0 - if32(q3, tQ2, tQ0);
            uint32_t X16 = X0 ^ X2 ^ x1_xor_x3;

            uint32_t c16 = 0xFFFFFFFFu + ((~Q8) & tQ6) + X16;
            uint32_t c17 = 1u - rotl32(Q8, 12u);

            /* (2^20 - 2^10) * Q10 == c20 - ROTL(c17, 10) + k1*2^10 - k2 (mod N)
             * Top 2 carry-noise offsets cover ~67% of all exact solutions:
             *   base_rhs % 3 == 0 -> (k1,k2) = (1,1) (+1023) [38.6%] and (2,2) (+2046) [12.7%]
             *   base_rhs % 3 == 1 -> (k1,k2) = (1,2) (+1022) [28.0%] and (0,1) (-1)    [15.6%]
             * Test the single dominant pair per residue (0->(1,1), 1->(1,2)) for maximum throughput! */
            uint32_t r10_c17 = rotl32(c17, 10u);
            uint32_t base_rhs = modN_u64((uint64_t)c20 + (uint64_t)(0xFFFFFFFFu - r10_c17));
            uint32_t qb = (uint32_t)(((uint64_t)base_rhs * 0xAAAAAAABULL) >> 33);
            uint32_t rb = base_rhs - qb * 3u;
            if (rb == 2u) continue;

            uint32_t offs[2];
            if (rb == 0u) { offs[0] = 1023u; offs[1] = 2046u; }
            else          { offs[0] = 1022u; offs[1] = 0xFFFFFFFEu; /* -1 mod N */ }

            uint32_t X12 = X19 ^ 0x800003B8u; /* 0x80000000 ^ 952 */

            for (int oi = 0; oi < 2; oi++) {
                uint32_t val = modN_u64((uint64_t)base_rhs + (uint64_t)offs[oi]);
                /* Divide by 2^10 mod N (just rotr32(val, 10)!) */
                uint32_t val2 = rotr32(val, 10u);
                if (val2 == 0xFFFFFFFFu) val2 = 0u;
                uint32_t v3 = (uint32_t)(((uint64_t)val2 * 0xAAAAAAABULL) >> 33);
                uint32_t u0 = mod_modn3((uint64_t)v3 * (uint64_t)INV_341_MODN3);

                uint32_t Q10 = u0;
                for (int r = 0; r < 3; r++, Q10 += MODN3) {
                    uint32_t tQ10 = rotl32(Q10, 10u);
                    uint32_t Q9 = rotr32(Q10 - c16, 9u);
                    uint32_t tQ9 = rotl32(Q9, 10u);
                    uint32_t Q15 = Q9 + tQ10 + c17;
                    uint32_t tQ15 = rotl32(Q15, 10u);
                    if (tQ9 + tQ10 + c20 != tQ15) continue;
                    if ((tQ15 & 0x80000000u) != 0u) continue;

                    uint32_t tQ11 = 1u - rotl32(Q15, 9u) - X12;
                    uint32_t Q11 = rotr32(tQ11, 10u);

                    uint32_t X8  = Q11 - tQ6 - rotl32(Q10, 11u) - (Q9 & tQ8);
                    uint32_t X9  = 0u - rotl32(Q11, 8u) - if32(Q10, tQ9, tQ8);
                    uint32_t X10 = 0xFFFFFFFFu - tQ8 - if32(Q11, tQ10, tQ9);
                    uint32_t X11 = 0u - tQ9 - tQ10;
                    if (__builtin_expect((X8 ^ X9 ^ X10 ^ X11) == X18, 0)) {
                        int expected = 0;
                        if (atomic_compare_exchange_strong(wa->found, &expected, 1)) {
                            wa->hit_q3 = q3;
                            wa->hit_q2 = Q2;
                            wa->hit_q10 = Q10;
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

static bool solve_block2(const uint32_t T[5], int nthreads, uint64_t *rng,
                         uint32_t out_cv1[5], uint8_t out_blk1[64],
                         uint64_t *out_tested, int *out_spaces) {
    uint64_t total_tested = 0;
    for (int sp = 0; sp < 64; sp++) {
        uint32_t Q20 = (uint32_t)splitmix64(rng);
        uint32_t Q21 = (uint32_t)splitmix64(rng);
        B2Ctx ctx;
        memset(&ctx, 0, sizeof(ctx));
        b2_prepare(&ctx, T, Q20, Q21);

        atomic_int found = 0;
        atomic_uint_fast64_t tested = 0;
        B2WorkerArg *args = calloc((size_t)nthreads, sizeof(B2WorkerArg));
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
            pthread_create(&th[t], NULL, b2_worker, &args[t]);
        }
        bool ok = false;
        for (int t = 0; t < nthreads; t++) {
            pthread_join(th[t], NULL);
            if (args[t].hit &&
                b2_reconstruct_and_verify(&ctx, args[t].hit_q3, args[t].hit_q2, args[t].hit_q10,
                                          out_cv1, out_blk1)) {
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

/* ============================================================================
 * Phase 2: Block 1 (HAS160_IV -> CV1, unpadded 64 bytes)
 * ============================================================================ */

typedef struct {
    uint32_t target[5];
    uint32_t Q0, Q2, Q3, Q6, tQ6;
    uint32_t X0, X1, X2, X3, X4, X5, X6, X16, X18, X19;
    uint32_t c16, c14, c20, c15, cx7;
    uint32_t c_x1_x4;
    uint32_t c_ring_4097;
} B1Ctx;

static void b1_prepare(B1Ctx *ctx, const uint32_t target[5], uint32_t q6) {
    for (int i = 0; i < 5; i++) ctx->target[i] = target[i];

    const uint32_t qm1  = HAS160_IV[0];
    const uint32_t qm2  = HAS160_IV[1];
    const uint32_t tqm5 = HAS160_IV[4];
    const uint32_t tqm4 = HAS160_IV[3];
    const uint32_t tqm3 = HAS160_IV[2];
    const uint32_t tqm2 = rotl32(qm2, 10u);
    const uint32_t tqm1 = rotl32(qm1, 10u);

    uint32_t st_end[5];
    for (int i = 0; i < 5; i++) st_end[i] = target[i] - HAS160_IV[i];

    uint32_t tQ19 = st_end[0], Q19 = rotr32(tQ19, 17u);
    uint32_t tQ18 = st_end[1], Q18 = rotr32(tQ18, 17u);
    uint32_t Q22  = st_end[2];
    uint32_t Q21  = st_end[3];
    uint32_t tQ20 = st_end[4], Q20 = rotr32(tQ20, 17u);

    uint32_t X6 = Q22 - 0xFFFFFFFFu - rotl32(Q21, S1[2]) - (Q20 ^ tQ19 ^ tQ18) - RK[1];
    uint32_t tQ3 = 0u - 0xFFFFFFFFu - 0xFFFFFFFFu - X6;
    uint32_t Q3 = rotr32(tQ3, 10u);

    uint32_t X3 = Q21 - 0xFFFFFFFFu - rotl32(Q20, S1[1]) - (Q19 ^ tQ18 ^ 0xFFFFFFFFu) - RK[1];
    uint32_t tQ0 = 0xFFFFFFFFu - tqm1 - rotl32(Q3, S1[4]) - X3;
    uint32_t Q0 = rotr32(tQ0, 10u);

    uint32_t tQ6 = rotl32(q6, 10u);
    uint32_t X4 = q6 - tQ0 - 0xFFFFFFFFu - tQ3;
    uint32_t X5 = X4 ^ X6;
    uint32_t tQ2 = (0u - X5) - rotl32(q6, S1[7]);
    uint32_t Q2 = rotr32(tQ2, 10u);

    uint32_t X18 = Q0 - tqm5 - rotl32(qm1, 5u) - if32(qm2, tqm3, tqm4);
    uint32_t X0  = Q0 - tqm4 - rotl32(Q0, 11u) - if32(qm1, tqm2, tqm3);
    uint32_t X1  = Q2 - tqm3 - rotl32(Q0, 7u)  - if32(Q0, tqm1, tqm2);
    uint32_t X2  = Q3 - tqm2 - rotl32(Q2, 15u) - if32(Q0, tQ0, tqm1);
    uint32_t X19 = 0xFFFFFFFFu - tQ0 - 0xFFFFFFFFu - if32(Q3, tQ2, tQ0);
    uint32_t X16 = X0 ^ X1 ^ X2 ^ X3;

    uint32_t c16 = 0xFFFFFFFFu + tQ6 + X16;
    uint32_t c14 = Q18 - 0xFFFFFFFFu - 0xFFFFFFFFu;
    uint32_t c20 = Q20 - rotl32(Q19, S1[0]) - (Q18 ^ 0xFFFFFFFFu ^ 0xFFFFFFFFu) - RK[1];
    uint32_t c15 = Q19 - rotl32(Q18, S1[19]) - 0xFFFFFFFFu;
    uint32_t cx7 = 1u - tQ6;

    uint32_t r10_c16 = rotl32(c16, 10u);
    uint32_t r22_c16 = rotl32(c16, 22u);
    uint32_t c_ring = modN_u64((uint64_t)(0xFFFFFFFFu - r10_c16) + (uint64_t)(0xFFFFFFFFu - r22_c16));
    uint32_t c_ring_4097 = modN_u64((uint64_t)c_ring + 4097ULL);

    ctx->Q0 = Q0; ctx->Q2 = Q2; ctx->Q3 = Q3; ctx->Q6 = q6; ctx->tQ6 = tQ6;
    ctx->X0 = X0; ctx->X1 = X1; ctx->X2 = X2; ctx->X3 = X3;
    ctx->X4 = X4; ctx->X5 = X5; ctx->X6 = X6;
    ctx->X16 = X16; ctx->X18 = X18; ctx->X19 = X19;
    ctx->c16 = c16; ctx->c14 = c14; ctx->c20 = c20; ctx->c15 = c15; ctx->cx7 = cx7;
    ctx->c_x1_x4 = X1 ^ X4;
    ctx->c_ring_4097 = c_ring_4097;
}

static bool b1_reconstruct_and_verify(const B1Ctx *c, uint32_t q15, uint32_t q9, uint8_t blk64[64]) {
    uint32_t tq15 = rotl32(q15, 10u);
    uint32_t x14 = c->c14 - tq15;
    uint32_t x22 = c->c20 - tq15;
    uint32_t x11 = c->c_x1_x4 ^ x14 ^ x22;

    uint32_t q10 = rotl32(q9, 9u) + c->c16;
    uint32_t tq10 = rotl32(q10, 10u);
    uint32_t tq9 = rotl32(q9, 10u);
    uint32_t q14 = x11 + tq9 + 0xFFFFFFFFu + tq10;
    uint32_t x7 = q9 + c->cx7;
    if (x7 + tq10 + rotl32(q14, 12u) != q15) return false;

    uint32_t tq14 = rotl32(q14, 10u);
    uint32_t x13 = (q15 & ~tq14) + 1u;
    uint32_t x15 = c->c15 - tq14;
    uint32_t x12 = c->X19 ^ x13 ^ x14 ^ x15;
    uint32_t tq11 = 0xFFFFFFFFu - rotl32(q15, 9u) - q14 - x12;
    uint32_t q11 = rotr32(tq11, 10u);

    uint32_t x8 = q11 - c->tQ6 - rotl32(q10, 11u) - (~q9);
    uint32_t x9 = 1u - rotl32(q11, 8u) - (q10 & tq9);
    uint32_t x10 = 0xFFFFFFFFu - if32(q11, tq10, tq9);
    if ((x8 ^ x9 ^ x10 ^ x11) != c->X18) return false;

    uint32_t words[16] = {
        c->X0, c->X1, c->X2, c->X3, c->X4, c->X5, c->X6, x7,
        x8, x9, x10, x11, x12, x13, x14, x15
    };
    for (int i = 0; i < 16; i++) {
        blk64[4 * i + 0] = (uint8_t)(words[i] & 0xFFu);
        blk64[4 * i + 1] = (uint8_t)((words[i] >> 8) & 0xFFu);
        blk64[4 * i + 2] = (uint8_t)((words[i] >> 16) & 0xFFu);
        blk64[4 * i + 3] = (uint8_t)((words[i] >> 24) & 0xFFu);
    }
    uint32_t chk[5];
    has160_compress_steps(HAS160_IV, blk64, 23, chk);
    return memcmp(chk, c->target, sizeof(chk)) == 0;
}

typedef struct {
    const B1Ctx *ctx;
    uint64_t lo, hi;
    atomic_int *found;
    atomic_uint_fast64_t *tested;
    uint32_t hit_q15, hit_q9;
    bool hit;
} B1WorkerArg;

static void *b1_worker(void *arg) {
    B1WorkerArg *wa = (B1WorkerArg *)arg;
    const B1Ctx *c = wa->ctx;
    const uint32_t c14 = c->c14, c20 = c->c20, c16 = c->c16, c15 = c->c15, cx7 = c->cx7;
    const uint32_t c_x1_x4 = c->c_x1_x4, c_ring_4097 = c->c_ring_4097;
    const uint32_t X18 = c->X18, X19 = c->X19, tQ6 = c->tQ6;

    uint64_t local_cnt = 0;
    for (uint64_t iter = wa->lo; iter < wa->hi; iter++) {
        if ((local_cnt & 0xFFFFu) == 0u && atomic_load_explicit(wa->found, memory_order_relaxed)) {
            break;
        }
        uint32_t q15 = (uint32_t)iter;
        local_cnt++;

        uint32_t tq15 = rotl32(q15, 10u);
        uint32_t x14 = c14 - tq15;
        uint32_t x22 = c20 - tq15;
        uint32_t x11 = c_x1_x4 ^ x14 ^ x22;

        uint32_t a = q15 - cx7;
        uint32_t r12_b = rotl32(x11 - 1u, 12u);
        uint32_t val = modN_u64((uint64_t)a + (uint64_t)(0xFFFFFFFFu - r12_b) + (uint64_t)c_ring_4097);

        uint32_t q3 = (uint32_t)(((uint64_t)val * 0xAAAAAAABULL) >> 33);
        if (q3 * 3u != val) continue;

        uint32_t u0 = mod_modn3((uint64_t)q3 * (uint64_t)INV_LAM3);
        uint32_t u = u0;
        for (int r = 0; r < 3; r++, u += MODN3) {
            uint32_t q10 = rotl32(u, 9u) + c16;
            uint32_t tq10 = rotl32(q10, 10u);
            uint32_t tq9 = rotl32(u, 10u);
            uint32_t q14 = x11 + tq9 + 0xFFFFFFFFu + tq10;
            uint32_t x7 = u + cx7;
            if (x7 + tq10 + rotl32(q14, 12u) != q15) continue;

            uint32_t tq14 = rotl32(q14, 10u);
            uint32_t x13 = (q15 & ~tq14) + 1u;
            uint32_t x15 = c15 - tq14;
            uint32_t x12 = X19 ^ x13 ^ x14 ^ x15;
            uint32_t tq11 = 0xFFFFFFFFu - rotl32(q15, 9u) - q14 - x12;
            uint32_t q11 = rotr32(tq11, 10u);

            uint32_t x8 = q11 - tQ6 - rotl32(q10, 11u) - (~u);
            uint32_t x9 = 1u - rotl32(q11, 8u) - (q10 & tq9);
            uint32_t x10 = 0xFFFFFFFFu - if32(q11, tq10, tq9);
            if (__builtin_expect((x8 ^ x9 ^ x10 ^ x11) == X18, 0)) {
                int expected = 0;
                if (atomic_compare_exchange_strong(wa->found, &expected, 1)) {
                    wa->hit_q15 = q15;
                    wa->hit_q9 = u;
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

static bool solve_block1(const uint32_t CV1[5], int nthreads, uint64_t *rng,
                         uint8_t blk0[64], uint64_t *out_tested, int *out_spaces) {
    uint64_t total_tested = 0;
    for (int sp = 0; sp < 64; sp++) {
        B1Ctx ctx;
        for (;;) {
            uint32_t q6 = (uint32_t)splitmix64(rng);
            b1_prepare(&ctx, CV1, q6);
            if (ctx.c16 < 0x04000000u) break;
        }
        atomic_int found = 0;
        atomic_uint_fast64_t tested = 0;
        B1WorkerArg *args = calloc((size_t)nthreads, sizeof(B1WorkerArg));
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
            pthread_create(&th[t], NULL, b1_worker, &args[t]);
        }
        bool ok = false;
        for (int t = 0; t < nthreads; t++) {
            pthread_join(th[t], NULL);
            if (args[t].hit && b1_reconstruct_and_verify(&ctx, args[t].hit_q15, args[t].hit_q9, blk0)) {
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

/* ============================================================================
 * CLI & Self-Test
 * ============================================================================ */

static bool parse_hex_target(const char *hex, uint32_t out[5]) {
    if (strlen(hex) != 40) return false;
    uint8_t bytes[20];
    for (int i = 0; i < 20; i++) {
        uint32_t hi, lo;
        char c0 = hex[2 * i], c1 = hex[2 * i + 1];
        if (c0 >= '0' && c0 <= '9') hi = (uint32_t)(c0 - '0');
        else if (c0 >= 'a' && c0 <= 'f') hi = (uint32_t)(c0 - 'a' + 10);
        else if (c0 >= 'A' && c0 <= 'F') hi = (uint32_t)(c0 - 'A' + 10);
        else return false;
        if (c1 >= '0' && c1 <= '9') lo = (uint32_t)(c1 - '0');
        else if (c1 >= 'a' && c1 <= 'f') lo = (uint32_t)(c1 - 'a' + 10);
        else if (c1 >= 'A' && c1 <= 'F') lo = (uint32_t)(c1 - 'A' + 10);
        else return false;
        bytes[i] = (uint8_t)((hi << 4) | lo);
    }
    for (int i = 0; i < 5; i++) {
        out[i] = ((uint32_t)bytes[4 * i]) |
                 ((uint32_t)bytes[4 * i + 1] << 8) |
                 ((uint32_t)bytes[4 * i + 2] << 16) |
                 ((uint32_t)bytes[4 * i + 3] << 24);
    }
    return true;
}

static bool self_test(void) {
    /* 1. Full 80-step TTAS.KO-12.0011/R1 HAS-160("abc") */
    uint32_t d[5];
    has160_full_hash_steps((const uint8_t *)"abc", 3, 80, d);
    /* "975e810488cf2a3d49838478124afce4b1c78804" in little-endian 32-bit words */
    const uint32_t exp[5] = {
        0x04815E97u, 0x3D2ACF88u, 0x78848349u, 0xE4FC4A12u, 0x0488C7B1u
    };
    if (memcmp(d, exp, sizeof(d)) != 0) {
        fprintf(stderr, "SELF-TEST FAIL: HAS-160(abc) mismatch\n");
        return false;
    }
    /* 2. Ring inverses */
    if (((uint64_t)341ULL * (uint64_t)INV_341_MODN3) % (uint64_t)MODN3 != 1ULL ||
        ((uint64_t)717400747ULL * (uint64_t)INV_LAM3) % (uint64_t)MODN3 != 1ULL) {
        fprintf(stderr, "SELF-TEST FAIL: ring inverse mismatch\n");
        return false;
    }
    printf("SELF-TEST PASS: TTAS.KO-12.0011/R1 HAS-160(abc) and ring modular inverses\n");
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
    uint64_t seed = 0x2026121900000023ULL;
    for (int i = 2; i < argc; i++) {
        if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 0);
        }
    }
    if (nthreads < 1) nthreads = 1;

    uint64_t rng = seed ^ ((uint64_t)T[0] << 32) ^ T[1];
    uint32_t cv1[5];
    uint8_t blk0[64], blk1[64];
    uint64_t b2_tested = 0, b1_tested = 0;
    int b2_sp = 0, b1_sp = 0;

    double t0 = wall_seconds();
    if (!solve_block2(T, nthreads, &rng, cv1, blk1, &b2_tested, &b2_sp)) {
        fprintf(stderr, "Block 2 failed after 64 spaces\n");
        return 1;
    }
    double t1 = wall_seconds();
    fprintf(stderr, "[Block 2] solved in %.3fs (sp=%d, %" PRIu64 " Q3, %.1f M/s)\n",
            t1 - t0, b2_sp, b2_tested, (double)b2_tested / ((t1 - t0) * 1e6));

    if (!solve_block1(cv1, nthreads, &rng, blk0, &b1_tested, &b1_sp)) {
        fprintf(stderr, "Block 1 failed after 64 spaces\n");
        return 1;
    }
    double t2 = wall_seconds();
    fprintf(stderr, "[Block 1] solved in %.3fs (sp=%d, %" PRIu64 " Q15, %.1f M/s)\n",
            t2 - t1, b1_sp, b1_tested, (double)b1_tested / ((t2 - t1) * 1e6));

    uint8_t msg119[119];
    memcpy(msg119, blk0, 64);
    memcpy(msg119 + 64, blk1, 55);

    uint32_t chk[5];
    has160_full_hash_steps(msg119, 119, 23, chk);
    if (memcmp(chk, T, sizeof(chk)) != 0) {
        fprintf(stderr, "INTERNAL VERIFY ERROR!\n");
        return 1;
    }

    printf("TARGET=%s\nMSG119=", argv[1]);
    for (int i = 0; i < 119; i++) printf("%02x", msg119[i]);
    printf("\nTIME_S=%.3f (B2=%.3fs sp=%d | B1=%.3fs sp=%d)\n",
           t2 - t0, t1 - t0, b2_sp, t2 - t1, b1_sp);
    return 0;
}
