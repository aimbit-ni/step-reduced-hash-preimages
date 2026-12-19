/*
 * Standalone CPU Preimage Solver for 24-Step HAS-160 (TTAS.KO-12.0011/R1)
 * Setting: 1-Block Unpadded 64-Byte Compression Function (has160-compress),
 *          Standard IV, Full 5-Word Feed-Forward, Arbitrary 160-Bit Target.
 *          (Also supports --blocks 2 for 2-block 128-byte unpadded compression.)
 *
 * Algebraic Method (< 1 KB RAM, zero lookup tables, 100% exact O(1) inner loop):
 *   1. Q-Register Parameterization + 8 Constant Bindings + Active Equal Pair Q8 = Q7:
 *        Q1 = Q2 = Q11 = Q16 = Q17 = 0xFFFFFFFF, Q6 = Q10 = 0, Q8 = Q7.
 *   2. Exact Schedule Resonance X14 == X22 (c14 == c20) for 100% of 160-Bit Targets:
 *      At Step 18 (X14) and Step 20 (X22), Q16 = Q17 = ~0 gives:
 *        X14 = (Q18 - tQ13 + 1) - tQ15,   X22 = (K20 - Q18) - tQ15,
 *      where K20 = Q20 - ROTL(Q19, 5) - RK[1]. Choosing Q13 = 0 when K20 is odd and
 *      Q13 = ~0 when K20 is even makes 2 * Q18 == K20 - (Q13 == 0 ? 1 : 2) (mod 2^32)
 *      always solvable with 2 exact roots Q18, forcing X14 ^ X22 == 0 identically
 *      for all 2^32 values of Q15 and turning XOR_X22 into X1 ^ X4 ^ X11 == 0!
 *   3. Multi-Space Zero-Collapse Splitting (2^33 spaces via (root_bit, C_aux)):
 *      Setting X11 = C_aux and X4 = X1 ^ C_aux satisfies XOR_X22 identically for any C_aux.
 *   4. O(1) Invertible Mod-(2^32 - 1) Self-Difference Peel + Explicit Cascade (2^32 sweep over Q3):
 *      - Step 4 (X3) -> Q4
 *      - Step 8 (X6) with Q8 = Q7, Q6 = 0 yields Q7 - ROTL(Q7, 7) == tQ3 + tQ4 + X6 (mod 2^32),
 *        inverted exactly in O(1) via Z/(2^32 - 1)Z (gcd(2^7 - 1, 2^32 - 1) = 1,
 *        127^{-1} = 0xDDBB76ED mod (2^32 - 1), borrow in {0, 1})
 *      - Step 12 (X9) -> Q12 (killing Q9 via Q10 = 0)
 *      - XOR_X18 (killing Q9 in Step 11 via Q8 = Q7 and in Step 13 via Q11 = ~0) -> X18 -> Q0
 *      - Steps 1..3 -> (X0, X1, X2, X16), X4 = X1 ^ C_aux -> Step 6 -> Q5
 *      - Step 10 (X16) -> Q9 -> Step 14 (X11 = C_aux) -> Q14
 *      - Steps 7, 9 -> (X5, X7) -> XOR_X17 -> Step 15 -> Q15
 *      - Leaving only the single 32-bit check X12 ^ X13 ^ X14 ^ X15 == X19.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread has160_n24_unpad_solver.c -o has160_n24_unpad_solver
 *
 * Usage:
 *   ./has160_n24_unpad_solver --self-test [--threads T]
 *   ./has160_n24_unpad_solver <40-hex-target> [--threads T] [--seed S]
 */

#define _POSIX_C_SOURCE 200809L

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

/* (2^7 - 1)^{-1} mod (2^32 - 1): 127 * 0xDDBB76ED == 1 (mod 2^32 - 1) */
static const uint32_t INV_127_MODN = 0xDDBB76EDu;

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

static inline uint32_t addN(uint32_t a, uint32_t b) {
    uint64_t s = (uint64_t)a + (uint64_t)b;
    s = (s & 0xFFFFFFFFULL) + (s >> 32);
    return (s == 0xFFFFFFFFULL) ? 0u : (uint32_t)s;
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
    size_t nblocks = (len + 9u <= 64u) ? 1u : 2u;
    uint64_t bitlen = (uint64_t)len * 8u;
    size_t total = nblocks * 64u;
    for (int i = 0; i < 8; i++) {
        buf[total - 8u + (size_t)i] = (uint8_t)(bitlen >> (8 * i));
    }
    uint32_t cv[5];
    memcpy(cv, HAS160_IV, sizeof(cv));
    for (size_t b = 0; b < nblocks; b++) {
        uint32_t nxt[5];
        has160_compress_steps(cv, buf + b * 64u, steps, nxt);
        memcpy(cv, nxt, sizeof(cv));
    }
    memcpy(out, cv, sizeof(cv));
}

typedef struct {
    uint32_t cv[5];
    uint32_t target[5];
    uint32_t Qm1, Qm2, tQm1, tQm2, tQm3, tQm4, tQm5;
    uint32_t Q13, Q18, Q19, Q20, Q21, Q22, Q23;
    uint32_t X3, X6, X9, X11;
    uint32_t c14, c15;
    uint32_t c_q4_base;   /* tQm1 - 1 + X3 */
    uint32_t c_q0_base;   /* tQm5 + rotl(Qm1, 5) + IF(Qm2, tQm3, tQm4) */
    uint32_t c_x0_base;   /* ~0 - tQm4 - IF(Qm1, tQm2, tQm3) */
    uint32_t c_x1_neg_t3; /* 0 - tQm3 */
    uint32_t c_x2_base;   /* 1 - tQm2 */
    uint32_t c_x9_x11;    /* X9 ^ X11 */
    uint32_t c_q14_base;  /* Q13 + X11 */
} N24Ctx;

static void prepare_n24_space(N24Ctx *c, const uint32_t cv[5], const uint32_t target[5],
                              uint32_t root_bit, uint32_t c_aux) {
    memcpy(c->cv, cv, sizeof(c->cv));
    memcpy(c->target, target, sizeof(c->target));

    c->Qm1  = cv[0]; c->tQm1 = rotl32(c->Qm1, 10u);
    c->Qm2  = cv[1]; c->tQm2 = rotl32(c->Qm2, 10u);
    c->tQm3 = cv[2];
    c->tQm4 = cv[3];
    c->tQm5 = cv[4];

    uint32_t st_end[5];
    for (int i = 0; i < 5; i++) st_end[i] = target[i] - cv[i];

    uint32_t tQ19 = st_end[0]; c->Q19 = rotr32(tQ19, 17u);
    c->Q23        = st_end[1];
    c->Q22        = st_end[2];
    uint32_t tQ21 = st_end[3]; c->Q21 = rotr32(tQ21, 17u);
    uint32_t tQ20 = st_end[4]; c->Q20 = rotr32(tQ20, 17u);

    /* Exact X14 == X22 (c14 == c20) outer schedule resonance */
    uint32_t K20 = c->Q20 - rotl32(c->Q19, 5u) - RK[1];
    if ((K20 & 1u) != 0u) {
        c->Q13 = 0u;
        c->Q18 = ((K20 - 1u) >> 1) | ((root_bit & 1u) << 31);
        c->c14 = c->Q18 + 1u;
    } else {
        c->Q13 = 0xFFFFFFFFu;
        c->Q18 = ((K20 - 2u) >> 1) | ((root_bit & 1u) << 31);
        c->c14 = c->Q18 + 2u;
    }
    uint32_t tQ18 = rotl32(c->Q18, 17u);

    c->X3  = c->Q21 + 1u - rotl32(c->Q20, 11u) - (c->Q19 ^ tQ18 ^ 0xFFFFFFFFu) - RK[1];
    c->X6  = c->Q22 + 1u - rotl32(c->Q21, 7u)  - (c->Q20 ^ tQ19 ^ tQ18) - RK[1];
    c->X9  = c->Q23 - tQ18 - rotl32(c->Q22, 15u) - (c->Q21 ^ tQ20 ^ tQ19) - RK[1];
    c->X11 = c_aux;
    c->c15 = c->Q19 - rotl32(c->Q18, 13u) + 1u;

    c->c_q4_base   = c->tQm1 - 1u + c->X3;
    c->c_q0_base   = c->tQm5 + rotl32(c->Qm1, 5u) + if32(c->Qm2, c->tQm3, c->tQm4);
    c->c_x0_base   = 0xFFFFFFFFu - c->tQm4 - if32(c->Qm1, c->tQm2, c->tQm3);
    c->c_x1_neg_t3 = 0u - c->tQm3;
    c->c_x2_base   = 1u - c->tQm2;
    c->c_x9_x11    = c->X9 ^ c->X11;
    c->c_q14_base  = c->Q13 + c->X11;
}

static bool reconstruct_and_verify_n24(const N24Ctx *c, uint32_t Q3, uint32_t Q7, uint8_t blk64[64]) {
    uint32_t tQ3 = rotl32(Q3, 10u);
    uint32_t Q4  = c->c_q4_base + rotl32(Q3, 6u);
    uint32_t tQ4 = rotl32(Q4, 10u);
    if (Q7 - rotl32(Q7, 7u) != tQ3 + tQ4 + c->X6) return false;

    uint32_t tQ7  = rotl32(Q7, 10u);
    uint32_t Q12  = tQ7 + tQ7 - 1u + c->X9;
    uint32_t tQ12 = rotl32(Q12, 10u);

    uint32_t X8  = ~tQ7;
    uint32_t X10 = c->Q13 - tQ7 - rotl32(Q12, 15u);
    uint32_t X18 = X8 ^ X10 ^ c->c_x9_x11;

    uint32_t Q0  = c->c_q0_base + X18;
    uint32_t tQ0 = rotl32(Q0, 10u);

    uint32_t X0  = c->c_x0_base - rotl32(Q0, 11u);
    uint32_t X1  = c->c_x1_neg_t3 - if32(Q0, c->tQm1, c->tQm2);
    uint32_t X2  = Q3 + c->c_x2_base - tQ0;
    uint32_t X16 = X0 ^ X1 ^ X2 ^ c->X3;

    uint32_t X4  = X1 ^ c->X11;
    uint32_t Q5  = rotr32(1u - (tQ3 | (~Q4)) - X4, 8u);
    uint32_t tQ5 = rotl32(Q5, 10u);

    uint32_t Q9  = rotr32(0u - tQ5 - (Q7 & tQ7) - X16, 9u);
    uint32_t tQ9 = rotl32(Q9, 10u);

    uint32_t Q14  = tQ9 + Q12 + c->c_q14_base;
    uint32_t tQ14 = rotl32(Q14, 10u);

    uint32_t X5  = Q7 + 1u - if32(Q5, tQ4, tQ3);
    uint32_t X7  = Q9 - tQ4 - rotl32(Q7, 12u) - ((~Q7) & tQ5);
    uint32_t X17 = X4 ^ X5 ^ c->X6 ^ X7;

    uint32_t f15 = (c->Q13 == 0xFFFFFFFFu) ? tQ12 : 0xFFFFFFFFu;
    uint32_t Q15  = rotl32(Q14, 12u) + f15 + X17;
    uint32_t tQ15 = rotl32(Q15, 10u);

    uint32_t X19 = Q5 + 1u - tQ0 - rotl32(Q4, 13u);
    uint32_t X12 = 0u - rotl32(Q15, 9u) - if32(Q14, c->Q13, tQ12);
    uint32_t X13 = 0u - tQ12 - if32(Q15, tQ14, c->Q13);
    uint32_t X14 = c->c14 - tQ15;
    uint32_t X15 = c->c15 - tQ14;
    if ((X12 ^ X13 ^ X14 ^ X15) != X19) return false;

    uint32_t words[16] = {
        X0, X1, X2, c->X3, X4, X5, c->X6, X7,
        X8, c->X9, X10, c->X11, X12, X13, X14, X15
    };
    for (int i = 0; i < 16; i++) {
        blk64[4 * i + 0] = (uint8_t)(words[i] & 0xFFu);
        blk64[4 * i + 1] = (uint8_t)((words[i] >> 8) & 0xFFu);
        blk64[4 * i + 2] = (uint8_t)((words[i] >> 16) & 0xFFu);
        blk64[4 * i + 3] = (uint8_t)((words[i] >> 24) & 0xFFu);
    }
    uint32_t chk[5];
    has160_compress_steps(c->cv, blk64, 24, chk);
    return memcmp(chk, c->target, sizeof(chk)) == 0;
}

typedef struct {
    const N24Ctx *ctx;
    uint64_t lo, hi;
    atomic_int *found;
    atomic_uint_fast64_t *tested;
    uint32_t hit_q3, hit_q7;
    bool hit;
} WorkerArg;

static void *worker_n24(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    const N24Ctx *c = wa->ctx;

    const uint32_t Q13         = c->Q13;
    const uint32_t tQm1        = c->tQm1, tQm2 = c->tQm2;
    const uint32_t X3          = c->X3, X6 = c->X6, X9 = c->X9, X11 = c->X11;
    const uint32_t c14         = c->c14, c15 = c->c15;
    const uint32_t c_q4_base   = c->c_q4_base;
    const uint32_t c_q0_base   = c->c_q0_base;
    const uint32_t c_x0_base   = c->c_x0_base;
    const uint32_t c_x1_neg_t3 = c->c_x1_neg_t3;
    const uint32_t c_x2_base   = c->c_x2_base;
    const uint32_t c_x9_x11    = c->c_x9_x11;
    const uint32_t c_q14_base  = c->c_q14_base;
    const uint32_t x3_xor_x0b  = X3;
    const bool q13_ones        = (Q13 == 0xFFFFFFFFu);

    uint64_t local_cnt = 0;
    for (uint64_t iter = wa->lo; iter < wa->hi; iter++) {
        if ((local_cnt & 0xFFFFu) == 0u && atomic_load_explicit(wa->found, memory_order_relaxed)) {
            break;
        }
        uint32_t Q3 = (uint32_t)iter;
        local_cnt++;

        uint32_t tQ3 = rotl32(Q3, 10u);
        uint32_t Q4  = c_q4_base + rotl32(Q3, 6u);
        uint32_t tQ4 = rotl32(Q4, 10u);
        uint32_t rhs = tQ3 + tQ4 + X6;

        /* Invert Q7 - rotl32(Q7, 7) == rhs (mod 2^32) via borrow in {0, 1} */
        uint32_t neg_rhs = (rhs == 0u) ? 0u : (0xFFFFFFFFu - rhs);
        uint32_t u0 = modN_u64((uint64_t)neg_rhs * (uint64_t)INV_127_MODN);
        uint32_t u1 = (rhs == 0u) ? 0xFFFFFFFFu : addN(u0, INV_127_MODN);

        uint32_t cand[2] = { u0, u1 };
        for (int ri = 0; ri < 2; ri++) {
            uint32_t Q7 = cand[ri];
            if (Q7 - rotl32(Q7, 7u) != rhs) continue;

            uint32_t tQ7  = rotl32(Q7, 10u);
            uint32_t Q12  = tQ7 + tQ7 - 1u + X9;
            uint32_t tQ12 = rotl32(Q12, 10u);

            uint32_t X8  = ~tQ7;
            uint32_t X10 = Q13 - tQ7 - rotl32(Q12, 15u);
            uint32_t X18 = X8 ^ X10 ^ c_x9_x11;

            uint32_t Q0  = c_q0_base + X18;
            uint32_t tQ0 = rotl32(Q0, 10u);

            uint32_t X0  = c_x0_base - rotl32(Q0, 11u);
            uint32_t X1  = c_x1_neg_t3 - if32(Q0, tQm1, tQm2);
            uint32_t X2  = Q3 + c_x2_base - tQ0;
            uint32_t X16 = X0 ^ X1 ^ X2 ^ x3_xor_x0b;

            uint32_t X4  = X1 ^ X11;
            uint32_t Q5  = rotr32(1u - (tQ3 | (~Q4)) - X4, 8u);
            uint32_t tQ5 = rotl32(Q5, 10u);

            uint32_t Q9  = rotr32(0u - tQ5 - (Q7 & tQ7) - X16, 9u);
            uint32_t tQ9 = rotl32(Q9, 10u);

            uint32_t Q14  = tQ9 + Q12 + c_q14_base;
            uint32_t tQ14 = rotl32(Q14, 10u);

            uint32_t X5  = Q7 + 1u - if32(Q5, tQ4, tQ3);
            uint32_t X7  = Q9 - tQ4 - rotl32(Q7, 12u) - ((~Q7) & tQ5);
            uint32_t X17 = X4 ^ X5 ^ X6 ^ X7;

            uint32_t f15  = q13_ones ? tQ12 : 0xFFFFFFFFu;
            uint32_t Q15  = rotl32(Q14, 12u) + f15 + X17;
            uint32_t tQ15 = rotl32(Q15, 10u);

            uint32_t X19 = Q5 + 1u - tQ0 - rotl32(Q4, 13u);
            uint32_t X12 = 0u - rotl32(Q15, 9u) - (q13_ones ? (Q14 | tQ12) : ((~Q14) & tQ12));
            uint32_t X13 = 0u - tQ12 - (q13_ones ? ((~Q15) | tQ14) : (Q15 & tQ14));
            uint32_t X14 = c14 - tQ15;
            uint32_t X15 = c15 - tQ14;

            if (__builtin_expect((X12 ^ X13 ^ X14 ^ X15) == X19, 0)) {
                int expected = 0;
                if (atomic_compare_exchange_strong(wa->found, &expected, 1)) {
                    wa->hit_q3 = Q3;
                    wa->hit_q7 = Q7;
                    wa->hit    = true;
                }
                atomic_fetch_add_explicit(wa->tested, local_cnt, memory_order_relaxed);
                return NULL;
            }
        }
    }
    atomic_fetch_add_explicit(wa->tested, local_cnt, memory_order_relaxed);
    return NULL;
}

static bool solve_n24_block(const uint32_t cv[5], const uint32_t target[5], int nthreads,
                            uint64_t *rng, uint8_t out_blk[64], uint64_t *out_tested, int *out_spaces) {
    uint64_t total_tested = 0;
    for (int sp = 0; sp < 64; sp++) {
        uint32_t rbit  = (uint32_t)(sp & 1);
        uint32_t c_aux = (uint32_t)splitmix64(rng);
        N24Ctx ctx;
        memset(&ctx, 0, sizeof(ctx));
        prepare_n24_space(&ctx, cv, target, rbit, c_aux);

        atomic_int found = 0;
        atomic_uint_fast64_t tested = 0;
        WorkerArg *args = calloc((size_t)nthreads, sizeof(WorkerArg));
        pthread_t *th   = calloc((size_t)nthreads, sizeof(pthread_t));
        uint64_t total  = 1ULL << 32;
        uint64_t chunk  = (total + (uint64_t)nthreads - 1u) / (uint64_t)nthreads;
        for (int t = 0; t < nthreads; t++) {
            uint64_t lo = (uint64_t)t * chunk;
            uint64_t hi = lo + chunk;
            if (hi > total) hi = total;
            args[t].ctx    = &ctx;
            args[t].lo     = lo;
            args[t].hi     = hi;
            args[t].found  = &found;
            args[t].tested = &tested;
            pthread_create(&th[t], NULL, worker_n24, &args[t]);
        }
        bool ok = false;
        for (int t = 0; t < nthreads; t++) {
            pthread_join(th[t], NULL);
            if (!ok && args[t].hit &&
                reconstruct_and_verify_n24(&ctx, args[t].hit_q3, args[t].hit_q7, out_blk)) {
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

static bool parse_hex_target(const char *hex, uint32_t out[5]) {
    if (strlen(hex) != 40u) return false;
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

static void print_hex(const uint8_t *buf, size_t len) {
    for (size_t i = 0; i < len; i++) printf("%02x", buf[i]);
    printf("\n");
}

static int run_self_test(int nthreads) {
    /* 1. Full 80-step TTAS.KO-12.0011/R1 HAS-160("abc") */
    uint32_t d[5];
    has160_full_hash_steps((const uint8_t *)"abc", 3u, 80, d);
    const uint32_t exp[5] = {
        0x04815E97u, 0x3D2ACF88u, 0x78848349u, 0xE4FC4A12u, 0x0488C7B1u
    };
    if (memcmp(d, exp, sizeof(d)) != 0) {
        fprintf(stderr, "SELF-TEST FAIL: HAS-160(abc) mismatch\n");
        return 1;
    }
    /* 2. Ring inverse 127 * INV_127_MODN == 1 (mod 2^32 - 1) */
    if (((uint64_t)127ULL * (uint64_t)INV_127_MODN) % 0xFFFFFFFFULL != 1ULL) {
        fprintf(stderr, "SELF-TEST FAIL: INV_127_MODN mismatch\n");
        return 1;
    }
    /* 3. Live 24-step preimage recovery on zero target */
    uint32_t zero_t[5] = {0u, 0u, 0u, 0u, 0u};
    uint8_t blk[64];
    uint64_t tested = 0;
    int spaces = 0;
    uint64_t rng = 0x2026121900000024ULL;
    double t0 = wall_seconds();
    if (!solve_n24_block(HAS160_IV, zero_t, nthreads, &rng, blk, &tested, &spaces)) {
        fprintf(stderr, "SELF-TEST FAIL: solve_n24_block failed\n");
        return 1;
    }
    double dt = wall_seconds() - t0;
    uint32_t chk[5];
    has160_compress_steps(HAS160_IV, blk, 24, chk);
    if (memcmp(chk, zero_t, sizeof(zero_t)) != 0) {
        fprintf(stderr, "SELF-TEST FAIL: 24-step digest mismatch\n");
        return 1;
    }
    printf("SELF-TEST PASS (HAS-160 N=24/80 unpadded 64B): time=%.3fs spaces=%d tested=%" PRIu64 " rate=%.1fM/s\n",
           dt, spaces, tested, (double)tested / (dt * 1e6));
    printf("BLOCK64_HEX=");
    print_hex(blk, 64u);
    return 0;
}

int main(int argc, char **argv) {
    const char *target_hex = NULL;
    int nthreads = 8;
    int nblocks = 1;
    uint64_t seed = 0x2026121900000024ULL;
    bool self_test = false;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) {
            self_test = true;
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 0);
        } else if (strcmp(argv[i], "--blocks") == 0 && i + 1 < argc) {
            nblocks = atoi(argv[++i]);
        } else if (argv[i][0] != '-' && target_hex == NULL) {
            target_hex = argv[i];
        } else {
            fprintf(stderr, "Usage: %s <40-hex-target> [--threads T] [--seed S] [--blocks 1|2]\n", argv[0]);
            fprintf(stderr, "       %s --self-test [--threads T]\n", argv[0]);
            return 2;
        }
    }
    if (nthreads < 1) nthreads = 1;
    if (self_test) return run_self_test(nthreads);
    if (target_hex == NULL || (nblocks != 1 && nblocks != 2)) {
        fprintf(stderr, "Usage: %s <40-hex-target> [--threads T] [--seed S] [--blocks 1|2]\n", argv[0]);
        return 2;
    }

    uint32_t target[5];
    if (!parse_hex_target(target_hex, target)) {
        fprintf(stderr, "Invalid 40-hex target: %s\n", target_hex);
        return 2;
    }

    uint64_t rng = seed ^ ((uint64_t)target[0] << 32) ^ target[1];
    double t0 = wall_seconds();
    if (nblocks == 1) {
        uint8_t blk[64];
        uint64_t tested = 0;
        int spaces = 0;
        if (!solve_n24_block(HAS160_IV, target, nthreads, &rng, blk, &tested, &spaces)) {
            fprintf(stderr, "SOLVE FAIL after 64 spaces\n");
            return 1;
        }
        double dt = wall_seconds() - t0;
        fprintf(stderr, "[SOLVED HAS-160 N=24/80 64B] time=%.3fs spaces=%d tested=%" PRIu64 " rate=%.1fM/s\n",
                dt, spaces, tested, (double)tested / (dt * 1e6));
        printf("MESSAGE_HEX=");
        print_hex(blk, 64u);
    } else {
        uint8_t msg128[128];
        for (int i = 0; i < 8; i++) {
            uint64_t w = splitmix64(&rng);
            memcpy(msg128 + 8 * i, &w, 8);
        }
        uint32_t cv1[5];
        has160_compress_steps(HAS160_IV, msg128, 24, cv1);
        uint64_t tested = 0;
        int spaces = 0;
        if (!solve_n24_block(cv1, target, nthreads, &rng, msg128 + 64, &tested, &spaces)) {
            fprintf(stderr, "SOLVE FAIL after 64 spaces\n");
            return 1;
        }
        double dt = wall_seconds() - t0;
        fprintf(stderr, "[SOLVED HAS-160 N=24/80 128B] time=%.3fs spaces=%d tested=%" PRIu64 " rate=%.1fM/s\n",
                dt, spaces, tested, (double)tested / (dt * 1e6));
        printf("MESSAGE_HEX=");
        print_hex(msg128, 128u);
    }
    return 0;
}
