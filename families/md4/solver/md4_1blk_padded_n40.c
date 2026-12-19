/*
 * md4_1blk_padded_n40.c
 *
 * Standalone C11 + ARM64 NEON solver for 40-step MD4 1-block padded full-hash
 * preimages (55 bytes, single 64-byte block, standard RFC 1320 padding,
 * 83.33% of 48-step MD4, arbitrary 128-bit targets, < 1 KB RAM).
 *
 * Because 40 % 4 == 0, every recovered 55-byte message satisfies both
 * rolling_with_feedforward and physical_with_feedforward conventions identically.
 *
 * Algebraic construction (G40W-1BLK-PAD):
 *   Round-1 bindings with standard MD4 IV = (a0, b0, c0, d0):
 *     Q0 = b0, Q2 = 0, Q3 = ~0, Q4 = ~0, Q6 = 0, Q7 = ~0, Q8 = ~0,
 *     Q10 = 0, Q11 = ~0, Q12 = c12 (with ~c12 restricted to bits 8..31,
 *     popc(~c12) in {0, 1, 2, 3, 4}), Q14 = ROTL(439, 11).
 *   For every Q13 satisfying (Q13 & ~c12) == 0:
 *     - F(Q13, c12, ~0) = (~Q13) | c12 = ~0 -> W14 = 440 (exact 55*8 bit length)
 *     - Q15 = ROTL(~0 + F(Q14, Q13, c12), 19) -> W15 = 0 (exact upper length word)
 *     - All 12 message words outside {W1, W5, W9, W13} are exact constants:
 *         W0 = ROTR(b0, 3) - a0 - F(b0, c0, d0), W2 = -c0 - b0,
 *         W3 = ~0 - 2*b0, W4 = ~0 - b0, W6 = 1, W7 = 1, W8 = 0,
 *         W10 = 1, W11 = 1, W12 = ROTR(c12, 3) + 1, W14 = 440, W15 = 0.
 *   Because Round 3 (steps 32..39) uses only even words and steps 24..31 use only
 *   fixed words, Target - MD4_IV peels backward deterministically to Q23..Q20.
 *   The 4-lane NEON inner loop sweeps contiguous low-byte Q13 values through 5 steps
 *   (Q15..Q19 -> W13), early-filters (W13 >> 24) == 0x80 (1/256, exact RFC 1320
 *   0x80 byte at M[55]), solves (W9, W5, W1), peels Round-1 steps 13, 9, 5, and
 *   checks the single 32-bit step-1 closing equation for Q1.
 *
 * Build (Apple Silicon / ARM64):
 *   cc -std=c11 -O3 -mcpu=native -Wall -Wextra -Wpedantic -pthread md4_1blk_padded_n40.c -o md4_1blk_padded_n40
 * Build (portable scalar):
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread md4_1blk_padded_n40.c -o md4_1blk_padded_n40
 *
 * Usage:
 *   ./md4_1blk_padded_n40 --self-test
 *   ./md4_1blk_padded_n40 <target_32hex> [threads=8] [seed=0]
 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <inttypes.h>
#include <pthread.h>
#include <stdatomic.h>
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

static inline uint32_t rotl32(uint32_t x, int s) { return (x << s) | (x >> (32 - s)); }
static inline uint32_t rotr32(uint32_t x, int s) { return (x >> s) | (x << (32 - s)); }
static inline uint32_t F_fn(uint32_t x, uint32_t y, uint32_t z) { return (x & y) | ((~x) & z); }
static inline uint32_t MAJ_fn(uint32_t x, uint32_t y, uint32_t z) { return (x & y) | (x & z) | (y & z); }
static inline uint32_t H_fn(uint32_t x, uint32_t y, uint32_t z) { return x ^ y ^ z; }

#if USE_NEON
#define vrotl32(x, s) vsriq_n_u32(vshlq_n_u32((x), (s)), (x), 32 - (s))
static inline uint32x4_t vMAJ(uint32x4_t x, uint32x4_t y, uint32x4_t z) {
    return vorrq_u32(vandq_u32(x, y), vandq_u32(vorrq_u32(x, y), z));
}
static inline uint32x4_t vF(uint32x4_t x, uint32x4_t y, uint32x4_t z) {
    return vbslq_u32(x, y, z);
}
#endif

static const uint32_t MD4_IV[4] = {0x67452301u, 0xefcdab89u, 0x98badcfeu, 0x10325476u};
static const uint32_t K2 = 0x5A827999u;
static const uint32_t K3 = 0x6ED9EBA1u;
static const int MD4_S[48] = {
    3,7,11,19, 3,7,11,19, 3,7,11,19, 3,7,11,19,
    3,5,9,13,  3,5,9,13,  3,5,9,13,  3,5,9,13,
    3,9,11,15, 3,9,11,15, 3,9,11,15, 3,9,11,15
};
static const int MD4_G[48] = {
    0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,
    0,4,8,12,1,5,9,13,2,6,10,14,3,7,11,15,
    0,8,4,12,2,10,6,14,1,9,5,13,3,11,7,15
};

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void md4_compress_rolling_ref(const uint32_t W[16], int steps, const uint32_t cv[4], uint32_t out[4]) {
    uint32_t a = cv[0], b = cv[1], c = cv[2], d = cv[3];
    for (int i = 0; i < steps; i++) {
        uint32_t f = (i < 16) ? F_fn(b, c, d) : (i < 32) ? MAJ_fn(b, c, d) : H_fn(b, c, d);
        uint32_t k = (i < 16) ? 0u : (i < 32) ? K2 : K3;
        uint32_t t = rotl32(a + f + W[MD4_G[i]] + k, MD4_S[i]);
        a = d; d = c; c = b; b = t;
    }
    out[0] = a + cv[0]; out[1] = b + cv[1]; out[2] = c + cv[2]; out[3] = d + cv[3];
}

static void md4_padded_ref(const uint8_t *msg, size_t len, int steps, uint32_t out[4]) {
    uint8_t buf[128];
    memset(buf, 0, sizeof buf);
    memcpy(buf, msg, len);
    buf[len] = 0x80u;
    size_t nblk = (len + 9 <= 64) ? 1 : 2;
    uint64_t bits = (uint64_t)len * 8u;
    size_t tot = nblk * 64;
    for (int i = 0; i < 8; i++) buf[tot - 8 + i] = (uint8_t)(bits >> (8 * i));
    uint32_t cv[4];
    memcpy(cv, MD4_IV, sizeof cv);
    for (size_t b = 0; b < nblk; b++) {
        uint32_t W[16];
        for (int i = 0; i < 16; i++) {
            const uint8_t *p = buf + b * 64 + (size_t)i * 4;
            W[i] = (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
        }
        md4_compress_rolling_ref(W, steps, cv, cv);
    }
    memcpy(out, cv, sizeof cv);
}

/* ============================================================================
 * Family generation: c12 = ~mask where mask has popcount k in {0, 1, 2, 3, 4}
 * restricted to bits 8..31 (so low 8 bits of Q13 are always contiguous).
 * ============================================================================ */
typedef struct {
    uint32_t c12;
    int k;
    int zbits[4]; /* ascending zero-bit positions in [8..31] */
} fam_t;

static int build_families(fam_t *out, int cap, uint32_t seed) {
    int n = 0;
    /* k = 0 (1 family) */
    if (n < cap) out[n++] = (fam_t){ 0xFFFFFFFFu, 0, {0,0,0,0} };
    /* k = 1 (24 families) */
    for (int a = 8; a < 32 && n < cap; a++) {
        out[n++] = (fam_t){ ~(1u << a), 1, {a,0,0,0} };
    }
    /* k = 2 (276 families) */
    for (int a = 8; a < 32; a++)
        for (int b = a + 1; b < 32 && n < cap; b++)
            out[n++] = (fam_t){ ~((1u << a) | (1u << b)), 2, {a,b,0,0} };
    /* k = 3 (2024 families) */
    for (int a = 8; a < 32; a++)
        for (int b = a + 1; b < 32; b++)
            for (int c = b + 1; c < 32 && n < cap; c++)
                out[n++] = (fam_t){ ~((1u << a) | (1u << b) | (1u << c)), 3, {a,b,c,0} };
    /* k = 4 (first 4096 families -> total > 6400 families, > 2^41 valid W13 trials) */
    for (int a = 8; a < 32; a++)
        for (int b = a + 1; b < 32; b++)
            for (int c = b + 1; c < 32; c++)
                for (int d = c + 1; d < 32 && n < cap; d++)
                    out[n++] = (fam_t){ ~((1u << a) | (1u << b) | (1u << c) | (1u << d)), 4, {a,b,c,d} };
    /* Optional deterministic Fisher-Yates shuffle within k>=2 when seed != 0 */
    if (seed != 0u && n > 25) {
        uint64_t rng = (uint64_t)seed * 0x9E3779B97F4A7C15ULL + 1ULL;
        for (int i = n - 1; i > 25; i--) {
            rng = (rng ^ (rng >> 30)) * 0xBF58476D1CE4E5B9ULL;
            rng = (rng ^ (rng >> 27)) * 0x94D049BB133111EBULL;
            int j = 25 + (int)((rng ^ (rng >> 31)) % (uint64_t)(i - 24));
            fam_t tmp = out[i]; out[i] = out[j]; out[j] = tmp;
        }
    }
    return n;
}

/* Expand a (24 - k)-bit index into the upper 24 bits [8..31] skipping k zero-bit positions */
static inline uint32_t expand_hi24(uint32_t idx, const fam_t *F) {
    uint32_t x = idx << 8;
    for (int i = 0; i < F->k; i++) {
        int b = F->zbits[i];
        uint32_t lo_mask = (1u << b) - 1u;
        x = (x & lo_mask) | ((x & ~lo_mask) << 1);
    }
    return x;
}

typedef struct {
    uint32_t target[4];
    const fam_t *fams;
    int nfams;
    atomic_int next_fam;
    atomic_int found;
    atomic_uint_fast64_t total_evals;
    atomic_uint_fast64_t total_w13_pass;
    uint32_t sol_W[16];
    uint32_t sol_c12;
} solve_ctx_t;

static inline void check_candidate(solve_ctx_t *C, uint32_t c12, uint32_t w0, uint32_t w2,
                                   uint32_t w3, uint32_t w4, uint32_t w12, uint32_t q14,
                                   uint32_t q20, uint32_t q21, uint32_t q22,
                                   uint32_t q13, uint32_t w13, uint64_t *local_pass) {
    (*local_pass)++;
    uint32_t q15 = rotl32(0xFFFFFFFFu + F_fn(q14, q13, c12), 19);
    uint32_t q16 = rotl32(c12 + MAJ_fn(q15, q14, q13) + w0 + K2, 3);
    uint32_t q17 = rotl32(q13 + MAJ_fn(q16, q15, q14) + w4 + K2, 5);
    uint32_t q18 = rotl32(q14 + MAJ_fn(q17, q16, q15) + K2, 9);
    uint32_t q19 = rotl32(q15 + MAJ_fn(q18, q17, q16) + w12 + K2, 13);
    uint32_t w9  = rotr32(q22, 9) - q18 - MAJ_fn(q21, q20, q19) - K2;
    uint32_t w5  = rotr32(q21, 5) - q17 - MAJ_fn(q20, q19, q18) - K2;
    uint32_t w1  = rotr32(q20, 3) - q16 - MAJ_fn(q19, q18, q17) - K2;

    uint32_t q9  = rotr32(q13, 7) - c12 - w13;
    uint32_t q5  = rotr32(q9,  7) - 0xFFFFFFFFu - w9;
    uint32_t q1  = rotr32(q5,  7) - 0xFFFFFFFFu - w5;
    uint32_t q1_chk = rotl32(MD4_IV[3] + F_fn(MD4_IV[1], MD4_IV[1], MD4_IV[2]) + w1, 7);
    if (q1 == q1_chk) {
        uint32_t W[16] = {
            w0, w1, w2, w3, w4, w5, 1u, 1u,
            0u, w9, 1u, 1u, w12, w13, 440u, 0u
        };
        uint32_t out[4];
        md4_compress_rolling_ref(W, 40, MD4_IV, out);
        if (memcmp(out, C->target, 16) == 0) {
            int exp = 0;
            if (atomic_compare_exchange_strong(&C->found, &exp, 1)) {
                memcpy(C->sol_W, W, sizeof W);
                C->sol_c12 = c12;
            }
        }
    }
}

static void *worker(void *arg) {
    solve_ctx_t *C = (solve_ctx_t *)arg;
    const uint32_t a0 = MD4_IV[0], b0 = MD4_IV[1], c0 = MD4_IV[2], d0 = MD4_IV[3];
    const uint32_t w0  = rotr32(b0, 3) - a0 - F_fn(b0, c0, d0);
    const uint32_t w2  = 0u - c0 - b0;
    const uint32_t w3  = 0xFFFFFFFFu - b0 - b0;
    const uint32_t w4  = 0xFFFFFFFFu - b0;
    const uint32_t q14 = rotl32(439u, 11);

    uint32_t Wfix[16] = { w0, 0u, w2, w3, w4, 0u, 1u, 1u, 0u, 0u, 1u, 1u, 0u, 0u, 440u, 0u };
    uint64_t local_evals = 0, local_pass = 0;

    while (!atomic_load_explicit(&C->found, memory_order_relaxed)) {
        int fi = atomic_fetch_add(&C->next_fam, 1);
        if (fi >= C->nfams) break;
        const fam_t *F = &C->fams[fi];
        uint32_t c12 = F->c12;
        uint32_t w12 = rotr32(c12, 3) + 1u;
        Wfix[12] = w12;

        /* Peel backward Q39..Q20 from Target - MD4_IV */
        uint32_t Qb[40];
        Qb[36] = C->target[0] - a0;
        Qb[39] = C->target[1] - b0;
        Qb[38] = C->target[2] - c0;
        Qb[37] = C->target[3] - d0;
        for (int st = 39; st >= 24; st--) {
            uint32_t f = (st >= 32) ? H_fn(Qb[st-1], Qb[st-2], Qb[st-3])
                                    : MAJ_fn(Qb[st-1], Qb[st-2], Qb[st-3]);
            uint32_t k = (st >= 32) ? K3 : K2;
            Qb[st-4] = rotr32(Qb[st], MD4_S[st]) - f - Wfix[MD4_G[st]] - k;
        }
        uint32_t q20 = Qb[20], q21 = Qb[21], q22 = Qb[22], q23 = Qb[23];
        uint32_t w13_base = rotr32(q23, 13) - MAJ_fn(q22, q21, q20) - K2;
        uint32_t c16 = c12 + w0 + K2;
        uint32_t c17 = w4 + K2;
        uint32_t c18 = q14 + K2;
        uint32_t c19 = w12 + K2;

        uint32_t n_hi = 1u << (24 - F->k);
#if USE_NEON
        uint32x4_t vq14 = vdupq_n_u32(q14);
        uint32x4_t vc12 = vdupq_n_u32(c12);
        uint32x4_t vm1  = vdupq_n_u32(0xFFFFFFFFu);
        uint32x4_t vc16 = vdupq_n_u32(c16);
        uint32x4_t vc17 = vdupq_n_u32(c17);
        uint32x4_t vc18 = vdupq_n_u32(c18);
        uint32x4_t vc19 = vdupq_n_u32(c19);
        uint32x4_t vw13b = vdupq_n_u32(w13_base);
        uint32x4_t vmask80 = vdupq_n_u32(0xFF000000u);
        uint32x4_t vwant80 = vdupq_n_u32(0x80000000u);
        const uint32_t la[4] = {0, 1, 2, 3};
        uint32x4_t vla = vld1q_u32(la);

        for (uint32_t hi = 0; hi < n_hi; hi++) {
            if ((hi & 0x3FFFu) == 0u && atomic_load_explicit(&C->found, memory_order_relaxed)) break;
            uint32_t base = expand_hi24(hi, F);
            for (uint32_t lo = 0; lo < 256u; lo += 4u) {
                uint32x4_t vq13 = vaddq_u32(vdupq_n_u32(base | lo), vla);
                uint32x4_t vq15 = vrotl32(vaddq_u32(vm1, vF(vq14, vq13, vc12)), 19);
                uint32x4_t vq16 = vrotl32(vaddq_u32(vc16, vMAJ(vq15, vq14, vq13)), 3);
                uint32x4_t vq17 = vrotl32(vaddq_u32(vaddq_u32(vq13, vMAJ(vq16, vq15, vq14)), vc17), 5);
                uint32x4_t vq18 = vrotl32(vaddq_u32(vc18, vMAJ(vq17, vq16, vq15)), 9);
                uint32x4_t vq19 = vrotl32(vaddq_u32(vaddq_u32(vq15, vMAJ(vq18, vq17, vq16)), vc19), 13);
                uint32x4_t vw13 = vsubq_u32(vw13b, vq19);
                uint32x4_t cmp = vceqq_u32(vandq_u32(vw13, vmask80), vwant80);
                if (vmaxvq_u32(cmp) != 0u) {
                    uint32_t w13a[4];
                    vst1q_u32(w13a, vw13);
                    for (int lane = 0; lane < 4; lane++) {
                        if ((w13a[lane] >> 24) == 0x80u) {
                            check_candidate(C, c12, w0, w2, w3, w4, w12, q14,
                                            q20, q21, q22, base | (lo + (uint32_t)lane),
                                            w13a[lane], &local_pass);
                        }
                    }
                }
            }
            local_evals += 256u;
        }
#else
        for (uint32_t hi = 0; hi < n_hi; hi++) {
            if ((hi & 0x3FFFu) == 0u && atomic_load_explicit(&C->found, memory_order_relaxed)) break;
            uint32_t base = expand_hi24(hi, F);
            for (uint32_t lo = 0; lo < 256u; lo++) {
                uint32_t q13 = base | lo;
                uint32_t q15 = rotl32(0xFFFFFFFFu + F_fn(q14, q13, c12), 19);
                uint32_t q16 = rotl32(c16 + MAJ_fn(q15, q14, q13), 3);
                uint32_t q17 = rotl32(q13 + MAJ_fn(q16, q15, q14) + c17, 5);
                uint32_t q18 = rotl32(c18 + MAJ_fn(q17, q16, q15), 9);
                uint32_t q19 = rotl32(q15 + MAJ_fn(q18, q17, q16) + c19, 13);
                uint32_t w13 = w13_base - q19;
                if ((w13 >> 24) == 0x80u) {
                    check_candidate(C, c12, w0, w2, w3, w4, w12, q14,
                                    q20, q21, q22, q13, w13, &local_pass);
                }
            }
            local_evals += 256u;
        }
#endif
    }
    atomic_fetch_add(&C->total_evals, local_evals);
    atomic_fetch_add(&C->total_w13_pass, local_pass);
    return NULL;
}

static int parse_hex32(const char *s, uint32_t out[4]) {
    if (strlen(s) != 32) return 0;
    uint8_t b[16];
    for (int i = 0; i < 16; i++) {
        unsigned v = 0;
        if (sscanf(s + 2 * i, "%2x", &v) != 1) return 0;
        b[i] = (uint8_t)v;
    }
    for (int i = 0; i < 4; i++) {
        out[i] = (uint32_t)b[4 * i] | ((uint32_t)b[4 * i + 1] << 8) |
                 ((uint32_t)b[4 * i + 2] << 16) | ((uint32_t)b[4 * i + 3] << 24);
    }
    return 1;
}

static int self_test(void) {
    /* 1. RFC 1320 "abc" at 48 steps */
    uint32_t out[4], want[4];
    md4_padded_ref((const uint8_t *)"abc", 3, 48, out);
    parse_hex32("a448017aaf21d8525fc10ae87aa6729d", want);
    if (memcmp(out, want, 16) != 0) { fprintf(stderr, "RFC 1320 self-test failed\n"); return 1; }

    /* 2. Planted 55-byte G40W-1BLK-PAD algebraic identity test */
    uint32_t a0 = MD4_IV[0], b0 = MD4_IV[1], c0 = MD4_IV[2], d0 = MD4_IV[3];
    uint32_t c12 = ~((1u << 9) | (1u << 22));
    uint32_t q13 = 0xDEADBEEFu & c12;
    uint32_t q14 = rotl32(439u, 11);
    uint32_t q15 = rotl32(0xFFFFFFFFu + F_fn(q14, q13, c12), 19);
    uint32_t w0  = rotr32(b0, 3) - a0 - F_fn(b0, c0, d0);
    uint32_t w2  = 0u - c0 - b0;
    uint32_t w3  = 0xFFFFFFFFu - b0 - b0;
    uint32_t w4  = 0xFFFFFFFFu - b0;
    uint32_t w12 = rotr32(c12, 3) + 1u;
    uint32_t q1 = 0x13579BDFu, q5 = 0x2468ACE0u, w13 = 0x80123456u;
    uint32_t q9 = rotr32(q13, 7) - c12 - w13;
    uint32_t w1 = rotr32(q1, 7) - d0 - F_fn(b0, b0, c0);
    uint32_t w5 = rotr32(q5, 7) - q1 - 0xFFFFFFFFu;
    uint32_t w9 = rotr32(q9, 7) - q5 - 0xFFFFFFFFu;
    uint32_t W[16] = { w0, w1, w2, w3, w4, w5, 1u, 1u, 0u, w9, 1u, 1u, w12, w13, 440u, 0u };
    uint8_t msg[55];
    for (int i = 0; i < 55; i++) msg[i] = (uint8_t)(W[i / 4] >> (8 * (i % 4)));
    uint32_t dig[4];
    md4_padded_ref(msg, 55, 40, dig);

    solve_ctx_t C; memset(&C, 0, sizeof C);
    memcpy(C.target, dig, 16);
    uint32_t Qb[40];
    Qb[36] = dig[0] - a0; Qb[39] = dig[1] - b0; Qb[38] = dig[2] - c0; Qb[37] = dig[3] - d0;
    for (int st = 39; st >= 24; st--) {
        uint32_t f = (st >= 32) ? H_fn(Qb[st-1], Qb[st-2], Qb[st-3]) : MAJ_fn(Qb[st-1], Qb[st-2], Qb[st-3]);
        uint32_t k = (st >= 32) ? K3 : K2;
        Qb[st-4] = rotr32(Qb[st], MD4_S[st]) - f - W[MD4_G[st]] - k;
    }
    uint64_t lp = 0;
    check_candidate(&C, c12, w0, w2, w3, w4, w12, q14, Qb[20], Qb[21], Qb[22], q13, w13, &lp);
    if (!atomic_load(&C.found) || memcmp(C.sol_W, W, 64) != 0) {
        fprintf(stderr, "G40W-1BLK-PAD planted self-test failed (q15=%08x)\n", q15);
        return 1;
    }
    printf("md4_1blk_padded_n40 self-test OK (RFC 1320 + N=40 55B G40W-1BLK-PAD verified, NEON=%d)\n", USE_NEON);
    return 0;
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--self-test") == 0) return self_test();
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <target_32hex> [threads=8] [seed=0]\n", argv[0]);
        fprintf(stderr, "       %s --self-test\n", argv[0]);
        return 1;
    }
    uint32_t target[4];
    if (!parse_hex32(argv[1], target)) { fprintf(stderr, "invalid 32-hex target\n"); return 1; }
    int nthreads = (argc > 2) ? atoi(argv[2]) : 8;
    uint32_t seed = (argc > 3) ? (uint32_t)strtoul(argv[3], NULL, 0) : 0u;
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 16) nthreads = 16;

    const int FAM_CAP = 6400;
    fam_t *fams = (fam_t *)malloc((size_t)FAM_CAP * sizeof(fam_t));
    if (!fams) { fprintf(stderr, "OOM\n"); return 1; }
    int nfams = build_families(fams, FAM_CAP, seed);

    solve_ctx_t C;
    memset(&C, 0, sizeof C);
    memcpy(C.target, target, 16);
    C.fams = fams;
    C.nfams = nfams;

    double t0 = now_sec();
    pthread_t th[16];
    for (int t = 0; t < nthreads; t++) pthread_create(&th[t], NULL, worker, &C);
    for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
    double dt = now_sec() - t0;

    if (!atomic_load(&C.found)) {
        fprintf(stderr, "No hit after %d families (%.2fs)\n", nfams, dt);
        free(fams);
        return 2;
    }

    uint8_t msg[55];
    for (int i = 0; i < 55; i++) msg[i] = (uint8_t)(C.sol_W[i / 4] >> (8 * (i % 4)));
    uint32_t chk[4];
    md4_padded_ref(msg, 55, 40, chk);
    if (memcmp(chk, target, 16) != 0) { fprintf(stderr, "INTERNAL VERIFY ERROR\n"); free(fams); return 3; }

    uint64_t ev = atomic_load(&C.total_evals);
    uint64_t wp = atomic_load(&C.total_w13_pass);
    printf("TARGET=%s\n", argv[1]);
    printf("MSG55=");
    for (int i = 0; i < 55; i++) printf("%02x", msg[i]);
    printf("\nTIME_S=%.3f  EVALS=%" PRIu64 " (%.2f B/s)  W13_PASS=%" PRIu64 "  C12=%08x\n",
           dt, ev, (double)ev * 1e-9 / (dt > 1e-9 ? dt : 1e-9), wp, C.sol_c12);
    free(fams);
    return 0;
}
