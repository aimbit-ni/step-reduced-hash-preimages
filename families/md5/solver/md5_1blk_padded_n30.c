/*
 * md5_1blk_padded_n30.c — Standalone CPU solver for 1-block (55-byte)
 * RFC 1321 padded 30-step MD5 preimages for arbitrary 128-bit targets.
 *
 * Algebraic construction (100% target-independent):
 *   Registers Q_-4..Q_-1 = MD5 IV, Q_26..Q_29 = target - IV (pre-feed-forward).
 *   Bindings (9):
 *     Q10 = Q13 = Q14 = Q16 = ~0, Q15 = 0, Q22 = 0,
 *     Q21 = Q20 = c, Q19 = Q18 = ROTR(-c, 14) - c - K22.
 *   Padding satisfaction (exact for L = 55 bytes, bit length 440):
 *     P15_2 (step 22): W15 = 0 holds identically by choice of (Q18, c).
 *     P14_1 (step 14): Q12 = 1 - K14 - 440 (constant).
 *     P15_1 (step 15): Q11 = ROTR(1, 22) - ~0 - K15 (constant).
 *     C28   (step 13): Q9 = 0x20000000 (Hamming weight 1) => W13 = 0x8035f61d
 *                      (exact 0x80 padding byte in byte 55, target-independent).
 *   For every free Q25 in [0, 2^32):
 *     C28 -> Q24, P14_2 -> Q23, C29 -> Q2, C26 -> Q3, C23 -> Q4, C20 -> Q5
 *     all resolve explicitly with zero rejection and zero target restrictions.
 *   The 3-step chain (C17, C18, C21) in u = Q6 - Q5 reduces modulo N = 2^32 - 1
 *   to lambda * u ≡ rhs (mod N) with lambda = 1 + 2^10 - 2^24 = 0xff000400,
 *   gcd(lambda, N) = 1 (lambda^-1 = 0xba21263e mod N). For Q18 near ~0, the top 4
 *   carry-noise values cover 91.60% of exact solutions. Then C27 -> Q8 explicitly,
 *   bit 29 of Q8^Q7 is checked (50% exact for Q9 = 0x20000000), followed by exact
 *   C24 verification and full 30-step RFC 1321 padded MD5 confirmation.
 *   On ARM64, the inner loop evaluates 4 independent Q25 streams in parallel
 *   using branchless NEON arithmetic with zero scalar transfers on non-hits.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread md5_1blk_padded_n30.c -o md5_1blk_padded_n30
 *
 * Usage:
 *   ./md5_1blk_padded_n30 --self-test
 *   ./md5_1blk_padded_n30 --target <32-hex-digest> [--threads 3] [--seed 0]
 */
#define _POSIX_C_SOURCE 200809L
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

static const uint32_t MD5_IV[4] = {
    0x67452301u, 0xefcdab89u, 0x98badcfeu, 0x10325476u
};

static const uint32_t MD5_K[64] = {
    0xd76aa478u, 0xe8c7b756u, 0x242070dbu, 0xc1bdceeeu,
    0xf57c0fafu, 0x4787c62au, 0xa8304613u, 0xfd469501u,
    0x698098d8u, 0x8b44f7afu, 0xffff5bb1u, 0x895cd7beu,
    0x6b901122u, 0xfd987193u, 0xa679438eu, 0x49b40821u,
    0xf61e2562u, 0xc040b340u, 0x265e5a51u, 0xe9b6c7aau,
    0xd62f105du, 0x02441453u, 0xd8a1e681u, 0xe7d3fbc8u,
    0x21e1cde6u, 0xc33707d6u, 0xf4d50d87u, 0x455a14edu,
    0xa9e3e905u, 0xfcefa3f8u, 0x676f02d9u, 0x8d2a4c8au,
    0xfffa3942u, 0x8771f681u, 0x6d9d6122u, 0xfde5380cu,
    0xa4beea44u, 0x4bdecfa9u, 0xf6bb4b60u, 0xbebfbc70u,
    0x289b7ec6u, 0xeaa127fau, 0xd4ef3085u, 0x04881d05u,
    0xd9d4d039u, 0xe6db99e5u, 0x1fa27cf8u, 0xc4ac5665u,
    0xf4292244u, 0x432aff97u, 0xab9423a7u, 0xfc93a039u,
    0x655b59c3u, 0x8f0ccc92u, 0xffeff47du, 0x85845dd1u,
    0x6fa87e4fu, 0xfe2ce6e0u, 0xa3014314u, 0x4e0811a1u,
    0xf7537e82u, 0xbd3af235u, 0x2ad7d2bbu, 0xeb86d391u
};

static const int MD5_S[64] = {
    7,12,17,22, 7,12,17,22, 7,12,17,22, 7,12,17,22,
    5, 9,14,20, 5, 9,14,20, 5, 9,14,20, 5, 9,14,20,
    4,11,16,23, 4,11,16,23, 4,11,16,23, 4,11,16,23,
    6,10,15,21, 6,10,15,21, 6,10,15,21, 6,10,15,21
};

static inline uint32_t rotl32(uint32_t x, int s) { return (x << s) | (x >> (32 - s)); }
static inline uint32_t rotr32(uint32_t x, int s) { return (x >> s) | (x << (32 - s)); }
static inline uint32_t F_fn(uint32_t x, uint32_t y, uint32_t z) { return (x & y) | (~x & z); }
static inline uint32_t G_fn(uint32_t x, uint32_t y, uint32_t z) { return (x & z) | (y & ~z); }

#define MOD_N 0xFFFFFFFFull
static inline uint32_t foldN(uint64_t x) {
    x = (x & MOD_N) + (x >> 32);
    x = (x & MOD_N) + (x >> 32);
    return (x == MOD_N) ? 0u : (uint32_t)x;
}
static inline uint32_t addN(uint32_t a, uint32_t b) {
    uint64_t s = (uint64_t)a + b;
    s = (s & MOD_N) + (s >> 32);
    return (s == MOD_N) ? 0u : (uint32_t)s;
}
static inline uint32_t subN(uint32_t a, uint32_t b) {
    return addN(a, (uint32_t)(MOD_N - b));
}
static inline uint32_t mulN(uint32_t a, uint32_t b) {
    return foldN((uint64_t)a * b);
}

static void md5_compress_n(const uint32_t M[16], int steps, uint32_t out[4]) {
    uint32_t a = MD5_IV[0], b = MD5_IV[1], c = MD5_IV[2], d = MD5_IV[3];
    for (int i = 0; i < steps; i++) {
        uint32_t f;
        int g;
        if (i < 16) { f = F_fn(b, c, d); g = i; }
        else if (i < 32) { f = G_fn(b, c, d); g = (5 * i + 1) & 15; }
        else if (i < 48) { f = b ^ c ^ d; g = (3 * i + 5) & 15; }
        else { f = c ^ (b | ~d); g = (7 * i) & 15; }
        uint32_t nb = b + rotl32(a + f + MD5_K[i] + M[g], MD5_S[i]);
        a = d; d = c; c = b; b = nb;
    }
    out[0] = a + MD5_IV[0];
    out[1] = b + MD5_IV[1];
    out[2] = c + MD5_IV[2];
    out[3] = d + MD5_IV[3];
}

static void md5_padded_n(const uint8_t *msg, size_t len, int steps, uint8_t digest[16]) {
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, len);
    buf[len] = 0x80u;
    size_t nblk = (len < 56) ? 1 : 2;
    uint64_t bitlen = (uint64_t)len * 8u;
    size_t off = nblk * 64 - 8;
    for (int i = 0; i < 8; i++) buf[off + i] = (uint8_t)(bitlen >> (8 * i));

    uint32_t cv[4] = { MD5_IV[0], MD5_IV[1], MD5_IV[2], MD5_IV[3] };
    for (size_t blk = 0; blk < nblk; blk++) {
        uint32_t M[16];
        for (int j = 0; j < 16; j++) {
            size_t p = blk * 64 + (size_t)j * 4;
            M[j] = (uint32_t)buf[p] | ((uint32_t)buf[p + 1] << 8)
                 | ((uint32_t)buf[p + 2] << 16) | ((uint32_t)buf[p + 3] << 24);
        }
        uint32_t a = cv[0], b = cv[1], c = cv[2], d = cv[3];
        for (int i = 0; i < steps; i++) {
            uint32_t f;
            int g;
            if (i < 16) { f = F_fn(b, c, d); g = i; }
            else if (i < 32) { f = G_fn(b, c, d); g = (5 * i + 1) & 15; }
            else if (i < 48) { f = b ^ c ^ d; g = (3 * i + 5) & 15; }
            else { f = c ^ (b | ~d); g = (7 * i) & 15; }
            uint32_t nb = b + rotl32(a + f + MD5_K[i] + M[g], MD5_S[i]);
            a = d; d = c; c = b; b = nb;
        }
        cv[0] += a; cv[1] += b; cv[2] += c; cv[3] += d;
    }
    for (int i = 0; i < 4; i++) {
        digest[4 * i + 0] = (uint8_t)(cv[i]);
        digest[4 * i + 1] = (uint8_t)(cv[i] >> 8);
        digest[4 * i + 2] = (uint8_t)(cv[i] >> 16);
        digest[4 * i + 3] = (uint8_t)(cv[i] >> 24);
    }
}

/* 40 independent (Q18, c) spaces near Q18 = 0xFFFFFFFF (all satisfy P15_2 exactly) */
typedef struct { uint32_t q18, c; } SpacePair;
#define NUM_SPACES 40
static const SpacePair SPACES[NUM_SPACES] = {
    { 0xffffffffu, 0x4870f7bcu }, { 0xffffffffu, 0x7ba42aefu },
    { 0xffffffffu, 0xaed75e22u }, { 0xffffffffu, 0xe20a9155u },
    { 0xfffffffeu, 0x153dc489u }, { 0xfffffffau, 0x37613c00u },
    { 0xfffffffau, 0x6a946f33u }, { 0xfffffffau, 0x9dc7a266u },
    { 0xfffffffau, 0xd0fad599u }, { 0xfffffff9u, 0x042e08cdu },
    { 0xfffffff5u, 0x5984b377u }, { 0xfffffff5u, 0x8cb7e6aau },
    { 0xfffffff5u, 0xbfeb19ddu }, { 0xfffffff5u, 0xf31e4d10u },
    { 0xfffffff4u, 0x26518044u }, { 0xfffffff0u, 0x4874f7bbu },
    { 0xfffffff0u, 0x7ba82aeeu }, { 0xfffffff0u, 0xaedb5e21u },
    { 0xfffffff0u, 0xe20e9154u }, { 0xffffffefu, 0x1541c488u },
    { 0xffffffebu, 0x37653bffu }, { 0xffffffebu, 0x6a986f32u },
    { 0xffffffebu, 0x9dcba265u }, { 0xffffffebu, 0xd0fed598u },
    { 0xffffffeau, 0x043208ccu }, { 0xffffffe6u, 0x5988b376u },
    { 0xffffffe6u, 0x8cbbe6a9u }, { 0xffffffe6u, 0xbfef19dcu },
    { 0xffffffe6u, 0xf3224d0fu }, { 0xffffffe5u, 0x26558043u },
    { 0xffffffe1u, 0x4878f7bau }, { 0xffffffe1u, 0x7bac2aedu },
    { 0xffffffe1u, 0xaedf5e20u }, { 0xffffffe1u, 0xe2129153u },
    { 0xffffffe0u, 0x1545c487u }, { 0xffffffdcu, 0x37693bfeu },
    { 0xffffffdcu, 0x6a9c6f31u }, { 0xffffffdcu, 0x9dcfa264u },
    { 0xffffffdcu, 0xd102d597u }, { 0xffffffdbu, 0x043608cbu }
};

#define LAM_INV 0xba21263eu
static const uint32_t NU4[4] = { 0x00000001u, 0xf8000200u, 0x00000000u, 0xf80001ffu };

typedef struct {
    uint32_t H[4];
    uint32_t TA, TB, TC, TD;
    uint32_t Q18, Q20;
    uint32_t Q0, Q1, Q9, Q11, Q12, W13;
    uint32_t c28_base;
    uint32_t c25_base;
    uint32_t c29_base;
    uint32_t c26_base;
    uint32_t c23_base;
    uint32_t c20_base;
    uint32_t c27_base;
    uint32_t A_const;
    uint32_t B_const;
    uint32_t C_const;
    uint32_t c24_const;
    uint32_t A_lam_inv;   /* (-(2^27 - 2^9) * LAM_INV) mod N */
    uint32_t u_const[4];  /* ((base_shift - nu[k]) * LAM_INV) mod N */
} SpaceCtx;

static void init_space_ctx(SpaceCtx *ctx, const uint32_t H[4], uint32_t q18, uint32_t c_val) {
    for (int i = 0; i < 4; i++) ctx->H[i] = H[i];
    ctx->TA = H[0] - MD5_IV[0];
    ctx->TB = H[1] - MD5_IV[1];
    ctx->TC = H[2] - MD5_IV[2];
    ctx->TD = H[3] - MD5_IV[3];
    ctx->Q18 = q18;
    ctx->Q20 = c_val;

    const uint32_t M = 0xFFFFFFFFu;
    ctx->Q11 = rotr32(0u - M, 22) - M - MD5_K[15];
    ctx->Q12 = 1u - MD5_K[14] - 440u;
    uint32_t C13 = rotr32(M - ctx->Q12, 12) - F_fn(ctx->Q12, ctx->Q11, M) - MD5_K[13];
    ctx->Q9  = 0x20000000u;
    ctx->W13 = C13 - ctx->Q9;

    uint32_t w0_19 = (0u - q18) - MD5_K[19];
    ctx->Q0 = MD5_IV[1] + rotl32(MD5_IV[0] + F_fn(MD5_IV[1], MD5_IV[2], MD5_IV[3]) + MD5_K[0] + w0_19, 7);
    uint32_t w1_16 = rotr32(M, 5) - ctx->Q12 - MD5_K[16];
    ctx->Q1 = ctx->Q0 + rotl32(MD5_IV[3] + F_fn(ctx->Q0, MD5_IV[1], MD5_IV[2]) + MD5_K[1] + w1_16, 12);

    ctx->c28_base = rotr32(ctx->TC - ctx->TD, 5) - MD5_K[28] - ctx->W13;
    ctx->c25_base = c_val + MD5_K[25] + 440u;
    ctx->c29_base = rotr32(ctx->TB - ctx->TC, 9) - G_fn(ctx->TC, ctx->TD, ctx->TA) - MD5_K[29]
                  + MD5_IV[2] + F_fn(ctx->Q1, ctx->Q0, MD5_IV[1]) + MD5_K[2];
    ctx->c26_base = 0u - MD5_K[26] + MD5_IV[1] + MD5_K[3];
    ctx->c23_base = 0u - q18 - MD5_K[23] + ctx->Q0 + MD5_K[4];
    uint32_t w5_20 = rotr32(c_val - q18, 5) - M - q18 - MD5_K[20];
    ctx->c20_base = w5_20 + ctx->Q1 + MD5_K[5];
    ctx->c27_base = rotr32(ctx->TD - ctx->TA, 20) - MD5_K[27] + MD5_K[8];

    ctx->A_const   = 0u - MD5_K[6] + MD5_K[17] - 2u;
    ctx->B_const   = rotr32(ctx->Q11 + 1u, 22) - ctx->Q9 - MD5_K[11] + MD5_K[18] - 2u;
    ctx->C_const   = rotr32(~ctx->Q9, 17) - MD5_K[10] + (c_val & q18) + MD5_K[21];
    ctx->c24_const = 0u - c_val - MD5_K[24] + MD5_K[9];

    uint32_t q18p1_N = foldN((uint64_t)q18 + 1ull);
    uint32_t t18 = mulN(1u << 18, q18p1_N);
    uint32_t bs = subN(subN(t18, foldN(ctx->B_const)), 1u);
    uint32_t coeff_A = subN(0u, (1u << 27) - (1u << 9));
    ctx->A_lam_inv = mulN(coeff_A, LAM_INV);
    for (int k = 0; k < 4; k++) {
        ctx->u_const[k] = mulN(subN(bs, NU4[k]), LAM_INV);
    }
}

static int reconstruct_and_verify(const SpaceCtx *ctx,
                                  uint32_t Q2, uint32_t Q3, uint32_t Q4, uint32_t Q5,
                                  uint32_t Q6, uint32_t Q7, uint32_t Q8,
                                  uint8_t msg_out[55]) {
    uint32_t q[20];
    q[0] = MD5_IV[0]; q[1] = MD5_IV[3]; q[2] = MD5_IV[2]; q[3] = MD5_IV[1];
    q[4 + 0] = ctx->Q0;  q[4 + 1] = ctx->Q1;  q[4 + 2] = Q2;         q[4 + 3] = Q3;
    q[4 + 4] = Q4;       q[4 + 5] = Q5;       q[4 + 6] = Q6;         q[4 + 7] = Q7;
    q[4 + 8] = Q8;       q[4 + 9] = ctx->Q9;  q[4 + 10] = 0xFFFFFFFFu; q[4 + 11] = ctx->Q11;
    q[4 + 12] = ctx->Q12; q[4 + 13] = 0xFFFFFFFFu; q[4 + 14] = 0xFFFFFFFFu; q[4 + 15] = 0u;

    uint32_t M[16];
    for (int i = 0; i < 16; i++) {
        M[i] = rotr32(q[i + 4] - q[i + 3], MD5_S[i]) - q[i]
             - F_fn(q[i + 3], q[i + 2], q[i + 1]) - MD5_K[i];
    }
    if (M[15] != 0u || M[14] != 440u || (M[13] >> 24) != 0x80u) return 0;

    uint32_t got[4];
    md5_compress_n(M, 30, got);
    if (got[0] != ctx->H[0] || got[1] != ctx->H[1] || got[2] != ctx->H[2] || got[3] != ctx->H[3])
        return 0;

    for (int i = 0; i < 13; i++) {
        msg_out[4 * i + 0] = (uint8_t)(M[i]);
        msg_out[4 * i + 1] = (uint8_t)(M[i] >> 8);
        msg_out[4 * i + 2] = (uint8_t)(M[i] >> 16);
        msg_out[4 * i + 3] = (uint8_t)(M[i] >> 24);
    }
    msg_out[52] = (uint8_t)(M[13]);
    msg_out[53] = (uint8_t)(M[13] >> 8);
    msg_out[54] = (uint8_t)(M[13] >> 16);

    uint8_t dig[16], want[16];
    md5_padded_n(msg_out, 55, 30, dig);
    for (int i = 0; i < 4; i++) {
        want[4 * i + 0] = (uint8_t)(ctx->H[i]);
        want[4 * i + 1] = (uint8_t)(ctx->H[i] >> 8);
        want[4 * i + 2] = (uint8_t)(ctx->H[i] >> 16);
        want[4 * i + 3] = (uint8_t)(ctx->H[i] >> 24);
    }
    return memcmp(dig, want, 16) == 0;
}

/* Exact scalar evaluation for one Q25 (used for hit confirmation & non-NEON fallback) */
static int eval_one_q25_scalar(const SpaceCtx *ctx, uint32_t q25,
                               uint64_t *c24_cnt, uint8_t msg_out[55]) {
    uint32_t Q24 = ctx->c28_base - G_fn(ctx->TD, ctx->TA, q25);
    uint32_t Q23 = rotr32(q25 - Q24, 9) - ctx->c25_base;
    uint32_t Q2  = ctx->Q1 + rotl32(ctx->c29_base - q25, 17);
    uint32_t w3  = rotr32(ctx->TA - q25, 14) - G_fn(q25, Q24, Q23);
    uint32_t Q3  = Q2 + rotl32(w3 + ctx->c26_base + F_fn(Q2, ctx->Q1, ctx->Q0), 22);
    uint32_t Q4  = Q3 + rotl32(rotr32(Q23, 20) + ctx->c23_base + F_fn(Q3, Q2, ctx->Q1), 7);
    uint32_t Q5  = Q4 + rotl32(ctx->c20_base + F_fn(Q4, Q3, Q2), 12);

    uint32_t A   = ctx->A_const - Q2 - F_fn(Q5, Q4, Q3);
    uint32_t C_u = ctx->C_const - Q5;

    uint32_t w8_27_q4 = ctx->c27_base - Q23 - G_fn(ctx->TA, q25, Q24) + Q4;
    uint32_t w9_24_k9 = rotr32(Q24 - Q23, 5) + ctx->c24_const - (Q23 & ctx->Q20);

    uint32_t u0 = addN(mulN(foldN(C_u), LAM_INV), mulN(foldN(A), ctx->A_lam_inv));
    for (int k = 0; k < 4; k++) {
        uint32_t u   = addN(u0, ctx->u_const[k]);
        uint32_t q17 = rotl32(rotr32(u, 17) + A, 9) - 1u;
        uint32_t q7  = ctx->B_const - rotr32(ctx->Q18 - q17, 14);
        if ((uint32_t)(u + q7 - q17) != C_u) continue;
        uint32_t Q6  = u + Q5;
        uint32_t Q8  = q7 + rotl32(w8_27_q4 + F_fn(q7, Q6, Q5), 7);
        if (((Q8 ^ q7) & 0x20000000u) != 0u) continue;
        if (c24_cnt) (*c24_cnt)++;
        uint32_t rhs = rotr32(ctx->Q9 - Q8, 12) - Q5 - F_fn(Q8, q7, Q6);
        if (rhs == w9_24_k9) {
            if (reconstruct_and_verify(ctx, Q2, Q3, Q4, Q5, Q6, q7, Q8, msg_out))
                return 1;
        }
    }
    return 0;
}

#if USE_NEON
#define VROTL(x, s) vorrq_u32(vshlq_n_u32((x), (s)), vshrq_n_u32((x), 32 - (s)))
#define VROTR(x, s) vorrq_u32(vshrq_n_u32((x), (s)), vshlq_n_u32((x), 32 - (s)))
static inline uint32x4_t vF(uint32x4_t x, uint32x4_t y, uint32x4_t z) {
    return vbslq_u32(x, y, z);
}
static inline uint32x4_t vG(uint32x4_t x, uint32x4_t y, uint32x4_t z) {
    return vbslq_u32(z, x, y);
}
static inline uint32x4_t vaddN(uint32x4_t a, uint32x4_t b) {
    uint32x4_t s = vaddq_u32(a, b);
    uint32x4_t c = vcltq_u32(s, a);
    uint32x4_t r = vsubq_u32(s, c);
    uint32x4_t m = vceqq_u32(r, vdupq_n_u32(0xFFFFFFFFu));
    return vbicq_u32(r, m);
}
static inline uint32x4_t vmulN_c(uint32x4_t x, uint32x2_t clo, uint32x4_t chi) {
    uint64x2_t p0 = vmull_u32(vget_low_u32(x), clo);
    uint64x2_t p1 = vmull_high_u32(x, chi);
    uint32x4_t lo = vuzp1q_u32(vreinterpretq_u32_u64(p0), vreinterpretq_u32_u64(p1));
    uint32x4_t hi = vuzp2q_u32(vreinterpretq_u32_u64(p0), vreinterpretq_u32_u64(p1));
    return vaddN(lo, hi);
}
#endif

typedef struct {
    const SpaceCtx *ctx;
    int tid;
    int nthreads;
    uint32_t start_off;
    uint64_t q25_limit;
    atomic_int *found;
    atomic_uint_fast64_t *q25_done;
    pthread_mutex_t *mu;
    uint8_t *msg_out;
    uint32_t *hit_q25;
} WorkerArg;

static void *worker_fn(void *argp) {
    WorkerArg *wa = (WorkerArg *)argp;
    const SpaceCtx *ctx = wa->ctx;
    uint8_t local_msg[55];
    uint64_t local_q25 = 0;

    uint64_t per_thread = wa->q25_limit / (uint64_t)wa->nthreads;
    uint32_t stride = (uint32_t)wa->nthreads;

#if USE_NEON
    const uint32x4_t vTA = vdupq_n_u32(ctx->TA);
    const uint32x4_t vTD = vdupq_n_u32(ctx->TD);
    const uint32x4_t vQ0 = vdupq_n_u32(ctx->Q0);
    const uint32x4_t vQ1 = vdupq_n_u32(ctx->Q1);
    const uint32x4_t vQ9 = vdupq_n_u32(ctx->Q9);
    const uint32x4_t vQ18 = vdupq_n_u32(ctx->Q18);
    const uint32x4_t vQ20 = vdupq_n_u32(ctx->Q20);
    const uint32x4_t vc28 = vdupq_n_u32(ctx->c28_base);
    const uint32x4_t vc25 = vdupq_n_u32(ctx->c25_base);
    const uint32x4_t vc29 = vdupq_n_u32(ctx->c29_base);
    const uint32x4_t vc26 = vdupq_n_u32(ctx->c26_base);
    const uint32x4_t vc23 = vdupq_n_u32(ctx->c23_base);
    const uint32x4_t vc20 = vdupq_n_u32(ctx->c20_base);
    const uint32x4_t vc27 = vdupq_n_u32(ctx->c27_base);
    const uint32x4_t vc24 = vdupq_n_u32(ctx->c24_const);
    const uint32x4_t vAc  = vdupq_n_u32(ctx->A_const);
    const uint32x4_t vBc  = vdupq_n_u32(ctx->B_const);
    const uint32x4_t vCc  = vdupq_n_u32(ctx->C_const);
    const uint32x4_t vones = vdupq_n_u32(1u);
    const uint32x4_t vzero = vdupq_n_u32(0u);
    const uint32x4_t vbit29 = vdupq_n_u32(0x20000000u);
    const uint32x2_t vlam_lo = vdup_n_u32(LAM_INV);
    const uint32x4_t vlam_hi = vdupq_n_u32(LAM_INV);
    const uint32x2_t valam_lo = vdup_n_u32(ctx->A_lam_inv);
    const uint32x4_t valam_hi = vdupq_n_u32(ctx->A_lam_inv);
    const uint32x4_t vuc0 = vdupq_n_u32(ctx->u_const[0]);
    const uint32x4_t vuc1 = vdupq_n_u32(ctx->u_const[1]);
    const uint32x4_t vuc2 = vdupq_n_u32(ctx->u_const[2]);
    const uint32x4_t vuc3 = vdupq_n_u32(ctx->u_const[3]);

    uint32_t q_init[4] = {
        wa->start_off + (uint32_t)wa->tid + 0u * stride,
        wa->start_off + (uint32_t)wa->tid + 1u * stride,
        wa->start_off + (uint32_t)wa->tid + 2u * stride,
        wa->start_off + (uint32_t)wa->tid + 3u * stride
    };
    uint32x4_t vq25 = vld1q_u32(q_init);
    const uint32x4_t vstep = vdupq_n_u32(4u * stride);

    uint64_t nvec = per_thread >> 2;
    uint32x4_t vany = vzero;
    uint32x4_t vbatch_start = vq25;

    for (uint64_t it = 0; it < nvec; it++) {
        uint32x4_t vq24 = vsubq_u32(vc28, vG(vTD, vTA, vq25));
        uint32x4_t vq23 = vsubq_u32(VROTR(vsubq_u32(vq25, vq24), 9), vc25);
        uint32x4_t vq2  = vaddq_u32(vQ1, VROTL(vsubq_u32(vc29, vq25), 17));
        uint32x4_t vw3  = vsubq_u32(VROTR(vsubq_u32(vTA, vq25), 14), vG(vq25, vq24, vq23));
        uint32x4_t vq3  = vaddq_u32(vq2, VROTL(vaddq_u32(vaddq_u32(vw3, vc26), vF(vq2, vQ1, vQ0)), 22));
        uint32x4_t vq4  = vaddq_u32(vq3, VROTL(vaddq_u32(vaddq_u32(VROTR(vq23, 20), vc23), vF(vq3, vq2, vQ1)), 7));
        uint32x4_t vq5  = vaddq_u32(vq4, VROTL(vaddq_u32(vc20, vF(vq4, vq3, vq2)), 12));

        uint32x4_t vA   = vsubq_u32(vsubq_u32(vAc, vq2), vF(vq5, vq4, vq3));
        uint32x4_t vCu  = vsubq_u32(vCc, vq5);
        uint32x4_t vw8  = vaddq_u32(vsubq_u32(vsubq_u32(vc27, vq23), vG(vTA, vq25, vq24)), vq4);
        uint32x4_t vw9  = vsubq_u32(vaddq_u32(VROTR(vsubq_u32(vq24, vq23), 5), vc24), vandq_u32(vq23, vQ20));

        uint32x4_t vu0  = vaddN(vmulN_c(vCu, vlam_lo, vlam_hi), vmulN_c(vA, valam_lo, valam_hi));

#define CHECK_NU(VUC) do { \
        uint32x4_t vu   = vaddN(vu0, (VUC)); \
        uint32x4_t vq17 = vsubq_u32(VROTL(vaddq_u32(VROTR(vu, 17), vA), 9), vones); \
        uint32x4_t vq7  = vsubq_u32(vBc, VROTR(vsubq_u32(vQ18, vq17), 14)); \
        uint32x4_t vc21 = vceqq_u32(vsubq_u32(vaddq_u32(vu, vq7), vq17), vCu); \
        uint32x4_t vq6  = vaddq_u32(vu, vq5); \
        uint32x4_t vq8  = vaddq_u32(vq7, VROTL(vaddq_u32(vw8, vF(vq7, vq6, vq5)), 7)); \
        uint32x4_t vb29 = vceqq_u32(vandq_u32(veorq_u32(vq8, vq7), vbit29), vzero); \
        uint32x4_t vrhs = vsubq_u32(vsubq_u32(VROTR(vsubq_u32(vQ9, vq8), 12), vq5), vF(vq8, vq7, vq6)); \
        uint32x4_t vhc  = vceqq_u32(vrhs, vw9); \
        vany = vorrq_u32(vany, vandq_u32(vandq_u32(vc21, vb29), vhc)); \
    } while (0)

        CHECK_NU(vuc0);
        CHECK_NU(vuc1);
        CHECK_NU(vuc2);
        CHECK_NU(vuc3);
#undef CHECK_NU

        vq25 = vaddq_u32(vq25, vstep);
        local_q25 += 4;

        /* Check accumulator once every 16 vector iterations (64 Q25s) */
        if ((it & 15u) == 15u) {
            if (vmaxvq_u32(vany) != 0u) {
                /* Replay the 64 Q25s in scalar to extract and verify the hit */
                uint32_t bs[4];
                vst1q_u32(bs, vbatch_start);
                for (int r = 0; r < 16; r++) {
                    for (int lane = 0; lane < 4; lane++) {
                        uint32_t cand_q25 = bs[lane] + (uint32_t)r * 4u * stride;
                        if (eval_one_q25_scalar(ctx, cand_q25, NULL, local_msg)) {
                            pthread_mutex_lock(wa->mu);
                            if (!atomic_load(wa->found)) {
                                memcpy(wa->msg_out, local_msg, 55);
                                *wa->hit_q25 = cand_q25;
                                atomic_store(wa->found, 1);
                            }
                            pthread_mutex_unlock(wa->mu);
                            goto done;
                        }
                    }
                }
                vany = vzero;
            }
            vbatch_start = vq25;
            if ((it & 0x3FFFu) == 0x3FFFu) {
                if (atomic_load_explicit(wa->found, memory_order_relaxed)) break;
            }
        }
    }
#else
    uint32_t q25 = wa->start_off + (uint32_t)wa->tid;
    for (uint64_t it = 0; it < per_thread; it++, q25 += stride) {
        if ((it & 0x3FFFu) == 0u) {
            if (atomic_load_explicit(wa->found, memory_order_relaxed)) break;
        }
        local_q25++;
        if (eval_one_q25_scalar(ctx, q25, NULL, local_msg)) {
            pthread_mutex_lock(wa->mu);
            if (!atomic_load(wa->found)) {
                memcpy(wa->msg_out, local_msg, 55);
                *wa->hit_q25 = q25;
                atomic_store(wa->found, 1);
            }
            pthread_mutex_unlock(wa->mu);
            goto done;
        }
    }
#endif

done:
    atomic_fetch_add(wa->q25_done, local_q25);
    return NULL;
}

static int parse_hex16(const char *hex, uint32_t H[4]) {
    if (strlen(hex) != 32) return 0;
    uint8_t b[16];
    for (int i = 0; i < 16; i++) {
        unsigned v;
        if (sscanf(hex + 2 * i, "%2x", &v) != 1) return 0;
        b[i] = (uint8_t)v;
    }
    for (int i = 0; i < 4; i++) {
        H[i] = (uint32_t)b[4 * i] | ((uint32_t)b[4 * i + 1] << 8)
             | ((uint32_t)b[4 * i + 2] << 16) | ((uint32_t)b[4 * i + 3] << 24);
    }
    return 1;
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int self_test(void) {
    static const struct { const char *msg; const char *hex; } vecs[] = {
        { "", "d41d8cd98f00b204e9800998ecf8427e" },
        { "a", "0cc175b9c0f1b6a831c399e269772661" },
        { "abc", "900150983cd24fb0d6963f7d28e17f72" },
        { "message digest", "f96b697d7cb7938d525a2f31aaf161d0" },
        { "abcdefghijklmnopqrstuvwxyz", "c3fcd3d76192e4007dfb496cca67e13b" }
    };
    for (size_t i = 0; i < sizeof(vecs) / sizeof(vecs[0]); i++) {
        uint8_t dig[16];
        char got[33];
        md5_padded_n((const uint8_t *)vecs[i].msg, strlen(vecs[i].msg), 64, dig);
        for (int j = 0; j < 16; j++) snprintf(got + 2 * j, 3, "%02x", dig[j]);
        if (strcmp(got, vecs[i].hex) != 0) {
            fprintf(stderr, "SELF-TEST FAIL: RFC 1321 '%s'\n", vecs[i].msg);
            return 1;
        }
    }

    for (int i = 0; i < NUM_SPACES; i++) {
        uint32_t q18 = SPACES[i].q18, c = SPACES[i].c;
        if ((uint32_t)(rotr32(0u - c, 14) - q18 - c - MD5_K[22]) != 0u) {
            fprintf(stderr, "SELF-TEST FAIL: space %d P15_2\n", i);
            return 1;
        }
    }

    uint32_t lam = foldN((1ull + (1ull << 10) + MOD_N - (1ull << 24)));
    if (mulN(lam, LAM_INV) != 1u) {
        fprintf(stderr, "SELF-TEST FAIL: lambda inverse\n");
        return 1;
    }

    /* Verify scalar yield & measure 1-thread throughput on 1<<20 Q25s */
    uint32_t H[4] = { 0x11223344u, 0x55667788u, 0x99aabbcdu, 0xdeadbeefu };
    SpaceCtx ctx;
    init_space_ctx(&ctx, H, SPACES[0].q18, SPACES[0].c);
    uint64_t sc_c24 = 0;
    uint8_t tmp[55];
    for (uint32_t q = 0; q < 100000u; q++) eval_one_q25_scalar(&ctx, q * 2654435761u, &sc_c24, tmp);
    double yield = (double)sc_c24 / 100000.0;
    if (yield < 0.40 || yield > 0.52) {
        fprintf(stderr, "SELF-TEST FAIL: unexpected C24 yield %.4f (want ~0.458)\n", yield);
        return 1;
    }

    double t0 = now_sec();
    atomic_int found = 0;
    atomic_uint_fast64_t q25_done = 0;
    pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
    uint32_t hit_q25 = 0;
    WorkerArg wa = { &ctx, 0, 1, 0, 1ull << 24, &found, &q25_done, &mu, tmp, &hit_q25 };
    worker_fn(&wa);
    double el = now_sec() - t0;
    double qrate = (double)atomic_load(&q25_done) / (el * 1e6);
    printf("SELF-TEST PASS (RFC 1321 5/5, %d spaces, yield=%.4f c24/Q25, NEON=%d, 1T=%.1fM Q25/s = %.1fM c24/s)\n",
           NUM_SPACES, yield, USE_NEON, qrate, qrate * yield);
    return 0;
}

int main(int argc, char **argv) {
    const char *target_hex = NULL;
    int nthreads = 3;
    uint32_t seed = 0;
    int max_spaces = NUM_SPACES;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) return self_test();
        else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) seed = (uint32_t)strtoul(argv[++i], NULL, 0);
        else if (strcmp(argv[i], "--max-spaces") == 0 && i + 1 < argc) max_spaces = atoi(argv[++i]);
    }
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <32-hex> [--threads T] [--seed S]\n", argv[0]);
        return 2;
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 64) nthreads = 64;
    if (max_spaces > NUM_SPACES) max_spaces = NUM_SPACES;

    uint32_t H[4];
    if (!parse_hex16(target_hex, H)) {
        fprintf(stderr, "Invalid 32-hex target: %s\n", target_hex);
        return 2;
    }

    double t0 = now_sec();
    uint64_t tot_q25 = 0;
    uint8_t msg_out[55];
    uint32_t hit_q25 = 0;
    int hit_space = -1;

    for (int sp_i = 0; sp_i < max_spaces; sp_i++) {
        int idx = (int)((seed + (uint32_t)sp_i) % (uint32_t)NUM_SPACES);
        SpaceCtx ctx;
        init_space_ctx(&ctx, H, SPACES[idx].q18, SPACES[idx].c);

        atomic_int found = 0;
        atomic_uint_fast64_t q25_done = 0;
        pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
        pthread_t th[64];
        WorkerArg args[64];

        for (int t = 0; t < nthreads; t++) {
            args[t].ctx = &ctx;
            args[t].tid = t;
            args[t].nthreads = nthreads;
            args[t].start_off = seed * 0x9e3779b9u;
            args[t].q25_limit = 1ull << 32;
            args[t].found = &found;
            args[t].q25_done = &q25_done;
            args[t].mu = &mu;
            args[t].msg_out = msg_out;
            args[t].hit_q25 = &hit_q25;
            pthread_create(&th[t], NULL, worker_fn, &args[t]);
        }
        for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
        pthread_mutex_destroy(&mu);

        tot_q25 += atomic_load(&q25_done);
        if (atomic_load(&found)) {
            hit_space = idx;
            break;
        }
        double el = now_sec() - t0;
        fprintf(stderr, "[space %d/%d done] elapsed=%.2fs q25=%llu (%.1fM Q25/s)\n",
                sp_i + 1, max_spaces, el, (unsigned long long)tot_q25,
                (double)tot_q25 / (el * 1e6));
    }

    double el = now_sec() - t0;
    if (hit_space < 0) {
        fprintf(stderr, "NO HIT after %.2fs (%llu Q25s)\n", el, (unsigned long long)tot_q25);
        return 1;
    }

    uint8_t d30[16], d29[16], d31[16], dflip[16], flipped[55];
    md5_padded_n(msg_out, 55, 30, d30);
    md5_padded_n(msg_out, 55, 29, d29);
    md5_padded_n(msg_out, 55, 31, d31);
    memcpy(flipped, msg_out, 55);
    flipped[0] ^= 1u;
    md5_padded_n(flipped, 55, 30, dflip);

    printf("HIT target=%s space=%d q18=%08x c=%08x q25=%08x time=%.3fs threads=%d q25_tot=%llu rate=%.1fM_Q25/s\n",
           target_hex, hit_space, SPACES[hit_space].q18, SPACES[hit_space].c, hit_q25,
           el, nthreads, (unsigned long long)tot_q25, (double)tot_q25 / (el * 1e6));
    printf("MESSAGE_HEX=");
    for (int i = 0; i < 55; i++) printf("%02x", msg_out[i]);
    printf("\n");
    printf("CONTROLS n29_diff=%d n31_diff=%d flip_diff=%d\n",
           memcmp(d29, d30, 16) != 0, memcmp(d31, d30, 16) != 0, memcmp(dflip, d30, 16) != 0);
    return 0;
}
