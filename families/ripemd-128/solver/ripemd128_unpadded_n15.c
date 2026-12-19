/*
 * ripemd128_unpadded_n15.c — Standalone CPU solver for unpadded (64-byte
 * compression-function) 15-step-per-branch (30/128 total steps, 23.44%)
 * RIPEMD-128 preimages for arbitrary 128-bit targets.
 *
 * Algebraic construction (100% target-independent):
 *   Left branch L_0..L_14 (f = XOR), Right branch R_0..R_14 (f = G).
 *   Bindings (11 hard bindings -> +32 bits of freedom for every target):
 *     R0 = R1 = R2 = R5 = R6 = R9 = R10 = R11 = 0,
 *     R3 = R7 = 0xffffffff, L13 = 0.
 *   Outer space selector varies L1 (starting from L1 = 0xffffffff), fixing
 *   M0, M1, M2, M4, M5, M6, M7, M8, M11, M14, M15, R8, R12 = D0, L12 = D1,
 *   L0, L2 directly. M12 is 1-sided (only in L12) and completely free.
 *   For every free M3 in [0, 2^32):
 *     R14, L11 = D2 - R14, and L3..L8 resolve explicitly.
 *     Because SL[9] == SR[4] == 13, equating M9 across L9 and R4 yields
 *       R4 = L9 + rotl32(KR0 - L5 - (L8 ^ L7 ^ L6), 13) + off,
 *     with exactly 4 carry offsets off in {0, +1, -2^13, 1 - 2^13} (100% cover).
 *     Equating M13 across R8 and L13 = 0 cancels L9 identically, giving L10
 *     explicitly in 1 XOR; L11 then gives L9 = L10 ^ X in 1 XOR, achieving an
 *     exact yield of 1.000 valid M13 candidates per M3. Only T3 (L14 + R13 == D3)
 *     remains unchecked (2^32 work, solved in seconds on CPU).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread ripemd128_unpadded_n15.c -o ripemd128_unpadded_n15
 *
 * Usage:
 *   ./ripemd128_unpadded_n15 --self-test
 *   ./ripemd128_unpadded_n15 --target <32-hex-digest> [--threads 3] [--max-spaces 16]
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

static const uint32_t RMD_IV[4] = {
    0x67452301u, 0xefcdab89u, 0x98badcfeu, 0x10325476u
};
static const int RL[64] = {
    0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,
    7,4,13,1,10,6,15,3,12,0,9,5,2,14,11,8,
    3,10,14,4,9,15,8,1,2,7,0,6,13,11,5,12,
    1,9,11,10,0,8,12,4,13,3,7,15,14,5,6,2
};
static const int RR[64] = {
    5,14,7,0,9,2,11,4,13,6,15,8,1,10,3,12,
    6,11,3,7,0,13,5,10,14,15,8,12,4,9,1,2,
    15,5,1,3,7,14,6,9,11,8,12,2,10,0,4,13,
    8,6,4,1,3,11,15,0,5,12,2,13,9,7,10,14
};
static const int SL[64] = {
    11,14,15,12,5,8,7,9,11,13,14,15,6,7,9,8,
    7,6,8,13,11,9,7,15,7,12,15,9,11,7,13,12,
    11,13,6,7,14,9,13,15,14,8,13,6,5,12,7,5,
    11,12,14,15,14,15,9,8,9,14,5,6,8,6,5,12
};
static const int SR[64] = {
    8,9,9,11,13,15,15,5,7,7,8,11,14,14,12,6,
    9,13,15,7,12,8,9,11,7,7,12,7,6,15,13,11,
    9,7,15,11,8,6,6,14,12,13,5,14,13,13,7,5,
    15,5,8,11,14,14,6,14,6,9,12,9,12,5,15,8
};
static const uint32_t KL[4] = { 0x00000000u, 0x5a827999u, 0x6ed9eba1u, 0x8f1bbcdcu };
static const uint32_t KR[4] = { 0x50a28be6u, 0x5c4dd124u, 0x6d703ef3u, 0x00000000u };

static inline uint32_t rotl32(uint32_t x, int s) { return (x << s) | (x >> (32 - s)); }
static inline uint32_t rotr32(uint32_t x, int s) { return (x >> s) | (x << (32 - s)); }
static inline uint32_t f_rmd(int rnd, uint32_t x, uint32_t y, uint32_t z) {
    if (rnd == 0) return x ^ y ^ z;
    if (rnd == 1) return (x & y) | (~x & z);
    if (rnd == 2) return (x | ~y) ^ z;
    return (x & z) | (y & ~z);
}

static void ripemd128_compress_n(const uint32_t m[16], int steps, uint32_t h_in[4], uint32_t h_out[4]) {
    uint32_t a = h_in[0], b = h_in[1], c = h_in[2], d = h_in[3];
    uint32_t aa = h_in[0], bb = h_in[1], cc = h_in[2], dd = h_in[3];
    int n = (steps > 64) ? 64 : steps;
    for (int i = 0; i < n; i++) {
        int rnd = i >> 4;
        uint32_t t = rotl32(a + f_rmd(rnd, b, c, d) + m[RL[i]] + KL[rnd], SL[i]);
        a = d; d = c; c = b; b = t;
        uint32_t tt = rotl32(aa + f_rmd(3 - rnd, bb, cc, dd) + m[RR[i]] + KR[rnd], SR[i]);
        aa = dd; dd = cc; cc = bb; bb = tt;
    }
    h_out[0] = h_in[1] + c + dd;
    h_out[1] = h_in[2] + d + aa;
    h_out[2] = h_in[3] + a + bb;
    h_out[3] = h_in[0] + b + cc;
}

static void ripemd128_unpadded_bytes(const uint8_t block[64], int steps, uint8_t out[16]) {
    uint32_t m[16], h_in[4], h_out[4];
    for (int i = 0; i < 16; i++) {
        m[i] = (uint32_t)block[4*i] | ((uint32_t)block[4*i+1] << 8) |
               ((uint32_t)block[4*i+2] << 16) | ((uint32_t)block[4*i+3] << 24);
    }
    memcpy(h_in, RMD_IV, sizeof(h_in));
    ripemd128_compress_n(m, steps, h_in, h_out);
    for (int i = 0; i < 4; i++) {
        out[4*i+0] = (uint8_t)(h_out[i] & 0xffu);
        out[4*i+1] = (uint8_t)((h_out[i] >> 8) & 0xffu);
        out[4*i+2] = (uint8_t)((h_out[i] >> 16) & 0xffu);
        out[4*i+3] = (uint8_t)((h_out[i] >> 24) & 0xffu);
    }
}

static void ripemd128_padded_full(const uint8_t *msg, size_t len, uint8_t out[16]) {
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, len);
    buf[len] = 0x80u;
    size_t nblk = (len < 56) ? 1 : 2;
    uint64_t bitlen = (uint64_t)len * 8u;
    size_t off = nblk * 64 - 8;
    for (int i = 0; i < 8; i++) buf[off + i] = (uint8_t)(bitlen >> (8 * i));
    uint32_t h[4], h_next[4];
    memcpy(h, RMD_IV, sizeof(h));
    for (size_t blk = 0; blk < nblk; blk++) {
        uint32_t m[16];
        for (int i = 0; i < 16; i++) {
            size_t p = blk * 64 + (size_t)i * 4;
            m[i] = (uint32_t)buf[p] | ((uint32_t)buf[p+1] << 8) |
                   ((uint32_t)buf[p+2] << 16) | ((uint32_t)buf[p+3] << 24);
        }
        ripemd128_compress_n(m, 64, h, h_next);
        memcpy(h, h_next, sizeof(h));
    }
    for (int i = 0; i < 4; i++) {
        out[4*i+0] = (uint8_t)(h[i] & 0xffu);
        out[4*i+1] = (uint8_t)((h[i] >> 8) & 0xffu);
        out[4*i+2] = (uint8_t)((h[i] >> 16) & 0xffu);
        out[4*i+3] = (uint8_t)((h[i] >> 24) & 0xffu);
    }
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static int parse_hex16(const char *s, uint8_t out[16]) {
    if (strlen(s) != 32) return 0;
    for (int i = 0; i < 16; i++) {
        unsigned v = 0;
        for (int j = 0; j < 2; j++) {
            char c = s[2*i + j];
            v <<= 4;
            if (c >= '0' && c <= '9') v |= (unsigned)(c - '0');
            else if (c >= 'a' && c <= 'f') v |= (unsigned)(c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') v |= (unsigned)(c - 'A' + 10);
            else return 0;
        }
        out[i] = (uint8_t)v;
    }
    return 1;
}

/* Precomputed constants for a given (target, L1) space */
typedef struct {
    uint32_t T[4];
    uint32_t D0, D1, D2, D3;
    uint32_t M0, M1, M2, M4, M5, M6, M7, M8, M11, M14, M15;
    uint32_t L0, L1, L2, R8;
    uint32_t K_d0, K_L3, K_L4, K_L5, K_L6, K_r8;
} SpaceCtx;

static void init_space(SpaceCtx *ctx, const uint32_t T[4], uint32_t L1) {
    const uint32_t KR0 = KR[0];
    const uint32_t M = 0xffffffffu;
    memcpy(ctx->T, T, sizeof(ctx->T));
    ctx->D0 = T[0] - RMD_IV[1];
    ctx->D1 = T[1] - RMD_IV[2];
    ctx->D2 = T[2] - RMD_IV[3];
    ctx->D3 = T[3] - RMD_IV[0];

    ctx->M5  = 0u - RMD_IV[0] - f_rmd(3, RMD_IV[1], RMD_IV[2], RMD_IV[3]) - KR0;
    ctx->M14 = 0u - RMD_IV[3] - f_rmd(3, 0u, RMD_IV[1], RMD_IV[2]) - KR0;
    ctx->M7  = 0u - RMD_IV[2] - f_rmd(3, 0u, 0u, RMD_IV[1]) - KR0;
    ctx->M0  = rotr32(M, 11) - RMD_IV[1] - f_rmd(3, 0u, 0u, 0u) - KR0;
    ctx->M2  = 0u - M - KR0;
    ctx->M11 = 0u - KR0;
    ctx->M4  = rotr32(M, 5) - M - KR0;
    ctx->M6  = 0u - M - KR0;
    ctx->M15 = 0u - KR0;
    ctx->M8  = 0u - M - KR0;

    ctx->L0  = rotl32(RMD_IV[0] + (RMD_IV[1] ^ RMD_IV[2] ^ RMD_IV[3]) + ctx->M0, 11);
    ctx->L1  = L1;
    ctx->M1  = rotr32(L1, 14) - RMD_IV[3] - (ctx->L0 ^ RMD_IV[1] ^ RMD_IV[2]);
    ctx->R8  = rotr32(ctx->D0, 14) - ctx->M1 - KR0;
    ctx->L2  = rotl32(RMD_IV[2] + (L1 ^ ctx->L0 ^ RMD_IV[1]) + ctx->M2, 15);

    ctx->K_d0 = ctx->D0 + KR0;
    ctx->K_L3 = RMD_IV[1] + (ctx->L2 ^ L1 ^ ctx->L0);
    ctx->K_L4 = ctx->L0 + ctx->M4;
    ctx->K_L5 = L1 + ctx->M5;
    ctx->K_L6 = ctx->L2 + ctx->M6;
    ctx->K_r8 = (0u - rotr32(ctx->R8, 7)) + KR0;
}

static const uint32_t C9_OFFS[4] = {
    0u, 1u, 0xffffe000u, 0xffffe001u
};

/* Verify a single M3 candidate across all 4 carry offsets; returns 1 on full verified preimage */
static int verify_m3_scalar(const SpaceCtx *ctx, uint32_t M3, uint32_t m_out[16]) {
    const uint32_t KR0 = KR[0];
    uint32_t R14 = rotl32(ctx->K_d0 + M3, 12);
    uint32_t L11 = ctx->D2 - R14;
    uint32_t L3  = rotl32(ctx->K_L3 + M3, 12);
    uint32_t L4  = rotl32(ctx->K_L4 + (L3 ^ ctx->L2 ^ ctx->L1), 5);
    uint32_t L5  = rotl32(ctx->K_L5 + (L4 ^ L3 ^ ctx->L2), 8);
    uint32_t L6  = rotl32(ctx->K_L6 + (L5 ^ L4 ^ L3), 7);
    uint32_t L7  = rotl32(L3 + (L6 ^ L5 ^ L4) + ctx->M7, 9);
    uint32_t L8  = rotl32(L4 + (L7 ^ L6 ^ L5) + ctx->M8, 11);

    uint32_t L87  = L8 ^ L7;
    uint32_t L876 = L87 ^ L6;
    uint32_t delta = KR0 - L5 - L876;
    uint32_t c9_k = rotl32(delta, 13) + ctx->K_r8;
    uint32_t X = (rotr32(L11, 15) - L7 - ctx->M11) ^ L8;
    uint32_t D1L11 = ctx->D1 ^ L11;
    uint32_t L14_base = D1L11 + ctx->M14;
    uint32_t R13_base = KR0 - L6;

    for (int k = 0; k < 4; k++) {
        uint32_t L10 = D1L11 ^ (c9_k + C9_OFFS[k]);
        uint32_t L9  = L10 ^ X;
        uint32_t R13 = rotl32(rotr32(L10, 14) + R13_base - (L9 ^ L87), 14);
        uint32_t L14 = rotl32(L10 + L14_base, 9);
        if (L14 + R13 != ctx->D3) continue;

        uint32_t M9 = rotr32(L9, 13) - L5 - L876;
        uint32_t R4 = rotl32(M9 + KR0, 13);
        uint32_t M13_r = rotr32(ctx->R8, 7) - R4 - KR0;
        uint32_t M13_l = 0u - L9 - (D1L11 ^ L10);
        if (M13_r != M13_l) continue;

        uint32_t M10 = rotr32(L10, 14) - L6 - (L9 ^ L87);
        uint32_t M12 = rotr32(ctx->D1, 6) - L8 - (L11 ^ L10 ^ L9);
        uint32_t m[16] = {
            ctx->M0, ctx->M1, ctx->M2, M3, ctx->M4, ctx->M5, ctx->M6, ctx->M7,
            ctx->M8, M9, M10, ctx->M11, M12, M13_r, ctx->M14, ctx->M15
        };
        uint32_t h_in[4], h_out[4];
        memcpy(h_in, RMD_IV, sizeof(h_in));
        ripemd128_compress_n(m, 15, h_in, h_out);
        if (h_out[0] == ctx->T[0] && h_out[1] == ctx->T[1] &&
            h_out[2] == ctx->T[2] && h_out[3] == ctx->T[3]) {
            memcpy(m_out, m, 64);
            return 1;
        }
    }
    return 0;
}

#if USE_NEON
#define VROTL(x, s) vorrq_u32(vshlq_n_u32((x), (s)), vshrq_n_u32((x), 32 - (s)))
#define VROTR(x, s) vorrq_u32(vshrq_n_u32((x), (s)), vshlq_n_u32((x), 32 - (s)))
#endif

typedef struct {
    const SpaceCtx *ctx;
    int tid;
    int nthreads;
    atomic_int *found;
    atomic_uint_fast64_t *m3_done;
    uint32_t win_m[16];
    uint32_t win_m3;
    int won;
} WorkerArg;

static void *worker_fn(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    const SpaceCtx *ctx = wa->ctx;
    const uint32_t step = (uint32_t)wa->nthreads * 4u;
    const uint32_t start = (uint32_t)wa->tid * 4u;
    const uint64_t total_iters = (1ULL << 32) / step;
    const uint32_t KR0 = KR[0];

#if USE_NEON
    const uint32x4_t v_kd0  = vdupq_n_u32(ctx->K_d0);
    const uint32x4_t v_d2   = vdupq_n_u32(ctx->D2);
    const uint32x4_t v_d1   = vdupq_n_u32(ctx->D1);
    const uint32x4_t v_d3   = vdupq_n_u32(ctx->D3);
    const uint32x4_t v_kl3  = vdupq_n_u32(ctx->K_L3);
    const uint32x4_t v_kl4  = vdupq_n_u32(ctx->K_L4);
    const uint32x4_t v_kl5  = vdupq_n_u32(ctx->K_L5);
    const uint32x4_t v_kl6  = vdupq_n_u32(ctx->K_L6);
    const uint32x4_t v_l2   = vdupq_n_u32(ctx->L2);
    const uint32x4_t v_l12  = vdupq_n_u32(ctx->L1 ^ ctx->L2);
    const uint32x4_t v_m7   = vdupq_n_u32(ctx->M7);
    const uint32x4_t v_m8   = vdupq_n_u32(ctx->M8);
    const uint32x4_t v_m11  = vdupq_n_u32(ctx->M11);
    const uint32x4_t v_m14  = vdupq_n_u32(ctx->M14);
    const uint32x4_t v_kr0  = vdupq_n_u32(KR0);
    const uint32x4_t v_kr8  = vdupq_n_u32(ctx->K_r8);
    const uint32x4_t v_off1 = vdupq_n_u32(1u);
    const uint32x4_t v_off2 = vdupq_n_u32(0xffffe000u);
    const uint32x4_t v_off3 = vdupq_n_u32(0xffffe001u);
    const uint32x4_t v_step = vdupq_n_u32(step);
    const uint32_t lane_init[4] = { start, start + 1u, start + 2u, start + 3u };
    uint32x4_t v_m3 = vld1q_u32(lane_init);

    uint64_t batch_m3 = 0;
    for (uint64_t it = 0; it < total_iters; ) {
        if ((it & 0x3fffULL) == 0 && atomic_load_explicit(wa->found, memory_order_relaxed)) break;
        uint64_t chunk = total_iters - it;
        if (chunk > 16) chunk = 16;

        uint32x4_t v_m3_start = v_m3;
        uint32x4_t v_any = vdupq_n_u32(0);

        for (uint64_t c = 0; c < chunk; c++) {
            uint32x4_t R14 = VROTL(vaddq_u32(v_kd0, v_m3), 12);
            uint32x4_t L11 = vsubq_u32(v_d2, R14);
            uint32x4_t L3  = VROTL(vaddq_u32(v_kl3, v_m3), 12);
            uint32x4_t L4  = VROTL(vaddq_u32(v_kl4, veorq_u32(L3, v_l12)), 5);
            uint32x4_t L5  = VROTL(vaddq_u32(v_kl5, veorq_u32(veorq_u32(L4, L3), v_l2)), 8);
            uint32x4_t L6  = VROTL(vaddq_u32(v_kl6, veorq_u32(veorq_u32(L5, L4), L3)), 7);
            uint32x4_t L7  = VROTL(vaddq_u32(vaddq_u32(L3, veorq_u32(veorq_u32(L6, L5), L4)), v_m7), 9);
            uint32x4_t L8  = VROTL(vaddq_u32(vaddq_u32(L4, veorq_u32(veorq_u32(L7, L6), L5)), v_m8), 11);

            uint32x4_t L87   = veorq_u32(L8, L7);
            uint32x4_t L876  = veorq_u32(L87, L6);
            uint32x4_t delta = vsubq_u32(vsubq_u32(v_kr0, L5), L876);
            uint32x4_t c9_k  = vaddq_u32(VROTL(delta, 13), v_kr8);
            uint32x4_t X     = veorq_u32(vsubq_u32(vsubq_u32(VROTR(L11, 15), L7), v_m11), L8);
            uint32x4_t D1L11 = veorq_u32(v_d1, L11);
            uint32x4_t L14_b = vaddq_u32(D1L11, v_m14);
            uint32x4_t R13_b = vsubq_u32(v_kr0, L6);

            /* Offset 0 */
            uint32x4_t L10 = veorq_u32(D1L11, c9_k);
            uint32x4_t L9  = veorq_u32(L10, X);
            uint32x4_t R13 = VROTL(vsubq_u32(vaddq_u32(VROTR(L10, 14), R13_b), veorq_u32(L9, L87)), 14);
            uint32x4_t L14 = VROTL(vaddq_u32(L10, L14_b), 9);
            v_any = vorrq_u32(v_any, vceqq_u32(vaddq_u32(L14, R13), v_d3));

            /* Offset 1 */
            L10 = veorq_u32(D1L11, vaddq_u32(c9_k, v_off1));
            L9  = veorq_u32(L10, X);
            R13 = VROTL(vsubq_u32(vaddq_u32(VROTR(L10, 14), R13_b), veorq_u32(L9, L87)), 14);
            L14 = VROTL(vaddq_u32(L10, L14_b), 9);
            v_any = vorrq_u32(v_any, vceqq_u32(vaddq_u32(L14, R13), v_d3));

            /* Offset 2 (-2^13) */
            L10 = veorq_u32(D1L11, vaddq_u32(c9_k, v_off2));
            L9  = veorq_u32(L10, X);
            R13 = VROTL(vsubq_u32(vaddq_u32(VROTR(L10, 14), R13_b), veorq_u32(L9, L87)), 14);
            L14 = VROTL(vaddq_u32(L10, L14_b), 9);
            v_any = vorrq_u32(v_any, vceqq_u32(vaddq_u32(L14, R13), v_d3));

            /* Offset 3 (1 - 2^13) */
            L10 = veorq_u32(D1L11, vaddq_u32(c9_k, v_off3));
            L9  = veorq_u32(L10, X);
            R13 = VROTL(vsubq_u32(vaddq_u32(VROTR(L10, 14), R13_b), veorq_u32(L9, L87)), 14);
            L14 = VROTL(vaddq_u32(L10, L14_b), 9);
            v_any = vorrq_u32(v_any, vceqq_u32(vaddq_u32(L14, R13), v_d3));

            v_m3 = vaddq_u32(v_m3, v_step);
        }

        if (vmaxvq_u32(v_any) != 0) {
            uint32_t base_m3 = vgetq_lane_u32(v_m3_start, 0);
            for (uint64_t c = 0; c < chunk; c++) {
                uint32_t m3_0 = base_m3 + (uint32_t)c * step;
                for (uint32_t lane = 0; lane < 4; lane++) {
                    uint32_t m3 = m3_0 + lane;
                    if (verify_m3_scalar(ctx, m3, wa->win_m)) {
                        wa->win_m3 = m3;
                        wa->won = 1;
                        atomic_store_explicit(wa->found, 1, memory_order_relaxed);
                        atomic_fetch_add_explicit(wa->m3_done, batch_m3 + (c + 1) * 4u, memory_order_relaxed);
                        return NULL;
                    }
                }
            }
        }
        it += chunk;
        batch_m3 += chunk * 4u;
        if (batch_m3 >= (1u << 20)) {
            atomic_fetch_add_explicit(wa->m3_done, batch_m3, memory_order_relaxed);
            batch_m3 = 0;
        }
    }
    atomic_fetch_add_explicit(wa->m3_done, batch_m3, memory_order_relaxed);
#else
    (void)KR0;
    uint64_t batch_m3 = 0;
    for (uint64_t it = 0; it < total_iters; it++) {
        if ((it & 0x3fffULL) == 0 && atomic_load_explicit(wa->found, memory_order_relaxed)) break;
        uint32_t base = start + (uint32_t)it * step;
        for (uint32_t lane = 0; lane < 4; lane++) {
            uint32_t m3 = base + lane;
            if (verify_m3_scalar(ctx, m3, wa->win_m)) {
                wa->win_m3 = m3;
                wa->won = 1;
                atomic_store_explicit(wa->found, 1, memory_order_relaxed);
                atomic_fetch_add_explicit(wa->m3_done, batch_m3 + lane + 1u, memory_order_relaxed);
                return NULL;
            }
        }
        batch_m3 += 4u;
        if (batch_m3 >= (1u << 20)) {
            atomic_fetch_add_explicit(wa->m3_done, batch_m3, memory_order_relaxed);
            batch_m3 = 0;
        }
    }
    atomic_fetch_add_explicit(wa->m3_done, batch_m3, memory_order_relaxed);
#endif
    return NULL;
}

static int run_self_test(void) {
    /* 1. Verify full 64-step RIPEMD-128 against 7 official vectors */
    static const struct { const char *msg; const char *hex; } vecs[] = {
        { "", "cdf26213a150dc3ecb610f18f6b38b46" },
        { "a", "86be7afa339d0fc7cfc785e72f578d33" },
        { "abc", "c14a12199c66e4ba84636b0f69144c77" },
        { "message digest", "9e327b3d6e523062afc1132d7df9d1b8" },
        { "abcdefghijklmnopqrstuvwxyz", "fd2aa607f71dc8f510714922b371834e" },
        { "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq", "a1aa0689d0fafa2ddc22e88b49133a06" },
        { "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789", "d1e959eb179c911faea4624c60c5c702" }
    };
    for (size_t i = 0; i < sizeof(vecs)/sizeof(vecs[0]); i++) {
        uint8_t got[16], want[16];
        ripemd128_padded_full((const uint8_t *)vecs[i].msg, strlen(vecs[i].msg), got);
        parse_hex16(vecs[i].hex, want);
        if (memcmp(got, want, 16) != 0) {
            fprintf(stderr, "SELF-TEST FAIL vector %zu\n", i);
            return 1;
        }
    }

    /* 2. Verify exact 1.000/M3 algebraic identity & 1T throughput benchmark */
    uint32_t T[4] = { 0x11223344u, 0x55667788u, 0x99aabbcdu, 0xef012345u };
    SpaceCtx ctx;
    init_space(&ctx, T, 0xffffffffu);
    int exact = 0;
    const uint32_t KR0 = KR[0];
    for (uint32_t M3 = 0; M3 < 2000; M3++) {
        uint32_t R14 = rotl32(ctx.K_d0 + M3, 12);
        uint32_t L11 = ctx.D2 - R14;
        uint32_t L3  = rotl32(ctx.K_L3 + M3, 12);
        uint32_t L4  = rotl32(ctx.K_L4 + (L3 ^ ctx.L2 ^ ctx.L1), 5);
        uint32_t L5  = rotl32(ctx.K_L5 + (L4 ^ L3 ^ ctx.L2), 8);
        uint32_t L6  = rotl32(ctx.K_L6 + (L5 ^ L4 ^ L3), 7);
        uint32_t L7  = rotl32(L3 + (L6 ^ L5 ^ L4) + ctx.M7, 9);
        uint32_t L8  = rotl32(L4 + (L7 ^ L6 ^ L5) + ctx.M8, 11);
        uint32_t L876 = (L8 ^ L7) ^ L6;
        uint32_t c9_k = rotl32(KR0 - L5 - L876, 13) + ctx.K_r8;
        uint32_t X = (rotr32(L11, 15) - L7 - ctx.M11) ^ L8;
        uint32_t D1L11 = ctx.D1 ^ L11;
        for (int k = 0; k < 4; k++) {
            uint32_t L10 = D1L11 ^ (c9_k + C9_OFFS[k]);
            uint32_t L9  = L10 ^ X;
            uint32_t M9  = rotr32(L9, 13) - L5 - L876;
            uint32_t R4  = rotl32(M9 + KR0, 13);
            uint32_t M13_r = rotr32(ctx.R8, 7) - R4 - KR0;
            uint32_t M13_l = 0u - L9 - (D1L11 ^ L10);
            if (M13_r == M13_l) {
                uint32_t M10 = rotr32(L10, 14) - L6 - (L9 ^ L8 ^ L7);
                uint32_t M12 = rotr32(ctx.D1, 6) - L8 - (L11 ^ L10 ^ L9);
                uint32_t m[16] = {
                    ctx.M0, ctx.M1, ctx.M2, M3, ctx.M4, ctx.M5, ctx.M6, ctx.M7,
                    ctx.M8, M9, M10, ctx.M11, M12, M13_r, ctx.M14, ctx.M15
                };
                uint32_t h_in[4], h_out[4];
                memcpy(h_in, RMD_IV, sizeof(h_in));
                ripemd128_compress_n(m, 15, h_in, h_out);
                if (h_out[0] != T[0] || h_out[1] != T[1] || h_out[2] != T[2]) {
                    fprintf(stderr, "SELF-TEST FAIL T0/T1/T2 mismatch at M3=%u\n", M3);
                    return 1;
                }
                exact++;
            }
        }
    }
    if (exact != 2000) {
        fprintf(stderr, "SELF-TEST FAIL expected 2000 exact M13 matches, got %d\n", exact);
        return 1;
    }

    printf("SELF-TEST PASS (RIPEMD-128 7/7 official vectors, exact T0/T1/T2 2000/2000, yield=1.000/M3, NEON=%d)\n",
           USE_NEON);
    return 0;
}

int main(int argc, char **argv) {
    int self_test = 0;
    const char *target_hex = NULL;
    int threads = 3;
    int max_spaces = 32;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) self_test = 1;
        else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) threads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--max-spaces") == 0 && i + 1 < argc) max_spaces = atoi(argv[++i]);
    }
    if (self_test) return run_self_test();
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <32-hex> [--threads 3] [--max-spaces 32]\n", argv[0]);
        return 2;
    }
    if (threads < 1) threads = 1;
    if (threads > 64) threads = 64;

    uint8_t tgt_bytes[16];
    if (!parse_hex16(target_hex, tgt_bytes)) {
        fprintf(stderr, "Invalid 32-hex target: %s\n", target_hex);
        return 2;
    }
    uint32_t T[4];
    for (int i = 0; i < 4; i++) {
        T[i] = (uint32_t)tgt_bytes[4*i] | ((uint32_t)tgt_bytes[4*i+1] << 8) |
               ((uint32_t)tgt_bytes[4*i+2] << 16) | ((uint32_t)tgt_bytes[4*i+3] << 24);
    }

    double t0 = now_sec();
    uint64_t total_m3 = 0;
    for (int sp = 0; sp < max_spaces; sp++) {
        SpaceCtx ctx;
        uint32_t L1 = 0xffffffffu - (uint32_t)sp * 0x9e3779b9u;
        init_space(&ctx, T, L1);

        atomic_int found = 0;
        atomic_uint_fast64_t m3_done = 0;
        pthread_t th[64];
        WorkerArg args[64];
        for (int t = 0; t < threads; t++) {
            memset(&args[t], 0, sizeof(args[t]));
            args[t].ctx = &ctx;
            args[t].tid = t;
            args[t].nthreads = threads;
            args[t].found = &found;
            args[t].m3_done = &m3_done;
            pthread_create(&th[t], NULL, worker_fn, &args[t]);
        }
        for (int t = 0; t < threads; t++) pthread_join(th[t], NULL);

        uint64_t done_sp = atomic_load(&m3_done);
        total_m3 += done_sp;
        double el = now_sec() - t0;

        for (int t = 0; t < threads; t++) {
            if (!args[t].won) continue;
            uint8_t blk[64], d15[16], d14[16], d16[16], dflip[16];
            for (int i = 0; i < 16; i++) {
                blk[4*i+0] = (uint8_t)(args[t].win_m[i] & 0xffu);
                blk[4*i+1] = (uint8_t)((args[t].win_m[i] >> 8) & 0xffu);
                blk[4*i+2] = (uint8_t)((args[t].win_m[i] >> 16) & 0xffu);
                blk[4*i+3] = (uint8_t)((args[t].win_m[i] >> 24) & 0xffu);
            }
            ripemd128_unpadded_bytes(blk, 15, d15);
            ripemd128_unpadded_bytes(blk, 14, d14);
            ripemd128_unpadded_bytes(blk, 16, d16);
            uint8_t blk_f[64]; memcpy(blk_f, blk, 64); blk_f[0] ^= 1u;
            ripemd128_unpadded_bytes(blk_f, 15, dflip);
            if (memcmp(d15, tgt_bytes, 16) != 0) {
                fprintf(stderr, "INTERNAL VERIFY ERROR\n");
                return 1;
            }
            printf("HIT target=%s space=%d l1=%08x m3=%08x time=%.3fs threads=%d m3_tot=%llu rate=%.1fM_M3/s\n",
                   target_hex, sp, L1, args[t].win_m3, el, threads,
                   (unsigned long long)total_m3, (double)total_m3 / el / 1e6);
            printf("BLOCK_HEX=");
            for (int i = 0; i < 64; i++) printf("%02x", blk[i]);
            printf("\nCONTROLS n14_diff=%d n16_diff=%d flip_diff=%d\n",
                   memcmp(d14, tgt_bytes, 16) != 0,
                   memcmp(d16, tgt_bytes, 16) != 0,
                   memcmp(dflip, tgt_bytes, 16) != 0);
            return 0;
        }
        printf("[space %d/%d done] elapsed=%.2fs m3_tot=%llu (%.1fM M3/s)\n",
               sp + 1, max_spaces, el, (unsigned long long)total_m3, (double)total_m3 / el / 1e6);
        fflush(stdout);
    }
    fprintf(stderr, "No hit within %d spaces\n", max_spaces);
    return 1;
}
