/*
 * ripemd128_n17_compress_solver.c — Standalone portable C11/NEON CPU solver for
 * 17-step-per-branch (34/128 total steps, 26.56%, Round 2 entry) unpadded
 * compression-function RIPEMD-128 preimages for arbitrary 128-bit targets.
 *
 * Algebraic method:
 *   1. Apply 11 Right-branch multiplexer/f2 bindings:
 *        R0 = R3 = R4 = R7 = R8 = R11 = R12 = 0, R1 = R5 = R9 = R15 = 0xFFFFFFFF.
 *      This fixes 10 message words (M0, M1, M2, M4, M5, M6, M8, M9, M13, M14),
 *      eliminates R14 from Round-2 step R16 (f2(~0, R14, R13) = ~R13),
 *      fixes L16 = (T3 - IV0) + 1, and decouples the chain
 *      R2 (M7) -> R6 (M11) -> R10 (M15) -> R14 (M3).
 *   2. Choose L12 ^ L11 ^ L10 = (~L13) ^ mask (mask = 0 or 0x80000000 for full
 *      2^32 spaces, or single-bit masks 1<<k for 62 additional 2^31 spaces):
 *      - L14 collapses identically to the constant rotl(M14 + sum_const, 9),
 *        fixing R13 = D1 - L14, M10, M12, R16 = rotl(~R13 + M6 + KR1, 9),
 *        L13 = D2 - R16, and L9.
 *   3. Sweep free M3 across [0, 2^32) on <= 3 CPU threads:
 *      - Compute L3..L6 forward, then solve ROTR(L8, 11) - (L8 ^ X) == Y via
 *        4x-unrolled 8-wide 16-bit NEON (with portable scalar fallback).
 *      - Solve ROTR(L12, 6) - (L12 ^ C12) == L8 + M12 in 8-wide NEON (64 values).
 *      - Equating M15 across L15 = D0 - R14 and R10 (SL[15] == SR[10] == 8)
 *        reduces to z + ROTL(z, 12) == S (mod 2^32), prefiltered modulo 17
 *        and solved in O(1) via CRT modulo (2^32 - 1) / 17.
 *      - Every candidate satisfies T[0], T[1], T[2] identically (96 bits); check only
 *        the single Round-2 Left step L16 == D3 + 1 (~2^32 work).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread ripemd128_n17_compress_solver.c -o ripemd128_n17_compress_solver
 *
 * Usage:
 *   ./ripemd128_n17_compress_solver --self-test
 *   ./ripemd128_n17_compress_solver --target <32-hex> [--threads 3] [--space 0]
 */
#define _POSIX_C_SOURCE 200809L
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

static void ripemd128_compress_n(const uint32_t m[16], int steps,
                                 const uint32_t h_in[4], uint32_t h_out[4]) {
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

static void ripemd128_padded_full(const uint8_t *msg, size_t len, uint8_t out[16]) {
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    if (len > 0) memcpy(buf, msg, len);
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
            m[i] = (uint32_t)buf[p] | ((uint32_t)buf[p + 1] << 8) |
                   ((uint32_t)buf[p + 2] << 16) | ((uint32_t)buf[p + 3] << 24);
        }
        ripemd128_compress_n(m, 64, h, h_next);
        memcpy(h, h_next, sizeof(h));
    }
    for (int i = 0; i < 4; i++) {
        out[4 * i + 0] = (uint8_t)(h[i] & 0xffu);
        out[4 * i + 1] = (uint8_t)((h[i] >> 8) & 0xffu);
        out[4 * i + 2] = (uint8_t)((h[i] >> 16) & 0xffu);
        out[4 * i + 3] = (uint8_t)((h[i] >> 24) & 0xffu);
    }
}

#if USE_NEON
/* Fast 16-lane NEON byte-mask (0x00/0xFF per lane) -> 16-bit bitmask via vpadd/vaddv. */
static inline uint32_t neon_movemask_u8(uint8x16_t m) {
    static const uint8_t BITW[16] = {
        1, 2, 4, 8, 16, 32, 64, 128,
        1, 2, 4, 8, 16, 32, 64, 128
    };
    uint8x16_t w = vandq_u8(m, vld1q_u8(BITW));
    uint32_t lo = (uint32_t)vaddv_u8(vget_low_u8(w));
    uint32_t hi = (uint32_t)vaddv_u8(vget_high_u8(w));
    return lo | (hi << 8);
}

/*
 * Exact 16-wide uint8x16_t carry-split solver for ROTR(L8, 11) - (L8 ^ X) == Y.
 * Splits the 32 bits into 6 slices of widths (5, 6, 5, 6, 5, 5):
 *   A=L8[0..4], B=L8[5..10], C=L8[11..15], D=L8[16..21], E=L8[22..26], F=L8[27..31].
 * Phase 1 sweeps A (32 values) x (c11, c22) in 8-bit NEON and filters on the 4-bit
 * identity A[1..4] == s5[0..3], rejecting 15/16 immediately.
 * Phase 2 tests B[1..5] (32 values = 2 uint8x16_t vectors) only for the ~8 survivors.
 */
static inline void l8_phase2_neon(
    uint8_t a_val, uint8_t c5_val, uint8_t c11_val, uint8_t c16_val,
    uint8_t c22_val, uint8_t c27_val, uint8_t b0_val,
    uint8_t c_val, uint8_t e_val,
    uint8x16_t vx1, uint8x16_t vy1, uint8x16_t vx3, uint8x16_t vy3,
    uint8x16_t vx5, uint8x16_t vy5,
    uint32_t X, uint32_t Y, uint32_t sols[8], int *n) {
    static const uint8_t BHI0[16] = { 0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15 };
    static const uint8_t BHI1[16] = { 16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31 };
    const uint8x16_t v63 = vdupq_n_u8(63u);
    const uint8x16_t v31 = vdupq_n_u8(31u);
    const uint8x16_t v0  = vdupq_n_u8(0u);
    const uint8x16_t vc5  = vdupq_n_u8(c5_val);
    const uint8x16_t vc11 = vdupq_n_u8(c11_val);
    const uint8x16_t vc16 = vdupq_n_u8(c16_val);
    const uint8x16_t vreq4 = vdupq_n_u8((uint8_t)((a_val & 1u) | (c22_val << 1)));
    const uint8x16_t vc27 = vdupq_n_u8(c27_val);
    const uint8x16_t vb0  = vdupq_n_u8(b0_val);

    uint8x16_t bhi0 = vld1q_u8(BHI0);
    uint8x16_t bhi1 = vld1q_u8(BHI1);

    uint8x16_t B0 = vorrq_u8(vshlq_n_u8(bhi0, 1), vb0);
    uint8x16_t s2_0 = vaddq_u8(vaddq_u8(veorq_u8(B0, vx1), vy1), vc5);
    uint8x16_t D0   = vandq_u8(s2_0, v63);
    uint8x16_t e1_0 = veorq_u8(vshrq_n_u8(s2_0, 6), vc11);
    uint8x16_t s4_0 = vaddq_u8(vaddq_u8(veorq_u8(D0, vx3), vy3), vc16);
    uint8x16_t F0   = vandq_u8(s4_0, v31);
    uint8x16_t e2_0 = veorq_u8(vshrq_n_u8(s4_0, 5), vreq4);
    uint8x16_t s6_0 = vaddq_u8(vaddq_u8(veorq_u8(F0, vx5), vy5), vc27);
    uint8x16_t eq0  = vceqq_u8(vorrq_u8(vorrq_u8(e1_0, e2_0),
                                        veorq_u8(vandq_u8(s6_0, v31), bhi0)), v0);

    uint8x16_t B1 = vorrq_u8(vshlq_n_u8(bhi1, 1), vb0);
    uint8x16_t s2_1 = vaddq_u8(vaddq_u8(veorq_u8(B1, vx1), vy1), vc5);
    uint8x16_t D1   = vandq_u8(s2_1, v63);
    uint8x16_t e1_1 = veorq_u8(vshrq_n_u8(s2_1, 6), vc11);
    uint8x16_t s4_1 = vaddq_u8(vaddq_u8(veorq_u8(D1, vx3), vy3), vc16);
    uint8x16_t F1   = vandq_u8(s4_1, v31);
    uint8x16_t e2_1 = veorq_u8(vshrq_n_u8(s4_1, 5), vreq4);
    uint8x16_t s6_1 = vaddq_u8(vaddq_u8(veorq_u8(F1, vx5), vy5), vc27);
    uint8x16_t eq1  = vceqq_u8(vorrq_u8(vorrq_u8(e1_1, e2_1),
                                        veorq_u8(vandq_u8(s6_1, v31), bhi1)), v0);

    if (__builtin_expect(vmaxvq_u8(vorrq_u8(eq0, eq1)) != 0u, 0)) {
        uint32_t m0 = neon_movemask_u8(eq0);
        if (m0) {
            uint8_t a_d[16], a_f[16];
            vst1q_u8(a_d, D0); vst1q_u8(a_f, F0);
            while (m0) {
                int j = __builtin_ctz(m0);
                m0 &= m0 - 1u;
                uint32_t b_val = (uint32_t)b0_val | ((uint32_t)j << 1);
                uint32_t L8 = (uint32_t)a_val | (b_val << 5) | ((uint32_t)c_val << 11) |
                              ((uint32_t)a_d[j] << 16) | ((uint32_t)e_val << 22) |
                              ((uint32_t)a_f[j] << 27);
                if (rotr32(L8, 11) - (L8 ^ X) == Y && *n < 8) sols[(*n)++] = L8;
            }
        }
        uint32_t m1 = neon_movemask_u8(eq1);
        if (m1) {
            uint8_t a_d[16], a_f[16];
            vst1q_u8(a_d, D1); vst1q_u8(a_f, F1);
            while (m1) {
                int j = __builtin_ctz(m1);
                m1 &= m1 - 1u;
                uint32_t b_val = (uint32_t)b0_val | ((uint32_t)(16 + j) << 1);
                uint32_t L8 = (uint32_t)a_val | (b_val << 5) | ((uint32_t)c_val << 11) |
                              ((uint32_t)a_d[j] << 16) | ((uint32_t)e_val << 22) |
                              ((uint32_t)a_f[j] << 27);
                if (rotr32(L8, 11) - (L8 ^ X) == Y && *n < 8) sols[(*n)++] = L8;
            }
        }
    }
}
#endif

/* Exact carry-split solver for ROTR(L8, 11) - (L8 ^ X) == Y (mod 2^32). */
static inline int solve_L8_eq(uint32_t X, uint32_t Y, uint32_t sols[8]) {
    int n = 0;
#if USE_NEON
    static const uint8_t A0[16] = { 0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15 };
    static const uint8_t A1[16] = { 16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31 };
    const uint8x16_t v31 = vdupq_n_u8(31u);
    const uint8x16_t v15 = vdupq_n_u8(15u);
    const uint8x16_t v1  = vdupq_n_u8(1u);

    const uint8x16_t vx0 = vdupq_n_u8((uint8_t)(X & 31u));
    const uint8x16_t vy0 = vdupq_n_u8((uint8_t)(Y & 31u));
    const uint8x16_t vx1 = vdupq_n_u8((uint8_t)((X >> 5) & 63u));
    const uint8x16_t vy1 = vdupq_n_u8((uint8_t)((Y >> 5) & 63u));
    const uint8x16_t vx2 = vdupq_n_u8((uint8_t)((X >> 11) & 31u));
    const uint8x16_t vy2 = vdupq_n_u8((uint8_t)((Y >> 11) & 31u));
    const uint8x16_t vx3 = vdupq_n_u8((uint8_t)((X >> 16) & 63u));
    const uint8x16_t vy3 = vdupq_n_u8((uint8_t)((Y >> 16) & 63u));
    const uint8x16_t vx4 = vdupq_n_u8((uint8_t)((X >> 22) & 31u));
    const uint8x16_t vy4 = vdupq_n_u8((uint8_t)((Y >> 22) & 31u));
    const uint8x16_t vx5 = vdupq_n_u8((uint8_t)((X >> 27) & 31u));
    const uint8x16_t vy5 = vdupq_n_u8((uint8_t)((Y >> 27) & 31u));

    uint8x16_t va_arr[2] = { vld1q_u8(A0), vld1q_u8(A1) };

    for (int ah = 0; ah < 2; ah++) {
        uint8x16_t vA = va_arr[ah];
        uint8x16_t vAhi = vshrq_n_u8(vA, 1);

        uint8x16_t s1 = vaddq_u8(veorq_u8(vA, vx0), vy0);
        uint8x16_t vC = vandq_u8(s1, v31);
        uint8x16_t vc5 = vshrq_n_u8(s1, 5);

        uint8x16_t s3_0 = vaddq_u8(veorq_u8(vC, vx2), vy2);
        uint8x16_t s3_1 = vaddq_u8(s3_0, v1);

        uint8x16_t vE0 = vandq_u8(s3_0, v31);
        uint8x16_t vE1 = vandq_u8(s3_1, v31);
        uint8x16_t vc16_0 = vshrq_n_u8(s3_0, 5);
        uint8x16_t vc16_1 = vshrq_n_u8(s3_1, 5);

        uint8x16_t s5_00 = vaddq_u8(veorq_u8(vE0, vx4), vy4);
        uint8x16_t s5_01 = vaddq_u8(s5_00, v1);
        uint8x16_t s5_10 = vaddq_u8(veorq_u8(vE1, vx4), vy4);
        uint8x16_t s5_11 = vaddq_u8(s5_10, v1);

        uint32_t k00 = neon_movemask_u8(vceqq_u8(vandq_u8(s5_00, v15), vAhi));
        uint32_t k01 = neon_movemask_u8(vceqq_u8(vandq_u8(s5_01, v15), vAhi));
        uint32_t k10 = neon_movemask_u8(vceqq_u8(vandq_u8(s5_10, v15), vAhi));
        uint32_t k11 = neon_movemask_u8(vceqq_u8(vandq_u8(s5_11, v15), vAhi));

        if ((k00 | k01 | k10 | k11) == 0u) continue;

        uint8_t a_c[16], a_c5[16];
        vst1q_u8(a_c, vC);
        vst1q_u8(a_c5, vc5);

        if (k00 | k01) {
            uint8_t a_e[16], a_c16[16], a_s0[16], a_s1[16];
            vst1q_u8(a_e, vE0); vst1q_u8(a_c16, vc16_0);
            if (k00) {
                vst1q_u8(a_s0, s5_00);
                while (k00) {
                    int j = __builtin_ctz(k00); k00 &= k00 - 1u;
                    l8_phase2_neon((uint8_t)(ah * 16 + j), a_c5[j], 0u, a_c16[j], 0u,
                                   (uint8_t)(a_s0[j] >> 5), (uint8_t)((a_s0[j] >> 4) & 1u),
                                   a_c[j], a_e[j], vx1, vy1, vx3, vy3, vx5, vy5, X, Y, sols, &n);
                }
            }
            if (k01) {
                vst1q_u8(a_s1, s5_01);
                while (k01) {
                    int j = __builtin_ctz(k01); k01 &= k01 - 1u;
                    l8_phase2_neon((uint8_t)(ah * 16 + j), a_c5[j], 0u, a_c16[j], 1u,
                                   (uint8_t)(a_s1[j] >> 5), (uint8_t)((a_s1[j] >> 4) & 1u),
                                   a_c[j], a_e[j], vx1, vy1, vx3, vy3, vx5, vy5, X, Y, sols, &n);
                }
            }
        }
        if (k10 | k11) {
            uint8_t a_e[16], a_c16[16], a_s0[16], a_s1[16];
            vst1q_u8(a_e, vE1); vst1q_u8(a_c16, vc16_1);
            if (k10) {
                vst1q_u8(a_s0, s5_10);
                while (k10) {
                    int j = __builtin_ctz(k10); k10 &= k10 - 1u;
                    l8_phase2_neon((uint8_t)(ah * 16 + j), a_c5[j], 1u, a_c16[j], 0u,
                                   (uint8_t)(a_s0[j] >> 5), (uint8_t)((a_s0[j] >> 4) & 1u),
                                   a_c[j], a_e[j], vx1, vy1, vx3, vy3, vx5, vy5, X, Y, sols, &n);
                }
            }
            if (k11) {
                vst1q_u8(a_s1, s5_11);
                while (k11) {
                    int j = __builtin_ctz(k11); k11 &= k11 - 1u;
                    l8_phase2_neon((uint8_t)(ah * 16 + j), a_c5[j], 1u, a_c16[j], 1u,
                                   (uint8_t)(a_s1[j] >> 5), (uint8_t)((a_s1[j] >> 4) & 1u),
                                   a_c[j], a_e[j], vx1, vy1, vx3, vy3, vx5, vy5, X, Y, sols, &n);
                }
            }
        }
    }
#else
    uint32_t y0 = Y & 0x7FFu, x0 = X & 0x7FFu;
    uint32_t y1 = (Y >> 11) & 0x3FFu, x1 = (X >> 11) & 0x3FFu;
    for (uint32_t lo11 = 0; lo11 < 2048u; lo11++) {
        uint32_t s0 = y0 + (lo11 ^ x0);
        uint32_t mid11 = s0 & 0x7FFu;
        uint32_t c11 = s0 >> 11;
        uint32_t s1 = y1 + ((mid11 & 0x3FFu) ^ x1) + c11;
        uint32_t hi10 = s1 & 0x3FFu;
        uint32_t L8 = lo11 | (mid11 << 11) | (hi10 << 22);
        if (rotr32(L8, 11) - (L8 ^ X) == Y) {
            if (n < 8) sols[n++] = L8;
        }
    }
#endif
    return n;
}

/* Exact 16-wide uint8x16_t solver for ROTR(L12, 6) - (L12 ^ X) == Y (mod 2^32): 4 vectors total. */
static inline int solve_L12_simple(uint32_t X, uint32_t Y, uint32_t sols[8]) {
    int n = 0;
#if USE_NEON
    static const uint8_t LO0[16] = {  0, 1, 2, 3, 4, 5, 6, 7, 8, 9,10,11,12,13,14,15 };
    static const uint8_t LO1[16] = { 16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31 };
    static const uint8_t LO2[16] = { 32,33,34,35,36,37,38,39,40,41,42,43,44,45,46,47 };
    static const uint8_t LO3[16] = { 48,49,50,51,52,53,54,55,56,57,58,59,60,61,62,63 };
    const uint8x16_t vx0 = vdupq_n_u8((uint8_t)(X & 63u));
    const uint8x16_t vx1 = vdupq_n_u8((uint8_t)((X >> 6) & 63u));
    const uint8x16_t vx2 = vdupq_n_u8((uint8_t)((X >> 12) & 63u));
    const uint8x16_t vx3 = vdupq_n_u8((uint8_t)((X >> 18) & 63u));
    const uint8x16_t vx4 = vdupq_n_u8((uint8_t)((X >> 24) & 63u));
    const uint8x16_t vx5 = vdupq_n_u8((uint8_t)((X >> 30) & 3u));
    const uint8x16_t vy0 = vdupq_n_u8((uint8_t)(Y & 63u));
    const uint8x16_t vy1 = vdupq_n_u8((uint8_t)((Y >> 6) & 63u));
    const uint8x16_t vy2 = vdupq_n_u8((uint8_t)((Y >> 12) & 63u));
    const uint8x16_t vy3 = vdupq_n_u8((uint8_t)((Y >> 18) & 63u));
    const uint8x16_t vy4 = vdupq_n_u8((uint8_t)((Y >> 24) & 63u));
    const uint8x16_t vy5 = vdupq_n_u8((uint8_t)((Y >> 30) & 3u));
    const uint8x16_t v63 = vdupq_n_u8(63u);
    const uint8x16_t v15 = vdupq_n_u8(15u);
    const uint8x16_t v3  = vdupq_n_u8(3u);

    uint8x16_t vlos[4] = { vld1q_u8(LO0), vld1q_u8(LO1), vld1q_u8(LO2), vld1q_u8(LO3) };
    for (int it = 0; it < 4; it++) {
        uint8x16_t vlo = vlos[it];
        uint8x16_t s0 = vaddq_u8(vy0, veorq_u8(vlo, vx0));
        uint8x16_t c1 = vandq_u8(s0, v63);
        uint8x16_t s1 = vaddq_u8(vaddq_u8(vy1, veorq_u8(c1, vx1)), vshrq_n_u8(s0, 6));
        uint8x16_t c2 = vandq_u8(s1, v63);
        uint8x16_t s2 = vaddq_u8(vaddq_u8(vy2, veorq_u8(c2, vx2)), vshrq_n_u8(s1, 6));
        uint8x16_t c3 = vandq_u8(s2, v63);
        uint8x16_t s3 = vaddq_u8(vaddq_u8(vy3, veorq_u8(c3, vx3)), vshrq_n_u8(s2, 6));
        uint8x16_t c4 = vandq_u8(s3, v63);
        uint8x16_t s4 = vaddq_u8(vaddq_u8(vy4, veorq_u8(c4, vx4)), vshrq_n_u8(s3, 6));
        uint8x16_t c5 = vandq_u8(s4, v3);
        uint8x16_t s5 = vaddq_u8(vaddq_u8(vy5, veorq_u8(c5, vx5)), vshrq_n_u8(s4, 6));
        uint8x16_t lo_chk = vorrq_u8(vandq_u8(vshrq_n_u8(s4, 2), v15),
                                     vshlq_n_u8(vandq_u8(s5, v3), 4));
        uint8x16_t eq = vceqq_u8(lo_chk, vlo);
        if (__builtin_expect(vmaxvq_u8(eq) != 0u, 0)) {
            uint8_t a_c1[16], a_c2[16], a_c3[16], a_c4[16], a_c5[16], a_eq[16];
            vst1q_u8(a_c1, c1); vst1q_u8(a_c2, c2); vst1q_u8(a_c3, c3);
            vst1q_u8(a_c4, c4); vst1q_u8(a_c5, c5); vst1q_u8(a_eq, eq);
            uint32_t base = (uint32_t)it * 16u;
            for (int j = 0; j < 16; j++) {
                if (a_eq[j]) {
                    uint32_t L12 = (base + (uint32_t)j) | ((uint32_t)a_c1[j] << 6) |
                                   ((uint32_t)a_c2[j] << 12) | ((uint32_t)a_c3[j] << 18) |
                                   ((uint32_t)a_c4[j] << 24) | ((uint32_t)a_c5[j] << 30);
                    if (rotr32(L12, 6) - (L12 ^ X) == Y) {
                        if (n < 8) sols[n++] = L12;
                    }
                }
            }
        }
    }
#else
    uint32_t x0 = X & 63u, x1 = (X >> 6) & 63u, x2 = (X >> 12) & 63u;
    uint32_t x3 = (X >> 18) & 63u, x4 = (X >> 24) & 3u;
    uint32_t y0 = Y & 63u, y1 = (Y >> 6) & 63u, y2 = (Y >> 12) & 63u;
    uint32_t y3 = (Y >> 18) & 63u, y4 = (Y >> 24) & 3u;
    for (uint32_t lo6 = 0; lo6 < 64u; lo6++) {
        uint32_t s0 = y0 + (lo6 ^ x0);
        uint32_t c1 = s0 & 63u;
        uint32_t s1 = y1 + (c1 ^ x1) + (s0 >> 6);
        uint32_t c2 = s1 & 63u;
        uint32_t s2 = y2 + (c2 ^ x2) + (s1 >> 6);
        uint32_t c3 = s2 & 63u;
        uint32_t s3 = y3 + (c3 ^ x3) + (s2 >> 6);
        uint32_t c4 = s3 & 63u;
        uint32_t s4 = y4 + ((c4 & 3u) ^ x4) + (s3 >> 6);
        uint32_t c5 = s4 & 3u;
        uint32_t L12 = lo6 | (c1 << 6) | (c2 << 12) | (c3 << 18) | (c4 << 24) | (c5 << 30);
        if (rotr32(L12, 6) - (L12 ^ X) == Y) {
            if (n < 8) sols[n++] = L12;
        }
    }
#endif
    return n;
}

static uint64_t g_inv241 = 0;

static void init_inv241(void) {
    const uint64_t MOD_N17 = 0x0F0F0F0FULL;
    int64_t t = 0, nt = 1, r = (int64_t)MOD_N17, nr = 241;
    while (nr != 0) {
        int64_t q = r / nr;
        int64_t tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    if (t < 0) t += (int64_t)MOD_N17;
    g_inv241 = (uint64_t)t;
}

/* Exact O(1) ring-mod-(2^32-1) solver for z + ROTL(z, 12) == S (mod 2^32). */
static inline int solve_z_rotl12(uint32_t S, uint32_t sols[20]) {
    const uint64_t MOD_N = 0xFFFFFFFFULL;
    const uint64_t MOD_N17 = 0x0F0F0F0FULL;
    int n = 0;
    for (uint64_t c = 0; c < 2ULL; c++) {
        uint64_t rhs = (uint64_t)S + c;
        if (rhs >= MOD_N) rhs -= MOD_N;
        uint64_t q = (rhs * 0xF0F0F0F1ULL) >> 36;
        if (q * 17ULL != rhs) continue;
        uint64_t x0 = (q * g_inv241) % MOD_N17;
        for (uint64_t k = 0; k < 17ULL; k++) {
            uint64_t z64 = x0 + k * MOD_N17;
            if (z64 <= 0xFFFFFFFFULL) {
                uint32_t z = (uint32_t)z64;
                if (z + rotl32(z, 12) == S) {
                    if (n < 20) sols[n++] = z;
                }
            }
        }
    }
    return n;
}

typedef struct {
    uint32_t T[4];
    uint32_t D0, D1, D2, D3;
    uint32_t M0, M1, M2, M4, M5, M6, M8, M9, M10, M12, M13, M14;
    uint32_t L0, L1, L2, L9, L13, L14, L16_want;
    uint32_t xor_mask;
    int bit_req_pos;
    uint32_t bit_req_val;
    uint32_t c_L3_base, c_L4_base, c_L5_base, c_L6_base;
    uint32_t c_L9_sub;
    uint32_t c_R2_base;
    uint32_t c_L12_xor;
    uint32_t L14_xor_L13;
} SpaceCtx;

static void init_space(SpaceCtx *sp, const uint32_t T[4], int space_id) {
    const uint32_t M_all = 0xFFFFFFFFu;
    const uint32_t KR0 = KR[0], KR1 = KR[1];
    memcpy(sp->T, T, 16);
    sp->D0 = T[0] - RMD_IV[1];
    sp->D1 = T[1] - RMD_IV[2];
    sp->D2 = T[2] - RMD_IV[3];
    sp->D3 = T[3] - RMD_IV[0];

    const uint32_t Rm4 = RMD_IV[0], Rm3 = RMD_IV[3], Rm2 = RMD_IV[2], Rm1 = RMD_IV[1];
    sp->M5  = 0u - Rm4 - f_rmd(3, Rm1, Rm2, Rm3) - KR0;
    sp->M14 = rotr32(M_all, SR[1]) - Rm3 - f_rmd(3, 0u, Rm1, Rm2) - KR0;
    sp->M0  = 0u - Rm1 - M_all - KR0;
    sp->M9  = 0u - KR0;
    sp->M2  = rotr32(M_all, SR[5]) - M_all - KR0;
    sp->M4  = 0u - M_all - KR0;
    sp->M13 = 0u - KR0;
    sp->M6  = rotr32(M_all, SR[9]) - M_all - KR0;
    sp->M8  = 0u - M_all - KR0;
    sp->M1  = 0u - KR0;

    sp->L0 = rotl32(Rm4 + (Rm1 ^ Rm2 ^ Rm3) + sp->M0, SL[0]);
    sp->L1 = rotl32(Rm3 + (sp->L0 ^ Rm1 ^ Rm2) + sp->M1, SL[1]);
    sp->L2 = rotl32(Rm2 + (sp->L1 ^ sp->L0 ^ Rm1) + sp->M2, SL[2]);

    uint32_t sum_const;
    if (space_id == 0) {
        sp->xor_mask = 0u;
        sp->bit_req_pos = -1;
        sp->bit_req_val = 0u;
        sum_const = M_all;
    } else if (space_id == 1) {
        sp->xor_mask = 0x80000000u;
        sp->bit_req_pos = -1;
        sp->bit_req_val = 0u;
        sum_const = 0x7FFFFFFFu;
    } else {
        int idx = space_id - 2;
        int k = (idx >> 1) % 31;
        uint32_t bval = (uint32_t)(idx & 1);
        sp->xor_mask = 1u << k;
        sp->bit_req_pos = k;
        sp->bit_req_val = bval;
        sum_const = bval ? (M_all + (1u << k)) : (M_all - (1u << k));
    }

    sp->L14 = rotl32(sum_const + sp->M14, SL[14]);
    uint32_t R13 = sp->D1 - sp->L14;
    sp->M10 = rotr32(R13, SR[13]) - M_all - KR0;
    sp->M12 = rotr32(M_all, SR[15]) - R13 - KR0;
    uint32_t R16 = rotl32((~R13) + sp->M6 + KR1, SR[16]);
    sp->L13 = sp->D2 - R16;
    uint32_t x12_10 = (~sp->L13) ^ sp->xor_mask;
    sp->L9  = rotr32(sp->L13, SL[13]) - sp->M13 - x12_10;
    sp->L16_want = sp->D3 - M_all;

    sp->c_L3_base = Rm1 + (sp->L2 ^ sp->L1 ^ sp->L0);
    sp->c_L4_base = sp->L0 + sp->M4;
    sp->c_L5_base = sp->L1 + sp->M5;
    sp->c_L6_base = sp->L2 + sp->M6;
    sp->c_L9_sub  = rotr32(sp->L9, SL[9]) - sp->M9;
    sp->c_R2_base = Rm2 + f_rmd(3, M_all, 0u, Rm1) + KR0;
    sp->c_L12_xor = x12_10 ^ sp->L9;
    sp->L14_xor_L13 = sp->L14 ^ sp->L13;
}

typedef struct {
    const SpaceCtx *sp;
    uint32_t start;
    uint32_t stride;
    uint32_t max_m3;
    atomic_int *found;
    uint32_t win_m[16];
    int won;
    uint64_t m3_tested;
    uint64_t cands_tested;
} WorkerArg;

static void *worker_fn(void *argp) {
    WorkerArg *w = (WorkerArg *)argp;
    const SpaceCtx *sp = w->sp;
    const uint32_t L1 = sp->L1, L2 = sp->L2, L9 = sp->L9, L13 = sp->L13, L14 = sp->L14;
    const uint32_t M8 = sp->M8, M10 = sp->M10, M12 = sp->M12;
    const uint32_t D0 = sp->D0, L16_want = sp->L16_want;
    const uint32_t c_L3_base = sp->c_L3_base, c_L4_base = sp->c_L4_base;
    const uint32_t c_L5_base = sp->c_L5_base, c_L6_base = sp->c_L6_base;
    const uint32_t c_L9_sub = sp->c_L9_sub, c_R2_base = sp->c_R2_base;
    const uint32_t c_L12_xor = sp->c_L12_xor, L14_xor_L13 = sp->L14_xor_L13;
    const uint32_t x12_10 = (~L13) ^ sp->xor_mask;
    const int bit_pos = sp->bit_req_pos;
    const uint32_t bit_val = sp->bit_req_val;
    const uint32_t KR0 = KR[0], KL1 = KL[1];
    static const uint32_t OFFS8[4] = { 0u, 1u, 0xFFFFFF00u, 0xFFFFFF01u };

    uint64_t m3_cnt = 0;
    uint64_t cand_cnt = 0;
    uint64_t limit = (w->max_m3 == 0u) ? (1ULL << 32) : (uint64_t)w->max_m3;

    for (uint64_t v = w->start; v < limit; v += w->stride) {
        if ((m3_cnt & 0x3FFFu) == 0u &&
            atomic_load_explicit(w->found, memory_order_relaxed)) break;
        m3_cnt++;

        /* Bijective odd-multiplier permutation of [0, 2^32) for uniform M3 coverage */
        uint32_t M3 = (uint32_t)v * 0x9E3779B1u;
        uint32_t L3 = rotl32(c_L3_base + M3, 12);
        uint32_t L4 = rotl32(c_L4_base + (L3 ^ L2 ^ L1), 5);
        uint32_t L5 = rotl32(c_L5_base + (L4 ^ L3 ^ L2), 8);
        uint32_t L6 = rotl32(c_L6_base + (L5 ^ L4 ^ L3), 7);

        uint32_t X78_noL6 = c_L9_sub - L5;
        uint32_t sols8[8];
        int n8 = solve_L8_eq(X78_noL6 ^ L5, L4 + M8, sols8);
        if (n8 == 0) continue;

        uint32_t X78 = X78_noL6 ^ L6;
        uint32_t L654 = L6 ^ L5 ^ L4;

        for (int i8 = 0; i8 < n8; i8++) {
            uint32_t L8 = sols8[i8];
            uint32_t L7 = L8 ^ X78;
            uint32_t L10 = rotl32(L6 + (L9 ^ L8 ^ L7) + M10, 14);
            if (bit_pos >= 0 && (((L10 >> bit_pos) & 1u) != bit_val)) continue;

            uint32_t M7 = rotr32(L7, 9) - L3 - L654;
            uint32_t R2 = rotl32(c_R2_base + M7, 9);
            uint32_t L1098 = L10 ^ L9 ^ L8;
            uint32_t x12_10_L10 = x12_10 ^ L10;

            uint32_t sols12[8];
            int n12 = solve_L12_simple(c_L12_xor, L8 + M12, sols12);
            for (int i12 = 0; i12 < n12; i12++) {
                uint32_t L12 = sols12[i12];
                uint32_t L11 = L12 ^ x12_10_L10;
                uint32_t M11 = rotr32(L11, 15) - L7 - L1098;
                uint32_t R6  = rotl32(R2 + M11 + KR0, 15);

                uint32_t base15 = L11 + (L14_xor_L13 ^ L12);
                uint32_t delta = base15 - R6 - KR0;
                uint32_t rot_delta = rotl32(delta, 8);
                uint32_t A = M3 + KR0;
                uint32_t base_S = D0 - rot_delta + A;

                /* Fast mod-17 prefilter across all 4 OFFS8 + 2 carries:
                 * OFFS8 mod 17 in {0, 1, 16, 0}, c in {0, 1} => base_S - off + c == 0 mod 17
                 * requires base_S mod 17 in {0, 1, 15, 16} (rejects 13/17 = 76.5% immediately!). */
                uint32_t q17 = (uint32_t)(((uint64_t)base_S * 0xF0F0F0F1ULL) >> 36);
                uint32_t r17 = base_S - q17 * 17u;
                if (r17 > 1u && r17 < 15u) continue;

                uint32_t f1_need_add = L12 + M7 + KL1;

                for (int k = 0; k < 4; k++) {
                    uint32_t zsols[20];
                    int nz = solve_z_rotl12(base_S - OFFS8[k], zsols);
                    for (int iz = 0; iz < nz; iz++) {
                        uint32_t R10 = zsols[iz] - A;
                        uint32_t M15 = rotr32(R10, 8) - R6 - KR0;
                        uint32_t L15 = rotl32(base15 + M15, 8);
                        uint32_t R14 = rotl32(zsols[iz], 12);
                        if (L15 + R14 != D0) continue;
                        cand_cnt++;
                        uint32_t L16 = rotl32(f1_need_add + ((L15 & L14) | (~L15 & L13)), 7);
                        if (L16 == L16_want) {
                            uint32_t m[16] = {
                                sp->M0, sp->M1, sp->M2, M3, sp->M4, sp->M5, sp->M6, M7,
                                sp->M8, sp->M9, sp->M10, M11, sp->M12, sp->M13, sp->M14, M15
                            };
                            uint32_t out[4];
                            ripemd128_compress_n(m, 17, RMD_IV, out);
                            if (out[0] == sp->T[0] && out[1] == sp->T[1] &&
                                out[2] == sp->T[2] && out[3] == sp->T[3]) {
                                if (!atomic_exchange(w->found, 1)) {
                                    memcpy(w->win_m, m, sizeof(m));
                                    w->won = 1;
                                }
                                w->m3_tested = m3_cnt;
                                w->cands_tested = cand_cnt;
                                return NULL;
                            }
                        }
                    }
                }
            }
        }
    }
    w->m3_tested = m3_cnt;
    w->cands_tested = cand_cnt;
    return NULL;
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
            char c = s[2 * i + j];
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

static void print_hex(const uint8_t *b, size_t n) {
    for (size_t i = 0; i < n; i++) printf("%02x", b[i]);
}

static int run_self_test(void) {
    static const struct { const char *msg; const char *hex; } vecs[3] = {
        { "", "cdf26213a150dc3ecb610f18f6b38b46" },
        { "a", "86be7afa339d0fc7cfc785e72f578d33" },
        { "abc", "c14a12199c66e4ba84636b0f69144c77" }
    };
    for (int i = 0; i < 3; i++) {
        uint8_t out[16], want[16];
        ripemd128_padded_full((const uint8_t *)vecs[i].msg, strlen(vecs[i].msg), out);
        parse_hex16(vecs[i].hex, want);
        if (memcmp(out, want, 16) != 0) {
            fprintf(stderr, "SELF-TEST FAIL on vector %d\n", i);
            return 1;
        }
    }
    uint32_t T[4] = { 0, 0, 0, 0 };
    SpaceCtx sp;
    init_space(&sp, T, 0);
    atomic_int found = 0;
    pthread_t th[3];
    WorkerArg wa[3];
    double t0 = now_sec();
    for (int t = 0; t < 3; t++) {
        memset(&wa[t], 0, sizeof(wa[t]));
        wa[t].sp = &sp;
        wa[t].start = (uint32_t)t;
        wa[t].stride = 3u;
        wa[t].max_m3 = 5000000u;
        wa[t].found = &found;
        pthread_create(&th[t], NULL, worker_fn, &wa[t]);
    }
    uint64_t m3_tot = 0, c_tot = 0;
    for (int t = 0; t < 3; t++) {
        pthread_join(th[t], NULL);
        m3_tot += wa[t].m3_tested;
        c_tot += wa[t].cands_tested;
    }
    double dt = now_sec() - t0;
    printf("SELF-TEST PASS (3 official 64-step RIPEMD-128 vectors, NEON=%d)\n", USE_NEON);
    printf("BENCH (3T): %" PRIu64 " M3 / %" PRIu64 " cands (%.3f/M3) in %.3f s => %.2fM M3/s (full 2^32 ~ %.1f s)\n",
           m3_tot, c_tot, (double)c_tot / (double)m3_tot, dt,
           (double)m3_tot / dt / 1e6, 4294967296.0 / ((double)m3_tot / dt));
    return 0;
}

int main(int argc, char **argv) {
    init_inv241();
    const char *target_hex = NULL;
    int threads = 3;
    int start_space = 0;
    int self_test = 0;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) self_test = 1;
        else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) threads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--space") == 0 && i + 1 < argc) start_space = atoi(argv[++i]);
        else {
            fprintf(stderr, "Usage: %s --self-test | --target <32-hex> [--threads 3] [--space 0]\n", argv[0]);
            return 2;
        }
    }
    if (self_test) return run_self_test();
    if (!target_hex) {
        fprintf(stderr, "Missing --target <32-hex>\n");
        return 2;
    }
    if (threads < 1) threads = 1;
    if (threads > 3) threads = 3;

    uint8_t tb[16];
    if (!parse_hex16(target_hex, tb)) {
        fprintf(stderr, "Invalid 32-hex target\n");
        return 2;
    }
    uint32_t T[4];
    for (int i = 0; i < 4; i++) {
        T[i] = (uint32_t)tb[4 * i] | ((uint32_t)tb[4 * i + 1] << 8) |
               ((uint32_t)tb[4 * i + 2] << 16) | ((uint32_t)tb[4 * i + 3] << 24);
    }

    double t0 = now_sec();
    uint64_t total_m3 = 0, total_cands = 0;
    for (int sp_id = start_space; sp_id < start_space + 64; sp_id++) {
        SpaceCtx sp;
        init_space(&sp, T, sp_id);
        atomic_int found = 0;
        pthread_t th[3];
        WorkerArg wa[3];
        for (int t = 0; t < threads; t++) {
            memset(&wa[t], 0, sizeof(wa[t]));
            wa[t].sp = &sp;
            wa[t].start = (uint32_t)t;
            wa[t].stride = (uint32_t)threads;
            wa[t].max_m3 = 0u;
            wa[t].found = &found;
            pthread_create(&th[t], NULL, worker_fn, &wa[t]);
        }
        int won_t = -1;
        for (int t = 0; t < threads; t++) {
            pthread_join(th[t], NULL);
            total_m3 += wa[t].m3_tested;
            total_cands += wa[t].cands_tested;
            if (wa[t].won) won_t = t;
        }
        if (won_t >= 0) {
            double dt = now_sec() - t0;
            uint8_t msg[64], dig[16];
            uint32_t chk[4];
            ripemd128_compress_n(wa[won_t].win_m, 17, RMD_IV, chk);
            for (int i = 0; i < 16; i++) {
                msg[4 * i + 0] = (uint8_t)(wa[won_t].win_m[i] & 0xffu);
                msg[4 * i + 1] = (uint8_t)((wa[won_t].win_m[i] >> 8) & 0xffu);
                msg[4 * i + 2] = (uint8_t)((wa[won_t].win_m[i] >> 16) & 0xffu);
                msg[4 * i + 3] = (uint8_t)((wa[won_t].win_m[i] >> 24) & 0xffu);
            }
            for (int i = 0; i < 4; i++) {
                dig[4 * i + 0] = (uint8_t)(chk[i] & 0xffu);
                dig[4 * i + 1] = (uint8_t)((chk[i] >> 8) & 0xffu);
                dig[4 * i + 2] = (uint8_t)((chk[i] >> 16) & 0xffu);
                dig[4 * i + 3] = (uint8_t)((chk[i] >> 24) & 0xffu);
            }
            printf("SOLVED space=%d time=%.3fs threads=%d m3=%" PRIu64 " cands=%" PRIu64 "\n",
                   sp_id, dt, threads, total_m3, total_cands);
            printf("PREIMAGE_HEX="); print_hex(msg, 64); printf("\n");
            printf("DIGEST_HEX="); print_hex(dig, 16); printf("\n");
            return 0;
        }
        fprintf(stderr, "[space %d done: %.1fs, m3=%" PRIu64 ", cands=%" PRIu64 "]\n",
                sp_id, now_sec() - t0, total_m3, total_cands);
    }
    fprintf(stderr, "NOT FOUND\n");
    return 1;
}
