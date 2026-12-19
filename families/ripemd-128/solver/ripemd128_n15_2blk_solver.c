/*
 * ripemd128_n15_2blk_solver.c — Standalone portable C11 CPU solver for
 * 15-step-per-branch (30/128 total steps, 23.44%) 2-block padded (119 B)
 * RIPEMD-128 preimages for arbitrary 128-bit targets.
 *
 * Algebraic method (2-block FreeCV + O(1) Block 1 + 22-op L8-sweep Block 2):
 *   - Block 2 (Free CV -> Target, exact 119 B padding M13=0x80000000, M14=952, M15=0):
 *       Binds R0=0, R1=~0 (via h3 so M14=952), R3=R4=~0-KR0-0x80000000 (exact M13=0x80000000),
 *       R5=R6=1-KR0 (exact M15=0), R7=0, R8=~0, R10=R11=R12=R14=0, leaving R2 (M7),
 *       R9 (M6), R13 (M10), and 1-sided M12 free. For any outer (h0, h1, h2), sweeping L8
 *       over [0, 2^32) computes L9, L10, L14, R13 directly; because SL[6]==SR[9]==7,
 *       equating M10 across L10 and R13 solves L6 and L7 in 1 XOR across 4 carry offsets
 *       (exact 1.000/L8 yield), leaving a single 32-bit check M11_R == M11_L (~1-3 s on 3T CPU).
 *   - Block 1 (Standard IV -> arbitrary 128-bit CV, unpadded 64 B):
 *       Exact O(1) (< 0.1 ms) using 10 Right-branch f3 bindings + L9 = ROTR(D0,7)-M13-(~D0)
 *       so L14 collapses to a constant, solving L8 in 2048 steps and closing 1-sided M15 and M12.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread ripemd128_n15_2blk_solver.c -o ripemd128_n15_2blk_solver
 *
 * Usage:
 *   ./ripemd128_n15_2blk_solver --self-test
 *   ./ripemd128_n15_2blk_solver --target <32-hex> [--threads 3] [--seed 1]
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

static void ripemd128_padded_n(const uint8_t *msg, size_t len, int steps, uint8_t out[16]) {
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
        ripemd128_compress_n(m, steps, h, h_next);
        memcpy(h, h_next, sizeof(h));
    }
    for (int i = 0; i < 4; i++) {
        out[4 * i + 0] = (uint8_t)(h[i] & 0xffu);
        out[4 * i + 1] = (uint8_t)((h[i] >> 8) & 0xffu);
        out[4 * i + 2] = (uint8_t)((h[i] >> 16) & 0xffu);
        out[4 * i + 3] = (uint8_t)((h[i] >> 24) & 0xffu);
    }
}

static inline uint64_t splitmix64(uint64_t *state) {
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static int solve_L8_eq(uint32_t X, uint32_t Y, uint32_t sols[8]) {
    int n = 0;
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
    return n;
}

/* ==================== BLOCK 1 SOLVER (O(1): IV -> arbitrary 128-bit CV) ==================== */

static int solve_block1_o1(const uint32_t CV[4], uint64_t seed, uint32_t m_out[16]) {
    const uint32_t M_all = 0xFFFFFFFFu;
    const uint32_t KR0 = KR[0];
    const uint32_t D0 = CV[0] - RMD_IV[1];
    const uint32_t D1 = CV[1] - RMD_IV[2];
    const uint32_t D2 = CV[2] - RMD_IV[3];
    const uint32_t D3 = CV[3] - RMD_IV[0];

    const uint32_t Rm4 = RMD_IV[0], Rm3 = RMD_IV[3], Rm2 = RMD_IV[2], Rm1 = RMD_IV[1];
    const uint32_t M5  = 0u - Rm4 - f_rmd(3, Rm1, Rm2, Rm3) - KR0;
    const uint32_t M14 = rotr32(M_all, SR[1]) - Rm3 - f_rmd(3, 0u, Rm1, Rm2) - KR0;
    const uint32_t M0  = 0u - Rm1 - M_all - KR0;
    const uint32_t M9  = 0u - KR0;
    const uint32_t M2  = rotr32(M_all, SR[5]) - M_all - KR0;
    const uint32_t M4  = 0u - M_all - KR0;
    const uint32_t M13 = 0u - KR0;
    const uint32_t M6  = rotr32(M_all, SR[9]) - M_all - KR0;
    const uint32_t M8  = 0u - M_all - KR0;
    const uint32_t M1  = 0u - KR0;

    const uint32_t L0  = rotl32(Rm4 + (Rm1 ^ Rm2 ^ Rm3) + M0, SL[0]);
    const uint32_t L1  = rotl32(Rm3 + (L0 ^ Rm1 ^ Rm2) + M1, SL[1]);
    const uint32_t L2  = rotl32(Rm2 + (L1 ^ L0 ^ Rm1) + M2, SL[2]);
    const uint32_t L13 = D0;
    const uint32_t L12 = D1;
    const uint32_t L9  = rotr32(L13, 7) - M13 - (~D0);
    const uint32_t L14 = rotl32(M_all + M14, SL[14]);
    const uint32_t R13 = D3 - L14;
    const uint32_t M10 = rotr32(R13, SR[13]) - M_all - KR0;

    uint64_t rng = seed ^ 0x510E527FADE682D1ULL;
    if (rng == 0) rng = 1;

    for (int tr = 0; tr < 10000; tr++) {
        uint32_t M3 = (uint32_t)splitmix64(&rng);
        uint32_t L3 = rotl32(Rm1 + (L2 ^ L1 ^ L0) + M3, SL[3]);
        uint32_t L4 = rotl32(L0 + (L3 ^ L2 ^ L1) + M4, SL[4]);
        uint32_t L5 = rotl32(L1 + (L4 ^ L3 ^ L2) + M5, SL[5]);
        uint32_t L6 = rotl32(L2 + (L5 ^ L4 ^ L3) + M6, SL[6]);

        uint32_t X78 = (rotr32(L9, SL[9]) - L5 - M9) ^ L6;
        uint32_t sols8[8];
        int n8 = solve_L8_eq(X78 ^ L6 ^ L5, L4 + M8, sols8);
        if (n8 == 0) continue;

        uint32_t L8  = sols8[0];
        uint32_t L7  = L8 ^ X78;
        uint32_t L10 = rotl32(L6 + (L9 ^ L8 ^ L7) + M10, SL[10]);
        uint32_t L11 = (~D0) ^ L12 ^ L10;
        uint32_t R14 = D2 - L11;
        uint32_t R10 = rotr32(R14, SR[14]) - M3 - KR0;
        uint32_t M7  = rotr32(L7, SL[7]) - L3 - (L6 ^ L5 ^ L4);
        uint32_t R2  = rotl32(Rm2 + f_rmd(3, M_all, 0u, Rm1) + M7 + KR0, SR[2]);
        uint32_t M11 = rotr32(L11, SL[11]) - L7 - (L10 ^ L9 ^ L8);
        uint32_t R6  = rotl32(R2 + f_rmd(3, M_all, 0u, 0u) + M11 + KR0, SR[6]);
        uint32_t M15 = rotr32(R10, SR[10]) - R6 - KR0;
        uint32_t M12 = rotr32(L12, SL[12]) - L8 - (L11 ^ L10 ^ L9);

        uint32_t m[16] = {
            M0, M1, M2, M3, M4, M5, M6, M7,
            M8, M9, M10, M11, M12, M13, M14, M15
        };
        uint32_t out[4];
        ripemd128_compress_n(m, 15, RMD_IV, out);
        if (out[0] == CV[0] && out[1] == CV[1] && out[2] == CV[2] && out[3] == CV[3]) {
            memcpy(m_out, m, sizeof(m));
            return 1;
        }
    }
    return 0;
}

/* ==================== BLOCK 2 SOLVER (Free CV -> Target, 119B padded) ==================== */

typedef struct {
    uint32_t T[4];
    uint32_t h[4];
    uint32_t D0, D1, D2, D3;
    uint32_t M0, M1, M2, M3, M4, M5, M8, M9, M13, M14, M15;
    uint32_t L0, L1, L2, L3, L4, L5;
    uint32_t R3, R4, R5, R6;
    uint32_t c_L4M8, c_L5M9, c_L13, c_L14, c_L6, c_R9, c_r9_delta;
    uint32_t c_R2_base, c_M11_R, c_M11_L, L54;
} B2Space;

static void init_b2_space(B2Space *sp, const uint32_t T[4],
                          uint32_t h0, uint32_t h1, uint32_t h2) {
    const uint32_t M_all = 0xFFFFFFFFu;
    const uint32_t KR0 = KR[0];
    memcpy(sp->T, T, sizeof(sp->T));
    sp->R4 = M_all - KR0 - 0x80000000u;
    sp->R3 = sp->R4;
    sp->R5 = 1u - KR0;
    sp->R6 = sp->R5;

    uint32_t h3 = rotr32(M_all, SR[1]) - f_rmd(3, 0u, h1, h2) - 952u - KR0;
    sp->h[0] = h0; sp->h[1] = h1; sp->h[2] = h2; sp->h[3] = h3;
    sp->D0 = T[0] - h1;
    sp->D1 = T[1] - h2;
    sp->D2 = T[2] - h3;
    sp->D3 = T[3] - h0;

    sp->M5  = 0u - h0 - f_rmd(3, h1, h2, h3) - KR0;
    sp->M14 = 952u;
    sp->M0  = rotr32(sp->R3, SR[3]) - h1 - M_all - KR0;
    sp->M9  = rotr32(sp->R4, SR[4]) - sp->R3 - KR0;
    sp->M2  = rotr32(sp->R5, SR[5]) - M_all - sp->R4 - KR0;
    sp->M4  = 0u - sp->R3 - sp->R6 - KR0;
    sp->M13 = 0x80000000u;
    sp->M15 = 0u;
    sp->M8  = 0u - KR0;
    sp->M1  = 0u - M_all - KR0;
    sp->M3  = 0u - KR0;

    sp->L0 = rotl32(h0 + (h1 ^ h2 ^ h3) + sp->M0, SL[0]);
    sp->L1 = rotl32(h3 + (sp->L0 ^ h1 ^ h2) + sp->M1, SL[1]);
    sp->L2 = rotl32(h2 + (sp->L1 ^ sp->L0 ^ h1) + sp->M2, SL[2]);
    sp->L3 = rotl32(h1 + (sp->L2 ^ sp->L1 ^ sp->L0) + sp->M3, SL[3]);
    sp->L4 = rotl32(sp->L0 + (sp->L3 ^ sp->L2 ^ sp->L1) + sp->M4, SL[4]);
    sp->L5 = rotl32(sp->L1 + (sp->L4 ^ sp->L3 ^ sp->L2) + sp->M5, SL[5]);

    sp->c_L4M8 = sp->L4 + sp->M8;
    sp->c_L5M9 = sp->L5 + sp->M9;
    sp->c_L13  = rotr32(sp->D0, SL[13]) - sp->M13;
    sp->c_L14  = (sp->D0 ^ sp->D1 ^ sp->D2) + sp->M14;
    sp->c_L6   = sp->L2 + (sp->L5 ^ sp->L4 ^ sp->L3);
    sp->c_R9   = sp->R5 + sp->R6 + KR0;
    sp->c_r9_delta = rotl32(sp->c_R9 - sp->c_L6, 7) + KR0;
    sp->c_R2_base = h2 + f_rmd(3, M_all, 0u, h1) + KR0;
    sp->c_M11_R = rotr32(sp->R6, SR[6]) - f_rmd(3, sp->R5, sp->R4, sp->R3) - KR0;
    sp->c_M11_L = rotr32(sp->D2, SL[11]);
    sp->L54 = sp->L5 ^ sp->L4;
}

static const uint32_t OFFS7[4] = { 0u, 1u, 0xFFFFFF80u, 0xFFFFFF81u };

static int verify_l8_hit(const B2Space *sp, uint32_t L8, uint32_t m_out[16]) {
    const uint32_t KR0 = KR[0];
    uint32_t U   = (rotr32(L8, 11) - sp->c_L4M8) ^ sp->L5 ^ L8;
    uint32_t L9  = rotl32(sp->c_L5M9 + U, 13);
    uint32_t L10 = (sp->c_L13 - L9) ^ sp->D1 ^ sp->D2;
    uint32_t L14 = rotl32(L10 + sp->c_L14, 9);
    uint32_t R13 = sp->D3 - L14;
    uint32_t base_l6 = rotr32(L10, 14) - rotr32(R13, 14) + sp->c_r9_delta;
    uint32_t UL9 = U ^ L9;
    uint32_t L1098 = L10 ^ L9 ^ L8;

    for (int k = 0; k < 4; k++) {
        uint32_t L6 = (base_l6 + OFFS7[k]) ^ UL9;
        uint32_t L7 = U ^ L8 ^ L6;
        uint32_t M6 = rotr32(L6, 7) - sp->c_L6;
        uint32_t R9 = rotl32(sp->c_R9 + M6, 7);
        uint32_t M10_R = rotr32(R13, 14) - R9 - KR0;
        uint32_t M10_L = rotr32(L10, 14) - L6 - (L9 ^ L8 ^ L7);
        if (M10_R != M10_L) continue;
        uint32_t M7 = rotr32(L7, 9) - sp->L3 - (L6 ^ sp->L54);
        uint32_t R2 = rotl32(sp->c_R2_base + M7, 9);
        uint32_t M11_R = sp->c_M11_R - R2;
        uint32_t M11_L = sp->c_M11_L - L7 - L1098;
        if (M11_R != M11_L) continue;

        uint32_t M12 = rotr32(sp->D1, 6) - L8 - (sp->D2 ^ L10 ^ L9);
        uint32_t m[16] = {
            sp->M0, sp->M1, sp->M2, sp->M3, sp->M4, sp->M5, M6, M7,
            sp->M8, sp->M9, M10_R, M11_R, M12, sp->M13, sp->M14, sp->M15
        };
        uint32_t out[4];
        ripemd128_compress_n(m, 15, sp->h, out);
        if (out[0] == sp->T[0] && out[1] == sp->T[1] &&
            out[2] == sp->T[2] && out[3] == sp->T[3]) {
            memcpy(m_out, m, sizeof(m));
            return 1;
        }
    }
    return 0;
}

typedef struct {
    const B2Space *sp;
    int tid;
    int nthreads;
    atomic_int *found;
    atomic_uint_fast64_t *iters;
    uint32_t win_m[16];
    int won;
} B2Worker;

static void *b2_worker_fn(void *argp) {
    B2Worker *w = (B2Worker *)argp;
    const B2Space *sp = w->sp;
    const uint32_t L5 = sp->L5, L3 = sp->L3, L54 = sp->L54;
    const uint32_t D12 = sp->D1 ^ sp->D2, D3 = sp->D3;
    const uint32_t c_L4M8 = sp->c_L4M8, c_L5M9 = sp->c_L5M9;
    const uint32_t c_L13 = sp->c_L13, c_L14 = sp->c_L14;
    const uint32_t c_r9_delta = sp->c_r9_delta;
    const uint32_t c_R2_base = sp->c_R2_base;
    const uint32_t c_M11_diff = sp->c_M11_R - sp->c_M11_L;
    /* Check M11_R == M11_L <=> c_M11_R - R2 == c_M11_L - L7 - L1098 <=> R2 - L7 - L1098 == c_M11_R - c_M11_L */

    uint64_t total = 1ULL << 32;
    uint64_t stride = (uint64_t)w->nthreads;
    uint64_t local_cnt = 0;

    for (uint64_t v = (uint64_t)w->tid; v < total; v += stride) {
        if ((local_cnt & 0xFFFFu) == 0u &&
            atomic_load_explicit(w->found, memory_order_relaxed)) break;
        local_cnt++;

        uint32_t L8 = (uint32_t)v;
        uint32_t U   = (rotr32(L8, 11) - c_L4M8) ^ L5 ^ L8;
        uint32_t L9  = rotl32(c_L5M9 + U, 13);
        uint32_t L10 = (c_L13 - L9) ^ D12;
        uint32_t L14 = rotl32(L10 + c_L14, 9);
        uint32_t R13 = D3 - L14;
        uint32_t base_l6 = rotr32(L10, 14) - rotr32(R13, 14) + c_r9_delta;
        uint32_t UL9 = U ^ L9;
        uint32_t UL8 = U ^ L8;
        uint32_t want_base = c_M11_diff + (L10 ^ L9 ^ L8);

        /* Offset 0 */
        uint32_t L6 = base_l6 ^ UL9;
        uint32_t L7 = UL8 ^ L6;
        uint32_t M7 = rotr32(L7, 9) - L3 - (L6 ^ L54);
        uint32_t R2 = rotl32(c_R2_base + M7, 9);
        if (R2 - L7 == want_base) goto hit_check;

        /* Offset 1 */
        L6 = (base_l6 + 1u) ^ UL9;
        L7 = UL8 ^ L6;
        M7 = rotr32(L7, 9) - L3 - (L6 ^ L54);
        R2 = rotl32(c_R2_base + M7, 9);
        if (R2 - L7 == want_base) goto hit_check;

        /* Offset 2 (-128) */
        L6 = (base_l6 + 0xFFFFFF80u) ^ UL9;
        L7 = UL8 ^ L6;
        M7 = rotr32(L7, 9) - L3 - (L6 ^ L54);
        R2 = rotl32(c_R2_base + M7, 9);
        if (R2 - L7 == want_base) goto hit_check;

        /* Offset 3 (-127) */
        L6 = (base_l6 + 0xFFFFFF81u) ^ UL9;
        L7 = UL8 ^ L6;
        M7 = rotr32(L7, 9) - L3 - (L6 ^ L54);
        R2 = rotl32(c_R2_base + M7, 9);
        if (R2 - L7 == want_base) goto hit_check;

        continue;

    hit_check:
        if (verify_l8_hit(sp, L8, w->win_m)) {
            w->won = 1;
            atomic_store_explicit(w->found, 1, memory_order_relaxed);
            break;
        }
    }
    atomic_fetch_add_explicit(w->iters, local_cnt, memory_order_relaxed);
    return NULL;
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static int solve_full_2blk(const uint32_t T[4], int nthreads, uint64_t seed,
                           uint8_t msg_out[119], double *t_b2, double *t_b1,
                           uint64_t *it_b2) {
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 3) nthreads = 3;

    uint64_t rng = seed ^ 0xA54FF53A5F1D36F1ULL;
    if (rng == 0) rng = 1;

    double t0 = now_sec();
    uint64_t total_iters = 0;
    uint32_t cv[4] = {0}, M2[16] = {0};
    int b2_ok = 0;

    for (int sp_idx = 0; sp_idx < 32 && !b2_ok; sp_idx++) {
        B2Space sp;
        uint32_t h0 = (uint32_t)splitmix64(&rng);
        uint32_t h1 = (uint32_t)splitmix64(&rng);
        uint32_t h2 = (uint32_t)splitmix64(&rng);
        init_b2_space(&sp, T, h0, h1, h2);

        atomic_int found = 0;
        atomic_uint_fast64_t iters = 0;
        pthread_t th[3];
        B2Worker wa[3];
        for (int t = 0; t < nthreads; t++) {
            memset(&wa[t], 0, sizeof(wa[t]));
            wa[t].sp = &sp;
            wa[t].tid = t;
            wa[t].nthreads = nthreads;
            wa[t].found = &found;
            wa[t].iters = &iters;
            pthread_create(&th[t], NULL, b2_worker_fn, &wa[t]);
        }
        for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
        total_iters += atomic_load(&iters);

        for (int t = 0; t < nthreads; t++) {
            if (wa[t].won) {
                memcpy(cv, sp.h, sizeof(cv));
                memcpy(M2, wa[t].win_m, sizeof(M2));
                b2_ok = 1;
                break;
            }
        }
    }
    *t_b2 = now_sec() - t0;
    *it_b2 = total_iters;
    if (!b2_ok) return 0;

    double t1 = now_sec();
    uint32_t M1[16];
    if (!solve_block1_o1(cv, seed + 777ULL, M1)) return 0;
    *t_b1 = now_sec() - t1;

    uint8_t buf[128];
    for (int i = 0; i < 16; i++) {
        buf[4 * i + 0]      = (uint8_t)(M1[i] & 0xffu);
        buf[4 * i + 1]      = (uint8_t)((M1[i] >> 8) & 0xffu);
        buf[4 * i + 2]      = (uint8_t)((M1[i] >> 16) & 0xffu);
        buf[4 * i + 3]      = (uint8_t)((M1[i] >> 24) & 0xffu);
        buf[64 + 4 * i + 0] = (uint8_t)(M2[i] & 0xffu);
        buf[64 + 4 * i + 1] = (uint8_t)((M2[i] >> 8) & 0xffu);
        buf[64 + 4 * i + 2] = (uint8_t)((M2[i] >> 16) & 0xffu);
        buf[64 + 4 * i + 3] = (uint8_t)((M2[i] >> 24) & 0xffu);
    }
    memcpy(msg_out, buf, 119);

    uint8_t dig[16], want[16];
    ripemd128_padded_n(msg_out, 119, 15, dig);
    for (int i = 0; i < 4; i++) {
        want[4 * i + 0] = (uint8_t)(T[i] & 0xffu);
        want[4 * i + 1] = (uint8_t)((T[i] >> 8) & 0xffu);
        want[4 * i + 2] = (uint8_t)((T[i] >> 16) & 0xffu);
        want[4 * i + 3] = (uint8_t)((T[i] >> 24) & 0xffu);
    }
    return memcmp(dig, want, 16) == 0;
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

static int run_self_test(int nthreads) {
    static const struct { const char *msg; const char *hex; } vecs[] = {
        { "", "cdf26213a150dc3ecb610f18f6b38b46" },
        { "a", "86be7afa339d0fc7cfc785e72f578d33" },
        { "abc", "c14a12199c66e4ba84636b0f69144c77" },
        { "message digest", "9e327b3d6e523062afc1132d7df9d1b8" },
        { "abcdefghijklmnopqrstuvwxyz", "fd2aa607f71dc8f510714922b371834e" },
        { "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq", "a1aa0689d0fafa2ddc22e88b49133a06" },
        { "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789", "d1e959eb179c911faea4624c60c5c702" }
    };
    for (size_t i = 0; i < sizeof(vecs) / sizeof(vecs[0]); i++) {
        uint8_t got[16], want[16];
        ripemd128_padded_n((const uint8_t *)vecs[i].msg, strlen(vecs[i].msg), 64, got);
        parse_hex16(vecs[i].hex, want);
        if (memcmp(got, want, 16) != 0) {
            fprintf(stderr, "SELF-TEST FAIL vector %zu\n", i);
            return 1;
        }
    }

    uint32_t T[4] = { 0u, 0u, 0u, 0u };
    uint8_t msg[119];
    double tb2 = 0.0, tb1 = 0.0;
    uint64_t itb2 = 0;
    if (!solve_full_2blk(T, nthreads, 1ULL, msg, &tb2, &tb1, &itb2)) {
        fprintf(stderr, "SELF-TEST FAIL N=15 2-block solve\n");
        return 1;
    }
    printf("SELF-TEST PASS (RIPEMD-128 7/7 official vectors + N=15 2-block 119B solved in %.3fs [b2=%.3fs, b1=%.6fs, iters=%" PRIu64 "])\n",
           tb2 + tb1, tb2, tb1, itb2);
    return 0;
}

int main(int argc, char **argv) {
    int self_test = 0;
    const char *target_hex = NULL;
    int nthreads = 3;
    uint64_t seed = 1ULL;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) self_test = 1;
        else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) seed = strtoull(argv[++i], NULL, 0);
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 3) nthreads = 3;
    if (self_test) return run_self_test(nthreads);
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <32-hex> [--threads 3] [--seed 1]\n", argv[0]);
        return 2;
    }

    uint8_t tgt[16];
    if (!parse_hex16(target_hex, tgt)) {
        fprintf(stderr, "Invalid 32-hex target: %s\n", target_hex);
        return 2;
    }
    uint32_t T[4];
    for (int i = 0; i < 4; i++) {
        T[i] = (uint32_t)tgt[4 * i] | ((uint32_t)tgt[4 * i + 1] << 8) |
               ((uint32_t)tgt[4 * i + 2] << 16) | ((uint32_t)tgt[4 * i + 3] << 24);
    }

    uint8_t msg[119];
    double tb2 = 0.0, tb1 = 0.0;
    uint64_t itb2 = 0;
    if (!solve_full_2blk(T, nthreads, seed, msg, &tb2, &tb1, &itb2)) {
        fprintf(stderr, "No solution found\n");
        return 1;
    }
    printf("HIT mode=padded_full_hash steps=15 message_bytes=119 target=%s time=%.3fs b2=%.3fs b1=%.6fs iters=%" PRIu64 " threads=%d\n",
           target_hex, tb2 + tb1, tb2, tb1, itb2, nthreads);
    printf("MESSAGE_HEX=");
    for (int i = 0; i < 119; i++) printf("%02x", msg[i]);
    printf("\n");
    return 0;
}
