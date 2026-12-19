/*
 * groestl_n1_solver.c — Standalone Portable C11 Preimage Solver for:
 *   1. Full Standard-Padded Groestl-256 (2011 SHA-3 Finalist) at N = 1 / 10 rounds
 *      (single 55-byte message block, standard IV, official padding)
 *   2. Full Standard-Padded Groestl-512 (2011 SHA-3 Finalist) at N = 1 / 14 rounds
 *      (single 119-byte message block, standard IV, official padding)
 *
 * Algebraic Method:
 *   - Exact MDS inversion of the truncated output transformation
 *     Omega_1(H*) = trunc(P_1(H*) ^ H*) = T, leaving 16 free left-passive bytes
 *     (4 per left column 0..3) in Groestl-256 and 38 free left-passive bytes
 *     ([2,3,4,4,5,6,7,7] per left column 0..7) in Groestl-512.
 *   - Transforming f_1(IV, M_0) = H* into D = B^{-1}(H* ^ IV) decouples all 8 rows
 *     of M_0 into independent cyclic byte-chains linked by AES S-box differences.
 *   - Ordering left-column MDS solves into an acyclic DAG eliminates fixed padding
 *     constraints directly:
 *       * Groestl-512 (119 B): cols 0..5 close all Row-3/Row-4/Row-7 padding cycles,
 *         and cols 6..7 (capacity 7/8 each) close all 7 remaining rows, leaving only
 *         two unfixed length-2 cycles (~2.5 tries, sub-millisecond).
 *       * Groestl-256 (55 B): cols 0,3 close fixed padding paths in rows {0,3,4,7},
 *         col 1 closes Row 6's padding cycle, and col 2 closes rows {1,2,5,6} while
 *         sweeping two free bytes (m0[3], m7[0]) (~2^{16} scalar lookups, ~2 ms).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread groestl_n1_solver.c -o groestl_n1_solver
 */

#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static const uint8_t AES_SBOX[256] = {
    0x63,0x7c,0x77,0x7b,0xf2,0x6b,0x6f,0xc5,0x30,0x01,0x67,0x2b,0xfe,0xd7,0xab,0x76,
    0xca,0x82,0xc9,0x7d,0xfa,0x59,0x47,0xf0,0xad,0xd4,0xa2,0xaf,0x9c,0xa4,0x72,0xc0,
    0xb7,0xfd,0x93,0x26,0x36,0x3f,0xf7,0xcc,0x34,0xa5,0xe5,0xf1,0x71,0xd8,0x31,0x15,
    0x04,0xc7,0x23,0xc3,0x18,0x96,0x05,0x9a,0x07,0x12,0x80,0xe2,0xeb,0x27,0xb2,0x75,
    0x09,0x83,0x2c,0x1a,0x1b,0x6e,0x5a,0xa0,0x52,0x3b,0xd6,0xb3,0x29,0xe3,0x2f,0x84,
    0x53,0xd1,0x00,0xed,0x20,0xfc,0xb1,0x5b,0x6a,0xcb,0xbe,0x39,0x4a,0x4c,0x58,0xcf,
    0xd0,0xef,0xaa,0xfb,0x43,0x4d,0x33,0x85,0x45,0xf9,0x02,0x7f,0x50,0x3c,0x9f,0xa8,
    0x51,0xa3,0x40,0x8f,0x92,0x9d,0x38,0xf5,0xbc,0xb6,0xda,0x21,0x10,0xff,0xf3,0xd2,
    0xcd,0x0c,0x13,0xec,0x5f,0x97,0x44,0x17,0xc4,0xa7,0x7e,0x3d,0x64,0x5d,0x19,0x73,
    0x60,0x81,0x4f,0xdc,0x22,0x2a,0x90,0x88,0x46,0xee,0xb8,0x14,0xde,0x5e,0x0b,0xdb,
    0xe0,0x32,0x3a,0x0a,0x49,0x06,0x24,0x5c,0xc2,0xd3,0xac,0x62,0x91,0x95,0xe4,0x79,
    0xe7,0xc8,0x37,0x6d,0x8d,0xd5,0x4e,0xa9,0x6c,0x56,0xf4,0xea,0x65,0x7a,0xae,0x08,
    0xba,0x78,0x25,0x2e,0x1c,0xa6,0xb4,0xc6,0xe8,0xdd,0x74,0x1f,0x4b,0xbd,0x8b,0x8a,
    0x70,0x3e,0xb5,0x66,0x48,0x03,0xf6,0x0e,0x61,0x35,0x57,0xb9,0x86,0xc1,0x1d,0x9e,
    0xe1,0xf8,0x98,0x11,0x69,0xd9,0x8e,0x94,0x9b,0x1e,0x87,0xe9,0xce,0x55,0x28,0xdf,
    0x8c,0xa1,0x89,0x0d,0xbf,0xe6,0x42,0x68,0x41,0x99,0x2d,0x0f,0xb0,0x54,0xbb,0x16
};

static uint8_t AES_INV[256];
static uint8_t GF_MUL[256][256];
static uint8_t GF_INV[256];
static uint8_t B_MAT[8][8];
static uint8_t B_INV[8][8];

static const uint8_t GROESTL_B_ROW[8] = { 2, 2, 3, 4, 5, 3, 5, 7 };
static const int SHP256[8] = { 0, 1, 2, 3, 4, 5, 6, 7 };
static const int SHQ256[8] = { 1, 3, 5, 7, 0, 2, 4, 6 };
static const int SHP512[8] = { 0, 1, 2, 3, 4, 5, 6, 11 };
static const int SHQ512[8] = { 1, 3, 5, 11, 0, 2, 4, 6 };

static void mat_inv_gf(int n, const uint8_t in[8][8], uint8_t out[8][8]) {
    uint8_t aug[8][16];
    memset(aug, 0, sizeof(aug));
    for (int r = 0; r < n; r++) {
        for (int c = 0; c < n; c++) aug[r][c] = in[r][c];
        aug[r][n + r] = 1;
    }
    for (int col = 0; col < n; col++) {
        int piv = col;
        while (piv < n && aug[piv][col] == 0) piv++;
        for (int j = 0; j < 2 * n; j++) {
            uint8_t tmp = aug[col][j]; aug[col][j] = aug[piv][j]; aug[piv][j] = tmp;
        }
        uint8_t ip = GF_INV[aug[col][col]];
        for (int j = 0; j < 2 * n; j++) aug[col][j] = GF_MUL[aug[col][j]][ip];
        for (int r = 0; r < n; r++) {
            if (r != col && aug[r][col] != 0) {
                uint8_t f = aug[r][col];
                for (int j = 0; j < 2 * n; j++) aug[r][j] ^= GF_MUL[f][aug[col][j]];
            }
        }
    }
    for (int r = 0; r < n; r++)
        for (int c = 0; c < n; c++) out[r][c] = aug[r][n + c];
}

static void init_tables(void) {
    for (int i = 0; i < 256; i++) AES_INV[AES_SBOX[i]] = (uint8_t)i;
    for (int a = 0; a < 256; a++) {
        for (int b = 0; b < 256; b++) {
            uint8_t res = 0, aa = (uint8_t)a, bb = (uint8_t)b;
            for (int k = 0; k < 8; k++) {
                if (bb & 1) res ^= aa;
                uint8_t hi = aa & 0x80u;
                aa = (uint8_t)(aa << 1);
                if (hi) aa ^= 0x1bu;
                bb >>= 1;
            }
            GF_MUL[a][b] = res;
        }
    }
    GF_INV[0] = 0;
    for (int a = 1; a < 256; a++) {
        for (int b = 1; b < 256; b++) {
            if (GF_MUL[a][b] == 1) { GF_INV[a] = (uint8_t)b; break; }
        }
    }
    for (int r = 0; r < 8; r++)
        for (int c = 0; c < 8; c++)
            B_MAT[r][c] = GROESTL_B_ROW[(c - r + 8) % 8];
    mat_inv_gf(8, B_MAT, B_INV);
}

static void groestl_perm(uint8_t *state, int cols, int rounds, int is_q) {
    uint8_t A[8][16], tmp[8][16];
    const int *sh = (cols == 8) ? (is_q ? SHQ256 : SHP256) : (is_q ? SHQ512 : SHP512);
    for (int c = 0; c < cols; c++)
        for (int r = 0; r < 8; r++) A[r][c] = state[r + 8 * c];
    for (int rnd = 0; rnd < rounds; rnd++) {
        if (!is_q) {
            for (int c = 0; c < cols; c++) A[0][c] ^= (uint8_t)((c << 4) ^ rnd);
        } else {
            for (int r = 0; r < 7; r++)
                for (int c = 0; c < cols; c++) A[r][c] ^= 0xffu;
            for (int c = 0; c < cols; c++) A[7][c] ^= (uint8_t)((0xffu ^ (c << 4)) ^ rnd);
        }
        for (int r = 0; r < 8; r++)
            for (int c = 0; c < cols; c++) A[r][c] = AES_SBOX[A[r][c]];
        for (int r = 0; r < 8; r++)
            for (int c = 0; c < cols; c++) tmp[r][c] = A[r][(c + sh[r]) % cols];
        for (int c = 0; c < cols; c++) {
            for (int r = 0; r < 8; r++) {
                uint8_t v = 0;
                for (int k = 0; k < 8; k++) v ^= GF_MUL[B_MAT[r][k]][tmp[k][c]];
                A[r][c] = v;
            }
        }
    }
    for (int c = 0; c < cols; c++)
        for (int r = 0; r < 8; r++) state[r + 8 * c] = A[r][c];
}

static void groestl_hash(const uint8_t *msg, size_t len, int bits, int rounds, uint8_t *digest) {
    int cols = (bits <= 256) ? 8 : 16;
    size_t l = (size_t)(8 * cols);
    size_t rem = (len + 1 + 8) % l;
    size_t zpad = (l - rem) % l;
    size_t total = len + 1 + zpad + 8;
    uint64_t w = (uint64_t)(total / l);
    uint8_t *padded = (uint8_t *)calloc(total, 1);
    if (!padded) return;
    if (len > 0) memcpy(padded, msg, len);
    padded[len] = 0x80u;
    for (int i = 0; i < 8; i++) padded[total - 8 + i] = (uint8_t)((w >> (56 - 8 * i)) & 0xffu);

    uint8_t h[128], p[128], q[128];
    memset(h, 0, sizeof(h));
    h[l - 2] = (uint8_t)((bits >> 8) & 0xffu);
    h[l - 1] = (uint8_t)(bits & 0xffu);
    for (size_t off = 0; off < total; off += l) {
        const uint8_t *m = padded + off;
        for (size_t i = 0; i < l; i++) { p[i] = (uint8_t)(h[i] ^ m[i]); q[i] = m[i]; }
        groestl_perm(p, cols, rounds, 0);
        groestl_perm(q, cols, rounds, 1);
        for (size_t i = 0; i < l; i++) h[i] ^= (uint8_t)(p[i] ^ q[i]);
    }
    memcpy(p, h, l);
    groestl_perm(p, cols, rounds, 0);
    for (size_t i = 0; i < l; i++) p[i] ^= h[i];
    memcpy(digest, p + (l - (size_t)(bits / 8)), (size_t)(bits / 8));
    free(padded);
}

static inline uint8_t rc_p0(int r, int c) { return (r == 0) ? (uint8_t)(c << 4) : 0; }
static inline uint8_t rc_q0(int r, int c) { return (r == 7) ? (uint8_t)(0xffu ^ (c << 4)) : 0xffu; }

/* =========================================================================
 * 1. Groestl-256 N = 1 / 10 Single-Block (55 B) Preimage Solver
 * ========================================================================= */
static inline uint8_t eq256(const uint8_t IV[8][8], int r, int c, uint8_t u, uint8_t v) {
    int uc = (c + SHP256[r]) & 7;
    int vc = (c + SHQ256[r]) & 7;
    return (uint8_t)(AES_SBOX[u ^ IV[r][uc] ^ rc_p0(r, uc)] ^ AES_SBOX[v ^ rc_q0(r, vc)]);
}
static inline uint8_t fwd256(const uint8_t IV[8][8], int r, int c, uint8_t u, uint8_t d) {
    int uc = (c + SHP256[r]) & 7;
    int vc = (c + SHQ256[r]) & 7;
    return (uint8_t)(AES_INV[AES_SBOX[u ^ IV[r][uc] ^ rc_p0(r, uc)] ^ d] ^ rc_q0(r, vc));
}
static inline uint8_t bwd256(const uint8_t IV[8][8], int r, int c, uint8_t v, uint8_t d) {
    int uc = (c + SHP256[r]) & 7;
    int vc = (c + SHQ256[r]) & 7;
    return (uint8_t)(AES_INV[AES_SBOX[v ^ rc_q0(r, vc)] ^ d] ^ IV[r][uc] ^ rc_p0(r, uc));
}

static void eval_D_col8(const uint8_t H[8][8], const uint8_t IV[8][8], int c, uint8_t out[8]) {
    uint8_t vec[8];
    for (int r = 0; r < 8; r++) vec[r] = (uint8_t)(H[r][c] ^ IV[r][c]);
    for (int r = 0; r < 8; r++) {
        uint8_t s = 0;
        for (int k = 0; k < 8; k++) s ^= GF_MUL[B_INV[r][k]][vec[k]];
        out[r] = s;
    }
}

static void set_col256(uint8_t H[8][8], const uint8_t IV[8][8], int c,
                       const int l_pas[4], const int in_r[4], const uint8_t invM[8][8],
                       const uint8_t want[4], uint8_t outD[8]) {
    for (int i = 0; i < 4; i++) H[l_pas[i]][c] = 0;
    uint8_t baseD[8];
    eval_D_col8(H, IV, c, baseD);
    uint8_t diff[4];
    for (int i = 0; i < 4; i++) diff[i] = (uint8_t)(want[i] ^ baseD[in_r[i]]);
    for (int i = 0; i < 4; i++) {
        uint8_t s = 0;
        for (int k = 0; k < 4; k++) s ^= GF_MUL[invM[i][k]][diff[k]];
        H[l_pas[i]][c] = s;
    }
    eval_D_col8(H, IV, c, outD);
}

static int solve_groestl256_n1(const uint8_t target[32], uint8_t msg_out[55]) {
    uint8_t IV[8][8];
    memset(IV, 0, sizeof(IV));
    IV[6][7] = 0x01; IV[7][7] = 0x00;

    uint8_t T[8][8];
    memset(T, 0, sizeof(T));
    for (int c = 4; c < 8; c++)
        for (int r = 0; r < 8; r++) T[r][c] = target[r + 8 * (c - 4)];

    int active[8][8];
    memset(active, 0, sizeof(active));
    for (int c = 4; c < 8; c++)
        for (int r = 0; r < 8; r++) active[r][(c + SHP256[r]) & 7] = 1;

    int l_pas[4][4];
    for (int c = 0; c < 4; c++) {
        int idx = 0;
        for (int r = 0; r < 8; r++) if (!active[r][c]) l_pas[c][idx++] = r;
    }

    const int in_c03[4] = { 0, 3, 4, 7 };
    const int in_c1[4]  = { 3, 4, 6, 7 };
    const int in_c2[4]  = { 1, 2, 5, 6 };

    uint8_t inv_c0[8][8], inv_c1[8][8], inv_c2[8][8], inv_c3[8][8];
    uint8_t sub[8][8];
    const int *ins_arr[4] = { in_c03, in_c1, in_c2, in_c03 };
    uint8_t (*invs[4])[8] = { inv_c0, inv_c1, inv_c2, inv_c3 };
    for (int c = 0; c < 4; c++) {
        memset(sub, 0, sizeof(sub));
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) sub[i][j] = B_INV[ins_arr[c][i]][l_pas[c][j]];
        mat_inv_gf(4, sub, invs[c]);
    }

    /* Precompute Omega_1 4x4 inverses for cols 4..7 */
    int act_r[4][4], pas_r[4][4], yl_r[4][4], yr_r[4][4];
    uint8_t om_inv[4][8][8];
    for (int ci = 0; ci < 4; ci++) {
        int c = ci + 4, ia = 0, ip = 0, il = 0, ir = 0;
        for (int r = 0; r < 8; r++) {
            if (active[r][c]) act_r[ci][ia++] = r; else pas_r[ci][ip++] = r;
            if (((c + SHP256[r]) & 7) < 4) yl_r[ci][il++] = r; else yr_r[ci][ir++] = r;
        }
        memset(sub, 0, sizeof(sub));
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) sub[i][j] = B_MAT[act_r[ci][i]][yl_r[ci][j]];
        mat_inv_gf(4, sub, om_inv[ci]);
    }

    for (int outer = 0; outer < 256; outer++) {
        uint8_t H[8][8];
        memset(H, 0, sizeof(H));
        H[0][4] = (uint8_t)outer;
        for (int ci = 0; ci < 4; ci++) {
            int c = ci + 4;
            uint8_t Y[8] = {0};
            for (int i = 0; i < 4; i++) {
                int r = yr_r[ci][i], cc = (c + SHP256[r]) & 7;
                Y[r] = AES_SBOX[H[r][cc] ^ rc_p0(r, cc)];
            }
            uint8_t rhs[4];
            for (int i = 0; i < 4; i++) {
                int r = act_r[ci][i];
                uint8_t v = (uint8_t)(T[r][c] ^ H[r][c]);
                for (int j = 0; j < 4; j++) v ^= GF_MUL[B_MAT[r][yr_r[ci][j]]][Y[yr_r[ci][j]]];
                rhs[i] = v;
            }
            for (int i = 0; i < 4; i++) {
                uint8_t s = 0;
                for (int j = 0; j < 4; j++) s ^= GF_MUL[om_inv[ci][i][j]][rhs[j]];
                int r = yl_r[ci][i], cc = (c + SHP256[r]) & 7;
                Y[r] = s;
                H[r][cc] = (uint8_t)(AES_INV[s] ^ rc_p0(r, cc));
            }
            for (int i = 0; i < 4; i++) {
                int r = pas_r[ci][i];
                uint8_t v = T[r][c];
                for (int k = 0; k < 8; k++) v ^= GF_MUL[B_MAT[r][k]][Y[k]];
                H[r][c] = v;
            }
        }

        uint8_t D[8][8];
        for (int c = 4; c < 8; c++) {
            uint8_t dc[8]; eval_D_col8(H, IV, c, dc);
            for (int r = 0; r < 8; r++) D[r][c] = dc[r];
        }

        uint8_t m0[8] = {0}, m1[8] = {0}, m2[8] = {0}, m3[8] = {0};
        uint8_t m4[8] = {0}, m5[8] = {0}, m6[8] = {0}, m7[8] = {0};

        /* Fixed segments from cols 4..7 */
        m7[7] = 0x01; m7[6] = 0x80;
        m7[5] = fwd256(IV, 7, 7, m7[6], D[7][7]);
        m7[4] = fwd256(IV, 7, 6, m7[5], D[7][6]);
        m7[3] = fwd256(IV, 7, 5, m7[4], D[7][5]);
        m7[2] = fwd256(IV, 7, 4, m7[3], D[7][4]);
        uint8_t want_D70 = eq256(IV, 7, 0, m7[7], m7[6]);

        m3[7] = 0; m3[3] = fwd256(IV, 3, 4, m3[7], D[3][4]);
        uint8_t want_D30 = eq256(IV, 3, 0, m3[3], m3[7]);

        m4[7] = 0; m4[3] = bwd256(IV, 4, 7, m4[7], D[4][7]);
        uint8_t want_D43 = eq256(IV, 4, 3, m4[7], m4[3]);

        m4[0] = 0; m4[4] = fwd256(IV, 4, 4, m4[0], D[4][4]);
        uint8_t want_D40 = eq256(IV, 4, 0, m4[4], m4[0]);

        m0[7] = 0;
        m0[0] = fwd256(IV, 0, 7, m0[7], D[0][7]);
        m0[6] = bwd256(IV, 0, 6, m0[7], D[0][6]);
        m0[5] = bwd256(IV, 0, 5, m0[6], D[0][5]);
        m0[4] = bwd256(IV, 0, 4, m0[5], D[0][4]);
        m0[1] = 0;
        uint8_t want_D00 = eq256(IV, 0, 0, m0[0], m0[1]);

        uint8_t dc0[8], w0[4] = { want_D00, want_D30, want_D40, want_D70 };
        set_col256(H, IV, 0, l_pas[0], in_c03, inv_c0, w0, dc0);
        for (int r = 0; r < 8; r++) D[r][0] = dc0[r];

        /* Precompute Row 3 cyc 2 & Row 4 cyc 2 lookup tables */
        int16_t r3_c2_x1[256], r4_c2_x2[256];
        for (int i = 0; i < 256; i++) { r3_c2_x1[i] = -1; r4_c2_x2[i] = -1; }
        for (int x1 = 0; x1 < 256; x1++) {
            uint8_t x5 = fwd256(IV, 3, 6, (uint8_t)x1, D[3][6]);
            r3_c2_x1[eq256(IV, 3, 2, x5, (uint8_t)x1)] = (int16_t)x1;
        }
        for (int x2 = 0; x2 < 256; x2++) {
            uint8_t x6 = fwd256(IV, 4, 6, (uint8_t)x2, D[4][6]);
            r4_c2_x2[eq256(IV, 4, 2, x6, (uint8_t)x2)] = (int16_t)x2;
        }

        m3[0] = 0; m3[4] = fwd256(IV, 3, 5, m3[0], D[3][5]);
        uint8_t want_D31 = eq256(IV, 3, 1, m3[4], m3[0]);
        m4[1] = 0; m4[5] = fwd256(IV, 4, 5, m4[1], D[4][5]);
        uint8_t want_D41 = eq256(IV, 4, 1, m4[5], m4[1]);
        m3[2] = 0; m3[6] = fwd256(IV, 3, 7, m3[2], D[3][7]);
        uint8_t want_D33 = eq256(IV, 3, 3, m3[6], m3[2]);

        /* Precompute fixed Row 1, Row 6 segments independent of col 1, 2, 3 */
        m1[7] = 0;
        m1[1] = fwd256(IV, 1, 6, m1[7], D[1][6]);
        m1[3] = fwd256(IV, 1, 0, m1[1], D[1][0]);
        m1[5] = bwd256(IV, 1, 4, m1[7], D[1][4]);
        uint8_t want_D12 = eq256(IV, 1, 2, m1[3], m1[5]);

        m6[0] = 0;
        m6[2] = bwd256(IV, 6, 4, m6[0], D[6][4]);
        m6[4] = bwd256(IV, 6, 6, m6[2], D[6][6]);
        m6[6] = bwd256(IV, 6, 0, m6[4], D[6][0]);
        uint8_t want_D62 = eq256(IV, 6, 2, m6[0], m6[6]);

        m7[1] = 0;
        uint8_t want_D73 = eq256(IV, 7, 3, m7[2], m7[1]);

        /* Sweep m0[3] (0..255) x m7[0] (0..255) */
        for (int x03 = 0; x03 < 256; x03++) {
            m0[3] = (uint8_t)x03;
            uint8_t want_D03 = eq256(IV, 0, 3, m0[3], m0[4]);
            uint8_t dc3[8], w3[4] = { want_D03, want_D33, want_D43, want_D73 };
            set_col256(H, IV, 3, l_pas[3], in_c03, inv_c3, w3, dc3);
            for (int r = 0; r < 8; r++) D[r][3] = dc3[r];

            m6[7] = 0;
            m6[1] = bwd256(IV, 6, 3, m6[7], D[6][3]);
            m6[3] = bwd256(IV, 6, 5, m6[1], D[6][5]);
            m6[5] = bwd256(IV, 6, 7, m6[3], D[6][7]);
            uint8_t want_D61 = eq256(IV, 6, 1, m6[7], m6[5]);

            /* Partial Row 2 & Row 5 walks before col 1 */
            m2[7] = 0;
            m2[2] = fwd256(IV, 2, 5, m2[7], D[2][5]);
            m2[5] = fwd256(IV, 2, 0, m2[2], D[2][0]);
            m2[0] = fwd256(IV, 2, 3, m2[5], D[2][3]);
            m2[3] = fwd256(IV, 2, 6, m2[0], D[2][6]);

            m5[7] = 0;
            m5[2] = bwd256(IV, 5, 5, m5[7], D[5][5]);
            m5[5] = bwd256(IV, 5, 0, m5[2], D[5][0]);
            m5[0] = bwd256(IV, 5, 3, m5[5], D[5][3]);
            m5[3] = bwd256(IV, 5, 6, m5[0], D[5][6]);

            for (int x70 = 0; x70 < 256; x70++) {
                m7[0] = (uint8_t)x70;
                uint8_t want_D71 = eq256(IV, 7, 1, m7[0], m7[7]);
                uint8_t dc1[8], w1[4] = { want_D31, want_D41, want_D61, want_D71 };
                set_col256(H, IV, 1, l_pas[1], in_c1, inv_c1, w1, dc1);
                for (int r = 0; r < 8; r++) D[r][1] = dc1[r];

                m2[6] = fwd256(IV, 2, 1, m2[3], D[2][1]);
                m2[1] = fwd256(IV, 2, 4, m2[6], D[2][4]);
                m2[4] = fwd256(IV, 2, 7, m2[1], D[2][7]);
                uint8_t want_D22 = eq256(IV, 2, 2, m2[4], m2[7]);

                m5[6] = bwd256(IV, 5, 1, m5[3], D[5][1]);
                m5[1] = bwd256(IV, 5, 4, m5[6], D[5][4]);
                m5[4] = bwd256(IV, 5, 7, m5[1], D[5][7]);
                uint8_t want_D52 = eq256(IV, 5, 2, m5[7], m5[4]);

                uint8_t dc2[8], w2[4] = { want_D12, want_D22, want_D52, want_D62 };
                set_col256(H, IV, 2, l_pas[2], in_c2, inv_c2, w2, dc2);

                if (dc2[7] != eq256(IV, 7, 2, m7[1], m7[0])) continue;
                m0[2] = fwd256(IV, 0, 1, m0[1], D[0][1]);
                if (dc2[0] != eq256(IV, 0, 2, m0[2], m0[3])) continue;
                if (r3_c2_x1[dc2[3]] < 0 || r4_c2_x2[dc2[4]] < 0) continue;

                /* Check Row 1 even cycle: eqs 7, 1, 3, 5 */
                int found_r1 = 0;
                for (int x10 = 0; x10 < 256; x10++) {
                    uint8_t x12 = fwd256(IV, 1, 7, (uint8_t)x10, D[1][7]);
                    uint8_t x14 = fwd256(IV, 1, 1, x12, D[1][1]);
                    uint8_t x16 = fwd256(IV, 1, 3, x14, D[1][3]);
                    if (fwd256(IV, 1, 5, x16, D[1][5]) == (uint8_t)x10) {
                        m1[0] = (uint8_t)x10; m1[2] = x12; m1[4] = x14; m1[6] = x16;
                        found_r1 = 1;
                        break;
                    }
                }
                if (!found_r1) continue;

                m3[1] = (uint8_t)r3_c2_x1[dc2[3]];
                m3[5] = fwd256(IV, 3, 6, m3[1], D[3][6]);
                m4[2] = (uint8_t)r4_c2_x2[dc2[4]];
                m4[6] = fwd256(IV, 4, 6, m4[2], D[4][6]);

                uint8_t *rows[8] = { m0, m1, m2, m3, m4, m5, m6, m7 };
                uint8_t blk[64];
                for (int c = 0; c < 8; c++)
                    for (int r = 0; r < 8; r++) blk[r + 8 * c] = rows[r][c];
                memcpy(msg_out, blk, 55);
                uint8_t chk[32];
                groestl_hash(msg_out, 55, 256, 1, chk);
                if (memcmp(chk, target, 32) == 0) return 1;
            }
        }
    }
    return 0;
}

/* =========================================================================
 * 2. Groestl-512 N = 1 / 14 Single-Block (119 B) Preimage Solver
 * ========================================================================= */
static inline uint8_t eq512(const uint8_t IV[8][16], int r, int c, uint8_t u, uint8_t v) {
    int uc = (c + SHP512[r]) & 15;
    int vc = (c + SHQ512[r]) & 15;
    return (uint8_t)(AES_SBOX[u ^ IV[r][uc] ^ rc_p0(r, uc)] ^ AES_SBOX[v ^ rc_q0(r, vc)]);
}
static inline uint8_t fwd512(const uint8_t IV[8][16], int r, int c, uint8_t u, uint8_t d) {
    int uc = (c + SHP512[r]) & 15;
    int vc = (c + SHQ512[r]) & 15;
    return (uint8_t)(AES_INV[AES_SBOX[u ^ IV[r][uc] ^ rc_p0(r, uc)] ^ d] ^ rc_q0(r, vc));
}
static inline uint8_t bwd512(const uint8_t IV[8][16], int r, int c, uint8_t v, uint8_t d) {
    int uc = (c + SHP512[r]) & 15;
    int vc = (c + SHQ512[r]) & 15;
    return (uint8_t)(AES_INV[AES_SBOX[v ^ rc_q0(r, vc)] ^ d] ^ IV[r][uc] ^ rc_p0(r, uc));
}

static void eval_D_col16(const uint8_t H[8][16], const uint8_t IV[8][16], int c, uint8_t out[8]) {
    uint8_t vec[8];
    for (int r = 0; r < 8; r++) vec[r] = (uint8_t)(H[r][c] ^ IV[r][c]);
    for (int r = 0; r < 8; r++) {
        uint8_t s = 0;
        for (int k = 0; k < 8; k++) s ^= GF_MUL[B_INV[r][k]][vec[k]];
        out[r] = s;
    }
}

static void solve_open_row512(const uint8_t IV[8][16], const uint8_t D[8][16], int r,
                              int fix_idx, uint8_t fix_val, uint8_t free_seed,
                              uint8_t m_row[16], uint8_t *w6, uint8_t *w7) {
    int nxt_c[16], nxt_v[16], prv_c[16], prv_u[16];
    for (int i = 0; i < 16; i++) { nxt_c[i] = -1; prv_c[i] = -1; }
    for (int c = 0; c < 16; c++) {
        if (c == 6 || c == 7) continue;
        int u = (c + SHP512[r]) & 15;
        int v = (c + SHQ512[r]) & 15;
        nxt_c[u] = c; nxt_v[u] = v;
        prv_c[v] = c; prv_u[v] = u;
    }
    int known[16];
    memset(known, 0, sizeof(known));
    m_row[fix_idx] = fix_val;
    known[fix_idx] = 1;
    int cnt = 1;
    while (cnt < 16) {
        int changed = 1;
        while (changed) {
            changed = 0;
            for (int u = 0; u < 16; u++) {
                if (!known[u]) continue;
                if (nxt_c[u] >= 0 && !known[nxt_v[u]]) {
                    int v = nxt_v[u];
                    m_row[v] = fwd512(IV, r, nxt_c[u], m_row[u], D[r][nxt_c[u]]);
                    known[v] = 1; cnt++; changed = 1;
                }
                if (prv_c[u] >= 0 && !known[prv_u[u]]) {
                    int v = prv_u[u];
                    m_row[v] = bwd512(IV, r, prv_c[u], m_row[u], D[r][prv_c[u]]);
                    known[v] = 1; cnt++; changed = 1;
                }
            }
        }
        if (cnt < 16) {
            for (int i = 0; i < 16; i++) {
                if (!known[i]) { m_row[i] = free_seed; known[i] = 1; cnt++; break; }
            }
        }
    }
    *w6 = eq512(IV, r, 6, m_row[(6 + SHP512[r]) & 15], m_row[(6 + SHQ512[r]) & 15]);
    *w7 = eq512(IV, r, 7, m_row[(7 + SHP512[r]) & 15], m_row[(7 + SHQ512[r]) & 15]);
}

static int solve_r3_len2(const uint8_t IV[8][16], const uint8_t D[8][16], int k,
                         uint8_t *out_u, uint8_t *out_v) {
    int u_idx = (k + 3) & 15;
    (void)u_idx;
    for (int x0 = 0; x0 < 256; x0++) {
        uint8_t x1 = fwd512(IV, 3, k, (uint8_t)x0, D[3][k]);
        if (fwd512(IV, 3, k + 8, x1, D[3][k + 8]) == (uint8_t)x0) {
            *out_u = (uint8_t)x0; *out_v = x1; return 1;
        }
    }
    return 0;
}

static int solve_groestl512_n1(const uint8_t target[64], uint8_t msg_out[119]) {
    uint8_t IV[8][16], T[8][16];
    memset(IV, 0, sizeof(IV));
    IV[6][15] = 0x02; IV[7][15] = 0x00;
    memset(T, 0, sizeof(T));
    for (int c = 8; c < 16; c++)
        for (int r = 0; r < 8; r++) T[r][c] = target[r + 8 * (c - 8)];

    int active[8][16];
    memset(active, 0, sizeof(active));
    for (int c = 8; c < 16; c++)
        for (int r = 0; r < 8; r++) active[r][(c + SHP512[r]) & 15] = 1;

    int l_pas[8][8], l_cnt[8];
    for (int c = 0; c < 8; c++) {
        l_cnt[c] = 0;
        for (int r = 0; r < 8; r++) if (!active[r][c]) l_pas[c][l_cnt[c]++] = r;
    }

    /* Step 1: Invert Omega_1(H*) = T (triangular c = 15..8) */
    uint8_t H[8][16];
    int ok_om = 0;
    for (int seed = 0; seed < 256 && !ok_om; seed++) {
        memset(H, 0, sizeof(H));
        H[7][8] = (uint8_t)seed; H[7][9] = 0; H[7][10] = 0;
        for (int c = 15; c >= 11; c--) {
            int yl[8], yr[8], nl = 0, nr = 0;
            for (int r = 0; r < 8; r++) {
                if (((c + SHP512[r]) & 15) < 8) yl[nl++] = r; else yr[nr++] = r;
            }
            H[0][c] = 0;
            uint8_t Y[8] = {0};
            for (int i = 0; i < nr; i++) {
                int r = yr[i], cc = (c + SHP512[r]) & 15;
                Y[r] = AES_SBOX[H[r][cc] ^ rc_p0(r, cc)];
            }
            for (int i = 1; i < nl; i++) {
                int r = yl[i], cc = (c + SHP512[r]) & 15;
                Y[r] = 0;
                H[r][cc] = (uint8_t)(AES_INV[0] ^ rc_p0(r, cc));
            }
            int r0 = yl[0];
            uint8_t rhs0 = (uint8_t)(T[0][c] ^ H[0][c]);
            for (int k = 0; k < 8; k++) if (k != r0) rhs0 ^= GF_MUL[B_MAT[0][k]][Y[k]];
            Y[r0] = GF_MUL[rhs0][GF_INV[B_MAT[0][r0]]];
            int cc0 = (c + SHP512[r0]) & 15;
            H[r0][cc0] = (uint8_t)(AES_INV[Y[r0]] ^ rc_p0(r0, cc0));
            for (int r = 1; r < 8; r++) {
                uint8_t v = T[r][c];
                for (int k = 0; k < 8; k++) v ^= GF_MUL[B_MAT[r][k]][Y[k]];
                H[r][c] = v;
            }
        }
        /* c = 10 */
        {
            int c = 10; H[0][10] = 0;
            uint8_t Y[8] = {0};
            for (int r = 0; r < 6; r++) {
                int cc = (c + SHP512[r]) & 15;
                Y[r] = AES_SBOX[H[r][cc] ^ rc_p0(r, cc)];
            }
            uint8_t rhs[2], sub2[8][8], inv2[8][8];
            int rr[2] = { 0, 7 };
            for (int i = 0; i < 2; i++) {
                uint8_t v = (uint8_t)(T[rr[i]][c] ^ H[rr[i]][c]);
                for (int k = 0; k < 6; k++) v ^= GF_MUL[B_MAT[rr[i]][k]][Y[k]];
                rhs[i] = v;
            }
            memset(sub2, 0, sizeof(sub2));
            sub2[0][0] = B_MAT[0][6]; sub2[0][1] = B_MAT[0][7];
            sub2[1][0] = B_MAT[7][6]; sub2[1][1] = B_MAT[7][7];
            mat_inv_gf(2, sub2, inv2);
            Y[6] = (uint8_t)(GF_MUL[inv2[0][0]][rhs[0]] ^ GF_MUL[inv2[0][1]][rhs[1]]);
            Y[7] = (uint8_t)(GF_MUL[inv2[1][0]][rhs[0]] ^ GF_MUL[inv2[1][1]][rhs[1]]);
            for (int r = 6; r <= 7; r++) {
                int cc = (c + SHP512[r]) & 15;
                H[r][cc] = (uint8_t)(AES_INV[Y[r]] ^ rc_p0(r, cc));
            }
            for (int r = 1; r < 7; r++) {
                uint8_t v = T[r][c];
                for (int k = 0; k < 8; k++) v ^= GF_MUL[B_MAT[r][k]][Y[k]];
                H[r][c] = v;
            }
        }
        /* c = 9, 8 */
        ok_om = 1;
        for (int c = 9; c >= 8; c--) {
            uint8_t Y[8] = {0};
            for (int r = 1; r < 7; r++) {
                int cc = (c + SHP512[r]) & 15;
                Y[r] = AES_SBOX[H[r][cc] ^ rc_p0(r, cc)];
            }
            uint8_t base0 = T[0][c], base7 = (uint8_t)(T[7][c] ^ H[7][c]);
            for (int k = 1; k < 7; k++) {
                base0 ^= GF_MUL[B_MAT[0][k]][Y[k]];
                base7 ^= GF_MUL[B_MAT[7][k]][Y[k]];
            }
            uint8_t i07 = GF_INV[B_MAT[0][7]], i77 = GF_INV[B_MAT[7][7]];
            int found = 0;
            for (int h0 = 0; h0 < 256; h0++) {
                uint8_t s0 = AES_SBOX[(uint8_t)h0 ^ rc_p0(0, c)];
                uint8_t y7a = GF_MUL[(uint8_t)(base0 ^ (uint8_t)h0 ^ GF_MUL[B_MAT[0][0]][s0])][i07];
                uint8_t y7b = GF_MUL[(uint8_t)(base7 ^ GF_MUL[B_MAT[7][0]][s0])][i77];
                if (y7a == y7b) {
                    H[0][c] = (uint8_t)h0; Y[0] = s0; Y[7] = y7a;
                    int cc7 = (c + SHP512[7]) & 15;
                    H[7][cc7] = (uint8_t)(AES_INV[y7a] ^ rc_p0(7, cc7));
                    for (int r = 1; r < 7; r++) {
                        uint8_t v = T[r][c];
                        for (int k = 0; k < 8; k++) v ^= GF_MUL[B_MAT[r][k]][Y[k]];
                        H[r][c] = v;
                    }
                    found = 1; break;
                }
            }
            if (!found) { ok_om = 0; break; }
        }
    }
    if (!ok_om) return 0;

    uint8_t D[8][16], dc[8];
    for (int c = 8; c < 16; c++) {
        eval_D_col16(H, IV, c, dc);
        for (int r = 0; r < 8; r++) D[r][c] = dc[r];
    }

    uint8_t m3[16] = {0}, m4[16] = {0};
    /* Col 3: D[3,3] and D[7,3] */
    {
        uint8_t m7_4 = bwd512(IV, 7, 9, 0x01, D[7][9]);
        uint8_t m7_9 = bwd512(IV, 7, 14, m7_4, D[7][14]);
        uint8_t want_D73 = eq512(IV, 7, 3, 0x80, m7_9);
        m3[14] = 0; m3[6] = fwd512(IV, 3, 11, m3[14], D[3][11]);
        uint8_t want_D33 = eq512(IV, 3, 3, m3[6], m3[14]);
        uint8_t sub2[8][8], inv2[8][8], b3[8];
        memset(sub2, 0, sizeof(sub2));
        sub2[0][0] = B_INV[3][l_pas[3][0]]; sub2[0][1] = B_INV[3][l_pas[3][1]];
        sub2[1][0] = B_INV[7][l_pas[3][0]]; sub2[1][1] = B_INV[7][l_pas[3][1]];
        mat_inv_gf(2, sub2, inv2);
        eval_D_col16(H, IV, 3, b3);
        uint8_t d0 = (uint8_t)(want_D33 ^ b3[3]), d1 = (uint8_t)(want_D73 ^ b3[7]);
        H[l_pas[3][0]][3] ^= (uint8_t)(GF_MUL[inv2[0][0]][d0] ^ GF_MUL[inv2[0][1]][d1]);
        H[l_pas[3][1]][3] ^= (uint8_t)(GF_MUL[inv2[1][0]][d0] ^ GF_MUL[inv2[1][1]][d1]);
        eval_D_col16(H, IV, 3, dc); for (int r = 0; r < 8; r++) D[r][3] = dc[r];
    }
    /* Col 0: D[3,0] */
    {
        m3[11] = 0; m3[3] = fwd512(IV, 3, 8, m3[11], D[3][8]);
        uint8_t w = eq512(IV, 3, 0, m3[3], m3[11]);
        eval_D_col16(H, IV, 0, dc);
        H[l_pas[0][0]][0] ^= GF_MUL[(uint8_t)(w ^ dc[3])][GF_INV[B_INV[3][l_pas[0][0]]]];
        eval_D_col16(H, IV, 0, dc); for (int r = 0; r < 8; r++) D[r][0] = dc[r];
    }
    /* Col 4: D[3,4] and D[4,4] */
    {
        m3[15] = 0; m3[7] = fwd512(IV, 3, 12, m3[15], D[3][12]);
        uint8_t w34 = eq512(IV, 3, 4, m3[7], m3[15]);
        m4[4] = 0;
        m4[0] = fwd512(IV, 4, 0, m4[4], D[4][0]);
        m4[12] = fwd512(IV, 4, 12, m4[0], D[4][12]);
        m4[8] = fwd512(IV, 4, 8, m4[12], D[4][8]);
        uint8_t w44 = eq512(IV, 4, 4, m4[8], m4[4]);
        uint8_t sub2[8][8], inv2[8][8], b4[8];
        memset(sub2, 0, sizeof(sub2));
        sub2[0][0] = B_INV[3][l_pas[4][0]]; sub2[0][1] = B_INV[3][l_pas[4][1]];
        sub2[1][0] = B_INV[4][l_pas[4][0]]; sub2[1][1] = B_INV[4][l_pas[4][1]];
        mat_inv_gf(2, sub2, inv2);
        eval_D_col16(H, IV, 4, b4);
        uint8_t d0 = (uint8_t)(w34 ^ b4[3]), d1 = (uint8_t)(w44 ^ b4[4]);
        H[l_pas[4][0]][4] ^= (uint8_t)(GF_MUL[inv2[0][0]][d0] ^ GF_MUL[inv2[0][1]][d1]);
        H[l_pas[4][1]][4] ^= (uint8_t)(GF_MUL[inv2[1][0]][d0] ^ GF_MUL[inv2[1][1]][d1]);
        eval_D_col16(H, IV, 4, dc); for (int r = 0; r < 8; r++) D[r][4] = dc[r];
    }
    /* Col 1: D[3,1] */
    {
        m3[12] = 0; m3[4] = fwd512(IV, 3, 9, m3[12], D[3][9]);
        uint8_t w = eq512(IV, 3, 1, m3[4], m3[12]);
        eval_D_col16(H, IV, 1, dc);
        H[l_pas[1][0]][1] ^= GF_MUL[(uint8_t)(w ^ dc[3])][GF_INV[B_INV[3][l_pas[1][0]]]];
        eval_D_col16(H, IV, 1, dc); for (int r = 0; r < 8; r++) D[r][1] = dc[r];
    }
    /* Col 5: D[3,5] and D[4,5] */
    {
        m3[0] = 0; m3[8] = fwd512(IV, 3, 13, m3[0], D[3][13]);
        uint8_t w35 = eq512(IV, 3, 5, m3[8], m3[0]);
        m4[5] = 0;
        m4[1] = fwd512(IV, 4, 1, m4[5], D[4][1]);
        m4[13] = fwd512(IV, 4, 13, m4[1], D[4][13]);
        m4[9] = fwd512(IV, 4, 9, m4[13], D[4][9]);
        uint8_t w45 = eq512(IV, 4, 5, m4[9], m4[5]);
        uint8_t sub2[8][8], inv2[8][8], b5[8];
        memset(sub2, 0, sizeof(sub2));
        sub2[0][0] = B_INV[3][l_pas[5][0]]; sub2[0][1] = B_INV[3][l_pas[5][1]];
        sub2[1][0] = B_INV[4][l_pas[5][0]]; sub2[1][1] = B_INV[4][l_pas[5][1]];
        mat_inv_gf(2, sub2, inv2);
        eval_D_col16(H, IV, 5, b5);
        uint8_t d0 = (uint8_t)(w35 ^ b5[3]), d1 = (uint8_t)(w45 ^ b5[4]);
        H[l_pas[5][0]][5] ^= (uint8_t)(GF_MUL[inv2[0][0]][d0] ^ GF_MUL[inv2[0][1]][d1]);
        H[l_pas[5][1]][5] ^= (uint8_t)(GF_MUL[inv2[1][0]][d0] ^ GF_MUL[inv2[1][1]][d1]);
        eval_D_col16(H, IV, 5, dc); for (int r = 0; r < 8; r++) D[r][5] = dc[r];
    }
    /* Col 2: D[3,2] */
    {
        m3[13] = 0; m3[5] = fwd512(IV, 3, 10, m3[13], D[3][10]);
        uint8_t w = eq512(IV, 3, 2, m3[5], m3[13]);
        eval_D_col16(H, IV, 2, dc);
        H[l_pas[2][0]][2] ^= GF_MUL[(uint8_t)(w ^ dc[3])][GF_INV[B_INV[3][l_pas[2][0]]]];
        eval_D_col16(H, IV, 2, dc); for (int r = 0; r < 8; r++) D[r][2] = dc[r];
    }

    const int rows_67[7] = { 0, 1, 2, 4, 5, 6, 7 };
    uint8_t sub7[8][8], inv_c6[8][8], inv_c7[8][8];
    memset(sub7, 0, sizeof(sub7));
    for (int i = 0; i < 7; i++)
        for (int j = 0; j < 7; j++) sub7[i][j] = B_INV[rows_67[i]][l_pas[6][j]];
    mat_inv_gf(7, sub7, inv_c6);
    memset(sub7, 0, sizeof(sub7));
    for (int i = 0; i < 7; i++)
        for (int j = 0; j < 7; j++) sub7[i][j] = B_INV[rows_67[i]][l_pas[7][j]];
    mat_inv_gf(7, sub7, inv_c7);

    uint8_t m0[16], m1[16], m2[16], m5[16], m6[16], m7[16];
    uint8_t w6_1, w7_1, w6_2, w7_2, w6_5, w7_5, w6_6, w7_6, w6_7, w7_7;
    solve_open_row512(IV, D, 1, 15, 0, 0, m1, &w6_1, &w7_1);
    solve_open_row512(IV, D, 2, 15, 0, 0, m2, &w6_2, &w7_2);
    solve_open_row512(IV, D, 5, 15, 0, 0, m5, &w6_5, &w7_5);
    solve_open_row512(IV, D, 6, 15, 0, 0, m6, &w6_6, &w7_6);
    solve_open_row512(IV, D, 7, 15, 0x01, 0, m7, &w6_7, &w7_7);

    m4[15] = 0;
    m4[11] = fwd512(IV, 4, 11, m4[15], D[4][11]);
    m4[3] = bwd512(IV, 4, 15, m4[15], D[4][15]);
    m4[7] = bwd512(IV, 4, 3, m4[3], D[4][3]);
    uint8_t w7_4 = eq512(IV, 4, 7, m4[11], m4[7]);

    /* Independent tweak: fs0 solves col 7 (Row 3 cyc 7), then fs4 solves col 6 (Row 3 cyc 6)! */
    for (int fs0 = 0; fs0 < 256; fs0++) {
        uint8_t w6_0, w7_0;
        solve_open_row512(IV, D, 0, 15, 0, (uint8_t)fs0, m0, &w6_0, &w7_0);
        uint8_t want7[7] = { w7_0, w7_1, w7_2, w7_4, w7_5, w7_6, w7_7 };
        for (int i = 0; i < 7; i++) H[l_pas[7][i]][7] = 0;
        uint8_t b7[8]; eval_D_col16(H, IV, 7, b7);
        for (int i = 0; i < 7; i++) {
            uint8_t s = 0;
            for (int j = 0; j < 7; j++) s ^= GF_MUL[inv_c7[i][j]][(uint8_t)(want7[j] ^ b7[rows_67[j]])];
            H[l_pas[7][i]][7] = s;
        }
        eval_D_col16(H, IV, 7, dc); for (int r = 0; r < 8; r++) D[r][7] = dc[r];
        uint8_t u7, v7;
        if (!solve_r3_len2(IV, D, 7, &u7, &v7)) continue;

        for (int fs4 = 0; fs4 < 256; fs4++) {
            m4[6] = (uint8_t)fs4;
            m4[2] = fwd512(IV, 4, 2, m4[6], D[4][2]);
            m4[14] = fwd512(IV, 4, 14, m4[2], D[4][14]);
            m4[10] = fwd512(IV, 4, 10, m4[14], D[4][10]);
            uint8_t w6_4 = eq512(IV, 4, 6, m4[10], m4[6]);
            uint8_t want6[7] = { w6_0, w6_1, w6_2, w6_4, w6_5, w6_6, w6_7 };
            for (int i = 0; i < 7; i++) H[l_pas[6][i]][6] = 0;
            uint8_t b6[8]; eval_D_col16(H, IV, 6, b6);
            for (int i = 0; i < 7; i++) {
                uint8_t s = 0;
                for (int j = 0; j < 7; j++) s ^= GF_MUL[inv_c6[i][j]][(uint8_t)(want6[j] ^ b6[rows_67[j]])];
                H[l_pas[6][i]][6] = s;
            }
            eval_D_col16(H, IV, 6, dc); for (int r = 0; r < 8; r++) D[r][6] = dc[r];
            uint8_t u6, v6;
            if (!solve_r3_len2(IV, D, 6, &u6, &v6)) continue;

            m3[9] = u6; m3[1] = v6;
            m3[10] = u7; m3[2] = v7;
            uint8_t *rows[8] = { m0, m1, m2, m3, m4, m5, m6, m7 };
            uint8_t blk[128];
            for (int c = 0; c < 16; c++)
                for (int r = 0; r < 8; r++) blk[r + 8 * c] = rows[r][c];
            memcpy(msg_out, blk, 119);
            uint8_t chk[64];
            groestl_hash(msg_out, 119, 512, 1, chk);
            if (memcmp(chk, target, 64) == 0) return 1;
        }
    }
    return 0;
}

static int parse_hex(const char *s, uint8_t *out, size_t nbytes) {
    if (strlen(s) != 2 * nbytes) return 0;
    for (size_t i = 0; i < nbytes; i++) {
        unsigned v = 0;
        if (sscanf(s + 2 * i, "%2x", &v) != 1) return 0;
        out[i] = (uint8_t)v;
    }
    return 1;
}

static void print_hex(const uint8_t *buf, size_t len) {
    for (size_t i = 0; i < len; i++) printf("%02x", buf[i]);
}

static int check_vec(const uint8_t *msg, size_t len, int bits, const char *exp_hex) {
    uint8_t got[64], exp[64];
    int rounds = (bits == 256) ? 10 : 14;
    if (!parse_hex(exp_hex, exp, (size_t)(bits / 8))) return 0;
    groestl_hash(msg, len, bits, rounds, got);
    return memcmp(got, exp, (size_t)(bits / 8)) == 0;
}

static int self_test(void) {
    const uint8_t fox[] = "The quick brown fox jumps over the lazy dog";
    if (!check_vec(NULL, 0, 256,
        "1a52d11d550039be16107f9c58db9ebcc417f16f736adb2502567119f0083467") ||
        !check_vec(fox, 43, 256,
        "8c7ad62eb26a21297bc39c2d7293b4bd4d3399fa8afab29e970471739e28b301") ||
        !check_vec(NULL, 0, 512,
        "6d3ad29d279110eef3adbd66de2a0345a77baede1557f5d099fce0c03d6dc2ba"
        "8e6d4a6633dfbd66053c20faa87d1a11f39a7fbe4a6c2f009801370308fc4ad8")) {
        fprintf(stderr, "SELF-TEST FAIL: full-round Groestl KAT mismatch\n");
        return 0;
    }
    uint8_t z256[32] = {0}, r256[32], z512[64] = {0}, r512[64];
    for (int i = 0; i < 32; i++) r256[i] = (uint8_t)(i * 37 + 11);
    for (int i = 0; i < 64; i++) r512[i] = (uint8_t)(i * 53 + 7);
    uint8_t m256[55], m512[119];

    double t0 = now_sec();
    if (!solve_groestl256_n1(z256, m256)) { fprintf(stderr, "FAIL: 256 zero\n"); return 0; }
    double dt_z256 = (now_sec() - t0) * 1e3;
    t0 = now_sec();
    if (!solve_groestl256_n1(r256, m256)) { fprintf(stderr, "FAIL: 256 rand\n"); return 0; }
    double dt_r256 = (now_sec() - t0) * 1e3;
    t0 = now_sec();
    if (!solve_groestl512_n1(z512, m512)) { fprintf(stderr, "FAIL: 512 zero\n"); return 0; }
    double dt_z512 = (now_sec() - t0) * 1e3;
    t0 = now_sec();
    if (!solve_groestl512_n1(r512, m512)) { fprintf(stderr, "FAIL: 512 rand\n"); return 0; }
    double dt_r512 = (now_sec() - t0) * 1e3;

    printf("self-test OK (3/3 full-round Groestl-256/512 KATs + Groestl-256 N=1 [zero=%.3f ms, rand=%.3f ms] + Groestl-512 N=1 [zero=%.3f ms, rand=%.3f ms])\n",
           dt_z256, dt_r256, dt_z512, dt_r512);
    return 1;
}

int main(int argc, char **argv) {
    init_tables();
    int do_selftest = 0, mode_512 = -1;
    const char *target_hex = NULL, *out_path = NULL;
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) do_selftest = 1;
        else if (strcmp(argv[i], "--mode") == 0 && i + 1 < argc) {
            const char *m = argv[++i];
            if (strcmp(m, "512") == 0) mode_512 = 1;
            else if (strcmp(m, "256") == 0) mode_512 = 0;
            else { fprintf(stderr, "Unknown --mode %s (use 256 or 512)\n", m); return 1; }
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc) out_path = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) i++;
    }
    if (do_selftest) return self_test() ? 0 : 1;
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <64|128-hex> [--mode 256|512] [--out <file>] [--threads 1]\n", argv[0]);
        return 1;
    }
    size_t tlen = strlen(target_hex);
    if (mode_512 < 0) {
        if (tlen == 64) mode_512 = 0;
        else if (tlen == 128) mode_512 = 1;
        else { fprintf(stderr, "Invalid target length %zu\n", tlen); return 1; }
    }
    uint8_t target[64], msg[128];
    size_t nbytes = mode_512 ? 64 : 32;
    size_t mlen = mode_512 ? 119 : 55;
    if (!parse_hex(target_hex, target, nbytes)) { fprintf(stderr, "Invalid hex target\n"); return 1; }
    double t0 = now_sec();
    int ok = mode_512 ? solve_groestl512_n1(target, msg) : solve_groestl256_n1(target, msg);
    double dt_ms = (now_sec() - t0) * 1e3;
    if (!ok) { fprintf(stderr, "Solve failed\n"); return 1; }
    if (out_path) {
        FILE *f = fopen(out_path, "wb");
        if (!f || fwrite(msg, 1, mlen, f) != mlen) { if (f) fclose(f); return 1; }
        fclose(f);
    }
    printf("mode=%s\n", mode_512 ? "groestl-512-n1" : "groestl-256-n1");
    printf("target=%s\n", target_hex);
    printf("msg_len=%zu\n", mlen);
    printf("elapsed_ms=%.3f\n", dt_ms);
    if (!out_path) { printf("msg_hex="); print_hex(msg, mlen); printf("\n"); }
    return 0;
}
