/*
 * Standalone CPU Preimage Solver for 1-Round Whirlpool (ISO/IEC 10118-3)
 * (N = 1 / 10 full rounds, 512-bit digest, Standard IV = 0^{512},
 *  Official ISO/IEC 10118-3 Padding, Arbitrary 512-Bit Target).
 *
 * Algebraic Method (Zero-Search Deterministic O(1) Row-Commutator Construction):
 *   Let P(X) = MixRows(ShiftColumns(SubBytes(X))).
 *   One 1-round Whirlpool compression step is:
 *     H' = H ^ M ^ MR(SC(SB(H ^ M) ^ SB(H))) ^ RC[1].
 *   Because SB(H ^ M) ^ SB(H) vanishes at every byte where M[r,c] == 0:
 *   1. Final Padding Block (M_pad, message length = 5121 bytes = 80*64 + 1):
 *      M_pad is nonzero only at (0,0)=m0, (0,1)=0x80, (7,6)=0xa0, (7,7)=0x08.
 *      Rows 2,3,4,7 are unaffected by MR(SC(Delta)), immediately fixing H_prev
 *      on those rows, which determines Delta[7,6], Delta[7,7] (fixing rows 5,6),
 *      and a 1-byte lookup fixes (H_prev[0,0], m0) -> row 0 -> Delta[0,1] -> row 1.
 *      Inverts the final padded block for H_prev in O(1) (< 10 us) for every target T.
 *   2. Prefix Construction (H_0 = 0^{512} -> H_prev in exactly 80 blocks = 5120 bytes):
 *      Express each row residual H[r] ^ H_prev[r] in the invertible MDS row basis
 *      C[0,*], ..., C[7,*] via C^{-1}.
 *      - Phase 1 (4 blocks): Fix all 8 C[0,*] coordinates (rows 1..7 in parallel in
 *        2 blocks, row 0 in 2 blocks; RC[1] cancels across every pair of blocks).
 *      - Phase 2A (56 blocks = 7 x 8): For each source row r_src = 1..7, apply two
 *        4-block commutator sandwiches (A, Mk, A, Mk) with kick Mk at (0, r_src).
 *        Both A and Mk cancel identically on Row 0 and Row r_src, injecting pure
 *        MDS basis vectors C[c,*] * comm(h, u, a) into Row (r_src+c)%8 for all 6
 *        columns c in 1..7 with (r_src+c)%8 != 0 simultaneously. Two commutators
 *        cover 256/256 bytes of GF(2^8) for every (h, u != 0).
 *      - Phase 2B (16 blocks): Fix the 7 off-zero coordinates of Row 0 (c = 1..7),
 *        running r_src = 2..7 in parallel (kicked from Row 1, 8 blocks) and r_src = 1
 *        (kicked from Row 2, 8 blocks).
 *      - Phase 3 (4 blocks): Fix the 7 remaining diagonal coordinates (Row c, col c)
 *        for c = 1..7 simultaneously using Row 0 with free RC[1] kick (2 block pairs).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread whirlpool_n1_solver.c -o whirlpool_n1_solver
 */

#define _POSIX_C_SOURCE 200809L

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static uint8_t SBOX[256];
static uint8_t C_MAT[8][8];
static uint8_t C_INV[8][8];
static uint8_t RC1[64];

static uint8_t gf_mul(uint8_t a, uint8_t b) {
    uint8_t p = 0;
    for (int i = 0; i < 8; i++) {
        if (b & 1u) p ^= a;
        uint8_t hi = a & 0x80u;
        a = (uint8_t)(a << 1);
        if (hi) a ^= 0x1Du;
        b >>= 1;
    }
    return p;
}

static uint8_t gf_inv(uint8_t a) {
    uint8_t r = 1, b = a;
    for (int i = 0; i < 7; i++) {
        b = gf_mul(b, b);
        r = gf_mul(r, b);
    }
    return r;
}

static void init_tables(void) {
    static const uint8_t E[16] = {
        0x1, 0xB, 0x9, 0xC, 0xD, 0x6, 0xF, 0x3,
        0xE, 0x8, 0x7, 0x4, 0xA, 0x2, 0x5, 0x0
    };
    static const uint8_t R_box[16] = {
        0x7, 0xC, 0xB, 0xD, 0xE, 0x4, 0x9, 0xF,
        0x6, 0x3, 0x8, 0xA, 0x2, 0x5, 0x1, 0x0
    };
    uint8_t E_inv[16];
    for (int i = 0; i < 16; i++) E_inv[E[i]] = (uint8_t)i;
    for (int x = 0; x < 256; x++) {
        uint8_t u = (uint8_t)(x >> 4), v = (uint8_t)(x & 0xFu);
        uint8_t u1 = E[u], v1 = E_inv[v];
        uint8_t t = R_box[u1 ^ v1];
        uint8_t u2 = E[u1 ^ t], v2 = E_inv[v1 ^ t];
        SBOX[x] = (uint8_t)((u2 << 4) | v2);
    }

    static const uint8_t C_ROW0[8] = { 1, 1, 4, 1, 8, 5, 2, 9 };
    for (int j = 0; j < 8; j++) {
        for (int c = 0; c < 8; c++) {
            C_MAT[j][c] = C_ROW0[(c - j + 8) & 7];
        }
    }

    /* Invert C_MAT over GF(2^8) */
    uint8_t A[8][16];
    for (int r = 0; r < 8; r++) {
        for (int c = 0; c < 8; c++) {
            A[r][c] = C_MAT[r][c];
            A[r][8 + c] = (r == c) ? 1u : 0u;
        }
    }
    for (int col = 0; col < 8; col++) {
        int piv = col;
        while (piv < 8 && A[piv][col] == 0) piv++;
        if (piv != col) {
            for (int k = 0; k < 16; k++) {
                uint8_t tmp = A[col][k]; A[col][k] = A[piv][k]; A[piv][k] = tmp;
            }
        }
        uint8_t inv_p = gf_inv(A[col][col]);
        for (int k = 0; k < 16; k++) A[col][k] = gf_mul(A[col][k], inv_p);
        for (int r = 0; r < 8; r++) {
            if (r != col && A[r][col] != 0) {
                uint8_t f = A[r][col];
                for (int k = 0; k < 16; k++) A[r][k] ^= gf_mul(f, A[col][k]);
            }
        }
    }
    for (int r = 0; r < 8; r++) {
        for (int c = 0; c < 8; c++) C_INV[r][c] = A[r][8 + c];
    }

    memset(RC1, 0, sizeof(RC1));
    for (int c = 0; c < 8; c++) RC1[c] = SBOX[c];
}

static void round_P(const uint8_t st[64], uint8_t out[64]) {
    uint8_t s[64], sc[64];
    for (int i = 0; i < 64; i++) s[i] = SBOX[st[i]];
    for (int r = 0; r < 8; r++) {
        for (int c = 0; c < 8; c++) {
            sc[8 * r + c] = s[8 * ((r - c + 8) & 7) + c];
        }
    }
    for (int r = 0; r < 8; r++) {
        for (int c = 0; c < 8; c++) {
            uint8_t acc = 0;
            for (int j = 0; j < 8; j++) acc ^= gf_mul(sc[8 * r + j], C_MAT[j][c]);
            out[8 * r + c] = acc;
        }
    }
}

static void compress_1r(const uint8_t H[64], const uint8_t M[64], uint8_t out[64]) {
    uint8_t X[64], PX[64], PH[64];
    for (int i = 0; i < 64; i++) X[i] = H[i] ^ M[i];
    round_P(X, PX);
    round_P(H, PH);
    for (int i = 0; i < 64; i++) out[i] = PX[i] ^ PH[i] ^ X[i] ^ RC1[i];
}

static void whirlpool_1r_hash(const uint8_t *msg, size_t len, uint8_t out[64]) {
    uint8_t H[64];
    memset(H, 0, sizeof(H));
    size_t full_blocks = len / 64;
    for (size_t b = 0; b < full_blocks; b++) {
        uint8_t nextH[64];
        compress_1r(H, msg + 64 * b, nextH);
        memcpy(H, nextH, 64);
    }
    size_t rem = len % 64;
    uint8_t pad[128];
    memset(pad, 0, sizeof(pad));
    memcpy(pad, msg + 64 * full_blocks, rem);
    pad[rem] = 0x80u;
    size_t pad_len = (rem < 32) ? 64 : 128;
    uint64_t bitlen = (uint64_t)len * 8ULL;
    for (int i = 0; i < 8; i++) {
        pad[pad_len - 1 - i] = (uint8_t)((bitlen >> (8 * i)) & 0xFFu);
    }
    for (size_t off = 0; off < pad_len; off += 64) {
        uint8_t nextH[64];
        compress_1r(H, pad + off, nextH);
        memcpy(H, nextH, 64);
    }
    memcpy(out, H, 64);
}

static void to_c_coords(const uint8_t row8[8], uint8_t coords[8]) {
    for (int c = 0; c < 8; c++) {
        uint8_t acc = 0;
        for (int j = 0; j < 8; j++) acc ^= gf_mul(row8[j], C_INV[j][c]);
        coords[c] = acc;
    }
}

static inline uint8_t comm_val(uint8_t h, uint8_t u, uint8_t a) {
    return SBOX[h ^ a] ^ SBOX[h] ^ SBOX[h ^ u ^ a] ^ SBOX[h ^ u];
}

static bool find_pair_comm(uint8_t h, uint8_t u, uint8_t want, uint8_t *a1_out, uint8_t *a2_out) {
    int16_t rev[256];
    for (int i = 0; i < 256; i++) rev[i] = -1;
    for (int a = 0; a < 256; a++) {
        uint8_t v = comm_val(h, u, (uint8_t)a);
        if (rev[v] < 0) rev[v] = (int16_t)a;
    }
    if (rev[want] >= 0) {
        *a1_out = (uint8_t)rev[want];
        *a2_out = 0;
        return true;
    }
    for (int v1 = 0; v1 < 256; v1++) {
        if (rev[v1] < 0) continue;
        uint8_t v2 = (uint8_t)(want ^ (uint8_t)v1);
        if (rev[v2] >= 0) {
            *a1_out = (uint8_t)rev[v1];
            *a2_out = (uint8_t)rev[v2];
            return true;
        }
    }
    return false;
}

static uint8_t find_nonzero_kick(uint8_t h) {
    for (int k = 1; k < 256; k++) {
        if ((SBOX[h ^ (uint8_t)k] ^ SBOX[h]) != 0) return (uint8_t)k;
    }
    return 1;
}

#define PREFIX_BLOCKS 80
#define MSG_LEN (PREFIX_BLOCKS * 64 + 1) /* 5121 bytes */

static bool solve_whirlpool_1r(const uint8_t target[64], uint8_t msg_out[MSG_LEN]) {
    uint8_t M_pad[64];
    memset(M_pad, 0, sizeof(M_pad));
    M_pad[1] = 0x80u;
    uint64_t bitlen = (uint64_t)MSG_LEN * 8ULL; /* 40968 = 0xA008 */
    M_pad[62] = (uint8_t)((bitlen >> 8) & 0xFFu);
    M_pad[63] = (uint8_t)(bitlen & 0xFFu);

    /* Step 1: Invert final padding block for H_prev and m0 */
    uint8_t H_prev[64];
    memset(H_prev, 0, sizeof(H_prev));
    static const int plain_rows[4] = { 2, 3, 4, 7 };
    for (int i = 0; i < 4; i++) {
        int r = plain_rows[i];
        for (int c = 0; c < 8; c++) H_prev[8 * r + c] = target[8 * r + c] ^ M_pad[8 * r + c];
    }
    uint8_t d76 = SBOX[H_prev[62] ^ M_pad[62]] ^ SBOX[H_prev[62]];
    uint8_t d77 = SBOX[H_prev[63] ^ M_pad[63]] ^ SBOX[H_prev[63]];
    for (int c = 0; c < 8; c++) {
        H_prev[8 * 5 + c] = target[8 * 5 + c] ^ M_pad[8 * 5 + c] ^ gf_mul(C_MAT[6][c], d76);
        H_prev[8 * 6 + c] = target[8 * 6 + c] ^ M_pad[8 * 6 + c] ^ gf_mul(C_MAT[7][c], d77);
    }

    uint8_t want00 = target[0] ^ RC1[0];
    uint8_t h00 = 0, m0 = 0, d00 = 0;
    bool ok00 = false;
    for (int h = 0; h < 256 && !ok00; h++) {
        for (int m = 0; m < 256; m++) {
            uint8_t d = SBOX[h ^ m] ^ SBOX[h];
            if ((uint8_t)(h ^ m ^ d) == want00) {
                h00 = (uint8_t)h; m0 = (uint8_t)m; d00 = d;
                ok00 = true;
                break;
            }
        }
    }
    if (!ok00) return false;
    M_pad[0] = m0;
    H_prev[0] = h00;
    for (int c = 1; c < 8; c++) {
        H_prev[c] = target[c] ^ RC1[c] ^ M_pad[c] ^ gf_mul(C_MAT[0][c], d00);
    }
    uint8_t d01 = SBOX[H_prev[1] ^ 0x80u] ^ SBOX[H_prev[1]];
    for (int c = 0; c < 8; c++) {
        H_prev[8 * 1 + c] = target[8 * 1 + c] ^ M_pad[8 * 1 + c] ^ gf_mul(C_MAT[1][c], d01);
    }

    /* Step 2: Drive H from 0^{512} to H_prev in 80 blocks */
    uint8_t H[64];
    memset(H, 0, sizeof(H));
    int bidx = 0;

    #define PUSH_BLK(M_arr) do { \
        memcpy(msg_out + 64 * bidx, (M_arr), 64); \
        bidx++; \
        uint8_t nextH[64]; \
        compress_1r(H, (M_arr), nextH); \
        memcpy(H, nextH, 64); \
    } while (0)

    const uint8_t alpha = C_INV[0][0];

    /* Phase 1A (2 blocks): Fix C[0,*] coordinate of rows 1..7 in parallel */
    uint8_t M1[64], M2[64];
    memset(M1, 0, sizeof(M1));
    memset(M2, 0, sizeof(M2));
    for (int r = 1; r < 8; r++) {
        uint8_t diff[8], coords[8];
        for (int c = 0; c < 8; c++) diff[c] = H[8 * r + c] ^ H_prev[8 * r + c];
        to_c_coords(diff, coords);
        uint8_t want_c0 = coords[0];
        uint8_t h = H[8 * r];
        bool ok = false;
        for (int a1 = 0; a1 < 256 && !ok; a1++) {
            uint8_t d1 = SBOX[h ^ a1] ^ SBOX[h];
            uint8_t h1 = (uint8_t)(h ^ a1 ^ d1);
            uint8_t w1 = d1 ^ gf_mul(alpha, (uint8_t)a1);
            for (int a2 = 0; a2 < 256; a2++) {
                uint8_t d2 = SBOX[h1 ^ a2] ^ SBOX[h1];
                uint8_t w2 = d2 ^ gf_mul(alpha, (uint8_t)a2);
                if ((uint8_t)(w1 ^ w2) == want_c0) {
                    M1[8 * r] = (uint8_t)a1;
                    M2[8 * r] = (uint8_t)a2;
                    ok = true;
                    break;
                }
            }
        }
        if (!ok) return false;
    }
    PUSH_BLK(M1);
    PUSH_BLK(M2);

    /* Phase 1B (2 blocks): Fix C[0,*] coordinate of row 0 */
    memset(M1, 0, sizeof(M1));
    memset(M2, 0, sizeof(M2));
    {
        uint8_t diff[8], coords[8];
        for (int c = 0; c < 8; c++) diff[c] = H[c] ^ H_prev[c];
        to_c_coords(diff, coords);
        uint8_t want_c0 = coords[0];
        uint8_t h = H[0];
        bool ok = false;
        for (int a1 = 0; a1 < 256 && !ok; a1++) {
            uint8_t d1 = SBOX[h ^ a1] ^ SBOX[h];
            uint8_t h1 = (uint8_t)(h ^ a1 ^ d1 ^ RC1[0]);
            uint8_t w1 = d1 ^ gf_mul(alpha, (uint8_t)a1);
            for (int a2 = 0; a2 < 256; a2++) {
                uint8_t d2 = SBOX[h1 ^ a2] ^ SBOX[h1];
                uint8_t w2 = d2 ^ gf_mul(alpha, (uint8_t)a2);
                if ((uint8_t)(w1 ^ w2) == want_c0) {
                    M1[0] = (uint8_t)a1;
                    M2[0] = (uint8_t)a2;
                    ok = true;
                    break;
                }
            }
        }
        if (!ok) return false;
    }
    PUSH_BLK(M1);
    PUSH_BLK(M2);

    /* Phase 2A (56 blocks = 7 x 8): For r_src = 1..7, fix all 6 cols c in 1..7 with (r_src+c)%8 != 0 */
    for (int r_src = 1; r_src < 8; r_src++) {
        uint8_t h0k_b2 = H[r_src] ^ RC1[r_src];
        uint8_t k = find_nonzero_kick(h0k_b2);
        uint8_t dk = SBOX[h0k_b2 ^ k] ^ SBOX[h0k_b2];
        uint8_t u1[8];
        for (int c = 0; c < 8; c++) u1[c] = gf_mul(C_MAT[r_src][c], dk);

        uint8_t A1[64], A2[64], Mk[64];
        memset(A1, 0, sizeof(A1));
        memset(A2, 0, sizeof(A2));
        memset(Mk, 0, sizeof(Mk));
        Mk[r_src] = k;

        for (int c = 1; c < 8; c++) {
            int r_t = (r_src + c) & 7;
            if (r_t == 0) continue;
            uint8_t diff[8], coords[8];
            for (int j = 0; j < 8; j++) diff[j] = H[8 * r_t + j] ^ H_prev[8 * r_t + j];
            to_c_coords(diff, coords);
            if (!find_pair_comm(H[8 * r_src + c], u1[c], coords[c], &A1[8 * r_src + c], &A2[8 * r_src + c])) {
                return false;
            }
        }
        PUSH_BLK(A1); PUSH_BLK(Mk); PUSH_BLK(A1); PUSH_BLK(Mk);
        PUSH_BLK(A2); PUSH_BLK(Mk); PUSH_BLK(A2); PUSH_BLK(Mk);
    }

    /* Phase 2B-1 (8 blocks): Fix Row 0 cols c = 1..6 (r_src = 7..2) in parallel, kicked from Row 1 */
    {
        uint8_t A1[64], A2[64], Mk[64];
        memset(A1, 0, sizeof(A1));
        memset(A2, 0, sizeof(A2));
        memset(Mk, 0, sizeof(Mk));

        uint8_t diff0[8], coords0[8];
        for (int j = 0; j < 8; j++) diff0[j] = H[j] ^ H_prev[j];
        to_c_coords(diff0, coords0);

        for (int c = 1; c <= 6; c++) {
            int r_src = (8 - c) & 7; /* 7,6,5,4,3,2 */
            int c_k = (r_src - 1) & 7; /* 6,5,4,3,2,1 (all distinct in Row 1!) */
            uint8_t hk = H[8 * 1 + c_k];
            uint8_t k = find_nonzero_kick(hk);
            Mk[8 * 1 + c_k] = k;
            uint8_t dk = SBOX[hk ^ k] ^ SBOX[hk];
            uint8_t u_c = gf_mul(C_MAT[c_k][c], dk);
            if (!find_pair_comm(H[8 * r_src + c], u_c, coords0[c], &A1[8 * r_src + c], &A2[8 * r_src + c])) {
                return false;
            }
        }
        PUSH_BLK(A1); PUSH_BLK(Mk); PUSH_BLK(A1); PUSH_BLK(Mk);
        PUSH_BLK(A2); PUSH_BLK(Mk); PUSH_BLK(A2); PUSH_BLK(Mk);
    }

    /* Phase 2B-2 (8 blocks): Fix Row 0 col c = 7 (r_src = 1), kicked from Row 2 cell (2, 7) */
    {
        uint8_t A1[64], A2[64], Mk[64];
        memset(A1, 0, sizeof(A1));
        memset(A2, 0, sizeof(A2));
        memset(Mk, 0, sizeof(Mk));

        uint8_t diff0[8], coords0[8];
        for (int j = 0; j < 8; j++) diff0[j] = H[j] ^ H_prev[j];
        to_c_coords(diff0, coords0);

        uint8_t hk = H[8 * 2 + 7];
        uint8_t k = find_nonzero_kick(hk);
        Mk[8 * 2 + 7] = k;
        uint8_t dk = SBOX[hk ^ k] ^ SBOX[hk];
        uint8_t u_7 = gf_mul(C_MAT[7][7], dk);
        if (!find_pair_comm(H[8 * 1 + 7], u_7, coords0[7], &A1[8 * 1 + 7], &A2[8 * 1 + 7])) {
            return false;
        }
        PUSH_BLK(A1); PUSH_BLK(Mk); PUSH_BLK(A1); PUSH_BLK(Mk);
        PUSH_BLK(A2); PUSH_BLK(Mk); PUSH_BLK(A2); PUSH_BLK(Mk);
    }

    /* Phase 3 (4 blocks): Fix diagonal coordinates (Row c, col c) for c = 1..7 via Row 0 + RC1 */
    {
        uint8_t A1[64], A2[64];
        memset(A1, 0, sizeof(A1));
        memset(A2, 0, sizeof(A2));
        for (int c = 1; c < 8; c++) {
            uint8_t diff[8], coords[8];
            for (int j = 0; j < 8; j++) diff[j] = H[8 * c + j] ^ H_prev[8 * c + j];
            to_c_coords(diff, coords);
            if (!find_pair_comm(H[c], RC1[c], coords[c], &A1[c], &A2[c])) {
                return false;
            }
        }
        PUSH_BLK(A1); PUSH_BLK(A1);
        PUSH_BLK(A2); PUSH_BLK(A2);
    }

    #undef PUSH_BLK

    if (bidx != PREFIX_BLOCKS) return false;
    if (memcmp(H, H_prev, 64) != 0) return false;
    msg_out[PREFIX_BLOCKS * 64] = m0;

    uint8_t chk[64];
    whirlpool_1r_hash(msg_out, MSG_LEN, chk);
    return memcmp(chk, target, 64) == 0;
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static bool parse_hex_64(const char *hex, uint8_t out[64]) {
    if (strlen(hex) != 128) return false;
    for (int i = 0; i < 64; i++) {
        unsigned int v = 0;
        if (sscanf(hex + 2 * i, "%2x", &v) != 1) return false;
        out[i] = (uint8_t)v;
    }
    return true;
}

static void print_hex(const uint8_t *buf, size_t n) {
    for (size_t i = 0; i < n; i++) printf("%02x", buf[i]);
}

static int run_self_test(void) {
    uint8_t target[64];
    memset(target, 0, sizeof(target));
    uint8_t msg[MSG_LEN];

    double t0 = now_sec();
    if (!solve_whirlpool_1r(target, msg)) {
        fprintf(stderr, "SELF-TEST FAIL (zero target)\n");
        return 1;
    }
    double dt = now_sec() - t0;

    /* Also test a second non-zero target */
    for (int i = 0; i < 64; i++) target[i] = (uint8_t)(i * 37 + 11);
    double t1 = now_sec();
    if (!solve_whirlpool_1r(target, msg)) {
        fprintf(stderr, "SELF-TEST FAIL (nonzero target)\n");
        return 1;
    }
    double dt2 = now_sec() - t1;

    printf("SELF-TEST PASS (Whirlpool N=1/10, 512-bit, std IV, ISO pad, %d B): zero=%.3fms nonzero=%.3fms\n",
           MSG_LEN, dt * 1e3, dt2 * 1e3);
    return 0;
}

int main(int argc, char **argv) {
    init_tables();

    const char *target_hex = NULL;
    bool self_test = false;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) {
            self_test = true;
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            i++; /* deterministic O(1) single-thread solver; flag accepted for CLI uniformity */
        } else {
            fprintf(stderr, "Usage: %s [--self-test] [--target <128-hex>] [--threads <n>]\n", argv[0]);
            return 1;
        }
    }

    if (self_test) return run_self_test();
    if (!target_hex) {
        fprintf(stderr, "Error: provide --target <128-hex> or --self-test\n");
        return 1;
    }

    uint8_t target[64];
    if (!parse_hex_64(target_hex, target)) {
        fprintf(stderr, "Error: invalid 128-hex target\n");
        return 1;
    }

    uint8_t msg[MSG_LEN];
    double t0 = now_sec();
    if (!solve_whirlpool_1r(target, msg)) {
        fprintf(stderr, "FAIL: could not invert target\n");
        return 1;
    }
    double dt = now_sec() - t0;

    printf("SOLVED Whirlpool N=1/10 (512-bit, std IV, ISO pad, %d B): time=%.6fs (%.3fms)\n",
           MSG_LEN, dt, dt * 1e3);
    printf("TARGET_HEX=%s\n", target_hex);
    printf("MESSAGE_HEX=");
    print_hex(msg, MSG_LEN);
    printf("\n");
    return 0;
}
