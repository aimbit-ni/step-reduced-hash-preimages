/*
 * Standalone C11 preimage solver for 2-round FIPS 202 SHA3-384 (N = 2 / 24).
 *
 * Standard FIPS 202 parameters:
 *   - Permutation: Keccak-f[1600] reduced to N = 2 rounds (iota RC[0], RC[1])
 *   - Rate r = 832 bits (104 bytes = 13 lanes), capacity c = 768 bits (12 lanes)
 *   - Initial state: all-zero IV (1600 bits)
 *   - Domain separation & padding: 0x06 + pad10*1 (for 207-byte 2-block input,
 *     block 2 ends with byte 103 = 0x86 = 0x06 | 0x80)
 *   - Output: full 384-bit digest (lanes A2[0..4][0] and A2[0][1])
 *
 * Algebraic method (2-block capacity-parity + cross-plane linear dependence +
 * Block-1 affine Gray-code + constant circulant 64x64 inversion):
 *   1. Block 1 (104 bytes, unpadded) uses the 256-bit 0-quadratic 1-round linear
 *      structure (columns {0, 2} free) with 192 linear constraints B1[2][3]=~0,
 *      B1[2][4]=~0, B1[1][3]^B1[1][4]=~0. This yields a 64-dimensional affine
 *      family of 2^64 valid Block-1 messages M1 whose post-round-1 state S1
 *      always satisfies S1[1][3] ^ S1[1][4] = ~0. Because B1 is affine in M1,
 *      stepping through the 64-bit Gray code updates only 12 lanes of B1 by 1 XOR
 *      and computes S1's 12 capacity lanes via chi_1 alone (no full Keccak!).
 *   2. Block 2 uses the same 0-quadratic 1-round linear structure with columns
 *      {0, 2} free, D0[1]=S1[1][3], D0[4]=~S1[4][4], and fixed B0[0][1]=0,
 *      B0[1][0]=0, B0[0][2]=~0, B0[1][4]=0, B0[0][3]=~0. This makes all of
 *      A1[3][0..4], A1[4][0..4], and A1[1][1] constant in (u0,v0,u2,v2).
 *   3. D0[2] is chosen linearly so B1[0][1] == H[5] identically on all 64 bits
 *      of the second output plane.
 *   4. B1[1][0] becomes linearly dependent on B1[3][0] and B1[4][0]. Because
 *      B0[0][1] == 0, the consistency equation E(S1, C0[4]) == 0 has a fixed,
 *      full-rank (64/64) CIRCULANT matrix M_64 independent of both S1 and H.
 *      Inverting M_64 once into an 8x256 L1-resident LUT solves C0[4] in 8 loads.
 *   5. Candidates are filtered in ~5 cycles by checking (~B1[1][1]) & B1[2][1]
 *      on the ~32 bit positions where B0[2][2] == 0 (independent of x2),
 *      rejecting ~99.98% (1 in 5133) before solving the closed-form 64x64
 *      system for x2 and checking the 8 padding bits and remaining H[5] bits.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread -o sha3_384_n2 sha3_384_n2.c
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

static const int RHO[5][5] = {
    {0, 36, 3, 41, 18},
    {1, 44, 10, 45, 2},
    {62, 6, 43, 15, 61},
    {28, 55, 25, 21, 56},
    {27, 20, 39, 8, 14},
};

static const uint64_t KECCAK_RC[2] = {
    UINT64_C(0x0000000000000001),
    UINT64_C(0x0000000000008082),
};

/*
 * Constant circulant 64x64 matrix column 0 for E(B0_01=0, C0_4) == 0:
 * E(0, 1<<i) ^ E(0, 0) == rotl64(CIRC_COL0, i).
 */
static const uint64_t CIRC_COL0 = UINT64_C(0x9801030012ca0040);

static inline uint64_t rotl64(uint64_t x, int r) {
    unsigned int s = (unsigned int)r & 63U;
    return s ? ((x << s) | (x >> (64U - s))) : x;
}

static inline uint64_t rotr64(uint64_t x, int r) {
    unsigned int s = (unsigned int)r & 63U;
    return s ? ((x >> s) | (x << (64U - s))) : x;
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void keccak_round_b(uint64_t A[5][5], uint64_t B[5][5], uint64_t rc) {
    uint64_t C[5], D[5];
    for (int x = 0; x < 5; x++) {
        C[x] = A[x][0] ^ A[x][1] ^ A[x][2] ^ A[x][3] ^ A[x][4];
    }
    for (int x = 0; x < 5; x++) {
        D[x] = C[(x + 4) % 5] ^ rotl64(C[(x + 1) % 5], 1);
    }
    for (int x = 0; x < 5; x++) {
        for (int y = 0; y < 5; y++) {
            B[y][(2 * x + 3 * y) % 5] = rotl64(A[x][y] ^ D[x], RHO[x][y]);
        }
    }
    for (int x = 0; x < 5; x++) {
        for (int y = 0; y < 5; y++) {
            A[x][y] = B[x][y] ^ ((~B[(x + 1) % 5][y]) & B[(x + 2) % 5][y]);
        }
    }
    A[0][0] ^= rc;
}

static void keccak_2rounds(uint64_t A[5][5]) {
    uint64_t B[5][5];
    keccak_round_b(A, B, KECCAK_RC[0]);
    keccak_round_b(A, B, KECCAK_RC[1]);
}

static void sha3_384_2round(const uint8_t *msg, size_t len, uint8_t out[48]) {
    uint64_t S[5][5];
    memset(S, 0, sizeof(S));
    const size_t rate = 104;
    size_t off = 0;
    while (off + rate <= len) {
        for (int i = 0; i < 13; i++) {
            uint64_t w = 0;
            for (int b = 0; b < 8; b++) {
                w |= ((uint64_t)msg[off + (size_t)i * 8 + (size_t)b]) << (8 * b);
            }
            S[i % 5][i / 5] ^= w;
        }
        keccak_2rounds(S);
        off += rate;
    }
    uint8_t pad[104];
    memset(pad, 0, sizeof(pad));
    size_t rem = len - off;
    if (rem > 0) memcpy(pad, msg + off, rem);
    pad[rem] ^= 0x06U;
    pad[rate - 1] ^= 0x80U;
    for (int i = 0; i < 13; i++) {
        uint64_t w = 0;
        for (int b = 0; b < 8; b++) {
            w |= ((uint64_t)pad[(size_t)i * 8 + (size_t)b]) << (8 * b);
        }
        S[i % 5][i / 5] ^= w;
    }
    keccak_2rounds(S);
    for (int i = 0; i < 6; i++) {
        uint64_t w = S[i % 5][i / 5];
        for (int b = 0; b < 8; b++) {
            out[(size_t)i * 8 + (size_t)b] = (uint8_t)(w >> (8 * b));
        }
    }
}

static void inv_chi_row(const uint64_t a[5], uint64_t b[5]) {
    uint64_t cur[5];
    for (int i = 0; i < 5; i++) cur[i] = a[i];
    for (int iter = 0; iter < 4; iter++) {
        uint64_t nxt[5];
        for (int i = 0; i < 5; i++) {
            nxt[i] = a[i] ^ ((~cur[(i + 1) % 5]) & cur[(i + 2) % 5]);
        }
        for (int i = 0; i < 5; i++) cur[i] = nxt[i];
    }
    for (int i = 0; i < 5; i++) b[i] = cur[i];
}

/*
 * 12 variable lanes of Block-1's B1 needed to compute all 12 capacity lanes of S1:
 *   0: B1[0][2],  1: B1[1][2],  2: B1[3][2],  3: B1[4][2]
 *   4: B1[0][3],  5: B1[1][3],  6: B1[3][3],  7: B1[4][3]  (B1[2][3] == ~0 fixed)
 *   8: B1[0][4],  9: B1[1][4], 10: B1[3][4], 11: B1[4][4]  (B1[2][4] == ~0 fixed)
 */
typedef struct {
    uint64_t v[12];
} B1Cap;

typedef struct {
    uint64_t H[6];
    uint64_t B1_r0[5];
    uint64_t K_a133;
    uint64_t K_c12;
    uint64_t K_c10;
    uint64_t K_e;
    uint64_t K_b120;
    /* Precomputed inverse LUT for circulant M_64 (8 x 256 x 8B = 16 KB) */
    uint64_t inv_lut[8][256];
    /* Block-1 affine family: M1(z) = M1_part ^ XOR_{i: z_i=1} M1_null[i] */
    uint64_t M1_part[4];      /* (u0, v0, u2, v2) */
    uint64_t M1_null[64][4];
    B1Cap B1_part;
    B1Cap B1_delta[64];
} Problem;

static void eval_m1_b1(const uint64_t x[4], uint64_t B1[5][5]) {
    uint64_t A[5][5], B0[5][5];
    memset(A, 0, sizeof(A));
    A[0][0] = x[0];
    A[0][1] = x[1];
    A[0][2] = x[0] ^ x[1];
    A[2][0] = x[2];
    A[2][1] = x[3];
    A[2][2] = x[2] ^ x[3];
    keccak_round_b(A, B0, KECCAK_RC[0]);
    uint64_t C[5], D[5];
    for (int i = 0; i < 5; i++) C[i] = A[i][0] ^ A[i][1] ^ A[i][2] ^ A[i][3] ^ A[i][4];
    for (int i = 0; i < 5; i++) D[i] = C[(i + 4) % 5] ^ rotl64(C[(i + 1) % 5], 1);
    for (int i = 0; i < 5; i++) {
        for (int j = 0; j < 5; j++) {
            B1[j][(2 * i + 3 * j) % 5] = rotl64(A[i][j] ^ D[i], RHO[i][j]);
        }
    }
}

static B1Cap extract_b1cap(const uint64_t B1[5][5]) {
    B1Cap r;
    r.v[0] = B1[0][2]; r.v[1] = B1[1][2]; r.v[2] = B1[3][2]; r.v[3] = B1[4][2];
    r.v[4] = B1[0][3]; r.v[5] = B1[1][3]; r.v[6] = B1[3][3]; r.v[7] = B1[4][3];
    r.v[8] = B1[0][4]; r.v[9] = B1[1][4]; r.v[10] = B1[3][4]; r.v[11] = B1[4][4];
    return r;
}

static void build_inv_circulant_lut(uint64_t inv_lut[8][256]) {
    /* Invert 64x64 circulant matrix whose column c is rotl64(CIRC_COL0, c) */
    uint64_t mat[64];
    uint64_t inv[64];
    for (int r = 0; r < 64; r++) {
        uint64_t row = 0;
        for (int c = 0; c < 64; c++) {
            if ((rotl64(CIRC_COL0, c) >> r) & 1U) row |= (UINT64_C(1) << c);
        }
        mat[r] = row;
        inv[r] = UINT64_C(1) << r;
    }
    for (int c = 0; c < 64; c++) {
        int found = -1;
        for (int r = c; r < 64; r++) {
            if ((mat[r] >> c) & 1U) { found = r; break; }
        }
        if (found != c) {
            uint64_t t = mat[c]; mat[c] = mat[found]; mat[found] = t;
            t = inv[c]; inv[c] = inv[found]; inv[found] = t;
        }
        for (int r = 0; r < 64; r++) {
            if (r != c && ((mat[r] >> c) & 1U)) {
                mat[r] ^= mat[c];
                inv[r] ^= inv[c];
            }
        }
    }
    /* inv_cols[bit] = output vector when input rhs has only `bit` set */
    uint64_t inv_cols[64];
    for (int b = 0; b < 64; b++) {
        uint64_t col = 0;
        for (int r = 0; r < 64; r++) {
            if ((inv[r] >> b) & 1U) col |= (UINT64_C(1) << r);
        }
        inv_cols[b] = col;
    }
    for (int byte = 0; byte < 8; byte++) {
        for (int m = 0; m < 256; m++) {
            uint64_t acc = 0;
            for (int k = 0; k < 8; k++) {
                if ((m >> k) & 1) acc ^= inv_cols[byte * 8 + k];
            }
            inv_lut[byte][m] = acc;
        }
    }
}

static void build_block1_family(Problem *p) {
    /* Solve 192 linear equations on 256 variables (u0,v0,u2,v2) for:
     *   B1[2][3] == ~0,  B1[2][4] == ~0,  B1[1][3] ^ B1[1][4] == ~0
     * Yielding 1 particular solution + 64 nullspace basis vectors!
     */
    uint64_t zero4[4] = {0, 0, 0, 0};
    uint64_t B0[5][5];
    eval_m1_b1(zero4, B0);

    uint64_t cols[256][3];
    for (int bit = 0; bit < 256; bit++) {
        uint64_t e[4] = {0, 0, 0, 0};
        e[bit / 64] = UINT64_C(1) << (bit % 64);
        uint64_t Be[5][5];
        eval_m1_b1(e, Be);
        cols[bit][0] = Be[2][3] ^ B0[2][3];
        cols[bit][1] = Be[2][4] ^ B0[2][4];
        cols[bit][2] = (Be[1][3] ^ Be[1][4]) ^ (B0[1][3] ^ B0[1][4]);
    }
    uint64_t rhs[3] = {
        (~UINT64_C(0)) ^ B0[2][3],
        (~UINT64_C(0)) ^ B0[2][4],
        (~UINT64_C(0)) ^ (B0[1][3] ^ B0[1][4]),
    };

    /* 192 x 256 Gauss-Jordan using 4 x uint64_t per row */
    uint64_t mat[192][4];
    uint8_t rv[192];
    for (int wi = 0; wi < 3; wi++) {
        for (int z = 0; z < 64; z++) {
            int r = wi * 64 + z;
            mat[r][0] = mat[r][1] = mat[r][2] = mat[r][3] = 0;
            for (int bit = 0; bit < 256; bit++) {
                if ((cols[bit][wi] >> z) & 1U) {
                    mat[r][bit / 64] |= (UINT64_C(1) << (bit % 64));
                }
            }
            rv[r] = (uint8_t)((rhs[wi] >> z) & 1U);
        }
    }

    int piv[192], free_cols[256];
    int rk = 0, nfree = 0;
    for (int c = 0; c < 256; c++) {
        int cw = c / 64, cb = c % 64;
        int found = -1;
        for (int r = rk; r < 192; r++) {
            if ((mat[r][cw] >> cb) & 1U) { found = r; break; }
        }
        if (found < 0) { free_cols[nfree++] = c; continue; }
        if (found != rk) {
            for (int w = 0; w < 4; w++) {
                uint64_t t = mat[rk][w]; mat[rk][w] = mat[found][w]; mat[found][w] = t;
            }
            uint8_t tr = rv[rk]; rv[rk] = rv[found]; rv[found] = tr;
        }
        piv[rk] = c;
        for (int r = 0; r < 192; r++) {
            if (r != rk && ((mat[r][cw] >> cb) & 1U)) {
                for (int w = 0; w < 4; w++) mat[r][w] ^= mat[rk][w];
                rv[r] ^= rv[rk];
            }
        }
        rk++;
    }

    memset(p->M1_part, 0, sizeof(p->M1_part));
    for (int r = 0; r < rk; r++) {
        if (rv[r]) p->M1_part[piv[r] / 64] |= (UINT64_C(1) << (piv[r] % 64));
    }
    uint64_t Bp[5][5];
    eval_m1_b1(p->M1_part, Bp);
    p->B1_part = extract_b1cap(Bp);

    for (int f = 0; f < 64; f++) {
        int fc = free_cols[f];
        uint64_t nv[4] = {0, 0, 0, 0};
        nv[fc / 64] |= (UINT64_C(1) << (fc % 64));
        for (int r = 0; r < rk; r++) {
            if ((mat[r][fc / 64] >> (fc % 64)) & 1U) {
                nv[piv[r] / 64] |= (UINT64_C(1) << (piv[r] % 64));
            }
        }
        memcpy(p->M1_null[f], nv, sizeof(nv));
        uint64_t sum4[4] = {
            p->M1_part[0] ^ nv[0], p->M1_part[1] ^ nv[1],
            p->M1_part[2] ^ nv[2], p->M1_part[3] ^ nv[3],
        };
        uint64_t Bn[5][5];
        eval_m1_b1(sum4, Bn);
        B1Cap cn = extract_b1cap(Bn);
        for (int i = 0; i < 12; i++) {
            p->B1_delta[f].v[i] = cn.v[i] ^ p->B1_part.v[i];
        }
    }
}

static void init_problem(Problem *p, const uint8_t target[48]) {
    for (int i = 0; i < 6; i++) {
        uint64_t w = 0;
        for (int b = 0; b < 8; b++) {
            w |= ((uint64_t)target[(size_t)i * 8 + (size_t)b]) << (8 * b);
        }
        p->H[i] = w;
    }
    uint64_t row0[5] = {p->H[0] ^ KECCAK_RC[1], p->H[1], p->H[2], p->H[3], p->H[4]};
    inv_chi_row(row0, p->B1_r0);

    p->K_a133 = rotr64(p->H[5], 28) ^ rotr64(p->B1_r0[3], 21);
    p->K_c12 = rotr64(p->B1_r0[3], 21);
    p->K_c10 = rotr64(p->B1_r0[4], 14) ^ (~UINT64_C(0));
    p->K_e = rotr64(p->B1_r0[1], 44);
    p->K_b120 = rotr64(p->B1_r0[2], 43);

    build_inv_circulant_lut(p->inv_lut);
    build_block1_family(p);
}

/* Cold path: Stage 2 (runs only 1 in ~5133 candidates) */
static bool solve_stage2(const Problem *p, uint64_t z_mask, uint64_t C0_4,
                         uint8_t out_msg[207]) {
    /* Reconstruct full Block-1 message M1 and full state S1 */
    uint64_t x1[4] = {p->M1_part[0], p->M1_part[1], p->M1_part[2], p->M1_part[3]};
    for (int f = 0; f < 64; f++) {
        if ((z_mask >> f) & 1U) {
            x1[0] ^= p->M1_null[f][0];
            x1[1] ^= p->M1_null[f][1];
            x1[2] ^= p->M1_null[f][2];
            x1[3] ^= p->M1_null[f][3];
        }
    }
    uint64_t S1[5][5];
    memset(S1, 0, sizeof(S1));
    S1[0][0] = x1[0]; S1[0][1] = x1[1]; S1[0][2] = x1[0] ^ x1[1];
    S1[2][0] = x1[2]; S1[2][1] = x1[3]; S1[2][2] = x1[2] ^ x1[3];
    uint8_t M1[104];
    for (int i = 0; i < 13; i++) {
        uint64_t w = S1[i % 5][i / 5];
        for (int b = 0; b < 8; b++) M1[(size_t)i * 8 + (size_t)b] = (uint8_t)(w >> (8 * b));
    }
    keccak_2rounds(S1);

    uint64_t D0_1 = S1[1][3];
    uint64_t D0_4 = ~S1[4][4];
    uint64_t S1_3_sum = S1[3][2] ^ S1[3][3] ^ S1[3][4];
    uint64_t S1_4_sum = (~UINT64_C(0)) ^ S1[4][2] ^ S1[4][3] ^ S1[4][4];
    uint64_t C0_3 = S1_3_sum; /* B0_01 == 0 */
    uint64_t C0_0 = rotr64(D0_4 ^ C0_3, 1);
    uint64_t C0_2 = rotr64(D0_1 ^ C0_0, 1);
    uint64_t D0_3 = C0_2 ^ rotl64(C0_4, 1);
    uint64_t A1_30 = rotl64(S1[3][3] ^ D0_3, 21);
    uint64_t B0_43 = rotl64(S1[3][4] ^ D0_3, 56);
    uint64_t A1_33 = A1_30 ^ p->K_a133;
    uint64_t B0_33 = A1_33 ^ (~B0_43);
    uint64_t D0_2 = rotr64(B0_33, 15) ^ S1[2][3];
    uint64_t C0_1 = D0_2 ^ rotl64(C0_3, 1);
    uint64_t D0_0 = C0_4 ^ rotl64(C0_1, 1);

    uint64_t B0_11 = rotl64(C0_4 ^ S1_4_sum, 20);
    uint64_t B0_32 = rotl64(S1[4][3] ^ D0_4, 8);
    uint64_t B0_34 = rotl64(S1[0][3] ^ D0_0, 41);
    uint64_t B0_41 = rotl64(S1[2][4] ^ D0_2, 61);
    uint64_t B0_42 = rotl64(S1[0][4] ^ D0_0, 18);

    uint64_t A1_32 = B0_32 ^ (~B0_42);
    uint64_t C1_3 = A1_30 ^ A1_32 ^ A1_33 ^ B0_34;
    uint64_t A1_41 = B0_41 ^ B0_11;
    uint64_t C1_4 = A1_41 ^ B0_42 ^ B0_43;
    uint64_t B1_11 = rotl64(A1_41 ^ p->K_c10, 20);
    uint64_t B0_22 = rotl64(S1[3][2] ^ D0_3, 25);
    uint64_t A1_22 = B0_22 ^ ((~B0_32) & B0_42);
    uint64_t C1_1_req = p->K_b120 ^ A1_22 ^ rotl64(C1_3, 1);
    uint64_t C1_2_req = p->K_c12 ^ A1_33 ^ rotl64(C1_4, 1);
    uint64_t C1_0_req = rotr64(p->K_c10 ^ C1_3, 1);

    uint64_t B0_23 = rotl64(C0_1 ^ D0_1, 10);
    uint64_t B0_24 = rotl64(S1[4][2] ^ D0_4, 39);
    uint64_t B0_30 = A1_30;
    uint64_t A1_23 = B0_23 ^ ((~B0_33) & B0_43);
    uint64_t A1_24 = B0_24 ^ (~B0_34);
    uint64_t K_B0_21 = (~B0_30) ^ B0_41 ^ A1_22 ^ A1_23 ^ A1_24 ^ C1_2_req;
    uint64_t A1_00_req = p->B1_r0[0] ^ C1_4 ^ rotl64(C1_1_req, 1);
    uint64_t K_A1_1 = C1_1_req ^ B0_11 ^ ((~B0_22) & B0_32) ^ ((~B0_23) & B0_33) ^ ((~B0_24) & B0_34);
    uint64_t S1_0_34 = S1[0][3] ^ S1[0][4];
    uint64_t S1_2_34 = S1[2][3] ^ S1[2][4];

    uint64_t cols[64];
    uint64_t rhs = 0;
    for (int i = -1; i < 64; i++) {
        uint64_t x2 = (i < 0) ? 0 : (UINT64_C(1) << i);
        uint64_t B0_21 = x2 ^ K_B0_21;
        uint64_t B0_00 = x2 ^ A1_00_req ^ KECCAK_RC[0];
        uint64_t u0 = B0_00 ^ D0_0;
        uint64_t A0_02 = rotr64(B0_21, 3) ^ D0_0;
        uint64_t v0 = C0_0 ^ u0 ^ A0_02 ^ S1_0_34;
        uint64_t B0_13 = rotl64(v0 ^ D0_0, 36);
        uint64_t A1_10 = (~x2) & B0_30;
        uint64_t B0_12 = K_A1_1 ^ A1_10 ^ B0_13;
        uint64_t v2 = rotr64(B0_12, 6) ^ D0_2;
        uint64_t A0_22 = rotr64(x2, 43) ^ D0_2;
        uint64_t u2 = C0_2 ^ v2 ^ A0_22 ^ S1_2_34;
        uint64_t B0_04 = rotl64(u2 ^ D0_2, 62);

        uint64_t A1_01 = (~B0_11) & B0_21; /* B0_01 == 0 */
        uint64_t A1_02 = (~UINT64_C(0)) ^ ((~B0_12) & B0_22);
        uint64_t A1_03 = (~UINT64_C(0)) ^ ((~B0_13) & B0_23);
        uint64_t A1_04 = B0_04 ^ B0_24;
        uint64_t val = A1_00_req ^ A1_01 ^ A1_02 ^ A1_03 ^ A1_04 ^ C1_0_req;
        if (i < 0) rhs = val;
        else cols[i] = val ^ rhs;
    }

    uint64_t mat[64];
    uint8_t rv[64];
    for (int r = 0; r < 64; r++) {
        uint64_t row = 0;
        for (int c = 0; c < 64; c++) {
            if ((cols[c] >> r) & 1U) row |= (UINT64_C(1) << c);
        }
        mat[r] = row;
        rv[r] = (uint8_t)((rhs >> r) & 1U);
    }

    int piv[64], free_cols[64];
    int nfree = 0, rk = 0;
    for (int c = 0; c < 64; c++) {
        int found = -1;
        for (int r = rk; r < 64; r++) {
            if ((mat[r] >> c) & 1U) { found = r; break; }
        }
        if (found < 0) { free_cols[nfree++] = c; continue; }
        if (found != rk) {
            uint64_t tm = mat[rk]; mat[rk] = mat[found]; mat[found] = tm;
            uint8_t tr = rv[rk]; rv[rk] = rv[found]; rv[found] = tr;
        }
        piv[rk] = c;
        for (int r = 0; r < 64; r++) {
            if (r != rk && ((mat[r] >> c) & 1U)) {
                mat[r] ^= mat[rk];
                rv[r] ^= rv[rk];
            }
        }
        rk++;
    }
    for (int r = rk; r < 64; r++) {
        if (rv[r]) return false;
    }

    uint64_t x2_part = 0;
    for (int r = 0; r < rk; r++) {
        if (rv[r]) x2_part |= (UINT64_C(1) << piv[r]);
    }
    uint64_t null_vecs[4];
    int nnull = (nfree > 4) ? 4 : nfree;
    for (int f = 0; f < nnull; f++) {
        int fc = free_cols[f];
        uint64_t v = UINT64_C(1) << fc;
        for (int r = 0; r < rk; r++) {
            if ((mat[r] >> fc) & 1U) v |= (UINT64_C(1) << piv[r]);
        }
        null_vecs[f] = v;
    }

    uint8_t pad_need = (uint8_t)(0x86U ^ (uint8_t)(S1[2][2] >> 56));
    int nsols = 1 << nnull;
    for (int s = 0; s < nsols; s++) {
        uint64_t x2 = x2_part;
        for (int f = 0; f < nnull; f++) {
            if ((s >> f) & 1) x2 ^= null_vecs[f];
        }
        uint64_t A0_22 = rotr64(x2, 43) ^ D0_2;
        if ((uint8_t)(A0_22 >> 56) != pad_need) continue;

        uint64_t B0_21 = x2 ^ K_B0_21;
        uint64_t B0_00 = x2 ^ A1_00_req ^ KECCAK_RC[0];
        uint64_t u0 = B0_00 ^ D0_0;
        uint64_t A0_02 = rotr64(B0_21, 3) ^ D0_0;
        uint64_t v0 = C0_0 ^ u0 ^ A0_02 ^ S1_0_34;
        uint64_t B0_13 = rotl64(v0 ^ D0_0, 36);
        uint64_t A1_10 = (~x2) & B0_30;
        uint64_t B0_12 = K_A1_1 ^ A1_10 ^ B0_13;
        uint64_t A1_02 = (~UINT64_C(0)) ^ ((~B0_12) & B0_22);
        uint64_t B1_21 = rotl64(A1_02 ^ C1_4 ^ rotl64(C1_1_req, 1), 3);
        if (((~B1_11) & B1_21) != 0) continue;

        uint64_t v2 = rotr64(B0_12, 6) ^ D0_2;
        uint64_t u2 = C0_2 ^ v2 ^ A0_22 ^ S1_2_34;
        uint64_t A0[5][5];
        memcpy(A0, S1, sizeof(A0));
        A0[1][1] = D0_1;
        A0[1][0] = ~D0_1;
        A0[1][2] = C0_1;
        A0[3][1] = D0_3;
        A0[3][0] = C0_3 ^ D0_3 ^ S1_3_sum;
        A0[4][0] = ~D0_4;
        A0[4][1] = C0_4 ^ D0_4 ^ S1_4_sum;
        A0[0][0] = u0;
        A0[0][1] = v0;
        A0[0][2] = A0_02;
        A0[2][0] = u2;
        A0[2][1] = v2;
        A0[2][2] = A0_22;

        memcpy(out_msg, M1, 104);
        uint8_t blk2[104];
        for (int i = 0; i < 13; i++) {
            uint64_t w = A0[i % 5][i / 5] ^ S1[i % 5][i / 5];
            for (int b = 0; b < 8; b++) {
                blk2[(size_t)i * 8 + (size_t)b] = (uint8_t)(w >> (8 * b));
            }
        }
        if (blk2[103] != 0x86U) continue;
        memcpy(out_msg + 104, blk2, 103);

        uint8_t digest[48], want[48];
        sha3_384_2round(out_msg, 207, digest);
        for (int i = 0; i < 6; i++) {
            for (int b = 0; b < 8; b++) {
                want[(size_t)i * 8 + (size_t)b] = (uint8_t)(p->H[i] >> (8 * b));
            }
        }
        if (memcmp(digest, want, 48) == 0) return true;
    }
    return false;
}

typedef struct {
    const Problem *prob;
    int tid;
    uint64_t seed;
    uint64_t max_iters;
    atomic_int *found;
    uint8_t out_msg[207];
    bool local_found;
    uint64_t iters;
    uint64_t stage2;
} WorkerArg;

static inline uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}

static void *worker_main(void *arg) {
    WorkerArg *wa = (WorkerArg *)arg;
    const Problem *p = wa->prob;
    uint64_t rng = wa->seed ^ ((uint64_t)(wa->tid + 1) * UINT64_C(0x517cc1b727220a95));

    /* Pick a random starting point in the 64-bit Block-1 affine space */
    uint64_t z_mask = splitmix64(&rng);
    B1Cap b = p->B1_part;
    for (int f = 0; f < 64; f++) {
        if ((z_mask >> f) & 1U) {
            for (int i = 0; i < 12; i++) b.v[i] ^= p->B1_delta[f].v[i];
        }
    }

    const uint64_t K_a133 = p->K_a133;
    const uint64_t K_c12 = p->K_c12;
    const uint64_t K_c10 = p->K_c10;
    const uint64_t K_e = p->K_e;
    const uint64_t K_b120 = p->K_b120;

    uint64_t step = 0;
    uint64_t s2 = 0;
    uint64_t max_it = wa->max_iters;

    for (;;) {
        if ((step & 0x3FFFFU) == 0) {
            if (atomic_load_explicit(wa->found, memory_order_relaxed)) break;
            if (max_it > 0 && step >= max_it) break;
        }

        /* 1. Compute 12 capacity lanes of S1 from b (only 10 chi_1 ops!) */
        uint64_t s32 = b.v[2] ^ ((~b.v[3]) & b.v[0]);
        uint64_t s42 = b.v[3] ^ ((~b.v[0]) & b.v[1]);

        uint64_t s03 = b.v[4] ^ (~b.v[5]);
        uint64_t s13 = b.v[5];
        uint64_t s23 = (~UINT64_C(0)) ^ ((~b.v[6]) & b.v[7]);
        uint64_t s33 = b.v[6] ^ ((~b.v[7]) & b.v[4]);
        uint64_t s43 = b.v[7] ^ ((~b.v[4]) & b.v[5]);

        uint64_t s04 = b.v[8] ^ (~b.v[9]);
        uint64_t s24 = (~UINT64_C(0)) ^ ((~b.v[10]) & b.v[11]);
        uint64_t s34 = b.v[10] ^ ((~b.v[11]) & b.v[8]);
        uint64_t s44 = b.v[11] ^ ((~b.v[8]) & b.v[9]);

        /* 2. Evaluate E(B0_01=0, C0_4=0) with A1_30^A1_33 == K_a133 cancellation */
        uint64_t D0_1 = s13;
        uint64_t D0_4 = ~s44;
        uint64_t C0_3 = s32 ^ s33 ^ s34;
        uint64_t C0_0 = rotr64(D0_4 ^ C0_3, 1);
        uint64_t C0_2 = rotr64(D0_1 ^ C0_0, 1);
        uint64_t S1_4_sum = (~UINT64_C(0)) ^ s42 ^ s43 ^ s44;
        uint64_t B0_32 = rotl64(s43 ^ D0_4, 8);

        uint64_t A1_30_0 = rotl64(s33 ^ C0_2, 21);
        uint64_t B0_43_0 = rotl64(s34 ^ C0_2, 56);
        uint64_t A1_33_0 = A1_30_0 ^ K_a133;
        uint64_t D0_2_0 = rotr64(A1_33_0 ^ (~B0_43_0), 15) ^ s23;
        uint64_t D0_0_0 = rotl64(D0_2_0 ^ rotl64(C0_3, 1), 1);

        uint64_t B0_11_0 = rotl64(S1_4_sum, 20);
        uint64_t B0_34_0 = rotl64(s03 ^ D0_0_0, 41);
        uint64_t B0_41_0 = rotl64(s24 ^ D0_2_0, 61);
        uint64_t B0_42_0 = rotl64(s04 ^ D0_0_0, 18);

        uint64_t C1_3_0 = K_a133 ^ (B0_32 ^ (~B0_42_0)) ^ B0_34_0;
        uint64_t A1_41_0 = B0_41_0 ^ B0_11_0;
        uint64_t C1_4_0 = A1_41_0 ^ B0_42_0 ^ B0_43_0;
        uint64_t C1_2_0 = K_c12 ^ A1_33_0 ^ rotl64(C1_4_0, 1);
        uint64_t C1_0_0 = rotr64(K_c10 ^ C1_3_0, 1);
        uint64_t e = B0_11_0 ^ C1_0_0 ^ rotl64(C1_2_0, 1) ^ K_e;

        /* 3. Solve C0_4 = M_64^{-1} * e via 8 L1-cached byte LUT lookups! */
        uint64_t C0_4 =
            p->inv_lut[0][(uint8_t)e] ^
            p->inv_lut[1][(uint8_t)(e >> 8)] ^
            p->inv_lut[2][(uint8_t)(e >> 16)] ^
            p->inv_lut[3][(uint8_t)(e >> 24)] ^
            p->inv_lut[4][(uint8_t)(e >> 32)] ^
            p->inv_lut[5][(uint8_t)(e >> 40)] ^
            p->inv_lut[6][(uint8_t)(e >> 48)] ^
            p->inv_lut[7][(uint8_t)(e >> 56)];

        /* 4. Apply C0_4 linear deltas directly to *_0 values (no recomputation!) */
        uint64_t dD0_2 = rotl64(C0_4, 7) ^ rotl64(C0_4, 42);
        uint64_t dD0_0 = C0_4 ^ rotl64(dD0_2, 1);
        uint64_t dB0_42 = rotl64(dD0_0, 18);
        uint64_t dB0_34 = rotl64(dD0_0, 41);
        uint64_t dA1_41 = rotl64(dD0_2, 61) ^ rotl64(C0_4, 20);

        uint64_t A1_41 = A1_41_0 ^ dA1_41;
        uint64_t B0_42 = B0_42_0 ^ dB0_42;
        uint64_t C1_3 = C1_3_0 ^ dB0_42 ^ dB0_34;
        uint64_t C1_4 = C1_4_0 ^ dA1_41 ^ dB0_42 ^ rotl64(C0_4, 57);

        uint64_t B1_11 = rotl64(A1_41 ^ K_c10, 20);
        uint64_t B0_22 = rotl64(s32 ^ C0_2 ^ rotl64(C0_4, 1), 25);
        uint64_t A1_22 = B0_22 ^ ((~B0_32) & B0_42);
        uint64_t C1_1_req = K_b120 ^ A1_22 ^ rotl64(C1_3, 1);
        uint64_t K_21 = (~UINT64_C(0)) ^ C1_4 ^ rotl64(C1_1_req, 1);

        /* 5. Fast filter: rejects ~99.98% (1 in 5133) in 3 instructions! */
        if (__builtin_expect(((~B1_11) & (~rotl64(B0_22, 3)) & rotl64(K_21, 3)) == 0, 0)) {
            s2++;
            if (solve_stage2(p, z_mask, C0_4, wa->out_msg)) {
                atomic_store_explicit(wa->found, 1, memory_order_relaxed);
                wa->local_found = true;
                step++;
                break;
            }
        }

        /* 6. Gray-code step in 64-bit Block-1 affine family (12 XORs) */
        step++;
        int flip = __builtin_ctzll(step);
        z_mask ^= (UINT64_C(1) << flip);
        const uint64_t *d = p->B1_delta[flip].v;
        for (int i = 0; i < 12; i++) b.v[i] ^= d[i];
    }

    wa->iters = step;
    wa->stage2 = s2;
    return NULL;
}

static bool solve_target(const uint8_t target[48], int nthreads, uint64_t seed,
                         uint8_t out_msg[207], double *elapsed_out,
                         uint64_t *iters_out, uint64_t *stage2_out) {
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 3) nthreads = 3;

    Problem prob;
    init_problem(&prob, target);

    atomic_int found = 0;
    WorkerArg args[3];
    pthread_t th[3];
    double t0 = now_sec();

    for (int i = 0; i < nthreads; i++) {
        memset(&args[i], 0, sizeof(args[i]));
        args[i].prob = &prob;
        args[i].tid = i;
        args[i].seed = seed;
        args[i].found = &found;
        pthread_create(&th[i], NULL, worker_main, &args[i]);
    }
    bool ok = false;
    uint64_t tot_it = 0, tot_s2 = 0;
    for (int i = 0; i < nthreads; i++) {
        pthread_join(th[i], NULL);
        tot_it += args[i].iters;
        tot_s2 += args[i].stage2;
        if (args[i].local_found && !ok) {
            memcpy(out_msg, args[i].out_msg, 207);
            ok = true;
        }
    }
    *elapsed_out = now_sec() - t0;
    *iters_out = tot_it;
    *stage2_out = tot_s2;
    return ok;
}

static int parse_hex(const char *hex, uint8_t *out, size_t nbytes) {
    if (strlen(hex) != nbytes * 2) return -1;
    for (size_t i = 0; i < nbytes; i++) {
        unsigned int hi, lo;
        char c1 = hex[2 * i], c2 = hex[2 * i + 1];
        if (c1 >= '0' && c1 <= '9') hi = (unsigned int)(c1 - '0');
        else if (c1 >= 'a' && c1 <= 'f') hi = (unsigned int)(c1 - 'a' + 10);
        else if (c1 >= 'A' && c1 <= 'F') hi = (unsigned int)(c1 - 'A' + 10);
        else return -1;
        if (c2 >= '0' && c2 <= '9') lo = (unsigned int)(c2 - '0');
        else if (c2 >= 'a' && c2 <= 'f') lo = (unsigned int)(c2 - 'a' + 10);
        else if (c2 >= 'A' && c2 <= 'F') lo = (unsigned int)(c2 - 'A' + 10);
        else return -1;
        out[i] = (uint8_t)((hi << 4) | lo);
    }
    return 0;
}

static void print_hex(const uint8_t *buf, size_t n) {
    for (size_t i = 0; i < n; i++) printf("%02x", buf[i]);
}

int main(int argc, char **argv) {
    int nthreads = 3;
    bool self_test = false;
    bool bench = false;
    const char *target_hex = NULL;
    uint64_t seed = UINT64_C(0x2026121900000001);

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) {
            self_test = true;
        } else if (strcmp(argv[i], "--bench") == 0) {
            bench = true;
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 0);
        } else {
            fprintf(stderr, "Usage: %s [--self-test | --bench | --target <96-hex>] [--threads 1..3] [--seed <u64>]\n", argv[0]);
            return 1;
        }
    }

    if (bench) {
        uint8_t target[48];
        memset(target, 0, sizeof(target));
        Problem prob;
        init_problem(&prob, target);
        atomic_int found = 0;
        WorkerArg args[3];
        pthread_t th[3];
        if (nthreads < 1) nthreads = 1;
        if (nthreads > 3) nthreads = 3;
        double t0 = now_sec();
        for (int i = 0; i < nthreads; i++) {
            memset(&args[i], 0, sizeof(args[i]));
            args[i].prob = &prob;
            args[i].tid = i;
            args[i].seed = seed;
            args[i].max_iters = UINT64_C(200000000);
            args[i].found = &found;
            pthread_create(&th[i], NULL, worker_main, &args[i]);
        }
        uint64_t tot_it = 0, tot_s2 = 0;
        for (int i = 0; i < nthreads; i++) {
            pthread_join(th[i], NULL);
            tot_it += args[i].iters;
            tot_s2 += args[i].stage2;
        }
        double dt = now_sec() - t0;
        printf("BENCH (%dT): %" PRIu64 " iters in %.3f s (%.2f M iters/s, stage2=%" PRIu64 " [1 in %.0f])\n",
               nthreads, tot_it, dt, (double)tot_it / (dt * 1e6), tot_s2,
               tot_s2 ? (double)tot_it / (double)tot_s2 : 0.0);
        return 0;
    }

    if (self_test) {
        uint8_t target[48];
        memset(target, 0, sizeof(target));
        uint8_t msg[207];
        double dt = 0.0;
        uint64_t iters = 0, s2 = 0;
        if (!solve_target(target, nthreads, seed, msg, &dt, &iters, &s2)) {
            fprintf(stderr, "SELF-TEST FAIL\n");
            return 1;
        }
        uint8_t dig[48];
        sha3_384_2round(msg, 207, dig);
        if (memcmp(dig, target, 48) != 0) {
            fprintf(stderr, "SELF-TEST VERIFY FAIL\n");
            return 1;
        }
        printf("SELF-TEST (SHA3-384 N=2, 384-bit, 207B, %dT): PASS (%.3f s, %" PRIu64 " iters, %.2f M/s, stage2=%" PRIu64 ")\n",
               nthreads, dt, iters, (double)iters / (dt * 1e6), s2);
        return 0;
    }

    if (target_hex != NULL) {
        uint8_t target[48];
        if (parse_hex(target_hex, target, 48) != 0) {
            fprintf(stderr, "Invalid 96-hex target\n");
            return 1;
        }
        uint8_t msg[207];
        double dt = 0.0;
        uint64_t iters = 0, s2 = 0;
        if (!solve_target(target, nthreads, seed, msg, &dt, &iters, &s2)) {
            fprintf(stderr, "No solution found\n");
            return 1;
        }
        uint8_t dig[48];
        sha3_384_2round(msg, 207, dig);
        if (memcmp(dig, target, 48) != 0) {
            fprintf(stderr, "Verification failed\n");
            return 1;
        }
        printf("TARGET: "); print_hex(target, 48); printf("\n");
        printf("MSG_HEX: "); print_hex(msg, 207); printf("\n");
        printf("DIGEST: "); print_hex(dig, 48); printf("\n");
        printf("TIME_SEC: %.6f\n", dt);
        printf("ITERS: %" PRIu64 "\n", iters);
        printf("STAGE2: %" PRIu64 "\n", s2);
        return 0;
    }

    fprintf(stderr, "Specify --self-test, --bench, or --target <96-hex>\n");
    return 1;
}
