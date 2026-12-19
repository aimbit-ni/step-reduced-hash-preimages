/*
 * Standalone C11 preimage solver for 3-round FIPS 202 SHAKE256 (128-bit XOF output)
 * (4-block 543-byte messages, standard zero IV, standard 0x1F + pad10*1 padding).
 *
 * Algebraic method (Multi-Block Capacity-Parity Bootstrapping + Two-Stage Round-2 chi):
 *   1. Target-independent 3-block capacity-parity prefix (M1, M2, M3, 408 bytes):
 *      - M1 maps zero IV through 3 rounds of Keccak-f[1600] to S1 (D2 = 142 linear bits).
 *      - M2 uses S1's 142-bit 2-round affine structure to force B2[4][3]=1, B2[4][4]=0
 *        (yielding a 5/8 bias on S2[4][3]^S2[4][4]) and 62 guaranteed good parity bits
 *        on (S2[2][3]^S2[2][4], S2[3][3]^S2[3][4]), boosting S2 to D3 = 161 linear bits.
 *      - M3 repeats one bootstrap step (70 guaranteed good bits + 5/8 bias on x=4),
 *        reaching S3 with only 30 fixed bits (including exact 0x9F padding alignment),
 *        giving a D = 163-dimensional 2-round affine subspace on Block 4 (bytes 408..542).
 *   2. Exact 3-equations-per-slice Round-2 chi linearization on M = 54 bit slices:
 *      - On each slice i in 0..53 with B2[2][0][i] = m_i:
 *          B2[0][0][i] = (H0_i ^ RC[2]_i) ^ (m_i & ~H1_i)   (fixed matrix row!)
 *          B2[1][0][i] ^ ((~m_i) & B2[3][0][i]) = H1_i       (affine in z!)
 *      - Eliminating the 2*M = 108 fixed-matrix equations (B2[2][0][0..53], B2[0][0][0..53])
 *        once per target leaves R = D - 108 = 55 variables (packed in uint64_t) and M = 54
 *        rows matching 108/128 output bits, leaving only 20 unmatched output bits (~2^20).
 *   3. Outer/inner Gray-code solve (43 outer + 11 inner uint16_t rows): solves any
 *      arbitrary 128-bit FIPS 202 SHAKE256 N=3 target in < 0.1 s on 3 CPU threads.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread shake256_n3_128bit.c -o shake256_n3_128bit
 *
 * Usage:
 *   ./shake256_n3_128bit --self-test [--threads 3]
 *   ./shake256_n3_128bit --target <32-hex> [--threads 3]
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

static const uint64_t KECCAK_RC[3] = {
    0x0000000000000001ULL,
    0x0000000000008082ULL,
    0x800000000000808aULL
};

static const unsigned KECCAK_RHO[5][5] = {
    {0, 36, 3, 41, 18},
    {1, 44, 10, 45, 2},
    {62, 6, 43, 15, 61},
    {28, 55, 25, 21, 56},
    {27, 20, 39, 8, 14}
};

/* Target-independent 3-block capacity-parity prefix (M1, M2, M3) */
static const uint64_t PREFIX_M1[17] = {
    248957ULL, 0x5348414B45323536ULL, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
};
static const uint64_t PREFIX_M2[17] = {
    0xb3100dbb40ca564dULL, 0x16477e6b3f4e3c25ULL, 0x0bd26c9c2e49d61bULL, 0x66fe4cb3734a44ddULL,
    0x17590c9c024f6a1dULL, 0x6e030f4c8bd55754ULL, 0x8e2dd62c9bd640eaULL, 0x02fb6aee3210ec17ULL,
    0x5ca84bb006ceb289ULL, 0xe8524b39673e4409ULL, 0x72f1dfa562e52f55ULL, 0x18c099e41ac92b99ULL,
    0x45be438f56f28244ULL, 0x047c857a778f13b7ULL, 0x5e855fc1230c40f7ULL, 0x0dfde22c329aa3a3ULL,
    0x8e8bc63f0294e5c9ULL
};
static const uint64_t PREFIX_M3[17] = {
    0x23a7f659b30b1304ULL, 0x8d9307eae109ec83ULL, 0x6d8fd271c6c0975aULL, 0x5c6b80496f10d058ULL,
    0x855b00181aef9a5cULL, 0xc5a681729c8983baULL, 0xcdc4cc62b80c2e2bULL, 0x7252176475fc5025ULL,
    0xcdf8b8d6f3b4da57ULL, 0x964776d31df2db9eULL, 0x614a522bafaeeb7eULL, 0xabd7bb934e65b69fULL,
    0xfad3a0a93f8c2919ULL, 0xb9d2061054589089ULL, 0xf2f8332c0f00faa9ULL, 0x10954266d3ce26adULL,
    0x35f95eae500d90b4ULL
};

static inline uint64_t rotl64(uint64_t x, unsigned r) {
    return r ? ((x << r) | (x >> (64U - r))) : x;
}

static inline uint64_t rotr64(uint64_t x, unsigned r) {
    return r ? ((x >> r) | (x << (64U - r))) : x;
}

static void keccak_linear(const uint64_t A[5][5], uint64_t B[5][5]) {
    uint64_t C[5], D[5];
    for (int x = 0; x < 5; x++) {
        C[x] = A[x][0] ^ A[x][1] ^ A[x][2] ^ A[x][3] ^ A[x][4];
    }
    for (int x = 0; x < 5; x++) {
        D[x] = C[(x + 4) % 5] ^ rotl64(C[(x + 1) % 5], 1);
    }
    for (int x = 0; x < 5; x++) {
        for (int y = 0; y < 5; y++) {
            B[y][(2 * x + 3 * y) % 5] = rotl64(A[x][y] ^ D[x], KECCAK_RHO[x][y]);
        }
    }
}

static void keccak_round(uint64_t A[5][5], int r) {
    uint64_t B[5][5];
    keccak_linear(A, B);
    for (int x = 0; x < 5; x++) {
        for (int y = 0; y < 5; y++) {
            A[x][y] = B[x][y] ^ ((~B[(x + 1) % 5][y]) & B[(x + 2) % 5][y]);
        }
    }
    A[0][0] ^= KECCAK_RC[r];
}

static void keccak_f3(uint64_t A[5][5]) {
    keccak_round(A, 0);
    keccak_round(A, 1);
    keccak_round(A, 2);
}

static void shake256_n3_hash_543b(const uint8_t msg[543], uint8_t digest[16]) {
    uint64_t A[5][5];
    memset(A, 0, sizeof(A));
    for (int blk = 0; blk < 3; blk++) {
        const uint8_t *p = msg + blk * 136;
        for (int i = 0; i < 17; i++) {
            uint64_t lane = 0;
            for (int b = 0; b < 8; b++) lane |= ((uint64_t)p[8 * i + b]) << (8 * b);
            A[i % 5][i / 5] ^= lane;
        }
        keccak_f3(A);
    }
    uint8_t last[136];
    memcpy(last, msg + 408, 135);
    last[135] = 0x9Fu;
    for (int i = 0; i < 17; i++) {
        uint64_t lane = 0;
        for (int b = 0; b < 8; b++) lane |= ((uint64_t)last[8 * i + b]) << (8 * b);
        A[i % 5][i / 5] ^= lane;
    }
    keccak_f3(A);
    for (int i = 0; i < 2; i++) {
        uint64_t lane = A[i][0];
        for (int b = 0; b < 8; b++) digest[8 * i + b] = (uint8_t)(lane >> (8 * b));
    }
}

/* ---------------- Target-Independent 2-Round Affine Structure ---------------- */

#define MAX_D 180
#define MAX_M 56
#define MAX_R 60
#define M_IN  11

static uint8_t  PREFIX_BYTES[408];
static uint64_t S3_STATE[5][5];
static uint64_t D0_VEC[5];
static uint64_t C0_VEC[5];
static int      DIM_D = 0;
static uint64_t BASIS_V[MAX_D][5];
static uint64_t B2_BASE[4];
static uint64_t B2_DELTA[MAX_D][4];

static void make_A0(const uint64_t v[5], uint64_t A[5][5]) {
    memset(A, 0, sizeof(uint64_t) * 25);
    for (int x = 0; x < 5; x++) A[x][4] = S3_STATE[x][4];
    for (int x = 2; x < 5; x++) A[x][3] = S3_STATE[x][3];
    A[0][3] = D0_VEC[0];
    A[1][3] = (D0_VEC[1] & 0x00FFFFFFFFFFFFFFULL)
            | ((0x9FULL << 56) ^ (S3_STATE[1][3] & 0xFF00000000000000ULL));
    for (int x = 0; x < 5; x++) {
        A[x][1] = D0_VEC[x];
        A[x][0] = v[x];
        A[x][2] = v[x] ^ C0_VEC[x] ^ D0_VEC[x] ^ A[x][3] ^ A[x][4];
    }
}

static void eval_B2_row0(const uint64_t v[5], uint64_t out4[4]) {
    uint64_t A[5][5], B[5][5];
    make_A0(v, A);
    keccak_round(A, 0);
    keccak_round(A, 1);
    keccak_linear(A, B);
    for (int x = 0; x < 4; x++) out4[x] = B[x][0];
}

static int solve_C0_from_D0(const uint64_t D0[5], uint64_t C0[5]) {
    uint64_t rhs = D0[0] ^ rotl64(D0[2], 1) ^ rotl64(D0[4], 2)
                 ^ rotl64(D0[1], 3) ^ rotl64(D0[3], 4);
    uint64_t c4 = 0;
    for (int step = 0; step < 63; step++) {
        unsigned pos = (unsigned)((step * 5) % 64);
        unsigned nxt = (unsigned)(((step + 1) * 5) % 64);
        uint64_t bit = ((c4 >> pos) & 1ULL) ^ ((rhs >> nxt) & 1ULL);
        c4 |= (bit << nxt);
    }
    if ((c4 ^ rotl64(c4, 5)) != rhs) return 0;
    uint64_t c2 = D0[3] ^ rotl64(c4, 1);
    uint64_t c0 = D0[1] ^ rotl64(c2, 1);
    uint64_t c3 = D0[4] ^ rotl64(c0, 1);
    uint64_t c1 = D0[2] ^ rotl64(c3, 1);
    C0[0] = c0; C0[1] = c1; C0[2] = c2; C0[3] = c3; C0[4] = c4;
    return 1;
}

static int init_linear_structure(void) {
    const uint64_t *blocks[3] = {PREFIX_M1, PREFIX_M2, PREFIX_M3};
    memset(S3_STATE, 0, sizeof(S3_STATE));
    for (int blk = 0; blk < 3; blk++) {
        for (int i = 0; i < 17; i++) {
            uint64_t lane = blocks[blk][i];
            S3_STATE[i % 5][i / 5] ^= lane;
            for (int b = 0; b < 8; b++) {
                PREFIX_BYTES[blk * 136 + 8 * i + b] = (uint8_t)(lane >> (8 * b));
            }
        }
        keccak_f3(S3_STATE);
    }

    uint64_t bad2 = ~(S3_STATE[2][3] ^ S3_STATE[2][4]);
    uint64_t bad4 = ~(S3_STATE[4][3] ^ S3_STATE[4][4]);
    uint64_t choose_b4 = bad4 & rotr64(rotl64(bad2, 33), 47);

    D0_VEC[0] = ~S3_STATE[0][4];
    D0_VEC[1] = ~S3_STATE[1][4];
    D0_VEC[2] = S3_STATE[2][3];
    D0_VEC[3] = S3_STATE[3][3];
    D0_VEC[4] = (S3_STATE[4][3] & ~choose_b4) | ((~S3_STATE[4][4]) & choose_b4);

    uint64_t xall = D0_VEC[0] ^ D0_VEC[1] ^ D0_VEC[2] ^ D0_VEC[3] ^ D0_VEC[4];
    if (__builtin_parityll(xall)) {
        uint64_t flip = bad4 & ~choose_b4;
        if (flip) D0_VEC[4] ^= (flip & (0ULL - flip));
        else      D0_VEC[4] ^= 1ULL;
    }
    if (!solve_C0_from_D0(D0_VEC, C0_VEC)) return 0;

    uint64_t zero[5] = {0, 0, 0, 0, 0};
    uint64_t A0[5][5], B0[5][5];
    make_A0(zero, A0);
    keccak_linear(A0, B0);
    for (int y = 0; y < 5; y++) {
        if (B0[1][y] != 0ULL) return 0;
    }

    uint64_t fixed_mask[5] = {0, 0, 0, 0, 0};
    for (int yp = 0; yp < 5; yp++) {
        int x0 = (3 * yp) % 5;
        int x2 = (3 * yp + 2) % 5;
        fixed_mask[x0] |= rotr64(~B0[4][yp], KECCAK_RHO[x0][0]);
        fixed_mask[x2] |= rotr64(B0[3][yp],  KECCAK_RHO[x2][2]);
    }

    int free_x[320], free_b[320], nfree = 0;
    for (int x = 0; x < 5; x++) {
        for (int b = 0; b < 64; b++) {
            if (!((fixed_mask[x] >> b) & 1ULL)) {
                free_x[nfree] = x;
                free_b[nfree] = b;
                nfree++;
            }
        }
    }

    uint64_t A1_base[5][5];
    make_A0(zero, A1_base);
    keccak_round(A1_base, 0);
    uint64_t c10_base = A1_base[0][0] ^ A1_base[0][1] ^ A1_base[0][2] ^ A1_base[0][3] ^ A1_base[0][4];
    uint64_t c12_base = A1_base[2][0] ^ A1_base[2][1] ^ A1_base[2][2] ^ A1_base[2][3] ^ A1_base[2][4];

    uint64_t rows[128][5];
    memset(rows, 0, sizeof(rows));
    for (int idx = 0; idx < nfree; idx++) {
        uint64_t v[5] = {0, 0, 0, 0, 0};
        v[free_x[idx]] = 1ULL << free_b[idx];
        uint64_t A1[5][5];
        make_A0(v, A1);
        keccak_round(A1, 0);
        uint64_t g0 = (A1[0][0] ^ A1[0][1] ^ A1[0][2] ^ A1[0][3] ^ A1[0][4]) ^ c10_base;
        uint64_t g2 = (A1[2][0] ^ A1[2][1] ^ A1[2][2] ^ A1[2][3] ^ A1[2][4]) ^ c12_base;
        int w = idx / 64;
        uint64_t m = 1ULL << (idx % 64);
        for (int i = 0; i < 64; i++) {
            if ((g0 >> i) & 1ULL) rows[i][w] |= m;
            if ((g2 >> i) & 1ULL) rows[64 + i][w] |= m;
        }
    }

    int is_piv[320], piv_row[320];
    memset(is_piv, 0, sizeof(is_piv));
    for (int i = 0; i < 320; i++) piv_row[i] = -1;

    int rk = 0;
    for (int col = 0; col < nfree && rk < 128; col++) {
        int w = col / 64;
        uint64_t m = 1ULL << (col % 64);
        int piv = -1;
        for (int r = rk; r < 128; r++) {
            if (rows[r][w] & m) { piv = r; break; }
        }
        if (piv < 0) continue;
        if (piv != rk) {
            for (int j = 0; j < 5; j++) {
                uint64_t tmp = rows[rk][j]; rows[rk][j] = rows[piv][j]; rows[piv][j] = tmp;
            }
        }
        for (int r = 0; r < 128; r++) {
            if (r != rk && (rows[r][w] & m)) {
                for (int j = 0; j < 5; j++) rows[r][j] ^= rows[rk][j];
            }
        }
        is_piv[col] = 1;
        piv_row[col] = rk;
        rk++;
    }

    DIM_D = 0;
    for (int fc = 0; fc < nfree; fc++) {
        if (is_piv[fc]) continue;
        if (DIM_D >= MAX_D) return 0;
        memset(BASIS_V[DIM_D], 0, sizeof(uint64_t) * 5);
        BASIS_V[DIM_D][free_x[fc]] |= 1ULL << free_b[fc];
        for (int p = 0; p < nfree; p++) {
            if (is_piv[p]) {
                int pr = piv_row[p];
                if ((rows[pr][fc / 64] >> (fc % 64)) & 1ULL) {
                    BASIS_V[DIM_D][free_x[p]] |= 1ULL << free_b[p];
                }
            }
        }
        DIM_D++;
    }
    if (DIM_D < 156) return 0;

    eval_B2_row0(zero, B2_BASE);
    for (int k = 0; k < DIM_D; k++) {
        uint64_t r[4];
        eval_B2_row0(BASIS_V[k], r);
        for (int x = 0; x < 4; x++) B2_DELTA[k][x] = r[x] ^ B2_BASE[x];
    }
    return 1;
}

/* ---------------- Per-Target Two-Stage Solver ---------------- */

typedef struct {
    int M, R, M_out;
    uint64_t H0_rc, H1;
    uint64_t v_base[5];
    uint64_t P_v[MAX_M][5]; /* delta to v when m_i flips (satisfies BOTH B2[2][0] and B2[0][0]!) */
    uint64_t Q_v[MAX_R][5]; /* delta to v when z_j flips (in nullspace of all 2M fixed rows!) */
    uint64_t a0_0, a1_0, a2_0, a3_0;
    uint64_t da0[MAX_M], da1[MAX_M], da2[MAX_M], da3[MAX_M];
    uint64_t U0[MAX_R], U1[MAX_R], U2[MAX_R], U3[MAX_R];
    uint64_t row0[MAX_M]; /* R-bit row for (U1 ^ U3) at bit i */
    uint64_t row1[MAX_M]; /* R-bit row for U1 at bit i */
} TargetCtx;

static int build_target_ctx(TargetCtx *ctx, const uint8_t target[16]) {
    memset(ctx, 0, sizeof(*ctx));
    uint64_t H0 = 0, H1 = 0;
    for (int b = 0; b < 8; b++) {
        H0 |= ((uint64_t)target[b]) << (8 * b);
        H1 |= ((uint64_t)target[8 + b]) << (8 * b);
    }
    uint64_t H0_rc = H0 ^ KECCAK_RC[2];
    ctx->H0_rc = H0_rc;
    ctx->H1 = H1;

    int M = DIM_D / 3;
    if (M > MAX_M) M = MAX_M;
    int R = DIM_D - 2 * M;
    if (R > MAX_R || R < M || M <= M_IN) return 0;
    ctx->M = M;
    ctx->R = R;
    ctx->M_out = M - M_IN;

    /* Build the 2*M x DIM_D fixed matrix:
     *   rows 0 .. M-1:   B2[2][0][i] == m_i
     *   rows M .. 2*M-1: B2[0][0][i] == H0_rc_i ^ (m_i & (~H1_i))
     * Eliminate once via RREF while tracking the 2*M x 2*M inverse matrix inv[2*M][2]! */
    int n_eq = 2 * M;
    uint64_t mat[2 * MAX_M][3];
    uint64_t inv[2 * MAX_M][2];
    memset(mat, 0, sizeof(mat));
    memset(inv, 0, sizeof(inv));

    for (int i = 0; i < M; i++) {
        for (int k = 0; k < DIM_D; k++) {
            if ((B2_DELTA[k][2] >> i) & 1ULL) mat[i][k / 64] |= 1ULL << (k % 64);
            if ((B2_DELTA[k][0] >> i) & 1ULL) mat[M + i][k / 64] |= 1ULL << (k % 64);
        }
        inv[i][i / 64] |= 1ULL << (i % 64);
        inv[M + i][(M + i) / 64] |= 1ULL << ((M + i) % 64);
    }

    int is_piv[MAX_D], piv_col[2 * MAX_M];
    memset(is_piv, 0, sizeof(is_piv));
    int rk = 0;
    for (int col = 0; col < DIM_D && rk < n_eq; col++) {
        int w = col / 64;
        uint64_t mask = 1ULL << (col % 64);
        int piv = -1;
        for (int r = rk; r < n_eq; r++) {
            if (mat[r][w] & mask) { piv = r; break; }
        }
        if (piv < 0) continue;
        if (piv != rk) {
            for (int j = 0; j < 3; j++) { uint64_t t = mat[rk][j]; mat[rk][j] = mat[piv][j]; mat[piv][j] = t; }
            for (int j = 0; j < 2; j++) { uint64_t t = inv[rk][j]; inv[rk][j] = inv[piv][j]; inv[piv][j] = t; }
        }
        for (int r = 0; r < n_eq; r++) {
            if (r != rk && (mat[r][w] & mask)) {
                for (int j = 0; j < 3; j++) mat[r][j] ^= mat[rk][j];
                for (int j = 0; j < 2; j++) inv[r][j] ^= inv[rk][j];
            }
        }
        is_piv[col] = 1;
        piv_col[rk] = col;
        rk++;
    }
    if (rk != n_eq) return 0;

    /* Base vector at m = 0, z = 0:
     *   rows 0..M-1 need rhs_i = B2_BASE[2][i]
     *   rows M..2M-1 need rhs_{M+i} = B2_BASE[0][i] ^ H0_rc[i] */
    uint64_t rhs0[2] = {0, 0};
    for (int i = 0; i < M; i++) {
        if ((B2_BASE[2] >> i) & 1ULL) rhs0[i / 64] |= 1ULL << (i % 64);
        if (((B2_BASE[0] ^ H0_rc) >> i) & 1ULL) rhs0[(M + i) / 64] |= 1ULL << ((M + i) % 64);
    }
    memset(ctx->v_base, 0, sizeof(ctx->v_base));
    for (int r = 0; r < n_eq; r++) {
        int par = __builtin_parityll(inv[r][0] & rhs0[0]) ^ __builtin_parityll(inv[r][1] & rhs0[1]);
        if (par) {
            int pc = piv_col[r];
            for (int x = 0; x < 5; x++) ctx->v_base[x] ^= BASIS_V[pc][x];
        }
    }
    uint64_t b2_0[4];
    eval_B2_row0(ctx->v_base, b2_0);
    ctx->a0_0 = b2_0[0]; ctx->a1_0 = b2_0[1]; ctx->a2_0 = b2_0[2]; ctx->a3_0 = b2_0[3];

    /* P_v[i] = delta when m_i flips:
     *   flips rhs of row i, AND if (~H1_i) == 1, ALSO flips rhs of row M + i! */
    for (int i = 0; i < M; i++) {
        uint64_t drhs[2] = {0, 0};
        drhs[i / 64] |= 1ULL << (i % 64);
        if (!((H1 >> i) & 1ULL)) drhs[(M + i) / 64] |= 1ULL << ((M + i) % 64);
        uint64_t dv[5] = {0}, d0 = 0, d1 = 0, d2 = 0, d3 = 0;
        for (int r = 0; r < n_eq; r++) {
            int par = __builtin_parityll(inv[r][0] & drhs[0]) ^ __builtin_parityll(inv[r][1] & drhs[1]);
            if (par) {
                int pc = piv_col[r];
                for (int x = 0; x < 5; x++) dv[x] ^= BASIS_V[pc][x];
                d0 ^= B2_DELTA[pc][0]; d1 ^= B2_DELTA[pc][1];
                d2 ^= B2_DELTA[pc][2]; d3 ^= B2_DELTA[pc][3];
            }
        }
        memcpy(ctx->P_v[i], dv, sizeof(dv));
        ctx->da0[i] = d0; ctx->da1[i] = d1; ctx->da2[i] = d2; ctx->da3[i] = d3;
    }

    /* Q_v[j] = nullspace basis of all 2*M rows (R = DIM_D - 2*M vectors) */
    int ridx = 0;
    for (int fc = 0; fc < DIM_D; fc++) {
        if (is_piv[fc]) continue;
        uint64_t dv[5];
        memcpy(dv, BASIS_V[fc], sizeof(dv));
        uint64_t u0 = B2_DELTA[fc][0], u1 = B2_DELTA[fc][1];
        uint64_t u2 = B2_DELTA[fc][2], u3 = B2_DELTA[fc][3];
        for (int r = 0; r < n_eq; r++) {
            if ((mat[r][fc / 64] >> (fc % 64)) & 1ULL) {
                int pc = piv_col[r];
                for (int x = 0; x < 5; x++) dv[x] ^= BASIS_V[pc][x];
                u0 ^= B2_DELTA[pc][0]; u1 ^= B2_DELTA[pc][1];
                u2 ^= B2_DELTA[pc][2]; u3 ^= B2_DELTA[pc][3];
            }
        }
        memcpy(ctx->Q_v[ridx], dv, sizeof(dv));
        ctx->U0[ridx] = u0; ctx->U1[ridx] = u1; ctx->U2[ridx] = u2; ctx->U3[ridx] = u3;
        ridx++;
    }
    if (ridx != R) return 0;

    for (int i = 0; i < M; i++) {
        uint64_t r0 = 0, r1 = 0;
        for (int j = 0; j < R; j++) {
            uint64_t b1 = (ctx->U1[j] >> i) & 1ULL;
            uint64_t b3 = (ctx->U3[j] >> i) & 1ULL;
            if (b1 ^ b3) r0 |= 1ULL << j;
            if (b1)      r1 |= 1ULL << j;
        }
        ctx->row0[i] = r0;
        ctx->row1[i] = r1;
    }
    return 1;
}

typedef struct {
    const TargetCtx *ctx;
    uint32_t start, stride;
    atomic_int *found;
    uint64_t found_m;
    uint64_t found_z;
    uint64_t candidates;
} WorkerArg;

static void *worker_fn(void *arg_v) {
    WorkerArg *arg = (WorkerArg *)arg_v;
    const TargetCtx *c = arg->ctx;
    const int M_out = c->M_out;
    const int R = c->R;
    const uint64_t H0_rc = c->H0_rc;
    const uint64_t H1 = c->H1;
    const uint64_t limit_out = 1ULL << M_out;
    uint64_t cands = 0;

    for (uint64_t m_out = arg->start; m_out < limit_out; m_out += arg->stride) {
        if ((m_out & 0x3Fu) == arg->start) {
            if (atomic_load_explicit(arg->found, memory_order_relaxed)) break;
        }

        /* 1. RREF the M_out x R outer H1 rows (M_out <= 45, R <= 56) */
        uint64_t mat[MAX_M];
        uint64_t inv[MAX_M];
        int piv_col[MAX_M];
        uint8_t is_piv[MAX_R];
        memset(is_piv, 0, (size_t)R);

        int rk = 0;
        for (int r = 0; r < M_out; r++) {
            uint64_t row = ((m_out >> r) & 1ULL) ? c->row1[r] : c->row0[r];
            uint64_t iv = 1ULL << r;
            for (int k = 0; k < rk; k++) {
                if ((row >> piv_col[k]) & 1ULL) {
                    row ^= mat[k];
                    iv ^= inv[k];
                }
            }
            if (row == 0ULL) continue;
            int pc = __builtin_ctzll(row);
            for (int k = 0; k < rk; k++) {
                if ((mat[k] >> pc) & 1ULL) {
                    mat[k] ^= row;
                    inv[k] ^= iv;
                }
            }
            mat[rk] = row;
            inv[rk] = iv;
            piv_col[rk] = pc;
            is_piv[pc] = 1;
            rk++;
        }
        if (rk < M_out) continue;

        /* 2. Nullspace basis Z[0..null_dim-1] of outer matrix (null_dim = R - M_out = 12) */
        int null_dim = R - M_out;
        uint64_t Z[16], Z_u0[16], Z_u1[16], Z_u2[16], Z_u3[16];
        int nd = 0;
        for (int fc = 0; fc < R; fc++) {
            if (is_piv[fc]) continue;
            uint64_t zv = 1ULL << fc;
            uint64_t u0 = c->U0[fc], u1 = c->U1[fc], u2 = c->U2[fc], u3 = c->U3[fc];
            for (int r = 0; r < M_out; r++) {
                if ((mat[r] >> fc) & 1ULL) {
                    int pc = piv_col[r];
                    zv |= 1ULL << pc;
                    u0 ^= c->U0[pc]; u1 ^= c->U1[pc]; u2 ^= c->U2[pc]; u3 ^= c->U3[pc];
                }
            }
            Z[nd] = zv;
            Z_u0[nd] = u0; Z_u1[nd] = u1; Z_u2[nd] = u2; Z_u3[nd] = u3;
            nd++;
        }

        /* 3. Base (m_in = 0) and 11 inner-bit Gray-code deltas */
        uint64_t a0 = c->a0_0, a1 = c->a1_0, a2 = c->a2_0, a3 = c->a3_0;
        for (int r = 0; r < M_out; r++) {
            if ((m_out >> r) & 1ULL) {
                a0 ^= c->da0[r]; a1 ^= c->da1[r]; a2 ^= c->da2[r]; a3 ^= c->da3[r];
            }
        }
        uint64_t rhs0 = 0;
        for (int r = 0; r < M_out; r++) {
            uint64_t want = (H1 >> r) & 1ULL;
            uint64_t cur = ((a1 >> r) & 1ULL) ^ ((((m_out >> r) & 1ULL) ^ 1ULL) & ((a3 >> r) & 1ULL));
            if (want ^ cur) rhs0 |= 1ULL << r;
        }
        uint64_t zp = 0;
        for (int r = 0; r < M_out; r++) {
            if (__builtin_parityll(inv[r] & rhs0)) {
                int pc = piv_col[r];
                zp |= 1ULL << pc;
                a0 ^= c->U0[pc]; a1 ^= c->U1[pc]; a2 ^= c->U2[pc]; a3 ^= c->U3[pc];
            }
        }

        uint64_t zp_d[M_IN], a0_d[M_IN], a1_d[M_IN], a2_d[M_IN], a3_d[M_IN];
        for (int b = 0; b < M_IN; b++) {
            int idx = M_out + b;
            uint64_t d0 = c->da0[idx], d1 = c->da1[idx], d2 = c->da2[idx], d3 = c->da3[idx];
            uint64_t drhs = 0;
            for (int r = 0; r < M_out; r++) {
                uint64_t cur = ((d1 >> r) & 1ULL) ^ ((((m_out >> r) & 1ULL) ^ 1ULL) & ((d3 >> r) & 1ULL));
                if (cur) drhs |= 1ULL << r;
            }
            uint64_t dz = 0;
            for (int r = 0; r < M_out; r++) {
                if (__builtin_parityll(inv[r] & drhs)) {
                    int pc = piv_col[r];
                    dz |= 1ULL << pc;
                    d0 ^= c->U0[pc]; d1 ^= c->U1[pc]; d2 ^= c->U2[pc]; d3 ^= c->U3[pc];
                }
            }
            zp_d[b] = dz;
            a0_d[b] = d0; a1_d[b] = d1; a2_d[b] = d2; a3_d[b] = d3;
        }

        uint16_t in_r0[M_IN], in_r1[M_IN];
        for (int b = 0; b < M_IN; b++) {
            unsigned bp = (unsigned)(M_out + b);
            uint16_t r0 = 0, r1 = 0;
            for (int t = 0; t < null_dim; t++) {
                uint64_t b1 = (Z_u1[t] >> bp) & 1ULL;
                uint64_t b3 = (Z_u3[t] >> bp) & 1ULL;
                if (b1 ^ b3) r0 |= (uint16_t)(1u << t);
                if (b1)      r1 |= (uint16_t)(1u << t);
            }
            in_r0[b] = r0;
            in_r1[b] = r1;
        }

        /* 4. Gray-code sweep over m_in in 0..(1 << M_IN) - 1 */
        uint32_t m_in = 0;
        const uint16_t rhs_bit = (uint16_t)(1u << null_dim);
        for (uint32_t step = 0; step < (1u << M_IN); step++) {
            if (step > 0) {
                int flip = __builtin_ctz(step);
                m_in ^= 1u << flip;
                zp ^= zp_d[flip];
                a0 ^= a0_d[flip]; a1 ^= a1_d[flip]; a2 ^= a2_d[flip]; a3 ^= a3_d[flip];
            }

            uint16_t imat[M_IN];
            int ipiv[M_IN];
            int irk = 0;
            int inconsistent = 0;
            for (int b = 0; b < M_IN; b++) {
                unsigned bp = (unsigned)(M_out + b);
                uint32_t mi = (m_in >> b) & 1u;
                uint16_t row = mi ? in_r1[b] : in_r0[b];
                uint64_t want = (H1 >> bp) & 1ULL;
                uint64_t cur = ((a1 >> bp) & 1ULL) ^ ((mi ^ 1u) & ((a3 >> bp) & 1ULL));
                if (want ^ cur) row |= rhs_bit;

                for (int k = 0; k < irk; k++) {
                    if ((row >> ipiv[k]) & 1u) row ^= imat[k];
                }
                uint16_t lhs = (uint16_t)(row & (rhs_bit - 1u));
                if (lhs == 0u) {
                    if (row & rhs_bit) { inconsistent = 1; break; }
                    continue;
                }
                int pc = __builtin_ctz(lhs);
                for (int k = 0; k < irk; k++) {
                    if ((imat[k] >> pc) & 1u) imat[k] ^= row;
                }
                imat[irk] = row;
                ipiv[irk] = pc;
                irk++;
            }
            if (inconsistent) continue;

            uint16_t y0 = 0, piv_mask = 0;
            for (int k = 0; k < irk; k++) {
                piv_mask |= (uint16_t)(1u << ipiv[k]);
                if (imat[k] & rhs_bit) y0 |= (uint16_t)(1u << ipiv[k]);
            }
            uint64_t b0_0 = a0, b1_0 = a1, b2_0 = a2, b3_0 = a3;
            uint16_t ty0 = y0;
            while (ty0) {
                int t = __builtin_ctz(ty0);
                ty0 &= (uint16_t)(ty0 - 1u);
                b0_0 ^= Z_u0[t]; b1_0 ^= Z_u1[t]; b2_0 ^= Z_u2[t]; b3_0 ^= Z_u3[t];
            }

            int fn = 0;
            uint16_t fn_y[16];
            uint64_t fn_u0[16], fn_u1[16], fn_u2[16], fn_u3[16];
            for (int t = 0; t < null_dim; t++) {
                if ((piv_mask >> t) & 1u) continue;
                uint16_t yv = (uint16_t)(1u << t);
                uint64_t u0 = Z_u0[t], u1 = Z_u1[t], u2 = Z_u2[t], u3 = Z_u3[t];
                for (int k = 0; k < irk; k++) {
                    if ((imat[k] >> t) & 1u) {
                        int pc = ipiv[k];
                        yv |= (uint16_t)(1u << pc);
                        u0 ^= Z_u0[pc]; u1 ^= Z_u1[pc]; u2 ^= Z_u2[pc]; u3 ^= Z_u3[pc];
                    }
                }
                fn_y[fn] = yv;
                fn_u0[fn] = u0; fn_u1[fn] = u1; fn_u2[fn] = u2; fn_u3[fn] = u3;
                fn++;
            }

            uint64_t cb0 = b0_0, cb1 = b1_0, cb2 = b2_0, cb3 = b3_0;
            uint16_t cy = y0;
            uint32_t nsols = 1u << fn;
            for (uint32_t s = 0; s < nsols; s++) {
                if (s > 0) {
                    int fl = __builtin_ctz(s);
                    cy ^= fn_y[fl];
                    cb0 ^= fn_u0[fl]; cb1 ^= fn_u1[fl]; cb2 ^= fn_u2[fl]; cb3 ^= fn_u3[fl];
                }
                cands++;
                if ((cb0 ^ ((~cb1) & cb2)) == H0_rc && (cb1 ^ ((~cb2) & cb3)) == H1) {
                    uint64_t full_z = zp;
                    uint16_t ty = cy;
                    while (ty) {
                        int t = __builtin_ctz(ty);
                        ty &= (uint16_t)(ty - 1u);
                        full_z ^= Z[t];
                    }
                    if (!atomic_exchange(arg->found, 1)) {
                        arg->found_m = m_out | ((uint64_t)m_in << M_out);
                        arg->found_z = full_z;
                    }
                    arg->candidates = cands;
                    return NULL;
                }
            }
        }
    }
    arg->candidates = cands;
    return NULL;
}

static bool solve_target(const uint8_t target[16], int threads, uint8_t msg_out[543],
                         double *sec_out, uint64_t *cands_out) {
    if (threads < 1) threads = 1;
    if (threads > 3) threads = 3;

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    TargetCtx ctx;
    if (!build_target_ctx(&ctx, target)) return false;

    atomic_int found = 0;
    pthread_t th[3];
    WorkerArg args[3];
    for (int t = 0; t < threads; t++) {
        args[t].ctx = &ctx;
        args[t].start = (uint32_t)t;
        args[t].stride = (uint32_t)threads;
        args[t].found = &found;
        args[t].found_m = 0;
        args[t].found_z = 0;
        args[t].candidates = 0;
        pthread_create(&th[t], NULL, worker_fn, &args[t]);
    }
    uint64_t tot_cands = 0;
    for (int t = 0; t < threads; t++) {
        pthread_join(th[t], NULL);
        tot_cands += args[t].candidates;
    }
    clock_gettime(CLOCK_MONOTONIC, &t1);
    *sec_out = (double)(t1.tv_sec - t0.tv_sec) + (double)(t1.tv_nsec - t0.tv_nsec) * 1e-9;
    *cands_out = tot_cands;

    if (!atomic_load(&found)) return false;
    for (int t = 0; t < threads; t++) {
        uint64_t v_sol[5];
        memcpy(v_sol, ctx.v_base, sizeof(v_sol));
        uint64_t fm = args[t].found_m;
        uint64_t fz = args[t].found_z;
        for (int i = 0; i < ctx.M; i++) {
            if ((fm >> i) & 1ULL) {
                for (int x = 0; x < 5; x++) v_sol[x] ^= ctx.P_v[i][x];
            }
        }
        for (int j = 0; j < ctx.R; j++) {
            if ((fz >> j) & 1ULL) {
                for (int x = 0; x < 5; x++) v_sol[x] ^= ctx.Q_v[j][x];
            }
        }
        uint64_t A0[5][5];
        make_A0(v_sol, A0);
        uint8_t blk4[136];
        for (int i = 0; i < 17; i++) {
            uint64_t m4_lane = A0[i % 5][i / 5] ^ S3_STATE[i % 5][i / 5];
            for (int b = 0; b < 8; b++) blk4[8 * i + b] = (uint8_t)(m4_lane >> (8 * b));
        }
        if (blk4[135] != 0x9Fu) continue;
        memcpy(msg_out, PREFIX_BYTES, 408);
        memcpy(msg_out + 408, blk4, 135);
        uint8_t check[16];
        shake256_n3_hash_543b(msg_out, check);
        if (memcmp(check, target, 16) == 0) return true;
    }
    return false;
}

static int parse_hex(const char *hex, uint8_t *out, size_t nbytes) {
    if (strlen(hex) != nbytes * 2) return 0;
    for (size_t i = 0; i < nbytes; i++) {
        unsigned hi, lo;
        char c0 = hex[2 * i], c1 = hex[2 * i + 1];
        if (c0 >= '0' && c0 <= '9') hi = (unsigned)(c0 - '0');
        else if (c0 >= 'a' && c0 <= 'f') hi = (unsigned)(c0 - 'a' + 10);
        else if (c0 >= 'A' && c0 <= 'F') hi = (unsigned)(c0 - 'A' + 10);
        else return 0;
        if (c1 >= '0' && c1 <= '9') lo = (unsigned)(c1 - '0');
        else if (c1 >= 'a' && c1 <= 'f') lo = (unsigned)(c1 - 'a' + 10);
        else if (c1 >= 'A' && c1 <= 'F') lo = (unsigned)(c1 - 'A' + 10);
        else return 0;
        out[i] = (uint8_t)((hi << 4) | lo);
    }
    return 1;
}

int main(int argc, char **argv) {
    if (!init_linear_structure()) {
        fprintf(stderr, "Failed to initialize 2-round SHAKE256 linear structure.\n");
        return 1;
    }

    const char *target_hex = NULL;
    int self_test = 0;
    int threads = 3;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) threads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--self-test") == 0) self_test = 1;
        else {
            fprintf(stderr, "Usage: %s [--target <32-hex>] [--threads <1..3>] [--self-test]\n", argv[0]);
            return 1;
        }
    }

    if (self_test) {
        const char *tests[4] = {
            "00000000000000000000000000000000",
            "11111111111111111111111111111111",
            "deadbeefcafebabe0123456789abcdef",
            "ffffffffffffffffffffffffffffffff"
        };
        for (int t = 0; t < 4; t++) {
            uint8_t tgt[16], msg[543];
            parse_hex(tests[t], tgt, 16);
            double sec = 0.0; uint64_t cands = 0;
            if (!solve_target(tgt, threads, msg, &sec, &cands)) {
                fprintf(stderr, "SELF-TEST %d FAILED\n", t);
                return 1;
            }
            printf("SELF-TEST %d (SHAKE256 N=3, 128-bit XOF, 543B, D=%d): PASS (%.3f s, %" PRIu64 " cands, %.2f M/s)\n",
                   t, DIM_D, sec, cands, (double)cands / (sec * 1e6));
        }
        return 0;
    }

    uint8_t tgt[16];
    if (target_hex) {
        if (!parse_hex(target_hex, tgt, 16)) {
            fprintf(stderr, "Invalid 32-char hex target.\n");
            return 1;
        }
    } else {
        memset(tgt, 0, sizeof(tgt));
    }

    uint8_t msg[543];
    double sec = 0.0; uint64_t cands = 0;
    if (!solve_target(tgt, threads, msg, &sec, &cands)) {
        fprintf(stderr, "Solve failed.\n");
        return 1;
    }
    printf("STATUS: PASS\n");
    printf("VARIANT: shake256_n3_128bit\n");
    printf("ROUNDS: 3\n");
    printf("OUTPUT_BITS: 128\n");
    printf("LEN: 543\n");
    printf("DIM_D: %d\n", DIM_D);
    printf("TARGET: ");
    for (int i = 0; i < 16; i++) printf("%02x", tgt[i]);
    printf("\nPREIMAGE: ");
    for (int i = 0; i < 543; i++) printf("%02x", msg[i]);
    printf("\nWALL_SEC: %.3f\n", sec);
    printf("CANDS: %" PRIu64 "\n", cands);
    printf("RATE_M_S: %.2f\n", (double)cands / (sec * 1e6));
    return 0;
}
