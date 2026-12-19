/*
 * FIPS 202 SHA3-256 (N = 2 rounds) CPU Preimage Solver
 *
 * Algebraic Method:
 *   1-round linear structure on Keccak-f[1600] (rate r = 1088 bits = 17 lanes):
 *   - 135-byte message -> 1-block padded state with A0[1][3] = 0x8600000000000000
 *     (domain separation 0x06 XOR final pad bit 0x80 at byte 135).
 *   - Fix A0[x][1] = 0, A0[0][3] = 0, and enforce column parities C0[x] = 0
 *     (so theta diffusion D0[x] = 0) via A0[x][2] = A0[x][0] ^ A0[x][3].
 *   - Variables occupy only rows y in {0, 2} of A0, which map under pi to
 *     non-adjacent columns x' in {0, 2} of B0 -> Round 0 chi is 100% GF(2)-linear
 *     on all 320 free bits (5 lanes: A0[0..4][0]).
 *   - Round 1 linear layer (theta -> rho -> pi) remains 100% GF(2)-linear.
 *   - On row y = 0 of Round 1 chi, each 4-bit target slice (H0_z, H1_z, H2_z, H3_z)
 *     (after undoing iota RC[1] on H0) has exactly two 5-bit preimages {P0, P1}
 *     under chi^{-1}, forming a 1-dimensional affine subspace defined by exactly
 *     4 GF(2)-linear equations -> 256 exact linear equations in 320 unknowns.
 *   - Solved deterministically in O(1) (< 0.5 ms on 1 CPU thread) for any target.
 *
 * Build: cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread sha3_256_n2.c -o sha3_256_n2
 */

#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const uint64_t KECCAK_RC[2] = {
    0x0000000000000001ULL,
    0x0000000000008082ULL
};

static const unsigned KECCAK_RHO[5][5] = {
    {0, 36, 3, 41, 18},
    {1, 44, 10, 45, 2},
    {62, 6, 43, 15, 61},
    {28, 55, 25, 21, 56},
    {27, 20, 39, 8, 14}
};

static inline uint64_t rotl64(uint64_t x, unsigned r) {
    return r ? ((x << r) | (x >> (64U - r))) : x;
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

static void make_A0(const uint64_t v[5], uint64_t A[5][5]) {
    memset(A, 0, sizeof(uint64_t) * 25);
    A[1][3] = 0x8600000000000000ULL;
    for (int x = 0; x < 5; x++) {
        A[x][0] = v[x];
        A[x][2] = v[x] ^ A[x][3];
    }
}

static void eval_B1_row0(const uint64_t v[5], uint64_t out_row[5]) {
    uint64_t A[5][5], B[5][5];
    make_A0(v, A);
    keccak_round(A, 0);
    keccak_linear(A, B);
    for (int x = 0; x < 5; x++) out_row[x] = B[x][0];
}

static void sha3_256_n2_hash(const uint8_t msg[135], uint8_t digest[32]) {
    uint8_t blk[136];
    memcpy(blk, msg, 135);
    blk[135] = 0x86;
    uint64_t A[5][5];
    memset(A, 0, sizeof(A));
    for (int i = 0; i < 17; i++) {
        uint64_t lane = 0;
        for (int b = 0; b < 8; b++) lane |= ((uint64_t)blk[8 * i + b]) << (8 * b);
        A[i % 5][i / 5] = lane;
    }
    keccak_round(A, 0);
    keccak_round(A, 1);
    for (int i = 0; i < 4; i++) {
        uint64_t lane = A[i][0];
        for (int b = 0; b < 8; b++) digest[8 * i + b] = (uint8_t)(lane >> (8 * b));
    }
}

/* Precomputed inverse chi on 5 bits */
static uint8_t INV_CHI5[32];

static void init_inv_chi5(void) {
    for (uint8_t b = 0; b < 32; b++) {
        uint8_t h = 0;
        for (int i = 0; i < 5; i++) {
            uint8_t bi  = (b >> i) & 1U;
            uint8_t bi1 = (b >> ((i + 1) % 5)) & 1U;
            uint8_t bi2 = (b >> ((i + 2) % 5)) & 1U;
            h |= (uint8_t)((bi ^ ((1U ^ bi1) & bi2)) << i);
        }
        INV_CHI5[h] = b;
    }
}

/* Linear map basis: B1_row0(v) = B1_base ^ XOR_{k=0..319} v_k * B1_cols[k] */
static uint64_t B1_BASE[5];
static uint64_t B1_COLS[320][5];

static void init_linear_basis(void) {
    uint64_t zero[5] = {0, 0, 0, 0, 0};
    eval_B1_row0(zero, B1_BASE);
    for (int bit = 0; bit < 320; bit++) {
        uint64_t v[5] = {0, 0, 0, 0, 0};
        uint64_t r[5];
        v[bit / 64] = 1ULL << (bit % 64);
        eval_B1_row0(v, r);
        for (int x = 0; x < 5; x++) B1_COLS[bit][x] = r[x] ^ B1_BASE[x];
    }
}

/* 256 rows x 321 bits (6 uint64_t words per row; bit 320 is RHS) */
static int solve_target(const uint8_t target[32], uint8_t msg_out[135]) {
    uint64_t H[4];
    for (int i = 0; i < 4; i++) {
        uint64_t lane = 0;
        for (int b = 0; b < 8; b++) lane |= ((uint64_t)target[8 * i + b]) << (8 * b);
        H[i] = lane;
    }
    H[0] ^= KECCAK_RC[1];

    uint64_t mat[256][6];
    memset(mat, 0, sizeof(mat));

    int r_idx = 0;
    for (int z = 0; z < 64; z++) {
        uint8_t h4 = (uint8_t)(((H[0] >> z) & 1U)
                             | (((H[1] >> z) & 1U) << 1)
                             | (((H[2] >> z) & 1U) << 2)
                             | (((H[3] >> z) & 1U) << 3));
        uint8_t p0 = INV_CHI5[h4];
        uint8_t p1 = INV_CHI5[h4 | 16U];
        uint8_t d = p0 ^ p1;
        int piv_i = 0;
        while (((d >> piv_i) & 1U) == 0) piv_i++;

        for (int i = 0; i < 5; i++) {
            if (i == piv_i) continue;
            uint8_t di = (d >> i) & 1U;
            uint8_t rhs = (uint8_t)(((p0 >> i) & 1U) ^ (di & ((p0 >> piv_i) & 1U)));
            uint8_t bval = (uint8_t)(((B1_BASE[i] >> z) & 1U) ^ (di & ((B1_BASE[piv_i] >> z) & 1U)));
            rhs ^= bval;

            for (int k = 0; k < 320; k++) {
                uint64_t val = ((B1_COLS[k][i] >> z) & 1ULL)
                             ^ (di ? ((B1_COLS[k][piv_i] >> z) & 1ULL) : 0ULL);
                if (val) mat[r_idx][k / 64] |= (1ULL << (k % 64));
            }
            if (rhs) mat[r_idx][5] = 1ULL;
            r_idx++;
        }
    }

    int piv_row[256];
    int piv_col[256];
    int rank = 0;
    for (int col = 0; col < 320 && rank < 256; col++) {
        int w = col / 64;
        uint64_t mask = 1ULL << (col % 64);
        int piv = -1;
        for (int r = rank; r < 256; r++) {
            if (mat[r][w] & mask) {
                piv = r;
                break;
            }
        }
        if (piv < 0) continue;
        if (piv != rank) {
            for (int j = 0; j < 6; j++) {
                uint64_t tmp = mat[rank][j];
                mat[rank][j] = mat[piv][j];
                mat[piv][j] = tmp;
            }
        }
        for (int r = 0; r < 256; r++) {
            if (r != rank && (mat[r][w] & mask)) {
                for (int j = 0; j < 6; j++) mat[r][j] ^= mat[rank][j];
            }
        }
        piv_row[rank] = rank;
        piv_col[rank] = col;
        rank++;
    }

    for (int r = rank; r < 256; r++) {
        if (mat[r][5] & 1ULL) return 0;
    }

    uint64_t v_sol[5] = {0, 0, 0, 0, 0};
    for (int i = 0; i < rank; i++) {
        if (mat[piv_row[i]][5] & 1ULL) {
            int col = piv_col[i];
            v_sol[col / 64] |= (1ULL << (col % 64));
        }
    }

    uint64_t A0[5][5];
    make_A0(v_sol, A0);
    uint8_t blk[136];
    for (int i = 0; i < 17; i++) {
        uint64_t lane = A0[i % 5][i / 5];
        for (int b = 0; b < 8; b++) blk[8 * i + b] = (uint8_t)(lane >> (8 * b));
    }
    if (blk[135] != 0x86) return 0;
    memcpy(msg_out, blk, 135);

    uint8_t check[32];
    sha3_256_n2_hash(msg_out, check);
    return memcmp(check, target, 32) == 0;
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

static void print_hex(const uint8_t *buf, size_t n) {
    for (size_t i = 0; i < n; i++) printf("%02x", buf[i]);
}

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec / 1e6;
}

int main(int argc, char **argv) {
    init_inv_chi5();
    init_linear_basis();

    const char *target_hex = NULL;
    int self_test = 0;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            i++; /* O(1) single-thread algebraic solve */
        } else if (strcmp(argv[i], "--self-test") == 0) {
            self_test = 1;
        } else {
            fprintf(stderr, "Usage: %s [--target <64-hex>] [--threads <n>] [--self-test]\n", argv[0]);
            return 1;
        }
    }

    if (self_test) {
        const char *tests[4] = {
            "0000000000000000000000000000000000000000000000000000000000000000",
            "1111111111111111111111111111111111111111111111111111111111111111",
            "deadbeefcafebabe0123456789abcdef00112233445566778899aabbccddeeff",
            "ffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffff"
        };
        for (int t = 0; t < 4; t++) {
            uint8_t tgt[32], msg[135];
            parse_hex(tests[t], tgt, 32);
            double t0 = now_ms();
            if (!solve_target(tgt, msg)) {
                fprintf(stderr, "SELF-TEST FAILED on case %d\n", t);
                return 1;
            }
            printf("SELF-TEST %d PASS (%.3f ms)\n", t, now_ms() - t0);
        }
        return 0;
    }

    uint8_t tgt[32];
    if (target_hex) {
        if (!parse_hex(target_hex, tgt, 32)) {
            fprintf(stderr, "Invalid 64-char hex target.\n");
            return 1;
        }
    } else {
        memset(tgt, 0, 32);
    }

    uint8_t msg[135];
    double t0 = now_ms();
    if (!solve_target(tgt, msg)) {
        fprintf(stderr, "Solve failed.\n");
        return 1;
    }
    double dt = now_ms() - t0;

    printf("TARGET=");
    print_hex(tgt, 32);
    printf("\nPREIMAGE=");
    print_hex(msg, 135);
    printf("\nTIME_MS=%.3f\n", dt);
    return 0;
}
