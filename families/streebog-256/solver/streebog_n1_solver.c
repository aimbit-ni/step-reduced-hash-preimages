/*
 * streebog_n1_solver.c — Deterministic O(1) CPU Preimage Solver for:
 *   1. Full RFC 6986 / GOST R 34.11-2012 Streebog-256 at N = 1 / 12 rounds
 *      (standard IV_256 = 0x01^64, RFC 6986 padding, g_N, g_0(N), g_0(Sigma))
 *   2. Streebog-512 Multi-Block Chaining (g_N) at N = 1 / 12 rounds
 *      (standard IV_512 = 0x00^64, full 512-bit state target)
 *
 * Algebraic Method:
 *   (A) Exact C_0 cancellation: setting m = C_0 ^ d gives
 *       g_N^{(1)}(N, h, C_0 ^ d) = L(P(S(u ^ d) ^ S(u))) ^ h ^ C_0 ^ d,
 *       where u = LPS(h ^ N) ^ C_0.
 *   (B) 64-Byte Decoupled 4-Block Zero-Sum Gadgets:
 *       For any matrix position (r, c), let m_1(x) = C_0 with byte (r,c) := x
 *       and m_2(x) = C_0 with byte (r,c) := 255 - x. The 4-block sequence
 *       (m_1(x), m_2(x), m_1(x), m_2(x)):
 *         - has CONSTANT 512-bit modular sum (independent of x, zero carry),
 *         - cancels all direct message XORs (m_1 ^ m_2 ^ m_1 ^ m_2 == 0),
 *         - leaves all 7 words k != c of h unchanged,
 *         - leaves all 7 bytes r' != r of L^{-1}(h[c]) unchanged,
 *         - XORs byte r of L^{-1}(h[c]) by a 1-byte value gamma(x) in GF(2)^8.
 *       Two consecutive 4-block gadgets per byte (r,c) cover 256/256 targets.
 *   (C) Truncated Half-State 32x32 GF(2) Linear Inversion (Full RFC 6986 Streebog-256):
 *       In h_out = g_0^{(1)}(0, h_N, Sigma) = LPS(X) ^ X ^ const (X = LPS(h_N) ^ Sigma),
 *       Streebog-256 outputs only words h_out[4..7]. Fixing X[4..7][4..7] = 0 decouples
 *       X[4..7][0..3] via four independent full-rank (32/32) 32x32 GF(2) linear systems
 *       on high32(L^{-1}(low32)), then recovers X[0..3][4..7] via 16 S^{-1} lookups.
 *       Setting m_0 = (Sigma* - pad - Sigma_gadgets) mod 2^512 and steering h_1 -> H_0
 *       with the 64 decoupled zero-sum gadgets hits ANY 256-bit target in ~1 ms!
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread streebog_n1_solver.c -o streebog_n1_solver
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

static const uint8_t PI[256] = {
    252,238,221, 17,207,110, 49, 22,251,196,250,218, 35,197,  4, 77,
    233,119,240,219,147, 46,153,186, 23, 54,241,187, 20,205, 95,193,
    249, 24,101, 90,226, 92,239, 33,129, 28, 60, 66,139,  1,142, 79,
      5,132,  2,174,227,106,143,160,  6, 11,237,152,127,212,211, 31,
    235, 52, 44, 81,234,200, 72,171,242, 42,104,162,253, 58,206,204,
    181,112, 14, 86,  8, 12,118, 18,191,114, 19, 71,156,183, 93,135,
     21,161,150, 41, 16,123,154,199,243,145,120,111,157,158,178,177,
     50,117, 25, 61,255, 53,138,126,109, 84,198,128,195,189, 13, 87,
    223,245, 36,169, 62,168, 67,201,215,121,214,246,124, 34,185,  3,
    224, 15,236,222,122,148,176,188,220,232, 40, 80, 78, 51, 10, 74,
    167,151, 96,115, 30,  0, 98, 68, 26,184, 56,130,100,159, 38, 65,
    173, 69, 70,146, 39, 94, 85, 47,140,163,165,125,105,213,149, 59,
      7, 88,179, 64,134,172, 29,247, 48, 55,107,228,136,217,231,137,
    225, 27,131, 73, 76, 63,248,254,141, 83,170,144,202,216,133, 97,
     32,113,103,164, 45, 43,  9, 91,203,155, 37,208,190,229,108, 82,
     89,166,116,210,230,244,180,192,209,102,175,194, 57, 75, 99,182
};

static const uint64_t L_COLS[64] = {
    0x641c314b2b8ee083ULL, 0xc83862965601dd1bULL, 0x8d70c431ac02a736ULL, 0x07e095624504536cULL,
    0x0edd37c48a08a6d8ULL, 0x1ca76e95091051adULL, 0x3853dc371220a247ULL, 0x70a6a56e2440598eULL,
    0xa48b474f9ef5dc18ULL, 0x550b8e9e21f7a530ULL, 0xaa16012142f35760ULL, 0x492c024284fbaec0ULL,
    0x9258048415eb419dULL, 0x39b008152acb8227ULL, 0x727d102a548b194eULL, 0xe4fa2054a80b329cULL,
    0xf97d86d98a327728ULL, 0xeffa11af0964ee50ULL, 0xc3e9224312c8c1a0ULL, 0x9bcf4486248d9f5dULL,
    0x2b838811480723baULL, 0x561b0d22900e4669ULL, 0xac361a443d1c8cd2ULL, 0x456c34887a3805b9ULL,
    0x5b068c651810a89eULL, 0xb60c05ca30204d21ULL, 0x71180a8960409a42ULL, 0xe230140fc0802984ULL,
    0xd960281e9d1d5215ULL, 0xafc0503c273aa42aULL, 0x439da0784e745554ULL, 0x86275df09ce8aaa8ULL,
    0x0321658cba93c138ULL, 0x0642ca05693b9f70ULL, 0x0c84890ad27623e0ULL, 0x18150f14b9ec46ddULL,
    0x302a1e286fc58ca7ULL, 0x60543c50de970553ULL, 0xc0a878a0a1330aa6ULL, 0x9d4df05d5f661451ULL,
    0xaccc9ca9328a8950ULL, 0x4585254f64090fa0ULL, 0x8a174a9ec8121e5dULL, 0x092e94218d243cbaULL,
    0x125c354207487869ULL, 0x24b86a840e90f0d2ULL, 0x486dd4151c3dfdb9ULL, 0x90dab52a387ae76fULL,
    0x46b60f011a83988eULL, 0x8c711e02341b2d01ULL, 0x05e23c0468365a02ULL, 0x0ad97808d06cb404ULL,
    0x14aff010bdd87508ULL, 0x2843fd2067adea10ULL, 0x5086e740ce47c920ULL, 0xa011d380818e8f40ULL,
    0x83478b07b2468764ULL, 0x1b8e0b0e798c13c8ULL, 0x3601161cf205268dULL, 0x6c022c38f90a4c07ULL,
    0xd8045870ef14980eULL, 0xad08b0e0c3282d1cULL, 0x47107ddd9b505a38ULL, 0x8e20faa72ba0b470ULL
};

static const uint64_t STREEBOG_C[12][8] = {
    { 0xdd806559f2a64507ULL, 0x05767436cc744d23ULL, 0xa2422a08a460d315ULL, 0x4b7ce09192676901ULL,
      0x714eb88d7585c4fcULL, 0x2f6a76432e45d016ULL, 0xebcb2f81c0657c1fULL, 0xb1085bda1ecadae9ULL },
    { 0xe679047021b19bb7ULL, 0x55dda21bd7cbcd56ULL, 0x5cb561c2db0aa7caULL, 0x9ab5176b12d69958ULL,
      0x61d55e0f16b50131ULL, 0xf3feea720a232b98ULL, 0x4fe39d460f70b5d7ULL, 0x6fa3b58aa99d2f1aULL },
    { 0x991e96f50aba0ab2ULL, 0xc2b6f443867adb31ULL, 0xc1c93a376062db09ULL, 0xd3e20fe490359eb1ULL,
      0xf2ea7514b1297b7bULL, 0x06f15e5f529c1f8bULL, 0x0a39fc286a3d8435ULL, 0xf574dcac2bce2fc7ULL },
    { 0x220cbebc84e3d12eULL, 0x3453eaa193e837f1ULL, 0xd8b71333935203beULL, 0xa9d72c82ed03d675ULL,
      0x9d721cad685e353fULL, 0x488e857e335c3c7dULL, 0xf948e1a05d71e4ddULL, 0xef1fdfb3e81566d2ULL },
    { 0x601758fd7c6cfe57ULL, 0x7a56a27ea9ea63f5ULL, 0xdfff00b723271a16ULL, 0xbfcd1747253af5a3ULL,
      0x359e35d7800fffbdULL, 0x7f151c1f1686104aULL, 0x9a3f410c6ca92363ULL, 0x4bea6bacad474799ULL },
    { 0xfa68407a46647d6eULL, 0xbf71c57236904f35ULL, 0x0af21f66c2bec6b6ULL, 0xcffaa6b71c9ab7b4ULL,
      0x187f9ab49af08ec6ULL, 0x2d66c4f95142a46cULL, 0x6fa4c33b7a3039c0ULL, 0xae4faeae1d3ad3d9ULL },
    { 0x8886564d3a14d493ULL, 0x3517454ca23c4af3ULL, 0x06476983284a0504ULL, 0x0992abc52d822c37ULL,
      0xd3473e33197a93c9ULL, 0x399ec6c7e6bf87c9ULL, 0x51ac86febf240954ULL, 0xf4c70e16eeaac5ecULL },
    { 0xa47f0dd4bf02e71eULL, 0x36acc2355951a8d9ULL, 0x69d18d2bd1a5c42fULL, 0xf4892bcb929b0690ULL,
      0x89b4443b4ddbc49aULL, 0x4eb7f8719c36de1eULL, 0x03e7aa020c6e4141ULL, 0x9b1f5b424d93c9a7ULL },
    { 0x7261445183235adbULL, 0x0e38dc92cb1f2a60ULL, 0x7b2b8a9aa6079c54ULL, 0x800a440bdbb2ceb1ULL,
      0x3cd955b7e00d0984ULL, 0x3a7d3a1b25894224ULL, 0x944c9ad8ec165fdeULL, 0x378f5a541631229bULL },
    { 0x74b4c7fb98459cedULL, 0x3698fad1153bb6c3ULL, 0x7a1e6c303b7652f4ULL, 0x9fe76702af69334bULL,
      0x1fffe18a1b336103ULL, 0x8941e71cff8a78dbULL, 0x382ae548b2e4f3f3ULL, 0xabbedea680056f52ULL },
    { 0x6bcaa4cd81f32d1bULL, 0xdea2594ac06fd85dULL, 0xefbacd1d7d476e98ULL, 0x8a1d71efea48b9caULL,
      0x2001802114846679ULL, 0xd8fa6bbbebab0761ULL, 0x3002c6cd635afe94ULL, 0x7bcd9ed0efc889fbULL },
    { 0x48bc924af11bd720ULL, 0xfaf417d5d9b21b99ULL, 0xe71da4aa88e12852ULL, 0x5d80ef9d1891cc86ULL,
      0xf82012d430219f9bULL, 0xcda43c32bcdf1d77ULL, 0xd21380b00449b17aULL, 0x378ee767f11631baULL }
};

static uint8_t  INV_PI[256];
static uint64_t TR[8][256];
static uint64_t L_BYTE[8][256];
static uint64_t L_INV_BYTE[8][256];
static uint32_t M32_INV[32];

static void invert_gf2_64(const uint64_t cols[64], uint64_t icols[64]) {
    uint64_t rows[64], inv[64];
    memset(rows, 0, sizeof(rows));
    for (int c = 0; c < 64; c++) {
        for (int r = 0; r < 64; r++) {
            if ((cols[c] >> r) & 1ULL) rows[r] |= (1ULL << c);
        }
        inv[c] = 1ULL << c;
    }
    for (int col = 0; col < 64; col++) {
        int piv = col;
        while (piv < 64 && !((rows[piv] >> col) & 1ULL)) piv++;
        uint64_t tmp = rows[col]; rows[col] = rows[piv]; rows[piv] = tmp;
        tmp = inv[col]; inv[col] = inv[piv]; inv[piv] = tmp;
        for (int r = 0; r < 64; r++) {
            if (r != col && ((rows[r] >> col) & 1ULL)) {
                rows[r] ^= rows[col];
                inv[r]  ^= inv[col];
            }
        }
    }
    memset(icols, 0, 64 * sizeof(uint64_t));
    for (int r = 0; r < 64; r++)
        for (int c = 0; c < 64; c++)
            if ((inv[r] >> c) & 1ULL) icols[c] |= (1ULL << r);
}

static void invert_gf2_32(const uint32_t cols[32], uint32_t icols[32]) {
    uint32_t rows[32], inv[32];
    memset(rows, 0, sizeof(rows));
    for (int c = 0; c < 32; c++) {
        for (int r = 0; r < 32; r++) {
            if ((cols[c] >> r) & 1u) rows[r] |= (1u << c);
        }
        inv[c] = 1u << c;
    }
    for (int col = 0; col < 32; col++) {
        int piv = col;
        while (piv < 32 && !((rows[piv] >> col) & 1u)) piv++;
        uint32_t tmp = rows[col]; rows[col] = rows[piv]; rows[piv] = tmp;
        tmp = inv[col]; inv[col] = inv[piv]; inv[piv] = tmp;
        for (int r = 0; r < 32; r++) {
            if (r != col && ((rows[r] >> col) & 1u)) {
                rows[r] ^= rows[col];
                inv[r]  ^= inv[col];
            }
        }
    }
    memset(icols, 0, 32 * sizeof(uint32_t));
    for (int r = 0; r < 32; r++)
        for (int c = 0; c < 32; c++)
            if ((inv[r] >> c) & 1u) icols[c] |= (1u << r);
}

static void init_tables(void) {
    for (int x = 0; x < 256; x++) INV_PI[PI[x]] = (uint8_t)x;
    uint64_t l_inv[64];
    invert_gf2_64(L_COLS, l_inv);
    for (int b = 0; b < 8; b++) {
        for (int v = 0; v < 256; v++) {
            uint64_t lv = 0, liv = 0;
            for (int bit = 0; bit < 8; bit++) {
                if ((v >> bit) & 1) {
                    lv  ^= L_COLS[8 * b + bit];
                    liv ^= l_inv[8 * b + bit];
                }
            }
            L_BYTE[b][v]     = lv;
            L_INV_BYTE[b][v] = liv;
        }
        for (int x = 0; x < 256; x++) TR[b][x] = L_BYTE[b][PI[x]];
    }
    uint32_t m32[32];
    for (int c = 0; c < 32; c++) m32[c] = (uint32_t)(l_inv[c] >> 32);
    invert_gf2_32(m32, M32_INV);
}

static inline uint64_t apply_l_inv(uint64_t v) {
    return L_INV_BYTE[0][(v >>  0) & 0xffu] ^ L_INV_BYTE[1][(v >>  8) & 0xffu] ^
           L_INV_BYTE[2][(v >> 16) & 0xffu] ^ L_INV_BYTE[3][(v >> 24) & 0xffu] ^
           L_INV_BYTE[4][(v >> 32) & 0xffu] ^ L_INV_BYTE[5][(v >> 40) & 0xffu] ^
           L_INV_BYTE[6][(v >> 48) & 0xffu] ^ L_INV_BYTE[7][(v >> 56) & 0xffu];
}

static inline uint32_t apply_m32_inv(uint32_t v) {
    uint32_t out = 0;
    for (int c = 0; c < 32; c++) if ((v >> c) & 1u) out ^= M32_INV[c];
    return out;
}

static inline void lps(const uint64_t in[8], uint64_t out[8]) {
    uint64_t tmp[8];
    for (int i = 0; i < 8; i++) {
        uint64_t v = 0;
        for (int j = 0; j < 8; j++) v ^= TR[j][(in[j] >> (8 * i)) & 0xffu];
        tmp[i] = v;
    }
    memcpy(out, tmp, 64);
}

static inline void g_n(const uint64_t N_vec[8], const uint64_t h[8],
                       const uint64_t m[8], int rounds, uint64_t out[8]) {
    uint64_t K[8], st[8], x[8];
    for (int i = 0; i < 8; i++) x[i] = h[i] ^ N_vec[i];
    lps(x, K);
    for (int i = 0; i < 8; i++) st[i] = K[i] ^ m[i];
    for (int r = 0; r < rounds; r++) {
        lps(st, st);
        for (int i = 0; i < 8; i++) x[i] = K[i] ^ STREEBOG_C[r][i];
        lps(x, K);
        for (int i = 0; i < 8; i++) st[i] ^= K[i];
    }
    for (int i = 0; i < 8; i++) out[i] = st[i] ^ h[i] ^ m[i];
}

static void add512(const uint64_t a[8], const uint64_t b[8], uint64_t out[8]) {
    uint64_t carry = 0;
    for (int i = 0; i < 8; i++) {
        uint64_t s1 = a[i] + b[i];
        uint64_t c1 = (s1 < a[i]) ? 1ULL : 0ULL;
        uint64_t s2 = s1 + carry;
        uint64_t c2 = (s2 < s1) ? 1ULL : 0ULL;
        out[i] = s2;
        carry = c1 + c2;
    }
}

static void sub512(const uint64_t a[8], const uint64_t b[8], uint64_t out[8]) {
    uint64_t borrow = 0;
    for (int i = 0; i < 8; i++) {
        uint64_t d1 = a[i] - b[i];
        uint64_t b1 = (a[i] < b[i]) ? 1ULL : 0ULL;
        uint64_t d2 = d1 - borrow;
        uint64_t b2 = (d1 < borrow) ? 1ULL : 0ULL;
        out[i] = d2;
        borrow = b1 + b2;
    }
}

static uint64_t load_le64(const uint8_t *p) {
    uint64_t v = 0;
    for (int i = 0; i < 8; i++) v |= (uint64_t)p[i] << (8 * i);
    return v;
}

static void store_le64(uint8_t *p, uint64_t v) {
    for (int i = 0; i < 8; i++) p[i] = (uint8_t)((v >> (8 * i)) & 0xffu);
}

static void streebog_hash(const uint8_t *msg, size_t len, int bits, int rounds, uint8_t *digest) {
    uint64_t h[8], N[8], Sig[8], m[8], z[8] = {0};
    uint64_t step512[8] = { 512ULL, 0,0,0,0,0,0,0 };
    for (int i = 0; i < 8; i++) {
        h[i] = (bits == 256) ? 0x0101010101010101ULL : 0ULL;
        N[i] = 0ULL;
        Sig[i] = 0ULL;
    }
    size_t off = 0;
    while (len - off >= 64) {
        for (int i = 0; i < 8; i++) m[i] = load_le64(msg + off + 8 * i);
        g_n(N, h, m, rounds, h);
        add512(N, step512, N);
        add512(Sig, m, Sig);
        off += 64;
    }
    uint8_t pad[64];
    memset(pad, 0, 64);
    size_t rem = len - off;
    if (rem > 0) memcpy(pad, msg + off, rem);
    pad[rem] = 0x01u;
    for (int i = 0; i < 8; i++) m[i] = load_le64(pad + 8 * i);
    g_n(N, h, m, rounds, h);
    uint64_t rem_bits[8] = { (uint64_t)rem * 8ULL, 0,0,0,0,0,0,0 };
    add512(N, rem_bits, N);
    add512(Sig, m, Sig);
    g_n(z, h, N, rounds, h);
    g_n(z, h, Sig, rounds, h);
    uint8_t raw[64];
    for (int i = 0; i < 8; i++) store_le64(raw + 8 * i, h[i]);
    if (bits == 256) memcpy(digest, raw + 32, 32);
    else memcpy(digest, raw, 64);
}

static void streebog_chain_512(const uint8_t *msg, size_t nblocks, int rounds, uint8_t digest[64]) {
    uint64_t h[8] = {0}, N[8] = {0}, m[8];
    uint64_t step512[8] = { 512ULL, 0,0,0,0,0,0,0 };
    for (size_t b = 0; b < nblocks; b++) {
        for (int i = 0; i < 8; i++) m[i] = load_le64(msg + 64 * b + 8 * i);
        g_n(N, h, m, rounds, h);
        add512(N, step512, N);
    }
    for (int i = 0; i < 8; i++) store_le64(digest + 8 * i, h[i]);
}

/* Fast single-byte 4-block Zero-Sum Gadget evaluator:
 * Returns gamma = byte r of L^{-1}(h_after[c] ^ h[c]) directly in O(4) S-box steps,
 * using ONLY word r of LPS(h ^ N) per block (8 TR lookups instead of 64)! */
static inline uint8_t gadget_4blk_gamma(const uint64_t h[8], uint64_t N_val,
                                        int r, int c, uint8_t x, uint64_t *h_c_out) {
    const uint8_t c0_rc = (uint8_t)((STREEBOG_C[0][r] >> (8 * c)) & 0xffu);
    const uint8_t d1 = (uint8_t)(x ^ c0_rc);
    const uint8_t d2 = (uint8_t)((uint8_t)(255u - x) ^ c0_rc);
    uint64_t cur[8];
    memcpy(cur, h, 64);
    uint8_t gamma = 0;
    const uint8_t ds[4] = { d1, d2, d1, d2 };
    for (int step = 0; step < 4; step++) {
        /* Compute ONLY word r of LPS(cur ^ N) -> need byte (r, c) of u = LPS(cur ^ N) ^ C_0 */
        uint64_t lps_r = 0;
        for (int j = 0; j < 8; j++) {
            uint64_t hj = cur[j] ^ ((j == 0) ? N_val : 0ULL);
            lps_r ^= TR[j][(hj >> (8 * r)) & 0xffu];
        }
        uint8_t u_rc = (uint8_t)(((lps_r ^ STREEBOG_C[0][r]) >> (8 * c)) & 0xffu);
        uint8_t s = (uint8_t)(PI[u_rc ^ ds[step]] ^ PI[u_rc]);
        gamma ^= s;
        for (int k = 0; k < 8; k++) cur[k] ^= STREEBOG_C[0][k];
        cur[r] ^= (uint64_t)ds[step] << (8 * c);
        cur[c] ^= L_BYTE[r][s];
        N_val += 512ULL;
    }
    if (h_c_out) *h_c_out = cur[c];
    return gamma;
}

static void emit_4blk_gadget(uint64_t h[8], uint64_t *N_val, int r, int c,
                             uint8_t x, uint8_t *out_bytes) {
    uint64_t m1[8], m2[8];
    memcpy(m1, STREEBOG_C[0], 64);
    memcpy(m2, STREEBOG_C[0], 64);
    uint64_t mask = 0xffULL << (8 * c);
    m1[r] = (m1[r] & ~mask) | ((uint64_t)x << (8 * c));
    m2[r] = (m2[r] & ~mask) | ((uint64_t)(255u - x) << (8 * c));
    const uint64_t *seq[4] = { m1, m2, m1, m2 };
    for (int step = 0; step < 4; step++) {
        uint64_t Nv[8] = { *N_val, 0,0,0,0,0,0,0 };
        g_n(Nv, h, seq[step], 1, h);
        for (int i = 0; i < 8; i++) store_le64(out_bytes + 64 * step + 8 * i, seq[step][i]);
        *N_val += 512ULL;
    }
}

/* Steer 512-bit state h -> H_goal using 64 * 8 = 512 zero-sum blocks (32,768 bytes) */
static int steer_512_zero_sum(uint64_t h[8], const uint64_t H_goal[8],
                              uint64_t N_start, uint8_t *out_bytes) {
    uint64_t N_cur = N_start;
    size_t pos = 0;
    for (int c = 0; c < 8; c++) {
        for (int r = 0; r < 8; r++) {
            uint8_t want = (uint8_t)((apply_l_inv(h[c] ^ H_goal[c]) >> (8 * r)) & 0xffu);
            int found = 0;
            for (int x1 = 0; x1 < 256 && !found; x1++) {
                uint64_t h1[8];
                memcpy(h1, h, 64);
                uint64_t hc1 = 0;
                uint8_t g1 = gadget_4blk_gamma(h, N_cur, r, c, (uint8_t)x1, &hc1);
                h1[c] = hc1;
                uint8_t need2 = (uint8_t)(want ^ g1);
                for (int x2 = 0; x2 < 256; x2++) {
                    uint8_t g2 = gadget_4blk_gamma(h1, N_cur + 2048ULL, r, c, (uint8_t)x2, NULL);
                    if (g2 == need2) {
                        emit_4blk_gadget(h, &N_cur, r, c, (uint8_t)x1, out_bytes + pos);
                        pos += 256;
                        emit_4blk_gadget(h, &N_cur, r, c, (uint8_t)x2, out_bytes + pos);
                        pos += 256;
                        found = 1;
                        break;
                    }
                }
            }
            if (!found) return 0;
        }
    }
    return memcmp(h, H_goal, 64) == 0;
}

/* Mode 1: Full RFC 6986 Streebog-256 N = 1 / 12 Preimage Solver (32,832 B message) */
static int solve_streebog256_n1(const uint8_t target[32], uint8_t *msg_out) {
    uint64_t T4[4];
    for (int i = 0; i < 4; i++) T4[i] = load_le64(target + 8 * i);

    const uint64_t H0[8] = {0};
    const uint64_t z[8] = {0};
    const uint64_t N_tot[8] = { 513ULL * 512ULL, 0,0,0,0,0,0,0 };
    const uint64_t pad[8] = { 1ULL, 0,0,0,0,0,0,0 };

    uint64_t h_pad[8], h_N[8];
    g_n(N_tot, H0, pad, 1, h_pad);
    g_n(z, h_pad, N_tot, 1, h_N);

    /* Exact O(1) Truncated Half-State 32x32 GF(2) Linear Inversion for Sigma* */
    uint64_t K0[8], K1[8], tmp[8], con[8], X[8] = {0};
    lps(h_N, K0);
    for (int i = 0; i < 8; i++) tmp[i] = K0[i] ^ STREEBOG_C[0][i];
    lps(tmp, K1);
    for (int i = 0; i < 8; i++) con[i] = K1[i] ^ h_N[i] ^ K0[i];

    const uint32_t want_hi = (uint32_t)PI[0] | ((uint32_t)PI[0] << 8) |
                             ((uint32_t)PI[0] << 16) | ((uint32_t)PI[0] << 24);
    for (int i = 4; i < 8; i++) {
        uint64_t base_linv = apply_l_inv(T4[i - 4] ^ con[i]);
        uint32_t x_lo = apply_m32_inv(want_hi ^ (uint32_t)(base_linv >> 32));
        X[i] = (uint64_t)x_lo;
        uint64_t full_linv = apply_l_inv(T4[i - 4] ^ con[i] ^ X[i]);
        for (int j = 0; j < 4; j++) {
            uint8_t sb = (uint8_t)((full_linv >> (8 * j)) & 0xffu);
            X[j] |= (uint64_t)INV_PI[sb] << (8 * i);
        }
    }
    uint64_t Sig_star[8];
    for (int i = 0; i < 8; i++) Sig_star[i] = X[i] ^ K0[i];

    /* Compute constant sum of all 512 zero-sum gadget blocks + pad */
    uint64_t sig_rest[8];
    memcpy(sig_rest, pad, 64);
    for (int r = 0; r < 8; r++) {
        for (int c = 0; c < 8; c++) {
            uint64_t m1[8], m2[8];
            memcpy(m1, STREEBOG_C[0], 64);
            memcpy(m2, STREEBOG_C[0], 64);
            uint64_t mask = 0xffULL << (8 * c);
            m1[r] &= ~mask;
            m2[r] = (m2[r] & ~mask) | (255ULL << (8 * c));
            for (int rep = 0; rep < 4; rep++) {
                add512(sig_rest, m1, sig_rest);
                add512(sig_rest, m2, sig_rest);
            }
        }
    }

    uint64_t m0[8];
    sub512(Sig_star, sig_rest, m0);
    for (int i = 0; i < 8; i++) store_le64(msg_out + 8 * i, m0[i]);

    uint64_t h[8];
    for (int i = 0; i < 8; i++) h[i] = 0x0101010101010101ULL;
    g_n(z, h, m0, 1, h);

    if (!steer_512_zero_sum(h, H0, 512ULL, msg_out + 64)) return 0;

    uint8_t verify[32];
    streebog_hash(msg_out, 513 * 64, 256, 1, verify);
    return memcmp(verify, target, 32) == 0;
}

/* Mode 2: Streebog-512 N = 1 / 12 Multi-Block Chaining (g_N) Preimage Solver (32,768 B) */
static int solve_streebog512_chain_n1(const uint8_t target[64], uint8_t *msg_out) {
    uint64_t H_goal[8], h[8] = {0};
    for (int i = 0; i < 8; i++) H_goal[i] = load_le64(target + 8 * i);
    if (!steer_512_zero_sum(h, H_goal, 0ULL, msg_out)) return 0;
    uint8_t verify[64];
    streebog_chain_512(msg_out, 512, 1, verify);
    return memcmp(verify, target, 64) == 0;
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
    size_t n = (size_t)(bits / 8);
    if (!parse_hex(exp_hex, exp, n)) return 0;
    streebog_hash(msg, len, bits, 12, got);
    return memcmp(got, exp, n) == 0;
}

static int self_test(void) {
    const uint8_t m1[64] = "012345678901234567890123456789012345678901234567890123456789012";
    const uint8_t abc[3] = { 'a', 'b', 'c' };
    if (!check_vec(m1, 63, 512,
        "1b54d01a4af5b9d5cc3d86d68d285462b19abc2475222f35c085122be4ba1ffa"
        "00ad30f8767b3a82384c6574f024c311e2a481332b08ef7f41797891c1646f48") ||
        !check_vec(m1, 63, 256,
        "9d151eefd8590b89daa6ba6cb74af9275dd051026bb149a452fd84e5e57b5500") ||
        !check_vec(NULL, 0, 256,
        "3f539a213e97c802cc229d474c6aa32a825a360b2a933a949fd925208d9ce1bb") ||
        !check_vec(NULL, 0, 512,
        "8e945da209aa869f0455928529bcae4679e9873ab707b55315f56ceb98bef0a7"
        "362f715528356ee83cda5f2aac4c6ad2ba3a715c1bcd81cb8e9f90bf4c1c1a8a") ||
        !check_vec(abc, 3, 256,
        "4e2919cf137ed41ec4fb6270c61826cc4fffb660341e0af3688cd0626d23b481") ||
        !check_vec(abc, 3, 512,
        "28156e28317da7c98f4fe2bed6b542d0dab85bb224445fcedaf75d46e26d7eb8"
        "d5997f3e0915dd6b7f0aab08d9c8beb0d8c64bae2ab8b3c8c6bc53b3bf0db728")) {
        fprintf(stderr, "SELF-TEST FAIL: RFC 6986 12-round official vector mismatch\n");
        return 0;
    }

    uint8_t *buf = (uint8_t *)malloc(513 * 64);
    if (!buf) return 0;

    uint8_t zero256[32] = {0}, rand256[32];
    for (int i = 0; i < 32; i++) rand256[i] = (uint8_t)(i * 37 + 13);
    double t0 = now_sec();
    if (!solve_streebog256_n1(zero256, buf)) { fprintf(stderr, "SELF-TEST FAIL: 256 zero\n"); free(buf); return 0; }
    double dt_z256 = (now_sec() - t0) * 1e3;
    t0 = now_sec();
    if (!solve_streebog256_n1(rand256, buf)) { fprintf(stderr, "SELF-TEST FAIL: 256 rand\n"); free(buf); return 0; }
    double dt_r256 = (now_sec() - t0) * 1e3;

    uint8_t zero512[64] = {0}, rand512[64];
    for (int i = 0; i < 64; i++) rand512[i] = (uint8_t)(i * 53 + 7);
    t0 = now_sec();
    if (!solve_streebog512_chain_n1(zero512, buf)) { fprintf(stderr, "SELF-TEST FAIL: 512 zero\n"); free(buf); return 0; }
    double dt_z512 = (now_sec() - t0) * 1e3;
    t0 = now_sec();
    if (!solve_streebog512_chain_n1(rand512, buf)) { fprintf(stderr, "SELF-TEST FAIL: 512 rand\n"); free(buf); return 0; }
    double dt_r512 = (now_sec() - t0) * 1e3;

    free(buf);
    printf("self-test OK (6/6 RFC 6986 12-round vectors + Full Streebog-256 N=1 [zero=%.3f ms, rand=%.3f ms] + Streebog-512 chain N=1 [zero=%.3f ms, rand=%.3f ms])\n",
           dt_z256, dt_r256, dt_z512, dt_r512);
    return 1;
}

int main(int argc, char **argv) {
    init_tables();
    int do_selftest = 0;
    int mode_512 = 0;
    const char *target_hex = NULL;
    const char *out_path = NULL;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) {
            do_selftest = 1;
        } else if (strcmp(argv[i], "--mode") == 0 && i + 1 < argc) {
            const char *m = argv[++i];
            if (strcmp(m, "512-compress") == 0) mode_512 = 1;
            else if (strcmp(m, "256") == 0) mode_512 = 0;
            else { fprintf(stderr, "Unknown --mode %s (use 256 or 512-compress)\n", m); return 1; }
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc) {
            out_path = argv[++i];
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            i++; /* deterministic O(1) single-thread solver */
        }
    }

    if (do_selftest) return self_test() ? 0 : 1;
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <64|128-hex> [--mode 256|512-compress] [--out <file>] [--threads 1]\n", argv[0]);
        return 1;
    }

    size_t tlen = strlen(target_hex);
    if (tlen == 128) mode_512 = 1;
    else if (tlen == 64) mode_512 = 0;
    else {
        fprintf(stderr, "Invalid target hex length %zu (expected 64 for Streebog-256 or 128 for Streebog-512)\n", tlen);
        return 1;
    }

    size_t msg_len = mode_512 ? (512 * 64) : (513 * 64);
    uint8_t *msg = (uint8_t *)malloc(msg_len);
    if (!msg) return 1;

    uint8_t target[64];
    if (!parse_hex(target_hex, target, mode_512 ? 64 : 32)) {
        fprintf(stderr, "Invalid hex target\n");
        free(msg);
        return 1;
    }

    double t0 = now_sec();
    int ok = mode_512 ? solve_streebog512_chain_n1(target, msg)
                      : solve_streebog256_n1(target, msg);
    double dt_ms = (now_sec() - t0) * 1e3;
    if (!ok) {
        fprintf(stderr, "FATAL: Streebog N=1 solve failed\n");
        free(msg);
        return 1;
    }

    if (out_path) {
        FILE *f = fopen(out_path, "wb");
        if (!f || fwrite(msg, 1, msg_len, f) != msg_len) {
            fprintf(stderr, "Failed writing %s\n", out_path);
            if (f) fclose(f);
            free(msg);
            return 1;
        }
        fclose(f);
    }

    printf("mode=%s\n", mode_512 ? "streebog-512-compress-n1" : "streebog-256-rfc6986-n1");
    printf("target=%s\n", target_hex);
    printf("msg_len=%zu\n", msg_len);
    printf("elapsed_ms=%.3f\n", dt_ms);
    if (!out_path) {
        printf("msg_hex=");
        print_hex(msg, msg_len);
        printf("\n");
    }
    free(msg);
    return 0;
}
