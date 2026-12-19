/*
 * blake512_g8_2blk_solver.c — Standalone portable C11 CPU solver for
 * 8G (1.0-round, 8G / 128G) SHA-3 finalist BLAKE-512 (2-block padded, 239 B,
 * standard IV, salt = 0, big-endian, official SHA-3 bit-length padding + counter t).
 *
 * Algebraic method (exact O(1) on both blocks, < 10 microseconds on 1 CPU thread):
 *   - Block 2 (Free CV -> Target, 239 B exact padding: M14=0, M15=1912, M13&0xFF=0x81, t=1912):
 *       The 8G (1-round) equation system with free CV[0..7] and m_13 forced to 0x...81
 *       has an empty 2-core (0 residuals). Choosing 14 free words triggers an exact
 *       72-equation acyclic elimination determining CV[0..7] and M2[0..15] in O(1).
 *   - Block 1 (Standard IV -> arbitrary 512-bit CV, 128 B, t=1024):
 *       Exact O(1) G^{-1} middle-row inversion (0 residuals) with SHA-3 constants C512
 *       and BLAKE-512 rotations (32, 25, 16, 11).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread blake512_g8_2blk_solver.c -o blake512_g8_2blk_solver
 *
 * Usage:
 *   ./blake512_g8_2blk_solver --self-test
 *   ./blake512_g8_2blk_solver --target <128-hex> [--threads 1] [--seed 1]
 */
#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const uint64_t IV512[8] = {
    0x6A09E667F3BCC908ULL, 0xBB67AE8584CAA73BULL,
    0x3C6EF372FE94F82BULL, 0xA54FF53A5F1D36F1ULL,
    0x510E527FADE682D1ULL, 0x9B05688C2B3E6C1FULL,
    0x1F83D9ABFB41BD6BULL, 0x5BE0CD19137E2179ULL
};

static const uint64_t C512[16] = {
    0x243F6A8885A308D3ULL, 0x13198A2E03707344ULL,
    0xA4093822299F31D0ULL, 0x082EFA98EC4E6C89ULL,
    0x452821E638D01377ULL, 0xBE5466CF34E90C6CULL,
    0xC0AC29B7C97C50DDULL, 0x3F84D5B5B5470917ULL,
    0x9216D5D98979FB1BULL, 0xD1310BA698DFB5ACULL,
    0x2FFD72DBD01ADFB7ULL, 0xB8E1AFED6A267E96ULL,
    0xBA7C9045F12C7F99ULL, 0x24A19947B3916CF7ULL,
    0x0801F2E2858EFC16ULL, 0x636920D871574E69ULL
};

static const uint8_t SIGMA[10][16] = {
    { 0,  1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 13, 14, 15},
    {14, 10,  4,  8,  9, 15, 13,  6,  1, 12,  0,  2, 11,  7,  5,  3},
    {11,  8, 12,  0,  5,  2, 15, 13, 10, 14,  3,  6,  7,  1,  9,  4},
    { 7,  9,  3,  1, 13, 12, 11, 14,  2,  6,  5, 10,  4,  0, 15,  8},
    { 9,  0,  5,  7,  2,  4, 10, 15, 14,  1, 11, 12,  6,  8,  3, 13},
    { 2, 12,  6, 10,  0, 11,  8,  3,  4, 13,  7,  5, 15, 14,  1,  9},
    {12,  5,  1, 15, 14, 13,  4, 10,  0,  7,  6,  3,  9,  2,  8, 11},
    {13, 11,  7, 14, 12,  1,  3,  9,  5,  0, 15,  4,  8,  6,  2, 10},
    { 6, 15, 14,  9, 11,  3,  0,  8, 12,  2, 13,  7,  1,  4, 10,  5},
    {10,  2,  8,  4,  7,  6,  1,  5, 15, 11,  9, 14,  3, 12, 13,  0}
};

static inline uint64_t rotr64(uint64_t x, unsigned n) { return (x >> n) | (x << (64u - n)); }
static inline uint64_t rotl64(uint64_t x, unsigned n) { return (x << n) | (x >> (64u - n)); }

static inline uint64_t load_be64(const uint8_t *p) {
    return ((uint64_t)p[0] << 56) | ((uint64_t)p[1] << 48) |
           ((uint64_t)p[2] << 40) | ((uint64_t)p[3] << 32) |
           ((uint64_t)p[4] << 24) | ((uint64_t)p[5] << 16) |
           ((uint64_t)p[6] << 8)  | ((uint64_t)p[7]);
}

static inline void store_be64(uint8_t *p, uint64_t v) {
    for (int i = 0; i < 8; i++) p[i] = (uint8_t)((v >> (56 - 8 * i)) & 0xFFu);
}

static inline void g512(uint64_t v[16], int a, int b, int c, int d,
                        uint64_t m0, uint64_t c1, uint64_t m1, uint64_t c0) {
    v[a] = v[a] + v[b] + (m0 ^ c1);
    v[d] = rotr64(v[d] ^ v[a], 32u);
    v[c] = v[c] + v[d];
    v[b] = rotr64(v[b] ^ v[c], 25u);
    v[a] = v[a] + v[b] + (m1 ^ c0);
    v[d] = rotr64(v[d] ^ v[a], 16u);
    v[c] = v[c] + v[d];
    v[b] = rotr64(v[b] ^ v[c], 11u);
}

static void blake512_hash_gsteps(const uint8_t *msg, size_t len, int g_steps, uint8_t out[64]) {
    static const int GROUPS[8][4] = {
        {0, 4,  8, 12}, {1, 5,  9, 13}, {2, 6, 10, 14}, {3, 7, 11, 15},
        {0, 5, 10, 15}, {1, 6, 11, 12}, {2, 7,  8, 13}, {3, 4,  9, 14}
    };
    uint8_t buf[384];
    size_t rem = len % 128;
    size_t nblk = (len / 128) + ((rem <= 111) ? 1 : 2);
    memset(buf, 0, nblk * 128);
    if (len > 0) memcpy(buf, msg, len);
    if (rem == 111) {
        buf[len] = 0x81u;
    } else {
        buf[len] = 0x80u;
        buf[nblk * 128 - 17] = 0x01u;
    }
    uint64_t bitlen = (uint64_t)len * 8ULL;
    store_be64(buf + nblk * 128 - 16, 0ULL);
    store_be64(buf + nblk * 128 - 8, bitlen);

    uint64_t h[8];
    memcpy(h, IV512, sizeof(h));
    int steps = (g_steps > 128) ? 128 : g_steps;
    for (size_t blk = 0; blk < nblk; blk++) {
        uint64_t m[16];
        for (int i = 0; i < 16; i++) m[i] = load_be64(buf + blk * 128 + (size_t)i * 8);
        size_t start_b = blk * 128;
        uint64_t t = (start_b >= len) ? 0ULL : (uint64_t)((len < (blk + 1) * 128) ? len : (blk + 1) * 128) * 8ULL;
        uint64_t v[16];
        for (int i = 0; i < 8; i++) v[i] = h[i];
        v[8]  = C512[0]; v[9]  = C512[1]; v[10] = C512[2]; v[11] = C512[3];
        v[12] = t ^ C512[4]; v[13] = t ^ C512[5]; v[14] = C512[6]; v[15] = C512[7];
        for (int g = 0; g < steps; g++) {
            const uint8_t *s = SIGMA[(g / 8) % 10];
            int gi = g % 8;
            int i0 = s[2 * gi], i1 = s[2 * gi + 1];
            g512(v, GROUPS[gi][0], GROUPS[gi][1], GROUPS[gi][2], GROUPS[gi][3],
                 m[i0], C512[i1], m[i1], C512[i0]);
        }
        for (int i = 0; i < 8; i++) h[i] ^= v[i] ^ v[i + 8];
    }
    for (int i = 0; i < 8; i++) store_be64(out + 8 * i, h[i]);
}

static inline uint64_t splitmix64(uint64_t *state) {
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static void solve_blake512_g8_2blk(const uint8_t target[64], uint64_t seed, uint8_t msg[239]) {
    uint64_t T[8];
    for (int i = 0; i < 8; i++) T[i] = load_be64(target + 8 * i);

    /* ---- Block 2 (Free CV -> Target, exact 239B padding, t = 1912) ---- */
    uint64_t st = seed ^ 0x243F6A8885A308D3ULL;
    if (st == 0) st = 1;

    const uint64_t v0_8  = C512[0], v0_9 = C512[1], v0_10 = C512[2], v0_11 = C512[3];
    const uint64_t v0_12 = 1912ULL ^ C512[4], v0_13 = 1912ULL ^ C512[5];
    const uint64_t v0_14 = C512[6], v0_15 = C512[7];
    const uint64_t m_14 = 0ULL, m_15 = 1912ULL;

    const uint64_t m_13  = (splitmix64(&st) & 0xFFFFFFFFFFFFFF00ULL) | 0x81ULL;
    const uint64_t t2_c1 = splitmix64(&st);
    const uint64_t t3_c1 = splitmix64(&st);
    const uint64_t v1_14 = splitmix64(&st);
    const uint64_t v1_6  = splitmix64(&st);
    const uint64_t t4_d1 = splitmix64(&st);
    const uint64_t t7_d1 = splitmix64(&st);
    const uint64_t t5_c1 = splitmix64(&st);
    const uint64_t m_4   = splitmix64(&st);
    const uint64_t t1_a1 = splitmix64(&st);
    const uint64_t v0_5  = splitmix64(&st);
    const uint64_t v2_15 = splitmix64(&st);
    const uint64_t m_3   = splitmix64(&st);
    const uint64_t t6_c1 = splitmix64(&st);

    uint64_t t2_d1 = t2_c1 - v0_10;
    uint64_t t2_a1 = rotl64(t2_d1, 32u) ^ v0_14;
    uint64_t t3_d1 = t3_c1 - v0_11;
    uint64_t t3_a1 = rotl64(t3_d1, 32u) ^ v0_15;
    uint64_t v1_2  = rotl64(v1_14, 16u) ^ t2_d1;
    uint64_t v1_10 = t2_c1 + v1_14;
    uint64_t t2_b1 = rotl64(v1_6, 11u) ^ v1_10;
    uint64_t v0_6  = rotl64(t2_b1, 25u) ^ t2_c1;
    uint64_t m_5   = (v1_2 - t2_a1 - t2_b1) ^ C512[4];
    uint64_t t4_c1 = v1_10 + t4_d1;
    uint64_t t7_a1 = rotl64(t7_d1, 32u) ^ v1_14;
    uint64_t t5_b1 = rotr64(v1_6 ^ t5_c1, 25u);
    uint64_t v0_2  = t2_a1 - v0_6 - (m_4 ^ C512[5]);
    uint64_t t1_d1 = rotr64(v0_13 ^ t1_a1, 32u);
    uint64_t t1_c1 = v0_9 + t1_d1;
    uint64_t t1_b1 = rotr64(v0_5 ^ t1_c1, 25u);
    uint64_t v2_0  = rotl64(v2_15, 16u) ^ t4_d1;
    uint64_t v2_10 = t4_c1 + v2_15;
    uint64_t v2_2  = T[2] ^ v0_2 ^ v2_10;
    uint64_t v1_1  = t1_a1 + t1_b1 + (m_3 ^ C512[2]);
    uint64_t v1_13 = rotr64(t1_d1 ^ v1_1, 16u);
    uint64_t v1_9  = t1_c1 + v1_13;
    uint64_t v1_5  = rotr64(t1_b1 ^ v1_9, 11u);
    uint64_t t4_b1 = rotr64(v1_5 ^ t4_c1, 25u);
    uint64_t v2_5  = rotr64(t4_b1 ^ v2_10, 11u);
    uint64_t t7_c1 = v1_9 + t7_d1;
    uint64_t v2_13 = T[5] ^ v0_5 ^ v2_5;
    uint64_t t6_d1 = rotl64(v2_13, 16u) ^ v2_2;
    uint64_t t6_a1 = rotl64(t6_d1, 32u) ^ v1_13;
    uint64_t t6_b1 = v2_2 - t6_a1 - (m_13 ^ C512[12]);

    uint64_t v1_8  = t6_c1 - t6_d1;
    uint64_t v1_7  = rotl64(t6_b1, 25u) ^ t6_c1;
    uint64_t v2_8  = t6_c1 + v2_13;
    uint64_t v2_7  = rotr64(t6_b1 ^ v2_8, 11u);
    uint64_t v0_0  = T[0] ^ v2_0 ^ v2_8;
    uint64_t v0_7  = T[7] ^ v2_7 ^ v2_15;
    uint64_t t3_b1 = rotr64(v0_7 ^ t3_c1, 25u);
    uint64_t v1_11 = rotl64(v1_7, 11u) ^ t3_b1;
    uint64_t t5_d1 = t5_c1 - v1_11;
    uint64_t m_12  = (t6_a1 - v1_2 - v1_7) ^ C512[13];
    uint64_t v1_15 = v1_11 - t3_c1;
    uint64_t t4_a1 = rotl64(t4_d1, 32u) ^ v1_15;
    uint64_t m_9   = (v2_0 - t4_a1 - t4_b1) ^ C512[8];
    uint64_t v1_3  = rotl64(v1_15, 16u) ^ t3_d1;
    uint64_t v1_4  = t7_a1 - v1_3 - (m_14 ^ C512[15]);
    uint64_t t7_b1 = rotr64(v1_4 ^ t7_c1, 25u);
    uint64_t v2_3  = t7_a1 + t7_b1 + (m_15 ^ C512[14]);
    uint64_t v2_14 = rotr64(t7_d1 ^ v2_3, 16u);
    uint64_t v2_9  = t7_c1 + v2_14;
    uint64_t v2_4  = rotr64(t7_b1 ^ v2_9, 11u);
    uint64_t v2_6  = T[6] ^ v0_6 ^ v2_14;
    uint64_t t0_b1 = rotl64(v1_4, 11u) ^ v1_8;
    uint64_t m_7   = (v1_3 - t3_a1 - t3_b1) ^ C512[6];
    uint64_t v2_11 = rotl64(v2_6, 11u) ^ t5_b1;
    uint64_t v0_3  = T[3] ^ v2_3 ^ v2_11;
    uint64_t m_6   = (t3_a1 - v0_3 - v0_7) ^ C512[7];
    uint64_t v2_12 = v2_11 - t5_c1;
    uint64_t v0_4  = T[4] ^ v2_4 ^ v2_12;
    uint64_t t0_c1 = rotl64(t0_b1, 25u) ^ v0_4;
    uint64_t v1_12 = v1_8 - t0_c1;
    uint64_t t5_a1 = rotl64(t5_d1, 32u) ^ v1_12;
    uint64_t v2_1  = rotl64(v2_12, 16u) ^ t5_d1;
    uint64_t v0_1  = T[1] ^ v2_1 ^ v2_9;
    uint64_t t0_d1 = t0_c1 - v0_8;
    uint64_t v1_0  = rotl64(v1_12, 16u) ^ t0_d1;
    uint64_t m_2   = (t1_a1 - v0_1 - v0_5) ^ C512[3];
    uint64_t m_8   = (t4_a1 - v1_0 - v1_5) ^ C512[9];
    uint64_t m_10  = (t5_a1 - v1_1 - v1_6) ^ C512[11];
    uint64_t m_11  = (v2_1 - t5_a1 - t5_b1) ^ C512[10];
    uint64_t t0_a1 = rotl64(t0_d1, 32u) ^ v0_12;
    uint64_t m_1   = (v1_0 - t0_a1 - t0_b1) ^ C512[0];
    uint64_t m_0   = (t0_a1 - v0_0 - v0_4) ^ C512[1];

    uint64_t CV[8] = { v0_0, v0_1, v0_2, v0_3, v0_4, v0_5, v0_6, v0_7 };
    uint64_t M2[16] = {
        m_0, m_1, m_2, m_3, m_4, m_5, m_6, m_7,
        m_8, m_9, m_10, m_11, m_12, m_13, m_14, m_15
    };

    /* ---- Block 1 (Standard IV -> CV, 128 B unpadded, t = 1024, exact O(1)) ---- */
    static const int DIAGS[4][4] = {
        {0, 5, 10, 15}, {1, 6, 11, 12}, {2, 7, 8, 13}, {3, 4, 9, 14}
    };
    uint64_t b0[16], D[8], b2[16], b1[16], M1[16];
    for (int i = 0; i < 8; i++) b0[i] = IV512[i];
    b0[8]  = C512[0]; b0[9]  = C512[1]; b0[10] = C512[2]; b0[11] = C512[3];
    b0[12] = 1024ULL ^ C512[4]; b0[13] = 1024ULL ^ C512[5];
    b0[14] = C512[6]; b0[15] = C512[7];
    for (int i = 0; i < 8; i++) D[i] = CV[i] ^ IV512[i];

    for (int i = 0; i < 8; i++) {
        b2[i + 8] = splitmix64(&st);
        b2[i] = D[i] ^ b2[i + 8];
    }

    uint64_t aux_a2[4], aux_b1[4], aux_d1[4], aux_b0[4];
    for (int k = 0; k < 4; k++) {
        int ia = DIAGS[k][0], ib = DIAGS[k][1], ic = DIAGS[k][2], id = DIAGS[k][3];
        uint64_t a2 = b2[ia], lb2 = b2[ib], c2 = b2[ic], d2 = b2[id];
        uint64_t lb1 = rotl64(lb2, 11u) ^ c2;
        uint64_t c1  = c2 - d2;
        uint64_t d1  = rotl64(d2, 16u) ^ a2;
        uint64_t lb0 = rotl64(lb1, 25u) ^ c1;
        uint64_t c0  = c1 - d1;
        b1[ib] = lb0; b1[ic] = c0;
        aux_a2[k] = a2; aux_b1[k] = lb1; aux_d1[k] = d1; aux_b0[k] = lb0;
    }

    for (int j = 0; j < 4; j++) {
        uint64_t a0 = b0[j], lb0 = b0[j + 4], c0 = b0[j + 8], d0 = b0[j + 12];
        uint64_t lb2 = b1[j + 4], c2 = b1[j + 8];
        uint64_t lb1 = rotl64(lb2, 11u) ^ c2;
        uint64_t c1  = rotl64(lb1, 25u) ^ lb0;
        uint64_t d1  = c1 - c0;
        uint64_t a1  = rotl64(d1, 32u) ^ d0;
        uint64_t x   = (a1 - a0 - lb0) ^ C512[2 * j + 1];
        uint64_t d2  = c2 - c1;
        uint64_t a2  = d1 ^ rotl64(d2, 16u);
        uint64_t y   = (a2 - a1 - lb1) ^ C512[2 * j];
        M1[2 * j]     = x;
        M1[2 * j + 1] = y;
        b1[j]         = a2;
        b1[j + 12]    = d2;
    }

    for (int k = 0; k < 4; k++) {
        int ia = DIAGS[k][0], id = DIAGS[k][3];
        uint64_t a1 = rotl64(aux_d1[k], 32u) ^ b1[id];
        M1[8 + 2 * k + 1] = (aux_a2[k] - a1 - aux_b1[k]) ^ C512[8 + 2 * k];
        M1[8 + 2 * k]     = (a1 - b1[ia] - aux_b0[k]) ^ C512[8 + 2 * k + 1];
    }

    uint8_t full[256];
    for (int i = 0; i < 16; i++) {
        store_be64(full + 8 * i, M1[i]);
        store_be64(full + 128 + 8 * i, M2[i]);
    }
    memcpy(msg, full, 239);
}

static int parse_hex(const char *hex, uint8_t *out, size_t nbytes) {
    if (strlen(hex) != nbytes * 2) return -1;
    for (size_t i = 0; i < nbytes; i++) {
        unsigned hi, lo;
        char c0 = hex[2 * i], c1 = hex[2 * i + 1];
        if (c0 >= '0' && c0 <= '9') hi = (unsigned)(c0 - '0');
        else if (c0 >= 'a' && c0 <= 'f') hi = (unsigned)(c0 - 'a' + 10);
        else if (c0 >= 'A' && c0 <= 'F') hi = (unsigned)(c0 - 'A' + 10);
        else return -1;
        if (c1 >= '0' && c1 <= '9') lo = (unsigned)(c1 - '0');
        else if (c1 >= 'a' && c1 <= 'f') lo = (unsigned)(c1 - 'a' + 10);
        else if (c1 >= 'A' && c1 <= 'F') lo = (unsigned)(c1 - 'A' + 10);
        else return -1;
        out[i] = (uint8_t)((hi << 4) | lo);
    }
    return 0;
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static int self_test(void) {
    uint8_t dig[64], want[64];
    blake512_hash_gsteps((const uint8_t *)"", 0, 128, dig);
    parse_hex("a8cfbbd73726062df0c6864dda65defe58ef0cc52a5625090fa17601e1eecd1b"
              "628e94f396ae402a00acc9eab77b4d4c2e852aaaa25a636d80af3fc7913ef5b8", want, 64);
    if (memcmp(dig, want, 64) != 0) {
        fprintf(stderr, "FAIL: full 16R BLAKE-512 empty vector mismatch\n");
        return 1;
    }
    const char *fox = "The quick brown fox jumps over the lazy dog";
    blake512_hash_gsteps((const uint8_t *)fox, strlen(fox), 128, dig);
    parse_hex("1f7e26f63b6ad25a0896fd978fd050a1766391d2fd0471a77afb975e5034b7ad"
              "2d9ccf8dfb47abbbe656e1b82fbc634ba42ce186e8dc5e1ce09a885d41f43451", want, 64);
    if (memcmp(dig, want, 64) != 0) {
        fprintf(stderr, "FAIL: full 16R BLAKE-512 fox vector mismatch\n");
        return 1;
    }

    uint8_t tgt[64], msg[239], d8[64], d7[64], d9[64], df[64], msgf[239];
    memset(tgt, 0, sizeof(tgt));
    double t0 = now_sec();
    solve_blake512_g8_2blk(tgt, 1ULL, msg);
    double dt = now_sec() - t0;
    blake512_hash_gsteps(msg, 239, 8, d8);
    blake512_hash_gsteps(msg, 239, 7, d7);
    blake512_hash_gsteps(msg, 239, 9, d9);
    memcpy(msgf, msg, 239);
    msgf[0] ^= 1u;
    blake512_hash_gsteps(msgf, 239, 8, df);
    if (memcmp(d8, tgt, 64) != 0 || memcmp(d7, tgt, 64) == 0 ||
        memcmp(d9, tgt, 64) == 0 || memcmp(df, tgt, 64) == 0) {
        fprintf(stderr, "FAIL: 8G BLAKE-512 2-block verification/controls failed\n");
        return 1;
    }
    printf("SELF-TEST PASS (SHA-3 BLAKE-512 16R/128G vectors + 8G 2-block 239B solved in %.6f s)\n", dt);
    return 0;
}

int main(int argc, char **argv) {
    int do_self_test = 0;
    const char *target_hex = NULL;
    uint64_t seed = 1ULL;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) do_self_test = 1;
        else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) { i++; }
        else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) seed = strtoull(argv[++i], NULL, 0);
    }
    if (do_self_test) return self_test();
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <128-hex> [--threads 1] [--seed 1]\n", argv[0]);
        return 2;
    }
    uint8_t tgt[64], msg[239], check[64];
    if (parse_hex(target_hex, tgt, 64) != 0) {
        fprintf(stderr, "Invalid 128-hex target\n");
        return 2;
    }
    double t0 = now_sec();
    solve_blake512_g8_2blk(tgt, seed, msg);
    double dt = now_sec() - t0;
    blake512_hash_gsteps(msg, 239, 8, check);
    if (memcmp(check, tgt, 64) != 0) {
        fprintf(stderr, "Internal verification error\n");
        return 1;
    }
    printf("HIT mode=padded_full_hash g_steps=8 message_bytes=239 target=%s time=%.6fs threads=1\n",
           target_hex, dt);
    printf("MESSAGE_HEX=");
    for (int i = 0; i < 239; i++) printf("%02x", msg[i]);
    printf("\n");
    return 0;
}
