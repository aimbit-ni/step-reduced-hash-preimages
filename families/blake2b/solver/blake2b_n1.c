/*
 * Standalone C11 arbitrary-target preimage solver for 1-round (8G) RFC 7693 BLAKE2b-512.
 *
 * Algebraic method (Exact O(1) inversion via G^{-1} middle-row invariance):
 *   1. Choose v2[8..15] freely and set v2[0..7] = D[0..7] ^ v2[8..15], where D[i] = T[i] ^ h0[i].
 *   2. Invert R0 diagonal step middle rows (v1[4..11]) directly from v2[0..15] with ZERO message words.
 *   3. Solve each R0 column G-function in O(1) from fixed v0 and target (v1[j+4], v1[j+8]).
 *   4. Invert R0 diagonal outer rows -> (m[8+2k], m[9+2k]) in O(1).
 *
 * Build: cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread blake2b_n1.c -o blake2b_n1
 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const uint64_t IV64[8] = {
    0x6A09E667F3BCC908ull, 0xBB67AE8584CAA73Bull,
    0x3C6EF372FE94F82Bull, 0xA54FF53A5F1D36F1ull,
    0x510E527FADE682D1ull, 0x9B05688C2B3E6C1Full,
    0x1F83D9ABFB41BD6Bull, 0x5BE0CD19137E2179ull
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

static inline uint64_t rotr64(uint64_t x, unsigned n) {
    return (x >> n) | (x << (64u - n));
}

static inline uint64_t rotl64(uint64_t x, unsigned n) {
    return (x << n) | (x >> (64u - n));
}

static inline void G64(uint64_t *v, int a, int b, int c, int d, uint64_t x, uint64_t y) {
    v[a] = v[a] + v[b] + x;
    v[d] = rotr64(v[d] ^ v[a], 32u);
    v[c] = v[c] + v[d];
    v[b] = rotr64(v[b] ^ v[c], 24u);
    v[a] = v[a] + v[b] + y;
    v[d] = rotr64(v[d] ^ v[a], 16u);
    v[c] = v[c] + v[d];
    v[b] = rotr64(v[b] ^ v[c], 63u);
}

static uint64_t load_le64(const uint8_t *p) {
    uint64_t r = 0;
    for (int i = 0; i < 8; i++) r |= ((uint64_t)p[i]) << (8 * i);
    return r;
}

static void store_le64(uint8_t *p, uint64_t v) {
    for (int i = 0; i < 8; i++) p[i] = (uint8_t)((v >> (8 * i)) & 0xFFu);
}

static void blake2b_hash_rounds(const uint8_t *data, size_t len, int rounds, uint8_t out[64]) {
    uint64_t h[8];
    for (int i = 0; i < 8; i++) h[i] = IV64[i];
    h[0] ^= 0x01010040ull;

    size_t nblocks = (len == 0) ? 1 : ((len + 127) / 128);
    for (size_t blk = 0; blk < nblocks; blk++) {
        uint8_t buf[128];
        memset(buf, 0, sizeof(buf));
        size_t off = blk * 128;
        size_t take = (len > off) ? ((len - off > 128) ? 128 : (len - off)) : 0;
        if (take > 0) memcpy(buf, data + off, take);
        uint64_t t_lo = (uint64_t)(off + take);

        uint64_t m[16];
        for (int i = 0; i < 16; i++) m[i] = load_le64(buf + 8 * i);

        uint64_t v[16];
        for (int i = 0; i < 8; i++) {
            v[i] = h[i];
            v[i + 8] = IV64[i];
        }
        v[12] ^= t_lo;
        if (blk + 1 == nblocks) v[14] ^= 0xFFFFFFFFFFFFFFFFull;

        for (int r = 0; r < rounds; r++) {
            const uint8_t *s = SIGMA[r % 10];
            G64(v, 0, 4,  8, 12, m[s[0]],  m[s[1]]);
            G64(v, 1, 5,  9, 13, m[s[2]],  m[s[3]]);
            G64(v, 2, 6, 10, 14, m[s[4]],  m[s[5]]);
            G64(v, 3, 7, 11, 15, m[s[6]],  m[s[7]]);
            G64(v, 0, 5, 10, 15, m[s[8]],  m[s[9]]);
            G64(v, 1, 6, 11, 12, m[s[10]], m[s[11]]);
            G64(v, 2, 7,  8, 13, m[s[12]], m[s[13]]);
            G64(v, 3, 4,  9, 14, m[s[14]], m[s[15]]);
        }
        for (int i = 0; i < 8; i++) h[i] ^= v[i] ^ v[i + 8];
    }

    for (int i = 0; i < 8; i++) store_le64(out + 8 * i, h[i]);
}

static uint64_t splitmix64(uint64_t *state) {
    uint64_t z = (*state += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

static void solve_blake2b_n1(const uint8_t target[64], uint64_t seed, uint8_t msg[128]) {
    static const int DIAGS[4][4] = {
        {0, 5, 10, 15}, {1, 6, 11, 12}, {2, 7, 8, 13}, {3, 4, 9, 14}
    };
    uint64_t h0[8], v0[16], D[8], v2[16], v1[16], m[16];
    for (int i = 0; i < 8; i++) h0[i] = IV64[i];
    h0[0] ^= 0x01010040ull;
    for (int i = 0; i < 8; i++) {
        v0[i] = h0[i];
        v0[i + 8] = IV64[i];
    }
    v0[12] ^= 128ull;
    v0[14] ^= 0xFFFFFFFFFFFFFFFFull;

    for (int i = 0; i < 8; i++) D[i] = load_le64(target + 8 * i) ^ h0[i];

    uint64_t st = seed ^ 0x9696969669696969ull;
    for (int i = 0; i < 8; i++) {
        v2[i + 8] = splitmix64(&st);
        v2[i] = D[i] ^ v2[i + 8];
    }

    uint64_t aux_a2[4], aux_b1[4], aux_d1[4], aux_b0[4];
    for (int k = 0; k < 4; k++) {
        int ia = DIAGS[k][0], ib = DIAGS[k][1], ic = DIAGS[k][2], id = DIAGS[k][3];
        uint64_t a2 = v2[ia], b2 = v2[ib], c2 = v2[ic], d2 = v2[id];
        uint64_t b1 = rotl64(b2, 63u) ^ c2;
        uint64_t c1 = c2 - d2;
        uint64_t d1 = rotl64(d2, 16u) ^ a2;
        uint64_t b0 = rotl64(b1, 24u) ^ c1;
        uint64_t c0 = c1 - d1;
        v1[ib] = b0;
        v1[ic] = c0;
        aux_a2[k] = a2; aux_b1[k] = b1; aux_d1[k] = d1; aux_b0[k] = b0;
    }

    for (int j = 0; j < 4; j++) {
        uint64_t a0 = v0[j], b0 = v0[j + 4], c0 = v0[j + 8], d0 = v0[j + 12];
        uint64_t b2 = v1[j + 4], c2 = v1[j + 8];
        uint64_t b1 = rotl64(b2, 63u) ^ c2;
        uint64_t c1 = rotl64(b1, 24u) ^ b0;
        uint64_t d1 = c1 - c0;
        uint64_t a1 = rotl64(d1, 32u) ^ d0;
        uint64_t x  = a1 - a0 - b0;
        uint64_t d2 = c2 - c1;
        uint64_t a2 = d1 ^ rotl64(d2, 16u);
        uint64_t y  = a2 - a1 - b1;
        m[2 * j]     = x;
        m[2 * j + 1] = y;
        v1[j]        = a2;
        v1[j + 12]   = d2;
    }

    for (int k = 0; k < 4; k++) {
        int ia = DIAGS[k][0], id = DIAGS[k][3];
        uint64_t a1 = rotl64(aux_d1[k], 32u) ^ v1[id];
        m[8 + 2 * k + 1] = aux_a2[k] - a1 - aux_b1[k];
        m[8 + 2 * k]     = a1 - v1[ia] - aux_b0[k];
    }

    for (int i = 0; i < 16; i++) store_le64(msg + 8 * i, m[i]);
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

static void print_hex(const uint8_t *buf, size_t nbytes) {
    for (size_t i = 0; i < nbytes; i++) printf("%02x", buf[i]);
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static int self_test(void) {
    uint8_t digest[64], expected[64];
    blake2b_hash_rounds((const uint8_t *)"", 0, 12, digest);
    parse_hex("786a02f742015903c6c6fd852552d272912f4740e15847618a86e217f71f5419"
              "d25e1031afee585313896444934eb04b903a685b1448b755d56f701afe9be2ce", expected, 64);
    if (memcmp(digest, expected, 64) != 0) {
        fprintf(stderr, "FAIL: full-round BLAKE2b empty vector mismatch\n");
        return 1;
    }
    blake2b_hash_rounds((const uint8_t *)"abc", 3, 12, digest);
    parse_hex("ba80a53f981c4d0d6a2797b69f12f6e94c212f14685ac4b74b12bb6fdbffa2d1"
              "7d87c5392aab792dc252d5de4533cc9518d38aa8dbf1925ab92386edd4009923", expected, 64);
    if (memcmp(digest, expected, 64) != 0) {
        fprintf(stderr, "FAIL: full-round BLAKE2b 'abc' vector mismatch\n");
        return 1;
    }

    uint8_t target[64], msg[128], check[64];
    memset(target, 0, sizeof(target));
    double t0 = now_sec();
    solve_blake2b_n1(target, 1ull, msg);
    double dt = now_sec() - t0;
    blake2b_hash_rounds(msg, 128, 1, check);
    if (memcmp(check, target, 64) != 0) {
        fprintf(stderr, "FAIL: 1-round BLAKE2b solve verification failed\n");
        return 1;
    }
    printf("SELF-TEST PASS (official 12-round vectors + 1-round preimage solved in %.6f s)\n", dt);
    return 0;
}

int main(int argc, char **argv) {
    const char *target_hex = NULL;
    uint64_t seed = 1ull;
    int do_self_test = 0;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) {
            do_self_test = 1;
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            i++;
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 0);
        } else {
            fprintf(stderr, "Usage: %s [--self-test] [--target <128-hex>] [--threads <n>] [--seed <n>]\n", argv[0]);
            return 1;
        }
    }

    if (do_self_test) return self_test();
    if (!target_hex) {
        fprintf(stderr, "Missing --target <128-hex> or --self-test\n");
        return 1;
    }

    uint8_t target[64], msg[128], check[64];
    if (parse_hex(target_hex, target, 64) != 0) {
        fprintf(stderr, "Invalid 64-byte hex target\n");
        return 1;
    }

    double t0 = now_sec();
    solve_blake2b_n1(target, seed, msg);
    double dt = now_sec() - t0;

    blake2b_hash_rounds(msg, 128, 1, check);
    if (memcmp(check, target, 64) != 0) {
        fprintf(stderr, "Internal error: verification mismatch\n");
        return 1;
    }

    printf("target="); print_hex(target, 64); printf("\n");
    printf("preimage="); print_hex(msg, 128); printf("\n");
    printf("digest="); print_hex(check, 64); printf("\n");
    printf("rounds=1 g_steps=8 elapsed_sec=%.9f threads=1\n", dt);
    return 0;
}
