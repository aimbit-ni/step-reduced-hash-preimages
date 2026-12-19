/*
 * Standalone C11 arbitrary-target preimage solver for 1-round (8G) BLAKE3 (single-chunk, 64B block, flags=0x0B).
 *
 * Algebraic method (Exact O(1) inversion via G^{-1} middle-row invariance):
 *   1. Choose v2[8..15] freely and set v2[0..7] = T[0..7] ^ v2[8..15] (no CV feedforward in 32B BLAKE3 output).
 *   2. Invert R0 diagonal step middle rows (v1[4..11]) directly from v2[0..15] with ZERO message words.
 *   3. Solve each R0 column G-function in O(1) from fixed v0 and target (v1[j+4], v1[j+8]).
 *   4. Invert R0 diagonal outer rows -> (m[8+2k], m[9+2k]) in O(1).
 *
 * Build: cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread blake3_n1.c -o blake3_n1
 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const uint32_t IV32[8] = {
    0x6A09E667u, 0xBB67AE85u, 0x3C6EF372u, 0xA54FF53Au,
    0x510E527Fu, 0x9B05688Cu, 0x1F83D9ABu, 0x5BE0CD19u
};

static const uint8_t B3_PERM[16] = {
    2, 6, 3, 10, 7, 0, 4, 13, 1, 11, 12, 5, 9, 14, 15, 8
};

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}

static inline uint32_t rotl32(uint32_t x, unsigned n) {
    return (x << n) | (x >> (32u - n));
}

static inline void G32(uint32_t *v, int a, int b, int c, int d, uint32_t x, uint32_t y) {
    v[a] = v[a] + v[b] + x;
    v[d] = rotr32(v[d] ^ v[a], 16u);
    v[c] = v[c] + v[d];
    v[b] = rotr32(v[b] ^ v[c], 12u);
    v[a] = v[a] + v[b] + y;
    v[d] = rotr32(v[d] ^ v[a], 8u);
    v[c] = v[c] + v[d];
    v[b] = rotr32(v[b] ^ v[c], 7u);
}

static void blake3_hash_single_block(const uint8_t *data, size_t len, int rounds, uint8_t out[32]) {
    uint8_t buf[64];
    memset(buf, 0, sizeof(buf));
    if (len > 0) memcpy(buf, data, len);

    uint32_t m[16];
    for (int i = 0; i < 16; i++) {
        m[i] = ((uint32_t)buf[4 * i]) |
               ((uint32_t)buf[4 * i + 1] << 8) |
               ((uint32_t)buf[4 * i + 2] << 16) |
               ((uint32_t)buf[4 * i + 3] << 24);
    }

    uint32_t v[16];
    for (int i = 0; i < 8; i++) v[i] = IV32[i];
    for (int i = 0; i < 4; i++) v[8 + i] = IV32[i];
    v[12] = 0u;
    v[13] = 0u;
    v[14] = (uint32_t)len;
    v[15] = 0x0Bu; /* CHUNK_START | CHUNK_END | ROOT */

    for (int r = 0; r < rounds; r++) {
        G32(v, 0, 4,  8, 12, m[0],  m[1]);
        G32(v, 1, 5,  9, 13, m[2],  m[3]);
        G32(v, 2, 6, 10, 14, m[4],  m[5]);
        G32(v, 3, 7, 11, 15, m[6],  m[7]);
        G32(v, 0, 5, 10, 15, m[8],  m[9]);
        G32(v, 1, 6, 11, 12, m[10], m[11]);
        G32(v, 2, 7,  8, 13, m[12], m[13]);
        G32(v, 3, 4,  9, 14, m[14], m[15]);
        uint32_t next_m[16];
        for (int i = 0; i < 16; i++) next_m[i] = m[B3_PERM[i]];
        memcpy(m, next_m, sizeof(m));
    }

    for (int i = 0; i < 8; i++) {
        uint32_t w = v[i] ^ v[i + 8];
        out[4 * i]     = (uint8_t)(w & 0xFFu);
        out[4 * i + 1] = (uint8_t)((w >> 8) & 0xFFu);
        out[4 * i + 2] = (uint8_t)((w >> 16) & 0xFFu);
        out[4 * i + 3] = (uint8_t)((w >> 24) & 0xFFu);
    }
}

static uint64_t splitmix64(uint64_t *state) {
    uint64_t z = (*state += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

static void solve_blake3_n1(const uint8_t target[32], uint64_t seed, uint8_t msg[64]) {
    static const int DIAGS[4][4] = {
        {0, 5, 10, 15}, {1, 6, 11, 12}, {2, 7, 8, 13}, {3, 4, 9, 14}
    };
    uint32_t v0[16], D[8], v2[16], v1[16], m[16];
    for (int i = 0; i < 8; i++) v0[i] = IV32[i];
    for (int i = 0; i < 4; i++) v0[8 + i] = IV32[i];
    v0[12] = 0u; v0[13] = 0u; v0[14] = 64u; v0[15] = 0x0Bu;

    for (int i = 0; i < 8; i++) {
        D[i] = ((uint32_t)target[4 * i]) |
               ((uint32_t)target[4 * i + 1] << 8) |
               ((uint32_t)target[4 * i + 2] << 16) |
               ((uint32_t)target[4 * i + 3] << 24);
    }

    uint64_t st = seed ^ 0x3C3C3C3CC3C3C3C3ull;
    for (int i = 0; i < 8; i++) {
        v2[i + 8] = (uint32_t)splitmix64(&st);
        v2[i] = D[i] ^ v2[i + 8];
    }

    uint32_t aux_a2[4], aux_b1[4], aux_d1[4], aux_b0[4];
    for (int k = 0; k < 4; k++) {
        int ia = DIAGS[k][0], ib = DIAGS[k][1], ic = DIAGS[k][2], id = DIAGS[k][3];
        uint32_t a2 = v2[ia], b2 = v2[ib], c2 = v2[ic], d2 = v2[id];
        uint32_t b1 = rotl32(b2, 7u) ^ c2;
        uint32_t c1 = c2 - d2;
        uint32_t d1 = rotl32(d2, 8u) ^ a2;
        uint32_t b0 = rotl32(b1, 12u) ^ c1;
        uint32_t c0 = c1 - d1;
        v1[ib] = b0;
        v1[ic] = c0;
        aux_a2[k] = a2; aux_b1[k] = b1; aux_d1[k] = d1; aux_b0[k] = b0;
    }

    for (int j = 0; j < 4; j++) {
        uint32_t a0 = v0[j], b0 = v0[j + 4], c0 = v0[j + 8], d0 = v0[j + 12];
        uint32_t b2 = v1[j + 4], c2 = v1[j + 8];
        uint32_t b1 = rotl32(b2, 7u) ^ c2;
        uint32_t c1 = rotl32(b1, 12u) ^ b0;
        uint32_t d1 = c1 - c0;
        uint32_t a1 = rotl32(d1, 16u) ^ d0;
        uint32_t x  = a1 - a0 - b0;
        uint32_t d2 = c2 - c1;
        uint32_t a2 = d1 ^ rotl32(d2, 8u);
        uint32_t y  = a2 - a1 - b1;
        m[2 * j]     = x;
        m[2 * j + 1] = y;
        v1[j]        = a2;
        v1[j + 12]   = d2;
    }

    for (int k = 0; k < 4; k++) {
        int ia = DIAGS[k][0], id = DIAGS[k][3];
        uint32_t a1 = rotl32(aux_d1[k], 16u) ^ v1[id];
        m[8 + 2 * k + 1] = aux_a2[k] - a1 - aux_b1[k];
        m[8 + 2 * k]     = a1 - v1[ia] - aux_b0[k];
    }

    for (int i = 0; i < 16; i++) {
        msg[4 * i]     = (uint8_t)(m[i] & 0xFFu);
        msg[4 * i + 1] = (uint8_t)((m[i] >> 8) & 0xFFu);
        msg[4 * i + 2] = (uint8_t)((m[i] >> 16) & 0xFFu);
        msg[4 * i + 3] = (uint8_t)((m[i] >> 24) & 0xFFu);
    }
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
    uint8_t digest[32], expected[32];
    blake3_hash_single_block((const uint8_t *)"", 0, 7, digest);
    parse_hex("af1349b9f5f9a1a6a0404dea36dcc9499bcb25c9adc112b7cc9a93cae41f3262", expected, 32);
    if (memcmp(digest, expected, 32) != 0) {
        fprintf(stderr, "FAIL: full-round BLAKE3 empty vector mismatch\n");
        return 1;
    }
    uint8_t zero1[1] = {0};
    blake3_hash_single_block(zero1, 1, 7, digest);
    parse_hex("2d3adedff11b61f14c886e35afa036736dcd87a74d27b5c1510225d0f592e213", expected, 32);
    if (memcmp(digest, expected, 32) != 0) {
        fprintf(stderr, "FAIL: full-round BLAKE3 1-byte zero vector mismatch\n");
        return 1;
    }
    blake3_hash_single_block((const uint8_t *)"abc", 3, 7, digest);
    parse_hex("6437b3ac38465133ffb63b75273a8db548c558465d79db03fd359c6cd5bd9d85", expected, 32);
    if (memcmp(digest, expected, 32) != 0) {
        fprintf(stderr, "FAIL: full-round BLAKE3 'abc' vector mismatch\n");
        return 1;
    }

    uint8_t target[32], msg[64], check[32];
    memset(target, 0, sizeof(target));
    double t0 = now_sec();
    solve_blake3_n1(target, 1ull, msg);
    double dt = now_sec() - t0;
    blake3_hash_single_block(msg, 64, 1, check);
    if (memcmp(check, target, 32) != 0) {
        fprintf(stderr, "FAIL: 1-round BLAKE3 solve verification failed\n");
        return 1;
    }
    printf("SELF-TEST PASS (official 7-round vectors + 1-round preimage solved in %.6f s)\n", dt);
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
            fprintf(stderr, "Usage: %s [--self-test] [--target <64-hex>] [--threads <n>] [--seed <n>]\n", argv[0]);
            return 1;
        }
    }

    if (do_self_test) return self_test();
    if (!target_hex) {
        fprintf(stderr, "Missing --target <64-hex> or --self-test\n");
        return 1;
    }

    uint8_t target[32], msg[64], check[32];
    if (parse_hex(target_hex, target, 32) != 0) {
        fprintf(stderr, "Invalid 32-byte hex target\n");
        return 1;
    }

    double t0 = now_sec();
    solve_blake3_n1(target, seed, msg);
    double dt = now_sec() - t0;

    blake3_hash_single_block(msg, 64, 1, check);
    if (memcmp(check, target, 32) != 0) {
        fprintf(stderr, "Internal error: verification mismatch\n");
        return 1;
    }

    printf("target="); print_hex(target, 32); printf("\n");
    printf("preimage="); print_hex(msg, 64); printf("\n");
    printf("digest="); print_hex(check, 32); printf("\n");
    printf("rounds=1 g_steps=8 elapsed_sec=%.9f threads=1\n", dt);
    return 0;
}
