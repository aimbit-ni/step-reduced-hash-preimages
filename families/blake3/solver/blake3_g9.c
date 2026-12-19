/*
 * Standalone C11 arbitrary-target preimage solver for 9G (1.125-round) BLAKE3
 * (1 full round + Round 2 Column-0 G-function: G(v, 0, 4, 8, 12, m[2], m[6])).
 *
 * Algebraic method (Exact O(1), ZERO residual checks):
 *   Because BLAKE3's MSG_PERMUTATION schedules (m[2], m[6]) into R1 Col 0 — both originating
 *   from R0 columns rather than R0 diagonals — all 8 R0 diagonal words m[8..15] remain single-use.
 *   Choosing 8 free words (v3_0, m_0, v3_4, v1_8, m_6, v2_9, v1_9, v2_7) triggers an exact
 *   acyclic 72-equation elimination determining all 16 message words m[0..15] in O(1).
 *
 * Build: cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread blake3_g9.c -o blake3_g9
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

static void blake3_hash_gsteps(const uint8_t *data, size_t len, int g_steps, uint8_t out[32]) {
    static const int GROUPS[8][4] = {
        {0, 4,  8, 12}, {1, 5,  9, 13}, {2, 6, 10, 14}, {3, 7, 11, 15},
        {0, 5, 10, 15}, {1, 6, 11, 12}, {2, 7,  8, 13}, {3, 4,  9, 14}
    };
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
    v[15] = 0x0Bu;

    for (int g = 0; g < g_steps; g++) {
        int gi = g % 8;
        G32(v, GROUPS[gi][0], GROUPS[gi][1], GROUPS[gi][2], GROUPS[gi][3],
            m[2 * gi], m[2 * gi + 1]);
        if (gi == 7) {
            uint32_t next_m[16];
            for (int i = 0; i < 16; i++) next_m[i] = m[B3_PERM[i]];
            memcpy(m, next_m, sizeof(m));
        }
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

static void solve_blake3_g9(const uint8_t target[32], uint64_t seed, uint8_t msg[64]) {
    uint32_t v0[16], D[8], m[16];
    for (int i = 0; i < 8; i++) v0[i] = IV32[i];
    for (int i = 0; i < 4; i++) v0[8 + i] = IV32[i];
    v0[12] = 0u; v0[13] = 0u; v0[14] = 64u; v0[15] = 0x0Bu;

    for (int i = 0; i < 8; i++) {
        D[i] = ((uint32_t)target[4 * i]) |
               ((uint32_t)target[4 * i + 1] << 8) |
               ((uint32_t)target[4 * i + 2] << 16) |
               ((uint32_t)target[4 * i + 3] << 24);
    }

    uint64_t st = seed ^ 0x55AA55AAAA55AA55ull;
    uint32_t v3_0 = (uint32_t)splitmix64(&st);
    uint32_t m_0  = (uint32_t)splitmix64(&st);
    uint32_t v3_4 = (uint32_t)splitmix64(&st);
    uint32_t v1_8 = (uint32_t)splitmix64(&st);
    uint32_t m_6  = (uint32_t)splitmix64(&st);
    uint32_t v2_9 = (uint32_t)splitmix64(&st);
    uint32_t v1_9 = (uint32_t)splitmix64(&st);
    uint32_t v2_7 = (uint32_t)splitmix64(&st);

    /* G0 (0,4,8,12; m0, m1) */
    uint32_t t0_a1 = v0[0] + v0[4] + m_0;
    uint32_t t0_d1 = rotr32(v0[12] ^ t0_a1, 16u);
    uint32_t t0_c1 = v0[8] + t0_d1;
    uint32_t t0_b1 = rotr32(v0[4] ^ t0_c1, 12u);
    uint32_t v1_12 = v1_8 - t0_c1;
    uint32_t v1_4  = rotr32(t0_b1 ^ v1_8, 7u);
    uint32_t v1_0  = t0_d1 ^ rotl32(v1_12, 8u);
    uint32_t m_1   = v1_0 - t0_a1 - t0_b1;

    /* G3 first half (3,7,11,15; m6, m7) */
    uint32_t t3_a1 = v0[3] + v0[7] + m_6;
    uint32_t t3_d1 = rotr32(v0[15] ^ t3_a1, 16u);
    uint32_t t3_c1 = v0[11] + t3_d1;
    uint32_t t3_b1 = rotr32(v0[7] ^ t3_c1, 12u);

    /* Finalization pairs */
    uint32_t v3_8  = v3_0 ^ D[0];
    uint32_t v2_1  = v2_9 ^ D[1];
    uint32_t v3_12 = v3_4 ^ D[4];
    uint32_t v2_15 = v2_7 ^ D[7];

    /* G8 (R1 col 0: 0,4,8,12; m2, m6) */
    uint32_t t8_d1 = rotl32(v3_12, 8u) ^ v3_0;
    uint32_t t8_c1 = v3_8 - v3_12;
    uint32_t t8_b1 = rotl32(v3_4, 7u) ^ v3_8;
    uint32_t v2_8  = t8_c1 - t8_d1;
    uint32_t v2_4  = rotl32(t8_b1, 12u) ^ t8_c1;
    uint32_t t8_a1 = v3_0 - t8_b1 - m_6;
    uint32_t v2_12 = rotl32(t8_d1, 16u) ^ t8_a1;

    /* G6 partial, G7 partial */
    uint32_t t6_b1 = rotl32(v2_7, 7u) ^ v2_8;
    uint32_t t7_b1 = rotl32(v2_4, 7u) ^ v2_9;
    uint32_t t7_c1 = rotl32(t7_b1, 12u) ^ v1_4;
    uint32_t v2_14 = v2_9 - t7_c1;
    uint32_t v2_6  = v2_14 ^ D[6];

    uint32_t t5_d1 = rotl32(v2_12, 8u) ^ v2_1;
    uint32_t t5_a1 = rotl32(t5_d1, 16u) ^ v1_12;

    uint32_t t7_d1 = t7_c1 - v1_9;
    uint32_t v2_3  = t7_d1 ^ rotl32(v2_14, 8u);
    uint32_t v2_11 = v2_3 ^ D[3];

    /* G5 (1,6,11,12; m10, m11) */
    uint32_t t5_c1 = v2_11 - v2_12;
    uint32_t t5_b1 = rotl32(v2_6, 7u) ^ v2_11;
    uint32_t v1_11 = t5_c1 - t5_d1;
    uint32_t v1_6  = rotl32(t5_b1, 12u) ^ t5_c1;
    uint32_t m_11  = v2_1 - t5_a1 - t5_b1;

    /* G3 second half */
    uint32_t v1_15 = v1_11 - t3_c1;
    uint32_t v1_7  = rotr32(t3_b1 ^ v1_11, 7u);
    uint32_t v1_3  = t3_d1 ^ rotl32(v1_15, 8u);
    uint32_t m_7   = v1_3 - t3_a1 - t3_b1;

    /* G6 continued */
    uint32_t t6_c1 = rotl32(t6_b1, 12u) ^ v1_7;
    uint32_t v2_13 = v2_8 - t6_c1;
    uint32_t v2_5  = v2_13 ^ D[5];
    uint32_t t6_d1 = t6_c1 - v1_8;
    uint32_t v2_2  = t6_d1 ^ rotl32(v2_13, 8u);
    uint32_t v2_10 = v2_2 ^ D[2];

    /* G4 middle row -> v1_5 */
    uint32_t t4_c1 = v2_10 - v2_15;
    uint32_t t4_b1 = rotl32(v2_5, 7u) ^ v2_10;
    uint32_t v1_5  = rotl32(t4_b1, 12u) ^ t4_c1;

    /* G1 (1,5,9,13; m2, m3) */
    uint32_t t1_b1 = rotl32(v1_5, 7u) ^ v1_9;
    uint32_t t1_c1 = rotl32(t1_b1, 12u) ^ v0[5];
    uint32_t v1_13 = v1_9 - t1_c1;
    uint32_t t1_d1 = t1_c1 - v0[9];
    uint32_t v1_1  = t1_d1 ^ rotl32(v1_13, 8u);
    uint32_t t1_a1 = rotl32(t1_d1, 16u) ^ v0[13];
    uint32_t m_3   = v1_1 - t1_a1 - t1_b1;
    uint32_t m_2   = t1_a1 - v0[1] - v0[5];

    /* G6, G5, G8, G4 */
    uint32_t t6_a1 = rotl32(t6_d1, 16u) ^ v1_13;
    uint32_t m_13  = v2_2 - t6_a1 - t6_b1;
    uint32_t m_10  = t5_a1 - v1_1 - v1_6;
    uint32_t v2_0  = t8_a1 - v2_4 - m_2;

    uint32_t t4_d1 = rotl32(v2_15, 8u) ^ v2_0;
    uint32_t t4_a1 = rotl32(t4_d1, 16u) ^ v1_15;
    uint32_t v1_10 = t4_c1 - t4_d1;
    uint32_t m_9   = v2_0 - t4_a1 - t4_b1;
    uint32_t m_8   = t4_a1 - v1_0 - v1_5;

    /* G2 (2,6,10,14; m4, m5) */
    uint32_t t2_b1 = rotl32(v1_6, 7u) ^ v1_10;
    uint32_t t2_c1 = rotl32(t2_b1, 12u) ^ v0[6];
    uint32_t v1_14 = v1_10 - t2_c1;
    uint32_t t2_d1 = t2_c1 - v0[10];
    uint32_t v1_2  = t2_d1 ^ rotl32(v1_14, 8u);
    uint32_t t2_a1 = rotl32(t2_d1, 16u) ^ v0[14];
    uint32_t m_5   = v1_2 - t2_a1 - t2_b1;
    uint32_t m_4   = t2_a1 - v0[2] - v0[6];

    /* Remaining diagonal words */
    uint32_t t7_a1 = rotl32(t7_d1, 16u) ^ v1_14;
    uint32_t m_15  = v2_3 - t7_a1 - t7_b1;
    uint32_t m_14  = t7_a1 - v1_3 - v1_4;
    uint32_t m_12  = t6_a1 - v1_2 - v1_7;

    m[0]  = m_0;  m[1]  = m_1;  m[2]  = m_2;  m[3]  = m_3;
    m[4]  = m_4;  m[5]  = m_5;  m[6]  = m_6;  m[7]  = m_7;
    m[8]  = m_8;  m[9]  = m_9;  m[10] = m_10; m[11] = m_11;
    m[12] = m_12; m[13] = m_13; m[14] = m_14; m[15] = m_15;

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
    blake3_hash_gsteps((const uint8_t *)"", 0, 56, digest);
    parse_hex("af1349b9f5f9a1a6a0404dea36dcc9499bcb25c9adc112b7cc9a93cae41f3262", expected, 32);
    if (memcmp(digest, expected, 32) != 0) {
        fprintf(stderr, "FAIL: full-round BLAKE3 empty vector mismatch\n");
        return 1;
    }
    blake3_hash_gsteps((const uint8_t *)"abc", 3, 56, digest);
    parse_hex("6437b3ac38465133ffb63b75273a8db548c558465d79db03fd359c6cd5bd9d85", expected, 32);
    if (memcmp(digest, expected, 32) != 0) {
        fprintf(stderr, "FAIL: full-round BLAKE3 'abc' vector mismatch\n");
        return 1;
    }

    uint8_t target[32], msg[64], check[32];
    memset(target, 0, sizeof(target));
    double t0 = now_sec();
    solve_blake3_g9(target, 1ull, msg);
    double dt = now_sec() - t0;
    blake3_hash_gsteps(msg, 64, 9, check);
    if (memcmp(check, target, 32) != 0) {
        fprintf(stderr, "FAIL: 9G BLAKE3 solve verification failed\n");
        return 1;
    }
    printf("SELF-TEST PASS (official 7-round/56G vectors + 9G/1.125R preimage solved in %.6f s)\n", dt);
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
    solve_blake3_g9(target, seed, msg);
    double dt = now_sec() - t0;

    blake3_hash_gsteps(msg, 64, 9, check);
    if (memcmp(check, target, 32) != 0) {
        fprintf(stderr, "Internal error: verification mismatch\n");
        return 1;
    }

    printf("target="); print_hex(target, 32); printf("\n");
    printf("preimage="); print_hex(msg, 64); printf("\n");
    printf("digest="); print_hex(check, 32); printf("\n");
    printf("rounds=1.125 g_steps=9 elapsed_sec=%.9f threads=1\n", dt);
    return 0;
}
