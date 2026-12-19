/*
 * Standalone C11 preimage solver for 18-step FIPS 180-4 SHA-256 (1-block padded, 55 bytes).
 *
 * Method (two-register (A, E) decoupling + Maj/Ch collapse + H(x)=sigma0(x)-x lookup table):
 *   Using canonical registers A[-3..18], E[-3..18] where:
 *     E[j] = A[j] + A[j-4] - Sigma0(A[j-1]) - Maj(A[j-1], A[j-2], A[j-3]),
 *     W[i] = A[i+1] - Sigma0(A[i]) - Maj(A[i], A[i-1], A[i-2])
 *            - E[i-3] - Sigma1(E[i]) - Ch(E[i], E[i-1], E[i-2]) - K[i].
 *
 *   1. Standard FIPS 180-4 IV fixes A[-3..0], E[-3..0]. Target T fixes A[15..18], E[15..18].
 *   2. The 4 boundary E-relations E[18..15] uniquely determine A[14..11] in O(1).
 *   3. Exact 55-byte FIPS 180-4 padding (W[15]=440, W[14]=0, W[13]&0xFF=0x80) linearly
 *      determines A[8], A[7], and A[6]&0xFF in O(1) for any outer choice of (A[10], A[9], A[6]>>8).
 *   4. Setting E[9] = 0xFFFFFFFF (solving A[5] linearly) and A[4] = A[5] collapses:
 *        - Maj(A[5], A[4], A[3]) = A[4] (eliminating A[3] from E[6]),
 *        - Ch(E[9], E[8], E[7])  = E[8] (eliminating E[7] / A[3] from W[9]),
 *      yielding exact linear relations W[9] = C9 - A[2] and W[10] = C10 - A[3].
 *   5. Message-schedule equations eq16 and eq17 then decouple into two sequential inversions
 *      of the same 32-bit map H(x) = sigma0(x) - x (mod 2^32):
 *        eq16: H(W[1]) = K16 - W[0](A[1]) + g1(A[1])  -> W[1], A[2] = W[1] + g1
 *        eq17: H(W[2]) = K17 - W[1]       + g2(A[1], A[2]) -> W[2], A[3] = W[2] + g2
 *      Using a compact 8 MB (2^21-entry) direct-mapped lookup table for H(x), solving an
 *      arbitrary 256-bit target takes ~2^22.4 inner evaluations (< 0.05 s on CPU).
 *
 * Build:
 *   cc -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread sha256_n18.c -o sha256_n18
 *
 * Usage:
 *   ./sha256_n18 --self-test
 *   ./sha256_n18 <64-hex-target> [--threads T] [--seed S]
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

static const uint32_t SHA256_IV[8] = {
    0x6a09e667u, 0xbb67ae85u, 0x3c6ef372u, 0xa54ff53au,
    0x510e527fu, 0x9b05688cu, 0x1f83d9abu, 0x5be0cd19u
};

static const uint32_t SHA256_K[64] = {
    0x428a2f98u, 0x71374491u, 0xb5c0fbcfu, 0xe9b5dba5u,
    0x3956c25bu, 0x59f111f1u, 0x923f82a4u, 0xab1c5ed5u,
    0xd807aa98u, 0x12835b01u, 0x243185beu, 0x550c7dc3u,
    0x72be5d74u, 0x80deb1feu, 0x9bdc06a7u, 0xc19bf174u,
    0xe49b69c1u, 0xefbe4786u, 0x0fc19dc6u, 0x240ca1ccu,
    0x2de92c6fu, 0x4a7484aau, 0x5cb0a9dcu, 0x76f988dau,
    0x983e5152u, 0xa831c66du, 0xb00327c8u, 0xbf597fc7u,
    0xc6e00bf3u, 0xd5a79147u, 0x06ca6351u, 0x14292967u,
    0x27b70a85u, 0x2e1b2138u, 0x4d2c6dfcu, 0x53380d13u,
    0x650a7354u, 0x766a0abbu, 0x81c2c92eu, 0x92722c85u,
    0xa2bfe8a1u, 0xa81a664bu, 0xc24b8b70u, 0xc76c51a3u,
    0xd192e819u, 0xd6990624u, 0xf40e3585u, 0x106aa070u,
    0x19a4c116u, 0x1e376c08u, 0x2748774cu, 0x34b0bcb5u,
    0x391c0cb3u, 0x4ed8aa4au, 0x5b9cca4fu, 0x682e6ff3u,
    0x748f82eeu, 0x78a5636fu, 0x84c87814u, 0x8cc70208u,
    0x90befffau, 0xa4506cebu, 0xbef9a3f7u, 0xc67178f2u
};

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}

static inline uint32_t S0(uint32_t x) {
    return rotr32(x, 2) ^ rotr32(x, 13) ^ rotr32(x, 22);
}

static inline uint32_t S1(uint32_t x) {
    return rotr32(x, 6) ^ rotr32(x, 11) ^ rotr32(x, 25);
}

static inline uint32_t s0(uint32_t x) {
    return rotr32(x, 7) ^ rotr32(x, 18) ^ (x >> 3);
}

static inline uint32_t s1(uint32_t x) {
    return rotr32(x, 17) ^ rotr32(x, 19) ^ (x >> 10);
}

static inline uint32_t ch32(uint32_t x, uint32_t y, uint32_t z) {
    return (x & y) ^ ((~x) & z);
}

static inline uint32_t maj32(uint32_t x, uint32_t y, uint32_t z) {
    return (x & y) ^ (x & z) ^ (y & z);
}

static inline uint32_t H_map(uint32_t x) {
    return s0(x) - x;
}

static double wall_seconds(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static void sha256_compress_steps(const uint32_t cv[8], const uint32_t w16[16], int steps, uint32_t out[8]) {
    uint32_t W[64];
    for (int i = 0; i < 16; i++) W[i] = w16[i];
    for (int i = 16; i < steps; i++) {
        W[i] = s1(W[i - 2]) + W[i - 7] + s0(W[i - 15]) + W[i - 16];
    }
    uint32_t a = cv[0], b = cv[1], c = cv[2], d = cv[3];
    uint32_t e = cv[4], f = cv[5], g = cv[6], h = cv[7];
    for (int i = 0; i < steps; i++) {
        uint32_t t1 = h + S1(e) + ch32(e, f, g) + SHA256_K[i] + W[i];
        uint32_t t2 = S0(a) + maj32(a, b, c);
        h = g; g = f; f = e; e = d + t1;
        d = c; c = b; b = a; a = t1 + t2;
    }
    out[0] = cv[0] + a; out[1] = cv[1] + b; out[2] = cv[2] + c; out[3] = cv[3] + d;
    out[4] = cv[4] + e; out[5] = cv[5] + f; out[6] = cv[6] + g; out[7] = cv[7] + h;
}

static void sha256_full_hash_steps(const uint8_t *msg, size_t len, int steps, uint32_t out[8]) {
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, len);
    buf[len] = 0x80u;
    size_t nblocks = (len + 9 <= 64) ? 1 : 2;
    uint64_t bitlen = (uint64_t)len * 8u;
    size_t total = nblocks * 64;
    for (int i = 0; i < 8; i++) {
        buf[total - 1 - i] = (uint8_t)(bitlen >> (8 * i));
    }
    uint32_t cv[8];
    memcpy(cv, SHA256_IV, sizeof(cv));
    for (size_t b = 0; b < nblocks; b++) {
        uint32_t w[16];
        for (int i = 0; i < 16; i++) {
            size_t off = b * 64 + (size_t)i * 4;
            w[i] = ((uint32_t)buf[off] << 24) | ((uint32_t)buf[off + 1] << 16) |
                   ((uint32_t)buf[off + 2] << 8) | (uint32_t)buf[off + 3];
        }
        uint32_t nxt[8];
        sha256_compress_steps(cv, w, steps, nxt);
        memcpy(cv, nxt, sizeof(cv));
    }
    memcpy(out, cv, sizeof(cv));
}

/* ============================================================================
 * Lookup table for H(x) = s0(x) - x (2^21 entries = 8 MB)
 * ============================================================================ */

#define H_TAB_BITS 21u
#define H_TAB_SIZE (1u << H_TAB_BITS)
#define H_TAB_MASK (H_TAB_SIZE - 1u)

static uint32_t *build_H_table(void) {
    uint32_t *tab = (uint32_t *)malloc((size_t)H_TAB_SIZE * sizeof(uint32_t));
    if (!tab) return NULL;
    memset(tab, 0, (size_t)H_TAB_SIZE * sizeof(uint32_t));
    /* Insert 2 * H_TAB_SIZE distinct inputs -> ~86.5% bucket occupancy */
    uint32_t total = H_TAB_SIZE * 2u;
    for (uint32_t i = 0; i < total; i++) {
        uint32_t x = i * 0x9E3779B1u + 0x243F6A88u;
        uint32_t y = H_map(x);
        tab[y & H_TAB_MASK] = x;
    }
    return tab;
}

/* ============================================================================
 * 18-step 1-block padded (55 B) solver
 * ============================================================================ */

typedef struct {
    uint32_t T[8];
    uint32_t A[22]; /* index k+3 holds A[k] for k in -3..18 */
    uint32_t E[22]; /* index k+3 holds E[k] for k in -3..18 */
    uint32_t K16, K17;
    uint32_t c_W0, c_E1, c_g1, c_g2;
    const uint32_t *htab;
    atomic_int *found;
    atomic_uint_fast64_t *tested;
    int tid, nthreads;
    uint32_t out_w[16];
    bool hit;
} N18Ctx;

static inline uint32_t calc_E_arr(const uint32_t A[22], int j) {
    return A[j + 3] + A[j - 1] - S0(A[j + 2]) - maj32(A[j + 2], A[j + 1], A[j]);
}

static inline uint32_t calc_W_arr(const uint32_t A[22], const uint32_t E[22], int i) {
    return A[i + 4] - S0(A[i + 3]) - maj32(A[i + 3], A[i + 2], A[i + 1])
           - E[i] - S1(E[i + 3]) - ch32(E[i + 3], E[i + 2], E[i + 1]) - SHA256_K[i];
}

static void n18_prepare(N18Ctx *ctx, const uint32_t T[8], uint32_t a10, uint32_t a9, uint32_t a6_hi24) {
    memcpy(ctx->T, T, sizeof(ctx->T));
    uint32_t *A = ctx->A;
    uint32_t *E = ctx->E;
    memset(A, 0, 22 * sizeof(uint32_t));
    memset(E, 0, 22 * sizeof(uint32_t));

    /* IV: A[0..-3], E[0..-3] */
    A[3] = SHA256_IV[0]; A[2] = SHA256_IV[1]; A[1] = SHA256_IV[2]; A[0] = SHA256_IV[3];
    E[3] = SHA256_IV[4]; E[2] = SHA256_IV[5]; E[1] = SHA256_IV[6]; E[0] = SHA256_IV[7];

    /* Target feed-forward: A[18..15], E[18..15] */
    for (int k = 0; k < 4; k++) {
        A[21 - k] = T[k] - SHA256_IV[k];
        E[21 - k] = T[4 + k] - SHA256_IV[4 + k];
    }

    /* Backward E-peel for A[14..11] */
    for (int i = 17; i >= 14; i--) {
        A[i] = E[i + 4] - A[i + 4] + S0(A[i + 3]) + maj32(A[i + 3], A[i + 2], A[i + 1]);
    }

    A[13] = a10; /* A[10] */
    A[12] = a9;  /* A[9]  */
    E[17] = calc_E_arr(A, 14);
    E[16] = calc_E_arr(A, 13);

    /* W[15] = 440 -> A[8] */
    uint32_t E12_req = A[19] - S0(A[18]) - maj32(A[18], A[17], A[16])
                       - S1(E[18]) - ch32(E[18], E[17], E[16]) - SHA256_K[15] - 440u;
    A[11] = E12_req - A[15] + S0(A[14]) + maj32(A[14], A[13], A[12]);
    E[15] = calc_E_arr(A, 12);

    /* W[14] = 0 -> A[7] */
    uint32_t E11_req = A[18] - S0(A[17]) - maj32(A[17], A[16], A[15])
                       - S1(E[17]) - ch32(E[17], E[16], E[15]) - SHA256_K[14];
    A[10] = E11_req - A[14] + S0(A[13]) + maj32(A[13], A[12], A[11]);
    E[14] = calc_E_arr(A, 11);

    /* W[13] & 0xFF == 0x80 -> A[6] & 0xFF */
    uint32_t E10_req_mod = A[17] - S0(A[16]) - maj32(A[16], A[15], A[14])
                           - S1(E[16]) - ch32(E[16], E[15], E[14]) - SHA256_K[13] - 0x80u;
    uint32_t a6_lo = (E10_req_mod - A[13] + S0(A[12]) + maj32(A[12], A[11], A[10])) & 0xFFu;
    A[9] = (a6_hi24 << 8) | a6_lo;
    E[13] = calc_E_arr(A, 10);

    /* E[9] = ~0 -> A[5], and A[4] = A[5] */
    A[8] = 0xFFFFFFFFu - A[12] + S0(A[11]) + maj32(A[11], A[10], A[9]);
    A[7] = A[8];
    E[12] = calc_E_arr(A, 9);
    E[11] = calc_E_arr(A, 8);

    uint32_t W14 = calc_W_arr(A, E, 14);
    uint32_t W15 = calc_W_arr(A, E, 15);
    uint32_t W16 = calc_W_arr(A, E, 16);
    uint32_t W17 = calc_W_arr(A, E, 17);

    uint32_t C9 = A[13] - S0(A[12]) - maj32(A[12], A[11], A[10])
                  - (A[9] - S0(A[8]) - A[7]) - S1(E[12]) - E[11] - SHA256_K[9];
    uint32_t C10 = A[14] - S0(A[13]) - maj32(A[13], A[12], A[11])
                   - (A[10] - S0(A[9]) - maj32(A[9], A[8], A[7]))
                   - S1(E[13]) - ch32(E[13], E[12], E[11]) - SHA256_K[10];

    ctx->K16 = W16 - s1(W14) - C9;
    ctx->K17 = W17 - s1(W15) - C10;

    /* Precompute step 0, 1, 2 constants */
    ctx->c_W0 = 0u - S0(A[3]) - maj32(A[3], A[2], A[1])
                - E[0] - S1(E[3]) - ch32(E[3], E[2], E[1]) - SHA256_K[0];
    ctx->c_E1 = A[0] - S0(A[3]) - maj32(A[3], A[2], A[1]);
    ctx->c_g1 = E[1] + SHA256_K[1];
    ctx->c_g2 = E[2] + SHA256_K[2];
}

static void *n18_worker(void *arg) {
    N18Ctx *ctx = (N18Ctx *)arg;
    const uint32_t *htab = ctx->htab;
    const uint32_t A0 = ctx->A[3], Am1 = ctx->A[2], Am2 = ctx->A[1];
    const uint32_t E0 = ctx->E[3], Em1 = ctx->E[2];
    const uint32_t K16 = ctx->K16, K17 = ctx->K17;
    const uint32_t c_W0 = ctx->c_W0, c_E1 = ctx->c_E1;
    const uint32_t c_g1 = ctx->c_g1, c_g2 = ctx->c_g2;

    uint64_t total = 1ULL << 32;
    uint64_t chunk = (total + (uint64_t)ctx->nthreads - 1u) / (uint64_t)ctx->nthreads;
    uint64_t lo = (uint64_t)ctx->tid * chunk;
    uint64_t hi = lo + chunk;
    if (hi > total) hi = total;

    uint64_t local_cnt = 0;
    for (uint64_t iter = lo; iter < hi; iter++) {
        if ((local_cnt & 0x3FFFu) == 0u && atomic_load_explicit(ctx->found, memory_order_relaxed)) {
            break;
        }
        uint32_t a1 = (uint32_t)iter;
        uint32_t w0 = a1 + c_W0;
        uint32_t e1 = a1 + c_E1;
        uint32_t s0_a1_maj = S0(a1) + maj32(a1, A0, Am1);
        uint32_t g1 = s0_a1_maj + S1(e1) + ch32(e1, E0, Em1) + c_g1;
        uint32_t y1 = K16 - w0 + g1;
        local_cnt++;

        uint32_t w1 = htab[y1 & H_TAB_MASK];
        if (H_map(w1) == y1) {
            uint32_t a2 = w1 + g1;
            uint32_t e2 = a2 + Am2 - s0_a1_maj;
            uint32_t g2 = S0(a2) + maj32(a2, a1, A0) + S1(e2) + ch32(e2, e1, E0) + c_g2;
            uint32_t y2 = K17 - w1 + g2;
            uint32_t w2 = htab[y2 & H_TAB_MASK];
            if (H_map(w2) == y2) {
                uint32_t a3 = w2 + g2;
                uint32_t A[22], E[22];
                memcpy(A, ctx->A, sizeof(A));
                memcpy(E, ctx->E, sizeof(E));
                A[4] = a1; A[5] = a2; A[6] = a3;
                for (int j = 1; j <= 7; j++) E[j + 3] = calc_E_arr(A, j);
                uint32_t w[16];
                for (int i = 0; i < 16; i++) w[i] = calc_W_arr(A, E, i);
                uint32_t chk[8];
                sha256_compress_steps(SHA256_IV, w, 18, chk);
                if ((w[13] & 0xFFu) == 0x80u && w[14] == 0u && w[15] == 440u &&
                    memcmp(chk, ctx->T, sizeof(chk)) == 0) {
                    int expected = 0;
                    if (atomic_compare_exchange_strong(ctx->found, &expected, 1)) {
                        memcpy(ctx->out_w, w, sizeof(w));
                        ctx->hit = true;
                    }
                    break;
                }
            }
        }
    }
    atomic_fetch_add_explicit(ctx->tested, local_cnt, memory_order_relaxed);
    return NULL;
}

static bool solve_n18(const uint32_t T[8], const uint32_t *htab, int nthreads, uint64_t *rng,
                      uint32_t out_w[16], uint64_t *out_tested) {
    uint64_t total_tested = 0;
    for (int round = 0; round < 32; round++) {
        uint32_t a10 = (uint32_t)splitmix64(rng);
        uint32_t a9  = (uint32_t)splitmix64(rng);
        uint32_t a6h = (uint32_t)(splitmix64(rng) & 0xFFFFFFu);

        N18Ctx base;
        memset(&base, 0, sizeof(base));
        n18_prepare(&base, T, a10, a9, a6h);
        base.htab = htab;

        atomic_int found = 0;
        atomic_uint_fast64_t tested = 0;
        N18Ctx *ctxs = (N18Ctx *)calloc((size_t)nthreads, sizeof(N18Ctx));
        pthread_t *th = (pthread_t *)calloc((size_t)nthreads, sizeof(pthread_t));
        for (int t = 0; t < nthreads; t++) {
            ctxs[t] = base;
            ctxs[t].found = &found;
            ctxs[t].tested = &tested;
            ctxs[t].tid = t;
            ctxs[t].nthreads = nthreads;
            pthread_create(&th[t], NULL, n18_worker, &ctxs[t]);
        }
        bool ok = false;
        for (int t = 0; t < nthreads; t++) {
            pthread_join(th[t], NULL);
            if (ctxs[t].hit) {
                memcpy(out_w, ctxs[t].out_w, 16 * sizeof(uint32_t));
                ok = true;
            }
        }
        total_tested += atomic_load(&tested);
        free(ctxs);
        free(th);
        if (ok) {
            *out_tested = total_tested;
            return true;
        }
    }
    *out_tested = total_tested;
    return false;
}

static bool parse_hex_target(const char *hex, uint32_t T[8]) {
    if (strlen(hex) != 64) return false;
    for (int i = 0; i < 8; i++) {
        uint32_t v = 0;
        for (int j = 0; j < 8; j++) {
            char c = hex[i * 8 + j];
            uint32_t d;
            if (c >= '0' && c <= '9') d = (uint32_t)(c - '0');
            else if (c >= 'a' && c <= 'f') d = (uint32_t)(c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') d = (uint32_t)(c - 'A' + 10);
            else return false;
            v = (v << 4) | d;
        }
        T[i] = v;
    }
    return true;
}

static bool self_test(void) {
    /* 1. Full 64-step FIPS 180-4 SHA-256("abc") */
    uint32_t d[8];
    sha256_full_hash_steps((const uint8_t *)"abc", 3, 64, d);
    const uint32_t exp[8] = {
        0xba7816bfu, 0x8f01cfeau, 0x414140deu, 0x5dae2223u,
        0xb00361a3u, 0x96177a9cu, 0xb410ff61u, 0xf20015adu
    };
    if (memcmp(d, exp, sizeof(d)) != 0) {
        fprintf(stderr, "SELF-TEST FAIL: SHA-256(abc) mismatch\n");
        return false;
    }
    /* 2. Verify 18-step algebra & solve zero target */
    uint32_t *htab = build_H_table();
    if (!htab) return false;
    uint32_t zero_T[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    uint64_t rng = 0x181818181818ULL;
    uint32_t w[16];
    uint64_t tested = 0;
    if (!solve_n18(zero_T, htab, 1, &rng, w, &tested)) {
        fprintf(stderr, "SELF-TEST FAIL: zero target not solved\n");
        free(htab);
        return false;
    }
    uint8_t msg[55];
    for (int i = 0; i < 13; i++) {
        msg[i * 4 + 0] = (uint8_t)(w[i] >> 24);
        msg[i * 4 + 1] = (uint8_t)(w[i] >> 16);
        msg[i * 4 + 2] = (uint8_t)(w[i] >> 8);
        msg[i * 4 + 3] = (uint8_t)(w[i]);
    }
    msg[52] = (uint8_t)(w[13] >> 24);
    msg[53] = (uint8_t)(w[13] >> 16);
    msg[54] = (uint8_t)(w[13] >> 8);
    uint32_t chk[8];
    sha256_full_hash_steps(msg, 55, 18, chk);
    free(htab);
    if (memcmp(chk, zero_T, sizeof(chk)) != 0) {
        fprintf(stderr, "SELF-TEST FAIL: 18-step verification mismatch\n");
        return false;
    }
    printf("SELF-TEST PASS: FIPS 180-4 SHA-256(abc), 18-step 55B padded zero preimage (%" PRIu64 " trials)\n", tested);
    return true;
}

int main(int argc, char **argv) {
    if (argc >= 2 && strcmp(argv[1], "--self-test") == 0) {
        return self_test() ? 0 : 1;
    }
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <64-hex-target> [--threads T] [--seed S]\n", argv[0]);
        fprintf(stderr, "       %s --self-test\n", argv[0]);
        return 2;
    }
    uint32_t T[8];
    if (!parse_hex_target(argv[1], T)) {
        fprintf(stderr, "Invalid 64-hex target: %s\n", argv[1]);
        return 2;
    }
    int nthreads = 3;
    uint64_t seed = 0x2026121800000018ULL;
    for (int i = 2; i < argc; i++) {
        if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 0);
        }
    }
    if (nthreads < 1) nthreads = 1;

    double t0 = wall_seconds();
    uint32_t *htab = build_H_table();
    if (!htab) {
        fprintf(stderr, "Allocation failed\n");
        return 1;
    }
    double t1 = wall_seconds();

    uint64_t rng = seed;
    uint32_t w[16];
    uint64_t tested = 0;
    if (!solve_n18(T, htab, nthreads, &rng, w, &tested)) {
        fprintf(stderr, "Failed after 32 rounds\n");
        free(htab);
        return 1;
    }
    double t2 = wall_seconds();
    free(htab);

    uint8_t msg[55];
    for (int i = 0; i < 13; i++) {
        msg[i * 4 + 0] = (uint8_t)(w[i] >> 24);
        msg[i * 4 + 1] = (uint8_t)(w[i] >> 16);
        msg[i * 4 + 2] = (uint8_t)(w[i] >> 8);
        msg[i * 4 + 3] = (uint8_t)(w[i]);
    }
    msg[52] = (uint8_t)(w[13] >> 24);
    msg[53] = (uint8_t)(w[13] >> 16);
    msg[54] = (uint8_t)(w[13] >> 8);

    uint32_t full_out[8];
    sha256_full_hash_steps(msg, 55, 18, full_out);
    if (memcmp(full_out, T, sizeof(full_out)) != 0) {
        fprintf(stderr, "INTERNAL VERIFY ERROR!\n");
        return 1;
    }

    printf("TARGET=");
    for (int i = 0; i < 8; i++) printf("%08x", T[i]);
    printf("\nMSG55=");
    for (int i = 0; i < 55; i++) printf("%02x", msg[i]);
    printf("\nTIME_S=%.4f (table=%.4fs solve=%.4fs tested=%" PRIu64 ")\n",
           t2 - t0, t1 - t0, t2 - t1, tested);
    return 0;
}
