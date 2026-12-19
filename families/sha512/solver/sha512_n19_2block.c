/*
 * Standalone C11 preimage solver for 19-step FIPS 180-4 SHA-512 (2-block padded, 239 bytes).
 *
 * Algebraic method:
 *   Two-register (A, E) decoupling + exact Maj/Ch collapses (A[5]=A[6]=0, E[9]=E[10]=~0)
 *   + exact bitwise cancellation (A[4] & ~A[3]) == 0 (prob (3/4)^64 = 2^-26.56, zero carries)
 *   + exact zero-RAM 64-bit bit-recurrence inversion of H64(x) = sigma0(x) - x (mod 2^64)
 *   with bit-sliced LSB-to-MSB early-abort pruning on eq18.
 *
 *   Block 2 (FreeCV -> Target, exact 239-byte FIPS 180-4 padding: W[13]&0xFF=0x80, W[14]=0, W[15]=1912)
 *   recovers an intermediate 512-bit chaining value CV1, and Block 1 (SHA512_IV -> CV1, unpadded 128 B)
 *   applies the same decoupled 3-stage solver. Zero lookup table (0 MB RAM), 100% CPU-only.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread sha512_n19_2block.c -o sha512_n19_2block
 *
 * Usage:
 *   ./sha512_n19_2block --self-test
 *   ./sha512_n19_2block <128-hex-target> [--threads T] [--seed S]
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

static const uint64_t SHA512_IV[8] = {
    0x6a09e667f3bcc908ULL, 0xbb67ae8584caa73bULL,
    0x3c6ef372fe94f82bULL, 0xa54ff53a5f1d36f1ULL,
    0x510e527fade682d1ULL, 0x9b05688c2b3e6c1fULL,
    0x1f83d9abfb41bd6bULL, 0x5be0cd19137e2179ULL
};

static const uint64_t SHA512_K[80] = {
    0x428a2f98d728ae22ULL, 0x7137449123ef65cdULL, 0xb5c0fbcfec4d3b2fULL, 0xe9b5dba58189dbbcULL,
    0x3956c25bf348b538ULL, 0x59f111f1b605d019ULL, 0x923f82a4af194f9bULL, 0xab1c5ed5da6d8118ULL,
    0xd807aa98a3030242ULL, 0x12835b0145706fbeULL, 0x243185be4ee4b28cULL, 0x550c7dc3d5ffb4e2ULL,
    0x72be5d74f27b896fULL, 0x80deb1fe3b1696b1ULL, 0x9bdc06a725c71235ULL, 0xc19bf174cf692694ULL,
    0xe49b69c19ef14ad2ULL, 0xefbe4786384f25e3ULL, 0x0fc19dc68b8cd5b5ULL, 0x240ca1cc77ac9c65ULL,
    0x2de92c6f592b0275ULL, 0x4a7484aa6ea6e483ULL, 0x5cb0a9dcbd41fbd4ULL, 0x76f988da831153b5ULL,
    0x983e5152ee66dfabULL, 0xa831c66d2db43210ULL, 0xb00327c898fb213fULL, 0xbf597fc7beef0ee4ULL,
    0xc6e00bf33da88fc2ULL, 0xd5a79147930aa725ULL, 0x06ca6351e003826fULL, 0x142929670a0e6e70ULL,
    0x27b70a8546d22ffcULL, 0x2e1b21385c26c926ULL, 0x4d2c6dfc5ac42aedULL, 0x53380d139d95b3dfULL,
    0x650a73548baf63deULL, 0x766a0abb3c77b2a8ULL, 0x81c2c92e47edaee6ULL, 0x92722c851482353bULL,
    0xa2bfe8a14cf10364ULL, 0xa81a664bbc423001ULL, 0xc24b8b70d0f89791ULL, 0xc76c51a30654be30ULL,
    0xd192e819d6ef5218ULL, 0xd69906245565a910ULL, 0xf40e35855771202aULL, 0x106aa07032bbd1b8ULL,
    0x19a4c116b8d2d0c8ULL, 0x1e376c085141ab53ULL, 0x2748774cdf8eeb99ULL, 0x34b0bcb5e19b48a8ULL,
    0x391c0cb3c5c95a63ULL, 0x4ed8aa4ae3418acbULL, 0x5b9cca4f7763e373ULL, 0x682e6ff3d6b2b8a3ULL,
    0x748f82ee5defb2fcULL, 0x78a5636f43172f60ULL, 0x84c87814a1f0ab72ULL, 0x8cc702081a6439ecULL,
    0x90befffa23631e28ULL, 0xa4506cebde82bde9ULL, 0xbef9a3f7b2c67915ULL, 0xc67178f2e372532bULL,
    0xca273eceea26619cULL, 0xd186b8c721c0c207ULL, 0xeada7dd6cde0eb1eULL, 0xf57d4f7fee6ed178ULL,
    0x06f067aa72176fbaULL, 0x0a637dc5a2c898a6ULL, 0x113f9804bef90daeULL, 0x1b710b35131c471bULL,
    0x28db77f523047d84ULL, 0x32caab7b40c72493ULL, 0x3c9ebe0a15c9bebcULL, 0x431d67c49c100d4cULL,
    0x4cc5d4becb3e42b6ULL, 0x597f299cfc657e2aULL, 0x5fcb6fab3ad6faecULL, 0x6c44198c4a475817ULL
};

static inline uint64_t rotr64(uint64_t x, unsigned n) {
    return (x >> n) | (x << (64u - n));
}
static inline uint64_t S0(uint64_t x) { return rotr64(x, 28) ^ rotr64(x, 34) ^ rotr64(x, 39); }
static inline uint64_t S1(uint64_t x) { return rotr64(x, 14) ^ rotr64(x, 18) ^ rotr64(x, 41); }
static inline uint64_t s0(uint64_t x) { return rotr64(x, 1) ^ rotr64(x, 8) ^ (x >> 7); }
static inline uint64_t s1(uint64_t x) { return rotr64(x, 19) ^ rotr64(x, 61) ^ (x >> 6); }
static inline uint64_t ch64(uint64_t x, uint64_t y, uint64_t z) { return (x & y) ^ ((~x) & z); }
static inline uint64_t maj64(uint64_t x, uint64_t y, uint64_t z) { return (x & y) ^ (x & z) ^ (y & z); }

static inline uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static double wall_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static void sha512_compress_steps(const uint64_t cv[8], const uint64_t w16[16], int steps, uint64_t out[8]) {
    uint64_t W[80];
    for (int i = 0; i < 16; ++i) W[i] = w16[i];
    for (int i = 16; i < steps; ++i) W[i] = s1(W[i - 2]) + W[i - 7] + s0(W[i - 15]) + W[i - 16];
    uint64_t a = cv[0], b = cv[1], c = cv[2], d = cv[3];
    uint64_t e = cv[4], f = cv[5], g = cv[6], h = cv[7];
    for (int i = 0; i < steps; ++i) {
        uint64_t t1 = h + S1(e) + ch64(e, f, g) + SHA512_K[i] + W[i];
        uint64_t t2 = S0(a) + maj64(a, b, c);
        h = g; g = f; f = e; e = d + t1;
        d = c; c = b; b = a; a = t1 + t2;
    }
    out[0] = cv[0] + a; out[1] = cv[1] + b; out[2] = cv[2] + c; out[3] = cv[3] + d;
    out[4] = cv[4] + e; out[5] = cv[5] + f; out[6] = cv[6] + g; out[7] = cv[7] + h;
}

static void sha512_hash_steps(const uint8_t *msg, size_t len, int steps, uint64_t out[8]) {
    uint8_t buf[384];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, len);
    buf[len] = 0x80u;
    size_t nblocks = (len + 17 <= 128) ? 1 : 2;
    uint64_t bitlen = (uint64_t)len * 8ULL;
    size_t total = nblocks * 128;
    for (int i = 0; i < 8; ++i) buf[total - 1 - i] = (uint8_t)(bitlen >> (8 * i));
    uint64_t cv[8];
    memcpy(cv, SHA512_IV, sizeof(cv));
    for (size_t b = 0; b < nblocks; ++b) {
        uint64_t w[16];
        for (int i = 0; i < 16; ++i) {
            size_t off = b * 128 + (size_t)i * 8;
            uint64_t v = 0;
            for (int j = 0; j < 8; ++j) v = (v << 8) | buf[off + (size_t)j];
            w[i] = v;
        }
        uint64_t nxt[8];
        sha512_compress_steps(cv, w, steps, nxt);
        memcpy(cv, nxt, sizeof(cv));
    }
    memcpy(out, cv, sizeof(cv));
}

/* Exact 4-batch 64-way bit-sliced inversion of H64(x) = sigma0(x) - x == C (mod 2^64). */
static inline int invert_H64(uint64_t C, uint64_t out[16]) {
    uint64_t b0[64], b1[64], b2[64], b3[64];
    b0[0] = b1[0] = b2[0] = b3[0] = 0xAAAAAAAAAAAAAAAAULL;
    b0[1] = b1[1] = b2[1] = b3[1] = 0xCCCCCCCCCCCCCCCCULL;
    b0[2] = b1[2] = b2[2] = b3[2] = 0xF0F0F0F0F0F0F0F0ULL;
    b0[3] = b1[3] = b2[3] = b3[3] = 0xFF00FF00FF00FF00ULL;
    b0[4] = b1[4] = b2[4] = b3[4] = 0xFFFF0000FFFF0000ULL;
    b0[5] = b1[5] = b2[5] = b3[5] = 0xFFFFFFFF00000000ULL;
    b0[6] = 0ULL;  b1[6] = ~0ULL; b2[6] = 0ULL;  b3[6] = ~0ULL;
    b0[7] = 0ULL;  b1[7] = 0ULL;  b2[7] = ~0ULL; b3[7] = ~0ULL;

    uint64_t c0 = 0ULL, c1 = 0ULL, c2 = 0ULL, c3 = 0ULL;
    for (int i = 0; i < 56; ++i) {
        uint64_t ci = -(uint64_t)((C >> i) & 1ULL);
        uint64_t x0 = b0[i], t0 = x0 ^ ci; b0[i + 8] = b0[i + 7] ^ b0[i + 1] ^ t0 ^ c0; c0 = (x0 & ci) | (t0 & c0);
        uint64_t x1 = b1[i], t1 = x1 ^ ci; b1[i + 8] = b1[i + 7] ^ b1[i + 1] ^ t1 ^ c1; c1 = (x1 & ci) | (t1 & c1);
        uint64_t x2 = b2[i], t2 = x2 ^ ci; b2[i + 8] = b2[i + 7] ^ b2[i + 1] ^ t2 ^ c2; c2 = (x2 & ci) | (t2 & c2);
        uint64_t x3 = b3[i], t3 = x3 ^ ci; b3[i + 8] = b3[i + 7] ^ b3[i + 1] ^ t3 ^ c3; c3 = (x3 & ci) | (t3 & c3);
    }

    uint64_t ok0 = ~0ULL, ok1 = ~0ULL, ok2 = ~0ULL, ok3 = ~0ULL;
    for (int i = 56; i < 64; ++i) {
        uint64_t ci = -(uint64_t)((C >> i) & 1ULL);
        int i1 = (i + 1) & 63, i8 = (i + 8) & 63;

        uint64_t x0 = b0[i], t0 = x0 ^ ci, s0v = t0 ^ c0; c0 = (x0 & ci) | (t0 & c0);
        ok0 &= ~(s0v ^ (b0[i1] ^ b0[i8] ^ (i == 56 ? b0[63] : 0ULL)));

        uint64_t x1 = b1[i], t1 = x1 ^ ci, s1v = t1 ^ c1; c1 = (x1 & ci) | (t1 & c1);
        ok1 &= ~(s1v ^ (b1[i1] ^ b1[i8] ^ (i == 56 ? b1[63] : 0ULL)));

        uint64_t x2 = b2[i], t2 = x2 ^ ci, s2v = t2 ^ c2; c2 = (x2 & ci) | (t2 & c2);
        ok2 &= ~(s2v ^ (b2[i1] ^ b2[i8] ^ (i == 56 ? b2[63] : 0ULL)));

        uint64_t x3 = b3[i], t3 = x3 ^ ci, s3v = t3 ^ c3; c3 = (x3 & ci) | (t3 & c3);
        ok3 &= ~(s3v ^ (b3[i1] ^ b3[i8] ^ (i == 56 ? b3[63] : 0ULL)));

        if ((ok0 | ok1 | ok2 | ok3) == 0ULL) return 0;
    }

    int nsol = 0;
    uint64_t oks[4] = {ok0, ok1, ok2, ok3};
    uint64_t *bs[4] = {b0, b1, b2, b3};
    for (int k = 0; k < 4; ++k) {
        uint64_t ok = oks[k];
        while (ok) {
            int lane = __builtin_ctzll(ok);
            ok &= ok - 1ULL;
            uint64_t x = 0;
            uint64_t *bk = bs[k];
            for (int i = 0; i < 64; ++i) x |= ((bk[i] >> lane) & 1ULL) << i;
            out[nsol++] = x;
        }
    }
    return nsol;
}

/* Zero-packing 4-batch bit-sliced early-abort inversion for eq18:
 * Find x such that H64(x) == C AND ((x + g3) & mask_zero) == 0. */
static inline int invert_H64_masked(uint64_t C, uint64_t g3, uint64_t mask_zero, uint64_t out[16]) {
    static const uint64_t INIT_B[6] = {
        0xAAAAAAAAAAAAAAAAULL, 0xCCCCCCCCCCCCCCCCULL, 0xF0F0F0F0F0F0F0F0ULL,
        0xFF00FF00FF00FF00ULL, 0xFFFF0000FFFF0000ULL, 0xFFFFFFFF00000000ULL
    };
    int nsol = 0;
    for (int batch = 0; batch < 4; ++batch) {
        uint64_t b[64];
        b[0] = INIT_B[0]; b[1] = INIT_B[1]; b[2] = INIT_B[2];
        b[3] = INIT_B[3]; b[4] = INIT_B[4]; b[5] = INIT_B[5];
        b[6] = (batch & 1) ? ~0ULL : 0ULL;
        b[7] = (batch & 2) ? ~0ULL : 0ULL;

        uint64_t alive = ~0ULL;
        uint64_t carryG = 0ULL;
        for (int i = 0; i < 8; ++i) {
            uint64_t bi = b[i];
            uint64_t gi = -(uint64_t)((g3 >> i) & 1ULL);
            uint64_t tG = bi ^ gi;
            uint64_t a4i = tG ^ carryG;
            carryG = (bi & gi) | (tG & carryG);
            uint64_t mi = -(uint64_t)((mask_zero >> i) & 1ULL);
            alive &= ~(a4i & mi);
        }
        if (!alive) continue;

        uint64_t carryC = 0ULL;
        for (int i = 0; i < 56; ++i) {
            uint64_t bi = b[i];
            uint64_t ci = -(uint64_t)((C >> i) & 1ULL);
            uint64_t tC = bi ^ ci;
            uint64_t b8 = b[i + 7] ^ b[i + 1] ^ tC ^ carryC;
            carryC = (bi & ci) | (tC & carryC);
            b[i + 8] = b8;

            int j = i + 8;
            uint64_t gj = -(uint64_t)((g3 >> j) & 1ULL);
            uint64_t tG = b8 ^ gj;
            uint64_t a4j = tG ^ carryG;
            carryG = (b8 & gj) | (tG & carryG);
            uint64_t mj = -(uint64_t)((mask_zero >> j) & 1ULL);
            alive &= ~(a4j & mj);
            if (!alive) break;
        }
        if (!alive) continue;

        for (int i = 56; i < 64; ++i) {
            uint64_t bi = b[i];
            uint64_t ci = -(uint64_t)((C >> i) & 1ULL);
            uint64_t tC = bi ^ ci;
            uint64_t s = tC ^ carryC;
            carryC = (bi & ci) | (tC & carryC);
            uint64_t sig = b[(i + 1) & 63] ^ b[(i + 8) & 63] ^ (i == 56 ? b[63] : 0ULL);
            alive &= ~(s ^ sig);
            if (!alive) break;
        }
        while (alive) {
            int lane = __builtin_ctzll(alive);
            alive &= alive - 1ULL;
            uint64_t x = 0;
            for (int i = 0; i < 64; ++i) x |= ((b[i] >> lane) & 1ULL) << i;
            out[nsol++] = x;
        }
    }
    return nsol;
}

static inline uint64_t calc_E19(const uint64_t A[23], int j) {
    return A[j + 3] + A[j - 1] - S0(A[j + 2]) - maj64(A[j + 2], A[j + 1], A[j]);
}

static inline uint64_t calc_W19(const uint64_t A[23], const uint64_t E[23], int i) {
    return A[i + 4] - S0(A[i + 3]) - maj64(A[i + 3], A[i + 2], A[i + 1])
           - E[i] - S1(E[i + 3]) - ch64(E[i + 3], E[i + 2], E[i + 1]) - SHA512_K[i];
}

typedef struct {
    uint64_t CV[8];
    uint64_t T[8];
    uint64_t A[23]; /* A[k+3] = A_k for k in -3..19 */
    uint64_t E[23];
    uint64_t K16, K17, K18;
    uint64_t c_W0, c_E1, c_g1, c_g2, c_g3;
    bool check_pad;
    atomic_int *found;
    atomic_uint_fast64_t *tested;
    int tid;
    uint64_t seed;
    uint64_t out_w[16];
    bool hit;
} N19Ctx;

static void n19_finalize_ctx(N19Ctx *ctx) {
    const uint64_t *A = ctx->A;
    const uint64_t *E = ctx->E;

    uint64_t W14 = calc_W19(A, E, 14);
    uint64_t W15 = calc_W19(A, E, 15);
    uint64_t W16 = calc_W19(A, E, 16);
    uint64_t W17 = calc_W19(A, E, 17);
    uint64_t W18 = calc_W19(A, E, 18);

    /* A[5]=0, A[6]=0, E[9]=~0, E[10]=~0 */
    uint64_t C_E8 = A[11] - S0(A[10]); /* A[8] - S0(A[7]) */
    uint64_t C11 = A[15] - S0(A[14]) - maj64(A[14], A[13], A[12])
                   - C_E8 - S1(E[14]) - ch64(E[14], E[13], E[12]) - SHA512_K[11];
    uint64_t C10 = A[14] - S0(A[13]) - maj64(A[13], A[12], A[11])
                   - A[10] - S1(E[13]) - E[12] - SHA512_K[10];
    uint64_t C9  = A[13] - S0(A[12]) - maj64(A[12], A[11], A[10])
                   - S1(E[12]) - C_E8 - SHA512_K[9];

    ctx->K16 = W16 - s1(W14) - C9;
    ctx->K17 = W17 - s1(W15) - C10;
    ctx->K18 = W18 - s1(W16) - C11;

    ctx->c_W0 = 0ULL - S0(A[3]) - maj64(A[3], A[2], A[1])
                - E[0] - S1(E[3]) - ch64(E[3], E[2], E[1]) - SHA512_K[0];
    ctx->c_E1 = A[0] - S0(A[3]) - maj64(A[3], A[2], A[1]);
    ctx->c_g1 = E[1] + SHA512_K[1];
    ctx->c_g2 = E[2] + SHA512_K[2];
    ctx->c_g3 = E[3] + SHA512_K[3];
}

static void n19_prepare_block2(N19Ctx *ctx, const uint64_t T[8], uint64_t *rng) {
    memset(ctx, 0, sizeof(*ctx));
    memcpy(ctx->T, T, sizeof(ctx->T));
    ctx->check_pad = true;
    uint64_t *A = ctx->A;
    uint64_t *E = ctx->E;

    A[8] = 0ULL; /* A[5] = 0 */
    A[9] = 0ULL; /* A[6] = 0 */
    A[10] = splitmix64(rng); /* A[7] */
    A[11] = splitmix64(rng); /* A[8] */
    /* E[9] = ~0 -> A[9] */
    A[12] = ~0ULL + S0(A[11]) + maj64(A[11], A[10], 0ULL);
    /* E[10] = ~0 -> A[10] */
    A[13] = ~0ULL + S0(A[12]) + maj64(A[12], A[11], A[10]);
    A[14] = splitmix64(rng); /* A[11] */
    A[15] = splitmix64(rng); /* A[12] */
    A[16] = splitmix64(rng); /* A[13] */
    for (int j = 9; j <= 13; ++j) E[j + 3] = calc_E19(A, j);

    /* W[13] & 0xFF == 0x80 -> A[14] & 0xFF */
    uint64_t w13_no_a14 = 0ULL - S0(A[16]) - maj64(A[16], A[15], A[14])
                          - E[13] - S1(E[16]) - ch64(E[16], E[15], E[14]) - SHA512_K[13];
    uint64_t a14_hi = splitmix64(rng) & ~0xFFULL;
    A[17] = a14_hi | ((0x80ULL - w13_no_a14) & 0xFFULL);
    E[17] = calc_E19(A, 14);

    /* W[14] == 0 -> A[15] */
    A[18] = S0(A[17]) + maj64(A[17], A[16], A[15])
            + E[14] + S1(E[17]) + ch64(E[17], E[16], E[15]) + SHA512_K[14];
    E[18] = calc_E19(A, 15);

    /* W[15] == 1912 (239 * 8) -> A[16] */
    A[19] = 1912ULL + S0(A[18]) + maj64(A[18], A[17], A[16])
            + E[15] + S1(E[18]) + ch64(E[18], E[17], E[16]) + SHA512_K[15];
    E[19] = calc_E19(A, 16);

    A[20] = splitmix64(rng); /* A[17] */
    A[21] = splitmix64(rng); /* A[18] */
    A[22] = splitmix64(rng); /* A[19] */
    E[20] = calc_E19(A, 17);
    E[21] = calc_E19(A, 18);
    E[22] = calc_E19(A, 19);

    for (int k = 0; k < 4; ++k) {
        A[3 - k] = T[k] - A[22 - k];
        E[3 - k] = T[4 + k] - E[22 - k];
        ctx->CV[k]     = A[3 - k];
        ctx->CV[4 + k] = E[3 - k];
    }
    n19_finalize_ctx(ctx);
}

static void n19_prepare_block1(N19Ctx *ctx, const uint64_t CV1[8], uint64_t *rng) {
    memset(ctx, 0, sizeof(*ctx));
    memcpy(ctx->CV, SHA512_IV, sizeof(ctx->CV));
    memcpy(ctx->T, CV1, sizeof(ctx->T));
    ctx->check_pad = false;
    uint64_t *A = ctx->A;
    uint64_t *E = ctx->E;

    for (int k = 0; k < 4; ++k) {
        A[3 - k] = SHA512_IV[k];
        E[3 - k] = SHA512_IV[4 + k];
        A[22 - k] = CV1[k] - SHA512_IV[k];
        E[22 - k] = CV1[4 + k] - SHA512_IV[4 + k];
    }
    /* Backward E-peel fixes A[15..12] (indices 18..15) */
    for (int i = 18; i >= 15; --i) {
        A[i] = E[i + 4] - A[i + 4] + S0(A[i + 3]) + maj64(A[i + 3], A[i + 2], A[i + 1]);
    }
    A[8] = 0ULL; /* A[5] = 0 */
    A[9] = 0ULL; /* A[6] = 0 */
    A[10] = splitmix64(rng); /* A[7] */
    A[11] = splitmix64(rng); /* A[8] */
    A[12] = ~0ULL + S0(A[11]) + maj64(A[11], A[10], 0ULL);
    A[13] = ~0ULL + S0(A[12]) + maj64(A[12], A[11], A[10]);
    A[14] = splitmix64(rng); /* A[11] */
    for (int j = 9; j <= 15; ++j) E[j + 3] = calc_E19(A, j);
    n19_finalize_ctx(ctx);
}

static void *n19_worker(void *arg) {
    N19Ctx *ctx = (N19Ctx *)arg;
    const uint64_t A0 = ctx->A[3], Am1 = ctx->A[2], Am2 = ctx->A[1];
    const uint64_t E0 = ctx->E[3], Em1 = ctx->E[2];
    const uint64_t K16 = ctx->K16, K17 = ctx->K17, K18 = ctx->K18;
    const uint64_t c_W0 = ctx->c_W0, c_E1 = ctx->c_E1;
    const uint64_t c_g1 = ctx->c_g1, c_g2 = ctx->c_g2, c_g3 = ctx->c_g3;

    uint64_t rng = ctx->seed ^ ((uint64_t)(ctx->tid + 1) * 0x9E3779B97F4A7C15ULL);
    uint64_t A1 = splitmix64(&rng);
    uint64_t local_tested = 0;

    for (uint64_t iter = 0; ; ++iter) {
        if ((iter & 0x3FFFu) == 0ULL) {
            if (atomic_load_explicit(ctx->found, memory_order_relaxed)) break;
        }
        A1 += 0x9E3779B97F4A7C15ULL;
        ++local_tested;

        uint64_t W0 = A1 + c_W0;
        uint64_t E1 = A1 + c_E1;
        uint64_t m1 = maj64(A1, A0, Am1);
        uint64_t s0_1 = S0(A1);
        uint64_t g1 = s0_1 + m1 + S1(E1) + ch64(E1, E0, Em1) + c_g1;
        uint64_t rhs16 = K16 - W0 + g1;

        uint64_t w1s[16];
        int n1 = invert_H64(rhs16, w1s);
        for (int i1 = 0; i1 < n1; ++i1) {
            uint64_t W1 = w1s[i1];
            uint64_t A2 = W1 + g1;
            uint64_t E2 = A2 + Am2 - s0_1 - m1;
            uint64_t m2 = maj64(A2, A1, A0);
            uint64_t s0_2 = S0(A2);
            uint64_t g2 = s0_2 + m2 + S1(E2) + ch64(E2, E1, E0) + c_g2;
            uint64_t rhs17 = K17 - W1 + g2;

            uint64_t w2s[16];
            int n2 = invert_H64(rhs17, w2s);
            for (int i2 = 0; i2 < n2; ++i2) {
                uint64_t W2 = w2s[i2];
                uint64_t A3 = W2 + g2;
                uint64_t E3 = A3 + Am1 - s0_2 - m2;
                uint64_t g3 = S0(A3) + maj64(A3, A2, A1) + S1(E3) + ch64(E3, E2, E1) + c_g3;
                uint64_t rhs18 = K18 - W2 + g3;

                uint64_t w3s[16];
                int n3 = invert_H64_masked(rhs18, g3, ~A3, w3s);
                for (int i3 = 0; i3 < n3; ++i3) {
                    uint64_t W3 = w3s[i3];
                    uint64_t A4 = W3 + g3;
                    if ((A4 & ~A3) != 0ULL) continue;

                    uint64_t Aloc[23], Eloc[23];
                    memcpy(Aloc, ctx->A, sizeof(Aloc));
                    memcpy(Eloc, ctx->E, sizeof(Eloc));
                    Aloc[4] = A1; Aloc[5] = A2; Aloc[6] = A3; Aloc[7] = A4;
                    for (int j = 1; j <= 19; ++j) Eloc[j + 3] = calc_E19(Aloc, j);
                    uint64_t W[16];
                    for (int i = 0; i < 16; ++i) W[i] = calc_W19(Aloc, Eloc, i);
                    if (ctx->check_pad) {
                        if ((W[13] & 0xFFULL) != 0x80ULL || W[14] != 0ULL || W[15] != 1912ULL) continue;
                    }
                    uint64_t out[8];
                    sha512_compress_steps(ctx->CV, W, 19, out);
                    if (memcmp(out, ctx->T, sizeof(out)) == 0) {
                        if (!atomic_exchange(ctx->found, 1)) {
                            memcpy(ctx->out_w, W, sizeof(W));
                            ctx->hit = true;
                        }
                        goto done;
                    }
                }
            }
        }
    }
done:
    atomic_fetch_add_explicit(ctx->tested, local_tested, memory_order_relaxed);
    return NULL;
}

static bool solve_phase(const N19Ctx *base, int threads, uint64_t seed,
                        uint64_t out_w[16], uint64_t *tested_out) {
    if (threads < 1) threads = 1;
    if (threads > 16) threads = 16;
    atomic_int found = 0;
    atomic_uint_fast64_t tested = 0;
    pthread_t th[16];
    N19Ctx ctxs[16];
    for (int t = 0; t < threads; ++t) {
        ctxs[t] = *base;
        ctxs[t].found = &found;
        ctxs[t].tested = &tested;
        ctxs[t].tid = t;
        ctxs[t].seed = seed;
        ctxs[t].hit = false;
        pthread_create(&th[t], NULL, n19_worker, &ctxs[t]);
    }
    for (int t = 0; t < threads; ++t) pthread_join(th[t], NULL);
    *tested_out = atomic_load(&tested);
    for (int t = 0; t < threads; ++t) {
        if (ctxs[t].hit) {
            memcpy(out_w, ctxs[t].out_w, 16 * sizeof(uint64_t));
            return true;
        }
    }
    return false;
}

static bool parse_hex64(const char *hex, uint64_t out[8]) {
    if (strlen(hex) != 128) return false;
    for (int i = 0; i < 8; ++i) {
        uint64_t v = 0;
        for (int j = 0; j < 16; ++j) {
            char c = hex[i * 16 + j];
            unsigned d;
            if (c >= '0' && c <= '9') d = (unsigned)(c - '0');
            else if (c >= 'a' && c <= 'f') d = (unsigned)(c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') d = (unsigned)(c - 'A' + 10);
            else return false;
            v = (v << 4) | d;
        }
        out[i] = v;
    }
    return true;
}

static void words_to_bytes(const uint64_t w[16], uint8_t out[128]) {
    for (int i = 0; i < 16; ++i) {
        for (int b = 0; b < 8; ++b) out[i * 8 + b] = (uint8_t)(w[i] >> (56 - 8 * b));
    }
}

static int run_self_test(void) {
    uint64_t h_abc[8], exp_abc[8];
    sha512_hash_steps((const uint8_t *)"abc", 3, 80, h_abc);
    parse_hex64(
        "ddaf35a193617abacc417349ae20413112e6fa4e89a97ea20a9eeee64b55d39a"
        "2192992a274fc1a836ba3c23a3feebbd454d4423643ce80e2a9ac94fa54ca49f",
        exp_abc);
    if (memcmp(h_abc, exp_abc, sizeof(h_abc)) != 0) {
        fprintf(stderr, "self-test FAILED: SHA-512('abc') mismatch\n");
        return 1;
    }

    /* Verify exact decoupled algebraic identities on Block 2 & Block 1 */
    uint64_t zero[8] = {0};
    uint64_t rng = 0x51200019ULL;
    N19Ctx b2;
    n19_prepare_block2(&b2, zero, &rng);
    uint64_t w2[16], w1[16];
    uint64_t t2_cnt = 0, t1_cnt = 0;
    double ts0 = wall_sec();
    if (!solve_phase(&b2, 3, 19, w2, &t2_cnt)) {
        fprintf(stderr, "self-test FAILED: Block 2\n");
        return 1;
    }
    double dt2 = wall_sec() - ts0;

    N19Ctx b1;
    n19_prepare_block1(&b1, b2.CV, &rng);
    double ts1 = wall_sec();
    if (!solve_phase(&b1, 3, 1900, w1, &t1_cnt)) {
        fprintf(stderr, "self-test FAILED: Block 1\n");
        return 1;
    }
    double dt1 = wall_sec() - ts1;

    uint8_t msg[239], blk1[128], blk2[128];
    words_to_bytes(w1, blk1);
    words_to_bytes(w2, blk2);
    memcpy(msg, blk1, 128);
    memcpy(msg + 128, blk2, 111);
    uint64_t chk[8];
    sha512_hash_steps(msg, 239, 19, chk);
    if (memcmp(chk, zero, sizeof(chk)) != 0) {
        fprintf(stderr, "self-test FAILED: final 2-block verification mismatch\n");
        return 1;
    }
    printf("self-test FIPS 180-4 SHA-512 N=19 (239B, 3T): PASS (total=%.3fs, B2=%.3fs [%" PRIu64 "], B1=%.3fs [%" PRIu64 "])\n",
           dt2 + dt1, dt2, t2_cnt, dt1, t1_cnt);
    return 0;
}

int main(int argc, char **argv) {
    const char *target_hex = NULL;
    int threads = 3;
    uint64_t seed = 0;
    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--self-test") == 0) return run_self_test();
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) threads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) seed = strtoull(argv[++i], NULL, 10);
        else if (argv[i][0] != '-') target_hex = argv[i];
    }
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | <128-hex-target> [--threads 3] [--seed S]\n", argv[0]);
        return 1;
    }
    uint64_t target[8];
    if (!parse_hex64(target_hex, target)) {
        fprintf(stderr, "Invalid 128-hex target\n");
        return 1;
    }
    uint64_t rng = seed ^ 0xA5A55A5A51200019ULL;
    if (rng == 0) rng = 1;

    N19Ctx b2, b1;
    n19_prepare_block2(&b2, target, &rng);
    uint64_t w2[16], w1[16];
    uint64_t cnt2 = 0, cnt1 = 0;
    double t0 = wall_sec();
    if (!solve_phase(&b2, threads, seed + 1, w2, &cnt2)) return 2;
    double dt2 = wall_sec() - t0;

    n19_prepare_block1(&b1, b2.CV, &rng);
    double t1 = wall_sec();
    if (!solve_phase(&b1, threads, seed + 10001, w1, &cnt1)) return 2;
    double dt1 = wall_sec() - t1;

    uint8_t msg[239], blk1[128], blk2[128];
    words_to_bytes(w1, blk1);
    words_to_bytes(w2, blk2);
    memcpy(msg, blk1, 128);
    memcpy(msg + 128, blk2, 111);
    uint64_t chk[8];
    sha512_hash_steps(msg, 239, 19, chk);
    if (memcmp(chk, target, sizeof(chk)) != 0) {
        fprintf(stderr, "Verification FAILED!\n");
        return 3;
    }

    printf("SOLVED alg=SHA-512 steps=19 len=239 threads=%d total=%.3fs b2=%.3fs b1=%.3fs trials_b2=%" PRIu64 " trials_b1=%" PRIu64 " target=%s msg=",
           threads, dt2 + dt1, dt2, dt1, cnt2, cnt1, target_hex);
    for (int i = 0; i < 239; ++i) printf("%02x", msg[i]);
    printf("\n");
    return 0;
}
