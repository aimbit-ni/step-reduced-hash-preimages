/*
 * Standalone C11 preimage solver for 19-step FIPS 180-4 SHA-512/256 (1-block padded, 111 bytes).
 *
 * Algebraic method:
 *   1. Truncation of H[4..7] in SHA-512/256 leaves E[16..19] and therefore A[12..15] completely free.
 *   2. Dual exact cancellation gadget:
 *        A[5] = A[6] = A[8] = A[9] = 0, A[10] = ~0
 *      makes E[9] == 0 and E[10] == ~0 identically for EVERY A[7], decoupling:
 *        W[9]  = C9  - A[2]   (via -E[6] - Ch(0, E[8], E[7]) = -(A[2]-A[3]) - (A[7]+A[3]) under (A[3] & ~A[4]) == 0),
 *        W[10] = C10 - A[3],
 *        W[11] = C11 - A[4].
 *   3. Exact O(1) outer padding solve (<1 ms):
 *        A[11] = A[13] = A[14] = X, A[15] = ~0 + S0(X) (forcing E[15] = ~0 and killing A[12] in E[14], E[15], Ch),
 *        so W[15] == 888 solves A[12] linearly, W[14] == 0 solves A[7] linearly, and ~256 tries of X match
 *        W[13] & 0xFF == 0x80 with exact 111-byte FIPS 180-4 padding.
 *   4. Zero-RAM 256-branch bit-sliced inversion of H64(x) = sigma0(x) - x (mod 2^64) solves eq16, eq17,
 *      and eq18 with bit-sliced LSB-to-MSB early-abort pruning on ((~A[4]) & A[3]) == 0 (prob (3/4)^64 = 2^-26.56).
 *      Total work ~2^26.56 (single block, 0 MB RAM, ~10-15 s on 3T CPU).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread sha512_256_n19_1block.c -o sha512_256_n19_1block
 *
 * Usage:
 *   ./sha512_256_n19_1block --self-test
 *   ./sha512_256_n19_1block --target <64-hex> [--threads 3] [--seed 1]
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

static const uint64_t SHA512_256_IV[8] = {
    0x22312194fc2bf72cULL, 0x9f555fa3c84c64c2ULL,
    0x2393b86b6f53b151ULL, 0x963877195940eabdULL,
    0x96283ee2a88effe3ULL, 0xbe5e1e2553863992ULL,
    0x2b0199fc2c85b8aaULL, 0x0eb72ddc81c52ca2ULL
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

static void sha512_256_hash_steps(const uint8_t *msg, size_t len, int steps, uint64_t out4[4]) {
    uint8_t buf[256];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, len);
    buf[len] = 0x80u;
    size_t nblocks = (len + 17 <= 128) ? 1 : 2;
    uint64_t bitlen = (uint64_t)len * 8ULL;
    size_t total = nblocks * 128;
    for (int i = 0; i < 8; ++i) buf[total - 1 - i] = (uint8_t)(bitlen >> (8 * i));

    uint64_t cv[8];
    memcpy(cv, SHA512_256_IV, sizeof(cv));
    for (size_t b = 0; b < nblocks; ++b) {
        uint64_t W[80];
        for (int i = 0; i < 16; ++i) {
            size_t off = b * 128 + (size_t)i * 8;
            uint64_t v = 0;
            for (int j = 0; j < 8; ++j) v = (v << 8) | buf[off + (size_t)j];
            W[i] = v;
        }
        for (int i = 16; i < steps; ++i) {
            W[i] = s1(W[i - 2]) + W[i - 7] + s0(W[i - 15]) + W[i - 16];
        }
        uint64_t a = cv[0], b0 = cv[1], c = cv[2], d = cv[3];
        uint64_t e = cv[4], f = cv[5], g = cv[6], h = cv[7];
        for (int i = 0; i < steps; ++i) {
            uint64_t t1 = h + S1(e) + ch64(e, f, g) + SHA512_K[i] + W[i];
            uint64_t t2 = S0(a) + maj64(a, b0, c);
            h = g; g = f; f = e; e = d + t1;
            d = c; c = b0; b0 = a; a = t1 + t2;
        }
        cv[0] += a; cv[1] += b0; cv[2] += c; cv[3] += d;
        cv[4] += e; cv[5] += f;  cv[6] += g; cv[7] += h;
    }
    for (int i = 0; i < 4; ++i) out4[i] = cv[i];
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

/* Bit-sliced early-abort inversion for eq18:
 * Find x such that H64(x) == C AND ((~(x + g3)) & mask_one) == 0 (i.e. (A[3] & ~A[4]) == 0). */
static inline int invert_H64_masked_ones(uint64_t C, uint64_t g3, uint64_t mask_one, uint64_t out[16]) {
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
            uint64_t mi = -(uint64_t)((mask_one >> i) & 1ULL);
            alive &= ~((~a4i) & mi);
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
            uint64_t mj = -(uint64_t)((mask_one >> j) & 1ULL);
            alive &= ~((~a4j) & mj);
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
    uint64_t T[4];
    uint64_t A[23]; /* A[k+3] = A_k for k in -3..19 */
    uint64_t E[23];
    uint64_t K16, K17, K18;
    uint64_t c_W0, c_E1, c_g1, c_g2, c_g3;
    atomic_int *found;
    atomic_uint_fast64_t *tested;
    int tid;
    uint64_t seed;
    uint8_t out_msg[111];
    bool hit;
} N19Ctx;

static bool n19_prepare_1block(N19Ctx *ctx, const uint64_t T[4], uint64_t *rng) {
    memset(ctx, 0, sizeof(*ctx));
    memcpy(ctx->T, T, sizeof(ctx->T));
    uint64_t *A = ctx->A;
    uint64_t *E = ctx->E;

    for (int k = 0; k < 4; ++k) {
        A[3 - k]  = SHA512_256_IV[k];
        E[3 - k]  = SHA512_256_IV[4 + k];
        A[22 - k] = T[k] - SHA512_256_IV[k]; /* A[19..16] */
    }
    A[8]  = 0ULL;  /* A[5] = 0 */
    A[9]  = 0ULL;  /* A[6] = 0 */
    A[11] = 0ULL;  /* A[8] = 0 */
    A[12] = 0ULL;  /* A[9] = 0 */
    A[13] = ~0ULL; /* A[10] = ~0 */

    bool ok = false;
    for (int tries = 0; tries < 100000; ++tries) {
        uint64_t X = splitmix64(rng);
        A[14] = X; /* A[11] */
        A[16] = X; /* A[13] */
        A[17] = X; /* A[14] */
        A[18] = ~0ULL + S0(X); /* A[15]: forces E[15] = ~0 */
        uint64_t E15 = ~0ULL;
        uint64_t E14 = ~0ULL - S0(X);
        uint64_t E12_need = A[19] - S0(A[18]) - X - S1(E15) - E14 - SHA512_K[15] - 888ULL;
        A[15] = E12_need + S0(X) + X; /* A[12] */

        E[12] = 0ULL;  /* E[9] */
        E[13] = ~0ULL; /* E[10] */
        E[15] = calc_E19(A, 12);
        E[16] = calc_E19(A, 13);
        E[17] = calc_E19(A, 14);
        E[18] = calc_E19(A, 15);

        uint64_t E11_need = A[18] - S0(X) - maj64(X, X, A[15])
                            - S1(E[17]) - ch64(E[17], E[16], E[15]) - SHA512_K[14];
        A[10] = E11_need - X - 1ULL; /* A[7] */
        E[14] = calc_E19(A, 11);

        uint64_t W13 = calc_W19(A, E, 13);
        if ((W13 & 0xFFULL) == 0x80ULL) {
            ok = true;
            break;
        }
    }
    if (!ok) return false;

    for (int j = 16; j <= 19; ++j) E[j + 3] = calc_E19(A, j);

    uint64_t W14 = calc_W19(A, E, 14);
    uint64_t W15 = calc_W19(A, E, 15);
    uint64_t W16 = calc_W19(A, E, 16);
    uint64_t W17 = calc_W19(A, E, 17);
    uint64_t W18 = calc_W19(A, E, 18);
    if (W14 != 0ULL || W15 != 888ULL) return false;

    uint64_t A7 = A[10], A11 = A[14], A12 = A[15], E11 = E[14];
    uint64_t C9  = ~0ULL - A7 - SHA512_K[9];
    uint64_t C10 = A11 + 1ULL - A7 - S1(~0ULL) - SHA512_K[10];
    uint64_t C11 = A12 - S0(A11) - A11 + S0(A7) - S1(E11) - E11 - SHA512_K[11];

    ctx->K16 = W16 - s1(W14) - C9;
    ctx->K17 = W17 - s1(W15) - C10;
    ctx->K18 = W18 - s1(W16) - C11;

    ctx->c_W0 = 0ULL - S0(A[3]) - maj64(A[3], A[2], A[1])
                - E[0] - S1(E[3]) - ch64(E[3], E[2], E[1]) - SHA512_K[0];
    ctx->c_E1 = A[0] - S0(A[3]) - maj64(A[3], A[2], A[1]);
    ctx->c_g1 = E[1] + SHA512_K[1];
    ctx->c_g2 = E[2] + SHA512_K[2];
    ctx->c_g3 = E[3] + SHA512_K[3];
    return true;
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
                uint64_t m3 = maj64(A3, A2, A1);
                uint64_t s0_3 = S0(A3);
                uint64_t g3 = s0_3 + m3 + S1(E3) + ch64(E3, E2, E1) + c_g3;
                uint64_t rhs18 = K18 - W2 + g3;

                uint64_t w3s[16];
                int n3 = invert_H64_masked_ones(rhs18, g3, A3, w3s);
                for (int i3 = 0; i3 < n3; ++i3) {
                    uint64_t W3 = w3s[i3];
                    uint64_t A4 = W3 + g3;
                    if ((A3 & ~A4) != 0ULL) continue;

                    uint64_t Afull[23], Efull[23];
                    memcpy(Afull, ctx->A, sizeof(Afull));
                    memcpy(Efull, ctx->E, sizeof(Efull));
                    Afull[4] = A1; Afull[5] = A2; Afull[6] = A3; Afull[7] = A4;
                    for (int j = 1; j <= 10; ++j) Efull[j + 3] = calc_E19(Afull, j);

                    uint64_t w[16];
                    for (int i = 0; i < 16; ++i) w[i] = calc_W19(Afull, Efull, i);
                    if (w[14] != 0ULL || w[15] != 888ULL || (w[13] & 0xFFULL) != 0x80ULL) continue;

                    uint8_t blk[128];
                    for (int i = 0; i < 16; ++i) {
                        for (int j = 0; j < 8; ++j) blk[i * 8 + j] = (uint8_t)(w[i] >> (56 - 8 * j));
                    }
                    uint64_t got[4];
                    sha512_256_hash_steps(blk, 111, 19, got);
                    if (memcmp(got, ctx->T, sizeof(got)) == 0) {
                        if (!atomic_exchange(ctx->found, 1)) {
                            memcpy(ctx->out_msg, blk, 111);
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

static bool parse_hex_target(const char *hex, uint64_t out[4]) {
    if (strlen(hex) != 64) return false;
    for (int i = 0; i < 4; ++i) {
        uint64_t v = 0;
        for (int j = 0; j < 16; ++j) {
            char c = hex[i * 16 + j];
            uint64_t d;
            if (c >= '0' && c <= '9') d = (uint64_t)(c - '0');
            else if (c >= 'a' && c <= 'f') d = (uint64_t)(c - 'a' + 10);
            else if (c >= 'A' && c <= 'F') d = (uint64_t)(c - 'A' + 10);
            else return false;
            v = (v << 4) | d;
        }
        out[i] = v;
    }
    return true;
}

static bool check_official_vectors(void) {
    uint64_t d[4], want[4];
    sha512_256_hash_steps((const uint8_t *)"", 0, 80, d);
    parse_hex_target("c672b8d1ef56ed28ab87c3622c5114069bdd3ad7b8f9737498d0c01ecef0967a", want);
    if (memcmp(d, want, sizeof(d)) != 0) return false;
    sha512_256_hash_steps((const uint8_t *)"abc", 3, 80, d);
    parse_hex_target("53048e2681941ef99b2e29b76b4c7dabe4c2d0c634fc6d46e0e2f13107e7af23", want);
    if (memcmp(d, want, sizeof(d)) != 0) return false;
    return true;
}

int main(int argc, char **argv) {
    if (!check_official_vectors()) {
        fprintf(stderr, "FATAL: official FIPS 180-4 SHA-512/256 vectors failed!\n");
        return 1;
    }

    bool self_test = false;
    const char *target_hex = NULL;
    int threads = 3;
    uint64_t seed = 1ULL;
    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--self-test") == 0) self_test = true;
        else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) threads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) seed = strtoull(argv[++i], NULL, 10);
        else if (argv[i][0] != '-' && !target_hex) target_hex = argv[i];
    }
    if (self_test) target_hex = "0000000000000000000000000000000000000000000000000000000000000000";
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <64-hex> [--threads 3] [--seed 1]\n", argv[0]);
        return 1;
    }
    if (threads < 1) threads = 1;
    if (threads > 3) threads = 3;

    uint64_t target[4];
    if (!parse_hex_target(target_hex, target)) {
        fprintf(stderr, "Invalid 64-hex target.\n");
        return 1;
    }

    N19Ctx base;
    uint64_t rng = seed ^ 0xD1B54A32D192ED03ULL;
    double t0 = wall_sec();
    if (!n19_prepare_1block(&base, target, &rng)) {
        fprintf(stderr, "Outer solve failed.\n");
        return 1;
    }

    atomic_int found = 0;
    atomic_uint_fast64_t tested = 0;
    pthread_t tids[3];
    N19Ctx ctxs[3];
    for (int t = 0; t < threads; ++t) {
        ctxs[t] = base;
        ctxs[t].found = &found;
        ctxs[t].tested = &tested;
        ctxs[t].tid = t;
        ctxs[t].seed = seed ^ 0xA0761D6478BD642FULL;
        ctxs[t].hit = false;
        pthread_create(&tids[t], NULL, n19_worker, &ctxs[t]);
    }
    for (int t = 0; t < threads; ++t) pthread_join(tids[t], NULL);
    double dt = wall_sec() - t0;

    int winner = -1;
    for (int t = 0; t < threads; ++t) if (ctxs[t].hit) winner = t;
    if (winner < 0) {
        fprintf(stderr, "No solution found.\n");
        return 1;
    }
    uint64_t got[4];
    sha512_256_hash_steps(ctxs[winner].out_msg, 111, 19, got);
    if (memcmp(got, target, sizeof(got)) != 0) {
        fprintf(stderr, "Internal verification failed!\n");
        return 1;
    }
    uint64_t ntested = atomic_load(&tested);
    printf("STATUS: PASS\n");
    printf("FAMILY: sha512_256\n");
    printf("STEPS: 19\n");
    printf("TARGET: %016" PRIx64 "%016" PRIx64 "%016" PRIx64 "%016" PRIx64 "\n",
           target[0], target[1], target[2], target[3]);
    printf("MESSAGE_HEX: ");
    for (int i = 0; i < 111; ++i) printf("%02x", ctxs[winner].out_msg[i]);
    printf("\n");
    printf("WALL_SEC: %.3f\n", dt);
    printf("TRIALS: %" PRIu64 "\n", ntested);
    printf("RATE_M_S: %.2f\n", (double)ntested / (dt * 1e6));
    return 0;
}
