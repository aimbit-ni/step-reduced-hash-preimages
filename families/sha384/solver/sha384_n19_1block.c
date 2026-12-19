/*
 * Standalone C11 preimage solver for 19-step FIPS 180-4 SHA-384 (1-block padded, 111 bytes).
 *
 * Algebraic method:
 *   1. Truncation of H[6..7] in SHA-384 leaves E[16..17] and therefore A[12..13] free,
 *      while H[0..5] fix A[19..16] and (via backward E-peel) A[15..14].
 *   2. Dual exact cancellation gadget:
 *        A[5] = A[6] = A[8] = A[9] = 0, A[10] = ~0
 *      makes E[9] == 0 and E[10] == ~0 identically for every A[7], decoupling:
 *        W[9]  = C9  - A[2]  (under exact bitwise cancellation (A[3] & ~A[4]) == 0),
 *        W[10] = C10 - A[3],
 *        W[11] = C11 - A[4].
 *   3. Carry-DP outer padding solve (0 MB RAM, < 0.2 s on 3T CPU):
 *      Enforcing E[15] == ~0 kills E[13] (and S0(A[12])) inside W[15] == 888, reducing W[15] == 888
 *      via the exact identity A[12] - Maj(A[13], A[12], A[11]) == (A[12] & ~D2) - (A[13] & A[11])
 *      (D2 = A[13] ^ A[11]) to a pure bitmask check on ~20..26 bits. A 2-state borrow DP
 *      enumerates minimum-constraint (A[11], A[13]) pairs in cost-increasing order; on hit,
 *      the unconstrained bits of A[12] (~D1 & D2) sweep W[13] & 0xFF == 0x80 while W[14] == 0
 *      solves A[7] linearly in O(1), yielding exact 111-byte FIPS 180-4 padding.
 *   4. Zero-RAM 256-branch bit-sliced inversion of H64(x) = sigma0(x) - x (mod 2^64) solves
 *      eq16, eq17, and eq18 with bit-sliced LSB-to-MSB early-abort pruning on (A[3] & ~A[4]) == 0
 *      (probability (3/4)^64 = 2^-26.56).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread sha384_n19_1block.c -o sha384_n19_1block
 *
 * Usage:
 *   ./sha384_n19_1block --self-test
 *   ./sha384_n19_1block --target <96-hex> [--threads 3] [--seed 1]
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

static const uint64_t SHA384_IV[8] = {
    0xcbbb9d5dc1059ed8ULL, 0x629a292a367cd507ULL,
    0x9159015a3070dd17ULL, 0x152fecd8f70e5939ULL,
    0x67332667ffc00b31ULL, 0x8eb44a8768581511ULL,
    0xdb0c2e0d64f98fa7ULL, 0x47b5481dbefa4fa4ULL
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

static void sha384_hash_steps(const uint8_t *msg, size_t len, int steps, uint64_t out6[6]) {
    uint8_t buf[256];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, len);
    buf[len] = 0x80u;
    size_t nblocks = (len + 17 <= 128) ? 1 : 2;
    uint64_t bitlen = (uint64_t)len * 8ULL;
    size_t total = nblocks * 128;
    for (int i = 0; i < 8; ++i) buf[total - 1 - i] = (uint8_t)(bitlen >> (8 * i));

    uint64_t cv[8];
    memcpy(cv, SHA384_IV, sizeof(cv));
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
    for (int i = 0; i < 6; ++i) out6[i] = cv[i];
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

/* ============================================================================
 * Outer Carry-DP solver for 1-block 111-byte SHA-384 N=19 padding
 * ============================================================================ */

typedef struct {
    int bit;
    int borrow;
    int cost;
    uint64_t a11;
    uint64_t a13;
} DPNode;

typedef struct {
    uint64_t A14, A15, A16, K;
    uint64_t c_rhs_base;
    int suf_min[65][2];
    int max_cost;
    const DPNode *tasks;
    size_t ntasks;
    atomic_size_t *next_task;
    atomic_int *found;
    atomic_uint_fast64_t *leaves;
    uint64_t out_a7, out_a11, out_a12, out_a13;
    bool hit;
} OuterShared;

typedef struct {
    OuterShared *sh;
    int tid;
    uint64_t local_leaves;
} OuterArg;

static bool check_outer_leaf(OuterShared *sh, uint64_t a11, uint64_t a13,
                             uint64_t *out_a7, uint64_t *out_a12) {
    uint64_t A14 = sh->A14, A15 = sh->A15;
    uint64_t M15 = a11 - sh->K;
    uint64_t D1 = A14 ^ a13;
    uint64_t D2 = a13 ^ a11;

    uint64_t rhs_eff = sh->c_rhs_base - maj64(A15, A14, a13)
                       + S0(a11) + a11 + S0(a13) + (a13 & a11);
    uint64_t cmask = D1 | D2;
    uint64_t cwant = M15 & (D1 & (~D2));
    if ((rhs_eff & cmask) != cwant) return false;

    uint64_t a12_base = (rhs_eff & (~D2)) | (M15 & D1);
    uint64_t free_mask = (~D1) & D2;

    uint64_t s0_a13 = S0(a13);
    uint64_t s0_a11 = S0(a11);
    uint64_t s0_a14 = S0(A14);
    uint64_t e15 = ~0ULL;
    uint64_t w13_base = A14 - s0_a13 - (~0ULL) - SHA512_K[13];

    /* Enumerate up to 2048 subsets of free_mask to match W[13] & 0xFF == 0x80 */
    uint64_t sub = free_mask;
    for (int tries = 0; tries < 2048; ++tries) {
        uint64_t a12 = a12_base | sub;
        uint64_t m13_12_11 = maj64(a13, a12, a11);
        uint64_t m14_13_12 = maj64(A14, a13, a12);
        uint64_t e14 = A14 - 1ULL - s0_a13 - m13_12_11;
        uint64_t s1_e14 = S1(e14);
        uint64_t e12 = a12 - s0_a11 - a11;
        uint64_t e13 = a13 - S0(a12) - (a12 | a11);
        uint64_t e11 = A15 - s0_a14 - m14_13_12 - s1_e14 - ch64(e14, e13, e12) - SHA512_K[14];
        uint64_t w13 = w13_base - m13_12_11 - S1(e13) - ch64(e13, e12, e11);
        if ((w13 & 0xFFULL) == 0x80ULL) {
            uint64_t a7 = e11 - a11 - 1ULL;
            /* Double-check exact E[15] == ~0 and W[15] == 888 and W[14] == 0 */
            uint64_t e15_chk = A15 + a11 - s0_a14 - m14_13_12;
            uint64_t w15_chk = sh->A16 - S0(A15) - maj64(A15, A14, a13)
                               - e12 - S1(e15_chk) - ch64(e15_chk, e14, e13) - SHA512_K[15];
            uint64_t w14_chk = A15 - s0_a14 - m14_13_12
                               - e11 - s1_e14 - ch64(e14, e13, e12) - SHA512_K[14];
            if (e15_chk == e15 && w15_chk == 888ULL && w14_chk == 0ULL) {
                *out_a7 = a7;
                *out_a12 = a12;
                return true;
            }
        }
        if (sub == 0ULL) break;
        sub = (sub - 1ULL) & free_mask;
    }
    return false;
}

static void outer_dfs(OuterArg *arg, int bit, int borrow, int cost, uint64_t a11, uint64_t a13) {
    OuterShared *sh = arg->sh;
    if (bit == 64) {
        if (cost != sh->max_cost) return;
        ++arg->local_leaves;
        if ((arg->local_leaves & 0x3FFFULL) == 0ULL) {
            if (atomic_load_explicit(sh->found, memory_order_relaxed)) return;
        }
        uint64_t a7 = 0, a12 = 0;
        if (check_outer_leaf(sh, a11, a13, &a7, &a12)) {
            int expected = 0;
            if (atomic_compare_exchange_strong(sh->found, &expected, 1)) {
                sh->out_a7  = a7;
                sh->out_a11 = a11;
                sh->out_a12 = a12;
                sh->out_a13 = a13;
                sh->hit = true;
            }
        }
        return;
    }

    int a14_b = (int)((sh->A14 >> bit) & 1ULL);
    int k_b   = (int)((sh->K >> bit) & 1ULL);
    uint64_t bitmask = 1ULL << bit;
    int max_c = sh->max_cost;

    /* Try v11 = 1 - a14_b first when m15 == a14_b to generate free (~D1 & D2) bits early! */
    for (int step = 0; step <= 1; ++step) {
        int v11 = (step == 0) ? (1 - a14_b) : a14_b;
        int diff = v11 - k_b - borrow;
        int m15 = diff & 1;
        int nb = (diff < 0) ? 1 : 0;
        uint64_t na11 = v11 ? (a11 | bitmask) : a11;

        if (m15 != a14_b) {
            int nc = cost + 1;
            if (nc + sh->suf_min[bit + 1][nb] <= max_c) {
                uint64_t na13 = m15 ? (a13 | bitmask) : a13;
                outer_dfs(arg, bit + 1, nb, nc, na11, na13);
            }
        } else {
            /* Branch 1: a13 = a14 (cost 0 if v11 == a14 else 1; gives a FREE A[12] bit if v11 != a14!) */
            int nc1 = cost + ((v11 == a14_b) ? 0 : 1);
            if (nc1 + sh->suf_min[bit + 1][nb] <= max_c) {
                uint64_t na13 = a14_b ? (a13 | bitmask) : a13;
                outer_dfs(arg, bit + 1, nb, nc1, na11, na13);
            }
            /* Branch 2: a13 = 1 - a14 (cost 1) */
            int nc2 = cost + 1;
            if (nc2 + sh->suf_min[bit + 1][nb] <= max_c) {
                uint64_t na13 = (1 - a14_b) ? (a13 | bitmask) : a13;
                outer_dfs(arg, bit + 1, nb, nc2, na11, na13);
            }
        }
        if (bit <= 48 && atomic_load_explicit(sh->found, memory_order_relaxed)) return;
    }
}

static void *outer_worker(void *p) {
    OuterArg *arg = (OuterArg *)p;
    OuterShared *sh = arg->sh;
    for (;;) {
        if (atomic_load_explicit(sh->found, memory_order_relaxed)) break;
        size_t idx = atomic_fetch_add_explicit(sh->next_task, 1u, memory_order_relaxed);
        if (idx >= sh->ntasks) break;
        DPNode n = sh->tasks[idx];
        outer_dfs(arg, n.bit, n.borrow, n.cost, n.a11, n.a13);
    }
    atomic_fetch_add_explicit(sh->leaves, arg->local_leaves, memory_order_relaxed);
    return NULL;
}

static bool solve_outer_padding(const uint64_t T[6], int nthreads, uint64_t *out_a7,
                                uint64_t *out_a11, uint64_t *out_a12, uint64_t *out_a13,
                                uint64_t *out_leaves, int *out_min_c, int *out_hit_c) {
    uint64_t A19 = T[0] - SHA384_IV[0];
    uint64_t A18 = T[1] - SHA384_IV[1];
    uint64_t A17 = T[2] - SHA384_IV[2];
    uint64_t A16 = T[3] - SHA384_IV[3];
    uint64_t E19 = T[4] - SHA384_IV[4];
    uint64_t E18 = T[5] - SHA384_IV[5];
    uint64_t A15 = E19 - A19 + S0(A18) + maj64(A18, A17, A16);
    uint64_t A14 = E18 - A18 + S0(A17) + maj64(A17, A16, A15);
    uint64_t K   = (~0ULL) - A15 + S0(A14);

    OuterShared sh;
    memset(&sh, 0, sizeof(sh));
    sh.A14 = A14;
    sh.A15 = A15;
    sh.A16 = A16;
    sh.K   = K;
    sh.c_rhs_base = A16 - S0(A15) - S1(~0ULL) - SHA512_K[15] - 888ULL - A14 + 1ULL;

    /* Precompute exact suffix minimum costs suf_min[bit][borrow] */
    sh.suf_min[64][0] = 0;
    sh.suf_min[64][1] = 0;
    for (int bit = 63; bit >= 0; --bit) {
        int a14_b = (int)((A14 >> bit) & 1ULL);
        int k_b   = (int)((K >> bit) & 1ULL);
        for (int b = 0; b <= 1; ++b) {
            int best = 999;
            for (int v11 = 0; v11 <= 1; ++v11) {
                int diff = v11 - k_b - b;
                int m15 = diff & 1;
                int nb = (diff < 0) ? 1 : 0;
                int step_c = (m15 == a14_b && v11 == a14_b) ? 0 : 1;
                int cand = step_c + sh.suf_min[bit + 1][nb];
                if (cand < best) best = cand;
            }
            sh.suf_min[bit][b] = best;
        }
    }

    int min_c = sh.suf_min[0][0];
    *out_min_c = min_c;
    uint64_t total_leaves = 0;

    for (int max_c = min_c; max_c <= min_c + 10; ++max_c) {
        /* Build frontier of >= 64 nodes for parallel work distribution */
        size_t cap = 4096, cur_n = 1;
        DPNode *cur = (DPNode *)malloc(cap * sizeof(DPNode));
        DPNode *nxt = (DPNode *)malloc(cap * sizeof(DPNode));
        if (!cur || !nxt) { free(cur); free(nxt); return false; }
        cur[0] = (DPNode){0, 0, 0, 0ULL, 0ULL};

        while (cur_n > 0 && cur_n < 256u && cur[0].bit < 64) {
            size_t nxt_n = 0;
            for (size_t i = 0; i < cur_n; ++i) {
                DPNode nd = cur[i];
                int bit = nd.bit;
                int a14_b = (int)((A14 >> bit) & 1ULL);
                int k_b   = (int)((K >> bit) & 1ULL);
                uint64_t bitmask = 1ULL << bit;
                for (int v11 = 0; v11 <= 1; ++v11) {
                    int diff = v11 - k_b - nd.borrow;
                    int m15 = diff & 1;
                    int nb = (diff < 0) ? 1 : 0;
                    uint64_t na11 = v11 ? (nd.a11 | bitmask) : nd.a11;
                    int opts_a13[2], opts_c[2], nopt = 0;
                    if (m15 != a14_b) {
                        opts_a13[0] = m15; opts_c[0] = nd.cost + 1; nopt = 1;
                    } else {
                        opts_a13[0] = a14_b;     opts_c[0] = nd.cost + ((v11 == a14_b) ? 0 : 1);
                        opts_a13[1] = 1 - a14_b; opts_c[1] = nd.cost + 1;
                        nopt = 2;
                    }
                    for (int o = 0; o < nopt; ++o) {
                        if (opts_c[o] + sh.suf_min[bit + 1][nb] <= max_c) {
                            if (nxt_n >= cap) {
                                cap *= 2u;
                                nxt = (DPNode *)realloc(nxt, cap * sizeof(DPNode));
                                cur = (DPNode *)realloc(cur, cap * sizeof(DPNode));
                                if (!nxt || !cur) { free(cur); free(nxt); return false; }
                            }
                            uint64_t na13 = opts_a13[o] ? (nd.a13 | bitmask) : nd.a13;
                            nxt[nxt_n++] = (DPNode){bit + 1, nb, opts_c[o], na11, na13};
                        }
                    }
                }
            }
            DPNode *tmp = cur; cur = nxt; nxt = tmp;
            cur_n = nxt_n;
        }
        free(nxt);

        atomic_size_t next_task = 0;
        atomic_int found = 0;
        atomic_uint_fast64_t leaves = 0;
        sh.max_cost = max_c;
        sh.tasks = cur;
        sh.ntasks = cur_n;
        sh.next_task = &next_task;
        sh.found = &found;
        sh.leaves = &leaves;
        sh.hit = false;

        OuterArg *args = (OuterArg *)calloc((size_t)nthreads, sizeof(OuterArg));
        pthread_t *th = (pthread_t *)calloc((size_t)nthreads, sizeof(pthread_t));
        for (int t = 0; t < nthreads; ++t) {
            args[t].sh = &sh;
            args[t].tid = t;
            pthread_create(&th[t], NULL, outer_worker, &args[t]);
        }
        for (int t = 0; t < nthreads; ++t) pthread_join(th[t], NULL);
        total_leaves += atomic_load(&leaves);
        free(args);
        free(th);
        free(cur);

        if (sh.hit) {
            *out_a7  = sh.out_a7;
            *out_a11 = sh.out_a11;
            *out_a12 = sh.out_a12;
            *out_a13 = sh.out_a13;
            *out_leaves = total_leaves;
            *out_hit_c = max_c;
            return true;
        }
    }
    *out_leaves = total_leaves;
    *out_hit_c = -1;
    return false;
}

/* ============================================================================
 * Inner 0-MB bit-sliced H64 solver for 1-block 111-byte SHA-384 N=19
 * ============================================================================ */

typedef struct {
    uint64_t T[6];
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

static bool n19_prepare(N19Ctx *ctx, const uint64_t T[6], uint64_t a7, uint64_t a11,
                        uint64_t a12, uint64_t a13) {
    memset(ctx, 0, sizeof(*ctx));
    memcpy(ctx->T, T, sizeof(ctx->T));
    uint64_t *A = ctx->A;
    uint64_t *E = ctx->E;

    for (int k = 0; k < 4; ++k) {
        A[3 - k]  = SHA384_IV[k];
        E[3 - k]  = SHA384_IV[4 + k];
        A[22 - k] = T[k] - SHA384_IV[k];
    }
    E[22] = T[4] - SHA384_IV[4];
    E[21] = T[5] - SHA384_IV[5];
    A[18] = E[22] - A[22] + S0(A[21]) + maj64(A[21], A[20], A[19]); /* A[15] */
    A[17] = E[21] - A[21] + S0(A[20]) + maj64(A[20], A[19], A[18]); /* A[14] */

    A[8]  = 0ULL;  /* A[5] */
    A[9]  = 0ULL;  /* A[6] */
    A[10] = a7;    /* A[7] */
    A[11] = 0ULL;  /* A[8] */
    A[12] = 0ULL;  /* A[9] */
    A[13] = ~0ULL; /* A[10] */
    A[14] = a11;   /* A[11] */
    A[15] = a12;   /* A[12] */
    A[16] = a13;   /* A[13] */

    for (int j = 9; j <= 19; ++j) E[j + 3] = calc_E19(A, j);

    uint64_t W13 = calc_W19(A, E, 13);
    uint64_t W14 = calc_W19(A, E, 14);
    uint64_t W15 = calc_W19(A, E, 15);
    uint64_t W16 = calc_W19(A, E, 16);
    uint64_t W17 = calc_W19(A, E, 17);
    uint64_t W18 = calc_W19(A, E, 18);
    if ((W13 & 0xFFULL) != 0x80ULL || W14 != 0ULL || W15 != 888ULL) return false;
    if (E[12] != 0ULL || E[13] != ~0ULL) return false;

    uint64_t E11 = E[14];
    uint64_t C9  = ~0ULL - a7 - SHA512_K[9];
    uint64_t C10 = a11 + 1ULL - a7 - S1(~0ULL) - SHA512_K[10];
    uint64_t C11 = a12 - S0(a11) - a11 + S0(a7) - S1(E11) - E11 - SHA512_K[11];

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

static void *inner_worker(void *arg) {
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
                uint64_t g3 = S0(A3) + m3 + S1(E3) + ch64(E3, E2, E1) + c_g3;
                uint64_t rhs18 = K18 - W2 + g3;

                uint64_t w3s[16];
                int n3 = invert_H64_masked_ones(rhs18, g3, A3, w3s);
                for (int i3 = 0; i3 < n3; ++i3) {
                    uint64_t W3 = w3s[i3];
                    uint64_t A4 = W3 + g3;
                    if (((~A4) & A3) != 0ULL) continue;

                    uint64_t A[23], E[23];
                    memcpy(A, ctx->A, sizeof(A));
                    memcpy(E, ctx->E, sizeof(E));
                    A[4] = A1; A[5] = A2; A[6] = A3; A[7] = A4;
                    for (int j = 1; j <= 8; ++j) E[j + 3] = calc_E19(A, j);

                    uint64_t w[16];
                    for (int i = 0; i < 16; ++i) w[i] = calc_W19(A, E, i);
                    if ((w[13] & 0xFFULL) != 0x80ULL || w[14] != 0ULL || w[15] != 888ULL) continue;

                    uint8_t msg[111];
                    for (int i = 0; i < 14; ++i) {
                        for (int b = 0; b < 8; ++b) {
                            size_t pos = (size_t)i * 8u + (size_t)b;
                            if (pos < 111u) msg[pos] = (uint8_t)(w[i] >> (56 - 8 * b));
                        }
                    }
                    uint64_t chk[6];
                    sha384_hash_steps(msg, 111, 19, chk);
                    if (memcmp(chk, ctx->T, sizeof(chk)) == 0) {
                        int expected = 0;
                        if (atomic_compare_exchange_strong(ctx->found, &expected, 1)) {
                            memcpy(ctx->out_msg, msg, 111);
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

static bool parse_hex_u64s(const char *hex, uint64_t *out, size_t nwords) {
    if (strlen(hex) != nwords * 16u) return false;
    for (size_t i = 0; i < nwords; ++i) {
        uint64_t v = 0;
        for (int j = 0; j < 16; ++j) {
            char c = hex[i * 16u + (size_t)j];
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

static bool self_test(void) {
    /* 1. Official FIPS 180-4 SHA-384("abc") */
    uint64_t d[6];
    sha384_hash_steps((const uint8_t *)"abc", 3, 80, d);
    const uint64_t exp_abc[6] = {
        0xcb00753f45a35e8bULL, 0xb5a03d699ac65007ULL,
        0x272c32ab0eded163ULL, 0x1a8b605a43ff5bedULL,
        0x8086072ba1e7cc23ULL, 0x58baeca134c825a7ULL
    };
    if (memcmp(d, exp_abc, sizeof(d)) != 0) {
        fprintf(stderr, "SELF-TEST FAIL: SHA-384(\"abc\") mismatch\n");
        return false;
    }
    /* 2. Exact H64 inversion check */
    uint64_t x0 = 0x0123456789ABCDEFULL;
    uint64_t y0 = s0(x0) - x0;
    uint64_t sols[16];
    int ns = invert_H64(y0, sols);
    bool found_x0 = false;
    for (int i = 0; i < ns; ++i) {
        if ((s0(sols[i]) - sols[i]) != y0) return false;
        if (sols[i] == x0) found_x0 = true;
    }
    if (!found_x0) {
        fprintf(stderr, "SELF-TEST FAIL: invert_H64 missed known preimage\n");
        return false;
    }
    /* 3. Verify outer Carry-DP solver on zero target (< 0.1 s) */
    uint64_t zero[6] = {0, 0, 0, 0, 0, 0};
    uint64_t a7 = 0, a11 = 0, a12 = 0, a13 = 0, leaves = 0;
    int min_c = 0, hit_c = 0;
    double t0 = wall_sec();
    if (!solve_outer_padding(zero, 2, &a7, &a11, &a12, &a13, &leaves, &min_c, &hit_c)) {
        fprintf(stderr, "SELF-TEST FAIL: outer Carry-DP failed on zero target\n");
        return false;
    }
    N19Ctx ctx;
    if (!n19_prepare(&ctx, zero, a7, a11, a12, a13)) {
        fprintf(stderr, "SELF-TEST FAIL: n19_prepare verification failed\n");
        return false;
    }
    fprintf(stderr,
            "SELF-TEST OK (FIPS 180-4 SHA-384(\"abc\") + H64 + Carry-DP min_c=%d hit_c=%d leaves=%" PRIu64 " in %.4fs)\n",
            min_c, hit_c, leaves, wall_sec() - t0);
    return true;
}

int main(int argc, char **argv) {
    const char *target_hex = NULL;
    int nthreads = 3;
    uint64_t seed = 1ULL;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--self-test") == 0) {
            return self_test() ? 0 : 1;
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 10);
        } else if (!target_hex && argv[i][0] != '-') {
            target_hex = argv[i];
        } else {
            fprintf(stderr, "Usage: %s --self-test | --target <96-hex> [--threads 3] [--seed 1]\n", argv[0]);
            return 1;
        }
    }
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <96-hex> [--threads 3] [--seed 1]\n", argv[0]);
        return 1;
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 64) nthreads = 64;

    uint64_t T[6];
    if (!parse_hex_u64s(target_hex, T, 6)) {
        fprintf(stderr, "Error: target must be exactly 96 hex chars (384 bits)\n");
        return 1;
    }

    double t_start = wall_sec();
    uint64_t a7 = 0, a11 = 0, a12 = 0, a13 = 0, outer_leaves = 0;
    int min_c = 0, hit_c = 0;
    if (!solve_outer_padding(T, nthreads, &a7, &a11, &a12, &a13, &outer_leaves, &min_c, &hit_c)) {
        fprintf(stderr, "Error: outer Carry-DP failed to find padding solution\n");
        return 1;
    }
    double t_outer = wall_sec() - t_start;

    N19Ctx base;
    if (!n19_prepare(&base, T, a7, a11, a12, a13)) {
        fprintf(stderr, "Error: n19_prepare internal verification failed\n");
        return 1;
    }

    atomic_int found = 0;
    atomic_uint_fast64_t tested = 0;
    N19Ctx *ctxs = (N19Ctx *)calloc((size_t)nthreads, sizeof(N19Ctx));
    pthread_t *th = (pthread_t *)calloc((size_t)nthreads, sizeof(pthread_t));
    for (int t = 0; t < nthreads; ++t) {
        ctxs[t] = base;
        ctxs[t].found = &found;
        ctxs[t].tested = &tested;
        ctxs[t].tid = t;
        ctxs[t].seed = seed;
        pthread_create(&th[t], NULL, inner_worker, &ctxs[t]);
    }
    uint8_t msg[111];
    bool ok = false;
    for (int t = 0; t < nthreads; ++t) {
        pthread_join(th[t], NULL);
        if (ctxs[t].hit) {
            memcpy(msg, ctxs[t].out_msg, 111);
            ok = true;
        }
    }
    uint64_t inner_tested = atomic_load(&tested);
    free(ctxs);
    free(th);

    double elapsed = wall_sec() - t_start;
    if (!ok) {
        fprintf(stderr, "No preimage found\n");
        return 1;
    }

    uint64_t verify[6];
    sha384_hash_steps(msg, 111, 19, verify);
    if (memcmp(verify, T, sizeof(verify)) != 0) {
        fprintf(stderr, "Internal error: final verification failed\n");
        return 1;
    }

    printf("TARGET=");
    for (int i = 0; i < 6; ++i) printf("%016" PRIx64, T[i]);
    printf("\nMSG_HEX=");
    for (int i = 0; i < 111; ++i) printf("%02x", msg[i]);
    printf("\nOUTER_S=%.4f MIN_C=%d HIT_C=%d OUTER_LEAVES=%" PRIu64 " INNER_TESTED=%" PRIu64 " TOTAL_S=%.4f THREADS=%d\n",
           t_outer, min_c, hit_c, outer_leaves, inner_tested, elapsed, nthreads);
    return 0;
}
