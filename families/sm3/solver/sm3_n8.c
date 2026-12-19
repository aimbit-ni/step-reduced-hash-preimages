/*
 * Standalone C11 preimage solver for 8-step GB/T 32905-2016 (ISO/IEC 10118-3) SM3
 * (1-block padded full hash, 48 bytes, standard IV, exact big-endian Merkle-Damgard padding).
 *
 * Method (single 2^32 phase, < 1 KB RAM, zero external dependencies):
 *   Canonical two-register parameterization (A[-3..8], E[-3..8]) where
 *     IV    = (A[0], A[-1], ROTL(A[-2],9), ROTL(A[-3],9), E[0], E[-1], ROTL(E[-2],19), ROTL(E[-3],19)),
 *     T^IV  = (A[8], A[7],  ROTL(A[6],9),  ROTL(A[5],9),  E[8], E[7],  ROTL(E[6],19),  ROTL(E[5],19)).
 *   For steps 0..7, FF_0(X,Y,Z) = GG_0(X,Y,Z) = X ^ Y ^ Z, and P0(X) = X ^ R9(X) ^ R17(X) is inverted
 *   exactly by P0^{-1}(X) = XOR_{r in {0,2,3,9,11,17,18,19,27}} ROTL(X, r).
 *   Fixing outer (E[1..4]) fixes W[0], W[5], W[6], W[7] identically. Sweeping A[4] across 2^32
 *   resolves A[1] (L0), A[2] (L1), and A[3] (L2) in O(1) exact steps, leaving only the single
 *   32-bit fixed-point check A[4]_chk == A[4] (L3). Words W[8..11] follow in O(1) from W'[4..7],
 *   covering all 48 bytes of the message (every message bit is active), while W[12..15] carry
 *   exact 48-byte GB/T 32905-2016 padding (W[12] = 0x80000000, W[13] = 0, W[14] = 0, W[15] = 384).
 *
 * Build:
 *   cc -O3 -std=c11 -Wall -Wextra -Wpedantic -pthread sm3_n8.c -o sm3_n8
 *
 * Usage:
 *   ./sm3_n8 --self-test
 *   ./sm3_n8 <64-hex-target> [--threads T] [--seed S]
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

static const uint32_t SM3_IV[8] = {
    0x7380166Fu, 0x4914B2B9u, 0x172442D7u, 0xDA8A0600u,
    0xA96F30BCu, 0x163138AAu, 0xE38DEE4Du, 0xB0FB0E4Eu
};

static const uint32_t T0_CONST = 0x79CC4519u;
static const uint32_t T1_CONST = 0x7A879D8Au;

static inline uint32_t rotl32(uint32_t x, unsigned n) {
    n &= 31u;
    if (n == 0u) return x;
    return (x << n) | (x >> (32u - n));
}

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    n &= 31u;
    if (n == 0u) return x;
    return (x >> n) | (x << (32u - n));
}

static inline uint32_t p0(uint32_t x) {
    return x ^ rotl32(x, 9u) ^ rotl32(x, 17u);
}

static inline uint32_t p1(uint32_t x) {
    return x ^ rotl32(x, 15u) ^ rotl32(x, 23u);
}

static inline uint32_t p0_inv(uint32_t x) {
    return x ^ rotl32(x, 2u) ^ rotl32(x, 3u) ^ rotl32(x, 9u) ^ rotl32(x, 11u) ^
           rotl32(x, 17u) ^ rotl32(x, 18u) ^ rotl32(x, 19u) ^ rotl32(x, 27u);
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

static void sm3_compress_steps(const uint32_t cv[8], const uint32_t w16[16], int steps, uint32_t out[8]) {
    uint32_t W[68];
    for (int i = 0; i < 16; i++) W[i] = w16[i];
    int need_w = (steps + 4 > 16) ? (steps + 4) : 16;
    for (int j = 16; j < need_w; j++) {
        W[j] = p1(W[j - 16] ^ W[j - 9] ^ rotl32(W[j - 3], 15u)) ^ rotl32(W[j - 13], 7u) ^ W[j - 6];
    }
    uint32_t A = cv[0], B = cv[1], C = cv[2], D = cv[3];
    uint32_t E = cv[4], F = cv[5], G = cv[6], H = cv[7];
    for (int j = 0; j < steps; j++) {
        uint32_t Tj = (j < 16) ? T0_CONST : T1_CONST;
        uint32_t a12 = rotl32(A, 12u);
        uint32_t ss1 = rotl32(a12 + E + rotl32(Tj, (unsigned)j), 7u);
        uint32_t ss2 = ss1 ^ a12;
        uint32_t ff, gg;
        if (j < 16) {
            ff = A ^ B ^ C;
            gg = E ^ F ^ G;
        } else {
            ff = (A & B) | (A & C) | (B & C);
            gg = (E & F) | ((~E) & G);
        }
        uint32_t tt1 = ff + D + ss2 + (W[j] ^ W[j + 4]);
        uint32_t tt2 = gg + H + ss1 + W[j];
        D = C;
        C = rotl32(B, 9u);
        B = A;
        A = tt1;
        H = G;
        G = rotl32(F, 19u);
        F = E;
        E = p0(tt2);
    }
    out[0] = cv[0] ^ A;
    out[1] = cv[1] ^ B;
    out[2] = cv[2] ^ C;
    out[3] = cv[3] ^ D;
    out[4] = cv[4] ^ E;
    out[5] = cv[5] ^ F;
    out[6] = cv[6] ^ G;
    out[7] = cv[7] ^ H;
}

static void sm3_full_hash_steps(const uint8_t *msg, size_t len, int steps, uint32_t out[8]) {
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
    memcpy(cv, SM3_IV, sizeof(cv));
    for (size_t b = 0; b < nblocks; b++) {
        uint32_t w[16];
        for (int i = 0; i < 16; i++) {
            size_t off = b * 64 + (size_t)i * 4;
            w[i] = ((uint32_t)buf[off] << 24) | ((uint32_t)buf[off + 1] << 16) |
                   ((uint32_t)buf[off + 2] << 8) | (uint32_t)buf[off + 3];
        }
        uint32_t nxt[8];
        sm3_compress_steps(cv, w, steps, nxt);
        memcpy(cv, nxt, sizeof(cv));
    }
    memcpy(out, cv, sizeof(cv));
}

typedef struct {
    uint32_t T[8];
    uint32_t A[12]; /* A[k + 3] = A_k for k in -3..8 */
    uint32_t E[12]; /* E[k + 3] = E_k for k in -3..8 */
    uint32_t W0, W5, W6, W7;
    uint32_t c_W1, c_W2, c_W3, c_W4;
    uint32_t c_A1, c_A2, c_A3, c_A4;
    uint32_t d1, d2, d3, d4;
    uint32_t k1, r9_A0;
    atomic_int *found;
    atomic_uint_fast64_t *tested;
    int tid, nthreads;
    uint32_t out_w[16];
    bool hit;
} SolveCtx;

static inline uint32_t ss1_step(uint32_t aj, uint32_t ej, unsigned j) {
    return rotl32(rotl32(aj, 12u) + ej + rotl32(T0_CONST, j), 7u);
}

static void prepare_ctx(SolveCtx *ctx, const uint32_t T[8], const uint32_t e14[4]) {
    memcpy(ctx->T, T, sizeof(ctx->T));
    uint32_t *A = ctx->A;
    uint32_t *E = ctx->E;
    /* Index offset +3: A[0]=A_{-3}, ..., A[3]=A_0, ..., A[11]=A_8 */
    A[3] = SM3_IV[0];
    A[2] = SM3_IV[1];
    A[1] = rotr32(SM3_IV[2], 9u);
    A[0] = rotr32(SM3_IV[3], 9u);
    E[3] = SM3_IV[4];
    E[2] = SM3_IV[5];
    E[1] = rotr32(SM3_IV[6], 19u);
    E[0] = rotr32(SM3_IV[7], 19u);

    A[11] = T[0] ^ SM3_IV[0];
    A[10] = T[1] ^ SM3_IV[1];
    A[9]  = rotr32(T[2] ^ SM3_IV[2], 9u);
    A[8]  = rotr32(T[3] ^ SM3_IV[3], 9u);
    E[11] = T[4] ^ SM3_IV[4];
    E[10] = T[5] ^ SM3_IV[5];
    E[9]  = rotr32(T[6] ^ SM3_IV[6], 19u);
    E[8]  = rotr32(T[7] ^ SM3_IV[7], 19u);

    E[4] = e14[0];
    E[5] = e14[1];
    E[6] = e14[2];
    E[7] = e14[3];

    ctx->W0 = p0_inv(E[4]) - (E[3] ^ E[2] ^ rotl32(E[1], 19u)) - rotl32(E[0], 19u) - ss1_step(A[3], E[3], 0u);
    ctx->W5 = p0_inv(E[9]) - (E[8] ^ E[7] ^ rotl32(E[6], 19u)) - rotl32(E[5], 19u) - ss1_step(A[8], E[8], 5u);
    ctx->W6 = p0_inv(E[10]) - (E[9] ^ E[8] ^ rotl32(E[7], 19u)) - rotl32(E[6], 19u) - ss1_step(A[9], E[9], 6u);
    ctx->W7 = p0_inv(E[11]) - (E[10] ^ E[9] ^ rotl32(E[8], 19u)) - rotl32(E[7], 19u) - ss1_step(A[10], E[10], 7u);

    ctx->c_W4 = p0_inv(E[8]) - (E[7] ^ E[6] ^ rotl32(E[5], 19u)) - rotl32(E[4], 19u);
    ctx->c_W1 = p0_inv(E[5]) - (E[4] ^ E[3] ^ rotl32(E[2], 19u)) - rotl32(E[1], 19u);
    ctx->c_W2 = p0_inv(E[6]) - (E[5] ^ E[4] ^ rotl32(E[3], 19u)) - rotl32(E[2], 19u);
    ctx->c_W3 = p0_inv(E[7]) - (E[6] ^ E[5] ^ rotl32(E[4], 19u)) - rotl32(E[3], 19u);

    uint32_t ss1_0 = ss1_step(A[3], E[3], 0u);
    uint32_t ss2_0 = ss1_0 ^ rotl32(A[3], 12u);
    ctx->c_A1 = (A[3] ^ A[2] ^ rotl32(A[1], 9u)) + rotl32(A[0], 9u) + ss2_0;

    ctx->d1 = E[4] + rotl32(T0_CONST, 1u);
    ctx->d2 = E[5] + rotl32(T0_CONST, 2u);
    ctx->d3 = E[6] + rotl32(T0_CONST, 3u);
    ctx->d4 = E[7] + rotl32(T0_CONST, 4u);

    ctx->k1 = A[3] ^ rotl32(A[2], 9u);
    ctx->c_A2 = rotl32(A[1], 9u);
    ctx->r9_A0 = rotl32(A[3], 9u);
    ctx->c_A3 = rotl32(A[2], 9u);
    ctx->c_A4 = ctx->r9_A0;
}

static bool reconstruct_and_verify(const SolveCtx *ctx, uint32_t a1, uint32_t a2, uint32_t a3, uint32_t a4,
                                   uint32_t out_w[16]) {
    uint32_t A[12];
    memcpy(A, ctx->A, sizeof(A));
    A[4] = a1; A[5] = a2; A[6] = a3; A[7] = a4;

    uint32_t W[16];
    W[0] = ctx->W0;
    W[1] = ctx->c_W1 - ss1_step(a1, ctx->E[4], 1u);
    W[2] = ctx->c_W2 - ss1_step(a2, ctx->E[5], 2u);
    W[3] = ctx->c_W3 - ss1_step(a3, ctx->E[6], 3u);
    W[4] = ctx->c_W4 - ss1_step(a4, ctx->E[7], 4u);
    W[5] = ctx->W5;
    W[6] = ctx->W6;
    W[7] = ctx->W7;

    for (unsigned j = 4; j < 8; j++) {
        uint32_t ss1 = ss1_step(A[j + 3], ctx->E[j + 3], j);
        uint32_t ss2 = ss1 ^ rotl32(A[j + 3], 12u);
        uint32_t wp = A[j + 4] - (A[j + 3] ^ A[j + 2] ^ rotl32(A[j + 1], 9u)) - rotl32(A[j], 9u) - ss2;
        W[j + 4] = W[j] ^ wp;
    }
    /* W[12..15] carry exact 48-byte GB/T 32905-2016 padding (all 48 message bytes active in W[0..11]) */
    W[12] = 0x80000000u;
    W[13] = 0u;
    W[14] = 0u;
    W[15] = 384u;

    uint32_t chk[8];
    sm3_compress_steps(SM3_IV, W, 8, chk);
    if (memcmp(chk, ctx->T, sizeof(chk)) == 0) {
        memcpy(out_w, W, sizeof(W));
        return true;
    }
    return false;
}

static void *worker_fn(void *arg) {
    SolveCtx *ctx = (SolveCtx *)arg;
    const uint32_t W0 = ctx->W0;
    const uint32_t W5 = ctx->W5;
    const uint32_t W6 = ctx->W6;
    const uint32_t W7 = ctx->W7;
    const uint32_t c_W1 = ctx->c_W1;
    const uint32_t c_W2 = ctx->c_W2;
    const uint32_t c_W3 = ctx->c_W3;
    const uint32_t c_W4 = ctx->c_W4;
    const uint32_t c_A1 = ctx->c_A1;
    const uint32_t c_A2 = ctx->c_A2;
    const uint32_t c_A3 = ctx->c_A3;
    const uint32_t c_A4 = ctx->c_A4;
    const uint32_t d1 = ctx->d1;
    const uint32_t d2 = ctx->d2;
    const uint32_t d3 = ctx->d3;
    const uint32_t d4 = ctx->d4;
    const uint32_t k1 = ctx->k1;
    const uint32_t r9_A0 = ctx->r9_A0;

    uint64_t total = 1ULL << 32;
    uint64_t chunk = (total + (uint64_t)ctx->nthreads - 1u) / (uint64_t)ctx->nthreads;
    uint64_t lo = (uint64_t)ctx->tid * chunk;
    uint64_t hi = lo + chunk;
    if (hi > total) hi = total;

    uint64_t local_cnt = 0;
    for (uint64_t iter = lo; iter < hi; iter++) {
        if ((local_cnt & 0xFFFFu) == 0u && atomic_load_explicit(ctx->found, memory_order_relaxed)) {
            break;
        }
        uint32_t a4 = (uint32_t)iter;
        uint32_t ss1_4 = rotl32(rotl32(a4, 12u) + d4, 7u);
        uint32_t a1 = c_A1 + (W0 ^ (c_W4 - ss1_4));

        uint32_t r12_a1 = rotl32(a1, 12u);
        uint32_t ss1_1 = rotl32(r12_a1 + d1, 7u);
        uint32_t a2 = (a1 ^ k1) + c_A2 + (ss1_1 ^ r12_a1) + ((c_W1 - ss1_1) ^ W5);

        uint32_t r12_a2 = rotl32(a2, 12u);
        uint32_t ss1_2 = rotl32(r12_a2 + d2, 7u);
        uint32_t a3 = (a2 ^ a1 ^ r9_A0) + c_A3 + (ss1_2 ^ r12_a2) + ((c_W2 - ss1_2) ^ W6);

        uint32_t r12_a3 = rotl32(a3, 12u);
        uint32_t ss1_3 = rotl32(r12_a3 + d3, 7u);
        uint32_t a4_chk = (a3 ^ a2 ^ rotl32(a1, 9u)) + c_A4 + (ss1_3 ^ r12_a3) + ((c_W3 - ss1_3) ^ W7);
        local_cnt++;

        if (a4_chk == a4) {
            uint32_t w_cand[16];
            if (reconstruct_and_verify(ctx, a1, a2, a3, a4, w_cand)) {
                int expected = 0;
                if (atomic_compare_exchange_strong(ctx->found, &expected, 1)) {
                    memcpy(ctx->out_w, w_cand, sizeof(w_cand));
                    ctx->hit = true;
                }
                break;
            }
        }
    }
    atomic_fetch_add_explicit(ctx->tested, local_cnt, memory_order_relaxed);
    return NULL;
}

static bool solve_sm3_n8(const uint32_t T[8], int nthreads, uint64_t *rng,
                         uint32_t out_w[16], uint64_t *out_tested) {
    uint64_t total_tested = 0;
    for (int round = 0; round < 32; round++) {
        uint32_t e14[4];
        for (int i = 0; i < 4; i++) e14[i] = (uint32_t)splitmix64(rng);

        SolveCtx base;
        memset(&base, 0, sizeof(base));
        prepare_ctx(&base, T, e14);

        atomic_int found = 0;
        atomic_uint_fast64_t tested = 0;
        SolveCtx *ctxs = calloc((size_t)nthreads, sizeof(SolveCtx));
        pthread_t *th = calloc((size_t)nthreads, sizeof(pthread_t));
        for (int t = 0; t < nthreads; t++) {
            ctxs[t] = base;
            ctxs[t].found = &found;
            ctxs[t].tested = &tested;
            ctxs[t].tid = t;
            ctxs[t].nthreads = nthreads;
            pthread_create(&th[t], NULL, worker_fn, &ctxs[t]);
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
    /* 1. Official GB/T 32905-2016 SM3("abc") */
    uint32_t d[8];
    sm3_full_hash_steps((const uint8_t *)"abc", 3, 64, d);
    const uint32_t exp1[8] = {
        0x66C7F0F4u, 0x62EEEDD9u, 0xD1F2D46Bu, 0xDC10E4E2u,
        0x4167C487u, 0x5CF2F7A2u, 0x297DA02Bu, 0x8F4BA8E0u
    };
    if (memcmp(d, exp1, sizeof(d)) != 0) {
        fprintf(stderr, "SELF-TEST FAIL: SM3(abc) mismatch\n");
        return false;
    }
    /* 2. Official GB/T 32905-2016 SM3("abcd"*16) */
    uint8_t msg64[64];
    for (int i = 0; i < 16; i++) memcpy(msg64 + i * 4, "abcd", 4);
    sm3_full_hash_steps(msg64, 64, 64, d);
    const uint32_t exp2[8] = {
        0xDEBE9FF9u, 0x2275B8A1u, 0x38604889u, 0xC18E5A4Du,
        0x6FDB70E5u, 0x387E5765u, 0x293DCBA3u, 0x9C0C5732u
    };
    if (memcmp(d, exp2, sizeof(d)) != 0) {
        fprintf(stderr, "SELF-TEST FAIL: SM3(abcd*16) mismatch\n");
        return false;
    }
    /* 3. Verify P0^{-1}(P0(x)) == x and 8-step algebraic identity */
    if (p0_inv(p0(0xCAFEBABEu)) != 0xCAFEBABEu) {
        fprintf(stderr, "SELF-TEST FAIL: P0 inverse mismatch\n");
        return false;
    }
    /* Construct known 55B message, verify exact recovery from its (E[1..4], A[4]) */
    uint8_t m55[55];
    for (int i = 0; i < 55; i++) m55[i] = (uint8_t)i;
    uint32_t tgt[8];
    sm3_full_hash_steps(m55, 55, 8, tgt);
    uint32_t w16[16];
    memset(w16, 0, sizeof(w16));
    uint8_t pad[64];
    memset(pad, 0, sizeof(pad));
    memcpy(pad, m55, 55);
    pad[55] = 0x80u;
    pad[62] = (uint8_t)(440u >> 8);
    pad[63] = (uint8_t)(440u & 0xFFu);
    for (int i = 0; i < 16; i++) {
        w16[i] = ((uint32_t)pad[i * 4] << 24) | ((uint32_t)pad[i * 4 + 1] << 16) |
                 ((uint32_t)pad[i * 4 + 2] << 8) | (uint32_t)pad[i * 4 + 3];
    }
    uint32_t A = SM3_IV[0], B = SM3_IV[1], C = SM3_IV[2], D = SM3_IV[3];
    uint32_t E = SM3_IV[4], F = SM3_IV[5], G = SM3_IV[6], H = SM3_IV[7];
    uint32_t e14[4], a4_true = 0;
    for (int j = 0; j < 4; j++) {
        uint32_t a12 = rotl32(A, 12u);
        uint32_t ss1 = rotl32(a12 + E + rotl32(T0_CONST, (unsigned)j), 7u);
        uint32_t ss2 = ss1 ^ a12;
        uint32_t tt1 = (A ^ B ^ C) + D + ss2 + (w16[j] ^ w16[j + 4]);
        uint32_t tt2 = (E ^ F ^ G) + H + ss1 + w16[j];
        D = C; C = rotl32(B, 9u); B = A; A = tt1;
        H = G; G = rotl32(F, 19u); F = E; E = p0(tt2);
        e14[j] = E;
        if (j == 3) a4_true = A;
    }
    SolveCtx ctx;
    memset(&ctx, 0, sizeof(ctx));
    prepare_ctx(&ctx, tgt, e14);
    uint32_t ss1_4 = rotl32(rotl32(a4_true, 12u) + ctx.d4, 7u);
    uint32_t a1 = ctx.c_A1 + (ctx.W0 ^ (ctx.c_W4 - ss1_4));
    uint32_t r12_a1 = rotl32(a1, 12u);
    uint32_t ss1_1 = rotl32(r12_a1 + ctx.d1, 7u);
    uint32_t a2 = (a1 ^ ctx.k1) + ctx.c_A2 + (ss1_1 ^ r12_a1) + ((ctx.c_W1 - ss1_1) ^ ctx.W5);
    uint32_t r12_a2 = rotl32(a2, 12u);
    uint32_t ss1_2 = rotl32(r12_a2 + ctx.d2, 7u);
    uint32_t a3 = (a2 ^ a1 ^ ctx.r9_A0) + ctx.c_A3 + (ss1_2 ^ r12_a2) + ((ctx.c_W2 - ss1_2) ^ ctx.W6);
    uint32_t r12_a3 = rotl32(a3, 12u);
    uint32_t ss1_3 = rotl32(r12_a3 + ctx.d3, 7u);
    uint32_t a4_chk = (a3 ^ a2 ^ rotl32(a1, 9u)) + ctx.c_A4 + (ss1_3 ^ r12_a3) + ((ctx.c_W3 - ss1_3) ^ ctx.W7);
    uint32_t w_rec[16];
    if (a4_chk != a4_true || !reconstruct_and_verify(&ctx, a1, a2, a3, a4_true, w_rec)) {
        fprintf(stderr, "SELF-TEST FAIL: 8-step algebraic identity mismatch\n");
        return false;
    }
    printf("SELF-TEST PASS: GB/T 32905-2016 SM3(abc), SM3(abcd*16), P0^{-1}, 8-step algebra\n");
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
    uint64_t seed = 0x2026121900000008ULL;
    for (int i = 2; i < argc; i++) {
        if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 0);
        }
    }
    if (nthreads < 1) nthreads = 1;

    uint64_t rng = seed;
    uint32_t w[16];
    uint64_t tested = 0;

    double t0 = wall_seconds();
    if (!solve_sm3_n8(T, nthreads, &rng, w, &tested)) {
        fprintf(stderr, "Solve failed after 32 rounds\n");
        return 1;
    }
    double t1 = wall_seconds();

    uint8_t msg[48];
    for (int i = 0; i < 12; i++) {
        msg[i * 4 + 0] = (uint8_t)(w[i] >> 24);
        msg[i * 4 + 1] = (uint8_t)(w[i] >> 16);
        msg[i * 4 + 2] = (uint8_t)(w[i] >> 8);
        msg[i * 4 + 3] = (uint8_t)(w[i]);
    }

    uint32_t full_out[8];
    sm3_full_hash_steps(msg, 48, 8, full_out);
    if (memcmp(full_out, T, sizeof(full_out)) != 0) {
        fprintf(stderr, "INTERNAL VERIFY ERROR!\n");
        return 1;
    }

    fprintf(stderr, "[SM3 N=8 1-block 48B] solved in %.3fs (%" PRIu64 " candidates, %.2f B/s)\n",
            t1 - t0, tested, (double)tested / ((t1 - t0) * 1e9));
    printf("TARGET=");
    for (int i = 0; i < 8; i++) printf("%08x", T[i]);
    printf("\nMSG48=");
    for (int i = 0; i < 48; i++) printf("%02x", msg[i]);
    printf("\nTIME_S=%.3f\n", t1 - t0);
    return 0;
}
