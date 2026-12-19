/*
 * ripemd128_1blk_padded_n14.c — Standalone CPU solver for 1-block (55-byte)
 * padded 14-step-per-branch (28/128 total steps) RIPEMD-128 preimages for
 * arbitrary 128-bit targets.
 *
 * Algebraic construction (100% target-independent):
 *   Left branch L_0..L_13 (f = XOR), Right branch R_0..R_13 (f = G).
 *   Bindings (9):
 *     R0 = 0, R2 = 0, R3 = ~0, R5 = 0, R6 = 0, R7 = ~0, R10 = 0,
 *     L1 = ~0, L9 = L8.
 *   Padding satisfaction (L = 55 bytes, bit length 440):
 *     M14 = 440 fixes R1 (constant); M15 = 0 fixes R9 = -KR0 = 0xaf5d741a.
 *     M0, M1, M2, M4, M5, M6, M7, M11, L0, L2 are all fixed constants.
 *   For every outer choice of free L3 (via free M3):
 *     L4..L7, L10 (from L11=T1), R13, M10, R11, L12 (via free M12) resolve
 *     explicitly.
 *   In step R11, G(0, R9, R8) = R9 & ~R8 depends only on the 18 bits where
 *   R9 = 1. Enumerating the 2^18 submasks fixes M8, L8=L9, M9, R4, leaving a
 *   single 1x1 congruence in R8 modulo N = 2^32 - 1:
 *     (2^25 + 2^7) * R8 ≡ D + 2^25*T3 - 2^7*C12 + nu (mod N),
 *   with gcd(2^25 + 2^7, N) = 5 and exactly 8 carry-noise values (100% cover).
 *   Lifting modulo N/5 yields R8 candidates checked against (R8 & R9) == r8_hi,
 *   exact M13 equality, and (M13 >> 24) == 0x80 (~2^26 work, sub-second CPU).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread ripemd128_1blk_padded_n14.c -o ripemd128_1blk_padded_n14
 *
 * Usage:
 *   ./ripemd128_1blk_padded_n14 --self-test
 *   ./ripemd128_1blk_padded_n14 --target <32-hex-digest> [--threads 3] [--seed 0]
 */
#define _POSIX_C_SOURCE 200809L
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const uint32_t RMD_IV[4] = {
    0x67452301u, 0xefcdab89u, 0x98badcfeu, 0x10325476u
};
static const int RL[64] = {
    0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,
    7,4,13,1,10,6,15,3,12,0,9,5,2,14,11,8,
    3,10,14,4,9,15,8,1,2,7,0,6,13,11,5,12,
    1,9,11,10,0,8,12,4,13,3,7,15,14,5,6,2
};
static const int RR[64] = {
    5,14,7,0,9,2,11,4,13,6,15,8,1,10,3,12,
    6,11,3,7,0,13,5,10,14,15,8,12,4,9,1,2,
    15,5,1,3,7,14,6,9,11,8,12,2,10,0,4,13,
    8,6,4,1,3,11,15,0,5,12,2,13,9,7,10,14
};
static const int SL[64] = {
    11,14,15,12,5,8,7,9,11,13,14,15,6,7,9,8,
    7,6,8,13,11,9,7,15,7,12,15,9,11,7,13,12,
    11,13,6,7,14,9,13,15,14,8,13,6,5,12,7,5,
    11,12,14,15,14,15,9,8,9,14,5,6,8,6,5,12
};
static const int SR[64] = {
    8,9,9,11,13,15,15,5,7,7,8,11,14,14,12,6,
    9,13,15,7,12,8,9,11,7,7,12,7,6,15,13,11,
    9,7,15,11,8,6,6,14,12,13,5,14,13,13,7,5,
    15,5,8,11,14,14,6,14,6,9,12,9,12,5,15,8
};
static const uint32_t KL[4] = { 0x00000000u, 0x5a827999u, 0x6ed9eba1u, 0x8f1bbcdcu };
static const uint32_t KR[4] = { 0x50a28be6u, 0x5c4dd124u, 0x6d703ef3u, 0x00000000u };

static inline uint32_t rotl32(uint32_t x, int s) { return (x << s) | (x >> (32 - s)); }
static inline uint32_t rotr32(uint32_t x, int s) { return (x >> s) | (x << (32 - s)); }
static inline uint32_t f_rmd(int rnd, uint32_t x, uint32_t y, uint32_t z) {
    if (rnd == 0) return x ^ y ^ z;
    if (rnd == 1) return (x & y) | (~x & z);
    if (rnd == 2) return (x | ~y) ^ z;
    return (x & z) | (y & ~z);
}

static void ripemd128_padded_n(const uint8_t *msg, size_t len, int steps, uint8_t digest[16]) {
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, len);
    buf[len] = 0x80u;
    size_t nblk = (len < 56) ? 1 : 2;
    uint64_t bitlen = (uint64_t)len * 8u;
    size_t off = nblk * 64 - 8;
    for (int i = 0; i < 8; i++) buf[off + i] = (uint8_t)(bitlen >> (8 * i));

    uint32_t h0 = RMD_IV[0], h1 = RMD_IV[1], h2 = RMD_IV[2], h3 = RMD_IV[3];
    int n = steps < 64 ? steps : 64;
    for (size_t blk = 0; blk < nblk; blk++) {
        uint32_t m[16];
        for (int j = 0; j < 16; j++) {
            size_t p = blk * 64 + (size_t)j * 4;
            m[j] = (uint32_t)buf[p] | ((uint32_t)buf[p + 1] << 8)
                 | ((uint32_t)buf[p + 2] << 16) | ((uint32_t)buf[p + 3] << 24);
        }
        uint32_t a = h0, b = h1, c = h2, d = h3;
        uint32_t aa = h0, bb = h1, cc = h2, dd = h3;
        for (int i = 0; i < n; i++) {
            int rnd = i >> 4;
            uint32_t t = rotl32(a + f_rmd(rnd, b, c, d) + m[RL[i]] + KL[rnd], SL[i]);
            a = d; d = c; c = b; b = t;
            uint32_t tt = rotl32(aa + f_rmd(3 - rnd, bb, cc, dd) + m[RR[i]] + KR[rnd], SR[i]);
            aa = dd; dd = cc; cc = bb; bb = tt;
        }
        uint32_t nh0 = h1 + c + dd;
        uint32_t nh1 = h2 + d + aa;
        uint32_t nh2 = h3 + a + bb;
        uint32_t nh3 = h0 + b + cc;
        h0 = nh0; h1 = nh1; h2 = nh2; h3 = nh3;
    }
    uint32_t out[4] = { h0, h1, h2, h3 };
    for (int i = 0; i < 4; i++) {
        digest[4 * i + 0] = (uint8_t)(out[i]);
        digest[4 * i + 1] = (uint8_t)(out[i] >> 8);
        digest[4 * i + 2] = (uint8_t)(out[i] >> 16);
        digest[4 * i + 3] = (uint8_t)(out[i] >> 24);
    }
}

/* Arithmetic mod N = 2^32 - 1 and mod N5 = N / 5 = 0x33333333 */
#define MOD_N  0xFFFFFFFFull
#define MOD_N5 0x33333333ull
static inline uint32_t foldN(uint64_t x) {
    x = (x & MOD_N) + (x >> 32);
    x = (x & MOD_N) + (x >> 32);
    return (x == MOD_N) ? 0u : (uint32_t)x;
}
static inline uint32_t addN(uint32_t a, uint32_t b) {
    uint64_t s = (uint64_t)a + b;
    s = (s & MOD_N) + (s >> 32);
    return (s == MOD_N) ? 0u : (uint32_t)s;
}
static inline uint32_t subN(uint32_t a, uint32_t b) {
    return addN(a, (uint32_t)(MOD_N - b));
}
static inline uint32_t mulN(uint32_t a, uint32_t b) {
    return foldN((uint64_t)a * b);
}

static uint64_t modinv64(uint64_t a, uint64_t m) {
    int64_t t = 0, nt = 1, r = (int64_t)m, nr = (int64_t)(a % m);
    while (nr != 0) {
        int64_t q = r / nr;
        int64_t tmp = t - q * nt; t = nt; nt = tmp;
        tmp = r - q * nr; r = nr; nr = tmp;
    }
    if (r != 1) return 0;
    if (t < 0) t += (int64_t)m;
    return (uint64_t)t;
}

/* All 8 exact carry-noise values for rotr(R8,7) - rotr(T3 - rotl(R8+C12,14), 7) */
static const uint32_t NU8[8] = {
    0xfe000000u, 0x00000000u, 0xfdffffffu, 0xffffff7fu,
    0xfdffff7fu, 0xffffff80u, 0x00000001u, 0xfdffff80u
};

typedef struct {
    uint32_t H[4];
    uint32_t T0, T1, T2, T3;
    uint32_t R1, R9;
    uint32_t M0, M1, M2, M4, M5, M6, M7, M11;
    uint32_t L0, L2;
    uint32_t t3_rot25_N;     /* (2^25 * T3) mod N */
    uint32_t inv_lam5;       /* ((2^25 + 2^7)/5)^-1 mod N5 */
    uint32_t nu_by_r5[5][4]; /* nu values grouped by nu % 5 */
    int nu_cnt[5];
    uint32_t submasks[1u << 18];
} Ctx14;

static void init_ctx14(Ctx14 *ctx, const uint32_t H[4]) {
    for (int i = 0; i < 4; i++) ctx->H[i] = H[i];
    ctx->T0 = H[0] - RMD_IV[1];
    ctx->T1 = H[1] - RMD_IV[2];
    ctx->T2 = H[2] - RMD_IV[3];
    ctx->T3 = H[3] - RMD_IV[0];

    const uint32_t M = 0xFFFFFFFFu;
    const uint32_t KR0 = KR[0];
    uint32_t r1 = rotl32(RMD_IV[3] + f_rmd(3, 0u, RMD_IV[1], RMD_IV[2]) + 440u + KR0, SR[1]);
    uint32_t r9 = 0u - KR0;
    ctx->R1 = r1;
    ctx->R9 = r9;

    ctx->M5  = rotr32(0u, SR[0]) - RMD_IV[0] - f_rmd(3, RMD_IV[1], RMD_IV[2], RMD_IV[3]) - KR0;
    ctx->M7  = rotr32(0u, SR[2]) - RMD_IV[2] - f_rmd(3, r1, 0u, RMD_IV[1]) - KR0;
    ctx->M0  = rotr32(M,  SR[3]) - RMD_IV[1] - r1 - KR0;
    ctx->M2  = rotr32(0u, SR[5]) - r1 - M - KR0;
    ctx->M11 = rotr32(0u, SR[6]) - KR0;
    ctx->M4  = rotr32(M,  SR[7]) - M - KR0;
    ctx->M6  = rotr32(r9, SR[9]) - M - KR0;

    ctx->L0 = rotl32(RMD_IV[0] + (RMD_IV[1] ^ RMD_IV[2] ^ RMD_IV[3]) + ctx->M0, SL[0]);
    ctx->M1 = rotr32(M, SL[1]) - RMD_IV[3] - (ctx->L0 ^ RMD_IV[1] ^ RMD_IV[2]);
    ctx->L2 = rotl32(RMD_IV[2] + (M ^ ctx->L0 ^ RMD_IV[1]) + ctx->M2, SL[2]);

    ctx->t3_rot25_N = mulN(1u << 25, foldN(ctx->T3));
    uint64_t lam = ((1ull << 25) + (1ull << 7)) % MOD_N;
    ctx->inv_lam5 = (uint32_t)modinv64(lam / 5ull, MOD_N5);

    memset(ctx->nu_cnt, 0, sizeof(ctx->nu_cnt));
    for (int i = 0; i < 8; i++) {
        int r5 = (int)(NU8[i] % 5u);
        ctx->nu_by_r5[r5][ctx->nu_cnt[r5]++] = NU8[i];
    }

    /* Precompute bit-scatter table for all 2^18 submasks of R9 (popcount(R9) == 18) */
    int bits[32], nb = 0;
    for (int b = 0; b < 32; b++) if ((r9 >> b) & 1u) bits[nb++] = b;
    for (uint32_t idx = 0; idx < (1u << 18); idx++) {
        uint32_t mask = 0;
        for (int b = 0; b < 18; b++) {
            if ((idx >> b) & 1u) mask |= (1u << bits[b]);
        }
        ctx->submasks[idx] = mask;
    }
}

static int verify_and_emit(const Ctx14 *ctx,
                           uint32_t L3, uint32_t L8, uint32_t L10, uint32_t L12,
                           uint32_t M8, uint32_t M9, uint32_t M10, uint32_t M13,
                           uint8_t msg_out[55]) {
    uint32_t M3  = rotr32(L3,  SL[3])  - RMD_IV[1] - (ctx->L2 ^ 0xFFFFFFFFu ^ ctx->L0);
    uint32_t M12 = rotr32(L12, SL[12]) - L8 - (ctx->T1 ^ L10 ^ L8);

    uint32_t W[14] = {
        ctx->M0, ctx->M1, ctx->M2, M3, ctx->M4, ctx->M5, ctx->M6,
        ctx->M7, M8, M9, M10, ctx->M11, M12, M13
    };
    if ((M13 >> 24) != 0x80u) return 0;

    for (int i = 0; i < 13; i++) {
        msg_out[4 * i + 0] = (uint8_t)(W[i]);
        msg_out[4 * i + 1] = (uint8_t)(W[i] >> 8);
        msg_out[4 * i + 2] = (uint8_t)(W[i] >> 16);
        msg_out[4 * i + 3] = (uint8_t)(W[i] >> 24);
    }
    msg_out[52] = (uint8_t)(M13);
    msg_out[53] = (uint8_t)(M13 >> 8);
    msg_out[54] = (uint8_t)(M13 >> 16);

    uint8_t dig[16], want[16];
    ripemd128_padded_n(msg_out, 55, 14, dig);
    for (int i = 0; i < 4; i++) {
        want[4 * i + 0] = (uint8_t)(ctx->H[i]);
        want[4 * i + 1] = (uint8_t)(ctx->H[i] >> 8);
        want[4 * i + 2] = (uint8_t)(ctx->H[i] >> 16);
        want[4 * i + 3] = (uint8_t)(ctx->H[i] >> 24);
    }
    return memcmp(dig, want, 16) == 0;
}

typedef struct {
    const Ctx14 *ctx;
    int tid;
    int nthreads;
    uint32_t seed;
    atomic_int *found;
    atomic_uint_fast64_t *trials;
    pthread_mutex_t *mu;
    uint8_t *msg_out;
    uint32_t *hit_l3;
} WorkerArg;

static void *worker_fn(void *argp) {
    WorkerArg *wa = (WorkerArg *)argp;
    const Ctx14 *ctx = wa->ctx;
    const uint32_t M = 0xFFFFFFFFu;
    const uint32_t KR0 = KR[0];
    const uint32_t R9 = ctx->R9;
    const uint32_t inv5 = ctx->inv_lam5;
    const uint32_t c_r4 = ctx->R1 + KR0;
    const uint32_t kr_m = KR0;
    uint8_t local_msg[55];
    uint64_t local_trials = 0;

    uint32_t l3 = wa->seed * 0x9e3779b9u + (uint32_t)wa->tid * 0x45d9f3bu;
    const uint32_t step = (uint32_t)wa->nthreads * 0x9e3779b9u | 1u;

    for (;;) {
        if (atomic_load_explicit(wa->found, memory_order_relaxed)) break;

        uint32_t L4 = rotl32(ctx->L0 + (l3 ^ ctx->L2 ^ M) + ctx->M4, SL[4]);
        uint32_t L5 = rotl32(M + (L4 ^ l3 ^ ctx->L2) + ctx->M5, SL[5]);
        uint32_t L6 = rotl32(ctx->L2 + (L5 ^ L4 ^ l3) + ctx->M6, SL[6]);
        uint32_t L7 = rotl32(l3 + (L6 ^ L5 ^ L4) + ctx->M7, SL[7]);

        uint32_t L10 = rotr32(ctx->T1, SL[11]) - L7 - ctx->M11;
        uint32_t R13 = ctx->T2 - L10;
        uint32_t M10 = rotr32(L10, SL[10]) - L6 - L7;
        uint32_t R11 = rotr32(R13, SR[13]) - R9 - M10 - KR0;
        uint32_t L12 = ctx->T0 - R11;

        uint32_t c_m8 = rotr32(R11, SR[11]) - M - KR0;
        uint32_t c_l8 = L4 + (L7 ^ L6 ^ L5);
        uint32_t L76  = L7 ^ L6;
        uint32_t L121110 = L12 ^ ctx->T1 ^ L10;
        uint32_t C12 = (R11 & R9) + ctx->M1 + KR0;
        uint32_t rhs_base = subN(ctx->t3_rot25_N, mulN(1u << 7, foldN(C12)));

        for (uint32_t idx = 0; idx < (1u << 18); idx++) {
            if ((idx & 0x3FFFu) == 0u && atomic_load_explicit(wa->found, memory_order_relaxed))
                goto done;
            local_trials++;

            uint32_t sub = ctx->submasks[idx];
            uint32_t r8_hi = R9 ^ sub;
            uint32_t M8 = c_m8 - sub;
            uint32_t L8 = rotl32(c_l8 + M8, SL[8]);
            uint32_t M9 = rotr32(L8, SL[9]) - L5 - (L8 ^ L76);
            uint32_t R4 = rotl32(c_r4 + M9, SR[4]);

            uint32_t CR = R4 + kr_m;
            uint32_t CL = L8 + L121110;
            uint32_t D  = CR - CL;

            uint32_t rhs = addN(foldN(D), rhs_base);
            int r5 = (int)(rhs % 5u);
            int nc = ctx->nu_cnt[r5];
            for (int j = 0; j < nc; j++) {
                uint32_t diff = subN(rhs, ctx->nu_by_r5[r5][j]);
                uint32_t q5 = diff / 5u;
                uint32_t x0 = (uint32_t)(((uint64_t)q5 * inv5) % MOD_N5);
                for (uint32_t k = 0; k < 5u; k++) {
                    uint32_t r8 = x0 + k * (uint32_t)MOD_N5;
                    if ((r8 & R9) != r8_hi) continue;
                    uint32_t m13_r = rotr32(r8, SR[8]) - CR;
                    if ((m13_r >> 24) != 0x80u) continue;
                    uint32_t r12 = rotl32(r8 + C12, SR[12]);
                    uint32_t m13_l = rotr32(ctx->T3 - r12, SL[13]) - CL;
                    if (m13_r != m13_l) continue;
                    if (verify_and_emit(ctx, l3, L8, L10, L12, M8, M9, M10, m13_r, local_msg)) {
                        pthread_mutex_lock(wa->mu);
                        if (!atomic_load(wa->found)) {
                            memcpy(wa->msg_out, local_msg, 55);
                            *wa->hit_l3 = l3;
                            atomic_store(wa->found, 1);
                        }
                        pthread_mutex_unlock(wa->mu);
                        goto done;
                    }
                }
            }
        }
        l3 += step;
    }

done:
    atomic_fetch_add(wa->trials, local_trials);
    return NULL;
}

static int parse_hex16(const char *hex, uint32_t H[4]) {
    if (strlen(hex) != 32) return 0;
    uint8_t b[16];
    for (int i = 0; i < 16; i++) {
        unsigned v;
        if (sscanf(hex + 2 * i, "%2x", &v) != 1) return 0;
        b[i] = (uint8_t)v;
    }
    for (int i = 0; i < 4; i++) {
        H[i] = (uint32_t)b[4 * i] | ((uint32_t)b[4 * i + 1] << 8)
             | ((uint32_t)b[4 * i + 2] << 16) | ((uint32_t)b[4 * i + 3] << 24);
    }
    return 1;
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int self_test(void) {
    static const struct { const char *msg; const char *hex; } vecs[] = {
        { "", "cdf26213a150dc3ecb610f18f6b38b46" },
        { "a", "86be7afa339d0fc7cfc785e72f578d33" },
        { "abc", "c14a12199c66e4ba84636b0f69144c77" },
        { "message digest", "9e327b3d6e523062afc1132d7df9d1b8" },
        { "abcdefghijklmnopqrstuvwxyz", "fd2aa607f71dc8f510714922b371834e" },
        { "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq", "a1aa0689d0fafa2ddc22e88b49133a06" },
        { "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789", "d1e959eb179c911faea4624c60c5c702" }
    };
    for (size_t i = 0; i < sizeof(vecs) / sizeof(vecs[0]); i++) {
        uint8_t dig[16];
        char got[33];
        ripemd128_padded_n((const uint8_t *)vecs[i].msg, strlen(vecs[i].msg), 64, dig);
        for (int j = 0; j < 16; j++) snprintf(got + 2 * j, 3, "%02x", dig[j]);
        if (strcmp(got, vecs[i].hex) != 0) {
            fprintf(stderr, "SELF-TEST FAIL: vector '%s' got %s want %s\n", vecs[i].msg, got, vecs[i].hex);
            return 1;
        }
    }
    printf("SELF-TEST PASS (RIPEMD-128 full 64-step 7/7 official vectors)\n");
    return 0;
}

int main(int argc, char **argv) {
    const char *target_hex = NULL;
    int nthreads = 3;
    uint32_t seed = 0;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) return self_test();
        else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) nthreads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) seed = (uint32_t)strtoul(argv[++i], NULL, 0);
    }
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <32-hex> [--threads T] [--seed S]\n", argv[0]);
        return 2;
    }
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 64) nthreads = 64;

    uint32_t H[4];
    if (!parse_hex16(target_hex, H)) {
        fprintf(stderr, "Invalid 32-hex target: %s\n", target_hex);
        return 2;
    }

    Ctx14 *ctx = malloc(sizeof(Ctx14));
    if (!ctx) return 1;
    init_ctx14(ctx, H);

    double t0 = now_sec();
    atomic_int found = 0;
    atomic_uint_fast64_t trials = 0;
    pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
    uint8_t msg_out[55];
    uint32_t hit_l3 = 0;

    pthread_t th[64];
    WorkerArg args[64];
    for (int t = 0; t < nthreads; t++) {
        args[t].ctx = ctx;
        args[t].tid = t;
        args[t].nthreads = nthreads;
        args[t].seed = seed;
        args[t].found = &found;
        args[t].trials = &trials;
        args[t].mu = &mu;
        args[t].msg_out = msg_out;
        args[t].hit_l3 = &hit_l3;
        pthread_create(&th[t], NULL, worker_fn, &args[t]);
    }
    for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);
    pthread_mutex_destroy(&mu);
    free(ctx);

    double el = now_sec() - t0;
    uint64_t tr = atomic_load(&trials);

    uint8_t d14[16], d13[16], d15[16], dflip[16], flipped[55];
    ripemd128_padded_n(msg_out, 55, 14, d14);
    ripemd128_padded_n(msg_out, 55, 13, d13);
    ripemd128_padded_n(msg_out, 55, 15, d15);
    memcpy(flipped, msg_out, 55);
    flipped[0] ^= 1u;
    ripemd128_padded_n(flipped, 55, 14, dflip);

    printf("HIT target=%s l3=%08x time=%.3fs threads=%d trials=%llu rate=%.1fM/s\n",
           target_hex, hit_l3, el, nthreads, (unsigned long long)tr, (double)tr / (el * 1e6));
    printf("MESSAGE_HEX=");
    for (int i = 0; i < 55; i++) printf("%02x", msg_out[i]);
    printf("\n");
    printf("CONTROLS n13_diff=%d n15_diff=%d flip_diff=%d\n",
           memcmp(d13, d14, 16) != 0, memcmp(d15, d14, 16) != 0, memcmp(dflip, d14, 16) != 0);
    return 0;
}
