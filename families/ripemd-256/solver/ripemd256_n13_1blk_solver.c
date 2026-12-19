/*
 * Standalone C11 preimage solver for 13-step 1-block padded (55 B) RIPEMD-256.
 *
 * Algebraic method:
 *   - Uses free R_8 with R_7 = 0, R_6 in [0, 2^16) to guarantee M[13][31:24] == 0x80
 *     for 100% of all R_5 values (zero padding rejection loss).
 *   - Uses Right-branch f3 multiplexer collapse (R_3 = 0, R_4 = ~0) and M[5]
 *     selection maximizing popcount(R_1 & ~R_0) so all words except M[2], M[6],
 *     M[7], M[11], and the 3 unshared left words M[3], M[10], M[12] are decoupled
 *     from both R_2 (restricted to R_1 & ~R_0) and R_5.
 *   - Eliminates L_3 from (step L_4, step L_5) to solve L_5(L_4) in closed form,
 *     and eliminates L_6 ^ L_7 from (step L_8, step L_9) to solve
 *     ROTR(L_8, 11) - (L_8 ^ X(L_4)) == M[8] + L_4 in 2048 operations per L_4.
 *   - For each valid (L_4, L_8) pair, enumerates R_2 over the free subspace
 *     (R_1 & ~R_0) checking only step L_2 (~2^32 total work, ~2-5s on 3T CPU).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread ripemd256_n13_1blk_solver.c -o ripemd256_n13_1blk_solver
 *
 * Usage:
 *   ./ripemd256_n13_1blk_solver --self-test
 *   ./ripemd256_n13_1blk_solver --target <64-hex> [--threads 3] [--seed 0]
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

static const uint32_t RMD256_IV[8] = {
    0x67452301u, 0xEFCDAB89u, 0x98BADCFEu, 0x10325476u,
    0x76543210u, 0xFEDCBA98u, 0x89ABCDEFu, 0x01234567u
};

static const uint8_t RL[13] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12};
static const uint8_t RR[13] = {5, 14, 7, 0, 9, 2, 11, 4, 13, 6, 15, 8, 1};
static const uint8_t SL[13] = {11, 14, 15, 12, 5, 8, 7, 9, 11, 13, 14, 15, 6};
static const uint8_t SR[13] = {8, 9, 9, 11, 13, 15, 15, 5, 7, 7, 8, 11, 14};
static const uint32_t KR0 = 0x50A28BE6u;

static inline uint32_t rotl32(uint32_t x, unsigned n) {
    return (x << n) | (x >> (32u - n));
}

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}

static inline uint32_t f3(uint32_t x, uint32_t y, uint32_t z) {
    return (x & z) | (y & ~z);
}

static inline uint64_t splitmix64(uint64_t *state) {
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static void ripemd256_n13_hash(uint32_t out[8], const uint8_t msg[55]) {
    uint8_t buf[64];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, 55);
    buf[55] = 0x80u;
    uint64_t bitlen = 55u * 8u;
    for (int i = 0; i < 8; ++i) buf[56 + i] = (uint8_t)((bitlen >> (8 * i)) & 0xFFu);

    uint32_t m[16];
    for (int i = 0; i < 16; ++i) {
        m[i] = (uint32_t)buf[4 * i]
             | ((uint32_t)buf[4 * i + 1] << 8)
             | ((uint32_t)buf[4 * i + 2] << 16)
             | ((uint32_t)buf[4 * i + 3] << 24);
    }

    uint32_t al = RMD256_IV[0], bl = RMD256_IV[1], cl = RMD256_IV[2], dl = RMD256_IV[3];
    uint32_t ar = RMD256_IV[4], br = RMD256_IV[5], cr = RMD256_IV[6], dr = RMD256_IV[7];
    for (int s = 0; s < 13; ++s) {
        uint32_t tl = rotl32(al + (bl ^ cl ^ dl) + m[RL[s]], SL[s]);
        al = dl; dl = cl; cl = bl; bl = tl;
        uint32_t tr = rotl32(ar + f3(br, cr, dr) + m[RR[s]] + KR0, SR[s]);
        ar = dr; dr = cr; cr = br; br = tr;
    }
    out[0] = RMD256_IV[0] + al; out[1] = RMD256_IV[1] + bl;
    out[2] = RMD256_IV[2] + cl; out[3] = RMD256_IV[3] + dl;
    out[4] = RMD256_IV[4] + ar; out[5] = RMD256_IV[5] + br;
    out[6] = RMD256_IV[6] + cr; out[7] = RMD256_IV[7] + dr;
}

typedef struct {
    uint32_t target[8];
    uint32_t L_base[17]; /* L[t] at index t+4, t in -4..12 */
    uint32_t R_base[17];
    uint32_t M_fixed[16];
    uint32_t R2_mask;
    int r2_bits;
    uint32_t c_M7;       /* R[-2] + f3(R[1], R[0], R[-1]) + KR0 */
    uint32_t c_M11;      /* ROTR(R[6], 15) - R[4] - KR0 */
    uint32_t c_L7_base;  /* ROTR(L[11], 15) - c_M11 */
    uint32_t L10_xor_L9;
    uint32_t c_L9_base;  /* ROTR(L[9], 13) - M[9] */
    uint32_t C_R9;       /* ROTR(R[9], 7) - f3(R[8], R[7], R[6]) - KR0 */
    uint32_t c_M2_base;  /* R[1] + KR0 */
    uint32_t c_L2_const; /* IV[2] + (L[1] ^ L[0] ^ IV[1]) */
    uint32_t L0, L1, M4, M5, M8;
} instance_t;

static bool build_instance(instance_t *in, const uint32_t target[8], uint64_t seed) {
    memset(in, 0, sizeof(*in));
    memcpy(in->target, target, 32);
    uint64_t rng = seed ^ 0xD1B54A32D192ED03ULL;
    if (rng == 0) rng = 1;

    uint32_t *L = in->L_base + 4;
    uint32_t *R = in->R_base + 4;
    L[-4] = RMD256_IV[0]; L[-3] = RMD256_IV[3]; L[-2] = RMD256_IV[2]; L[-1] = RMD256_IV[1];
    R[-4] = RMD256_IV[4]; R[-3] = RMD256_IV[7]; R[-2] = RMD256_IV[6]; R[-1] = RMD256_IV[5];

    L[9]  = target[0] - RMD256_IV[0];
    L[12] = target[1] - RMD256_IV[1];
    L[11] = target[2] - RMD256_IV[2];
    L[10] = target[3] - RMD256_IV[3];
    R[9]  = target[4] - RMD256_IV[4];
    R[12] = target[5] - RMD256_IV[5];
    R[11] = target[6] - RMD256_IV[6];
    R[10] = target[7] - RMD256_IV[7];

    /* 1. Choose r7 = (k << 24) (only top byte nonzero) and r6 = r7 | r6_lo (same top 16 bits!)
     *    so f3(r7, r6, r5) = r7 | (r6_lo & ~r5) has top 16 bits == r7[31:16] for ALL r5!
     *    Step R_10: f3(R[9], R[8], r7) == c10 - r6 has exact solution R[8] iff ((c10 - r6) & r7) == (R[9] & r7). */
    uint32_t c10 = rotr32(R[10], SR[10]) - KR0;
    bool found_r = false;
    for (uint32_t tries = 0; tries < 2000000u; ++tries) {
        uint32_t k = (uint32_t)splitmix64(&rng) & 0xFFu;
        uint32_t r7 = k << 24;
        uint32_t r6_lo = (uint32_t)splitmix64(&rng) & 0xFFFFu;
        uint32_t r6 = r7 | r6_lo;
        uint32_t need = c10 - r6;
        if ((need & r7) != (R[9] & r7)) continue;
        /* Set R[8] = need on ~r7 bits, and random on r7 bits (even better: choose r8_hi freely on r7 bits!) */
        uint32_t r8 = (need & ~r7) | ((uint32_t)splitmix64(&rng) & r7);
        uint32_t m13_0 = rotr32(r8, SR[8]) - 0xFFFFFFFFu - (r7 | r6_lo) - KR0;
        uint32_t m13_1 = rotr32(r8, SR[8]) - 0xFFFFFFFFu - r7 - KR0;
        if ((m13_0 >> 24) == 0x80u && (m13_1 >> 24) == 0x80u) {
            R[7] = r7;
            R[6] = r6;
            R[8] = r8;
            found_r = true;
            break;
        }
    }
    if (!found_r) return false;

    /* 2. Pick M[5] maximizing popcount(R[1] & ~R[0]) (1M samples takes ~5ms, gives ~20-22 free bits) */
    uint32_t best_m5 = 0;
    int best_pc = -1;
    uint32_t c_r0 = R[-4] + f3(R[-1], R[-2], R[-3]) + KR0;
    for (uint32_t i = 0; i < 1000000u; ++i) {
        uint32_t m5 = (uint32_t)splitmix64(&rng);
        uint32_t r0 = rotl32(c_r0 + m5, SR[0]);
        uint32_t r1 = rotl32(R[-3] + f3(r0, R[-1], R[-2]) + 440u + KR0, SR[1]);
        int pc = __builtin_popcount(r1 & ~r0);
        if (pc > best_pc) {
            best_pc = pc;
            best_m5 = m5;
            if (pc >= 22) break;
        }
    }

    uint32_t *M = in->M_fixed;
    M[14] = 440u;
    M[15] = 0u;
    M[5] = best_m5;
    R[0] = rotl32(c_r0 + M[5], SR[0]);
    R[1] = rotl32(R[-3] + f3(R[0], R[-1], R[-2]) + M[14] + KR0, SR[1]);
    in->R2_mask = R[1] & ~R[0];
    in->r2_bits = __builtin_popcount(in->R2_mask);

    R[3] = 0u;
    R[4] = 0xFFFFFFFFu;
    M[0] = rotr32(R[3], SR[3]) - R[-1] - (R[1] & ~R[0]) - KR0;
    M[9] = rotr32(R[4], SR[4]) - R[0] - KR0;
    M[4] = rotr32(R[7], SR[7]) - R[3] - R[6] - KR0;
    M[8] = rotr32(R[11], SR[11]) - R[7] - f3(R[10], R[9], R[8]) - KR0;
    M[1] = rotr32(R[12], SR[12]) - R[8] - f3(R[11], R[10], R[9]) - KR0;

    L[0] = rotl32(L[-4] + (L[-1] ^ L[-2] ^ L[-3]) + M[0], SL[0]);
    L[1] = rotl32(L[-3] + (L[0]  ^ L[-1] ^ L[-2]) + M[1], SL[1]);

    in->c_M7 = R[-2] + f3(R[1], R[0], R[-1]) + KR0;
    in->c_M11 = rotr32(R[6], SR[6]) - R[4] - KR0;
    in->c_L7_base = rotr32(L[11], SL[11]) - in->c_M11;
    in->L10_xor_L9 = L[10] ^ L[9];
    in->c_L9_base = rotr32(L[9], SL[9]) - M[9];
    in->C_R9 = rotr32(R[9], SR[9]) - f3(R[8], R[7], R[6]) - KR0;
    in->c_M2_base = R[1] + KR0;
    in->c_L2_const = L[-2] + (L[1] ^ L[0] ^ L[-1]);
    in->L0 = L[0];
    in->L1 = L[1];
    in->M4 = M[4];
    in->M5 = M[5];
    in->M8 = M[8];
    return true;
}

typedef struct {
    const instance_t *inst;
    uint64_t rng_seed;
    atomic_int *found;
    uint32_t found_L4, found_L8, found_R2;
    uint64_t r2_checked;
} worker_arg_t;

static void *worker_fn(void *arg_v) {
    worker_arg_t *arg = (worker_arg_t *)arg_v;
    const instance_t *in = arg->inst;
    uint64_t rng = arg->rng_seed;

    const uint32_t L0 = in->L0, L1 = in->L1;
    const uint32_t M4 = in->M4, M5 = in->M5, M8 = in->M8;
    const uint32_t c_L9_base = in->c_L9_base;
    const uint32_t c_L7_base = in->c_L7_base;
    const uint32_t L10_xor_L9 = in->L10_xor_L9;
    const uint32_t c_M7 = in->c_M7;
    const uint32_t C_R9 = in->C_R9;
    const uint32_t c_M2_base = in->c_M2_base;
    const uint32_t c_L2_const = in->c_L2_const;
    const uint32_t R2_mask = in->R2_mask;

    uint64_t r2_cnt = 0;

    while (!atomic_load_explicit(arg->found, memory_order_relaxed)) {
        uint32_t L4 = (uint32_t)splitmix64(&rng);
        uint32_t L5 = rotl32(((rotr32(L4, 5) - M4 - L0) ^ L4 ^ L1) + M5 + L1, 8);
        uint32_t U = c_L9_base - L5;
        uint32_t X = U ^ L5;
        uint32_t Y = M8 + L4;

        /* Solve ROTR(L8, 11) - (L8 ^ X) == Y in 2048 steps */
        uint32_t y_lo11 = Y & 0x7FFu;
        uint32_t x_lo11 = X & 0x7FFu;
        uint32_t y_mid10 = (Y >> 11) & 0x3FFu;
        uint32_t x_mid10 = (X >> 11) & 0x3FFu;

        for (uint32_t lo11 = 0; lo11 < 2048u; ++lo11) {
            uint32_t s0 = y_lo11 + (lo11 ^ x_lo11);
            uint32_t mid11 = s0 & 0x7FFu;
            uint32_t c11 = s0 >> 11;
            uint32_t s1 = y_mid10 + ((mid11 & 0x3FFu) ^ x_mid10) + c11;
            uint32_t hi10 = s1 & 0x3FFu;
            uint32_t L8 = lo11 | (mid11 << 11) | (hi10 << 22);
            if (rotr32(L8, 11) - (L8 ^ X) != Y) continue;

            /* Valid (L4, L5, L8) pair! Enumerate all R2 in R2_mask (~2^20 values) */
            uint32_t L7_0 = c_L7_base - (L10_xor_L9 ^ L8);
            uint32_t U_xor_L8 = U ^ L8;
            uint32_t L5_xor_L4 = L5 ^ L4;
            uint32_t k_L2 = (rotr32(L5, 8) - M5 - L1) ^ L4;

            uint32_t R2 = 0u;
            do {
                uint32_t L7 = L7_0 + R2;
                uint32_t L6 = U_xor_L8 ^ L7;
                uint32_t M7 = rotr32(R2, 9) - c_M7;
                uint32_t L3 = rotr32(L7, 9) - M7 - (L6 ^ L5_xor_L4);
                uint32_t L2 = k_L2 ^ L3;
                uint32_t M6 = rotr32(L6, 7) - L2 - (L5_xor_L4 ^ L3);
                uint32_t R5 = C_R9 - M6;
                uint32_t M2_R = rotr32(R5, 15) - c_M2_base - R2;
                uint32_t M2_L = rotr32(L2, 15) - c_L2_const;
                if (M2_R == M2_L) {
                    if (!atomic_exchange(arg->found, 1)) {
                        arg->found_L4 = L4;
                        arg->found_L8 = L8;
                        arg->found_R2 = R2;
                    }
                    arg->r2_checked = r2_cnt + 1;
                    return NULL;
                }
                ++r2_cnt;
                R2 = (R2 - R2_mask) & R2_mask;
            } while (R2 != 0u);

            if (atomic_load_explicit(arg->found, memory_order_relaxed)) break;
        }
    }
    arg->r2_checked = r2_cnt;
    return NULL;
}

static bool reconstruct_and_verify(const instance_t *in, uint32_t L4, uint32_t L8,
                                   uint32_t R2, uint8_t msg_out[55]) {
    uint32_t L_buf[17], R_buf[17], M[16];
    memcpy(L_buf, in->L_base, sizeof(L_buf));
    memcpy(R_buf, in->R_base, sizeof(R_buf));
    memcpy(M, in->M_fixed, sizeof(M));
    uint32_t *L = L_buf + 4;
    uint32_t *R = R_buf + 4;

    uint32_t L5 = rotl32(((rotr32(L4, 5) - M[4] - L[0]) ^ L4 ^ L[1]) + M[5] + L[1], 8);
    uint32_t U = rotr32(L[9], SL[9]) - M[9] - L5;
    R[2] = R2;
    M[7]  = rotr32(R2, SR[2]) - in->c_M7;
    M[11] = in->c_M11 - R2;
    uint32_t L7 = rotr32(L[11], SL[11]) - (L[10] ^ L[9] ^ L8) - M[11];
    uint32_t L6 = U ^ L8 ^ L7;
    uint32_t L3 = rotr32(L7, SL[7]) - M[7] - (L6 ^ L5 ^ L4);
    uint32_t L2 = (rotr32(L5, SL[5]) - M[5] - L[1]) ^ L4 ^ L3;
    M[6]  = rotr32(L6, SL[6]) - L2 - (L5 ^ L4 ^ L3);
    uint32_t R5 = in->C_R9 - M[6];
    M[2]  = rotr32(R5, SR[5]) - R[1] - R2 - KR0;
    M[13] = rotr32(R[8], SR[8]) - R[4] - f3(R[7], R[6], R5) - KR0;
    if ((M[13] >> 24) != 0x80u) return false;

    L[2] = L2; L[3] = L3; L[4] = L4; L[5] = L5; L[6] = L6; L[7] = L7; L[8] = L8;
    M[3]  = rotr32(L[3],  SL[3])  - L[-1] - (L[2]  ^ L[1]  ^ L[0]);
    M[10] = rotr32(L[10], SL[10]) - L[6]  - (L[9]  ^ L[8]  ^ L[7]);
    M[12] = rotr32(L[12], SL[12]) - L[8]  - (L[11] ^ L[10] ^ L[9]);

    uint8_t buf[64];
    for (int i = 0; i < 16; ++i) {
        buf[4 * i]     = (uint8_t)(M[i] & 0xFFu);
        buf[4 * i + 1] = (uint8_t)((M[i] >> 8) & 0xFFu);
        buf[4 * i + 2] = (uint8_t)((M[i] >> 16) & 0xFFu);
        buf[4 * i + 3] = (uint8_t)((M[i] >> 24) & 0xFFu);
    }
    memcpy(msg_out, buf, 55);

    uint32_t h[8];
    ripemd256_n13_hash(h, msg_out);
    return memcmp(h, in->target, 32) == 0;
}

static bool solve_target(const uint32_t target[8], int threads, uint64_t seed,
                         uint8_t msg_out[55], uint64_t *r2_total_out, int *r2_bits_out) {
    if (threads < 1) threads = 1;
    if (threads > 16) threads = 16;

    instance_t inst;
    if (!build_instance(&inst, target, seed)) return false;
    *r2_bits_out = inst.r2_bits;

    atomic_int found = 0;
    pthread_t th[16];
    worker_arg_t args[16];
    for (int t = 0; t < threads; ++t) {
        args[t].inst = &inst;
        args[t].rng_seed = (seed + 1u) * 0x9E3779B97F4A7C15ULL ^ ((uint64_t)(t + 1) * 0xBF58476D1CE4E5B9ULL);
        args[t].found = &found;
        args[t].found_L4 = args[t].found_L8 = args[t].found_R2 = 0;
        args[t].r2_checked = 0;
        pthread_create(&th[t], NULL, worker_fn, &args[t]);
    }
    uint64_t r2_total = 0;
    for (int t = 0; t < threads; ++t) {
        pthread_join(th[t], NULL);
        r2_total += args[t].r2_checked;
    }
    *r2_total_out = r2_total;
    if (atomic_load(&found)) {
        for (int t = 0; t < threads; ++t) {
            if (reconstruct_and_verify(&inst, args[t].found_L4, args[t].found_L8,
                                       args[t].found_R2, msg_out)) {
                return true;
            }
        }
    }
    return false;
}

static int parse_hex_words(const char *hex, uint32_t words[8]) {
    if (strlen(hex) != 64) return 0;
    for (int i = 0; i < 8; ++i) {
        uint8_t b[4];
        for (int j = 0; j < 4; ++j) {
            unsigned v = 0;
            if (sscanf(hex + 8 * i + 2 * j, "%2x", &v) != 1) return 0;
            b[j] = (uint8_t)v;
        }
        words[i] = (uint32_t)b[0] | ((uint32_t)b[1] << 8)
                 | ((uint32_t)b[2] << 16) | ((uint32_t)b[3] << 24);
    }
    return 1;
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static int run_self_test(void) {
    uint32_t target[8] = {
        0x11223344u, 0x55667788u, 0x99AABBCCu, 0xDDEEFF00u,
        0x01234567u, 0x89ABCDEFu, 0xCAFEBABEu, 0xDEADBEEFu
    };
    uint8_t msg[55];
    uint64_t r2_total = 0;
    int r2_bits = 0;
    double t0 = now_sec();
    if (!solve_target(target, 3, 1, msg, &r2_total, &r2_bits)) {
        fprintf(stderr, "self-test FAILED for RIPEMD-256 N=13 (1-block 55B)\n");
        return 1;
    }
    double dt = now_sec() - t0;
    printf("self-test RIPEMD-256 N=13 (1-block 55B): PASS (%.3fs, %" PRIu64 " R2s, r2_bits=%d)\n",
           dt, r2_total, r2_bits);
    return 0;
}

int main(int argc, char **argv) {
    const char *target_hex = NULL;
    int threads = 3;
    uint64_t seed = 0;

    for (int i = 1; i < argc; ++i) {
        if (strcmp(argv[i], "--self-test") == 0) {
            return run_self_test();
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            threads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 10);
        }
    }
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <64-hex> [--threads 3] [--seed 0]\n", argv[0]);
        return 1;
    }
    uint32_t target[8];
    if (!parse_hex_words(target_hex, target)) {
        fprintf(stderr, "Invalid 64-hex target\n");
        return 1;
    }
    uint8_t msg[55];
    uint64_t r2_total = 0;
    int r2_bits = 0;
    double t0 = now_sec();
    if (!solve_target(target, threads, seed, msg, &r2_total, &r2_bits)) {
        fprintf(stderr, "No solution found.\n");
        return 2;
    }
    double dt = now_sec() - t0;
    printf("SOLVED mode=RIPEMD-256-1blk steps=13 threads=%d time=%.3fs r2_checked=%" PRIu64 " r2_bits=%d target=%s msg=",
           threads, dt, r2_total, r2_bits, target_hex);
    for (int i = 0; i < 55; ++i) printf("%02x", msg[i]);
    printf("\n");
    return 0;
}
