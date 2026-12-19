/*
 * Standalone C11 preimage solver for 12-step 1-block padded (55 B) RIPEMD-256.
 *
 * Algebraic method:
 *   - Uses Right-branch f3 multiplexer collapse (R_3 = 0, R_4 = ~0) to decouple R_5
 *     completely from M[0], M[4], M[5], M[7], M[8], M[9], M[11], M[14]=440, M[15]=0,
 *     leaving R_5 only in M[6] (linear, no rotation) and M[2] (ROTR(R_5, 15)).
 *   - Pre-optimizes R_7 (given target R_8..R_11 and M[15]=0) to maximize
 *     Pr_{R_5}[M[13][31:24] == 0x80] (typically 2^-1 to 2^-4, vs 2^-8 random).
 *   - For each outer L_6, computes L_5, L_4, L_3 directly from L_7..L_9, then applies
 *     a 4-instruction zero-rotation LSB-to-MSB Bit-DP filter to solve the coupled
 *     system (L_2 = A + R_5, L_1 = B - (C ^ L_2), L_2 ^ L_1 == E) over the entire
 *     free-bit subspace of L_2, checking only step L_2 and M[13][31:24] == 0x80.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread ripemd256_n12_1blk_solver.c -o ripemd256_n12_1blk_solver
 *
 * Usage:
 *   ./ripemd256_n12_1blk_solver --self-test
 *   ./ripemd256_n12_1blk_solver --target <64-hex> [--threads 3] [--seed 0]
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

static const uint8_t RL[12] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11};
static const uint8_t RR[12] = {5, 14, 7, 0, 9, 2, 11, 4, 13, 6, 15, 8};
static const uint8_t SL[12] = {11, 14, 15, 12, 5, 8, 7, 9, 11, 13, 14, 15};
static const uint8_t SR[12] = {8, 9, 9, 11, 13, 15, 15, 5, 7, 7, 8, 11};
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

static void ripemd256_n12_hash(uint32_t out[8], const uint8_t msg[55]) {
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
    for (int s = 0; s < 12; ++s) {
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
    uint32_t L_base[16]; /* L[t] at index t+4, t in -4..11 */
    uint32_t R_base[16];
    uint32_t M_fixed[16];
    uint32_t L8_xor_L7;
    uint32_t L7;
    uint32_t L0;
    uint32_t K9, K8, K7;
    uint32_t C_R9, C_R5;
    uint32_t M4, M5;
    uint32_t c_L2_xor;   /* L0 ^ IV[1] */
    uint32_t c_L2_diff;  /* C_R5 - IV[2] */
    uint32_t R7, R6;
    uint32_t c8_base;    /* ROTR(R8, 14) - R4 - KR0 */
    int best_m13_hits;
} instance_t;

static void find_best_r7(uint32_t R8, uint32_t R9, uint32_t R10, uint64_t *rng,
                         uint32_t *r7_out, uint32_t *r6_out, int *hits_out) {
    uint32_t c10 = rotr32(R10, SR[10]) - KR0;
    uint32_t c8_base = rotr32(R8, SR[8]) - 0xFFFFFFFFu - KR0;
    int best_hits = -1;
    uint32_t best_r7 = 0, best_r6 = 0;

    for (int br_in = 0; br_in < 2; ++br_in) {
        /* Try several random low-24 candidates per borrow-in to also optimize borrow into bit 24 of M[13] */
        for (int sample = 0; sample < 8; ++sample) {
            uint32_t r7_lo = 0;
            bool ok = false;
            for (int t = 0; t < 2000; ++t) {
                uint32_t cand = (uint32_t)splitmix64(rng) & 0xFFFFFFu;
                uint32_t f_lo = ((R9 & cand) | (R8 & (~cand & 0xFFFFFFu))) & 0xFFFFFFu;
                int br = ((c10 & 0xFFFFFFu) < f_lo) ? 1 : 0;
                if (br == br_in) { r7_lo = cand; ok = true; break; }
            }
            if (!ok) continue;
            for (uint32_t r7_hi = 0; r7_hi < 256u; ++r7_hi) {
                uint32_t r7 = (r7_hi << 24) | r7_lo;
                uint32_t r6 = c10 - f3(R9, R8, r7);
                int hits = 0;
                for (uint32_t r5_hi = 0; r5_hi < 256u; ++r5_hi) {
                    uint32_t r5 = (r5_hi << 24) | 0x555555u;
                    uint32_t m13 = c8_base - f3(r7, r6, r5);
                    if ((m13 >> 24) == 0x80u) ++hits;
                }
                if (hits > best_hits) {
                    best_hits = hits;
                    best_r7 = r7;
                    best_r6 = r6;
                }
            }
        }
    }
    *r7_out = best_r7;
    *r6_out = best_r6;
    *hits_out = best_hits;
}

static void build_instance(instance_t *in, const uint32_t target[8], uint64_t seed) {
    memset(in, 0, sizeof(*in));
    memcpy(in->target, target, 32);
    uint64_t rng = seed ^ 0x91E10DA5C79E7B1DULL;
    if (rng == 0) rng = 1;

    uint32_t *L = in->L_base + 4;
    uint32_t *R = in->R_base + 4;
    L[-4] = RMD256_IV[0]; L[-3] = RMD256_IV[3]; L[-2] = RMD256_IV[2]; L[-1] = RMD256_IV[1];
    R[-4] = RMD256_IV[4]; R[-3] = RMD256_IV[7]; R[-2] = RMD256_IV[6]; R[-1] = RMD256_IV[5];

    L[8]  = target[0] - RMD256_IV[0];
    L[11] = target[1] - RMD256_IV[1];
    L[10] = target[2] - RMD256_IV[2];
    L[9]  = target[3] - RMD256_IV[3];
    R[8]  = target[4] - RMD256_IV[4];
    R[11] = target[5] - RMD256_IV[5];
    R[10] = target[6] - RMD256_IV[6];
    R[9]  = target[7] - RMD256_IV[7];

    find_best_r7(R[8], R[9], R[10], &rng, &R[7], &R[6], &in->best_m13_hits);
    R[4] = 0xFFFFFFFFu;
    R[3] = 0u;

    uint32_t *M = in->M_fixed;
    M[14] = 440u;
    M[15] = 0u;
    M[8] = rotr32(R[11], SR[11]) - R[7] - f3(R[10], R[9], R[8]) - KR0;
    M[5] = (uint32_t)splitmix64(&rng);
    M[7] = (uint32_t)splitmix64(&rng);

    R[0] = rotl32(R[-4] + f3(R[-1], R[-2], R[-3]) + M[5] + KR0, SR[0]);
    R[1] = rotl32(R[-3] + f3(R[0],  R[-1], R[-2]) + M[14] + KR0, SR[1]);
    R[2] = rotl32(R[-2] + f3(R[1],  R[0],  R[-1]) + M[7] + KR0, SR[2]);
    M[0] = rotr32(R[3], SR[3]) - R[-1] - f3(R[2], R[1], R[0]) - KR0;
    M[9] = rotr32(R[4], SR[4]) - R[0]  - f3(R[3], R[2], R[1]) - KR0;
    M[11] = rotr32(R[6], SR[6]) - R[2] - R[4] - KR0;
    M[4] = rotr32(R[7], SR[7]) - R[3] - R[6] - KR0;

    L[0] = rotl32(L[-4] + (L[-1] ^ L[-2] ^ L[-3]) + M[0], SL[0]);
    L[7] = rotr32(L[11], SL[11]) - (L[10] ^ L[9] ^ L[8]) - M[11];

    in->L8_xor_L7 = L[8] ^ L[7];
    in->L7 = L[7];
    in->L0 = L[0];
    in->K9 = rotr32(L[9], SL[9]) - M[9];
    in->K8 = rotr32(L[8], SL[8]) - M[8];
    in->K7 = rotr32(L[7], SL[7]) - M[7];
    in->C_R9 = rotr32(R[9], SR[9]) - f3(R[8], R[7], R[6]) - KR0;
    in->C_R5 = R[1] + f3(R[4], R[3], R[2]) + KR0;
    in->M4 = M[4];
    in->M5 = M[5];
    in->c_L2_xor = L[0] ^ L[-1];
    in->c_L2_diff = in->C_R5 - L[-2];
    in->R7 = R[7];
    in->R6 = R[6];
    in->c8_base = rotr32(R[8], SR[8]) - R[4] - KR0;
}

typedef struct {
    const instance_t *inst;
    uint32_t start;
    uint32_t stride;
    atomic_int *found;
    uint32_t found_L6;
    uint32_t found_L2;
    uint64_t l6_iters;
    uint64_t l2_checked;
} worker_arg_t;

static void *worker_fn(void *arg_v) {
    worker_arg_t *arg = (worker_arg_t *)arg_v;
    const instance_t *in = arg->inst;

    const uint32_t L8_xor_L7 = in->L8_xor_L7;
    const uint32_t L7 = in->L7;
    const uint32_t L0 = in->L0;
    const uint32_t K9 = in->K9, K8 = in->K8, K7 = in->K7;
    const uint32_t C_R9 = in->C_R9;
    const uint32_t M4 = in->M4, M5 = in->M5;
    const uint32_t c_L2_xor = in->c_L2_xor;
    const uint32_t c_L2_diff = in->c_L2_diff;
    const uint32_t R7 = in->R7, R6 = in->R6, c8_base = in->c8_base;

    uint64_t l6_val = arg->start;
    uint64_t l6_cnt = 0;
    uint64_t l2_cnt = 0;

    for (; l6_val < (1ULL << 32); l6_val += arg->stride) {
        if ((l6_cnt & 0xFFFFu) == 0u) {
            if (atomic_load_explicit(arg->found, memory_order_relaxed)) break;
        }
        ++l6_cnt;
        uint32_t L6 = (uint32_t)l6_val;

        uint32_t L5 = K9 - (L8_xor_L7 ^ L6);
        uint32_t L4 = K8 - (L7 ^ L6 ^ L5);
        uint32_t L3 = K7 - (L6 ^ L5 ^ L4);

        uint32_t B = rotr32(L5, 8) - M5;
        uint32_t C = L4 ^ L3;
        uint32_t E = (rotr32(L4, 5) - M4 - L0) ^ L3;
        uint32_t br = E ^ B ^ C;
        if (br & 1u) continue;
        uint32_t nbr = br >> 1;
        if (((~B & br & ~nbr) | (B & ~br & nbr)) & 0x7FFFFFFFu) continue;

        /* Survivor! Enumerate the free-bit subspace of L2 */
        uint32_t A = rotr32(L6, 7) - C_R9 - (L5 ^ C);
        uint32_t forced_mask = (~(B ^ br)) & 0x7FFFFFFFu;
        uint32_t free_mask = ~forced_mask;
        uint32_t base_L2 = (C ^ nbr) & forced_mask;
        uint32_t e_xor_c = E ^ c_L2_xor;

        /* Skip extreme subspaces (> 2^22) to keep work balanced */
        int nfree = __builtin_popcount(free_mask);
        if (nfree > 22) continue;

        uint32_t sub = 0u;
        do {
            uint32_t L2 = base_L2 | sub;
            uint32_t R5 = L2 - A;
            /* Step L2 check: ROTR(L2, 15) - (L2 ^ E ^ L0 ^ IV[1]) + (C_R5 - IV[2]) == ROTR(R5, 15) */
            if (rotr32(L2, 15) - (L2 ^ e_xor_c) + c_L2_diff == rotr32(R5, 15)) {
                uint32_t m13 = c8_base - f3(R7, R6, R5);
                if ((m13 >> 24) == 0x80u) {
                    if (!atomic_exchange(arg->found, 1)) {
                        arg->found_L6 = L6;
                        arg->found_L2 = L2;
                    }
                    arg->l6_iters = l6_cnt;
                    arg->l2_checked = l2_cnt;
                    return NULL;
                }
            }
            ++l2_cnt;
            sub = (sub - free_mask) & free_mask;
        } while (sub != 0u);
    }
    arg->l6_iters = l6_cnt;
    arg->l2_checked = l2_cnt;
    return NULL;
}

static bool reconstruct_and_verify(const instance_t *in, uint32_t L6, uint32_t L2, uint8_t msg_out[55]) {
    uint32_t L_buf[16], R_buf[16], M[16];
    memcpy(L_buf, in->L_base, sizeof(L_buf));
    memcpy(R_buf, in->R_base, sizeof(R_buf));
    memcpy(M, in->M_fixed, sizeof(M));
    uint32_t *L = L_buf + 4;
    uint32_t *R = R_buf + 4;

    uint32_t L5 = in->K9 - (L[8] ^ L[7] ^ L6);
    uint32_t L4 = in->K8 - (L[7] ^ L6 ^ L5);
    uint32_t L3 = in->K7 - (L6 ^ L5 ^ L4);
    uint32_t C = L4 ^ L3;
    uint32_t A = rotr32(L6, 7) - in->C_R9 - (L5 ^ C);
    uint32_t B = rotr32(L5, 8) - M[5];
    uint32_t L1 = B - (C ^ L2);
    uint32_t R5 = L2 - A;

    L[6] = L6; L[5] = L5; L[4] = L4; L[3] = L3; L[2] = L2; L[1] = L1;
    R[5] = R5;

    M[6]  = in->C_R9 - R5;
    M[2]  = rotr32(R5, SR[5]) - in->C_R5;
    M[13] = in->c8_base - f3(R[7], R[6], R5);
    if ((M[13] >> 24) != 0x80u) return false;
    M[1]  = rotr32(L[1], SL[1]) - L[-3] - (L[0] ^ L[-1] ^ L[-2]);
    M[3]  = rotr32(L[3], SL[3]) - L[-1] - (L[2] ^ L[1] ^ L[0]);
    M[10] = rotr32(L[10], SL[10]) - L[6] - (L[9] ^ L[8] ^ L[7]);

    uint8_t buf[64];
    for (int i = 0; i < 16; ++i) {
        buf[4 * i]     = (uint8_t)(M[i] & 0xFFu);
        buf[4 * i + 1] = (uint8_t)((M[i] >> 8) & 0xFFu);
        buf[4 * i + 2] = (uint8_t)((M[i] >> 16) & 0xFFu);
        buf[4 * i + 3] = (uint8_t)((M[i] >> 24) & 0xFFu);
    }
    memcpy(msg_out, buf, 55);

    uint32_t h[8];
    ripemd256_n12_hash(h, msg_out);
    return memcmp(h, in->target, 32) == 0;
}

static bool solve_target(const uint32_t target[8], int threads, uint64_t base_seed,
                         uint8_t msg_out[55], uint64_t *l2_total_out, int *m13_hits_out) {
    if (threads < 1) threads = 1;
    if (threads > 16) threads = 16;
    uint64_t l2_total = 0;

    for (uint64_t attempt = 0; attempt < 256; ++attempt) {
        instance_t inst;
        build_instance(&inst, target, base_seed + attempt);
        *m13_hits_out = inst.best_m13_hits;

        atomic_int found = 0;
        pthread_t th[16];
        worker_arg_t args[16];
        for (int t = 0; t < threads; ++t) {
            args[t].inst = &inst;
            args[t].start = (uint32_t)t;
            args[t].stride = (uint32_t)threads;
            args[t].found = &found;
            args[t].found_L6 = 0;
            args[t].found_L2 = 0;
            args[t].l6_iters = 0;
            args[t].l2_checked = 0;
            pthread_create(&th[t], NULL, worker_fn, &args[t]);
        }
        for (int t = 0; t < threads; ++t) {
            pthread_join(th[t], NULL);
            l2_total += args[t].l2_checked;
        }
        if (atomic_load(&found)) {
            for (int t = 0; t < threads; ++t) {
                if (reconstruct_and_verify(&inst, args[t].found_L6, args[t].found_L2, msg_out)) {
                    *l2_total_out = l2_total;
                    return true;
                }
            }
        }
    }
    *l2_total_out = l2_total;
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
    uint64_t l2_total = 0;
    int m13_hits = 0;
    double t0 = now_sec();
    if (!solve_target(target, 3, 1, msg, &l2_total, &m13_hits)) {
        fprintf(stderr, "self-test FAILED for RIPEMD-256 N=12 (1-block)\n");
        return 1;
    }
    double dt = now_sec() - t0;
    printf("self-test RIPEMD-256 N=12 (1-block 55B): PASS (%.3fs, %" PRIu64 " L2s, M13_pr=%d/256)\n",
           dt, l2_total, m13_hits);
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
    uint64_t l2_total = 0;
    int m13_hits = 0;
    double t0 = now_sec();
    if (!solve_target(target, threads, seed, msg, &l2_total, &m13_hits)) {
        fprintf(stderr, "No solution found within attempt budget.\n");
        return 2;
    }
    double dt = now_sec() - t0;
    printf("SOLVED mode=RIPEMD-256-1blk steps=12 threads=%d time=%.3fs l2_checked=%" PRIu64 " m13_pr=%d/256 target=%s msg=",
           threads, dt, l2_total, m13_hits, target_hex);
    for (int i = 0; i < 55; ++i) printf("%02x", msg[i]);
    printf("\n");
    return 0;
}
