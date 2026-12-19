/*
 * Standalone C11 preimage solver for 15-step 2-block padded (119 B) RIPEMD-256.
 *
 * Algebraic method (2-block FreeCV + f3 multiplexer collapse + SL[9]==SR[4]==13 cancellation):
 *   - Block 2 (Free CV -> Target, exact padding M2[13][31:24]=0x80, M2[14]=952, M2[15]=0):
 *       Fixes Right-branch constants R[-3]=R[3]=R[8]=~0, R[0]=R[-1]=R[2]=R[7]=R[10]=R[11]=0,
 *       R[5]=R[6]=ROTR(0,8)-~0-KR0, R[1]=ROTL(952+~0+KR0,9), decoupling three free variables
 *       {R[-2]/R[13], R[4], R[9]} to touch only {M2[6], M2[7], M2[9], M2[10], M2[13]} (plus
 *       unshared M2[12]). All other words M2[0..5], M2[8], M2[11], M2[14]=952, M2[15]=0 are
 *       constant. Choosing cvL[1] so c_L9 = ROTR(L[13],7) - c_M13 - (L[12]^L[11]^L[10]) = 0
 *       forces L[9] == R[4] identically; because SL[9] == SR[4] == 13, ROTR(L[9],13) - M2[9]
 *       collapses identically to the constant c_M9 independent of R[4]! Thus L[8] is solved
 *       ONCE per outer cvL block (2048 ops = ~1 us) outside the 24-bit inner loop over
 *       M2[13] = 0x80000000 | r24 (100% padding valid), leaving ~14 scalar ops/iter checking
 *       only M2[10]_R == M2[10]_L (32 bits, ~2-4s median on 3T CPU).
 *   - Block 1 (Standard IV -> exact 256-bit CV from Block 2, no padding):
 *       Fixes R[0]=R[3]=R[4]=0, R[1]=R[5]=~0, R[7]=R[8], decoupling R[2] and R[6] so
 *       M1[7], M1[11], M1[12], M1[15] are completely free. Iterates R[10] (~12 scalar ops/iter)
 *       checking step L[10] == step L[9] (32 bits, ~2-4s on 3T CPU), then solves L[8], L[7],
 *       R[2], R[6], M1[15], M1[12] in closed form for ANY arbitrary 256-bit CV.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread ripemd256_n15_2blk_solver.c -o ripemd256_n15_2blk_solver
 *
 * Usage:
 *   ./ripemd256_n15_2blk_solver --self-test
 *   ./ripemd256_n15_2blk_solver --target <64-hex> [--threads 3] [--seed 0]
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

static const uint8_t RL[15] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14};
static const uint8_t RR[15] = {5, 14, 7, 0, 9, 2, 11, 4, 13, 6, 15, 8, 1, 10, 3};
static const uint8_t SL[15] = {11, 14, 15, 12, 5, 8, 7, 9, 11, 13, 14, 15, 6, 7, 9};
static const uint8_t SR[15] = {8, 9, 9, 11, 13, 15, 15, 5, 7, 7, 8, 11, 14, 14, 12};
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

static void rmd256_compress15(uint32_t h[8], const uint32_t m[16]) {
    uint32_t al = h[0], bl = h[1], cl = h[2], dl = h[3];
    uint32_t ar = h[4], br = h[5], cr = h[6], dr = h[7];
    for (int s = 0; s < 15; ++s) {
        uint32_t tl = rotl32(al + (bl ^ cl ^ dl) + m[RL[s]], SL[s]);
        al = dl; dl = cl; cl = bl; bl = tl;
        uint32_t tr = rotl32(ar + f3(br, cr, dr) + m[RR[s]] + KR0, SR[s]);
        ar = dr; dr = cr; cr = br; br = tr;
    }
    h[0] += al; h[1] += bl; h[2] += cl; h[3] += dl;
    h[4] += ar; h[5] += br; h[6] += cr; h[7] += dr;
}

static void ripemd256_n15_119b_hash(uint32_t out[8], const uint8_t msg[119]) {
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, 119);
    buf[119] = 0x80u;
    uint64_t bitlen = 119u * 8u; /* 952 */
    for (int i = 0; i < 8; ++i) buf[120 + i] = (uint8_t)((bitlen >> (8 * i)) & 0xFFu);

    uint32_t h[8];
    memcpy(h, RMD256_IV, sizeof(h));
    for (int blk = 0; blk < 2; ++blk) {
        uint32_t m[16];
        const uint8_t *p = buf + 64 * blk;
        for (int i = 0; i < 16; ++i) {
            m[i] = (uint32_t)p[4 * i]
                 | ((uint32_t)p[4 * i + 1] << 8)
                 | ((uint32_t)p[4 * i + 2] << 16)
                 | ((uint32_t)p[4 * i + 3] << 24);
        }
        rmd256_compress15(h, m);
    }
    memcpy(out, h, sizeof(h));
}

/* Exact solver for ROTR(L8, 11) - (L8 ^ X) == Y (2048 steps; returns count <= 4). */
static inline int solve_L8_eq(uint32_t X, uint32_t Y, uint32_t sols[4]) {
    int n = 0;
    uint32_t y0 = Y & 0x7FFu, x0 = X & 0x7FFu;
    uint32_t y1 = (Y >> 11) & 0x3FFu, x1 = (X >> 11) & 0x3FFu;
    for (uint32_t lo11 = 0; lo11 < 2048u; ++lo11) {
        uint32_t s0 = y0 + (lo11 ^ x0);
        uint32_t mid11 = s0 & 0x7FFu;
        uint32_t c11 = s0 >> 11;
        uint32_t s1 = y1 + ((mid11 & 0x3FFu) ^ x1) + c11;
        uint32_t hi10 = s1 & 0x3FFu;
        uint32_t L8 = lo11 | (mid11 << 11) | (hi10 << 22);
        if (rotr32(L8, 11) - (L8 ^ X) == Y) {
            if (n < 4) sols[n++] = L8;
        }
    }
    return n;
}

/* ===================== BLOCK 2 SOLVER (Free CV -> Target) ===================== */

typedef struct {
    uint32_t target[8];
    uint32_t R_const[19]; /* R[t] at index t+4 */
    uint32_t M_const[16];
    uint32_t c_M13;       /* ROTR(R[8],7) - f3(R[7],R[6],R[5]) - KR0 */
    uint32_t c_M9;        /* R[0] + f3(R[3],R[2],R[1]) + KR0 */
    uint32_t c_R9_base;   /* R[5] + f3(R[8],R[7],R[6]) + KR0 */
    uint32_t c_Rm2_base;  /* ROTR(R[2],9) - f3(R[1],R[0],R[-1]) - KR0 */
    uint32_t c_M10_R;     /* f3(R[12],R[11],R[10]) + KR0 */
} b2_shared_t;

static void init_b2_shared(b2_shared_t *sh, const uint32_t target[8]) {
    memset(sh, 0, sizeof(*sh));
    memcpy(sh->target, target, 32);

    uint32_t *R = sh->R_const + 4;
    R[-3] = 0xFFFFFFFFu;
    R[-1] = 0u;
    R[0]  = 0u;
    R[1]  = rotl32(952u + R[-3] + KR0, SR[1]);
    R[2]  = 0u;
    R[3]  = 0xFFFFFFFFu;
    R[6]  = rotr32(0u, SR[10]) - 0xFFFFFFFFu - KR0;
    R[5]  = R[6];
    R[7]  = 0u;
    R[8]  = 0xFFFFFFFFu;
    R[10] = 0u;
    R[11] = 0u;
    R[-4] = target[4];
    R[12] = target[7] - R[-3];
    R[14] = target[5] - R[-1];

    uint32_t *M = sh->M_const;
    M[14] = 952u;
    M[15] = 0u;
    M[5]  = rotr32(R[0],  SR[0])  - R[-4] - R[-1] - KR0;
    M[0]  = rotr32(R[3],  SR[3])  - R[-1] - f3(R[2], R[1], R[0]) - KR0;
    M[2]  = rotr32(R[5],  SR[5])  - R[1]  - R[3]  - KR0;
    M[11] = rotr32(R[6],  SR[6])  - R[2]  - R[5]  - KR0;
    M[4]  = rotr32(R[7],  SR[7])  - R[3]  - R[5]  - KR0;
    M[8]  = rotr32(R[11], SR[11]) - R[7]  - R[10] - KR0;
    M[1]  = rotr32(R[12], SR[12]) - R[8]  - R[10] - KR0;
    M[3]  = rotr32(R[14], SR[14]) - R[10] - R[12] - KR0;

    sh->c_M13      = rotr32(R[8], SR[8]) - f3(R[7], R[6], R[5]) - KR0;
    sh->c_M9       = R[0] + f3(R[3], R[2], R[1]) + KR0;
    sh->c_R9_base  = R[5] + f3(R[8], R[7], R[6]) + KR0;
    sh->c_Rm2_base = rotr32(R[2], SR[2]) - f3(R[1], R[0], R[-1]) - KR0;
    sh->c_M10_R    = f3(R[12], R[11], R[10]) + KR0;
}

typedef struct {
    const b2_shared_t *sh;
    uint64_t seed;
    int tid;
    int threads;
    atomic_int *found;
    uint32_t found_cvL[4];
    uint32_t found_L8;
    uint32_t found_R4;
    uint64_t iters;
} b2_worker_t;

static void *b2_worker_fn(void *arg_v) {
    b2_worker_t *arg = (b2_worker_t *)arg_v;
    const b2_shared_t *sh = arg->sh;
    const uint32_t *M = sh->M_const;
    const uint32_t T0 = sh->target[0], T1 = sh->target[1], T2 = sh->target[2], T3 = sh->target[3];
    const uint32_t T6 = sh->target[6];
    const uint32_t c_M13 = sh->c_M13, c_M9 = sh->c_M9;
    const uint32_t c_R9_base = sh->c_R9_base, c_Rm2_base = sh->c_Rm2_base, c_M10_R = sh->c_M10_R;
    const uint32_t M0 = M[0], M1 = M[1], M2 = M[2], M3 = M[3], M4 = M[4], M5 = M[5], M8 = M[8], M11 = M[11];

    uint64_t rng = arg->seed ^ (0x9E3779B97F4A7C15ULL * (uint64_t)(arg->tid + 1));
    if (rng == 0) rng = (uint64_t)(arg->tid + 1);

    uint64_t cnt = 0;
    for (uint64_t outer = 0; outer < 100000ULL; ++outer) {
        if (atomic_load_explicit(arg->found, memory_order_relaxed)) break;

        uint32_t cvL0 = (uint32_t)splitmix64(&rng);
        uint32_t cvL2 = (uint32_t)splitmix64(&rng);
        uint32_t cvL3 = (uint32_t)splitmix64(&rng);

        uint32_t L11 = T0 - cvL0;
        uint32_t L13 = T2 - cvL2;
        uint32_t L12 = T3 - cvL3;
        uint32_t L10 = (rotr32(L13, 7) - c_M13) ^ L12 ^ L11;
        uint32_t L14 = rotl32(L10 + 952u + (L13 ^ L12 ^ L11), 9);
        uint32_t cvL1 = T1 - L14;

        uint32_t L0 = rotl32(cvL0 + (cvL1 ^ cvL2 ^ cvL3) + M0, 11);
        uint32_t L1 = rotl32(cvL3 + (L0   ^ cvL1 ^ cvL2) + M1, 14);
        uint32_t L2 = rotl32(cvL2 + (L1   ^ L0   ^ cvL1) + M2, 15);
        uint32_t L3 = rotl32(cvL1 + (L2   ^ L1   ^ L0)   + M3, 12);
        uint32_t L4 = rotl32(L0   + (L3   ^ L2   ^ L1)   + M4, 5);
        uint32_t L5 = rotl32(L1   + (L4   ^ L3   ^ L2)   + M5, 8);

        uint32_t U = c_M9 - L5;
        uint32_t sols[4];
        int nsol = solve_L8_eq(U ^ L5, M8 + L4, sols);
        if (nsol == 0) continue;

        const uint32_t c_L11 = rotr32(L11, 15) - M11;
        const uint32_t c_L10 = rotr32(L10, 14);
        const uint32_t c_L6_sub = L2 + (L5 ^ L4 ^ L3);
        const uint32_t L5_xor_L4 = L5 ^ L4;

        for (int s = 0; s < nsol; ++s) {
            if (atomic_load_explicit(arg->found, memory_order_relaxed)) break;
            const uint32_t L8 = sols[s];
            const uint32_t L10_xor_L8 = L10 ^ L8;
            const uint32_t W_const = U ^ L8;
            const uint32_t c_M13_hi = c_M13 - 0x80000000u;

            for (uint32_t r24 = 0; r24 < (1u << 24); ++r24) {
                if ((r24 & 0xFFFFu) == 0u) {
                    if (atomic_load_explicit(arg->found, memory_order_relaxed)) {
                        arg->iters = cnt;
                        return NULL;
                    }
                }
                ++cnt;
                uint32_t R4 = c_M13_hi - r24;
                uint32_t L7 = c_L11 - (L10_xor_L8 ^ R4);
                uint32_t L6 = W_const ^ L7;
                uint32_t M6 = rotr32(L6, 7) - c_L6_sub;
                uint32_t R9 = rotl32(c_R9_base + M6, 7);
                uint32_t M7 = rotr32(L7, 9) - L3 - (L6 ^ L5_xor_L4);
                uint32_t Rm2 = c_Rm2_base - M7;
                uint32_t R13 = T6 - Rm2;
                uint32_t M10_R = rotr32(R13, 14) - R9 - c_M10_R;
                uint32_t M10_L = c_L10 - L6 - (R4 ^ L8 ^ L7);
                if (M10_R == M10_L) {
                    if (!atomic_exchange(arg->found, 1)) {
                        arg->found_cvL[0] = cvL0;
                        arg->found_cvL[1] = cvL1;
                        arg->found_cvL[2] = cvL2;
                        arg->found_cvL[3] = cvL3;
                        arg->found_L8 = L8;
                        arg->found_R4 = R4;
                    }
                    arg->iters = cnt;
                    return NULL;
                }
            }
        }
    }
    arg->iters = cnt;
    return NULL;
}

static bool reconstruct_b2(const b2_shared_t *sh, const uint32_t cvL[4],
                           uint32_t L8, uint32_t R4,
                           uint32_t cv_out[8], uint32_t M2_out[16]) {
    uint32_t R_buf[19], L_buf[19], M[16];
    memcpy(R_buf, sh->R_const, sizeof(R_buf));
    memcpy(M, sh->M_const, sizeof(M));
    uint32_t *R = R_buf + 4;
    uint32_t *L = L_buf + 4;

    L[-4] = cvL[0]; L[-3] = cvL[3]; L[-2] = cvL[2]; L[-1] = cvL[1];
    L[11] = sh->target[0] - cvL[0];
    L[14] = sh->target[1] - cvL[1];
    L[13] = sh->target[2] - cvL[2];
    L[12] = sh->target[3] - cvL[3];
    L[10] = rotr32(L[14], SL[14]) - M[14] - (L[13] ^ L[12] ^ L[11]);

    for (int t = 0; t <= 5; ++t) {
        L[t] = rotl32(L[t-4] + (L[t-1] ^ L[t-2] ^ L[t-3]) + M[t], SL[t]);
    }
    R[4] = R4;
    M[13] = sh->c_M13 - R4;
    M[9]  = rotr32(R4, SR[4]) - sh->c_M9;
    L[9]  = R4;
    L[8]  = L8;
    L[7]  = rotr32(L[11], SL[11]) - M[11] - (L[10] ^ L[9] ^ L[8]);
    uint32_t U = sh->c_M9 - L[5];
    L[6]  = U ^ L[8] ^ L[7];
    M[6]  = rotr32(L[6], SL[6]) - L[2] - (L[5] ^ L[4] ^ L[3]);
    R[9]  = rotl32(sh->c_R9_base + M[6], SR[9]);
    M[7]  = rotr32(L[7], SL[7]) - L[3] - (L[6] ^ L[5] ^ L[4]);
    R[-2] = sh->c_Rm2_base - M[7];
    R[13] = sh->target[6] - R[-2];
    M[10] = rotr32(R[13], SR[13]) - R[9] - sh->c_M10_R;
    M[12] = rotr32(L[12], SL[12]) - L[8] - (L[11] ^ L[10] ^ L[9]);

    cv_out[0] = cvL[0]; cv_out[1] = cvL[1]; cv_out[2] = cvL[2]; cv_out[3] = cvL[3];
    cv_out[4] = R[-4];  cv_out[5] = R[-1];  cv_out[6] = R[-2];  cv_out[7] = R[-3];

    uint32_t h[8];
    memcpy(h, cv_out, sizeof(h));
    rmd256_compress15(h, M);
    if (memcmp(h, sh->target, 32) != 0) return false;
    if ((M[13] >> 24) != 0x80u || M[14] != 952u || M[15] != 0u) return false;
    memcpy(M2_out, M, sizeof(M));
    return true;
}

static bool solve_block2(const uint32_t target[8], int threads, uint64_t seed,
                         uint32_t cv_out[8], uint32_t M2_out[16], uint64_t *iters_out) {
    b2_shared_t sh;
    init_b2_shared(&sh, target);

    atomic_int found = 0;
    pthread_t th[16];
    b2_worker_t args[16];
    for (int t = 0; t < threads; ++t) {
        memset(&args[t], 0, sizeof(args[t]));
        args[t].sh = &sh;
        args[t].seed = seed + 1337ULL;
        args[t].tid = t;
        args[t].threads = threads;
        args[t].found = &found;
        pthread_create(&th[t], NULL, b2_worker_fn, &args[t]);
    }
    uint64_t total_iters = 0;
    for (int t = 0; t < threads; ++t) {
        pthread_join(th[t], NULL);
        total_iters += args[t].iters;
    }
    *iters_out = total_iters;
    if (!atomic_load(&found)) return false;
    for (int t = 0; t < threads; ++t) {
        if (reconstruct_b2(&sh, args[t].found_cvL, args[t].found_L8, args[t].found_R4, cv_out, M2_out)) {
            return true;
        }
    }
    return false;
}

/* ===================== BLOCK 1 SOLVER (IV -> arbitrary 256-bit CV) ===================== */

typedef struct {
    uint32_t cv[8];
    uint32_t R_base[19];
    uint32_t L_base[19];
    uint32_t M_const[16];
    uint32_t L0;
    uint32_t L10, L9;
    uint32_t c_M8, c_M1, c_M10, c_M3;
    uint32_t R11, R12, R9, R8;
    uint32_t c_L10_base, c_L9_base;
} b1_inst_t;

static void build_b1_instance(b1_inst_t *in, const uint32_t cv[8], uint64_t seed) {
    memset(in, 0, sizeof(*in));
    memcpy(in->cv, cv, 32);
    uint64_t rng = seed ^ 0xA24BAED4963EE407ULL;
    if (rng == 0) rng = 1;

    uint32_t *L = in->L_base + 4;
    uint32_t *R = in->R_base + 4;
    L[-4] = RMD256_IV[0]; L[-3] = RMD256_IV[3]; L[-2] = RMD256_IV[2]; L[-1] = RMD256_IV[1];
    R[-4] = RMD256_IV[4]; R[-3] = RMD256_IV[7]; R[-2] = RMD256_IV[6]; R[-1] = RMD256_IV[5];

    L[11] = cv[0] - RMD256_IV[0];
    L[14] = cv[1] - RMD256_IV[1];
    L[13] = cv[2] - RMD256_IV[2];
    L[12] = cv[3] - RMD256_IV[3];
    R[11] = cv[4] - RMD256_IV[4];
    R[14] = cv[5] - RMD256_IV[5];
    R[13] = cv[6] - RMD256_IV[6];
    R[12] = cv[7] - RMD256_IV[7];

    R[0] = 0u;
    R[1] = 0xFFFFFFFFu;
    R[3] = R[4] = 0u;
    R[5] = 0xFFFFFFFFu;
    R[7] = R[8] = (uint32_t)splitmix64(&rng);
    R[9] = (uint32_t)splitmix64(&rng);

    uint32_t *M = in->M_const;
    M[5]  = rotr32(R[0], SR[0]) - R[-4] - f3(R[-1], R[-2], R[-3]) - KR0;
    M[14] = rotr32(R[1], SR[1]) - R[-3] - f3(R[0],  R[-1], R[-2]) - KR0;
    M[0]  = rotr32(R[3], SR[3]) - R[-1] - R[1] - KR0;
    M[9]  = rotr32(R[4], SR[4]) - R[0]  - R[3] - KR0;
    M[2]  = rotr32(R[5], SR[5]) - R[1]  - R[4] - KR0;
    M[4]  = rotr32(R[7], SR[7]) - R[3]  - R[5] - KR0;
    M[13] = rotr32(R[8], SR[8]) - R[4]  - R[7] - KR0;
    M[6]  = rotr32(R[9], SR[9]) - R[5]  - R[8] - KR0;

    L[0]  = rotl32(L[-4] + (L[-1] ^ L[-2] ^ L[-3]) + M[0], SL[0]);
    L[10] = rotr32(L[14], SL[14]) - M[14] - (L[13] ^ L[12] ^ L[11]);
    L[9]  = rotr32(L[13], SL[13]) - M[13] - (L[12] ^ L[11] ^ L[10]);

    in->L0 = L[0];
    in->L10 = L[10];
    in->L9 = L[9];
    in->c_M8  = rotr32(R[11], SR[11]) - R[7] - KR0;
    in->c_M1  = rotr32(R[12], SR[12]) - R[8] - KR0;
    in->c_M10 = rotr32(R[13], SR[13]) - R[9] - KR0;
    in->c_M3  = rotr32(R[14], SR[14]) - f3(R[13], R[12], R[11]) - KR0;
    in->R11 = R[11]; in->R12 = R[12]; in->R9 = R[9]; in->R8 = R[8];
    in->c_L10_base = rotr32(L[10], SL[10]);
    in->c_L9_base  = rotr32(L[9], SL[9]) - M[9];
}

typedef struct {
    const b1_inst_t *inst;
    uint32_t start;
    uint32_t stride;
    atomic_int *found;
    uint32_t found_R10;
    uint32_t found_L8;
    uint64_t iters;
} b1_worker_t;

static void *b1_worker_fn(void *arg_v) {
    b1_worker_t *arg = (b1_worker_t *)arg_v;
    const b1_inst_t *in = arg->inst;
    const uint32_t *L_c = in->L_base + 4;
    const uint32_t *M = in->M_const;

    const uint32_t Lm3 = L_c[-3], Lm2 = L_c[-2], Lm1 = L_c[-1], L0 = in->L0;
    const uint32_t L9 = in->L9;
    const uint32_t M2 = M[2], M4 = M[4], M5 = M[5], M6 = M[6];
    const uint32_t c_M1 = in->c_M1, c_M3 = in->c_M3, c_M8 = in->c_M8, c_M10 = in->c_M10;
    const uint32_t R11 = in->R11, R12 = in->R12, R9 = in->R9, R8 = in->R8;
    const uint32_t c_L10_base = in->c_L10_base, c_L9_base = in->c_L9_base;
    const uint32_t c_L1_base = Lm3 + (L0 ^ Lm1 ^ Lm2);

    uint64_t cnt = 0;
    for (uint64_t r10_v = arg->start; r10_v < (1ULL << 32); r10_v += arg->stride) {
        if ((cnt & 0xFFFFu) == 0u) {
            if (atomic_load_explicit(arg->found, memory_order_relaxed)) break;
        }
        ++cnt;
        uint32_t R10 = (uint32_t)r10_v;
        uint32_t M1  = c_M1  - f3(R11, R10, R9);
        uint32_t M10 = c_M10 - f3(R12, R11, R10);
        uint32_t M3  = c_M3  - R10;

        uint32_t L1 = rotl32(c_L1_base + M1, 14);
        uint32_t L2 = rotl32(Lm2 + (L1 ^ L0  ^ Lm1) + M2, 15);
        uint32_t L3 = rotl32(Lm1 + (L2 ^ L1  ^ L0)  + M3, 12);
        uint32_t L4 = rotl32(L0  + (L3 ^ L2  ^ L1)  + M4, 5);
        uint32_t L5 = rotl32(L1  + (L4 ^ L3  ^ L2)  + M5, 8);
        uint32_t L6 = rotl32(L2  + (L5 ^ L4  ^ L3)  + M6, 7);

        uint32_t w10 = (c_L10_base - M10 - L6) ^ L9;
        uint32_t U   = c_L9_base - L5;
        uint32_t w9  = U ^ L6;
        if (w10 == w9) {
            uint32_t M8 = c_M8 - f3(R10, R9, R8);
            uint32_t sols[4];
            int nsol = solve_L8_eq(U ^ L5, M8 + L4, sols);
            if (nsol > 0) {
                if (!atomic_exchange(arg->found, 1)) {
                    arg->found_R10 = R10;
                    arg->found_L8 = sols[0];
                }
                arg->iters = cnt;
                return NULL;
            }
        }
    }
    arg->iters = cnt;
    return NULL;
}

static bool reconstruct_b1(const b1_inst_t *in, uint32_t R10, uint32_t L8, uint32_t M1_out[16]) {
    uint32_t R_buf[19], L_buf[19], M[16];
    memcpy(R_buf, in->R_base, sizeof(R_buf));
    memcpy(L_buf, in->L_base, sizeof(L_buf));
    memcpy(M, in->M_const, sizeof(M));
    uint32_t *R = R_buf + 4;
    uint32_t *L = L_buf + 4;

    R[10] = R10;
    M[8]  = rotr32(R[11], SR[11]) - R[7]  - f3(R[10], R[9],  R[8])  - KR0;
    M[1]  = rotr32(R[12], SR[12]) - R[8]  - f3(R[11], R[10], R[9])  - KR0;
    M[10] = rotr32(R[13], SR[13]) - R[9]  - f3(R[12], R[11], R[10]) - KR0;
    M[3]  = rotr32(R[14], SR[14]) - R[10] - f3(R[13], R[12], R[11]) - KR0;

    for (int t = 0; t <= 6; ++t) {
        L[t] = rotl32(L[t-4] + (L[t-1] ^ L[t-2] ^ L[t-3]) + M[t], SL[t]);
    }
    uint32_t U = rotr32(L[9], SL[9]) - M[9] - L[5];
    L[8] = L8;
    L[7] = U ^ L[8] ^ L[6];
    M[7]  = rotr32(L[7],  SL[7])  - L[3] - (L[6]  ^ L[5]  ^ L[4]);
    M[11] = rotr32(L[11], SL[11]) - L[7] - (L[10] ^ L[9]  ^ L[8]);
    M[12] = rotr32(L[12], SL[12]) - L[8] - (L[11] ^ L[10] ^ L[9]);
    R[2]  = rotl32(R[-2] + f3(R[1], R[0], R[-1]) + M[7]  + KR0, SR[2]);
    R[6]  = rotl32(R[2]  + f3(R[5], R[4], R[3])  + M[11] + KR0, SR[6]);
    M[15] = rotr32(R[10], SR[10]) - R[6] - f3(R[9], R[8], R[7]) - KR0;

    uint32_t h[8];
    memcpy(h, RMD256_IV, sizeof(h));
    rmd256_compress15(h, M);
    if (memcmp(h, in->cv, 32) != 0) return false;
    memcpy(M1_out, M, sizeof(M));
    return true;
}

static bool solve_block1(const uint32_t cv[8], int threads, uint64_t seed,
                         uint32_t M1_out[16], uint64_t *iters_out) {
    uint64_t total_iters = 0;
    for (uint64_t attempt = 0; attempt < 64; ++attempt) {
        b1_inst_t inst;
        build_b1_instance(&inst, cv, seed + attempt * 1013ULL);
        atomic_int found = 0;
        pthread_t th[16];
        b1_worker_t args[16];
        for (int t = 0; t < threads; ++t) {
            args[t].inst = &inst;
            args[t].start = (uint32_t)t;
            args[t].stride = (uint32_t)threads;
            args[t].found = &found;
            args[t].found_R10 = args[t].found_L8 = 0;
            args[t].iters = 0;
            pthread_create(&th[t], NULL, b1_worker_fn, &args[t]);
        }
        for (int t = 0; t < threads; ++t) {
            pthread_join(th[t], NULL);
            total_iters += args[t].iters;
        }
        if (atomic_load(&found)) {
            for (int t = 0; t < threads; ++t) {
                if (reconstruct_b1(&inst, args[t].found_R10, args[t].found_L8, M1_out)) {
                    *iters_out = total_iters;
                    return true;
                }
            }
        }
    }
    *iters_out = total_iters;
    return false;
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static bool solve_full(const uint32_t target[8], int threads, uint64_t seed,
                       uint8_t msg_out[119], double *t_b2, double *t_b1,
                       uint64_t *it_b2, uint64_t *it_b1) {
    if (threads < 1) threads = 1;
    if (threads > 16) threads = 16;

    uint32_t cv[8], M2[16], M1[16];
    double t0 = now_sec();
    if (!solve_block2(target, threads, seed, cv, M2, it_b2)) return false;
    *t_b2 = now_sec() - t0;

    double t1 = now_sec();
    if (!solve_block1(cv, threads, seed + 777ULL, M1, it_b1)) return false;
    *t_b1 = now_sec() - t1;

    uint8_t buf[128];
    for (int i = 0; i < 16; ++i) {
        buf[4 * i]          = (uint8_t)(M1[i] & 0xFFu);
        buf[4 * i + 1]      = (uint8_t)((M1[i] >> 8) & 0xFFu);
        buf[4 * i + 2]      = (uint8_t)((M1[i] >> 16) & 0xFFu);
        buf[4 * i + 3]      = (uint8_t)((M1[i] >> 24) & 0xFFu);
        buf[64 + 4 * i]     = (uint8_t)(M2[i] & 0xFFu);
        buf[64 + 4 * i + 1] = (uint8_t)((M2[i] >> 8) & 0xFFu);
        buf[64 + 4 * i + 2] = (uint8_t)((M2[i] >> 16) & 0xFFu);
        buf[64 + 4 * i + 3] = (uint8_t)((M2[i] >> 24) & 0xFFu);
    }
    memcpy(msg_out, buf, 119);

    uint32_t h[8];
    ripemd256_n15_119b_hash(h, msg_out);
    return memcmp(h, target, 32) == 0;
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

static int run_self_test(void) {
    uint32_t target[8] = {
        0x11223344u, 0x55667788u, 0x99AABBCCu, 0xDDEEFF00u,
        0x01234567u, 0x89ABCDEFu, 0xCAFEBABEu, 0xDEADBEEFu
    };
    uint8_t msg[119];
    double tb2 = 0, tb1 = 0;
    uint64_t itb2 = 0, itb1 = 0;
    if (!solve_full(target, 3, 1, msg, &tb2, &tb1, &itb2, &itb1)) {
        fprintf(stderr, "RIPEMD-256 N=15 2-block self-test FAILED\n");
        return 1;
    }
    printf("self-test RIPEMD-256 N=15 (2-block 119B): PASS (total=%.3fs, b2=%.3fs [%" PRIu64 " R4s, %.1fM/s], b1=%.3fs [%" PRIu64 " iters, %.1fM/s])\n",
           tb2 + tb1, tb2, itb2, (double)itb2 / (tb2 * 1e6),
           tb1, itb1, (double)itb1 / (tb1 * 1e6));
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
    uint8_t msg[119];
    double tb2 = 0, tb1 = 0;
    uint64_t itb2 = 0, itb1 = 0;
    if (!solve_full(target, threads, seed, msg, &tb2, &tb1, &itb2, &itb1)) {
        fprintf(stderr, "No solution found.\n");
        return 2;
    }
    printf("SOLVED mode=RIPEMD-256-2blk steps=15 threads=%d time=%.3fs b2=%.3fs b1=%.3fs itb2=%" PRIu64 " itb1=%" PRIu64 " target=%s msg=",
           threads, tb2 + tb1, tb2, tb1, itb2, itb1, target_hex);
    for (int i = 0; i < 119; ++i) printf("%02x", msg[i]);
    printf("\n");
    return 0;
}
