/*
 * Standalone CPU Preimage Solver for 11-Step RIPEMD-320 (22 / 160 Total Steps)
 * Modes:
 *   Default:    2-Block Standard-Padded 119-Byte Message, Standard IV, Arbitrary 320-Bit Target
 *   --unpadded: 1-Block 64-Byte Compression Function, Standard IV, Arbitrary 320-Bit Target
 *
 * Algebraic Method:
 *   - Block 2 (Free CV -> Target, 119-byte padded: M14=952, M15=0, M13[31:24]=0x80):
 *     * Right branch: Zero bindings, zero checks. Select cvR[0..4], R0, R2, R4, and
 *       M13 = 0x80000000 | r24; solve R5 (step R10, M15=0), R3 (step R8, M13), and
 *       R1 (step R1, M14=952) in closed form, determining all 7 shared words M[0,2,4,5,6,7,9].
 *     * Left branch: Fix 4 registers L4 = L5 = L7 = 0, L6 = 0xffffffff (determining
 *       cvL[0], cvL[4]). This linearizes step L9 into L9 = ROTL(~L8 + M9, 13), so
 *       combining steps L9 and L2 modulo N = 2^32 - 1 cancels the rotation shift
 *       (19 + 13 = 32) into 3 * L8 == base + nu (mod N) (gcd = 3, 16 exact carry
 *       offsets covering 100% of solutions, partitioned by base mod 3). Sweeping L3
 *       solves L2, L1, L0, cvL[1], L8, L9 explicitly and checks only step L0 (2^32).
 *   - Block 1 (Standard IV -> exact 320-bit CV, unpadded 64 B; also used for --unpadded):
 *     * Fix 4 Right registers R0 = 0, R2 = 0xffffffff, R3 = 0, R4 = 0, which kills
 *       R1 in steps R3/R4 and kills R5 in step R7, fixing M[0,4,5,9] and L0 as constants.
 *     * For outer L5 (giving L4 from L9), eliminating L3 between steps L4 and L5 yields
 *       the exact GF(2) linear equation L2 ^ ROTL(L2, 10) == RHS(L1), inverted in 4
 *       branchless prefix-XOR steps (1/4 parity filter x 4 solutions = 1.000 L2 per L1).
 *       Solving L3, M7 -> R1, M6 -> R5, M2 leaves only step R5 as a single 32-bit check (2^32).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread ripemd320_n11_2blk_solver.c -o ripemd320_n11_2blk_solver
 */

#define _POSIX_C_SOURCE 200809L

#include <inttypes.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const uint32_t RMD320_IV[10] = {
    0x67452301u, 0xEFCDAB89u, 0x98BADCFEu, 0x10325476u, 0xC3D2E1F0u,
    0x76543210u, 0xFEDCBA98u, 0x89ABCDEFu, 0x01234567u, 0x3C2D1E0Fu
};

static const uint32_t KR0 = 0x50A28BE6u;
static const unsigned RL[11] = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10 };
static const unsigned RR[11] = { 5, 14, 7, 0, 9, 2, 11, 4, 13, 6, 15 };
static const unsigned SL[11] = { 11, 14, 15, 12, 5, 8, 7, 9, 11, 13, 14 };
static const unsigned SR[11] = { 8, 9, 9, 11, 13, 15, 15, 5, 7, 7, 8 };

static inline uint32_t rotl32(uint32_t x, unsigned n) {
    return (x << n) | (x >> (32u - n));
}

static inline uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32u - n));
}

static inline uint32_t f4(uint32_t b, uint32_t c, uint32_t d) {
    return b ^ (c | ~d);
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static uint64_t splitmix64(uint64_t *s) {
    uint64_t z = (*s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static void rmd320_n11_compress(const uint32_t st_in[10], const uint32_t X[16], uint32_t st_out[10]) {
    uint32_t al = st_in[0], bl = st_in[1], cl = st_in[2], dl = st_in[3], el = st_in[4];
    uint32_t ar = st_in[5], br = st_in[6], cr = st_in[7], dr = st_in[8], er = st_in[9];
    for (unsigned t = 0; t < 11u; t++) {
        uint32_t tl = rotl32(al + (bl ^ cl ^ dl) + X[RL[t]], SL[t]) + el;
        al = el; el = dl; dl = rotl32(cl, 10); cl = bl; bl = tl;

        uint32_t tr = rotl32(ar + f4(br, cr, dr) + X[RR[t]] + KR0, SR[t]) + er;
        ar = er; er = dr; dr = rotl32(cr, 10); cr = br; br = tr;
    }
    st_out[0] = st_in[0] + al; st_out[1] = st_in[1] + bl; st_out[2] = st_in[2] + cl;
    st_out[3] = st_in[3] + dl; st_out[4] = st_in[4] + el;
    st_out[5] = st_in[5] + ar; st_out[6] = st_in[6] + br; st_out[7] = st_in[7] + cr;
    st_out[8] = st_in[8] + dr; st_out[9] = st_in[9] + er;
}

static void words_to_bytes(const uint32_t X[16], uint8_t *out, size_t nbytes) {
    for (size_t i = 0; i < nbytes; i++) {
        out[i] = (uint8_t)((X[i / 4] >> (8u * (i % 4))) & 0xFFu);
    }
}

static void bytes_to_words(const uint8_t blk[64], uint32_t X[16]) {
    for (int i = 0; i < 16; i++) {
        X[i] = ((uint32_t)blk[4 * i]) |
               ((uint32_t)blk[4 * i + 1] << 8) |
               ((uint32_t)blk[4 * i + 2] << 16) |
               ((uint32_t)blk[4 * i + 3] << 24);
    }
}

static void rmd320_n11_hash119(const uint8_t msg119[119], uint32_t out[10]) {
    uint32_t X1[16], X2[16];
    bytes_to_words(msg119, X1);
    uint8_t blk2[64];
    memcpy(blk2, msg119 + 64, 55);
    blk2[55] = 0x80u;
    memset(blk2 + 56, 0, 8);
    blk2[56] = (uint8_t)(952u & 0xFFu);
    blk2[57] = (uint8_t)((952u >> 8) & 0xFFu);
    bytes_to_words(blk2, X2);

    uint32_t cv[10];
    rmd320_n11_compress(RMD320_IV, X1, cv);
    rmd320_n11_compress(cv, X2, out);
}

/* ============================================================================
 * BLOCK 2: Free CV -> Arbitrary 320-Bit Target (119 B Padded: M14=952, M15=0, M13[31:24]=0x80)
 * ============================================================================ */

static const uint32_t ALL_NUS[16] = {
    0x0107ffffu, 0x0107fdffu, 0x0007ffffu, 0x00080000u,
    0xfffffdfeu, 0x0007fdffu, 0xfffffffeu, 0x01080000u,
    0x00ffffffu, 0x0107fe00u, 0x0007fe00u, 0x00fffdffu,
    0x01000000u, 0xfffffdffu, 0x00000000u, 0x00fffe00u
};

static inline uint32_t modN_u64(uint64_t x) {
    uint64_t s = (x & 0xFFFFFFFFULL) + (x >> 32);
    s = (s & 0xFFFFFFFFULL) + (s >> 32);
    if (s >= 0xFFFFFFFFULL) s -= 0xFFFFFFFFULL;
    return (uint32_t)s;
}

static inline uint32_t div3_u32(uint32_t x) {
    /* Exact for all x < 2^32 */
    return (uint32_t)(((uint64_t)x * 0xAAAAAAABULL) >> 33);
}

typedef struct {
    uint32_t target[10];
    uint32_t cvR[5];
    uint32_t M[16]; /* M[0,2,4,5,6,7,9,11,13,14,15] fixed by Right branch */
    uint32_t cvL0, cvL4;
    uint32_t c_base_const; /* (rotl(T2, 19) - M9 + 1) mod N */
    uint32_t c_l7_sub;     /* 0xFFFFFFFFu + M7 */
    uint32_t c_l0_sub;     /* cvL0 + M0 */
    uint32_t nu_tbl[3][6];
    int nu_cnt[3];
} B2Ctx;

static void build_b2_space(B2Ctx *c, const uint32_t target[10], uint64_t *rng) {
    for (int i = 0; i < 10; i++) c->target[i] = target[i];
    for (int i = 0; i < 5; i++) c->cvR[i] = (uint32_t)splitmix64(rng);

    /* Right branch indices offset by +5 so R_arr[idx+5] == R[idx] for idx in -5..10 */
    uint32_t Rr[16], tR[16];
    memset(Rr, 0, sizeof(Rr));
    memset(tR, 0, sizeof(tR));

    tR[0] = c->cvR[0]; /* -5 */
    tR[1] = c->cvR[4]; /* -4 */
    tR[2] = c->cvR[3]; /* -3 */
    Rr[3] = c->cvR[2]; tR[3] = rotl32(Rr[3], 10); /* -2 */
    Rr[4] = c->cvR[1]; tR[4] = rotl32(Rr[4], 10); /* -1 */

    tR[11] = target[5] - c->cvR[0]; Rr[11] = rotr32(tR[11], 10); /* R6 */
    Rr[15] = target[6] - c->cvR[1]; tR[15] = rotl32(Rr[15], 10); /* R10 */
    Rr[14] = target[7] - c->cvR[2]; tR[14] = rotl32(Rr[14], 10); /* R9 */
    tR[13] = target[8] - c->cvR[3]; Rr[13] = rotr32(tR[13], 10); /* R8 */
    tR[12] = target[9] - c->cvR[4]; Rr[12] = rotr32(tR[12], 10); /* R7 */

    memset(c->M, 0, sizeof(c->M));
    c->M[14] = 952u;
    c->M[15] = 0u;
    c->M[13] = 0x80000000u | ((uint32_t)splitmix64(rng) & 0x00FFFFFFu);

    /* R10 (M15=0) -> R5 */
    tR[10] = rotr32(Rr[15] - tR[11], SR[10]) - f4(Rr[14], Rr[13], tR[12]) - c->M[15] - KR0;
    Rr[10] = rotr32(tR[10], 10);

    /* Pick R4, R0, R2 freely */
    Rr[9] = (uint32_t)splitmix64(rng); tR[9] = rotl32(Rr[9], 10); /* R4 */
    /* R8 (M13) -> R3 */
    tR[8] = rotr32(Rr[13] - tR[9], SR[8]) - f4(Rr[12], Rr[11], tR[10]) - c->M[13] - KR0;
    Rr[8] = rotr32(tR[8], 10);

    Rr[5] = (uint32_t)splitmix64(rng); tR[5] = rotl32(Rr[5], 10); /* R0 */
    /* R1 (M14=952) -> R1 */
    Rr[6] = rotl32(tR[1] + f4(Rr[5], Rr[4], tR[3]) + c->M[14] + KR0, SR[1]) + tR[2];
    tR[6] = rotl32(Rr[6], 10);

    Rr[7] = (uint32_t)splitmix64(rng); tR[7] = rotl32(Rr[7], 10); /* R2 */

    /* Compute all 7 shared words + M11 */
    const unsigned r_steps[8] = { 0, 2, 3, 4, 5, 6, 7, 9 };
    for (int i = 0; i < 8; i++) {
        unsigned t = r_steps[i];
        unsigned k = t + 5u;
        c->M[RR[t]] = rotr32(Rr[k] - tR[k - 4u], SR[t]) - tR[k - 5u]
                      - f4(Rr[k - 1u], Rr[k - 2u], tR[k - 3u]) - KR0;
    }

    c->cvL0 = target[0] - 0xFFFFFFFFu;
    c->cvL4 = target[4];
    c->c_l7_sub = 0xFFFFFFFFu + c->M[7];
    c->c_l0_sub = c->cvL0 + c->M[0];

    /* (rotl(T2, 19) - M9 + 1) mod N */
    uint64_t tmp = (uint64_t)rotl32(target[2], 19) + (0xFFFFFFFFULL - (uint64_t)c->M[9]) + 1ULL;
    c->c_base_const = modN_u64(tmp);

    /* Calibrate top-8 target-conditioned carry-noise offsets (~85-92% coverage, ~2x faster) */
    uint32_t hist[16] = {0};
    uint64_t crng = *rng ^ 0xCAFEBABE12345678ULL;
    const uint32_t T2 = target[2], T3 = target[3], M9 = c->M[9];
    for (int s = 0; s < 4096; s++) {
        uint32_t L8 = (uint32_t)splitmix64(&crng);
        uint32_t B2 = (uint32_t)splitmix64(&crng);
        uint32_t L9 = rotl32(~L8 + M9, 13);
        uint32_t cvL2 = T2 - L9;
        uint32_t cvL3 = T3 - rotl32(L8, 10);
        uint32_t L2 = rotl32(cvL3 + B2, 15) + rotl32(cvL2, 10);
        uint64_t bsum = (uint64_t)rotl32(T3 + B2, 24)
                        + (0xFFFFFFFFULL - (uint64_t)rotl32(L2, 9))
                        + (uint64_t)c->c_base_const;
        uint32_t base = modN_u64(bsum);
        uint32_t nu = modN_u64(3ULL * (uint64_t)L8 + (0xFFFFFFFFULL - (uint64_t)base));
        for (int j = 0; j < 16; j++) {
            if (ALL_NUS[j] == nu) { hist[j]++; break; }
        }
    }
    int order[16];
    for (int j = 0; j < 16; j++) order[j] = j;
    for (int i = 0; i < 8; i++) {
        int best_j = i;
        for (int j = i + 1; j < 16; j++) {
            if (hist[order[j]] > hist[order[best_j]]) best_j = j;
        }
        int sw = order[i]; order[i] = order[best_j]; order[best_j] = sw;
    }
    c->nu_cnt[0] = c->nu_cnt[1] = c->nu_cnt[2] = 0;
    for (int i = 0; i < 8; i++) {
        uint32_t nu = ALL_NUS[order[i]];
        uint32_t r = (3u - (nu % 3u)) % 3u;
        c->nu_tbl[r][c->nu_cnt[r]++] = nu;
    }
}

static bool b2_reconstruct_and_verify(const B2Ctx *c, uint32_t L3, uint32_t L8,
                                      uint32_t out_cv[10], uint32_t out_M[16]) {
    uint32_t L[16], tL[16];
    memset(L, 0, sizeof(L));
    memset(tL, 0, sizeof(tL));

    L[9]  = 0u;          tL[9]  = 0u;          /* L4 */
    L[10] = 0u;          tL[10] = 0u;          /* L5 */
    L[11] = 0xFFFFFFFFu; tL[11] = 0xFFFFFFFFu; /* L6 */
    L[12] = 0u;          tL[12] = 0u;          /* L7 */
    tL[0] = c->cvL0;
    tL[1] = c->cvL4;

    L[8] = L3; tL[8] = rotl32(L3, 10);
    tL[7] = rotr32(0u - tL[8], SL[7]) - c->c_l7_sub;
    L[7]  = rotr32(tL[7], 10);
    tL[6] = rotr32(0xFFFFFFFFu - tL[7], SL[6]) - tL[8] - c->M[6];
    L[6]  = rotr32(tL[6], 10);
    tL[5] = rotr32(0u - tL[6], SL[5]) - (L[8] ^ tL[7]) - c->M[5];
    L[5]  = rotr32(tL[5], 10);
    tL[4] = rotr32(0u - tL[5], SL[4]) - (L[8] ^ L[7] ^ tL[6]) - c->M[4];
    L[4]  = rotr32(tL[4], 10);
    L[15] = c->target[1] - L[4]; tL[15] = rotl32(L[15], 10);

    L[13] = L8; tL[13] = rotl32(L8, 10);
    L[14] = rotl32(~L8 + c->M[9], 13); tL[14] = rotl32(L[14], 10);
    L[3]  = c->target[2] - L[14]; tL[3] = rotl32(L[3], 10); /* cvL2 = L[-2] */
    tL[2] = c->target[3] - tL[13];                           /* cvL3 = tL[-3] */

    for (int i = 0; i < 16; i++) out_M[i] = c->M[i];
    const unsigned l_only[4] = { 1, 3, 8, 10 };
    for (int i = 0; i < 4; i++) {
        unsigned t = l_only[i];
        unsigned k = t + 5u;
        out_M[t] = rotr32(L[k] - tL[k - 4u], SL[t]) - tL[k - 5u]
                   - (L[k - 1u] ^ L[k - 2u] ^ tL[k - 3u]);
    }
    out_M[12] = 0u;

    out_cv[0] = tL[0];
    out_cv[1] = L[4];
    out_cv[2] = L[3];
    out_cv[3] = tL[2];
    out_cv[4] = tL[1];
    for (int i = 0; i < 5; i++) out_cv[5 + i] = c->cvR[i];

    uint32_t check[10];
    rmd320_n11_compress(out_cv, out_M, check);
    for (int i = 0; i < 10; i++) {
        if (check[i] != c->target[i]) return false;
    }
    return (out_M[14] == 952u) && (out_M[15] == 0u) && ((out_M[13] >> 24) == 0x80u);
}

typedef struct {
    const B2Ctx *ctx;
    uint32_t start, end;
    _Atomic bool *found;
    _Atomic uint64_t *iters;
    uint32_t hit_L3, hit_L8;
    bool hit_local;
} B2WorkerArg;

static void *b2_worker(void *arg) {
    B2WorkerArg *wa = (B2WorkerArg *)arg;
    const B2Ctx *c = wa->ctx;
    const uint32_t M2 = c->M[2], M4 = c->M[4], M5 = c->M[5], M6 = c->M[6], M9 = c->M[9];
    const uint32_t c_l7_sub = c->c_l7_sub;
    const uint32_t c_l0_sub = c->c_l0_sub;
    const uint32_t c_base_const = c->c_base_const;
    const uint32_t cvL4 = c->cvL4;
    const uint32_t T2 = c->target[2];
    const uint32_t T3 = c->target[3];
    const uint32_t N3 = 0x55555555u;

    uint64_t local_cnt = 0;
    const uint32_t chunk = 1u << 15;

    for (uint32_t base_i = wa->start; base_i < wa->end; ) {
        if (atomic_load_explicit(wa->found, memory_order_relaxed)) break;
        uint32_t rem = wa->end - base_i;
        uint32_t lim = base_i + (rem < chunk ? rem : chunk);

        for (uint32_t L3 = base_i; L3 < lim; L3++) {
            const uint32_t tL3 = rotl32(L3, 10);
            const uint32_t tL2 = rotr32(0u - tL3, 9) - c_l7_sub;
            const uint32_t L2  = rotr32(tL2, 10);
            const uint32_t tL1 = rotr32(0xFFFFFFFFu - tL2, 7) - tL3 - M6;
            const uint32_t L1  = rotr32(tL1, 10);
            const uint32_t tL0 = rotr32(0u - tL1, 8) - (L3 ^ tL2) - M5;
            const uint32_t L0  = rotr32(tL0, 10);
            const uint32_t tLm1 = rotr32(0u - tL0, 5) - (L3 ^ L2 ^ tL1) - M4;
            const uint32_t Lm1 = rotr32(tLm1, 10);

            const uint32_t B2 = (L1 ^ L0 ^ tLm1) + M2;
            const uint32_t l0_rhs = (rotr32(L0 - cvL4, 11) - c_l0_sub) ^ Lm1;

            uint64_t bsum = (uint64_t)rotl32(T3 + B2, 24)
                            + (0xFFFFFFFFULL - (uint64_t)rotl32(L2, 9))
                            + (uint64_t)c_base_const;
            const uint32_t base = modN_u64(bsum);
            const uint32_t bmod3 = base - 3u * div3_u32(base);

            const uint32_t *nus = c->nu_tbl[bmod3];
            const int ncnt = c->nu_cnt[bmod3];

            for (int ni = 0; ni < ncnt; ni++) {
                uint64_t s = (uint64_t)base + (uint64_t)nus[ni];
                if (s >= 0xFFFFFFFFULL) s -= 0xFFFFFFFFULL;
                const uint32_t q0 = div3_u32((uint32_t)s);
                for (uint32_t k = 0; k < 3u; k++) {
                    const uint32_t L8 = q0 + k * N3;
                    const uint32_t L9 = rotl32(~L8 + M9, 13);
                    const uint32_t cvL2 = T2 - L9;
                    const uint32_t cvL3 = T3 - rotl32(L8, 10);
                    if (__builtin_expect((cvL2 ^ cvL3) == l0_rhs, 0)) {
                        if (rotl32(cvL3 + B2, 15) + rotl32(cvL2, 10) == L2) {
                            wa->hit_L3 = L3;
                            wa->hit_L8 = L8;
                            wa->hit_local = true;
                            atomic_store_explicit(wa->found, true, memory_order_relaxed);
                            local_cnt += (uint64_t)(L3 - base_i) + 1u;
                            atomic_fetch_add_explicit(wa->iters, local_cnt, memory_order_relaxed);
                            return NULL;
                        }
                    }
                }
            }
        }
        local_cnt += (uint64_t)(lim - base_i);
        if (lim == 0u) break;
        base_i = lim;
    }

    atomic_fetch_add_explicit(wa->iters, local_cnt, memory_order_relaxed);
    return NULL;
}

static bool solve_block2(const uint32_t target[10], int nthreads, uint64_t seed,
                         uint32_t out_cv[10], uint32_t out_M2[16],
                         uint64_t *out_iters, int *out_sp) {
    uint64_t rng = seed ^ ((uint64_t)target[0] << 32) ^ target[5] ^ 0xB2B2B2B213579BDFULL;
    _Atomic uint64_t total_iters = 0;

    for (int sp = 0; sp < 10000; sp++) {
        B2Ctx ctx;
        build_b2_space(&ctx, target, &rng);

        _Atomic bool found = false;
        pthread_t th[3];
        B2WorkerArg args[3];
        uint64_t total_space = 1ULL << 32;
        for (int t = 0; t < nthreads; t++) {
            uint64_t s = (total_space * (uint64_t)t) / (uint64_t)nthreads;
            uint64_t e = (total_space * (uint64_t)(t + 1)) / (uint64_t)nthreads;
            if (e > 0xFFFFFFFFULL) e = 0xFFFFFFFFULL;
            args[t].ctx = &ctx;
            args[t].start = (uint32_t)s;
            args[t].end = (uint32_t)e;
            args[t].found = &found;
            args[t].iters = &total_iters;
            args[t].hit_L3 = 0;
            args[t].hit_L8 = 0;
            args[t].hit_local = false;
            pthread_create(&th[t], NULL, b2_worker, &args[t]);
        }
        for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);

        for (int t = 0; t < nthreads; t++) {
            if (args[t].hit_local) {
                if (b2_reconstruct_and_verify(&ctx, args[t].hit_L3, args[t].hit_L8, out_cv, out_M2)) {
                    *out_iters = atomic_load(&total_iters);
                    *out_sp = sp;
                    return true;
                }
            }
        }
    }
    return false;
}

/* ============================================================================
 * BLOCK 1: Standard IV -> Arbitrary 320-Bit CV (Unpadded 64 B)
 * ============================================================================ */

typedef struct {
    uint32_t cv[10];
    uint32_t L[16], tL[16]; /* L[0], L[4..10], L[-1..-2], tL[-5..-1] */
    uint32_t Rr[16], tR[16]; /* R0=0, R2=~0, R3=0, R4=0, R[6..10], R[-1..-2] */
    uint32_t M0, M4, M5, M9;
    uint32_t A;
    uint32_t c_rhs_xor;   /* L4 ^ A */
    uint32_t c_l5_sub;    /* tL0 + M5 */
    uint32_t c_l7_xor;    /* L6 ^ L5 ^ tL4 */
    uint32_t c_r2_base;   /* rotr(R2 - tR[-2], 9) - tR[-3] - KR0 */
    uint32_t c_r2_mask;   /* R0 | ~tR[-1] = ~tR[-1] */
    uint32_t c_l6_xor;    /* L5 ^ L4 */
    uint32_t c_r9_base;   /* tR4 + f4(R8, R7, tR6) + KR0 */
    uint32_t c_l2_sub;    /* tL[-3] */
    uint32_t c_r5_inbase; /* tR0 + f4(R4, R3, tR2) + KR0 = 0 + (0 ^ (0 | ~(~0))) + KR0 = KR0 */
} B1Ctx;

static void build_b1_space(B1Ctx *c, const uint32_t cv[10], uint64_t *rng) {
    for (int i = 0; i < 10; i++) c->cv[i] = cv[i];
    memset(c->L, 0, sizeof(c->L));
    memset(c->tL, 0, sizeof(c->tL));
    memset(c->Rr, 0, sizeof(c->Rr));
    memset(c->tR, 0, sizeof(c->tR));

    c->tL[0] = RMD320_IV[0];
    c->tL[1] = RMD320_IV[4];
    c->tL[2] = RMD320_IV[3];
    c->L[3]  = RMD320_IV[2]; c->tL[3] = rotl32(c->L[3], 10);
    c->L[4]  = RMD320_IV[1]; c->tL[4] = rotl32(c->L[4], 10);

    c->tR[0] = RMD320_IV[5];
    c->tR[1] = RMD320_IV[9];
    c->tR[2] = RMD320_IV[8];
    c->Rr[3] = RMD320_IV[7]; c->tR[3] = rotl32(c->Rr[3], 10);
    c->Rr[4] = RMD320_IV[6]; c->tR[4] = rotl32(c->Rr[4], 10);

    c->tL[11] = cv[0] - RMD320_IV[0]; c->L[11] = rotr32(c->tL[11], 10);
    c->L[15]  = cv[1] - RMD320_IV[1]; c->tL[15] = rotl32(c->L[15], 10);
    c->L[14]  = cv[2] - RMD320_IV[2]; c->tL[14] = rotl32(c->L[14], 10);
    c->tL[13] = cv[3] - RMD320_IV[3]; c->L[13] = rotr32(c->tL[13], 10);
    c->tL[12] = cv[4] - RMD320_IV[4]; c->L[12] = rotr32(c->tL[12], 10);

    c->tR[11] = cv[5] - RMD320_IV[5]; c->Rr[11] = rotr32(c->tR[11], 10);
    c->Rr[15] = cv[6] - RMD320_IV[6]; c->tR[15] = rotl32(c->Rr[15], 10);
    c->Rr[14] = cv[7] - RMD320_IV[7]; c->tR[14] = rotl32(c->Rr[14], 10);
    c->tR[13] = cv[8] - RMD320_IV[8]; c->Rr[13] = rotr32(c->tR[13], 10);
    c->tR[12] = cv[9] - RMD320_IV[9]; c->Rr[12] = rotr32(c->tR[12], 10);

    /* Bindings: R0=0, R2=~0, R3=0, R4=0 */
    c->Rr[5] = 0u;          c->tR[5] = 0u;
    c->Rr[7] = 0xFFFFFFFFu; c->tR[7] = 0xFFFFFFFFu;
    c->Rr[8] = 0u;          c->tR[8] = 0u;
    c->Rr[9] = 0u;          c->tR[9] = 0u;

    /* Constant shared words M5, M0, M9, M4 */
    c->M5 = rotr32(0u - c->tR[1], SR[0]) - c->tR[0] - f4(c->Rr[4], c->Rr[3], c->tR[2]) - KR0;
    c->M0 = rotr32(0u - c->tR[4], SR[3]) - c->tR[3] - (0xFFFFFFFFu ^ 0xFFFFFFFFu) - KR0;
    c->M9 = rotr32(0u - 0u,       SR[4]) - c->tR[4] - (0u ^ 0xFFFFFFFFu) - KR0;
    c->M4 = rotr32(c->Rr[12] - 0u, SR[7]) - 0xFFFFFFFFu - (c->Rr[11] ^ 0xFFFFFFFFu) - KR0;

    /* L0 from M0 */
    c->L[5]  = rotl32(c->tL[0] + (c->L[4] ^ c->L[3] ^ c->tL[2]) + c->M0, SL[0]) + c->tL[1];
    c->tL[5] = rotl32(c->L[5], 10);

    /* Outer space selector L5 -> L4 from L9 */
    c->L[10]  = (uint32_t)splitmix64(rng);
    c->tL[10] = rotl32(c->L[10], 10);
    c->tL[9]  = rotr32(c->L[14] - c->tL[10], SL[9]) - (c->L[13] ^ c->L[12] ^ c->tL[11]) - c->M9;
    c->L[9]   = rotr32(c->tL[9], 10);

    c->A = rotr32(c->L[9] - c->tL[5], SL[4]) - c->tL[4] - c->M4;

    c->c_rhs_xor   = c->L[9] ^ c->A;
    c->c_l5_sub    = c->tL[5] + c->M5;
    c->c_l7_xor    = c->L[11] ^ c->L[10] ^ c->tL[9];
    c->c_r2_base   = rotr32(0xFFFFFFFFu - c->tR[3], SR[2]) - c->tR[2] - KR0;
    c->c_r2_mask   = ~c->tR[4];
    c->c_l6_xor    = c->L[10] ^ c->L[9];
    c->c_r9_base   = 0u + f4(c->Rr[13], c->Rr[12], c->tR[11]) + KR0;
    c->c_l2_sub    = c->tL[2];
    c->c_r5_inbase = 0u + f4(0u, 0u, 0xFFFFFFFFu) + KR0;
}

static bool b1_reconstruct_and_verify(const B1Ctx *c, uint32_t L1, uint32_t L2, uint32_t out_M[16]) {
    uint32_t L[16], tL[16], Rr[16], tR[16];
    memcpy(L, c->L, sizeof(L));
    memcpy(tL, c->tL, sizeof(tL));
    memcpy(Rr, c->Rr, sizeof(Rr));
    memcpy(tR, c->tR, sizeof(tR));

    L[6] = L1; tL[6] = rotl32(L1, 10);
    L[7] = L2; tL[7] = rotl32(L2, 10);
    L[8] = c->A ^ L2 ^ tL[6]; tL[8] = rotl32(L[8], 10);

    out_M[0] = c->M0;
    out_M[4] = c->M4;
    out_M[5] = c->M5;
    out_M[9] = c->M9;
    out_M[7] = rotr32(L[12] - tL[8], SL[7]) - tL[7] - c->c_l7_xor;
    Rr[6] = (c->c_r2_base - out_M[7]) ^ c->c_r2_mask;
    tR[6] = rotl32(Rr[6], 10);

    out_M[6] = rotr32(L[11] - tL[7], SL[6]) - tL[6] - (c->c_l6_xor ^ tL[8]);
    tR[10] = Rr[14] - rotl32(c->c_r9_base + out_M[6], SR[9]);
    Rr[10] = rotr32(tR[10], 10);

    out_M[2] = rotr32(L[7] - tL[3], SL[2]) - c->c_l2_sub - (L[6] ^ L[5] ^ tL[4]);

    /* 1-sided words */
    const unsigned l_only[4] = { 1, 3, 8, 10 };
    for (int i = 0; i < 4; i++) {
        unsigned t = l_only[i];
        unsigned k = t + 5u;
        out_M[t] = rotr32(L[k] - tL[k - 4u], SL[t]) - tL[k - 5u]
                   - (L[k - 1u] ^ L[k - 2u] ^ tL[k - 3u]);
    }
    const unsigned r_only[4] = { 1, 6, 8, 10 };
    for (int i = 0; i < 4; i++) {
        unsigned t = r_only[i];
        unsigned k = t + 5u;
        out_M[RR[t]] = rotr32(Rr[k] - tR[k - 4u], SR[t]) - tR[k - 5u]
                       - f4(Rr[k - 1u], Rr[k - 2u], tR[k - 3u]) - KR0;
    }
    out_M[12] = 0u;

    uint32_t check[10];
    rmd320_n11_compress(RMD320_IV, out_M, check);
    for (int i = 0; i < 10; i++) {
        if (check[i] != c->cv[i]) return false;
    }
    return true;
}

typedef struct {
    const B1Ctx *ctx;
    uint32_t start, end;
    _Atomic bool *found;
    _Atomic uint64_t *iters;
    uint32_t hit_L1, hit_L2;
    bool hit_local;
} B1WorkerArg;

static const uint32_t L2_MASKS[4] = { 0x00000000u, 0x55555555u, 0xAAAAAAAAu, 0xFFFFFFFFu };

static void *b1_worker(void *arg) {
    B1WorkerArg *wa = (B1WorkerArg *)arg;
    const B1Ctx *c = wa->ctx;

    const uint32_t L5          = c->L[10];
    const uint32_t L6          = c->L[11];
    const uint32_t L7          = c->L[12];
    const uint32_t L0_x_tLm1   = c->L[5] ^ c->tL[4];
    const uint32_t tLm2        = c->tL[3];
    const uint32_t tLm3        = c->c_l2_sub;
    const uint32_t R9          = c->Rr[14];
    const uint32_t A           = c->A;
    const uint32_t c_rhs_xor   = c->c_rhs_xor;
    const uint32_t c_l5_sub    = c->c_l5_sub;
    const uint32_t c_l7_xor    = c->c_l7_xor;
    const uint32_t c_r2_base   = c->c_r2_base;
    const uint32_t c_r2_mask   = c->c_r2_mask;
    const uint32_t c_l6_xor    = c->c_l6_xor;
    const uint32_t c_r9_base   = c->c_r9_base;
    const uint32_t c_r5_inbase = c->c_r5_inbase;

    uint64_t local_cnt = 0;
    const uint32_t chunk = 1u << 16;

    for (uint32_t base_i = wa->start; base_i < wa->end; ) {
        if (atomic_load_explicit(wa->found, memory_order_relaxed)) break;
        uint32_t rem = wa->end - base_i;
        uint32_t lim = base_i + (rem < chunk ? rem : chunk);

        for (uint32_t L1 = base_i; L1 < lim; L1++) {
            const uint32_t tL1 = rotl32(L1, 10);
            const uint32_t lhs = rotr32(L5 - tL1, 8) - c_l5_sub;
            const uint32_t rhs = lhs ^ tL1 ^ c_rhs_xor;

            /* Fast even & odd bit parity check (1/4 pass, each yields 4 L2s -> 1.000/L1) */
            uint32_t p = rhs;
            p ^= p >> 16;
            p ^= p >> 8;
            p ^= p >> 4;
            p ^= p >> 2;
            if (p & 3u) continue;

            /* 4-step branchless GF(2) inverse for z ^ rotl(z, 10) == rhs */
            uint32_t z = rhs & 0xFFFFFFFCu;
            z ^= rotl32(z, 10) & 0xFFFFFFFCu;
            z ^= rotl32(z, 20) & 0xFFFFF3FCu;
            z ^= rotl32(z,  8) & 0x3FCFF3FCu;
            z ^= rotl32(z, 16) & 0x0FC3F03Cu;

            const uint32_t l2_x_base = L1 ^ L0_x_tLm1;
            const uint32_t A_x_tL1   = A ^ tL1;

            for (int mi = 0; mi < 4; mi++) {
                const uint32_t L2  = z ^ L2_MASKS[mi];
                const uint32_t tL2 = rotl32(L2, 10);
                const uint32_t L3  = A_x_tL1 ^ L2;
                const uint32_t tL3 = rotl32(L3, 10);

                const uint32_t M7  = rotr32(L7 - tL3, 9) - tL2 - c_l7_xor;
                const uint32_t R1  = (c_r2_base - M7) ^ c_r2_mask;
                const uint32_t tR1 = rotl32(R1, 10);

                const uint32_t M6  = rotr32(L6 - tL2, 7) - tL1 - (c_l6_xor ^ tL3);
                const uint32_t tR5 = R9 - rotl32(c_r9_base + M6, 7);
                const uint32_t R5  = rotr32(tR5, 10);

                const uint32_t M2  = rotr32(L2 - tLm2, 15) - tLm3 - l2_x_base;
                const uint32_t R5_chk = rotl32(c_r5_inbase + M2, 15) + tR1;

                if (__builtin_expect(R5_chk == R5, 0)) {
                    wa->hit_L1 = L1;
                    wa->hit_L2 = L2;
                    wa->hit_local = true;
                    atomic_store_explicit(wa->found, true, memory_order_relaxed);
                    local_cnt += (uint64_t)(L1 - base_i) + 1u;
                    atomic_fetch_add_explicit(wa->iters, local_cnt, memory_order_relaxed);
                    return NULL;
                }
            }
        }
        local_cnt += (uint64_t)(lim - base_i);
        if (lim == 0u) break;
        base_i = lim;
    }

    atomic_fetch_add_explicit(wa->iters, local_cnt, memory_order_relaxed);
    return NULL;
}

static bool solve_block1(const uint32_t cv[10], int nthreads, uint64_t seed,
                         uint32_t out_M1[16], uint64_t *out_iters, int *out_sp) {
    uint64_t rng = seed ^ ((uint64_t)cv[0] << 32) ^ cv[5] ^ 0xB1B1B1B12468ACE0ULL;
    _Atomic uint64_t total_iters = 0;

    for (int sp = 0; sp < 10000; sp++) {
        B1Ctx ctx;
        build_b1_space(&ctx, cv, &rng);

        _Atomic bool found = false;
        pthread_t th[3];
        B1WorkerArg args[3];
        uint64_t total_space = 1ULL << 32;
        for (int t = 0; t < nthreads; t++) {
            uint64_t s = (total_space * (uint64_t)t) / (uint64_t)nthreads;
            uint64_t e = (total_space * (uint64_t)(t + 1)) / (uint64_t)nthreads;
            if (e > 0xFFFFFFFFULL) e = 0xFFFFFFFFULL;
            args[t].ctx = &ctx;
            args[t].start = (uint32_t)s;
            args[t].end = (uint32_t)e;
            args[t].found = &found;
            args[t].iters = &total_iters;
            args[t].hit_L1 = 0;
            args[t].hit_L2 = 0;
            args[t].hit_local = false;
            pthread_create(&th[t], NULL, b1_worker, &args[t]);
        }
        for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);

        for (int t = 0; t < nthreads; t++) {
            if (args[t].hit_local) {
                if (b1_reconstruct_and_verify(&ctx, args[t].hit_L1, args[t].hit_L2, out_M1)) {
                    *out_iters = atomic_load(&total_iters);
                    *out_sp = sp;
                    return true;
                }
            }
        }
    }
    return false;
}

static bool parse_hex_target(const char *hex, uint32_t out[10]) {
    if (strlen(hex) != 80) return false;
    uint8_t bytes[40];
    for (int i = 0; i < 40; i++) {
        unsigned int v = 0;
        if (sscanf(hex + 2 * i, "%2x", &v) != 1) return false;
        bytes[i] = (uint8_t)v;
    }
    for (int i = 0; i < 10; i++) {
        out[i] = ((uint32_t)bytes[4 * i]) |
                 ((uint32_t)bytes[4 * i + 1] << 8) |
                 ((uint32_t)bytes[4 * i + 2] << 16) |
                 ((uint32_t)bytes[4 * i + 3] << 24);
    }
    return true;
}

static void print_hex(const uint8_t *buf, size_t n) {
    for (size_t i = 0; i < n; i++) printf("%02x", buf[i]);
}

static int run_self_test(int nthreads) {
    uint8_t sample[119];
    for (int i = 0; i < 119; i++) sample[i] = (uint8_t)(i * 13 + 7);
    uint32_t target[10];
    rmd320_n11_hash119(sample, target);

    uint32_t cv[10], M1[16], M2[16];
    uint64_t it2 = 0, it1 = 0;
    int sp2 = 0, sp1 = 0;

    double t0 = now_sec();
    if (!solve_block2(target, nthreads, 0x1122334455667788ULL, cv, M2, &it2, &sp2)) {
        fprintf(stderr, "SELF-TEST FAIL (Block 2)\n");
        return 1;
    }
    double t1 = now_sec();
    if (!solve_block1(cv, nthreads, 0x8877665544332211ULL, M1, &it1, &sp1)) {
        fprintf(stderr, "SELF-TEST FAIL (Block 1)\n");
        return 1;
    }
    double t2 = now_sec();

    uint8_t msg119[119];
    words_to_bytes(M1, msg119, 64);
    words_to_bytes(M2, msg119 + 64, 55);

    uint32_t check[10];
    rmd320_n11_hash119(msg119, check);
    for (int i = 0; i < 10; i++) {
        if (check[i] != target[i]) {
            fprintf(stderr, "SELF-TEST FAIL: digest mismatch\n");
            return 1;
        }
    }
    printf("SELF-TEST PASS (RIPEMD-320 N=11 2-blk 119B): total=%.3fs (b2=%.3fs [%" PRIu64 " L3s, %.1fM/s], b1=%.3fs [%" PRIu64 " L1s, %.1fM/s])\n",
           t2 - t0,
           t1 - t0, it2, (double)it2 / ((t1 - t0) * 1e6),
           t2 - t1, it1, (double)it1 / ((t2 - t1) * 1e6));
    printf("MESSAGE_HEX=");
    print_hex(msg119, 119);
    printf("\n");
    return 0;
}

int main(int argc, char **argv) {
    const char *target_hex = NULL;
    int nthreads = 3;
    uint64_t seed = 0x2026121900000002ULL;
    bool self_test = false;
    bool unpadded = false;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) {
            self_test = true;
        } else if (strcmp(argv[i], "--unpadded") == 0) {
            unpadded = true;
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 0);
        } else {
            fprintf(stderr, "Usage: %s [--self-test] [--unpadded] [--target <80-hex>] [--threads <1..3>] [--seed <u64>]\n", argv[0]);
            return 2;
        }
    }

    if (nthreads < 1) nthreads = 1;
    if (nthreads > 3) nthreads = 3;

    if (self_test) return run_self_test(nthreads);
    if (!target_hex) {
        fprintf(stderr, "Error: --target <80-hex> or --self-test required\n");
        return 2;
    }

    uint32_t target[10];
    if (!parse_hex_target(target_hex, target)) {
        fprintf(stderr, "Error: invalid 80-hex target\n");
        return 2;
    }

    if (unpadded) {
        uint32_t M1[16];
        uint64_t it1 = 0;
        int sp1 = 0;
        double t0 = now_sec();
        if (!solve_block1(target, nthreads, seed, M1, &it1, &sp1)) {
            fprintf(stderr, "SOLVE FAIL\n");
            return 1;
        }
        double dt = now_sec() - t0;
        uint8_t blk[64];
        words_to_bytes(M1, blk, 64);
        printf("SOLVED RIPEMD-320 N=11 unpadded 64B: time=%.3fs spaces=%d iters=%" PRIu64 " rate=%.1fM/s\n",
               dt, sp1 + 1, it1, (double)it1 / (dt * 1e6));
        printf("TARGET_HEX=%s\n", target_hex);
        printf("MESSAGE_HEX=");
        print_hex(blk, 64);
        printf("\n");
        return 0;
    }

    uint32_t cv[10], M1[16], M2[16];
    uint64_t it2 = 0, it1 = 0;
    int sp2 = 0, sp1 = 0;
    double t0 = now_sec();
    if (!solve_block2(target, nthreads, seed, cv, M2, &it2, &sp2)) {
        fprintf(stderr, "SOLVE FAIL (Block 2)\n");
        return 1;
    }
    double t1 = now_sec();
    if (!solve_block1(cv, nthreads, seed ^ 0x55555555AAAAAAAAULL, M1, &it1, &sp1)) {
        fprintf(stderr, "SOLVE FAIL (Block 1)\n");
        return 1;
    }
    double t2 = now_sec();

    uint8_t msg119[119];
    words_to_bytes(M1, msg119, 64);
    words_to_bytes(M2, msg119 + 64, 55);
    uint32_t check[10];
    rmd320_n11_hash119(msg119, check);
    for (int i = 0; i < 10; i++) {
        if (check[i] != target[i]) {
            fprintf(stderr, "INTERNAL VERIFY FAIL\n");
            return 1;
        }
    }

    printf("SOLVED RIPEMD-320 N=11 2-blk 119B: total=%.3fs (b2=%.3fs sp=%d it=%" PRIu64 " %.1fM/s | b1=%.3fs sp=%d it=%" PRIu64 " %.1fM/s)\n",
           t2 - t0,
           t1 - t0, sp2 + 1, it2, (double)it2 / ((t1 - t0) * 1e6),
           t2 - t1, sp1 + 1, it1, (double)it1 / ((t2 - t1) * 1e6));
    printf("TARGET_HEX=%s\n", target_hex);
    printf("MESSAGE_HEX=");
    print_hex(msg119, 119);
    printf("\n");
    return 0;
}
