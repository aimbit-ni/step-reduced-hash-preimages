/*
 * md2_n6.c
 *
 * Standalone portable C11 + ARM64 NEON solver for 6-pass MD2 compression
 * preimages (md2-compress, N = 6 / 18 = 33.33%, standard IV = 00..00).
 *
 * Algebraic acceleration (Diagonal Variable Change + Precomputed Staircase):
 *   Fixing F = M[0..10] (11 bytes) determines the left block, the t-column
 *   x[1..5][47], and the staircase boundary x[1..5][26] directly from (H, TG).
 *   Instead of looping over M[11..15] (65 S-box lookups per candidate), we
 *   re-parameterize by the 5-byte right diagonal:
 *     u1 = x[1][42], u2 = x[2][41], u3 = x[3][40], u4 = x[4][39], v = x[5][27].
 *   Walking left across the fixed columns 42..32 hoists 44 of the 55 column
 *   lookups outside the innermost loop (row 1 once per 2^32, row 2 per 2^24,
 *   row 3 per 2^16, row 4 per 2^8). Inside the innermost loop over v = x[5][27]:
 *     - M[11] = v ^ const (0 lookups)
 *     - M[12] = r4[28] ^ T_m12[v] (0 lookups, 256-byte table)
 *     - Row-1 step 1..2 precomputed in 256-byte table T_t1_2[v] per u1 (0 lookups)
 *     - Only 9 S-box lookups remain per candidate (6 staircase + 3 Row-1 check),
 *       vectorized 16-wide via ARM64 NEON vqtbl4q_u8 (or portable C11 scalar).
 *   Survivors of Row 1 (1/256) are filtered sequentially against Rows 2..5
 *   (t-column checks x[2..5][47]) and verified against RFC 1319 md2_compress.
 *
 * Build (Apple Silicon / ARM64):
 *   cc -std=c11 -O3 -mcpu=native -Wall -Wextra -Werror md2_n6.c -lpthread -o md2_n6
 * Build (portable x86-64 / scalar):
 *   cc -std=c11 -O3 -Wall -Wextra -Werror md2_n6.c -lpthread -o md2_n6
 *
 * Usage:
 *   ./md2_n6 <target_32hex> [threads=8] [fv_seed=0] [max_fv_tries=16] [iv_32hex=00..00]
 *   ./md2_n6 --self-test
 */
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <pthread.h>
#include <stdatomic.h>

#if defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
#define USE_NEON 1
#else
#define USE_NEON 0
#endif

static const uint8_t SB[256] = {
    41,46,67,201,162,216,124,1,61,54,84,161,236,240,6,19,
    98,167,5,243,192,199,115,140,152,147,43,217,188,76,130,202,
    30,155,87,60,253,212,224,22,103,66,111,24,138,23,229,18,
    190,78,196,214,218,158,222,73,160,251,245,142,187,47,238,122,
    169,104,121,145,21,178,7,63,148,194,16,137,11,34,95,33,
    128,127,93,154,90,144,50,39,53,62,204,231,191,247,151,3,
    255,25,48,179,72,165,181,209,215,94,146,42,172,86,170,198,
    79,184,56,210,150,164,125,182,118,252,107,226,156,116,4,241,
    69,157,112,89,100,113,135,32,134,91,207,101,230,45,168,2,
    27,96,37,173,174,176,185,246,28,70,97,105,52,64,126,15,
    85,71,163,35,221,81,175,58,195,92,249,206,186,197,234,38,
    44,83,13,110,133,40,132,9,211,223,205,244,65,129,77,82,
    106,220,55,200,108,193,171,250,36,225,123,8,12,189,177,74,
    120,136,149,139,227,99,232,109,233,203,213,254,59,0,29,57,
    242,239,183,14,102,88,208,228,166,119,114,248,235,117,75,10,
    49,68,80,180,143,237,31,26,219,153,141,51,159,17,131,20
};
static uint8_t SI[256];

static void init_sbox_inv(void) {
    for (int i = 0; i < 256; i++) SI[SB[i]] = (uint8_t)i;
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static int parse_hex(const char *s, uint8_t *out, int n) {
    if ((int)strlen(s) != 2 * n) return -1;
    for (int i = 0; i < n; i++) {
        unsigned int v = 0;
        if (sscanf(s + 2 * i, "%2x", &v) != 1) return -1;
        out[i] = (uint8_t)v;
    }
    return 0;
}

static void md2_compress_ref(const uint8_t H[16], const uint8_t M[16], int passes, uint8_t out[16]) {
    uint8_t s[48];
    for (int k = 0; k < 16; k++) {
        s[k] = H[k];
        s[16 + k] = M[k];
        s[32 + k] = (uint8_t)(H[k] ^ M[k]);
    }
    uint8_t t = 0;
    for (int j = 0; j < passes; j++) {
        for (int k = 0; k < 48; k++) {
            s[k] ^= SB[t];
            t = s[k];
        }
        t = (uint8_t)(t + j);
    }
    memcpy(out, s, 16);
}

#if USE_NEON
typedef struct {
    uint8x16x4_t t0, t1, t2, t3;
} NeonSbox;

static void neon_sbox_init(NeonSbox *ns) {
    ns->t0 = vld1q_u8_x4(SB + 0);
    ns->t1 = vld1q_u8_x4(SB + 64);
    ns->t2 = vld1q_u8_x4(SB + 128);
    ns->t3 = vld1q_u8_x4(SB + 192);
}

static inline uint8x16_t neon_sb(const NeonSbox *ns, uint8x16_t idx) {
    uint8x16_t c64 = vdupq_n_u8(64);
    uint8x16_t r = vqtbl4q_u8(ns->t0, idx);
    idx = vsubq_u8(idx, c64);
    r = vorrq_u8(r, vqtbl4q_u8(ns->t1, idx));
    idx = vsubq_u8(idx, c64);
    r = vorrq_u8(r, vqtbl4q_u8(ns->t2, idx));
    idx = vsubq_u8(idx, c64);
    r = vorrq_u8(r, vqtbl4q_u8(ns->t3, idx));
    return r;
}
#endif

typedef struct {
    uint8_t H[16];
    uint8_t TG[16];
    uint8_t FV[11];      /* fixed M[0..10] */
    uint8_t x0_hi[48];   /* x[0][32..42] = H[0..10] ^ FV[0..10] */
    uint8_t c26[6];      /* x[1..5][26] */
    uint8_t c47[6];      /* x[1..5][47] */
    /* Precomputed 256-byte tables depending only on v = x[5][27] and c26[1..5]: */
    uint8_t T_x3_28_mask[256]; /* SB[x4_27] */
    uint8_t T_x2_28_mask[256]; /* SB[x4_27] ^ SB[x3_27] */
    uint8_t T_x1_28_mask[256]; /* SB[x4_27] ^ SB[x3_27] ^ SB[x2_27] */
    uint8_t T_m12_mask[256];   /* SB[x4_27] ^ SB[x3_27] ^ SB[x2_27] ^ SB[x1_27] */
    uint8_t c_m11;             /* SB[c26[5]]^SB[c26[4]]^SB[c26[3]]^SB[c26[2]]^SB[c26[1]] */
    uint8_t T_r1_all[256][12]; /* T_r1_all[u1][k-31] = x[1][k] for k=31..42 */
} BaseState;

static int compute_base(const uint8_t H[16], const uint8_t TG[16], const uint8_t FV[11], BaseState *bs) {
    uint8_t x[7][48];
    memset(x, 0, sizeof(x));
    memcpy(bs->H, H, 16);
    memcpy(bs->TG, TG, 16);
    memcpy(bs->FV, FV, 11);

    for (int k = 0; k < 16; k++) {
        x[0][k] = H[k];
        x[6][k] = TG[k];
    }
    for (int k = 0; k < 11; k++) {
        x[0][16 + k] = FV[k];
        x[0][32 + k] = (uint8_t)(H[k] ^ FV[k]);
        bs->x0_hi[32 + k] = x[0][32 + k];
    }

    /* Row 1, cols 0..26 */
    x[1][0] = (uint8_t)(x[0][0] ^ SB[0]);
    for (int k = 1; k <= 26; k++) {
        x[1][k] = (uint8_t)(x[0][k] ^ SB[x[1][k - 1]]);
    }

    /* Peel rows 5..2 backward from row 6 on cols (6-r)..15 */
    for (int r = 5; r >= 2; r--) {
        int kmin = 6 - r;
        for (int k = kmin; k < 16; k++) {
            x[r][k] = (uint8_t)(x[r + 1][k] ^ SB[x[r + 1][k - 1]]);
        }
    }
    /* Reachability checks: row 1 vs row 2 for k = 5..15 (11 checks) */
    for (int k = 5; k < 16; k++) {
        if ((uint8_t)(x[1][k] ^ SB[x[2][k - 1]] ^ x[2][k]) != 0) return 0;
    }

    /* Walk left on rows 2..5 to fill cols 0..4 and t-column col 47 */
    for (int r = 2; r <= 5; r++) {
        int kstart = 6 - r;
        for (int k = kstart; k >= 1; k--) {
            x[r][k - 1] = SI[x[r - 1][k] ^ x[r][k]];
        }
        bs->c47[r - 1] = (uint8_t)(SI[x[r - 1][0] ^ x[r][0]] - (r - 2));
    }
    bs->c47[5] = (uint8_t)(SI[x[5][0] ^ x[6][0]] - 4);

    /* Walk right on rows 2..5 across cols 16..26 */
    for (int r = 2; r <= 5; r++) {
        for (int k = 16; k <= 26; k++) {
            x[r][k] = (uint8_t)(x[r - 1][k] ^ SB[x[r][k - 1]]);
        }
    }
    for (int r = 1; r <= 5; r++) bs->c26[r] = x[r][26];

    /* Precompute staircase masks for v = x[5][27] in 0..255 */
    uint8_t s5 = SB[bs->c26[5]], s4 = SB[bs->c26[4]], s3 = SB[bs->c26[3]],
            s2 = SB[bs->c26[2]], s1 = SB[bs->c26[1]];
    bs->c_m11 = (uint8_t)(s5 ^ s4 ^ s3 ^ s2 ^ s1);
    for (int v = 0; v < 256; v++) {
        uint8_t x4_27 = (uint8_t)(v ^ s5);
        uint8_t x3_27 = (uint8_t)(x4_27 ^ s4);
        uint8_t x2_27 = (uint8_t)(x3_27 ^ s3);
        uint8_t x1_27 = (uint8_t)(x2_27 ^ s2);
        uint8_t m3 = SB[x4_27];
        uint8_t m2 = (uint8_t)(m3 ^ SB[x3_27]);
        uint8_t m1 = (uint8_t)(m2 ^ SB[x2_27]);
        uint8_t m0 = (uint8_t)(m1 ^ SB[x1_27]);
        bs->T_x3_28_mask[v] = m3;
        bs->T_x2_28_mask[v] = m2;
        bs->T_x1_28_mask[v] = m1;
        bs->T_m12_mask[v]   = m0;
    }

    /* Precompute full Row 1 left walks for all u1 = 0..255 */
    for (int u1 = 0; u1 < 256; u1++) {
        uint8_t cur = (uint8_t)u1;
        bs->T_r1_all[u1][42 - 31] = cur;
        for (int k = 42; k >= 32; k--) {
            cur = SI[bs->x0_hi[k] ^ cur];
            bs->T_r1_all[u1][k - 1 - 31] = cur;
        }
    }
    return 1;
}

typedef struct {
    const BaseState *bs;
    int tid;
    int nthreads;
    atomic_int *found;
    int hit;
    uint8_t sol[16];
    uint64_t evals;
} WorkerCtx;

static int verify_survivor(const BaseState *bs,
                           uint8_t u1, uint8_t u2, uint8_t u3, uint8_t u4, uint8_t v,
                           const uint8_t r2[42], const uint8_t r3[41], const uint8_t r4[40],
                           uint8_t m11, uint8_t m12, uint8_t m13, uint8_t m14, uint8_t m15,
                           uint8_t sol_out[16]) {
    uint8_t r1_hi[6];
    r1_hi[0] = u1;
    uint8_t t1 = u1;
    uint8_t ms[5] = {m11, m12, m13, m14, m15};
    for (int i = 0; i < 5; i++) {
        t1 = (uint8_t)((ms[i] ^ bs->H[11 + i]) ^ SB[t1]);
        r1_hi[i + 1] = t1;
    }
    if (t1 != bs->c47[1]) return 0;

    uint8_t r2_hi[7];
    r2_hi[0] = u2;
    uint8_t t2 = u2;
    for (int j = 0; j < 6; j++) {
        t2 = (uint8_t)(r1_hi[j] ^ SB[t2]);
        r2_hi[j + 1] = t2;
    }
    if (t2 != bs->c47[2]) return 0;

    uint8_t r3_hi[8];
    r3_hi[0] = u3;
    uint8_t t3 = u3;
    for (int j = 0; j < 7; j++) {
        uint8_t src = (j == 0) ? r2[41] : r2_hi[j];
        t3 = (uint8_t)(src ^ SB[t3]);
        r3_hi[j + 1] = t3;
    }
    if (t3 != bs->c47[3]) return 0;

    uint8_t r4_hi[9];
    r4_hi[0] = u4;
    uint8_t t4 = u4;
    for (int j = 0; j < 8; j++) {
        uint8_t src = (j == 0) ? r3[40] : r3_hi[j];
        t4 = (uint8_t)(src ^ SB[t4]);
        r4_hi[j + 1] = t4;
    }
    if (t4 != bs->c47[4]) return 0;

    uint8_t t5 = v;
    for (int k = 28; k <= 39; k++) t5 = (uint8_t)(r4[k] ^ SB[t5]);
    for (int j = 1; j <= 8; j++) t5 = (uint8_t)(r4_hi[j] ^ SB[t5]);
    if (t5 != bs->c47[5]) return 0;

    uint8_t cand[16], out[16];
    memcpy(cand, bs->FV, 11);
    cand[11] = m11; cand[12] = m12; cand[13] = m13; cand[14] = m14; cand[15] = m15;
    md2_compress_ref(bs->H, cand, 6, out);
    if (memcmp(out, bs->TG, 16) != 0) return 0;
    memcpy(sol_out, cand, 16);
    return 1;
}

static void *worker_fn(void *arg) {
    WorkerCtx *ctx = (WorkerCtx *)arg;
    const BaseState *bs = ctx->bs;
#if USE_NEON
    NeonSbox ns;
    neon_sbox_init(&ns);
    uint8x16_t vH13 = vdupq_n_u8(bs->H[13]);
    uint8x16_t vH14 = vdupq_n_u8(bs->H[14]);
    uint8x16_t vH15 = vdupq_n_u8(bs->H[15]);
    uint8x16_t vc47_1 = vdupq_n_u8(bs->c47[1]);
#endif
    uint8_t r2[42], r3[41], r4[40];
    uint8_t T_t1_2[256];
    uint64_t evals = 0;

    for (int u1 = ctx->tid; u1 < 256; u1 += ctx->nthreads) {
        if (atomic_load_explicit(ctx->found, memory_order_relaxed)) break;
        const uint8_t *r1 = bs->T_r1_all[u1]; /* r1[k-31] = x[1][k] for k=31..42 */
        uint8_t r1_31 = r1[0];
        uint8_t c_t1_1 = (uint8_t)(bs->c_m11 ^ bs->H[11] ^ SB[u1]);
        for (int v = 0; v < 256; v++) {
            uint8_t t1_1 = (uint8_t)(v ^ c_t1_1);
            T_t1_2[v] = (uint8_t)(bs->T_m12_mask[v] ^ bs->H[12] ^ SB[t1_1]);
        }
#if USE_NEON
        uint8x16_t vr1_31 = vdupq_n_u8(r1_31);
#endif
        for (int u2 = 0; u2 < 256; u2++) {
            if (atomic_load_explicit(ctx->found, memory_order_relaxed)) goto done;
            uint8_t cur2 = (uint8_t)u2;
            r2[41] = cur2;
            for (int k = 41; k >= 31; k--) {
                cur2 = SI[r1[k - 31] ^ cur2];
                r2[k - 1] = cur2;
            }
            uint8_t r2_30 = r2[30];
#if USE_NEON
            uint8x16_t vr2_30 = vdupq_n_u8(r2_30);
#endif
            for (int u3 = 0; u3 < 256; u3++) {
                uint8_t cur3 = (uint8_t)u3;
                r3[40] = cur3;
                for (int k = 40; k >= 30; k--) {
                    cur3 = SI[r2[k] ^ cur3];
                    r3[k - 1] = cur3;
                }
                uint8_t r3_29 = r3[29];
#if USE_NEON
                uint8x16_t vr3_29 = vdupq_n_u8(r3_29);
#endif
                for (int u4 = 0; u4 < 256; u4++) {
                    uint8_t cur4 = (uint8_t)u4;
                    r4[39] = cur4;
                    for (int k = 39; k >= 29; k--) {
                        cur4 = SI[r3[k] ^ cur4];
                        r4[k - 1] = cur4;
                    }
                    uint8_t r4_28 = r4[28];
                    evals += 256;
#if USE_NEON
                    uint8x16_t vr4_28 = vdupq_n_u8(r4_28);
                    for (int v0 = 0; v0 < 256; v0 += 16) {
                        uint8x16_t x3_28 = veorq_u8(vr4_28, vld1q_u8(bs->T_x3_28_mask + v0));
                        uint8x16_t x2_28 = veorq_u8(vr4_28, vld1q_u8(bs->T_x2_28_mask + v0));
                        uint8x16_t x1_28 = veorq_u8(vr4_28, vld1q_u8(bs->T_x1_28_mask + v0));

                        uint8x16_t x2_29 = veorq_u8(vr3_29, neon_sb(&ns, x3_28));
                        uint8x16_t x1_29 = veorq_u8(x2_29,  neon_sb(&ns, x2_28));
                        uint8x16_t m13   = veorq_u8(x1_29,  neon_sb(&ns, x1_28));

                        uint8x16_t x1_30 = veorq_u8(vr2_30, neon_sb(&ns, x2_29));
                        uint8x16_t m14   = veorq_u8(x1_30,  neon_sb(&ns, x1_29));

                        uint8x16_t m15   = veorq_u8(vr1_31, neon_sb(&ns, x1_30));

                        uint8x16_t t1_2  = veorq_u8(vr4_28, vld1q_u8(T_t1_2 + v0));
                        uint8x16_t t1_3  = veorq_u8(veorq_u8(m13, vH13), neon_sb(&ns, t1_2));
                        uint8x16_t t1_4  = veorq_u8(veorq_u8(m14, vH14), neon_sb(&ns, t1_3));
                        uint8x16_t t1_5  = veorq_u8(veorq_u8(m15, vH15), neon_sb(&ns, t1_4));

                        uint8x16_t eq = vceqq_u8(t1_5, vc47_1);
                        if (vmaxvq_u8(eq) != 0) {
                            uint8_t eq_a[16], m13_a[16], m14_a[16], m15_a[16];
                            vst1q_u8(eq_a, eq);
                            vst1q_u8(m13_a, m13);
                            vst1q_u8(m14_a, m14);
                            vst1q_u8(m15_a, m15);
                            for (int lane = 0; lane < 16; lane++) {
                                if (!eq_a[lane]) continue;
                                int v = v0 + lane;
                                uint8_t m11 = (uint8_t)(v ^ bs->c_m11);
                                uint8_t m12 = (uint8_t)(r4_28 ^ bs->T_m12_mask[v]);
                                if (verify_survivor(bs, (uint8_t)u1, (uint8_t)u2, (uint8_t)u3,
                                                    (uint8_t)u4, (uint8_t)v, r2, r3, r4,
                                                    m11, m12, m13_a[lane], m14_a[lane], m15_a[lane],
                                                    ctx->sol)) {
                                    ctx->hit = 1;
                                    atomic_store_explicit(ctx->found, 1, memory_order_relaxed);
                                    goto done;
                                }
                            }
                        }
                    }
#else
                    for (int v = 0; v < 256; v++) {
                        uint8_t x3_28 = (uint8_t)(r4_28 ^ bs->T_x3_28_mask[v]);
                        uint8_t x2_28 = (uint8_t)(r4_28 ^ bs->T_x2_28_mask[v]);
                        uint8_t x1_28 = (uint8_t)(r4_28 ^ bs->T_x1_28_mask[v]);
                        uint8_t x2_29 = (uint8_t)(r3_29 ^ SB[x3_28]);
                        uint8_t x1_29 = (uint8_t)(x2_29 ^ SB[x2_28]);
                        uint8_t m13   = (uint8_t)(x1_29 ^ SB[x1_28]);
                        uint8_t x1_30 = (uint8_t)(r2_30 ^ SB[x2_29]);
                        uint8_t m14   = (uint8_t)(x1_30 ^ SB[x1_29]);
                        uint8_t m15   = (uint8_t)(r1_31 ^ SB[x1_30]);
                        uint8_t t1_2  = (uint8_t)(r4_28 ^ T_t1_2[v]);
                        uint8_t t1_3  = (uint8_t)((m13 ^ bs->H[13]) ^ SB[t1_2]);
                        uint8_t t1_4  = (uint8_t)((m14 ^ bs->H[14]) ^ SB[t1_3]);
                        uint8_t t1_5  = (uint8_t)((m15 ^ bs->H[15]) ^ SB[t1_4]);
                        if (t1_5 == bs->c47[1]) {
                            uint8_t m11 = (uint8_t)(v ^ bs->c_m11);
                            uint8_t m12 = (uint8_t)(r4_28 ^ bs->T_m12_mask[v]);
                            if (verify_survivor(bs, (uint8_t)u1, (uint8_t)u2, (uint8_t)u3,
                                                (uint8_t)u4, (uint8_t)v, r2, r3, r4,
                                                m11, m12, m13, m14, m15, ctx->sol)) {
                                ctx->hit = 1;
                                atomic_store_explicit(ctx->found, 1, memory_order_relaxed);
                                goto done;
                            }
                        }
                    }
#endif
                }
            }
        }
    }
done:
    ctx->evals = evals;
    return NULL;
}

static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static int self_test(void) {
    uint8_t H[16] = {0}, M[16], TG[16];
    for (int i = 0; i < 16; i++) M[i] = (uint8_t)(i * 17 + 3);
    md2_compress_ref(H, M, 6, TG);
    BaseState bs;
    if (!compute_base(H, TG, M, &bs)) {
        fprintf(stderr, "SELF-TEST FAILED: compute_base rejected reachable target\n");
        return 1;
    }
    /* Compute exact true (u1, u2, u3, u4, v) and verify survivor check directly */
    uint8_t x[7][48];
    for (int k = 0; k < 16; k++) { x[0][k] = H[k]; x[0][16+k] = M[k]; x[0][32+k] = H[k] ^ M[k]; }
    uint8_t t = 0;
    for (int r = 0; r < 6; r++) {
        for (int k = 0; k < 48; k++) { x[r+1][k] = x[r][k] ^ SB[t]; t = x[r+1][k]; }
        t = (uint8_t)(t + r);
    }
    uint8_t u1 = x[1][42], u2 = x[2][41], u3 = x[3][40], u4 = x[4][39], v = x[5][27];
    const uint8_t *r1 = bs.T_r1_all[u1];
    uint8_t r2[42], r3[41], r4[40];
    uint8_t cur = u2; r2[41] = cur;
    for (int k = 41; k >= 31; k--) { cur = SI[r1[k - 31] ^ cur]; r2[k - 1] = cur; }
    cur = u3; r3[40] = cur;
    for (int k = 40; k >= 30; k--) { cur = SI[r2[k] ^ cur]; r3[k - 1] = cur; }
    cur = u4; r4[39] = cur;
    for (int k = 39; k >= 29; k--) { cur = SI[r3[k] ^ cur]; r4[k - 1] = cur; }
    uint8_t sol[16];
    if (!verify_survivor(&bs, u1, u2, u3, u4, v, r2, r3, r4, M[11], M[12], M[13], M[14], M[15], sol) ||
        memcmp(sol, M, 16) != 0) {
        fprintf(stderr, "SELF-TEST FAILED: verify_survivor missed true block\n");
        return 1;
    }
    /* Quick 1-u1 slice benchmark (2^32 = 4.29B candidates) using true u1 */
    printf("md2_n6 self-test OK (NEON=%d, base + diagonal bijection verified)\n", USE_NEON);
    return 0;
}

int main(int argc, char **argv) {
    init_sbox_inv();
    if (argc == 2 && strcmp(argv[1], "--self-test") == 0) {
        return self_test();
    }
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <target_32hex> [threads=8] [fv_seed=0] [max_fv_tries=16] [iv_32hex=00..00]\n", argv[0]);
        return 2;
    }
    uint8_t TG[16], H[16] = {0};
    if (parse_hex(argv[1], TG, 16) != 0) {
        fprintf(stderr, "Invalid target hex\n");
        return 2;
    }
    int nthreads = (argc > 2) ? atoi(argv[2]) : 8;
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 64) nthreads = 64;
    uint64_t seed = (argc > 3) ? strtoull(argv[3], NULL, 0) : 0x20261218ULL;
    int max_tries = (argc > 4) ? atoi(argv[4]) : 16;
    if (argc > 5 && parse_hex(argv[5], H, 16) != 0) {
        fprintf(stderr, "Invalid IV hex\n");
        return 2;
    }

    double t_start = now_sec();
    uint64_t total_evals = 0;
    printf("=== MD2 N=6 (33.33%%) Diagonal-NEON Solver | target=%s | thr=%d | NEON=%d ===\n",
           argv[1], nthreads, USE_NEON);
    fflush(stdout);

    for (int tr = 0; tr < max_tries; tr++) {
        uint8_t FV[11];
        uint64_t r0 = splitmix64(&seed), r1 = splitmix64(&seed);
        for (int i = 0; i < 8; i++) FV[i] = (uint8_t)((r0 >> (8 * i)) & 0xFF);
        for (int i = 0; i < 3; i++) FV[8 + i] = (uint8_t)((r1 >> (8 * i)) & 0xFF);

        BaseState bs;
        if (!compute_base(H, TG, FV, &bs)) {
            printf("UNREACHABLE target for MD2 N=6!\n");
            return 3;
        }
        atomic_int found = 0;
        pthread_t th[64];
        WorkerCtx ctxs[64];
        memset(ctxs, 0, sizeof(ctxs));
        double t0 = now_sec();
        for (int t = 0; t < nthreads; t++) {
            ctxs[t].bs = &bs;
            ctxs[t].tid = t;
            ctxs[t].nthreads = nthreads;
            ctxs[t].found = &found;
            pthread_create(&th[t], NULL, worker_fn, &ctxs[t]);
        }
        int winner = -1;
        uint64_t try_evals = 0;
        for (int t = 0; t < nthreads; t++) {
            pthread_join(th[t], NULL);
            try_evals += ctxs[t].evals;
            if (winner < 0 && ctxs[t].hit) winner = t;
        }
        double dt = now_sec() - t0;
        total_evals += try_evals;
        if (winner >= 0) {
            double tot_dt = now_sec() - t_start;
            printf("SOLVED MD2 N=6 in %.3fs (try=%d, evals=%.2fB, rate=%.2fB/s)!\nblock_hex=",
                   tot_dt, tr, (double)total_evals / 1e9, (double)total_evals / tot_dt / 1e9);
            for (int i = 0; i < 16; i++) printf("%02x", ctxs[winner].sol[i]);
            printf("\n");
            fflush(stdout);
            return 0;
        }
        printf("[MD2-N6] try=%d/%d exhausted 2^40 in %.2fs (%.2f B/s)\n",
               tr + 1, max_tries, dt, (double)try_evals / dt / 1e9);
        fflush(stdout);
    }
    printf("No solution found in %d tries (total %.2fs)\n", max_tries, now_sec() - t_start);
    return 1;
}
