/*
 * Standalone C11 / ARM64 NEON solver for 36-40 step MD4 (up to 83.33% of RFC 1320 MD4):
 *   - compress_phys: 1-block 64-byte md4-compress (N = 36..40, physical_no_feedforward)
 *   - compress_ff:   1-block 64-byte md4-compress (N = 36..40, rolling_with_feedforward)
 *   - padded119:     2-block 119-byte padded_full_hash (N = 36..40, standard RFC 1320 padding)
 *
 * Algebraic structure (10-binding Round-1 family G40W):
 *   Q0 = b0, Q2 = 0, Q3 = ~0, Q4 = ~0, Q6 = 0, Q7 = ~0, Q8 = ~0, Q10 = 0, Q11 = ~0, Q12 = ~0,
 *   Q14 = ~0 (compress) or Q14 = ROTL(951, 11) = 0x001db800 (119-byte padded, enforcing W14 = 952).
 *   These bindings fix all 8 even message words {W0, W2, W4, W6, W8, W10, W12, W14} used in
 *   Round-3 steps 32..39 plus {W3, W7}, allowing Q[N-1..28] to peel backwards linearly from
 *   the target. In padded mode, W15 = 0 solves Q27 deterministically and Q10 = 0 collapses
 *   step 11 (W11 = 1), so Q[N-1..20] peel backwards as constants per Block-0 chaining value.
 *   The inner 4-lane NEON loop sweeps Q13 through 5 steps (Q15..Q19 -> W13), early-filters
 *   (W13 >> 24) == 0x80 (1/256), and checks step 1: Q1 == ROTL(d0 + (b0 | c0) + W1, 7).
 */

#define _POSIX_C_SOURCE 200809L

#include <inttypes.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
#define USE_NEON 1
#else
#define USE_NEON 0
#endif

static const uint32_t MD4_IV[4] = {
    0x67452301u, 0xefcdab89u, 0x98badcfeu, 0x10325476u
};
static const uint32_t K2 = 0x5a827999u;
static const uint32_t K3 = 0x6ed9eba1u;
static const int S_R1[4] = {3, 7, 11, 19};
static const int S_R2[4] = {3, 5, 9, 13};
static const int S_R3[4] = {3, 9, 11, 15};
static const int G_R2[16] = {0, 4, 8, 12, 1, 5, 9, 13, 2, 6, 10, 14, 3, 7, 11, 15};
static const int G_R3[16] = {0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15};

static inline uint32_t rotl32(uint32_t x, int s) {
    return (x << s) | (x >> (32 - s));
}
static inline uint32_t rotr32(uint32_t x, int s) {
    return (x >> s) | (x << (32 - s));
}
static inline uint32_t f_if(uint32_t x, uint32_t y, uint32_t z) {
    return (x & y) | ((~x) & z);
}
static inline uint32_t f_maj(uint32_t x, uint32_t y, uint32_t z) {
    return (x & y) | (x & z) | (y & z);
}
static inline uint32_t f_xor(uint32_t x, uint32_t y, uint32_t z) {
    return x ^ y ^ z;
}

static inline uint32_t load_le32(const uint8_t *p) {
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}
static inline void store_le32(uint8_t *p, uint32_t v) {
    p[0] = (uint8_t)(v & 0xffu);
    p[1] = (uint8_t)((v >> 8) & 0xffu);
    p[2] = (uint8_t)((v >> 16) & 0xffu);
    p[3] = (uint8_t)((v >> 24) & 0xffu);
}

/* MD4 compression: physical_no_feedforward (rolling=0, ff=0) or rolling_with_feedforward (rolling=1, ff=1). */
static void md4_compress_words(const uint32_t m[16], const uint32_t iv[4], int steps,
                               int rolling, int feed_forward, uint32_t out[4]) {
    uint32_t a = iv[0], b = iv[1], c = iv[2], d = iv[3];
    /* Track physical slots (A, D, C, B) in st[0..3] for physical mode. */
    uint32_t st[4] = {iv[0], iv[3], iv[2], iv[1]};
    for (int i = 0; i < steps; i++) {
        uint32_t f, k, w;
        int s;
        if (i < 16) {
            f = f_if(b, c, d); k = 0; w = m[i]; s = S_R1[i & 3];
        } else if (i < 32) {
            f = f_maj(b, c, d); k = K2; w = m[G_R2[i - 16]]; s = S_R2[i & 3];
        } else {
            f = f_xor(b, c, d); k = K3; w = m[G_R3[i - 32]]; s = S_R3[i & 3];
        }
        uint32_t q = rotl32(a + f + w + k, s);
        a = d; d = c; c = b; b = q;
        st[i & 3] = q;
    }
    uint32_t iv0 = iv[0], iv1 = iv[1], iv2 = iv[2], iv3 = iv[3];
    if (rolling) {
        out[0] = a; out[1] = b; out[2] = c; out[3] = d;
    } else {
        out[0] = st[0]; out[1] = st[3]; out[2] = st[2]; out[3] = st[1];
    }
    if (feed_forward) {
        out[0] += iv0; out[1] += iv1; out[2] += iv2; out[3] += iv3;
    }
}

static void md4_padded_hash(const uint8_t *msg, size_t len, int steps, uint32_t out[4]) {
    uint8_t buf[128];
    memset(buf, 0, sizeof(buf));
    memcpy(buf, msg, len);
    buf[len] = 0x80u;
    size_t nblocks = (len + 9 <= 64) ? 1 : 2;
    uint64_t bitlen = (uint64_t)len * 8u;
    size_t off = nblocks * 64 - 8;
    for (int i = 0; i < 8; i++) buf[off + i] = (uint8_t)((bitlen >> (8 * i)) & 0xffu);
    uint32_t cv[4] = {MD4_IV[0], MD4_IV[1], MD4_IV[2], MD4_IV[3]};
    for (size_t blk = 0; blk < nblocks; blk++) {
        uint32_t w[16];
        for (int i = 0; i < 16; i++) w[i] = load_le32(buf + blk * 64 + i * 4);
        md4_compress_words(w, cv, steps, 1, 1, cv);
    }
    memcpy(out, cv, 16);
}

static int parse_hex(const char *hex, uint8_t *out, size_t out_len) {
    if (strlen(hex) != out_len * 2) return 0;
    for (size_t i = 0; i < out_len; i++) {
        unsigned int v = 0;
        if (sscanf(hex + 2 * i, "%2x", &v) != 1) return 0;
        out[i] = (uint8_t)v;
    }
    return 1;
}

static void print_hex(const uint8_t *b, size_t n) {
    for (size_t i = 0; i < n; i++) printf("%02x", b[i]);
}

static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

/* Compute Q[20..N-1] backwards from target & CV1 under G40W padded bindings. */
static void peel_back_block1(const uint32_t cv[4], const uint32_t target[4], int steps,
                             uint32_t m1[16], uint32_t Q[40], uint32_t m14_val, uint32_t m15_val) {
    uint32_t a0 = cv[0], b0 = cv[1], c0 = cv[2], d0 = cv[3];
    m1[0]  = rotr32(b0, 3) - a0 - f_if(b0, c0, d0);
    m1[2]  = 0u - c0 - b0;
    m1[3]  = 0xffffffffu - b0 - b0;
    m1[4]  = 0xffffffffu - b0;
    m1[6]  = 1u;
    m1[7]  = 1u;
    m1[8]  = 0u;
    m1[10] = 1u;
    m1[11] = 1u;
    m1[12] = 0u;
    m1[14] = m14_val;
    m1[15] = m15_val;

    /* Rolling with feed-forward: after `steps` steps, (a, b, c, d) = (Q[N-4], Q[N-1], Q[N-2], Q[N-3]). */
    Q[steps - 4] = target[0] - a0;
    Q[steps - 1] = target[1] - b0;
    Q[steps - 2] = target[2] - c0;
    Q[steps - 3] = target[3] - d0;

    for (int i = steps - 1; i >= 24; i--) {
        uint32_t f, k, w;
        int s;
        if (i >= 32) {
            f = f_xor(Q[i - 1], Q[i - 2], Q[i - 3]);
            k = K3;
            w = m1[G_R3[i - 32]];
            s = S_R3[i & 3];
        } else {
            f = f_maj(Q[i - 1], Q[i - 2], Q[i - 3]);
            k = K2;
            w = m1[G_R2[i - 16]];
            s = S_R2[i & 3];
        }
        Q[i - 4] = rotr32(Q[i], s) - f - w - k;
    }
}

#if USE_NEON
static inline uint32x4_t vrotl_3(uint32x4_t v)  { return vorrq_u32(vshlq_n_u32(v, 3),  vshrq_n_u32(v, 29)); }
static inline uint32x4_t vrotl_5(uint32x4_t v)  { return vorrq_u32(vshlq_n_u32(v, 5),  vshrq_n_u32(v, 27)); }
static inline uint32x4_t vrotl_9(uint32x4_t v)  { return vorrq_u32(vshlq_n_u32(v, 9),  vshrq_n_u32(v, 23)); }
static inline uint32x4_t vrotl_13(uint32x4_t v) { return vorrq_u32(vshlq_n_u32(v, 13), vshrq_n_u32(v, 19)); }
static inline uint32x4_t vrotl_19(uint32x4_t v) { return vorrq_u32(vshlq_n_u32(v, 19), vshrq_n_u32(v, 13)); }
static inline uint32x4_t vmaj32(uint32x4_t x, uint32x4_t y, uint32x4_t z) {
    return vorrq_u32(vandq_u32(x, y), vandq_u32(vorrq_u32(x, y), z));
}
#endif

typedef struct {
    int mode; /* 0 = compress_physical_noff, 1 = compress_rolling_ff, 2 = padded_119 */
    int steps;
    uint32_t target[4];
    int tid;
    int nthreads;
    uint64_t seed;
    double max_secs;
    double t0;
    atomic_int *found;
    atomic_uint_fast64_t *total_evals;
    uint8_t win_msg[119];
    size_t win_len;
    int did_hit;
} worker_t;

static void check_padded_candidate(worker_t *w, const uint32_t m0[16], const uint32_t cv[4],
                                   const uint32_t m1_base[16], const uint32_t Q[40],
                                   uint32_t q13, uint32_t q16, uint32_t q17,
                                   uint32_t q18, uint32_t q19, uint32_t m13) {
    uint32_t m1 = rotr32(Q[20], 3) - q16 - f_maj(q19, q18, q17) - K2;
    uint32_t m5 = rotr32(Q[21], 5) - q17 - f_maj(Q[20], q19, q18) - K2;
    uint32_t m9 = rotr32(Q[22], 9) - q18 - f_maj(Q[21], Q[20], q19) - K2;
    uint32_t q9 = rotr32(q13, 7) - 0xffffffffu - m13;
    uint32_t q5 = rotr32(q9,  7) - 0xffffffffu - m9;
    uint32_t q1 = rotr32(q5,  7) - 0xffffffffu - m5;
    uint32_t q1_expected = rotl32(cv[3] + (cv[1] | cv[2]) + m1, 7);
    if (q1 != q1_expected) return;

    uint32_t full_m1[16];
    memcpy(full_m1, m1_base, sizeof(full_m1));
    full_m1[1]  = m1;
    full_m1[5]  = m5;
    full_m1[9]  = m9;
    full_m1[13] = m13;

    uint8_t msg[119];
    for (int i = 0; i < 16; i++) store_le32(msg + i * 4, m0[i]);
    for (int i = 0; i < 13; i++) store_le32(msg + 64 + i * 4, full_m1[i]);
    msg[116] = (uint8_t)(m13 & 0xffu);
    msg[117] = (uint8_t)((m13 >> 8) & 0xffu);
    msg[118] = (uint8_t)((m13 >> 16) & 0xffu);

    uint32_t check[4];
    md4_padded_hash(msg, 119, w->steps, check);
    if (memcmp(check, w->target, 16) == 0) {
        if (atomic_exchange(w->found, 1) == 0) {
            memcpy(w->win_msg, msg, 119);
            w->win_len = 119;
            w->did_hit = 1;
        }
    }
}

static void *worker_padded(void *arg) {
    worker_t *w = (worker_t *)arg;
    uint64_t rng = w->seed ^ ((uint64_t)(w->tid + 1) * 0x9e3779b97f4a7c15ULL);
    const uint32_t Q14 = 0x001db800u;
    const uint32_t NQ14 = ~Q14;

    while (!atomic_load_explicit(w->found, memory_order_relaxed)) {
        if (w->max_secs > 0.0 && (now_sec() - w->t0) >= w->max_secs) break;

        uint32_t m0[16];
        for (int i = 0; i < 16; i++) m0[i] = (uint32_t)splitmix64(&rng);
        uint32_t cv[4];
        md4_compress_words(m0, MD4_IV, w->steps, 1, 1, cv);

        uint32_t m1[16];
        uint32_t Q[40];
        peel_back_block1(cv, w->target, w->steps, m1, Q, 952u, 0u);

        uint32_t C16 = 0xffffffffu + K2 + m1[0];
        uint32_t C17 = K2 + m1[4];
        uint32_t C18 = Q14 + K2;
        uint32_t C23 = rotr32(Q[23], 13) - f_maj(Q[22], Q[21], Q[20]) - K2;

#if USE_NEON
        uint32x4_t vQ14 = vdupq_n_u32(Q14);
        uint32x4_t vNQ14 = vdupq_n_u32(NQ14);
        uint32x4_t vM1 = vdupq_n_u32(0xffffffffu);
        uint32x4_t vC16 = vdupq_n_u32(C16);
        uint32x4_t vC17 = vdupq_n_u32(C17);
        uint32x4_t vC18 = vdupq_n_u32(C18);
        uint32x4_t vK2  = vdupq_n_u32(K2);
        uint32x4_t vC23 = vdupq_n_u32(C23);
        uint32x4_t v80  = vdupq_n_u32(0x80u);
        uint32x4_t vstep = vdupq_n_u32(4u);
        uint32_t init4[4] = {0u, 1u, 2u, 3u};
        uint32x4_t vq13 = vld1q_u32(init4);

        const uint32_t CHUNK = 1u << 22;
        for (uint64_t base = 0; base < (1ULL << 32); base += CHUNK) {
            if (atomic_load_explicit(w->found, memory_order_relaxed)) break;
            if (w->max_secs > 0.0 && (now_sec() - w->t0) >= w->max_secs) break;
            for (uint32_t i = 0; i < CHUNK; i += 4) {
                uint32x4_t f15 = vorrq_u32(vandq_u32(vQ14, vq13), vNQ14);
                uint32x4_t q15 = vrotl_19(vaddq_u32(vM1, f15));
                uint32x4_t q16 = vrotl_3(vaddq_u32(vC16, vmaj32(q15, vQ14, vq13)));
                uint32x4_t q17 = vrotl_5(vaddq_u32(vaddq_u32(vq13, vC17), vmaj32(q16, q15, vQ14)));
                uint32x4_t q18 = vrotl_9(vaddq_u32(vC18, vmaj32(q17, q16, q15)));
                uint32x4_t q19 = vrotl_13(vaddq_u32(vaddq_u32(q15, vK2), vmaj32(q18, q17, q16)));
                uint32x4_t m13 = vsubq_u32(vC23, q19);
                uint32x4_t hi  = vshrq_n_u32(m13, 24);
                uint32x4_t eq  = vceqq_u32(hi, v80);
                if (vmaxvq_u32(eq) != 0) {
                    uint32_t a13[4], a16[4], a17[4], a18[4], a19[4], am13[4], aeq[4];
                    vst1q_u32(a13, vq13); vst1q_u32(a16, q16);
                    vst1q_u32(a17, q17); vst1q_u32(a18, q18); vst1q_u32(a19, q19);
                    vst1q_u32(am13, m13); vst1q_u32(aeq, eq);
                    for (int lane = 0; lane < 4; lane++) {
                        if (aeq[lane]) {
                            check_padded_candidate(w, m0, cv, m1, Q,
                                a13[lane], a16[lane], a17[lane], a18[lane], a19[lane], am13[lane]);
                        }
                    }
                }
                vq13 = vaddq_u32(vq13, vstep);
            }
            atomic_fetch_add_explicit(w->total_evals, CHUNK, memory_order_relaxed);
        }
#else
        for (uint64_t q13_64 = 0; q13_64 < (1ULL << 32); q13_64++) {
            if ((q13_64 & ((1u << 22) - 1u)) == 0) {
                if (atomic_load_explicit(w->found, memory_order_relaxed)) break;
                if (w->max_secs > 0.0 && (now_sec() - w->t0) >= w->max_secs) break;
                if (q13_64 > 0) atomic_fetch_add_explicit(w->total_evals, 1u << 22, memory_order_relaxed);
            }
            uint32_t q13 = (uint32_t)q13_64;
            uint32_t q15 = rotl32(0xffffffffu + ((Q14 & q13) | NQ14), 19);
            uint32_t q16 = rotl32(C16 + f_maj(q15, Q14, q13), 3);
            uint32_t q17 = rotl32(q13 + C17 + f_maj(q16, q15, Q14), 5);
            uint32_t q18 = rotl32(C18 + f_maj(q17, q16, q15), 9);
            uint32_t q19 = rotl32(q15 + K2 + f_maj(q18, q17, q16), 13);
            uint32_t m13 = C23 - q19;
            if ((m13 >> 24) == 0x80u) {
                check_padded_candidate(w, m0, cv, m1, Q, q13, q16, q17, q18, q19, m13);
            }
        }
#endif
    }
    return NULL;
}

static void *worker_compress(void *arg) {
    worker_t *w = (worker_t *)arg;
    uint64_t rng = w->seed ^ ((uint64_t)(w->tid + 1) * 0x9e3779b97f4a7c15ULL);
    int rolling = (w->mode == 1) ? 1 : 0;
    int ff = (w->mode == 1) ? 1 : 0;

    uint32_t a0 = MD4_IV[0], b0 = MD4_IV[1], c0 = MD4_IV[2], d0 = MD4_IV[3];
    uint32_t m[16];
    memset(m, 0, sizeof(m));
    m[0]  = rotr32(b0, 3) - a0 - f_if(b0, c0, d0);
    m[2]  = 0u - c0 - b0;
    m[3]  = 0xffffffffu - b0 - b0;
    m[4]  = 0xffffffffu - b0;
    m[6]  = 1u; m[7] = 1u; m[8] = 0u;
    m[10] = 1u; m[11] = 1u; m[12] = 0u; m[14] = 0u;

    uint32_t Q[40];
    uint32_t t[4] = {w->target[0], w->target[1], w->target[2], w->target[3]};
    if (ff) { for (int j = 0; j < 4; j++) t[j] -= MD4_IV[j]; }
    if (rolling) {
        Q[w->steps - 4] = t[0];
        Q[w->steps - 1] = t[1];
        Q[w->steps - 2] = t[2];
        Q[w->steps - 3] = t[3];
    } else {
        /* Physical slots: idx%4 == 0->A(t[0]), 1->D(t[3]), 2->C(t[2]), 3->B(t[1]). */
        static const int slot_map[4] = {0, 3, 2, 1};
        for (int idx = w->steps - 4; idx < w->steps; idx++) {
            Q[idx] = t[slot_map[idx & 3]];
        }
    }
    /* Peel Q[N-5] down to Q[28] (independent of m15). */
    for (int i = w->steps - 1; i >= 32; i--) {
        uint32_t f = f_xor(Q[i - 1], Q[i - 2], Q[i - 3]);
        Q[i - 4] = rotr32(Q[i], S_R3[i & 3]) - f - m[G_R3[i - 32]] - K3;
    }

    uint32_t C16 = 0xffffffffu + K2 + m[0];
    uint32_t C17 = K2 + m[4];
    uint32_t C18 = 0xffffffffu + K2;

    while (!atomic_load_explicit(w->found, memory_order_relaxed)) {
        if (w->max_secs > 0.0 && (now_sec() - w->t0) >= w->max_secs) break;
        uint32_t q27 = (uint32_t)splitmix64(&rng);
        Q[27] = q27;
        uint32_t m15 = rotr32(Q[31], 13) - q27 - f_maj(Q[30], Q[29], Q[28]) - K2;
        m[15] = m15;
        for (int i = 30; i >= 24; i--) {
            uint32_t f = f_maj(Q[i - 1], Q[i - 2], Q[i - 3]);
            Q[i - 4] = rotr32(Q[i], S_R2[i & 3]) - f - m[G_R2[i - 16]] - K2;
        }
        uint32_t C20 = rotr32(Q[20], 3) - K2;
        uint32_t C21 = rotr32(Q[21], 5) - K2;
        uint32_t C22 = rotr32(Q[22], 9) - K2;
        uint32_t C23 = rotr32(Q[23], 13) - f_maj(Q[22], Q[21], Q[20]) - K2;
        uint32_t q1_c = d0 + (b0 | c0);

        for (uint64_t q15_64 = 0; q15_64 < (1ULL << 32); q15_64++) {
            if ((q15_64 & ((1u << 21) - 1u)) == 0) {
                if (atomic_load_explicit(w->found, memory_order_relaxed)) break;
                if (w->max_secs > 0.0 && (now_sec() - w->t0) >= w->max_secs) break;
                if (q15_64 > 0) atomic_fetch_add_explicit(w->total_evals, 1u << 21, memory_order_relaxed);
            }
            uint32_t q15 = (uint32_t)q15_64;
            uint32_t q13 = rotr32(q15, 19) - 0xffffffffu - m15;
            uint32_t q16 = rotl32(C16 + f_maj(q15, 0xffffffffu, q13), 3);
            uint32_t q17 = rotl32(q13 + C17 + f_maj(q16, q15, 0xffffffffu), 5);
            uint32_t q18 = rotl32(C18 + f_maj(q17, q16, q15), 9);
            uint32_t q19 = rotl32(q15 + K2 + f_maj(q18, q17, q16), 13);
            uint32_t m1  = C20 - q16 - f_maj(q19, q18, q17);
            uint32_t m5  = C21 - q17 - f_maj(Q[20], q19, q18);
            uint32_t m9  = C22 - q18 - f_maj(Q[21], Q[20], q19);
            uint32_t m13 = C23 - q19;
            uint32_t q9  = rotr32(q13, 7) - 0xffffffffu - m13;
            uint32_t q5  = rotr32(q9,  7) - 0xffffffffu - m9;
            uint32_t q1  = rotr32(q5,  7) - 0xffffffffu - m5;
            if (q1 == rotl32(q1_c + m1, 7)) {
                m[1] = m1; m[5] = m5; m[9] = m9; m[13] = m13;
                uint32_t check[4];
                md4_compress_words(m, MD4_IV, w->steps, rolling, ff, check);
                if (memcmp(check, w->target, 16) == 0) {
                    if (atomic_exchange(w->found, 1) == 0) {
                        for (int i = 0; i < 16; i++) store_le32(w->win_msg + i * 4, m[i]);
                        w->win_len = 64;
                        w->did_hit = 1;
                    }
                    break;
                }
            }
        }
    }
    return NULL;
}

static int self_test(void) {
    /* RFC 1320 Appendix A.5 test vectors for full 48-step padded MD4 */
    struct { const char *msg; const char *hex; } tvs[] = {
        {"", "31d6cfe0d16ae931b73c59d7e0c089c0"},
        {"a", "bde52cb31de33e46245e05fbdbd6fb24"},
        {"abc", "a448017aaf21d8525fc10ae87aa6729d"},
        {"message digest", "d9130a8164549fe818874806e1c7014b"},
        {"abcdefghijklmnopqrstuvwxyz", "d79e1c308aa5bbcdeea8ed63df412da9"},
        {"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789", "043f8582f241db351ce627e153e7f0e4"},
        {"12345678901234567890123456789012345678901234567890123456789012345678901234567890", "e33b4ddc9c38f2199c3e7b164fcc0536"},
    };
    for (size_t i = 0; i < sizeof(tvs) / sizeof(tvs[0]); i++) {
        uint32_t out[4];
        md4_padded_hash((const uint8_t *)tvs[i].msg, strlen(tvs[i].msg), 48, out);
        uint8_t bytes[16], exp[16];
        for (int j = 0; j < 4; j++) store_le32(bytes + j * 4, out[j]);
        parse_hex(tvs[i].hex, exp, 16);
        if (memcmp(bytes, exp, 16) != 0) {
            fprintf(stderr, "RFC 1320 selftest failed on '%s'\n", tvs[i].msg);
            return 0;
        }
    }

    /* Check verified N=40 compress_phys and padded119 reference preimages + N+-1 negative controls */
    uint8_t blk[64], tgt[16], got[16];
    uint32_t w[16], out[4];
    parse_hex("72b5f93daed1bb6279777777eda864207654321032555a11010000000100000000000000a9e50d31010000000100000000000000b7a4d9a8000000009f4d874f", blk, 64);
    parse_hex("a079c1d444455fe6a260894a219779b4", tgt, 16);
    for (int i = 0; i < 16; i++) w[i] = load_le32(blk + i * 4);
    md4_compress_words(w, MD4_IV, 40, 0, 0, out);
    for (int j = 0; j < 4; j++) store_le32(got + j * 4, out[j]);
    if (memcmp(got, tgt, 16) != 0) { fprintf(stderr, "N=40 compress selftest failed\n"); return 0; }
    md4_compress_words(w, MD4_IV, 39, 0, 0, out);
    for (int j = 0; j < 4; j++) store_le32(got + j * 4, out[j]);
    if (memcmp(got, tgt, 16) == 0) { fprintf(stderr, "N=39 negative control failed\n"); return 0; }

    uint8_t msg[119];
    parse_hex("254bcfc90b2dce006f3ec4f6d6e5530f6c8f1db27b51eb795a7c48a82644d19d5e23721fa2ec975f179f9acb123a76842f694adfc44c9e6602a109e7bb5db9290e612a7bdf89e9182bbb1c744f39ef6fa79cf73788f7ba0a0100000001000000000000003c90eed5010000000100000000000000d37708", msg, 119);
    parse_hex("fa3784d9826a66a26675838b630fa423", tgt, 16);
    md4_padded_hash(msg, 119, 40, out);
    for (int j = 0; j < 4; j++) store_le32(got + j * 4, out[j]);
    if (memcmp(got, tgt, 16) != 0) { fprintf(stderr, "N=40 padded selftest failed\n"); return 0; }
    md4_padded_hash(msg, 119, 41, out);
    for (int j = 0; j < 4; j++) store_le32(got + j * 4, out[j]);
    if (memcmp(got, tgt, 16) == 0) { fprintf(stderr, "N=41 negative control failed\n"); return 0; }
    return 1;
}

int main(int argc, char **argv) {
    if (!self_test()) return 1;
    if (argc >= 2 && strcmp(argv[1], "--self-test") == 0) {
        printf("md4_n40 self-test ok: 7/7 RFC 1320 vectors + N=40 compress & 119B padded checks\n");
        return 0;
    }
    if (argc < 4) {
        fprintf(stderr, "Usage: %s --self-test\n", argv[0]);
        fprintf(stderr, "       %s <padded119|compress_phys|compress_ff> <steps=36..40> <target_hex> [threads=8] [max_secs=180] [seed=1]\n", argv[0]);
        return 2;
    }
    int mode = 2;
    if (strcmp(argv[1], "compress_phys") == 0) mode = 0;
    else if (strcmp(argv[1], "compress_ff") == 0) mode = 1;
    else if (strcmp(argv[1], "padded119") == 0) mode = 2;
    else { fprintf(stderr, "unknown mode %s\n", argv[1]); return 2; }

    int steps = atoi(argv[2]);
    if (steps < 36 || steps > 40) { fprintf(stderr, "steps must be 36..40\n"); return 2; }
    uint8_t tgt_bytes[16];
    if (!parse_hex(argv[3], tgt_bytes, 16)) { fprintf(stderr, "invalid target hex\n"); return 2; }
    uint32_t target[4];
    for (int j = 0; j < 4; j++) target[j] = load_le32(tgt_bytes + j * 4);

    int nthreads = (argc >= 5) ? atoi(argv[4]) : 8;
    double max_secs = (argc >= 6) ? atof(argv[5]) : 180.0;
    uint64_t seed = (argc >= 7) ? strtoull(argv[6], NULL, 10) : 1ULL;

    atomic_int found = 0;
    atomic_uint_fast64_t total_evals = 0;
    double t0 = now_sec();
    pthread_t *ths = calloc((size_t)nthreads, sizeof(pthread_t));
    worker_t *ws = calloc((size_t)nthreads, sizeof(worker_t));

    for (int t = 0; t < nthreads; t++) {
        ws[t].mode = mode;
        ws[t].steps = steps;
        memcpy(ws[t].target, target, 16);
        ws[t].tid = t;
        ws[t].nthreads = nthreads;
        ws[t].seed = seed;
        ws[t].max_secs = max_secs;
        ws[t].t0 = t0;
        ws[t].found = &found;
        ws[t].total_evals = &total_evals;
        pthread_create(&ths[t], NULL, (mode == 2) ? worker_padded : worker_compress, &ws[t]);
    }
    for (int t = 0; t < nthreads; t++) pthread_join(ths[t], NULL);

    double dt = now_sec() - t0;
    uint64_t ev = atomic_load(&total_evals);
    int hit = -1;
    for (int t = 0; t < nthreads; t++) if (ws[t].did_hit) hit = t;
    if (hit >= 0) {
        printf("FOUND mode=%s steps=%d target=%s time=%.3fs evals=%" PRIu64 " rate=%.2fB/s len=%zu msg=",
               argv[1], steps, argv[3], dt, ev, (double)ev / (dt * 1e9), ws[hit].win_len);
        print_hex(ws[hit].win_msg, ws[hit].win_len);
        printf("\n");
    } else {
        printf("TIMEOUT mode=%s steps=%d target=%s time=%.3fs evals=%" PRIu64 " rate=%.2fB/s\n",
               argv[1], steps, argv[3], dt, ev, (double)ev / (dt * 1e9));
    }
    free(ths);
    free(ws);
    return (hit >= 0) ? 0 : 1;
}
