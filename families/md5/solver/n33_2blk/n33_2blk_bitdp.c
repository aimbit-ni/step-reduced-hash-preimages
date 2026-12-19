/*
 * n33_2blk_bitdp.c — Standalone C11/NEON/SSE4.1 Solver for 2-Block (128-Byte) Unpadded
 * 33-Step MD5 Preimages (two_block_unpadded_compress, N = 33, 51.56% of MD5).
 *
 * Algebraic Method:
 *   1. Phase 1 (M1, ~0.13s mean on 8T M1 Max NEON): Forward-hash random 64-byte M1 blocks
 *      through 33-step MD5 until CV1 = md5_compress_33(M1, IV) produces target constant
 *      C_Q15_K = -KT[20] - W32 such that X = C_Q15_K + 1 satisfies popc(~X) <= 1
 *      (33 valid values out of 2^32 => ~130M MD5-33 evals).
 *   2. Phase 2 (M2, ~10–13M C18/s on 8T M1 Max CPU):
 *      Fixing Q15 = Q16 = 0xFFFFFFFF makes X = Q17 | Q18 = C_Q15_K + 1 have 31 or 32
 *      one-bits, so GG(Q18, Q17, Q15) = Q18 (independent of Q17). Enumerating Q18 = X ^ inv
 *      without replacement via Gosper's hack (wt(inv) = 0..z_max) leaves 24..31 neutral bits
 *      of Q17, unlocking the Two-Stage Exact Bit-DP at W0 = 3 (<= 8 guesses, ~13 guesses/tri
 *      vs ~304 in baseline N33-T -> ~23x fewer guesses). Exhausted CV1 rounds refresh M1
 *      in ~0.13s for unlimited 2^128 coverage.
 *
 * Build (macOS Apple Silicon):
 *   cc -std=c11 -O3 -mcpu=native -Wall -Wextra -Werror n33_2blk_bitdp.c -lpthread -lm -o n33_2blk_bitdp
 * Build (x86_64 SSE4.1):
 *   cc -std=c11 -O3 -msse4.1 -Wall -Wextra -Werror n33_2blk_bitdp.c -lpthread -lm -o n33_2blk_bitdp
 */

#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif

#include <math.h>
#include <pthread.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#if defined(__ARM_NEON) || defined(__aarch64__)
#include <arm_neon.h>
#define USE_NEON 1
#define USE_SSE 0
#define USE_SCALAR 0
#elif (defined(__x86_64__) || defined(_M_X64)) && defined(__SSE4_1__)
#include <immintrin.h>
#define USE_NEON 0
#define USE_SSE 1
#define USE_SCALAR 0
#else
#define USE_NEON 0
#define USE_SSE 0
#define USE_SCALAR 1
#endif

static inline void sleep_ms(int ms) {
    struct timespec ts = { ms / 1000, (long)(ms % 1000) * 1000000L };
    nanosleep(&ts, NULL);
}

static inline uint64_t now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000ull + (uint64_t)ts.tv_nsec;
}
static inline double now_sec(void) { return 1e-9 * (double)now_ns(); }

static void *xaligned_alloc(size_t align, size_t size) {
    size_t padded = (size + align - 1) & ~(align - 1);
    if (padded == 0) padded = align;
    void *p = aligned_alloc(align, padded);
    if (!p) { fprintf(stderr, "aligned_alloc(%zu,%zu) failed\n", align, padded); exit(1); }
    return p;
}

static inline uint64_t mix64(uint64_t z) {
    z += 0x9E3779B97F4A7C15ull;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

/* ---------------- MD5 constants & scalar compression ---------------- */
static const uint32_t KT[64] = {
    0xd76aa478u,0xe8c7b756u,0x242070dbu,0xc1bdceeeu,0xf57c0fafu,0x4787c62au,0xa8304613u,0xfd469501u,
    0x698098d8u,0x8b44f7afu,0xffff5bb1u,0x895cd7beu,0x6b901122u,0xfd987193u,0xa679438eu,0x49b40821u,
    0xf61e2562u,0xc040b340u,0x265e5a51u,0xe9b6c7aau,0xd62f105du,0x02441453u,0xd8a1e681u,0xe7d3fbc8u,
    0x21e1cde6u,0xc33707d6u,0xf4d50d87u,0x455a14edu,0xa9e3e905u,0xfcefa3f8u,0x676f02d9u,0x8d2a4c8au,
    0xfffa3942u,0x8771f681u,0x6d9d6122u,0xfde5380cu,0xa4beea44u,0x4bdecfa9u,0xf6bb4b60u,0xbebfbc70u,
    0x289b7ec6u,0xeaa127fau,0xd4ef3085u,0x04881d05u,0xd9d4d039u,0xe6db99e5u,0x1fa27cf8u,0xc4ac5665u,
    0xf4292244u,0x432aff97u,0xab9423a7u,0xfc93a039u,0x655b59c3u,0x8f0ccc92u,0xffeff47du,0x85845dd1u,
    0x6fa87e4fu,0xfe2ce6e0u,0xa3014314u,0x4e0811a1u,0xf7537e82u,0xbd3af235u,0x2ad7d2bbu,0xeb86d391u
};
static const int SH[64] = {
    7,12,17,22,7,12,17,22,7,12,17,22,7,12,17,22,
    5, 9,14,20,5, 9,14,20,5, 9,14,20,5, 9,14,20,
    4,11,16,23,4,11,16,23,4,11,16,23,4,11,16,23,
    6,10,15,21,6,10,15,21,6,10,15,21,6,10,15,21
};
static const uint32_t IV_MD5[4] = {0x67452301u, 0xEFCDAB89u, 0x98BADCFEu, 0x10325476u};

#define IDX(r) ((r) + 4)
#define FF(x, y, z) (((x) & (y)) | (~(x) & (z)))
#define GG(x, y, z) (((z) & (x)) | (~(z) & (y)))
#define HH(x, y, z) ((x) ^ (y) ^ (z))

static inline uint32_t rl32(uint32_t x, int s) { s &= 31; return s ? (x << s) | (x >> (32 - s)) : x; }
static inline uint32_t rr(uint32_t x, int s)   { s &= 31; return s ? (x >> s) | (x << (32 - s)) : x; }
static inline int gfun(int t) { return t < 16 ? t : (t < 32 ? (5 * t + 1) % 16 : (t < 48 ? (3 * t + 5) % 16 : (7 * t) % 16)); }
static int partner(int t) {
    if (t < 32) return gfun(t);
    for (int t2 = 16; t2 < 32; t2++) if ((5 * t2 + 1) % 16 == gfun(t)) return t2;
    return gfun(t);
}

static void md5_q_cv(const uint32_t *M, int n, const uint32_t cv[4], uint32_t *Q) {
    Q[IDX(-4)] = cv[0]; Q[IDX(-3)] = cv[3]; Q[IDX(-2)] = cv[2]; Q[IDX(-1)] = cv[1];
    for (int t = 0; t < n; t++) {
        uint32_t x = Q[IDX(t - 1)], y = Q[IDX(t - 2)], z = Q[IDX(t - 3)], f;
        if (t < 16) f = FF(x, y, z);
        else if (t < 32) f = GG(x, y, z);
        else f = HH(x, y, z);
        Q[IDX(t)] = x + rl32(Q[IDX(t - 4)] + f + KT[t] + M[gfun(t)], SH[t]);
    }
}

static void md5_compress_33(const uint32_t *M, const uint32_t cv[4], uint32_t out[4]) {
    uint32_t a = cv[0], b = cv[1], c = cv[2], d = cv[3];
    for (int i = 0; i < 33; i++) {
        uint32_t f = (i < 16) ? FF(b, c, d) : ((i < 32) ? GG(b, c, d) : HH(b, c, d));
        uint32_t nb = b + rl32(a + f + KT[i] + M[gfun(i)], SH[i]);
        a = d; d = c; c = b; b = nb;
    }
    out[0] = a + cv[0]; out[1] = b + cv[1]; out[2] = c + cv[2]; out[3] = d + cv[3];
}

static int parse_hex_words(const char *hex, uint32_t *w, int nwords) {
    if ((int)strlen(hex) != 8 * nwords) return 0;
    for (int k = 0; k < nwords; k++) {
        uint32_t val = 0;
        for (int b = 0; b < 4; b++) {
            unsigned v;
            if (sscanf(hex + 8 * k + 2 * b, "%2x", &v) != 1) return 0;
            val |= (uint32_t)v << (8 * b);
        }
        w[k] = val;
    }
    return 1;
}
static void print_hex_words(const uint32_t *w, int nwords) {
    for (int k = 0; k < nwords; k++)
        for (int b = 0; b < 4; b++) printf("%02x", (w[k] >> (8 * b)) & 0xffu);
}

/* ---------------- SIMD 128-bit abstraction ---------------- */
#if USE_NEON
typedef uint32x4_t v128_t;
static inline v128_t v_set1(uint32_t x) { return vdupq_n_u32(x); }
static inline v128_t v_set4(uint32_t d, uint32_t c, uint32_t b, uint32_t a) { uint32_t arr[4] = {a, b, c, d}; return vld1q_u32(arr); }
static inline v128_t v_zero(void) { return vdupq_n_u32(0); }
static inline v128_t v_load(const uint32_t *p) { return vld1q_u32(p); }
static inline void v_store(uint32_t *p, v128_t v) { vst1q_u32(p, v); }
static inline v128_t v_add(v128_t a, v128_t b) { return vaddq_u32(a, b); }
static inline v128_t v_sub(v128_t a, v128_t b) { return vsubq_u32(a, b); }
static inline v128_t v_and(v128_t a, v128_t b) { return vandq_u32(a, b); }
static inline v128_t v_or(v128_t a, v128_t b) { return vorrq_u32(a, b); }
static inline v128_t v_xor(v128_t a, v128_t b) { return veorq_u32(a, b); }
static inline v128_t v_cmpeq(v128_t a, v128_t b) { return vceqq_u32(a, b); }
static inline v128_t v_gt_u32(v128_t a, v128_t b) { return vcgtq_u32(a, b); }
static inline v128_t v_bsl(v128_t m, v128_t a, v128_t b) { return vbslq_u32(m, a, b); }
#define V_ROTL(x, k) vorrq_u32(vshlq_n_u32((x), (k)), vshrq_n_u32((x), 32 - (k)))
static inline int v_any(v128_t v) { return vmaxvq_u32(v) != 0; }
static inline int v_mask(v128_t v) { static const uint32_t bits[4] = {1u, 2u, 4u, 8u}; return (int)vaddvq_u32(vandq_u32(v, vld1q_u32(bits))); }
static inline v128_t v_madd_modM(v128_t a, v128_t b) {
    v128_t s = vaddq_u32(a, b); s = vsubq_u32(s, vcltq_u32(s, b));
    return vbicq_u32(s, vceqq_u32(s, vdupq_n_u32(0xFFFFFFFFu)));
}
static inline v128_t v_madd_modM_unnorm(v128_t a, v128_t b) {
    v128_t s = vaddq_u32(a, b); return vsubq_u32(s, vcltq_u32(s, b));
}
#elif USE_SSE
typedef __m128i v128_t;
static inline v128_t v_set1(uint32_t x) { return _mm_set1_epi32((int)x); }
static inline v128_t v_set4(uint32_t d, uint32_t c, uint32_t b, uint32_t a) { return _mm_set_epi32((int)d, (int)c, (int)b, (int)a); }
static inline v128_t v_zero(void) { return _mm_setzero_si128(); }
static inline v128_t v_load(const uint32_t *p) { return _mm_load_si128((const __m128i *)p); }
static inline void v_store(uint32_t *p, v128_t v) { _mm_storeu_si128((__m128i *)p, v); }
static inline v128_t v_add(v128_t a, v128_t b) { return _mm_add_epi32(a, b); }
static inline v128_t v_sub(v128_t a, v128_t b) { return _mm_sub_epi32(a, b); }
static inline v128_t v_and(v128_t a, v128_t b) { return _mm_and_si128(a, b); }
static inline v128_t v_or(v128_t a, v128_t b) { return _mm_or_si128(a, b); }
static inline v128_t v_xor(v128_t a, v128_t b) { return _mm_xor_si128(a, b); }
static inline v128_t v_cmpeq(v128_t a, v128_t b) { return _mm_cmpeq_epi32(a, b); }
static inline v128_t v_bsl(v128_t m, v128_t a, v128_t b) { return _mm_or_si128(_mm_and_si128(m, a), _mm_andnot_si128(m, b)); }
static inline int v_mask(v128_t v) { return _mm_movemask_ps(_mm_castsi128_ps(v)); }
static inline int v_any(v128_t v) { return v_mask(v) != 0; }
#define V_ROTL(x, k) _mm_or_si128(_mm_slli_epi32((x), (k)), _mm_srli_epi32((x), 32 - (k)))
static inline v128_t v_madd_modM(v128_t a, v128_t b) {
    v128_t ones = _mm_set1_epi32(-1), s = _mm_add_epi32(a, b);
    v128_t nc = _mm_cmpeq_epi32(_mm_max_epu32(s, b), s);
    s = _mm_sub_epi32(s, _mm_andnot_si128(nc, ones));
    return _mm_andnot_si128(_mm_cmpeq_epi32(s, ones), s);
}
static inline v128_t v_madd_modM_unnorm(v128_t a, v128_t b) {
    v128_t ones = _mm_set1_epi32(-1), s = _mm_add_epi32(a, b);
    v128_t nc = _mm_cmpeq_epi32(_mm_max_epu32(s, b), s);
    return _mm_sub_epi32(s, _mm_andnot_si128(nc, ones));
}
#else /* USE_SCALAR portable C11 fallback */
typedef struct { uint32_t v[4]; } v128_t;
static inline v128_t v_set1(uint32_t x) { v128_t r = {{x, x, x, x}}; return r; }
static inline v128_t v_set4(uint32_t d, uint32_t c, uint32_t b, uint32_t a) { v128_t r = {{a, b, c, d}}; return r; }
static inline v128_t v_zero(void) { v128_t r = {{0, 0, 0, 0}}; return r; }
static inline v128_t v_load(const uint32_t *p) { v128_t r = {{p[0], p[1], p[2], p[3]}}; return r; }
static inline void v_store(uint32_t *p, v128_t x) { p[0] = x.v[0]; p[1] = x.v[1]; p[2] = x.v[2]; p[3] = x.v[3]; }
static inline v128_t v_add(v128_t a, v128_t b) { v128_t r = {{a.v[0]+b.v[0], a.v[1]+b.v[1], a.v[2]+b.v[2], a.v[3]+b.v[3]}}; return r; }
static inline v128_t v_sub(v128_t a, v128_t b) { v128_t r = {{a.v[0]-b.v[0], a.v[1]-b.v[1], a.v[2]-b.v[2], a.v[3]-b.v[3]}}; return r; }
static inline v128_t v_and(v128_t a, v128_t b) { v128_t r = {{a.v[0]&b.v[0], a.v[1]&b.v[1], a.v[2]&b.v[2], a.v[3]&b.v[3]}}; return r; }
static inline v128_t v_or(v128_t a, v128_t b) { v128_t r = {{a.v[0]|b.v[0], a.v[1]|b.v[1], a.v[2]|b.v[2], a.v[3]|b.v[3]}}; return r; }
static inline v128_t v_xor(v128_t a, v128_t b) { v128_t r = {{a.v[0]^b.v[0], a.v[1]^b.v[1], a.v[2]^b.v[2], a.v[3]^b.v[3]}}; return r; }
static inline v128_t v_cmpeq(v128_t a, v128_t b) { v128_t r = {{a.v[0]==b.v[0]?~0u:0u, a.v[1]==b.v[1]?~0u:0u, a.v[2]==b.v[2]?~0u:0u, a.v[3]==b.v[3]?~0u:0u}}; return r; }
static inline v128_t v_gt_u32(v128_t a, v128_t b) { v128_t r = {{a.v[0]>b.v[0]?~0u:0u, a.v[1]>b.v[1]?~0u:0u, a.v[2]>b.v[2]?~0u:0u, a.v[3]>b.v[3]?~0u:0u}}; return r; }
static inline v128_t v_bsl(v128_t m, v128_t a, v128_t b) { v128_t r = {{(m.v[0]&a.v[0])|(~m.v[0]&b.v[0]), (m.v[1]&a.v[1])|(~m.v[1]&b.v[1]), (m.v[2]&a.v[2])|(~m.v[2]&b.v[2]), (m.v[3]&a.v[3])|(~m.v[3]&b.v[3])}}; return r; }
static inline v128_t v_rotl_fn(v128_t x, int k) { v128_t r = {{rl32(x.v[0],k), rl32(x.v[1],k), rl32(x.v[2],k), rl32(x.v[3],k)}}; return r; }
#define V_ROTL(x, k) v_rotl_fn((x), (k))
static inline int v_mask(v128_t x) { return (int)(((x.v[0]>>31)&1u) | (((x.v[1]>>31)&1u)<<1) | (((x.v[2]>>31)&1u)<<2) | (((x.v[3]>>31)&1u)<<3)); }
static inline int v_any(v128_t x) { return (x.v[0] | x.v[1] | x.v[2] | x.v[3]) != 0; }
static inline v128_t v_madd_modM(v128_t a, v128_t b) {
    v128_t r;
    for (int i = 0; i < 4; i++) { uint32_t s = a.v[i] + b.v[i]; s += (s < b.v[i]); if (s == 0xFFFFFFFFu) s = 0; r.v[i] = s; }
    return r;
}
static inline v128_t v_madd_modM_unnorm(v128_t a, v128_t b) {
    v128_t r;
    for (int i = 0; i < 4; i++) { uint32_t s = a.v[i] + b.v[i]; r.v[i] = s + (s < b.v[i]); }
    return r;
}
#endif

/* ---------------- Arithmetic mod M = 2^32 - 1 ---------------- */
static const uint64_t NN = 0xFFFFFFFFull;
static inline uint64_t fo(uint64_t x) { x = (x & NN) + (x >> 32); x = (x & NN) + (x >> 32); return x == NN ? 0 : x; }
static inline uint64_t mdn(int64_t x) { if (x >= 0) return fo((uint64_t)x); uint64_t y = fo((uint64_t)(-x)); return y ? NN - y : 0; }
static inline uint64_t mul(uint64_t a, uint64_t b) { return fo(a * b); }
static inline uint64_t pwr(int e) { return 1ull << (((e % 32) + 32) % 32); }
static int64_t eg(int64_t a, int64_t b, int64_t *x, int64_t *y) {
    if (!b) { *x = 1; *y = 0; return a; }
    int64_t x1, y1; int64_t g = eg(b, a % b, &x1, &y1); *x = y1; *y = x1 - (a / b) * y1; return g;
}
static inline uint32_t madd(uint32_t a, uint32_t b) { uint64_t s = (uint64_t)a + b; s = (s & NN) + (s >> 32); return s == NN ? 0 : (uint32_t)s; }
static inline uint32_t msub(uint32_t a, uint32_t b) { return a >= b ? a - b : (uint32_t)(a + NN - b); }
static inline uint32_t rotc(uint32_t x, int k) { return x == 0xFFFFFFFFu ? 0 : rl32(x, k); }

/* ============================================================================
 * PHASE 1: Fast 4-wide NEON/SSE4.1 M1 finder for 33-step MD5
 * Finds M1 -> CV1 such that C_Q15_K = -KT[20] - W32 satisfies:
 *   Q15 = 0xFFFFFFFF => X = C_Q15_K + 1 has popc(~X) <= 1
 *   i.e., nx = 0xFFFFFFFE - C_Q15_K satisfies (nx & (nx - 1)) == 0
 *   (33 valid values out of 2^32 => ~130M MD5-33 evals => ~0.13s on 8T NEON!)
 * ============================================================================ */
typedef struct {
    int tid;
    uint32_t target[4];
    uint64_t seed;
    uint64_t *next_chunk;
    volatile int *stop;
    pthread_mutex_t *mtx;
    int *found;
    uint32_t *win_m1;
    uint32_t *win_cv1;
    uint64_t evals;
} m1_arg_t;

#define V_FF(b, c, d) v_bsl((b), (c), (d))
#define V_GG(b, c, d) v_bsl((d), (b), (c))
#define V_HH(b, c, d) v_xor(v_xor((b), (c)), (d))
#define V_STEP_F(a,b,c,d,m,k,s) do { (a) = v_add((b), V_ROTL(v_add(v_add((a), V_FF((b),(c),(d))), v_add((m), v_set1(k))), (s))); } while(0)
#define V_STEP_G(a,b,c,d,m,k,s) do { (a) = v_add((b), V_ROTL(v_add(v_add((a), V_GG((b),(c),(d))), v_add((m), v_set1(k))), (s))); } while(0)
#define V_STEP_H(a,b,c,d,m,k,s) do { (a) = v_add((b), V_ROTL(v_add(v_add((a), V_HH((b),(c),(d))), v_add((m), v_set1(k))), (s))); } while(0)

static void *m1_n33_worker(void *arg) {
    m1_arg_t *A = (m1_arg_t *)arg;
    uint32_t m[16];
    uint64_t r = mix64(A->seed ^ 0x4D314E3333000001ull);
    for (int i = 0; i < 14; i++) m[i] = (uint32_t)(r = mix64(r));
    m[14] = 0; m[15] = 0;

    /* Precompute steps 0..13 (independent of m[14], m[15]!) */
    uint32_t a0 = IV_MD5[0], b0 = IV_MD5[1], c0 = IV_MD5[2], d0 = IV_MD5[3];
    for (int i = 0; i < 14; i++) {
        uint32_t nb = b0 + rl32(a0 + FF(b0, c0, d0) + KT[i] + m[i], SH[i]);
        a0 = d0; d0 = c0; c0 = b0; b0 = nb;
    }

    const v128_t iv0 = v_set1(IV_MD5[0]), iv1 = v_set1(IV_MD5[1]), iv2 = v_set1(IV_MD5[2]), iv3 = v_set1(IV_MD5[3]);
    const v128_t tg0 = v_set1(A->target[0]), tg1 = v_set1(A->target[1]), tg2 = v_set1(A->target[2]), tg3 = v_set1(A->target[3]);
    const v128_t mk20 = v_set1(0u - KT[20]), k32v = v_set1(KT[32]);
    const v128_t c_fe = v_set1(0xFFFFFFFEu), onev = v_set1(1u), zerov = v_zero();
    v128_t vm[14];
    for (int i = 0; i < 14; i++) vm[i] = v_set1(m[i]);
    const v128_t lane = v_set4(3u, 2u, 1u, 0u);
    const v128_t step4 = v_set1(4u);

    uint64_t local_evals = 0;
    while (!__atomic_load_n(A->stop, __ATOMIC_RELAXED)) {
        uint64_t ch = __atomic_fetch_add(A->next_chunk, 1, __ATOMIC_RELAXED);
        uint32_t m14_val = (uint32_t)(ch >> 16);
        uint32_t m15_base = (uint32_t)((ch & 0xFFFFu) << 16);
        v128_t vm14 = v_set1(m14_val);
        /* Step 14 depends only on m14_val — hoist outside the 65536-iter m15 loop */
        uint32_t b15s = b0 + rl32(a0 + FF(b0, c0, d0) + KT[14] + m14_val, 17);
        v128_t sa = v_set1(d0), sb = v_set1(b15s), sc = v_set1(b0), sd = v_set1(c0);

        v128_t vm15 = v_add(v_set1(m15_base), lane);
        for (uint32_t off = 0; off < 65536u; off += 4u) {
            v128_t a = sa, b = sb, c = sc, d = sd;
            /* Step 15 (g=15) */
            V_STEP_F(a, b, c, d, vm15, KT[15], 22);
            /* Round 2: steps 16..31 (4 steps per cycle: a, d, c, b) */
            V_STEP_G(d, a, b, c, vm[1],  KT[16],  5);
            V_STEP_G(c, d, a, b, vm[6],  KT[17],  9);
            V_STEP_G(b, c, d, a, vm[11], KT[18], 14);
            V_STEP_G(a, b, c, d, vm[0],  KT[19], 20);
            V_STEP_G(d, a, b, c, vm[5],  KT[20],  5);
            V_STEP_G(c, d, a, b, vm[10], KT[21],  9);
            V_STEP_G(b, c, d, a, vm15,   KT[22], 14);
            V_STEP_G(a, b, c, d, vm[4],  KT[23], 20);
            V_STEP_G(d, a, b, c, vm[9],  KT[24],  5);
            V_STEP_G(c, d, a, b, vm14,   KT[25],  9);
            V_STEP_G(b, c, d, a, vm[3],  KT[26], 14);
            V_STEP_G(a, b, c, d, vm[8],  KT[27], 20);
            V_STEP_G(d, a, b, c, vm[13], KT[28],  5);
            V_STEP_G(c, d, a, b, vm[2],  KT[29],  9);
            V_STEP_G(b, c, d, a, vm[7],  KT[30], 14);
            V_STEP_G(a, b, c, d, vm[12], KT[31], 20);
            /* Step 32 (g=5): updates d -> becomes new b; final (a,b,c,d) = (c, d_new, a, b) */
            V_STEP_H(d, a, b, c, vm[5],  KT[32],  4);
            /* After step 32: a_out = c + IV[0], b_out = d + IV[1], c_out = a + IV[2], d_out = b + IV[3] */
            v128_t t29 = v_sub(tg0, v_add(c, iv0));
            v128_t t32 = v_sub(tg1, v_add(d, iv1));
            v128_t t31 = v_sub(tg2, v_add(a, iv2));
            v128_t t30 = v_sub(tg3, v_add(b, iv3));
            /* w32 = rr(t32 - t31, 4) - t29 - (t31 ^ t30 ^ t29) - K32; cq15k = -K20 - w32 */
            v128_t w32 = v_sub(v_sub(v_sub(V_ROTL(v_sub(t32, t31), 28), t29), V_HH(t31, t30, t29)), k32v);
            v128_t cq15k = v_sub(mk20, w32);
            v128_t nx = v_sub(c_fe, cq15k);
            v128_t hit = v_cmpeq(v_and(nx, v_sub(nx, onev)), zerov);
            if (__builtin_expect(v_any(hit), 0)) {
                int hm = v_mask(hit);
                for (int l = 0; l < 4; l++) if ((hm >> l) & 1) {
                    uint32_t cm[16], cv1[4];
                    memcpy(cm, m, sizeof cm);
                    cm[14] = m14_val; cm[15] = m15_base + off + (uint32_t)l;
                    md5_compress_33(cm, IV_MD5, cv1);
                    uint32_t T29 = A->target[0] - cv1[0], T32 = A->target[1] - cv1[1];
                    uint32_t T31 = A->target[2] - cv1[2], T30 = A->target[3] - cv1[3];
                    uint32_t sw32 = rr(T32 - T31, 4) - T29 - HH(T31, T30, T29) - KT[32];
                    uint32_t scq = 0u - KT[20] - sw32;
                    uint32_t snx = 0xFFFFFFFEu - scq;
                    if ((snx & (snx - 1u)) == 0) {
                        pthread_mutex_lock(A->mtx);
                        if (!*A->found) {
                            *A->found = 1;
                            memcpy(A->win_m1, cm, sizeof cm);
                            memcpy(A->win_cv1, cv1, sizeof cv1);
                            __atomic_store_n(A->stop, 1, __ATOMIC_RELEASE);
                        }
                        pthread_mutex_unlock(A->mtx);
                        A->evals = local_evals + off + (uint32_t)l + 1u;
                        return NULL;
                    }
                }
            }
            vm15 = v_add(vm15, step4);
        }
        local_evals += 65536u;
    }
    A->evals = local_evals;
    return NULL;
}

static int find_m1_n33(const uint32_t target[4], uint64_t seed, int nth,
                       uint32_t out_m1[16], uint32_t out_cv1[4], uint64_t *out_evals, double *out_s) {
    if (nth > 16) nth = 16;
    uint64_t next_chunk = 0;
    volatile int stop = 0;
    int found = 0;
    pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
    m1_arg_t args[16];
    pthread_t th[16];
    double t0 = now_sec();
    for (int i = 0; i < nth; i++) {
        args[i] = (m1_arg_t){ i, {target[0], target[1], target[2], target[3]}, seed,
                              &next_chunk, &stop, &mtx, &found, out_m1, out_cv1, 0 };
        pthread_create(&th[i], NULL, m1_n33_worker, &args[i]);
    }
    for (int i = 0; i < nth; i++) pthread_join(th[i], NULL);
    double dt = now_sec() - t0;
    uint64_t tot = 0; for (int i = 0; i < nth; i++) tot += args[i].evals;
    if (out_evals) *out_evals = tot;
    if (out_s) *out_s = dt;
    return found ? 0 : 1;
}

/* ============================================================================
 * PHASE 2: N33-T over arbitrary CV1 with Two-Stage Exact Bit-DP
 * ============================================================================ */
static uint32_t TARGET[4], CV1[4], CVW[4];
static uint32_t T29, T30, T31, T32;
static uint32_t W32_c, W29_c, W26_c, W23_c, W30_c, c31, C_Q15_K;
static uint32_t C_Q0_base, C_Q2_K, C_Q7_K;

static void update_m2_consts(void) {
    CVW[0] = CV1[0]; CVW[1] = CV1[3]; CVW[2] = CV1[2]; CVW[3] = CV1[1]; /* Q[-4..-1] = (a,d,c,b) */
    T29 = TARGET[0] - CV1[0];
    T32 = TARGET[1] - CV1[1];
    T31 = TARGET[2] - CV1[2];
    T30 = TARGET[3] - CV1[3];
    W32_c = rr(T32 - T31, 4) - T29 - HH(T31, T30, T29) - KT[32];
    C_Q15_K = 0u - KT[20] - W32_c;
    W29_c = 1u - T29 - KT[29];
    W26_c = 2u - KT[26];
    W23_c = 2u - KT[23];
    W30_c = rr(T30 - T29, 14) + 1u - T29 - KT[30];
    c31   = rr(T31 - T30, 20) - (T30 & T29) - KT[31];
    C_Q0_base = CVW[0] + FF(CVW[3], CVW[2], CVW[1]) + KT[0] - KT[19];
    C_Q2_K    = W29_c + CVW[2] + KT[2];
    C_Q7_K    = W30_c + KT[7];
}

static void q_init(uint32_t *Q) {
    memset(Q, 0, 44 * sizeof(uint32_t));
    for (int k = 0; k < 4; k++) Q[IDX(-4 + k)] = CVW[k];
    Q[IDX(29)] = T29; Q[IDX(30)] = T30; Q[IDX(31)] = T31; Q[IDX(32)] = T32;
    Q[IDX(11)] = 0u; Q[IDX(12)] = Q[IDX(13)] = 0xFFFFFFFFu;
    Q[IDX(15)] = Q[IDX(16)] = 0xFFFFFFFFu;
    Q[IDX(19)] = Q[IDX(20)] = Q[IDX(22)] = Q[IDX(23)] = Q[IDX(25)] = Q[IDX(26)] = 0xFFFFFFFFu;
    Q[IDX(28)] = T29;
}

static inline uint32_t f_Q21(const uint32_t *Q) {
    uint32_t n60 = FF(Q[IDX(9)], Q[IDX(8)], Q[IDX(7)]);
    uint32_t n62 = rl32(Q[IDX(10)] - Q[IDX(9)], 15);
    return 0xFFFFFFFFu + rl32(0x0244b8a1u - Q[IDX(6)] + Q[IDX(17)] - n60 + n62, 9);
}
static inline uint32_t f_Q14(const uint32_t *Q) {
    uint32_t n96 = rl32(Q[IDX(24)], 23);
    return 0xFFFFFFFFu + rl32(0xe3423bb6u + Q[IDX(10)] - Q[IDX(21)] - Q[IDX(24)] - n96, 17);
}
static inline uint32_t f_C22(const uint32_t *Q) {
    uint32_t n70 = rl32(Q[IDX(15)] - Q[IDX(14)], 10);
    uint32_t n73 = rl32(Q[IDX(21)], 18);
    return 0x7112219eu - Q[IDX(18)] - Q[IDX(21)] - n70 - n73;
}
static inline uint32_t f_C18(const uint32_t *Q) {
    uint32_t n33 = FF(Q[IDX(10)], Q[IDX(9)], Q[IDX(8)]);
    uint32_t n35 = rl32(0u - Q[IDX(10)], 10);
    uint32_t n38 = Q[IDX(15)] & Q[IDX(17)];
    uint32_t n40 = rl32(Q[IDX(18)] - Q[IDX(17)], 18);
    return 0x62fe7d6du - Q[IDX(14)] + Q[IDX(7)] + n33 - n35 - n38 + n40;
}

static volatile int STOP = 0;

/* ---------------- 4-block solver (C24, compact KMAX=32) ---------------- */
static uint64_t lam4, lam4i;
static inline uint32_t chain4(uint32_t Q5, uint32_t Q7, uint32_t k27, uint32_t u,
                              uint32_t *q8, uint32_t *q9, uint32_t *q24) {
    uint32_t Q8 = Q7 + rl32(rr(u + 1u, 20) + k27, 7);
    uint32_t Q9 = u - c31 - 1u - Q8 - KT[12];
    uint32_t Q24 = rr(T29 - u, 5) - u - KT[28] + Q9 + KT[13];
    *q8 = Q8; *q9 = Q9; *q24 = Q24;
    return rr(Q24 + 1u, 5) + 2u - KT[24] - rr(Q9 - Q8, 12) + Q5 + KT[9];
}
static inline uint64_t beta4(uint32_t Q5, uint32_t Q7, uint32_t k27) {
    uint64_t c8 = mdn((int64_t)Q7 + (int64_t)pwr(19) + (int64_t)mul(pwr(7), fo(k27)));
    uint64_t c9 = mdn(-(int64_t)c31 - 1 - (int64_t)KT[12] - (int64_t)c8);
    uint64_t c24 = mdn((int64_t)mul(pwr(27), T29) - KT[28] + (int64_t)c9 + KT[13]);
    return mdn((int64_t)mul(pwr(27), mdn((int64_t)c24 + 1)) + 2 - (int64_t)KT[24]
               - (int64_t)mul(pwr(20), mdn((int64_t)c9 - (int64_t)c8)) + Q5 + KT[9]);
}

#define KMAX 32
typedef struct {
    v128_t wp1;
#if USE_NEON || USE_SCALAR
    v128_t wp;
#else
    v128_t wb;
#endif
} wp_pair_t;
typedef struct { uint32_t W4[KMAX]; wp_pair_t W[KMAX]; } tab_t;

static uint32_t W4[KMAX];
static tab_t TAB0 __attribute__((aligned(16)));
static tab_t *TABK = NULL;
static int KLB = 3;

static inline int klasse(uint32_t k27, uint32_t Q7, uint32_t Q5) {
    if (!KLB) return 0;
    int sh = 32 - KLB;
    return (int)((k27 >> sh) | ((Q7 >> sh) << KLB) | ((Q5 >> sh) << (2 * KLB)));
}
static void tab_fuellen(tab_t *T, const uint32_t *w4, int KR) {
    for (int w = 0; w < KR; w++) {
        T->W4[w] = w4[w];
        uint32_t wp = rotc(w4[w], 12);
        T->W[w].wp1 = v_set1(wp + 1u);
#if USE_NEON || USE_SCALAR
        T->W[w].wp = v_set1(wp);
#else
        T->W[w].wb = v_set1(wp ^ 0x80000000u);
#endif
    }
}
static void build_w4(int KR) {
    static uint64_t nv[1 << 16]; static long nc[1 << 16];
    int n = 0; uint64_t t = 99;
    for (int i = 0; i < 2000; i++) {
        uint32_t Q4 = (uint32_t)(t = mix64(t)), Q5 = (uint32_t)(t = mix64(t)),
                 Q6 = (uint32_t)(t = mix64(t)), Q7 = (uint32_t)(t = mix64(t));
        uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8];
        uint64_t b = beta4(Q5, Q7, k27);
        for (int j = 0; j < 200; j++) {
            uint32_t u = (uint32_t)(t = mix64(t)), a1, a2, a3;
            uint32_t r = chain4(Q5, Q7, k27, u, &a1, &a2, &a3);
            uint32_t Fc = 0u - r;
            uint64_t nu = mdn(0 - (int64_t)mul(lam4, u) - (int64_t)b - (int64_t)fo(Fc));
            int k; for (k = 0; k < n; k++) if (nv[k] == nu) { nc[k]++; break; }
            if (k == n && n < (1 << 16)) { nv[n] = nu; nc[n] = 1; n++; }
        }
    }
    for (int w = 0; w < KR; w++) {
        int bi = 0; for (int k = 1; k < n; k++) if (nc[k] > nc[bi]) bi = k;
        W4[w] = (uint32_t)mul(nv[bi], lam4i); nc[bi] = -1;
    }
    tab_fuellen(&TAB0, W4, KR);
}

typedef struct { int ncl, KR, nper; uint64_t seed; int next_cl; } tabk_work_t;
static void *tabk_worker(void *arg) {
    tabk_work_t *W = (tabk_work_t *)arg;
    const int HS = 1 << 13;
    uint64_t *hv = malloc(8 * (size_t)HS);
    long *hc = malloc(sizeof(long) * (size_t)HS);
    uint32_t mk = KLB ? (0xFFFFFFFFu >> KLB) : 0xFFFFFFFFu;
    int sh = 32 - KLB; uint32_t cm = (1u << KLB) - 1u;
    for (;;) {
        int cl = __atomic_fetch_add(&W->next_cl, 1, __ATOMIC_RELAXED);
        if (cl >= W->ncl) break;
        memset(hc, 0, sizeof(long) * (size_t)HS);
        uint64_t t = mix64(W->seed ^ (0x51ED0000ull + (uint64_t)cl));
        for (int i = 0; i < W->nper; i++) {
            uint32_t k27 = ((uint32_t)(t = mix64(t)) & mk) | (KLB ? (uint32_t)(cl & cm) << sh : 0);
            uint32_t Q7  = ((uint32_t)(t = mix64(t)) & mk) | (KLB ? (uint32_t)((cl >> KLB) & cm) << sh : 0);
            uint32_t Q5  = ((uint32_t)(t = mix64(t)) & mk) | (KLB ? (uint32_t)((cl >> (2 * KLB)) & cm) << sh : 0);
            uint64_t b = beta4(Q5, Q7, k27);
            for (int j = 0; j < 200; j++) {
                uint32_t u = (uint32_t)(t = mix64(t)), a1, a2, a3;
                uint32_t r = chain4(Q5, Q7, k27, u, &a1, &a2, &a3);
                uint32_t Fc = 0u - r;
                uint64_t nu = mdn(0 - (int64_t)mul(lam4, u) - (int64_t)b - (int64_t)fo(Fc));
                uint32_t hh = (uint32_t)(mix64(nu) & (uint64_t)(HS - 1));
                while (hc[hh] && hv[hh] != nu) hh = (hh + 1) & (HS - 1);
                hv[hh] = nu; hc[hh]++;
            }
        }
        uint32_t w4[KMAX];
        for (int w = 0; w < W->KR; w++) {
            int bi = 0; for (int k = 1; k < HS; k++) if (hc[k] > hc[bi]) bi = k;
            w4[w] = (uint32_t)mul(hv[bi], lam4i); hc[bi] = -1;
        }
        tab_fuellen(&TABK[cl], w4, W->KR);
    }
    free(hv); free(hc);
    return NULL;
}
static void build_tabk(int KR, int nper, uint64_t seed, int nth) {
    int ncl = 1 << (3 * KLB);
    if (!TABK) TABK = xaligned_alloc(16, (size_t)ncl * sizeof(tab_t));
    tabk_work_t W = { ncl, KR, nper, seed, 0 };
    if (nth <= 1 || ncl < 4) { tabk_worker(&W); return; }
    int nt = nth < 16 ? nth : 16; if (nt > ncl) nt = ncl;
    pthread_t th[16];
    for (int i = 0; i < nt; i++) pthread_create(&th[i], NULL, tabk_worker, &W);
    for (int i = 0; i < nt; i++) pthread_join(th[i], NULL);
}

typedef struct { uint32_t u, q8, q9, q24; } wurzel_t;
#if USE_NEON || USE_SCALAR
#define BLK_Y1(Av_, Akv_, T_, w_) v_sub(v_sub((Akv_), (T_)->W[(w_)].wp1), v_gt_u32((Av_), (T_)->W[(w_)].wp))
#else
#define BLK_Y1(Abv_, Akv_, T_, w_) _mm_sub_epi32(_mm_sub_epi32((Akv_), (T_)->W[(w_)].wp1), _mm_cmpgt_epi32((Abv_), (T_)->W[(w_)].wb))
#endif

typedef struct {
    v128_t k27v, Q7v, Q6v, C9v, T29v, C24v, C5v, zero, ones_u;
    uint32_t Q5, Q6, Q7, D, k27;
} blkv_t;
static inline void blkv_init(blkv_t *V, uint32_t Q5, uint32_t Q6, uint32_t Q7, uint32_t D, uint32_t k27) {
    V->k27v = v_set1(k27); V->Q7v = v_set1(Q7); V->Q6v = v_set1(Q6);
    V->C9v = v_set1(c31 + 1u + KT[12]); V->T29v = v_set1(T29);
    V->C24v = v_set1(KT[13] - KT[28]); V->C5v = v_set1(Q5 + KT[9] + 2u - KT[24]);
    V->zero = v_zero(); V->ones_u = v_set1(1u);
    V->Q5 = Q5; V->Q6 = Q6; V->Q7 = Q7; V->D = D; V->k27 = k27;
}

static __attribute__((noinline)) int blk_voll(int m, v128_t y1, v128_t Gv, const blkv_t *V,
                                              wurzel_t *out, int n, int maxo) {
    v128_t y0 = v_sub(y1, V->k27v);
    v128_t uv = v_sub(V_ROTL(y0, 20), V->ones_u);
    v128_t q8 = v_add(V_ROTL(y1, 7), V->Q7v);
    v128_t q9 = v_sub(v_sub(uv, q8), V->C9v);
    v128_t t  = v_sub(V->T29v, uv);
    v128_t q24 = v_add(v_add(v_sub(V_ROTL(t, 27), uv), q9), V->C24v);
    v128_t a  = v_add(q24, V->ones_u);
    v128_t b  = v_sub(q9, q8);
    v128_t r  = v_add(v_sub(V_ROTL(a, 27), V_ROTL(b, 20)), V->C5v);
    v128_t ph = v_add(r, v_xor(V->Q6v, Gv));
    int mm = v_mask(v_cmpeq(ph, V->zero)) & m;
    if (__builtin_expect(mm != 0, 0)) {
        uint32_t ul[4], gl[4]; v_store(ul, uv); v_store(gl, Gv);
        for (int l = 0; l < 4; l++) if ((mm >> l) & 1) {
            uint32_t q8s, q9s, q24s;
            uint32_t rr_ = chain4(V->Q5, V->Q7, V->k27, ul[l], &q8s, &q9s, &q24s);
            if ((q8s & V->D) != gl[l]) continue;
            if ((uint32_t)(rr_ + FF(q8s, V->Q7, V->Q6)) != 0) continue;
            if (n < maxo) { out[n].u = ul[l]; out[n].q8 = q8s; out[n].q9 = q9s; out[n].q24 = q24s; }
            n++;
        }
    }
    return n;
}

static int block_small_wt(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR,
                          wurzel_t *out, int maxo, long *ng, const tab_t *T) {
    uint32_t D = Q7 ^ Q6;
    uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8];
    uint64_t b0 = beta4(Q5, Q7, k27);
    int n = 0; uint32_t sub = 0;
    do {
        uint32_t G = sub; (*ng)++;
        uint64_t bt = mdn((int64_t)b0 + (int64_t)fo(Q6 ^ G));
        uint64_t u0 = mul(mdn(-(int64_t)bt), lam4i);
        for (int w = 0; w < KR; w++) {
            uint64_t uu = u0 >= T->W4[w] ? u0 - T->W4[w] : u0 + NN - T->W4[w];
            uint32_t uv = (uint32_t)uu, q8, q9, q24;
            uint32_t r = chain4(Q5, Q7, k27, uv, &q8, &q9, &q24);
            if ((q8 & D) != G) continue;
            if ((uint32_t)(r + FF(q8, Q7, Q6)) != 0) continue;
            if (n < maxo) { out[n].u = uv; out[n].q8 = q8; out[n].q9 = q9; out[n].q24 = q24; }
            n++;
        }
        sub = (sub - D) & D;
    } while (sub);
    return n < maxo ? n : maxo;
}

static int block_simd_t(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR,
                        wurzel_t *out, int maxo, long *ng, const tab_t *T) {
    if (KR > KMAX) KR = KMAX;
    uint32_t D = Q7 ^ Q6; int wt = __builtin_popcount(D);
    if (wt < 2) return block_small_wt(Q4, Q5, Q6, Q7, KR, out, maxo, ng, T);
    uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8];
    uint64_t b0 = beta4(Q5, Q7, k27);
    int n = 0;
    int a = __builtin_ctz(D); uint32_t D2 = D & (D - 1);
    int b = __builtin_ctz(D2); uint32_t Dhi = D2 & (D2 - 1);
    int nh = wt - 2; int pos[32];
    { uint32_t x = Dhi; int k = 0; while (x) { pos[k++] = __builtin_ctz(x); x &= x - 1; } }
    const uint32_t L = (uint32_t)lam4i;
    uint32_t u00 = (uint32_t)mul(mdn(-(int64_t)mdn((int64_t)b0 + (int64_t)fo(Q6))), lam4i);
    uint32_t Ahi = rotc(u00 + 1u, 12);
    uint32_t Ra = rotc(L, (a + 12) & 31), Rb = rotc(L, (b + 12) & 31);
    uint32_t da = ((Q6 >> a) & 1) ? Ra : msub(0, Ra);
    uint32_t db = ((Q6 >> b) & 1) ? Rb : msub(0, Rb);
    const v128_t dv = v_set4(madd(da, db), db, da, 0);
    const v128_t Gc = v_set4((1u << a) | (1u << b), 1u << b, 1u << a, 0);
    const v128_t k27v = v_set1(k27), Q7v = v_set1(Q7), Dv = v_set1(D);
#if USE_SSE
    const v128_t biasv = v_set1(0x80000000u);
#endif
    blkv_t V; blkv_init(&V, Q5, Q6, Q7, D, k27);
    uint32_t Rp[32], RpN[32];
    for (int j = 0; j < nh; j++) { Rp[j] = rotc(L, (pos[j] + 12) & 31); RpN[j] = msub(0, Rp[j]); }
    uint32_t Ghi = 0, cnt = 0, lim = 1u << nh;
    for (;;) {
        v128_t Av = v_madd_modM(v_set1(Ahi), dv), Gv = v_or(v_set1(Ghi), Gc), Akv = v_add(Av, k27v);
#if USE_NEON || USE_SCALAR
        v128_t Acmp = Av;
#else
        v128_t Acmp = v_xor(Av, biasv);
#endif
#define BLK_Q8(w) ({ v128_t y1_ = BLK_Y1(Acmp, Akv, T, w); v128_t z_ = V_ROTL(y1_, 7); v_cmpeq(v_and(v_add(z_, Q7v), Dv), Gv); })
        int w = 0;
        for (; w + 4 <= KR; w += 4) {
            v128_t e0 = BLK_Q8(w), e1 = BLK_Q8(w + 1), e2 = BLK_Q8(w + 2), e3 = BLK_Q8(w + 3);
            if (__builtin_expect(v_any(v_or(v_or(e0, e1), v_or(e2, e3))), 0)) {
                v128_t ev[4] = {e0, e1, e2, e3};
                for (int k = 0; k < 4; k++) { int m = v_mask(ev[k]); if (m) n = blk_voll(m, BLK_Y1(Acmp, Akv, T, w + k), Gv, &V, out, n, maxo); }
            }
        }
        for (; w < KR && w < KMAX; w++) { int m = v_mask(BLK_Q8(w)); if (__builtin_expect(m, 0)) n = blk_voll(m, BLK_Y1(Acmp, Akv, T, w), Gv, &V, out, n, maxo); }
#undef BLK_Q8
        if (++cnt == lim) break;
        int j = __builtin_ctz(cnt), p = pos[j];
        Ahi = madd(Ahi, (((Q6 ^ Ghi) >> p) & 1) ? Rp[j] : RpN[j]);
        Ghi ^= 1u << p;
    }
    *ng += 1l << wt;
    return n < maxo ? n : maxo;
}

static int block_simd8_t(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR,
                         wurzel_t *out, int maxo, long *ng, const tab_t *T) {
    if (KR > KMAX) KR = KMAX;
    uint32_t D = Q7 ^ Q6; int wt = __builtin_popcount(D);
    if (wt < 3) return block_simd_t(Q4, Q5, Q6, Q7, KR, out, maxo, ng, T);
    uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8];
    uint64_t b0 = beta4(Q5, Q7, k27);
    int n = 0;
    int a = __builtin_ctz(D); uint32_t D2 = D & (D - 1);
    int b = __builtin_ctz(D2); uint32_t D3 = D2 & (D2 - 1);
    int c = __builtin_ctz(D3); uint32_t Dhi = D3 & (D3 - 1);
    int nh = wt - 3; int pos[32];
    { uint32_t x = Dhi; int k = 0; while (x) { pos[k++] = __builtin_ctz(x); x &= x - 1; } }
    const uint32_t L = (uint32_t)lam4i;
    uint32_t u00 = (uint32_t)mul(mdn(-(int64_t)mdn((int64_t)b0 + (int64_t)fo(Q6))), lam4i);
    uint32_t Ahi = rotc(u00 + 1u, 12);
    uint32_t Ra = rotc(L, (a + 12) & 31), Rb = rotc(L, (b + 12) & 31), Rc = rotc(L, (c + 12) & 31);
    uint32_t da = ((Q6 >> a) & 1) ? Ra : msub(0, Ra);
    uint32_t db = ((Q6 >> b) & 1) ? Rb : msub(0, Rb);
    uint32_t dc = ((Q6 >> c) & 1) ? Rc : msub(0, Rc);
    uint32_t dab = madd(da, db);
    const v128_t dv0 = v_set4(dab, db, da, 0);
    const v128_t dv1 = v_set4(madd(dab, dc), madd(db, dc), madd(da, dc), dc);
    const v128_t Gc0 = v_set4((1u << a) | (1u << b), 1u << b, 1u << a, 0);
    const v128_t Gc1 = v_or(Gc0, v_set1(1u << c));
    const v128_t k27v = v_set1(k27), Q7v = v_set1(Q7), Dv = v_set1(D);
#if USE_SSE
    const v128_t biasv = v_set1(0x80000000u);
#endif
    blkv_t V; blkv_init(&V, Q5, Q6, Q7, D, k27);
    uint32_t Rp[32], RpN[32];
    for (int j = 0; j < nh; j++) { Rp[j] = rotc(L, (pos[j] + 12) & 31); RpN[j] = msub(0, Rp[j]); }
    uint32_t Ghi = 0, cnt = 0, lim = 1u << nh;
    for (;;) {
        v128_t Ab = v_set1(Ahi), Gb = v_set1(Ghi);
        v128_t Av0 = v_madd_modM_unnorm(Ab, dv0), Av1 = v_madd_modM_unnorm(Ab, dv1);
        v128_t Gv0 = v_or(Gb, Gc0), Gv1 = v_or(Gb, Gc1);
        v128_t Akv0 = v_add(Av0, k27v), Akv1 = v_add(Av1, k27v);
#if USE_NEON || USE_SCALAR
        v128_t Acmp0 = Av0, Acmp1 = Av1;
#else
        v128_t Acmp0 = v_xor(Av0, biasv), Acmp1 = v_xor(Av1, biasv);
#endif
#define Q8S(Ac_, Ak_, Gx_, w_) ({ v128_t y1_ = BLK_Y1(Ac_, Ak_, T, w_); v128_t z_ = V_ROTL(y1_, 7); v_cmpeq(v_and(v_add(z_, Q7v), Dv), (Gx_)); })
        int w = 0;
        for (; w + 4 <= KR; w += 4) {
            v128_t m0 = v_or(Q8S(Acmp0, Akv0, Gv0, w),     Q8S(Acmp1, Akv1, Gv1, w));
            v128_t m1 = v_or(Q8S(Acmp0, Akv0, Gv0, w + 1), Q8S(Acmp1, Akv1, Gv1, w + 1));
            v128_t m2 = v_or(Q8S(Acmp0, Akv0, Gv0, w + 2), Q8S(Acmp1, Akv1, Gv1, w + 2));
            v128_t m3 = v_or(Q8S(Acmp0, Akv0, Gv0, w + 3), Q8S(Acmp1, Akv1, Gv1, w + 3));
            if (__builtin_expect(v_any(v_or(v_or(m0, m1), v_or(m2, m3))), 0)) {
                v128_t mv[4] = {m0, m1, m2, m3};
                for (int k = 0; k < 4; k++) if (v_any(mv[k])) {
                    int m;
                    if ((m = v_mask(Q8S(Acmp0, Akv0, Gv0, w + k)))) n = blk_voll(m, BLK_Y1(Acmp0, Akv0, T, w + k), Gv0, &V, out, n, maxo);
                    if ((m = v_mask(Q8S(Acmp1, Akv1, Gv1, w + k)))) n = blk_voll(m, BLK_Y1(Acmp1, Akv1, T, w + k), Gv1, &V, out, n, maxo);
                }
            }
        }
        for (; w < KR && w < KMAX; w++) {
            int m;
            if ((m = v_mask(Q8S(Acmp0, Akv0, Gv0, w)))) n = blk_voll(m, BLK_Y1(Acmp0, Akv0, T, w), Gv0, &V, out, n, maxo);
            if ((m = v_mask(Q8S(Acmp1, Akv1, Gv1, w)))) n = blk_voll(m, BLK_Y1(Acmp1, Akv1, T, w), Gv1, &V, out, n, maxo);
        }
#undef Q8S
        if (++cnt == lim) break;
        int j = __builtin_ctz(cnt), p = pos[j];
        Ahi = madd(Ahi, (((Q6 ^ Ghi) >> p) & 1) ? Rp[j] : RpN[j]);
        Ghi ^= 1u << p;
    }
    *ng += 1l << wt;
    return n < maxo ? n : maxo;
}

/* ---------------- Division-free bucketed 3-block (C22) ---------------- */
/* Note: Since Q15 = 0xFFFFFFF0 | q15_lo ALWAYS has bit 31 = 1 (in fact top 28 bits = 1!),
 * C22 has almost the exact same tiny ~63-noise distribution as Q15 = ~0! */
static uint64_t lam3 = 0x06f7fc00ull, lam3g = 5, lam3r;
static void init_lam3(void) {
    uint64_t Ng = NN / lam3g; int64_t xi, yi;
    eg((int64_t)((lam3 / lam3g) % Ng), (int64_t)Ng, &xi, &yi);
    lam3r = (uint64_t)(((xi % (int64_t)Ng) + (int64_t)Ng) % (int64_t)Ng);
}

#define K3MAX 128
typedef struct { uint32_t off[K3MAX]; uint16_t beg[6]; } w3_bkt_t;
static w3_bkt_t W3BK[16]; /* Q15[31] == 1 always => 4 class bits (Q9, A1, Q24, Q18) = 16 classes! */
static int K3N = 0;

static inline uint32_t a1_of(const uint32_t *Q) {
    return 0x0244b8a1u - Q[IDX(6)] + Q[IDX(17)] - FF(Q[IDX(9)], Q[IDX(8)], Q[IDX(7)]);
}
static inline int dklasse(const uint32_t *Q) {
    return (int)((Q[IDX(9)] >> 31) | ((a1_of(Q) >> 31) << 1) | ((Q[IDX(24)] >> 31) << 2) | ((Q[IDX(18)] >> 31) << 3));
}
static inline uint64_t b3_of(const uint32_t *Q) {
    uint64_t A1 = mdn((int64_t)a1_of(Q));
    uint64_t c21 = mdn((int64_t)mul(pwr(9), A1) - (int64_t)mul(pwr(24), fo(Q[IDX(9)])) - 1);
    uint64_t t = mdn((int64_t)0x7112219eu - (int64_t)Q[IDX(18)] - (int64_t)mul(pwr(10), fo(Q[IDX(15)]))
                     + (int64_t)mul(pwr(27), 0xe3423bb6u)
                     - (int64_t)mul(mdn((int64_t)pwr(27) + (int64_t)pwr(18)), fo(Q[IDX(24)])) - (int64_t)pwr(10));
    return mdn((int64_t)t - (int64_t)mul(mdn((int64_t)1 + (int64_t)pwr(18) + (int64_t)pwr(27)), c21));
}
static void w3_bkt_fill(w3_bkt_t *B, const uint32_t *Wt, int Kt) {
    const uint64_t Ng = NN / 5;
    uint32_t tmp[5][K3MAX]; int cnt[5] = {0, 0, 0, 0, 0};
    for (int w = 0; w < Kt; w++) {
        uint64_t wt = Wt[w], rw = wt % 5, qw = wt / 5;
        uint64_t dec = (qw + (rw > 0 ? 1ull : 0ull)) % Ng;
        uint64_t mulv = dec ? (Ng - dec) : 0ull;
        tmp[rw][cnt[rw]++] = (uint32_t)((mulv * lam3r) % Ng);
    }
    int pos = 0;
    for (int r = 0; r < 5; r++) {
        B->beg[r] = (uint16_t)pos;
        for (int i = 0; i < cnt[r]; i++) B->off[pos++] = tmp[r][i];
    }
    B->beg[5] = (uint16_t)pos;
}
static void build_w3_all(int K3, uint64_t seed) {
    const int ncl = 16, HS = 1 << 12;
    uint64_t *hv = malloc(8 * (size_t)ncl * (size_t)HS);
    int *hc = calloc((size_t)ncl * (size_t)HS, sizeof(int));
    long *cnt = calloc((size_t)ncl, sizeof(long));
    uint32_t Q[44]; q_init(Q);
    uint64_t t = mix64(seed ^ 0x3E3E0000ull);
    const long nper = 12000;
    for (;;) {
        for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(t = mix64(t));
        Q[IDX(15)] = 0xFFFFFFFFu; /* exact Q15 = ~0! */
        Q[IDX(17)] = (uint32_t)(t = mix64(t));
        Q[IDX(18)] = (uint32_t)(t = mix64(t)); Q[IDX(24)] = (uint32_t)(t = mix64(t));
        for (int j = 0; j < 16; j++) {
            uint32_t x = (uint32_t)(t = mix64(t));
            Q[IDX(10)] = x; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q);
            uint32_t c = f_C22(Q), s18 = Q[IDX(18)]; Q[IDX(18)] = s18 + c;
            int cl = dklasse(Q);
            uint64_t nu = mdn(0 - (int64_t)mul(lam3, x) - (int64_t)b3_of(Q));
            Q[IDX(18)] = s18;
            if (cnt[cl] >= nper) continue;
            uint64_t *v = hv + (size_t)cl * (size_t)HS;
            int *h = hc + (size_t)cl * (size_t)HS;
            uint32_t hh = (uint32_t)(mix64(nu) & (uint64_t)(HS - 1));
            while (h[hh] && v[hh] != nu) hh = (hh + 1) & (HS - 1);
            v[hh] = nu; h[hh]++; cnt[cl]++;
        }
        int done = 1;
        for (int cl = 0; cl < ncl; cl++) if (cnt[cl] < nper) { done = 0; break; }
        if (done) break;
    }
    double avg_cov = 0.0;
    for (int cl = 0; cl < ncl; cl++) {
        int *h = hc + (size_t)cl * (size_t)HS;
        uint64_t *v = hv + (size_t)cl * (size_t)HS;
        uint32_t wt[K3MAX]; long cov = 0; int uk = 0;
        for (int w = 0; w < K3; w++) {
            int bi = 0; for (int k = 1; k < HS; k++) if (h[k] > h[bi]) bi = k;
            if (h[bi] <= 0) break;
            wt[uk++] = (uint32_t)v[bi]; cov += h[bi]; h[bi] = -1;
        }
        w3_bkt_fill(&W3BK[cl], wt, uk);
        avg_cov += 100.0 * (double)cov / (double)nper;
    }
    K3N = K3;
    printf("# 3-block (C22, Q15=~0) 16 classes K3=%d avg coverage=%.2f%%\n", K3, avg_cov / ncl);
    free(hv); free(hc); free(cnt);
}

static inline uint32_t mod_Ng(uint64_t x) {
    uint64_t y = (x & 0xFFFFFFFFull) + (x >> 32);
    y = (y & 0xFFFFFFFFull) + (y >> 32);
    uint32_t r = (uint32_t)y;
    const uint32_t Ng = 0x33333333u;
    if (r >= 4u * Ng) r -= 4u * Ng;
    else if (r >= 3u * Ng) r -= 3u * Ng;
    else if (r >= 2u * Ng) r -= 2u * Ng;
    else if (r >= Ng) r -= Ng;
    return r;
}

static int triple_simd(uint32_t *Q, uint32_t *sol, int maxs, long *ncand) {
    uint32_t b3 = (uint32_t)b3_of(Q);
    int ns = 0;
    const uint32_t Ng = 0x33333333u;
    const w3_bkt_t *B = &W3BK[dklasse(Q)];
    uint32_t qb = (uint32_t)(((uint64_t)b3 * 0xCCCCCCCDull) >> 34);
    uint32_t rb = b3 - qb * 5u;
    uint32_t rw = rb ? 5u - rb : 0u;
    uint32_t x_base = mod_Ng((uint64_t)(qb ? (Ng - qb) : 0u) * lam3r);
    uint16_t i0 = B->beg[rw], i1 = B->beg[rw + 1];
    uint32_t cand[5 * K3MAX + 4] __attribute__((aligned(16)));
    int nc = 0;
    const uint32_t Ng2 = 2u * Ng, Ng3 = 3u * Ng, Ng4 = 4u * Ng;
    for (uint16_t i = i0; i < i1; i++) {
        uint32_t x0 = x_base + B->off[i];
        if (x0 >= Ng) x0 -= Ng;
        cand[nc] = x0; cand[nc + 1] = x0 + Ng; cand[nc + 2] = x0 + Ng2;
        cand[nc + 3] = x0 + Ng3; cand[nc + 4] = x0 + Ng4;
        nc += 5;
    }
    *ncand += nc;
    if (nc == 0) return 0;
    const v128_t A1v = v_set1(a1_of(Q)), Q9v = v_set1(Q[IDX(9)]),
                 C14v = v_set1(0xe3423bb6u - Q[IDX(24)] - rl32(Q[IDX(24)], 23)),
                 K22v = v_set1(0x7112219eu - Q[IDX(18)]), Q15v = v_set1(Q[IDX(15)]),
                 one = v_set1(1u), zero = v_zero();
    int nv = (nc + 3) & ~3;
    for (int k = nc; k < nv; k++) cand[k] = cand[0];
    for (int k = 0; k < nv; k += 4) {
        v128_t x = v_load(cand + k);
        v128_t q21 = v_sub(V_ROTL(v_add(A1v, V_ROTL(v_sub(x, Q9v), 15)), 9), one);
        v128_t q14 = v_sub(V_ROTL(v_sub(v_add(C14v, x), q21), 17), one);
        v128_t c22 = v_sub(v_sub(v_sub(K22v, q21), V_ROTL(v_sub(Q15v, q14), 10)), V_ROTL(q21, 18));
        v128_t eq = v_cmpeq(c22, zero);
        if (__builtin_expect(v_any(eq), 0)) {
            int m = v_mask(eq);
            for (int l = 0; l < 4; l++) if ((m >> l) & 1) {
                if (k + l >= nc) continue;
                uint32_t xs = cand[k + l];
                int dup = 0; for (int q = 0; q < ns; q++) if (sol[q] == xs) dup = 1;
                if (!dup && ns < maxs) sol[ns++] = xs;
            }
        }
    }
    return ns;
}

/* ---------------- Message verification ---------------- */
static void msg_from_q(const uint32_t *Q, uint32_t *M) {
    for (int gi = 0; gi < 16; gi++)
        M[gi] = rr(Q[IDX(gi)] - Q[IDX(gi - 1)], SH[gi])
              - Q[IDX(gi - 4)] - FF(Q[IDX(gi - 1)], Q[IDX(gi - 2)], Q[IDX(gi - 3)]) - KT[gi];
}
static int gegenprobe(const uint32_t *Q) {
    uint32_t M[16], Qm[44];
    msg_from_q(Q, M);
    md5_q_cv(M, 33, CV1, Qm);
    for (int r = 0; r < 33; r++) if (Qm[IDX(r)] != Q[IDX(r)]) return r;
    return -1;
}
static uint32_t check_c16_32_mask(const uint32_t *Q) {
    uint32_t W[33], bad = 0;
    for (int t = 0; t < 33; t++) {
        uint32_t f = t < 16 ? FF(Q[IDX(t - 1)], Q[IDX(t - 2)], Q[IDX(t - 3)])
                   : t < 32 ? GG(Q[IDX(t - 1)], Q[IDX(t - 2)], Q[IDX(t - 3)])
                            : HH(Q[IDX(t - 1)], Q[IDX(t - 2)], Q[IDX(t - 3)]);
        W[t] = rr(Q[IDX(t)] - Q[IDX(t - 1)], SH[t]) - Q[IDX(t - 4)] - f - KT[t];
    }
    for (int t = 16; t < 33; t++) if (W[t] != W[partner(t)]) bad |= 1u << (t - 16);
    return bad;
}

/* ============================================================================
 * TWO-STAGE EXACT BIT-DP
 * ============================================================================ */
static uint8_t REV_Q6[216][256];
static int8_t  NXT0_Q6[216][8];
static int8_t  NXT1_Q6[216][8];
static int8_t  D_NST[16][4][3];
static uint8_t D_RBIT[16][4][3];

static inline int q6_ctx_idx(int q5_b, int c6_b, int q15_b, int q6_m, int q17_m, int rmode) {
    return ((((rmode * 3 + q17_m) * 3 + q6_m) << 3) | (q15_b << 2) | (c6_b << 1) | q5_b);
}
static void init_luts(void) {
    for (int rmode = 0; rmode < 3; rmode++)
        for (int q17_m = 0; q17_m < 3; q17_m++)
            for (int q6_m = 0; q6_m < 3; q6_m++)
                for (int b3 = 0; b3 < 8; b3++) {
                    int q5_b = b3 & 1, c6_b = (b3 >> 1) & 1, q15_b = (b3 >> 2) & 1;
                    int ctx = q6_ctx_idx(q5_b, c6_b, q15_b, q6_m, q17_m, rmode);
                    for (int s = 0; s < 8; s++) {
                        NXT0_Q6[ctx][s] = -1; NXT1_Q6[ctx][s] = -1;
                        int ca = s & 1, cb = (rmode == 2) ? 0 : ((s >> 1) & 1), cq = (rmode == 1) ? 0 : ((s >> 2) & 1);
                        for (int q6_b = 0; q6_b <= 1; q6_b++) {
                            if (q6_m && q6_b != (q6_m - 1)) continue;
                            int a_b = q6_b ^ q5_b ^ ca, ca_n = (a_b + q5_b + ca) >> 1;
                            int b_b = a_b ^ c6_b ^ cb, cb_n = (b_b + c6_b + cb) >> 1;
                            int sq = q15_b + b_b + cq, q17_b = sq & 1, cq_n = sq >> 1;
                            if (q17_m && q17_b != (q17_m - 1)) continue;
                            int ns = ca_n | (cb_n << 1) | (cq_n << 2);
                            if (q6_b == 0) NXT0_Q6[ctx][s] = (int8_t)ns; else NXT1_Q6[ctx][s] = (int8_t)ns;
                        }
                    }
                    for (int na = 0; na < 256; na++) {
                        uint8_t m = 0;
                        for (int s = 0; s < 8; s++) {
                            int a = NXT0_Q6[ctx][s], b = NXT1_Q6[ctx][s];
                            if ((a >= 0 && ((na >> a) & 1)) || (b >= 0 && ((na >> b) & 1))) m |= (uint8_t)(1u << s);
                        }
                        REV_Q6[ctx][na] = m;
                    }
                }
    static const int E[3] = {0, 1, -1};
    for (int ctx = 0; ctx < 16; ctx++) {
        int c7_j = ctx & 1, con = (ctx >> 1) & 1, req = (ctx >> 2) & 1, j10 = (ctx >> 3) & 1;
        for (int st = 0; st < 4; st++) {
            int b = j10 ? 0 : (st & 1), c = st >> 1;
            for (int ei = 0; ei < 3; ei++) {
                int s1 = E[ei] - b, v = s1 & 1, bn = (s1 < 0) ? 1 : 0;
                int s2 = v - c7_j - c, rb = s2 & 1;
                if (con && rb != req) { D_NST[ctx][st][ei] = -1; D_RBIT[ctx][st][ei] = 0; }
                else { D_NST[ctx][st][ei] = (int8_t)(bn | ((s2 < 0 ? 1 : 0) << 1)); D_RBIT[ctx][st][ei] = (uint8_t)rb; }
            }
        }
    }
}

typedef struct {
    long leaves, kept_leaves, deltas, q2_calls, acc, guesses, blk, tcand, tri, hit, bad, c16_32_bad, chk, low16z;
} stat_t;
static void stat_add(stat_t *a, const stat_t *b) {
    a->leaves += b->leaves; a->kept_leaves += b->kept_leaves; a->deltas += b->deltas;
    a->q2_calls += b->q2_calls; a->acc += b->acc; a->guesses += b->guesses;
    a->blk += b->blk; a->tcand += b->tcand; a->tri += b->tri;
    a->hit += b->hit; a->bad += b->bad; a->c16_32_bad += b->c16_32_bad; a->chk += b->chk;
    a->low16z += b->low16z;
}

typedef struct {
    int tid, nth, W0, KR, k_min;
    uint32_t *Q;
    stat_t *st;
    pthread_mutex_t *win_mtx;
    uint32_t *global_win_m2;
    int *global_found;
    int *done_threads;
} ctx_t;

static void fall(ctx_t *C, uint32_t q17, uint32_t Q6, uint32_t Q7) {
    uint32_t *Q = C->Q; stat_t *st = C->st;
    st->acc++;
    Q[IDX(17)] = q17; Q[IDX(6)] = Q6; Q[IDX(7)] = Q7;

    const tab_t *T = &TAB0;
    if (KLB) {
        uint32_t k27 = 2u - KT[27] + Q[IDX(4)] + FF(Q7, Q6, Q[IDX(5)]) + KT[8];
        T = &TABK[klasse(k27, Q7, Q[IDX(5)])];
    }

    wurzel_t roots[64];
    int nr = block_simd8_t(Q[IDX(4)], Q[IDX(5)], Q6, Q7, C->KR, roots, 64, &st->guesses, T);
    for (int ri = 0; ri < nr; ri++) {
        st->blk++;
        Q[IDX(27)] = roots[ri].u; Q[IDX(8)] = roots[ri].q8;
        Q[IDX(9)] = roots[ri].q9; Q[IDX(24)] = roots[ri].q24;

        uint32_t sol[64];
        int ns = triple_simd(Q, sol, 64, &st->tcand);
        for (int si = 0; si < ns; si++) {
            Q[IDX(10)] = sol[si];
            Q[IDX(21)] = f_Q21(Q);
            Q[IDX(14)] = f_Q14(Q);
            st->tri++;

            uint32_t c18 = f_C18(Q);
            if ((c18 & 0xFFFFu) == 0) st->low16z++;
            if (__builtin_expect(st->chk < 4, 0)) {
                int fd = gegenprobe(Q);
                if ((c18 == 0 && fd != -1) || (c18 != 0 && fd != 18)) st->bad++;
                uint32_t mask = check_c16_32_mask(Q);
                if ((mask & ~(1u << 2)) != 0) st->c16_32_bad++;
                st->chk++;
            }
            if (__builtin_expect(c18 == 0, 0)) {
                uint32_t M2[16], out[4];
                msg_from_q(Q, M2);
                md5_compress_33(M2, CV1, out);
                if (memcmp(out, TARGET, sizeof out) == 0 && gegenprobe(Q) == -1) {
                    st->hit++;
                    pthread_mutex_lock(C->win_mtx);
                    if (!*C->global_found) {
                        *C->global_found = 1;
                        memcpy(C->global_win_m2, M2, sizeof M2);
                        __atomic_store_n(&STOP, 1, __ATOMIC_RELEASE);
                    }
                    pthread_mutex_unlock(C->win_mtx);
                    return;
                } else {
                    st->bad++;
                }
            }
        }
    }
}

static void run_stage2(ctx_t *C, uint32_t Q4, uint32_t Q5, uint32_t Q15, uint32_t C6, uint32_t C7,
                       const uint8_t base_ctx[32], uint32_t q6_mask, uint32_t q6_val) {
    C->st->q2_calls++;
    uint8_t ctx[32];
    for (int j = 0; j < 32; j++) {
        int q6_m = ((q6_mask >> j) & 1u) ? (1 + (int)((q6_val >> j) & 1u)) : 0;
        ctx[j] = (uint8_t)(base_ctx[j] + (q6_m << 3));
    }
    uint8_t alive[33];
    for (int cb0 = 0; cb0 <= 1; cb0++) {
        for (int cq0 = 0; cq0 <= 1; cq0++) {
            int g0 = (cb0 << 1) | (cq0 << 2);
            uint8_t a = (uint8_t)((1u << g0) | (1u << (g0 | 1)));
            alive[32] = a;
            for (int j = 31; j >= 0; j--) { a = REV_Q6[ctx[j]][a]; alive[j] = a; if (!a) break; }
            if (!(alive[0] & (1u << g0))) continue;
            struct { uint8_t j, s; uint32_t q6; } stk[64]; int sp = 0;
            stk[sp].j = 0; stk[sp].s = (uint8_t)g0; stk[sp].q6 = 0; sp++;
            while (sp > 0) {
                --sp;
                int j = stk[sp].j, s = stk[sp].s; uint32_t q6 = stk[sp].q6;
                if (j == 32) {
                    uint32_t q17 = Q15 + rl32(rr(q6 - Q5, 17) - C6, 9);
                    uint32_t q7  = q6 + rl32(C7 + FF(q6, Q5, Q4), 22);
                    fall(C, q17, q6, q7);
                    if (__builtin_expect(__atomic_load_n(&STOP, __ATOMIC_RELAXED), 0)) return;
                    continue;
                }
                uint8_t na = alive[j + 1]; int c = ctx[j];
                int n0 = NXT0_Q6[c][s], n1 = NXT1_Q6[c][s];
                if (n0 >= 0 && ((na >> n0) & 1u)) { stk[sp].j = (uint8_t)(j + 1); stk[sp].s = (uint8_t)n0; stk[sp].q6 = q6; sp++; }
                if (n1 >= 0 && ((na >> n1) & 1u)) { stk[sp].j = (uint8_t)(j + 1); stk[sp].s = (uint8_t)n1; stk[sp].q6 = q6 | (1u << j); sp++; }
            }
        }
    }
}

static void run_leaf_bitdp(ctx_t *C, uint32_t Q4, uint32_t Q5, uint32_t Q15, uint32_t C6, uint32_t C7,
                           uint32_t q17_mask, uint32_t q17_val) {
    C->st->leaves++;
    uint32_t M45 = Q5 ^ Q4, free_mask = ~M45;
    if (__builtin_popcount(free_mask) < C->k_min) return;
    C->st->kept_leaves++;

    const int W0 = C->W0;
    uint8_t dctx[32];
    for (int j = 0; j < 32; j++)
        dctx[j] = (uint8_t)(((C7 >> j) & 1u) | (((free_mask >> j) & 1u) << 1)
                            | (((Q4 >> j) & 1u) << 2) | ((j == 10 ? 1u : 0u) << 3));

    int base_built = 0;
    uint8_t base_ctx[32];
    uint8_t min_w[33][4];
    for (int b0 = 0; b0 <= 1; b0++) {
        min_w[32][0] = min_w[32][1] = min_w[32][2] = min_w[32][3] = 99;
        min_w[32][b0] = 0; min_w[32][b0 | 2] = 0;
        for (int j = 31; j >= 0; j--) {
            int c = dctx[j]; const uint8_t *nxt = min_w[j + 1]; uint8_t *cur = min_w[j];
            for (int st = 0; st < 4; st++) {
                uint8_t best = 99;
                int8_t n0 = D_NST[c][st][0]; if (n0 >= 0 && nxt[n0] < best) best = nxt[n0];
                int8_t n1 = D_NST[c][st][1]; if (n1 >= 0 && (uint8_t)(nxt[n1] + 1) < best) best = (uint8_t)(nxt[n1] + 1);
                int8_t n2 = D_NST[c][st][2]; if (n2 >= 0 && (uint8_t)(nxt[n2] + 1) < best) best = (uint8_t)(nxt[n2] + 1);
                cur[st] = best;
            }
        }
        if (min_w[0][b0] > W0) continue;

        if (!base_built) {
            const uint32_t C6_r = rl32(C6, 17), Q15_r = rl32(Q15, 8);
            const uint32_t M17_r = rl32(q17_mask, 8), V17_r = rl32(q17_val, 8);
            for (int j = 0; j < 32; j++) {
                int q17_m = ((M17_r >> j) & 1u) ? (1 + (int)((V17_r >> j) & 1u)) : 0;
                int rm = (j == 8) ? 1 : ((j == 17) ? 2 : 0);
                base_ctx[j] = (uint8_t)q6_ctx_idx((int)((Q5 >> j) & 1u), (int)((C6_r >> j) & 1u),
                                                  (int)((Q15_r >> j) & 1u), 0, q17_m, rm);
            }
            base_built = 1;
        }

        typedef struct { uint8_t j, st, used; uint32_t r_val, d_mask, d_q6val; } dstk_t;
        dstk_t stk[512]; int sp = 0;
        stk[sp++] = (dstk_t){0, (uint8_t)b0, 0, 0, 0, 0};
        while (sp > 0) {
            dstk_t cur = stk[--sp];
            if (cur.j == 32) {
                uint32_t q6_m45 = (cur.r_val ^ Q4) & M45;
                if (((q6_m45 ^ cur.d_q6val) & (M45 & cur.d_mask)) == 0) {
                    C->st->deltas++;
                    run_stage2(C, Q4, Q5, Q15, C6, C7, base_ctx, M45 | cur.d_mask, q6_m45 | cur.d_q6val);
                    if (__builtin_expect(__atomic_load_n(&STOP, __ATOMIC_RELAXED), 0)) return;
                }
                continue;
            }
            int c = dctx[cur.j], p = (cur.j + 22) & 31;
            const uint8_t *nxt = min_w[cur.j + 1];
            for (int ei = 0; ei < 3; ei++) {
                int nu = cur.used + (ei != 0);
                if (nu > W0) continue;
                int8_t nst = D_NST[c][cur.st][ei];
                if (nst < 0 || nu + nxt[nst] > W0) continue;
                stk[sp++] = (dstk_t){(uint8_t)(cur.j + 1), (uint8_t)nst, (uint8_t)nu,
                    cur.r_val | ((uint32_t)D_RBIT[c][cur.st][ei] << cur.j),
                    cur.d_mask | (ei ? (1u << p) : 0u),
                    cur.d_q6val | ((ei == 2) ? (1u << p) : 0u)};
            }
        }
    }
}

/* Exact without-replacement Gosper work queue over inv_mask of weight z in [z_min..z_max]
 * inside the nbits (31 or 32) one-bits of X = C_Q15_K + 1, with Q15 = Q16 = 0xFFFFFFFF exact!
 *   q18      = X ^ inv_mask
 *   m_neut   = q18            (exact neutral bits of Q17: X=1, Q15=1, Q18=1)
 *   q17_mask = ~q18           (= (~X) | inv_mask)
 *   q17_val  = inv_mask       (Q17=0 at ~X, Q17=1 at inv_mask)
 */
static pthread_mutex_t g_wq_mtx = PTHREAD_MUTEX_INITIALIZER;
static uint64_t g_comb_cur, g_comb_lim;
static int g_z_cur, g_z_max, g_nbits, g_bad_bit;
static uint32_t g_X_val, g_lo_mask;

static inline uint64_t next_comb_n(uint64_t x, uint64_t lim) {
    uint64_t u = x & (0ull - x);
    uint64_t v = x + u;
    if (v >= lim) return 0;
    return v + (((v ^ x) / u) >> 2);
}

static int get_batch(uint32_t *out_inv, int cap) {
    pthread_mutex_lock(&g_wq_mtx);
    int n = 0;
    while (n < cap && g_z_cur <= g_z_max) {
        if (g_z_cur == 0) {
            out_inv[n++] = 0u;
            g_z_cur++;
            g_comb_cur = 0;
            continue;
        }
        if (g_comb_cur == 0) g_comb_cur = (1ull << g_z_cur) - 1ull;
        while (n < cap && g_comb_cur != 0) {
            uint32_t c = (uint32_t)g_comb_cur;
            uint32_t inv_m = (g_nbits == 32) ? c : ((c & g_lo_mask) | ((c & ~g_lo_mask) << 1));
            out_inv[n++] = inv_m;
            g_comb_cur = next_comb_n(g_comb_cur, g_comb_lim);
        }
        if (g_comb_cur == 0) g_z_cur++;
    }
    pthread_mutex_unlock(&g_wq_mtx);
    return n;
}

static void *m2_worker(void *arg) {
    ctx_t *C = (ctx_t *)arg;
    uint32_t Q[44];
    q_init(Q);
    C->Q = Q;

    const uint32_t X = g_X_val;
    const uint32_t w16_c = 2u - KT[16] + CVW[1] + KT[1];
    const uint32_t w26_c3 = W26_c + CVW[3] + KT[3];
    const uint32_t w23_c4 = W23_c + KT[4];
    const uint32_t w32_c5 = W32_c + KT[5];
    const uint32_t c6_base = 2u - KT[17] + KT[6];

    uint32_t batch[256];
    while (!__atomic_load_n(&STOP, __ATOMIC_RELAXED)) {
        int nb = get_batch(batch, 256);
        if (nb == 0) break;
        for (int bi = 0; bi < nb; bi++) {
            uint32_t inv_m = batch[bi];
            uint32_t q18 = X ^ inv_m;
            /* Q15 = 0xFFFFFFFF => GG(q18, Q17, 0xFFFFFFFF) = q18; -Q15 = +1 */
            uint32_t w19 = rr(~q18, 20) + 1u - q18;
            uint32_t Q0 = CVW[3] + rl32(w19 + C_Q0_base, 7);
            uint32_t Q1 = Q0 + rl32(w16_c + FF(Q0, CVW[3], CVW[2]), 12);
            uint32_t Q2 = Q1 + rl32(C_Q2_K + FF(Q1, Q0, CVW[3]), 17);
            uint32_t Q3 = Q2 + rl32(w26_c3 + FF(Q2, Q1, Q0), 22);
            uint32_t Q4 = Q3 + rl32(w23_c4 + Q0 + FF(Q3, Q2, Q1), 7);
            uint32_t Q5 = Q4 + rl32(w32_c5 + Q1 + FF(Q4, Q3, Q2), 12);

            Q[IDX(0)] = Q0; Q[IDX(1)] = Q1; Q[IDX(2)] = Q2; Q[IDX(3)] = Q3; Q[IDX(4)] = Q4; Q[IDX(5)] = Q5;
            Q[IDX(18)] = q18;

            uint32_t C6 = c6_base + Q2 + FF(Q5, Q4, Q3);
            uint32_t C7 = C_Q7_K + Q3;
            run_leaf_bitdp(C, Q4, Q5, 0xFFFFFFFFu, C6, C7, ~q18, inv_m);
            if (__builtin_expect(__atomic_load_n(&STOP, __ATOMIC_RELAXED), 0)) break;
        }
    }
    __atomic_fetch_add(C->done_threads, 1, __ATOMIC_RELEASE);
    return NULL;
}

int main(int argc, char **argv) {
    const char *target_hex = "9b2a7d1e4c83f056a1e47b29c8305d4f";
    int nth = 8, W0 = 3, KR = 8, K3 = 28, k_min = 16, z_min = 0, z_max = 7;
    double max_sec = 0.0;
    uint64_t seed = 20261218ull;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--target") && i + 1 < argc) target_hex = argv[++i];
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nth = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--W0") && i + 1 < argc) W0 = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--KR") && i + 1 < argc) KR = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--K3") && i + 1 < argc) K3 = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--kmin") && i + 1 < argc) k_min = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--zmin") && i + 1 < argc) z_min = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--zmax") && i + 1 < argc) z_max = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--klb") && i + 1 < argc) KLB = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i + 1 < argc) seed = strtoull(argv[++i], NULL, 0);
        else if (!strcmp(argv[i], "--bench") && i + 1 < argc) max_sec = atof(argv[++i]);
    }
    if (!parse_hex_words(target_hex, TARGET, 4)) { fprintf(stderr, "Bad --target\n"); return 1; }
    if (nth > 16) nth = 16;

    double t_start = now_sec();
    init_luts();
    lam4 = mdn((int64_t)pwr(8) - (int64_t)pwr(14) - (int64_t)pwr(20) - (int64_t)pwr(22));
    { int64_t x, y; eg((int64_t)lam4, (int64_t)NN, &x, &y); lam4i = x >= 0 ? fo((uint64_t)x) : NN - fo((uint64_t)(-x)); }
    init_lam3();

    uint32_t M1[16], win_m2[16];
    memset(M1, 0, sizeof M1); memset(win_m2, 0, sizeof win_m2);
    int global_found = 0;
    stat_t grand; memset(&grand, 0, sizeof grand);
    int cv_round = 0;
    int w3_built = 0;
    double tot_m1_s = 0.0, tot_m2_s = 0.0;

    while (!global_found) {
        if (max_sec > 0.0 && (now_sec() - t_start) >= max_sec) break;
        cv_round++;
        uint64_t m1_evals = 0; double m1_s = 0.0;
        if (find_m1_n33(TARGET, seed + (uint64_t)cv_round * 0x9E3779B97F4A7C15ull, nth, M1, CV1, &m1_evals, &m1_s) != 0) {
            fprintf(stderr, "M1 search failed\n"); return 1;
        }
        tot_m1_s += m1_s;
        update_m2_consts();
        g_X_val = C_Q15_K + 1u;
        uint32_t nx = ~g_X_val;
        g_nbits = __builtin_popcount(g_X_val);
        g_bad_bit = nx ? __builtin_ctz(nx) : 32;
        g_lo_mask = (g_bad_bit == 0) ? 0u : ((g_bad_bit >= 32) ? 0xFFFFFFFFu : ((1u << g_bad_bit) - 1u));
        g_comb_lim = 1ull << g_nbits;
        if (cv_round == 1) {
            printf("# [CV#%d] M1 found in %.3fs (%.1fM evals, %.1fM/s): C_Q15_K=0x%08x X=0x%08x (popc=%d, Q15=~0)\n",
                   cv_round, m1_s, 1e-6 * m1_evals, 1e-6 * m1_evals / (m1_s > 1e-6 ? m1_s : 1e-6),
                   C_Q15_K, g_X_val, g_nbits);
        }
        if (KLB) build_tabk(KR, 150, seed + (uint64_t)cv_round, nth);
        else build_w4(KR);
        if (!w3_built) { build_w3_all(K3, seed); w3_built = 1; }

        /* Setup exact without-replacement work queue for this CV1 */
        g_z_cur = z_min;
        g_z_max = z_max;
        g_comb_cur = 0;
        __atomic_store_n(&STOP, 0, __ATOMIC_RELEASE);

        pthread_t th[16];
        ctx_t ctxs[16];
        stat_t sts[16]; memset(sts, 0, sizeof sts);
        pthread_mutex_t win_mtx = PTHREAD_MUTEX_INITIALIZER;
        int done_threads = 0;

        double t_m2 = now_sec();
        for (int i = 0; i < nth; i++) {
            ctxs[i] = (ctx_t){ i, nth, W0, KR, k_min, NULL, &sts[i], &win_mtx, win_m2, &global_found, &done_threads };
            pthread_create(&th[i], NULL, m2_worker, &ctxs[i]);
        }

        /* Monitor progress or bench timeout while workers exhaust this CV1 */
        if (max_sec > 0.0) {
            while (!__atomic_load_n(&STOP, __ATOMIC_ACQUIRE) &&
                   __atomic_load_n(&done_threads, __ATOMIC_ACQUIRE) < nth) {
                sleep_ms(10);
                if (now_sec() - t_start >= max_sec) {
                    __atomic_store_n(&STOP, 1, __ATOMIC_RELEASE);
                    break;
                }
            }
        }
        for (int i = 0; i < nth; i++) pthread_join(th[i], NULL);
        double dt_m2 = now_sec() - t_m2;
        tot_m2_s += dt_m2;

        stat_t rnd; memset(&rnd, 0, sizeof rnd);
        for (int i = 0; i < nth; i++) stat_add(&rnd, &sts[i]);
        stat_add(&grand, &rnd);

        double dt_all = now_sec() - t_start;
        printf("# [CV#%d %.1fs] M1=%.2fs M2=%.1fs | rnd_tri=%.1fM | tot_tri=%.2fM (%.2fM C18/s, E[2^32]=%.1fs) low16z=%ld(exp=%.1f) g/tri=%.2f bad=%ld/%ld\n",
               cv_round, dt_all, m1_s, dt_m2, 1e-6 * rnd.tri,
               1e-6 * grand.tri, 1e-6 * grand.tri / dt_all,
               grand.tri ? (4294967296.0 / ((double)grand.tri / dt_all)) : 0.0,
               grand.low16z, (double)grand.tri / 65536.0,
               grand.tri ? (double)grand.guesses / (double)grand.tri : 0.0,
               grand.bad, grand.c16_32_bad);
        fflush(stdout);
    }

    double dt_tot = now_sec() - t_start;
    printf("# DONE in %.2fs (CVs=%d, M1=%.2fs, M2=%.2fs): leaves=%ld kept=%ld deltas=%ld q2=%ld acc=%ld blk=%ld tri(C18)=%ld (%.2fM C18/s, E[2^32]=%.1fs) low16z=%ld(exp=%.1f) g/tri=%.2f bad=%ld c16_32_bad=%ld hit=%ld\n",
           dt_tot, cv_round, tot_m1_s, tot_m2_s, grand.leaves, grand.kept_leaves, grand.deltas, grand.q2_calls,
           grand.acc, grand.blk, grand.tri, 1e-6 * (double)grand.tri / dt_tot,
           grand.tri ? (4294967296.0 / ((double)grand.tri / dt_tot)) : 0.0,
           grand.low16z, (double)grand.tri / 65536.0,
           grand.tri ? (double)grand.guesses / (double)grand.tri : 0.0,
           grand.bad, grand.c16_32_bad, grand.hit);

    if (global_found) {
        uint32_t cv1_chk[4], out_chk[4];
        md5_compress_33(M1, IV_MD5, cv1_chk);
        md5_compress_33(win_m2, cv1_chk, out_chk);
        printf("HIT target="); print_hex_words(TARGET, 4);
        printf(" cv1="); print_hex_words(cv1_chk, 4);
        printf(" msg="); print_hex_words(M1, 16); print_hex_words(win_m2, 16);
        printf(" verify=%s\n", memcmp(out_chk, TARGET, sizeof out_chk) == 0 ? "OK" : "FAIL");
    }
    return 0;
}
