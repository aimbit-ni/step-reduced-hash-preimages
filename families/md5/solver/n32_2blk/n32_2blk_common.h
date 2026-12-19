#ifndef N32_2BLK_COMMON_H
#define N32_2BLK_COMMON_H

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

/* ---------------- Timing & allocation helpers ---------------- */
static inline uint64_t now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000ull + (uint64_t)ts.tv_nsec;
}

static inline double now_sec(void) {
    return 1e-9 * (double)now_ns();
}

static inline double cpu_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static inline void sleep_ms(unsigned ms) {
    struct timespec ts = { (time_t)(ms / 1000u), (long)((ms % 1000u) * 1000000u) };
    nanosleep(&ts, NULL);
}

static inline void *xaligned_alloc(size_t align, size_t size) {
    size_t padded = (size + align - 1) & ~(align - 1);
    if (padded == 0) padded = align;
    void *p = aligned_alloc(align, padded);
    if (!p) {
        fprintf(stderr, "aligned_alloc(%zu, %zu) failed\n", align, padded);
        exit(1);
    }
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

/* Standard MD5 IV in (a, b, c, d) order */
static const uint32_t IV_MD5[4] = {0x67452301u, 0xEFCDAB89u, 0x98BADCFEu, 0x10325476u};
/* Standard MD5 IV in Q[-4..-1] = (a, d, c, b) order */
static const uint32_t IVW[4]    = {0x67452301u, 0x10325476u, 0x98BADCFEu, 0xEFCDAB89u};

#define IDX(r) ((r) + 4)
#define FF(x, y, z) (((x) & (y)) | (~(x) & (z)))
#define GG(x, y, z) (((z) & (x)) | (~(z) & (y)))
#define HH(x, y, z) ((x) ^ (y) ^ (z))

static inline uint32_t rl32(uint32_t x, int s) { s &= 31; return s ? (x << s) | (x >> (32 - s)) : x; }
static inline uint32_t rr(uint32_t x, int s)   { s &= 31; return s ? (x >> s) | (x << (32 - s)) : x; }

static inline int gfun(int t) {
    return t < 16 ? t : (t < 32 ? (5 * t + 1) % 16 : (t < 48 ? (3 * t + 5) % 16 : (7 * t) % 16));
}

static inline void md5_q_cv(const uint32_t *M, int n, const uint32_t cv[4], uint32_t *Q) {
    /* cv = (a, b, c, d) -> Q[-4..-1] = (a, d, c, b) */
    Q[IDX(-4)] = cv[0];
    Q[IDX(-3)] = cv[3];
    Q[IDX(-2)] = cv[2];
    Q[IDX(-1)] = cv[1];
    for (int t = 0; t < n; t++) {
        uint32_t x = Q[IDX(t - 1)], y = Q[IDX(t - 2)], z = Q[IDX(t - 3)], f;
        if (t < 16) f = FF(x, y, z);
        else if (t < 32) f = GG(x, y, z);
        else if (t < 48) f = HH(x, y, z);
        else f = y ^ (x | ~z);
        Q[IDX(t)] = x + rl32(Q[IDX(t - 4)] + f + KT[t] + M[gfun(t)], SH[t]);
    }
}

static inline void md5_compress_n(const uint32_t *M, int steps, const uint32_t cv[4], uint32_t out[4]) {
    uint32_t a = cv[0], b = cv[1], c = cv[2], d = cv[3];
    for (int i = 0; i < steps; i++) {
        uint32_t f;
        int g = gfun(i);
        if (i < 16) f = FF(b, c, d);
        else if (i < 32) f = GG(b, c, d);
        else if (i < 48) f = HH(b, c, d);
        else f = c ^ (b | ~d);
        uint32_t nb = b + rl32(a + f + KT[i] + M[g], SH[i]);
        a = d; d = c; c = b; b = nb;
    }
    out[0] = a + cv[0];
    out[1] = b + cv[1];
    out[2] = c + cv[2];
    out[3] = d + cv[3];
}

static inline int parse_hex_words(const char *hex, uint32_t *w, int nwords) {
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

static inline void print_hex_words(const uint32_t *w, int nwords) {
    for (int k = 0; k < nwords; k++) {
        for (int b = 0; b < 4; b++) {
            printf("%02x", (w[k] >> (8 * b)) & 0xffu);
        }
    }
}

/* ---------------- SIMD 128-bit abstraction ---------------- */
#if USE_NEON
typedef uint32x4_t v128_t;
static inline v128_t v_set1(uint32_t x) { return vdupq_n_u32(x); }
static inline v128_t v_set4(uint32_t d, uint32_t c, uint32_t b, uint32_t a) {
    uint32_t arr[4] = {a, b, c, d};
    return vld1q_u32(arr);
}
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
static inline v128_t v_le_u32(v128_t a, v128_t b) { return vcleq_u32(a, b); }
static inline v128_t v_bsl(v128_t m, v128_t a, v128_t b) { return vbslq_u32(m, a, b); }
#define V_ROTL(x, k) vorrq_u32(vshlq_n_u32((x), (k)), vshrq_n_u32((x), 32 - (k)))
static inline int v_any(v128_t v) { return vmaxvq_u32(v) != 0; }
static inline int v_mask(v128_t v) {
    static const uint32_t bits[4] = {1u, 2u, 4u, 8u};
    return (int)vaddvq_u32(vandq_u32(v, vld1q_u32(bits)));
}
static inline v128_t v_madd_modM(v128_t a, v128_t b) {
    v128_t s = vaddq_u32(a, b);
    v128_t carry = vcltq_u32(s, b);
    s = vsubq_u32(s, carry);
    return vbicq_u32(s, vceqq_u32(s, vdupq_n_u32(0xFFFFFFFFu)));
}
static inline v128_t v_madd_modM_unnorm(v128_t a, v128_t b) {
    v128_t s = vaddq_u32(a, b);
    return vsubq_u32(s, vcltq_u32(s, b));
}
static inline v128_t v_popcnt32(v128_t d) {
    return vpaddlq_u16(vpaddlq_u8(vcntq_u8(vreinterpretq_u8_u32(d))));
}
#elif USE_SSE /* USE_SSE */
typedef __m128i v128_t;
static inline v128_t v_set1(uint32_t x) { return _mm_set1_epi32((int)x); }
static inline v128_t v_set4(uint32_t d, uint32_t c, uint32_t b, uint32_t a) {
    return _mm_set_epi32((int)d, (int)c, (int)b, (int)a);
}
static inline v128_t v_zero(void) { return _mm_setzero_si128(); }
static inline v128_t v_load(const uint32_t *p) { return _mm_load_si128((const __m128i *)p); }
static inline void v_store(uint32_t *p, v128_t v) { _mm_storeu_si128((__m128i *)p, v); }
static inline v128_t v_add(v128_t a, v128_t b) { return _mm_add_epi32(a, b); }
static inline v128_t v_sub(v128_t a, v128_t b) { return _mm_sub_epi32(a, b); }
static inline v128_t v_and(v128_t a, v128_t b) { return _mm_and_si128(a, b); }
static inline v128_t v_or(v128_t a, v128_t b) { return _mm_or_si128(a, b); }
static inline v128_t v_xor(v128_t a, v128_t b) { return _mm_xor_si128(a, b); }
static inline v128_t v_cmpeq(v128_t a, v128_t b) { return _mm_cmpeq_epi32(a, b); }
static inline v128_t v_bsl(v128_t m, v128_t a, v128_t b) {
    return _mm_or_si128(_mm_and_si128(m, a), _mm_andnot_si128(m, b));
}
static inline int v_mask(v128_t v) { return _mm_movemask_ps(_mm_castsi128_ps(v)); }
static inline int v_any(v128_t v) { return v_mask(v) != 0; }
#define V_ROTL(x, k) _mm_or_si128(_mm_slli_epi32((x), (k)), _mm_srli_epi32((x), 32 - (k)))
static inline v128_t v_madd_modM(v128_t a, v128_t b) {
    v128_t ones = _mm_set1_epi32(-1);
    v128_t s = _mm_add_epi32(a, b);
    v128_t nc = _mm_cmpeq_epi32(_mm_max_epu32(s, b), s);
    s = _mm_sub_epi32(s, _mm_andnot_si128(nc, ones));
    return _mm_andnot_si128(_mm_cmpeq_epi32(s, ones), s);
}
static inline v128_t v_madd_modM_unnorm(v128_t a, v128_t b) {
    v128_t ones = _mm_set1_epi32(-1);
    v128_t s = _mm_add_epi32(a, b);
    v128_t nc = _mm_cmpeq_epi32(_mm_max_epu32(s, b), s);
    return _mm_sub_epi32(s, _mm_andnot_si128(nc, ones));
}
static inline v128_t v_popcnt32(v128_t d) {
    const __m128i lut = _mm_setr_epi8(0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4);
    const __m128i m0f = _mm_set1_epi8(0x0f), one8 = _mm_set1_epi8(1), one16 = _mm_set1_epi16(1);
    __m128i pc = _mm_add_epi8(_mm_shuffle_epi8(lut, _mm_and_si128(d, m0f)),
                              _mm_shuffle_epi8(lut, _mm_and_si128(_mm_srli_epi16(d, 4), m0f)));
    return _mm_madd_epi16(_mm_maddubs_epi16(pc, one8), one16);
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
static inline v128_t v_le_u32(v128_t a, v128_t b) { v128_t r = {{a.v[0]<=b.v[0]?~0u:0u, a.v[1]<=b.v[1]?~0u:0u, a.v[2]<=b.v[2]?~0u:0u, a.v[3]<=b.v[3]?~0u:0u}}; return r; }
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
static inline v128_t v_popcnt32(v128_t d) {
    v128_t r = {{(uint32_t)__builtin_popcount(d.v[0]), (uint32_t)__builtin_popcount(d.v[1]), (uint32_t)__builtin_popcount(d.v[2]), (uint32_t)__builtin_popcount(d.v[3])}};
    return r;
}
#endif

/* ---------------- Arithmetic mod M = 2^32 - 1 ---------------- */
static const uint64_t NN = 0xFFFFFFFFull;
static inline uint64_t fo(uint64_t x) { x = (x & NN) + (x >> 32); x = (x & NN) + (x >> 32); return x == NN ? 0 : x; }
static inline uint64_t mdn(int64_t x) { if (x >= 0) return fo((uint64_t)x); uint64_t y = fo((uint64_t)(-x)); return y ? NN - y : 0; }
static inline uint64_t mul(uint64_t a, uint64_t b) { return fo(a * b); }
static inline uint64_t pwr(int e) { return 1ull << (((e % 32) + 32) % 32); }
static inline int64_t eg(int64_t a, int64_t b, int64_t *x, int64_t *y) {
    if (!b) { *x = 1; *y = 0; return a; }
    int64_t x1, y1; int64_t g = eg(b, a % b, &x1, &y1); *x = y1; *y = x1 - (a / b) * y1; return g;
}
static inline uint32_t madd(uint32_t a, uint32_t b) { uint64_t s = (uint64_t)a + b; s = (s & NN) + (s >> 32); return s == NN ? 0 : (uint32_t)s; }
static inline uint32_t msub(uint32_t a, uint32_t b) { return a >= b ? a - b : (uint32_t)(a + NN - b); }
static inline uint32_t rotc(uint32_t x, int k) { return x == 0xFFFFFFFFu ? 0 : rl32(x, k); }

/* ---------------- M1 NEON finder module interface ---------------- */
int n32_2blk_m1_find(const uint32_t target[4], uint64_t seed, int nth,
                     uint32_t out_m1[16], uint32_t out_cv1[4],
                     uint64_t *out_evals, double *out_sec);
int n32_2blk_m1_bench(uint64_t total_evals, int nth);
int n32_2blk_m1_selftest(void);

#endif
