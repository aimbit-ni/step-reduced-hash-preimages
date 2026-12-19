// n33t_portable.c — Portable ARM64 NEON + x86_64 SSE4.1 + POSIX pthreads port of N33-T (33-step MD5 arbitrary-target solver)
// Ported from n33t_laeufer.c with runtime target parameterization.
// Target-independent parameterized chain constants (computed at runtime from T29..T32).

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
#elif (defined(__x86_64__) || defined(_M_X64)) && defined(__SSE4_1__)
#include <immintrin.h>
#define USE_NEON 0
#define USE_SSE 1
#else
#error "Unsupported architecture: requires ARM64 NEON or x86_64 SSE4.1 (-msse4.1 or -march=native)"
#endif

/* ---------------- Portable timing & atomics ---------------- */
static uint64_t now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000ull + (uint64_t)ts.tv_nsec;
}
static double now_sec(void) {
    return 1e-9 * (double)now_ns();
}

static inline uint64_t read_ticks(void) {
#if defined(__aarch64__)
    uint64_t v;
    __asm__ volatile("mrs %0, cntvct_el0" : "=r"(v));
    return v;
#elif defined(__x86_64__)
    uint32_t lo, hi;
    __asm__ volatile("rdtsc" : "=a"(lo), "=d"(hi));
    return ((uint64_t)hi << 32) | lo;
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000ull + (uint64_t)ts.tv_nsec;
#endif
}

static void *xaligned_alloc(size_t align, size_t size) {
    size_t padded = (size + align - 1) & ~(align - 1);
    if (padded == 0) padded = align;
    void *p = aligned_alloc(align, padded);
    if (!p) { fprintf(stderr, "aligned_alloc(%zu, %zu) failed\n", align, padded); exit(1); }
    return p;
}

/* ---------------- MD5 constants & helpers ---------------- */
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
static const uint32_t IVW[4] = {0x67452301u, 0x10325476u, 0x98BADCFEu, 0xEFCDAB89u}; /* Q-4..Q-1 */

#define IDX(r) ((r) + 4)
#define FF(x, y, z) (((x) & (y)) | (~(x) & (z)))
#define GG(x, y, z) (((z) & (x)) | (~(z) & (y)))
#define HH(x, y, z) ((x) ^ (y) ^ (z))

static inline uint32_t rl32(uint32_t x, int s) { s &= 31; return s ? (x << s) | (x >> (32 - s)) : x; }
static inline uint32_t rr(uint32_t x, int s) { s &= 31; return s ? (x >> s) | (x << (32 - s)) : x; }
static uint64_t mix64(uint64_t z) {
    z += 0x9E3779B97F4A7C15ull;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

static int gfun(int t) { return t < 16 ? t : (t < 32 ? (5 * t + 1) % 16 : (t < 48 ? (3 * t + 5) % 16 : (7 * t) % 16)); }
static int partner(int t) {
    if (t < 32) return gfun(t);
    for (int t2 = 16; t2 < 32; t2++) if ((5 * t2 + 1) % 16 == gfun(t)) return t2;
    return gfun(t);
}

static void md5_q(const uint32_t *M, int n, uint32_t *Q) {
    for (int k = 0; k < 4; k++) Q[IDX(-4 + k)] = IVW[k];
    for (int t = 0; t < n; t++) {
        uint32_t x = Q[IDX(t - 1)], y = Q[IDX(t - 2)], z = Q[IDX(t - 3)], f;
        if (t < 16) f = FF(x, y, z);
        else if (t < 32) f = GG(x, y, z);
        else if (t < 48) f = HH(x, y, z);
        else f = y ^ (x | ~z);
        Q[IDX(t)] = x + rl32(Q[IDX(t - 4)] + f + KT[t] + M[gfun(t)], SH[t]);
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
#define V_ROTL(x, k) vorrq_u32(vshlq_n_u32((x), (k)), vshrq_n_u32((x), 32 - (k)))
static inline int v_any(v128_t v) { return vmaxvq_u32(v) != 0; }
static inline int v_mask(v128_t v) {
    static const uint32_t bits[4] = {1u, 2u, 4u, 8u};
    return (int)vaddvq_u32(vandq_u32(v, vld1q_u32(bits)));
}
static inline v128_t v_madd_modM(v128_t a, v128_t b) {
    v128_t s = vaddq_u32(a, b);
    v128_t carry = vcltq_u32(s, b); /* 0xFFFFFFFF if wrap */
    s = vsubq_u32(s, carry);
    return vbicq_u32(s, vceqq_u32(s, vdupq_n_u32(0xFFFFFFFFu)));
}
static inline v128_t v_popcnt32(v128_t d) {
    return vpaddlq_u16(vpaddlq_u8(vcntq_u8(vreinterpretq_u8_u32(d))));
}
#else /* USE_SSE */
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
static inline v128_t v_popcnt32(v128_t d) {
    const __m128i lut = _mm_setr_epi8(0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4);
    const __m128i m0f = _mm_set1_epi8(0x0f), one8 = _mm_set1_epi8(1), one16 = _mm_set1_epi16(1);
    __m128i pc = _mm_add_epi8(_mm_shuffle_epi8(lut, _mm_and_si128(d, m0f)),
                              _mm_shuffle_epi8(lut, _mm_and_si128(_mm_srli_epi16(d, 4), m0f)));
    return _mm_madd_epi16(_mm_maddubs_epi16(pc, one8), one16);
}
#endif

/* ---------------- Arithmetic mod M = 2^32 - 1 ---------------- */
static const uint64_t NN = 0xFFFFFFFFull;
static inline uint64_t fo(uint64_t x) { x = (x & NN) + (x >> 32); x = (x & NN) + (x >> 32); return x == NN ? 0 : x; }
static inline uint64_t mdn(int64_t x) { if (x >= 0) return fo((uint64_t)x); uint64_t y = fo((uint64_t)(-x)); return y ? NN - y : 0; }
static inline uint64_t mul(uint64_t a, uint64_t b) { return fo(a * b); }
static uint64_t pwr(int e) { return 1ull << (((e % 32) + 32) % 32); }
static int64_t eg(int64_t a, int64_t b, int64_t *x, int64_t *y) {
    if (!b) { *x = 1; *y = 0; return a; }
    int64_t x1, y1; int64_t g = eg(b, a % b, &x1, &y1); *x = y1; *y = x1 - (a / b) * y1; return g;
}
static inline uint32_t madd(uint32_t a, uint32_t b) { uint64_t s = (uint64_t)a + b; s = (s & NN) + (s >> 32); return s == NN ? 0 : (uint32_t)s; }
static inline uint32_t msub(uint32_t a, uint32_t b) { return a >= b ? a - b : (uint32_t)(a + NN - b); }
static inline uint32_t rotc(uint32_t x, int k) { return x == 0xFFFFFFFFu ? 0 : rl32(x, k); }

/* ---------------- Target state & parameterized N33-T chain ---------------- */
/* Default target from n33t_ziel.h: SHA-256("n33t-ziel-20260929") -> Q29..Q32 */
static uint32_t T29 = 0x6db9ae8du, T30 = 0x5e0472b5u, T31 = 0xf724f386u, T32 = 0x9448ced4u;
static uint32_t c31, C_Q15_K, C_Q2_K, C_Q7_K;

static void update_target_consts(void) {
    uint32_t w32 = rr(T32 - T31, 4) - T29 - HH(T31, T30, T29) - KT[32];
    C_Q15_K = 0u - KT[20] - w32;
    uint32_t w29 = 1u - T29 - KT[29];
    C_Q2_K = w29 + IVW[2] + KT[2]; /* IVW[2] = Q[-2] = 0x98badcfe */
    uint32_t w30 = rr(T30 - T29, 14) + 1u - T29 - KT[30];
    C_Q7_K = w30 + KT[7];
    c31 = rr(T31 - T30, 20) - (T30 & T29) - KT[31];
}

/* Parameterized N33-T chain functions (bit-exact equivalent to emit_c.c for any T29..T32) */
static inline uint32_t f_Q15(const uint32_t *Q) {
    uint32_t n57 = Q[21] | Q[22];
    return C_Q15_K - n57;
}
static inline uint32_t f_Q1(const uint32_t *Q) {
    uint32_t n5 = FF(Q[4], 0xefcdab89u, 0x98badcfeu);
    uint32_t n152 = 0x02dbe66bu + n5 - Q[19];
    return Q[4] + rl32(n152, 12);
}
static inline uint32_t f_Q2(const uint32_t *Q) {
    uint32_t n121 = FF(Q[5], Q[4], 0xefcdab89u);
    return Q[5] + rl32(C_Q2_K + n121, 17);
}
static inline uint32_t f_Q3(const uint32_t *Q) {
    uint32_t n100 = FF(Q[6], Q[5], Q[4]);
    return Q[6] + rl32(0xbcb66cf2u + n100, 22);
}
static inline uint32_t f_Q4(const uint32_t *Q) {
    uint32_t n77 = FF(Q[7], Q[6], Q[5]);
    return Q[7] + rl32(0x0da813e9u + Q[4] + n77, 7);
}
static inline uint32_t f_Q5(const uint32_t *Q) {
    uint32_t n53 = FF(Q[8], Q[7], Q[6]);
    uint32_t n57 = Q[21] | Q[22];
    return Q[8] + rl32(0x7158b5cdu + Q[5] - Q[19] + n53 - n57, 12);
}
static inline uint32_t f_Q6(const uint32_t *Q) {
    uint32_t n20 = FF(Q[9], Q[8], Q[7]);
    uint32_t n26 = rl32(Q[21] - Q[19], 23);
    return Q[9] + rl32(0xe7ef92d4u - Q[19] + Q[6] + n20 + n26, 17);
}
static inline uint32_t f_Q7(const uint32_t *Q) {
    uint32_t n127 = FF(Q[10], Q[9], Q[8]);
    return Q[10] + rl32(C_Q7_K + Q[7] + n127, 22);
}
static inline uint32_t f_Q21(const uint32_t *Q) {
    uint32_t n60 = FF(Q[13], Q[12], Q[11]);
    uint32_t n62 = rl32(Q[14] - Q[13], 15);
    return 0xffffffffu + rl32(0x0244b8a1u - Q[10] + Q[21] - n60 + n62, 9);
}
static inline uint32_t f_Q14(const uint32_t *Q) {
    uint32_t n96 = rl32(Q[28], 23);
    return 0xffffffffu + rl32(0xe3423bb6u + Q[14] - Q[25] - Q[28] - n96, 17);
}
static inline uint32_t f_C22(const uint32_t *Q) {
    uint32_t n70 = rl32(Q[19] - Q[18], 10);
    uint32_t n73 = rl32(Q[25], 18);
    return 0x7112219eu - Q[22] - Q[25] - n70 - n73;
}
static inline uint32_t f_C18(const uint32_t *Q) {
    uint32_t n33 = FF(Q[14], Q[13], Q[12]);
    uint32_t n35 = rl32(0u - Q[14], 10);
    uint32_t n38 = Q[19] & Q[21];
    uint32_t n40 = rl32(Q[22] - Q[21], 18);
    return 0x62fe7d6du - Q[18] + Q[11] + n33 - n35 - n38 + n40;
}
static inline uint32_t f_C19(const uint32_t *Q) {
    uint32_t n45 = rl32(0x10325477u + Q[4], 25);
    uint32_t n47 = FF(Q[19], Q[22], Q[21]);
    uint32_t n49 = rl32(Q[22], 12);
    return 0xedb3dcccu - Q[19] - n45 - n47 - n49;
}

/* ---------------- Runtime globals ---------------- */
static int PROF_ON = 0;
static volatile int STOP = 0;
static int STOPP_TREFFER = 0;
static int BLOCK_BASIS = 0;
static int ACHT = 1;
static int C18STAT = 0;
static int NUM_THREADS = 0;

static inline uint32_t chain4(uint32_t Q5, uint32_t Q7, uint32_t k27, uint32_t u, uint32_t *q8, uint32_t *q9, uint32_t *q24) {
    uint32_t Q8 = Q7 + rl32(rr(u + 1u, 20) + k27, 7);
    uint32_t Q9 = u - c31 - 1u - Q8 - KT[12];
    uint32_t Q24 = rr(T29 - u, 5) - u - KT[28] + Q9 + KT[13];
    *q8 = Q8; *q9 = Q9; *q24 = Q24;
    return rr(Q24 + 1u, 5) + 2u - KT[24] - rr(Q9 - Q8, 12) + Q5 + KT[9];
}

static uint64_t lam4, lam4i;
static uint64_t beta4(uint32_t Q5, uint32_t Q7, uint32_t k27) {
    uint64_t c8 = mdn((int64_t)Q7 + (int64_t)pwr(19) + (int64_t)mul(pwr(7), fo(k27)));
    uint64_t c9 = mdn(-(int64_t)c31 - 1 - (int64_t)KT[12] - (int64_t)c8);
    uint64_t c24 = mdn((int64_t)mul(pwr(27), T29) - KT[28] + (int64_t)c9 + KT[13]);
    return mdn((int64_t)mul(pwr(27), mdn((int64_t)c24 + 1)) + 2 - (int64_t)KT[24]
               - (int64_t)mul(pwr(20), mdn((int64_t)c9 - (int64_t)c8)) + Q5 + KT[9]);
}

/* ---------------- DP over Q17 ---------------- */
static int dp17(uint32_t Q18, uint32_t k1, uint32_t KK, uint32_t *out, int maxo) {
    int n = 0; uint32_t pre[33]; uint8_t c1s[33], c2s[33], vn[33]; int d = 0;
    pre[0] = 0; c1s[0] = 0; c2s[0] = 0; vn[0] = 0;
    while (d >= 0) {
        if (d == 32) { if (n < maxo) out[n] = pre[32]; n++; d--; continue; }
        if (vn[d] > 1) { d--; continue; }
        int v = vn[d]++;
        int q18 = (Q18 >> d) & 1, k1j = (k1 >> d) & 1, kkj = (KK >> d) & 1;
        int o = v | q18, no = !o, c1 = c1s[d];
        int q15 = no ^ k1j ^ c1, nc1 = (no & k1j) | (no & c1) | (k1j & c1);
        int m = q15 ? q18 : v;
        int sum = kkj + (!q15) + (!m) + c2s[d];
        if (sum & 1) continue;
        pre[d + 1] = pre[d] | ((uint32_t)v << d);
        c1s[d + 1] = (uint8_t)nc1;
        c2s[d + 1] = (uint8_t)(sum >> 1);
        vn[d + 1] = 0;
        d++;
    }
    return n;
}

static uint8_t TR[8][64];
static void build_tr(void) {
    for (int b = 0; b < 8; b++) {
        int q18 = b & 1, k1j = (b >> 1) & 1, kkj = (b >> 2) & 1;
        for (int set = 0; set < 64; set++) {
            int nxt = 0;
            for (int st = 0; st < 6; st++) if ((set >> st) & 1) {
                int c1 = st & 1, c2 = st >> 1;
                for (int v = 0; v < 2; v++) {
                    int o = v | q18, no = !o, q15 = no ^ k1j ^ c1, nc1 = (no & k1j) | (no & c1) | (k1j & c1);
                    int m = q15 ? q18 : v;
                    int sum = kkj + (!q15) + (!m) + c2;
                    if (sum & 1) continue;
                    nxt |= 1 << (nc1 + 2 * (sum >> 1));
                }
            }
            TR[b][set] = (uint8_t)nxt;
        }
    }
}

static inline int reach17(uint32_t Q18, uint32_t k1, uint32_t KK) {
    int set = 1;
    for (int j = 0; j < 32 && set; j++)
        set = TR[((Q18 >> j) & 1) | (((k1 >> j) & 1) << 1) | (((KK >> j) & 1) << 2)][set];
    return set != 0;
}

/* ---------------- 4-block noise tables ---------------- */
#define KMAX 128
static uint32_t W4[KMAX];
static int RAUSCH_WURZEL = 0;

typedef struct {
    uint32_t W4[KMAX];
    v128_t WP1v[KMAX];
#if USE_NEON
    v128_t WPv[KMAX];
#else
    v128_t WBv[KMAX];
#endif
    float F[KMAX];
    int K;
} tab_t;

static tab_t TAB0 __attribute__((aligned(16)));
static tab_t *TABK = NULL;
static int KLB = 0;

static inline int klasse(uint32_t k27, uint32_t Q7, uint32_t Q5) {
    if (!KLB) return 0;
    int sh = 32 - KLB;
    return (int)((k27 >> sh) | ((Q7 >> sh) << KLB) | ((Q5 >> sh) << (2 * KLB)));
}

static void tab_fuellen(tab_t *T, const uint32_t *w4, int KR) {
    for (int w = 0; w < KR; w++) {
        T->W4[w] = w4[w];
        uint32_t wp = rotc(w4[w], 12);
        T->WP1v[w] = v_set1(wp + 1u);
#if USE_NEON
        T->WPv[w] = v_set1(wp);
#else
        T->WBv[w] = v_set1(wp ^ 0x80000000u);
#endif
    }
}

static void build_w4(int KR) {
    static uint64_t nv[1 << 16];
    static long nc[1 << 16];
    int n = 0;
    uint64_t t = 99;
    for (int i = 0; i < 2000; i++) {
        uint32_t Q4 = (uint32_t)(t = mix64(t)), Q5 = (uint32_t)(t = mix64(t)),
                 Q6 = (uint32_t)(t = mix64(t)), Q7 = (uint32_t)(t = mix64(t));
        uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8];
        uint64_t b = beta4(Q5, Q7, k27);
        for (int j = 0; j < 200; j++) {
            uint32_t u = (uint32_t)(t = mix64(t)), Fc = (uint32_t)(t = mix64(t)), a1, a2, a3;
            uint32_t r = chain4(Q5, Q7, k27, u, &a1, &a2, &a3);
            if (RAUSCH_WURZEL) Fc = 0u - r;
            uint64_t ph = fo((uint64_t)(uint32_t)(r + Fc));
            uint64_t nu = mdn((int64_t)ph - (int64_t)mul(lam4, u) - (int64_t)b - (int64_t)fo(Fc));
            int k;
            for (k = 0; k < n; k++) if (nv[k] == nu) { nc[k]++; break; }
            if (k == n && n < (1 << 16)) { nv[n] = nu; nc[n] = 1; n++; }
        }
    }
    for (int w = 0; w < KR; w++) {
        int bi = 0;
        for (int k = 1; k < n; k++) if (nc[k] > nc[bi]) bi = k;
        W4[w] = (uint32_t)mul(nv[bi], lam4i);
        nc[bi] = -1;
    }
    tab_fuellen(&TAB0, W4, KR);
}

typedef struct {
    int ncl, KR, nper;
    uint64_t seed;
    int next_cl;
} tabk_work_t;

static void *tabk_worker(void *arg) {
    tabk_work_t *W = (tabk_work_t *)arg;
    int HS = 1 << 13;
    uint64_t *hv = malloc(8 * (size_t)HS);
    long *hc = malloc(sizeof(long) * (size_t)HS);
    uint32_t mk = KLB ? (0xFFFFFFFFu >> KLB) : 0xFFFFFFFFu;
    int sh = 32 - KLB;
    uint32_t cm = (1u << KLB) - 1;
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
                hv[hh] = nu;
                hc[hh]++;
            }
        }
        uint32_t w4[KMAX];
        float fr[KMAX];
        double totc = (double)W->nper * 200.0;
        for (int w = 0; w < W->KR; w++) {
            int bi = 0;
            for (int k = 1; k < HS; k++) if (hc[k] > hc[bi]) bi = k;
            w4[w] = (uint32_t)mul(hv[bi], lam4i);
            fr[w] = (float)(hc[bi] > 0 ? hc[bi] / totc : 0);
            hc[bi] = -1;
        }
        tab_fuellen(&TABK[cl], w4, W->KR);
        memcpy(TABK[cl].F, fr, sizeof fr);
        TABK[cl].K = W->KR;
    }
    free(hv);
    free(hc);
    return NULL;
}

static void build_tabk(int KR, int nper, uint64_t seed, int nth) {
    int ncl = 1 << (3 * KLB);
    TABK = xaligned_alloc(16, (size_t)ncl * sizeof(tab_t));
    tabk_work_t W = { ncl, KR, nper, seed, 0 };
    if (nth <= 1 || ncl < 4) {
        tabk_worker(&W);
        return;
    }
    int nt = nth < ncl ? nth : ncl;
    pthread_t *th = malloc((size_t)nt * sizeof(pthread_t));
    for (int i = 0; i < nt; i++) pthread_create(&th[i], NULL, tabk_worker, &W);
    for (int i = 0; i < nt; i++) pthread_join(th[i], NULL);
    free(th);
}

/* ---------------- 4-block solver ---------------- */
typedef struct { uint32_t u, q8, q9, q24; } wurzel_t;

static int block_basis_t(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR, wurzel_t *out, int maxo, long *ng, const tab_t *T) {
    (void)Q4;
    uint32_t D = Q7 ^ Q6;
    uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8];
    uint64_t b0 = beta4(Q5, Q7, k27);
    int n = 0;
    uint32_t sub = 0;
    do {
        uint32_t G = sub;
        (*ng)++;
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

typedef struct {
    v128_t k27v, Q7v, Q6v, C9v, T29v, C24v, C5v, zero, ones_u;
    uint32_t Q5, Q6, Q7, D, k27;
} blkv_t;

static void blkv_init(blkv_t *V, uint32_t Q5, uint32_t Q6, uint32_t Q7, uint32_t D, uint32_t k27) {
    V->k27v = v_set1(k27); V->Q7v = v_set1(Q7); V->Q6v = v_set1(Q6);
    V->C9v = v_set1(c31 + 1u + KT[12]); V->T29v = v_set1(T29);
    V->C24v = v_set1(KT[13] - KT[28]); V->C5v = v_set1(Q5 + KT[9] + 2u - KT[24]);
    V->zero = v_zero(); V->ones_u = v_set1(1u);
    V->Q5 = Q5; V->Q6 = Q6; V->Q7 = Q7; V->D = D; V->k27 = k27;
}

static __attribute__((noinline)) int blk_voll(int m, v128_t y1, v128_t Gv, const blkv_t *V, wurzel_t *out, int n, int maxo) {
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
        uint32_t ul[4], gl[4];
        v_store(ul, uv);
        v_store(gl, Gv);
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

#if USE_NEON
#define BLK_Y1(Av_, Akv_, T_, w_) v_sub(v_sub((Akv_), (T_)->WP1v[(w_)]), v_gt_u32((Av_), (T_)->WPv[(w_)]))
#else
#define BLK_Y1(Abv_, Akv_, T_, w_) _mm_sub_epi32(_mm_sub_epi32((Akv_), (T_)->WP1v[(w_)]), _mm_cmpgt_epi32((Abv_), (T_)->WBv[(w_)]))
#endif

static int block_simd_t(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR, wurzel_t *out, int maxo, long *ng, const tab_t *T) {
    if (KR > KMAX) KR = KMAX;
    uint32_t D = Q7 ^ Q6;
    int wt = __builtin_popcount(D);
    if (wt < 2) return block_basis_t(Q4, Q5, Q6, Q7, KR, out, maxo, ng, T);
    uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8];
    uint64_t b0 = beta4(Q5, Q7, k27);
    int n = 0;
    int a = __builtin_ctz(D); uint32_t D2 = D & (D - 1);
    int b = __builtin_ctz(D2); uint32_t Dhi = D2 & (D2 - 1);
    int nh = wt - 2;
    int pos[32]; { uint32_t x = Dhi; int k = 0; while (x) { pos[k++] = __builtin_ctz(x); x &= x - 1; } }
    const uint32_t L = (uint32_t)lam4i;
    uint32_t u00 = (uint32_t)mul(mdn(-(int64_t)mdn((int64_t)b0 + (int64_t)fo(Q6))), lam4i);
    uint32_t Ahi = rotc(u00 + 1u, 12);
    uint32_t Ra = rotc(L, (a + 12) & 31), Rb = rotc(L, (b + 12) & 31);
    uint32_t da = ((Q6 >> a) & 1) ? Ra : msub(0, Ra);
    uint32_t db = ((Q6 >> b) & 1) ? Rb : msub(0, Rb);
    uint32_t dab = madd(da, db);
    const v128_t dv = v_set4(dab, db, da, 0);
    const v128_t Gc = v_set4((1u << a) | (1u << b), 1u << b, 1u << a, 0);
    const v128_t k27v = v_set1(k27), Q7v = v_set1(Q7), Dv = v_set1(D);
#if !USE_NEON
    const v128_t biasv = v_set1(0x80000000u);
#endif
    blkv_t V; blkv_init(&V, Q5, Q6, Q7, D, k27);
    uint32_t Rp[32], RpN[32];
    for (int j = 0; j < nh; j++) { Rp[j] = rotc(L, (pos[j] + 12) & 31); RpN[j] = msub(0, Rp[j]); }
    uint32_t Ghi = 0, cnt = 0, lim = 1u << nh;
    for (;;) {
        v128_t Av = v_madd_modM(v_set1(Ahi), dv);
        v128_t Gv = v_or(v_set1(Ghi), Gc);
        v128_t Akv = v_add(Av, k27v);
#if USE_NEON
        v128_t Acmp = Av;
#else
        v128_t Acmp = v_xor(Av, biasv);
#endif
#define BLK_Q8(w) ({ v128_t y1_ = BLK_Y1(Acmp, Akv, T, w); v128_t z_ = V_ROTL(y1_, 7); v_cmpeq(v_and(v_add(z_, Q7v), Dv), Gv); })
        int kr_lim = KR < KMAX ? KR : KMAX;
        int w = 0;
        for (; w + 4 <= kr_lim; w += 4) {
            v128_t e0 = BLK_Q8(w), e1 = BLK_Q8(w + 1), e2 = BLK_Q8(w + 2), e3 = BLK_Q8(w + 3);
            if (__builtin_expect(v_any(v_or(v_or(e0, e1), v_or(e2, e3))), 0)) {
                v128_t ev[4] = {e0, e1, e2, e3};
                for (int k = 0; k < 4; k++) {
                    int m = v_mask(ev[k]);
                    if (m) n = blk_voll(m, BLK_Y1(Acmp, Akv, T, w + k), Gv, &V, out, n, maxo);
                }
            }
        }
        for (int r = 0; r < (kr_lim & 3); r++) {
            int idx = w + r;
            int m = v_mask(BLK_Q8(idx));
            if (__builtin_expect(m, 0)) n = blk_voll(m, BLK_Y1(Acmp, Akv, T, idx), Gv, &V, out, n, maxo);
        }
#undef BLK_Q8
        cnt++;
        if (cnt == lim) break;
        int j = __builtin_ctz(cnt);
        int p = pos[j];
        Ahi = madd(Ahi, (((Q6 ^ Ghi) >> p) & 1) ? Rp[j] : RpN[j]);
        Ghi ^= 1u << p;
    }
    *ng += 1l << wt;
    return n < maxo ? n : maxo;
}

static int block_simd8_t(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR, wurzel_t *out, int maxo, long *ng, const tab_t *T) {
    if (KR > KMAX) KR = KMAX;
    uint32_t D = Q7 ^ Q6;
    int wt = __builtin_popcount(D);
    if (wt < 3) return block_simd_t(Q4, Q5, Q6, Q7, KR, out, maxo, ng, T);
    uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8];
    uint64_t b0 = beta4(Q5, Q7, k27);
    int n = 0;
    int a = __builtin_ctz(D); uint32_t D2 = D & (D - 1);
    int b = __builtin_ctz(D2); uint32_t D3 = D2 & (D2 - 1);
    int c = __builtin_ctz(D3); uint32_t Dhi = D3 & (D3 - 1);
    int nh = wt - 3;
    int pos[32]; { uint32_t x = Dhi; int k = 0; while (x) { pos[k++] = __builtin_ctz(x); x &= x - 1; } }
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
#if !USE_NEON
    const v128_t biasv = v_set1(0x80000000u);
#endif
    blkv_t V; blkv_init(&V, Q5, Q6, Q7, D, k27);
    uint32_t Rp[32], RpN[32];
    for (int j = 0; j < nh; j++) { Rp[j] = rotc(L, (pos[j] + 12) & 31); RpN[j] = msub(0, Rp[j]); }
    uint32_t Ghi = 0, cnt = 0, lim = 1u << nh;
    for (;;) {
        v128_t Ab = v_set1(Ahi), Gb = v_set1(Ghi);
        v128_t Av0 = v_madd_modM(Ab, dv0), Av1 = v_madd_modM(Ab, dv1);
        v128_t Gv0 = v_or(Gb, Gc0), Gv1 = v_or(Gb, Gc1);
        v128_t Akv0 = v_add(Av0, k27v), Akv1 = v_add(Av1, k27v);
#if USE_NEON
        v128_t Acmp0 = Av0, Acmp1 = Av1;
#else
        v128_t Acmp0 = v_xor(Av0, biasv), Acmp1 = v_xor(Av1, biasv);
#endif
#define Q8S(Ac_, Ak_, Gx_, w_) ({ v128_t y1_ = BLK_Y1(Ac_, Ak_, T, w_); v128_t z_ = V_ROTL(y1_, 7); v_cmpeq(v_and(v_add(z_, Q7v), Dv), (Gx_)); })
        int kr_lim = KR < KMAX ? KR : KMAX;
        int w = 0;
        for (; w + 2 <= kr_lim; w += 2) {
            v128_t e00 = Q8S(Acmp0, Akv0, Gv0, w), e10 = Q8S(Acmp1, Akv1, Gv1, w);
            v128_t e01 = Q8S(Acmp0, Akv0, Gv0, w + 1), e11 = Q8S(Acmp1, Akv1, Gv1, w + 1);
            if (__builtin_expect(v_any(v_or(v_or(e00, e10), v_or(e01, e11))), 0)) {
                int m;
                if ((m = v_mask(e00))) n = blk_voll(m, BLK_Y1(Acmp0, Akv0, T, w), Gv0, &V, out, n, maxo);
                if ((m = v_mask(e10))) n = blk_voll(m, BLK_Y1(Acmp1, Akv1, T, w), Gv1, &V, out, n, maxo);
                if ((m = v_mask(e01))) n = blk_voll(m, BLK_Y1(Acmp0, Akv0, T, w + 1), Gv0, &V, out, n, maxo);
                if ((m = v_mask(e11))) n = blk_voll(m, BLK_Y1(Acmp1, Akv1, T, w + 1), Gv1, &V, out, n, maxo);
            }
        }
        if (w < kr_lim) {
            int m;
            if ((m = v_mask(Q8S(Acmp0, Akv0, Gv0, w)))) n = blk_voll(m, BLK_Y1(Acmp0, Akv0, T, w), Gv0, &V, out, n, maxo);
            if ((m = v_mask(Q8S(Acmp1, Akv1, Gv1, w)))) n = blk_voll(m, BLK_Y1(Acmp1, Akv1, T, w), Gv1, &V, out, n, maxo);
        }
#undef Q8S
        cnt++;
        if (cnt == lim) break;
        int j = __builtin_ctz(cnt);
        int p = pos[j];
        Ahi = madd(Ahi, (((Q6 ^ Ghi) >> p) & 1) ? Rp[j] : RpN[j]);
        Ghi ^= 1u << p;
    }
    *ng += 1l << wt;
    return n < maxo ? n : maxo;
}

static int block_basis(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR, wurzel_t *out, int maxo, long *ng) {
    tab_fuellen(&TAB0, W4, KR);
    return block_basis_t(Q4, Q5, Q6, Q7, KR, out, maxo, ng, &TAB0);
}
static int block_simd(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR, wurzel_t *out, int maxo, long *ng) {
    return block_simd_t(Q4, Q5, Q6, Q7, KR, out, maxo, ng, &TAB0);
}

/* ---------------- 3-block (Dreier) ---------------- */
static uint64_t lam3 = 0x06f7fc00ull, lam3g = 5, lam3r;
static void init_lam3(void) {
    uint64_t Ng = NN / lam3g;
    int64_t xi, yi;
    eg((int64_t)((lam3 / lam3g) % Ng), (int64_t)Ng, &xi, &yi);
    lam3r = (uint64_t)(((xi % (int64_t)Ng) + (int64_t)Ng) % (int64_t)Ng);
}

static int triple_basis(uint32_t *Q, uint64_t s, uint32_t *sol, int maxs) {
    int nsol = 0; uint32_t seen[48]; int ns = 0; uint64_t ts = s ^ 0x5555;
    for (int smp = 0; smp < 96 && ns < 48; smp++) {
        uint32_t x = (uint32_t)(ts = mix64(ts));
        Q[IDX(10)] = x; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q);
        uint64_t v = mdn((int64_t)fo(f_C22(Q)) - (int64_t)mul(lam3, x));
        int dup = 0; for (int k = 0; k < ns; k++) if (seen[k] == (uint32_t)v) dup = 1;
        if (dup) continue;
        seen[ns++] = (uint32_t)v;
        uint64_t c = mdn(-(int64_t)v);
        if (c % lam3g) continue;
        uint64_t Ng = NN / lam3g;
        uint64_t x0 = ((c / lam3g) % Ng) * lam3r % Ng;
        for (uint64_t kk = 0; kk < lam3g; kk++) {
            uint32_t Q10 = (uint32_t)(x0 + kk * Ng);
            Q[IDX(10)] = Q10; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q);
            if (f_C22(Q) != 0) continue;
            if (nsol < maxs) sol[nsol++] = Q10;
        }
    }
    return nsol;
}

#define K3MAX 128
static uint32_t W3[K3MAX];
static int K3N = 0;
static int DKLB = 0;
static uint32_t *W3K = NULL;
static int W3K_K = 0;
static int TRI_SIMD = 1;

static inline uint32_t a1_of(const uint32_t *Q) {
    return 0x0244b8a1u - Q[IDX(6)] + Q[IDX(17)] - FF(Q[IDX(9)], Q[IDX(8)], Q[IDX(7)]);
}
static inline int dklasse(const uint32_t *Q) {
    if (!DKLB) return 0;
    int sh = 32 - DKLB;
    return (int)((Q[IDX(9)] >> sh) | ((a1_of(Q) >> sh) << DKLB) | ((Q[IDX(24)] >> sh) << (2 * DKLB))
                 | ((Q[IDX(18)] >> sh) << (3 * DKLB)) | ((Q[IDX(15)] >> sh) << (4 * DKLB)));
}
static uint64_t b3_of(const uint32_t *Q) {
    uint64_t A1 = mdn((int64_t)0x0244b8a1u - (int64_t)Q[IDX(6)] + (int64_t)Q[IDX(17)] - (int64_t)FF(Q[IDX(9)], Q[IDX(8)], Q[IDX(7)]));
    uint64_t c21 = mdn((int64_t)mul(pwr(9), A1) - (int64_t)mul(pwr(24), fo(Q[IDX(9)])) - 1);
    uint64_t t = mdn((int64_t)0x7112219eu - (int64_t)Q[IDX(18)] - (int64_t)mul(pwr(10), fo(Q[IDX(15)])) + (int64_t)mul(pwr(27), 0xe3423bb6u)
                     - (int64_t)mul(mdn((int64_t)pwr(27) + (int64_t)pwr(18)), fo(Q[IDX(24)])) - (int64_t)pwr(10));
    return mdn((int64_t)t - (int64_t)mul(mdn((int64_t)1 + (int64_t)pwr(18) + (int64_t)pwr(27)), c21));
}

typedef struct { uint32_t A1, Q9, C14, K22q, Q15; } tri_t;
static inline void tri_init(tri_t *T, const uint32_t *Q) {
    T->A1 = a1_of(Q); T->Q9 = Q[IDX(9)];
    T->C14 = 0xe3423bb6u - Q[IDX(24)] - rl32(Q[IDX(24)], 23);
    T->K22q = 0x7112219eu - Q[IDX(18)]; T->Q15 = Q[IDX(15)];
}
static inline uint32_t tri_c22(const tri_t *T, uint32_t x) {
    uint32_t q21 = rl32(T->A1 + rl32(x - T->Q9, 15), 9) - 1u;
    uint32_t q14 = rl32(T->C14 + x - q21, 17) - 1u;
    return T->K22q - q21 - rl32(T->Q15 - q14, 10) - rl32(q21, 18);
}

static void q_init(uint32_t *Q);

static void build_w3(int K3, int wurzel) {
    static uint64_t nv[1 << 16]; static long nc[1 << 16];
    int n = 0; uint64_t t = 777; uint32_t Q[80]; q_init(Q);
    for (int i = 0; i < 4000; i++) {
        for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(t = mix64(t));
        Q[IDX(15)] = (uint32_t)(t = mix64(t)); Q[IDX(17)] = (uint32_t)(t = mix64(t));
        Q[IDX(18)] = (uint32_t)(t = mix64(t)); Q[IDX(24)] = (uint32_t)(t = mix64(t));
        for (int j = 0; j < 100; j++) {
            uint32_t x = (uint32_t)(t = mix64(t));
            Q[IDX(10)] = x; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q);
            uint32_t c = f_C22(Q); uint32_t s18 = Q[IDX(18)]; uint64_t ph;
            if (wurzel) { Q[IDX(18)] = s18 + c; ph = 0; } else ph = fo(c);
            uint64_t nu = mdn((int64_t)ph - (int64_t)mul(lam3, x) - (int64_t)b3_of(Q));
            Q[IDX(18)] = s18;
            int k;
            for (k = 0; k < n; k++) if (nv[k] == nu) { nc[k]++; break; }
            if (k == n && n < (1 << 16)) { nv[n] = nu; nc[n] = 1; n++; }
        }
    }
    long tot = 400000, cov = 0;
    for (int w = 0; w < K3; w++) {
        int bi = 0; for (int k = 1; k < n; k++) if (nc[k] > nc[bi]) bi = k;
        W3[w] = (uint32_t)nv[bi]; cov += nc[bi]; nc[bi] = -1;
    }
    K3N = K3;
    fprintf(stderr, "# Dreier-Rauschtabelle (%s): %d Werte, oberste %d decken %.1f%% ab\n",
            wurzel ? "wurzelbedingt" : "zufaellig", n, K3, 100.0 * (double)cov / (double)tot);
}

static void build_w3k(int K3, long nper, uint64_t seed) {
    int ncl = 1 << (5 * DKLB);
    W3K_K = K3;
    W3K = calloc((size_t)ncl * (size_t)K3, 4);
    int HS = 1 << 12;
    uint64_t *hv = malloc(8 * (size_t)ncl * (size_t)HS);
    int *hc = calloc((size_t)ncl * (size_t)HS, sizeof(int));
    long *cnt = calloc((size_t)ncl, sizeof(long));
    uint32_t Q[80]; q_init(Q);
    uint64_t t = mix64(seed ^ 0x3E3E0000ull);
    long done = 0;
    while (!done) {
        for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(t = mix64(t));
        Q[IDX(15)] = (uint32_t)(t = mix64(t)); Q[IDX(17)] = (uint32_t)(t = mix64(t));
        Q[IDX(18)] = (uint32_t)(t = mix64(t)); Q[IDX(24)] = (uint32_t)(t = mix64(t));
        for (int j = 0; j < 16; j++) {
            uint32_t x = (uint32_t)(t = mix64(t));
            Q[IDX(10)] = x; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q);
            uint32_t c = f_C22(Q); uint32_t s18 = Q[IDX(18)]; Q[IDX(18)] = s18 + c;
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
        done = 1;
        for (int cl = 0; cl < ncl; cl++) if (cnt[cl] < nper) { done = 0; break; }
    }
    for (int cl = 0; cl < ncl; cl++) {
        int *h = hc + (size_t)cl * (size_t)HS;
        uint64_t *v = hv + (size_t)cl * (size_t)HS;
        for (int w = 0; w < K3; w++) {
            int bi = 0; for (int k = 1; k < HS; k++) if (h[k] > h[bi]) bi = k;
            W3K[(size_t)cl * (size_t)K3 + w] = (uint32_t)v[bi];
            h[bi] = -1;
        }
    }
    free(hv); free(hc); free(cnt);
}

static int triple_simd(uint32_t *Q, uint32_t *sol, int maxs, long *ncand) {
    uint64_t b3 = b3_of(Q); int ns = 0; const uint64_t Ng = NN / 5;
    const uint32_t *Wt = W3; int Kt = K3N;
    if (DKLB) { Wt = W3K + (size_t)dklasse(Q) * (size_t)W3K_K; Kt = W3K_K; }
    uint32_t cand[5 * K3MAX + 4] __attribute__((aligned(16))); int nc = 0;
    for (int w = 0; w < Kt; w++) {
        uint64_t c = mdn(-(int64_t)b3 - (int64_t)Wt[w]);
        if (c % 5) continue;
        uint64_t x0 = ((c / 5) % Ng) * lam3r % Ng;
        for (uint64_t kk = 0; kk < 5; kk++) cand[nc++] = (uint32_t)(x0 + kk * Ng);
    }
    *ncand += nc;
    if (nc == 0) return 0;
    tri_t T; tri_init(&T, Q);
    const v128_t A1v = v_set1(T.A1), Q9v = v_set1(T.Q9), C14v = v_set1(T.C14),
                 K22v = v_set1(T.K22q), Q15v = v_set1(T.Q15), one = v_set1(1), zero = v_zero();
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
                uint32_t xs = cand[k + l];
                if (k + l >= nc) continue;
                int dup = 0;
                for (int q = 0; q < ns; q++) if (sol[q] == xs) dup = 1;
                if (!dup && ns < maxs) sol[ns++] = xs;
            }
        }
    }
    return ns;
}

static int triple_neu(uint32_t *Q, uint32_t *sol, int maxs, long *ncand) {
    uint64_t b3 = b3_of(Q); int ns = 0; const uint64_t Ng = NN / 5;
    const uint32_t *Wt = W3; int Kt = K3N;
    if (DKLB) { Wt = W3K + (size_t)dklasse(Q) * (size_t)W3K_K; Kt = W3K_K; }
    for (int w = 0; w < Kt; w++) {
        uint64_t c = mdn(-(int64_t)b3 - (int64_t)Wt[w]);
        if (c % 5) continue;
        uint64_t x0 = ((c / 5) % Ng) * lam3r % Ng;
        for (uint64_t kk = 0; kk < 5; kk++) {
            uint32_t x = (uint32_t)(x0 + kk * Ng); (*ncand)++;
            Q[IDX(10)] = x; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q);
            if (f_C22(Q) != 0) continue;
            int dup = 0; for (int k = 0; k < ns; k++) if (sol[k] == x) dup = 1;
            if (!dup && ns < maxs) sol[ns++] = x;
        }
    }
    return ns;
}

/* ---------------- Output, verification & self-tests ---------------- */
static pthread_mutex_t io_mtx = PTHREAD_MUTEX_INITIALIZER;

static void msg_from_q(const uint32_t *Q, uint32_t *M) {
    for (int gi = 0; gi < 16; gi++)
        M[gi] = rr(Q[IDX(gi)] - Q[IDX(gi - 1)], SH[gi]) - Q[IDX(gi - 4)] - FF(Q[IDX(gi - 1)], Q[IDX(gi - 2)], Q[IDX(gi - 3)]) - KT[gi];
}
static int gegenprobe(const uint32_t *Q) {
    uint32_t M[16], Qm[80];
    msg_from_q(Q, M);
    md5_q(M, 33, Qm);
    for (int r2 = 0; r2 < 33; r2++) if (Qm[IDX(r2)] != Q[IDX(r2)]) return r2;
    return -1;
}
/* Independent check of all C16..C32 window equations (returns bitmask of failures; C18 is bit 2) */
static uint32_t check_c16_32_mask(const uint32_t *Q) {
    uint32_t bad = 0;
    uint32_t W[33];
    for (int t = 0; t < 33; t++) {
        uint32_t f = t < 16 ? FF(Q[IDX(t - 1)], Q[IDX(t - 2)], Q[IDX(t - 3)])
                   : t < 32 ? GG(Q[IDX(t - 1)], Q[IDX(t - 2)], Q[IDX(t - 3)])
                            : HH(Q[IDX(t - 1)], Q[IDX(t - 2)], Q[IDX(t - 3)]);
        W[t] = rr(Q[IDX(t)] - Q[IDX(t - 1)], SH[t]) - Q[IDX(t - 4)] - f - KT[t];
    }
    for (int t = 16; t < 33; t++) {
        if (W[t] != W[partner(t)]) bad |= 1u << (t - 16);
    }
    return bad;
}

typedef struct { char *p; size_t n, cap; } sbuf_t;
static void sb_printf(sbuf_t *b, const char *fmt, ...) __attribute__((format(printf, 2, 3)));
static void sb_printf(sbuf_t *b, const char *fmt, ...) {
    if (b->cap - b->n < 256) { b->cap = b->cap * 2 + 4096; b->p = realloc(b->p, b->cap); }
    va_list ap; va_start(ap, fmt);
    int k = vsnprintf(b->p + b->n, b->cap - b->n, fmt, ap);
    va_end(ap); b->n += (size_t)k;
}

static void print_hit(const uint32_t *Q, const char *tag) {
    uint32_t M[16]; msg_from_q(Q, M); int fd = gegenprobe(Q);
    pthread_mutex_lock(&io_mtx);
    printf("TREFFER %s block=", tag);
    for (int gi = 0; gi < 16; gi++) for (int bb = 0; bb < 4; bb++) printf("%02x", (M[gi] >> (8 * bb)) & 0xff);
    uint32_t z[4] = {T29, T32, T31, T30};
    printf(" md5_q-Abweichung=%d ziel_le=", fd);
    for (int k = 0; k < 4; k++) for (int bb = 0; bb < 4; bb++) printf("%02x", (z[k] >> (8 * bb)) & 0xff);
    printf("\n"); fflush(stdout);
    pthread_mutex_unlock(&io_mtx);
}

/* ---------------- Initialization ---------------- */
static uint32_t k1g, c32g;
static void at_bauen(void);
static void init_all(int KR) {
    update_target_consts();
    build_tr(); init_lam3(); at_bauen();
    lam4 = mdn((int64_t)pwr(8) - (int64_t)pwr(14) - (int64_t)pwr(20) - (int64_t)pwr(22));
    { int64_t x, y; eg((int64_t)lam4, (int64_t)NN, &x, &y); lam4i = x >= 0 ? fo((uint64_t)x) : NN - fo((uint64_t)(-x)); }
    build_w4(KR);
    uint32_t Q[80]; memset(Q, 0, sizeof Q); c32g = 0u - f_Q15(Q); k1g = 1u - c32g;
}
static void q_init(uint32_t *Q) {
    memset(Q, 0, 80 * sizeof(uint32_t));
    for (int k = 0; k < 4; k++) Q[IDX(-4 + k)] = IVW[k];
    Q[IDX(29)] = T29; Q[IDX(30)] = T30; Q[IDX(31)] = T31; Q[IDX(32)] = T32;
    Q[IDX(11)] = 0; Q[IDX(12)] = Q[IDX(13)] = 0xFFFFFFFFu;
    Q[IDX(19)] = Q[IDX(20)] = Q[IDX(22)] = Q[IDX(23)] = Q[IDX(25)] = Q[IDX(26)] = 0xFFFFFFFFu;
    Q[IDX(28)] = T29;
}

typedef struct {
    long q17, acc, blk, tri, hit, bad, chk, reach, guesses, leaves, tcand, units, c16_32_bad;
    unsigned long long cy[5];
    uint64_t fp;
    long bitc[32], lowz[33], highz[33];
} stat_t;

static void stat_add(stat_t *a, const stat_t *b) {
    a->q17 += b->q17; a->acc += b->acc; a->blk += b->blk; a->tri += b->tri;
    a->hit += b->hit; a->bad += b->bad; a->chk += b->chk; a->reach += b->reach;
    a->guesses += b->guesses; a->leaves += b->leaves; a->tcand += b->tcand;
    a->units += b->units; a->c16_32_bad += b->c16_32_bad; a->fp ^= b->fp;
    for (int i = 0; i < 32; i++) a->bitc[i] += b->bitc[i];
    for (int i = 0; i < 33; i++) { a->lowz[i] += b->lowz[i]; a->highz[i] += b->highz[i]; }
    for (int i = 0; i < 5; i++) a->cy[i] += b->cy[i];
}

/* ---------------- Leaf / DFS / Production pipeline ---------------- */
typedef struct {
    uint32_t Q0, top, KQ0; int W0, KR, TRI;
    uint32_t *Q; stat_t *st; long leaves, variants; uint64_t fp_sum, fp_xor;
    int nurzaehlen; int simdfilter; uint64_t unit;
    int oben;
    uint16_t *alive[33];
    long nodes;
    int tid;
} ctx_t;

static uint32_t kq0_of(uint32_t Q0) {
    uint32_t Q[80]; q_init(Q); Q[IDX(0)] = Q0; Q[IDX(15)] = Q[IDX(17)] = Q[IDX(18)] = 0;
    return f_C19(Q) + 2u;
}

typedef struct { uint32_t Q2, Q3, Q4, Q5, Q15, C6, C7; } blatt_t;
static inline uint32_t q6_of(const blatt_t *B, uint32_t q17) { return B->Q5 + rl32(B->C6 + rl32(q17 - B->Q15, 23), 17); }
static inline uint32_t q7_of(const blatt_t *B, uint32_t q6) { return q6 + rl32(B->C7 + FF(q6, B->Q5, B->Q4), 22); }
static void blatt_init(uint32_t *Q, blatt_t *B) {
    Q[IDX(15)] = f_Q15(Q); Q[IDX(16)] = Q[IDX(15)];
    Q[IDX(1)] = f_Q1(Q); Q[IDX(2)] = f_Q2(Q); Q[IDX(3)] = f_Q3(Q); Q[IDX(4)] = f_Q4(Q); Q[IDX(5)] = f_Q5(Q);
    B->Q2 = Q[IDX(2)]; B->Q3 = Q[IDX(3)]; B->Q4 = Q[IDX(4)]; B->Q5 = Q[IDX(5)]; B->Q15 = Q[IDX(15)];
    uint32_t s17 = Q[IDX(17)]; Q[IDX(17)] = B->Q15; uint32_t q6z = f_Q6(Q); Q[IDX(17)] = s17;
    B->C6 = rr(q6z - B->Q5, 17);
    uint32_t s6 = Q[IDX(6)]; Q[IDX(6)] = 0; uint32_t q7z = f_Q7(Q); Q[IDX(6)] = s6;
    B->C7 = rr(q7z, 22) - B->Q4;
}

static long blatt_selbsttest(long n, uint64_t t) {
    long bad = 0; uint32_t Q[80]; q_init(Q);
    for (long i = 0; i < n; i++) {
        Q[IDX(0)] = (uint32_t)(t = mix64(t)); Q[IDX(17)] = (uint32_t)(t = mix64(t)); Q[IDX(18)] = (uint32_t)(t = mix64(t));
        blatt_t B; blatt_init(Q, &B);
        uint32_t q17 = Q[IDX(17)] ^ ((uint32_t)(t = mix64(t)) & Q[IDX(18)]);
        Q[IDX(17)] = q17; uint32_t g6 = f_Q6(Q); Q[IDX(6)] = g6; uint32_t g7 = f_Q7(Q);
        uint32_t h6 = q6_of(&B, q17), h7 = q7_of(&B, h6);
        uint32_t s15 = f_Q15(Q), s5 = f_Q5(Q);
        if (g6 != h6 || g7 != h7 || s15 != B.Q15 || s5 != B.Q5) bad++;
        uint32_t Qc[80]; memcpy(Qc, Q, sizeof Qc); Qc[IDX(15)] = 0; Qc[IDX(17)] = 0; uint32_t kk = f_C19(Qc) + 2u;
        if (kk != kq0_of(Q[IDX(0)]) - rl32(Q[IDX(18)], 12)) bad++;
        for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(t = mix64(t));
        Q[IDX(24)] = (uint32_t)(t = mix64(t)); Q[IDX(15)] = (uint32_t)(t = mix64(t));
        Q[IDX(10)] = Q[IDX(9)]; uint32_t a1 = rr(f_Q21(Q) + 1u, 9);
        if (a1 != 0x0244b8a1u - Q[IDX(6)] + Q[IDX(17)] - FF(Q[IDX(9)], Q[IDX(8)], Q[IDX(7)])) bad++;
        Q[IDX(21)] = (uint32_t)(t = mix64(t)); Q[IDX(10)] = Q[IDX(21)] + Q[IDX(24)] + rl32(Q[IDX(24)], 23);
        if (rr(f_Q14(Q) + 1u, 17) != 0xe3423bb6u) bad++;
        uint32_t s18 = Q[IDX(18)]; Q[IDX(18)] = 0; Q[IDX(21)] = 0; Q[IDX(14)] = Q[IDX(15)];
        if (f_C22(Q) != 0x7112219eu) bad++;
        Q[IDX(18)] = s18;
    }
    return bad;
}

static long tri_selbsttest(long n, uint64_t t) {
    long bad = 0; uint32_t Q[80]; q_init(Q);
    for (long i = 0; i < n; i++) {
        for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(t = mix64(t));
        Q[IDX(15)] = (uint32_t)(t = mix64(t)); Q[IDX(17)] = (uint32_t)(t = mix64(t));
        Q[IDX(18)] = (uint32_t)(t = mix64(t)); Q[IDX(24)] = (uint32_t)(t = mix64(t));
        uint32_t x = (uint32_t)(t = mix64(t));
        Q[IDX(10)] = x; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q);
        tri_t T; tri_init(&T, Q);
        if (tri_c22(&T, x) != f_C22(Q)) bad++;
    }
    return bad;
}

static inline int trans(int s, int q, int v, int k1j, int kq, int rj, int *ns, int *frei) {
    int c1 = s % 2, c2 = (s / 2) % 3, bb = s / 6;
    int kkj = kq ^ rj ^ bb, nbb = ((!kq) & (rj | bb)) | (rj & bb);
    int o = v | q, no = !o, q15 = no ^ k1j ^ c1, nc1 = (no & k1j) | (no & c1) | (k1j & c1);
    int m = q15 ? q : v, sum = kkj + (!q15) + (!m) + c2;
    if (sum & 1) return 0;
    *ns = nc1 + 2 * (sum >> 1) + 6 * nbb; *frei = q && q15; return 1;
}
static inline int ax_nb(int j) { int a = j < 12 ? j : 12; int b = 32 - j; return a < b ? a : b; }
static inline int ax_sh(int j) { return j > 12 ? j - 12 : 0; }
static inline uint32_t ax_idx(int j, uint32_t q18) { return (q18 >> ax_sh(j)) & ((1u << ax_nb(j)) - 1); }

static uint16_t AT[8][2][4096];
static void at_bauen(void) {
    for (int ctx = 0; ctx < 8; ctx++) for (int q = 0; q < 2; q++) {
        uint16_t tr[12];
        for (int st = 0; st < 12; st++) {
            tr[st] = 0;
            for (int v = 0; v < 2; v++) {
                int ns, fr;
                if (trans(st, q, v, ctx & 1, (ctx >> 1) & 1, (ctx >> 2) & 1, &ns, &fr)) tr[st] |= (uint16_t)(1 << ns);
            }
        }
        for (int nxt = 0; nxt < 4096; nxt++) {
            uint16_t m = 0;
            for (int st = 0; st < 12; st++) if (tr[st] & nxt) m |= (uint16_t)(1 << st);
            AT[ctx][q][nxt] = m;
        }
    }
}

static void alive_bauen(ctx_t *C) {
    if (!C->alive[0]) {
        size_t tot = 0; for (int j = 0; j <= 32; j++) tot += (size_t)1 << ax_nb(j);
        uint16_t *buf = xaligned_alloc(64, tot * sizeof(uint16_t));
        size_t off = 0;
        for (int j = 0; j <= 32; j++) { C->alive[j] = buf + off; off += (size_t)1 << ax_nb(j); }
    }
    C->alive[32][0] = 0xFFF;
    for (int j = 31; j >= (C->oben == 2 ? 0 : 20); j--) {
        int k1j = (k1g >> j) & 1, kq = (C->KQ0 >> j) & 1;
        int nx = 1 << ax_nb(j);
        int qlo = 0; if (j >= 20) qlo = (C->top >> j) & 1;
        const uint16_t *nx1 = C->alive[j + 1]; uint16_t *cur = C->alive[j];
        if (j < 12) {
            int rj = (C->top >> (j + 20)) & 1;
            const uint16_t *a0 = AT[k1j + 2 * kq + 4 * rj][0], *a1 = AT[k1j + 2 * kq + 4 * rj][1];
            for (int x = 0; x < nx; x++) cur[x] = a0[nx1[x]] | a1[nx1[x | (1 << j)]];
        } else if (j < 20) {
            for (int x = 0; x < nx; x++) {
                int rj = x & 1;
                const uint16_t *a0 = AT[k1j + 2 * kq + 4 * rj][0], *a1 = AT[k1j + 2 * kq + 4 * rj][1];
                cur[x] = a0[nx1[x >> 1]] | a1[nx1[(x >> 1) | (1 << 11)]];
            }
        } else {
            for (int x = 0; x < nx; x++) {
                int rj = x & 1;
                cur[x] = AT[k1j + 2 * kq + 4 * rj][qlo][nx1[x >> 1]];
            }
        }
    }
}

static void blatt(ctx_t *C, uint32_t q18, uint32_t q17, uint32_t f17);
static void dfs(ctx_t *C, int j, int c1, int c2, int bb, uint32_t q18, uint32_t q17, uint32_t f17) {
    C->nodes++;
    if (j == 32) { blatt(C, q18, q17, f17); return; }
    if (C->oben && (j >= 20 || C->oben == 2)) {
        int st = c1 + 2 * c2 + 6 * bb;
        if (!((C->alive[j][ax_idx(j, q18)] >> st) & 1)) return;
    }
    int k1j = (k1g >> j) & 1, kq = (C->KQ0 >> j) & 1;
    int rj = j < 12 ? (C->top >> (j + 20)) & 1 : (q18 >> (j - 12)) & 1;
    int kkj = kq ^ rj ^ bb, nbb = ((!kq) & (rj | bb)) | (rj & bb);
    int qlo = 0, qhi = 1; if (j >= 20) qlo = qhi = (C->top >> j) & 1;
    for (int q = qlo; q <= qhi; q++) for (int v = 0; v < 2; v++) {
        int o = v | q, no = !o, q15 = no ^ k1j ^ c1, nc1 = (no & k1j) | (no & c1) | (k1j & c1);
        int m = q15 ? q : v, sum = kkj + (!q15) + (!m) + c2;
        if (sum & 1) continue;
        if (q && q15) { if (v) continue; dfs(C, j + 1, nc1, sum >> 1, nbb, q18 | (1u << j), q17, f17 | (1u << j)); }
        else dfs(C, j + 1, nc1, sum >> 1, nbb, q18 | ((uint32_t)q << j), q17 | ((uint32_t)v << j), f17);
    }
}

static void fall(ctx_t *C, uint32_t q17, uint32_t Q6, uint32_t Q7) {
    uint32_t *Q = C->Q; stat_t *st = C->st;
    uint64_t c0 = PROF_ON ? read_ticks() : 0, c1;
    st->acc++; Q[IDX(17)] = q17; Q[IDX(6)] = Q6; Q[IDX(7)] = Q7;
    const tab_t *T = &TAB0;
    if (KLB) {
        uint32_t k27 = 2u - KT[27] + Q[IDX(4)] + FF(Q7, Q6, Q[IDX(5)]) + KT[8];
        T = &TABK[klasse(k27, Q7, Q[IDX(5)])];
    }
    wurzel_t roots[64];
    int nr = BLOCK_BASIS ? block_basis_t(Q[IDX(4)], Q[IDX(5)], Q6, Q7, C->KR, roots, 64, &st->guesses, T)
                         : (ACHT ? block_simd8_t(Q[IDX(4)], Q[IDX(5)], Q6, Q7, C->KR, roots, 64, &st->guesses, T)
                                 : block_simd_t(Q[IDX(4)], Q[IDX(5)], Q6, Q7, C->KR, roots, 64, &st->guesses, T));
    if (PROF_ON) { c1 = read_ticks(); st->cy[3] += c1 - c0; c0 = c1; }
    for (int ri = 0; ri < nr; ri++) {
        st->blk++; Q[IDX(27)] = roots[ri].u; Q[IDX(8)] = roots[ri].q8; Q[IDX(9)] = roots[ri].q9; Q[IDX(24)] = roots[ri].q24;
        uint32_t sol[64];
        int ns = C->TRI ? (TRI_SIMD ? triple_simd(Q, sol, 64, &st->tcand) : triple_neu(Q, sol, 64, &st->tcand))
                        : triple_basis(Q, mix64(C->unit ^ q17), sol, 64);
        for (int si = 0; si < ns; si++) {
            Q[IDX(10)] = sol[si]; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q); st->tri++;
            st->fp ^= mix64(mix64(((uint64_t)Q[IDX(17)] << 32) | Q[IDX(18)]) ^ (((uint64_t)Q[IDX(27)] << 32) | Q[IDX(10)]));
            if (st->chk < 3) {
                int fd = gegenprobe(Q);
                uint32_t c18 = f_C18(Q);
                if ((c18 == 0 && fd != -1) || (c18 != 0 && fd != 18)) st->bad++;
                uint32_t mask = check_c16_32_mask(Q);
                if ((mask & ~(1u << 2)) != 0) st->c16_32_bad++;
                if (st->chk == 0 && C->tid == 0) {
                    uint32_t M[16], Qm[80]; msg_from_q(Q, M); md5_q(M, 33, Qm);
                    pthread_mutex_lock(&io_mtx);
                    printf("PROBE block=");
                    for (int gi = 0; gi < 16; gi++) for (int bb = 0; bb < 4; bb++) printf("%02x", (M[gi] >> (8 * bb)) & 0xff);
                    uint32_t z[4] = {Qm[IDX(29)], Qm[IDX(32)], Qm[IDX(31)], Qm[IDX(30)]};
                    printf(" md5_q_zustand_le=");
                    for (int k = 0; k < 4; k++) for (int bb = 0; bb < 4; bb++) printf("%02x", (z[k] >> (8 * bb)) & 0xff);
                    printf(" md5_q-Abweichung=%d c16_32_mask=%05x\n", fd, mask);
                    fflush(stdout);
                    pthread_mutex_unlock(&io_mtx);
                }
                st->chk++;
            }
            uint32_t c18 = f_C18(Q);
            if (C18STAT) {
                for (int i = 0; i < 32; i++) st->bitc[i] += (c18 >> i) & 1;
                st->lowz[c18 ? __builtin_ctz(c18) : 32]++;
                st->highz[c18 ? __builtin_clz(c18) : 32]++;
            }
            if (__builtin_expect(c18 == 0, 0)) {
                st->hit++; print_hit(Q, "lauf");
                if (STOPP_TREFFER) __atomic_store_n(&STOP, 1, __ATOMIC_RELAXED);
            }
        }
    }
    if (PROF_ON) { c1 = read_ticks(); st->cy[4] += c1 - c0; }
}

static void blatt(ctx_t *C, uint32_t q18, uint32_t q17, uint32_t f17) {
    C->leaves++; long nvar = 1l << __builtin_popcount(f17); C->variants += nvar;
    if (C->nurzaehlen) {
        uint32_t sub = 0;
        do { uint64_t h = mix64(((uint64_t)(q17 | sub) << 32) | q18); C->fp_sum += h; C->fp_xor ^= h; sub = (sub - f17) & f17; } while (sub);
        return;
    }
    uint64_t c0 = PROF_ON ? read_ticks() : 0;
    uint32_t *Q = C->Q; Q[IDX(0)] = C->Q0; Q[IDX(18)] = q18; Q[IDX(17)] = q17;
    blatt_t B; blatt_init(Q, &B); C->st->q17 += nvar;
    int W0 = C->W0; int nf = __builtin_popcount(f17);
    if (!C->simdfilter || nf < 2) {
        uint32_t sub = 0;
        do {
            uint32_t q = q17 | sub; uint32_t Q6 = q6_of(&B, q), Q7 = q7_of(&B, Q6);
            if (__builtin_popcount(Q6 ^ Q7) <= W0) {
                if (PROF_ON) C->st->cy[2] += read_ticks() - c0;
                fall(C, q, Q6, Q7);
                if (PROF_ON) c0 = read_ticks();
            }
            sub = (sub - f17) & f17;
        } while (sub);
    } else {
        int f0 = __builtin_ctz(f17); uint32_t fr = f17 & (f17 - 1);
        int f1 = __builtin_ctz(fr); uint32_t fh = fr & (fr - 1);
        const v128_t lane = v_set4((1u << f0) | (1u << f1), 1u << f1, 1u << f0, 0);
        const v128_t Q15v = v_set1(B.Q15), C6v = v_set1(B.C6), Q5v = v_set1(B.Q5), Q4v = v_set1(B.Q4);
        const v128_t M45 = v_set1(B.Q5 ^ B.Q4), C7v = v_set1(B.C7), Wv = v_set1((uint32_t)W0);
        uint32_t sub = 0;
        do {
            v128_t q = v_or(v_set1(q17 | sub), lane);
            v128_t x = v_sub(q, Q15v); x = V_ROTL(x, 23); x = v_add(x, C6v);
            x = V_ROTL(x, 17); v128_t q6 = v_add(x, Q5v);
            v128_t y = v_add(v_xor(Q4v, v_and(q6, M45)), C7v); y = V_ROTL(y, 22);
            v128_t q7 = v_add(q6, y); v128_t d = v_xor(q6, q7);
            v128_t pc = v_popcnt32(d);
#if USE_NEON
            v128_t hit = v_le_u32(pc, Wv);
            int any = v_any(hit);
#else
            v128_t hit = _mm_cmpgt_epi32(pc, Wv);
            int m_inv = v_mask(hit) ^ 0xF;
            int any = m_inv != 0;
#endif
            if (__builtin_expect(any, 0)) {
#if USE_NEON
                int m = v_mask(hit);
#else
                int m = m_inv;
#endif
                uint32_t a6[4], a7[4], aq[4];
                v_store(a6, q6); v_store(a7, q7); v_store(aq, q);
                if (PROF_ON) C->st->cy[2] += read_ticks() - c0;
                for (int l = 0; l < 4; l++) if ((m >> l) & 1) fall(C, aq[l], a6[l], a7[l]);
                if (PROF_ON) c0 = read_ticks();
            }
            sub = (sub - fh) & fh;
        } while (sub);
    }
    if (PROF_ON) C->st->cy[2] += read_ticks() - c0;
}

static void einheit(ctx_t *C, uint64_t seed, uint64_t i) {
    uint64_t h = mix64(mix64(seed) ^ (0xA5A5A5A5ull + i));
    C->Q0 = (uint32_t)h; C->top = (uint32_t)(h >> 32) & 0xFFF00000u;
    C->KQ0 = kq0_of(C->Q0); C->unit = h;
    uint64_t c0 = PROF_ON ? read_ticks() : 0;
    if (C->oben) alive_bauen(C);
    long l0 = C->leaves;
    dfs(C, 0, 0, 0, 0, 0, 0, 0);
    if (C->st) {
        C->st->leaves += C->leaves - l0;
        C->st->units++;
        C->st->reach += C->nodes;
        C->nodes = 0;
        if (PROF_ON) C->st->cy[0] += read_ticks() - c0;
    }
}

/* ---------------- Target parsing helper ---------------- */
static int parse_target_hex(const char *hex) {
    if (strlen(hex) != 32) return 0;
    uint8_t b[16];
    for (int i = 0; i < 16; i++) {
        unsigned v;
        if (sscanf(hex + 2 * i, "%2x", &v) != 1) return 0;
        b[i] = (uint8_t)v;
    }
    uint32_t w[4];
    for (int k = 0; k < 4; k++)
        w[k] = (uint32_t)b[4*k] | ((uint32_t)b[4*k+1] << 8) | ((uint32_t)b[4*k+2] << 16) | ((uint32_t)b[4*k+3] << 24);
    /* state_le = (A, B, C, D) = (Q29, Q32, Q31, Q30) */
    T29 = w[0]; T32 = w[1]; T31 = w[2]; T30 = w[3];
    return 1;
}

static int get_threads(void) {
    if (NUM_THREADS > 0) return NUM_THREADS;
    const char *e = getenv("THREADS");
    if (!e) e = getenv("OMP_NUM_THREADS");
    if (e && atoi(e) > 0) return atoi(e);
    long n = sysconf(_SC_NPROCESSORS_ONLN);
    return n > 0 ? (int)n : 1;
}

/* ---------------- Mode: lauf ---------------- */
typedef struct {
    int tid, nth;
    uint64_t seed, u0, un;
    int W0, KR, K3, TRI, SIMDF, OBEN;
    double tlim, prog, t0;
    long *next_unit;
    uint64_t *tlast_ns;
    stat_t *tst;
    pthread_mutex_t *prog_mtx;
} lauf_arg_t;

static void *lauf_worker(void *arg) {
    lauf_arg_t *A = (lauf_arg_t *)arg;
    stat_t *st = &A->tst[A->tid];
    uint32_t Q[80]; q_init(Q);
    ctx_t C; memset(&C, 0, sizeof C);
    C.W0 = A->W0; C.KR = A->KR; C.TRI = A->TRI; C.Q = Q; C.st = st;
    C.simdfilter = A->SIMDF; C.oben = A->OBEN; C.tid = A->tid;
    uint64_t prog_ns = A->prog > 0 ? (uint64_t)(A->prog * 1e9) : 0;
    for (;;) {
        if (__atomic_load_n(&STOP, __ATOMIC_RELAXED)) break;
        long my = __atomic_fetch_add(A->next_unit, 1, __ATOMIC_RELAXED);
        if (my >= (long)A->un) break;
        einheit(&C, A->seed, A->u0 + (uint64_t)my);
        uint64_t nns = now_ns();
        double now = 1e-9 * (double)nns;
        if (now - A->t0 >= A->tlim) __atomic_store_n(&STOP, 1, __ATOMIC_RELAXED);
        if (prog_ns > 0 && nns - __atomic_load_n(A->tlast_ns, __ATOMIC_RELAXED) >= prog_ns) {
            pthread_mutex_lock(A->prog_mtx);
            if (nns - *A->tlast_ns >= prog_ns) {
                *A->tlast_ns = nns;
                stat_t s2; memset(&s2, 0, sizeof s2);
                for (int k = 0; k < A->nth; k++) stat_add(&s2, &A->tst[k]);
                double el = now - A->t0;
                double rate = el > 0 ? (double)s2.tri / el : 0;
                pthread_mutex_lock(&io_mtx);
                printf("# Stand %.0fs: Einheiten %ld, Blaetter %ld, Q17 %ld, angenommen %ld, Blockwurzeln %ld, C18-Versuche %ld, Treffer %ld, Gegenprobe-Fehler %ld | %.0f C18-Versuche/s = %.0f je Kern/s -> Erwartung je Loesung %.1f min (%.2f Kern-h)\n",
                       el, s2.units, s2.leaves, s2.q17, s2.acc, s2.blk, s2.tri, s2.hit, s2.bad,
                       rate, rate / A->nth, rate > 0 ? 4294967296.0 / rate / 60.0 : 0.0,
                       rate > 0 ? 4294967296.0 / (rate / A->nth) / 3600.0 : 0.0);
                fflush(stdout);
                pthread_mutex_unlock(&io_mtx);
            }
            pthread_mutex_unlock(A->prog_mtx);
        }
    }
    if (C.alive[0]) free(C.alive[0]);
    return NULL;
}

static int mode_lauf(int argc, char **argv) {
    if (argc < 9) { fprintf(stderr, "lauf SEED EINHEIT_START EINHEIT_ANZAHL W0 K K3 ZEITLIMIT_s [PROGRESS_s]\n"); return 2; }
    uint64_t seed = strtoull(argv[2], 0, 10);
    uint64_t u0 = strtoull(argv[3], 0, 10), un = strtoull(argv[4], 0, 10);
    int W0 = atoi(argv[5]), KR = atoi(argv[6]), K3 = atoi(argv[7]);
    double tlim = atof(argv[8]), prog = argc > 9 ? atof(argv[9]) : 60.0;
    const char *zenv = getenv("ZIEL");
    if (zenv && *zenv) {
        if (!parse_target_hex(zenv)) { fprintf(stderr, "ungueltiges ZIEL=%s\n", zenv); return 2; }
    }
    STOPP_TREFFER = getenv("STOPP_BEI_TREFFER") ? atoi(getenv("STOPP_BEI_TREFFER")) : 0;
    BLOCK_BASIS = getenv("BLOCK") && !strcmp(getenv("BLOCK"), "basis");
    ACHT = getenv("ACHT") ? atoi(getenv("ACHT")) : 1;
    TRI_SIMD = getenv("DREIER_SIMD") ? atoi(getenv("DREIER_SIMD")) : 1;
    C18STAT = getenv("C18STAT") ? atoi(getenv("C18STAT")) : 0;
    PROF_ON = getenv("PROFIL") ? atoi(getenv("PROFIL")) : 0;
    int TRI = getenv("DREIER") && !strcmp(getenv("DREIER"), "basis") ? 0 : 1;
    int SIMDF = getenv("FILTER") && !strcmp(getenv("FILTER"), "skalar") ? 0 : 1;
    int OBEN = getenv("OBEN") ? atoi(getenv("OBEN")) : 2;
    RAUSCH_WURZEL = getenv("RAUSCH") && !strcmp(getenv("RAUSCH"), "basis") ? 0 : 1;
    int nth = get_threads();

    init_all(KR);
    if (TRI) build_w3(K3, 1);
    KLB = getenv("KLASSEN") ? atoi(getenv("KLASSEN")) : 2;
    int KLN = getenv("KLASSEN_N") ? atoi(getenv("KLASSEN_N")) : 600;
    DKLB = getenv("DKLASSEN") ? atoi(getenv("DKLASSEN")) : 2;
    long DKN = getenv("DKLASSEN_N") ? atol(getenv("DKLASSEN_N")) : 60000;
    if (DKLB && TRI) {
        double tb = now_sec(); build_w3k(K3, DKN, 0xD3E1u);
        printf("# Dreier-Klassentabellen: %d Bit je Groesse (Q9, A1, Q24, Q18, Q15), %d Klassen, %ld Stichproben je Klasse, K3 %d, %.2fs\n",
               DKLB, 1 << (5 * DKLB), DKN, K3, now_sec() - tb);
    }
    if (KLB) {
        double tb = now_sec(); build_tabk(KR, KLN, 0x5EEDu, nth);
        printf("# Klassentabellen: %d Bit je Groesse (k27, Q7, Q5), %d Klassen, %d Faelle x 200 je Klasse, %.2fs\n",
               KLB, 1 << (3 * KLB), KLN, now_sec() - tb);
    }
    long bad = blatt_selbsttest(20000, seed ^ 7) + tri_selbsttest(200000, seed ^ 11);
    if (bad) { printf("FEHLER: Selbsttest %ld Abweichungen, Abbruch\n", bad); return 1; }
    printf("# lauf: Ziel %08x %08x %08x %08x (Q29..Q32), Seed %llu, Einheiten %llu..%llu, W0 %d, K %d, K3 %d (%s), Rauschtabelle %s (Klassenbits %d), Dreier-Klassenbits %d, Block %s, Filter %s, SIMD %s, Zeitlimit %.0fs, Threads %d\n",
           T29, T30, T31, T32, (unsigned long long)seed, (unsigned long long)u0, (unsigned long long)(u0 + un - 1),
           W0, KR, K3, TRI ? "neu" : "basis", RAUSCH_WURZEL ? "wurzelbedingt" : "basis", KLB, DKLB,
           BLOCK_BASIS ? "basis" : (ACHT ? "simd8" : "simd4"), SIMDF ? "simd" : "skalar",
           USE_NEON ? "neon" : "sse4.1", tlim, nth);
    fflush(stdout);

    stat_t tot; memset(&tot, 0, sizeof tot);
    stat_t *tst = calloc((size_t)nth, sizeof(stat_t));
    long next_unit = 0;
    uint64_t tlast_ns = now_ns();
    double t0 = 1e-9 * (double)tlast_ns;
    pthread_mutex_t prog_mtx = PTHREAD_MUTEX_INITIALIZER;
    pthread_t *th = malloc((size_t)nth * sizeof(pthread_t));
    lauf_arg_t *args = malloc((size_t)nth * sizeof(lauf_arg_t));
    for (int i = 0; i < nth; i++) {
        args[i] = (lauf_arg_t){ i, nth, seed, u0, un, W0, KR, K3, TRI, SIMDF, OBEN, tlim, prog, t0, &next_unit, &tlast_ns, tst, &prog_mtx };
        pthread_create(&th[i], NULL, lauf_worker, &args[i]);
    }
    for (int i = 0; i < nth; i++) pthread_join(th[i], NULL);
    double dt = now_sec() - t0;
    for (int k = 0; k < nth; k++) stat_add(&tot, &tst[k]);
    long nxt_free = next_unit > (long)un ? (long)un : next_unit;
    printf("# Ende: %.2fs, Einheiten %ld (Start %llu, naechste freie %llu), Knoten %ld, Blaetter %ld, Q17 %ld (%.1f je Blatt), angenommen %ld (%.2e je Q17), Rateversuche %ld, Blockwurzeln %ld (%.3f je Fall), Dreier-Kandidaten %ld, C18-Versuche %ld (%.3f je Wurzel), Treffer %ld, Gegenprobe-Fehler %ld, C16_32_Fehler %ld, Fingerabdruck %016llx\n",
           dt, tot.units, (unsigned long long)u0, (unsigned long long)(u0 + (uint64_t)nxt_free), tot.reach, tot.leaves, tot.q17,
           (double)tot.q17 / (tot.leaves ? tot.leaves : 1), tot.acc, (double)tot.acc / (tot.q17 ? tot.q17 : 1),
           tot.guesses, tot.blk, (double)tot.blk / (tot.acc ? tot.acc : 1), tot.tcand, tot.tri,
           (double)tot.tri / (tot.blk ? tot.blk : 1), tot.hit, tot.bad, tot.c16_32_bad, (unsigned long long)tot.fp);
    double rate = (double)tot.tri / dt;
    printf("# Rate: %.0f C18-Versuche/s gesamt, %.0f je Kern/s -> Erwartung je Loesung %.2f Kern-h = %.1f min auf %d Kernen\n",
           rate, rate / nth, 4294967296.0 / (rate / nth) / 3600.0, 4294967296.0 / rate / 60.0, nth);
    free(th); free(args); free(tst);
    if (TABK) free(TABK);
    if (W3K) free(W3K);
    return (tot.bad || tot.c16_32_bad) ? 1 : 0;
}

/* ---------------- Mode: vergleich ---------------- */
typedef struct {
    int tid, nth, W0, KR, BB, DUMP, PROF;
    long nout;
    long *next_it;
    const uint32_t *A0, *A18;
    const uint64_t *AS;
    sbuf_t *bufs;
    stat_t *tst;
} vergl_arg_t;

static void *vergl_worker(void *arg) {
    vergl_arg_t *A = (vergl_arg_t *)arg;
    stat_t *st = &A->tst[A->tid];
    sbuf_t *sb = &A->bufs[A->tid];
    uint32_t Q[80]; q_init(Q);
    uint32_t *q17s = malloc(4u << 16);
    wurzel_t roots[64]; uint32_t sol[64];
    for (;;) {
        long base = __atomic_fetch_add(A->next_it, 1024, __ATOMIC_RELAXED);
        if (base >= A->nout) break;
        long end = base + 1024; if (end > A->nout) end = A->nout;
        for (long it = base; it < end; it++) {
            uint64_t c0 = A->PROF ? read_ticks() : 0, c1;
            Q[IDX(0)] = A->A0[it]; Q[IDX(18)] = A->A18[it];
            Q[IDX(15)] = 0; Q[IDX(17)] = 0; uint32_t KK = f_C19(Q) + 2u;
            if (!reach17(Q[IDX(18)], k1g, KK)) { if (A->PROF) st->cy[0] += read_ticks() - c0; continue; }
            st->reach++;
            if (A->PROF) { c1 = read_ticks(); st->cy[0] += c1 - c0; c0 = c1; }
            int nq = dp17(Q[IDX(18)], k1g, KK, q17s, 1 << 16); if (nq > (1 << 16)) nq = 1 << 16;
            if (A->PROF) { c1 = read_ticks(); st->cy[1] += c1 - c0; c0 = c1; }
            for (int qi = 0; qi < nq; qi++) {
                Q[IDX(17)] = q17s[qi]; st->q17++;
                Q[IDX(15)] = f_Q15(Q); Q[IDX(16)] = Q[IDX(15)];
                Q[IDX(1)] = f_Q1(Q); Q[IDX(2)] = f_Q2(Q); Q[IDX(3)] = f_Q3(Q);
                Q[IDX(4)] = f_Q4(Q); Q[IDX(5)] = f_Q5(Q); Q[IDX(6)] = f_Q6(Q); Q[IDX(7)] = f_Q7(Q);
                if (it < 2000 && f_C19(Q) != 0) st->bad++;
                uint32_t Q4 = Q[IDX(4)], Q5 = Q[IDX(5)], Q6 = Q[IDX(6)], Q7 = Q[IDX(7)];
                uint32_t D = Q7 ^ Q6;
                if (A->PROF) { c1 = read_ticks(); st->cy[2] += c1 - c0; c0 = c1; }
                if (__builtin_popcount(D) > A->W0) continue;
                st->acc++;
                int nr = A->BB ? block_basis(Q4, Q5, Q6, Q7, A->KR, roots, 64, &st->guesses)
                               : block_simd(Q4, Q5, Q6, Q7, A->KR, roots, 64, &st->guesses);
                if (A->PROF) { c1 = read_ticks(); st->cy[3] += c1 - c0; c0 = c1; }
                for (int ri = 0; ri < nr; ri++) {
                    st->blk++; Q[IDX(27)] = roots[ri].u; Q[IDX(8)] = roots[ri].q8;
                    Q[IDX(9)] = roots[ri].q9; Q[IDX(24)] = roots[ri].q24;
                    if (A->DUMP) sb_printf(sb, "B %ld %08x %08x\n", it, Q[IDX(17)], roots[ri].u);
                    int nsl = triple_basis(Q, A->AS[it], sol, 64);
                    for (int si = 0; si < nsl; si++) {
                        Q[IDX(10)] = sol[si]; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q); st->tri++;
                        if (A->DUMP) sb_printf(sb, "T %ld %08x %08x %08x\n", it, Q[IDX(17)], roots[ri].u, sol[si]);
                        if (st->chk < 5) {
                            int fd = gegenprobe(Q);
                            if (fd != 18 && fd != -1) st->bad += 1000000;
                            if ((check_c16_32_mask(Q) & ~(1u << 2)) != 0) st->c16_32_bad++;
                            st->chk++;
                        }
                        if (f_C18(Q) == 0) { st->hit++; print_hit(Q, "vergleich"); }
                    }
                }
                if (A->PROF) { c1 = read_ticks(); st->cy[4] += c1 - c0; c0 = c1; }
            }
        }
    }
    free(q17s);
    return NULL;
}

static int mode_vergleich(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "vergleich SEED AUSSEN W0 K\n"); return 2; }
    uint64_t s = strtoull(argv[2], 0, 10); long nout = atol(argv[3]); int W0 = atoi(argv[4]); int KR = atoi(argv[5]);
    int DUMP = getenv("DUMP") ? atoi(getenv("DUMP")) : 0, PROF = getenv("PROFIL") ? atoi(getenv("PROFIL")) : 0;
    int BB = getenv("BLOCK") && !strcmp(getenv("BLOCK"), "basis");
    init_all(KR);
    uint32_t *A0 = malloc(4 * (size_t)nout), *A18 = malloc(4 * (size_t)nout); uint64_t *AS = malloc(8 * (size_t)nout);
    for (long it = 0; it < nout; it++) { A0[it] = (uint32_t)(s = mix64(s)); A18[it] = (uint32_t)(s = mix64(s)); AS[it] = s; }
    int nth = get_threads();
    sbuf_t *bufs = calloc((size_t)nth, sizeof(sbuf_t));
    stat_t *tst = calloc((size_t)nth, sizeof(stat_t));
    long next_it = 0;
    pthread_t *th = malloc((size_t)nth * sizeof(pthread_t));
    vergl_arg_t *args = malloc((size_t)nth * sizeof(vergl_arg_t));
    double t0 = now_sec();
    for (int i = 0; i < nth; i++) {
        args[i] = (vergl_arg_t){ i, nth, W0, KR, BB, DUMP, PROF, nout, &next_it, A0, A18, AS, bufs, tst };
        pthread_create(&th[i], NULL, vergl_worker, &args[i]);
    }
    for (int i = 0; i < nth; i++) pthread_join(th[i], NULL);
    double dt = now_sec() - t0;
    stat_t tot; memset(&tot, 0, sizeof tot);
    for (int i = 0; i < nth; i++) {
        stat_add(&tot, &tst[i]);
        if (bufs[i].n) { fwrite(bufs[i].p, 1, bufs[i].n, stdout); free(bufs[i].p); }
    }
    printf("# erreichbar %ld (%.4f)\n", tot.reach, (double)tot.reach / (double)nout);
    printf("# aussen %ld, Q17 %ld (%.3f/aussen), angenommen %ld, Blockwurzeln %ld, Dreier %ld, C18-Treffer %ld, DP-Stichprobenfehler %ld, C16_32_Fehler %ld; Rateversuche %ld; Zeit %.3fs = %.1f ns/aussen (Threads %d, Block %s, SIMD %s)\n",
           nout, tot.q17, (double)tot.q17 / (double)nout, tot.acc, tot.blk, tot.tri, tot.hit, tot.bad, tot.c16_32_bad,
           tot.guesses, dt, 1e9 * dt / (double)nout, nth, BB ? "basis" : "simd", USE_NEON ? "neon" : "sse4.1");
    double per_sol = 4294967296.0 / (double)(tot.tri ? tot.tri : 1) * dt * nth;
    printf("# hochgerechnet: %.3g Kern-s je Loesung = %.1f Kern-h (2^32/Dreier x Zeit x Threads)\n", per_sol, per_sol / 3600.0);
    free(A0); free(A18); free(AS); free(bufs); free(tst); free(th); free(args);
    return (tot.bad || tot.c16_32_bad) ? 1 : 0;
}

/* ---------------- Mode: blockbench ---------------- */
static int mode_blockbench(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "blockbench WT K NINST [basis]\n"); return 2; }
    int wt = atoi(argv[2]), KR = atoi(argv[3]); long ninst = atol(argv[4]);
    int BB = argc > 5 && !strcmp(argv[5], "basis");
    init_all(KR);
    uint64_t t = 12345 + (uint64_t)wt * 1000 + (uint64_t)KR;
    wurzel_t roots[64]; long ng = 0, nr = 0;
    int acht = getenv("ACHT") ? atoi(getenv("ACHT")) : 1;
    double dt = 0;
    for (long i = 0; i < ninst; i++) {
        uint32_t Q4 = (uint32_t)(t = mix64(t)), Q5 = (uint32_t)(t = mix64(t)),
                 Q6 = (uint32_t)(t = mix64(t)), D = 0;
        while (__builtin_popcount(D) < wt) D |= 1u << ((t = mix64(t)) & 31);
        uint32_t Q7 = Q6 ^ D;
        double t0 = now_sec();
        nr += BB ? block_basis(Q4, Q5, Q6, Q7, KR, roots, 64, &ng)
                 : (acht ? block_simd8_t(Q4, Q5, Q6, Q7, KR, roots, 64, &ng, &TAB0)
                         : block_simd(Q4, Q5, Q6, Q7, KR, roots, 64, &ng));
        dt += now_sec() - t0;
    }
    printf("blockbench wt %d K %d %s (%s): %ld Faelle, Wurzeln %ld (%.3f/Fall), Zeit %.3fs, ns je G %.2f, ns je Kandidat %.3f, ns je Fall %.0f\n",
           wt, KR, BB ? "basis" : (acht ? "simd8" : "simd4"), USE_NEON ? "neon" : "sse4.1",
           ninst, nr, (double)nr / (double)ninst, dt, 1e9 * dt / (double)ng, 1e9 * dt / (double)ng / KR, 1e9 * dt / (double)ninst);
    return 0;
}

/* ---------------- Mode: selftest ---------------- */
static int mode_selftest(int argc, char **argv) {
    (void)argc; (void)argv;
    init_all(16);
    long bad = blatt_selbsttest(200000, 12345) + tri_selbsttest(500000, 67890);
    /* Differential test: block_basis vs block_simd4 vs block_simd8 on 2000 random wt<=8 instances */
    uint64_t t = 987654321ull;
    long blk_diff = 0, tri_diff = 0, tot_roots = 0, tot_tri = 0;
    RAUSCH_WURZEL = 1; build_w4(16);
    for (int i = 0; i < 2000; i++) {
        uint32_t Q4 = (uint32_t)(t = mix64(t)), Q5 = (uint32_t)(t = mix64(t)),
                 Q6 = (uint32_t)(t = mix64(t)), D = 0;
        int wt = (int)(t % 9);
        while (__builtin_popcount(D) < wt) D |= 1u << ((t = mix64(t)) & 31);
        uint32_t Q7 = Q6 ^ D;
        wurzel_t r0[64], r4[64], r8[64];
        long g0 = 0, g4 = 0, g8 = 0;
        int n0 = block_basis_t(Q4, Q5, Q6, Q7, 16, r0, 64, &g0, &TAB0);
        int n4 = block_simd_t(Q4, Q5, Q6, Q7, 16, r4, 64, &g4, &TAB0);
        int n8 = block_simd8_t(Q4, Q5, Q6, Q7, 16, r8, 64, &g8, &TAB0);
        tot_roots += n0;
        if (n0 != n4 || n0 != n8 || g0 != g4 || g0 != g8) blk_diff++;
        else {
            for (int a = 0; a < n0; a++) {
                int f4 = 0, f8 = 0;
                for (int b = 0; b < n4; b++) if (r4[b].u == r0[a].u && r4[b].q8 == r0[a].q8 && r4[b].q9 == r0[a].q9 && r4[b].q24 == r0[a].q24) f4 = 1;
                for (int b = 0; b < n8; b++) if (r8[b].u == r0[a].u && r8[b].q8 == r0[a].q8 && r8[b].q9 == r0[a].q9 && r8[b].q24 == r0[a].q24) f8 = 1;
                if (!f4 || !f8) blk_diff++;
            }
        }
    }
    build_w3(64, 1);
    uint32_t Q[80]; q_init(Q);
    for (int i = 0; i < 5000; i++) {
        for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(t = mix64(t));
        Q[IDX(15)] = (uint32_t)(t = mix64(t)); Q[IDX(17)] = (uint32_t)(t = mix64(t));
        Q[IDX(18)] = (uint32_t)(t = mix64(t)); Q[IDX(24)] = (uint32_t)(t = mix64(t));
        uint32_t s0[64], s1[64]; long c0 = 0, c1 = 0;
        int n0 = triple_neu(Q, s0, 64, &c0);
        int n1 = triple_simd(Q, s1, 64, &c1);
        tot_tri += n0;
        if (n0 != n1 || c0 != c1) tri_diff++;
        else for (int a = 0; a < n0; a++) if (s0[a] != s1[a]) tri_diff++;
    }
    printf("selftest (%s): blatt/tri_bad=%ld blk_diff=%ld (%ld roots) tri_diff=%ld (%ld sols)\n",
           USE_NEON ? "ARM64 NEON" : "x86_64 SSE4.1", bad, blk_diff, tot_roots, tri_diff, tot_tri);
    return (bad || blk_diff || tri_diff) ? 1 : 0;
}

int main(int argc, char **argv) {
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--threads") && i + 1 < argc) {
            NUM_THREADS = atoi(argv[i + 1]);
            memmove(&argv[i], &argv[i + 2], (size_t)(argc - i - 1) * sizeof(char *));
            argc -= 2; i--;
        } else if (!strcmp(argv[i], "--target") && i + 1 < argc) {
            if (!parse_target_hex(argv[i + 1])) { fprintf(stderr, "invalid --target\n"); return 2; }
            memmove(&argv[i], &argv[i + 2], (size_t)(argc - i - 1) * sizeof(char *));
            argc -= 2; i--;
        }
    }
    if (argc < 2) {
        fprintf(stderr, "Usage: %s [--threads N] [--target 32hex] selftest | vergleich ... | lauf ... | blockbench ...\n", argv[0]);
        return 2;
    }
    if (!strcmp(argv[1], "selftest")) return mode_selftest(argc, argv);
    if (!strcmp(argv[1], "vergleich")) return mode_vergleich(argc, argv);
    if (!strcmp(argv[1], "lauf")) return mode_lauf(argc, argv);
    if (!strcmp(argv[1], "blockbench")) return mode_blockbench(argc, argv);
    fprintf(stderr, "unknown mode: %s\n", argv[1]);
    return 2;
}
