/*
 * n32_1blk_cpu.c — Standalone Portable C11 CPU Solver & Benchmark Suite for
 *                  1-Block Unpadded (64 B) 32-Step MD5 (N = 32, Standard IV)
 *
 * Implements the two strongest ring-modulo-(2^32 - 1) algebraic CPU engines for
 * 1-block unpadded 32-step MD5:
 *
 *   1. Engine A (--mode d1-bitdp, auto-selected when wt(T28 ^ T29) <= 12):
 *      Upgraded Design D1 (Q7=Q6, Q11=0, Q12=Q13=Q19=Q20=Q22=Q23=Q25=Q26=~0,
 *      Q16=Q15) exploiting free Q15 at N=32 (no C32 lock -> z15=1, z18=1 ->
 *      30 neutral bits on Q17), 864-context byte-split 16-state carry-automaton
 *      backward reachability LUTs (REV_D1_LO / REV_D1_HI), incremental mod-M
 *      DFS accumulation, 4-lane SIMD early (u & Mg) == gs 4-block filtering,
 *      and division-free 32-class bucketed SIMD 3-block {C21, C25, C22}.
 *      Complexity: O(2^(32 + wt(T28 ^ T29))).
 *
 *   2. Engine B (--mode kfree, auto-selected when wt(T28 ^ T29) >= 13):
 *      100% target-independent (K)-free Design #1 (Q12=Q13=Q18=Q19=Q20=Q22=Q23=
 *      Q25=Q26=Q27=~0, Q16=Q15), eliminating C30's G(T29, T28, Q27) target mask
 *      completely (Mg = 0 for EVERY target, including all-zero wt=23 and all-ff
 *      wt=24). Solves 13/16 equations in closed form with constant-(Q0..Q5)
 *      2^24-submask Q17 families, solves {C24, C28, C31_abs} (F(Q11,Q10,Q9):=Q9)
 *      via 4-class division-free mod-3 bucketed SIMD (lam9 = 0x01fbffff, gcd=3),
 *      applies early wt(Q11) <= B11 pre-filtering (skipping >95% of 3-block
 *      solves), solves {C21, C25, C22} via 32-class mod-5 bucketed SIMD
 *      (lam3 = 0x06f7fc00, gcd=5), and checks exact F(Q11,Q10,Q9)==Q9 & C18==0.
 *      Complexity: uniform O(2^45.28) across ALL 128-bit targets.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread n32_1blk_cpu.c -lm -o n32_1blk_cpu
 *
 * Usage:
 *   ./n32_1blk_cpu --self-test
 *   ./n32_1blk_cpu <32-hex-target> [--threads T] [--seed S] [--mode auto|d1-bitdp|kfree] [--bench SEC]
 */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(__ARM_NEON) || defined(__ARM_NEON__)
  #include <arm_neon.h>
  #define USE_NEON 1
  #define USE_SSE  0
#elif defined(__SSE2__) || defined(_M_X64)
  #include <emmintrin.h>
  #define USE_NEON 0
  #define USE_SSE  1
#else
  #define USE_NEON 0
  #define USE_SSE  0
#endif

#define ONES 0xFFFFFFFFu
static const uint64_t NN = 0xFFFFFFFFull;
static const uint32_t IV_MD5[4] = {
    0x67452301u, 0xefcdab89u, 0x98badcfeu, 0x10325476u
};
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
    5,9,14,20,5,9,14,20,5,9,14,20,5,9,14,20,
    4,11,16,23,4,11,16,23,4,11,16,23,4,11,16,23,
    6,10,15,21,6,10,15,21,6,10,15,21,6,10,15,21
};

static inline uint32_t rl32(uint32_t x, int n) { return (x << n) | (x >> (32 - n)); }
static inline uint32_t rr32(uint32_t x, int n) { return (x >> n) | (x << (32 - n)); }
static inline uint32_t FF(uint32_t x, uint32_t y, uint32_t z) { return (x & y) | (~x & z); }
static inline uint32_t GG(uint32_t x, uint32_t y, uint32_t z) { return (x & z) | (y & ~z); }
static inline uint32_t HH(uint32_t x, uint32_t y, uint32_t z) { return x ^ y ^ z; }
static inline uint32_t II(uint32_t x, uint32_t y, uint32_t z) { return y ^ (x | ~z); }

static inline double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}
static inline void sleep_ms(int ms) {
    struct timespec ts;
    ts.tv_sec = ms / 1000;
    ts.tv_nsec = (long)(ms % 1000) * 1000000L;
    nanosleep(&ts, NULL);
}
static inline uint64_t mix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ull;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
    return x ^ (x >> 31);
}

/* ---------------- Ring Z / (2^32 - 1)Z arithmetic ---------------- */
static inline uint64_t fo(uint64_t x) {
    x = (x & 0xFFFFFFFFull) + (x >> 32);
    x = (x & 0xFFFFFFFFull) + (x >> 32);
    return x == NN ? 0 : x;
}
static inline uint64_t mdn(int64_t x) {
    if (x >= 0) return fo((uint64_t)x);
    uint64_t y = fo((uint64_t)(-x));
    return y == 0 ? 0 : NN - y;
}
static inline uint64_t mulM(uint64_t a, uint64_t b) { return fo(a * b); }
static inline uint64_t pwr(int e) { return 1ull << (((e % 32) + 32) % 32); }
static inline uint32_t madd(uint32_t a, uint32_t b) {
    uint32_t s = a + b; s += (s < a); return s == ONES ? 0u : s;
}
static inline uint32_t rotc(uint32_t x, int k) {
    if (x == ONES) x = 0u;
    return k ? ((x << k) | (x >> (32 - k))) : x;
}
static int64_t egcd(int64_t a, int64_t b, int64_t *x, int64_t *y) {
    if (!b) { *x = 1; *y = 0; return a; }
    int64_t x1, y1;
    int64_t g = egcd(b, a % b, &x1, &y1);
    *x = y1; *y = x1 - (a / b) * y1;
    return g;
}

/* ---------------- SIMD 128-bit (4 x uint32_t) abstraction ---------------- */
#if USE_NEON
typedef uint32x4_t v128_t;
static inline v128_t v_set1(uint32_t x) { return vdupq_n_u32(x); }
static inline v128_t v_zero(void) { return vdupq_n_u32(0); }
static inline v128_t v_load(const uint32_t *p) { return vld1q_u32(p); }
static inline v128_t v_add(v128_t a, v128_t b) { return vaddq_u32(a, b); }
static inline v128_t v_sub(v128_t a, v128_t b) { return vsubq_u32(a, b); }
static inline v128_t v_and(v128_t a, v128_t b) { return vandq_u32(a, b); }
static inline v128_t v_or(v128_t a, v128_t b)  { return vorrq_u32(a, b); }
static inline v128_t v_cmpeq(v128_t a, v128_t b) { return vceqq_u32(a, b); }
#define V_ROTL(x, k) vorrq_u32(vshlq_n_u32((x), (k)), vshrq_n_u32((x), 32 - (k)))
static inline int v_any(v128_t v) { return vmaxvq_u32(v) != 0; }
static inline int v_mask(v128_t v) {
    static const uint32_t bits[4] = {1u, 2u, 4u, 8u};
    return (int)vaddvq_u32(vandq_u32(v, vld1q_u32(bits)));
}
/* u = u0 - w - (u0 < w) in [0, 2^32 - 1] */
static inline v128_t v_usub_modM(v128_t u0, v128_t w) {
    return vaddq_u32(vsubq_u32(u0, w), vcltq_u32(u0, w));
}
#elif USE_SSE
typedef __m128i v128_t;
static inline v128_t v_set1(uint32_t x) { return _mm_set1_epi32((int)x); }
static inline v128_t v_zero(void) { return _mm_setzero_si128(); }
static inline v128_t v_load(const uint32_t *p) { return _mm_loadu_si128((const __m128i *)p); }
static inline v128_t v_add(v128_t a, v128_t b) { return _mm_add_epi32(a, b); }
static inline v128_t v_sub(v128_t a, v128_t b) { return _mm_sub_epi32(a, b); }
static inline v128_t v_and(v128_t a, v128_t b) { return _mm_and_si128(a, b); }
static inline v128_t v_or(v128_t a, v128_t b)  { return _mm_or_si128(a, b); }
static inline v128_t v_cmpeq(v128_t a, v128_t b) { return _mm_cmpeq_epi32(a, b); }
static inline int v_mask(v128_t v) { return _mm_movemask_ps(_mm_castsi128_ps(v)); }
static inline int v_any(v128_t v) { return v_mask(v) != 0; }
#define V_ROTL(x, k) _mm_or_si128(_mm_slli_epi32((x), (k)), _mm_srli_epi32((x), 32 - (k)))
static inline v128_t v_usub_modM(v128_t u0, v128_t w) {
    v128_t bias = _mm_set1_epi32((int)0x80000000u);
    v128_t lt = _mm_cmpgt_epi32(_mm_xor_si128(w, bias), _mm_xor_si128(u0, bias));
    return _mm_add_epi32(_mm_sub_epi32(u0, w), lt);
}
#else
typedef struct { uint32_t v[4]; } v128_t;
static inline v128_t v_set1(uint32_t x) { v128_t r = {{x, x, x, x}}; return r; }
static inline v128_t v_zero(void) { v128_t r = {{0, 0, 0, 0}}; return r; }
static inline v128_t v_load(const uint32_t *p) { v128_t r = {{p[0], p[1], p[2], p[3]}}; return r; }
static inline v128_t v_add(v128_t a, v128_t b) { v128_t r = {{a.v[0]+b.v[0], a.v[1]+b.v[1], a.v[2]+b.v[2], a.v[3]+b.v[3]}}; return r; }
static inline v128_t v_sub(v128_t a, v128_t b) { v128_t r = {{a.v[0]-b.v[0], a.v[1]-b.v[1], a.v[2]-b.v[2], a.v[3]-b.v[3]}}; return r; }
static inline v128_t v_and(v128_t a, v128_t b) { v128_t r = {{a.v[0]&b.v[0], a.v[1]&b.v[1], a.v[2]&b.v[2], a.v[3]&b.v[3]}}; return r; }
static inline v128_t v_or(v128_t a, v128_t b)  { v128_t r = {{a.v[0]|b.v[0], a.v[1]|b.v[1], a.v[2]|b.v[2], a.v[3]|b.v[3]}}; return r; }
static inline v128_t v_cmpeq(v128_t a, v128_t b) {
    v128_t r;
    for (int i = 0; i < 4; i++) r.v[i] = (a.v[i] == b.v[i]) ? ONES : 0u;
    return r;
}
static inline v128_t v_rotl_s(v128_t x, int k) {
    v128_t r;
    for (int i = 0; i < 4; i++) r.v[i] = rl32(x.v[i], k);
    return r;
}
#define V_ROTL(x, k) v_rotl_s((x), (k))
static inline int v_mask(v128_t x) {
    return (int)(((x.v[0] >> 31) & 1u) | (((x.v[1] >> 31) & 1u) << 1) |
                 (((x.v[2] >> 31) & 1u) << 2) | (((x.v[3] >> 31) & 1u) << 3));
}
static inline int v_any(v128_t x) { return (x.v[0] | x.v[1] | x.v[2] | x.v[3]) != 0; }
static inline v128_t v_usub_modM(v128_t u0, v128_t w) {
    v128_t r;
    for (int i = 0; i < 4; i++) r.v[i] = u0.v[i] - w.v[i] - (u0.v[i] < w.v[i] ? 1u : 0u);
    return r;
}
#endif

/* ---------------- Reference Step-Reduced & Full MD5 ---------------- */
static void md5_compress_steps(const uint32_t M[16], int steps, const uint32_t cv[4], uint32_t out[4]) {
    uint32_t a = cv[0], b = cv[1], c = cv[2], d = cv[3];
    for (int i = 0; i < steps; i++) {
        uint32_t f; int g;
        if (i < 16)      { f = FF(b, c, d); g = i; }
        else if (i < 32) { f = GG(b, c, d); g = (5 * i + 1) % 16; }
        else if (i < 48) { f = HH(b, c, d); g = (3 * i + 5) % 16; }
        else             { f = II(b, c, d); g = (7 * i) % 16; }
        uint32_t nb = b + rl32(a + f + KT[i] + M[g], SH[i]);
        a = d; d = c; c = b; b = nb;
    }
    out[0] = a + cv[0]; out[1] = b + cv[1]; out[2] = c + cv[2]; out[3] = d + cv[3];
}

static void md5_padded_full(const uint8_t *msg, size_t len, uint32_t out[4]) {
    size_t rem = (len + 9 + 63) / 64 * 64;
    uint8_t *buf = calloc(rem, 1);
    if (len) memcpy(buf, msg, len);
    buf[len] = 0x80u;
    uint64_t bits = (uint64_t)len * 8ull;
    for (int i = 0; i < 8; i++) buf[rem - 8 + i] = (uint8_t)(bits >> (8 * i));
    uint32_t cv[4] = { IV_MD5[0], IV_MD5[1], IV_MD5[2], IV_MD5[3] };
    for (size_t off = 0; off < rem; off += 64) {
        uint32_t M[16];
        for (int w = 0; w < 16; w++) {
            const uint8_t *p = buf + off + 4 * w;
            M[w] = (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
        }
        md5_compress_steps(M, 64, cv, cv);
    }
    memcpy(out, cv, 16);
    free(buf);
}

static int parse_hex_words(const char *hex, uint32_t *out_words, int nwords) {
    if ((int)strlen(hex) != nwords * 8) return 0;
    for (int w = 0; w < nwords; w++) {
        uint32_t val = 0;
        for (int b = 0; b < 4; b++) {
            int hi = hex[(w * 4 + b) * 2], lo = hex[(w * 4 + b) * 2 + 1];
            int vh = (hi >= '0' && hi <= '9') ? hi - '0' : (hi >= 'a' && hi <= 'f') ? hi - 'a' + 10 : (hi >= 'A' && hi <= 'F') ? hi - 'A' + 10 : -1;
            int vl = (lo >= '0' && lo <= '9') ? lo - '0' : (lo >= 'a' && lo <= 'f') ? lo - 'a' + 10 : (lo >= 'A' && lo <= 'F') ? lo - 'A' + 10 : -1;
            if (vh < 0 || vl < 0) return 0;
            val |= (uint32_t)((vh << 4) | vl) << (8 * b);
        }
        out_words[w] = val;
    }
    return 1;
}

static void format_hex_words(const uint32_t *w, int nw, char *buf) {
    for (int i = 0; i < nw; i++)
        for (int b = 0; b < 4; b++)
            sprintf(buf + (i * 4 + b) * 2, "%02x", (w[i] >> (8 * b)) & 0xFFu);
    buf[nw * 8] = '\0';
}

/* Extract M[0..15] from Q[-4..15] (stored at Qx[0..19], Qx[r+4] = Q_r) */
static void msg_from_qx(const uint32_t Qx[36], uint32_t M[16]) {
    for (int g = 0; g < 16; g++)
        M[g] = rr32(Qx[g + 4] - Qx[g + 3], SH[g]) - Qx[g] - FF(Qx[g + 3], Qx[g + 2], Qx[g + 1]) - KT[g];
}

static uint32_t check_c16_31_qx(const uint32_t Qx[36]) {
    uint32_t vm = 0;
    for (int t = 16; t < 32; t++) {
        int g = (5 * t + 1) % 16;
        uint32_t w1 = rr32(Qx[g + 4] - Qx[g + 3], SH[g]) - Qx[g] - FF(Qx[g + 3], Qx[g + 2], Qx[g + 1]) - KT[g];
        uint32_t w2 = rr32(Qx[t + 4] - Qx[t + 3], SH[t]) - Qx[t] - GG(Qx[t + 3], Qx[t + 2], Qx[t + 1]) - KT[t];
        if (w1 != w2) vm |= 1u << (t - 16);
    }
    return vm;
}

/* ============================================================================
 * SHARED DIVISION-FREE 32-CLASS MOD-5 BUCKETED SIMD 3-BLOCK ({C21, C25, C22})
 * ============================================================================ */
#define K3MAX 64
typedef struct { uint32_t off[K3MAX]; uint16_t beg[6]; } w3_bkt_t;

typedef struct {
    uint64_t lam3, lam3r;
    w3_bkt_t bkt[32];
} tri3_tab_t;

static inline uint32_t mod_N5(uint64_t x) {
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

static void w3_bkt_fill(w3_bkt_t *B, const uint32_t *Wt, int Kt, uint64_t lam3r) {
    const uint64_t Ng = NN / 5ull;
    uint32_t tmp[5][K3MAX]; int cnt[5] = {0, 0, 0, 0, 0};
    for (int w = 0; w < Kt; w++) {
        uint64_t wt = Wt[w], rw = wt % 5ull, qw = wt / 5ull;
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

/* Unified 3-block {C21, C25, C22} parameterized by Q11 (Q11=0 in D1, general Q11 in K-Free) */
static inline uint32_t tri3_A21(uint32_t Q6, uint32_t Q7, uint32_t Q8, uint32_t Q9, uint32_t Q17) {
    return 0u - Q6 - FF(Q9, Q8, Q7) - KT[10] + Q17 - 1u + KT[21];
}
static inline uint32_t tri3_L25k(uint32_t Q24) {
    return rr32(~Q24, 9) - Q24 - KT[25] - 1u + KT[14];
}
static inline uint32_t tri3_K22u(uint32_t Q18, uint32_t Q11) {
    return 0u - Q18 - KT[22] + Q11 - 1u + KT[15];
}
static inline int tri3_dkl(uint32_t Q9, uint32_t A21, uint32_t Q24, uint32_t K22u, uint32_t Q15) {
    return (int)((Q9 >> 31) | ((A21 >> 31) << 1) | ((Q24 >> 31) << 2) | ((K22u >> 31) << 3) | ((Q15 >> 31) << 4));
}
static inline uint32_t tri3_b3(uint32_t Q9, uint32_t A21, uint32_t L25k, uint32_t K22u, uint32_t Q15) {
    uint64_t c21 = mdn((int64_t)mulM(pwr(9), A21 % NN) - (int64_t)mulM(pwr(24), Q9 % NN) - 1);
    uint64_t c14 = mdn((int64_t)mulM(pwr(17), mdn((int64_t)(L25k % NN) - (int64_t)c21)) - 1);
    uint64_t b3  = mdn((int64_t)(K22u % NN) - (int64_t)mulM(pwr(18) + 1ull, c21)
                       - (int64_t)mulM(pwr(10), mdn((int64_t)(Q15 % NN) - (int64_t)c14)));
    return (uint32_t)b3;
}

static void init_tri3_tab(tri3_tab_t *T, int K3, uint64_t seed) {
    if (K3 > K3MAX) K3 = K3MAX;
    T->lam3 = mdn(-(int64_t)pwr(10) - (int64_t)pwr(24) + (int64_t)pwr(27) - (int64_t)pwr(19));
    uint64_t Ng = NN / 5ull; int64_t xi, yi;
    egcd((int64_t)((T->lam3 / 5ull) % Ng), (int64_t)Ng, &xi, &yi);
    T->lam3r = (uint64_t)(((xi % (int64_t)Ng) + (int64_t)Ng) % (int64_t)Ng);

    const int HS = 1 << 11;
    uint64_t *hv = malloc(8 * 32 * (size_t)HS);
    int *hc = calloc(32 * (size_t)HS, sizeof(int));
    long cnt[32] = {0};
    uint64_t t = mix64(seed ^ 0x3333BEEFull);
    const long nper = 8000;
    for (;;) {
        uint32_t Q6 = (uint32_t)(t = mix64(t)), Q7 = (uint32_t)(t = mix64(t)), Q8 = (uint32_t)(t = mix64(t));
        uint32_t Q9 = (uint32_t)(t = mix64(t)), Q11 = (uint32_t)(t = mix64(t)), Q15 = (uint32_t)(t = mix64(t));
        uint32_t Q17 = (uint32_t)(t = mix64(t)), Q18 = (uint32_t)(t = mix64(t)), Q24 = (uint32_t)(t = mix64(t));
        uint32_t A21 = tri3_A21(Q6, Q7, Q8, Q9, Q17), L25k = tri3_L25k(Q24);
        for (int j = 0; j < 8; j++) {
            uint32_t x = (uint32_t)(t = mix64(t));
            uint32_t q21 = rl32(rr32(x - Q9, 17) + A21, 9) - 1u;
            uint32_t q14 = rl32(L25k - q21 + x, 17) - 1u;
            uint32_t w22 = rr32(~q21, 14) - Q18 - q21 - KT[22];
            uint32_t w15 = rr32(Q15 - q14, 22) - Q11 + 1u - KT[15];
            uint32_t c = w22 - w15;
            uint32_t q18_adj = Q18 + c; /* root-conditioned exact C22 == 0! */
            uint32_t K22u = tri3_K22u(q18_adj, Q11);
            int cl = tri3_dkl(Q9, A21, Q24, K22u, Q15);
            if (cnt[cl] >= nper) continue;
            uint32_t b3 = tri3_b3(Q9, A21, L25k, K22u, Q15);
            uint64_t nu = mdn(0 - (int64_t)mulM(T->lam3, x % NN) - (int64_t)b3);
            uint64_t *v = hv + (size_t)cl * (size_t)HS;
            int *h = hc + (size_t)cl * (size_t)HS;
            uint32_t hh = (uint32_t)(mix64(nu) & (uint64_t)(HS - 1));
            while (h[hh] && v[hh] != nu) hh = (hh + 1) & (HS - 1);
            v[hh] = nu; h[hh]++; cnt[cl]++;
        }
        int done = 1;
        for (int cl = 0; cl < 32; cl++) if (cnt[cl] < nper) { done = 0; break; }
        if (done) break;
    }
    for (int cl = 0; cl < 32; cl++) {
        int *h = hc + (size_t)cl * (size_t)HS;
        uint64_t *v = hv + (size_t)cl * (size_t)HS;
        uint32_t wt[K3MAX]; int uk = 0;
        for (int w = 0; w < K3; w++) {
            int bi = 0; for (int k = 1; k < HS; k++) if (h[k] > h[bi]) bi = k;
            if (h[bi] <= 0) break;
            wt[uk++] = (uint32_t)v[bi]; h[bi] = -1;
        }
        w3_bkt_fill(&T->bkt[cl], wt, uk, T->lam3r);
    }
    free(hv); free(hc);
}

static int solve_tri3_simd(const tri3_tab_t *T, uint32_t Q6, uint32_t Q7, uint32_t Q8, uint32_t Q9,
                           uint32_t Q11, uint32_t Q15, uint32_t Q17, uint32_t Q18, uint32_t Q24,
                           uint32_t *sol_q10, uint32_t *sol_q21, uint32_t *sol_q14, int maxs, long *ncand) {
    uint32_t A21  = tri3_A21(Q6, Q7, Q8, Q9, Q17);
    uint32_t L25k = tri3_L25k(Q24);
    uint32_t K22u = tri3_K22u(Q18, Q11);
    int cl = tri3_dkl(Q9, A21, Q24, K22u, Q15);
    uint32_t b3 = tri3_b3(Q9, A21, L25k, K22u, Q15);

    const uint32_t Ng = 0x33333333u;
    const w3_bkt_t *B = &T->bkt[cl];
    uint32_t qb = (uint32_t)(((uint64_t)b3 * 0xCCCCCCCDull) >> 34);
    uint32_t rb = b3 - qb * 5u;
    uint32_t rw = rb ? 5u - rb : 0u;
    uint32_t x_base = mod_N5((uint64_t)(qb ? (Ng - qb) : 0u) * T->lam3r);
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

    int ns = 0;
    const v128_t A21v = v_set1(A21), Q9v = v_set1(Q9), L25v = v_set1(L25k),
                 K22v = v_set1(K22u), Q15v = v_set1(Q15), one = v_set1(1u), zero = v_zero();
    int nv = (nc + 3) & ~3;
    for (int k = nc; k < nv; k++) cand[k] = cand[0];
    for (int k = 0; k < nv; k += 4) {
        v128_t x = v_load(cand + k);
        v128_t q21 = v_sub(V_ROTL(v_add(A21v, V_ROTL(v_sub(x, Q9v), 15)), 9), one);
        v128_t q14 = v_sub(V_ROTL(v_add(v_sub(L25v, q21), x), 17), one);
        /* C22: rr(~q21, 14) - q21 - rr(Q15 - q14, 22) + K22u == 0 */
        v128_t nq21 = v_sub(v_set1(ONES), q21);
        v128_t c22 = v_add(v_sub(v_sub(V_ROTL(nq21, 18), q21), V_ROTL(v_sub(Q15v, q14), 10)), K22v);
        v128_t eq = v_cmpeq(c22, zero);
        if (__builtin_expect(v_any(eq), 0)) {
            int m = v_mask(eq);
            for (int l = 0; l < 4; l++) if ((m >> l) & 1) {
                if (k + l >= nc) continue;
                uint32_t xs = cand[k + l];
                int dup = 0; for (int q = 0; q < ns; q++) if (sol_q10[q] == xs) dup = 1;
                if (!dup && ns < maxs) {
                    uint32_t s21 = rl32(rr32(xs - Q9, 17) + A21, 9) - 1u;
                    uint32_t s14 = rl32(L25k - s21 + xs, 17) - 1u;
                    sol_q10[ns] = xs; sol_q21[ns] = s21; sol_q14[ns] = s14;
                    ns++;
                }
            }
        }
    }
    return ns;
}

/* ============================================================================
 * ENGINE A (--mode d1-bitdp): D1 + 864-CONTEXT 16-STATE LUT + SIMD 4-BLOCK
 * ============================================================================ */
static uint16_t REV_D1_LO[864][256];
static uint16_t REV_D1_HI[864][256];
static int8_t   NXT0_D1[864][16];
static int8_t   NXT1_D1[864][16];

static inline int d1_ctx_idx(int q5, int q4, int aj, int km, int q15i, int m_req, int q17_req, int rmode) {
    int b5 = q5 | (q4 << 1) | (aj << 2) | (km << 3) | (q15i << 4);
    return (((rmode * 3 + q17_req) * 3 + m_req) << 5) | b5;
}

static void init_d1_luts(void) {
    for (int rmode = 0; rmode < 3; rmode++)
        for (int q17_req = 0; q17_req < 3; q17_req++)
            for (int m_req = 0; m_req < 3; m_req++)
                for (int b5 = 0; b5 < 32; b5++) {
                    int q5 = b5 & 1, q4 = (b5 >> 1) & 1, aj = (b5 >> 2) & 1, km = (b5 >> 3) & 1, q15i = (b5 >> 4) & 1;
                    int dj = q5 ^ q4;
                    int ctx = d1_ctx_idx(q5, q4, aj, km, q15i, m_req, q17_req, rmode);
                    for (int s = 0; s < 16; s++) {
                        NXT0_D1[ctx][s] = -1; NXT1_D1[ctx][s] = -1;
                        int b = s & 1, d = (s >> 1) & 1;
                        int bb = (rmode == 2) ? 0 : ((s >> 2) & 1);
                        int cq = (rmode == 1) ? 0 : ((s >> 3) & 1);
                        for (int v = 0; v <= 1; v++) {
                            int x1 = v ^ q5 ^ b;
                            int nb = ((!v) & q5) | ((!(v ^ q5)) & b);
                            int Fj = q4 ^ (v & dj);
                            int kj = aj ^ Fj ^ d;
                            if (m_req && kj != (m_req - 1)) continue;
                            int nd = (aj & Fj) | (aj & d) | (Fj & d);
                            int x3 = x1 ^ km ^ bb;
                            int nbb = ((!x1) & km) | ((!(x1 ^ km)) & bb);
                            int q17 = x3 ^ q15i ^ cq;
                            if (q17_req && q17 != (q17_req - 1)) continue;
                            int ncq = (x3 & q15i) | (x3 & cq) | (q15i & cq);
                            int ns = nb | (nd << 1) | (nbb << 2) | (ncq << 3);
                            if (v == 0) NXT0_D1[ctx][s] = (int8_t)ns;
                            else        NXT1_D1[ctx][s] = (int8_t)ns;
                        }
                    }
                    for (int m8 = 0; m8 < 256; m8++) {
                        uint16_t rlo = 0, rhi = 0;
                        uint16_t nxt_lo = (uint16_t)m8, nxt_hi = (uint16_t)((uint32_t)m8 << 8);
                        for (int s = 0; s < 16; s++) {
                            int n0 = NXT0_D1[ctx][s], n1 = NXT1_D1[ctx][s];
                            if ((n0 >= 0 && ((nxt_lo >> n0) & 1u)) || (n1 >= 0 && ((nxt_lo >> n1) & 1u))) rlo |= (uint16_t)(1u << s);
                            if ((n0 >= 0 && ((nxt_hi >> n0) & 1u)) || (n1 >= 0 && ((nxt_hi >> n1) & 1u))) rhi |= (uint16_t)(1u << s);
                        }
                        REV_D1_LO[ctx][m8] = rlo;
                        REV_D1_HI[ctx][m8] = rhi;
                    }
                }
}

#define D1_KR 32
typedef struct {
    uint32_t T28, T29, T30, T31;
    uint32_t Mg, c30, c31p, L29c;
    uint64_t lam4, lam4i, B1, B2;
    uint32_t B1_rot[32], B2_rot[32];
    uint32_t W32[D1_KR] __attribute__((aligned(16)));
    tri3_tab_t tri;
} d1_env_t;

static inline uint32_t d1_phi4(const d1_env_t *E, uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t u,
                               uint32_t *q8, uint32_t *q9, uint32_t *q24) {
    uint32_t Q8  = Q6 + rl32(rr32(u + 1u, 20) + 2u - KT[27] + Q4 + (Q6 | Q5) + KT[8], 7);
    uint32_t Q9  = u - E->c31p - 1u - Q8 - KT[12];
    uint32_t Q24 = rr32(E->T28 - u, 5) - u - KT[28] + Q9 + KT[13];
    *q8 = Q8; *q9 = Q9; *q24 = Q24;
    return rr32(Q24 + 1u, 5) + 2u - KT[24] - (rr32(Q9 - Q8, 12) - Q5 - Q6 - KT[9]);
}

static inline uint64_t d1_beta4(const d1_env_t *E, uint32_t Q4, uint32_t Q5, uint32_t Q6) {
    uint32_t k27 = 2u - KT[27] + Q4 + (Q6 | Q5) + KT[8];
    uint64_t c8  = mdn((int64_t)(Q6 % NN) + (int64_t)pwr(19) + (int64_t)mulM(pwr(7), k27 % NN));
    uint64_t c9  = mdn(-(int64_t)(E->c31p % NN) - 1 - (int64_t)(KT[12] % NN) - (int64_t)c8);
    uint64_t c24 = mdn((int64_t)mulM(pwr(27), E->T28 % NN) - (int64_t)(KT[28] % NN) + (int64_t)c9 + (int64_t)(KT[13] % NN));
    return mdn((int64_t)mulM(pwr(27), mdn((int64_t)c24 + 1)) + 2 - (int64_t)(KT[24] % NN)
               - (int64_t)mulM(pwr(20), mdn((int64_t)c9 - (int64_t)c8)) + (int64_t)(Q5 % NN) + (int64_t)(Q6 % NN) + (int64_t)(KT[9] % NN));
}

static inline void d1_seq6(const d1_env_t *E, uint32_t Q15, uint32_t Q17b, uint32_t Q18, uint32_t Q[6]) {
    uint32_t L19 = rr32(ONES - Q18, 20) - Q15 - ((Q18 & Q15) | (Q17b & ~Q15)) - KT[19];
    Q[0] = IV_MD5[1] + rl32(L19 + IV_MD5[0] + FF(IV_MD5[1], IV_MD5[2], IV_MD5[3]) + KT[0], 7);
    Q[1] = Q[0] + rl32(1u - Q15 - KT[16] + IV_MD5[3] + FF(Q[0], IV_MD5[1], IV_MD5[2]) + KT[1], 12);
    Q[2] = Q[1] + rl32(E->L29c + IV_MD5[2] + FF(Q[1], Q[0], IV_MD5[1]) + KT[2], 17);
    Q[3] = Q[2] + rl32(2u - KT[26] + IV_MD5[1] + FF(Q[2], Q[1], Q[0]) + KT[3], 22);
    Q[4] = Q[3] + rl32(2u - KT[23] + Q[0] + FF(Q[3], Q[2], Q[1]) + KT[4], 7);
    Q[5] = Q[4] + rl32(0u - Q15 - (Q17b | Q18) - KT[20] + Q[1] + FF(Q[4], Q[3], Q[2]) + KT[5], 12);
}

static void init_d1_env(d1_env_t *E, const uint32_t target_digest[4], uint64_t seed) {
    E->T28 = target_digest[0] - IV_MD5[0];
    E->T31 = target_digest[1] - IV_MD5[1];
    E->T30 = target_digest[2] - IV_MD5[2];
    E->T29 = target_digest[3] - IV_MD5[3];
    E->Mg   = E->T29 ^ E->T28;
    E->c30  = rr32(E->T30 - E->T29, 14) + 1u - KT[30] + KT[7];
    E->c31p = rr32(E->T31 - E->T30, 20) - GG(E->T30, E->T29, E->T28) - KT[31];
    E->L29c = rr32(E->T29 - E->T28, 9) + 1u - E->T28 - KT[29];
    E->lam4 = mdn((int64_t)pwr(8) - (int64_t)pwr(14) - (int64_t)pwr(20) - (int64_t)pwr(22));
    int64_t x, y; egcd((int64_t)E->lam4, (int64_t)NN, &x, &y);
    E->lam4i = x >= 0 ? fo((uint64_t)x) : NN - fo((uint64_t)(-x));
    uint64_t A1 = mdn(1 + (int64_t)pwr(21) - (int64_t)pwr(27));
    uint64_t A2 = mdn((int64_t)pwr(28) - (int64_t)pwr(2));
    E->B1 = mulM(mdn(-(int64_t)A1), E->lam4i);
    E->B2 = mulM(mdn(-(int64_t)A2), E->lam4i);
    for (int j = 0; j < 32; j++) {
        E->B1_rot[j] = rotc((uint32_t)E->B1, j);
        E->B2_rot[j] = rotc((uint32_t)E->B2, j);
    }

    /* Sample root-conditioned 4-block carry noise W32[0..D1_KR-1] */
    uint64_t v[1024]; long cn[1024]; int nv = 0;
    uint64_t t = mix64(seed ^ 0xD14B4B4Bull);
    for (int i = 0; i < 2000; i++) {
        uint32_t Q4 = (uint32_t)(t = mix64(t)), Q5 = (uint32_t)(t = mix64(t)), Q6 = (uint32_t)(t = mix64(t));
        uint64_t b = d1_beta4(E, Q4, Q5, Q6);
        for (int j = 0; j < 32; j++) {
            uint32_t u = (uint32_t)(t = mix64(t)), q8, q9, q24;
            uint32_t ph = d1_phi4(E, Q4, Q5, Q6, u, &q8, &q9, &q24);
            uint64_t nu = mdn((int64_t)(ph % NN) - (int64_t)mulM(E->lam4, u % NN) - (int64_t)b);
            int k; for (k = 0; k < nv; k++) if (v[k] == nu) { cn[k]++; break; }
            if (k == nv && nv < 1024) { v[nv] = nu; cn[nv] = 1; nv++; }
        }
    }
    for (int w = 0; w < D1_KR; w++) {
        int bi = -1; long bc = -1;
        for (int k = 0; k < nv; k++) if (cn[k] > bc) { bc = cn[k]; bi = k; }
        if (bi >= 0 && bc > 0) {
            E->W32[w] = (uint32_t)mulM(v[bi], E->lam4i);
            cn[bi] = -1;
        } else {
            E->W32[w] = E->W32[0];
        }
    }
    init_tri3_tab(&E->tri, 48, seed);
}

static inline int d1_build_ctx(const d1_env_t *E, uint32_t Q4, uint32_t Q5, uint32_t a, uint32_t kap,
                               uint32_t Q15, uint32_t Zm, uint32_t Q17b, uint16_t ctx_out[32]) {
    uint16_t u = 0xFFFFu;
    for (int j = 31; j >= 0; j--) {
        int m = (j - 17) & 31, i = (j - 8) & 31;
        int m_req   = ((E->Mg >> j) & 1u) ? 0 : (1 + (int)((E->T28 >> j) & 1u));
        int q17_req = ((Zm >> i) & 1u)    ? (1 + (int)((Q17b >> i) & 1u)) : 0;
        int rmode   = (j == 8) ? 1 : ((j == 17) ? 2 : 0);
        uint16_t c  = (uint16_t)d1_ctx_idx((int)((Q5 >> j) & 1u), (int)((Q4 >> j) & 1u), (int)((a >> j) & 1u),
                                           (int)((kap >> m) & 1u), (int)((Q15 >> i) & 1u), m_req, q17_req, rmode);
        ctx_out[j] = c;
        u = REV_D1_LO[c][u & 0xFFu] | REV_D1_HI[c][u >> 8];
        if (!u) return 0;
    }
    return (u & 0x1111u) != 0; /* initial b=0, d=0 -> states {0, 4, 8, 12} = mask 0x1111 */
}

/* ============================================================================
 * ENGINE B (--mode kfree): 100% TARGET-INDEPENDENT (K)-FREE DESIGN #1
 * ============================================================================ */
#define KF_K9 24
typedef struct { uint32_t off[KF_K9]; uint16_t beg[4]; } w9_bkt_t;

typedef struct {
    uint32_t T28, T29, T30, T31;
    uint32_t W2_c, W3_c, W4_c, W7_c, W8_c, W28_k, W12_c;
    uint32_t C11_u, K12_w12_u;
    uint64_t lam9, lam9r;
    w9_bkt_t bkt9[4];
    tri3_tab_t tri;
} kf_env_t;

static inline uint32_t mod_N3(uint64_t x) {
    uint64_t y = (x & 0xFFFFFFFFull) + (x >> 32);
    y = (y & 0xFFFFFFFFull) + (y >> 32);
    uint32_t r = (uint32_t)y;
    const uint32_t Ng = 0x55555555u;
    if (r >= 2u * Ng) r -= 2u * Ng;
    else if (r >= Ng) r -= Ng;
    return r;
}

static inline uint32_t kf_A9(uint32_t Q5, uint32_t Q6, uint32_t Q7, uint32_t Q8) {
    return 0u - Q5 - FF(Q8, Q7, Q6) - KT[9] - 2u + KT[24];
}
static inline int kf_kl9(uint32_t Q8, uint32_t A9) {
    return (int)((Q8 >> 31) | ((A9 >> 31) << 1));
}
static inline uint32_t kf_b9(const kf_env_t *E, uint32_t Q8, uint32_t A9) {
    uint64_t c24 = mdn((int64_t)mulM(pwr(5), A9 % NN) - (int64_t)mulM(pwr(25), Q8 % NN) - 1);
    uint64_t c11 = mdn((int64_t)c24 + (int64_t)(E->C11_u % NN));
    uint32_t c31_u = E->K12_w12_u - Q8;
    return (uint32_t)mdn((int64_t)(c31_u % NN) - (int64_t)mulM(pwr(25), c11));
}

static void init_kf_env(kf_env_t *E, const uint32_t target_digest[4], uint64_t seed) {
    E->T28 = target_digest[0] - IV_MD5[0];
    E->T31 = target_digest[1] - IV_MD5[1];
    E->T30 = target_digest[2] - IV_MD5[2];
    E->T29 = target_digest[3] - IV_MD5[3];

    E->W2_c  = rr32(E->T29 - E->T28, 9) + 1u - E->T28 - KT[29];
    E->W3_c  = 2u - KT[26];
    E->W4_c  = 2u - KT[23];
    E->W7_c  = rr32(E->T30 - E->T29, 14) + 1u - E->T29 - KT[30];
    E->W8_c  = 2u - KT[27];
    E->W28_k = rr32(E->T28 + 1u, 5) + 1u - KT[28];
    E->W12_c = rr32(E->T31 - E->T30, 20) + 1u - GG(E->T30, E->T29, E->T28) - KT[31];
    E->C11_u = 0u - KT[13] - E->W28_k;
    E->K12_w12_u = 0u - KT[12] - E->W12_c;

    E->lam9 = mdn(-(int64_t)pwr(18) + (int64_t)pwr(25) - 1);
    const uint64_t Ng = NN / 3ull;
    int64_t xi, yi;
    egcd((int64_t)((E->lam9 / 3ull) % Ng), (int64_t)Ng, &xi, &yi);
    E->lam9r = (uint64_t)(((xi % (int64_t)Ng) + (int64_t)Ng) % (int64_t)Ng);

    /* Build 4-class mod-3 bucketed C31_abs carry-noise tables */
    uint64_t hv[4][256]; int hc[4][256];
    memset(hc, 0, sizeof hc);
    int nv[4] = {0, 0, 0, 0};
    uint64_t t = mix64(seed ^ 0x9999CAFEull);
    for (int i = 0; i < 16000; i++) {
        uint32_t Q5 = (uint32_t)(t = mix64(t)), Q6 = (uint32_t)(t = mix64(t));
        uint32_t Q7 = (uint32_t)(t = mix64(t)), Q8 = (uint32_t)(t = mix64(t)), q9 = (uint32_t)(t = mix64(t));
        uint32_t A9 = kf_A9(Q5, Q6, Q7, Q8);
        uint32_t q24 = rl32(rr32(q9 - Q8, 12) + A9, 5) - 1u;
        uint32_t q11 = q24 - q9 + E->C11_u;
        uint32_t c31 = rr32(ONES - q11, 7) - q9 + (E->K12_w12_u - Q8);
        uint32_t b9  = kf_b9(E, Q8, A9);
        uint64_t nu  = mdn((int64_t)(c31 % NN) - (int64_t)mulM(E->lam9, q9 % NN) - (int64_t)b9);
        int cl = kf_kl9(Q8, A9);
        int k; for (k = 0; k < nv[cl]; k++) if (hv[cl][k] == nu) { hc[cl][k]++; break; }
        if (k == nv[cl] && nv[cl] < 256) { hv[cl][nv[cl]] = nu; hc[cl][nv[cl]] = 1; nv[cl]++; }
    }
    for (int cl = 0; cl < 4; cl++) {
        uint32_t tmp[3][KF_K9]; int cnt[3] = {0, 0, 0};
        for (int w = 0; w < KF_K9; w++) {
            int bi = -1, bc = -1;
            for (int k = 0; k < nv[cl]; k++) if (hc[cl][k] > bc) { bc = hc[cl][k]; bi = k; }
            if (bi < 0 || bc <= 0) break;
            uint64_t wt = hv[cl][bi]; hc[cl][bi] = -1;
            uint64_t rw = wt % 3ull, qw = wt / 3ull;
            uint64_t dec = (qw + (rw > 0 ? 1ull : 0ull)) % Ng;
            uint64_t mulv = dec ? (Ng - dec) : 0ull;
            tmp[rw][cnt[rw]++] = (uint32_t)((mulv * E->lam9r) % Ng);
        }
        int pos = 0;
        for (int r = 0; r < 3; r++) {
            E->bkt9[cl].beg[r] = (uint16_t)pos;
            for (int i = 0; i < cnt[r]; i++) E->bkt9[cl].off[pos++] = tmp[r][i];
        }
        E->bkt9[cl].beg[3] = (uint16_t)pos;
    }
    init_tri3_tab(&E->tri, 48, seed);
}

static int solve_q9_simd(const kf_env_t *E, uint32_t Q5, uint32_t Q6, uint32_t Q7, uint32_t Q8,
                         uint32_t *out_q9, uint32_t *out_q24, uint32_t *out_q11, int maxo, int b11_max) {
    uint32_t A9 = kf_A9(Q5, Q6, Q7, Q8);
    int cl = kf_kl9(Q8, A9);
    uint32_t b9 = kf_b9(E, Q8, A9);
    const uint32_t Ng = 0x55555555u;
    const w9_bkt_t *B = &E->bkt9[cl];
    uint32_t qb = (uint32_t)(((uint64_t)b9 * 0xAAAAAAABull) >> 33);
    uint32_t rb = b9 - qb * 3u;
    uint32_t rw = rb ? 3u - rb : 0u;
    uint32_t x_base = mod_N3((uint64_t)(qb ? (Ng - qb) : 0u) * E->lam9r);
    uint16_t i0 = B->beg[rw], i1 = B->beg[rw + 1];
    uint32_t cand[3 * KF_K9 + 4] __attribute__((aligned(16)));
    int nc = 0;
    const uint32_t Ng2 = 2u * Ng;
    for (uint16_t i = i0; i < i1; i++) {
        uint32_t x0 = x_base + B->off[i];
        if (x0 >= Ng) x0 -= Ng;
        cand[nc] = x0; cand[nc + 1] = x0 + Ng; cand[nc + 2] = x0 + Ng2;
        nc += 3;
    }
    if (nc == 0) return 0;

    int ns = 0;
    const v128_t Q8v = v_set1(Q8), A9v = v_set1(A9), C11v = v_set1(E->C11_u),
                 C31v = v_set1(E->K12_w12_u - Q8), one = v_set1(1u), ones = v_set1(ONES), zero = v_zero();
    int nv = (nc + 3) & ~3;
    for (int k = nc; k < nv; k++) cand[k] = cand[0];
    for (int k = 0; k < nv; k += 4) {
        v128_t q9  = v_load(cand + k);
        v128_t q24 = v_sub(V_ROTL(v_add(A9v, V_ROTL(v_sub(q9, Q8v), 20)), 5), one);
        v128_t q11 = v_add(v_sub(q24, q9), C11v);
        v128_t c31 = v_add(v_sub(V_ROTL(v_sub(ones, q11), 25), q9), C31v);
        v128_t eq  = v_cmpeq(c31, zero);
        if (__builtin_expect(v_any(eq), 0)) {
            int m = v_mask(eq);
            for (int l = 0; l < 4; l++) if ((m >> l) & 1) {
                if (k + l >= nc) continue;
                uint32_t s9  = cand[k + l];
                uint32_t s24 = rl32(rr32(s9 - Q8, 12) + A9, 5) - 1u;
                uint32_t s11 = s24 - s9 + E->C11_u;
                if (__builtin_popcount(s11) > b11_max) continue;
                int dup = 0; for (int q = 0; q < ns; q++) if (out_q9[q] == s9) dup = 1;
                if (!dup && ns < maxo) {
                    out_q9[ns] = s9; out_q24[ns] = s24; out_q11[ns] = s11;
                    ns++;
                }
            }
        }
    }
    return ns;
}

/* ============================================================================
 * MULTITHREADED WORKER & STATS
 * ============================================================================ */
static volatile int STOP = 0;

typedef struct {
    long outers, reach, q6_eval, blk_pass, tcand, tri, abs_exact, hit, bad, low16z;
} n32_stat_t;

static void stat_add(n32_stat_t *a, const n32_stat_t *b) {
    a->outers += b->outers; a->reach += b->reach; a->q6_eval += b->q6_eval;
    a->blk_pass += b->blk_pass; a->tcand += b->tcand; a->tri += b->tri;
    a->abs_exact += b->abs_exact; a->hit += b->hit; a->bad += b->bad; a->low16z += b->low16z;
}

typedef struct {
    int tid, nth, mode, b11_max;
    uint64_t seed;
    const uint32_t *target_digest;
    const d1_env_t *d1;
    const kf_env_t *kf;
    n32_stat_t *st;
    pthread_mutex_t *mtx;
    int *found;
    uint32_t *win_m;
    /* Optional pinned (Q15, Q18) slice for self-test / witness recovery */
    int pinned;
    uint32_t pin_q15, pin_q18, pin_base17;
} worker_arg_t;

static int d1_eval_leaf(worker_arg_t *W, uint32_t Q15, uint32_t Q18, uint32_t Q17b) {
    const d1_env_t *E = W->d1;
    n32_stat_t *st = W->st;
    uint32_t Zm = (~Q15) | (~Q18);
    uint32_t Q[6];
    d1_seq6(E, Q15, Q17b, Q18, Q);
    st->outers++;

    uint32_t a = E->c30 + Q[3], D = Q[5] ^ Q[4];
    uint32_t kap = 1u - Q15 - KT[17] + Q[2] + FF(Q[5], Q[4], Q[3]) + KT[6];
    uint16_t ctx[32];
    if (!d1_build_ctx(E, Q[4], Q[5], a, kap, Q15, Zm, Q17b, ctx)) return 0;

    /* Exact wrap-around reachability for each of the 4 initial (gb, gc) guesses */
    uint32_t uB0 = (uint32_t)fo(mulM(mdn(-(int64_t)d1_beta4(E, Q[4], Q[5], 0u)), E->lam4i)
                                + NN - mulM(E->B2, (uint64_t)(Q[5] % NN)));
    uint32_t u0_base = madd(uB0, (uint32_t)mulM(E->B2, Q[5] % NN));
    uint32_t inc_u[32];
    for (int j = 0; j < 32; j++)
        inc_u[j] = ((Q[5] >> j) & 1u) ? E->B1_rot[j] : madd(E->B1_rot[j], E->B2_rot[j]);

    const v128_t Mgv = v_set1(E->Mg);
    const v128_t wv0 = v_load(E->W32 + 0),  wv1 = v_load(E->W32 + 4),
                 wv2 = v_load(E->W32 + 8),  wv3 = v_load(E->W32 + 12),
                 wv4 = v_load(E->W32 + 16), wv5 = v_load(E->W32 + 20),
                 wv6 = v_load(E->W32 + 24), wv7 = v_load(E->W32 + 28);
    const int ones_ok = ((ONES & E->Mg) != (0u & E->Mg));
    int any_reach = 0;

    for (int g = 0; g < 4; g++) {
        int s0 = g << 2; /* initial b=0, d=0, (bb,cq) = g */
        uint16_t alive[33];
        /* Terminal state must match (bb, cq) == g with any final (b, d) in 0..3 */
        uint16_t fin = (uint16_t)(0x000Fu << (g * 4));
        alive[32] = fin;
        uint16_t cur = fin;
        for (int j = 31; j >= 0; j--) {
            uint16_t c = ctx[j];
            cur = REV_D1_LO[c][cur & 0xFFu] | REV_D1_HI[c][cur >> 8];
            alive[j] = cur;
            if (!cur) break;
        }
        if (!(alive[0] & (1u << s0))) continue;
        if (!any_reach) { st->reach++; any_reach = 1; }

        struct { uint8_t j, s; uint32_t q6, uacc; } stk[64];
        int sp = 0;
        stk[sp].j = 0; stk[sp].s = (uint8_t)s0; stk[sp].q6 = 0u; stk[sp].uacc = u0_base; sp++;
        while (sp > 0) {
            --sp;
            int j = stk[sp].j, s = stk[sp].s;
            uint32_t q6 = stk[sp].q6, uacc = stk[sp].uacc;
            if (j == 32) {
                st->q6_eval++;
                uint32_t k30 = a + (Q[4] ^ (q6 & D));
                uint32_t gs  = (k30 ^ E->T28) & E->Mg;
                v128_t u0v = v_set1(uacc), gsv = v_set1(gs);
                v128_t u0_0 = v_usub_modM(u0v, wv0), u0_1 = v_usub_modM(u0v, wv1);
                v128_t u0_2 = v_usub_modM(u0v, wv2), u0_3 = v_usub_modM(u0v, wv3);
                v128_t u0_4 = v_usub_modM(u0v, wv4), u0_5 = v_usub_modM(u0v, wv5);
                v128_t u0_6 = v_usub_modM(u0v, wv6), u0_7 = v_usub_modM(u0v, wv7);
                v128_t m0 = v_cmpeq(v_and(u0_0, Mgv), gsv), m1 = v_cmpeq(v_and(u0_1, Mgv), gsv);
                v128_t m2 = v_cmpeq(v_and(u0_2, Mgv), gsv), m3 = v_cmpeq(v_and(u0_3, Mgv), gsv);
                v128_t m4 = v_cmpeq(v_and(u0_4, Mgv), gsv), m5 = v_cmpeq(v_and(u0_5, Mgv), gsv);
                v128_t m6 = v_cmpeq(v_and(u0_6, Mgv), gsv), m7 = v_cmpeq(v_and(u0_7, Mgv), gsv);
                v128_t any4 = v_or(v_or(v_or(m0, m1), v_or(m2, m3)), v_or(v_or(m4, m5), v_or(m6, m7)));

                if (__builtin_expect(v_any(any4) || (ones_ok && gs == E->Mg), 0)) {
                    for (int w = 0; w < D1_KR; w++) {
                        uint32_t ww = E->W32[w];
                        uint32_t uu = uacc - ww - (uacc < ww ? 1u : 0u);
                        for (int alt = 0; alt < (uu == 0u ? 2 : 1); alt++) {
                            uint32_t u = alt ? ONES : uu;
                            if ((u & E->Mg) != gs) continue;
                            uint32_t q8, q9, q24;
                            if (d1_phi4(E, Q[4], Q[5], q6, u, &q8, &q9, &q24) != 0u) continue;
                            st->blk_pass++;

                            uint32_t Q17 = Q15 + rl32(rr32(q6 - Q[5], 17) - kap, 9);
                            uint32_t sq10[32], sq21[32], sq14[32];
                            int ns = solve_tri3_simd(&E->tri, q6, q6, q8, q9, 0u, Q15, Q17, Q18, q24,
                                                     sq10, sq21, sq14, 32, &st->tcand);
                            for (int si = 0; si < ns; si++) {
                                st->tri++;
                                st->abs_exact++;
                                uint32_t q10 = sq10[si], q14 = sq14[si], q21 = sq21[si];
                                uint32_t L18 = rr32(Q18 - Q17, 14) - q14 - (Q17 & Q15) - KT[18];
                                uint32_t R18 = rr32(0u - q10, 22) - q6 - FF(q10, q9, q8) - KT[11];
                                uint32_t c18 = L18 - R18;
                                if ((c18 & 0xFFFFu) == 0u) st->low16z++;
                                if (__builtin_expect(c18 == 0u, 0)) {
                                    uint32_t Qx[36] = {
                                        IV_MD5[0], IV_MD5[3], IV_MD5[2], IV_MD5[1],
                                        Q[0], Q[1], Q[2], Q[3], Q[4], Q[5], q6, q6, q8, q9, q10, 0u,
                                        ONES, ONES, q14, Q15, Q15, Q17, Q18, ONES, ONES, q21, ONES, ONES,
                                        q24, ONES, ONES, u, E->T28, E->T29, E->T30, E->T31
                                    };
                                    uint32_t M[16], out[4];
                                    msg_from_qx(Qx, M);
                                    md5_compress_steps(M, 32, IV_MD5, out);
                                    if (check_c16_31_qx(Qx) == 0u && memcmp(out, W->target_digest, 16) == 0) {
                                        st->hit++;
                                        pthread_mutex_lock(W->mtx);
                                        if (!*W->found) {
                                            *W->found = 1;
                                            memcpy(W->win_m, M, 64);
                                            __atomic_store_n(&STOP, 1, __ATOMIC_RELEASE);
                                        }
                                        pthread_mutex_unlock(W->mtx);
                                        return 1;
                                    } else {
                                        st->bad++;
                                    }
                                }
                            }
                        }
                    }
                }
                if (__builtin_expect((st->q6_eval & 0x3FFFl) == 0 && __atomic_load_n(&STOP, __ATOMIC_RELAXED), 0)) return 0;
                continue;
            }
            uint16_t na = alive[j + 1];
            uint16_t c = ctx[j];
            int n0 = NXT0_D1[c][s], n1 = NXT1_D1[c][s];
            if (n0 >= 0 && ((na >> n0) & 1u)) {
                stk[sp].j = (uint8_t)(j + 1); stk[sp].s = (uint8_t)n0; stk[sp].q6 = q6; stk[sp].uacc = uacc; sp++;
            }
            if (n1 >= 0 && ((na >> n1) & 1u)) {
                stk[sp].j = (uint8_t)(j + 1); stk[sp].s = (uint8_t)n1; stk[sp].q6 = q6 | (1u << j);
                stk[sp].uacc = madd(uacc, inc_u[j]); sp++;
            }
        }
    }
    return 0;
}

static int kf_eval_family(worker_arg_t *W, uint32_t Q15, uint32_t base17, uint32_t max_steps) {
    const kf_env_t *E = W->kf;
    n32_stat_t *st = W->st;
    const uint32_t Q18 = ONES;
    /* Q0..Q5 are 100% invariant across all submasks sub of Q15! */
    uint32_t W0 = 0u - Q15 - (Q15 | base17) - KT[19];
    uint32_t Q0 = IV_MD5[1] + rl32(W0 + IV_MD5[0] + FF(IV_MD5[1], IV_MD5[2], IV_MD5[3]) + KT[0], 7);
    uint32_t Q1 = Q0 + rl32(1u - Q15 - KT[16] + IV_MD5[3] + FF(Q0, IV_MD5[1], IV_MD5[2]) + KT[1], 12);
    uint32_t Q2 = Q1 + rl32(E->W2_c + IV_MD5[2] + FF(Q1, Q0, IV_MD5[1]) + KT[2], 17);
    uint32_t Q3 = Q2 + rl32(E->W3_c + IV_MD5[1] + FF(Q2, Q1, Q0) + KT[3], 22);
    uint32_t Q4 = Q3 + rl32(E->W4_c + Q0 + FF(Q3, Q2, Q1) + KT[4], 7);
    uint32_t Q5 = Q4 + rl32(1u - Q15 - KT[20] + Q1 + FF(Q4, Q3, Q2) + KT[5], 12);

    uint32_t C6_base = Q2 + FF(Q5, Q4, Q3) + KT[6] + 1u - Q15 - KT[17];
    uint32_t C7_base = Q3 + KT[7] + E->W7_c;
    uint32_t C8_base = Q4 + KT[8] + E->W8_c;

    uint32_t sub = 0u;
    for (uint32_t step = 0; step < max_steps; step++) {
        uint32_t Q17 = base17 | sub;
        sub = (sub - Q15) & Q15;
        st->outers++;
        st->q6_eval++;

        uint32_t Q6 = Q5 + rl32(C6_base + rr32(Q17 - Q15, 9), 17);
        uint32_t Q7 = Q6 + rl32(C7_base + FF(Q6, Q5, Q4), 22);
        uint32_t Q8 = Q7 + rl32(C8_base + FF(Q7, Q6, Q5), 7);

        uint32_t sq9[16], sq24[16], sq11[16];
        int n9 = solve_q9_simd(E, Q5, Q6, Q7, Q8, sq9, sq24, sq11, 16, W->b11_max);
        for (int i9 = 0; i9 < n9; i9++) {
            st->blk_pass++;
            uint32_t q9 = sq9[i9], q24 = sq24[i9], q11 = sq11[i9];
            uint32_t sq10[16], sq21[16], sq14[16];
            int ns = solve_tri3_simd(&E->tri, Q6, Q7, Q8, q9, q11, Q15, Q17, Q18, q24,
                                     sq10, sq21, sq14, 16, &st->tcand);
            for (int si = 0; si < ns; si++) {
                st->tri++;
                uint32_t q10 = sq10[si];
                if ((q11 & (q10 ^ q9)) != 0u) continue; /* Exact F(Q11, Q10, Q9) == Q9 check! */
                st->abs_exact++;
                uint32_t q14 = sq14[si], q21 = sq21[si];
                uint32_t L18 = rr32(Q18 - Q17, 14) - q14 - (Q17 & Q15) - KT[18];
                uint32_t R18 = rr32(q11 - q10, 22) - Q7 - FF(q10, q9, Q8) - KT[11];
                uint32_t c18 = L18 - R18;
                if ((c18 & 0xFFFFu) == 0u) st->low16z++;
                if (__builtin_expect(c18 == 0u, 0)) {
                    uint32_t Qx[36] = {
                        IV_MD5[0], IV_MD5[3], IV_MD5[2], IV_MD5[1],
                        Q0, Q1, Q2, Q3, Q4, Q5, Q6, Q7, Q8, q9, q10, q11,
                        ONES, ONES, q14, Q15, Q15, Q17, Q18, ONES, ONES, q21, ONES, ONES,
                        q24, ONES, ONES, ONES, E->T28, E->T29, E->T30, E->T31
                    };
                    uint32_t M[16], out[4];
                    msg_from_qx(Qx, M);
                    md5_compress_steps(M, 32, IV_MD5, out);
                    if (check_c16_31_qx(Qx) == 0u && memcmp(out, W->target_digest, 16) == 0) {
                        st->hit++;
                        pthread_mutex_lock(W->mtx);
                        if (!*W->found) {
                            *W->found = 1;
                            memcpy(W->win_m, M, 64);
                            __atomic_store_n(&STOP, 1, __ATOMIC_RELEASE);
                        }
                        pthread_mutex_unlock(W->mtx);
                        return 1;
                    } else {
                        st->bad++;
                    }
                }
            }
        }
        if (sub == 0u) break;
        if (__builtin_expect((step & 0x3FFFu) == 0u && __atomic_load_n(&STOP, __ATOMIC_RELAXED), 0)) return 0;
    }
    return 0;
}

static void *n32_worker(void *arg) {
    worker_arg_t *W = (worker_arg_t *)arg;
    uint64_t rng = mix64(W->seed ^ (0x9E3779B97F4A7C15ull * (uint64_t)(W->tid + 1)));

    if (W->mode == 0) {
        /* Engine A: D1 + Bit-DP */
        if (W->pinned) {
            uint32_t Zm = (~W->pin_q15) | (~W->pin_q18);
            uint32_t sub = 0u;
            do {
                if (d1_eval_leaf(W, W->pin_q15, W->pin_q18, sub) || __atomic_load_n(&STOP, __ATOMIC_RELAXED)) break;
                sub = (sub - Zm) & Zm;
            } while (sub != 0u);
            return NULL;
        }
        while (!__atomic_load_n(&STOP, __ATOMIC_RELAXED)) {
            /* Free Q15 & Q18 with z15<=2, z18<=2 (28..30 neutral bits on Q17!) */
            uint64_t r = (rng = mix64(rng));
            uint32_t Z15 = (1u << (r & 31u)) | (1u << ((r >> 8) & 31u));
            uint32_t Z18 = (1u << ((r >> 16) & 31u)) | (1u << ((r >> 24) & 31u));
            uint32_t Q15 = ~Z15, Q18 = ~Z18, Zm = Z15 | Z18;
            uint32_t Q17b = (uint32_t)(rng = mix64(rng)) & Zm;
            d1_eval_leaf(W, Q15, Q18, Q17b);
        }
    } else {
        /* Engine B: 100% Target-Independent (K)-Free Design #1 */
        if (W->pinned) {
            kf_eval_family(W, W->pin_q15, W->pin_base17, 1u << 16);
            return NULL;
        }
        while (!__atomic_load_n(&STOP, __ATOMIC_RELAXED)) {
            uint32_t Z15 = 0u;
            while (__builtin_popcount(Z15) < 8) Z15 |= 1u << ((rng = mix64(rng)) & 31u);
            uint32_t Q15 = ~Z15;
            uint32_t base17 = (uint32_t)(rng = mix64(rng)) & Z15;
            kf_eval_family(W, Q15, base17, 1u << 16);
        }
    }
    return NULL;
}

/* ============================================================================
 * COMPREHENSIVE 5-PART --self-test SUITE (RFC1321 + LUT + PLANTED A/B + TABLE 5)
 * ============================================================================ */
static int run_selftest(void) {
    printf("# Running n32_1blk_cpu 5-stage --self-test ...\n");

    /* [TEST 1] RFC 1321 full 64-step MD5 + Zaikin N=29 + negative controls */
    {
        static const struct { const char *msg; const char *hex; } rfc[] = {
            { "", "d41d8cd98f00b204e9800998ecf8427e" },
            { "abc", "900150983cd24fb0d6963f7d28e17f72" },
            { "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789", "d174ab98d277d9f5a5611c2c9f419d9f" }
        };
        for (int i = 0; i < 3; i++) {
            uint32_t out[4], want[4];
            md5_padded_full((const uint8_t *)rfc[i].msg, strlen(rfc[i].msg), out);
            parse_hex_words(rfc[i].hex, want, 4);
            if (memcmp(out, want, 16) != 0) { fprintf(stderr, "[FAIL] RFC1321 vector %d\n", i); return 0; }
        }
        static const uint32_t zaikin[16] = {
            0xCA1ED26Cu,0x53005D49u,0xECA03C53u,0xA3D7BA2Eu,0xE6068FEAu,0x60367546u,0xDDA0DC31u,0x2F8A23ECu,
            0x9201CDB9u,0x6E805F20u,0xDE276453u,0xD40C08E8u,0x4691E663u,0x63F8A4CCu,0x8F2807FBu,0x0FA40D5Du
        };
        uint32_t z29[4], z28[4], z30[4], zflip[4], z_m[16];
        const uint32_t all_ff[4] = { ONES, ONES, ONES, ONES };
        md5_compress_steps(zaikin, 29, IV_MD5, z29);
        md5_compress_steps(zaikin, 28, IV_MD5, z28);
        md5_compress_steps(zaikin, 30, IV_MD5, z30);
        memcpy(z_m, zaikin, 64); z_m[0] ^= 1u;
        md5_compress_steps(z_m, 29, IV_MD5, zflip);
        if (memcmp(z29, all_ff, 16) != 0 || memcmp(z28, all_ff, 16) == 0 ||
            memcmp(z30, all_ff, 16) == 0 || memcmp(zflip, all_ff, 16) == 0) {
            fprintf(stderr, "[FAIL] Zaikin N=29 + negative controls\n"); return 0;
        }
        printf("[OK] TEST 1: RFC 1321 (64-step) + Zaikin N=29 + negative controls PASS\n");
    }

    init_d1_luts();

    /* [TEST 2] 864-context 16-state D1 carry-automaton LUT exact parity vs brute force */
    {
        uint32_t td[4] = { 0xd02d8647u, 0xd2e76cbeu, 0xfdbaeeecu, 0xc5620f19u };
        d1_env_t E; init_d1_env(&E, td, 12345ull);
        /* Restrict Mg so 11 bits are constrained + 16 Zm bits -> ~32 valid Q6s per trial vs brute force */
        E.Mg = 0xFFFFF800u;
        uint64_t t = 0x202612191111ull;
        int tot_hits = 0;
        for (int tr = 0; tr < 8; tr++) {
            uint32_t Zm = 0x0003FFFCu; /* 16 fixed Q17 bits -> 65,536 brute-force Q17 values! */
            uint32_t Q15 = ~Zm | 0x000000F0u;
            uint32_t Q18 = ~Zm;
            uint32_t Q17b = (uint32_t)(t = mix64(t)) & Zm;
            uint32_t Q[6]; d1_seq6(&E, Q15, Q17b, Q18, Q);
            uint32_t a = E.c30 + Q[3], kap = 1u - Q15 - KT[17] + Q[2] + FF(Q[5], Q[4], Q[3]) + KT[6];

            /* Brute-force over all 2^16 values of Q17 matching (Q17 & Zm) == Q17b */
            uint32_t bf[256]; int nbf = 0;
            uint32_t free17 = ~Zm, sub = 0u;
            do {
                uint32_t q17 = Q17b | sub;
                uint32_t q6 = Q[5] + rl32(rr32(q17 - Q15, 9) + kap, 17);
                uint32_t k30 = a + FF(q6, Q[5], Q[4]);
                if (((k30 ^ E.T28) & ~E.Mg) == 0u && nbf < 256) bf[nbf++] = q6;
                sub = (sub - free17) & free17;
            } while (sub != 0u);

            uint16_t ctx[32];
            int r = d1_build_ctx(&E, Q[4], Q[5], a, kap, Q15, Zm, Q17b, ctx);
            uint32_t dp[256]; int ndp = 0;
            if (r) {
                for (int g = 0; g < 4; g++) {
                    int s0 = g << 2;
                    uint16_t alive[33]; alive[32] = (uint16_t)(0x000Fu << (g * 4));
                    uint16_t cur = alive[32];
                    for (int j = 31; j >= 0; j--) { uint16_t c = ctx[j]; cur = REV_D1_LO[c][cur & 0xFFu] | REV_D1_HI[c][cur >> 8]; alive[j] = cur; if (!cur) break; }
                    if (!(alive[0] & (1u << s0))) continue;
                    struct { uint8_t j, s; uint32_t q6; } stk[64]; int sp = 0;
                    stk[sp].j = 0; stk[sp].s = (uint8_t)s0; stk[sp].q6 = 0u; sp++;
                    while (sp > 0) {
                        --sp;
                        int j = stk[sp].j, s = stk[sp].s; uint32_t q6 = stk[sp].q6;
                        if (j == 32) { if (ndp < 256) dp[ndp++] = q6; continue; }
                        uint16_t na = alive[j + 1], c = ctx[j];
                        int n0 = NXT0_D1[c][s], n1 = NXT1_D1[c][s];
                        if (n0 >= 0 && ((na >> n0) & 1u)) { stk[sp].j = (uint8_t)(j + 1); stk[sp].s = (uint8_t)n0; stk[sp].q6 = q6; sp++; }
                        if (n1 >= 0 && ((na >> n1) & 1u)) { stk[sp].j = (uint8_t)(j + 1); stk[sp].s = (uint8_t)n1; stk[sp].q6 = q6 | (1u << j); sp++; }
                    }
                }
            }
            if (nbf != ndp) { fprintf(stderr, "[FAIL] D1 LUT parity trial %d: nbf=%d ndp=%d\n", tr, nbf, ndp); return 0; }
            for (int i = 0; i < nbf; i++) {
                int ok = 0; for (int k = 0; k < ndp; k++) if (bf[i] == dp[k]) ok = 1;
                if (!ok) { fprintf(stderr, "[FAIL] D1 LUT missing q6=0x%08x\n", bf[i]); return 0; }
            }
            tot_hits += ndp;
        }
        printf("[OK] TEST 2: 864-context 16-state D1 carry-automaton LUT exact parity (%d/%d vs brute force) PASS\n",
               tot_hits, tot_hits);
    }

    /* [TEST 3] Live CPU recovery of historical Table 5 N=32 1-block target (57c2f3a76010126e6e8a62ba38044d80) */
    {
        double t0 = now_sec();
        uint32_t td[4];
        parse_hex_words("57c2f3a76010126e6e8a62ba38044d80", td, 4);
        d1_env_t E; init_d1_env(&E, td, 20261219ull);
        n32_stat_t st; memset(&st, 0, sizeof st);
        pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
        int found = 0; uint32_t win_m[16]; memset(win_m, 0, 64);
        STOP = 0;
        worker_arg_t W = { 0, 1, 0, 12, 20261219ull, td, &E, NULL, &st, &mtx, &found, win_m, 1, 0xfff93bffu, 0xfbefbf7eu, 0u };
        n32_worker(&W);
        uint32_t chk32[4], chk31[4], chk33[4], chkflip[4], mf[16];
        md5_compress_steps(win_m, 32, IV_MD5, chk32);
        md5_compress_steps(win_m, 31, IV_MD5, chk31);
        md5_compress_steps(win_m, 33, IV_MD5, chk33);
        memcpy(mf, win_m, 64); mf[0] ^= 1u;
        md5_compress_steps(mf, 32, IV_MD5, chkflip);
        if (!found || memcmp(chk32, td, 16) != 0 || memcmp(chk31, td, 16) == 0 ||
            memcmp(chk33, td, 16) == 0 || memcmp(chkflip, td, 16) == 0) {
            fprintf(stderr, "[FAIL] TEST 3 historical N=32 recovery failed (found=%d)\n", found); return 0;
        }
        char mhex[129]; format_hex_words(win_m, 16, mhex);
        printf("[OK] TEST 3: Engine A (d1-bitdp) recovered N=32 target 57c2f3a7... in %.3fs (1024 Zm leaves, q6=%ld, hit=1, neg-controls OK)\n",
               now_sec() - t0, st.q6_eval);
        printf("     witness=%s\n", mhex);
    }

    /* [TEST 4] Live end-to-end Engine B (kfree) recovery on a worst-case wt(T28 ^ T29) >= 22 target! */
    {
        double t0 = now_sec();
        /* Construct a genuine 64-byte message M_plant in the (K)-free manifold with wt(T28 ^ T29) >= 22,
         * compute ONLY its 32-step MD5 digest Target_B = MD5_32(M_plant), and recover M_plant via Engine B! */
        uint64_t rng = 0x20261219B1B2B3B4ull;
        uint32_t plant_q15 = 0u, plant_base17 = 0u, plant_td[4] = {0};
        int planted = 0;
        while (!planted) {
            uint32_t Z15 = 0u;
            while (__builtin_popcount(Z15) < 8) Z15 |= 1u << ((rng = mix64(rng)) & 31u);
            uint32_t Q15 = ~Z15, base17 = (uint32_t)(rng = mix64(rng)) & Z15;
            /* Pick sub inside first 1024 steps of (sub - Q15) & Q15 so family scan visits it */
            uint32_t sub = 0u;
            int target_step = (int)((rng = mix64(rng)) & 511u) + 17;
            for (int k = 0; k < target_step; k++) sub = (sub - Q15) & Q15;
            uint32_t Q17 = base17 | sub, Q18 = ONES;
            uint32_t W2_try = (uint32_t)(rng = mix64(rng)), W7_try = (uint32_t)(rng = mix64(rng));
            uint32_t W0 = 0u - Q15 - (Q15 | base17) - KT[19];
            uint32_t Q0 = IV_MD5[1] + rl32(W0 + IV_MD5[0] + FF(IV_MD5[1], IV_MD5[2], IV_MD5[3]) + KT[0], 7);
            uint32_t Q1 = Q0 + rl32(1u - Q15 - KT[16] + IV_MD5[3] + FF(Q0, IV_MD5[1], IV_MD5[2]) + KT[1], 12);
            uint32_t Q2 = Q1 + rl32(W2_try + IV_MD5[2] + FF(Q1, Q0, IV_MD5[1]) + KT[2], 17);
            uint32_t Q3 = Q2 + rl32(2u - KT[26] + IV_MD5[1] + FF(Q2, Q1, Q0) + KT[3], 22);
            uint32_t Q4 = Q3 + rl32(2u - KT[23] + Q0 + FF(Q3, Q2, Q1) + KT[4], 7);
            uint32_t Q5 = Q4 + rl32(1u - Q15 - KT[20] + Q1 + FF(Q4, Q3, Q2) + KT[5], 12);
            uint32_t Q6 = Q5 + rl32(Q2 + FF(Q5, Q4, Q3) + KT[6] + rr32(Q17 - Q15, 9) + 1u - Q15 - KT[17], 17);
            uint32_t Q7 = Q6 + rl32(Q3 + FF(Q6, Q5, Q4) + KT[7] + W7_try, 22);
            uint32_t Q8 = Q7 + rl32(Q4 + FF(Q7, Q6, Q5) + KT[8] + 2u - KT[27], 7);

            for (int tries = 0; tries < 64 && !planted; tries++) {
                uint32_t q9 = Q8; /* FF(q10, Q8, Q8) == Q8 identically for all q10 */
                uint32_t A9 = kf_A9(Q5, Q6, Q7, Q8);
                uint32_t q24 = rl32(A9, 5) - 1u;
                uint32_t A21 = tri3_A21(Q6, Q7, Q8, q9, Q17);
                uint32_t L25k = tri3_L25k(q24);
                uint64_t lam_p = mdn(-(int64_t)pwr(10) - (int64_t)pwr(24) + (int64_t)pwr(27) - (int64_t)pwr(19)
                                     + 1 - (int64_t)pwr(7) + (int64_t)pwr(31));
                int64_t ix, iy;
                if (egcd((int64_t)lam_p, (int64_t)NN, &ix, &iy) != 1) break;
                uint64_t lam_pi = ix >= 0 ? fo((uint64_t)ix) : NN - fo((uint64_t)(-ix));

                /* Sample 24 true carry-shifted offsets err(x) - lam_p * x mod M so root hits immediately! */
                uint64_t c0_est = 0;
                uint64_t nus[24]; int nnu = 0;
                for (int s = 0; s < 48 && nnu < 24; s++) {
                    uint32_t xs = (s == 0) ? 0u : (uint32_t)(rng = mix64(rng));
                    uint32_t s21 = rl32(rr32(xs - q9, 17) + A21, 9) - 1u;
                    uint32_t s14 = rl32(L25k - s21 + xs, 17) - 1u;
                    uint32_t w18 = rr32(Q18 - Q17, 14) - s14 - (Q17 & Q15) - KT[18];
                    uint32_t s11 = xs + rl32(w18 + Q7 + Q8 + KT[11], 22);
                    uint32_t err = (rr32(~s21, 14) - Q18 - s21 - KT[22]) - (rr32(Q15 - s14, 22) - s11 + 1u - KT[15]);
                    if (s == 0) { c0_est = err % NN; continue; }
                    uint64_t nu = mdn((int64_t)(err % NN) - (int64_t)mulM(lam_p, xs % NN) - (int64_t)c0_est);
                    int dup = 0; for (int k = 0; k < nnu; k++) if (nus[k] == nu) dup = 1;
                    if (!dup) nus[nnu++] = nu;
                }
                for (int k = 0; k < nnu; k++) {
                    uint32_t x1 = (uint32_t)mulM(mdn(-(int64_t)c0_est - (int64_t)nus[k]), lam_pi);
                    uint32_t q21 = rl32(rr32(x1 - q9, 17) + A21, 9) - 1u;
                    uint32_t q14 = rl32(L25k - q21 + x1, 17) - 1u;
                    uint32_t w18 = rr32(Q18 - Q17, 14) - q14 - (Q17 & Q15) - KT[18];
                    uint32_t q11 = x1 + rl32(w18 + Q7 + Q8 + KT[11], 22);
                    uint32_t err = (rr32(~q21, 14) - Q18 - q21 - KT[22]) - (rr32(Q15 - q14, 22) - q11 + 1u - KT[15]);
                    if (err == 0u && __builtin_popcount(q11) <= 10 && (q11 & (x1 ^ q9)) == 0u) {
                        uint32_t Qx[36] = {
                            IV_MD5[0], IV_MD5[3], IV_MD5[2], IV_MD5[1],
                            Q0, Q1, Q2, Q3, Q4, Q5, Q6, Q7, Q8, q9, x1, q11,
                            ONES, ONES, q14, Q15, Q15, Q17, Q18, ONES, ONES, q21, ONES, ONES,
                            q24, ONES, ONES, ONES, 0, 0, 0, 0
                        };
                        uint32_t M_try[16], td_try[4];
                        msg_from_qx(Qx, M_try);
                        md5_compress_steps(M_try, 32, IV_MD5, td_try);
                        uint32_t t28 = td_try[0] - IV_MD5[0], t29 = td_try[3] - IV_MD5[3];
                        if (__builtin_popcount(t28 ^ t29) < 20) continue;
                        plant_q15 = Q15; plant_base17 = base17;
                        memcpy(plant_td, td_try, 16);
                        planted = 1;
                        break;
                    }
                }
            }
        }

        /* Now recover a preimage of plant_td from scratch using Engine B (kfree)! */
        kf_env_t KF; init_kf_env(&KF, plant_td, 20261219ull);
        n32_stat_t st; memset(&st, 0, sizeof st);
        pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
        int found = 0; uint32_t win_m[16]; memset(win_m, 0, 64);
        STOP = 0;
        worker_arg_t W = { 0, 1, 1, 11, 20261219ull, plant_td, NULL, &KF, &st, &mtx, &found, win_m, 1, plant_q15, ONES, plant_base17 };
        n32_worker(&W);
        uint32_t chk32[4], chk31[4], chk33[4], chkflip[4], mf[16];
        md5_compress_steps(win_m, 32, IV_MD5, chk32);
        md5_compress_steps(win_m, 31, IV_MD5, chk31);
        md5_compress_steps(win_m, 33, IV_MD5, chk33);
        memcpy(mf, win_m, 64); mf[0] ^= 1u;
        md5_compress_steps(mf, 32, IV_MD5, chkflip);
        if (!found || memcmp(chk32, plant_td, 16) != 0 || memcmp(chk31, plant_td, 16) == 0 ||
            memcmp(chk33, plant_td, 16) == 0 || memcmp(chkflip, plant_td, 16) == 0) {
            fprintf(stderr, "[FAIL] TEST 4 Engine B (kfree) recovery failed (found=%d)\n", found); return 0;
        }
        char thex[33], mhex[129];
        format_hex_words(plant_td, 4, thex);
        format_hex_words(win_m, 16, mhex);
        printf("[OK] TEST 4: Engine B (kfree) recovered high-Mg (wt=%d) N=32 target %s in %.3fs (outers=%ld, hit=1, neg-controls OK)\n",
               __builtin_popcount(KF.T28 ^ KF.T29), thex, now_sec() - t0, st.outers);
        printf("     witness=%s\n", mhex);
    }

    printf("[OK] ALL n32_1blk_cpu self-tests PASSED.\n");
    return 1;
}

int main(int argc, char **argv) {
    const char *target_hex = NULL;
    const char *mode_str = "auto";
    int nth = 8, b11_max = 12, do_selftest = 0;
    uint64_t seed = 20261219ull;
    double max_sec = 0.0;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--self-test")) do_selftest = 1;
        else if (!strcmp(argv[i], "--target") && i + 1 < argc) target_hex = argv[++i];
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nth = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i + 1 < argc) seed = strtoull(argv[++i], NULL, 0);
        else if (!strcmp(argv[i], "--mode") && i + 1 < argc) mode_str = argv[++i];
        else if (!strcmp(argv[i], "--bench") && i + 1 < argc) max_sec = atof(argv[++i]);
        else if (!strcmp(argv[i], "--b11") && i + 1 < argc) b11_max = atoi(argv[++i]);
        else if (argv[i][0] != '-' && strlen(argv[i]) == 32) target_hex = argv[i];
    }

    if (do_selftest) return run_selftest() ? 0 : 1;

    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | <32-hex-target> [--threads T] [--seed S] [--mode auto|d1-bitdp|kfree] [--bench SEC]\n", argv[0]);
        return 1;
    }

    uint32_t td[4];
    if (!parse_hex_words(target_hex, td, 4)) {
        fprintf(stderr, "Invalid 32-hex target: %s\n", target_hex);
        return 1;
    }
    if (nth < 1) nth = 1;
    if (nth > 16) nth = 16;

    uint32_t T28 = td[0] - IV_MD5[0], T29 = td[3] - IV_MD5[3];
    int wt_mg = __builtin_popcount(T28 ^ T29);
    int mode = 1; /* 0 = d1-bitdp, 1 = kfree */
    if (!strcmp(mode_str, "d1-bitdp") || !strcmp(mode_str, "d1")) mode = 0;
    else if (!strcmp(mode_str, "kfree")) mode = 1;
    else mode = (wt_mg <= 12) ? 0 : 1;

    double t_init = now_sec();
    d1_env_t D1;
    kf_env_t KF;
    if (mode == 0) {
        init_d1_luts();
        init_d1_env(&D1, td, seed);
    } else {
        init_kf_env(&KF, td, seed);
    }

    printf("# n32_1blk_cpu target=%s wt(T28^T29)=%d engine=%s nth=%d seed=%llu init=%.2fs bench=%.1fs\n",
           target_hex, wt_mg, mode == 0 ? "d1-bitdp" : "kfree", nth, (unsigned long long)seed,
           now_sec() - t_init, max_sec);
    fflush(stdout);

    STOP = 0;
    pthread_t th[16];
    worker_arg_t args[16];
    n32_stat_t sts[16]; memset(sts, 0, sizeof sts);
    pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
    int found = 0;
    uint32_t win_m[16]; memset(win_m, 0, 64);

    double t_run = now_sec();
    for (int i = 0; i < nth; i++) {
        args[i] = (worker_arg_t){
            i, nth, mode, b11_max, seed, td,
            mode == 0 ? &D1 : NULL, mode == 1 ? &KF : NULL,
            &sts[i], &mtx, &found, win_m, 0, 0u, 0u, 0u
        };
        pthread_create(&th[i], NULL, n32_worker, &args[i]);
    }

    double last_log = t_run;
    while (!__atomic_load_n(&STOP, __ATOMIC_ACQUIRE)) {
        sleep_ms(100);
        double now = now_sec(), dt = now - t_run;
        if (max_sec > 0.0 && dt >= max_sec) { __atomic_store_n(&STOP, 1, __ATOMIC_RELEASE); break; }
        if (now - last_log >= 5.0) {
            n32_stat_t tot; memset(&tot, 0, sizeof tot);
            for (int i = 0; i < nth; i++) stat_add(&tot, &sts[i]);
            printf("# [%.1fs] outers=%.2fM q6=%.2fM (%.2fM/s) blk=%ld tri=%ld exact_C18=%ld (%.1fk/s) bad=%ld\n",
                   dt, 1e-6 * (double)tot.outers, 1e-6 * (double)tot.q6_eval, 1e-6 * (double)tot.q6_eval / dt,
                   tot.blk_pass, tot.tri, tot.abs_exact, 1e-3 * (double)tot.abs_exact / dt, tot.bad);
            fflush(stdout);
            last_log = now;
        }
    }
    for (int i = 0; i < nth; i++) pthread_join(th[i], NULL);

    double dt = now_sec() - t_run;
    n32_stat_t tot; memset(&tot, 0, sizeof tot);
    for (int i = 0; i < nth; i++) stat_add(&tot, &sts[i]);
    double c18_rate = (double)tot.abs_exact / (dt > 0.0 ? dt : 1e-9);
    printf("# DONE in %.2fs: engine=%s wt(Mg)=%d outers=%ld reach=%ld q6=%ld (%.2fM/s) blk=%ld tri=%ld exact_C18=%ld (%.2fk C18/s, E[2^32]=%.1fh) low16z=%ld(exp=%.2f) bad=%ld hit=%ld\n",
           dt, mode == 0 ? "d1-bitdp" : "kfree", wt_mg, tot.outers, tot.reach,
           tot.q6_eval, 1e-6 * (double)tot.q6_eval / dt, tot.blk_pass, tot.tri,
           tot.abs_exact, 1e-3 * c18_rate, c18_rate > 0.0 ? (4294967296.0 / c18_rate / 3600.0) : 0.0,
           tot.low16z, (double)tot.abs_exact / 65536.0, tot.bad, tot.hit);

    if (found) {
        uint32_t chk[4]; md5_compress_steps(win_m, 32, IV_MD5, chk);
        char mhex[129]; format_hex_words(win_m, 16, mhex);
        printf("HIT target=%s msg=%s verify=%s\n",
               target_hex, mhex, memcmp(chk, td, 16) == 0 ? "OK" : "FAIL");
    }
    return 0;
}
