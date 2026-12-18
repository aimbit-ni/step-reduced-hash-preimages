/*
 * n32_2blk_bitdp.c — Two-Stage Bit-DP Algebraic Breakthrough Solver for
 * 2-block (128-byte) 32-step MD5 Preimages (CPU-first, ARM64 NEON / x86_64 SSE4.1).
 *
 * Breakthrough over baseline n32_2blk (W0=8, 256 4-block guesses, ~2^40 work, 7,690s on 3T M1 Max):
 *   Replaces forward Q17 sweep + W0=8 (256 guesses) with exact Two-Stage Bit-DP:
 *     Stage 1: 4-state (b, c) signed-digit Bit-DP finding ALL delta = Q7 - Q6 with wt(Q6 ^ Q7) <= W0
 *              (W0 = 2 => <= 4 guesses [64x fewer!], W0 = 3 => <= 8 guesses [32x fewer!])
 *              compatible with FF(Q6, Q5, Q4) == rr(delta, 22) - C7.
 *     Stage 2: 8-state (ca, cb, cq) 3-carry Bit-DP with 55 KB L1-resident backward-reachability LUT
 *              finding ALL exact (Q6, Q17) solutions in O(1) nodes per hit with ZERO ripple-carry waste.
 *
 * Build (from families/md5/solver/n32_2blk/):
 *   cc -std=c11 -O3 -mcpu=native -Wall -Wextra -Werror n32_2blk_bitdp.c n32_2blk_m1.c -lpthread -lm -o n32_2blk_bitdp
 */

#include "n32_2blk_common.h"

/* ---------------- Target & CV1 state (D1 + Q28=Q29, Q15=Q16=~0) ---------------- */
static uint32_t CV1[4]    = {0x67452301u, 0xEFCDAB89u, 0x98BADCFEu, 0x10325476u};
static uint32_t TARGET[4] = {0, 0, 0, 0};
static uint32_t T28, T29, T30, T31;
static uint32_t w16_c, w29_c, w26_c, w23_c, w30_c, c31_c;

static void update_m2_consts(void) {
    T28 = TARGET[0] - CV1[0];
    T31 = TARGET[1] - CV1[1];
    T30 = TARGET[2] - CV1[2];
    T29 = TARGET[3] - CV1[3];
    if (T28 != T29) {
        fprintf(stderr, "FATAL: M2 requires T28 == T29 (got 0x%08x != 0x%08x)\n", T28, T29);
        exit(1);
    }
    w16_c = 2u - KT[16];
    w29_c = 1u - T28 - KT[29];
    w26_c = 2u - KT[26];
    w23_c = 2u - KT[23];
    w30_c = rr(T30 - T28, 14) + 1u - T28 - KT[30];
    c31_c = rr(T31 - T30, 20) - (T30 & T28) - KT[31];
}

static void q_init(uint32_t *Q) {
    memset(Q, 0, 40 * sizeof(uint32_t));
    Q[IDX(-4)] = CV1[0];
    Q[IDX(-3)] = CV1[3];
    Q[IDX(-2)] = CV1[2];
    Q[IDX(-1)] = CV1[1];
    Q[IDX(11)] = 0u;
    Q[IDX(12)] = Q[IDX(13)] = Q[IDX(15)] = Q[IDX(16)] = 0xFFFFFFFFu;
    Q[IDX(19)] = Q[IDX(20)] = Q[IDX(22)] = Q[IDX(23)] = 0xFFFFFFFFu;
    Q[IDX(25)] = Q[IDX(26)] = 0xFFFFFFFFu;
    Q[IDX(28)] = Q[IDX(29)] = T28;
    Q[IDX(30)] = T30;
    Q[IDX(31)] = T31;
}

static inline uint32_t f_Q0(const uint32_t *Q) {
    uint32_t q18 = Q[IDX(18)];
    uint32_t w19 = rr(0xFFFFFFFFu - q18, 20) + 1u - q18 - KT[19];
    return Q[IDX(-1)] + rl32(w19 + Q[IDX(-4)] + FF(Q[IDX(-1)], Q[IDX(-2)], Q[IDX(-3)]) + KT[0], 7);
}
static inline uint32_t f_Q1(const uint32_t *Q) {
    return Q[IDX(0)] + rl32(w16_c + Q[IDX(-3)] + FF(Q[IDX(0)], Q[IDX(-1)], Q[IDX(-2)]) + KT[1], 12);
}
static inline uint32_t f_Q2(const uint32_t *Q) {
    return Q[IDX(1)] + rl32(w29_c + Q[IDX(-2)] + FF(Q[IDX(1)], Q[IDX(0)], Q[IDX(-1)]) + KT[2], 17);
}
static inline uint32_t f_Q3(const uint32_t *Q) {
    return Q[IDX(2)] + rl32(w26_c + Q[IDX(-1)] + FF(Q[IDX(2)], Q[IDX(1)], Q[IDX(0)]) + KT[3], 22);
}
static inline uint32_t f_Q4(const uint32_t *Q) {
    return Q[IDX(3)] + rl32(w23_c + Q[IDX(0)] + FF(Q[IDX(3)], Q[IDX(2)], Q[IDX(1)]) + KT[4], 7);
}
static inline uint32_t f_Q5_from_X(const uint32_t *Q, uint32_t X) {
    uint32_t w20 = 1u - X - KT[20];
    return Q[IDX(4)] + rl32(w20 + Q[IDX(1)] + FF(Q[IDX(4)], Q[IDX(3)], Q[IDX(2)]) + KT[5], 12);
}
static inline uint32_t f_Q21(const uint32_t *Q) {
    uint32_t a1 = 0x0244b8a1u - Q[IDX(6)] + Q[IDX(17)] - FF(Q[IDX(9)], Q[IDX(8)], Q[IDX(7)]);
    return rl32(a1 + rl32(Q[IDX(10)] - Q[IDX(9)], 15), 9) - 1u;
}
static inline uint32_t f_Q14(const uint32_t *Q) {
    uint32_t c14 = 0xe3423bb6u - Q[IDX(24)] - rl32(Q[IDX(24)], 23);
    return rl32(c14 + Q[IDX(10)] - Q[IDX(21)], 17) - 1u;
}
static inline uint32_t f_C22(const uint32_t *Q) {
    uint32_t k22q = 0x7112219fu - Q[IDX(18)];
    return k22q - Q[IDX(21)] + rl32(Q[IDX(14)], 10) - rl32(Q[IDX(21)], 18);
}
static inline uint32_t f_C18(const uint32_t *Q) {
    return 0x62fe7d6du - Q[IDX(14)] + Q[IDX(7)] + FF(Q[IDX(10)], Q[IDX(9)], Q[IDX(8)])
           - rl32(0u - Q[IDX(10)], 10) - Q[IDX(17)] + rl32(Q[IDX(18)] - Q[IDX(17)], 18);
}

/* ---------------- Runtime globals ---------------- */
static volatile int STOP = 0;

/* ---------------- 4-block solver (C24) ---------------- */
static uint64_t lam4, lam4i;

static inline uint32_t chain4(uint32_t Q5, uint32_t Q7, uint32_t k27, uint32_t u,
                              uint32_t *q8, uint32_t *q9, uint32_t *q24) {
    uint32_t Q8 = Q7 + rl32(rr(u + 1u, 20) + k27, 7);
    uint32_t Q9 = u - c31_c - 1u - Q8 - KT[12];
    uint32_t Q24 = rr(T28 - u, 5) - u - KT[28] + Q9 + KT[13];
    *q8 = Q8; *q9 = Q9; *q24 = Q24;
    return rr(Q24 + 1u, 5) + 2u - KT[24] - rr(Q9 - Q8, 12) + Q5 + KT[9];
}

static inline uint64_t beta4(uint32_t Q5, uint32_t Q7, uint32_t k27) {
    uint64_t c8 = mdn((int64_t)Q7 + (int64_t)pwr(19) + (int64_t)mul(pwr(7), fo(k27)));
    uint64_t c9 = mdn(-(int64_t)c31_c - 1 - (int64_t)KT[12] - (int64_t)c8);
    uint64_t c24 = mdn((int64_t)mul(pwr(27), T28) - KT[28] + (int64_t)c9 + KT[13]);
    return mdn((int64_t)mul(pwr(27), mdn((int64_t)c24 + 1)) + 2 - (int64_t)KT[24]
               - (int64_t)mul(pwr(20), mdn((int64_t)c9 - (int64_t)c8)) + Q5 + KT[9]);
}

#define KMAX 32
typedef struct {
    v128_t wp1;
#if USE_NEON
    v128_t wp;
#else
    v128_t wb;
#endif
} wp_pair_t;

typedef struct {
    uint32_t W4[KMAX];
    wp_pair_t W[KMAX];
} tab_t;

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
#if USE_NEON
        T->W[w].wp = v_set1(wp);
#else
        T->W[w].wb = v_set1(wp ^ 0x80000000u);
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
            uint32_t u = (uint32_t)(t = mix64(t)), a1, a2, a3;
            uint32_t r = chain4(Q5, Q7, k27, u, &a1, &a2, &a3);
            uint32_t Fc = 0u - r;
            uint64_t nu = mdn(0 - (int64_t)mul(lam4, u) - (int64_t)b - (int64_t)fo(Fc));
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

typedef struct { int ncl, KR, nper; uint64_t seed; int next_cl; } tabk_work_t;

static void *tabk_worker(void *arg) {
    tabk_work_t *W = (tabk_work_t *)arg;
    const int HS = 1 << 13;
    uint64_t *hv = malloc(8 * (size_t)HS);
    long *hc = malloc(sizeof(long) * (size_t)HS);
    uint32_t mk = KLB ? (0xFFFFFFFFu >> KLB) : 0xFFFFFFFFu;
    int sh = 32 - KLB;
    uint32_t cm = (1u << KLB) - 1u;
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
            int bi = 0;
            for (int k = 1; k < HS; k++) if (hc[k] > hc[bi]) bi = k;
            w4[w] = (uint32_t)mul(hv[bi], lam4i);
            hc[bi] = -1;
        }
        tab_fuellen(&TABK[cl], w4, W->KR);
    }
    free(hv); free(hc);
    return NULL;
}

static void build_tabk(int KR, int nper, uint64_t seed, int nth) {
    int ncl = 1 << (3 * KLB);
    if (TABK) free(TABK);
    TABK = xaligned_alloc(16, (size_t)ncl * sizeof(tab_t));
    tabk_work_t W = { ncl, KR, nper, seed, 0 };
    if (nth <= 1 || ncl < 4) { tabk_worker(&W); return; }
    int nt = nth < 16 ? nth : 16;
    if (nt > ncl) nt = ncl;
    pthread_t th[16];
    for (int i = 0; i < nt; i++) pthread_create(&th[i], NULL, tabk_worker, &W);
    for (int i = 0; i < nt; i++) pthread_join(th[i], NULL);
}

typedef struct { uint32_t u, q8, q9, q24; } wurzel_t;

/* Fast SIMD 4-block solver specialized for small wt(D) <= 4! */
#if USE_NEON
#define BLK_Y1(Av_, Akv_, T_, w_) v_sub(v_sub((Akv_), (T_)->W[(w_)].wp1), v_gt_u32((Av_), (T_)->W[(w_)].wp))
#else
#define BLK_Y1(Abv_, Akv_, T_, w_) _mm_sub_epi32(_mm_sub_epi32((Akv_), (T_)->W[(w_)].wp1), _mm_cmpgt_epi32((Abv_), (T_)->W[(w_)].wb))
#endif

typedef struct {
    v128_t k27v, Q7v, Q6v, C9v, T28v, C24v, C5v, zero, ones_u;
    uint32_t Q5, Q6, Q7, D, k27;
} blkv_t;

static inline void blkv_init(blkv_t *V, uint32_t Q5, uint32_t Q6, uint32_t Q7, uint32_t D, uint32_t k27) {
    V->k27v = v_set1(k27); V->Q7v = v_set1(Q7); V->Q6v = v_set1(Q6);
    V->C9v = v_set1(c31_c + 1u + KT[12]); V->T28v = v_set1(T28);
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
    v128_t t  = v_sub(V->T28v, uv);
    v128_t q24 = v_add(v_add(v_sub(V_ROTL(t, 27), uv), q9), V->C24v);
    v128_t a  = v_add(q24, V->ones_u);
    v128_t b  = v_sub(q9, q8);
    v128_t r  = v_add(v_sub(V_ROTL(a, 27), V_ROTL(b, 20)), V->C5v);
    v128_t ph = v_add(r, v_xor(V->Q6v, Gv));
    int mm = v_mask(v_cmpeq(ph, V->zero)) & m;
    if (__builtin_expect(mm != 0, 0)) {
        uint32_t ul[4], gl[4];
        v_store(ul, uv); v_store(gl, Gv);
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

/* Fast SIMD 4-block for wt(D) == 0 or 1: pack 4 noise entries per vector! */
static int block_small_wt(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR,
                          wurzel_t *out, int maxo, long *ng, const tab_t *T) {
    uint32_t D = Q7 ^ Q6;
    uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8];
    uint64_t b0 = beta4(Q5, Q7, k27);
    int n = 0;
    uint32_t sub = 0;
    const v128_t k27v = v_set1(k27), Q7v = v_set1(Q7), Q6v = v_set1(Q6),
                 C9v = v_set1(c31_c + 1u + KT[12]), T28v = v_set1(T28),
                 C24v = v_set1(KT[13] - KT[28]), C5v = v_set1(Q5 + KT[9] + 2u - KT[24]),
                 ones = v_set1(1u), zero = v_zero(), Dv = v_set1(D);
    do {
        uint32_t G = sub;
        (*ng)++;
        uint64_t bt = mdn((int64_t)b0 + (int64_t)fo(Q6 ^ G));
        uint32_t u0 = (uint32_t)mul(mdn(-(int64_t)bt), lam4i);
        const v128_t u0v = v_set1(u0), Gv = v_set1(G), Q6Gv = v_set1(Q6 ^ G);
        for (int w = 0; w < KR; w += 4) {
            v128_t wv = v_load(T->W4 + w);
            /* uu = u0 >= wv ? u0 - wv : u0 + NN - wv (note NN = 0xFFFFFFFF = -1 mod 2^32) */
            v128_t lt = v_gt_u32(wv, u0v); /* 0xFFFFFFFF if wv > u0, else 0 */
            v128_t uv = v_add(v_sub(u0v, wv), lt); /* u0 - wv - (wv > u0) = u0 - wv + NN if wv > u0 */
            v128_t y1 = v_add(V_ROTL(v_add(uv, ones), 12), k27v);
            v128_t q8 = v_add(V_ROTL(y1, 7), Q7v);
            v128_t eqg = v_cmpeq(v_and(q8, Dv), Gv);
            if (!v_any(eqg)) continue;
            v128_t q9 = v_sub(v_sub(uv, q8), C9v);
            v128_t t  = v_sub(T28v, uv);
            v128_t q24 = v_add(v_add(v_sub(V_ROTL(t, 27), uv), q9), C24v);
            v128_t r  = v_add(v_sub(V_ROTL(v_add(q24, ones), 27), V_ROTL(v_sub(q9, q8), 20)), C5v);
            v128_t ph = v_cmpeq(v_add(r, Q6Gv), zero);
            int mm = v_mask(v_and(eqg, ph));
            if (__builtin_expect(mm != 0, 0)) {
                uint32_t ul[4]; v_store(ul, uv);
                for (int l = 0; l < 4; l++) if ((mm >> l) & 1) {
                    if (w + l >= KR) continue;
                    uint32_t q8s, q9s, q24s;
                    uint32_t rr_ = chain4(Q5, Q7, k27, ul[l], &q8s, &q9s, &q24s);
                    if ((q8s & D) != G) continue;
                    if ((uint32_t)(rr_ + FF(q8s, Q7, Q6)) != 0) continue;
                    if (n < maxo) { out[n].u = ul[l]; out[n].q8 = q8s; out[n].q9 = q9s; out[n].q24 = q24s; }
                    n++;
                }
            }
        }
        (void)Q6v;
        sub = (sub - D) & D;
    } while (sub);
    return n < maxo ? n : maxo;
}

static int block_simd_t(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR,
                        wurzel_t *out, int maxo, long *ng, const tab_t *T) {
    uint32_t D = Q7 ^ Q6;
    int wt = __builtin_popcount(D);
    if (wt < 2) return block_small_wt(Q4, Q5, Q6, Q7, KR, out, maxo, ng, T);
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
        int w = 0;
        for (; w + 4 <= KR; w += 4) {
            v128_t e0 = BLK_Q8(w), e1 = BLK_Q8(w + 1), e2 = BLK_Q8(w + 2), e3 = BLK_Q8(w + 3);
            if (__builtin_expect(v_any(v_or(v_or(e0, e1), v_or(e2, e3))), 0)) {
                v128_t ev[4] = {e0, e1, e2, e3};
                for (int k = 0; k < 4; k++) {
                    int m = v_mask(ev[k]);
                    if (m) n = blk_voll(m, BLK_Y1(Acmp, Akv, T, w + k), Gv, &V, out, n, maxo);
                }
            }
        }
        for (; w < KR; w++) {
            int m = v_mask(BLK_Q8(w));
            if (__builtin_expect(m, 0)) n = blk_voll(m, BLK_Y1(Acmp, Akv, T, w), Gv, &V, out, n, maxo);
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

static int block_simd8_t(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR,
                         wurzel_t *out, int maxo, long *ng, const tab_t *T) {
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
        v128_t Av0 = v_madd_modM_unnorm(Ab, dv0), Av1 = v_madd_modM_unnorm(Ab, dv1);
        v128_t Gv0 = v_or(Gb, Gc0), Gv1 = v_or(Gb, Gc1);
        v128_t Akv0 = v_add(Av0, k27v), Akv1 = v_add(Av1, k27v);
#if USE_NEON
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
        for (; w < KR; w++) {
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

/* ---------------- 3-block solver (C22, Q15=~0) ---------------- */
static uint64_t lam3 = 0x06f7fc00ull, lam3g = 5, lam3r;
static void init_lam3(void) {
    uint64_t Ng = NN / lam3g;
    int64_t xi, yi;
    eg((int64_t)((lam3 / lam3g) % Ng), (int64_t)Ng, &xi, &yi);
    lam3r = (uint64_t)(((xi % (int64_t)Ng) + (int64_t)Ng) % (int64_t)Ng);
}

#define K3MAX 128
static uint32_t W3[K3MAX];
static int K3N = 0;
typedef struct { uint32_t off[K3MAX]; uint16_t beg[6]; } w3_bkt_t;
static w3_bkt_t W3B;

static void w3_bkt_fill(w3_bkt_t *B, const uint32_t *Wt, int Kt) {
    const uint64_t Ng = NN / 5;
    uint32_t tmp[5][K3MAX];
    int cnt[5] = {0, 0, 0, 0, 0};
    for (int w = 0; w < Kt; w++) {
        uint64_t wt = Wt[w];
        uint64_t rw = wt % 5;
        uint64_t qw = wt / 5;
        uint64_t dec = (qw + (rw > 0 ? 1ull : 0ull)) % Ng;
        uint64_t mulv = dec ? (Ng - dec) : 0ull;
        uint32_t woff = (uint32_t)((mulv * lam3r) % Ng);
        tmp[rw][cnt[rw]++] = woff;
    }
    int pos = 0;
    for (int r = 0; r < 5; r++) {
        B->beg[r] = (uint16_t)pos;
        for (int i = 0; i < cnt[r]; i++) B->off[pos++] = tmp[r][i];
    }
    B->beg[5] = (uint16_t)pos;
}

static inline uint32_t a1_of(const uint32_t *Q) {
    return 0x0244b8a1u - Q[IDX(6)] + Q[IDX(17)] - FF(Q[IDX(9)], Q[IDX(8)], Q[IDX(7)]);
}

static inline uint64_t b3_of(const uint32_t *Q) {
    uint64_t A1 = mdn((int64_t)a1_of(Q));
    uint64_t c21 = mdn((int64_t)mul(pwr(9), A1) - (int64_t)mul(pwr(24), fo(Q[IDX(9)])) - 1);
    uint64_t t = mdn((int64_t)0x7112219fu - (int64_t)Q[IDX(18)] + (int64_t)mul(pwr(27), 0xe3423bb6u)
                     - (int64_t)mul(mdn((int64_t)pwr(27) + (int64_t)pwr(18)), fo(Q[IDX(24)])) - (int64_t)pwr(10));
    return mdn((int64_t)t - (int64_t)mul(mdn((int64_t)1 + (int64_t)pwr(18) + (int64_t)pwr(27)), c21));
}

typedef struct { uint32_t A1, Q9, C14, K22q; } tri_t;
static inline void tri_init(tri_t *T, const uint32_t *Q) {
    T->A1 = a1_of(Q); T->Q9 = Q[IDX(9)];
    T->C14 = 0xe3423bb6u - Q[IDX(24)] - rl32(Q[IDX(24)], 23);
    T->K22q = 0x7112219fu - Q[IDX(18)];
}

static void build_w3(int K3, int verbose) {
    static uint64_t nv[1 << 16];
    static long nc[1 << 16];
    int n = 0; uint64_t t = 777;
    uint32_t Q[40]; q_init(Q);
    const long tot = 400000;
    for (int i = 0; i < 4000; i++) {
        for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(t = mix64(t));
        Q[IDX(17)] = (uint32_t)(t = mix64(t)); Q[IDX(18)] = (uint32_t)(t = mix64(t)); Q[IDX(24)] = (uint32_t)(t = mix64(t));
        for (int j = 0; j < 100; j++) {
            uint32_t x = (uint32_t)(t = mix64(t));
            Q[IDX(10)] = x; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q);
            uint32_t c = f_C22(Q), s18 = Q[IDX(18)];
            Q[IDX(18)] = s18 + c;
            uint64_t nu = mdn(0 - (int64_t)mul(lam3, x) - (int64_t)b3_of(Q));
            Q[IDX(18)] = s18;
            int k; for (k = 0; k < n; k++) if (nv[k] == nu) { nc[k]++; break; }
            if (k == n && n < (1 << 16)) { nv[n] = nu; nc[n] = 1; n++; }
        }
    }
    int use_k = K3 < n ? K3 : n;
    long cov = 0;
    for (int w = 0; w < use_k; w++) {
        int bi = 0; for (int k = 1; k < n; k++) if (nc[k] > nc[bi]) bi = k;
        W3[w] = (uint32_t)nv[bi]; cov += nc[bi]; nc[bi] = -1;
    }
    K3N = use_k;
    w3_bkt_fill(&W3B, W3, use_k);
    if (verbose) printf("# 3-block noise table: %d distinct nu, top %d cover %.2f%%\n", n, use_k, 100.0 * (double)cov / (double)tot);
}

static inline uint32_t mod_Ng(uint64_t x) {
    /* Exact x % 0x33333333u for x < 0x33333333ull * 0x33333333ull (since Ng = (2^32-1)/5)
     * Use exact 64-bit reciprocal: q = (uint64_t)((__uint128_t)x * 0x5000000050000001ull >> 64) >> 28?
     * Even simpler: 0xFFFFFFFF = 5 * Ng => x mod Ng = ((x mod 0xFFFFFFFF) mod Ng)!
     * Fold x mod (2^32 - 1) first (3 cycles, ZERO division!), then subtract Ng at most 4 times!
     */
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
    const w3_bkt_t *B = &W3B;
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
    tri_t T; tri_init(&T, Q);
    const v128_t A1v = v_set1(T.A1), Q9v = v_set1(T.Q9), C14v = v_set1(T.C14),
                 K22v = v_set1(T.K22q), one = v_set1(1u), zero = v_zero();
    int nv = (nc + 3) & ~3;
    for (int k = nc; k < nv; k++) cand[k] = cand[0];
    for (int k = 0; k < nv; k += 4) {
        v128_t x = v_load(cand + k);
        v128_t q21 = v_sub(V_ROTL(v_add(A1v, V_ROTL(v_sub(x, Q9v), 15)), 9), one);
        v128_t q14 = v_sub(V_ROTL(v_sub(v_add(C14v, x), q21), 17), one);
        v128_t c22 = v_sub(v_add(v_sub(K22v, q21), V_ROTL(q14, 10)), V_ROTL(q21, 18));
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
static int gegenprobe_m2(const uint32_t *Q) {
    uint32_t M[16], Qm[40];
    msg_from_q(Q, M);
    md5_q_cv(M, 32, CV1, Qm);
    for (int r = 0; r < 32; r++) if (Qm[IDX(r)] != Q[IDX(r)]) return r;
    return -1;
}
static uint32_t check_c16_31_mask(const uint32_t *Q) {
    uint32_t W[32], bad = 0;
    for (int t = 0; t < 32; t++) {
        uint32_t f = t < 16 ? FF(Q[IDX(t - 1)], Q[IDX(t - 2)], Q[IDX(t - 3)])
                            : GG(Q[IDX(t - 1)], Q[IDX(t - 2)], Q[IDX(t - 3)]);
        W[t] = rr(Q[IDX(t)] - Q[IDX(t - 1)], SH[t]) - Q[IDX(t - 4)] - f - KT[t];
    }
    for (int t = 16; t < 32; t++) if (W[t] != W[(5 * t + 1) % 16]) bad |= 1u << (t - 16);
    return bad;
}

/* ============================================================================
 * TWO-STAGE EXACT BIT-DP (THE ALGEBRAIC BREAKTHROUGH)
 * ============================================================================ */

/* --- Stage 2 LUT: 3-carry Q6 -> Q17 (Q15 = 0xFFFFFFFF in n32_2blk -> q15_b = 1 always!) ---
 * Wait: let's keep q15_b parameterized (0 or 1) so the exact same LUT works for N33-T too!
 * Context index:
 *   bits 0..2: (q5_b) | (c6_b << 1) | (q15_b << 2)    (8)
 *   q6_mode  in {0:free, 1:0, 2:1}                    (3)
 *   q17_mode in {0:free, 1:0, 2:1}                    (3)
 *   rmode    in {0:normal, 1:j==8(cq=0), 2:j==17(cb=0)} (3)
 * Total = 8 * 9 * 3 = 216 contexts!
 * REV_Q6[216][256] = 55,296 bytes (fits in L1D cache!).
 */
static uint8_t REV_Q6[216][256];
static int8_t  NXT0_Q6[216][8];
static int8_t  NXT1_Q6[216][8];

static inline int q6_ctx_idx(int q5_b, int c6_b, int q15_b, int q6_m, int q17_m, int rmode) {
    return ((((rmode * 3 + q17_m) * 3 + q6_m) << 3) | (q15_b << 2) | (c6_b << 1) | q5_b);
}

static void init_q6_lut(void) {
    for (int rmode = 0; rmode < 3; rmode++) {
        for (int q17_m = 0; q17_m < 3; q17_m++) {
            for (int q6_m = 0; q6_m < 3; q6_m++) {
                for (int b3 = 0; b3 < 8; b3++) {
                    int q5_b = b3 & 1, c6_b = (b3 >> 1) & 1, q15_b = (b3 >> 2) & 1;
                    int ctx = q6_ctx_idx(q5_b, c6_b, q15_b, q6_m, q17_m, rmode);
                    for (int s = 0; s < 8; s++) {
                        NXT0_Q6[ctx][s] = -1;
                        NXT1_Q6[ctx][s] = -1;
                        int ca = s & 1;
                        int cb = (rmode == 2) ? 0 : ((s >> 1) & 1);
                        int cq = (rmode == 1) ? 0 : ((s >> 2) & 1);
                        for (int q6_b = 0; q6_b <= 1; q6_b++) {
                            if (q6_m && q6_b != (q6_m - 1)) continue;
                            int a_b = q6_b ^ q5_b ^ ca;
                            int ca_n = (a_b + q5_b + ca) >> 1;
                            int b_b = a_b ^ c6_b ^ cb;
                            int cb_n = (b_b + c6_b + cb) >> 1;
                            int sq = q15_b + b_b + cq;
                            int q17_b = sq & 1;
                            int cq_n = sq >> 1;
                            if (q17_m && q17_b != (q17_m - 1)) continue;
                            int ns = ca_n | (cb_n << 1) | (cq_n << 2);
                            if (q6_b == 0) NXT0_Q6[ctx][s] = (int8_t)ns;
                            else           NXT1_Q6[ctx][s] = (int8_t)ns;
                        }
                    }
                    for (int na = 0; na < 256; na++) {
                        uint8_t m = 0;
                        for (int s = 0; s < 8; s++) {
                            int a = NXT0_Q6[ctx][s], b = NXT1_Q6[ctx][s];
                            if ((a >= 0 && ((na >> a) & 1)) || (b >= 0 && ((na >> b) & 1)))
                                m |= (uint8_t)(1u << s);
                        }
                        REV_Q6[ctx][na] = m;
                    }
                }
            }
        }
    }
}

/* --- Stage 1 LUT: 4-state (b, c) exact signed-digit delta Bit-DP ---
 * Context: (c7_j) | (con << 1) | (req << 2) | ((j == 10) << 3)  (16 contexts).
 * For each (ctx, st, e_idx in {0:0, 1:+1, 2:-1}): valid next state nst (or -1) and r_bit.
 */
static int8_t D_NST[16][4][3];
static uint8_t D_RBIT[16][4][3];

static void init_delta_lut(void) {
    static const int E[3] = {0, 1, -1};
    for (int ctx = 0; ctx < 16; ctx++) {
        int c7_j = ctx & 1, con = (ctx >> 1) & 1, req = (ctx >> 2) & 1, j10 = (ctx >> 3) & 1;
        for (int st = 0; st < 4; st++) {
            int b = j10 ? 0 : (st & 1);
            int c = st >> 1;
            for (int ei = 0; ei < 3; ei++) {
                int s1 = E[ei] - b;
                int v = s1 & 1;
                int bn = (s1 < 0) ? 1 : 0;
                int s2 = v - c7_j - c;
                int rb = s2 & 1;
                if (con && rb != req) {
                    D_NST[ctx][st][ei] = -1;
                    D_RBIT[ctx][st][ei] = 0;
                } else {
                    int cn = (s2 < 0) ? 1 : 0;
                    D_NST[ctx][st][ei] = (int8_t)(bn | (cn << 1));
                    D_RBIT[ctx][st][ei] = (uint8_t)rb;
                }
            }
        }
    }
}

/* ---------------- Stats & Worker Context ---------------- */
typedef struct {
    long leaves, kept_leaves, deltas, q2_calls, acc, guesses, blk, tcand, tri, hit, bad, c16_31_bad, chk;
    long c18_low16_zero;
} stat_t;

static void stat_add(stat_t *a, const stat_t *b) {
    a->leaves += b->leaves; a->kept_leaves += b->kept_leaves; a->deltas += b->deltas;
    a->q2_calls += b->q2_calls; a->acc += b->acc; a->guesses += b->guesses;
    a->blk += b->blk; a->tcand += b->tcand; a->tri += b->tri;
    a->hit += b->hit; a->bad += b->bad; a->c16_31_bad += b->c16_31_bad; a->chk += b->chk;
    a->c18_low16_zero += b->c18_low16_zero;
}

typedef struct {
    int tid, nth, W0, KR, z_min, z_max, k_min;
    uint32_t *Q;
    stat_t *st;
    pthread_mutex_t *win_mtx;
    uint32_t *global_win_m2;
    int *global_found;
    uint64_t seed;
} m2_ctx_t;

static void fall(m2_ctx_t *C, uint32_t q17, uint32_t Q6, uint32_t Q7) {
    uint32_t *Q = C->Q;
    stat_t *st = C->st;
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
        Q[IDX(27)] = roots[ri].u;
        Q[IDX(8)]  = roots[ri].q8;
        Q[IDX(9)]  = roots[ri].q9;
        Q[IDX(24)] = roots[ri].q24;

        uint32_t sol[64];
        int ns = triple_simd(Q, sol, 64, &st->tcand);
        for (int si = 0; si < ns; si++) {
            Q[IDX(10)] = sol[si];
            Q[IDX(21)] = f_Q21(Q);
            Q[IDX(14)] = f_Q14(Q);
            st->tri++;

            uint32_t c18 = f_C18(Q);
            if ((c18 & 0xFFFFu) == 0) st->c18_low16_zero++;
            if (__builtin_expect(st->chk < 4, 0)) {
                int fd = gegenprobe_m2(Q);
                if ((c18 == 0 && fd != -1) || (c18 != 0 && fd != 18)) st->bad++;
                uint32_t mask = check_c16_31_mask(Q);
                if ((mask & ~(1u << 2)) != 0) st->c16_31_bad++;
                st->chk++;
            }
            if (__builtin_expect(c18 == 0, 0)) {
                uint32_t M2[16], out[4];
                msg_from_q(Q, M2);
                md5_compress_n(M2, 32, CV1, out);
                if (memcmp(out, TARGET, sizeof out) == 0 && gegenprobe_m2(Q) == -1) {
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

/* Stage 2: find all Q6 matching (q6_mask, q6_val) and (q17_mask, q17_val), and feed to fall() */
static void run_stage2(m2_ctx_t *C, uint32_t Q4, uint32_t Q5, uint32_t C6, uint32_t C7,
                       uint32_t q6_mask, uint32_t q6_val, uint32_t q17_mask, uint32_t q17_val) {
    C->st->q2_calls++;
    /* Pre-rotate C6, q17_mask, q17_val so bit j is aligned directly!
     * i_b = (j - 17) & 31 => C6_rot = rl32(C6, 17) has bit j == C6[(j-17)&31]!
     * m_q = (j - 8) & 31  => q17m_rot = rl32(q17_mask, 8), q17v_rot = rl32(q17_val, 8)!
     * Q15 = 0xFFFFFFFF => q15_b = 1 always!
     */
    const uint32_t C6_r = rl32(C6, 17);
    const uint32_t M17_r = rl32(q17_mask, 8);
    const uint32_t V17_r = rl32(q17_val, 8);

    uint8_t ctx[32];
    for (int j = 0; j < 32; j++) {
        int q5_b = (int)((Q5 >> j) & 1u);
        int c6_b = (int)((C6_r >> j) & 1u);
        int q6_m = ((q6_mask >> j) & 1u) ? (1 + (int)((q6_val >> j) & 1u)) : 0;
        int q17_m = ((M17_r >> j) & 1u) ? (1 + (int)((V17_r >> j) & 1u)) : 0;
        int rmode = (j == 8) ? 1 : ((j == 17) ? 2 : 0);
        ctx[j] = (uint8_t)q6_ctx_idx(q5_b, c6_b, 1, q6_m, q17_m, rmode);
    }

    uint8_t alive[33];
    for (int cb0 = 0; cb0 <= 1; cb0++) {
        for (int cq0 = 0; cq0 <= 1; cq0++) {
            int g0 = (cb0 << 1) | (cq0 << 2);
            uint8_t a = (uint8_t)((1u << g0) | (1u << (g0 | 1)));
            alive[32] = a;
            for (int j = 31; j >= 0; j--) {
                a = REV_Q6[ctx[j]][a];
                alive[j] = a;
                if (!a) break;
            }
            if (!(alive[0] & (1u << g0))) continue;

            /* Iterative zero-dead-end DFS (depth <= 32, max stack size <= 64) */
            struct { uint8_t j, s; uint32_t q6; } stk[64];
            int sp = 0;
            stk[sp].j = 0; stk[sp].s = (uint8_t)g0; stk[sp].q6 = 0; sp++;
            while (sp > 0) {
                --sp;
                int j = stk[sp].j;
                int s = stk[sp].s;
                uint32_t q6 = stk[sp].q6;
                if (j == 32) {
                    uint32_t q17 = rl32(rr(q6 - Q5, 17) - C6, 9) - 1u;
                    uint32_t q7  = q6 + rl32(C7 + FF(q6, Q5, Q4), 22);
                    fall(C, q17, q6, q7);
                    if (__builtin_expect(__atomic_load_n(&STOP, __ATOMIC_RELAXED), 0)) return;
                    continue;
                }
                uint8_t na = alive[j + 1];
                int c = ctx[j];
                int n0 = NXT0_Q6[c][s];
                if (n0 >= 0 && ((na >> n0) & 1u)) {
                    stk[sp].j = (uint8_t)(j + 1); stk[sp].s = (uint8_t)n0; stk[sp].q6 = q6; sp++;
                }
                int n1 = NXT1_Q6[c][s];
                if (n1 >= 0 && ((na >> n1) & 1u)) {
                    stk[sp].j = (uint8_t)(j + 1); stk[sp].s = (uint8_t)n1; stk[sp].q6 = q6 | (1u << j); sp++;
                }
            }
        }
    }
}

/* Stage 1 + Stage 2 for one leaf (Q4, Q5, C6, C7, q17_mask, q17_val) */
static void run_leaf_bitdp(m2_ctx_t *C, uint32_t Q4, uint32_t Q5, uint32_t C6, uint32_t C7,
                           uint32_t q17_mask, uint32_t q17_val) {
    C->st->leaves++;
    uint32_t M45 = Q5 ^ Q4;
    uint32_t free_mask = ~M45;
    if (__builtin_popcount(free_mask) < C->k_min) return;
    C->st->kept_leaves++;

    const int W0 = C->W0;
    uint8_t dctx[32];
    for (int j = 0; j < 32; j++) {
        dctx[j] = (uint8_t)(((C7 >> j) & 1u) | (((free_mask >> j) & 1u) << 1)
                            | (((Q4 >> j) & 1u) << 2) | ((j == 10 ? 1u : 0u) << 3));
    }

    uint8_t min_w[33][4];
    for (int b0 = 0; b0 <= 1; b0++) {
        min_w[32][0] = min_w[32][1] = min_w[32][2] = min_w[32][3] = 99;
        min_w[32][b0] = 0;
        min_w[32][b0 | 2] = 0;

        for (int j = 31; j >= 0; j--) {
            int c = dctx[j];
            const uint8_t *nxt = min_w[j + 1];
            uint8_t *cur = min_w[j];
            for (int st = 0; st < 4; st++) {
                uint8_t best = 99;
                int8_t n0 = D_NST[c][st][0];
                if (n0 >= 0 && nxt[n0] < best) best = nxt[n0];
                int8_t n1 = D_NST[c][st][1];
                if (n1 >= 0 && (uint8_t)(nxt[n1] + 1) < best) best = (uint8_t)(nxt[n1] + 1);
                int8_t n2 = D_NST[c][st][2];
                if (n2 >= 0 && (uint8_t)(nxt[n2] + 1) < best) best = (uint8_t)(nxt[n2] + 1);
                cur[st] = best;
            }
        }
        if (min_w[0][b0] > W0) continue;

        /* Zero-dead-end DFS over delta! */
        struct { uint8_t j, st, used; uint32_t r_val, d_mask, d_q6val; } stk[128];
        int sp = 0;
        stk[sp].j = 0; stk[sp].st = (uint8_t)b0; stk[sp].used = 0;
        stk[sp].r_val = 0; stk[sp].d_mask = 0; stk[sp].d_q6val = 0; sp++;

        while (sp > 0) {
            --sp;
            int j = stk[sp].j, st = stk[sp].st, used = stk[sp].used;
            uint32_t r_val = stk[sp].r_val, d_mask = stk[sp].d_mask, d_q6val = stk[sp].d_q6val;
            if (j == 32) {
                uint32_t q6_m45 = (r_val ^ Q4) & M45;
                if (((q6_m45 ^ d_q6val) & (M45 & d_mask)) == 0) {
                    C->st->deltas++;
                    run_stage2(C, Q4, Q5, C6, C7, M45 | d_mask, q6_m45 | d_q6val, q17_mask, q17_val);
                    if (__builtin_expect(__atomic_load_n(&STOP, __ATOMIC_RELAXED), 0)) return;
                }
                continue;
            }
            int c = dctx[j];
            int p = (j + 22) & 31;
            const uint8_t *nxt = min_w[j + 1];
            for (int ei = 0; ei < 3; ei++) {
                int nu = used + (ei != 0);
                if (nu > W0) continue;
                int8_t nst = D_NST[c][st][ei];
                if (nst < 0) continue;
                if (nu + nxt[nst] > W0) continue;
                stk[sp].j = (uint8_t)(j + 1);
                stk[sp].st = (uint8_t)nst;
                stk[sp].used = (uint8_t)nu;
                stk[sp].r_val = r_val | ((uint32_t)D_RBIT[c][st][ei] << j);
                stk[sp].d_mask = d_mask | (ei ? (1u << p) : 0u);
                stk[sp].d_q6val = d_q6val | ((ei == 2) ? (1u << p) : 0u);
                sp++;
            }
        }
    }
}

/* ---------------- Self-test: verify exact 100% set equality vs brute force ---------------- */
static int bitdp_selftest(void) {
    uint64_t t = 0x20261218CAFEBABEull;
    int tot_bf = 0, tot_dp = 0;
    for (int trial = 0; trial < 20; trial++) {
        uint32_t Q4 = (uint32_t)(t = mix64(t)), Q5 = (uint32_t)(t = mix64(t));
        uint32_t C6 = (uint32_t)(t = mix64(t)), C7 = (uint32_t)(t = mix64(t));
        /* Pick q17_mask with z = 17 bits constrained => 15 free bits (32768 brute force) */
        uint32_t q17_mask = 0;
        while (__builtin_popcount(q17_mask) < 17) q17_mask |= 1u << ((uint32_t)(t = mix64(t)) & 31u);
        uint32_t q17_val = (uint32_t)(t = mix64(t)) & q17_mask;
        uint32_t free17 = ~q17_mask;
        int W0 = 5;

        uint32_t bf_hits[4096]; int nbf = 0;
        uint32_t sub = 0;
        do {
            uint32_t q17 = q17_val | sub;
            uint32_t q6 = Q5 + rl32(rl32(q17 + 1u, 23) + C6, 17);
            uint32_t q7 = q6 + rl32(C7 + FF(q6, Q5, Q4), 22);
            if (__builtin_popcount(q6 ^ q7) <= W0 && nbf < 4096) bf_hits[nbf++] = q17;
            sub = (sub - free17) & free17;
        } while (sub);

        /* Run our C Stage 1 + Stage 2 directly and collect hits! */
        uint32_t dp_hits[4096]; int ndp = 0;
        uint32_t M45 = Q5 ^ Q4, free_mask = ~M45;
        uint8_t dctx[32];
        for (int j = 0; j < 32; j++)
            dctx[j] = (uint8_t)(((C7 >> j) & 1u) | (((free_mask >> j) & 1u) << 1)
                                | (((Q4 >> j) & 1u) << 2) | ((j == 10 ? 1u : 0u) << 3));
        uint8_t min_w[33][4];
        for (int b0 = 0; b0 <= 1; b0++) {
            min_w[32][0] = min_w[32][1] = min_w[32][2] = min_w[32][3] = 99;
            min_w[32][b0] = 0; min_w[32][b0 | 2] = 0;
            for (int j = 31; j >= 0; j--) {
                int c = dctx[j];
                for (int st = 0; st < 4; st++) {
                    uint8_t best = 99;
                    for (int ei = 0; ei < 3; ei++) {
                        int8_t ns = D_NST[c][st][ei];
                        if (ns >= 0 && (uint8_t)(min_w[j + 1][ns] + (ei != 0)) < best)
                            best = (uint8_t)(min_w[j + 1][ns] + (ei != 0));
                    }
                    min_w[j][st] = best;
                }
            }
            if (min_w[0][b0] > W0) continue;
            typedef struct { uint8_t j, st, used; uint32_t r_val, d_mask, d_q6val; } dstk_t;
            dstk_t stk[128];
            int sp = 0;
            stk[sp++] = (dstk_t){0, (uint8_t)b0, 0, 0, 0, 0};
            while (sp > 0) {
                dstk_t cur = stk[--sp];
                if (cur.j == 32) {
                    uint32_t q6_m45 = (cur.r_val ^ Q4) & M45;
                    if (((q6_m45 ^ cur.d_q6val) & (M45 & cur.d_mask)) != 0) continue;
                    uint32_t q6_mask = M45 | cur.d_mask, q6_val = q6_m45 | cur.d_q6val;
                    uint32_t C6_r = rl32(C6, 17), M17_r = rl32(q17_mask, 8), V17_r = rl32(q17_val, 8);
                    uint8_t ctx[32];
                    for (int j = 0; j < 32; j++) {
                        int q6_m = ((q6_mask >> j) & 1u) ? (1 + (int)((q6_val >> j) & 1u)) : 0;
                        int q17_m = ((M17_r >> j) & 1u) ? (1 + (int)((V17_r >> j) & 1u)) : 0;
                        int rm = (j == 8) ? 1 : ((j == 17) ? 2 : 0);
                        ctx[j] = (uint8_t)q6_ctx_idx((int)((Q5 >> j) & 1u), (int)((C6_r >> j) & 1u), 1, q6_m, q17_m, rm);
                    }
                    uint8_t alive[33];
                    for (int cb0 = 0; cb0 <= 1; cb0++) for (int cq0 = 0; cq0 <= 1; cq0++) {
                        int g0 = (cb0 << 1) | (cq0 << 2);
                        uint8_t a = (uint8_t)((1u << g0) | (1u << (g0 | 1)));
                        alive[32] = a;
                        for (int j = 31; j >= 0; j--) { a = REV_Q6[ctx[j]][a]; alive[j] = a; if (!a) break; }
                        if (!(alive[0] & (1u << g0))) continue;
                        typedef struct { uint8_t j, s; uint32_t q6; } qstk_t;
                        qstk_t s2[64]; int sp2 = 0;
                        s2[sp2++] = (qstk_t){0, (uint8_t)g0, 0};
                        while (sp2 > 0) {
                            qstk_t c2 = s2[--sp2];
                            if (c2.j == 32) {
                                uint32_t q17 = rl32(rr(c2.q6 - Q5, 17) - C6, 9) - 1u;
                                int dup = 0; for (int k = 0; k < ndp; k++) if (dp_hits[k] == q17) dup = 1;
                                if (!dup && ndp < 4096) dp_hits[ndp++] = q17;
                                continue;
                            }
                            uint8_t na = alive[c2.j + 1];
                            int n0 = NXT0_Q6[ctx[c2.j]][c2.s], n1 = NXT1_Q6[ctx[c2.j]][c2.s];
                            if (n0 >= 0 && ((na >> n0) & 1u)) s2[sp2++] = (qstk_t){(uint8_t)(c2.j + 1), (uint8_t)n0, c2.q6};
                            if (n1 >= 0 && ((na >> n1) & 1u)) s2[sp2++] = (qstk_t){(uint8_t)(c2.j + 1), (uint8_t)n1, c2.q6 | (1u << c2.j)};
                        }
                    }
                    continue;
                }
                int c = dctx[cur.j], p = (cur.j + 22) & 31;
                for (int ei = 0; ei < 3; ei++) {
                    int nu = cur.used + (ei != 0);
                    if (nu > W0) continue;
                    int8_t nst = D_NST[c][cur.st][ei];
                    if (nst < 0 || nu + min_w[cur.j + 1][nst] > W0) continue;
                    stk[sp++] = (dstk_t){(uint8_t)(cur.j + 1), (uint8_t)nst, (uint8_t)nu,
                        cur.r_val | ((uint32_t)D_RBIT[c][cur.st][ei] << cur.j),
                        cur.d_mask | (ei ? (1u << p) : 0u),
                        cur.d_q6val | ((ei == 2) ? (1u << p) : 0u)};
                }
            }
        }
        if (nbf != ndp) {
            fprintf(stderr, "SELFTEST FAIL trial %d: nbf=%d ndp=%d\n", trial, nbf, ndp);
            return 0;
        }
        for (int i = 0; i < nbf; i++) {
            int ok = 0; for (int j = 0; j < ndp; j++) if (bf_hits[i] == dp_hits[j]) ok = 1;
            if (!ok) { fprintf(stderr, "SELFTEST FAIL trial %d: nbf=%d ndp=%d missing 0x%08x\n", trial, nbf, ndp, bf_hits[i]); return 0; }
        }
        tot_bf += nbf; tot_dp += ndp;
    }
    printf("# [OK] Bit-DP self-test PASS: 20/20 leaves EXACT (%d/%d hits vs brute force)\n", tot_dp, tot_bf);
    return 1;
}

/* ---------------- Worker thread: EXACT without-replacement Gosper enumeration ---------------- */
static inline uint32_t next_comb(uint32_t x) {
    uint32_t u = x & (0u - x);
    uint32_t v = x + u;
    if (v == 0) return 0;
    return v + (((v ^ x) / u) >> 2);
}

static pthread_mutex_t g_work_mtx = PTHREAD_MUTEX_INITIALIZER;
static int g_z_cur = 7;
static int g_z_max = 11;
static uint32_t g_comb_cur = 0;

static int get_q18_batch(uint32_t *out, int cap, int *out_z) {
    pthread_mutex_lock(&g_work_mtx);
    int n = 0;
    while (n == 0 && g_z_cur <= g_z_max) {
        if (g_comb_cur == 0) g_comb_cur = (1u << g_z_cur) - 1u;
        *out_z = g_z_cur;
        while (n < cap && g_comb_cur != 0) {
            out[n++] = g_comb_cur;
            uint32_t nxt = next_comb(g_comb_cur);
            if (nxt <= g_comb_cur) { g_comb_cur = 0; g_z_cur++; break; }
            g_comb_cur = nxt;
        }
    }
    pthread_mutex_unlock(&g_work_mtx);
    return n;
}

static void *m2_worker(void *arg) {
    m2_ctx_t *C = (m2_ctx_t *)arg;
    uint32_t Q[40];
    q_init(Q);
    C->Q = Q;

    uint32_t batch[256];
    int z = 0;
    while (!__atomic_load_n(&STOP, __ATOMIC_RELAXED)) {
        int nb = get_q18_batch(batch, 256, &z);
        if (nb == 0) break;
        const uint32_t nsub = 1u << z;
        for (int bi = 0; bi < nb; bi++) {
            uint32_t inv_q18 = batch[bi];
            uint32_t q18 = ~inv_q18;
            Q[IDX(18)] = q18;
            Q[IDX(0)] = f_Q0(Q);
            Q[IDX(1)] = f_Q1(Q);
            Q[IDX(2)] = f_Q2(Q);
            Q[IDX(3)] = f_Q3(Q);
            Q[IDX(4)] = f_Q4(Q);
            const uint32_t Q2 = Q[IDX(2)], Q3 = Q[IDX(3)], Q4 = Q[IDX(4)];
            const uint32_t C7 = w30_c + Q3 + KT[7];

            uint32_t sub = 0;
            for (uint32_t si = 0; si < nsub; si++) {
                uint32_t X = q18 | sub;
                uint32_t Q5 = f_Q5_from_X(Q, X);
                Q[IDX(5)] = Q5;
                uint32_t C6 = (2u - KT[17]) + Q2 + FF(Q5, Q4, Q3) + KT[6];
                run_leaf_bitdp(C, Q4, Q5, C6, C7, inv_q18, sub);
                if (__builtin_expect(__atomic_load_n(&STOP, __ATOMIC_RELAXED), 0)) return NULL;
                sub = (sub - inv_q18) & inv_q18;
            }
        }
    }
    return NULL;
}

/* ---------------- Main ---------------- */
int main(int argc, char **argv) {
    const char *target_hex = NULL;
    int nth = 8, W0 = 2, KR = 48, K3 = 36, z = 8, k_min = 16;
    double max_sec = 0.0;
    uint64_t seed = 20261218ull;
    int skip_m1 = 0;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--target") && i + 1 < argc) target_hex = argv[++i];
        else if (!strcmp(argv[i], "--threads") && i + 1 < argc) nth = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--W0") && i + 1 < argc) W0 = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--KR") && i + 1 < argc) KR = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--K3") && i + 1 < argc) K3 = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--z") && i + 1 < argc) z = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--kmin") && i + 1 < argc) k_min = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--klb") && i + 1 < argc) KLB = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i + 1 < argc) seed = strtoull(argv[++i], NULL, 0);
        else if (!strcmp(argv[i], "--bench") && i + 1 < argc) max_sec = atof(argv[++i]);
        else if (!strcmp(argv[i], "--skip-m1")) skip_m1 = 1;
    }

    init_q6_lut();
    init_delta_lut();
    if (!bitdp_selftest()) return 1;

    uint32_t M1[16]; memset(M1, 0, sizeof M1);
    if (target_hex) {
        if (!parse_hex_words(target_hex, TARGET, 4)) {
            fprintf(stderr, "Bad --target hex (need 32 hex chars)\n");
            return 1;
        }
    } else {
        /* Default random target: SHA-256("md5-n32-2blk-bitdp-2026") first 16B */
        parse_hex_words("c9a71234e8f05b219d634a78b12e0f45", TARGET, 4);
    }

    double t0 = now_sec();
    if (!skip_m1) {
        uint64_t evals = 0; double m1_s = 0;
        printf("# Phase 1: Finding Block 1 (M1) with T28 == T29 on %d threads...\n", nth);
        fflush(stdout);
        if (n32_2blk_m1_find(TARGET, seed, nth, M1, CV1, &evals, &m1_s) != 0) {
            fprintf(stderr, "M1 search failed\n"); return 1;
        }
        printf("# Phase 1 done in %.2fs (%.2fM evals): T28=T29=0x%08x\n", m1_s, 1e-6 * (double)evals, TARGET[0] - CV1[0]);
    } else {
        /* Synthetic T28==T29 target for pure Phase-2 benchmarking */
        TARGET[3] = CV1[3] + (TARGET[0] - CV1[0]);
    }

    update_m2_consts();
    lam4 = mdn((int64_t)pwr(8) - (int64_t)pwr(14) - (int64_t)pwr(20) - (int64_t)pwr(22));
    { int64_t x, y; eg((int64_t)lam4, (int64_t)NN, &x, &y); lam4i = x >= 0 ? fo((uint64_t)x) : NN - fo((uint64_t)(-x)); }
    init_lam3();
    build_w4(KR);
    if (KLB) build_tabk(KR, 150, seed, nth);
    build_w3(K3, 1);

    printf("# Phase 2: n32_2blk_bitdp nth=%d W0=%d (<=%d guesses) z=%d kmin=%d KR=%d K3=%d KLB=%d bench=%.1fs\n",
           nth, W0, 1 << W0, z, k_min, KR, K3N, KLB, max_sec);
    fflush(stdout);

    if (nth > 16) nth = 16;
    pthread_t th[16];
    m2_ctx_t ctxs[16];
    stat_t sts[16];
    memset(sts, 0, sizeof sts);
    pthread_mutex_t win_mtx = PTHREAD_MUTEX_INITIALIZER;
    uint32_t win_m2[16]; memset(win_m2, 0, sizeof win_m2);
    int global_found = 0;

    g_z_cur = z;
    g_z_max = 11;
    g_comb_cur = 0;
    double t_p2 = now_sec();
    for (int i = 0; i < nth; i++) {
        ctxs[i] = (m2_ctx_t){ i, nth, W0, KR, z, z, k_min, NULL, &sts[i], &win_mtx, win_m2, &global_found, seed };
        pthread_create(&th[i], NULL, m2_worker, &ctxs[i]);
    }

    double last_log = t_p2;
    while (!__atomic_load_n(&STOP, __ATOMIC_ACQUIRE)) {
        usleep(100000);
        double now = now_sec();
        double dt = now - t_p2;
        if (max_sec > 0.0 && dt >= max_sec) {
            __atomic_store_n(&STOP, 1, __ATOMIC_RELEASE);
            break;
        }
        if (now - last_log >= 5.0) {
            stat_t tot; memset(&tot, 0, sizeof tot);
            for (int i = 0; i < nth; i++) stat_add(&tot, &sts[i]);
            printf("# [%.1fs] acc=%.2fM (%.2fM/s) blk=%.2fM tri(C18)=%.2fM (%.2fM/s) guesses/tri=%.1f bad=%ld/%ld\n",
                   dt, 1e-6 * tot.acc, 1e-6 * tot.acc / dt, 1e-6 * tot.blk,
                   1e-6 * tot.tri, 1e-6 * tot.tri / dt,
                   tot.tri ? (double)tot.guesses / (double)tot.tri : 0.0,
                   tot.bad, tot.c16_31_bad);
            fflush(stdout);
            last_log = now;
        }
    }
    for (int i = 0; i < nth; i++) pthread_join(th[i], NULL);

    double dt = now_sec() - t_p2;
    stat_t tot; memset(&tot, 0, sizeof tot);
    for (int i = 0; i < nth; i++) stat_add(&tot, &sts[i]);
    printf("# DONE in %.2fs (total %.2fs): leaves=%ld kept=%ld deltas=%ld q2=%ld acc=%ld blk=%ld tri(C18)=%ld (%.2fM C18/s, E[2^32]=%.1fs) low16z=%ld(exp=%.1f) guesses/tri=%.2f bad=%ld c16_31_bad=%ld hit=%ld\n",
           dt, now_sec() - t0, tot.leaves, tot.kept_leaves, tot.deltas, tot.q2_calls,
           tot.acc, tot.blk, tot.tri, 1e-6 * (double)tot.tri / dt,
           tot.tri ? (4294967296.0 / ((double)tot.tri / dt)) : 0.0,
           tot.c18_low16_zero, (double)tot.tri / 65536.0,
           tot.tri ? (double)tot.guesses / (double)tot.tri : 0.0,
           tot.bad, tot.c16_31_bad, tot.hit);

    if (global_found) {
        uint32_t cv1_chk[4], out_chk[4];
        md5_compress_n(M1, 32, IV_MD5, cv1_chk);
        md5_compress_n(win_m2, 32, skip_m1 ? CV1 : cv1_chk, out_chk);
        printf("HIT target="); print_hex_words(TARGET, 4);
        printf(" msg="); print_hex_words(M1, 16); print_hex_words(win_m2, 16);
        printf(" verify=%s\n", memcmp(out_chk, TARGET, sizeof out_chk) == 0 ? "OK" : "FAIL");
    }
    return 0;
}
