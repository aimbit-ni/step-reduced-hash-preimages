#include "n32_2blk_common.h"

/* ---------------- Target & CV1 state for M2 (D1 + Q28=Q29, Q15=~0) ---------------- */
static uint32_t CV1[4] = {0x67452301u, 0xEFCDAB89u, 0x98BADCFEu, 0x10325476u};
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

/* ---------------- M2 Chain Evaluators ---------------- */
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
static inline uint32_t f_Q5(const uint32_t *Q) {
    uint32_t w20 = 1u - (Q[IDX(17)] | Q[IDX(18)]) - KT[20];
    return Q[IDX(4)] + rl32(w20 + Q[IDX(1)] + FF(Q[IDX(4)], Q[IDX(3)], Q[IDX(2)]) + KT[5], 12);
}
static inline uint32_t f_Q6(const uint32_t *Q) {
    uint32_t w17 = rr(Q[IDX(17)] + 1u, 9) + 2u - KT[17];
    return Q[IDX(5)] + rl32(w17 + Q[IDX(2)] + FF(Q[IDX(5)], Q[IDX(4)], Q[IDX(3)]) + KT[6], 17);
}
static inline uint32_t f_Q7(const uint32_t *Q) {
    return Q[IDX(6)] + rl32(w30_c + Q[IDX(3)] + FF(Q[IDX(6)], Q[IDX(5)], Q[IDX(4)]) + KT[7], 22);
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
static int STOPP_TREFFER = 1;
static int NUM_THREADS = 3;
static pthread_mutex_t io_mtx = PTHREAD_MUTEX_INITIALIZER;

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

static uint64_t beta4(uint32_t Q5, uint32_t Q7, uint32_t k27) {
    uint64_t c8 = mdn((int64_t)Q7 + (int64_t)pwr(19) + (int64_t)mul(pwr(7), fo(k27)));
    uint64_t c9 = mdn(-(int64_t)c31_c - 1 - (int64_t)KT[12] - (int64_t)c8);
    uint64_t c24 = mdn((int64_t)mul(pwr(27), T28) - KT[28] + (int64_t)c9 + KT[13]);
    return mdn((int64_t)mul(pwr(27), mdn((int64_t)c24 + 1)) + 2 - (int64_t)KT[24]
               - (int64_t)mul(pwr(20), mdn((int64_t)c9 - (int64_t)c8)) + Q5 + KT[9]);
}

#define KMAX 128
typedef struct {
    v128_t wp1;
#if USE_NEON || USE_SCALAR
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
#if USE_NEON || USE_SCALAR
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

typedef struct {
    int ncl, KR, nper;
    uint64_t seed;
    int next_cl;
} tabk_work_t;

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
                hv[hh] = nu;
                hc[hh]++;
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
    int nt = nth < ncl ? nth : ncl;
    pthread_t th[3];
    for (int i = 0; i < nt; i++) pthread_create(&th[i], NULL, tabk_worker, &W);
    for (int i = 0; i < nt; i++) pthread_join(th[i], NULL);
}

typedef struct { uint32_t u, q8, q9, q24; } wurzel_t;

static int block_basis_t(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR,
                         wurzel_t *out, int maxo, long *ng, const tab_t *T) {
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
    v128_t k27v, Q7v, Q6v, C9v, T28v, C24v, C5v, zero, ones_u;
    uint32_t Q5, Q6, Q7, D, k27;
} blkv_t;

static void blkv_init(blkv_t *V, uint32_t Q5, uint32_t Q6, uint32_t Q7, uint32_t D, uint32_t k27) {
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

#if USE_NEON || USE_SCALAR
#define BLK_Y1(Av_, Akv_, T_, w_) v_sub(v_sub((Akv_), (T_)->W[(w_)].wp1), v_gt_u32((Av_), (T_)->W[(w_)].wp))
#else
#define BLK_Y1(Abv_, Akv_, T_, w_) _mm_sub_epi32(_mm_sub_epi32((Akv_), (T_)->W[(w_)].wp1), _mm_cmpgt_epi32((Abv_), (T_)->W[(w_)].wb))
#endif

static int block_simd_t(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR,
                        wurzel_t *out, int maxo, long *ng, const tab_t *T) {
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
#if USE_SSE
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
#if USE_NEON || USE_SCALAR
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
        for (; w + 2 <= KR; w += 2) {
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

/* ---------------- 3-block solver (C22, Q15=~0, const 0x7112219f) ---------------- */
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

typedef struct {
    uint32_t off[K3MAX];
    uint16_t beg[6];
} w3_bkt_t;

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

static uint64_t b3_of(const uint32_t *Q) {
    uint64_t A1 = mdn((int64_t)a1_of(Q));
    uint64_t c21 = mdn((int64_t)mul(pwr(9), A1) - (int64_t)mul(pwr(24), fo(Q[IDX(9)])) - 1);
    uint64_t t = mdn((int64_t)0x7112219fu - (int64_t)Q[IDX(18)] + (int64_t)mul(pwr(27), 0xe3423bb6u)
                     - (int64_t)mul(mdn((int64_t)pwr(27) + (int64_t)pwr(18)), fo(Q[IDX(24)])) - (int64_t)pwr(10));
    return mdn((int64_t)t - (int64_t)mul(mdn((int64_t)1 + (int64_t)pwr(18) + (int64_t)pwr(27)), c21));
}

typedef struct { uint32_t A1, Q9, C14, K22q; } tri_t;

static inline void tri_init(tri_t *T, const uint32_t *Q) {
    T->A1 = a1_of(Q);
    T->Q9 = Q[IDX(9)];
    T->C14 = 0xe3423bb6u - Q[IDX(24)] - rl32(Q[IDX(24)], 23);
    T->K22q = 0x7112219fu - Q[IDX(18)];
}

static inline uint32_t tri_c22(const tri_t *T, uint32_t x) {
    uint32_t q21 = rl32(T->A1 + rl32(x - T->Q9, 15), 9) - 1u;
    uint32_t q14 = rl32(T->C14 + x - q21, 17) - 1u;
    return T->K22q - q21 + rl32(q14, 10) - rl32(q21, 18);
}

static void build_w3(int K3, int verbose) {
    static uint64_t nv[1 << 16];
    static long nc[1 << 16];
    int n = 0;
    uint64_t t = 777;
    uint32_t Q[40];
    q_init(Q);
    const long tot = 400000;
    for (int i = 0; i < 4000; i++) {
        for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(t = mix64(t));
        Q[IDX(17)] = (uint32_t)(t = mix64(t));
        Q[IDX(18)] = (uint32_t)(t = mix64(t));
        Q[IDX(24)] = (uint32_t)(t = mix64(t));
        for (int j = 0; j < 100; j++) {
            uint32_t x = (uint32_t)(t = mix64(t));
            Q[IDX(10)] = x; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q);
            uint32_t c = f_C22(Q);
            uint32_t s18 = Q[IDX(18)];
            Q[IDX(18)] = s18 + c;
            uint64_t nu = mdn(0 - (int64_t)mul(lam3, x) - (int64_t)b3_of(Q));
            Q[IDX(18)] = s18;
            int k;
            for (k = 0; k < n; k++) if (nv[k] == nu) { nc[k]++; break; }
            if (k == n && n < (1 << 16)) { nv[n] = nu; nc[n] = 1; n++; }
        }
    }
    int use_k = K3 < n ? K3 : n;
    long cov = 0;
    for (int w = 0; w < use_k; w++) {
        int bi = 0;
        for (int k = 1; k < n; k++) if (nc[k] > nc[bi]) bi = k;
        W3[w] = (uint32_t)nv[bi];
        cov += nc[bi];
        nc[bi] = -1;
    }
    K3N = use_k;
    w3_bkt_fill(&W3B, W3, use_k);
    if (verbose) {
        printf("# 3-block noise table (C22 const 0x7112219f): %d distinct nu, top %d cover %.2f%%\n",
               n, use_k, 100.0 * (double)cov / (double)tot);
    }
}

static int triple_scalar(uint32_t *Q, uint32_t *sol, int maxs, long *ncand) {
    uint64_t b3 = b3_of(Q);
    int ns = 0;
    const uint64_t Ng = NN / 5;
    for (int w = 0; w < K3N; w++) {
        uint64_t c = mdn(-(int64_t)b3 - (int64_t)W3[w]);
        if (c % 5) continue;
        uint64_t x0 = ((c / 5) % Ng) * lam3r % Ng;
        for (uint64_t kk = 0; kk < 5; kk++) {
            uint32_t x = (uint32_t)(x0 + kk * Ng);
            (*ncand)++;
            Q[IDX(10)] = x; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q);
            if (f_C22(Q) != 0) continue;
            int dup = 0; for (int k = 0; k < ns; k++) if (sol[k] == x) dup = 1;
            if (!dup && ns < maxs) sol[ns++] = x;
        }
    }
    return ns;
}

static int triple_simd(uint32_t *Q, uint32_t *sol, int maxs, long *ncand) {
    uint32_t b3 = (uint32_t)b3_of(Q);
    int ns = 0;
    const uint32_t Ng = (uint32_t)(NN / 5);
    const w3_bkt_t *B = &W3B;
    uint32_t qb = b3 / 5u;
    uint32_t rb = b3 - qb * 5u;
    uint32_t rw = rb ? 5u - rb : 0u;
    uint32_t x_base = (uint32_t)(((uint64_t)(qb ? (Ng - qb) : 0u) * lam3r) % Ng);
    uint16_t i0 = B->beg[rw], i1 = B->beg[rw + 1];
    uint32_t cand[5 * K3MAX + 4] __attribute__((aligned(16)));
    int nc = 0;
    const uint32_t Ng2 = 2u * Ng, Ng3 = 3u * Ng, Ng4 = 4u * Ng;
    for (uint16_t i = i0; i < i1; i++) {
        uint32_t x0 = x_base + B->off[i];
        if (x0 >= Ng) x0 -= Ng;
        cand[nc]     = x0;
        cand[nc + 1] = x0 + Ng;
        cand[nc + 2] = x0 + Ng2;
        cand[nc + 3] = x0 + Ng3;
        cand[nc + 4] = x0 + Ng4;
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
                int dup = 0;
                for (int q = 0; q < ns; q++) if (sol[q] == xs) dup = 1;
                if (!dup && ns < maxs) sol[ns++] = xs;
            }
        }
    }
    return ns;
}

/* ---------------- Message reconstruction & verification ---------------- */
static void msg_from_q(const uint32_t *Q, uint32_t *M) {
    for (int gi = 0; gi < 16; gi++) {
        M[gi] = rr(Q[IDX(gi)] - Q[IDX(gi - 1)], SH[gi])
              - Q[IDX(gi - 4)] - FF(Q[IDX(gi - 1)], Q[IDX(gi - 2)], Q[IDX(gi - 3)]) - KT[gi];
    }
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
    for (int t = 16; t < 32; t++) {
        if (W[t] != W[(5 * t + 1) % 16]) bad |= 1u << (t - 16);
    }
    return bad;
}

/* ---------------- M2 Stats & Leaf Pipeline ---------------- */
typedef struct {
    long units, q17, acc, guesses, blk, tcand, tri, hit, bad, c16_31_bad, chk;
} stat_t;

static void stat_add(stat_t *a, const stat_t *b) {
    a->units += b->units; a->q17 += b->q17; a->acc += b->acc;
    a->guesses += b->guesses; a->blk += b->blk; a->tcand += b->tcand;
    a->tri += b->tri; a->hit += b->hit; a->bad += b->bad;
    a->c16_31_bad += b->c16_31_bad; a->chk += b->chk;
}

typedef struct {
    uint32_t Q5, C6, C7, M45;
} blatt_t;

static inline uint32_t q6_of(const blatt_t *B, uint32_t q17) {
    return B->Q5 + rl32(rl32(q17 + 1u, 23) + B->C6, 17);
}
static inline uint32_t q7_of(const blatt_t *B, uint32_t Q4, uint32_t q6) {
    return q6 + rl32(B->C7 + (Q4 ^ (q6 & B->M45)), 22);
}

static void blatt_init_q18(uint32_t *Q, uint32_t q18, uint32_t q17_base, blatt_t *B) {
    Q[IDX(18)] = q18;
    Q[IDX(0)] = f_Q0(Q);
    Q[IDX(1)] = f_Q1(Q);
    Q[IDX(2)] = f_Q2(Q);
    Q[IDX(3)] = f_Q3(Q);
    Q[IDX(4)] = f_Q4(Q);
    Q[IDX(17)] = q17_base;
    Q[IDX(5)] = f_Q5(Q);
    B->Q5 = Q[IDX(5)];
    B->C6 = (2u - KT[17]) + Q[IDX(2)] + FF(Q[IDX(5)], Q[IDX(4)], Q[IDX(3)]) + KT[6];
    B->C7 = w30_c + Q[IDX(3)] + KT[7];
    B->M45 = Q[IDX(5)] ^ Q[IDX(4)];
}

typedef struct {
    int tid, nth, W0, KR;
    uint32_t *Q;
    stat_t *st;
    uint32_t win_m2[16];
    int found;
    pthread_mutex_t *win_mtx;
    uint32_t *global_win_m2;
    int *global_found;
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
                        if (STOPP_TREFFER) __atomic_store_n(&STOP, 1, __ATOMIC_RELEASE);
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

static void run_leaf(m2_ctx_t *C, uint32_t q18, uint32_t q17_base, uint32_t f17) {
    uint32_t *Q = C->Q;
    blatt_t B;
    blatt_init_q18(Q, q18, q17_base, &B);
    const uint32_t Q4 = Q[IDX(4)];
    int nf = __builtin_popcount(f17);
    C->st->q17 += 1L << nf;
    int W0 = C->W0;

    if (nf < 4) {
        uint32_t sub = 0;
        do {
            uint32_t q = q17_base | sub;
            uint32_t Q6 = q6_of(&B, q);
            uint32_t Q7 = Q6 + rl32(B.C7 + (Q4 ^ (Q6 & B.M45)), 22);
            if (__builtin_popcount(Q6 ^ Q7) <= W0) {
                fall(C, q, Q6, Q7);
                if (__atomic_load_n(&STOP, __ATOMIC_RELAXED)) return;
            }
            sub = (sub - f17) & f17;
        } while (sub);
        return;
    }

    int f0 = __builtin_ctz(f17); uint32_t r1 = f17 & (f17 - 1u);
    int f1 = __builtin_ctz(r1);  uint32_t r2 = r1 & (r1 - 1u);
    int f2 = __builtin_ctz(r2);  uint32_t r3 = r2 & (r2 - 1u);
    int f3 = __builtin_ctz(r3);  uint32_t fh = r3 & (r3 - 1u);

    const v128_t lane = v_set4((1u << f0) | (1u << f1), 1u << f1, 1u << f0, 0u);
    const v128_t bit2 = v_set1(1u << f2);
    const v128_t bit3 = v_set1(1u << f3);
    const v128_t ones = v_set1(1u), C6v = v_set1(B.C6), Q5v = v_set1(B.Q5);
    const v128_t Q4v = v_set1(Q4), M45v = v_set1(B.M45), C7v = v_set1(B.C7);
#if USE_NEON
    const v128_t Wv = v_set1((uint32_t)W0);
#else
    const v128_t Wv = v_set1((uint32_t)W0);
#endif

    uint32_t sub = 0;
    long iter = 0;
    do {
        if ((iter & 255L) == 0 && __atomic_load_n(&STOP, __ATOMIC_RELAXED)) return;
        iter++;

        v128_t q0 = v_or(v_set1(q17_base | sub), lane);
        v128_t q1 = v_or(q0, bit2);
        v128_t q2 = v_or(q0, bit3);
        v128_t q3 = v_or(q1, bit3);

        v128_t x0 = V_ROTL(v_add(V_ROTL(v_add(q0, ones), 23), C6v), 17);
        v128_t x1 = V_ROTL(v_add(V_ROTL(v_add(q1, ones), 23), C6v), 17);
        v128_t x2 = V_ROTL(v_add(V_ROTL(v_add(q2, ones), 23), C6v), 17);
        v128_t x3 = V_ROTL(v_add(V_ROTL(v_add(q3, ones), 23), C6v), 17);

        v128_t q60 = v_add(x0, Q5v), q61 = v_add(x1, Q5v);
        v128_t q62 = v_add(x2, Q5v), q63 = v_add(x3, Q5v);

        v128_t q70 = v_add(q60, V_ROTL(v_add(v_xor(Q4v, v_and(q60, M45v)), C7v), 22));
        v128_t q71 = v_add(q61, V_ROTL(v_add(v_xor(Q4v, v_and(q61, M45v)), C7v), 22));
        v128_t q72 = v_add(q62, V_ROTL(v_add(v_xor(Q4v, v_and(q62, M45v)), C7v), 22));
        v128_t q73 = v_add(q63, V_ROTL(v_add(v_xor(Q4v, v_and(q63, M45v)), C7v), 22));

        v128_t pc0 = v_popcnt32(v_xor(q60, q70));
        v128_t pc1 = v_popcnt32(v_xor(q61, q71));
        v128_t pc2 = v_popcnt32(v_xor(q62, q72));
        v128_t pc3 = v_popcnt32(v_xor(q63, q73));

#if USE_NEON || USE_SCALAR
        v128_t h0 = v_le_u32(pc0, Wv), h1 = v_le_u32(pc1, Wv);
        v128_t h2 = v_le_u32(pc2, Wv), h3 = v_le_u32(pc3, Wv);
        int any = v_any(v_or(v_or(h0, h1), v_or(h2, h3)));
#else
        int m0 = v_mask(_mm_cmpgt_epi32(pc0, Wv)) ^ 0xF;
        int m1 = v_mask(_mm_cmpgt_epi32(pc1, Wv)) ^ 0xF;
        int m2 = v_mask(_mm_cmpgt_epi32(pc2, Wv)) ^ 0xF;
        int m3 = v_mask(_mm_cmpgt_epi32(pc3, Wv)) ^ 0xF;
        int any = (m0 | m1 | m2 | m3) != 0;
#endif
        if (__builtin_expect(any, 0)) {
#if USE_NEON || USE_SCALAR
            int m0 = v_mask(h0), m1 = v_mask(h1), m2 = v_mask(h2), m3 = v_mask(h3);
#endif
            v128_t q6s[4] = {q60, q61, q62, q63};
            v128_t q7s[4] = {q70, q71, q72, q73};
            v128_t qvs[4] = {q0, q1, q2, q3};
            int ms[4] = {m0, m1, m2, m3};
            for (int v = 0; v < 4; v++) if (ms[v]) {
                uint32_t a6[4], a7[4], aq[4];
                v_store(a6, q6s[v]); v_store(a7, q7s[v]); v_store(aq, qvs[v]);
                for (int l = 0; l < 4; l++) if ((ms[v] >> l) & 1) {
                    fall(C, aq[l], a6[l], a7[l]);
                    if (__atomic_load_n(&STOP, __ATOMIC_RELAXED)) return;
                }
            }
        }
        sub = (sub - fh) & fh;
    } while (sub);
}

/* ---------------- M2 multi-threaded worker ---------------- */
typedef struct {
    int tid, nth, W0, KR;
    uint64_t seed;
    double tlim, prog, t0;
    long *next_unit;
    uint64_t *tlast_ns;
    stat_t *tst;
    pthread_mutex_t *prog_mtx;
    pthread_mutex_t *win_mtx;
    uint32_t *win_m2;
    int *found;
} m2_arg_t;

static void *m2_worker(void *arg) {
    m2_arg_t *A = (m2_arg_t *)arg;
    stat_t *st = &A->tst[A->tid];
    uint32_t Q[40];
    q_init(Q);

    m2_ctx_t C;
    memset(&C, 0, sizeof C);
    C.tid = A->tid; C.nth = A->nth; C.W0 = A->W0; C.KR = A->KR;
    C.Q = Q; C.st = st;
    C.win_mtx = A->win_mtx; C.global_win_m2 = A->win_m2; C.global_found = A->found;

    uint64_t prog_ns = A->prog > 0 ? (uint64_t)(A->prog * 1e9) : 0;

    for (;;) {
        if (__atomic_load_n(&STOP, __ATOMIC_RELAXED)) break;
        long u = __atomic_fetch_add(A->next_unit, 1, __ATOMIC_RELAXED);

        uint64_t h1 = mix64(A->seed ^ (0x9E3779B97F4A7C15ull * (uint64_t)(u + 1) + 0xA5A5A5A5ull));
        uint64_t h2 = mix64(h1);
        uint32_t q18 = (uint32_t)h1;
        uint32_t q17_rand = (uint32_t)(h1 >> 32);
        uint32_t f17 = q18;
        /* Cap leaf size at 2^18 variants for smooth work-unit granularity & clean STOP response */
        while (__builtin_popcount(f17) > 18) {
            int topb = 31 - __builtin_clz(f17);
            f17 &= ~(1u << topb);
        }
        uint32_t q17_base = (q17_rand & ~f17) | ((uint32_t)h2 & (q18 & ~f17));

        run_leaf(&C, q18, q17_base, f17);
        st->units++;

        uint64_t nns = now_ns();
        double now = 1e-9 * (double)nns;
        if (A->tlim > 0 && now - A->t0 >= A->tlim) __atomic_store_n(&STOP, 1, __ATOMIC_RELAXED);
        if (prog_ns > 0 && nns - __atomic_load_n(A->tlast_ns, __ATOMIC_RELAXED) >= prog_ns) {
            pthread_mutex_lock(A->prog_mtx);
            if (nns - *A->tlast_ns >= prog_ns) {
                *A->tlast_ns = nns;
                stat_t s2; memset(&s2, 0, sizeof s2);
                for (int k = 0; k < A->nth; k++) stat_add(&s2, &A->tst[k]);
                double el = now - A->t0;
                double rate = el > 0 ? (double)s2.tri / el : 0.0;
                pthread_mutex_lock(&io_mtx);
                printf("# M2 t=%.1fs: units=%ld q17=%ld acc=%ld blk=%ld C18=%ld hit=%ld bad=%ld | %.0f C18/s (mean %.1f min)\n",
                       el, s2.units, s2.q17, s2.acc, s2.blk, s2.tri, s2.hit, s2.bad,
                       rate, rate > 0 ? 4294967296.0 / rate / 60.0 : 0.0);
                fflush(stdout);
                pthread_mutex_unlock(&io_mtx);
            }
            pthread_mutex_unlock(A->prog_mtx);
        }
    }
    return NULL;
}

static void init_m2_tables(int KR, int K3, int nth, int verbose) {
    init_lam3();
    lam4 = mdn((int64_t)pwr(8) - (int64_t)pwr(14) - (int64_t)pwr(20) - (int64_t)pwr(22));
    {
        int64_t x, y;
        eg((int64_t)lam4, (int64_t)NN, &x, &y);
        lam4i = x >= 0 ? fo((uint64_t)x) : NN - fo((uint64_t)(-x));
    }
    build_w4(KR);
    build_w3(K3, verbose);
    if (KLB) {
        double tb = now_sec();
        build_tabk(KR, 600, 0x5EEDu, nth);
        if (verbose) {
            printf("# 4-block class tables: %d-bit (%d classes), K=%d, %.2fs\n",
                   KLB, 1 << (3 * KLB), KR, now_sec() - tb);
        }
    }
}

/* ---------------- Selftest mode ---------------- */
static int mode_selftest(int nth) {
    if (n32_2blk_m1_selftest() != 0) return 1;

    /* Planted M2 witness check with random CV1 and T28=T29 */
    uint32_t m1_plant[16] = {0};
    m1_plant[0] = 0x11111111u;
    md5_compress_n(m1_plant, 32, IV_MD5, CV1);

    uint32_t m2_plant[16];
    uint64_t ts = 123456789ull;
    for (int i = 0; i < 16; i++) m2_plant[i] = (uint32_t)(ts = mix64(ts));
    uint32_t Qp[40];
    md5_q_cv(m2_plant, 32, CV1, Qp);
    /* Set T28=T29 by reading CV1 + Q28 */
    TARGET[0] = CV1[0] + Qp[IDX(28)];
    TARGET[1] = CV1[1] + Qp[IDX(31)];
    TARGET[2] = CV1[2] + Qp[IDX(30)];
    TARGET[3] = CV1[3] + Qp[IDX(28)];
    update_m2_consts();
    init_m2_tables(16, 64, nth, 1);

    /* 1. Verify blatt_init + C22 + C18 algebraic formulas */
    long alg_bad = 0;
    uint32_t Q[40]; q_init(Q);
    for (int i = 0; i < 50000; i++) {
        uint32_t q18 = (uint32_t)(ts = mix64(ts));
        uint32_t q17 = (uint32_t)(ts = mix64(ts));
        blatt_t B;
        blatt_init_q18(Q, q18, q17 & ~q18, &B);
        Q[IDX(17)] = q17;
        uint32_t g5 = f_Q5(Q), g6 = f_Q6(Q);
        Q[IDX(6)] = g6;
        uint32_t g7 = f_Q7(Q);
        Q[IDX(7)] = g7;
        uint32_t h6 = q6_of(&B, q17);
        uint32_t h7 = q7_of(&B, Q[IDX(4)], h6);
        if (g5 != B.Q5 || g6 != h6 || g7 != h7) alg_bad++;

        /* Verify all C16..C31 except C24, C22, C18 hold identically on the full M2 chain */
        if (i < 1000) {
            Q[IDX(27)] = (uint32_t)(ts = mix64(ts));
            uint32_t k27 = 2u - KT[27] + Q[IDX(4)] + FF(g7, g6, g5) + KT[8];
            uint32_t q8, q9, q24;
            (void)chain4(g5, g7, k27, Q[IDX(27)], &q8, &q9, &q24);
            Q[IDX(8)] = q8; Q[IDX(9)] = q9; Q[IDX(24)] = q24;
            Q[IDX(10)] = (uint32_t)(ts = mix64(ts));
            Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q);
            uint32_t mask = check_c16_31_mask(Q);
            uint32_t allowed = (1u << 2) | (1u << 6) | (1u << 8); /* C18=bit2, C22=bit6, C24=bit8 */
            if ((mask & ~allowed) != 0) alg_bad++;
        }

        for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(ts = mix64(ts));
        Q[IDX(24)] = (uint32_t)(ts = mix64(ts));
        Q[IDX(10)] = (uint32_t)(ts = mix64(ts));
        Q[IDX(21)] = f_Q21(Q);
        Q[IDX(14)] = f_Q14(Q);
        tri_t T; tri_init(&T, Q);
        if (tri_c22(&T, Q[IDX(10)]) != f_C22(Q)) alg_bad++;
    }

    /* 2. Differential test: block_basis_t vs block_simd_t vs block_simd8_t */
    long blk_diff = 0, tot_roots = 0;
    for (int i = 0; i < 2000; i++) {
        uint32_t Q4 = (uint32_t)(ts = mix64(ts)), Q5 = (uint32_t)(ts = mix64(ts)),
                 Q6 = (uint32_t)(ts = mix64(ts)), D = 0;
        int wt = (int)(ts % 9);
        while (__builtin_popcount(D) < wt) D |= 1u << ((ts = mix64(ts)) & 31);
        uint32_t Q7 = Q6 ^ D;
        wurzel_t r0[64], r4[64], r8[64];
        long g0 = 0, g4 = 0, g8 = 0;
        int n0 = block_basis_t(Q4, Q5, Q6, Q7, 16, r0, 64, &g0, &TAB0);
        int n4 = block_simd_t(Q4, Q5, Q6, Q7, 16, r4, 64, &g4, &TAB0);
        int n8 = block_simd8_t(Q4, Q5, Q6, Q7, 16, r8, 64, &g8, &TAB0);
        tot_roots += n0;
        if (n0 != n4 || n0 != n8 || g0 != g4 || g0 != g8) { blk_diff++; continue; }
        for (int a = 0; a < n0; a++) {
            int f4 = 0, f8 = 0;
            for (int b = 0; b < n4; b++) if (r4[b].u == r0[a].u && r4[b].q8 == r0[a].q8) f4 = 1;
            for (int b = 0; b < n8; b++) if (r8[b].u == r0[a].u && r8[b].q8 == r0[a].q8) f8 = 1;
            if (!f4 || !f8) blk_diff++;
        }
    }

    /* 3. Differential test: triple_scalar vs triple_simd */
    long tri_diff = 0, tot_tri = 0;
    for (int i = 0; i < 5000; i++) {
        for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(ts = mix64(ts));
        Q[IDX(17)] = (uint32_t)(ts = mix64(ts));
        Q[IDX(18)] = (uint32_t)(ts = mix64(ts));
        Q[IDX(24)] = (uint32_t)(ts = mix64(ts));
        uint32_t s0[64], s1[64];
        long c0 = 0, c1 = 0;
        int n0 = triple_scalar(Q, s0, 64, &c0);
        int n1 = triple_simd(Q, s1, 64, &c1);
        tot_tri += n0;
        if (n0 != n1 || c0 != c1) { tri_diff++; continue; }
        for (int a = 0; a < n0; a++) if (s0[a] != s1[a]) tri_diff++;
    }

    printf("selftest (%s): alg_bad=%ld blk_diff=%ld (%ld roots) tri_diff=%ld (%ld sols)\n",
           USE_NEON ? "ARM64 NEON" : "x86_64 SSE4.1",
           alg_bad, blk_diff, tot_roots, tri_diff, tot_tri);
    return (alg_bad || blk_diff || tri_diff) ? 1 : 0;
}

/* ---------------- Solve / M2 runner ---------------- */
static int run_m2_solve(int nth, uint64_t seed, int W0, int KR, int K3,
                        double tlim, double prog, uint32_t out_m2[16],
                        double *out_dt, double *out_rate, long *out_c18) {
    init_m2_tables(KR, K3, nth, 1);
    STOP = 0;

    stat_t *tst = calloc((size_t)nth, sizeof(stat_t));
    long next_unit = 0;
    uint64_t tlast_ns = now_ns();
    double t0 = 1e-9 * (double)tlast_ns;
    double c0_proc = cpu_sec();
    pthread_mutex_t prog_mtx = PTHREAD_MUTEX_INITIALIZER;
    pthread_mutex_t win_mtx  = PTHREAD_MUTEX_INITIALIZER;
    int found = 0;
    pthread_t th[3];
    m2_arg_t args[3];

    for (int i = 0; i < nth; i++) {
        args[i] = (m2_arg_t){ i, nth, W0, KR, seed, tlim, prog, t0, &next_unit, &tlast_ns,
                              tst, &prog_mtx, &win_mtx, out_m2, &found };
        pthread_create(&th[i], NULL, m2_worker, &args[i]);
    }
    for (int i = 0; i < nth; i++) pthread_join(th[i], NULL);

    double dt = now_sec() - t0;
    double cpu_dt = cpu_sec() - c0_proc;
    stat_t tot; memset(&tot, 0, sizeof tot);
    for (int k = 0; k < nth; k++) stat_add(&tot, &tst[k]);
    double rate = dt > 0 ? (double)tot.tri / dt : 0.0;
    double crate = cpu_dt > 0 ? (double)tot.tri / cpu_dt : 0.0;

    printf("# M2 done: %.2fs (CPU %.2fs = %.2fx), units=%ld, q17=%ld, acc=%ld, guesses=%ld, blk=%ld (%.3f/acc), tcand=%ld, C18=%ld (%.3f/blk), hit=%ld, bad=%ld, c16_31_bad=%ld\n",
           dt, cpu_dt, dt > 0 ? cpu_dt / dt : 0.0, tot.units, tot.q17, tot.acc, tot.guesses,
           tot.blk, tot.acc ? (double)tot.blk / (double)tot.acc : 0.0,
           tot.tcand, tot.tri, tot.blk ? (double)tot.tri / (double)tot.blk : 0.0,
           tot.hit, tot.bad, tot.c16_31_bad);
    printf("# M2 rate: %.0f C18/s (%.0f C18/CPU-s, %.0f C18/thread/s) -> 2^32 mean %.2f min\n",
           rate, crate, rate / nth, rate > 0 ? 4294967296.0 / rate / 60.0 : 0.0);
    fflush(stdout);

    free(tst);
    if (TABK) { free(TABK); TABK = NULL; }
    if (out_dt) *out_dt = dt;
    if (out_rate) *out_rate = rate;
    if (out_c18) *out_c18 = tot.tri;
    if (tot.bad || tot.c16_31_bad) return 2;
    return found ? 0 : 1;
}

static void usage(const char *prog) {
    fprintf(stderr,
        "Usage: %s [--threads 1..3] [--target 32hex] [--seed U64] [--w0 N] [--k N] [--k3 N] [--tlim SEC] [--prog SEC] [--m1-hex 128hex] MODE\n"
        "Modes:\n"
        "  selftest          Verify M1 NEON, M2 chain, 4blk, and 3blk against scalar references\n"
        "  m1bench [EVALS]   Benchmark M1 NEON 32-step finder (default 400000000)\n"
        "  m1find            Find M1 block satisfying Q28==Q29 on M2 for --target\n"
        "  m2bench           Benchmark M2 pipeline for --tlim seconds (requires --m1-hex or runs m1find)\n"
        "  solve             Full 2-block unpadded 32-step MD5 solve (M1 || M2 -> target)\n",
        prog);
}

int main(int argc, char **argv) {
    const char *target_hex = "d7a8682c9b1f09428e8d45c525f7f8bf";
    const char *m1_hex = NULL;
    uint64_t seed = 1;
    int W0 = 8, KR = 4, K3 = 64;
    double tlim = 0.0, prog = 30.0;

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--threads") && i + 1 < argc) {
            NUM_THREADS = atoi(argv[i + 1]);
            memmove(&argv[i], &argv[i + 2], (size_t)(argc - i - 1) * sizeof(char *));
            argc -= 2; i--;
        } else if (!strcmp(argv[i], "--target") && i + 1 < argc) {
            target_hex = argv[i + 1];
            memmove(&argv[i], &argv[i + 2], (size_t)(argc - i - 1) * sizeof(char *));
            argc -= 2; i--;
        } else if (!strcmp(argv[i], "--seed") && i + 1 < argc) {
            seed = strtoull(argv[i + 1], NULL, 10);
            memmove(&argv[i], &argv[i + 2], (size_t)(argc - i - 1) * sizeof(char *));
            argc -= 2; i--;
        } else if (!strcmp(argv[i], "--w0") && i + 1 < argc) {
            W0 = atoi(argv[i + 1]);
            memmove(&argv[i], &argv[i + 2], (size_t)(argc - i - 1) * sizeof(char *));
            argc -= 2; i--;
        } else if (!strcmp(argv[i], "--k") && i + 1 < argc) {
            KR = atoi(argv[i + 1]);
            memmove(&argv[i], &argv[i + 2], (size_t)(argc - i - 1) * sizeof(char *));
            argc -= 2; i--;
        } else if (!strcmp(argv[i], "--k3") && i + 1 < argc) {
            K3 = atoi(argv[i + 1]);
            memmove(&argv[i], &argv[i + 2], (size_t)(argc - i - 1) * sizeof(char *));
            argc -= 2; i--;
        } else if (!strcmp(argv[i], "--tlim") && i + 1 < argc) {
            tlim = atof(argv[i + 1]);
            memmove(&argv[i], &argv[i + 2], (size_t)(argc - i - 1) * sizeof(char *));
            argc -= 2; i--;
        } else if (!strcmp(argv[i], "--prog") && i + 1 < argc) {
            prog = atof(argv[i + 1]);
            memmove(&argv[i], &argv[i + 2], (size_t)(argc - i - 1) * sizeof(char *));
            argc -= 2; i--;
        } else if (!strcmp(argv[i], "--m1-hex") && i + 1 < argc) {
            m1_hex = argv[i + 1];
            memmove(&argv[i], &argv[i + 2], (size_t)(argc - i - 1) * sizeof(char *));
            argc -= 2; i--;
        } else if (!strcmp(argv[i], "--klb") && i + 1 < argc) {
            KLB = atoi(argv[i + 1]);
            memmove(&argv[i], &argv[i + 2], (size_t)(argc - i - 1) * sizeof(char *));
            argc -= 2; i--;
        }
    }

    if (NUM_THREADS < 1) NUM_THREADS = 1;
    if (NUM_THREADS > 3) {
        fprintf(stderr, "Note: capping threads from %d to 3 (CPU cap)\n", NUM_THREADS);
        NUM_THREADS = 3;
    }

    if (argc < 2) { usage(argv[0]); return 2; }
    if (!parse_hex_words(target_hex, TARGET, 4)) {
        fprintf(stderr, "Invalid --target hex: %s\n", target_hex);
        return 2;
    }

    if (!strcmp(argv[1], "selftest")) return mode_selftest(NUM_THREADS);
    if (!strcmp(argv[1], "m1bench")) {
        uint64_t n = argc > 2 ? strtoull(argv[2], NULL, 10) : 400000000ull;
        return n32_2blk_m1_bench(n, NUM_THREADS);
    }

    uint32_t m1[16];
    uint64_t m1_evals = 0;
    double m1_dt = 0.0;

    if (!strcmp(argv[1], "m1find")) {
        if (n32_2blk_m1_find(TARGET, seed, NUM_THREADS, m1, CV1, &m1_evals, &m1_dt) != 0) {
            fprintf(stderr, "m1find failed\n");
            return 1;
        }
        printf("M1_HIT target=%s threads=%d m1_sec=%.4f m1_evals=%llu m1_rate=%.2fM/s\n",
               target_hex, NUM_THREADS, m1_dt, (unsigned long long)m1_evals,
               m1_dt > 0 ? (double)m1_evals / m1_dt / 1e6 : 0.0);
        printf("M1="); print_hex_words(m1, 16); printf("\n");
        printf("CV1="); print_hex_words(CV1, 4); printf("\n");
        update_m2_consts();
        printf("T28=0x%08x T29=0x%08x T30=0x%08x T31=0x%08x\n", T28, T29, T30, T31);
        return 0;
    }

    if (!strcmp(argv[1], "m2bench") || !strcmp(argv[1], "solve")) {
        int is_bench = !strcmp(argv[1], "m2bench");
        if (is_bench && tlim <= 0.0) tlim = 10.0;
        if (m1_hex) {
            if (!parse_hex_words(m1_hex, m1, 16)) {
                fprintf(stderr, "Invalid --m1-hex\n");
                return 2;
            }
            md5_compress_n(m1, 32, IV_MD5, CV1);
            printf("# Loaded M1 -> CV1="); print_hex_words(CV1, 4); printf("\n");
        } else {
            if (n32_2blk_m1_find(TARGET, seed, NUM_THREADS, m1, CV1, &m1_evals, &m1_dt) != 0) {
                fprintf(stderr, "M1 finder failed\n");
                return 1;
            }
            printf("# M1 found in %.4fs (%llu evals, %.2f M/s): m1[14]=%u m1[15]=0x%08x -> CV1=",
                   m1_dt, (unsigned long long)m1_evals,
                   m1_dt > 0 ? (double)m1_evals / m1_dt / 1e6 : 0.0,
                   m1[14], m1[15]);
            print_hex_words(CV1, 4);
            printf("\n");
        }
        update_m2_consts();
        printf("# M2 params: target=%s T28=T29=0x%08x T30=0x%08x T31=0x%08x | W0=%d K=%d K3=%d KLB=%d threads=%d\n",
               target_hex, T28, T30, T31, W0, KR, K3, KLB, NUM_THREADS);
        fflush(stdout);

        uint32_t m2[16];
        double m2_dt = 0.0, m2_rate = 0.0;
        long m2_c18 = 0;
        int rc = run_m2_solve(NUM_THREADS, seed, W0, KR, K3, tlim, prog, m2, &m2_dt, &m2_rate, &m2_c18);
        if (rc == 0) {
            uint32_t chk_cv1[4], chk_out[4];
            md5_compress_n(m1, 32, IV_MD5, chk_cv1);
            md5_compress_n(m2, 32, chk_cv1, chk_out);
            if (memcmp(chk_cv1, CV1, sizeof CV1) != 0 || memcmp(chk_out, TARGET, sizeof TARGET) != 0) {
                fprintf(stderr, "FATAL: final compression check failed!\n");
                return 2;
            }
            printf("SOLVED target=%s threads=%d m1_sec=%.4f m2_sec=%.4f total_sec=%.4f c18=%ld c18_rate=%.0f\n",
                   target_hex, NUM_THREADS, m1_dt, m2_dt, m1_dt + m2_dt, m2_c18, m2_rate);
            printf("M1="); print_hex_words(m1, 16); printf("\n");
            printf("CV1="); print_hex_words(CV1, 4); printf("\n");
            printf("M2="); print_hex_words(m2, 16); printf("\n");
            printf("M1M2="); print_hex_words(m1, 16); print_hex_words(m2, 16); printf("\n");
            return 0;
        }
        return is_bench && rc == 1 ? 0 : rc;
    }

    usage(argv[0]);
    return 2;
}
