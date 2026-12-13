// n33t_laeufer.c — Q8 (2026-09-29): schneller CPU-Laeufer fuer den zielunabhaengigen Entwurf N33-T.
// Aufgabe: MD5-Kompression, N = 33 Schritte (0..32), Standard-IV, ein roher 64-Byte-Block ohne Padding, Zustand
// (Q29,Q32,Q31,Q30) = (A,B,C,D) vor Feed-forward = Ziel; Preimage ohne Ungleichheitsbedingung.
// Entwurf N33-T (s2/BEFUND.md Abschnitt 5): Bindungen Q11=0, Q12=Q13=~0, Q16=Q15, Q19=Q20=Q22=Q23=Q25=Q26=~0, Q28=Q29.
// Kette C32->Q15, C16->Q1, C29->Q2, C26->Q3, C23->Q4, C20->Q5, C17->Q6, C30->Q7 (aus dem DAG erzeugt, CHAIN_H);
// DP ueber Q17 lenkt C19; 4er-Block {C24,C27,C28,C31} -> {Q8,Q9,Q24,Q27} per Raten von G = Q8 & D (D = Q7^Q6) und
// Linearisierung mod 2^32-1 mit Rauschtabelle; Dreier {C21,C22,C25} -> {Q10,Q14,Q21}; Restpruefung C18.
// Ausgangspunkt: s2/n33t_fast.c (Kopie in basis/, Referenz fuer Differenztests: n33t_langsam.c).
//
// Neu gegenueber n33t_fast.c (jede Aenderung per Differenztest gegen n33t_langsam.c abgesichert, siehe BEFUND.md):
//  (1) Block: Gray-Code ueber G (u0 bzw. A = 2^12 (u0+1) mod 2^32-1 wird je Schritt um +-rotl(lam^-1, j+12) verschoben
//      statt je G neu multipliziert) und SSE4.1 ueber 4 Ratewerte G (die zwei niedrigsten D-Bits als Spuren);
//      je (G, Rauschwert) nur Vorfilter (q8 & D) == G im Vektor, Treffer exakt wie in der Basis nachgerechnet.
//  (2) OpenMP ueber Aussenlaeufe.
//  (3) (Modus lauf) Aufzaehlung der C19-Loesungen (Q18, Q17) per Tiefensuche statt Zufallsziehung + Erreichbarkeitstest,
//      Kettenteil Q1..Q5 je Blatt (haengt nur von Q0 und o = Q17|Q18 ab), freie Q17-Bits als Varianten.
//  (4) (Modus lauf) Dreier ueber analytische Linearisierung mod 2^32-1 + globale Rauschtabelle statt Stichprobe je Fall.
// Aufrufe:  n33t_laeufer vergleich SEED AUSSEN W0 K            (Aussenlaeufe wie n33t_fast.c; DUMP=1, PROFIL=1, BLOCK=basis)
//           n33t_laeufer lauf ...                               (siehe unten)
#include "qmd5.h"
#include <time.h>
#include <math.h>
#include <immintrin.h>
#include <x86intrin.h>
#include <omp.h>
#include CHAIN_H
#include ZIEL_H   /* TZ29..TZ32 */

static inline uint32_t rr(uint32_t x, int s) { return (x >> s) | (x << (32 - s)); }
#define FF(x, y, z) (((x) & (y)) | (~(x) & (z)))
static const uint64_t NN = 0xFFFFFFFFull;
static inline uint64_t fo(uint64_t x) { x = (x & NN) + (x >> 32); x = (x & NN) + (x >> 32); return x == NN ? 0 : x; }
static inline uint64_t mdn(int64_t x) { if (x >= 0) return fo((uint64_t)x); uint64_t y = fo((uint64_t)(-x)); return y ? NN - y : 0; }
static inline uint64_t mul(uint64_t a, uint64_t b) { return fo(a * b); }
static uint64_t pwr(int e) { return 1ull << (((e % 32) + 32) % 32); }
static int64_t eg(int64_t a, int64_t b, int64_t *x, int64_t *y) { if (!b) { *x = 1; *y = 0; return a; } int64_t x1, y1; int64_t g = eg(b, a % b, &x1, &y1); *x = y1; *y = x1 - (a / b) * y1; return g; }
/* kanonische Reste mod M = 2^32-1 in [0, M-1] */
static inline uint32_t madd(uint32_t a, uint32_t b) { uint64_t s = (uint64_t)a + b; s = (s & NN) + (s >> 32); return s == NN ? 0 : (uint32_t)s; }
static inline uint32_t msub(uint32_t a, uint32_t b) { return a >= b ? a - b : (uint32_t)(a + NN - b); }
static inline uint32_t rotc(uint32_t x, int k) { return x == 0xFFFFFFFFu ? 0 : rl32(x, k); }   /* x * 2^k mod M, kanonisch */

static int PROF_ON = 0;
static volatile int STOP = 0; static int STOPP_TREFFER = 0; static int BLOCK_BASIS = 0; static int ACHT = 0; static int C18STAT = 0;   /* BLOCK_BASIS: Differenztest skalarer Basisblock */   /* Zeitlimit / Halt beim ersten Treffer */
static uint32_t T29 = TZ29, T30 = TZ30, T31 = TZ31, T32 = TZ32, c31;
static inline uint32_t chain4(uint32_t Q5, uint32_t Q7, uint32_t k27, uint32_t u, uint32_t *q8, uint32_t *q9, uint32_t *q24) {
    uint32_t Q8 = Q7 + rl32(rr(u + 1u, 20) + k27, 7); uint32_t Q9 = u - c31 - 1u - Q8 - KT[12]; uint32_t Q24 = rr(T29 - u, 5) - u - KT[28] + Q9 + KT[13];
    *q8 = Q8; *q9 = Q9; *q24 = Q24; return rr(Q24 + 1u, 5) + 2u - KT[24] - rr(Q9 - Q8, 12) + Q5 + KT[9]; }
static uint64_t lam4, lam4i;
static uint64_t beta4(uint32_t Q5, uint32_t Q7, uint32_t k27) {
    uint64_t c8 = mdn((int64_t)Q7 + (int64_t)pwr(19) + (int64_t)mul(pwr(7), fo(k27)));
    uint64_t c9 = mdn(-(int64_t)c31 - 1 - (int64_t)KT[12] - (int64_t)c8);
    uint64_t c24 = mdn((int64_t)mul(pwr(27), T29) - KT[28] + (int64_t)c9 + KT[13]);
    return mdn((int64_t)mul(pwr(27), mdn((int64_t)c24 + 1)) + 2 - (int64_t)KT[24] - (int64_t)mul(pwr(20), mdn((int64_t)c9 - (int64_t)c8)) + Q5 + KT[9]); }

/* ---------------- DP ueber Q17 (wortgleich aus n33t_fast.c) ---------------- */
static int dp17(uint32_t Q18, uint32_t k1, uint32_t KK, uint32_t *out, int maxo) {
    int n = 0; uint32_t pre[33]; uint8_t c1s[33], c2s[33], vn[33]; int d = 0; pre[0] = 0; c1s[0] = 0; c2s[0] = 0; vn[0] = 0;
    while (d >= 0) {
        if (d == 32) { if (n < maxo) out[n] = pre[32]; n++; d--; continue; }
        if (vn[d] > 1) { d--; continue; }
        int v = vn[d]++; int q18 = (Q18 >> d) & 1, k1j = (k1 >> d) & 1, kkj = (KK >> d) & 1;
        int o = v | q18; int no = !o; int c1 = c1s[d]; int q15 = no ^ k1j ^ c1; int nc1 = (no & k1j) | (no & c1) | (k1j & c1);
        int m = q15 ? q18 : v; int sum = kkj + (!q15) + (!m) + c2s[d]; if (sum & 1) continue;
        pre[d + 1] = pre[d] | ((uint32_t)v << d); c1s[d + 1] = (uint8_t)nc1; c2s[d + 1] = (uint8_t)(sum >> 1); vn[d + 1] = 0; d++; }
    return n; }
static uint8_t TR[8][64];
static void build_tr(void) {
    for (int b = 0; b < 8; b++) { int q18 = b & 1, k1j = (b >> 1) & 1, kkj = (b >> 2) & 1;
        for (int set = 0; set < 64; set++) { int nxt = 0;
            for (int st = 0; st < 6; st++) if (set >> st & 1) { int c1 = st & 1, c2 = st >> 1;
                for (int v = 0; v < 2; v++) { int o = v | q18; int no = !o; int q15 = no ^ k1j ^ c1; int nc1 = (no & k1j) | (no & c1) | (k1j & c1);
                    int m = q15 ? q18 : v; int sum = kkj + (!q15) + (!m) + c2; if (sum & 1) continue; nxt |= 1 << (nc1 + 2 * (sum >> 1)); } }
            TR[b][set] = (uint8_t)nxt; } } }
static inline int reach17(uint32_t Q18, uint32_t k1, uint32_t KK) {
    int set = 1;
    for (int j = 0; j < 32 && set; j++) set = TR[((Q18 >> j) & 1) | (((k1 >> j) & 1) << 1) | (((KK >> j) & 1) << 2)][set];
    return set != 0; }

/* ---------------- Rauschtabelle 4er-Block (wortgleiches Verfahren wie n33t_fast.c) ---------------- */
#define KMAX 128
static uint32_t W4[KMAX];            /* nu_w * lam^-1 mod M (kanonisch), sortiert nach Haeufigkeit */
static __m128i WPv[KMAX], WP1v[KMAX], WBv[KMAX]; /* rotl(W4,12) = W', W'+1, W' ^ 0x80000000 (fuer vorzeichenbehafteten Vergleich), je 4-fach */
static void tab_sync_impl(int KR);
#define TAB_SYNC(KR) tab_sync_impl(KR)
static int RAUSCH_WURZEL = 0;   /* 0: Tabelle wie Basis (zufaellige u, Fc); 1: wurzelbedingt (Fc = -r(u), d. h. phi(u) = 0) */
static void build_w4(int KR) {
    static uint64_t nv[1 << 16]; static long nc[1 << 16]; int n = 0; uint64_t t = 99;
    for (int i = 0; i < 2000; i++) { uint32_t Q4 = (uint32_t)(t = mix64(t)), Q5 = (uint32_t)(t = mix64(t)), Q6 = (uint32_t)(t = mix64(t)), Q7 = (uint32_t)(t = mix64(t));
        uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8]; uint64_t b = beta4(Q5, Q7, k27);
        for (int j = 0; j < 200; j++) { uint32_t u = (uint32_t)(t = mix64(t)), Fc = (uint32_t)(t = mix64(t)), a1, a2, a3;
            uint32_t r = chain4(Q5, Q7, k27, u, &a1, &a2, &a3); if (RAUSCH_WURZEL) Fc = 0u - r;
            uint64_t ph = fo((uint64_t)(uint32_t)(r + Fc)); uint64_t nu = mdn((int64_t)ph - (int64_t)mul(lam4, u) - (int64_t)b - (int64_t)fo(Fc));
            int k; for (k = 0; k < n; k++) if (nv[k] == nu) { nc[k]++; break; } if (k == n && n < (1 << 16)) { nv[n] = nu; nc[n] = 1; n++; } } }
    for (int w = 0; w < KR; w++) { int bi = 0; for (int k = 1; k < n; k++) if (nc[k] > nc[bi]) bi = k; W4[w] = (uint32_t)mul(nv[bi], lam4i); nc[bi] = -1; }
    for (int w = 0; w < KR; w++) { uint32_t wp = rotc(W4[w], 12); WPv[w] = _mm_set1_epi32((int)wp); WP1v[w] = _mm_set1_epi32((int)(wp + 1u)); WBv[w] = _mm_set1_epi32((int)(wp ^ 0x80000000u)); }
    TAB_SYNC(KR);
}

/* ---------------- Rauschtabellen als Struktur; klassenbedingt nach Oberbits von k27, Q7, Q5 ----------------
   (drei Uebertraege der Blockkette haben operandenabhaengige Wahrscheinlichkeiten: rr(u+1,20) + k27, Q7 + rotl(.,7), ... + Q5) */
typedef struct { uint32_t W4[KMAX]; __m128i WP1v[KMAX], WBv[KMAX]; float F[KMAX]; int K; } tab_t;   /* F: Anteil der Stichproben je Eintrag; K: Klassen-K (angepasst) */
static tab_t TAB0 __attribute__((aligned(16)));
static tab_t *TABK = NULL;
static int KLB = 0;   /* Klassenbits je Groesse (0 = keine Klassen) */
static inline int klasse(uint32_t k27, uint32_t Q7, uint32_t Q5) { if (!KLB) return 0; int sh = 32 - KLB; return (int)((k27 >> sh) | ((Q7 >> sh) << KLB) | ((Q5 >> sh) << (2 * KLB))); }
static void tab_fuellen(tab_t *T, const uint32_t *w4, int KR) {
    for (int w = 0; w < KR; w++) { T->W4[w] = w4[w]; uint32_t wp = rotc(w4[w], 12); T->WP1v[w] = _mm_set1_epi32((int)(wp + 1u)); T->WBv[w] = _mm_set1_epi32((int)(wp ^ 0x80000000u)); } }
static void build_tabk(int KR, int nper, uint64_t seed) {
    int ncl = 1 << (3 * KLB); TABK = aligned_alloc(16, (size_t)ncl * sizeof(tab_t));
    #pragma omp parallel for schedule(dynamic, 1)
    for (int cl = 0; cl < ncl; cl++) {
        int HS = 1 << 13; uint64_t *hv = malloc(8 * (size_t)HS); long *hc = calloc((size_t)HS, sizeof(long)); uint64_t t = mix64(seed ^ (0x51ED0000ull + (uint64_t)cl));
        uint32_t mk = KLB ? (0xFFFFFFFFu >> KLB) : 0xFFFFFFFFu; int sh = 32 - KLB; uint32_t cm = (1u << KLB) - 1;
        for (int i = 0; i < nper; i++) {
            uint32_t k27 = ((uint32_t)(t = mix64(t)) & mk) | (KLB ? (uint32_t)(cl & cm) << sh : 0);
            uint32_t Q7 = ((uint32_t)(t = mix64(t)) & mk) | (KLB ? (uint32_t)((cl >> KLB) & cm) << sh : 0);
            uint32_t Q5 = ((uint32_t)(t = mix64(t)) & mk) | (KLB ? (uint32_t)((cl >> (2 * KLB)) & cm) << sh : 0);
            uint64_t b = beta4(Q5, Q7, k27);
            for (int j = 0; j < 200; j++) { uint32_t u = (uint32_t)(t = mix64(t)), a1, a2, a3; uint32_t r = chain4(Q5, Q7, k27, u, &a1, &a2, &a3); uint32_t Fc = 0u - r;
                uint64_t nu = mdn(0 - (int64_t)mul(lam4, u) - (int64_t)b - (int64_t)fo(Fc));   /* wurzelbedingt: phi(u) = 0 */
                uint32_t hh = (uint32_t)(mix64(nu) & (uint64_t)(HS - 1)); while (hc[hh] && hv[hh] != nu) hh = (hh + 1) & (HS - 1); hv[hh] = nu; hc[hh]++; } }
        uint32_t w4[KMAX]; float fr[KMAX]; double totc = (double)nper * 200;
        for (int w = 0; w < KR; w++) { int bi = 0; for (int k = 1; k < HS; k++) if (hc[k] > hc[bi]) bi = k; w4[w] = (uint32_t)mul(hv[bi], lam4i); fr[w] = (float)(hc[bi] > 0 ? hc[bi] / totc : 0); hc[bi] = -1; }
        tab_fuellen(&TABK[cl], w4, KR); memcpy(TABK[cl].F, fr, sizeof fr); TABK[cl].K = KR; free(hv); free(hc); } }
/* angepasstes K je Klasse: alle Eintraege mit Anteil >= tau; tau per Bisektion so, dass das mittlere K = kmit (Klassen gleich haeufig) */
static double adapt_k(double kmit, int kmax) {
    int ncl = 1 << (3 * KLB); double lo = 0, hi = 1;
    for (int it = 0; it < 60; it++) { double tau = 0.5 * (lo + hi), sum = 0;
        for (int cl = 0; cl < ncl; cl++) { int k = 0; while (k < kmax && TABK[cl].F[k] >= tau) k++; if (k < 1) k = 1; sum += k; }
        if (sum / ncl > kmit) lo = tau; else hi = tau; }
    double tau = hi; long sum = 0; int kmin = kmax, kmx = 0;
    for (int cl = 0; cl < ncl; cl++) { int k = 0; while (k < kmax && TABK[cl].F[k] >= tau) k++; if (k < 1) k = 1; TABK[cl].K = k; sum += k; if (k < kmin) kmin = k; if (k > kmx) kmx = k; }
    fprintf(stderr, "# angepasstes K: Ziel-Mittel %.1f, erreicht %.2f, Schwelle %.3g, K je Klasse %d..%d\n", kmit, (double)sum / ncl, tau, kmin, kmx);
    return tau; }

static void tab_sync_impl(int KR) { tab_fuellen(&TAB0, W4, KR); }
/* ---------------- Block-Loeser ---------------- */
typedef struct { uint32_t u, q8, q9, q24; } wurzel_t;
/* Referenz (wortgleich zur Basis-Schleife): alle G in der Reihenfolge sub = (sub - D) & D */
static int block_basis_t(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR, wurzel_t *out, int maxo, long *ng, const tab_t *T) {
    (void)Q4; uint32_t D = Q7 ^ Q6; uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8]; uint64_t b0 = beta4(Q5, Q7, k27);
    int n = 0; uint32_t sub = 0;
    do { uint32_t G = sub; (*ng)++; uint64_t bt = mdn((int64_t)b0 + (int64_t)fo(Q6 ^ G)); uint64_t u0 = mul(mdn(-(int64_t)bt), lam4i);
        for (int w = 0; w < KR; w++) { uint64_t uu = u0 >= T->W4[w] ? u0 - T->W4[w] : u0 + NN - T->W4[w]; uint32_t uv = (uint32_t)uu, q8, q9, q24;
            uint32_t r = chain4(Q5, Q7, k27, uv, &q8, &q9, &q24); if ((q8 & D) != G) continue; if ((uint32_t)(r + FF(q8, Q7, Q6)) != 0) continue;
            if (n < maxo) { out[n].u = uv; out[n].q8 = q8; out[n].q9 = q9; out[n].q24 = q24; } n++; }
        sub = (sub - D) & D; } while (sub);
    return n < maxo ? n : maxo; }
#ifndef UNROLL8
#define UNROLL8 0
#endif
#ifndef EXAKT
#define EXAKT 1   /* 1: y0 = 0 wird wie in der Basis als 0xFFFFFFFF gefuehrt (uv = 0xFFFFFFFE), sonst Abweichung mit P ~ 2^-32 je Kandidat */
#endif
/* Gray-Code + SSE4.1: Spuren = die 4 Kombinationen der zwei niedrigsten D-Bits; A = 2^12 (u0 + 1) mod M kanonisch.
   Fuer Rauschwert w: y0 = A - rotl(W4[w],12) mod M (= rr(uv+1,20) der Basis), y1 = y0 + k27, q8 = Q7 + rotl(y1,7).
   Vorfilter (q8 & D) == G; Treffer: uv = u0 - W4[w] mod M und exakte Basispruefung. */
/* volle Blockpruefung im Vektor fuer Spuren mit bestandenem Vorfilter (m): uv = rotl(y1 - k27, 20) - 1 (da y0 = rr(uv+1,20)),
   Q8 = Q7 + rotl(y1,7), Q9 = uv - c31 - 1 - Q8 - K12, Q24 = rr(T29-uv,5) - uv - K28 + Q9 + K13,
   r = rr(Q24+1,5) + 2 - K24 - rr(Q9-Q8,12) + Q5 + K9; Wurzel, wenn r + (Q6 ^ G) == 0. Echte Wurzeln skalar exakt nachgerechnet. */
typedef struct { __m128i k27v, Q7v, Q6v, C9v, T29v, C24v, C5v, zero; uint32_t Q5, Q6, Q7, D, k27; } blkv_t;
static void blkv_init(blkv_t *V, uint32_t Q5, uint32_t Q6, uint32_t Q7, uint32_t D, uint32_t k27) {
    V->k27v = _mm_set1_epi32((int)k27); V->Q7v = _mm_set1_epi32((int)Q7); V->Q6v = _mm_set1_epi32((int)Q6);
    V->C9v = _mm_set1_epi32((int)(c31 + 1u + KT[12])); V->T29v = _mm_set1_epi32((int)T29); V->C24v = _mm_set1_epi32((int)(KT[13] - KT[28]));
    V->C5v = _mm_set1_epi32((int)(Q5 + KT[9] + 2u - KT[24])); V->zero = _mm_setzero_si128(); V->Q5 = Q5; V->Q6 = Q6; V->Q7 = Q7; V->D = D; V->k27 = k27; }
#define ROTL_V(x, k) _mm_or_si128(_mm_slli_epi32((x), (k)), _mm_srli_epi32((x), 32 - (k)))
static __attribute__((noinline)) int blk_voll(int m, __m128i y1, __m128i Gv, int w, const blkv_t *V, wurzel_t *out, int n, int maxo) {
    (void)w;
    __m128i y0 = _mm_sub_epi32(y1, V->k27v);
    __m128i uv = _mm_sub_epi32(ROTL_V(y0, 20), _mm_set1_epi32(1));
    __m128i q8 = _mm_add_epi32(ROTL_V(y1, 7), V->Q7v);
    __m128i q9 = _mm_sub_epi32(_mm_sub_epi32(uv, q8), V->C9v);
    __m128i t = _mm_sub_epi32(V->T29v, uv);
    __m128i q24 = _mm_add_epi32(_mm_add_epi32(_mm_sub_epi32(ROTL_V(t, 27), uv), q9), V->C24v);
    __m128i a = _mm_add_epi32(q24, _mm_set1_epi32(1)); __m128i b = _mm_sub_epi32(q9, q8);
    __m128i r = _mm_add_epi32(_mm_sub_epi32(ROTL_V(a, 27), ROTL_V(b, 20)), V->C5v);
    __m128i ph = _mm_add_epi32(r, _mm_xor_si128(V->Q6v, Gv));
    int mm = _mm_movemask_ps(_mm_castsi128_ps(_mm_cmpeq_epi32(ph, V->zero))) & m;
    if (__builtin_expect(mm != 0, 0)) {
        uint32_t ul[4], gl[4]; _mm_storeu_si128((__m128i *)ul, uv); _mm_storeu_si128((__m128i *)gl, Gv);
        for (int l = 0; l < 4; l++) if (mm >> l & 1) {
            uint32_t q8s, q9s, q24s; uint32_t rr_ = chain4(V->Q5, V->Q7, V->k27, ul[l], &q8s, &q9s, &q24s);
            if ((q8s & V->D) != gl[l]) continue; if ((uint32_t)(rr_ + FF(q8s, V->Q7, V->Q6)) != 0) continue;   /* exakte Basispruefung */
            if (n < maxo) { out[n].u = ul[l]; out[n].q8 = q8s; out[n].q9 = q9s; out[n].q24 = q24s; } n++; } }
    return n; }
/* Treffer im Vorfilter: exakte Nachrechnung wie in der Basis (alte Fassung, nicht mehr benutzt) */
static __attribute__((noinline)) int blk_treffer(int m, __m128i Av, __m128i Gv, int w, uint32_t Q5, uint32_t Q6, uint32_t Q7, uint32_t D, uint32_t k27, wurzel_t *out, int n, int maxo) {
    uint32_t Al[4], Gl[4]; _mm_storeu_si128((__m128i *)Al, Av); _mm_storeu_si128((__m128i *)Gl, Gv);
    for (int l = 0; l < 4; l++) if (m >> l & 1) {
        uint32_t u0 = msub(rotc(rr(Al[l], 12), 0), 1u);   /* u0 + 1 = 2^-12 A */
        uint32_t uv = msub(u0, W4[w]), q8s, q9, q24; uint32_t r = chain4(Q5, Q7, k27, uv, &q8s, &q9, &q24);
        if ((q8s & D) != Gl[l]) continue;
        if ((uint32_t)(r + FF(q8s, Q7, Q6)) != 0) continue;
        if (n < maxo) { out[n].u = uv; out[n].q8 = q8s; out[n].q9 = q9; out[n].q24 = q24; } n++; }
    return n; }
static int block_simd_t(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR, wurzel_t *out, int maxo, long *ng, const tab_t *T) {
    uint32_t D = Q7 ^ Q6; int wt = __builtin_popcount(D);
    if (wt < 2) return block_basis_t(Q4, Q5, Q6, Q7, KR, out, maxo, ng, T);
    uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8]; uint64_t b0 = beta4(Q5, Q7, k27);
    int n = 0;
    int a = __builtin_ctz(D); uint32_t D2 = D & (D - 1); int b = __builtin_ctz(D2); uint32_t Dhi = D2 & (D2 - 1);
    int nh = wt - 2; int pos[32]; { uint32_t x = Dhi; int k = 0; while (x) { pos[k++] = __builtin_ctz(x); x &= x - 1; } }
    const uint32_t L = (uint32_t)lam4i;
    /* G = 0: u0 = -(b0 + fo(Q6)) * lam^-1 */
    uint32_t u00 = (uint32_t)mul(mdn(-(int64_t)mdn((int64_t)b0 + (int64_t)fo(Q6))), lam4i);
    uint32_t Ahi = rotc(u00 + 1u, 12);
    uint32_t Ra = rotc(L, (a + 12) & 31), Rb = rotc(L, (b + 12) & 31);
    uint32_t da = ((Q6 >> a) & 1) ? Ra : msub(0, Ra), db = ((Q6 >> b) & 1) ? Rb : msub(0, Rb), dab = madd(da, db);
    const __m128i dv = _mm_set_epi32((int)dab, (int)db, (int)da, 0);
    const __m128i Gc = _mm_set_epi32((int)((1u << a) | (1u << b)), (int)(1u << b), (int)(1u << a), 0);
    const __m128i ones = _mm_set1_epi32(-1), zero = _mm_setzero_si128();
    const __m128i k27v = _mm_set1_epi32((int)k27), Q7v = _mm_set1_epi32((int)Q7), Dv = _mm_set1_epi32((int)D), biasv = _mm_set1_epi32((int)0x80000000u);
    blkv_t V; blkv_init(&V, Q5, Q6, Q7, D, k27);
    uint32_t Rp[32], RpN[32]; for (int j = 0; j < nh; j++) { Rp[j] = rotc(L, (pos[j] + 12) & 31); RpN[j] = msub(0, Rp[j]); }
    uint32_t Ghi = 0; uint32_t cnt = 0, lim = 1u << nh;
    for (;;) {
        /* Spuren: A_l = Ahi + dv_l mod M, G_l = Ghi | Gc_l */
        __m128i Av = _mm_add_epi32(_mm_set1_epi32((int)Ahi), dv);
        { __m128i nc = _mm_cmpeq_epi32(_mm_max_epu32(Av, dv), Av); Av = _mm_sub_epi32(Av, _mm_andnot_si128(nc, ones)); Av = _mm_andnot_si128(_mm_cmpeq_epi32(Av, ones), Av); }
        __m128i Gv = _mm_or_si128(_mm_set1_epi32((int)Ghi), Gc); __m128i Akv = _mm_add_epi32(Av, k27v); __m128i Abv = _mm_xor_si128(Av, biasv);
/* y1 = y0 + k27 mit y0 = A - W' - [A <= W'] (= rr(uv+1,20) der Basis, auch im Randfall uv = 0xFFFFFFFE):
   ge1 = [A > W'] (vorzeichenbehaftet auf A^2^31, W'^2^31); y1 = (A + k27) - (W'+1) - ge1. Vorfilter (Q7 + rotl(y1,7)) & D == G. */
#define BLK_Y1(w) _mm_sub_epi32(_mm_sub_epi32(Akv, T->WP1v[w]), _mm_cmpgt_epi32(Abv, T->WBv[w]))
#define BLK_Q8(w) ({ __m128i y1_ = BLK_Y1(w); __m128i z_ = _mm_or_si128(_mm_slli_epi32(y1_, 7), _mm_srli_epi32(y1_, 25)); \
            _mm_cmpeq_epi32(_mm_and_si128(_mm_add_epi32(z_, Q7v), Dv), Gv); })
        int w = 0;
#if UNROLL8
        for (; w + 8 <= KR; w += 8) {   /* 8 Rauschwerte je Durchlauf, eine gemeinsame Maske */
            __m128i e0 = BLK_Q8(w), e1 = BLK_Q8(w + 1), e2 = BLK_Q8(w + 2), e3 = BLK_Q8(w + 3), e4 = BLK_Q8(w + 4), e5 = BLK_Q8(w + 5), e6 = BLK_Q8(w + 6), e7 = BLK_Q8(w + 7);
            __m128i o = _mm_or_si128(_mm_or_si128(_mm_or_si128(e0, e1), _mm_or_si128(e2, e3)), _mm_or_si128(_mm_or_si128(e4, e5), _mm_or_si128(e6, e7)));
            if (__builtin_expect(_mm_movemask_ps(_mm_castsi128_ps(o)) != 0, 0)) {
                __m128i ev[8] = {e0, e1, e2, e3, e4, e5, e6, e7};
                for (int k = 0; k < 8; k++) { int m = _mm_movemask_ps(_mm_castsi128_ps(ev[k])); if (m) n = blk_voll(m, BLK_Y1(w + k), Gv, w + k, &V, out, n, maxo); } }
        }
#endif
        for (; w + 4 <= KR; w += 4) {   /* 4 Rauschwerte je Durchlauf, eine gemeinsame Maske */
            __m128i e0 = BLK_Q8(w), e1 = BLK_Q8(w + 1), e2 = BLK_Q8(w + 2), e3 = BLK_Q8(w + 3);
            if (__builtin_expect(_mm_movemask_ps(_mm_castsi128_ps(_mm_or_si128(_mm_or_si128(e0, e1), _mm_or_si128(e2, e3)))) != 0, 0)) {
                __m128i ev[4] = {e0, e1, e2, e3};
                for (int k = 0; k < 4; k++) { int m = _mm_movemask_ps(_mm_castsi128_ps(ev[k])); if (m) n = blk_voll(m, BLK_Y1(w + k), Gv, w + k, &V, out, n, maxo); } }
        }
        for (; w < KR; w++) { int m = _mm_movemask_ps(_mm_castsi128_ps(BLK_Q8(w))); if (__builtin_expect(m, 0)) n = blk_voll(m, BLK_Y1(w), Gv, w, &V, out, n, maxo); }
#undef BLK_Q8
#undef BLK_Y1
        cnt++; if (cnt == lim) break;
        int j = __builtin_ctz(cnt); int p = pos[j];
        Ahi = madd(Ahi, (((Q6 ^ Ghi) >> p) & 1) ? Rp[j] : RpN[j]);   /* msub(A, R) = madd(A, M - R) */
        Ghi ^= 1u << p;
    }
    *ng += 1l << wt;
    return n < maxo ? n : maxo; }

/* Variante mit 8 Ratewerten G je Gray-Schritt: Spuren = Kombinationen der 3 niedrigsten D-Bits (zwei Vektoren, Bit c = 0/1);
   gleiche Formeln wie block_simd_t, die Tabellenladungen je Rauschwert werden von beiden Vektoren geteilt. */
static int block_simd8_t(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR, wurzel_t *out, int maxo, long *ng, const tab_t *T) {
    uint32_t D = Q7 ^ Q6; int wt = __builtin_popcount(D);
    if (wt < 3) return block_simd_t(Q4, Q5, Q6, Q7, KR, out, maxo, ng, T);
    uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8]; uint64_t b0 = beta4(Q5, Q7, k27);
    int n = 0;
    int a = __builtin_ctz(D); uint32_t D2 = D & (D - 1); int b = __builtin_ctz(D2); uint32_t D3 = D2 & (D2 - 1); int c = __builtin_ctz(D3); uint32_t Dhi = D3 & (D3 - 1);
    int nh = wt - 3; int pos[32]; { uint32_t x = Dhi; int k = 0; while (x) { pos[k++] = __builtin_ctz(x); x &= x - 1; } }
    const uint32_t L = (uint32_t)lam4i;
    uint32_t u00 = (uint32_t)mul(mdn(-(int64_t)mdn((int64_t)b0 + (int64_t)fo(Q6))), lam4i);
    uint32_t Ahi = rotc(u00 + 1u, 12);
    uint32_t Ra = rotc(L, (a + 12) & 31), Rb = rotc(L, (b + 12) & 31), Rc = rotc(L, (c + 12) & 31);
    uint32_t da = ((Q6 >> a) & 1) ? Ra : msub(0, Ra), db = ((Q6 >> b) & 1) ? Rb : msub(0, Rb), dc = ((Q6 >> c) & 1) ? Rc : msub(0, Rc), dab = madd(da, db);
    const __m128i dv0 = _mm_set_epi32((int)dab, (int)db, (int)da, 0);
    const __m128i dv1 = _mm_set_epi32((int)madd(dab, dc), (int)madd(db, dc), (int)madd(da, dc), (int)dc);
    const __m128i Gc0 = _mm_set_epi32((int)((1u << a) | (1u << b)), (int)(1u << b), (int)(1u << a), 0);
    const __m128i Gc1 = _mm_or_si128(Gc0, _mm_set1_epi32((int)(1u << c)));
    const __m128i ones = _mm_set1_epi32(-1);
    const __m128i k27v = _mm_set1_epi32((int)k27), Q7v = _mm_set1_epi32((int)Q7), Dv = _mm_set1_epi32((int)D), biasv = _mm_set1_epi32((int)0x80000000u);
    blkv_t V; blkv_init(&V, Q5, Q6, Q7, D, k27);
    uint32_t Rp[32], RpN[32]; for (int j = 0; j < nh; j++) { Rp[j] = rotc(L, (pos[j] + 12) & 31); RpN[j] = msub(0, Rp[j]); }
    uint32_t Ghi = 0; uint32_t cnt = 0, lim = 1u << nh;
#define MADDV(A, dv) ({ __m128i s_ = _mm_add_epi32((A), (dv)); __m128i nc_ = _mm_cmpeq_epi32(_mm_max_epu32(s_, (dv)), s_); s_ = _mm_sub_epi32(s_, _mm_andnot_si128(nc_, ones)); _mm_andnot_si128(_mm_cmpeq_epi32(s_, ones), s_); })
    for (;;) {
        __m128i Ab = _mm_set1_epi32((int)Ahi), Gb = _mm_set1_epi32((int)Ghi);
        __m128i Av0 = MADDV(Ab, dv0), Av1 = MADDV(Ab, dv1);
        __m128i Gv0 = _mm_or_si128(Gb, Gc0), Gv1 = _mm_or_si128(Gb, Gc1);
        __m128i Akv0 = _mm_add_epi32(Av0, k27v), Akv1 = _mm_add_epi32(Av1, k27v), Abv0 = _mm_xor_si128(Av0, biasv), Abv1 = _mm_xor_si128(Av1, biasv);
#define Y1S(Ak, Abx, w) _mm_sub_epi32(_mm_sub_epi32((Ak), T->WP1v[w]), _mm_cmpgt_epi32((Abx), T->WBv[w]))
#define Q8S(Ak, Abx, Gx, w) ({ __m128i y1_ = Y1S(Ak, Abx, w); __m128i z_ = _mm_or_si128(_mm_slli_epi32(y1_, 7), _mm_srli_epi32(y1_, 25)); \
            _mm_cmpeq_epi32(_mm_and_si128(_mm_add_epi32(z_, Q7v), Dv), (Gx)); })
        int w = 0;
        for (; w + 2 <= KR; w += 2) {
            __m128i e00 = Q8S(Akv0, Abv0, Gv0, w), e10 = Q8S(Akv1, Abv1, Gv1, w), e01 = Q8S(Akv0, Abv0, Gv0, w + 1), e11 = Q8S(Akv1, Abv1, Gv1, w + 1);
            if (__builtin_expect(_mm_movemask_ps(_mm_castsi128_ps(_mm_or_si128(_mm_or_si128(e00, e10), _mm_or_si128(e01, e11)))) != 0, 0)) {
                int m;
                if ((m = _mm_movemask_ps(_mm_castsi128_ps(e00)))) n = blk_voll(m, Y1S(Akv0, Abv0, w), Gv0, w, &V, out, n, maxo);
                if ((m = _mm_movemask_ps(_mm_castsi128_ps(e10)))) n = blk_voll(m, Y1S(Akv1, Abv1, w), Gv1, w, &V, out, n, maxo);
                if ((m = _mm_movemask_ps(_mm_castsi128_ps(e01)))) n = blk_voll(m, Y1S(Akv0, Abv0, w + 1), Gv0, w + 1, &V, out, n, maxo);
                if ((m = _mm_movemask_ps(_mm_castsi128_ps(e11)))) n = blk_voll(m, Y1S(Akv1, Abv1, w + 1), Gv1, w + 1, &V, out, n, maxo); }
        }
        for (; w < KR; w++) { int m;
            if ((m = _mm_movemask_ps(_mm_castsi128_ps(Q8S(Akv0, Abv0, Gv0, w))))) n = blk_voll(m, Y1S(Akv0, Abv0, w), Gv0, w, &V, out, n, maxo);
            if ((m = _mm_movemask_ps(_mm_castsi128_ps(Q8S(Akv1, Abv1, Gv1, w))))) n = blk_voll(m, Y1S(Akv1, Abv1, w), Gv1, w, &V, out, n, maxo); }
#undef Q8S
#undef Y1S
        cnt++; if (cnt == lim) break;
        int j = __builtin_ctz(cnt); int p = pos[j];
        Ahi = madd(Ahi, (((Q6 ^ Ghi) >> p) & 1) ? Rp[j] : RpN[j]);
        Ghi ^= 1u << p;
    }
#undef MADDV
    *ng += 1l << wt;
    return n < maxo ? n : maxo; }
static int block_basis(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR, wurzel_t *out, int maxo, long *ng) { tab_fuellen(&TAB0, W4, KR); return block_basis_t(Q4, Q5, Q6, Q7, KR, out, maxo, ng, &TAB0); }
static int block_simd(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR, wurzel_t *out, int maxo, long *ng) { return block_simd_t(Q4, Q5, Q6, Q7, KR, out, maxo, ng, &TAB0); }
/* ---------------- Dreier (Basisverfahren: Stichprobe je Fall) ---------------- */
static uint64_t lam3 = 0x06f7fc00ull, lam3g = 5, lam3r;
static void init_lam3(void) { uint64_t Ng = NN / lam3g; int64_t xi, yi; eg((int64_t)((lam3 / lam3g) % Ng), (int64_t)Ng, &xi, &yi); lam3r = (uint64_t)(((xi % (int64_t)Ng) + (int64_t)Ng) % (int64_t)Ng); }
/* ruft cb(Q10) fuer jede Dreierloesung; Q[] traegt alle anderen Register */
static int triple_basis(uint32_t *Q, uint64_t s, uint32_t *sol, int maxs) {
    int nsol = 0; uint32_t seen[48]; int ns = 0; uint64_t ts = s ^ 0x5555;
    for (int smp = 0; smp < 96 && ns < 48; smp++) { uint32_t x = (uint32_t)(ts = mix64(ts));
        Q[IDX(10)] = x; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q); uint64_t v = mdn((int64_t)fo(f_C22(Q)) - (int64_t)mul(lam3, x));
        int dup = 0; for (int k = 0; k < ns; k++) if (seen[k] == (uint32_t)v) dup = 1; if (dup) continue; seen[ns++] = (uint32_t)v;
        uint64_t c = mdn(-(int64_t)v); if (c % lam3g) continue; uint64_t Ng = NN / lam3g; uint64_t x0 = ((c / lam3g) % Ng) * lam3r % Ng;
        for (uint64_t kk = 0; kk < lam3g; kk++) { uint32_t Q10 = (uint32_t)(x0 + kk * Ng);
            Q[IDX(10)] = Q10; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q); if (f_C22(Q) != 0) continue;
            if (nsol < maxs) sol[nsol++] = Q10; } }
    return nsol; }

/* ---------------- Ausgabe, Gegenprobe ---------------- */
static void msg_from_q(const uint32_t *Q, uint32_t *M) { for (int gi = 0; gi < 16; gi++) M[gi] = rr(Q[IDX(gi)] - Q[IDX(gi - 1)], SH[gi]) - Q[IDX(gi - 4)] - FF(Q[IDX(gi - 1)], Q[IDX(gi - 2)], Q[IDX(gi - 3)]) - KT[gi]; }
static int gegenprobe(const uint32_t *Q) { uint32_t M[16], Qm[80]; msg_from_q(Q, M); md5_q(M, 33, Qm); for (int r2 = 0; r2 < 33; r2++) if (Qm[IDX(r2)] != Q[IDX(r2)]) return r2; return -1; }
typedef struct { char *p; size_t n, cap; } sbuf_t;
static void sb_printf(sbuf_t *b, const char *fmt, ...) __attribute__((format(printf, 2, 3)));
#include <stdarg.h>
static void sb_printf(sbuf_t *b, const char *fmt, ...) { if (b->cap - b->n < 256) { b->cap = b->cap * 2 + 4096; b->p = realloc(b->p, b->cap); } va_list ap; va_start(ap, fmt); int k = vsnprintf(b->p + b->n, b->cap - b->n, fmt, ap); va_end(ap); b->n += (size_t)k; }
static void print_hit(const uint32_t *Q, const char *tag) {
    uint32_t M[16]; msg_from_q(Q, M); int fd = gegenprobe(Q);
    #pragma omp critical(ausgabe)
    { printf("TREFFER %s block=", tag); for (int gi = 0; gi < 16; gi++) for (int bb = 0; bb < 4; bb++) printf("%02x", (M[gi] >> (8 * bb)) & 0xff);
      uint32_t z[4] = {T29, T32, T31, T30}; printf(" md5_q-Abweichung=%d ziel_le=", fd); for (int k = 0; k < 4; k++) for (int bb = 0; bb < 4; bb++) printf("%02x", (z[k] >> (8 * bb)) & 0xff);
      printf("\n"); fflush(stdout); }
}

/* ---------------- gemeinsame Initialisierung ---------------- */
static uint32_t k1g, c32g;
static void at_bauen(void);
static void init_all(int KR) {
    build_tr(); init_lam3(); at_bauen();
    c31 = rr(T31 - T30, 20) - (T30 & T29) - KT[31];
    lam4 = mdn((int64_t)pwr(8) - (int64_t)pwr(14) - (int64_t)pwr(20) - (int64_t)pwr(22)); { int64_t x, y; eg((int64_t)lam4, (int64_t)NN, &x, &y); lam4i = x >= 0 ? fo((uint64_t)x) : NN - fo((uint64_t)(-x)); }
    build_w4(KR);
    uint32_t Q[80]; memset(Q, 0, sizeof Q); c32g = 0u - f_Q15(Q); k1g = 1u - c32g;
}
static void q_init(uint32_t *Q) {
    memset(Q, 0, 80 * sizeof(uint32_t)); for (int k = 0; k < 4; k++) Q[IDX(-4 + k)] = IVW[k];
    Q[IDX(29)] = T29; Q[IDX(30)] = T30; Q[IDX(31)] = T31; Q[IDX(32)] = T32;
    Q[IDX(11)] = 0; Q[IDX(12)] = Q[IDX(13)] = 0xFFFFFFFFu; Q[IDX(19)] = Q[IDX(20)] = Q[IDX(22)] = Q[IDX(23)] = Q[IDX(25)] = Q[IDX(26)] = 0xFFFFFFFFu; Q[IDX(28)] = T29;
}

/* ================= Modus vergleich: Aussenlaeufe wie n33t_fast.c ================= */
typedef struct { long q17, acc, blk, tri, hit, bad, chk, reach, guesses, leaves, tcand, units; unsigned long long cy[5]; uint64_t fp; long bitc[32], lowz[33], highz[33]; } stat_t;
static void stat_add(stat_t *a, const stat_t *b) { a->q17 += b->q17; a->acc += b->acc; a->blk += b->blk; a->tri += b->tri; a->hit += b->hit; a->bad += b->bad; a->chk += b->chk; a->reach += b->reach; a->guesses += b->guesses; a->leaves += b->leaves; a->tcand += b->tcand; a->units += b->units; a->fp ^= b->fp; for (int i = 0; i < 32; i++) a->bitc[i] += b->bitc[i]; for (int i = 0; i < 33; i++) { a->lowz[i] += b->lowz[i]; a->highz[i] += b->highz[i]; } for (int i = 0; i < 5; i++) a->cy[i] += b->cy[i]; }
static int mode_vergleich(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "vergleich SEED AUSSEN W0 K\n"); return 2; }
    uint64_t s = strtoull(argv[2], 0, 10); long nout = atol(argv[3]); int W0 = atoi(argv[4]); int KR = atoi(argv[5]);
    int DUMP = getenv("DUMP") ? atoi(getenv("DUMP")) : 0, PROF = getenv("PROFIL") ? atoi(getenv("PROFIL")) : 0;
    int BB = getenv("BLOCK") && !strcmp(getenv("BLOCK"), "basis");
    init_all(KR);
    uint32_t *A0 = malloc(4 * nout), *A18 = malloc(4 * nout); uint64_t *AS = malloc(8 * nout);
    for (long it = 0; it < nout; it++) { A0[it] = (uint32_t)(s = mix64(s)); A18[it] = (uint32_t)(s = mix64(s)); AS[it] = s; }
    stat_t tot; memset(&tot, 0, sizeof tot); int nth = omp_get_max_threads(); sbuf_t *bufs = calloc(nth, sizeof(sbuf_t));
    double t0 = omp_get_wtime();
    #pragma omp parallel
    { stat_t st; memset(&st, 0, sizeof st); sbuf_t *sb = &bufs[omp_get_thread_num()];
      uint32_t Q[80]; q_init(Q); uint32_t *q17s = malloc(4 << 16); wurzel_t roots[64]; uint32_t sol[64];
      #pragma omp for schedule(dynamic, 1024)
      for (long it = 0; it < nout; it++) {
        unsigned long long c0 = PROF ? __rdtsc() : 0, c1;
        Q[IDX(0)] = A0[it]; Q[IDX(18)] = A18[it];
        Q[IDX(15)] = 0; Q[IDX(17)] = 0; uint32_t KK = f_C19(Q) + 2u;
        if (!reach17(Q[IDX(18)], k1g, KK)) { if (PROF) st.cy[0] += __rdtsc() - c0; continue; } st.reach++;
        if (PROF) { c1 = __rdtsc(); st.cy[0] += c1 - c0; c0 = c1; }
        int nq = dp17(Q[IDX(18)], k1g, KK, q17s, 1 << 16); if (nq > (1 << 16)) nq = 1 << 16;
        if (PROF) { c1 = __rdtsc(); st.cy[1] += c1 - c0; c0 = c1; }
        for (int qi = 0; qi < nq; qi++) {
            Q[IDX(17)] = q17s[qi]; st.q17++;
            Q[IDX(15)] = f_Q15(Q); Q[IDX(16)] = Q[IDX(15)];
            Q[IDX(1)] = f_Q1(Q); Q[IDX(2)] = f_Q2(Q); Q[IDX(3)] = f_Q3(Q); Q[IDX(4)] = f_Q4(Q); Q[IDX(5)] = f_Q5(Q); Q[IDX(6)] = f_Q6(Q); Q[IDX(7)] = f_Q7(Q);
            if (it < 2000 && f_C19(Q) != 0) st.bad++;
            uint32_t Q4 = Q[IDX(4)], Q5 = Q[IDX(5)], Q6 = Q[IDX(6)], Q7 = Q[IDX(7)];
            uint32_t D = Q7 ^ Q6;
            if (PROF) { c1 = __rdtsc(); st.cy[2] += c1 - c0; c0 = c1; }
            if (__builtin_popcount(D) > W0) continue; st.acc++;
            int nr = BB ? block_basis(Q4, Q5, Q6, Q7, KR, roots, 64, &st.guesses) : block_simd(Q4, Q5, Q6, Q7, KR, roots, 64, &st.guesses);
            if (PROF) { c1 = __rdtsc(); st.cy[3] += c1 - c0; c0 = c1; }
            for (int ri = 0; ri < nr; ri++) {
                st.blk++; Q[IDX(27)] = roots[ri].u; Q[IDX(8)] = roots[ri].q8; Q[IDX(9)] = roots[ri].q9; Q[IDX(24)] = roots[ri].q24;
                if (DUMP) sb_printf(sb, "B %ld %08x %08x\n", it, Q[IDX(17)], roots[ri].u);
                int nsl = triple_basis(Q, AS[it], sol, 64);
                for (int si = 0; si < nsl; si++) {
                    Q[IDX(10)] = sol[si]; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q); st.tri++;
                    if (DUMP) sb_printf(sb, "T %ld %08x %08x %08x\n", it, Q[IDX(17)], roots[ri].u, sol[si]);
                    if (st.chk < 5) { int fd = gegenprobe(Q); if (fd != 18) st.bad += 1000000; st.chk++; }
                    if (f_C18(Q) == 0) { st.hit++; print_hit(Q, "vergleich"); } } }
            if (PROF) { c1 = __rdtsc(); st.cy[4] += c1 - c0; c0 = c1; }
        } }
      #pragma omp critical(sum)
      stat_add(&tot, &st);
      free(q17s); }
    double dt = omp_get_wtime() - t0;
    for (int i = 0; i < nth; i++) if (bufs[i].n) fwrite(bufs[i].p, 1, bufs[i].n, stdout);
    printf("# erreichbar %ld (%.4f)\n", tot.reach, (double)tot.reach / nout);
    printf("# aussen %ld, Q17 %ld (%.3f/aussen), angenommen %ld, Blockwurzeln %ld, Dreier %ld, C18-Treffer %ld, DP-Stichprobenfehler %ld; Rateversuche %ld; Zeit %.2fs = %.1f ns/aussen (Threads %d, Block %s, EXAKT %d)\n",
           nout, tot.q17, (double)tot.q17 / nout, tot.acc, tot.blk, tot.tri, tot.hit, tot.bad, tot.guesses, dt, 1e9 * dt / nout, nth, BB ? "basis" : "simd", EXAKT);
    if (PROF) { double sm = 0; for (int i = 0; i < 5; i++) sm += (double)tot.cy[i]; printf("# PROFIL Zyklen-Anteile: reach %.1f%%, dp17 %.1f%%, Kette %.1f%%, Block %.1f%%, Dreier+C18 %.1f%% (Summe %.3g Zyklen)\n", 100 * tot.cy[0] / sm, 100 * tot.cy[1] / sm, 100 * tot.cy[2] / sm, 100 * tot.cy[3] / sm, 100 * tot.cy[4] / sm, sm); }
    double per_sol = 4294967296.0 / (tot.tri ? tot.tri : 1) * dt * nth;
    printf("# hochgerechnet: %.3g Kern-s je Loesung = %.1f Kern-h (2^32/Dreier x Zeit x Threads)\n", per_sol, per_sol / 3600);
    return 0; }


/* ======================================================================================================================
   Modus lauf (Produktion) und Hilfen
   ====================================================================================================================== */
/* --- C19-Struktur: KK(Q18) = f_C19(Q15 = Q17 = 0) + 2 = KQ0 - rotl(Q18, 12); wird beim Start numerisch geprueft --- */
static uint32_t kq0_of(uint32_t Q0) { uint32_t Q[80]; q_init(Q); Q[IDX(0)] = Q0; Q[IDX(15)] = Q[IDX(17)] = Q[IDX(18)] = 0; return f_C19(Q) + 2u; }
/* --- Kette ab Blatt: Q6 = Q5 + rotl(C6 + rotl(Q17 - Q15, 23), 17), Q7 = Q6 + rotl(C7 + F(Q6,Q5,Q4), 22);
       C6, C7 werden je Blatt aus den erzeugten Funktionen gewonnen und die Form beim Start gegen f_Q6/f_Q7 geprueft --- */
typedef struct { uint32_t Q2, Q3, Q4, Q5, Q15, C6, C7; } blatt_t;
static inline uint32_t q6_of(const blatt_t *B, uint32_t q17) { return B->Q5 + rl32(B->C6 + rl32(q17 - B->Q15, 23), 17); }
static inline uint32_t q7_of(const blatt_t *B, uint32_t q6) { return q6 + rl32(B->C7 + FF(q6, B->Q5, B->Q4), 22); }
static void blatt_init(uint32_t *Q, blatt_t *B) {
    /* Q[] traegt Q0, Q17 (Basis), Q18; setzt Q15, Q16, Q1..Q5 */
    Q[IDX(15)] = f_Q15(Q); Q[IDX(16)] = Q[IDX(15)];
    Q[IDX(1)] = f_Q1(Q); Q[IDX(2)] = f_Q2(Q); Q[IDX(3)] = f_Q3(Q); Q[IDX(4)] = f_Q4(Q); Q[IDX(5)] = f_Q5(Q);
    B->Q2 = Q[IDX(2)]; B->Q3 = Q[IDX(3)]; B->Q4 = Q[IDX(4)]; B->Q5 = Q[IDX(5)]; B->Q15 = Q[IDX(15)];
    uint32_t s17 = Q[IDX(17)]; Q[IDX(17)] = B->Q15; uint32_t q6z = f_Q6(Q); Q[IDX(17)] = s17;   /* rotl(0,23) = 0 */
    B->C6 = rr(q6z - B->Q5, 17);
    uint32_t s6 = Q[IDX(6)]; Q[IDX(6)] = 0; uint32_t q7z = f_Q7(Q); Q[IDX(6)] = s6;               /* Q6 = 0: F(0,Q5,Q4) = Q4 */
    B->C7 = rr(q7z, 22) - B->Q4;
}
/* Pruefung der Blattform gegen die erzeugten Funktionen (Zufallsstichprobe) */
static long blatt_selbsttest(long n, uint64_t t) {
    long bad = 0; uint32_t Q[80]; q_init(Q);
    for (long i = 0; i < n; i++) {
        Q[IDX(0)] = (uint32_t)(t = mix64(t)); Q[IDX(17)] = (uint32_t)(t = mix64(t)); Q[IDX(18)] = (uint32_t)(t = mix64(t));
        blatt_t B; blatt_init(Q, &B);
        uint32_t q17 = Q[IDX(17)] ^ ((uint32_t)(t = mix64(t)) & Q[IDX(18)]);   /* Variante: nur Bits unter Q18 aendern (o bleibt gleich) */
        Q[IDX(17)] = q17; uint32_t g6 = f_Q6(Q); Q[IDX(6)] = g6; uint32_t g7 = f_Q7(Q);
        uint32_t h6 = q6_of(&B, q17), h7 = q7_of(&B, h6);
        uint32_t s15 = f_Q15(Q), s5 = f_Q5(Q);   /* o unveraendert -> Q15, Q5 gleich */
        if (g6 != h6 || g7 != h7 || s15 != B.Q15 || s5 != B.Q5) bad++;
        /* C19-Struktur */
        uint32_t Qc[80]; memcpy(Qc, Q, sizeof Qc); Qc[IDX(15)] = 0; Qc[IDX(17)] = 0; uint32_t kk = f_C19(Qc) + 2u;
        if (kk != kq0_of(Q[IDX(0)]) - rl32(Q[IDX(18)], 12)) bad++;
        /* Dreier-Konstanten (b3_of) gegen die erzeugten Funktionen */
        for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(t = mix64(t));
        Q[IDX(24)] = (uint32_t)(t = mix64(t)); Q[IDX(15)] = (uint32_t)(t = mix64(t));
        Q[IDX(10)] = Q[IDX(9)]; uint32_t a1 = rr(f_Q21(Q) + 1u, 9);
        if (a1 != 0x0244b8a1u - Q[IDX(6)] + Q[IDX(17)] - FF(Q[IDX(9)], Q[IDX(8)], Q[IDX(7)])) bad++;
        Q[IDX(21)] = (uint32_t)(t = mix64(t)); Q[IDX(10)] = Q[IDX(21)] + Q[IDX(24)] + rl32(Q[IDX(24)], 23); if (rr(f_Q14(Q) + 1u, 17) != 0xe3423bb6u) bad++;
        uint32_t s18 = Q[IDX(18)]; Q[IDX(18)] = 0; Q[IDX(21)] = 0; Q[IDX(14)] = Q[IDX(15)]; if (f_C22(Q) != 0x7112219eu) bad++; Q[IDX(18)] = s18;
    }
    return bad; }

/* --- Dreier neu: analytische Linearisierung C22(x) = lam3 x + b3 + nu3 mod M (x = Q10), wurzelbedingte Rauschtabelle --- */
#define K3MAX 128
static uint32_t W3[K3MAX]; static int K3N = 0;
static uint64_t b3_of(const uint32_t *Q) {
    /* A1 = K21 - Q6 + Q17 - F(Q9,Q8,Q7); c21 = 2^9 A1 - 2^24 Q9 - 1; A2 = K14;
       b3 = K22 - Q18 - 2^10 Q15 + 2^27 A2 - (2^27 + 2^18) Q24 - 2^10 - (1 + 2^18 + 2^27) c21   (mod M) */
    uint64_t A1 = mdn((int64_t)0x0244b8a1u - (int64_t)Q[IDX(6)] + (int64_t)Q[IDX(17)] - (int64_t)FF(Q[IDX(9)], Q[IDX(8)], Q[IDX(7)]));
    uint64_t c21 = mdn((int64_t)mul(pwr(9), A1) - (int64_t)mul(pwr(24), fo(Q[IDX(9)])) - 1);
    uint64_t t = mdn((int64_t)0x7112219eu - (int64_t)Q[IDX(18)] - (int64_t)mul(pwr(10), fo(Q[IDX(15)])) + (int64_t)mul(pwr(27), 0xe3423bb6u)
                     - (int64_t)mul(mdn((int64_t)pwr(27) + (int64_t)pwr(18)), fo(Q[IDX(24)])) - (int64_t)pwr(10));
    return mdn((int64_t)t - (int64_t)mul(mdn((int64_t)1 + (int64_t)pwr(18) + (int64_t)pwr(27)), c21)); }
static void build_w3(int K3, int wurzel) {
    static uint64_t nv[1 << 16]; static long nc[1 << 16]; int n = 0; uint64_t t = 777; uint32_t Q[80]; q_init(Q);
    for (int i = 0; i < 4000; i++) {
        for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(t = mix64(t));
        Q[IDX(15)] = (uint32_t)(t = mix64(t)); Q[IDX(17)] = (uint32_t)(t = mix64(t)); Q[IDX(18)] = (uint32_t)(t = mix64(t)); Q[IDX(24)] = (uint32_t)(t = mix64(t));
        for (int j = 0; j < 100; j++) { uint32_t x = (uint32_t)(t = mix64(t)); Q[IDX(10)] = x; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q);
            uint32_t c = f_C22(Q); uint32_t s18 = Q[IDX(18)]; uint64_t ph;
            if (wurzel) { Q[IDX(18)] = s18 + c; ph = 0; } else ph = fo(c);   /* wurzelbedingt: Q18 so verschoben, dass C22(x) = 0 */
            uint64_t nu = mdn((int64_t)ph - (int64_t)mul(lam3, x) - (int64_t)b3_of(Q)); Q[IDX(18)] = s18;
            int k; for (k = 0; k < n; k++) if (nv[k] == nu) { nc[k]++; break; } if (k == n && n < (1 << 16)) { nv[n] = nu; nc[n] = 1; n++; } } }
    long tot = 400000, cov = 0;
    for (int w = 0; w < K3; w++) { int bi = 0; for (int k = 1; k < n; k++) if (nc[k] > nc[bi]) bi = k; W3[w] = (uint32_t)nv[bi]; cov += nc[bi]; nc[bi] = -1; }
    K3N = K3; fprintf(stderr, "# Dreier-Rauschtabelle (%s): %d Werte, oberste %d decken %.1f%% ab\n", wurzel ? "wurzelbedingt" : "zufaellig", n, K3, 100.0 * cov / tot); }
/* Klassenbedingte Dreier-Tabellen: Klasse aus den Oberbits (DKLB je Groesse) von Q9, A1, Q24, Q18, Q15 (Operanden mit
   Uebertraegen in C21/C25/C22); Stichproben wurzelbedingt (Q18' = Q18 + C22(x)), nach Klasse am Wurzelpunkt einsortiert. */
static int DKLB = 0; static uint32_t *W3K = NULL; static int W3K_K = 0;
static inline uint32_t a1_of(const uint32_t *Q) { return 0x0244b8a1u - Q[IDX(6)] + Q[IDX(17)] - FF(Q[IDX(9)], Q[IDX(8)], Q[IDX(7)]); }
static inline int dklasse(const uint32_t *Q) { if (!DKLB) return 0; int sh = 32 - DKLB;
    return (int)((Q[IDX(9)] >> sh) | ((a1_of(Q) >> sh) << DKLB) | ((Q[IDX(24)] >> sh) << (2 * DKLB)) | ((Q[IDX(18)] >> sh) << (3 * DKLB)) | ((Q[IDX(15)] >> sh) << (4 * DKLB))); }
static void build_w3k(int K3, long nper, uint64_t seed) {
    int ncl = 1 << (5 * DKLB); W3K_K = K3; W3K = calloc((size_t)ncl * K3, 4);
    int HS = 1 << 12; uint64_t *hv = malloc(8 * (size_t)ncl * HS); int *hc = calloc((size_t)ncl * HS, sizeof(int)); long *cnt = calloc(ncl, sizeof(long));
    /* einfaedig (deterministisch) */
    { uint32_t Q[80]; q_init(Q); uint64_t t = mix64(seed ^ 0x3E3E0000ull); long done = 0;
      while (!done) {
        for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(t = mix64(t));
        Q[IDX(15)] = (uint32_t)(t = mix64(t)); Q[IDX(17)] = (uint32_t)(t = mix64(t)); Q[IDX(18)] = (uint32_t)(t = mix64(t)); Q[IDX(24)] = (uint32_t)(t = mix64(t));
        for (int j = 0; j < 16; j++) { uint32_t x = (uint32_t)(t = mix64(t)); Q[IDX(10)] = x; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q);
            uint32_t c = f_C22(Q); uint32_t s18 = Q[IDX(18)]; Q[IDX(18)] = s18 + c; int cl = dklasse(Q);
            uint64_t nu = mdn(0 - (int64_t)mul(lam3, x) - (int64_t)b3_of(Q)); Q[IDX(18)] = s18;
            if (cnt[cl] >= nper) continue;
            { uint64_t *v = hv + (size_t)cl * HS; int *h = hc + (size_t)cl * HS; uint32_t hh = (uint32_t)(mix64(nu) & (uint64_t)(HS - 1));
              while (h[hh] && v[hh] != nu) hh = (hh + 1) & (HS - 1); v[hh] = nu; h[hh]++; cnt[cl]++; } }
        done = 1; for (int cl = 0; cl < ncl; cl++) if (cnt[cl] < nper) { done = 0; break; } } }
    for (int cl = 0; cl < ncl; cl++) { int *h = hc + (size_t)cl * HS; uint64_t *v = hv + (size_t)cl * HS;
        for (int w = 0; w < K3; w++) { int bi = 0; for (int k = 1; k < HS; k++) if (h[k] > h[bi]) bi = k; W3K[(size_t)cl * K3 + w] = (uint32_t)v[bi]; h[bi] = -1; } }
    free(hv); free(hc); free(cnt); }
/* Dreier in Kurzform (Konstanten aus den erzeugten Funktionen, beim Start geprueft):
   Q21 = rotl(A1 + rotl(x - Q9, 15), 9) - 1, Q14 = rotl(C14 + x - Q21, 17) - 1 (C14 = K14 - Q24 - rotl(Q24,23)),
   C22 = K22 - Q18 - Q21 - rotl(Q15 - Q14, 10) - rotl(Q21, 18) */
typedef struct { uint32_t A1, Q9, C14, K22q, Q15; } tri_t;
static inline void tri_init(tri_t *T, const uint32_t *Q) { T->A1 = a1_of(Q); T->Q9 = Q[IDX(9)]; T->C14 = 0xe3423bb6u - Q[IDX(24)] - rl32(Q[IDX(24)], 23); T->K22q = 0x7112219eu - Q[IDX(18)]; T->Q15 = Q[IDX(15)]; }
static inline uint32_t tri_c22(const tri_t *T, uint32_t x) { uint32_t q21 = rl32(T->A1 + rl32(x - T->Q9, 15), 9) - 1u; uint32_t q14 = rl32(T->C14 + x - q21, 17) - 1u; return T->K22q - q21 - rl32(T->Q15 - q14, 10) - rl32(q21, 18); }
static long tri_selbsttest(long n, uint64_t t) { long bad = 0; uint32_t Q[80]; q_init(Q);
    for (long i = 0; i < n; i++) { for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(t = mix64(t));
        Q[IDX(15)] = (uint32_t)(t = mix64(t)); Q[IDX(17)] = (uint32_t)(t = mix64(t)); Q[IDX(18)] = (uint32_t)(t = mix64(t)); Q[IDX(24)] = (uint32_t)(t = mix64(t));
        uint32_t x = (uint32_t)(t = mix64(t)); Q[IDX(10)] = x; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q); tri_t T; tri_init(&T, Q); if (tri_c22(&T, x) != f_C22(Q)) bad++; }
    return bad; }
#define ROTLV(x, k) _mm_or_si128(_mm_slli_epi32((x), (k)), _mm_srli_epi32((x), 32 - (k)))
static int TRI_SIMD = 1;
static int triple_simd(uint32_t *Q, uint32_t *sol, int maxs, long *ncand) {
    uint64_t b3 = b3_of(Q); int ns = 0; const uint64_t Ng = NN / 5;
    const uint32_t *Wt = W3; int Kt = K3N; if (DKLB) { Wt = W3K + (size_t)dklasse(Q) * W3K_K; Kt = W3K_K; }
    uint32_t cand[5 * K3MAX + 4] __attribute__((aligned(16))); int nc = 0;
    for (int w = 0; w < Kt; w++) { uint64_t c = mdn(-(int64_t)b3 - (int64_t)Wt[w]); if (c % 5) continue;
        uint64_t x0 = ((c / 5) % Ng) * lam3r % Ng; for (uint64_t kk = 0; kk < 5; kk++) cand[nc++] = (uint32_t)(x0 + kk * Ng); }
    *ncand += nc;
    tri_t T; tri_init(&T, Q);
    const __m128i A1v = _mm_set1_epi32((int)T.A1), Q9v = _mm_set1_epi32((int)T.Q9), C14v = _mm_set1_epi32((int)T.C14), K22v = _mm_set1_epi32((int)T.K22q), Q15v = _mm_set1_epi32((int)T.Q15), one = _mm_set1_epi32(1), zero = _mm_setzero_si128();
    int nv = (nc + 3) & ~3; for (int k = nc; k < nv; k++) cand[k] = cand[0];   /* Auffuellen (Duplikate werden unten entfernt) */
    for (int k = 0; k < nv; k += 4) {
        __m128i x = _mm_load_si128((const __m128i *)(cand + k));
        __m128i q21 = _mm_sub_epi32(ROTLV(_mm_add_epi32(A1v, ROTLV(_mm_sub_epi32(x, Q9v), 15)), 9), one);
        __m128i q14 = _mm_sub_epi32(ROTLV(_mm_sub_epi32(_mm_add_epi32(C14v, x), q21), 17), one);
        __m128i c22 = _mm_sub_epi32(_mm_sub_epi32(_mm_sub_epi32(K22v, q21), ROTLV(_mm_sub_epi32(Q15v, q14), 10)), ROTLV(q21, 18));
        int m = _mm_movemask_ps(_mm_castsi128_ps(_mm_cmpeq_epi32(c22, zero)));
        if (__builtin_expect(m != 0, 0)) for (int l = 0; l < 4; l++) if (m >> l & 1) { uint32_t xs = cand[k + l]; if (k + l >= nc) continue;
            int dup = 0; for (int q = 0; q < ns; q++) if (sol[q] == xs) dup = 1; if (!dup && ns < maxs) sol[ns++] = xs; } }
    return ns; }
/* Loesungen x = Q10 von C22 = 0 (C21 -> Q21, C25 -> Q14 eingesetzt); Q[] traegt alle uebrigen Register */
static int triple_neu(uint32_t *Q, uint32_t *sol, int maxs, long *ncand) {
    uint64_t b3 = b3_of(Q); int ns = 0; const uint64_t Ng = NN / 5;
    const uint32_t *Wt = W3; int Kt = K3N; if (DKLB) { Wt = W3K + (size_t)dklasse(Q) * W3K_K; Kt = W3K_K; }
    for (int w = 0; w < Kt; w++) {
        uint64_t c = mdn(-(int64_t)b3 - (int64_t)Wt[w]); if (c % 5) continue;
        uint64_t x0 = ((c / 5) % Ng) * lam3r % Ng;
        for (uint64_t kk = 0; kk < 5; kk++) { uint32_t x = (uint32_t)(x0 + kk * Ng); (*ncand)++;
            Q[IDX(10)] = x; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q); if (f_C22(Q) != 0) continue;
            int dup = 0; for (int k = 0; k < ns; k++) if (sol[k] == x) dup = 1; if (!dup && ns < maxs) sol[ns++] = x; } }
    return ns; }

/* --- Tiefensuche ueber (Q18, Q17) fuer feste Q0 und Q18-Oberbits 20..31 --- */
typedef struct {
    uint32_t Q0, top, KQ0; int W0, KR, TRI;   /* TRI: 0 = Basis-Dreier (Stichprobe), 1 = neu */
    uint32_t *Q; stat_t *st; long leaves, variants; uint64_t fp_sum, fp_xor;   /* fp_*: Fingerabdruck fuer dfstest */
    int nurzaehlen; int simdfilter; uint64_t unit;
    int oben;                      /* 1: Rueckwaertstabelle fuer Stellen 20..31 benutzen */
    uint16_t *alive[33];           /* alive[j][x]: Maske der Zustaende (c1 + 2*c2 + 6*bb), von denen aus Stellen j..31 vollendbar sind; x = Q18-Bits (j-12)..19 */
    long nodes;
} ctx_t;
/* Zustand s = c1 + 2*c2 + 6*bb (12 Zustaende); Uebergang an Stelle j fuer (q18, v) */
static inline int trans(int s, int q, int v, int k1j, int kq, int rj, int *ns, int *frei) {
    int c1 = s % 2, c2 = (s / 2) % 3, bb = s / 6;
    int kkj = kq ^ rj ^ bb; int nbb = ((!kq) & (rj | bb)) | (rj & bb);
    int o = v | q; int no = !o; int q15 = no ^ k1j ^ c1; int nc1 = (no & k1j) | (no & c1) | (k1j & c1);
    int m = q15 ? q : v; int sum = kkj + (!q15) + (!m) + c2; if (sum & 1) return 0;
    *ns = nc1 + 2 * (sum >> 1) + 6 * nbb; *frei = q && q15; return 1; }
/* Index an Tiefe j (Stelle j wird als naechste bearbeitet; Q18-Bits 0..j-1 bekannt): die bekannten Q18-Bits, die ueber
   rotl(Q18,12) noch kuenftige kk-Bits bestimmen: j <= 12: Bits 0..j-1; 12 <= j <= 20: Bits j-12..j-1; j >= 20: Bits j-12..19 */
static inline int ax_nb(int j) { int a = j < 12 ? j : 12; int b = 32 - j; return a < b ? a : b; }
static inline int ax_sh(int j) { return j > 12 ? j - 12 : 0; }
static inline uint32_t ax_idx(int j, uint32_t q18) { return (q18 >> ax_sh(j)) & ((1u << ax_nb(j)) - 1); }
/* AT[ctx][q][nxt]: Maske der Zustaende an Stelle j, von denen ein gueltiger Uebergang (q, v) in einen Zustand aus nxt fuehrt;
   ctx = k1j + 2*kq + 4*rj (einmalig vorberechnet) */
static uint16_t AT[8][2][4096];
static void at_bauen(void) {
    for (int ctx = 0; ctx < 8; ctx++) for (int q = 0; q < 2; q++) {
        uint16_t tr[12]; for (int st = 0; st < 12; st++) { tr[st] = 0; for (int v = 0; v < 2; v++) { int ns, fr; if (trans(st, q, v, ctx & 1, (ctx >> 1) & 1, (ctx >> 2) & 1, &ns, &fr)) tr[st] |= (uint16_t)(1 << ns); } }
        for (int nxt = 0; nxt < 4096; nxt++) { uint16_t m = 0; for (int st = 0; st < 12; st++) if (tr[st] & nxt) m |= (uint16_t)(1 << st); AT[ctx][q][nxt] = m; } } }
static void alive_bauen(ctx_t *C) {
    if (!C->alive[0]) { size_t tot = 0; for (int j = 0; j <= 32; j++) tot += (size_t)1 << ax_nb(j);   /* kompakt: ~43k Eintraege */
        uint16_t *buf = aligned_alloc(64, ((tot * sizeof(uint16_t)) + 63) & ~(size_t)63); size_t off = 0;
        for (int j = 0; j <= 32; j++) { C->alive[j] = buf + off; off += (size_t)1 << ax_nb(j); } }
    C->alive[32][0] = 0xFFF;
    for (int j = 31; j >= (C->oben == 2 ? 0 : 20); j--) {
        int k1j = (k1g >> j) & 1, kq = (C->KQ0 >> j) & 1; int nx = 1 << ax_nb(j); int qlo = 0, qhi = 1; if (j >= 20) qlo = qhi = (C->top >> j) & 1;
        const uint16_t *nx1 = C->alive[j + 1]; uint16_t *cur = C->alive[j];
        if (j < 12) { int rj = (C->top >> (j + 20)) & 1; const uint16_t *a0 = AT[k1j + 2 * kq + 4 * rj][0], *a1 = AT[k1j + 2 * kq + 4 * rj][1];
            for (int x = 0; x < nx; x++) cur[x] = a0[nx1[x]] | a1[nx1[x | (1 << j)]]; }
        else if (j < 20) { for (int x = 0; x < nx; x++) { int rj = x & 1; const uint16_t *a0 = AT[k1j + 2 * kq + 4 * rj][0], *a1 = AT[k1j + 2 * kq + 4 * rj][1];
                cur[x] = a0[nx1[x >> 1]] | a1[nx1[(x >> 1) | (1 << 11)]]; } }
        else { for (int x = 0; x < nx; x++) { int rj = x & 1; cur[x] = AT[k1j + 2 * kq + 4 * rj][qlo][nx1[x >> 1]]; } }
        (void)qhi; } }
static void blatt(ctx_t *C, uint32_t q18, uint32_t q17, uint32_t f17);
static void dfs(ctx_t *C, int j, int c1, int c2, int bb, uint32_t q18, uint32_t q17, uint32_t f17) {
    C->nodes++;
    if (j == 32) { blatt(C, q18, q17, f17); return; }
    if (C->oben && (j >= 20 || C->oben == 2)) { int st = c1 + 2 * c2 + 6 * bb; if (!(C->alive[j][ax_idx(j, q18)] >> st & 1)) return; }
    int k1j = (k1g >> j) & 1, kq = (C->KQ0 >> j) & 1;
    int rj = j < 12 ? (C->top >> (j + 20)) & 1 : (q18 >> (j - 12)) & 1;     /* Bit j von rotl(Q18,12) = Q18-Bit (j+20) mod 32 */
    int kkj = kq ^ rj ^ bb; int nbb = ((!kq) & (rj | bb)) | (rj & bb);         /* KK = KQ0 - rotl(Q18,12), Borgen bb */
    int qlo = 0, qhi = 1; if (j >= 20) qlo = qhi = (C->top >> j) & 1;
    for (int q = qlo; q <= qhi; q++) for (int v = 0; v < 2; v++) {
        int o = v | q; int no = !o; int q15 = no ^ k1j ^ c1; int nc1 = (no & k1j) | (no & c1) | (k1j & c1);
        int m = q15 ? q : v; int sum = kkj + (!q15) + (!m) + c2; if (sum & 1) continue;
        if (q && q15) { if (v) continue; dfs(C, j + 1, nc1, sum >> 1, nbb, q18 | (1u << j), q17, f17 | (1u << j)); }   /* Q17-Bit frei */
        else dfs(C, j + 1, nc1, sum >> 1, nbb, q18 | ((uint32_t)q << j), q17 | ((uint32_t)v << j), f17);
    } }
/* Verarbeitung eines Q17 mit Q6, Q7 (Filter bestanden) */
static void fall(ctx_t *C, uint32_t q17, uint32_t Q6, uint32_t Q7) {
    uint32_t *Q = C->Q; stat_t *st = C->st; unsigned long long c0 = PROF_ON ? __rdtsc() : 0, c1;
    st->acc++; Q[IDX(17)] = q17; Q[IDX(6)] = Q6; Q[IDX(7)] = Q7;
    const tab_t *T = &TAB0; if (KLB) { uint32_t k27 = 2u - KT[27] + Q[IDX(4)] + FF(Q7, Q6, Q[IDX(5)]) + KT[8]; T = &TABK[klasse(k27, Q7, Q[IDX(5)])]; }
    wurzel_t roots[64]; int nr = BLOCK_BASIS ? block_basis_t(Q[IDX(4)], Q[IDX(5)], Q6, Q7, C->KR, roots, 64, &st->guesses, T) : (ACHT ? block_simd8_t(Q[IDX(4)], Q[IDX(5)], Q6, Q7, C->KR, roots, 64, &st->guesses, T) : block_simd_t(Q[IDX(4)], Q[IDX(5)], Q6, Q7, C->KR, roots, 64, &st->guesses, T));
    if (PROF_ON) { c1 = __rdtsc(); st->cy[3] += c1 - c0; c0 = c1; }
    for (int ri = 0; ri < nr; ri++) {
        st->blk++; Q[IDX(27)] = roots[ri].u; Q[IDX(8)] = roots[ri].q8; Q[IDX(9)] = roots[ri].q9; Q[IDX(24)] = roots[ri].q24;
        uint32_t sol[64]; int ns = C->TRI ? (TRI_SIMD ? triple_simd(Q, sol, 64, &st->tcand) : triple_neu(Q, sol, 64, &st->tcand)) : triple_basis(Q, mix64(C->unit ^ q17), sol, 64);
        for (int si = 0; si < ns; si++) {
            Q[IDX(10)] = sol[si]; Q[IDX(21)] = f_Q21(Q); Q[IDX(14)] = f_Q14(Q); st->tri++;
            st->fp ^= mix64(mix64(((uint64_t)Q[IDX(17)] << 32) | Q[IDX(18)]) ^ (((uint64_t)Q[IDX(27)] << 32) | Q[IDX(10)]));   /* Fingerabdruck aller C18-Versuche */
            if (st->chk < 3) { int fd = gegenprobe(Q); if (fd != 18) st->bad++;
                if (st->chk == 0 && omp_get_thread_num() == 0) {   /* PROBE: Nachricht + md5_q-Zustand (A,B,C,D LE) zur Formatpruefung gegen die Referenz */
                    uint32_t M[16], Qm[80]; msg_from_q(Q, M); md5_q(M, 33, Qm);
                    #pragma omp critical(ausgabe)
                    { printf("PROBE block="); for (int gi = 0; gi < 16; gi++) for (int bb = 0; bb < 4; bb++) printf("%02x", (M[gi] >> (8 * bb)) & 0xff);
                      uint32_t z[4] = {Qm[IDX(29)], Qm[IDX(32)], Qm[IDX(31)], Qm[IDX(30)]}; printf(" md5_q_zustand_le="); for (int k = 0; k < 4; k++) for (int bb = 0; bb < 4; bb++) printf("%02x", (z[k] >> (8 * bb)) & 0xff);
                      printf(" md5_q-Abweichung=%d\n", fd); fflush(stdout); } }
                st->chk++; }
            uint32_t c18 = f_C18(Q);
            if (C18STAT) { for (int i = 0; i < 32; i++) st->bitc[i] += (c18 >> i) & 1; st->lowz[c18 ? __builtin_ctz(c18) : 32]++; st->highz[c18 ? __builtin_clz(c18) : 32]++; }
            if (__builtin_expect(c18 == 0, 0)) { st->hit++; print_hit(Q, "lauf"); if (STOPP_TREFFER) STOP = 1; } } }
    if (PROF_ON) { c1 = __rdtsc(); st->cy[4] += c1 - c0; }
}
static void blatt_stat(ctx_t *C, uint32_t q18, uint32_t q17, uint32_t f17);
static void blatt(ctx_t *C, uint32_t q18, uint32_t q17, uint32_t f17) {
    C->leaves++; long nvar = 1l << __builtin_popcount(f17); C->variants += nvar;
    if (C->nurzaehlen == 2) { blatt_stat(C, q18, q17, f17); return; }
    if (C->nurzaehlen) {   /* dfstest: Fingerabdruck aller Paare */
        uint32_t sub = 0; do { uint64_t h = mix64(((uint64_t)(q17 | sub) << 32) | q18); C->fp_sum += h; C->fp_xor ^= h; sub = (sub - f17) & f17; } while (sub);
        return; }
    unsigned long long c0 = PROF_ON ? __rdtsc() : 0;
    uint32_t *Q = C->Q; Q[IDX(0)] = C->Q0; Q[IDX(18)] = q18; Q[IDX(17)] = q17;
    blatt_t B; blatt_init(Q, &B); C->st->q17 += nvar;
    int W0 = C->W0; int nf = __builtin_popcount(f17);
    if (!C->simdfilter || nf < 2) {
        uint32_t sub = 0; do { uint32_t q = q17 | sub; uint32_t Q6 = q6_of(&B, q), Q7 = q7_of(&B, Q6);
            if (__builtin_popcount(Q6 ^ Q7) <= W0) { if (PROF_ON) C->st->cy[2] += __rdtsc() - c0; fall(C, q, Q6, Q7); if (PROF_ON) c0 = __rdtsc(); }
            sub = (sub - f17) & f17; } while (sub);
    } else {
        int f0 = __builtin_ctz(f17); uint32_t fr = f17 & (f17 - 1); int f1 = __builtin_ctz(fr); uint32_t fh = fr & (fr - 1);
        const __m128i lane = _mm_set_epi32((int)((1u << f0) | (1u << f1)), (int)(1u << f1), (int)(1u << f0), 0);
        const __m128i Q15v = _mm_set1_epi32((int)B.Q15), C6v = _mm_set1_epi32((int)B.C6), Q5v = _mm_set1_epi32((int)B.Q5), Q4v = _mm_set1_epi32((int)B.Q4);
        const __m128i M45 = _mm_set1_epi32((int)(B.Q5 ^ B.Q4)), C7v = _mm_set1_epi32((int)B.C7);
        const __m128i lut = _mm_setr_epi8(0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4), m0f = _mm_set1_epi8(0x0f), one8 = _mm_set1_epi8(1), one16 = _mm_set1_epi16(1);
        const __m128i Wv = _mm_set1_epi32(W0);
        uint32_t sub = 0;
        do {
            __m128i q = _mm_or_si128(_mm_set1_epi32((int)(q17 | sub)), lane);
            __m128i x = _mm_sub_epi32(q, Q15v); x = _mm_or_si128(_mm_slli_epi32(x, 23), _mm_srli_epi32(x, 9)); x = _mm_add_epi32(x, C6v);
            x = _mm_or_si128(_mm_slli_epi32(x, 17), _mm_srli_epi32(x, 15)); __m128i q6 = _mm_add_epi32(x, Q5v);
            __m128i y = _mm_add_epi32(_mm_xor_si128(Q4v, _mm_and_si128(q6, M45)), C7v); y = _mm_or_si128(_mm_slli_epi32(y, 22), _mm_srli_epi32(y, 10));
            __m128i q7 = _mm_add_epi32(q6, y); __m128i d = _mm_xor_si128(q6, q7);
            __m128i pc = _mm_add_epi8(_mm_shuffle_epi8(lut, _mm_and_si128(d, m0f)), _mm_shuffle_epi8(lut, _mm_and_si128(_mm_srli_epi16(d, 4), m0f)));
            pc = _mm_madd_epi16(_mm_maddubs_epi16(pc, one8), one16);
            int m = _mm_movemask_ps(_mm_castsi128_ps(_mm_cmpgt_epi32(pc, Wv))) ^ 0xF;   /* Spuren mit wt(D) <= W0 */
            if (__builtin_expect(m != 0, 0)) {
                uint32_t a6[4], a7[4], aq[4]; _mm_storeu_si128((__m128i *)a6, q6); _mm_storeu_si128((__m128i *)a7, q7); _mm_storeu_si128((__m128i *)aq, q);
                if (PROF_ON) C->st->cy[2] += __rdtsc() - c0;
                for (int l = 0; l < 4; l++) if (m >> l & 1) fall(C, aq[l], a6[l], a7[l]);
                if (PROF_ON) c0 = __rdtsc(); }
            sub = (sub - fh) & fh; } while (sub);
    }
    if (PROF_ON) C->st->cy[2] += __rdtsc() - c0;
}
static void einheit(ctx_t *C, uint64_t seed, uint64_t i) {
    uint64_t h = mix64(mix64(seed) ^ (0xA5A5A5A5ull + i)); C->Q0 = (uint32_t)h; C->top = (uint32_t)(h >> 32) & 0xFFF00000u; C->KQ0 = kq0_of(C->Q0); C->unit = h;
    unsigned long long c0 = PROF_ON ? __rdtsc() : 0;
    if (C->oben) alive_bauen(C);
    long l0 = C->leaves; dfs(C, 0, 0, 0, 0, 0, 0, 0);
    if (C->st) { C->st->leaves += C->leaves - l0; C->st->units++; C->st->reach += C->nodes; C->nodes = 0; if (PROF_ON) C->st->cy[0] += __rdtsc() - c0; }
}

/* ================= Modus dfstest: Tiefensuche gegen Brute Force (alle 2^20 Q18-Unterbits, reach17 + dp17) ================= */
static int mode_dfstest(int argc, char **argv) {
    uint64_t seed = strtoull(argv[2], 0, 10); int nunit = atoi(argv[3]);
    init_all(16); long bad = blatt_selbsttest(200000, seed ^ 99) + tri_selbsttest(1000000, seed ^ 98); printf("Blatt-/C19-Selbsttest (200000 Stichproben): Abweichungen %ld\n", bad);
    long ok = 0;
    for (int ui = 0; ui < nunit; ui++) {
        ctx_t C; memset(&C, 0, sizeof C); C.nurzaehlen = 1; C.oben = getenv("OBEN") ? atoi(getenv("OBEN")) : 2; einheit(&C, seed, (uint64_t)ui);
        uint64_t fs = 0, fx = 0; long npairs = 0;
        #pragma omp parallel for schedule(dynamic, 256) reduction(+:fs, npairs) reduction(^:fx)
        for (long lo = 0; lo < (1l << 20); lo++) {
            uint32_t Q[80]; q_init(Q); uint32_t q18 = C.top | (uint32_t)lo; Q[IDX(0)] = C.Q0; Q[IDX(18)] = q18; Q[IDX(15)] = 0; Q[IDX(17)] = 0;
            uint32_t KK = f_C19(Q) + 2u; if (!reach17(q18, k1g, KK)) continue;
            static __thread uint32_t *buf; static __thread long bcap; if (!buf) { bcap = 1 << 20; buf = malloc(4 * bcap); }
            int nq = dp17(q18, k1g, KK, buf, (int)bcap); if (nq > bcap) { bcap = nq; buf = realloc(buf, 4 * bcap); nq = dp17(q18, k1g, KK, buf, (int)bcap); }
            for (int k = 0; k < nq; k++) { uint64_t hh = mix64(((uint64_t)buf[k] << 32) | q18); fs += hh; fx ^= hh; npairs++;
                if (k < 4) { Q[IDX(17)] = buf[k]; Q[IDX(15)] = f_Q15(Q); if (f_C19(Q) != 0) fs += 12345; } } }
        int eq = (fs == C.fp_sum && fx == C.fp_xor && npairs == C.variants);
        printf("Einheit %d: Q0 %08x oben %08x | Tiefensuche: %ld Blaetter, %ld Paare, %ld Knoten | Brute Force: %ld Paare | Fingerabdruck %s\n", ui, C.Q0, C.top, C.leaves, C.variants, C.nodes, npairs, eq ? "GLEICH" : "VERSCHIEDEN");
        ok += eq; }
    printf("# dfstest: %ld von %d Einheiten gleich; Selbsttest-Abweichungen %ld\n", ok, nunit, bad);
    return (ok == nunit && bad == 0) ? 0 : 1; }

/* ================= Modus lauf ================= */
static int mode_lauf(int argc, char **argv) {
    if (argc < 9) { fprintf(stderr, "lauf SEED EINHEIT_START EINHEIT_ANZAHL W0 K K3 ZEITLIMIT_s [PROGRESS_s]\n"); return 2; }
    uint64_t seed = strtoull(argv[2], 0, 10); uint64_t u0 = strtoull(argv[3], 0, 10), un = strtoull(argv[4], 0, 10);
    int W0 = atoi(argv[5]), KR = atoi(argv[6]), K3 = atoi(argv[7]); double tlim = atof(argv[8]); double prog = argc > 9 ? atof(argv[9]) : 60;
    STOPP_TREFFER = getenv("STOPP_BEI_TREFFER") ? atoi(getenv("STOPP_BEI_TREFFER")) : 0; BLOCK_BASIS = getenv("BLOCK") && !strcmp(getenv("BLOCK"), "basis"); ACHT = getenv("ACHT") ? atoi(getenv("ACHT")) : 1; TRI_SIMD = getenv("DREIER_SIMD") ? atoi(getenv("DREIER_SIMD")) : 1; C18STAT = getenv("C18STAT") ? atoi(getenv("C18STAT")) : 0;
    PROF_ON = getenv("PROFIL") ? atoi(getenv("PROFIL")) : 0; int TRI = getenv("DREIER") && !strcmp(getenv("DREIER"), "basis") ? 0 : 1;
    int SIMDF = getenv("FILTER") && !strcmp(getenv("FILTER"), "skalar") ? 0 : 1; int OBEN = getenv("OBEN") ? atoi(getenv("OBEN")) : 2;
    RAUSCH_WURZEL = getenv("RAUSCH") && !strcmp(getenv("RAUSCH"), "basis") ? 0 : 1;
    init_all(KR); if (TRI) build_w3(K3, 1);
    KLB = getenv("KLASSEN") ? atoi(getenv("KLASSEN")) : 2; int KLN = getenv("KLASSEN_N") ? atoi(getenv("KLASSEN_N")) : 600;
    DKLB = getenv("DKLASSEN") ? atoi(getenv("DKLASSEN")) : 2; long DKN = getenv("DKLASSEN_N") ? atol(getenv("DKLASSEN_N")) : 60000;
    if (DKLB && TRI) { double tb = omp_get_wtime(); build_w3k(K3, DKN, 0xD3E1u); printf("# Dreier-Klassentabellen: %d Bit je Groesse (Q9, A1, Q24, Q18, Q15), %d Klassen, %ld Stichproben je Klasse, K3 %d, %.1fs\n", DKLB, 1 << (5 * DKLB), DKN, K3, omp_get_wtime() - tb); }
    if (KLB) { double tb = omp_get_wtime(); build_tabk(KR, KLN, 0x5EEDu); printf("# Klassentabellen: %d Bit je Groesse (k27, Q7, Q5), %d Klassen, %d Faelle x 200 je Klasse, %.1fs\n", KLB, 1 << (3 * KLB), KLN, omp_get_wtime() - tb); }
    long bad = blatt_selbsttest(20000, seed ^ 7) + tri_selbsttest(200000, seed ^ 11); if (bad) { printf("FEHLER: Blatt-/C19-Selbsttest %ld Abweichungen, Abbruch\n", bad); return 1; }
    printf("# lauf: Ziel %08x %08x %08x %08x (Q29..Q32), Seed %llu, Einheiten %llu..%llu, W0 %d, K %d, K3 %d (%s), Rauschtabelle %s (Klassenbits %d), Dreier-Klassenbits %d, Block %s, Filter %s, Zeitlimit %.0fs, Threads %d\n",
           T29, T30, T31, T32, (unsigned long long)seed, (unsigned long long)u0, (unsigned long long)(u0 + un - 1), W0, KR, K3, TRI ? "neu" : "basis", RAUSCH_WURZEL ? "wurzelbedingt" : "basis", KLB, DKLB, BLOCK_BASIS ? "basis" : (ACHT ? "simd8" : "simd4"), SIMDF ? "simd" : "skalar", tlim, omp_get_max_threads());
    fflush(stdout);
    stat_t tot; memset(&tot, 0, sizeof tot); int nth = omp_get_max_threads(); stat_t *tst = calloc(nth, sizeof(stat_t));
    double t0 = omp_get_wtime(), tlast = t0; long next_unit = 0; long max_done = -1;
    #pragma omp parallel
    { int tid = omp_get_thread_num(); stat_t *st = &tst[tid]; uint32_t Q[80]; q_init(Q);
      ctx_t C; memset(&C, 0, sizeof C); C.W0 = W0; C.KR = KR; C.TRI = TRI; C.Q = Q; C.st = st; C.simdfilter = SIMDF; C.oben = OBEN;
      for (;;) {
          long my; 
          #pragma omp atomic capture
          my = next_unit++;
          if (my >= (long)un || STOP) break;
          einheit(&C, seed, u0 + (uint64_t)my);
          #pragma omp critical(fortschritt)
          { if (my > max_done) max_done = my;
            double now = omp_get_wtime();
            if (now - t0 > tlim) STOP = 1;
            if (now - tlast >= prog || STOP) { tlast = now; stat_t s2; memset(&s2, 0, sizeof s2); for (int k = 0; k < nth; k++) stat_add(&s2, &tst[k]); double el = now - t0;
              double rate = s2.tri / el; printf("# Stand %.0fs: Einheiten %ld (hoechste begonnene %llu), Blaetter %ld, Q17 %ld, angenommen %ld, Blockwurzeln %ld, C18-Versuche %ld, Treffer %ld, Gegenprobe-Fehler %ld | %.0f C18-Versuche/s = %.0f je Kern/s -> Erwartung je Loesung %.1f min (%.2f Kern-h)\n",
                  el, s2.units, (unsigned long long)(u0 + next_unit - 1), s2.leaves, s2.q17, s2.acc, s2.blk, s2.tri, s2.hit, s2.bad, rate, rate / nth, 4294967296.0 / rate / 60, 4294967296.0 / (rate / nth) / 3600); fflush(stdout); } }
      } }
    double dt = omp_get_wtime() - t0; for (int k = 0; k < nth; k++) stat_add(&tot, &tst[k]);
    printf("# Ende: %.1fs, Einheiten %ld (Start %llu, naechste freie %llu), Knoten %ld, Blaetter %ld, Q17 %ld (%.1f je Blatt), angenommen %ld (%.2e je Q17), Rateversuche %ld, Blockwurzeln %ld (%.3f je Fall), Dreier-Kandidaten %ld, C18-Versuche %ld (%.3f je Wurzel), Treffer %ld, Gegenprobe-Fehler %ld, Fingerabdruck %016llx\n",
           dt, tot.units, (unsigned long long)u0, (unsigned long long)(u0 + next_unit), tot.reach, tot.leaves, tot.q17, (double)tot.q17 / (tot.leaves ? tot.leaves : 1), tot.acc, (double)tot.acc / (tot.q17 ? tot.q17 : 1), tot.guesses, tot.blk, (double)tot.blk / (tot.acc ? tot.acc : 1), tot.tcand, tot.tri, (double)tot.tri / (tot.blk ? tot.blk : 1), tot.hit, tot.bad, (unsigned long long)tot.fp);
    if (C18STAT && tot.tri) { printf("# C18-Rest: Bitanteile (Bit 0..31):"); for (int i = 0; i < 32; i++) printf(" %.4f", (double)tot.bitc[i] / tot.tri); printf("\n");
        printf("# C18-Rest: Anteil mit >= k Nullbits unten / oben (erwartet 2^-k):"); for (int k = 4; k <= 24; k += 4) { long lo = 0, hi = 0; for (int i = k; i <= 32; i++) { lo += tot.lowz[i]; hi += tot.highz[i]; }
            printf(" k=%d: %.3g/%.3g (%ld/%ld; erw. %.1f)", k, (double)lo / tot.tri, (double)hi / tot.tri, lo, hi, tot.tri / (double)(1l << k)); } printf("\n"); }
    double rate = tot.tri / dt;
    printf("# Rate: %.0f C18-Versuche/s gesamt, %.0f je Kern/s -> Erwartung je Loesung %.2f Kern-h = %.1f min auf %d Kernen\n", rate, rate / nth, 4294967296.0 / (rate / nth) / 3600, 4294967296.0 / rate / 60, nth);
    if (PROF_ON) { double tc = (double)tot.cy[0]; printf("# PROFIL Zyklen-Anteile: Tiefensuche+Blatt-Kette %.1f%%, Filter/Varianten %.1f%%, Block %.1f%%, Dreier+C18 %.1f%%\n",
        100 * (tc - tot.cy[2] - tot.cy[3] - tot.cy[4]) / tc, 100 * tot.cy[2] / tc, 100 * tot.cy[3] / tc, 100 * tot.cy[4] / tc); }
    return 0; }

/* ================= Modus blockbench: Zyklen je G fuer feste wt(D) und K (synthetische Faelle) ================= */
static int mode_blockbench(int argc, char **argv) {
    int wt = atoi(argv[2]), KR = atoi(argv[3]); long ninst = atol(argv[4]); int BB = argc > 5 && !strcmp(argv[5], "basis");
    init_all(KR); uint64_t t = 12345 + (uint64_t)wt * 1000 + KR; wurzel_t roots[64]; long ng = 0, nr = 0;
    unsigned long long cy = 0;
    for (long i = 0; i < ninst; i++) {
        uint32_t Q4 = (uint32_t)(t = mix64(t)), Q5 = (uint32_t)(t = mix64(t)), Q6 = (uint32_t)(t = mix64(t)), D = 0;
        while (__builtin_popcount(D) < wt) D |= 1u << ((t = mix64(t)) & 31);
        uint32_t Q7 = Q6 ^ D;
        unsigned long long c0 = __rdtsc();
        nr += BB ? block_basis(Q4, Q5, Q6, Q7, KR, roots, 64, &ng) : (getenv("ACHT") && atoi(getenv("ACHT")) ? block_simd8_t(Q4, Q5, Q6, Q7, KR, roots, 64, &ng, &TAB0) : block_simd(Q4, Q5, Q6, Q7, KR, roots, 64, &ng));
        cy += __rdtsc() - c0; }
    printf("blockbench wt %d K %d %s: %ld Faelle, Wurzeln %ld (%.3f/Fall), Zyklen je G %.1f, je Kandidat %.2f, je Fall %.0f\n", wt, KR, BB ? "basis" : "simd", ninst, nr, (double)nr / ninst,
           (double)cy / ng, (double)cy / ng / KR, (double)cy / ninst);
    return 0; }

/* ================= Modus rauschtest: Wahrheit (alle u) gegen Rateloeser mit Tabelle basis/wurzel ================= */
static int mode_rauschtest(int argc, char **argv) {
    int W0 = atoi(argv[2]); int ninst = atoi(argv[3]); uint64_t t = strtoull(argv[4], 0, 10);
    int Ks[] = {1, 2, 4, 8, 12, 16, 24, 32, 48, 64, 96, 128}; int nK = 12;
    init_all(128);
    static uint32_t W4alt[KMAX], W4neu[KMAX]; memcpy(W4alt, W4, sizeof W4); RAUSCH_WURZEL = 1; build_w4(128); memcpy(W4neu, W4, sizeof W4);
    long tot = 0, found[2][12]; memset(found, 0, sizeof found); long cand[2][12]; memset(cand, 0, sizeof cand);
    for (int in = 0; in < ninst; in++) {
        uint32_t Q4 = (uint32_t)(t = mix64(t)), Q5 = (uint32_t)(t = mix64(t)), Q6 = (uint32_t)(t = mix64(t)), Q7 = (uint32_t)(t = mix64(t));
        uint32_t D = Q7 ^ Q6; if (__builtin_popcount(D) > W0) { in--; continue; }
        uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8];
        uint32_t sols[64]; int ns = 0;
        #pragma omp parallel for schedule(static)
        for (long uu = 0; uu < (1l << 32); uu++) { uint32_t u = (uint32_t)uu, a, b, c; uint32_t r = chain4(Q5, Q7, k27, u, &a, &b, &c);
            if ((uint32_t)(r + FF(a, Q7, Q6)) == 0) {
                #pragma omp critical(sols)
                { if (ns < 64) sols[ns++] = u; } } }
        tot += ns;
        for (int tb = 0; tb < 2; tb++) for (int ki = 0; ki < nK; ki++) {
            memcpy(W4, tb ? W4neu : W4alt, sizeof W4);
            wurzel_t roots[64]; long ng = 0; int nr = block_basis(Q4, Q5, Q6, Q7, Ks[ki], roots, 64, &ng);
            for (int a = 0; a < ns; a++) for (int b = 0; b < nr; b++) if (roots[b].u == sols[a]) found[tb][ki]++;
            cand[tb][ki] += ng * Ks[ki]; }
        printf("Fall %d wt %d Wurzeln %d\n", in, __builtin_popcount(D), ns); fflush(stdout); }
    printf("# Wahrheit: %ld Wurzeln in %d Faellen (wt <= %d)\n", tot, ninst, W0);
    for (int ki = 0; ki < nK; ki++) printf("# K %3d: Tabelle basis %5.1f%%, wurzelbedingt %5.1f%%\n", Ks[ki], 100.0 * found[0][ki] / tot, 100.0 * found[1][ki] / tot);
    return 0; }

/* ================= Modus dreiertest: Wahrheit (alle x = Q10) gegen Basis-Stichprobe und neue Tabelle ================= */
static int mode_dreiertest(int argc, char **argv) {
    int ninst = atoi(argv[2]); uint64_t t = strtoull(argv[3], 0, 10);
    int K3s[] = {4, 8, 16, 24, 32, 48, 64}; int nK = 7;
    init_all(16);
    static uint32_t W3z[K3MAX], W3w[K3MAX]; build_w3(64, 0); memcpy(W3z, W3, sizeof W3); build_w3(64, 1); memcpy(W3w, W3, sizeof W3);
    long tot = 0, fb = 0, fn[2][7], cn[2][7]; memset(fn, 0, sizeof fn); memset(cn, 0, sizeof cn); long cb = 0;
    uint32_t Q[80]; q_init(Q);
    for (int in = 0; in < ninst; in++) {
        for (int r = 6; r <= 9; r++) Q[IDX(r)] = (uint32_t)(t = mix64(t));
        Q[IDX(15)] = (uint32_t)(t = mix64(t)); Q[IDX(17)] = (uint32_t)(t = mix64(t)); Q[IDX(18)] = (uint32_t)(t = mix64(t)); Q[IDX(24)] = (uint32_t)(t = mix64(t));
        uint32_t sols[64]; int ns = 0;
        #pragma omp parallel
        { uint32_t Ql[80]; memcpy(Ql, Q, sizeof Ql);
          #pragma omp for schedule(static)
          for (long xx = 0; xx < (1l << 32); xx++) { Ql[IDX(10)] = (uint32_t)xx; Ql[IDX(21)] = f_Q21(Ql); Ql[IDX(14)] = f_Q14(Ql);
              if (f_C22(Ql) == 0) {
                  #pragma omp critical(sols3)
                  { if (ns < 64) sols[ns++] = (uint32_t)xx; } } } }
        tot += ns;
        uint32_t sol[64]; uint32_t Qs[80]; memcpy(Qs, Q, sizeof Qs);
        int nb = triple_basis(Qs, mix64(t ^ 0x77), sol, 64); cb += 96;
        for (int a = 0; a < ns; a++) for (int b = 0; b < nb; b++) if (sol[b] == sols[a]) fb++;
        for (int tb = 0; tb < 2; tb++) for (int ki = 0; ki < nK; ki++) { memcpy(W3, tb ? W3w : W3z, sizeof W3); K3N = K3s[ki];
            memcpy(Qs, Q, sizeof Qs); long nc = 0; int nn = triple_neu(Qs, sol, 64, &nc); cn[tb][ki] += nc;
            for (int a = 0; a < ns; a++) for (int b = 0; b < nn; b++) if (sol[b] == sols[a]) fn[tb][ki]++; }
        printf("Fall %d Loesungen %d\n", in, ns); fflush(stdout); }
    printf("# Wahrheit: %ld Loesungen in %d Faellen\n", tot, ninst);
    printf("# Basis-Stichprobe (bis 96 x, 48 Rauschwerte je Fall): %.1f%% gefunden\n", 100.0 * fb / tot);
    for (int ki = 0; ki < nK; ki++) printf("# K3 %2d: Tabelle zufaellig %5.1f%% (%.1f Kand./Fall), wurzelbedingt %5.1f%% (%.1f Kand./Fall)\n", K3s[ki],
        100.0 * fn[0][ki] / tot, (double)cn[0][ki] / ninst, 100.0 * fn[1][ki] / tot, (double)cn[1][ki] / ninst);
    return 0; }

/* ================= Modus wahrheit: Faelle + alle Wurzeln (Brute Force ueber 2^32) in Datei ================= */
static int mode_wahrheit(int argc, char **argv) {
    int W0 = atoi(argv[2]); int ninst = atoi(argv[3]); uint64_t t = strtoull(argv[4], 0, 10); FILE *f = fopen(argv[5], "w");
    init_all(16);
    for (int in = 0; in < ninst; in++) {
        uint32_t Q4 = (uint32_t)(t = mix64(t)), Q5 = (uint32_t)(t = mix64(t)), Q6 = (uint32_t)(t = mix64(t)), Q7 = (uint32_t)(t = mix64(t));
        uint32_t D = Q7 ^ Q6; if (__builtin_popcount(D) > W0) { in--; continue; }
        uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8];
        uint32_t sols[64]; int ns = 0;
        #pragma omp parallel for schedule(static)
        for (long uu = 0; uu < (1l << 32); uu++) { uint32_t u = (uint32_t)uu, a, b, c; uint32_t r = chain4(Q5, Q7, k27, u, &a, &b, &c);
            if ((uint32_t)(r + FF(a, Q7, Q6)) == 0) {
                #pragma omp critical(sols)
                { if (ns < 64) sols[ns++] = u; } } }
        fprintf(f, "%08x %08x %08x %08x %d", Q4, Q5, Q6, Q7, ns); for (int k = 0; k < ns; k++) fprintf(f, " %08x", sols[k]); fprintf(f, "\n"); fflush(f); }
    fclose(f); return 0; }
/* Tabellenvarianten: klassenbedingt (Oberbits von k27, Q7, Q5), alte Testfassung mit Verwerfen */
static uint32_t *W4K = NULL; static int W4K_K = 0;
static void build_w4_klassen(int KR, int nper) {
    int ncl = 1 << (3 * KLB); W4K_K = KR; W4K = calloc((size_t)ncl * KR, 4);
    uint64_t t = 4242; int HS = 1 << 12;
    uint64_t *hv = malloc(8 * HS); long *hc = malloc(sizeof(long) * HS);
    for (int cl = 0; cl < ncl; cl++) {
        memset(hc, 0, sizeof(long) * HS); int got = 0;
        while (got < nper) { uint32_t Q4 = (uint32_t)(t = mix64(t)), Q5 = (uint32_t)(t = mix64(t)), Q6 = (uint32_t)(t = mix64(t)), Q7 = (uint32_t)(t = mix64(t));
            uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8]; if (klasse(k27, Q7, Q5) != cl) continue; got++;
            uint64_t b = beta4(Q5, Q7, k27);
            for (int j = 0; j < 200; j++) { uint32_t u = (uint32_t)(t = mix64(t)), a1, a2, a3; uint32_t r = chain4(Q5, Q7, k27, u, &a1, &a2, &a3); uint32_t Fc = 0u - r;
                uint64_t nu = mdn(0 - (int64_t)mul(lam4, u) - (int64_t)b - (int64_t)fo(Fc));
                uint32_t hh = (uint32_t)(mix64(nu) & (HS - 1)); while (hc[hh] && hv[hh] != nu) hh = (hh + 1) & (HS - 1); hv[hh] = nu; hc[hh]++; } }
        for (int w = 0; w < KR; w++) { int bi = 0; for (int k = 1; k < HS; k++) if (hc[k] > hc[bi]) bi = k; W4K[(size_t)cl * KR + w] = (uint32_t)mul(hv[bi], lam4i); hc[bi] = -1; } }
    free(hv); free(hc); }
/* ================= Modus tabtest: Abdeckung verschiedener Tabellen auf einer Wahrheitsdatei ================= */
static int mode_tabtest(int argc, char **argv) {
    FILE *f = fopen(argv[2], "r"); int maxK = 128; init_all(maxK);
    static uint32_t W4alt[KMAX], W4neu[KMAX]; memcpy(W4alt, W4, sizeof W4); RAUSCH_WURZEL = 1; build_w4(maxK); memcpy(W4neu, W4, sizeof W4);
    int nkl = argc > 3 ? atoi(argv[3]) : 0; int nper = argc > 4 ? atoi(argv[4]) : 2000;
    if (nkl) { KLB = nkl; build_w4_klassen(maxK, nper); }
    double kad = getenv("KADAPT") ? atof(getenv("KADAPT")) : 0;   /* >0: Produktions-Klassentabellen (build_tabk) fest vs. angepasst bei gleichem mittlerem K */
    if (kad > 0 && nkl) { build_tabk(maxK, nper, 0x5EEDu); static tab_t *TF = NULL; TF = malloc(sizeof(tab_t) * (1 << (3 * KLB))); memcpy(TF, TABK, sizeof(tab_t) * (1 << (3 * KLB)));
        adapt_k(kad, maxK); long tt = 0, ff = 0, fa = 0, cf = 0, ca = 0; rewind(f);
        uint32_t a4, a5, a6, a7; int nn;
        while (fscanf(f, "%x %x %x %x %d", &a4, &a5, &a6, &a7, &nn) == 5) { uint32_t so[64]; for (int k = 0; k < nn; k++) if (fscanf(f, "%x", &so[k]) != 1) return 3;
            tt += nn; uint32_t k27 = 2u - KT[27] + a4 + FF(a7, a6, a5) + KT[8]; int cl = klasse(k27, a7, a5); wurzel_t r1[64], r2[64]; long g1 = 0, g2 = 0;
            int n1 = block_basis_t(a4, a5, a6, a7, (int)kad, r1, 64, &g1, &TF[cl]); int n2 = block_basis_t(a4, a5, a6, a7, TABK[cl].K, r2, 64, &g2, &TABK[cl]);
            cf += g1 * (long)kad; ca += g2 * TABK[cl].K;
            for (int a = 0; a < nn; a++) { for (int b = 0; b < n1; b++) if (r1[b].u == so[a]) ff++; for (int b = 0; b < n2; b++) if (r2[b].u == so[a]) fa++; } }
        printf("# Produktionstabellen (%d Klassen): K fest %.0f: %.1f%% (%ld Kandidaten) | K angepasst (Mittel %.0f): %.1f%% (%ld Kandidaten)\n", 1 << (3 * KLB), kad, 100.0 * ff / tt, cf, kad, 100.0 * fa / tt, ca);
        return 0; }
    int Ks[] = {4, 8, 12, 16, 24, 32, 48, 64}; int nK = 8; long tot = 0, fnd[3][8]; memset(fnd, 0, sizeof fnd); int ninst = 0;
    uint32_t Q4, Q5, Q6, Q7; int ns;
    while (fscanf(f, "%x %x %x %x %d", &Q4, &Q5, &Q6, &Q7, &ns) == 5) { uint32_t sols[64]; for (int k = 0; k < ns; k++) if (fscanf(f, "%x", &sols[k]) != 1) return 3;
        ninst++; tot += ns; uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8];
        for (int tb = 0; tb < (nkl ? 3 : 2); tb++) for (int ki = 0; ki < nK; ki++) {
            if (tb == 0) memcpy(W4, W4alt, sizeof W4); else if (tb == 1) memcpy(W4, W4neu, sizeof W4); else memcpy(W4, W4K + (size_t)klasse(k27, Q7, Q5) * maxK, 4 * maxK);
            wurzel_t roots[64]; long ng = 0; int nr = block_basis(Q4, Q5, Q6, Q7, Ks[ki], roots, 64, &ng);
            for (int a = 0; a < ns; a++) for (int b = 0; b < nr; b++) if (roots[b].u == sols[a]) fnd[tb][ki]++; } }
    printf("# %d Faelle, %ld Wurzeln; Klassenbits je Groesse %d (%d Klassen, %d Faelle je Klasse)\n", ninst, tot, nkl, 1 << (3 * nkl), nper);
    for (int ki = 0; ki < nK; ki++) printf("# K %3d: basis %5.1f%%, wurzelbedingt %5.1f%%, klassenbedingt %5.1f%%\n", Ks[ki], 100.0 * fnd[0][ki] / tot, 100.0 * fnd[1][ki] / tot, nkl ? 100.0 * fnd[2][ki] / tot : 0.0);
    return 0; }
/* ================= Modus mitm: Treffen in der Mitte fuer den 4er-Block (Aufgabe 2), gemessen gegen die direkte Suche =================
   Vorfilter (q8 & D) == G <=> (Z_{w,c} - sum_{j in G} f_j) & D == 0 (mod M), f_j = 2^19 d_j + 2^{p_j}, d_j = +-2^{p_j} lam^-1,
   Z_{w,c} = Q7 + 2^19 (U0 - W_w + 1) + 2^7 k27 - 2^7 c1 - c2 (c1, c2: Uebertraege der q8-Abbildung, 4 Muster).
   Aufspaltung G = G1 (untere Haelfte der D-Bits) u G2: a = Z - sum_G1 f, b = sum_G2 f; Bedingung (a - b mod M) & D == 0.
   Variante A: Borgen in jeden Lauf von D-Bits geraten (2^r Muster), Verbund ueber alle D-Bits (Schluessel je Lauf a_R = b_R + br_R mod 2^len).
   Variante B: nur oberster Lauf als Schluessel (2 Borgen-Muster), uebrige D-Bits je Treffer gefiltert.
   Jeder Kandidat (G, w) wird exakt wie in der Basis geprueft (chain4); Wurzelmengen muessen mit der direkten Suche uebereinstimmen. */
typedef struct { uint32_t key; uint16_t g; } he_t;
static int mitm_block(uint32_t Q4, uint32_t Q5, uint32_t Q6, uint32_t Q7, int KR, int var, wurzel_t *out, int maxo, long *ops, long *cands) {
    uint32_t D = Q7 ^ Q6; int wt = __builtin_popcount(D); uint32_t k27 = 2u - KT[27] + Q4 + FF(Q7, Q6, Q5) + KT[8]; uint64_t b0 = beta4(Q5, Q7, k27);
    int pos[32]; { uint32_t x = D; int k = 0; while (x) { pos[k++] = __builtin_ctz(x); x &= x - 1; } }
    uint32_t U0 = (uint32_t)mul(mdn(-(int64_t)mdn((int64_t)b0 + (int64_t)fo(Q6))), lam4i);
    uint32_t f[32], dl[32];
    for (int j = 0; j < wt; j++) { uint32_t L = rotc((uint32_t)lam4i, pos[j]); dl[j] = ((Q6 >> pos[j]) & 1) ? msub(0, L) : L;   /* u0 = U0 - sum d_j */
        f[j] = madd(rotc(dl[j], 19), rotc(1u, pos[j])); }
    int w1 = wt / 2, w2 = wt - w1; int n1 = 1 << w1, n2 = 1 << w2;
    static __thread uint32_t A1[1 << 16], B2[1 << 16];
    B2[0] = 0; for (int i = 1; i < n2; i++) { int j = __builtin_ctz(i); B2[i] = madd(B2[i & (i - 1)], f[w1 + j]); }
    /* Laeufe von D (linear) */
    int rs[32], rl[32], nr = 0; for (int p = 0; p < 32; ) { if (D >> p & 1) { int q = p; while (q < 32 && (D >> q & 1)) q++; rs[nr] = p; rl[nr] = q - p; nr++; p = q; } else p++; }
    int n = 0; static __thread he_t H[1 << 17]; static __thread int16_t head[1 << 12]; static __thread uint32_t hgen[1 << 12], gen = 0; int HB = 12;
    for (int w = 0; w < KR; w++) for (int c = 0; c < 4; c++) {
        uint32_t Z = madd(madd((uint32_t)fo(Q7), rotc(madd(msub(U0, W4[w]), 1u), 19)), msub(rotc((uint32_t)fo(k27), 7), (uint32_t)((c & 1) * 128 + (c >> 1))));
        A1[0] = Z; for (int i = 1; i < n1; i++) { int j = __builtin_ctz(i); A1[i] = msub(A1[i & (i - 1)], f[j]); } *ops += n1;
        int npat = var == 0 ? 1 << nr : 2; int lo = var == 0 ? 0 : nr - 1;
        for (int pat = 0; pat < npat; pat++) {
            /* Schluessel fuer b: je Lauf R (ab lo): ((b >> p_R) + br_R) mod 2^len_R, verkettet */
            gen++;   /* Generationsmarke statt Loeschen der Kopftabelle */
            for (int i = 0; i < n2; i++) { uint32_t key = 0; int sh = 0;
                for (int R = lo; R < nr; R++) { int br = var == 0 ? (pat >> R) & 1 : pat; uint32_t mk = rl[R] >= 32 ? 0xFFFFFFFFu : (1u << rl[R]) - 1;
                    key |= (((B2[i] >> rs[R]) + (uint32_t)br) & mk) << sh; sh += rl[R]; }
                uint32_t hh = (key * 0x9E3779B1u) >> (32 - HB); if (hgen[hh] != gen) { hgen[hh] = gen; head[hh] = -1; } H[i].key = key; H[i].g = (uint16_t)head[hh]; head[hh] = (int16_t)i; (*ops)++; }
            for (int i = 0; i < n1; i++) { uint32_t key = 0; int sh = 0;
                for (int R = lo; R < nr; R++) { uint32_t mk = rl[R] >= 32 ? 0xFFFFFFFFu : (1u << rl[R]) - 1; key |= ((A1[i] >> rs[R]) & mk) << sh; sh += rl[R]; }
                uint32_t hh = (key * 0x9E3779B1u) >> (32 - HB); (*ops)++; if (hgen[hh] != gen) continue;
                for (int e = head[hh]; e != -1 && e != 0xffff; e = (int16_t)H[e].g) { if (H[e].key != key) continue; (*ops)++;
                    uint32_t zz = msub(A1[i], B2[e]); if (zz & D) continue;   /* volle D-Bedingung */
                    /* Kandidat (G, w): exakte Pruefung */
                    uint32_t G = 0; for (int j = 0; j < w1; j++) if (i >> j & 1) G |= 1u << pos[j]; for (int j = 0; j < w2; j++) if (e >> j & 1) G |= 1u << pos[w1 + j];
                    uint32_t u0 = U0; for (int j = 0; j < wt; j++) if (G >> pos[j] & 1) u0 = msub(u0, dl[j]);
                    uint32_t uv = msub(u0, W4[w]), q8, q9, q24; uint32_t r = chain4(Q5, Q7, k27, uv, &q8, &q9, &q24); (*cands)++;
                    if ((q8 & D) != G) continue; if ((uint32_t)(r + FF(q8, Q7, Q6)) != 0) continue;
                    int dup = 0; for (int k = 0; k < n && k < maxo; k++) if (out[k].u == uv) dup = 1; if (dup) continue;
                    if (n < maxo) { out[n].u = uv; out[n].q8 = q8; out[n].q9 = q9; out[n].q24 = q24; } n++; } } } }
    return n < maxo ? n : maxo; }
static int mode_mitm(int argc, char **argv) {
    FILE *fi = fopen(argv[2], "r"); int KR = atoi(argv[3]); init_all(KR); RAUSCH_WURZEL = 1; build_w4(KR);
    long tot = 0, fd = 0, fa = 0, fb = 0, opsA = 0, opsB = 0, cA = 0, cB = 0, gD = 0; unsigned long long cyD = 0, cyA = 0, cyB = 0, cyS = 0; int ninst = 0; long gS = 0;
    long byw[33][4]; memset(byw, 0, sizeof byw); unsigned long long cyw[33][3]; memset(cyw, 0, sizeof cyw);
    uint32_t Q4, Q5, Q6, Q7; int ns;
    while (fscanf(fi, "%x %x %x %x %d", &Q4, &Q5, &Q6, &Q7, &ns) == 5) { uint32_t sols[64]; for (int k = 0; k < ns; k++) if (fscanf(fi, "%x", &sols[k]) != 1) return 3;
        ninst++; tot += ns; int wt = __builtin_popcount(Q7 ^ Q6);
        wurzel_t rd[64], ra[64], rb[64], rs_[64]; long ng = 0;
        unsigned long long c0 = __rdtsc(); int nd = block_basis(Q4, Q5, Q6, Q7, KR, rd, 64, &ng); unsigned long long c1 = __rdtsc(); cyD += c1 - c0; gD += ng; cyw[wt][0] += c1 - c0;
        c0 = __rdtsc(); int nsimd = block_simd(Q4, Q5, Q6, Q7, KR, rs_, 64, &gS); c1 = __rdtsc(); cyS += c1 - c0;
        c0 = __rdtsc(); int na = mitm_block(Q4, Q5, Q6, Q7, KR, 0, ra, 64, &opsA, &cA); c1 = __rdtsc(); cyA += c1 - c0; cyw[wt][1] += c1 - c0;
        c0 = __rdtsc(); int nb = mitm_block(Q4, Q5, Q6, Q7, KR, 1, rb, 64, &opsB, &cB); c1 = __rdtsc(); cyB += c1 - c0; cyw[wt][2] += c1 - c0; byw[wt][0]++;
        /* gleiche Wurzelmengen? */
        int same = (nd == na && nd == nb && nd == nsimd);
        for (int a = 0; a < nd && same; a++) { int ia = 0, ib = 0, is = 0; for (int b = 0; b < na; b++) ia |= ra[b].u == rd[a].u; for (int b = 0; b < nb; b++) ib |= rb[b].u == rd[a].u; for (int b = 0; b < nsimd; b++) is |= rs_[b].u == rd[a].u; same = ia && ib && is; }
        if (!same) printf("ABWEICHUNG Fall %d: direkt %d, simd %d, A %d, B %d\n", ninst, nd, nsimd, na, nb);
        for (int a = 0; a < ns; a++) { for (int b = 0; b < nd; b++) if (rd[b].u == sols[a]) fd++; for (int b = 0; b < na; b++) if (ra[b].u == sols[a]) fa++; for (int b = 0; b < nb; b++) if (rb[b].u == sols[a]) fb++; } }
    printf("# mitm: %d Faelle, %ld Wurzeln (Wahrheit), K %d; gefunden: direkt %ld, A %ld, B %ld\n", ninst, tot, KR, fd, fa, fb);
    printf("# direkt (skalar, Basis): %ld Kandidaten, %.0f Zyklen je Fall; direkt SIMD: %.0f Zyklen je Fall\n", gD * KR, (double)cyD / ninst, (double)cyS / ninst);
    printf("# A (Borgen je Lauf geraten, voller Verbund): %ld Tabellenoperationen, %ld exakte Kandidaten, %.0f Zyklen je Fall\n", opsA, cA, (double)cyA / ninst);
    printf("# B (Eimer nach oberstem Lauf, Rest gefiltert): %ld Tabellenoperationen, %ld exakte Kandidaten, %.0f Zyklen je Fall\n", opsB, cB, (double)cyB / ninst);
    for (int w = 0; w <= 32; w++) if (byw[w][0]) printf("#   wt %2d: %4ld Faelle, Zyklen je Fall direkt %.0f, A %.0f, B %.0f\n", w, byw[w][0], (double)cyw[w][0] / byw[w][0], (double)cyw[w][1] / byw[w][0], (double)cyw[w][2] / byw[w][0]);
    return 0; }

/* ================= Modus blattstat: Verteilung der Annahmequote wt(D) <= W0 ueber Blaetter (Hypothese Vorauswahl) ================= */
static long BS_hist[34][2];   /* nach Annahmequote-Klasse: Varianten, angenommene */
static long BS_wt[33];         /* wt(D)-Histogramm aller Varianten */
static int BS_W0 = 8;
static void blatt_stat(ctx_t *C, uint32_t q18, uint32_t q17, uint32_t f17) {
    uint32_t *Q = C->Q; Q[IDX(0)] = C->Q0; Q[IDX(18)] = q18; Q[IDX(17)] = q17; blatt_t B; blatt_init(Q, &B);
    long nv = 0, na = 0; uint32_t sub = 0; do { uint32_t q = q17 | sub; uint32_t Q6 = q6_of(&B, q), Q7 = q7_of(&B, Q6); nv++; int wd = __builtin_popcount(Q6 ^ Q7); BS_wt[wd]++; na += wd <= BS_W0; sub = (sub - f17) & f17; } while (sub);
    double r = (double)na / nv; int k = r <= 0 ? 0 : (int)(-log2(r)) + 1; if (k > 33) k = 33; if (na == 0) k = 0;   /* k = 0: keine Annahme; sonst Quote in (2^-k, 2^-(k-1)] */
    BS_hist[k][0] += nv; BS_hist[k][1] += na; }
static int mode_blattstat(int argc, char **argv) {
    uint64_t seed = strtoull(argv[2], 0, 10); int nunit = atoi(argv[3]); BS_W0 = atoi(argv[4]);
    init_all(16); uint32_t Q[80]; q_init(Q);
    ctx_t C; memset(&C, 0, sizeof C); C.Q = Q; C.oben = 2; C.nurzaehlen = 2;
    for (int ui = 0; ui < nunit; ui++) einheit(&C, seed, (uint64_t)ui);
    long tv = 0, ta = 0; for (int k = 0; k < 34; k++) { tv += BS_hist[k][0]; ta += BS_hist[k][1]; }
    printf("# blattstat: %d Einheiten, %ld Varianten, %ld angenommen (wt(D) <= %d, Quote %.2e)\n", nunit, tv, ta, BS_W0, (double)ta / tv);
    printf("# Blaetter nach Annahmequote (absteigend): Quote-Intervall | Anteil Varianten | Anteil Annahmen | kumuliert Varianten / Annahmen\n");
    double cv = 0, ca = 0; for (int k = 1; k < 34; k++) if (BS_hist[k][0]) { cv += (double)BS_hist[k][0] / tv; ca += (double)BS_hist[k][1] / ta;
        printf("#   (2^-%d, 2^-%d]: %.4f | %.4f | %.4f / %.4f\n", k, k - 1, (double)BS_hist[k][0] / tv, (double)BS_hist[k][1] / ta, cv, ca); }
    printf("#   keine Annahme: %.4f der Varianten\n", (double)BS_hist[0][0] / tv);
    printf("# wt(D)-Verteilung aller Varianten (gemessen | Binomial(32,1/2)):\n"); double cb = 0; long cm = 0;
    for (int w = 0; w <= 12; w++) { double b = exp(lgamma(33) - lgamma(w + 1) - lgamma(33 - w)) / 4294967296.0; cb += b; cm += BS_wt[w];
        printf("#   wt %2d: %.3e | %.3e   kumuliert %.3e | %.3e   (Faktor %.1f)\n", w, (double)BS_wt[w] / tv, b, (double)cm / tv, cb, ((double)cm / tv) / cb); }
    return 0; }
int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "Modi: vergleich | lauf\n"); return 2; }
    if (!strcmp(argv[1], "vergleich")) return mode_vergleich(argc, argv);
    if (!strcmp(argv[1], "blockbench")) return mode_blockbench(argc, argv);
    if (!strcmp(argv[1], "rauschtest")) return mode_rauschtest(argc, argv);
    if (!strcmp(argv[1], "dfstest")) return mode_dfstest(argc, argv);
    if (!strcmp(argv[1], "lauf")) return mode_lauf(argc, argv);
    if (!strcmp(argv[1], "wahrheit")) return mode_wahrheit(argc, argv);
    if (!strcmp(argv[1], "tabtest")) return mode_tabtest(argc, argv);
    if (!strcmp(argv[1], "mitm")) return mode_mitm(argc, argv);
    if (!strcmp(argv[1], "blattstat")) return mode_blattstat(argc, argv);
    if (!strcmp(argv[1], "dreiertest")) return mode_dreiertest(argc, argv);
    fprintf(stderr, "unbekannter Modus %s\n", argv[1]); return 2; }
