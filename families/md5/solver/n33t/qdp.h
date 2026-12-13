// qdp.h — S2: generische Lenk-DP (Bit-fuer-Bit ueber das Lenkwort S, LSB zuerst) aus der Phasenanalyse des DAG.
// Jeder von S abhaengige Knoten hat eine Phase p: sein Bit i = (j + p) mod 32 entsteht im Schritt j. LIN-Knoten sind
// Mehroperanden-Addierer mit Uebertrag in [0, m] (m = Zahl der S-Operanden; -x = ~x + 1, die +1 steckt im bekannten
// Summanden); bei p != 0 wird der Uebertrag in Bit p geraten und am Ende geprueft, beim Wortbit 0 auf 0 gesetzt
// (wie die Ketten in D1 d1search.c/d1gpu4.cu). Bedingungen: (Wurzel, Maske, Wert) mit bekanntem Wert.
#ifndef QDP_H
#define QDP_H
#include "qdag.h"
#define DPN 256
typedef struct {
    int S, nn; int node[DPN], ph[DPN], op[DPN];
    int nop[DPN], opn[DPN][4], neg[DPN][4];   /* opn >= 0: Index in node[]; < 0: -(Bekannt-Slot+1) */
    int kslot[DPN];                           /* LIN: bekannter Summand (Slot) */
    int rk[DPN];                              /* ROTL-Betrag */
    int cm[DPN], cbit[DPN], cshift[DPN], wrap[DPN], gshift[DPN];
    int nk; int kexpr[4 * DPN];
    int nc; int croot[16]; uint32_t cmask[16]; int cvslot[16];
    int stbits;
} dprog_t;
static int dp_err;
static int *DPI; static int *DPIS; static int DPIG;
static int dp_known(dprog_t *P, int e) { for (int i = 0; i < P->nk; i++) if (P->kexpr[i] == e) return i; P->kexpr[P->nk] = e; return P->nk++; }
static int dp_add(dprog_t *P, int n, int S);
static int dp_opnd(dprog_t *P, int c, int S) { if (ND[c].vars >> S & 1) return dp_add(P, c, S); return -(dp_known(P, c) + 1); }
static int dp_add(dprog_t *P, int n, int S) {
    if (DPIS[n] == DPIG) return DPI[n];
    nd_t *y = &ND[n]; int me;
    int tmp_op[4], tmp_neg[4], no = 0, ks = -1, rk = 0, ph = -1;
    switch (y->op) {
    case O_VAR: ph = 0; break;
    case O_LIN: { static uint32_t co[512]; static int ch[512]; int m = 0; int nneg = 0;
        uint32_t c0 = y->cv; int nt = y->nt, t0 = y->t0;
        for (int i = 0; i < nt; i++) { int c = TNO[t0 + i]; uint32_t k = TCO[t0 + i];
            if (ND[c].vars >> S & 1) { if (k != 1 && k != 0xFFFFFFFFu) dp_err = 1; int oi = dp_add(P, c, S); if (ph >= 0 && P->ph[oi] != ph) dp_err = 1; tmp_op[no] = oi; tmp_neg[no] = k == 0xFFFFFFFFu; if (k == 0xFFFFFFFFu) nneg++; no++; if (ph < 0) ph = P->ph[oi]; } }
        m = 0; for (int i = 0; i < nt; i++) { int c = TNO[t0 + i]; if (!(ND[c].vars >> S & 1)) { co[m] = TCO[t0 + i]; ch[m] = c; m++; } }
        int kn = d_linv(m, co, ch, c0 + (uint32_t)nneg); ks = dp_known(P, kn); break; }
    case O_ROTL: { int oi = dp_add(P, y->a, S); tmp_op[no] = oi; tmp_neg[no] = 0; no = 1; rk = y->k; ph = (P->ph[oi] + y->k) & 31; break; }
    case O_NOT: { int oi = dp_add(P, y->a, S); tmp_op[no] = oi; tmp_neg[no] = 0; no = 1; ph = P->ph[oi]; break; }
    case O_AND: case O_OR: case O_XOR: case O_MUX: { int ch[3] = {y->a, y->b, y->c}; int m = y->op == O_MUX ? 3 : 2;
        for (int i = 0; i < m; i++) { int oi = dp_opnd(P, ch[i], S); tmp_op[no] = oi; tmp_neg[no] = 0; no++; if (oi >= 0) { if (ph < 0) ph = P->ph[oi]; else if (P->ph[oi] != ph) dp_err = 1; } } break; }
    default: return -1000;
    }
    me = P->nn++; if (me >= DPN) { fprintf(stderr, "DP zu gross\n"); exit(4); }
    P->node[me] = n; P->op[me] = y->op; P->ph[me] = ph; P->nop[me] = no; P->kslot[me] = ks; P->rk[me] = rk;
    for (int i = 0; i < no; i++) { P->opn[me][i] = tmp_op[i]; P->neg[me][i] = tmp_neg[i]; }
    P->cm[me] = 0; P->wrap[me] = 0;
    if (y->op == O_LIN) { int m = no; P->cm[me] = m; P->wrap[me] = ph != 0; }
    DPIS[n] = DPIG; DPI[n] = me; return me;
}
/* Programm bauen: Wurzeln mit Maske und bekanntem Wertausdruck */
static int dp_compile(dprog_t *P, int S, int nroots, const int *roots, const uint32_t *masks, const int *vals) {
    if (!DPI) { DPI = malloc(4 * (size_t)MAXND); DPIS = calloc(MAXND, 4); }
    DPIG++; memset(P, 0, sizeof *P); P->S = S; dp_err = 0;
    for (int r = 0; r < nroots; r++) { if (!(ND[roots[r]].vars >> S & 1)) return -1; int ri = dp_add(P, roots[r], S); if (ri < 0) return -1;
        P->croot[P->nc] = ri; P->cmask[P->nc] = masks[r]; P->cvslot[P->nc] = dp_known(P, vals[r]); P->nc++; }
    int sh = 0;
    for (int i = 0; i < P->nn; i++) if (P->op[i] == O_LIN) { int b = 0; while ((1 << b) <= P->cm[i]) b++; P->cbit[i] = b; P->cshift[i] = sh; sh += b;
            if (P->wrap[i]) { P->gshift[i] = sh; sh += b; } }
    P->stbits = sh; if (sh > 60 || dp_err) return -1;
    return 0;
}
typedef struct { uint32_t kv[4 * DPN]; } dpinst_t;
static void dp_instance(const dprog_t *P, const uint32_t *Q, dpinst_t *I) { for (int i = 0; i < P->nk; i++) I->kv[i] = d_evalq(P->kexpr[i], Q); }
/* ein Schritt j mit Bit v; gibt 0 bei Verletzung; Bits aller Knoten in bits[] */
static int dp_step(const dprog_t *P, const dpinst_t *I, int j, int v, uint64_t st, uint64_t *nst) {
    static __thread uint8_t bit[DPN];
    uint64_t ns = st;
    for (int i = 0; i < P->nn; i++) { int p = P->ph[i]; int pos = (j + p) & 31; int b = 0;
        switch (P->op[i]) {
        case O_VAR: b = v; break;
        case O_ROTL: case O_NOT: { int o = P->opn[i][0]; b = bit[o]; if (P->op[i] == O_NOT) b ^= 1; } break;
        case O_LIN: { uint64_t cm = (1ull << P->cbit[i]) - 1; uint64_t c = (ns >> P->cshift[i]) & cm; if (P->wrap[i] && pos == 0) c = 0;
            uint64_t sum = c + ((I->kv[P->kslot[i]] >> pos) & 1);
            for (int k = 0; k < P->nop[i]; k++) sum += bit[P->opn[i][k]] ^ P->neg[i][k];
            b = sum & 1; uint64_t nc = sum >> 1; if (!P->wrap[i] && pos == 31) nc = 0;
            ns = (ns & ~(cm << P->cshift[i])) | (nc << P->cshift[i]); } break;
        default: { int x[3]; for (int k = 0; k < P->nop[i]; k++) { int o = P->opn[i][k]; x[k] = o >= 0 ? bit[o] : (int)((I->kv[-o - 1] >> pos) & 1); }
            if (P->op[i] == O_AND) b = x[0] & x[1]; else if (P->op[i] == O_OR) b = x[0] | x[1]; else if (P->op[i] == O_XOR) b = x[0] ^ x[1]; else b = x[0] ? x[1] : x[2]; } break;
        }
        bit[i] = (uint8_t)b; }
    for (int c = 0; c < P->nc; c++) { int r = P->croot[c]; int pos = (j + P->ph[r]) & 31;
        if ((P->cmask[c] >> pos & 1) && bit[r] != (int)((I->kv[P->cvslot[c]] >> pos) & 1)) return 0; }
    *nst = ns; return 1;
}
/* alle Loesungen per Tiefensuche (fuer Tests; ohne Erreichbarkeitstabelle) */
static long dp_enum(const dprog_t *P, const dpinst_t *I, uint32_t *out, long maxout, long *nodes) {
    long nout = 0; int nw = 0; int wi[32]; for (int i = 0; i < P->nn; i++) if (P->op[i] == O_LIN && P->wrap[i]) wi[nw++] = i;
    long ng = 1; for (int w = 0; w < nw; w++) ng *= (P->cm[wi[w]] + 1);
    for (long g = 0; g < ng; g++) {
        uint64_t st0 = 0; long gg = g; int okg = 1;
        for (int w = 0; w < nw; w++) { int i = wi[w]; long r = gg % (P->cm[i] + 1); gg /= (P->cm[i] + 1);
            st0 |= (uint64_t)r << P->cshift[i]; st0 |= (uint64_t)r << P->gshift[i]; }
        if (!okg) continue;
        uint64_t sts[33]; uint32_t pre[33]; int vn[33]; int dep = 0; sts[0] = st0; pre[0] = 0; vn[0] = 0;
        while (dep >= 0) {
            if (dep == 32) { uint64_t s = sts[32]; int good = 1;
                for (int w = 0; w < nw; w++) { int i = wi[w]; uint64_t cm = (1ull << P->cbit[i]) - 1; if (((s >> P->cshift[i]) & cm) != ((s >> P->gshift[i]) & cm)) good = 0; }
                if (good) { if (nout < maxout) out[nout] = pre[32]; nout++; }
                dep--; continue; }
            if (vn[dep] > 1) { dep--; continue; }
            int v = vn[dep]++; uint64_t ns; if (nodes) (*nodes)++;
            if (!dp_step(P, I, dep, v, sts[dep], &ns)) continue;
            sts[dep + 1] = ns; pre[dep + 1] = pre[dep] | ((uint32_t)v << dep); vn[dep + 1] = 0; dep++; }
    }
    return nout;
}
#endif
