// qword.h — AUTOMATISCH erzeugt von mk_qword.py aus ../qstufe.c (sha256 9900ac882437f0d5); nicht von Hand aendern.
#ifndef QWORD_H
#define QWORD_H
#include "qmd5.h"
#include <math.h>
static M64 NOPIV;   /* NC-Woerter: nie Pivot */
static double GUESS1 = 7.2, GUESS2 = 10.3, NCMUX = 1e9;   /* padm9-GUESSMODE-Werte; NCMUX: Mux mit NC-Selektor (S2, per Umgebung; 1e9 = aus) */
typedef struct { int isv; int v; uint32_t c; } sym_t;
static sym_t sym_r(int r, int dp) {
    sym_t s; int i = IDX(r); int t = typ[i];
    if (dp > 80) { s.isv = 0; s.c = 0; s.v = -1; return s; }
    if (t == V || t == NC1 || t == NC0) { s.isv = 1; s.v = i; return s; }
    if (t == Z) { s.isv = 0; s.c = 0; return s; }
    if (t == O) { s.isv = 0; s.c = 0xFFFFFFFFu; return s; }
    if (t == CO) { s.isv = 0; s.c = cval[i]; return s; }
    if (t == TB) { if (r - 1 < -4) { s.isv = 1; s.v = i; return s; } return sym_r(r - 1, dp + 1); }
    if (t == TF) return sym_r(r + 1, dp + 1);
    if (t == XE) return sym_r(xal[i], dp + 1);
    s.isv = 0; s.c = 0; return s;
}
static int g_cycle;
static sym_t sym(int r) { sym_t s = sym_r(r, 0); if (!s.isv && s.v == -1) g_cycle = 1; return s; }
static int seq(sym_t a, sym_t b) { return a.isv == b.isv && (a.isv ? a.v == b.v : a.c == b.c); }
#define NEQ 40
typedef struct {
    M64 vars, other, addany; M64 rot[4]; int nrot; int coef[64];
    int nmux; M64 muxv[6]; int muxkind[6]; int muxw[6]; int muxx[6]; int mform[6], msel[6], md1[6], md0[6];
    char name[8]; int wt, wp;
} eq_t;
static eq_t E[NEQ];
static int NE;
static int SIDE;
static void add_window(eq_t *e, int w) {
    sym_t a = sym(w - 4), z = sym(w - 3), y = sym(w - 2), x = sym(w - 1), ee = sym(w);
    if (!seq(ee, x)) { M64 m = 0; if (ee.isv) m |= 1ull << ee.v; if (x.isv) m |= 1ull << x.v; if (m) { e->rot[e->nrot++] = m; e->vars |= m; e->other |= m; } }
    if (a.isv) { e->addany |= 1ull << a.v; e->vars |= 1ull << a.v; e->coef[a.v] += SIDE; }
    if (w >= 32) {  // round 3: H = x ^ y ^ z; equal variables cancel pairwise, constants fold
        int vs[3]; int nv = 0; sym_t ops[3] = {x, y, z};
        for (int k = 0; k < 3; k++) if (ops[k].isv) { int f = -1; for (int j = 0; j < nv; j++) if (vs[j] == ops[k].v) f = j; if (f >= 0) vs[f] = vs[--nv]; else vs[nv++] = ops[k].v; }
        if (nv == 0) return;
        M64 m = 0; for (int j = 0; j < nv; j++) m |= 1ull << vs[j];
        { uint32_t cx = 0; for (int k = 0; k < 3; k++) if (!ops[k].isv) cx ^= ops[k].c;
          if (nv == 1 && (cx == 0u || cx == 0xFFFFFFFFu)) { e->addany |= m; e->vars |= m; e->coef[vs[0]] += (cx == 0u) ? SIDE : -SIDE; return; } }
        if (nv == 1) { e->addany |= m; e->vars |= m; e->coef[vs[0]] += SIDE; }
        { int k = e->nmux++; e->muxv[k] = m; e->muxkind[k] = 2; e->muxw[k] = 32; e->muxx[k] = 1; e->vars |= m; e->other |= m; e->mform[k] = 2; }
        return;
    }
    sym_t sel, d1, d0; if (w < 16) { sel = x; d1 = y; d0 = z; } else { sel = z; d1 = x; d0 = y; }
    if (seq(d1, d0)) { if (d1.isv) { e->addany |= 1ull << d1.v; e->vars |= 1ull << d1.v; e->coef[d1.v] += SIDE; } return; }
    if (sel.isv && ((d1.isv && d1.v == sel.v) || (d0.isv && d0.v == sel.v))) {
        int orform = (d1.isv && d1.v == sel.v); sym_t o = orform ? d0 : d1;
        if (!o.isv) { uint32_t c = o.c;
            if (orform) { if (c == 0xFFFFFFFFu) return; if (c == 0) { e->addany |= 1ull << sel.v; e->vars |= 1ull << sel.v; e->coef[sel.v] += SIDE; e->other |= 1ull << sel.v; return; }
                int wb = 32 - __builtin_popcount(c); int k = e->nmux++; e->muxv[k] = 1ull << sel.v; e->muxkind[k] = 1; e->muxw[k] = wb; e->mform[k] = 1; e->vars |= 1ull << sel.v; e->other |= 1ull << sel.v; return; }
            else { if (c == 0) return; if (c == 0xFFFFFFFFu) { e->addany |= 1ull << sel.v; e->vars |= 1ull << sel.v; e->coef[sel.v] += SIDE; e->other |= 1ull << sel.v; return; }
                int wb = __builtin_popcount(c); int k = e->nmux++; e->muxv[k] = 1ull << sel.v; e->muxkind[k] = 1; e->muxw[k] = wb; e->mform[k] = 1; e->vars |= 1ull << sel.v; e->other |= 1ull << sel.v; return; } }
        M64 m = (1ull << sel.v) | (1ull << o.v); int k = e->nmux++; e->muxv[k] = m; e->muxkind[k] = 2; e->muxw[k] = 32; e->vars |= m; e->other |= m; e->mform[k] = 1; e->msel[k] = sel.v; e->md1[k] = o.v; e->md0[k] = -1; return;
    }
    if (!sel.isv) {
        if (sel.c == 0xFFFFFFFFu) { if (d1.isv) { e->addany |= 1ull << d1.v; e->vars |= 1ull << d1.v; e->coef[d1.v] += SIDE; } return; }
        if (sel.c == 0) { if (d0.isv) { e->addany |= 1ull << d0.v; e->vars |= 1ull << d0.v; e->coef[d0.v] += SIDE; } return; }
        M64 m = 0; int wb = 0; if (d1.isv) { m |= 1ull << d1.v; wb += __builtin_popcount(sel.c); } if (d0.isv) { m |= 1ull << d0.v; wb += 32 - __builtin_popcount(sel.c); }
        if (m) { int k = e->nmux++; e->muxv[k] = m; e->muxkind[k] = 1; e->muxw[k] = wb; e->mform[k] = 3; e->vars |= m; e->other |= m; } return;
    }
    if (!d1.isv && !d0.isv) { int wb = __builtin_popcount(d1.c ^ d0.c);
        if (wb == 32) { e->addany |= 1ull << sel.v; e->vars |= 1ull << sel.v; e->other |= 1ull << sel.v; return; }  // pass-through (x or ~x)
        int k = e->nmux++; e->muxv[k] = 1ull << sel.v; e->muxkind[k] = 1; e->muxw[k] = wb; e->mform[k] = 4; e->vars |= 1ull << sel.v; e->other |= 1ull << sel.v; return; }
    M64 m = 1ull << sel.v; if (d1.isv) m |= 1ull << d1.v; if (d0.isv) m |= 1ull << d0.v;
    int k = e->nmux++; e->muxv[k] = m; e->muxkind[k] = 2; e->muxw[k] = 32; e->vars |= m; e->other |= m;
    e->mform[k] = 0; e->msel[k] = sel.v; e->md1[k] = d1.isv ? d1.v : -1; e->md0[k] = d0.isv ? d0.v : -1;
}
static void finish(eq_t *e) {
    for (int v = 0; v < 64; v++) if ((e->addany >> v & 1) && e->coef[v] == 0 && !(e->other >> v & 1)) { e->vars &= ~(1ull << v); e->addany &= ~(1ull << v); }
}
static void build(void) {
    memset(E, 0, sizeof E); NE = 0; g_cycle = 0;
    for (int t = 16; t < NS; t++) {
        int g = gfun(t);
        eq_t *e = &E[NE++]; SIDE = 1; add_window(e, t); SIDE = -1; add_window(e, partner(t)); finish(e);
        sprintf(e->name, "C%d", t); e->wt = t; e->wp = g;
    }
}
/* ---------------------------------------------------------------------------------------------- pivot classes */
enum { PV_NONE = 0, PV_TOTAL, PV_AFFINE, PV_MASKED, PV_LIN1, PV_MIX };
static const char *PVN[] = {"-", "tot", "aff", "msk", "lin", "mix"};
static int pvclass(const eq_t *e, int v) {
    if (!(e->vars >> v & 1)) return PV_NONE;
    int nrot = 0; for (int r = 0; r < e->nrot; r++) if (e->rot[r] >> v & 1) nrot++;
    int nmx = 0; for (int m = 0; m < e->nmux; m++) if (e->muxv[m] >> v & 1) nmx++;
    int co = (e->addany >> v & 1) ? e->coef[v] : 0;
    if (!nmx) {
        if ((nrot == 1 && co == 0) || (nrot == 0 && (co & 1))) return PV_TOTAL;
        if (nrot == 0 && co != 0) return PV_AFFINE;
        return PV_LIN1;
    }
    if (nrot == 0 && co == 0 && nmx == 1) return PV_MASKED;
    return PV_MIX;
}
/* mux cost (bits) inside a unit with pivot set U (padm9 GUESSMODE values) */
static double muxbits(const eq_t *e, int m, M64 U) {
    int nd = __builtin_popcountll(e->muxv[m] & U);
    if (!nd) return 0;
    if (e->muxkind[m] == 1) return e->muxw[m] > 13.3 ? 13.3 : e->muxw[m];
    if (e->mform[m] == 0) { int sv = e->msel[m], a = e->md1[m], b = e->md0[m];
        int sU = (U >> sv) & 1, aU = a >= 0 && ((U >> a) & 1), bU = b >= 0 && ((U >> b) & 1);
        if (sU) { if (!aU && !bU) return GUESS1; return 13.3; }
        if ((typ[sv] == NC1 || typ[sv] == NC0) && NCMUX < 1e8) return NCMUX;   /* S2: fast-konstanter Selektor, z Ratebits */
        if (aU && bU) return GUESS2; return GUESS1; }
    if (e->mform[m] == 1) return nd >= 2 ? 13.3 : GUESS1;
    if (e->mform[m] == 2) { int nv = __builtin_popcountll(e->muxv[m]); if (nd >= 3) return 26.6; if (nd == 2) return 13.3; return nv >= 2 ? GUESS1 : 13.3; }
    return 13.3;
}
/* ---------------------------------------------------------------------------------------------- staged block peel */
static int CMAX = 3, BMAX = 4, MINDOF = 1, PURE = 0; static double MASKPEN = 4.0;
typedef struct { M64 eqs; M64 piv; int cls; double bits, noise; } unit_t;   // one pivot unit (single or block)
typedef struct {
    int nu; unit_t u[NEQ]; M64 checks, freew; double cost; int ncheck, staged, nstage;
    int chk_order[8]; int stage_word[8]; int unstaged; int dof; double stage_cost[10], stage_bits[10]; int stage_units[10];
    int stage_masked[10];
    int mitm, m_l, m_r, m_ca, m_nb, m_unst, m_nst, m_sw[16]; double m_wm, m_bm;   /* MITM1-Variante */
    int steer;                                                                     /* gelenkte Pruefung (Hypothese) */
} plan_t;
static int XEMOVES = 0;
static int MITM = 1, STEER = 0; static double STEERBITS = 8.0;
static M64 VARS;
static int NVARS;
static int g_mv[64];
static int kuhn(int i, M64 P, M64 *seen) {  // augmenting path from equation i into variables P
    M64 cand = E[i].vars & P & ~*seen;
    while (cand) { int v = __builtin_ctzll(cand); cand &= cand - 1; *seen |= 1ull << v;
        if (g_mv[v] < 0 || kuhn(g_mv[v], P, seen)) { g_mv[v] = i; return 1; } }
    return 0;
}
static int eq_has_matching(M64 S, M64 P) {  // perfect matching of equations S into P (bipartite, small)
    for (int v = 0; v < 64; v++) g_mv[v] = -1;
    for (int i = 0; i < NE; i++) if (S >> i & 1) { M64 seen = 0; if (!kuhn(i, P, &seen)) return 0; }
    return 1;
}
/* backward peel for a fixed check set; returns 1 and fills plan units on success */
static int peel(M64 checks, plan_t *P) {
    M64 R = 0; for (int i = 0; i < NE; i++) if (!(checks >> i & 1)) R |= 1ull << i;
    P->nu = 0; M64 pivs = 0;
    while (R) {
        M64 occ[64]; memset(occ, 0, sizeof occ);
        M64 rv = 0;
        for (int i = 0; i < NE; i++) if (R >> i & 1) { M64 vs = E[i].vars; rv |= vs; while (vs) { int v = __builtin_ctzll(vs); vs &= vs - 1; occ[v] |= 1ull << i; } }
        // best single (TOTAL > AFFINE > MASKED)
        int bi = -1, bv = -1, bc = 99; static const int rank[] = {99, 0, 1, 2, 3, 4};
        for (int i = 0; i < NE && bc > 0; i++) if (R >> i & 1) { M64 vs = E[i].vars;
            while (vs) { int v = __builtin_ctzll(vs); vs &= vs - 1; if (occ[v] != (1ull << i)) continue; if (NOPIV >> v & 1) continue;
                int c = pvclass(&E[i], v); if (c == PV_TOTAL || c == PV_AFFINE || c == PV_MASKED) { if (rank[c] < bc) { bc = rank[c]; bi = i; bv = v; } } } }
        if (bi >= 0) { unit_t *u = &P->u[P->nu++]; u->eqs = 1ull << bi; u->piv = 1ull << bv; u->cls = pvclass(&E[bi], bv); u->bits = 0; u->noise = 1; R &= ~(1ull << bi); pivs |= 1ull << bv; continue; }
        // units with cost: size-1 LIN1/MIX and blocks 2..BMAX (candidate S = union of occurrence sets of private vars)
        if (PURE) return 0;   /* PURE: nur Einzelpivots total/affin/maskiert (Vergleich mit qeval PEEL) */
        double best = 1e18; unit_t bu; memset(&bu, 0, sizeof bu); int have = 0;
        // private candidates: variables occurring in <= BMAX remaining equations
        int cv[64], ncv = 0; for (int v = 0; v < 64; v++) if ((rv >> v & 1) && occ[v] && __builtin_popcountll(occ[v]) <= BMAX && !(NOPIV >> v & 1)) cv[ncv++] = v;
        for (int a = 0; a < ncv; a++) for (int b = a; b < ncv; b++) for (int c = b; c < ncv; c++) {
            M64 S = occ[cv[a]] | occ[cv[b]] | occ[cv[c]]; int s = __builtin_popcountll(S); if (s > BMAX) continue;
            M64 Pv = 0; for (int v = 0; v < 64; v++) if ((rv >> v & 1) && occ[v] && (occ[v] & ~S) == 0 && !(NOPIV >> v & 1)) Pv |= 1ull << v;
            if (__builtin_popcountll(Pv) < s) continue;
            // each equation in S needs a private var; choose pivots: all of Pv if |Pv| == s, else try subsets (prefer fewer mux bits)
            M64 choices[64]; int nch = 0;
            if (__builtin_popcountll(Pv) == s) choices[nch++] = Pv;
            else { int pl[16], np = 0; for (int v = 0; v < 64 && np < 16; v++) if (Pv >> v & 1) pl[np++] = v;
                for (int msk = 0; msk < (1 << np) && nch < 64; msk++) if (__builtin_popcount(msk) == s) { M64 U = 0; for (int j = 0; j < np; j++) if (msk >> j & 1) U |= 1ull << pl[j]; choices[nch++] = U; } }
            for (int ch = 0; ch < nch; ch++) { M64 U = choices[ch];
                if (!eq_has_matching(S, U)) continue;
                double bits = 0, noise;
                int cls = PV_LIN1;
                for (int i = 0; i < NE; i++) if (S >> i & 1) for (int m = 0; m < E[i].nmux; m++) bits += muxbits(&E[i], m, U);
                if (s == 1) { int v = __builtin_ctzll(U); int i = __builtin_ctzll(S); cls = pvclass(&E[i], v);
                    if (cls == PV_TOTAL || cls == PV_AFFINE || cls == PV_MASKED) { bits = 0; noise = 1; } else noise = 16; }
                else { noise = pow(2, 1.5 * s); cls = 10 + s; }
                double sc = bits + log2(noise) * 0.25;   // selection: fewest mux bits first
                if (sc < best) { best = sc; bu.eqs = S; bu.piv = U; bu.cls = cls; bu.bits = bits; bu.noise = noise; have = 1; } }
        }
        if (!have) return 0;
        P->u[P->nu++] = bu; R &= ~bu.eqs; pivs |= bu.piv;
    }
    P->freew = VARS & ~pivs;
    return 1;
}
/* cones, staging and cost of a peeled plan (units in removal order: forward order = reverse) */
static void plan_cost(M64 checks, plan_t *P) {
    M64 cone[64]; int detu[64]; for (int v = 0; v < 64; v++) { cone[v] = 0; detu[v] = -1; }
    M64 fw = P->freew; { M64 t = fw; while (t) { int v = __builtin_ctzll(t); t &= t - 1; cone[v] = 1ull << v; } }
    M64 ucone[NEQ];
    for (int k = P->nu - 1; k >= 0; k--) { unit_t *u = &P->u[k]; M64 ext = 0;
        for (int i = 0; i < NE; i++) if (u->eqs >> i & 1) ext |= E[i].vars;
        ext &= ~u->piv; M64 acc = 0; M64 t = ext; while (t) { int v = __builtin_ctzll(t); t &= t - 1; acc |= cone[v]; }
        ucone[k] = acc; M64 pv = u->piv; while (pv) { int v = __builtin_ctzll(pv); pv &= pv - 1; cone[v] = acc; detu[v] = k; } }
    // checks
    int ci[16], nci = 0; M64 cc[16];
    for (int i = 0; i < NE; i++) if (checks >> i & 1) { M64 acc = 0, t = E[i].vars; while (t) { int v = __builtin_ctzll(t); t &= t - 1; acc |= cone[v]; } ci[nci] = i; cc[nci++] = acc; }
    int used[16] = {0}; M64 uni = 0; int ns = 0; M64 stagew = 0; int sw[16];
    for (int step = 0; step < nci; step++) { int pick = -1, bestc = 1 << 30;
        for (int k = 0; k < nci; k++) if (!used[k] && (cc[k] & ~uni)) { int pc = __builtin_popcountll(cc[k] | uni); if (pc < bestc) { bestc = pc; pick = k; } }
        if (pick < 0) break;
        used[pick] = 1; P->chk_order[ns] = ci[pick];
        // stage word: the new word with the smallest downstream (fewest units depending on it)
        M64 nw = cc[pick] & ~uni; int bw = -1, bcnt = 1 << 30;
        while (nw) { int v = __builtin_ctzll(nw); nw &= nw - 1; int cnt = 0; for (int k = 0; k < P->nu; k++) if (ucone[k] >> v & 1) cnt++; if (cnt < bcnt) { bcnt = cnt; bw = v; } }
        sw[ns] = bw; P->stage_word[ns] = bw; stagew |= 1ull << bw; uni |= cc[pick]; ns++; }
    P->nstage = ns; P->unstaged = nci - ns; P->ncheck = nci; P->staged = (P->unstaged == 0);
    // assign units to stages: stage = highest stage index whose word is in the unit cone (0 = outer)
    double W[10], B[10]; int nm[10], nun[10]; for (int s = 0; s <= 9; s++) { W[s] = 1; B[s] = 0; nm[s] = 0; nun[s] = 0; }
    for (int k = 0; k < P->nu; k++) { int st = 0; for (int s = 0; s < ns; s++) if (ucone[k] >> sw[s] & 1) st = s + 1;
        W[st] += P->u[k].noise; B[st] += P->u[k].bits; nun[st]++; if (P->u[k].cls == PV_MASKED && st > 0) { B[st] += MASKPEN; nm[st]++; } }
    // cost formula (PLAN.md): stage 0 cost log2 W0, yield -B0; stage s cost 32 + log2 Ws, yield -Bs; unstaged checks: yield -32 each
    double cs[12], ys[12]; int n = 0;
    cs[n] = log2(W[0]); ys[n] = -B[0]; n++;
    for (int s = 1; s <= ns; s++) { cs[n] = 32 + log2(W[s]); ys[n] = -B[s]; n++; }
    if (P->unstaged) { cs[n] = 0; ys[n] = -32.0 * P->unstaged; n++; }
    double sumy = 0, tot = 0; double acc = 0;
    for (int i = 0; i < n; i++) { tot += pow(2, cs[i] + acc); acc += ys[i]; }
    sumy = acc;
    P->cost = log2(tot) - sumy;
    for (int s = 0; s <= ns; s++) { P->stage_cost[s] = (s == 0 ? log2(W[0]) : 32 + log2(W[s])); P->stage_bits[s] = B[s]; P->stage_units[s] = nun[s]; P->stage_masked[s] = nm[s]; }
    P->checks = checks;
    P->mitm = 0; P->steer = -1;
    if (STEER && nci >= 1) {
        /* Hypothese D1-Lenkung: EINE Pruefung s wird in der Aussenphase per Bit-DP gelenkt (keine Stufenschleife, Kosten
           STEERBITS), zulaessig nur, wenn ihr Kegel kein Stufenwort enthaelt; alle anderen Pruefungen gestuft. Die Lenk-
           Kapazitaet (genug neutrale Bits) prueft das Modell NICHT; Kandidaten werden von Hand/numerisch nachgeprueft. */
        for (int s = 0; s < nci; s++) {
            M64 un3 = cc[s]; int ns3 = 0, sw3[16], ord3[16]; int us3[16] = {0}; us3[s] = 1; int unst3 = 0;
            /* gestufte Reihenfolge der uebrigen Pruefungen; der Kegel der gelenkten Pruefung zaehlt als Aussenphase */
            for (int step = 0; step < nci - 1; step++) { int pick = -1, bc3 = 1 << 30;
                for (int q = 0; q < nci; q++) if (!us3[q] && (cc[q] & ~un3)) { int pc = __builtin_popcountll(cc[q] | un3); if (pc < bc3) { bc3 = pc; pick = q; } }
                if (pick < 0) break;
                us3[pick] = 1; M64 nw = cc[pick] & ~un3; int bw = -1, bcnt = 1 << 30;
                while (nw) { int v = __builtin_ctzll(nw); nw &= nw - 1; int cnt = 0; for (int k = 0; k < P->nu; k++) if (ucone[k] >> v & 1) cnt++; if (cnt < bcnt) { bcnt = cnt; bw = v; } }
                ord3[ns3] = ci[pick]; sw3[ns3++] = bw; un3 |= cc[pick]; }
            for (int q = 0; q < nci; q++) if (!us3[q]) unst3++;
            double W3[12], B3[12]; for (int q = 0; q < 12; q++) { W3[q] = 1; B3[q] = 0; }
            for (int k = 0; k < P->nu; k++) { int st = 0; for (int q = 0; q < ns3; q++) if (ucone[k] >> sw3[q] & 1) st = q + 1;
                W3[st] += P->u[k].noise; B3[st] += P->u[k].bits; if (P->u[k].cls == PV_MASKED && st > 0) B3[st] += MASKPEN; }
            double cs3[14], ys3[14]; int n3 = 0;
            cs3[n3] = log2(W3[0]) + STEERBITS; ys3[n3] = -B3[0]; n3++;
            for (int q = 1; q <= ns3; q++) { cs3[n3] = 32 + log2(W3[q]); ys3[n3] = -B3[q]; n3++; }
            if (unst3) { cs3[n3] = 0; ys3[n3] = -32.0 * unst3; n3++; }
            double tot3 = 0, acc3 = 0; for (int i = 0; i < n3; i++) { tot3 += pow(2, cs3[i] + acc3); acc3 += ys3[i]; }
            double c3 = log2(tot3) - acc3;
            if (c3 < P->cost - 1e-9) { P->cost = c3; P->steer = ci[s]; P->nstage = ns3; P->unstaged = unst3; P->staged = unst3 == 0;
                for (int q = 0; q < ns3; q++) { P->chk_order[q] = ord3[q]; P->stage_word[q] = sw3[q]; }
                for (int q = 0; q <= ns3; q++) { P->stage_cost[q] = q == 0 ? log2(W3[0]) + STEERBITS : 32 + log2(W3[q]); P->stage_bits[q] = B3[q]; } }
        }
    }
    if (!MITM || nci < 1) return;
    /* MITM1 (Treffen in der Mitte auf EINER termweise trennbaren Pruefung ca in zwei freien Woertern l, r; hoechstens eine
       weitere Pruefung cb, die von l oder r abhaengt, filtert die 2^32 Treffer; alle uebrigen Pruefungen gestuft ohne l, r):
       Kosten der MITM-Stufe 2^32 * (Arbeit L + Arbeit R + Arbeit je Treffer), Ausbeute 2^(64-32-32) = 1 mit cb. */
    M64 fl = P->freew;
    for (int li = 0; li < 64; li++) if (fl >> li & 1) for (int ri = li + 1; ri < 64; ri++) if (fl >> ri & 1) {
        M64 LR = (1ull << li) | (1ull << ri);
        for (int a = 0; a < nci; a++) { if ((cc[a] & LR) != LR) continue;
            const eq_t *e = &E[ci[a]]; int sep = 1;
            // term cones
            for (int r = 0; r < e->nrot && sep; r++) { M64 acc = 0, t = e->rot[r]; while (t) { int v = __builtin_ctzll(t); t &= t - 1; acc |= cone[v]; } if ((acc & LR) == LR) sep = 0; }
            { M64 t = e->addany; while (t && sep) { int v = __builtin_ctzll(t); t &= t - 1; if (!e->coef[v]) continue; if ((cone[v] & LR) == LR) sep = 0; } }
            for (int m = 0; m < e->nmux && sep; m++) { M64 acc = 0, t = e->muxv[m]; while (t) { int v = __builtin_ctzll(t); t &= t - 1; acc |= cone[v]; } if ((acc & LR) == LR) sep = 0; }
            if (!sep) continue;
            // other checks
            int nb = 0, okst = 1; int oc[16], noc = 0;
            for (int k = 0; k < nci; k++) if (k != a) { if (cc[k] & LR) nb++; else oc[noc++] = k; }
            // stage the other checks greedily over free words without l, r
            M64 un2 = 0; int ns2 = 0, sw2[16]; int us2[16] = {0};
            for (int step = 0; step < noc; step++) { int pick = -1, bc2 = 1 << 30;
                for (int q = 0; q < noc; q++) if (!us2[q] && (cc[oc[q]] & ~un2)) { int pc = __builtin_popcountll(cc[oc[q]] | un2); if (pc < bc2) { bc2 = pc; pick = q; } }
                if (pick < 0) { okst = 0; break; }
                us2[pick] = 1; M64 nw = cc[oc[pick]] & ~un2; int bw = -1, bcnt = 1 << 30;
                while (nw) { int v = __builtin_ctzll(nw); nw &= nw - 1; int cnt = 0; for (int k = 0; k < P->nu; k++) if (ucone[k] >> v & 1) cnt++; if (cnt < bcnt) { bcnt = cnt; bw = v; } }
                sw2[ns2++] = bw; un2 |= cc[oc[pick]]; }
            int unst = okst ? 0 : 1;   // not all other checks staged: count as unstaged filters
            if (!okst) { unst = 0; for (int q = 0; q < noc; q++) if (!us2[q]) unst++; }
            double W2[12], B2[12]; for (int s = 0; s < 12; s++) { W2[s] = 1; B2[s] = 0; }
            int mst = ns2 + 1;   // MITM stage index
            for (int k = 0; k < P->nu; k++) { int st = 0;
                if (ucone[k] & LR) st = mst; else for (int s = 0; s < ns2; s++) if (ucone[k] >> sw2[s] & 1) st = s + 1;
                W2[st] += P->u[k].noise; B2[st] += P->u[k].bits; if (P->u[k].cls == PV_MASKED && st > 0) B2[st] += MASKPEN; }
            double cs2[14], ys2[14]; int n2 = 0;
            cs2[n2] = log2(W2[0]); ys2[n2] = -B2[0]; n2++;
            for (int s = 1; s <= ns2; s++) { cs2[n2] = 32 + log2(W2[s]); ys2[n2] = -B2[s]; n2++; }
            cs2[n2] = 32 + log2(W2[mst] + 2); ys2[n2] = -B2[mst] + 32.0 - 32.0 * nb; n2++;
            if (unst) { cs2[n2] = 0; ys2[n2] = -32.0 * unst; n2++; }
            double tot2 = 0, acc2 = 0; for (int i = 0; i < n2; i++) { tot2 += pow(2, cs2[i] + acc2); acc2 += ys2[i]; }
            double c2 = log2(tot2) - acc2;
            if (c2 < P->cost - 1e-9) { P->cost = c2; P->mitm = 1; P->m_l = li; P->m_r = ri; P->m_ca = ci[a]; P->m_nb = nb; P->m_unst = unst; P->m_nst = ns2;
                for (int s = 0; s < ns2; s++) P->m_sw[s] = sw2[s]; P->m_wm = log2(W2[mst] + 2); P->m_bm = B2[mst]; }
        }
    }
}
static int next_comb(int *idx, int k, int n) { int i = k - 1; while (i >= 0 && idx[i] == n - k + i) i--; if (i < 0) return 0; idx[i]++; for (int j = i + 1; j < k; j++) idx[j] = idx[j - 1] + 1; return 1; }
static long g_evals;
static void print_plan(const plan_t *P) {
    printf("  cost=%.1f dof=%d checks=%d staged=%d unstaged=%d free:", P->cost, P->dof, P->ncheck, P->staged, P->unstaged);
    for (int v = 0; v < 64; v++) if (P->freew >> v & 1) printf(" Q%d", v - 4);
    printf("\n  stages:");
    for (int s = 0; s < P->nstage; s++) printf(" [%s via Q%d]", E[P->chk_order[s]].name, P->stage_word[s] - 4);
    if (P->unstaged) { printf(" unstaged:"); for (int i = 0; i < NE; i++) if (P->checks >> i & 1) { int f = 0; for (int s = 0; s < P->nstage; s++) if (P->chk_order[s] == i) f = 1; if (!f) printf(" %s", E[i].name); } }
    if (P->steer >= 0) printf("\n  STEER (Hypothese D1-Lenkung): %s in der Aussenphase gelenkt", E[P->steer].name);
    if (P->mitm) { printf("\n  MITM1: split check %s in L=Q%d / R=Q%d, post filters %d, other checks staged %d (words:", E[P->m_ca].name, P->m_l - 4, P->m_r - 4, P->m_nb, P->m_nst);
        for (int s = 0; s < P->m_nst; s++) printf(" Q%d", P->m_sw[s] - 4); printf("), unstaged %d, mitm-stage log2 work/iter %.1f bits %.1f", P->m_unst, P->m_wm, P->m_bm); }
    printf("\n  per stage (log2 work/iter + 32 for loops, bits, units, masked):");
    for (int s = 0; s <= P->nstage; s++) printf(" s%d:%.1f/%.1fb/%du/%dm", s, P->stage_cost[s], P->stage_bits[s], P->stage_units[s], P->stage_masked[s]);
    printf("\n  forward:");
    for (int k = P->nu - 1; k >= 0; k--) { const unit_t *u = &P->u[k];
        if (__builtin_popcountll(u->eqs) == 1) { int i = __builtin_ctzll(u->eqs); int v = __builtin_ctzll(u->piv); printf(" %s->Q%d(%s%s)", E[i].name, v - 4, u->cls < 6 ? PVN[u->cls] : "blk", u->bits > 0 ? "*" : ""); }
        else { printf(" [%d:", __builtin_popcountll(u->eqs)); for (int i = 0; i < NE; i++) if (u->eqs >> i & 1) printf(" %s", E[i].name); printf(" ->"); for (int v = 0; v < 64; v++) if (u->piv >> v & 1) printf(" Q%d", v - 4); printf(" %.1fb]", u->bits); } }
    printf("\n");
}
static void parse(const char *s) { char buf[2048]; strncpy(buf, s, 2047); buf[2047] = 0;
    for (char *t = strtok(buf, " ,"); t; t = strtok(NULL, " ,")) { int q, j; char ty[8];
        if (sscanf(t, "Q%d=XE%d", &q, &j) == 2) { typ[IDX(q)] = XE; xal[IDX(q)] = j; continue; }
        if (sscanf(t, "Q%d=%7s", &q, ty) == 2) for (int k = 0; k < NTYP; k++) if (!strcmp(ty, TN[k])) typ[IDX(q)] = k; } }
static void print_cfg(void) { for (int q = 0; q < NS - 4; q++) if (typ[IDX(q)] != V) { if (typ[IDX(q)] == XE) printf(" Q%d=XE%d", q, xal[IDX(q)]); else printf(" Q%d=%s", q, TN[typ[IDX(q)]]); } }
#endif
