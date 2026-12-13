// qbit.c — S2 (PLAN_V2 Spur S2 / Q8-Vorbereitung, Discovery 2026-09-28): BITGENAUE Bilanz fuer D1-artige Entwuerfe der
// reduzierten MD5-KOMPRESSION (roher Block, Standard-IV, Zustand vor Feed-forward; N32/N33).
//
// Bricht die Annahme des Wortmodells (qstufe), dass Freiheit und Pruefungen nur in ganzen 32-Bit-Woertern zaehlen:
//  * Wortplaner (Schaelen, Bloecke mod 2^32-1, Pruefmengen) unveraendert aus qstufe.c (qword.h, mk_qword.py).
//  * Ausdrucks-DAG je Gleichung (qdag.h/qmd5.h, numerisch gegen ungebundene Gleichungen geprueft).
//  * Lenkung nach dem D1-Muster, ECHT geprueft statt angenommen:
//      Lenkwort S = Einzelpivot einer Gleichung E_S, Quellwort X = freies Wort in E_S (X = h(S) per Isolieren);
//      gelenkte Pruefbits = Bits einer Pruefung, die nur von Vor-S-Groessen, S und X abhaengen; Nach-S-Groessen duerfen
//      nur in EINEM maskierten Atom (MUX/AND/OR mit konstanter Maske) stehen -> Maskenteil wird (K)-Filter;
//      Streaming-Test wie qcomp native_steering.compile_steering: jeder Knoten eine Bitphase, Zustandsbits = Uebertraege
//      + Umlaufvermutungen <= SMAX.
//  * Neutrale Bits von X: X darf in Gleichungen der Vor-S-Einheiten (Rueckwaertskegel der DP-Eingaben) nur hinter
//    Masken stehen (Konstante, fast-konstantes Wort NC1/NC0 mit z Kippbits, sonst Zufallswort = 16 Bit erwartet).
//  * Bitbilanz: Pruefbits C, Freiheit F (V-Wort 32, NC-Wort log2 C(32,z)), neutrale n, gelenkte s, Spaetfreiheit L.
//    Je Loesung: Aussenlaeufe 2^(C+Y-n-L), gelenkte S 2^(C+Y-s-L), (S,spaet)-Paare 2^(C+Y-s) (nur falls L>0).
//    Kosten = log2 einfache Schritte (Modell): Aussen x (2+#VorS+2) + S x (Nach-S-Arbeit bis zum ersten Filter ...).
// Ein Modellbefund ist eine Aussage ueber DIESES Modell (gemessen wird getrennt, siehe BEFUND).
//
// Aufruf:  qbit N show "cfg" | qbit N cfg "cfg" | qbit N anneal ITERS SEED [T0] | qbit N lam "cfg" | qbit selftest
// Umgebung: CMAX(3) BMAX(4) SMAX(12) MARGIN(3) TGTS "A B C D" BASE HOLD NOTF NOSTEER (nur Wortmodell) ZFIX
#include "qword.h"
#include "qdp.h"
#include <time.h>

static int SMAX = 12; static double MARGIN = 3.0; static int NOSTEER = 0; static int ZFIX = 0;
/* ------------------------------------------------------------------------------------------------ DAG-Werkzeuge */
static int d_occn(int n, int t) {   /* Baumvorkommen eines Knotens */
    if (n == t) return 1;
    nd_t *y = &ND[n]; if ((ND[t].vars & ~y->vars) != 0 || y->op == O_VAR || y->op == O_CONST) return 0;
    switch (y->op) {
    case O_LIN: { int s = 0; for (int i = 0; i < y->nt; i++) s += d_occn(TNO[y->t0 + i], t); return s; }
    case O_ROTL: case O_NOT: return d_occn(y->a, t);
    case O_AND: case O_OR: case O_XOR: return d_occn(y->a, t) + d_occn(y->b, t);
    case O_MUX: return d_occn(y->a, t) + d_occn(y->b, t) + d_occn(y->c, t);
    }
    return 0;
}
static uint32_t inv32(uint32_t k) { uint32_t x = k; for (int i = 0; i < 5; i++) x *= 2 - k * x; return x; }
/* R == 0 nach Knoten t aufloesen (t genau einmal, Pfad nur ueber LIN mit ungeradem Koeffizienten, ROTL, NOT, XOR) */
static int isolate(int R, int t) {
    if (d_occn(R, t) != 1) return -1;
    int T = d_const(0), n = R;
    for (int guard = 0; guard < 200; guard++) {
        if (n == t) return T;
        nd_t *y = &ND[n];
        switch (y->op) {
        case O_LIN: { int hit = -1; for (int i = 0; i < y->nt; i++) if (d_occn(TNO[y->t0 + i], t)) { hit = i; break; }
            if (hit < 0) return -1; uint32_t k = TCO[y->t0 + hit]; if (!(k & 1)) return -1;
            static uint32_t co[256]; static int ch[256]; int m = 0;
            co[m] = 1; ch[m] = T; m++;
            for (int i = 0; i < y->nt; i++) if (i != hit) { co[m] = (uint32_t)(-(int64_t)TCO[y->t0 + i]); ch[m] = TNO[y->t0 + i]; m++; }
            int rest = d_linv(m, co, ch, (uint32_t)(-(int64_t)y->cv));
            T = d_mulc(rest, inv32(k)); n = TNO[y->t0 + hit]; break; }
        case O_ROTL: T = d_rotl(T, 32 - y->k); n = y->a; break;
        case O_NOT: T = d_not(T); n = y->a; break;
        case O_XOR: if (d_occn(y->a, t)) { T = d_xor(T, y->b); n = y->a; } else { T = d_xor(T, y->a); n = y->b; } break;
        default: return -1;
        }
    }
    return -1;
}
/* Ersetzen eines Registers durch einen Ausdruck */
static int *SBV, *SBS; static int SBG;
static int d_subst_r(int n, int v, int e) {
    nd_t *y = &ND[n];
    if (!(y->vars >> v & 1)) return n;
    if (SBS[n] == SBG) return SBV[n];
    int r = n;
    switch (y->op) {
    case O_VAR: r = e; break;
    case O_LIN: { static int lvl = 0; lvl++; uint32_t *co = malloc(4 * y->nt); int *ch = malloc(4 * y->nt); int nt = y->nt, t0 = y->t0; uint32_t c0 = y->cv;
        for (int i = 0; i < nt; i++) { co[i] = TCO[t0 + i]; ch[i] = d_subst_r(TNO[t0 + i], v, e); }
        r = d_linv(nt, co, ch, c0); free(co); free(ch); lvl--; break; }
    case O_ROTL: { int k = y->k; r = d_rotl(d_subst_r(y->a, v, e), k); break; }
    case O_NOT: r = d_not(d_subst_r(y->a, v, e)); break;
    case O_AND: { int b = y->b; int a2 = d_subst_r(y->a, v, e); r = d_and(a2, d_subst_r(b, v, e)); break; }
    case O_OR: { int b = y->b; int a2 = d_subst_r(y->a, v, e); r = d_or(a2, d_subst_r(b, v, e)); break; }
    case O_XOR: { int b = y->b; int a2 = d_subst_r(y->a, v, e); r = d_xor(a2, d_subst_r(b, v, e)); break; }
    case O_MUX: { int b = y->b, c = y->c; int a2 = d_subst_r(y->a, v, e); int b2 = d_subst_r(b, v, e); r = d_mux(a2, b2, d_subst_r(c, v, e)); break; }
    }
    SBS[n] = SBG; SBV[n] = r; return r;
}
static int d_subst(int n, int v, int e) { if (!SBV) { SBV = malloc(4 * (size_t)MAXND); SBS = calloc(MAXND, 4); } SBG++; return d_subst_r(n, v, e); }
/* ------------------------------------------------------------------------------------------------ Phasenanalyse */
/* Streaming-Test nach qcomp native_steering.compile_steering: jeder von S abhaengige Knoten hat genau eine Bitphase;
   LIN-Knoten tragen ceil(log2 k) Uebertragsbits (k = S-Operanden + bekannter Summand), bei Phase != 0 ebenso viele
   Umlaufvermutungsbits. Alle anderen Register muessen bekannt sein. */
static int *PHV, *PHS; static int PHG; static int ph_state, ph_fail, ph_nlin; static M64 ph_known;
static int ceil_log2(int k) { int b = 0; while ((1 << b) < k) b++; return b; }
static int ph_rec(int n, int S) {
    nd_t *y = &ND[n];
    if (!(y->vars >> S & 1)) { if (y->vars & ~ph_known) ph_fail = 1; return -1; }
    if (PHS[n] == PHG) return PHV[n];
    int p = -1;
    switch (y->op) {
    case O_VAR: p = 0; break;
    case O_LIN: { int ns = 0, nk = 0, neg = 0; p = -1;
        for (int i = 0; i < y->nt; i++) { int c = TNO[y->t0 + i]; uint32_t k = TCO[y->t0 + i]; int q = ph_rec(c, S);
            if (q < 0) { nk++; continue; }
            if (k != 1 && k != 0xFFFFFFFFu) { ph_fail = 1; continue; }
            if (k == 0xFFFFFFFFu) neg = 1;
            if (p < 0) p = q; else if (p != q) ph_fail = 1;
            ns++; }
        int kk = ns + ((nk || y->cv || neg) ? 1 : 0); int cb = ceil_log2(kk); if (cb < 1) cb = 1;
        ph_state += cb; if (p) ph_state += cb; ph_nlin++; break; }
    case O_ROTL: { int q = ph_rec(y->a, S); p = q < 0 ? -1 : (q + y->k) & 31; break; }
    case O_NOT: p = ph_rec(y->a, S); break;
    case O_AND: case O_OR: case O_XOR: case O_MUX: { int ch[3] = {y->a, y->b, y->c}; int m = y->op == O_MUX ? 3 : 2; p = -1;
        for (int i = 0; i < m; i++) { int q = ph_rec(ch[i], S); if (q < 0) continue; if (p < 0) p = q; else if (p != q) ph_fail = 1; } break; }
    default: ph_fail = 1;
    }
    PHS[n] = PHG; PHV[n] = p; return p;
}
/* gemeinsamer Test mehrerer Wurzeln; Rueckgabe Zustandsbits oder -1 */
static int phase_test(const int *roots, int nr, int S, M64 known) {
    if (!PHV) { PHV = malloc(4 * (size_t)MAXND); PHS = calloc(MAXND, 4); }
    PHG++; ph_state = 0; ph_fail = 0; ph_nlin = 0; ph_known = known;
    for (int i = 0; i < nr; i++) ph_rec(roots[i], S);
    return ph_fail ? -1 : ph_state;
}
/* ------------------------------------------------------------------------------------------------ Neutralitaet */
typedef struct { uint32_t cm; int ne; int ew[64], erot[64], epol[64]; int bad; } nn_t;
static void nn_add(nn_t *a, int w, int rot, int pol) {
    for (int i = 0; i < a->ne; i++) if (a->ew[i] == w && a->erot[i] == rot && a->epol[i] == pol) return;
    if (a->ne < 64) { a->ew[a->ne] = w; a->erot[a->ne] = rot; a->epol[a->ne] = pol; a->ne++; }
}
/* Maskenoperand klassifizieren: 1 = Konstante (*c = aktive Bits bei Polaritaet pol), 2 = Wort (*w, *pol2), 0 = unbrauchbar */
static int mask_operand(int m, int pol, uint32_t *c, int *w, int *pol2) {
    nd_t *y = &ND[m];
    if (y->op == O_CONST) { *c = pol ? y->cv : ~y->cv; return 1; }
    if (y->op == O_VAR) { *w = y->a; *pol2 = pol; return 2; }
    if (y->op == O_NOT && ND[y->a].op == O_VAR) { *w = ND[y->a].a; *pol2 = !pol; return 2; }
    *w = -1; *pol2 = pol; return 2;   /* sonstiges bekanntes Wort: Zufallsmaske (16 Bit erwartet) */
}
static void nn_walk(int n, int X, int mk, uint32_t mc, int mw, int mp, int rot, nn_t *acc) {
    nd_t *y = &ND[n];
    if (!(y->vars >> X & 1) || acc->bad) return;
    switch (y->op) {
    case O_VAR: if (!mk) { acc->bad = 1; return; }
        if (mk == 1) acc->cm |= rl32(mc, 32 - rot); else nn_add(acc, mw, rot, mp); return;
    case O_ROTL: nn_walk(y->a, X, mk, mc, mw, mp, (rot + y->k) & 31, acc); return;
    case O_NOT: nn_walk(y->a, X, mk, mc, mw, mp, rot, acc); return;
    case O_XOR: nn_walk(y->a, X, mk, mc, mw, mp, rot, acc); nn_walk(y->b, X, mk, mc, mw, mp, rot, acc); return;
    case O_LIN: if (mk) { acc->bad = 1; return; }
        for (int i = 0; i < y->nt; i++) nn_walk(TNO[y->t0 + i], X, 0, 0, 0, 0, 0, acc); return;
    case O_AND: case O_OR: case O_MUX: {
        int xs, xa, xb, s = -1, a, b;
        if (y->op == O_MUX) { s = y->a; a = y->b; b = y->c; xs = ND[s].vars >> X & 1; }
        else { a = y->a; b = y->b; xs = 0; }
        xa = ND[a].vars >> X & 1; xb = ND[b].vars >> X & 1;
        if (mk) {   /* schon maskiert: aeussere Maske gilt weiter (konservativ) */
            if (y->op == O_MUX) nn_walk(s, X, mk, mc, mw, mp, rot, acc);
            nn_walk(a, X, mk, mc, mw, mp, rot, acc); nn_walk(b, X, mk, mc, mw, mp, rot, acc); return; }
        uint32_t c = 0; int w = -1, pol2 = 0, kind = 0; int into = -1;
        if (y->op == O_MUX) {
            if (!xs && xa && !xb) { kind = mask_operand(s, 1, &c, &w, &pol2); into = a; }
            else if (!xs && !xa && xb) { kind = mask_operand(s, 0, &c, &w, &pol2); into = b; }
            else if (xs && !xa && !xb && ND[a].op == O_CONST && ND[b].op == O_CONST) { kind = 1; c = ND[a].cv ^ ND[b].cv; into = s; }
        } else if (y->op == O_AND) {
            if (xa && !xb) { kind = mask_operand(b, 1, &c, &w, &pol2); into = a; } else if (!xa && xb) { kind = mask_operand(a, 1, &c, &w, &pol2); into = b; }
        } else {
            if (xa && !xb) { kind = mask_operand(b, 0, &c, &w, &pol2); into = a; } else if (!xa && xb) { kind = mask_operand(a, 0, &c, &w, &pol2); into = b; }
        }
        if (kind && into >= 0) { nn_walk(into, X, kind, c, w, pol2, 0, acc); return; }
        if (y->op == O_MUX) nn_walk(s, X, 0, 0, 0, 0, 0, acc);
        nn_walk(a, X, 0, 0, 0, 0, 0, acc); nn_walk(b, X, 0, 0, 0, 0, 0, acc); return; }
    }
}
static int NCZ = 5;   /* Kippbits je NC-Wort (vom Modell je Entwurf gewaehlt) */
static double nn_count(const nn_t *a, int z) {   /* erwartete Zahl nicht-neutraler Bits */
    double s = 0;
    for (int j = 0; j < 32; j++) { if (a->cm >> j & 1) { s += 1; continue; }
        double pn = 1;
        for (int e = 0; e < a->ne; e++) { int w = a->ew[e]; double act;
            if (w < 0 || typ[w] == V) act = 16;
            else if (typ[w] == NC1) act = a->epol[e] ? 32 - z : z;
            else if (typ[w] == NC0) act = a->epol[e] ? z : 32 - z;
            else act = 16;
            pn *= 1 - act / 32.0; }
        s += 1 - pn; }
    return s;
}
/* ------------------------------------------------------------------------------------------------ Lenkanalyse */
typedef struct {
    int kS, S, X, ES, Xe, start;
    int nch, cidx[8], cexpr[8]; uint32_t ckeep[8]; int ckb[8], ckv[8]; double csb[8];
    int state; double s; nn_t nn;
    M64 dep, need, units, chk;
} lev_t;
static int LEV2 = 1; static int MUXWORK = 1;   /* Mux-Bits als Rate-Arbeit in der Stufe (1) statt globaler Ausbeuteverlust (0) */
typedef struct {
    int ok; int S, X, ES;              /* ES = Gleichungsindex (C_{16+ES}), -1: S = X direkt */
    int nsteer, seq[8], sbits[8], kbits[8], kvar[8];
    int state; double n, s; int z;
    double F, Fl, Y; int C;
    double lO, lS, lL, cost; double cO, cS;
    int npre; M64 preunits; M64 late;
    nn_t nn;
    int xe, ncond, cexpr[8]; uint32_t ckeep[8];   /* DP-Wurzeln fuer dptest */
    int lev2; double n2, lM, lS2, Fm; lev_t L2;
} st_t;
static double lg2add(double a, double b) { double m = a > b ? a : b; return m + log2(pow(2, a - m) + pow(2, b - m)); }
static double lchoose(int n, int k) { double s = 0; for (int i = 0; i < k; i++) s += log2((double)(n - i) / (i + 1)); return s; }
/* maskiertes Atom einer Pruefung: alle Nach-S-Register (post) in genau einem MUX/AND/OR mit konstanter Maske */
static int find_masked(int n, M64 post, int *best) {
    nd_t *y = &ND[n];
    if (!(y->vars & post)) return 0;
    if ((y->op == O_MUX || y->op == O_AND || y->op == O_OR) && ((y->vars & post) == post)) {
        int good = 0;
        if (y->op == O_MUX) { int s = y->a, a = y->b, b = y->c;
            if ((ND[s].vars & post) && !(ND[a].vars & post) && !(ND[b].vars & post)) good = 1;   /* Maske a^b konstant oder datenabhaengig */
            if (!(ND[s].vars & post) && ND[s].op == O_CONST && (((ND[a].vars & post) != 0) ^ ((ND[b].vars & post) != 0))) good = 1; }
        else { int a = y->a, b = y->b; if ((((ND[a].vars & post) != 0) ^ ((ND[b].vars & post) != 0)) && (ND[a].op == O_CONST || ND[b].op == O_CONST)) good = 1; }
        if (good) { *best = n; return 1; } }
    switch (y->op) {
    case O_LIN: for (int i = 0; i < y->nt; i++) if (find_masked(TNO[y->t0 + i], post, best)) return 1; return 0;
    case O_ROTL: case O_NOT: return find_masked(y->a, post, best);
    case O_AND: case O_OR: case O_XOR: return find_masked(y->a, post, best) || find_masked(y->b, post, best);
    case O_MUX: return find_masked(y->a, post, best) || find_masked(y->b, post, best) || find_masked(y->c, post, best);
    }
    return 0;
}
/* Bedingung (Ausdruck mit Maske) fuer den gelenkten Teil eines maskierten Atoms M = Mexpr: liefert XOR(Mexpr, Mbekannt),
   *keep = Bits ausserhalb der Nach-S-Maske, *kb = Maskenbreite */
static double MC_SB;   /* gelenkte Bits (Erwartung bei datenabhaengiger Maske) */
static int masked_cond(int M, int Mexpr, M64 post, uint32_t *keep, int *kb) {
    nd_t *y = &ND[M]; int known = -1; uint32_t pm = 0;
    if (y->op == O_MUX) { int s = y->a, a = y->b, b = y->c;
        if ((ND[s].vars & post) && !(ND[a].op == O_CONST && ND[b].op == O_CONST)) {   /* Maske a^b bekannt, aber datenabhaengig */
            *keep = 0xFFFFFFFFu; *kb = 16; MC_SB = 16; return d_and(d_xor(Mexpr, a), d_not(d_xor(a, b))); }
        if (ND[s].vars & post) { pm = ND[a].cv ^ ND[b].cv; known = a; }
        else if (ND[a].vars & post) { pm = ND[s].cv; known = b; }
        else { pm = ~ND[s].cv; known = a; } }
    else if (y->op == O_AND) { int a = y->a, b = y->b; int cst = ND[a].op == O_CONST ? a : b; pm = ND[cst].cv; known = d_const(0); }
    else { int a = y->a, b = y->b; int cst = ND[a].op == O_CONST ? a : b; pm = ~ND[cst].cv; known = d_const(0xFFFFFFFFu); }
    *keep = ~pm; *kb = __builtin_popcount(pm); MC_SB = 32 - *kb;
    return d_xor(Mexpr, known);
}
static int REAL_S_TRACE = 0;
/* Kosten eines Plans mit einer Lenkkonfiguration (kS = Einheit im Vorwaertsplan, Xv = Quellwort) */
/* Plan-Vorberechnung (Vorwaertsordnung) */
static int NU_, FU_[NEQ]; static M64 EXT_[NEQ], PIV_[NEQ]; static const plan_t *CURP_;
static void plan_prep(const plan_t *P) {
    NU_ = P->nu; CURP_ = P; for (int k = 0; k < NU_; k++) FU_[k] = NU_ - 1 - k;
    for (int k = 0; k < NU_; k++) { const unit_t *u = &P->u[FU_[k]]; M64 x = 0; for (int i = 0; i < NE; i++) if (u->eqs >> i & 1) x |= E[i].vars; PIV_[k] = u->piv; EXT_[k] = x & ~u->piv; }
}
/* Vorwaertssubstitution: Nach-S-Register, die Einzelpivots sind, durch ihren Ausdruck ersetzen (rekursiv); -1 bei Block/Fehler */
static int FWDSUB = 1;
static int fwd_subst(int e, M64 post) {
    for (int guard = 0; guard < 24; guard++) {
        M64 pv = ND[e].vars & post; if (!pv) return e;
        int v = 63 - __builtin_clzll(pv); int k = -1;
        for (int q = 0; q < NU_; q++) if (PIV_[q] == (1ull << v)) { k = q; break; }
        if (k < 0) return -1;
        int eq = -1; for (int i = 0; i < NE; i++) if (0) {}
        { const unit_t *u = &CURP_->u[FU_[k]]; if (__builtin_popcountll(u->eqs) != 1) return -1; eq = __builtin_ctzll(u->eqs); }
        int ve = isolate(RES[eq], d_var(v)); if (ve < 0) return -1;
        e = d_subst(e, v, ve);
        if (NND > MAXND - 4096) return -1;
    }
    return -1;
}
/* Analyse einer Lenkebene: Lenkwort S (Pivot der Einheit kS; kS=-1: S = X), Quellwort X, bereits gelenkte Pruefungen usedchk */
static int level_eval(const plan_t *P, int kS, int Xv, M64 usedchk, lev_t *L) {
    int nu = NU_; int S, ES, Xe;
    if (kS >= 0) { const unit_t *u = &P->u[FU_[kS]]; if (__builtin_popcountll(u->eqs) != 1) return 0;
        ES = __builtin_ctzll(u->eqs); S = __builtin_ctzll(u->piv);
        if (!(ND[RES[ES]].vars >> Xv & 1)) return 0;
        if (d_occ(RES[ES], S) != 1) return 0;
        Xe = isolate(RES[ES], d_var(Xv)); if (Xe < 0 || (ND[Xe].vars >> Xv & 1)) return 0;
        if (!(ND[Xe].vars >> S & 1)) return 0;
    } else { ES = -1; S = Xv; Xe = d_var(Xv); }
    M64 depS = 1ull << S; int start = kS >= 0 ? kS + 1 : 0;
    for (int k = start; k < nu; k++) if (EXT_[k] & depS) depS |= PIV_[k];
    if (kS >= 0) {   /* X = h(S): Einheiten mit UNmaskiertem X (auch vor kS in der Vorwaertsordnung) liegen nach der DP */
        int ch = 1; while (ch) { ch = 0; for (int k = 0; k < nu; k++) { if (k == kS || (PIV_[k] & depS)) continue;
                int dep = (EXT_[k] & depS) != 0;
                if (!dep && (EXT_[k] >> Xv & 1)) { const unit_t *u = &P->u[FU_[k]]; nn_t t; memset(&t, 0, sizeof t);
                    for (int i = 0; i < NE; i++) if (u->eqs >> i & 1) nn_walk(RES[i], Xv, 0, 0, 0, 0, 0, &t); dep = t.bad; }
                if (dep) { depS |= PIV_[k]; ch = 1; } } } }
    M64 notS = ~depS;
    int roots[16]; int nr = 0; roots[nr++] = Xe;
    int cand[16], ncand = 0; int cexpr[16]; uint32_t ckeep[16]; int ckb[16], ckv[16]; double csb[16];
    for (int i = 0; i < NE; i++) if ((P->checks >> i & 1) && !(usedchk >> i & 1)) {
        M64 vs = ND[RES[i]].vars; if (!(vs >> S & 1) && !(vs >> Xv & 1) && !(vs & depS)) { if (!usedchk) return 0; continue; }
        int base = kS >= 0 ? d_subst(RES[i], Xv, Xe) : RES[i];
        M64 post = ND[base].vars & depS & ~(1ull << S);
        if (!post) { if (!(ND[base].vars >> S & 1)) continue; cand[ncand] = i; cexpr[ncand] = base; ckeep[ncand] = 0xFFFFFFFFu; ckb[ncand] = 0; ckv[ncand] = -1; csb[ncand] = 32; ncand++; continue; }
        if (FWDSUB) { int fe = fwd_subst(base, post & ~(1ull << S)); if (fe >= 0 && kS >= 0 && (ND[fe].vars >> Xv & 1)) fe = d_subst(fe, Xv, Xe);
            if (fe >= 0 && (ND[fe].vars >> S & 1) && !(ND[fe].vars & depS & ~(1ull << S))) {
                int tr[2] = {Xe, fe}; M64 kn = notS & ~(1ull << Xv); int st = phase_test(tr, 2, S, kn);
                if (st >= 0 && st <= SMAX) { cand[ncand] = i; cexpr[ncand] = fe; ckeep[ncand] = 0xFFFFFFFFu; ckb[ncand] = 0; ckv[ncand] = -1; csb[ncand] = 32; ncand++; continue; } } }
        int M = -1; if (!find_masked(base, post, &M)) continue;
        int Me = isolate(base, M); if (Me < 0 || (ND[Me].vars & post) || !(ND[Me].vars >> S & 1)) continue;
        uint32_t keep; int kb; int ce = masked_cond(M, Me, post, &keep, &kb);
        if (FWDSUB) {   /* (K)-Teil: Nach-S-Variable des Atoms per Vorwaertssubstitution in die DP holen */
            int fM = fwd_subst(M, post & ~(1ull << S)); if (fM >= 0 && kS >= 0 && (ND[fM].vars >> Xv & 1)) fM = d_subst(fM, Xv, Xe);
            if (fM >= 0 && !(ND[fM].vars & depS & ~(1ull << S))) { int full = d_xor(fM, Me);
                int tr[2] = {Xe, full}; M64 kn = notS & ~(1ull << Xv); int st = phase_test(tr, 2, S, kn);
                if (st >= 0 && st <= SMAX) { cand[ncand] = i; cexpr[ncand] = full; ckeep[ncand] = 0xFFFFFFFFu; ckb[ncand] = 0; ckv[ncand] = -1; csb[ncand] = 32; ncand++; continue; } } }
        cand[ncand] = i; cexpr[ncand] = ce; ckeep[ncand] = keep; ckb[ncand] = kb; ckv[ncand] = __builtin_ctzll(post); csb[ncand] = MC_SB; ncand++;
    }
    int chosen[16], nch = 0; int state = -1;
    {   M64 kn = notS & ~(1ull << Xv); state = phase_test(roots, nr, S, kn); if (state < 0 || state > SMAX) return 0; }
    for (int c = 0; c < ncand; c++) { roots[nr] = cexpr[c]; M64 kn = notS & ~(1ull << Xv);
        int st = phase_test(roots, nr + 1, S, kn); if (st >= 0 && st <= SMAX) { chosen[nch++] = c; nr++; state = st; } }
    M64 dpk = 0; for (int r = 0; r < nr; r++) dpk |= ND[roots[r]].vars; dpk &= ~(1ull << S); dpk &= ~(1ull << Xv);
    if (dpk & depS) return 0;
    M64 need = dpk, units = 0; int changed = 1;
    while (changed) { changed = 0; for (int k = 0; k < nu; k++) if (!(units >> k & 1) && (PIV_[k] & need)) { units |= 1ull << k; need |= EXT_[k]; changed = 1; } }
    if (kS >= 0 && (units >> kS & 1)) return 0;
    if (need & depS) return 0;
    nn_t nn; memset(&nn, 0, sizeof nn);
    if (kS >= 0) { for (int k = 0; k < nu; k++) if (units >> k & 1) { const unit_t *u = &P->u[FU_[k]];
            if (u->piv >> Xv & 1) return 0;
            for (int i = 0; i < NE; i++) if (u->eqs >> i & 1) nn_walk(RES[i], Xv, 0, 0, 0, 0, 0, &nn); } }
    else { for (int k = 0; k < nu; k++) if ((units >> k & 1) && (EXT_[k] >> Xv & 1)) return 0; }
    if (nn.bad) return 0;
    memset(L, 0, sizeof *L);
    L->kS = kS; L->S = S; L->X = Xv; L->ES = ES; L->Xe = Xe; L->start = start; L->state = state; L->nn = nn;
    L->dep = depS; L->need = need; L->units = units; L->nch = nch; L->s = 0; L->chk = 0;
    for (int c = 0; c < nch; c++) { int cc = chosen[c]; L->cidx[c] = cand[cc]; L->cexpr[c] = cexpr[cc]; L->ckeep[c] = ckeep[cc]; L->ckb[c] = ckb[cc]; L->ckv[c] = ckv[cc];
        L->s += csb[cc]; L->csb[c] = csb[cc]; L->chk |= 1ull << cand[cc]; }
    return 1;
}
/* Nach-S-Arbeit je S (Einheiten ab start, Filter sobald alle Register bekannt; gelenkte Pruefungen nur mit (K)-Teil) */
static double post_work(const plan_t *P, int start, M64 dep, const lev_t *La, const lev_t *Lb) {
    double wS = 1, cnt = 1; M64 knownv = ~dep; int kd[2][8] = {{0}}; M64 cdone = 0; M64 st = (La ? La->chk : 0) | (Lb ? Lb->chk : 0);
    for (int k = 0; k < NU_; k++) { const unit_t *u = &P->u[FU_[k]]; if (!(PIV_[k] & dep)) continue; (void)start;
        double uc = __builtin_popcountll(u->eqs) == 1 && u->noise <= 1 ? 1 : u->noise * 0.25 * __builtin_popcountll(u->eqs);
        if (MUXWORK && u->bits > 0) uc *= pow(2, u->bits);
        wS += cnt * uc; knownv |= PIV_[k];
        for (int l = 0; l < 2; l++) { const lev_t *L = l ? Lb : La; if (!L) continue;
            for (int c = 0; c < L->nch; c++) if (!kd[l][c] && L->ckb[c] && L->ckv[c] >= 0 && (knownv >> L->ckv[c] & 1)) { kd[l][c] = 1; cnt *= pow(2, -L->ckb[c]); } }
        for (int i = 0; i < NE; i++) if ((P->checks >> i & 1) && !(cdone >> i & 1) && !(st >> i & 1)) {
            if ((E[i].vars & ~knownv) == 0) { cnt *= pow(2, -32); cdone |= 1ull << i; } }
        if (cnt < 1e-30) break; }
    return wS;
}
static double LCH[33]; static int lch_init = 0;
static double fbits(int w, int z) { return (typ[w] == NC1 || typ[w] == NC0) ? LCH[z] : 32; }
static void steer_eval(const plan_t *P, int kS, int Xv, st_t *R) {
    memset(R, 0, sizeof *R); R->ok = 0;
    if (!lch_init) { for (int z = 0; z <= 32; z++) LCH[z] = lchoose(32, z); lch_init = 1; }
    lev_t L1; if (!level_eval(P, kS, Xv, 0, &L1)) return;
    if (!L1.nch) return;   /* Ebene ohne gelenkte Pruefung ist keine Lenkung */
    int nu = NU_;
    M64 fw = P->freew & ~(1ull << Xv); M64 late = fw & ~L1.need;
    int C = 32 * __builtin_popcountll(P->checks);
    double Y = 0; for (int k = 0; k < nu; k++) Y += P->u[k].bits;
    double preW = 0; for (int k = 0; k < nu; k++) if (L1.units >> k & 1) preW += MUXWORK ? pow(2, P->u[FU_[k]].bits) : 1;
    if (MUXWORK) Y = 0;
    double sbits = L1.s; int state = L1.state;
    int nnc = 0; for (int w = 0; w < 64; w++) if ((fw >> w & 1) && (typ[w] == NC1 || typ[w] == NC0)) nnc++;
    double best = 1e18; st_t bestR; memset(&bestR, 0, sizeof bestR);
    double wS = post_work(P, L1.start, L1.dep, &L1, 0);
    double cO = 2 + preW + 2 + (state > 6 ? pow(2, state - 6) : 0);
    for (int z = 1; z <= 16; z++) {
        if (ZFIX && z != ZFIX) continue;
        double F = 32, Fl = 0; for (int w = 0; w < 64; w++) if (fw >> w & 1) { double f = fbits(w, z); F += f; if (late >> w & 1) Fl += f; }
        if (F - C - Y < MARGIN) { if (!nnc) break; continue; }
        double n = kS >= 0 ? 32 - nn_count(&L1.nn, z) : 32;
        double lO = C + Y - n - Fl, lS = C + Y - sbits - Fl, lL = C + Y - sbits;
        if (lO < 0) lO = 0; if (lS < 0) lS = 0;
        double cost = lO + log2(cO);
        cost = lg2add(cost, lS + log2(wS));
        if (Fl > 0) cost = lg2add(cost, lL + log2(1 + 0.5 * wS));
        if (cost < best) { best = cost; bestR.z = z; bestR.n = n; bestR.F = F; bestR.Fl = Fl; bestR.lO = lO; bestR.lS = lS; bestR.lL = Fl > 0 ? lL : -1;
            bestR.cO = log2(cO); bestR.cS = log2(wS); bestR.cost = cost; bestR.lev2 = 0; }
        if (!nnc) break;
    }
    /* zweite Lenkebene: spaetes Wort X2 lenkt weitere Pruefungen */
    if (LEV2 && (P->checks & ~L1.chk) && late) {
        M64 lw = late;
        while (lw) { int X2 = __builtin_ctzll(lw); lw &= lw - 1; if (typ[X2] != V) continue;
            for (int kS2 = -1; kS2 < nu; kS2++) {
                if (kS2 >= 0) { const unit_t *u = &P->u[FU_[kS2]]; if (__builtin_popcountll(u->eqs) != 1) continue; if (!(E[__builtin_ctzll(u->eqs)].vars >> X2 & 1)) continue; }
                lev_t L2; if (!level_eval(P, kS2, X2, L1.chk, &L2)) continue;
                if (!L2.nch) continue;
                if ((L2.dep & L1.need) || (L2.dep >> L1.S & 1) || (L1.need >> X2 & 1)) continue;
                M64 fw2 = fw & ~(1ull << X2);
                M64 mid = fw2 & L2.need & ~L1.need, post = fw2 & ~L1.need & ~L2.need;
                double s2 = L2.s; int st2 = L2.state;
                double wS2 = post_work(P, L2.start, L2.dep | L1.dep, &L1, &L2);
                double cS1 = 1 + __builtin_popcountll(L2.units & ~L1.units);
                double cM = 2 + (st2 > 6 ? pow(2, st2 - 6) : 0);
                for (int z = 1; z <= 16; z++) {
                    if (ZFIX && z != ZFIX) continue;
                    double F = 64, Fm = 0, Fp = 0; for (int w = 0; w < 64; w++) if (fw2 >> w & 1) { double f = fbits(w, z); F += f; if (mid >> w & 1) Fm += f; if (post >> w & 1) Fp += f; }
                    if (F - C - Y < MARGIN) { if (!nnc) break; continue; }
                    double n1 = kS >= 0 ? 32 - nn_count(&L1.nn, z) : 32, n2 = kS2 >= 0 ? 32 - nn_count(&L2.nn, z) : 32;
                    double lO = C + Y - n1 - Fm - n2 - Fp, lS1 = C + Y - sbits - Fm - n2 - Fp, lM = C + Y - sbits - n2 - Fp, lS2 = C + Y - sbits - s2 - Fp, lP = C + Y - sbits - s2;
                    if (lO < 0) lO = 0; if (lS1 < 0) lS1 = 0; if (lM < 0) lM = 0; if (lS2 < 0) lS2 = 0; if (lP < 0) lP = 0;
                    double cost = lO + log2(cO);
                    cost = lg2add(cost, lS1 + log2(cS1));
                    cost = lg2add(cost, lM + log2(cM));
                    cost = lg2add(cost, lS2 + log2(wS2));
                    if (Fp > 0) cost = lg2add(cost, lP + log2(1 + 0.5 * wS2));
                    if (cost < best - 1e-9) { best = cost; bestR.z = z; bestR.n = n1; bestR.F = F; bestR.Fl = Fp; bestR.lO = lO; bestR.lS = lS1; bestR.lL = Fp > 0 ? lP : -1;
                        bestR.cO = log2(cO); bestR.cS = log2(wS2); bestR.cost = cost; bestR.lev2 = 1; bestR.L2 = L2; bestR.n2 = n2; bestR.lM = lM; bestR.lS2 = lS2; bestR.Fm = Fm; }
                    if (!nnc) break;
                }
            }
        }
    }
    if (best > 1e17) return;
    *R = bestR; R->ok = 1; R->S = L1.S; R->X = Xv; R->ES = L1.ES; R->state = state; R->s = sbits; R->C = C; R->Y = Y;
    R->nsteer = L1.nch; for (int c = 0; c < L1.nch; c++) { R->seq[c] = L1.cidx[c]; R->sbits[c] = (int)L1.csb[c]; R->kbits[c] = L1.ckb[c]; R->kvar[c] = L1.ckv[c]; }
    R->npre = __builtin_popcountll(L1.units); R->preunits = L1.units; R->late = late; R->nn = L1.nn;
    R->xe = L1.Xe; R->ncond = L1.nch; for (int c = 0; c < L1.nch; c++) { R->cexpr[c] = L1.cexpr[c]; R->ckeep[c] = L1.ckeep[c]; }
}
/* beste Lenkkonfiguration eines Plans */
static void steer_best(const plan_t *P, st_t *B) {
    memset(B, 0, sizeof *B); B->cost = 1e18;
    plan_prep(P);
    int nu = P->nu;
    for (int kS = -1; kS < nu; kS++) {
        M64 cands = P->freew;
        while (cands) { int Xv = __builtin_ctzll(cands); cands &= cands - 1; if (typ[Xv] != V) continue;
            st_t R; steer_eval(P, kS, Xv, &R); if (R.ok && R.cost < B->cost) *B = R; }
    }
}
/* ------------------------------------------------------------------------------------------------ Planwahl */
typedef struct { plan_t P; st_t St; double word, bit, cost; int dof; } eval_t;
static long g_evals2;
static double evaluate(eval_t *out) {
    build(); if (g_cycle) return -1;
    NOPIV = 0; for (int v = 0; v < 64; v++) if (typ[v] == NC1 || typ[v] == NC0) NOPIV |= 1ull << v;
    if (NND > MAXND / 2 || NTM > MAXTM / 2) dag_reset(); build_dags(); if (g_dcycle) return -1;
    VARS = 0; for (int i = 0; i < NE; i++) VARS |= E[i].vars;
    int dof = __builtin_popcountll(VARS) - NE; out->dof = dof;
    if (dof < MINDOF) return -1;
    double bc = 1e18; plan_t P;
    for (int c = 0; c <= CMAX && c <= NE; c++) { int idx[8]; for (int i = 0; i < c; i++) idx[i] = i; int more = 1;
        while (more) { M64 ch = 0; for (int i = 0; i < c; i++) ch |= 1ull << idx[i];
            g_evals2++;
            if (peel(ch, &P)) { plan_cost(ch, &P); P.dof = dof; double wc = P.cost; st_t St; St.ok = 0; St.cost = 1e18;
                if (!NOSTEER) steer_best(&P, &St);
                double tot = St.ok && St.cost < wc ? St.cost : wc;
                if (tot < bc) { bc = tot; out->P = P; out->St = St; out->word = wc; out->bit = St.ok ? St.cost : 1e18; out->cost = tot; } }
            more = c == 0 ? 0 : next_comb(idx, c, NE); } }
    return bc < 1e17 ? bc : -1;
}
static void print_steer(const st_t *S) {
    if (!S->ok) { printf("  Lenkung: keine\n"); return; }
    printf("  Lenkung: S=Q%d", S->S - 4); if (S->ES >= 0) printf(" aus C%d, Quelle X=Q%d", 16 + S->ES, S->X - 4); else printf(" (S = X direkt)");
    printf(", Zustand %d Bit, z=%d, neutral n=%.1f, gelenkt s=%.0f, Pruefbits C=%d, Ausbeuteverlust Y=%.1f\n", S->state, S->z, S->n, S->s, S->C, S->Y);
    printf("   gelenkte Pruefungen:"); for (int c = 0; c < S->nsteer; c++) { printf(" C%d(%d Bit", 16 + S->seq[c], S->sbits[c]); if (S->kbits[c]) printf(", (K) %d Bit an Q%d", S->kbits[c], S->kvar[c] - 4); printf(")"); }
    printf("\n   Freiheit F=%.1f (spaet %.1f); Vor-S-Einheiten %d; nicht-neutral: konst %d Bit + %d Wortmasken:", S->F, S->Fl, S->npre, __builtin_popcount(S->nn.cm), S->nn.ne);
    for (int e = 0; e < S->nn.ne; e++) { if (S->nn.ew[e] >= 0) printf(" Q%d", S->nn.ew[e] - 4); else printf(" ?"); printf("[aktiv bei %d, rot %d]", S->nn.epol[e], S->nn.erot[e]); }
    if (S->lev2) { const lev_t *L = &S->L2; printf("\n  Ebene 2: S2=Q%d", L->S - 4); if (L->ES >= 0) printf(" aus C%d, Quelle X2=Q%d", 16 + L->ES, L->X - 4); else printf(" (S2 = X2 direkt)");
        printf(", Zustand %d Bit, neutral n2=%.1f, gelenkt s2=%.0f, Mitte F=%.1f:", L->state, S->n2, L->s, S->Fm);
        for (int c = 0; c < L->nch; c++) { printf(" C%d(%d Bit", 16 + L->cidx[c], (int)L->csb[c]); if (L->ckb[c]) printf(", (K) %d Bit an Q%d", L->ckb[c], L->ckv[c] - 4); printf(")"); }
        printf("\n   je Loesung log2: Aussenlaeufe %.1f (x2^%.1f), S1 %.1f, DP2-Laeufe %.1f, S2 %.1f (x2^%.1f)", S->lO, S->cO, S->lS, S->lM, S->lS2, S->cS); }
    else printf("\n   je Loesung log2: Aussenlaeufe %.1f (x2^%.1f), gelenkte S %.1f (x2^%.1f)", S->lO, S->cO, S->lS, S->cS);
    if (S->lL >= 0) printf(", (S,spaet) %.1f", S->lL);
    printf(" -> Modellkosten 2^%.1f einfache Schritte\n", S->cost);
}
static void print_cfg2(void) { for (int q = 0; q < NS - 4; q++) if (typ[IDX(q)] != V) { if (typ[IDX(q)] == XE) printf(" Q%d=XE%d", q, xal[IDX(q)] ); else printf(" Q%d=%s", q, TN[typ[IDX(q)]]); } }
static void print_eval(const eval_t *ev) {
    printf("  Wortmodell 2^%.1f | Bitmodell 2^%.1f\n", ev->word, ev->bit);
    print_plan(&ev->P); print_steer(&ev->St);
}
/* ------------------------------------------------------------------------------------------------ Bloecke mod 2^32-1 */
static const uint64_t NM = 0xFFFFFFFFull;
static uint64_t fm(uint64_t x) { x = (x & NM) + (x >> 32); x = (x & NM) + (x >> 32); return x == NM ? 0 : x; }
static uint64_t mm(uint64_t a, uint64_t b) { return fm(a * b); }            /* a,b < 2^32 */
static uint64_t am(uint64_t a, uint64_t b) { return fm(a + b); }
static uint64_t negm(uint64_t a) { return a ? NM - a : 0; }
static uint64_t k2m(uint32_t k) { int32_t sk = (int32_t)k; return sk >= 0 ? fm((uint64_t)sk) : negm(fm((uint64_t)(-(int64_t)sk))); }
typedef struct { int na; int at[128]; uint64_t co[128]; uint64_t cst; } lf_t;
static void lf_add(lf_t *f, int a, uint64_t c) { for (int i = 0; i < f->na; i++) if (f->at[i] == a) { f->co[i] = am(f->co[i], c); return; } if (f->na < 128) { f->at[f->na] = a; f->co[f->na] = c; f->na++; } }
static void lf_rec(int n, uint64_t mult, lf_t *f) {
    nd_t *y = &ND[n];
    switch (y->op) {
    case O_CONST: f->cst = am(f->cst, mm(mult, fm(y->cv))); return;
    case O_LIN: f->cst = am(f->cst, mm(mult, fm(y->cv))); for (int i = 0; i < y->nt; i++) lf_rec(TNO[y->t0 + i], mm(mult, k2m(TCO[y->t0 + i])), f); return;
    case O_ROTL: lf_rec(y->a, mm(mult, 1ull << y->k), f); return;
    case O_NOT: lf_rec(y->a, negm(mult), f); return;
    default: lf_add(f, n, mult); return;
    }
}
static uint64_t detm(uint64_t A[6][6], int n) {
    if (n == 1) return A[0][0];
    uint64_t d = 0;
    for (int c = 0; c < n; c++) { uint64_t M[6][6]; for (int i = 1; i < n; i++) { int cc = 0; for (int j = 0; j < n; j++) if (j != c) M[i - 1][cc++] = A[i][j]; }
        uint64_t t = mm(A[0][c], detm(M, n - 1)); d = (c & 1) ? am(d, negm(t)) : am(d, t); }
    return d;
}
static int64_t egcd64(int64_t a, int64_t b, int64_t *x, int64_t *y) { if (!b) { *x = 1; *y = 0; return a; } int64_t x1, y1; int64_t g = egcd64(b, a % b, &x1, &y1); *x = y1; *y = x1 - (a / b) * y1; return g; }
static uint64_t invm(uint64_t a, uint64_t *g) { int64_t x, y; int64_t gg = egcd64((int64_t)a, (int64_t)NM, &x, &y); *g = (uint64_t)gg; if (gg != 1) return 0; return x >= 0 ? fm((uint64_t)x) : negm(fm((uint64_t)(-x))); }
/* zyklische NAF-Gewichtung und Phasenspanne eines Koeffizienten (Summe von +-2^i mod 2^32-1) */
static void nafw(uint64_t c, int *w, int *span, int *pc) {
    *pc = __builtin_popcount((uint32_t)c);
    int best = 99, bspan = 32;
    for (int neg = 0; neg < 2; neg++) { uint64_t x = neg ? negm(c) : c; int dig[40] = {0};
        /* NAF von x (bis 33 Stellen), Stelle 32 -> Stelle 0 (2^32 = 1 mod N), wiederholen */
        for (int rep = 0; rep < 4; rep++) { memset(dig, 0, sizeof dig); int64_t v = (int64_t)x; int i = 0;
            while (v && i < 40) { if (v & 1) { int d = 2 - (int)(v & 3); dig[i] = d; v -= d; } v >>= 1; i++; }
            if (!dig[32] && !dig[33]) break;
            int64_t t = 0; for (int k = 0; k < 32; k++) t += (int64_t)dig[k] << k; t += dig[32] + 2 * dig[33];
            while (t < 0) t += (int64_t)NM; x = (uint64_t)t % NM; }
        int ww = 0; uint32_t pos = 0; for (int k = 0; k < 32; k++) if (dig[k]) { ww++; pos |= 1u << k; }
        /* kleinster zyklischer Bogen, der alle Stellen enthaelt: 32 - groesste Luecke */
        int gap = 0; for (int st = 0; st < 32; st++) if (pos >> st & 1) { int g = 0; for (int k = 1; k < 32; k++) { if (pos >> ((st + k) & 31) & 1) break; g++; } if (g > gap) gap = g; }
        int sp = ww ? 32 - gap - 1 : 0;
        if (ww < best || (ww == best && sp < bspan)) { best = ww; bspan = sp; } }
    *w = best; *span = bspan;
}
/* Analyse eines Blocks: Unbekannte U, Gleichungen; Wurzel r; Koeffizienten aller Nicht-U-Atome in r */
typedef struct { int ok, bsize, nonlin, lamw, lamspan, invpc, invw, invspan, nsat, sw[8], ssp[8]; uint64_t lam; } kinfo_t;
static int LAMQUIET = 0; static kinfo_t KI;
static void lam_block(const unit_t *u, int root, int Svar) {
    int eq[6], ne = 0, un[6], nu2 = 0; for (int i = 0; i < NE; i++) if (u->eqs >> i & 1) eq[ne++] = i; for (int v = 0; v < 64; v++) if (u->piv >> v & 1) un[nu2++] = v;
    if (ne != nu2 || ne > 6) return;
    lf_t F[6]; uint64_t A[6][6]; int nonlin = 0;
    for (int i = 0; i < ne; i++) { memset(&F[i], 0, sizeof F[i]); lf_rec(RES[eq[i]], 1, &F[i]);
        for (int j = 0; j < ne; j++) { A[i][j] = 0; int vn = d_var(un[j]); for (int k = 0; k < F[i].na; k++) if (F[i].at[k] == vn) A[i][j] = F[i].co[k]; }
        for (int k = 0; k < F[i].na; k++) { int a = F[i].at[k]; if (ND[a].op != O_VAR) { for (int j = 0; j < ne; j++) if (ND[a].vars >> un[j] & 1) nonlin = 1; } } }
    uint64_t d = detm(A, ne); uint64_t g; uint64_t di = invm(d, &g);
    int w, sp, pc; nafw(d, &w, &sp, &pc);
    memset(&KI, 0, sizeof KI); KI.ok = 1; KI.bsize = ne; KI.nonlin = nonlin; KI.lam = d; KI.lamw = w; KI.lamspan = sp;
    if (!LAMQUIET) { printf("   Block {"); for (int i = 0; i < ne; i++) printf(" C%d", 16 + eq[i]); printf(" } -> {"); for (int j = 0; j < ne; j++) printf(" Q%d", un[j] - 4); printf(" }%s\n", nonlin ? " NICHTLINEAR (Mux mit Unbekannter)" : "");
        printf("    lam=det=%08llx (NAF-Terme %d, Spanne %d) ggT(lam,N)=%llu", (unsigned long long)d, w, sp, (unsigned long long)g); }
    if (di) { nafw(di, &w, &sp, &pc); KI.invpc = pc; KI.invw = w; KI.invspan = sp; if (!LAMQUIET) printf(" lam^-1=%08llx (Popcount %d, NAF-Terme %d, Spanne %d)", (unsigned long long)di, pc, w, sp); }
    else KI.invw = -1;
    if (!LAMQUIET) printf("\n");
    /* Wurzel: Cramer-Adjunkte Zeile */
    int rj = -1; for (int j = 0; j < ne; j++) if (un[j] == root) rj = j; if (rj < 0 || !di) return;
    uint64_t adj[6]; for (int i = 0; i < ne; i++) { uint64_t M[6][6]; int ri = 0; for (int a = 0; a < ne; a++) { if (a == i) continue; int cj = 0; for (int b = 0; b < ne; b++) { if (b == rj) continue; M[ri][cj++] = A[a][b]; } ri++; }
        uint64_t cf = ne > 1 ? detm(M, ne - 1) : 1; adj[i] = ((i + rj) & 1) ? negm(cf) : cf; }
    /* u_r = -lam^-1 * sum_i adj[i] * (Rest_i ohne U) */
    int at[256], nat = 0; uint64_t co[256];
    for (int i = 0; i < ne; i++) for (int k = 0; k < F[i].na; k++) { int a = F[i].at[k]; int isu = 0; for (int j = 0; j < ne; j++) if (a == d_var(un[j])) isu = 1; if (isu) continue;
        uint64_t c = negm(mm(di, mm(adj[i], F[i].co[k]))); int f = -1; for (int q = 0; q < nat; q++) if (at[q] == a) f = q; if (f < 0) { at[nat] = a; co[nat] = c; nat++; } else co[f] = am(co[f], c); }
    if (!LAMQUIET) printf("    Q%d = sum Koeff * Atom (mod 2^32-1) + Rauschen; S-Atome (S=Q%d):\n", root - 4, Svar - 4);
    for (int q = 0; q < nat; q++) if (co[q] && (ND[at[q]].vars >> Svar & 1)) { nafw(co[q], &w, &sp, &pc);
        if (KI.nsat < 8) { KI.sw[KI.nsat] = w; KI.ssp[KI.nsat] = sp; KI.nsat++; }
        if (!LAMQUIET) { printf("     %08llx (Popcount %d, NAF-Terme %d, Spanne %d) * ", (unsigned long long)co[q], pc, w, sp); d_print(stdout, at[q], 0); printf("\n"); } }
}
/* ------------------------------------------------------------------------------------------------ Selbsttests */
static uint64_t trs = 1;
static uint32_t trnd(void) { trs = mix64(trs); return (uint32_t)trs; }
static int selftest(void) {
    int bad = 0;
    /* isolate: zufaellige Gleichungen, Loesung einsetzen */
    NS = 32; TGT[0] = trnd(); TGT[1] = trnd(); TGT[2] = trnd(); TGT[3] = trnd();
    long tried = 0, okc = 0;
    for (int rep = 0; rep < 400; rep++) {
        dag_reset(); init_types();
        int nb = 4 + trnd() % 10; for (int k = 0; k < nb; k++) { int r = trnd() % 28; int t = trnd() % 4; typ[IDX(r)] = t == 0 ? Z : t == 1 ? O : t == 2 ? TB : TF; }
        build_dags(); if (g_dcycle) continue;
        for (int e = 0; e < NRES; e++) { M64 vs = ND[RES[e]].vars; while (vs) { int v = __builtin_ctzll(vs); vs &= vs - 1; tried++;
            int x = isolate(RES[e], d_var(v)); if (x < 0) continue; okc++;
            for (int s = 0; s < 5; s++) { uint32_t Q[80]; for (int i = 0; i < 80; i++) Q[i] = trnd();
                uint32_t val = d_evalq(x, Q); Q[v] = val; if (d_evalq(RES[e], Q) != 0) { bad++; if (bad < 4) fprintf(stderr, "isolate falsch C%d Q%d\n", 16 + e, v - 4); } } } }
    }
    printf("selftest isolate: %ld Versuche, %ld aufloesbar, Fehler %d\n", tried, okc, bad);
    return bad;
}
/* ------------------------------------------------------------------------------------------------ main */
int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: qbit N show|cfg|anneal|lam ... | qbit selftest\n"); return 2; }
    if (!strcmp(argv[1], "selftest")) return selftest() ? 1 : 0;
    NS = atoi(argv[1]);
    if (getenv("CMAX")) CMAX = atoi(getenv("CMAX")); if (getenv("BMAX")) BMAX = atoi(getenv("BMAX"));
    if (getenv("SMAX")) SMAX = atoi(getenv("SMAX")); if (getenv("MARGIN")) MARGIN = atof(getenv("MARGIN"));
    if (getenv("NOSTEER")) NOSTEER = atoi(getenv("NOSTEER")); if (getenv("MINDOF")) MINDOF = atoi(getenv("MINDOF"));
    if (getenv("MITM")) MITM = atoi(getenv("MITM")); if (getenv("ZFIX")) ZFIX = atoi(getenv("ZFIX")); if (getenv("LEV2")) LEV2 = atoi(getenv("LEV2")); if (getenv("FWDSUB")) FWDSUB = atoi(getenv("FWDSUB"));
    if (getenv("MUXWORK")) MUXWORK = atoi(getenv("MUXWORK")); if (getenv("GUESS1")) GUESS1 = atof(getenv("GUESS1")); if (getenv("GUESS2")) GUESS2 = atof(getenv("GUESS2")); if (getenv("NCMUX")) NCMUX = atof(getenv("NCMUX"));
    uint32_t A = 0x40ae9f56, B = 0x7e4464d7, C = 0x21a7ad70, D = 0x701aafc2;   /* E138 n28-t00 (Benchmark-Ziel N32) */
    if (getenv("TGTS")) { unsigned a, b, c, d; if (sscanf(getenv("TGTS"), "%x %x %x %x", &a, &b, &c, &d) == 4) { A = a; B = b; C = c; D = d; } }
    TGT[0] = A; TGT[1] = D; TGT[2] = C; TGT[3] = B;
    dag_reset();
    if (!strcmp(argv[2], "show")) { init_types(); parse(argv[3]); build(); build_dags();
        for (int i = 0; i < NRES; i++) { printf("C%d: ", 16 + i); d_print(stdout, RES[i], 0); printf("\n"); } return 0; }
    if (!strcmp(argv[2], "cfg")) { init_types(); parse(argv[3]); eval_t ev; double c = evaluate(&ev);
        printf("cfg:"); print_cfg2(); printf("\n"); if (c < 0) printf("  kein Plan (dof=%d)\n", ev.dof); else print_eval(&ev); return 0; }
    if (!strcmp(argv[2], "anneal")) {
        long iters = atol(argv[3]); srand(atoi(argv[4])); double T = argc > 5 ? atof(argv[5]) : 6.0;
        init_types(); if (getenv("BASE")) parse(getenv("BASE"));
        static int held[80]; if (getenv("HOLD")) { char hb[1024]; strncpy(hb, getenv("HOLD"), 1023); hb[1023] = 0; parse(hb); for (char *t = strtok(hb, " "); t; t = strtok(NULL, " ")) { int q; if (sscanf(t, "Q%d=", &q) == 1) held[IDX(q)] = 1; } }
        int ntok = getenv("NTOK") ? atoi(getenv("NTOK")) : 7;   /* V Z O TB TF NC1 NC0 */
        static const int toks[7] = {V, Z, O, TB, TF, NC1, NC0};
        eval_t ev, bev; double cs = evaluate(&ev); if (cs < 0) cs = 1000 + 10.0 * (ev.dof < MINDOF ? MINDOF - ev.dof : 0); double bs = cs;
        printf("anneal start %.2f cfg:", cs); print_cfg2(); printf("\n"); fflush(stdout);
        long stall = getenv("STALL") ? atol(getenv("STALL")) : 4000; long lastimp = 0; int btyp[80]; memcpy(btyp, typ, sizeof btyp); int nrest = 0;
        for (long it = 0; it < iters; it++) { double temp = T * (1.0 - (double)it / iters) + 0.2;
            if (it - lastimp > stall) {   /* Neustart: bester Entwurf + 3 zufaellige Aenderungen */
                memcpy(typ, btyp, sizeof typ); for (int k = 0; k < 3; k++) { int r = rand() % (NS - 4); if (!held[IDX(r)]) typ[IDX(r)] = toks[rand() % ntok]; }
                cs = evaluate(&ev); if (cs < 0) cs = 1000; lastimp = it; nrest++; }
            int nm = (rand() % 3 == 0) ? 2 : 1; int rr[2], old[2]; int skip = 0;
            for (int m = 0; m < nm; m++) { int r = rand() % (NS - 4); rr[m] = r; old[m] = typ[IDX(r)]; if (held[IDX(r)]) { skip = 1; break; }
                int t = toks[rand() % ntok]; if (t == TF && typ[IDX(r + 1)] == TB) { skip = 1; break; } if (t == TB && r - 1 >= -4 && typ[IDX(r - 1)] == TF) { skip = 1; break; }
                typ[IDX(r)] = t; }
            if (skip) { for (int m = nm - 1; m >= 0; m--) typ[IDX(rr[m])] = old[m]; continue; }
            double ns = evaluate(&ev); if (ns < 0) ns = 1000 + 10.0 * (ev.dof < MINDOF ? MINDOF - ev.dof : 0);
            if (ns <= cs || exp((cs - ns) / temp) > (double)rand() / RAND_MAX) { cs = ns;
                if (ns < bs - 1e-9) { bs = ns; bev = ev; memcpy(btyp, typ, sizeof btyp); lastimp = it; printf("anneal it=%ld %.2f cfg:", it, bs); print_cfg2(); printf("\n"); print_eval(&bev); fflush(stdout); } }
            else { for (int m = nm - 1; m >= 0; m--) typ[IDX(rr[m])] = old[m]; } }
        printf("# Neustarts %d\n", nrest);
        printf("# anneal fertig best=%.2f evals=%ld\n", bs, g_evals2); return 0; }
    if (!strcmp(argv[2], "bench")) { int K = atoi(argv[4]); init_types(); parse(argv[3]); eval_t ev; double c = 0; clock_t t0 = clock();
        for (int k = 0; k < K; k++) c = evaluate(&ev);
        printf("bench %d Bewertungen %.3f ms je Bewertung, Kosten %.2f\n", K, 1000.0 * (clock() - t0) / CLOCKS_PER_SEC / K, c); return 0; }
    if (!strcmp(argv[2], "hop")) {   /* Becken-Huepfen: voller Abstieg (Einzelaenderungen, Seitwaertszuege) + Stoerung */
        double secs = atof(argv[3]); srand(atoi(argv[4])); int pert = argc > 5 ? atoi(argv[5]) : 4;
        int SIDEMAX = getenv("SIDEMAX") ? atoi(getenv("SIDEMAX")) : 4, TABU = getenv("TABU") ? atoi(getenv("TABU")) : 8;
        double EPSS = getenv("EPSS") ? atof(getenv("EPSS")) : 0.0;
        static const int toks[7] = {V, Z, O, TB, TF, NC1, NC0}; int nr = NS - 4;
        init_types(); if (getenv("BASE")) parse(getenv("BASE"));
        int cur[80], best[80]; memcpy(cur, typ, sizeof cur); memcpy(best, typ, sizeof best);
        eval_t ev, bev; double cb = evaluate(&ev); if (cb < 0) cb = 1000; double bb = cb; bev = ev;
        clock_t t0 = clock(); long nhop = 0, neval = 0;
        while ((double)(clock() - t0) / CLOCKS_PER_SEC < secs) {
            /* Abstieg */
            int side = 0; double cc; memcpy(typ, cur, sizeof typ); cc = evaluate(&ev); if (cc < 0) cc = 1000;
            int tabu[80]; memset(tabu, 0, sizeof tabu); int step = 0;
            for (;;) { double bn = 1e18; int br = -1, bt = -1, nties = 0; step++;
                for (int r = 0; r < nr; r++) for (int a = 0; a < 7; a++) { int t = toks[a]; if (t == cur[IDX(r)]) continue; if (tabu[r] > step) continue;
                    memcpy(typ, cur, sizeof typ); typ[IDX(r)] = t;
                    if (t == TF && typ[IDX(r + 1)] == TB) continue; if (t == TB && r >= 1 && typ[IDX(r - 1)] == TF) continue;
                    double c = evaluate(&ev); neval++; if (c < 0) c = 1000;
                    if (c < bn - 1e-9) { bn = c; br = r; bt = t; nties = 1; } else if (fabs(c - bn) < 1e-9) { nties++; if (rand() % nties == 0) { br = r; bt = t; } } }
                if (br < 0) break;
                if (bn < cc - 1e-9) { cur[IDX(br)] = bt; cc = bn; side = 0; memset(tabu, 0, sizeof tabu); }
                else if (bn - cc < EPSS + 1e-9 && side < SIDEMAX) { cur[IDX(br)] = bt; cc = bn; side++; tabu[br] = step + TABU; }
                else break; }
            nhop++;
            if (cc < bb - 1e-9) { bb = cc; memcpy(best, cur, sizeof best); memcpy(typ, best, sizeof typ); evaluate(&bev);
                printf("hop %ld t=%.0fs %.2f cfg:", nhop, (double)(clock() - t0) / CLOCKS_PER_SEC, bb); print_cfg2(); printf("\n"); print_eval(&bev); fflush(stdout); }
            /* Stoerung: vom Besten (2/3) oder vom aktuellen (1/3) */
            if (rand() % 3) memcpy(cur, best, sizeof cur);
            int m = 1 + rand() % pert; for (int k = 0; k < m; k++) { int r = rand() % nr; cur[IDX(r)] = toks[rand() % 7]; }
        }
        printf("# hop fertig best=%.2f huepfer=%ld bewertungen=%ld\n", bb, nhop, neval); return 0; }
    if (!strcmp(argv[2], "scan3")) {   /* alle Aenderungen an genau 3 Registern (Tokens V Z O TB TF NC1), geshardet */
        int shard = atoi(argv[4]), nshard = atoi(argv[5]); double thr = argc > 6 ? atof(argv[6]) : 1e9;
        static const int toks[6] = {V, Z, O, TB, TF, NC1};
        init_types(); parse(argv[3]); int base[80]; memcpy(base, typ, sizeof base); eval_t ev;
        int nr = NS - 4; long pos = 0, tested = 0; double best = 1e9;
        for (int r1 = 0; r1 < nr; r1++) for (int r2 = r1 + 1; r2 < nr; r2++) for (int r3 = r2 + 1; r3 < nr; r3++)
        for (int a = 0; a < 6; a++) for (int b = 0; b < 6; b++) for (int c = 0; c < 6; c++) {
            if (toks[a] == base[IDX(r1)] || toks[b] == base[IDX(r2)] || toks[c] == base[IDX(r3)]) continue;
            if ((pos++ % nshard) != shard) continue;
            memcpy(typ, base, sizeof typ); typ[IDX(r1)] = toks[a]; typ[IDX(r2)] = toks[b]; typ[IDX(r3)] = toks[c];
            int bad = 0; for (int r = 0; r < nr; r++) if (typ[IDX(r)] == TF && typ[IDX(r + 1)] == TB) bad = 1; if (bad) continue;
            tested++; double cc = evaluate(&ev); if (cc < 0) continue; if (cc < best) best = cc;
            if (cc <= thr) { printf("HIT %.2f cfg:", cc); print_cfg2(); printf("\n"); print_eval(&ev); fflush(stdout); } }
        printf("# scan3 shard %d/%d getestet %ld best %.2f\n", shard, nshard, tested, best); return 0; }
    if (!strcmp(argv[2], "kscan")) {   /* Blockvarianten: alle Einzel-/Paaraenderungen; je Entwurf mit (K)-Teil aus einem Block eine Zeile */
        int shard = atoi(argv[4]), nshard = atoi(argv[5]); double thr = argc > 6 ? atof(argv[6]) : 1e9; LAMQUIET = 1;
        static const int toks[7] = {V, Z, O, TB, TF, NC1, NC0};
        init_types(); parse(argv[3]); int base[80]; memcpy(base, typ, sizeof base); eval_t ev;
        int nr = NS - 4; long pos = 0, nk = 0, tested = 0;
        for (int r1 = 0; r1 < nr; r1++) for (int a = -1; a < 7; a++) for (int r2 = r1; r2 < nr; r2++) for (int b = 0; b < 7; b++) {
            if (a < 0 && (r2 != r1 || b > 0)) continue;
            if (a >= 0 && r2 == r1 && b > 0) continue;
            int t1 = a >= 0 ? toks[a] : base[IDX(r1)], t2 = toks[b];
            if (a >= 0 && t1 == base[IDX(r1)]) continue; if (a >= 0 && r2 != r1 && t2 == base[IDX(r2)]) continue;
            if ((pos++ % nshard) != shard) continue;
            memcpy(typ, base, sizeof typ); typ[IDX(r1)] = t1; if (a >= 0 && r2 != r1) typ[IDX(r2)] = t2;
            int bad = 0; for (int r = 0; r < nr; r++) if (typ[IDX(r)] == TF && typ[IDX(r + 1)] == TB) bad = 1; if (bad) continue;
            tested++; double c = evaluate(&ev); if (c < 0 || c > thr || !ev.St.ok) continue;
            int kv = -1; for (int q = 0; q < ev.St.nsteer; q++) if (ev.St.kbits[q]) kv = ev.St.kvar[q]; if (kv < 0) continue;
            for (int k = 0; k < ev.P.nu; k++) { const unit_t *u = &ev.P.u[k]; if (!(u->piv >> kv & 1) || __builtin_popcountll(u->eqs) < 2) continue;
                lam_block(u, kv, ev.St.S); if (!KI.ok) continue; nk++;
                int mw = 99, msp = 99, tw = 0; for (int q = 0; q < KI.nsat; q++) { if (KI.sw[q] < mw) mw = KI.sw[q]; if (KI.ssp[q] < msp) msp = KI.ssp[q]; tw += KI.sw[q]; }
                printf("K %.2f blk%d nl%d lamNAF %d invPC %d invNAF %d invSpan %d Satome %d minNAF %d minSpan %d sumNAF %d kbits %d S=Q%d kvar=Q%d cfg:", c, KI.bsize, KI.nonlin, KI.lamw, KI.invpc, KI.invw, KI.invspan, KI.nsat, mw, msp, tw,
                    ev.St.kbits[0], ev.St.S - 4, kv - 4); print_cfg2(); printf("\n"); } }
        printf("# kscan shard %d/%d getestet %ld mit (K)-Block %ld\n", shard, nshard, tested, nk); return 0; }
    if (!strcmp(argv[2], "lam")) {   /* Bloecke des besten Plans; (K)-Variable der gelenkten Pruefung */
        init_types(); parse(argv[3]); eval_t ev; double c = evaluate(&ev); if (c < 0) { printf("kein Plan\n"); return 1; }
        printf("cfg:"); print_cfg2(); printf("  Kosten 2^%.1f\n", c); print_steer(&ev.St);
        int kv = -1; for (int q = 0; q < ev.St.nsteer; q++) if (ev.St.kbits[q]) kv = ev.St.kvar[q];
        for (int k = 0; k < ev.P.nu; k++) { const unit_t *u = &ev.P.u[k]; if (__builtin_popcountll(u->eqs) < 2) continue;
            int root = (kv >= 0 && (u->piv >> kv & 1)) ? kv : __builtin_ctzll(u->piv); lam_block(u, root, ev.St.ok ? ev.St.S : -1); }
        return 0; }
    if (!strcmp(argv[2], "scan2")) {   /* alle Einzel- und Paaraenderungen eines Basisentwurfs (geshardet) */
        int shard = atoi(argv[4]), nshard = atoi(argv[5]); double thr = argc > 6 ? atof(argv[6]) : 1e9;
        static const int toks[7] = {V, Z, O, TB, TF, NC1, NC0};
        init_types(); parse(argv[3]); int base[80]; memcpy(base, typ, sizeof base);
        eval_t ev; double c0 = evaluate(&ev); if (shard == 0) { printf("BASIS %.2f cfg:", c0); print_cfg2(); printf("\n"); }
        int nr = NS - 4; long pos = 0, tested = 0; double best = 1e9;
        for (int r1 = 0; r1 < nr; r1++) for (int a = 0; a < 7; a++) for (int r2 = r1; r2 < nr; r2++) for (int b = 0; b < 7; b++) {
            if (r2 == r1 && b > 0) continue;
            int t1 = toks[a], t2 = toks[b]; if (t1 == base[IDX(r1)]) continue; if (r2 != r1 && t2 == base[IDX(r2)]) continue;
            if ((pos++ % nshard) != shard) continue;
            memcpy(typ, base, sizeof typ); typ[IDX(r1)] = t1; if (r2 != r1) typ[IDX(r2)] = t2;
            int bad = 0; for (int r = 0; r < nr; r++) { if (typ[IDX(r)] == TF && typ[IDX(r + 1)] == TB) bad = 1; }
            if (bad) continue;
            tested++; double c = evaluate(&ev); if (c < 0) continue;
            if (c < best) best = c;
            if (c <= thr) { printf("HIT %.2f cfg:", c); print_cfg2(); printf("\n"); print_eval(&ev); fflush(stdout); } }
        printf("# scan2 shard %d/%d getestet %ld best %.2f\n", shard, nshard, tested, best); return 0; }
    if (!strcmp(argv[2], "dptest")) {   /* echter Lenkbarkeitstest: generische DP gegen Brute Force (S-Oberbits fest) */
        init_types(); parse(argv[3]); eval_t ev; double c = evaluate(&ev); int ninst = argc > 4 ? atoi(argv[4]) : 20; int fixb = argc > 5 ? atoi(argv[5]) : 12; if (fixb < 11) fixb = 11;
        if (c < 0 || !ev.St.ok) { printf("keine Lenkung\n"); return 1; }
        const st_t *St = &ev.St; print_steer(St);
        int S = St->S; int roots[12]; uint32_t masks[12]; int vals[12]; int nr = 0;
        uint64_t rs2 = 777; long totdp = 0, totbf = 0, mism = 0, nodes = 0; double tdp = 0, tbf = 0;
        for (int inst = 0; inst < ninst; inst++) {
            nr = 0;
            if (St->ES >= 0) { uint32_t zm = 0; while (__builtin_popcount(zm) < 10) { rs2 = mix64(rs2); zm |= 1u << (rs2 & 31); }
                rs2 = mix64(rs2); roots[nr] = St->xe; masks[nr] = zm; vals[nr] = d_const((uint32_t)rs2); nr++; }
            for (int k = 0; k < St->ncond; k++) { roots[nr] = St->cexpr[k]; masks[nr] = St->ckeep[k]; vals[nr] = d_const(0); nr++; }
            uint32_t topmask = fixb ? ~((1u << (32 - fixb)) - 1) : 0; rs2 = mix64(rs2); uint32_t S0 = (uint32_t)rs2; uint32_t topv = S0 & topmask;
            roots[nr] = d_var(S); masks[nr] = topmask; vals[nr] = d_const(topv); nr++;
            uint32_t Q[80]; for (int i = 0; i < 80; i++) { rs2 = mix64(rs2); Q[i] = (uint32_t)rs2; }
            Q[S] = S0; for (int r = 0; r < nr - 1; r++) vals[r] = d_const(d_evalq(roots[r], Q));   /* gepflanzte Loesung S0 */
            dprog_t P; if (dp_compile(&P, S, nr, roots, masks, vals) < 0) { printf("dp_compile fehlgeschlagen\n"); return 1; }
            dpinst_t I; dp_instance(&P, Q, &I);
            static uint32_t out[1 << 21]; clock_t t0 = clock(); long nd = 0; long nsol = dp_enum(&P, &I, out, 1 << 21, &nd); tdp += (double)(clock() - t0) / CLOCKS_PER_SEC; nodes += nd;
            /* Brute Force ueber die freien Bits */
            t0 = clock(); long nb = 0; uint32_t span = fixb ? (1u << (32 - fixb)) : 0;
            static uint8_t mark[1 << 21]; memset(mark, 0, span ? span : 1);
            for (long x = 0; x < (long)span; x++) { uint32_t sv = topv | (uint32_t)x; Q[S] = sv; int good = 1;
                for (int r = 0; r < nr - 1 && good; r++) { uint32_t val = d_evalq(roots[r], Q); if ((val ^ d_evalq(vals[r], Q)) & masks[r]) good = 0; }
                if (good) { nb++; mark[x] = 1; } }
            tbf += (double)(clock() - t0) / CLOCKS_PER_SEC;
            long hit = 0; for (long i = 0; i < nsol && i < (1 << 21); i++) { uint32_t x = out[i] & ~topmask; if ((out[i] & topmask) == topv && mark[x]) hit++; }
            { int f0 = 0; for (long i = 0; i < nsol && i < (1 << 21); i++) if (out[i] == S0) f0 = 1; if (!f0) mism++; }
            if (hit != nb || nsol != nb) mism++;
            totdp += nsol; totbf += nb; }
        printf("dptest: %d Instanzen (S-Oberbits %d fest), DP %ld Loesungen, Brute Force %ld, Abweichungen %ld; DP %.3fs (%ld Knoten), BF %.3fs, Zustandsbits %d\n",
               ninst, fixb, totdp, totbf, mism, tdp, nodes, tbf, St->state);
        return mism ? 1 : 0; }
    fprintf(stderr, "unbekannter Modus\n"); return 2;
}
