// qdag.h — S2 (Q8-Vorbereitung, Discovery 2026-09-28): Ausdrucks-DAG fuer die Q-Parametrisierung der reduzierten
// MD5-KOMPRESSION (roher Block, Standard-IV, Zustand vor Feed-forward). Jede Gleichung C_t (t = 16..N-1) ist
// Rest_t = Fenster2(t) - Fenster1(g(t)) als hash-konsolidierter DAG mit exakter Semantik mod 2^32:
//   CONST, VAR(Register), LIN (flache Summe sum c_i * x_i + c, NOT(x) = -x-1 aufgeloest), ROTL, NOT, AND, OR, XOR, MUX(s,a,b).
// Bindungen (Z/O/TB/TF/XE/CO) werden beim Aufbau eingesetzt; alle Vereinfachungen sind semantikerhaltend und werden im
// Selbsttest numerisch gegen die ungebundene Gleichung geprueft (qbit selftest).
#ifndef QDAG_H
#define QDAG_H
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef uint64_t M64;
enum { O_CONST = 0, O_VAR, O_LIN, O_ROTL, O_NOT, O_AND, O_OR, O_XOR, O_MUX };
static const char *ONAME[] = {"C", "V", "LIN", "ROTL", "NOT", "AND", "OR", "XOR", "MUX"};
typedef struct { uint8_t op, k; int a, b, c; uint32_t cv; int nt, t0; M64 vars; uint64_t h; } nd_t;
#define MAXND (1 << 20)
#define MAXTM (1 << 22)
static nd_t *ND; static int NND;
static uint32_t *TCO; static int *TNO; static int NTM;
#define HTB 22
static int *HTAB;

static inline uint32_t rl32(uint32_t x, int s) { s &= 31; return s ? (x << s) | (x >> (32 - s)) : x; }
static uint64_t mix64(uint64_t z) { z += 0x9E3779B97F4A7C15ull; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; return z ^ (z >> 31); }

static void dag_reset(void) {
    if (!ND) { ND = malloc(sizeof(nd_t) * MAXND); TCO = malloc(4 * (size_t)MAXTM); TNO = malloc(4 * (size_t)MAXTM); HTAB = malloc(sizeof(int) << HTB); }
    NND = 0; NTM = 0; memset(HTAB, 0xff, sizeof(int) << HTB);
}
static int intern(nd_t *x, const uint32_t *tc, const int *tn) {
    uint64_t h = mix64(x->op * 1000003ull + x->k);
    h = mix64(h ^ (uint64_t)(uint32_t)x->a); h = mix64(h ^ ((uint64_t)(uint32_t)x->b << 1)); h = mix64(h ^ ((uint64_t)(uint32_t)x->c << 2));
    h = mix64(h ^ x->cv);
    for (int i = 0; i < x->nt; i++) h = mix64(h ^ ((uint64_t)tc[i] << 32 | (uint32_t)tn[i]));
    uint32_t slot = (uint32_t)(h >> (64 - HTB));
    for (;;) {
        int id = HTAB[slot];
        if (id < 0) break;
        nd_t *y = &ND[id];
        if (y->h == h && y->op == x->op && y->k == x->k && y->a == x->a && y->b == x->b && y->c == x->c && y->cv == x->cv && y->nt == x->nt) {
            int same = 1; for (int i = 0; i < x->nt && same; i++) if (TCO[y->t0 + i] != tc[i] || TNO[y->t0 + i] != tn[i]) same = 0;
            if (same) return id; }
        slot = (slot + 1) & ((1u << HTB) - 1);
    }
    if (NND >= MAXND || NTM + x->nt >= MAXTM) { fprintf(stderr, "DAG voll\n"); exit(3); }
    int id = NND++; x->h = h; x->t0 = NTM;
    for (int i = 0; i < x->nt; i++) { TCO[NTM] = tc[i]; TNO[NTM] = tn[i]; NTM++; }
    M64 v = 0;
    if (x->op == O_LIN) for (int i = 0; i < x->nt; i++) v |= ND[tn[i]].vars;
    if (x->a >= 0 && x->op != O_VAR && x->op != O_CONST) v |= ND[x->a].vars;
    if (x->b >= 0) v |= ND[x->b].vars;
    if (x->c >= 0) v |= ND[x->c].vars;
    if (x->op == O_VAR) v = 1ull << x->a;
    x->vars = v; ND[id] = *x; HTAB[slot] = id; return id;
}
static nd_t mk0(int op) { nd_t x; memset(&x, 0, sizeof x); x.op = op; x.a = x.b = x.c = -1; return x; }
static int d_const(uint32_t c) { nd_t x = mk0(O_CONST); x.cv = c; return intern(&x, 0, 0); }
static int d_var(int v) { nd_t x = mk0(O_VAR); x.a = v; return intern(&x, 0, 0); }
static inline int is_c(int n) { return ND[n].op == O_CONST; }
static inline uint32_t cv(int n) { return ND[n].cv; }
static int d_not(int a);
/* lineare Kombination: n Terme (Koeffizient, Knoten) + Konstante; flach, zusammengefasst, kanonisch nach Knoten-Id */
static int d_linv(int n, const uint32_t *co, const int *ch, uint32_t c0) {
    static uint32_t tc[4096]; static int tn[4096]; int m = 0; uint32_t c = c0;
    /* Stapel zum Aufloesen verschachtelter LIN/NOT */
    int sn[4096]; uint32_t sc[4096]; int sp = 0;
    for (int i = 0; i < n; i++) { sn[sp] = ch[i]; sc[sp] = co[i]; sp++; }
    while (sp) { sp--; int x = sn[sp]; uint32_t k = sc[sp]; if (!k) continue; nd_t *y = &ND[x];
        if (y->op == O_CONST) { c += k * y->cv; continue; }
        if (y->op == O_LIN) { c += k * y->cv; for (int i = 0; i < y->nt; i++) { sn[sp] = TNO[y->t0 + i]; sc[sp] = k * TCO[y->t0 + i]; sp++; } continue; }
        if (y->op == O_NOT) { c += (uint32_t)(-(int64_t)k); sn[sp] = y->a; sc[sp] = (uint32_t)(-(int64_t)k); sp++; continue; }
        tc[m] = k; tn[m] = x; m++; }
    /* sortieren nach Knoten-Id, zusammenfassen */
    for (int i = 1; i < m; i++) { int xn = tn[i]; uint32_t xc = tc[i]; int j = i - 1; while (j >= 0 && tn[j] > xn) { tn[j + 1] = tn[j]; tc[j + 1] = tc[j]; j--; } tn[j + 1] = xn; tc[j + 1] = xc; }
    int w = 0; for (int i = 0; i < m; i++) { if (w && tn[w - 1] == tn[i]) tc[w - 1] += tc[i]; else { tn[w] = tn[i]; tc[w] = tc[i]; w++; } }
    int r = 0; for (int i = 0; i < w; i++) if (tc[i]) { tn[r] = tn[i]; tc[r] = tc[i]; r++; }
    if (r == 0) return d_const(c);
    if (r == 1 && tc[0] == 1 && c == 0) return tn[0];
    if (r == 1 && tc[0] == 0xFFFFFFFFu && c == 0xFFFFFFFFu) { nd_t x = mk0(O_NOT); x.a = tn[0]; return intern(&x, 0, 0); }
    nd_t x = mk0(O_LIN); x.cv = c; x.nt = r; return intern(&x, tc, tn);
}
static int d_add(int a, int b) { uint32_t co[2] = {1, 1}; int ch[2] = {a, b}; return d_linv(2, co, ch, 0); }
static int d_sub(int a, int b) { uint32_t co[2] = {1, 0xFFFFFFFFu}; int ch[2] = {a, b}; return d_linv(2, co, ch, 0); }
static int d_addc(int a, uint32_t c) { uint32_t co[1] = {1}; int ch[1] = {a}; return d_linv(1, co, ch, c); }
static int d_mulc(int a, uint32_t k) { uint32_t co[1] = {k}; int ch[1] = {a}; return d_linv(1, co, ch, 0); }
static int d_not(int a) {
    nd_t *y = &ND[a];
    if (y->op == O_CONST) return d_const(~y->cv);
    if (y->op == O_NOT) return y->a;
    if (y->op == O_LIN) { uint32_t co[1] = {0xFFFFFFFFu}; int ch[1] = {a}; return d_linv(1, co, ch, 0xFFFFFFFFu); }
    nd_t x = mk0(O_NOT); x.a = a; return intern(&x, 0, 0);
}
static int d_rotl(int a, int k) {
    k &= 31; if (!k) return a;
    nd_t *y = &ND[a];
    if (y->op == O_CONST) return d_const(rl32(y->cv, k));
    if (y->op == O_ROTL) return d_rotl(y->a, y->k + k);
    if (y->op == O_NOT) return d_not(d_rotl(y->a, k));
    nd_t x = mk0(O_ROTL); x.a = a; x.k = (uint8_t)k; return intern(&x, 0, 0);
}
static int d_bin(int op, int a, int b) {
    if (a > b) { int t = a; a = b; b = t; }
    if (is_c(a) && is_c(b)) { uint32_t x = cv(a), y = cv(b); return d_const(op == O_AND ? x & y : op == O_OR ? x | y : x ^ y); }
    if (is_c(b)) { int t = a; a = b; b = t; }   /* Konstante nach vorn */
    if (is_c(a)) { uint32_t x = cv(a);
        if (op == O_AND) { if (x == 0) return a; if (x == 0xFFFFFFFFu) return b; }
        if (op == O_OR) { if (x == 0) return b; if (x == 0xFFFFFFFFu) return a; }
        if (op == O_XOR) { if (x == 0) return b; if (x == 0xFFFFFFFFu) return d_not(b); } }
    if (a == b) return op == O_XOR ? d_const(0) : a;
    if ((ND[a].op == O_NOT && ND[a].a == b) || (ND[b].op == O_NOT && ND[b].a == a)) return d_const(op == O_AND ? 0 : 0xFFFFFFFFu);
    if (a > b) { int t = a; a = b; b = t; }
    nd_t x = mk0(op); x.a = a; x.b = b; return intern(&x, 0, 0);
}
static int d_and(int a, int b) { return d_bin(O_AND, a, b); }
static int d_or(int a, int b) { return d_bin(O_OR, a, b); }
static int d_xor(int a, int b) { return d_bin(O_XOR, a, b); }
/* MUX(s,a,b) = (s & a) | (~s & b) */
static int d_mux(int s, int a, int b) {
    if (a == b) return a;
    if (is_c(s)) { uint32_t x = cv(s); if (x == 0xFFFFFFFFu) return a; if (x == 0) return b;
        if (is_c(a) && is_c(b)) return d_const((x & cv(a)) | (~x & cv(b)));
        nd_t n = mk0(O_MUX); n.a = s; n.b = a; n.c = b; return intern(&n, 0, 0); }
    if (a == s) return d_or(s, b);
    if (b == s) return d_and(s, a);
    if (is_c(a) && is_c(b)) { uint32_t x = cv(a), y = cv(b);
        if (x == 0xFFFFFFFFu && y == 0) return s; if (x == 0 && y == 0xFFFFFFFFu) return d_not(s); }
    if (is_c(a) && cv(a) == 0xFFFFFFFFu) return d_or(s, b);
    if (is_c(b) && cv(b) == 0) return d_and(s, a);
    if (is_c(a) && cv(a) == 0) return d_and(d_not(s), b);
    if (is_c(b) && cv(b) == 0xFFFFFFFFu) return d_or(d_not(s), a);
    nd_t n = mk0(O_MUX); n.a = s; n.b = a; n.c = b; return intern(&n, 0, 0);
}
/* numerische Auswertung (Registerwerte je IDX) */
static uint32_t *EVV; static uint32_t *EVS; static uint32_t EVG;
static uint32_t d_eval(int n, const uint32_t *Q) {
    if (!EVV) { EVV = malloc(4 * (size_t)MAXND); EVS = calloc(MAXND, 4); }
    if (EVS[n] == EVG) return EVV[n];
    nd_t *y = &ND[n]; uint32_t r = 0;
    switch (y->op) {
    case O_CONST: r = y->cv; break;
    case O_VAR: r = Q[y->a]; break;
    case O_LIN: r = y->cv; for (int i = 0; i < y->nt; i++) r += TCO[y->t0 + i] * d_eval(TNO[y->t0 + i], Q); break;
    case O_ROTL: r = rl32(d_eval(y->a, Q), y->k); break;
    case O_NOT: r = ~d_eval(y->a, Q); break;
    case O_AND: r = d_eval(y->a, Q) & d_eval(y->b, Q); break;
    case O_OR: r = d_eval(y->a, Q) | d_eval(y->b, Q); break;
    case O_XOR: r = d_eval(y->a, Q) ^ d_eval(y->b, Q); break;
    case O_MUX: { uint32_t s = d_eval(y->a, Q); r = (s & d_eval(y->b, Q)) | (~s & d_eval(y->c, Q)); } break;
    }
    EVS[n] = EVG; EVV[n] = r; return r;
}
static uint32_t d_evalq(int n, const uint32_t *Q) { EVG++; if (!EVG) { memset(EVS, 0, 4 * (size_t)MAXND); EVG = 1; } return d_eval(n, Q); }
/* Vorkommen (Baumzaehlung) eines Registers */
static int d_occ(int n, int v) {
    nd_t *y = &ND[n]; if (!(y->vars >> v & 1)) return 0;
    switch (y->op) {
    case O_VAR: return 1;
    case O_LIN: { int s = 0; for (int i = 0; i < y->nt; i++) s += d_occ(TNO[y->t0 + i], v); return s; }
    case O_ROTL: case O_NOT: return d_occ(y->a, v);
    case O_AND: case O_OR: case O_XOR: return d_occ(y->a, v) + d_occ(y->b, v);
    case O_MUX: return d_occ(y->a, v) + d_occ(y->b, v) + d_occ(y->c, v);
    }
    return 0;
}
static void d_print(FILE *f, int n, int depth) {
    nd_t *y = &ND[n];
    if (depth > 12) { fprintf(f, "..."); return; }
    switch (y->op) {
    case O_CONST: fprintf(f, "%08x", y->cv); break;
    case O_VAR: fprintf(f, "Q%d", y->a - 4); break;
    case O_LIN: fprintf(f, "("); for (int i = 0; i < y->nt; i++) { uint32_t k = TCO[y->t0 + i];
            if (k == 1) fprintf(f, i ? " + " : ""); else if (k == 0xFFFFFFFFu) fprintf(f, i ? " - " : "-"); else fprintf(f, "%s%d*", i ? " + " : "", (int32_t)k);
            d_print(f, TNO[y->t0 + i], depth + 1); }
        if (y->cv) fprintf(f, " + %08x", y->cv); fprintf(f, ")"); break;
    case O_ROTL: fprintf(f, "rl%d(", y->k); d_print(f, y->a, depth + 1); fprintf(f, ")"); break;
    case O_NOT: fprintf(f, "~"); d_print(f, y->a, depth + 1); break;
    case O_AND: case O_OR: case O_XOR: fprintf(f, "%s(", ONAME[y->op]); d_print(f, y->a, depth + 1); fprintf(f, ","); d_print(f, y->b, depth + 1); fprintf(f, ")"); break;
    case O_MUX: fprintf(f, "MUX("); d_print(f, y->a, depth + 1); fprintf(f, ","); d_print(f, y->b, depth + 1); fprintf(f, ","); d_print(f, y->c, depth + 1); fprintf(f, ")"); break;
    }
}
#endif
