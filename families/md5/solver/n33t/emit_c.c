// emit_c.c — S2: erzeugt C-Funktionen aus DAG-Ausdruecken (Kette des N33-T-Entwurfs) fuer die schnelle Pipeline.
// Ausgabe: n33t_chain.h mit static inline uint32_t f_<name>(const uint32_t *Q) je Ausdruck (Q indiziert per IDX).
// Aufruf: emit_c > n33t_chain.h   (Ziel wird zur Laufzeit ueber die Konstanten-Parameter T29..T32 eingesetzt: die
// Ausdruecke werden fuer ein Ziel mit Platzhalterwerten gebaut und enthalten Zielwoerter nur als Konstanten -> daher
// erzeugt emit_c je Ziel neu; n33t_fast ruft es nicht auf, sondern bekommt die Konstanten ueber die Zielabhaengigkeit
// der Kette: in N33-T haengen Q15..Q7 nicht vom Ziel ab ausser ueber C32 (Konstante c32), die separat uebergeben wird.)
#define main qbit_main
#include "qbit.c"
#undef main
static int *EMS; static int EMG = 1; static int nemit = 0;
static void emit_node(int n) {
    if (EMS[n] == EMG) return;
    nd_t *y = &ND[n];
    switch (y->op) {
    case O_CONST: case O_VAR: EMS[n] = EMG; return;
    case O_LIN: for (int i = 0; i < y->nt; i++) emit_node(TNO[y->t0 + i]); break;
    case O_ROTL: case O_NOT: emit_node(y->a); break;
    case O_AND: case O_OR: case O_XOR: emit_node(y->a); emit_node(y->b); break;
    case O_MUX: emit_node(y->a); emit_node(y->b); emit_node(y->c); break;
    }
    EMS[n] = EMG;
    printf("    uint32_t n%d = ", n);
    #define REF(x) (ND[x].op == O_CONST ? printf("0x%08xu", ND[x].cv) : ND[x].op == O_VAR ? printf("Q[%d]", ND[x].a) : printf("n%d", x))
    switch (y->op) {
    case O_LIN: printf("0x%08xu", y->cv); for (int i = 0; i < y->nt; i++) { printf(" + 0x%08xu * ", TCO[y->t0 + i]); REF(TNO[y->t0 + i]); } break;
    case O_ROTL: printf("rl32("); REF(y->a); printf(", %d)", y->k); break;
    case O_NOT: printf("~"); REF(y->a); break;
    case O_AND: REF(y->a); printf(" & "); REF(y->b); break;
    case O_OR: REF(y->a); printf(" | "); REF(y->b); break;
    case O_XOR: REF(y->a); printf(" ^ "); REF(y->b); break;
    case O_MUX: printf("("); REF(y->a); printf(" & "); REF(y->b); printf(") | (~"); REF(y->a); printf(" & "); REF(y->c); printf(")"); break;
    }
    printf(";\n"); nemit++;
}
static void emit_fn(const char *name, int root) {
    EMG++; printf("static inline uint32_t f_%s(const uint32_t *Q) {\n", name); emit_node(root);
    printf("    return "); REF(root); printf(";\n}\n");
}
int main(int argc, char **argv) {
    EMS = calloc(MAXND, 4);
    unsigned a, b, c, d; if (argc < 2 || sscanf(argv[1], "%x,%x,%x,%x", &a, &b, &c, &d) != 4) { fprintf(stderr, "emit_c T29,T30,T31,T32\n"); return 2; }
    NS = 33; TGT[0] = a; TGT[1] = b; TGT[2] = c; TGT[3] = d; dag_reset(); init_types();
    parse("Q11=Z Q12=O Q13=O Q16=TB Q19=O Q20=O Q22=O Q23=O Q25=O Q26=O Q28=TF"); build_dags();
    int eQ15 = isolate(RES[32 - 16], d_var(IDX(15)));
    int eqi[7] = {16, 29, 26, 23, 20, 17, 30}, reg[7] = {1, 2, 3, 4, 5, 6, 7};
    printf("// n33t_chain.h — AUTOMATISCH von emit_c aus dem DAG erzeugt (N33-T, Ziel %08x %08x %08x %08x); nicht von Hand aendern.\n", a, b, c, d);
    printf("static inline uint32_t rl32(uint32_t x, int s);\n");
    emit_fn("Q15", eQ15);
    for (int k = 0; k < 7; k++) { char nm[8]; sprintf(nm, "Q%d", reg[k]); emit_fn(nm, isolate(RES[eqi[k] - 16], d_var(IDX(reg[k])))); }
    emit_fn("Q21", isolate(RES[21 - 16], d_var(IDX(21)))); emit_fn("Q14", isolate(RES[25 - 16], d_var(IDX(14)))); emit_fn("C22", RES[22 - 16]);
    emit_fn("C18", RES[18 - 16]); emit_fn("C19", RES[19 - 16]);
    fprintf(stderr, "emit_c: %d Knoten erzeugt\n", nemit); return 0;
}
