"""Codegenerator: Plan (GL, GR, F) aus dem Gittermodell -> C-Loeser fuer MD2-Kompressionsurbilder (festes H).

Der erzeugte Loeser liest H, Ziel, Festwerte der F-Bytes und Saat von der Kommandozeile, leitet den
oeffentlichen Teil ab (linker Block, t-Werte, Treppe), zaehlt die L-Seite in einer Tabelle auf, zaehlt die
R-Seite auf, trifft ueber alle trennbaren Bedingungen, vervollstaendigt jeden Treffer und gibt jedes
gefundene M aus (eigene Nachrechnung im Loeser; die unabhaengige Pruefung macht verify.py).
Ist GR leer, wird nur die L-Seite als Tiefensuche mit fruehen Pruefungen ausgefuehrt.
"""
from __future__ import annotations

import sys
sys.setrecursionlimit(100000)

import gitter as G
from gitter import Gitter, cid

S = None  # Tabelle steckt im C-Code


def _rel_info(g: Gitter, j: int):
    """Typ der Relation j: ('tri', A, B, C, r, k) | ('pair0', A, C) | ('coup', X, Y, i)."""
    rel = g.rels[j]
    nrows = g.N * G.W
    if j < nrows:
        r, k = divmod(j, G.W)
        if len(rel) == 2:
            return ("pair0", rel[0], rel[1])
        return ("tri", rel[0], rel[1], rel[2], r, k)
    i = j - nrows
    return ("coup", rel[0], rel[1], i)


def cname(c: int) -> str:
    return f"x[{c}]"


def bval(info) -> str:
    """Eingangswert des S-Box-Arguments (T-Korrektur fuer k = 0)."""
    _, A, B, C, r, k = info
    if k == 0:
        return f"(uint8_t)({cname(B)} + {r - 1})"
    return cname(B)


def derive_stmt(g: Gitter, j: int, cell: int) -> str:
    info = _rel_info(g, j)
    if info[0] == "pair0":
        _, A, C = info
        if cell == C:
            return f"{cname(C)} = {cname(A)} ^ SB[0];"
        return f"{cname(A)} = {cname(C)} ^ SB[0];"
    if info[0] == "coup":
        _, X, Y, i = info
        if cell == Y:
            return f"{cname(Y)} = {cname(X)} ^ H[{i}];"
        return f"{cname(X)} = {cname(Y)} ^ H[{i}];"
    _, A, B, C, r, k = info
    if cell == C:
        return f"{cname(C)} = {cname(A)} ^ SB[{bval(info)}];"
    if cell == A:
        return f"{cname(A)} = {cname(C)} ^ SB[{bval(info)}];"
    if k == 0:
        return f"{cname(B)} = (uint8_t)(SI[{cname(A)} ^ {cname(C)}] - {r - 1});"
    return f"{cname(B)} = SI[{cname(A)} ^ {cname(C)}];"


def resid_expr(g: Gitter, j: int) -> str:
    """Ausdruck, der fuer erfuellte Relation 0 ist."""
    info = _rel_info(g, j)
    if info[0] == "pair0":
        _, A, C = info
        return f"({cname(A)} ^ SB[0] ^ {cname(C)})"
    if info[0] == "coup":
        _, X, Y, i = info
        return f"({cname(X)} ^ H[{i}] ^ {cname(Y)})"
    _, A, B, C, r, k = info
    return f"({cname(A)} ^ SB[{bval(info)}] ^ {cname(C)})"


def split_terms(g: Gitter, j: int, side_of):
    """Zerlegt Relation j in XOR-Terme je Seite: liefert (ausdruck_L, ausdruck_R) oder None, falls nicht trennbar.
    side_of(c) -> 'L' / 'R' / 'P' (oeffentlich, beiden bekannt)."""
    info = _rel_info(g, j)
    if info[0] == "pair0":
        _, A, C = info
        terms = [(A, cname(A)), (C, cname(C)), (None, "SB[0]")]
    elif info[0] == "coup":
        _, X, Y, i = info
        terms = [(X, cname(X)), (Y, cname(Y)), (None, f"H[{i}]")]
    else:
        _, A, B, C, r, k = info
        terms = [(A, cname(A)), (B, f"SB[{bval(info)}]"), (C, cname(C))]
    L, R = [], []
    for c, e in terms:
        s = "P" if c is None else side_of(c)
        (R if s == "R" else L).append(e)
    return " ^ ".join(L) or "0", " ^ ".join(R) or "0"


def schedule(g: Gitter, known, derived, checks):
    """Ordnet Ableitungen so, dass die billigste Pruefung zuerst moeglich wird (Pruefung so frueh wie moeglich)."""
    rel_of = {cell: j for cell, j in derived}
    pos = {cell: i for i, (cell, _) in enumerate(derived)}

    def needs(cell, acc):
        if cell in known or cell in acc:
            return
        j = rel_of[cell]
        for c2 in g.rels[j]:
            if c2 != cell:
                needs(c2, acc)
        acc.add(cell)

    emitted: set[int] = set()
    ops = []
    pend = list(checks)
    while pend:
        best = None
        for jc in pend:
            acc: set[int] = set()
            for c2 in g.rels[jc]:
                needs(c2, acc)
            acc -= emitted
            if best is None or len(acc) < len(best[1]):
                best = (jc, acc)
        jc, acc = best
        for cell in sorted(acc, key=lambda q: pos[q]):
            ops.append(("d", rel_of[cell], cell))
            emitted.add(cell)
        ops.append(("c", jc, None))
        pend.remove(jc)
    for cell, j in derived:
        if cell not in emitted:
            ops.append(("d", j, cell))
    return ops


def staged(g: Gitter, k0, used0, guesses):
    """Inkrementeller Abschluss: je Ratezug die danach moeglichen Ableitungen/Pruefungen."""
    stages = []
    known, used = set(k0), dict(used0)
    for c in guesses:
        if c in known:
            continue  # bereits abgeleitet: kein eigener Ratezug (sonst ueberschriebe die Schleife den Wert ungeprueft)
        known.add(c)
        known2, used2, _, derived = g.closure(known, used)
        ops = schedule(g, known, derived, [j for j in used2 if j not in used and used2[j] == "c"])
        stages.append((c, ops))
        known, used = known2, used2
    return stages, known, used


SBOX_C = None


def sbox_c():
    sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[3]))
    from verifiers.md2 import MD2_S as SS  # nur die oeffentliche Tabelle (RFC 1319)
    inv = [0] * 256
    for i, v in enumerate(SS):
        inv[v] = i
    return ("static const uint8_t SB[256] = {" + ",".join(map(str, SS)) + "};\n"
            "static const uint8_t SI[256] = {" + ",".join(map(str, inv)) + "};\n")


def generate(N: int, F: tuple[int, ...], GL: list[int], GR: list[int], outer: tuple[int, ...] = (),
             sep: bool = False) -> str:
    """outer: aeussere Ratezellen (Schleife ueber alle 256^o Werte in main). sep: indirektes Treffen."""
    from gitter import sep_closure
    g = Gitter.build(N, F, tuple(outer))
    k0, u0, _, bder = g.base()
    ncell = (N + 1) * G.W
    out = []
    w = out.append
    w("#include <stdint.h>\n#include <stdio.h>\n#include <stdlib.h>\n#include <string.h>\n")
    w(sbox_c())
    w(f"#define NCELL {ncell}\n#define NPASS {N}\n")
    w(f"#define BW {G.B}\n#define SW {G.W}\n")
    w(f"#define NOUT {len(outer)}\n")
    w("static unsigned long long ltot = 0;\n")
    w("static uint8_t H[BW], TG[BW], FV[BW], OV[NOUT+1];\nstatic unsigned long long nsol = 0, maxsol = 1, nmatch = 0;\n")
    w("static int hex2(const char *s, uint8_t *o, int n){for(int i=0;i<n;i++){unsigned v; if(sscanf(s+2*i,\"%2x\",&v)!=1) return -1; o[i]=v;} return 0;}\n")
    # oeffentlicher Teil
    w("static int base(uint8_t *x){\n")
    w("  for(int k=0;k<BW;k++){ x[k]=H[k]; x[" + str(N * G.W) + "+k]=TG[k]; }\n")
    for i in F:
        w(f"  x[{cid(0, G.B + i)}] = FV[{i}];\n")
    for i, c in enumerate(outer):
        w(f"  x[{c}] = OV[{i}];\n")
    # Basisabschluss mit Pruefungen in Reihenfolge
    _, base_ops_known, _ = None, None, None
    known = set(g.public)
    used: dict[int, str] = {}
    kb, ub, cb, derived = g.closure(known, used)
    avail = set(known)
    checks = [j for j in ub if ub[j] == "c"]
    for cell, j in derived:
        w("  " + derive_stmt(g, j, cell) + "\n")
        avail.add(cell)
        for jc in list(checks):
            if all(x in avail for x in g.rels[jc]):
                w(f"  if({resid_expr(g, jc)}) return 0;\n")
                checks.remove(jc)
    for jc in checks:
        w(f"  if({resid_expr(g, jc)}) return 0;\n")
    w("  return 1;\n}\n")

    # Endabschluss: aus beliebigem vollstaendigem Wissen M ausgeben
    w("static void emit(const uint8_t *x){\n  /* eigene Nachrechnung */\n")
    w("  uint8_t s[SW]; for(int k=0;k<BW;k++){s[k]=H[k]; s[BW+k]=x[BW+k]; s[2*BW+k]=H[k]^x[BW+k];}\n")
    w("  unsigned t=0; for(int j=0;j<NPASS;j++){ for(int k=0;k<SW;k++){ s[k]^=SB[t]; t=s[k]; } t=(t+j)&255; }\n")
    w("  if(memcmp(s,TG,BW)) { fprintf(stderr,\"interner Fehler: Treffer rechnet nicht nach\\n\"); return; }\n")
    w("  printf(\"LOESUNG \"); for(int k=0;k<BW;k++) printf(\"%02x\", x[BW+k]); printf(\"\\n\"); fflush(stdout); nsol++;\n}\n")

    GLc = [c for c in GL if c not in kb]
    GRc = [c for c in GR if c not in kb and c not in GLc]
    stL, kL, uL = staged(g, kb, ub, GLc)
    if not GRc:
        # reine Tiefensuche
        w("static void dfs(uint8_t *x){\n")
        ind = "  "
        for lvl, (c, ops) in enumerate(stL):
            w(f"{ind}for(int v{lvl}=0; v{lvl}<256; v{lvl}++){{ {cname(c)}=v{lvl};\n")
            ind += "  "
            for op, j, cell in ops:
                if op == "d":
                    w(ind + derive_stmt(g, j, cell) + "\n")
                else:
                    w(f"{ind}if({resid_expr(g, j)}) continue;\n")
        w(f"{ind}emit(x); if(nsol>=maxsol) return;\n")
        for _ in stL:
            ind = ind[:-2]
            w(ind + "}\n")
        w("}\n")
        complete_ok = len(kL) == ncell
        assert complete_ok, "Plan ohne R-Seite bestimmt nicht alle Zellen"
        w("static void solve(uint8_t *x){ dfs(x); }\n")
    else:
        stR, kR, uR = staged(g, kb, ub, GRc)
        # Seitenzuordnung fuer Treffer
        def side_of(c):
            if c in kb:
                return "P"
            if c in kL:
                return "L"
            return "R"
        kU = kL | kR
        conds = []
        both = sorted((kL & kR) - kb)
        for c in both:
            conds.append((cname(c), cname(c)))  # L-Wert == R-Wert
        usedLR = set(uL) | set(uR)
        for j, rel in enumerate(g.rels):
            if j in usedLR or j in ub:
                continue
            if all(c in kU for c in rel):
                # Zellen in beiden Seiten: der L-Seite zuordnen (Gleichheit ist eigene Bedingung)
                eL, eR = split_terms(g, j, side_of)
                conds.append((eL, eR))
        npure = len(conds)
        sepL, sepR = [], []
        if sep:
            side, seps, sconds, _known = sep_closure(g, kb, ub, kL, uL, kR, uR)
            sepidx = {c: i for i, (c, _) in enumerate(seps)}

            def pL(c):
                if c in sepidx:
                    return f"pl{sepidx[c]}"
                return cname(c) if side.get(c) == "L" else "0"

            def pR(c):
                if c in sepidx:
                    return f"pr{sepidx[c]}"
                return cname(c) if side.get(c) == "R" else "0"

            def parts(j, skip=None):
                info = _rel_info(g, j)
                if info[0] == "pair0":
                    _, A, C = info
                    cells, lin = [A, C], "SB[0]"
                    return [q for q in cells if q != skip], (lin, "0")
                if info[0] == "coup":
                    _, X, Y, i = info
                    return [q for q in (X, Y) if q != skip], (f"H[{i}]", "0")
                _, A, B, C, r, k = info
                sb = B
                assert side.get(sb) in ("L", "R"), "S-Box-Eingang nicht rein"
                st = f"SB[{bval(info)}]"
                lin = (st, "0") if side[sb] == "L" else ("0", st)
                return [q for q in (A, C) if q != skip], lin

            for c, j in seps:
                info = _rel_info(g, j)
                if info[0] == "tri" and c == info[2]:
                    raise SystemExit("trennbarer Abschluss leitet S-Box-Eingang ab (nicht umgesetzt)")
                cells, (linL, linR) = parts(j, skip=c)
                i = sepidx[c]
                sepL.append(f"uint8_t pl{i} = " + " ^ ".join([pL(q) for q in cells] + [linL]) + ";")
                sepR.append(f"uint8_t pr{i} = " + " ^ ".join([pR(q) for q in cells] + [linR]) + ";")
            for j in sconds:
                cells, (linL, linR) = parts(j)
                conds.append((" ^ ".join([pL(q) for q in cells] + [linL]), " ^ ".join([pR(q) for q in cells] + [linR])))
        nk = len(conds)
        if nk == 0:
            raise SystemExit("Plan ohne Trefferbedingung")
        if len(GLc) >= 8:
            raise ValueError(
                f"C codegen builds an in-memory uint64_t-indexed table with 64-bit FNV-1a match keys; "
                f"L-side has {len(GLc)} free bytes (2^{8 * len(GLc)} entries), exceeding uint64_t/64-bit-key limits"
            )
        w(f"#define NKEY {nk}\n#define NGL {len(GLc)}\n")
        w("typedef struct { uint64_t h; uint8_t v[NGL]; } ent_t;\n")
        w("static ent_t *tab; static uint64_t ntab = 0, captab = 0;\n")
        w("static uint64_t hkey(const uint8_t *k){ uint64_t h=1469598103934665603ULL; for(int i=0;i<NKEY;i++){h^=k[i]; h*=1099511628211ULL;} return h; }\n")
        w("static int cmpent(const void *a, const void *b){ uint64_t x=((const ent_t*)a)->h, y=((const ent_t*)b)->h; return x<y?-1:x>y; }\n")
        # L-Aufzaehlung
        w("static void enumL(uint8_t *x){\n  uint8_t key[NKEY];\n")
        ind = "  "
        for lvl, (c, ops) in enumerate(stL):
            w(f"{ind}for(int v{lvl}=0; v{lvl}<256; v{lvl}++){{ {cname(c)}=v{lvl};\n")
            ind += "  "
            for op, j, cell in ops:
                if op == "d":
                    w(ind + derive_stmt(g, j, cell) + "\n")
                else:
                    w(f"{ind}if({resid_expr(g, j)}) continue;\n")
        for st_ in sepL:
            w(ind + st_ + "\n")
        for i, (eL, eR) in enumerate(conds):
            w(f"{ind}key[{i}] = {eL};\n")
        w(f"{ind}if(ntab==captab){{ captab = captab? 2*captab : (1u<<20); tab = realloc(tab, captab*sizeof(ent_t)); if(!tab){{fprintf(stderr,\"kein Speicher\\n\"); exit(2);}} }}\n")
        w(f"{ind}tab[ntab].h = hkey(key);")
        for lvl, (c, _) in enumerate(stL):
            w(f" tab[ntab].v[{lvl}] = v{lvl};")
        w(" ntab++;\n")
        for _ in stL:
            ind = ind[:-2]
            w(ind + "}\n")
        w("}\n")
        # Rekonstruktion der L-Seite aus gespeicherten Ratewerten
        w("static void replayL(uint8_t *x, const uint8_t *v){\n")
        for lvl, (c, ops) in enumerate(stL):
            w(f"  {cname(c)} = v[{lvl}];\n")
            for op, j, cell in ops:
                if op == "d":
                    w("  " + derive_stmt(g, j, cell) + "\n")
        w("}\n")
        # Nachabschluss nach Treffer
        used = dict(uL)
        used.update(uR)
        for j, rel in enumerate(g.rels):
            if j not in used and all(c in kU for c in rel):
                used[j] = "m"
        kA, uA, cA, derA = g.closure(kU, used)
        assert len(kA) == ncell, "Plan bestimmt nach dem Treffen nicht alle Zellen"
        w("static int post(uint8_t *x){\n")
        avail = set(kU)
        pend = [j for j in uA if uA[j] == "c" and j not in used]
        for cell, j in derA:
            w("  " + derive_stmt(g, j, cell) + "\n")
            avail.add(cell)
            for jc in list(pend):
                if all(q in avail for q in g.rels[jc]):
                    w(f"  if({resid_expr(g, jc)}) return 0;\n")
                    pend.remove(jc)
        for jc in pend:
            w(f"  if({resid_expr(g, jc)}) return 0;\n")
        # alle Trefferbedingungen exakt nachpruefen
        for eL, eR in conds[:npure]:
            w(f"  if(({eL}) != ({eR})) return 0;\n")
        w("  return 1;\n}\n")
        # R-Aufzaehlung mit Nachschlagen
        w("static void enumR(uint8_t *x){\n  uint8_t key[NKEY]; uint8_t y[NCELL];\n")
        ind = "  "
        for lvl, (c, ops) in enumerate(stR):
            w(f"{ind}for(int v{lvl}=0; v{lvl}<256; v{lvl}++){{ {cname(c)}=v{lvl};\n")
            ind += "  "
            for op, j, cell in ops:
                if op == "d":
                    w(ind + derive_stmt(g, j, cell) + "\n")
                else:
                    w(f"{ind}if({resid_expr(g, j)}) continue;\n")
        for st_ in sepR:
            w(ind + st_ + "\n")
        for i, (eL, eR) in enumerate(conds):
            w(f"{ind}key[{i}] = {eR};\n")
        w(f"{ind}{{ uint64_t h = hkey(key); uint64_t lo=0, hi=ntab; while(lo<hi){{ uint64_t mid=(lo+hi)/2; if(tab[mid].h<h) lo=mid+1; else hi=mid; }}\n")
        w(f"{ind}  for(; lo<ntab && tab[lo].h==h; lo++){{ nmatch++; memcpy(y,x,NCELL);")
        # R-Zellen in y beibehalten, L-Zellen aus Wiederholung
        w(" uint8_t z[NCELL]; memcpy(z,x,NCELL); replayL(z, tab[lo].v);")
        rcells = sorted(kR - kb)
        lcells = sorted(kL - kb)
        w(" for(int q=0;q<NCELL;q++) y[q]=z[q];")  # z enthaelt Basis + L
        w(" {")
        for c in rcells:
            if c not in kL:
                w(f" y[{c}]=x[{c}];")
        w(" }")
        w(" if(post(y)){ emit(y); if(nsol>=maxsol) return; } } }\n")
        for _ in stR:
            ind = ind[:-2]
            w(ind + "}\n")
        w("}\n")
        w("static void solve(uint8_t *x){ ntab=0; enumL(x); qsort(tab, ntab, sizeof(ent_t), cmpent);\n"
          "  ltot += ntab; enumR(x); }\n")
    w("int main(int argc, char **argv){\n"
      "  if(argc<4){ fprintf(stderr,\"aufruf: H TG FV [maxsol]\\n\"); return 2; }\n"
      "  if(hex2(argv[1],H,BW)||hex2(argv[2],TG,BW)||hex2(argv[3],FV,BW)) return 2;\n"
      "  if(argc>4) maxsol = strtoull(argv[4],0,10);\n"
      "  unsigned long long ovstart = 0, ovcount = ~0ULL; int ovhex = 0;\n"
      "  if(argc>5 && strlen(argv[5])==2*NOUT && NOUT>0){ if(hex2(argv[5],OV,NOUT)) return 2; ovhex = 1; ovcount = 1; }\n"
      "  else { if(argc>5) ovstart = strtoull(argv[5],0,10); if(argc>6) ovcount = strtoull(argv[6],0,10); }\n"
      "  static uint8_t x[NCELL]; unsigned long long nbase = 0, nout = (8*NOUT >= 64) ? ~0ULL : (1ULL << (8*NOUT));\n"
      "  for(unsigned long long ov=ovstart; ov<nout && ov-ovstart<ovcount && nsol<maxsol; ov++){\n"
      "    if(!ovhex) for(int i=0;i<NOUT;i++) OV[i]=(i<8)?((ov>>(8*i))&255):0;\n"
      "    memset(x,0,sizeof x);\n"
      "    if(!base(x)) continue;\n"
      "    nbase++; solve(x);\n"
      "  }\n"
      "  if(!nbase){ printf(\"UNERREICHBAR\\n\"); return 3; }\n"
      "  fprintf(stderr, \"basis_ok=%llu ltab=%llu treffer=%llu loesungen=%llu\\n\", nbase, ltot, nmatch, nsol);\n"
      "  return nsol? 0 : 1;\n}\n")
    return "".join(out)
