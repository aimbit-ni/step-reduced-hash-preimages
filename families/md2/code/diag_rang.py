"""Diagnose: Rang der Trefferbedingungen empirisch. Fuer einen Entwurf (freie L-/R-Zellen, Rest auf wahre Werte
eines Quellblocks festgelegt) werden die Schluesselbytes je Seite fuer Zufallsbelegungen berechnet (Python,
Werte entlang der Abschlussreihenfolge). Ausgabe je Bedingung: haengt die L- bzw. R-Seite ueberhaupt von den
freien Zellen ab? Dazu Gesamtrang ueber Stichproben (Zahl verschiedener Schluessel)."""
import json, random, sys
from pathlib import Path
import gitter as G
from gitter import Gitter, cid, mitm_eval, sep_closure
from gen_c import _rel_info
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from verifiers.md2 import MD2_S
from pruef18 import grid
S = MD2_S
SI = [0] * 256
for i, v in enumerate(S): SI[v] = i
N = 18
H = bytes(16)


def derive(g, x, j, c):
    info = _rel_info(g, j)
    if info[0] == "pair0":
        _, A, C = info
        x[c] = x[A] ^ S[0] if c == C else x[C] ^ S[0]; return
    if info[0] == "coup":
        _, X, Y, i = info
        x[c] = x[X] ^ H[i] if c == Y else x[Y] ^ H[i]; return
    _, A, B, C, r, k = info
    bv = (lambda: (x[B] + r - 1) & 255) if k == 0 else (lambda: x[B])
    if c == C: x[C] = x[A] ^ S[bv()]
    elif c == A: x[A] = x[C] ^ S[bv()]
    else:
        v = SI[x[A] ^ x[C]]
        x[B] = (v - (r - 1)) & 255 if k == 0 else v


def resid(g, x, j):
    info = _rel_info(g, j)
    if info[0] == "pair0":
        _, A, C = info; return x[A] ^ S[0] ^ x[C]
    if info[0] == "coup":
        _, X, Y, i = info; return x[X] ^ H[i] ^ x[Y]
    _, A, B, C, r, k = info
    bv = (x[B] + r - 1) & 255 if k == 0 else x[B]
    return x[A] ^ S[bv] ^ x[C]


def side_eval(g, base_known, base_used, fixedvals, guesses, gvals):
    known, used, _, derived = g.closure(base_known | set(guesses), base_used)
    x = dict(fixedvals)
    for c, v in zip(guesses, gvals): x[c] = v
    return known, used, derived, x


def main(kL, kR, seed, want):
    rnd = random.Random(seed)
    from sa18 import family_start
    st = family_start(6, 4, 0)
    GLf = [c for c, v in st.items() if v == "L"]; GRf = [c for c, v in st.items() if v == "R"]
    from gitter import mitm_eval_sep
    for _ in range(20000):
        fl = rnd.sample(GLf, kL); fr = rnd.sample(GRf, kR)
        fx = [c for c in GLf + GRf if c not in fl and c not in fr]
        g = Gitter.build(N, (), tuple([cid(1, 47)] + fx)); b = g.base()
        pd = mitm_eval(g, b, fl, fr)
        if pd["complete"] and pd["eMatch"] == want: break
    m = bytes(rnd.getrandbits(8) for _ in range(16)); rows = grid(m)
    val = lambda c: rows[c // 48][c % 48]
    k0, u0, _, bder = b
    # Basiswerte
    base = {c: val(c) for c in g.public}
    for c, j in bder: derive(g, base, j, c)
    assert all(base[c] == val(c) for c in base), "Basis falsch"
    kL_, uL, cL, dL = g.closure(k0 | set(fl), u0)
    kR_, uR, cR, dR = g.closure(k0 | set(fr), u0)
    kU = kL_ | kR_
    conds = []
    for c in sorted((kL_ & kR_) - k0): conds.append(("gleich", c))
    for j, rel in enumerate(g.rels):
        if j in uL or j in uR or j in u0: continue
        if all(c in kU for c in rel): conds.append(("rel", j))
    print("Entwurf frei L", [(c // 48, c % 48) for c in fl], "frei R", [(c // 48, c % 48) for c in fr],
          "eMatch", pd["eMatch"], "Bedingungen", len(conds), "cL", cL, "cR", cR)

    def keyside(side_known, derived, guesses, gvals, which):
        x = dict(base)
        for c, v in zip(guesses, gvals): x[c] = v
        for c, j in derived: derive(g, x, j, c)
        out = []
        for kind, a in conds:
            if kind == "gleich":
                out.append(x[a])
            else:
                rel = g.rels[a]
                # Teil dieser Seite: Zellen, die diese Seite kennt (gemeinsame Zellen zaehlen zu L)
                info = _rel_info(g, a)
                tot = 0
                if info[0] == "tri":
                    _, A, B, C, r, k = info
                    for q in (A, C):
                        own = (q in kL_) if which == "L" else (q in kR_ and q not in kL_)
                        if own: tot ^= x[q]
                    ownB = (B in kL_) if which == "L" else (B in kR_ and B not in kL_)
                    if ownB:
                        bv = (x[B] + r - 1) & 255 if k == 0 else x[B]; tot ^= S[bv]
                else:
                    cells = info[1:3]; lin = S[0] if info[0] == "pair0" else H[info[3]]
                    for q in cells:
                        own = (q in kL_) if which == "L" else (q in kR_ and q not in kL_)
                        if own: tot ^= x[q]
                    if which == "L": tot ^= lin
                out.append(tot)
        return out

    trueL = keyside(kL_, dL, fl, [val(c) for c in fl], "L")
    trueR = keyside(kR_, dR, fr, [val(c) for c in fr], "R")
    print("wahre Schluessel gleich:", trueL == trueR)
    # Abhaengigkeit je Bedingung
    sampL = [keyside(kL_, dL, fl, [rnd.getrandbits(8) for _ in fl], "L") for _ in range(400)]
    sampR = [keyside(kR_, dR, fr, [rnd.getrandbits(8) for _ in fr], "R") for _ in range(400)]
    for i, cnd in enumerate(conds):
        vl = len({s[i] for s in sampL}); vr = len({s[i] for s in sampR})
        desc = ("gleich", (cnd[1] // 48, cnd[1] % 48)) if cnd[0] == "gleich" else ("rel", [(q // 48, q % 48) for q in g.rels[cnd[1]]])
        print(i, desc, "verschiedene Werte L", vl, "R", vr)
    # Rang ueber 1 Byte freie Zelle variieren: Spaltenrang der L-Schluessel bzgl. jeder freien Zelle
    for side, cells, fn, d in (("L", fl, lambda v: keyside(kL_, dL, fl, v, "L"), None), ("R", fr, lambda v: keyside(kR_, dR, fr, v, "R"), None)):
        base_v = [val(c) for c in cells]
        for t, c in enumerate(cells):
            keys = set()
            for v in range(256):
                vv = list(base_v); vv[t] = v
                keys.add(tuple(fn(vv)))
            print(side, "freie Zelle", (c // 48, c % 48), "verschiedene Schluessel bei 256 Werten:", len(keys))


if __name__ == "__main__":
    main(*map(int, sys.argv[1:]))


def check_internal(kL, kR, seed, want):
    import random
    rnd = random.Random(seed)
    from sa18 import family_start
    from gitter import mitm_eval
    st = family_start(6, 4, 0)
    GLf = [c for c, v in st.items() if v == "L"]; GRf = [c for c, v in st.items() if v == "R"]
    for _ in range(20000):
        fl = rnd.sample(GLf, kL); fr = rnd.sample(GRf, kR)
        fx = [c for c in GLf + GRf if c not in fl and c not in fr]
        g = Gitter.build(N, (), tuple([cid(1, 47)] + fx)); b = g.base()
        pd = mitm_eval(g, b, fl, fr)
        if pd["complete"] and pd["eMatch"] == want: break
    m = bytes(rnd.getrandbits(8) for _ in range(16)); rows = grid(m)
    val = lambda c: rows[c // 48][c % 48]
    k0, u0, _, bder = b
    base = {c: val(c) for c in g.public}
    for c, j in bder: derive(g, base, j, c)
    for side, guesses in (("L", fl), ("R", fr)):
        known, used, ch, der = g.closure(k0 | set(guesses), u0)
        checks = [j for j, t in used.items() if t == "c" and j not in u0]
        print(side, "Pruefungen", [[(q // 48, q % 48) for q in g.rels[j]] for j in checks])
        ok = 0; tot = 0
        for _ in range(2000):
            x = dict(base)
            for c in guesses: x[c] = rnd.getrandbits(8)
            for c, j in der: derive(g, x, j, c)
            tot += 1; ok += all(resid(g, x, j) == 0 for j in checks)
        print(side, "Anteil erfuellt bei Zufallsbelegung", ok, "/", tot)
    # Welche Ausgangszellen sind mit festen Werten bereits bestimmt? wahre Basis vs Abschluss
    print("oeffentliche/aeussere Zellen", len(g.public), "Basisabschluss", len(k0), "Basispruefungen", b[2])


def bilanz(kL, kR, seed, want):
    import random
    rnd = random.Random(seed)
    from sa18 import family_start
    st = family_start(6, 4, 0)
    GLf = [c for c, v in st.items() if v == "L"]; GRf = [c for c, v in st.items() if v == "R"]
    for _ in range(20000):
        fl = rnd.sample(GLf, kL); fr = rnd.sample(GRf, kR)
        fx = [c for c in GLf + GRf if c not in fl and c not in fr]
        g = Gitter.build(N, (), tuple([cid(1, 47)] + fx)); b = g.base()
        pd = mitm_eval(g, b, fl, fr)
        if pd["complete"] and pd["eMatch"] == want: break
    k0, u0, _, _ = b
    kL_, uL, cL, dL = g.closure(k0 | set(fl), u0)
    kR_, uR, cR, dR = g.closure(k0 | set(fr), u0)
    kU = kL_ | kR_
    inside = [j for j, rel in enumerate(g.rels) if j not in u0 and all(c in kU for c in rel)]
    insL = [j for j in inside if all(c in kL_ for c in g.rels[j])]
    insR = [j for j in inside if all(c in kR_ for c in g.rels[j])]
    mixed = [j for j in inside if j not in insL and j not in insR]
    print("|kL\\k0|", len(kL_ - k0), "inside L", len(insL), "-> eL", len(kL_ - k0) - len(insL))
    print("|kR\\k0|", len(kR_ - k0), "inside R", len(insR), "-> eR", len(kR_ - k0) - len(insR))
    both = (kL_ & kR_) - k0
    print("|both|", len(both), "gemischte Relationen", len(mixed), "Relationen in L und R zugleich", len(set(insL) & set(insR)))
    print("freedom(kU) =", len(kU - k0) - len(inside))
    # Relationen ganz in 'both' (zaehlen in L und in R, aber nur einmal in kU)
    inboth = [j for j in inside if all(c in both | k0 for c in g.rels[j])]
    print("Relationen ganz in both|k0:", len(inboth))


def dim_test(kL, kR, seed, want, nR=1 << 17):
    """Ist eine Bereichszelle auf der R-Seite Funktion der uebrigen Randzellen (Kollisionen)? Und L-Bild."""
    import random, collections
    rnd = random.Random(seed)
    from sa18 import family_start
    st = family_start(6, 4, 0)
    GLf = [c for c, v in st.items() if v == "L"]; GRf = [c for c, v in st.items() if v == "R"]
    for _ in range(20000):
        fl = rnd.sample(GLf, kL); fr = rnd.sample(GRf, kR)
        fx = [c for c in GLf + GRf if c not in fl and c not in fr]
        g = Gitter.build(N, (), tuple([cid(1, 47)] + fx)); b = g.base()
        pd = mitm_eval(g, b, fl, fr)
        if pd["complete"] and pd["eMatch"] == want: break
    m = bytes(rnd.getrandbits(8) for _ in range(16)); rows = grid(m)
    val = lambda c: rows[c // 48][c % 48]
    k0, u0, _, bder = b
    base = {c: val(c) for c in g.public}
    for c, j in bder: derive(g, base, j, c)
    kL_, uL, cL, dL = g.closure(k0 | set(fl), u0)
    kR_, uR, cR, dR = g.closure(k0 | set(fr), u0)
    both = sorted((kL_ & kR_) - k0)
    diag = [c for c in both if (c // 48) + (c % 48) == min((q // 48) + (q % 48) for q in both)]
    print("Rand (kleinste Antidiagonale):", [(c // 48, c % 48) for c in diag])
    chkL = [j for j, t in uL.items() if t == "c" and j not in u0]

    def ev(der, guesses, vals):
        x = dict(base)
        for c, v in zip(guesses, vals): x[c] = v
        for c, j in der: derive(g, x, j, c)
        return x
    # L-Bild vollstaendig
    imgL = set()
    import itertools
    for vals in itertools.product(range(256), repeat=len(fl)) if len(fl) <= 2 else ([rnd.getrandbits(8) for _ in fl] for _ in range(1 << 16)):
        x = ev(dL, fl, vals)
        if any(resid(g, x, j) for j in chkL): continue
        imgL.add(tuple(x[c] for c in diag))
    print("L-Bild auf Rand: verschiedene Vektoren", len(imgL))
    # R-Stichprobe: Kollisionen auf je 4 von 5 Randzellen
    samp = [tuple(ev(dR, fr, [rnd.getrandbits(8) for _ in fr])[c] for c in diag) for _ in range(nR)]
    print("R-Stichprobe", len(samp), "verschiedene", len(set(samp)))
    for drop in range(len(diag)):
        d = collections.defaultdict(set)
        for s in samp:
            d[s[:drop] + s[drop + 1:]].add(s[drop])
        coll = [v for v in d.values() if len(v) > 1]
        multi = sum(1 for v in d.values())
        print("ohne", (diag[drop] // 48, diag[drop] % 48), "Gruppen", multi, "Gruppen mit verschiedenen Werten", len(coll))
    # Treffer L-Bild in R-Stichprobe
    hits = sum(1 for s in samp if s in imgL)
    print("R-Stichproben im L-Bild:", hits, "erwartet bei 5 Byte Raum:", round(len(samp) * len(imgL) / 2 ** 40, 4), "bei 4 Byte:", round(len(samp) * len(imgL) / 2 ** 32, 4))
