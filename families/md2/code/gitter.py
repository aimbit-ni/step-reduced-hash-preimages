"""MD2 als Gitter aus Byte-Zellen und Dreiecksrelationen (Planungsmodell, keine Werte).

Zelle (r, k): Zustandsbyte X[k] nach r Durchlaeufen, r = 0..N, k = 0..47.
Relation je Durchlauf r und Spalte k:  x[r+1][k] = x[r][k] ^ S[prev],
prev = x[r+1][k-1] (k >= 1), prev = T_r (k = 0) mit T_0 = 0 und T_r = x[r][47] + (r-1).
Jede Relation ist bijektiv in jeder Zelle, wenn die anderen bekannt sind (S ist Permutation).
Kopplung der Startzeile: x[0][32+i] = x[0][16+i] ^ H_i.
Oeffentlich bekannt: x[0][0..15] = H, x[N][0..15] = Ziel.

``closure`` propagiert Bekanntheit: Relation mit genau einer unbekannten Zelle -> Ableiten,
Relation mit keiner unbekannten Zelle (noch nicht verbraucht) -> Pruefung (1 Byte Filter).
Freiheitsgrade = geratene Bytes - Pruefungen.
"""
from __future__ import annotations

from dataclasses import dataclass, field


# Blockbreite n (MD2: 16). Zustand 3n Bytes; verkleinerte Varianten MD2-n nur zur Pruefung des Kostenmodells.
B = 16
W = 48


def set_breite(n: int) -> None:
    global B, W
    B, W = n, 3 * n


def cid(r: int, k: int) -> int:
    return r * W + k


@dataclass
class Gitter:
    N: int
    rels: list[tuple[int, ...]] = field(default_factory=list)
    cell_rels: list[list[int]] = field(default_factory=list)
    public: frozenset[int] = frozenset()

    @classmethod
    def build(cls, N: int, fixed_message_bytes: tuple[int, ...] = (), extra_public: tuple[int, ...] = ()) -> "Gitter":
        g = cls(N)
        ncell = (N + 1) * W
        rels: list[tuple[int, ...]] = []
        for r in range(N):
            for k in range(W):
                a, c = cid(r, k), cid(r + 1, k)
                if k >= 1:
                    rels.append((a, cid(r + 1, k - 1), c))
                elif r == 0:
                    rels.append((a, c))
                else:
                    rels.append((a, cid(r, W - 1), c))
        for i in range(B):
            rels.append((cid(0, B + i), cid(0, 2 * B + i)))
        g.rels = rels
        g.cell_rels = [[] for _ in range(ncell)]
        for j, rel in enumerate(rels):
            for c in rel:
                g.cell_rels[c].append(j)
        pub = {cid(0, k) for k in range(B)} | {cid(N, k) for k in range(B)}
        pub |= {cid(0, B + i) for i in fixed_message_bytes}
        pub |= set(extra_public)  # aeussere Ratezellen (z. B. T_1 bei N = 18): Kosten 256 je Zelle via eEnd
        g.public = frozenset(pub)
        return g

    def closure(self, known0, used0=None):
        """Return (known set, used relations dict rel->'d'/'c', checks, order of derived cells)."""
        known = set(known0)
        used: dict[int, str] = dict(used0 or {})
        unk = [sum(1 for c in rel if c not in known) for rel in self.rels]
        work = [j for j in range(len(self.rels)) if j not in used and unk[j] <= 1]
        checks = 0
        derived: list[tuple[int, int]] = []  # (cell, rel)
        while work:
            j = work.pop()
            if j in used:
                continue
            rel = self.rels[j]
            u = [c for c in rel if c not in known]
            if len(u) == 0:
                used[j] = "c"
                checks += 1
            elif len(u) == 1:
                c = u[0]
                used[j] = "d"
                known.add(c)
                derived.append((c, j))
                for j2 in self.cell_rels[c]:
                    if j2 in used:
                        continue
                    unk[j2] -= 1
                    if unk[j2] <= 1:
                        work.append(j2)
        return known, used, checks, derived

    def base(self):
        return self.closure(self.public)


def effective_guesses(g: Gitter, base, G):
    """Ratezellen in Reihenfolge; Zellen, die aus den vorherigen schon folgen, sind keine eigenen Ratezuege
    (gleiche Freiheitsbilanz, aber ehrlichere Listenkosten und keine ungepruefte Schleife im C-Code)."""
    k0, u0, _, _ = base
    known, used = set(k0), dict(u0)
    out = []
    for c in dict.fromkeys(G):
        if c in known:
            continue
        out.append(c)
        known.add(c)
        known, used, _, _ = g.closure(known, used)
    return out


def mitm_eval(g: Gitter, base, GL, GR):
    """Bewertung eines Meet-in-the-middle-Entwurfs (in Bytes, log_256).

    base = Abschluss der oeffentlichen Werte. GL, GR: disjunkte Mengen geratener Zellen.
    Rueckgabe dict mit Listengroessen, Treffer-Bedingungen, Endfreiheit.
    """
    k0, u0, _, _ = base
    GL = effective_guesses(g, base, GL)
    GR = [c for c in effective_guesses(g, base, GR) if c not in GL]
    kL, uL, cL, _ = g.closure(k0 | set(GL), u0)
    kR, uR, cR, _ = g.closure(k0 | set(GR), u0)
    kU = kL | kR

    def freedom(K):
        inside = sum(1 for j, rel in enumerate(g.rels) if j not in u0 and all(c in K for c in rel))
        return len(K - k0) - inside

    eMatch = freedom(kU)
    used = dict(uL)
    used.update(uR)
    for j, rel in enumerate(g.rels):
        if j not in used and all(c in kU for c in rel):
            used[j] = "m"
    kA, uA, cA, _ = g.closure(kU, used)
    eEnd = freedom(kA)
    allknown = len(kA) == len(g.cell_rels)
    eL = len(GL) - cL
    eR = len(GR) - cR
    return {
        "gL": len(GL), "cL": cL, "eL": eL,
        "gR": len(GR), "cR": cR, "eR": eR,
        "match": eL + eR - eMatch, "eMatch": eMatch, "post": eMatch - eEnd, "eEnd": eEnd,
        "GL": GL, "GR": GR,
        "complete": allknown, "unknown": len(g.cell_rels) - len(kA),
    }


def sbox_input(g: Gitter, j: int):
    """Zelle, die in Relation j durch die S-Box geht (None fuer lineare Paare/Kopplungen)."""
    rel = g.rels[j]
    if j < g.N * W and len(rel) == 3:
        return rel[1]
    return None


def mitm_eval_sep(g: Gitter, base, GL, GR):
    """Wie mitm_eval, aber mit indirektem Treffen: Zellen der Form f_L ^ f_R ('trennbar') werden abgeleitet,
    solange sie nicht als S-Box-Eingang dienen; jede Relation, deren S-Box-Eingang rein (L, R oder oeffentlich)
    ist, liefert eine trennbare Trefferbedingung."""
    k0, u0, _, _ = base
    GL = effective_guesses(g, base, GL)
    GR = [c for c in effective_guesses(g, base, GR) if c not in GL]
    kL, uL, cL, _ = g.closure(k0 | set(GL), u0)
    kR, uR, cR, _ = g.closure(k0 | set(GR), u0)
    pure = kL | kR  # rein bekannt (eine Seite oder oeffentlich)
    known = set(pure)
    used = set(uL) | set(uR) | set(u0)
    # trennbarer Abschluss
    changed = True
    while changed:
        changed = False
        for j, rel in enumerate(g.rels):
            if j in used:
                continue
            unk = [c for c in rel if c not in known]
            sb = sbox_input(g, j)
            if len(unk) == 1:
                c = unk[0]
                if sb is None:
                    ok = True
                elif c == sb:
                    others = [x for x in rel if x != sb]
                    ok = all(x in pure for x in others) and (all(x in kL for x in others) or all(x in kR for x in others))
                else:
                    ok = sb in pure
                if ok:
                    known.add(c)
                    if sb is not None and c == sb:
                        pure.add(c)
                    used.add(j)
                    changed = True
    usable = 0
    for j, rel in enumerate(g.rels):
        if j in u0:
            continue
        if all(c in known for c in rel):
            sb = sbox_input(g, j)
            if sb is None or sb in pure:
                usable += 1
    eMatch = len(known - k0) - usable
    # danach alles (auch nichttrennbares) propagieren
    usedall = {j: "x" for j in range(len(g.rels)) if all(c in known for c in g.rels[j])}
    kA, uA, cA, _ = g.closure(known, usedall)
    inside = sum(1 for j, rel in enumerate(g.rels) if j not in u0 and all(c in kA for c in rel))
    eEnd = len(kA - k0) - inside
    eL, eR = len(GL) - cL, len(GR) - cR
    return {"gL": len(GL), "cL": cL, "eL": eL, "gR": len(GR), "cR": cR, "eR": eR,
            "match": eL + eR - eMatch, "eMatch": eMatch, "eEnd": eEnd,
            "GL": GL, "GR": GR, "complete": len(kA) == len(g.cell_rels), "unknown": len(g.cell_rels) - len(kA),
            "trennbar_abgeleitet": len(known - (kL | kR))}


def sep_closure(g: Gitter, k0, u0, kL, uL, kR, uR):
    """Trennbarer Abschluss mit Buchfuehrung fuer die Codeerzeugung.
    Rueckgabe: side (Zelle -> 'L'/'R' fuer reine Zellen; oeffentliche zaehlen als 'L'), seps (Liste (Zelle, Relation)
    in Ableitungsreihenfolge), conds (Relationen mit trennbarem Rest, die nicht verbraucht wurden und nicht ganz in
    kL|kR liegen), known (alle bekannten Zellen)."""
    side = {}
    for c in kR:
        side[c] = "R"
    for c in kL:
        side[c] = "L"
    known = set(kL | kR)
    used = set(uL) | set(uR) | set(u0)
    seps = []
    changed = True
    while changed:
        changed = False
        for j, rel in enumerate(g.rels):
            if j in used:
                continue
            unk = [c for c in rel if c not in known]
            if len(unk) != 1:
                continue
            c = unk[0]
            sb = sbox_input(g, j)
            if sb is None:
                ok = True
            elif c == sb:
                others = [x for x in rel if x != sb]
                sides = {side.get(x) for x in others}
                ok = None not in sides and len(sides) == 1
                if ok:
                    side[c] = sides.pop()
            else:
                ok = sb in side
            if ok:
                known.add(c)
                used.add(j)
                seps.append((c, j))
                changed = True
    kU = kL | kR
    conds = []
    for j, rel in enumerate(g.rels):
        if j in used or all(c in kU for c in rel):
            continue
        if all(c in known for c in rel):
            sb = sbox_input(g, j)
            if sb is None or sb in side:
                conds.append(j)
    return side, seps, conds, known
