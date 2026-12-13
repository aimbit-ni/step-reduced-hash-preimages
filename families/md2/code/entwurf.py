"""Automatische Entwurfssuche (Simulated Annealing) fuer MD2-Kompressionsurbilder mit festem H.

Zuege: Raten (Zelle in L oder R), Festlegen (Nachrichtenbyte als freie Wahl), Ableiten/Pruefen (Abschluss),
Tabellieren (L- und R-Liste getrennt, Treffen ueber alle Bedingungen zwischen beiden Seiten).
Kosten in Bytes (log_256): max(|GL|, |GR|, eMatch) + max(0, -eEnd); eEnd = erwartete log_256 Loesungszahl.
Konservativ: Listenaufbau kostet 256^|G| (keine fruehen Pruefungen innerhalb einer Seite angerechnet).
"""
from __future__ import annotations

import argparse
import json
import math
import random
import time

from gitter import Gitter, cid, mitm_eval


def cost_of(res, gL, gR):
    if not res["complete"]:
        return 99.0
    c = max(gL, gR, res["eMatch"]) + max(0, -res["eEnd"])
    return float(c)


def search(N, iters, seed, pool_rows=None):
    rnd = random.Random(seed)
    A = [cid(0, 16 + i) for i in range(16)]
    rows = range(0, N) if pool_rows is None else pool_rows
    pool = [cid(r, k) for r in rows for k in range(16, 48)]
    pool = [c for c in pool if not (c // 48 == 0 and c % 48 >= 32)]  # Kopie der Startzeile ueber A
    base_cache = {}

    def evaluate(state):
        F = tuple(sorted(i for i, c in enumerate(A) if state.get(c) == "F"))
        if F not in base_cache:
            g = Gitter.build(N, F)
            base_cache[F] = (g, g.base())
        g, b = base_cache[F]
        GL = [c for c, v in state.items() if v == "L"]
        GR = [c for c, v in state.items() if v == "R"]
        res = mitm_eval(g, b, GL, GR)
        gL, gR = len(res.pop("GL")), len(res.pop("GR"))
        if res["complete"] and N <= 17:
            assert res["eEnd"] == 17 - N - len(F), (res, F)
        return cost_of(res, gL, gR) + 0.001 * (gL + gR), res

    # Start: alle Nachrichtenbytes geraten, 17-N festgelegt
    state = {}
    nf = max(0, 17 - N)
    for i, c in enumerate(A):
        state[c] = "F" if i < nf else "L"
    cur, cres = evaluate(state)
    best, bstate, bres = cur, dict(state), cres
    T0 = 1.5
    for it in range(iters):
        T = T0 * (1 - it / iters) + 0.05
        new = dict(state)
        c = rnd.choice(pool)
        opts = ["L", "R", None] + (["F"] if c in A else [])
        v = rnd.choice([o for o in opts if o != new.get(c)])
        if v is None:
            new.pop(c, None)
        else:
            new[c] = v
        if rnd.random() < 0.3:  # zweiter Zug
            c2 = rnd.choice(list(new.keys())) if new else c
            v2 = rnd.choice(["L", "R"])
            new[c2] = v2 if new.get(c2) != "F" else "F"
        val, res = evaluate(new)
        if val <= cur or rnd.random() < math.exp((cur - val) / T):
            state, cur, cres = new, val, res
            if val < best:
                best, bstate, bres = val, dict(new), res
    return best, bstate, bres


def describe(state):
    out = {"L": [], "R": [], "F": []}
    for c, v in sorted(state.items()):
        out[v].append([c // 48, c % 48])
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, nargs="+", required=True)
    ap.add_argument("--iters", type=int, default=4000)
    ap.add_argument("--seeds", type=int, default=2)
    a = ap.parse_args()
    for N in a.n:
        t = time.time()
        results = [search(N, a.iters, s) for s in range(a.seeds)]
        best = min(results, key=lambda x: x[0])
        print(json.dumps({"N": N, "kosten_bytes": round(best[0], 3), "bits": round(8 * int(best[0]), 1),
                          "einfach_bytes": N - 1, "res": best[2], "entwurf": describe(best[1]),
                          "sek": round(time.time() - t, 1)}), flush=True)
