"""Vollstaendige lokale Suche (alle Einzelzuege) ab dem Muller-artigen N18-Entwurf, feineres Kostenmass:
W = log2( 256^o * [256^gL + 256^gR] + 256^(o-cb) * 256^eMatch )  (Zeit in Bit, Listenaufbau voll gerechnet).
Zuege: Zelle neu nach L/R/O, Zelle entfernen, Zelle zwischen L/R/O verschieben. Gierig + Gleichstand-Wanderung."""
from __future__ import annotations

import json
import math
import random
import sys

from gitter import cid
from sa18 import Eval, family_start, describe, N

ev = Eval()


def W(state):
    v, res = ev(state)
    if v >= 98:
        return 1e9, res
    o, cb = res["o"], res["cb"]
    gL, gR, eM = res["gLeff"], res["gReff"], res["eMatch"]
    w = math.log2(2 ** (8 * (o + gL)) + 2 ** (8 * (o + gR)) + 2 ** (8 * (o - cb + eM)))
    return w, res


def neighbours(state, pool):
    for c in pool:
        cur = state.get(c)
        for v in ("L", "R", "O", None):
            if v == cur:
                continue
            new = dict(state)
            if v is None:
                new.pop(c, None)
            else:
                new[c] = v
            yield new


def main(seed=0, steps=12):
    rnd = random.Random(seed)
    pool = [cid(r, k) for r in range(0, N) for k in range(16, 48)] + [cid(r, k) for r in range(1, N) for k in range(16)]
    pool = [c for c in pool if not (c // 48 == 0 and c % 48 >= 32)]
    s = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    x = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    state = family_start(s, x, 0)
    w, res = W(state)
    print(json.dumps({"start_bits": round(w, 2), "res": res}), flush=True)
    seen = set()
    for step in range(steps):
        best = (w, None, None)
        ties = []
        for new in neighbours(state, pool):
            key = tuple(sorted(new.items()))
            if key in seen:
                continue
            w2, r2 = W(new)
            if w2 < best[0] - 1e-9:
                best = (w2, new, r2)
            elif abs(w2 - w) < 1e-9:
                ties.append((new, r2))
        seen.add(tuple(sorted(state.items())))
        if best[1] is not None:
            w, state, res = best
            print(json.dumps({"schritt": step, "bits": round(w, 2), "res": res, "entwurf": describe(state)}), flush=True)
        elif ties:
            state, res = rnd.choice(ties)
            print(json.dumps({"schritt": step, "gleichstand": len(ties), "bits": round(w, 2)}), flush=True)
        else:
            print(json.dumps({"schritt": step, "lokales_minimum_bits": round(w, 2)}), flush=True)
            break


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
