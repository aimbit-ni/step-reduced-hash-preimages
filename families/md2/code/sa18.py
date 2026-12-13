"""Entwurfssuche volles MD2 (N = 18, festes H): Simulated Annealing ab dem Muller-artigen Familienentwurf.

Zellmarken: L / R (Seitenraten), O (aeussere Ratezelle, beiden Seiten bekannt, Kosten 256 je Zelle).
Kosten (log_256):  max(o, o - cb + max(gL, gR, eMatch))   mit
  o  = Zahl aeusserer Zellen, cb = zusaetzliche Pruefungen im Basisabschluss (Filter der aeusseren Schleife),
  gL, gR = Seitenratezellen (Listenaufbau 256^g), eMatch = log_256 der Treffer nach dem Treffen.
Gueltig nur, wenn nach dem Treffen alle Zellen bestimmt sind und die Freiheitsbilanz o - cb + eEnd = 0 stimmt
(N = 18, festes H: erwartet 1 Loesung je Ziel).
"""
from __future__ import annotations

import argparse
import json
import math
import random
import time

import os
from gitter import Gitter, cid, mitm_eval, mitm_eval_sep
EVAL = mitm_eval_sep if os.environ.get('MD2_SEP') == '1' else mitm_eval

N = 18


def top(i):
    return cid(0, 16 + i)


def family_start(s=5, x=4, y=0):
    st = {cid(1, 47): "O"}
    for i in range(s):
        st[top(i)] = "L"
    for j in range(x):
        if s + j < 16:
            st[cid(1, 16 + s + j)] = "L"
    for i in range(s, 16):
        st[top(i)] = "R"
    for j in range(y):
        if s - 1 - j >= 0:
            st[cid(1, 32 + s - 1 - j)] = "R"
    return st


class Eval:
    def __init__(self):
        self.cache = {}
        g0 = Gitter.build(N)
        self.c0 = g0.base()[2]

    def __call__(self, state):
        O = tuple(sorted(c for c, v in state.items() if v == "O"))
        if O not in self.cache:
            g = Gitter.build(N, (), O)
            b = g.base()
            self.cache[O] = (g, b)
        g, b = self.cache[O]
        cb = b[2] - self.c0
        o = len(O)
        GL = [c for c, v in state.items() if v == "L"]
        GR = [c for c, v in state.items() if v == "R"]
        res = EVAL(g, b, GL, GR)
        res.pop("trennbar_abgeleitet", None)
        gL, gR = len(res.pop("GL")), len(res.pop("GR"))
        res.update(o=o, cb=cb, gLeff=gL, gReff=gR)
        if not res["complete"]:
            return 99.0, res
        bal = o - cb + res["eEnd"]
        res["bilanz"] = bal
        if bal != 0:
            # Modellfehler oder redundante Zelle: als ungueltig werten, aber melden
            return 98.0, res
        inner = max(gL, gR, res["eMatch"])
        cost = max(o, o - cb + inner)
        return cost + 0.01 * (gL + gR + o), res


def anneal(seed, iters, start):
    rnd = random.Random(seed)
    ev = Eval()
    pool = [cid(r, k) for r in range(0, N) for k in range(16, 48)] + [cid(r, k) for r in range(1, N) for k in range(16)]
    pool = [c for c in pool if not (c // 48 == 0 and c % 48 >= 32)]
    state = dict(start)
    cur, cres = ev(state)
    best = (cur, dict(state), cres)
    for it in range(iters):
        T = 0.6 * (1 - it / iters) + 0.02
        new = dict(state)
        nm = 1 + (rnd.random() < 0.4) + (rnd.random() < 0.2)
        for _ in range(nm):
            if new and rnd.random() < 0.5:
                c = rnd.choice(list(new))
            else:
                c = rnd.choice(pool)
            v = rnd.choice([o for o in ("L", "R", "O", None) if o != new.get(c)])
            if v is None:
                new.pop(c, None)
            else:
                new[c] = v
        val, res = ev(new)
        if val <= cur or rnd.random() < math.exp((cur - val) / T):
            state, cur, cres = new, val, res
            if val < best[0]:
                best = (val, dict(new), res)
    return best


def describe(state):
    out = {"L": [], "R": [], "O": []}
    for c, v in sorted(state.items()):
        out[v].append([c // 48, c % 48])
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--iters", type=int, default=20000)
    a = ap.parse_args()
    t = time.time()
    v, st, res = anneal(a.seed, a.iters, family_start())
    print(json.dumps({"seed": a.seed, "kosten_bytes": round(v, 2), "res": res, "entwurf": describe(st),
                      "sek": round(time.time() - t, 1)}), flush=True)
