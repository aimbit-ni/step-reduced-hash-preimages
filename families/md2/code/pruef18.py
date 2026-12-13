"""Zaehlpruefung am vollen MD2 (N = 18, festes H = 0) fuer Entwurf (s, x, y):
Ein Quellblock liefert Ziel und alle wahren Zellwerte. Alle Ratezellen bis auf kL (L) bzw. kR (R) werden als aeussere
Zellen auf ihre wahren Werte festgelegt (dazu T_1). Vorhersage des Modells fuer diesen verkleinerten Entwurf
(direkt / indirekt) gegen gemessene Treffer; zusaetzlich zufaellige (falsche) Festwerte als Zaehlbasis.
Der echte Block muss bei wahren Festwerten gefunden werden; Loesungen werden mit der Referenz nachgerechnet."""
import hashlib, json, math, random, re, subprocess, sys, time
from pathlib import Path
import gitter as G
from gitter import Gitter, cid, mitm_eval, mitm_eval_sep
from gen_c import generate
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from verifiers import md2 as REF

N = 18


def grid(m: bytes):
    h = bytes(16)
    x = list(h) + list(m) + [a ^ b for a, b in zip(h, m)]
    rows = [list(x)]
    t = 0
    for j in range(N):
        for k in range(48):
            x[k] ^= REF.MD2_S[t]; t = x[k]
        t = (t + j) & 255
        rows.append(list(x))
    return rows


def main(s, x, y, kL, kR, trials, seed):
    G.set_breite(16)
    out = Path(__file__).resolve().parent.parent / "runs" / "pruef18_v2"; out.mkdir(parents=True, exist_ok=True)
    rnd = random.Random(seed)
    GLf = [cid(0, 16 + i) for i in range(s)] + [cid(1, 16 + s + j) for j in range(x) if s + j < 16]
    GRf = [cid(0, 16 + i) for i in range(s, 16)] + [cid(1, 32 + s - 1 - j) for j in range(y) if s - 1 - j >= 0]
    # Teilmenge einmal waehlen (Vorhersage haengt nur von den Positionen ab), dann ueber Quellbloecke wiederholen
    for _ in range(20000):
        freeL = rnd.sample(GLf, kL)
        freeR = rnd.sample(GRf, kR)
        fx = [c for c in GLf + GRf if c not in freeL and c not in freeR]
        gg = Gitter.build(N, (), tuple([cid(1, 47)] + fx)); bb = gg.base()
        pd, ps = mitm_eval(gg, bb, freeL, freeR), mitm_eval_sep(gg, bb, freeL, freeR)
        if pd["complete"] and (pd["eMatch"], ps["eMatch"]) == WANT:
            break
    else:
        print(json.dumps({"keine_passende_teilmenge": True})); return
    print(json.dumps({"teilmenge_L": [[c // 48, c % 48] for c in freeL], "teilmenge_R": [[c // 48, c % 48] for c in freeR],
                      "vorhersage_direkt": pd["eMatch"], "vorhersage_indirekt": ps["eMatch"]}), flush=True)
    for trial in range(trials):
        m = bytes(rnd.getrandbits(8) for _ in range(16))
        rows = grid(m)
        tg = bytes(rows[N][:16])
        assert REF.md2_compress(bytes(16), m, N) == tg
        fixed = [c for c in GLf + GRf if c not in freeL and c not in freeR]
        outer = tuple([cid(1, 47)] + fixed)
        g = Gitter.build(N, (), outer); b = g.base()
        val = lambda c: rows[c // 48][c % 48]
        true_ov = bytes(val(c) for c in outer).hex()
        for sep in (False, True):
            pred = (mitm_eval_sep if sep else mitm_eval)(g, b, freeL, freeR)
            src = generate(N, (), freeL, freeR, outer=outer, sep=sep)
            tag = hashlib.sha256(src.encode()).hexdigest()[:10]
            c = out / f"p18_{tag}.c"; c.write_text(src)
            exe = c.with_suffix("")
            if not exe.exists():
                subprocess.run(["gcc", "-O2", "-Wno-tautological-compare", "-o", str(exe), str(c)], check=True)
            res = {}
            for kind, ovs in (("wahr", [true_ov]),):
                tre = bas = sol = lt = 0
                found = False
                ok = True
                for ov in ovs:
                    p = subprocess.run([str(exe), "00" * 16, tg.hex(), "00" * 16, "1000000", str(ov), "1"],
                                       capture_output=True, text=True)
                    st = dict(re.findall(r"(\w+)=(\d+)", p.stderr))
                    tre += int(st.get("treffer", 0)); bas += int(st.get("basis_ok", 0)); lt += int(st.get("ltab", 0))
                    sols = [l.split()[1] for l in p.stdout.splitlines() if l.startswith("LOESUNG")]
                    sol += len(sols)
                    found |= m.hex() in sols
                    ok &= all(REF.md2_compress(bytes(16), bytes.fromhex(q), N) == tg for q in sols)
                res[kind] = {"basis": bas, "ltab": lt, "treffer": tre, "loesungen": sol, "quelle": found, "ref_ok": ok,
                             "log256_treffer_je_basis": round(math.log(max(tre, 1) / max(bas, 1), 256), 3)}
            rec = {"entwurf": [s, x, y], "versuch": trial, "frei_L": kL, "frei_R": kR,
                   "treffen": "indirekt" if sep else "direkt", "vorhersage_eMatch": pred["eMatch"],
                   "vorhersage_vollstaendig": pred["complete"], **res}
            print(json.dumps(rec), flush=True)


WANT = (0, -1)
if __name__ == "__main__":
    a = list(map(int, sys.argv[1:]))
    if len(a) > 7:
        WANT = (a[7], a[8])
    main(*a[:7])
