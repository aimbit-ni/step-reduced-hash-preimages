"""Pruefung des Kostenmodells an MD2-n: derselbe Entwurf einmal mit direktem, einmal mit indirektem Treffen.
Gemessen: Basis-Durchlaeufe, L-Tabelleneintraege, Treffer (Kandidaten nach dem Treffen), Loesungen.
Vorhersage: Treffer ~ basis_ok * 256^eMatch (+ echte Loesungen). Jede Loesung wird mit einer eigenen
MD2-n-Referenz (unten, unabhaengig vom C-Code) nachgerechnet."""
import json, random, re, subprocess, sys, time, hashlib
from pathlib import Path
import gitter as G
from gitter import Gitter, cid, mitm_eval, mitm_eval_sep
from gen_c import generate
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from verifiers.md2 import MD2_S as S  # nur Tabelle

def md2n(h, m, n, passes):
    x = list(h) + list(m) + [a ^ b for a, b in zip(h, m)]
    t = 0
    for j in range(passes):
        for k in range(3 * n):
            x[k] ^= S[t]; t = x[k]
        t = (t + j) & 255
    return bytes(x[:n])

def run(n, s, x, y, sep, ziele, out, nouter=None):
    G.set_breite(n); N = n + 2; B = n
    GL = [cid(0, B+i) for i in range(s)] + [cid(1, B+s+j) for j in range(x) if s+j < B]
    GR = [cid(0, B+i) for i in range(s, B)] + [cid(1, 2*B+s-1-j) for j in range(y) if s-1-j >= 0]
    O = (cid(1, 3*n-1),)
    g = Gitter.build(N, (), O); b = g.base()
    pred = (mitm_eval_sep if sep else mitm_eval)(g, b, GL, GR)
    src = generate(N, (), GL, GR, outer=O, sep=sep)
    tag = hashlib.sha256(src.encode()).hexdigest()[:10]
    c = out / f"md2n{n}_{s}{x}{y}_{'sep' if sep else 'dir'}_{tag}.c"; c.write_text(src)
    exe = c.with_suffix("")
    subprocess.run(["gcc", "-O2", "-Wno-tautological-compare", "-o", str(exe), str(c)], check=True)
    for z in range(ziele):
        rnd = random.Random(f"md2n-{n}-{z}")
        msrc = bytes(rnd.getrandbits(8) for _ in range(n))
        tg = md2n(bytes(n), msrc, n, N)
        t0 = time.time()
        args = [str(exe), "00"*n, tg.hex(), "00"*n, "1000000000"]
        if nouter is not None:
            args += ["0", str(nouter)]
        p = subprocess.run(args, capture_output=True, text=True)
        dt = time.time() - t0
        st = dict(re.findall(r"(\w+)=(\d+)", p.stderr))
        sols = [l.split()[1] for l in p.stdout.splitlines() if l.startswith("LOESUNG")]
        ok = all(md2n(bytes(n), bytes.fromhex(m), n, N) == tg for m in sols)
        rec = {"modus": "zaehlen" if nouter is not None else "loesen", "aeussere_werte": nouter or 256, "n": n, "N": N, "entwurf": [s, x, y], "treffen": "indirekt" if sep else "direkt", "ziel": z,
               "vorhersage_eMatch": pred["eMatch"], "gL": len(pred["GL"]), "gR": len(pred["GR"]),
               "basis_ok": int(st.get("basis_ok", 0)), "ltab": int(st.get("ltab", 0)),
               "treffer": int(st.get("treffer", 0)), "loesungen": len(sols), "quelle_gefunden": msrc.hex() in sols,
               "alle_referenz_ok": ok, "sek": round(dt, 2)}
        bo = max(1, rec["basis_ok"])
        rec["treffer_je_basis_log256"] = round(__import__("math").log(max(1, rec["treffer"]) / bo, 256), 3)
        print(json.dumps(rec), flush=True)

if __name__ == "__main__":
    out = Path(__file__).resolve().parent.parent / "runs" / "pruef_breite"; out.mkdir(parents=True, exist_ok=True)
    n, s, x, y, ziele, nouter = map(int, sys.argv[1:7])
    for sep in (False, True):
        run(n, s, x, y, sep, ziele, out, nouter)       # Zaehltest auf den ersten nouter Werten der t-Zelle
    run(n, s, x, y, True, ziele, out, None)            # Loesetest: indirektes Treffen, alle 256 Werte
