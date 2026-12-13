#!/usr/bin/env python3
"""Q8 n33t_laeufer: gleichverteilte Zufallsziele fuer MD5-Kompression N33 (Standard-IV, roher Block, Zustand vor
Feed-forward), VOR jedem Lauf aus einem festen Seed festgelegt.

Ziel i (i = 1..n): state_le_hex = SHA-256("q8-n33t-ziel-20260929-<i>")[:16] als (A, B, C, D) in Little-Endian,
genau das Ausgabeformat von src/reduced_md5_reference.py (struct.pack("<4I", A, B, C, D)).
Registerzuordnung nach 33 Schritten (t = 0..32): A = Q29, D = Q30, C = Q31, B = Q32.
Ausgabe: ziele/ziele.json (Liste), dazu je Ziel ziele/ziel_<tag>.h fuer den Laeufer.
"""
import hashlib
import json
import struct
import sys
from pathlib import Path

SEED_TEXT = "q8-n33t-ziel-20260929"


def ziel(i: int) -> dict:
    raw = hashlib.sha256(f"{SEED_TEXT}-{i}".encode()).digest()[:16]
    a, b, c, d = struct.unpack("<4I", raw)
    return {"index": i, "tag": f"z{i:02d}", "seed_text": f"{SEED_TEXT}-{i}", "state_le_hex": raw.hex(),
            "A": f"{a:08x}", "B": f"{b:08x}", "C": f"{c:08x}", "D": f"{d:08x}",
            "Q29": f"{a:08x}", "Q30": f"{d:08x}", "Q31": f"{c:08x}", "Q32": f"{b:08x}"}


def main() -> int:
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    out = Path(__file__).resolve().parent / "ziele"
    out.mkdir(exist_ok=True)
    ziele = [ziel(i) for i in range(1, n + 1)]
    (out / "ziele.json").write_text(json.dumps({"seed_text": SEED_TEXT, "steps": 33, "ziele": ziele}, indent=1) + "\n")
    for z in ziele:
        (out / f"ziel_{z['tag']}.h").write_text(
            f"// Q8 n33t_laeufer: Ziel {z['tag']} = SHA-256(\"{z['seed_text']}\")[:16] (A,B,C,D LE) -> Q29..Q32\n"
            f"#define TZ29 0x{z['Q29']}u\n#define TZ30 0x{z['Q30']}u\n#define TZ31 0x{z['Q31']}u\n#define TZ32 0x{z['Q32']}u\n")
        print(z["tag"], z["state_le_hex"], "Q29..Q32 =", z["Q29"], z["Q30"], z["Q31"], z["Q32"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
