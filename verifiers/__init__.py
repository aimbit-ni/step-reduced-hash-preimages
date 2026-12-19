"""Unified zero-dependency verifier package for all 44 step-reduced hash families."""
from __future__ import annotations

from pathlib import Path

from . import ascon, blake, has160, haval, md2, md4, md5, ripemd, sha0, sha1, sha1v, sha256, sha3, sha3_finalists, sha512, sm3, streebog, tiger, whirlpool

FAMILIES = (
    "md5",
    "md4",
    "md2",
    "haval-256-3",
    "haval-128-3",
    "haval-256-4",
    "haval-128-4",
    "haval-256-5",
    "haval-128-5",
    "has160",
    "ripemd-320",
    "ripemd-256",
    "ripemd-160",
    "ripemd-128",
    "ripemd-0",
    "sha1",
    "sha0",
    "sha1v",
    "sha256",
    "sha224",
    "sha512",
    "sha384",
    "sha512-256",
    "sm3",
    "blake2s",
    "blake2b",
    "blake3",
    "blake-256",
    "blake-512",
    "sha3-256",
    "sha3-224",
    "sha3-384",
    "shake128",
    "shake256",
    "ascon-xof128",
    "whirlpool",
    "streebog-256",
    "streebog-512",
    "groestl-256",
    "groestl-512",
    "skein-256",
    "skein-512",
    "jh-256",
    "tiger",
)

_VERIFIERS = {
    "md5": md5.verify_md5,
    "md4": md4.verify_md4,
    "md2": md2.verify_md2,
    "haval-256-3": haval.verify_haval2563,
    "haval-128-3": haval.verify_haval1283,
    "haval-256-4": haval.verify_haval2564,
    "haval-128-4": haval.verify_haval1284,
    "haval-256-5": haval.verify_haval2565,
    "haval-128-5": haval.verify_haval1285,
    "has160": has160.verify_has160,
    "ripemd-320": ripemd.verify_ripemd320,
    "ripemd-256": ripemd.verify_ripemd256,
    "ripemd-160": ripemd.verify_ripemd160,
    "ripemd-128": ripemd.verify_ripemd128,
    "ripemd-0": ripemd.verify_ripemd0,
    "sha1": sha1.verify_sha1,
    "sha0": sha0.verify_sha0,
    "sha1v": sha1v.verify_sha1v,
    "sha256": sha256.verify_sha256,
    "sha224": sha256.verify_sha224,
    "sha512": sha512.verify_sha512,
    "sha384": sha512.verify_sha384,
    "sha512-256": sha512.verify_sha512_256,
    "sm3": sm3.verify_sm3,
    "blake2s": blake.verify_blake2s,
    "blake2b": blake.verify_blake2b,
    "blake3": blake.verify_blake3,
    "blake-256": blake.verify_blake256,
    "blake-512": blake.verify_blake512,
    "sha3-256": sha3.verify_sha3_256,
    "sha3-224": sha3.verify_sha3_224,
    "sha3-384": sha3.verify_sha3_384,
    "shake128": sha3.verify_shake128,
    "shake256": sha3.verify_shake256,
    "ascon-xof128": ascon.verify_ascon_xof128,
    "whirlpool": whirlpool.verify_whirlpool,
    "streebog-256": streebog.verify_streebog256,
    "streebog-512": streebog.verify_streebog512,
    "groestl-256": sha3_finalists.verify_groestl256,
    "groestl-512": sha3_finalists.verify_groestl512,
    "skein-256": sha3_finalists.verify_skein256,
    "skein-512": sha3_finalists.verify_skein512,
    "jh-256": sha3_finalists.verify_jh256,
    "tiger": tiger.verify_tiger,
}


def self_test() -> None:
    md5.self_test()
    md4.self_test()
    md2.self_test()
    has160.self_test()
    ripemd.self_test()
    haval.self_test()
    sha1.self_test()
    sha0.self_test()
    sha256.self_test()
    sha512.self_test()
    sm3.self_test()
    blake.self_test()
    sha3.self_test()
    ascon.self_test()
    whirlpool.self_test()
    streebog.self_test()
    sha3_finalists.self_test()
    tiger.self_test()
    print(
        "self-test ok: RFC 1321 (MD5 + Zaikin N29), RFC 1320 (MD4), RFC 1319 (MD2), "
        "TTAS HAS-160, RIPEMD-320/256/160/128/0, HAVAL-256/128 (3/4/5-pass), "
        "FIPS 180 SHA-0, FIPS 180-4 SHA-1/SHA-256/SHA-224/SHA-512/SHA-384/SHA-512/256, "
        "GB/T 32905-2016 SM3, RFC 7693 BLAKE2s/BLAKE2b, BLAKE3, SHA-3 Finalists "
        "(Keccak/SHA-3, BLAKE, Groestl, Skein, JH), NIST SP 800-232 Ascon, "
        "ISO/IEC 10118-3 Whirlpool, RFC 6986 Streebog-256/512, Tiger"
    )


def verify_family(root: Path, family: str) -> tuple[int, int]:
    fdir = root / "families" / family
    ok, total = _VERIFIERS[family](fdir)
    print(f"[{family:12s}] {ok:3d}/{total:3d} PASS (neg controls N+-1, 1-bit flip verified)")
    return ok, total
