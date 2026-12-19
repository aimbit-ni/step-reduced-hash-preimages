/*
 * Standalone C11 round-reduced Skein-256-256 and Skein-512-512 (N = 3 / 72)
 * full-UBI preimage solver.
 *
 * Specification: Skein v1.3 (Ferguson et al., 2010), standard UBI chaining
 * CFG (official precomputed IV) -> MSG (FIRST / middle / FINAL) -> OUT (ctr 0),
 * with Threefish truncated to N = 3 rounds inside MSG and OUT.
 *
 * Method:
 *   At N = 3 rounds, Threefish injects only subkey s = 0 before round 0.
 *   1. OUT block inverts in O(1) to recover the required chaining value G.
 *   2. Parameterizing each MSG block via M_i = u_i - K_0(H_i, T_i) decouples
 *      F_{0..2}(u_i) from H_i. On middle blocks (constant t1 = 48 << 56),
 *      a 2-block pair (0, u) maps H -> (H + u + dt) ^ F_{0..2}(u), where
 *      dt[w_t0] = -nb and dt[i] = 0 for all i != w_t0.
 *   3. Skein-256-256 (4-Block Identity-Offset Quad Engine):
 *      Setting u_id = [0, 32, 0, 0] cancels dt[1] = -32 identically, making
 *      quad(H, u_id) = pair(pair(H, u_id), u_id) = H an exact 4-block identity
 *      map with zero t0 drift. Adding a single-word perturbation x * e_w
 *      freezes all 3 other words identically while steering word w bit-by-bit
 *      (b = 1..63 via 1-quad or 2-quad steps; LSBs matched on block 0).
 *   4. Skein-512-512 (Triangular Commutator Cascade):
 *      Single-round basis inputs u_p[j](x) (u[2j] = -x, u[2j+1] = x) yield
 *      F_2-linear 3-round outputs F_{0..2}(u_p[j](x)), so 8-block commutators
 *      (0, u(x), 0, u(-x), 0, u(y), 0, u(-y)) with ctz(x) == ctz(y) cancel all
 *      linear XOR and pure additive terms, isolating carry-XOR steering on
 *      individual pivot words in an 8-stage triangular cascade:
 *      W7 -> (W3^W4 via mid2 e_4) -> W0 -> (W3, W4 via 4-block pairs) ->
 *      W6 -> W1 -> W2 -> W5 (fixed N_TOT cancelling t0 drift identically).
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread skein_n3_solver.c -o skein_n3_solver
 */

#define _POSIX_C_SOURCE 200809L

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* ---------------- Common constants & helpers ---------------- */

static const uint64_t C240 = 0x1BD11BDAA9FC1A22ULL;

static const uint64_t T_MSG_MID   = (48ULL << 56);
static const uint64_t T_MSG_FIRST = (1ULL << 62) | (48ULL << 56);
static const uint64_t T_MSG_FINAL = (1ULL << 63) | (48ULL << 56);
static const uint64_t T_OUT_FLAGS = (1ULL << 62) | (1ULL << 63) | (63ULL << 56);
static const uint64_t T_CFG_FLAGS = (1ULL << 62) | (1ULL << 63) | (4ULL << 56);

static const uint64_t IV256[4] = {
    0xfc9da860d048b449ULL, 0x2fca66479fa7d833ULL,
    0xb33bc3896656840fULL, 0x6a54e920fde8da69ULL
};

static const uint64_t IV512[8] = {
    0x4903adff749c51ceULL, 0x0d95de399746df03ULL,
    0x8fd1934127c79bceULL, 0x9a255629ff352cb1ULL,
    0x5db62599df6ca7b0ULL, 0xeabe394ca9d5c3f4ULL,
    0x991112c71a75b523ULL, 0xae18a40b660fcc33ULL
};

static inline uint64_t rol64(uint64_t x, unsigned r) {
    return (r == 0) ? x : ((x << r) | (x >> (64U - r)));
}

static inline uint64_t ror64(uint64_t x, unsigned r) {
    return (r == 0) ? x : ((x >> r) | (x << (64U - r)));
}

static inline uint64_t load_le64(const uint8_t *p) {
    return ((uint64_t)p[0])       | ((uint64_t)p[1] << 8)  |
           ((uint64_t)p[2] << 16) | ((uint64_t)p[3] << 24) |
           ((uint64_t)p[4] << 32) | ((uint64_t)p[5] << 40) |
           ((uint64_t)p[6] << 48) | ((uint64_t)p[7] << 56);
}

static inline void store_le64(uint8_t *p, uint64_t v) {
    p[0] = (uint8_t)(v);       p[1] = (uint8_t)(v >> 8);
    p[2] = (uint8_t)(v >> 16); p[3] = (uint8_t)(v >> 24);
    p[4] = (uint8_t)(v >> 32); p[5] = (uint8_t)(v >> 40);
    p[6] = (uint8_t)(v >> 48); p[7] = (uint8_t)(v >> 56);
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static uint64_t splitmix64(uint64_t *state) {
    uint64_t z = (*state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static int hex_val(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}

static int parse_hex(const char *s, uint8_t *out, size_t n) {
    if (strlen(s) != n * 2) return 0;
    for (size_t i = 0; i < n; i++) {
        int hi = hex_val(s[2 * i]);
        int lo = hex_val(s[2 * i + 1]);
        if (hi < 0 || lo < 0) return 0;
        out[i] = (uint8_t)((hi << 4) | lo);
    }
    return 1;
}

static void print_hex(const uint8_t *buf, size_t n) {
    for (size_t i = 0; i < n; i++) printf("%02x", buf[i]);
}

/* ---------------- Threefish-256 & Skein-256-256 ---------------- */

static const unsigned R256[8][2] = {
    {14, 16}, {52, 57}, {23, 40}, { 5, 37},
    {25, 33}, {46, 12}, {58, 22}, {32, 32}
};

static void tf256_unkeyed_fwd(uint64_t v[4], int nr) {
    for (int d = 0; d < nr; d++) {
        const unsigned *r = R256[d & 7];
        uint64_t y0 = v[0] + v[1];
        uint64_t y1 = rol64(v[1], r[0]) ^ y0;
        uint64_t y2 = v[2] + v[3];
        uint64_t y3 = rol64(v[3], r[1]) ^ y2;
        v[0] = y0; v[1] = y3; v[2] = y2; v[3] = y1;
    }
}

static void tf256_unkeyed_inv(uint64_t v[4], int nr) {
    for (int d = nr - 1; d >= 0; d--) {
        uint64_t y0 = v[0], y3 = v[1], y2 = v[2], y1 = v[3];
        const unsigned *r = R256[d & 7];
        uint64_t x1 = ror64(y1 ^ y0, r[0]);
        uint64_t x0 = y0 - x1;
        uint64_t x3 = ror64(y3 ^ y2, r[1]);
        uint64_t x2 = y2 - x3;
        v[0] = x0; v[1] = x1; v[2] = x2; v[3] = x3;
    }
}

static void tf256_encrypt(const uint64_t key[4], uint64_t t0, uint64_t t1,
                          const uint64_t pt[4], uint64_t ct[4], int nr) {
    uint64_t kw[5], tw[3], v[4];
    kw[0] = key[0]; kw[1] = key[1]; kw[2] = key[2]; kw[3] = key[3];
    kw[4] = C240 ^ kw[0] ^ kw[1] ^ kw[2] ^ kw[3];
    tw[0] = t0; tw[1] = t1; tw[2] = t0 ^ t1;
    for (int i = 0; i < 4; i++) v[i] = pt[i];
    for (int d = 0; d < nr; d++) {
        if ((d & 3) == 0) {
            unsigned s = (unsigned)(d >> 2);
            v[0] += kw[s % 5];
            v[1] += kw[(s + 1) % 5] + tw[s % 3];
            v[2] += kw[(s + 2) % 5] + tw[(s + 1) % 3];
            v[3] += kw[(s + 3) % 5] + (uint64_t)s;
        }
        const unsigned *r = R256[d & 7];
        uint64_t y0 = v[0] + v[1];
        uint64_t y1 = rol64(v[1], r[0]) ^ y0;
        uint64_t y2 = v[2] + v[3];
        uint64_t y3 = rol64(v[3], r[1]) ^ y2;
        v[0] = y0; v[1] = y3; v[2] = y2; v[3] = y1;
    }
    if ((nr & 3) == 0) {
        unsigned s = (unsigned)(nr >> 2);
        v[0] += kw[s % 5];
        v[1] += kw[(s + 1) % 5] + tw[s % 3];
        v[2] += kw[(s + 2) % 5] + tw[(s + 1) % 3];
        v[3] += kw[(s + 3) % 5] + (uint64_t)s;
    }
    for (int i = 0; i < 4; i++) ct[i] = v[i];
}

static void ubi256(uint64_t H[4], const uint8_t *msg, size_t len, uint64_t btype, int nr) {
    size_t nblocks = (len == 0) ? 1 : ((len + 31) / 32);
    for (size_t b = 0; b < nblocks; b++) {
        uint8_t blk[32];
        memset(blk, 0, sizeof(blk));
        size_t off = b * 32;
        size_t take = (off < len) ? ((len - off > 32) ? 32 : (len - off)) : 0;
        if (take > 0) memcpy(blk, msg + off, take);
        uint64_t m[4], ct[4];
        for (int i = 0; i < 4; i++) m[i] = load_le64(blk + 8 * i);
        uint64_t t0 = (uint64_t)(off + take);
        uint64_t t1 = btype << 56;
        if (b == 0) t1 |= (1ULL << 62);
        if (b + 1 == nblocks) t1 |= (1ULL << 63);
        tf256_encrypt(H, t0, t1, m, ct, nr);
        for (int i = 0; i < 4; i++) H[i] = ct[i] ^ m[i];
    }
}

static void skein256_hash(const uint8_t *msg, size_t len, uint8_t out[32], int nr) {
    uint64_t H[4];
    memcpy(H, IV256, sizeof(H));
    ubi256(H, msg, len, 48, nr);
    uint64_t zero[4] = {0, 0, 0, 0}, ct[4];
    tf256_encrypt(H, 8, T_OUT_FLAGS, zero, ct, nr);
    for (int i = 0; i < 4; i++) store_le64(out + 8 * i, ct[i]);
}

/* ---------------- Threefish-512 & Skein-512-512 ---------------- */

static const unsigned R512[8][4] = {
    {46, 36, 19, 37}, {33, 27, 14, 42},
    {17, 49, 36, 39}, {44,  9, 54, 56},
    {39, 30, 34, 24}, {13, 50, 10, 17},
    {25, 29, 39, 43}, { 8, 35, 56, 22}
};

static void tf512_unkeyed_fwd(uint64_t v[8], int nr) {
    for (int d = 0; d < nr; d++) {
        const unsigned *r = R512[d & 7];
        uint64_t f0 = v[0] + v[1], f1 = rol64(v[1], r[0]) ^ f0;
        uint64_t f2 = v[2] + v[3], f3 = rol64(v[3], r[1]) ^ f2;
        uint64_t f4 = v[4] + v[5], f5 = rol64(v[5], r[2]) ^ f4;
        uint64_t f6 = v[6] + v[7], f7 = rol64(v[7], r[3]) ^ f6;
        v[0] = f2; v[1] = f1; v[2] = f4; v[3] = f7;
        v[4] = f6; v[5] = f5; v[6] = f0; v[7] = f3;
    }
}

static void tf512_unkeyed_inv(uint64_t v[8], int nr) {
    for (int d = nr - 1; d >= 0; d--) {
        uint64_t f2 = v[0], f1 = v[1], f4 = v[2], f7 = v[3];
        uint64_t f6 = v[4], f5 = v[5], f0 = v[6], f3 = v[7];
        const unsigned *r = R512[d & 7];
        uint64_t x1 = ror64(f1 ^ f0, r[0]), x0 = f0 - x1;
        uint64_t x3 = ror64(f3 ^ f2, r[1]), x2 = f2 - x3;
        uint64_t x5 = ror64(f5 ^ f4, r[2]), x4 = f4 - x5;
        uint64_t x7 = ror64(f7 ^ f6, r[3]), x6 = f6 - x7;
        v[0] = x0; v[1] = x1; v[2] = x2; v[3] = x3;
        v[4] = x4; v[5] = x5; v[6] = x6; v[7] = x7;
    }
}

static void tf512_encrypt(const uint64_t key[8], uint64_t t0, uint64_t t1,
                          const uint64_t pt[8], uint64_t ct[8], int nr) {
    uint64_t kw[9], tw[3], v[8];
    uint64_t acc = C240;
    for (int i = 0; i < 8; i++) { kw[i] = key[i]; acc ^= key[i]; v[i] = pt[i]; }
    kw[8] = acc;
    tw[0] = t0; tw[1] = t1; tw[2] = t0 ^ t1;
    for (int d = 0; d < nr; d++) {
        if ((d & 3) == 0) {
            unsigned s = (unsigned)(d >> 2);
            for (int i = 0; i < 5; i++) v[i] += kw[(s + (unsigned)i) % 9];
            v[5] += kw[(s + 5) % 9] + tw[s % 3];
            v[6] += kw[(s + 6) % 9] + tw[(s + 1) % 3];
            v[7] += kw[(s + 7) % 9] + (uint64_t)s;
        }
        const unsigned *r = R512[d & 7];
        uint64_t f0 = v[0] + v[1], f1 = rol64(v[1], r[0]) ^ f0;
        uint64_t f2 = v[2] + v[3], f3 = rol64(v[3], r[1]) ^ f2;
        uint64_t f4 = v[4] + v[5], f5 = rol64(v[5], r[2]) ^ f4;
        uint64_t f6 = v[6] + v[7], f7 = rol64(v[7], r[3]) ^ f6;
        v[0] = f2; v[1] = f1; v[2] = f4; v[3] = f7;
        v[4] = f6; v[5] = f5; v[6] = f0; v[7] = f3;
    }
    if ((nr & 3) == 0) {
        unsigned s = (unsigned)(nr >> 2);
        for (int i = 0; i < 5; i++) v[i] += kw[(s + (unsigned)i) % 9];
        v[5] += kw[(s + 5) % 9] + tw[s % 3];
        v[6] += kw[(s + 6) % 9] + tw[(s + 1) % 3];
        v[7] += kw[(s + 7) % 9] + (uint64_t)s;
    }
    for (int i = 0; i < 8; i++) ct[i] = v[i];
}

static void ubi512(uint64_t H[8], const uint8_t *msg, size_t len, uint64_t btype, int nr) {
    size_t nblocks = (len == 0) ? 1 : ((len + 63) / 64);
    for (size_t b = 0; b < nblocks; b++) {
        uint8_t blk[64];
        memset(blk, 0, sizeof(blk));
        size_t off = b * 64;
        size_t take = (off < len) ? ((len - off > 64) ? 64 : (len - off)) : 0;
        if (take > 0) memcpy(blk, msg + off, take);
        uint64_t m[8], ct[8];
        for (int i = 0; i < 8; i++) m[i] = load_le64(blk + 8 * i);
        uint64_t t0 = (uint64_t)(off + take);
        uint64_t t1 = btype << 56;
        if (b == 0) t1 |= (1ULL << 62);
        if (b + 1 == nblocks) t1 |= (1ULL << 63);
        tf512_encrypt(H, t0, t1, m, ct, nr);
        for (int i = 0; i < 8; i++) H[i] = ct[i] ^ m[i];
    }
}

static void skein512_hash(const uint8_t *msg, size_t len, uint8_t out[64], int nr) {
    uint64_t H[8];
    memcpy(H, IV512, sizeof(H));
    ubi512(H, msg, len, 48, nr);
    uint64_t zero[8] = {0}, ct[8];
    tf512_encrypt(H, 8, T_OUT_FLAGS, zero, ct, nr);
    for (int i = 0; i < 8; i++) store_le64(out + 8 * i, ct[i]);
}

/* ---------------- Skein-256-256 N = 3 / 72 (4-Block Quad Engine) ---------------- */

static inline uint64_t quad_word_step(uint64_t h, uint64_t x, uint64_t c) {
    return (((h + x) ^ c) + x) ^ c;
}

static inline uint64_t eval_c256_word(int w, uint64_t x) {
    uint64_t u[4] = {0, 32ULL, 0, 0};
    u[w] += x;
    tf256_unkeyed_fwd(u, 3);
    return u[w];
}

static int find_quad256_step(int w, int b, uint64_t h,
                             uint64_t *out_x1, uint64_t *out_x2, int *out_cnt,
                             uint64_t *rng) {
    uint64_t low = (1ULL << b) - 1ULL;

    for (int trial = 0; trial < 128; trial++) {
        uint64_t hi = (trial == 0) ? 0ULL : splitmix64(rng);
        uint64_t x = (b < 63) ? ((1ULL << (b - 1)) | (hi << b))
                              : ((1ULL << 62) | ((hi & 1ULL) << 63));
        uint64_t c = eval_c256_word(w, x);
        uint64_t hn = quad_word_step(h, x, c);
        if ((hn & low) == (h & low) && (((hn ^ h) >> b) & 1ULL) == 1ULL) {
            *out_x1 = x; *out_cnt = 1; return 1;
        }
    }

    if (b >= 2) {
        uint64_t low_m1 = (1ULL << (b - 1)) - 1ULL;
        for (int t1 = 0; t1 < 64; t1++) {
            uint64_t hi1 = (t1 == 0) ? 0ULL : splitmix64(rng);
            uint64_t x1 = (1ULL << (b - 2)) | (hi1 << (b - 1));
            uint64_t c1 = eval_c256_word(w, x1);
            uint64_t h1 = quad_word_step(h, x1, c1);
            if ((h1 & low_m1) != (h & low_m1)) continue;
            if ((((h1 ^ h) >> (b - 1)) & 1ULL) != 1ULL) continue;
            for (int t2 = 0; t2 < 64; t2++) {
                uint64_t hi2 = (t2 == 0) ? 0ULL : splitmix64(rng);
                uint64_t x2 = (1ULL << (b - 2)) | (hi2 << (b - 1));
                uint64_t c2 = eval_c256_word(w, x2);
                uint64_t h2 = quad_word_step(h1, x2, c2);
                if ((h2 & low) == (h & low) && (((h2 ^ h) >> b) & 1ULL) == 1ULL) {
                    *out_x1 = x1; *out_x2 = x2; *out_cnt = 2; return 1;
                }
            }
        }
    }

    {
        int sh = (b > 8) ? (b - 8) : 0;
        for (uint64_t m = 1; m < 256; m++) {
            uint64_t x = m << sh;
            uint64_t c = eval_c256_word(w, x);
            uint64_t hn = quad_word_step(h, x, c);
            if ((hn & low) == (h & low) && (((hn ^ h) >> b) & 1ULL) == 1ULL) {
                *out_x1 = x; *out_cnt = 1; return 1;
            }
        }
    }

    return 0;
}

static void emit_block256(uint64_t H[4], uint8_t *buf, size_t *nblocks,
                          const uint64_t u[4], uint64_t t1) {
    uint64_t t0 = (uint64_t)(*nblocks + 1) * 32ULL;
    uint64_t K0[4], M[4], fu[4];
    K0[0] = H[0]; K0[1] = H[1] + t0; K0[2] = H[2] + t1; K0[3] = H[3];
    for (int i = 0; i < 4; i++) { M[i] = u[i] - K0[i]; fu[i] = u[i]; }
    tf256_unkeyed_fwd(fu, 3);
    uint8_t *dst = buf + (*nblocks) * 32;
    for (int i = 0; i < 4; i++) store_le64(dst + 8 * i, M[i]);
    (*nblocks)++;
    for (int i = 0; i < 4; i++) H[i] = fu[i] ^ M[i];
}

static void emit_quad256(uint64_t H[4], uint8_t *buf, size_t *nblocks,
                         int w, uint64_t x) {
    static const uint64_t Z[4] = {0, 0, 0, 0};
    uint64_t u[4] = {0, 32ULL, 0, 0};
    if (w >= 0) u[w] += x;
    emit_block256(H, buf, nblocks, Z, T_MSG_MID);
    emit_block256(H, buf, nblocks, u, T_MSG_MID);
    emit_block256(H, buf, nblocks, Z, T_MSG_MID);
    emit_block256(H, buf, nblocks, u, T_MSG_MID);
}

static int solve_skein256_n3(const uint8_t target[32], uint8_t **out_msg, size_t *out_len) {
    const size_t q_max = 160;
    const size_t n_tot = 1 + 4 * q_max + 1;

    uint64_t y_out[4], G[4];
    for (int i = 0; i < 4; i++) y_out[i] = load_le64(target + 8 * i);
    tf256_unkeyed_inv(y_out, 3);
    G[0] = y_out[0]; G[1] = y_out[1] - 8ULL;
    G[2] = y_out[2] - T_OUT_FLAGS; G[3] = y_out[3];

    uint64_t u_f[4] = {0, 0, 0, 0}, H_goal[4];
    for (int i = 0; i < 4; i++) H_goal[i] = (uint64_t)(0ULL - G[i]);
    H_goal[1] -= (uint64_t)n_tot * 32ULL;
    H_goal[2] -= T_MSG_FINAL;

    uint8_t *buf = (uint8_t *)malloc(n_tot * 32);
    if (!buf) return 0;

    for (uint64_t att = 0; att < 64; att++) {
        uint64_t rng = 0x25600003ULL + att * 0x9e3779b97f4a7c15ULL;
        uint64_t u0[4] = {0}, H[4];
        int lsb_ok = 0;
        for (int tries = 0; tries < 4096; tries++) {
            for (int i = 0; i < 4; i++) u0[i] = splitmix64(&rng);
            uint64_t K0[4] = {IV256[0], IV256[1] + 32ULL, IV256[2] + T_MSG_FIRST, IV256[3]};
            uint64_t M0[4], fu0[4];
            for (int i = 0; i < 4; i++) { M0[i] = u0[i] - K0[i]; fu0[i] = u0[i]; }
            tf256_unkeyed_fwd(fu0, 3);
            int m = 1;
            for (int i = 0; i < 4; i++) {
                if (((fu0[i] ^ M0[i]) & 1ULL) != (H_goal[i] & 1ULL)) { m = 0; break; }
            }
            if (m) { lsb_ok = 1; break; }
        }
        if (!lsb_ok) continue;

        memcpy(H, IV256, sizeof(H));
        size_t nblocks = 0;
        emit_block256(H, buf, &nblocks, u0, T_MSG_FIRST);

        size_t quads_used = 0;
        int ok = 1;
        for (int w = 0; w < 4 && ok; w++) {
            for (int b = 1; b < 64 && ok; b++) {
                if ((((H[w] ^ H_goal[w]) >> b) & 1ULL) == 0ULL) continue;
                uint64_t x1 = 0, x2 = 0;
                int cnt = 0;
                if (!find_quad256_step(w, b, H[w], &x1, &x2, &cnt, &rng)) { ok = 0; break; }
                if (quads_used + (size_t)cnt > q_max) { ok = 0; break; }
                emit_quad256(H, buf, &nblocks, w, x1);
                if (cnt == 2) emit_quad256(H, buf, &nblocks, w, x2);
                quads_used += (size_t)cnt;
            }
        }
        if (!ok) continue;

        while (quads_used < q_max) {
            emit_quad256(H, buf, &nblocks, -1, 0);
            quads_used++;
        }
        emit_block256(H, buf, &nblocks, u_f, T_MSG_FINAL);
        if (nblocks != n_tot) continue;

        uint8_t digest[32];
        skein256_hash(buf, n_tot * 32, digest, 3);
        if (memcmp(digest, target, 32) == 0) {
            *out_msg = buf;
            *out_len = n_tot * 32;
            return 1;
        }
    }
    free(buf);
    return 0;
}

/* ---------------- Skein-512-512 N = 3 / 72 (Triangular Cascade) ---------------- */

typedef struct {
    uint8_t *data;
    size_t nblocks;
    size_t cap;
} MsgBuf512;

static int mb512_init(MsgBuf512 *mb, size_t init_cap) {
    mb->data = (uint8_t *)malloc(init_cap * 64);
    if (!mb->data) return 0;
    mb->nblocks = 0; mb->cap = init_cap;
    return 1;
}

static void mb512_free(MsgBuf512 *mb) {
    free(mb->data); mb->data = NULL; mb->nblocks = 0; mb->cap = 0;
}

static int mb512_push(MsgBuf512 *mb, const uint64_t w[8]) {
    if (mb->nblocks >= mb->cap) {
        size_t ncap = mb->cap * 2;
        uint8_t *nd = (uint8_t *)realloc(mb->data, ncap * 64);
        if (!nd) return 0;
        mb->data = nd; mb->cap = ncap;
    }
    uint8_t *dst = mb->data + mb->nblocks * 64;
    for (int i = 0; i < 8; i++) store_le64(dst + 8 * i, w[i]);
    mb->nblocks++;
    return 1;
}

static inline void emit_block512(uint64_t H[8], MsgBuf512 *mb,
                                 const uint64_t u[8], uint64_t t1) {
    uint64_t t0 = (uint64_t)(mb->nblocks + 1) * 64ULL;
    uint64_t K0[8], M[8], fu[8];
    for (int i = 0; i < 8; i++) K0[i] = H[i];
    K0[5] += t0; K0[6] += t1;
    for (int i = 0; i < 8; i++) { M[i] = u[i] - K0[i]; fu[i] = u[i]; }
    tf512_unkeyed_fwd(fu, 3);
    mb512_push(mb, M);
    for (int i = 0; i < 8; i++) H[i] = fu[i] ^ M[i];
}

static inline void build_up512(uint64_t u[8], int j, uint64_t x) {
    memset(u, 0, 8 * sizeof(uint64_t));
    u[2 * j] = (uint64_t)(0ULL - x);
    u[2 * j + 1] = x;
}

static inline void apply_pair512_sim(const uint64_t H[8], const uint64_t u[8], uint64_t out[8]) {
    uint64_t fu[8];
    for (int i = 0; i < 8; i++) fu[i] = u[i];
    tf512_unkeyed_fwd(fu, 3);
    for (int i = 0; i < 8; i++) {
        uint64_t dt = (i == 5) ? (uint64_t)(0ULL - 64ULL) : 0ULL;
        out[i] = (H[i] + u[i] + dt) ^ fu[i];
    }
}

static inline void apply_comm8_512_sim(const uint64_t H[8], int j,
                                       uint64_t x, uint64_t y, uint64_t out[8]) {
    uint64_t cur[8], nxt[8], u[8];
    uint64_t vals[4] = { x, (uint64_t)(0ULL - x), y, (uint64_t)(0ULL - y) };
    memcpy(cur, H, sizeof(cur));
    for (int k = 0; k < 4; k++) {
        build_up512(u, j, vals[k]);
        apply_pair512_sim(cur, u, nxt);
        memcpy(cur, nxt, sizeof(cur));
    }
    memcpy(out, cur, sizeof(cur));
}

static void emit_pair512(uint64_t H[8], MsgBuf512 *mb, const uint64_t u[8]) {
    static const uint64_t Z[8] = {0};
    emit_block512(H, mb, Z, T_MSG_MID);
    emit_block512(H, mb, u, T_MSG_MID);
}

static void emit_comm8_512(uint64_t H[8], MsgBuf512 *mb, int j, uint64_t x, uint64_t y) {
    uint64_t u[8];
    uint64_t vals[4] = { x, (uint64_t)(0ULL - x), y, (uint64_t)(0ULL - y) };
    for (int k = 0; k < 4; k++) {
        build_up512(u, j, vals[k]);
        emit_pair512(H, mb, u);
    }
}

static int check_comm512_cand(const uint64_t H[8], int j, int target_w,
                              int is_t0_word, size_t n_tot, size_t cur_blocks,
                              int bit_b, uint64_t x, uint64_t y,
                              uint64_t cur_val, uint64_t goal_val,
                              uint64_t lock_mask) {
    uint64_t Hn[8];
    apply_comm8_512_sim(H, j, x, y, Hn);
    for (int w = 0; w < 8; w++) {
        if ((lock_mask & (1ULL << w)) && Hn[w] != H[w]) return 0;
    }
    uint64_t new_val = Hn[target_w];
    if (is_t0_word) {
        uint64_t rem_pairs = (uint64_t)((n_tot - 1 - (cur_blocks + 8)) / 2);
        new_val -= rem_pairs * 64ULL;
    }
    uint64_t low_mask = (bit_b == 0) ? 0ULL : ((1ULL << bit_b) - 1ULL);
    if ((new_val & low_mask) != (cur_val & low_mask)) return 0;
    return (((new_val ^ goal_val) >> bit_b) & 1ULL) == 0ULL;
}

static int steer512_word(uint64_t H[8], MsgBuf512 *mb, int j, int target_w,
                         uint64_t goal_val, uint64_t lock_mask,
                         int is_t0_word, size_t n_tot,
                         const int *rot_hints, int n_hints, uint64_t *rng) {
    for (int b = 0; b < 64; b++) {
        uint64_t cur_val = H[target_w];
        if (is_t0_word) {
            uint64_t rem_pairs = (uint64_t)((n_tot - 1 - mb->nblocks) / 2);
            cur_val -= rem_pairs * 64ULL;
        }
        if ((((cur_val ^ goal_val) >> b) & 1ULL) == 0ULL) continue;
        if (is_t0_word && mb->nblocks + 8 >= n_tot) return 0;

        int found = 0;
        uint64_t bx = 0, by = 0;

        for (int hi = 0; hi < n_hints && !found; hi++) {
            int center = (b - rot_hints[hi]) & 63;
            for (int off = -2; off <= 2 && !found; off++) {
                int c = (center + off) & 63;
                uint64_t x = 1ULL << c;
                for (int d = c + 1; d < 64 && !found; d++) {
                    uint64_t y = x | (1ULL << d);
                    if (check_comm512_cand(H, j, target_w, is_t0_word, n_tot,
                                           mb->nblocks, b, x, y, cur_val, goal_val, lock_mask)) {
                        bx = x; by = y; found = 1; break;
                    }
                    if (check_comm512_cand(H, j, target_w, is_t0_word, n_tot,
                                           mb->nblocks, b, y, x, cur_val, goal_val, lock_mask)) {
                        bx = y; by = x; found = 1; break;
                    }
                }
            }
        }

        for (int c = 0; c < 63 && !found; c++) {
            uint64_t x = 1ULL << c;
            for (int d = c + 1; d < 64 && !found; d++) {
                uint64_t y = x | (1ULL << d);
                if (check_comm512_cand(H, j, target_w, is_t0_word, n_tot,
                                       mb->nblocks, b, x, y, cur_val, goal_val, lock_mask)) {
                    bx = x; by = y; found = 1; break;
                }
                if (check_comm512_cand(H, j, target_w, is_t0_word, n_tot,
                                       mb->nblocks, b, y, x, cur_val, goal_val, lock_mask)) {
                    bx = y; by = x; found = 1; break;
                }
            }
        }

        for (int hi = 0; hi <= n_hints && !found; hi++) {
            int center = (hi < n_hints) ? ((b - rot_hints[hi]) & 63) : b;
            for (int sh = (center > 4 ? center - 4 : 0); sh <= (center < 58 ? center + 2 : 58) && !found; sh++) {
                for (int c = 0; c < sh && !found; c++) {
                    uint64_t x = 1ULL << c;
                    for (uint64_t mask = 1; mask < 32 && !found; mask++) {
                        uint64_t y = x | (mask << sh);
                        if (check_comm512_cand(H, j, target_w, is_t0_word, n_tot,
                                               mb->nblocks, b, x, y, cur_val, goal_val, lock_mask)) {
                            bx = x; by = y; found = 1; break;
                        }
                    }
                }
            }
        }

        for (int trial = 0; trial < 2048 && !found; trial++) {
            int c = (int)(splitmix64(rng) & 63ULL);
            if (c >= 63) continue;
            uint64_t m1 = splitmix64(rng), m2 = splitmix64(rng);
            uint64_t x = (1ULL << c) | ((m1 & m2) << (c + 1));
            uint64_t m3 = splitmix64(rng), m4 = splitmix64(rng);
            uint64_t y = (1ULL << c) | ((m3 & m4) << (c + 1));
            if (x == y) continue;
            if (check_comm512_cand(H, j, target_w, is_t0_word, n_tot,
                                   mb->nblocks, b, x, y, cur_val, goal_val, lock_mask)) {
                bx = x; by = y; found = 1; break;
            }
        }

        if (!found) return 0;
        emit_comm8_512(H, mb, j, bx, by);
    }
    return 1;
}

static int solve_skein512_n3(const uint8_t target[64], uint8_t **out_msg, size_t *out_len) {
    uint64_t y_out[8], G[8];
    for (int i = 0; i < 8; i++) y_out[i] = load_le64(target + 8 * i);
    tf512_unkeyed_inv(y_out, 3);
    for (int i = 0; i < 8; i++) G[i] = y_out[i];
    G[5] -= 8ULL;
    G[6] -= T_OUT_FLAGS;

    static const int hints_w6[2] = {37, 0};
    static const int hints_w1[4] = {46, 15, 29, 43};
    static const int hints_w2[2] = {36, 0};
    static const int hints_w5[4] = {19, 33, 5, 48};

    for (uint64_t att = 0; att < 256; att++) {
        uint64_t rng = 0x51200003ULL + att * 0x9e3779b97f4a7c15ULL;
        uint64_t u_f[8], fu_f[8], M_f[8], K_goal[8], H_goal[8];
        for (int i = 0; i < 8; i++) u_f[i] = splitmix64(&rng);
        memcpy(fu_f, u_f, sizeof(u_f));
        tf512_unkeyed_fwd(fu_f, 3);
        for (int i = 0; i < 8; i++) {
            M_f[i] = fu_f[i] ^ G[i];
            K_goal[i] = u_f[i] - M_f[i];
            H_goal[i] = K_goal[i];
        }
        H_goal[6] -= T_MSG_FINAL;

        MsgBuf512 mb;
        if (!mb512_init(&mb, 2048)) return 0;
        uint64_t H[8];
        memcpy(H, IV512, sizeof(H));

        static const uint64_t Z[8] = {0};
        emit_block512(H, &mb, Z, T_MSG_FIRST);

        /* Stage 1: W7 via u_p[2] */
        {
            uint64_t u[8];
            build_up512(u, 2, ror64(H[7] ^ H_goal[7], 19));
            emit_pair512(H, &mb, u);
        }

        /* Stage 2: W3 ^ W4 via mid2 e_4 */
        {
            uint64_t want_h3 = H[4] ^ (H_goal[3] ^ H_goal[4]);
            uint64_t v2[8] = {0, 0, 0, 0, rol64(want_h3 - H[3], 14), 0, 0, 0};
            tf512_unkeyed_inv(v2, 2);
            emit_pair512(H, &mb, v2);
        }

        /* Stage 3: W0 via u_p[0] */
        {
            uint64_t u[8];
            build_up512(u, 0, H[0] - H_goal[0]);
            emit_pair512(H, &mb, u);
        }

        /* Stage 4: W3 and W4 via 4-block (x, -x) of u_p[0] */
        if ((((H[3] ^ H_goal[3]) >> 46) & 1ULL) != 0ULL) {
            mb512_free(&mb);
            continue;
        }
        for (int j = 1; j < 64; j++) {
            int b = (46 + j) & 63;
            if ((((H[3] ^ H_goal[3]) >> b) & 1ULL) != 0ULL) {
                uint64_t x = 1ULL << (j - 1);
                uint64_t u1[8], u2[8];
                build_up512(u1, 0, x);
                build_up512(u2, 0, (uint64_t)(0ULL - x));
                emit_pair512(H, &mb, u1);
                emit_pair512(H, &mb, u2);
            }
        }
        if (H[0] != H_goal[0] || H[3] != H_goal[3] || H[4] != H_goal[4] || H[7] != H_goal[7]) {
            mb512_free(&mb);
            continue;
        }

        /* Quick LSB check for W6, W1, W2, W5 before investing commutator steps */
        if (((H[6] ^ H_goal[6]) & 1ULL) || ((H[1] ^ H_goal[1]) & 1ULL) ||
            ((H[2] ^ H_goal[2]) & 1ULL)) {
            mb512_free(&mb);
            continue;
        }

        if (!steer512_word(H, &mb, 3, 6, H_goal[6],
                           (1ULL<<0)|(1ULL<<3)|(1ULL<<4)|(1ULL<<7),
                           0, 0, hints_w6, 2, &rng)) {
            mb512_free(&mb); continue;
        }
        if (!steer512_word(H, &mb, 0, 1, H_goal[1],
                           (1ULL<<0)|(1ULL<<3)|(1ULL<<4)|(1ULL<<6)|(1ULL<<7),
                           0, 0, hints_w1, 4, &rng)) {
            mb512_free(&mb); continue;
        }
        if (!steer512_word(H, &mb, 1, 2, H_goal[2],
                           (1ULL<<0)|(1ULL<<1)|(1ULL<<3)|(1ULL<<4)|(1ULL<<6)|(1ULL<<7),
                           0, 0, hints_w2, 2, &rng)) {
            mb512_free(&mb); continue;
        }

        size_t n_tot = mb.nblocks + 560 + 1;
        H_goal[5] = K_goal[5] - (uint64_t)n_tot * 64ULL;
        if (((H[5] ^ H_goal[5]) & 1ULL) != 0ULL) {
            mb512_free(&mb); continue;
        }

        if (!steer512_word(H, &mb, 2, 5, H_goal[5],
                           (1ULL<<0)|(1ULL<<1)|(1ULL<<2)|(1ULL<<3)|(1ULL<<4)|(1ULL<<6)|(1ULL<<7),
                           1, n_tot, hints_w5, 4, &rng)) {
            mb512_free(&mb); continue;
        }

        while (mb.nblocks + 1 < n_tot) emit_pair512(H, &mb, Z);
        emit_block512(H, &mb, u_f, T_MSG_FINAL);

        uint8_t digest[64];
        skein512_hash(mb.data, mb.nblocks * 64, digest, 3);
        if (memcmp(digest, target, 64) == 0) {
            *out_msg = mb.data;
            *out_len = mb.nblocks * 64;
            return 1;
        }
        mb512_free(&mb);
    }
    return 0;
}

/* ---------------- Self-test ---------------- */

static int self_test(void) {
    /* 1. Verify official precomputed IVs against 72-round CFG block */
    {
        uint8_t cfg[32];
        memset(cfg, 0, sizeof(cfg));
        cfg[0] = 'S'; cfg[1] = 'H'; cfg[2] = 'A'; cfg[3] = '3';
        cfg[4] = 1; cfg[5] = 0;
        store_le64(cfg + 8, 256ULL);
        uint64_t zero4[4] = {0}, m4[4], ct4[4];
        for (int i = 0; i < 4; i++) m4[i] = load_le64(cfg + 8 * i);
        tf256_encrypt(zero4, 32, T_CFG_FLAGS, m4, ct4, 72);
        for (int i = 0; i < 4; i++) {
            if ((ct4[i] ^ m4[i]) != IV256[i]) { fprintf(stderr, "IV256 mismatch\n"); return 0; }
        }
        store_le64(cfg + 8, 512ULL);
        uint64_t zero8[8] = {0}, m8[8] = {0}, ct8[8];
        for (int i = 0; i < 4; i++) m8[i] = load_le64(cfg + 8 * i);
        tf512_encrypt(zero8, 32, T_CFG_FLAGS, m8, ct8, 72);
        for (int i = 0; i < 8; i++) {
            if ((ct8[i] ^ m8[i]) != IV512[i]) { fprintf(stderr, "IV512 mismatch\n"); return 0; }
        }
    }

    /* 2. Full 72-round official Skein v1.3 KATs */
    {
        uint8_t got32[32], exp32[32];
        skein256_hash((const uint8_t *)"", 0, got32, 72);
        parse_hex("c8877087da56e072870daa843f176e9453115929094c3a40c463a196c29bf7ba", exp32, 32);
        if (memcmp(got32, exp32, 32) != 0) { fprintf(stderr, "Skein-256-256('') KAT failed\n"); return 0; }

        uint8_t got64[64], exp64[64];
        skein512_hash((const uint8_t *)"", 0, got64, 72);
        parse_hex("bc5b4c50925519c290cc634277ae3d6257212395cba733bbad37a4af0fa06af4"
                  "1fca7903d06564fea7a2d3730dbdb80c1f85562dfcc070334ea4d1d9e72cba7a", exp64, 64);
        if (memcmp(got64, exp64, 64) != 0) { fprintf(stderr, "Skein-512-512('') KAT failed\n"); return 0; }

        const char *fox = "The quick brown fox jumps over the lazy dog";
        skein512_hash((const uint8_t *)fox, strlen(fox), got64, 72);
        parse_hex("94c2ae036dba8783d0b3f7d6cc111ff810702f5c77707999be7e1c9486ff238a"
                  "7044de734293147359b4ac7e1d09cd247c351d69826b78dcddd951f0ef912713", exp64, 64);
        if (memcmp(got64, exp64, 64) != 0) { fprintf(stderr, "Skein-512-512(fox) KAT failed\n"); return 0; }
    }

    /* 3. Round-reduced N = 3 / 72 solves for both 256 and 512 */
    uint8_t z32[32], r32[32], z64[64], r64[64];
    memset(z32, 0, sizeof(z32));
    memset(z64, 0, sizeof(z64));
    for (int i = 0; i < 32; i++) r32[i] = (uint8_t)((i * 37 + 11) & 0xff);
    for (int i = 0; i < 64; i++) r64[i] = (uint8_t)((i * 53 + 29) & 0xff);

    uint8_t *m = NULL; size_t mlen = 0;
    double t0, dt256_z, dt256_r, dt512_z, dt512_r;
    size_t l256_z, l256_r, l512_z, l512_r;

    t0 = now_sec();
    if (!solve_skein256_n3(z32, &m, &mlen)) { fprintf(stderr, "Skein-256 zero solve failed\n"); return 0; }
    dt256_z = (now_sec() - t0) * 1e3; l256_z = mlen; free(m); m = NULL;

    t0 = now_sec();
    if (!solve_skein256_n3(r32, &m, &mlen)) { fprintf(stderr, "Skein-256 rand solve failed\n"); return 0; }
    dt256_r = (now_sec() - t0) * 1e3; l256_r = mlen; free(m); m = NULL;

    t0 = now_sec();
    if (!solve_skein512_n3(z64, &m, &mlen)) { fprintf(stderr, "Skein-512 zero solve failed\n"); return 0; }
    dt512_z = (now_sec() - t0) * 1e3; l512_z = mlen; free(m); m = NULL;

    t0 = now_sec();
    if (!solve_skein512_n3(r64, &m, &mlen)) { fprintf(stderr, "Skein-512 rand solve failed\n"); return 0; }
    dt512_r = (now_sec() - t0) * 1e3; l512_r = mlen; free(m); m = NULL;

    printf("self-test OK (5/5 full 72-round Skein v1.3 IV/KATs + "
           "Skein-256 N=3 [zero=%.3f ms (%zu B), rand=%.3f ms (%zu B)] + "
           "Skein-512 N=3 [zero=%.3f ms (%zu B), rand=%.3f ms (%zu B)])\n",
           dt256_z, l256_z, dt256_r, l256_r, dt512_z, l512_z, dt512_r, l512_r);
    return 1;
}

int main(int argc, char **argv) {
    int do_selftest = 0, mode_512 = -1;
    const char *target_hex = NULL, *out_path = NULL;
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) do_selftest = 1;
        else if (strcmp(argv[i], "--mode") == 0 && i + 1 < argc) {
            const char *m = argv[++i];
            if (strcmp(m, "512") == 0) mode_512 = 1;
            else if (strcmp(m, "256") == 0) mode_512 = 0;
            else { fprintf(stderr, "Unknown --mode %s (use 256 or 512)\n", m); return 1; }
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc) out_path = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) i++;
    }
    if (do_selftest) return self_test() ? 0 : 1;
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <64|128-hex> [--mode 256|512] [--out <file>] [--threads 1]\n", argv[0]);
        return 1;
    }
    size_t tlen = strlen(target_hex);
    if (mode_512 < 0) {
        if (tlen == 64) mode_512 = 0;
        else if (tlen == 128) mode_512 = 1;
        else { fprintf(stderr, "Invalid target length %zu\n", tlen); return 1; }
    }
    uint8_t target[64];
    size_t nbytes = mode_512 ? 64 : 32;
    if (!parse_hex(target_hex, target, nbytes)) { fprintf(stderr, "Invalid hex target\n"); return 1; }

    uint8_t *msg = NULL;
    size_t mlen = 0;
    double t0 = now_sec();
    int ok = mode_512 ? solve_skein512_n3(target, &msg, &mlen)
                      : solve_skein256_n3(target, &msg, &mlen);
    double dt_ms = (now_sec() - t0) * 1e3;
    if (!ok) { fprintf(stderr, "Solve failed\n"); return 1; }

    if (out_path) {
        FILE *f = fopen(out_path, "wb");
        if (!f || fwrite(msg, 1, mlen, f) != mlen) {
            if (f) fclose(f);
            free(msg);
            return 1;
        }
        fclose(f);
    }
    printf("mode=%s\n", mode_512 ? "skein-512-512-n3" : "skein-256-256-n3");
    printf("target=%s\n", target_hex);
    printf("msg_len=%zu\n", mlen);
    printf("elapsed_ms=%.3f\n", dt_ms);
    if (!out_path) { printf("msg_hex="); print_hex(msg, mlen); printf("\n"); }
    free(msg);
    return 0;
}
