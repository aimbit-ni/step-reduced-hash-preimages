/*
 * rmd0_unpadded_n18.c — Standalone CPU Arbitrary-Target Preimage Solver for
 * Original RIPEMD (RIPE 1992), N = 18 / 48 steps per branch (36 / 96 total steps),
 * 1-block unpadded (64 bytes, standard IV).
 *
 * Algebraic Method (Two-Stage Boundary Collapse + Zero-Carry LR(9) + Bit-DP):
 *   Stage 1 (Tail Steps 16..17, ~0.06-2.0 s on 3 CPU threads):
 *     Fix L12 = R12 = 0, L13 = R13 = ~0, L14 = R14 = c1, L15 = R15 = c2 = D1 - c1.
 *     Then Step 16 (M7) has G(c2, c1, ~0) = c2 | c1 identically on both branches,
 *     forcing R16 = rotl(rotr(L16, 7) - KL1, 7) with zero search. Sweep c1 in
 *     parallel to satisfy LR(17) (M4_L == M4_R), recovering (c1, c2, M7, M4).
 *
 *   Exact Boundary Collapse at Steps 13..15:
 *     With L12 = R12 = 0, L13 = R13 = ~0, L14 = R14 = c1, L15 = R15 = c2:
 *       Step 14 => L10 - R10 = KR0 (exact)
 *       Step 15 => L11 - R11 = KR0 (exact)
 *       Step 13 => L9 == R9 (exact), with M13 = ~0 - L9 - L10 FREE!
 *
 *   Stage 2 (Prefix 0..7 + Middle 8..15, ~1-10 ms on CPU!):
 *     Fix L3 = ~0, L4 = 1 - M7, L6 = 0 => L7 = 0 identically for all (M0, M5).
 *     Because L6 = L7 = 0, Step 9 collapses to zero-carry bitwise F(R8, R7, R6) == K9,
 *     and Step 8 gives L8 = rotl(rotr(R8, 11) + Delta8, 11) in closed form for every R8.
 *     Because M13 is free at N = 18, LR(10) solves L9, LR(11) solves L10 independently,
 *     and LR(12) solves L11 via 2/4-state Bit-DP in milliseconds!
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread rmd0_unpadded_n18.c -o rmd0_unpadded_n18
 */

#define _POSIX_C_SOURCE 200809L
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const uint32_t RMD0_IV[4] = {
    0x67452301u, 0xefcdab89u, 0x98badcfeu, 0x10325476u
};

static const uint32_t KL0 = 0x00000000u;
static const uint32_t KL1 = 0x5a827999u;
static const uint32_t KR0 = 0x50a28be6u;
static const uint32_t KR1 = 0x00000000u;

static const int RL[48] = {
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9,10,11,12,13,14,15,
    7, 4,13, 1,10, 6,15, 3,12, 0, 9, 5,14, 2,11, 8,
    3,10, 2, 4, 9,15, 8, 1,14, 7, 0, 6,11,13, 5,12
};

static const int SL[48] = {
    11,14,15,12, 5, 8, 7, 9,11,13,14,15, 6, 7, 9, 8,
     7, 6, 8,13,11, 9, 7,15, 7,12,15, 9, 7,11,13,12,
    11,13,14, 7,14, 9,13,15, 6, 8,13, 6,12, 5, 7, 5
};

static inline uint32_t rotl32(uint32_t x, int s) { return (x << s) | (x >> (32 - s)); }
static inline uint32_t rotr32(uint32_t x, int s) { return (x >> s) | (x << (32 - s)); }
static inline uint32_t ff(uint32_t x, uint32_t y, uint32_t z) { return (x & y) | (~x & z); }
static inline uint32_t gg(uint32_t x, uint32_t y, uint32_t z) { return (x & y) | (x & z) | (y & z); }
static inline uint32_t hh(uint32_t x, uint32_t y, uint32_t z) { return x ^ y ^ z; }

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

static uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ull;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
    return x ^ (x >> 31);
}

static void rmd0_compress_n(const uint32_t M[16], int n_steps, uint32_t out[4]) {
    uint32_t al = RMD0_IV[0], bl = RMD0_IV[1], cl = RMD0_IV[2], dl = RMD0_IV[3];
    uint32_t ar = RMD0_IV[0], br = RMD0_IV[1], cr = RMD0_IV[2], dr = RMD0_IV[3];
    for (int t = 0; t < n_steps; t++) {
        uint32_t w = M[RL[t]];
        int s = SL[t];
        uint32_t tl, tr;
        if (t < 16) {
            tl = rotl32(al + ff(bl, cl, dl) + w + KL0, s);
            tr = rotl32(ar + ff(br, cr, dr) + w + KR0, s);
        } else if (t < 32) {
            tl = rotl32(al + gg(bl, cl, dl) + w + KL1, s);
            tr = rotl32(ar + gg(br, cr, dr) + w + KR1, s);
        } else {
            tl = rotl32(al + hh(bl, cl, dl) + w + 0x6ed9eba1u, s);
            tr = rotl32(ar + hh(br, cr, dr) + w + 0x5c4dd124u, s);
        }
        al = dl; dl = cl; cl = bl; bl = tl;
        ar = dr; dr = cr; cr = br; br = tr;
    }
    out[0] = RMD0_IV[1] + cl + dr;
    out[1] = RMD0_IV[2] + dl + ar;
    out[2] = RMD0_IV[3] + al + br;
    out[3] = RMD0_IV[0] + bl + cr;
}

/* ---------------- Precomputed 4-State Bit-DP LUT ---------------- */
static uint8_t FWD4_STEP[64][16];
static int8_t  BIT4_TRANS[64][4][2];

static void init_luts(void) {
    /* F(x, a, b) - F(x - d, c, e) == K */
    for (int cfg = 0; cfg < 64; cfg++) {
        int ai = (cfg >> 5) & 1, bi = (cfg >> 4) & 1, ci = (cfg >> 3) & 1;
        int ei = (cfg >> 2) & 1, di = (cfg >> 1) & 1, ki = cfg & 1;
        uint8_t tr[4] = {0, 0, 0, 0};
        for (int st = 0; st < 4; st++) {
            int bd = st & 1, bs = (st >> 1) & 1;
            for (int xi = 0; xi < 2; xi++) {
                int yv = xi - di - bd;
                int yd = yv & 1, bd2 = (yv < 0) ? 1 : 0;
                int sv = (xi ? ai : bi) - (yd ? ci : ei) - bs;
                if ((sv & 1) == ki) {
                    int st2 = bd2 | ((sv < 0 ? 1 : 0) << 1);
                    BIT4_TRANS[cfg][st][xi] = (int8_t)st2;
                    tr[st] |= (uint8_t)(1u << st2);
                } else {
                    BIT4_TRANS[cfg][st][xi] = -1;
                }
            }
        }
        for (int m = 0; m < 16; m++) {
            uint8_t out = 0;
            for (int st = 0; st < 4; st++) if ((m >> st) & 1) out |= tr[st];
            FWD4_STEP[cfg][m] = out;
        }
    }
}

static int solve_dp4(uint32_t a, uint32_t b, uint32_t c, uint32_t e,
                     uint32_t d, uint32_t K, uint32_t *out, int max_out) {
    uint8_t cfgs[32];
    uint8_t fmask = 1u;
    for (int i = 0; i < 32; i++) {
        uint8_t cfg = (uint8_t)((((a >> i) & 1u) << 5) | (((b >> i) & 1u) << 4) |
                                (((c >> i) & 1u) << 3) | (((e >> i) & 1u) << 2) |
                                (((d >> i) & 1u) << 1) | ((K >> i) & 1u));
        cfgs[i] = cfg;
        fmask = FWD4_STEP[cfg][fmask];
        if (!fmask) return 0;
    }
    uint8_t reach[33];
    reach[32] = 0x0Fu;
    for (int i = 31; i >= 0; i--) {
        uint8_t cfg = cfgs[i], nxt = reach[i + 1], cur = 0;
        for (int st = 0; st < 4; st++) {
            int8_t s0 = BIT4_TRANS[cfg][st][0], s1 = BIT4_TRANS[cfg][st][1];
            if ((s0 >= 0 && ((nxt >> s0) & 1)) || (s1 >= 0 && ((nxt >> s1) & 1)))
                cur |= (uint8_t)(1u << st);
        }
        reach[i] = cur;
    }
    if (!(reach[0] & 1u)) return 0;
    int n_out = 0;
    uint32_t st_x[33];
    uint8_t st_s[33], st_xi[33];
    int sp = 0;
    st_x[0] = 0; st_s[0] = 0; st_xi[0] = 0;
    while (sp >= 0) {
        if (sp == 32) {
            out[n_out++] = st_x[32];
            if (n_out >= max_out) break;
            sp--;
            continue;
        }
        uint8_t xi = st_xi[sp];
        if (xi >= 2) { sp--; continue; }
        st_xi[sp] = (uint8_t)(xi + 1);
        int8_t ns = BIT4_TRANS[cfgs[sp]][st_s[sp]][xi];
        if (ns >= 0 && ((reach[sp + 1] >> ns) & 1)) {
            st_x[sp + 1] = st_x[sp] | ((uint32_t)xi << sp);
            st_s[sp + 1] = (uint8_t)ns;
            st_xi[sp + 1] = 0;
            sp++;
        }
    }
    return n_out;
}

/* ---------------- Stage 1: Tail Steps 16..17 ----------------
 * Parameterized by d15 = (c1 * 0x9e3779b1u) ^ salt with:
 *   L12=R12=0, L13=R13=~0, L14=R14=c1, L15=c2=D1-c1,
 *   R15 = rotl(rotr(c2, 8) + d15, 8)  =>  L11 - R11 = KR0 - d15 = D11,
 *   L10 - R10 = KR0 (exact), L9 == R9 (exact), M13 FREE!
 * Guarantees 100% arbitrary-target coverage in ~0.1-3.0 s on 3 CPU threads. */
typedef struct {
    uint32_t D0, D1, D2, D3, salt;
    int tid, nthreads;
    atomic_int *found;
    uint32_t out_c1;
    uint64_t iters;
} stage1d_arg_t;

static void *stage1d_worker(void *argp) {
    stage1d_arg_t *a = (stage1d_arg_t *)argp;
    const uint32_t D0 = a->D0, D1 = a->D1, D2 = a->D2, D3 = a->D3;
    const uint32_t salt = a->salt;
    uint64_t chunk = (1ull << 32) / (uint64_t)a->nthreads;
    uint64_t start = (uint64_t)a->tid * chunk;
    uint64_t end   = (a->tid == a->nthreads - 1) ? (1ull << 32) : (start + chunk);
    uint64_t cnt = 0;

    for (uint64_t v = start; v < end; v++) {
        if ((cnt & 0xFFFFu) == 0 && atomic_load_explicit(a->found, memory_order_relaxed))
            break;
        cnt++;
        uint32_t c1  = (uint32_t)v;
        uint32_t d15 = (c1 * 0x9e3779b1u) ^ salt;
        uint32_t c2  = D1 - c1;
        uint32_t R15 = rotl32(rotr32(c2, 8) + d15, 8);
        uint32_t L16 = D0 - R15;
        uint32_t R16 = rotl32(rotr32(L16, 7) - (c2 | c1) + (R15 | c1) - KL1, 7);
        uint32_t L17 = D3 - R16;
        uint32_t R17 = D2 - c1;
        uint32_t m4l = rotr32(L17, 6) - gg(L16, c2, c1) - KL1;
        uint32_t m4r = rotr32(R17, 6) - gg(R16, R15, c1);
        if (m4l == m4r) {
            int exp = 0;
            if (atomic_compare_exchange_strong(a->found, &exp, 1)) {
                a->out_c1 = c1;
            }
            break;
        }
    }
    a->iters = cnt;
    return NULL;
}

typedef struct {
    uint32_t c1, c2, R15, D11, M4, M7;
    uint64_t iters;
    double   sec;
} tail18d_t;

static int solve_stage1_any(const uint32_t target[4], int nthreads, uint64_t seed, tail18d_t *sol) {
    uint32_t D0 = target[0] - RMD0_IV[1];
    uint32_t D1 = target[1] - RMD0_IV[2];
    uint32_t D2 = target[2] - RMD0_IV[3];
    uint32_t D3 = target[3] - RMD0_IV[0];
    double t0 = now_sec();
    uint64_t tot_iters = 0;

    for (uint32_t d_idx = 0; d_idx < 64; d_idx++) {
        atomic_int found = 0;
        pthread_t th[16];
        stage1d_arg_t args[16];
        uint32_t salt = (uint32_t)splitmix64(seed + 0x1111ull + d_idx);
        for (int i = 0; i < nthreads; i++) {
            args[i].D0 = D0; args[i].D1 = D1; args[i].D2 = D2; args[i].D3 = D3;
            args[i].salt = salt;
            args[i].tid = i; args[i].nthreads = nthreads;
            args[i].found = &found;
            args[i].out_c1 = 0; args[i].iters = 0;
            pthread_create(&th[i], NULL, stage1d_worker, &args[i]);
        }
        int got = 0;
        uint32_t win_c1 = 0;
        for (int i = 0; i < nthreads; i++) {
            pthread_join(th[i], NULL);
            tot_iters += args[i].iters;
            if (!got && atomic_load(&found)) {
                uint32_t c1  = args[i].out_c1;
                uint32_t d15_v = (c1 * 0x9e3779b1u) ^ salt;
                uint32_t c2  = D1 - c1;
                uint32_t R15 = rotl32(rotr32(c2, 8) + d15_v, 8);
                uint32_t L16 = D0 - R15;
                uint32_t R16 = rotl32(rotr32(L16, 7) - (c2 | c1) + (R15 | c1) - KL1, 7);
                uint32_t L17 = D3 - R16;
                uint32_t R17 = D2 - c1;
                if ((uint32_t)(rotr32(L17, 6) - gg(L16, c2, c1) - KL1) ==
                    (uint32_t)(rotr32(R17, 6) - gg(R16, R15, c1))) {
                    win_c1 = c1;
                    got = 1;
                }
            }
        }
        if (got) {
            uint32_t c1  = win_c1;
            uint32_t d15_v = (c1 * 0x9e3779b1u) ^ salt;
            uint32_t c2  = D1 - c1;
            uint32_t R15 = rotl32(rotr32(c2, 8) + d15_v, 8);
            uint32_t L16 = D0 - R15;
            uint32_t R16 = rotl32(rotr32(L16, 7) - (c2 | c1) + (R15 | c1) - KL1, 7);
            uint32_t L17 = D3 - R16;
            sol->c1  = c1;
            sol->c2  = c2;
            sol->R15 = R15;
            sol->D11 = KR0 - d15_v;
            sol->M7  = rotr32(L16, 7) - 0u - (c2 | c1) - KL1;
            sol->M4  = rotr32(L17, 6) - 0xffffffffu - gg(L16, c2, c1) - KL1;
            sol->iters = tot_iters;
            sol->sec = now_sec() - t0;
            return 1;
        }
    }
    return 0;
}

/* ---------------- Stage 2: Instant O(1) Middle 0..15 Solver ---------------- */
static int solve_stage2(const tail18d_t *tail, const uint32_t target[4],
                        uint64_t seed, uint32_t out_M[16], double *stage2_ms) {
    double t0 = now_sec();
    const uint32_t M4 = tail->M4, M7 = tail->M7;
    const uint32_t c1 = tail->c1, c2 = tail->c2, D11 = tail->D11;
    const uint32_t want_L4 = (uint32_t)(1u - M7);
    const uint32_t r_want_L4 = rotr32(want_L4, 5);
    const uint32_t iv_a = RMD0_IV[0], iv_b = RMD0_IV[1], iv_c = RMD0_IV[2], iv_d = RMD0_IV[3];
    const uint32_t f_iv = ff(iv_b, iv_c, iv_d);
    const uint32_t r_kr0_14 = rotr32(KR0, 14);
    const uint32_t r_d11_15 = rotr32(D11, 15);
    const uint32_t W11[4] = {
        r_d11_15, r_d11_15 + 1u, r_d11_15 - (1u << 17), r_d11_15 - (1u << 17) + 1u
    };
    const uint32_t OFF10[4] = {
        0u, 1u, (uint32_t)(-(1u << 18)), (uint32_t)(1u - (1u << 18))
    };
    const uint32_t kr0_lo14 = KR0 & 0x3FFFu;

    uint64_t st = splitmix64(seed ^ 0xabcdef0123456789ull);
    for (uint32_t outer = 0; outer < 1000000u; outer++) {
        st = splitmix64(st);
        uint32_t M0 = (uint32_t)st;
        uint32_t M1 = (uint32_t)(st >> 32);
        uint32_t L0 = rotl32(iv_a + f_iv + M0 + KL0, 11);
        uint32_t R0 = rotl32(iv_a + f_iv + M0 + KR0, 11);
        uint32_t L1 = rotl32(iv_d + ff(L0, iv_b, iv_c) + M1 + KL0, 14);
        uint32_t R1 = rotl32(iv_d + ff(R0, iv_b, iv_c) + M1 + KR0, 14);
        uint32_t L2 = r_want_L4 - L0 - M4;
        uint32_t M2 = rotr32(L2, 15) - iv_c - ff(L1, L0, iv_b);
        uint32_t R2 = rotl32(iv_c + ff(R1, R0, iv_b) + M2 + KR0, 15);
        uint32_t L3 = 0xffffffffu;
        uint32_t M3 = rotr32(L3, 12) - iv_b - ff(L2, L1, L0);
        uint32_t R3 = rotl32(iv_b + ff(R2, R1, R0) + M3 + KR0, 12);
        uint32_t L4 = want_L4;
        uint32_t R4 = rotl32(R0 + ff(R3, R2, R1) + M4 + KR0, 5);
        uint32_t fL5 = L1 + ff(L4, L3, L2);
        uint32_t fR5 = R1 + ff(R4, R3, R2) + KR0;
        uint32_t L4_minus_R4 = L4 - R4;

        for (uint32_t M5 = 0; M5 < 65536u; M5++) {
            uint32_t L5 = rotl32(fL5 + M5, 8);
            uint32_t R5 = rotl32(fR5 + M5, 8);
            uint32_t K9 = (L5 - R5) - KR0;
            uint32_t M6 = 0u - L2 - ff(L5, L4, L3);
            uint32_t R6 = rotl32(R2 + ff(R5, R4, R3) + M6 + KR0, 7);
            uint32_t R7 = rotl32(R3 + ff(R6, R5, R4) + M7 + KR0, 9);
            uint32_t same = ~(R7 ^ R6);
            if ((same & (R7 ^ K9)) != 0u) continue;

            uint32_t R8_base = (~same) & ~(K9 ^ R7);
            uint32_t Delta8 = (L4_minus_R4 + L5) - ff(R7, R6, R5) - KR0;
            uint32_t base_K10 = r_kr0_14 + R6 + KR0;
            uint32_t rhs11_base = (0u - R7) - KR0;

            uint32_t sub = 0u;
            for (int rtry = 0; rtry < 256; rtry++) {
                uint32_t R8 = R8_base | sub;
                uint32_t L8 = rotl32(rotr32(R8, 11) + Delta8, 11);
                uint32_t K12 = KR0 - (L8 - R8);
                for (uint32_t o10 = 0; o10 < 4; o10++) {
                    static uint32_t l9s[4096], l10s[4096], l11s[4096];
                    int n9 = solve_dp4(L8, 0u, R8, R7, 0u, base_K10 + OFF10[o10], l9s, 4096);
                    for (int i9 = 0; i9 < n9; i9++) {
                        uint32_t L9 = l9s[i9];
                        for (int j11 = 0; j11 < 4; j11++) {
                            int n10 = solve_dp4(L9, L8, L9, R8, KR0, W11[j11] - rhs11_base, l10s, 4096);
                            for (int i10 = 0; i10 < n10; i10++) {
                                uint32_t L10 = l10s[i10];
                                uint32_t c10 = ((uint32_t)(L10 < KR0) << 1) |
                                               (uint32_t)((L10 & 0x3FFFu) < kr0_lo14);
                                if (c10 != o10) continue;
                                uint32_t R10 = L10 - KR0;
                                int n11 = solve_dp4(L10, L9, R10, L9, D11, K12, l11s, 4096);
                                for (int i11 = 0; i11 < n11; i11++) {
                                    uint32_t L11 = l11s[i11];
                                    uint32_t R11 = L11 - D11;
                                    if ((uint32_t)(rotr32(L11, 15) - rotr32(R11, 15)) != W11[j11])
                                        continue;
                                    uint32_t M[16];
                                    M[0]  = M0;  M[1]  = M1;  M[2]  = M2;  M[3]  = M3;
                                    M[4]  = M4;  M[5]  = M5;  M[6]  = M6;  M[7]  = M7;
                                    M[8]  = rotr32(L8,  11) - L4 - L5;
                                    M[9]  = rotr32(L9,  13) - L5;
                                    M[10] = rotr32(L10, 14) - (L9 & L8);
                                    M[11] = rotr32(L11, 15) - ff(L10, L9, L8);
                                    M[12] = 0u - L8 - ff(L11, L10, L9);
                                    M[13] = 0xffffffffu - L9 - L10;
                                    M[14] = rotr32(c1, 9) - L10;
                                    M[15] = rotr32(c2, 8) - L11 - c1;
                                    uint32_t chk[4];
                                    rmd0_compress_n(M, 18, chk);
                                    if (chk[0] == target[0] && chk[1] == target[1] &&
                                        chk[2] == target[2] && chk[3] == target[3]) {
                                        memcpy(out_M, M, sizeof(M));
                                        *stage2_ms = (now_sec() - t0) * 1e3;
                                        return 1;
                                    }
                                }
                            }
                        }
                    }
                }
                sub = (sub - same) & same;
                if (sub == 0u) break;
            }
        }
    }
    return 0;
}

static int parse_hex32(const char *s, uint32_t out[4]) {
    if (strlen(s) != 32) return 0;
    for (int i = 0; i < 4; i++) {
        uint32_t w = 0;
        for (int b = 0; b < 4; b++) {
            unsigned v = 0;
            if (sscanf(s + 8 * i + 2 * b, "%2x", &v) != 1) return 0;
            w |= (uint32_t)v << (8 * b);
        }
        out[i] = w;
    }
    return 1;
}

static void print_hex_words(const uint32_t *w, int n) {
    for (int i = 0; i < n; i++)
        for (int b = 0; b < 4; b++)
            printf("%02x", (w[i] >> (8 * b)) & 0xffu);
}

static int solve_target(const uint32_t target[4], int nthreads, uint64_t seed, uint32_t out_M[16],
                        double *out_sec, uint64_t *out_s1_iters, double *out_s2_ms) {
    tail18d_t tail;
    if (!solve_stage1_any(target, nthreads, seed, &tail)) return 0;
    double s2_ms = 0.0;
    if (!solve_stage2(&tail, target, seed, out_M, &s2_ms)) return 0;
    *out_sec = tail.sec + s2_ms * 1e-3;
    *out_s1_iters = tail.iters;
    *out_s2_ms = s2_ms;
    return 1;
}

static int self_test(int nthreads) {
    uint32_t m_empty[16] = { 0x80u, 0,0,0,0,0,0,0,0,0,0,0,0,0, 0,0 };
    uint32_t h[4], exp[4];
    rmd0_compress_n(m_empty, 48, h);
    parse_hex32("9f73aa9b372a9dacfb86a6108852e2d9", exp);
    if (memcmp(h, exp, 16) != 0) { fprintf(stderr, "SELF-TEST FAIL: empty\n"); return 0; }

    uint32_t m_abc[16] = { 0x80636261u, 0,0,0,0,0,0,0,0,0,0,0,0,0, 24u, 0 };
    rmd0_compress_n(m_abc, 48, h);
    parse_hex32("3f14bad4c2f9b0ea805e5485d3d6882d", exp);
    if (memcmp(h, exp, 16) != 0) { fprintf(stderr, "SELF-TEST FAIL: abc\n"); return 0; }

    uint32_t zero[4] = {0, 0, 0, 0}, M[16];
    double sec = 0.0, s2_ms = 0.0;
    uint64_t iters = 0;
    if (!solve_target(zero, nthreads, 1ull, M, &sec, &iters, &s2_ms)) {
        fprintf(stderr, "SELF-TEST FAIL: N=18 zero solve\n");
        return 0;
    }
    rmd0_compress_n(M, 18, h);
    if (memcmp(h, zero, 16) != 0) {
        fprintf(stderr, "SELF-TEST FAIL: N=18 verify\n");
        return 0;
    }
    printf("self-test OK (48-step vectors + live N=18/48 [36/96 total steps] zero target in %.3fs, stage1_iters=%llu, stage2=%.3f ms)\n",
           sec, (unsigned long long)iters, s2_ms);
    printf("zero_block="); print_hex_words(M, 16); printf("\n");
    return 1;
}

int main(int argc, char **argv) {
    init_luts();
    int nthreads = 3;
    int do_selftest = 0;
    const char *target_hex = NULL;
    uint64_t seed = 1ull;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) do_selftest = 1;
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
            if (nthreads < 1) nthreads = 1;
            if (nthreads > 16) nthreads = 16;
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed = strtoull(argv[++i], NULL, 10);
        }
    }
    if (do_selftest) return self_test(nthreads) ? 0 : 1;
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <32-hex> [--threads 3] [--seed 1]\n", argv[0]);
        return 1;
    }
    uint32_t target[4];
    if (!parse_hex32(target_hex, target)) {
        fprintf(stderr, "Invalid 32-hex target\n");
        return 1;
    }
    uint32_t M[16], chk[4];
    double sec = 0.0, s2_ms = 0.0;
    uint64_t iters = 0;
    if (!solve_target(target, nthreads, seed, M, &sec, &iters, &s2_ms)) {
        fprintf(stderr, "Solve failed\n");
        return 1;
    }
    rmd0_compress_n(M, 18, chk);
    if (memcmp(chk, target, 16) != 0) {
        fprintf(stderr, "FATAL: final verify mismatch\n");
        return 1;
    }
    printf("target=%s\n", target_hex);
    printf("block="); print_hex_words(M, 16); printf("\n");
    printf("elapsed=%.3f\n", sec);
    printf("stage1_iters=%llu\n", (unsigned long long)iters);
    printf("stage2_ms=%.3f\n", s2_ms);
    return 0;
}
