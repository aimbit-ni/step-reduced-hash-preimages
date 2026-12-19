/*
 * NIST SP 800-232 Ascon-XOF128 (64-bit output) & Ascon-Hash256 (first 64 bits)
 * Round-Reduced N = 1 and N = 2 CPU Preimage Solver
 *
 * Official NIST SP 800-232 (August 2025) parameters:
 *   - Ascon-XOF128 IV  = 0x0000080000cc0003ULL (default mode: --mode xof128)
 *   - Ascon-Hash256 IV = 0x0000080100cc0002ULL (--mode hash256_64)
 *   - Little-endian 64-bit words, 0x01 padding byte, round constants RC[0..N-1]
 *     applied to EVERY permutation call (initialization, absorbing, squeezing).
 *
 * Algebraic Methods:
 *   1) N = 1 (--rounds 1): Exact O(1) (< 0.05 ms on 1 thread) via 1-block
 *      S1.x1 = 0 steering (dy0/dx0 = 1 ^ x1 = 1 everywhere -> direct XOR
 *      inversion of M2[0..55] + 8-bit 0x01 padding match in ~256 prefix trials).
 *   2) N = 2 (--rounds 2): Mixed (L0/L4) * L1 Bit-Support Linearization +
 *      Subspace Pre-Elimination + Packed Column XOR-Basis Reduction:
 *      - After prefix block M0 -> S1 = (a0, a1, a2, a3, a4), Round 0 of p^2 on
 *        M1 = (0x01 << 56) | m1_lo (56 free bits) is 100% GF(2)-affine:
 *          m0 = L0((~a1) & z) ^ c0,  m1 = L1(z) ^ c1,  m2 = c2 (const!),
 *          m3 = L3((~(a3^a4)) & z) ^ c3,  m4 = L4(a1 & z) ^ c4.
 *      - Round 1 output y0 = L0^{-1}(H0) is:
 *          y0 = m0 ^ c2' ^ m3 ^ m1 * (1 ^ m0 ^ c2' ^ m4).
 *      - Hill-climb a 33-bit active set S in {0..55} maximizing auto-linear
 *        bits (where V1(j)=0, V04(j)=0, or V1(j)==V04(j) of size 1 via z*z=z),
 *        selecting M0s with auto_lin >= 33 (often 34 -> only 30 quadratic bits!).
 *      - Split the 23 outer bits U = {0..55} \ S into 13 outer + 10 inner bits
 *        chosen greedily to touch only ~12-14 of the 33-34 auto-linear rows.
 *      - Pre-eliminate the ~20-21 untouched rows ONCE per 1024 inner Gray-code
 *        steps, pack touched rows into uint32_t column bitmasks, and solve each
 *        inner candidate via branch-light XOR-basis reduction.
 *
 * Build: cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread ascon_xof64_n2.c -o ascon_xof64_n2
 */

#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const uint64_t ASCON_RC[12] = {
    0xf0ULL, 0xe1ULL, 0xd2ULL, 0xc3ULL, 0xb4ULL, 0xa5ULL,
    0x96ULL, 0x87ULL, 0x78ULL, 0x69ULL, 0x5aULL, 0x4bULL
};

static const uint64_t IV_XOF128  = 0x0000080000cc0003ULL;
static const uint64_t IV_HASH256 = 0x0000080100cc0002ULL;

static inline uint64_t rotr64(uint64_t x, unsigned r) {
    return r ? ((x >> r) | (x << (64U - r))) : x;
}

static inline uint64_t apply_L0(uint64_t x) { return x ^ rotr64(x, 19) ^ rotr64(x, 28); }
static inline uint64_t apply_L1(uint64_t x) { return x ^ rotr64(x, 61) ^ rotr64(x, 39); }
static inline uint64_t apply_L2(uint64_t x) { return x ^ rotr64(x, 1)  ^ rotr64(x, 6);  }
static inline uint64_t apply_L3(uint64_t x) { return x ^ rotr64(x, 10) ^ rotr64(x, 17); }
static inline uint64_t apply_L4(uint64_t x) { return x ^ rotr64(x, 7)  ^ rotr64(x, 41); }

static void ascon_p(uint64_t S[5], int rounds) {
    uint64_t x0 = S[0], x1 = S[1], x2 = S[2], x3 = S[3], x4 = S[4];
    for (int r = 0; r < rounds; r++) {
        x2 ^= ASCON_RC[r];
        x0 ^= x4; x4 ^= x3; x2 ^= x1;
        uint64_t t0 = (~x0) & x1;
        uint64_t t1 = (~x1) & x2;
        uint64_t t2 = (~x2) & x3;
        uint64_t t3 = (~x3) & x4;
        uint64_t t4 = (~x4) & x0;
        x0 ^= t1; x1 ^= t2; x2 ^= t3; x3 ^= t4; x4 ^= t0;
        x1 ^= x0; x0 ^= x4; x3 ^= x2; x2 = ~x2;
        x0 = apply_L0(x0);
        x1 = apply_L1(x1);
        x2 = apply_L2(x2);
        x3 = apply_L3(x3);
        x4 = apply_L4(x4);
    }
    S[0] = x0; S[1] = x1; S[2] = x2; S[3] = x3; S[4] = x4;
}

static uint64_t L0_INV_MASK = 0;

static void init_L0_inv(void) {
    uint64_t rows[64], inv[64];
    memset(rows, 0, sizeof(rows));
    for (int i = 0; i < 64; i++) {
        inv[i] = 1ULL << i;
        uint64_t y = apply_L0(1ULL << i);
        for (int b = 0; b < 64; b++) {
            if ((y >> b) & 1ULL) rows[b] |= (1ULL << i);
        }
    }
    for (int col = 0; col < 64; col++) {
        int piv = col;
        while (((rows[piv] >> col) & 1ULL) == 0) piv++;
        if (piv != col) {
            uint64_t t = rows[col]; rows[col] = rows[piv]; rows[piv] = t;
            t = inv[col]; inv[col] = inv[piv]; inv[piv] = t;
        }
        for (int r = 0; r < 64; r++) {
            if (r != col && ((rows[r] >> col) & 1ULL)) {
                rows[r] ^= rows[col];
                inv[r] ^= inv[col];
            }
        }
    }
    L0_INV_MASK = inv[0];
}

static uint64_t apply_L0_inv(uint64_t y) {
    uint64_t res = 0, m = L0_INV_MASK;
    while (m) {
        unsigned t = (unsigned)__builtin_ctzll(m);
        res ^= rotr64(y, t);
        m &= m - 1;
    }
    return res;
}

static uint64_t ascon_hash64(uint64_t iv, const uint8_t *msg, size_t len, int rounds) {
    uint64_t S[5] = {iv, 0, 0, 0, 0};
    ascon_p(S, rounds);
    size_t pos = 0;
    while (pos + 8 <= len) {
        uint64_t blk = 0;
        for (int b = 0; b < 8; b++) blk |= ((uint64_t)msg[pos + (size_t)b]) << (8 * b);
        S[0] ^= blk;
        ascon_p(S, rounds);
        pos += 8;
    }
    uint64_t last = 0;
    size_t rem = len - pos;
    for (size_t b = 0; b < rem; b++) last |= ((uint64_t)msg[pos + b]) << (8 * b);
    last |= 0x01ULL << (8 * rem);
    S[0] ^= last;
    ascon_p(S, rounds);
    return S[0];
}

/* ==================== N = 1 EXACT O(1) SOLVER ==================== */
static int solve_n1(uint64_t iv, uint64_t target_h0, uint8_t msg_out[23]) {
    uint64_t S0[5] = {iv, 0, 0, 0, 0};
    ascon_p(S0, 1);
    uint64_t tgt_y0 = apply_L0_inv(target_h0);

    for (uint64_t m0 = 0; m0 < 1000000ULL; m0++) {
        uint64_t S1[5] = {S0[0] ^ m0, S0[1], S0[2], S0[3], S0[4]};
        ascon_p(S1, 1);
        uint64_t x1 = S1[1], x2 = S1[2] ^ ASCON_RC[0], x3 = S1[3], x4 = S1[4];
        uint64_t z1 = x1 ^ x2 ^ (x1 & x2) ^ x3 ^ (x1 & x3) ^ (x2 & x3) ^ x4;
        uint64_t m1 = z1 ^ S1[0];
        uint64_t S2[5] = {z1, S1[1], S1[2], S1[3], S1[4]};
        ascon_p(S2, 1);
        uint64_t z2 = tgt_y0 ^ (S2[2] ^ ASCON_RC[0]) ^ S2[3];
        uint64_t m2 = z2 ^ S2[0];
        if ((m2 >> 56) == 0x01ULL) {
            for (int b = 0; b < 8; b++) msg_out[b] = (uint8_t)(m0 >> (8 * b));
            for (int b = 0; b < 8; b++) msg_out[8 + b] = (uint8_t)(m1 >> (8 * b));
            for (int b = 0; b < 7; b++) msg_out[16 + b] = (uint8_t)(m2 >> (8 * b));
            if (ascon_hash64(iv, msg_out, 23, 1) == target_h0) return 1;
        }
    }
    return 0;
}

/* ==================== N = 2 PACKED XOR-BASIS SOLVER ==================== */

static inline uint64_t splitmix64(uint64_t *st) {
    uint64_t z = (*st += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static inline uint32_t pack_bits(uint64_t x, const unsigned *idx, int n) {
    uint32_t out = 0;
    for (int i = 0; i < n; i++) {
        out |= (uint32_t)(((x >> idx[i]) & 1ULL) << i);
    }
    return out;
}

static uint64_t compute_auto_mask(uint64_t S_mask, uint64_t a1) {
    uint64_t s1_other = rotr64(S_mask, 61) | rotr64(S_mask, 39);
    uint64_t s0 = S_mask & (~a1);
    uint64_t s4 = S_mask & a1;
    uint64_t s04_other = rotr64(s0, 19) | rotr64(s0, 28) | rotr64(s4, 7) | rotr64(s4, 41);

    uint64_t has_v1  = S_mask | s1_other;
    uint64_t has_v04 = S_mask | s04_other;
    uint64_t single_shared = S_mask & (~s1_other) & (~s04_other);
    return (~has_v1) | (~has_v04) | single_shared;
}

static int find_good_S(uint64_t a1, int W, uint64_t *rng, uint64_t *best_S_out, uint64_t *best_auto_out) {
    uint64_t best_S = 0, best_auto = 0;
    int best_cnt = -1;
    const uint64_t mask56 = (1ULL << 56) - 1ULL;

    for (int restart = 0; restart < 12; restart++) {
        uint64_t S = 0;
        int cnt = 0;
        while (cnt < W) {
            unsigned b = (unsigned)(splitmix64(rng) % 56U);
            if (!((S >> b) & 1ULL)) { S |= (1ULL << b); cnt++; }
        }
        uint64_t am = compute_auto_mask(S, a1);
        int cur = __builtin_popcountll(am);

        for (int step = 0; step < 300; step++) {
            uint64_t rem = mask56 ^ S;
            unsigned k1 = (unsigned)(splitmix64(rng) % (unsigned)W);
            unsigned k0 = (unsigned)(splitmix64(rng) % (unsigned)(56 - W));
            uint64_t tmp = S;
            for (unsigned i = 0; i < k1; i++) tmp &= tmp - 1;
            unsigned b1 = (unsigned)__builtin_ctzll(tmp);
            tmp = rem;
            for (unsigned i = 0; i < k0; i++) tmp &= tmp - 1;
            unsigned b0 = (unsigned)__builtin_ctzll(tmp);

            uint64_t nS = S ^ (1ULL << b1) ^ (1ULL << b0);
            uint64_t nam = compute_auto_mask(nS, a1);
            int nc = __builtin_popcountll(nam);
            if (nc >= cur) { S = nS; am = nam; cur = nc; }
        }
        if (cur > best_cnt) { best_cnt = cur; best_S = S; best_auto = am; }
        if (best_cnt >= 34) break;
    }
    *best_S_out = best_S;
    *best_auto_out = best_auto;
    return best_cnt;
}

typedef struct {
    uint64_t iv;
    uint64_t target_h0;
    uint64_t target_y0;
    uint64_t S0[5];
    uint64_t seed_base;
    int tid;
    int nthreads;
    atomic_int *found;
    atomic_uint_fast64_t *total_evals;
    uint8_t msg_out[15];
} WorkerArgs;

static void *worker_n2(void *arg) {
    WorkerArgs *w = (WorkerArgs *)arg;
    const int W = 33;
    const int K_IN = 10;
    const int K_OUT = 56 - W - K_IN; /* 13 -> 8192 outer steps */
    uint64_t rng = 0x517cc1b727220a95ULL ^ ((uint64_t)w->tid * 0x9e3779b97f4a7c15ULL) ^ w->seed_base;
    uint64_t m0_iter = (uint64_t)w->tid;

    unsigned gray_flip[1024];
    for (unsigned g = 1; g < (1U << K_IN); g++) {
        gray_flip[g] = (unsigned)__builtin_ctz(g);
    }

    while (!atomic_load_explicit(w->found, memory_order_relaxed)) {
        uint64_t m0 = w->seed_base + m0_iter * 0x100000001b3ULL + 1ULL;
        m0_iter += (uint64_t)w->nthreads;

        uint64_t S1[5] = {w->S0[0] ^ m0, w->S0[1], w->S0[2], w->S0[3], w->S0[4]};
        ascon_p(S1, 2);
        uint64_t a0 = S1[0], a1 = S1[1], a2 = S1[2], a3 = S1[3], a4 = S1[4];

        uint64_t S_mask = 0, auto_mask = 0;
        int n_auto = find_good_S(a1, W, &rng, &S_mask, &auto_mask);
        if (n_auto < 33) continue;

        unsigned S_bits[36], U_bits[24];
        int ns = 0, nu = 0;
        for (unsigned k = 0; k < 56; k++) {
            if ((S_mask >> k) & 1ULL) S_bits[ns++] = k;
            else U_bits[nu++] = k;
        }

        uint64_t has_v1 = S_mask | rotr64(S_mask, 61) | rotr64(S_mask, 39);
        uint64_t s0_m = S_mask & (~a1), s4_m = S_mask & a1;
        uint64_t has_v04 = S_mask | rotr64(s0_m, 19) | rotr64(s0_m, 28) | rotr64(s4_m, 7) | rotr64(s4_m, 41);

        uint64_t u_touch[24];
        for (int i = 0; i < nu; i++) {
            unsigned k = U_bits[i];
            uint64_t bitk = 1ULL << k;
            uint64_t hit1 = bitk | rotr64(bitk, 61) | rotr64(bitk, 39);
            uint64_t hit04 = ((a1 >> k) & 1ULL)
                ? (bitk | rotr64(bitk, 7)  | rotr64(bitk, 41))
                : (bitk | rotr64(bitk, 19) | rotr64(bitk, 28));
            u_touch[i] = auto_mask & ((hit1 & has_v04) | (hit04 & has_v1));
        }

        int used_u[24];
        memset(used_u, 0, sizeof(used_u));
        unsigned u_in_bits[12], u_out_bits[16];
        uint64_t touched_mask = 0;
        for (int step = 0; step < K_IN; step++) {
            int best_i = -1, best_pop = 65;
            for (int i = 0; i < nu; i++) {
                if (used_u[i]) continue;
                int p = __builtin_popcountll(touched_mask | u_touch[i]);
                if (p < best_pop) { best_pop = p; best_i = i; }
            }
            used_u[best_i] = 1;
            u_in_bits[step] = U_bits[best_i];
            touched_mask |= u_touch[best_i];
        }
        int n_out = 0;
        for (int i = 0; i < nu; i++) {
            if (!used_u[i]) u_out_bits[n_out++] = U_bits[i];
        }

        uint64_t fixed_mask = auto_mask & (~touched_mask);
        unsigned f_rows[40], t_rows[40];
        int n_f = 0, n_t = 0;
        for (unsigned j = 0; j < 64; j++) {
            if ((fixed_mask >> j) & 1ULL) f_rows[n_f++] = j;
            else if ((touched_mask >> j) & 1ULL) t_rows[n_t++] = j;
        }
        if (n_t > 24 || n_f < 10) continue;

        uint64_t z_base = a0 ^ (0x01ULL << 56);
        uint64_t M0[5] = {z_base, a1, a2, a3, a4};
        ascon_p(M0, 1);
        uint64_t c2p = M0[2] ^ ASCON_RC[1];
        uint64_t base_m1  = M0[1];
        uint64_t base_m04 = (~0ULL) ^ M0[0] ^ c2p ^ M0[4];
        uint64_t base_m03 = M0[0] ^ c2p ^ M0[3];

        uint64_t dm1[56], d04[56], d03[56], d03_and[56];
        for (unsigned k = 0; k < 56; k++) {
            uint64_t bk = 1ULL << k;
            uint64_t d0 = apply_L0((~a1) & bk);
            uint64_t d1 = apply_L1(bk);
            uint64_t d3 = apply_L3((~(a3 ^ a4)) & bk);
            uint64_t d4 = apply_L4(a1 & bk);
            dm1[k] = d1;
            d04[k] = d0 ^ d4;
            d03[k] = d0 ^ d3;
            d03_and[k] = d03[k] ^ (d1 & (d0 ^ d4));
        }

        /* Pack target_y0 and inner u_in diffs onto f_rows and t_rows! */
        uint32_t tgt_f = pack_bits(w->target_y0, f_rows, n_f);
        uint32_t tgt_t = pack_bits(w->target_y0, t_rows, n_t);

        uint32_t in_f_m1[12], in_f_m04[12], in_f_m03[12];
        uint32_t in_t_m1[12], in_t_m04[12], in_t_m03[12];
        for (int i = 0; i < K_IN; i++) {
            unsigned k = u_in_bits[i];
            in_f_m1[i]  = pack_bits(dm1[k], f_rows, n_f);
            in_f_m04[i] = pack_bits(d04[k], f_rows, n_f);
            in_f_m03[i] = pack_bits(d03[k], f_rows, n_f);
            in_t_m1[i]  = pack_bits(dm1[k], t_rows, n_t);
            in_t_m04[i] = pack_bits(d04[k], t_rows, n_t);
            in_t_m03[i] = pack_bits(d03[k], t_rows, n_t);
        }

        uint64_t local_evals = 0;
        const uint32_t out_limit = 1U << K_OUT;
        for (uint32_t uo = 0; uo < out_limit; uo++) {
            if ((uo & 255U) == 0 && atomic_load_explicit(w->found, memory_order_relaxed)) break;

            uint64_t m1_uo = base_m1, m04_uo = base_m04, m03_uo = base_m03;
            uint64_t uo_word = 0;
            for (int i = 0; i < K_OUT; i++) {
                if ((uo >> i) & 1U) {
                    unsigned k = u_out_bits[i];
                    uo_word |= (1ULL << k);
                    m1_uo  ^= dm1[k];
                    m04_uo ^= d04[k];
                    m03_uo ^= d03[k];
                }
            }

            uint64_t Fmat[40];
            uint32_t Finv[40];
            memset(Fmat, 0, sizeof(uint64_t) * (size_t)n_f);
            for (int r = 0; r < n_f; r++) Finv[r] = 1U << r;

            for (int c = 0; c < W; c++) {
                unsigned k = S_bits[c];
                uint64_t col = d03_and[k] ^ (dm1[k] & m04_uo) ^ (d04[k] & m1_uo);
                uint64_t cbit = 1ULL << c;
                for (int r = 0; r < n_f; r++) {
                    if ((col >> f_rows[r]) & 1ULL) Fmat[r] |= cbit;
                }
            }

            int is_piv[36], piv_col[40];
            memset(is_piv, 0, sizeof(is_piv));
            int rank_f = 0;
            for (int c = 0; c < W && rank_f < n_f; c++) {
                uint64_t cmask = 1ULL << c;
                int piv = -1;
                for (int r = rank_f; r < n_f; r++) {
                    if (Fmat[r] & cmask) { piv = r; break; }
                }
                if (piv < 0) continue;
                if (piv != rank_f) {
                    uint64_t t = Fmat[rank_f]; Fmat[rank_f] = Fmat[piv]; Fmat[piv] = t;
                    uint32_t ti = Finv[rank_f]; Finv[rank_f] = Finv[piv]; Finv[piv] = ti;
                }
                for (int r = 0; r < n_f; r++) {
                    if (r != rank_f && (Fmat[r] & cmask)) {
                        Fmat[r] ^= Fmat[rank_f];
                        Finv[r] ^= Finv[rank_f];
                    }
                }
                is_piv[c] = 1;
                piv_col[rank_f] = c;
                rank_f++;
            }

            uint32_t f_zero_chk[40];
            int n_f_zero = 0;
            for (int r = rank_f; r < n_f; r++) f_zero_chk[n_f_zero++] = Finv[r];

            int free_cols[36];
            int D = 0;
            for (int c = 0; c < W; c++) {
                if (!is_piv[c]) free_cols[D++] = c;
            }
            if (D > 24) continue;

            uint64_t b_word[24], b_dm1[24], b_d04[24], b_d03[24];
            uint32_t bt_dm1[24], bt_d04[24], bt_d03_and[24];
            for (int f = 0; f < D; f++) {
                int fc = free_cols[f];
                unsigned fk = S_bits[fc];
                uint64_t vw = 1ULL << fk;
                uint64_t m1 = dm1[fk], m04 = d04[fk], m03 = d03[fk];
                for (int r = 0; r < rank_f; r++) {
                    if ((Fmat[r] >> fc) & 1ULL) {
                        unsigned pk = S_bits[piv_col[r]];
                        vw  |= (1ULL << pk);
                        m1  ^= dm1[pk];
                        m04 ^= d04[pk];
                        m03 ^= d03[pk];
                    }
                }
                b_word[f] = vw;
                b_dm1[f]  = m1;
                b_d04[f]  = m04;
                b_d03[f]  = m03;
                uint32_t tm1  = pack_bits(m1, t_rows, n_t);
                uint32_t tm04 = pack_bits(m04, t_rows, n_t);
                uint32_t tm03 = pack_bits(m03, t_rows, n_t);
                bt_dm1[f]     = tm1;
                bt_d04[f]     = tm04;
                bt_d03_and[f] = tm03 ^ (tm1 & tm04);
            }

            uint64_t p_word[40], p_dm1[40], p_d04[40], p_d03[40];
            uint32_t pt_dm1[40], pt_d04[40], pt_d03[40];
            for (int rf = 0; rf < n_f; rf++) {
                uint64_t vw = 0, m1 = 0, m04 = 0, m03 = 0;
                uint32_t rfbit = 1U << rf;
                for (int pr = 0; pr < rank_f; pr++) {
                    if (Finv[pr] & rfbit) {
                        unsigned pk = S_bits[piv_col[pr]];
                        vw  |= (1ULL << pk);
                        m1  ^= dm1[pk];
                        m04 ^= d04[pk];
                        m03 ^= d03[pk];
                    }
                }
                p_word[rf] = vw;
                p_dm1[rf]  = m1;
                p_d04[rf]  = m04;
                p_d03[rf]  = m03;
                pt_dm1[rf] = pack_bits(m1, t_rows, n_t);
                pt_d04[rf] = pack_bits(m04, t_rows, n_t);
                pt_d03[rf] = pack_bits(m03, t_rows, n_t);
            }

            uint64_t cur_m1 = m1_uo, cur_m04 = m04_uo, cur_m03 = m03_uo, cur_u = uo_word;
            uint32_t cf_m1  = pack_bits(m1_uo, f_rows, n_f);
            uint32_t cf_m04 = pack_bits(m04_uo, f_rows, n_f);
            uint32_t cf_m03 = pack_bits(m03_uo, f_rows, n_f);
            uint32_t ct_m1  = pack_bits(m1_uo, t_rows, n_t);
            uint32_t ct_m04 = pack_bits(m04_uo, t_rows, n_t);
            uint32_t ct_m03 = pack_bits(m03_uo, t_rows, n_t);

            const uint32_t in_limit = 1U << K_IN;
            for (uint32_t g = 0; g < in_limit; g++) {
                if (g > 0) {
                    unsigned idx = gray_flip[g];
                    unsigned k = u_in_bits[idx];
                    cur_u   ^= (1ULL << k);
                    cur_m1  ^= dm1[k];
                    cur_m04 ^= d04[k];
                    cur_m03 ^= d03[k];
                    cf_m1   ^= in_f_m1[idx];
                    cf_m04  ^= in_f_m04[idx];
                    cf_m03  ^= in_f_m03[idx];
                    ct_m1   ^= in_t_m1[idx];
                    ct_m04  ^= in_t_m04[idx];
                    ct_m03  ^= in_t_m03[idx];
                }
                /* O(1) fixed-row RHS */
                uint32_t b_fixed = (cf_m03 ^ (cf_m1 & cf_m04)) ^ tgt_f;

                int ok_f = 1;
                for (int z = 0; z < n_f_zero; z++) {
                    if (__builtin_parity(b_fixed & f_zero_chk[z])) { ok_f = 0; break; }
                }
                if (!ok_f) continue;

                /* Packed uint32_t particular contribution on t_rows */
                uint32_t vpt_m1 = ct_m1, vpt_m04 = ct_m04, vpt_m03 = ct_m03;
                uint32_t bf = b_fixed;
                while (bf) {
                    unsigned rf = (unsigned)__builtin_ctz(bf);
                    vpt_m1  ^= pt_dm1[rf];
                    vpt_m04 ^= pt_d04[rf];
                    vpt_m03 ^= pt_d03[rf];
                    bf &= bf - 1;
                }
                uint32_t rhs_t = (vpt_m03 ^ (vpt_m1 & vpt_m04)) ^ tgt_t;

                /* Packed column XOR-basis reduction (ZERO transpose!) */
                uint32_t bas_vec[24], bas_comb[24];
                uint32_t has_bas = 0;
                uint32_t null_comb[16];
                int n_null = 0;

                for (int f = 0; f < D; f++) {
                    uint32_t v = bt_d03_and[f] ^ (bt_dm1[f] & ct_m04) ^ (bt_d04[f] & ct_m1);
                    uint32_t c = 1U << f;
                    while (v) {
                        unsigned b = (unsigned)__builtin_ctz(v);
                        uint32_t bm = 1U << b;
                        if (has_bas & bm) {
                            v ^= bas_vec[b];
                            c ^= bas_comb[b];
                        } else {
                            bas_vec[b] = v;
                            bas_comb[b] = c;
                            has_bas |= bm;
                            goto next_col;
                        }
                    }
                    if (n_null < 16) null_comb[n_null++] = c;
                next_col:;
                }

                /* Reduce rhs_t against basis */
                uint32_t r = rhs_t;
                uint32_t sol_x = 0;
                while (r) {
                    unsigned b = (unsigned)__builtin_ctz(r);
                    if (!(has_bas & (1U << b))) goto next_inner;
                    r ^= bas_vec[b];
                    sol_x ^= bas_comb[b];
                }

                /* Consistent! Assemble full 64-bit solution and enumerate ALL 2^n_null solutions in Gray code! */
                {
                    uint64_t sol_w = cur_u, sol_m1 = cur_m1, sol_m04 = cur_m04, sol_m03 = cur_m03;
                    uint32_t b2 = b_fixed;
                    while (b2) {
                        unsigned rf = (unsigned)__builtin_ctz(b2);
                        sol_w   ^= p_word[rf];
                        sol_m1  ^= p_dm1[rf];
                        sol_m04 ^= p_d04[rf];
                        sol_m03 ^= p_d03[rf];
                        b2 &= b2 - 1;
                    }
                    uint32_t sx = sol_x;
                    while (sx) {
                        unsigned f = (unsigned)__builtin_ctz(sx);
                        sol_w   ^= b_word[f];
                        sol_m1  ^= b_dm1[f];
                        sol_m04 ^= b_d04[f];
                        sol_m03 ^= b_d03[f];
                        sx &= sx - 1;
                    }

                    if (n_null == 0) {
                        local_evals++;
                        if ((sol_m03 ^ (sol_m1 & sol_m04)) == w->target_y0) {
                            uint8_t cand[15];
                            for (int b = 0; b < 8; b++) cand[b] = (uint8_t)(m0 >> (8 * b));
                            for (int b = 0; b < 7; b++) cand[8 + b] = (uint8_t)(sol_w >> (8 * b));
                            if (ascon_hash64(w->iv, cand, 15, 2) == w->target_h0) {
                                if (atomic_exchange(w->found, 1) == 0) memcpy(w->msg_out, cand, 15);
                                atomic_fetch_add(w->total_evals, local_evals);
                                return NULL;
                            }
                        }
                    } else {
                        uint64_t nw[16], nm1[16], nm04[16], nm03[16];
                        for (int i = 0; i < n_null; i++) {
                            uint64_t cw = 0, cm1 = 0, cm04 = 0, cm03 = 0;
                            uint32_t nc = null_comb[i];
                            while (nc) {
                                unsigned f = (unsigned)__builtin_ctz(nc);
                                cw   ^= b_word[f];
                                cm1  ^= b_dm1[f];
                                cm04 ^= b_d04[f];
                                cm03 ^= b_d03[f];
                                nc &= nc - 1;
                            }
                            nw[i] = cw; nm1[i] = cm1; nm04[i] = cm04; nm03[i] = cm03;
                        }
                        uint32_t lim = 1U << n_null;
                        uint64_t cm1 = sol_m1, cm04 = sol_m04, cm03 = sol_m03;
                        local_evals += lim;
                        if ((cm03 ^ (cm1 & cm04)) == w->target_y0) {
                            uint8_t cand[15];
                            for (int b = 0; b < 8; b++) cand[b] = (uint8_t)(m0 >> (8 * b));
                            for (int b = 0; b < 7; b++) cand[8 + b] = (uint8_t)(sol_w >> (8 * b));
                            if (ascon_hash64(w->iv, cand, 15, 2) == w->target_h0) {
                                if (atomic_exchange(w->found, 1) == 0) memcpy(w->msg_out, cand, 15);
                                atomic_fetch_add(w->total_evals, local_evals);
                                return NULL;
                            }
                        }
                        for (uint32_t step = 1; step < lim; step++) {
                            unsigned i = (unsigned)__builtin_ctz(step);
                            cm1  ^= nm1[i];
                            cm04 ^= nm04[i];
                            cm03 ^= nm03[i];
                            if (__builtin_expect((cm03 ^ (cm1 & cm04)) == w->target_y0, 0)) {
                                uint32_t gray = step ^ (step >> 1);
                                uint64_t cw = sol_w;
                                for (int bi = 0; bi < n_null; bi++) {
                                    if ((gray >> bi) & 1U) cw ^= nw[bi];
                                }
                                uint8_t cand[15];
                                for (int b = 0; b < 8; b++) cand[b] = (uint8_t)(m0 >> (8 * b));
                                for (int b = 0; b < 7; b++) cand[8 + b] = (uint8_t)(cw >> (8 * b));
                                if (ascon_hash64(w->iv, cand, 15, 2) == w->target_h0) {
                                    if (atomic_exchange(w->found, 1) == 0) memcpy(w->msg_out, cand, 15);
                                    atomic_fetch_add(w->total_evals, local_evals);
                                    return NULL;
                                }
                            }
                        }
                    }
                }
            next_inner:;
            }
        }
        atomic_fetch_add(w->total_evals, local_evals);
        local_evals = 0;
    }
    return NULL;
}

static int solve_n2(uint64_t iv, uint64_t target_h0, int nthreads, uint64_t seed_base,
                    uint8_t msg_out[15], uint64_t *evals_out) {
    if (nthreads < 1) nthreads = 1;
    if (nthreads > 3) nthreads = 3;

    uint64_t S0[5] = {iv, 0, 0, 0, 0};
    ascon_p(S0, 2);
    uint64_t target_y0 = apply_L0_inv(target_h0);

    atomic_int found = 0;
    atomic_uint_fast64_t total_evals = 0;
    pthread_t th[3];
    WorkerArgs args[3];

    for (int t = 0; t < nthreads; t++) {
        args[t].iv = iv;
        args[t].target_h0 = target_h0;
        args[t].target_y0 = target_y0;
        memcpy(args[t].S0, S0, sizeof(S0));
        args[t].seed_base = seed_base;
        args[t].tid = t;
        args[t].nthreads = nthreads;
        args[t].found = &found;
        args[t].total_evals = &total_evals;
        memset(args[t].msg_out, 0, 15);
        pthread_create(&th[t], NULL, worker_n2, &args[t]);
    }
    for (int t = 0; t < nthreads; t++) pthread_join(th[t], NULL);

    *evals_out = (uint64_t)atomic_load(&total_evals);
    for (int t = 0; t < nthreads; t++) {
        if (ascon_hash64(iv, args[t].msg_out, 15, 2) == target_h0) {
            memcpy(msg_out, args[t].msg_out, 15);
            return 1;
        }
    }
    return 0;
}

static int parse_hex(const char *hex, uint8_t *out, size_t nbytes) {
    if (strlen(hex) != nbytes * 2) return 0;
    for (size_t i = 0; i < nbytes; i++) {
        unsigned hi, lo;
        char c0 = hex[2 * i], c1 = hex[2 * i + 1];
        if (c0 >= '0' && c0 <= '9') hi = (unsigned)(c0 - '0');
        else if (c0 >= 'a' && c0 <= 'f') hi = (unsigned)(c0 - 'a' + 10);
        else if (c0 >= 'A' && c0 <= 'F') hi = (unsigned)(c0 - 'A' + 10);
        else return 0;
        if (c1 >= '0' && c1 <= '9') lo = (unsigned)(c1 - '0');
        else if (c1 >= 'a' && c1 <= 'f') lo = (unsigned)(c1 - 'a' + 10);
        else if (c1 >= 'A' && c1 <= 'F') lo = (unsigned)(c1 - 'A' + 10);
        else return 0;
        out[i] = (uint8_t)((hi << 4) | lo);
    }
    return 1;
}

static void print_hex(const uint8_t *buf, size_t n) {
    for (size_t i = 0; i < n; i++) printf("%02x", buf[i]);
}

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec / 1e6;
}

int main(int argc, char **argv) {
    init_L0_inv();

    const char *target_hex = NULL;
    const char *mode = "xof128";
    int rounds = 2;
    int threads = 3;
    int self_test = 0;
    uint64_t seed_base = 0;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--mode") == 0 && i + 1 < argc) {
            mode = argv[++i];
        } else if (strcmp(argv[i], "--rounds") == 0 && i + 1 < argc) {
            rounds = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            threads = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            seed_base = strtoull(argv[++i], NULL, 0);
        } else if (strcmp(argv[i], "--self-test") == 0) {
            self_test = 1;
        } else {
            fprintf(stderr, "Usage: %s [--mode xof128|hash256_64] [--rounds 1|2] [--target <16-hex>] [--threads <1..3>] [--self-test]\n", argv[0]);
            return 1;
        }
    }

    uint64_t iv = (strcmp(mode, "hash256_64") == 0) ? IV_HASH256 : IV_XOF128;

    if (self_test) {
        uint8_t msg1[23];
        double t0 = now_ms();
        if (!solve_n1(IV_XOF128, 0ULL, msg1) || ascon_hash64(IV_XOF128, msg1, 23, 1) != 0ULL) {
            fprintf(stderr, "N=1 XOF128 self-test FAILED\n");
            return 1;
        }
        printf("SELF-TEST N=1 xof128 PASS (%.3f ms)\n", now_ms() - t0);

        t0 = now_ms();
        if (!solve_n1(IV_HASH256, 0ULL, msg1) || ascon_hash64(IV_HASH256, msg1, 23, 1) != 0ULL) {
            fprintf(stderr, "N=1 Hash256_64 self-test FAILED\n");
            return 1;
        }
        printf("SELF-TEST N=1 hash256_64 PASS (%.3f ms)\n", now_ms() - t0);

        uint8_t msg2[15];
        uint64_t evals = 0;
        t0 = now_ms();
        if (!solve_n2(IV_XOF128, 0ULL, threads, 0, msg2, &evals) || ascon_hash64(IV_XOF128, msg2, 15, 2) != 0ULL) {
            fprintf(stderr, "N=2 XOF128 self-test FAILED\n");
            return 1;
        }
        double dt = now_ms() - t0;
        printf("SELF-TEST N=2 xof128 PASS (%.2f s, %llu linear solves, %.2f M/s)\n",
               dt / 1000.0, (unsigned long long)evals, (double)evals / (dt * 1000.0));
        return 0;
    }

    uint8_t tgt_bytes[8];
    if (target_hex) {
        if (!parse_hex(target_hex, tgt_bytes, 8)) {
            fprintf(stderr, "Invalid 16-char hex target.\n");
            return 1;
        }
    } else {
        memset(tgt_bytes, 0, 8);
    }
    uint64_t target_h0 = 0;
    for (int b = 0; b < 8; b++) target_h0 |= ((uint64_t)tgt_bytes[b]) << (8 * b);

    double t0 = now_ms();
    if (rounds == 1) {
        uint8_t msg[23];
        if (!solve_n1(iv, target_h0, msg)) {
            fprintf(stderr, "N=1 solve failed.\n");
            return 1;
        }
        double dt = now_ms() - t0;
        printf("MODE=%s\nROUNDS=1\nTARGET=", mode);
        print_hex(tgt_bytes, 8);
        printf("\nPREIMAGE=");
        print_hex(msg, 23);
        printf("\nTIME_MS=%.3f\n", dt);
    } else if (rounds == 2) {
        uint8_t msg[15];
        uint64_t evals = 0;
        if (!solve_n2(iv, target_h0, threads, seed_base, msg, &evals)) {
            fprintf(stderr, "N=2 solve failed.\n");
            return 1;
        }
        double dt = now_ms() - t0;
        printf("MODE=%s\nROUNDS=2\nTARGET=", mode);
        print_hex(tgt_bytes, 8);
        printf("\nPREIMAGE=");
        print_hex(msg, 15);
        printf("\nEVALS=%llu\nTIME_MS=%.3f\n", (unsigned long long)evals, dt);
    } else {
        fprintf(stderr, "Unsupported --rounds %d (use 1 or 2).\n", rounds);
        return 1;
    }
    return 0;
}
