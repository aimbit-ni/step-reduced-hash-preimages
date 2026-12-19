/*
 * Standalone C11 round-reduced JH-256 preimage solver supporting two modes:
 *   1. --mode full-n1     : Full standard-padded JH-256 at N = 1 / 42 rounds
 *                           (64 B message M_0 -> M_1_pad, standard H^0 IV).
 *   2. --mode compress-n5 : 1-block JH-256 compression F_{8, 5}(H^0, M_0) at
 *                           N = 5 / 42 rounds (64 B message, standard H^0 IV,
 *                           last256 == Target).
 *
 * Specification: JH-256 (Hongjun Wu, SHA-3 Finalist 2011).
 *
 * Methods:
 *   - full-n1 (N = 1 / 42, full padded): Each 4-bit M_0 nibble-pair p touches
 *     at most 3 output nibble-pairs in the padded second block (p, P8[2p]/2,
 *     P8[2p+1]/2). A targeted pair-flip local solver converges in ~80-120 steps.
 *   - compress-n5 (N = 5 / 42, 1-block compression): Fixing m_lo (bits 256..511
 *     of M_0) removes all m_hi (bits 0..255) feedback from the 256-bit digest
 *     and splits E_{8, 5} into 8 completely disjoint 32-nibble components.
 *     Because bit0(L(a, b)) separates linearly over F_2 into f(a) ^ g(b):
 *       bit0(b') = bit3(a) ^ bit0(b),
 *       bit0(a') = (bit0(a) ^ bit2(a)) ^ bit3(b),
 *     each 32-nibble component decomposes into two disjoint 16-nibble 4-round
 *     halves (A_c, B_c) solved via exact 2^16 + 2^16 meet-in-the-middle.
 *     Sweeping deterministic m_lo seeds with early abort on the first failed
 *     component solves all 8 components in milliseconds on 1-3 CPU threads.
 *
 * Build:
 *   cc -std=c11 -O3 -Wall -Wextra -Wpedantic -pthread jh256_solver.c -o jh256_solver
 */

#define _POSIX_C_SOURCE 200809L

#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* ---------------- JH-256 specification tables & primitives ---------------- */

static const uint8_t S0[16] = {
    9, 0, 4, 11, 13, 12, 3, 15, 1, 10, 2, 6, 7, 5, 8, 14
};
static const uint8_t S1[16] = {
    3, 12, 6, 13, 5, 7, 1, 9, 15, 2, 0, 4, 11, 10, 14, 8
};
static const uint8_t MUL2[16] = {
    0, 2, 4, 6, 8, 10, 12, 14, 3, 1, 7, 5, 11, 9, 15, 13
};

static const char *JH_C0_HEX =
    "6a09e667f3bcc908b2fb1366ea957d3e3adec17512775099da2f590b0667322a";

static uint8_t P8[256];
static uint8_t P8_INV[256];
static uint8_t P6[64];
static uint8_t RC_BITS[42][256];
static uint8_t H0_BYTES[128];
static uint8_t H0_NIB[256];

/* Precomputed 5-round component topology (8 disjoint components of 16+16 nibbles) */
typedef struct {
    uint8_t a_in[16];          /* 16 input nibbles for half A */
    uint8_t b_in[16];          /* 16 input nibbles for half B */
    uint8_t a_stage[5][16];    /* global nibble index at start of round r=0..4 for A */
    uint8_t b_stage[5][16];    /* global nibble index at start of round r=0..4 for B */
    uint8_t a_perm[4][16];     /* local index map inside round r=0..3 for A */
    uint8_t b_perm[4][16];     /* local index map inside round r=0..3 for B */
    uint8_t pair_id[16];       /* 16 output pairs p (0..127) at Round 4 L-layer */
    uint8_t pair_a_loc[16];    /* local index in a_stage[4] for pair k */
    uint8_t pair_b_loc[16];    /* local index in b_stage[4] for pair k */
    uint8_t pair_swapped[16];  /* 0 if 2p from A & 2p+1 from B, 1 if 2p from B & 2p+1 from A */
} Comp5;

static Comp5 COMP5[8];

static inline uint8_t jh_sbox(uint8_t rc_bit, uint8_t x) {
    return rc_bit ? S1[x] : S0[x];
}

static inline void jh_L(uint8_t *a, uint8_t *b) {
    uint8_t av = *a, bv = *b;
    bv ^= MUL2[av];
    av ^= MUL2[bv];
    *a = av;
    *b = bv;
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

static inline uint8_t get_bit_be(const uint8_t *buf, int idx) {
    return (uint8_t)((buf[idx >> 3] >> (7 - (idx & 7))) & 1U);
}

static inline void set_bit_be(uint8_t *buf, int idx, uint8_t bit) {
    if (bit) buf[idx >> 3] |= (uint8_t)(1U << (7 - (idx & 7)));
}

static void jh_group(const uint8_t h_bytes[128], uint8_t A[256]) {
    for (int i = 0; i < 128; i++) {
        uint8_t a0 = (uint8_t)((get_bit_be(h_bytes, i)       << 3) |
                               (get_bit_be(h_bytes, i + 256) << 2) |
                               (get_bit_be(h_bytes, i + 512) << 1) |
                               (get_bit_be(h_bytes, i + 768)));
        uint8_t a1 = (uint8_t)((get_bit_be(h_bytes, i + 128) << 3) |
                               (get_bit_be(h_bytes, i + 384) << 2) |
                               (get_bit_be(h_bytes, i + 640) << 1) |
                               (get_bit_be(h_bytes, i + 896)));
        A[2 * i] = a0;
        A[2 * i + 1] = a1;
    }
}

static void jh_degroup(const uint8_t A[256], uint8_t h_bytes[128]) {
    memset(h_bytes, 0, 128);
    for (int i = 0; i < 128; i++) {
        uint8_t a0 = A[2 * i], a1 = A[2 * i + 1];
        set_bit_be(h_bytes, i,       (uint8_t)((a0 >> 3) & 1U));
        set_bit_be(h_bytes, i + 256, (uint8_t)((a0 >> 2) & 1U));
        set_bit_be(h_bytes, i + 512, (uint8_t)((a0 >> 1) & 1U));
        set_bit_be(h_bytes, i + 768, (uint8_t)(a0 & 1U));
        set_bit_be(h_bytes, i + 128, (uint8_t)((a1 >> 3) & 1U));
        set_bit_be(h_bytes, i + 384, (uint8_t)((a1 >> 2) & 1U));
        set_bit_be(h_bytes, i + 640, (uint8_t)((a1 >> 1) & 1U));
        set_bit_be(h_bytes, i + 896, (uint8_t)(a1 & 1U));
    }
}

static void jh_E8(const uint8_t in[128], uint8_t out[128], int nr) {
    uint8_t A[256], tmp[256];
    jh_group(in, A);
    for (int r = 0; r < nr; r++) {
        const uint8_t *rc = RC_BITS[r];
        for (int i = 0; i < 256; i++) A[i] = jh_sbox(rc[i], A[i]);
        for (int p = 0; p < 128; p++) jh_L(&A[2 * p], &A[2 * p + 1]);
        for (int i = 0; i < 256; i++) tmp[P8[i]] = A[i];
        memcpy(A, tmp, 256);
    }
    jh_degroup(A, out);
}

static void jh_F8(uint8_t H[128], const uint8_t M[64], int nr) {
    uint8_t in[128], out[128];
    memcpy(in, H, 128);
    for (int i = 0; i < 64; i++) in[i] ^= M[i];
    jh_E8(in, out, nr);
    for (int i = 0; i < 64; i++) out[64 + i] ^= M[i];
    memcpy(H, out, 128);
}

static void jh256_hash(const uint8_t *msg, size_t len, uint8_t out[32], int nr) {
    uint8_t H[128];
    memcpy(H, H0_BYTES, 128);
    size_t full = len / 64;
    for (size_t b = 0; b < full; b++) jh_F8(H, msg + b * 64, nr);
    size_t rem = len % 64;
    uint8_t pad[128];
    memset(pad, 0, sizeof(pad));
    if (rem > 0) memcpy(pad, msg + full * 64, rem);
    pad[rem] = 0x80;
    size_t pad_len = (rem == 0) ? 64 : 128;
    uint64_t bitlen = (uint64_t)len * 8ULL;
    for (int i = 0; i < 8; i++) {
        pad[pad_len - 1 - i] = (uint8_t)((bitlen >> (8 * i)) & 0xffU);
    }
    for (size_t off = 0; off < pad_len; off += 64) jh_F8(H, pad + off, nr);
    memcpy(out, H + 96, 32);
}

static void jh256_compress(const uint8_t M[64], uint8_t out[32], int nr) {
    uint8_t H[128];
    memcpy(H, H0_BYTES, 128);
    jh_F8(H, M, nr);
    memcpy(out, H + 96, 32);
}

static void init_comp5_half(const uint8_t in_idx[16],
                            uint8_t stage[5][16], uint8_t perm[4][16]) {
    uint8_t cur[16];
    memcpy(cur, in_idx, 16);
    for (int r = 0; r < 4; r++) {
        /* Sort cur in ascending order so pairs (2k, 2k+1) are adjacent global pairs (2p, 2p+1) */
        for (int i = 0; i < 16; i++) {
            for (int j = i + 1; j < 16; j++) {
                if (cur[j] < cur[i]) { uint8_t t = cur[i]; cur[i] = cur[j]; cur[j] = t; }
            }
        }
        memcpy(stage[r], cur, 16);
        uint8_t after_p8[16], sorted_next[16];
        for (int i = 0; i < 16; i++) {
            after_p8[i] = P8[cur[i]];
            sorted_next[i] = after_p8[i];
        }
        for (int i = 0; i < 16; i++) {
            for (int j = i + 1; j < 16; j++) {
                if (sorted_next[j] < sorted_next[i]) {
                    uint8_t t = sorted_next[i]; sorted_next[i] = sorted_next[j]; sorted_next[j] = t;
                }
            }
        }
        for (int i = 0; i < 16; i++) {
            int pos = -1;
            for (int j = 0; j < 16; j++) {
                if (sorted_next[j] == after_p8[i]) { pos = j; break; }
            }
            perm[r][i] = (uint8_t)pos;
        }
        memcpy(cur, sorted_next, 16);
    }
    memcpy(stage[4], cur, 16);
}

static void init_jh(void) {
    for (int i = 0; i < 256; i++) {
        int x = i;
        if ((x & 3) == 2) x += 1;
        else if ((x & 3) == 3) x -= 1;
        if ((x & 1) == 0) x >>= 1;
        else x = (x >> 1) + 128;
        if (x >= 128) x ^= 1;
        P8[i] = (uint8_t)x;
        P8_INV[x] = (uint8_t)i;
    }
    for (int i = 0; i < 64; i++) {
        int x = i;
        if ((x & 3) == 2) x += 1;
        else if ((x & 3) == 3) x -= 1;
        if ((x & 1) == 0) x >>= 1;
        else x = (x >> 1) + 32;
        if (x >= 32) x ^= 1;
        P6[i] = (uint8_t)x;
    }
    uint8_t C[64], tmp[64];
    for (int i = 0; i < 64; i++) C[i] = (uint8_t)hex_val(JH_C0_HEX[i]);
    for (int r = 0; r < 42; r++) {
        for (int k = 0; k < 64; k++) {
            RC_BITS[r][4 * k + 0] = (uint8_t)((C[k] >> 3) & 1U);
            RC_BITS[r][4 * k + 1] = (uint8_t)((C[k] >> 2) & 1U);
            RC_BITS[r][4 * k + 2] = (uint8_t)((C[k] >> 1) & 1U);
            RC_BITS[r][4 * k + 3] = (uint8_t)(C[k] & 1U);
        }
        for (int k = 0; k < 64; k++) C[k] = S0[C[k]];
        for (int p = 0; p < 32; p++) jh_L(&C[2 * p], &C[2 * p + 1]);
        for (int k = 0; k < 64; k++) tmp[P6[k]] = C[k];
        memcpy(C, tmp, 64);
    }

    /* Compute standard JH-256 H^0 = F_{8, 42}(H^{-1}, 0) */
    uint8_t Hm1[128], Z64[64];
    memset(Hm1, 0, sizeof(Hm1));
    memset(Z64, 0, sizeof(Z64));
    Hm1[0] = 0x01; Hm1[1] = 0x00;
    jh_F8(Hm1, Z64, 42);
    memcpy(H0_BYTES, Hm1, 128);
    jh_group(H0_BYTES, H0_NIB);

    /* Build the 8 disjoint 5-round components (A_c = 32c..32c+15, B_c = 32c+16..32c+31) */
    for (int c = 0; c < 8; c++) {
        Comp5 *cp = &COMP5[c];
        for (int i = 0; i < 16; i++) {
            cp->a_in[i] = (uint8_t)(32 * c + i);
            cp->b_in[i] = (uint8_t)(32 * c + 16 + i);
        }
        init_comp5_half(cp->a_in, cp->a_stage, cp->a_perm);
        init_comp5_half(cp->b_in, cp->b_stage, cp->b_perm);

        /* Match every nibble in a_stage[4] with its partner in b_stage[4] */
        int pk = 0;
        for (int ai = 0; ai < 16; ai++) {
            uint8_t ga = cp->a_stage[4][ai];
            uint8_t partner = (uint8_t)(ga ^ 1U);
            int bi_found = -1;
            for (int bi = 0; bi < 16; bi++) {
                if (cp->b_stage[4][bi] == partner) { bi_found = bi; break; }
            }
            cp->pair_id[pk] = (uint8_t)(ga >> 1);
            cp->pair_a_loc[pk] = (uint8_t)ai;
            cp->pair_b_loc[pk] = (uint8_t)bi_found;
            cp->pair_swapped[pk] = (uint8_t)(ga & 1U);
            pk++;
        }
    }
}

/* ---------------- Mode 1: Full standard-padded JH-256 (N = 1 / 42) ---------------- */

static void build_pad_block_64(uint8_t pad64[64]) {
    memset(pad64, 0, 64);
    pad64[0] = 0x80;
    pad64[62] = 0x02; /* 512 bits = 0x0200 */
    pad64[63] = 0x00;
}

static void nib_bits_to_msg64(const uint8_t m_bits[256], uint8_t M[64]) {
    memset(M, 0, 64);
    for (int i = 0; i < 128; i++) {
        uint8_t b0 = m_bits[2 * i], b1 = m_bits[2 * i + 1];
        set_bit_be(M, i,       (uint8_t)((b0 >> 1) & 1U));
        set_bit_be(M, i + 256, (uint8_t)(b0 & 1U));
        set_bit_be(M, i + 128, (uint8_t)((b1 >> 1) & 1U));
        set_bit_be(M, i + 384, (uint8_t)(b1 & 1U));
    }
}

static void eval_block2_pair_n1(int q, const uint8_t m_bits[256],
                                const uint8_t b1_out[256],
                                const uint8_t pad_hi2[256],
                                const uint8_t target_b0[256],
                                uint8_t *err_out) {
    int i0 = 2 * q, i1 = 2 * q + 1;
    uint8_t a0 = (uint8_t)(b1_out[i0] ^ m_bits[i0] ^ (pad_hi2[i0] << 2));
    uint8_t a1 = (uint8_t)(b1_out[i1] ^ m_bits[i1] ^ (pad_hi2[i1] << 2));
    a0 = jh_sbox(RC_BITS[0][i0], a0);
    a1 = jh_sbox(RC_BITS[0][i1], a1);
    jh_L(&a0, &a1);
    uint8_t e = (uint8_t)(((a0 & 1U) ^ target_b0[i0]) + ((a1 & 1U) ^ target_b0[i1]));
    *err_out = e;
}

static int solve_jh256_full_n1(const uint8_t target[32], uint8_t out_msg[64]) {
    uint8_t pad64[64];
    build_pad_block_64(pad64);

    /* Extract pad_hi2[i] (2 bits entering nibble i's bits 3,2) and pad_lo1[i] (bit entering bit 0 of output) */
    uint8_t pad_hi2[256], target_after_p8[256], target_b0[256];
    for (int i = 0; i < 128; i++) {
        uint8_t t0 = get_bit_be(target, i);
        uint8_t t1 = get_bit_be(target, i + 128);
        uint8_t p_m0_hi = get_bit_be(pad64, i),       p_m0_lo = get_bit_be(pad64, i + 256);
        uint8_t p_m1_hi = get_bit_be(pad64, i + 128), p_m1_lo = get_bit_be(pad64, i + 384);
        pad_hi2[2 * i]     = (uint8_t)((p_m0_hi << 1) | p_m0_lo);
        pad_hi2[2 * i + 1] = (uint8_t)((p_m1_hi << 1) | p_m1_lo);
        target_after_p8[2 * i]     = (uint8_t)(t0 ^ p_m0_lo);
        target_after_p8[2 * i + 1] = (uint8_t)(t1 ^ p_m1_lo);
    }
    for (int i = 0; i < 256; i++) target_b0[i] = target_after_p8[P8[i]];

    uint64_t rng = 0x11112561ULL;
    for (int restart = 0; restart < 32; restart++) {
        uint8_t m_bits[256], b1_out[256], pair_err[128];
        for (int i = 0; i < 256; i++) m_bits[i] = (uint8_t)(splitmix64(&rng) & 3U);

        /* Compute initial b1_out and pair errors */
        for (int p = 0; p < 128; p++) {
            int i0 = 2 * p, i1 = 2 * p + 1;
            uint8_t a0 = jh_sbox(RC_BITS[0][i0], (uint8_t)(H0_NIB[i0] ^ (m_bits[i0] << 2)));
            uint8_t a1 = jh_sbox(RC_BITS[0][i1], (uint8_t)(H0_NIB[i1] ^ (m_bits[i1] << 2)));
            jh_L(&a0, &a1);
            b1_out[P8[i0]] = a0;
            b1_out[P8[i1]] = a1;
        }
        int tot_err = 0;
        for (int q = 0; q < 128; q++) {
            eval_block2_pair_n1(q, m_bits, b1_out, pad_hi2, target_b0, &pair_err[q]);
            tot_err += pair_err[q];
        }

        for (int step = 0; step < 4000 && tot_err > 0; step++) {
            /* Pick a random unsatisfied output pair q */
            int bad[128], nbad = 0;
            for (int q = 0; q < 128; q++) if (pair_err[q]) bad[nbad++] = q;
            int q_pick = bad[splitmix64(&rng) % (uint64_t)nbad];

            /* Candidate M_0 pairs affecting q_pick */
            int cands[3];
            cands[0] = q_pick;
            cands[1] = P8_INV[2 * q_pick] >> 1;
            cands[2] = P8_INV[2 * q_pick + 1] >> 1;

            int best_delta = 1000, best_p = -1, best_val = -1, ties = 0;
            for (int ci = 0; ci < 3; ci++) {
                int p = cands[ci];
                int dup = 0;
                for (int cj = 0; cj < ci; cj++) if (cands[cj] == p) dup = 1;
                if (dup) continue;

                int i0 = 2 * p, i1 = 2 * p + 1;
                int dst0 = P8[i0], dst1 = P8[i1];
                int aff[3] = { p, dst0 >> 1, dst1 >> 1 };
                int naff = 0, uaff[3];
                for (int k = 0; k < 3; k++) {
                    int seen = 0;
                    for (int l = 0; l < naff; l++) if (uaff[l] == aff[k]) seen = 1;
                    if (!seen) uaff[naff++] = aff[k];
                }
                int old_sum = 0;
                for (int k = 0; k < naff; k++) old_sum += pair_err[uaff[k]];

                uint8_t sav_m0 = m_bits[i0], sav_m1 = m_bits[i1];
                uint8_t sav_b0 = b1_out[dst0], sav_b1 = b1_out[dst1];
                int cur_val = (int)((sav_m0 << 2) | sav_m1);

                for (int val = 0; val < 16; val++) {
                    if (val == cur_val) continue;
                    m_bits[i0] = (uint8_t)((val >> 2) & 3U);
                    m_bits[i1] = (uint8_t)(val & 3U);
                    uint8_t a0 = jh_sbox(RC_BITS[0][i0], (uint8_t)(H0_NIB[i0] ^ (m_bits[i0] << 2)));
                    uint8_t a1 = jh_sbox(RC_BITS[0][i1], (uint8_t)(H0_NIB[i1] ^ (m_bits[i1] << 2)));
                    jh_L(&a0, &a1);
                    b1_out[dst0] = a0;
                    b1_out[dst1] = a1;

                    int new_sum = 0;
                    for (int k = 0; k < naff; k++) {
                        uint8_t e = 0;
                        eval_block2_pair_n1(uaff[k], m_bits, b1_out, pad_hi2, target_b0, &e);
                        new_sum += e;
                    }
                    int delta = new_sum - old_sum;
                    if (delta < best_delta) {
                        best_delta = delta; best_p = p; best_val = val; ties = 1;
                    } else if (delta == best_delta) {
                        ties++;
                        if ((splitmix64(&rng) % (uint64_t)ties) == 0ULL) {
                            best_p = p; best_val = val;
                        }
                    }
                }
                m_bits[i0] = sav_m0; m_bits[i1] = sav_m1;
                b1_out[dst0] = sav_b0; b1_out[dst1] = sav_b1;
            }

            /* Apply best move */
            int i0 = 2 * best_p, i1 = 2 * best_p + 1;
            int dst0 = P8[i0], dst1 = P8[i1];
            m_bits[i0] = (uint8_t)((best_val >> 2) & 3U);
            m_bits[i1] = (uint8_t)(best_val & 3U);
            uint8_t a0 = jh_sbox(RC_BITS[0][i0], (uint8_t)(H0_NIB[i0] ^ (m_bits[i0] << 2)));
            uint8_t a1 = jh_sbox(RC_BITS[0][i1], (uint8_t)(H0_NIB[i1] ^ (m_bits[i1] << 2)));
            jh_L(&a0, &a1);
            b1_out[dst0] = a0;
            b1_out[dst1] = a1;

            int aff[3] = { best_p, dst0 >> 1, dst1 >> 1 };
            for (int k = 0; k < 3; k++) {
                int q = aff[k];
                int dup = 0;
                for (int l = 0; l < k; l++) if (aff[l] == q) dup = 1;
                if (dup) continue;
                uint8_t ne = 0;
                eval_block2_pair_n1(q, m_bits, b1_out, pad_hi2, target_b0, &ne);
                tot_err += (int)ne - (int)pair_err[q];
                pair_err[q] = ne;
            }
        }

        if (tot_err == 0) {
            nib_bits_to_msg64(m_bits, out_msg);
            uint8_t check[32];
            jh256_hash(out_msg, 64, check, 1);
            if (memcmp(check, target, 32) == 0) return 1;
        }
    }
    return 0;
}

/* ---------------- Mode 2: 1-Block JH-256 Compression (N = 5 / 42, 8-Comp MITM) ---------------- */

#define HT_BITS 17
#define HT_SIZE (1U << HT_BITS)
#define HT_MASK (HT_SIZE - 1U)

typedef struct {
    uint32_t keys[HT_SIZE];
    uint16_t vals[HT_SIZE];
    uint8_t  used[HT_SIZE];
} MitmTable;

static inline uint32_t hash32(uint32_t x) {
    x ^= x >> 16;
    x *= 0x7feb352dU;
    x ^= x >> 15;
    x *= 0x846ca68bU;
    x ^= x >> 16;
    return x;
}

static inline void eval_half4(const uint8_t base_in[16], uint32_t mask16,
                              const uint8_t stage[5][16], const uint8_t perm[4][16],
                              uint8_t out16[16]) {
    uint8_t s[16], t[16];
    for (int i = 0; i < 16; i++) {
        s[i] = (uint8_t)(base_in[i] ^ (((mask16 >> i) & 1U) << 3));
    }
    for (int r = 0; r < 4; r++) {
        const uint8_t *rc = RC_BITS[r];
        const uint8_t *st = stage[r];
        const uint8_t *pm = perm[r];
        for (int i = 0; i < 16; i++) s[i] = jh_sbox(rc[st[i]], s[i]);
        for (int p = 0; p < 8; p++) jh_L(&s[2 * p], &s[2 * p + 1]);
        for (int i = 0; i < 16; i++) t[pm[i]] = s[i];
        memcpy(s, t, 16);
    }
    const uint8_t *rc4 = RC_BITS[4];
    const uint8_t *st4 = stage[4];
    for (int i = 0; i < 16; i++) out16[i] = jh_sbox(rc4[st4[i]], s[i]);
}

static int solve_comp5(int comp_idx, const uint8_t base_nib[256],
                       const uint8_t want_b0[256], MitmTable *ht,
                       uint16_t *out_mA, uint16_t *out_mB) {
    const Comp5 *cp = &COMP5[comp_idx];
    uint8_t baseA[16], baseB[16];
    uint8_t want_a[16], want_b[16];
    for (int i = 0; i < 16; i++) {
        baseA[i] = base_nib[cp->a_in[i]];
        baseB[i] = base_nib[cp->b_in[i]];
        int p = cp->pair_id[i];
        want_a[i] = want_b0[2 * p];
        want_b[i] = want_b0[2 * p + 1];
    }

    memset(ht->used, 0, HT_SIZE);

    /* Phase A: enumerate all 2^16 masks of half A */
    for (uint32_t mA = 0; mA < 65536U; mA++) {
        uint8_t outA[16];
        eval_half4(baseA, mA, cp->a_stage, cp->a_perm, outA);
        uint32_t sig = 0;
        for (int k = 0; k < 16; k++) {
            uint8_t v = outA[cp->pair_a_loc[k]];
            uint32_t bit_lo, bit_hi;
            if (!cp->pair_swapped[k]) {
                /* a = v (from A), b from B:
                 * want_b = bit3(a) ^ bit0(b)             -> bit0(b) = bit3(a) ^ want_b
                 * want_a = (bit0(a)^bit2(a)) ^ bit3(b)   -> bit3(b) = bit0(a)^bit2(a) ^ want_a */
                bit_lo = (uint32_t)(((v >> 3) & 1U) ^ want_b[k]);
                bit_hi = (uint32_t)(((v ^ (v >> 2)) & 1U) ^ want_a[k]);
            } else {
                /* b = v (from A), a from B:
                 * want_b = bit3(a) ^ bit0(b)             -> bit3(a) = bit0(b) ^ want_b
                 * want_a = (bit0(a)^bit2(a)) ^ bit3(b)   -> bit0(a)^bit2(a) = bit3(b) ^ want_a */
                bit_lo = (uint32_t)((v & 1U) ^ want_b[k]);
                bit_hi = (uint32_t)(((v >> 3) & 1U) ^ want_a[k]);
            }
            sig |= (bit_lo << k) | (bit_hi << (k + 16));
        }
        uint32_t slot = hash32(sig) & HT_MASK;
        while (ht->used[slot]) {
            if (ht->keys[slot] == sig) break;
            slot = (slot + 1U) & HT_MASK;
        }
        if (!ht->used[slot]) {
            ht->used[slot] = 1;
            ht->keys[slot] = sig;
            ht->vals[slot] = (uint16_t)mA;
        }
    }

    /* Phase B: enumerate all 2^16 masks of half B and probe table */
    for (uint32_t mB = 0; mB < 65536U; mB++) {
        uint8_t outB[16];
        eval_half4(baseB, mB, cp->b_stage, cp->b_perm, outB);
        uint32_t sig = 0;
        for (int k = 0; k < 16; k++) {
            uint8_t v = outB[cp->pair_b_loc[k]];
            uint32_t bit_lo, bit_hi;
            if (!cp->pair_swapped[k]) {
                bit_lo = (uint32_t)(v & 1U);
                bit_hi = (uint32_t)((v >> 3) & 1U);
            } else {
                bit_lo = (uint32_t)((v >> 3) & 1U);
                bit_hi = (uint32_t)((v ^ (v >> 2)) & 1U);
            }
            sig |= (bit_lo << k) | (bit_hi << (k + 16));
        }
        uint32_t slot = hash32(sig) & HT_MASK;
        while (ht->used[slot]) {
            if (ht->keys[slot] == sig) {
                *out_mA = ht->vals[slot];
                *out_mB = (uint16_t)mB;
                return 1;
            }
            slot = (slot + 1U) & HT_MASK;
        }
    }
    return 0;
}

typedef struct {
    const uint8_t *target;
    uint8_t target_after_p8[256];
    atomic_int *found;
    atomic_uint_fast64_t *next_seed;
    pthread_mutex_t *mu;
    uint8_t *out_msg;
    uint64_t *winning_seed;
} WorkerCtx;

static void *compress_n5_worker(void *arg) {
    WorkerCtx *ctx = (WorkerCtx *)arg;
    MitmTable *ht = (MitmTable *)malloc(sizeof(MitmTable));
    if (!ht) return NULL;

    while (!atomic_load_explicit(ctx->found, memory_order_relaxed)) {
        uint64_t seed = atomic_fetch_add_explicit(ctx->next_seed, 1ULL, memory_order_relaxed);
        if (seed >= 20000ULL) break;

        uint64_t rng = 0x55550005ULL + seed * 0x9e3779b97f4a7c15ULL;
        uint8_t m_lo[256], base_nib[256], want_b0[256];
        for (int i = 0; i < 4; i++) {
            uint64_t r = splitmix64(&rng);
            for (int b = 0; b < 64; b++) m_lo[64 * i + b] = (uint8_t)((r >> b) & 1U);
        }
        for (int i = 0; i < 256; i++) {
            base_nib[i] = (uint8_t)(H0_NIB[i] ^ (m_lo[i] << 2));
        }
        for (int i = 0; i < 256; i++) {
            int dst = P8[i];
            want_b0[i] = (uint8_t)(ctx->target_after_p8[dst] ^ m_lo[dst]);
        }

        uint16_t mA[8], mB[8];
        int all_ok = 1;
        for (int c = 0; c < 8; c++) {
            if (atomic_load_explicit(ctx->found, memory_order_relaxed)) { all_ok = 0; break; }
            if (!solve_comp5(c, base_nib, want_b0, ht, &mA[c], &mB[c])) {
                all_ok = 0;
                break;
            }
        }
        if (all_ok) {
            uint8_t m_bits[256];
            for (int c = 0; c < 8; c++) {
                for (int i = 0; i < 16; i++) {
                    int ga = COMP5[c].a_in[i];
                    int gb = COMP5[c].b_in[i];
                    m_bits[ga] = (uint8_t)((((mA[c] >> i) & 1U) << 1) | m_lo[ga]);
                    m_bits[gb] = (uint8_t)((((mB[c] >> i) & 1U) << 1) | m_lo[gb]);
                }
            }
            uint8_t cand_msg[64], check[32];
            nib_bits_to_msg64(m_bits, cand_msg);
            jh256_compress(cand_msg, check, 5);
            if (memcmp(check, ctx->target, 32) == 0) {
                pthread_mutex_lock(ctx->mu);
                if (!atomic_load(ctx->found)) {
                    memcpy(ctx->out_msg, cand_msg, 64);
                    *ctx->winning_seed = seed;
                    atomic_store(ctx->found, 1);
                }
                pthread_mutex_unlock(ctx->mu);
                break;
            }
        }
    }

    free(ht);
    return NULL;
}

static int solve_jh256_compress_n5(const uint8_t target[32], int threads,
                                   uint8_t out_msg[64], uint64_t *out_seed) {
    if (threads < 1) threads = 1;
    if (threads > 3) threads = 3;

    WorkerCtx ctx;
    ctx.target = target;
    for (int i = 0; i < 128; i++) {
        ctx.target_after_p8[2 * i]     = get_bit_be(target, i);
        ctx.target_after_p8[2 * i + 1] = get_bit_be(target, i + 128);
    }
    atomic_int found = 0;
    atomic_uint_fast64_t next_seed = 0;
    pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
    uint64_t win_seed = 0;
    ctx.found = &found;
    ctx.next_seed = &next_seed;
    ctx.mu = &mu;
    ctx.out_msg = out_msg;
    ctx.winning_seed = &win_seed;

    pthread_t tids[3];
    for (int t = 0; t < threads; t++) {
        pthread_create(&tids[t], NULL, compress_n5_worker, &ctx);
    }
    for (int t = 0; t < threads; t++) pthread_join(tids[t], NULL);
    pthread_mutex_destroy(&mu);

    if (out_seed) *out_seed = win_seed;
    return atomic_load(&found) ? 1 : 0;
}

/* ---------------- Self-test ---------------- */

static int self_test(int threads) {
    /* 1. Full 42-round official JH-256 KATs */
    {
        uint8_t got[32], exp[32];
        jh256_hash((const uint8_t *)"", 0, got, 42);
        parse_hex("46e64619c18bb0a92a5e87185a47eef83ca747b8fcc8e1412921357e326df434", exp, 32);
        if (memcmp(got, exp, 32) != 0) { fprintf(stderr, "JH-256('') KAT failed\n"); return 0; }

        jh256_hash((const uint8_t *)"abc", 3, got, 42);
        parse_hex("924bc82f24a76d519d4f69493da7fa70dc88bdb6016b6d1cc1dcf7def15e9cdd", exp, 32);
        if (memcmp(got, exp, 32) != 0) { fprintf(stderr, "JH-256('abc') KAT failed\n"); return 0; }
    }

    uint8_t zero[32], rnd[32], msg[64];
    memset(zero, 0, sizeof(zero));
    for (int i = 0; i < 32; i++) rnd[i] = (uint8_t)((i * 41 + 19) & 0xff);

    double t0, dt_f1_z, dt_f1_r, dt_c5_z, dt_c5_r;
    uint64_t s_z = 0, s_r = 0;

    t0 = now_sec();
    if (!solve_jh256_full_n1(zero, msg)) { fprintf(stderr, "JH-256 full-n1 zero failed\n"); return 0; }
    dt_f1_z = (now_sec() - t0) * 1e3;

    t0 = now_sec();
    if (!solve_jh256_full_n1(rnd, msg)) { fprintf(stderr, "JH-256 full-n1 rand failed\n"); return 0; }
    dt_f1_r = (now_sec() - t0) * 1e3;

    t0 = now_sec();
    if (!solve_jh256_compress_n5(zero, threads, msg, &s_z)) { fprintf(stderr, "JH-256 compress-n5 zero failed\n"); return 0; }
    dt_c5_z = (now_sec() - t0) * 1e3;

    t0 = now_sec();
    if (!solve_jh256_compress_n5(rnd, threads, msg, &s_r)) { fprintf(stderr, "JH-256 compress-n5 rand failed\n"); return 0; }
    dt_c5_r = (now_sec() - t0) * 1e3;

    printf("self-test OK (2/2 full 42-round JH-256 KATs + "
           "full-n1 [zero=%.3f ms, rand=%.3f ms] + "
           "compress-n5 (%dT) [zero=%.3f ms (seed=%llu), rand=%.3f ms (seed=%llu)])\n",
           dt_f1_z, dt_f1_r, threads, dt_c5_z, (unsigned long long)s_z,
           dt_c5_r, (unsigned long long)s_r);
    return 1;
}

int main(int argc, char **argv) {
    init_jh();
    int do_selftest = 0, mode = 1; /* 0 = full-n1, 1 = compress-n5 */
    int threads = 3;
    const char *target_hex = NULL, *out_path = NULL;
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--self-test") == 0) do_selftest = 1;
        else if (strcmp(argv[i], "--mode") == 0 && i + 1 < argc) {
            const char *m = argv[++i];
            if (strcmp(m, "full-n1") == 0) mode = 0;
            else if (strcmp(m, "compress-n5") == 0) mode = 1;
            else { fprintf(stderr, "Unknown --mode %s (use full-n1 or compress-n5)\n", m); return 1; }
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) target_hex = argv[++i];
        else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc) out_path = argv[++i];
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            threads = atoi(argv[++i]);
            if (threads < 1) threads = 1;
            if (threads > 3) threads = 3;
        }
    }
    if (do_selftest) return self_test(threads) ? 0 : 1;
    if (!target_hex) {
        fprintf(stderr, "Usage: %s --self-test | --target <64-hex> [--mode full-n1|compress-n5] [--threads 1..3] [--out <file>]\n", argv[0]);
        return 1;
    }
    uint8_t target[32], msg[64];
    if (!parse_hex(target_hex, target, 32)) { fprintf(stderr, "Invalid 64-hex target\n"); return 1; }

    double t0 = now_sec();
    uint64_t seed = 0;
    int ok = (mode == 0) ? solve_jh256_full_n1(target, msg)
                         : solve_jh256_compress_n5(target, threads, msg, &seed);
    double dt_ms = (now_sec() - t0) * 1e3;
    if (!ok) { fprintf(stderr, "Solve failed\n"); return 1; }

    if (out_path) {
        FILE *f = fopen(out_path, "wb");
        if (!f || fwrite(msg, 1, 64, f) != 64) { if (f) fclose(f); return 1; }
        fclose(f);
    }
    printf("mode=%s\n", (mode == 0) ? "jh256-full-n1" : "jh256-compress-n5");
    printf("target=%s\n", target_hex);
    printf("msg_len=64\n");
    if (mode == 1) printf("seed=%llu\n", (unsigned long long)seed);
    printf("elapsed_ms=%.3f\n", dt_ms);
    if (!out_path) { printf("msg_hex="); print_hex(msg, 64); printf("\n"); }
    return 0;
}
