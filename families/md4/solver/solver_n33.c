#include "md4_common.h"

#define LANES 8u

void n33_init(n33_pre_t *pre, const uint32_t target[4], const uint32_t iv[4]) {
    for (unsigned i = 0; i < 4u; i++) {
        pre->iv[i] = iv[i];
        pre->target[i] = target[i];
    }
    uint32_t a_t = target[0];
    uint32_t b_t = target[1];
    uint32_t c_t = target[2];
    uint32_t d_t = target[3];
    uint32_t v = d_t;
    pre->v = v;

    uint32_t w0 = rotr32(v, 3u) - 2u * v - MD4_K2;
    uint32_t w4 = rotr32(v, 5u) - 2u * v - MD4_K2;
    uint32_t w8 = rotr32(v, 9u) - 2u * v - MD4_K2;
    uint32_t q28 = rotr32(a_t, 3u) - (b_t ^ c_t ^ v) - w0 - MD4_K3;
    uint32_t w3 = rotr32(q28, 3u) - 2u * v - MD4_K2;
    pre->q28 = q28;

    pre->w_fixed[0] = w0;
    pre->w_fixed[1] = w0;
    pre->w_fixed[2] = w0;
    pre->w_fixed[3] = w3;
    pre->w_fixed[4] = w4;
    pre->w_fixed[5] = w4;
    pre->w_fixed[6] = w4;
    pre->w_fixed[7] = 0u;
    pre->w_fixed[8] = w8;
    pre->w_fixed[9] = w8;
    pre->w_fixed[10] = w8;

    static const unsigned s1[4] = {3u, 7u, 11u, 19u};
    uint32_t ring[4] = {iv[0], iv[3], iv[2], iv[1]}; /* Q-4, Q-3, Q-2, Q-1 */
    for (unsigned i = 0; i < 7u; i++) {
        uint32_t qm4 = ring[i & 3u];
        uint32_t qm3 = ring[(i + 1u) & 3u];
        uint32_t qm2 = ring[(i + 2u) & 3u];
        uint32_t qm1 = ring[(i + 3u) & 3u];
        uint32_t qi = rotl32(qm4 + md4_if(qm1, qm2, qm3) + pre->w_fixed[i], s1[i & 3u]);
        pre->q_fixed[i] = qi;
        ring[i & 3u] = qi;
    }

    pre->c_w7 = rotr32(v, 5u) - v - MD4_K2;
    pre->maj_28_v_and = q28 & v;
    pre->maj_28_v_xor = q28 ^ v;
    pre->c_w11 = rotr32(c_t, 9u) - v - MD4_K2;
    pre->c_w15 = rotr32(b_t, 13u) - md4_maj(c_t, v, q28) - MD4_K2;

    pre->c_q7 = pre->q_fixed[3] + md4_if(pre->q_fixed[6], pre->q_fixed[5], pre->q_fixed[4]);
    pre->c_q8 = pre->q_fixed[4] + w8;
    pre->c_q9 = pre->q_fixed[5] + w8;
    pre->c_q10 = pre->q_fixed[6] + w8;
    pre->c_w12 = rotr32(v, 3u);
    pre->c_w13 = rotr32(v, 7u);
    pre->c_w14 = rotr32(v, 11u);
}

static inline uint32_t n33_eval_one(const n33_pre_t *pre, uint32_t q27) {
    uint32_t v = pre->v;
    uint32_t q5 = pre->q_fixed[5];
    uint32_t q6 = pre->q_fixed[6];

    uint32_t maj_28_v_27 = pre->maj_28_v_and | (pre->maj_28_v_xor & q27);
    uint32_t w7 = pre->c_w7 - maj_28_v_27;
    uint32_t w11 = pre->c_w11 - maj_28_v_27;
    uint32_t w15 = pre->c_w15 - q27;

    uint32_t q7 = rotl32(pre->c_q7 + w7, 19u);
    uint32_t q8 = rotl32(pre->c_q8 + md4_if(q7, q6, q5), 3u);
    uint32_t q9 = rotl32(pre->c_q9 + md4_if(q8, q7, q6), 7u);
    uint32_t q10 = rotl32(pre->c_q10 + md4_if(q9, q8, q7), 11u);
    uint32_t q11 = rotl32(q7 + md4_if(q10, q9, q8) + w11, 19u);

    uint32_t w12 = pre->c_w12 - q8 - md4_if(q11, q10, q9);
    uint32_t w13 = pre->c_w13 - q9 - md4_if(v, q11, q10);
    uint32_t w14 = pre->c_w14 - q10 - (v | q11);

    uint32_t q15 = rotl32(q11 + v + w15, 19u);
    uint32_t q19 = rotl32(w12 + q15 + v + MD4_K2, 13u);
    uint32_t q23 = rotl32(w13 + q19 + v + MD4_K2, 13u);
    return rotl32(w14 + q23 + v + MD4_K2, 13u);
}

uint64_t n33_scan_range(const n33_pre_t *pre, uint64_t start, uint64_t count,
                        uint32_t offset, md4_hit_cb on_hit, void *user) {
    uint64_t done = 0;
    const uint32_t v = pre->v;
    const uint32_t q5 = pre->q_fixed[5];
    const uint32_t q6 = pre->q_fixed[6];
    const uint32_t c_w7 = pre->c_w7;
    const uint32_t maj_and = pre->maj_28_v_and;
    const uint32_t maj_xor = pre->maj_28_v_xor;
    const uint32_t c_w11 = pre->c_w11;
    const uint32_t c_w15 = pre->c_w15;
    const uint32_t c_q7 = pre->c_q7;
    const uint32_t c_q8 = pre->c_q8;
    const uint32_t c_q9 = pre->c_q9;
    const uint32_t c_q10 = pre->c_q10;
    const uint32_t c_w12 = pre->c_w12;
    const uint32_t c_w13 = pre->c_w13;
    const uint32_t c_w14 = pre->c_w14;

    while (done + LANES <= count) {
        uint32_t base = (uint32_t)(start + done) + offset;
        uint32_t match_mask = 0;
        for (unsigned l = 0; l < LANES; l++) {
            uint32_t q27 = base + l;
            uint32_t maj_28_v_27 = maj_and | (maj_xor & q27);
            uint32_t w7 = c_w7 - maj_28_v_27;
            uint32_t w11 = c_w11 - maj_28_v_27;
            uint32_t w15 = c_w15 - q27;

            uint32_t q7 = rotl32(c_q7 + w7, 19u);
            uint32_t q8 = rotl32(c_q8 + md4_if(q7, q6, q5), 3u);
            uint32_t q9 = rotl32(c_q9 + md4_if(q8, q7, q6), 7u);
            uint32_t q10 = rotl32(c_q10 + md4_if(q9, q8, q7), 11u);
            uint32_t q11 = rotl32(q7 + md4_if(q10, q9, q8) + w11, 19u);

            uint32_t w12 = c_w12 - q8 - md4_if(q11, q10, q9);
            uint32_t w13 = c_w13 - q9 - md4_if(v, q11, q10);
            uint32_t w14 = c_w14 - q10 - (v | q11);

            uint32_t q15 = rotl32(q11 + v + w15, 19u);
            uint32_t q19 = rotl32(w12 + q15 + v + MD4_K2, 13u);
            uint32_t q23 = rotl32(w13 + q19 + v + MD4_K2, 13u);
            uint32_t q27_out = rotl32(w14 + q23 + v + MD4_K2, 13u);
            match_mask |= ((uint32_t)(q27_out == q27)) << l;
        }
        if (match_mask != 0u) {
            for (unsigned l = 0; l < LANES; l++) {
                if ((match_mask >> l) & 1u) {
                    on_hit(base + l, user);
                }
            }
        }
        done += LANES;
    }

    while (done < count) {
        uint32_t q27 = (uint32_t)(start + done) + offset;
        if (n33_eval_one(pre, q27) == q27) {
            on_hit(q27, user);
        }
        done++;
    }
    return count;
}

void n33_reconstruct(const n33_pre_t *pre, uint32_t q27, uint32_t w[16]) {
    for (unsigned i = 0; i < 11u; i++) {
        w[i] = pre->w_fixed[i];
    }
    uint32_t v = pre->v;
    uint32_t q5 = pre->q_fixed[5];
    uint32_t q6 = pre->q_fixed[6];

    uint32_t maj_28_v_27 = pre->maj_28_v_and | (pre->maj_28_v_xor & q27);
    uint32_t w7 = pre->c_w7 - maj_28_v_27;
    uint32_t w11 = pre->c_w11 - maj_28_v_27;

    uint32_t q7 = rotl32(pre->c_q7 + w7, 19u);
    uint32_t q8 = rotl32(pre->c_q8 + md4_if(q7, q6, q5), 3u);
    uint32_t q9 = rotl32(pre->c_q9 + md4_if(q8, q7, q6), 7u);
    uint32_t q10 = rotl32(pre->c_q10 + md4_if(q9, q8, q7), 11u);
    uint32_t q11 = rotl32(q7 + md4_if(q10, q9, q8) + w11, 19u);

    w[7] = w7;
    w[11] = w11;
    w[12] = pre->c_w12 - q8 - md4_if(q11, q10, q9);
    w[13] = pre->c_w13 - q9 - md4_if(v, q11, q10);
    w[14] = pre->c_w14 - q10 - (v | q11);
    w[15] = pre->c_w15 - q27;
}
