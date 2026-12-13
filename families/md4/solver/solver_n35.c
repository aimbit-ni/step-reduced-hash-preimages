#include "md4_common.h"

#define LANES 8u

void n35_init(n35_pre_t *pre, const uint32_t target[4], const uint32_t iv[4],
              uint32_t anchor) {
    for (unsigned i = 0; i < 4u; i++) {
        pre->iv[i] = iv[i];
        pre->target[i] = target[i];
    }
    pre->anchor = anchor;

    uint32_t a_t = target[0];
    uint32_t b_t = target[1];
    uint32_t c_t = target[2];
    uint32_t d_t = target[3];

    uint32_t w_mk2 = (uint32_t)(0u - MD4_K2);
    uint32_t w10 = rotr32(anchor, 9u) - MD4_K2;
    pre->w_mk2 = w_mk2;
    pre->w10 = w10;

    uint32_t q30 = rotr32(c_t, 11u) - (d_t ^ a_t ^ b_t) - w_mk2 - MD4_K3;
    uint32_t q29 = rotr32(d_t, 9u) - (a_t ^ b_t ^ q30) - w_mk2 - MD4_K3;
    uint32_t q28 = rotr32(a_t, 3u) - (b_t ^ q30 ^ q29) - w_mk2 - MD4_K3;
    pre->q30 = q30;
    pre->q29 = q29;
    pre->q28 = q28;

    uint32_t q0 = rotl32(iv[0] + md4_if(iv[1], iv[2], iv[3]) + w_mk2, 3u);
    uint32_t q1 = rotl32(iv[3] + md4_if(q0, iv[1], iv[2]) + w_mk2, 7u);
    uint32_t q2 = rotl32(iv[2] + md4_if(q1, q0, iv[1]) + w_mk2, 11u);
    pre->q0 = q0;
    pre->q1 = q1;
    pre->q2 = q2;

    pre->c_w3 = rotr32(q28, 3u) - MD4_K2;
    pre->c_w7 = rotr32(q29, 5u) - MD4_K2;
    pre->maj_28_a_and = q28 & anchor;
    pre->maj_28_a_xor = q28 ^ anchor;
    pre->c_w11 = rotr32(q30, 9u) - anchor - MD4_K2;
    pre->maj_29_28_and = q29 & q28;
    pre->maj_29_28_xor = q29 ^ q28;
    pre->c_w15 = rotr32(b_t, 13u) - md4_maj(q30, q29, q28) - MD4_K2;
    pre->c_q3 = iv[1] + md4_if(q2, q1, q0);
}

static inline uint32_t n35_eval_one(const n35_pre_t *pre, uint32_t q27) {
    uint32_t a26 = pre->anchor;
    uint32_t w_mk2 = pre->w_mk2;
    uint32_t q0 = pre->q0;
    uint32_t q1 = pre->q1;
    uint32_t q2 = pre->q2;

    uint32_t w3 = pre->c_w3 - (q27 & a26);
    uint32_t w7 = pre->c_w7 - (pre->maj_28_a_and | (pre->maj_28_a_xor & q27));
    uint32_t w11 = pre->c_w11 - (pre->maj_29_28_and | (pre->maj_29_28_xor & q27));
    uint32_t w15 = pre->c_w15 - q27;

    uint32_t q3 = rotl32(pre->c_q3 + w3, 19u);
    uint32_t q4 = rotl32(q0 + md4_if(q3, q2, q1) + w_mk2, 3u);
    uint32_t q5 = rotl32(q1 + md4_if(q4, q3, q2) + w_mk2, 7u);
    uint32_t q6 = rotl32(q2 + md4_if(q5, q4, q3) + w_mk2, 11u);
    uint32_t q7 = rotl32(q3 + md4_if(q6, q5, q4) + w7, 19u);
    uint32_t q8 = rotl32(q4 + md4_if(q7, q6, q5) + w_mk2, 3u);
    uint32_t q9 = rotl32(q5 + md4_if(q8, q7, q6) + w_mk2, 7u);
    uint32_t q10 = rotl32(q6 + md4_if(q9, q8, q7) + pre->w10, 11u);
    uint32_t q11 = rotl32(q7 + md4_if(q10, q9, q8) + w11, 19u);

    uint32_t w12 = (uint32_t)(0u - q8 - md4_if(q11, q10, q9));
    uint32_t w13 = (uint32_t)(0u - q9 - q10);
    uint32_t w14 = (uint32_t)(0u - q10 - q11);

    uint32_t q15 = rotl32(q11 + w15, 19u);
    uint32_t q19 = rotl32(w12 + q15 + MD4_K2, 13u);
    uint32_t q23 = rotl32(w13 + q19 + MD4_K2, 13u);
    return rotl32(w14 + q23 + MD4_K2, 13u);
}

uint64_t n35_scan_range(const n35_pre_t *pre, uint64_t start, uint64_t count,
                        uint32_t offset, md4_hit_cb on_hit, void *user) {
    uint64_t done = 0;
    const uint32_t a26 = pre->anchor;
    const uint32_t w_mk2 = pre->w_mk2;
    const uint32_t w10 = pre->w10;
    const uint32_t q0 = pre->q0;
    const uint32_t q1 = pre->q1;
    const uint32_t q2 = pre->q2;
    const uint32_t c_w3 = pre->c_w3;
    const uint32_t c_w7 = pre->c_w7;
    const uint32_t maj28_and = pre->maj_28_a_and;
    const uint32_t maj28_xor = pre->maj_28_a_xor;
    const uint32_t c_w11 = pre->c_w11;
    const uint32_t maj29_and = pre->maj_29_28_and;
    const uint32_t maj29_xor = pre->maj_29_28_xor;
    const uint32_t c_w15 = pre->c_w15;
    const uint32_t c_q3 = pre->c_q3;

    while (done + LANES <= count) {
        uint32_t base = (uint32_t)(start + done) + offset;
        uint32_t match_mask = 0;
        for (unsigned l = 0; l < LANES; l++) {
            uint32_t q27 = base + l;
            uint32_t w3 = c_w3 - (q27 & a26);
            uint32_t w7 = c_w7 - (maj28_and | (maj28_xor & q27));
            uint32_t w11 = c_w11 - (maj29_and | (maj29_xor & q27));
            uint32_t w15 = c_w15 - q27;

            uint32_t q3 = rotl32(c_q3 + w3, 19u);
            uint32_t q4 = rotl32(q0 + md4_if(q3, q2, q1) + w_mk2, 3u);
            uint32_t q5 = rotl32(q1 + md4_if(q4, q3, q2) + w_mk2, 7u);
            uint32_t q6 = rotl32(q2 + md4_if(q5, q4, q3) + w_mk2, 11u);
            uint32_t q7 = rotl32(q3 + md4_if(q6, q5, q4) + w7, 19u);
            uint32_t q8 = rotl32(q4 + md4_if(q7, q6, q5) + w_mk2, 3u);
            uint32_t q9 = rotl32(q5 + md4_if(q8, q7, q6) + w_mk2, 7u);
            uint32_t q10 = rotl32(q6 + md4_if(q9, q8, q7) + w10, 11u);
            uint32_t q11 = rotl32(q7 + md4_if(q10, q9, q8) + w11, 19u);

            uint32_t w12 = (uint32_t)(0u - q8 - md4_if(q11, q10, q9));
            uint32_t w13 = (uint32_t)(0u - q9 - q10);
            uint32_t w14 = (uint32_t)(0u - q10 - q11);

            uint32_t q15 = rotl32(q11 + w15, 19u);
            uint32_t q19 = rotl32(w12 + q15 + MD4_K2, 13u);
            uint32_t q23 = rotl32(w13 + q19 + MD4_K2, 13u);
            uint32_t q27_out = rotl32(w14 + q23 + MD4_K2, 13u);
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
        if (n35_eval_one(pre, q27) == q27) {
            on_hit(q27, user);
        }
        done++;
    }
    return count;
}

void n35_reconstruct(const n35_pre_t *pre, uint32_t q27, uint32_t w[16]) {
    uint32_t a26 = pre->anchor;
    uint32_t w_mk2 = pre->w_mk2;
    uint32_t q0 = pre->q0;
    uint32_t q1 = pre->q1;
    uint32_t q2 = pre->q2;

    uint32_t w3 = pre->c_w3 - (q27 & a26);
    uint32_t w7 = pre->c_w7 - (pre->maj_28_a_and | (pre->maj_28_a_xor & q27));
    uint32_t w11 = pre->c_w11 - (pre->maj_29_28_and | (pre->maj_29_28_xor & q27));
    uint32_t w15 = pre->c_w15 - q27;

    uint32_t q3 = rotl32(pre->c_q3 + w3, 19u);
    uint32_t q4 = rotl32(q0 + md4_if(q3, q2, q1) + w_mk2, 3u);
    uint32_t q5 = rotl32(q1 + md4_if(q4, q3, q2) + w_mk2, 7u);
    uint32_t q6 = rotl32(q2 + md4_if(q5, q4, q3) + w_mk2, 11u);
    uint32_t q7 = rotl32(q3 + md4_if(q6, q5, q4) + w7, 19u);
    uint32_t q8 = rotl32(q4 + md4_if(q7, q6, q5) + w_mk2, 3u);
    uint32_t q9 = rotl32(q5 + md4_if(q8, q7, q6) + w_mk2, 7u);
    uint32_t q10 = rotl32(q6 + md4_if(q9, q8, q7) + pre->w10, 11u);
    uint32_t q11 = rotl32(q7 + md4_if(q10, q9, q8) + w11, 19u);

    w[0] = w_mk2;
    w[1] = w_mk2;
    w[2] = w_mk2;
    w[3] = w3;
    w[4] = w_mk2;
    w[5] = w_mk2;
    w[6] = w_mk2;
    w[7] = w7;
    w[8] = w_mk2;
    w[9] = w_mk2;
    w[10] = pre->w10;
    w[11] = w11;
    w[12] = (uint32_t)(0u - q8 - md4_if(q11, q10, q9));
    w[13] = (uint32_t)(0u - q9 - q10);
    w[14] = (uint32_t)(0u - q10 - q11);
    w[15] = w15;
}
