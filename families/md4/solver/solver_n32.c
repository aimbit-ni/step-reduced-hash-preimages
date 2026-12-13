#include "md4_common.h"

#define LANES 8u

void n32_init(n32_pre_t *pre, const uint32_t target[4], const uint32_t iv[4]) {
    for (unsigned i = 0; i < 4u; i++) {
        pre->iv[i] = iv[i];
        pre->target[i] = target[i];
    }
    uint32_t a_t = target[0];
    uint32_t b_t = target[1];
    uint32_t c_t = target[2];
    uint32_t d_t = target[3];
    uint32_t v = a_t;
    pre->v = v;

    uint32_t w0 = rotr32(v, 3u) - 2u * v - MD4_K2;
    uint32_t w4 = rotr32(v, 5u) - 2u * v - MD4_K2;
    uint32_t w7 = rotr32(d_t, 5u) - 2u * v - MD4_K2;
    uint32_t w8 = rotr32(v, 9u) - 2u * v - MD4_K2;

    pre->w_fixed[0] = w0;
    pre->w_fixed[1] = w0;
    pre->w_fixed[2] = w0;
    pre->w_fixed[3] = w0;
    pre->w_fixed[4] = w4;
    pre->w_fixed[5] = w4;
    pre->w_fixed[6] = w4;
    pre->w_fixed[7] = w7;
    pre->w_fixed[8] = w8;
    pre->w_fixed[9] = w8;
    pre->w_fixed[10] = w8;

    static const unsigned s1[4] = {3u, 7u, 11u, 19u};
    uint32_t ring[4] = {iv[0], iv[3], iv[2], iv[1]}; /* Q-4, Q-3, Q-2, Q-1 */
    for (unsigned i = 0; i < 11u; i++) {
        uint32_t qm4 = ring[i & 3u];
        uint32_t qm3 = ring[(i + 1u) & 3u];
        uint32_t qm2 = ring[(i + 2u) & 3u];
        uint32_t qm1 = ring[(i + 3u) & 3u];
        uint32_t qi = rotl32(qm4 + md4_if(qm1, qm2, qm3) + pre->w_fixed[i], s1[i & 3u]);
        pre->q_fixed[i] = qi;
        ring[i & 3u] = qi;
    }

    pre->c_w11 = rotr32(c_t, 9u) - v - MD4_K2;
    pre->maj_dv = d_t & v;
    pre->xor_dv = d_t ^ v;
    pre->c_w15 = rotr32(b_t, 13u) - md4_maj(c_t, d_t, v) - MD4_K2;
    pre->c_q11 = pre->q_fixed[7] + md4_if(pre->q_fixed[10], pre->q_fixed[9], pre->q_fixed[8]);
    pre->c_w12 = rotr32(v, 3u) - pre->q_fixed[8];
    pre->c_w13 = rotr32(v, 7u) - pre->q_fixed[9];
    pre->c_w14 = rotr32(v, 11u) - pre->q_fixed[10];
    pre->notv_q10 = (~v) & pre->q_fixed[10];
}

static inline uint32_t n32_eval_one(const n32_pre_t *pre, uint32_t q27) {
    uint32_t v = pre->v;
    uint32_t q9 = pre->q_fixed[9];
    uint32_t q10 = pre->q_fixed[10];

    uint32_t w11 = pre->c_w11 - (pre->maj_dv | (pre->xor_dv & q27));
    uint32_t q11 = rotl32(pre->c_q11 + w11, 19u);
    uint32_t w15 = pre->c_w15 - q27;
    uint32_t w12 = pre->c_w12 - md4_if(q11, q10, q9);
    uint32_t w13 = pre->c_w13 - ((v & q11) | pre->notv_q10);
    uint32_t w14 = pre->c_w14 - (v | q11);

    uint32_t q15 = rotl32(q11 + v + w15, 19u);
    uint32_t q19 = rotl32(w12 + q15 + v + MD4_K2, 13u);
    uint32_t q23 = rotl32(w13 + q19 + v + MD4_K2, 13u);
    return rotl32(w14 + q23 + v + MD4_K2, 13u);
}

uint64_t n32_scan_range(const n32_pre_t *pre, uint64_t start, uint64_t count,
                        uint32_t offset, md4_hit_cb on_hit, void *user) {
    uint64_t done = 0;
    const uint32_t v = pre->v;
    const uint32_t q9 = pre->q_fixed[9];
    const uint32_t q10 = pre->q_fixed[10];
    const uint32_t c_w11 = pre->c_w11;
    const uint32_t maj_dv = pre->maj_dv;
    const uint32_t xor_dv = pre->xor_dv;
    const uint32_t c_w15 = pre->c_w15;
    const uint32_t c_q11 = pre->c_q11;
    const uint32_t c_w12 = pre->c_w12;
    const uint32_t c_w13 = pre->c_w13;
    const uint32_t c_w14 = pre->c_w14;
    const uint32_t notv_q10 = pre->notv_q10;

    while (done + LANES <= count) {
        uint32_t base = (uint32_t)(start + done) + offset;
        uint32_t match_mask = 0;
        for (unsigned l = 0; l < LANES; l++) {
            uint32_t q27 = base + l;
            uint32_t w11 = c_w11 - (maj_dv | (xor_dv & q27));
            uint32_t q11 = rotl32(c_q11 + w11, 19u);
            uint32_t w15 = c_w15 - q27;
            uint32_t w12 = c_w12 - md4_if(q11, q10, q9);
            uint32_t w13 = c_w13 - ((v & q11) | notv_q10);
            uint32_t w14 = c_w14 - (v | q11);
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
        if (n32_eval_one(pre, q27) == q27) {
            on_hit(q27, user);
        }
        done++;
    }
    return count;
}

void n32_reconstruct(const n32_pre_t *pre, uint32_t q27, uint32_t w[16]) {
    for (unsigned i = 0; i < 11u; i++) {
        w[i] = pre->w_fixed[i];
    }
    uint32_t v = pre->v;
    uint32_t q9 = pre->q_fixed[9];
    uint32_t q10 = pre->q_fixed[10];

    uint32_t w11 = pre->c_w11 - (pre->maj_dv | (pre->xor_dv & q27));
    uint32_t q11 = rotl32(pre->c_q11 + w11, 19u);
    w[11] = w11;
    w[12] = pre->c_w12 - md4_if(q11, q10, q9);
    w[13] = pre->c_w13 - ((v & q11) | pre->notv_q10);
    w[14] = pre->c_w14 - (v | q11);
    w[15] = pre->c_w15 - q27;
}
