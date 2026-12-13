#ifndef MD4_COMMON_H
#define MD4_COMMON_H

#include <stddef.h>
#include <stdint.h>

#define MD4_IV_A 0x67452301u
#define MD4_IV_B 0xefcdab89u
#define MD4_IV_C 0x98badcfeu
#define MD4_IV_D 0x10325476u

#define MD4_K1 0x00000000u
#define MD4_K2 0x5a827999u
#define MD4_K3 0x6ed9eba1u

#define MD4_DEFAULT_N35_ANCHOR 0x729b05a0u

static inline uint32_t rotl32(uint32_t x, unsigned s) {
    return (x << s) | (x >> (32u - s));
}

static inline uint32_t rotr32(uint32_t x, unsigned s) {
    return (x >> s) | (x << (32u - s));
}

static inline uint32_t md4_if(uint32_t x, uint32_t y, uint32_t z) {
    return z ^ (x & (y ^ z));
}

static inline uint32_t md4_maj(uint32_t x, uint32_t y, uint32_t z) {
    return (x & y) | ((x ^ y) & z);
}

static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ull;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
    return x ^ (x >> 31);
}

/* Forward RFC 1320 physical-slot MD4 compression (no padding, no feed-forward). */
void md4_compress_physical(const uint32_t w[16], unsigned steps,
                           const uint32_t iv[4], uint32_t out[4]);

/* Rolling-register MD4 compression with IV feed-forward. */
void md4_compress_rolling(const uint32_t w[16], unsigned steps,
                          const uint32_t iv[4], uint32_t out[4]);

/* Full RFC 1320 padded MD4 hash for self-testing. */
void md4_padded_hash(const uint8_t *msg, size_t len, uint32_t out[4]);

/* Run internal RFC 1320 + known-vector self-tests; returns 0 on success. */
int md4_self_test(void);

/* Hex utilities. */
int parse_hex_words_le(const char *hex, size_t n_words, uint32_t *out);
void format_words_le_hex(const uint32_t *words, size_t n_words, char *hex_out);

/* Hit callback type used by step solvers. */
typedef void (*md4_hit_cb)(uint32_t q27, void *user);

/* N32: Q12..14,Q16..18,Q20..22,Q24..26 = Q28 = target A */
typedef struct {
    uint32_t iv[4];
    uint32_t target[4];
    uint32_t v;
    uint32_t w_fixed[11];
    uint32_t q_fixed[11];
    uint32_t c_w11;
    uint32_t maj_dv;
    uint32_t xor_dv;
    uint32_t c_w15;
    uint32_t c_q11;
    uint32_t c_w12;
    uint32_t c_w13;
    uint32_t c_w14;
    uint32_t notv_q10;
} n32_pre_t;

void n32_init(n32_pre_t *pre, const uint32_t target[4], const uint32_t iv[4]);
uint64_t n32_scan_range(const n32_pre_t *pre, uint64_t start, uint64_t count,
                        uint32_t offset, md4_hit_cb on_hit, void *user);
void n32_reconstruct(const n32_pre_t *pre, uint32_t q27, uint32_t w[16]);

/* N33: Q12..14,Q16..18,Q20..22,Q24..26 = Q29 = target D */
typedef struct {
    uint32_t iv[4];
    uint32_t target[4];
    uint32_t v;
    uint32_t q28;
    uint32_t w_fixed[11]; /* indices 0..6, 8..10 valid */
    uint32_t q_fixed[7];  /* Q0..Q6 */
    uint32_t c_w7;
    uint32_t maj_28_v_and;
    uint32_t maj_28_v_xor;
    uint32_t c_w11;
    uint32_t c_w15;
    uint32_t c_q7;
    uint32_t c_q8;
    uint32_t c_q9;
    uint32_t c_q10;
    uint32_t c_w12;
    uint32_t c_w13;
    uint32_t c_w14;
} n33_pre_t;

void n33_init(n33_pre_t *pre, const uint32_t target[4], const uint32_t iv[4]);
uint64_t n33_scan_range(const n33_pre_t *pre, uint64_t start, uint64_t count,
                        uint32_t offset, md4_hit_cb on_hit, void *user);
void n33_reconstruct(const n33_pre_t *pre, uint32_t q27, uint32_t w[16]);

/* N35: Q12..14,Q16..18,Q20..22,Q24..25 = 0, Q26 = anchor */
typedef struct {
    uint32_t iv[4];
    uint32_t target[4];
    uint32_t anchor;
    uint32_t q30;
    uint32_t q29;
    uint32_t q28;
    uint32_t w_mk2;
    uint32_t w10;
    uint32_t q0;
    uint32_t q1;
    uint32_t q2;
    uint32_t c_w3;
    uint32_t c_w7;
    uint32_t maj_28_a_and;
    uint32_t maj_28_a_xor;
    uint32_t c_w11;
    uint32_t maj_29_28_and;
    uint32_t maj_29_28_xor;
    uint32_t c_w15;
    uint32_t c_q3;
} n35_pre_t;

void n35_init(n35_pre_t *pre, const uint32_t target[4], const uint32_t iv[4],
              uint32_t anchor);
uint64_t n35_scan_range(const n35_pre_t *pre, uint64_t start, uint64_t count,
                        uint32_t offset, md4_hit_cb on_hit, void *user);
void n35_reconstruct(const n35_pre_t *pre, uint32_t q27, uint32_t w[16]);

/* N36..N39: M+4 = anchor periodic Round-2 group + deterministic borrow carry-DP over (Q15, Q13) */
int n36_39_self_test(void);
int n36_39_run(unsigned steps, int rolling, const uint32_t target[4],
               const uint32_t iv[4], uint32_t anchor0, int anchor_explicit,
               unsigned max_anchors, uint64_t seed, uint64_t start, uint64_t end,
               unsigned threads, int find_all, int json_out);

#endif /* MD4_COMMON_H */
