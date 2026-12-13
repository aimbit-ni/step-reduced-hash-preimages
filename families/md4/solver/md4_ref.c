#include "md4_common.h"

#include <stdio.h>
#include <string.h>

static const uint8_t MD4_WORD_IDX[48] = {
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15,
    0, 4, 8, 12, 1, 5, 9, 13, 2, 6, 10, 14, 3, 7, 11, 15,
    0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15
};

static const uint8_t MD4_SHIFTS[48] = {
    3, 7, 11, 19, 3, 7, 11, 19, 3, 7, 11, 19, 3, 7, 11, 19,
    3, 5, 9, 13, 3, 5, 9, 13, 3, 5, 9, 13, 3, 5, 9, 13,
    3, 9, 11, 15, 3, 9, 11, 15, 3, 9, 11, 15, 3, 9, 11, 15
};

void md4_compress_physical(const uint32_t w[16], unsigned steps,
                           const uint32_t iv[4], uint32_t out[4]) {
    uint32_t a = iv[0];
    uint32_t b = iv[1];
    uint32_t c = iv[2];
    uint32_t d = iv[3];

    for (unsigned i = 0; i < steps; i++) {
        unsigned rnd = i >> 4;
        uint32_t wi = w[MD4_WORD_IDX[i]];
        unsigned s = MD4_SHIFTS[i];
        uint32_t k = (rnd == 0) ? MD4_K1 : ((rnd == 1) ? MD4_K2 : MD4_K3);

        uint32_t x, y, z, acc;
        unsigned pos = i & 3u;
        if (pos == 0) {
            x = b; y = c; z = d; acc = a;
        } else if (pos == 1) {
            x = a; y = b; z = c; acc = d;
        } else if (pos == 2) {
            x = d; y = a; z = b; acc = c;
        } else {
            x = c; y = d; z = a; acc = b;
        }

        uint32_t f;
        if (rnd == 0) {
            f = md4_if(x, y, z);
        } else if (rnd == 1) {
            f = md4_maj(x, y, z);
        } else {
            f = x ^ y ^ z;
        }

        uint32_t t = rotl32(acc + f + wi + k, s);
        if (pos == 0) {
            a = t;
        } else if (pos == 1) {
            d = t;
        } else if (pos == 2) {
            c = t;
        } else {
            b = t;
        }
    }

    out[0] = a;
    out[1] = b;
    out[2] = c;
    out[3] = d;
}

void md4_compress_rolling(const uint32_t w[16], unsigned steps,
                          const uint32_t iv[4], uint32_t out[4]) {
    uint32_t a = iv[0];
    uint32_t b = iv[1];
    uint32_t c = iv[2];
    uint32_t d = iv[3];

    for (unsigned i = 0; i < steps; i++) {
        unsigned rnd = i >> 4;
        uint32_t wi = w[MD4_WORD_IDX[i]];
        unsigned s = MD4_SHIFTS[i];
        uint32_t k = (rnd == 0) ? MD4_K1 : ((rnd == 1) ? MD4_K2 : MD4_K3);
        uint32_t f = (rnd == 0) ? md4_if(b, c, d) : ((rnd == 1) ? md4_maj(b, c, d) : (b ^ c ^ d));
        uint32_t nb = rotl32(a + f + wi + k, s);
        a = d;
        d = c;
        c = b;
        b = nb;
    }

    out[0] = a + iv[0];
    out[1] = b + iv[1];
    out[2] = c + iv[2];
    out[3] = d + iv[3];
}

void md4_padded_hash(const uint8_t *msg, size_t len, uint32_t out[4]) {
    uint8_t buf[128];
    uint32_t cv[4] = {MD4_IV_A, MD4_IV_B, MD4_IV_C, MD4_IV_D};

    /* Process full 64-byte blocks first. */
    size_t off = 0;
    while (off + 64u <= len) {
        uint32_t w[16];
        for (size_t i = 0; i < 16u; i++) {
            const uint8_t *p = msg + off + 4u * i;
            w[i] = (uint32_t)p[0] | ((uint32_t)p[1] << 8) |
                   ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
        }
        uint32_t tmp[4];
        md4_compress_physical(w, 48u, cv, tmp);
        for (size_t i = 0; i < 4u; i++) {
            cv[i] += tmp[i];
        }
        off += 64u;
    }

    size_t rem = len - off;
    memset(buf, 0, sizeof(buf));
    if (rem > 0) {
        memcpy(buf, msg + off, rem);
    }
    buf[rem] = 0x80u;
    size_t pad_blocks = (rem + 1u + 8u <= 64u) ? 1u : 2u;
    uint64_t bit_len = (uint64_t)len * 8ull;
    size_t len_off = pad_blocks * 64u - 8u;
    for (size_t i = 0; i < 8u; i++) {
        buf[len_off + i] = (uint8_t)((bit_len >> (8u * i)) & 0xffu);
    }

    for (size_t blk = 0; blk < pad_blocks; blk++) {
        uint32_t w[16];
        for (size_t i = 0; i < 16u; i++) {
            const uint8_t *p = buf + blk * 64u + 4u * i;
            w[i] = (uint32_t)p[0] | ((uint32_t)p[1] << 8) |
                   ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
        }
        uint32_t tmp[4];
        md4_compress_physical(w, 48u, cv, tmp);
        for (size_t i = 0; i < 4u; i++) {
            cv[i] += tmp[i];
        }
    }

    memcpy(out, cv, sizeof(cv));
}

static int hex_nibble(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}

int parse_hex_words_le(const char *hex, size_t n_words, uint32_t *out) {
    size_t expected_len = n_words * 8u;
    if (strlen(hex) != expected_len) {
        return -1;
    }
    for (size_t i = 0; i < n_words; i++) {
        uint32_t word = 0;
        for (size_t b = 0; b < 4u; b++) {
            int hi = hex_nibble(hex[i * 8u + b * 2u]);
            int lo = hex_nibble(hex[i * 8u + b * 2u + 1u]);
            if (hi < 0 || lo < 0) {
                return -1;
            }
            uint32_t byte_val = (uint32_t)((hi << 4) | lo);
            word |= (byte_val << (8u * b));
        }
        out[i] = word;
    }
    return 0;
}

void format_words_le_hex(const uint32_t *words, size_t n_words, char *hex_out) {
    static const char HEX[] = "0123456789abcdef";
    for (size_t i = 0; i < n_words; i++) {
        uint32_t w = words[i];
        for (size_t b = 0; b < 4u; b++) {
            uint8_t byte_val = (uint8_t)((w >> (8u * b)) & 0xffu);
            hex_out[i * 8u + b * 2u] = HEX[(byte_val >> 4) & 0xfu];
            hex_out[i * 8u + b * 2u + 1u] = HEX[byte_val & 0xfu];
        }
    }
    hex_out[n_words * 8u] = '\0';
}

int md4_self_test(void) {
    struct rfc_vec {
        const char *msg;
        const char *hex;
    };
    static const struct rfc_vec vecs[7] = {
        {"", "31d6cfe0d16ae931b73c59d7e0c089c0"},
        {"a", "bde52cb31de33e46245e05fbdbd6fb24"},
        {"abc", "a448017aaf21d8525fc10ae87aa6729d"},
        {"message digest", "d9130a8164549fe818874806e1c7014b"},
        {"abcdefghijklmnopqrstuvwxyz", "d79e1c308aa5bbcdeea8ed63df412da9"},
        {"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789",
         "043f8582f241db351ce627e153e7f0e4"},
        {"12345678901234567890123456789012345678901234567890123456789012345678901234567890",
         "e33b4ddc9c38f2199c3e7b164fcc0536"}
    };

    for (size_t i = 0; i < 7u; i++) {
        uint32_t got[4];
        char got_hex[33];
        md4_padded_hash((const uint8_t *)vecs[i].msg, strlen(vecs[i].msg), got);
        format_words_le_hex(got, 4u, got_hex);
        if (strcmp(got_hex, vecs[i].hex) != 0) {
            fprintf(stderr, "RFC 1320 vector %zu failed: got %s expected %s\n",
                    i, got_hex, vecs[i].hex);
            return -1;
        }
    }

    const uint32_t iv[4] = {MD4_IV_A, MD4_IV_B, MD4_IV_C, MD4_IV_D};

    /* Verify N32, N33, N35 published targets via direct reconstruction + compression. */
    {
        uint32_t target[4], w[16], out[4];
        n32_pre_t pre;
        if (parse_hex_words_le("3758cdda792621e95566ba7ee1d2ca9c", 4u, target) != 0) return -1;
        n32_init(&pre, target, iv);
        uint32_t hit = 0xe0d98693u;
        n32_reconstruct(&pre, hit, w);
        md4_compress_physical(w, 32u, iv, out);
        if (memcmp(out, target, sizeof(target)) != 0) {
            fprintf(stderr, "N32 self-test reconstruction failed\n");
            return -1;
        }
    }
    {
        uint32_t target[4], w[16], out[4];
        n33_pre_t pre;
        if (parse_hex_words_le("9aa0e6df37a5442955216c1136adf830", 4u, target) != 0) return -1;
        n33_init(&pre, target, iv);
        uint32_t hit = 0x5ec6338eu;
        n33_reconstruct(&pre, hit, w);
        md4_compress_physical(w, 33u, iv, out);
        if (memcmp(out, target, sizeof(target)) != 0) {
            fprintf(stderr, "N33 self-test reconstruction failed\n");
            return -1;
        }
    }
    {
        uint32_t target[4], w[16], out[4];
        n35_pre_t pre;
        if (parse_hex_words_le("3654c3f2f541d348b892b58fafbd8b52", 4u, target) != 0) return -1;
        n35_init(&pre, target, iv, MD4_DEFAULT_N35_ANCHOR);
        uint32_t hit = 0x07877b3du;
        n35_reconstruct(&pre, hit, w);
        md4_compress_physical(w, 35u, iv, out);
        if (memcmp(out, target, sizeof(target)) != 0) {
            fprintf(stderr, "N35 self-test reconstruction failed\n");
            return -1;
        }
    }

    if (n36_39_self_test() != 0) {
        return -1;
    }

    return 0;
}
