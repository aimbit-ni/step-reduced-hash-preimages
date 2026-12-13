// n33t_chain.h — AUTOMATISCH von emit_c aus dem DAG erzeugt (N33-T, Ziel 6db9ae8d 5e0472b5 f724f386 9448ced4); nicht von Hand aendern.
static inline uint32_t rl32(uint32_t x, int s);
static inline uint32_t f_Q15(const uint32_t *Q) {
    uint32_t n57 = Q[21] | Q[22];
    uint32_t n150 = 0x724bc97cu + 0xffffffffu * n57;
    return n150;
}
static inline uint32_t f_Q1(const uint32_t *Q) {
    uint32_t n5 = (Q[4] & 0xefcdab89u) | (~Q[4] & 0x98badcfeu);
    uint32_t n152 = 0x02dbe66bu + 0x00000001u * n5 + 0xffffffffu * Q[19];
    uint32_t n153 = rl32(n152, 12);
    uint32_t n154 = 0x00000000u + 0x00000001u * Q[4] + 0x00000001u * n153;
    return n154;
}
static inline uint32_t f_Q2(const uint32_t *Q) {
    uint32_t n121 = (Q[5] & Q[4]) | (~Q[5] & 0xefcdab89u);
    uint32_t n156 = 0x5231fb55u + 0x00000001u * n121;
    uint32_t n157 = rl32(n156, 17);
    uint32_t n158 = 0x00000000u + 0x00000001u * Q[5] + 0x00000001u * n157;
    return n158;
}
static inline uint32_t f_Q3(const uint32_t *Q) {
    uint32_t n100 = (Q[6] & Q[5]) | (~Q[6] & Q[4]);
    uint32_t n160 = 0xbcb66cf2u + 0x00000001u * n100;
    uint32_t n161 = rl32(n160, 22);
    uint32_t n162 = 0x00000000u + 0x00000001u * Q[6] + 0x00000001u * n161;
    return n162;
}
static inline uint32_t f_Q4(const uint32_t *Q) {
    uint32_t n77 = (Q[7] & Q[6]) | (~Q[7] & Q[5]);
    uint32_t n164 = 0x0da813e9u + 0x00000001u * Q[4] + 0x00000001u * n77;
    uint32_t n165 = rl32(n164, 7);
    uint32_t n166 = 0x00000000u + 0x00000001u * Q[7] + 0x00000001u * n165;
    return n166;
}
static inline uint32_t f_Q5(const uint32_t *Q) {
    uint32_t n53 = (Q[8] & Q[7]) | (~Q[8] & Q[6]);
    uint32_t n57 = Q[21] | Q[22];
    uint32_t n168 = 0x7158b5cdu + 0x00000001u * Q[5] + 0xffffffffu * Q[19] + 0x00000001u * n53 + 0xffffffffu * n57;
    uint32_t n169 = rl32(n168, 12);
    uint32_t n170 = 0x00000000u + 0x00000001u * Q[8] + 0x00000001u * n169;
    return n170;
}
static inline uint32_t f_Q6(const uint32_t *Q) {
    uint32_t n20 = (Q[9] & Q[8]) | (~Q[9] & Q[7]);
    uint32_t n25 = 0x00000000u + 0xffffffffu * Q[19] + 0x00000001u * Q[21];
    uint32_t n26 = rl32(n25, 23);
    uint32_t n172 = 0xe7ef92d4u + 0xffffffffu * Q[19] + 0x00000001u * Q[6] + 0x00000001u * n20 + 0x00000001u * n26;
    uint32_t n173 = rl32(n172, 17);
    uint32_t n174 = 0x00000000u + 0x00000001u * Q[9] + 0x00000001u * n173;
    return n174;
}
static inline uint32_t f_Q7(const uint32_t *Q) {
    uint32_t n127 = (Q[10] & Q[9]) | (~Q[10] & Q[8]);
    uint32_t n176 = 0x38c1a4c7u + 0x00000001u * Q[7] + 0x00000001u * n127;
    uint32_t n177 = rl32(n176, 22);
    uint32_t n178 = 0x00000000u + 0x00000001u * Q[10] + 0x00000001u * n177;
    return n178;
}
static inline uint32_t f_Q21(const uint32_t *Q) {
    uint32_t n60 = (Q[13] & Q[12]) | (~Q[13] & Q[11]);
    uint32_t n61 = 0x00000000u + 0x00000001u * Q[14] + 0xffffffffu * Q[13];
    uint32_t n62 = rl32(n61, 15);
    uint32_t n179 = 0x0244b8a1u + 0xffffffffu * Q[10] + 0x00000001u * Q[21] + 0xffffffffu * n60 + 0x00000001u * n62;
    uint32_t n180 = rl32(n179, 9);
    uint32_t n181 = 0xffffffffu + 0x00000001u * n180;
    return n181;
}
static inline uint32_t f_Q14(const uint32_t *Q) {
    uint32_t n96 = rl32(Q[28], 23);
    uint32_t n183 = 0xe3423bb6u + 0x00000001u * Q[14] + 0xffffffffu * Q[25] + 0xffffffffu * Q[28] + 0xffffffffu * n96;
    uint32_t n184 = rl32(n183, 17);
    uint32_t n185 = 0xffffffffu + 0x00000001u * n184;
    return n185;
}
static inline uint32_t f_C22(const uint32_t *Q) {
    uint32_t n69 = 0x00000000u + 0x00000001u * Q[19] + 0xffffffffu * Q[18];
    uint32_t n70 = rl32(n69, 10);
    uint32_t n73 = rl32(Q[25], 18);
    uint32_t n76 = 0x7112219eu + 0xffffffffu * Q[22] + 0xffffffffu * Q[25] + 0xffffffffu * n70 + 0xffffffffu * n73;
    return n76;
}
static inline uint32_t f_C18(const uint32_t *Q) {
    uint32_t n33 = (Q[14] & Q[13]) | (~Q[14] & Q[12]);
    uint32_t n34 = 0x00000000u + 0xffffffffu * Q[14];
    uint32_t n35 = rl32(n34, 10);
    uint32_t n38 = Q[19] & Q[21];
    uint32_t n39 = 0x00000000u + 0xffffffffu * Q[21] + 0x00000001u * Q[22];
    uint32_t n40 = rl32(n39, 18);
    uint32_t n42 = 0x62fe7d6du + 0xffffffffu * Q[18] + 0x00000001u * Q[11] + 0x00000001u * n33 + 0xffffffffu * n35 + 0xffffffffu * n38 + 0x00000001u * n40;
    return n42;
}
static inline uint32_t f_C19(const uint32_t *Q) {
    uint32_t n44 = 0x10325477u + 0x00000001u * Q[4];
    uint32_t n45 = rl32(n44, 25);
    uint32_t n47 = (Q[19] & Q[22]) | (~Q[19] & Q[21]);
    uint32_t n49 = rl32(Q[22], 12);
    uint32_t n52 = 0xedb3dcccu + 0xffffffffu * Q[19] + 0xffffffffu * n45 + 0xffffffffu * n47 + 0xffffffffu * n49;
    return n52;
}
