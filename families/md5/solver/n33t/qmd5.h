// qmd5.h — S2: MD5-Konstanten, Bindungsmodell (Z/O/TB/TF/XE/CO wie qstufe.c, dazu NC1/NC0 = fast-konstante freie
// Woerter: ~0 bzw. 0 bis auf z zufaellige Bits je Aussenbelegung, D1-Muster Q15/Q18) und Aufbau der Gleichungs-DAGs.
#ifndef QMD5_H
#define QMD5_H
#include "qdag.h"

static const uint32_t KT[64] = {
 0xd76aa478,0xe8c7b756,0x242070db,0xc1bdceee,0xf57c0faf,0x4787c62a,0xa8304613,0xfd469501,0x698098d8,0x8b44f7af,0xffff5bb1,0x895cd7be,
 0x6b901122,0xfd987193,0xa679438e,0x49b40821,0xf61e2562,0xc040b340,0x265e5a51,0xe9b6c7aa,0xd62f105d,0x02441453,0xd8a1e681,0xe7d3fbc8,
 0x21e1cde6,0xc33707d6,0xf4d50d87,0x455a14ed,0xa9e3e905,0xfcefa3f8,0x676f02d9,0x8d2a4c8a,0xfffa3942,0x8771f681,0x6d9d6122,0xfde5380c,
 0xa4beea44,0x4bdecfa9,0xf6bb4b60,0xbebfbc70,0x289b7ec6,0xeaa127fa,0xd4ef3085,0x04881d05,0xd9d4d039,0xe6db99e5,0x1fa27cf8,0xc4ac5665,
 0xf4292244,0x432aff97,0xab9423a7,0xfc93a039,0x655b59c3,0x8f0ccc92,0xffeff47d,0x85845dd1,0x6fa87e4f,0xfe2ce6e0,0xa3014314,0x4e0811a1,
 0xf7537e82,0xbd3af235,0x2ad7d2bb,0xeb86d391};
static const int SH[64] = {7,12,17,22,7,12,17,22,7,12,17,22,7,12,17,22, 5,9,14,20,5,9,14,20,5,9,14,20,5,9,14,20,
 4,11,16,23,4,11,16,23,4,11,16,23,4,11,16,23, 6,10,15,21,6,10,15,21,6,10,15,21,6,10,15,21};
static int gfun(int t) { return t < 16 ? t : (t < 32 ? (5 * t + 1) % 16 : (t < 48 ? (3 * t + 5) % 16 : (7 * t) % 16)); }
/* Partnerform (EQ2, Standard ab N33): fuer t >= 32 wird W_{g(t)} nicht aus dem Runde-1-Fenster, sondern aus dem Runde-2-Fenster
   t2 mit g(t2) = g(t) genommen: C_t' = Fenster(t) - Fenster(t2) (aequivalentes System zusammen mit C_{t2}; E286-Muster Q28 = c32 - W5). */
static int EQ2 = 1;
static int partner(int t) { if (t < 32 || !EQ2) return gfun(t); for (int t2 = 16; t2 < 32; t2++) if ((5 * t2 + 1) % 16 == gfun(t)) return t2; return gfun(t); }

enum { V = 0, Z = 1, O = 2, TB = 3, TF = 4, XE = 5, CO = 6, NC1 = 7, NC0 = 8 };
static const char *TN[] = {"V", "Z", "O", "TB", "TF", "XE", "CO", "NC1", "NC0"};
#define NTYP 9
#define IDX(r) ((r) + 4)
static int NS = 32;
static int typ[80];
static uint32_t cval[80];
static int xal[80];
static const uint32_t IVW[4] = {0x67452301, 0x10325476, 0x98BADCFE, 0xEFCDAB89};  /* Q-4..Q-1 (A,D,C,B) */
static uint32_t TGT[4];                                                         /* Q_{NS-4}..Q_{NS-1} (A,D,C,B) */
static int IS_VARTYPE(int t) { return t == V || t == NC1 || t == NC0; }

static void init_types(void) {
    for (int i = 0; i < 80; i++) { typ[i] = V; cval[i] = 0; xal[i] = 0; }
    for (int k = 0; k < 4; k++) { int i = IDX(-4 + k); typ[i] = CO; cval[i] = IVW[k]; }
    for (int k = 0; k < 4; k++) { int i = IDX(NS - 4 + k); typ[i] = CO; cval[i] = TGT[k]; }
    for (int r = NS; r < 76; r++) typ[IDX(r)] = CO;
}
static int g_dcycle;
static int regnode_r(int r, int dp) {
    int i = IDX(r); int t = typ[i];
    if (dp > 80) { g_dcycle = 1; return d_const(0); }
    switch (t) {
    case V: case NC1: case NC0: return d_var(i);
    case Z: return d_const(0);
    case O: return d_const(0xFFFFFFFFu);
    case CO: return d_const(cval[i]);
    case TB: if (r - 1 < -4) return d_var(i); return regnode_r(r - 1, dp + 1);
    case TF: return regnode_r(r + 1, dp + 1);
    case XE: return regnode_r(xal[i], dp + 1);
    }
    return d_const(0);
}
static int regnode(int r) { return regnode_r(r, 0); }
/* Fenster w: ROTR(Q_w - Q_{w-1}, s_w) - Q_{w-4} - f_w(Q_{w-1},Q_{w-2},Q_{w-3}) - K_w  (= W_{g(w)}) */
static int side_dag(int w) {
    int e = regnode(w), x = regnode(w - 1), y = regnode(w - 2), z = regnode(w - 3), a = regnode(w - 4);
    int f;
    if (w < 16) f = d_mux(x, y, z);
    else if (w < 32) f = d_mux(z, x, y);
    else if (w < 48) f = d_xor(d_xor(x, y), z);
    else f = d_xor(y, d_or(x, d_not(z)));
    int r = d_rotl(d_sub(e, x), 32 - SH[w]);
    uint32_t co[3] = {1, 0xFFFFFFFFu, 0xFFFFFFFFu}; int ch[3] = {r, a, f};
    return d_linv(3, co, ch, (uint32_t)(-(int64_t)KT[w]));
}
#define NEQMAX 40
static int RES[NEQMAX];   /* Rest je Gleichung C_{16+i} */
static int NRES;
static void build_dags(void) {
    g_dcycle = 0; NRES = 0;
    for (int t = 16; t < NS; t++) RES[NRES++] = d_sub(side_dag(t), side_dag(partner(t)));
}
/* MD5-Schritte (Referenz fuer Selbsttests): Q[IDX(-4..n-1)] aus Nachricht M */
static void md5_q(const uint32_t *M, int n, uint32_t *Q) {
    for (int k = 0; k < 4; k++) Q[IDX(-4 + k)] = IVW[k];
    for (int t = 0; t < n; t++) {
        uint32_t x = Q[IDX(t - 1)], y = Q[IDX(t - 2)], z = Q[IDX(t - 3)], f;
        if (t < 16) f = (x & y) | (~x & z); else if (t < 32) f = (z & x) | (~z & y); else if (t < 48) f = x ^ y ^ z; else f = y ^ (x | ~z);
        Q[IDX(t)] = x + rl32(Q[IDX(t - 4)] + f + KT[t] + M[gfun(t)], SH[t]);
    }
}
#endif
