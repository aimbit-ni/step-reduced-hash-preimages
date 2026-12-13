#include "n32_2blk_common.h"

#define M1_CHUNK_SHIFT 22
#define M1_CHUNK_SIZE  (1u << M1_CHUNK_SHIFT)
#define M1_CHUNKS_PER_M14 (1u << (32 - M1_CHUNK_SHIFT))

static inline v128_t v_gg(v128_t x, v128_t y, v128_t z) {
    return v_bsl(z, x, y);
}

#define M1_STEP_CONST(q_out, q1, q2, q3, kv, sh) \
    do { \
        v128_t f_ = v_gg((q1), (q2), (q3)); \
        (q_out) = v_add((q1), V_ROTL(v_add((kv), f_), (sh))); \
    } while (0)

#define M1_STEP_Q4(q_out, q1, q2, q3, q4, kv, sh) \
    do { \
        v128_t f_ = v_gg((q1), (q2), (q3)); \
        (q_out) = v_add((q1), V_ROTL(v_add(v_add((q4), (kv)), f_), (sh))); \
    } while (0)

static void m1_init_base(uint64_t seed, uint32_t m[16]) {
    if (seed == 0) {
        memset(m, 0, 16 * sizeof(uint32_t));
    } else {
        uint64_t z = seed ^ 0x4D315F424C4B31ull;
        for (int i = 0; i < 14; i++) {
            z = mix64(z);
            m[i] = (uint32_t)z;
        }
        m[14] = 0;
        m[15] = 0;
    }
}

typedef struct {
    int tid;
    uint32_t base_m[16];
    uint32_t target[4];
    uint32_t want_pre29;
    uint64_t *next_chunk;
    uint64_t max_chunks; /* 0 = unlimited until hit */
    volatile int *stop;
    pthread_mutex_t *win_mtx;
    int *found;
    uint32_t *win_m1;
    uint32_t *win_cv1;
    uint64_t *evals_per_thread;
} m1_arg_t;

static void *m1_worker(void *arg) {
    m1_arg_t *A = (m1_arg_t *)arg;
    uint32_t m[16];
    memcpy(m, A->base_m, sizeof m);

    uint32_t Qbase[20];
    uint32_t last_m14 = 0xFFFFFFFFu;
    int have_base = 0;

    const v128_t step4 = v_set1(4u);
    const v128_t step8 = v_set1(8u);
    const v128_t wantv = v_set1(A->want_pre29);
    const v128_t k22c  = v_set1(KT[22]);

    uint64_t local_evals = 0;

    for (;;) {
        if (*A->stop) break;
        uint64_t cid = __atomic_fetch_add(A->next_chunk, 1, __ATOMIC_RELAXED);
        if (A->max_chunks && cid >= A->max_chunks) break;

        uint32_t m14 = (uint32_t)(cid >> (32 - M1_CHUNK_SHIFT));
        uint32_t m15_base = (uint32_t)((cid & (M1_CHUNKS_PER_M14 - 1u)) << M1_CHUNK_SHIFT);

        if (!have_base || m14 != last_m14) {
            m[14] = m14;
            md5_q_cv(m, 15, IV_MD5, Qbase);
            last_m14 = m14;
            have_base = 1;
        }

        const uint32_t q11s = Qbase[IDX(11)], q12s = Qbase[IDX(12)],
                       q13s = Qbase[IDX(13)], q14s = Qbase[IDX(14)];
        const uint32_t c15s = q11s + FF(q14s, q13s, q12s) + KT[15];

        const v128_t c15v = v_set1(c15s);
        const v128_t q13v = v_set1(q13s);
        const v128_t q14v = v_set1(q14s);

        const v128_t k16v = v_set1(q12s + KT[16] + m[1]);
        const v128_t k17v = v_set1(q13s + KT[17] + m[6]);
        const v128_t k18v = v_set1(q14s + KT[18] + m[11]);
        const v128_t k19v = v_set1(KT[19] + m[0]);
        const v128_t k20v = v_set1(KT[20] + m[5]);
        const v128_t k21v = v_set1(KT[21] + m[10]);
        const v128_t k23v = v_set1(KT[23] + m[4]);
        const v128_t k24v = v_set1(KT[24] + m[9]);
        const v128_t k25v = v_set1(KT[25] + m14);
        const v128_t k26v = v_set1(KT[26] + m[3]);
        const v128_t k27v = v_set1(KT[27] + m[8]);
        const v128_t k28v = v_set1(KT[28] + m[13]);
        const v128_t k29v = v_set1(KT[29] + m[2]);

        v128_t m15_0 = v_set4(m15_base + 3u, m15_base + 2u, m15_base + 1u, m15_base);
        v128_t m15_1 = v_add(m15_0, step4);

        for (uint32_t off = 0; off < M1_CHUNK_SIZE; off += 8) {
            v128_t q15_0 = v_add(q14v, V_ROTL(v_add(c15v, m15_0), 22));
            v128_t q15_1 = v_add(q14v, V_ROTL(v_add(c15v, m15_1), 22));

            v128_t q16_0 = v_add(q15_0, V_ROTL(v_add(k16v, v_gg(q15_0, q14v, q13v)), 5));
            v128_t q16_1 = v_add(q15_1, V_ROTL(v_add(k16v, v_gg(q15_1, q14v, q13v)), 5));

            v128_t q17_0 = v_add(q16_0, V_ROTL(v_add(k17v, v_gg(q16_0, q15_0, q14v)), 9));
            v128_t q17_1 = v_add(q16_1, V_ROTL(v_add(k17v, v_gg(q16_1, q15_1, q14v)), 9));

            v128_t q18_0 = v_add(q17_0, V_ROTL(v_add(k18v, v_gg(q17_0, q16_0, q15_0)), 14));
            v128_t q18_1 = v_add(q17_1, V_ROTL(v_add(k18v, v_gg(q17_1, q16_1, q15_1)), 14));

            v128_t q19_0, q19_1, q20_0, q20_1, q21_0, q21_1, q22_0, q22_1;
            v128_t q23_0, q23_1, q24_0, q24_1, q25_0, q25_1, q26_0, q26_1;
            v128_t q27_0, q27_1, q28_0, q28_1;

            M1_STEP_Q4(q19_0, q18_0, q17_0, q16_0, q15_0, k19v, 20);
            M1_STEP_Q4(q19_1, q18_1, q17_1, q16_1, q15_1, k19v, 20);

            M1_STEP_Q4(q20_0, q19_0, q18_0, q17_0, q16_0, k20v, 5);
            M1_STEP_Q4(q20_1, q19_1, q18_1, q17_1, q16_1, k20v, 5);

            M1_STEP_Q4(q21_0, q20_0, q19_0, q18_0, q17_0, k21v, 9);
            M1_STEP_Q4(q21_1, q20_1, q19_1, q18_1, q17_1, k21v, 9);

            M1_STEP_Q4(q22_0, q21_0, q20_0, q19_0, q18_0, v_add(k22c, m15_0), 14);
            M1_STEP_Q4(q22_1, q21_1, q20_1, q19_1, q18_1, v_add(k22c, m15_1), 14);

            M1_STEP_Q4(q23_0, q22_0, q21_0, q20_0, q19_0, k23v, 20);
            M1_STEP_Q4(q23_1, q22_1, q21_1, q20_1, q19_1, k23v, 20);

            M1_STEP_Q4(q24_0, q23_0, q22_0, q21_0, q20_0, k24v, 5);
            M1_STEP_Q4(q24_1, q23_1, q22_1, q21_1, q20_1, k24v, 5);

            M1_STEP_Q4(q25_0, q24_0, q23_0, q22_0, q21_0, k25v, 9);
            M1_STEP_Q4(q25_1, q24_1, q23_1, q22_1, q21_1, k25v, 9);

            M1_STEP_Q4(q26_0, q25_0, q24_0, q23_0, q22_0, k26v, 14);
            M1_STEP_Q4(q26_1, q25_1, q24_1, q23_1, q22_1, k26v, 14);

            M1_STEP_Q4(q27_0, q26_0, q25_0, q24_0, q23_0, k27v, 20);
            M1_STEP_Q4(q27_1, q26_1, q25_1, q24_1, q23_1, k27v, 20);

            M1_STEP_Q4(q28_0, q27_0, q26_0, q25_0, q24_0, k28v, 5);
            M1_STEP_Q4(q28_1, q27_1, q26_1, q25_1, q24_1, k28v, 5);

            v128_t pre29_0 = v_add(v_add(q25_0, k29v), v_gg(q28_0, q27_0, q26_0));
            v128_t pre29_1 = v_add(v_add(q25_1, k29v), v_gg(q28_1, q27_1, q26_1));

            v128_t eq0 = v_cmpeq(pre29_0, wantv);
            v128_t eq1 = v_cmpeq(pre29_1, wantv);
            if (__builtin_expect(v_any(v_or(eq0, eq1)), 0)) {
                if (A->win_mtx) {
                    int m0 = v_mask(eq0);
                    int m1 = v_mask(eq1);
                    for (int l = 0; l < 8; l++) {
                        int hit = (l < 4) ? ((m0 >> l) & 1) : ((m1 >> (l - 4)) & 1);
                        if (!hit) continue;
                        uint32_t cand_m[16];
                        memcpy(cand_m, m, sizeof cand_m);
                        cand_m[15] = m15_base + off + (uint32_t)l;
                        uint32_t cv1[4];
                        md5_compress_n(cand_m, 32, IV_MD5, cv1);
                        uint32_t t28 = A->target[0] - cv1[0];
                        uint32_t t29 = A->target[3] - cv1[3];
                        if (t28 == t29) {
                            pthread_mutex_lock(A->win_mtx);
                            if (!*A->found) {
                                *A->found = 1;
                                memcpy(A->win_m1, cand_m, 16 * sizeof(uint32_t));
                                memcpy(A->win_cv1, cv1, 4 * sizeof(uint32_t));
                                __atomic_store_n(A->stop, 1, __ATOMIC_RELEASE);
                            }
                            pthread_mutex_unlock(A->win_mtx);
                            local_evals += off + (uint32_t)l + 1u;
                            goto done;
                        }
                    }
                }
            }

            m15_0 = v_add(m15_0, step8);
            m15_1 = v_add(m15_1, step8);
        }
        local_evals += M1_CHUNK_SIZE;
    }

done:
    A->evals_per_thread[A->tid] = local_evals;
    return NULL;
}

int n32_2blk_m1_find(const uint32_t target[4], uint64_t seed, int nth,
                     uint32_t out_m1[16], uint32_t out_cv1[4],
                     uint64_t *out_evals, double *out_sec) {
    if (nth < 1) nth = 1;
    if (nth > 3) nth = 3;

    uint32_t base_m[16];
    m1_init_base(seed, base_m);

    uint32_t diff = target[3] - target[0] + IV_MD5[0] - IV_MD5[3];
    uint32_t want_pre29 = rr(diff, 9);

    uint64_t next_chunk = 0;
    volatile int stop = 0;
    int found = 0;
    pthread_mutex_t win_mtx = PTHREAD_MUTEX_INITIALIZER;
    uint64_t evals[3] = {0, 0, 0};
    m1_arg_t args[3];
    pthread_t th[3];

    double t0 = now_sec();
    for (int i = 0; i < nth; i++) {
        args[i].tid = i;
        memcpy(args[i].base_m, base_m, sizeof base_m);
        memcpy(args[i].target, target, 4 * sizeof(uint32_t));
        args[i].want_pre29 = want_pre29;
        args[i].next_chunk = &next_chunk;
        args[i].max_chunks = 0;
        args[i].stop = &stop;
        args[i].win_mtx = &win_mtx;
        args[i].found = &found;
        args[i].win_m1 = out_m1;
        args[i].win_cv1 = out_cv1;
        args[i].evals_per_thread = evals;
        pthread_create(&th[i], NULL, m1_worker, &args[i]);
    }
    for (int i = 0; i < nth; i++) pthread_join(th[i], NULL);
    double dt = now_sec() - t0;

    uint64_t tot = 0;
    for (int i = 0; i < nth; i++) tot += evals[i];
    if (out_evals) *out_evals = tot;
    if (out_sec) *out_sec = dt;
    return found ? 0 : 1;
}

int n32_2blk_m1_bench(uint64_t total_evals, int nth) {
    if (nth < 1) nth = 1;
    if (nth > 3) nth = 3;

    uint32_t zero_m[16] = {0};
    uint32_t zcv[4];
    md5_compress_n(zero_m, 32, IV_MD5, zcv);
    printf("# M1 lane0_cv1=");
    print_hex_words(zcv, 4);
    printf(" (verify zeros 32-step)\n");

    uint64_t max_chunks = (total_evals + M1_CHUNK_SIZE - 1u) >> M1_CHUNK_SHIFT;
    if (max_chunks == 0) max_chunks = 1;

    uint32_t dummy_target[4] = {0, 0, 0, 0};
    uint64_t next_chunk = 0;
    volatile int stop = 0;
    int found = 0;
    uint32_t win_m1[16], win_cv1[4];
    uint64_t evals[3] = {0, 0, 0};
    m1_arg_t args[3];
    pthread_t th[3];

    double t0 = now_sec();
    for (int i = 0; i < nth; i++) {
        args[i].tid = i;
        memset(args[i].base_m, 0, sizeof args[i].base_m);
        memcpy(args[i].target, dummy_target, sizeof dummy_target);
        args[i].want_pre29 = 0x12345678u; /* never matched in bench mode (win_mtx=NULL) */
        args[i].next_chunk = &next_chunk;
        args[i].max_chunks = max_chunks;
        args[i].stop = &stop;
        args[i].win_mtx = NULL;
        args[i].found = &found;
        args[i].win_m1 = win_m1;
        args[i].win_cv1 = win_cv1;
        args[i].evals_per_thread = evals;
        pthread_create(&th[i], NULL, m1_worker, &args[i]);
    }
    for (int i = 0; i < nth; i++) pthread_join(th[i], NULL);
    double dt = now_sec() - t0;

    uint64_t tot = 0;
    for (int i = 0; i < nth; i++) tot += evals[i];
    double rate = dt > 0 ? (double)tot / dt / 1e6 : 0.0;
    printf("m1bench (%dT, %s): %llu evals in %.4fs = %.2f M evals/s (2^32 mean %.2fs)\n",
           nth, USE_NEON ? "ARM64 NEON" : "x86_64 SSE4.1",
           (unsigned long long)tot, dt, rate, rate > 0 ? 4294.967296 / rate : 0.0);
    return 0;
}

int n32_2blk_m1_selftest(void) {
    /* Plant a known M1 block, compute CV1, manufacture a target where T28==T29, and verify finder hits! */
    uint32_t m_plant[16];
    memset(m_plant, 0, sizeof m_plant);
    m_plant[14] = 0;
    m_plant[15] = 0x00012345u;
    uint32_t cv1_plant[4];
    md5_compress_n(m_plant, 32, IV_MD5, cv1_plant);

    /* Choose T28=T29=0x11223344, T30=0x55667788, T31=0x99aabbcc -> target */
    uint32_t target[4] = {
        cv1_plant[0] + 0x11223344u,
        cv1_plant[1] + 0x99aabbccu,
        cv1_plant[2] + 0x55667788u,
        cv1_plant[3] + 0x11223344u
    };

    uint32_t found_m[16], found_cv[4];
    uint64_t evals = 0;
    double dt = 0;
    if (n32_2blk_m1_find(target, 0, 3, found_m, found_cv, &evals, &dt) != 0) {
        fprintf(stderr, "m1_selftest: failed to find planted M1\n");
        return 1;
    }
    uint32_t check_cv[4];
    md5_compress_n(found_m, 32, IV_MD5, check_cv);
    if (memcmp(check_cv, found_cv, sizeof check_cv) != 0) return 1;
    if ((target[0] - found_cv[0]) != (target[3] - found_cv[3])) return 1;
    printf("m1_selftest OK: found M1 (m14=%u m15=0x%08x) in %.4fs (%llu evals)\n",
           found_m[14], found_m[15], dt, (unsigned long long)evals);
    return 0;
}
