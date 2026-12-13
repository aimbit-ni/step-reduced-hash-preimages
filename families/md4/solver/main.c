#include "md4_common.h"

#include <errno.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define FULL_DOMAIN 0x100000000ULL
#define CHUNK_SIZE  (1ULL << 21)

static double monotonic_now_sec(void) {
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

typedef struct {
    unsigned steps;
    uint32_t target[4];
    uint32_t iv[4];
    uint32_t anchor;
    uint32_t offset;
    uint64_t start;
    uint64_t end;
    int find_all;
    int json_out;

    n32_pre_t pre32;
    n33_pre_t pre33;
    n35_pre_t pre35;

    atomic_uint_fast64_t next_pos;
    atomic_uint_fast64_t evals;
    atomic_int stop;
    pthread_mutex_t lock;
    uint64_t hits;
} search_ctx_t;

static void handle_hit(uint32_t q27, void *user) {
    search_ctx_t *ctx = (search_ctx_t *)user;
    pthread_mutex_lock(&ctx->lock);
    if (!ctx->find_all && atomic_load_explicit(&ctx->stop, memory_order_relaxed)) {
        pthread_mutex_unlock(&ctx->lock);
        return;
    }

    uint32_t w[16];
    if (ctx->steps == 32u) {
        n32_reconstruct(&ctx->pre32, q27, w);
    } else if (ctx->steps == 33u) {
        n33_reconstruct(&ctx->pre33, q27, w);
    } else {
        n35_reconstruct(&ctx->pre35, q27, w);
    }

    uint32_t out[4];
    md4_compress_physical(w, ctx->steps, ctx->iv, out);
    if (memcmp(out, ctx->target, sizeof(out)) != 0) {
        fprintf(stderr, "INTERNAL ERROR: reconstructed block failed forward MD4 check (q27=0x%08x)\n",
                q27);
        pthread_mutex_unlock(&ctx->lock);
        abort();
    }

    char block_hex[129];
    format_words_le_hex(w, 16u, block_hex);
    ctx->hits++;

    if (ctx->json_out) {
        if (ctx->steps == 35u) {
            printf("{\"type\":\"hit\",\"steps\":%u,\"q27\":\"0x%08x\","
                   "\"anchor\":\"0x%08x\",\"block_hex\":\"%s\"}\n",
                   ctx->steps, q27, ctx->anchor, block_hex);
        } else {
            printf("{\"type\":\"hit\",\"steps\":%u,\"q27\":\"0x%08x\","
                   "\"block_hex\":\"%s\"}\n",
                   ctx->steps, q27, block_hex);
        }
    } else {
        if (ctx->steps == 35u) {
            printf("HIT steps=%u q27=0x%08x anchor=0x%08x block=%s\n",
                   ctx->steps, q27, ctx->anchor, block_hex);
        } else {
            printf("HIT steps=%u q27=0x%08x block=%s\n",
                   ctx->steps, q27, block_hex);
        }
    }
    fflush(stdout);

    if (!ctx->find_all) {
        atomic_store_explicit(&ctx->stop, 1, memory_order_relaxed);
    }
    pthread_mutex_unlock(&ctx->lock);
}

static void *worker_main(void *arg) {
    search_ctx_t *ctx = (search_ctx_t *)arg;
    for (;;) {
        if (!ctx->find_all && atomic_load_explicit(&ctx->stop, memory_order_relaxed)) {
            break;
        }
        uint64_t pos = atomic_fetch_add_explicit(&ctx->next_pos, CHUNK_SIZE, memory_order_relaxed);
        if (pos >= ctx->end) {
            break;
        }
        uint64_t count = ctx->end - pos;
        if (count > CHUNK_SIZE) {
            count = CHUNK_SIZE;
        }
        uint64_t done = 0;
        if (ctx->steps == 32u) {
            done = n32_scan_range(&ctx->pre32, pos, count, ctx->offset, handle_hit, ctx);
        } else if (ctx->steps == 33u) {
            done = n33_scan_range(&ctx->pre33, pos, count, ctx->offset, handle_hit, ctx);
        } else {
            done = n35_scan_range(&ctx->pre35, pos, count, ctx->offset, handle_hit, ctx);
        }
        atomic_fetch_add_explicit(&ctx->evals, done, memory_order_relaxed);
    }
    return NULL;
}

static uint64_t run_sweep(search_ctx_t *ctx, unsigned threads) {
    if (ctx->steps == 32u) {
        n32_init(&ctx->pre32, ctx->target, ctx->iv);
    } else if (ctx->steps == 33u) {
        n33_init(&ctx->pre33, ctx->target, ctx->iv);
    } else {
        n35_init(&ctx->pre35, ctx->target, ctx->iv, ctx->anchor);
    }

    atomic_init(&ctx->next_pos, ctx->start);
    atomic_init(&ctx->evals, 0);
    atomic_init(&ctx->stop, 0);
    ctx->hits = 0;

    if (threads <= 1u) {
        worker_main(ctx);
    } else {
        pthread_t *tids = (pthread_t *)calloc(threads, sizeof(pthread_t));
        if (!tids) {
            fprintf(stderr, "out of memory allocating %u threads\n", threads);
            exit(2);
        }
        for (unsigned i = 0; i < threads; i++) {
            if (pthread_create(&tids[i], NULL, worker_main, ctx) != 0) {
                fprintf(stderr, "pthread_create failed\n");
                exit(2);
            }
        }
        for (unsigned i = 0; i < threads; i++) {
            pthread_join(tids[i], NULL);
        }
        free(tids);
    }
    return ctx->hits;
}

static int parse_u64_arg(const char *s, uint64_t *out) {
    char *endp = NULL;
    errno = 0;
    unsigned long long v = strtoull(s, &endp, 0);
    if (errno != 0 || endp == s || *endp != '\0') {
        return -1;
    }
    *out = (uint64_t)v;
    return 0;
}

static int parse_u32_hex_or_int(const char *s, uint32_t *out) {
    uint64_t v = 0;
    if (parse_u64_arg(s, &v) == 0 && v <= 0xffffffffULL) {
        *out = (uint32_t)v;
        return 0;
    }
    /* Also allow bare 8-hex-digit string without 0x prefix. */
    if (strlen(s) == 8u) {
        char buf[11];
        buf[0] = '0';
        buf[1] = 'x';
        memcpy(buf + 2, s, 9);
        if (parse_u64_arg(buf, &v) == 0 && v <= 0xffffffffULL) {
            *out = (uint32_t)v;
            return 0;
        }
    }
    return -1;
}

static void print_usage(const char *prog) {
    fprintf(stderr,
            "Usage: %s --steps <32|33|35|36|37|38|39> --target <32-hex> [options]\n"
            "Options:\n"
            "  --steps <32|33|35..39> Step count (32, 33, 35, 36, 37, 38, or 39)\n"
            "  --target <32-hex>    128-bit little-endian target digest (hex)\n"
            "  --mode <phys|roll>   N36-39 target convention: physical (default) or rolling\n"
            "  --threads <N>        Worker thread count (default: 1)\n"
            "  --seed <u64>         Sweep offset / fallback anchor seed (default: 0)\n"
            "  --anchor <hex32>     N35 Q26 / N36-39 M+4 anchor constant\n"
            "  --max-anchors <N>    Max anchors if --anchor omitted (default: 16)\n"
            "  --start <u64>        Range start in [0, 2^32] (default: 0)\n"
            "  --end <u64>          Range end in [0, 2^32] (default: 4294967296)\n"
            "  --all                Find all solutions in range (do not stop on 1st hit)\n"
            "  --iv <32-hex>        Custom 128-bit IV (default: standard MD4 IV)\n"
            "  --json               Emit JSON-lines output\n"
            "  --self-test          Verify RFC 1320 vectors and N32-N39 algebra\n",
            prog);
}

int main(int argc, char **argv) {
    unsigned steps = 0;
    const char *target_hex = NULL;
    const char *iv_hex = NULL;
    unsigned threads = 1u;
    uint64_t seed = 0;
    uint32_t anchor = MD4_DEFAULT_N35_ANCHOR;
    int anchor_explicit = 0;
    unsigned max_anchors = 16u;
    int max_anchors_explicit = 0;
    uint64_t start = 0;
    uint64_t end = FULL_DOMAIN;
    int find_all = 0;
    int json_out = 0;
    int do_self_test = 0;
    int rolling_mode = 0;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--steps") == 0 && i + 1 < argc) {
            uint64_t v = 0;
            if (parse_u64_arg(argv[++i], &v) != 0) return 2;
            steps = (unsigned)v;
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target_hex = argv[++i];
        } else if (strcmp(argv[i], "--mode") == 0 && i + 1 < argc) {
            const char *m = argv[++i];
            if (strcmp(m, "physical") == 0 || strcmp(m, "physical_no_feedforward") == 0 || strcmp(m, "phys") == 0) {
                rolling_mode = 0;
            } else if (strcmp(m, "rolling") == 0 || strcmp(m, "rolling_with_feedforward") == 0 || strcmp(m, "roll") == 0) {
                rolling_mode = 1;
            } else {
                fprintf(stderr, "Unknown --mode: %s (expected physical or rolling)\n", m);
                return 2;
            }
        } else if (strcmp(argv[i], "--iv") == 0 && i + 1 < argc) {
            iv_hex = argv[++i];
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            uint64_t v = 0;
            if (parse_u64_arg(argv[++i], &v) != 0 || v == 0 || v > 1024) return 2;
            threads = (unsigned)v;
        } else if (strcmp(argv[i], "--seed") == 0 && i + 1 < argc) {
            if (parse_u64_arg(argv[++i], &seed) != 0) return 2;
        } else if (strcmp(argv[i], "--anchor") == 0 && i + 1 < argc) {
            if (parse_u32_hex_or_int(argv[++i], &anchor) != 0) return 2;
            anchor_explicit = 1;
        } else if (strcmp(argv[i], "--max-anchors") == 0 && i + 1 < argc) {
            uint64_t v = 0;
            if (parse_u64_arg(argv[++i], &v) != 0 || v == 0 || v > 10000) return 2;
            max_anchors = (unsigned)v;
            max_anchors_explicit = 1;
        } else if (strcmp(argv[i], "--start") == 0 && i + 1 < argc) {
            if (parse_u64_arg(argv[++i], &start) != 0) return 2;
        } else if (strcmp(argv[i], "--end") == 0 && i + 1 < argc) {
            if (parse_u64_arg(argv[++i], &end) != 0) return 2;
        } else if (strcmp(argv[i], "--all") == 0) {
            find_all = 1;
        } else if (strcmp(argv[i], "--json") == 0) {
            json_out = 1;
        } else if (strcmp(argv[i], "--self-test") == 0) {
            do_self_test = 1;
        } else if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
            print_usage(argv[0]);
            return 0;
        } else if (argv[i][0] != '-' && target_hex == NULL) {
            target_hex = argv[i];
        } else {
            fprintf(stderr, "Unknown or incomplete argument: %s\n", argv[i]);
            print_usage(argv[0]);
            return 2;
        }
    }

    if (do_self_test) {
        if (md4_self_test() != 0) {
            return 1;
        }
        if (json_out) {
            printf("{\"type\":\"self_test\",\"ok\":true}\n");
        } else {
            printf("self-test ok: 7/7 RFC 1320 + N32/N33/N35/N36-39 algebra verified\n");
        }
        if (target_hex == NULL && steps == 0) {
            return 0;
        }
    }

    if ((steps != 32u && steps != 33u && steps != 35u &&
         steps != 36u && steps != 37u && steps != 38u && steps != 39u) ||
        target_hex == NULL) {
        print_usage(argv[0]);
        return 2;
    }
    if (rolling_mode && steps < 36u) {
        fprintf(stderr, "--mode rolling is supported for steps 36..39\n");
        return 2;
    }
    if (start > end || end > FULL_DOMAIN) {
        fprintf(stderr, "Invalid range: start=%llu end=%llu\n",
                (unsigned long long)start, (unsigned long long)end);
        return 2;
    }

    search_ctx_t ctx;
    memset(&ctx, 0, sizeof(ctx));
    ctx.steps = steps;
    ctx.find_all = find_all;
    ctx.json_out = json_out;
    ctx.start = start;
    ctx.end = end;
    ctx.offset = (start == 0 && end == FULL_DOMAIN && seed != 0)
                     ? (uint32_t)splitmix64(seed)
                     : 0u;
    pthread_mutex_init(&ctx.lock, NULL);

    if (parse_hex_words_le(target_hex, 4u, ctx.target) != 0) {
        fprintf(stderr, "Invalid target hex (expected 32 hex chars)\n");
        pthread_mutex_destroy(&ctx.lock);
        return 2;
    }
    if (iv_hex != NULL) {
        if (parse_hex_words_le(iv_hex, 4u, ctx.iv) != 0) {
            fprintf(stderr, "Invalid IV hex (expected 32 hex chars)\n");
            pthread_mutex_destroy(&ctx.lock);
            return 2;
        }
    } else {
        ctx.iv[0] = MD4_IV_A;
        ctx.iv[1] = MD4_IV_B;
        ctx.iv[2] = MD4_IV_C;
        ctx.iv[3] = MD4_IV_D;
    }

    if (steps >= 36u && steps <= 39u) {
        uint32_t a0 = anchor_explicit ? anchor : 0u;
        int rc = n36_39_run(steps, rolling_mode, ctx.target, ctx.iv, a0, anchor_explicit,
                            max_anchors, seed, start, end, threads, find_all, json_out);
        pthread_mutex_destroy(&ctx.lock);
        return rc;
    }

    unsigned attempts = 1u;
    if (steps == 35u && !anchor_explicit && !find_all) {
        attempts = max_anchors;
    } else if (steps == 35u && anchor_explicit && !max_anchors_explicit) {
        attempts = 1u;
    }

    double t0 = monotonic_now_sec();
    uint64_t total_evals = 0;
    uint64_t total_hits = 0;

    for (unsigned attempt = 0; attempt < attempts; attempt++) {
        if (steps == 35u) {
            if (attempt == 0u) {
                ctx.anchor = anchor;
            } else {
                ctx.anchor = (uint32_t)splitmix64(seed ^ ((uint64_t)attempt * 0xd6e8feb86659fd93ULL));
            }
        }
        uint64_t hits = run_sweep(&ctx, threads);
        total_evals += atomic_load_explicit(&ctx.evals, memory_order_relaxed);
        total_hits += hits;
        if (hits > 0 && !find_all) {
            break;
        }
    }

    double elapsed = monotonic_now_sec() - t0;
    double rate = (elapsed > 0.0) ? ((double)total_evals / elapsed) : 0.0;

    if (json_out) {
        printf("{\"type\":\"summary\",\"steps\":%u,\"threads\":%u,\"hits\":%llu,"
               "\"evals\":%llu,\"seconds\":%.6f,\"rate\":%.0f}\n",
               steps, threads, (unsigned long long)total_hits,
               (unsigned long long)total_evals, elapsed, rate);
    } else {
        printf("SUMMARY steps=%u threads=%u hits=%llu evals=%llu seconds=%.6f rate=%.2fM/s\n",
               steps, threads, (unsigned long long)total_hits,
               (unsigned long long)total_evals, elapsed, rate / 1e6);
    }

    pthread_mutex_destroy(&ctx.lock);
    return (total_hits > 0) ? 0 : 1;
}
