#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <omp.h>

/*
 * Engine B for Erdos #222 (Completely independent direct geometric enumeration):
 * - ZERO primes, ZERO factorizations, ZERO modular sieving!
 * - Directly marks every n = a^2 + b^2 (0 <= a <= b) in [seg_lo, seg_hi)
 *   into a 256 KB L2-resident bitset using incremental b updates (zero sqrt in inner loop).
 */

static uint64_t isqrt64(uint64_t n) {
    uint64_t r = (uint64_t)sqrt((double)n);
    while ((r + 1ULL) * (r + 1ULL) <= n) r++;
    while (r * r > n) r--;
    return r;
}

#define SEG_BITS  21U
#define SEG_W     (1U << SEG_BITS) /* 2,097,152 bits = 256 KB */
#define SEG_WORDS (SEG_W >> 6)

typedef struct { uint64_t a, b; uint32_t gap; } GapRec;

typedef struct {
    uint64_t lo, hi;
    uint64_t sos_cnt;
    uint64_t first_sos, last_sos;
    uint32_t max_gap;
    GapRec *gaps;
    size_t ngaps, cap_gaps;
} ChunkRes;

static inline void add_gap(ChunkRes *cr, uint64_t a, uint64_t b, uint32_t gap) {
    if (gap > cr->max_gap) cr->max_gap = gap;
    if (gap >= 110U) {
        if (cr->ngaps == cr->cap_gaps) {
            cr->cap_gaps = cr->cap_gaps ? cr->cap_gaps * 2 : 64;
            cr->gaps = realloc(cr->gaps, cr->cap_gaps * sizeof(GapRec));
        }
        cr->gaps[cr->ngaps].a = a; cr->gaps[cr->ngaps].b = b; cr->gaps[cr->ngaps].gap = gap;
        cr->ngaps++;
    }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "Usage: %s START END\n", argv[0]); return 1; }
    uint64_t START = strtoull(argv[1], NULL, 10);
    uint64_t END = strtoull(argv[2], NULL, 10);

    uint64_t CHUNK_W = 1000000000ULL; /* 1e9 chunks */
    uint64_t span = END - START;
    int nchunks = (int)((span + CHUNK_W - 1) / CHUNK_W);
    ChunkRes *cres = calloc((size_t)nchunks, sizeof(ChunkRes));
    for (int ci = 0; ci < nchunks; ci++) {
        cres[ci].lo = START + (uint64_t)ci * CHUNK_W;
        uint64_t hi = cres[ci].lo + CHUNK_W;
        if (hi > END) hi = END;
        cres[ci].hi = hi;
    }

    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);

    #pragma omp parallel
    {
        uint64_t *good = aligned_alloc(64, SEG_WORDS * sizeof(uint64_t));

        #pragma omp for schedule(dynamic, 1)
        for (int ci = 0; ci < nchunks; ci++) {
            uint64_t c_lo = cres[ci].lo;
            uint64_t c_hi = cres[ci].hi;
            uint64_t sos_cnt = 0, first_sos = 0, last_sos = 0;
            int has_sos = 0;

            for (uint64_t seg_lo = c_lo; seg_lo < c_hi; seg_lo += SEG_W) {
                uint64_t seg_hi = seg_lo + SEG_W;
                if (seg_hi > c_hi) seg_hi = c_hi;
                uint32_t slen = (uint32_t)(seg_hi - seg_lo);
                uint32_t nwords = (slen + 63U) >> 6;
                memset(good, 0, nwords * sizeof(uint64_t));

                uint64_t a_max = isqrt64((seg_hi - 1ULL) / 2ULL);
                uint64_t b_hi = isqrt64(seg_hi - 1ULL);
                uint64_t b_lo = (seg_lo > 0) ? isqrt64(seg_lo - 1ULL) + 1ULL : 0ULL;

                for (uint64_t a = 0; a <= a_max; a++) {
                    uint64_t a2 = a * a;
                    uint64_t lim_hi = seg_hi - 1ULL - a2;
                    while (b_hi * b_hi > lim_hi) b_hi--;
                    if (seg_lo > a2) {
                        uint64_t lim_lo = seg_lo - a2;
                        while (b_lo > a && (b_lo - 1ULL) * (b_lo - 1ULL) >= lim_lo) b_lo--;
                        if (b_lo < a) b_lo = a;
                    } else {
                        b_lo = a;
                    }
                    uint64_t b = b_lo;
                    if (b <= b_hi) {
                        uint64_t s = a2 + b * b - seg_lo;
                        uint64_t step = 2ULL * b + 1ULL;
                        for (; b <= b_hi; b++) {
                            good[s >> 6] |= (1ULL << (s & 63U));
                            s += step;
                            step += 2ULL;
                        }
                    }
                }

                if (seg_lo == 0) good[0] &= ~1ULL; /* exclude 0 */
                if (slen & 63U) good[nwords - 1] &= ((1ULL << (slen & 63U)) - 1ULL);

                for (uint32_t w = 0; w < nwords; w++) {
                    uint64_t gbits = good[w];
                    if (gbits == 0ULL) continue;
                    uint64_t wbase = seg_lo + ((uint64_t)w << 6);
                    sos_cnt += (uint64_t)__builtin_popcountll(gbits);
                    uint32_t fb = (uint32_t)__builtin_ctzll(gbits);
                    uint32_t lb = 63U - (uint32_t)__builtin_clzll(gbits);
                    uint64_t wf = wbase + fb, wl = wbase + lb;
                    if (!has_sos) { first_sos = wf; has_sos = 1; }
                    else {
                        uint64_t g = wf - last_sos;
                        if (g >= 64ULL) add_gap(&cres[ci], last_sos, wf, (uint32_t)g);
                        else if ((uint32_t)g > cres[ci].max_gap) cres[ci].max_gap = (uint32_t)g;
                    }
                    if (cres[ci].max_gap < 63U) {
                        uint64_t tmp = gbits;
                        uint32_t prev_b = (uint32_t)__builtin_ctzll(tmp);
                        tmp &= tmp - 1ULL;
                        while (tmp) {
                            uint32_t cur_b = (uint32_t)__builtin_ctzll(tmp);
                            uint32_t g = cur_b - prev_b;
                            if (g > cres[ci].max_gap) cres[ci].max_gap = g;
                            prev_b = cur_b;
                            tmp &= tmp - 1ULL;
                        }
                    }
                    last_sos = wl;
                }
            }
            cres[ci].sos_cnt = sos_cnt;
            cres[ci].first_sos = first_sos;
            cres[ci].last_sos = last_sos;
        }
        free(good);
    }

    clock_gettime(CLOCK_MONOTONIC, &ts1);
    double elapsed = (ts1.tv_sec - ts0.tv_sec) + 1e-9 * (ts1.tv_nsec - ts0.tv_nsec);

    uint64_t total_sos = 0;
    uint32_t rec_gap = 0;
    uint64_t prev_last = 0;
    int have_prev = 0;
    for (int ci = 0; ci < nchunks; ci++) {
        total_sos += cres[ci].sos_cnt;
        if (have_prev && cres[ci].sos_cnt > 0) {
            uint64_t g = cres[ci].first_sos - prev_last;
            if (g >= 110ULL) printf("GAP gap=%llu a=%llu b=%llu\n", (unsigned long long)g,
                                    (unsigned long long)prev_last, (unsigned long long)cres[ci].first_sos);
            if (g > rec_gap) rec_gap = (uint32_t)g;
        }
        for (size_t gi = 0; gi < cres[ci].ngaps; gi++) {
            GapRec *gr = &cres[ci].gaps[gi];
            printf("GAP gap=%u a=%llu b=%llu\n", gr->gap, (unsigned long long)gr->a, (unsigned long long)gr->b);
            if (gr->gap > rec_gap) rec_gap = gr->gap;
        }
        if (cres[ci].max_gap > rec_gap) rec_gap = cres[ci].max_gap;
        if (cres[ci].sos_cnt > 0) { prev_last = cres[ci].last_sos; have_prev = 1; }
        free(cres[ci].gaps);
    }

    printf("ENGINE_B_222_ENUM START=%llu END=%llu sos_cnt=%llu max_gap=%u elapsed=%.3fs\n",
           (unsigned long long)START, (unsigned long long)END,
           (unsigned long long)total_sos, rec_gap, elapsed);
    free(cres);
    return 0;
}
