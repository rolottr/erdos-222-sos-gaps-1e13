#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <omp.h>

static uint32_t *sieve_primes_3mod4(uint32_t limit, uint32_t *out_cnt) {
    uint8_t *comp = calloc((size_t)limit + 1, 1);
    if (!comp) exit(2);
    for (uint32_t i = 2; (uint64_t)i * i <= limit; i++) {
        if (!comp[i]) {
            for (uint32_t j = i * i; j <= limit; j += i) comp[j] = 1;
        }
    }
    uint32_t cnt = 0;
    for (uint32_t i = 3; i <= limit; i += 4) if (!comp[i]) cnt++;
    uint32_t *pr = malloc((size_t)cnt * sizeof(uint32_t));
    if (!pr) exit(2);
    uint32_t k = 0;
    for (uint32_t i = 3; i <= limit; i += 4) if (!comp[i]) pr[k++] = i;
    free(comp);
    *out_cnt = cnt;
    return pr;
}

#define SEG_BITS  21U
#define SEG_W     (1U << SEG_BITS)      /* 2,097,152 ints = 256 KB bitset */
#define SEG_MASK  (SEG_W - 1U)
#define SEG_WORDS (SEG_W >> 6)
#define PRE_WORDS 882U                  /* 441 * 64 = 28224 = 64 * 9 * 49 */
#define DIRECT_MAX 131072U

typedef struct {
    uint32_t off;
    uint32_t p;   /* 0 = pre-expanded higher odd prime power hit */
    uint32_t rem;
} BNode;

typedef struct {
    BNode *data;
    uint32_t len;
    uint32_t cap;
} Bucket;

static inline void b_push(Bucket *b, uint32_t off, uint32_t p, uint32_t rem) {
    if (b->len == b->cap) {
        b->cap = b->cap ? b->cap * 2U : 16U;
        b->data = realloc(b->data, (size_t)b->cap * sizeof(BNode));
    }
    b->data[b->len].off = off;
    b->data[b->len].p = p;
    b->data[b->len].rem = rem;
    b->len++;
}

typedef struct {
    uint64_t a, b;
    uint32_t gap;
} GapRec;

typedef struct {
    uint64_t lo, hi;
    uint64_t sos_cnt;
    uint64_t first_sos;
    uint64_t last_sos;
    uint32_t max_gap;
    GapRec *gaps;
    size_t ngaps, cap_gaps;
} ChunkRes;

static inline void add_gap(ChunkRes *cr, uint64_t a, uint64_t b, uint32_t gap) {
    if (gap > cr->max_gap) cr->max_gap = gap;
    if (gap >= 113U) {
        if (cr->ngaps == cr->cap_gaps) {
            cr->cap_gaps = cr->cap_gaps ? cr->cap_gaps * 2 : 64;
            cr->gaps = realloc(cr->gaps, cr->cap_gaps * sizeof(GapRec));
        }
        cr->gaps[cr->ngaps].a = a;
        cr->gaps[cr->ngaps].b = b;
        cr->gaps[cr->ngaps].gap = gap;
        cr->ngaps++;
    }
}

int main(int argc, char **argv) {
    if (argc < 3) {
        fprintf(stderr, "Usage: %s START END\n", argv[0]);
        return 1;
    }
    uint64_t START = strtoull(argv[1], NULL, 10);
    uint64_t END = strtoull(argv[2], NULL, 10);
    uint64_t ALIGN_START = (START / 64ULL) * 64ULL;

    uint32_t PMAX = (uint32_t)(sqrt((double)END)) + 16U;
    while ((uint64_t)PMAX * PMAX <= END) PMAX++;

    uint32_t npr = 0;
    uint32_t *primes = sieve_primes_3mod4(PMAX, &npr);
    uint32_t n_pre = 2; /* 3, 7 */
    uint32_t n_mid = n_pre;
    while (n_mid < npr && primes[n_mid] <= 1500U) n_mid++; /* p^2 <= 2.25e6 */
    uint32_t n_direct = n_mid;
    while (n_direct < npr && primes[n_direct] <= DIRECT_MAX) n_direct++;

    uint64_t presieve[PRE_WORDS];
    memset(presieve, 0, sizeof(presieve));
    for (uint32_t k = 0; k < PRE_WORDS * 64U; k++) {
        int bad = 0;
        uint32_t r128 = k & 127U;
        if (r128 != 0) {
            uint32_t odd = r128 >> __builtin_ctz(r128);
            if ((odd & 3U) == 3U) bad = 1;
        }
        if (!bad && (k % 3U == 0) && (k % 9U != 0)) bad = 1;
        if (!bad && (k % 7U == 0) && (k % 49U != 0)) bad = 1;
        if (bad) presieve[k >> 6] |= (1ULL << (k & 63U));
    }

    typedef struct { uint64_t q; uint32_t p; } OddPP;
    size_t opp_cap = 16384, opp_cnt = 0;
    OddPP *opps = malloc(opp_cap * sizeof(OddPP));
    for (uint32_t i = 0; i < npr; i++) {
        uint64_t p = primes[i];
        __uint128_t q = (__uint128_t)p * p * p;
        while (q <= (__uint128_t)END) {
            if (opp_cnt == opp_cap) { opp_cap *= 2; opps = realloc(opps, opp_cap * sizeof(OddPP)); }
            opps[opp_cnt].q = (uint64_t)q;
            opps[opp_cnt].p = (uint32_t)p;
            opp_cnt++;
            q *= (__uint128_t)p * p;
        }
    }
    size_t opps_s_cnt = 0, opps_l_cnt = 0;
    for (size_t i = 0; i < opp_cnt; i++) {
        if (opps[i].q <= SEG_W) opps_s_cnt++; else opps_l_cnt++;
    }
    OddPP *opps_s = malloc((opps_s_cnt + 1) * sizeof(OddPP));
    OddPP *opps_l = malloc((opps_l_cnt + 1) * sizeof(OddPP));
    size_t os = 0, ol = 0;
    for (size_t i = 0; i < opp_cnt; i++) {
        if (opps[i].q <= SEG_W) opps_s[os++] = opps[i]; else opps_l[ol++] = opps[i];
    }

    uint64_t CHUNK_W = 2000000000ULL;
    CHUNK_W = (CHUNK_W / 64ULL) * 64ULL;
    uint64_t span = END - ALIGN_START;
    int nchunks = (int)((span + CHUNK_W - 1) / CHUNK_W);
    ChunkRes *cres = calloc((size_t)nchunks, sizeof(ChunkRes));
    for (int ci = 0; ci < nchunks; ci++) {
        cres[ci].lo = ALIGN_START + (uint64_t)ci * CHUNK_W;
        uint64_t hi = cres[ci].lo + CHUNK_W;
        if (hi > END) hi = END;
        cres[ci].hi = hi;
    }

    struct timespec ts0, ts1;
    clock_gettime(CLOCK_MONOTONIC, &ts0);

    #pragma omp parallel
    {
        uint64_t *bad = aligned_alloc(64, SEG_WORDS * sizeof(uint64_t));
        uint32_t max_segs = (uint32_t)((CHUNK_W + SEG_W - 1) >> SEG_BITS) + 2;
        Bucket *bkts = calloc(max_segs, sizeof(Bucket));
        uint32_t *dir_off = malloc((n_direct + 1) * sizeof(uint32_t));
        uint32_t *dir_rem = malloc((n_direct + 1) * sizeof(uint32_t));
        uint32_t *os_off  = malloc((opps_s_cnt + 1) * sizeof(uint32_t));
        uint32_t *os_rem  = malloc((opps_s_cnt + 1) * sizeof(uint32_t));

        #pragma omp for schedule(dynamic, 1)
        for (int ci = 0; ci < nchunks; ci++) {
            uint64_t c_lo = cres[ci].lo;
            uint64_t c_hi = cres[ci].hi;
            uint64_t c_len = c_hi - c_lo;
            uint32_t nsegs = (uint32_t)((c_len + SEG_W - 1) >> SEG_BITS);

            for (uint32_t s = 0; s < nsegs; s++) bkts[s].len = 0;

            /* Seed bucketed primes p > DIRECT_MAX */
            for (uint32_t i = n_direct; i < npr; i++) {
                uint32_t p = primes[i];
                if ((uint64_t)p >= c_hi) break;
                uint64_t r = c_lo % p;
                uint64_t first = (r == 0) ? 0 : (p - r);
                if (first < c_len) {
                    uint64_t mult_idx = (c_lo + first) / p;
                    uint32_t m_mod_p = (uint32_t)(mult_idx % p);
                    uint32_t rem = (m_mod_p == 0) ? 0U : (p - m_mod_p);
                    b_push(&bkts[first >> SEG_BITS], (uint32_t)(first & SEG_MASK), p, rem);
                }
            }
            /* Seed bucketed large higher odd prime powers q > SEG_W */
            for (size_t i = 0; i < opps_l_cnt; i++) {
                uint64_t q = opps_l[i].q;
                if (q >= c_hi) continue;
                uint32_t p = opps_l[i].p;
                uint64_t r = c_lo % q;
                uint64_t pos = (r == 0) ? 0 : (q - r);
                if (pos < c_len) {
                    uint64_t mult = (c_lo + pos) / q;
                    uint32_t mmod = (uint32_t)(mult % p);
                    uint32_t rem = (mmod == 0) ? 0U : (p - mmod);
                    while (pos < c_len) {
                        if (rem == 0U) {
                            rem = p - 1U;
                        } else {
                            rem--;
                            b_push(&bkts[pos >> SEG_BITS], (uint32_t)(pos & SEG_MASK), 0U, 0U);
                        }
                        pos += q;
                    }
                }
            }
            /* Seed direct primes 11 <= p <= DIRECT_MAX */
            for (uint32_t i = n_pre; i < n_direct; i++) {
                uint32_t p = primes[i];
                uint64_t r = c_lo % p;
                uint64_t first = (r == 0) ? 0 : (p - r);
                dir_off[i] = (uint32_t)first;
                uint64_t mult_idx = (c_lo + first) / p;
                uint32_t m_mod_p = (uint32_t)(mult_idx % p);
                dir_rem[i] = (m_mod_p == 0) ? 0U : (p - m_mod_p);
            }
            /* Seed small higher odd prime powers q <= SEG_W */
            for (size_t i = 0; i < opps_s_cnt; i++) {
                uint64_t q = opps_s[i].q;
                uint32_t p = opps_s[i].p;
                uint64_t r = c_lo % q;
                uint64_t first = (r == 0) ? 0 : (q - r);
                os_off[i] = (uint32_t)first;
                uint64_t mult = (c_lo + first) / q;
                uint32_t mmod = (uint32_t)(mult % p);
                os_rem[i] = (mmod == 0) ? 0U : (p - mmod);
            }

            uint64_t sos_cnt = 0;
            uint64_t first_sos = 0, last_sos = 0;
            int has_sos = 0;

            for (uint32_t s = 0; s < nsegs; s++) {
                uint64_t seg_lo = c_lo + ((uint64_t)s << SEG_BITS);
                uint32_t slen = (seg_lo + SEG_W <= c_hi) ? SEG_W : (uint32_t)(c_hi - seg_lo);
                uint32_t nwords = (slen + 63U) >> 6;

                uint32_t wpos = 0;
                uint32_t woff = (uint32_t)((seg_lo >> 6) % PRE_WORDS);
                while (wpos < nwords) {
                    uint32_t take = PRE_WORDS - woff;
                    if (take > nwords - wpos) take = nwords - wpos;
                    memcpy(bad + wpos, presieve + woff, take * sizeof(uint64_t));
                    wpos += take;
                    woff = 0;
                }

                for (int a = 6; ; a++) {
                    uint64_t step = 1ULL << (a + 2);
                    uint64_t target = 3ULL << a;
                    if (target >= seg_lo + slen) break;
                    uint64_t first;
                    if (seg_lo <= target) first = target - seg_lo;
                    else {
                        uint64_t r = (seg_lo - target) & (step - 1ULL);
                        first = (r == 0) ? 0 : (step - r);
                    }
                    for (uint64_t k = first; k < slen; k += step) {
                        bad[k >> 6] |= (1ULL << (k & 63U));
                    }
                }

                /* Direct primes 11 <= p <= 1500 */
                for (uint32_t i = n_pre; i < n_mid; i++) {
                    uint32_t p = primes[i];
                    uint32_t k = dir_off[i];
                    uint32_t rem = dir_rem[i];
                    for (; k < slen; k += p) {
                        if (rem == 0U) { rem = p - 1U; continue; }
                        rem--;
                        bad[k >> 6] |= (1ULL << (k & 63U));
                    }
                    dir_off[i] = k - slen;
                    dir_rem[i] = rem;
                }

                /* Branchless direct primes 1500 < p <= DIRECT_MAX (p^2 > 2.25e6 > SEG_W, at most 1 p^2 hit!) */
                for (uint32_t i = n_mid; i < n_direct; i++) {
                    uint32_t p = primes[i];
                    uint32_t k = dir_off[i];
                    uint32_t rem = dir_rem[i];
                    if (k < slen) {
                        uint64_t skip_k = (uint64_t)k + (uint64_t)rem * (uint64_t)p;
                        if (skip_k >= (uint64_t)slen) {
                            uint32_t hits = (slen - 1U - k) / p + 1U;
                            rem -= hits;
                            for (; k < slen; k += p) bad[k >> 6] |= (1ULL << (k & 63U));
                        } else {
                            uint32_t sk = (uint32_t)skip_k;
                            for (; k < sk; k += p) bad[k >> 6] |= (1ULL << (k & 63U));
                            k = sk + p; /* skip exact p^2 hit */
                            if (k < slen) {
                                uint32_t hits2 = (slen - 1U - k) / p + 1U;
                                rem = p - 1U - hits2;
                                for (; k < slen; k += p) bad[k >> 6] |= (1ULL << (k & 63U));
                            } else {
                                rem = p - 1U;
                            }
                        }
                    }
                    dir_off[i] = k - slen;
                    dir_rem[i] = rem;
                }

                /* Small higher odd prime powers q <= SEG_W */
                for (size_t i = 0; i < opps_s_cnt; i++) {
                    uint32_t q = (uint32_t)opps_s[i].q;
                    uint32_t p = opps_s[i].p;
                    uint32_t k = os_off[i];
                    uint32_t rem = os_rem[i];
                    for (; k < slen; k += q) {
                        if (rem == 0U) { rem = p - 1U; continue; }
                        rem--;
                        bad[k >> 6] |= (1ULL << (k & 63U));
                    }
                    os_off[i] = k - slen;
                    os_rem[i] = rem;
                }

                /* Bucketed primes p > DIRECT_MAX and large higher odd prime powers */
                Bucket *bk = &bkts[s];
                uint64_t sbase = (uint64_t)s << SEG_BITS;
                for (uint32_t bi = 0; bi < bk->len; bi++) {
                    uint32_t k = bk->data[bi].off;
                    uint32_t p = bk->data[bi].p;
                    if (p == 0U) {
                        if (k < slen) bad[k >> 6] |= (1ULL << (k & 63U));
                    } else {
                        uint32_t rem = bk->data[bi].rem;
                        if (k < slen) {
                            if (rem == 0U) { rem = p - 1U; }
                            else { rem--; bad[k >> 6] |= (1ULL << (k & 63U)); }
                        }
                        uint64_t next_abs = sbase + k + p;
                        if (next_abs < c_len) {
                            b_push(&bkts[next_abs >> SEG_BITS], (uint32_t)(next_abs & SEG_MASK), p, rem);
                        }
                    }
                }
                bk->len = 0;

                if (seg_lo == 0) bad[0] |= 1ULL;
                if (slen & 63U) bad[nwords - 1] |= (~0ULL << (slen & 63U));

                for (uint32_t w = 0; w < nwords; w++) {
                    uint64_t good = ~bad[w];
                    if (good == 0ULL) continue;
                    uint64_t wbase = seg_lo + ((uint64_t)w << 6);
                    if (wbase < START) {
                        if (wbase + 64ULL <= START) continue;
                        uint32_t sh = (uint32_t)(START - wbase);
                        good &= (~0ULL << sh);
                        if (good == 0ULL) continue;
                    }
                    sos_cnt += (uint64_t)__builtin_popcountll(good);
                    uint32_t first_b = (uint32_t)__builtin_ctzll(good);
                    uint32_t last_b  = 63U - (uint32_t)__builtin_clzll(good);
                    uint64_t w_first = wbase + first_b;
                    uint64_t w_last  = wbase + last_b;
                    if (!has_sos) {
                        first_sos = w_first;
                        has_sos = 1;
                    } else {
                        uint64_t g = w_first - last_sos;
                        if (g >= 64ULL) add_gap(&cres[ci], last_sos, w_first, (uint32_t)g);
                        else if ((uint32_t)g > cres[ci].max_gap) cres[ci].max_gap = (uint32_t)g;
                    }
                    if (cres[ci].max_gap < 63U) {
                        uint64_t tmp = good;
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
                    last_sos = w_last;
                }
            }

            cres[ci].sos_cnt = sos_cnt;
            cres[ci].first_sos = first_sos;
            cres[ci].last_sos = last_sos;
        }

        for (uint32_t s = 0; s < max_segs; s++) free(bkts[s].data);
        free(bkts); free(bad); free(dir_off); free(dir_rem); free(os_off); free(os_rem);
    }

    clock_gettime(CLOCK_MONOTONIC, &ts1);
    double elapsed = (ts1.tv_sec - ts0.tv_sec) + 1e-9 * (ts1.tv_nsec - ts0.tv_nsec);

    uint64_t total_sos = 0;
    uint32_t rec_gap = 0;
    uint64_t global_first = 0, prev_last = 0;
    int have_prev = 0;
    for (int ci = 0; ci < nchunks; ci++) {
        total_sos += cres[ci].sos_cnt;
        if (have_prev && cres[ci].sos_cnt > 0) {
            uint64_t g = cres[ci].first_sos - prev_last;
            if (g >= 113ULL) printf("GAP gap=%llu a=%llu b=%llu\n", (unsigned long long)g,
                                    (unsigned long long)prev_last, (unsigned long long)cres[ci].first_sos);
            if (g > rec_gap) rec_gap = (uint32_t)g;
        }
        for (size_t gi = 0; gi < cres[ci].ngaps; gi++) {
            GapRec *gr = &cres[ci].gaps[gi];
            printf("GAP gap=%u a=%llu b=%llu\n", gr->gap, (unsigned long long)gr->a, (unsigned long long)gr->b);
            if (gr->gap > rec_gap) rec_gap = gr->gap;
        }
        if (cres[ci].max_gap > rec_gap) rec_gap = cres[ci].max_gap;
        if (cres[ci].sos_cnt > 0) { if (!have_prev) global_first = cres[ci].first_sos; prev_last = cres[ci].last_sos; have_prev = 1; }
        free(cres[ci].gaps);
    }

    printf("ENGINE_A_222_FAST START=%llu END=%llu PMAX=%u sos_cnt=%llu max_gap=%u first_sos=%llu last_sos=%llu elapsed=%.3fs\n",
           (unsigned long long)START, (unsigned long long)END, PMAX,
           (unsigned long long)total_sos, rec_gap, (unsigned long long)global_first, (unsigned long long)prev_last, elapsed);

    free(primes); free(opps); free(opps_s); free(opps_l); free(cres);
    return 0;
}
