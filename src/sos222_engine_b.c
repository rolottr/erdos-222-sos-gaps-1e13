#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <omp.h>

/*
 * Engine B for Erdos #222 (Multi-level 2-adic 4k+1 + recursive 16*m sieve):
 * - Decomposes every positive sum of two squares in [seg_lo, seg_hi) into:
 *     v = 0: 4k + 1   (compressed k-sieve, 64 KB)
 *     v = 1: 8k + 2   (compressed k-sieve, 32 KB)
 *     v = 2: 16k + 4  (compressed k-sieve, 16 KB)
 *     v = 3: 32k + 8  (compressed k-sieve, 8 KB)
 *     v >= 4: 16 * m  (since 16*m is SOS iff m is SOS! Sieves m in [seg_lo/16, seg_hi/16), 16 KB)
 * - Completely independent representation and bit polarity from Engine A.
 */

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

#define SEG_BITS   21U
#define SEG_W      (1U << SEG_BITS)   /* 2,097,152 integers */
#define SEG_WORDS  (SEG_W >> 6)       /* 32768 words = 256 KB */
#define K0_BITS    19U                /* 524,288 k-values for v=0 -> 64 KB */
#define K0_W       (1U << K0_BITS)
#define K0_WORDS   (K0_W >> 6)
#define M16_BITS   17U                /* 131,072 m-values for 16*m -> 16 KB */
#define M16_W      (1U << M16_BITS)
#define M16_MASK   (M16_W - 1U)
#define M16_WORDS  (M16_W >> 6)
#define PRE_K_P    441U               /* 9 * 49 = 441 words */
#define PRE_M_P    882U               /* 128 * 9 * 49 / 64 = 882 words */
#define DIRECT_P   65536U

typedef struct {
    uint32_t off;
    uint32_t p; /* 0 = pre-expanded higher odd prime power hit */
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

typedef struct { uint64_t q; uint32_t p; } OddPP;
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
    if (gap >= 113U) {
        if (cr->ngaps == cr->cap_gaps) {
            cr->cap_gaps = cr->cap_gaps ? cr->cap_gaps * 2 : 64;
            cr->gaps = realloc(cr->gaps, cr->cap_gaps * sizeof(GapRec));
        }
        cr->gaps[cr->ngaps].a = a; cr->gaps[cr->ngaps].b = b; cr->gaps[cr->ngaps].gap = gap;
        cr->ngaps++;
    }
}

static inline uint64_t first_k_div(uint64_t k_lo, uint64_t mod) {
    uint64_t k0 = (3ULL * mod - 1ULL) >> 2;
    uint64_t r = k_lo % mod;
    return (r <= k0) ? (k_lo + (k0 - r)) : (k_lo + mod - r + k0);
}

static inline uint32_t init_rem_qp(uint64_t k_first, uint64_t q, uint32_t p) {
    __uint128_t num = (__uint128_t)4 * k_first + 1;
    uint64_t m = (uint64_t)(num / q);
    uint64_t mmod = m % p;
    if (mmod == 0) return 0U;
    uint64_t inv4 = (uint64_t)(p + 1U) >> 2;
    return (uint32_t)(((p - mmod) * inv4) % p);
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "Usage: %s START END\n", argv[0]); return 1; }
    uint64_t START = strtoull(argv[1], NULL, 10);
    uint64_t END = strtoull(argv[2], NULL, 10);
    uint64_t ALIGN_START = (START / SEG_W) * SEG_W;

    uint32_t PMAX = (uint32_t)(sqrt((double)END)) + 16U;
    while ((uint64_t)PMAX * PMAX <= END) PMAX++;

    uint32_t npr = 0;
    uint32_t *primes = sieve_primes_3mod4(PMAX, &npr);
    uint32_t n_pre = 2; /* 3, 7 */
    uint32_t n_mid = n_pre;
    while (n_mid < npr && primes[n_mid] <= 800U) n_mid++;
    uint32_t n_direct = n_mid;
    while (n_direct < npr && primes[n_direct] <= DIRECT_P) n_direct++;

    uint64_t kpre[PRE_K_P];
    memset(kpre, 0, sizeof(kpre));
    for (uint32_t k = 0; k < PRE_K_P * 64U; k++) {
        uint64_t val = 4ULL * k + 1ULL;
        if (((val % 3ULL == 0) && (val % 9ULL != 0)) ||
            ((val % 7ULL == 0) && (val % 49ULL != 0))) {
            kpre[k >> 6] |= (1ULL << (k & 63U));
        }
    }

    uint64_t mpre[PRE_M_P];
    memset(mpre, 0, sizeof(mpre));
    for (uint32_t k = 0; k < PRE_M_P * 64U; k++) {
        int bad = 0;
        uint32_t r128 = k & 127U;
        if (r128 != 0) {
            uint32_t odd = r128 >> __builtin_ctz(r128);
            if ((odd & 3U) == 3U) bad = 1;
        }
        if (!bad && (k % 3U == 0) && (k % 9U != 0)) bad = 1;
        if (!bad && (k % 7U == 0) && (k % 49U != 0)) bad = 1;
        if (bad) mpre[k >> 6] |= (1ULL << (k & 63U));
    }

    uint32_t lut4[256];
    for (uint32_t b = 0; b < 256; b++) {
        uint32_t out = 0;
        for (int i = 0; i < 8; i++) if ((b >> i) & 1U) out |= (1U << (4 * i + 1));
        lut4[b] = out;
    }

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
        if (opps[i].q <= M16_W) opps_s_cnt++; else opps_l_cnt++;
    }
    OddPP *opps_s = malloc((opps_s_cnt + 1) * sizeof(OddPP));
    OddPP *opps_l = malloc((opps_l_cnt + 1) * sizeof(OddPP));
    size_t os = 0, ol = 0;
    for (size_t i = 0; i < opp_cnt; i++) {
        if (opps[i].q <= M16_W) opps_s[os++] = opps[i]; else opps_l[ol++] = opps[i];
    }

    uint64_t CHUNK_W = 1024ULL * (uint64_t)SEG_W; /* 2,147,483,648 */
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
        uint64_t *good = aligned_alloc(64, SEG_WORDS * sizeof(uint64_t));
        uint64_t *kbad = aligned_alloc(64, K0_WORDS * sizeof(uint64_t));
        uint32_t max_segs = 1026U;

        /* 5 bucketed streams: v = 0, 1, 2, 3 (4k+1) and index 4 = 16*m (covers ALL v >= 4!) */
        Bucket *bkts[5];
        uint32_t *dir_off[5], *dir_rem[5], *os_off[5], *os_rem[5];
        for (int v = 0; v < 5; v++) {
            bkts[v] = calloc(max_segs, sizeof(Bucket));
            dir_off[v] = malloc((n_direct + 1) * sizeof(uint32_t));
            dir_rem[v] = malloc((n_direct + 1) * sizeof(uint32_t));
            os_off[v]  = malloc((opps_s_cnt + 1) * sizeof(uint32_t));
            os_rem[v]  = malloc((opps_s_cnt + 1) * sizeof(uint32_t));
        }

        #pragma omp for schedule(dynamic, 1)
        for (int ci = 0; ci < nchunks; ci++) {
            uint64_t c_lo = cres[ci].lo;
            uint64_t c_hi = cres[ci].hi;
            uint64_t c_len = c_hi - c_lo;
            uint32_t nsegs = (uint32_t)((c_len + SEG_W - 1) >> SEG_BITS);

            /* Seed levels v = 0, 1, 2, 3 (4k + 1) */
            for (int v = 0; v < 4; v++) {
                uint32_t kv_bits = K0_BITS - (uint32_t)v;
                uint32_t kv_w = 1U << kv_bits;
                uint32_t kv_mask = kv_w - 1U;
                uint64_t k_start = c_lo >> (v + 2);
                uint64_t k_total = ((c_hi - c_lo) + ((1ULL << (v + 2)) - 1ULL)) >> (v + 2);
                uint64_t max_val_v = (c_hi > 0) ? ((c_hi - 1ULL) >> v) : 0ULL;

                for (uint32_t s = 0; s < nsegs; s++) bkts[v][s].len = 0;

                for (uint32_t i = n_direct; i < npr; i++) {
                    uint32_t p = primes[i];
                    if ((uint64_t)p * p > max_val_v) break;
                    uint64_t kf = first_k_div(k_start, p);
                    if (kf < k_start + k_total) {
                        uint64_t off = kf - k_start;
                        uint32_t rem = init_rem_qp(kf, p, p);
                        b_push(&bkts[v][off >> kv_bits], (uint32_t)(off & kv_mask), p, rem);
                    }
                }
                for (size_t i = 0; i < opps_l_cnt; i++) {
                    uint64_t q = opps_l[i].q;
                    if (q > max_val_v) continue;
                    uint32_t p = opps_l[i].p;
                    uint64_t kf = first_k_div(k_start, q);
                    if (kf < k_start + k_total) {
                        uint64_t off = kf - k_start;
                        uint32_t rem = init_rem_qp(kf, q, p);
                        while (off < k_total) {
                            if (rem == 0U) rem = p - 1U;
                            else {
                                rem--;
                                b_push(&bkts[v][off >> kv_bits], (uint32_t)(off & kv_mask), 0U, 0U);
                            }
                            off += q;
                        }
                    }
                }
                for (uint32_t i = n_pre; i < n_direct; i++) {
                    uint32_t p = primes[i];
                    uint64_t kf = first_k_div(k_start, p);
                    dir_off[v][i] = (uint32_t)(kf - k_start);
                    dir_rem[v][i] = init_rem_qp(kf, p, p);
                }
                for (size_t i = 0; i < opps_s_cnt; i++) {
                    uint64_t q = opps_s[i].q;
                    uint32_t p = opps_s[i].p;
                    uint64_t kf = first_k_div(k_start, q);
                    os_off[v][i] = (uint32_t)(kf - k_start);
                    os_rem[v][i] = init_rem_qp(kf, q, p);
                }
            }

            /* Seed stream 4: m in [c_lo/16, ceil(c_hi/16)) representing 16*m (ALL v >= 4!) */
            {
                uint64_t m_start = c_lo >> 4;
                uint64_t m_total = ((c_hi - c_lo) + 15ULL) >> 4;
                uint64_t max_m = m_start + m_total;
                for (uint32_t s = 0; s < nsegs; s++) bkts[4][s].len = 0;
                for (uint32_t i = n_direct; i < npr; i++) {
                    uint32_t p = primes[i];
                    if ((uint64_t)p * p > max_m) break;
                    uint64_t r = m_start % p;
                    uint64_t off = (r == 0) ? 0 : (p - r);
                    if (off < m_total) {
                        uint64_t mult = (m_start + off) / p;
                        uint32_t mmod = (uint32_t)(mult % p);
                        uint32_t rem = (mmod == 0) ? 0U : (p - mmod);
                        b_push(&bkts[4][off >> M16_BITS], (uint32_t)(off & M16_MASK), p, rem);
                    }
                }
                for (size_t i = 0; i < opps_l_cnt; i++) {
                    uint64_t q = opps_l[i].q;
                    if (q > max_m) continue;
                    uint32_t p = opps_l[i].p;
                    uint64_t r = m_start % q;
                    uint64_t off = (r == 0) ? 0 : (q - r);
                    if (off < m_total) {
                        uint64_t mult = (m_start + off) / q;
                        uint32_t mmod = (uint32_t)(mult % p);
                        uint32_t rem = (mmod == 0) ? 0U : (p - mmod);
                        while (off < m_total) {
                            if (rem == 0U) rem = p - 1U;
                            else { rem--; b_push(&bkts[4][off >> M16_BITS], (uint32_t)(off & M16_MASK), 0U, 0U); }
                            off += q;
                        }
                    }
                }
                for (uint32_t i = n_pre; i < n_direct; i++) {
                    uint32_t p = primes[i];
                    uint64_t r = m_start % p;
                    uint64_t off = (r == 0) ? 0 : (p - r);
                    dir_off[4][i] = (uint32_t)off;
                    uint64_t mult = (m_start + off) / p;
                    uint32_t mmod = (uint32_t)(mult % p);
                    dir_rem[4][i] = (mmod == 0) ? 0U : (p - mmod);
                }
                for (size_t i = 0; i < opps_s_cnt; i++) {
                    uint64_t q = opps_s[i].q;
                    uint32_t p = opps_s[i].p;
                    uint64_t r = m_start % q;
                    uint64_t off = (r == 0) ? 0 : (q - r);
                    os_off[4][i] = (uint32_t)off;
                    uint64_t mult = (m_start + off) / q;
                    uint32_t mmod = (uint32_t)(mult % p);
                    os_rem[4][i] = (mmod == 0) ? 0U : (p - mmod);
                }
            }

            uint64_t sos_cnt = 0, first_sos = 0, last_sos = 0;
            int has_sos = 0;

            for (uint32_t s = 0; s < nsegs; s++) {
                uint64_t seg_lo = c_lo + ((uint64_t)s << SEG_BITS);
                uint32_t slen = (seg_lo + SEG_W <= c_hi) ? SEG_W : (uint32_t)(c_hi - seg_lo);
                uint32_t nwords = (slen + 63U) >> 6;
                memset(good, 0, nwords * sizeof(uint64_t));

                /* Streams v = 0, 1, 2, 3 */
                for (int v = 0; v < 4; v++) {
                    uint32_t kv_bits = K0_BITS - (uint32_t)v;
                    uint32_t kv_w = 1U << kv_bits;
                    uint32_t kv_mask = kv_w - 1U;
                    uint64_t k_seg_lo = seg_lo >> (v + 2);
                    uint32_t klen = (slen == SEG_W) ? kv_w : (uint32_t)((slen + ((1U << (v + 2)) - 1U)) >> (v + 2));
                    uint32_t kw = (klen + 63U) >> 6;
                    uint64_t k_total = ((c_hi - c_lo) + ((1ULL << (v + 2)) - 1ULL)) >> (v + 2);

                    uint32_t wpos = 0;
                    uint32_t woff = (uint32_t)((k_seg_lo >> 6) % PRE_K_P);
                    while (wpos < kw) {
                        uint32_t take = PRE_K_P - woff;
                        if (take > kw - wpos) take = kw - wpos;
                        memcpy(kbad + wpos, kpre + woff, take * sizeof(uint64_t));
                        wpos += take;
                        woff = 0;
                    }

                    for (uint32_t i = n_pre; i < n_mid; i++) {
                        uint32_t p = primes[i];
                        uint32_t k = dir_off[v][i];
                        uint32_t rem = dir_rem[v][i];
                        for (; k < klen; k += p) {
                            if (rem == 0U) { rem = p - 1U; continue; }
                            rem--;
                            kbad[k >> 6] |= (1ULL << (k & 63U));
                        }
                        dir_off[v][i] = k - klen;
                        dir_rem[v][i] = rem;
                    }
                    for (uint32_t i = n_mid; i < n_direct; i++) {
                        uint32_t p = primes[i];
                        uint32_t k = dir_off[v][i];
                        uint32_t rem = dir_rem[v][i];
                        if (k < klen) {
                            uint64_t sk64 = (uint64_t)k + (uint64_t)rem * (uint64_t)p;
                            if (sk64 >= (uint64_t)klen) {
                                uint32_t hits = (klen - 1U - k) / p + 1U;
                                rem -= hits;
                                for (; k < klen; k += p) kbad[k >> 6] |= (1ULL << (k & 63U));
                            } else {
                                uint32_t sk = (uint32_t)sk64;
                                for (; k < sk; k += p) kbad[k >> 6] |= (1ULL << (k & 63U));
                                k = sk + p;
                                if (k < klen) {
                                    uint32_t hits2 = (klen - 1U - k) / p + 1U;
                                    rem = p - 1U - hits2;
                                    for (; k < klen; k += p) kbad[k >> 6] |= (1ULL << (k & 63U));
                                } else {
                                    rem = p - 1U;
                                }
                            }
                        }
                        dir_off[v][i] = k - klen;
                        dir_rem[v][i] = rem;
                    }
                    for (size_t i = 0; i < opps_s_cnt; i++) {
                        uint32_t q = (uint32_t)opps_s[i].q;
                        uint32_t p = opps_s[i].p;
                        uint32_t k = os_off[v][i];
                        uint32_t rem = os_rem[v][i];
                        for (; k < klen; k += q) {
                            if (rem == 0U) { rem = p - 1U; continue; }
                            rem--;
                            kbad[k >> 6] |= (1ULL << (k & 63U));
                        }
                        os_off[v][i] = k - klen;
                        os_rem[v][i] = rem;
                    }
                    Bucket *bk = &bkts[v][s];
                    uint64_t sbase = (uint64_t)s << kv_bits;
                    for (uint32_t bi = 0; bi < bk->len; bi++) {
                        uint32_t k = bk->data[bi].off;
                        uint32_t p = bk->data[bi].p;
                        if (p == 0U) {
                            if (k < klen) kbad[k >> 6] |= (1ULL << (k & 63U));
                        } else {
                            uint32_t rem = bk->data[bi].rem;
                            if (k < klen) {
                                if (rem == 0U) rem = p - 1U;
                                else { rem--; kbad[k >> 6] |= (1ULL << (k & 63U)); }
                            }
                            uint64_t next_abs = sbase + k + p;
                            if (next_abs < k_total) {
                                b_push(&bkts[v][next_abs >> kv_bits], (uint32_t)(next_abs & kv_mask), p, rem);
                            }
                        }
                    }
                    bk->len = 0;

                    if (v == 0) {
                        for (uint32_t w = 0; w < kw; w++) {
                            uint64_t ok = ~kbad[w];
                            uint32_t dst = w << 2;
                            good[dst + 0] |= (uint64_t)lut4[ok & 255U] | ((uint64_t)lut4[(ok >> 8) & 255U] << 32);
                            good[dst + 1] |= (uint64_t)lut4[(ok >> 16) & 255U] | ((uint64_t)lut4[(ok >> 24) & 255U] << 32);
                            good[dst + 2] |= (uint64_t)lut4[(ok >> 32) & 255U] | ((uint64_t)lut4[(ok >> 40) & 255U] << 32);
                            good[dst + 3] |= (uint64_t)lut4[(ok >> 48) & 255U] | ((uint64_t)lut4[(ok >> 56) & 255U] << 32);
                        }
                    } else {
                        for (uint32_t w = 0; w < kw; w++) {
                            uint64_t ok = ~kbad[w];
                            uint32_t kbase = w << 6;
                            while (ok) {
                                uint32_t b = (uint32_t)__builtin_ctzll(ok);
                                ok &= ok - 1ULL;
                                uint32_t idx = ((4U * (kbase + b) + 1U) << v);
                                if (idx < slen) good[idx >> 6] |= (1ULL << (idx & 63U));
                            }
                        }
                    }
                }

                /* Stream 4: 16 * m (covers ALL v >= 4 in 16 KB!) */
                {
                    uint64_t m_seg_lo = seg_lo >> 4;
                    uint32_t mlen = (slen == SEG_W) ? M16_W : (uint32_t)((slen + 15U) >> 4);
                    uint32_t mw = (mlen + 63U) >> 6;
                    uint64_t m_total = ((c_hi - c_lo) + 15ULL) >> 4;

                    uint32_t wpos = 0;
                    uint32_t woff = (uint32_t)((m_seg_lo >> 6) % PRE_M_P);
                    while (wpos < mw) {
                        uint32_t take = PRE_M_P - woff;
                        if (take > mw - wpos) take = mw - wpos;
                        memcpy(kbad + wpos, mpre + woff, take * sizeof(uint64_t));
                        wpos += take;
                        woff = 0;
                    }
                    for (int a = 6; ; a++) {
                        uint64_t step = 1ULL << (a + 2);
                        uint64_t target = 3ULL << a;
                        if (target >= m_seg_lo + mlen) break;
                        uint64_t first;
                        if (m_seg_lo <= target) first = target - m_seg_lo;
                        else {
                            uint64_t r = (m_seg_lo - target) & (step - 1ULL);
                            first = (r == 0) ? 0 : (step - r);
                        }
                        for (uint64_t k = first; k < mlen; k += step) {
                            kbad[k >> 6] |= (1ULL << (k & 63U));
                        }
                    }
                    for (uint32_t i = n_pre; i < n_mid; i++) {
                        uint32_t p = primes[i];
                        uint32_t k = dir_off[4][i];
                        uint32_t rem = dir_rem[4][i];
                        for (; k < mlen; k += p) {
                            if (rem == 0U) { rem = p - 1U; continue; }
                            rem--;
                            kbad[k >> 6] |= (1ULL << (k & 63U));
                        }
                        dir_off[4][i] = k - mlen;
                        dir_rem[4][i] = rem;
                    }
                    for (uint32_t i = n_mid; i < n_direct; i++) {
                        uint32_t p = primes[i];
                        uint32_t k = dir_off[4][i];
                        uint32_t rem = dir_rem[4][i];
                        if (k < mlen) {
                            uint64_t sk64 = (uint64_t)k + (uint64_t)rem * (uint64_t)p;
                            if (sk64 >= (uint64_t)mlen) {
                                uint32_t hits = (mlen - 1U - k) / p + 1U;
                                rem -= hits;
                                for (; k < mlen; k += p) kbad[k >> 6] |= (1ULL << (k & 63U));
                            } else {
                                uint32_t sk = (uint32_t)sk64;
                                for (; k < sk; k += p) kbad[k >> 6] |= (1ULL << (k & 63U));
                                k = sk + p;
                                if (k < mlen) {
                                    uint32_t hits2 = (mlen - 1U - k) / p + 1U;
                                    rem = p - 1U - hits2;
                                    for (; k < mlen; k += p) kbad[k >> 6] |= (1ULL << (k & 63U));
                                } else {
                                    rem = p - 1U;
                                }
                            }
                        }
                        dir_off[4][i] = k - mlen;
                        dir_rem[4][i] = rem;
                    }
                    for (size_t i = 0; i < opps_s_cnt; i++) {
                        uint32_t q = (uint32_t)opps_s[i].q;
                        uint32_t p = opps_s[i].p;
                        uint32_t k = os_off[4][i];
                        uint32_t rem = os_rem[4][i];
                        for (; k < mlen; k += q) {
                            if (rem == 0U) { rem = p - 1U; continue; }
                            rem--;
                            kbad[k >> 6] |= (1ULL << (k & 63U));
                        }
                        os_off[4][i] = k - mlen;
                        os_rem[4][i] = rem;
                    }
                    Bucket *bk = &bkts[4][s];
                    uint64_t sbase = (uint64_t)s << M16_BITS;
                    for (uint32_t bi = 0; bi < bk->len; bi++) {
                        uint32_t k = bk->data[bi].off;
                        uint32_t p = bk->data[bi].p;
                        if (p == 0U) {
                            if (k < mlen) kbad[k >> 6] |= (1ULL << (k & 63U));
                        } else {
                            uint32_t rem = bk->data[bi].rem;
                            if (k < mlen) {
                                if (rem == 0U) rem = p - 1U;
                                else { rem--; kbad[k >> 6] |= (1ULL << (k & 63U)); }
                            }
                            uint64_t next_abs = sbase + k + p;
                            if (next_abs < m_total) {
                                b_push(&bkts[4][next_abs >> M16_BITS], (uint32_t)(next_abs & M16_MASK), p, rem);
                            }
                        }
                    }
                    bk->len = 0;

                    if (m_seg_lo == 0) kbad[0] |= 1ULL; /* exclude m=0 -> n=0 */
                    for (uint32_t w = 0; w < mw; w++) {
                        uint64_t ok = ~kbad[w];
                        uint32_t mbase = w << 6;
                        while (ok) {
                            uint32_t b = (uint32_t)__builtin_ctzll(ok);
                            ok &= ok - 1ULL;
                            uint32_t idx = (mbase + b) << 4;
                            if (idx < slen) good[idx >> 6] |= (1ULL << (idx & 63U));
                        }
                    }
                }

                if (seg_lo == 0) good[0] &= ~1ULL;
                if (slen & 63U) good[nwords - 1] &= ((1ULL << (slen & 63U)) - 1ULL);

                for (uint32_t w = 0; w < nwords; w++) {
                    uint64_t gbits = good[w];
                    if (gbits == 0ULL) continue;
                    uint64_t wbase = seg_lo + ((uint64_t)w << 6);
                    if (wbase < START) {
                        if (wbase + 64ULL <= START) continue;
                        uint32_t sh = (uint32_t)(START - wbase);
                        gbits &= (~0ULL << sh);
                        if (gbits == 0ULL) continue;
                    }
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

        for (int v = 0; v < 5; v++) {
            for (uint32_t s = 0; s < max_segs; s++) free(bkts[v][s].data);
            free(bkts[v]); free(dir_off[v]); free(dir_rem[v]); free(os_off[v]); free(os_rem[v]);
        }
        free(good); free(kbad);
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

    printf("ENGINE_B_222_4K1_16M START=%llu END=%llu PMAX=%u sos_cnt=%llu max_gap=%u first_sos=%llu last_sos=%llu elapsed=%.3fs\n",
           (unsigned long long)START, (unsigned long long)END, PMAX,
           (unsigned long long)total_sos, rec_gap, (unsigned long long)global_first, (unsigned long long)prev_last, elapsed);

    free(primes); free(opps); free(opps_s); free(opps_l); free(cres);
    return 0;
}
