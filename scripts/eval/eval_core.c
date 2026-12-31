/* Inner loops of scripts/eval, compiled on first use by common.py.

   The sequence is held as three bit planes, one bit per base, lowest bit
   first: hi and lo are the two bits of the base (A 00, C 01, G 10, T 11) and
   ok is 1 where the base is one of the four. Every plane has four spare words
   after the last base. */
#include <stdint.h>
#include <stdlib.h>

static inline uint64_t rd(const uint64_t *p, long bit)
{
    long w = bit >> 6;
    int s = (int)(bit & 63);
    return s ? (p[w] >> s) | (p[w + 1] << (64 - s)) : p[w];
}

/* Bit i set where base i is the same as base i + lag, for the 64 bases from 64 * j. */
static inline uint64_t same(const uint64_t *hi, const uint64_t *lo, const uint64_t *ok, long j, long lag)
{
    long bit = 64 * j + lag;
    return ~((hi[j] ^ rd(hi, bit)) | (lo[j] ^ rd(lo, bit))) & ok[j] & rd(ok, bit);
}

/* Whether a word holds 13 set bits in a row. A run of 25 set bits or more has 13 of them inside one word. */
static inline int has13(uint64_t e)
{
    uint64_t t = e & (e >> 1);
    t &= t >> 2;
    t &= t >> 4;
    t &= t >> 4;
    t &= t >> 1;
    return t != 0;
}

/* Stretches in which the sequence equals itself lag bases further on, for up to 64 lags that follow one another.

   Walking along the bases i with i + lag < n, an equal base counts +1 and an
   unequal one -penalty. A stretch starts at an equal base, ends where the
   running sum falls to zero or below, and is cut back to where the sum was
   highest, so that with penalty 32 more than 32 of every 33 of its bases are
   equal. Stretches of need[b] bases or more, for the lag lag0 + b, are
   written as four numbers: first base, one past the last, lag, unequal
   bases. Every run of need[b] or more equal bases with no unequal base in it
   is written too, with -1 in the fourth place.

   Only words that hold 13 equal bases in a row are looked at closely, and with
   stride above 1 only every stride-th word is tested for that; the walk then
   starts well before such a word. All the lags are tested at one word before
   the next word is, which keeps the bases they are compared with at hand.
   marks is scratch of one word for each tested word. Returns how many
   records there are, which may be more than cap, in which case only the
   first cap were written. */
#define PUT(a, b, c, d) do { if (count < cap) { out[4 * count] = (int32_t)(a); out[4 * count + 1] = (int32_t)(b); \
                                               out[4 * count + 2] = (int32_t)(c); out[4 * count + 3] = (int32_t)(d); } count++; } while (0)

long lag_block(const uint64_t *hi, const uint64_t *lo, const uint64_t *ok, long n, long lag0, long nlags,
               long penalty, const long *need, long stride, uint64_t *marks, int32_t *out, long cap)
{
    long m0 = n - lag0;                  /* bases that have a partner at the first lag */
    if (m0 <= 0)
        return 0;
    long tested = ((m0 + 63) >> 6) / stride + 1;
    for (long s = 0; s < tested; s++) {
        long j = s * stride;
        uint64_t mask = 0;
        if (64 * j < m0 && ok[j]) {
            uint64_t a_hi = hi[j], a_lo = lo[j], a_ok = ok[j];
            long bit = 64 * j + lag0;
            for (long b = 0; b < nlags; b++, bit++) {
                uint64_t e = ~((a_hi ^ rd(hi, bit)) | (a_lo ^ rd(lo, bit))) & a_ok & rd(ok, bit);
                if (has13(e))
                    mask |= 1ULL << b;
            }
        }
        marks[s] = mask;
    }
    long count = 0;
    long back = stride == 1 ? 2 : 8 * stride;
    for (long b = 0; b < nlags; b++) {
        long lag = lag0 + b;
        long m = n - lag;
        if (m <= 0)
            break;
        long words = (m + 63) >> 6;
        long want = need[b];
        long done = 0;                   /* words walked so far */
        for (long s = 0; s < tested; s++) {
            if (!((marks[s] >> b) & 1))
                continue;
            long j = s * stride;
            if (j < done || j >= words)
                continue;
            long w = j - back;
            if (w < done)
                w = done;
            int active = 0;
            long start = 0, best_end = 0, sum = 0, best = 0, ones = 0, best_ones = 0;
            long run_start = -1;         /* first base of the run of equal bases we are in, or -1 */
            for (; w < words; w++) {
                if (w > j && !active && run_start < 0)
                    break;
                uint64_t x = same(hi, lo, ok, w, lag);
                long base = 64 * w;
                int nbits = 64;
                if (w == words - 1 && (m & 63)) {
                    nbits = (int)(m & 63);
                    x &= (~0ULL) >> (64 - nbits);
                }
                int at = 0;
                while (at < nbits) {
                    uint64_t rest = x >> at;
                    if (rest & 1) {
                        uint64_t inv = ~rest;
                        int r = inv ? __builtin_ctzll(inv) : 64;
                        if (r > nbits - at)
                            r = nbits - at;
                        if (run_start < 0)
                            run_start = base + at;
                        if (!active) {
                            active = 1;
                            start = base + at;
                            sum = best = ones = best_ones = 0;
                        }
                        sum += r;
                        ones += r;
                        if (sum > best) {
                            best = sum;
                            best_end = base + at + r;
                            best_ones = ones;
                        }
                        at += r;
                    } else {
                        int g = rest ? __builtin_ctzll(rest) : 64;
                        if (g > nbits - at)
                            g = nbits - at;
                        if (run_start >= 0) {
                            if (base + at - run_start >= want)
                                PUT(run_start, base + at, lag, -1);
                            run_start = -1;
                        }
                        if (active) {
                            sum -= penalty * (long)g;
                            if (sum <= 0) {
                                if (best_end - start >= want)
                                    PUT(start, best_end, lag, best_end - start - best_ones);
                                active = 0;
                            }
                        }
                        at += g;
                    }
                }
            }
            /* the walk stopped at the end of the sequence, or at a word boundary with nothing open */
            if (run_start >= 0 && m - run_start >= want)
                PUT(run_start, m, lag, -1);
            if (active && best_end - start >= want)
                PUT(start, best_end, lag, best_end - start - best_ones);
            done = w;
        }
    }
    return count;
}

/* The same stretches found the slow way, base by base from a string of bases, for checking the above.
   seq holds one byte per base with 0 to 3 for the four bases and anything else for none. */
long lag_islands_plain(const uint8_t *seq, long n, long lag, long penalty, long need, int32_t *out, long cap)
{
    long m = n - lag, count = 0;
    int active = 0;
    long start = 0, best_end = 0, sum = 0, best = 0, ones = 0, best_ones = 0, run_start = -1;
    for (long i = 0; i <= m; i++) {
        int eq = i < m && seq[i] < 4 && seq[i] == seq[i + lag];
        if (eq) {
            if (run_start < 0)
                run_start = i;
            if (!active) {
                active = 1;
                start = i;
                sum = best = ones = best_ones = 0;
            }
            sum++;
            ones++;
            if (sum > best) {
                best = sum;
                best_end = i + 1;
                best_ones = ones;
            }
            continue;
        }
        if (run_start >= 0) {
            if (i - run_start >= need) {
                if (count < cap) {
                    out[4 * count] = (int32_t)run_start;
                    out[4 * count + 1] = (int32_t)i;
                    out[4 * count + 2] = (int32_t)lag;
                    out[4 * count + 3] = -1;
                }
                count++;
            }
            run_start = -1;
        }
        if (active) {
            sum -= penalty;
            if (sum <= 0 || i == m) {
                if (best_end - start >= need) {
                    if (count < cap) {
                        out[4 * count] = (int32_t)start;
                        out[4 * count + 1] = (int32_t)best_end;
                        out[4 * count + 2] = (int32_t)lag;
                        out[4 * count + 3] = (int32_t)(best_end - start - best_ones);
                    }
                    count++;
                }
                active = 0;
            }
        }
    }
    return count;
}

/* Give every base in first[k]..last[k]-1 the value value[k], for k = 0 .. count-1 in that order, so later ones stand. */
void paint(int32_t *track, long n, const int32_t *first, const int32_t *last, const int32_t *value, long count)
{
    for (long k = 0; k < count; k++) {
        long a = first[k] < 0 ? 0 : first[k];
        long b = last[k] > n ? n : last[k];
        int32_t v = value[k];
        for (long i = a; i < b; i++)
            track[i] = v;
    }
}

/* How many of the bases first..last-1 are the same as the base lag further on (lag may be negative). */
long count_same(const uint8_t *seq, long n, long first, long last, long lag)
{
    long same_ = 0;
    for (long i = first; i < last; i++) {
        long j = i + lag;
        if (j >= 0 && j < n && seq[i] < 4 && seq[i] == seq[j])
            same_++;
    }
    return same_;
}

/* For every base, how far back the same word of k bases last began, or 0 if never or further back than reach.
   table must hold 4^k int32 and is used as scratch. k is at most 15. */
void word_gaps(const uint8_t *seq, long n, int k, long reach, int32_t *table, int32_t *gap)
{
    long size = 1L << (2 * k);
    uint32_t mask = (uint32_t)(size - 1);
    for (long i = 0; i < size; i++)
        table[i] = -1;
    uint32_t code = 0;
    int good = 0;
    for (long i = 0; i < n; i++) {
        gap[i] = 0;
        if (seq[i] < 4) {
            code = ((code << 2) | seq[i]) & mask;
            good++;
        } else {
            good = 0;
        }
        if (good >= k) {
            long at = i - k + 1;
            long before = table[code];
            if (before >= 0 && at - before <= reach)
                gap[at] = (int32_t)(at - before);
            table[code] = (int32_t)at;
        }
    }
}

static int by_value(const void *a, const void *b)
{
    int32_t x = *(const int32_t *)a, y = *(const int32_t *)b;
    return (x > y) - (x < y);
}

/* For each interval first[k]..last[k]-1 of track: the commonest value above zero (the smallest, if several are as
   common), how many bases have it, and how many bases are above zero. scratch holds as many int32 as the longest interval. */
void modes(const int32_t *track, const int64_t *first, const int64_t *last, long count,
           int32_t *mode, int64_t *with_mode, int64_t *above, int32_t *scratch)
{
    for (long k = 0; k < count; k++) {
        long m = 0;
        for (long i = first[k]; i < last[k]; i++)
            if (track[i] > 0)
                scratch[m++] = track[i];
        mode[k] = 0;
        with_mode[k] = 0;
        above[k] = m;
        if (!m)
            continue;
        qsort(scratch, (size_t)m, sizeof(int32_t), by_value);
        long run = 1;
        for (long i = 1; i <= m; i++) {
            if (i < m && scratch[i] == scratch[i - 1]) {
                run++;
                continue;
            }
            if (run > with_mode[k]) {
                with_mode[k] = run;
                mode[k] = scratch[i - 1];
            }
            run = 1;
        }
    }
}
