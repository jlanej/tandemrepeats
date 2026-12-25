/* How alike two repeat units are: the inner loop of scripts/map/alike.py, in C.
 *
 * fit() lays the whole of text along pat written end to end, starting on any
 * base of pat, in the way that costs least. A base of text against a
 * different base of pat costs 1. A base of text with no partner, or a base of
 * pat that is skipped, costs GAP (2): it moves every base after it out of
 * step. Among the ways that cost least it takes the one in which most bases
 * of text match. It does this for pat and for its reverse complement and
 * keeps the strand on which more bases match.
 *
 * It returns the number of text bases that match and puts the cost in *cost,
 * or returns -1 if the two are too long for its 32-bit cells or memory ran
 * out. alike.py compiles this file the first time it is
 * needed and has the same function in plain Python, which is the reference.
 *
 *   cc -O3 -shared -fPIC -o alike.so alike.c
 */
#include <stdint.h>
#include <stdlib.h>

#define GAP 2

static int base_code(unsigned char c)
{
    switch (c) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default:  return 4;        /* anything else matches nothing, itself included */
    }
}

/* One strand. A cell holds cost * w - matches, so the smallest cell is the least cost and, at that cost, the most matches. */
static int32_t one_strand(const unsigned char *text, long n, const unsigned char *pat, long m, int32_t w,
                          int32_t *prev, int32_t *cur)
{
    for (long j = 0; j < m; j++)
        prev[j] = 0;                                   /* before any text base: free to stand anywhere in pat */
    for (long i = 0; i < n; i++) {
        const int t = base_code(text[i]);
        /* text base i against pat base j (coming from j - 1, round the end), or text base i with no partner */
        {
            int32_t d = prev[m - 1] + ((t < 4 && t == base_code(pat[0])) ? -1 : w);
            int32_t u = prev[0] + GAP * w;
            cur[0] = d < u ? d : u;
        }
        for (long j = 1; j < m; j++) {
            int32_t d = prev[j - 1] + ((t < 4 && t == base_code(pat[j])) ? -1 : w);
            int32_t u = prev[j] + GAP * w;
            cur[j] = d < u ? d : u;
        }
        /* pat base j skipped: once along the row, then round the end for as long as it still helps */
        for (long j = 1; j < m; j++)
            if (cur[j - 1] + GAP * w < cur[j])
                cur[j] = cur[j - 1] + GAP * w;
        if (cur[m - 1] + GAP * w < cur[0]) {
            cur[0] = cur[m - 1] + GAP * w;
            for (long j = 1; j < m && cur[j - 1] + GAP * w < cur[j]; j++)
                cur[j] = cur[j - 1] + GAP * w;
        }
        int32_t *swap = prev;
        prev = cur;
        cur = swap;
    }
    int32_t best = prev[0];
    for (long j = 1; j < m; j++)
        if (prev[j] < best)
            best = prev[j];
    return best;
}

long fit(const unsigned char *text, long n, const unsigned char *pat, long m, long *cost)
{
    *cost = 0;
    if (n <= 0 || m <= 0)
        return 0;
    if ((double)GAP * (double)(n + m + 2) * (double)(n + 1) > 2.0e9)
        return -1;
    const int32_t w = (int32_t)(n + 1);
    int32_t *rows = malloc((size_t)2 * (size_t)m * sizeof(int32_t));
    unsigned char *other = malloc((size_t)m);
    if (!rows || !other) {
        free(rows);
        free(other);
        return -1;
    }
    for (long j = 0; j < m; j++) {                     /* the other strand of pat */
        const unsigned char c = pat[m - 1 - j];
        other[j] = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : 'N';
    }
    long best_matches = -1, best_cost = 0;
    for (int strand = 0; strand < 2; strand++) {
        const int32_t k = one_strand(text, n, strand ? other : pat, m, w, rows, rows + m);
        const long c = ((long)k + n) / w;              /* k = cost * w - matches, and matches <= n < w */
        const long same = c * w - k;
        if (same > best_matches || (same == best_matches && c < best_cost)) {
            best_matches = same;
            best_cost = c;
        }
    }
    free(rows);
    free(other);
    *cost = best_cost;
    return best_matches;
}
