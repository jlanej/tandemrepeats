/* The two inner loops of scripts/tandem.py, in C.
 *
 * tandem.py compiles this file the first time it runs and loads it with
 * ctypes. Each function here gives exactly the result of the Python function
 * of the same name in tandem.py, which stays as the reference and is what
 * runs when no C compiler is at hand.
 *
 *   cc -O3 -shared -fPIC -o tandem_core.so tandem_core.c
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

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

/* Best local alignment of text to pat written end to end (wraparound).
 *
 * Columns come back in out_i, out_j, out_op, first column first:
 * 'M' text base i against unit base j, 'I' text base i extra after unit base
 * j, 'D' unit base j with no text base (i is then -1). The return value is
 * the number of columns, 0 if nothing scores above zero, -1 if memory ran
 * out, -2 if the three arrays (cap long) are too short.
 */
long wrap_align(const unsigned char *text, long n, const unsigned char *pat, long m,
                int match, int mismatch, int g, int anchor_end,
                int32_t *out_i, int32_t *out_j, unsigned char *out_op, long cap, int *out_score)
{
    *out_score = 0;
    if (n <= 0 || m <= 0)
        return 0;
    int32_t *rows = malloc((size_t)(n + 1) * (size_t)m * sizeof(int32_t));
    int32_t *hit = malloc((size_t)5 * (size_t)m * sizeof(int32_t));
    if (!rows || !hit) {
        free(rows);
        free(hit);
        return -1;
    }
    for (int c = 0; c < 5; c++)
        for (long j = 0; j < m; j++)
            hit[c * m + j] = (c < 4 && base_code(pat[j]) == c) ? match : mismatch;
    memset(rows, 0, (size_t)m * sizeof(int32_t));
    const int32_t floor_ = -g;
    int32_t best = 0;
    long bi = -1;
    for (long i = 0; i < n; i++) {
        const int32_t *prev = rows + i * m;
        int32_t *cur = rows + (i + 1) * m;
        const int32_t *s = hit + base_code(text[i]) * m;
        int32_t v = prev[m - 1] + s[0];
        int32_t u = prev[0] + g;
        if (u > v) v = u;
        cur[0] = v > 0 ? v : 0;
        for (long j = 1; j < m; j++) {
            v = prev[j - 1] + s[j];
            u = prev[j] + g;
            if (u > v) v = u;
            cur[j] = v > 0 ? v : 0;
        }
        int32_t top = cur[0];
        long j0 = 0;
        for (long j = 1; j < m; j++)
            if (cur[j] > top) {
                top = cur[j];
                j0 = j;
            }
        if (top > floor_) {
            /* a unit base may be skipped, and the skip can run round the end of the unit */
            int32_t h = top;
            for (long j = j0 + 1; j < m; j++) {
                h += g;
                if (cur[j] > h) h = cur[j]; else cur[j] = h;
            }
            for (long j = 0; j < j0; j++) {
                h += g;
                if (cur[j] > h) h = cur[j]; else cur[j] = h;
            }
        }
        if (top > best) {
            best = top;
            bi = i;
        }
    }
    if (anchor_end) {
        bi = n - 1;
        const int32_t *last = rows + n * m;
        best = last[0];
        for (long j = 1; j < m; j++)
            if (last[j] > best) best = last[j];
    }
    if (best <= 0) {
        free(rows);
        free(hit);
        return 0;
    }
    long i = bi, j = 0;
    {
        const int32_t *r = rows + (bi + 1) * m;
        while (r[j] != best) j++;
    }
    long count = 0;
    long status = 0;
    for (;;) {
        int32_t h = rows[(i + 1) * m + j];
        if (h == 0)
            break;
        if (count >= cap) {
            status = -2;
            break;
        }
        long jp = j ? j - 1 : m - 1;
        if (h == rows[i * m + jp] + hit[base_code(text[i]) * m + j]) {
            out_i[count] = (int32_t)i; out_j[count] = (int32_t)j; out_op[count] = 'M';
            i--;
            j = jp;
        } else if (h == rows[i * m + j] + g) {
            out_i[count] = (int32_t)i; out_j[count] = (int32_t)j; out_op[count] = 'I';
            i--;
        } else if (h == rows[(i + 1) * m + jp] + g) {
            out_i[count] = -1; out_j[count] = (int32_t)j; out_op[count] = 'D';
            j = jp;
        } else {
            status = -3;           /* cannot happen: every cell comes from one of the three */
            break;
        }
        count++;
    }
    free(rows);
    free(hit);
    if (status)
        return status;
    for (long a = 0, b = count - 1; a < b; a++, b--) {
        int32_t t = out_i[a]; out_i[a] = out_i[b]; out_i[b] = t;
        t = out_j[a]; out_j[a] = out_j[b]; out_j[b] = t;
        unsigned char o = out_op[a]; out_op[a] = out_op[b]; out_op[b] = o;
    }
    *out_score = best;
    return count;
}

/* Start of the longest stretch in lo..hi that matches itself d further on exactly. */
long longest_exact(const unsigned char *seq, long n, long lo, long hi, long d)
{
    long best = 0, run = 0, at = lo;
    long stop = hi < n - d ? hi : n - d;
    for (long i = lo; i < stop; i++) {
        if (seq[i] == seq[i + d]) {
            run++;
            if (run > best) {
                best = run;
                at = i - run + 1;
            }
        } else {
            run = 0;
        }
    }
    return at;
}
