/* Generate an order-32785 candidate. The companion verifier family.py
 * proves the contact and coverage conditions without trusting this search.
 * This is a deterministic serial local search on 32768 packed bits. */
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

enum { r = 16, Q = 1u << (r-1), P = 2*Q, i = Q/4, j = Q-3*(r-4) };

struct row {
    uint16_t masks[12];
    unsigned count;
};

struct search {
    uint64_t z[Q/64], fixed[Q/64], random;
    unsigned pulse, tail;
    struct row rows[P];
};

static uint64_t next_bits(struct search *s)
{
    uint64_t x = s->random;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    return s->random = x;
}

static unsigned unit(unsigned anchor, unsigned t)
{
    unsigned gap = (t-anchor) & (P-1);
    return gap == 0 || (gap > Q && !(gap & (r-1)));
}

static unsigned correction(const struct search *s, unsigned t, unsigned h)
{
    if (t < Q)
        return 0;
    unsigned forcing = (t & r) ? (1 ^ h ^ (t & 1)) : 0;
    return forcing ^ ((s->tail >> (t & (r-1))) & 1);
}

static unsigned delta(const struct search *s, unsigned t)
{
    return unit(s->pulse, t) ^ unit(s->pulse+1, t);
}

static void fix(struct search *s, unsigned t, unsigned bit)
{
    uint64_t mask = UINT64_C(1) << (t%64);
    s->fixed[t/64] |= mask;
    s->z[t/64] = (s->z[t/64] & ~mask) | ((uint64_t)bit << (t%64));
}

static unsigned read_bit(const struct search *s, unsigned t)
{
    return (unsigned)(s->z[t/64] >> (t%64)) & 1;
}

static void anchor(struct search *s, unsigned a, unsigned h)
{
    unsigned low = ((h ? 1u : 3u)*P) + s->pulse;
    for (unsigned k = 1; k < r+2; ++k)
        fix(s, a+k, ((low >> k) & 1) ^ (h ? 0 : delta(s, a+k)));
    unsigned top = a+Q+r-1;
    unsigned bit = read_bit(s, a+r-1) ^ correction(s, top, h) ^ (h ? 0 : delta(s, top));
    if (bit != 1-h)
        s->tail ^= 1u << (top % r);
    fix(s, a, (1-h) ^ correction(s, a+Q, h) ^ (h ? 0 : delta(s, a+Q)));
}

static void make_rows(struct search *s)
{
    for (unsigned a = 0; a < P; ++a) {
        struct row *row = &s->rows[a];
        for (unsigned h = 0; h < 2; ++h) {
            for (unsigned d = 0; d < 2; ++d) {
                for (unsigned v = 0; v < 3; ++v) {
                    unsigned mask = 0;
                    for (unsigned k = 0; k < r; ++k) {
                        unsigned t = (a+k) % P;
                        unsigned b = correction(s, t, h) ^ (d & delta(s, t));
                        if (v)
                            b ^= unit(v == 1 ? i : j, t);
                        mask |= b << k;
                    }
                    unsigned z = 0;
                    while (z < row->count && row->masks[z] != mask)
                        ++z;
                    if (z == row->count)
                        row->masks[row->count++] = (uint16_t)mask;
                }
            }
        }
    }
}

static unsigned window(const struct search *s, unsigned a)
{
    unsigned limb = (a%Q)/64, shift = a%64;
    uint64_t x = s->z[limb] >> shift;
    if (shift > 64-r)
        x |= s->z[(limb+1) % (Q/64)] << (64-shift);
    return (unsigned)x & (P-1);
}

static bool contains(const struct search *s, unsigned a, unsigned b)
{
    const struct row *row = &s->rows[a];
    unsigned mask = window(s, a) ^ b;
    for (unsigned k = 0; k < row->count; ++k)
        if (row->masks[k] == mask)
            return true;
    return false;
}

static bool repair(struct search *s, unsigned a, unsigned b)
{
    unsigned offset = (unsigned)next_bits(s) % (2*r);
    for (unsigned k = 0; k < 2*r; ++k) {
        unsigned u = (offset + k) % (2*r);
        unsigned t = ((u < r ? a : b) + u%r) % Q;
        uint64_t mask = UINT64_C(1) << (t%64);
        if (!(s->fixed[t/64] & mask)) {
            s->z[t/64] ^= mask;
            return true;
        }
    }
    return false;
}

static bool solve(struct search *s)
{
    for (unsigned k = 0; k < Q/64; ++k)
        s->z[k] = next_bits(s);
    anchor(s, i, 0);
    anchor(s, j, 1);
    make_rows(s);
    for (unsigned sweep = 0; sweep < 128; ++sweep) {
        bool changed = false;
        for (unsigned a = 0; a < P; ++a) {
            const struct row *row = &s->rows[a];
            unsigned x = window(s, a);
            for (unsigned k = 0; k < row->count; ++k) {
                unsigned b = x ^ row->masks[k];
                if (b >= a && contains(s, b, a)) {
                    if (!repair(s, a, b))
                        return false;
                    changed = true;
                    break;
                }
            }
        }
        if (!changed)
            return true;
    }
    return false;
}

int main(void)
{
    for (unsigned attempt = 0; attempt < 64; ++attempt) {
        struct search *s = calloc(1, sizeof *s);
        if (!s)
            return 2;
        s->random = UINT64_C(0x38f8b156dd1a45c3) + attempt;
        s->pulse = 3*Q/8 + ((unsigned)next_bits(s) & (Q/8-2));
        if (solve(s)) {
            printf("%u 0x%04x", s->pulse, s->tail ^ (unsigned)(s->z[0] & (P-1)));
            for (unsigned k = Q/64; k-- > 0;)
                printf("%016" PRIx64, s->z[k]);
            putchar('\n');
            free(s);
            return fflush(stdout) || ferror(stdout) ? 2 : 0;
        }
        free(s);
    }
    fputs("No candidate found.\n", stderr);
    return 1;
}
