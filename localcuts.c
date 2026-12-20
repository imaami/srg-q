/* All complete bipartite targets, up to 64 vertices. No balance assumption.
 * The predecessor and successor tests do wrap at the end of the word. */
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#ifdef __BMI2__
#include <immintrin.h>
#endif

struct census {
    unsigned size;
    uint64_t full;
    uint64_t nodes;
    uint64_t survivors;
    uint64_t bipermutive;
};

static uint64_t bit(unsigned i)
{
    return UINT64_C(1) << i;
}

/* Given windows at i, collect all possible windows at i+1. */
static uint64_t forward(uint64_t row, unsigned half)
{
    uint64_t x = (row | (row >> 1)) & UINT64_C(0x5555555555555555);
#ifdef __BMI2__
    x = _pext_u64(x, UINT64_C(0x5555555555555555));
#else
    x = (x | (x >> 1)) & UINT64_C(0x3333333333333333);
    x = (x | (x >> 2)) & UINT64_C(0x0f0f0f0f0f0f0f0f);
    x = (x | (x >> 4)) & UINT64_C(0x00ff00ff00ff00ff);
    x = (x | (x >> 8)) & UINT64_C(0x0000ffff0000ffff);
    x = (x | (x >> 16)) & UINT64_C(0x00000000ffffffff);
#endif
    return x | (x << half);
}

/* Given windows at i, collect all possible windows at i-1. */
static uint64_t backward(uint64_t row, unsigned half)
{
    uint64_t x = (row | (row >> half)) & (bit(half)-1);
#ifdef __BMI2__
    x = _pdep_u64(x, UINT64_C(0x5555555555555555));
#else
    x = (x | (x << 16)) & UINT64_C(0x0000ffff0000ffff);
    x = (x | (x << 8)) & UINT64_C(0x00ff00ff00ff00ff);
    x = (x | (x << 4)) & UINT64_C(0x0f0f0f0f0f0f0f0f);
    x = (x | (x << 2)) & UINT64_C(0x3333333333333333);
    x = (x | (x << 1)) & UINT64_C(0x5555555555555555);
#endif
    return x*3;
}

static bool possible(uint64_t *row, const uint64_t *required, unsigned i, uint64_t mask)
{
    row[i] &= mask;
    if (!row[i])
        return false;
    for (uint64_t t = required[i] & ~row[i]; t; t &= t-1)
        if (!(row[__builtin_ctzll(t)] & bit(i)))
            return false;
    return true;
}

/* An unknown label can still be on either side. Require only crossing
 * pairs whose endpoints are already assigned. A failed test therefore
 * excludes every completion of this node. */
static bool passes(const struct census *s, uint64_t zero, uint64_t one)
{
    unsigned n = s->size, half = n/2;
    uint64_t row[64], required[64];
    for (unsigned i = 0; i < n; ++i) {
        uint64_t b = bit(i);
        if (zero & b) {
            row[i] = s->full ^ zero;
            required[i] = one;
        } else if (one & b) {
            row[i] = s->full ^ one;
            required[i] = zero;
        } else {
            row[i] = s->full ^ b;
            required[i] = 0;
        }
    }
    for (unsigned i = 0; i < n; ++i)
        if (!possible(row, required, i, forward(row[(i+n-1)%n], half)))
            return false;
    for (unsigned i = n; i-- > 0;)
        if (!possible(row, required, i, backward(row[(i+1)%n], half)))
            return false;
    return true;
}

static void search(struct census *s, uint64_t zero, uint64_t one, unsigned depth)
{
    ++s->nodes;
    if (!passes(s, zero, one))
        return;
    if (depth == s->size) {
        ++s->survivors;
        if (forward(zero, s->size/2) == s->full &&
            backward(zero, s->size/2) == s->full &&
            forward(one, s->size/2) == s->full &&
            backward(one, s->size/2) == s->full)
            ++s->bipermutive;
        else
            printf("  exceptional mask 0x%" PRIx64 "\n", one);
        return;
    }
    /* Try each quartet 2t, 2t+1, 2t+N/2, 2t+N/2+1 in that order. */
    unsigned i = 2*(depth/4) + depth%2 + (depth/2%2)*(s->size/2);
    search(s, zero | bit(i), one, depth+1);
    search(s, zero, one | bit(i), depth+1);
}

int main(void)
{
    for (unsigned n = 4; n <= 64; n *= 2) {
        struct census s = {.size = n, .full = UINT64_MAX >> (64-n)};
        search(&s, 1, 0, 1);
        printf("N=%u nodes=%" PRIu64 " survivors=%" PRIu64 " bipermutive=%" PRIu64 "\n",
               n, s.nodes, s.survivors, s.bipermutive);
    }
    return fflush(stdout) || ferror(stdout) ? 1 : 0;
}
