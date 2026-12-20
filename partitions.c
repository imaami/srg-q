/* Complete bipartite covers in both directions.  Label x has color
 * x_low XOR x_high XOR g[middle(x)].  For each seed of n-1 bits the
 * requirement that windows cross the cut fixes every subsequent bit.
 * The transition is invertible: all crossing arcs appear iff every
 * seed returns to itself after one lap. */
#include "cli.h"

#include <getopt.h>
#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { max_order = 12, max_size = 1 << max_order, lanes = 64, batches = 4096 };

static void usage(FILE *out)
{
    fputs("Usage: partitions [-n ORDER] [-s] [-j JOBS] [-b BEGIN] [-e END]\n"
          "  -n, --order N         window width, 3..8 (default 6)\n"
          "  -s, --single-changes  flip one Pascal-table bit at a time (3..12)\n"
          "  -b, --begin INDEX     first candidate index, default 0\n"
          "  -e, --end INDEX       exclusive stop, default entire search\n"
          "  -j, --jobs N          workers, default available CPUs\n"
          "  -h, --help            show this help\n"
          "Print successful tables as hex g = 2*INDEX, or decimal bit indices\n"
          "for -s. Full order 7 has 2^31 candidates, order 8 has 2^63.\n",
          out);
}

/* Filter 64 independent tables by following state zero through one lap.
 * The loop over lanes auto-vectorizes on CPUs with variable SIMD shifts.
 * Orders through 7 fit entirely in 32-bit lanes. At order 8 select the
 * half of each table carrying the requested bit. */
static uint64_t seed_zero(unsigned size, uint64_t first)
{
    _Alignas(64) uint32_t v[lanes] = {0};
    const uint32_t top = size / 4;

    for (unsigned i = 0; i < size; i++) {
        unsigned bit = (i >> 1) & (top - 1);
        unsigned flip = 1 ^ (i & 1) ^ (i >= size / 2);
        for (unsigned j = 0; j < lanes; j++) {
            uint64_t g = 2 * (first + j);
            uint32_t tail = v[j] >> 1;
            uint32_t input = (uint32_t)g;
            uint32_t lookup = input;
            if (top > 32) {
                uint32_t upper = (uint32_t)(g >> 32);
                if (bit >= 32)
                    input = upper;
                if (tail >= 32)
                    lookup = upper;
            }
            uint32_t color = flip ^ (input >> (bit & 31));
            uint32_t high = (color ^ v[j] ^ (lookup >> (tail & 31))) & 1;
            v[j] = tail | high * top;
        }
    }

    uint64_t mask = 0;
    for (unsigned j = 0; j < lanes; j++)
        if (!v[j])
            mask |= UINT64_C(1) << j;
    return mask;
}

/* Store the color of each state in the top bit of its successor.  The
 * upper half of the label space has complementary colors. */
static bool closes(unsigned size, const uint64_t *table)
{
    uint16_t next[max_size / 2];
    const unsigned half = size / 2;
    const unsigned top = size / 4;

    for (unsigned t = 0; t < top; t++) {
        unsigned color = (unsigned)(table[t / 64] >> (t % 64)) & 1;
        next[2*t] = (uint16_t)(t | color * top);
        next[2*t + 1] = (uint16_t)(next[2*t] ^ top);
    }

    for (unsigned seed = 0; seed < half; seed++) {
        unsigned v = seed;
        for (unsigned i = 0; i < half; i++)
            v = next[v] ^ (next[i] & top) ^ top;
        for (unsigned i = 0; i < half; i++)
            v = next[v] ^ (next[i] & top);
        if (v != seed)
            return false;
    }
    return true;
}

/* Each worker owns a contiguous interval and its entire result bitmap.
 * The size and alignment keep even the boundary cache lines private.
 * Only the coordinator reads results, after parallel() has joined. */
struct worker {
    _Alignas(64) uint64_t begin;
    unsigned order, length;
    bool single;
    uint64_t hits[batches];
};

static void single_changes(struct worker *w)
{
    unsigned size = 1u << w->order;
    unsigned pascal = 0;
    for (unsigned j = 0; j < w->order; j++)
        if ((j & (w->order - 1)) == j)
            pascal |= 1u << j;

    uint64_t table[max_size / 4 / lanes] = {0};
    for (unsigned t = 0; t < size / 4; t++)
        if (__builtin_parity(pascal & (2*t)))
            table[t / lanes] |= UINT64_C(1) << (t % lanes);

    memset(w->hits, 0, (w->length + lanes - 1) / lanes * sizeof *w->hits);
    for (unsigned i = 0; i < w->length; i++) {
        unsigned t = (unsigned)w->begin + i;
        uint64_t bit = UINT64_C(1) << (t % lanes);
        table[t / lanes] ^= bit;
        if (closes(size, table))
            w->hits[i / lanes] |= UINT64_C(1) << (i % lanes);
        table[t / lanes] ^= bit;
    }
}

static uint64_t search_batch(unsigned n, uint64_t first, unsigned count)
{
    uint64_t candidates = UINT64_MAX >> (lanes - count);
    candidates &= seed_zero(1u << n, first);
    uint64_t hits = 0;
    while (candidates) {
        unsigned j = (unsigned)__builtin_ctzll(candidates);
        candidates &= candidates - 1;
        uint64_t g = 2 * (first + j);
        if (closes(1u << n, &g))
            hits |= UINT64_C(1) << j;
    }
    return hits;
}

static void run(void *context, unsigned id, unsigned count)
{
    (void)count;
    struct worker *w = (struct worker *)context + id;
    if (w->single) {
        single_changes(w);
        return;
    }
    for (unsigned i = 0; i < w->length; i += lanes) {
        unsigned left = w->length - i;
        w->hits[i / lanes] = search_batch(w->order, w->begin + i,
                                          left < lanes ? left : lanes);
    }
}

static void report(const struct worker *w)
{
    for (unsigned i = 0; i < w->length; i += lanes) {
        uint64_t hits = w->hits[i / lanes];
        while (hits) {
            uint64_t index = w->begin + i + (unsigned)__builtin_ctzll(hits);
            hits &= hits - 1;
            if (w->single)
                printf("%" PRIu64 "\n", index);
            else
                printf("0x%" PRIx64 "\n", 2 * index);
        }
    }
}

static int search(unsigned n, bool single, uint64_t begin, uint64_t end,
                  unsigned requested)
{
    if (begin == end)
        return EXIT_SUCCESS;
    uint64_t units = single ? end - begin : (end - begin + lanes - 1) / lanes;
    unsigned jobs = job_count(requested, units > 65535 ? 65535 : (unsigned)units);
    struct worker *workers = aligned_alloc(_Alignof(struct worker),
                                           sizeof *workers * jobs);
    if (!workers) {
        perror("allocating workers");
        return EXIT_FAILURE;
    }
    /* Bound memory even for the 2^63 candidate space. The outer loop
     * only hands out fresh ranges after all prior readers have joined. */
    const uint64_t span = (uint64_t)batches * lanes * jobs;
    int status = EXIT_SUCCESS;
    while (begin < end) {
        uint64_t length = end - begin < span ? end - begin : span;
        for (unsigned j = 0; j < jobs; j++) {
            struct worker *w = &workers[j];
            uint64_t offset = length * j / jobs;
            w->begin = begin + offset;
            w->length = (unsigned)(length * (j + 1) / jobs - offset);
            w->order = n;
            w->single = single;
        }
        int error = parallel(jobs, run, workers);
        if (error) {
            fprintf(stderr, "parallel search failed: %s\n", strerror(error));
            status = EXIT_FAILURE;
            break;
        }
        for (unsigned j = 0; j < jobs; j++)
            report(&workers[j]);
        if (ferror(stdout)) {
            status = EXIT_FAILURE;
            break;
        }
        begin += length;
    }
    free(workers);
    return status;
}

int main(int argc, char **argv)
{
    const struct option options[] = {
        {"jobs", required_argument, NULL, 'j'},
        {"order", required_argument, NULL, 'n'},
        {"single-changes", no_argument, NULL, 's'},
        {"begin", required_argument, NULL, 'b'},
        {"end", required_argument, NULL, 'e'},
        {"help", no_argument, NULL, 'h'},
        {0}
    };
    unsigned n = 6, jobs = 0;
    bool single = false;
    uint64_t begin = 0, end = UINT64_MAX;
    int opt;
    while ((opt = getopt_long(argc, argv, "j:n:sb:e:h", options, NULL)) != -1) {
        switch (opt) {
        case 'j': jobs = (unsigned)number(optarg, 0, 4096, "jobs"); break;
        case 'n': n = (unsigned)number(optarg, 3, max_order, "order"); break;
        case 's': single = true; break;
        case 'b': begin = number(optarg, 0, UINT64_C(1) << 63, "begin"); break;
        case 'e': end = number(optarg, 0, UINT64_C(1) << 63, "end"); break;
        case 'h': usage(stdout); return 0;
        default: return 2;
        }
    }
    if (optind != argc || (!single && n > 8)) {
        usage(stderr);
        return 2;
    }
    unsigned bits = 1u << (n - 2);
    uint64_t limit = single ? bits : UINT64_C(1) << (bits - 1);
    if (end == UINT64_MAX)
        end = limit;
    if (begin > end || end > limit) {
        fprintf(stderr, "Expected 0 <= begin <= end <= %" PRIu64 "\n", limit);
        return 2;
    }
    int status = search(n, single, begin, end, jobs);
    return fflush(stdout) || ferror(stdout) ? EXIT_FAILURE : status;
}
