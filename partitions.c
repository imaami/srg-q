/* Complete bipartite covers.  Label x has color
 * x_low XOR x_high XOR g[middle(x)].  For each seed of n-1 bits the
 * requirement that windows cross the cut fixes every subsequent bit.
 * The transition is invertible: all crossing arcs appear iff every
 * seed returns to itself after one lap. In undirected mode both
 * orientations of a pair may not belong to nonclosing seeds. */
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
    fputs("Usage: partitions [-n ORDER] [-s | -k K] [-u] [-j JOBS] [-b BEGIN] [-e END]\n"
          "  -n, --order N         window width, 3..8 (default 6)\n"
          "  -u, --undirected      require one or both orientations of each pair\n"
          "  -s, --single-changes  shorthand for -k 1\n"
          "  -k, --changes K       flip K bits of the Pascal table (order 3..12)\n"
          "  -b, --begin INDEX     first candidate index, default 0\n"
          "  -e, --end INDEX       exclusive stop, default entire search\n"
          "  -j, --jobs N          workers, default available CPUs\n"
          "  -h, --help            show this help\n"
          "Default output is hex g = 2*INDEX. Under -k the indices rank sorted\n"
          "K-tuples lexicographically, and the output lists decimal bit positions.\n"
          "Candidates include bit 0. No color normalization is applied with -k.\n",
          out);
}

/* Filter 64 independent tables by following state one through one lap.
 * The edge 0--1 is mandatory. The unique proposal 0->1 forces 1->0,
 * so seed one must close even for an undirected cover.
 * The loop over lanes auto-vectorizes on CPUs with variable SIMD shifts.
 * Orders through 7 fit entirely in 32-bit lanes. At order 8 select the
 * half of each table carrying the requested bit. */
static uint64_t seed_one(unsigned size, uint64_t first)
{
    _Alignas(64) uint32_t v[lanes];
    for (unsigned j = 0; j < lanes; j++)
        v[j] = 1;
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
        if (v[j] == 1)
            mask |= UINT64_C(1) << j;
    return mask;
}

/* The array missing stores proposals from nonclosing seeds only.
 * A reverse proposal there would leave an uncovered crossing pair.
 * Every crossing arrow has just one owner, since all steps permute
 * the state space. A nonclosing seed cannot supply any of its arrows. */
static bool undirected(unsigned size, const uint16_t *next, uint64_t *missing)
{
    const unsigned half = size / 2, top = size / 4;
    const unsigned stride = (size + 63) / 64;
    uint16_t row[max_size];
    memset(missing, 0, size * stride * sizeof *missing);
    for (unsigned seed = 0; seed < half; seed++) {
        unsigned v = seed;
        for (unsigned i = 0; i < size; i++) {
            unsigned high = (next[i % half] & top) ^ (i < half ? top : 0);
            unsigned u = next[v] ^ high;
            row[i] = (uint16_t)(2*u + (v & 1));
            v = u;
        }
        if (v == seed)
            continue;
        for (unsigned i = 0; i < size; i++) {
            unsigned j = row[i];
            if (missing[j * stride + i/64] & (UINT64_C(1) << (i%64)))
                return false;
            missing[i * stride + j/64] |= UINT64_C(1) << (j%64);
        }
    }
    return true;
}

/* Store the color of each state in the top bit of its successor.  The
 * upper half of the label space has complementary colors. */
static bool covers(unsigned size, const uint64_t *table, uint64_t *missing)
{
    uint16_t next[max_size / 2];
    const unsigned half = size / 2;
    const unsigned top = size / 4;

    for (unsigned t = 0; t < top; t++) {
        unsigned color = (unsigned)(table[t / 64] >> (t % 64)) & 1;
        next[2*t] = (uint16_t)(t | color * top);
        next[2*t + 1] = (uint16_t)(next[2*t] ^ top);
    }

    if (missing)
        return undirected(size, next, missing);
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
    unsigned changes;
    uint64_t *missing;
    uint64_t hits[batches];
};

/* A value exceeding the supported 63-bit index range is a sentinel.
 * After reducing the multiplier, the remaining divisor divides value. */
static uint64_t choose(unsigned n, unsigned k)
{
    if (k > n - k)
        k = n - k;
    uint64_t value = 1;
    for (unsigned j = 1; j <= k; j++) {
        unsigned a = n-k+j, b = j;
        while (b) {
            unsigned rem = a % b;
            a = b;
            b = rem;
        }
        value /= j / a;
        unsigned factor = (n-k+j) / a;
        if (value > (UINT64_C(1) << 63) / factor)
            return UINT64_MAX;
        value *= factor;
    }
    return value;
}

/* Rank combinations by ordinary lexicographic order of their bit lists.
 * Unranking is needed only at worker boundaries and when printing hits. */
static void unrank(unsigned *list, unsigned n, unsigned k, uint64_t rank)
{
    for (unsigned j = 0, bit = 0; j < k; j++, bit++) {
        while (rank) {
            uint64_t block = choose(n-bit-1, k-j-1);
            if (rank < block)
                break;
            rank -= block;
            bit++;
        }
        list[j] = bit;
    }
}

/* Advance to the next combination, toggling just the changed suffix. */
static void advance(unsigned *list, unsigned n, unsigned k, uint64_t *table)
{
    unsigned j = k;
    do {
        --j;
        table[list[j]/64] ^= UINT64_C(1) << (list[j]%64);
    } while (list[j] == n-k+j);
    for (unsigned bit = list[j]+1; j < k; ++j, ++bit) {
        list[j] = bit;
        table[bit/64] ^= UINT64_C(1) << (bit%64);
    }
}

static void changed_tables(struct worker *w)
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
    unsigned list[max_size / 4];
    unrank(list, size/4, w->changes, w->begin);
    for (unsigned j = 0; j < w->changes; j++)
        table[list[j]/64] ^= UINT64_C(1) << (list[j]%64);
    for (unsigned i = 0; i < w->length; i++) {
        if (i)
            advance(list, size/4, w->changes, table);
        if (covers(size, table, w->missing))
            w->hits[i / lanes] |= UINT64_C(1) << (i % lanes);
    }
}

static uint64_t search_batch(unsigned n, uint64_t first, unsigned count,
                             uint64_t *missing)
{
    uint64_t candidates = UINT64_MAX >> (lanes - count);
    candidates &= seed_one(1u << n, first);
    uint64_t hits = 0;
    while (candidates) {
        unsigned j = (unsigned)__builtin_ctzll(candidates);
        candidates &= candidates - 1;
        uint64_t g = 2 * (first + j);
        if (covers(1u << n, &g, missing))
            hits |= UINT64_C(1) << j;
    }
    return hits;
}

static void run(void *context, unsigned id, unsigned count)
{
    (void)count;
    struct worker *w = (struct worker *)context + id;
    if (w->changes) {
        changed_tables(w);
        return;
    }
    for (unsigned i = 0; i < w->length; i += lanes) {
        unsigned left = w->length - i;
        w->hits[i / lanes] = search_batch(w->order, w->begin + i,
                                          left < lanes ? left : lanes, w->missing);
    }
}

static void report(const struct worker *w)
{
    for (unsigned i = 0; i < w->length; i += lanes) {
        uint64_t hits = w->hits[i / lanes];
        while (hits) {
            uint64_t index = w->begin + i + (unsigned)__builtin_ctzll(hits);
            hits &= hits - 1;
            if (w->changes) {
                unsigned list[max_size / 4];
                unrank(list, 1u << (w->order-2), w->changes, index);
                for (unsigned j = 0; j < w->changes; j++)
                    printf("%u%c", list[j], j+1 == w->changes ? '\n' : ' ');
            } else {
                printf("0x%" PRIx64 "\n", 2 * index);
            }
        }
    }
}

static int search(unsigned n, unsigned changes, bool simple, uint64_t begin, uint64_t end,
                  unsigned requested)
{
    if (begin == end)
        return EXIT_SUCCESS;
    uint64_t units = changes ? end - begin : (end - begin + lanes - 1) / lanes;
    unsigned jobs = job_count(requested, units > 65535 ? 65535 : (unsigned)units);
    struct worker *workers = aligned_alloc(_Alignof(struct worker),
                                           sizeof *workers * jobs);
    if (!workers) {
        perror("allocating workers");
        return EXIT_FAILURE;
    }
    const size_t size = 1u << n;
    size_t stride = size * ((size + 63) / 64);
    uint64_t *scratch = simple ? aligned_alloc(64, jobs * stride * sizeof *scratch) : NULL;
    if (simple && !scratch) {
        perror("allocating mask rows");
        free(workers);
        return EXIT_FAILURE;
    }
    for (unsigned j = 0; j < jobs; j++)
        workers[j].missing = scratch ? scratch + j * stride : NULL;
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
            w->changes = changes;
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
    free(scratch);
    free(workers);
    return status;
}

int main(int argc, char **argv)
{
    const struct option options[] = {
        {"jobs", required_argument, NULL, 'j'},
        {"order", required_argument, NULL, 'n'},
        {"undirected", no_argument, NULL, 'u'},
        {"changes", required_argument, NULL, 'k'},
        {"single-changes", no_argument, NULL, 's'},
        {"begin", required_argument, NULL, 'b'},
        {"end", required_argument, NULL, 'e'},
        {"help", no_argument, NULL, 'h'},
        {0}
    };
    unsigned n = 6, jobs = 0;
    unsigned changes = 0;
    bool simple = false;
    uint64_t begin = 0, end = UINT64_MAX;
    int opt;
    while ((opt = getopt_long(argc, argv, "j:n:suk:b:e:h", options, NULL)) != -1) {
        switch (opt) {
        case 'j': jobs = (unsigned)number(optarg, 0, 4096, "jobs"); break;
        case 'n': n = (unsigned)number(optarg, 3, max_order, "order"); break;
        case 'u': simple = true; break;
        case 's':
        case 'k':
            if (changes) {
                fputs("Specify -s or -k only once.\n", stderr);
                return 2;
            }
            changes = opt == 's' ? 1u : (unsigned)number(optarg, 1, max_size/4, "changes");
            break;
        case 'b': begin = number(optarg, 0, UINT64_C(1) << 63, "begin"); break;
        case 'e': end = number(optarg, 0, UINT64_C(1) << 63, "end"); break;
        case 'h': usage(stdout); return 0;
        default: return 2;
        }
    }
    unsigned bits = 1u << (n - 2);
    if (optind != argc || (!changes && n > 8) || changes > bits) {
        usage(stderr);
        return 2;
    }
    uint64_t limit = changes ? choose(bits, changes) : UINT64_C(1) << (bits - 1);
    if (limit == UINT64_MAX) {
        fputs("More than 2^63 combinations. Choose another distance.\n", stderr);
        return 2;
    }
    if (end == UINT64_MAX)
        end = limit;
    if (begin > end || end > limit) {
        fprintf(stderr, "Expected 0 <= begin <= end <= %" PRIu64 "\n", limit);
        return 2;
    }
    int status = search(n, changes, simple, begin, end, jobs);
    return fflush(stdout) || ferror(stdout) ? EXIT_FAILURE : status;
}
