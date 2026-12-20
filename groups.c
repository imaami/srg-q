/* Edge-disjoint maximal sets of order-five de Bruijn machines. */
#include "cli.h"

#include <errno.h>
#include <getopt.h>
#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum {
    N = 32,
    EDGES = N * (N - 1) / 2,
    LIMIT = EDGES / N, /* A single-cycle machine uses N distinct edges. */
    MACHINES = 1936,
    LIMBS = (MACHINES + 63) / 64
};

typedef uint64_t bitset[LIMBS];

struct catalogue {
    uint32_t words[MACHINES];
    unsigned count;
};

struct bucket {
    uint16_t *ids;
    size_t count, capacity;
};

/* Roots are assigned by stride. Give neighboring writers separate lines. */
struct root {
    _Alignas(64) struct bucket groups[LIMIT + 1];
};

struct worker {
    _Alignas(64) bitset adjacent[MACHINES];
    struct root *roots;
    unsigned minimum;
    bool count_only;
    int error;
};

static bool single_cycle(uint32_t w)
{
    const uint64_t s = (uint64_t)w << 32 | w;
    /* The windows are already a permutation. Test the period of 0. */
    unsigned v = 0;
    for (unsigned step = 1; step <= N; ++step) {
        v = (s >> v) & 31;
        if (!v)
            return step == N;
    }
    return false;
}

/* Every 5-bit window occurs once. Anchor the cyclic word at window zero,
   then test all rotations because a rotation changes the machine. */
static void generate(struct catalogue *cat, unsigned last, uint32_t seen,
                     unsigned depth, uint32_t w)
{
    if (depth == N) {
        if (last >> 1)
            return;
        for (unsigned i = 0; i < N; ++i) {
            if (single_cycle(w)) {
                if (cat->count == MACHINES) {
                    fputs("Unexpected extra machine\n", stderr);
                    exit(EXIT_FAILURE);
                }
                cat->words[cat->count++] = w;
            }
            w = (w >> 1) | (w << 31);
        }
        return;
    }
    for (unsigned v = last >> 1; v < N; v += N / 2) {
        const uint32_t bit = UINT32_C(1) << v;
        if (!(seen & bit))
            generate(cat, v, seen | bit, depth + 1, w | ((v & 1u) << depth));
    }
}

static int by_word(const void *p, const void *q)
{
    const uint32_t a = *(const uint32_t *)p;
    const uint32_t b = *(const uint32_t *)q;
    return (a > b) - (a < b);
}

static unsigned edge(unsigned a, unsigned b)
{
    if (a < b)
        return b * (b - 1) / 2 + a;
    return a * (a - 1) / 2 + b;
}

static unsigned build_graph(const uint32_t *words, bitset *adjacent)
{
    bitset owners[EDGES] = {0};
    unsigned sum = 0;
    for (unsigned i = 0; i < MACHINES; ++i) {
        const uint64_t s = (uint64_t)words[i] << 32 | words[i];
        for (unsigned a = 0; a < N; ++a)
            owners[edge(a, (s >> a) & 31)][i / 64] |= UINT64_C(1) << (i % 64);
    }
    for (unsigned i = 0; i < MACHINES; ++i) {
        const uint64_t s = (uint64_t)words[i] << 32 | words[i];
        /* A conflict includes i itself and either orientation of an edge. */
        memset(adjacent[i], 0, sizeof(bitset));
        for (unsigned a = 0; a < N; ++a) {
            const uint64_t *conflict = owners[edge(a, (s >> a) & 31)];
            for (unsigned b = 0; b < LIMBS; ++b)
                adjacent[i][b] |= conflict[b];
        }
        for (unsigned b = 0; b < LIMBS; ++b) {
            uint64_t valid = UINT64_MAX;
            if (b == LIMBS - 1)
                valid >>= LIMBS * 64 - MACHINES;
            adjacent[i][b] ^= valid;
            sum += (unsigned)__builtin_popcountll(adjacent[i][b]);
        }
    }
    return sum / 2;
}

/* A separate bucket per size and smallest ID gives deterministic output
   without locking, sorting or collecting everything in a shared queue. */
static bool save(const struct worker *worker, const uint16_t *path, unsigned length)
{
    struct bucket *bucket = &worker->roots[path[0]].groups[length];
    if (!worker->count_only) {
        if (bucket->count == bucket->capacity) {
            size_t cap = bucket->capacity ? 2 * bucket->capacity : 16;
            void *ids = realloc(bucket->ids, cap * length * sizeof(*path));
            if (!ids)
                return false;
            bucket->ids = ids;
            bucket->capacity = cap;
        }
        memcpy(bucket->ids + bucket->count * length, path, length * sizeof(*path));
    }
    ++bucket->count;
    return true;
}

/* Visit each clique in ascending ID order. Keep the lower IDs in 'common'
   for the maximality check, even though they cannot extend this path.
   eligible bounds the unvisited suffix, including the current candidate. */
static bool search(const struct worker *worker, uint16_t *path, unsigned depth,
                   const bitset common, unsigned eligible)
{
    const unsigned last = path[depth - 1];
    const unsigned first = (last + 1) / 64;
    for (unsigned b = first; b < LIMBS; ++b) {
        uint64_t candidates = common[b];
        if (b == first)
            candidates &= UINT64_MAX << ((last + 1) % 64);
        while (candidates) {
            if (depth + eligible < worker->minimum)
                return true;
            --eligible;
            const unsigned v = b * 64 + (unsigned)__builtin_ctzll(candidates);
            candidates &= candidates - 1;
            /* Intersect the eligible suffix first. Most paths die here. */
            const uint64_t *row = worker->adjacent[v];
            bitset next;
            next[b] = common[b] & row[b];
            unsigned remaining = (unsigned)__builtin_popcountll(candidates & next[b]);
            for (unsigned j = b + 1; j < LIMBS; ++j) {
                next[j] = common[j] & row[j];
                remaining += (unsigned)__builtin_popcountll(next[j]);
            }
            if (depth + 1 + remaining < worker->minimum)
                continue;

            /* Lower IDs still decide whether the result is maximal. */
            path[depth] = (uint16_t)v;
            uint64_t prior = next[b] & ~candidates;
            for (unsigned j = 0; j < b; ++j) {
                next[j] = common[j] & row[j];
                prior |= next[j];
            }
            if (remaining) {
                if (!search(worker, path, depth + 1, next, remaining))
                    return false;
            } else if (!prior && !save(worker, path, depth + 1)) {
                return false;
            }
        }
    }
    return true;
}

static void run(void *context, unsigned id, unsigned count)
{
    struct worker *worker = &((struct worker *)context)[id];
    for (unsigned i = id; i < MACHINES; i += count) {
        uint16_t path[LIMIT] = { (uint16_t)i };
        if (!search(worker, path, 1, worker->adjacent[i], MACHINES - i - 1)) {
            worker->error = ENOMEM;
            return;
        }
    }
}

static void report(const struct worker *worker, const uint32_t *words)
{
    size_t total = 0;
    for (unsigned len = LIMIT; len >= worker->minimum; --len) {
        size_t count = 0;
        for (unsigned i = 0; i < MACHINES; ++i) {
            const struct bucket *bucket = &worker->roots[i].groups[len];
            count += bucket->count;
            if (worker->count_only)
                continue;
            for (size_t j = 0; j < bucket->count; ++j) {
                const uint16_t *group = bucket->ids + j * len;
                for (unsigned k = 0; k < len; ++k)
                    printf("0x%08" PRIx32 "%c", words[group[k]], k + 1 == len ? '\n' : ' ');
            }
        }
        if (count)
            fprintf(stderr, "size %u: %zu\n", len, count);
        total += count;
    }
    fprintf(stderr, "maximal groups of size >= %u: %zu\n", worker->minimum, total);
}

int main(int argc, char **argv)
{
    const struct option options[] = {
        { "jobs",       required_argument, NULL, 'j' },
        { "minimum",    required_argument, NULL, 'm' },
        { "count-only", no_argument,       NULL, 'c' },
        { "help",       no_argument,       NULL, 'h' },
        { NULL, 0, NULL, 0 }
    };
    unsigned jobs = 0, minimum = 6;
    bool count_only = false;
    int opt;
    while ((opt = getopt_long(argc, argv, "j:m:ch", options, NULL)) != -1) {
        switch (opt) {
        case 'j': jobs = (unsigned)number(optarg, 0, 4096, "jobs"); break;
        case 'm': minimum = (unsigned)number(optarg, 1, LIMIT, "minimum"); break;
        case 'c': count_only = true; break;
        case 'h':
            puts("Usage: groups [-j jobs] [-m minimum] [-c]\n"
                 "Enumerate maximal edge-disjoint groups of single-cycle 32-bit machines.\n"
                 "  -j, --jobs N     number of workers (0 uses available CPUs)\n"
                 "  -m, --minimum N  minimum size, 1 to 15 (default 6)\n"
                 "  -c, --count-only omit groups on stdout, keep counts on stderr");
            return 0;
        default: return 2;
        }
    }
    if (optind != argc) {
        fputs("groups takes no positional arguments\n", stderr);
        return 2;
    }
    struct catalogue cat = {0};
    generate(&cat, 0, 1, 1, 0);
    if (cat.count != MACHINES) {
        fprintf(stderr, "Expected %u machines, found %u\n", MACHINES, cat.count);
        return 1;
    }
    qsort(cat.words, MACHINES, sizeof(*cat.words), by_word);
    jobs = job_count(jobs, MACHINES);
    struct root *roots = aligned_alloc(_Alignof(struct root), MACHINES * sizeof(*roots));
    struct worker *workers = aligned_alloc(_Alignof(struct worker), jobs * sizeof(*workers));
    if (!roots || !workers) {
        perror("aligned_alloc");
        free(workers);
        free(roots);
        return 1;
    }
    memset(roots, 0, MACHINES * sizeof(*roots));
    unsigned pairs = build_graph(cat.words, workers[0].adjacent);
    fprintf(stderr, "%u machines, %u compatible pairs\n", MACHINES, pairs);
    /* Copy before launch. The hot search never reads another worker's masks. */
    for (unsigned i = 0; i < jobs; ++i) {
        if (i)
            memcpy(workers[i].adjacent, workers[0].adjacent, sizeof workers[i].adjacent);
        workers[i].roots = roots;
        workers[i].minimum = minimum;
        workers[i].count_only = count_only;
        workers[i].error = 0;
    }
    int error = parallel(jobs, run, workers);
    for (unsigned i = 0; !error && i < jobs; ++i)
        error = workers[i].error;
    if (error)
        fprintf(stderr, "groups: %s\n", strerror(error));
    else
        report(workers, cat.words);
    for (unsigned i = 0; i < MACHINES; ++i)
        for (unsigned j = minimum; j <= LIMIT; ++j)
            free(roots[i].groups[j].ids);
    free(workers);
    free(roots);
    return error || fflush(stdout) == EOF || ferror(stdout) ? 1 : 0;
}
