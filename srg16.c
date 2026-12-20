/*
 * Minimum covers of the complement of the Clebsch graph by 16-bit words.
 * A layer is legal iff all 16 of its cyclic windows select graph neighbors.
 * Inputs need not be de Bruijn words. The 120 possible edges fit in two limbs.
 */
#include "cli.h"

#include <errno.h>
#include <getopt.h>
#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum {
    N = 16, EDGES = N*(N-1)/2, TARGET = 80, WORDS = 1 << N,
    SETS = 3003, PERMS = 3628800, /* binom(15,5) and 10! */
    OWNERS = 2 * (WORDS / N) /* either of two prescribed 4-bit windows */
};
#define SPACE UINT64_C(10897286400)
#define ORIGINAL_INDEX UINT64_C(3086311584)
_Static_assert(SPACE == (uint64_t)SETS * PERMS, "labeling count");

struct mask { uint64_t lo, hi; };

static struct mask unite(struct mask a, struct mask b)
{
    return (struct mask){a.lo | b.lo, a.hi | b.hi};
}

static struct mask remove_edges(struct mask a, struct mask b)
{
    return (struct mask){a.lo & ~b.lo, a.hi & ~b.hi};
}

static bool nonempty(struct mask a)
{
    return (a.lo | a.hi) != 0;
}

static unsigned weight(struct mask a)
{
    return (unsigned)(__builtin_popcountll(a.lo) + __builtin_popcountll(a.hi));
}

static unsigned take_edge(struct mask *a)
{
    unsigned base = a->lo ? 0 : 64;
    uint64_t *limb = a->lo ? &a->lo : &a->hi;
    unsigned e = base + (unsigned)__builtin_ctzll(*limb);
    *limb &= *limb - 1;
    return e;
}

static unsigned take_bit(unsigned *a)
{
    unsigned i = (unsigned)__builtin_ctz(*a);
    *a &= *a - 1;
    return i;
}

struct result {
    uint64_t index, copies;
    unsigned length;
    uint16_t words[TARGET];
};

/* Every search instance, including its lookup tables, belongs to one worker. */
struct search {
    _Alignas(64) uint64_t begin, end;
    unsigned limit;
    bool example, disjoint, all, groups, count_only, saved;
    int error;
    uint64_t index, possible, hits, groups_found;
    struct result best, *list;
    size_t capacity;
    uint16_t *extra;
    size_t used, allocated;

    uint16_t subsets[SETS], spread[256];
    struct mask edge[N][N];
    unsigned rows[N], allowed[N];
    struct mask layer[WORDS], together[EDGES];
    unsigned lengths[EDGES], order[TARGET];
    uint16_t owners[EDGES][OWNERS];
    uint8_t blocked[WORDS];
    uint16_t path[TARGET];
};

static void initialize(struct search *s)
{
    unsigned k = 0;
    for (unsigned a = 0; a < (1u << 15); a++)
        if (__builtin_popcount(a) == 5)
            s->subsets[k++] = (uint16_t)(a << 1);
    for (unsigned a = 0; a < 256; a++) {
        unsigned b = 0;
        for (unsigned j = 0; j < 8; j++)
            b |= ((a >> j) & 1u) << (2*j);
        s->spread[a] = (uint16_t)(3*b);
    }
    unsigned e = 0;
    for (unsigned i = 0; i < N; i++)
        for (unsigned j = 0; j < i; j++, e++) {
            uint64_t bit = UINT64_C(1) << (e % 64);
            s->edge[i][j] = s->edge[j][i] = (struct mask){
                .lo = e < 64 ? bit : 0, .hi = e < 64 ? 0 : bit
            };
        }
    memset(s->blocked, 0, sizeof s->blocked);
}

/* In the complement, each vertex x has neighbors x XOR {1,2,4,8,15}.
 * Anchor vertex 0, choose its five nonneighbors, and give them these
 * labels in order. Each remaining vertex is determined by a distinct
 * pair of them. Every permutation of the five labels extends linearly. */
static void label(struct search *s, uint64_t index)
{
    unsigned at[N];
    /* A unit modulo SPACE scatters adjacent jobs without repetition.
     * The largest product is below UINT64_MAX. */
    uint64_t rank = index * UINT64_C(982451653) % SPACE;
    unsigned singles = s->subsets[rank / PERMS];
    unsigned pairs = 0xfffeu ^ singles;
    at[0] = 1;
    for (unsigned i = 1; i < N; i *= 2)
        at[i] = 1u << take_bit(&singles);
    at[15] = singles;
    unsigned perm = (unsigned)(rank % PERMS);
    unsigned ids[] = {3,5,6,7,9,10,11,12,13,14};
    for (unsigned left = 10; left; left--) {
        unsigned j = perm % left;
        perm /= left;
        at[ids[j]] = 1u << take_bit(&pairs);
        ids[j] = ids[left - 1];
    }
    for (unsigned x = 0; x < N; x++) {
        unsigned excluded = at[x] | at[x^1] | at[x^2] | at[x^4] | at[x^8] | at[x^15];
        s->rows[__builtin_ctz(at[x])] = excluded ^ 0xffffu;
    }
}

/* Necessary local support in both directions. Each successive window
 * drops its LSB and gains a new MSB. A vanished orientation is harmless
 * only when the reverse orientation can still supply the edge. */
static bool supported(struct search *s)
{
    unsigned prev = s->rows[15];
    for (unsigned i = 0; i < N; i++) {
        unsigned a = (prev | (prev >> 1)) & 0x5555u;
        a = (a | (a >> 1)) & 0x3333u;
        a = (a | (a >> 2)) & 0x0f0fu;
        a = (a | (a >> 4)) & 0xffu;
        prev = s->allowed[i] = s->rows[i] & (a * 257u);
    }
    unsigned next = s->allowed[0];
    for (unsigned i = N; i-- > 0; ) {
        next = s->allowed[i] &= s->spread[(next | (next >> 8)) & 255u];
        unsigned lost = s->rows[i] ^ next;
        while (lost) {
            unsigned j = take_bit(&lost);
            if (!(s->allowed[j] & (1u << i)))
                return false;
        }
    }
    return true;
}

/* Walking the eight possible three-bit states avoids scanning 65,536
 * words per labeling. Only a walk returning to its initial state closes
 * the three wraparound windows. */
static void extend(struct search *s, unsigned i, unsigned state,
                   unsigned word, struct mask edges)
{
    if (i == N) {
        if (state != (word & 7u))
            return;
        s->layer[word] = edges;
        while (nonempty(edges)) {
            unsigned e = take_edge(&edges);
            s->owners[e][s->lengths[e]++] = (uint16_t)word;
            s->together[e] = unite(s->together[e], s->layer[word]);
        }
        return;
    }
    word |= (state & 1u) << i;
    unsigned choices = s->allowed[i] & (257u << state);
    while (choices) {
        unsigned x = take_bit(&choices);
        extend(s, i+1, x >> 1, word, unite(edges, s->edge[i][x]));
    }
}

static void enumerate_layers(struct search *s)
{
    memset(s->lengths, 0, sizeof s->lengths);
    memset(s->together, 0, sizeof s->together);
    for (unsigned seed = 0; seed < 8; seed++)
        extend(s, 0, seed, 0, (struct mask){0});
}

/* A target can admit many legal words even when their union misses edges.
 * Bypass the whole-cover filter and start from the original adjacency rows.
 * Every legal word has a nonempty mask, so zero denotes an absent word. */
static int inspect(struct search *s, uint64_t index, bool layers)
{
    initialize(s);
    label(s, index);
    if (layers) {
        memcpy(s->allowed, s->rows, sizeof s->allowed);
        memset(s->layer, 0, sizeof s->layer);
        enumerate_layers(s);
        for (unsigned w = 0; w < WORDS; w++)
            if (nonempty(s->layer[w]))
                printf("0x%04x\n", w);
    } else {
        for (unsigned i = 0; i < N; i++)
            printf("0x%04x\n", s->rows[i]);
    }
    return fflush(stdout) || ferror(stdout) ? EIO : 0;
}

static struct mask target(const struct search *s)
{
    struct mask result = {0};
    for (unsigned i = 1; i < N; i++) {
        unsigned cols = s->rows[i] & ((1u << i)-1);
        while (cols)
            result = unite(result, s->edge[i][take_bit(&cols)]);
    }
    return result;
}

/* Pick a rare edge. At the same time build a packing of edges no two
 * of which can occur in one layer. Each needs its own remaining slot. */
static unsigned pivot(const struct search *s, struct mask rest, unsigned slots)
{
    unsigned selected = EDGES;
    for (unsigned i = 0; nonempty(rest); i++) {
        unsigned e = s->order[i];
        uint64_t bits = e < 64 ? rest.lo : rest.hi;
        if (!(bits & (UINT64_C(1) << (e%64))))
            continue;
        if (slots == 0)
            return EDGES;
        slots--;
        if (selected == EDGES)
            selected = e;
        rest = remove_edges(rest, s->together[e]);
    }
    return selected;
}

static bool better(const struct result *a, const struct result *b)
{
    return !b->length || a->length < b->length ||
           (a->length == b->length && a->index < b->index);
}

/* Store the first cover once per labeling. Additional minimum covers
 * need only two bytes per word, with the length inherited from the first. */
static void save(struct search *s, unsigned length)
{
    s->groups_found++;
    if (s->saved) {
        if (s->allocated - s->used < length) {
            size_t cap = s->allocated ? 2*s->allocated : 256;
            if (cap < s->allocated || cap > SIZE_MAX / sizeof *s->extra) {
                s->error = EOVERFLOW;
                return;
            }
            void *p = realloc(s->extra, cap * sizeof *s->extra);
            if (!p) {
                s->error = ENOMEM;
                return;
            }
            s->extra = p;
            s->allocated = cap;
        }
        memcpy(s->extra + s->used, s->path, length * sizeof *s->path);
        s->used += length;
        s->list[s->hits].copies++;
        return;
    }
    struct result r = {.index = s->index, .copies = 1, .length = length};
    memcpy(r.words, s->path, length * sizeof *r.words);
    if (better(&r, &s->best))
        s->best = r;
    if (!s->all || s->count_only)
        return;
    if (s->hits == s->capacity) {
        size_t cap = s->capacity ? 2*s->capacity : 16;
        if (cap < s->capacity || cap > SIZE_MAX / sizeof r) {
            s->error = EOVERFLOW;
            return;
        }
        void *p = realloc(s->list, cap * sizeof r);
        if (!p) {
            s->error = ENOMEM;
            return;
        }
        s->list = p;
        s->capacity = cap;
    }
    s->list[s->hits] = r;
    s->saved = true;
}

/* Sibling branches are disjoint. After trying a word for this pivot
 * exclude that word from all later siblings, then undo on return. */
static bool cover(struct search *s, struct mask rest, unsigned depth, unsigned slots)
{
    if (!nonempty(rest)) {
        save(s, depth);
        return true;
    }
    if (weight(rest) > slots*N)
        return false;
    unsigned e = pivot(s, rest, slots);
    if (e == EDGES)
        return false;
    unsigned len = s->lengths[e];
    const uint16_t *ids = s->owners[e];
    bool found = false;
    unsigned i = 0;
    for (; i < len; i++) {
        unsigned w = ids[i];
        if (s->blocked[w])
            continue;
        struct mask layer = s->layer[w];
        if (s->disjoint && nonempty(remove_edges(layer,rest)))
            continue;
        s->path[depth] = (uint16_t)w;
        if (cover(s, remove_edges(rest,layer), depth+1, slots-1)) {
            found = true;
            if (!s->groups || s->error)
                break;
        }
        s->blocked[w] = (uint8_t)(depth+1);
    }
    while (i) {
        unsigned w = ids[--i];
        if (s->blocked[w] == depth+1)
            s->blocked[w] = 0;
    }
    return found;
}

static bool solve(struct search *s)
{
    if (!supported(s))
        return false;
    enumerate_layers(s);
    struct mask goal = target(s);
    struct mask check = goal;
    /* Sort once, from the least to the most frequently supplied edge. */
    unsigned n = 0;
    while (nonempty(check)) {
        unsigned e = take_edge(&check);
        if (!s->lengths[e])
            return false;
        unsigned i = n++;
        while (i && s->lengths[s->order[i-1]] > s->lengths[e]) {
            s->order[i] = s->order[i-1];
            i--;
        }
        s->order[i] = e;
    }
    s->possible++;
    for (unsigned length = TARGET/N; length <= s->limit; length++)
        if (cover(s, goal, 0, length))
            return true;
    return false;
}

static void run(void *context, unsigned id, unsigned jobs)
{
    struct search *s = &((struct search *)context)[id];
    initialize(s);
    for (uint64_t i = s->begin + id; i < s->end; i += jobs) {
        s->index = i;
        s->saved = false;
        label(s, i);
        bool found = solve(s);
        if (s->error)
            return;
        s->hits += found;
    }
}

static void print_result(const struct result *r, bool example)
{
    if (!example)
        printf("%" PRIu64 " ", r->index);
    for (unsigned i = 0; i < r->length; i++)
        printf("0x%04x%c", (unsigned)r->words[i], i+1 == r->length ? '\n' : ' ');
}

static int report(struct search *workers, unsigned jobs)
{
    struct result best = {0};
    uint64_t possible = 0, hits = 0, groups_found = 0;
    for (unsigned i = 0; i < jobs; i++) {
        struct search *s = &workers[i];
        if (s->error)
            return s->error;
        possible += s->possible;
        hits += s->hits;
        groups_found += s->groups_found;
        if (s->best.length && better(&s->best, &best))
            best = s->best;
    }
    fprintf(stderr, "labelings %" PRIu64 ", coverable with overlaps %" PRIu64
            ", hits %" PRIu64 ", best %u\n", workers->end-workers->begin,
            possible, hits, best.length);
    if (workers->groups)
        fprintf(stderr, "minimum groups %" PRIu64 "\n", groups_found);
    if (!hits || workers->count_only)
        return 0;
    if (!workers->all) {
        print_result(&best, workers->example);
    } else {
        /* Merge the already sorted per-worker lists after the join. */
        size_t *cur = calloc(2*jobs, sizeof *cur);
        if (!cur)
            return ENOMEM;
        size_t *offset = cur + jobs;
        while (hits--) {
            unsigned next = jobs;
            for (unsigned i = 0; i < jobs; i++)
                if (cur[i] < workers[i].hits && (next == jobs ||
                    workers[i].list[cur[i]].index < workers[next].list[cur[next]].index))
                    next = i;
            struct search *s = &workers[next];
            struct result r = s->list[cur[next]++];
            print_result(&r, s->example);
            while (--r.copies) {
                memcpy(r.words, s->extra + offset[next], r.length * sizeof *r.words);
                offset[next] += r.length;
                print_result(&r, s->example);
            }
        }
        free(cur);
    }
    return fflush(stdout) || ferror(stdout) ? EIO : 0;
}

static void usage(FILE *out)
{
    fputs("Usage: srg16 [-j JOBS] [-m MAX] [-dc] [-a | -g] [-x | -i INDEX | -b BEGIN -e END]\n"
          "       srg16 (-r | -l) (-x | -i INDEX)\n"
          "Find cyclic words covering the 16-vertex SRG with k=10 and lambda=mu=6.\n"
          "  -j, --jobs N       workers (default available CPUs)\n"
          "  -m, --max-words N  allow at most N words, 1..80 (default 8)\n"
          "  -d, --disjoint     reject shared undirected edges between layers\n"
          "  -a, --all          one minimum cover per successful labeling\n"
          "  -g, --groups       all minimum covers per successful labeling\n"
          "  -c, --count-only   omit results on stdout, retain summary on stderr\n"
          "  -i, --index N      search just this labeling index\n"
          "  -x, --example      optimize the original labeling, print only words\n"
          "  -r, --rows         print the 16 target adjacency rows in vertex order\n"
          "  -l, --layers       print every legal word, even if no cover exists\n"
          "  -b, --begin N      first labeling index (default 0)\n"
          "  -e, --end N        exclusive stop, up to 10897286400 (default 1000000)\n"
          "  -h, --help         show this help\n"
          "Normal output is a decimal index followed by hexadecimal words.\n"
          "Without -a or -g, print the shortest result, breaking ties by index.\n", out);
}

int main(int argc, char **argv)
{
    const struct option options[] = {
        {"jobs", required_argument, NULL, 'j'},
        {"max-words", required_argument, NULL, 'm'},
        {"disjoint", no_argument, NULL, 'd'},
        {"all", no_argument, NULL, 'a'},
        {"groups", no_argument, NULL, 'g'},
        {"index", required_argument, NULL, 'i'},
        {"count-only", no_argument, NULL, 'c'},
        {"example", no_argument, NULL, 'x'},
        {"rows", no_argument, NULL, 'r'},
        {"layers", no_argument, NULL, 'l'},
        {"begin", required_argument, NULL, 'b'},
        {"end", required_argument, NULL, 'e'},
        {"help", no_argument, NULL, 'h'},
        {0}
    };
    unsigned requested = 0, limit = 0;
    uint64_t begin = 0, end = 1000000;
    bool example = false, range = false, disjoint = false;
    bool all = false, groups = false, count_only = false;
    bool rows = false, layers = false;
    uint64_t index = SPACE;
    int opt;
    while ((opt = getopt_long(argc, argv, "j:m:dagci:xrlb:e:h", options, NULL)) != -1) {
        switch (opt) {
        case 'j': requested = (unsigned)number(optarg, 0, 4096, "jobs"); break;
        case 'm': limit = (unsigned)number(optarg, 1, TARGET, "max-words"); break;
        case 'd': disjoint = true; break;
        case 'a': all = true; break;
        case 'g': all = groups = true; break;
        case 'i': index = number(optarg, 0, SPACE-1, "index"); break;
        case 'c': count_only = true; break;
        case 'x': example = true; break;
        case 'r': rows = true; break;
        case 'l': layers = true; break;
        case 'b': begin = number(optarg, 0, SPACE, "begin"); range = true; break;
        case 'e': end = number(optarg, 0, SPACE, "end"); range = true; break;
        case 'h': usage(stdout); return 0;
        default: return 2;
        }
    }
    if (optind != argc || example + range + (index < SPACE) > 1 || begin >= end) {
        usage(stderr);
        return 2;
    }
    if (example)
        index = ORIGINAL_INDEX;
    if ((rows || layers) && (rows == layers || index == SPACE || limit ||
                             disjoint || all || count_only)) {
        usage(stderr);
        return 2;
    }
    if (index < SPACE) {
        begin = index;
        end = index+1;
    }

    unsigned jobs = job_count(requested, end-begin < 4096 ? (unsigned)(end-begin) : 4096);
    if (sizeof(struct search) > SIZE_MAX / jobs)
        return 2;
    struct search *workers = aligned_alloc(_Alignof(struct search), jobs*sizeof *workers);
    if (!workers) {
        perror("allocating workers");
        return 2;
    }
    if (rows || layers) {
        int error = inspect(workers, index, layers);
        free(workers);
        if (error)
            fprintf(stderr, "srg16: %s\n", strerror(error));
        return error ? 2 : 0;
    }
    for (unsigned j = 0; j < jobs; j++) {
        struct search *s = &workers[j];
        s->begin = begin;
        s->end = end;
        s->limit = limit ? limit : 8;
        s->all = all;
        s->groups = groups;
        s->count_only = count_only;
        s->allocated = s->used = 0;
        s->extra = NULL;
        s->disjoint = disjoint;
        s->example = example;
        s->groups_found = s->hits = s->possible = s->capacity = 0;
        s->error = 0;
        s->best = (struct result){0};
        s->list = NULL;
    }
    int error = parallel(jobs, run, workers);
    if (!error)
        error = report(workers, jobs);
    for (unsigned j = 0; j < jobs; j++) {
        free(workers[j].list);
        free(workers[j].extra);
    }
    free(workers);
    if (error)
        fprintf(stderr, "srg16: %s\n", strerror(error));
    return error ? 2 : 0;
}
