/* Exact minimum covers of the complete bipartite Pascal cuts and their table flips.
 * cc -O3 -march=native -std=c17 pascal.c -o pascal
 * ./pascal -n 15
 * A seed is the integer encoding the first n-1 bits of a whole word.
 * No global search state. All programs here are serial.
 */
#include <errno.h>
#include <getopt.h>
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *allocate(size_t count, size_t width)
{
    void *p = calloc(count ? count : 1, width);
    if (!p) {
        perror("calloc");
        exit(2);
    }
    return p;
}

struct graph {
    unsigned size, limbs;
    uint64_t *bits;
};

static struct graph create_graph(unsigned size)
{
    unsigned limbs = (size + 63) / 64;
    return (struct graph){size, limbs, allocate((size_t)size * limbs, sizeof(uint64_t))};
}

static uint64_t bit(unsigned i)
{
    return UINT64_C(1) << (i % 64);
}

static uint64_t *row(const struct graph *g, unsigned v)
{
    return g->bits + (size_t)v * g->limbs;
}

static bool edge(const struct graph *g, unsigned v, unsigned u)
{
    return (row(g,v)[u/64] & bit(u)) != 0;
}

/* W_i(s) XOR W_i(0) is a homogeneous solution with period dividing P,
 * the smallest power of two greater than d. Its low d bits determine s.
 * Thus the owner table takes only P*M entries in addition to the base
 * trajectory W_i(0). */
static struct graph conflicts(unsigned n, const uint64_t *flips, uint64_t *moving)
{
    unsigned d = n-1, N = 1u << n, M = N/2, P = 1, mask = 0;
    while (P <= d)
        P *= 2;
    for (unsigned j = 0; j < n; ++j)
        if ((j & d) == j)
            mask |= 1u << j;
    /* A nonlinear table needs the full inverse for all phases.
     * The linear shortcut below uses no information about that case. */
    if (flips)
        P = N;
    unsigned *base = allocate(N, sizeof *base);
    uint16_t *inverse = allocate((size_t)P*M, sizeof *inverse);
    unsigned char *color = allocate(N, sizeof *color);
    for (unsigned i = 0; i < N; ++i) {
        unsigned t = (i % M) >> 1;
        bool changed = flips && (flips[t/64] & bit(t));
        color[i] = (unsigned char)(__builtin_parity(mask & i) ^ changed);
    }
    if (!flips) {
        unsigned state = 0;
        for (unsigned i = 0; i < N; ++i) {
            base[i] = state;
            state = (state + M*(1u ^ color[state] ^ color[i])) >> 1;
        }
        if (state)
            abort();
    }
    for (unsigned s = 0; s < M; ++s) {
        unsigned state = s;
        for (unsigned i = 0; i < P; ++i) {
            inverse[i*M + state] = (uint16_t)s;
            unsigned force = flips ? (1u ^ color[i]) : 0;
            state = (state + M*(force ^ color[state])) >> 1;
        }
        if (state != s) {
            if (!flips)
                abort();
            moving[s/64] |= bit(s);
        }
    }
    struct graph result = create_graph(M);
    for (unsigned i = 0; i < N; ++i) {
        if (color[i])
            continue;
        const uint16_t *left = inverse + (i % P)*M;
        for (unsigned j = 0; j < N; ++j) {
            if (!color[j])
                continue;
            unsigned u = left[(j % M) ^ base[i]];
            unsigned v = inverse[(j % P)*M + ((i % M) ^ base[j])];
            row(&result,u)[v/64] |= bit(v);
            row(&result,v)[u/64] |= bit(u);
        }
    }
    free(color);
    free(inverse);
    free(base);
    return result;
}

struct item {
    unsigned seed, degree;
};

static int compare(const void *va, const void *vb)
{
    const struct item *a = va, *b = vb;
    if (a->degree != b->degree)
        return a->degree > b->degree ? -1 : 1;
    return (a->seed > b->seed) - (a->seed < b->seed);
}

static bool touches(const struct graph *g, unsigned u, const uint64_t *moving)
{
    for (unsigned k = 0; k < g->limbs; ++k)
        if (row(g,u)[k] & moving[k])
            return true;
    return false;
}

/* Moving seeds must be omitted. Their neighbors and looped vertices
 * must be kept. Complement the remaining induced subgraph. */
static struct graph compatible(const struct graph *g, struct item *map,
                               const uint64_t *moving)
{
    unsigned size = 0;
    for (unsigned u = 0; u < g->size; ++u) {
        if ((moving[u/64] & bit(u)) || edge(g,u,u) || touches(g,u,moving))
            continue;
        map[size++].seed = u;
    }
    for (unsigned i = 0; i < size; ++i)
        for (unsigned j = 0; j < size; ++j)
            map[i].degree += !edge(g,map[i].seed,map[j].seed);
    qsort(map, size, sizeof *map, compare);
    struct graph result = create_graph(size);
    for (unsigned i = 0; i < size; ++i)
        for (unsigned j = 0; j < size; ++j)
            if (i != j && !edge(g,map[i].seed,map[j].seed))
                row(&result,i)[j/64] |= bit(j);
    return result;
}

struct search {
    struct graph graph;
    unsigned best, *path, *witness;
    uint64_t count;
    const struct item *map;
    const uint64_t *moving;
    unsigned seeds;
    bool list;

};

struct vertex {
    uint16_t id, color;
};

struct frame {
    struct frame *next;
    struct vertex *order;
    uint64_t *pool, *remaining, *available;
};

static void init_frame(struct frame *f, const struct graph *g)
{
    f->pool = allocate(3*g->limbs, sizeof *f->pool);
    f->remaining = f->pool + g->limbs;
    f->available = f->remaining + g->limbs;
    f->order = allocate(g->size, sizeof *f->order);
}

/* Greedy partition into independent classes. In any prefix of this
 * list a clique contains at most one vertex of each color used so far. */
static unsigned sort_colors(const struct graph *g, struct frame *f)
{
    unsigned count = 0, colors = 0, first = 0;
    size_t bytes = g->limbs * sizeof(uint64_t);
    memcpy(f->remaining, f->pool, bytes);
    while (true) {
        while (first < g->limbs && !f->remaining[first])
            ++first;
        if (first == g->limbs)
            return count;
        ++colors;
        memcpy(f->available, f->remaining, bytes);
        for (unsigned k = first; k < g->limbs; ++k) {
            while (f->available[k]) {
                unsigned v = 64*k + (unsigned)__builtin_ctzll(f->available[k]);
                f->order[count++] = (struct vertex){(uint16_t)v, (uint16_t)colors};
                f->remaining[k] &= ~bit(v);
                f->available[k] &= ~bit(v);
                const uint64_t *neighbors = row(g,v);
                for (unsigned l = k; l < g->limbs; ++l)
                    f->available[l] &= ~neighbors[l];
            }
        }
    }
}

static void print_set(const struct search *s, const unsigned *indices)
{
    bool comma = false;
    for (unsigned u = 0; u < s->seeds; ++u) {
        if (s->moving[u/64] & bit(u)) {
            printf("%s%u", comma ? "," : "", u);
            comma = true;
        }
    }
    for (unsigned i = 0; i < s->best; ++i) {
        printf("%s%u", comma ? "," : "", s->map[indices[i]].seed);
        comma = true;
    }
    putchar('\n');
}

static void visit(struct search *s, struct frame *f, unsigned depth)
{
    const struct graph *g = &s->graph;
    unsigned total = sort_colors(g,f);
    if (!total) {
        if (depth > s->best) {
            s->best = depth;
            s->count = 0;
            memcpy(s->witness, s->path, depth * sizeof *s->path);
        }
        if (depth == s->best) {
            if (s->count == UINT64_MAX) {
                fputs("group count overflow\n", stderr);
                exit(2);
            }
            ++s->count;
            if (s->list)
                print_set(s,s->path);
        }
        return;
    }
    while (total) {
        struct vertex vertex = f->order[--total];
        if (depth + vertex.color < s->best)
            return;
        if (!f->next) {
            f->next = allocate(1, sizeof *f->next);
            init_frame(f->next,g);
        }
        unsigned v = vertex.id;
        f->pool[v/64] &= ~bit(v);
        s->path[depth] = v;
        const uint64_t *neighbors = row(g,v);
        for (unsigned k = 0; k < g->limbs; ++k)
            f->next->pool[k] = f->pool[k] & neighbors[k];
        visit(s, f->next, depth+1);
    }
}

static bool solve(unsigned n, const uint64_t *flips, bool all)
{
    unsigned M = 1u << (n-1);
    uint64_t *moving = allocate((M+63)/64, sizeof *moving);
    struct graph g = conflicts(n, flips, moving);
    unsigned forced = 0;
    for (unsigned u = 0; u < M; ++u) {
        if (!(moving[u/64] & bit(u)))
            continue;
        if (touches(&g, u, moving)) {
            fprintf(stderr, "n=%u no cover, conflict among moving seeds at %u\n", n, u);
            free(g.bits);
            free(moving);
            return false;
        }
        ++forced;
    }
    struct item *map = allocate(M, sizeof *map);
    struct search s = {.graph = compatible(&g,map,moving),
                       .map=map, .moving=moving, .seeds=M};
    s.path = allocate(M, sizeof *s.path);
    s.witness = allocate(M, sizeof *s.witness);
    struct frame *f = allocate(1, sizeof *f);
    init_frame(f,&s.graph);
    for (unsigned i = 0; i < s.graph.size; ++i)
        f->pool[i/64] |= bit(i);
    visit(&s,f,0);
    printf("n=%u ", n);
    if (flips)
        printf("moving=%u ", forced);
    printf("eligible=%u omitted=%u minimum=%u groups=%" PRIu64 " example=",
           s.graph.size, forced+s.best, M-forced-s.best, s.count);
    for (unsigned i = 0; i < s.best; ++i) {
        unsigned v = map[s.witness[i]].seed;
        if (touches(&g,v,moving))
            abort();
        for (unsigned j = 0; j <= i; ++j)
            if (edge(&g,v,map[s.witness[j]].seed))
                abort();
    }
    print_set(&s,s.witness);
    if (all) {
        uint64_t expected = s.count;
        s.count = 0;
        s.list = true;
        for (unsigned i = 0; i < s.graph.size; ++i)
            f->pool[i/64] |= bit(i);
        visit(&s,f,0);
        if (s.count != expected)
            abort();
    }
    while (f) {
        struct frame *next = f->next;
        free(f->pool);
        free(f->order);
        free(f);
        f = next;
    }
    free(s.path);
    free(s.witness);
    free(s.graph.bits);
    free(map);
    free(g.bits);
    free(moving);
    return true;
}

static unsigned parse(const char *arg, unsigned min, unsigned max, const char *what)
{
    char *end;
    errno = 0;
    unsigned long value = strtoul(arg, &end, 10);
    if (errno || *end || *arg < '0' || *arg > '9' || value < min || value > max) {
        fprintf(stderr, "expected %s %u..%u\n", what, min, max);
        exit(2);
    }
    return (unsigned)value;
}

int main(int argc, char **argv)
{
    const struct option options[] = {
        {"order", required_argument, NULL, 'n'},
        {"flip", required_argument, NULL, 'f'},
        {"all", no_argument, NULL, 'a'},
        {"help", no_argument, NULL, 'h'},
        {0}
    };
    unsigned first = 2, last = 13, high = 0;
    uint64_t flips[2048/64] = {0};
    bool changed = false, all = false;
    int opt;
    while ((opt = getopt_long(argc, argv, "n:f:ah", options, NULL)) != -1) {
        switch (opt) {
        case 'h':
            puts("Usage: pascal [-n ORDER] [-f ADDRESS ...] [-a]\n"
                 "Exact Pascal-cut minimum words and number of groups.\n"
                 "Default orders 2..13. Use -n for one order 2..15.\n"
                 "  -f, --flip T  toggle Pascal middle table entry T. Repeatable.\n"
                 "                Requires -n in 2..13 and distinct addresses.\n"
                 "  -a, --all     after the summary print every optimal omission set.\n"
                 "Each omission set lists nonclosing seeds first, then optional\n"
                 "omissions. Seeds encode the first n-1 bits in decimal.\n"
                 "Exit status 1 for no cover, 2 for invalid input or I/O errors.");
            return 0;
        case 'n':
            first = last = parse(optarg, 2, 15, "order");
            break;
        case 'f': {
            unsigned t = parse(optarg, 0, 2047, "address");
            if (flips[t/64] & bit(t)) {
                fputs("duplicate flip address\n", stderr);
                return 2;
            }
            flips[t/64] |= bit(t);
            if (t > high)
                high = t;
            changed = true;
            break;
        }
        case 'a':
            all = true;
            break;
        default:
            return 2;
        }
    }
    if (optind < argc)
        return 2;
    if (changed && (first != last || last > 13 || high >= (1u << (last-2)))) {
        fputs("flips require -n 2..13 and addresses below 2^(n-2)\n", stderr);
        return 2;
    }
    for (unsigned n = first; n <= last; ++n)
        if (!solve(n, changed ? flips : NULL, all))
            return 1;
    return fflush(stdout) || ferror(stdout) ? 2 : 0;
}
