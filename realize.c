#define _POSIX_C_SOURCE 200809L
#include "cli.h"

#include <getopt.h>
#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { max_order = 10, max_size = 1 << max_order };

struct bits {
    uint64_t limb[max_size / 64];
};

struct list {
    struct bits *data;
    size_t count, capacity;
};

_Noreturn static void fail(const char *s)
{
    fprintf(stderr, "realize: %s\n", s);
    exit(2);
}

static struct bits *append(struct list *list)
{
    if (list->capacity == list->count) {
        if (list->capacity > SIZE_MAX / 2 / sizeof *list->data)
            fail("too many words");
        size_t cap = list->capacity ? 2 * list->capacity : 16;
        void *p = realloc(list->data, cap * sizeof *list->data);
        if (!p)
            fail("allocation failed");
        list->data = p;
        list->capacity = cap;
    }
    struct bits *word = &list->data[list->count++];
    *word = (struct bits){0};
    return word;
}

static uint64_t bit(unsigned i)
{
    return UINT64_C(1) << (i % 64);
}

static bool has(const struct bits *word, unsigned i)
{
    return (word->limb[i / 64] & bit(i)) != 0;
}

static void put(struct bits *word, unsigned i)
{
    word->limb[i / 64] |= bit(i);
}

static void parse(struct list *list, const char *s)
{
    if (s[0] == '0' && (s[1] == 'x' || s[1] == 'X'))
        s += 2;
    if (!*s)
        fail("missing hexadecimal digits");
    while (*s == '0')
        ++s;

    struct bits *x = append(list);
    size_t len = strlen(s);
    if (len > max_size / 4)
        fail("hex value too wide");
    for (size_t i = 0; i < len; ++i) {
        char c = s[len - i - 1];
        unsigned d;
        if (c >= '0' && c <= '9')
            d = (unsigned)(c - '0');
        else if (c >= 'a' && c <= 'f')
            d = (unsigned)(c - 'a') + 10;
        else if (c >= 'A' && c <= 'F')
            d = (unsigned)(c - 'A') + 10;
        else
            fail("expected hexadecimal input");
        x->limb[i / 16] |= (uint64_t)d << (4 * (i % 16));
    }
}

static struct list read_input(int argc, char **argv)
{
    struct list list = {0};
    for (int i = 0; i < argc; ++i)
        parse(&list, argv[i]);
    if (!argc) {
        char *line = NULL;
        size_t cap = 0;
        const char *sep = " \t\r\n\v\f";
        while (getline(&line, &cap, stdin) >= 0)
            for (char *state = NULL, *s = strtok_r(line, sep, &state); s; s = strtok_r(NULL, sep, &state))
                parse(&list, s);
        free(line);
        if (!feof(stdin) || ferror(stdin))
            fail("failed to read stdin");
    }
    if (!list.count)
        fail("no input");
    return list;
}

static void print_word(const struct bits *w, unsigned size)
{
    unsigned top = (size - 1) / 64;
    printf("0x%0*" PRIx64, (int)(size / 4 - 16 * top), w->limb[top]);
    while (top)
        printf("%016" PRIx64, w->limb[--top]);
    putchar('\n');
}

/* Extract a cyclic window, including windows crossing a limb boundary. */
static unsigned window(const struct bits *word, unsigned i, unsigned size)
{
    unsigned k = i / 64, shift = i % 64;
    uint64_t x = word->limb[k] >> shift;
    if (size < 64)
        x |= word->limb[0] << (size - i);
    else if (shift)
        x |= word->limb[(k + 1) & (size / 64 - 1)] << (64 - shift);
    return (unsigned)x & (size - 1);
}

struct range {
    unsigned min, max;
};

static void include(struct range *r, unsigned x)
{
    if (r->min > x)
        r->min = x;
    if (r->max < x)
        r->max = x;
}

enum { degree, adjacent, nonadjacent, ranges };

struct worker {
    _Alignas(64) struct range result[ranges];
    const struct bits *rows;
    unsigned size;
    unsigned tasks;
    uint64_t *planes;
    size_t stride;
};

/* The coordinator copies the input before dispatch. Every worker reads its
 * own rows and owns an integral number of planes, never a slice of a mask.
 * Each record starts on a cache-line boundary. */
static void dispatch(const struct bits *rows, unsigned size, unsigned jobs,
                     const struct worker *prototype, worker_fn *run,
                     struct range *summary)
{
    struct worker *workers = aligned_alloc(64, jobs * sizeof *workers);
    size_t bytes = size * sizeof *rows;
    struct bits *copy = jobs > 1 ? aligned_alloc(64, (jobs-1) * bytes) : NULL;
    if (!workers || (jobs > 1 && !copy))
        fail("allocation failed");

    for (unsigned j = 0; j < jobs; ++j) {
        workers[j] = *prototype;
        workers[j].size = size;
        workers[j].rows = rows;
        if (j) {
            struct bits *dest = copy + (j-1)*size;
            memcpy(dest, rows, bytes);
            workers[j].rows = dest;
        }
    }

    int error = parallel(jobs, run, workers);
    if (error)
        fail(strerror(error));
    if (summary) {
        for (unsigned r = 0; r < ranges; ++r) {
            summary[r] = (struct range){size, 0};
            for (unsigned j = 0; j < jobs; ++j) {
                struct range local = workers[j].result[r];
                if (local.min <= local.max) {
                    include(&summary[r], local.min);
                    include(&summary[r], local.max);
                }
            }
        }
    }
    free(copy);
    free(workers);
}

static void inspect_rows(void *context, unsigned id, unsigned count)
{
    struct worker *w = (struct worker *)context + id;
    const struct bits *rows = w->rows;
    unsigned limbs = (w->size + 63) / 64;
    for (unsigned r = 0; r < ranges; ++r)
        w->result[r] = (struct range){w->size, 0};
    for (unsigned i = id; i < w->size; i += count) {
        unsigned d = 0;
        for (unsigned k = 0; k < limbs; ++k)
            d += (unsigned)__builtin_popcountll(rows[i].limb[k]);
        include(&w->result[degree], d);
        for (unsigned j = 0; j < i; ++j) {
            unsigned c = 0;
            for (unsigned k = 0; k < limbs; ++k) {
                uint64_t common = rows[i].limb[k] & rows[j].limb[k];
                c += (unsigned)__builtin_popcountll(common);
            }
            include(&w->result[has(&rows[i], j) ? adjacent : nonadjacent], c);
        }
    }
}

static void inspect(const struct bits *rows, unsigned size, unsigned requested)
{
    unsigned jobs = job_count(requested, size < 256 ? 1 : size / 32);
    struct range summary[ranges];
    dispatch(rows, size, jobs, &(struct worker){0}, inspect_rows, summary);
    struct range d = summary[degree], a = summary[adjacent], b = summary[nonadjacent];
    if (d.min == d.max && a.min == a.max && b.min == b.max)
        printf("SRG(%u, %u, %u, %u)\n", size, d.min, a.min, b.min);
    else
        printf("Not a nontrivial SRG. Degree range %u..%u\n", d.min, d.max);
}

static void analyze(struct list input, unsigned size, bool degrees, unsigned jobs)
{
    struct bits rows[max_size] = {0};
    uint64_t indegree[max_size] = {0};
    for (size_t w = 0; w < input.count; ++w) {
        for (unsigned i = 0; i < size; ++i) {
            unsigned j = window(&input.data[w], i, size);
            if (degrees) {
                ++indegree[j];
                continue;
            }
            if (i == j)
                fail("self-loop in word, use --degrees to retain loops");
            put(&rows[i], j);
            put(&rows[j], i);
        }
    }
    if (degrees) {
        printf("outdegree %zu\nindegrees", input.count);
        for (unsigned i = 0; i < size; ++i)
            printf(" %" PRIu64, indegree[i]);
        putchar('\n');
    } else {
        inspect(rows, size, jobs);
    }
}

/* At time i, label x moves state (x mod M) to (x >> 1), M = N/2.
 * For each block of 64 seeds, f[i*M+u] contains the seeds reaching u
 * at time i, b[i*M+u] the seeds reachable from u at time i by time N.
 * A transition lies on a closed walk iff the two endpoint masks overlap.
 * Splitting by direction and seed block gives independent, contiguous jobs. */
struct plane {
    uint64_t *f, *b;
};

static void propagate(void *context, unsigned id, unsigned count)
{
    const struct worker *w = (const struct worker *)context + id;
    unsigned size = w->size, m = size / 2;
    for (unsigned job = id; job < w->tasks; job += count) {
        unsigned k = job / 2;
        bool back = (job & 1) != 0;
        uint64_t *state = w->planes + job * w->stride;
        if (back)
            state += size * m;
        for (unsigned v = 64*k; v < m && v < 64*(k+1); ++v)
            state[v] = bit(v);
        for (unsigned t = 0; t < size; ++t) {
            const struct bits *row = &w->rows[back ? size-t-1 : t];
            uint64_t *next = back ? state - m : state + m;
            for (unsigned l = 0; l < (size + 63) / 64; ++l) {
                uint64_t mask = row->limb[l];
                while (mask) {
                    unsigned x = 64*l + (unsigned)__builtin_ctzll(mask);
                    unsigned u = x & (m-1), v = x >> 1;
                    if (back)
                        next[u] |= state[v];
                    else
                        next[v] |= state[u];
                    mask &= mask - 1;
                }
            }
            state = next;
        }
    }
}

enum action { inspect_union, raw_degrees, make_cover, weighted_cover, interior, arcs, local };

static void emit_rows(const struct bits *rows, unsigned size)
{
    for (unsigned i = 0; i < size; i++)
        print_word(&rows[i], size);
}

/* Retain a directed window iff there is still a predecessor and a
 * successor. This relaxation permits walks taking several laps. */
static void local_support(struct bits *rows, unsigned size)
{
    bool changed;
    do {
        changed = false;
        for (unsigned i = 0; i < size; i++) {
            const struct bits *before = &rows[(i+size-1) % size];
            const struct bits *after = &rows[(i+1) % size];
            for (unsigned k = 0; k < (size+63)/64; k++) {
                uint64_t set = rows[i].limb[k];
                while (set) {
                    unsigned x = 64*k + (unsigned)__builtin_ctzll(set);
                    unsigned a = 2*x % size, b = x/2;
                    if ((!has(before, a) && !has(before, a+1)) ||
                        (!has(after, b) && !has(after, b+size/2))) {
                        rows[i].limb[k] &= ~bit(x);
                        changed = true;
                    }
                    set &= set-1;
                }
            }
        }
    } while (changed);
    emit_rows(rows, size);
}

/* The prefix and suffix must share the very same initial state. */
static uint64_t starts(const struct plane *p, unsigned m, unsigned i, unsigned x)
{
    return p->f[i*m + (x % m)] & p->b[(i+1)*m + (x >> 1)];
}

static void exact_support(const struct plane *p, const struct bits *rows,
                          unsigned size, bool symmetric)
{
    struct bits result[max_size] = {0};
    unsigned m = size / 2;
    for (unsigned i = 0; i < size; i++) {
        for (unsigned k = 0; k < (size+63)/64; k++) {
            uint64_t set = rows[i].limb[k];
            while (set) {
                unsigned x = 64*k + (unsigned)__builtin_ctzll(set);
                set &= set-1;
                for (unsigned h = 0; h < (m+63)/64; h++) {
                    if (!starts(&p[h], m, i, x))
                        continue;
                    put(&result[i], x);
                    if (symmetric)
                        put(&result[x], i);
                    break;
                }
            }
        }
    }
    emit_rows(result, size);
}

/* Trace two paths meeting at i -> x. Prefer edges not yet covered. */
static bool witness(const struct plane *p, const struct bits *rows,
                    const struct bits *missing, unsigned size,
                    unsigned i, unsigned x, struct bits *word)
{
    unsigned m = size / 2, u = x & (m - 1), v = x >> 1;
    for (unsigned k = 0; k < (m + 63) / 64; ++k) {
        const uint64_t *f = p[k].f, *b = p[k].b;
        uint64_t seeds = starts(&p[k], m, i, x);
        if (!seeds)
            continue;
        uint64_t seed = seeds & (0 - seeds);
        if (x & 1)
            put(word, i);
        for (unsigned t = i; t > 0; ) {
            --t;
            unsigned j = 2*u;
            bool low = has(&rows[t], j) && (f[t*m + (j & (m - 1))] & seed);
            bool high = has(&rows[t], j+1) && (f[t*m + ((j+1) & (m - 1))] & seed);
            if (!low || (high && has(&missing[t], j+1))) {
                put(word, t);
                ++j;
            }
            u = j & (m - 1);
        }
        for (unsigned t = i + 1; t < size; ++t) {
            if (v & 1)
                put(word, t);
            bool low = has(&rows[t], v) && (b[(t+1)*m + (v>>1)] & seed);
            bool high = has(&rows[t], v+m) && (b[(t+1)*m + ((v+m)>>1)] & seed);
            if (!low || (high && has(&missing[t], v+m)))
                v += m;
            v >>= 1;
        }
        return true;
    }
    return false;
}

/* Replace Boolean reachability by max-plus path weights. Fix the anchor
 * i -> x and go around the remaining N-1 positions. Score one per arrow
 * whose unordered pair is still missing, including both ends of a 2-cycle.
 * Zero means unreachable. A single bit per destination suffices to trace
 * the best path, since the incoming labels are 2v and 2v+1. */
static unsigned weighted(const struct bits *rows, const struct bits *missing,
                         struct bits *choice, unsigned size, unsigned i,
                         unsigned x, struct bits *word)
{
    unsigned m = size / 2;
    uint16_t score[2][max_size/2] = {{0}};
    score[0][x >> 1] = 1;
    for (unsigned t = 1; t < size; ++t) {
        unsigned a = (i+t) & (size-1);
        const uint16_t *prev = score[1-(t&1)];
        uint16_t *next = score[t&1];
        choice[a] = (struct bits){0};
        for (unsigned v = 0; v < m; ++v) {
            unsigned y = v*2, u = y & (m-1);
            unsigned lo = prev[u], hi = prev[u+1];
            if (lo && has(&rows[a], y))
                lo += has(&missing[a], y);
            else
                lo = 0;
            if (hi && has(&rows[a], y+1))
                hi += has(&missing[a], y+1);
            else
                hi = 0;
            if (hi > lo)
                put(&choice[a], v);
            next[v] = (uint16_t)(hi > lo ? hi : lo);
        }
    }
    unsigned v = x & (m-1), best = score[1][v];
    if (!best)
        return 0;
    if (x & 1)
        put(word, i);
    for (unsigned t = size-1; t; --t) {
        unsigned a = (i+t) & (size-1);
        unsigned low = has(&choice[a], v);
        if (low)
            put(word, a);
        v = (2*v + low) & (m-1);
    }
    return best;
}

static bool best_witness(const struct bits *rows, const struct bits *missing,
                         struct bits *choice, unsigned size,
                         unsigned i, unsigned j, struct bits *word)
{
    struct bits reverse = {0};
    unsigned a = weighted(rows, missing, choice, size, i, j, word);
    unsigned b = weighted(rows, missing, choice, size, j, i, &reverse);
    if (b > a)
        *word = reverse;
    return a || b;
}

static bool cover(const struct bits *rows, unsigned size, const struct plane *p)
{
    struct bits missing[max_size];
    memcpy(missing, rows, size * sizeof *rows);
    struct bits *choice = p ? NULL : malloc(size * sizeof *choice);
    if (!p && !choice)
        fail("allocation failed");
    struct list words = {0};
    bool ok = true;
    for (unsigned i = 0; ok && i < size; ++i) {
        for (unsigned j = 0; j < i; ++j) {
            if (!has(&missing[i], j))
                continue;
            struct bits *word = append(&words);
            bool found;
            if (p)
                found = witness(p, rows, missing, size, i, j, word) ||
                        witness(p, rows, missing, size, j, i, word);
            else
                found = best_witness(rows, missing, choice, size, i, j, word);
            if (!found) {
                fprintf(stderr, "No cover. Edge %u-%u is unreachable.\n", j, i);
                ok = false;
                break;
            }
            /* Re-read every cyclic window before admitting this witness. */
            for (unsigned a = 0; a < size; ++a) {
                unsigned b = window(word, a, size);
                if (!has(&rows[a], b))
                    fail("internal error, witness leaves target");
                missing[a].limb[b/64] &= ~bit(b);
                missing[b].limb[a/64] &= ~bit(a);
            }
            if (has(&missing[i], j))
                fail("internal error, witness misses its edge");
        }
    }
    if (ok) {
        for (size_t i = 0; i < words.count; ++i)
            print_word(&words.data[i], size);
        fprintf(stderr, "Verified cover with %zu layers\n", words.count);
    }
    free(words.data);
    free(choice);
    return ok;
}

static bool realize(const struct bits *rows, unsigned size, unsigned requested,
                    enum action action)
{
    if (action == weighted_cover)
        return cover(rows, size, NULL);
    unsigned m = size / 2, blocks = (m + 63) / 64;
    size_t stride = ((size_t)(size + 1) * m + 7) & ~(size_t)7;
    size_t bytes = 2 * blocks * stride * sizeof(uint64_t);
    uint64_t *storage = aligned_alloc(64, bytes);
    if (!storage)
        fail("allocation failed");
    memset(storage, 0, bytes);
    struct plane p[max_size / 128];
    for (unsigned k = 0; k < blocks; ++k) {
        p[k].f = storage + 2*k*stride;
        p[k].b = p[k].f + stride;
    }
    struct worker base = {.tasks = 2 * blocks, .planes = storage, .stride = stride};
    unsigned jobs = job_count(requested, size < 128 ? 1 : base.tasks);
    dispatch(rows, size, jobs, &base, propagate, NULL);

    if (action == interior || action == arcs) {
        exact_support(p, rows, size, action == interior);
        free(storage);
        return true;
    }

    bool ok = cover(rows, size, p);
    free(storage);
    return ok;
}

static void usage(void)
{
    puts("Usage: realize [-j JOBS] [-n ORDER] [-t | -W | -d | -I | -A | -L] [HEX ...]\n"
         "Read hex values from arguments or whitespace-separated stdin.\n"
         "  -n, --order N    cyclic window width 2..10, default 4\n"
         "  -j, --jobs J     worker limit, default available CPUs\n"
         "  -d, --degrees    retain loops and report raw directed degrees\n"
         "  -t, --target     read adjacency rows, infer N if omitted, emit a cover\n"
         "                   (bit j in row i denotes edge i-j, exit 1 if impossible)\n"
         "  -W, --weighted   as -t, maximize new arrows per chosen edge (serial)\n"
         "  -I, --interior   largest realizable subgraph of a given simple graph\n"
         "  -A, --arcs       supported arrows in a given graph or directed domain\n"
         "  -L, --local      directed predecessor/successor pruning to a fixed point\n"
         "                   -I, -A and -L take hex rows and emit hex rows\n"
         "  -h, --help       show this help\n"
         "Default: test the loopless simple undirected union for strong regularity.");
}

int main(int argc, char **argv)
{
    const struct option opts[] = {
        {"jobs", required_argument, NULL, 'j'},
        {"order", required_argument, NULL, 'n'},
        {"weighted", no_argument, NULL, 'W'},
        {"interior", no_argument, NULL, 'I'},
        {"arcs", no_argument, NULL, 'A'},
        {"local", no_argument, NULL, 'L'},
        {"degrees", no_argument, NULL, 'd'},
        {"target", no_argument, NULL, 't'},
        {"help", no_argument, NULL, 'h'},
        {0}
    };
    unsigned jobs = 0, n = 0;
    enum action action = inspect_union;
    unsigned modes = 0;
    int opt;
    while ((opt = getopt_long(argc, argv, "j:n:dtWIALh", opts, NULL)) != -1) {
        switch (opt) {
        case 'n': n = (unsigned)number(optarg, 2, max_order, "order"); break;
        case 'j': jobs = (unsigned)number(optarg, 0, 4096, "jobs"); break;
        case 'd': action = raw_degrees; modes++; break;
        case 't': action = make_cover; modes++; break;
        case 'W': action = weighted_cover; modes++; break;
        case 'I': action = interior; modes++; break;
        case 'A': action = arcs; modes++; break;
        case 'L': action = local; modes++; break;
        case 'h': usage(); return 0;
        default: return 2;
        }
    }
    if (modes > 1)
        fail("select one operation");
    bool target = action != inspect_union && action != raw_degrees;
    bool want_cover = action == make_cover || action == weighted_cover;
    struct list input = read_input(argc - optind, argv + optind);
    if (target && !n) {
        n = 2;
        while (n < max_order && (1U << n) < input.count)
            ++n;
    }
    unsigned size = 1U << (n ? n : 4);
    if (target && input.count != size)
        fail("expected 2^order target rows");
    for (size_t i = 0; i < input.count; ++i) {
        const struct bits *row = &input.data[i];
        if (size < 64 && row->limb[0] >> size)
            fail("input value too wide");
        for (unsigned l = (size + 63) / 64; l < max_size / 64; ++l)
            if (row->limb[l])
                fail("input value too wide");
        if (action == interior || want_cover) {
            if (has(row, (unsigned)i))
                fail("self-loop in target");
            for (unsigned j = 0; j < i; ++j)
                if (has(row, j) != has(&input.data[j], (unsigned)i))
                    fail("asymmetric target");
        }
    }

    bool ok = true;
    if (action == local) {
        local_support(input.data, size);
    } else if (target) {
        for (unsigned i = 0; want_cover && i < size; ++i) {
            if (!memcmp(&input.data[i], &(struct bits){0}, sizeof(struct bits))) {
                fprintf(stderr, "No cover. Isolated vertex %u.\n", i);
                ok = false;
                break;
            }
        }
        if (ok)
            ok = realize(input.data, size, jobs, action);
    } else {
        analyze(input, size, action == raw_degrees, jobs);
    }
    free(input.data);
    if (fflush(stdout) || ferror(stdout))
        fail("failed to write stdout");
    return ok ? 0 : 1;
}
