/* Classify every order-13 double flip. All worker masks are private. */
#include "cli.h"
#include <errno.h>
#include <getopt.h>
#include <stdbool.h>
#include <string.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

enum { N = 8192, M = N/2, H = M/2, period = 16 };

struct scan {
    uint16_t basis[H][period], dir[period], base[N], back[M];
    uint16_t moving[M], label[M];
    uint64_t seen[N*(N/64)];
    unsigned a,b;
};

static unsigned parity(unsigned x)
{
    return (unsigned)__builtin_parity(x & 0x1111u);
}

static unsigned inverse(unsigned x)
{
    return ((2*x) & (M-1)) | parity(2*x);
}

static void prepare(struct scan *s)
{
    for (unsigned j = 0, v = 1; j < period; ++j, v = inverse(v))
        s->dir[j] = (uint16_t)v;
    for (unsigned a = 0; a < H; ++a)
        for (unsigned j = 0, v = 2*a; j < period; ++j, v = inverse(v))
            s->basis[a][j] = (uint16_t)v;
    unsigned offset = 0;
    for (unsigned j = 0; j < N; ++j) {
        s->base[j] = (uint16_t)offset;
        if (!parity(j))
            offset ^= s->dir[j % period];
    }
}

/* In Pascal seed coordinates each switch exchanges two output labels.
 * Move to the next pulse in the external coloring, then translate. */
static unsigned movers(struct scan *s)
{
    for (unsigned i = 0; i < M; ++i)
        s->back[i] = (uint16_t)i;
    const unsigned stop[] = {2*s->a, 2*s->a+1, 2*s->b, 2*s->b+1,
                             M+2*s->a, M+2*s->a+1, M+2*s->b, M+2*s->b+1, N-1};
    unsigned i = 0, shift = 0;
    for (unsigned k = 0; k < 9; ++k) {
        for (; i <= stop[k]; ++i) {
            unsigned j = i % period, d = s->dir[j], q = shift ^ s->base[i];
            unsigned x = q ^ s->basis[s->a][j], y = q ^ s->basis[s->b][j];
            uint16_t u = s->back[x], v = s->back[y];
            s->back[x] = s->back[x ^ d];
            s->back[y] = s->back[y ^ d];
            s->back[x ^ d] = u;
            s->back[y ^ d] = v;
        }
        if (k < 8)
            shift ^= s->dir[stop[k] % period];
    }
    unsigned count = 0;
    for (unsigned seed = 0; seed < M; ++seed)
        count += s->back[seed] != seed;
    return count;
}

/* A missing unordered edge is a reciprocal pair among moving proposals.
 * Process square prefixes first. Any early failure is conclusive, but
 * accepting a cut always requires checking the entire square. */
static bool square(struct scan *s, unsigned count, unsigned limit)
{
    uint16_t states[M];
    memcpy(states, s->moving, count * sizeof *states);
    unsigned stride = limit / 64;
    for (unsigned i = 0; i < limit; ++i) {
        uint64_t *row = s->seen + i * stride;
        memset(row, 0, stride * sizeof *row);
        unsigned bias = (s->label[i % M] & M) ^ (i < M ? M : 0);
        for (unsigned k = 0; k < count; ++k) {
            unsigned j = s->label[states[k]] ^ bias;
            states[k] = (uint16_t)(j >> 1);
            if (j >= limit)
                continue;
            if (j > i)
                row[j/64] |= UINT64_C(1) << (j % 64);
            else if (s->seen[j*stride + i/64] & (UINT64_C(1) << (i % 64)))
                return false;
        }
    }
    return true;
}

static void switch_label(struct scan *s, unsigned t)
{
    s->label[2*t] ^= M;
    s->label[2*t+1] ^= M;
}

static bool undirected(struct scan *s, unsigned count)
{
    unsigned k = 0;
    for (unsigned v = 0; v < M; ++v)
        if (s->back[v] != v)
            s->moving[k++] = (uint16_t)v;
    switch_label(s, s->a);
    switch_label(s, s->b);
    bool ok = true;
    unsigned limit = 128;
    while (limit < N && limit * count < 2 * N)
        limit *= 2;
    for (;;) {
        ok = square(s, count, limit);
        if (!ok || limit == N)
            break;
        limit = limit < N/4 ? 4*limit : N;
    }
    switch_label(s, s->a);
    switch_label(s, s->b);
    return ok;
}

struct result {
    unsigned short a, b, moves;
};

struct job {
    _Alignas(64) unsigned total, identity, three, length, cursor;
    struct result *hits;
    size_t capacity;
    struct scan *scratch;
};

static void run(void *context, unsigned id, unsigned jobs)
{
    struct job *job = (struct job *)context + id;
    struct scan *s = job->scratch;
    prepare(s);
    for (unsigned i = 0; i < M; ++i)
        s->label[i] = (uint16_t)(i | (parity(i)*M));
    for (s->a = id; s->a < H; s->a += jobs) {
        for (s->b = s->a+1; s->b < H; ++s->b) {
            ++job->total;
            unsigned count = movers(s);
            if (!count) {
                ++job->identity;
                continue;
            }
            job->three += count == 3;
            if (count > M/2-1 || s->back[1] != 1 || !undirected(s, count))
                continue;
            if (job->length == job->capacity) {
                job->capacity = job->capacity ? 2 * job->capacity : 64;
                void *p = realloc(job->hits, sizeof *job->hits * job->capacity);
                if (!p) {
                    perror("pairscan");
                    exit(2);
                }
                job->hits = p;
            }
            job->hits[job->length++] = (struct result){
                (unsigned short)s->a, (unsigned short)s->b, (unsigned short)count};
        }
    }
}

int main(int argc, char **argv)
{
    const struct option opts[] = {
        {"jobs", required_argument, NULL, 'j'},
        {"help", no_argument, NULL, 'h'}, {0}
    };
    unsigned requested = 0;
    int opt;
    while ((opt = getopt_long(argc, argv, "j:h", opts, NULL)) != -1) {
        if (opt == 'h') {
            puts("Usage: pairscan [-j JOBS]\n"
                 "Test every order-13 pair of Pascal switches. Print only\n"
                 "undirected-only solutions as address address moved-seeds.");
            return 0;
        }
        if (opt != 'j')
            return 2;
        requested = (unsigned)number(optarg, 0, 4096, "jobs");
    }
    if (optind < argc)
        return 2;
    unsigned jobs = job_count(requested, H);
    struct job *j = aligned_alloc(64, sizeof *j * jobs);
    if (!j)
        return 2;
    unsigned active = 0;
    for (; active < jobs; ++active) {
        j[active] = (struct job){.scratch=malloc(sizeof(struct scan))};
        if (!j[active].scratch)
            break;
    }
    int err = active != jobs ? ENOMEM : parallel(jobs, run, j);
    if (!err) {
        unsigned total = 0, closed = 0, three = 0, hits = 0;
        for (unsigned t = 0; t < jobs; ++t) {
            total += j[t].total;
            closed += j[t].identity;
            three += j[t].three;
            hits += j[t].length;
        }
        for (unsigned a = 0; a < H; ++a) {
            struct job *p = &j[a%jobs];
            while (p->cursor < p->length && p->hits[p->cursor].a == a) {
                struct result item = p->hits[p->cursor++];
                printf("%u %u %u\n", (unsigned)item.a, (unsigned)item.b, (unsigned)item.moves);
            }
        }
        fprintf(stderr, "candidates %u closed %u three %u undirected-only %u\n",
                total, closed, three, hits);
    } else {
        fprintf(stderr, "pairscan: %s\n", strerror(err));
    }
    for (unsigned t = 0; t < active; ++t) {
        free(j[t].scratch);
        free(j[t].hits);
    }
    free(j);
    return err || fflush(stdout) || ferror(stdout) ? 2 : 0;
}
