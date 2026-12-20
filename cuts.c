/* Complete bipartite covers by loopless cyclic window words.
 * Build with cc -std=c17 -O3 -march=native cuts.c -o cuts
 * No arguments: exact census through N=16 and bipermutive tables at N=64.
 * --full: also examine all 300540195 balanced cuts at N=32.
 */
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef __BMI2__
#include <immintrin.h>
#endif

static uint32_t compact(uint32_t x)
{
    x = (x | (x >> 1)) & UINT32_C(0x55555555);
#ifdef __BMI2__
    return _pext_u32(x, UINT32_C(0x55555555));
#else
    x = (x | (x >> 1)) & UINT32_C(0x33333333);
    x = (x | (x >> 2)) & UINT32_C(0x0f0f0f0f);
    x = (x | (x >> 4)) & UINT32_C(0x00ff00ff);
    return (x | (x >> 8)) & UINT32_C(0x0000ffff);
#endif
}

static uint32_t advance(uint32_t x, unsigned half)
{
    uint32_t y = compact(x);
    return y | (y << half);
}

static uint32_t retreat(uint32_t x, unsigned half)
{
    x = (x | (x >> half)) & ((UINT32_C(1) << half) - 1);
#ifdef __BMI2__
    x = _pdep_u32(x, UINT32_C(0x55555555));
#else
    x = (x | (x << 8)) & UINT32_C(0x00ff00ff);
    x = (x | (x << 4)) & UINT32_C(0x0f0f0f0f);
    x = (x | (x << 2)) & UINT32_C(0x33333333);
    x = (x | (x << 1)) & UINT32_C(0x55555555);
#endif
    return 3*x;
}

static bool missing_both(uint32_t lost, const uint32_t *allowed, unsigned i)
{
    for (; lost; lost &= lost-1)
        if (!(allowed[__builtin_ctz(lost)] & (UINT32_C(1) << i)))
            return true;
    return false;
}

struct census {
    unsigned local, bipermutive, undirected, both;
};

static void check_cut(unsigned n, uint32_t colors, struct census *totals)
{
    unsigned m = n/2;
    uint32_t full = UINT32_MAX >> (32-n);
    uint32_t adj[32], allow[32];
    for (unsigned i = 0; i < n; i++)
        allow[i] = adj[i] = (colors >> i & 1) ? full ^ colors : colors;

    /* Only delete window choices that lack support. Compare both
     * orientations immediately, even before the other row is filtered. */
    for (unsigned i = 0; i < n; i++) {
        allow[i] &= advance(allow[(i+n-1)%n], m);
        if (!allow[i] || missing_both(adj[i]^allow[i], allow, i))
            return;
    }
    for (unsigned i = n; i-- > 0;) {
        allow[i] &= retreat(allow[(i+1)%n], m);
        if (!allow[i] || missing_both(adj[i]^allow[i], allow, i))
            return;
    }
    totals->local++;
    if (advance(colors, m) == full && retreat(colors, m) == full)
        totals->bipermutive++;

    /* Keep exactly the transitions on walks closing after one lap.
     * State x is the low n/2-state prefix. A window j goes from state
     * j mod (n/2) to state j >> 1. */
    uint32_t actual[32] = {0};
    for (unsigned seed = 0; seed < m; seed++) {
        uint32_t from[32], first = UINT32_C(1) << seed;
        uint32_t next = first | (first << m);
        for (unsigned i = 0; i < n; i++) {
            from[i] = allow[i] & next;
            next = advance(from[i],m);
        }
        if (!(next & first))
            continue;
        next = first;
        for (unsigned i = n; i-- > 0;) {
            next = from[i] & retreat(next,m);
            actual[i] |= next;
        }
    }
    bool both = true;
    for (unsigned i = 0; i < n; i++) {
        if (missing_both(adj[i]^actual[i],actual,i))
            return;
        if (adj[i] != actual[i])
            both = false;
    }
    totals->undirected++;
    totals->both += both;
    printf("  cut 0x%08" PRIx32 "  bidirectional %s\n", colors, both ? "yes" : "no");
}

static void census(unsigned n)
{
    struct census result = {0};
    uint64_t count = 0;
    /* Next mask of the same population. Fix the top vertex in side 0. */
    uint64_t x = (UINT64_C(1) << (n/2)) - 1;
    while (x < (UINT64_C(1) << (n-1))) {
        check_cut(n, (uint32_t)x, &result);
        count++;
        uint64_t low = x & (0-x);
        uint64_t next = x + low;
        x = next | (((next ^ x) / low) >> 2);
    }
    printf("N=%u cuts=%" PRIu64 " after_filter=%u bipermutive_among_survivors=%u "
           "undirected=%u bidirectional=%u\n",
           n, count, result.local, result.bipermutive, result.undirected, result.both);
}

struct optimum {
    unsigned size;
    uint64_t ways;
};

static struct optimum independent(const uint64_t *adj, uint64_t pool)
{
    if (!pool)
        return (struct optimum){0,1};
    unsigned i = (unsigned)__builtin_ctzll(pool);
    pool &= pool-1;
    struct optimum a = independent(adj,pool);
    struct optimum b = independent(adj,pool & ~adj[i]);
    b.size++;
    if (b.size > a.size)
        return b;
    if (a.size == b.size)
        a.ways += b.ways;
    return a;
}

/* Return false exactly when the forced omissions contain an edge.
 * Exit early on discovering such a pair among already simulated seeds. */
static bool seed_test(unsigned n, uint32_t g)
{
    unsigned m = n/2;
    unsigned color[128];
    for (unsigned x = 0; x < n; x++)
        color[x] = (x&1) ^ (x>=m) ^ ((g >> ((x/2)%(m/2)))&1);
    uint8_t owner[128][128];
    uint64_t bad = 0, missing[128][2] = {{0}};
    for (unsigned seed = 0; seed < m; seed++) {
        unsigned v = seed, row[128];
        for (unsigned i = 0; i < n; i++) {
            unsigned j = v | ((1 ^ color[i] ^ color[v])*m);
            owner[i][j] = (uint8_t)seed;
            row[i] = j;
            v = j >> 1;
        }
        if (v == seed)
            continue;
        bad |= UINT64_C(1) << seed;
        for (unsigned i = 0; i < n; i++) {
            unsigned j = row[i];
            if (missing[j][i/64] & (UINT64_C(1) << (i%64)))
                return false;
            missing[i][j/64] |= UINT64_C(1) << (j%64);
        }
    }
    uint64_t graph[64] = {0};
    for (unsigned i = 0; i < n; i++)
        for (unsigned j = 0; j < n; j++)
            if (color[i] != color[j])
                graph[owner[i][j]] |= UINT64_C(1) << owner[j][i];
    uint64_t pool = 0;
    for (unsigned i = 0; i < m; i++) {
        uint64_t bit = UINT64_C(1) << i;
        if (!(bit & bad) && !(graph[i] & (bad | bit)))
            pool |= bit;
    }
    struct optimum best = independent(graph,pool);
    printf("N=%u g=0x%" PRIx32 " nonclosing=%d minimum=%u groups=%" PRIu64 "\n",
           n,g,__builtin_popcountll(bad),m-(unsigned)__builtin_popcountll(bad)-best.size,best.ways);
    return true;
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1],"--full"))) {
        fputs("Usage: cuts [--full]\n",stderr);
        return 2;
    }
    for (unsigned n = 4; n <= (argc == 2 ? 32u : 16u); n *= 2)
        census(n);
    for (unsigned n = 4; n <= 64; n *= 2)
        for (uint32_t g = 0; g < (UINT32_C(1) << (n/4)); g += 2)
            seed_test(n,g);
    /* One selected table at N=128. */
    seed_test(128, UINT32_C(0x33cc33cc));
    return fflush(stdout) || ferror(stdout) ? 1 : 0;
}
