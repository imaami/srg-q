/* All simple graphs obtainable by overlaying loopless cyclic 8-bit words.
 * One bit per undirected edge. Distinct labelings count separately. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { N = 8, WORDS = 1 << N };

struct census {
    uint32_t incident[N];
    uint32_t layers[WORDS];
    unsigned count, graphs;
    unsigned regular[N], strong[N][N][N];
};

static uint32_t layer(const struct census *c, unsigned word)
{
    unsigned doubled = word | (word << N);
    uint32_t mask = 0;
    for (unsigned i = 0; i < N; i++) {
        unsigned j = (doubled >> i) & (N - 1);
        if (i == j)
            return 0;
        mask |= c->incident[i] & c->incident[j];
    }
    return mask;
}

static void classify(struct census *c, uint32_t g)
{
    c->graphs++;
    int edges = __builtin_popcount(g);
    if (edges % (N / 2))
        return;
    int k = edges / (N / 2);
    for (unsigned i = 0; i < N; i++)
        if (__builtin_popcount(g & c->incident[i]) != k)
            return;
    c->regular[k]++;
    if (k == N - 1)
        return;

    unsigned rows[N] = {0};
    for (unsigned i = 0; i < N; i++)
        for (unsigned j = 0; j < i; j++)
            if (g & c->incident[i] & c->incident[j]) {
                rows[i] |= 1u << j;
                rows[j] |= 1u << i;
            }

    int common[2] = {-1, -1};
    for (unsigned i = 0; i < N; i++)
        for (unsigned j = 0; j < i; j++) {
            int *value = &common[(rows[i] >> j) & 1u];
            int n = __builtin_popcount(rows[i] & rows[j]);
            if (*value >= 0 && *value != n)
                return;
            *value = n;
        }
    c->strong[k][common[1]][common[0]]++;
}

/* There is a unique largest realizable subgraph of any allowed edge set. */
static uint32_t interior(const struct census *c, uint32_t allowed)
{
    uint32_t g = 0;
    for (unsigned i = 0; i < c->count; i++) {
        uint32_t m = c->layers[i];
        if ((m & ~allowed) == 0)
            g |= m;
    }
    return g;
}

/* Partition proper subgraphs by their first missing edge. Delete that
 * edge and recompute the interior. Losing any earlier edge means the
 * branch is empty. This visits each union once without a visited set. */
static void visit(struct census *c, uint32_t graph, uint32_t todo)
{
    classify(c, graph);
    while (todo) {
        uint32_t edge = todo & -todo;
        todo ^= edge;
        uint32_t child = interior(c, graph ^ edge);
        if (child && !((graph ^ child) & (edge - 1)))
            visit(c, child, child & todo);
    }
}

int main(int argc, char **argv)
{
    if (argc != 1) {
        if (argc == 2 && (!strcmp(argv[1], "-h") || !strcmp(argv[1], "--help"))) {
            puts("Usage: census\nEnumerate unions of loopless cyclic 8-bit layers.");
            return 0;
        }
        fputs("Usage: census\n", stderr);
        return 2;
    }
    struct census c = {0};
    uint32_t bit = 1;
    for (unsigned i = 0; i < N; i++)
        for (unsigned j = 0; j < i; j++, bit <<= 1) {
            c.incident[i] |= bit;
            c.incident[j] |= bit;
        }
    for (unsigned w = 0; w < WORDS; w++) {
        uint32_t mask = layer(&c, w);
        if (!mask)
            continue;
        unsigned i = 0;
        while (i < c.count && c.layers[i] != mask)
            i++;
        if (i == c.count)
            c.layers[c.count++] = mask;
    }
    uint32_t root = interior(&c, UINT32_MAX);
    visit(&c, root, root);
    printf("%u distinct loopless layers, %u nonempty labeled unions\n", c.count, c.graphs);
    printf("Regular graphs by degree (including K8): {");
    const char *sep = "";
    for (unsigned k = 1; k < N; k++)
        if (c.regular[k]) {
            printf("%s%u: %u", sep, k, c.regular[k]);
            sep = ", ";
        }
    printf("}\nNontrivial strongly regular graphs: {");
    sep = "";
    for (unsigned k = 1; k < N; k++)
        for (unsigned a = 0; a < N; a++)
            for (unsigned b = 0; b < N; b++)
                if (c.strong[k][a][b]) {
                    printf("%s(%u, %u, %u, %u): %u", sep, N, k, a, b, c.strong[k][a][b]);
                    sep = ", ";
                }
    puts("}");
    return fflush(stdout) || ferror(stdout) ? EXIT_FAILURE : EXIT_SUCCESS;
}
