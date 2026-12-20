/* Explicit cyclic words from the Pascal recurrence, switched tables and prescribed windows. */
#include "cli.h"

#include <getopt.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>

static void emit(const uint64_t *word, uint32_t size, uint64_t toggle)
{
    size_t i = (size + 63) / 64;
    uint64_t mask = UINT64_MAX >> ((64 - size % 64) % 64);
    printf("0x%0*" PRIx64, size < 64 ? (int)(size / 4) : 16,
           (word[--i] ^ toggle) & mask);
    while (i)
        printf("%016" PRIx64, word[--i] ^ toggle);
    putchar('\n');
}

/* e_r(i) = binom(i,r) mod 2 = [i contains every bit of r].
 * Build the mask for the low 6 bits of i. */
static uint64_t basis(unsigned r)
{
    uint64_t mask = UINT64_MAX;
    for (unsigned j = 0; j < 6; ++j) {
        unsigned half = 1u << j;
        if (r & half)
            mask &= ~(UINT64_MAX / ((UINT64_C(1) << half) + 1));
    }
    return mask;
}

static void add_term(uint64_t *word, uint32_t size, unsigned r)
{
    uint64_t mask = basis(r);
    unsigned high = r >> 6;
    for (unsigned i = 0; i < (size + 63)/64; ++i)
        if ((i & high) == high)
            word[i] ^= mask;
}

/* Solve (1+T)^d w = 1 + c(i). For our orders every kernel vector
 * repeats within 64 bits. Consecutive Gray codes change one basis mask. */
static void pascal(uint64_t *word, unsigned n, uint32_t coeff)
{
    uint32_t size = UINT32_C(1) << n;
    unsigned d = n-1;
    uint64_t kernel[32], toggle = 0;
    add_term(word, size, d);
    for (unsigned j = 0; j < n; ++j) {
        if ((j & d) == j)
            add_term(word, size, d + (1u << j));
        if (j < d)
            kernel[j] = basis(j);
    }
    if (coeff != UINT32_MAX) {
        for (; coeff; coeff &= coeff-1)
            toggle ^= kernel[__builtin_ctz(coeff)];
        emit(word, size, toggle);
        return;
    }
    emit(word, size, 0);
    for (uint32_t t = 1; t < size/2; ++t) {
        toggle ^= kernel[__builtin_ctz(t)];
        emit(word, size, toggle);
    }
}

/* Prescribe one window. All other arrows change a high or low label bit.
 * In each progression, write high-bit complements until the first switch,
 * then low-bit complements. The switch bit satisfies both constraints. */
static void extend(uint64_t *word, unsigned n, uint32_t i, uint32_t x)
{
    uint32_t size = UINT32_C(1) << n, d = n-1;
    for (unsigned j = 0; j < n; ++j) {
        uint32_t p = (i+j) & (size-1);
        word[p/64] |= (uint64_t)((x >> j) & 1) << (p%64);
    }
    for (uint32_t r = 1; r <= d; ++r) {
        unsigned switched = 0;
        for (uint32_t t = r+d; t < size; t += d) {
            uint32_t p = (i+t) & (size-1);
            unsigned hi = ((i+t-d) >> d) & 1, lo = p & 1;
            unsigned value = 1 ^ (switched ? lo : hi);
            word[p/64] |= (uint64_t)value << (p%64);
            switched |= hi == lo;
        }
        if (!switched) {
            fputs("internal error, no switch in progression\n", stderr);
            exit(2);
        }
    }
    emit(word, size, 0);
}

struct cut {
    uint32_t size, mask;
    uint64_t *flips;
};

static unsigned color(const struct cut *c, uint32_t x)
{
    uint32_t t = (x >> 1) & (c->size/4-1);
    unsigned change = (unsigned)(c->flips[t/64] >> (t%64)) & 1;
    return (unsigned)__builtin_parity(x & c->mask) ^ change;
}

/* Feedback fixes one new bit. A nonclosing seed contributes no word.
 * Build one entire limb at a time, including the final short limb. */
static int generate(uint64_t *word, unsigned n, uint32_t seed,
                    char **addresses, int count)
{
    const uint32_t N = UINT32_C(1) << n, M = N/2;
    struct cut c = {.size = N, .flips = calloc((N/4+63)/64, sizeof(uint64_t))};
    if (!c.flips) {
        perror("calloc");
        return 2;
    }
    for (unsigned j = 0; j < n; ++j)
        if ((j & (n-1)) == j)
            c.mask |= UINT32_C(1) << j;
    for (int j = 0; j < count; ++j) {
        uint32_t t = (uint32_t)number(addresses[j], 0, N/4-1, "flip");
        uint64_t bit = UINT64_C(1) << (t%64);
        if (c.flips[t/64] & bit) {
            fputs("Duplicate flip address.\n", stderr);
            free(c.flips);
            return 2;
        }
        c.flips[t/64] |= bit;
    }
    int status = 1;
    uint32_t first = seed == UINT32_MAX ? 0 : seed;
    uint32_t stop = seed == UINT32_MAX ? M : seed+1;
    for (uint32_t s = first; s < stop; ++s) {
        uint32_t v = s;
        for (uint32_t base = 0; base < N; base += 64) {
            uint64_t limb = 0;
            unsigned width = N < 64 ? N : 64;
            for (unsigned j = 0; j < width; ++j) {
                limb |= (uint64_t)(v & 1) << j;
                unsigned high = 1 ^ color(&c, base+j) ^ color(&c, v);
                v = (v | high*M) >> 1;
            }
            word[base/64] = limb;
        }
        if (v == s) {
            emit(word, N, 0);
            status = 0;
            if (ferror(stdout))
                break;
        }
    }
    free(c.flips);
    return status;
}

static void usage(void)
{
    puts("Usage: construct [-n ORDER] [-s COEFF | -i SOURCE -x TARGET]\n"
         "       construct -n ORDER [-f ADDRESS ...] [-S SEED]\n"
         "  -f, --flip T     change a Pascal table entry, repeat for distinct T\n"
         "  -S, --seed S     first n-1 bits in recurrence mode, default all\n"
         "With -f or -S, print only closed words in seed order. Exit 1 if none.\n"
         "  -n, --order N    window width 2..30, default 4\n"
         "  -s, --coeff C    emit one Pascal-cut word with kernel coefficients C\n"
         "  -i, --source I   prescribe an arrow at position I (order >= 4)\n"
         "  -x, --target X   window value X, with all other arrows crossing\n"
         "                   the four classes defined by highest and lowest bit\n"
         "By default emit all 2^(N-1) Pascal-cut words in Gray order.\n"
         "Each line has 2^N bits in hex. Arguments accept decimal or 0x hex.");
}

int main(int argc, char **argv)
{
    const struct option opts[] = {
        {"order", required_argument, NULL, 'n'},
        {"flip", required_argument, NULL, 'f'},
        {"seed", required_argument, NULL, 'S'},
        {"coeff", required_argument, NULL, 's'},
        {"source", required_argument, NULL, 'i'},
        {"target", required_argument, NULL, 'x'},
        {"help", no_argument, NULL, 'h'},
        {0}
    };
    unsigned n = 4;
    uint32_t coeff = UINT32_MAX, i = UINT32_MAX, x = UINT32_MAX;
    /* Defer the range check until the order is known. */
    char **addresses = calloc((size_t)argc, sizeof *addresses);
    if (!addresses)
        return 2;
    int count = 0;
    uint32_t seed = UINT32_MAX;
    int opt;
    while ((opt = getopt_long(argc, argv, "n:s:i:x:f:S:h", opts, NULL)) != -1) {
        switch (opt) {
        case 'n': n = (unsigned)number(optarg, 2, 30, "order"); break;
        case 'f': addresses[count++] = optarg; break;
        case 'S': seed = (uint32_t)number(optarg, 0, UINT32_MAX-1, "seed"); break;
        case 's': coeff = (uint32_t)number(optarg, 0, UINT32_MAX-1, "coeff"); break;
        case 'i': i = (uint32_t)number(optarg, 0, UINT32_MAX-1, "source"); break;
        case 'x': x = (uint32_t)number(optarg, 0, UINT32_MAX-1, "target"); break;
        case 'h': free(addresses); usage(); return 0;
        default: free(addresses); return 2;
        }
    }
    uint32_t size = UINT32_C(1) << n;
    int recurrence = count || seed != UINT32_MAX;
    if ((seed != UINT32_MAX && seed >= size/2) ||
        (recurrence && (coeff != UINT32_MAX || i != UINT32_MAX)) ||
        optind != argc || (i == UINT32_MAX) != (x == UINT32_MAX) ||
        (coeff != UINT32_MAX && coeff >= size/2) ||
        (i != UINT32_MAX && (n < 4 || i >= size || x >= size || coeff != UINT32_MAX))) {
        free(addresses);
        fputs("Invalid combination or range. See construct --help.\n", stderr);
        return 2;
    }
    uint64_t *word = calloc((size + 63)/64, sizeof *word);
    if (!word) {
        free(addresses);
        perror("calloc");
        return 2;
    }
    int status = 0;
    if (recurrence)
        status = generate(word, n, seed, addresses, count);
    else if (i == UINT32_MAX)
        pascal(word, n, coeff);
    else
        extend(word, n, i, x);
    free(addresses);
    free(word);
    if (fflush(stdout) || ferror(stdout)) {
        fputs("failed to write stdout\n", stderr);
        return 2;
    }
    return status;
}
