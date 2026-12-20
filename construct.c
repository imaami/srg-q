/* Explicit cyclic words from two all-order constructions. */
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

static void usage(void)
{
    puts("Usage: construct [-n ORDER] [-s COEFF | -i SOURCE -x TARGET]\n"
         "  -n, --order N    window width 2..30, default 4\n"
         "  -s, --coeff C    emit one Pascal-cut word with kernel coefficients C\n"
         "  -i, --source I   prescribe an arrow at position I (order >= 4)\n"
         "  -x, --target X   window value X, with all other arrows crossing\n"
         "                   the four classes defined by highest and lowest bit\n"
         "With no -s or -i, emit all 2^(N-1) Pascal-cut words in Gray order.\n"
         "Each line has 2^N bits in hex. Arguments accept decimal or 0x hex.");
}

int main(int argc, char **argv)
{
    const struct option opts[] = {
        {"order", required_argument, NULL, 'n'},
        {"coeff", required_argument, NULL, 's'},
        {"source", required_argument, NULL, 'i'},
        {"target", required_argument, NULL, 'x'},
        {"help", no_argument, NULL, 'h'},
        {0}
    };
    unsigned n = 4;
    uint32_t coeff = UINT32_MAX, i = UINT32_MAX, x = UINT32_MAX;
    int opt;
    while ((opt = getopt_long(argc, argv, "n:s:i:x:h", opts, NULL)) != -1) {
        switch (opt) {
        case 'n': n = (unsigned)number(optarg, 2, 30, "order"); break;
        case 's': coeff = (uint32_t)number(optarg, 0, UINT32_MAX-1, "coeff"); break;
        case 'i': i = (uint32_t)number(optarg, 0, UINT32_MAX-1, "source"); break;
        case 'x': x = (uint32_t)number(optarg, 0, UINT32_MAX-1, "target"); break;
        case 'h': usage(); return 0;
        default: return 2;
        }
    }
    uint32_t size = UINT32_C(1) << n;
    if (optind != argc || (i == UINT32_MAX) != (x == UINT32_MAX) ||
        (coeff != UINT32_MAX && coeff >= size/2) ||
        (i != UINT32_MAX && (n < 4 || i >= size || x >= size || coeff != UINT32_MAX))) {
        fputs("Invalid combination or range. See construct --help.\n", stderr);
        return 2;
    }
    uint64_t *word = calloc((size + 63)/64, sizeof *word);
    if (!word) {
        perror("calloc");
        return 2;
    }
    if (i == UINT32_MAX)
        pascal(word, n, coeff);
    else
        extend(word, n, i, x);
    free(word);
    if (fflush(stdout) || ferror(stdout)) {
        fputs("failed to write stdout\n", stderr);
        return 2;
    }
    return 0;
}
