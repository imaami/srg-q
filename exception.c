/* Direct verification independent of the sparse and minimum-cover solvers.
 * Build with cc -O3 -std=c17 exception.c -o exception */
#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { n = 13, N = 1u << n, M = N/2, L = N/64 };

static unsigned color(unsigned x)
{
    /* The odd entries of Pascal row 12 are at 0, 4, 8 and 12. */
    unsigned t = (x >> 1) & (N/4-1);
    return (unsigned)__builtin_parity(x & 0x1111u) ^ (t == 10 || t == 1210);
}

static bool optional_omission(unsigned seed)
{
    return seed == 228 || seed == 244 || seed == 480 || seed == 485 || seed == 501;
}

static unsigned image(unsigned s)
{
    switch (s) {
    case 1264: return 1508;
    case 1508: return 1504;
    case 1504: return 1264;
    default: return s;
    }
}

static void emit(const uint64_t *word)
{
    fputs("0x", stdout);
    for (unsigned i = L; i-- > 0;)
        printf("%016" PRIx64, word[i]);
    putchar('\n');
}

int main(int argc, char **argv)
{
    bool words = argc == 2 && !strcmp(argv[1], "--words");
    if (argc != 1 && !words) {
        bool help = argc == 2 && !strcmp(argv[1], "--help");
        fputs("Usage: exception [--words]\n"
              "Check the order-13 counterexample and its minimum cover.\n"
              "With --words, emit the 4088 words in hex on stdout.\n",
              help ? stdout : stderr);
        return help ? 0 : 2;
    }
    FILE *log = words ? stderr : stdout;
    uint64_t (*rows)[L] = calloc(N, sizeof *rows);
    if (!rows)
        return 2;
    unsigned closed = 0, used = 0;
    for (unsigned s = 0; s < M; ++s) {
        uint64_t word[L+1] = {0};
        unsigned v = s;
        for (unsigned i = 0; i < N; ++i) {
            word[i/64] |= (uint64_t)(v&1) << (i%64);
            v = (v + (unsigned)(color(i) == color(v))*M) >> 1;
        }
        if (v != image(s)) {
            fprintf(stderr, "wrong return image at %u\n", s);
            free(rows);
            return 1;
        }
        if (v != s) {
            fprintf(log, "0x%x -> 0x%x\n", s, v);
            continue;
        }
        ++closed;
        bool skip = optional_omission(s);
        word[L] = word[0];
        for (unsigned i = 0; i < N; ++i) {
            unsigned k = i / 64, b = i % 64;
            uint64_t x = word[k] >> b;
            if (b)
                x |= word[k+1] << (64-b);
            unsigned j = (unsigned)x & (N-1);
            if (color(i) == color(j)) {
                fprintf(stderr, "illegal arrow at seed %u phase %u\n", s, i);
                free(rows);
                return 1;
            }
            if (!skip) {
                rows[i][j/64] |= UINT64_C(1) << (j%64);
                rows[j][i/64] |= UINT64_C(1) << (i%64);
            }
        }
        if (!skip) {
            ++used;
            if (words)
                emit(word);
        }
    }
    unsigned edges = 0;
    for (unsigned i = 0; i < N; ++i)
        for (unsigned k = 0; k < L; ++k)
            edges += (unsigned)__builtin_popcountll(rows[i][k]);
    free(rows);
    fprintf(log, "%u closed words, %u selected, %u undirected edges\n", closed, used, edges/2);
    if (fflush(stdout) || ferror(stdout))
        return 2;
    return closed != M-3 || used != M-8 || edges != 2*M*M;
}
