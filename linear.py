#!/usr/bin/env python3
"""Small orders of the affine theorem and two-lap regression checks. Python 3.10+."""
from itertools import product


def windows(word, n, length):
    doubled = word | word << length
    return [(doubled >> i) & ((1 << n) - 1) for i in range(length)]


def rectangles(n):
    """Check all allowed interiors with common exterior for all endpoint choices."""
    N = 1 << n
    legal = {w for w in range(1 << N)
             if all(i != x for i, x in enumerate(windows(w, n, N)))}
    checked = 0
    for d, i in product(range(n), range(N)):
        flips = {0, 1 << i, 1 << ((i+d) % N)}
        flips.add((1 << i) ^ (1 << ((i+d) % N)))
        mask = (1 << max(d-1, 0)) - 1
        found = {((w | w << N) >> (i+1)) & mask for w in legal
                 if all((w ^ f) in legal for f in flips)}
        expected = set(range(mask+1))
        if d == n-1:
            expected.remove((i >> 1) & mask)
        if found != expected:
            raise ArithmeticError((n, d, i, found, expected))
        checked += len(expected)
    print(f"n={n}  verified {checked} endpoint tests")


def two_laps(n):
    N = 1 << n
    h = N//2
    w = sum(1 << j for j in range(2, N+1, 2))
    seq = windows(w, n, 2*N)
    for i, x in enumerate(seq):
        if (x == i % N or x % h == seq[(i+N) % (2*N)] % h or
                x >> 1 != seq[(i+1) % (2*N)] % h):
            raise ArithmeticError((n, i, x))


if __name__ == "__main__":
    for n in (2, 3):
        rectangles(n)
    for n in range(3, 13):
        two_laps(n)
    print("Two-lap obstruction verified for n=3..12")
