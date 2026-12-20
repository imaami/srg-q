#!/usr/bin/env python3
"""Check all single-edge deletions in the finite part of the proof."""
from itertools import combinations
from support import support


def verify(n):
    size = 1 << n
    complete = [((1 << size)-1) ^ (1 << i) for i in range(size)]
    count = 0
    for i, j in combinations(range(size), 2):
        rows = complete.copy()
        rows[i] ^= 1 << j
        rows[j] ^= 1 << i
        if support("-I", rows) != tuple(rows):
            raise ArithmeticError((n, i, j))
        count += 1
    print(f"N={size} verified {count} deletions", flush=True)


if __name__ == "__main__":
    for n in range(3,8):
        verify(n)
