#!/usr/bin/env python3
"""Regenerate all shortest groups from the 280 labeled witnesses, validate
each union using plain Python, and optionally save expanded output."""
from check import ROOT, overlay, parameters, run, target, windows
from concurrent.futures import ThreadPoolExecutor
from functools import reduce
from itertools import combinations
from operator import or_
import argparse
import os
import sys


def key(i, j):
    return 1 << (i*16 + j)


def layer(word):
    # Bit i*16+j represents an undirected pair with i <= j. A loop sets
    # a diagonal bit that a valid target can never contain.
    mask = 0
    for i, j in enumerate(windows(word, 4)):
        mask |= key(min(i, j), max(i, j))
    return mask


def expand(line):
    i, *words = line.split()
    rows = target(int(i))
    assert overlay([int(x, 16) for x in words]) == rows
    assert parameters(rows) == (16, 10, 6, 6)
    mask = sum(key(a, b) for a, b in combinations(range(16), 2) if rows[a] >> b & 1)
    groups, log = run("srg16", "-g", "-m7", "-i", i)
    assert groups.splitlines()[0] == line, (i, log)
    return i, mask, groups


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-j", "--jobs", type=int, default=min(8, os.cpu_count() or 1))
    parser.add_argument("--expand", action="store_true", help="print groups instead of the TSV summary")
    args = parser.parse_args()
    lines = (ROOT / 'results/best.txt').read_text().splitlines()
    assert len(lines) == len({row.split()[0] for row in lines}) == 280
    masks = [layer(w) for w in range(65536)]
    total = 0
    labels = set()
    if not args.expand:
        print("index", "minimum_groups", sep="\t")
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for index, expected, groups in pool.map(expand, lines):
            assert expected not in labels
            labels.add(expected)
            seen = set()
            for row in groups.splitlines():
                i, *words = row.split()
                xs = tuple(sorted(int(w, 16) for w in words))
                assert i == index and len(xs) == len(set(xs)) == 7
                assert reduce(or_, (masks[x] for x in xs)) == expected
                assert xs not in seen
                seen.add(xs)
            if args.expand:
                sys.stdout.write(groups)
            else:
                print(index, len(seen), sep="\t")
            total += len(seen)
    print(f"{len(labels)} labeled graphs, {total} distinct seven-word groups", file=sys.stderr)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with Python assertions enabled")
    main()
