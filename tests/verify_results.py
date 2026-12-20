#!/usr/bin/env python3
"""Verify the shipped minimum groups with independent window and graph code."""
from collections import Counter
import csv
from itertools import groupby
from operator import itemgetter
from catalogue import layer
from check import ROOT, ORIGINAL, overlay, parameters, run, target, windows

RESULTS = ROOT / "results"


def read_tsv(name):
    with (RESULTS / name).open() as f:
        rows = csv.reader(f, delimiter="\t")
        next(rows)
        yield from (tuple(map(int, row)) for row in rows)


def mask(rows):
    return sum(1 << (i*16 + j) for i in range(16)
               for j in range(i+1, 16) if rows[i] >> j & 1)


def main():
    end = hits = possible = 0
    for start, stop, feasible, count in read_tsv("ranges.tsv"):
        assert start == end and start < stop
        hits += count
        possible += feasible
        end = stop
    assert (end, possible, hits) == (10897286400, 180623, 280)
    original = (RESULTS / "original-eight.txt").read_text()
    assert run("srg16", "-g", "-x")[0] == original
    assert overlay(ORIGINAL) == target(3086311584)
    expected = dict(read_tsv("counts.tsv"))
    layers = [layer(w) for w in range(65536)]
    loop = sum(1 << (17*i) for i in range(16))
    sizes = Counter(m.bit_count() for m in layers if not m & loop)
    assert sizes == {16: 13474, 15: 8084, 14: 1687, 13: 193, 12: 15, 11: 1}
    db = [len(set(windows(w, 4))) == 16 for w in range(65536)]
    repeated, debruijn, checked = Counter(), Counter(), {}
    with (RESULTS / "seven.txt").open() as f, (RESULTS / "best.txt").open() as best:
        for index, lines in groupby((row.split() for row in f), itemgetter(0)):
            i = int(index)
            assert i not in checked
            rows = target(i)
            assert parameters(rows) == (16, 10, 6, 6)
            graph = mask(rows)
            seen = set()
            for fields in lines:
                if not seen:
                    assert best.readline().split() == fields
                words = tuple(sorted(int(w, 16) for w in fields[1:]))
                assert len(words) == len(set(words)) == 7 and words not in seen
                seen.add(words)
                merged = shared = 0
                for w in words:
                    shared |= merged & layers[w]
                    merged |= layers[w]
                assert merged == graph
                repeated[shared.bit_count()] += 1
                debruijn[sum(db[w] for w in words)] += 1
            checked[i] = len(seen)
        assert not best.readline()
    assert len(checked) == hits and checked == expected
    assert sum(checked.values()) == 446594
    assert (min(repeated), max(repeated)) == (17, 32)
    assert debruijn == {0: 439920, 1: 6615, 2: 59}
    print(f"Verified {sum(checked.values())} distinct groups on {hits} labeled graphs")
    print("Distinct edges shared by layers per group", dict(sorted(repeated.items())))
    print("De Bruijn words per group", dict(sorted(debruijn.items())))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with Python assertions enabled")
    main()
