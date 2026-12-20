#!/usr/bin/env python3
"""Compare the compressed return map to every actual one-lap trajectory."""
from itertools import combinations
from math import comb
from random import Random
import sys
from check import ROOT, run
sys.path.insert(0, str(ROOT))
from sparse import Lap


def direct(n, changes, lap):
    N = 1 << n
    M = N // 2
    f = sum(1 << j for j in range(n) if comb(n-1, j) % 2)
    colors = [((i & f).bit_count() & 1) ^ (((i >> 1) % (M//2)) in changes)
              for i in range(N)]
    lost = [set() for _ in range(N)]
    moved = {}
    seeds = set(range(1, M, max(1, M//8)))
    track = [set() for _ in range(N)]
    for s in range(M):
        v = s
        labels = []
        for i in range(N):
            if s in seeds:
                track[i].add(v)
            j = v + M * (colors[i] == colors[v])
            labels.append(j)
            v = j >> 1
        if s != v:
            moved[s] = v
            for i, j in enumerate(labels):
                lost[i].add(j)
    assert moved == lap.moved
    assert set.union(*lost) == lap.targets()
    for i, row in enumerate(track):
        assert lap.states(i, seeds) == row
    missing = {(i,j) for i in range(N) for j in lost[i] if i < j and i in lost[j]}
    assert missing == set(lap.missing())
    return not missing


def test_return_maps():
    rng = Random(53)
    for n in range(3, 10):
        count = 1 << (n-2)
        sets = ([{j for j in range(count) if (b >> j) & 1} for b in range(1 << count)]
                if n <= 5 else [set(rng.sample(range(count), rng.randint(0, min(count, 7))))
                                for _ in range(20)])
        for changes in sets:
            lap = Lap(n, changes)
            direct(n, changes, lap)
    for n, changes, closed, missing in [
            (10, [48,124,252], 512, 0), (10, [3,131,207], 496, 296),
            (11, [132,276], 1021, 9), (12, [420,612], 2045, 1),
            (13, [10,1210], 4093, 0)]:
        lap = Lap(n, changes)
        assert len(lap.moved) == (1 << (n-1))-closed, (n, lap.moved)
        assert sum(1 for _ in lap.missing()) == missing
        if n == 13:
            assert lap.moved == {0x4f0:0x5e4,0x5e4:0x5e0,0x5e0:0x4f0}
    assert not Lap(1024, [1 << 1021]).moved
    print("Compressed permutations, lost pairs and order-1024 example passed")


def test_spheres():
    for n in range(3, 7):
        bits = 1 << (n-2)
        mask = sum(1 << k for k in range(n) if comb(n-1,k) % 2)
        g = sum((((2*j) & mask).bit_count() & 1) << j for j in range(bits))
        for mode in [[], ["-u"]]:
            valid = {int(row,16) for row in run("partitions", "-n", n, *mode)[0].split()}
            valid |= {x ^ ((1<<bits)-1) for x in valid}
            for k in range(1, bits+1):
                expected = [ix for ix in combinations(range(bits), k)
                            if g ^ sum(1 << t for t in ix) in valid]
                rows = run("partitions", "-n", n, "-k", k, "-j3", *mode)[0]
                assert [tuple(map(int, row.split())) for row in rows.splitlines()] == expected
    for n in range(3, 13):
        bits = 1 << (n-2)
        for k in {1, 2, bits//2, bits-1, bits}:
            total = comb(bits,k)
            args = ["-n", n, "-k", k]
            if total > 2**63:
                run("partitions", *args, status=2)
                continue
            for rank in [0, total-1]:
                result = run("partitions", *args, "-b", rank, "-e", rank+1)[0].split()
                change = list(range(k)) if not rank else list(range(bits-k,bits))
                assert result == ([] if Lap(n, change).moved else list(map(str, change)))
    for n, k, count in [(8,2,2), (9,2,286), (9,3,854)]:
        args = ["-n", n, "-k", k]
        rows = run("partitions", *args, "-j1")[0]
        assert len(rows.splitlines()) == count
        assert rows == run("partitions", *args, "-j4", "-u")[0]
    print("Exact Hamming spheres, rank ranges and both coverage modes passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run tests with Python assertions enabled")
    test_return_maps()
    test_spheres()
