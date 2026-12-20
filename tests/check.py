#!/usr/bin/env python3
"""Independent regression checks. Python 3.10+ standard library only."""
import argparse
import hashlib
from itertools import combinations
from pathlib import Path
import random
import subprocess

ROOT = Path(__file__).resolve().parents[1]
ORIGINAL = (0xd531, 0xe286, 0x9e7c, 0x25f9, 0x0754, 0x22df, 0xa334, 0x0b04)
GROUPS_SHA256 = "60300b5005eeaa47a8c85b2bed7991f040a564b51f5d21cb8ba73301eecaf11c"


def run(name, *args, data="", status=0):
    p = subprocess.run([ROOT / name, *map(str, args)], text=True, input=data,
                       capture_output=True)
    if p.returncode != status:
        raise RuntimeError((name, args, p.returncode, p.stderr))
    return p.stdout, p.stderr


def windows(word, n):
    size = 1 << n
    assert 0 <= word < 1 << size
    x = word | word << size
    return tuple((x >> i) & (size-1) for i in range(size))


def overlay(words, n=4):
    rows = [0] * (1 << n)
    for word in words:
        for i, j in enumerate(windows(word, n)):
            assert i != j
            rows[i] |= 1 << j
            rows[j] |= 1 << i
    return tuple(rows)


def parameters(rows):
    degree = {x.bit_count() for x in rows}
    counts = [set(), set()]
    for i, j in combinations(range(len(rows)), 2):
        counts[(rows[i] >> j) & 1].add((rows[i] & rows[j]).bit_count())
    assert len(degree) == len(counts[0]) == len(counts[1]) == 1
    return len(rows), degree.pop(), counts[1].pop(), counts[0].pop()


def target(index):
    # Recover the labeled graph via its complement. Five singletons
    # and ten pairs. Pair-pair adjacency in the complement is disjointness.
    rank = index * 982451653 % 10897286400
    choice, perm = divmod(rank, 3628800)
    singles = sorted(sum(1 << x for x in c)
                     for c in combinations(range(1, 16), 5))[choice]
    labels = [frozenset()]
    ids = [3, 5, 6, 7, 9, 10, 11, 12, 13, 14]
    for i in range(1, 16):
        if singles >> i & 1:
            labels.append(frozenset({(singles & ((1 << i)-1)).bit_count()}))
        else:
            perm, j = divmod(perm, len(ids))
            x = ids[j]
            ids[j] = ids[-1]
            ids.pop()
            if x.bit_count() == 3:
                labels.append(frozenset({4, (15 ^ x).bit_length()-1}))
            else:
                labels.append(frozenset(k for k in range(4) if x >> k & 1))
    return tuple(sum(1 << j for j, b in enumerate(labels)
                     if i != j and len(a ^ b) in (2, 3))
                 for i, a in enumerate(labels))


def srg16():
    original = overlay(ORIGINAL)
    assert parameters(original) == (16, 10, 6, 6)
    assert run("realize", *map(hex, ORIGINAL))[0].strip() == "SRG(16, 10, 6, 6)"
    assert not run("srg16", "-x", "-m7")[0]
    assert not run("srg16", "-x", "-d", "-m80")[0]
    lines, log = run("srg16", "-x", "-g")
    assert "minimum groups 101" in log
    groups = {tuple(sorted(int(x, 16) for x in line.split())) for line in lines.splitlines()}
    assert len(groups) == len(lines.splitlines()) == 101
    assert tuple(sorted(ORIGINAL)) in groups
    assert all(len(g) == len(set(g)) == 8 and overlay(g) == original for g in groups)
    begin, end = 57904591, 57904643
    args = ["-m7", "-g", "-b", begin, "-e", end]
    a = run("srg16", "-j1", *args)
    assert a == run("srg16", "-j4", *args)
    assert len(a[0].splitlines()) == 8
    for line in a[0].splitlines():
        index, *words = line.split()
        assert int(index) == 57904626 and len(words) == 7
        assert overlay([int(w, 16) for w in words]) == target(int(index))
    assert not run("srg16", "-i57904626", "-m6")[0]
    assert not run("srg16", "-i57904626", "-gc")[0]
    run("srg16", "-i10897286400", status=2)
    run("srg16", "-x", "-i0", status=2)
    # Force list expansion, then compare the serial and parallel merges.
    a = run("srg16", "-a", "-m80", "-e2000000", "-j1")
    assert a == run("srg16", "-a", "-m80", "-e2000000", "-j4")
    assert len(a[0].splitlines()) == 28
    for line in a[0].splitlines():
        i, *words = line.split()
        assert overlay([int(w, 16) for w in words]) == target(int(i))
    print("16-bit minimum covers and ordered reductions passed")


def general(full):
    rng = random.Random(37)
    for n in range(2, 11 if full else 9):
        size = 1 << n
        words = [rng.getrandbits(size) for _ in range(17)]
        actual = run("realize", "-d", "-n", n, *map(hex, words))[0]
        counts = [0] * size
        for w in words:
            for j in windows(w, n):
                counts[j] += 1
        assert list(map(int, actual.splitlines()[1].split()[1:])) == counts
        assert all(counts[2*v] + counts[2*v+1] == counts[v] + counts[v+size//2]
                   for v in range(size//2))
        mask = sum(1 << j for j in range(n) if j & (n-1) == j)
        side = sum(1 << i for i in range(size) if (i & mask).bit_count() & 1)
        rows = tuple(side if not side >> i & 1 else ((1 << size)-1) ^ side
                     for i in range(size))
        data = " ".join(map(hex, rows))
        cover = run("realize", "-t", "-j1", data=data)[0]
        assert cover == run("realize", "-t", "-j4", data=data)[0]
        assert overlay([int(w, 16) for w in cover.split()], n) == rows
        expected = f"SRG({size}, {size//2}, 0, {size//2})"
        assert run("realize", "-n", n, "-j4", data=cover)[0].strip() == expected
    run("realize", "-n3", "100", status=2)
    run("realize", "0", status=2)
    run("realize", "-t", "2", "0", "0", "0", status=2)
    run("realize", "-t", "0", "0", "0", "0", status=1)
    run("realize", "-t", "2", "1", "8", "4", status=1)
    print("Cyclic windows, directed indegrees and target reconstruction passed")


def other(full):
    text = run("census")[0]
    assert "610182 nonempty" in text
    assert "{(8, 4, 0, 4): 1, (8, 6, 4, 6): 69}" in text
    for n, result in [(3, [0]), (4, [6]), (5, [0]), (6, [0x54aa, 0x552a, 0x55aa])]:
        a = run("partitions", "-n", n, "-j1")
        assert a == run("partitions", "-n", n, "-j4")
        assert [int(x, 16) for x in a[0].split()] == result
    assert run("partitions", "-s", "-n8")[0].split() == ["31", "32"]
    assert run("partitions", "-n8", "-b", (1 << 63)-211, "-e", 1 << 63)[0] == ""
    if full:
        assert run("partitions", "-n7")[0].strip() == "0x33cc33cc"
    print("8-vertex census and partition search passed")
    a = run("groups", "-j1")
    assert a == run("groups", "-j4")
    assert hashlib.sha256(a[0].encode()).hexdigest() == GROUPS_SHA256
    assert len(a[0].splitlines()) == 85173
    assert "size 7: 98" in a[1] and "size 6: 85075" in a[1]
    assert not run("groups", "-m8", "-c")[0]
    print("32-bit groups match the original Python output byte for byte")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run tests with Python assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    srg16()
    general(args.full)
    other(args.full)
