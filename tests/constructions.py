#!/usr/bin/env python3
"""Check all Pascal groups through 1024 bits and a concrete primitive SRG."""
import random
import sys
from check import ROOT, overlay, parameters, run, windows
from support import support
sys.path.insert(0, str(ROOT))
from construct import extend
from xor import differences


def pascal(n):
    size = 1 << n
    d = n-1
    mask = sum(1 << j for j in range(n) if j & d == j)
    words = [int(x, 16) for x in run("construct", "-n", n)[0].split()]
    assert len(words) == len(set(words)) == size//2
    side = sum(1 << i for i in range(size) if (i & mask).bit_count() & 1)
    rows = [0]*size
    for w in words:
        for i, x in enumerate(windows(w, n)):
            rows[i] |= 1 << x
    for i, row in enumerate(rows):
        assert row == (side if not (side >> i & 1) else ((1 << size)-1)^side)
    for t in (0, 1, size//2-1):
        assert int(run("construct", "-n", n, "-s", t ^ (t >> 1))[0], 16) == words[t]
    if n <= 4:
        legal = {w for w in range(1 << size)
                 if all((rows[i] >> x) & 1 for i, x in enumerate(windows(w, n)))}
        assert legal == set(words)


def extension(n):
    size = 1 << n
    rng = random.Random(n)
    pairs = [(size-1, 0), (0, size-1), (1, 1), (size-2, size//2-1)]
    pairs += [(rng.randrange(size), rng.randrange(size)) for _ in range(20)]
    for i, j in pairs:
        word = int(run("construct", "-n", n, "-i", i, "-x", j)[0], 16)
        assert word == extend(n, i, j)
        labels = windows(word, n)
        assert labels[i] == j
        assert all((x ^ a) & (size//2 + 1) for a, x in enumerate(labels) if a != i)


def rook():
    words = [int(w,16) for w in (ROOT / 'rook256.words').read_text().split()]
    assert len(words) == len(set(words)) == 187
    for mixed, counts in ((False, (32711, 23150)), (True, (56460, 28800))):
        diff = (differences([127, 121, 253, 158], [190, 222, 186, 75]) if mixed
                else differences([1, 2, 4, 8], [16, 32, 64, 128]))
        rows = tuple(sum(1 << (i ^ d) for d in diff) for i in range(256))
        assert parameters(rows) == (256, 225, 196, 210)
        arcs, inside = support("-A", rows, True), support("-I", rows, True)
        assert (sum(x.bit_count() for x in arcs), sum(x.bit_count() for x in inside)//2) == counts
        if mixed:
            assert inside == rows == overlay(words, 8)
            result = run("realize", "-W", data=" ".join(map(hex, rows)))[0]
            assert [int(x, 16) for x in result.split()] == words


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run tests with Python assertions enabled")
    for n in range(2, 11):
        pascal(n)
    for n in range(4, 13):
        extension(n)
    for args in [("-i1",), ("-x3",), ("-s8",), ("-n3", "-i0", "-x4"),
                 ("-i0", "-x16"), ("-i0", "-x1", "-s2")]:
        run("construct", *args, status=2)
    rook()
    print("Pascal groups, constructive witnesses and both 256-vertex labelings passed")
