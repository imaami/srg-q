#!/usr/bin/env python3
"""Independent checks for labeled targets, cyclic support and local pruning."""
from itertools import combinations
import random

from check import ORIGINAL, overlay, run, target, windows


def support(mode, rows, parallel=False):
    data = "\n".join(map(hex, rows))
    result = run("realize", mode, "-j1", data=data)
    if parallel:
        assert result == run("realize", mode, "-j4", data=data)
    return tuple(int(s, 16) for s in result[0].splitlines())


def local(rows):
    # Synchronous set intersections, independent of the C deletion order.
    size = len(rows)
    half = size // 2
    sets = [{j for j in range(size) if row >> j & 1} for row in rows]
    while True:
        heads = [{x >> 1 for x in s} for s in sets]
        tails = [{x % half for x in s} for s in sets]
        kept = [{x for x in s if x % half in heads[i-1]
                 and x >> 1 in tails[(i+1) % size]} for i, s in enumerate(sets)]
        if kept == sets:
            return tuple(sum(1 << x for x in s) for s in sets)
        sets = kept


def brute(n, rows, simple):
    size = 1 << n
    arcs = [0] * size
    words = []
    for word in range(1 << size):
        labels = windows(word, n)
        if all(rows[i] >> x & 1 for i, x in enumerate(labels)):
            words.append(word)
            for i, x in enumerate(labels):
                arcs[i] |= 1 << x
    assert support("--arcs", rows) == tuple(arcs)
    assert support("--local", rows) == local(rows)
    if simple:
        inside = overlay(words, n)
        assert support("--interior", rows) == inside
        assert support("-I", inside) == inside
        if words and tuple(rows) == inside:
            found = run("realize", "-W", data=" ".join(map(hex, rows)))[0]
            weighted = [int(x, 16) for x in found.split()]
            assert overlay(weighted, n) == inside
            # Reconstruct the pivot order and test the max-plus objective
            # independently against every legal word, including two-cycles.
            missing = list(rows)
            for w in weighted:
                i, j = next((a,b) for a in range(size) for b in range(a)
                            if (missing[a] >> b) & 1)
                def score(candidate):
                    labels = windows(candidate, n)
                    if labels[i] != j and labels[j] != i:
                        return -1
                    return sum((missing[a] >> x) & 1 for a,x in enumerate(labels))
                assert score(w) == max(map(score, words))
                for a, x in enumerate(windows(w, n)):
                    missing[a] &= ~(1 << x)
                    missing[x] &= ~(1 << a)
        else:
            assert not run("realize", "-W", data=" ".join(map(hex, rows)), status=1)[0]
    return words


def small():
    # All 64 simple graphs on four vertices, including isolated vertices.
    for mask in range(64):
        rows = [0] * 4
        for k, (i, j) in enumerate(combinations(range(4), 2)):
            if mask >> k & 1:
                rows[i] |= 1 << j
                rows[j] |= 1 << i
        brute(2, rows, True)
    rng = random.Random(935)
    for _ in range(16):
        rows = [0] * 8
        for i, j in combinations(range(8), 2):
            if rng.randrange(4):
                rows[i] |= 1 << j
                rows[j] |= 1 << i
        brute(3, rows, True)
        # Directed domains may be asymmetric and include loops.
        brute(3, [rng.randrange(256) for _ in range(8)], False)
    for flags in ("-IA", "-Lt", "-dA"):
        run("realize", flags, "0", "0", "0", "0", status=2)
    run("realize", "-I", "1", "0", "0", "0", status=2)
    run("realize", "-I", "2", "0", "0", "0", status=2)
    print("Small directed domains and simple graphs agree with exhaustive words")


def labels():
    for flag, rows, count, edges in [
            ("-i0", target(0), 111, 65),
            ("-i57904626", target(57904626), 212, 80),
            ("-x", overlay(ORIGINAL), 142, 80)]:
        words = brute(4, rows, True)
        assert len(words) == count
        assert sum(r.bit_count() for r in overlay(words)) == 2 * edges
        for mode, values in [("--rows", rows), ("--layers", words)]:
            expected = "".join(f"0x{x:04x}\n" for x in values)
            assert run("srg16", mode, flag)[0] == expected
    for flag in ("-r", "-l"):
        run("srg16", flag, status=2)
        assert run("srg16", flag, "-i3086311584") == run("srg16", flag, "-x")
    run("srg16", "-rlx", status=2)
    print("16-bit labels and all legal layers agree, including an impossible cover")


def two_laps(n):
    size = 1 << n
    # A true single lap whose only possible initial state is the last
    # bit in the last seed block. Directed support permits the final loop.
    ones = (1 << (size-1),) * size
    assert support("-A", ones, True) == ones
    # One cycle of length 2*size, projected onto positions modulo size.
    word = sum(1 << i for i in range(2, size+1, 2))
    labels = [x % size for x in windows(word, n+1)]
    rows = tuple((1 << labels[i]) | (1 << labels[i+size]) for i in range(size))
    assert all(r.bit_count() == 2 and not r >> i & 1 for i, r in enumerate(rows))
    assert support("-L", rows, True) == rows
    assert support("-A", rows, True) == (0,) * size


def matchings(n):
    size = 1 << n
    full = (1 << size) - 1
    for shift in (2, size // 2):
        rows = tuple(full ^ (1 << i) ^ (1 << (i ^ shift)) for i in range(size))
        inside = support("-I", rows, True)
        arcs = support("-A", rows, True)
        relaxed = support("-L", rows, True)
        if shift == 2:
            assert inside == arcs == relaxed == rows
        else:
            a = -8 * pow(3, -1, size) % size
            b = (2*a+3) % size
            assert rows[a] >> b & 1 and rows[b] >> a & 1
            for result in (inside, arcs, relaxed):
                assert not (result[a] >> b & 1 or result[b] >> a & 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run tests with Python assertions enabled")
    small()
    labels()
    for order in range(3, 11):
        two_laps(order)
        if order >= 4:
            matchings(order)
    print("Two-lap obstruction and both matching labelings passed through order 10")
