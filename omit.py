#!/usr/bin/env python3
"""Independent verifier for the order-13 cut and both order-6 examples.

It uses only the trajectories themselves, without an inverse owner table,
a seed graph solver or a maximum-clique package.
"""
from collections import Counter
from itertools import combinations
from math import comb


def verify(n, switches, expected_moving, expected_omissions):
    size = 1 << n
    half = size >> 1
    mask = sum((comb(n-1, i) % 2) << i for i in range(n))
    color = [((mask & x).bit_count() % 2) ^ ((x // 2) % (half // 2) in switches)
             for x in range(size)]

    def proposals(seed):
        x = seed
        labels = []
        for source_color in color:
            if source_color == color[x]:
                x += half
            labels.append(x)
            x >>= 1
        return labels, x

    def conflict(left, right):
        return any(right[j] == i for i, j in enumerate(left))

    moving = {}
    for s in expected_moving:
        labels, end = proposals(s)
        if end == s or conflict(labels, labels):
            raise ArithmeticError(("bad moving seed", s))
        moving[s] = labels
    if any(conflict(a, b) for a, b in combinations(moving.values(), 2)):
        raise ArithmeticError("mandatory omissions conflict")

    optional = {}
    looped = 0
    for s in range(half):
        if s in moving:
            continue
        labels, end = proposals(s)
        if end != s:
            raise ArithmeticError(("unexpected moving seed", s))
        if conflict(labels, labels):
            looped += 1
        elif not any(conflict(labels, other) for other in moving.values()):
            optional[s] = labels

    seeds = sorted(optional)
    veto = [0] * len(seeds)
    for i, j in combinations(range(len(seeds)), 2):
        if conflict(optional[seeds[i]], optional[seeds[j]]):
            veto[i] |= 1 << j
            veto[j] |= 1 << i

    if n == 13:
        # Compact certificate independent of the exhaustive subset loop.
        classes = ((228, 1605, 1608, 1616, 1736, 2555, 2810, 3113),
                   (234, 244, 2599, 2795), (480, 2536, 3324), (501, 1680, 2523))
        if sorted([485] + [v for part in classes for v in part]) != seeds:
            raise ArithmeticError("wrong class partition")
        for part in classes:
            for a, b in combinations(part, 2):
                if not conflict(optional[a], optional[b]):
                    raise ArithmeticError(("compatible in one class", a, b))
        neighbors = [t for t in seeds if t != 485 and
                     not conflict(optional[485], optional[t])]
        if neighbors != [228, 244, 480, 501, 2599]:
            raise ArithmeticError(("wrong neighborhood", neighbors))
        for t in (244, 480, 501):
            if not conflict(optional[t], optional[2599]):
                raise ArithmeticError(("missing conflict", t))
        for a, b in combinations((228, 244, 480, 485, 501), 2):
            if conflict(optional[a], optional[b]):
                raise ArithmeticError(("unexpected conflict", a, b))

    counts = Counter()
    best = set()
    maximum = -1
    for subset in range(1 << len(seeds)):
        rest = subset
        while rest:
            i = (rest & -rest).bit_length() - 1
            rest &= rest - 1
            if rest & veto[i]:
                break
        else:
            k = subset.bit_count()
            counts[k] += 1
            if k > maximum:
                maximum = k
                best.clear()
            if k == maximum:
                best.add(tuple(s for i, s in enumerate(seeds) if (subset >> i) & 1))
    if best != set(expected_omissions):
        raise ArithmeticError(("wrong optimal omissions", best))
    print(f"n={n} flips={switches} moving={len(moving)} looped_closed={looped} "
          f"optional={len(seeds)} minimum={half-len(moving)-maximum}")
    print("optional seeds", seeds)
    print("groups by extra omissions", sorted(counts.items()))
    print("optimal extra omissions", sorted(best))


if __name__ == "__main__":
    verify(6, (8,), (), ((0, 25), (17, 23), (0, 12)))
    verify(6, (7,), (), ((13, 31), (6, 23)))
    verify(13, (10, 1210), (1264, 1504, 1508), ((228, 244, 480, 485, 501),))
