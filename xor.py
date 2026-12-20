#!/usr/bin/env python3
"""Check realizability of two binary labelings of the 16x16 anti-rook graph."""
import argparse


def span(basis):
    values = {0}
    for x in basis:
        values |= {x ^ y for y in values}
    return values


def differences(a, b):
    u, v = span(a), span(b)
    if len(u) != 16 or len(v) != 16 or u & v != {0}:
        raise ArithmeticError("expected complementary four-dimensional spaces")
    return set(range(256)) - (u | v)


def check(diff):
    # Rows of a Boolean reachability relation use one bit per initial state.
    forward = [[1 << i for i in range(128)]]
    for i in range(256):
        row = [0] * 128
        for d in diff:
            x = i ^ d
            row[x >> 1] |= forward[-1][x & 127]
        forward.append(row)
    back = forward[0]
    arcs, edges = 0, set()
    for i in reversed(range(256)):
        row = [0] * 128
        for d in diff:
            x = i ^ d
            row[x & 127] |= back[x >> 1]
            if forward[i][x & 127] & back[x >> 1]:
                arcs += 1
                edges.add((min(i, x), max(i, x)))
        back = row
    return arcs, len(edges)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", action="store_true", help="emit hex target rows")
    args = parser.parse_args()
    good = differences([127, 121, 253, 158], [190, 222, 186, 75])
    if args.rows:
        for i in range(256):
            print(hex(sum(1 << (i ^ d) for d in good)))
    else:
        plain = differences([1, 2, 4, 8], [16, 32, 64, 128])
        for name, diff, expected in [("mixed", good, (56460, 28800)),
                                    ("plain", plain, (32711, 23150))]:
            result = check(diff)
            print(name, "arcs and undirected edges", result)
            if result != expected:
                raise ArithmeticError("unexpected arc or edge count")
