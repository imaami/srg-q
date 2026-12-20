#!/usr/bin/env python3
"""Exact closure of sparse changes to the Pascal cut, without a full lap."""
import argparse
from dataclasses import dataclass
from switches import pascal_mask


@dataclass
class Action:
    """Apply a finite permutation, then XOR a translation."""
    change: dict[int, int]
    shift: int = 0

    def apply(self, x):
        return self.change.get(x, x) ^ self.shift

    def then(self, other):
        if not self.change and not self.shift:
            return other
        if not other.change and not other.shift:
            return self
        keys = self.change.keys() | {v ^ self.shift for v in other.change}
        out = {}
        for x in keys:
            v = self.apply(x)
            y = other.change.get(v, v) ^ self.shift
            if y != x:
                out[x] = y
        return Action(out, self.shift ^ other.shift)


def swap(back, x, y):
    """Update an inverse permutation when its two output labels exchange."""
    a, b = back.get(x, x), back.get(y, y)
    if x == b:
        back.pop(x, None)
    else:
        back[x] = b
    if y == a:
        back.pop(y, None)
    else:
        back[y] = a


class Lap:
    """All arrays and maps belong to this particular order and switch set."""

    def __init__(self, n, addresses):
        if n < 3:
            raise ValueError("order must be at least three")
        self.n = n
        self.top = 1 << (n-2)
        self.mask = pascal_mask(n)
        self.width = (n-1).bit_length()+1
        self.span = 1 << self.width
        self.depth = n-self.width
        self.changes = frozenset(addresses)
        if any(t < 0 or t >= self.top for t in self.changes):
            raise ValueError("table address out of range")
        if len(addresses) != len(self.changes):
            raise ValueError("duplicate table address")
        # A regular block only sees one bit of the high address.
        self.pure = [(self.block(0, set()), self.block(1, set()))]
        # The external forcing changes at two pairs of positions per switch.
        pulses = {}
        for t in self.changes:
            for i in (2*t, 2*t+2*self.top):
                q, r = divmod(i, self.span)
                pulses.setdefault(q, set()).update((r, r+1))
        self.special = [{q: self.block(self.high(q), flips)
                         for q, flips in pulses.items()}]
        for level in range(self.depth):
            row = self.pure[level]
            bit = self.mask >> (self.width+level) & 1
            self.pure.append(tuple(row[h].then(row[h ^ bit]) for h in (0, 1)))
            parents = {q >> 1 for q in self.special[level]}
            self.special.append({
                q: self.node(level, 2*q).then(self.node(level, 2*q+1))
                for q in parents})
        action = self.node(self.depth, 0)
        if action.shift:
            raise ArithmeticError("the two halves should cancel the translation")
        self.moved = action.change

    def high(self, q):
        return ((q << self.width) & self.mask).bit_count() & 1

    def node(self, level, q):
        action = self.special[level].get(q)
        if action is not None:
            return action
        return self.pure[level][self.high(q << level)]

    def inverse_step(self, x):
        return ((x << 1) & (2*self.top-1)) ^ (((x << 1) & self.mask).bit_count() & 1)

    def block(self, h, flips):
        # The affine trajectory is v_i = A^i (seed XOR offset).
        # In moving seed coordinates a feedback change swaps two labels.
        direction, offset, back = 1, 0, {}
        bases = [2*t for t in self.changes]
        for i in range(self.span):
            for j, v in enumerate(bases):
                x = v ^ offset
                swap(back, x, x ^ direction)
                bases[j] = self.inverse_step(v)
            if 1 ^ h ^ ((i & self.mask).bit_count() & 1) ^ (i in flips):
                offset ^= direction
            direction = self.inverse_step(direction)
        return Action({v: k for k, v in back.items()}, offset)

    def color(self, x):
        return ((x & self.mask).bit_count() & 1) ^ (((x >> 1) & (self.top-1)) in self.changes)

    def label(self, i, v):
        return v | ((1 ^ self.color(i) ^ self.color(v)) * (2*self.top))

    def states(self, i, seeds):
        """Return proposed states at one position by jumping over dyadic blocks."""
        q, r = divmod(i, self.span)
        result = set(seeds)
        while q:
            level = q.bit_length()-1
            q ^= 1 << level
            action = self.node(level, (i >> (self.width+level)) ^ 1)
            result = {action.apply(v) for v in result}
        for a in range(i-r, i):
            result = {self.label(a, v) >> 1 for v in result}
        return result

    def targets(self):
        """All labels proposed by nonclosing seeds at any phase.

        At each level merge all equal pure subtrees, retaining the union
        of their actual input states. A special node always has a unique ID.
        """
        if not self.moved:
            return set()

        def name(level, q):
            if q in self.special[level]:
                return q
            return -1-self.high(q << level)

        buckets = {name(self.depth, 0): set(self.moved)}
        for level in reversed(range(self.depth)):
            children = {}
            bit = (self.mask >> (self.width+level)) & 1
            for key, inputs in buckets.items():
                if key < 0:
                    h = -1-key
                    left, right = key, -1-(h ^ bit)
                    action = self.pure[level][h]
                else:
                    left, right = name(level, 2*key), name(level, 2*key+1)
                    action = self.node(level, 2*key)
                children.setdefault(left, set()).update(inputs)
                children.setdefault(right, set()).update(action.apply(x) for x in inputs)
            buckets = children
        labels = set()
        for key, inputs in buckets.items():
            for r in range(self.span):
                if key < 0:
                    b = 1 ^ (-1-key) ^ ((r & self.mask).bit_count() & 1)
                else:
                    b = 1 ^ self.color(key*self.span+r)
                outputs = [v | ((b ^ self.color(v))*2*self.top) for v in inputs]
                labels.update(outputs)
                inputs = [x >> 1 for x in outputs]
        return labels

    def missing(self, first=False):
        """Yield each uncovered unordered crossing pair once."""
        candidates = self.targets()
        pending = set()
        for i in sorted(candidates):
            for v in self.states(i, self.moved):
                j = self.label(i, v)
                if i < j:
                    pending.add((i, j))
                elif (j, i) in pending:
                    yield j, i
                    if first:
                        return


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-n", "--order", required=True, type=int)
    parser.add_argument("-c", "--central", action="store_true",
                        help="use the single address 2^(n-3)")
    parser.add_argument("-u", "--undirected", action="store_true",
                        help="also count uncovered unordered pairs")
    parser.add_argument("-m", "--moved", action="store_true",
                        help="show nontrivial cycles of the return permutation")
    parser.add_argument("addresses", metavar="T", nargs="*", type=lambda s: int(s, 0))
    args = parser.parse_args()
    if args.central:
        if args.addresses or args.order < 3:
            parser.error("--central requires order >= 3 and no explicit addresses")
        args.addresses = [1 << (args.order-3)]
    try:
        lap = Lap(args.order, args.addresses)
    except ValueError as exc:
        parser.error(str(exc))
    print(f"order {lap.n}   switches {len(lap.changes)}   moved seeds {len(lap.moved)}")
    print("bidirectional", "no" if lap.moved else "yes")
    if args.moved:
        pool = set(lap.moved)
        for v in sorted(lap.moved):
            if v not in pool:
                continue
            cycle = []
            while v in pool:
                pool.remove(v)
                cycle.append(v)
                v = lap.moved[v]
            print("cycle", *map(hex, cycle))
    if args.undirected:
        missing = 0
        for edge in lap.missing():
            if not missing:
                print("first missing edge", *edge)
            missing += 1
        print("undirected", "no" if missing else "yes", "  missing pairs", missing)


if __name__ == "__main__":
    main()
