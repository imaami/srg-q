#!/usr/bin/env python3
"""Four-switch cuts at order 3p+1. All tests are exact for the emitted example."""
import argparse
from random import Random

from sparse import Lap


class Family:
    def __init__(self, p):
        if p < 128 or p & (p-1):
            raise ValueError("p must be a power of two at least 128")
        self.p, self.P, self.d = p, 4*p, 3*p
        self.i, self.r, self.j, self.s = p//6, p//4, p//3, p//2
        self.m = self.P.bit_length()-1
        self.low = (1 << self.d)-1
        self.last = ((1 << p)-1) << self.d
        self.delta_r = self.direction(self.r) ^ self.direction(self.r+1)
        self.delta_s = self.direction(self.s) ^ self.direction(self.s+1)
        self.space = {0}
        for v in (self.direction(self.i), self.direction(self.j),
                  self.delta_r, self.delta_s):
            self.space |= {x ^ v for x in self.space}
        self.masks = [set() for _ in range(self.P)]
        for x in self.space:
            for z in (x, x ^ self.last):
                for a, v in enumerate(self.strings(z)):
                    self.masks[a].add(v)
                    # Only the second step of a pulse can need the low-bit correction.
                    if a in (self.r+1, self.s+1):
                        self.masks[a].add(v ^ 1)

    def direction(self, a):
        return (1 << a) ^ (1 << ((a-self.p) % self.P))

    def strings(self, x):
        """Read every length-m cyclic substring of the P-bit integer x."""
        v = x | (x << self.P)
        for _ in range(self.P):
            yield v & (self.P-1)
            v >>= 1

    def complete(self, x):
        p = self.p
        mask = (1 << p)-1
        last = (x ^ (x >> p) ^ (x >> (2*p)) ^ (mask//3)) & mask
        return (x & self.low) | (last << self.d)

    def word(self, rng, constraints):
        """Sample the column parity model conditioned on the address bits."""
        x = self.complete(rng.getrandbits(self.d))
        for c, phase, quarter, h in constraints:
            x &= ~((self.P-1) << (c+1))
            x |= (phase//2) << (c+1)
            top = (x >> (self.d+c-2)) & 3
            x ^= (top ^ quarter) << (c-2)
            tag = ((x >> (c+self.p)) ^ (x >> (c+2*self.p))) & 1
            x ^= (tag ^ h) << (c+self.p)
        return self.complete(x)

    def addresses(self, x, left, right):
        mask = self.low >> 1
        y = x ^ self.delta_r ^ self.delta_s
        return ((x >> (self.i+1)) & mask,
                (left >> (self.i+1)) & mask,
                (y >> (self.j+1)) & mask,
                (right >> (self.j+1)) & mask)

    def residues_ok(self, x):
        seen = [set() for _ in range(self.P)]
        for a, value in enumerate(self.strings(x)):
            for mask in self.masks[a]:
                b = value ^ mask
                if b == a or a in seen[b]:
                    return False
                seen[a].add(b)
        return True

    def check(self, x, addresses):
        """Verify the lap and every possible residue arrow by separate methods."""
        p, P = self.p, self.P
        quarter = 1 << (self.d-3)
        for k, v in enumerate(addresses):
            phase = self.r if k < 2 else self.s
            tag = ((v >> (p-1)) ^ (v >> (2*p-1))) & 1
            if (v % P != phase//2 or v//quarter != k or tag != (k & 1)
                    or not P <= v % quarter <= quarter-P):
                return False
        lap = Lap(self.d+1, addresses)
        expected = {(x ^ self.delta_r ^ u) & self.low
                    for u in (0, self.direction(self.i), self.direction(self.j))}
        if set(lap.moved) != expected:
            return False

        # Every group of 2P phases has one high bit and at most one pulse.
        # Induct over groups by explicitly checking the invariant set of
        # at most sixteen seeds under all six possible group actions.
        phases = {(x ^ u) & self.low for u in self.space}
        direct = [set() for _ in range(P)]
        for h in (0, 1):
            for pulse in (None, self.r, self.s):
                for seed in phases:
                    v = seed
                    for a in range(2*P):
                        b = v & (P-1)
                        if b == a % P or a % P in direct[b]:
                            return False
                        direct[a % P].add(b)
                        force = 1 ^ h ^ (a & 1) ^ (pulse is not None and pulse <= a < pulse+2)
                        v = (v >> 1) | ((force ^ lap.color(v)) << (self.d-1))
                    if v not in phases:
                        return False
        return lap

    def search(self, seed, limit):
        rng = Random(seed)
        for trial in range(1, limit+1):
            x = self.word(rng, [(self.i,self.r,0,0), (self.j,self.s,2,0)])
            if not self.residues_ok(x):
                continue
            left = self.word(rng, [(self.i,self.r,1,1)])
            right = self.word(rng, [(self.j,self.s,3,1)])
            addresses = self.addresses(x, left, right)
            lap = self.check(x, addresses)
            if lap:
                return trial, addresses, lap
        raise RuntimeError("no witness in this trial range")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-p", type=int, default=128)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--limit", type=int, default=10000)
    args = parser.parse_args()
    family = Family(args.p)
    trial, addresses, lap = family.search(args.seed, args.limit)
    print(f"order {family.d+1}  trial {trial}  moving {len(lap.moved)}  missing 0")
    for address in addresses:
        print("flip", hex(address))
    a = min(lap.moved)
    print("cycle", hex(a), hex(lap.moved[a]), hex(lap.moved[lap.moved[a]]))


if __name__ == "__main__":
    main()
