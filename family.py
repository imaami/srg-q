#!/usr/bin/env python3
"""Verify the finite members of the three-cycle family in the report.

The large example uses one packed seed, a count of DISTINCT projected
endpoints, and a sufficient residue test on 65536 rows. No full-size
word, table or unverified equality between projections is used.
"""
from pathlib import Path
from sparse import Lap


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


class Family:
    def __init__(self, r, p, x):
        self.r = r
        self.q = q = 1 << (r-1)
        self.period = 2*q
        self.d = d = q+r
        self.i, self.j = q//4, q-3*(r-4)
        self.p, self.x = p, x
        self.taps = (1 << d) | (1 << q) | (1 << r) | 1
        self.mask = (1 << d)-1
        check(0 <= x <= self.mask and self.i < p < self.j and not p % 2, "parameters")
        self.delta = self.unit(p) ^ self.unit(p+1)
        self.t = self.state(x, self.j, 1) >> 1
        self.u = self.state(x ^ self.delta, self.i, 0) >> 1
        check(self.t < self.u, "order of the changes")
        for t, group, high in [(self.t, 1, 0), (self.u, 3, 1)]:
            check(2*t % (8*q) == p + group*2*q and (2*t >> q) & 1 == high,
                  "pulse position or color")

    def state(self, v, steps, h):
        for a in range(steps):
            b = ((v & self.taps).bit_count() & 1) ^ 1 ^ h ^ (a & 1)
            v = (v >> 1) | (b << (self.d-1))
        return v

    def inverse(self, v):
        w = v << 1
        return (w & self.mask) | ((w & self.taps).bit_count() & 1)

    def unit(self, a):
        v = 1
        for _ in range(a):
            v = self.inverse(v)
        return v

    def verify_base_contacts(self):
        # At order 13, enumerate the actual path centers and incident
        # tags by running the forward map on each possible starting seed.
        edges = {}
        for h in (0, 1):
            for x in range(self.mask + 1):
                v = x
                for a in range(self.period):
                    c = v >> 1
                    if c in (self.t, self.u):
                        for offset in (0, self.delta):
                            tag = (a, h, c, offset)
                            edges.setdefault(tag, set()).add(x ^ offset)
                    bit = ((v & self.taps).bit_count() & 1) ^ 1 ^ h ^ (a & 1)
                    v = (v >> 1) | (bit << (self.d-1))
        check(len(edges) == 8*self.period, "missing swap")
        incident = {}
        for tag, ends in edges.items():
            check(len(ends) == 2, "invalid swap")
            for x in ends:
                incident.setdefault(x, {}).setdefault(sum(ends)-x, set()).add(tag)
        centers = {x for x, neighbors in incident.items() if len(neighbors) > 1}
        expected = {}
        for s in (0, self.delta):
            expected[self.x ^ s] = {(2, 0, self.u, s ^ self.delta), (8, 1, self.t, s)}
            expected[s] = {(10, 0, self.t, s), (11, 1, self.t, s)}
            expected[1920 ^ s] = {(10, 1, self.t, s), (11, 0, self.t, s)}
        check(centers == set(expected), "unexpected path center")
        for x in centers:
            neighbors = incident[x]
            check(len(neighbors) == 2 and centers.isdisjoint(neighbors), "path shape")
            check(set.union(*neighbors.values()) == expected[x], "incident tags")
        print("Base case verified two anchor paths and four extra paths")

    def verify_contacts(self):
        # The two anchors and phases 0 and P-1 already account for
        # 18 coincidences, even in the full integers. A projection with
        # exactly that deficit certifies there are no other coincidences.
        seen = set()
        modulus = (1 << 61)-1
        o = [0, 0]
        v, t, u = 1, self.t*2, self.u*2
        for a in range(self.period):
            for h in (0, 1):
                for b in (t, u):
                    y = o[h] ^ b
                    for z in (y, y ^ v, y ^ self.delta, y ^ v ^ self.delta):
                        seen.add(z % modulus)
                if (a & 1) == h:
                    o[h] ^= v
            t, u, v = map(self.inverse, (t, u, v))
        check((t, u, v, *o) == (2*self.t, 2*self.u, 1, 0, 0), "affine period")
        check(len(seen) == 16*self.period-18, f"endpoint deficit {16*self.period-len(seen)}")
        print("Distinct endpoint residues", len(seen))

    def verify_residues(self):
        # Reconstruct the possible low r bits from the raw shift register.
        # All six seed coordinates, each under both external forcings.
        rows = [set() for _ in range(self.period)]
        for h in (0, 1):
            for diff in (0, self.unit(self.i), self.unit(self.j)):
                for shift in (0, self.delta):
                    v = self.x ^ diff ^ shift
                    for a, row in enumerate(rows):
                        row.add(v & (self.period-1))
                        b = ((v & self.taps).bit_count() & 1) ^ 1 ^ h ^ (a & 1)
                        v = (v >> 1) | (b << (self.d-1))
        for a, row in enumerate(rows):
            for b in row:
                check(a not in rows[b], f"reciprocal residues {a} and {b}")
        print("Residue arrows", sum(map(len, rows)), "reciprocal pairs 0")

    def verify_small(self):
        # A separate, exact method. It also checks the base case, where
        # some additional contacts occur and the residue test is too strong.
        z = self.x
        a, b = z ^ self.unit(self.j), z ^ self.unit(self.i)
        lap = Lap(self.d+1, [self.t, self.u])
        check(lap.moved == {z: a, a: b, b: z}, "return permutation")
        check(next(lap.missing(), None) is None, "lost crossing")
        print("Switches", hex(self.t), hex(self.u), "cycle", hex(z), hex(a), hex(b))


def main():
    for r, p, x in [(4, 4, 0x5e0), (8, 50, 0xb05323270e269e0d37f2a74f3f52e6b438)]:
        obj = Family(r, p, x)
        print("Order", obj.d+1)
        if r == 4:
            obj.verify_base_contacts()
        else:
            obj.verify_contacts()
        obj.verify_small()
    path = Path(__file__).resolve().parent / 'results' / 'family32785.txt'
    pulse, seed = path.read_text().split()
    obj = Family(16, int(pulse), int(seed, 16))
    print("Order", obj.d+1)
    obj.verify_contacts()
    obj.verify_residues()


if __name__ == '__main__':
    main()
