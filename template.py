#!/usr/bin/env python3
"""Finite certificates for the two-switch infinite family."""
from itertools import product

TEMPLATE = 0xcecbe43125ecb2721fcd9930008528d5


def require(cond):
    if not cond:
        raise ArithmeticError('failed certificate')


def p_mask(n):
    return sum(((i ^ (i+1)).bit_count() & 1) << i for i in range(n))


def family(m, flips=()):
    """For m = 11 + 6t return order, two addresses and six moving seeds."""
    if m < 11 or (m-11) % 6:
        raise ValueError('expected m = 11 + 6t with t nonnegative')
    n = 1 << m
    i, j = n//8, 9*n//16
    q = TEMPLATE * (((1 << n)-1) // ((1 << 128)-1))
    changes = tuple(flips)
    if len(changes) % 6 or len(set(changes)) != len(changes):
        raise ValueError('use a set of size divisible by six')
    for x in changes:
        if not (10*n//16 <= x < 14*n//16 and x % 128 == 83):
            raise ValueError('invalid perturbation slot')
        q ^= 1 << x
    p = p_mask(n)
    stream = q | ((q ^ p) << n)
    addr = tuple(stream >> (x+1) & ((1 << (n-2))-1) for x in (i, j))
    seeds = {((q ^ (h*p)) & ((1 << (n-1))-1)) ^ tweak
             for h in (0, 1) for tweak in (0, 3 << (i-1), 3 << (j-1))}
    return n, addr, seeds


def distance():
    q, p = TEMPLATE, p_mask(128)
    def rot(x, r):
        return ((x | (x << 128)) >> r) & ((1 << 128)-1)
    best = min((q ^ rot(q, u) ^ (a * rot(p, u)) ^ (b*p) ^
                (c * rot(p, v))).bit_count()
               for u in range(1, 128) for v in range(128)
               for a, b, c in product(range(2), repeat=3))
    require(best == 41)
    print('Minimum Hamming distance', best)


def residues():
    q, p = TEMPLATE, p_mask(128)
    require(q & 126 == 84)
    arcs = set()
    for i in range(128):
        for h, k in product(range(2), repeat=2):
            x = 0
            free = []
            for t in range(7):
                block, r = divmod(i+t, 128)
                if r in (0, 83, 85, 127):
                    free.append(t)
                else:
                    value = q ^ (p * (k if block else h))
                    x |= ((value >> r) & 1) << t
            for bits in product(range(2), repeat=len(free)):
                j = x | sum(b << t for b, t in zip(bits, free))
                arcs.add((i, j))
    require(len(arcs) == 358)
    require(all((j, i) not in arcs for i, j in arcs))
    print('Residue arcs', len(arcs), 'with no reversal')


def base():
    n, (a, b), seeds = family(11)
    require((a-b) % (12*n) == 0)
    require((a ^ b).bit_count() % 2 == 0)
    require(a != b and len(seeds) == 6)
    print('Base congruences verified at order', n)


def blocks():
    """Optional independent block check at order 2048 using sparse.py."""
    from sparse import Lap, pascal_mask
    n, (a, b), seeds = family(11)
    # Only use the direct block primitive, not the dyadic full-lap cache.
    block = Lap.__new__(Lap)
    block.n = n
    block.top = 1 << (n-2)
    block.span = 2*n
    block.mask = pascal_mask(n)
    block.changes = {a, b}
    pure = [block.block(h, set()) for h in (0, 1)]
    x, y = pure
    d = x.then(y).then(y).then(x)
    require(d == y.then(x).then(x).then(y))
    require(not d.shift and set(d.change) == seeds)
    require(not d.then(d).then(d).change)
    r = (2*a) % (8*n)
    shift = 5 << ((r % n)-1)
    for h in (0, 1):
        seq = [pure[h ^ (k.bit_count() & 1)] for k in range(4)]
        k, pos = divmod(r, 2*n)
        seq[k] = block.block(h ^ (k.bit_count() & 1), {pos, pos+1})
        w = seq[0].then(seq[1]).then(seq[2]).then(seq[3])
        require(w.then(d).then(d).then(w) == d)
        require({w.apply(z) for z in seeds} == {z ^ shift for z in seeds})
    print('Both pure and pulsed groups verified at order', n)


def multiple():
    """Two copies at the next order. Check address spacing and path separation."""
    n, (a, b), seeds = family(17)
    slots = [10*n//16 + 83 + 128*r for r in range(6)]
    _, (c, d), other = family(17, slots)
    require(len({a, b, c, d}) == 4 and len(seeds | other) == 12)
    require(len({x % (12*n) for x in (a, b, c, d)}) == 1)
    require(len({x.bit_count() & 1 for x in (a, b, c, d)}) == 1)
    print('Two-copy parameters checked at order', n)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--blocks', action='store_true', help='also use sparse.py at order 2048')
    parser.add_argument('--multiple', action='store_true', help='also construct two copies at order 131072')
    args = parser.parse_args()
    distance()
    residues()
    base()
    if args.blocks:
        blocks()
    if args.multiple:
        multiple()
