#!/usr/bin/env python3
"""Verify the finite part of the central-switch proof and test large examples."""
import sys
from check import ROOT
sys.path.insert(0, str(ROOT))
from sparse import Lap
from switches import direct, pascal_mask


def check_eight(n, t):
    """Build the swaps of *one* pure block, then replay eight blocks.

    Only endpoints of recorded swaps need to be tested. This calculation
    does not use sparse.Lap or its permutation products.
    """
    d = n - 1
    span = 2 << d.bit_length()
    if (1 << (n-2)) % (8*span):
        raise ArithmeticError("misaligned pulse")
    full = (1 << d)-1
    mask = pascal_mask(n)

    def back(x):
        return ((x << 1) & full) | (((x << 1) & mask).bit_count() & 1)

    support = set()
    blocks = []
    for h in (0, 1):
        offset, delta, x = 0, 1, 2*t
        swaps = []
        for i in range(span):
            a = x ^ offset
            pair = (a, a ^ delta)
            swaps.append(pair)
            support.update(pair)
            if ((i & mask).bit_count() & 1) == h:
                offset ^= delta
            delta, x = back(delta), back(x)
        if (offset, delta, x) != (0, 1, 2*t):
            raise ArithmeticError("affine drift")
        blocks.append(swaps)
    for constant in (0, 1):
        # Record the input at each output, using the inverse permutation.
        owner = {s: s for s in support}
        for q in range(8):
            h = constant ^ (((q*span) & mask).bit_count() & 1)
            for x, y in blocks[h]:
                owner[x], owner[y] = owner[y], owner[x]
        if any(s != x for s, x in owner.items()):
            raise ArithmeticError((n, t, constant))


for n in range(8, 65):
    for t in (1 << (n-3), (1 << (n-3))-1):
        if n < 10:
            if not direct(n, [t]):
                raise ArithmeticError((n, t))
        else:
            check_eight(n, t)
        if Lap(n, [t]).moved:
            raise ArithmeticError((n, t))
print("Both central switches verified separately at orders 8..64")
for n in [*range(65, 513), 1024]:
    if Lap(n, [1 << (n-3)]).moved:
        raise ArithmeticError(n)
print("Central switch also verified at orders 65..512 and 1024")
