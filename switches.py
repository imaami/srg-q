#!/usr/bin/env python3
"""Independent finite checks and a short sufficient test for Pascal switches."""


def pascal_mask(n):
    return sum(1 << j for j in range(n) if (j & (n-1)) == j)


def direct(n, addresses):
    """Literal test of every initial state over a complete lap."""
    size = 1 << n
    top = size >> 2
    mask = pascal_mask(n)
    flips = set(addresses)

    def color(x):
        return ((x & mask).bit_count() & 1) ^ (((x >> 1) & (top-1)) in flips)

    forcing = [1 ^ color(i) for i in range(size)]
    feedback = [(x >> 1) ^ (color(x)*top) for x in range(size//2)]
    for seed in range(size//2):
        v = seed
        for bit in forcing:
            v = feedback[v] ^ (bit*top)
        if seed != v:
            return False
    return True


def short_test(n, addresses):
    """Check all transpositions of two pure blocks in seed coordinates."""
    if n < 8:
        raise ValueError('use direct for n < 8')
    d = n-1
    R = 4 << (d.bit_length()-1)
    mask = pascal_mask(n)
    full = (1 << d)-1

    def inverse(x):
        return ((x << 1) & full) ^ (((x << 1) & mask).bit_count() & 1)

    # At phase i, B^{-1}_{i,h}(x) = A^{-i} x XOR p_h.
    # direction is A^{-i} applied to the lowest unit vector.
    phases = []
    direction, p0, p1 = 1, 0, 0
    for i in range(R):
        phases.append((direction, p0, p1))
        if (i & mask).bit_count() & 1:
            p1 ^= direction
        else:
            p0 ^= direction
        direction = inverse(direction)
    if (direction, p0, p1) != (1, 0, 0):
        raise ArithmeticError('affine block did not close')
    owners = {}
    for t in addresses:
        if t < 0 or t >= (1 << (d-1)) or t % (2*R):
            raise ValueError(f'not an aligned address: {t}')
        x = 2*t
        for direction, p0, p1 in phases:
            for a in (x ^ p0, x ^ p1):
                for b in (a, a ^ direction):
                    if owners.setdefault(b, direction) != direction:
                        return False
            x = inverse(x)
    return True


def check():
    for n in (6, 8, 9, 10):
        for t in ((1 << (n-3))-1, 1 << (n-3)):
            if not direct(n, [t]):
                raise ArithmeticError((n, t))
        print(f'n={n}  two central switches verified separately by direct closure')
    addresses = [192, 64, 128, 320, 192, 64, 128, 128, 128, 128, 128,
                 256, 256, 128, 128, 128, 128, 128, 128, 640, 384, 128]
    for n, t in enumerate(addresses, start=11):
        if not short_test(n, [t]):
            raise ArithmeticError((n, t))
        if n <= 12 and not direct(n, [t]):
            raise ArithmeticError((n, t))
    print('n=11..32  all listed switches verified by the short test')
    # A small cube of independently switchable entries.
    cells = []
    for t in range(64, 4096, 64):
        if short_test(14, cells+[t]):
            cells.append(t)
    if len(cells) < 7:
        raise ArithmeticError(cells)
    print(f'n=14  {cells} verified as independent switches')


if __name__ == '__main__':
    check()
