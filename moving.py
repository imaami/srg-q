#!/usr/bin/env python3
"""Independent checks for reflected cuts and a three-seed defect."""


def analyze(order, flips):
    N = 1 << order
    M = N // 2
    mask = sum(1 << j for j in range(order) if j & (order - 1) == j)
    color = [((i & mask).bit_count() & 1) ^ ((i//2 % (M//2)) in flips)
             for i in range(N)]
    moved = {}
    missing = [0]*N
    for s in range(M):
        v = s
        targets = []
        for i in range(N):
            j = v + M*(color[i] == color[v])
            targets.append(j)
            v = j//2
        if v != s:
            moved[s] = v
            for i, j in enumerate(targets):
                missing[i] |= 1 << j
            continue
        w = sum((x & 1) << i for i, x in enumerate(targets))
        doubled = w | (w << N)
        if any((doubled >> i) & (N-1) != x or color[i] == color[x]
               for i, x in enumerate(targets)):
            raise ArithmeticError("invalid closed word")
    absent = [(i, j) for i in range(N) for j in range(i)
              if missing[i] >> j & 1 and missing[j] >> i & 1]
    return color, moved, absent

if __name__ == '__main__':
    a, p, lost = analyze(10, {48,124,252})
    b, q, missed = analyze(10, {3,131,207})
    if p or lost or a != b[::-1]:
        raise ArithmeticError("reflection or closure failed")
    expected = {i+d: (i+d)^31 for i in (68,78,81,91) for d in (0,32,128,160)}
    if len(missed) != 296 or (20, 7) not in missed or q != expected:
        raise ArithmeticError("unexpected moved seeds or missing pairs")
    print("Reflected cuts at order 10")
    print("Moved seeds",len(p),len(q))
    print("Missing pairs",len(lost),len(missed))
    print("First missing pair",missed[0])

    _, p, lost = analyze(11, {132,276})
    if p != {83:731, 731:753, 753:83} or len(lost) != 9:
        raise ArithmeticError("unexpected three-seed defect")
    print("Order 11 three-seed defect", p)
    print("Missing pairs",len(lost))
