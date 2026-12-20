#!/usr/bin/env python3
"""Check every prescribed arrow at orders 4 through 8."""

def extend(n, i, j):
    """Integer realizing i->j, all other arrows cross the extremal-bit classes."""
    N, d = 1 << n, n-1
    assert n >= 4 and 0 <= i < N and 0 <= j < N
    word = j
    for r in range(1, n):
        k = next(t for t in range(r, N-n+1, d)
                 if (((i+t) >> d) ^ (i+t+d)) & 1 == 0)
        for t in range(r, k, d):
            word |= (1 ^ ((i+t) >> d & 1)) << (t+d)
        for t in range(k+d, N, d):
            word |= (1 ^ ((i+t) & 1)) << t
    return ((word << i) | (word >> (N-i))) & ((1 << N)-1)

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('run checks with Python assertions enabled')
    for n in range(4, 9):
        N, d = 1 << n, n-1
        for i in range(N):
            for j in range(N):
                word = extend(n,i,j)
                doubled = word | word << N
                assert (doubled >> i) & (N-1) == j
                assert all((((doubled >> t) ^ t) & (1 + N//2)) != 0
                           for t in range(N) if t != i)
        a = (-8 * pow(3,-1,N))%N
        b = (2*a+3)%N
        print(n,a,b)
        assert a%2 != b%2 and (b>>1)==(a+1)%(N//2) and (a>>1)==(b+1)%(N//2)
