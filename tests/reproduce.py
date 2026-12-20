#!/usr/bin/env python3
"""Optional full reproduction of the table of small Hamming spheres."""
from check import run

for order, counts in [(8,[2,0,0,0,0]), (9,[286,854,3692]), (10,[1268,10515]), (11,[6026])]:
    for k, count in enumerate(counts, start=2):
        args = ['-n',order,'-k',k]
        words = run('partitions',*args)[0].splitlines()
        if len(words) != count or run('partitions',*args,'-u')[0].splitlines() != words:
            raise ArithmeticError((order,k))
        print(f'n={order} k={k} solutions={count}', flush=True)
        if (order,k) == (10,3):
            sets = {tuple(map(int, row.split())) for row in words}
            failures = {x for x in sets if tuple(255-i for i in x[::-1]) not in sets}
            if failures != {(48,124,252)}:
                raise ArithmeticError(failures)
