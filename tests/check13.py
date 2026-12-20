#!/usr/bin/env python3
"""Replay every undirected-only pair using the compressed proof and a separate optimizer."""
from collections import Counter
import re
import sys
from check import ROOT, run
sys.path.insert(0, str(ROOT))
from sparse import Lap

pairs = (ROOT / 'results/undirected13.txt').read_text().splitlines()
if len(set(pairs)) != 62:
    raise ArithmeticError("expected 62 different pairs")
minima = []
histogram = Counter()
for row in pairs:
    x, y, moved = map(int, row.split())
    lap = Lap(13, [x, y])
    if len(lap.moved) != moved or moved != 3 or list(lap.missing(first=True)):
        raise ArithmeticError((x, y))
    result = run("pascal", "-n13", "-f", x, "-f", y)[0]
    minima.append(f"{x} {y} {result}")
    histogram[int(re.search(r"minimum=(\d+)",result)[1])] += 1
if "".join(minima) != (ROOT / 'results/minimum13.txt').read_text():
    raise ArithmeticError("differing optimum or witness")
print("Checked all 62 exceptions. Minimum sizes and counts", sorted(histogram.items()))
