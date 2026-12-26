"""Shared helpers of the verification scripts: result bookkeeping, data loading, lines of a square."""
import json
import os
from fractions import Fraction as F
from math import prod

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
DATA = os.path.join(ROOT, "data")
RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print("%-4s %s%s" % ("ok" if ok else "FAIL", name, ("   [" + detail + "]") if detail else ""))


def load(name):
    with open(os.path.join(DATA, name)) as f:
        return json.load(f)


def pt(p):
    return (F(p[0]), F(p[1]))


def line_classes(G):
    """For a square array over Z/n (n prime): for each of the n+1 directions, (number of distinct line sums,
    number of distinct line products)."""
    n = len(G)
    out = {}
    for d in [(0, 1)] + [(1, c) for c in range(n)]:
        sums, prods = set(), set()
        for s in range(n):
            cells = [(s, t) for t in range(n)] if d == (0, 1) else [(t % n, (s + t * d[1]) % n) for t in range(n)]
            v = [G[i][j] for i, j in cells]
            sums.add(sum(v))
            prods.add(prod(v))
        out[d] = (len(sums), len(prods))
    return out


def magic_lines(G):
    n = len(G)
    return [list(r) for r in G] + [[G[i][j] for i in range(n)] for j in range(n)], \
           [G[i][i] for i in range(n)], [G[i][n - 1 - i] for i in range(n)]
