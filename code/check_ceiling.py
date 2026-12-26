"""Section 2 of the paper: the two counting identities behind the ceiling theorem."""
import random
from fractions import Fraction as F
from math import prod

from common import check, line_classes


def run():
    random.seed(1)
    for n in (3, 5, 7):
        M = [[F(random.randint(1, 50)) for _ in range(n)] for _ in range(n)]
        total, allprod = sum(map(sum, M)), prod(x for r in M for x in r)
        ok = True
        for i in range(n):
            for j in range(n):
                s, p = F(0), F(1)
                for d in [(0, 1)] + [(1, c) for c in range(n)]:
                    cells = [((i + t * d[0]) % n, (j + t * d[1]) % n) for t in range(n)]
                    s += sum(M[a][b] for a, b in cells)
                    p *= prod(M[a][b] for a, b in cells)
                ok &= (s == n * M[i][j] + total) and (p == M[i][j] ** n * allprod)
        check("Section 2: the two counts over the n+1 lines through a cell, n = %d" % n, ok)
    # u_p + v_q has n-1 additive classes; U_p V_q has n-1 multiplicative classes; neither is add-mult on n-1
    n = 5
    u = [F(random.randint(1, 30)) for _ in range(n)]
    v = [F(random.randint(1, 30)) for _ in range(n)]
    Ms = [[u[i] + v[j] for j in range(n)] for i in range(n)]
    Mp = [[u[i] * v[j] for j in range(n)] for i in range(n)]
    cs, cp = line_classes(Ms), line_classes(Mp)
    check("Section 2: u_p + v_q has exactly n-1 classes with equal sums, U_p V_q exactly n-1 with equal products",
          sum(1 for a in cs.values() if a[0] == 1) == n - 1 and sum(1 for a in cp.values() if a[1] == 1) == n - 1)
