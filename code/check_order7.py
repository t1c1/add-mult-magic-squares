"""Section 3 of the paper: the pandiagonal squares of order 7."""
from fractions import Fraction as F
from math import gcd, prod

from common import check, line_classes, load
from elliptic import Curve, T, parse_point, primitive, square7


def run():
    D = load("order7_squares.json")["squares"]
    first = True
    for sq in D:
        d = F(sq["d"])
        E = Curve.order7(d)
        U, V, W = (parse_point(sq[k]) for k in "UVW")
        G = sq["grid"]
        flat = [x for r in G for x in r]
        cls = line_classes(G)
        good = sorted(k for k, a in cls.items() if a == (1, 1))
        ok = (len(set(flat)) == 49 and all(isinstance(x, int) and x > 0 for x in flat)
              and good == [(0, 1), (1, 0), (1, 1), (1, 5), (1, 6)]
              and all(E.on_curve(P) for P in (U, V, W))
              and E.mul(7, T) is None and all(E.mul(k, T) is not None for k in range(1, 7))
              and primitive(square7(d, U, V, W)) == G
              and all(E.order_at_most(P) == 0 for P in (U, V, W)))
        check("Section 3: order-7 square, largest entry %d (d = %s): 49 distinct positive integers, pandiagonal, "
              "exactly 5 add-mult classes, rebuilt from the curve, points of infinite order" % (max(flat), sq["d"]), ok)
        if first:
            first = False
            check("Section 3: Table 1 data: S = 5891219, scale 10285, W = (3240/1331, 1749600/161051)",
                  sum(G[0]) == 5891219 and W == (F(3240, 1331), F(1749600, 161051))
                  and all(10285 * a == b for ra, rb in zip(square7(d, U, V, W), G) for a, b in zip(ra, rb)))
            bad = [r[:] for r in G]
            bad[3][3] += 1
            check("Section 3: control, one entry changed is rejected", line_classes(bad)[(0, 1)] != (1, 1))
            P1 = 2**15 * 3**7 * 5**12 * 7**6 * 11**3 * 13**3 * 17**6 * 23 * 31 * 37 * 61
            check("Section 3: Table 1, product P as factorised in the caption", prod(G[0]) == P1 == sq["P"])
    # Remark "Why order 7": forms k1, k2, k3 = -(k1+k2) on (Z/N)^2 whose values on the directions
    # (0,1), (1,0), (1,1), (1,-1) are all prime to N, with (i,j) -> (k1,k2) a bijection
    def pandiagonal_forms_exist(N):
        unit = lambda v: gcd(v % N, N) == 1
        ok1 = [(a, b) for a in range(N) for b in range(N) if unit(a) and unit(b) and unit(a + b) and unit(a - b)]
        return any(unit(a1 * b2 - a2 * b1) and unit(a1 + a2) and unit(b1 + b2)
                   and unit(a1 + a2 + b1 + b2) and unit(a1 + a2 - b1 - b2)
                   for (a1, b1) in ok1 for (a2, b2) in ok1)
    found = [N for N in (3, 4, 5, 6, 7, 8, 9, 10, 12) if pandiagonal_forms_exist(N)]
    check("Section 3: among the orders N <= 10 and N = 12 of rational torsion points, only N = 7 admits the forms",
          found == [7], "orders found: %s" % found)
