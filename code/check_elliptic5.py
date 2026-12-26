"""Section 5 of the paper: elliptic squares of order 5."""
import itertools
import random
from fractions import Fraction as F
from math import prod

from check_search import TABLE4
from common import check, magic_lines, pt
from elliptic import Curve, T, square5
from qfield import K

TAU0 = [(0, 0), (1, 3), (3, 1), (2, 4), (4, 2)]

# Remark on the two known squares: b, scale, U, V, W, product of tau_0 as a fraction of P
REMARK_3520 = ("-8/105", 315, ("8/15", "-64/75"), ("-2/21", "2/147"), ("-24/245", "144/8575"), "27753/29792")
REMARK_6824 = ("-385/72", -72, ("385/16", "-29645/128"), ("385/96", "-13475/384"), ("385/432", "13475/31104"),
               "6175/6534")
# the square of sum 6824 as printed in Bellver-Arnau's Table 5
B6824 = [[840, 1650, 1911, 1188, 1235], [1485, 1463, 1300, 1820, 756], [1521, 1800, 1050, 836, 1617],
         [1078, 819, 1672, 1755, 1500], [1900, 1092, 891, 1225, 1716]]

# The positive real square: M = (A + a B + c C + (ac/5) D) / 64 with a = sqrt 8065, c = sqrt 1185
REAL_A = [[200, 159, -1050, 0, 691], [159, 1610, -1078, -691, 0], [-1050, -1078, 0, 1050, 1078],
          [0, -691, 1050, -200, -159], [691, 0, 1078, -159, -1610]]
REAL_B = [[312, 327, 336, 354, 331], [327, 350, 326, 331, 326], [336, 326, 336, 336, 326],
          [354, 331, 336, 312, 327], [331, 326, 326, 327, 350]]
REAL_C = [[0, 11, 42, 0, -53], [-11, 0, -42, 53, 0], [-42, 42, 0, -42, 42], [0, -53, 42, 0, 11],
          [53, 0, -42, -11, 0]]
REAL_D = [[0, -1, 0, 2, -1], [1, 0, 2, -1, -2], [0, -2, 0, 0, 2], [-2, 1, 0, 0, 1], [1, 2, -2, -1, 0]]
REAL_SUM = K(0, F(415, 16))
REAL_PRODUCT = K(0, F(30984202407375, 128))
REAL_CURVE_B = F(735, 16)
REAL_U = (K(F(-3395, 64), F(35, 64)), K(F(-31675, 128), F(175, 128)))
REAL_V = (K(F(-8505, 256), F(-231, 256), F(-217, 256), F(-7, 256)),
          K(F(-9152115, 4096), F(-92589, 4096), F(-249123, 4096), F(-2877, 4096)))
REAL_PERMUTATION = [0, -1, -2, 1, 2]


def cell(M, i, j):
    return M[(i + 2) % 5][(j + 2) % 5]


def crooked(E, b, U, V, W):
    H = lambda P: P[0] - b
    Y = lambda P: 2 * P[1] + (1 - b) * P[0] - b
    VW, UV, UW = E.add(V, W), E.add(U, V), E.add(U, W)
    f1 = -(Y(V) / H(V) + Y(W) / H(W) + b * Y(U) / (U[0] * H(U)))
    f2 = (H(U) * H(V) * H(W) * VW[0]) / (U[0] * H(UV) * H(UW) * H(VW))
    M = square5(b, U, V, W)
    S0, P0 = sum(M[0]), prod(M[0])
    return f1, sum(cell(M, i, j) for i, j in TAU0) - S0, f2, prod(cell(M, i, j) for i, j in TAU0) / P0, M


def remark_square(data):
    b, lam, U, V, W, ratio = data
    b = F(b)
    f1, a1, f2, a2, M = crooked(Curve.order5(b), b, pt(U), pt(V), pt(W))
    G = [[lam * x for x in r] for r in M]
    return a1 == 0 == f1 and a2 == f2 == F(ratio), G


def run():
    # Proposition (two formulas for tau_0), as identities on points in general position
    b = F(63, 5)
    E = Curve.order5(b)
    G1, G2, G3 = pt(("-21/5", "-63/5")), pt(("42", "-441/5")), pt(("-18/5", "-324/25"))
    random.seed(7)
    n = good = 0
    while n < 30:
        pts = []
        for _ in range(3):
            P = E.mul(random.randint(0, 4), T)
            for Gk in (G1, G2, G3):
                P = E.add(P, E.mul(random.randint(-2, 2), Gk))
            pts.append(P)
        if any(p is None for p in pts):
            continue
        try:
            f1, a1, f2, a2, _ = crooked(E, b, *pts)
        except ZeroDivisionError:
            continue
        n += 1
        good += (f1 == a1 and f2 == a2)
    check("Section 5: the two formulas for the set tau_0 agree with direct evaluation on %d random triples" % n,
          good == n)
    # square of sum 3520 in its second arrangement
    ok, G = remark_square(REMARK_3520)
    check("Section 5: S = 3520 with second diagonal tau_0: sum right, product 27753/29792 of P",
          ok and sum(G[0]) == 3520 and all(x.denominator == 1 and x > 0 for r in G for x in r))
    # the square of sum 6824 of Bellver-Arnau's Table 5
    ok, G = remark_square(REMARK_6824)
    check("Section 5: the square of sum 6824 of [B, Table 5] is -72 M(U,V,W) on E_b, b = -385/72, "
          "with tau_0 sum right and product 6175/6534 of P",
          ok and sorted(int(x) for r in G for x in r) == sorted(x for r in B6824 for x in r)
          and {frozenset(int(x) for x in r) for r in G} in ({frozenset(r) for r in B6824},
                                                            {frozenset(c) for c in zip(*B6824)}))
    # Lemma: the affine maps of (Z/5)^2 preserving {R, C, D}; pairs (main line, second diagonal)
    dirs = {(0, 1), (1, 0), (1, 1)}                       # directions of R, C, D

    def norm(d):
        for c in range(1, 5):
            e = ((c * d[0]) % 5, (c * d[1]) % 5)
            if e in dirs:
                return e
        return None

    lin = [(a, b, c, d) for a in range(5) for b in range(5) for c in range(5) for d in range(5)
           if (a * d - b * c) % 5 and {norm(((a * x + b * y) % 5, (c * x + d * y) % 5)) for x, y in dirs} == dirs]
    group = [(m, (e, f)) for m in lin for e in range(5) for f in range(5)]

    def act(g, cell):
        (a, b, c, d), (e, f) = g
        return ((a * cell[0] + b * cell[1] + e) % 5, (c * cell[0] + d * cell[1] + f) % 5)

    def kline(cells):                                     # is the 5-set a line of K1, K2 or K3 ?
        return any(len({(u * i + v * j) % 5 for i, j in cells}) == 1 for u, v in ((1, 1), (-1, 2), (2, -1)))

    invs = [p for p in itertools.permutations(range(5))
            if all(p[p[i]] == i for i in range(5)) and sum(p[i] == i for i in range(5)) == 1]
    base = [(frozenset((i, i) for i in range(5)), frozenset((i, p[i]) for i in range(5))) for p in invs]
    pairs = {(frozenset(act(g, c) for c in l), frozenset(act(g, c) for c in t)) for g in group for (l, t) in base}
    nonlines = {pr for pr in pairs if not kline(pr[1])}
    tau0 = (frozenset((i, i) for i in range(5)), frozenset(TAU0))
    orbit = {(frozenset(act(g, c) for c in tau0[0]), frozenset(act(g, c) for c in tau0[1])) for g in group}
    check("Section 5: Lemma: 600 maps, 15 involutions, 225 pairs, 150 with a second diagonal that is not a line, "
          "and these 150 are one orbit (that of tau_0)",
          len(group) == 600 and len(invs) == 15 and len(pairs) == 225 and len(nonlines) == 150 and orbit == nonlines,
          "maps %d, pairs %d, not lines %d, orbit of tau_0 %d" % (len(group), len(pairs), len(nonlines), len(orbit)))
    # points of infinite order used in the corollary on 23-of-24 squares
    for bb, row in (("63/5", TABLE4[2]), ("-48/55", TABLE4[5])):
        E = Curve.order5(F(bb))
        check("Section 5: on E_b, b = %s, the point V of Table 4 has infinite order" % bb,
              E.order_at_most(pt(row[4])) == 0)
    # the positive real square
    M = [[K(F(REAL_A[r][c], 64), F(REAL_B[r][c], 64), F(REAL_C[r][c], 64), F(REAL_D[r][c], 320)) for c in range(5)]
         for r in range(5)]
    L, d1, d2 = magic_lines(M)
    vals = sorted(x.approx() for r in M for x in r)
    check("Section 5: the real square: 12 lines with sum 415a/16 and product 30984202407375a/128, "
          "25 distinct entries between 432 and 517",
          all(sum(l, K()) == REAL_SUM and prod(l, start=K(1)) == REAL_PRODUCT for l in L + [d1, d2])
          and len({x for r in M for x in r}) == 25
          and 432 < vals[0] and vals[-1] < 517, "smallest %.4f, largest %.4f" % (vals[0], vals[-1]))
    M2 = [r[:] for r in M]
    M2[0][0] = M2[0][0] + K(F(1, 64))
    L2, _, _ = magic_lines(M2)
    check("Section 5: control, the real square with one coefficient changed is rejected",
          not all(sum(l, K()) == REAL_SUM for l in L2))
    b = REAL_CURVE_B
    U, V = REAL_U, REAL_V
    W = (V[0].conj_c(), V[1].conj_c())
    on = all(y * y + (1 - b) * x * y - b * y == x ** 3 - b * x * x for x, y in (U, V, W))
    ME = square5(b, U, V, W)                      # rows and columns indexed -2..2
    pi = REAL_PERMUTATION
    same = all(M[r][c] == ME[pi[r] + 2][pi[c] + 2] for r in range(5) for c in range(5))
    anti = sorted((pi[r], pi[4 - r]) for r in range(5))
    is_line = any(len({(a * i + bb * j) % 5 for i, j in anti}) == 1 for a, bb in ((1, 1), (-1, 2), (2, -1)))
    check("Section 5: the real square is the elliptic square M(U,V,W) on E_b, b = 735/16, "
          "with a second diagonal that is not a line", on and same and not is_line)
