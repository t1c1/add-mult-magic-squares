"""Re-derive and check, in exact arithmetic, the squares, tables and explicit data of the paper.

Run from this folder:   python3 verify_all.py
Needs only the Python standard library. Prints one line per check and a final count.

Not covered here: the completeness of the two enumerations of Section 4 (programs in ../programs/search) and the
Groebner basis certificates of Section 6 (Singular files in ../data/pair_designs/certificates).
"""
import itertools
import json
import os
import random
from fractions import Fraction as F
from math import gcd, prod
from functools import reduce

from elliptic import Curve, T, parse_point, primitive, square5, square7
from qfield import K

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
RESULTS = []


def check(name, ok, detail=""):
    RESULTS.append(bool(ok))
    print("%-4s %s%s" % ("ok" if ok else "FAIL", name, ("   [" + detail + "]") if detail else ""))


def load(name):
    with open(os.path.join(DATA, name)) as f:
        return json.load(f)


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


# ------------------------------------------------------------------ Section 2: the counting identities
def section2():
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


# ------------------------------------------------------------------ Section 3: order 7
def section3():
    D = load("order7_squares.json")["squares"]
    first = True
    for sq in D:
        d = F(sq["d"])
        E = Curve.order7(d)
        U, V, W = (parse_point(sq[k]) for k in "UVW")
        W = E.add(W, E.mul(sq["offset_e"], T))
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


# ------------------------------------------------------------------ Section 4: order 5 search results
TABLE4 = [  # S, b, lambda, U, V, W, which equation
    (1870, "-5/63", 252, ("-1/12", "1/216"), ("-10/63", "20/567"), ("-20/189", "25/1701"), "V+W=U"),
    (2522, "7/15", -180, ("-7/20", "49/120"), ("7/12", "7/24"), ("21/80", "441/1600"), "V+W=U"),
    (3531, "63/5", 20, ("-84/5", "-2352/25"), ("21/5", "294/5"), ("-7", "-98/5"), "V+W=U"),
    (3520, "-8/105", 315, ("-2/25", "4/875"), ("-2/21", "2/147"), ("-4/21", "16/245"), "V+W=U"),
    (2652, "-5/84", 504, ("-5/81", "25/10206"), ("-10/63", "25/756"), ("-5/72", "5/864"), "V+W=U"),
    (2898, "-48/55", -165, ("-24/55", "-192/605"), ("-16/25", "64/125"), ("144/55", "-5184/605"), "x(U)=b/2"),
]


TABLE3 = [  # the six squares as printed in Table 3, in the order of Table 4
    [[341, 221, 594, 399, 315], [209, 567, 385, 403, 306], [585, 434, 323, 297, 231], [357, 363, 351, 210, 589],
     [378, 285, 217, 561, 429]],
    [[117, 675, 357, 798, 575], [510, 665, 897, 135, 315], [621, 105, 630, 425, 741], [875, 663, 513, 345, 126],
     [399, 414, 125, 819, 765]],
    [[495, 714, 682, 800, 840], [770, 720, 880, 510, 651], [850, 496, 700, 693, 792], [672, 726, 765, 868, 500],
     [744, 875, 504, 660, 748]],
    [[627, 493, 924, 720, 756], [528, 945, 792, 646, 609], [952, 684, 696, 693, 495], [783, 726, 595, 504, 912],
     [630, 672, 513, 957, 748]],
    [[455, 245, 1007, 605, 340], [209, 935, 500, 637, 371], [980, 689, 385, 323, 275], [425, 475, 539, 212, 1001],
     [583, 308, 221, 875, 665]],
    [[170, 644, 1064, 320, 700], [380, 1024, 500, 161, 833], [920, 140, 392, 646, 800], [448, 665, 782, 875, 128],
     [980, 425, 160, 896, 437]],
]


def pt(p):
    return (F(p[0]), F(p[1]))


def section4():
    nm = load("near_miss_squares.json")["squares"]
    for s in nm:
        G = s["grid"]
        n = s["order"]
        L, d1, d2 = magic_lines(G)
        S0, P0 = sum(L[0]), prod(L[0])
        flat = [x for r in G for x in r]
        fails = [(sum(d2) != S0), (prod(d2) != P0)]
        ok = (len(set(flat)) == n * n and min(flat) > 0 and all(sum(l) == S0 and prod(l) == P0 for l in L)
              and sum(d1) == S0 and prod(d1) == P0 and sum(fails) == 1 and S0 == s["S"] and P0 == s["P"])
        check("Section 4: square %s (order %d, S = %d, largest entry %d) meets all conditions but one"
              % (s["id"], n, S0, max(flat)), ok)
    by_set = {tuple(sorted(x for r in s["grid"] for x in r)): s for s in nm if s["order"] == 5}
    for S, b, lam, U, V, W, eq in TABLE4:
        b, U, V, W = F(b), pt(U), pt(V), pt(W)
        E = Curve.order5(b)
        M = square5(b, U, V, W)
        G = [[lam * x for x in r] for r in M]
        L, d1, d2 = magic_lines(G)
        S0, P0 = sum(L[0]), prod(L[0])
        ok = (all(E.on_curve(P) for P in (U, V, W)) and all(x.denominator == 1 and x > 0 for r in G for x in r)
              and S0 == S and all(sum(l) == S0 and prod(l) == P0 for l in L)
              and sum(d1) == S0 and prod(d1) == P0
              and tuple(sorted(int(x) for r in G for x in r)) in by_set)
        if eq == "V+W=U":
            ok &= E.add(V, W) == U and prod(d2) == P0 and sum(d2) != S0
        else:
            ok &= U[0] == b / 2 and sum(d2) == S0 and prod(d2) != P0
        check("Section 4: Table 4, S = %d: lambda M(U,V,W) on E_b, b = %s, is the square of Table 3 (%s)"
              % (S, b, eq), ok)
    c5 = load("semimagic_order5_max1200.json")
    ok = c5["count"] == len(c5["squares"]) == 2634
    best = {}
    for q in c5["squares"]:
        G = q["grid"]
        L, _, _ = magic_lines(G)
        S0, P0 = sum(L[0]), prod(L[0])
        flat = [x for r in G for x in r]
        ok &= (len(set(flat)) == 25 and min(flat) > 0 and max(flat) <= 1200
               and all(sum(l) == S0 and prod(l) == P0 for l in L))
        # best diagonal pair: transversals s, t with s^-1 t an involution with one fixed point
        tr = []
        for p in itertools.permutations(range(5)):
            v = [G[i][p[i]] for i in range(5)]
            tr.append((p, sum(v) == S0, prod(v) == P0))
        b_ = 0
        for (p, s1, p1) in tr:
            if not (s1 or p1):
                continue
            for (q_, s2, p2) in tr:
                inv = [0] * 5
                for i in range(5):
                    inv[p[i]] = i
                r = [inv[q_[i]] for i in range(5)]
                if sum(1 for i in range(5) if r[i] == i) == 1 and all(r[r[i]] == i for i in range(5)):
                    b_ = max(b_, s1 + p1 + s2 + p2)
        best[b_] = best.get(b_, 0) + 1
        ok &= (b_ == q["diagonal_conditions_met"])
    check("Section 4: the 2,634 semi-magic squares of order 5 with entries <= 1200 are semi-magic; "
          "none is magic; exactly 7 meet 23 of 24", ok and best.get(4, 0) == 0 and best.get(3, 0) == 7,
          "squares by best number of diagonal conditions, 2 or more: %s" % {k: v for k, v in sorted(best.items()) if k >= 2})
    bounds = [182, 200, 275, 400, 500, 600, 700, 800, 900, 1000, 1100, 1200]
    rows = {"semi": [], "prim": [], "n23": []}
    for B in bounds:
        inB = [q for q in c5["squares"] if q["max"] <= B]
        rows["semi"].append(len(inB))
        rows["prim"].append(sum(1 for q in inB if reduce(gcd, [x for r in q["grid"] for x in r]) == 1))
        rows["n23"].append(sum(1 for q in inB if q["diagonal_conditions_met"] == 3))
    check("Section 4: Table 2, all three rows recounted from the list",
          rows["semi"] == [1, 5, 20, 80, 163, 351, 568, 861, 1186, 1559, 2053, 2634]
          and rows["prim"] == [1, 5, 20, 75, 150, 323, 510, 763, 1046, 1357, 1755, 2195]
          and rows["n23"] == [0, 0, 0, 0, 0, 1, 1, 1, 3, 4, 6, 7])
    for (S, b, lam, U, V, W, eq), G in zip(TABLE4, TABLE3):
        M = square5(F(b), pt(U), pt(V), pt(W))
        check("Section 4: Table 3 as printed, S = %d, equals lambda M(U,V,W) entry by entry" % S,
              all(lam * M[i][j] == G[i][j] for i in range(5) for j in range(5)))
    c6 = load("semimagic_order6_max225.json")
    ok = c6["count"] == len(c6["squares"]) == 10321
    for q in c6["squares"]:
        G = q["grid"]
        L, _, _ = magic_lines(G)
        S0, P0 = sum(L[0]), prod(L[0])
        flat = [x for r in G for x in r]
        ok &= (len(set(flat)) == 36 and min(flat) > 0 and max(flat) <= 225
               and all(sum(l) == S0 and prod(l) == P0 for l in L))
    check("Section 4: the 10,321 semi-magic squares of order 6 with entries <= 225 are semi-magic", ok)
    # best pair of diagonals at order 6: transversals s, t with s^-1 t a fixed-point-free involution
    perms = list(itertools.permutations(range(6)))
    counts = {}
    for q in c6["squares"]:
        G = q["grid"]
        S0, P0 = sum(G[0]), prod(G[0])
        flagged = []
        for p in perms:
            v = [G[i][p[i]] for i in range(6)]
            f = (sum(v) == S0) + (prod(v) == P0)
            if f:
                flagged.append((p, f))
        b_ = max((f for _, f in flagged), default=0)       # a partner with s^-1 t admissible always exists
        for (p, f1) in flagged:
            inv = [0] * 6
            for i in range(6):
                inv[p[i]] = i
            for (t, f2) in flagged:
                r = [inv[t[i]] for i in range(6)]
                if all(r[i] != i and r[r[i]] == i for i in range(6)):
                    b_ = max(b_, f1 + f2)
        counts[b_] = counts.get(b_, 0) + 1
        ok &= b_ == q["diagonal_conditions_met"]
    check("Section 4: order 6 up to 225: none meets 27 or 28 of the 28 conditions, 427 meet 26",
          ok and counts.get(4, 0) == 0 and counts.get(3, 0) == 0 and counts.get(2, 0) == 427,
          "squares by diagonal conditions met: %s" % dict(sorted(counts.items())))


# ------------------------------------------------------------------ Section 5: elliptic squares of order 5
TAU0 = [(0, 0), (1, 3), (3, 1), (2, 4), (4, 2)]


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


def section5():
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
    b = F(-8, 105)
    E = Curve.order5(b)
    f1, a1, f2, a2, M = crooked(E, b, pt(("8/15", "-64/75")), pt(("-2/21", "2/147")), pt(("-24/245", "144/8575")))
    G = [[315 * x for x in r] for r in M]
    check("Section 5: S = 3520 with second diagonal tau_0: sum right, product 27753/29792 of P",
          a1 == 0 == f1 and a2 == f2 == F(27753, 29792) and sum(G[0]) == 3520
          and all(x.denominator == 1 and x > 0 for r in G for x in r))
    # the square of sum 6824 of Bellver-Arnau's Table 5
    B6824 = [[840, 1650, 1911, 1188, 1235], [1485, 1463, 1300, 1820, 756], [1521, 1800, 1050, 836, 1617],
             [1078, 819, 1672, 1755, 1500], [1900, 1092, 891, 1225, 1716]]
    b = F(-385, 72)
    E = Curve.order5(b)
    f1, a1, f2, a2, M = crooked(E, b, pt(("385/16", "-29645/128")), pt(("385/96", "-13475/384")),
                                pt(("385/432", "13475/31104")))
    G = [[-72 * x for x in r] for r in M]
    check("Section 5: the square of sum 6824 of [B, Table 5] is -72 M(U,V,W) on E_b, b = -385/72, "
          "with tau_0 sum right and product 6175/6534 of P",
          a1 == 0 == f1 and a2 == f2 == F(6175, 6534)
          and sorted(int(x) for r in G for x in r) == sorted(x for r in B6824 for x in r)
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
    A = [[200, 159, -1050, 0, 691], [159, 1610, -1078, -691, 0], [-1050, -1078, 0, 1050, 1078],
         [0, -691, 1050, -200, -159], [691, 0, 1078, -159, -1610]]
    B = [[312, 327, 336, 354, 331], [327, 350, 326, 331, 326], [336, 326, 336, 336, 326],
         [354, 331, 336, 312, 327], [331, 326, 326, 327, 350]]
    C = [[0, 11, 42, 0, -53], [-11, 0, -42, 53, 0], [-42, 42, 0, -42, 42], [0, -53, 42, 0, 11],
         [53, 0, -42, -11, 0]]
    D = [[0, -1, 0, 2, -1], [1, 0, 2, -1, -2], [0, -2, 0, 0, 2], [-2, 1, 0, 0, 1], [1, 2, -2, -1, 0]]
    M = [[K(F(A[r][c], 64), F(B[r][c], 64), F(C[r][c], 64), F(D[r][c], 320)) for c in range(5)] for r in range(5)]
    L, d1, d2 = magic_lines(M)
    S0 = K(0, F(415, 16))
    P0 = K(0, F(30984202407375, 128))

    vals = sorted(x.approx() for r in M for x in r)
    check("Section 5: the real square: 12 lines with sum 415a/16 and product 30984202407375a/128, "
          "25 distinct entries between 432 and 517",
          all(sum(l, K()) == S0 and prod(l, start=K(1)) == P0 for l in L + [d1, d2])
          and len({x for r in M for x in r}) == 25
          and 432 < vals[0] and vals[-1] < 517, "smallest %.4f, largest %.4f" % (vals[0], vals[-1]))
    M2 = [r[:] for r in M]
    M2[0][0] = M2[0][0] + K(F(1, 64))
    L2, _, _ = magic_lines(M2)
    check("Section 5: control, the real square with one coefficient changed is rejected",
          not all(sum(l, K()) == S0 for l in L2))
    b = F(735, 16)
    E = Curve.order5(b)
    U = (K(F(-3395, 64), F(35, 64)), K(F(-31675, 128), F(175, 128)))
    V = (K(F(-8505, 256), F(-231, 256), F(-217, 256), F(-7, 256)),
         K(F(-9152115, 4096), F(-92589, 4096), F(-249123, 4096), F(-2877, 4096)))
    W = (V[0].conj_c(), V[1].conj_c())
    on = all(y * y + (1 - b) * x * y - b * y == x ** 3 - b * x * x for x, y in (U, V, W))
    ME = square5(b, U, V, W)                      # rows and columns indexed -2..2
    sigma = [0, -1, -2, 1, 2]
    same = all(M[r][c] == ME[sigma[r] + 2][sigma[c] + 2] for r in range(5) for c in range(5))
    anti = sorted((sigma[r], sigma[4 - r]) for r in range(5))
    is_line = any(len({(a * i + bb * j) % 5 for i, j in anti}) == 1 for a, bb in ((1, 1), (-1, 2), (2, -1)))
    check("Section 5: the real square is the elliptic square M(U,V,W) on E_b, b = 735/16, "
          "with a second diagonal that is not a line", on and same and not is_line)


# ------------------------------------------------------------------ Section 6: pair designs
def section6():
    for nm in ["D6-A", "D6-B", "D6-C", "D6-D"]:
        d = load(os.path.join("pair_designs", nm + ".json"))
        cells = d["cells"]
        n = 6
        lines = [cells[i] for i in range(n)] + [[cells[i][j] for i in range(n)] for j in range(n)] \
            + [[cells[i][i] for i in range(n)], [cells[i][n - 1 - i] for i in range(n)]]
        pairs = {frozenset(c) for r in cells for c in r}
        ok = len(pairs) == 36 and all(len(c) == 2 and c[0] != c[1] for r in cells for c in r) \
            and all(sorted(x for c in l for x in c) == list(range(12)) for l in lines)
        check("Section 6: %s is a pair design of order 6 (36 distinct pairs, every line a perfect matching)" % nm, ok)
    for nm in ["V11-1", "V11-2", "V11-3", "V11-4"]:
        d = load(os.path.join("pair_designs", nm + ".json"))
        cells = d["cells"]
        n = 6
        lines = [cells[i] for i in range(n)] + [[cells[i][j] for i in range(n)] for j in range(n)] \
            + [[cells[i][i] for i in range(n)], [cells[i][n - 1 - i] for i in range(n)]]
        ok = len({tuple(sorted(c)) for r in cells for c in r}) == 36 \
            and all(sorted(x for c in l for x in c) == [0, 0] + list(range(1, 11)) for l in lines)
        check("Section 6: %s is an array of the variant with 11 symbols" % nm, ok)
    h = load("horner8_pair_design.json")
    val = h["A"] + h["B"]
    G = [[val[a] * val[b] for a, b in r] for r in h["cells"]]
    L, d1, d2 = magic_lines(G)
    cells = h["cells"]
    lines = [cells[i] for i in range(8)] + [[cells[i][j] for i in range(8)] for j in range(8)] \
        + [[cells[i][i] for i in range(8)], [cells[i][7 - i] for i in range(8)]]
    check("Section 6: Horner's square of order 8 is a pair design with entries x_a x_b; all 18 lines have sum 840",
          G == h["grid"] and all(sum(l) == 840 for l in L + [d1, d2])
          and all(sorted(x for c in l for x in c) == list(range(16)) for l in lines))
    table5 = [[(0, 1), (2, 3), (4, 5), (6, 7), (8, 9), (10, 11)], [(2, 4), (5, 6), (8, 10), (0, 11), (3, 7), (1, 9)],
              [(6, 10), (7, 8), (9, 11), (1, 4), (0, 2), (3, 5)], [(7, 9), (1, 10), (2, 6), (3, 8), (5, 11), (0, 4)],
              [(3, 11), (0, 9), (1, 7), (2, 5), (4, 10), (6, 8)], [(5, 8), (4, 11), (0, 3), (9, 10), (1, 6), (2, 7)]]
    dA = load(os.path.join("pair_designs", "D6-A.json"))["cells"]
    check("Section 6: Table 5 as printed is the design D6-A",
          [[tuple(sorted(c)) for c in r] for r in dA] == table5)
    check("Section 6: the design of Table 5 has no real solution with 36 distinct entries "
          "(exact computation over Q(sqrt 2), given the three linear and three binary relations)",
          d6a_no_real_point(table5))
    # shift invariance of the differences of line sums
    d = load(os.path.join("pair_designs", "D6-A.json"))
    cells = d["cells"]
    random.seed(3)
    x = [F(random.randint(1, 40)) for _ in range(12)]
    lines = [cells[i] for i in range(6)] + [[cells[i][j] for i in range(6)] for j in range(6)]
    q = lambda y: [sum(y[a] * y[b] for a, b in l) for l in lines]
    q0, q1 = q(x), q([t + 17 for t in x])
    check("Section 6: adding a constant to every x changes all line sums by the same amount",
          len({b - a for a, b in zip(q0, q1)}) == 1)


class R2:
    """p + q sqrt(2) with rational p, q."""
    __slots__ = ("p", "q")

    def __init__(self, p=0, q=0):
        self.p, self.q = F(p), F(q)

    @staticmethod
    def of(x):
        return x if isinstance(x, R2) else R2(x)

    def __add__(self, o):
        o = R2.of(o)
        return R2(self.p + o.p, self.q + o.q)

    def __sub__(self, o):
        o = R2.of(o)
        return R2(self.p - o.p, self.q - o.q)

    def __mul__(self, o):
        o = R2.of(o)
        return R2(self.p * o.p + 2 * self.q * o.q, self.p * o.q + self.q * o.p)

    def __truediv__(self, o):
        o = R2.of(o)
        n = o.p * o.p - 2 * o.q * o.q
        return self * R2(o.p / n, -o.q / n)

    def iszero(self):
        return self.p == 0 and self.q == 0

    def sign(self):
        """Sign of the real number p + q sqrt 2."""
        if self.q == 0 or (self.p > 0) == (self.q > 0) and self.p != 0:
            return (self.p > 0) - (self.p < 0) if self.p != 0 else 0
        if self.p == 0:
            return (self.q > 0) - (self.q < 0)
        big = self.p * self.p > 2 * self.q * self.q      # opposite signs: the larger term decides
        return ((self.p > 0) - (self.p < 0)) if big else ((self.q > 0) - (self.q < 0))


def d6a_no_real_point(cells):
    """The design of Table 5. Given (Singular certificates) that a solution with distinct entries satisfies
    x3+x9 = x4+x6, x1+x2 = x8+x11, x0+x7 = x5+x10 and the three binary relations, each quadruple is
    (m+h, m-h, m+kh, m-kh) with k = 3 + 2 sqrt 2 or its inverse. For each of the 8 choices this substitutes into
    the 13 differences of line sums and shows: either h_i h_j = 0 for all i != j (repeated entries), or the
    reciprocals of h1, h2, h3 lie on a conic whose quadratic form is definite (no real point)."""
    VARS = ["m1", "m2", "m3", "h1", "h2", "h3"]
    MONS = [(i, j) for i in range(6) for j in range(i, 6)]
    kap = (R2(3, 2), R2(3, -2))

    def lin(m, h, c):                                   # m + c h as a vector over the six variables
        v = [R2() for _ in range(6)]
        v[m] = R2(1)
        v[h] = R2.of(c)
        return v

    def family(k1, k2, k3):
        x = [None] * 12
        x[4], x[6], x[9], x[3] = lin(0, 3, 1), lin(0, 3, -1), lin(0, 3, k1), lin(0, 3, R2() - k1)
        x[8], x[11], x[2], x[1] = lin(1, 4, 1), lin(1, 4, -1), lin(1, 4, k2), lin(1, 4, R2() - k2)
        x[5], x[10], x[7], x[0] = lin(2, 5, 1), lin(2, 5, -1), lin(2, 5, k3), lin(2, 5, R2() - k3)
        return x

    lines = [cells[i] for i in range(6)] + [[cells[i][j] for i in range(6)] for j in range(6)] \
        + [[cells[i][i] for i in range(6)], [cells[i][5 - i] for i in range(6)]]

    def quad(line, x):
        q = {m: R2() for m in MONS}
        for a, b in line:
            for i in range(6):
                for j in range(6):
                    q[(min(i, j), max(i, j))] = q[(min(i, j), max(i, j))] + x[a][i] * x[b][j]
        return q

    def rref(rows):
        rows = [r[:] for r in rows]
        out, col = [], 0
        while rows and col < len(MONS):
            piv = next((r for r in rows if not r[col].iszero()), None)
            if piv is None:
                col += 1
                continue
            rows.remove(piv)
            piv = [v / piv[col] for v in piv]
            rows = [[v - r[col] * w for v, w in zip(r, piv)] for r in rows]
            out = [[v - r[col] * w for v, w in zip(r, piv)] for r in out] + [piv]
            col += 1
        return out

    good = 0
    for k1 in kap:
        for k2 in kap:
            for k3 in kap:
                x = family(k1, k2, k3)
                qs = [quad(l, x) for l in lines]
                R = rref([[qs[i][m] - qs[0][m] for m in MONS] for i in range(1, 14)])
                E = [dict(zip(MONS, r)) for r in R]
                hh = [(3, 4), (3, 5), (4, 5)]
                if len(R) == 6:
                    # the three products h_i h_j must lie in the row space: adding them keeps the rank
                    extra = [[R2(1) if m == t else R2() for m in MONS] for t in hh]
                    if len(rref(R + extra)) != 6:
                        return False
                    continue
                if len(R) != 3:
                    return False
                # expected shape: (m1-m3) h2 + A1, (m1-m2) h3 + A2, (m2-m3) h1 + A3 with A quadratic in h
                shape = [((0, 4), (2, 4)), ((0, 5), (1, 5)), ((1, 3), (2, 3))]
                A = []
                for e, (plus, minus) in zip(E, shape):
                    for m, v in e.items():
                        want = 1 if m == plus else -1 if m == minus else None
                        if want is not None:
                            if not (v - want).iszero():
                                return False
                        elif m not in hh and not v.iszero():
                            return False
                    A.append([e[t] for t in hh])             # coefficients of h1h2, h1h3, h2h3
                # h1 h3 E1 - h1 h2 E2 - h2 h3 E3 = (h1 h2 h3)^2 C(1/h1, 1/h2, 1/h3); C in z1, z2, z3:
                z = {}
                zmon = {(0, 0): (0, 0), (0, 1): (0, 1), (0, 2): (0, 2), (1, 1): (1, 1), (1, 2): (1, 2), (2, 2): (2, 2)}
                for key in zmon:
                    z[key] = R2()
                # h1h3 * (h1h2, h1h3, h2h3) -> z2z3, z2^2, z1z2 ; h1h2 * (...) -> z3^2, z2z3, z1z3 ; h2h3 * (...) -> z1z3, z1z2, z1^2
                for coef, keys, sgn in ((A[0], [(1, 2), (1, 1), (0, 1)], 1), (A[1], [(2, 2), (1, 2), (0, 2)], -1),
                                        (A[2], [(0, 2), (0, 1), (0, 0)], -1)):
                    for c, key in zip(coef, keys):
                        z[key] = z[key] + c * sgn
                half = R2(F(1, 2))
                Mx = [[z[(0, 0)], z[(0, 1)] * half, z[(0, 2)] * half],
                      [z[(0, 1)] * half, z[(1, 1)], z[(1, 2)] * half],
                      [z[(0, 2)] * half, z[(1, 2)] * half, z[(2, 2)]]]
                d1 = Mx[0][0]
                d2 = Mx[0][0] * Mx[1][1] - Mx[0][1] * Mx[1][0]
                d3 = (Mx[0][0] * (Mx[1][1] * Mx[2][2] - Mx[1][2] * Mx[2][1])
                      - Mx[0][1] * (Mx[1][0] * Mx[2][2] - Mx[1][2] * Mx[2][0])
                      + Mx[0][2] * (Mx[1][0] * Mx[2][1] - Mx[1][1] * Mx[2][0]))
                signs = (d1.sign(), d2.sign(), d3.sign())
                if signs not in ((1, 1, 1), (-1, 1, -1)):       # positive or negative definite
                    return False
                good += 1
    return good == 2


if __name__ == "__main__":
    section2()
    section3()
    section4()
    section5()
    section6()
    print("\n%d checks, %d failed" % (len(RESULTS), RESULTS.count(False)))
    raise SystemExit(1 if RESULTS.count(False) else 0)
