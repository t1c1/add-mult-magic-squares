"""Section 4 of the paper: the complete lists of semi-magic squares and the squares with 23 of 24 conditions."""
import itertools
from fractions import Fraction as F
from functools import reduce
from math import gcd, prod

from common import check, load, magic_lines, pt
from elliptic import Curve, square5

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


def run():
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
