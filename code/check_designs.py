"""Section 6 of the paper: pair designs, and the exact last step for the design of Table 5."""
import os
import random
from fractions import Fraction as F

from common import check, load, magic_lines


# the pair design printed as Table 5 of the paper
TABLE5 = [[(0, 1), (2, 3), (4, 5), (6, 7), (8, 9), (10, 11)], [(2, 4), (5, 6), (8, 10), (0, 11), (3, 7), (1, 9)],
          [(6, 10), (7, 8), (9, 11), (1, 4), (0, 2), (3, 5)], [(7, 9), (1, 10), (2, 6), (3, 8), (5, 11), (0, 4)],
          [(3, 11), (0, 9), (1, 7), (2, 5), (4, 10), (6, 8)], [(5, 8), (4, 11), (0, 3), (9, 10), (1, 6), (2, 7)]]


def run():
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
    dA = load(os.path.join("pair_designs", "D6-A.json"))["cells"]
    check("Section 6: Table 5 as printed is the design D6-A",
          [[tuple(sorted(c)) for c in r] for r in dA] == TABLE5)
    definite = d6a_no_real_point(TABLE5)
    check("Section 6: the design of Table 5 has no real solution with 36 distinct entries "
          "(exact computation over Q(sqrt 2), given the three linear and three binary relations)",
          sorted(definite) == ["negative", "positive"],
          "six of the eight choices of signs force h_i h_j = 0; the other two give a conic in 1/h with a "
          "positive and a negative definite form")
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
    reciprocals of h1, h2, h3 lie on a conic whose quadratic form is definite (no real point).
    Returns the kinds of definite forms found, "positive" and "negative" in some order, or [] if anything else
    occurs."""
    # the six unknowns are m1, m2, m3, h1, h2, h3, in this order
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

    definite = []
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
                        return []
                    continue
                if len(R) != 3:
                    return []
                # expected shape: (m1-m3) h2 + A1, (m1-m2) h3 + A2, (m2-m3) h1 + A3 with A quadratic in h
                shape = [((0, 4), (2, 4)), ((0, 5), (1, 5)), ((1, 3), (2, 3))]
                A = []
                for e, (plus, minus) in zip(E, shape):
                    for m, v in e.items():
                        want = 1 if m == plus else -1 if m == minus else None
                        if want is not None:
                            if not (v - want).iszero():
                                return []
                        elif m not in hh and not v.iszero():
                            return []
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
                    return []
                definite.append("positive" if signs == (1, 1, 1) else "negative")
    return definite
