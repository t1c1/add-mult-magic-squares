"""D6-A: the non-degenerate component in exact arithmetic over K = Q(sqrt 2).

By the certificates in data/pair_designs/certificates/order6/D6-A-cert-verify-char0.* a solution with distinct
entries lies in the linear space
  x3 + x9 = x4 + x6,  x1 + x2 = x8 + x11,  x0 + x7 = x5 + x10
and satisfies three binary quadratic relations that force, for each of the three quadruples, values
  inner pair m -/+ h, outer pair m -/+ k h,   k in {kappa, 1/kappa}, kappa = 3 + 2 sqrt 2 = (1 + sqrt 2)^2:
  Q1: x4 = m1 + h1, x6 = m1 - h1, x9 = m1 + k1 h1, x3 = m1 - k1 h1
  Q2: x8 = m2 + h2, x11 = m2 - h2, x2 = m2 + k2 h2, x1 = m2 - k2 h2
  Q3: x5 = m3 + h3, x10 = m3 - h3, x7 = m3 + k3 h3, x0 = m3 - k3 h3
This script substitutes that 6-parameter family into the 13 line differences for each choice of (k1, k2, k3) and
row-reduces the resulting quadratic forms in (m1, m2, m3, h1, h2, h3) over K. Usage: d6a_family.py <design.json>"""
from __future__ import annotations
import sys, os, itertools
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(__file__))
import ppd


class K:
    """a + b sqrt2, exact."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = Fr(a); self.b = Fr(b)

    def __add__(s, o): o = kk(o); return K(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __neg__(s): return K(-s.a, -s.b)
    def __sub__(s, o): o = kk(o); return K(s.a - o.a, s.b - o.b)
    def __rsub__(s, o): return kk(o) - s
    def __mul__(s, o): o = kk(o); return K(s.a * o.a + 2 * s.b * o.b, s.a * o.b + s.b * o.a)
    __rmul__ = __mul__
    def inv(s):
        nrm = s.a * s.a - 2 * s.b * s.b
        return K(s.a / nrm, -s.b / nrm)
    def __truediv__(s, o): return s * kk(o).inv()
    def iszero(s): return s.a == 0 and s.b == 0
    def __eq__(s, o): o = kk(o); return s.a == o.a and s.b == o.b
    def __float__(s): return float(s.a) + float(s.b) * 2 ** 0.5
    def conj(s): return K(s.a, -s.b)
    def __repr__(s):
        if s.b == 0: return str(s.a)
        if s.a == 0: return "%s*r2" % s.b
        return "(%s%s%s*r2)" % (s.a, "+" if s.b > 0 else "-", abs(s.b))


def kk(o):
    return o if isinstance(o, K) else K(o)


KAPPA = K(3, 2)
VARS = ["m1", "m2", "m3", "h1", "h2", "h3"]
MONS = [(i, j) for i in range(6) for j in range(i, 6)]


def family(k1, k2, k3):
    """x_a as a linear form (list of 6 K-coefficients) in (m1, m2, m3, h1, h2, h3)."""
    def lin(mi, hi, c):
        v = [K(0)] * 6
        v[mi] = K(1); v[3 + hi] = kk(c)
        return v
    x = [None] * 12
    x[4] = lin(0, 0, 1); x[6] = lin(0, 0, -1); x[9] = lin(0, 0, k1); x[3] = lin(0, 0, -k1)
    x[8] = lin(1, 1, 1); x[11] = lin(1, 1, -1); x[2] = lin(1, 1, k2); x[1] = lin(1, 1, -k2)
    x[5] = lin(2, 2, 1); x[10] = lin(2, 2, -1); x[7] = lin(2, 2, k3); x[0] = lin(2, 2, -k3)
    return x


def quad_of_line(cells, line, x):
    q = {m: K(0) for m in MONS}
    for (r, c) in line:
        a, b = cells[r][c]
        for i in range(6):
            if x[a][i].iszero(): continue
            for j in range(6):
                if x[b][j].iszero(): continue
                m = (min(i, j), max(i, j))
                q[m] = q[m] + x[a][i] * x[b][j]
    return q


def rref(rows):
    rows = [r[:] for r in rows]
    piv = []
    r0 = 0
    ncol = len(rows[0])
    for c in range(ncol):
        p = next((i for i in range(r0, len(rows)) if not rows[i][c].iszero()), None)
        if p is None: continue
        rows[r0], rows[p] = rows[p], rows[r0]
        inv = rows[r0][c].inv()
        rows[r0] = [v * inv for v in rows[r0]]
        for i in range(len(rows)):
            if i != r0 and not rows[i][c].iszero():
                f = rows[i][c]
                rows[i] = [vi - f * vr for vi, vr in zip(rows[i], rows[r0])]
        piv.append(c); r0 += 1
        if r0 == len(rows): break
    return rows[:r0], piv


def show(row):
    out = []
    for (i, j), v in zip(MONS, row):
        if not v.iszero():
            out.append("%s*%s*%s" % (v, VARS[i], VARS[j]))
    return " + ".join(out)


if __name__ == "__main__":
    d = ppd.load(sys.argv[1])
    cells = d["cells"]
    L = ppd.lines_of(6)
    kinv = KAPPA.inv()
    for k2, k3 in itertools.product((KAPPA, kinv), repeat=2):
        x = family(KAPPA, k2, k3)
        qs = [quad_of_line(cells, l, x) for l in L]
        rows = [[qs[i][m] - qs[0][m] for m in MONS] for i in range(1, len(L))]
        R, piv = rref(rows)
        print("=== k1 = kappa, k2 = %s, k3 = %s: rank of the 13 restricted quadrics = %d" % (k2, k3, len(R)))
        for r in R:
            print("   ", show(r))
