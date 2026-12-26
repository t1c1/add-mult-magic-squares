"""Order-7 elliptic add-mult squares in exact rational arithmetic.

Tate normal form with a point of order 7 and the function Phi of three points.
Points are (x, y) tuples of Fractions; the point at infinity is None.
"""
from __future__ import annotations

from fractions import Fraction as Fr
from math import gcd

N = 7


class Curve:
    """y^2 + a1 xy + a3 y = x^3 + a2 x^2 + a4 x + a6 over Q."""

    def __init__(self, a1, a2, a3, a4, a6):
        self.a1, self.a2, self.a3, self.a4, self.a6 = (Fr(a) for a in (a1, a2, a3, a4, a6))

    def disc(self):
        a1, a2, a3, a4, a6 = self.a1, self.a2, self.a3, self.a4, self.a6
        b2 = a1 * a1 + 4 * a2
        b4 = 2 * a4 + a1 * a3
        b6 = a3 * a3 + 4 * a6
        b8 = a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
        return -b2 * b2 * b8 - 8 * b4 ** 3 - 27 * b6 * b6 + 9 * b2 * b4 * b6

    def on(self, P):
        if P is None:
            return True
        x, y = P
        return y * y + self.a1 * x * y + self.a3 * y == x ** 3 + self.a2 * x * x + self.a4 * x + self.a6

    def neg(self, P):
        if P is None:
            return None
        x, y = P
        return (x, -y - self.a1 * x - self.a3)

    def slope(self, P, Q):
        """Slope of the line through P and Q (tangent if P == Q). Raises if it is not finite."""
        if P is None or Q is None:
            raise ZeroDivisionError("slope with the point at infinity")
        x1, y1 = P
        x2, y2 = Q
        if x1 != x2:
            return (y2 - y1) / (x2 - x1)
        if y1 != y2:
            raise ZeroDivisionError("vertical line (P = -Q)")
        den = 2 * y1 + self.a1 * x1 + self.a3
        if den == 0:
            raise ZeroDivisionError("vertical tangent (2P = O)")
        return (3 * x1 * x1 + 2 * self.a2 * x1 + self.a4 - self.a1 * y1) / den

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2 and (y1 != y2 or 2 * y1 + self.a1 * x1 + self.a3 == 0):
            return None
        lam = self.slope(P, Q)
        x3 = lam * lam + self.a1 * lam - self.a2 - x1 - x2
        y3 = -(lam + self.a1) * x3 - (y1 - lam * x1) - self.a3
        return (x3, y3)

    def mul(self, n, P):
        if n < 0:
            return self.mul(-n, self.neg(P))
        R = None
        Q = P
        while n:
            if n & 1:
                R = self.add(R, Q)
            Q = self.add(Q, Q)
            n >>= 1
        return R

    def order(self, P, bound=12):
        Q = P
        for n in range(1, bound + 1):
            if Q is None:
                return n
            Q = self.add(Q, P)
        return None

    def phi(self, X1, X2, X3):
        """Phi(X1, X2, X3) = -(slope(X1, X2) + slope(X1 + X2, X3) + a1)."""
        return -(self.slope(X1, X2) + self.slope(self.add(X1, X2), X3) + self.a1)


def tate7(d):
    """Tate normal form with T = (0, 0) of order 7: b = d^3 - d^2, c = d^2 - d."""
    d = Fr(d)
    b = d ** 3 - d ** 2
    c = d ** 2 - d
    return Curve(1 - c, -b, -b, 0, 0)


def tate5(b):
    """Tate normal form with T = (0, 0) of order 5 (b = c). Used only for a negative control."""
    b = Fr(b)
    return Curve(1 - b, -b, -b, 0, 0)


T0 = (Fr(0), Fr(0))

# Linear forms k_m(i, j) = A_m * i + B_m * j (mod 7), vanishing on directions (1,2), (1,3), (1,4); k1 + k2 + k3 = 0.
FORMS = ((-2, 1), (6, -2), (-4, 1))


def forms_for(c1, c2, c3, n=N):
    """Three forms vanishing on directions (1, c1), (1, c2), (1, c3) with zero sum (mod n)."""
    w = ((c2 - c3) % n, (c3 - c1) % n, (c1 - c2) % n)
    fs = tuple(((w[m] * c) % n, (-w[m]) % n) for m, c in enumerate((c1, c2, c3)))
    assert sum(f[0] for f in fs) % n == 0 and sum(f[1] for f in fs) % n == 0
    return fs


def build(E, T, U, V, W, forms=FORMS, e=0, n=N):
    """n x n array M[i][j] = Phi(U + k1 T, V + k2 T, W + (k3 + e) T), k_m = forms[m] . (i, j) mod n."""
    mult = [E.mul(k, T) for k in range(n)]
    Us = [E.add(U, mult[k]) for k in range(n)]
    Vs = [E.add(V, mult[k]) for k in range(n)]
    Ws = [E.add(W, mult[k]) for k in range(n)]
    M = []
    for i in range(n):
        row = []
        for j in range(n):
            k1 = (forms[0][0] * i + forms[0][1] * j) % n
            k2 = (forms[1][0] * i + forms[1][1] * j) % n
            k3 = (forms[2][0] * i + forms[2][1] * j + e) % n
            row.append(E.phi(Us[k1], Vs[k2], Ws[k3]))
        M.append(row)
    return M


def directions(n=N):
    return [(0, 1), (1, 0)] + [(1, c) for c in range(1, n)]


def lines(direction, n=N):
    """The n parallel lines of a direction of (Z/n)^2, n prime, each a list of n cells."""
    d1, d2 = direction
    seen, out = set(), []
    for i0 in range(n):
        for j0 in range(n):
            if (i0, j0) in seen:
                continue
            L = [((i0 + h * d1) % n, (j0 + h * d2) % n) for h in range(n)]
            seen.update(L)
            out.append(L)
    assert len(out) == n
    return out


def class_report(M, n=N):
    """For each direction: (list of line sums, list of line products)."""
    rep = {}
    for dr in directions(n):
        sums, prods = [], []
        for L in lines(dr, n):
            s, p = 0, 1
            for (i, j) in L:
                s += M[i][j]
                p *= M[i][j]
            sums.append(s)
            prods.append(p)
        rep[dr] = (sums, prods)
    return rep


def magic_classes(M, n=N):
    """Reference S, P from the rows; for each direction (#lines with sum S, #lines with product P)."""
    rep = class_report(M, n)
    S, P = rep[(0, 1)][0][0], rep[(0, 1)][1][0]
    return S, P, {dr: (sum(1 for s in v[0] if s == S), sum(1 for p in v[1] if p == P)) for dr, v in rep.items()}


def pandiagonal_ok(M, n=N):
    """True iff rows, columns and both diagonal directions (all 4n lines) share one sum and one product."""
    S, P, cl = magic_classes(M, n)
    return all(cl[dr] == (n, n) for dr in ((0, 1), (1, 0), (1, 1), (1, n - 1)))


def to_integers(M):
    """Scale a rational array to coprime integers (sign kept). Returns (integer array, scale as Fraction)."""
    flat = [x for row in M for x in row]
    L = 1
    for x in flat:
        L = L * x.denominator // gcd(L, x.denominator)
    g = 0
    for x in flat:
        g = gcd(g, x.numerator * (L // x.denominator))
    scale = Fr(L, g)
    return [[int(x * scale) for x in row] for row in M], scale


def P2F(s):
    """Fraction from a PARI rational printed as a string."""
    return Fr(str(s))
