"""Exact arithmetic on elliptic curves over Q and the squares built from them.

Curves are given in the form  y^2 + a1 x y + a3 y = x^3 + a2 x^2  (a4 = a6 = 0), which covers

  order 5:  E_b,  a1 = 1 - b,  a2 = a3 = -b                       T = (0,0) of order 5
  order 7:  E_d,  a1 = 1 + d - d^2,  a2 = a3 = d^2 - d^3          T = (0,0) of order 7

Points are pairs of Fractions; None is the point at infinity.

Phi(X1, X2, X3) = -( slope(X1, X2) + slope(X1 + X2, X3) + a1 )

is the function of Bellver-Arnau's note (his formula (2)); analytically it equals
zeta(z1) + zeta(z2) + zeta(z3) - zeta(z1 + z2 + z3).
"""
from fractions import Fraction as F
from functools import reduce
from math import gcd


class Curve:
    def __init__(self, a1, a2, a3):
        self.a1, self.a2, self.a3 = F(a1), F(a2), F(a3)

    @classmethod
    def order5(cls, b):
        b = F(b)
        return cls(1 - b, -b, -b)

    @classmethod
    def order7(cls, d):
        d = F(d)
        return cls(1 + d - d * d, d * d - d ** 3, d * d - d ** 3)

    def on_curve(self, P):
        if P is None:
            return True
        x, y = P
        return y * y + self.a1 * x * y + self.a3 * y == x ** 3 + self.a2 * x * x

    def neg(self, P):
        if P is None:
            return None
        x, y = P
        return (x, -y - self.a1 * x - self.a3)

    def slope(self, P, Q):
        """Slope of the line through P and Q (tangent if P == Q). Both must be affine, and P != -Q."""
        (x1, y1), (x2, y2) = P, Q
        if x1 != x2:
            return (y2 - y1) / (x2 - x1)
        if y1 != y2:
            raise ZeroDivisionError("vertical line")
        den = 2 * y1 + self.a1 * x1 + self.a3
        if den == 0:
            raise ZeroDivisionError("vertical tangent")
        return (3 * x1 * x1 + 2 * self.a2 * x1 - self.a1 * y1) / den

    def add(self, P, Q):
        if P is None:
            return Q
        if Q is None:
            return P
        if P[0] == Q[0] and (P[1] != Q[1] or 2 * P[1] + self.a1 * P[0] + self.a3 == 0):
            return None
        lam = self.slope(P, Q)
        x3 = lam * lam + self.a1 * lam - self.a2 - P[0] - Q[0]
        y3 = -(lam + self.a1) * x3 - (P[1] - lam * P[0]) - self.a3
        return (x3, y3)

    def mul(self, k, P):
        if k < 0:
            return self.mul(-k, self.neg(P))
        R = None
        for _ in range(k):
            R = self.add(R, P)
        return R

    def order_at_most(self, P):
        """Least n <= 12 with nP = O, or 0 if there is none (then P has infinite order, by Mazur)."""
        R = None
        for n in range(1, 13):
            R = self.add(R, P)
            if R is None:
                return n
        return 0

    def phi(self, X1, X2, X3):
        return -(self.slope(X1, X2) + self.slope(self.add(X1, X2), X3) + self.a1)


T = (F(0), F(0))


def square5(b, U, V, W):
    """Bellver-Arnau's elliptic square M(U,V,W): rows i = -2..2, columns j = -2..2,
    M_ij = Phi(U - (i+j)T, V + (2j-i)T, W + (2i-j)T)."""
    E = Curve.order5(b)
    M = []
    for i in range(-2, 3):
        row = []
        for j in range(-2, 3):
            row.append(E.phi(E.add(U, E.mul(-(i + j), T)), E.add(V, E.mul(2 * j - i, T)),
                             E.add(W, E.mul(2 * i - j, T))))
        M.append(row)
    return M


def square7(d, U, V, W):
    """Order 7: rows i = 0..6, columns j = 0..6, k1 = -2i+j, k2 = 6i-2j, k3 = -4i+j (mod 7),
    M_ij = Phi(U + k1 T, V + k2 T, W + k3 T)."""
    E = Curve.order7(d)
    M = []
    for i in range(7):
        row = []
        for j in range(7):
            k1, k2, k3 = (-2 * i + j) % 7, (6 * i - 2 * j) % 7, (-4 * i + j) % 7
            row.append(E.phi(E.add(U, E.mul(k1, T)), E.add(V, E.mul(k2, T)), E.add(W, E.mul(k3, T))))
        M.append(row)
    return M


def primitive(M):
    """Scale a matrix of rationals to coprime integers (sign kept positive if all entries have one sign)."""
    flat = [x for r in M for x in r]
    den = reduce(lambda a, c: a * c // gcd(a, c), [x.denominator for x in flat], 1)
    ints = [int(x * den) for x in flat]
    g = reduce(gcd, ints)
    ints = [v // g for v in ints]
    if all(v < 0 for v in ints):
        ints = [-v for v in ints]
    n = len(M)
    return [ints[n * k:n * k + n] for k in range(n)]


def parse_point(s):
    """'(22680/14641, 6350400/1771561)' -> point"""
    a, b = s.strip().strip("()").split(",")
    return (F(a.strip()), F(b.strip()))
