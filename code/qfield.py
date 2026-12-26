"""The field K = Q(a, c) with a^2 = 8065, c^2 = 1185: elements p + q a + r c + s ac with rational p, q, r, s."""
from fractions import Fraction as F

A2, C2 = 8065, 1185


class K:
    __slots__ = ("v",)

    def __init__(self, p=0, q=0, r=0, s=0):
        self.v = (F(p), F(q), F(r), F(s))

    @staticmethod
    def of(x):
        return x if isinstance(x, K) else K(x)

    def __add__(self, o):
        o = K.of(o)
        return K(*[x + y for x, y in zip(self.v, o.v)])

    __radd__ = __add__

    def __neg__(self):
        return K(*[-x for x in self.v])

    def __sub__(self, o):
        return self + (-K.of(o))

    def __rsub__(self, o):
        return K.of(o) + (-self)

    def __mul__(self, o):
        o = K.of(o)
        p, q, r, s = self.v
        P, Q, R, S = o.v
        return K(p * P + q * Q * A2 + r * R * C2 + s * S * A2 * C2,
                 p * Q + q * P + (r * S + s * R) * C2,
                 p * R + r * P + (q * S + s * Q) * A2,
                 p * S + s * P + q * R + r * Q)

    __rmul__ = __mul__

    def conj_a(self):
        p, q, r, s = self.v
        return K(p, -q, r, -s)

    def conj_c(self):
        p, q, r, s = self.v
        return K(p, q, -r, -s)

    def inverse(self):
        # x * x.conj_a() lies in Q(c); times its c-conjugate it is rational
        m = self * self.conj_a()
        n = m * m.conj_c()
        return self.conj_a() * m.conj_c() * K(1 / n.v[0])

    def __truediv__(self, o):
        return self * K.of(o).inverse()

    def __rtruediv__(self, o):
        return K.of(o) * self.inverse()

    def __pow__(self, n):
        r = K(1)
        for _ in range(n):
            r = r * self
        return r

    def __eq__(self, o):
        return self.v == K.of(o).v

    def __hash__(self):
        return hash(self.v)

    def approx(self):
        from decimal import Decimal, getcontext
        getcontext().prec = 50
        a, c = Decimal(A2).sqrt(), Decimal(C2).sqrt()
        d = lambda f: Decimal(f.numerator) / Decimal(f.denominator)
        return d(self.v[0]) + d(self.v[1]) * a + d(self.v[2]) * c + d(self.v[3]) * a * c
