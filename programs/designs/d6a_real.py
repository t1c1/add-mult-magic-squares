"""D6-A: explicit real points of the non-degenerate curve, checked numerically and then exactly over Q(sqrt 2).
Family (k1,k2,k3) = (kappa, kappa, 1/kappa); the three quadrics are linear in m, and 1/h lies on a conic.
Usage: d6a_real.py <design.json> <out.json>"""
from __future__ import annotations
import sys, os, json, itertools
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
import ppd
from d6a_family import K, KAPPA, family, quad_of_line, rref, MONS, VARS

d = ppd.load(sys.argv[1]); cells = d["cells"]; L = ppd.lines_of(6)
kinv = KAPPA.inv()
x = family(KAPPA, KAPPA, kinv)
qs = [quad_of_line(cells, l, x) for l in L]
rows = [[qs[i][m] - qs[0][m] for m in MONS] for i in range(1, len(L))]
R, piv = rref(rows)
assert len(R) == 3
E = [dict(zip(MONS, r)) for r in R]
idx = {v: i for i, v in enumerate(VARS)}
def co(e, a, b):
    i, j = idx[a], idx[b]; return e[(min(i, j), max(i, j))]
# E1: (m1 - m3) h2 + ..., E2: (m1 - m2) h3 + ..., E3: (m2 - m3) h1 + ...
for e, (ma, mb, h) in zip(E, (("m1", "m3", "h2"), ("m1", "m2", "h3"), ("m2", "m3", "h1"))):
    assert co(e, ma, h) == 1 and co(e, mb, h) == -1, "unexpected shape"
    for (i, j), v in e.items():
        if not v.iszero() and (i < 3) and not ({VARS[i], VARS[j]} in ({ma, h}, {mb, h})):
            raise SystemExit("unexpected m-term")
hh = [("h1", "h2"), ("h1", "h3"), ("h2", "h3")]
A = [[co(e, a, b) for (a, b) in hh] for e in E]     # h-parts of E1, E2, E3
print("E1: (m1-m3) h2 + %s h1h2 + %s h1h3 + %s h2h3 = 0" % tuple(A[0]))
print("E2: (m1-m2) h3 + %s h1h2 + %s h1h3 + %s h2h3 = 0" % tuple(A[1]))
print("E3: (m2-m3) h1 + %s h1h2 + %s h1h3 + %s h2h3 = 0" % tuple(A[2]))
# consistency (m1-m3) = (m1-m2) + (m2-m3), times h1 h2 h3, in z_i = 1/h_i (times z1^2 z2^2 z3^2):
# -(E1 hpart)/h2 = -(E2 hpart)/h3 - (E3 hpart)/h1
# E1 hpart / h2 = a0 h1 + a1 h1 h3 / h2 + a2 h3 -> in z (after multiplying by z1 z2 z3 ... ) build the conic directly:
def conic():
    # monomials z1^2,z2^2,z3^2,z1z2,z1z3,z2z3 ; h1 -> z2 z3, h2 -> z1 z3, h3 -> z1 z2 (times common factor)
    c = {m: K(0) for m in ("11", "22", "33", "12", "13", "23")}
    def add(term, coef, sign):
        c[term] = c[term] + coef * sign
    # T1 = E1h/h2 = A00 h1 + A01 h1h3/h2 + A02 h3 ; in z: h1 = 1/z1 etc; multiply everything by z1 z2 z3:
    #   h1 -> z2 z3 ; h3 -> z1 z2 ; h1 h3 / h2 -> z2^2 ; h2 -> z1 z3 ; h1 h2 / h3 -> z3^2 ; h2 h3 / h1 -> z1^2
    add("23", A[0][0], 1); add("22", A[0][1], 1); add("12", A[0][2], 1)                    # T1
    add("33", A[1][0], -1); add("23", A[1][1], -1); add("13", A[1][2], -1)                 # -T2, T2 = E2h/h3
    add("13", A[2][0], -1); add("12", A[2][1], -1); add("11", A[2][2], -1)                 # -T3, T3 = E3h/h1
    return c
C = conic()
print("conic in z = (1/h1, 1/h2, 1/h3):", " + ".join("%s*z%s*z%s" % (v, k[0], k[1]) for k, v in C.items()))
M = np.array([[float(C["11"]), float(C["12"]) / 2, float(C["13"]) / 2], [float(C["12"]) / 2, float(C["22"]), float(C["23"]) / 2], [float(C["13"]) / 2, float(C["23"]) / 2, float(C["33"])]])
print("conic matrix eigenvalues (sqrt2 > 0):", np.linalg.eigvalsh(M))
Mc = np.array([[float(C["11"].conj()), float(C["12"].conj()) / 2, float(C["13"].conj()) / 2], [float(C["12"].conj()) / 2, float(C["22"].conj()), float(C["23"].conj()) / 2], [float(C["13"].conj()) / 2, float(C["23"].conj()) / 2, float(C["33"].conj())]])
print("conjugate conic eigenvalues (other component):", np.linalg.eigvalsh(Mc))

def point_from_z(z):
    """exact point of the curve from z in K^3 on the conic (all z_i nonzero); m3 = 0."""
    h = [zi.inv() for zi in z]
    hp = {"h1": h[0], "h2": h[1], "h3": h[2]}
    def hpart(i): return sum((A[i][k] * hp[a] * hp[b] for k, (a, b) in enumerate(hh)), K(0))
    m1 = -(hpart(0)) / h[1]            # m3 = 0
    m2 = m1 + hpart(1) / h[2]
    y = [m1, m2, K(0), h[0], h[1], h[2]]
    assert (m2 * h[0] + hpart(2)).iszero(), "E3 fails: z is not on the conic"
    return [sum((c * yi for c, yi in zip(xa, y)), K(0)) for xa in x]

def exact_check(xv):
    sums = []
    for l in L:
        s = K(0)
        for (r, c) in l:
            a, b = cells[r][c]; s = s + xv[a] * xv[b]
        sums.append(s)
    prods = []
    for l in L:
        pr = K(1)
        for (r, c) in l:
            a, b = cells[r][c]; pr = pr * (xv[a] * xv[b])
        prods.append(pr)
    ent = [xv[a] * xv[b] for row in cells for (a, b) in row]
    distinct = len({(e.a, e.b) for e in ent}) == 36
    return all(s == sums[0] for s in sums), all(p == prods[0] for p in prods), distinct, sums[0], prods[0], ent

# rational-parameter points of the conic over K: find one K-point by solving for z1 with z2, z3 given when the
# discriminant is a square in K; search small integers.
def ksqrt(v):
    """square root in K of a + b r2 if it exists (rational arithmetic), else None."""
    a, b = v.a, v.b
    if b == 0:
        for cand in (a, a / 2):
            if cand >= 0:
                n, dn = cand.numerator, cand.denominator
                rn, rd = int(round(n ** 0.5)), int(round(dn ** 0.5))
                if rn * rn == n and rd * rd == dn:
                    return K(Fr(rn, rd), 0) if cand == a else K(0, Fr(rn, rd))
        return None
    # (p + q r2)^2 = p^2 + 2 q^2 + 2 p q r2 ; p^2 = (a + sqrt(a^2 - 2 b^2)) / 2
    n = a * a - 2 * b * b
    if n < 0: return None
    num, den = n.numerator, n.denominator
    rn, rd = int(round(num ** 0.5)), int(round(den ** 0.5))
    if rn * rn != num or rd * rd != den: return None
    s = Fr(rn, rd)
    for sg in (1, -1):
        p2 = (a + sg * s) / 2
        if p2 > 0:
            pn, pd = p2.numerator, p2.denominator
            r1, r2_ = int(round(pn ** 0.5)), int(round(pd ** 0.5))
            if r1 * r1 == pn and r2_ * r2_ == pd:
                p = Fr(r1, r2_); q = b / (2 * p)
                if K(p, q) * K(p, q) == v: return K(p, q)
    return None

found = []
rng = range(-6, 7)
for a2, b2, a3, b3 in itertools.product(rng, repeat=4):
    z2, z3 = K(a2, b2), K(a3, b3)
    if z2.iszero() or z3.iszero(): continue
    # C11 z1^2 + (C12 z2 + C13 z3) z1 + (C22 z2^2 + C23 z2 z3 + C33 z3^2) = 0
    qa = C["11"]; qb = C["12"] * z2 + C["13"] * z3; qc = C["22"] * z2 * z2 + C["23"] * z2 * z3 + C["33"] * z3 * z3
    disc = qb * qb - 4 * qa * qc
    r = ksqrt(disc)
    if r is None: continue
    for sg in (1, -1):
        z1 = (-qb + sg * r) / (2 * qa)
        if z1.iszero(): continue
        xv = point_from_z([z1, z2, z3])
        okS, okP, dist, S, P, ent = exact_check(xv)
        if okS and okP and dist:
            found.append(([z1, z2, z3], xv, S))
    if len(found) >= 6: break
print("K-points of the conic giving exact solutions with 36 distinct entries:", len(found))
out = []
for z, xv, S in found[:6]:
    print(" z =", z); print("   x =", xv); print("   common line sum =", S, " float x:", [round(float(v), 4) for v in xv])
    out.append({"z": [[str(v.a), str(v.b)] for v in z], "x": [[str(v.a), str(v.b)] for v in xv], "S": [str(S.a), str(S.b)]})
json.dump(out, open(sys.argv[2], "w"), indent=1)
