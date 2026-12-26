"""PARI helpers (cypari): torsion, rank bounds and rational points for the Tate curves, mapped to the Tate model.

PARI is used only to FIND points and to report torsion and rank; every point is re-checked on the curve with ec7.py.
"""
from __future__ import annotations

from fractions import Fraction as Fr

from cypari import pari

pari.allocatemem(400 * 1024 * 1024, silent=True)

# One definition per call: cypari evaluates one expression per string.
# curveinfo: torsion, rank bounds, independent points (on the Tate model), canonical heights, conductor, minimal model.
# smallpoints: all points of naive height <= B on the minimal model, mapped to the Tate model, with canonical heights.
pari("tatecurve(d) = my(b=d^3-d^2, c=d^2-d); ellinit([1-c,-b,-b,0,0])")
pari("curveinfo(d, eff=0) = my(E = tatecurve(d), v, Em, tor, rk, pts); Em = ellminimalmodel(E, &v); "
     "tor = elltors(Em); rk = ellrank(Em, eff); pts = rk[4]; "
     "[tor[1], tor[2], rk[1], rk[2], apply(P -> ellchangepointinv(P, v), pts), "
     "apply(P -> ellheight(Em, P), pts), ellglobalred(Em)[1], Em[1..5]]")
pari("smallpoints(d, B) = my(E = tatecurve(d), v, Em, L); Em = ellminimalmodel(E, &v); L = ellratpoints(Em, B); "
     "[apply(P -> ellchangepointinv(P, v), L), apply(P -> ellheight(Em, P), L)]")
pari("hpair(d, P, Q) = my(E = tatecurve(d)); ellheight(E, P, Q)")



def frac(g):
    return Fr(str(g))


def pt(g):
    return (frac(g[0]), frac(g[1]))


def gp_pt(P):
    return "[%s,%s]" % (P[0], P[1])


def curveinfo(d, eff=0):
    r = pari("curveinfo(%s,%d)" % (Fr(d), eff))
    return {
        "tors_order": int(r[0]),
        "tors_struct": [int(x) for x in r[1]],
        "rank_lo": int(r[2]),
        "rank_hi": int(r[3]),
        "points": [pt(P) for P in r[4]],
        "heights": [float(h) for h in r[5]],
        "conductor": int(r[6]),
        "minimal_model": [int(x) for x in r[7]],
    }


def smallpoints(d, B):
    r = pari("smallpoints(%s,%d)" % (Fr(d), B))
    return [pt(P) for P in r[0]], [float(h) for h in r[1]]


def hpair(d, P, Q):
    return float(pari("hpair(%s,%s,%s)" % (Fr(d), gp_pt(P), gp_pt(Q))))
