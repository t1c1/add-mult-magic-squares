"""Survey of the Tate curves E_d with a point of order 7, d = p/q of height <= H: torsion, rank bounds, points.

d, 1/(1-d) and (d-1)/d give the same curve (T replaced by a multiple), so one d per orbit is kept.
Output: one JSON line per orbit in the file given as argv[2].
usage: survey.py H out.jsonl [Hmin]
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction as Fr
from math import gcd

from cypari import pari

import paricurve as pc
from ec7 import tate7


def height(d):
    return max(abs(d.numerator), d.denominator)


def orbit_rep(d):
    orb = [d, 1 / (1 - d), (d - 1) / d]
    return min(orb, key=lambda t: (height(t), abs(t), t))


def all_d(H, Hmin=1):
    out = set()
    for q in range(1, H + 1):
        for p in range(-H, H + 1):
            if gcd(abs(p), q) != 1:
                continue
            d = Fr(p, q)
            if d in (0, 1):
                continue
            if d ** 3 - 8 * d ** 2 + 5 * d + 1 == 0:
                continue
            r = orbit_rep(d)
            if Hmin <= height(r) <= H:
                out.add(r)
    return sorted(out, key=lambda t: (height(t), t))


def main():
    H = int(sys.argv[1])
    out = sys.argv[2]
    Hmin = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    ds = all_d(H, Hmin)
    t0 = time.time()
    n = nr = 0
    with open(out, "a") as f:
        for d in ds:
            try:
                g = pari("alarm(8, curveinfo(%s))" % d)
                if str(pari("type")(g)) == '"t_ERROR"':
                    rec = {"d": str(d), "error": "alarm"}
                else:
                    E = tate7(d)
                    pts = [pc.pt(P) for P in g[4]]
                    assert all(E.on(P) for P in pts)
                    rec = {"d": str(d), "tors": [int(x) for x in g[1]], "rank_lo": int(g[2]), "rank_hi": int(g[3]),
                           "points": [[str(P[0]), str(P[1])] for P in pts], "heights": [float(h) for h in g[5]],
                           "conductor": int(g[6])}
                    nr += rec["rank_lo"] >= 1
            except Exception as ex:  # noqa: BLE001
                rec = {"d": str(d), "error": str(ex)[:100]}
            f.write(json.dumps(rec) + "\n")
            n += 1
    print("orbits", n, "with rank_lo>=1:", nr, "time %.1fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
