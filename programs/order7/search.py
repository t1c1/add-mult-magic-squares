"""Search for small order-7 pandiagonal add-mult squares in the elliptic family.

For each d (one per orbit of d -> 1/(1-d)) with a point of infinite order:
  reduced saturated basis G_1..G_r of E_d(Q)/torsion (PARI: ellrank, ellsaturation, LLL on the height matrix),
  small lattice vectors n (points n.G), unordered triples {a, b, c} up to a global sign, sorted by
  energy = 7 (h(a) + h(b) + h(c)) + h(a + b + c),
  and for each triple all seven torsion offsets e (cells k1 + k2 + k3 = e).
The 49 entries are computed exactly; a square is recorded when all entries have one sign and are distinct.
The set of entries does not depend on the choice of the linear forms, so no grid is built here.

usage: search.py survey.jsonl out.jsonl K NVEC ECUT [start] [stop] [tmax_seconds]
  K     triples per curve (lowest energy first)
  NVEC  lattice vectors kept per curve (up to sign)
  ECUT  skip triples with energy/2 above this
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from fractions import Fraction as Fr
from math import gcd

from cypari import pari

import paricurve as pc
from ec7 import N, T0, tate7

pari("redbasis(d) = my(E=tatecurve(d), v, Em, rk, pts, M, U, np); Em = ellminimalmodel(E,&v); rk = ellrank(Em); "
     "pts = rk[4]; if(#pts==0, return([[],[;],rk[1],rk[2]])); pts = ellsaturation(Em, pts, 100); "
     "M = ellheightmatrix(Em, pts); U = qflllgram(M); "
     "np = vector(#pts, j, my(S=[0]); for(i=1,#pts, S = elladd(Em, S, ellmul(Em, pts[i], U[i,j]))); S); "
     "[apply(P->ellchangepointinv(P,v), np), ellheightmatrix(Em, np), rk[1], rk[2]]")


def reduced_basis(d):
    g = pari("alarm(20, redbasis(%s))" % d)
    if str(pari("type")(g)) == '"t_ERROR"':
        return None
    pts = [pc.pt(P) for P in g[0]]
    r = len(pts)
    G = [[float(g[1][i][j]) for j in range(r)] for i in range(r)]
    return pts, G, int(g[2]), int(g[3])


def qform(G, n):
    r = len(n)
    return sum(G[i][j] * n[i] * n[j] for i in range(r) for j in range(r))


def small_vectors(G, nvec):
    r = len(G)
    box = {1: 7, 2: 4, 3: 2, 4: 1}.get(r, 1)
    vs = []
    for n in itertools.product(range(-box, box + 1), repeat=r):
        if not any(n):
            continue
        first = next(x for x in n if x)
        if first < 0:
            continue
        vs.append((qform(G, n), n))
    vs.sort()
    return vs[:nvec]


def vadd(a, b):
    return tuple(x + y for x, y in zip(a, b))


def vneg(a):
    return tuple(-x for x in a)


def triples(G, nvec, K, ecut):
    """Unordered triples of signed lattice vectors, up to a global sign, non-degenerate, lowest energy first."""
    vs = small_vectors(G, nvec)
    signed = [(q, n) for q, n in vs] + [(q, vneg(n)) for q, n in vs]
    zero = tuple([0] * len(G))
    out, seen = [], set()
    for (qa, a), (qb, b), (qc, c) in itertools.combinations(signed, 3):
        ab, bc, ca = vadd(a, b), vadd(b, c), vadd(c, a)
        s = vadd(ab, c)
        if zero in (ab, bc, ca, s):
            continue
        en = 7 * (qa + qb + qc) + qform(G, s)
        if en / 2 > ecut:
            continue
        key = tuple(sorted((a, b, c)))
        nkey = tuple(sorted((vneg(a), vneg(b), vneg(c))))
        if nkey in seen or key in seen:
            continue
        seen.add(key)
        out.append((en, a, b, c))
    out.sort()
    return out[:K]


def all_offsets(E, T, U, V, W):
    """For e = 0..6 the dict {(k1, k2): Phi(U + k1 T, V + k2 T, W + (e - k1 - k2) T)}, exact. Shares the slopes."""
    mult = [E.mul(k, T) for k in range(N)]
    Us = [E.add(U, m) for m in mult]
    Vs = [E.add(V, m) for m in mult]
    Ws = [E.add(W, m) for m in mult]
    UV = E.add(U, V)
    UVs = [E.add(UV, m) for m in mult]
    lam1 = [[E.slope(Us[k1], Vs[k2]) for k2 in range(N)] for k1 in range(N)]
    lam2 = [[E.slope(UVs[m], Ws[k3]) for k3 in range(N)] for m in range(N)]
    res = []
    for e in range(N):
        res.append([-(lam1[k1][k2] + lam2[(k1 + k2) % N][(e - k1 - k2) % N] + E.a1)
                    for k1 in range(N) for k2 in range(N)])
    return res


def scaled_max(vals):
    L = 1
    for x in vals:
        L = L * x.denominator // gcd(L, x.denominator)
    g = 0
    nums = []
    for x in vals:
        m = x.numerator * (L // x.denominator)
        nums.append(m)
        g = gcd(g, m)
    return max(abs(m) for m in nums) // g


def point_of(E, basis, n, cache):
    if n not in cache:
        P = None
        for c, Gp in zip(n, basis):
            if c:
                P = E.add(P, E.mul(c, Gp))
        cache[n] = P
    return cache[n]


def main():
    survey, out, K, nvec, ecut = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
    start = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    stop = int(sys.argv[7]) if len(sys.argv) > 7 else 10 ** 9
    tmax = float(sys.argv[8]) if len(sys.argv) > 8 else 1e9
    recs = [json.loads(l) for l in open(survey)]
    recs = [r for r in recs if r.get("rank_lo", 0) >= 1]
    t0 = time.time()
    ncurves = ntri = nsq = nsame = 0
    best = None
    last = start
    with open(out, "a") as f:
        for idx, r in enumerate(recs):
            if idx < start or idx >= stop:
                continue
            if time.time() - t0 > tmax:
                break
            last = idx + 1
            d = Fr(r["d"])
            rb = reduced_basis(d)
            if rb is None or not rb[0]:
                f.write(json.dumps({"d": str(d), "skip": "no basis"}) + "\n")
                continue
            basis, G, rlo, rhi = rb
            E = tate7(d)
            assert all(E.on(P) for P in basis)
            cache = {}
            ncurves += 1
            found = []
            for en, a, b, c in triples(G, nvec, K, ecut):
                U, V, W = (point_of(E, basis, n, cache) for n in (a, b, c))
                try:
                    allv = all_offsets(E, T0, U, V, W)
                except ZeroDivisionError:
                    continue
                ntri += 1
                for e, vals in enumerate(allv):
                    nsq += 1
                    pos = sum(1 for x in vals if x > 0)
                    if pos not in (0, N * N) or 0 in vals:
                        continue
                    if len(set(vals)) != N * N:
                        continue
                    nsame += 1
                    mx = scaled_max(vals)
                    found.append({"logmax": math.log(mx), "max": str(mx), "a": a, "b": b, "c": c, "e": e,
                                  "sign": 1 if pos else -1, "energy_half": en / 2})
                    if best is None or mx < best[0]:
                        best = (mx, str(d), a, b, c, e)
            found.sort(key=lambda x: x["logmax"])
            f.write(json.dumps({"d": str(d), "rank": [rlo, rhi], "gram": G,
                                "basis": [[str(P[0]), str(P[1])] for P in basis], "found": found[:12],
                                "nfound": len(found)}) + "\n")
            f.flush()
    print("curves %d triples %d squares %d same-sign distinct %d time %.1fs next_index %d of %d"
          % (ncurves, ntri, nsq, nsame, time.time() - t0, last, len(recs)))
    if best:
        print("best max entry %d (%d digits) d=%s a=%s b=%s c=%s e=%d" % (best[0], len(str(best[0])), *best[1:]))


if __name__ == "__main__":
    main()
