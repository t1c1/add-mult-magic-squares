"""Split the complete list of first-row-fixed order-6 designs (from dlx_designs) into isomorphism classes under
(192 line-preserving position symmetries) x (all symbol relabelings), by orbit enumeration.
Usage: classify6.py <dlx-all.txt> <outdir>"""
from __future__ import annotations
import sys, os, json, itertools
sys.path.insert(0, os.path.dirname(__file__))
import ppd
src, outdir = sys.argv[1], sys.argv[2]
os.makedirs(outdir, exist_ok=True)
n, nsym = 6, 12
allD = []
for line in open(src):
    cs = [tuple(map(int, t.split(","))) for t in line.split()]
    allD.append(tuple(cs))
S = set(allD)
assert len(S) == len(allD)
print("designs with first row fixed:", len(S))
G = ppd.position_group(n)
pos = [(r, c) for r in range(n) for c in range(n)]
pidx = {p: i for i, p in enumerate(pos)}
Gidx = [[pidx[g[p]] for p in pos] for g in G]   # new position index of old position i

def orbit(D):
    out = set()
    for gi in Gidx:
        E = [None] * 36
        for i in range(36): E[gi[i]] = D[i]
        # relabel so that first row becomes {0,1},{2,3},...: 2^6 orientations
        for bits in range(64):
            rel = {}
            for c in range(6):
                a, b = E[c]
                if (bits >> c) & 1: a, b = b, a
                rel[a] = 2 * c; rel[b] = 2 * c + 1
            out.add(tuple(tuple(sorted((rel[a], rel[b]))) for a, b in E))
    return out

classes = []
left = set(S)
while left:
    D = min(left)
    O = orbit(D)
    assert O <= S, "orbit leaves the enumerated set: enumeration incomplete or bug"
    left -= O
    cells = [list(D[r * 6:(r + 1) * 6]) for r in range(6)]
    auts = ppd.automorphisms(cells, nsym, G)
    classes.append((cells, len(O), len(auts)))
print("isomorphism classes:", len(classes))
for k, (cells, osz, aut) in enumerate(classes):
    ok, msg = ppd.check(cells, nsym); assert ok
    assert osz * aut == 192 * 64, (osz, aut)
    name = "D6-%s" % "ABCDEFGH"[k]
    ppd.save("%s/%s.json" % (outdir, name), cells, name=name,
             meta={"aut": aut, "orbit_size_first_row_fixed": osz, "bipartite": ppd.is_bipartite(cells, nsym), "source": "complete DLX enumeration, class representative (lexicographically least in class)"})
    print(name, "orbit", osz, "aut", aut, "bipartite", ppd.is_bipartite(cells, nsym))
    for row in cells: print("   ", " ".join("%X%X" % c for c in row))
print("sum of orbits:", sum(c[1] for c in classes))
