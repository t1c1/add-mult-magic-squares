"""Classify the 11-symbol variant designs (loop at (0,0), symbols 1..10 normalised) under the position symmetries
that fix (0,0), and test which arise from D6-C / D6-D by merging a pair of symbols without common neighbour.
Usage: classify_variant.py <loop00.txt> <outdir> <D6-C.json> <D6-D.json>"""
from __future__ import annotations
import sys, os, json
sys.path.insert(0, os.path.dirname(__file__))
import ppd
src, outdir = sys.argv[1], sys.argv[2]
os.makedirs(outdir, exist_ok=True)
n = 6
allD = [tuple(tuple(map(int, t.split(","))) for t in line.split()) for line in open(src)]
S = set(allD)
G = ppd.position_group(n)
pos = [(r, c) for r in range(n) for c in range(n)]
pidx = {p: i for i, p in enumerate(pos)}

def normalise(E):
    """E: list of 36 pairs with symbol 0 special. Relabel 1..10 by row-major order of the {0, v} cells."""
    rel = {0: 0}; k = 0
    for (a, b) in E:
        if (a == 0) != (b == 0):
            v = a if b == 0 else b
            k += 1; rel[v] = k
    assert k == 10
    return tuple(tuple(sorted((rel[a], rel[b]))) for a, b in E)

def images(D):
    out = []
    for g in G:
        E = [None] * 36
        for i, p in enumerate(pos): E[pidx[g[p]]] = D[i]
        out.append(E)
    return out

classes = []
left = set(S)
while left:
    D = min(left)
    O = set()
    for E in images(D):
        if E[0] == (0, 0): O.add(normalise(E))
    assert O <= S, "orbit leaves the enumerated set"
    left -= O
    classes.append((D, len(O)))
print("11-symbol designs with loop at (0,0):", len(S), " classes:", len(classes))
reps = []
for k, (D, osz) in enumerate(classes):
    cells = [list(D[r * 6:(r + 1) * 6]) for r in range(6)]
    ok, msg = ppd.check(cells, 11, True, variant11=True); assert ok, msg
    name = "V11-%d" % (k + 1)
    ppd.save("%s/%s.json" % (outdir, name), cells, name=name, nsym=11, meta={"orbit_loop00": osz, "variant": "11 symbols, symbol 0 twice per line"})
    print(name, "orbit", osz)
    for row in cells: print("   ", " ".join("%X%X" % c for c in row))
    reps.append(D)
# which come from merging?
for path in sys.argv[3:]:
    d = ppd.load(path); cells = d["cells"]
    cn = set(ppd.common_neighbour_pairs(cells, 12))
    special = [(a, c) for a in range(12) for c in range(a + 1, 12) if (a, c) not in cn]
    for (a, c) in special:
        E = []
        rel = {}
        for row in cells:
            for (u, v) in row:
                u2 = 0 if u in (a, c) else rel.setdefault(u, len(rel) + 1)
                v2 = 0 if v in (a, c) else rel.setdefault(v, len(rel) + 1)
                E.append(tuple(sorted((u2, v2))))
        m = [[E[r * 6 + cc] for cc in range(6)] for r in range(6)]
        ok, msg = ppd.check(m, 11, True, variant11=True)
        hit = None
        if ok:
            for F in images(tuple(E)):
                if F[0] == (0, 0):
                    nf = normalise(F)
                    for k, (D, osz) in enumerate(classes):
                        if nf in S:
                            # find its class
                            pass
                    hit = nf in S
                    cls = None
                    for k, (D, osz) in enumerate(classes):
                        O = set()
                        for E2 in images(D):
                            if E2[0] == (0, 0): O.add(normalise(E2))
                        if nf in O: cls = k + 1
                    break
        print(d["name"], "merge", (a, c), "valid variant design:", ok, "| found in the enumerated list:", hit, "| class V11-%s" % cls if ok else "")
