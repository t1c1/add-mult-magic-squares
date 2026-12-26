#!/usr/bin/env python
"""For every H(5,10) class: all pairs of 'matching transversals' (s1, s2) with s1^-1 s2 an involution with exactly
one fixed point; bring to standard position (main + anti diagonal); classify up to
G_d = S10 x (32 row/column symmetries of an order-5 square that keep the diagonal pair, incl. transpose).
Cross-check 1: orbit-stabiliser per parent design.  Cross-check 2: direct backtracking count of labelled arrays.

usage: enum_diag.py HOWELL_JSON OUTDIR [SYMBOL_MULT]
SYMBOL_MULT (optional) is unused here (10-symbol case only).
"""
from __future__ import annotations
import sys, os, json, itertools, math, time
import numpy as np

N = 5
V = 10
SRC = sys.argv[1]
OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)

PAIRS = [(a, b) for a in range(V) for b in range(a + 1, V)]
PIDX = {p: i for i, p in enumerate(PAIRS)}
CODE = np.zeros((V, V), dtype=np.int16)
for (a, b), i in PIDX.items():
    CODE[a, b] = i
    CODE[b, a] = i
ORI = np.array(list(itertools.product((0, 1), repeat=N)), dtype=np.int8)

# the 32 geometric symmetries: (rho, gamma, transpose): new[i][j] = old[rho[i]][gamma[j]] (after optional transpose)
REV = [4, 3, 2, 1, 0]
CENT = [p for p in itertools.permutations(range(N)) if all(p[REV[i]] == REV[p[i]] for i in range(N))]
assert len(CENT) == 8
GEO = []
for s in CENT:
    for swap in (0, 1):
        gamma = tuple(s[REV[j]] for j in range(N)) if swap else s
        for t in (0, 1):
            GEO.append((s, gamma, t))
assert len(GEO) == 32


def geo_apply(D, g):
    rho, gamma, t = g
    Dt = D if t == 0 else D.transpose(1, 0, 2)
    return Dt[np.array(rho)][:, np.array(gamma)]


def canon_diag(D):
    """D: 5x5x2 int array in standard position. returns (canonical tuple of 20 codes for rows 1..4, aut)."""
    D = np.asarray(D, dtype=np.int8)
    flats = []
    oi = np.arange(len(ORI))[:, None]
    j = np.arange(N)[None, :]
    for g in GEO:
        E = geo_apply(D, g)
        M = np.zeros((len(ORI), V), dtype=np.int8)
        M[oi, E[0, :, 0][None, :]] = 2 * j + ORI
        M[oi, E[0, :, 1][None, :]] = 2 * j + 1 - ORI
        Z = M[:, E[1:]]  # 32 x 4 x 5 x 2
        codes = CODE[Z[..., 0], Z[..., 1]].astype(np.int8)
        flats.append(codes.reshape(len(ORI), 4 * N))
    A = np.concatenate(flats, axis=0)
    U, counts = np.unique(A, axis=0, return_counts=True)
    assert len(set(counts.tolist())) == 1
    return tuple(int(v) for v in U[0]), A.shape[0] // len(U), len(U)


def decode(c):
    rows = [[(2 * k, 2 * k + 1) for k in range(N)]]
    for r in range(4):
        rows.append([PAIRS[c[r * N + k]] for k in range(N)])
    return rows


def check_design(rows, diag=True):
    lines = [[rows[r][c] for c in range(N)] for r in range(N)] + [[rows[r][c] for r in range(N)] for c in range(N)]
    if diag:
        lines += [[rows[i][i] for i in range(N)], [rows[i][N - 1 - i] for i in range(N)]]
    for L in lines:
        if sorted(x for p in L for x in p) != list(range(V)):
            return False
    return len({tuple(sorted(p)) for r in rows for p in r}) == N * N


def transversals(D):
    res = []
    for s in itertools.permutations(range(N)):
        syms = set()
        for i in range(N):
            syms.update(D[i][s[i]])
        if len(syms) == V:
            res.append(s)
    return res


def direct_count():
    """labelled arrays with all 12 lines perfect matchings, 25 distinct pairs, row 0 = standard."""
    grid = [[None] * N for _ in range(N)]
    rowmask = [0] * N
    colmask = [0] * N
    dmask = [0, 0]
    used = set()
    for c in range(N):
        grid[0][c] = (2 * c, 2 * c + 1)
        m = (1 << (2 * c)) | (1 << (2 * c + 1))
        colmask[c] |= m
        used.add(PIDX[(2 * c, 2 * c + 1)])
        if c == 0:
            dmask[0] |= m
        if c == N - 1:
            dmask[1] |= m
    rowmask[0] = (1 << V) - 1
    count = 0

    def rec(pos):
        nonlocal count
        if pos == N * N:
            count += 1
            return
        r, c = divmod(pos, N)
        forb = rowmask[r] | colmask[c]
        if r == c:
            forb |= dmask[0]
        if r + c == N - 1:
            forb |= dmask[1]
        avail = [s for s in range(V) if not (forb >> s) & 1]
        for i in range(len(avail)):
            a = avail[i]
            for jx in range(i + 1, len(avail)):
                b = avail[jx]
                pi = PIDX[(a, b)]
                if pi in used:
                    continue
                m = (1 << a) | (1 << b)
                rowmask[r] |= m
                colmask[c] |= m
                if r == c:
                    dmask[0] |= m
                if r + c == N - 1:
                    dmask[1] |= m
                used.add(pi)
                rec(pos + 1)
                used.discard(pi)
                rowmask[r] &= ~m
                colmask[c] &= ~m
                if r == c:
                    dmask[0] &= ~m
                if r + c == N - 1:
                    dmask[1] &= ~m

    rec(N)
    return count


def main():
    t0 = time.time()
    H = json.load(open(SRC))["designs"]
    classes = {}
    summary = []
    for h in H:
        D = [[tuple(p) for p in row] for row in h["cells"]]
        T = transversals(D)
        pairs = []
        for i in range(len(T)):
            for k in range(i + 1, len(T)):
                s1, s2 = T[i], T[k]
                inv1 = [0] * N
                for a in range(N):
                    inv1[s1[a]] = a
                tau = [inv1[s2[a]] for a in range(N)]
                fixed = [a for a in range(N) if tau[a] == a]
                if len(fixed) == 1 and all(tau[tau[a]] == a for a in range(N)):
                    pairs.append((s1, s2, tau, fixed[0]))
        orbit_sum = 0
        local = {}
        for s1, s2, tau, f in pairs:
            rest = [a for a in range(N) if a != f]
            a0 = rest[0]
            b0 = tau[a0]
            a1 = [a for a in rest if a not in (a0, b0)][0]
            b1 = tau[a1]
            rho = [a0, a1, f, b1, b0]
            gamma = [s1[rho[i]] for i in range(N)]
            E = np.array([[D[rho[i]][gamma[jx]] for jx in range(N)] for i in range(N)], dtype=np.int8)
            assert check_design(E.tolist())
            c, aut, osz = canon_diag(E)
            if c not in local:
                local[c] = [0, aut]
            local[c][0] += 1
        # orbit-stabiliser: each orbit of Aut(H) on diagonal pairs has size aut(H)/aut(H,pair)
        for c, (cnt, aut) in local.items():
            assert cnt == h["aut"] // aut, (h["id"], cnt, h["aut"], aut)
            assert c not in classes, "same diagonal design from two different parents?"
            classes[c] = {"parent": h["id"], "aut": aut, "bipartite": h["bipartite"], "pairs_in_orbit": cnt}
        summary.append((h["id"], h["bipartite"], h["aut"], len(T), len(pairs), len(local)))
        print(f"{h['id']}: bipartite={h['bipartite']} aut={h['aut']} matching-transversals={len(T)} admissible diagonal pairs={len(pairs)} classes={len(local)} t={time.time()-t0:.0f}s", flush=True)
    print(f"total diagonal design classes: {len(classes)}")
    Gd = math.factorial(10) * 32
    lhs = sum(Gd // v["aut"] for v in classes.values())
    out = []
    for i, (c, v) in enumerate(sorted(classes.items(), key=lambda kv: (kv[1]["parent"], kv[0]))):
        rows = decode(c)
        assert check_design(rows)
        out.append({"id": f"D{i}", "cells": rows, **v})
    print("mass (sum |G_d|/|Aut|) =", lhs, "-> predicts labelled count with row 0 fixed =", lhs / (945 * 120))
    t1 = time.time()
    dc = direct_count()
    print(f"direct backtracking count with row 0 fixed = {dc} ({time.time()-t1:.0f}s); match = {dc * 945 * 120 == lhs}")
    json.dump({"n": 5, "symbols": 10, "geometric_group": 32, "direct_count_row0_fixed": dc, "mass_formula_ok": dc * 945 * 120 == lhs,
               "per_parent": [dict(zip(["id", "bipartite", "aut", "matching_transversals", "admissible_pairs", "classes"], s)) for s in summary],
               "designs": out}, open(f"{OUT}/diag_5_10.json", "w"), indent=1)
    print("wrote", f"{OUT}/diag_5_10.json")


if __name__ == "__main__":
    main()
