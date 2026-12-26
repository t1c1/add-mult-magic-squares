#!/usr/bin/env python
"""Enumerate all H(5,10): 5x5 arrays of 25 distinct unordered pairs from 10 symbols,
every row and every column a perfect matching.  Normalisation used in generation:
row 0 = (01)(23)(45)(67)(89); rows 1..4 ordered by their column-0 pair.
Then canonical forms under G = S10 x S5(rows) x S5(cols) x Z2(transpose) and a mass-formula check.

usage: enum_howell.py OUTDIR
"""
from __future__ import annotations
import sys, os, json, itertools, math, time
import numpy as np

N = 5
V = 10
OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)

PAIRS = [(a, b) for a in range(V) for b in range(a + 1, V)]
PIDX = {p: i for i, p in enumerate(PAIRS)}
CODE = np.zeros((V, V), dtype=np.int16)
for (a, b), i in PIDX.items():
    CODE[a, b] = i
    CODE[b, a] = i


def generate():
    grid = [[None] * N for _ in range(N)]
    for c in range(N):
        grid[0][c] = (2 * c, 2 * c + 1)
    rowmask = [0] * N
    colmask = [0] * N
    used = set()
    for c in range(N):
        colmask[c] |= (1 << (2 * c)) | (1 << (2 * c + 1))
        used.add(PIDX[(2 * c, 2 * c + 1)])
    rowmask[0] = (1 << V) - 1
    sols = []

    def rec(pos):
        if pos == N * N:
            sols.append([row[:] for row in grid])
            return
        r, c = divmod(pos, N)
        avail = [s for s in range(V) if not ((rowmask[r] | colmask[c]) >> s) & 1]
        for i in range(len(avail)):
            a = avail[i]
            for j in range(i + 1, len(avail)):
                b = avail[j]
                pi = PIDX[(a, b)]
                if pi in used:
                    continue
                if c == 0 and r >= 2 and pi < PIDX[grid[r - 1][0]]:
                    continue
                m = (1 << a) | (1 << b)
                grid[r][c] = (a, b)
                rowmask[r] |= m
                colmask[c] |= m
                used.add(pi)
                rec(pos + 1)
                used.discard(pi)
                rowmask[r] &= ~m
                colmask[c] &= ~m
        grid[r][c] = None

    rec(N)
    return sols


# ---- canonical form -------------------------------------------------------
PERMS = np.array(list(itertools.permutations(range(N))), dtype=np.int8)  # 120 x 5
ORI = np.array(list(itertools.product((0, 1), repeat=N)), dtype=np.int8)  # 32 x 5
W = (45 ** np.arange(3, -1, -1)).astype(np.int64)  # weights for a row's last 4 cells


def orbit(D):
    """D: int array 5x5x2. returns (U, aut): U = all distinct normal-form images (rows 1-4, 20 codes), sorted;
    U[0] is the canonical form; aut = 38400 / len(U) = order of the automorphism group in G."""
    D = np.asarray(D, dtype=np.int8)
    allflat = []
    pi = np.arange(len(PERMS))[:, None, None]
    oi = np.arange(len(ORI))[None, :, None]
    j = np.arange(N)[None, None, :]
    for t in (0, 1):
        Dt = D if t == 0 else D.transpose(1, 0, 2)
        X = Dt[:, PERMS, :].transpose(1, 0, 2, 3)  # 120 x 5 x 5 x 2 ; X[p, r, j] = Dt[r, PERMS[p, j]]
        for r0 in range(N):
            others = [r for r in range(N) if r != r0]
            first = X[:, r0, :, :]  # 120 x 5 x 2
            M = np.zeros((len(PERMS), len(ORI), V), dtype=np.int8)
            M[pi, oi, first[:, None, :, 0]] = 2 * j + ORI[None, :, :]
            M[pi, oi, first[:, None, :, 1]] = 2 * j + 1 - ORI[None, :, :]
            Y = X[:, others, :, :]  # 120 x 4 x 5 x 2
            Z = M[pi[..., None, None], oi[..., None, None], Y[:, None, :, :, :]]  # 120 x 32 x 4 x 5 x 2
            codes = CODE[Z[..., 0], Z[..., 1]].astype(np.int8)  # 120 x 32 x 4 x 5
            order = np.argsort(codes[..., 0], axis=-1)
            codes = np.take_along_axis(codes, order[..., None], axis=-2)
            allflat.append(codes.reshape(len(PERMS) * len(ORI), 4 * N))
    A = np.concatenate(allflat, axis=0)
    U, counts = np.unique(A, axis=0, return_counts=True)
    assert len(set(counts.tolist())) == 1 and A.shape[0] % len(U) == 0
    return U, A.shape[0] // len(U)


def canon(D):
    U, aut = orbit(D)
    return tuple(int(v) for v in U[0]), aut


def decode(canon_tuple):
    rows = [[(2 * c, 2 * c + 1) for c in range(N)]]
    for r in range(4):
        rows.append([PAIRS[canon_tuple[r * N + c]] for c in range(N)])
    return rows


def is_bipartite(rows):
    adj = {v: set() for v in range(V)}
    for row in rows:
        for a, b in row:
            adj[a].add(b)
            adj[b].add(a)
    col = {0: 0}
    stack = [0]
    while stack:
        u = stack.pop()
        for w in adj[u]:
            if w not in col:
                col[w] = 1 - col[u]
                stack.append(w)
            elif col[w] == col[u]:
                return False
    return len(col) == V


def main():
    t0 = time.time()
    sols = generate()
    print(f"generated {len(sols)} arrays (row0 fixed, rows 1-4 sorted by col-0 pair) in {time.time()-t0:.1f}s", flush=True)
    gen = {}
    for S in sols:
        key = bytes(PIDX[S[r][c]] for r in range(1, N) for c in range(N))
        assert key not in gen
        gen[key] = S
    seen = {}
    classes = []
    for key, S in gen.items():
        if key in seen:
            continue
        U, aut = orbit(S)
        cid = len(classes)
        for u in U:
            k = u.astype(np.uint8).tobytes()
            assert k in gen, "normal-form image missing from the generated set: generator incomplete"
            assert k not in seen
            seen[k] = cid
        classes.append((tuple(int(v) for v in U[0]), aut, len(U)))
        print(f"  class {cid}: aut={aut} normal-form orbit={len(U)} t={time.time()-t0:.0f}s", flush=True)
    assert len(seen) == len(gen)
    G = math.factorial(10) * 120 * 120 * 2
    lhs = sum(G // aut for (_, aut, _) in classes)
    rhs = 945 * 120 * len(sols) * 24
    ok = lhs == rhs and all(G % aut == 0 for (_, aut, _) in classes)
    print(f"classes: {len(classes)}")
    print(f"mass formula: sum |G|/|Aut| = {lhs} ; 113400 * N_fixed = {rhs} ; equal = {ok}")
    out = []
    for i, (c, aut, osz) in enumerate(sorted(classes)):
        rows = decode(c)
        out.append({"id": f"H{i}", "cells": rows, "aut": aut, "bipartite": is_bipartite(rows), "normal_form_orbit": osz})
        print(f"H{i}: aut={aut} bipartite={out[-1]['bipartite']} orbit={osz}")
    with open(f"{OUT}/howell_5_10.json", "w") as f:
        json.dump({"n": 5, "symbols": 10, "group_order": G, "n_generated": len(sols), "mass_formula_ok": ok, "designs": out}, f, indent=1)
    print("wrote", f"{OUT}/howell_5_10.json")


if __name__ == "__main__":
    main()
