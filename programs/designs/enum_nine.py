#!/usr/bin/env python
"""9-symbol variant of order 5: symbols 0..8, symbol 0 occurs twice on every line, the others once.
Cells are distinct multisets {a, b}; the only possible loop is {0, 0} and it occurs exactly once.

Step A: all rows+columns arrays in normal form: loop at (0,0), row 0 = 00 12 34 56 78, rows 1..4 sorted by col-0 pair.
Step B: classes under S8 (symbols 1..8) x S5 x S5 x transpose, by closure over the 768 normal-form images.
Step C: admissible diagonal pairs per class, standard position, classes under S8 x (32 square symmetries).
Step D: independent direct count of labelled 12-line arrays (mass formula).

usage: enum_nine.py OUTDIR
"""
from __future__ import annotations
import sys, os, json, itertools, math, time
import numpy as np

N = 5
V = 9
OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
PAIRS = [(0, 0)] + [(a, b) for a in range(V) for b in range(a + 1, V)]
PIDX = {p: i for i, p in enumerate(PAIRS)}
CODE = np.zeros((V, V), dtype=np.int16)
for (a, b), i in PIDX.items():
    CODE[a, b] = i
    CODE[b, a] = i
FULL = [2] + [1] * 8


def cell_options(rc, cc, extra=()):
    """rc, cc: lists of remaining capacity per symbol for the row and column (and diagonals in extra)."""
    caps = [min([rc[s], cc[s]] + [e[s] for e in extra]) for s in range(V)]
    opts = []
    if caps[0] >= 2:
        opts.append((0, 0))
    for a in range(V):
        if caps[a] < 1:
            continue
        for b in range(a + 1, V):
            if caps[b] >= 1:
                opts.append((a, b))
    return opts


def generate_rc():
    grid = [[None] * N for _ in range(N)]
    row0 = [(0, 0), (1, 2), (3, 4), (5, 6), (7, 8)]
    rcap = [FULL[:] for _ in range(N)]
    ccap = [FULL[:] for _ in range(N)]
    used = set()
    for c in range(N):
        grid[0][c] = row0[c]
        for s in row0[c]:
            rcap[0][s] -= 1
            ccap[c][s] -= 1
        used.add(row0[c])
    sols = []

    def rec(pos):
        if pos == N * N:
            sols.append([row[:] for row in grid])
            return
        r, c = divmod(pos, N)
        for p in cell_options(rcap[r], ccap[c]):
            if p in used:
                continue
            if c == 0 and r >= 2 and PIDX[p] < PIDX[grid[r - 1][0]]:
                continue
            # row feasibility: remaining cells in the row must absorb remaining capacity exactly (2 per cell)
            grid[r][c] = p
            for s in p:
                rcap[r][s] -= 1
                ccap[c][s] -= 1
            used.add(p)
            if sum(rcap[r]) == 2 * (N - 1 - c):
                rec(pos + 1)
            used.discard(p)
            for s in p:
                rcap[r][s] += 1
                ccap[c][s] += 1
        grid[r][c] = None

    rec(N)
    return sols


PERM4 = list(itertools.permutations(range(1, N)))
ORI4 = list(itertools.product((0, 1), repeat=4))


def normal_images(D):
    """all normal-form images (loop at (0,0), row 0 standard, rows sorted) of D as byte keys; D: 5x5 list of pairs."""
    A = np.array(D, dtype=np.int8)
    imgs = []
    for t in (0, 1):
        At = A if t == 0 else A.transpose(1, 0, 2)
        # locate the loop
        (lr, lc) = [(r, c) for r in range(N) for c in range(N) if At[r, c, 0] == 0 and At[r, c, 1] == 0][0]
        rows = [lr] + [r for r in range(N) if r != lr]
        cols0 = [lc] + [c for c in range(N) if c != lc]
        B = At[rows][:, cols0]
        for cp in PERM4:
            C = B[:, [0] + list(cp)]
            for o in ORI4:
                M = np.zeros(V, dtype=np.int8)
                for j in range(1, N):
                    a, b = int(C[0, j, 0]), int(C[0, j, 1])
                    if o[j - 1]:
                        a, b = b, a
                    M[a] = 2 * j - 1
                    M[b] = 2 * j
                Z = M[C[1:]]
                codes = CODE[Z[..., 0], Z[..., 1]]
                order = np.argsort(codes[:, 0])
                codes = codes[order]
                imgs.append(codes.astype(np.uint8).tobytes())
    return imgs


def key_of(S):
    return bytes(PIDX[tuple(sorted(S[r][c]))] for r in range(1, N) for c in range(N))


def decode(key):
    rows = [[(0, 0), (1, 2), (3, 4), (5, 6), (7, 8)]]
    for r in range(4):
        rows.append([PAIRS[key[r * N + c]] for c in range(N)])
    return rows


def line_ok(cells):
    cnt = [0] * V
    for p in cells:
        for s in p:
            cnt[s] += 1
    return cnt == FULL


def check_design(rows, diag):
    L = [[rows[r][c] for c in range(N)] for r in range(N)] + [[rows[r][c] for r in range(N)] for c in range(N)]
    if diag:
        L += [[rows[i][i] for i in range(N)], [rows[i][N - 1 - i] for i in range(N)]]
    return all(line_ok(x) for x in L) and len({tuple(sorted(p)) for r in rows for p in r}) == N * N


# ---- diagonal canonical form: generic first-appearance relabelling with branching --------------------------
REV = [4, 3, 2, 1, 0]
CENT = [p for p in itertools.permutations(range(N)) if all(p[REV[i]] == REV[p[i]] for i in range(N))]
GEO = []
for s in CENT:
    for swap in (0, 1):
        gamma = tuple(s[REV[j]] for j in range(N)) if swap else s
        for t in (0, 1):
            GEO.append((s, gamma, t))


def relabel_all(seq):
    """seq: list of 25 pairs (row-major). symbol 0 is fixed. yields every first-appearance relabelling code tuple."""
    out = []

    def rec(i, mp, nxt, acc):
        if i == len(seq):
            out.append(tuple(acc))
            return
        a, b = seq[i]
        new = [s for s in {a, b} if s != 0 and s not in mp]
        if len(new) == 2:
            for (u, v) in ((a, b), (b, a)):
                mp2 = dict(mp)
                mp2[u] = nxt
                mp2[v] = nxt + 1
                rec(i + 1, mp2, nxt + 2, acc + [PIDX[(nxt, nxt + 1)]])
        else:
            mp2 = mp
            n2 = nxt
            if len(new) == 1:
                mp2 = dict(mp)
                mp2[new[0]] = nxt
                n2 = nxt + 1
            x, y = (0 if a == 0 else mp2[a]), (0 if b == 0 else mp2[b])
            rec(i + 1, mp2, n2, acc + [PIDX[(min(x, y), max(x, y))]])

    rec(0, {}, 1, [])
    return out


def canon_diag(D):
    allc = []
    for (rho, gamma, t) in GEO:
        E = D if t == 0 else [[D[c][r] for c in range(N)] for r in range(N)]
        seq = [tuple(E[rho[i]][gamma[j]]) for i in range(N) for j in range(N)]
        allc.extend(relabel_all(seq))
    best = min(allc)
    return best, allc.count(best)


def transversals(D):
    return [s for s in itertools.permutations(range(N)) if line_ok([D[i][s[i]] for i in range(N)])]


def direct_count_diag():
    """labelled arrays (all 12 lines), summed over the 25 loop positions, with the loop's row holding
    12 34 56 78 in its other four cells in column order.  total labelled = 2520 x this."""
    total = 0
    per_pos = {}
    for lr in range(N):
        for lc in range(N):
            grid = [[None] * N for _ in range(N)]
            rcap = [FULL[:] for _ in range(N)]
            ccap = [FULL[:] for _ in range(N)]
            dcap = [FULL[:], FULL[:]]
            used = set()

            def place(r, c, p, sign):
                for s in p:
                    rcap[r][s] -= sign
                    ccap[c][s] -= sign
                    if r == c:
                        dcap[0][s] -= sign
                    if r + c == N - 1:
                        dcap[1][s] -= sign

            pre = {}
            others = [c for c in range(N) if c != lc]
            pre[(lr, lc)] = (0, 0)
            for k, c in enumerate(others):
                pre[(lr, c)] = (2 * k + 1, 2 * k + 2)
            okpre = True
            for (r, c), p in pre.items():
                place(r, c, p, 1)
                used.add(p)
                grid[r][c] = p
            if any(v < 0 for cap in rcap + ccap + dcap for v in cap):
                per_pos[(lr, lc)] = 0
                continue
            cnt = 0

            def rec(pos):
                nonlocal cnt
                if pos == N * N:
                    cnt += 1
                    return
                r, c = divmod(pos, N)
                if (r, c) in pre:
                    rec(pos + 1)
                    return
                extra = []
                if r == c:
                    extra.append(dcap[0])
                if r + c == N - 1:
                    extra.append(dcap[1])
                for p in cell_options(rcap[r], ccap[c], extra):
                    if p in used or p == (0, 0):
                        continue
                    place(r, c, p, 1)
                    used.add(p)
                    # the row must still be completable: remaining capacity = 2 x remaining free cells
                    free = sum(1 for cc in range(c + 1, N) if (r, cc) not in pre)
                    if sum(rcap[r]) == 2 * free:
                        rec(pos + 1)
                    used.discard(p)
                    place(r, c, p, -1)

            rec(0)
            per_pos[(lr, lc)] = cnt
            total += cnt
    return total, per_pos


def main():
    t0 = time.time()
    sols = generate_rc()
    assert all(check_design(S, False) for S in sols)
    print(f"A: {len(sols)} rows+columns arrays in normal form ({time.time()-t0:.0f}s)", flush=True)
    gen = {key_of(S): S for S in sols}
    assert len(gen) == len(sols)
    seen = {}
    classes = []
    for key, S in gen.items():
        if key in seen:
            continue
        imgs = normal_images(S)
        U = sorted(set(imgs))
        assert len(imgs) % len(U) == 0
        for k in U:
            assert k in gen, "normal-form image not generated"
            assert k not in seen
            seen[k] = len(classes)
        classes.append((U[0], len(imgs) // len(U), len(U)))
    assert len(seen) == len(gen)
    print(f"B: rows+columns classes: {len(classes)}; normal-form orbit sizes sum to {sum(c[2] for c in classes)} ({time.time()-t0:.0f}s)", flush=True)
    rc_out = []
    dclasses = {}
    for i, (key, aut, osz) in enumerate(sorted(classes)):
        D = decode(key)
        assert check_design(D, False)
        T = transversals(D)
        pairs = []
        for a in range(len(T)):
            for b in range(a + 1, len(T)):
                s1, s2 = T[a], T[b]
                inv1 = [0] * N
                for q in range(N):
                    inv1[s1[q]] = q
                tau = [inv1[s2[q]] for q in range(N)]
                fx = [q for q in range(N) if tau[q] == q]
                if len(fx) == 1 and all(tau[tau[q]] == q for q in range(N)):
                    pairs.append((s1, s2, tau, fx[0]))
        local = {}
        for s1, s2, tau, f in pairs:
            rest = [a for a in range(N) if a != f]
            a0 = rest[0]
            b0 = tau[a0]
            a1 = [a for a in rest if a not in (a0, b0)][0]
            b1 = tau[a1]
            rho = [a0, a1, f, b1, b0]
            gamma = [s1[rho[q]] for q in range(N)]
            E = [[D[rho[q]][gamma[j]] for j in range(N)] for q in range(N)]
            assert check_design(E, True)
            c, daut = canon_diag(E)
            if c not in local:
                local[c] = [0, daut]
            local[c][0] += 1
        for c, (cnt, daut) in local.items():
            assert cnt == aut // daut, (i, cnt, aut, daut)
            assert c not in dclasses
            dclasses[c] = {"parent": f"N{i}", "aut": daut, "pairs_in_orbit": cnt}
        rc_out.append({"id": f"N{i}", "cells": D, "aut": aut, "normal_form_orbit": osz, "matching_transversals": len(T),
                       "admissible_pairs": len(pairs), "diag_classes": len(local)})
        print(f"  N{i}: aut={aut} orbit={osz} valid transversals={len(T)} admissible pairs={len(pairs)} diagonal classes={len(local)}", flush=True)
    print(f"C: diagonal design classes (9 symbols): {len(dclasses)} ({time.time()-t0:.0f}s)", flush=True)
    d_out = []
    for k, (c, v) in enumerate(sorted(dclasses.items(), key=lambda kv: (int(kv[1]['parent'][1:]), kv[0]))):
        rows = [[PAIRS[c[r * N + j]] for j in range(N)] for r in range(N)]
        assert check_design(rows, True)
        d_out.append({"id": f"ND{k}", "cells": rows, **v})
    mass = sum(math.factorial(8) * 32 // v["aut"] for v in dclasses.values())
    t1 = time.time()
    total, per_pos = direct_count_diag()
    ok = (2520 * total == mass)
    print(f"D: direct count (loop row standard, all 25 loop positions) = {total}; x 2520 = {2520*total}; mass formula = {mass}; match = {ok} ({time.time()-t1:.0f}s)")
    json.dump({"n": 5, "symbols": 9, "n_generated": len(sols), "designs": rc_out}, open(f"{OUT}/nine_rc.json", "w"), indent=1)
    json.dump({"n": 5, "symbols": 9, "mass_formula_ok": ok, "direct_count": total, "designs": d_out}, open(f"{OUT}/nine_diag.json", "w"), indent=1)
    print("wrote nine_rc.json, nine_diag.json")


if __name__ == "__main__":
    main()
