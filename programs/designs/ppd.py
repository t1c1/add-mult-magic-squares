"""Pair-product designs: I/O, validation, automorphisms, and a batched Levenberg-Marquardt solver (numpy only).

A design of order n on m symbols is an n x n array of unordered pairs (a, b). Every line (row, column and, if
diag=True, both main diagonals) must contain every symbol exactly once (m = 2n), or, in the 2n-1 symbol variant,
symbol 0 twice and every other symbol once (a loop cell (0, 0) is allowed there).

Entry of cell {a, b} is x_a * x_b. Line sum q_l(x) = sum of entries on line l. The system is "q_l equal on all lines".
It is invariant under x -> x + s (all symbols) and x -> c * x, so we solve on the slice sum(x) = 0, |x| = 1.
"""
from __future__ import annotations

import json
import itertools
import numpy as np


def lines_of(n, diag=True):
    L = [[(r, c) for c in range(n)] for r in range(n)]
    L += [[(r, c) for r in range(n)] for c in range(n)]
    if diag:
        L += [[(i, i) for i in range(n)], [(i, n - 1 - i) for i in range(n)]]
    return L


def load(path):
    with open(path) as f:
        d = json.load(f)
    d["cells"] = [[tuple(sorted(c)) for c in row] for row in d["cells"]]
    return d


def save(path, cells, name="", meta=None, diag=True, nsym=None):
    n = len(cells)
    if nsym is None:
        nsym = 1 + max(max(c) for row in cells for c in row)
    d = {"name": name, "n": n, "nsym": nsym, "diag": diag,
         "cells": [[list(map(int, sorted(c))) for c in row] for row in cells], "meta": meta or {}}
    with open(path, "w") as f:
        json.dump(d, f)
    return d


def check(cells, nsym=None, diag=True, variant11=False):
    """Return (ok, message). Exact combinatorial check of the design axioms."""
    n = len(cells)
    if nsym is None:
        nsym = 2 * n - (1 if variant11 else 0)
    flat = [tuple(sorted(cells[r][c])) for r in range(n) for c in range(n)]
    if len(set(flat)) != n * n:
        return False, "cells are not distinct pairs"
    for (a, b) in flat:
        if not (0 <= a < nsym and 0 <= b < nsym):
            return False, "symbol out of range"
        if a == b and not (variant11 and a == 0):
            return False, "loop cell"
    want = [1] * nsym
    if variant11:
        want[0] = 2
    for li, l in enumerate(lines_of(n, diag)):
        cnt = [0] * nsym
        for (r, c) in l:
            a, b = cells[r][c]
            cnt[a] += 1
            cnt[b] += 1
        if cnt != want:
            return False, "line %d is not a perfect matching: %s" % (li, cnt)
    return True, "ok"


def is_bipartite(cells, nsym):
    adj = {v: set() for v in range(nsym)}
    for row in cells:
        for a, b in row:
            adj[a].add(b)
            adj[b].add(a)
    col = {}
    for s in range(nsym):
        if s in col:
            continue
        col[s] = 0
        st = [s]
        while st:
            v = st.pop()
            for w in adj[v]:
                if w not in col:
                    col[w] = 1 - col[v]
                    st.append(w)
                elif col[w] == col[v]:
                    return False
    return True


# ---------------------------------------------------------------- position symmetries and automorphisms

def position_group(n, diag=True):
    """All permutations of positions (as dict (r,c)->(r,c)) that map the line set to itself.
    With diagonals: (r,c)->(rho r, rho' c) or its transpose, rho commuting with reversal, rho' in {rho, rev rho}.
    Order 192 for n = 6. Without diagonals: (S_n x S_n) . 2 (too big to list for n = 6; not used)."""
    assert diag
    rev = lambda i: n - 1 - i
    out = []
    for rho in itertools.permutations(range(n)):
        if any(rho[rev(i)] != rev(rho[i]) for i in range(n)):
            continue
        for flip in (0, 1):
            rho2 = tuple(rev(x) for x in rho) if flip else rho
            for tr in (0, 1):
                g = {}
                for r in range(n):
                    for c in range(n):
                        g[(r, c)] = (rho2[c], rho[r]) if tr else (rho[r], rho2[c])
                out.append(g)
    return out


def symbol_positions(cells, nsym):
    n = len(cells)
    P = [set() for _ in range(nsym)]
    for r in range(n):
        for c in range(n):
            for v in cells[r][c]:
                P[v].add((r, c))
    return [frozenset(p) for p in P]


def automorphisms(cells, nsym, group=None):
    """List of (g, sigma): position permutation g in the line-preserving group and the unique symbol permutation
    sigma with cell(g p) = sigma(cell(p)). Position sets of symbols are pairwise distinct, so sigma is unique."""
    n = len(cells)
    if group is None:
        group = position_group(n)
    P = symbol_positions(cells, nsym)
    index = {p: v for v, p in enumerate(P)}
    out = []
    for g in group:
        sigma = []
        ok = True
        for v in range(nsym):
            img = frozenset(g[p] for p in P[v])
            w = index.get(img)
            if w is None:
                ok = False
                break
            sigma.append(w)
        if ok:
            out.append((g, tuple(sigma)))
    return out


def cell_graph_invariant(cells, nsym):
    """Cheap isomorphism invariant (not complete): sorted per-symbol triangle counts and common-neighbour profile
    of the cell graph, plus line-pair statistics."""
    A = np.zeros((nsym, nsym), dtype=np.int64)
    for row in cells:
        for a, b in row:
            A[a, b] += 1
            A[b, a] += 1
    A2 = A @ A
    A3 = A2 @ A
    tri = tuple(sorted(int(A3[i, i]) for i in range(nsym)))
    cn = tuple(sorted(int(A2[i, j]) for i in range(nsym) for j in range(i + 1, nsym)))
    return hash((tri, cn)) & 0xFFFFFFFFFFFF


# ---------------------------------------------------------------- the quadratic system

def forms(cells, nsym, diag=True):
    """S[l] symmetric (nsym x nsym) with q_l(x) = x^T S[l] x."""
    n = len(cells)
    L = lines_of(n, diag)
    S = np.zeros((len(L), nsym, nsym))
    for li, l in enumerate(L):
        for (r, c) in l:
            a, b = cells[r][c]
            if a == b:
                S[li, a, a] += 1.0
            else:
                S[li, a, b] += 0.5
                S[li, b, a] += 0.5
    return S


def _resid_jac(S, X):
    # X: (B, m). residual r_l = q_l - mean(q); plus sum(x) and |x|^2 - 1
    SX = np.einsum("lij,bj->bli", S, X)            # (B, L, m)
    q = np.einsum("bli,bi->bl", SX, X)             # (B, L)
    r = q - q.mean(axis=1, keepdims=True)
    G = 2.0 * SX
    G = G - G.mean(axis=1, keepdims=True)
    B, m = X.shape
    F = np.concatenate([r, X.sum(axis=1, keepdims=True), (X * X).sum(axis=1, keepdims=True) - 1.0], axis=1)
    J = np.concatenate([G, np.ones((B, 1, m)), 2.0 * X[:, None, :]], axis=1)
    return F, J


def solve_batch(S, X0, iters=400, tol=1e-13, basis=None):
    """Batched Levenberg-Marquardt from the rows of X0. If basis (m x k) is given, x = basis @ u and the solve
    runs in u (used for symmetric ansatz subspaces). Returns X (B, m) and residual norms (B,)."""
    if basis is not None:
        Sb = np.einsum("ia,lij,jb->lab", basis, S, basis)
        # in the subspace the slice conditions become sum(basis u) = 0 and |basis u| = 1; handled by generic code
        # only when basis has orthonormal columns orthogonal to the all-ones vector. Callers guarantee that.
        U, res = _lm(Sb, X0, iters, tol, sum_constraint=False)
        return U @ basis.T, res
    return _lm(S, X0, iters, tol, sum_constraint=True)


def _lm(S, X0, iters, tol, sum_constraint=True):
    X = X0 / np.linalg.norm(X0, axis=1, keepdims=True)
    B, m = X.shape
    lam = np.full(B, 1e-2)
    eye = np.eye(m)[None, :, :]

    def RJ(X):
        F, J = _resid_jac(S, X)
        if not sum_constraint:
            F = np.delete(F, -2, axis=1)
            J = np.delete(J, -2, axis=1)
        return F, J

    F, J = RJ(X)
    f = (F * F).sum(axis=1)
    for it in range(iters):
        A = np.einsum("bki,bkj->bij", J, J)
        g = np.einsum("bki,bk->bi", J, F)
        try:
            d = np.linalg.solve(A + lam[:, None, None] * eye, -g[:, :, None])[:, :, 0]
        except np.linalg.LinAlgError:
            d = np.linalg.solve(A + (lam[:, None, None] + 1e-9) * eye, -g[:, :, None])[:, :, 0]
        Xn = X + d
        Fn, Jn = RJ(Xn)
        fn = (Fn * Fn).sum(axis=1)
        better = fn < f
        X = np.where(better[:, None], Xn, X)
        F = np.where(better[:, None], Fn, F)
        J = np.where(better[:, None, None], Jn, J)
        f = np.where(better, fn, f)
        lam = np.where(better, lam / 4.0, lam * 5.0)
        lam = np.clip(lam, 1e-14, 1e8)
        if it > 30 and (f < tol * tol).all():
            break
    return X, np.sqrt(f)


def polish(S, X, steps=6, sum_constraint=True):
    """Gauss-Newton with pseudo-inverse (minimum-norm step): keeps a solution on a positive-dimensional family."""
    for _ in range(steps):
        F, J = _resid_jac(S, X)
        if not sum_constraint:
            F = np.delete(F, -2, axis=1)
            J = np.delete(J, -2, axis=1)
        d = -np.einsum("bij,bj->bi", np.linalg.pinv(J, rcond=1e-9), F)
        X = X + d
    F, J = _resid_jac(S, X)
    if not sum_constraint:
        F = np.delete(F, -2, axis=1)
    return X, np.sqrt((F * F).sum(axis=1))


def local_dim(S, x, rtol=1e-7):
    """Dimension of the kernel of the full Jacobian (lines + two slice rows) at x: the local dimension of the
    solution set inside the slice when the scheme is reduced there; an upper bound otherwise."""
    F, J = _resid_jac(S, x[None, :])
    sv = np.linalg.svd(J[0], compute_uv=False)
    rank = int((sv > rtol * sv[0]).sum())
    return x.shape[0] - rank, sv


def cell_pairs(cells):
    return [tuple(cells[r][c]) for r in range(len(cells)) for c in range(len(cells))]


def entry_gap(pairs, x):
    """Smallest distance between the value pairs {x_a, x_b} of two different cells (as sorted pairs, max norm).
    Zero gap means two entries (t + x_a)(t + x_b) coincide as polynomials in the shift t, hence for every t."""
    V = np.array([sorted((x[a], x[b])) for a, b in pairs])
    D = np.abs(V[:, None, :] - V[None, :, :]).max(axis=2)
    D[np.arange(len(V)), np.arange(len(V))] = np.inf
    return float(D.min())


def trivial_type(pairs, x, tol=1e-7):
    """True if, after a shift, x is supported on symbols no two of which share a cell."""
    xs = np.sort(x)
    # most common value
    best = None
    for c in xs:
        cnt = int((np.abs(x - c) < tol).sum())
        if best is None or cnt > best[0]:
            best = (cnt, c)
    sup = set(np.nonzero(np.abs(x - best[1]) >= tol)[0].tolist())
    for a, b in pairs:
        if a in sup and b in sup:
            return False
    return True


def analyse(cells, nsym, diag=True, starts=2000, seed=0, iters=400, basis=None, gap_tol=1e-6, res_tol=1e-9):
    """Multi-start solve and classification. Returns a dict (JSON-able) and the list of non-trivial solutions."""
    rng = np.random.default_rng(seed)
    S = forms(cells, nsym, diag)
    pairs = cell_pairs(cells)
    if basis is None:
        X0 = rng.standard_normal((starts, nsym))
        X0 -= X0.mean(axis=1, keepdims=True)
        X, res = solve_batch(S, X0, iters=iters)
    else:
        U0 = rng.standard_normal((starts, basis.shape[1]))
        X, res = solve_batch(S, U0, iters=iters, basis=basis)
    conv = res < res_tol
    Xc = X[conv]
    out = {"starts": int(starts), "converged": int(conv.sum()), "min_res_nonconverged": float(res[~conv].min()) if (~conv).any() else None}
    if len(Xc):
        Xc, res2 = polish(S, Xc)
        ok = res2 < 1e-11
        Xc = Xc[ok]
    gaps, dims, triv = [], [], []
    for x in Xc:
        gaps.append(entry_gap(pairs, x))
        dims.append(local_dim(S, x)[0])
        triv.append(trivial_type(pairs, x))
    gaps = np.array(gaps)
    dims = np.array(dims, dtype=int)
    triv = np.array(triv, dtype=bool)
    nontriv = gaps > gap_tol if len(gaps) else np.zeros(0, dtype=bool)
    out["polished"] = int(len(Xc))
    out["n_independent_support"] = int(triv.sum())
    out["n_other_degenerate"] = int(((~triv) & (~nontriv)).sum()) if len(gaps) else 0
    out["n_nontrivial"] = int(nontriv.sum()) if len(gaps) else 0
    out["max_gap"] = float(gaps.max()) if len(gaps) else None
    out["dim_hist_all"] = {int(k): int(v) for k, v in zip(*np.unique(dims, return_counts=True))} if len(dims) else {}
    sols = []
    if nontriv.any():
        Xn = Xc[nontriv]
        dn = dims[nontriv]
        gn = gaps[nontriv]
        out["dim_hist_nontrivial"] = {int(k): int(v) for k, v in zip(*np.unique(dn, return_counts=True))}
        out["min_gap_nontrivial"] = float(gn.min())
        # distinct isolated solutions up to sign
        reps = []
        for x, d, g in zip(Xn, dn, gn):
            if d == 0:
                if any(min(np.abs(x - y).max(), np.abs(x + y).max()) < 1e-7 for y, _, _ in reps):
                    continue
            reps.append((x, int(d), float(g)))
        out["distinct_isolated_nontrivial"] = int(sum(1 for _, d, _ in reps if d == 0))
        sols = reps
    return out, sols


# ---------------------------------------------------------------- barrier solver (keeps the values apart)

def solve_barrier(S, X0, pairs_idx, eps0=1e-2, eps_min=1e-14, shrink=0.5, inner=12, final_iters=200):
    """LM on [line residuals, slice rows, sqrt(eps) / (x_a - x_c) for (a, c) in pairs_idx], eps shrinking to 0, then
    plain LM. The barrier keeps starts off the loci x_a = x_c, where the degenerate families live, so low-dimensional
    non-degenerate components are not swamped. Returns X, residual norms of the plain system."""
    X = X0 - X0.mean(axis=1, keepdims=True)
    X = X / np.linalg.norm(X, axis=1, keepdims=True)
    B, m = X.shape
    ia = np.array([p[0] for p in pairs_idx])
    ic = np.array([p[1] for p in pairs_idx])
    K = len(pairs_idx)
    E = np.zeros((K, m))
    E[np.arange(K), ia] = 1.0
    E[np.arange(K), ic] = -1.0
    eye = np.eye(m)[None, :, :]
    lam = np.full(B, 1e-2)

    def RJ(X, eps):
        F, J = _resid_jac(S, X)
        d = X[:, ia] - X[:, ic]
        d = np.where(np.abs(d) < 1e-12, 1e-12, d)
        se = np.sqrt(eps)
        Fb = se / d
        Jb = (-se / (d * d))[:, :, None] * E[None, :, :]
        return np.concatenate([F, Fb], axis=1), np.concatenate([J, Jb], axis=1)

    eps = eps0
    while eps > eps_min:
        F, J = RJ(X, eps)
        f = (F * F).sum(axis=1)
        for _ in range(inner):
            A = np.einsum("bki,bkj->bij", J, J)
            g = np.einsum("bki,bk->bi", J, F)
            d = np.linalg.solve(A + lam[:, None, None] * eye, -g[:, :, None])[:, :, 0]
            Xn = X + d
            Fn, Jn = RJ(Xn, eps)
            fn = (Fn * Fn).sum(axis=1)
            better = fn < f
            X = np.where(better[:, None], Xn, X)
            F = np.where(better[:, None], Fn, F)
            J = np.where(better[:, None, None], Jn, J)
            f = np.where(better, fn, f)
            lam = np.clip(np.where(better, lam / 4.0, lam * 5.0), 1e-14, 1e8)
        eps *= shrink
    return _lm(S, X, final_iters, 1e-13, sum_constraint=True)


def common_neighbour_pairs(cells, nsym):
    """Pairs (a, c) of symbols with a common neighbour in the cell graph: x_a = x_c then repeats an entry."""
    N = [set() for _ in range(nsym)]
    for row in cells:
        for a, b in row:
            N[a].add(b)
            N[b].add(a)
    return [(a, c) for a in range(nsym) for c in range(a + 1, nsym) if N[a] & N[c]]


def analyse_barrier(cells, nsym, diag=True, starts=2000, seed=0, gap_tol=1e-6, res_tol=1e-9, lines=None):
    rng = np.random.default_rng(seed)
    S = forms(cells, nsym, diag) if lines is None else forms_lines(cells, nsym, lines)
    pairs = cell_pairs(cells)
    allpairs = [(a, c) for a in range(nsym) for c in range(a + 1, nsym)]
    X0 = rng.standard_normal((starts, nsym))
    X, res = solve_barrier(S, X0, allpairs)
    conv = res < res_tol
    Xc = X[conv]
    out = {"starts": int(starts), "converged": int(conv.sum())}
    sols = []
    if len(Xc):
        Xc, res2 = polish(S, Xc)
        Xc = Xc[res2 < 1e-11]
    gaps = np.array([entry_gap(pairs, x) for x in Xc])
    dims = np.array([local_dim(S, x)[0] for x in Xc], dtype=int)
    nt = gaps > gap_tol if len(gaps) else np.zeros(0, dtype=bool)
    out["polished"] = int(len(Xc))
    out["n_nontrivial"] = int(nt.sum())
    out["max_gap"] = float(gaps.max()) if len(gaps) else None
    if nt.any():
        out["dim_hist_nontrivial"] = {int(k): int(v) for k, v in zip(*np.unique(dims[nt], return_counts=True))}
        sols = [(x, int(d), float(g)) for x, d, g in zip(Xc[nt], dims[nt], gaps[nt])]
    return out, sols


def forms_lines(cells, nsym, lines):
    S = np.zeros((len(lines), nsym, nsym))
    for li, l in enumerate(lines):
        for (r, c) in l:
            a, b = cells[r][c]
            if a == b:
                S[li, a, a] += 1.0
            else:
                S[li, a, b] += 0.5
                S[li, b, a] += 0.5
    return S
