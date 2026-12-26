// Independent exhaustive enumeration of pair-product designs by Knuth's Algorithm X (dancing links), no CP-SAT.
// Usage: dlx_designs <n> <diag 0|1> <limit> [outfile]
// First row fixed to {0,1},{2,3},... Primary items: every position (one pair each), every (line, symbol).
// Secondary items: every pair (used at most once).
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
using namespace std;

struct DLX {
    vector<int> L, R, U, D, C, S, rowid;
    int ncols, nprimary;
    vector<int> sol;
    long long count = 0, limit = 0, nodes = 0;
    vector<vector<int>> *out = nullptr;
    void init(int nprim, int nsec) {
        nprimary = nprim; ncols = nprim + nsec;
        int h = ncols + 1;
        L.assign(h, 0); R.assign(h, 0); U.assign(h, 0); D.assign(h, 0); C.assign(h, 0); S.assign(h, 0); rowid.assign(h, -1);
        for (int i = 0; i <= ncols; i++) { U[i] = D[i] = i; C[i] = i; }
        // primary columns linked in header list; secondary self-linked
        int prev = 0;
        for (int i = 1; i <= nprim; i++) { L[i] = prev; R[prev] = i; prev = i; }
        R[prev] = 0; L[0] = prev;
        for (int i = nprim + 1; i <= ncols; i++) L[i] = R[i] = i;
    }
    void addrow(int id, const vector<int> &cols) {
        int first = -1;
        for (int c0 : cols) {
            int c = c0 + 1;
            int x = (int)L.size();
            L.push_back(x); R.push_back(x); U.push_back(U[c]); D.push_back(c); C.push_back(c); S.push_back(0); rowid.push_back(id);
            D[U[c]] = x; U[c] = x; S[c]++;
            if (first < 0) first = x; else { L[x] = L[first]; R[x] = first; R[L[first]] = x; L[first] = x; }
        }
    }
    void cover(int c) {
        L[R[c]] = L[c]; R[L[c]] = R[c];
        for (int i = D[c]; i != c; i = D[i]) for (int j = R[i]; j != i; j = R[j]) { U[D[j]] = U[j]; D[U[j]] = D[j]; S[C[j]]--; }
    }
    void uncover(int c) {
        for (int i = U[c]; i != c; i = U[i]) for (int j = L[i]; j != i; j = L[j]) { S[C[j]]++; U[D[j]] = j; D[U[j]] = j; }
        L[R[c]] = c; R[L[c]] = c;
    }
    bool search() {
        nodes++;
        if (R[0] == 0) { count++; if (out) out->push_back(sol); return limit && count >= limit; }
        int c = R[0], best = S[c];
        for (int j = R[c]; j != 0; j = R[j]) if (S[j] < best) { best = S[j]; c = j; }
        if (best == 0) return false;
        cover(c);
        for (int r = D[c]; r != c; r = D[r]) {
            sol.push_back(rowid[r]);
            for (int j = R[r]; j != r; j = R[j]) cover(C[j]);
            bool stop = search();
            for (int j = L[r]; j != r; j = L[j]) uncover(C[j]);
            sol.pop_back();
            if (stop) { uncover(c); return true; }
        }
        uncover(c);
        return false;
    }
};

int main(int argc, char **argv) {
    int n = atoi(argv[1]), diag = atoi(argv[2]);
    long long limit = atoll(argv[3]);
    const char *outf = argc > 4 ? argv[4] : nullptr;
    int m = 2 * n, nlines = 2 * n + (diag ? 2 : 0);
    vector<array<int, 2>> E;
    for (int a = 0; a < m; a++) for (int b = a + 1; b < m; b++) E.push_back({a, b});
    int nE = (int)E.size();
    // primary: positions n*n, then (line, symbol) nlines*m. secondary: pairs.
    int nprim = n * n + nlines * m;
    DLX d; d.init(nprim, nE);
    for (int r = 0; r < n; r++) for (int c = 0; c < n; c++) for (int e = 0; e < nE; e++) {
        int a = E[e][0], b = E[e][1];
        if (r == 0 && !(a == 2 * c && b == 2 * c + 1)) continue;   // first row fixed
        vector<int> cols;
        cols.push_back(r * n + c);
        cols.push_back(n * n + r * m + a); cols.push_back(n * n + r * m + b);
        cols.push_back(n * n + (n + c) * m + a); cols.push_back(n * n + (n + c) * m + b);
        if (diag && r == c) { cols.push_back(n * n + (2 * n) * m + a); cols.push_back(n * n + (2 * n) * m + b); }
        if (diag && r + c == n - 1) { cols.push_back(n * n + (2 * n + 1) * m + a); cols.push_back(n * n + (2 * n + 1) * m + b); }
        cols.push_back(nprim + e);
        d.addrow((r * n + c) * nE + e, cols);
    }
    vector<vector<int>> sols;
    if (outf) d.out = &sols;
    d.limit = limit;
    d.search();
    printf("n=%d diag=%d solutions(first row fixed)=%lld nodes=%lld %s\n", n, diag, d.count, d.nodes, (limit && d.count >= limit) ? "TRUNCATED at limit" : "complete");
    if (outf) {
        FILE *f = fopen(outf, "w");
        for (auto &s : sols) {
            vector<int> cell(n * n);
            for (int id : s) cell[id / nE] = id % nE;
            for (int p = 0; p < n * n; p++) fprintf(f, "%d,%d%c", E[cell[p]][0], E[cell[p]][1], p + 1 < n * n ? ' ' : '\n');
        }
        fclose(f);
    }
    return 0;
}
