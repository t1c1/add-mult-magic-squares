// Exhaustive enumeration of the 11-symbol pair-product variant of order n = 6 (both diagonals):
// symbols 0..10, cells are distinct unordered pairs (loop {0,0} allowed), every line holds symbol 0 twice and
// every other symbol once. Counting forces: the loop cell exists, and 0 is paired with each of 1..10 exactly once.
// Usage: dlx_variant <r0> <c0> <limit> [outfile]     (loop cell at (r0, c0))
// Method: enumerate every placement Z of the ten {0, v} cells (two per row, column and diagonal not through the
// loop; none in a line through the loop). Symbols 1..10 are interchangeable, so the k-th Z position in row-major
// order gets v = k + 1 (this removes exactly the S_10 relabelling). The other 25 cells are found by exact cover.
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
    const int n = 6, m = 11;
    int r0 = atoi(argv[1]), c0 = atoi(argv[2]);
    long long limit = atoll(argv[3]);
    const char *outf = argc > 4 ? argv[4] : nullptr;
    FILE *f = outf ? fopen(outf, "w") : nullptr;
    bool loopD1 = (r0 == c0), loopD2 = (r0 + c0 == n - 1);
    vector<array<int, 2>> E;                      // pairs among 1..10
    for (int a = 1; a < m; a++) for (int b = a + 1; b < m; b++) E.push_back({a, b});
    int nE = (int)E.size();
    // lines through a position
    auto lines_of = [&](int r, int c) { vector<int> l = {r, n + c}; if (r == c) l.push_back(2 * n); if (r + c == n - 1) l.push_back(2 * n + 1); return l; };
    vector<int> rows, colsv;
    for (int r = 0; r < n; r++) if (r != r0) rows.push_back(r);
    for (int c = 0; c < n; c++) if (c != c0) colsv.push_back(c);
    // choices of two columns per row
    vector<array<int, 2>> ch;
    for (int i = 0; i < 5; i++) for (int j = i + 1; j < 5; j++) ch.push_back({colsv[i], colsv[j]});
    long long nZ = 0, total = 0, nodes = 0;
    int idx[5];
    bool stop = false;
    for (idx[0] = 0; idx[0] < 10 && !stop; idx[0]++) for (idx[1] = 0; idx[1] < 10 && !stop; idx[1]++) for (idx[2] = 0; idx[2] < 10 && !stop; idx[2]++)
    for (idx[3] = 0; idx[3] < 10 && !stop; idx[3]++) for (idx[4] = 0; idx[4] < 10 && !stop; idx[4]++) {
        int colcnt[6] = {0}, d1 = 0, d2 = 0;
        vector<array<int, 2>> Z;
        for (int k = 0; k < 5; k++) for (int t = 0; t < 2; t++) {
            int r = rows[k], c = ch[idx[k]][t];
            colcnt[c]++; if (r == c) d1++; if (r + c == n - 1) d2++;
            Z.push_back({r, c});
        }
        bool ok = true;
        for (int c : colsv) if (colcnt[c] != 2) ok = false;
        if (d1 != (loopD1 ? 0 : 2) || d2 != (loopD2 ? 0 : 2)) ok = false;
        if (!ok) continue;
        nZ++;
        // exact cover: primary = 35 positions (loop excluded) + 14 lines x 10 symbols; secondary = 45 pairs
        int zlab[36]; for (int p = 0; p < 36; p++) zlab[p] = 0;
        for (int k = 0; k < 10; k++) zlab[Z[k][0] * n + Z[k][1]] = k + 1;     // Z is in row-major order already
        int nprim = 36 + 14 * 10;
        DLX d; d.init(nprim, nE);
        // the loop position is covered by a single forced option with no symbol items
        d.addrow(-1, vector<int>{r0 * n + c0});
        for (int r = 0; r < n; r++) for (int c = 0; c < n; c++) {
            if (r == r0 && c == c0) continue;
            int p = r * n + c;
            vector<int> ls = lines_of(r, c);
            if (zlab[p]) {
                vector<int> cols = {p};
                for (int l : ls) cols.push_back(36 + l * 10 + (zlab[p] - 1));
                d.addrow(p * 100 + 50 + zlab[p], cols);
            } else {
                for (int e = 0; e < nE; e++) {
                    vector<int> cols = {p};
                    for (int l : ls) { cols.push_back(36 + l * 10 + (E[e][0] - 1)); cols.push_back(36 + l * 10 + (E[e][1] - 1)); }
                    cols.push_back(nprim + e);
                    d.addrow(p * 100 + e, cols);
                }
            }
        }
        vector<vector<int>> sols;
        if (f) d.out = &sols;
        d.limit = limit ? (limit - total) : 0;
        d.search();
        total += d.count; nodes += d.nodes;
        if (f) for (auto &s : sols) {
            int a[36], b[36];
            for (int id : s) {
                if (id < 0) { a[r0 * n + c0] = 0; b[r0 * n + c0] = 0; continue; }
                int p = id / 100, e = id % 100;
                if (e >= 50) { a[p] = 0; b[p] = e - 50; } else { a[p] = E[e][0]; b[p] = E[e][1]; }
            }
            for (int p = 0; p < 36; p++) fprintf(f, "%d,%d%c", a[p], b[p], p + 1 < 36 ? ' ' : '\n');
        }
        if (limit && total >= limit) stop = true;
    }
    printf("loop at (%d,%d): placements of the 0-cells = %lld, designs (symbols 1..10 normalised) = %lld, nodes = %lld %s\n", r0, c0, nZ, total, nodes, stop ? "TRUNCATED at limit" : "complete");
    if (f) fclose(f);
    return 0;
}
