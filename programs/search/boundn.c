/* boundn.c: COMPLETE search for NxN add-mult semi-magic squares (N = 5 or 6) with every entry <= M, and their
 * diagonals. Same method as bound5.c / bound5b.c, with N a compile-time constant:
 *   cc -O2 -DN=6 -o bound6 boundn.c        cc -O2 -DN=5 -o boundn5 boundn.c   (cross-check against bound5b)
 * A square has N^2 distinct positive integers; all N rows and N columns have sum S and product P.
 * Products visited: primes <= M/N (each needs N distinct multiples <= M); exponent e with N e <= the N^2 largest
 * p-valuations below M; (N^2)! <= P^N <= M!/(M-N^2)!. Lines: N distinct divisors <= M with product P, grouped by
 * sum (count-and-bucket); a group needs >= 2N lines and >= N^2 values, each value on >= 2 lines.
 * Frame: the largest entry m lies on row A and column B (A < B kills the transpose; each square once); the other
 * N-1 rows hold one b_k each and avoid A, the other N-1 columns one a_l each and avoid B; every row meets every
 * column exactly once (forward checking). Each square is re-checked in plain integers, then all N! transversals;
 * two are the diagonals of one arrangement iff sigma^-1 tau is an involution with N mod 2 fixed points.
 * best = diagonal checks passed by the best arrangement (of 4); the square passes 4N + best of 4N + 4 checks.
 * usage: bound6 M [shard nshards] | bound6 M P p1 e1 p2 e2 ...
 * stdout: SEMI|MAGIC P=.. S=.. max=.. best=.. flags=<sum1 prod1 sum2 prod2> T=<line transversals> grid=<N^2, arranged>
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifndef N
#define N 6
#endif
#define NN (N * N)
#define NF (N == 5 ? 120 : 720)
typedef unsigned long long u64;
#define WMAX 16
typedef struct { int v[N]; int s; } Line;

static int M, np, pr[300], emax[300], ex[300];
static u64 Pmax, Pmin, curP;
static u64 nprod, nrich, ngroups, nsq, nfull;
static int shard, nsh = 1;
static int *D, nD;
static Line *L; static size_t nL, capL;
static int perms[NF][N], npm;

static int cmpi(const void *a, const void *b) { return *(const int *)a - *(const int *)b; }

static void divs(int i, u64 d) {                    /* divisors of curP that are <= M */
    if (i == np) { D[nD++] = (int)d; return; }
    for (int e = 0; e <= ex[i]; e++) { divs(i + 1, d); d *= (u64)pr[i]; if (d > (u64)M) break; }
}
static int pick[N];
static void push_line(int d, int e, int s) {
    if (nL == capL) { capL = capL ? capL * 2 : 1 << 16; L = realloc(L, capL * sizeof(Line)); }
    for (int a = 0; a < N - 2; a++) L[nL].v[a] = pick[a];
    L[nL].v[N - 2] = d; L[nL].v[N - 1] = e; L[nL].s = s + d + e; nL++;
}
static void gen(int i, int k, u64 rp, int s) {      /* increasing N-sets of D with product curP; k still to pick */
    u64 hi = 1;                                      /* the other k-1 are <= M, so this one >= rp / M^(k-1) */
    for (int j = 0; j < k - 1; j++) hi *= (u64)M;
    u64 need = (rp + hi - 1) / hi;
    int lo = i, up = nD;
    while (lo < up) { int mid = (lo + up) / 2; if ((u64)D[mid] < need) lo = mid + 1; else up = mid; }
    if (k == 2) {
        for (int t = lo; t < nD; t++) {
            u64 d = (u64)D[t];
            if (d * d >= rp) break;
            if (rp % d) continue;
            push_line((int)d, (int)(rp / d), s);
        }
        return;
    }
    for (int t = lo; t < nD; t++) {
        u64 d = (u64)D[t], q = 1; int big = 0;
        for (int j = 0; j < k; j++) { q *= d; if (q >= rp) { big = 1; break; } }   /* the k remaining are >= d, strictly increasing */
        if (big) break;
        if (rp % d) continue;
        pick[N - k] = (int)d; gen(t + 1, k - 1, rp / d, s + (int)d);
    }
}

/* ---- one (P, S) group ---- */
static int n, V, W, *vmap, *val;
static uint64_t *mask;
static int *lstart, *litem;
#define MK(t) (mask + (size_t)(t) * W)
static inline int pc_and(const uint64_t *a, const uint64_t *b) { int c = 0; for (int w = 0; w < W; w++) c += __builtin_popcountll(a[w] & b[w]); return c; }
static inline int meets(const uint64_t *a, const uint64_t *b) { for (int w = 0; w < W; w++) if (a[w] & b[w]) return 1; return 0; }

static void report(const int *A, const int *B, const int *rows, const int *cols, int S) {
    int g[N][N];
    g[0][0] = A[N - 1];
    for (int l = 0; l < N - 1; l++) g[0][l + 1] = A[l];
    for (int k = 0; k < N - 1; k++) g[k + 1][0] = B[k];
    for (int k = 0; k < N - 1; k++) for (int l = 0; l < N - 1; l++) {
        int found = -1;
        for (int w = 0; w < W && found < 0; w++) { uint64_t x = MK(rows[k])[w] & MK(cols[l])[w]; if (x) found = w * 64 + __builtin_ctzll(x); }
        g[k + 1][l + 1] = val[found];
    }
    for (int i = 0; i < N; i++) {                    /* plain-integer re-check of the 2N lines; N^2 distinct */
        long long sr = 0, sc = 0; u64 prr = 1, pcc = 1;
        for (int j = 0; j < N; j++) { sr += g[i][j]; sc += g[j][i]; prr *= (u64)g[i][j]; pcc *= (u64)g[j][i]; }
        if (sr != S || sc != S || prr != curP || pcc != curP) { fprintf(stderr, "semi verify failed\n"); exit(6); }
    }
    for (int x = 0; x < NN; x++) for (int y = x + 1; y < NN; y++) if (g[x / N][x % N] == g[y / N][y % N]) { fprintf(stderr, "repeat\n"); exit(6); }
    unsigned char sc[NF], pc[NF]; int T = 0;
    for (int q = 0; q < NF; q++) {
        long long s = 0; u64 p = 1;
        for (int i = 0; i < N; i++) { s += g[i][perms[q][i]]; p *= (u64)g[i][perms[q][i]]; }
        sc[q] = s == S; pc[q] = p == curP; T += sc[q] && pc[q];
    }
    int best = -1, bx = 0, by = 0, brho[N] = {0};
    for (int x = 0; x < NF; x++) for (int y = x + 1; y < NF; y++) {
        int sco = sc[x] + pc[x] + sc[y] + pc[y];
        if (sco <= best) continue;
        int inv[N], rho[N], fix = 0, ok = 1;
        for (int i = 0; i < N; i++) inv[perms[x][i]] = i;
        for (int i = 0; i < N; i++) rho[i] = inv[perms[y][i]];
        for (int i = 0; i < N; i++) { if (rho[rho[i]] != i) ok = 0; fix += rho[i] == i; }
        if (!ok || fix != N % 2) continue;
        best = sco; bx = x; by = y; memcpy(brho, rho, sizeof rho);
    }
    int sig[N], pos = 0, seen[N] = {0};
    for (int r = 0; r < N; r++) if (brho[r] == r) { sig[N / 2] = r; seen[r] = 1; }
    for (int r = 0; r < N; r++) if (!seen[r]) { sig[pos] = r; sig[N - 1 - pos] = brho[r]; seen[r] = seen[brho[r]] = 1; pos++; }
    nsq++; nfull += best == 4;
    printf("%s P=%llu S=%d max=%d best=%d flags=%d%d%d%d T=%d grid=", best == 4 ? "MAGIC" : "SEMI", curP, S, A[N - 1], best, sc[bx], pc[bx], sc[by], pc[by], T);
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) printf("%d%s", g[sig[i]][perms[bx][sig[j]]], i * N + j < NN - 1 ? "," : "\n");
    fflush(stdout);
}

static int *cbuf[N][N - 1], cn[N][N - 1], *rlist[N - 1], rn[N - 1], rows[N - 1], cols[N - 1];
static const int *cA, *cB; static int cS;
static void col_dfs(int l, uint64_t *used) {
    if (l == N - 1) { report(cA, cB, rows, cols, cS); return; }
    for (int z = 0; z < cn[N - 1][l]; z++) {
        int c = cbuf[N - 1][l][z];
        if (meets(MK(c), used)) continue;
        uint64_t u2[WMAX];
        for (int w = 0; w < W; w++) u2[w] = used[w] | MK(c)[w];
        cols[l] = c; col_dfs(l + 1, u2);
    }
}
static void row_dfs(int d, uint64_t *used) {
    if (d == N - 1) { uint64_t z[WMAX] = {0}; col_dfs(0, z); return; }
    for (int y = 0; y < rn[d]; y++) {
        int t = rlist[d][y], ok = 1;
        if (meets(MK(t), used)) continue;
        for (int k = 0; k < N - 1 && ok; k++) {      /* forward check: every column must still meet this row once */
            int m2 = 0;
            for (int z = 0; z < cn[d][k]; z++) { int c = cbuf[d][k][z]; if (pc_and(MK(c), MK(t)) == 1) cbuf[d + 1][k][m2++] = c; }
            cn[d + 1][k] = m2; if (!m2) ok = 0;
        }
        if (!ok) continue;
        uint64_t u2[WMAX];
        for (int w = 0; w < W; w++) u2[w] = used[w] | MK(t)[w];
        rows[d] = t; row_dfs(d + 1, u2);
    }
}

static void search(Line *g, int cnt, int S) {
    static int *occ = NULL, *alive = NULL; static size_t cap = 0;
    if (!occ) occ = calloc(M + 2, sizeof(int));
    if ((size_t)cnt > cap) { cap = cnt * 2; alive = realloc(alive, cap * sizeof(int)); }
    for (int i = 0; i < cnt; i++) alive[i] = 1;
    for (int changed = 1; changed;) {                /* a value on fewer than 2 lines cannot sit on a row and a column */
        changed = 0;
        for (int i = 0; i < cnt; i++) if (alive[i]) for (int k = 0; k < N; k++) occ[g[i].v[k]]++;
        for (int i = 0; i < cnt; i++) if (alive[i]) for (int k = 0; k < N; k++) if (occ[g[i].v[k]] < 2) { alive[i] = 0; changed = 1; break; }
        for (int i = 0; i < cnt; i++) for (int k = 0; k < N; k++) occ[g[i].v[k]] = 0;
    }
    n = 0; for (int i = 0; i < cnt; i++) if (alive[i]) g[n++] = g[i];
    if (n < 2 * N) return;
    V = 0;
    for (int i = 0; i < n; i++) for (int k = 0; k < N; k++) if (vmap[g[i].v[k]] < 0) { vmap[g[i].v[k]] = 0; val[V++] = g[i].v[k]; }
    qsort(val, V, sizeof(int), cmpi);
    for (int x = 0; x < V; x++) vmap[val[x]] = x;
    if (V >= NN && V <= WMAX * 64) {
        ngroups++; W = (V + 63) / 64;
        mask = calloc((size_t)n * W, sizeof(uint64_t));
        lstart = calloc(V + 2, sizeof(int)); litem = malloc((size_t)n * N * sizeof(int));
        for (int i = 0; i < n; i++) for (int k = 0; k < N; k++) { int x = vmap[g[i].v[k]]; MK(i)[x >> 6] |= 1ULL << (x & 63); lstart[x + 1]++; }
        for (int x = 0; x < V; x++) lstart[x + 1] += lstart[x];
        int *fill = calloc(V + 1, sizeof(int));
        for (int i = 0; i < n; i++) for (int k = 0; k < N; k++) { int x = vmap[g[i].v[k]]; litem[lstart[x] + fill[x]++] = i; }
        for (int d = 0; d < N; d++) for (int k = 0; k < N - 1; k++) cbuf[d][k] = malloc((size_t)n * sizeof(int));
        for (int k = 0; k < N - 1; k++) rlist[k] = malloc((size_t)n * sizeof(int));
        for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) {
            int m = g[a].v[N - 1];
            if (g[b].v[N - 1] != m || pc_and(MK(a), MK(b)) != 1) continue;
            cA = g[a].v; cB = g[b].v; cS = S;
            int ok = 1;
            for (int k = 0; k < N - 1 && ok; k++) {
                int xb = vmap[cB[k]], xa = vmap[cA[k]]; rn[k] = 0; cn[0][k] = 0;
                for (int z = lstart[xb]; z < lstart[xb + 1]; z++) { int t = litem[z]; if (g[t].v[N - 1] < m && !meets(MK(t), MK(a)) && pc_and(MK(t), MK(b)) == 1) rlist[k][rn[k]++] = t; }
                for (int z = lstart[xa]; z < lstart[xa + 1]; z++) { int t = litem[z]; if (g[t].v[N - 1] < m && !meets(MK(t), MK(b)) && pc_and(MK(t), MK(a)) == 1) cbuf[0][k][cn[0][k]++] = t; }
                if (!rn[k] || !cn[0][k]) ok = 0;
            }
            if (!ok) continue;
            uint64_t z[WMAX] = {0};
            row_dfs(0, z);
        }
        for (int d = 0; d < N; d++) for (int k = 0; k < N - 1; k++) free(cbuf[d][k]);
        for (int k = 0; k < N - 1; k++) free(rlist[k]);
        free(mask); free(lstart); free(litem); free(fill);
    } else if (V > WMAX * 64) { fprintf(stderr, "too many values (%d) at P=%llu S=%d\n", V, curP, S); exit(3); }
    for (int x = 0; x < V; x++) vmap[val[x]] = -1;
}

static void process(void) {
    nprod++;
    nD = 0; divs(0, 1);
    if (nD < NN) return;
    qsort(D, nD, sizeof(int), cmpi);
    for (int i = 0; i < np; i++) if (ex[i]) { int c = 0; for (int t = 0; t < nD; t++) c += D[t] % pr[i] == 0; if (c < N) return; }
    nL = 0; gen(0, N, curP, 0);
    if (nL < 2 * N) return;
    nrich++;
    static int *cntS = NULL, *offS = NULL, *sums = NULL; static Line *B = NULL; static size_t capB = 0;
    size_t SM = (size_t)N * M + 2;
    if (!cntS) { cntS = calloc(SM, sizeof(int)); offS = calloc(SM, sizeof(int)); sums = malloc(sizeof(int) * SM); }
    for (size_t i = 0; i < nL; i++) cntS[L[i].s]++;
    int ns = 0; size_t tot = 0;
    for (size_t i = 0; i < nL; i++) { int s = L[i].s; if (cntS[s] >= 2 * N && offS[s] == 0) { sums[ns++] = s; offS[s] = (int)tot + 1; tot += (size_t)cntS[s]; } }
    if (ns) {
        if (tot > capB) { capB = tot * 2; B = realloc(B, capB * sizeof(Line)); }
        for (size_t i = 0; i < nL; i++) { int s = L[i].s; if (offS[s]) B[offS[s] - 1 + --cntS[s]] = L[i]; }
    }
    for (size_t i = 0; i < nL; i++) cntS[L[i].s] = 0;
    for (int z = 0; z < ns; z++) {
        int s = sums[z]; size_t o = (size_t)offS[s] - 1, end = z + 1 < ns ? (size_t)offS[sums[z + 1]] - 1 : tot;
        offS[s] = 0; search(B + o, (int)(end - o), s);
    }
}
static u64 leaf;
static void rec(int i, u64 P) {
    if (i == np) { if (P >= Pmin && leaf++ % (u64)nsh == (u64)shard) { curP = P; process(); } return; }
    for (int e = 0; e <= emax[i]; e++) { ex[i] = e; rec(i + 1, P); if (P > Pmax / (u64)pr[i]) break; P *= (u64)pr[i]; }
    ex[i] = 0;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: bound%d M [shard nshards] | bound%d M P p1 e1 ...\n", N, N); return 2; }
    M = atoi(argv[1]);
    if (M <= NN || M > (N == 5 ? 2000 : 1000)) { fprintf(stderr, "M out of range\n"); return 2; }
    { int p[N]; for (int i = 0; i < N; i++) p[i] = i;
      for (;;) { memcpy(perms[npm++], p, sizeof p); int i = N - 2; while (i >= 0 && p[i] > p[i + 1]) i--; if (i < 0) break;
                 int j = N - 1; while (p[j] < p[i]) j--; int t = p[i]; p[i] = p[j]; p[j] = t;
                 for (int a = i + 1, b = N - 1; a < b; a++, b--) { t = p[a]; p[a] = p[b]; p[b] = t; } } }
    if (npm != NF) { fprintf(stderr, "perms\n"); return 7; }
    D = malloc(sizeof(int) * (M + 2)); vmap = malloc(sizeof(int) * (M + 2)); val = malloc(sizeof(int) * (M + 2));
    for (int i = 0; i <= M; i++) vmap[i] = -1;
    Pmin = (u64)floorl(expl(lgammal((long double)NN + 1) / N) * 0.999L);
    if (argc > 3 && strcmp(argv[2], "P") == 0) {
        curP = 1;
        for (int a = 3; a + 1 < argc; a += 2) { pr[np] = atoi(argv[a]); ex[np] = atoi(argv[a + 1]); for (int e = 0; e < ex[np]; e++) curP *= (u64)pr[np]; np++; }
        process();
    } else {
        if (argc > 3) { shard = atoi(argv[2]); nsh = atoi(argv[3]); }
        long double lp = 0; for (int k = 0; k < NN; k++) lp += logl((long double)(M - k));
        Pmax = (u64)(expl(lp / N) * 1.000001L) + 1;
        for (int p = 2; N * p <= M; p++) {
            int isp = 1; for (int q = 2; q * q <= p; q++) if (p % q == 0) isp = 0;
            if (!isp) continue;
            static int vals[2001]; int nv = 0, tot = 0;
            for (int x = p; x <= M; x += p) { int v = 0, y = x; while (y % p == 0) { y /= p; v++; } vals[nv++] = -v; }
            qsort(vals, nv, sizeof(int), cmpi);
            for (int k = 0; k < NN && k < nv; k++) tot -= vals[k];
            pr[np] = p; emax[np] = tot / N; np++;
        }
        fprintf(stderr, "N=%d M=%d primes=%d Pmin=%llu Pmax=%llu shard %d/%d\n", N, M, np, Pmin, Pmax, shard, nsh);
        rec(0, 1);
    }
    fprintf(stderr, "done N=%d M=%d: products=%llu with-lines=%llu groups-searched=%llu squares=%llu magic=%llu\n", N, M, nprod, nrich, ngroups, nsq, nfull);
    return 0;
}
