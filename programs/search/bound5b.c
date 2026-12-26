/* bound5.c: COMPLETE search for 5x5 add-mult semi-magic squares with every entry <= M, and their diagonals.
 *
 * A square has 25 distinct positive integers; all 5 rows and 5 columns have sum S and product P. Any prime
 * of P needs five multiples <= M, so primes <= M/5, and its exponent e needs 5e <= the 25 largest valuations
 * below M. P^5 is a product of 25 distinct entries, so P <= (M!/(M-25)!)^(1/5). Every such P is visited.
 * For each P: divisors <= M, every 5-set of them with product P (a "line"), grouped by sum. For each sum with
 * at least 10 lines: the largest entry m lies on row A and column B (A < B kills the transpose), the other
 * rows hold one b each and avoid A, the other columns hold one a each and avoid B, every row meets every
 * column once (forward checking on the column lists). Each square appears exactly once.
 * For each square all 120 transversals are tested; two of them can be the two diagonals of one arrangement
 * iff sigma^-1 tau is an involution with exactly one fixed point (the centre). best = how many of the four
 * diagonal checks (2 sums, 2 products) the best such pair passes: 20 + best of 24. best = 4 is a MAGIC square.
 *
 * usage: bound5 M [shard nshards]            every admissible P
 *        bound5 M P p1 e1 p2 e2 ...           one product (controls)
 * stdout: SEMI P=.. S=.. max=.. best=.. flags=<sum1 prod1 sum2 prod2> T=<line transversals> grid=<25 ints, arranged>
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned long long u64;
#define WMAX 16
typedef struct { int v[5]; int s; } Line;

static int M, np, pr[200], emax[200], ex[200];
static u64 Pmax, curP;
static u64 nprod, nrich, ngroups, nsq, nfull;
static int shard, nsh = 1;
static int *D, nD;
static Line *L; static size_t nL, capL;
static int perms[120][5], npm;

static int cmps(const void *a, const void *b) { const Line *x = a, *y = b; if (x->s != y->s) return x->s < y->s ? -1 : 1; return memcmp(x->v, y->v, sizeof x->v) < 0 ? -1 : 1; }
static int cmpi(const void *a, const void *b) { return *(const int *)a - *(const int *)b; }

static void divs(int i, u64 d) {                    /* divisors of curP that are <= M */
    if (i == np) { D[nD++] = (int)d; return; }
    for (int e = 0; e <= ex[i]; e++) { divs(i + 1, d); d *= (u64)pr[i]; if (d > (u64)M) break; }
}
static int pick[5];
static void gen(int i, int k, u64 rp, int s) {      /* increasing 5-sets of D with product curP */
    if (k == 1) {
        if (rp > (u64)M || (int)rp <= D[i - 1]) return;
        if (nL == capL) { capL = capL ? capL * 2 : 1 << 16; L = realloc(L, capL * sizeof(Line)); }
        for (int a = 0; a < 4; a++) L[nL].v[a] = pick[a];
        L[nL].v[4] = (int)rp; L[nL].s = s + (int)rp; nL++;
        return;
    }
    u64 hi = 1;                                      /* the other k-1 are <= M, so d >= rp / M^(k-1) */
    for (int j = 0; j < k - 1; j++) hi *= (u64)M;
    u64 need = (rp + hi - 1) / hi;
    int lo = i, up = nD;                             /* first index with D >= need */
    while (lo < up) { int mid = (lo + up) / 2; if ((u64)D[mid] < need) lo = mid + 1; else up = mid; }
    if (k == 2) {                                    /* d < e = rp/d <= M, both divisors */
        for (int t = lo; t < nD; t++) {
            u64 d = (u64)D[t];
            if (d * d >= rp) break;
            if (rp % d) continue;
            u64 e = rp / d;
            if (nL == capL) { capL = capL ? capL * 2 : 1 << 16; L = realloc(L, capL * sizeof(Line)); }
            L[nL].v[0] = pick[0]; L[nL].v[1] = pick[1]; L[nL].v[2] = pick[2]; L[nL].v[3] = (int)d; L[nL].v[4] = (int)e;
            L[nL].s = s + (int)d + (int)e; nL++;
        }
        return;
    }
    for (int t = lo; t < nD; t++) {
        u64 d = (u64)D[t], q = 1; int big = 0;
        for (int j = 0; j < k; j++) { q *= d; if (q >= rp) { big = 1; break; } }   /* the k remaining are all >= d, strictly increasing */
        if (big) break;
        if (rp % d) continue;
        pick[5 - k] = (int)d; gen(t + 1, k - 1, rp / d, s + (int)d);
    }
}

/* ---- one (P, S) group ---- */
static int n, V, W, *vmap, *val;
static Line *g0;
static uint64_t *mask;                               /* n x W */
static int *lstart, *litem;
#define MK(t) (mask + (size_t)(t) * W)
static inline int pc_and(const uint64_t *a, const uint64_t *b) { int c = 0; for (int w = 0; w < W; w++) c += __builtin_popcountll(a[w] & b[w]); return c; }
static inline int meets(const uint64_t *a, const uint64_t *b) { for (int w = 0; w < W; w++) if (a[w] & b[w]) return 1; return 0; }

static void report(const int *A, const int *B, const int *rows, const int *cols, int S) {
    int g[5][5];
    g[0][0] = A[4];
    for (int l = 0; l < 4; l++) g[0][l + 1] = A[l];
    for (int k = 0; k < 4; k++) g[k + 1][0] = B[k];
    for (int k = 0; k < 4; k++) for (int l = 0; l < 4; l++) {
        int found = -1;
        for (int w = 0; w < W && found < 0; w++) { uint64_t x = MK(rows[k])[w] & MK(cols[l])[w]; if (x) found = w * 64 + __builtin_ctzll(x); }
        g[k + 1][l + 1] = val[found];
    }
    for (int i = 0; i < 5; i++) {                    /* plain-integer re-check: 10 lines, 25 distinct */
        long long sr = 0, sc = 0; u64 prr = 1, pcc = 1;
        for (int j = 0; j < 5; j++) { sr += g[i][j]; sc += g[j][i]; prr *= (u64)g[i][j]; pcc *= (u64)g[j][i]; }
        if (sr != S || sc != S || prr != curP || pcc != curP) { fprintf(stderr, "semi verify failed\n"); exit(6); }
    }
    for (int x = 0; x < 25; x++) for (int y = x + 1; y < 25; y++) if (g[x / 5][x % 5] == g[y / 5][y % 5]) { fprintf(stderr, "repeat\n"); exit(6); }
    unsigned char sc[120], pc[120]; int T = 0;
    for (int q = 0; q < 120; q++) {
        long long s = 0; u64 p = 1;
        for (int i = 0; i < 5; i++) { s += g[i][perms[q][i]]; p *= (u64)g[i][perms[q][i]]; }
        sc[q] = s == S; pc[q] = p == curP; T += sc[q] && pc[q];
    }
    int best = -1, bx = 0, by = 0, brho[5] = {0};
    for (int x = 0; x < 120; x++) for (int y = x + 1; y < 120; y++) {
        int sco = sc[x] + pc[x] + sc[y] + pc[y];
        if (sco <= best) continue;
        int inv[5], rho[5], fix = 0, ok = 1;
        for (int i = 0; i < 5; i++) inv[perms[x][i]] = i;
        for (int i = 0; i < 5; i++) rho[i] = inv[perms[y][i]];
        for (int i = 0; i < 5; i++) { if (rho[rho[i]] != i) ok = 0; fix += rho[i] == i; }
        if (!ok || fix != 1) continue;
        best = sco; bx = x; by = y; memcpy(brho, rho, sizeof rho);
    }
    int sig[5], pos = 0, seen[5] = {0};
    for (int r = 0; r < 5; r++) if (brho[r] == r) { sig[2] = r; seen[r] = 1; }
    for (int r = 0; r < 5; r++) if (!seen[r]) { sig[pos] = r; sig[4 - pos] = brho[r]; seen[r] = seen[brho[r]] = 1; pos++; }
    nsq++; nfull += best == 4;
    printf("%s P=%llu S=%d max=%d best=%d flags=%d%d%d%d T=%d grid=", best == 4 ? "MAGIC" : "SEMI", curP, S, A[4], best, sc[bx], pc[bx], sc[by], pc[by], T);
    for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) printf("%d%s", g[sig[i]][perms[bx][sig[j]]], i * 5 + j < 24 ? "," : "\n");
    fflush(stdout);
}

static int *cbuf[5][4], cn[5][4], *rlist[4], rn[4], rows[4], cols[4];
static const int *cA, *cB; static int cS;
static void col_dfs(int l, uint64_t *used) {
    if (l == 4) { report(cA, cB, rows, cols, cS); return; }
    for (int z = 0; z < cn[4][l]; z++) {
        int c = cbuf[4][l][z];
        if (meets(MK(c), used)) continue;
        uint64_t u2[WMAX];
        for (int w = 0; w < W; w++) u2[w] = used[w] | MK(c)[w];
        cols[l] = c; col_dfs(l + 1, u2);
    }
}
static void row_dfs(int d, uint64_t *used) {
    if (d == 4) { uint64_t z[WMAX] = {0}; col_dfs(0, z); return; }
    for (int y = 0; y < rn[d]; y++) {
        int t = rlist[d][y], ok = 1;
        if (meets(MK(t), used)) continue;
        for (int k = 0; k < 4 && ok; k++) {          /* forward check: every column must still meet this row once */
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
        for (int i = 0; i < cnt; i++) if (alive[i]) for (int k = 0; k < 5; k++) occ[g[i].v[k]]++;
        for (int i = 0; i < cnt; i++) if (alive[i]) for (int k = 0; k < 5; k++) if (occ[g[i].v[k]] < 2) { alive[i] = 0; changed = 1; break; }
        for (int i = 0; i < cnt; i++) for (int k = 0; k < 5; k++) occ[g[i].v[k]] = 0;
    }
    n = 0; for (int i = 0; i < cnt; i++) if (alive[i]) g[n++] = g[i];
    if (n < 10) return;
    V = 0;
    for (int i = 0; i < n; i++) for (int k = 0; k < 5; k++) if (vmap[g[i].v[k]] < 0) { vmap[g[i].v[k]] = 0; val[V++] = g[i].v[k]; }
    qsort(val, V, sizeof(int), cmpi);
    for (int x = 0; x < V; x++) vmap[val[x]] = x;
    if (V >= 25 && V <= WMAX * 64) {
        ngroups++; g0 = g; W = (V + 63) / 64;
        mask = calloc((size_t)n * W, sizeof(uint64_t));
        lstart = calloc(V + 2, sizeof(int)); litem = malloc((size_t)n * 5 * sizeof(int));
        for (int i = 0; i < n; i++) for (int k = 0; k < 5; k++) { int x = vmap[g[i].v[k]]; MK(i)[x >> 6] |= 1ULL << (x & 63); lstart[x + 1]++; }
        for (int x = 0; x < V; x++) lstart[x + 1] += lstart[x];
        int *fill = calloc(V + 1, sizeof(int));
        for (int i = 0; i < n; i++) for (int k = 0; k < 5; k++) { int x = vmap[g[i].v[k]]; litem[lstart[x] + fill[x]++] = i; }
        for (int d = 0; d < 5; d++) for (int k = 0; k < 4; k++) cbuf[d][k] = malloc((size_t)n * sizeof(int));
        for (int k = 0; k < 4; k++) rlist[k] = malloc((size_t)n * sizeof(int));
        for (int a = 0; a < n; a++) for (int b = a + 1; b < n; b++) {
            int m = g[a].v[4];
            if (g[b].v[4] != m || pc_and(MK(a), MK(b)) != 1) continue;
            cA = g[a].v; cB = g[b].v; cS = S;
            int ok = 1;
            for (int k = 0; k < 4 && ok; k++) {
                int xb = vmap[cB[k]], xa = vmap[cA[k]]; rn[k] = 0; cn[0][k] = 0;
                for (int z = lstart[xb]; z < lstart[xb + 1]; z++) { int t = litem[z]; if (g[t].v[4] < m && !meets(MK(t), MK(a)) && pc_and(MK(t), MK(b)) == 1) rlist[k][rn[k]++] = t; }
                for (int z = lstart[xa]; z < lstart[xa + 1]; z++) { int t = litem[z]; if (g[t].v[4] < m && !meets(MK(t), MK(b)) && pc_and(MK(t), MK(a)) == 1) cbuf[0][k][cn[0][k]++] = t; }
                if (!rn[k] || !cn[0][k]) ok = 0;
            }
            if (!ok) continue;
            uint64_t z[WMAX] = {0};
            row_dfs(0, z);
        }
        for (int d = 0; d < 5; d++) for (int k = 0; k < 4; k++) free(cbuf[d][k]);
        for (int k = 0; k < 4; k++) free(rlist[k]);
        free(mask); free(lstart); free(litem); free(fill);
    } else if (V > WMAX * 64) { fprintf(stderr, "too many values (%d) at P=%llu S=%d\n", V, curP, S); exit(3); }
    for (int x = 0; x < V; x++) vmap[val[x]] = -1;
}

static void process(void) {
    nprod++;
    nD = 0; divs(0, 1);
    if (nD < 25) return;
    qsort(D, nD, sizeof(int), cmpi);
    for (int i = 0; i < np; i++) if (ex[i]) { int c = 0; for (int t = 0; t < nD; t++) c += D[t] % pr[i] == 0; if (c < 5) return; }
    nL = 0; gen(0, 5, curP, 0);
    if (nL < 10) return;
    nrich++;
    /* group by sum without sorting: count, keep sums with >= 10 lines, scatter those lines into buckets */
    static int *cntS = NULL, *offS = NULL, *sums = NULL; static Line *B = NULL; static size_t capB = 0;
    if (!cntS) { cntS = calloc(5 * (size_t)M + 2, sizeof(int)); offS = calloc(5 * (size_t)M + 2, sizeof(int)); sums = malloc(sizeof(int) * (5 * (size_t)M + 2)); }
    for (size_t i = 0; i < nL; i++) cntS[L[i].s]++;
    int ns = 0; size_t tot = 0;
    for (size_t i = 0; i < nL; i++) { int s = L[i].s; if (cntS[s] >= 10 && offS[s] == 0) { sums[ns++] = s; offS[s] = (int)tot + 1; tot += (size_t)cntS[s]; } }
    if (ns) {
        if (tot > capB) { capB = tot * 2; B = realloc(B, capB * sizeof(Line)); }
        for (size_t i = 0; i < nL; i++) { int s = L[i].s; if (offS[s]) B[offS[s] - 1 + --cntS[s]] = L[i]; }
    }
    for (size_t i = 0; i < nL; i++) cntS[L[i].s] = 0;
    for (int z = 0; z < ns; z++) { int s = sums[z], c = 0; size_t o = (size_t)offS[s] - 1; while (o + c < tot && B[o + c].s == s && (z + 1 == ns || o + c < (size_t)offS[sums[z + 1]] - 1)) c++; offS[s] = 0; search(B + o, c, s); }
}
static u64 leaf;
static void rec(int i, u64 P) {
    if (i == np) { if (P >= 100000 && leaf++ % (u64)nsh == (u64)shard) { curP = P; process(); } return; }
    for (int e = 0; e <= emax[i]; e++) { ex[i] = e; rec(i + 1, P); if (P > Pmax / (u64)pr[i]) break; P *= (u64)pr[i]; }
    ex[i] = 0;
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: bound5 M [shard nshards] | bound5 M P p1 e1 ...\n"); return 2; }
    M = atoi(argv[1]);
    if (M < 30 || M > 2000) { fprintf(stderr, "M out of range\n"); return 2; }
    { int p[5] = {0, 1, 2, 3, 4}; for (;;) { memcpy(perms[npm++], p, sizeof p); int i = 3; while (i >= 0 && p[i] > p[i + 1]) i--; if (i < 0) break; int j = 4; while (p[j] < p[i]) j--; int t = p[i]; p[i] = p[j]; p[j] = t; for (int a = i + 1, b = 4; a < b; a++, b--) { t = p[a]; p[a] = p[b]; p[b] = t; } } }
    D = malloc(sizeof(int) * (M + 2)); vmap = malloc(sizeof(int) * (M + 2)); val = malloc(sizeof(int) * (M + 2));
    for (int i = 0; i <= M; i++) vmap[i] = -1;
    if (argc > 3 && strcmp(argv[2], "P") == 0) {
        curP = 1;
        for (int a = 3; a + 1 < argc; a += 2) { pr[np] = atoi(argv[a]); ex[np] = atoi(argv[a + 1]); for (int e = 0; e < ex[np]; e++) curP *= (u64)pr[np]; np++; }
        process();
    } else {
        if (argc > 3) { shard = atoi(argv[2]); nsh = atoi(argv[3]); }
        long double lp = 0; for (int k = 0; k < 25; k++) lp += logl((long double)(M - k));
        Pmax = (u64)(expl(lp / 5) * 1.000001L) + 1;
        for (int p = 2; 5 * p <= M; p++) {
            int isp = 1; for (int q = 2; q * q <= p; q++) if (p % q == 0) isp = 0;
            if (!isp) continue;
            int vals[2001], nv = 0, tot = 0;
            for (int x = p; x <= M; x += p) { int v = 0, y = x; while (y % p == 0) { y /= p; v++; } vals[nv++] = -v; }
            qsort(vals, nv, sizeof(int), cmpi);
            for (int k = 0; k < 25 && k < nv; k++) tot -= vals[k];
            pr[np] = p; emax[np] = tot / 5; np++;
        }
        fprintf(stderr, "M=%d primes=%d Pmax=%llu shard %d/%d\n", M, np, Pmax, shard, nsh);
        rec(0, 1);
    }
    fprintf(stderr, "done M=%d: products=%llu with-10-lines=%llu groups-searched=%llu squares=%llu magic=%llu\n", M, nprod, nrich, ngroups, nsq, nfull);
    return 0;
}
