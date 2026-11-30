/* Exact search for maximal anti-Pasch PSTS(17), b = 44.

   The leave is forced to be a 4-cycle a-b-c-d-a.  Labelling: a = 0, b = 1,
   c = 2, d = 3; the block through the diagonal ac is {0, 2, 4}; the other
   12 points are 5..16.  The 6 further blocks through a and through c form
   two disjoint perfect matchings Ma, Mc on 5..16, whose union is a union of
   alternating cycles; anti-Pasch forbids 4-cycles, so the type is {6} or
   {3,3}.  The same holds for the diagonal bd.

     type 0: {6}    type 1: {3,3}

   "ap17 t" fixes ac to have type t and covers the remaining pairs exactly.
   With t = 0, designs whose bd diagonal has type {3,3} are skipped (they are
   found with t = 1 and the {3,3} diagonal as ac).

   Isomorph rejection: every isomorphism preserves the leave, so it maps a
   diagonal of the fixed type onto ac.  For each complete design, all maps
   onto the standard fixed structure are enumerated (choice of diagonal,
   orientation of both diagonals, alignment of the cycles); the design is kept
   if its triangle bitset is the least image, and |Aut| is the number of maps
   that fix it.

   Usage: ap17 type [print] */
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static constexpr int V = 17;
static constexpr int B = 44;
static constexpr int WORDS = 11;   /* ceil(680 / 64) */

typedef unsigned long long u64;

static int T[V][V];      /* pair -> third point, -1 if uncovered */
static int avail[V][V];  /* 1 if the pair must still be covered */
static int blocks[B][3], nb = 0;
static int tri[V][V][V];
static int print, fixed_type;
/* burnside: sum over kept classes of maps/|Aut|; it must equal sols. */
static long long sols = 0, skipped = 0, classes = 0, autcount[577], burnside = 0;
static long long by_bd[2];
static clock_t t0;

static void add(const int a, const int b, const int c) {
    T[a][b] = T[b][a] = c; T[a][c] = T[c][a] = b; T[b][c] = T[c][b] = a;
    avail[a][b] = avail[b][a] = avail[a][c] = avail[c][a] = avail[b][c] = avail[c][b] = 0;
    blocks[nb][0] = a; blocks[nb][1] = b; blocks[nb][2] = c; ++nb;
}
static void del(const int a, const int b, const int c) {
    T[a][b] = T[b][a] = T[a][c] = T[c][a] = T[b][c] = T[c][b] = -1;
    avail[a][b] = avail[b][a] = avail[a][c] = avail[c][a] = avail[b][c] = avail[c][b] = 1;
    --nb;
}
/* Would block {a,b,c} complete a Pasch configuration? */
static int pasch(const int a, const int b, const int c) {
    for (int d = 0; d < V; ++d) {
        const int e = T[a][d];
        if (e < 0 || d == b || d == c) continue;
        const int g1 = T[b][d], g2 = T[c][e];
        if (g1 >= 0 && g1 == g2) return 1;
    }
    return 0;
}

static void bitset(const int perm[V], u64 out[WORDS]) {
    memset(out, 0, sizeof(u64) * WORDS);
    for (int i = 0; i < nb; ++i) {
        const int t = tri[perm[blocks[i][0]]][perm[blocks[i][1]]][perm[blocks[i][2]]];
        out[t >> 6] |= 1ULL << (t & 63);
    }
}
static int compare(const u64 x[WORDS], const u64 y[WORDS]) {
    for (int w = 0; w < WORDS; ++w)
        if (x[w] != y[w]) return x[w] < y[w] ? -1 : 1;
    return 0;
}

/* Structure of the diagonal (p, q) in the current complete design: the
   alternating cycles of Mp and Mq, each listed starting with an Mp edge.
   Returns the type (0 = {6}, 1 = {3,3}), or -1 for anything else. */
static int diagonal(const int p, const int q, int *x, int cyc[2][12], int len[2]) {
    *x = T[p][q];
    int seen[V] = {0};
    seen[0] = seen[1] = seen[2] = seen[3] = seen[*x] = 1;
    int nc = 0;
    for (int s = 0; s < V; ++s) {
        if (seen[s]) continue;
        if (nc == 2) return -1;
        int u = s, n = 0;
        do {
            const int w = T[p][u];
            cyc[nc][n++] = u; cyc[nc][n++] = w;
            seen[u] = seen[w] = 1;
            u = T[q][w];
        } while (u != s);
        len[nc++] = n;
    }
    if (nc == 1 && len[0] == 12) return 0;
    if (nc == 2 && len[0] == 6 && len[1] == 6) return 1;
    return -1;
}

static u64 me[WORDS];
static int n_maps, n_fix, is_least;

/* Try one map; returns 0 to stop early (a smaller image was found). */
static int try_map(const int perm[V]) {
    u64 img[WORDS];
    bitset(perm, img);
    ++n_maps;
    const int c = compare(img, me);
    if (c < 0) { is_least = 0; return 0; }
    if (c == 0) ++n_fix;
    return 1;
}

/* Enumerate the maps sending diagonal (p,q) to (0,2) and (r,s) to (1,3). */
static int maps_for(const int p, const int q, const int r, const int s) {
    int x, cyc[2][12], len[2], perm[V];
    const int type = diagonal(p, q, &x, cyc, len);
    perm[p] = 0; perm[q] = 2; perm[r] = 1; perm[s] = 3; perm[x] = 4;
    if (type == 0) {
        for (int st = 0; st < 12; st += 2)
            for (int dir = 0; dir < 2; ++dir) {
                /* Walk the cycle starting with an Mp edge.  dir = 0 starts at
                   cyc[st] and walks forward; dir = 1 starts at cyc[st+1] and
                   walks backward (also beginning with an Mp edge). */
                for (int k = 0; k < 12; ++k) {
                    const int idx = dir == 0 ? (st + k) % 12 : (st + 1 - k + 12) % 12;
                    perm[cyc[0][idx]] = 5 + k;
                }
                if (!try_map(perm)) return 0;
            }
    } else {
        for (int first = 0; first < 2; ++first)
            for (int s1 = 0; s1 < 6; s1 += 2)
                for (int d1 = 0; d1 < 2; ++d1)
                    for (int s2 = 0; s2 < 6; s2 += 2)
                        for (int d2 = 0; d2 < 2; ++d2) {
                            const int *c1 = cyc[first], *c2 = cyc[1 - first];
                            for (int k = 0; k < 6; ++k) {
                                perm[c1[d1 == 0 ? (s1 + k) % 6 : (s1 + 1 - k + 6) % 6]] = 5 + k;
                                perm[c2[d2 == 0 ? (s2 + k) % 6 : (s2 + 1 - k + 6) % 6]] = 11 + k;
                            }
                            if (!try_map(perm)) return 0;
                        }
    }
    return 1;
}

static void complete() {
    int xa, xb, ca[2][12], cb[2][12], la[2], lb[2];
    const int ta = diagonal(0, 2, &xa, ca, la);
    const int tb = diagonal(1, 3, &xb, cb, lb);
    if (ta != fixed_type || tb < 0) {
        fprintf(stderr, "unexpected diagonal types %d %d\n", ta, tb);
        exit(2);
    }
    if (fixed_type == 0 && tb == 1) { ++skipped; return; }
    ++sols;
    int id[V];
    for (int i = 0; i < V; ++i) id[i] = i;
    bitset(id, me);
    n_maps = n_fix = 0; is_least = 1;
    /* (p, q) is sent to (0, 2) and (r, s) to (1, 3). */
    const int dirs[8][4] = {{0, 2, 1, 3}, {0, 2, 3, 1}, {2, 0, 1, 3}, {2, 0, 3, 1},
                            {1, 3, 0, 2}, {1, 3, 2, 0}, {3, 1, 0, 2}, {3, 1, 2, 0}};
    const int n_dirs = tb == fixed_type ? 8 : 4;
    for (int o = 0; o < n_dirs && is_least; ++o)
        maps_for(dirs[o][0], dirs[o][1], dirs[o][2], dirs[o][3]);
    if (!is_least) return;
    ++classes; ++autcount[n_fix]; ++by_bd[tb];
    burnside += n_maps / n_fix;
    if (print) {
        printf("bd %d aut %d:", tb, n_fix);
        for (int i = 0; i < nb; ++i)
            printf(" %c%c%c", "0123456789abcdefg"[blocks[i][0]], "0123456789abcdefg"[blocks[i][1]],
                   "0123456789abcdefg"[blocks[i][2]]);
        printf("\n");
    }
}

static int depth = 0;
static void search() {
    int best = 99, bu = -1, bv = -1, any = 0;
    for (int u = 0; u < V; ++u)
        for (int v = u + 1; v < V; ++v) {
            if (!avail[u][v]) continue;
            any = 1;
            int n = 0;
            for (int w = 0; w < V; ++w)
                if (avail[u][w] && avail[v][w]) ++n;
            if (n < best) { best = n; bu = u; bv = v; if (n == 0) return; }
        }
    if (!any) { complete(); return; }
    for (int w = 0; w < V; ++w) {
        if (!(avail[bu][w] && avail[bv][w])) continue;
        if (pasch(bu, bv, w)) continue;
        add(bu, bv, w);
        ++depth; search(); --depth;
        del(bu, bv, w);
        if (depth <= 1)
            fprintf(stderr, "depth %d pair %x,%x third %x done: %lld sols, %lld classes, %.0f s\n",
                    depth, bu, bv, w, sols, classes, (double) (clock() - t0) / CLOCKS_PER_SEC);
    }
}

int main(const int argc, char **argv) {
    char *end = nullptr;
    errno = 0;
    const long arg = argc >= 2 && argc <= 3 ? strtol(argv[1], &end, 10) : -1;
    if (errno || !end || end == argv[1] || *end || arg < 0 || arg > 1) {
        fprintf(stderr, "usage: %s type [print]\n  type 0: ac is {6}, 1: ac is {3,3}\n", argv[0]);
        return 1;
    }
    fixed_type = (int) arg; print = argc > 2;
    int n = 0;
    for (int a = 0; a < V; ++a)
        for (int b = a + 1; b < V; ++b)
            for (int c = b + 1; c < V; ++c)
                tri[a][b][c] = tri[a][c][b] = tri[b][a][c] = tri[b][c][a] = tri[c][a][b] = tri[c][b][a] = n++;
    for (int i = 0; i < V; ++i)
        for (int j = 0; j < V; ++j) { T[i][j] = -1; avail[i][j] = i != j; }
    /* leave: 0-1-2-3-0 */
    constexpr int leave[4][2] = {{0, 1}, {1, 2}, {2, 3}, {3, 0}};
    for (int i = 0; i < 4; ++i) avail[leave[i][0]][leave[i][1]] = avail[leave[i][1]][leave[i][0]] = 0;
    add(0, 2, 4);
    if (fixed_type == 0) {
        for (int k = 0; k < 6; ++k) {
            const int u = 5 + 2 * k, v = 6 + 2 * k, w = k < 5 ? 7 + 2 * k : 5;
            add(0, u, v);     /* Ma edge u v  */
            add(2, v, w);     /* Mc edge v w  */
        }
    } else {
        for (int h = 0; h < 2; ++h)
            for (int k = 0; k < 3; ++k) {
                const int base = 5 + 6 * h, u = base + 2 * k, v = u + 1, w = k < 2 ? u + 2 : base;
                add(0, u, v);
                add(2, v, w);
            }
    }
    t0 = clock();
    search();
    fprintf(stderr, "type %d DONE: %lld solutions (+%lld skipped), %lld classes (bd {6}: %lld, bd {3,3}: %lld), "
                    "sum maps/|Aut| = %lld, %.1f s\n|Aut| counts:",
            fixed_type, sols, skipped, classes, by_bd[0], by_bd[1], burnside,
            (double) (clock() - t0) / CLOCKS_PER_SEC);
    for (int a = 1; a < 577; ++a)
        if (autcount[a]) fprintf(stderr, " %d: %lld", a, autcount[a]);
    fprintf(stderr, "\n");
    return 0;
}
