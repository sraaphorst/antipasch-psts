/* Exact search for maximal anti-Pasch PSTS(16), b = 37.

   The leave of such a design is forced to be 6K2 + K1,3 (see README.md), so
   it is fixed once and for all. Labeling: matching pairs (2i, 2i+1) for
   i = 0..5, claw leaves 12, 13, 14, claw centre f = 15.  The 6 blocks through
   f form a perfect matching M on 0..11; together with the leave's matching it
   forms alternating cycles, and the cycle type picks one of four cases:

     case 0: {6}   case 1: {4,2}   case 2: {3,3}   case 3: {2,2,2}

   Each case fixes the leave and the blocks through f, then covers the
   remaining pairs exactly (always branching on the uncovered pair with the
   fewest candidate thirds), rejecting any block that completes a Pasch
   configuration.  Every isomorphism between two designs of one case lies in
   G = Stab(leave, M), so a design is kept only if its 560-bit triangle bitset
   is lexicographically least in its G-orbit; the number of g in G that fix it
   is |Aut|.

   Usage: ap16 case [print]
   With "print", each class is written to stdout as "aut N: abc def ...",
   blocks in hexadecimal.  Progress and a summary go to stderr. */
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

/* The number of points. */
static constexpr int V = 16;
static int T[V][V]; /* pair -> third point, -1 if uncovered */
static int avail[V][V]; /* 1 if the pair must still be covered */
static int blocks[40][3];
static int nb = 0;
static long long sols = 0;
static int print;
static FILE *out;

static const int M[4][6][2] = {
    {{1, 2}, {3, 4}, {5, 6}, {7, 8}, {9, 10}, {11, 0}},
    {{1, 2}, {3, 4}, {5, 6}, {7, 0}, {9, 10}, {11, 8}},
    {{1, 2}, {3, 4}, {5, 0}, {7, 8}, {9, 10}, {11, 6}},
    {{1, 2}, {3, 0}, {5, 6}, {7, 4}, {9, 10}, {11, 8}},
};

static void add(const int a, const int b, const int c) {
    T[a][b] = T[b][a] = c;
    T[a][c] = T[c][a] = b;
    T[b][c] = T[c][b] = a;
    avail[a][b] = avail[b][a] = avail[a][c] = avail[c][a] = avail[b][c] = avail[c][b] = 0;
    blocks[nb][0] = a;
    blocks[nb][1] = b;
    blocks[nb][2] = c;
    ++nb;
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
        const int g1 = T[b][d];
        const int g2 = T[c][e];
        if (g1 >= 0 && g1 == g2) return 1;
    }
    return 0;
}

static int depth = 0;
/* symmetry group G = Stab(leave, M) */
static int lm[12], mm[12]; /* leave mate, M mate on 0..11 */
static int G[4096][V], ng = 0;
static int tri[V][V][V], ntri = 0; /* triangle index */
static short img[4096][560]; /* triangle image under each g */
typedef unsigned long long u64;
static long long classes = 0, autcount[4097]; /* |Aut| <= |G| <= 2304 */
static int perm[12], used[12];

static void gen(const int i) {
    if (i == 12) {
        static const int s3[6][3] = {
            {12, 13, 14}, {12, 14, 13}, {13, 12, 14},
            {13, 14, 12}, {14, 12, 13}, {14, 13, 12},
        };
        for (int k = 0; k < 6; ++k) {
            for (int x = 0; x < 12; ++x) G[ng][x] = perm[x];
            for (int x = 0; x < 3; ++x) G[ng][12 + x] = s3[k][x];
            G[ng][15] = 15;
            ++ng;
        }
        return;
    }
    for (int y = 0; y < 12; ++y) {
        if (used[y]) continue;
        /* Mates already placed must map to mates (indices are always 0..11). */
        const int a = lm[i], b = mm[i];
        if (a >= 0 && a < i && perm[a] != lm[y]) continue;
        if (b >= 0 && b < i && perm[b] != mm[y]) continue;
        perm[i] = y;
        used[y] = 1;
        gen(i + 1);
        used[y] = 0;
    }
}

static void setup_group() {
    for (int a = 0; a < V; ++a)
        for (int b = a + 1; b < V; ++b)
            for (int c = b + 1; c < V; ++c) {
                tri[a][b][c] = tri[a][c][b] = tri[b][a][c] = tri[b][c][a] = tri[c][a][b] = tri[c][b][a] = ntri++;
            }
    gen(0);
    for (int g = 0; g < ng; ++g)
        for (int a = 0; a < V; ++a)
            for (int b = a + 1; b < V; ++b)
                for (int c = b + 1; c < V; ++c)
                    img[g][tri[a][b][c]] = tri[G[g][a]][G[g][b]][G[g][c]];
}

/* returns |Aut| if canonical (lexicographically least bitset in the orbit), else 0 */
static int canonical() {
    u64 me[9] = {0};
    int code[40];
    for (int i = 0; i < nb; ++i) {
        code[i] = tri[blocks[i][0]][blocks[i][1]][blocks[i][2]];
        me[code[i] >> 6] |= 1ULL << (code[i] & 63);
    }
    int aut = 0;
    for (int g = 0; g < ng; ++g) {
        u64 im[9] = {0};
        for (int i = 0; i < nb; ++i) {
           const int t = img[g][code[i]];
            im[t >> 6] |= 1ULL << (t & 63);
        }
        int cmp = 0;
        for (int w = 0; w < 9 && !cmp; ++w) if (im[w] != me[w]) cmp = im[w] < me[w] ? -1 : 1;
        if (cmp < 0) return 0;
        if (cmp == 0) ++aut;
    }
    return aut;
}

static clock_t t0;

static void search() {
    /* choose the uncovered pair with the fewest candidate triangles */
    int best = 99, bu = -1, bv = -1, any = 0;
    for (int u = 0; u < V; ++u)
        for (int v = u + 1; v < V; ++v) {
            if (!avail[u][v]) continue;
            any = 1;
            int n = 0;
            for (int w = 0; w < V; ++w)
                if (avail[u][w] && avail[v][w]) ++n;
            if (n < best) {
                best = n;
                bu = u;
                bv = v;
                if (n == 0) return;
            }
        }

    if (!any) {
        ++sols;
        const int aut = canonical();
        if (!aut) return;
        ++classes;
        ++autcount[aut];
        if (print) {
            fprintf(out, "aut %d: ", aut);
            for (int i = 0; i < nb; ++i)
                fprintf(out, "%x%x%x%c", blocks[i][0], blocks[i][1], blocks[i][2], i + 1 < nb ? ' ' : '\n');
        }
        return;
    }

    for (int w = 0; w < V; ++w) {
        if (!(avail[bu][w] && avail[bv][w])) continue;
        if (pasch(bu, bv, w)) continue;
        add(bu, bv, w);
        ++depth;
        search();
        --depth;
        del(bu, bv, w);
        if (depth <= 1)
            fprintf(stderr, "depth %d pair %x%x third %x done: %lld solutions, %lld classes, %.0f s\n", depth, bu, bv,
                    w, sols, classes,
                    (double) (clock() - t0) / CLOCKS_PER_SEC);
    }
}

int main(const int argc, char **argv) {
    char *end = nullptr;
    errno = 0;
    const long arg = argc >= 2 && argc <= 3 ? strtol(argv[1], &end, 10) : -1;
    if (errno || !end || end == argv[1] || *end || arg < 0 || arg > 3) {
        fprintf(stderr, "usage: %s case [print]\n"
                "  case 0: {6}, 1: {4,2}, 2: {3,3}, 3: {2,2,2}\n", argv[0]);
        return 1;
    }
    const int cs = (int) arg;
    print = argc > 2;
    out = stdout;
    for (int i = 0; i < V; ++i) for (int j = 0; j < V; ++j) {
        T[i][j] = -1;
        avail[i][j] = i != j;
    }
    /* leave: matching (2i,2i+1) and claw 15-12, 15-13, 15-14 */
    for (int i = 0; i < 6; ++i) avail[2 * i][2 * i + 1] = avail[2 * i + 1][2 * i] = 0;
    for (int l = 12; l < 15; ++l) avail[15][l] = avail[l][15] = 0;
    for (int i = 0; i < 6; ++i) {
        lm[2 * i] = 2 * i + 1;
        lm[2 * i + 1] = 2 * i;
    }
    for (int i = 0; i < 6; ++i) {
        mm[M[cs][i][0]] = M[cs][i][1];
        mm[M[cs][i][1]] = M[cs][i][0];
    }
    setup_group();
    fprintf(stderr, "case %d: |G| = %d\n", cs, ng);
    for (int i = 0; i < 6; ++i) add(M[cs][i][0], M[cs][i][1], 15);
    t0 = clock();
    search();
    fprintf(stderr, "case %d DONE: %lld solutions, %lld classes, %.1f s\n|Aut| counts:",
            cs, sols, classes, (double) (clock() - t0) / CLOCKS_PER_SEC);
    for (int a = 1; a <= 4096; ++a)
        if (autcount[a]) fprintf(stderr, " %d: %lld", a, autcount[a]);
    fprintf(stderr, "\n");
    return 0;
}
