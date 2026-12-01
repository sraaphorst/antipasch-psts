/* Build and check the catalogue of maximal anti-Pasch PSTS(18), b = 48.

     catalogue18 build t < sol_t<t>_j*.txt   > part_t.txt
     catalogue18 check   < ap18-catalogue.txt
     catalogue18 g6      < ap18-catalogue.txt | labelg -q | sort -u | wc -l

   build: turns the "aut N: abc ..." lines that "ap18 t jobs job print"
   writes into catalogue lines "case |Aut| mitres blocks", with case = t
   (0 = {8}, 1 = {5,3}, 2 = {4,4}) and each block and the block list sorted.

   check: re-derives everything it can from the block lists alone: each
   design is a PSTS(18) with 48 blocks, has no Pasch configuration, its leave
   is a perfect matching (9K2), its case is the least type over the 9 leave
   edges, and its mitre count is right.  It prints the totals.  Isomorphism
   and |Aut| are left to nauty (see g6).

   g6: writes the point-block incidence graph of each design in graph6
   (points 0..17, blocks 18..65).  Points have degree 8 and blocks degree 3,
   so graph isomorphisms are design isomorphisms and the graph's automorphism
   group is the design's. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static constexpr int V = 18;
static constexpr int B = 48;
static constexpr char DIGITS[] = "0123456789abcdefgh";

typedef struct { int case_, aut; long mitres; int blk[B][3]; } design;

static int digit(const char c) {
    const char *p = strchr(DIGITS, c);
    if (c == '\0' || !p) { fprintf(stderr, "bad point '%c'\n", c); exit(1); }
    return (int) (p - DIGITS);
}

static int cmp_int(const void *x, const void *y) { return *(const int *) x - *(const int *) y; }

static int cmp_block(const void *x, const void *y) {
    const int *a = x, *b = y;
    for (int i = 0; i < 3; ++i)
        if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
    return 0;
}

/* Reads 48 blocks "abc" from s; returns 0 on a malformed line. */
static int read_blocks(const char *s, int blk[B][3]) {
    for (int i = 0; i < B; ++i) {
        while (*s == ' ') ++s;
        for (int k = 0; k < 3; ++k) blk[i][k] = digit(*s++);
        if (*s != ' ' && *s != '\n' && *s != '\0') return 0;
        qsort(blk[i], 3, sizeof(int), cmp_int);
    }
    while (*s == ' ' || *s == '\n') ++s;
    if (*s) return 0;
    qsort(blk, B, sizeof(int[3]), cmp_block);
    return 1;
}

/* T[x][y] = third point of the block through x, y, or -1. Returns 0 if a
   block is degenerate or a pair is covered twice. */
static int third_table(int blk[B][3], int T[V][V]) {
    for (int x = 0; x < V; ++x)
        for (int y = 0; y < V; ++y) T[x][y] = -1;
    for (int i = 0; i < B; ++i) {
        const int a = blk[i][0], b = blk[i][1], c = blk[i][2];
        if (a == b || b == c) return 0;
        if (T[a][b] >= 0 || T[a][c] >= 0 || T[b][c] >= 0) return 0;
        T[a][b] = T[b][a] = c; T[a][c] = T[c][a] = b; T[b][c] = T[c][b] = a;
    }
    return 1;
}

static long count_mitres(int blk[B][3], int T[V][V]) {
    long mitres = 0;
    for (int a = 0; a < V; ++a) {
        int th[V][2], n = 0;
        for (int i = 0; i < B; ++i)
            for (int k = 0; k < 3; ++k)
                if (blk[i][k] == a) {
                    th[n][0] = blk[i][(k + 1) % 3];
                    th[n][1] = blk[i][(k + 2) % 3];
                    ++n;
                }
        for (int p = 0; p < n; ++p)
            for (int q = p + 1; q < n; ++q)
                for (int r = q + 1; r < n; ++r)
                    for (int y = 0; y < 2; ++y)
                        for (int z = 0; z < 2; ++z)
                            if (T[th[p][0]][th[q][y]] == th[r][z] && T[th[p][1]][th[q][1 - y]] == th[r][1 - z])
                                ++mitres;
    }
    return mitres;
}

/* A Pasch configuration: blocks xyz, xde, ydg, zeg. */
static int has_pasch(int blk[B][3], int T[V][V]) {
    for (int i = 0; i < B; ++i)
        for (int r = 0; r < 3; ++r) {
            const int x = blk[i][r], y = blk[i][(r + 1) % 3], z = blk[i][(r + 2) % 3];
            for (int d = 0; d < V; ++d) {
                const int e = T[x][d];
                if (e < 0 || d == y || d == z) continue;
                const int g = T[y][d];
                if (g >= 0 && g == T[z][e]) return 1;
            }
        }
    return 0;
}

/* Type of the leave edge pq: the alternating cycles of the matchings that
   the blocks through p and through q form on the other 16 points.
   0 = one 16-cycle {8}, 1 = {5,3}, 2 = {4,4}, -1 = anything else. */
static int edge_type(const int p, const int q, int T[V][V]) {
    int seen[V] = {0}, lens[V], nc = 0;
    seen[p] = seen[q] = 1;
    for (int s = 0; s < V; ++s) {
        if (seen[s]) continue;
        int u = s, n = 0;
        do {
            const int w = T[p][u];
            if (w < 0 || seen[w]) return -1;
            seen[u] = seen[w] = 1;
            n += 2;
            u = T[q][w];
            if (u < 0) return -1;
        } while (u != s);
        lens[nc++] = n / 2;
    }
    qsort(lens, nc, sizeof(int), cmp_int);
    if (nc == 1 && lens[0] == 8) return 0;
    if (nc == 2 && lens[0] == 3 && lens[1] == 5) return 1;
    if (nc == 2 && lens[0] == 4 && lens[1] == 4) return 2;
    return -1;
}

static void print_design(const design *d) {
    printf("%d %d %ld", d->case_, d->aut, d->mitres);
    for (int i = 0; i < B; ++i)
        printf(" %c%c%c", DIGITS[d->blk[i][0]], DIGITS[d->blk[i][1]], DIGITS[d->blk[i][2]]);
    printf("\n");
}

static char line[1 << 12];

static int build(const int t) {
    design d = {.case_ = t};
    int T[V][V];
    while (fgets(line, sizeof line, stdin)) {
        if (strncmp(line, "aut ", 4) != 0) continue;
        char *colon = strchr(line, ':');
        if (!colon || sscanf(line, "aut %d", &d.aut) != 1 || !read_blocks(colon + 1, d.blk) ||
            !third_table(d.blk, T)) {
            fprintf(stderr, "malformed line: %s", line);
            return 1;
        }
        d.mitres = count_mitres(d.blk, T);
        print_design(&d);
    }
    return 0;
}

static int check(void) {
    long classes = 0, cases[3] = {0}, line_no = 0, mitre_min = -1, mitre_max = -1;
    long auts[1000] = {0};
    design d;
    int T[V][V];
    while (fgets(line, sizeof line, stdin)) {
        ++line_no;
        if (line[0] == '#') continue;
        int off = 0;
        if (sscanf(line, "%d %d %ld %n", &d.case_, &d.aut, &d.mitres, &off) != 3 || d.case_ < 0 ||
            d.case_ > 2 || d.aut < 1 || d.aut >= 1000 || !read_blocks(line + off, d.blk)) {
            fprintf(stderr, "line %ld: malformed\n", line_no);
            return 1;
        }
        if (!third_table(d.blk, T)) { fprintf(stderr, "line %ld: not a partial STS\n", line_no); return 1; }
        int mate[V], leave_edges = 0, ok = 1;
        for (int x = 0; x < V; ++x) {
            mate[x] = -1;
            for (int y = 0; y < V; ++y)
                if (y != x && T[x][y] < 0) {
                    if (mate[x] >= 0) ok = 0;
                    mate[x] = y;
                    if (x < y) ++leave_edges;
                }
            if (mate[x] < 0) ok = 0;
        }
        if (!ok || leave_edges != 9) { fprintf(stderr, "line %ld: leave is not 9K2\n", line_no); return 1; }
        if (has_pasch(d.blk, T)) { fprintf(stderr, "line %ld: Pasch configuration\n", line_no); return 1; }
        int least = 3;
        for (int x = 0; x < V; ++x) {
            if (x > mate[x]) continue;
            const int t = edge_type(x, mate[x], T);
            if (t < 0) { fprintf(stderr, "line %ld: bad cycle type at %d%d\n", line_no, x, mate[x]); return 1; }
            if (t < least) least = t;
        }
        if (least != d.case_) { fprintf(stderr, "line %ld: case %d, found %d\n", line_no, d.case_, least); return 1; }
        if (count_mitres(d.blk, T) != d.mitres) { fprintf(stderr, "line %ld: wrong mitre count\n", line_no); return 1; }
        ++classes; ++cases[d.case_]; ++auts[d.aut];
        if (mitre_min < 0 || d.mitres < mitre_min) mitre_min = d.mitres;
        if (d.mitres > mitre_max) mitre_max = d.mitres;
    }
    printf("classes: %ld ({8}: %ld, {5,3}: %ld, {4,4}: %ld)\n|Aut| counts:", classes, cases[0], cases[1], cases[2]);
    for (int a = 1; a < 1000; ++a)
        if (auts[a]) printf(" %d: %ld", a, auts[a]);
    printf("\nmitres: %ld to %ld\nall designs are anti-Pasch PSTS(18) with leave 9K2; cases and mitres agree\n",
           mitre_min, mitre_max);
    return 0;
}

static int g6(void) {
    constexpr int n = V + B;
    unsigned char adj[V + B][V + B];
    design d;
    long line_no = 0;
    while (fgets(line, sizeof line, stdin)) {
        ++line_no;
        if (line[0] == '#') continue;
        int off = 0;
        if (sscanf(line, "%d %d %ld %n", &d.case_, &d.aut, &d.mitres, &off) != 3 || !read_blocks(line + off, d.blk)) {
            fprintf(stderr, "line %ld: malformed\n", line_no);
            return 1;
        }
        memset(adj, 0, sizeof adj);
        for (int i = 0; i < B; ++i)
            for (int k = 0; k < 3; ++k) adj[d.blk[i][k]][V + i] = adj[V + i][d.blk[i][k]] = 1;
        /* graph6: n > 62, so '~' then n in three 6-bit groups; then the upper
           triangle column by column, 6 bits per character, plus 63. */
        putchar(126); putchar(63 + ((n >> 12) & 63)); putchar(63 + ((n >> 6) & 63)); putchar(63 + (n & 63));
        int acc = 0, bits = 0;
        for (int j = 1; j < n; ++j)
            for (int i = 0; i < j; ++i) {
                acc = acc << 1 | adj[i][j];
                if (++bits == 6) { putchar(63 + acc); acc = bits = 0; }
            }
        if (bits) putchar(63 + (acc << (6 - bits)));
        putchar('\n');
    }
    return 0;
}

int main(const int argc, char **argv) {
    if (argc == 3 && strcmp(argv[1], "build") == 0 && strlen(argv[2]) == 1 && argv[2][0] >= '0' && argv[2][0] <= '2')
        return build(argv[2][0] - '0');
    if (argc == 2 && strcmp(argv[1], "check") == 0) return check();
    if (argc == 2 && strcmp(argv[1], "g6") == 0) return g6();
    fprintf(stderr, "usage: %s build t < sols | %s check < catalogue | %s g6 < catalogue\n", argv[0], argv[0], argv[0]);
    return 1;
}
