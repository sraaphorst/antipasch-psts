/* Exact search for maximal anti-Pasch PSTS(18), b = 48.

   The leave is forced to be a perfect matching 9K2.  For a leave edge pq,
   the 8 blocks through p and the 8 through q form two disjoint perfect
   matchings Mp, Mq on the other 16 points; anti-Pasch forbids alternating
   4-cycles, so Mp + Mq has type

     type 0: {8}    type 1: {5,3}    type 2: {4,4}.

   "ap18 t" fixes the leave edge 01 with type t: points 2..17 carry the
   standard cycles, blocks {0,u,v} for M0 and {1,u,v} for M1 (16 blocks).
   The other 8 leave edges form a perfect matching L on 2..17, disjoint from
   M0 and M1.  Each L is taken up to the group G of the fixed structure (only
   the lexicographically least L in its G-orbit), and for each the remaining
   32 blocks are covered exactly.  Designs with a leave edge of type < t are
   skipped (they are found with a smaller t).

   Isomorph rejection: every relabelling that sends a type-t leave edge to 01
   and its cycles to the standard ones is enumerated.  Only images whose L is
   a G-orbit representative count.  The design is kept if its triangle bitset
   is the least such image; |Aut| is the number of relabellings fixing it.

   Usage: ap18 type [jobs job [print]]
          ap18 type count        (only count the L representatives)
   The L representatives are numbered; a run with "jobs job" does those with
   index % jobs == job. */
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static constexpr int V = 18;
static constexpr int B = 48;
static constexpr int WORDS = 13;   /* ceil(816 / 64) */
static constexpr int MAXG = 256;
static constexpr int MAXMAPS = 9 * MAXG;

typedef unsigned long long u64;

static int T[V][V];
static int avail[V][V];
static int blocks[B][3], nb = 0;
static int r_count[V];   /* blocks through each point */
static int leave_mate[V];
static long long pruned = 0;
static int tri[V][V][V];
static int fixed_type, print;
static long long sols = 0, skipped = 0, classes = 0, burnside = 0, autcount[MAXMAPS + 1];
static clock_t t0;

static void add(const int a, const int b, const int c) {
    T[a][b] = T[b][a] = c; T[a][c] = T[c][a] = b; T[b][c] = T[c][b] = a;
    avail[a][b] = avail[b][a] = avail[a][c] = avail[c][a] = avail[b][c] = avail[c][b] = 0;
    blocks[nb][0] = a; blocks[nb][1] = b; blocks[nb][2] = c; ++nb;
    ++r_count[a]; ++r_count[b]; ++r_count[c];
}
static void del(const int a, const int b, const int c) {
    T[a][b] = T[b][a] = T[a][c] = T[c][a] = T[b][c] = T[c][b] = -1;
    avail[a][b] = avail[b][a] = avail[a][c] = avail[c][a] = avail[b][c] = avail[c][b] = 1;
    --nb;
    --r_count[a]; --r_count[b]; --r_count[c];
}
static int pasch(const int a, const int b, const int c) {
    for (int d = 0; d < V; ++d) {
        const int e = T[a][d];
        if (e < 0 || d == b || d == c) continue;
        const int g1 = T[b][d], g2 = T[c][e];
        if (g1 >= 0 && g1 == g2) return 1;
    }
    return 0;
}

/* ---- cycle structure of a leave edge ---- */

/* Alternating cycles of Mp (mp[u] = p's partner of u) and Mq on the 16 points
   other than p, q, each starting with an Mp edge.  Returns the type, or -1. */
static int cycles_of(const int p, const int q, const int *mp, const int *mq, int cyc[2][16], int len[2]) {
    int seen[V] = {0};
    seen[p] = seen[q] = 1;
    int nc = 0;
    for (int s = 0; s < V; ++s) {
        if (seen[s]) continue;
        if (nc == 2) return -1;
        int u = s, n = 0;
        do {
            const int w = mp[u];
            cyc[nc][n++] = u; cyc[nc][n++] = w;
            seen[u] = seen[w] = 1;
            u = mq[w];
        } while (u != s);
        len[nc++] = n;
    }
    if (nc == 1 && len[0] == 16) return 0;
    if (nc == 2) {
        if (len[0] == 10 && len[1] == 6) return 1;
        if (len[0] == 6 && len[1] == 10) {   /* put the 10-cycle first */
            int tmp[16];
            memcpy(tmp, cyc[0], sizeof tmp); memcpy(cyc[0], cyc[1], sizeof tmp); memcpy(cyc[1], tmp, sizeof tmp);
            len[0] = 10; len[1] = 6;
            return 1;
        }
        if (len[0] == 8 && len[1] == 8) return 2;
    }
    return -1;
}

/* Read cycle c of length n from even position st, forwards (dir 0) or from
   st+1 backwards (dir 1); both begin with an Mp edge. */
static int at(const int *c, const int n, const int st, const int dir, const int k) {
    return c[dir == 0 ? (st + k) % n : (st + 1 - k + n) % n];
}

/* All relabellings sending p -> 0, q -> 1 and the cycles to the standard ones. */
static int relabellings(const int p, const int q, const int *mp, const int *mq, int out[][V]) {
    int cyc[2][16], len[2];
    const int type = cycles_of(p, q, mp, mq, cyc, len);
    int n = 0;
    int perm[V];
    perm[p] = 0; perm[q] = 1;
    if (type == 0) {
        for (int st = 0; st < 16; st += 2)
            for (int d = 0; d < 2; ++d) {
                for (int k = 0; k < 16; ++k) perm[at(cyc[0], 16, st, d, k)] = 2 + k;
                memcpy(out[n++], perm, sizeof perm);
            }
    } else if (type == 1) {
        for (int s1 = 0; s1 < 10; s1 += 2)
            for (int d1 = 0; d1 < 2; ++d1)
                for (int s2 = 0; s2 < 6; s2 += 2)
                    for (int d2 = 0; d2 < 2; ++d2) {
                        for (int k = 0; k < 10; ++k) perm[at(cyc[0], 10, s1, d1, k)] = 2 + k;
                        for (int k = 0; k < 6; ++k) perm[at(cyc[1], 6, s2, d2, k)] = 12 + k;
                        memcpy(out[n++], perm, sizeof perm);
                    }
    } else if (type == 2) {
        for (int f = 0; f < 2; ++f)
            for (int s1 = 0; s1 < 8; s1 += 2)
                for (int d1 = 0; d1 < 2; ++d1)
                    for (int s2 = 0; s2 < 8; s2 += 2)
                        for (int d2 = 0; d2 < 2; ++d2) {
                            for (int k = 0; k < 8; ++k) perm[at(cyc[f], 8, s1, d1, k)] = 2 + k;
                            for (int k = 0; k < 8; ++k) perm[at(cyc[1 - f], 8, s2, d2, k)] = 10 + k;
                            memcpy(out[n++], perm, sizeof perm);
                        }
    }
    return n;
}

/* ---- the fixed structure and its group ---- */

static int std_m0[V], std_m1[V];
static int G[MAXG][V], ng;

static void standard_structure(void) {
    /* cycle lengths, laid out consecutively on 2..17 */
    int base = 2;
    for (int c = 0; c < 2; ++c) {
        constexpr int lens[3][2] = {{16, 0}, {10, 6}, {8, 8}};
        const int n = lens[fixed_type][c];
        for (int k = 0; k < n; k += 2) {
            const int u = base + k, v = base + k + 1, w = base + (k + 2) % n;
            std_m0[u] = v; std_m0[v] = u;     /* M0 edge u v */
            std_m1[v] = w; std_m1[w] = v;     /* M1 edge v w */
        }
        base += n;
    }
    /* G: relabellings of the standard structure onto itself, in both
       orientations of the edge 01 (the second swaps the colours) */
    ng = relabellings(0, 1, std_m0, std_m1, G);
    ng += relabellings(1, 0, std_m1, std_m0, G + ng);
}

/* L as a partner array on 2..17, packed 4 bits per point (partner - 2). */
static u64 pack(const int *l) {
    u64 key = 0;
    for (int u = 2; u < V; ++u) key = key << 4 | (u64) (l[u] - 2);
    return key;
}
/* Is L the least in its G-orbit (as a packed key)? */
static int is_rep(const int *l) {
    const u64 me_key = pack(l);
    int img[V];
    for (int g = 0; g < ng; ++g) {
        for (int u = 2; u < V; ++u) img[G[g][u]] = G[g][l[u]];
        if (pack(img) < me_key) return 0;
    }
    return 1;
}

/* hash set of representatives */
static u64 *reps;
static long long nreps, rep_cap;
static u64 *hset;
static long long hcap;
static void hash_add(const u64 k) {
    long long i = (long long) ((k * 0x9E3779B97F4A7C15ULL) >> 20) & (hcap - 1);
    while (hset[i]) i = (i + 1) & (hcap - 1);
    hset[i] = k + 1;
}
static int hash_has(const u64 k) {
    long long i = (long long) ((k * 0x9E3779B97F4A7C15ULL) >> 20) & (hcap - 1);
    while (hset[i]) {
        if (hset[i] == k + 1) return 1;
        i = (i + 1) & (hcap - 1);
    }
    return 0;
}

static int lmate[V];
static void enum_L(void) {
    int u = 2;
    while (u < V && lmate[u] >= 0) ++u;
    if (u == V) {
        if (is_rep(lmate)) {
            if (nreps == rep_cap) { rep_cap = rep_cap ? 2 * rep_cap : 1024; reps = realloc(reps, rep_cap * sizeof *reps); }
            reps[nreps++] = pack(lmate);
        }
        return;
    }
    for (int v = u + 1; v < V; ++v) {
        if (lmate[v] >= 0 || std_m0[u] == v || std_m1[u] == v) continue;
        lmate[u] = v; lmate[v] = u;
        enum_L();
        lmate[u] = lmate[v] = -1;
    }
}

/* ---- complete designs ---- */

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

static int maps[2 * MAXG][V];

static void complete(void) {
    /* the leave and the type of each leave edge */
    int types[V];
    int mp[V][V];
    for (int p = 0; p < V; ++p)
        for (int u = 0; u < V; ++u) mp[p][u] = T[p][u];
    for (int p = 0; p < V; ++p) {
        const int q = leave_mate[p];
        if (p > q) continue;
        int cyc[2][16], len[2];
        types[p] = cycles_of(p, q, mp[p], mp[q], cyc, len);
        if (types[p] < 0) { fprintf(stderr, "bad type at %d%d\n", p, q); exit(2); }
        if (types[p] < fixed_type) { ++skipped; return; }
    }
    ++sols;
    int id[V];
    for (int i = 0; i < V; ++i) id[i] = i;
    u64 me[WORDS], img[WORDS];
    bitset(id, me);
    int n_maps = 0, n_fix = 0;
    for (int p = 0; p < V; ++p) {
        const int q = leave_mate[p];
        if (p > q || types[p] != fixed_type) continue;
        for (int o = 0; o < 2; ++o) {
            const int a = o ? q : p, b = o ? p : q;
            const int n = relabellings(a, b, mp[a], mp[b], maps);
            for (int m = 0; m < n; ++m) {
                /* image of L must be a representative */
                int l[V];
                for (int u = 0; u < V; ++u)
                    if (u != a && u != b) l[maps[m][u]] = maps[m][leave_mate[u]];
                if (!hash_has(pack(l))) continue;
                ++n_maps;
                bitset(maps[m], img);
                const int c = compare(img, me);
                if (c < 0) return;
                if (c == 0) ++n_fix;
            }
        }
    }
    ++classes; ++autcount[n_fix];
    burnside += n_maps / n_fix;
    if (print) {
        printf("aut %d:", n_fix);
        for (int i = 0; i < nb; ++i)
            printf(" %c%c%c", "0123456789abcdefgh"[blocks[i][0]], "0123456789abcdefgh"[blocks[i][1]],
                   "0123456789abcdefgh"[blocks[i][2]]);
        printf("\n");
    }
}

static void search(void) {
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
        /* Early pruning: once both ends of a leave edge have all 8 blocks,
           its type is known; a type below fixed_type means the design is
           found in the run for that type instead. */
        int prune = 0;
        if (fixed_type > 0) {
            const int pts[3] = {bu, bv, w};
            for (int i = 0; i < 3 && !prune; ++i) {
                const int p = pts[i], q = leave_mate[p];
                if (r_count[p] == 8 && r_count[q] == 8) {
                    int cyc[2][16], len[2];
                    if (cycles_of(p, q, T[p], T[q], cyc, len) < fixed_type) prune = 1;
                }
            }
        }
        if (prune) ++pruned; else search();
        del(bu, bv, w);
    }
}

static long parse(const char *s, const long lo, const long hi) {
    char *end = nullptr;
    errno = 0;
    const long v = strtol(s, &end, 10);
    if (errno || end == s || *end || v < lo || v > hi) return -1;
    return v;
}

int main(const int argc, char **argv) {
    const long t = argc >= 2 ? parse(argv[1], 0, 2) : -1;
    const int count_only = argc == 3 && strcmp(argv[2], "count") == 0;
    long jobs = 1, job = 0;
    if (argc >= 4) { jobs = parse(argv[2], 1, 1L << 30); job = parse(argv[3], 0, 1L << 30); }
    if (t < 0 || (argc == 3 && !count_only) || argc > 5 || jobs < 1 || job < 0 || job >= jobs) {
        fprintf(stderr, "usage: %s type [jobs job [print]]\n       %s type count\n"
                        "  type 0: {8}, 1: {5,3}, 2: {4,4}\n", argv[0], argv[0]);
        return 1;
    }
    fixed_type = (int) t; print = argc == 5;
    setvbuf(stdout, nullptr, _IOLBF, 0);   /* write each design at once */
    int n = 0;
    for (int a = 0; a < V; ++a)
        for (int b = a + 1; b < V; ++b)
            for (int c = b + 1; c < V; ++c)
                tri[a][b][c] = tri[a][c][b] = tri[b][a][c] = tri[b][c][a] = tri[c][a][b] = tri[c][b][a] = n++;
    standard_structure();
    for (int u = 0; u < V; ++u) lmate[u] = -1;
    lmate[0] = 1; lmate[1] = 0;
    t0 = clock();
    enum_L();
    fprintf(stderr, "type %d: |G| = %d, %lld L representatives (%.1f s)\n", fixed_type, ng, nreps,
            (double) (clock() - t0) / CLOCKS_PER_SEC);
    if (count_only) return 0;
    hcap = 1;
    while (hcap < 4 * nreps) hcap <<= 1;
    hset = calloc((size_t) hcap, sizeof *hset);
    for (long long i = 0; i < nreps; ++i) hash_add(reps[i]);

    long long done = 0;
    for (long long r = 0; r < nreps; ++r) {
        if (r % jobs != job) continue;
        /* unpack L */
        u64 key = reps[r];
        for (int u = V - 1; u >= 2; --u) { leave_mate[u] = (int) (key & 15) + 2; key >>= 4; }
        leave_mate[0] = 1; leave_mate[1] = 0;
        nb = 0;
        memset(r_count, 0, sizeof r_count);
        for (int i = 0; i < V; ++i)
            for (int j = 0; j < V; ++j) { T[i][j] = -1; avail[i][j] = i != j && leave_mate[i] != j; }
        for (int u = 2; u < V; ++u) {
            if (std_m0[u] > u) add(0, u, std_m0[u]);
            if (std_m1[u] > u) add(1, u, std_m1[u]);
        }
        search();
        ++done;
        if (done % 100 == 0)
            fprintf(stderr, "%lld reps done: %lld sols, %lld classes, %.0f s\n", done, sols, classes,
                    (double) (clock() - t0) / CLOCKS_PER_SEC);
    }
    fprintf(stderr, "type %d job %ld/%ld DONE: %lld reps, %lld solutions (+%lld skipped), %lld classes, "
                    "burnside %lld, %lld pruned, %.1f s\n|Aut| counts:",
            fixed_type, job, jobs, done, sols, skipped, classes, burnside, pruned, (double) (clock() - t0) / CLOCKS_PER_SEC);
    for (int a = 1; a <= MAXMAPS; ++a)
        if (autcount[a]) fprintf(stderr, " %d: %lld", a, autcount[a]);
    fprintf(stderr, "\n");
    return 0;
}
