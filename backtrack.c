#include <stdio.h>
#include <stdlib.h>

#ifdef ASSERTIONS
#include <assert.h>
#endif

#include <string.h>

#include "common.h"
#include "lexicographic.h"
#include "canonicity.h"
#include "matrix.h"

#ifdef STATS
#include "stats.h"
#endif

#include "backtrack.h"

/* static structures */

/* incidence matrix */
static struct incidence_matrix imatrix;

/* matrix of "cells" as described by Paul Denny's master thesis - using
   a matrix as opposed to a vector simplifies backtracking on points */
static int **cells;

/* matrix of "cell contents", to speed up computation */
static int **cell_contents;

/* number of 1s per row, for backtracking */
static int *ones_per_row;

/* NOTE: In both the triples and pairs arrays, when a triple or a pair is added to
   a design by adding point p, then p+1 is stored at the index of the triple and
   at the index of the pair. This is because if we did not add the 1, anything
   created by adding point 0 (this is theoretically impossible, but still should
   be taken into consideration) would result in a 0 in the array. This is the
   same as saying that the point / triple is not in our design. */

/* array indexed by lex number of triples in order to store status information about them */
static int *triples;
static int triple_size;

/* number of points */
static int p;

/* max number of 1s per row */
static int max_rank;

/* max number of blocks */
static int max_blocks;

/* upper and lower bounds on r and b */
static struct bounds *bnds;

/* keeps track of the total number of 1s in the matrix */
static int num_ones;

/* static method declarations */
static int remove_point(int);
static int add_point(int);
static int calculate_cells(int);
static int lex_compare(int, int);
static int is_complete(void);
static int row_backtrack(int);

/* temporary pairs array to use during backtracking on a row
   to determine which pairs are in the matrix for this row */
static int *tpairs;

/* NOTE: the reason that the following methods only involve points not in
   the columns is because they are used during row backtracking, and hence
   the points have not yet been recorded in the point vectors */

/* this method, given a column, for a point not in the column, checks to see
   if adding the point to the column will violate the pair
   constraint of PSTS - returns TRUE if a duplicate pair would be formed */
static int pair_duplicate(int);

/* this method, given a column, for a point not in the column, records all
   the pairs that would be formed by placing this point in the column */
static void pair_record(int);

/* this method, given a column, for a point not in the column, removes all
   the pairs that would be formed by placing this point in the column */
static void pair_remove(int);

/* this method, given a column and a point, determines if adding the point
   to the column will form a Pasch */
static int forms_pasch(int, int);

/* this method converts a block to a lex numbering - an upper bound for
   the number of points to be considered can be passed in as the int
   parameter */
static int block_to_lex(point_bits_t, int);

int set_default_bounds(struct bounds *b, const int points) {
    /* special cases */
    switch (points) {
        case 6:
        case 7:
        case 12:
        case 13:
            b->lor = 1;
            b->upr = (points - 1) / 2;
            b->lob = 1;
            b->upb = (int) ((double) ((points - 1) / 2) * (points / 3.0));
            return TRUE;
        default: ;
    }

    /* now we handle regular cases */
    switch (points % 6) {
        case 1:
        case 3:
        case 6:
            b->lob = b->upb = (points * points - points) / 6;
            break;
        case 0:
        case 2:
            b->lob = b->upb = (points * points - 2 * points) / 6;
            break;
        case 4:
            b->lob = (points - 1) * (points - 2) / 6;
            b->upb = (points * points - 2 * points - 2) / 6;
            break;
        case 5:
            b->lob = (points - 2) * (points - 3) / 6;
            b->upb = (points * points - points - 8) / 6;
        default: ;
    }

    /* set r */
    switch (points % 6) {
        case 1:
        case 3:
            b->lor = b->upr = (points - 1) / 2;
            break;
        case 0:
        case 2:
            b->lor = b->upr = (points - 2) / 2;
            break;
        case 4:
        case 5:
            b->lor = 1;
            b->upr = (points - 1) / 2;
        default: ;
    }

    return TRUE;
}


int init_backtrack(const int ps, struct bounds *b) {
    int i, j;

    /* initialize int values */
    p = ps;
    imatrix.maxb = max_blocks = (int) ((double) p / 2 * (p / 3.0));
    imatrix.b = 0;
    max_rank = (p - 1) / 2;
    triple_size = p * (p - 1) * (p - 2) / 6;
    num_ones = 0;

    /* set the bounds */
    bnds = b;

    /* initialize for emergency cleanup */
    imatrix.cols = 0;
    cells = 0;
    cell_contents = 0;
    ones_per_row = 0;
    triples = 0;
    tpairs = 0;

    /* initialize the canonicity library */
    if (!init_canonicity(p)) {
        cleanup_backtrack();
        return FALSE;
    }

    /* now try to create everything */
    if (!((imatrix.cols = calloc(max_blocks, sizeof(struct incidence_col))))) {
        cleanup_backtrack();
        return FALSE;
    }

    if (!((cells = matrix_2d(p + 1, max_blocks + 1)))) {
        cleanup_backtrack();
        return FALSE;
    }

    if (!((cell_contents = matrix_2d(p, max_blocks)))) {
        cleanup_backtrack();
        return FALSE;
    }

    if (!((ones_per_row = calloc(p, sizeof(int))))) {
        cleanup_backtrack();
        return FALSE;
    }

    if (!((triples = calloc(triple_size, sizeof(int))))) {
        cleanup_backtrack();
        return FALSE;
    }

    if (!((tpairs = calloc(p, sizeof(int))))) {
        cleanup_backtrack();
        return FALSE;
    }

    /* set up the incidence matrix */
    for (i = 0; i < max_blocks; ++i) {
        imatrix.cols[i].v = 0;
        imatrix.cols[i].c = 0;
        for (j = 0; j < 3; ++j)
            imatrix.cols[i].n[j] = -1;
    }

    /* set up the initial cell */
    calculate_cells(0);

    /* set up the cell contents to be initially empty */
    for (i = 0; i < p; ++i)
        for (j = 0; j < max_blocks; ++j)
            cell_contents[i][j] = 0;

    for (i = 0; i < max_rank; ++i)
        ones_per_row[i] = 0;

    /* set up the triples status */
    for (i = 0; i < triple_size; ++i)
        triples[i] = 0;

    /* all initialized */
    return TRUE;
}

void cleanup_backtrack(void) {
    /* free the canonicity lib */
    cleanup_canonicity();

    /* dealloc all the memory */
    if (imatrix.cols)
        free(imatrix.cols);
    if (cells)
        matrix_free_2d(cells, p + 1, max_blocks + 1);
    if (cell_contents)
        matrix_free_2d(cell_contents, p, max_blocks);
    if (ones_per_row)
        free(ones_per_row);
    if (triples)
        free(triples);
    if (tpairs)
        free(tpairs);
    imatrix.cols = NULL;
    cells = NULL;
    cell_contents = NULL;
    ones_per_row = NULL;
    triples = NULL;
    tpairs = NULL;
}

/* ---------------------------------------------------------------------------
   Knuth's random-probe estimator (Math. Comp. 29 (1975) 121-136).

   APPSTS_PROBE="seed,probes" replaces the exhaustive search by `probes` random
   root-to-leaf walks through exactly the same search tree. At each node all
   accepted children (lex order, completeness, canonicity) are enumerated, one
   is chosen uniformly, and the branching factors are multiplied. The means of
   the per-probe estimates are unbiased for the number of nodes per level, the
   number of complete designs, and the CPU time of the full search.
   --------------------------------------------------------------------------- */
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <time.h>

/* Parse one unsigned base-10 number at *cursor, which must be followed by
   the character stop ('\0' for the end of the string). On success, store it,
   move *cursor past stop and return TRUE. Signs, empty fields, trailing text
   and overflow are rejected (atol and sscanf cannot report any of these). */
static bool parse_field(const char **cursor, const char stop, unsigned long long *value) {
    const char *s = *cursor;
    char *end;
    if (*s < '0' || *s > '9')
        return FALSE;
    errno = 0;
    const unsigned long long number = strtoull(s, &end, 10);
    if (errno == ERANGE || *end != stop)
        return FALSE;
    *value = number;
    *cursor = stop ? end + 1 : end;
    return TRUE;
}

/* Parse a non-negative long, followed by stop. */
static bool parse_long_field(const char **cursor, const char stop, long *value) {
    unsigned long long number;
    if (!parse_field(cursor, stop, &number) || number > LONG_MAX)
        return FALSE;
    *value = (long) number;
    return TRUE;
}

/* Parse a non-negative int, followed by stop. */
static bool parse_int_field(const char **cursor, const char stop, int *value) {
    unsigned long long number;
    if (!parse_field(cursor, stop, &number) || number > INT_MAX)
        return FALSE;
    *value = (int) number;
    return TRUE;
}

static unsigned long long probe_rng;

static unsigned long long probe_next(void) {
    /* xorshift64* */
    probe_rng ^= probe_rng >> 12;
    probe_rng ^= probe_rng << 25;
    probe_rng ^= probe_rng >> 27;
    return probe_rng * 2685821657736338717ULL;
}

/* Enumerate the accepted children of the current node at row `point`.
   target < 0: count them all and leave the row empty; returns FALSE.
   target >= 0: stop at the child with that index, leaving it added; returns TRUE. */
static int probe_children(const int point, const int *cancheck, const long target, long *count) {
    long automsize = 1;
    calculate_cells(point);
    memset(cell_contents[point], 0, sizeof(int) * max_blocks);
    ones_per_row[point] = 0;
    *count = 0;

    while (1) {
        remove_point(point);
        int dir = row_backtrack(point);
        if (ones_per_row[0] < 3 * bnds->lob / p)
            dir = 0;
        if (num_ones + ones_per_row[point] * (p - point) < 3 * bnds->lob)
            dir = 0;
        if (!dir)
            return FALSE;

        add_point(point);
        int flg = !point || lex_compare(point, point - 1) <= 0;
        if (flg && point == p - 1)
            flg &= is_complete();
        if (flg && cancheck[point])
            flg &= is_canonical(point + 1, &imatrix, cells, ones_per_row, &automsize);
        if (flg && point == p - 1 && imatrix.b < bnds->lob)
            flg = 0;

        if (flg) {
            if (*count == target)
                return TRUE;
            ++*count;
        }
    }
}

static int knuth_probe(const int *cancheck, const char *spec) {
    unsigned long long seed = 1;
    long probes = 1000;
    /* "seed" alone keeps the default number of probes. */
    const char *cursor = spec;
    const bool ok = strchr(spec, ',')
        ? parse_field(&cursor, ',', &seed) && parse_long_field(&cursor, '\0', &probes)
        : parse_field(&cursor, '\0', &seed);
    if (!ok || probes < 1) {
        fprintf(stderr, "APPSTS_PROBE must be \"seed,probes\" with probes >= 1, got \"%s\"\n", spec);
        return FALSE;
    }
    probe_rng = seed ? seed : 88172645463325252ULL;

    const int points = p;
    struct bounds *b = bnds;
    double *level = calloc((size_t) points + 1, sizeof(double));
    if (!level)
        return FALSE;

    double sum_nodes = 0, sq_nodes = 0, sum_designs = 0, sq_designs = 0, sum_cpu = 0, sq_cpu = 0;
    long reached = 0;
    const clock_t wall0 = clock();

    for (long k = 1; k <= probes; ++k) {
        cleanup_backtrack();
        if (!init_backtrack(points, b)) {
            free(level);
            return FALSE;
        }

        double w = 1.0, nodes = 1.0, designs = 0.0, cpu = 0.0;
        for (int point = 0; point < points; ++point) {
            long c, dummy;
            const clock_t t0 = clock();
            probe_children(point, cancheck, -1, &c);
            cpu += w * (double) (clock() - t0) / CLOCKS_PER_SEC;
            if (getenv("APPSTS_PROBE_DEBUG") && k <= 5)
                fprintf(stderr, "probe %ld row %d: %ld children\n", k, point, c);
            if (c == 0)
                break;
            w *= (double) c;
            nodes += w;
            level[point + 1] += w;
            const long r = (long) (probe_next() % (unsigned long long) c);
            probe_children(point, cancheck, r, &dummy);
            if (point == points - 1) {
                designs = w;
                ++reached;
            }
        }

        sum_nodes += nodes;     sq_nodes += nodes * nodes;
        sum_designs += designs; sq_designs += designs * designs;
        sum_cpu += cpu;         sq_cpu += cpu * cpu;

        if (k % 100 == 0 || k == probes) {
            const double n = (double) k;
#define SE(s, q) sqrt(fmax(0.0, (q) / n - ((s) / n) * ((s) / n)) / n)
            printf("probes %ld (%.0f s): nodes %.4g +- %.2g, designs %.4g +- %.2g, "
                   "CPU %.4g h +- %.2g, leaves reached %ld\n",
                   k, (double) (clock() - wall0) / CLOCKS_PER_SEC,
                   sum_nodes / n, SE(sum_nodes, sq_nodes),
                   sum_designs / n, SE(sum_designs, sq_designs),
                   sum_cpu / n / 3600, SE(sum_cpu, sq_cpu) / 3600, reached);
#undef SE
        }
    }

    printf("\nEstimated nodes per row:\n");
    for (int i = 1; i <= points; ++i)
        printf("  row %2d: %.4g\n", i - 1, level[i] / (double) probes);
    free(level);
    return TRUE;
}

/* the main backtracking function - begins backtracking by adding point 0
   and then subsequently adding and removing points */
int backtrack(bool (*complete)(struct incidence_matrix *, long, void *),
#ifdef DEBUG
              void (*partial)(struct incidence_matrix *, void *),
#endif
              const int *cancheck,
              void *userdata) {
    int point = 0, old_point = -1;
    int split_row = 0, job = 0, jobs = 1;
    long unit = 0;
    const char *probe = getenv("APPSTS_PROBE");
    if (probe)
        return knuth_probe(cancheck, probe);
    const char *split = getenv("APPSTS_SPLIT");
    if (split) {
        /* A bad value is an error, not "no split": otherwise every job of a
           split run would silently search the whole tree. */
        const char *cursor = split;
        if (!parse_int_field(&cursor, ',', &split_row) || !parse_int_field(&cursor, ',', &job)
            || !parse_int_field(&cursor, '\0', &jobs)
            || split_row < 1 || split_row > p || jobs < 1 || job >= jobs) {
            fprintf(stderr, "APPSTS_SPLIT must be \"row,job,jobs\" with 1 <= row <= %d "
                            "and 0 <= job < jobs, got \"%s\"\n", p, split);
            return FALSE;
        }
    }
    /* APPSTS_START=N resumes a split job: units numbered below N are skipped.
       Each unit a job starts is reported on stderr as "unit N". */
    long start_unit = 0;
    const char *start = getenv("APPSTS_START");
    if (start && !parse_long_field(&start, '\0', &start_unit)) {
        fprintf(stderr, "APPSTS_START must be a unit number, got \"%s\"\n", start);
        return FALSE;
    }
    if (start_unit > 0 && split_row == 0) {
        fprintf(stderr, "APPSTS_START needs APPSTS_SPLIT\n");
        return FALSE;
    }

    long automsize = 1;

    while (point >= 0) {
        /* determine if we need to calculate the cell partition - save time
           by avoiding doing so if possible */
        if (point != old_point)
            calculate_cells(point);
        old_point = point;

        /* REMOVE ANY POINT DATA for this point */
        remove_point(point);

        /* create a new row configuration and determine if we were successful */
        int dir = row_backtrack(point);

        /* at this point, we can imply the special bound on r for the first row */
        if (ones_per_row[0] < 3 * bnds->lob / p)
            break;

        /* we can also immediately tell if this design will be able to be completed;
           we have a lower bound for b of bnds->lob. This means that we must have at least
           3*bnds->lob 1s in the matrix. since every row r+1 in imatrix has the same or less 1s
           than r, we can find an upper bound for the number of ones */
        if (num_ones + ones_per_row[point] * (p - point) < 3 * bnds->lob)
            dir = 0;

        /* if we succeed, we will tell the backtracking to add the next point */
        if (dir) {
            /* Point has been added: update the data structs appropriately.
               We now add the row information to the incidence matrix */
            add_point(point);

            /* we make sure that the row added was lexicographically smaller
           than the previous row - if it wasn't, we ignore this design.
           also, the design must be canonical! */
            /* report to the calling code that a new design has been created,
           if appropriate */
            int flg = !point || lex_compare(point, point - 1) <= 0;

            /* if this is a design with all points added, it must be complete */
            /* we have not yet incremented point, so we must compare to p-1 */
            if (flg && point == p - 1)
                flg &= is_complete();

            /* The design must be canonical. */
            /* Nothing ever gets rejected on the first three points. */
            if (flg && cancheck[point]) {
                const int flg2 = is_canonical(point + 1, &imatrix, cells, ones_per_row, &automsize);
                flg &= flg2;
            }

            /* Split the search into independent jobs: at split_row, number the
               canonical partial designs and keep only those with unit % jobs == job. */
            if (flg && split_row > 0 && point + 1 == split_row) {
                const long u = unit++;
                if (u < start_unit || (jobs > 1 && u % jobs != job))
                    flg = 0;
                else
                    fprintf(stderr, "unit %ld\n", u);
            }

            /* Now if the rows are in lex order, and the design is canonical,
               we can process further. */
            if (flg) {
                ++point;

                /* we process according to whether this is a complete
                   or partial design */
                if (point == p) {
                    /* we have already checked that this design is complete before checking
                       canonicity */
                    /* we will update the lower bound on b appropriately, and only
                       report designs that satisfy the conditions */
                    if (bnds->lob < imatrix.b)
                        bnds->lob = imatrix.b;

                    if (imatrix.b >= bnds->lob) {
#ifdef STATS
                        stats_record_complete();
#endif
                        if (complete && !complete(&imatrix, automsize, userdata))
                            return FALSE;
                    }
                } else {
                    /* this design does not contain all the points; hence it is
                       considered a partial design */
#ifdef STATS
                    stats_record_partial();
#endif

#ifdef DEBUG
                    if (partial)
                        partial(&imatrix, userdata);
#endif
                }

                /* as we move forward, we must reset the cell contents */
                /* this is required so that row_backtrack doesn't try to backtrack
                   on old data stored in a row */
                if (point < p) {
                    memset(cell_contents[point], 0, sizeof(int) * max_blocks);
                    ones_per_row[point] = 0;
                }
            }
        }
        /* if we failed, we will immediately resume backtracking */
        else {
            --point;
        }

        /* if we have tried to advance past the end, we automatically backtrack */
        if (point == p)
            --point;
    }

    return TRUE;
}

/* Given a point number, remove all data from the incidence matrix
   regarding the point */
static int remove_point(const int point) {
    int bound;
    int tmp, index;

    /* this may not be the most efficient way to do it, but it will
       work for now */
    for (int i = 0; !i || cells[point][i]; ++i) {
#ifdef ASSERTIONS
        assert(i <= max_blocks);
#endif

        /* get the index into the incidence matrix of the first column in the cell */
        index = i > 0 ? cells[point][i - 1] + 1 : 0;

        /* check if this cell contains anything */
        if (cell_contents[point][i] || gbit(imatrix.cols[index].v, point)) {
            /* if this column contains a complete triple, we must remove the triple */
            if (imatrix.cols[index].c == 3) {
                tmp = p_to_lex(imatrix.cols[index].n[0], imatrix.cols[index].n[1], imatrix.cols[index].n[2]);
#ifdef ASSERTIONS
                assert(tmp >= 0);
                assert(tmp < triple_size);
#endif
                triples[tmp] = 0;
                --(imatrix.b);
#ifdef ASSERTIONS
                assert(imatrix.b >= 0);
#endif
            }

            /* remove all data from the incidence matrix */
            bound = index + cell_contents[point][i];
            for (int j = index; j < bound; ++j) {
#ifdef ASSERTIONS
                assert(j < max_blocks);
#endif
                SBIT(imatrix.cols[j].v, point, 0);
                imatrix.cols[j].n[imatrix.cols[j].c - 1] = -1;
                --(imatrix.cols[j].c);

                /* record a 1 being removed from I */
                --num_ones;
            }
        }
    }

    return TRUE;
}

/* Given a point number, transfer the information from the cellcs
   array to the incidence matrix */
static int add_point(const int point) {
    int bound, lower_bound, index;
    int pp1, tmp;

    for (int i = 0; !i || cells[point][i]; ++i) {
#ifdef ASSERTIONS
        assert(i <= max_blocks);
#endif
        bound = cell_contents[point][i];
        lower_bound = i > 0 ? cells[point][i - 1] + 1 : 0;
        for (int j = 0; j < bound; ++j) {
            index = lower_bound + j;
#ifdef ASSERTIONS
            assert(index < max_blocks);
#endif
            /* set the bit in the bitmask */
            SBIT(imatrix.cols[index].v, point, 1);

            /* record a 1 being added to I */
            ++num_ones;

            /* add the point to the array */
            imatrix.cols[index].n[imatrix.cols[index].c] = point;
            ++(imatrix.cols[index].c);
#ifdef ASSERTIONS
            assert(imatrix.cols[index].c <= 3);
#endif

            pp1 = point + 1;
            /* if this adds a triple, we must record the triple */
            if (imatrix.cols[index].c == 3) {
                tmp = p_to_lex(imatrix.cols[index].n[0], imatrix.cols[index].n[1], point);
#ifdef ASSERTIONS
                assert(tmp >= 0);
                assert(tmp < triple_size);
#endif
                triples[tmp] = pp1;
                ++(imatrix.b);
#ifdef ASSERTIONS
                assert(imatrix.b <= imatrix.maxb);
#endif
            }
        }
    }

    return TRUE;
}

int calculate_cells(const int row) {
    int i, j;

#ifdef ASSERTIONS
    assert(row >= 0);
    assert(row < p + 1);
#endif

    /* special treatment for row 1 */
    if (row == 0) {
        /*    cells[0][0] = maxb-1; */
        cells[0][0] = bnds->upb - 1;
        cells[0][1] = 0;
        return TRUE;
    }

    /* now calculate using the i-1st row */
    for (i = 0, j = 0; !i || cells[row - 1][i]; ++i) {
#ifdef ASSERTIONS
        assert(j <= max_blocks);
#endif
        /* was cellcs[row-1][j] - this seems incorrect? i makes sense */
        cells[row][j] = (i > 0 ? cells[row - 1][i - 1] + 1 : 0) + cell_contents[row - 1][i] - 1;

        /* we do not add duplicates, which may occur as a result of this algorithm,
           and we do not add negative numbers, which may result in the first
           calculation */
        if ((!j || cells[row][j] > cells[row][j - 1]) && cells[row][j] >= 0) {
#ifdef ASSERTIONS
            if (j > 0)
                assert(cells[row][j] > cells[row][j - 1]);
#endif
            ++j;
        }

        if (!j || cells[row][j - 1] != cells[row - 1][i]) {
#ifdef ASSERTIONS
            assert(j <= max_blocks);
#endif
            cells[row][j] = cells[row - 1][i];
#ifdef ASSERTIONS
            if (j > 0)
                assert(cells[row][j] > cells[row][j - 1]);
#endif
            ++j;
        }
    }

    /* put the termination */
#ifdef ASSERTIONS
    assert(j <= max_blocks);
#endif
    cells[row][j] = 0;

    /* we have successfully partitioned */
    return TRUE;
}

/* compare two rows and determine which one is lexicographically smaller
   in our implementation, rows with less 1s are lexicographically smaller
   than rows with more 1s. hence 001000 is less than 111111.
*/
static int lex_compare(const int row1, const int row2) {
    int b1, b2;

#ifdef ASSERTIONS
    assert(row1 >= 0);
    assert(row2 >= 0);
    assert(row1 < p);
    assert(row2 < p);
#endif

    /* If one has more ones than the other, then we immediately know lex order. */
    if (ones_per_row[row1] != ones_per_row[row2])
        return ones_per_row[row1] > ones_per_row[row2] ? 1 : -1;

    /* Determine which one has a 1 earlier in the row - this one will be
       lexicographically smaller. */
    /* This could probably be optimized to not iterate all the way to max_blocks. */
    for (int i = 0; i < max_blocks; ++i) {
        b1 = gbit(imatrix.cols[i].v, row1);
        b2 = gbit(imatrix.cols[i].v, row2);
        if (b1 > b2)
            return 1;
        if (b2 > b1)
            return -1;
    }

    /* They are the same. */
    return 0;
}

/* is_complete checks to see if a design is complete - i.e. that it has
   3 1s in every block */
static int is_complete(void) {
    for (int i = 0; i < max_blocks; ++i) {
        if (imatrix.cols[i].c && imatrix.cols[i].c < 3)
            return FALSE;
        if (!imatrix.cols[i].c)
            return TRUE;
    }

    return TRUE;
}


int row_backtrack(const int row) {
    int bound;
    int index;
    int last_cell = -1;
    int ones_to_add;
    int cell_to_add = -1;
    int i;
    int total_ones;
    int *new_row = cell_contents[row];

#ifdef ASSERTIONS
    assert(row >= 0);
    assert(row < p);
#endif

    /* calculate the index of the last cell - it may be better to precalculate
       this later */
    bound = max_blocks + 1;
    for (i = 1; i < bound; ++i)
        if (cells[row][i] == 0) {
            last_cell = i - 1;
            break;
        }

    /* remove all pairs */
    memset(tpairs, 0, p * sizeof(int));

    /* We have 4 cases to consider before we start adding 1s. */
    /* If there are no 1s, we add the upper bound. */
    if (ones_per_row[row] == 0) {
        ones_to_add = row ? ones_per_row[row - 1] : bnds->upr;
        cell_to_add = 0;

        if (row) {
            int first_cell;
            /* We are adding the same number of 1s as the previous row, but the
           first 1 can come no earlier in the row configuration than the first 1
           in the previous row.

           If the first 1 in this row comes in the same column as the first 1 in the previous row
           (we try this first to cover all the possible lex configs), the second 1 in this row must
           come after the second 1 in the previous row.

           If it came earlier, this row will be lex invalid.

           If it came at the same position, the pair constraint would be violated (as the first 1
           comes in the same column as the 1 in the previous row). */

            /* Get the index of the column containing the first 1 in the previous row. */
            int first_col = -1;
            int tmp_cell = -1;
            for (i = 0; !i || cells[row - 1][i]; ++i)
                if (cell_contents[row - 1][i]) {
                    first_col = i ? cells[row - 1][i - 1] + 1 : 0;
                    tmp_cell = i;
                    break;
                }
#ifdef ASSERTIONS
            assert(first_col >= 0);
            assert(first_col < imatrix.maxb);
            assert(tmp_cell >= 0);
#endif

            /* Get the cell in this row that contains the column. */
            first_cell = -1;
            for (i = 0; !i || cells[row][i]; ++i)
                if (first_col <= cells[row][i]) {
                    first_cell = i;
                    break;
                }
#ifdef ASSERTIONS
            assert(first_cell >= 0);
#endif

            /* If this column contains a complete triple, the above strategy is useless. We simply
           start adding to the next cell. */
            if (imatrix.cols[first_col].c == 3)
                cell_to_add = first_cell + 1;

                /* If we are only trying to add one 1, then we simply proceed with this cell. */
            else if (ones_to_add == 1)
                cell_to_add = first_cell;

            /* Otherwise, we are adding multiple 1s, and can add one directly to the first column. */
            else {
                /* Add the 1 and record the pairs. */
                cell_contents[row][first_cell] = 1;
                pair_record(first_col);
                --ones_to_add;
                ++ones_per_row[row];

                /* Now we find the next column in the previous row that contains a 1.
                   If the cell we previously calculated contains more than one 1, this is trivial. */
                if (cell_contents[row - 1][tmp_cell] > 1)
                    cell_to_add = tmp_cell + 1;

                else {
                    int second_col = -1;
                    for (i = tmp_cell + 1; !i || cells[row - 1][i]; ++i)
                        if (cell_contents[row - 1][i]) {
                            second_col = i ? cells[row - 1][i - 1] + 1 : 0;
                            break;
                        }
#ifdef ASSERTIONS
                    assert(second_col >= 0);
                    assert(second_col < imatrix.maxb);
#endif

                    /* Find the cell in this row that contains the column we calculated */
                    cell_to_add = -1;
                    for (i = 0; !i || cells[row][i]; ++i)
                        if (second_col <= cells[row][i]) {
                            cell_to_add = i;
                            break;
                        }
#ifdef ASSERTIONS
                    assert(cell_to_add >= 0);
#endif
                }
            }
        }
    }

    /* if all the ones are in the last cell, then we remove all ones and
       indicate that we start over with one less */
    else if (new_row[last_cell] == ones_per_row[row]) {
        ones_to_add = ones_per_row[row] - 1;
        ones_per_row[row] = 0;
        new_row[last_cell] = 0;
        cell_to_add = 0;
    }

    /* There are some 1s in the last cell, which means that we need to
       remove them, and move the first 1 not in the last cell forward;
       else there are no 1s in the last cell, in which case, we move
       the last 1 forward by a cell. */
    else {
        ones_to_add = new_row[last_cell] + 1;
        new_row[last_cell] = 0;

        /* remove the previous one */
        for (i = last_cell - 1; i >= 0; --i) {
            if (new_row[i] > 0) {
                --new_row[i];
                cell_to_add = i + 1;
                break;
            }
        }

        /* Record pairs for the 1s already in place. */
        bound = cell_to_add - 1;
        for (i = 0; i < bound; ++i)
            if (cell_contents[row][i]) {
                index = i > 0 ? cells[row][i - 1] + 1 : 0;
                pair_record(index);
            }

        ones_per_row[row] -= ones_to_add;
#ifdef ASSERTIONS
        assert(cell_to_add > 0);
#endif
    }

    /* If we cannot accommodate the number of 1s that we are trying to add,
       we will try with one less, and thus we must loop here. */
    while (1) {
        /* Ensure that the number of 1s that we want to add is permitted. */
        total_ones = ones_to_add + ones_per_row[row];
        if (total_ones > bnds->upr || total_ones < bnds->lor)
            return FALSE;

        /* we add as many ones as possible to the cells in order */
        for (i = cell_to_add; i <= last_cell; ++i) {
            /* what we are doing here is finding a bound - this bound indicates
           the number of 1s that we can add to a cell - for instance, if our
           cells are partitioned as follows: 0 2 6 7
           then we can fit 6 - 2 = 4 elements in cell 3
           and we can fit 0 - (-1) = 1 elements in cell 1
            */
            bound = cells[row][i] - (i > 0 ? cells[row][i - 1] : -1);

            /* index in the incidence matrix of the first col in this cell */
            index = i > 0 ? cells[row][i - 1] + 1 : 0;

            /* we cannot add to complete cells */
            if (imatrix.cols[index].c == 3)
                continue;

            /* If there are already any 1s in the cell, then we can only add one 1
           to the cell: to add more would add the same pair twice. */
            if (imatrix.cols[index].c > 0 && ones_to_add > 0) {
                /* Make sure that adding a 1 here will not violate the PSTS pair constraint. */
                if (pair_duplicate(index))
                    continue;

                /* Make sure that adding a 1 here will not form a Pasch. */
                if (forms_pasch(index, row))
                    continue;

                new_row[i] = 1;
                ++ones_per_row[row];
                --ones_to_add;

                /* Record the pairs. */
                pair_record(index);

                continue;
            }

            /* As there are no 1s in the cell, we can add as many 1s as we want to this
           cell. If there are less 1s than the bound, we can add all 1s to this cell. */
            if (ones_to_add <= bound) {
                new_row[i] = ones_to_add;
                ones_per_row[row] += ones_to_add;
                ones_to_add = 0;
                break;
            }

            /* We cannot add all 1s to this cell, so we add as many as possible
           and try to add the rest in future loop iterations. */
            new_row[i] = bound;
            ones_per_row[row] += new_row[i];
            ones_to_add -= new_row[i];
        }

        /* Previously, if we couldn't add all 1s, we would just backtrack immediately
           on points; however, just because we cannot add all 1s as early as possible in
           the row does not mean that by shuffling 1s to the right that we cannot add all
           1s to the row, so we must try this.
           This was causing anti-Pasch PSTS(15) to not appear. */
        /* If there are still 1s to add, we try:
           1. Removing all the terminating 1s;
           2. Moving the previous 1 forward a cell; and then
           3. Readding.
           We cannot move the first 1 forward a cell, as that would result in an incomplete triple. */
        if (ones_to_add > 0 && ones_per_row[row] - new_row[last_cell] >= 1) {
            ones_to_add = ones_to_add + new_row[last_cell] + 1;
            ones_per_row[row] -= new_row[last_cell];

            /* Remove all pairs for the last cell if there are things in the last cell. */
            if (new_row[last_cell] > 0 && last_cell > 0)
                pair_remove(cells[row][last_cell - 1] + 1);
            new_row[last_cell] = 0;

            /* remove the previous one */
            for (i = last_cell - 1; i >= 0; --i) {
                if (new_row[i] > 0) {
                    index = i ? cells[row][i - 1] + 1 : 0;
                    --new_row[i];
                    --ones_per_row[row];
                    pair_remove(index);
                    cell_to_add = i + 1;
                    break;
                }
            }
            continue;
        }

        /* If there are still 1s to add, then we couldn't do this: the cells couldn't accommodate the 1s. */
        if (ones_to_add > 0) {
            /* Remove all recorded pairs. */
            for (i = 0; i <= last_cell; ++i) {
                index = i > 0 ? cells[row][i - 1] + 1 : 0;
                pair_remove(index);
            }

            /* Clear the row and try to add 1 less. */
            ones_to_add = ones_to_add + ones_per_row[row] - 1;

#ifdef ASSERTIONS
            /* If 0, we will return with FALSE at the beginning of the next while loop iteration. */
            assert(ones_to_add >= 0);
#endif

            /* Reset the row. */
            ones_per_row[row] = 0;
            memset(cell_contents[row], 0, sizeof(int) * max_blocks);
            cell_to_add = 0;
            continue;
        }

        /* Successfully added all the 1s, and have a complete row. */
        return TRUE;
    }
}

static int pair_duplicate(const int col) {
    for (int i = 0; i < imatrix.cols[col].c; ++i)
        if (tpairs[imatrix.cols[col].n[i]])
            return TRUE;

    return FALSE;
}

static void pair_record(const int col) {
    for (int i = 0; i < imatrix.cols[col].c; ++i)
        tpairs[imatrix.cols[col].n[i]] = 1;
}

static void pair_remove(const int col) {
    for (int i = 0; i < imatrix.cols[col].c; ++i)
        tpairs[imatrix.cols[col].n[i]] = 0;
}

static int forms_pasch(const int col, const int point) {
    point_bits_t block1, block2, block3, block4;
    int l1, l2;
    int index1, index2, index3;

#ifdef ASSERTIONS
    assert(col >= 0);
    assert(col < max_blocks);
    assert(point >= 0);
    assert(point < p);
#endif

    /* Make sure that a Pasch is possible. */
    /* We were using imatrix.b >= 4 as a condition for a Pasch, but note
       that when adding a point, the blocks completed by the point
       have not at this point been accounted for by imatrix.b. */
    /* We check for 2 here instead of 3, because point has not yet been
       officially added to the column. */
    if (imatrix.cols[col].c < 2)
        return FALSE;

    /* Create a temporary bitset representing the modified column. */
    block1 = imatrix.cols[col].v;
    SBIT(block1, point, 1);

    /* Determine out of the points making up the column which
       one has the lowest rs. Since lex ordering determines that
       points further down in the matrix have lower r than points
       higher up, then this is easy. */
    l1 = point;
    l2 = imatrix.cols[col].n[1];

    /* We iterate over the columns containing point l1 (not this column),
       and XOR them with this column and all columns containing point l2. */
    /* We can save time by iterating over cells - and since col would be the
       newest completed block, we never need to iterate further than that. */
    for (int i = 0; (!i || cells[l1][i]) && i < col; ++i) {
        if (cell_contents[l1][i] > 0) {
            /* Try all columns in this cell. */
            for (int j = 0; j < cell_contents[l1][i]; ++j) {
                /* Only try complete blocks, and blocks containing this point. */
                index1 = (i ? cells[l1][i - 1] + 1 : 0) + j;
#ifdef ASSERTIONS
                assert(index1 >= 0);
                assert(index1 < max_blocks);
#endif

                /* We must check for 2, because this is the most recently added point,
                   and hence c has not yet been updated (add_point has not yet been called). */
                if (imatrix.cols[index1].c != 2)
                    continue;

                /* Set up block2. */
                block2 = imatrix.cols[index1].v;
                SBIT(block2, point, 1);

                /* This is a complete block containing the point; now we need a third
                   block containing l2. */
                for (int k = 0; !k || cells[l2][k]; ++k) {
                    if (cell_contents[l2][k] > 0) {
                        /* Try all columns in this cell. */
                        for (int l = 0; l < cell_contents[l2][k]; ++l) {
                            /* Only try complete blocks, and blocks containing this point
                               and make sure that we are not using the same column twice. */
                            index2 = (k ? (cells[l2][k - 1] + 1) : 0) + l;
#ifdef ASSERTIONS
                            assert(index2 >= 0);
                            assert(index2 < max_blocks);
#endif
                            if (index2 == col || index1 == index2)
                                continue;
                            if (gbit(imatrix.cols[index2].v, l2) == 0)
                                break;
                            if (imatrix.cols[index2].c != 3)
                                continue;
                            block3 = imatrix.cols[index2].v;

                            /* At this point, we have the three blocks we need to check for a
                           Pasch: the condition we have now is that all the blocks must
                           have exactly one element in common. They cannot have more
                           than one element in common, because then the pair constraint
                           of PSTS would be violated. */
                            if ((block1 & block2) == 0 || (block1 & block3) == 0 || (block2 & block3) == 0)
                                continue;

                            /* Check to make sure as well that the blocks don't all have
                           the same points in common. */
                            if ((block1 & block2) == (block1 & block3))
                                continue;

                            /* Determine the 4th block in a Pasch. */
                            block4 = block1 ^ block2 ^ block3;

                            /* Now we can check if this block is present: if it is, then
                           we have a Pasch. */
                            /* Problem: How can we determine from a bitstring whether
                           a block is in the design? Is there an efficient way to convert
                           between bitset and triple? */
                            if ((index3 = block_to_lex(block4, point)) < 0)
                                continue;

                            /* Make sure that the index is not the same as any other index. */
                            if (index3 == p_to_lex(imatrix.cols[col].n[0], imatrix.cols[col].n[1], point)
                                || index3 == p_to_lex(imatrix.cols[index1].n[0], imatrix.cols[index1].n[1], point)
                                || index3 == p_to_lex(imatrix.cols[index2].n[0], imatrix.cols[index2].n[1],
                                                      imatrix.cols[index2].n[2]))
                                continue;

#ifdef ASSERTIONS
                            assert(index3 >= 0);
                            assert(index3 < triple_size);
#endif

                            /* Check to see if the required triple is in the design: if it is,
                           then we have a Pasch. */
                            if (triples[index3] > 0)
                                return TRUE;
                        }
                    }
                }
            }
        }
    }

    /* We could not find a Pasch. */
    return FALSE;
}

static int block_to_lex(const point_bits_t block, const int max) {
    int ps[3];
    int i, j, lex;

#ifdef ASSERTIONS
    assert(max < point_bits);
#endif

    /* This is inefficient, but may be better than searching across max_blocks. */
    for (i = 0, j = 0; i <= max && j < 3; ++i)
        if (gbit(block, i) == 1) {
            ps[j] = i;
            ++j;
        }

    if (j != 3)
        return -1;

    /* Convert to a lex number. */
    lex = p_to_lex(ps[0], ps[1], ps[2]);
#ifdef ASSERTIONS
    assert(lex >= 0);
    assert(lex < triple_size);
#endif

    return lex;
}
