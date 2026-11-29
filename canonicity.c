#ifdef ASSERTIONS
#include <assert.h>
#endif

#include <stdlib.h>

#include <string.h>

#include "common.h"
#include "backtrack.h"
#include "matrix.h"

#ifdef STATS
#include "stats.h"
#endif

#include "canonicity.h"

/* static member variables */
static int p;
static int max_blocks;
static int *bucketsort;
static int *rperm;
static int *cperm;
static int **cells;

/* static member function declarations */
static int next_perm_on_pos(int *, int, int, int *);

static void recompute(int, const struct incidence_matrix *);

static int lex_compare(const struct incidence_matrix *, int, int, const int *);

int init_canonicity(const int points) {
    p = points;
    max_blocks = (int) ((double) p / 2 * (p / 3.0));

    bucketsort = 0;
    rperm = 0;
    cperm = 0;
    cells = 0;

    if (!((bucketsort = calloc(p, sizeof(int))))) {
        cleanup_canonicity();
        return FALSE;
    }

    if (!((rperm = calloc(p, sizeof(int))))) {
        cleanup_canonicity();
        return FALSE;
    }

    if (!((cperm = calloc(max_blocks, sizeof(int))))) {
        cleanup_canonicity();
        return FALSE;
    }

    if (!((cells = matrix_2d(p + 1, max_blocks + 1)))) {
        cleanup_canonicity();
        return FALSE;
    }

    return TRUE;
}

void cleanup_canonicity(void) {
    if (bucketsort)
        free(bucketsort);
    if (cperm)
        free(cperm);
    if (rperm)
        free(rperm);
    if (cells)
        matrix_free_2d(cells, p + 1, max_blocks + 1);
    bucketsort = NULL;
    cperm = NULL;
    rperm = NULL;
    cells = NULL;
}

/* Given a permutation and a position to change in the permutation, calculates the next permutation.
   TRUE is returned if everything went well, and FALSE is returned if there are no more permutations. */
static int next_perm_on_pos(int *perm, const int size, int pos, int *first_pos_changed) {
    int i, highest, index, flg;

#ifdef ASSERTIONS
    assert(pos < p);
#endif

    /* clear out the bucket sort */
    memset(bucketsort, 0, sizeof(int) * p);

    /* Find the index of the first element to change. */
    /* The first element that we can change <= pos has to be the first element
       that is less than the highest element in the remainder of the array,
       e.g. if we have 0 4 5 1 3 2, and pos is 2 (5), we cannot change the
       permutation at pos, because the highest element in the array is less
       than pos. However, we can change the permutation at pos 1 (4), because
       4 < 5, and 5 is the highest element in the subarray 2..5. */
    bucketsort[perm[pos]] = 1;

    /* We initially scan through the array, sorting the elements, and finding the highest. */
    highest = pos;
    for (i = pos + 1; i < size; ++i) {
#ifdef ASSERTIONS
        assert(perm[i] < p);
#endif
        bucketsort[perm[i]] = 1;
        if (perm[i] > perm[highest])
            highest = i;
    }

    /* Determine the index at which we can first create a next permutation. */
    for (index = pos; index >= 0 && perm[highest] <= perm[index]; --index) {
#ifdef ASSERTIONS
        assert(perm[index] < p);
#endif
        bucketsort[perm[index]] = 1;
        if (perm[index] > perm[highest])
            highest = index;
    }

    /* Could not find a new perm. */
    if (index < 0)
        return FALSE;

    /* Record the last index. */
    bucketsort[perm[index]] = 1;

    /* All the elements are sorted, and we know where to begin adding. */
    for (i = 0, pos = index + 1, flg = 0; !flg || (i < p && pos < size); ++i) {
        /* Find the element higher than perm[index] to put in index. */
        if (!flg && bucketsort[i] && i > perm[index]) {
            flg = 1;
            perm[index] = i;
            continue;
        }

        if (bucketsort[i]) {
            perm[pos] = i;
            ++pos;
        }
    }

    /* We have now constructed the next permutation. */
    if (first_pos_changed)
        *first_pos_changed = index;
    return TRUE;
}

static void recompute(const int row, const struct incidence_matrix *imatrix) {
    int k, bound, tmp, cellpos;

#ifdef ASSERTIONS
    assert(row < p);
    assert(row >= 0);
#endif

    /* Create the cells at the same time, if required. */
    cellpos = 0;

    for (int i = 0; !i || cells[row][i]; ++i) {
        /* Calculate the index of the first column in the cell. */
        bound = k = i > 0 ? cells[row][i - 1] + 1 : 0;
        for (int j = bound; j <= cells[row][i]; ++j) {
            if (gbit(imatrix->cols[cperm[j]].v, rperm[row]) == 1) {
                tmp = cperm[k];
                cperm[k] = cperm[j];
                cperm[j] = tmp;
                ++k;
            }
        }
        /** Old code
        bound = k = i > 0 ? cells[row][i - 1] + 1 : 0;
        for (int j = bound + 1; j <= cells[row][i]; ++j) {
            if (gbit(imatrix->cols[cperm[j]].v, rperm[row]) == 0) {
                if (gbit(imatrix->cols[cperm[k]].v, rperm[row]) == 1)
                    k = j;
            } else {
                tmp = cperm[k];
                cperm[k] = cperm[j];
                cperm[j] = tmp;
                ++k;
            }
        }
        **/

        /* Now we have k, so we can partition the cell if required. */
        if (row + 1 < p) {
            /* At this point, k is an index to the column that has the first 0
           entry in this cell (or one past the last column in the cell if the
           cell is completely filled with 1s). We can use this information
           to partition the cell. */

            if (k == bound) {
                /* There are no 1s in this cell: just copy the cell across. */
#ifdef ASSERTIONS
                assert(cellpos <= max_blocks);
#endif
                cells[row + 1][cellpos] = cells[row][i];
                ++cellpos;
            } else if (k > bound) {
                /* k has been moved ahead, so there are ones in the cell.
                 The cell must either be partitioned or copied depending on whether there are any 0s. */
#ifdef ASSERTIONS
                assert(cellpos <= max_blocks);
#endif
                cells[row + 1][cellpos] = k - 1;
                ++cellpos;

                /* If k is not equal to cells[row][i]+1, then there are some 0s
                 in the cell, and thus the cell must be partitioned. */
                if (k <= cells[row][i]) {
#ifdef ASSERTIONS
                    assert(cellpos <= max_blocks);
#endif
                    cells[row + 1][cellpos] = cells[row][i];
                    ++cellpos;
                }
            }
        }
    }

    /* If we are adding cells, we must put the termination in place. */
    if (row + 1 < p) {
#ifdef ASSERTIONS
        assert(cellpos <= max_blocks);
#endif
        cells[row + 1][cellpos] = 0;
    }
}

static int lex_compare(const struct incidence_matrix *imatrix, const int rrow, const int prow,
                       const int *ones_per_row) {
    /* We can immediately tell which row is lex smaller if the # of 1s is not the same. */
    if (ones_per_row[rrow] > ones_per_row[prow])
        return -1;
    if (ones_per_row[rrow] < ones_per_row[prow])
        return 1;

    for (int i = 0; i < imatrix->maxb; ++i) {
        const int b1 = gbit(imatrix->cols[i].v, rrow);
        const int b2 = gbit(imatrix->cols[cperm[i]].v, prow);

        if (b1 > b2)
            return -1;
        if (b2 > b1)
            return 1;
    }

    return 0;
}

int is_canonical(const int row, const struct incidence_matrix *imatrix, int **old_cells,
                 const int *ones_per_row, long *automsize) {
    int i, first_pos_changed;
    int continue_flg, done_flg;
    int result, pos;

    /* automctr starts at 1 because we never check the identity perm, which is always an automorphism. */
    long automctr = 1L;
    int automflg;

    if (automsize)
        *automsize = 0L;

#ifdef STATS
    /* Tell the stats module that we're performing a canonicity check. */
    stats_record_canonicity_check(row - 1);
#endif

    /* Set up the permutations. */
    for (i = 0; i < p; ++i)
        rperm[i] = i;
    for (i = 0; i < max_blocks; ++i)
        cperm[i] = i;

    /* Copy the cell partition matrix. */
    for (i = 0; i <= p; ++i)
        for (int j = 0; j <= max_blocks; ++j)
            cells[i][j] = old_cells[i][j];

    /* continue_flg indicates that we don't want to get the next permutation
       at this point: we just want to continue with the current rperm.
       done_flg indicates that we are done. */
    continue_flg = done_flg = 0;
    pos = p - 1;

    while (continue_flg || (!done_flg && next_perm_on_pos(rperm, row, pos, &first_pos_changed))) {
        /* Indicate that we have an automorphism, unless we have good
           reason to believe the contrary. */
        automflg = 1;

        for (i = first_pos_changed; i < row; ++i) {
#ifdef STATS
            /* If we are recording stats, inform the program that we are performing
           an analysis of a partial design (a column recomputation, cell
           repartitioning, etc.) */
            stats_record_canon_pd();
#endif

            /* Cheap test first: rows with different numbers of 1s can never match. */
            if (ones_per_row[i] != ones_per_row[rperm[i]]) {
                if (ones_per_row[i] > ones_per_row[rperm[i]]) {
                    pos = i;
                    automflg = 0;
                    break;
                }
#ifdef STATS
                stats_record_isomorphism_rejection(row - 1);
#endif
                return FALSE;
            }

            /* Recompute the column permutation. */
            recompute(i, imatrix);

            /* Need to compare the original row in the incidence matrix to the permuted new row. */
            result = lex_compare(imatrix, i, rperm[i], ones_per_row);

            if (result < 0) {
                /* I < I', and thus we must backtrack on the permutation,
                   as any extensions of the permutation would be less than I'. */
                pos = i;
                automflg = 0;
                break;
            }
            if (result > 0) {
                /* I' < I: clearly I cannot be canonical. */
#ifdef STATS
                /* Tell the stats module that we have rejected a design. */
                stats_record_isomorphism_rejection(row - 1);
#endif
                return FALSE;
            }

            /* Set pos to try the next permutation. */
            pos = p - 1;
        }

        automctr += automflg;
    }

    /* If we reach this point, we have tried all relevant permutations,
       and the design is thus far canonical. */
    if (automsize)
        *automsize = automctr;
    return TRUE;
}
