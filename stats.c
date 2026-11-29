#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#ifdef ASSERTIONS
#include <assert.h>
#endif

#include "common.h"
#include "stats.h"

/* Number of points. */
static int p;

/* Number partial designs generated. */
static long pd;

/* Number complete designs generated. */
static long cd;

/* Number canonicity checks by row. */
static long *canon_checks_by_row;

/* Number isomorphisms rejected by row. */
static long *iso_rejects_by_row;

/* Number of partial designs checked by the canonicity check.
   This serves as a better approximation of time spent doing canonicity checks. */
static long canon_partial_design_checks;

/* Time at which the program was started and ended. */
static clock_t start;
static clock_t stop;

int init_stats(const int points) {
    p = points;
    pd = 0;
    cd = 0;
    canon_partial_design_checks = 0;
    canon_checks_by_row = 0;
    iso_rejects_by_row = 0;

    if (!((canon_checks_by_row = calloc(p, sizeof(long))))) {
        cleanup_stats();
        return FALSE;
    }

    if (!((iso_rejects_by_row = calloc(p, sizeof(long))))) {
        cleanup_stats();
        return FALSE;
    }

    for (int i = 0; i < p; ++i)
        canon_checks_by_row[i] = iso_rejects_by_row[i] = 0;

    return TRUE;
}

void cleanup_stats(void) {
    if (canon_checks_by_row)
        free(canon_checks_by_row);
    if (iso_rejects_by_row)
        free(iso_rejects_by_row);
    canon_checks_by_row = NULL;
    iso_rejects_by_row = NULL;
}

void stats_record_partial(void) {
    ++pd;
}

void stats_record_complete(void) {
    ++cd;
}

void stats_record_canonicity_check(const int point) {
#ifdef ASSERTIONS
    assert(point >= 0);
    assert(point < p);
#endif

    ++canon_checks_by_row[point];
}

void stats_record_isomorphism_rejection(const int point) {
#ifdef ASSERTIONS
    assert(point >= 0);
    assert(point < p);
#endif

    ++iso_rejects_by_row[point];
}

void stats_start_timer(void) {
    start = clock();
}

void stats_stop_timer(void) {
    stop = clock();
}

double stats_get_time_taken(void) {
    if (start == (clock_t) -1 || stop == (clock_t) -1)
        return 0.0;
    return ((double) stop - (double) start) / CLOCKS_PER_SEC;
}

void stats_record_canon_pd(void) {
    ++canon_partial_design_checks;
}

long stats_get_canon_pd(void) {
    return canon_partial_design_checks;
}

long stats_get_num_partial(void) {
    return pd;
}

long stats_get_num_complete(void) {
    return cd;
}

void stats_display_isomorphism_rejection(FILE *f) {
    fprintf(f, "Isomorphism rejection information:\n");
    for (int i = 0; i < p; ++i) {
        const double rejection_rate = canon_checks_by_row[i]
                                          ? (double) iso_rejects_by_row[i] / (double) canon_checks_by_row[i] * 100
                                          : 0;
        fprintf(f, "\tAt row %2d, rejected: %8ld  checked: %8ld (%0.2f%% rejection)\n",
                i, iso_rejects_by_row[i], canon_checks_by_row[i], rejection_rate);
    }
}
