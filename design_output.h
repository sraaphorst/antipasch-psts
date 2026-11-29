#ifndef DESIGN_OUTPUT_H
#define DESIGN_OUTPUT_H

#include "backtrack.h"
#include "labeled_count.h"

/* Point labels use 0-9, a-z, A-Z, +, / for the supported 64 points. */
void print_design(FILE *, int points, uint64_t number,
                  const struct incidence_matrix *, long automsize,
                  uint64_t mitres, const struct labeled_count *labeled);

#endif
