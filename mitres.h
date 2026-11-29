#ifndef MITRES_H
#define MITRES_H

#include "backtrack.h"

/* Count distinct five-block mitres in a valid PSTS with complete triples.
   Point labels must be in [0, point_bits).
   With v <= 64 points and replication r <= 31 there are at most
   v * C(r,3) * 4 = 1,150,720 mitres, which fits in unsigned long. */
unsigned long count_mitres(const struct incidence_matrix *design);

#endif
