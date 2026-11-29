#include <inttypes.h>

#include "design_output.h"

void print_design(FILE *out, int points, uint64_t number,
                  const struct incidence_matrix *design, long automsize,
                  uint64_t mitres, const struct labeled_count *labeled)
{
  static const char labels[] = "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ+/";
  _Static_assert(sizeof labels - 1 == POINT_BITS, "One symbol is required per point");

  fprintf(out, "Design %d-%" PRIu64 ":", points, number);
  for (int i = 0; i < design->b; ++i)
    fprintf(out, " %c%c%c", labels[design->cols[i].n[0]],
            labels[design->cols[i].n[1]], labels[design->cols[i].n[2]]);
  fprintf(out, " (automsize: %ld, mitres:%" PRIu64 ", #DistDesigns: ", automsize, mitres);
  labeled_count_print_grouped(out, labeled);
  fputs(")\n", out);
}
