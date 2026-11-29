#include <assert.h>

#include "design_output.h"

void print_design(FILE *out, const int points, const uint64_t number,
                  const struct incidence_matrix *design, const long automsize,
                  const unsigned long mitres, const struct labeled_count *labeled) {
    static const char labels[] = "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ+/";
    static_assert(sizeof labels - 1 == point_bits, "One symbol is required per point");

    fprintf(out, "Design %d-%llu:", points, (unsigned long long) number);
    for (int i = 0; i < design->b; ++i)
        fprintf(out, " %c%c%c", labels[design->cols[i].n[0]],
                labels[design->cols[i].n[1]], labels[design->cols[i].n[2]]);
    fprintf(out, " (automsize: %ld, mitres: %lu, #DistDesigns: ", automsize, mitres);
    labeled_count_print_grouped(out, labeled);
    fputs(")\n", out);
}
