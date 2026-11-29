#include <stdlib.h>
#include "common.h"
#include "matrix.h"

int **matrix_2d(const int n, const int m) {
    int **matrix;

    if (n <= 0 || m <= 0)
        return NULL;

    if (!((matrix = calloc(n, sizeof(int *)))))
        return NULL;

    for (int i = 0; i < n; ++i)
        if (!((matrix[i] = calloc(m, sizeof(int))))) {
            /* could not allocate, so free all the old memory */
            for (int j = 0; j < i; ++j)
                free(matrix[j]);
            free(matrix);
            return NULL;
        }

    return matrix;
}

int ***matrix_3d(const int n, const int m, const int p) {
    int ***matrix;

    if (n <= 0 || m <= 0 || p <= 0)
        return NULL;

    if (!((matrix = calloc(n, sizeof(int **)))))
        return NULL;

    /* now create 2D matrices, and store them appropriately */
    for (int i = 0; i < n; ++i)
        if (!((matrix[i] = matrix_2d(m, p)))) {
            /* delete the memory */
            for (int j = 0; j < i; ++j)
                matrix_free_2d(matrix[j], m, p);
            free(matrix);
            return NULL;
        }

    return matrix;
}

void matrix_free_2d(int **matrix, const int n, const int m) {
    (void) m;
    if (!matrix)
        return;
    for (int i = 0; i < n; ++i)
        free(matrix[i]);
    free(matrix);
}

void matrix_free_3d(int ***matrix, const int n, const int m, const int p) {
    if (!matrix)
        return;
    for (int i = 0; i < n; ++i)
        matrix_free_2d(matrix[i], m, p);
    free(matrix);
}
