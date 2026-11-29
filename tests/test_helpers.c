#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "common.h"
#include "design_output.h"
#include "labeled_count.h"
#include "lexicographic.h"
#include "matrix.h"
#include "mitres.h"

#define CHECK(condition) do { if (!(condition)) { \
  fprintf(stderr, "Check failed at line %d: %s\n", __LINE__, #condition); \
  return EXIT_FAILURE; } } while (0)

static bool file_equals(FILE *file, const char *expected) {
    if (!file)
        return false;
    rewind(file);
    char text[256];
    const size_t size = fread(text, 1, sizeof text - 1, file);
    const bool ok = !ferror(file);
    text[size] = '\0';
    fclose(file);
    return ok && strcmp(text, expected) == 0;
}

static bool count_equals(const struct labeled_count *count, const char *expected) {
    FILE *file = tmpfile();
    if (!file)
        return false;
    labeled_count_print(file, count);
    return file_equals(file, expected);
}

static bool grouped_count_equals(const struct labeled_count *count, const char *expected) {
    FILE *file = tmpfile();
    if (!file)
        return false;
    labeled_count_print_grouped(file, count);
    return file_equals(file, expected);
}

static int test_design_output(void) {
    struct incidence_col blocks[] = {
        {.n = {0, 1, 2}}, {.n = {0, 3, 4}}, {.n = {0, 5, 6}},
        {.n = {0, 7, 8}}, {.n = {0, 9, 10}}, {.n = {0, 11, 12}},
        {.n = {1, 3, 5}}, {.n = {1, 4, 7}}, {.n = {1, 6, 9}},
        {.n = {1, 8, 13}}, {.n = {1, 10, 11}}, {.n = {2, 3, 12}},
        {.n = {2, 4, 6}}, {.n = {2, 5, 7}}, {.n = {2, 8, 9}},
        {.n = {2, 11, 13}}, {.n = {3, 6, 13}}, {.n = {3, 7, 11}},
        {.n = {3, 8, 10}}, {.n = {4, 5, 10}}, {.n = {4, 8, 12}},
        {.n = {4, 9, 13}}, {.n = {5, 9, 11}}, {.n = {5, 12, 13}},
        {.n = {6, 8, 11}}, {.n = {6, 10, 12}}, {.n = {7, 9, 12}},
        {.n = {7, 10, 13}}
    };
    struct incidence_matrix design = {.cols = blocks, .b = 28};
    struct labeled_count labeled = {0};
    CHECK(labeled_count_orbit(&labeled, 14, 1) == labeled_count_ok);
    FILE *out = tmpfile();
    CHECK(out);
    print_design(out, 14, 1, &design, 1, 20, &labeled);
    CHECK(file_equals(out,
        "Design 14-1: 012 034 056 078 09a 0bc 135 147 169 18d 1ab 23c 246 257 289 2bd "
        "36d 37b 38a 45a 48c 49d 59b 5cd 68b 6ac 79c 7ad "
        "(automsize: 1, mitres: 20, #DistDesigns: 87,178,291,200)\n"));
    /* Exercise the rest of the alphabet without running an enormous search. */
    blocks[0] = (struct incidence_col){.n = {9, 10, 11}};
    blocks[1] = (struct incidence_col){.n = {35, 36, 61}};
    blocks[2] = (struct incidence_col){.n = {62, 63, 0}};
    design.b = 3;
    out = tmpfile();
    CHECK(out);
    print_design(out, 64, 2, &design, 1, 0, &labeled);
    CHECK(file_equals(out, "Design 64-2: 9ab zAZ +/0 (automsize: 1, mitres: 0, #DistDesigns: 87,178,291,200)\n"));
    labeled_count_free(&labeled);
    return EXIT_SUCCESS;
}

int main(void) {
    CHECK(test_design_output() == EXIT_SUCCESS);
    struct labeled_count orbit = {0}, total = {0};
    CHECK(count_equals(&total, "0"));
    CHECK(grouped_count_equals(&total, "0"));
    CHECK(labeled_count_orbit(&orbit, 9, 432) == labeled_count_ok);
    CHECK(count_equals(&orbit, "840"));
    CHECK(grouped_count_equals(&orbit, "840"));
    CHECK(labeled_count_add(&total, &orbit));
    CHECK(labeled_count_orbit(&orbit, 11, 8) == labeled_count_ok);
    CHECK(count_equals(&orbit, "4989600"));
    CHECK(grouped_count_equals(&orbit, "4,989,600"));
    CHECK(labeled_count_add(&total, &orbit));
    CHECK(count_equals(&total, "4990440"));
    CHECK(grouped_count_equals(&total, "4,990,440"));
    CHECK(labeled_count_orbit(&orbit, 3, 0) == labeled_count_invalid);
    CHECK(labeled_count_orbit(&orbit, 3, 4) == labeled_count_invalid);
    CHECK(labeled_count_orbit(&orbit, 3, 12) == labeled_count_invalid);
    CHECK(labeled_count_orbit(&orbit, 64, UINT64_MAX) == labeled_count_invalid);
    CHECK(labeled_count_orbit(&orbit, 65, 1) == labeled_count_invalid);
    CHECK(labeled_count_orbit(&orbit, -1, 1) == labeled_count_invalid);
    CHECK(labeled_count_orbit(&orbit, 0, 1) == labeled_count_ok);
    CHECK(count_equals(&orbit, "1"));
    CHECK(labeled_count_orbit(&orbit, 20, UINT64_C(2432902008176640000)) == labeled_count_ok);
    CHECK(count_equals(&orbit, "1"));
    CHECK(labeled_count_orbit(&orbit, 20, 1) == labeled_count_ok);
    CHECK(count_equals(&orbit, "2432902008176640000"));
    CHECK(grouped_count_equals(&orbit, "2,432,902,008,176,640,000"));
    CHECK(labeled_count_orbit(&orbit, 21, 1) == labeled_count_ok);
    CHECK(count_equals(&orbit, "51090942171709440000"));
    CHECK(labeled_count_orbit(&orbit, 64, UINT64_C(9223372036854775808)) == labeled_count_ok);
    CHECK(count_equals(&orbit, "13757108753595648665519665029568345104465749222289382342659100341796875"));
    CHECK(labeled_count_orbit(&orbit, 64, 1) == labeled_count_ok);
    CHECK(count_equals(&orbit,
        "126886932185884164103433389335161480802865516174545192198801894375214704230400000000000000"));
    labeled_count_free(&total);
    CHECK(labeled_count_add(&total, &orbit));
    CHECK(labeled_count_add(&total, &total));
    CHECK(labeled_count_add(&total, &orbit));
    CHECK(count_equals(&total,
        "380660796557652492310300168005484442408596548523635576596405683125644112691200000000000000"));
    labeled_count_free(&orbit);
    labeled_count_free(&total);
    labeled_count_free(&total);

    struct incidence_col blocks[10] = {
        {.n = {0, 1, 2}, .c = 3}, {.n = {0, 3, 4}, .c = 3},
        {.n = {0, 5, 6}, .c = 3}, {.n = {1, 3, 5}, .c = 3},
        {.n = {2, 4, 6}, .c = 3}
    };
    struct incidence_matrix design = {.cols = blocks, .maxb = 10, .b = 0};
    CHECK(count_mitres(&design) == 0);
    design.b = 4;
    CHECK(count_mitres(&design) == 0);
    design.b = 5;
    CHECK(count_mitres(&design) == 1);
    /* Relabel and reverse both block and point order, including label 63. */
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 3; ++j)
            blocks[9 - i].n[2 - j] = point_bits - 1 - blocks[i].n[j];
    design.b = 10;
    CHECK(count_mitres(&design) == 2);

    point_bits_t bits = 0;
    for (int i = 0; i < point_bits; ++i) {
        SBIT(bits, i, 1);
        CHECK(gbit(bits, i));
    }
    CHECK(bits == UINT64_MAX);
    for (int i = 0; i < point_bits; ++i) {
        SBIT(bits, i, 0);
        CHECK(!gbit(bits, i));
    }
    CHECK(bits == 0);
    matrix_free_2d(NULL, 3, 3);
    matrix_free_3d(NULL, 3, 3, 3);
    CHECK(matrix_2d(-1, 1) == NULL);
    CHECK(matrix_3d(1, 0, 1) == NULL);
    cleanup_lexicographic();
    for (int points = 3; points <= point_bits; points += (points == 3 ? 6 : 55)) {
        CHECK(init_lexicographic(points));
        int index = 0;
        for (int a = 0; a < points; ++a)
            for (int b = a + 1; b < points; ++b)
                for (int c = b + 1; c < points; ++c, ++index) {
                    int x, y, z;
                    CHECK(p_to_lex(a, b, c) == index);
                    CHECK(p_to_lex(a, c, b) == index);
                    CHECK(p_to_lex(b, a, c) == index);
                    CHECK(p_to_lex(b, c, a) == index);
                    CHECK(p_to_lex(c, a, b) == index);
                    CHECK(p_to_lex(c, b, a) == index);
                    lex_to_p(index, &x, &y, &z);
                    CHECK(x == a && y == b && z == c);
                }
        cleanup_lexicographic();
        cleanup_lexicographic();
    }
    return EXIT_SUCCESS;
}
