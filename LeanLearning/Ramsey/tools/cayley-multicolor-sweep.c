/*
 * Build: cc -std=c11 -O2 -Wall -Wextra -Werror -o cayley-multicolor-sweep LeanLearning/Ramsey/tools/cayley-multicolor-sweep.c
 */

#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "ramsey_common.h"

enum {
    MAX_COLORS = 4,
    MAX_FACTORS = 6,
    MAX_CLASSES = MAX_VERTICES - 1
};

typedef struct {
    int factor_count;
    int factors[MAX_FACTORS];
    int order;
    int class_count;
    uint8_t add[MAX_VERTICES][MAX_VERTICES];
    uint8_t neg[MAX_VERTICES];
    uint8_t class_of[MAX_VERTICES];
    uint8_t class_size[MAX_CLASSES + 1];
    uint8_t class_members[MAX_CLASSES + 1][2];
} AbelianGroup;

typedef struct {
    const AbelianGroup *group;
    int k;
    int thresholds[MAX_COLORS];
    int8_t assignments[MAX_CLASSES + 1];
    Graph planes[MAX_COLORS];
} CayleyColoring;

typedef struct {
    bool all;
    bool print_witnesses;
    bool quiet;
    uint64_t max_nodes;
} SweepOptions;

typedef struct {
    uint64_t nodes;
    uint64_t witnesses;
    bool capped;
    bool stopped_at_first;
} SweepResult;

typedef struct {
    CayleyColoring coloring;
    SweepOptions options;
    SweepResult result;
    bool used[MAX_COLORS];
} Search;

static bool parse_group(const char *text, AbelianGroup *group) {
    size_t length = strlen(text);
    if (length == 0 || length >= 128) {
        return false;
    }
    char copy[128];
    memcpy(copy, text, length + 1);
    memset(group, 0, sizeof(*group));
    int order = 1;
    char *part = copy;
    for (char *cursor = copy;; ++cursor) {
        if (*cursor != 'x' && *cursor != '\0') {
            continue;
        }
        char delimiter = *cursor;
        *cursor = '\0';
        int factor;
        if (group->factor_count == MAX_FACTORS || *part == '\0' ||
            !parse_int(part, &factor) || factor < 2 || factor > MAX_VERTICES ||
            order > MAX_VERTICES / factor) {
            return false;
        }
        group->factors[group->factor_count++] = factor;
        order *= factor;
        if (delimiter == '\0') {
            break;
        }
        part = cursor + 1;
    }
    group->order = order;

    for (int a = 0; a < order; ++a) {
        int remaining = a;
        int multiplier = 1;
        int inverse = 0;
        for (int i = 0; i < group->factor_count; ++i) {
            int coordinate = remaining % group->factors[i];
            int negated = coordinate == 0 ? 0 : group->factors[i] - coordinate;
            inverse += negated * multiplier;
            multiplier *= group->factors[i];
            remaining /= group->factors[i];
        }
        group->neg[a] = (uint8_t)inverse;
    }
    for (int a = 0; a < order; ++a) {
        for (int b = 0; b < order; ++b) {
            int left = a;
            int right = b;
            int multiplier = 1;
            int sum = 0;
            for (int i = 0; i < group->factor_count; ++i) {
                int factor = group->factors[i];
                sum += ((left % factor) + (right % factor)) % factor * multiplier;
                multiplier *= factor;
                left /= factor;
                right /= factor;
            }
            group->add[a][b] = (uint8_t)sum;
        }
    }
    for (int element = 1; element < order; ++element) {
        if (group->class_of[element] != 0) {
            continue;
        }
        int class_id = ++group->class_count;
        int inverse = group->neg[element];
        group->class_members[class_id][0] = (uint8_t)element;
        group->class_size[class_id] = 1;
        group->class_of[element] = (uint8_t)class_id;
        if (inverse != element) {
            group->class_members[class_id][1] = (uint8_t)inverse;
            group->class_size[class_id] = 2;
            group->class_of[inverse] = (uint8_t)class_id;
        }
    }
    return true;
}

static int difference_class(const AbelianGroup *group, int u, int v) {
    return group->class_of[group->add[group->neg[u]][v]];
}

static void coloring_init(CayleyColoring *coloring, const AbelianGroup *group, int k,
                          const int *thresholds) {
    memset(coloring, 0, sizeof(*coloring));
    coloring->group = group;
    coloring->k = k;
    for (int color = 0; color < k; ++color) {
        coloring->thresholds[color] = thresholds[color];
        coloring->planes[color].n = group->order;
    }
    for (int class_id = 0; class_id <= MAX_CLASSES; ++class_id) {
        coloring->assignments[class_id] = -1;
    }
}

static void change_class(CayleyColoring *coloring, int color, int class_id, bool add) {
    Graph *plane = &coloring->planes[color];
    const AbelianGroup *group = coloring->group;
    for (int u = 0; u < group->order; ++u) {
        for (int member = 0; member < group->class_size[class_id]; ++member) {
            int v = group->add[u][group->class_members[class_id][member]];
            uint64_t u_bit = UINT64_C(1) << u;
            uint64_t v_bit = UINT64_C(1) << v;
            if (add) {
                plane->rows[u] |= v_bit;
                plane->rows[v] |= u_bit;
            } else {
                plane->rows[u] &= ~v_bit;
                plane->rows[v] &= ~u_bit;
            }
        }
    }
}

static bool triangle_in_color(const CayleyColoring *coloring, int assigned, int color) {
    const AbelianGroup *group = coloring->group;
    for (int a = 1; a <= assigned; ++a) {
        if (coloring->assignments[a] != color) {
            continue;
        }
        for (int b = a; b <= assigned; ++b) {
            if (coloring->assignments[b] != color) {
                continue;
            }
            for (int ai = 0; ai < group->class_size[a]; ++ai) {
                for (int bi = 0; bi < group->class_size[b]; ++bi) {
                    int sum = group->add[group->class_members[a][ai]]
                                        [group->class_members[b][bi]];
                    int third = group->class_of[sum];
                    if (third != 0 && third <= assigned &&
                        coloring->assignments[third] == color) {
                        return true;
                    }
                }
            }
        }
    }
    return false;
}

static bool clique_using_class(const CayleyColoring *coloring, int color, int class_id) {
    const Graph *plane = &coloring->planes[color];
    for (int u = 0; u < plane->n; ++u) {
        for (int v = u + 1; v < plane->n; ++v) {
            if (difference_class(coloring->group, u, v) != class_id) {
                continue;
            }
            uint64_t common = plane->rows[u] & plane->rows[v];
            uint64_t witness = 0;
            if (find_clique_mask(plane, common, coloring->thresholds[color] - 2, false,
                                 &witness)) {
                return true;
            }
        }
    }
    return false;
}

static bool newly_forces_clique(const CayleyColoring *coloring, int assigned, int color) {
    if (coloring->thresholds[color] == 3) {
        return triangle_in_color(coloring, assigned, color);
    }
    return clique_using_class(coloring, color, assigned);
}

static void construct_planes(const CayleyColoring *coloring, Graph *planes) {
    for (int color = 0; color < coloring->k; ++color) {
        planes[color] = (Graph){.n = coloring->group->order, .rows = {0}};
    }
    for (int u = 0; u < coloring->group->order; ++u) {
        for (int v = u + 1; v < coloring->group->order; ++v) {
            int class_id = difference_class(coloring->group, u, v);
            int color = coloring->assignments[class_id];
            if (color >= 0 && color < coloring->k) {
                planes[color].rows[u] |= UINT64_C(1) << v;
                planes[color].rows[v] |= UINT64_C(1) << u;
            }
        }
    }
}

static bool exact_verify(const CayleyColoring *coloring, Graph *verified_planes) {
    construct_planes(coloring, verified_planes);
    for (int u = 0; u < coloring->group->order; ++u) {
        for (int v = u + 1; v < coloring->group->order; ++v) {
            int covered = 0;
            for (int color = 0; color < coloring->k; ++color) {
                covered += (int)((verified_planes[color].rows[u] >> v) & UINT64_C(1));
            }
            if (covered != 1) {
                return false;
            }
        }
    }
    for (int color = 0; color < coloring->k; ++color) {
        if (count_cliques(&verified_planes[color], coloring->thresholds[color], false) != 0) {
            return false;
        }
    }
    return true;
}

static bool color_is_canonical(const Search *search, int color) {
    if (search->used[color]) {
        return true;
    }
    for (int earlier = 0; earlier < color; ++earlier) {
        if (search->coloring.thresholds[earlier] == search->coloring.thresholds[color] &&
            !search->used[earlier]) {
            return false;
        }
    }
    return true;
}

static void report_witness(Search *search) {
    Graph verified[MAX_COLORS];
    if (!exact_verify(&search->coloring, verified)) {
        fprintf(stderr, "internal error: incremental survivor failed exact verification\n");
        exit(4);
    }
    ++search->result.witnesses;
    if (search->options.print_witnesses) {
        printf("witness #%" PRIu64 " classes=[", search->result.witnesses);
        for (int class_id = 1; class_id <= search->coloring.group->class_count; ++class_id) {
            printf("%s%d", class_id == 1 ? "" : ",",
                   search->coloring.assignments[class_id]);
        }
        printf("]\n");
        printf("planes (List (List Nat)):\n");
        print_planes(stdout, verified, search->coloring.k);
        fflush(stdout);
    }
}

static void dfs(Search *search, int class_id) {
    if (class_id > search->coloring.group->class_count) {
        report_witness(search);
        if (!search->options.all) {
            search->result.stopped_at_first = true;
        }
        return;
    }
    for (int color = 0; color < search->coloring.k; ++color) {
        if (!color_is_canonical(search, color)) {
            continue;
        }
        if (search->options.max_nodes != UINT64_MAX &&
            search->result.nodes >= search->options.max_nodes) {
            search->result.capped = true;
            return;
        }
        ++search->result.nodes;
        bool newly_used = !search->used[color];
        search->used[color] = true;
        search->coloring.assignments[class_id] = (int8_t)color;
        change_class(&search->coloring, color, class_id, true);

        if (!newly_forces_clique(&search->coloring, class_id, color)) {
            dfs(search, class_id + 1);
        }

        change_class(&search->coloring, color, class_id, false);
        search->coloring.assignments[class_id] = -1;
        if (newly_used) {
            search->used[color] = false;
        }
        if (search->result.stopped_at_first || search->result.capped) {
            return;
        }
    }
}

static SweepResult run_sweep(const AbelianGroup *group, int k, const int *thresholds,
                             const SweepOptions *options) {
    Search search = {.options = *options};
    coloring_init(&search.coloring, group, k, thresholds);
    dfs(&search, 1);
    if (!options->quiet) {
        printf("nodes: %" PRIu64 "\n", search.result.nodes);
        printf("witnesses: %" PRIu64 "\n", search.result.witnesses);
    }
    return search.result;
}

static int cyclic_class(int n, int difference) {
    int reduced = difference % n;
    if (reduced < 0) {
        reduced += n;
    }
    return reduced > n - reduced ? n - reduced : reduced;
}

typedef struct {
    int n;
    int k;
    int thresholds[MAX_COLORS];
    int8_t assignments[MAX_CLASSES + 1];
    bool used[MAX_COLORS];
    uint64_t witnesses;
} CyclicReference;

static bool cyclic_reference_valid(const CyclicReference *reference) {
    Graph planes[MAX_COLORS];
    for (int color = 0; color < reference->k; ++color) {
        planes[color] = (Graph){.n = reference->n, .rows = {0}};
    }
    for (int u = 0; u < reference->n; ++u) {
        for (int v = u + 1; v < reference->n; ++v) {
            int color = reference->assignments[cyclic_class(reference->n, v - u)];
            planes[color].rows[u] |= UINT64_C(1) << v;
            planes[color].rows[v] |= UINT64_C(1) << u;
        }
    }
    for (int color = 0; color < reference->k; ++color) {
        if (has_clique(&planes[color], reference->thresholds[color], false)) {
            return false;
        }
    }
    return true;
}

static bool cyclic_reference_color_canonical(const CyclicReference *reference, int color) {
    if (reference->used[color]) {
        return true;
    }
    for (int earlier = 0; earlier < color; ++earlier) {
        if (reference->thresholds[earlier] == reference->thresholds[color] &&
            !reference->used[earlier]) {
            return false;
        }
    }
    return true;
}

static void cyclic_reference_dfs(CyclicReference *reference, int distance) {
    if (distance > reference->n / 2) {
        reference->witnesses += cyclic_reference_valid(reference) ? 1 : 0;
        return;
    }
    for (int color = 0; color < reference->k; ++color) {
        if (!cyclic_reference_color_canonical(reference, color)) {
            continue;
        }
        bool newly_used = !reference->used[color];
        reference->used[color] = true;
        reference->assignments[distance] = (int8_t)color;
        cyclic_reference_dfs(reference, distance + 1);
        reference->assignments[distance] = -1;
        if (newly_used) {
            reference->used[color] = false;
        }
    }
}

static uint64_t cyclic_reference_count(int n, int k, const int *thresholds) {
    CyclicReference reference = {.n = n, .k = k};
    for (int color = 0; color < k; ++color) {
        reference.thresholds[color] = thresholds[color];
    }
    for (int distance = 0; distance <= MAX_CLASSES; ++distance) {
        reference.assignments[distance] = -1;
    }
    cyclic_reference_dfs(&reference, 1);
    return reference.witnesses;
}

static void brute_labeled(CayleyColoring *coloring, int class_id,
                          uint64_t *witnesses_by_used) {
    if (class_id > coloring->group->class_count) {
        Graph verified[MAX_COLORS];
        if (!exact_verify(coloring, verified)) {
            return;
        }
        bool used[MAX_COLORS] = {false};
        int used_count = 0;
        for (int assigned = 1; assigned <= coloring->group->class_count; ++assigned) {
            int color = coloring->assignments[assigned];
            if (!used[color]) {
                used[color] = true;
                ++used_count;
            }
        }
        ++witnesses_by_used[used_count];
        return;
    }
    for (int color = 0; color < coloring->k; ++color) {
        coloring->assignments[class_id] = (int8_t)color;
        brute_labeled(coloring, class_id + 1, witnesses_by_used);
    }
    coloring->assignments[class_id] = -1;
}

static uint64_t color_orbit_size(int colors, int used) {
    uint64_t size = 1;
    for (int choice = 0; choice < used; ++choice) {
        size *= (uint64_t)(colors - choice);
    }
    return size;
}

static bool symmetry_quotient_selftest(void) {
    AbelianGroup group;
    const int thresholds[] = {3, 3, 3};
    if (!parse_group("2x2", &group)) {
        return false;
    }
    CayleyColoring coloring;
    coloring_init(&coloring, &group, 3, thresholds);
    uint64_t labeled_by_used[MAX_COLORS + 1] = {0};
    brute_labeled(&coloring, 1, labeled_by_used);

    uint64_t labeled_witnesses = 0;
    uint64_t expected_representatives = 0;
    for (int used = 1; used <= 3; ++used) {
        uint64_t orbit_size = color_orbit_size(3, used);
        if (labeled_by_used[used] % orbit_size != 0) {
            fprintf(stderr,
                    "selftest: quotient orbit does not divide labeled count for used=%d\n",
                    used);
            return false;
        }
        labeled_witnesses += labeled_by_used[used];
        expected_representatives += labeled_by_used[used] / orbit_size;
    }

    SweepOptions options = {.all = true,
                            .print_witnesses = false,
                            .quiet = true,
                            .max_nodes = UINT64_MAX};
    SweepResult quotient = run_sweep(&group, 3, thresholds, &options);
    if (quotient.capped || quotient.stopped_at_first ||
        quotient.witnesses != expected_representatives ||
        labeled_witnesses != quotient.witnesses * color_orbit_size(3, 3)) {
        fprintf(stderr,
                "selftest: symmetry quotient mismatch labeled=%" PRIu64
                " representatives=%" PRIu64 " expected=%" PRIu64 "\n",
                labeled_witnesses, quotient.witnesses, expected_representatives);
        return false;
    }
    printf("selftest: 2x2 [3,3,3] quotient matched %" PRIu64
           " labeled witnesses to %" PRIu64
           " representatives with stabilizer-adjusted orbits\n",
           labeled_witnesses, quotient.witnesses);
    return true;
}

static bool cyclic_regression_case(const int *thresholds, int k, int n) {
    char spec[16];
    int written = snprintf(spec, sizeof(spec), "%d", n);
    AbelianGroup group;
    if (written < 1 || (size_t)written >= sizeof(spec) || !parse_group(spec, &group)) {
        return false;
    }
    SweepOptions options = {.all = true,
                            .print_witnesses = false,
                            .quiet = true,
                            .max_nodes = UINT64_MAX};
    SweepResult cayley = run_sweep(&group, k, thresholds, &options);
    uint64_t cyclic = cyclic_reference_count(n, k, thresholds);
    if (cayley.capped || cayley.stopped_at_first || cayley.witnesses != cyclic) {
        fprintf(stderr,
                "selftest: Z_%d regression mismatch cyclic=%" PRIu64 " cayley=%" PRIu64
                "\n",
                n, cyclic, cayley.witnesses);
        return false;
    }
    printf("selftest: Z_%d verdict/count matched cyclic reference (%" PRIu64
           " representatives)\n",
           n, cyclic);
    return true;
}

static bool differential_selftest(void) {
    static const char *const specs[] = {"2x4", "3x3", "2x2x3", "3x4"};
    AbelianGroup groups[4];
    for (int i = 0; i < 4; ++i) {
        if (!parse_group(specs[i], &groups[i])) {
            return false;
        }
    }
    Rng rng = make_rng(UINT64_C(0xd1b54a32d192ed03));
    for (int trial = 0; trial < 1000; ++trial) {
        AbelianGroup *group = &groups[rng_bounded(&rng, 4)];
        int k = 2 + (int)rng_bounded(&rng, 3);
        int thresholds[MAX_COLORS] = {0};
        for (int color = 0; color < k; ++color) {
            thresholds[color] = 3 + (int)rng_bounded(&rng, 4);
        }
        CayleyColoring coloring;
        coloring_init(&coloring, group, k, thresholds);
        for (int class_id = 1; class_id <= group->class_count; ++class_id) {
            int color = (int)rng_bounded(&rng, (uint64_t)k);
            coloring.assignments[class_id] = (int8_t)color;
            change_class(&coloring, color, class_id, true);
            bool incremental = newly_forces_clique(&coloring, class_id, color);

            Graph scratch[MAX_COLORS];
            construct_planes(&coloring, scratch);
            bool from_scratch = false;
            for (int check = 0; check < k; ++check) {
                from_scratch = from_scratch ||
                    has_clique(&scratch[check], thresholds[check], false);
            }
            if (incremental != from_scratch) {
                fprintf(stderr,
                        "selftest: incremental/full mismatch trial=%d group=%s class=%d\n",
                        trial, specs[group - groups], class_id);
                return false;
            }
            if (incremental) {
                break;
            }
        }
    }
    printf("selftest: 1000 mixed-group valid-prefix incremental/full checks passed\n");
    return true;
}

static bool capped_boundary_selftest(void) {
    AbelianGroup group;
    const int thresholds[] = {3, 3};
    if (!parse_group("5", &group)) {
        return false;
    }
    SweepOptions options = {.all = false,
                            .print_witnesses = false,
                            .quiet = true,
                            .max_nodes = 2};
    SweepResult capped = run_sweep(&group, 2, thresholds, &options);
    if (!capped.capped || capped.witnesses != 0 || capped.stopped_at_first) {
        fprintf(stderr, "selftest: capped boundary did not stop before the known witness\n");
        return false;
    }
    options.max_nodes = UINT64_MAX;
    SweepResult uncapped = run_sweep(&group, 2, thresholds, &options);
    if (uncapped.capped || uncapped.witnesses == 0 || !uncapped.stopped_at_first) {
        fprintf(stderr, "selftest: uncapped boundary rerun missed the known witness\n");
        return false;
    }
    printf("selftest: CAPPED boundary at 2 nodes; uncapped rerun found the witness\n");
    return true;
}

static bool planted_roundtrip_selftest(void) {
    AbelianGroup group;
    const int thresholds[] = {3, 3};
    if (!parse_group("5", &group)) {
        return false;
    }
    CayleyColoring coloring;
    coloring_init(&coloring, &group, 2, thresholds);
    coloring.assignments[1] = 0;
    coloring.assignments[2] = 1;
    Graph verified[MAX_COLORS];
    if (!exact_verify(&coloring, verified)) {
        fprintf(stderr, "selftest: planted pentagon-class witness failed roundtrip\n");
        return false;
    }
    printf("selftest: planted pentagon-class witness roundtrip passed\n");
    return true;
}

static bool greenwood_gleason_selftest(void) {
    AbelianGroup group;
    const int thresholds[] = {3, 3, 3};
    if (!parse_group("2x2x2x2", &group)) {
        return false;
    }
    SweepOptions options = {.all = false,
                            .print_witnesses = false,
                            .quiet = true,
                            .max_nodes = UINT64_MAX};
    SweepResult result = run_sweep(&group, 3, thresholds, &options);
    if (result.capped || result.witnesses == 0 || !result.stopped_at_first) {
        fprintf(stderr, "selftest: Greenwood-Gleason witness was not rediscovered\n");
        return false;
    }
    printf("selftest: Greenwood-Gleason [3,3,3] witness over 2x2x2x2 found in %" PRIu64
           " nodes\n",
           result.nodes);
    return true;
}

static bool selftest(void) {
    const int t33[] = {3, 3};
    const int t34[] = {3, 4};
    const int t333[] = {3, 3, 3};
    if (!cyclic_regression_case(t33, 2, 5) || !cyclic_regression_case(t33, 2, 6) ||
        !cyclic_regression_case(t34, 2, 7) ||
        !cyclic_regression_case(t333, 3, 5) || !differential_selftest() ||
        !symmetry_quotient_selftest() || !capped_boundary_selftest() ||
        !planted_roundtrip_selftest() ||
        !greenwood_gleason_selftest()) {
        return false;
    }
    printf("selftest: PASS\n");
    return true;
}

static void print_group(const AbelianGroup *group) {
    for (int i = 0; i < group->factor_count; ++i) {
        printf("%s%d", i == 0 ? "" : "x", group->factors[i]);
    }
}

static void usage(void) {
    fprintf(stderr,
            "usage: cayley-multicolor-sweep t1,t2[,t3[,t4]] c1xc2x... [--all] "
            "[--max-nodes N]\n"
            "       cayley-multicolor-sweep --selftest\n");
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--selftest") == 0) {
        return selftest() ? 0 : 1;
    }

    int thresholds[MAX_COLORS] = {0};
    int k;
    AbelianGroup group;
    SweepOptions options = {.all = false,
                            .print_witnesses = true,
                            .quiet = false,
                            .max_nodes = UINT64_MAX};
    if (argc < 3 || !parse_thresholds(argv[1], thresholds, &k, MAX_COLORS, 6) ||
        !parse_group(argv[2], &group)) {
        usage();
        return 2;
    }
    for (int arg = 3; arg < argc; ++arg) {
        if (strcmp(argv[arg], "--all") == 0) {
            options.all = true;
        } else if (strcmp(argv[arg], "--max-nodes") == 0 && arg + 1 < argc) {
            ++arg;
            if (!parse_u64(argv[arg], &options.max_nodes) || options.max_nodes == 0) {
                usage();
                return 2;
            }
        } else {
            usage();
            return 2;
        }
    }

    printf("target: [");
    for (int color = 0; color < k; ++color) {
        printf("%d%s", thresholds[color], color + 1 == k ? "]" : ",");
    }
    printf(" group=");
    print_group(&group);
    printf(" order=%d classes=%d\n", group.order, group.class_count);
    printf("symmetry: equal-threshold colors introduced in index order; counts are orbit "
           "representatives\n");
    struct timespec start;
    struct timespec end;
    timespec_get(&start, TIME_UTC);
    SweepResult result = run_sweep(&group, k, thresholds, &options);
    timespec_get(&end, TIME_UTC);
    printf("elapsed seconds: %.6f\n", elapsed_seconds(start, end));
    if (result.capped) {
        printf("verdict: CAPPED (node budget reached; search incomplete)\n");
    } else if (result.stopped_at_first) {
        printf("verdict: WITNESS (found and exact-verified; search stopped at first)\n");
    } else {
        printf("verdict: EXHAUSTED (%s in the symmetry-reduced Cayley family of this "
               "listed group)\n",
               result.witnesses == 0 ? "no witnesses" : "all representatives counted");
    }
    if (result.capped) {
        return 3;
    }
    return result.witnesses == 0 ? 1 : 0;
}
