/*
 * Build: cc -std=c11 -O2 -Wall -Wextra -Werror -o cyclic-multicolor-sweep LeanLearning/Ramsey/tools/cyclic-multicolor-sweep.c
 */

#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "ramsey_common.h"

enum { MAX_COLORS = 4, MAX_CLASSES = MAX_VERTICES / 2 };

typedef struct {
    int n;
    int k;
    int thresholds[MAX_COLORS];
    int8_t assignments[MAX_CLASSES + 1];
    Graph planes[MAX_COLORS];
} CyclicColoring;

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
    CyclicColoring coloring;
    SweepOptions options;
    SweepResult result;
    bool used[MAX_COLORS];
} Search;

static int cyclic_class(int n, int difference) {
    int reduced = difference % n;
    if (reduced < 0) {
        reduced += n;
    }
    if (reduced > n - reduced) {
        reduced = n - reduced;
    }
    return reduced;
}

static void coloring_init(CyclicColoring *coloring, int n, int k, const int *thresholds) {
    memset(coloring, 0, sizeof(*coloring));
    coloring->n = n;
    coloring->k = k;
    for (int color = 0; color < k; ++color) {
        coloring->thresholds[color] = thresholds[color];
        coloring->planes[color].n = n;
    }
    for (int distance = 0; distance <= MAX_CLASSES; ++distance) {
        coloring->assignments[distance] = -1;
    }
}

static void change_class(Graph *plane, int distance, bool add) {
    for (int u = 0; u < plane->n; ++u) {
        int v = (u + distance) % plane->n;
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

static bool triangle_in_color(const CyclicColoring *coloring, int assigned, int color) {
    for (int a = 1; a <= assigned; ++a) {
        if (coloring->assignments[a] != color) {
            continue;
        }
        for (int b = a; b <= assigned; ++b) {
            if (coloring->assignments[b] != color) {
                continue;
            }
            int completions[2] = {cyclic_class(coloring->n, a + b), b - a};
            for (int choice = 0; choice < 2; ++choice) {
                int third = completions[choice];
                if (third != 0 && third <= assigned &&
                    coloring->assignments[third] == color) {
                    return true;
                }
            }
        }
    }
    return false;
}

static bool clique_using_class(const Graph *plane, int threshold, int distance) {
    /* A newly created clique contains a newly added edge, so only those edges need roots. */
    int repetitions = distance * 2 == plane->n ? plane->n / 2 : plane->n;
    for (int u = 0; u < repetitions; ++u) {
        int v = (u + distance) % plane->n;
        uint64_t common = plane->rows[u] & plane->rows[v];
        uint64_t witness = 0;
        if (find_clique_mask(plane, common, threshold - 2, false, &witness)) {
            return true;
        }
    }
    return false;
}

static bool newly_forces_clique(const CyclicColoring *coloring, int assigned, int color) {
    int threshold = coloring->thresholds[color];
    if (threshold == 3) {
        /* The arithmetic fast path is equivalent to clique_using_class(plane, 3, assigned). */
        return triangle_in_color(coloring, assigned, color);
    }
    return clique_using_class(&coloring->planes[color], threshold, assigned);
}

static void construct_planes(const CyclicColoring *coloring, Graph *planes) {
    for (int color = 0; color < coloring->k; ++color) {
        planes[color] = (Graph){.n = coloring->n, .rows = {0}};
    }
    for (int u = 0; u < coloring->n; ++u) {
        for (int v = u + 1; v < coloring->n; ++v) {
            int distance = cyclic_class(coloring->n, v - u);
            int color = coloring->assignments[distance];
            if (color >= 0 && color < coloring->k) {
                planes[color].rows[u] |= UINT64_C(1) << v;
                planes[color].rows[v] |= UINT64_C(1) << u;
            }
        }
    }
}

static bool exact_verify(const CyclicColoring *coloring, Graph *verified_planes) {
    construct_planes(coloring, verified_planes);
    for (int u = 0; u < coloring->n; ++u) {
        for (int v = u + 1; v < coloring->n; ++v) {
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
    /* Ordered introduction selects one lossless orbit representative per equal-threshold group. */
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
        int classes = search->coloring.n / 2;
        for (int distance = 1; distance <= classes; ++distance) {
            printf("%s%d", distance == 1 ? "" : ",",
                   search->coloring.assignments[distance]);
        }
        printf("]\n");
        printf("planes (List (List Nat)):\n");
        print_planes(stdout, verified, search->coloring.k);
        fflush(stdout);
    }
}

static void dfs(Search *search, int distance) {
    int classes = search->coloring.n / 2;
    if (distance > classes) {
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
        search->coloring.assignments[distance] = (int8_t)color;
        change_class(&search->coloring.planes[color], distance, true);

        if (!newly_forces_clique(&search->coloring, distance, color)) {
            dfs(search, distance + 1);
        }

        change_class(&search->coloring.planes[color], distance, false);
        search->coloring.assignments[distance] = -1;
        if (newly_used) {
            search->used[color] = false;
        }
        if (search->result.stopped_at_first || search->result.capped) {
            return;
        }
    }
}

static SweepResult run_sweep(int n, int k, const int *thresholds,
                             const SweepOptions *options) {
    Search search = {.options = *options};
    coloring_init(&search.coloring, n, k, thresholds);
    dfs(&search, 1);
    if (!options->quiet) {
        printf("nodes: %" PRIu64 "\n", search.result.nodes);
        printf("witnesses: %" PRIu64 "\n", search.result.witnesses);
    }
    return search.result;
}

static bool differential_selftest(void) {
    Rng rng = make_rng(UINT64_C(0xd1b54a32d192ed03));
    for (int trial = 0; trial < 1000; ++trial) {
        int n = 3 + (int)rng_bounded(&rng, 10);
        int k = 2 + (int)rng_bounded(&rng, 3);
        int thresholds[MAX_COLORS] = {0};
        for (int color = 0; color < k; ++color) {
            thresholds[color] = 3 + (int)rng_bounded(&rng, 4);
        }
        CyclicColoring coloring;
        coloring_init(&coloring, n, k, thresholds);
        for (int distance = 1; distance <= n / 2; ++distance) {
            int color = (int)rng_bounded(&rng, (uint64_t)k);
            coloring.assignments[distance] = (int8_t)color;
            change_class(&coloring.planes[color], distance, true);
            bool incrementally_rejected = newly_forces_clique(&coloring, distance, color);

            Graph scratch[MAX_COLORS];
            construct_planes(&coloring, scratch);
            bool rejected_from_scratch = false;
            for (int check = 0; check < k; ++check) {
                rejected_from_scratch = rejected_from_scratch ||
                    has_clique(&scratch[check], thresholds[check], false);
            }
            if (incrementally_rejected != rejected_from_scratch) {
                fprintf(stderr,
                        "selftest: incremental/full mismatch trial=%d n=%d distance=%d\n",
                        trial, n, distance);
                return false;
            }
            if (incrementally_rejected) {
                break;
            }
        }
    }
    printf("selftest: 1000 random valid-prefix incremental/full checks passed\n");
    return true;
}

static bool sweep_selftest(const int *thresholds, int k, int n, const char *label) {
    SweepOptions options = {.all = false,
                            .print_witnesses = false,
                            .quiet = true,
                            .max_nodes = UINT64_MAX};
    SweepResult result = run_sweep(n, k, thresholds, &options);
    if (result.witnesses == 0 || result.capped) {
        fprintf(stderr, "selftest: %s sweep found no witness\n", label);
        return false;
    }
    printf("selftest: %s sweep found an exact-verified witness in %" PRIu64 " nodes\n", label,
           result.nodes);
    return true;
}

static bool capped_boundary_selftest(void) {
    const int thresholds[] = {3, 3};
    SweepOptions capped_options = {.all = false,
                                   .print_witnesses = false,
                                   .quiet = true,
                                   .max_nodes = 2};
    SweepResult capped = run_sweep(5, 2, thresholds, &capped_options);
    if (!capped.capped || capped.witnesses != 0 || capped.stopped_at_first) {
        fprintf(stderr, "selftest: capped boundary did not stop before the known witness\n");
        return false;
    }
    capped_options.max_nodes = UINT64_MAX;
    SweepResult uncapped = run_sweep(5, 2, thresholds, &capped_options);
    if (uncapped.capped || uncapped.witnesses == 0 || !uncapped.stopped_at_first) {
        fprintf(stderr, "selftest: uncapped boundary rerun missed the known witness\n");
        return false;
    }
    printf("selftest: CAPPED boundary at 2 nodes; uncapped rerun found the witness\n");
    return true;
}

static void brute_unquotiented(CyclicColoring *coloring, int distance, uint64_t *witnesses) {
    if (distance > coloring->n / 2) {
        Graph verified[MAX_COLORS];
        if (exact_verify(coloring, verified)) {
            ++*witnesses;
        }
        return;
    }
    for (int color = 0; color < coloring->k; ++color) {
        coloring->assignments[distance] = (int8_t)color;
        brute_unquotiented(coloring, distance + 1, witnesses);
    }
    coloring->assignments[distance] = -1;
}

static bool symmetry_quotient_selftest(void) {
    const int thresholds[] = {3, 3};
    CyclicColoring coloring;
    coloring_init(&coloring, 5, 2, thresholds);
    uint64_t labeled_witnesses = 0;
    brute_unquotiented(&coloring, 1, &labeled_witnesses);

    SweepOptions options = {.all = true,
                            .print_witnesses = false,
                            .quiet = true,
                            .max_nodes = UINT64_MAX};
    SweepResult quotient = run_sweep(5, 2, thresholds, &options);
    bool existence_agrees = (labeled_witnesses != 0) == (quotient.witnesses != 0);
    /* A [3,3] n=5 witness uses both colors, so each labeled orbit has size two. */
    if (quotient.capped || quotient.stopped_at_first || !existence_agrees ||
        labeled_witnesses != quotient.witnesses * 2) {
        fprintf(stderr,
                "selftest: symmetry quotient mismatch labeled=%" PRIu64
                " representatives=%" PRIu64 "\n",
                labeled_witnesses, quotient.witnesses);
        return false;
    }
    printf("selftest: symmetry quotient matched %" PRIu64
           " labeled witnesses to %" PRIu64 " orbit representative\n",
           labeled_witnesses, quotient.witnesses);
    return true;
}

static bool planted_roundtrip_selftest(void) {
    const int thresholds[] = {3, 3};
    CyclicColoring coloring;
    coloring_init(&coloring, 5, 2, thresholds);
    coloring.assignments[1] = 0;
    coloring.assignments[2] = 1;
    Graph verified[MAX_COLORS];
    if (!exact_verify(&coloring, verified)) {
        fprintf(stderr, "selftest: planted pentagon-class witness failed exact verification\n");
        return false;
    }
    printf("selftest: planted pentagon-class witness roundtrip passed\n");
    return true;
}

static bool classical_c13_selftest(void) {
    const int thresholds[] = {3, 5};
    CyclicColoring coloring;
    coloring_init(&coloring, 13, 2, thresholds);
    for (int distance = 1; distance <= 13 / 2; ++distance) {
        coloring.assignments[distance] = 1;
    }
    coloring.assignments[1] = 0;
    coloring.assignments[5] = 0;
    Graph verified[MAX_COLORS];
    if (!exact_verify(&coloring, verified)) {
        fprintf(stderr, "selftest: classical C13(1,5) split failed exact verification\n");
        return false;
    }
    printf("selftest: classical C13(1,5) split passed exact verification\n");
    return true;
}

static bool selftest(void) {
    if (!differential_selftest() || !capped_boundary_selftest() ||
        !symmetry_quotient_selftest() || !planted_roundtrip_selftest() ||
        !classical_c13_selftest()) {
        return false;
    }
    const int t33[] = {3, 3};
    if (!sweep_selftest(t33, 2, 5, "[3,3] n=5")) {
        return false;
    }
    const int t35[] = {3, 5};
    if (!sweep_selftest(t35, 2, 13, "[3,5] n=13")) {
        return false;
    }
    printf("selftest: PASS\n");
    return true;
}

static void usage(void) {
    fprintf(stderr,
            "usage: cyclic-multicolor-sweep t1,t2[,t3[,t4]] n [--all] "
            "[--max-nodes N]\n"
            "       cyclic-multicolor-sweep --selftest\n");
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--selftest") == 0) {
        return selftest() ? 0 : 1;
    }

    int thresholds[MAX_COLORS] = {0};
    int k;
    int n;
    SweepOptions options = {.all = false,
                            .print_witnesses = true,
                            .quiet = false,
                            .max_nodes = UINT64_MAX};
    /* K6 is the deliberate cap for tractable recursive clique pruning in this CPU sweep. */
    if (argc < 3 || !parse_thresholds(argv[1], thresholds, &k, MAX_COLORS, 6) ||
        !parse_int(argv[2], &n) || n < 1 || n > MAX_VERTICES) {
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
    printf(" n=%d\n", n);
    printf("symmetry: equal-threshold colors introduced in index order; counts are orbit "
           "representatives\n");
    struct timespec start;
    struct timespec end;
    timespec_get(&start, TIME_UTC);
    SweepResult result = run_sweep(n, k, thresholds, &options);
    timespec_get(&end, TIME_UTC);
    printf("elapsed seconds: %.6f\n", elapsed_seconds(start, end));
    if (result.capped) {
        printf("verdict: CAPPED (node budget reached; search incomplete)\n");
    } else if (result.stopped_at_first) {
        printf("verdict: WITNESS (found and exact-verified; search stopped at first)\n");
    } else {
        printf("verdict: EXHAUSTED (%s in the symmetry-reduced cyclic family)\n",
               result.witnesses == 0 ? "no witnesses" : "all representatives counted");
    }
    if (result.capped) {
        return 3;
    }
    return result.witnesses == 0 ? 1 : 0;
}
