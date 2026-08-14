/*
 * Build: cc -std=c11 -O2 -Wall -Wextra -Werror -o multicolor-search LeanLearning/Ramsey/tools/multicolor-search.c
 */

#include <errno.h>
#include <float.h>
#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "ramsey_common.h"

enum { MAX_COLORS = 4, MAX_EDGES = MAX_VERTICES * (MAX_VERTICES - 1) / 2 };

typedef struct {
    int n;
    int k;
    int thresholds[MAX_COLORS];
    Graph planes[MAX_COLORS];
    uint8_t colors[MAX_EDGES];
} Coloring;

typedef struct {
    int restarts;
    uint64_t max_iters;
    uint64_t seed;
    uint64_t tabu_tenure;
    double temperature;
} SearchOptions;

typedef struct {
    bool found;
    uint64_t best_objective;
    uint64_t iterations;
    int restarts_run;
    Coloring best;
} SearchResult;

typedef struct {
    int edge;
    int old_color;
    int new_color;
    uint64_t objective;
    double score;
    bool valid;
} Move;

static int edge_index(int n, int u, int v) {
    return u * (2 * n - u - 1) / 2 + v - u - 1;
}

static void edge_endpoints(int n, int edge, int *u, int *v) {
    int row = 0;
    int width = n - 1;
    while (edge >= width) {
        edge -= width;
        ++row;
        --width;
    }
    *u = row;
    *v = row + edge + 1;
}

static void coloring_clear(Coloring *coloring, int n, int k, const int *thresholds) {
    memset(coloring, 0, sizeof(*coloring));
    coloring->n = n;
    coloring->k = k;
    for (int color = 0; color < k; ++color) {
        coloring->thresholds[color] = thresholds[color];
        coloring->planes[color].n = n;
    }
}

static void set_edge_color(Coloring *coloring, int u, int v, int color) {
    int edge = edge_index(coloring->n, u, v);
    int old_color = coloring->colors[edge];
    uint64_t u_bit = UINT64_C(1) << u;
    uint64_t v_bit = UINT64_C(1) << v;
    coloring->planes[old_color].rows[u] &= ~v_bit;
    coloring->planes[old_color].rows[v] &= ~u_bit;
    coloring->planes[color].rows[u] |= v_bit;
    coloring->planes[color].rows[v] |= u_bit;
    coloring->colors[edge] = (uint8_t)color;
}

static void random_coloring(Coloring *coloring, int n, int k, const int *thresholds, Rng *rng) {
    coloring_clear(coloring, n, k, thresholds);
    for (int u = 0; u < n; ++u) {
        for (int v = u + 1; v < n; ++v) {
            set_edge_color(coloring, u, v, (int)rng_bounded(rng, (uint64_t)k));
        }
    }
}

static uint64_t cliques_through_edge(const Coloring *coloring, int color, int u, int v) {
    const Graph *plane = &coloring->planes[color];
    uint64_t common = plane->rows[u] & plane->rows[v];
    return count_cliques_mask(plane, common, coloring->thresholds[color] - 2, false);
}

static uint64_t full_objective(const Coloring *coloring) {
    uint64_t objective = 0;
    for (int color = 0; color < coloring->k; ++color) {
        objective += count_cliques(&coloring->planes[color], coloring->thresholds[color], false);
    }
    return objective;
}

static bool exact_gate(const Coloring *coloring) {
    for (int u = 0; u < coloring->n; ++u) {
        for (int v = u + 1; v < coloring->n; ++v) {
            int edge = edge_index(coloring->n, u, v);
            int owner = coloring->colors[edge];
            int covered = 0;
            for (int color = 0; color < coloring->k; ++color) {
                bool present = ((coloring->planes[color].rows[u] >> v) & UINT64_C(1)) != 0;
                covered += present ? 1 : 0;
                if (present && color != owner) {
                    return false;
                }
            }
            if (owner < 0 || owner >= coloring->k || covered != 1) {
                return false;
            }
        }
    }
    return full_objective(coloring) == 0;
}

static void print_planes(FILE *stream, const Coloring *coloring) {
    fprintf(stream, "[\n");
    for (int color = 0; color < coloring->k; ++color) {
        fprintf(stream, "  [");
        for (int u = 0; u < coloring->n; ++u) {
            fprintf(stream, "%" PRIu64 "%s", upper_row(&coloring->planes[color], u),
                    u + 1 == coloring->n ? "]" : ", ");
        }
        fprintf(stream, "%s\n", color + 1 == coloring->k ? "" : ",");
    }
    fprintf(stream, "]\n");
}

static Move choose_move(const Coloring *coloring, uint64_t objective, uint64_t iteration,
                        uint64_t best_objective, const uint64_t tabu[MAX_EDGES][MAX_COLORS],
                        double temperature, Rng *rng) {
    Move best = {.valid = false};
    int edges = coloring->n * (coloring->n - 1) / 2;
    for (int edge = 0; edge < edges; ++edge) {
        int u;
        int v;
        edge_endpoints(coloring->n, edge, &u, &v);
        int old_color = coloring->colors[edge];
        uint64_t removed = cliques_through_edge(coloring, old_color, u, v);
        for (int new_color = 0; new_color < coloring->k; ++new_color) {
            if (new_color == old_color) {
                continue;
            }
            uint64_t added = cliques_through_edge(coloring, new_color, u, v);
            uint64_t next_objective = objective - removed + added;
            bool aspiration = next_objective < best_objective;
            if (tabu[edge][new_color] > iteration && !aspiration) {
                continue;
            }
            double noise = temperature * (2.0 * rng_unit(rng) - 1.0);
            double score = (double)next_objective + noise;
            if (!best.valid || score < best.score ||
                (score == best.score && rng_bounded(rng, 2) == 0)) {
                best = (Move){.edge = edge,
                              .old_color = old_color,
                              .new_color = new_color,
                              .objective = next_objective,
                              .score = score,
                              .valid = true};
            }
        }
    }
    return best;
}

static SearchResult search(int n, int k, const int *thresholds, const SearchOptions *options) {
    SearchResult result = {.found = false, .best_objective = UINT64_MAX};
    Rng rng = make_rng(options->seed);
    for (int restart = 0; restart < options->restarts; ++restart) {
        Coloring coloring;
        uint64_t tabu[MAX_EDGES][MAX_COLORS] = {{0}};
        random_coloring(&coloring, n, k, thresholds, &rng);
        uint64_t objective = full_objective(&coloring);
        uint64_t last_improvement = 0;
        uint64_t stall_limit = options->max_iters / 4;
        if (stall_limit < 1000 && options->max_iters >= 1000) {
            stall_limit = 1000;
        }
        if (stall_limit == 0) {
            stall_limit = options->max_iters;
        }
        ++result.restarts_run;
        if (objective < result.best_objective) {
            result.best_objective = objective;
            result.best = coloring;
            printf("best objective=%" PRIu64 " restart=%d iteration=0\n", objective, restart);
            fflush(stdout);
        }
        for (uint64_t iteration = 1; iteration <= options->max_iters; ++iteration) {
            if (objective == 0) {
                if (exact_gate(&coloring)) {
                    result.found = true;
                    result.best_objective = 0;
                    result.best = coloring;
                    return result;
                }
                break;
            }
            Move move = choose_move(&coloring, objective, iteration, result.best_objective, tabu,
                                    options->temperature, &rng);
            if (!move.valid) {
                break;
            }
            int u;
            int v;
            edge_endpoints(n, move.edge, &u, &v);
            set_edge_color(&coloring, u, v, move.new_color);
            uint64_t jitter = rng_bounded(&rng, options->tabu_tenure / 3 + 1);
            uint64_t duration = options->tabu_tenure;
            if (jitter > UINT64_MAX - duration) {
                duration = UINT64_MAX;
            } else {
                duration += jitter;
            }
            tabu[move.edge][move.old_color] =
                duration > UINT64_MAX - iteration ? UINT64_MAX : iteration + duration;
            objective = move.objective;
            ++result.iterations;
            if (objective < result.best_objective) {
                result.best_objective = objective;
                result.best = coloring;
                last_improvement = iteration;
                printf("best objective=%" PRIu64 " restart=%d iteration=%" PRIu64 "\n",
                       objective, restart, iteration);
                fflush(stdout);
            }
            if (objective == 0 && exact_gate(&coloring)) {
                result.found = true;
                result.best = coloring;
                return result;
            }
            if (iteration - last_improvement >= stall_limit) {
                break;
            }
        }
    }
    result.best_objective = full_objective(&result.best);
    return result;
}

static bool differential_selftest(void) {
    Rng rng = {.state = UINT64_C(0xd1b54a32d192ed03)};
    for (int trial = 0; trial < 600; ++trial) {
        int n = 4 + (int)rng_bounded(&rng, 7);
        int k = 2 + (int)rng_bounded(&rng, 3);
        int thresholds[MAX_COLORS] = {0};
        for (int color = 0; color < k; ++color) {
            thresholds[color] = 3 + (int)rng_bounded(&rng, (uint64_t)(n < 5 ? n - 2 : 3));
        }
        Coloring coloring;
        random_coloring(&coloring, n, k, thresholds, &rng);
        uint64_t before = full_objective(&coloring);
        int edges = n * (n - 1) / 2;
        int edge = (int)rng_bounded(&rng, (uint64_t)edges);
        int u;
        int v;
        edge_endpoints(n, edge, &u, &v);
        int old_color = coloring.colors[edge];
        int new_color = (old_color + 1 + (int)rng_bounded(&rng, (uint64_t)(k - 1))) % k;
        uint64_t removed = cliques_through_edge(&coloring, old_color, u, v);
        uint64_t added = cliques_through_edge(&coloring, new_color, u, v);
        set_edge_color(&coloring, u, v, new_color);
        uint64_t after = full_objective(&coloring);
        if (before - removed + added != after) {
            fprintf(stderr, "selftest: delta mismatch at trial %d\n", trial);
            return false;
        }
    }
    printf("selftest: 600 random incremental/full recount checks passed\n");
    return true;
}

static bool search_selftest(const int *thresholds, int k, int n, uint64_t seed,
                            const char *label) {
    SearchOptions options = {.restarts = 32,
                             .max_iters = 10000,
                             .seed = seed,
                             .tabu_tenure = 7,
                             .temperature = 0.7};
    SearchResult result = search(n, k, thresholds, &options);
    if (!result.found || !exact_gate(&result.best)) {
        fprintf(stderr, "selftest: %s search failed, best=%" PRIu64 "\n", label,
                result.best_objective);
        return false;
    }
    printf("selftest: %s random-start search found and exact-verified a witness in %" PRIu64
           " iterations\n",
           label, result.iterations);
    return true;
}

static bool boundary_selftest(void) {
    const int thresholds[] = {3, 3, 3, 3};
    Rng rng = make_rng(UINT64_C(0xbb67ae8584caa73b));
    Coloring coloring;
    random_coloring(&coloring, MAX_VERTICES, 4, thresholds, &rng);
    int edges = MAX_VERTICES * (MAX_VERTICES - 1) / 2;
    for (int edge = 0; edge < edges; ++edge) {
        int u;
        int v;
        edge_endpoints(MAX_VERTICES, edge, &u, &v);
        if (edge_index(MAX_VERTICES, u, v) != edge) {
            fprintf(stderr, "selftest: n=64 edge round-trip failed at edge %d\n", edge);
            return false;
        }
    }
    int last_u;
    int last_v;
    edge_endpoints(MAX_VERTICES, edges - 1, &last_u, &last_v);
    uint64_t objective = full_objective(&coloring);
    if (last_u != 62 || last_v != 63 || upper_row(&coloring.planes[0], 63) != 0 ||
        objective == 0 || exact_gate(&coloring)) {
        fprintf(stderr, "selftest: n=64 boundary validation failed\n");
        return false;
    }
    FILE *sink = tmpfile();
    if (sink == NULL) {
        fprintf(stderr, "selftest: could not open n=64 print sink\n");
        return false;
    }
    print_planes(sink, &coloring);
    if (fclose(sink) != 0) {
        fprintf(stderr, "selftest: could not close n=64 print sink\n");
        return false;
    }
    printf("selftest: n=64 objective, exact gate, print, and all edge round-trips passed\n");
    return true;
}

static bool representation_gate_selftest(void) {
    const int thresholds[] = {3, 3};
    Rng rng = make_rng(UINT64_C(0x3c6ef372fe94f82b));
    Coloring coloring;
    random_coloring(&coloring, 2, 2, thresholds, &rng);
    if (!exact_gate(&coloring)) {
        fprintf(stderr, "selftest: valid small coloring failed exact gate\n");
        return false;
    }
    int owner = coloring.colors[0];
    int other = 1 - owner;
    coloring.planes[other].rows[0] |= UINT64_C(1) << 1;
    coloring.planes[other].rows[1] |= UINT64_C(1);
    if (exact_gate(&coloring)) {
        fprintf(stderr, "selftest: duplicate edge ownership passed exact gate\n");
        return false;
    }
    for (int color = 0; color < coloring.k; ++color) {
        coloring.planes[color].rows[0] &= ~(UINT64_C(1) << 1);
        coloring.planes[color].rows[1] &= ~UINT64_C(1);
    }
    if (exact_gate(&coloring)) {
        fprintf(stderr, "selftest: uncovered edge passed exact gate\n");
        return false;
    }
    printf("selftest: exact gate rejected duplicate ownership and missing coverage\n");
    return true;
}

static bool selftest(void) {
    if (!differential_selftest()) {
        return false;
    }
    const int t33[] = {3, 3};
    if (!search_selftest(t33, 2, 5, UINT64_C(0x123456789abcdef), "[3,3] n=5")) {
        return false;
    }
    const int t333[] = {3, 3, 3};
    if (!search_selftest(t333, 3, 11, UINT64_C(0xfedcba987654321), "[3,3,3] n=11")) {
        return false;
    }
    const int t3333[] = {3, 3, 3, 3};
    if (!search_selftest(t3333, 4, 12, UINT64_C(0x6a09e667f3bcc909),
                         "[3,3,3,3] n=12")) {
        return false;
    }
    if (!boundary_selftest() || !representation_gate_selftest()) {
        return false;
    }
    Rng rng = {.state = UINT64_C(0x94d049bb133111eb)};
    Coloring planted;
    random_coloring(&planted, 7, 3, t333, &rng);
    set_edge_color(&planted, 0, 1, 0);
    set_edge_color(&planted, 0, 2, 0);
    set_edge_color(&planted, 1, 2, 0);
    if (full_objective(&planted) == 0) {
        fprintf(stderr, "selftest: planted monochromatic triangle was not rejected\n");
        return false;
    }
    printf("selftest: planted monochromatic clique gives nonzero objective\n");
    printf("selftest: PASS\n");
    return true;
}

static bool parse_thresholds(const char *text, int *thresholds, int *k) {
    size_t length = strlen(text);
    if (length == 0 || length >= 128) {
        return false;
    }
    char copy[128];
    memcpy(copy, text, length + 1);
    int count = 0;
    char *part = copy;
    for (char *cursor = copy;; ++cursor) {
        if (*cursor != ',' && *cursor != '\0') {
            continue;
        }
        char delimiter = *cursor;
        *cursor = '\0';
        if (count == MAX_COLORS || *part == '\0' || !parse_int(part, &thresholds[count]) ||
            thresholds[count] < 3) {
            return false;
        }
        ++count;
        if (delimiter == '\0') {
            break;
        }
        part = cursor + 1;
    }
    if (count < 2) {
        return false;
    }
    *k = count;
    return true;
}

static bool parse_double_value(const char *text, double *value) {
    char *end = NULL;
    if (*text == '-' || *text == '\0') {
        return false;
    }
    errno = 0;
    double parsed = strtod(text, &end);
    if (errno != 0 || end == text || *end != '\0' || parsed != parsed || parsed < 0.0 ||
        parsed > DBL_MAX) {
        return false;
    }
    *value = parsed;
    return true;
}

static void usage(void) {
    fprintf(stderr,
            "usage: multicolor-search t1,t2[,t3[,t4]] n [--restarts N] [--max-iters N] "
            "[--rng-seed S] [--tabu-tenure T] [--temperature X]\n"
            "       multicolor-search --selftest\n");
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--selftest") == 0) {
        return selftest() ? 0 : 1;
    }
    int thresholds[MAX_COLORS] = {0};
    int k;
    int n;
    SearchOptions options = {.restarts = 100,
                             .max_iters = 100000,
                             .seed = 1,
                             .tabu_tenure = 13,
                             .temperature = 0.7};
    if (argc < 3 || !parse_thresholds(argv[1], thresholds, &k) || !parse_int(argv[2], &n) ||
        n < 1 || n > MAX_VERTICES) {
        usage();
        return 2;
    }
    for (int arg = 3; arg < argc; arg += 2) {
        if (arg + 1 == argc) {
            usage();
            return 2;
        }
        if (strcmp(argv[arg], "--restarts") == 0) {
            if (!parse_int(argv[arg + 1], &options.restarts) || options.restarts < 1) {
                usage();
                return 2;
            }
        } else if (strcmp(argv[arg], "--max-iters") == 0) {
            if (!parse_u64(argv[arg + 1], &options.max_iters) || options.max_iters == 0) {
                usage();
                return 2;
            }
        } else if (strcmp(argv[arg], "--rng-seed") == 0) {
            if (!parse_u64(argv[arg + 1], &options.seed)) {
                usage();
                return 2;
            }
        } else if (strcmp(argv[arg], "--tabu-tenure") == 0) {
            if (!parse_u64(argv[arg + 1], &options.tabu_tenure) || options.tabu_tenure == 0) {
                usage();
                return 2;
            }
        } else if (strcmp(argv[arg], "--temperature") == 0) {
            if (!parse_double_value(argv[arg + 1], &options.temperature)) {
                usage();
                return 2;
            }
        } else {
            usage();
            return 2;
        }
    }
    struct timespec start;
    struct timespec end;
    timespec_get(&start, TIME_UTC);
    SearchResult result = search(n, k, thresholds, &options);
    timespec_get(&end, TIME_UTC);
    printf("target: [");
    for (int color = 0; color < k; ++color) {
        printf("%d%s", thresholds[color], color + 1 == k ? "]" : ",");
    }
    printf(" n=%d\n", n);
    printf("restarts: %d\n", result.restarts_run);
    printf("iterations: %" PRIu64 "\n", result.iterations);
    printf("best objective: %" PRIu64 "\n", result.best_objective);
    printf("elapsed seconds: %.6f\n", elapsed_seconds(start, end));
    printf("verdict: %s\n", result.found ? "witness found and exact-verified" : "not found");
    if (result.found) {
        printf("planes (List (List Nat)):\n");
        print_planes(stdout, &result.best);
    }
    return result.found ? 0 : 1;
}
