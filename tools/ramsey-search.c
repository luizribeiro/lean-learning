/*
 * Build: cc -std=c11 -O2 -Wall -Wextra -Werror -o ramsey-search tools/ramsey-search.c
 */

#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "ramsey_common.h"

typedef struct {
    uint64_t graph_cliques;
    uint64_t complement_cliques;
} Objective;

typedef struct {
    int s;
    int t;
    int n;
    uint64_t restarts;
    uint64_t max_iters;
    uint64_t rng_seed;
    uint64_t tabu_tenure;
    uint64_t seed_perturb;
    double temperature;
    uint64_t s_weight;
    uint64_t t_weight;
    const char *seed_file;
    bool triangle_free_hunt;
} Options;

typedef struct {
    uint64_t state;
} Rng;

typedef struct {
    Graph best_graph;
    Objective best_objective;
    uint64_t iterations;
    uint64_t best_iteration;
    uint64_t best_restart;
    uint64_t tabu_reversals;
    int best_sample_independence;
    bool found;
} SearchResult;

typedef struct {
    int u;
    int v;
} VertexPair;

typedef struct {
    int u;
    int v;
    int64_t s_delta;
    int64_t t_delta;
    double score;
    bool found;
} Move;

typedef struct {
    uint64_t vertices;
    int size;
} IndependentSet;

typedef struct {
    int u;
    int v;
    bool add;
    double score;
    bool found;
} TriangleFreeMove;

static uint64_t tabu_expiry(uint64_t tabu_until[MAX_VERTICES][MAX_VERTICES], int u, int v) {
    int low = u < v ? u : v;
    int high = u < v ? v : u;
    return tabu_until[low][high];
}

static void set_tabu_expiry(uint64_t tabu_until[MAX_VERTICES][MAX_VERTICES], int u, int v,
                            uint64_t expiry) {
    int low = u < v ? u : v;
    int high = u < v ? v : u;
    tabu_until[low][high] = expiry;
}

static Rng make_rng(uint64_t seed) {
    /* Xorshift64's zero state is absorbing, so zero selects a fixed nonzero state. */
    return (Rng){.state = seed == 0 ? UINT64_C(0x9e3779b97f4a7c15) : seed};
}

static uint64_t rng_next(Rng *rng) {
    uint64_t x = rng->state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    rng->state = x;
    return x * UINT64_C(2685821657736338717);
}

static double rng_unit(Rng *rng) {
    return (double)(rng_next(rng) >> 11) * (1.0 / 9007199254740992.0);
}

static Objective objective(const Graph *graph, int s, int t) {
    Objective value;
    value.graph_cliques = count_cliques(graph, s, false);
    value.complement_cliques = count_cliques(graph, t, true);
    return value;
}

static uint64_t weighted_objective(Objective value, const Options *options) {
    return options->s_weight * value.graph_cliques +
           options->t_weight * value.complement_cliques;
}

static int64_t edge_delta(const Graph *graph, int u, int v, int size, bool complement) {
    uint64_t common = graph_neighbors(graph, u, complement) &
                      graph_neighbors(graph, v, complement);
    /* XOR with complement selects whether flipping removes or creates relation cliques. */
    bool relation_has_edge = ((graph->rows[u] >> v) & UINT64_C(1)) != (uint64_t)complement;
    uint64_t containing = count_cliques_mask(graph, common, size - 2, complement);
    return relation_has_edge ? -(int64_t)containing : (int64_t)containing;
}

static void flip_edge(Graph *graph, int u, int v) {
    uint64_t u_bit = UINT64_C(1) << u;
    uint64_t v_bit = UINT64_C(1) << v;
    graph->rows[u] ^= v_bit;
    graph->rows[v] ^= u_bit;
}

static Graph random_graph(int n, Rng *rng) {
    Graph graph = {.n = n, .rows = {0}};
    for (int u = 0; u < n; ++u) {
        for (int v = u + 1; v < n; ++v) {
            if ((rng_next(rng) & 1) != 0) {
                flip_edge(&graph, u, v);
            }
        }
    }
    return graph;
}

static VertexPair random_vertex_pair(int n, Rng *rng) {
    int u = (int)(rng_next(rng) % (uint64_t)n);
    int v = (int)(rng_next(rng) % (uint64_t)(n - 1));
    if (v >= u) {
        ++v;
    }
    return (VertexPair){.u = u, .v = v};
}

static uint64_t brute_count_cliques(const Graph *graph, int size, bool complement) {
    uint64_t count = 0;
    uint64_t limit = UINT64_C(1) << graph->n;

    for (uint64_t set = 0; set < limit; ++set) {
        if (__builtin_popcountll(set) != size) {
            continue;
        }
        bool clique = true;
        uint64_t vertices = set;
        while (vertices != 0 && clique) {
            int vertex = __builtin_ctzll(vertices);
            uint64_t rest = vertices & (vertices - 1);
            uint64_t others = rest;
            while (others != 0) {
                int other = __builtin_ctzll(others);
                bool edge = ((graph->rows[vertex] >> other) & UINT64_C(1)) != 0;
                bool adjacent = complement ? !edge : edge;
                if (!adjacent) {
                    clique = false;
                    break;
                }
                others &= others - 1;
            }
            vertices = rest;
        }
        count += clique ? 1 : 0;
    }
    return count;
}

static bool parse_double(const char *text, double *value) {
    char *end = NULL;
    errno = 0;
    double parsed = strtod(text, &end);
    if (errno != 0 || end == text || *end != '\0' || !isfinite(parsed) || parsed < 0.0) {
        fprintf(stderr, "invalid non-negative finite number: %s\n", text);
        return false;
    }
    *value = parsed;
    return true;
}

static char *read_file(const char *path) {
    FILE *file = fopen(path, "rb");
    if (file == NULL) {
        fprintf(stderr, "cannot open %s: %s\n", path, strerror(errno));
        return NULL;
    }
    if (fseek(file, 0, SEEK_END) != 0) {
        fclose(file);
        return NULL;
    }
    long length = ftell(file);
    if (length < 0 || fseek(file, 0, SEEK_SET) != 0) {
        fclose(file);
        return NULL;
    }
    char *contents = malloc((size_t)length + 1);
    if (contents == NULL) {
        fclose(file);
        return NULL;
    }
    size_t read = fread(contents, 1, (size_t)length, file);
    fclose(file);
    if (read != (size_t)length) {
        free(contents);
        return NULL;
    }
    contents[length] = '\0';
    return contents;
}

static bool load_upper_rows(const char *path, int n, Graph *graph) {
    char *contents = read_file(path);
    if (contents == NULL) {
        return false;
    }
    char *cursor = strchr(contents, '[');
    if (cursor != NULL) {
        ++cursor;
    } else {
        cursor = contents;
    }

    uint64_t upper[MAX_VERTICES] = {0};
    int count = 0;
    while (*cursor != '\0' && *cursor != ']' && count < n) {
        while (*cursor != '\0' && *cursor != ']' && (*cursor < '0' || *cursor > '9')) {
            ++cursor;
        }
        if (*cursor == '\0' || *cursor == ']') {
            break;
        }
        char *end = NULL;
        errno = 0;
        unsigned long long value = strtoull(cursor, &end, 10);
        if (errno != 0 || end == cursor) {
            free(contents);
            return false;
        }
        upper[count++] = (uint64_t)value;
        cursor = end;
    }
    free(contents);
    if (count != n) {
        fprintf(stderr, "%s contains %d row masks; expected %d\n", path, count, n);
        return false;
    }

    *graph = (Graph){.n = n, .rows = {0}};
    for (int u = 0; u < n; ++u) {
        for (int v = u + 1; v < n; ++v) {
            if (((upper[u] >> v) & UINT64_C(1)) != 0) {
                flip_edge(graph, u, v);
            }
        }
    }
    return true;
}

static Graph paley_seventeen(void) {
    Graph graph = {.n = 17, .rows = {0}};
    bool residue[17] = {false};
    for (int x = 1; x < 17; ++x) {
        residue[(x * x) % 17] = true;
    }
    for (int u = 0; u < 17; ++u) {
        for (int v = u + 1; v < 17; ++v) {
            if (residue[(v - u) % 17]) {
                flip_edge(&graph, u, v);
            }
        }
    }
    return graph;
}

static bool randomized_count_selftest(Rng *rng) {
    for (int trial = 0; trial < 500; ++trial) {
        int n = 4 + (int)(rng_next(rng) % 9);
        Graph graph = random_graph(n, rng);
        int s = 2 + (int)(rng_next(rng) % (uint64_t)(n < 5 ? n - 1 : 4));
        int t = 2 + (int)(rng_next(rng) % (uint64_t)(n < 5 ? n - 1 : 4));

        uint64_t graph_fast = count_cliques(&graph, s, false);
        uint64_t graph_brute = brute_count_cliques(&graph, s, false);
        uint64_t complement_fast = count_cliques(&graph, t, true);
        uint64_t complement_brute = brute_count_cliques(&graph, t, true);
        if (graph_fast != graph_brute || complement_fast != complement_brute) {
            fprintf(stderr, "selftest count mismatch at trial %d\n", trial);
            return false;
        }

        VertexPair pair = random_vertex_pair(n, rng);
        int64_t graph_delta = edge_delta(&graph, pair.u, pair.v, s, false);
        int64_t complement_delta = edge_delta(&graph, pair.u, pair.v, t, true);
        flip_edge(&graph, pair.u, pair.v);
        uint64_t graph_after = brute_count_cliques(&graph, s, false);
        uint64_t complement_after = brute_count_cliques(&graph, t, true);
        if ((int64_t)graph_fast + graph_delta != (int64_t)graph_after ||
            (int64_t)complement_fast + complement_delta != (int64_t)complement_after) {
            fprintf(stderr, "selftest delta mismatch at trial %d\n", trial);
            return false;
        }
    }
    printf("selftest: 500 randomized fast/brute-force count and edge-delta checks passed\n");
    return true;
}

static void perturb_graph(Graph *graph, uint64_t flips, Rng *rng) {
    for (uint64_t i = 0; i < flips; ++i) {
        VertexPair pair = random_vertex_pair(graph->n, rng);
        flip_edge(graph, pair.u, pair.v);
    }
}

static Graph restart_graph(const Options *options, const Graph *seed_graph, uint64_t restart,
                           Rng *rng) {
    if (seed_graph == NULL) {
        return random_graph(options->n, rng);
    }
    Graph graph = *seed_graph;
    perturb_graph(&graph, options->seed_perturb + restart, rng);
    return graph;
}

static Move select_best_move(const Graph *graph, Objective current, const Options *options,
                             uint64_t tabu_until[MAX_VERTICES][MAX_VERTICES],
                             uint64_t iteration, uint64_t global_best, Rng *rng) {
    Move best = {.u = -1, .v = -1, .score = 0.0, .found = false};
    for (int u = 0; u < options->n; ++u) {
        for (int v = u + 1; v < options->n; ++v) {
            int64_t s_delta = edge_delta(graph, u, v, options->s, false);
            int64_t t_delta = edge_delta(graph, u, v, options->t, true);
            Objective next = {
                .graph_cliques = (uint64_t)((int64_t)current.graph_cliques + s_delta),
                .complement_cliques =
                    (uint64_t)((int64_t)current.complement_cliques + t_delta)};
            uint64_t next_weighted = weighted_objective(next, options);
            if (tabu_expiry(tabu_until, u, v) > iteration && next_weighted >= global_best) {
                continue;
            }
            double score = (double)next_weighted + options->temperature * rng_unit(rng);
            if (!best.found || score < best.score ||
                (score == best.score && (rng_next(rng) & 1) != 0)) {
                best = (Move){.u = u,
                              .v = v,
                              .s_delta = s_delta,
                              .t_delta = t_delta,
                              .score = score,
                              .found = true};
            }
        }
    }
    return best;
}

static bool record_best_and_check_found(SearchResult *result, const Graph *graph,
                                        Objective current, const Options *options,
                                        uint64_t restart, uint64_t *global_best) {
    uint64_t current_weighted = weighted_objective(current, options);
    if (current_weighted < *global_best) {
        *global_best = current_weighted;
        result->best_graph = *graph;
        result->best_objective = current;
        result->best_iteration = result->iterations;
        result->best_restart = restart;
        printf("best=%" PRIu64 " (K%d=%" PRIu64 ", complement K%d=%" PRIu64
               ") restart=%" PRIu64 " iteration=%" PRIu64 "\n",
               *global_best, options->s, current.graph_cliques, options->t,
               current.complement_cliques, restart, result->iterations);
        fflush(stdout);
    }
    result->found = current_weighted == 0;
    return result->found;
}

static SearchResult tabu_search(const Options *options, const Graph *seed_graph) {
    Rng rng = make_rng(options->rng_seed);
    SearchResult result = {0};
    result.best_objective = (Objective){UINT64_MAX, UINT64_MAX};
    uint64_t global_best = UINT64_MAX;

    for (uint64_t restart = 0; restart < options->restarts; ++restart) {
        Graph graph = restart_graph(options, seed_graph, restart, &rng);
        Objective current = objective(&graph, options->s, options->t);
        uint64_t tabu_until[MAX_VERTICES][MAX_VERTICES] = {{0}};
        if (record_best_and_check_found(&result, &graph, current, options, restart,
                                        &global_best)) {
            return result;
        }
        for (uint64_t local_iter = 0; local_iter < options->max_iters; ++local_iter) {
            uint64_t iteration = result.iterations;
            Move move = select_best_move(&graph, current, options, tabu_until, iteration,
                                         global_best, &rng);
            if (!move.found) {
                break;
            }
            flip_edge(&graph, move.u, move.v);
            current.graph_cliques =
                (uint64_t)((int64_t)current.graph_cliques + move.s_delta);
            current.complement_cliques =
                (uint64_t)((int64_t)current.complement_cliques + move.t_delta);
            uint64_t jitter = options->tabu_tenure == 0
                                  ? 0
                                  : rng_next(&rng) % (options->tabu_tenure / 2 + 1);
            set_tabu_expiry(tabu_until, move.u, move.v,
                            iteration + options->tabu_tenure + jitter + 1);
            ++result.iterations;
            if (record_best_and_check_found(&result, &graph, current, options, restart,
                                            &global_best)) {
                return result;
            }
        }
    }
    return result;
}

static int previous_triangle_ramsey(int t) {
    static const int values[] = {0, 0, 0, 6, 9, 14, 18, 23, 28, 36};
    return t >= 1 && t <= 10 ? values[t - 1] : 0;
}

static void degree_window(int t, int n, int *minimum, int *maximum) {
    int previous = previous_triangle_ramsey(t);
    *minimum = previous == 0 ? 0 : n - previous;
    if (*minimum < 0) {
        *minimum = 0;
    }
    *maximum = t - 1 < n - 1 ? t - 1 : n - 1;
}

static int graph_degree(const Graph *graph, int vertex) {
    return __builtin_popcountll(graph->rows[vertex]);
}

static int degree_penalty_value(int degree, int minimum, int maximum) {
    if (degree < minimum) {
        int deficit = minimum - degree;
        return deficit * deficit;
    }
    if (degree > maximum) {
        int excess = degree - maximum;
        return excess * excess;
    }
    return 0;
}

static int edge_degree_penalty_delta(const Graph *graph, int u, int v, bool add,
                                     int minimum, int maximum) {
    int u_degree = graph_degree(graph, u);
    int v_degree = graph_degree(graph, v);
    int change = add ? 1 : -1;
    return degree_penalty_value(u_degree + change, minimum, maximum) -
           degree_penalty_value(u_degree, minimum, maximum) +
           degree_penalty_value(v_degree + change, minimum, maximum) -
           degree_penalty_value(v_degree, minimum, maximum);
}

static int random_set_vertex(uint64_t set, Rng *rng) {
    int rank = (int)(rng_next(rng) % (uint64_t)__builtin_popcountll(set));
    while (rank-- > 0) {
        set &= set - 1;
    }
    return __builtin_ctzll(set);
}

static IndependentSet augment_independent_set(const Graph *graph, IndependentSet independent) {
    /* A 1-for-2 augmenting swap replaces one chosen vertex by two compatible vertices. */
    bool changed = true;
    while (changed) {
        changed = false;
        uint64_t chosen = independent.vertices;
        while (chosen != 0 && !changed) {
            int removed = __builtin_ctzll(chosen);
            uint64_t base = independent.vertices & ~(UINT64_C(1) << removed);
            uint64_t available = full_mask(graph->n) & ~base;
            uint64_t scan = base;
            while (scan != 0) {
                int vertex = __builtin_ctzll(scan);
                available &= ~graph->rows[vertex];
                scan &= scan - 1;
            }
            available &= ~(UINT64_C(1) << removed);
            uint64_t firsts = available;
            while (firsts != 0) {
                int first = __builtin_ctzll(firsts);
                uint64_t lower = first == 63 ? UINT64_MAX
                                             : (UINT64_C(1) << (first + 1)) - 1;
                uint64_t seconds = available & ~graph->rows[first] & ~lower;
                if (seconds != 0) {
                    int second = __builtin_ctzll(seconds);
                    independent.vertices = base | (UINT64_C(1) << first) |
                                           (UINT64_C(1) << second);
                    ++independent.size;
                    changed = true;
                    break;
                }
                firsts &= firsts - 1;
            }
            chosen &= chosen - 1;
        }
    }
    return independent;
}

static IndependentSet sample_independent_set(const Graph *graph, Rng *rng) {
    IndependentSet independent = {.vertices = 0, .size = 0};
    uint64_t candidates = full_mask(graph->n);
    while (candidates != 0) {
        int vertex = random_set_vertex(candidates, rng);
        independent.vertices |= UINT64_C(1) << vertex;
        ++independent.size;
        candidates &= ~graph->rows[vertex] & ~(UINT64_C(1) << vertex);
    }
    return augment_independent_set(graph, independent);
}

static IndependentSet largest_sampled_independent_set(const Graph *graph, int samples, Rng *rng) {
    IndependentSet best = {0};
    for (int sample = 0; sample < samples; ++sample) {
        IndependentSet current = sample_independent_set(graph, rng);
        if (current.size > best.size) {
            best = current;
        }
    }
    return best;
}

static Graph random_triangle_free_graph(int n, int t, Rng *rng) {
    Graph graph = {.n = n, .rows = {0}};
    int minimum;
    int maximum;
    degree_window(t, n, &minimum, &maximum);
    int target = (minimum + maximum + 1) / 2;
    /* The n*n*30 growth budget was tuned empirically for the current target sizes. */
    for (int pass = 0; pass < n * n * 30; ++pass) {
        VertexPair pair = random_vertex_pair(n, rng);
        if (((graph.rows[pair.u] >> pair.v) & 1) != 0 ||
            (graph.rows[pair.u] & graph.rows[pair.v]) != 0) {
            continue;
        }
        int du = graph_degree(&graph, pair.u);
        int dv = graph_degree(&graph, pair.v);
        if (du >= maximum || dv >= maximum) {
            continue;
        }
        if (du < target || dv < target || (rng_next(rng) & 7) == 0) {
            flip_edge(&graph, pair.u, pair.v);
        }
    }
    return graph;
}

static TriangleFreeMove select_triangle_free_move(
    const Graph *graph, uint64_t violation, int minimum, int maximum,
    uint64_t tabu_until[MAX_VERTICES][MAX_VERTICES], uint64_t iteration, Rng *rng,
    double temperature) {
    TriangleFreeMove best = {.found = false};
    uint64_t left = violation;
    while (left != 0) {
        int u = __builtin_ctzll(left);
        left &= left - 1;
        uint64_t right = left;
        while (right != 0) {
            int v = __builtin_ctzll(right);
            right &= right - 1;
            uint64_t common = graph->rows[u] & graph->rows[v];
            if (common == 0) {
                /* The -20 addition bias was tuned empirically to favor direct repairs. */
                double score = -20.0 + edge_degree_penalty_delta(graph, u, v, true,
                                                                  minimum, maximum) +
                               temperature * rng_unit(rng);
                if (tabu_expiry(tabu_until, u, v) <= iteration &&
                    (!best.found || score < best.score)) {
                    best = (TriangleFreeMove){u, v, true, score, true};
                }
                continue;
            }
            while (common != 0) {
                int blocker = __builtin_ctzll(common);
                common &= common - 1;
                int endpoints[2] = {u, v};
                for (int side = 0; side < 2; ++side) {
                    int endpoint = endpoints[side];
                    /* The 4.0 removal bias was tuned empirically to avoid excessive deletions. */
                    double score = 4.0 +
                                   edge_degree_penalty_delta(graph, endpoint, blocker, false,
                                                             minimum, maximum) +
                                   temperature * rng_unit(rng);
                    if (tabu_expiry(tabu_until, endpoint, blocker) <= iteration &&
                        (!best.found || score < best.score)) {
                        best = (TriangleFreeMove){endpoint, blocker, false, score, true};
                    }
                }
            }
        }
    }
    return best;
}

static bool exact_triangle_free_check(const Graph *graph, int t, uint64_t *violation) {
    *violation = 0;
    if (has_clique(graph, 3, false)) {
        return false;
    }
    return !find_clique_mask(graph, full_mask(graph->n), t, true, violation);
}

static bool exact_triangle_free_witness(const Graph *graph, int t) {
    uint64_t violation = 0;
    return exact_triangle_free_check(graph, t, &violation);
}

static int exact_independence_number(const Graph *graph, int lower_bound) {
    int independence = lower_bound;
    while (independence < graph->n) {
        uint64_t witness = 0;
        if (!find_clique_mask(graph, full_mask(graph->n), independence + 1, true, &witness)) {
            break;
        }
        ++independence;
    }
    return independence;
}

static SearchResult triangle_free_search(const Options *options) {
    Rng rng = make_rng(options->rng_seed);
    SearchResult result = {.best_sample_independence = options->n + 1};
    int minimum;
    int maximum;
    degree_window(options->t, options->n, &minimum, &maximum);

    for (uint64_t restart = 0; restart < options->restarts; ++restart) {
        Graph graph = random_triangle_free_graph(options->n, options->t, &rng);
        uint64_t tabu_until[MAX_VERTICES][MAX_VERTICES] = {{0}};
        uint64_t last_flip_plus_one[MAX_VERTICES][MAX_VERTICES] = {{0}};
        uint64_t last_improvement = 0;
        for (uint64_t local = 0;; ++local) {
            /* Twenty-four samples was tuned empirically to balance discovery and repair cost. */
            IndependentSet independent = largest_sampled_independent_set(&graph, 24, &rng);
            if (independent.size < result.best_sample_independence) {
                result.best_sample_independence = independent.size;
                result.best_graph = graph;
                result.best_iteration = result.iterations;
                result.best_restart = restart;
                last_improvement = local;
                printf("best sampled independence=%d restart=%" PRIu64 " iteration=%" PRIu64
                       " degree-window=[%d,%d]\n",
                       independent.size, restart, result.iterations, minimum, maximum);
                fflush(stdout);
            }
            if (independent.size < options->t) {
                uint64_t exact_violation = 0;
                if (exact_triangle_free_check(&graph, options->t, &exact_violation)) {
                    result.best_graph = graph;
                    result.best_iteration = result.iterations;
                    result.best_restart = restart;
                    result.found = true;
                    return result;
                }
                if (exact_violation != 0) {
                    independent.vertices = exact_violation;
                    independent.size = options->t;
                }
            }
            if (local >= options->max_iters) {
                break;
            }
            TriangleFreeMove move = select_triangle_free_move(
                &graph, independent.vertices, minimum, maximum, tabu_until, result.iterations,
                &rng, options->temperature);
            /* The 5000-move stall cutoff was tuned empirically to favor fresh restarts. */
            if (!move.found || local - last_improvement > 5000) {
                break;
            }
            int low = move.u < move.v ? move.u : move.v;
            int high = move.u < move.v ? move.v : move.u;
            if (last_flip_plus_one[low][high] != 0 &&
                result.iterations - (last_flip_plus_one[low][high] - 1) <=
                    options->tabu_tenure) {
                ++result.tabu_reversals;
            }
            flip_edge(&graph, move.u, move.v);
            uint64_t jitter = options->tabu_tenure == 0
                                  ? 0
                                  : rng_next(&rng) % (options->tabu_tenure / 2 + 1);
            set_tabu_expiry(tabu_until, move.u, move.v,
                            result.iterations + options->tabu_tenure + jitter + 1);
            last_flip_plus_one[low][high] = result.iterations + 1;
            ++result.iterations;
        }
    }
    return result;
}

static bool mask_is_clique(const Graph *graph, uint64_t mask, bool complement) {
    uint64_t left = mask;
    while (left != 0) {
        int u = __builtin_ctzll(left);
        left &= left - 1;
        uint64_t right = left;
        while (right != 0) {
            int v = __builtin_ctzll(right);
            right &= right - 1;
            bool edge = ((graph->rows[u] >> v) & UINT64_C(1)) != 0;
            if ((complement && edge) || (!complement && !edge)) {
                return false;
            }
        }
    }
    return true;
}

static bool degree_window_selftest(void) {
    const int targets[][4] = {{8, 27, 4, 7}, {9, 35, 7, 8},
                             {10, 39, 3, 9}, {10, 40, 4, 9}};
    for (size_t i = 0; i < sizeof(targets) / sizeof(targets[0]); ++i) {
        int minimum;
        int maximum;
        degree_window(targets[i][0], targets[i][1], &minimum, &maximum);
        if (minimum != targets[i][2] || maximum != targets[i][3]) {
            fprintf(stderr, "selftest degree window mismatch for (3,%d,%d)\n",
                    targets[i][0], targets[i][1]);
            return false;
        }
    }
    printf("selftest: four triangle-free degree windows passed\n");
    return true;
}

static bool sampler_selftest(Rng *rng) {
    for (int trial = 0; trial < 200; ++trial) {
        int n = 4 + (int)(rng_next(rng) % 9);
        Graph graph = random_graph(n, rng);
        IndependentSet sampled = sample_independent_set(&graph, rng);
        int vertex = (int)(rng_next(rng) % (uint64_t)n);
        IndependentSet base = {.vertices = UINT64_C(1) << vertex, .size = 1};
        IndependentSet augmented = augment_independent_set(&graph, base);
        IndependentSet sets[2] = {sampled, augmented};
        for (int i = 0; i < 2; ++i) {
            if (sets[i].size != __builtin_popcountll(sets[i].vertices) ||
                !mask_is_clique(&graph, sets[i].vertices, true)) {
                fprintf(stderr, "selftest independent-set sampler mismatch at trial %d\n", trial);
                return false;
            }
        }
    }
    printf("selftest: 200 sampler and 1-for-2 augmentation checks passed\n");
    return true;
}

static bool find_clique_selftest(Rng *rng) {
    for (int trial = 0; trial < 300; ++trial) {
        int n = 3 + (int)(rng_next(rng) % 10);
        Graph graph = random_graph(n, rng);
        int maximum = n < 6 ? n : 6;
        int size = 1 + (int)(rng_next(rng) % (uint64_t)maximum);
        for (int orientation = 0; orientation < 2; ++orientation) {
            bool complement = orientation != 0;
            uint64_t witness = 0;
            bool found = find_clique_mask(&graph, full_mask(n), size, complement, &witness);
            bool brute = brute_count_cliques(&graph, size, complement) != 0;
            if (found != brute ||
                (found && (__builtin_popcountll(witness) != size ||
                           !mask_is_clique(&graph, witness, complement)))) {
                fprintf(stderr, "selftest find-first mismatch at trial %d\n", trial);
                return false;
            }
        }
    }
    printf("selftest: 300 differential find-first checks passed in both orientations\n");
    return true;
}

static bool run_selftest(const char *seed_file, uint64_t seed) {
    if (seed_file == NULL) {
        fprintf(stderr, "--selftest requires --seed-file with the R(5,5,42) certificate\n");
        return false;
    }
    Rng rng = make_rng(seed);
    if (!randomized_count_selftest(&rng)) {
        return false;
    }
    if (!degree_window_selftest() || !sampler_selftest(&rng) || !find_clique_selftest(&rng)) {
        return false;
    }
    Options weighted = {.s_weight = 3, .t_weight = 5};
    if (weighted_objective((Objective){.graph_cliques = 2, .complement_cliques = 7},
                           &weighted) != 41) {
        fprintf(stderr, "selftest asymmetric weighted objective failed\n");
        return false;
    }
    printf("selftest: asymmetric weighted objective passed\n");

    Options search = {.s = 3, .t = 3, .n = 5, .restarts = 20, .max_iters = 200,
                      .rng_seed = seed, .tabu_tenure = 5, .seed_perturb = 0,
                      .temperature = 0.15, .s_weight = 1, .t_weight = 1,
                      .seed_file = NULL};
    SearchResult search_result = tabu_search(&search, NULL);
    if (!search_result.found) {
        fprintf(stderr, "selftest random-start (3,3,5) search failed\n");
        return false;
    }
    printf("selftest: random-start (3,3,5) search found a witness\n");

    Options triangle_search = {.s = 3, .t = 5, .n = 13, .restarts = 20,
                               .max_iters = 10000, .rng_seed = seed, .tabu_tenure = 5,
                               .temperature = 0.3, .s_weight = 1, .t_weight = 1,
                               .triangle_free_hunt = true};
    SearchResult triangle_result = triangle_free_search(&triangle_search);
    if (!triangle_result.found || triangle_result.tabu_reversals != 0 ||
        !exact_triangle_free_witness(&triangle_result.best_graph, 5)) {
        fprintf(stderr, "selftest triangle-free random-start (3,5,13) search failed\n");
        return false;
    }
    printf("selftest: triangle-free random-start (3,5,13) search found an exact witness\n");
    triangle_search = (Options){.s = 3, .t = 6, .n = 17, .restarts = 40,
                                .max_iters = 20000, .rng_seed = seed + 1, .tabu_tenure = 7,
                                .temperature = 0.3, .s_weight = 1, .t_weight = 1,
                                .triangle_free_hunt = true};
    triangle_result = triangle_free_search(&triangle_search);
    if (!triangle_result.found || triangle_result.tabu_reversals != 0 ||
        !exact_triangle_free_witness(&triangle_result.best_graph, 6)) {
        fprintf(stderr, "selftest triangle-free random-start (3,6,17) search failed\n");
        return false;
    }
    printf("selftest: triangle-free random-start (3,6,17) search found an exact witness\n");
    printf("selftest: canonical tabu tracking prevented all within-tenure reversals\n");
    triangle_search.max_iters = 0;
    triangle_search.restarts = 1;
    triangle_result = triangle_free_search(&triangle_search);
    if (triangle_result.best_graph.n != 17 || triangle_result.best_sample_independence > 17) {
        fprintf(stderr, "selftest triangle-free zero-iteration evaluation failed\n");
        return false;
    }
    printf("selftest: triangle-free zero-iteration initial evaluation passed\n");

    Graph paley = paley_seventeen();
    Objective paley_objective = objective(&paley, 4, 4);
    if (paley_objective.graph_cliques != 0 || paley_objective.complement_cliques != 0) {
        fprintf(stderr, "selftest Paley-17 validation failed\n");
        return false;
    }
    printf("selftest: Paley-17 (4,4,17) objective is 0\n");

    Graph r55;
    if (!load_upper_rows(seed_file, 42, &r55)) {
        return false;
    }
    Objective r55_objective = objective(&r55, 5, 5);
    if (r55_objective.graph_cliques != 0 || r55_objective.complement_cliques != 0) {
        fprintf(stderr, "selftest R(5,5,42) validation failed\n");
        return false;
    }
    printf("selftest: supplied (5,5,42) objective is 0\n");
    printf("selftest: PASS\n");
    return true;
}

static void usage(FILE *stream) {
    fprintf(stream,
            "usage: ramsey-search s t n [--seed-file rows.txt] [--restarts N] "
            "[--max-iters N] [--rng-seed N]\n"
            "       [--tabu-tenure N] [--temperature X] [--seed-perturb N] "
            "[--s-weight N] [--t-weight N]\n"
            "       ramsey-search 3 t n --triangle-free-hunt [--restarts N] "
            "[--max-iters N] [--rng-seed N]\n"
            "       ramsey-search --selftest --seed-file rows.txt [--rng-seed N]\n");
}

static bool option_value(int argc, char **argv, int *index, const char **value) {
    if (*index + 1 >= argc) {
        fprintf(stderr, "missing value after %s\n", argv[*index]);
        return false;
    }
    *value = argv[++*index];
    return true;
}

int main(int argc, char **argv) {
    bool selftest = argc >= 2 && strcmp(argv[1], "--selftest") == 0;
    Options options = {.s = 0,
                       .t = 0,
                       .n = 0,
                       .restarts = 100,
                       .max_iters = 100000,
                       .rng_seed = UINT64_C(1),
                       .tabu_tenure = 7,
                       .seed_perturb = 8,
                       .temperature = 0.15,
                       .s_weight = 1,
                       .t_weight = 1,
                       .seed_file = NULL,
                       .triangle_free_hunt = false};
    int first_option;
    if (selftest) {
        first_option = 2;
    } else {
        if (argc < 4 || !parse_int(argv[1], &options.s) || !parse_int(argv[2], &options.t) ||
            !parse_int(argv[3], &options.n)) {
            usage(stderr);
            return 2;
        }
        first_option = 4;
    }

    for (int i = first_option; i < argc; ++i) {
        const char *value = NULL;
        if (strcmp(argv[i], "--seed-file") == 0) {
            if (!option_value(argc, argv, &i, &value)) return 2;
            options.seed_file = value;
        } else if (strcmp(argv[i], "--restarts") == 0) {
            if (!option_value(argc, argv, &i, &value) || !parse_u64(value, &options.restarts)) return 2;
        } else if (strcmp(argv[i], "--max-iters") == 0) {
            if (!option_value(argc, argv, &i, &value) || !parse_u64(value, &options.max_iters)) return 2;
        } else if (strcmp(argv[i], "--rng-seed") == 0) {
            if (!option_value(argc, argv, &i, &value) || !parse_u64(value, &options.rng_seed)) return 2;
        } else if (strcmp(argv[i], "--tabu-tenure") == 0) {
            if (!option_value(argc, argv, &i, &value) || !parse_u64(value, &options.tabu_tenure)) return 2;
        } else if (strcmp(argv[i], "--temperature") == 0) {
            if (!option_value(argc, argv, &i, &value) || !parse_double(value, &options.temperature)) return 2;
        } else if (strcmp(argv[i], "--seed-perturb") == 0) {
            if (!option_value(argc, argv, &i, &value) || !parse_u64(value, &options.seed_perturb)) return 2;
        } else if (strcmp(argv[i], "--s-weight") == 0) {
            if (!option_value(argc, argv, &i, &value) || !parse_u64(value, &options.s_weight)) return 2;
        } else if (strcmp(argv[i], "--t-weight") == 0) {
            if (!option_value(argc, argv, &i, &value) || !parse_u64(value, &options.t_weight)) return 2;
        } else if (strcmp(argv[i], "--triangle-free-hunt") == 0) {
            options.triangle_free_hunt = true;
        } else {
            fprintf(stderr, "unknown option: %s\n", argv[i]);
            usage(stderr);
            return 2;
        }
    }

    if (selftest) {
        return run_selftest(options.seed_file, options.rng_seed) ? 0 : 1;
    }
    if (options.n < 2 || options.n > MAX_VERTICES || options.s < 2 || options.t < 2 ||
        options.s > options.n || options.t > options.n || options.restarts == 0 ||
        options.s_weight == 0 || options.t_weight == 0) {
        fprintf(stderr, "require 2 <= s,t <= n <= 64 and positive restarts and weights\n");
        return 2;
    }
    if (options.triangle_free_hunt && options.s != 3) {
        fprintf(stderr, "--triangle-free-hunt requires s=3\n");
        return 2;
    }

    Graph seed_graph;
    Graph *seed = NULL;
    if (options.seed_file != NULL) {
        if (!load_upper_rows(options.seed_file, options.n, &seed_graph)) {
            return 1;
        }
        seed = &seed_graph;
    }

    struct timespec start;
    struct timespec end;
    timespec_get(&start, TIME_UTC);
    SearchResult result = options.triangle_free_hunt ? triangle_free_search(&options)
                                                     : tabu_search(&options, seed);
    timespec_get(&end, TIME_UTC);
    double elapsed = elapsed_seconds(start, end);

    printf("RESULT %s\n", result.found ? "FOUND" : "NOT_FOUND");
    if (options.triangle_free_hunt) {
        printf("BEST_SAMPLED_INDEPENDENCE=%d TARGET_MAX=%d\n",
               result.best_sample_independence, options.t - 1);
        printf("EXACT_INDEPENDENCE=%d\n",
               exact_independence_number(&result.best_graph, result.best_sample_independence));
    } else {
        printf("BEST_OBJECTIVE=%" PRIu64 " K%d=%" PRIu64 " COMPLEMENT_K%d=%" PRIu64 "\n",
               weighted_objective(result.best_objective, &options), options.s,
               result.best_objective.graph_cliques, options.t,
               result.best_objective.complement_cliques);
    }
    printf("ITERATIONS=%" PRIu64 " BEST_ITERATION=%" PRIu64 " BEST_RESTART=%" PRIu64 "\n",
           result.iterations, result.best_iteration, result.best_restart);
    printf("ELAPSED_SECONDS=%.6f\n", elapsed);
    if (result.found) {
        if (options.triangle_free_hunt &&
            !exact_triangle_free_witness(&result.best_graph, options.t)) {
            fprintf(stderr, "internal error: sampled success failed exact verification\n");
            return 1;
        }
        printf("ofBits upper-triangular rows:\n");
        print_upper_rows(&result.best_graph);
    }
    return result.found ? 0 : 1;
}
