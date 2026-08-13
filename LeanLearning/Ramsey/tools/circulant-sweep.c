/*
 * Build: cc -std=c11 -O2 -Wall -Wextra -Werror -o circulant-sweep LeanLearning/Ramsey/tools/circulant-sweep.c
 */

#include <inttypes.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "ramsey_common.h"

typedef struct {
    uint64_t connection_sets;
    uint64_t triangle_free;
    uint64_t witnesses;
} SweepResult;

static Graph circulant_graph(int n, uint64_t connection_set) {
    Graph graph = {.n = n, .rows = {0}};
    for (int u = 0; u < n; ++u) {
        for (int distance = 1; distance <= n / 2; ++distance) {
            if ((connection_set & (UINT64_C(1) << (distance - 1))) == 0) {
                continue;
            }
            int forward = (u + distance) % n;
            int backward = (u + n - distance) % n;
            graph.rows[u] |= UINT64_C(1) << forward;
            graph.rows[u] |= UINT64_C(1) << backward;
        }
    }
    return graph;
}

static bool triangle_free(const Graph *graph) {
    for (int u = 0; u < graph->n; ++u) {
        uint64_t later = graph->rows[u] & ~((UINT64_C(1) << (u + 1)) - 1);
        while (later != 0) {
            int v = __builtin_ctzll(later);
            if ((graph->rows[u] & graph->rows[v]) != 0) {
                return false;
            }
            later &= later - 1;
        }
    }
    return true;
}

static SweepResult sweep(int n, int t, bool print_witnesses) {
    int distances = n / 2;
    uint64_t limit = UINT64_C(1) << distances;
    SweepResult result = {.connection_sets = limit, .triangle_free = 0, .witnesses = 0};

    for (uint64_t set = 0; set < limit; ++set) {
        Graph graph = circulant_graph(n, set);
        if (!triangle_free(&graph)) {
            continue;
        }
        ++result.triangle_free;
        if (!has_clique(&graph, t, true)) {
            ++result.witnesses;
            if (print_witnesses) {
                printf("witness n=%d t=%d connection_set=%" PRIu64 "\n", n, t, set);
                print_upper_rows(&graph);
            }
        }
    }
    return result;
}

static bool brute_triangle_free(const Graph *graph) {
    for (int u = 0; u < graph->n; ++u) {
        for (int v = u + 1; v < graph->n; ++v) {
            for (int w = v + 1; w < graph->n; ++w) {
                bool uv = ((graph->rows[u] >> v) & UINT64_C(1)) != 0;
                bool uw = ((graph->rows[u] >> w) & UINT64_C(1)) != 0;
                bool vw = ((graph->rows[v] >> w) & UINT64_C(1)) != 0;
                if (uv && uw && vw) {
                    return false;
                }
            }
        }
    }
    return true;
}

static bool brute_has_clique(const Graph *graph, int size, bool complement) {
    uint64_t limit = UINT64_C(1) << graph->n;
    for (uint64_t set = 0; set < limit; ++set) {
        if (__builtin_popcountll(set) != size) {
            continue;
        }
        bool clique = true;
        for (int u = 0; u < graph->n && clique; ++u) {
            if ((set & (UINT64_C(1) << u)) == 0) {
                continue;
            }
            for (int v = u + 1; v < graph->n; ++v) {
                if ((set & (UINT64_C(1) << v)) == 0) {
                    continue;
                }
                bool edge = ((graph->rows[u] >> v) & UINT64_C(1)) != 0;
                if ((complement && edge) || (!complement && !edge)) {
                    clique = false;
                    break;
                }
            }
        }
        if (clique) {
            return true;
        }
    }
    return false;
}

static bool differential_selftest(void) {
    for (int n = 3; n <= 12; ++n) {
        uint64_t limit = UINT64_C(1) << (n / 2);
        for (uint64_t set = 0; set < limit; ++set) {
            Graph graph = circulant_graph(n, set);
            if (triangle_free(&graph) != brute_triangle_free(&graph)) {
                fprintf(stderr, "selftest: triangle filter mismatch at n=%d set=%" PRIu64 "\n",
                        n, set);
                return false;
            }
            for (int size = 1; size <= n; ++size) {
                for (int orientation = 0; orientation < 2; ++orientation) {
                    bool complement = orientation != 0;
                    if (has_clique(&graph, size, complement) !=
                        brute_has_clique(&graph, size, complement)) {
                        fprintf(stderr, "selftest: clique mismatch at n=%d set=%" PRIu64 "\n",
                                n, set);
                        return false;
                    }
                }
            }
        }
    }
    printf("selftest: exhaustive differential checks passed for n=3..12\n");
    return true;
}

static bool selftest(void) {
    if (!differential_selftest()) {
        return false;
    }
    uint64_t classical_set = (UINT64_C(1) << 0) | (UINT64_C(1) << 4);
    Graph graph = circulant_graph(13, classical_set);
    if (!triangle_free(&graph) || has_clique(&graph, 5, true)) {
        fprintf(stderr, "selftest: C13 with S={1,5} failed\n");
        return false;
    }
    SweepResult result = sweep(13, 5, false);
    if (result.witnesses == 0) {
        fprintf(stderr, "selftest: (3,5,13) sweep found no witness\n");
        return false;
    }
    printf("selftest: C13 with S={1,5} is a (3,5,13) witness\n");
    printf("selftest: (3,5,13) sweep found %" PRIu64 " witness connection sets\n",
           result.witnesses);
    printf("selftest: PASS\n");
    return true;
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--selftest") == 0) {
        return selftest() ? 0 : 1;
    }
    int n;
    int t;
    if (argc != 3 || !parse_int(argv[1], &n) || !parse_int(argv[2], &t) || n < 1 || t < 1 ||
        n > 40 || t > n) {
        fprintf(stderr, "usage: circulant-sweep n t\n       circulant-sweep --selftest\n");
        return 2;
    }
    struct timespec start;
    struct timespec end;
    timespec_get(&start, TIME_UTC);
    SweepResult result = sweep(n, t, true);
    timespec_get(&end, TIME_UTC);
    printf("connection sets: %" PRIu64 "\n", result.connection_sets);
    printf("triangle-free survivors: %" PRIu64 "\n", result.triangle_free);
    printf("witnesses: %" PRIu64 "\n", result.witnesses);
    printf("verdict: %s\n", result.witnesses == 0 ? "no witness in the circulant family"
                                                  : "witness found");
    printf("elapsed seconds: %.6f\n", elapsed_seconds(start, end));
    return 0;
}
