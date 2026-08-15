#ifndef RAMSEY_COMMON_H
#define RAMSEY_COMMON_H

#include <errno.h>
#include <inttypes.h>
#include <limits.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { MAX_VERTICES = 64 };

typedef struct {
    int n;
    uint64_t rows[MAX_VERTICES];
} Graph;

typedef struct {
    uint64_t state;
} Rng;

#if defined(__GNUC__) || defined(__clang__)
#define RAMSEY_MAYBE_UNUSED __attribute__((unused))
#else
#define RAMSEY_MAYBE_UNUSED
#endif

static inline RAMSEY_MAYBE_UNUSED uint64_t full_mask(int n) {
    return n == 64 ? UINT64_MAX : (UINT64_C(1) << n) - 1;
}

static inline RAMSEY_MAYBE_UNUSED Rng make_rng(uint64_t seed) {
    /* Xorshift64's zero state is absorbing, so zero selects a fixed nonzero state. */
    return (Rng){.state = seed == 0 ? UINT64_C(0x9e3779b97f4a7c15) : seed};
}

static inline RAMSEY_MAYBE_UNUSED uint64_t rng_next(Rng *rng) {
    uint64_t x = rng->state;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    rng->state = x;
    return x * UINT64_C(2685821657736338717);
}

static inline RAMSEY_MAYBE_UNUSED uint64_t rng_bounded(Rng *rng, uint64_t bound) {
    return bound == 0 ? 0 : rng_next(rng) % bound;
}

static inline RAMSEY_MAYBE_UNUSED double rng_unit(Rng *rng) {
    return (double)(rng_next(rng) >> 11) * (1.0 / 9007199254740992.0);
}

static inline RAMSEY_MAYBE_UNUSED uint64_t graph_neighbors(const Graph *graph, int vertex,
                                                           bool complement) {
    uint64_t mask = complement ? ~graph->rows[vertex] : graph->rows[vertex];
    return mask & full_mask(graph->n) & ~(UINT64_C(1) << vertex);
}

static inline RAMSEY_MAYBE_UNUSED uint64_t clique_search_core(
    const Graph *graph, uint64_t candidates, int size, bool complement, uint64_t chosen,
    uint64_t *witness, bool stop_early) {
    uint64_t count = 0;
    if (size == 0) {
        if (witness != NULL) {
            *witness = chosen;
        }
        return 1;
    }
    if (__builtin_popcountll(candidates) < size) {
        return 0;
    }
    /* Removing the lowest candidate before recursion gives every clique one ordering. */
    while (candidates != 0) {
        int vertex = __builtin_ctzll(candidates);
        candidates &= candidates - 1;
        uint64_t found = clique_search_core(
            graph, candidates & graph_neighbors(graph, vertex, complement), size - 1,
            complement, chosen | (UINT64_C(1) << vertex), witness, stop_early);
        count += found;
        if (stop_early && found != 0) {
            return 1;
        }
    }
    return count;
}

static inline RAMSEY_MAYBE_UNUSED uint64_t count_cliques_mask(
    const Graph *graph, uint64_t candidates, int size, bool complement) {
    return clique_search_core(graph, candidates, size, complement, 0, NULL, false);
}

static inline RAMSEY_MAYBE_UNUSED uint64_t count_cliques(const Graph *graph, int size,
                                                         bool complement) {
    return count_cliques_mask(graph, full_mask(graph->n), size, complement);
}

static inline RAMSEY_MAYBE_UNUSED bool find_clique_mask(
    const Graph *graph, uint64_t candidates, int size, bool complement, uint64_t *witness) {
    return clique_search_core(graph, candidates, size, complement, 0, witness, true) != 0;
}

static inline RAMSEY_MAYBE_UNUSED bool has_clique(const Graph *graph, int size, bool complement) {
    uint64_t witness = 0;
    return find_clique_mask(graph, full_mask(graph->n), size, complement, &witness);
}

static inline RAMSEY_MAYBE_UNUSED int previous_triangle_ramsey(int t) {
    static const int values[] = {0, 0, 0, 6, 9, 14, 18, 23, 28, 36};
    return t >= 1 && t <= 10 ? values[t - 1] : 0;
}

static inline RAMSEY_MAYBE_UNUSED void degree_window(int t, int n, int *minimum, int *maximum) {
    int previous = previous_triangle_ramsey(t);
    *minimum = previous == 0 ? 0 : n - previous;
    if (*minimum < 0) {
        *minimum = 0;
    }
    *maximum = t - 1 < n - 1 ? t - 1 : n - 1;
}

static inline RAMSEY_MAYBE_UNUSED int exact_independence_number(const Graph *graph,
                                                                 int lower_bound) {
    /* Every nonempty graph has alpha >= 1, so clamping avoids an unnecessary size-1 search. */
    int independence = lower_bound < 1 && graph->n > 0 ? 1 : lower_bound;
    if (independence < 0) {
        independence = 0;
    }
    if (independence > graph->n) {
        independence = graph->n;
    }
    while (independence < graph->n && has_clique(graph, independence + 1, true)) {
        ++independence;
    }
    return independence;
}

static inline RAMSEY_MAYBE_UNUSED uint64_t upper_row(const Graph *graph, int vertex) {
    uint64_t lower = vertex == 63 ? UINT64_MAX : (UINT64_C(1) << (vertex + 1)) - 1;
    return graph->rows[vertex] & ~lower;
}

static inline RAMSEY_MAYBE_UNUSED void print_upper_rows(const Graph *graph) {
    printf("[");
    for (int u = 0; u < graph->n; ++u) {
        printf("%" PRIu64 "%s", upper_row(graph, u),
               u + 1 == graph->n ? "]\n" : ",\n ");
    }
}

static inline RAMSEY_MAYBE_UNUSED void print_planes(FILE *stream, const Graph *planes, int count) {
    fprintf(stream, "[\n");
    for (int plane = 0; plane < count; ++plane) {
        fprintf(stream, "  [");
        for (int u = 0; u < planes[plane].n; ++u) {
            fprintf(stream, "%" PRIu64 "%s", upper_row(&planes[plane], u),
                    u + 1 == planes[plane].n ? "]" : ", ");
        }
        fprintf(stream, "%s\n", plane + 1 == count ? "" : ",");
    }
    fprintf(stream, "]\n");
}

static inline RAMSEY_MAYBE_UNUSED double elapsed_seconds(struct timespec start,
                                                         struct timespec end) {
    return (double)(end.tv_sec - start.tv_sec) + (double)(end.tv_nsec - start.tv_nsec) / 1e9;
}

static inline RAMSEY_MAYBE_UNUSED bool parse_u64(const char *text, uint64_t *value) {
    const char *first = text;
    char *end = NULL;
    while (*first == ' ' || *first == '\t' || *first == '\n' || *first == '\r' ||
           *first == '\f' || *first == '\v') {
        ++first;
    }
    if (*first == '-') {
        fprintf(stderr, "invalid unsigned integer: %s\n", text);
        return false;
    }
    errno = 0;
    unsigned long long parsed = strtoull(text, &end, 10);
    if (errno != 0 || end == text || *end != '\0') {
        fprintf(stderr, "invalid unsigned integer: %s\n", text);
        return false;
    }
    *value = (uint64_t)parsed;
    return true;
}

static inline RAMSEY_MAYBE_UNUSED bool parse_int(const char *text, int *value) {
    uint64_t parsed;
    if (!parse_u64(text, &parsed)) {
        return false;
    }
    if (parsed > INT_MAX) {
        fprintf(stderr, "value out of range: %s\n", text);
        return false;
    }
    *value = (int)parsed;
    return true;
}

static inline RAMSEY_MAYBE_UNUSED bool parse_thresholds(const char *text, int *thresholds,
                                                        int *count, int max_colors,
                                                        int max_threshold) {
    size_t length = strlen(text);
    if (length == 0 || length >= 128 || max_colors < 2 || max_threshold < 3) {
        return false;
    }
    char copy[128];
    memcpy(copy, text, length + 1);
    int parsed_count = 0;
    char *part = copy;
    for (char *cursor = copy;; ++cursor) {
        if (*cursor != ',' && *cursor != '\0') {
            continue;
        }
        char delimiter = *cursor;
        *cursor = '\0';
        if (parsed_count == max_colors || *part == '\0' ||
            !parse_int(part, &thresholds[parsed_count]) || thresholds[parsed_count] < 3 ||
            thresholds[parsed_count] > max_threshold) {
            return false;
        }
        ++parsed_count;
        if (delimiter == '\0') {
            break;
        }
        part = cursor + 1;
    }
    if (parsed_count < 2) {
        return false;
    }
    *count = parsed_count;
    return true;
}

#endif
