/*
 * Metal chain farm for triangle-free Ramsey witness hunts.
 *
 * Build:
 * clang -fobjc-arc -O2 -Wall -Wextra -Werror -framework Metal -framework Foundation -o ramsey-farm tools/ramsey-farm.m
 */

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <inttypes.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "ramsey_common.h"

enum { RECENT_FLIPS = 16, FINALISTS_PER_ROUND = 4 };

/* Keep this layout synchronized with MSL ChainState: recent[16] and the 1632-byte assert. */
typedef struct {
    uint64_t rows[MAX_VERTICES];
    uint64_t best_rows[MAX_VERTICES];
    uint64_t claim_rows[MAX_VERTICES];
    uint64_t rng;
    uint32_t best;
    uint32_t claim;
    uint32_t stagnation;
    uint32_t initialized;
    uint32_t recent[RECENT_FLIPS];
    uint32_t cursor;
    uint32_t claim_serial;
} ChainState;

typedef struct {
    uint32_t n;
    uint32_t t;
    uint32_t chain_count;
    uint32_t iterations;
    uint32_t minimum_degree;
    uint32_t maximum_degree;
    uint32_t round;
    uint32_t padding;
    uint64_t seed;
} KernelParams;

_Static_assert(sizeof(ChainState) == 1632, "ChainState layout must match Metal");
_Static_assert(offsetof(ChainState, rng) == 1536, "ChainState layout must match Metal");
_Static_assert(sizeof(KernelParams) == 40, "KernelParams layout must match Metal");

typedef struct {
    int t;
    int n;
    uint32_t chains;
    uint32_t iterations_per_round;
    uint32_t max_rounds;
    uint64_t rng_seed;
} Options;

typedef struct {
    bool found;
    bool invariant_ok;
    bool rng_distinct;
    Graph graph;
    Graph exact_graph;
    int best_sampled;
    int best_exact;
    uint64_t chain_iterations;
    uint32_t rounds;
    uint64_t claims_checked;
    uint64_t batch_checked;
    uint64_t restarts;
    double elapsed;
} FarmResult;

typedef struct {
    id<MTLDevice> device;
    id<MTLCommandQueue> queue;
    id<MTLComputePipelineState> pipeline;
} MetalFarm;

typedef struct {
    uint64_t *hashes;
    size_t count;
    size_t capacity;
} FinalistTracker;

static const char *const KERNEL_SOURCE =
    "#include <metal_stdlib>\n"
    "using namespace metal;\n"
    "constant uint RECENT_FLIPS = 16;\n"
    "// Keep this layout synchronized with host ChainState, RECENT_FLIPS, and its 1632 assert.\n"
    "struct ChainState {\n"
    "  ulong rows[64];\n"
    "  ulong best_rows[64];\n"
    "  ulong claim_rows[64];\n"
    "  ulong rng;\n"
    "  uint best;\n"
    "  uint claim;\n"
    "  uint stagnation;\n"
    "  uint initialized;\n"
    "  uint recent[16];\n"
    "  uint cursor;\n"
    "  uint claim_serial;\n"
    "};\n"
    "struct KernelParams {\n"
    "  uint n; uint t; uint chain_count; uint iterations;\n"
    "  uint minimum_degree; uint maximum_degree; uint round; uint padding;\n"
    "  ulong seed;\n"
    "};\n"
    "ulong mix64(ulong x) {\n"
    "  x ^= x >> 30; x *= 0xbf58476d1ce4e5b9ul;\n"
    "  x ^= x >> 27; x *= 0x94d049bb133111ebul;\n"
    "  return x ^ (x >> 31);\n"
    "}\n"
    "ulong next_rng(thread ulong &state) {\n"
    "  ulong x = state;\n"
    "  x ^= x >> 12; x ^= x << 25; x ^= x >> 27;\n"
    "  state = x; return x * 2685821657736338717ul;\n"
    "}\n"
    "uint random_below(thread ulong &rng, uint limit) {\n"
    "  return uint(next_rng(rng) % ulong(limit));\n"
    "}\n"
    "uint random_set_vertex(ulong set, thread ulong &rng) {\n"
    "  uint rank = random_below(rng, popcount(set));\n"
    "  while (rank != 0) { set &= set - 1; --rank; }\n"
    "  return ctz(set);\n"
    "}\n"
    "int degree_penalty(int degree, int minimum_degree, int maximum_degree) {\n"
    "  if (degree < minimum_degree) { int d = minimum_degree - degree; return d * d; }\n"
    "  if (degree > maximum_degree) { int d = degree - maximum_degree; return d * d; }\n"
    "  return 0;\n"
    "}\n"
    "int edge_penalty_delta(thread ulong *rows, uint u, uint v, bool add,\n"
    "                       uint minimum_degree, uint maximum_degree) {\n"
    "  int du = int(popcount(rows[u])); int dv = int(popcount(rows[v]));\n"
    "  int change = add ? 1 : -1;\n"
    "  return degree_penalty(du + change, int(minimum_degree), int(maximum_degree))\n"
    "       - degree_penalty(du, int(minimum_degree), int(maximum_degree))\n"
    "       + degree_penalty(dv + change, int(minimum_degree), int(maximum_degree))\n"
    "       - degree_penalty(dv, int(minimum_degree), int(maximum_degree));\n"
    "}\n"
    "uint edge_code(uint u, uint v) {\n"
    "  uint low = min(u, v); uint high = max(u, v);\n"
    "  return low * 64 + high + 1;\n"
    "}\n"
    "bool is_recent(thread uint *recent, uint code) {\n"
    "  for (uint i = 0; i < RECENT_FLIPS; ++i) if (recent[i] == code) return true;\n"
    "  return false;\n"
    "}\n"
    "uint sample_independent(thread ulong *rows, uint n, thread ulong &rng,\n"
    "                        thread ulong &chosen) {\n"
    "  ulong candidates = n == 64 ? ~0ul : ((1ul << n) - 1ul);\n"
    "  chosen = 0; uint size = 0;\n"
    "  while (candidates != 0) {\n"
    "    uint selected = random_set_vertex(candidates, rng);\n"
    "    ulong bit = 1ul << selected; chosen |= bit; ++size;\n"
    "    candidates &= ~rows[selected] & ~bit;\n"
    "  }\n"
    "  return size;\n"
    "}\n"
    "void flip_edge(thread ulong *rows, uint u, uint v) {\n"
    "  rows[u] ^= 1ul << v; rows[v] ^= 1ul << u;\n"
    "}\n"
    "kernel void hunt(device ChainState *states [[buffer(0)]],\n"
    "                 constant KernelParams &params [[buffer(1)]],\n"
    "                 uint tid [[thread_position_in_grid]]) {\n"
    "  if (tid >= params.chain_count) return;\n"
    "  device ChainState &state = states[tid];\n"
    "  ulong rows[64]; uint recent[16];\n"
    "  ulong rng = state.rng; uint cursor = state.cursor;\n"
    "  uint best = state.best; uint stagnation = state.stagnation;\n"
    "  if (state.initialized == 0) {\n"
    "    rng = mix64(params.seed ^ (ulong(tid) + 1ul) * 0x9e3779b97f4a7c15ul\n"
    "                ^ (ulong(params.round) + 1ul) * 0xd1b54a32d192ed03ul);\n"
    "    if (rng == 0) rng = 0x9e3779b97f4a7c15ul;\n"
    "    for (uint i = 0; i < 64; ++i) rows[i] = 0;\n"
    "    for (uint i = 0; i < 16; ++i) recent[i] = 0;\n"
    "    cursor = 0; best = params.n + 1; stagnation = 0;\n"
    "    uint target = (params.minimum_degree + params.maximum_degree + 1) / 2;\n"
    "    // n*n*12 is below the CPU's n*n*30 because thousands of GPU chains provide diversity.\n"
    "    uint growth = params.n * params.n * 12;\n"
    "    for (uint pass = 0; pass < growth; ++pass) {\n"
    "      uint u = random_below(rng, params.n);\n"
    "      uint v = random_below(rng, params.n - 1); if (v >= u) ++v;\n"
    "      if (((rows[u] >> v) & 1ul) != 0 || (rows[u] & rows[v]) != 0) continue;\n"
    "      uint du = popcount(rows[u]); uint dv = popcount(rows[v]);\n"
    "      if (du >= params.maximum_degree || dv >= params.maximum_degree) continue;\n"
    "      // The & 7 case skips target-degree steering one time in eight to diversify starts.\n"
    "      if (du < target || dv < target || (next_rng(rng) & 7ul) == 0) flip_edge(rows, u, v);\n"
    "    }\n"
    "  } else {\n"
    "    for (uint i = 0; i < 64; ++i) rows[i] = state.rows[i];\n"
    "    for (uint i = 0; i < 16; ++i) recent[i] = state.recent[i];\n"
    "  }\n"
    "  for (uint iteration = 0; iteration < params.iterations; ++iteration) {\n"
    "    ulong violation = 0; uint violation_size = 0;\n"
    "    for (uint sample = 0; sample < 8; ++sample) {\n"
    "      ulong chosen = 0; uint size = sample_independent(rows, params.n, rng, chosen);\n"
    "      if (size > violation_size) { violation = chosen; violation_size = size; }\n"
    "    }\n"
    "    if (violation_size < best) {\n"
    "      best = violation_size; stagnation = 0;\n"
    "      for (uint i = 0; i < 64; ++i) state.best_rows[i] = rows[i];\n"
    "    } else { ++stagnation; }\n"
    "    if (violation_size < params.t) {\n"
    "      state.claim = violation_size; ++state.claim_serial;\n"
    "      for (uint i = 0; i < 64; ++i) state.claim_rows[i] = rows[i];\n"
    "      continue;\n"
    "    }\n"
    "    // Fixed-point -640/128 and *32 replace CPU float temperature; empirically tuned.\n"
    "    int best_score = 0x7fffffff; uint move_u = 0; uint move_v = 0; bool found = false;\n"
    "    ulong left = violation;\n"
    "    while (left != 0) {\n"
    "      uint u = ctz(left); left &= left - 1; ulong right = left;\n"
    "      while (right != 0) {\n"
    "        uint v = ctz(right); right &= right - 1; ulong common = rows[u] & rows[v];\n"
    "        if (common == 0) {\n"
    "          uint code = edge_code(u, v);\n"
    "          if (!is_recent(recent, code)) {\n"
    "            int score = -640 + 32 * edge_penalty_delta(rows, u, v, true,\n"
    "                         params.minimum_degree, params.maximum_degree)\n"
    "                         + int(next_rng(rng) & 31ul);\n"
    "            if (!found || score < best_score) {\n"
    "              found = true; best_score = score; move_u = u; move_v = v;\n"
    "            }\n"
    "          }\n"
    "        } else {\n"
    "          while (common != 0) {\n"
    "            uint blocker = ctz(common); common &= common - 1;\n"
    "            uint endpoints[2] = {u, v};\n"
    "            for (uint side = 0; side < 2; ++side) {\n"
    "              uint endpoint = endpoints[side]; uint code = edge_code(endpoint, blocker);\n"
    "              if (is_recent(recent, code)) continue;\n"
    "              int score = 128 + 32 * edge_penalty_delta(rows, endpoint, blocker, false,\n"
    "                           params.minimum_degree, params.maximum_degree)\n"
    "                           + int(next_rng(rng) & 31ul);\n"
    "              if (!found || score < best_score) {\n"
    "                found = true; best_score = score; move_u = endpoint; move_v = blocker;\n"
    "              }\n"
    "            }\n"
    "          }\n"
    "        }\n"
    "      }\n"
    "    }\n"
    "    if (found) {\n"
    "      flip_edge(rows, move_u, move_v);\n"
    "      recent[cursor & 15] = edge_code(move_u, move_v); ++cursor;\n"
    "    } else {\n"
    "      for (uint i = 0; i < 16; ++i) recent[i] = 0;\n"
    "    }\n"
    "  }\n"
    "  for (uint i = 0; i < 64; ++i) state.rows[i] = rows[i];\n"
    "  for (uint i = 0; i < 16; ++i) state.recent[i] = recent[i];\n"
    "  state.rng = rng; state.best = best; state.stagnation = stagnation;\n"
    "  state.cursor = cursor; state.initialized = 1;\n"
    "}\n";

static Graph graph_from_rows(const uint64_t rows[MAX_VERTICES], int n) {
    Graph graph = {.n = n, .rows = {0}};
    memcpy(graph.rows, rows, sizeof(graph.rows));
    return graph;
}

static bool graph_representation_valid(const Graph *graph) {
    uint64_t mask = full_mask(graph->n);
    for (int u = 0; u < graph->n; ++u) {
        if ((graph->rows[u] & ~mask) != 0 || ((graph->rows[u] >> u) & UINT64_C(1)) != 0) {
            return false;
        }
        for (int v = u + 1; v < graph->n; ++v) {
            if (((graph->rows[u] >> v) & UINT64_C(1)) !=
                ((graph->rows[v] >> u) & UINT64_C(1))) {
                return false;
            }
        }
    }
    return true;
}

static bool exact_witness(const Graph *graph, int t) {
    return graph_representation_valid(graph) && !has_clique(graph, 3, false) &&
           !has_clique(graph, t, true);
}

static uint64_t graph_hash(const Graph *graph) {
    uint64_t hash = UINT64_C(1469598103934665603);
    for (int i = 0; i < graph->n; ++i) {
        hash ^= graph->rows[i];
        hash *= UINT64_C(1099511628211);
    }
    return hash;
}

static bool make_metal_farm(MetalFarm *farm) {
    farm->device = MTLCreateSystemDefaultDevice();
    if (farm->device == nil) {
        fprintf(stderr, "Metal is unavailable: no default device\n");
        return false;
    }
    NSError *error = nil;
    NSString *source = [NSString stringWithUTF8String:KERNEL_SOURCE];
    id<MTLLibrary> library = [farm->device newLibraryWithSource:source options:nil error:&error];
    if (library == nil) {
        fprintf(stderr, "Metal source compilation failed: %s\n", error.localizedDescription.UTF8String);
        return false;
    }
    id<MTLFunction> function = [library newFunctionWithName:@"hunt"];
    if (function == nil) {
        fprintf(stderr, "Metal function hunt was not found\n");
        return false;
    }
    farm->pipeline = [farm->device newComputePipelineStateWithFunction:function error:&error];
    if (farm->pipeline == nil) {
        fprintf(stderr, "Metal pipeline creation failed: %s\n", error.localizedDescription.UTF8String);
        return false;
    }
    farm->queue = [farm->device newCommandQueue];
    if (farm->queue == nil) {
        fprintf(stderr, "Metal command queue creation failed\n");
        return false;
    }
    return true;
}

static bool dispatch_round(const MetalFarm *farm, id<MTLBuffer> states,
                           const KernelParams *params) {
    id<MTLCommandBuffer> command = [farm->queue commandBuffer];
    id<MTLComputeCommandEncoder> encoder = [command computeCommandEncoder];
    if (command == nil || encoder == nil) {
        fprintf(stderr, "Metal command allocation failed\n");
        return false;
    }
    [encoder setComputePipelineState:farm->pipeline];
    [encoder setBuffer:states offset:0 atIndex:0];
    [encoder setBytes:params length:sizeof(*params) atIndex:1];
    NSUInteger width = farm->pipeline.threadExecutionWidth;
    NSUInteger maximum = farm->pipeline.maxTotalThreadsPerThreadgroup;
    NSUInteger step = width == 0 ? 1 : width;
    NSUInteger group = step;
    while (group + step <= maximum && group < 256) {
        group += step;
    }
    [encoder dispatchThreads:MTLSizeMake(params->chain_count, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(group, 1, 1)];
    [encoder endEncoding];
    [command commit];
    [command waitUntilCompleted];
    if (command.status != MTLCommandBufferStatusCompleted) {
        fprintf(stderr, "Metal dispatch failed: %s\n", command.error.localizedDescription.UTF8String);
        return false;
    }
    return true;
}

static bool rng_streams_are_distinct(const ChainState *states, uint32_t count) {
    uint32_t checked = count < 128 ? count : 128;
    for (uint32_t i = 0; i < checked; ++i) {
        if (states[i].rng == 0) {
            return false;
        }
        for (uint32_t j = 0; j < i; ++j) {
            if (states[i].rng == states[j].rng) {
                return false;
            }
        }
    }
    return true;
}

static bool hash_seen(const uint64_t *hashes, size_t count, uint64_t hash) {
    for (size_t i = 0; i < count; ++i) {
        if (hashes[i] == hash) {
            return true;
        }
    }
    return false;
}

static bool audit_triangle_free_batch(const ChainState *states, const Options *options,
                                      bool enabled, FarmResult *result) {
    uint32_t batch = enabled ? (options->chains < 256 ? options->chains : 256) : 0;
    for (uint32_t chain = 0; chain < batch; ++chain) {
        Graph graph = graph_from_rows(states[chain].rows, options->n);
        ++result->batch_checked;
        if (!graph_representation_valid(&graph) || has_clique(&graph, 3, false)) {
            fprintf(stderr, "GPU triangle-free invariant failed at chain %u\n", chain);
            result->invariant_ok = false;
            return false;
        }
    }
    return true;
}

static bool measure_finalist(const Graph *graph, int sampled, const Options *options,
                             uint32_t round, bool verbose, FinalistTracker *tracker,
                             FarmResult *result) {
    if (!graph_representation_valid(graph) || has_clique(graph, 3, false)) {
        result->invariant_ok = false;
        return false;
    }
    uint64_t hash = graph_hash(graph);
    if (hash_seen(tracker->hashes, tracker->count, hash)) {
        return false;
    }
    if (tracker->count < tracker->capacity) {
        tracker->hashes[tracker->count++] = hash;
    }
    int exact = exact_independence_number(graph, sampled);
    if (exact < result->best_exact) {
        result->best_exact = exact;
        result->exact_graph = *graph;
        if (verbose) {
            printf("round=%u best-exact-independence=%d (CPU verified)\n", round + 1, exact);
            fflush(stdout);
        }
    }
    if (exact < options->t) {
        result->found = true;
        result->graph = *graph;
    }
    return true;
}

static bool verify_claims_and_track_best(ChainState *states, const Options *options,
                                         uint32_t round, int minimum, int maximum,
                                         uint32_t *last_claims, bool verbose,
                                         FinalistTracker *tracker, FarmResult *result) {
    for (uint32_t chain = 0; chain < options->chains; ++chain) {
        ChainState *state = &states[chain];
        if ((int)state->best < result->best_sampled) {
            result->best_sampled = (int)state->best;
            result->graph = graph_from_rows(state->best_rows, options->n);
            if (verbose) {
                printf("round=%u best-sampled-independence=%d chain=%u degree-window=[%d,%d]\n",
                       round + 1, result->best_sampled, chain, minimum, maximum);
                fflush(stdout);
            }
            (void)measure_finalist(&result->graph, state->best, options, round, verbose,
                                   tracker, result);
            if (!result->invariant_ok || result->found) return result->invariant_ok;
        }
        if (state->claim_serial == last_claims[chain]) continue;
        last_claims[chain] = state->claim_serial;
        ++result->claims_checked;
        Graph claim = graph_from_rows(state->claim_rows, options->n);
        if (exact_witness(&claim, options->t)) {
            result->found = true;
            result->graph = claim;
            (void)measure_finalist(&claim, state->claim, options, round, verbose,
                                   tracker, result);
            return result->invariant_ok;
        }
    }
    return true;
}

static bool track_round_finalists(const ChainState *states, const Options *options,
                                  uint32_t round, bool verbose, FinalistTracker *tracker,
                                  FarmResult *result) {
    int measured = 0;
    for (int sampled = result->best_sampled;
         sampled <= options->n && measured < FINALISTS_PER_ROUND; ++sampled) {
        for (uint32_t chain = 0;
             chain < options->chains && measured < FINALISTS_PER_ROUND; ++chain) {
            if ((int)states[chain].best != sampled) continue;
            Graph graph = graph_from_rows(states[chain].best_rows, options->n);
            if (measure_finalist(&graph, sampled, options, round, verbose, tracker, result)) {
                ++measured;
            }
            if (!result->invariant_ok || result->found) return result->invariant_ok;
        }
    }
    return true;
}

static void restart_stagnant_chains(ChainState *states, const Options *options,
                                    FarmResult *result) {
    /* Three full rounds without a sampled improvement balance continuity with fresh starts. */
    uint64_t stall_limit = (uint64_t)options->iterations_per_round * 3;
    for (uint32_t chain = 0; chain < options->chains; ++chain) {
        if (states[chain].stagnation > stall_limit) {
            states[chain].initialized = 0;
            states[chain].stagnation = 0;
            ++result->restarts;
        }
    }
}

static FarmResult run_farm(const MetalFarm *farm, const Options *options, bool verify_batch,
                           bool verbose) {
    FarmResult result = {.invariant_ok = true,
                         .rng_distinct = true,
                         .best_sampled = options->n + 1,
                         .best_exact = options->n + 1};
    size_t state_bytes = (size_t)options->chains * sizeof(ChainState);
    id<MTLBuffer> buffer = [farm->device newBufferWithLength:state_bytes
                                                    options:MTLResourceStorageModeShared];
    if (buffer == nil) {
        fprintf(stderr, "could not allocate %.1f MiB of shared Metal state\n",
                (double)state_bytes / (1024.0 * 1024.0));
        result.invariant_ok = false;
        return result;
    }
    memset(buffer.contents, 0, state_bytes);
    ChainState *states = buffer.contents;
    uint32_t *last_claims = calloc(options->chains, sizeof(*last_claims));
    size_t hash_capacity = (size_t)options->max_rounds * FINALISTS_PER_ROUND +
                           (size_t)options->n + 1;
    uint64_t *seen_hashes = calloc(hash_capacity == 0 ? 1 : hash_capacity, sizeof(*seen_hashes));
    if (last_claims == NULL || seen_hashes == NULL) {
        fprintf(stderr, "host allocation failed\n");
        free(last_claims);
        free(seen_hashes);
        result.invariant_ok = false;
        return result;
    }

    int minimum;
    int maximum;
    degree_window(options->t, options->n, &minimum, &maximum);
    struct timespec start;
    struct timespec end;
    clock_gettime(CLOCK_MONOTONIC, &start);
    FinalistTracker tracker = {
        .hashes = seen_hashes, .count = 0, .capacity = hash_capacity};

    for (uint32_t round = 0; round < options->max_rounds && !result.found; ++round) {
        KernelParams params = {.n = (uint32_t)options->n,
                               .t = (uint32_t)options->t,
                               .chain_count = options->chains,
                               .iterations = options->iterations_per_round,
                               .minimum_degree = (uint32_t)minimum,
                               .maximum_degree = (uint32_t)maximum,
                               .round = round,
                               .padding = 0,
                               .seed = options->rng_seed};
        if (!dispatch_round(farm, buffer, &params)) {
            result.invariant_ok = false;
            break;
        }
        result.rounds = round + 1;
        result.chain_iterations +=
            (uint64_t)options->chains * options->iterations_per_round;

        if (round == 0) {
            result.rng_distinct = rng_streams_are_distinct(states, options->chains);
        }

        if (!audit_triangle_free_batch(states, options, verify_batch, &result)) {
            break;
        }
        if (!verify_claims_and_track_best(states, options, round, minimum, maximum,
                                          last_claims, verbose, &tracker, &result) ||
            result.found) {
            break;
        }
        if (!track_round_finalists(states, options, round, verbose, &tracker, &result) ||
            result.found) {
            break;
        }
        restart_stagnant_chains(states, options, &result);
    }
    clock_gettime(CLOCK_MONOTONIC, &end);
    result.elapsed = elapsed_seconds(start, end);
    free(last_claims);
    free(seen_hashes);
    return result;
}

static bool trust_boundary_selftest(void) {
    Graph valid = {.n = 4, .rows = {0}};
    Graph self_loop = valid;
    Graph high_bit = valid;
    Graph asymmetric = valid;
    self_loop.rows[2] = UINT64_C(1) << 2;
    high_bit.rows[0] = UINT64_C(1) << 4;
    asymmetric.rows[0] = UINT64_C(1) << 1;
    if (!graph_representation_valid(&valid) || graph_representation_valid(&self_loop) ||
        graph_representation_valid(&high_bit) || graph_representation_valid(&asymmetric)) {
        fprintf(stderr, "selftest: graph representation trust-boundary checks FAILED\n");
        return false;
    }
    printf("selftest: trust boundary accepted a valid graph and rejected self-loop, high-bit, "
           "and asymmetric graphs\n");
    return true;
}

static bool restart_path_selftest(const MetalFarm *farm, uint64_t seed) {
    Options options = {.t = 1,
                       .n = 2,
                       .chains = 16,
                       .iterations_per_round = 1,
                       .max_rounds = 6,
                       .rng_seed = seed};
    FarmResult result = run_farm(farm, &options, false, false);
    if (!result.invariant_ok || result.restarts == 0) {
        fprintf(stderr, "selftest: stagnant-chain restart path FAILED\n");
        return false;
    }
    printf("selftest: stagnant-chain restart path fired (%" PRIu64 " restarts)\n",
           result.restarts);
    return true;
}

static bool run_selftest(const MetalFarm *farm, uint64_t seed) {
    if (!trust_boundary_selftest()) {
        return false;
    }
    const int targets[][2] = {{5, 13}, {6, 17}};
    bool invariant_passed = true;
    bool rng_passed = true;
    for (size_t i = 0; i < sizeof(targets) / sizeof(targets[0]); ++i) {
        Options options = {.t = targets[i][0],
                           .n = targets[i][1],
                           .chains = 4096,
                           .iterations_per_round = 512,
                           .max_rounds = 24,
                           .rng_seed = seed + i};
        FarmResult result = run_farm(farm, &options, true, false);
        invariant_passed = invariant_passed && result.invariant_ok && result.batch_checked > 0;
        rng_passed = rng_passed && result.rng_distinct;
        if (!result.found || !exact_witness(&result.graph, options.t)) {
            fprintf(stderr, "selftest: GPU/CPU (3,%d,%d) witness search FAILED\n",
                    options.t, options.n);
            return false;
        }
        printf("selftest: GPU claim and CPU exact checker agree on (3,%d,%d) witness\n",
               options.t, options.n);
    }
    if (!invariant_passed) {
        fprintf(stderr, "selftest: GPU triangle-free batch invariant FAILED\n");
        return false;
    }
    printf("selftest: CPU confirmed triangle-freeness for returned GPU graph batches\n");
    if (!rng_passed) {
        fprintf(stderr, "selftest: distinct GPU RNG streams FAILED\n");
        return false;
    }
    printf("selftest: distinct seeds produced distinct GPU RNG streams\n");
    if (!restart_path_selftest(farm, seed + 2)) {
        return false;
    }
    printf("selftest: PASS\n");
    return true;
}

static bool cpu_rate(double *rate) {
    NSString *tool = NSProcessInfo.processInfo.environment[@"RAMSEY_SEARCH_CPU"];
    if (tool == nil) {
        tool = @"./ramsey-search";
    }
    if (![[NSFileManager defaultManager] isExecutableFileAtPath:tool]) {
        fprintf(stderr, "CPU benchmark tool %s is missing; build ramsey-search or set "
                        "RAMSEY_SEARCH_CPU\n", tool.UTF8String);
        return false;
    }
    NSTask *task = [[NSTask alloc] init];
    task.executableURL = [NSURL fileURLWithPath:tool];
    task.arguments = @[@"3", @"10", @"40", @"--triangle-free-hunt", @"--restarts", @"64",
                       @"--max-iters", @"200000", @"--rng-seed", @"1", @"--tabu-tenure",
                       @"13", @"--temperature", @"0.7"];
    NSPipe *pipe = [NSPipe pipe];
    task.standardOutput = pipe;
    task.standardError = pipe;
    NSError *error = nil;
    if (![task launchAndReturnError:&error]) {
        fprintf(stderr, "could not launch CPU benchmark: %s\n", error.localizedDescription.UTF8String);
        return false;
    }
    NSData *data = [pipe.fileHandleForReading readDataToEndOfFile];
    [task waitUntilExit];
    NSString *output = [[NSString alloc] initWithData:data encoding:NSUTF8StringEncoding];
    if (output == nil) {
        return false;
    }
    uint64_t iterations = 0;
    double elapsed = 0.0;
    const char *text = output.UTF8String;
    const char *iterations_text = strstr(text, "ITERATIONS=");
    const char *elapsed_text = strstr(text, "ELAPSED_SECONDS=");
    if (iterations_text == NULL || elapsed_text == NULL ||
        sscanf(iterations_text, "ITERATIONS=%" SCNu64, &iterations) != 1 ||
        sscanf(elapsed_text, "ELAPSED_SECONDS=%lf", &elapsed) != 1 || elapsed <= 0.0) {
        fprintf(stderr, "could not parse CPU benchmark output:\n%s\n", text);
        return false;
    }
    *rate = (double)iterations / elapsed;
    return true;
}

static bool run_benchmark(const MetalFarm *farm, const Options *base) {
    Options options = *base;
    options.t = 10;
    options.n = 40;
    FarmResult gpu = run_farm(farm, &options, false, false);
    if (!gpu.invariant_ok || gpu.elapsed <= 0.0) {
        return false;
    }
    double gpu_rate = (double)gpu.chain_iterations / gpu.elapsed;
    double single_cpu_rate = 0.0;
    if (!cpu_rate(&single_cpu_rate)) {
        return false;
    }
    printf("bench target=(3,10,40) chains=%u iterations-per-round=%u rounds=%u\n",
           options.chains, options.iterations_per_round, gpu.rounds);
    printf("CPU_PROTOCOL=restarts=64 max-iters=200000 seed=1 tabu=13 temperature=0.7\n");
    printf("GPU_CHAIN_ITERATIONS_PER_SECOND=%.3f\n", gpu_rate);
    printf("CPU_SINGLE_THREAD_ITERATIONS_PER_SECOND=%.3f\n", single_cpu_rate);
    printf("GPU_CPU_RATIO=%.3fx\n", gpu_rate / single_cpu_rate);
    return true;
}

static void usage(FILE *stream) {
    fprintf(stream,
            "usage: ramsey-farm t n [--chains N] [--iters-per-round K] "
            "[--max-rounds R] [--rng-seed S]\n"
            "       ramsey-farm --selftest [--rng-seed S]\n"
            "       ramsey-farm --bench [--chains N] [--iters-per-round K] "
            "[--max-rounds R] [--rng-seed S]\n");
}

static bool parse_u32_option(const char *text, uint32_t *value) {
    uint64_t parsed = 0;
    if (!parse_u64(text, &parsed) || parsed == 0 || parsed > UINT32_MAX) {
        if (parsed == 0) {
            fprintf(stderr, "option must be positive: %s\n", text);
        }
        return false;
    }
    *value = (uint32_t)parsed;
    return true;
}

static bool parse_options(int argc, char **argv, int start, bool selftest, Options *options) {
    for (int i = start; i < argc; ++i) {
        if (i + 1 >= argc) {
            fprintf(stderr, "missing value after %s\n", argv[i]);
            return false;
        }
        const char *name = argv[i];
        const char *value = argv[++i];
        bool farm_budget = strcmp(name, "--chains") == 0 ||
                           strcmp(name, "--iters-per-round") == 0 ||
                           strcmp(name, "--max-rounds") == 0;
        if (selftest && farm_budget) {
            fprintf(stderr, "%s is not accepted with --selftest; selftest budgets are fixed\n",
                    name);
            return false;
        }
        if (strcmp(name, "--chains") == 0) {
            if (!parse_u32_option(value, &options->chains)) return false;
        } else if (strcmp(name, "--iters-per-round") == 0) {
            if (!parse_u32_option(value, &options->iterations_per_round)) return false;
        } else if (strcmp(name, "--max-rounds") == 0) {
            if (!parse_u32_option(value, &options->max_rounds)) return false;
        } else if (strcmp(name, "--rng-seed") == 0) {
            if (!parse_u64(value, &options->rng_seed)) return false;
        } else {
            fprintf(stderr, "unknown option: %s\n", name);
            return false;
        }
    }
    return true;
}

int main(int argc, char **argv) {
    @autoreleasepool {
        if (argc < 2) {
            usage(stderr);
            return 2;
        }
        bool selftest = strcmp(argv[1], "--selftest") == 0;
        bool benchmark = strcmp(argv[1], "--bench") == 0;
        if (strcmp(argv[1], "--help") == 0) {
            usage(stdout);
            return 0;
        }
        Options options = {.t = 10,
                           .n = 40,
                           .chains = benchmark ? 8192 : 4096,
                           .iterations_per_round = benchmark ? 512 : 1024,
                           .max_rounds = benchmark ? 4 : 60,
                           .rng_seed = 1};
        int option_start = 2;
        if (!selftest && !benchmark) {
            if (argc < 3 || !parse_int(argv[1], &options.t) ||
                !parse_int(argv[2], &options.n)) {
                usage(stderr);
                return 2;
            }
            option_start = 3;
        }
        if (!parse_options(argc, argv, option_start, selftest, &options)) {
            usage(stderr);
            return 2;
        }
        if (!selftest && !benchmark &&
            (options.t < 2 || options.n < 2 || options.n > MAX_VERTICES)) {
            fprintf(stderr, "require 2 <= t and 2 <= n <= 64\n");
            return 2;
        }

        MetalFarm farm;
        if (!make_metal_farm(&farm)) {
            return 1;
        }
        printf("Metal device: %s\n", farm.device.name.UTF8String);
        if (selftest) {
            return run_selftest(&farm, options.rng_seed) ? 0 : 1;
        }
        if (benchmark) {
            return run_benchmark(&farm, &options) ? 0 : 1;
        }

        FarmResult result = run_farm(&farm, &options, false, true);
        if (!result.invariant_ok) {
            return 1;
        }
        printf("RESULT=%s\n", result.found ? "FOUND" : "NOT_FOUND");
        printf("BEST_SAMPLED_INDEPENDENCE=%d\n", result.best_sampled);
        if (result.best_exact <= options.n) {
            printf("BEST_EXACT_INDEPENDENCE=%d\n", result.best_exact);
        } else {
            printf("BEST_EXACT_INDEPENDENCE=UNMEASURED\n");
        }
        printf("CLAIMS_CPU_CHECKED=%" PRIu64 " RESTARTS=%" PRIu64 "\n",
               result.claims_checked, result.restarts);
        printf("CHAIN_ITERATIONS=%" PRIu64 " ROUNDS=%u ELAPSED_SECONDS=%.6f\n",
               result.chain_iterations, result.rounds, result.elapsed);
        if (result.found) {
            if (!exact_witness(&result.graph, options.t)) {
                fprintf(stderr, "refusing to print a GPU result rejected by the CPU verifier\n");
                return 1;
            }
            printf("ofBits upper-triangular rows:\n");
            print_upper_rows(&result.graph);
            return 0;
        }
        if (result.best_exact <= options.n) {
            printf("best-effort ofBits upper-triangular rows (NOT A WITNESS):\n");
            print_upper_rows(&result.exact_graph);
        }
        return 1;
    }
}
