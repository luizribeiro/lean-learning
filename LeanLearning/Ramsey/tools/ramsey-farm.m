/*
 * Metal chain farm for triangle-free Ramsey witness hunts.
 *
 * Build:
 * clang -fobjc-arc -O2 -Wall -Wextra -Werror -framework Metal -framework Foundation -o ramsey-farm LeanLearning/Ramsey/tools/ramsey-farm.m
 */

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <inttypes.h>
#include <fcntl.h>
#include <signal.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <unistd.h>

#include "ramsey_common.h"

enum {
    MAX_COLORS = 4,
    RECENT_FLIPS = 16,
    FINALISTS_PER_ROUND = 4,
    CHECKPOINT_VERSION = 3,
    CHAIN_STATE_SIZE = 1632,
    COLOR_CHAIN_STATE_SIZE = 6248,
    /* 130 follows the conventional 128 + SIGINT exit-status encoding. */
    INTERRUPTED_EXIT = 130
};

static const uint8_t CHECKPOINT_MAGIC[8] = {'R', 'A', 'M', 'F', 'A', 'R', 'M', '\0'};
static volatile sig_atomic_t interrupt_count = 0;
static uint32_t selftest_interrupt_at_round = 0;
static bool selftest_fail_journal_append = false;

/* Keep this layout synchronized with MSL ChainState and the size/offset asserts. */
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
    uint64_t rows[MAX_COLORS][MAX_VERTICES];
    uint64_t best_rows[MAX_COLORS][MAX_VERTICES];
    uint64_t claim_rows[MAX_COLORS][MAX_VERTICES];
    uint64_t rng;
    uint32_t best;
    uint32_t claim;
    uint32_t stagnation;
    uint32_t initialized;
    uint32_t recent[RECENT_FLIPS];
    uint32_t cursor;
    uint32_t claim_serial;
    uint64_t objective;
} ColorChainState;

typedef struct {
    int32_t add_bias;
    int32_t remove_bias;
    uint32_t random_skip;
    uint32_t greedy_samples;
    uint32_t tabu_tenure;
    uint32_t growth_multiplier;
    uint32_t stall_rounds;
} Policy;

#define POLICY_FIELDS(X) \
    X(ADD_BIAS, add_bias, "add-bias", -1000000, 1000000, -640) \
    X(REMOVE_BIAS, remove_bias, "remove-bias", -1000000, 1000000, 128) \
    X(RANDOM_SKIP, random_skip, "random-skip", 1, UINT32_MAX, 8) \
    X(GREEDY_SAMPLES, greedy_samples, "greedy-samples", 1, 1024, 8) \
    X(TABU_TENURE, tabu_tenure, "tabu-tenure", 1, RECENT_FLIPS, 16) \
    X(GROWTH_MULTIPLIER, growth_multiplier, "growth-multiplier", 1, 65535, 12) \
    X(STALL_ROUNDS, stall_rounds, "stall-rounds", 1, UINT32_MAX, 3)

#define POLICY_DEFAULT(tag, member, name, minimum, maximum, default_value) \
    .member = default_value,
#define DEFAULT_POLICY ((Policy){POLICY_FIELDS(POLICY_DEFAULT)})

enum {
#define POLICY_INDEX(tag, member, name, minimum, maximum, default_value) POLICY_INDEX_##tag,
    POLICY_FIELDS(POLICY_INDEX)
#undef POLICY_INDEX
    POLICY_FIELD_COUNT
};

#define POLICY_MASK(index) (UINT32_C(1) << (index))
#define POLICY_ALL (POLICY_MASK(POLICY_FIELD_COUNT) - 1)

typedef struct {
    const char *name;
    size_t offset;
    int64_t minimum;
    int64_t maximum;
} PolicyField;

static const PolicyField POLICY_FIELD_TABLE[] = {
#define POLICY_DESCRIPTOR(tag, member, name, minimum, maximum, default_value) \
    {name, offsetof(Policy, member), minimum, maximum},
    POLICY_FIELDS(POLICY_DESCRIPTOR)
#undef POLICY_DESCRIPTOR
};

_Static_assert(sizeof(POLICY_FIELD_TABLE) / sizeof(POLICY_FIELD_TABLE[0]) ==
               POLICY_FIELD_COUNT, "Policy descriptor table must cover every field");

static int64_t policy_field_value(const Policy *policy, const PolicyField *field);

static bool print_policy_schema(FILE *stream) {
    const Policy defaults = DEFAULT_POLICY;
    for (size_t i = 0; i < POLICY_FIELD_COUNT; ++i) {
        const PolicyField *field = &POLICY_FIELD_TABLE[i];
        if (fprintf(stream, "%s %" PRId64 " %" PRId64 " %" PRId64 "\n", field->name,
                    policy_field_value(&defaults, field), field->minimum, field->maximum) < 0) {
            return false;
        }
    }
    return true;
}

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
    Policy policy;
    uint32_t mode;
    uint32_t color_count;
    uint32_t thresholds[MAX_COLORS];
} KernelParams;

_Static_assert(sizeof(ChainState) == CHAIN_STATE_SIZE, "ChainState layout must match Metal");
_Static_assert(sizeof(ColorChainState) == COLOR_CHAIN_STATE_SIZE,
               "ColorChainState layout must match Metal");
_Static_assert(offsetof(ChainState, rng) == 1536, "ChainState layout must match Metal");
_Static_assert(offsetof(ColorChainState, rng) == 6144,
               "ColorChainState layout must match Metal");
_Static_assert(sizeof(Policy) == 28, "Policy layout must match Metal");
_Static_assert(offsetof(KernelParams, policy) == 40, "KernelParams layout must match Metal");
_Static_assert(sizeof(KernelParams) == 96, "KernelParams layout must match Metal");

typedef struct {
    int n;
    int k;
    int thresholds[MAX_COLORS];
    Graph planes[MAX_COLORS];
} FarmColoring;

typedef struct {
    int t;
    int n;
    int k;
    int thresholds[MAX_COLORS];
    uint32_t chains;
    uint32_t iterations_per_round;
    uint32_t max_rounds;
    uint64_t rng_seed;
    uint32_t checkpoint_every;
    Policy policy;
    const char *checkpoint_path;
    const char *resume_path;
    const char *journal_path;
    bool t_n_explicit;
    bool colors_mode;
    bool chains_explicit;
    bool iterations_explicit;
    bool max_rounds_explicit;
    bool seed_explicit;
    bool checkpoint_every_explicit;
    bool trial;
    uint32_t policy_explicit_mask;
    uint32_t policy_cli_override_mask;
    Policy policy_cli_overrides;
} Options;

typedef struct {
    bool found;
    bool invariant_ok;
    bool rng_distinct;
    Graph graph;
    Graph exact_graph;
    FarmColoring coloring;
    FarmColoring exact_coloring;
    int best_sampled;
    int best_exact;
    uint64_t chain_iterations;
    uint32_t rounds;
    uint32_t first_round_at_best;
    uint64_t claims_checked;
    uint64_t batch_checked;
    uint64_t restarts;
    double elapsed;
    bool interrupted;
    bool io_ok;
    uint64_t journal_entries;
} FarmResult;

typedef struct {
    uint8_t magic[8];
    uint32_t version;
    uint32_t header_size;
    uint32_t chain_state_size;
    uint32_t t;
    uint32_t n;
    uint32_t chain_count;
    uint32_t iterations_per_round;
    uint32_t target_max_rounds;
    uint32_t checkpoint_every;
    uint32_t best_sampled;
    uint32_t best_exact;
    uint32_t first_round_at_best;
    Policy policy;
    uint32_t mode;
    uint32_t color_count;
    uint32_t thresholds[MAX_COLORS];
    uint32_t reserved;
    uint64_t rng_seed;
    uint64_t completed_rounds;
    uint64_t chain_iterations;
    uint64_t claims_checked;
    uint64_t restart_count;
    uint64_t batch_checked;
    uint64_t exact_rows[MAX_VERTICES];
    uint64_t exact_color_rows[MAX_COLORS][MAX_VERTICES];
} CheckpointHeader;

typedef struct {
    CheckpointHeader header;
    void *states;
} CheckpointData;

typedef struct {
    id<MTLDevice> device;
    id<MTLCommandQueue> queue;
    id<MTLComputePipelineState> pipeline;
    id<MTLComputePipelineState> color_pipeline;
} MetalFarm;

typedef struct {
    uint64_t *hashes;
    size_t count;
    size_t capacity;
} FinalistTracker;

typedef struct {
    id<MTLBuffer> buffer;
    ChainState *states;
    ColorChainState *color_states;
    uint32_t *last_claims;
    uint64_t *seen_hashes;
    FinalistTracker tracker;
    FILE *journal;
} FarmHost;

static bool format_trial_line(char *line, size_t capacity, const Options *options,
                              const FarmResult *result, double elapsed);
static bool load_policy_file(const char *path, Policy *policy, uint32_t *mask, bool report);

static const char *const KERNEL_SOURCE =
    "#include <metal_stdlib>\n"
    "using namespace metal;\n"
    "constant uint RECENT_FLIPS = 16;\n"
    "// Keep this layout synchronized with host ChainState and its size assert.\n"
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
    "// The three plane blocks put rng at byte offset 6144 on host and device.\n"
    "struct ColorChainState {\n"
    "  ulong rows[4][64]; ulong best_rows[4][64]; ulong claim_rows[4][64];\n"
    "  ulong rng; uint best; uint claim; uint stagnation; uint initialized;\n"
    "  uint recent[16]; uint cursor; uint claim_serial; ulong objective;\n"
    "};\n"
    "// Keep this layout synchronized with host Policy and its 28-byte assert.\n"
    "struct Policy {\n"
    "  int add_bias; int remove_bias; uint random_skip; uint greedy_samples;\n"
    "  uint tabu_tenure; uint growth_multiplier; uint stall_rounds;\n"
    "};\n"
    "// Keep this layout synchronized with host KernelParams and its 72-byte assert.\n"
    "struct KernelParams {\n"
    "  uint n; uint t; uint chain_count; uint iterations;\n"
    "  uint minimum_degree; uint maximum_degree; uint round; uint padding;\n"
    "  ulong seed;\n"
    "  Policy policy;\n"
    "  uint mode; uint color_count; uint thresholds[4];\n"
    "};\n"
    "static_assert(sizeof(ChainState) == 1632);\n"
    "static_assert(sizeof(ColorChainState) == 6248);\n"
    "static_assert(__builtin_offsetof(ColorChainState, rng) == 6144);\n"
    "static_assert(sizeof(Policy) == 28);\n"
    "static_assert(sizeof(KernelParams) == 96);\n"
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
    "bool is_recent(thread uint *recent, uint code, uint tenure) {\n"
    "  for (uint i = 0; i < tenure; ++i) if (recent[i] == code) return true;\n"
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
    "    uint growth = params.n * params.n * params.policy.growth_multiplier;\n"
    "    for (uint pass = 0; pass < growth; ++pass) {\n"
    "      uint u = random_below(rng, params.n);\n"
    "      uint v = random_below(rng, params.n - 1); if (v >= u) ++v;\n"
    "      if (((rows[u] >> v) & 1ul) != 0 || (rows[u] & rows[v]) != 0) continue;\n"
    "      uint du = popcount(rows[u]); uint dv = popcount(rows[v]);\n"
    "      if (du >= params.maximum_degree || dv >= params.maximum_degree) continue;\n"
    "      if (du < target || dv < target ||\n"
    "          next_rng(rng) % ulong(params.policy.random_skip) == 0) flip_edge(rows, u, v);\n"
    "    }\n"
    "  } else {\n"
    "    for (uint i = 0; i < 64; ++i) rows[i] = state.rows[i];\n"
    "    for (uint i = 0; i < 16; ++i) recent[i] = state.recent[i];\n"
    "  }\n"
    "  for (uint iteration = 0; iteration < params.iterations; ++iteration) {\n"
    "    ulong violation = 0; uint violation_size = 0;\n"
    "    for (uint sample = 0; sample < params.policy.greedy_samples; ++sample) {\n"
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
    "    // Fixed-point biases and *32 replace CPU float temperature.\n"
    "    int best_score = 0x7fffffff; uint move_u = 0; uint move_v = 0; bool found = false;\n"
    "    ulong left = violation;\n"
    "    while (left != 0) {\n"
    "      uint u = ctz(left); left &= left - 1; ulong right = left;\n"
    "      while (right != 0) {\n"
    "        uint v = ctz(right); right &= right - 1; ulong common = rows[u] & rows[v];\n"
    "        if (common == 0) {\n"
    "          uint code = edge_code(u, v);\n"
    "          if (!is_recent(recent, code, params.policy.tabu_tenure)) {\n"
    "            int score = params.policy.add_bias + 32 * edge_penalty_delta(rows, u, v, true,\n"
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
    "              if (is_recent(recent, code, params.policy.tabu_tenure)) continue;\n"
    "              int score = params.policy.remove_bias + 32 * edge_penalty_delta(rows, endpoint, blocker, false,\n"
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
    "      recent[cursor % params.policy.tabu_tenure] = edge_code(move_u, move_v); ++cursor;\n"
    "    } else {\n"
    "      for (uint i = 0; i < 16; ++i) recent[i] = 0;\n"
    "    }\n"
    "  }\n"
    "  for (uint i = 0; i < 64; ++i) state.rows[i] = rows[i];\n"
    "  for (uint i = 0; i < 16; ++i) state.recent[i] = recent[i];\n"
    "  state.rng = rng; state.best = best; state.stagnation = stagnation;\n"
    "  state.cursor = cursor; state.initialized = 1;\n"
    "}\n"
    "ulong color_edge_cliques(thread ulong rows[4][64], uint color, uint threshold,\n"
    "                         uint u, uint v) {\n"
    "  ulong common = rows[color][u] & rows[color][v];\n"
    "  if (threshold == 3) return popcount(common);\n"
    "  ulong count = 0; ulong left = common;\n"
    "  while (left != 0) {\n"
    "    uint a = ctz(left); left &= left - 1;\n"
    "    if (threshold == 4) { count += popcount(rows[color][a] & left); continue; }\n"
    "    ulong middle = rows[color][a] & left;\n"
    "    while (middle != 0) {\n"
    "      uint b = ctz(middle); middle &= middle - 1;\n"
    "      count += popcount(middle & rows[color][b]);\n"
    "    }\n"
    "  }\n"
    "  return count;\n"
    "}\n"
    "void color_set_edge(thread ulong rows[4][64], uint old_color, uint new_color,\n"
    "                    uint u, uint v) {\n"
    "  ulong ub = 1ul << u; ulong vb = 1ul << v;\n"
    "  rows[old_color][u] &= ~vb; rows[old_color][v] &= ~ub;\n"
    "  rows[new_color][u] |= vb; rows[new_color][v] |= ub;\n"
    "}\n"
    "bool color_find_violation(thread ulong rows[4][64], constant KernelParams &params,\n"
    "                          thread ulong &rng, thread uint *clique,\n"
    "                          thread uint &clique_size, thread uint &color) {\n"
    "  uint color_start = random_below(rng, params.color_count);\n"
    "  uint vertex_start = random_below(rng, params.n);\n"
    "  for (uint color_step = 0; color_step < params.color_count; ++color_step) {\n"
    "    color = (color_start + color_step) % params.color_count;\n"
    "    for (uint vertex_step = 0; vertex_step < params.n; ++vertex_step) {\n"
    "      uint u = (vertex_start + vertex_step) % params.n; ulong neighbors = rows[color][u];\n"
    "      while (neighbors != 0) {\n"
    "        uint v = ctz(neighbors); neighbors &= neighbors - 1;\n"
    "        ulong common = rows[color][u] & rows[color][v];\n"
    "        if (params.thresholds[color] == 3 && common != 0) {\n"
    "          clique[0] = u; clique[1] = v; clique[2] = ctz(common);\n"
    "          clique_size = 3; return true;\n"
    "        }\n"
    "        ulong left = common;\n"
    "        while (left != 0) {\n"
    "          uint a = ctz(left); left &= left - 1; ulong middle = rows[color][a] & left;\n"
    "          if (params.thresholds[color] == 4 && middle != 0) {\n"
    "            clique[0] = u; clique[1] = v; clique[2] = a; clique[3] = ctz(middle);\n"
    "            clique_size = 4; return true;\n"
    "          }\n"
    "          while (middle != 0) {\n"
    "            uint b = ctz(middle); middle &= middle - 1;\n"
    "            ulong closing = rows[color][b] & middle;\n"
    "            if (params.thresholds[color] == 5 && closing != 0) {\n"
    "              clique[0] = u; clique[1] = v; clique[2] = a; clique[3] = b;\n"
    "              clique[4] = ctz(closing); clique_size = 5; return true;\n"
    "            }\n"
    "          }\n"
    "        }\n"
    "      }\n"
    "    }\n"
    "  }\n"
    "  return false;\n"
    "}\n"
    "kernel void hunt_colors(device ColorChainState *states [[buffer(0)]],\n"
    "                        constant KernelParams &params [[buffer(1)]],\n"
    "                        uint tid [[thread_position_in_grid]]) {\n"
    "  if (tid >= params.chain_count) return;\n"
    "  device ColorChainState &state = states[tid];\n"
    "  ulong rows[4][64]; uint recent[16];\n"
    "  ulong rng = state.rng; uint cursor = state.cursor; uint best = state.best;\n"
    "  uint stagnation = state.stagnation; ulong objective = state.objective;\n"
    "  if (state.initialized == 0) {\n"
    "    rng = mix64(params.seed ^ (ulong(tid) + 1ul) * 0x9e3779b97f4a7c15ul\n"
    "                ^ (ulong(params.round) + 1ul) * 0xd1b54a32d192ed03ul);\n"
    "    if (rng == 0) rng = 0x9e3779b97f4a7c15ul;\n"
    "    for (uint c = 0; c < 4; ++c) for (uint i = 0; i < 64; ++i) rows[c][i] = 0;\n"
    "    for (uint i = 0; i < 16; ++i) recent[i] = 0;\n"
    "    cursor = 0; best = 0xffffffffu; stagnation = 0; objective = 0;\n"
    "    for (uint u = 0; u < params.n; ++u) for (uint v = u + 1; v < params.n; ++v) {\n"
    "      uint color = random_below(rng, params.color_count); ulong ub = 1ul << u;\n"
    "      ulong vb = 1ul << v; rows[color][u] |= vb; rows[color][v] |= ub;\n"
    "      objective += color_edge_cliques(rows, color, params.thresholds[color], u, v);\n"
    "    }\n"
    "  } else {\n"
    "    for (uint c = 0; c < 4; ++c) for (uint i = 0; i < 64; ++i)\n"
    "      rows[c][i] = state.rows[c][i];\n"
    "    for (uint i = 0; i < 16; ++i) recent[i] = state.recent[i];\n"
    "  }\n"
    "  for (uint iteration = 0; iteration < params.iterations; ++iteration) {\n"
    "    if (objective < ulong(best)) {\n"
    "      best = uint(objective); stagnation = 0;\n"
    "      for (uint c = 0; c < 4; ++c) for (uint i = 0; i < 64; ++i)\n"
    "        state.best_rows[c][i] = rows[c][i];\n"
    "    } else { ++stagnation; }\n"
    "    if (objective == 0) {\n"
    "      state.claim = 0; ++state.claim_serial;\n"
    "      for (uint c = 0; c < 4; ++c) for (uint i = 0; i < 64; ++i)\n"
    "        state.claim_rows[c][i] = rows[c][i];\n"
    "      continue;\n"
    "    }\n"
    "    ulong best_score = ~0ul, move_objective = objective;\n"
    "    uint move_u = 0, move_v = 0, move_old = 0, move_new = 0;\n"
    "    bool found = false;\n"
    "    uint clique[5], clique_size = 0, violation_color = 0;\n"
    "    bool has_violation = color_find_violation(rows, params, rng,\n"
    "                                               clique, clique_size, violation_color);\n"
    "    if (has_violation) for (uint left = 0; left < clique_size; ++left) {\n"
    "      for (uint right = left + 1; right < clique_size; ++right) {\n"
    "        uint u = min(clique[left], clique[right]);\n"
    "        uint v = max(clique[left], clique[right]);\n"
    "        ulong removed = color_edge_cliques(rows, violation_color,\n"
    "                                            params.thresholds[violation_color], u, v);\n"
    "        for (uint new_color = 0; new_color < params.color_count; ++new_color) {\n"
    "          if (new_color == violation_color) continue;\n"
    "          uint code = (u * 64 + v) * 4 + new_color + 1;\n"
    "          ulong added = color_edge_cliques(rows, new_color, params.thresholds[new_color], u, v);\n"
    "          ulong next_objective = objective - removed + added;\n"
    "          if (is_recent(recent, code, params.policy.tabu_tenure) &&\n"
    "              next_objective >= ulong(best)) continue;\n"
    "          ulong score = next_objective * 32ul + (next_rng(rng) & 31ul);\n"
    "          if (!found || score < best_score) {\n"
    "            found = true; best_score = score; move_u = u; move_v = v;\n"
    "            move_old = violation_color; move_new = new_color;\n"
    "            move_objective = next_objective;\n"
    "          }\n"
    "        }\n"
    "      }\n"
    "    }\n"
    "    if (found) {\n"
    "      color_set_edge(rows, move_old, move_new, move_u, move_v);\n"
    "      objective = move_objective;\n"
    "      recent[cursor % params.policy.tabu_tenure] =\n"
    "        (move_u * 64 + move_v) * 4 + move_old + 1; ++cursor;\n"
    "    } else { for (uint i = 0; i < 16; ++i) recent[i] = 0; }\n"
    "    if (objective < ulong(best)) {\n"
    "      best = uint(objective); stagnation = 0;\n"
    "      for (uint c = 0; c < 4; ++c) for (uint i = 0; i < 64; ++i)\n"
    "        state.best_rows[c][i] = rows[c][i];\n"
    "    }\n"
    "    if (objective == 0) {\n"
    "      state.claim = 0; ++state.claim_serial;\n"
    "      for (uint c = 0; c < 4; ++c) for (uint i = 0; i < 64; ++i)\n"
    "        state.claim_rows[c][i] = rows[c][i];\n"
    "    }\n"
    "  }\n"
    "  for (uint c = 0; c < 4; ++c) for (uint i = 0; i < 64; ++i)\n"
    "    state.rows[c][i] = rows[c][i];\n"
    "  for (uint i = 0; i < 16; ++i) state.recent[i] = recent[i];\n"
    "  state.rng = rng; state.best = best; state.stagnation = stagnation;\n"
    "  state.cursor = cursor; state.initialized = 1; state.objective = objective;\n"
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

static FarmColoring coloring_from_rows(
    const uint64_t rows[MAX_COLORS][MAX_VERTICES], int n, int k,
    const int thresholds[MAX_COLORS]) {
    FarmColoring coloring = {.n = n, .k = k};
    memcpy(coloring.thresholds, thresholds, sizeof(coloring.thresholds));
    for (int color = 0; color < MAX_COLORS; ++color) {
        coloring.planes[color] = graph_from_rows(rows[color], n);
    }
    return coloring;
}

static bool coloring_partition_valid(const FarmColoring *coloring) {
    uint64_t mask = full_mask(coloring->n);
    for (int color = 0; color < MAX_COLORS; ++color) {
        const Graph *plane = &coloring->planes[color];
        for (int u = coloring->n; u < MAX_VERTICES; ++u) {
            if (plane->rows[u] != 0) return false;
        }
        for (int u = 0; u < coloring->n; ++u) {
            if ((plane->rows[u] & ~mask) != 0 ||
                ((plane->rows[u] >> u) & UINT64_C(1)) != 0) return false;
            if (color >= coloring->k && plane->rows[u] != 0) return false;
            for (int v = u + 1; v < coloring->n; ++v) {
                if (((plane->rows[u] >> v) & UINT64_C(1)) !=
                    ((plane->rows[v] >> u) & UINT64_C(1))) return false;
            }
        }
    }
    for (int u = 0; u < coloring->n; ++u) {
        uint64_t expected = mask & ~(UINT64_C(1) << u);
        uint64_t covered = 0;
        for (int color = 0; color < coloring->k; ++color) {
            if ((covered & coloring->planes[color].rows[u]) != 0) return false;
            covered |= coloring->planes[color].rows[u];
        }
        if (covered != expected) return false;
    }
    return true;
}

static uint64_t coloring_objective(const FarmColoring *coloring) {
    uint64_t objective = 0;
    for (int color = 0; color < coloring->k; ++color) {
        objective += count_cliques(&coloring->planes[color],
                                   coloring->thresholds[color], false);
    }
    return objective;
}

static uint64_t bounded_edge_cliques(const Graph *plane, int threshold, int u, int v) {
    uint64_t common = plane->rows[u] & plane->rows[v];
    if (threshold == 3) return (uint64_t)__builtin_popcountll(common);
    uint64_t count = 0;
    uint64_t left = common;
    while (left != 0) {
        int a = __builtin_ctzll(left);
        left &= left - 1;
        if (threshold == 4) {
            count += (uint64_t)__builtin_popcountll(plane->rows[a] & left);
            continue;
        }
        uint64_t middle = plane->rows[a] & left;
        while (middle != 0) {
            int b = __builtin_ctzll(middle);
            middle &= middle - 1;
            count += (uint64_t)__builtin_popcountll(middle & plane->rows[b]);
        }
    }
    return count;
}

static bool coloring_exact_gate(const FarmColoring *coloring) {
    return coloring_partition_valid(coloring) && coloring_objective(coloring) == 0;
}

static uint64_t coloring_hash(const FarmColoring *coloring) {
    uint64_t hash = UINT64_C(1469598103934665603);
    for (int color = 0; color < coloring->k; ++color) {
        for (int u = 0; u < coloring->n; ++u) {
            hash ^= coloring->planes[color].rows[u];
            hash *= UINT64_C(1099511628211);
        }
    }
    return hash;
}

static void print_coloring(FILE *stream, const FarmColoring *coloring) {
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

static int64_t policy_field_value(const Policy *policy, const PolicyField *field) {
    const uint8_t *address = (const uint8_t *)policy + field->offset;
    return field->minimum < 0 ? (int64_t)*(const int32_t *)address :
                                (int64_t)*(const uint32_t *)address;
}

static void set_policy_field_value(Policy *policy, const PolicyField *field, int64_t value) {
    uint8_t *address = (uint8_t *)policy + field->offset;
    if (field->minimum < 0) *(int32_t *)address = (int32_t)value;
    else *(uint32_t *)address = (uint32_t)value;
}

static bool policy_valid(const Policy *policy, bool report) {
    for (size_t i = 0; i < POLICY_FIELD_COUNT; ++i) {
        int64_t value = policy_field_value(policy, &POLICY_FIELD_TABLE[i]);
        if (value < POLICY_FIELD_TABLE[i].minimum || value > POLICY_FIELD_TABLE[i].maximum) {
            if (report) {
                fprintf(stderr, "policy value for %s is out of range\n",
                        POLICY_FIELD_TABLE[i].name);
            }
            return false;
        }
    }
    return true;
}

static bool policies_match_masked(const Policy *left, const Policy *right, uint32_t mask) {
    for (size_t i = 0; i < POLICY_FIELD_COUNT; ++i) {
        if ((mask & POLICY_MASK(i)) != 0 &&
            policy_field_value(left, &POLICY_FIELD_TABLE[i]) !=
            policy_field_value(right, &POLICY_FIELD_TABLE[i])) return false;
    }
    return true;
}

static uint64_t policy_hash(const Policy *policy) {
    uint64_t hash = UINT64_C(1469598103934665603);
    for (size_t field = 0; field < POLICY_FIELD_COUNT; ++field) {
        uint32_t value = (uint32_t)policy_field_value(policy, &POLICY_FIELD_TABLE[field]);
        for (unsigned shift = 0; shift < 32; shift += 8) {
            hash ^= (value >> shift) & UINT32_C(0xff);
            hash *= UINT64_C(1099511628211);
        }
    }
    return hash;
}

static void handle_sigint(int signal_number) {
    (void)signal_number;
    if (interrupt_count != 0) {
        _exit(INTERRUPTED_EXIT);
    }
    interrupt_count = 1;
}

static bool install_signal_handler(void) {
    struct sigaction action = {0};
    action.sa_handler = handle_sigint;
    sigemptyset(&action.sa_mask);
    if (sigaction(SIGINT, &action, NULL) != 0) {
        perror("sigaction");
        return false;
    }
    return true;
}

static bool write_full(int fd, const void *data, size_t length) {
    const uint8_t *cursor = data;
    while (length != 0) {
        ssize_t written = write(fd, cursor, length);
        if (written < 0 && errno == EINTR) continue;
        if (written <= 0) return false;
        cursor += (size_t)written;
        length -= (size_t)written;
    }
    return true;
}

static bool read_full(int fd, void *data, size_t length) {
    uint8_t *cursor = data;
    while (length != 0) {
        ssize_t count = read(fd, cursor, length);
        if (count < 0 && errno == EINTR) continue;
        if (count <= 0) return false;
        cursor += (size_t)count;
        length -= (size_t)count;
    }
    return true;
}

static CheckpointHeader make_checkpoint_header(const Options *options,
                                               const FarmResult *result) {
    CheckpointHeader header = {0};
    memcpy(header.magic, CHECKPOINT_MAGIC, sizeof(header.magic));
    header.version = CHECKPOINT_VERSION;
    header.header_size = (uint32_t)sizeof(header);
    header.chain_state_size =
        options->colors_mode ? COLOR_CHAIN_STATE_SIZE : CHAIN_STATE_SIZE;
    header.t = (uint32_t)options->t;
    header.n = (uint32_t)options->n;
    header.chain_count = options->chains;
    header.iterations_per_round = options->iterations_per_round;
    header.target_max_rounds = options->max_rounds;
    header.checkpoint_every = options->checkpoint_every;
    header.best_sampled = (uint32_t)result->best_sampled;
    header.best_exact = (uint32_t)result->best_exact;
    header.first_round_at_best = result->first_round_at_best;
    header.policy = options->policy;
    header.mode = options->colors_mode ? 1 : 0;
    header.color_count = (uint32_t)options->k;
    for (int color = 0; color < MAX_COLORS; ++color) {
        header.thresholds[color] = (uint32_t)options->thresholds[color];
    }
    header.rng_seed = options->rng_seed;
    header.completed_rounds = result->rounds;
    header.chain_iterations = result->chain_iterations;
    header.claims_checked = result->claims_checked;
    header.restart_count = result->restarts;
    header.batch_checked = result->batch_checked;
    memcpy(header.exact_rows, result->exact_graph.rows, sizeof(header.exact_rows));
    for (int color = 0; color < MAX_COLORS; ++color) {
        memcpy(header.exact_color_rows[color], result->exact_coloring.planes[color].rows,
               sizeof(header.exact_color_rows[color]));
    }
    return header;
}

static bool write_checkpoint_image(const char *path, const CheckpointHeader *header,
                                   const void *states) {
    size_t temporary_length = strlen(path) + sizeof(".tmp");
    char *temporary = malloc(temporary_length);
    if (temporary == NULL) return false;
    (void)snprintf(temporary, temporary_length, "%s.tmp", path);
    int fd = open(temporary, O_WRONLY | O_CREAT | O_TRUNC, 0666);
    size_t state_bytes = (size_t)header->chain_count * header->chain_state_size;
    bool ok = fd >= 0 && write_full(fd, header, sizeof(*header)) &&
              write_full(fd, states, state_bytes) && fsync(fd) == 0;
    if (fd >= 0 && close(fd) != 0) ok = false;
    if (ok && rename(temporary, path) != 0) ok = false;
    if (!ok) {
        fprintf(stderr, "could not atomically write checkpoint %s\n", path);
        (void)unlink(temporary);
    }
    free(temporary);
    return ok;
}

static bool write_checkpoint(const char *path, const Options *options,
                             const FarmResult *result, const void *states) {
    CheckpointHeader header = make_checkpoint_header(options, result);
    if (!write_checkpoint_image(path, &header, states)) return false;
    printf("checkpoint: wrote %s at round=%u\n", path, result->rounds);
    fflush(stdout);
    return true;
}

static bool validate_checkpoint_header(const CheckpointHeader *header, off_t file_size,
                                       bool report) {
    bool magic = memcmp(header->magic, CHECKPOINT_MAGIC, sizeof(header->magic)) == 0;
    if (magic && header->version != CHECKPOINT_VERSION) {
        if (report) {
            fprintf(stderr, "checkpoint version %u is incompatible; expected mode-aware "
                            "version %u\n", header->version, CHECKPOINT_VERSION);
        }
        return false;
    }
    uint32_t expected_state_size =
        header->mode == 1 ? COLOR_CHAIN_STATE_SIZE : CHAIN_STATE_SIZE;
    bool identity = magic && header->version == CHECKPOINT_VERSION &&
                    header->header_size == sizeof(*header) &&
                    header->chain_state_size == expected_state_size;
    bool classic_bounds = header->mode == 0 && header->t >= 2 && header->t <= header->n &&
                          header->color_count == 0;
    bool color_bounds = header->mode == 1 && header->color_count >= 2 &&
                        header->color_count <= MAX_COLORS;
    for (uint32_t color = 0; color < header->color_count && color_bounds; ++color) {
        color_bounds = header->thresholds[color] >= 3 && header->thresholds[color] <= 5;
    }
    bool bounds = header->n >= 2 && header->n <= MAX_VERTICES &&
                  (classic_bounds || color_bounds) && header->chain_count != 0 &&
                  header->iterations_per_round != 0 && header->checkpoint_every != 0 &&
                  header->completed_rounds <= UINT32_MAX &&
                  header->first_round_at_best <= header->completed_rounds &&
                  policy_valid(&header->policy, false);
    uint64_t expected = sizeof(*header) +
                        (uint64_t)header->chain_count * header->chain_state_size;
    if (!identity || !bounds || expected != (uint64_t)file_size) {
        if (report) fprintf(stderr, "checkpoint header or file size is invalid\n");
        return false;
    }
    return true;
}

static bool apply_checkpoint_options(const CheckpointHeader *header, Options *options,
                                     bool report) {
    bool target_mismatch = false;
    if (options->t_n_explicit) {
        target_mismatch = options->colors_mode != (header->mode == 1) ||
                          options->n != (int)header->n;
        if (!target_mismatch && options->colors_mode) {
            target_mismatch = options->k != (int)header->color_count;
            for (int color = 0; color < options->k && !target_mismatch; ++color) {
                target_mismatch =
                    options->thresholds[color] != (int)header->thresholds[color];
            }
        } else if (!target_mismatch) {
            target_mismatch = options->t != (int)header->t;
        }
    }
    bool mismatch = target_mismatch ||
                    (options->chains_explicit && options->chains != header->chain_count) ||
                    (options->iterations_explicit &&
                     options->iterations_per_round != header->iterations_per_round) ||
                    (options->seed_explicit && options->rng_seed != header->rng_seed) ||
                    (options->checkpoint_every_explicit &&
                     options->checkpoint_every != header->checkpoint_every) ||
                    !policies_match_masked(&options->policy, &header->policy,
                                           options->policy_explicit_mask);
    if (mismatch) {
        if (report) fprintf(stderr, "checkpoint parameters do not match the CLI\n");
        return false;
    }
    options->t = (int)header->t;
    options->n = (int)header->n;
    options->colors_mode = header->mode == 1;
    options->k = (int)header->color_count;
    for (int color = 0; color < MAX_COLORS; ++color) {
        options->thresholds[color] = (int)header->thresholds[color];
    }
    options->chains = header->chain_count;
    options->iterations_per_round = header->iterations_per_round;
    options->rng_seed = header->rng_seed;
    options->checkpoint_every = header->checkpoint_every;
    options->policy = header->policy;
    if (!options->max_rounds_explicit) options->max_rounds = header->target_max_rounds;
    if ((uint64_t)options->max_rounds < header->completed_rounds) {
        if (report) fprintf(stderr, "--max-rounds is below the checkpoint's completed rounds\n");
        return false;
    }
    return true;
}

static bool validate_checkpoint_summary(const CheckpointHeader *header, bool report) {
    uint32_t maximum = header->mode == 1 ? INT_MAX : header->n + 1;
    uint32_t minimum = header->mode == 1 ? 0 : 1;
    bool bounds = header->best_sampled >= minimum && header->best_sampled <= maximum &&
                  header->best_exact >= minimum && header->best_exact <= maximum;
    if (!bounds) {
        if (report) fprintf(stderr, "checkpoint summary bounds are invalid\n");
        return false;
    }
    if ((header->mode == 0 && header->best_exact == header->n + 1) ||
        (header->mode == 1 && header->best_exact == INT_MAX)) return true;
    if (header->mode == 1) {
        FarmColoring coloring = {.n = (int)header->n, .k = (int)header->color_count};
        for (int color = 0; color < MAX_COLORS; ++color) {
            coloring.thresholds[color] = (int)header->thresholds[color];
            coloring.planes[color] =
                graph_from_rows(header->exact_color_rows[color], (int)header->n);
        }
        bool verified = coloring_partition_valid(&coloring) &&
                        coloring_objective(&coloring) == header->best_exact;
        if (!verified && report) {
            fprintf(stderr, "checkpoint's persisted multicolor finalist failed CPU verification\n");
        }
        return verified;
    }
    Graph graph = graph_from_rows(header->exact_rows, (int)header->n);
    bool verified = graph_representation_valid(&graph) && !has_clique(&graph, 3, false) &&
                    exact_independence_number(&graph, 1) == (int)header->best_exact;
    if (!verified && report) {
        fprintf(stderr, "checkpoint's persisted exact finalist failed CPU verification\n");
    }
    return verified;
}

static bool load_checkpoint(const char *path, Options *options, CheckpointData *data,
                            bool report) {
    int fd = open(path, O_RDONLY);
    struct stat status;
    if (fd < 0) {
        if (report) fprintf(stderr, "cannot open checkpoint %s\n", path);
        return false;
    }
    bool unreadable = fstat(fd, &status) != 0 ||
                      !read_full(fd, &data->header, sizeof(data->header));
    bool ok = !unreadable && validate_checkpoint_header(&data->header, status.st_size, report) &&
              apply_checkpoint_options(&data->header, options, report) &&
              validate_checkpoint_summary(&data->header, report);
    size_t bytes = ok ? (size_t)data->header.chain_count *
                        data->header.chain_state_size : 0;
    if (ok) {
        data->states = malloc(bytes);
        if (data->states == NULL || !read_full(fd, data->states, bytes)) {
            unreadable = true;
            ok = false;
        }
    }
    if (fd >= 0) (void)close(fd);
    if (!ok) {
        free(data->states);
        data->states = NULL;
        if (report && unreadable) {
            fprintf(stderr, "checkpoint %s is unreadable or truncated\n", path);
        }
    }
    return ok;
}

static void restore_checkpoint_result(const CheckpointHeader *header, FarmResult *result) {
    result->best_sampled = (int)header->best_sampled;
    result->best_exact = (int)header->best_exact;
    result->rounds = (uint32_t)header->completed_rounds;
    result->first_round_at_best = header->first_round_at_best;
    result->chain_iterations = header->chain_iterations;
    result->claims_checked = header->claims_checked;
    result->restarts = header->restart_count;
    result->batch_checked = header->batch_checked;
    result->exact_graph.n = (int)header->n;
    memcpy(result->exact_graph.rows, header->exact_rows, sizeof(header->exact_rows));
    result->exact_coloring.n = (int)header->n;
    result->exact_coloring.k = (int)header->color_count;
    for (int color = 0; color < MAX_COLORS; ++color) {
        result->exact_coloring.thresholds[color] = (int)header->thresholds[color];
        result->exact_coloring.planes[color] =
            graph_from_rows(header->exact_color_rows[color], (int)header->n);
    }
}

static bool append_journal(FILE *journal, uint32_t round, const FarmResult *result,
                           const Graph *graph) {
    if (journal == NULL) return true;
    if (selftest_fail_journal_append) return false;
    if (fprintf(journal, "round=%u iterations=%" PRIu64 " exact=%d rows=[", round,
                result->chain_iterations, result->best_exact) < 0) return false;
    for (int u = 0; u < graph->n; ++u) {
        uint64_t lower = u == 63 ? UINT64_MAX : (UINT64_C(1) << (u + 1)) - 1;
        if (fprintf(journal, "%" PRIu64 "%s", graph->rows[u] & ~lower,
                    u + 1 == graph->n ? "]\n" : ",") < 0) return false;
    }
    return fflush(journal) == 0;
}

static bool append_color_journal(FILE *journal, uint32_t round, const FarmResult *result,
                                 const FarmColoring *coloring) {
    if (journal == NULL) return true;
    if (selftest_fail_journal_append) return false;
    if (fprintf(journal, "round=%u iterations=%" PRIu64 " objective=%d planes=",
                round, result->chain_iterations, result->best_exact) < 0) return false;
    if (fprintf(journal, "[") < 0) return false;
    for (int color = 0; color < coloring->k; ++color) {
        if (fprintf(journal, "[") < 0) return false;
        for (int u = 0; u < coloring->n; ++u) {
            if (fprintf(journal, "%" PRIu64 "%s", upper_row(&coloring->planes[color], u),
                        u + 1 == coloring->n ? "]" : ",") < 0) return false;
        }
        if (fprintf(journal, "%s", color + 1 == coloring->k ? "]\n" : ",") < 0) return false;
    }
    return fflush(journal) == 0;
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
    id<MTLFunction> color_function = [library newFunctionWithName:@"hunt_colors"];
    if (color_function == nil) {
        fprintf(stderr, "Metal function hunt_colors was not found\n");
        return false;
    }
    farm->color_pipeline =
        [farm->device newComputePipelineStateWithFunction:color_function error:&error];
    if (farm->color_pipeline == nil) {
        fprintf(stderr, "Metal multicolor pipeline creation failed: %s\n",
                error.localizedDescription.UTF8String);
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
    id<MTLComputePipelineState> pipeline =
        params->mode == 1 ? farm->color_pipeline : farm->pipeline;
    [encoder setComputePipelineState:pipeline];
    [encoder setBuffer:states offset:0 atIndex:0];
    [encoder setBytes:params length:sizeof(*params) atIndex:1];
    NSUInteger width = pipeline.threadExecutionWidth;
    NSUInteger maximum = pipeline.maxTotalThreadsPerThreadgroup;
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

static bool rng_streams_are_distinct(const void *states, uint32_t count,
                                     size_t state_size, size_t rng_offset) {
    const uint8_t *bytes = states;
    uint32_t checked = count < 128 ? count : 128;
    for (uint32_t i = 0; i < checked; ++i) {
        uint64_t current;
        memcpy(&current, bytes + (size_t)i * state_size + rng_offset, sizeof(current));
        if (current == 0) return false;
        for (uint32_t j = 0; j < i; ++j) {
            uint64_t previous;
            memcpy(&previous, bytes + (size_t)j * state_size + rng_offset,
                   sizeof(previous));
            if (current == previous) return false;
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

static bool audit_coloring_batch(const ColorChainState *states, const Options *options,
                                 bool enabled, FarmResult *result) {
    uint32_t batch = enabled ? (options->chains < 256 ? options->chains : 256) : 0;
    for (uint32_t chain = 0; chain < batch; ++chain) {
        FarmColoring coloring =
            coloring_from_rows(states[chain].rows, options->n, options->k,
                               options->thresholds);
        ++result->batch_checked;
        if (!coloring_partition_valid(&coloring) ||
            coloring_objective(&coloring) != states[chain].objective) {
            fprintf(stderr, "GPU multicolor invariant failed at chain %u\n", chain);
            result->invariant_ok = false;
            return false;
        }
    }
    return true;
}

static bool measure_color_finalist(const FarmColoring *coloring, int claimed,
                                   uint32_t round, bool verbose, FinalistTracker *tracker,
                                   FILE *journal, FarmResult *result) {
    if (!coloring_partition_valid(coloring)) {
        result->invariant_ok = false;
        return false;
    }
    uint64_t hash = coloring_hash(coloring);
    if (hash_seen(tracker->hashes, tracker->count, hash)) return false;
    if (tracker->count < tracker->capacity) tracker->hashes[tracker->count++] = hash;
    uint64_t exact64 = coloring_objective(coloring);
    if (exact64 > INT_MAX || exact64 != (uint64_t)claimed) {
        result->invariant_ok = false;
        return false;
    }
    int exact = (int)exact64;
    if (exact == 0) {
        result->found = true;
        result->coloring = *coloring;
    }
    if (exact < result->best_exact) {
        result->best_exact = exact;
        result->first_round_at_best = round + 1;
        result->exact_coloring = *coloring;
        if (verbose) {
            printf("round=%u best-exact-objective=%d (CPU verified)\n", round + 1, exact);
            fflush(stdout);
        }
        if (!append_color_journal(journal, round + 1, result, coloring)) {
            fprintf(stderr, "warning: could not append finalist journal; search continues\n");
        } else if (journal != NULL) {
            ++result->journal_entries;
        }
    }
    return true;
}

static bool verify_color_claims_and_track_best(ColorChainState *states, const Options *options,
                                               uint32_t round, uint32_t *last_claims,
                                               bool verbose, FinalistTracker *tracker,
                                               FILE *journal, FarmResult *result) {
    for (uint32_t chain = 0; chain < options->chains; ++chain) {
        ColorChainState *state = &states[chain];
        if (state->best <= INT_MAX && (int)state->best < result->best_sampled) {
            result->best_sampled = (int)state->best;
            FarmColoring best =
                coloring_from_rows(state->best_rows, options->n, options->k,
                                   options->thresholds);
            if (verbose) {
                printf("round=%u best-sampled-objective=%d chain=%u\n",
                       round + 1, result->best_sampled, chain);
                fflush(stdout);
            }
            (void)measure_color_finalist(&best, result->best_sampled, round, verbose,
                                         tracker, journal, result);
            if (!result->invariant_ok || result->found) return result->invariant_ok;
        }
        if (state->claim_serial == last_claims[chain]) continue;
        last_claims[chain] = state->claim_serial;
        ++result->claims_checked;
        FarmColoring claim =
            coloring_from_rows(state->claim_rows, options->n, options->k,
                               options->thresholds);
        if (coloring_exact_gate(&claim)) {
            result->found = true;
            result->coloring = claim;
            (void)measure_color_finalist(&claim, 0, round, verbose, tracker, journal, result);
            return result->invariant_ok;
        }
    }
    return true;
}

static bool track_color_round_finalists(const ColorChainState *states, const Options *options,
                                        uint32_t round, bool verbose,
                                        FinalistTracker *tracker, FILE *journal,
                                        FarmResult *result) {
    int measured = 0;
    for (int objective = result->best_sampled;
         objective < INT_MAX && measured < FINALISTS_PER_ROUND; ++objective) {
        bool saw_objective = false;
        for (uint32_t chain = 0;
             chain < options->chains && measured < FINALISTS_PER_ROUND; ++chain) {
            if (states[chain].best != (uint32_t)objective) continue;
            saw_objective = true;
            FarmColoring coloring =
                coloring_from_rows(states[chain].best_rows, options->n, options->k,
                                   options->thresholds);
            if (measure_color_finalist(&coloring, objective, round, verbose, tracker,
                                       journal, result)) ++measured;
            if (!result->invariant_ok || result->found) return result->invariant_ok;
        }
        if (!saw_objective) break;
    }
    return true;
}

static bool measure_finalist(const Graph *graph, int sampled, const Options *options,
                             uint32_t round, bool verbose, FinalistTracker *tracker,
                             FILE *journal, FarmResult *result) {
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
    if (exact < options->t) {
        result->found = true;
        result->graph = *graph;
    }
    if (exact < result->best_exact) {
        result->best_exact = exact;
        result->first_round_at_best = round + 1;
        result->exact_graph = *graph;
        if (verbose) {
            printf("round=%u best-exact-independence=%d (CPU verified)\n", round + 1, exact);
            fflush(stdout);
        }
        if (!append_journal(journal, round + 1, result, graph)) {
            fprintf(stderr, "warning: could not append finalist journal; search continues\n");
        } else if (journal != NULL) {
            ++result->journal_entries;
        }
    }
    return true;
}

static bool verify_claims_and_track_best(ChainState *states, const Options *options,
                                         uint32_t round, int minimum, int maximum,
                                         uint32_t *last_claims, bool verbose,
                                         FinalistTracker *tracker, FILE *journal,
                                         FarmResult *result) {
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
                                   tracker, journal, result);
            if (!result->invariant_ok || !result->io_ok || result->found) {
                return result->invariant_ok && result->io_ok;
            }
        }
        if (state->claim_serial == last_claims[chain]) continue;
        last_claims[chain] = state->claim_serial;
        ++result->claims_checked;
        Graph claim = graph_from_rows(state->claim_rows, options->n);
        if (exact_witness(&claim, options->t)) {
            result->found = true;
            result->graph = claim;
            (void)measure_finalist(&claim, state->claim, options, round, verbose,
                                   tracker, journal, result);
            return result->invariant_ok && result->io_ok;
        }
    }
    return true;
}

static bool track_round_finalists(const ChainState *states, const Options *options,
                                  uint32_t round, bool verbose, FinalistTracker *tracker,
                                  FILE *journal, FarmResult *result) {
    int measured = 0;
    for (int sampled = result->best_sampled;
         sampled <= options->n && measured < FINALISTS_PER_ROUND; ++sampled) {
        for (uint32_t chain = 0;
             chain < options->chains && measured < FINALISTS_PER_ROUND; ++chain) {
            if ((int)states[chain].best != sampled) continue;
            Graph graph = graph_from_rows(states[chain].best_rows, options->n);
            if (measure_finalist(&graph, sampled, options, round, verbose, tracker, journal,
                                 result)) {
                ++measured;
            }
            if (!result->invariant_ok || !result->io_ok || result->found) {
                return result->invariant_ok && result->io_ok;
            }
        }
    }
    return true;
}

static void restart_stagnant_chains(void *states, size_t state_size,
                                    size_t stagnation_offset, size_t initialized_offset,
                                    const Options *options, FarmResult *result) {
    uint8_t *bytes = states;
    uint64_t stall_limit = (uint64_t)options->iterations_per_round *
                           options->policy.stall_rounds;
    for (uint32_t chain = 0; chain < options->chains; ++chain) {
        uint32_t *stagnation =
            (uint32_t *)(bytes + (size_t)chain * state_size + stagnation_offset);
        uint32_t *initialized =
            (uint32_t *)(bytes + (size_t)chain * state_size + initialized_offset);
        if (*stagnation > stall_limit) {
            *initialized = 0;
            *stagnation = 0;
            ++result->restarts;
        }
    }
}

static bool prepare_farm_host(const MetalFarm *farm, const Options *options,
                              const CheckpointData *resume, FarmResult *result,
                              FarmHost *host) {
    size_t state_size = options->colors_mode ? sizeof(ColorChainState) : sizeof(ChainState);
    size_t state_bytes = (size_t)options->chains * state_size;
    host->buffer = [farm->device newBufferWithLength:state_bytes
                                             options:MTLResourceStorageModeShared];
    if (host->buffer == nil) {
        fprintf(stderr, "could not allocate %.1f MiB of shared Metal state\n",
                (double)state_bytes / (1024.0 * 1024.0));
        return false;
    }
    host->states = host->buffer.contents;
    host->color_states = host->buffer.contents;
    if (resume == NULL) memset(host->states, 0, state_bytes);
    else {
        memcpy(host->states, resume->states, state_bytes);
        restore_checkpoint_result(&resume->header, result);
    }
    host->last_claims = calloc(options->chains, sizeof(*host->last_claims));
    size_t capacity = (size_t)options->max_rounds * FINALISTS_PER_ROUND + options->n + 1;
    host->seen_hashes = calloc(capacity, sizeof(*host->seen_hashes));
    if (host->last_claims == NULL || host->seen_hashes == NULL) return false;
    if (resume != NULL) {
        for (uint32_t chain = 0; chain < options->chains; ++chain) {
            host->last_claims[chain] = options->colors_mode ?
                host->color_states[chain].claim_serial : host->states[chain].claim_serial;
        }
    }
    host->tracker = (FinalistTracker){host->seen_hashes, 0, capacity};
    host->journal = options->journal_path == NULL ? NULL : fopen(options->journal_path, "a");
    if (options->journal_path != NULL && host->journal == NULL) {
        fprintf(stderr, "warning: cannot append journal %s; search continues\n",
                options->journal_path);
    }
    return true;
}

static void cleanup_farm_host(FarmHost *host) {
    if (host->journal != NULL && fclose(host->journal) != 0) {
        fprintf(stderr, "warning: could not close finalist journal cleanly\n");
    }
    free(host->last_claims);
    free(host->seen_hashes);
}

static bool maybe_checkpoint_round(const Options *options, const FarmResult *result,
                                   const void *states, bool final_tail,
                                   uint32_t *checkpointed_round) {
    bool checkpoint_due = options->checkpoint_path != NULL && result->io_ok &&
                          result->invariant_ok &&
                          (final_tail ? *checkpointed_round != result->rounds :
                           (result->rounds % options->checkpoint_every == 0 ||
                            (interrupt_count != 0 && !result->found)));
    if (!checkpoint_due) return true;
    if (!write_checkpoint(options->checkpoint_path, options, result, states)) return false;
    *checkpointed_round = result->rounds;
    return true;
}

static FarmResult run_farm(const MetalFarm *farm, const Options *options,
                           const CheckpointData *resume, bool verify_batch, bool verbose) {
    FarmResult result = {.invariant_ok = true,
                         .rng_distinct = true,
                         .best_sampled = options->colors_mode ? INT_MAX : options->n + 1,
                         .best_exact = options->colors_mode ? INT_MAX : options->n + 1,
                         .io_ok = true};
    FarmHost host = {0};
    if (!prepare_farm_host(farm, options, resume, &result, &host)) {
        fprintf(stderr, "host allocation failed\n");
        cleanup_farm_host(&host);
        result.invariant_ok = false;
        return result;
    }

    int minimum;
    int maximum;
    degree_window(options->t, options->n, &minimum, &maximum);
    struct timespec start;
    struct timespec end;
    clock_gettime(CLOCK_MONOTONIC, &start);
    uint32_t checkpointed_round = UINT32_MAX;

    for (uint32_t round = result.rounds;
         round < options->max_rounds && !result.found && result.io_ok; ++round) {
        KernelParams params = {.n = (uint32_t)options->n,
                               .t = (uint32_t)options->t,
                               .chain_count = options->chains,
                               .iterations = options->iterations_per_round,
                               .minimum_degree = (uint32_t)minimum,
                               .maximum_degree = (uint32_t)maximum,
                               .round = round,
                               .padding = 0,
                               .seed = options->rng_seed,
                               .policy = options->policy,
                               .mode = options->colors_mode ? 1u : 0u,
                               .color_count = (uint32_t)options->k};
        for (int color = 0; color < MAX_COLORS; ++color) {
            params.thresholds[color] = (uint32_t)options->thresholds[color];
        }
        if (!dispatch_round(farm, host.buffer, &params)) {
            result.invariant_ok = false;
            break;
        }
        result.rounds = round + 1;
        result.chain_iterations +=
            (uint64_t)options->chains * options->iterations_per_round;
        if (selftest_interrupt_at_round == result.rounds) interrupt_count = 1;

        if (round == 0) {
            result.rng_distinct = options->colors_mode ?
                rng_streams_are_distinct(host.color_states, options->chains,
                                         sizeof(ColorChainState),
                                         offsetof(ColorChainState, rng)) :
                rng_streams_are_distinct(host.states, options->chains, sizeof(ChainState),
                                         offsetof(ChainState, rng));
        }

        bool audited = options->colors_mode ?
            audit_coloring_batch(host.color_states, options, verify_batch, &result) :
            audit_triangle_free_batch(host.states, options, verify_batch, &result);
        if (!audited) {
            break;
        }
        bool verified = options->colors_mode ?
            verify_color_claims_and_track_best(host.color_states, options, round,
                                               host.last_claims,
                                               verbose, &host.tracker, host.journal, &result) :
            verify_claims_and_track_best(host.states, options, round, minimum, maximum,
                                         host.last_claims, verbose, &host.tracker, host.journal,
                                         &result);
        if (!verified ||
            result.found) {
            break;
        }
        bool tracked = options->colors_mode ?
            track_color_round_finalists(host.color_states, options, round, verbose,
                                        &host.tracker,
                                        host.journal, &result) :
            track_round_finalists(host.states, options, round, verbose, &host.tracker,
                                  host.journal, &result);
        if (!tracked ||
            result.found) {
            break;
        }
        if (options->colors_mode) {
            restart_stagnant_chains(host.color_states, sizeof(ColorChainState),
                                    offsetof(ColorChainState, stagnation),
                                    offsetof(ColorChainState, initialized), options, &result);
        } else {
            restart_stagnant_chains(host.states, sizeof(ChainState),
                                    offsetof(ChainState, stagnation),
                                    offsetof(ChainState, initialized), options, &result);
        }
        if (!maybe_checkpoint_round(options, &result, host.states, false,
                                    &checkpointed_round)) {
            result.io_ok = false;
            break;
        }
        if (interrupt_count != 0 && !result.found) {
            result.interrupted = true;
            break;
        }
    }
    if (!maybe_checkpoint_round(options, &result, host.states, true, &checkpointed_round)) {
        result.io_ok = false;
    }
    if (interrupt_count != 0 && !result.found) result.interrupted = true;
    clock_gettime(CLOCK_MONOTONIC, &end);
    result.elapsed = elapsed_seconds(start, end);
    cleanup_farm_host(&host);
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
                       .rng_seed = seed,
                       .policy = DEFAULT_POLICY};
    FarmResult result = run_farm(farm, &options, NULL, false, false);
    if (!result.invariant_ok || result.restarts == 0) {
        fprintf(stderr, "selftest: stagnant-chain restart path FAILED\n");
        return false;
    }
    printf("selftest: stagnant-chain restart path fired (%" PRIu64 " restarts)\n",
           result.restarts);
    return true;
}

static bool make_temporary_path(char path[64]) {
    (void)snprintf(path, 64, "/tmp/ramsey-farm-selftest-XXXXXX");
    int fd = mkstemp(path);
    if (fd < 0) return false;
    bool ok = close(fd) == 0 && unlink(path) == 0;
    return ok;
}

static bool patch_checkpoint(const char *path, off_t offset, const void *value, size_t size) {
    int fd = open(path, O_WRONLY);
    bool ok = fd >= 0 && pwrite(fd, value, size, offset) == (ssize_t)size && fsync(fd) == 0;
    if (fd >= 0) (void)close(fd);
    return ok;
}

static bool farm_summaries_equal(const FarmResult *left, const FarmResult *right) {
    return left->best_sampled == right->best_sampled &&
           left->best_exact == right->best_exact && left->rounds == right->rounds &&
           left->first_round_at_best == right->first_round_at_best &&
           left->chain_iterations == right->chain_iterations &&
           left->claims_checked == right->claims_checked && left->restarts == right->restarts &&
           left->batch_checked == right->batch_checked &&
           memcmp(left->exact_graph.rows, right->exact_graph.rows,
                  sizeof(left->exact_graph.rows)) == 0;
}

static bool checkpoint_rejection_selftest(const CheckpointData *valid,
                                          const Options *expected) {
    char paths[4][64];
    for (int i = 0; i < 4; ++i) {
        if (!make_temporary_path(paths[i]) ||
            !write_checkpoint_image(paths[i], &valid->header, valid->states)) return false;
    }
    uint8_t wrong_magic = (uint8_t)'X';
    uint32_t wrong_size = CHAIN_STATE_SIZE + 1;
    uint32_t wrong_n = valid->header.n + 1;
    uint32_t old_version = CHECKPOINT_VERSION - 1;
    bool patched = patch_checkpoint(paths[0], offsetof(CheckpointHeader, magic),
                                    &wrong_magic, sizeof(wrong_magic)) &&
                   patch_checkpoint(paths[1], offsetof(CheckpointHeader, chain_state_size),
                                    &wrong_size, sizeof(wrong_size)) &&
                   patch_checkpoint(paths[2], offsetof(CheckpointHeader, n),
                                    &wrong_n, sizeof(wrong_n)) &&
                   patch_checkpoint(paths[3], offsetof(CheckpointHeader, version),
                                    &old_version, sizeof(old_version));
    bool rejected = patched;
    for (int i = 0; i < 4; ++i) {
        Options options = *expected;
        CheckpointData bad = {0};
        if (load_checkpoint(paths[i], &options, &bad, false)) rejected = false;
        free(bad.states);
        (void)unlink(paths[i]);
    }
    return rejected;
}

static bool write_selftest_text(const char *path, const char *contents) {
    int fd = open(path, O_WRONLY | O_CREAT | O_TRUNC, 0600);
    size_t length = strlen(contents);
    bool ok = fd >= 0 && write_full(fd, contents, length);
    if (fd >= 0 && close(fd) != 0) ok = false;
    return ok;
}

static bool policy_schema_selftest(void) {
    FILE *file = tmpfile();
    if (file == NULL || !print_policy_schema(file) || fflush(file) != 0 ||
        fseek(file, 0, SEEK_SET) != 0) {
        if (file != NULL) (void)fclose(file);
        return false;
    }
    const Policy defaults = DEFAULT_POLICY;
    bool ok = true;
    for (size_t i = 0; i < POLICY_FIELD_COUNT; ++i) {
        char name[128];
        int64_t default_value;
        int64_t minimum;
        int64_t maximum;
        const PolicyField *field = &POLICY_FIELD_TABLE[i];
        if (fscanf(file, "%127s %" SCNd64 " %" SCNd64 " %" SCNd64, name, &default_value,
                   &minimum, &maximum) != 4 || strcmp(name, field->name) != 0 ||
            default_value != policy_field_value(&defaults, field) || minimum != field->minimum ||
            maximum != field->maximum) {
            ok = false;
            break;
        }
    }
    char extra;
    if (ok && fscanf(file, " %c", &extra) != EOF) ok = false;
    if (fclose(file) != 0) ok = false;
    if (!ok) return false;
    printf("selftest: policy schema parses and covers every policy field\n");
    return true;
}

static bool policy_parsing_selftest(void) {
    char valid_path[64];
    char unknown_path[64];
    char range_path[64];
    if (!make_temporary_path(valid_path) || !make_temporary_path(unknown_path) ||
        !make_temporary_path(range_path)) return false;
    const char *valid_text = "add-bias -700\nremove-bias 96\nrandom-skip 5\n"
                             "greedy-samples 12\ntabu-tenure 9\n"
                             "growth-multiplier 20\nstall-rounds 4\n";
    bool wrote = write_selftest_text(valid_path, valid_text) &&
                 write_selftest_text(unknown_path, "unknown-knob 1\n");
    Policy policy = DEFAULT_POLICY;
    uint32_t mask = 0;
    bool valid = wrote && load_policy_file(valid_path, &policy, &mask, false) &&
                 mask == POLICY_ALL && policy.add_bias == -700 && policy.remove_bias == 96 &&
                 policy.random_skip == 5 && policy.greedy_samples == 12 &&
                 policy.tabu_tenure == 9 && policy.growth_multiplier == 20 &&
                 policy.stall_rounds == 4;
    Policy rejected_policy = DEFAULT_POLICY;
    uint32_t rejected_mask = 0;
    bool unknown_rejected = wrote &&
        !load_policy_file(unknown_path, &rejected_policy, &rejected_mask, false);
    const char *invalid_entries[] = {"tabu-tenure 17\n", "tabu-tenure 0\n",
                                     "random-skip 0\n", "greedy-samples 0\n",
                                     "growth-multiplier 0\n", "stall-rounds 0\n"};
    bool ranges_rejected = wrote;
    for (size_t i = 0; i < sizeof(invalid_entries) / sizeof(invalid_entries[0]); ++i) {
        rejected_policy = DEFAULT_POLICY;
        rejected_mask = 0;
        if (!write_selftest_text(range_path, invalid_entries[i]) ||
            load_policy_file(range_path, &rejected_policy, &rejected_mask, false)) {
            ranges_rejected = false;
        }
    }
    (void)unlink(valid_path);
    (void)unlink(unknown_path);
    (void)unlink(range_path);
    if (!valid || !unknown_rejected || !ranges_rejected) return false;
    printf("selftest: parsed a valid policy file and rejected unknown, out-of-range, and "
           "zero-divisor entries\n");
    return true;
}

static bool default_policy_identity_selftest(const MetalFarm *farm, uint64_t seed) {
    char default_path[64];
    char legacy_path[64];
    if (!make_temporary_path(default_path) || !make_temporary_path(legacy_path)) return false;
    Options defaults = {.t = 2, .n = 10, .chains = 32, .iterations_per_round = 16,
                        .max_rounds = 2, .rng_seed = seed, .checkpoint_every = 2,
                        .policy = DEFAULT_POLICY, .checkpoint_path = default_path};
    Options legacy = defaults;
    legacy.policy = (Policy){.add_bias = -640, .remove_bias = 128, .random_skip = 8,
                             .greedy_samples = 8, .tabu_tenure = 16,
                             .growth_multiplier = 12, .stall_rounds = 3};
    legacy.checkpoint_path = legacy_path;
    FarmResult default_result = run_farm(farm, &defaults, NULL, false, false);
    FarmResult legacy_result = run_farm(farm, &legacy, NULL, false, false);
    CheckpointData default_data = {0};
    CheckpointData legacy_data = {0};
    Options default_load = defaults;
    Options legacy_load = legacy;
    bool loaded = load_checkpoint(default_path, &default_load, &default_data, false) &&
                  load_checkpoint(legacy_path, &legacy_load, &legacy_data, false);
    size_t bytes = (size_t)defaults.chains * sizeof(ChainState);
    bool identical = loaded && default_result.invariant_ok && legacy_result.invariant_ok &&
                     farm_summaries_equal(&default_result, &legacy_result) &&
                     memcmp(&default_data.header, &legacy_data.header,
                            sizeof(default_data.header)) == 0 &&
                     memcmp(default_data.states, legacy_data.states, bytes) == 0;
    free(default_data.states);
    free(legacy_data.states);
    (void)unlink(default_path);
    (void)unlink(legacy_path);
    if (!identical) return false;
    printf("selftest: default policy matches the documented v1 constants byte-identically\n");
    return true;
}

static bool trial_options_valid(const Options *options, bool selftest, bool benchmark,
                                bool report) {
    if (!options->trial) return true;
    if (!options->t_n_explicit || !options->chains_explicit ||
        !options->iterations_explicit || !options->max_rounds_explicit ||
        !options->seed_explicit) {
        if (report) {
            fprintf(stderr, "--trial requires explicit t, n, --chains, --iters-per-round, "
                            "--max-rounds, and --rng-seed\n");
        }
        return false;
    }
    if (selftest || benchmark || options->resume_path != NULL ||
        options->checkpoint_path != NULL || options->journal_path != NULL) {
        if (report) {
            fprintf(stderr, "--trial cannot be combined with selftest, bench, checkpoint, "
                            "resume, or journal modes\n");
        }
        return false;
    }
    return true;
}

static bool trial_determinism_selftest(const MetalFarm *farm, uint64_t seed) {
    Options options = {.t = 2, .n = 10, .chains = 32, .iterations_per_round = 16,
                       .max_rounds = 2, .rng_seed = seed, .policy = DEFAULT_POLICY,
                       .t_n_explicit = true, .chains_explicit = true,
                       .iterations_explicit = true, .max_rounds_explicit = true,
                       .seed_explicit = true, .trial = true};
    Options missing_seed = options;
    missing_seed.seed_explicit = false;
    Options with_journal = options;
    with_journal.journal_path = "finalists.log";
    bool validation_ok = trial_options_valid(&options, false, false, false) &&
                         !trial_options_valid(&missing_seed, false, false, false) &&
                         !trial_options_valid(&with_journal, false, false, false) &&
                         !trial_options_valid(&options, true, false, false) &&
                         !trial_options_valid(&options, false, true, false);
    FarmResult first = run_farm(farm, &options, NULL, false, false);
    FarmResult second = run_farm(farm, &options, NULL, false, false);
    char first_line[256];
    char second_line[256];
    char trial_identity[64];
    int identity_length = snprintf(trial_identity, sizeof(trial_identity),
                                   " chains=%u seed=%" PRIu64 " ", options.chains,
                                   options.rng_seed);
    bool identical = validation_ok && first.invariant_ok && second.invariant_ok &&
                     farm_summaries_equal(&first, &second) &&
                     format_trial_line(first_line, sizeof(first_line), &options, &first, 0.0) &&
                     format_trial_line(second_line, sizeof(second_line), &options, &second, 0.0) &&
                     identity_length >= 0 && (size_t)identity_length < sizeof(trial_identity) &&
                     strstr(first_line, trial_identity) != NULL &&
                     strcmp(first_line, second_line) == 0;
    if (!identical) return false;
    printf("selftest: trial validation rejected missing seed, journal, selftest, and bench "
           "combinations\n");
    printf("selftest: same seed and policy produced identical canonical TRIAL lines\n");
    return true;
}

static bool deterministic_resume_selftest(const MetalFarm *farm, uint64_t seed) {
    char straight_path[64];
    char split_path[64];
    if (!make_temporary_path(straight_path) || !make_temporary_path(split_path)) return false;
    /* (3,2,10) is unreachable, so all six deterministic test rounds must execute. */
    Options base = {.t = 2, .n = 10, .chains = 32, .iterations_per_round = 16,
                    .max_rounds = 6, .rng_seed = seed, .checkpoint_every = 3,
                    .policy = DEFAULT_POLICY,
                    .t_n_explicit = true, .chains_explicit = true,
                    .iterations_explicit = true, .max_rounds_explicit = true,
                    .seed_explicit = true};
    Options straight_options = base;
    straight_options.checkpoint_path = straight_path;
    FarmResult straight = run_farm(farm, &straight_options, NULL, false, false);
    Options first_options = base;
    first_options.max_rounds = 3;
    first_options.checkpoint_path = split_path;
    FarmResult first = run_farm(farm, &first_options, NULL, false, false);
    (void)first;
    Options resumed_options = base;
    resumed_options.checkpoint_every = 8;
    resumed_options.checkpoint_path = split_path;
    CheckpointData midpoint = {0};
    bool ok = load_checkpoint(split_path, &resumed_options, &midpoint, false);
    ok = ok && resumed_options.checkpoint_every == base.checkpoint_every;
    FarmResult resumed = ok ? run_farm(farm, &resumed_options, &midpoint, false, false)
                            : (FarmResult){0};
    free(midpoint.states);
    CheckpointData straight_data = {0};
    CheckpointData resumed_data = {0};
    Options straight_load = base;
    Options resumed_load = base;
    ok = ok && load_checkpoint(straight_path, &straight_load, &straight_data, false) &&
         load_checkpoint(split_path, &resumed_load, &resumed_data, false);
    size_t bytes = (size_t)base.chains * sizeof(ChainState);
    bool identical = ok && straight.io_ok && resumed.io_ok &&
                     memcmp(straight_data.states, resumed_data.states, bytes) == 0 &&
                     farm_summaries_equal(&straight, &resumed);
    bool rejected = ok && checkpoint_rejection_selftest(&straight_data, &base);
    Options conflict = base;
    conflict.policy.add_bias += 1;
    conflict.policy_explicit_mask = POLICY_MASK(POLICY_INDEX_ADD_BIAS);
    CheckpointData conflict_data = {0};
    bool policy_conflict_rejected = ok &&
        !load_checkpoint(straight_path, &conflict, &conflict_data, false);
    free(conflict_data.states);
    free(straight_data.states);
    free(resumed_data.states);
    (void)unlink(straight_path);
    (void)unlink(split_path);
    if (!identical || !rejected || !policy_conflict_rejected) return false;
    printf("selftest: straight and checkpoint/resume chain buffers are byte-identical\n");
    printf("selftest: checkpoint/resume cumulative summaries agree\n");
    printf("selftest: refused checkpoints with wrong magic, struct size, and n\n");
    printf("selftest: refused an old-version checkpoint after the policy format bump\n");
    printf("selftest: checkpoint restored its policy and rejected an explicit conflict\n");
    return true;
}

static bool interrupt_precedence_selftest(const MetalFarm *farm, uint64_t seed) {
    char paused_path[64];
    char found_path[64];
    char journal_path[64];
    if (!make_temporary_path(paused_path) || !make_temporary_path(found_path) ||
        !make_temporary_path(journal_path)) return false;
    Options paused = {.t = 2, .n = 10, .chains = 32, .iterations_per_round = 16,
                      .max_rounds = 4, .rng_seed = seed, .checkpoint_every = 8,
                      .policy = DEFAULT_POLICY, .checkpoint_path = paused_path};
    interrupt_count = 0;
    selftest_interrupt_at_round = 1;
    FarmResult paused_result = run_farm(farm, &paused, NULL, false, false);
    selftest_interrupt_at_round = 0;
    interrupt_count = 0;
    Options paused_load = paused;
    CheckpointData paused_data = {0};
    bool paused_ok = paused_result.interrupted && !paused_result.found &&
                     load_checkpoint(paused_path, &paused_load, &paused_data, false);
    free(paused_data.states);

    Options winning = {.t = 5, .n = 13, .chains = 8192, .iterations_per_round = 512,
                       .max_rounds = 1, .rng_seed = seed + 1, .checkpoint_every = 8,
                       .policy = DEFAULT_POLICY,
                       .checkpoint_path = found_path, .journal_path = journal_path};
    selftest_interrupt_at_round = 1;
    selftest_fail_journal_append = true;
    FarmResult found_result = run_farm(farm, &winning, NULL, false, false);
    selftest_interrupt_at_round = 0;
    selftest_fail_journal_append = false;
    interrupt_count = 0;
    Options found_load = winning;
    CheckpointData found_data = {0};
    bool found_ok = found_result.found && !found_result.interrupted && found_result.io_ok &&
                    exact_witness(&found_result.graph, winning.t) &&
                    load_checkpoint(found_path, &found_load, &found_data, false);
    free(found_data.states);
    (void)unlink(paused_path);
    (void)unlink(found_path);
    (void)unlink(journal_path);
    if (!paused_ok || !found_ok) return false;
    printf("selftest: pending interrupt completed its round and wrote a checkpoint\n");
    printf("selftest: verified witness won over same-round interrupt and journal failure\n");
    return true;
}

static bool journal_file_is_strict(const char *path, uint64_t expected_entries) {
    FILE *file = fopen(path, "r");
    if (file == NULL) return false;
    char line[4096];
    uint64_t entries = 0;
    int previous = INT_MAX;
    bool strict = true;
    while (fgets(line, sizeof(line), file) != NULL) {
        const char *field = strstr(line, " exact=");
        int exact = 0;
        if (field == NULL || sscanf(field, " exact=%d", &exact) != 1 || exact >= previous ||
            strchr(line, '\n') == NULL) {
            strict = false;
            break;
        }
        previous = exact;
        ++entries;
    }
    if (ferror(file) != 0 || fclose(file) != 0) strict = false;
    return strict && entries > 0 && entries == expected_entries;
}

static bool journal_selftest(const MetalFarm *farm, uint64_t seed) {
    char path[64];
    if (!make_temporary_path(path)) return false;
    Options options = {.t = 10, .n = 40, .chains = 1024, .iterations_per_round = 256,
                       .max_rounds = 6, .rng_seed = seed, .policy = DEFAULT_POLICY,
                       .journal_path = path};
    FarmResult result = run_farm(farm, &options, NULL, false, false);
    bool ok = result.invariant_ok && result.io_ok &&
              journal_file_is_strict(path, result.journal_entries);
    (void)unlink(path);
    if (!ok) return false;
    printf("selftest: finalist journal has %" PRIu64
           " entries with strictly decreasing exact values\n", result.journal_entries);
    return true;
}

static bool multicolor_gate_selftest(void) {
    const int thresholds[MAX_COLORS] = {3, 3};
    uint64_t rows[MAX_COLORS][MAX_VERTICES] = {{0}};
    rows[0][0] = UINT64_C(1) << 1;
    rows[0][1] = UINT64_C(1);
    FarmColoring valid = coloring_from_rows(rows, 2, 2, thresholds);
    if (!coloring_exact_gate(&valid)) return false;
    FarmColoring duplicate = valid;
    duplicate.planes[1].rows[0] = UINT64_C(1) << 1;
    duplicate.planes[1].rows[1] = UINT64_C(1);
    FarmColoring uncovered = valid;
    uncovered.planes[0].rows[0] = 0;
    uncovered.planes[0].rows[1] = 0;
    FarmColoring high_bit = valid;
    high_bit.planes[0].rows[0] |= UINT64_C(1) << 2;
    FarmColoring high_row = valid;
    high_row.planes[0].rows[2] = 1;
    FarmColoring asymmetric = valid;
    asymmetric.planes[0].rows[1] = 0;
    FarmColoring self_loop = valid;
    self_loop.planes[0].rows[0] |= UINT64_C(1);
    FarmColoring unused_color = valid;
    unused_color.planes[2].rows[0] = UINT64_C(1) << 1;
    unused_color.planes[2].rows[1] = UINT64_C(1);
    if (coloring_exact_gate(&duplicate) || coloring_exact_gate(&uncovered) ||
        coloring_exact_gate(&high_bit) || coloring_exact_gate(&high_row) ||
        coloring_exact_gate(&asymmetric) || coloring_exact_gate(&self_loop) ||
        coloring_exact_gate(&unused_color)) return false;
    printf("selftest: multicolor CPU gate rejected duplicate, uncovered, out-of-range, "
           "asymmetric, self-loop, and unused-plane corruption\n");
    return true;
}

static bool multicolor_delta_selftest(void) {
    Rng rng = make_rng(UINT64_C(0xa4093822299f31d0));
    for (int trial = 0; trial < 4000; ++trial) {
        Graph plane = {.n = 3 + (int)rng_bounded(&rng, 16), .rows = {0}};
        for (int u = 0; u < plane.n; ++u) {
            for (int v = u + 1; v < plane.n; ++v) {
                if (rng_bounded(&rng, 2) == 0) continue;
                plane.rows[u] |= UINT64_C(1) << v;
                plane.rows[v] |= UINT64_C(1) << u;
            }
        }
        int u = (int)rng_bounded(&rng, (uint64_t)plane.n);
        int v = (int)rng_bounded(&rng, (uint64_t)(plane.n - 1));
        if (v >= u) ++v;
        int threshold = 3 + (int)rng_bounded(&rng, 3);
        uint64_t common = plane.rows[u] & plane.rows[v];
        uint64_t expected =
            count_cliques_mask(&plane, common, threshold - 2, false);
        if (bounded_edge_cliques(&plane, threshold, u, v) != expected) {
            fprintf(stderr, "selftest: bounded multicolor delta mismatch at trial %d\n",
                    trial);
            return false;
        }
    }
    printf("selftest: 4000 bounded t=3..5 edge-delta counts matched ramsey_common.h\n");
    return true;
}

static bool multicolor_search_selftest(const MetalFarm *farm, const int *thresholds, int k,
                                       int n, uint64_t seed, const char *label) {
    Options options = {.n = n, .k = k, .chains = 256, .iterations_per_round = 256,
                       .max_rounds = 12, .rng_seed = seed, .policy = DEFAULT_POLICY,
                       .colors_mode = true};
    memcpy(options.thresholds, thresholds, (size_t)k * sizeof(*thresholds));
    FarmResult result = run_farm(farm, &options, NULL, true, false);
    if (!result.invariant_ok || result.batch_checked == 0 || !result.found ||
        !coloring_exact_gate(&result.coloring)) {
        fprintf(stderr, "selftest: GPU/CPU %s witness search FAILED\n", label);
        return false;
    }
    printf("selftest: GPU claim and CPU exact checker agree on %s witness\n", label);
    return true;
}

static bool multicolor_resume_selftest(const MetalFarm *farm, uint64_t seed) {
    char straight_path[64];
    char split_path[64];
    if (!make_temporary_path(straight_path) || !make_temporary_path(split_path)) return false;
    Options base = {.n = 6, .k = 2, .thresholds = {3, 3}, .chains = 32,
                    .iterations_per_round = 16, .max_rounds = 6, .rng_seed = seed,
                    .checkpoint_every = 3, .policy = DEFAULT_POLICY, .t_n_explicit = true,
                    .colors_mode = true, .chains_explicit = true,
                    .iterations_explicit = true, .max_rounds_explicit = true,
                    .seed_explicit = true};
    Options straight_options = base;
    straight_options.checkpoint_path = straight_path;
    FarmResult straight = run_farm(farm, &straight_options, NULL, true, false);
    Options first_options = base;
    first_options.max_rounds = 3;
    first_options.checkpoint_path = split_path;
    FarmResult first = run_farm(farm, &first_options, NULL, true, false);
    (void)first;
    Options resumed_options = base;
    resumed_options.checkpoint_path = split_path;
    CheckpointData midpoint = {0};
    bool ok = load_checkpoint(split_path, &resumed_options, &midpoint, false);
    FarmResult resumed = ok ? run_farm(farm, &resumed_options, &midpoint, true, false) :
                              (FarmResult){0};
    free(midpoint.states);
    CheckpointData straight_data = {0};
    CheckpointData resumed_data = {0};
    Options straight_load = base;
    Options resumed_load = base;
    ok = ok && load_checkpoint(straight_path, &straight_load, &straight_data, false) &&
         load_checkpoint(split_path, &resumed_load, &resumed_data, false);
    size_t bytes = (size_t)base.chains * sizeof(ColorChainState);
    bool identical = ok && straight.invariant_ok && resumed.invariant_ok &&
                     farm_summaries_equal(&straight, &resumed) &&
                     memcmp(&straight_data.header, &resumed_data.header,
                            sizeof(straight_data.header)) == 0 &&
                     memcmp(straight_data.states, resumed_data.states, bytes) == 0;
    Options classic_conflict = {.t = 3, .n = 6, .chains = 32,
                                .iterations_per_round = 16, .max_rounds = 6,
                                .rng_seed = seed, .checkpoint_every = 3,
                                .policy = DEFAULT_POLICY, .t_n_explicit = true};
    CheckpointData conflict_data = {0};
    bool mode_rejected = ok &&
        !load_checkpoint(straight_path, &classic_conflict, &conflict_data, false);
    free(conflict_data.states);
    free(straight_data.states);
    free(resumed_data.states);
    (void)unlink(straight_path);
    (void)unlink(split_path);
    if (!identical || !mode_rejected) return false;
    printf("selftest: multicolor straight and checkpoint/resume images are byte-identical\n");
    printf("selftest: multicolor checkpoint refused a mode mismatch\n");
    return true;
}

static bool run_selftest(const MetalFarm *farm, uint64_t seed) {
    if (!trust_boundary_selftest()) {
        return false;
    }
    if (!policy_schema_selftest()) {
        fprintf(stderr, "selftest: policy schema check FAILED\n");
        return false;
    }
    if (!policy_parsing_selftest()) {
        fprintf(stderr, "selftest: policy parsing checks FAILED\n");
        return false;
    }
    if (!default_policy_identity_selftest(farm, seed + 7)) {
        fprintf(stderr, "selftest: default policy identity check FAILED\n");
        return false;
    }
    if (!trial_determinism_selftest(farm, seed + 8)) {
        fprintf(stderr, "selftest: trial determinism check FAILED\n");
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
                           .rng_seed = seed + i,
                           .policy = DEFAULT_POLICY};
        FarmResult result = run_farm(farm, &options, NULL, true, false);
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
    const int t33[] = {3, 3};
    const int t333[] = {3, 3, 3};
    const int t44[] = {4, 4};
    const int t345[] = {3, 4, 5};
    const int t3333[] = {3, 3, 3, 3};
    if (!multicolor_search_selftest(farm, t33, 2, 5, seed + 20, "[3,3] n=5") ||
        !multicolor_search_selftest(farm, t333, 3, 11, seed + 21, "[3,3,3] n=11") ||
        !multicolor_search_selftest(farm, t44, 2, 12, seed + 23, "[4,4] n=12") ||
        !multicolor_search_selftest(farm, t345, 3, 14, seed + 24, "[3,4,5] n=14") ||
        !multicolor_search_selftest(farm, t3333, 4, 11, seed + 25,
                                    "[3,3,3,3] n=11") ||
        !multicolor_gate_selftest() || !multicolor_delta_selftest()) return false;
    if (!restart_path_selftest(farm, seed + 2)) {
        return false;
    }
    if (!deterministic_resume_selftest(farm, seed + 3)) {
        fprintf(stderr, "selftest: deterministic checkpoint/resume checks FAILED\n");
        return false;
    }
    if (!multicolor_resume_selftest(farm, seed + 22)) {
        fprintf(stderr, "selftest: multicolor checkpoint/resume checks FAILED\n");
        return false;
    }
    if (!interrupt_precedence_selftest(farm, seed + 4)) {
        fprintf(stderr, "selftest: interrupt precedence checks FAILED\n");
        return false;
    }
    if (!journal_selftest(farm, seed + 6)) {
        fprintf(stderr, "selftest: finalist journal checks FAILED\n");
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

static bool multicolor_cpu_rate(double *rate) {
    NSString *tool = NSProcessInfo.processInfo.environment[@"RAMSEY_MULTICOLOR_CPU"];
    if (tool == nil) tool = @"./multicolor-search";
    if (![[NSFileManager defaultManager] isExecutableFileAtPath:tool]) {
        fprintf(stderr, "CPU multicolor benchmark tool %s is missing; build "
                        "multicolor-search or set RAMSEY_MULTICOLOR_CPU\n", tool.UTF8String);
        return false;
    }
    NSTask *task = [[NSTask alloc] init];
    task.executableURL = [NSURL fileURLWithPath:tool];
    task.arguments = @[@"3,3,5", @"45", @"--restarts", @"1", @"--max-iters", @"20000",
                       @"--rng-seed", @"1", @"--tabu-tenure", @"13",
                       @"--temperature", @"0.7"];
    NSPipe *pipe = [NSPipe pipe];
    task.standardOutput = pipe;
    task.standardError = pipe;
    NSError *error = nil;
    if (![task launchAndReturnError:&error]) {
        fprintf(stderr, "could not launch CPU multicolor benchmark: %s\n",
                error.localizedDescription.UTF8String);
        return false;
    }
    NSData *data = [pipe.fileHandleForReading readDataToEndOfFile];
    [task waitUntilExit];
    NSString *output = [[NSString alloc] initWithData:data encoding:NSUTF8StringEncoding];
    if (output == nil) return false;
    uint64_t iterations = 0;
    double elapsed = 0.0;
    const char *text = output.UTF8String;
    const char *iterations_text = strstr(text, "iterations: ");
    const char *elapsed_text = strstr(text, "elapsed seconds: ");
    if (iterations_text == NULL || elapsed_text == NULL ||
        sscanf(iterations_text, "iterations: %" SCNu64, &iterations) != 1 ||
        sscanf(elapsed_text, "elapsed seconds: %lf", &elapsed) != 1 ||
        iterations == 0 || elapsed <= 0.0) {
        fprintf(stderr, "could not parse CPU multicolor benchmark output:\n%s\n", text);
        return false;
    }
    *rate = (double)iterations / elapsed;
    return true;
}

static bool run_benchmark(const MetalFarm *farm, const Options *base) {
    Options options = *base;
    options.t = 10;
    options.n = 40;
    FarmResult gpu = run_farm(farm, &options, NULL, false, false);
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
    Options colors = *base;
    colors.colors_mode = true;
    colors.t = 0;
    colors.n = 45;
    colors.k = 3;
    colors.thresholds[0] = 3;
    colors.thresholds[1] = 3;
    colors.thresholds[2] = 5;
    colors.chains = colors.chains < 1024 ? colors.chains : 1024;
    colors.iterations_per_round =
        colors.iterations_per_round < 256 ? colors.iterations_per_round : 256;
    colors.max_rounds = colors.max_rounds < 2 ? colors.max_rounds : 2;
    FarmResult color_gpu = run_farm(farm, &colors, NULL, false, false);
    if (!color_gpu.invariant_ok || color_gpu.elapsed <= 0.0) return false;
    double color_gpu_rate = (double)color_gpu.chain_iterations / color_gpu.elapsed;
    double color_cpu_rate = 0.0;
    if (!multicolor_cpu_rate(&color_cpu_rate)) return false;
    printf("bench target=[3,3,5] n=45 chains=%u iterations-per-round=%u rounds=%u\n",
           colors.chains, colors.iterations_per_round, color_gpu.rounds);
    printf("MULTICOLOR_CPU_PROTOCOL=restarts=1 max-iters=20000 seed=1 tabu=13 "
           "temperature=0.7\n");
    printf("MULTICOLOR_GPU_CHAIN_ITERATIONS_PER_SECOND=%.3f\n", color_gpu_rate);
    printf("MULTICOLOR_CPU_SINGLE_THREAD_ITERATIONS_PER_SECOND=%.3f\n", color_cpu_rate);
    printf("MULTICOLOR_GPU_CPU_RATIO=%.3fx\n", color_gpu_rate / color_cpu_rate);
    return true;
}

static bool format_trial_line(char *line, size_t capacity, const Options *options,
                              const FarmResult *result, double elapsed) {
    if (options->colors_mode) {
        char target[64];
        int target_length;
        if (options->k == 2) {
            target_length = snprintf(target, sizeof(target), "[%d,%d] n=%d",
                                     options->thresholds[0], options->thresholds[1],
                                     options->n);
        } else if (options->k == 3) {
            target_length = snprintf(target, sizeof(target), "[%d,%d,%d] n=%d",
                                     options->thresholds[0], options->thresholds[1],
                                     options->thresholds[2], options->n);
        } else {
            target_length = snprintf(target, sizeof(target), "[%d,%d,%d,%d] n=%d",
                                     options->thresholds[0], options->thresholds[1],
                                     options->thresholds[2], options->thresholds[3], options->n);
        }
        if (target_length < 0 || (size_t)target_length >= sizeof(target)) return false;
        int length = snprintf(line, capacity, "TRIAL target=%s policy_hash=%016" PRIx64
                              " chains=%u seed=%" PRIu64 " rounds=%u iters=%u "
                              "best_objective=%d first_round_at_best=%u elapsed=%.6f "
                              "claims=%" PRIu64 "\n",
                              target, policy_hash(&options->policy), options->chains,
                              options->rng_seed, result->rounds, options->iterations_per_round,
                              result->best_exact, result->first_round_at_best, elapsed,
                              result->claims_checked);
        return length >= 0 && (size_t)length < capacity;
    }
    int length = snprintf(line, capacity, "TRIAL target=(3,%d,%d) policy_hash=%016" PRIx64
                         " chains=%u seed=%" PRIu64 " rounds=%u iters=%u best_exact=%d "
                         "first_round_at_best=%u elapsed=%.6f claims=%" PRIu64 "\n",
                         options->t, options->n, policy_hash(&options->policy), options->chains,
                         options->rng_seed, result->rounds, options->iterations_per_round,
                         result->best_exact,
                         result->first_round_at_best, elapsed, result->claims_checked);
    return length >= 0 && (size_t)length < capacity;
}

static bool print_trial_line(FILE *stream, const Options *options, const FarmResult *result,
                             double elapsed) {
    char line[256];
    if (!format_trial_line(line, sizeof(line), options, result, elapsed)) return false;
    return fputs(line, stream) >= 0;
}

static bool parse_color_thresholds(const char *text, int thresholds[MAX_COLORS], int *count) {
    size_t length = strlen(text);
    if (length == 0 || length >= 64) return false;
    char copy[64];
    memcpy(copy, text, length + 1);
    int parsed_count = 0;
    char *part = copy;
    for (char *cursor = copy;; ++cursor) {
        if (*cursor != ',' && *cursor != '\0') continue;
        char delimiter = *cursor;
        *cursor = '\0';
        if (parsed_count == MAX_COLORS || *part == '\0' ||
            !parse_int(part, &thresholds[parsed_count]) ||
            thresholds[parsed_count] < 3 || thresholds[parsed_count] > 5) return false;
        ++parsed_count;
        if (delimiter == '\0') break;
        part = cursor + 1;
    }
    if (parsed_count < 2) return false;
    *count = parsed_count;
    return true;
}

static void usage(FILE *stream) {
    fprintf(stream,
            "usage: ramsey-farm t n [--chains N] [--iters-per-round K] "
            "[--max-rounds R] [--rng-seed S] [--checkpoint FILE] "
            "[--checkpoint-every R] [--journal FILE] [--policy FILE] "
            "[--policy-KEY VALUE]\n"
            "       ramsey-farm --colors t1,t2[,t3[,t4]] n [existing flags]\n"
            "       ramsey-farm --resume FILE [--checkpoint NEWFILE] [--max-rounds R] "
            "[--journal FILE] [--policy FILE] [--policy-KEY VALUE]\n"
            "       (--resume writes back to FILE unless --checkpoint overrides it)\n"
            "       ramsey-farm t n --trial --chains N --iters-per-round K "
            "--max-rounds R --rng-seed S [--policy FILE] [--policy-KEY VALUE]\n"
            "       ramsey-farm --policy-schema\n"
            "       ramsey-farm --selftest [--rng-seed S]\n"
            "       ramsey-farm --bench [--chains N] [--iters-per-round K] "
            "[--max-rounds R] [--rng-seed S] [--policy FILE] [--policy-KEY VALUE]\n"
            "policy keys: add-bias remove-bias random-skip greedy-samples tabu-tenure "
            "growth-multiplier stall-rounds\n"
            "multicolor mode requires 2..4 thresholds, each in 3..5, and n <= 64\n");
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

static bool parse_policy_assignment(Policy *policy, const char *key, const char *value,
                                    uint32_t *mask, bool report) {
    size_t field_index = 0;
    while (field_index < POLICY_FIELD_COUNT &&
           strcmp(key, POLICY_FIELD_TABLE[field_index].name) != 0) ++field_index;
    if (field_index == POLICY_FIELD_COUNT) {
        if (report) fprintf(stderr, "unknown policy key: %s\n", key);
        return false;
    }
    char *end = NULL;
    errno = 0;
    long long parsed = strtoll(value, &end, 10);
    const PolicyField *field = &POLICY_FIELD_TABLE[field_index];
    if (errno != 0 || end == value || *end != '\0' || parsed < field->minimum ||
        parsed > field->maximum) {
        if (report) fprintf(stderr, "policy value is out of range: %s\n", value);
        return false;
    }
    set_policy_field_value(policy, field, parsed);
    *mask |= POLICY_MASK(field_index);
    return true;
}

static bool load_policy_file(const char *path, Policy *policy, uint32_t *mask, bool report) {
    FILE *file = fopen(path, "r");
    if (file == NULL) {
        if (report) fprintf(stderr, "cannot open policy file %s\n", path);
        return false;
    }
    char line[512];
    unsigned line_number = 0;
    bool ok = true;
    while (ok && fgets(line, sizeof(line), file) != NULL) {
        ++line_number;
        if (strchr(line, '\n') == NULL && !feof(file)) {
            if (report) fprintf(stderr, "%s:%u: policy line is too long\n", path, line_number);
            ok = false;
            break;
        }
        char key[64];
        char value[64];
        char extra[2];
        int fields = sscanf(line, " %63s %63s %1s", key, value, extra);
        if (fields == EOF || fields == 0 || key[0] == '#') continue;
        if (fields != 2) {
            if (report) fprintf(stderr, "%s:%u: expected 'key value'\n", path, line_number);
            ok = false;
            break;
        }
        if (!parse_policy_assignment(policy, key, value, mask, report)) {
            if (report) fprintf(stderr, "%s:%u: invalid policy entry\n", path, line_number);
            ok = false;
        }
    }
    if (ferror(file) != 0 || fclose(file) != 0) ok = false;
    return ok;
}

static void apply_policy_overrides(Options *options) {
    for (size_t i = 0; i < POLICY_FIELD_COUNT; ++i) {
        if ((options->policy_cli_override_mask & POLICY_MASK(i)) != 0) {
            set_policy_field_value(&options->policy, &POLICY_FIELD_TABLE[i],
                                   policy_field_value(&options->policy_cli_overrides,
                                                      &POLICY_FIELD_TABLE[i]));
        }
    }
}

static bool parse_options(int argc, char **argv, int start, bool selftest, Options *options) {
    for (int i = start; i < argc; ++i) {
        const char *name = argv[i];
        if (strcmp(name, "--trial") == 0) {
            if (selftest) {
                fprintf(stderr, "--trial is not accepted with --selftest\n");
                return false;
            }
            options->trial = true;
            continue;
        }
        if (i + 1 >= argc) {
            fprintf(stderr, "missing value after %s\n", argv[i]);
            return false;
        }
        const char *value = argv[++i];
        bool farm_budget = strcmp(name, "--chains") == 0 ||
                           strcmp(name, "--iters-per-round") == 0 ||
                           strcmp(name, "--max-rounds") == 0;
        bool campaign_option = farm_budget || strcmp(name, "--checkpoint") == 0 ||
                               strcmp(name, "--checkpoint-every") == 0 ||
                               strcmp(name, "--resume") == 0 || strcmp(name, "--journal") == 0;
        if (selftest && campaign_option) {
            fprintf(stderr, "%s is not accepted with --selftest\n", name);
            return false;
        }
        if (strcmp(name, "--chains") == 0) {
            if (!parse_u32_option(value, &options->chains)) return false;
            options->chains_explicit = true;
        } else if (strcmp(name, "--iters-per-round") == 0) {
            if (!parse_u32_option(value, &options->iterations_per_round)) return false;
            options->iterations_explicit = true;
        } else if (strcmp(name, "--max-rounds") == 0) {
            if (!parse_u32_option(value, &options->max_rounds)) return false;
            options->max_rounds_explicit = true;
        } else if (strcmp(name, "--rng-seed") == 0) {
            if (!parse_u64(value, &options->rng_seed)) return false;
            options->seed_explicit = true;
        } else if (strcmp(name, "--checkpoint") == 0) {
            options->checkpoint_path = value;
        } else if (strcmp(name, "--checkpoint-every") == 0) {
            if (!parse_u32_option(value, &options->checkpoint_every)) return false;
            options->checkpoint_every_explicit = true;
        } else if (strcmp(name, "--resume") == 0) {
            options->resume_path = value;
        } else if (strcmp(name, "--journal") == 0) {
            options->journal_path = value;
        } else if (strcmp(name, "--policy") == 0) {
            if (!load_policy_file(value, &options->policy, &options->policy_explicit_mask,
                                  true)) return false;
        } else if (strncmp(name, "--policy-", 9) == 0) {
            uint32_t assigned = 0;
            if (!parse_policy_assignment(&options->policy_cli_overrides, name + 9, value,
                                         &assigned, true)) return false;
            options->policy_cli_override_mask |= assigned;
            options->policy_explicit_mask |= assigned;
        } else {
            fprintf(stderr, "unknown option: %s\n", name);
            return false;
        }
    }
    apply_policy_overrides(options);
    return policy_valid(&options->policy, true);
}

int main(int argc, char **argv) {
    @autoreleasepool {
        if (argc < 2) {
            usage(stderr);
            return 2;
        }
        if (argc == 2 && strcmp(argv[1], "--policy-schema") == 0) {
            return print_policy_schema(stdout) ? 0 : 1;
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
                           .rng_seed = 1,
                           .checkpoint_every = 8,
                           .policy = DEFAULT_POLICY};
        int option_start = 2;
        bool resume_only = strcmp(argv[1], "--resume") == 0;
        bool colors_mode = strcmp(argv[1], "--colors") == 0;
        if (!selftest && !benchmark && !resume_only && colors_mode) {
            if (argc < 4 ||
                !parse_color_thresholds(argv[2], options.thresholds, &options.k) ||
                !parse_int(argv[3], &options.n)) {
                usage(stderr);
                return 2;
            }
            options.colors_mode = true;
            options.t_n_explicit = true;
            option_start = 4;
        } else if (!selftest && !benchmark && !resume_only) {
            if (argc < 3 || !parse_int(argv[1], &options.t) ||
                !parse_int(argv[2], &options.n)) {
                usage(stderr);
                return 2;
            }
            options.t_n_explicit = true;
            option_start = 3;
        } else if (resume_only) {
            option_start = 1;
        }
        if (!parse_options(argc, argv, option_start, selftest, &options)) {
            usage(stderr);
            return 2;
        }
        if (!selftest && !benchmark && options.resume_path == NULL && !options.t_n_explicit) {
            usage(stderr);
            return 2;
        }
        if (options.checkpoint_path == NULL && options.resume_path != NULL) {
            options.checkpoint_path = options.resume_path;
        }
        if (!trial_options_valid(&options, selftest, benchmark, true)) {
            return 2;
        }
        if (options.checkpoint_every_explicit && options.checkpoint_path == NULL) {
            fprintf(stderr, "--checkpoint-every requires --checkpoint or --resume\n");
            return 2;
        }
        if (benchmark && (options.checkpoint_path != NULL || options.resume_path != NULL ||
                          options.journal_path != NULL)) {
            fprintf(stderr, "checkpoint, resume, and journal options are campaign-only\n");
            return 2;
        }
        if (!selftest && !benchmark) {
            if (options.colors_mode) {
                if (options.k < 2 || options.k > MAX_COLORS ||
                    options.n < 2 || options.n > MAX_VERTICES) {
                    fprintf(stderr, "multicolor mode requires 2..4 colors and 2 <= n <= 64\n");
                    return 2;
                }
            } else if (options.t < 2 || options.n < 2 || options.n > MAX_VERTICES) {
                fprintf(stderr, "require 2 <= t and 2 <= n <= 64\n");
                return 2;
            }
        }

        CheckpointData resume = {0};
        if (options.resume_path != NULL &&
            !load_checkpoint(options.resume_path, &options, &resume, true)) {
            return 2;
        }
        MetalFarm farm;
        if (!make_metal_farm(&farm)) {
            free(resume.states);
            return 1;
        }
        if (!options.trial) printf("Metal device: %s\n", farm.device.name.UTF8String);
        if (selftest) {
            return run_selftest(&farm, options.rng_seed) ? 0 : 1;
        }
        if (benchmark) {
            return run_benchmark(&farm, &options) ? 0 : 1;
        }

        if (!install_signal_handler()) {
            free(resume.states);
            return 1;
        }
        FarmResult result = run_farm(&farm, &options,
                                     options.resume_path == NULL ? NULL : &resume, false,
                                     !options.trial);
        free(resume.states);
        if (options.trial) {
            if (!result.invariant_ok || !result.io_ok) return 1;
            if (!print_trial_line(stdout, &options, &result, result.elapsed)) return 1;
            return result.interrupted ? INTERRUPTED_EXIT : 0;
        }
        if (!result.invariant_ok || !result.io_ok) {
            return 1;
        }
        printf("RESULT=%s\n", result.found ? "FOUND" :
                                      (result.interrupted ? "INTERRUPTED" : "NOT_FOUND"));
        if (options.colors_mode) {
            printf("BEST_SAMPLED_OBJECTIVE=%d\n", result.best_sampled);
            if (result.best_exact < INT_MAX) {
                printf("BEST_EXACT_OBJECTIVE=%d\n", result.best_exact);
            } else {
                printf("BEST_EXACT_OBJECTIVE=UNMEASURED\n");
            }
        } else {
            printf("BEST_SAMPLED_INDEPENDENCE=%d\n", result.best_sampled);
            if (result.best_exact <= options.n) {
                printf("BEST_EXACT_INDEPENDENCE=%d\n", result.best_exact);
            } else {
                printf("BEST_EXACT_INDEPENDENCE=UNMEASURED\n");
            }
        }
        printf("CLAIMS_CPU_CHECKED=%" PRIu64 " RESTARTS=%" PRIu64 "\n",
               result.claims_checked, result.restarts);
        printf("CHAIN_ITERATIONS=%" PRIu64 " ROUNDS=%u ELAPSED_SECONDS=%.6f\n",
               result.chain_iterations, result.rounds, result.elapsed);
        if (result.found) {
            bool verified = options.colors_mode ? coloring_exact_gate(&result.coloring) :
                                                  exact_witness(&result.graph, options.t);
            if (!verified) {
                fprintf(stderr, "refusing to print a GPU result rejected by the CPU verifier\n");
                return 1;
            }
            if (options.colors_mode) {
                printf("planes (List (List Nat)):\n");
                print_coloring(stdout, &result.coloring);
            } else {
                printf("ofBits upper-triangular rows:\n");
                print_upper_rows(&result.graph);
            }
            return 0;
        }
        if (options.colors_mode && result.best_exact < INT_MAX) {
            printf("best-effort planes (NOT A WITNESS):\n");
            print_coloring(stdout, &result.exact_coloring);
        } else if (!options.colors_mode && result.best_exact <= options.n) {
            printf("best-effort ofBits upper-triangular rows (NOT A WITNESS):\n");
            print_upper_rows(&result.exact_graph);
        }
        return result.interrupted ? INTERRUPTED_EXIT : 1;
    }
}
