# Ramsey witness search

`ramsey-search.c` uses multi-restart tabu search over edge flips to look for graphs with no
`s`-clique and no independent `t`-set. It supports up to 64 vertices and prints successful graphs
as upper-triangular `List Nat` rows compatible with `LeanLearning.Ramsey.ofBits`.

Build from the repository root:

```sh
cc -std=c11 -O2 -Wall -Wextra -Werror -o ramsey-search LeanLearning/Ramsey/tools/ramsey-search.c
cc -std=c11 -O2 -Wall -Wextra -Werror -o circulant-sweep LeanLearning/Ramsey/tools/circulant-sweep.c
cc -std=c11 -O2 -Wall -Wextra -Werror -o cyclic-multicolor-sweep LeanLearning/Ramsey/tools/cyclic-multicolor-sweep.c
cc -std=c11 -O2 -Wall -Wextra -Werror -o cayley-multicolor-sweep LeanLearning/Ramsey/tools/cayley-multicolor-sweep.c
cc -std=c11 -O2 -Wall -Wextra -Werror -o multicolor-search LeanLearning/Ramsey/tools/multicolor-search.c
clang -fobjc-arc -O2 -Wall -Wextra -Werror -framework Metal -framework Foundation -o ramsey-farm LeanLearning/Ramsey/tools/ramsey-farm.m
```

Run the randomized counter checks and known-certificate checks:

```sh
./ramsey-search --selftest --seed-file /path/to/r55_verified.txt
```

Hunt from random starts:

```sh
./ramsey-search 4 4 17 --restarts 100 --max-iters 200000 --rng-seed 1
```

Hunt from perturbations of a seed graph:

```sh
./ramsey-search 5 5 42 --seed-file rows.txt --seed-perturb 8 --restarts 100
```

Hunt for a triangle-free `(3,t,n)` witness while maintaining triangle-freeness as a hard invariant:

```sh
./ramsey-search 3 7 22 --triangle-free-hunt --restarts 1000 --max-iters 30000
```

This mode grows random triangle-free initial graphs, samples and locally augments independent sets,
and repairs sampled violations with tabu edge additions or blocker removals. Every apparent success
is checked by the exact clique counters before it is printed. The degree steering windows used for
the main targets are:

| Target | Degree window |
| --- | --- |
| `(3,8,27)` | `[4,7]` |
| `(3,9,35)` | `[7,8]` |
| `(3,10,39)` | `[3,9]` |
| `(3,10,40)` | `[4,9]` |

## Metal triangle-free chain farm

On Apple Silicon, `ramsey-farm.m` moves the triangle-free hunt's inner loop to Metal. The MSL
source is embedded in the Objective-C file and compiled at runtime, so no Xcode project or
separate `.metal` build is needed. Each GPU thread owns an independent graph, xorshift stream,
and 16-entry recent-flip ring; additions with a common neighbor are forbidden, preserving
triangle-freeness as a hard invariant. The host dispatches a bounded number of iterations,
restarts stagnant chains with fresh derived seeds, and reads the shared chain states back.

Build and run it from the repository root:

```sh
clang -fobjc-arc -O2 -Wall -Wextra -Werror -framework Metal -framework Foundation -o ramsey-farm LeanLearning/Ramsey/tools/ramsey-farm.m
./ramsey-farm --selftest
./ramsey-farm 10 40 --chains 32768 --iters-per-round 2048 --max-rounds 64 --rng-seed 20260813
```

The positional arguments are `t n`; this tool fixes `s = 3`. Optional controls are `--chains`,
`--iters-per-round`, `--max-rounds`, and `--rng-seed`. `--bench` compares GPU chain-iterations
at `(3,10,40)` with an actual single-thread run of the milestone 5a hunt. Build `ramsey-search`
first, or set `RAMSEY_SEARCH_CPU` to its path:

```sh
./ramsey-farm --bench --chains 8192 --iters-per-round 512 --max-rounds 4
```

On an Apple M3 Ultra, that protocol measured 14,124,257 GPU chain-iterations/second and 144,046
single-thread CPU iterations/second, a 98.053x rate ratio. The CPU measurement uses 64 restarts,
at most 200,000 iterations per restart, seed 1, tabu tenure 13, and temperature 0.7. The reported
iterations are search-engine iterations rather than identical instruction mixes: the GPU uses
eight greedy samples and a small recent-flip ring, while the CPU 5a implementation uses 24
samples with augmentation and its full tabu bookkeeping.
These are point-in-time measurements and are expected to drift as the search heuristics evolve.

### Search policies and standardized trials

The farm's search policy can be loaded from a text file with `--policy FILE`. Each nonblank,
non-comment line is one `key value` pair; unknown keys, malformed lines, and values outside the
documented ranges are rejected. Files may specify only the values they want to change. The keys,
ranges, and defaults are:

| Key | Range | Default |
| --- | ---: | ---: |
| `add-bias` | `-1000000`–`1000000` | `-640` |
| `remove-bias` | `-1000000`–`1000000` | `128` |
| `random-skip` | `1`–`4294967295` | `8` |
| `greedy-samples` | `1`–`1024` | `8` |
| `tabu-tenure` | `1`–`16` | `16` |
| `growth-multiplier` | `1`–`65535` | `12` |
| `stall-rounds` | `1`–`4294967295` | `3` |

Every key also has an individual CLI form, such as `--policy-greedy-samples 12`. Individual
forms override policy-file values regardless of argument order. With no policy options, all seven
defaults reproduce the original hardcoded behavior.

`--trial` runs a bounded fitness trial and writes only one record to standard output. Trials
require explicit `t n`, `--chains`, `--iters-per-round`, `--max-rounds`, and `--rng-seed` values,
and cannot be combined with checkpoint, resume, journal, selftest, or benchmark modes. The record
has this stable schema:

```text
TRIAL target=(3,t,n) policy_hash=H chains=N seed=Z rounds=R iters=I best_exact=E first_round_at_best=F elapsed=S claims=C
```

The search trajectory, policy hash, best exact value, first-best round, and claim count are
deterministic for the same executable, device, seed, budget, and policy. `elapsed` is measured wall
time and naturally varies between executions.

For example, save a policy as `explore.policy`:

```text
# Favor more independent-set sampling and shorter move memory.
greedy-samples 12
tabu-tenure 10
random-skip 6
```

Then run a standardized `(3,8,27)` comparison, overriding the file's sample count on the CLI:

```sh
./ramsey-farm 8 27 --trial --chains 4096 --iters-per-round 256 --max-rounds 8 \
  --rng-seed 20260813 --policy explore.policy --policy-greedy-samples 16
```

### Policy evolution

`tools/evolve.py` evolves policy files by querying the farm's `--policy-schema` interface, so its
mutation bounds stay synchronized with the executable. For a small `(3,8,27)` evolution run:

```sh
python3 LeanLearning/Ramsey/tools/evolve.py \
  --farm ./ramsey-farm --target 8 27 --chains 4096 --iters 256 --rounds 8 \
  --population 12 --generations 20 --eval-seeds 3 \
  --trial-timeout 600 --seed 7640891576956012809 \
  --state LeanLearning/Ramsey/campaigns/r827-evolve/state.json \
  --out-dir LeanLearning/Ramsey/campaigns/r827-evolve
```

Candidates are evaluated sequentially on the same requested number of RNG seeds. Fitness first
minimizes the worst `best_exact` seen across those seeds, then minimizes the mean
`first_round_at_best`. Each completed generation is saved atomically. Ctrl-C lets the current
trial finish or reach `--trial-timeout`, whichever comes first, and saves partial-generation
progress. State is also saved after every completed trial, and a timed-out candidate receives
worst-possible fitness so the run can continue. `--seed` controls the evolution driver's own
mutation and selection stream. Repeat the same command with `--resume` to continue:

```sh
python3 LeanLearning/Ramsey/tools/evolve.py \
  --farm ./ramsey-farm --target 8 27 --chains 4096 --iters 256 --rounds 8 \
  --population 12 --generations 20 --eval-seeds 3 \
  --trial-timeout 600 --seed 7640891576956012809 \
  --state LeanLearning/Ramsey/campaigns/r827-evolve/state.json \
  --out-dir LeanLearning/Ramsey/campaigns/r827-evolve --resume
```

The intended workflow is to evolve on `(3,8,27)` with small budgets, inspect and promote
`LeanLearning/Ramsey/campaigns/r827-evolve/best.policy`, then use `--policy best.policy` for long
campaigns. Evolution outputs belong under the gitignored `LeanLearning/Ramsey/campaigns/`
directory; summarize results worth preserving in `LeanLearning/Ramsey/CAMPAIGNS.md`.

A bounded frontier demonstration with 32,768 chains, 2,048 iterations per round, and 64 rounds
completed 4,294,967,296 chain-iterations in 211.475 seconds. It checked 1,158,892 GPU claims on
the CPU, found no `(3,10,40)` witness, and reached best exact independence number 11: an honest
deficit of two from the required `alpha <= 9`.

GPU output is always untrusted. A low greedy sample is only a search hint; before a candidate is
reported, the host reconstructs its graph and uses the exact routines in `ramsey_common.h` to
check representation symmetry, triangle-freeness, and absence of an independent `t`-set. Only
then are `ofBits` rows printed. Those rows are still only an input to the final trust boundary:
paste them into a Lean certificate and let `ramseyCheck_sound` kernel-check the result.

### Checkpoints, resume, and finalist journals

Long campaigns can atomically checkpoint their complete GPU chain state every fixed number of
rounds. A first Ctrl-C lets the current round and its CPU checks finish, writes the checkpoint,
prints a summary, and exits with status 130; a second Ctrl-C aborts immediately. For example:

```sh
./ramsey-farm 10 40 --chains 32768 --iters-per-round 2048 --max-rounds 400 \
  --rng-seed 20260813 --checkpoint campaign.chk --checkpoint-every 8 \
  --journal finalists.log
# Press Ctrl-C once when it is time to pause.
./ramsey-farm --resume campaign.chk --max-rounds 400 --journal finalists.log
```

`--checkpoint-every` defaults to 8, is persisted across resume, and a final checkpoint is also
written on every clean exit. `--resume` writes back to the loaded checkpoint unless a different
path is supplied with `--checkpoint`.
`--max-rounds` is the cumulative campaign limit, not a number of extra resumed rounds. On resume,
`t`, `n`, `--chains`, `--iters-per-round`, and `--rng-seed` may be omitted and restored from the
versioned header; explicitly supplied values must match. The complete search policy is also
persisted and restored. Any explicitly supplied policy key must match its checkpoint value, which
prevents a resumed chain population from silently mixing policies. Mode- and policy-aware
checkpoints use format version 3; older checkpoints are refused with an incompatibility message.
The file contains an ABI-stamped header and raw chain states, so incompatible versions and
parameter mismatches are refused.

`--journal` is append-only and writes one flushed line for each strictly better exact finalist,
including its cumulative round, chain-iteration count, exact independence number, and one-line
`ofBits` rows. Checkpoint summaries and every journal entry are rechecked by the CPU exact checker;
they are useful audit artifacts, but only a successful Lean certificate is final.

Sweep every circulant connection set for a fixed target:

```sh
./circulant-sweep --selftest
./circulant-sweep 40 10
./circulant-sweep 39 10
```

The sweep filters triangle-containing circulants first and then uses an exact bitset search with
early cutoff at an independent `t`-set. The current implementation covers one-block circulants;
the optional two-block circulant extension is not included.

`--tabu-tenure`, `--temperature`, `--s-weight`, and `--t-weight` tune the search. `--rng-seed 0`
substitutes a fixed nonzero constant because the generator cannot use a zero state. A seed file may
contain either a bare list of decimal masks or a Lean-style bracketed list.

McKay and Radziszowski, “Subgraph counting identities and Ramsey numbers” (Journal of
Combinatorial Theory, Series B, 1997), enumerated the 656 known `(5,5,42)` graphs and proved their
non-extendability. Thus a 43-vertex hunt cannot succeed by merely adding one vertex to those
graphs; use random or genuinely perturbed starts for frontier experiments. A nonzero best
objective is only a search baseline, not evidence that a witness does not exist.

Angeltveit, “R(3,10) ≤ 41” ([arXiv:2401.00392](https://arxiv.org/abs/2401.00392), 2024),
shows that `R(3,10)` is either 40 or 41. A `(3,10,40)` witness would establish the latter value;
frontier runs are exploratory compute campaigns and are not expected to settle the problem quickly.

To certify a successful result, paste the emitted rows into an `R55.lean`-style definition and use:

```lean
ramseyCheck_sound (by rfl)
```

Lean then kernel-checks the certificate independently of this search program.

## Multicolor witness search

### Cyclic exhaustive sweep

`cyclic-multicolor-sweep.c` exhaustively assigns colors to the
`floor(n / 2)` cyclic difference classes. It accepts two to four thresholds from 3 through 6,
prunes a prefix as soon as its newly assigned class creates a forbidden monochromatic clique,
and reconstructs every surviving complete coloring for an independent exact clique-count and
edge-coverage check.

```sh
./cyclic-multicolor-sweep --selftest
./cyclic-multicolor-sweep 3,3,3 16
./cyclic-multicolor-sweep 3,3,5 45 --max-nodes 100000000
./cyclic-multicolor-sweep 3,3,3 16 --all
```

The default stops at the first exact-verified witness. `--all` exhausts the covered search and
counts every representative, while `--max-nodes N` gives an honest bounded run whose verdict is
`CAPPED` if unexplored branches remain. Colors with the same threshold are interchangeable, so
the sweep introduces colors within each equal-threshold group in index order. Consequently it is
complete modulo independent permutations of equal-threshold colors, but `--all` counts orbit
representatives rather than all labeled-color assignments. No reduction is made between colors
with different thresholds.

Successful output uses the same upper-triangular `List (List Nat)` plane format as
`multicolor-search`. Paste the planes into a Lean definition and discharge the final handoff with
`multicolorCheck_sound (by rfl)` from `Multicolor.lean`; the C verifier is a defensive gate, while
the Lean kernel remains the trust boundary.

`multicolor-search.c` searches proper edge-colorings of `K_n` with two to four colors. Its
objective is the total number of forbidden cliques: for thresholds `[t1,...,tk]`, it sums the
number of `K_ti` subgraphs in color plane `i`. A recoloring updates that count from the two
endpoint common neighborhoods, while every reported zero is independently checked with full
exact clique counts and an edge-coverage check.

Run its differential and search checks, then start a hunt from random colorings:

```sh
./multicolor-search --selftest
./multicolor-search 3,3,3 16 --restarts 100 --max-iters 100000 --rng-seed 1
./multicolor-search 3,3,5 44 --restarts 100 --max-iters 100000 \
  --tabu-tenure 13 --temperature 0.7
```

The positional arguments are the comma-separated thresholds and `n`. Optional controls are
`--restarts`, `--max-iters` per restart, `--rng-seed`, `--tabu-tenure`, and `--temperature`.
The tool supports `n <= 64`, thresholds at least 3, and two, three, or four colors.

### Metal multicolor chain farm

The Metal farm also runs thousands of independent proper-coloring searches through the same
round dispatch, stagnation restart, checkpoint/resume, journal, and Ctrl-C infrastructure used by
the triangle-free mode:

```sh
./ramsey-farm --colors 3,3,3 16 --chains 4096 --iters-per-round 1024 \
  --max-rounds 16 --rng-seed 20260814
./ramsey-farm --colors 3,3,5 45 --chains 32768 --iters-per-round 256 \
  --max-rounds 128 --checkpoint r335-45.chk --journal r335-45.log
```

`--colors t1,t2[,t3[,t4]] n` accepts two to four colors, `n <= 64`, and thresholds
from 3 through 5 only. The threshold cap is intentional: Metal shading language has no recursion,
so the GPU delta counter uses bounded specialized loops—common-neighborhood popcount for
triangles, edges in the common neighborhood for `K_4`, and triangles in it for `K_5`.

Each chain stores one adjacency plane per color. Those planes partition the edges of `K_n`; a move
clears an edge in its old plane and sets it in a new plane, with no separate color map. The exact
objective is the sum of monochromatic forbidden-clique counts and is updated from the two
cliques-through-edge deltas. Each iteration locates a current forbidden clique and evaluates only
recolorings of its edges, bounding the neighborhood at 30 moves for the supported thresholds and
color counts. Random proper colorings seed chains, while a 16-entry `(edge, old-color)` tabu ring,
fixed-point noise, and stagnation restarts provide diversification.

GPU state remains untrusted. Before a zero objective or persisted finalist is accepted, the host
checks every plane for symmetry, diagonal and out-of-range bits, checks that planes are pairwise
disjoint and cover every edge of `K_n`, and recounts every forbidden clique with
`ramsey_common.h`. Only an exact zero is printed, in the same `List (List Nat)` plane format as
`multicolor-search`. The result should still be passed to `multicolorCheck_sound (by rfl)` for the
final Lean kernel trust boundary. Checkpoint format version 3 records the mode, color count, and
all thresholds; old versions and explicit mode or target mismatches are refused.

In multicolor mode, `--journal FILE` appends and flushes one line for every strictly better
CPU-verified objective:

```text
round=R iterations=I objective=O planes=[[...],[...],...]
```

The plane lists contain the same upper-triangular decimal rows as successful witness output.

`--bench` now reports both the original `(3,10,40)` comparison and a `[3,3,5] n=45`
GPU-chain-iterations/s comparison against `multicolor-search`. Build both CPU tools first; use
`RAMSEY_SEARCH_CPU` and `RAMSEY_MULTICOLOR_CPU` to override their paths. On an Apple M3 Ultra
sharing the GPU with another campaign on 2026-08-14, the default protocol measured 73,108
multicolor GPU chain-iterations/second versus 7,506 single-thread CPU iterations/second, a
9.739x ratio (pre-optimization). The CPU side used one restart, 20,000 iterations, seed 1, tabu
tenure 13, and temperature 0.7. These are point-in-time engine iteration rates, not identical
instruction mixes.

Bounded demonstrations from the same shared-device run (pre-optimization) used 1,024 chains, 256
iterations per round, and 32 rounds for the frontier cases:

| Target | Result | Best exact objective | CPU baseline | Elapsed |
| --- | --- | ---: | ---: | ---: |
| `[3,3,3] n=16` | witness found and CPU-confirmed | 0 | — | 0.497 s |
| `[3,3,5] n=44` | not found | 45 | 42 | 124.838 s |
| `[3,3,5] n=45` | not found | 53 | 46 | 134.719 s |

The n=16 run used 4,096 chains and 1,024 iterations per round and found its witness in the first
round. The frontier numbers are search baselines only; neither nonzero result is evidence of
nonexistence.

On success, the program emits all color planes as an upper-triangular `List (List Nat)`. Paste
that value into a Lean definition and certify it with
`multicolorCheck_sound (by rfl)` from `Multicolor.lean`. The C exact gate protects the search
handoff, but the Lean kernel check remains the trust boundary.

The `[3,3,5]` targets are a research frontier, not a routine regression test. In particular, a
45-vertex witness would improve the record, and the September 2025 paper
“[New bounds for some small multicolor Ramsey numbers](https://arxiv.org/abs/2509.03784)”
attempted `R(3,3,5)` and reports only tying the best known lower bounds. A bounded run's nonzero
best objective is an honest search baseline, not evidence of nonexistence.

### Abelian-group Cayley multicolor sweep

`tools/cayley-multicolor-sweep.c` searches edge colorings induced by inverse-pair
difference classes of a listed finite abelian group. Build it with the strict
command in the shared build block above. For example:

```sh
./cayley-multicolor-sweep --selftest
./cayley-multicolor-sweep 3,3,5 3x15 --max-nodes 1000000
```

The CLI syntax is
`cayley-multicolor-sweep t1,t2[,t3[,t4]] c1xc2x... [--all] [--max-nodes N]`.
The group is a direct product of cyclic factors, written with `x`; for example,
`3x15` means `Z_3 x Z_15`, while `47` means the cyclic group `Z_47`. The product
must have order at most 64. Elements use mixed-radix indices, and each edge
color is determined by an inverse class `{g,-g}` (or `{g}` when `g` is its own
inverse).

Distinct specs may denote isomorphic groups; for example, `2x4x6` and
`2x2x12` are isomorphic, so running both is a consistency check rather than
additional coverage.

`EXHAUSTED` covers every symmetry-reduced Cayley class coloring of the listed
group only. It does not cover arbitrary edge colorings or other groups of the
same order. `CAPPED` means the node budget ended an incomplete search.

Every reported witness is reconstructed and checked from scratch. The printed
`planes (List (List Nat))` value is the Lean handoff: copy it into the target
development as the list of upper-row bitmask planes, preserving the printed
color order and the mixed-radix vertex indices.
