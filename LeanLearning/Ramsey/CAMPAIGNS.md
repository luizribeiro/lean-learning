# Campaign ledger

One line per search campaign. Working state (checkpoints, journals, logs)
lives in the gitignored `campaigns/` directory and is disposable; this file
and the Lean certificates are the durable record. A campaign that finds a
witness graduates to a kernel-checked theorem in `LeanLearning/Ramsey/`.

Columns: date, target `(s,t,n)`, tool and budget, RNG seeds, outcome
(best exact independence reached; `WITNESS` links the Lean theorem).

| Date | Target | Budget | Seeds | Outcome |
| --- | --- | --- | --- | --- |
| 2026-08-13 | (5,5,42) CPU tabu | 1.5M moves, 5.5 min | 20260813 | best objective 86 |
| 2026-08-13 | (5,5,43) CPU tabu | 1.5M moves, 6.3 min | 20260813 | best objective 124 |
| 2026-08-13 | (3,10,40) circulant sweep | all 2^20 sets, 0.78 s | exhaustive | no cyclic witness exists |
| 2026-08-13 | (3,10,39) circulant sweep | all 2^19 sets, 0.35 s | exhaustive | no cyclic witness exists |
| 2026-08-13 | (3,8,27) CPU hunt | 30M moves, 148 s | 601-603 | exact α = 8 (deficit 1) |
| 2026-08-13 | (3,9,35) CPU hunt | 18M moves, 116 s | 611-613 | exact α = 10 (deficit 2) |
| 2026-08-13 | (3,10,40) GPU farm | 4.3B chain-iters, 211 s | 20260813 | exact α = 11 (deficit 2) |
| 2026-08-13 | (3,9,35) GPU farm, default policy | 222B chain-iters, 13312 rounds | 20260813 | exact α = 10 (deficit 2); paused for policy evolution, v1 checkpoint + binary preserved in campaigns/ |
| 2026-08-13 | (3,8,27) policy evolution | 3 generations, 108 trials | driver default | NULL RESULT: fitness landscape flat (all trials α = 8, deficit 1) — trial budgets cannot observe deficit-0 events; repointed evolution at (3,7,22) where witnesses are observable |
| 2026-08-13 | (3,7,22) policy evolution, graded fitness | 30 generations, ~1900 trials | driver default | SUCCESS: 4-for-4 witness-finding policy by gen 20 (best.policy: add-bias -1249, remove-bias 41, random-skip 1, greedy-samples 10, tabu-tenure 14, growth-multiplier 8, stall-rounds 6) |
| 2026-08-14 | (3,8,27) transfer test, default vs evolved | 3 seeds x 168M chain-iters each | 1-3 | both deficit 1; evolved policy halves claim volume (117k vs 224k) |
| 2026-08-14 | (3,7,22) witness hunt, evolved policy | 1M chain-iters, 0.19 s | 5 | WITNESS found and kernel-checked: r37Witness22Bits_isRamseyWitness (R(3,7) >= 23, tight) |
| 2026-08-14 | [3,3,3] n=16 multicolor CPU search | 100x100k budget | 20260814 | extremal witness found in 0.03 s (9,484 moves) |
| 2026-08-14 | [3,3,5] n=44 multicolor CPU baseline | 100x50k, 156 s | codex demo | best objective 42 |
| 2026-08-14 | [3,3,5] n=45 multicolor CPU baseline | 100x50k, 177 s | codex demo | best objective 46 |
| 2026-08-14 | [3,3,3] n=16 GPU multicolor | 0.5 s | codex demo | extremal witness found, CPU-confirmed |
| 2026-08-14 | [3,3,5] n=44 GPU multicolor baseline | ~9M chain-iters, 125 s | codex demo | best objective 45 (CPU tool baseline: 42) — multicolor kernel only ~10x single-thread CPU; optimization needed before campaigns |
| 2026-08-14 | [3,3,5] n=45 GPU multicolor baseline | ~9M chain-iters, 135 s | codex demo | best objective 53 (CPU tool baseline: 46) |
| 2026-08-14 | (3,9,35) GPU farm, evolved policy | 667B chain-iters, 39744 rounds (3x default-run parity) | 20260814 | NULL RESULT: exact α = 10 plateau identical to default policy — the (3,7,22)-evolved policy does not transfer to n=35; combined 889B iters across both policies never reached α = 9 |
| 2026-08-14 | (3,9,35) direct policy evolution | 3 generations, 145 trials | driver default | NULL RESULT: landscape flat at the top (145/145 trials exact α = 10, 76% in round 1) — the 10-to-9 event is unobservable at trial budgets for any policy in the family; stopped, pivoting to reachability-frontier ladder probe |
| 2026-08-14 | (3,9,n) reachability frontier probe | 250M chain-iters/rung | 20260815 | frontier at n=31 (witness 17.5 s); n=32 deficit 1, n=33-34 deficit 2. Each rung costs ~100x. VERDICT: local search cannot decide R(3,10) — n=40 territory is unreachable by policy improvements; Route B (exhaustive) is the only path |
| 2026-08-15 | [3,3,5] shallow GPU ladder probe n=40-45 | 250M iters/rung | 20260815 | inconclusive — shallow chains (30k moves) wrong shape; objectives 41-110 |
| 2026-08-15 | [3,3,5] deep climb, halted at first rung | n=36: 2.5B iters, 1.2M moves/chain | 20260815 | best objective 2 (near-miss) — deep trajectories dominate shallow; standing campaign camped at n=36 |
| 2026-08-14 | [3,3,5] cyclic sweep n=41-44 | ≤85k DFS nodes each, ms | exhaustive family | cyclic witnesses at ALL of n=41,42,43,44; the n=44 witness kernel-checked as R(3,3,5) ≥ 45 (ties known record; theorem r335Witness44Planes_isMulticolorWitness) |
| 2026-08-14 | [3,3,5] cyclic sweep n=45 | nodes: 1708694, verdict: EXHAUSTED, 0.41 s | exhaustive family | NEGATIVE: no cyclic [3,3,5] witness on 45 vertices exists (symmetry-reduced quotient, losslessness review-verified) — record improvement requires non-cyclic structure |
| 2026-08-14 | [3,3,3] cyclic sweep n=14-17 | ≤138 nodes each | exhaustive family | cyclic witnesses at n=14 only (3 representatives); none at 15,16,17 — consistent with Greenwood-Gleason living over Z_2^4 |
| 2026-08-14 | [3,3,5] Cayley sweep, order 45-48 abelian groups | 141k-10M nodes each | exhaustive per group | NEGATIVE MAP: no Cayley witness over Z3xZ15 (completes order 45 — both order-45 groups now exhausted), Z46, Z47 (complete — only group), Z48, Z2xZ24, Z4xZ12 (= 3 of 5 abelian order-48 classes); Z2^2xZ12 and Z2^3xZ6 CAPPED at 10M nodes. Non-abelian orders 46/48 and block-Cayley structures unexplored |
| 2026-08-14 | [3,3,3] Cayley validation over Z2^4 | 1206 nodes | exhaustive | Greenwood-Gleason coloring rediscovered — validates the generalization (invisible to the cyclic sweep) |
| 2026-08-15 | [3,3,5] n=36 raw GPU campaign | 5.2B chain-iters, 619 rounds | 20260816 | WITNESS found and CPU-verified — first raw-search multicolor witness from the farm; climb advanced to n=37 (planes in campaigns/r335-n36-witness.txt) |
