# Ramsey witness search

`ramsey-search.c` uses multi-restart tabu search over edge flips to look for graphs with no
`s`-clique and no independent `t`-set. It supports up to 64 vertices and prints successful graphs
as upper-triangular `List Nat` rows compatible with `LeanLearning.Ramsey.ofBits`.

Build from the repository root:

```sh
cc -std=c11 -O2 -Wall -Wextra -Werror -o ramsey-search tools/ramsey-search.c
cc -std=c11 -O2 -Wall -Wextra -Werror -o circulant-sweep tools/circulant-sweep.c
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
