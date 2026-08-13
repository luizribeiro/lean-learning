# Ramsey witness search

`ramsey-search.c` uses multi-restart tabu search over edge flips to look for graphs with no
`s`-clique and no independent `t`-set. It supports up to 64 vertices and prints successful graphs
as upper-triangular `List Nat` rows compatible with `LeanLearning.Ramsey.ofBits`.

Build from the repository root:

```sh
cc -std=c11 -O2 -Wall -Wextra -Werror -o ramsey-search tools/ramsey-search.c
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

`--tabu-tenure`, `--temperature`, `--s-weight`, and `--t-weight` tune the search. `--rng-seed 0`
substitutes a fixed nonzero constant because the generator cannot use a zero state. A seed file may
contain either a bare list of decimal masks or a Lean-style bracketed list.

McKay and Radziszowski, “Subgraph counting identities and Ramsey numbers” (Journal of
Combinatorial Theory, Series B, 1997), enumerated the 656 known `(5,5,42)` graphs and proved their
non-extendability. Thus a 43-vertex hunt cannot succeed by merely adding one vertex to those
graphs; use random or genuinely perturbed starts for frontier experiments. A nonzero best
objective is only a search baseline, not evidence that a witness does not exist.

To certify a successful result, paste the emitted rows into an `R55.lean`-style definition and use:

```lean
ramseyCheck_sound (by rfl)
```

Lean then kernel-checks the certificate independently of this search program.
