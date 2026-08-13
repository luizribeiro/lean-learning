# Lean Learning

A Lean 4 learning project built on [Mathlib](https://github.com/leanprover-community/mathlib4),
structured as a [Lake](https://github.com/leanprover/lean4/tree/master/src/lake) package.

## Layout

- `LeanLearning.lean` — root module; every file under `LeanLearning/` must be
  imported here so that `lake build` checks it.
- `LeanLearning/Basics/` — fundamentals and first proofs.
- `lean-toolchain` — the exact Lean version, kept in sync with Mathlib.

## Setup

Install [Nix](https://nixos.org/download/) and [direnv](https://direnv.net/),
then from this directory:

```sh
direnv allow
```

The dev shell provides [elan](https://github.com/leanprover/elan), which reads
`lean-toolchain` and installs the matching Lean/Lake on first use. Without
direnv, use `nix develop` to enter the shell manually.

Before the first build, download Mathlib's prebuilt binaries (a few GB, but
far faster than compiling Mathlib locally):

```sh
lake exe cache get
```

## Building

`lake build` compiles every module imported from `LeanLearning.lean`. A file
that compiles is a machine-checked proof — there is no separate test suite:

```sh
lake build
```

CI runs the same build on every push via
[lean-action](https://github.com/leanprover/lean-action).

## Updating Mathlib

The `Update Dependencies` workflow (`.github/workflows/update.yml`) can be
triggered manually from the GitHub Actions tab; it bumps Mathlib and the
toolchain together and opens a PR if the build still passes. Locally:

```sh
lake update mathlib
lake exe cache get
```
