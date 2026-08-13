# Lean Learning

This project contains a small Lean 4 proof that `-2` is even. The Lean
environment is provided by Nix and pinned by `flake.lock`.

## Using direnv

Install [Nix](https://nixos.org/download/) and
[direnv](https://direnv.net/), then enable direnv's shell hook. From this
directory, approve the environment once:

```sh
direnv allow
```

After that, entering the directory automatically loads the Lean environment.
Compile and check the proof with:

```sh
lean Main.lean
```

Lean exits without output when the file is valid. Any syntax, type, or proof
errors are printed to the terminal.

## Using Nix directly

If you do not use direnv, enter the development shell manually:

```sh
nix develop
lean Main.lean
```

Alternatively, run Lean without opening an interactive shell:

```sh
nix develop --command lean Main.lean
```

## Running the project check

The flake includes a check that compiles `Main.lean`:

```sh
nix flake check
```

## The proof

`Main.lean` defines an integer as even when it equals `2 * k` for some integer
`k`. For `-2`, the witness is `-1`, because `2 * -1 = -2`.
