#!/usr/bin/env python3
"""Evolve ramsey-farm policy files with reproducible, sequential trials."""

import argparse
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import textwrap
import time


STATE_VERSION = 2
RNG_MASK = (1 << 64) - 1
DEFAULT_DRIVER_SEED = 0x6A09E667F3BCC909
FAILED_FITNESS = (1 << 63) - 1
stop_requested = False


class Rng:
    def __init__(self, state=DEFAULT_DRIVER_SEED):
        self.state = state & RNG_MASK or 1

    def next(self):
        value = self.state
        value ^= value >> 12
        value ^= (value << 25) & RNG_MASK
        value ^= value >> 27
        self.state = value & RNG_MASK
        return (self.state * 0x2545F4914F6CDD1D) & RNG_MASK

    def randbelow(self, limit):
        if limit <= 0:
            raise ValueError("random limit must be positive")
        return self.next() % limit

    def chance(self, numerator, denominator):
        return self.randbelow(denominator) < numerator


def positive(value):
    parsed = int(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("must be positive")
    return parsed


def positive_float(value):
    parsed = float(value)
    if parsed <= 0:
        raise argparse.ArgumentTypeError("must be positive")
    return parsed


def parse_schema(text):
    fields = []
    names = set()
    for line_number, raw in enumerate(text.splitlines(), 1):
        parts = raw.split()
        if len(parts) != 4:
            raise ValueError(f"invalid policy schema line {line_number}: {raw!r}")
        name = parts[0]
        try:
            default, minimum, maximum = map(int, parts[1:])
        except ValueError as error:
            raise ValueError(f"non-integer policy schema line {line_number}") from error
        if name in names or minimum > default or default > maximum:
            raise ValueError(f"invalid policy schema bounds on line {line_number}")
        names.add(name)
        fields.append({"name": name, "default": default, "min": minimum, "max": maximum})
    if not fields:
        raise ValueError("farm returned an empty policy schema")
    return fields


def get_schema(farm):
    result = subprocess.run(
        [farm, "--policy-schema"], text=True, capture_output=True, check=False
    )
    if result.returncode != 0:
        raise RuntimeError(f"policy schema command failed: {result.stderr.strip()}")
    return parse_schema(result.stdout)


def default_policy(schema):
    return {field["name"]: field["default"] for field in schema}


def mutation_limit(field, value):
    span = field["max"] - field["min"]
    # Half the current magnitude permits useful local motion while a tenth of the field span
    # prevents one mutation from degenerating into a near-uniform redraw on broad fields.
    return max(1, min(span, abs(value) // 2 + 1, max(1, span // 10)))


def mutate(policy, schema, rng):
    child = dict(policy)
    changed = False
    mutable = [field for field in schema if field["min"] < field["max"]]
    for field in mutable:
        if not rng.chance(1, 3):
            continue
        name = field["name"]
        step = 1 + rng.randbelow(mutation_limit(field, child[name]))
        if rng.chance(1, 2):
            step = -step
        updated = min(field["max"], max(field["min"], child[name] + step))
        if updated == child[name]:
            updated = min(field["max"], max(field["min"], child[name] - step))
        changed |= updated != child[name]
        child[name] = updated
    if not changed and mutable:
        field = mutable[rng.randbelow(len(mutable))]
        name = field["name"]
        child[name] += 1 if child[name] < field["max"] else -1
    return child


def crossover(left, right, schema, rng):
    return {
        field["name"]: (left if rng.chance(1, 2) else right)[field["name"]]
        for field in schema
    }


def fitness(trials):
    if not trials:
        raise ValueError("fitness requires at least one trial")
    # The mean best_exact middle term grades partial success: on targets where
    # only some seeds reach a witness, worst-case alone is flat and gives
    # selection nothing to climb.
    return (
        max(trial["best_exact"] for trial in trials),
        sum(trial["best_exact"] for trial in trials) / len(trials),
        sum(trial["first_round_at_best"] for trial in trials) / len(trials),
    )


def policy_key(policy, schema):
    return tuple(policy[field["name"]] for field in schema)


def candidate_key(candidate, schema):
    return fitness(candidate["trials"]), policy_key(candidate["policy"], schema)


def tournament(population, schema, rng):
    size = min(3, len(population))
    choices = [population[rng.randbelow(len(population))] for _ in range(size)]
    return min(choices, key=lambda item: candidate_key(item, schema))["policy"]


def breed(population, schema, rng):
    count = len(population)
    elite = min(population, key=lambda item: candidate_key(item, schema))["policy"]
    next_population = [{"policy": dict(elite), "trials": []}]
    while len(next_population) < count:
        parent = tournament(population, schema, rng)
        if count > 1 and rng.chance(1, 2):
            parent = crossover(parent, tournament(population, schema, rng), schema, rng)
        next_population.append({"policy": mutate(parent, schema, rng), "trials": []})
    return next_population


def initial_population(count, schema, rng):
    baseline = default_policy(schema)
    result = [{"policy": baseline, "trials": []}]
    while len(result) < count:
        result.append({"policy": mutate(baseline, schema, rng), "trials": []})
    return result


def write_policy(path, policy, schema):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as stream:
        for field in schema:
            stream.write(f'{field["name"]} {policy[field["name"]]}\n')
        stream.flush()
        os.fsync(stream.fileno())


def atomic_save_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as stream:
            json.dump(data, stream, sort_keys=True, separators=(",", ":"))
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
        # Directory fsync is skipped: atomic visibility is required, but power-loss durability is
        # outside this campaign checkpoint's contract.
    except BaseException:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise


def load_json(path):
    with path.open(encoding="utf-8") as stream:
        return json.load(stream)


def parse_trial(stdout):
    lines = [item.strip() for item in stdout.splitlines() if item.strip()]
    trial_lines = [item for item in lines if item.startswith("TRIAL ")]
    if len(trial_lines) != 1:
        raise ValueError(f"expected one TRIAL line, got: {stdout!r}")
    raw = trial_lines[0]
    values = {}
    for part in raw.split()[1:]:
        if "=" in part:
            key, value = part.split("=", 1)
            values[key] = value
    try:
        best = int(values["best_exact"])
        first = int(values["first_round_at_best"])
    except (KeyError, ValueError) as error:
        raise ValueError(f"malformed TRIAL line: {raw}") from error
    return {"line": raw, "best_exact": best, "first_round_at_best": first}


def failed_trial(message):
    return {
        "line": "",
        "best_exact": FAILED_FITNESS,
        "first_round_at_best": FAILED_FITNESS,
        "failed": True,
        "error": message,
    }


def kill_process_group(pid):
    try:
        os.killpg(pid, signal.SIGKILL)
    except ProcessLookupError:
        pass


def run_trial(config, policy, schema, seed, out_dir):
    fd, name = tempfile.mkstemp(prefix="evolve-policy-", suffix=".policy", dir=out_dir)
    os.close(fd)
    policy_path = Path(name)
    pid_fd, pid_name = tempfile.mkstemp(prefix="evolve-trial-pid-", dir=out_dir)
    os.close(pid_fd)
    pid_path = Path(pid_name)
    try:
        write_policy(policy_path, policy, schema)
        farm_command = [
            config["farm"], str(config["target"][0]), str(config["target"][1]),
            "--trial", "--chains", str(config["chains"]), "--iters-per-round",
            str(config["iters"]), "--max-rounds", str(config["rounds"]),
            "--rng-seed", str(seed), "--policy", str(policy_path),
        ]
        launcher = (
            "import os,sys; "
            "open(sys.argv[1], 'w').write(str(os.getpid())); "
            "os.execv(sys.argv[2], sys.argv[2:])"
        )
        command = [sys.executable, "-c", launcher, str(pid_path), *farm_command]
        # The parent owns Ctrl-C so the active farm trial can finish before state is saved.
        try:
            result = subprocess.run(
                command, text=True, capture_output=True, check=False, start_new_session=True,
                timeout=config["trial_timeout"],
            )
        except subprocess.TimeoutExpired:
            try:
                pid = int(pid_path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                pid = None
            if pid is not None:
                kill_process_group(pid)
            return failed_trial(f'timed out after {config["trial_timeout"]} seconds')
        if result.returncode != 0:
            return failed_trial(
                f"trial exited with status {result.returncode}: {result.stderr.strip()}"
            )
        try:
            return parse_trial(result.stdout)
        except ValueError as error:
            return failed_trial(str(error))
    finally:
        for temporary in (policy_path, pid_path):
            try:
                temporary.unlink()
            except FileNotFoundError:
                pass


def make_config(args):
    return {
        "farm": str(Path(args.farm).resolve()),
        "target": list(args.target),
        "chains": args.chains,
        "iters": args.iters,
        "rounds": args.rounds,
        "population": args.population,
        "generations": args.generations,
        "eval_seeds": args.eval_seeds,
        "trial_timeout": args.trial_timeout,
        "seed": args.seed,
        "out_dir": str(Path(args.out_dir).resolve()),
    }


def new_state(config, schema):
    rng = Rng(config["seed"])
    return {
        "version": STATE_VERSION,
        "config": config,
        "schema": schema,
        "generation": 0,
        "population": initial_population(config["population"], schema, rng),
        "rng_state": rng.state,
        "best": None,
    }


def validate_state(state, config, schema):
    if state.get("version") != STATE_VERSION:
        raise ValueError("state file version is incompatible")
    if state.get("config") != config:
        raise ValueError("resume arguments do not match the state file")
    if state.get("schema") != schema:
        raise ValueError("farm policy schema changed since the state was saved")


def append_trial_log(path, generation, candidate, seed, policy, trial):
    record = {
        "generation": generation + 1,
        "candidate": candidate + 1,
        "seed": seed,
        "policy": policy,
        **trial,
    }
    with path.open("a", encoding="utf-8") as stream:
        stream.write(json.dumps(record, sort_keys=True) + "\n")
        stream.flush()
        os.fsync(stream.fileno())


def update_best(state, schema):
    generation_best = min(state["population"], key=lambda item: candidate_key(item, schema))
    candidate = {
        "policy": dict(generation_best["policy"]),
        "fitness": list(fitness(generation_best["trials"])),
    }
    current = state["best"]
    if current is None or (tuple(candidate["fitness"]), policy_key(candidate["policy"], schema)) < (
        tuple(current["fitness"]), policy_key(current["policy"], schema)
    ):
        state["best"] = candidate
    return generation_best


def print_summary(state, generation_best, config):
    worst, exact_mean, first_mean = fitness(generation_best["trials"])
    run_worst, run_exact_mean, run_first_mean = state["best"]["fitness"]
    print(
        f'GENERATION generation={state["generation"] + 1}/{config["generations"]} '
        f"best_exact={worst} mean_exact={exact_mean:.3f} mean_first_round={first_mean:.3f} "
        f"run_best_exact={run_worst} run_mean_exact={run_exact_mean:.3f} "
        f"run_mean_first_round={run_first_mean:.3f}",
        flush=True,
    )


def handle_sigint(_signal_number, _frame):
    global stop_requested
    stop_requested = True


def save_progress(state_path, state, rng):
    state["rng_state"] = rng.state
    atomic_save_json(state_path, state)


def evaluate_candidate(
    state, candidate_index, config, schema, out_dir, log_path, state_path, rng
):
    candidate = state["population"][candidate_index]
    if any(trial.get("failed", False) for trial in candidate["trials"]):
        return True
    while len(candidate["trials"]) < config["eval_seeds"]:
        if stop_requested:
            save_progress(state_path, state, rng)
            return False
        seed = len(candidate["trials"]) + 1
        trial = run_trial(config, candidate["policy"], schema, seed, out_dir)
        candidate["trials"].append(trial)
        append_trial_log(
            log_path, state["generation"], candidate_index, seed, candidate["policy"], trial
        )
        save_progress(state_path, state, rng)
        if stop_requested:
            return False
        if trial.get("failed", False):
            return True
    return True


def run_evolution(args):
    global stop_requested
    stop_requested = False
    config = make_config(args)
    schema = get_schema(config["farm"])
    state_path = Path(args.state).resolve()
    out_dir = Path(config["out_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)
    if args.resume:
        state = load_json(state_path)
        validate_state(state, config, schema)
    else:
        if state_path.exists():
            raise ValueError(f"state file already exists: {state_path}; use --resume")
        state = new_state(config, schema)
        atomic_save_json(state_path, state)
    rng = Rng(state["rng_state"])
    log_path = out_dir / "trials.jsonl"
    best_path = out_dir / "best.policy"
    old_handler = signal.signal(signal.SIGINT, handle_sigint)
    try:
        while state["generation"] < config["generations"]:
            for candidate_index in range(len(state["population"])):
                if not evaluate_candidate(
                    state, candidate_index, config, schema, out_dir, log_path, state_path, rng
                ):
                    return 130
            generation_best = update_best(state, schema)
            write_policy(best_path, state["best"]["policy"], schema)
            print_summary(state, generation_best, config)
            state["generation"] += 1
            if state["generation"] < config["generations"]:
                state["population"] = breed(state["population"], schema, rng)
            save_progress(state_path, state, rng)
        return 0
    finally:
        signal.signal(signal.SIGINT, old_handler)


def stub_source():
    return textwrap.dedent(
        """\
        #!/usr/bin/env python3
        import os
        from pathlib import Path
        import sys
        import time

        if sys.argv[1:] == ["--policy-schema"]:
            print("x 5 0 10")
            print("y -2 -10 10")
            print("z 3 1 5")
            raise SystemExit(0)
        args = sys.argv[1:]
        policy_path = Path(args[args.index("--policy") + 1])
        seed = int(args[args.index("--rng-seed") + 1])
        rounds = int(args[args.index("--max-rounds") + 1])
        iters = int(args[args.index("--iters-per-round") + 1])
        chains = int(args[args.index("--chains") + 1])
        policy = {}
        for line in policy_path.read_text().splitlines():
            key, value = line.split()
            policy[key] = int(value)
        time.sleep(float(os.environ.get("STUB_DELAY", "0")))
        best = abs(policy["x"] - seed % 11) + abs(policy["y"] + seed % 5) + policy["z"]
        first = 1 + (policy["x"] * 3 + policy["z"] + seed) % rounds
        digest = (policy["x"] * 101 + policy["y"] * 17 + policy["z"]) & ((1 << 64) - 1)
        print(f"TRIAL target=(3,8,27) policy_hash={digest:016x} chains={chains} "
              f"seed={seed} rounds={rounds} iters={iters} best_exact={best} "
              f"first_round_at_best={first} elapsed=0.001 claims=0")
        """
    )


def wait_for_path(path, timeout):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        if path.exists():
            return True
        time.sleep(0.01)
    return False


def run_selftest():
    schema_text = "x 5 0 10\ny -2 -10 10\nz 3 1 5\n"
    schema = parse_schema(schema_text)
    rng = Rng(123)
    policy = default_policy(schema)
    for _ in range(1000):
        policy = mutate(policy, schema, rng)
        assert all(field["min"] <= policy[field["name"]] <= field["max"] for field in schema)
    assert fitness([{"best_exact": 4, "first_round_at_best": 9}]) < fitness(
        [{"best_exact": 5, "first_round_at_best": 1}]
    )
    assert fitness([{"best_exact": 4, "first_round_at_best": 2}]) < fitness(
        [{"best_exact": 4, "first_round_at_best": 3}]
    )
    assert fitness([
        {"best_exact": 2, "first_round_at_best": 100},
        {"best_exact": 10, "first_round_at_best": 1},
    ]) == (10, 6.0, 50.5)
    assert fitness([
        {"best_exact": 6, "first_round_at_best": 1},
        {"best_exact": 7, "first_round_at_best": 1},
    ]) < fitness([
        {"best_exact": 7, "first_round_at_best": 1},
        {"best_exact": 7, "first_round_at_best": 1},
    ])
    with tempfile.TemporaryDirectory(prefix="evolve-selftest-") as directory:
        root = Path(directory)
        stub = root / "stub-farm.py"
        stub.write_text(stub_source(), encoding="utf-8")
        stub.chmod(0o755)
        assert get_schema(str(stub)) == schema
        roundtrip = root / "roundtrip.json"
        sample = {"nested": [1, {"value": "ok"}]}
        atomic_save_json(roundtrip, sample)
        assert load_json(roundtrip) == sample
        timeout_output = root / "timeout"
        timeout_output.mkdir()
        timeout_config = {
            "farm": str(stub), "target": [8, 27], "chains": 2, "iters": 1,
            "rounds": 3, "trial_timeout": 0.05,
        }
        previous_delay = os.environ.get("STUB_DELAY")
        os.environ["STUB_DELAY"] = "0.25"
        timed_out = run_trial(timeout_config, default_policy(schema), schema, 1, timeout_output)
        if previous_delay is None:
            del os.environ["STUB_DELAY"]
        else:
            os.environ["STUB_DELAY"] = previous_delay
        assert timed_out["failed"] and timed_out["best_exact"] == FAILED_FITNESS
        state = root / "state.json"
        output = root / "campaign"
        command = [
            sys.executable, str(Path(__file__).resolve()), "--farm", str(stub),
            "--target", "8", "27", "--chains", "2", "--iters", "1",
            "--rounds", "3", "--population", "3", "--generations", "2",
            "--eval-seeds", "2", "--state", str(state), "--out-dir", str(output),
            "--trial-timeout", "2", "--seed", str(DEFAULT_DRIVER_SEED),
        ]
        environment = dict(os.environ)
        environment["STUB_DELAY"] = "0.35"
        process = subprocess.Popen(
            command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=environment
        )
        if not wait_for_path(state, 5):
            process.kill()
            raise AssertionError("SIGINT test did not create initial state")
        time.sleep(0.1)
        os.kill(process.pid, signal.SIGINT)
        stdout, stderr = process.communicate(timeout=10)
        assert process.returncode == 130, (stdout, stderr)
        interrupted = load_json(state)
        assert interrupted["generation"] < 2
        assert sum(len(item["trials"]) for item in interrupted["population"]) == 1
        environment["STUB_DELAY"] = "0"
        resumed = subprocess.run(
            command + ["--resume"], text=True, capture_output=True, env=environment, check=False
        )
        assert resumed.returncode == 0, resumed.stderr
        completed = load_json(state)
        assert completed["generation"] == 2
        default_trials = [
            {"best_exact": 8, "first_round_at_best": 2},
            {"best_exact": 6, "first_round_at_best": 3},
        ]
        assert tuple(completed["best"]["fitness"]) <= fitness(default_trials)
        assert (output / "best.policy").exists()
        assert len((output / "trials.jsonl").read_text().splitlines()) == 12
    print("selftest: schema, mutation bounds, worst-case fitness, timeout, resume, and SIGINT passed")
    return 0


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--farm")
    parser.add_argument("--target", nargs=2, type=positive, metavar=("T", "N"))
    parser.add_argument("--chains", type=positive)
    parser.add_argument("--iters", type=positive)
    parser.add_argument("--rounds", type=positive)
    parser.add_argument("--population", type=positive)
    parser.add_argument("--generations", type=positive)
    parser.add_argument("--eval-seeds", type=positive, dest="eval_seeds")
    parser.add_argument("--trial-timeout", type=positive_float, default=600.0)
    parser.add_argument("--seed", type=int, default=DEFAULT_DRIVER_SEED)
    parser.add_argument("--state")
    parser.add_argument("--out-dir", dest="out_dir")
    parser.add_argument("--resume", action="store_true")
    return parser


def validate_args(parser, args):
    if args.selftest:
        return
    required = [
        "farm", "target", "chains", "iters", "rounds", "population", "generations",
        "eval_seeds", "state", "out_dir",
    ]
    missing = [f"--{name.replace('_', '-')}" for name in required if getattr(args, name) is None]
    if missing:
        parser.error("the following arguments are required: " + ", ".join(missing))


def main():
    parser = build_parser()
    args = parser.parse_args()
    validate_args(parser, args)
    try:
        return run_selftest() if args.selftest else run_evolution(args)
    except (OSError, RuntimeError, ValueError) as error:
        print(f"evolve.py: error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
