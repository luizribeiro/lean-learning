#!/usr/bin/env python3
"""Stage 2: evolutionary operators plus trials and resumable state."""

import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import textwrap


STATE_VERSION = 1
RNG_MASK = (1 << 64) - 1
DEFAULT_DRIVER_SEED = 0x6A09E667F3BCC909
FAILED_FITNESS = (1 << 63) - 1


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
    result = subprocess.run([farm, "--policy-schema"], text=True, capture_output=True, check=False)
    if result.returncode != 0:
        raise RuntimeError(f"policy schema command failed: {result.stderr.strip()}")
    return parse_schema(result.stdout)


def default_policy(schema):
    return {field["name"]: field["default"] for field in schema}


def mutation_limit(field, value):
    span = field["max"] - field["min"]
    # Half the magnitude remains local; a tenth of the span caps steps on broad fields.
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
    return max(trial["best_exact"] for trial in trials), sum(
        trial["first_round_at_best"] for trial in trials
    ) / len(trials)


def write_policy(path, policy, schema):
    with path.open("w", encoding="utf-8") as stream:
        for field in schema:
            stream.write(f'{field["name"]} {policy[field["name"]]}\n')
        stream.flush()
        os.fsync(stream.fileno())


def parse_trial(stdout):
    lines = [line.strip() for line in stdout.splitlines() if line.strip()]
    trial_lines = [line for line in lines if line.startswith("TRIAL ")]
    if len(trial_lines) != 1:
        raise ValueError(f"expected one TRIAL line, got: {stdout!r}")
    raw = trial_lines[0]
    values = dict(part.split("=", 1) for part in raw.split()[1:] if "=" in part)
    return {
        "line": raw,
        "best_exact": int(values["best_exact"]),
        "first_round_at_best": int(values["first_round_at_best"]),
    }


def failed_trial(message):
    return {
        "line": "", "best_exact": FAILED_FITNESS,
        "first_round_at_best": FAILED_FITNESS, "failed": True, "error": message,
    }


def run_trial(config, policy, schema, seed, out_dir):
    fd, policy_name = tempfile.mkstemp(prefix="evolve-policy-", suffix=".policy", dir=out_dir)
    os.close(fd)
    fd, pid_name = tempfile.mkstemp(prefix="evolve-trial-pid-", dir=out_dir)
    os.close(fd)
    policy_path = Path(policy_name)
    pid_path = Path(pid_name)
    try:
        write_policy(policy_path, policy, schema)
        farm_command = [
            config["farm"], str(config["target"][0]), str(config["target"][1]), "--trial",
            "--chains", str(config["chains"]), "--iters-per-round", str(config["iters"]),
            "--max-rounds", str(config["rounds"]), "--rng-seed", str(seed),
            "--policy", str(policy_path),
        ]
        launcher = (
            "import os,sys; open(sys.argv[1], 'w').write(str(os.getpid())); "
            "os.execv(sys.argv[2], sys.argv[2:])"
        )
        try:
            result = subprocess.run(
                [sys.executable, "-c", launcher, str(pid_path), *farm_command], text=True,
                capture_output=True, check=False, start_new_session=True,
                timeout=config["trial_timeout"],
            )
        except subprocess.TimeoutExpired:
            try:
                pid = int(pid_path.read_text(encoding="utf-8"))
                os.killpg(pid, signal.SIGKILL)
            except (OSError, ValueError, ProcessLookupError):
                pass
            return failed_trial(f'timed out after {config["trial_timeout"]} seconds')
        if result.returncode != 0:
            return failed_trial(f"trial exited with status {result.returncode}")
        try:
            return parse_trial(result.stdout)
        except (KeyError, ValueError) as error:
            return failed_trial(str(error))
    finally:
        for path in (policy_path, pid_path):
            try:
                path.unlink()
            except FileNotFoundError:
                pass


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
        # Atomic visibility is required; power-loss durability of the directory is not.
    except BaseException:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise


def load_json(path):
    with path.open(encoding="utf-8") as stream:
        return json.load(stream)


def validate_state(state, config, schema):
    if state.get("version") != STATE_VERSION:
        raise ValueError("state file version is incompatible")
    if state.get("config") != config:
        raise ValueError("resume arguments do not match the state file")
    if state.get("schema") != schema:
        raise ValueError("farm policy schema changed since the state was saved")


def stub_source():
    return textwrap.dedent(
        """\
        #!/usr/bin/env python3
        import os
        from pathlib import Path
        import sys
        import time
        if sys.argv[1:] == ["--policy-schema"]:
            print("x 5 0 10\\ny -2 -10 10\\nz 3 1 5")
            raise SystemExit(0)
        args = sys.argv[1:]
        policy = dict(line.split() for line in Path(args[args.index("--policy") + 1]).read_text().splitlines())
        seed = int(args[args.index("--rng-seed") + 1])
        rounds = int(args[args.index("--max-rounds") + 1])
        time.sleep(float(os.environ.get("STUB_DELAY", "0")))
        best = abs(int(policy["x"]) - seed % 11) + int(policy["z"])
        print(f"TRIAL target=(3,8,27) best_exact={best} first_round_at_best={1 + seed % rounds}")
        """
    )


def run_selftest():
    schema = parse_schema("x 5 0 10\ny -2 -10 10\nz 3 1 5\n")
    rng = Rng(123)
    policy = default_policy(schema)
    for _ in range(1000):
        policy = mutate(policy, schema, rng)
        assert all(field["min"] <= policy[field["name"]] <= field["max"] for field in schema)
    other = mutate(default_policy(schema), schema, rng)
    crossed = crossover(default_policy(schema), other, schema, rng)
    assert all(crossed[field["name"]] in (field["default"], other[field["name"]])
               for field in schema)
    assert fitness([
        {"best_exact": 2, "first_round_at_best": 100},
        {"best_exact": 10, "first_round_at_best": 1},
    ]) == (10, 50.5)
    with tempfile.TemporaryDirectory(prefix="evolve-s2-selftest-") as directory:
        root = Path(directory)
        stub = root / "stub.py"
        stub.write_text(stub_source(), encoding="utf-8")
        stub.chmod(0o755)
        assert get_schema(str(stub)) == schema
        config = {
            "farm": str(stub), "target": [8, 27], "chains": 2, "iters": 1,
            "rounds": 3, "trial_timeout": 1.0,
        }
        trial = run_trial(config, default_policy(schema), schema, 1, root)
        assert not trial.get("failed", False)
        os.environ["STUB_DELAY"] = "0.2"
        config["trial_timeout"] = 0.05
        timed_out = run_trial(config, default_policy(schema), schema, 1, root)
        del os.environ["STUB_DELAY"]
        assert timed_out["failed"] and fitness([timed_out])[0] == FAILED_FITNESS
        state_path = root / "state.json"
        state = {"version": STATE_VERSION, "config": config, "schema": schema, "trial": trial}
        atomic_save_json(state_path, state)
        loaded = load_json(state_path)
        assert loaded == state
        validate_state(loaded, config, schema)
        try:
            validate_state(loaded, {**config, "rounds": 4}, schema)
        except ValueError:
            pass
        else:
            raise AssertionError("resume mismatch was accepted")
    print("selftest: stage 2 operators, trials, timeout, state, and resume validation passed")
    return 0


if __name__ == "__main__":
    if sys.argv[1:] != ["--selftest"]:
        raise SystemExit("usage: evolve-6b2-s2.py --selftest")
    raise SystemExit(run_selftest())
