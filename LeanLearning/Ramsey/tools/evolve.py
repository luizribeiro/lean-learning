#!/usr/bin/env python3
"""Stage 1: policy schema and evolutionary operators."""

import sys


RNG_MASK = (1 << 64) - 1
DEFAULT_DRIVER_SEED = 0x6A09E667F3BCC909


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
    assert fitness([{"best_exact": 4, "first_round_at_best": 2}]) < fitness(
        [{"best_exact": 4, "first_round_at_best": 3}]
    )
    print("selftest: stage 1 schema, RNG, operators, bounds, and fitness passed")
    return 0


if __name__ == "__main__":
    if sys.argv[1:] != ["--selftest"]:
        raise SystemExit("usage: evolve-6b2-s1.py --selftest")
    raise SystemExit(run_selftest())
