# Running and extending the suite

[Overview](../README.md) · [Math](methods.md) · [Reviewer challenge](../CHALLENGE.md)

## Installation

Use `python3 -m klara_verify` directly from the source root. Python 3.10 or newer is required. For a standalone command, use the supplied universal wheel inside a fresh environment. From the extracted folder on macOS or Linux, run

```sh
python3 -m venv .venv
.venv/bin/python -m pip install --no-index --no-deps release/klara_verify-0.1.1-py3-none-any.whl
.venv/bin/klara-verify demo
```

On Windows use the Python and executable paths under `.venv\Scripts`. The wheel contains the checker, its example JSON and the MIT license. The lab, tests and replay tools ship with the full folder. Building a new wheel locally requires an existing build environment with pip, setuptools 77.0.3+ and wheel. No network access is needed.

```sh
python3 -m pip wheel --no-index --no-deps --no-build-isolation --wheel-dir dist .
```

## JSON and input identity

Use a local UTF-8 JSON file up to 2,000,000 bytes. Use integers or quoted rational numbers like `"-7/12"`. Components are limited to 12 digits, with positive denominators. Decimal numbers, duplicate keys and extra fields are rejected. Identifiers have 1–48 ASCII characters. Start with a letter, then use letters, digits, dashes or underscores.

`pin` hashes just the object with keys `kind` and `problem`. Supply either a packet or those two fields. The command computes a digest without checking validity. The canonical representation in [core.py](../klara_verify/core.py) uses Python's sorted JSON object keys, ASCII escapes and compact separators. List order and the spelling of rational strings matter.

```sh
python3 -m klara_verify pin klara_verify/examples/sensors.json
python3 -m klara_verify verify klara_verify/examples/sensors.json --expect 47cda9807029cb13cab7bcf810d123453d0cd2fd33c498d164ea0aeabe52eac3
```

When authoring a new case, place the computed digest in `certificate.problem_sha256`. When reviewing a frozen case, get the expected problem digest from a trusted separate record. A person who changes a problem can replace its embedded digest too. For a fixed claim or a specific proof, check the entire packet digest separately. A digest establishes content identity only. It gives no guarantee about authorship or mathematical relevance.

## Certificate packets

Every packet has exactly `kind`, `problem` and `certificate`. Start with one of the complete examples below.

### [coverage-v1](../klara_verify/examples/sensors.json)

- `problem.choices` lists 2–7 distinct identifiers. `problem.sites` contains 1–128 groups. Each has a positive integer `weight` and a nonempty `covers` list of distinct choices that can see the group.
- `certificate` holds `problem_sha256`, a rational `value`, a `mix` of 1–32 records each containing an entire permutation in `order` and a positive `mass`, and a `dual` list with one nonnegative weight per stopping point, starting at one.
- The mixture masses and the stop weights must each sum to one. The verifier checks all orders and all nonempty subsets, so the factorial cost limits the number of choices.

### [infeasible-v1](../klara_verify/examples/inequalities.json)

- `problem.variables` lists 1–32 distinct names of unrestricted real variables. `problem.rows` contains 1–64 rows. Each row has a coefficient vector `a` in variable order, `op` equal to `"<"` or `"<="` and a right side `b`.
- `certificate` holds `problem_sha256` and `multipliers`. Supply a nonnegative rational for each row, including a zero for any unused row. At least one multiplier must be positive. No bounds are implicit.

## [map-v1](../klara_verify/examples/map.json)

`kind` is `"map-v1"`. Put 1–10,000 entries in `nodes` with at most 80,000 prerequisite occurrences. Every entry has an `id`, printable `label` of 1–160 characters and exactly one of `given` (boolean) or `routes` (a nonempty list of nonempty lists of prerequisite IDs). References may point forward. Duplicate node IDs, repeated IDs within a single route and unknown IDs are invalid.

Repeat `--without ID` to remove any nodes. `unsupported` lists currently unsupported nodes excluding explicitly withdrawn nodes. `review` lists new losses relative to the baseline, also excluding direct withdrawals. `witness` lists one chosen route per supported conclusion. `rerouted` reports chosen routes that changed. Input ordering can affect the chosen witness when multiple routes work.

## Custom controls and replay

```python
from klara_verify import exercise, load
from klara_verify.faults import Control

packet = load("klara_verify/examples/sensors.json")
report = exercise(packet, [
    Control("Overclaim", ("certificate", "value"), "91/100", "lower_bound"),
    Control("Same number", ("certificate", "value"), "20/22", "verified"),
])
print(report["counts"])
```

Paths are tuples of keys and zero-based indices. Use an existing path. A control must change the packet. For other verification code, pass a trusted local callable as `checker=`. It receives a JSON-compatible object and returns a dictionary with `status` set to `verified` or a rejection with a `code`. It can also raise `CheckError`. Ordinary exceptions propagate. The CLI never loads code from JSON.

Built-in `faults` takes an unsigned 32-bit seed, default 17. `replay INPUT RECEIPT` recomputes a built-in fault campaign or map using the recorded seed or withdrawals. It compares the entire canonical report, including the data digest. It does not run custom checkers. Confirm any predeclared seed, map and withdrawals separately. For the browser downloads, pair each campaign with its bundled certificate and the impact report with `map.json`. Run `verify` directly on a saved sensor packet.

## Exit codes and limits

| Code | Meaning |
| --- | --- |
| 0 | Completed verification, analysis, comparison, digest calculation or passing campaign. Inspect the specific status. |
| 1 | Rejected witness or pin, failed campaign or mismatched receipt |
| 2 | Malformed, unsupported or unreadable input, or incorrect CLI usage |

Treat other exits and missing reports as unresolved. An analyzed graph can contain unsupported claims. No step validates natural language or isolates arbitrary Python programs. Use ordinary local data files and review any custom code before running it.
