# Verification report · 0.1.1

**Scope** — producer tests on invented data, on one arm64 Mac. The observations below are reproducible engineering checks. Independent review is pending.

Version 0.1.1 is the first public release. It adds the MIT license to the 0.1.0 review build, refreshes the downloads and repeats the checks. The mathematical algorithms, example data and expected results are unchanged. The timing sample below comes from the original review build.

## Results

| Check | Observation | Limit |
| --- | --- | --- |
| Three sensors | 6 orders, best fixed guarantee 7/8 and optimal randomized guarantee 10/11 | Expected ratio at an independent stop |
| Strict real inequalities | Three rows add to 0 < 0. Relaxing the strict row permits equality. | Supplied nonnegative combination only |
| Sensors, seed 17 | 9 detected, 0 escaped, 2 valid changes retained, 0 unexpected | Includes malformed inputs and pin mismatches |
| Inequalities, seed 17 | 7 detected, 0 escaped, 1 valid change retained, 0 unexpected | Finite controls, with no estimate of the detection rate on other faults |
| Deliberately permissive checker | All 9 invalid sensor controls escaped. The campaign failed as intended. | Checks that an escape remains visible |
| Blanket rejection after baseline | The campaign failed on unexpected outcomes | Checks that accepting valid changes matters |
| Dependencies | All 128 withdrawal sets agreed with another closure calculation. A separate 10,000-node chain lost 9,999 dependents when its first node was withdrawn. | Agreement concerns the supplied graph |

The [first development pass](../results/checks/initial-failure.txt) had one failure among 27 tests. In a Python-created case the problem and a proposed order shared a list. Editing the order changed the problem too, producing a pin error for a permutation control. Each edit now starts from a freshly decoded JSON tree. A regression test checks that the problem remains unchanged. Two additional tests cover receipt replay.

### Where does the certificate stop working?

The [stress grid](../tools/reproduce.py) varies four group weights independently from 1 through 4. Each new problem is deliberately re-pinned. The proposed mixture, claimed value and stop weights remain fixed. Order of tests matters.

| First outcome | Settings |
| --- | ---: |
| Mixture falls below 10/11 at a stop | 232 |
| Mixture clears the lower check but a full order defeats the proposed weighted upper bound | 23 |
| Both witnesses verify | 1 |
| Total | 256 |

The passing weights are (3, 3, 1, 1). A first failure leaves later checks unobserved. These counts measure the reach of one certificate. They do not establish which other instances could have the same optimum under different witnesses. Inspect all rows in [replay.json](../results/replay.json) or run `python3 tools/reproduce.py --sweep`.

## Reproduction

Python [3.10.4](../results/checks/final-3.10.4.log), [3.12.14](../results/checks/final-3.12.14.log) and [3.14.7](../results/checks/final-3.14.7.log) each passed 30 unit and integration tests on this machine. All reproduced the same stored report bytes and the same HTML. Cross-platform behavior remains untested.

- File SHA-256 of `results/replay.json` including its whitespace — `98d3a510fabe1e7b909cf1f43e31125f129c597a87d5bd3fbd45db2bdbf9a28a`
- SHA-256 of the canonical compact object — `3002f5d23ec279b9590803d26fa55d491a4d0321c05b146574c42135c5233964`

The [browser check](../tests/browser.cjs) used offline Chromium with viewports 320, 390, 768 and 1280 pixels wide. At each width it exercised all 12 slider settings, inspected 19 controls across two families, withdrew and restored premises, and checked four file downloads in Python. The saved 7/11 mixture failed the lower bound as predicted. Both campaign receipts and the impact report replayed exactly. [Browser log](../results/checks/browser-cli.txt). These viewport tests leave physical phone and Safari behavior unverified.

The lab is a standalone rendering of Python results. To rebuild it run `python3 tools/build_lab.py`. Add `--check` for a read-only comparison. For optional browser automation use `node tests/browser.cjs` with an existing Playwright and Chromium. `KLARA_CHROME` can identify the browser executable and `PYTHON` the interpreter.

## Package integrity

Two offline wheel builds in separate directories produced identical bytes with the recorded [build tools and timestamp](../results/build.json). The installed CLI and modules reproduced the same demo output as the source folder.

After comparing the outer ZIP digest to the value obtained from the publisher, extract the ZIP. From the extracted root, `python3 tools/bundle.py` verifies the files named by `SHA256SUMS`. Unlisted local files are ignored. Use `python3 tools/bundle.py --compare path/to/archive.zip` to check the ZIP inventory and all its bytes against that root. Use `--create path/to/new.zip` to recreate the archive with a fixed file order, timestamps and permissions. Different compression implementations can change ZIP bytes even when extracted files match.

## Timing sample

One warm-up followed by five sequential measurements per workload using Python 3.14.7 on Darwin arm64. [Raw nanosecond samples and result digests](../results/benchmark.json) are separate from deterministic output.

| Operation | Median wall time |
| --- | ---: |
| Three choices, including example load | 0.135 ms |
| Seven choices, 5,040 orders, including a copy of a prepared symmetric case | 55.676 ms |
| Sensor fault campaign, including baseline and controls | 0.985 ms |
| All 256 weight combinations | 12.639 ms |
| Complete deterministic replay workload | 17.773 ms |

`python3 tools/reproduce.py --benchmark --repeat 5` uses `perf_counter_ns` around each job. It includes in-job parsing, copying, checks and internal hashes. It excludes interpreter startup, preparation of the seven-choice packet, final report serialization, file comparison, terminal output and the digest used to cross-check each timed result. Each output matched its warm-up digest. Workloads differ in setup and content. No comparison against another product or prediction for another machine follows from these times.
