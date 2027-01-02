# Klara Foundry · Scientific Verification Suite

Check a mathematical certificate, deliberately change it, and trace which conclusions depend on the evidence. The core tools run offline with Python 3.10+ and the standard library. An optional [chemistry and protein-structure add-on](chemistry/README.md) applies the same approach to molecules, small quantum calculations and structure files.

[Download the full suite](https://github.com/johnsbartholomew-star/klara-scientific-verification/releases/download/v0.1.1/Klara-Scientific-Verification-Suite-0.1.1.zip) · [Download the standalone lab](https://github.com/johnsbartholomew-star/klara-scientific-verification/releases/download/v0.1.1/index.html) · [Checksums](release/SHA256SUMS) · [MIT license](LICENSE)

**Can a randomized plan beat every fixed plan?** Pick an order for three sensors. Someone else determines how many you get to turn on, without seeing the sampled order. In this example the best fixed order guarantees **7/8** of the coverage possible at each stop. The right mixture guarantees **10/11 in expectation**. You can check both numbers by hand, try to break the certificate, and trace which conclusions depend on it.

[Walk through the math](docs/methods.md) · [Read the test report](docs/report.md) · [Challenge a result](CHALLENGE.md) · [Input formats](docs/formats.md)

![Three-sensor lab showing the two expected coverage ratios intersecting at 10/11](docs/lab.png)

## Try it in a minute

**[Download folder](release/)** · The ZIP contains the browser lab, Python source, installable wheel, examples, tests, receipts and reports. In the extracted folder, run `python3 tools/bundle.py` to verify all listed files against the bundled manifest. Compare the ZIP digest with the separately supplied digest before opening files from a new source.

**On a phone** — see the [certificate](docs/certificate-mobile.png), [planted error](docs/faults-mobile.png) and [withdrawn evidence](docs/map-mobile.png) at phone width. These are screenshots.

**In a browser** — download [index.html](index.html) and open the file in a browser that supports local JavaScript. No server, account or connection is needed. Move the slider one step left. At 7/11, the first stop reaches only 29/33. Save the rejected certificate and check it with the CLI. The page displays results precomputed by Python for the bundled examples.

**In a terminal** — from the extracted source folder, use Python 3.10 or newer. The core suite uses the standard library.

```sh
python3 -m klara_verify demo
python3 tools/reproduce.py --check
```

The first command prints the two verdicts, fault counts and effects of withdrawing evidence. The second recomputes the [full deterministic report](results/replay.json) and compares every byte. See [installation](docs/formats.md#installation) for the optional command-line executable.

## What you can do with your own data

| Tool | Input | Output |
| --- | --- | --- |
| [Certificate verifier](klara_verify/certificates.py) | A weighted coverage problem and matching lower and upper witnesses, or a linear inequality system and a contradiction witness | Exact fractions, a concrete failed check, or an explicit input limit |
| [Fault injection](klara_verify/faults.py) | A verified packet and a seed, or explicit edits and a Python checker | Every edit, expected and observed reason, missed faults, false rejections and reproducible digests |
| [Proof map](klara_verify/graph.py) | Premises and alternative derivations, plus any withdrawn nodes | Grounded support, routes that changed and conclusions that now need review |

```sh
python3 -m klara_verify verify klara_verify/examples/sensors.json
python3 -m klara_verify verify klara_verify/examples/inequalities.json
python3 -m klara_verify faults klara_verify/examples/sensors.json --seed 17 > controls.json
python3 -m klara_verify replay klara_verify/examples/sensors.json controls.json
python3 -m klara_verify map klara_verify/examples/map.json --without mix --without table
```

## What the checks established

On the two synthetic packets, seed 17, the checker caught **16 planted faults with zero escapes**, accepted **three equivalent edits**, and produced zero unexpected outcomes. With a deliberately permissive checker, all nine sensor faults escaped. The graph tests compare every one of the 128 withdrawal sets against a second calculation.

The [limits and timings](docs/report.md) matter. Only one of 256 weight settings verified with the original witnesses. Failure of a supplied argument can leave the actual optimum open. This version handles two mathematical certificate families and explicit support graphs. It does not read a paper, discover proofs, establish novelty or certify a research field.

## Chemistry and protein structures

The [add-on](chemistry/README.md) checks public molecule records, small quantum chemistry calculations and protein structure files. Then it plants faults, such as a mirror-image molecule or a broken peptide bond, and requires each one to be caught for the right reason. You can also [check a file of your own](chemistry/README.md#check-your-own-file). In its first [recorded run](chemistry/records/run-01/POST_TEST.md) it caught **58 of 58 planted faults** and accepted **21 of 21 harmless edits**.

Those faults were our own. When two other AI agents, Grok and a separate Claude, hid faults in files the lab had never seen, it caught **76 of 96** and [did not pass](chemistry/blind/round-01/RESULT.md). Molecule and energy checks held up. Protein checks caught only 13 of 32. Version 0.2.0 fixed what that showed. In a [second blind test](chemistry/blind/round-02/RESULT.md), with new files and new hidden faults, it caught **95 of 96** and passed. Version 0.2.1 then fixed two false alarms on untouched files.

These are software checks. They do not show experimental accuracy. The add-on uses third-party tools such as RDKit and PySCF, has its own setup, and is not part of the v0.1.1 download. Its README lists [what is ours and what is not](chemistry/README.md#what-is-ours-and-what-is-not).

## Reproduce the checks

```sh
python3 -m unittest discover -s tests -v
python3 tools/build_lab.py --check
python3 tools/reproduce.py --benchmark --repeat 5
```

Version 0.1.1 · [MIT license](LICENSE) · Tested by the authors. Independent review is welcome.
