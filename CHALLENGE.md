# Challenge the result

The most useful report is a small example that someone else can check by hand. Start from a copy of a [bundled packet](klara_verify/examples/). Use invented, shareable data only. Keep the expected result and why you expect it separate from the program's answer.

## Three checks to try

1. **An overstated guarantee.** In the sensor packet, replace `"10/11"` with `"91/100"`. Leave the problem digest alone. The mixture achieves only 10/11 at the first two stops. Expect exit 1 and `lower_bound`. Try `"90/100"` instead. The weighted upper witness now fails.
2. **An equality that matters.** In the inequality problem, change the last `"<"` to `"<="`. The old digest should fail. As a separate new problem, compute its pin and put that digest into a copy of the certificate. Now the check should report `no_contradiction`. The assignment x = y = 1/2 witnesses consistency.
3. **An alternate argument.** Remove `mix` from the map using `--without mix`. Check that the lower bound remains supported. Also withdraw `table` and check that both `lower` and `optimum` move to review. Try a loop with no supporting premise.

## What would change our assessment?

A verified certificate with a hand-checkable counterexample, a missed planted edit, a false rejection of an equivalent certificate, or a route sustained solely by circular support would each warrant investigation. Identify the smallest input and state which assumption is in dispute. Changes to the problem or the stopping rule can legitimately change a result.

## Report form

- Suite version or commit and Python version
- Minimal JSON input and expected problem digest, if fixed in advance
- Mathematical expectation and an argument independent of the checker
- Exact command, exit status and complete JSON output
- For controls, the seed, changed path, original and replacement values
- Which conclusion should change, and how another reviewer could confirm it

Keep the original failed receipt. Record any correction with its own new receipt. A reproduction by the author and an independent check should be reported separately. Leave out private material, credentials and executable attachments.
