# Checking the mathematics

[Overview](../README.md) · [Data formats](formats.md) · [Checks and measurements](report.md)

## 1. Three sensors and an unknown stop

A covers sites 1–6. B covers 1–3 and 7. C covers 4–6 and 8. An order is chosen before the stopping point is known. A site counts once, even if two active sensors see it. At stop k the score is the number of covered sites divided by the largest number achievable by **any** k sensors. Here the denominators are 6, 8 and 8.

| Order | One sensor | Two sensors | All three | Worst stop |
| --- | ---: | ---: | ---: | ---: |
| ABC, ACB | 1 | 7/8 | 1 | 7/8 |
| BAC, CAB | 2/3 | 7/8 | 1 | 2/3 |
| BCA, CBA | 2/3 | 1 | 1 | 2/3 |

The first row has the best fixed guarantee of 7/8. Suppose instead that we draw ABC with probability 8/11 and BCA with probability 3/11.

- After one sensor the expected ratio is (8/11) × 1 + (3/11) × (2/3) = 10/11.
- After two it is (8/11) × (7/8) + (3/11) × 1 = 10/11.
- After three it is 1.

This proves **achievability**. To show **optimality**, take 3/11 of the first column plus 8/11 of the second. Each row scores at most 10/11 on that weighted average. An average of rows also scores at most 10/11. If a mixture beat 10/11 at both stops, the same weighted average would exceed 10/11, a contradiction.

The claim concerns the minimum across stops of expected coverage ratios. It assumes that the stop is independent of the sampled order. If an observer can choose the worst stop after seeing the order, randomizing gives no advantage in this example. Each realized order has a worst stop of at most 7/8.

### What the code checks

The [packet](../klara_verify/examples/sensors.json) combines sites with identical visibility into four weighted groups. The verifier calculates all subset optima from those groups. It checks the proposed mixture at every stop and separately evaluates the supplied stop weights against **all** permutations. Even an order absent from the mixture can refute an upper witness. Equality of the two bounds proves the proposed value for that instance. The only rounding is in the browser's percentage display.

The file and the implementation can share mistakes. A separate test uses eight-bit masks, counts the covered bits, and scans pairs of orders and stop weights in increments of 1/11. Finding equal lower and upper values in this small search is enough here because each upper witness covers the full set of orders. This second calculation was written by the same producer.

## 2. When strictness matters

The [other packet](../klara_verify/examples/inequalities.json) asks whether x + y ≤ 1, x ≥ 1/2 and y > 1/2 can hold simultaneously. Write the last two as −x ≤ −1/2 and −y < −1/2. Adding all three rows gives 0 < 0, a contradiction. Change the last sign to ≤ and x = y = 1/2 is a solution.

For a general packet the verifier takes a nonnegative linear combination of the rows. A strict row contributes strictness only if its multiplier is positive. Every variable coefficient must cancel. A negative right side proves a contradiction. A zero right side suffices only for a strict sum. A failed combination leaves feasibility undecided.

## 3. What would catch a bad checker?

The [control harness](../klara_verify/faults.py) checks the baseline first. Each trial starts from the original JSON tree, replaces one declared path and sends it through the checker. One path may replace an entire list. The seed selects positions within targeted controls. The report records each actual replacement, so reviewers can inspect it without trusting a count.

| Intended edit | Observed behavior | Classification |
| --- | --- | --- |
| Invalid | Expected rejection code | `detected` |
| Invalid | Accepted | `escape` |
| Valid | Accepted | `retained` |
| Invalid | Wrong rejection code | `unexpected` |
| Valid | Rejected | `unexpected` |

Any escape or unexpected outcome fails the campaign. A checker crash interrupts the campaign. A valid input rejected at baseline cannot earn credit. Counts cover the generated controls only. In particular, catching a stale problem pin says nothing about checking the mathematics behind a freshly pinned problem.

## 4. Which arguments survive?

In the [example graph](../klara_verify/examples/map.json), the lower bound depends on site counts and either the mixture calculation or an enumeration table. The upper bound needs site counts and the upper witness. The optimum needs both bounds.

Withdrawing `mix` changes the lower bound's support route. Withdrawing `table` as well leaves `lower` and `optimum` needing review. The upper bound still has support. Each route requires all its premises. Any complete route can establish a node. Starting with available, nonwithdrawn givens, the mapper activates conclusions until no more can enter. A cycle without a grounded entry cannot activate itself.

The graph is supplied by the reviewer. A supported node only means the declared prerequisites are available. The mapper cannot detect missing scientific assumptions or certify whether two sources are independent.
