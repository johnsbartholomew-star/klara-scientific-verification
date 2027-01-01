"""Check witnesses by direct evaluation. No optimizers or floating point."""

from fractions import Fraction
from itertools import combinations, permutations

from .core import CheckError, array, digest, fields, identifier, problem_pin, rational, require


def _distribution(items, *, positive):
    values = [rational(x) for x in items]
    if not all(x > 0 if positive else x >= 0 for x in values) or sum(values) != 1:
        raise CheckError("mass", "Weights must form a probability distribution", "rejected")
    return values


def _coverage(problem, cert):
    fields(problem, "choices", "sites")
    fields(cert, "problem_sha256", "value", "mix", "dual")
    names = [identifier(x) for x in array(problem["choices"])]
    universe, n = set(names), len(names)
    if not 2 <= n <= 7:
        raise CheckError("choice_limit", "Exhaustive analysis supports 2 to 7 choices", "unsupported")
    require(len(universe) == n, "choices", "Repeated choice")
    sites = []
    for site in array(problem["sites"]):
        fields(site, "covers", "weight")
        labels = [identifier(x) for x in array(site["covers"])]
        weight = site["weight"]
        require(type(weight) is int and 0 < weight < 10**12, "weight", "Expected positive integer weight")
        require(labels and set(labels) <= universe and len(set(labels)) == len(labels),
                "site", "Each site needs distinct known choices")
        sites.append((frozenset(labels), weight))
    require(1 <= len(sites) <= 128, "sites", "Expected 1 to 128 weighted sites")
    mix = array(cert["mix"])
    require(1 <= len(mix) <= 32, "mix", "Expected 1 to 32 orders")
    for item in mix:
        fields(item, "order", "mass")
        order = array(item["order"], n)
        require({identifier(v) for v in order} == universe, "permutation", "Order must be a permutation")
    probabilities = _distribution((item["mass"] for item in mix), positive=True)
    dual = _distribution(array(cert["dual"], n), positive=False)
    target = rational(cert["value"])

    # Compute per-horizon optima independently of the proposed orders.
    scores, best = {}, []
    for size in range(1, n + 1):
        for subset in combinations(names, size):
            sel = frozenset(subset)
            scores[sel] = sum(w for labels, w in sites if labels & sel)
        best.append(max(v for k, v in scores.items() if len(k) == size))

    def row(order):
        return [Fraction(scores[frozenset(order[:k])], peak)
                for k, peak in enumerate(best, 1)]

    expected = [Fraction(0)] * n
    for p, item in zip(probabilities, mix):
        for k, value in enumerate(row(item["order"])):
            expected[k] += p * value
    lower = min(expected)
    if lower < target:
        raise CheckError("lower_bound", "Mixture falls below the claim", "rejected",
                         horizon=expected.index(lower) + 1, achieved=str(lower), claim=str(target))

    # A dual distribution must cap every deterministic order, including
    # those outside the mixture. Linearity then caps every mixture.
    pure, upper, checked = Fraction(0), Fraction(0), 0
    for order in permutations(names):
        ratios = row(order)
        score = sum(a * b for a, b in zip(ratios, dual))
        if score > target:
            raise CheckError("upper_bound", "Order beats the proposed dual bound", "rejected",
                             order=list(order), achieved=str(score), claim=str(target))
        pure, upper = max(pure, min(ratios)), max(upper, score)
        checked += 1
    return dict(value=str(target), best=best, expected=list(map(str, expected)),
                lower=str(lower), upper=str(upper), best_pure=str(pure), orders_checked=checked)


def _infeasible(problem, cert):
    """Nonnegative combination of <= and < rows over unrestricted real variables."""
    fields(problem, "variables", "rows")
    fields(cert, "problem_sha256", "multipliers")
    names = [identifier(x) for x in array(problem["variables"])]
    rows = array(problem["rows"])
    require(1 <= len(names) <= 32 and len(set(names)) == len(names),
            "variables", "Expected 1 to 32 distinct variables")
    require(1 <= len(rows) <= 64, "rows", "Expected 1 to 64 rows")
    weights = [rational(v) for v in array(cert["multipliers"], len(rows))]
    if any(w < 0 for w in weights) or not any(weights):
        raise CheckError("multiplier", "Require nonnegative weights with a positive entry", "rejected")
    lhs = [Fraction(0)] * len(names)
    rhs, strict = Fraction(0), False
    for weight, row in zip(weights, rows):
        fields(row, "a", "op", "b")
        require(row["op"] in ("<", "<="), "operator", "Allowed inequalities are < and <=")
        for j, coefficient in enumerate(array(row["a"], len(names))):
            lhs[j] += weight * rational(coefficient)
        rhs += weight * rational(row["b"])
        strict |= row["op"] == "<" and weight > 0
    if any(lhs):
        raise CheckError("residual", "Variable coefficients do not cancel", "rejected",
                         residual=list(map(str, lhs)))
    if rhs > 0 or (rhs == 0 and not strict):
        raise CheckError("no_contradiction", "The sum gives no contradiction", "rejected",
                         right=str(rhs), strict=strict)
    return dict(rows_checked=len(rows), right=str(rhs), strict=strict,
                contradiction=f"0 {'<' if strict else '<='} {rhs}")


def verify(packet, *, expect=None):
    """Return a scoped verdict. Raise CheckError for all defined non-pass outcomes."""
    fields(packet, "kind", "problem", "certificate")
    kind, problem, cert = packet["kind"], packet["problem"], packet["certificate"]
    require(kind in ("coverage-v1", "infeasible-v1"), "kind", "Unknown certificate kind")
    require(type(problem) is dict and type(cert) is dict, "shape", "Expected two objects")
    pin = problem_pin(kind, problem)
    if pin != cert.get("problem_sha256") or (expect is not None and pin != expect):
        raise CheckError("problem_pin", "Problem differs from the pinned input", "rejected")
    details = (_coverage if kind == "coverage-v1" else _infeasible)(problem, cert)
    return dict(status="verified", kind=kind, problem_sha256=pin, packet_sha256=digest(packet),
                **details)
