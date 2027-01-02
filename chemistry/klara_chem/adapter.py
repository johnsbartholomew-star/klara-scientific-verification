"""Connect chemistry checkers to klara-verify's fault injection without changing that suite.

A checker takes a JSON packet and returns (codes, measurements). No codes means every check held.
A code starting with "unverified_" says a check could not be completed. Codes are joined, so a
control must name every check that should notice it, not just the first.
"""
from klara_verify.core import CheckError
from klara_verify.faults import Control, exercise

from .receipts import digest

OPEN = "unverified_"


def state(codes):
    if any(not c.startswith(OPEN) for c in codes):
        return "fail"
    return "unverified" if codes else "pass"


def verdict(codes):
    codes = sorted(set(codes))
    if not codes:
        return dict(status="verified")
    unresolved = state(codes) == "unverified"
    return dict(status="unsupported" if unresolved else "invalid", code="+".join(codes),
                message="Could not be completed" if unresolved else "Check failed")


def campaign(packet, controls, checker):
    """Baseline must pass, every fault must be caught for the named reason, harmless edits kept."""
    codes, measured = checker(packet)
    base = dict(status=state(codes), codes=sorted(set(codes)), measured=measured, packet_sha256=digest(packet))
    if codes:
        return dict(status=base["status"], baseline=base, controls=None)
    names = [c.name for c in controls]
    if len(set(names)) != len(names) or not any(c.expected == "verified" for c in controls) \
            or all(c.expected == "verified" for c in controls):
        raise CheckError("controls", "Need uniquely named faults and at least one harmless edit")
    report = exercise(packet, controls, lambda p: verdict(checker(p)[0]))
    trials = [dict(name=t["name"], expected=t["expected"], observed=t["observed"], outcome=t["outcome"],
                   changed_packet_sha256=t["sha256"]) for t in report["trials"]]
    return dict(status="pass" if report["status"] == "passed" else "fail", baseline=base,
                controls=dict(counts=report["counts"], trials=trials))


__all__ = ["Control", "campaign", "state", "verdict"]
