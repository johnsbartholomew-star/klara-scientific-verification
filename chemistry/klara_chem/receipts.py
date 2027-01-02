"""Canonical JSON, file identity and three-state receipts. Standard library only."""
import hashlib
import json
import math
from pathlib import Path, PurePosixPath

STATES = ("pass", "fail", "unverified")
SCHEMA = "klara-chem-receipt-1"


class ReceiptError(ValueError):
    """A receipt or manifest that cannot be trusted as written."""


def need(ok, why):
    if not ok:
        raise ReceiptError(why)


def canonical(value):
    return json.dumps(value, ensure_ascii=True, allow_nan=False, sort_keys=True,
                      separators=(",", ":")).encode("ascii")


def digest(value):
    return hashlib.sha256(canonical(value)).hexdigest()


def sha256(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _unique(pairs):
    out = {}
    for key, value in pairs:
        need(key not in out, "duplicate JSON key " + key)
        out[key] = value
    return out


def _constant(name):
    raise ReceiptError("non-finite JSON number " + name)


def load(path):
    return json.loads(Path(path).read_bytes(), object_pairs_hook=_unique, parse_constant=_constant)


def write(path, value):
    """Write once. An existing file is never replaced."""
    with Path(path).open("x", encoding="ascii") as f:
        f.write(json.dumps(value, ensure_ascii=True, allow_nan=False, sort_keys=True, indent=1) + "\n")
    return sha256(path)


def safe(root, name):
    """Resolve a relative name inside root. No absolute paths, parents or links."""
    need(type(name) is str and name and "\\" not in name, "unsafe path " + repr(name))
    p = PurePosixPath(name)
    need(not p.is_absolute() and ".." not in p.parts and str(p) == name, "unsafe path " + repr(name))
    full = Path(root)
    for part in p.parts:
        full = full / part
        need(not full.is_symlink(), "linked path " + repr(name))
    return full


def check_files(root, expected):
    """Missing evidence is unverified. Wrong evidence is a failure."""
    missing, changed = [], []
    for name, want in sorted(expected.items()):
        path = safe(root, name)
        if not path.is_file():
            missing.append(name)
        elif sha256(path) != want:
            changed.append(name)
    status = "fail" if changed else "unverified" if missing or not expected else "pass"
    return dict(status=status, missing=missing, changed=changed)


def combine(states):
    """Any failure fails. Otherwise anything unresolved, or nothing at all, is unverified."""
    states = list(states)
    need(all(s in STATES for s in states), "unknown status")
    if "fail" in states:
        return "fail"
    return "pass" if states and "unverified" not in states else "unverified"


def finite(value):
    if type(value) is dict:
        return all(finite(v) for v in value.values())
    if type(value) in (list, tuple):
        return all(finite(v) for v in value)
    return type(value) is not float or math.isfinite(value)


def receipt(test, inputs, tools, parameters, tolerances, results, status):
    body = dict(schema=SCHEMA, test=test, inputs=inputs, tools=tools, parameters=parameters,
                tolerances=tolerances, results=results, status=status)
    need(status in STATES and finite(body), "invalid receipt body")
    return dict(body, receipt_sha256=digest(body))


def check_receipt(value, root):
    """Recheck a receipt's own digest and the input files it names."""
    need(type(value) is dict and value.get("schema") == SCHEMA, "unknown receipt schema")
    body = {k: v for k, v in value.items() if k != "receipt_sha256"}
    need(digest(body) == value.get("receipt_sha256"), "receipt digest mismatch")
    need(value["status"] in STATES, "unknown status")
    files = check_files(root, value["inputs"])
    return dict(status=combine([value["status"], files["status"]]), files=files, recorded=value["status"])


def differences(left, right, tolerance, path=""):
    """Floats may differ by at most tolerance. Everything else must be identical."""
    if type(left) is not type(right):
        return [path + ": type"]
    if type(left) is dict:
        out = [f"{path}/{k}: missing" for k in sorted(left.keys() ^ right.keys())]
        for k in sorted(left.keys() & right.keys()):
            out += differences(left[k], right[k], tolerance, f"{path}/{k}")
        return out
    if type(left) is list:
        if len(left) != len(right):
            return [path + ": length"]
        return [d for i, (a, b) in enumerate(zip(left, right)) for d in differences(a, b, tolerance, f"{path}/{i}")]
    if type(left) is float:
        ok = math.isfinite(left) and math.isfinite(right) and abs(left - right) <= tolerance
        return [] if ok else [f"{path}: {left!r} != {right!r}"]
    return [] if left == right else [path + ": value"]
