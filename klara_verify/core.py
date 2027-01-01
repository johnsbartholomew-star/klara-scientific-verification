"""Common input boundary and portable evidence identifiers."""

import hashlib
import json
import re
from fractions import Fraction
from pathlib import Path

MAX_BYTES = 2_000_000
NUMBER = re.compile(r"-?(?:0|[1-9][0-9]{0,11})(?:/[1-9][0-9]{0,11})?")
IDENTIFIER = re.compile(r"[a-zA-Z][a-zA-Z0-9_-]{0,47}")


class CheckError(ValueError):
    """A malformed input, explicit scope limit or failed mathematical check."""

    def __init__(self, code, message, status="invalid", **details):
        super().__init__(message)
        self.code = code
        self.status = status
        self.details = details

    def report(self):
        return dict(status=self.status, code=self.code, message=str(self), **self.details)


def require(condition, code, message):
    if not condition:
        raise CheckError(code, message)


def fields(obj, *names):
    require(type(obj) is dict and obj.keys() == set(names), "fields",
            "Expected exactly " + ", ".join(names))
    return obj


def array(obj, size=None):
    require(type(obj) is list and (size is None or len(obj) == size),
            "shape", "Expected a list" + (f" of length {size}" if size is not None else ""))
    return obj


def identifier(value):
    require(type(value) is str and IDENTIFIER.fullmatch(value), "identifier",
            "Use an ASCII name of up to 48 characters, starting with a letter")
    return value


def rational(value):
    if type(value) is int and abs(value) < 10**12:
        return Fraction(value)
    require(type(value) is str and NUMBER.fullmatch(value), "number",
            "Expected an integer or fraction p/q with at most 12 digits per part and q > 0")
    return Fraction(value)


def encoded(value):
    return json.dumps(value, ensure_ascii=True, allow_nan=False, sort_keys=True,
                      separators=(",", ":")).encode("ascii")


def digest(value):
    return hashlib.sha256(encoded(value)).hexdigest()


def problem_pin(kind, problem):
    return digest({"kind": kind, "problem": problem})


def _unique(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "duplicate_key", "Duplicate JSON object key")
        result[key] = value
    return result


def _float(_):
    raise CheckError("number", "Use integers and quoted fractions, including in examples")


def _integer(text):
    require(len(text.lstrip("-")) <= 12, "number", "Integer longer than 12 digits")
    return int(text)


def loads(data):
    if len(data) > MAX_BYTES:
        raise CheckError("size_limit", "Input exceeds 2,000,000 bytes", "unsupported")
    try:
        return json.loads(data.decode("utf-8"), object_pairs_hook=_unique, parse_int=_integer,
                          parse_float=_float, parse_constant=_float)
    except (UnicodeDecodeError, json.JSONDecodeError, RecursionError) as exc:
        raise CheckError("json", "Invalid or excessively nested UTF-8 JSON") from exc


def load(path):
    with Path(path).open("rb") as stream:
        return loads(stream.read(MAX_BYTES + 1))
