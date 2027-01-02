"""File-based contract for a possible future GPU worker. Nothing here contacts a worker.

Every stage is an explicit event. A later stage is never inferred from an earlier one, and a job
with an uncertain outcome is never sent again until somebody reconciles it with evidence.
"""
import json
import math
import re
from pathlib import Path

from .receipts import ReceiptError, check_files, digest, load, need, safe, sha256, write

STAGES = ("prepared", "saved", "sent", "received", "acknowledged", "executed", "returned", "accepted")
SPEC = {"schema", "job_id", "task", "inputs", "model", "parameters", "limits"}
RESULT = {"schema", "job_id", "spec_sha256", "status", "outputs", "versions", "producer", "hardware",
          "runtime_s", "errors"}
JOB_ID = re.compile(r"[a-z0-9][a-z0-9-]{7,63}")
HEX = re.compile(r"[0-9a-f]{64}")


def check_spec(s):
    need(type(s) is dict and s.keys() == SPEC and s["schema"] == "klara-job-1", "spec fields")
    need(type(s["job_id"]) is str and JOB_ID.fullmatch(s["job_id"]), "job id")
    need(type(s["inputs"]) is dict and s["inputs"] and all(HEX.fullmatch(str(h)) for h in s["inputs"].values()),
         "input hashes")
    for name in s["inputs"]:
        safe(".", name)
    need(all(type(s[k]) is str and s[k] for k in ("task", "model")) and type(s["parameters"]) is dict, "task or model")
    lim = s["limits"]
    need(type(lim) is dict and lim.keys() == {"seconds", "memory_gb", "output_mb"} and
         all(type(v) in (int, float) and math.isfinite(v) and v > 0 for v in lim.values()), "limits")
    return digest(s)


def check_result(r):
    need(type(r) is dict and r.keys() == RESULT and r["schema"] == "klara-result-1", "result fields")
    need(r["status"] in ("completed", "failed"), "result status")
    need(type(r["outputs"]) is dict and all(HEX.fullmatch(str(h)) for h in r["outputs"].values()), "output hashes")
    for name in r["outputs"]:
        safe(".", name)
    need(type(r["runtime_s"]) in (int, float) and math.isfinite(r["runtime_s"]) and r["runtime_s"] >= 0, "runtime")
    need(type(r["errors"]) is list and (r["status"] == "completed") == (not r["errors"]), "errors disagree with status")
    need(r["status"] == "failed" or r["outputs"], "completed without outputs")
    return digest(r)


class Store:
    """One folder per job: spec.json, events.jsonl and every result ever received."""

    def __init__(self, root):
        self.root = Path(root)

    def _dir(self, job_id):
        need(type(job_id) is str and JOB_ID.fullmatch(job_id), "job id")
        return self.root/job_id

    def events(self, job_id):
        path = self._dir(job_id)/"events.jsonl"
        return [json.loads(x) for x in path.read_text().splitlines()] if path.is_file() else []

    def _event(self, job_id, kind, **evidence):
        prior = self.events(job_id)
        entry = dict(number=len(prior), previous=digest(prior[-1]) if prior else "0"*64, event=kind, evidence=evidence)
        with (self._dir(job_id)/"events.jsonl").open("a") as f:
            f.write(json.dumps(entry, sort_keys=True, allow_nan=False)+"\n")

    def intact(self, job_id):
        last = "0"*64
        for i, e in enumerate(self.events(job_id)):
            if e["number"] != i or e["previous"] != last:
                return False
            last = digest(e)
        return True

    def has(self, job_id, kind):
        return any(e["event"] == kind for e in self.events(job_id))

    def uncertain(self, job_id):
        marks = [e["event"] for e in self.events(job_id) if e["event"] in ("unknown", "reconciled")]
        return bool(marks) and marks[-1] == "unknown"

    def prepare(self, spec):
        """A repeat of the same spec returns the first record. The same ID with other content is refused."""
        pin = check_spec(spec)
        folder = self._dir(spec["job_id"])
        if folder.exists():
            need((folder/"spec.json").is_file(), "job folder is incomplete")
            need(digest(load(folder/"spec.json")) == pin, "job id already used for a different spec")
            return dict(outcome="duplicate", spec_sha256=pin)
        folder.mkdir(parents=True)
        self._event(spec["job_id"], "prepared", spec_sha256=pin)
        write(folder/"spec.json", spec)
        self._event(spec["job_id"], "saved", file_sha256=sha256(folder/"spec.json"))
        return dict(outcome="new", spec_sha256=pin)

    def may_send(self, job_id):
        """Only a saved job that was never sent. An uncertain job stays put."""
        return self.has(job_id, "saved") and not self.has(job_id, "sent") and not self.uncertain(job_id)

    def record(self, job_id, stage, **evidence):
        """Record an observed transport stage. Evidence is required."""
        need(stage in ("sent", "received", "acknowledged", "executed"), "stage is not recorded by hand")
        need(evidence, "stage needs evidence")
        need(stage != "sent" or self.may_send(job_id), "not allowed to send")
        need(stage == "sent" or self.has(job_id, "sent"), "never sent")
        need(not self.has(job_id, stage), "stage already recorded")
        self._event(job_id, stage, **evidence)

    def mark_unknown(self, job_id, why):
        need(self.has(job_id, "sent") and not self.has(job_id, "returned"), "outcome is not uncertain")
        self._event(job_id, "unknown", why=why)

    def reconcile(self, job_id, finding, evidence):
        need(self.uncertain(job_id), "nothing to reconcile")
        need(finding in ("ran", "never_ran") and evidence, "finding needs evidence")
        self._event(job_id, "reconciled", finding=finding, evidence=evidence)

    def receive(self, result, files):
        """Hash what actually arrived. Producer claims are stored and never used as verification."""
        try:
            pin = check_result(result)
            folder = self._dir(result["job_id"])
            need(folder.is_dir(), "unknown job")
            need(self.has(result["job_id"], "sent"), "job was never sent")
            need(result["spec_sha256"] == digest(load(folder/"spec.json")), "result is for another spec")
        except (ReceiptError, TypeError) as exc:
            return dict(status="fail", code="invalid_result", why=str(exc))
        job, seen = result["job_id"], sorted(folder.glob("result-*.json"))
        if any(digest(load(p)) == pin for p in seen):
            return dict(status=self.status(job), code="duplicate_result")
        write(folder/f"result-{len(seen)+1:02d}.json", result)
        self._event(job, "returned", result_sha256=pin, reported=result["status"])
        if seen:
            self._event(job, "conflict", results=len(seen)+1)
            return dict(status="unverified", code="conflicting_results")
        if result["status"] == "failed":
            self._event(job, "checked", status="fail", code="worker_failed")
            return dict(status="fail", code="worker_failed")
        found = check_files(files, result["outputs"])
        code = {"pass": "files_match", "fail": "hash_mismatch", "unverified": "output_missing"}[found["status"]]
        self._event(job, "checked", status=found["status"], code=code)
        if self.uncertain(job):
            return dict(status="unverified", code="late_result_needs_reconciling")
        return dict(status=found["status"], code=code)

    def status(self, job_id):
        """Integrity of the returned files only. Scientific checks are a separate step."""
        events = self.events(job_id)
        if not self.intact(job_id) or self.uncertain(job_id) or any(e["event"] == "conflict" for e in events):
            return "unverified"
        done = [e["evidence"]["status"] for e in events if e["event"] == "checked"]
        return done[-1] if done else "unverified"

    def accept(self, job_id, owner, checks):
        """Needs matching files and the same structure checks applied to every producer."""
        need(owner, "acceptance needs a named owner")
        need(not self.has(job_id, "accepted"), "already accepted")
        need(self.status(job_id) == "pass" and checks == "pass", "not verified")
        self._event(job_id, "accepted", owner=owner)
