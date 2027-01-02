"""Scenario checks for receipts and the job contract. Local fixtures only, no worker, no network."""
import copy
import tempfile
from pathlib import Path

from .jobs import Store
from .receipts import ReceiptError, check_receipt, digest, receipt, sha256, write

OUT = "model.pdb"


def versions():
    return dict(klara_chem="0.2.1")


class Case:
    def __init__(self, root, text):
        self.root, self.files = Path(root), Path(root)/"returned"
        self.files.mkdir()
        (self.files/OUT).write_bytes(text)
        self.store = Store(self.root/"jobs")
        self.spec = dict(schema="klara-job-1", job_id="demo-structure-0001", task="structure-prediction",
                         inputs={"sequence.fasta": digest("synthetic input")}, model="local-fixture",
                         parameters=dict(seed=1), limits=dict(seconds=600, memory_gb=8, output_mb=50))
        self.pin = self.store.prepare(self.spec)["spec_sha256"]
        self.result = dict(schema="klara-result-1", job_id=self.spec["job_id"], spec_sha256=self.pin,
                           status="completed", outputs={OUT: sha256(self.files/OUT)}, versions=dict(model="fixture-1"),
                           producer="local fixture", hardware="none", runtime_s=1.5, errors=[])

    def sent(self):
        self.store.record(self.spec["job_id"], "sent", note="simulated")
        return self

    def receive(self, **changes):
        r = self.store.receive(dict(self.result, **changes), self.files)
        return f"{r['status']}:{r['code']}"


def refused(call, *args, **kwargs):
    try:
        call(*args, **kwargs)
    except ReceiptError as exc:
        return "refused:"+str(exc)
    return "allowed"


def good(c):
    return c.sent().receive()


def same_job(c):
    return c.store.prepare(c.spec)["outcome"]


def other_spec(c):
    return refused(c.store.prepare, dict(c.spec, parameters=dict(seed=2)))


def same_result(c):
    c.sent().receive()
    before = len(c.store.events(c.spec["job_id"]))
    return f"{c.receive()} new_events={len(c.store.events(c.spec['job_id']))-before}"


def conflict(c):
    c.sent().receive()
    (c.files/OUT).write_bytes(b"something else\n")
    said = c.receive(outputs={OUT: sha256(c.files/OUT)})
    kept = len(list((c.root/"jobs"/c.spec["job_id"]).glob("result-*.json")))
    return f"{said} kept={kept} {refused(c.store.accept, c.spec['job_id'], 'owner', 'pass')}"


def missing(c):
    (c.files/OUT).unlink()
    return c.sent().receive()


def changed(c):
    with (c.files/OUT).open("ab") as f:
        f.write(b" ")
    return c.sent().receive()


def escape(c):
    return c.sent().receive(outputs={"../outside.pdb": "0"*64})


def linked(c):
    (c.files/OUT).rename(c.root/"elsewhere.pdb")
    (c.files/OUT).symlink_to(c.root/"elsewhere.pdb")
    return refused(c.sent().store.receive, c.result, c.files)


def no_hash(c):
    return c.sent().receive(outputs={})


def wrong_spec(c):
    return c.sent().receive(spec_sha256="0"*64)


def never_sent(c):
    return c.receive()


def worker_failed(c):
    said = c.sent().receive(status="failed", outputs={}, errors=["out of memory"])
    return f"{said} may_send={c.store.may_send(c.spec['job_id'])}"


def unknown(c):
    job = c.spec["job_id"]
    c.sent().store.mark_unknown(job, "connection lost after sending")
    first = (c.store.status(job), c.store.may_send(job), refused(c.store.record, job, "sent", note="again"))
    c.store.reconcile(job, "never_ran", "simulated worker log")
    return f"{first[0]} may_send={first[1]} {first[2]} after_reconcile={c.store.may_send(job)}"


def late(c):
    """A result arrives after the outcome was marked unknown. Still needs reconciling."""
    job = c.spec["job_id"]
    c.sent().store.mark_unknown(job, "connection lost after sending")
    said = c.receive()
    held = c.store.status(job)
    c.store.reconcile(job, "ran", "result file received")
    return f"{said} before={held} after={c.store.status(job)}"


def history(c):
    c.sent()
    path = c.root/"jobs"/c.spec["job_id"]/"events.jsonl"
    path.write_text("".join(path.read_text().splitlines(True)[1:]))
    return f"intact={c.store.intact(c.spec['job_id'])} {c.store.status(c.spec['job_id'])}"


def unscored(c):
    c.sent().receive()
    return refused(c.store.accept, c.spec["job_id"], "owner", "unverified")


def _receipt(c):
    body = receipt("demo", {OUT: sha256(c.files/OUT)}, {}, {}, {}, dict(value=1.0), "pass")
    return body


def receipt_good(c):
    return check_receipt(_receipt(c), c.files)["status"]


def receipt_input_changed(c):
    r = _receipt(c)
    (c.files/OUT).write_bytes(b"changed\n")
    return check_receipt(r, c.files)["status"]


def receipt_input_missing(c):
    r = _receipt(c)
    (c.files/OUT).unlink()
    return check_receipt(r, c.files)["status"]


def receipt_edited(c):
    r = copy.deepcopy(_receipt(c))
    r["results"]["value"] = 2.0
    return refused(check_receipt, r, c.files)


def receipt_overwrite(c):
    write(c.root/"r.json", {})
    try:
        write(c.root/"r.json", {})
    except FileExistsError:
        return "refused"
    return "allowed"


SCENARIOS = [
    ("Good result", good, "pass:files_match"),
    ("Same job sent twice", same_job, "duplicate"),
    ("Same job ID, different request", other_spec, "refused:job id already used for a different spec"),
    ("Same result delivered twice", same_result, "pass:duplicate_result new_events=0"),
    ("Two different results", conflict, "unverified:conflicting_results kept=2 refused:not verified"),
    ("Output file missing", missing, "unverified:output_missing"),
    ("Output file changed by one byte", changed, "fail:hash_mismatch"),
    ("Output path outside the folder", escape, "fail:invalid_result"),
    ("Output is a link", linked, "refused:linked path 'model.pdb'"),
    ("Completed without hashes", no_hash, "fail:invalid_result"),
    ("Result for another request", wrong_spec, "fail:invalid_result"),
    ("Result for a job never sent", never_sent, "fail:invalid_result"),
    ("Worker reports failure", worker_failed, "fail:worker_failed may_send=False"),
    ("Outcome unknown", unknown, "unverified may_send=False refused:not allowed to send after_reconcile=False"),
    ("Late result after unknown", late, "unverified:late_result_needs_reconciling before=unverified after=pass"),
    ("Event history edited", history, "intact=False unverified"),
    ("Accepting before structure checks", unscored, "refused:not verified"),
    ("Receipt and inputs intact", receipt_good, "pass"),
    ("Receipt input changed", receipt_input_changed, "fail"),
    ("Receipt input missing", receipt_input_missing, "unverified"),
    ("Receipt edited", receipt_edited, "refused:receipt digest mismatch"),
    ("Receipt overwritten", receipt_overwrite, "refused"),
]


def run(packet, root):
    text = (Path(root)/packet["structure"]).read_bytes()
    trials = []
    for name, call, expected in SCENARIOS:
        with tempfile.TemporaryDirectory() as tmp:
            observed = call(Case(tmp, text))
        trials.append(dict(name=name, expected=expected, observed=observed,
                           outcome="as_expected" if observed == expected else "unexpected"))
    bad = sum(t["outcome"] != "as_expected" for t in trials)
    return [dict(name="receipts-and-jobs", status="fail" if bad else "pass",
                 controls=dict(counts=dict(as_expected=len(trials)-bad, unexpected=bad), trials=trials))]
