"""Read-only signed Q3a reconciliation on Linux, from the trigger checkout.

GITHUB_TOKEN needs actions:read, contents:read and issues:read.
python -I -B signed_readback.py RUN_ID JOB_ID PLAN_SHA256 EVIDENCE_ZIP R6_ZIP
Supply run, job and plan from the independent review record. Never execute
anything from the evidence ZIP. The r6 archive is separately hash-pinned.
"""
import argparse
import io
import json
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import types
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
if not sys.flags.isolated or not sys.dont_write_bytecode:
    raise RuntimeError("use python -I -B")
if subprocess.check_output(["git", "-C", HERE, "status", "--porcelain", "--untracked-files=all",
                            "--ignored", "--", "."]):
    raise RuntimeError("use a clean trigger checkout without cached helper modules")
sys.path.insert(0, str(HERE))
from live_mailbox import Mailbox, REPO, WORKFLOW, REF, BRANCH, JOB, Comment
from live_plan import require, encode, sha, digest
from signed_supervisor import expected_approval, Verifier

R6 = "574fdf57224878baab5f215b1dc2ea4ce60f9d1f2c06a5bda1017095f1f6eae2"
KEY = "f78425e8d4e473b48d8e607e07b7846b66f72541f284d233b8c38171fd8843f5"


def load(name, path, raw):
    mod = types.ModuleType(name)
    mod.__file__ = str(path)
    sys.modules[name] = mod
    exec(compile(raw, str(path), "exec"), vars(mod))
    return mod


def provenance(box, args, raw):
    path = f"/actions/runs/{args.run}"
    run = box._api(path + "/attempts/1")
    commit = subprocess.check_output(["git", "-C", HERE, "rev-parse", "HEAD"], text=True).strip()
    require(run["id"] == args.run and run["run_attempt"] == 1 and run["head_sha"] == commit
            and run["event"] == "push" and run["path"] == WORKFLOW and run["head_branch"] == BRANCH
            and run["repository"]["full_name"] == run["head_repository"]["full_name"] == REPO
            and run["conclusion"] == "success", "run provenance")
    jobs = box._api(path + "/attempts/1/jobs")
    job, = jobs["jobs"]
    require(jobs["total_count"] == 1 and job["name"] == JOB and job["id"] == args.job
            and job["run_id"] == args.run and job["head_sha"] == commit
            and job["status"] == "completed" and job["conclusion"] == "success", "job provenance")
    artifacts = box._api(path + "/artifacts")
    artifact, = artifacts["artifacts"]
    require(artifacts["total_count"] == 1 and artifact["name"] == f"q3a-held-{args.run}"
            and artifact["digest"] == "sha256:" + sha(raw), "evidence ZIP provenance")
    return commit


def reconcile(args, temp):
    box = Mailbox(os.environ.pop("GITHUB_TOKEN"))
    raw = args.evidence.read_bytes()
    commit = provenance(box, args, raw)
    with ZipFile(io.BytesIO(raw)) as z:
        names = {"runs.sqlite", "plan.json", "decisions.json", "observation.json",
                 "summary.json", "preflight.json", "process.json"}
        require(set(z.namelist()) == names and len(z.namelist()) == len(names)
                and sum(i.file_size for i in z.infolist()) < 512 << 20, "evidence inventory")
        plan = z.read("plan.json")
        require(sha(plan) == args.plan, "reviewed plan")
        dbpath = temp / "runs.sqlite"
        dbpath.write_bytes(z.read("runs.sqlite"))
        db = sqlite3.connect(dbpath.as_uri() + "?mode=ro&immutable=1", uri=True)
        try:
            db.execute("PRAGMA trusted_schema=OFF")
            require(db.execute("PRAGMA integrity_check").fetchall() == [("ok",)], "journal integrity")
            row, = db.execute("SELECT id,state,obs,acc,final FROM runs").fetchall()
        finally:
            db.close()
        launch, state, obs, acc, final = row
        require(launch == args.plan and state == "HELD" and obs == z.read("observation.json")
                and all(type(v) is bytes and v for v in (obs, acc, final)), "journal binding")
        process = json.loads(z.read("process.json"))
        summary = z.read("summary.json")
        decisions = json.loads(z.read("decisions.json"))
        flight = json.loads(z.read("preflight.json"))

    archive = args.r6.read_bytes()
    require(sha(archive) == R6, "r6 archive")
    with ZipFile(io.BytesIO(archive)) as z:
        for name, file in (("launch5", "launch5"), ("candidate", "candidate_r2"),
                           ("held", "held"), ("held4", "held4")):
            p = temp / (file + ".py")
            p.write_bytes(z.read("q3a-plan-r6/code/" + p.name))
            load(name, p, p.read_bytes())
    import launch5 as L
    import candidate as c
    import held4
    path = HERE / "pre-reservation.py"
    pre = load("pre", path, path.read_bytes())
    data = json.loads(plan)
    template = json.loads((HERE / "q3a-live-plan-template.json").read_bytes())
    identity = dict(repository=REPO, workflow=WORKFLOW, ref=REF, commit=commit, run=str(args.run),
                    job=JOB, job_id=str(args.job), run_attempt="1", boot=data["identity"]["boot"])
    request = json.loads(data["request_wire"])
    held4.check_request(request)
    pin = sha(encode(request))
    runtime = data["runtime"]
    require(data["request"]["request_sha256"] == pin and data["reader"] == template["reader"]
            and data["result"] == template["result"] and data["r6"] == R6
            and runtime["ab_reference_sha256"] == sha(encode(c.REFS))
            and runtime["launcher_sha256"] == sha((HERE / "q3a_live.py").read_bytes()), "plan pins")
    require(flight["plan"] == launch and c.instance(flight["A"])["boot_id"] == identity["boot"]
            and sha(encode(c.validate_ab(flight["A"], flight["B"], flight["versions"]))) == c.PROFILE,
            "preflight")
    measured = json.loads(obs)
    ctx = measured["context"]
    require(ctx == dict(launch=launch, attempt=request["attempt"], challenge=ctx["challenge"],
                        boot_id=identity["boot"], launcher=runtime["launcher_sha256"])
            and digest(ctx["challenge"]), "child context")
    pid = process["spawn_pid"]
    require(type(pid) is int and pid > 0 and encode(process) == encode(dict(
        plan=launch, spawn_pid=pid, exit_pid=pid, exitcode=0, observation=sha(obs))), "process receipt")
    held4.check_observation(obs, pin, ctx, pid)
    require(sha(encode(c.ab_projection(measured["A"], measured["B"]))) == c.AB_REF, "A/B projection")

    def comment(which):
        receipt = decisions[which]
        item = Comment.read(box._api("/issues/comments/" + str(int(receipt["comment_id"]))))
        require(item.receipt() == receipt, "mailbox record changed")
        return item

    signed, owner = comment("finch"), comment("owner")
    node = Path(shutil.which("node")).resolve()
    reader = template["reader"]
    for step, cli in (("pre_go", "check-pre-go-cli.mjs"), ("approval", "check-approval-cli.mjs")):
        pins = dict(node=sha(node.read_bytes()), cli=reader[step + "_cli_sha256"],
                    verifier=reader["approval_verifier_sha256"])
        with Verifier(node, HERE / cli, pins, KEY, L.read_pinned) as verify:
            if step == "pre_go":
                bound = pre.check_pre_reservation(plan, identity, KEY, signed.body, owner.body,
                                                 owner.author_id, box.owner_id(),
                                                 pre.bind_pre_go_verifier(verify))
                require(bound == decisions["binding"], "pre-go receipt")
            else:
                require(verify(acc, expected_approval(identity, ctx, pin, obs)), "release signature")

    rows = L.verify_final(final, obs, ctx, request, pin)
    require(summary == encode(dict(plan=launch, rows=rows, result=template["result"])), "summary")
    for r in json.loads(final)["rows"]:
        ev = json.loads(r["evidence"])
        require(ev["source_pin"] == data["source_pin"], "source")
        if r["disposition"] != "BLOCKED":
            key = "%d/%d" % tuple(r["row"])
            require(ev["scope"] == template["request"]["expected_scope_sha256"][key], "scope")
        if r["disposition"] == "HELD_CLEAN":
            require(json.loads(r["exact"])["scope"] == ev["scope"], "arithmetic scope")
    return dict(state="HELD", plan=launch, pid=pid, observation=sha(obs), rows=rows, final_sha256=sha(final),
                ab_reference_manifest_sha256=sha(encode(c.REFS)), ab_projection_sha256=c.AB_REF,
                admission=False, scoring=False, q5="HELD")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("run", type=int)
    parser.add_argument("job", type=int)
    parser.add_argument("plan")
    parser.add_argument("evidence", type=Path)
    parser.add_argument("r6", type=Path)
    with tempfile.TemporaryDirectory() as folder:
        print(encode(reconcile(parser.parse_args(), Path(folder))).decode())
