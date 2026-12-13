"""GitHub issue mailbox for the parent process of the Q3a review workflow."""

import base64
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import re
import time
from urllib.request import build_opener, HTTPRedirectHandler, ProxyHandler, Request


REPO = "miahpenn/0-Cosmos-engine"
API = "https://api.github.com/repos/" + REPO
ISSUE = "/issues/644"
WORKFLOW = ".github/workflows/q3a-live.yml"
BRANCH = "review/q3a-live-plan-20261213"
REF = "refs/heads/" + BRANCH
JOB = "q3a_live"
OWNER_ID = 80602700


def require(condition, message):
    if not condition:
        raise ValueError(message)


def positive_id(value):
    return type(value) is int and value > 0


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


@dataclass(frozen=True)
class Comment:
    id: int
    author_id: int
    body: bytes

    @classmethod
    def read(cls, obj):
        cid = obj["id"]
        require(positive_id(cid) and positive_id(obj["user"]["id"]), "invalid comment identity")
        require(obj["issue_url"] == API + ISSUE
                and obj["url"] == API + "/issues/comments/" + str(cid),
                "comment outside the pinned mailbox")
        require(isinstance(obj["body"], str), "missing raw comment body")
        return cls(cid, obj["user"]["id"], obj["body"].encode("utf-8"))

    def receipt(self):
        return {"issue": 644, "repository": REPO, "comment_id": self.id,
                "author_id": self.author_id, "body_sha256": hashlib.sha256(self.body).hexdigest(),
                "body_base64": base64.b64encode(self.body).decode("ascii")}


class Mailbox:
    def __init__(self, token):
        require(isinstance(token, str) and token and not any(c.isspace() for c in token),
                "missing GitHub credential")
        self._headers = {"Authorization": "Bearer " + token, "User-Agent": "Q3a-live",
                         "Accept": "application/vnd.github.raw+json",
                         "X-GitHub-Api-Version": "2022-11-28"}
        self._opener = build_opener(ProxyHandler({}), NoRedirect())

    def _api(self, path, data=None):
        payload = None if data is None else json.dumps(data).encode("utf-8")
        request = Request(API + path, data=payload, headers=self._headers)
        if payload is not None:
            request.add_header("Content-Type", "application/json")
        with self._opener.open(request, timeout=15) as response:
            raw = response.read(8 * 1024 * 1024 + 1)
            require(len(raw) <= 8 * 1024 * 1024, "GitHub response too large")
        return json.loads(raw)

    def owner_id(self):
        repo = self._api("")
        require(repo["full_name"] == REPO and repo["owner"]["id"] == OWNER_ID
                and repo["owner"]["type"] == "User", "unexpected repository owner")
        return OWNER_ID

    def identity(self):
        env = os.environ
        run = env["GITHUB_RUN_ID"]
        commit = env["GITHUB_SHA"]
        require(re.fullmatch(r"[1-9][0-9]{0,19}", run) and re.fullmatch(r"[0-9a-f]{40}", commit),
                "invalid runner identity")
        require(env["GITHUB_RUN_ATTEMPT"] == "1" and env["GITHUB_REPOSITORY"] == REPO
                and env["GITHUB_REF"] == REF and env["GITHUB_JOB"] == JOB
                and env["GITHUB_WORKFLOW_REF"] == REPO + "/" + WORKFLOW + "@" + REF
                and env["GITHUB_WORKFLOW_SHA"] == commit, "unexpected workflow context")
        attempt = "/actions/runs/" + run + "/attempts/1"
        info = self._api(attempt)
        require(info["id"] == int(run) and info["run_attempt"] == 1
                and info["head_branch"] == BRANCH and info["head_sha"] == commit
                and info["path"] == WORKFLOW and info["repository"]["full_name"] == REPO
                and info["head_repository"]["full_name"] == REPO, "GitHub run disagrees with runner")
        jobs = self._api(attempt + "/jobs?per_page=100")
        require(jobs["total_count"] == len(jobs["jobs"]) == 1, "expected single workflow job")
        job = jobs["jobs"][0]
        require(positive_id(job["id"]) and job["run_id"] == int(run)
                and job["name"] == JOB and job["head_sha"] == commit
                and job["status"] == "in_progress", "wrong active GitHub job")
        boot = Path("/proc/sys/kernel/random/boot_id").read_text(encoding="ascii").strip()
        require(re.fullmatch(r"[0-9a-f]{8}(?:-[0-9a-f]{4}){3}-[0-9a-f]{12}", boot), "invalid boot ID")
        return dict(repository=REPO, workflow=WORKFLOW, ref=REF, commit=commit, run=run,
                    run_attempt="1", job=JOB, job_id=str(job["id"]), boot=boot)

    def post(self, body):
        require(type(body) is bytes and 0 < len(body) <= 65536, "invalid public message size")
        obj = self._api(ISSUE + "/comments", {"body": body.decode("utf-8")})
        comment = Comment.read(obj)
        require(comment.body == body, "published comment bytes changed")
        return comment.id

    def comments(self, after_id=0):
        require(type(after_id) is int and after_id >= 0, "invalid mailbox cursor")
        found = []
        page = 1
        while True:
            batch = self._api(ISSUE + "/comments?per_page=100&page=" + str(page))
            require(type(batch) is list and len(batch) <= 100, "invalid mailbox response")
            for obj in batch:
                item = Comment.read(obj)
                if item.id > after_id:
                    found.append(item)
            if len(batch) < 100:
                return found
            page += 1

    def wait(self, select, after_id, deadline):
        while time.monotonic() < deadline:
            for comment in self.comments(after_id):
                if select(comment) is True and time.monotonic() < deadline:
                    return comment
                after_id = max(after_id, comment.id)
            time.sleep(min(5.0, max(0.0, deadline - time.monotonic())))
        raise TimeoutError("GitHub mailbox deadline")
