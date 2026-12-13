import base64
import os
import unittest
from unittest.mock import patch

import live_mailbox as mb


class MailboxTests(unittest.TestCase):
    def setUp(self):
        self.box = mb.Mailbox("fixture")
        self.comment = {"id": 123, "url": mb.API + "/issues/comments/123",
                        "issue_url": mb.API + mb.ISSUE, "user": {"id": 7},
                        "body": '{"author_id":80602700}'}

    def test_comment_receipt_preserves_author_and_exact_bytes(self):
        item = mb.Comment.read(self.comment)
        self.assertEqual(item.author_id, 7)
        self.assertEqual(item.receipt()["comment_id"], 123)
        self.assertEqual(base64.b64decode(item.receipt()["body_base64"]), self.comment["body"].encode())

    def test_other_issue_rejected(self):
        self.comment["issue_url"] = mb.API + "/issues/643"
        with self.assertRaisesRegex(ValueError, "outside"):
            mb.Comment.read(self.comment)

    def test_repository_owner_must_match(self):
        with patch.object(self.box, "_api", return_value={
                "full_name": mb.REPO, "owner": {"id": 7, "type": "User"}}):
            with self.assertRaisesRegex(ValueError, "owner"):
                self.box.owner_id()

    def test_attempt_scoped_job_metadata(self):
        commit = "1" * 40
        env = dict(GITHUB_RUN_ID="22", GITHUB_SHA=commit, GITHUB_RUN_ATTEMPT="1",
                   GITHUB_REPOSITORY=mb.REPO, GITHUB_REF=mb.REF, GITHUB_JOB=mb.JOB,
                   GITHUB_WORKFLOW_REF=mb.REPO + "/" + mb.WORKFLOW + "@" + mb.REF,
                   GITHUB_WORKFLOW_SHA=commit)
        run = dict(id=22, run_attempt=1, head_branch=mb.BRANCH, head_sha=commit, path=mb.WORKFLOW,
                   repository={"full_name": mb.REPO}, head_repository={"full_name": mb.REPO})
        job = dict(id=33, run_id=22, head_sha=commit, name=mb.JOB, status="in_progress")
        responses = {"/actions/runs/22/attempts/1": run,
                     "/actions/runs/22/attempts/1/jobs?per_page=100": {"total_count": 1, "jobs": [job]}}
        with patch.dict(os.environ, env, clear=True), patch.object(self.box, "_api", side_effect=responses.__getitem__), patch.object(
                mb.Path, "read_text", return_value="00000000-0000-0000-0000-000000000001\n"):
            self.assertEqual(self.box.identity()["job_id"], "33")
            job["run_id"] = 23
            with self.assertRaisesRegex(ValueError, "wrong active"):
                self.box.identity()


if __name__ == "__main__":
    unittest.main()
