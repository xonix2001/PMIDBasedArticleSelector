"""Isolated research queue tests. No live models or external queries."""

import os
import tempfile
import unittest
from unittest.mock import ANY, patch

import research
from app import app, db


class LoopQueueTests(unittest.TestCase):
    def setUp(self):
        folder = self.enterContext(tempfile.TemporaryDirectory())
        self.enterContext(patch.dict(app.config, TESTING=True, DATABASE=folder + "/db"))
        self.enterContext(patch.dict(os.environ, REVIEW_MODEL="mock"))
        self.source = self.enterContext(patch("research.research_loop.source"))
        self.execute = self.enterContext(patch("research.research_loop.execute"))
        self.source.return_value = (
            {"question": "sleep", "query": "old", "audit": 1, "model": "other"},
            {},
        )
        self.execute.return_value = {
            "fingerprints": {},
            "loop": {"source": 2},
            "claims": [{"kind": "重点", "text": "mock", "refs": ["1:1:1"]}],
            "sample": ["1"],
        }
        self.client = app.test_client()
        self.url = "/research/jobs?project=A"

    def step(self):
        with app.app_context():
            self.assertTrue(app.extensions["research_step"](research.setup(db())))

    def test_execute_and_exclude_from_baselines(self):
        result = self.client.post(self.url, json={"loop_from": 2})
        self.assertEqual(result.status_code, 202)
        self.source.assert_called_once_with(ANY, "A", 2, [])
        self.assertEqual(
            self.client.post(self.url, json={"loop_from": 2}).status_code, 409
        )
        self.step()
        expected = {
            "loop_from": 2,
            "model": "mock",
            "question": "sleep",
            "query": "",
            "ai": True,
            "limit": 6,
        }
        self.execute.assert_called_once_with(ANY, "A", expected, [])
        path = f"/research/jobs/{result.json['id']}"
        job = self.client.get(path + "?project=A").json
        self.assertEqual(job["status"], "done")
        self.assertEqual(job["spec"], expected)
        self.assertEqual(job["result"], self.execute.return_value)
        self.assertEqual(self.client.get(path + "?project=B").status_code, 404)
        for key in ("audit", "evidence_from"):
            self.assertEqual(
                self.client.post(self.url, json={key: job["id"]}).status_code, 400
            )
        with app.app_context():
            self.assertEqual(research.previous(db(), "A", "sleep"), {})
            self.assertEqual(research.previous(db(), "A", "sleep", True), {})

    def test_reject_invalid_or_scheduled_requests(self):
        for jid in [None, False, True, 0, -1, 2**63, "2", 2.5]:
            self.assertEqual(
                self.client.post(self.url, json={"loop_from": jid}).status_code, 400
            )
        for extra in (
            {"query": "extra"},
            {"model": "other"},
            {"audit": 2},
            {"fulltext_from": 2},
            {"limit": 3},
        ):
            self.assertEqual(
                self.client.post(self.url, json={"loop_from": 2, **extra}).status_code,
                400,
            )
        with patch.dict(os.environ, REVIEW_MODEL=""):
            self.assertEqual(
                self.client.post(self.url, json={"loop_from": 2}).status_code, 400
            )
        self.assertEqual(
            self.client.post(
                "/research/watch?project=A",
                json={"loop_from": 2, "query": "foo", "enabled": True},
            ).status_code,
            400,
        )
        self.source.assert_not_called()
        self.assertEqual(self.client.get(self.url).json["jobs"], [])

    def test_source_validation_and_worker_errors(self):
        self.source.side_effect = ValueError("无效的原稿")
        invalid = self.client.post(self.url, json={"loop_from": 2})
        self.assertEqual(invalid.status_code, 400)
        self.assertEqual(invalid.json["error"], "无效的原稿")
        self.source.side_effect = None
        self.execute.side_effect = ValueError("证据已变化")
        self.assertEqual(
            self.client.post(self.url, json={"loop_from": 2}).status_code, 202
        )
        self.step()
        row = self.client.get(self.url).json["jobs"][0]
        self.assertEqual((row["status"], row["error"]), ("failed", "证据已变化"))

    def test_verification_failure_preserves_draft(self):
        self.execute.return_value["evidence"] = {"1:1:1": {"quote": "x"}}
        self.execute.return_value["loop"]["stop"] = "一轮结束"
        with patch(
            "research.verify.verify", side_effect=ValueError("bad input")
        ) as check:
            response = self.client.post(self.url, json={"loop_from": 2})
            self.step()
            check.assert_called_once()
        data = self.client.get(f"/research/jobs/{response.json['id']}?project=A").json
        self.assertEqual(data["status"], "done")
        loop = data["result"]["loop"]
        self.assertFalse(loop["verification"]["all_matched"])
        self.assertIn("人工复核", loop["stop"])

    def test_offline_report_is_scoped_and_escapes_untrusted_text(self):
        snapshot = self.execute.return_value
        snapshot.update(
            model="mock",
            evidence={
                "1:1:1": {
                    "pmid": "1",
                    "title": "<script>bad()</script>",
                    "paragraph": 1,
                    "context": "quote",
                    "quote": "quote",
                    "start": 0,
                    "end": 5,
                }
            },
            audit={
                "reviews": [{"verdict": "支持", "reason": "ok", "revision": ""}],
                "flagged": 0,
                "model": "mock",
            },
            loop={
                "source": 2,
                "stop": "completed",
                "total": 0,
                "calls": [],
                "candidates": [],
                "items": [{"id": 1, "original": "initial", "reason": "check"}],
            },
        )
        with patch(
            "research.verify.verify",
            return_value={"all_matched": True, "counts": {"match": 1}},
        ):
            r = self.client.post(self.url, json={"loop_from": 2})
            self.step()
        path = f"/research/jobs/{r.json['id']}/cycle.html"
        self.assertEqual(self.client.get(path + "?project=B").status_code, 404)
        response = self.client.get(path + "?project=A")
        self.assertEqual(response.status_code, 200)
        self.assertIn("attachment", response.headers["Content-Disposition"])
        self.assertNotIn(b"<script>", response.data)
        self.assertIn(b"&lt;script&gt;", response.data)
        self.assertIn(b'href="#ref-1:1:1"', response.data)

    def test_model_changed_after_enqueue(self):
        self.assertEqual(
            self.client.post(self.url, json={"loop_from": 2}).status_code, 202
        )
        with patch.dict(os.environ, REVIEW_MODEL="different"):
            self.step()
        self.execute.assert_not_called()
        self.assertEqual(self.client.get(self.url).json["jobs"][0]["status"], "failed")
