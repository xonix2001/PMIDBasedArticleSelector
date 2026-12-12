import copy
import json
import os
import tempfile
import unittest
from unittest.mock import patch

import audit
import research
from app import app, db
from benchmark_audit import controls
from network import fingerprints


def verdict(i):
    return {
        "id": i,
        "verdict": "支持",
        "reason": "原句一致",
        "refs": [f"DEMO{i}:1:1"],
        "revision": "",
    }


class TestAudit(unittest.TestCase):
    def test_order_and_coverage(self):
        claims = controls()["claims"][:2]
        result = audit.validate({"reviews": [verdict(2), verdict(1)]}, claims)
        self.assertEqual([r["id"] for r in result], [1, 2])
        for bad in [
            [verdict(1)],
            [verdict(1), verdict(1)],
            [verdict(1), {**verdict(2), "refs": ["DEMO1:1:1"]}],
            [verdict(1), {**verdict(2), "verdict": "证据不足"}],
            [verdict(1), {**verdict(2), "verdict": "其他"}],
        ]:
            with self.assertRaises(ValueError):
                audit.validate({"reviews": bad}, claims)

    @patch("synthesis.invoke")
    def test_damaged_snapshot(self, invoke):
        report = controls()
        report["evidence"]["DEMO1:1:1"]["start"] = 1
        with self.assertRaises(ValueError):
            audit.review(report, 2)
        invoke.assert_not_called()

    @patch.dict(os.environ, REVIEW_MODEL="writer", REVIEW_AUDIT_MODEL="reader")
    @patch("synthesis.invoke")
    def test_isolation(self, invoke):
        invoke.return_value = json.dumps({"reviews": [verdict(i) for i in range(1, 7)]})
        original = {**controls(), "fingerprints": fingerprints([]), "model": "writer"}
        spec = {"question": "test", "query": "do not rerun", "ai": True, "limit": 8}
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.dict(app.config, TESTING=True, DATABASE=tmp + "/db"),
        ):
            with app.app_context():
                conn = research.setup(db())
                with conn:
                    conn.execute(
                        "INSERT INTO jobs(project,status,spec,result) VALUES(?,?,?,?)",
                        ("默认课题", "done", json.dumps(spec), json.dumps(original)),
                    )
            client = app.test_client()
            for request in [
                {"audit": 0},
                {"audit": True},
                {"audit": 1, "query": "bad"},
                {"audit": 1, "reviewer": "unconfigured"},
                {"audit": -1},
            ]:
                self.assertEqual(
                    client.post("/research/jobs", json=request).status_code, 400
                )
            self.assertEqual(
                client.post(
                    "/research/jobs?project=other", json={"audit": 1}
                ).status_code,
                400,
            )
            self.assertEqual(
                client.post(
                    "/research/watch", json={"audit": 1, "enabled": True}
                ).status_code,
                400,
            )
            self.assertEqual(
                client.post("/research/jobs", json={"audit": 1}).status_code, 202
            )
            with app.app_context(), patch("pubmed.search") as search:
                app.extensions["research_step"](db())
                search.assert_not_called()
            self.assertEqual(client.get("/research/jobs/1").json["result"], original)
            output = client.get("/research/jobs/2").json["result"]
            self.assertEqual(output["audit"]["source"], 1)
            self.assertEqual(output["audit"]["model"], "reader")
            self.assertEqual(invoke.call_args.kwargs["model"], "reader")
            self.assertEqual(
                client.post("/research/jobs", json={"audit": 2}).status_code, 400
            )
            with app.test_request_context("/"):
                app.preprocess_request()
                self.assertEqual(
                    research.previous(db(), "默认课题", "test", True)["id"], 1
                )

    def test_no_unrelated_material(self):
        report = copy.deepcopy(controls())
        report["claims"] = report["claims"][:1]
        report["note"] = "private"
        self.assertNotIn("private", json.dumps(audit.packet(report)))
        self.assertEqual(list(audit.packet(report)["quotes"]), ["DEMO1:1:1"])


class TestModelCalls(unittest.TestCase):
    @patch.dict(os.environ, REVIEW_PROTOCOL="responses", REVIEW_MODEL="writer")
    @patch("synthesis.requests.post")
    def test_stream_metadata(self, post):
        response = post.return_value.__enter__.return_value
        response.iter_lines.return_value = [
            b'data: {"type":"response.output_text.delta","delta":"ok"}',
            b'data: {"type":"response.completed","response":{"status":"completed","model":"actual","usage":{"input_tokens":8,"other":"ignored"}}}',
        ]
        meta = {}
        self.assertEqual(audit.synthesis.invoke([], model="selected", meta=meta), "ok")
        self.assertEqual(post.call_args.kwargs["json"]["model"], "selected")
        self.assertEqual(meta, {"served_model": "actual", "usage": {"input_tokens": 8}})

    @patch("synthesis.requests.post")
    def test_no_fallback(self, post):
        response = post.return_value.__enter__.return_value
        response.status_code = 429
        response.raise_for_status.side_effect = audit.synthesis.requests.HTTPError(
            response=response
        )
        with self.assertRaisesRegex(ValueError, "429"):
            audit.synthesis.invoke([], model="limited")
        self.assertEqual(post.call_count, 1)
