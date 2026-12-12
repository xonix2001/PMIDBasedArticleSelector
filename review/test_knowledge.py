import io
import json
import os
import tempfile
import unittest
from copy import deepcopy
from unittest.mock import patch

import knowledge
import research
from app import app, db
from openpyxl import load_workbook
from test_research import paper


def field(text, *ids):
    return {"text": text, "refs": [f"{n}:1:2" for n in ids]}


def extraction(ids):
    rows = []
    for k in ids:
        fields = dict.fromkeys(knowledge.FIELDS)
        fields.update(question=field("研究问题", k), result=field("结果", k))
        rows.append({"pmid": str(k), "kind": "实证结果", "fields": fields})
    return {"studies": rows}


def comparisons():
    return {
        "hypotheses": [
            {
                "text": "待检验假设",
                "links": [
                    {"pmid": str(n), "refs": [f"{n}:1:2"], "stance": "条件不同"}
                    for n in (1, 2)
                ],
                "discussion": field("结果存在差异", 1, 2),
                "gap": field("两者可比吗？", 2),
            }
        ]
    }


class TestGuards(unittest.TestCase):
    def setUp(self):
        self.docs, self.bank = knowledge.prepare(
            [paper(n) for n in (1, 2, 3)], ["1", "2", "3"]
        )
        self.raw = extraction([1, 2, 3])

    def test_local_anchors(self):
        for value in [
            field("跨文献引用", 2),
            field("missing"),
            {"text": "缺少来源", "refs": ["1:8:9"]},
        ]:
            self.raw["studies"][0]["fields"]["result"] = value
            with self.assertRaises(ValueError):
                knowledge.validate_studies(self.raw, self.docs)

    def test_statistic_literal(self):
        self.docs[0]["sentences"]["1:1:2"] = "Difference (p = 0.22)."
        f = self.raw["studies"][0]["fields"]
        f["statistics"] = field("p = 0.02", 1)
        with self.assertRaises(ValueError):
            knowledge.validate_studies(self.raw, self.docs)
        f["statistics"] = field("p = 0.22", 1)
        knowledge.validate_studies(self.raw, self.docs)

    def test_protocol_not_evidence(self):
        self.docs[0]["fixed_kind"] = knowledge.fixed_kind(
            {**paper(1), "types": "Clinical Trial Protocol · Journal Article"}
        )
        with self.assertRaises(ValueError):
            knowledge.validate_studies(self.raw, self.docs)
        row = self.raw["studies"][0]
        row["kind"] = "研究方案"
        with self.assertRaises(ValueError):
            knowledge.validate_studies(self.raw, self.docs)
        row["fields"]["result"] = None
        studies = knowledge.validate_studies(self.raw, self.docs)
        self.assertNotIn("1", knowledge.comparable(studies, self.bank))

    def test_relationship_scoping(self):
        studies = knowledge.validate_studies(self.raw, self.docs)
        packets = knowledge.comparable(studies, self.bank)
        for change in [
            {"links": [{"pmid": "1", "stance": "支持", "refs": ["1:1:2"]}] * 2},
            {"gap": field("引用未参与研究", 3)},
            {"discussion": field("单篇", 1)},
        ]:
            data = comparisons()
            data["hypotheses"][0].update(change)
            with self.assertRaises(ValueError):
                knowledge.validate_hypotheses(data, packets, self.bank)
        data = comparisons()
        data["hypotheses"][0]["links"][0]["refs"] = ["2:1:2"]
        with self.assertRaises(ValueError):
            knowledge.validate_hypotheses(data, packets, self.bank)

    @patch("synthesis.invoke")
    def test_batching(self, invoke):
        docs = [paper(i) for i in range(1, 10)]
        invoke.side_effect = [
            json.dumps(extraction(range(1, 9))),
            json.dumps(extraction([9])),
            json.dumps(comparisons()),
        ]
        data = knowledge.build(docs, [p["pmid"] for p in docs], "question", "mock")
        self.assertEqual(len(data["studies"]), 9)
        self.assertEqual(invoke.call_count, 3)


@patch.dict(os.environ, REVIEW_MODEL="mock")
class TestEvidenceJobs(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        config = patch.dict(app.config, TESTING=True, DATABASE=tmp.name + "/db")
        config.start()
        self.addCleanup(config.stop)
        self.client = app.test_client()
        self.records = {str(n): paper(n) for n in (1, 2)}
        with patch("pubmed.fetch", return_value=self.records):
            self.client.post("/import", json={"mode": "PMID", "query": "1,2"})
        self.spec = {"question": "memory", "limit": 2, "evidence": True}

    def submit(self, spec):
        r = self.client.post("/research/jobs", json=spec)
        self.assertEqual(r.status_code, 202)
        with app.app_context():
            self.assertTrue(app.extensions["research_step"](research.setup(db())))
        return self.client.get(f"/research/jobs/{r.json['id']}").json

    @patch("synthesis.invoke")
    def test_checkpoint_and_scope(self, invoke):
        invoke.side_effect = [
            json.dumps(extraction([1, 2])),
            ValueError("interrupted"),
            json.dumps(comparisons()),
        ]
        self.assertEqual(self.submit(self.spec)["status"], "failed")
        retry = self.submit(self.spec)
        self.assertEqual(retry["result"]["knowledge"]["reused_batches"], 1)
        self.assertEqual(
            self.submit(self.spec)["result"]["knowledge"]["reused"], retry["id"]
        )
        self.assertEqual(invoke.call_count, 3)
        with app.app_context(), db() as conn:
            self.assertEqual(
                conn.execute("SELECT count(*) FROM extracted").fetchone()[0], 1
            )
            self.assertEqual(research.previous(conn, "默认课题", "memory", True), {})
        url = f"/research/jobs/{retry['id']}/evidence.xlsx"
        self.assertEqual(self.client.get(url + "?project=X").status_code, 404)
        book = load_workbook(io.BytesIO(self.client.get(url).data))
        self.assertEqual(book["研究提取"].max_row, 15)

    @patch("synthesis.invoke")
    def test_discussion_audit(self, invoke):
        reviews = {
            "reviews": [
                {
                    "id": 1,
                    "verdict": "部分支持",
                    "reason": "条件不同",
                    "revision": "重新限定",
                    "refs": ["2:1:2"],
                }
            ]
        }
        invoke.side_effect = [
            json.dumps(extraction([1, 2])),
            json.dumps(comparisons()),
            json.dumps(reviews),
        ]
        original = self.submit(self.spec)
        checked = self.submit({"audit": original["id"]})
        data = checked["result"]
        self.assertEqual(data["audit"]["scope"], "discussion")
        self.assertEqual(data["audit"]["flagged"], 1)
        self.assertEqual(data["knowledge"], original["result"]["knowledge"])
        self.assertEqual(
            self.client.post(
                "/research/jobs", json={"audit": checked["id"]}
            ).status_code,
            400,
        )
        packet = json.loads(invoke.call_args.args[0][1]["content"])
        self.assertEqual(packet["claims"][0]["text"], "结果存在差异")
        self.assertNotIn("hypotheses", packet)

    @patch("synthesis.invoke")
    def test_no_audit_without_hypotheses(self, invoke):
        invoke.side_effect = [
            json.dumps(extraction([1, 2])),
            json.dumps({"hypotheses": []}),
        ]
        job = self.submit(self.spec)
        self.assertEqual(
            self.client.post("/research/jobs", json={"audit": job["id"]}).status_code,
            400,
        )

    @patch("synthesis.invoke")
    def test_original_and_drift(self, invoke):
        invoke.side_effect = [
            json.dumps({"claims": []}),
            json.dumps(extraction([1, 2])),
            json.dumps(comparisons()),
        ]
        src = self.submit({"ai": True, "question": "test"})
        derived = {"evidence_from": src["id"]}
        self.assertEqual(
            self.client.post(
                "/research/jobs?project=elsewhere", json=derived
            ).status_code,
            400,
        )
        for extra in [{"ai": False}, {"query": "bad"}, {"evidence_from": True}]:
            self.assertEqual(
                self.client.post(
                    "/research/jobs", json={**derived, **extra}
                ).status_code,
                400,
            )
        with patch("pubmed.search") as search:
            result = self.submit(derived)
            search.assert_not_called()
        self.assertEqual(result["result"]["sample"], src["result"]["sample"])
        self.assertEqual(result["result"]["knowledge"]["source"], src["id"])
        restored = self.client.get("/research/jobs/" + str(src["id"])).json
        self.assertEqual(src, restored)
        changed = deepcopy(self.records)
        changed["1"]["abstract"] = "Changed."
        with patch("pubmed.fetch", return_value=changed):
            self.client.post("/import", json={"mode": "PMID", "query": "1,2"})
        self.assertEqual(self.submit(derived)["status"], "failed")
        self.assertEqual(invoke.call_count, 3)

    def test_watch_requires_opt_in(self):
        self.assertEqual(
            self.client.post(
                "/research/watch", json={**self.spec, "query": "test", "enabled": True}
            ).status_code,
            400,
        )
        self.assertEqual(
            self.client.post(
                "/research/jobs", json={**self.spec, "ai": False}
            ).status_code,
            400,
        )
