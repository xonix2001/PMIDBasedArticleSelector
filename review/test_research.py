import os
import tempfile
import unittest
from unittest.mock import patch

from app import app, db
from network import network
from research import setup
from synthesis import evidence, select, validate


def paper(i):
    return {
        "pmid": str(i),
        "title": f"Memory {i}",
        "abstract": "Sleep matters. More results.\n\nData · Three.",
        "year": "2024",
        "journal": "Test",
        "refs": ["1"] if i > 1 else [],
        "doi": "",
        "flags": "",
        "decision": "待筛",
        "types": "Trial",
    }


class TestMethods(unittest.TestCase):
    def test_active(self):
        docs = [paper(i) for i in range(1, 16)]
        for p, d in zip(docs, ["纳入", "纳入", "排除", "排除"], strict=False):
            p["decision"] = d
        graph = network(docs, "memory")
        self.assertTrue(graph["trained"])
        self.assertEqual(
            {x["pmid"] for x in graph["queue"]}, {str(i) for i in range(5, 16)}
        )
        self.assertEqual(graph["queue"][3]["reason"], "边界复核")
        self.assertEqual(graph["queue"][4]["reason"], "主题探索")
        self.assertEqual(graph["foundations"][0]["count"], 14)
        docs[1]["flags"] = "已撤稿"
        self.assertEqual(
            [d["pmid"] for d in select(docs, graph, 2, set())[0]],
            ["1", graph["queue"][0]["pmid"]],
        )

    def test_reject_invented_evidence(self):
        bank = evidence(paper(1))
        self.assertEqual(bank["1:2:1"]["quote"], "Data · Three.")
        for kind, refs in [
            ("重点", []),
            ("方向", ["1:2:3"]),
            ("分歧", ["1:1:1", "1:2:1"]),
        ]:
            with self.assertRaises(ValueError):
                validate({"claims": [{"text": "x", "kind": kind, "refs": refs}]}, bank)


@patch.dict(os.environ, REVIEW_MODEL="mock")
class TestWorker(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        app.config.update(TESTING=True, DATABASE=folder.name + "/db")
        self.client = app.test_client()
        self.spec = {"question": "memory", "query": "test", "ai": True}
        self.data = {"1": paper(1)}
        self.ids = ["1"]
        for target, value in [
            ("pubmed.search", (self.ids, 2)),
            ("pubmed.fetch", self.data),
        ]:
            mock = patch(target, return_value=value)
            mock.start()
            self.addCleanup(mock.stop)

    def step(self):
        with app.app_context():
            self.assertTrue(app.extensions["research_step"](setup(db())))

    def submit(self):
        r = self.client.post("/research/jobs", json=self.spec)
        self.assertEqual(r.status_code, 202)
        self.assertEqual(
            self.client.post("/research/jobs", json=self.spec).status_code, 409
        )
        self.step()
        return self.client.get("/research/jobs/" + str(r.json["id"])).json

    @patch("synthesis.complete")
    def test_versions(self, model):
        model.return_value = {
            "claims": [{"kind": "重点", "text": "test", "refs": ["1:1:1"]}]
        }
        first = self.submit()
        self.assertEqual(first["status"], "done")
        self.assertEqual(self.submit()["result"]["reused"], first["id"])
        self.assertEqual(model.call_count, 1)
        self.ids.append("2")
        self.data["2"] = paper(2)
        self.data["1"]["flags"] = "已撤稿"
        self.spec["ai"] = False
        update = self.submit()["result"]
        self.assertEqual(update["alerts"][0]["changed"], ["1"])
        self.assertEqual(update["alerts"][0]["related"], ["2"])
        self.assertTrue(self.client.get("/research/jobs/1").json["stale"])
        self.assertEqual(
            self.client.get("/research/jobs/1?project=other").status_code, 404
        )

    @patch("synthesis.complete")
    def test_invalid_model(self, model):
        model.return_value = {
            "claims": [{"kind": "重点", "text": "oops", "refs": ["99:1:1"]}]
        }
        job = self.submit()
        self.assertEqual(job["status"], "failed")
        self.assertIsNone(job["result"])

    @patch("synthesis.complete")
    def test_missing_previous_source(self, model):
        model.return_value = {
            "claims": [{"kind": "重点", "text": "test", "refs": ["1:1:1"]}]
        }
        self.submit()
        self.ids.clear()
        self.data.clear()
        self.spec["ai"] = False
        report = self.submit()["result"]
        self.assertEqual(report["retrieval"]["rechecked"], ["1"])
        self.assertEqual(report["alerts"][0]["missing"], ["1"])
        self.spec["ai"] = True
        self.assertEqual(self.submit()["status"], "failed")
        self.assertEqual(model.call_count, 1)

    def test_watch(self):
        self.client.post(
            "/research/watch", json={**self.spec, "ai": False, "enabled": True}
        )
        with app.app_context(), db() as conn:
            conn.execute("UPDATE watches SET due=0")
        self.step()
        data = self.client.get("/research/jobs").json
        self.assertGreater(data["watch"]["due"], 0)
        self.assertEqual(data["jobs"][0]["status"], "done")
        self.client.post("/research/watch", json={"enabled": False})
        self.assertIsNone(self.client.get("/research/jobs").json["watch"])
