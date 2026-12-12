import json
import os
import sqlite3
import unittest
from unittest.mock import patch

import research_loop as cycle
import synthesis
from network import fingerprints
from test_research import paper


class TestCycle(unittest.TestCase):
    def setUp(self):
        self.enterContext(
            patch.dict(os.environ, REVIEW_MODEL="mock", REVIEW_AUDIT_MODEL="mock")
        )
        self.rows = [paper(1), paper(2)]
        self.conn = sqlite3.connect(":memory:")
        self.addCleanup(self.conn.close)
        self.conn.execute("create table jobs(id,project,status,spec,result)")
        self.claims = [
            {"kind": "重点", "text": "old", "refs": [f"{n}:1:1"]} for n in (1, 2)
        ]
        reviews = [
            {
                "id": i,
                "reason": "gap",
                "revision": "short",
                "verdict": "部分支持",
                "refs": [f"{i}:1:1"],
            }
            for i in (1, 2)
        ]
        self.source = {
            "claims": self.claims,
            "graph": {},
            "fingerprints": fingerprints(self.rows),
            "evidence": {
                f"{i}:1:1": synthesis.evidence(paper(i))[f"{i}:1:1"] for i in (1, 2)
            },
            "audit": {"reviews": reviews, "flagged": 2},
        }
        self.conn.execute(
            "insert into jobs values(1,'X','done',?,?)",
            (json.dumps({"audit": 5}), json.dumps(self.source)),
        )
        self.search = self.enterContext(
            patch("pubmed.search", return_value=([str(i) for i in range(1, 30)], 29))
        )
        self.fetch = self.enterContext(
            patch("pubmed.fetch", return_value={str(i): paper(i) for i in range(3, 20)})
        )
        self.invoke = self.enterContext(patch("synthesis.invoke"))
        self.plan = {"groups": [["targeted memory", "memory"], ["sleep"]]}
        self.reviews = {
            "reviews": [{**r, "revision": "", "verdict": "支持"} for r in reviews]
        }

    def execute(self):
        self.invoke.side_effect = [
            json.dumps(d) for d in [self.plan, {"claims": self.claims}, self.reviews]
        ]
        return cycle.execute(
            self.conn,
            "X",
            {"loop_from": 1, "model": "mock", "question": "memory"},
            self.rows,
        )

    def test_budget_and_scope(self):
        self.claims[0]["refs"].append("3:1:1")
        result = self.execute()
        self.assertEqual(self.invoke.call_count, 3)
        self.assertEqual(len(self.fetch.call_args.args[0]), 18)
        self.assertEqual(result["loop"]["candidates"], list("345678"))
        self.assertEqual(result["loop"]["cited_new"], ["3"])
        self.assertEqual(result["audit"]["flagged"], 0)
        self.assertEqual(result["evidence"]["3:1:1"]["quote"], "Sleep matters.")
        self.assertEqual(
            self.conn.execute("select count(*) from jobs").fetchone()[0], 1
        )

    def test_fallback_without_new_results(self):
        self.search.side_effect = [ValueError("unknown"), (["1", "2"], 2)]
        result = self.execute()
        self.assertIn("未引用", result["loop"]["stop"])
        self.assertNotEqual(result["loop"]["initial_query"], result["loop"]["query"])
        self.fetch.assert_not_called()
        self.assertEqual(self.invoke.call_count, 3)

    def test_cross_claim_rejected(self):
        self.claims[0]["refs"].append("2:1:1")
        with self.assertRaisesRegex(ValueError, "跨条"):
            self.execute()
        self.assertEqual(self.invoke.call_count, 2)

    def test_stale_and_cross_project(self):
        with self.assertRaises(ValueError):
            cycle.source(self.conn, "other", 1, self.rows)
        self.rows[0]["decision"] = "排除"
        with self.assertRaisesRegex(ValueError, "变化"):
            self.execute()
        self.invoke.assert_not_called()
        self.search.assert_not_called()

    def test_recover_neighbor_without_replacing_original(self):
        self.claims[0]["refs"].append("1:1:2")
        result = self.execute()
        change = result["loop"]["items"][0]
        self.assertEqual(change["original_refs"], ["1:1:1"])
        self.assertEqual(change["nearby_refs"], ["1:1:2"])
        self.assertEqual(change["new_refs"], [])
        self.assertEqual(
            result["evidence"]["1:1:2"], synthesis.evidence(paper(1))["1:1:2"]
        )
        self.assertEqual(self.invoke.call_count, 3)
        self.assertNotIn("1:1:2", self.source["evidence"])

    def test_neighbor_scope(self):
        self.claims[0]["refs"].append("2:1:2")
        with self.assertRaisesRegex(ValueError, "跨条"):
            self.execute()
        self.assertEqual(self.invoke.call_count, 2)

    def test_body_sentence_offsets_and_neighborhood(self):
        text = "Fig. 2 shows a result. 💤 A direct comparison. Next. Far."
        ref = "5:body:2:1"
        anchor = {
            "source": "pmc",
            "pmid": "5",
            "paragraph": 2,
            "context": text,
            "start": 0,
            "end": len("Fig. 2 shows a result."),
        }
        neighbors = cycle.neighbors({ref: anchor}, [ref], {ref})
        self.assertEqual(list(neighbors), ["5:body:2:2", "5:body:2:3"])
        e = neighbors["5:body:2:2"]
        self.assertEqual(e["quote"], "💤 A direct comparison.")
        self.assertEqual(text[e["start"] : e["end"]], e["quote"])
        anchor["end"] = 3
        with self.assertRaisesRegex(ValueError, "编号"):
            cycle.neighbors({ref: anchor}, [ref], {ref})

    def test_untrusted_terms(self):
        for term in ("x[au]", "x OR y", "https://example.com", "", False):
            with self.assertRaises(ValueError):
                cycle.query_for({"groups": [[term], ["sleep"]]})
