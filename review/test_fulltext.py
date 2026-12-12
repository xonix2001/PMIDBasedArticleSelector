import json
import os
import tempfile
import unittest
from copy import deepcopy
from unittest.mock import patch

import audit
import pmc
import research
import verify
from app import app, db
from test_knowledge import comparisons, extraction
from test_research import paper


def record(pmid="1", pmcid="PMC11", oa="Y"):
    return {"source": "MED", "pmid": pmid, "pmcid": pmcid, "isOpenAccess": oa}


def article(pmid="1", pmcid="PMC11", license_path="licenses/by/4.0/"):
    return f"""<article>
      <front><article-meta>
        <article-id pub-id-type="pmid">{pmid}</article-id>
        <article-id pub-id-type="pmcid">{pmcid}</article-id>
        <permissions><license xmlns:l="urn:ali">
        <l:license_ref>https://creativecommons.org/{license_path}</l:license_ref>
        </license></permissions>
        <abstract><p>NOT ABSTRACT.</p></abstract>
      </article-meta></front>
      <body><sec><title>Results</title>
        <sec><title>Sleep</title>
          <p>See Fig. 2.  💤 Effect <italic>p</italic> = 0.02.</p>
          <table-wrap><table><tr><td><p>NOT TABLE</p></td></tr></table></table-wrap>
          <fig><caption><p>NOT CAPTION</p></caption></fig>
          <p><fig><caption>NOT FIG</caption></fig></p>
        </sec></sec>
        <sec sec-type="supplementary-material"><p>NOT SUPPLEMENT.</p></sec>
        <sec><title>Discussion</title><p>A limitation was selection.</p></sec>
      </body><back><ref-list><ref><p>NOT REFERENCE.</p></ref></ref-list></back>
    </article>"""


def xml(*articles):
    return ("<pmc-articleset>" + "".join(articles) + "</pmc-articleset>").encode()


class TestJats(unittest.TestCase):
    def setUp(self):
        self.papers = {"1": paper(1), "2": paper(2)}
        self.get = self.enterContext(patch("pmc.pubmed.get"))
        self.get.return_value.json.return_value = {
            "resultList": {"result": [record(), record("2", "PMC22", "N")]}
        }
        self.ncbi = self.enterContext(patch("pmc.pubmed.ncbi"))

    def test_alignment_and_anchors(self):
        self.ncbi.return_value.content = xml(article("2", "PMC22"), article())
        info, bank = pmc.fetch(self.papers)
        self.assertEqual(info["1"]["license"], "CC BY 4.0")
        self.assertEqual(info["1"]["total_paragraphs"], 2)
        self.assertEqual(info["2"]["status"], "unavailable")
        self.ncbi.assert_called_once_with("efetch", db="pmc", id="11", retmode="xml")
        self.assertEqual(set(bank), {"1:body:1:1", "1:body:1:2", "1:body:2:1"})
        self.assertEqual(bank["1:body:1:2"]["section"], "Results / Sleep")
        self.assertEqual(bank["1:body:1:2"]["quote"], "💤 Effect p = 0.02.")
        self.assertNotIn("NOT", str(bank))
        for e in bank.values():
            self.assertEqual(e["context"][e["start"] : e["end"]], e["quote"])
            self.assertEqual(e["fulltext_hash"], info["1"]["fulltext_hash"])

    def test_reject_ambiguous_ids_licenses_and_entities(self):
        for body, status in [
            (xml(article("2")), "error"),
            (xml(article("1", "PMC22")), "error"),
            (xml(article(), article()), "error"),
            (xml(article(license_path="licenses/by-nc-nd/4.0/")), "skipped"),
            (xml(article(license_path="")), "skipped"),
            (
                xml(
                    article().replace(
                        "creativecommons.org", "creativecommons.org.example.net"
                    )
                ),
                "skipped",
            ),
        ]:
            self.ncbi.return_value.content = body
            info, bank = pmc.fetch(self.papers)
            self.assertEqual(info["1"]["status"], status)
            self.assertFalse(bank)
        self.ncbi.return_value.content = (
            b'<!DOCTYPE t [<!ENTITY a "abc">]><pmc-articleset>&a;</pmc-articleset>'
        )
        with self.assertRaises(ValueError):
            pmc.fetch(self.papers)

    def test_no_download_for_closed_or_invalid_identity(self):
        for item in [record(oa="N"), record(pmcid="PMC11/22"), record(pmid="3")]:
            self.get.return_value.json.return_value = {"resultList": {"result": [item]}}
            self.assertFalse(pmc.fetch(self.papers)[1])
        self.ncbi.assert_not_called()
        for ids in ({}, {str(i): paper(i) for i in range(1, 10)}, {"1 OR 2": paper(1)}):
            with self.assertRaises(ValueError):
                pmc.fetch(ids)

    def test_script_reference_boundaries_and_float_tails(self):
        raw = article().replace(
            "See Fig. 2.",
            'p = 0.04<xref ref-type="bibr">12</xref>. x<sub>i</sub> = 10<sup>−3</sup>.<fig><caption>Not evidence.</caption></fig> After.',
        )
        self.ncbi.return_value.content = xml(raw)
        _, bank = pmc.fetch(self.papers)
        self.assertEqual(bank["1:body:1:1"]["quote"], "p = 0.04[12].")
        self.assertEqual(bank["1:body:1:2"]["quote"], "x_(i) = 10^(−3).")
        self.assertEqual(bank["1:body:1:3"]["quote"], "After.")
        self.assertNotIn("Not evidence", str(bank))

    def test_select_preserves_absolute_locations(self):
        with patch("pmc.MAX_CHARS", 28):
            chosen = pmc._select(
                [("Intro", "Earlier text."), ("Results", "The outcome.")]
            )
            self.assertEqual(chosen, [(2, ("Results", "The outcome."))])


class TestFulltextJobs(unittest.TestCase):
    def setUp(self):
        self.enterContext(patch.dict(os.environ, REVIEW_MODEL="mock"))
        folder = self.enterContext(tempfile.TemporaryDirectory())
        self.enterContext(patch.dict(app.config, TESTING=True, DATABASE=folder + "/db"))
        self.client = app.test_client()
        papers = {str(i): paper(i) for i in (1, 2)}
        for item in papers.values():
            del item["decision"], item["pmid"]
        with patch("pubmed.fetch", return_value=papers):
            self.client.post("/import", json={"mode": "PMID", "query": "1,2"})
        self.get = self.enterContext(patch("pmc.pubmed.get"))
        self.get.return_value.json.return_value = {"resultList": {"result": [record()]}}
        self.ncbi = self.enterContext(patch("pmc.pubmed.ncbi"))
        self.ncbi.return_value.content = xml(article())
        self.invoke = self.enterContext(patch("synthesis.invoke"))
        self.invoke.side_effect = [
            json.dumps(extraction([1, 2])),
            json.dumps(comparisons()),
        ]
        self.original = self.submit(
            {"question": "memory", "evidence": True, "limit": 2}
        )
        self.spec = {"fulltext_from": self.original["id"]}
        self.invoke.reset_mock()

    def submit(self, body):
        r = self.client.post("/research/jobs", json=body)
        self.assertEqual(r.status_code, 202, r.json)
        with app.app_context():
            self.assertTrue(app.extensions["research_step"](research.setup(db())))
        return self.client.get("/research/jobs/" + str(r.json["id"])).json

    def test_mixed_graph_and_review(self):
        raw = extraction([1])
        fields = raw["studies"][0]["fields"]
        fields["statistics"] = {"text": "p = 0.02", "refs": ["1:body:1:2"]}
        fields["result"] = {"text": "结果来自正文", "refs": ["1:body:1:2"]}
        compare = comparisons()
        item = compare["hypotheses"][0]
        item["links"][0]["refs"] = ["1:body:1:2"]
        item["discussion"]["refs"][0] = "1:body:1:2"
        review = {
            "reviews": [
                {
                    "id": 1,
                    "verdict": "支持",
                    "reason": "一致",
                    "refs": ["1:body:1:2"],
                    "revision": "",
                }
            ]
        }
        self.invoke.side_effect = list(map(json.dumps, [raw, compare, review]))
        full = self.submit(self.spec)
        self.assertEqual(full["status"], "done", full.get("error"))
        graph = full["result"]["knowledge"]
        self.assertEqual(
            graph["studies"][0]["fields"]["question"],
            self.original["result"]["knowledge"]["studies"][0]["fields"]["question"],
        )
        self.assertEqual(
            graph["studies"][1], self.original["result"]["knowledge"]["studies"][1]
        )
        coverage = graph["fulltext"]["papers"][0]
        self.assertEqual(coverage["filled"], ["statistics"])
        self.assertEqual(coverage["revised"], ["result"])
        self.assertEqual(graph["evidence"]["1:body:1:2"]["pmcid"], "PMC11")
        self.assertEqual(
            self.submit(self.spec)["result"]["knowledge"]["reused"], full["id"]
        )
        checked = self.submit({"audit": full["id"]})
        self.assertEqual(checked["result"]["audit"]["flagged"], 0)
        packet = json.loads(self.invoke.call_args.args[0][1]["content"])
        self.assertIn("1:body:1", packet["paragraphs"])
        self.assertEqual(self.invoke.call_count, 3)
        with app.app_context():
            self.assertEqual(
                research.previous(db(), "默认课题", "memory", evidence=True)["id"],
                self.original["id"],
            )
        self.assertEqual(
            self.original,
            self.client.get("/research/jobs/" + str(self.original["id"])).json,
        )
        for job in (full, checked):
            self.assertEqual(
                self.client.post(
                    "/research/jobs", json={"fulltext_from": job["id"]}
                ).status_code,
                400,
            )
        with patch(
            "verify.pubmed.fetch", return_value={str(i): paper(i) for i in (1, 2)}
        ):
            check = verify.verify(checked)
            self.assertTrue(check["all_matched"])
            self.assertIn("audit/1", check["refs"]["1:body:1:2"]["uses"])
            self.ncbi.return_value.content = xml(
                article().replace("selection.", "sample selection.")
            )
            self.assertIn("source_changed", verify.verify(checked)["counts"])
            self.ncbi.return_value.content = xml(article().replace("0.02", "0.21"))
            self.assertIn("quote_changed", verify.verify(checked)["counts"])
            self.ncbi.return_value.content = xml()
            self.assertIn("body_unavailable", verify.verify(checked)["counts"])
        damaged = deepcopy(full["result"])
        damaged["knowledge"]["evidence"]["1:body:1:2"]["source"] = "abstract"
        with self.assertRaises(ValueError):
            audit.packet(damaged)

    def test_no_eligible_fulltext_no_inference(self):
        self.ncbi.return_value.content = xml(
            article(license_path="licenses/by-nd/4.0/")
        )
        graph = self.submit(self.spec)["result"]["knowledge"]
        self.assertEqual(
            graph["studies"], self.original["result"]["knowledge"]["studies"]
        )
        self.assertEqual(graph["calls"], [])
        self.invoke.assert_not_called()

    def test_reject_cross_study_and_fabricated_statistics(self):
        for stats in [
            {"text": "p = 0.02", "refs": ["2:body:1:2"]},
            {"text": "p = 0.03", "refs": ["1:body:1:2"]},
        ]:
            raw = extraction([1])
            raw["studies"][0]["fields"]["statistics"] = stats
            self.invoke.side_effect = [json.dumps(raw)]
            self.assertEqual(self.submit(self.spec)["status"], "failed")

    def test_no_supplement_retains_graph(self):
        raw = extraction([1])
        raw["studies"][0]["fields"] = dict.fromkeys(raw["studies"][0]["fields"])
        self.invoke.side_effect = [json.dumps(raw)]
        graph = self.submit(self.spec)["result"]["knowledge"]
        self.assertEqual(
            graph["hypotheses"], self.original["result"]["knowledge"]["hypotheses"]
        )
        self.assertEqual(
            graph["studies"], self.original["result"]["knowledge"]["studies"]
        )
        self.assertTrue(graph["fulltext"]["unchanged"])
        self.assertEqual(self.invoke.call_count, 1)

    def test_withdrawn_no_abstract_fallback(self):
        raw = article(license_path="licenses/by-nd/4.0/").replace(
            "<permissions>",
            '<related-article related-article-type="retraction-forward"/><permissions>',
        )
        self.ncbi.return_value.content = xml(raw)
        job = self.submit(self.spec)
        self.assertEqual(job["status"], "failed")
        self.assertIn("出版风险", job["error"])
        self.invoke.assert_not_called()

    def test_validate_before_cache(self):
        for field, text, refs in [
            ("statistics", "p = 0.02", ["1:1:2", "1:body:1:2"]),
            ("statistics", "p = 0.05", ["1:body:1:1"]),
        ]:
            self.ncbi.return_value.content = xml(
                article().replace(
                    "See Fig. 2.", "The significance threshold was p = 0.05."
                )
            )
            raw = extraction([1])
            raw["studies"][0]["fields"][field] = {"text": text, "refs": refs}
            self.invoke.side_effect = [json.dumps(raw)]
            job = self.submit(self.spec)
            self.assertEqual(job["status"], "failed")
            with app.app_context():
                self.assertEqual(
                    db().execute("SELECT count(*) FROM extracted").fetchone()[0], 1
                )
        self.assertEqual(self.invoke.call_count, 2)

    def test_unmatched_numbers_are_never_published_or_cached(self):
        raw = extraction([1])
        fields = raw["studies"][0]["fields"]
        fields["population"] = {"text": "9999 人", "refs": ["1:body:1:2"]}
        fields["statistics"] = {"text": "p = 0.02", "refs": ["1:body:1:2"]}
        self.invoke.side_effect = [json.dumps(raw), json.dumps(comparisons())]
        job = self.submit(self.spec)
        graph = job["result"]["knowledge"]
        self.assertEqual(graph["fulltext"]["papers"][0]["rejected"], ["population"])
        self.assertIsNone(graph["studies"][0]["fields"]["population"])
        self.assertEqual(
            graph["studies"][0]["fields"]["statistics"]["text"], "p = 0.02"
        )
        with app.app_context():
            self.assertEqual(
                db().execute("SELECT count(*) FROM extracted").fetchone()[0], 1
            )

    def test_verify_api_uses_only_scoped_snapshot(self):
        path = "/research/jobs/" + str(self.original["id"]) + "/verify"
        with patch(
            "verify.pubmed.fetch", return_value={str(i): paper(i) for i in (1, 2)}
        ) as fetch:
            self.assertEqual(
                self.client.post(path + "?project=elsewhere", json={}).status_code, 404
            )
            self.assertEqual(self.client.post(path, json={"job": 13}).status_code, 400)
            fetch.assert_not_called()
            result = self.client.post(path, json={})
            self.assertTrue(result.json["all_matched"])
            self.assertEqual(result.json["job_id"], self.original["id"])
            self.invoke.assert_not_called()

    def test_recheck_original_against_publications(self):
        papers = {str(i): paper(i) for i in (1, 2)}
        with patch("verify.pubmed.fetch", return_value=papers) as fetch:
            self.assertTrue(verify.verify(self.original)["all_matched"])
            self.assertEqual(set(fetch.call_args.args[0]), {"1", "2"})
            papers["2"]["abstract"] = "Sleep matters. Different."
            papers["1"]["flags"] = "已撤稿"
            check = verify.verify(self.original)
            self.assertFalse(check["all_matched"])
            self.assertEqual(check["counts"], {"retracted": 1, "quote_changed": 1})
            self.assertIn("hypothesis/1/discussion", check["refs"]["2:1:2"]["uses"])
            del papers["2"]
            self.assertIn("record_missing", verify.verify(self.original)["counts"])
        self.invoke.assert_not_called()
        self.get.assert_not_called()

    def test_scope_and_stale(self):
        for path, body in [
            ("jobs?project=other", self.spec),
            ("jobs", {"fulltext_from": True}),
            ("jobs", {**self.spec, "query": "extra"}),
            ("watch", {**self.spec, "enabled": True, "query": "extra"}),
        ]:
            self.assertEqual(
                self.client.post("/research/" + path, json=body).status_code, 400
            )
        queued = self.client.post("/research/jobs", json=self.spec)
        self.assertEqual(queued.status_code, 202)
        self.client.post("/decision/1", json={"decision": "排除", "note": "已复核"})
        with app.app_context():
            app.extensions["research_step"](research.setup(db()))
        job = self.client.get("/research/jobs/" + str(queued.json["id"])).json
        self.assertEqual(job["status"], "failed")
        self.assertEqual(
            self.client.post("/research/jobs", json=self.spec).status_code, 400
        )
        self.get.assert_not_called()
        self.invoke.assert_not_called()
