import io
import os
import tempfile
import unittest
from unittest.mock import patch

import pubmed
from app import app
from openpyxl import load_workbook

XML = """<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>12</PMID>
<Article><Journal><Title>Journal</Title><JournalIssue><PubDate>
<MedlineDate>2021 Dec-2022 Jan</MedlineDate></PubDate></JournalIssue></Journal>
<ArticleTitle>Test <i>title</i></ArticleTitle>
<Abstract><AbstractText Label="Aim">A <b>bold</b> result</AbstractText></Abstract>
</Article><CommentsCorrectionsList><CommentsCorrections RefType="RetractionIn">
<PMID>23</PMID></CommentsCorrections></CommentsCorrectionsList>
</MedlineCitation></PubmedArticle></PubmedArticleSet>"""


class TestReview(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        app.config.update(TESTING=True, DATABASE=tmp.name + "/test.db")
        self.client = app.test_client()
        self.records = pubmed.parse(XML)
        fetch = patch("pubmed.fetch", return_value=self.records)
        self.fetch = fetch.start()
        self.addCleanup(fetch.stop)

    def ingest(self):
        return self.client.post("/import", json={"mode": "PMID", "query": "12,12,34"})

    def state(self):
        return self.client.get("/state").json

    def test_metadata(self):
        r = self.records["12"]
        self.assertEqual(
            (r["year"], r["title"], r["flags"], r["abstract"]),
            ("2021", "Test title", "已撤稿 23", "Aim · A bold result"),
        )

    def test_identifiers(self):
        self.assertEqual(
            pubmed.identifiers("PMID: 123，https://pubmed.ncbi.nlm.nih.gov/123/"),
            (["123"], 2),
        )
        for q in ("12abc", "0", "", ",".join(map(str, range(1, 502)))):
            with self.assertRaises(ValueError):
                pubmed.identifiers(q)

    def test_history(self):
        self.assertEqual(self.ingest().json["added"], 1)
        self.fetch.assert_called_once_with(["12", "34"])
        self.assertEqual(self.state()["runs"][0]["missing"], "34")
        for note, status in [(" ", 400), ("=1+1", 200)]:
            response = self.client.post(
                "/decision/12", json={"decision": "排除", "note": note}
            )
            self.assertEqual(response.status_code, status)
        self.records["12"]["title"] = "Other"
        self.assertEqual(self.ingest().json["added"], 0)
        self.assertEqual(self.state()["runs"][0]["changed"], "12")
        self.assertEqual(self.client.get("/state?project=other").json["papers"], [])
        book = load_workbook(io.BytesIO(self.client.get("/export").data))
        self.assertEqual(book["文献"]["B2"].value, "排除")
        self.assertEqual(book["文献"]["C2"].data_type, "s")
        self.assertEqual(book["筛选历史"].max_row, 2)

    @patch.dict(os.environ, REVIEW_MODEL="test")
    @patch("app.requests.post")
    def test_translation(self, post):
        self.ingest()
        post.return_value.__enter__.return_value.json.return_value = {
            "choices": [{"message": {"content": "译文"}}]
        }
        self.assertTrue(self.client.post("/translate/12/zh", json={}).json["ok"])
        self.assertIn("译文", self.state()["papers"][0]["zh"])
        self.records["12"]["abstract"] = "updated"
        self.ingest()
        self.assertFalse(self.state()["papers"][0]["zh"])

    def test_failed_batch(self):
        self.fetch.side_effect = pubmed.requests.Timeout()
        self.assertEqual(self.ingest().status_code, 502)
        self.assertEqual(self.state()["runs"], [])

    @patch("pubmed.search", return_value=(["12"], 200))
    def test_search(self, search):
        self.client.post("/import", json={"mode": "PubMed", "query": "sleep"})
        self.assertEqual(self.state()["runs"][0]["total"], 200)
