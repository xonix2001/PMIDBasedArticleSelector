import unittest

from evidence_export import FIELDS, workbook
from openpyxl import load_workbook


def sample():
    studies = []
    evidence = {}
    links = []
    for pmid, stance in (("10", "支持"), ("20", "条件不同")):
        ref = f"{pmid}:1:1"
        entry = {
            "pmid": pmid,
            "title": "=1+1",
            "quote": "一句原文",
            "context": "一句原文。",
            "paragraph": 1,
            "start": 0,
            "end": 4,
            "abstract_hash": "a" * 64,
        }
        evidence[ref] = entry
        fields = {key: {"text": "=1+1", "refs": [ref]} for key in FIELDS}
        fields["limitations"] = None
        studies.append(
            {
                "pmid": pmid,
                "title": entry["title"],
                "fields": fields,
                "year": "2024",
                "kind": "实证结果",
                "types": "Trial",
                "flags": "",
            }
        )
        links.append({"pmid": pmid, "stance": stance, "refs": [ref]})
    hypotheses = [
        {
            "text": "假设",
            "links": links,
            "discussion": {"text": "比较", "refs": list(evidence)},
            "gap": None,
        }
    ]
    return {
        "id": 9,
        "spec": {"question": "=2+2", "query": "sleep", "limit": 8},
        "project": "示例",
        "created": "2026",
        "finished": "2026",
        "stale": True,
        "result": {
            "knowledge": {
                "source": 2,
                "model": "test",
                "served_model": "mock",
                "usage": {"input_tokens": 31},
                "studies": studies,
                "hypotheses": hypotheses,
                "evidence": evidence,
            }
        },
    }


class TestEvidenceExport(unittest.TestCase):
    def test_round_trip(self):
        out = workbook(sample())
        self.assertEqual(out.tell(), 0)
        book = load_workbook(out)
        info, studies, comparison, quotes = book.worksheets
        self.assertEqual(studies.max_row, 15)
        self.assertEqual(studies["C8"].value, "未提取")
        self.assertEqual(studies["G2"].value, "实证结果")
        self.assertEqual(comparison["E5"].value, "未提取")
        self.assertEqual(comparison["E3"].hyperlink.location, "'研究提取'!A9")
        self.assertEqual(studies["I9"].hyperlink.location, "'原句索引'!A3")
        self.assertEqual(comparison["F4"].hyperlink.location, "'原句索引'!A2")
        self.assertEqual(comparison["G4"].hyperlink.location, "'原句索引'!A3")
        self.assertEqual(
            quotes["B3"].hyperlink.target, "https://pubmed.ncbi.nlm.nih.gov/20/"
        )
        self.assertEqual(quotes["E3"].value, "一句原文")
        self.assertEqual(quotes["I3"].value, "a" * 64)
        self.assertEqual(studies["C2"].value, "=1+1")
        for sheet in book:
            self.assertFalse(any(c.data_type == "f" for row in sheet for c in row))
        meta = dict(info.values)
        self.assertEqual(meta["服务返回模型"], "mock")
        self.assertEqual(meta["来源综述编号"], 2)
        self.assertEqual(meta["input_tokens"], 31)
        self.assertEqual(meta["导出时状态"], "当前课题已变化")

    def test_long_context_and_empty_hypotheses(self):
        job = sample()
        data = job["result"]["knowledge"]
        data["hypotheses"] = []
        job["project"] = "bad\x00label"
        text = "一句原文。" + "x" * 34000
        data["evidence"]["10:1:1"]["context"] = text
        book = load_workbook(workbook(job))
        quotes = book["原句索引"]
        self.assertEqual(
            "".join(row[5] for row in quotes.values if row[0] == "10:1:1"), text
        )
        self.assertEqual(
            book["研究提取"]["I9"].hyperlink.location, f"'原句索引'!A{quotes.max_row}"
        )
        self.assertEqual(book["假设对照"].max_row, 1)
        self.assertEqual(dict(book["任务概览"].values)["课题"], "bad�label")

    def test_discussion_review(self):
        job = sample()
        hypotheses = job["result"]["knowledge"]["hypotheses"]
        hypotheses.append(
            {
                **hypotheses[0],
                "text": "另一假设",
                "discussion": {"text": "限定条件", "refs": ["20:1:1", "10:1:1"]},
            }
        )
        job["result"]["audit"] = {
            "scope": "discussion",
            "model": "reader",
            "source": 6,
            "served_model": "actual",
            "usage": {"input_tokens": 42},
            "flagged": 1,
            "reviews": [
                {
                    "id": 2,
                    "verdict": "部分支持",
                    "reason": "=42",
                    "revision": "缩小范围",
                    "refs": ["20:1:1", "10:1:1"],
                },
                {
                    "id": 1,
                    "verdict": "支持",
                    "reason": "有依据",
                    "revision": "",
                    "refs": ["10:1:1"],
                },
            ],
        }
        book = load_workbook(workbook(job))
        sheet = book["讨论审稿"]
        self.assertEqual(sheet["A2"].value, "H2")
        self.assertEqual(sheet["A2"].hyperlink.location, "'假设对照'!A8")
        self.assertEqual(book["假设对照"]["A8"].hyperlink.location, "'讨论审稿'!A2")
        self.assertEqual(sheet["C2"].value, "限定条件")
        self.assertEqual(sheet["D2"].data_type, "s")
        self.assertEqual(sheet["D2"].value, "=42")
        self.assertEqual(sheet["E2"].value, "缩小范围")
        self.assertEqual(sheet["F2"].hyperlink.location, "'原句索引'!A3")
        self.assertEqual(sheet["G2"].hyperlink.location, "'原句索引'!A2")
        meta = dict(book["任务概览"].values)
        self.assertEqual(meta["审稿服务返回模型"], "actual")
        self.assertEqual(meta["审稿来源图谱编号"], 6)
        self.assertEqual(meta["审稿 input_tokens"], 42)
        self.assertEqual(meta["input_tokens"], 31)

    def test_fulltext_links_and_audit(self):
        job = sample()
        k = job["result"]["knowledge"]
        ref = "10:body:8:1"
        source = {
            "pmid": "10",
            "pmcid": "PMC1001",
            "license": "CC BY 4.0",
            "fulltext_hash": "b" * 64,
        }
        k["fulltext"] = {
            "source": 5,
            "papers": [
                {
                    **source,
                    "status": "included",
                    "reason": "已提取",
                    "included_paragraphs": 6,
                    "total_paragraphs": 19,
                    "filled": ["limitations"],
                },
                {
                    "pmid": "20",
                    "status": "skipped",
                    "reason": "未授权",
                    "pmcid": "PMC123/../../",
                },
            ],
        }
        k["evidence"][ref] = {
            **source,
            "source": "pmc",
            "paragraph": 8,
            "section": "Discussion",
            "context": "研究局限。",
            "quote": "研究局限",
            "start": 0,
            "end": 4,
            "title": "Study",
        }
        k["studies"][0]["fields"]["limitations"] = {"text": "研究局限", "refs": [ref]}
        k["hypotheses"][0]["discussion"]["refs"].append(ref)
        url = "https://europepmc.org/articles/PMC1001"
        book = load_workbook(workbook(job))
        quotes = book["原句索引"]
        self.assertEqual(quotes["I2"].value, "a" * 64)
        self.assertEqual(quotes["I4"].value, "b" * 64)
        self.assertEqual(quotes["K2"].value, "摘要")
        self.assertEqual(quotes["K4"].value, "正文")
        self.assertEqual(quotes["L4"].hyperlink.target, url)
        self.assertEqual(quotes["M4"].value, "Discussion")
        self.assertEqual(quotes["N4"].value, "CC BY 4.0")
        self.assertEqual(quotes["C4"].value, 8)
        self.assertEqual(book["研究提取"]["I8"].value, "正文")
        self.assertEqual(book["研究提取"]["J8"].hyperlink.location, "'原句索引'!A4")
        coverage = book["全文覆盖"]
        self.assertEqual(coverage["B2"].hyperlink.target, url)
        self.assertEqual(coverage["E2"].value, 6)
        self.assertEqual(coverage["F2"].value, 19)
        self.assertEqual(coverage["J2"].value, "局限")
        self.assertEqual(coverage["J2"].hyperlink.location, "'研究提取'!A8")
        self.assertIsNone(coverage["B3"].hyperlink)
        self.assertEqual(coverage["D3"].value, "未授权")
        self.assertEqual(dict(book["任务概览"].values)["全文增强来源图谱编号"], 5)
        job["result"]["audit"] = {
            "scope": "discussion",
            "source": 7,
            "model": "reader",
            "flagged": 0,
            "reviews": [
                {
                    "id": 1,
                    "verdict": "支持",
                    "reason": "有依据",
                    "revision": "",
                    "refs": [ref],
                }
            ],
        }
        audited = load_workbook(workbook(job))
        self.assertEqual(len(audited.sheetnames), 6)
        self.assertEqual(audited["讨论审稿"]["F2"].hyperlink.location, "'原句索引'!A4")
        self.assertEqual(audited["全文覆盖"]["B2"].hyperlink.target, url)
