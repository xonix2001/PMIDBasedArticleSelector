"""Re-resolve a completed report's citations against current public records, without inference."""

import json
import re
import sys
from collections import Counter, defaultdict
from datetime import UTC, datetime
from xml.etree.ElementTree import ParseError

import audit
import knowledge
import pmc
import pubmed
import requests
import synthesis


def _uses(report, graph, bank):
    """Validate relations first. Annotate each anchor with every item that relies on it."""
    uses = defaultdict(list)

    def add(item, label):
        if item:
            for ref in item["refs"]:
                uses[ref].append(label)

    if graph:
        if [s["pmid"] for s in graph["studies"]] != report["sample"]:
            raise ValueError("研究列表与样本不一致")
        docs = []
        rows = []
        for s in graph["studies"]:
            k = s["pmid"]
            docs.append(
                {
                    **s,
                    "fixed_kind": knowledge.fixed_kind(s),
                    "sentences": {
                        r: e["quote"] for r, e in bank.items() if e["pmid"] == k
                    },
                }
            )
            rows.append({name: s[name] for name in ("pmid", "kind", "fields")})
            for name, field in s["fields"].items():
                add(field, f"study/{k}/{name}")
        studies = knowledge.validate_studies({"studies": rows}, docs)
        hypotheses = knowledge.validate_hypotheses(
            {"hypotheses": graph["hypotheses"]},
            knowledge.comparable(studies, bank),
            bank,
        )
        for i, h in enumerate(hypotheses, 1):
            for link in h["links"]:
                add(link, f"hypothesis/{i}/link/{link['pmid']}")
            for key in ("discussion", "gap"):
                add(h[key], f"hypothesis/{i}/{key}")
    else:
        for i, c in enumerate(synthesis.validate(report, bank), 1):
            add(c, f"claim/{i}")
    if "audit" in report:
        for r in audit.validate(report["audit"], audit.packet(report)["claims"]):
            add(r, f"audit/{r['id']}")
    if uses.keys() != bank.keys():
        raise ValueError("原句索引与被引用的证据不一致")
    return uses


def _match(ref, old, current, available, records):
    k = old["pmid"]
    if k not in records:
        return "record_missing"
    if any(
        flag in records[k]["flags"]
        for flag in ("已撤稿", "Retracted Publication", "Retraction of Publication")
    ):
        return "retracted"
    body = ":body:" in ref
    if body and available.get(k, {}).get("status") != "included":
        return "body_unavailable"
    entry = current.get(ref)
    if not entry:
        return "anchor_missing"
    if entry["quote"] != old["quote"]:
        return "quote_changed"
    if any(
        entry.get(key) != old.get(key)
        for key in (
            "paragraph",
            "context",
            "start",
            "end",
            "pmcid",
            "section",
            "license",
            "source",
        )
    ):
        return "context_changed"
    hash_key = "fulltext_hash" if body else "abstract_hash"
    if entry[hash_key] != old[hash_key] or entry["title"] != old["title"]:
        return "source_changed"
    return "match"


def verify(job):
    if job["status"] != "done" or not job.get("result"):
        raise ValueError("仅支持已完成的综述、证据图谱或审稿")
    report = job["result"]
    graph = report.get("knowledge", {})
    bank = (graph or report).get("evidence", {})
    ids = report.get("sample", [])
    if (
        not bank
        or not 1 <= len(ids) <= 24
        or any(not re.fullmatch("[1-9][0-9]{0,8}", k) for k in ids)
    ):
        raise ValueError("缺少可核验的引用，或样本无效")
    uses = _uses(report, graph, bank)
    body_ids = set()
    for ref, e in bank.items():
        k = e["pmid"]
        if (
            k not in ids
            or ref.split(":")[0] != k
            or not re.fullmatch(r"[0-9]+:(body:)?[1-9][0-9]*:[1-9][0-9]*", ref)
        ):
            raise ValueError("引用与样本不符")
        if ":body:" in ref:
            body_ids.add(k)
    cited = list(dict.fromkeys(e["pmid"] for e in bank.values()))
    records = pubmed.fetch(cited)
    latest = {}
    for k, p in records.items():
        latest.update(synthesis.evidence({**p, "pmid": k}))
    coverage = {}
    if body_ids:
        coverage, body = pmc.fetch(
            {
                k: {"title": records.get(k, {}).get("title", "")}
                for k in cited
                if k in body_ids
            }
        )
        latest.update(body)
    refs = {
        r: {"status": _match(r, e, latest, coverage, records), "uses": uses[r]}
        for r, e in bank.items()
    }
    counts = Counter(item["status"] for item in refs.values())
    flags = {k: p["flags"] for k, p in records.items() if p["flags"]}
    return {
        "job_id": job["id"],
        "checked_at": datetime.now(UTC).isoformat(timespec="seconds"),
        "all_matched": counts["match"] == len(refs),
        "counts": dict(counts),
        "cited_papers": len(cited),
        "body_quotes": sum(":body:" in r for r in bank),
        "publication_flags": flags,
        "refs": refs,
    }


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "snapshot",
        type=argparse.FileType("r", encoding="utf-8"),
        help="Research job JSON. Sends PMIDs to PubMed and, for body citations, Europe PMC and PMC.",
    )
    args = parser.parse_args()
    try:
        with args.snapshot as stream:
            result = verify(json.load(stream))
    except (
        OSError,
        requests.RequestException,
        ParseError,
        KeyError,
        ValueError,
        TypeError,
        AttributeError,
        IndexError,
    ):
        print(
            json.dumps(
                {"error": "无法核验，请检查输入快照、引用结构和文献接口"},
                ensure_ascii=False,
            ),
            file=sys.stderr,
        )
        return 2
    print(json.dumps(result, ensure_ascii=False))
    return int(not result["all_matched"])


if __name__ == "__main__":
    sys.exit(main())
