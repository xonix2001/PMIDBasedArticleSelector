"""Resolve open articles by PMID and extract bounded, traceable PMC JATS passages."""

import re
from collections import defaultdict
from urllib.parse import urlencode
from xml.etree.ElementTree import ParseError

import pubmed
from defusedxml import ElementTree
from defusedxml.common import DefusedXmlException
from network import digest

SEARCH = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?"
MAX_PAPERS = 8
MAX_CHARS = 22000
# Accept explicit licenses in article-level permissions, never a URL in body text.
CC = re.compile(
    r"https?://(?:www\.)?creativecommons\.org/(licenses/by(?:-nc)?(?:-nd|-sa)?|publicdomain/zero)/(\d+\.\d+)/?(?:deed(?:\.[a-zA-Z-]+)?)?$",
    re.IGNORECASE,
)
METHODS = re.compile(
    r"\b(methods?|materials?|participants?|patients?|sample|subjects?|design)\b",
    re.IGNORECASE,
)
RESULTS = re.compile(r"\b(results?|findings?|outcomes?)\b", re.IGNORECASE)
LIMITS = re.compile(
    r"\b(limitations?|caveats?|limited by|we cannot|should be interpreted)\b",
    re.IGNORECASE,
)


def _license(meta):
    found = set()
    for node in meta.findall("./permissions/license"):
        for item in node.iter():
            urls = [item.get("{http://www.w3.org/1999/xlink}href", "")]
            if item.tag.split("}")[-1] in ("license_ref", "ext-link"):
                urls.append((item.text or "").strip())
            for url in urls:
                if match := CC.fullmatch(url.strip()):
                    path, version = match.groups()
                    name = path.split("/")[-1].upper()
                    found.add(
                        ("CC0" if name == "ZERO" else "CC " + name) + " " + version
                    )
    return found.pop() if len(found) == 1 else ""


def _clean(node):
    return " ".join(pubmed.text(node).split())


def _inline(node):
    """Preserve script boundaries and tails. Never fuse a reference number with a measurement."""
    parts = [node.text or ""]
    for child in node:
        if child.tag in ("fig", "table-wrap", "supplementary-material", "fn"):
            text = " "
        else:
            text = _inline(child)
            if child.tag == "xref" and child.get("ref-type") == "bibr":
                text = "[" + text + "]"
            elif child.tag in ("sup", "sub"):
                sign = "^" if child.tag == "sup" else "_"
                text = f"{sign}({text})"
        parts.extend((text, child.tail or ""))
    return "".join(parts)


def paragraphs(node, sections=()):
    """Only narrative paragraphs, in document order. Never descend into tables/figures."""
    for child in node:
        if child.tag == "sec":
            kind = child.get("sec-type", "")
            if kind in ("supplementary-material", "ref-list", "ack", "app"):
                continue
            label = _clean(child.find("title")) or kind
            yield from paragraphs(child, (*sections, label) if label else sections)
        elif child.tag == "p":
            if any(el.tag in ("inline-formula", "disp-formula") for el in child.iter()):
                continue
            if text := " ".join(_inline(child).split()):
                yield " / ".join(sections) or "正文", text


def _priority(item):
    _, (heading, text) = item
    if LIMITS.search(heading) or LIMITS.search(text):
        return 0
    if METHODS.search(heading) and re.search(
        r"participants?|patients?|subjects?|sample|aged?\b",
        heading + " " + text,
        re.IGNORECASE,
    ):
        return 1
    if RESULTS.search(heading):
        return 2
    if METHODS.search(heading):
        return 3
    if "discussion" in heading.lower():
        return 4
    return 5


def _select(paras):
    # Reserve space for outcomes even in long methods sections.
    remaining = MAX_CHARS
    methods = MAX_CHARS // 4
    chosen = {}
    for entry in sorted(enumerate(paras, 1), key=_priority):
        n, (section, text) = entry
        size = len(text) + len(section)
        if len(text) > 5000 or len(section) > 500 or size > remaining:
            continue
        if _priority(entry) == 1:
            if size > methods:
                continue
            methods -= size
        chosen[n] = (section, text)
        remaining -= size
    return sorted(chosen.items())


def sentence_spans(context):
    # Keep original Unicode offsets. Avoid splitting common figure and citation abbreviations.
    start = 0
    i = 0
    for end in re.finditer(r"(?<=[.!?。！？])(?=\s)|\Z", context):
        if re.search(
            r"\b(?:[Ff]igs?|al|e\.g|i\.e|vs|Eq|Dr|[Nn]o)\.$",
            context[start : end.start()],
        ) and end.start() < len(context):
            continue
        i += 1
        yield i, start, end.start()
        start = end.start() + 1


def _passages(paper, info, paras):
    chosen = _select(paras)
    info.update(
        total_paragraphs=len(paras),
        included_paragraphs=len(chosen),
        fulltext_hash=digest(paras),
    )
    lines = {}
    for n, (section, context) in chosen:
        for i, start, end in sentence_spans(context):
            key = f"{info['pmid']}:body:{n}:{i}"
            lines[key] = {
                "pmid": info["pmid"],
                "title": paper["title"],
                "paragraph": n,
                "quote": context[start:end],
                "start": start,
                "end": end,
                "context": context,
                "source": "pmc",
                "section": section,
                **{k: info[k] for k in ("pmcid", "license", "fulltext_hash")},
            }
    if lines:
        info.update(status="included", reason="已选取 PMC 正文段落。")
    else:
        info.update(status="unavailable", reason="没有可用的叙述性正文段落。")
    return lines


def _candidates(ids):
    if not 1 <= len(ids) <= MAX_PAPERS or any(
        not re.fullmatch(r"[1-9][0-9]{0,8}", k) for k in ids
    ):
        raise ValueError("请提供 1–8 篇实证论文的 PMID")
    term = "SRC:MED AND (" + " OR ".join("EXT_ID:" + k for k in ids) + ")"
    result = pubmed.get(SEARCH + urlencode({"query": term, "format": "json"})).json()
    rows = defaultdict(list)
    for hit in result["resultList"]["result"]:
        if hit.get("source") == "MED" and hit.get("pmid") in ids:
            rows[hit["pmid"]].append(hit)
    candidates = {}
    for k in ids:
        info = candidates[k] = {
            "pmid": k,
            "status": "unavailable",
            "reason": "未找到可用的开放正文。",
        }
        if not rows[k]:
            continue
        if len(rows[k]) != 1:
            info.update(status="error", reason="Europe PMC 返回多个对应记录。")
            continue
        hit = rows[k][0]
        if re.fullmatch(r"PMC[1-9][0-9]{0,11}", hit.get("pmcid") or ""):
            info["pmcid"] = hit["pmcid"]
            if hit.get("isOpenAccess") == "Y":
                info.update(status="pending", reason="")
    return candidates


def fetch(papers):
    """Return coverage and source lines, keyed by PMID. Only submit empirical PMIDs."""
    info = _candidates(papers)
    ids = [item["pmcid"][3:] for item in info.values() if item["status"] == "pending"]
    bank = {}
    if not ids:
        return info, bank
    xml = pubmed.ncbi("efetch", db="pmc", id=",".join(ids), retmode="xml").content
    if len(xml) > 32 * 1024 * 1024:
        raise ValueError("PMC 正文数据过大，请缩小样本")
    try:
        root = ElementTree.fromstring(xml)
    except (ParseError, DefusedXmlException):
        raise ValueError("PMC 正文 XML 无法安全解析") from None
    if root.tag != "pmc-articleset":
        raise ValueError("PMC 正文接口返回异常")
    indexed = defaultdict(list)
    for article in root.findall("article"):
        meta = article.find("front/article-meta")
        if meta is None:
            continue
        pmids = {_clean(x) for x in meta.findall("article-id[@pub-id-type='pmid']")}
        pmcids = {
            "PMC" + _clean(x).removeprefix("PMC")
            for x in meta.findall("article-id")
            if x.get("pub-id-type") in ("pmc", "pmcid")
        }
        if len(pmids) == len(pmcids) == 1:
            indexed[pmids.pop(), pmcids.pop()].append((article, meta))
    for k, item in info.items():
        if item["status"] != "pending":
            continue
        matches = indexed[k, item["pmcid"]]
        if len(matches) != 1:
            item.update(
                status="error", reason="PMC 正文缺失或无法唯一核对 PMID 与 PMCID。"
            )
            continue
        article, meta = matches[0]
        item["license"] = _license(meta)
        if (
            article.get("article-type")
            in ("retraction", "correction", "expression-of-concern")
            or meta.find("related-article[@related-article-type='retraction-forward']")
            is not None
        ):
            item.update(
                status="error",
                publication_risk=True,
                reason="正文有出版风险标识，请核对原记录。",
            )
            continue
        if not item["license"].startswith(("CC BY ", "CC0 ")):
            item.update(
                status="skipped", reason="仅自动处理明确标为 CC BY 或 CC0 的正文。"
            )
            continue
        body = article.find("body")
        bank.update(
            _passages(
                papers[k], item, list(paragraphs(body)) if body is not None else []
            )
        )
    return info, bank
