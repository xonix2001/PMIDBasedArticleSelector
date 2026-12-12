import os
import re
import threading
import time
import xml.etree.ElementTree as ET
from urllib.parse import quote, urlencode

import requests

lock = threading.Lock()
last = 0.0


def get(url):
    global last
    for attempt in range(3):
        with lock:
            time.sleep(max(0, last + 0.36 - time.monotonic()))
            last = time.monotonic()
        try:
            response = requests.get(url, timeout=(5, 20))
        except (requests.Timeout, requests.ConnectionError):
            if attempt == 2:
                raise
        else:
            if response.status_code not in (429, 500, 502, 503, 504) or attempt == 2:
                response.raise_for_status()
                return response
        time.sleep(2**attempt)


def ncbi(action, **params):
    params.update(tool="PMIDBasedArticleSelector")
    if os.getenv("NCBI_EMAIL"):
        params["email"] = os.environ["NCBI_EMAIL"]
    return get(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
        + action
        + ".fcgi?"
        + urlencode(params, safe=",")
    )


def identifiers(raw):
    raw = re.sub(r"(?i)\bPMID\s*[:：]\s*", "", raw)
    raw = re.sub(r"https://pubmed\.ncbi\.nlm\.nih\.gov/([0-9]+)/?", r"\1", raw)
    ids = re.split(r"[\s,，;；]+", raw.strip().strip("\ufeff"))
    ids = [x for x in ids if x]
    if not ids or any(not re.fullmatch("[1-9][0-9]{0,8}", x) for x in ids):
        raise ValueError("请检查 PMID，支持纯数字、PMID: 编号和 PubMed 链接")
    unique = list(dict.fromkeys(ids))
    if len(unique) > 500:
        raise ValueError("每批最多 500 个不同 PMID，请分批导入")
    return unique, len(ids)


def search(term):
    result = ncbi(
        "esearch", db="pubmed", term=term, retmax=500, sort="pub_date", retmode="json"
    ).json()["esearchresult"]
    if result.get("errorlist") or result.get("warninglist", {}).get("phrasesignored"):
        raise ValueError("PubMed 未识别部分检索条件，请检查字段和短语")
    return result["idlist"], int(result["count"])


def text(node):
    return "" if node is None else "".join(node.itertext()).strip()


def parse(xml):
    root = ET.fromstring(xml)
    if root.tag != "PubmedArticleSet" or root.find("ERROR") is not None:
        raise ValueError("PubMed 返回异常")
    papers = {}
    for node in root.findall("PubmedArticle"):
        citation = node.find("MedlineCitation")
        article = citation.find("Article")
        date = article.find("Journal/JournalIssue/PubDate")
        year = text(date.find("Year")) if date is not None else ""
        if not year and date is not None:
            match = re.search(r"\b\d{4}\b", text(date.find("MedlineDate")))
            year = match[0] if match else ""
        types = [
            text(t) for t in article.findall("PublicationTypeList/PublicationType")
        ]
        flags = [
            t
            for t in types
            if t
            in (
                "Retracted Publication",
                "Retraction of Publication",
                "Expression of Concern",
                "Published Erratum",
            )
        ]
        for item in citation.findall("CommentsCorrectionsList/CommentsCorrections"):
            label = {
                "RetractionIn": "已撤稿",
                "ErratumIn": "有更正",
                "ExpressionOfConcernIn": "有关注声明",
                "UpdateIn": "有更新",
            }.get(item.get("RefType"))
            if label:
                flags.append((label + " " + text(item.find("PMID"))).strip())
        papers[citation.findtext("PMID")] = {
            "title": text(article.find("ArticleTitle"))
            or text(article.find("VernacularTitle")),
            "journal": article.findtext("Journal/Title")
            or article.findtext("Journal/ISOAbbreviation", ""),
            "year": year or article.findtext("ArticleDate/Year", ""),
            "doi": node.findtext("PubmedData/ArticleIdList/ArticleId[@IdType='doi']")
            or article.findtext("ELocationID[@EIdType='doi']", ""),
            "abstract": "\n\n".join(
                (a.get("Label") + " · " if a.get("Label") else "") + text(a)
                for a in article.findall("Abstract/AbstractText")
            ),
            "refs": list(
                dict.fromkeys(
                    a.text
                    for a in node.findall(
                        "PubmedData/ReferenceList//ArticleId[@IdType='pubmed']"
                    )
                    if a.text and a.text.isdigit()
                )
            ),
            "types": " · ".join(types),
            "flags": " · ".join(flags),
        }
    return papers


def fetch(ids):
    papers = {}
    for i in range(0, len(ids), 100):
        batch = ids[i : i + 100]
        papers.update(
            parse(
                ncbi("efetch", db="pubmed", id=",".join(batch), retmode="xml").content
            )
        )
    return {k: papers[k] for k in ids if k in papers}


def citations(doi):
    data = get("https://api.crossref.org/works/" + quote(doi, safe="/")).json()
    return data["message"]["is-referenced-by-count"]
