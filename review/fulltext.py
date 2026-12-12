"""Enrich an immutable evidence graph with open, identity-checked PMC passages."""

import json

import knowledge
import pmc
import synthesis
from network import digest, fingerprints

EXTRACT = (
    knowledge.EXTRACT.replace("独立阅读摘要", "独立阅读摘要与按章节选取的正文段落")
    + """
输入 sentences 同时含摘要和部分正文，sections 为正文段落的章节。编号 PMID:body:段:句 是正文，PMID:段:句 是摘要。原样保留编号。
优先引用本篇正文中直接报告的对象、测量、结果和限制，辨别研究背景、既往文献和本研究。不要将正文局部结果外推到所有被试或所有任务。
每个需要补充的字段必须有正文原句支撑，允许同时引用摘要。没有正文可补充的字段用 null，系统会保留原摘要字段。
statistics 只从结果或报告发现的正文段落选一个与主要结果紧密相关的实际观察统计量，禁止引用方法部分，保留原文空格、大小写和符号，引用一条句子；不得使用方法部分的判定阈值、样本数或文献标号。
limitations 仅限作者明确陈述本研究的局限。区分实测、不显著、探索性和相关性结果，保留适用人群及关键时间条件。
result 只可引用本研究直接报告结果的句子。转述其他研究或同一数据的早先发表结果不算本论文实测。不得将英文数字词转换为阿拉伯数字，逐个核对数字。
正文符号 ^(...) 与 _(...) 分别表示上标与下标，方括号包裹的参考文献编号不属于测量值。"""
)

COMPARE = (
    knowledge.COMPARE
    + """
论文包混合了摘要原句和带 :body: 的正文原句。原样复制编号。不要使用一篇论文转述的其他研究结果。
请形成至多四项有直接依据的讨论。每项只解释一个主要对照，讨论控制在两到三句。优先保留可比的具体结局和必要的限定。
逐句核对 discussion 中每个人群、数字、方法、时间点和比较维度，必须把直接依据逐一放入该讨论自己的 refs。
如缺少某组对应原句，删去这个维度。不要从章节、论文标题或研究卡概括反推引句内容。
假说、机制猜测、可能的原因只能写入 text 或 gap。discussion 只陈述两边原句可直接支持的内容及明确的可比性限制。"""
)


def source(conn, project, jid, rows):
    if type(jid) is not int or not 0 < jid < 2**63:
        raise ValueError("摘要图谱编号无效")
    record = conn.execute(
        "SELECT spec,result FROM jobs WHERE id=? AND project=? AND status='done'",
        (jid, project),
    ).fetchone()
    if not record:
        raise ValueError("未找到已完成的摘要图谱")
    spec, report = map(json.loads, record)
    if not spec.get("evidence") or spec.get("audit") or spec.get("fulltext_from"):
        raise ValueError("请指定未增强的摘要图谱，审稿版本请使用其来源编号")
    studies = report["knowledge"]["studies"]
    if [s["pmid"] for s in studies] != report["sample"] or not 1 <= sum(
        s["kind"] == "实证结果" for s in studies
    ) <= pmc.MAX_PAPERS:
        raise ValueError("全文增强需要 1–8 篇实证结果，请调整图谱样本")
    if fingerprints(rows) != report["fingerprints"]:
        raise ValueError("课题已有变化，请重新构建证据图谱")
    return spec, report


def _document(paper, bank):
    lines = {
        k: e
        for k, e in bank.items()
        if e["pmid"] == paper["pmid"] and e.get("source") == "pmc"
    }
    return {
        **{k: paper[k] for k in ("pmid", "title", "year", "flags", "types")},
        "fixed_kind": "实证结果",
        "sections": {k.rsplit(":", 1)[0]: e["section"] for k, e in lines.items()},
        "sentences": {
            k: e["quote"] for k, e in (synthesis.evidence(paper) | lines).items()
        },
    }


def _update(old, new, bank, info):
    fields = old["fields"].copy()
    info.update(filled=[], revised=[])
    if new.get("rejected"):
        info["rejected"] = new["rejected"]
        info["reason"] += (
            " 以下字段的数字未在引句中逐一匹配，保留原摘要状态。"
            + "、".join(new["rejected"])
        )
    for name, field in new["fields"].items():
        if not field or not any(bank[r].get("source") == "pmc" for r in field["refs"]):
            continue
        info["revised" if fields[name] else "filled"].append(name)
        fields[name] = field
    return {**old, "fields": fields}


def enhance(conn, project, spec, rows):
    source_id = spec["fulltext_from"]
    _, report = source(conn, project, source_id, rows)
    question, model = spec["question"], spec["model"]
    graph = report["knowledge"]
    records = {p["pmid"]: p for p in rows}
    papers = {
        s["pmid"]: records[s["pmid"]]
        for s in graph["studies"]
        if s["kind"] == "实证结果"
    }
    coverage, body = pmc.fetch(papers)
    for k, info in coverage.items():
        if info.get("publication_risk"):
            raise ValueError(
                f"PMID {k} 的 PMC 记录有出版风险标识，暂停比较，请复核原文"
            )
    statuses = [
        coverage.get(
            s["pmid"],
            {
                "pmid": s["pmid"],
                "status": "skipped",
                "reason": "非实证研究，不检索正文。",
            },
        )
        for s in graph["studies"]
    ]
    docs = {
        k: _document(p, body)
        for k, p in papers.items()
        if coverage[k]["status"] == "included"
    }
    signature = digest(
        [
            source_id,
            graph["signature"],
            model,
            EXTRACT,
            COMPARE,
            statuses,
            docs,
        ]
    )
    for row in conn.execute(
        "SELECT id,spec FROM jobs WHERE project=? AND status='done' ORDER BY id DESC",
        (project,),
    ):
        saved_spec = json.loads(row["spec"])
        if saved_spec.get("fulltext_from") != source_id or saved_spec.get("audit"):
            continue
        saved = json.loads(
            conn.execute(
                "SELECT result FROM jobs WHERE project=? AND id=?", (project, row["id"])
            ).fetchone()[0]
        )
        if saved["knowledge"]["signature"] == signature:
            saved["knowledge"]["reused"] = row["id"]
            return saved
    bank = graph["evidence"] | body
    studies = []
    calls = []
    for old in graph["studies"]:
        k = old["pmid"]
        if k not in docs:
            studies.append(old)
            continue
        bank.update(synthesis.evidence(papers[k]))
        updated = knowledge.extract(
            [docs[k]], question, model, calls, (conn, project), EXTRACT
        )[0]
        studies.append(_update(old, updated, bank, coverage[k]))
    if docs:
        output = knowledge.assemble(
            studies,
            bank,
            question,
            model,
            graph["source"],
            calls,
            signature,
            len(docs) - len(calls),
            compare=COMPARE,
            previous_hypotheses=graph["hypotheses"]
            if studies == graph["studies"]
            else None,
        )
    else:
        # No eligible passages. Keep the original claims, avoid a paid comparison.
        output = {
            **graph,
            "signature": signature,
            "calls": [],
            "usage": {},
            "reused": source_id,
        }
    output["fulltext"] = {
        "source": source_id,
        "papers": statuses,
        "unchanged": studies == graph["studies"],
    }
    return {**report, "knowledge": output}
