"""Single-process durable queue. Public web files have no connection to this API."""

import json
import os
import threading
import time
from xml.etree.ElementTree import ParseError

import audit
import evidence_export
import fulltext
import knowledge
import pubmed
import requests
import research_loop
import verify
from flask import abort, g, make_response, render_template, request, send_file
from network import digest, fingerprints, network
from synthesis import SYSTEM, changes, select, synthesize

SCHEMA = """
CREATE TABLE IF NOT EXISTS jobs(
 id INTEGER PRIMARY KEY, project TEXT NOT NULL, created TEXT, finished TEXT,
 status TEXT, spec TEXT, result TEXT, error TEXT);
CREATE UNIQUE INDEX IF NOT EXISTS one_active ON jobs(project) WHERE status IN ('queued','running');
CREATE TABLE IF NOT EXISTS extracted(project TEXT, signature TEXT, payload TEXT, PRIMARY KEY(project,signature));
CREATE TABLE IF NOT EXISTS watches(project TEXT PRIMARY KEY,spec TEXT,due REAL);
"""
wake = threading.Event()


def setup(conn):
    conn.executescript(SCHEMA)
    return conn


def clean(body):
    if not isinstance(body, dict):
        raise ValueError()  # noqa: TRY004
    question = body.get("question", "")
    query = body.get("query", "")
    limit = body.get("limit", 8)
    extract = body.get("evidence", False)
    ai = body.get("ai", extract)
    if not (
        isinstance(question, str)
        and len(question) <= 600
        and isinstance(query, str)
        and len(query) <= 1500
        and type(limit) is int
        and 1 <= limit <= 24
        and type(ai) is bool
        and type(extract) is bool
        and (not extract or ai)
    ):
        raise ValueError()
    if ai and (not question.strip() or not os.getenv("REVIEW_MODEL")):
        raise ValueError()
    return {
        "question": question.strip(),
        "query": query.strip(),
        "limit": limit,
        "ai": ai,
        **({"evidence": True, "model": os.environ["REVIEW_MODEL"]} if extract else {}),
    }


def enqueue(conn, project, spec, stamp):
    with conn:
        cur = conn.execute(
            "INSERT OR IGNORE INTO jobs(project,created,status,spec) VALUES(?,?,'queued',?)",
            (project, stamp, json.dumps(spec, ensure_ascii=False)),
        )
    if cur.rowcount:
        wake.set()
        return cur.lastrowid
    return None


def previous(conn, project, question, ai=False, *, evidence=False):
    for r in conn.execute(
        "SELECT id,spec,result FROM jobs WHERE project=? AND status='done' ORDER BY id DESC",
        (project,),
    ):
        spec = json.loads(r["spec"])
        if (
            spec.get("audit")
            or spec.get("loop_from")
            or spec.get("fulltext_from")
            or bool(spec.get("evidence")) != evidence
        ):
            continue
        if spec["question"] == question and (not ai or spec["ai"]):
            return {"id": r["id"], **json.loads(r["result"])}
    return {}


def execute(conn, spec, get_papers, save):
    if spec.get("loop_from"):
        if spec["model"] != os.getenv("REVIEW_MODEL"):
            raise ValueError("任务模型配置已改变，请重新提交")
        return research_loop.execute(conn, g.project, spec, get_papers())
    if spec.get("audit"):
        _, report = audit.source(conn, g.project, spec["audit"])
        return {
            **report,
            "audit": audit.review(report, spec["audit"], spec.get("reviewer")),
        }
    query = spec["query"]
    question = spec["question"]
    extract = spec.get("evidence", False)
    last = previous(conn, g.project, question, evidence=extract)
    if extract and spec["model"] != os.getenv("REVIEW_MODEL"):
        raise ValueError("任务模型配置已改变，请重新提交")
    if spec.get("fulltext_from"):
        return fulltext.enhance(conn, g.project, spec, get_papers())
    if spec.get("evidence_from"):
        rows = get_papers()
        return knowledge.from_snapshot(
            conn, g.project, spec, rows, fingerprints(rows), last
        )
    old = (
        knowledge.baseline(last)
        if extract
        else previous(conn, g.project, question, True)
    )
    retrieval = None
    missing_sources = set()
    if query:
        ids, total = pubmed.search(query)
        # Older sources can fall outside the newest 500 PubMed results.
        sources = {e["pmid"] for e in old.get("evidence", {}).values()}
        extra = sorted(sources - set(ids))
        data = pubmed.fetch(ids + extra)
        missing_sources = sources - set(data)
        saved = save(
            "PubMed", query, ids, total, {i: data[i] for i in ids if i in data}
        )
        if extra:
            save(
                "PMID",
                " ".join(extra),
                extra,
                len(extra),
                {i: data[i] for i in extra if i in data},
            )
        retrieval = {
            "total": total,
            "requested": len(ids),
            "ids": ids,
            "rechecked": extra,
            "missing_sources": sorted(missing_sources),
            "missing": [k for k in ids if k not in data],
            **saved,
        }
    rows = get_papers()
    if not rows:
        raise ValueError("课题中没有文献，请先导入或填写检索式")
    graph = network(rows, question)
    stamps = fingerprints(rows)
    comparison = last if extract else (old or last)
    delta = changes(old or comparison, stamps, graph, missing_sources)
    diff = changes(last, stamps, graph)
    report = {
        "graph": graph,
        "fingerprints": stamps,
        "retrieval": retrieval,
        "previous": last.get("id"),
        "added": diff["added"],
        "changed": diff["changed"],
        "baseline": comparison.get("id"),
        "alerts": delta["alerts"],
    }
    if spec["ai"]:
        if missing_sources:
            raise ValueError("旧证据来源未返回，暂停生成。请运行图谱任务核查后再试。")
        if extract:
            selected, _, eligible = select(
                rows, graph, spec["limit"], set(delta["added"] + delta["changed"])
            )
            if not selected:
                raise ValueError("没有可用摘要")
            ids = [p["pmid"] for p in selected]
            if (
                last
                and stamps == last["fingerprints"]
                and spec["limit"] == last["limit"]
                and not last["knowledge"]["source"]
            ):
                ids = last["sample"]
            report.update(
                sample=ids,
                eligible=eligible,
                limit=spec["limit"],
                knowledge=knowledge.build(
                    rows,
                    ids,
                    question,
                    spec["model"],
                    cached=last,
                    cache=(conn, g.project),
                ),
            )
            return report
        if (
            old
            and old["fingerprints"] == stamps
            and old["model"] == os.getenv("REVIEW_MODEL")
            and old["limit"] == spec["limit"]
            and old["prompt_hash"] == digest(SYSTEM)
        ):
            report.update(
                {
                    k: old[k]
                    for k in (
                        "claims",
                        "evidence",
                        "sample",
                        "model",
                        "prompt_hash",
                        "eligible",
                    )
                }
            )
            report["reused"] = old["id"]
        else:
            report.update(synthesize(rows, graph, question, spec["limit"], delta))
        report["limit"] = spec["limit"]
        report["contrasts"] = [
            {
                "claim": n,
                "pmids": sorted({report["evidence"][key]["pmid"] for key in c["refs"]}),
            }
            for n, c in enumerate(report["claims"])
            if c["kind"] == "分歧"
        ]
    return report


def register(app, db, get_papers, save, now):
    @app.route("/research/jobs", methods=["GET", "POST"])
    def jobs():
        conn = setup(db())
        if request.method == "POST":
            try:
                body = request.get_json()
                if isinstance(body, dict) and "loop_from" in body:
                    jid = body["loop_from"]
                    if (
                        set(body) != {"loop_from"}
                        or type(jid) is not int
                        or not 0 < jid < 2**63
                        or not os.getenv("REVIEW_MODEL", "").strip()
                    ):
                        return {"error": "请只提交原审稿编号并确保已配置模型"}, 400
                    try:
                        original, _ = research_loop.source(
                            conn, g.project, jid, get_papers()
                        )
                    except ValueError as exc:
                        return {"error": str(exc)}, 400
                    spec = {
                        "loop_from": jid,
                        "model": os.environ["REVIEW_MODEL"],
                        "question": original["question"],
                        "query": "",
                        "ai": True,
                        "limit": 6,
                    }
                elif isinstance(body, dict) and "fulltext_from" in body:
                    if set(body) != {"fulltext_from"} or not os.getenv("REVIEW_MODEL"):
                        return {"error": "请只提交摘要图谱编号并确保已配置模型"}, 400
                    try:
                        original, _ = fulltext.source(
                            conn, g.project, body["fulltext_from"], get_papers()
                        )
                    except ValueError as exc:
                        return {"error": str(exc)}, 400
                    spec = {**original, **body, "model": os.environ["REVIEW_MODEL"]}
                elif isinstance(body, dict) and "evidence_from" in body:
                    if set(body) != {"evidence_from"} or not os.getenv("REVIEW_MODEL"):
                        return {"error": "请只提交原综述编号并确保已配置模型"}, 400
                    source_id = body["evidence_from"]
                    try:
                        original, _ = knowledge.original(conn, g.project, source_id)
                    except ValueError as exc:
                        return {"error": str(exc)}, 400
                    spec = {
                        **original,
                        "evidence": True,
                        "evidence_from": source_id,
                        "model": os.environ["REVIEW_MODEL"],
                    }
                elif isinstance(body, dict) and "audit" in body:
                    jid = body["audit"]
                    selected = body.get("reviewer", audit.reviewer())
                    if (
                        set(body) - {"audit", "reviewer"}
                        or type(jid) is not int
                        or not 0 < jid < 2**63
                        or selected not in audit.models()
                    ):
                        return {"error": "请选择有效的综述编号并配置审稿模型"}, 400
                    try:
                        original, _ = audit.source(conn, g.project, jid)
                    except ValueError as exc:
                        return {"error": str(exc)}, 400
                    spec = {**original, "audit": jid, "reviewer": selected}
                else:
                    spec = clean(body)
            except ValueError:
                return {"error": "请检查问题、模型、检索式和样本上限（1–24）"}, 400
            jid = enqueue(conn, g.project, spec, now())
            if not jid:
                return {"error": "该课题已有进行中的任务"}, 409
            return {"id": jid}, 202
        records = conn.execute(
            "SELECT id,created,finished,status,spec,error FROM jobs WHERE project=? ORDER BY id DESC LIMIT 100",
            (g.project,),
        )
        sub = conn.execute(
            "SELECT spec,due FROM watches WHERE project=?", (g.project,)
        ).fetchone()
        return {
            "jobs": [{**dict(r), "spec": json.loads(r["spec"])} for r in records],
            "watch": {"spec": json.loads(sub["spec"]), "due": sub["due"]}
            if sub
            else None,
            "model": os.getenv("REVIEW_MODEL"),
            "reviewer": audit.reviewer(),
            "reviewers": audit.models(),
        }

    @app.get("/research/jobs/<int:jid>")
    def job(jid):
        row = (
            setup(db())
            .execute("SELECT * FROM jobs WHERE project=? AND id=?", (g.project, jid))
            .fetchone()
        )
        if not row:
            abort(404)
        result = json.loads(row["result"]) if row["result"] else None
        return {
            **dict(row),
            "spec": json.loads(row["spec"]),
            "result": result,
            "stale": bool(
                result and fingerprints(get_papers()) != result["fingerprints"]
            ),
        }

    verifying = threading.Lock()

    @app.post("/research/jobs/<int:jid>/verify")
    def check_sources(jid):
        if request.get_json() != {}:
            return {"error": "只接受空 JSON 对象，引用由本机任务提供"}, 400
        snapshot = job(jid)
        if not verifying.acquire(blocking=False):
            return {"error": "已有原句核验进行中，请稍后再试"}, 409
        try:
            return verify.verify(snapshot)
        except (requests.RequestException, ParseError, KeyError, AttributeError):
            return {"error": "文献接口或解析失败，本次未完成核验"}, 502
        except ValueError as exc:
            return {"error": str(exc)[:200]}, 400
        finally:
            verifying.release()

    @app.get("/research/jobs/<int:jid>/cycle.html")
    def cycle_report(jid):
        snapshot = job(jid)
        if not (snapshot["result"] or {}).get("loop"):
            abort(404)
        response = make_response(render_template("cycle.html", job=snapshot))
        response.headers["Content-Disposition"] = (
            f'attachment; filename="cycle-{jid}.html"'
        )
        response.headers["Cache-Control"] = "no-store"
        return response

    @app.get("/research/jobs/<int:jid>/evidence.xlsx")
    def export_evidence(jid):
        snapshot = job(jid)
        if not (snapshot["result"] or {}).get("knowledge"):
            abort(404)
        return send_file(
            evidence_export.workbook(snapshot),
            as_attachment=True,
            download_name=f"evidence-{jid}.xlsx",
        )

    @app.post("/research/watch")
    def watch():
        body = request.get_json()
        if (
            not isinstance(body, dict)
            or "audit" in body
            or "loop_from" in body
            or "fulltext_from" in body
            or "evidence_from" in body
            or (body.get("evidence") and body.get("ai") is not True)
        ):
            abort(400)
        conn = setup(db())
        with conn:
            if body.get("enabled") is False:
                conn.execute("DELETE FROM watches WHERE project=?", (g.project,))
                return {"enabled": False}
            try:
                spec = clean(body)
                if not spec["query"] or body.get("enabled") is not True:
                    raise ValueError()
            except ValueError:
                return {"error": "持续监测需要有效的 PubMed 检索式"}, 400
            conn.execute(
                "INSERT OR REPLACE INTO watches VALUES(?,?,?)",
                (g.project, json.dumps(spec, ensure_ascii=False), time.time() + 86400),
            )
        return {"enabled": True}

    def step(conn):
        for r in conn.execute(
            "SELECT * FROM watches WHERE due<=?", (time.time(),)
        ).fetchall():
            if enqueue(conn, r["project"], json.loads(r["spec"]), now()):
                with conn:
                    conn.execute(
                        "UPDATE watches SET due=? WHERE project=? AND due=?",
                        (time.time() + 86400, r["project"], r["due"]),
                    )
        with conn:
            row = conn.execute(
                "UPDATE jobs SET status='running' WHERE id=(SELECT min(id) FROM jobs WHERE status='queued') RETURNING *"
            ).fetchone()
        if not row:
            return False
        g.project = row["project"]
        error = None
        result = None
        try:
            spec = json.loads(row["spec"])
            report = execute(conn, spec, get_papers, save)
            if spec.get("loop_from") and report.get("evidence"):
                try:
                    check = verify.verify(
                        {"id": row["id"], "status": "done", "result": report}
                    )
                except (
                    requests.RequestException,
                    ParseError,
                    KeyError,
                    AttributeError,
                    ValueError,
                ):
                    check = {
                        "all_matched": False,
                        "error": "联网核验未完成，可在复核页重试",
                    }
                report["loop"]["verification"] = check
                if not check["all_matched"] or check.get("publication_flags"):
                    report["loop"]["stop"] += "。来源核验存在待处理项，请人工复核"
            result = json.dumps(report, ensure_ascii=False)
        except (requests.RequestException, ParseError, KeyError):
            error = "文献接口或数据解析失败，请重试"
        except ValueError as exc:
            error = str(exc)[:200]
        except Exception as exc:  # noqa: BLE001 - contain failures at the worker boundary
            error = "任务失败：" + type(exc).__name__
        with conn:
            conn.execute(
                "UPDATE jobs SET finished=?,status=?,error=?,result=? WHERE id=?",
                (now(), "failed" if error else "done", error, result, row["id"]),
            )
        return True

    app.extensions["research_step"] = step


def start(app, db):
    with app.app_context():
        conn = setup(db())
        with conn:
            conn.execute(
                "UPDATE jobs SET status='failed',error='进程曾中断，请检查后重试' WHERE status='running'"
            )

    def loop():
        while True:
            try:
                with app.app_context():
                    if app.extensions["research_step"](db()):
                        continue
            except Exception as exc:  # noqa: BLE001 - contain failures at the worker boundary
                app.logger.error("worker: %s", type(exc).__name__)
            wake.wait(30)
            wake.clear()

    threading.Thread(target=loop, daemon=True, name="research").start()
