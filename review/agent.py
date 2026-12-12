"""Machine-readable client for the local review worker."""

import argparse
import json
import sys
import time

import requests


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("project")
    parser.add_argument("--question", default="")
    parser.add_argument("--query", default="")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--ai", action="store_true")
    parser.add_argument("--reviewer", help="Select a configured reviewer with --audit")
    parser.add_argument("--timeout", type=int, default=600)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--watch", action="store_true")
    mode.add_argument("--stop-watch", action="store_true")
    mode.add_argument("--job", type=int)
    mode.add_argument(
        "--loop-from",
        type=int,
        help="Revisit a completed audit with up to 6 new abstracts and 3 model calls",
    )
    mode.add_argument(
        "--fulltext-from",
        type=int,
        help="Enrich a completed abstract evidence graph with open PMC passages",
    )
    mode.add_argument(
        "--evidence-from",
        type=int,
        help="Extract evidence for a completed synthesis sample",
    )
    parser.add_argument(
        "--evidence",
        action="store_true",
        help="Generate an evidence graph using the model",
    )
    mode.add_argument(
        "--audit", type=int, help="Audit a synthesis or evidence discussion by job id"
    )
    mode.add_argument("--list", action="store_true")
    args = parser.parse_args()
    if args.reviewer and args.audit is None:
        parser.error("--reviewer requires --audit")
    if args.evidence and (
        args.audit is not None
        or args.loop_from is not None
        or args.fulltext_from is not None
        or args.evidence_from is not None
        or args.job is not None
        or args.list
        or args.stop_watch
    ):
        parser.error("--evidence is only for new tasks")
    if args.evidence and args.watch and not args.ai:
        parser.error("Scheduled model usage requires --watch --evidence --ai")
    if args.loop_from is not None and (
        args.query or args.question or args.limit is not None
    ):
        parser.error("--loop-from uses its own query and limits")
    spec = {
        "question": args.question,
        "query": args.query,
        "limit": args.limit if args.limit is not None else 8,
        "ai": args.ai or args.evidence,
        "evidence": args.evidence,
    }

    def call(path, data=None):
        response = requests.request(
            "POST" if data else "GET",
            "http://127.0.0.1:5186/research/" + path,
            params={"project": args.project},
            json=data,
            timeout=30,
        )
        if not response.ok:
            detail = (
                response.json().get("error", "")
                if response.headers.get("Content-Type", "").startswith(
                    "application/json"
                )
                else ""
            )
            raise ValueError(f"HTTP {response.status_code} {detail}".strip())
        return response.json()

    if args.list:
        return call("jobs")
    if args.watch or args.stop_watch:
        return call("watch", {**spec, "enabled": args.watch})
    if args.loop_from is not None:
        if not 0 < args.loop_from < 2**63:
            parser.error("--loop-from requires a positive audit job id")
        spec = {"loop_from": args.loop_from}
    if args.fulltext_from is not None:
        spec = {"fulltext_from": args.fulltext_from}
    if args.evidence_from is not None:
        spec = {"evidence_from": args.evidence_from}
    if args.audit is not None:
        spec = {"audit": args.audit}
        if args.reviewer:
            spec["reviewer"] = args.reviewer
    job = args.job or call("jobs", spec)["id"]
    deadline = time.monotonic() + args.timeout
    while True:
        status = call(f"jobs/{job}")
        if status["status"] in ("done", "failed"):
            return status
        if time.monotonic() >= deadline:
            raise ValueError(f"Timed out, resume with --job {job}")
        time.sleep(2)


if __name__ == "__main__":
    try:
        result = main()
    except (ValueError, requests.RequestException) as exc:
        print(json.dumps({"error": str(exc)}), file=sys.stderr)
        sys.exit(2)
    print(json.dumps(result, ensure_ascii=False))
    sys.exit(int(result.get("status") == "failed"))
