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
    parser.add_argument("--limit", type=int, default=8)
    parser.add_argument("--ai", action="store_true")
    parser.add_argument("--reviewer", help="Select a configured reviewer with --audit")
    parser.add_argument("--timeout", type=int, default=600)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--watch", action="store_true")
    mode.add_argument("--stop-watch", action="store_true")
    mode.add_argument("--job", type=int)
    mode.add_argument("--audit", type=int, help="Audit a completed synthesis by job id")
    mode.add_argument("--list", action="store_true")
    args = parser.parse_args()
    if args.reviewer and args.audit is None:
        parser.error("--reviewer requires --audit")
    spec = {
        "question": args.question,
        "query": args.query,
        "limit": args.limit,
        "ai": args.ai,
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
            raise ValueError(f"HTTP {response.status_code}")
        return response.json()

    if args.list:
        return call("jobs")
    if args.watch or args.stop_watch:
        return call("watch", {**spec, "enabled": args.watch})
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
