"""Optional SDK integration tests. No real backend, network or model required."""

import importlib.util
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

HAS_SDK = importlib.util.find_spec("mcp") is not None


@unittest.skipUnless(HAS_SDK, "Install review/requirements-mcp.txt for stdio tests")
class TestMCP(unittest.IsolatedAsyncioTestCase):
    async def test_read_only_stdio(self):
        from mcp import ClientSession, StdioServerParameters
        from mcp.client.stdio import stdio_client

        params = StdioServerParameters(
            command=sys.executable,
            args=[
                "-B",
                str(Path(__file__).with_name("mcp_server.py")),
                "--project",
                "Sleep",
            ],
        )
        async with (
            stdio_client(params) as (read, write),
            ClientSession(read, write) as session,
        ):
            await session.initialize()
            tools = (await session.list_tools()).tools
            self.assertEqual(
                {t.name for t in tools},
                {
                    "list_tasks",
                    "task_summary",
                    "get_claim",
                    "get_evidence",
                    "get_hypothesis",
                    "get_study",
                },
            )
            self.assertTrue(
                all(t.annotations.readOnlyHint and t.outputSchema for t in tools)
            )
            # Scope and type checks run before HTTP.
            out = await session.call_tool("list_tasks", {"project": "Other"})
            self.assertTrue(out.isError)
            self.assertIn("outside", out.content[0].text)
            out = await session.call_tool(
                "task_summary", {"project": "Sleep", "job_id": 0}
            )
            self.assertTrue(out.isError)

    @patch("mcp_server._request")
    async def test_explicit_model_requests(self, request):
        from mcp_server import create_server

        server = create_server(allow_model_jobs=True)
        request.return_value = {"id": 12}
        for kind, key in [
            ("evidence", "evidence_from"),
            ("audit", "audit"),
            ("fulltext", "fulltext_from"),
            ("loop", "loop_from"),
        ]:
            _, result = await server.call_tool(
                "submit_model_job", {"project": "Sleep", "source_id": 2, "kind": kind}
            )
            request.assert_called_with("Sleep", None, {key: 2})
            self.assertEqual(result, {"job_id": 12})

    @patch("mcp_server._request")
    async def test_evidence_pages(self, request):
        from mcp_server import QUOTE_PAGE, create_server

        server = create_server()
        entry = {
            "quote": "文" * QUOTE_PAGE + "尾",
            "start": 0,
            "end": QUOTE_PAGE + 1,
            "abstract_hash": "test",
            "pmid": "123",
            "paragraph": 1,
        }
        request.return_value = {
            "status": "done",
            "stale": True,
            "result": {"knowledge": {"evidence": {"123:1:2": entry}}},
        }
        args = {"project": "Sleep", "job_id": 6, "ref": "123:1:2"}
        _, data = await server.call_tool("get_evidence", args)
        self.assertTrue(data["stale"])
        self.assertEqual(data["next_offset"], QUOTE_PAGE)
        _, more = await server.call_tool(
            "get_evidence", {**args, "offset": data["next_offset"]}
        )
        self.assertEqual(data["quote"] + more["quote"], entry["quote"])
        self.assertIsNone(more["next_offset"])

    @patch("mcp_server.HTTPConnection")
    async def test_local_transport_limits(self, connection):
        from mcp_server import MAX_RESPONSE, _request

        response = connection.return_value.getresponse.return_value
        response.status = 302
        with self.assertRaisesRegex(ValueError, "HTTP 302"):
            _request("Local project", 12)
        connection.assert_called_once_with("127.0.0.1", 5186, timeout=10)
        response.status = 200
        response.read.return_value = b"0" * (MAX_RESPONSE + 1)
        with self.assertRaisesRegex(ValueError, "16 MiB"):
            _request("Local project", 12)
        response.read.assert_called_once_with(MAX_RESPONSE + 1)

    @patch("mcp_server._request")
    async def test_discussion_audit(self, request):
        from mcp_server import create_server

        server = create_server()
        review = {
            "id": 2,
            "verdict": "部分支持",
            "reason": "依据不足",
            "revision": "建议修改",
            "refs": ["123:1:1"],
        }
        question = {"text": "hypothesis 2"}
        result = {
            "graph": {"nodes": []},
            "knowledge": {"hypotheses": [{}, question]},
            "audit": {"scope": "discussion", "reviews": [{}, review], "flagged": 1},
        }
        request.return_value = {
            "id": 31,
            "created": "test",
            "stale": False,
            "status": "done",
            "spec": {"question": "sleep", "audit": 6, "evidence": True, "ai": True},
            "result": result,
        }
        args = {"project": "Sleep", "job_id": 31}
        _, summary = await server.call_tool("task_summary", args)
        self.assertEqual(
            (summary["kind"], summary["audit_scope"], summary["hypotheses"]),
            ("audit", "discussion", 2),
        )
        _, out = await server.call_tool("get_hypothesis", {**args, "number": 2})
        self.assertEqual(out["review"], review)
        self.assertEqual(out["hypothesis"], question)
        del result["audit"]
        _, out = await server.call_tool("get_hypothesis", {**args, "number": 2})
        self.assertIsNone(out["review"])

    @patch("mcp_server._request")
    async def test_fulltext_and_abstract_snapshot(self, request):
        from mcp_server import create_server

        server = create_server()
        record = {
            "pmid": "321",
            "status": "included",
            "filled": ["statistics"],
            "reason": "已补充",
        }
        summary = {
            "source": 6,
            "papers": [
                record,
                {"pmid": "123", "status": "unavailable", "reason": "无全文"},
            ],
        }
        entry = {"pmid": "321", "paragraph": 4, "quote": "abc", "start": 1, "end": 4}
        pmc = {
            **entry,
            "pmcid": "PMC312",
            "source": "pmc",
            "license": "CC BY",
            "section": "Results",
            "fulltext_hash": "body hash",
        }
        evidence = {
            "321:4:1": {**entry, "abstract_hash": "abstract hash"},
            "321:body:4:1": pmc,
        }
        job = {
            "id": 22,
            "status": "done",
            "created": "test",
            "stale": False,
            "spec": {
                "ai": True,
                "question": "sleep",
                "evidence_from": 2,
                "fulltext_from": 6,
                "evidence": True,
            },
            "result": {
                "graph": {"nodes": []},
                "knowledge": {
                    "fulltext": summary,
                    "studies": [{"pmid": "321", "kind": "实证结果"}],
                    "evidence": evidence,
                },
            },
        }
        args = {"project": "Sleep", "job_id": 22}
        request.return_value = job
        _, out = await server.call_tool("task_summary", args)
        self.assertEqual(
            (out["kind"], out["source"], out["fulltext"]), ("fulltext", 6, summary)
        )
        _, out = await server.call_tool("get_study", {**args, "pmid": "321"})
        self.assertEqual(out["fulltext"], record)
        _, out = await server.call_tool("get_evidence", {**args, "ref": "321:body:4:1"})
        self.assertEqual(out["source"], "pmc")
        self.assertEqual(out["fulltext_hash"], pmc["fulltext_hash"])
        self.assertEqual(out["europepmc_url"], "https://europepmc.org/articles/PMC312")
        self.assertNotIn("abstract_hash", out)
        _, out = await server.call_tool("get_evidence", {**args, "ref": "321:4:1"})
        self.assertEqual(out["source"], "abstract")
        self.assertEqual(out["abstract_hash"], "abstract hash")
        self.assertNotIn("fulltext_hash", out)
        job["spec"]["audit"] = 22
        request.return_value = {"jobs": [job]}
        _, out = await server.call_tool("list_tasks", {"project": "Sleep"})
        self.assertEqual(
            (out["tasks"][0]["kind"], out["tasks"][0]["source"]), ("audit", 22)
        )

    @patch("mcp_server._request")
    async def test_loop_summary_and_review(self, request):
        from mcp_server import create_server

        server = create_server()
        loop = {
            "source": 4,
            "query": "sleep",
            "total": 20,
            "candidates": ["101"],
            "stop": "结束",
            "items": [{"id": 3, "original": "旧结论", "reason": "复核依据"}],
            "calls": [],
        }
        claim = {"text": "补证结论", "refs": ["101:1:1"]}
        review = {
            "id": 1,
            "verdict": "支持",
            "reason": "原文一致",
            "refs": ["101:1:1"],
            "revision": "",
        }
        request.return_value = {
            "id": 13,
            "spec": {"audit": 2, "loop_from": 4},
            "created": "test",
            "status": "done",
            "stale": False,
            "result": {
                "loop": loop,
                "claims": [claim],
                "audit": {"reviews": [review], "scope": "claims"},
            },
        }
        args = {"project": "Sleep", "job_id": 13}
        _, summary = await server.call_tool("task_summary", args)
        self.assertEqual(
            (summary["kind"], summary["source"], summary["loop"]), ("loop", 4, loop)
        )
        _, row = await server.call_tool("get_claim", {**args, "number": 1})
        self.assertEqual((row["claim"], row["review"]), (claim, review))
        self.assertEqual(row["revision_context"], loop["items"][0])


@unittest.skipUnless(
    importlib.util.find_spec("requests"),
    "Install base review dependencies for the CLI test",
)
class TestLoopCLI(unittest.TestCase):
    def test_submit_loop(self):
        import agent

        with (
            patch.object(sys, "argv", ["agent.py", "Sleep", "--loop-from", "4"]),
            patch.object(agent.requests, "request") as mock,
        ):
            mock.return_value.json.side_effect = [{"id": 13}, {"status": "done"}]
            self.assertEqual(agent.main(), {"status": "done"})
            submit, poll = mock.call_args_list
            self.assertEqual(submit.args[0], "POST")
            self.assertEqual(submit.kwargs["json"], {"loop_from": 4})
            self.assertEqual(
                poll.args, ("GET", "http://127.0.0.1:5186/research/jobs/13")
            )

    def test_invalid_loop_flags_never_submit(self):
        import agent

        for flags in (
            ["0"],
            ["-1"],
            ["4", "--watch"],
            ["4", "--query", "other"],
            ["4", "--limit", "3"],
        ):
            with (
                patch.object(sys, "argv", ["agent.py", "Sleep", "--loop-from", *flags]),
                patch.object(sys, "stderr"),
                patch.object(agent.requests, "request") as mock,
                self.assertRaises(SystemExit),
            ):
                agent.main()
            mock.assert_not_called()
