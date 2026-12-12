# PMID Review

[Browser app](https://pmid.modelgate.website/) · [Evidence review demo (Chinese)](https://pmid.modelgate.website/workflow.html) · [Research workflow](review/README.md) · [MCP](review/MCP.md) · [中文](README.md)

Screen PubMed titles and abstracts, record decisions and reasons, and export the results for review.

## Browser edition

Use **Send to → Citation manager → Create file** on PubMed. Open the resulting `.nbib` file in the [browser app](https://pmid.modelgate.website/). Records are deduplicated by PMID. Export CSV for a spreadsheet, and save a JSON progress file before closing the tab. Open the JSON file to resume.

Files and notes are processed in the current tab. No automatic backup. File size limit is 20 MB. Following an article link opens PubMed. The Chinese interface includes a fictional demo. The static files in `web/` can be served independently.

## Local edition

Use the [research worker and Agent API](review/README.md) for screening prioritization, topic timelines, citation graphs, scheduled updates and optional model synthesis and claim-by-claim review with passage-level links to PubMed abstracts.

Evidence tasks extract seven fields per paper and link proposed hypotheses to source sentences. Inspect study differences, request a separate review of each discussion and export an Excel workbook. The optional [local MCP server](review/MCP.md) defaults to read-only tools.

[Full text enrichment](review/README.md#从摘要图谱核对开放正文) adds selected CC BY and CC0 PMC passages to an existing evidence graph. Inspect coverage and source sentences, then use `review/verify.py` to check a saved job against current public records without making model calls. Matching quotations alone cannot establish that a conclusion follows.

[One research cycle](review/README.md#自主补检与复审) revisits up to three flagged statements, searches PubMed, reads up to six new abstracts, revises the claims and runs a fresh review. Each run uses at most three model calls. The report distinguishes papers read from papers cited.

The local workspace supports PubMed searches, PMID lists, project history, publication alerts, Crossref counts, optional translation and Excel export. It does not sync with the browser edition. Use Python 3.11+ and uv in the repository root.

```bash
uv venv
uv pip install -r review/requirements.txt
.venv/bin/python review/app.py
```

Open [localhost](http://127.0.0.1:5186/). Keep the server private, as it has no user authentication. Run offline tests with `.venv/bin/python -m unittest discover -s review`.

[Local instructions in Chinese](review/README.md) · [Legacy WebUI](3.1/README_EN.md) · [MIT License](LICENSE)
