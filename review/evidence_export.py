"""Export one frozen evidence graph. Never load mutable project data here."""

import re
from io import BytesIO
from math import ceil
from unicodedata import east_asian_width

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.worksheet.hyperlink import Hyperlink

FIELDS = {
    "question": "研究问题",
    "population": "研究对象与样本",
    "design": "研究设计",
    "comparison": "比较条件",
    "result": "主要结果",
    "statistics": "统计证据",
    "limitations": "局限",
}
INK = "213B39"
TEAL = "115D56"
BLUE = "12589A"
INVALID_XML = re.compile(r"[\x00-\x08\x0b\x0c\x0e-\x1f\ud800-\udfff\ufffe\uffff]")


def _sheet(book, name, columns, freeze="B2"):
    tab = book.create_sheet(name)
    tab.sheet_view.showGridLines = False
    tab.sheet_properties.pageSetUpPr.fitToPage = True
    tab.page_setup.orientation = "landscape"
    tab.page_setup.fitToWidth = 1
    tab.page_setup.fitToHeight = 0
    tab.print_title_rows = "1:1"
    tab.sheet_properties.tabColor = TEAL
    tab.freeze_panes = freeze
    tab.row_dimensions[1].height = 30
    for i, (title, width) in enumerate(columns, 1):
        cell = tab.cell(1, i, title)
        cell.font = Font(bold=True, color="FFFFFF")
        cell.fill = PatternFill("solid", fgColor=TEAL)
        cell.alignment = Alignment(vertical="center", indent=1)
        tab.column_dimensions[cell.column_letter].width = width
    return tab


def _row(tab, values):
    tab.append([INVALID_XML.sub("�", v) if isinstance(v, str) else v for v in values])
    index = tab.max_row
    height = 30
    cells = tab[index]
    for cell in cells:
        if isinstance(cell.value, str):
            # Excel must not execute model output, query text or source passages.
            cell.data_type = "s"
            width = tab.column_dimensions[cell.column_letter].width - 3
            lines = sum(
                max(
                    1,
                    ceil(
                        sum(2 if east_asian_width(c) in "WF" else 1 for c in line)
                        / width
                    ),
                )
                for line in cell.value.splitlines()
            )
            height = max(height, lines * 17 + 10)
        cell.fill = PatternFill(
            "solid", fgColor="EEF6F4" if index % 2 == 0 else "FFFFFF"
        )
        cell.font = Font(color=INK, bold=cell.column == 1)
        cell.alignment = Alignment(
            wrap_text=True, vertical="top", horizontal="left", indent=1
        )
    tab.row_dimensions[index].height = min(400, height)
    return cells


def _link(cell, tab=None, row=2):
    if tab is not None:
        cell.hyperlink = Hyperlink(
            ref=cell.coordinate, location=f"'{tab.title}'!A{row}"
        )
    elif re.fullmatch("[1-9][0-9]{0,8}", str(cell.value)):
        cell.hyperlink = f"https://pubmed.ncbi.nlm.nih.gov/{cell.value}/"
    else:
        return
    cell.font = Font(color=BLUE, underline="single")


def _passages(tab, evidence):
    positions = {}
    for key, entry in evidence.items():
        quote, context = entry["quote"], entry["context"]
        positions[key] = tab.max_row + 1
        # Preserve long paragraphs beyond Excel's cell limit. Offsets are relative
        # to the whole paragraph, not to these display chunks.
        for start in range(0, max(len(quote), len(context), 1), 900):
            cells = _row(
                tab,
                [
                    key,
                    entry["pmid"],
                    entry["paragraph"],
                    start // 900 + 1,
                    quote[start : start + 900],
                    context[start : start + 900],
                    entry["start"],
                    entry["end"],
                    entry["abstract_hash"],
                    entry["title"],
                ],
            )
            _link(cells[1])
    return positions


def workbook(job):
    """Return a download-ready XLSX with direct links to each cited passage."""
    data = job["result"]["knowledge"]
    audit = job["result"].get("audit") or {}
    has_review = audit.get("scope") == "discussion"
    studies, hypotheses = data["studies"], data["hypotheses"]
    book = Workbook()
    book.remove(book.active)
    book.properties.title = "PMID Review · 证据图谱"
    overview = _sheet(
        book, "任务概览", [("PMID Review", 28), ("证据图谱 · 任务快照", 98)]
    )
    rows = []
    for study in studies:
        for key, title in FIELDS.items():
            field = study["fields"].get(key) or {}
            rows.append(
                (
                    [
                        study["pmid"],
                        title,
                        field.get("text", "未提取"),
                        study["year"],
                        study["flags"],
                        study["title"],
                        study.get("kind"),
                        study.get("types"),
                    ],
                    field.get("refs", []),
                )
            )
    comparisons = []
    for n, h in enumerate(hypotheses, 1):
        for item in h["links"]:
            comparisons.append(
                (
                    [f"H{n}", h["text"], item["stance"], item["pmid"], "查看研究字段"],
                    item["refs"],
                )
            )
        for key, title in (("discussion", "讨论"), ("gap", "待验证问题")):
            field = h.get(key) or {}
            comparisons.append(
                (
                    [f"H{n}", h["text"], title, None, field.get("text", "未提取")],
                    field.get("refs", []),
                )
            )

    def ref_columns(items):
        count = max((len(refs) for _, refs in items), default=0)
        return [(f"原句 {i + 1}", 22) for i in range(count)]

    extracted = _sheet(
        book,
        "研究提取",
        [
            ("PMID", 15),
            ("字段", 22),
            ("摘要提取内容", 60),
            ("年份", 10),
            ("出版提示", 20),
            ("论文标题", 46),
            ("研究类型", 16),
            ("PubMed 文献类型", 37),
            *ref_columns(rows),
        ],
        "C2",
    )
    matrix = _sheet(
        book,
        "假设对照",
        [
            ("编号", 10),
            ("研究假设", 43),
            ("关系或条目", 18),
            ("PMID", 15),
            ("说明", 56),
            *ref_columns(comparisons),
        ],
    )
    passages = _sheet(
        book,
        "原句索引",
        [
            ("原句编号", 22),
            ("PMID", 15),
            ("段号", 10),
            ("分片", 10),
            ("引用原句", 60),
            ("所在摘要段落", 78),
            ("起点", 10),
            ("终点", 10),
            ("摘要 SHA-256", 36),
            ("论文标题", 48),
        ],
        "C2",
    )
    positions = _passages(passages, data["evidence"])
    study_positions = {}
    discussion_rows = {}
    for tab, items in ((extracted, rows), (matrix, comparisons)):
        for values, refs in items:
            cells = _row(tab, [*values, *refs])
            for i, ref in enumerate(refs, len(values)):
                _link(cells[i], passages, positions[ref])
            if tab is extracted:
                study_positions.setdefault(values[0], cells[0].row)
                _link(cells[0])
            elif values[3] is not None:
                _link(cells[3])
                _link(cells[4], extracted, study_positions[values[3]])
            elif values[2] == "讨论":
                discussion_rows[values[0]] = cells[0]

    if has_review:
        opinions = []
        for item in audit["reviews"]:
            h = hypotheses[item["id"] - 1]
            opinions.append(
                (
                    [
                        f"H{item['id']}",
                        item["verdict"],
                        h["discussion"]["text"],
                        item["reason"],
                        item["revision"],
                    ],
                    item["refs"],
                )
            )
        review = _sheet(
            book,
            "讨论审稿",
            [
                ("编号", 10),
                ("判定", 18),
                ("原讨论", 48),
                ("审稿理由", 56),
                ("修订建议", 48),
                *ref_columns(opinions),
            ],
            "C2",
        )
        for values, refs in opinions:
            cells = _row(review, [*values, *refs])
            target = discussion_rows[values[0]]
            _link(cells[0], matrix, target.row)
            _link(target, review, cells[0].row)
            for i, ref in enumerate(refs, len(values)):
                _link(cells[i], passages, positions[ref])
            if values[1] != "支持":
                cells[1].fill = PatternFill("solid", fgColor="FFE4BD")
    for tab in book.worksheets[1:]:
        tab.auto_filter.ref = tab.dimensions

    spec = job["spec"]
    for tab, description in (
        (
            extracted,
            f"{len(studies)} 篇论文 · 点击 PMID 打开 PubMed，点击原句编号查看依据。",
        ),
        (matrix, f"{len(hypotheses)} 个假设 · 按编号筛选，比较各研究的结果和条件。"),
        (
            passages,
            f"{len(positions)} 条原句 · 同编号的长文本按分片次序连接。字符位置从 0 开始，终点不计入。",
        ),
    ):
        cells = _row(overview, [tab.title, description])
        _link(cells[0], tab, 1)
    if has_review:
        nav = _row(
            overview,
            [
                review.title,
                f"审阅 {len(opinions)} 条跨研究讨论，建议复核 {audit['flagged']} 条。点击编号往返查看原讨论。",
            ],
        )
        _link(nav[0], review, 1)
    for key, value in (
        ("课题", job["project"]),
        ("研究问题", spec.get("question")),
        ("检索式", spec.get("query")),
        ("任务编号", job["id"]),
        ("来源综述编号", data.get("source")),
        ("样本上限", spec.get("limit")),
        ("创建时间", job["created"]),
        ("完成时间", job["finished"]),
        ("导出时状态", "当前课题已变化" if job["stale"] else "课题与快照一致"),
        ("请求模型", data["model"]),
        ("服务返回模型", data.get("served_model")),
        ("证据任务签名", data.get("signature")),
        ("复用任务编号", data.get("reused")),
        ("图谱生成调用数", 0 if data.get("reused") else len(data.get("calls", []))),
        (
            "使用范围",
            "模型按摘要提取。未提取不代表不存在。假设、讨论和待验证问题均须回看原文核实。",
        ),
    ):
        _row(overview, [key, value])
    for key, value in (data.get("usage") or {}).items():
        _row(overview, [f"原任务 {key}" if data.get("reused") else key, value])
    for i, call in enumerate(data.get("calls", []), 1):
        usage = call.get("usage", {})
        tokens = " · ".join(f"{k} = {v}" for k, v in usage.items())
        _row(
            overview,
            [f"提取或比较调用 {i}", f"{call.get('served_model', '未报告')}  {tokens}"],
        )
    if has_review:
        for key, value in (
            ("审稿来源图谱编号", audit["source"]),
            ("审稿请求模型", audit["model"]),
            ("审稿服务返回模型", audit.get("served_model")),
            ("审稿待复核条数", audit["flagged"]),
            ("审稿任务签名", audit.get("signature")),
            ("审稿提示词 SHA-256", audit.get("prompt_hash")),
        ):
            _row(overview, [key, value])
        for key, value in (audit.get("usage") or {}).items():
            _row(overview, [f"审稿 {key}", value])
    out = BytesIO()
    book.save(out)
    out.seek(0)
    return out
