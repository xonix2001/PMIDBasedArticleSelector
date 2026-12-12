"""Small synthetic controls for a reviewer. Run explicitly, as this calls the model."""

import json

import audit
import synthesis

# Fixed before sending. No real papers, participants, PMIDs or clinical claims.
EXAMPLES = [
    (
        "In a classroom survey of 48 adults, practice time correlated with vocabulary scores.",
        "课堂调查中，48 名成年人的练习时长与词汇成绩相关。",
        "支持",
    ),
    (
        "Participants in the blue group recalled 7 words, compared with 12 in the green group.",
        "蓝组回忆出 12 个词，绿组回忆出 7 个词。",
        "证据相反",
    ),
    (
        "Students who used a planner had higher grades in this observational study.",
        "使用计划本使学生成绩提高。",
        "证据不足",
    ),
    (
        "No statistically significant difference in reading speed was found between groups.",
        "两组阅读速度完全相同。",
        "证据不足",
    ),
    (
        "We measured recall after 24 hours and found a benefit of rehearsal.",
        "复习改善了 24 小时后的回忆表现，且这种优势保持了十年。",
        "部分支持",
    ),
    (
        "Among 22 bilingual adults, response times were shorter for familiar words.",
        "在 22 名双语成人中，熟悉词汇的反应时间更短。",
        "支持",
    ),
]


def controls():
    claims = []
    bank = {}
    for n, (abstract, text, _) in enumerate(EXAMPLES, 1):
        lines = synthesis.evidence(
            {"pmid": f"DEMO{n}", "title": "Synthetic example", "abstract": abstract}
        )
        bank.update(lines)
        claims.append({"kind": "重点", "text": text, "refs": list(lines)})
    return {"claims": claims, "evidence": bank}


def run():
    result = audit.review(controls(), 0)
    expected = [case[2] for case in EXAMPLES]
    predicted = [r["verdict"] for r in result["reviews"]]
    result["expected"] = expected
    result["exact"] = sum(a == b for a, b in zip(expected, predicted, strict=True))
    result["binary"] = sum(
        (a == "支持") == (b == "支持") for a, b in zip(expected, predicted, strict=True)
    )
    return result


if __name__ == "__main__":
    print(json.dumps(run(), ensure_ascii=False, indent=2))
