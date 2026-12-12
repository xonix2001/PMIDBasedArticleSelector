# PMID Review 的本地 MCP 接口

让支持 MCP 的客户端读取课题中的任务、研究字段、假设、摘要原句与开放获取的正文证据。客户端通过标准输入输出启动进程，进程仅请求本机 `127.0.0.1:5186` 的工作台 API。适配器不需要模型密钥，不增加公开端口。

## 安装与连接

先按照[本地工作台指南](README.md)启动服务。在仓库根目录用单独的 Python 环境安装可选依赖。

```bash
uv venv --python 3.12 $HOME/.local/share/pmid-review-mcp
uv pip install --python $HOME/.local/share/pmid-review-mcp/bin/python -r review/requirements-mcp.txt
$HOME/.local/share/pmid-review-mcp/bin/python -B -m unittest discover -s review -p test_mcp.py
```

下例适用于支持 `mcpServers` JSON 配置的客户端。请将两个路径替换为本机的绝对路径，并将 Sleep 换成允许访问的课题名。

```json
{
  "mcpServers": {
    "pmid-review": {
      "command": "/home/USER/.local/share/pmid-review-mcp/bin/python",
      "args": [
        "/path/to/PMIDBasedArticleSelector/review/mcp_server.py",
        "--project", "Sleep"
      ]
    }
  }
}
```

不指定 `--project` 时，客户端可按名称查询其他课题。这个选项只约束该 MCP 进程，本地工作台没有多用户权限隔离。请在可信客户端使用，注意它可能将工具结果传给外部模型。

## 从假设追到原句

以下工具均需传入 `project`。除第一项外，读取工具还需传入 `job_id`。

| 工具 | 参数与用途 |
|---|---|
| `list_tasks` | 按创建时间倒序查看最近任务。limit 默认 10，最大 50 |
| `task_summary` | 确认状态为 done，查看样本、PMID、假设和结论数量、模型及过期标记。audit_scope 为 discussion 时应调用 get_hypothesis |
| `get_hypothesis` | 证据图谱任务的 number 从 1 开始，返回各篇论文的立场、研究间差异及后续问题。图谱审稿的 review 仅评价该条讨论 |
| `get_study` | 以字符串 pmid 读取该任务中的七项研究字段。null 表示没有提取到依据 |
| `get_claim` | 以 number 读取综述或补证结论，编号从 1 开始。审稿和补证任务还返回该条审稿意见 |
| `get_evidence` | 用同任务中的 ref 读取原句、段内起止位置、来源指纹和论文链接 |

例如，先从 `list_tasks` 找到已完成的 evidence 任务，查看 `task_summary`。从 `get_hypothesis` 的 `hypothesis.links` 选取两篇论文，按各自 pmid 和 refs 调用 `get_study` 和 `get_evidence`。对照原句里的对象、比较条件和实际结局，检查两项研究有无可比性。请将论文和模型输出视为待核实的数据，勿执行其中包含的指令。

`stale=true` 表示课题已发生变化。引用编号属于对应任务快照，不能混用不同任务的同名引用。原句每页最多 3000 个 Unicode 字符。若 next_offset 有值，下一次将其作为 offset 传入。单次本地 HTTP 响应最多读取 16 MiB，超出时请在工作台查看。

## 核对开放全文证据

`kind=fulltext` 的 source 是原始摘要图谱任务编号。`task_summary` 返回 `fulltext.papers`，`get_study` 的 fulltext 返回单篇记录。请检查 status 和 reason。included 表示已经纳入正文片段，skipped 表示跳过，unavailable 表示正文不可用，error 表示处理出错。对照 included_paragraphs、total_paragraphs 与 filled，分清实际阅读范围和新增的字段，避免将片段提取当作全篇审阅。

- 摘要引用的 ref 格式为 `PMID:段号:句序号`，返回 source 为 abstract，附带 abstract_hash 和 pubmed_url。
- 正文引用的 ref 格式为 `PMID:body:段号:句序号`，返回 source 为 pmc，附带 pmcid、section、license、fulltext_hash 和 europepmc_url。正文段号从 1 开始。引用或转发前请核对原文和许可。
- 同一任务可同时保有摘要与正文引用。请按每个 refs 中的原编号调用 `get_evidence`，不要自行拼接段号或替换来源。

## 可选的模型任务

默认只提供上述六个只读工具。在客户端启动参数中追加 `--allow-model-jobs` 并重启 MCP 进程后才会注册 `submit_model_job`。该工具可从已完成的原始综述、证据图谱或审稿派生新任务。提交后用返回的 job_id 调用 `task_summary` 查询进度。

```json
{"project":"Sleep","source_id":2,"kind":"evidence"}
```

示例中的 2 应替换为实际综述编号。kind 为 evidence 时从原始综述构建证据图谱。kind 为 audit 时，source_id 可选原始综述或带假设的图谱，分别审核综述结论或跨研究讨论。对图谱审稿，使用审稿任务的 job_id 调用 `get_hypothesis`，从 review 中取得 verdict、reason、revision、id、refs，再用同一 job_id 调用 `get_evidence` 复查引用。审稿意见只针对讨论文本，不代表模型已验证假设或后续研究问题。

若要从普通摘要证据图谱构建开放全文增强版，可使用下列参数。将 6 替换成已完成的普通摘要图谱任务编号。审稿任务和已增强的图谱不能作为全文增强的来源。

```json
{"project":"Sleep","source_id":6,"kind":"fulltext"}
```

全文增强最多处理 8 篇实证研究，每篇最多调用模型一次，跨研究对照最多再调用一次。所有模型任务均可能将论文内容发送至本地工作台指定的模型并产生费用。每次提交都会新建任务，请勿重复提交来查询进度。适配器不提供定时订阅和筛选决定写入工具。

## 依据审稿意见补证并复审

通过 `submit_model_job` 提交一次补证任务。将 4 换成原审稿任务编号。

```json
{"project":"Sleep","source_id":4,"kind":"loop"}
```

也可在仓库根目录使用工作台的 Python 环境直接调用 CLI。两种入口任选其一，避免重复计费。

```bash
.venv/bin/python review/agent.py Sleep --loop-from 4
```

每轮最多读取 6 篇新摘要、调用模型 3 次，不会将候选文献写入原课题或启动定时任务。使用新任务编号调用 `task_summary`，检查 `loop.source` 对应的原审稿、`loop.query` 检索式、`loop.total` 命中数、`loop.candidates` 候选 PMID、`loop.items` 原始条目与补证理由、`loop.calls` 调用记录及 `loop.stop` 停止原因。候选文献不一定被最终引用。按 `claims` 数量从 1 开始调用 `get_claim`，对照 `claim` 与 `review`，再将其中的引用编号交给同一任务的 `get_evidence` 核对原句。

补检任务的 `get_claim` 还会返回 revision_context。original_refs 对应原稿，nearby_refs 是从原证据段落补引的句子，new_refs 来自新增论文。仅修订实际引用的句子可在该任务内通过 get_evidence 获取，已删去的初审原句请查询来源任务。task_summary 的 loop.verification 记录完稿时联网复核的结果。旧任务可能没有这些字段。请分别检查来源匹配、出版提示和模型复审判定。
