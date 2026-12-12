# PMID Review · 文献筛选与证据图谱

基础检索、筛选和文献脉络可以独立运行。生成综述、提取证据和审稿需配置模型。使用 [MCP 接口](MCP.md)可让 Agent 按任务读取论文、研究假设、审稿及对应原句。

## 从仓库根目录启动

使用 Python 3.11+ 和 uv。

```bash
uv venv
uv pip install -r review/requirements.txt
.venv/bin/python review/app.py
```

打开 [本地工作台](http://127.0.0.1:5186)。已有虚拟环境时只需安装依赖并启动。仅供本机个人使用，没有账号隔离。课题保存在 review/review.sqlite3，备份请在停服后复制该文件。Excel 供查阅，不支持还原数据库。

1. 新建课题。粘贴 PMID，或切换到 PubMed 检索，试试 `sleep[Title] AND memory[Title] AND 2024[dp]`。可设置 NCBI_EMAIL 作为联络邮箱。
2. 检索按发表日期最多取 500 条，每次 EFetch 请求最多 100 条。范围过宽时按年份拆分或使用 PMID 分批导入。核对命中数、实际请求和未返回记录。只解析 PubmedArticle，书籍章节等其他类型会列入未返回或不支持清单。
3. 浏览摘要，填写备注并点击状态保存。排除必须有理由。切换文章保留本页草稿，刷新前请保存。Crossref 被引数按篇点击查询，空白表示未获取。出版提示来自 PubMed 记录中的部分类型和关联条目，请回原文核实。
4. 从导入历史复用检索式，手动再次导入。相同 PMID 更新元数据并保留决定，标题或摘要变化会清除旧译文。最近一批变化可直接筛选。不会自动删除这次未命中的旧文章，也不会保存原始 XML 或旧版全文。
5. 导出整个课题的文献、批次、筛选历史。时间为 UTC。当前页面过滤不影响导出范围。

## 可选翻译

启动前设置 REVIEW_MODEL 为已部署的模型名。默认请求本机 http://127.0.0.1:11434/v1 下的 chat/completions，可设置 REVIEW_BASE_URL 和 REVIEW_API_KEY 使用兼容服务。仅在点击翻译时发送单篇标题与摘要。外部服务可能收费，使用前确认数据许可。译文应对照原文检查，尤其注意数字和否定词。

## 审核与后续研究

基线 46e5fcc。3.1/core/sort.py 将单篇被引量与批次总引用量乘以指定比例比较。100 篇各被引 10 次时，10% 门槛为 100 次，结果为空。此次保留原有含义，将非数值转为空值并排除出引用比较。新工作台保留全部候选供人工判断。3.1/core/base.py 对年份和期刊缩写有强假设，Crossref 请求也缺少超时。新入口增加日期回退、结构化摘要、批量读取、限速和有限重试。4.0 独立脚本未接入，未运行全文下载。

下一步可用已完成人工筛选的多个课题做盲测。冻结每个课题的候选集、历史引用快照和人工纳入名单，按课题划分开发集与验证集。固定阅读预算，比较按日期、按被引数、按研究问题相关性排序的纳入召回率，逐篇检查漏掉的关键研究。没有历史引用快照时需标注使用当前数据造成的时间偏差。排序仅调整阅读顺序。

离线测试运行 `.venv/bin/python -m unittest discover -s review`。接口依据见 [NCBI E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25499/) 和 [PubMed Help](https://pubmed.ncbi.nlm.nih.gov/help/)。

## Agent 研究工作流

在本地工作台选择「研究工作流」。每个任务先按可选检索式更新当前课题，再使用整个课题建立图谱和初筛队列。研究范围不同请分开建课题。原有课题首次使用请重新检索或重新导入 PMID，以补充参考文献数据。仅使用本地课题时不会联网更新来源。

### 供程序调用

服务运行后，从仓库根目录执行以下命令。标准输出为 JSON，任务跨页面保存。调用方等待超时不取消任务，按返回的编号继续读取。

```bash
.venv/bin/python review/agent.py Sleep --query 'sleep[Title] AND memory[Title] AND 2024[dp]' --question 'targeted memory reactivation during sleep'
.venv/bin/python review/agent.py Sleep --question 'targeted memory reactivation during sleep' --limit 8 --ai > report.json
.venv/bin/python review/agent.py Sleep --list
.venv/bin/python review/agent.py Sleep --job 1
```

本机 HTTP 接口使用 `?project=Sleep` 指定课题，POST 使用 JSON。仅将端口 5186 暴露给可信本机进程。单进程串行处理，同一课题同时只能有一个待执行或执行中的任务。进程重启后会将未完成的运行标记为失败，已排队任务会继续处理。运行依赖 SQLite 3.35 或以上。

| 方法和路径 | 用途 |
|---|---|
| POST /research/jobs | 提交 `{"query":"sleep[Title]","question":"sleep quality","ai":false,"limit":8}`，返回 202 和 id。空 query 使用当前课题 |
| GET /research/jobs | 最近 100 次任务和当前订阅 |
| GET /research/jobs/1 | 读取状态、输入、结果与 stale 标志。状态为 queued、running、done 或 failed |
| POST /research/watch | 同任务参数加 enabled。每个课题一个订阅，enabled 为 false 时取消 |
| POST /decision/123 | 为 PMID 123 提交 `{"decision":"纳入","note":"符合标准"}`。这会影响下一轮排序 |

### AI 与监测

设置 REVIEW_BASE_URL、REVIEW_MODEL，按需将 REVIEW_API_KEY 注入进程。默认走 Chat Completions，设置 REVIEW_PROTOCOL=responses 使用流式 Responses。模型服务需要支持相应接口。任务会发送研究问题、选中文献的标题、年份、出版提示和摘要句段，模型调用可能计费。不要把密钥写进仓库、报告或命令行参数。

```bash
.venv/bin/python review/agent.py Sleep --watch --query 'sleep[Title] AND memory[Title] AND 2024[dp]' --question 'targeted memory reactivation during sleep'
.venv/bin/python review/agent.py Sleep --stop-watch
```

启用后约 24 小时运行首次检查，服务停止期间不执行。页面开启的监测只更新图谱与提示。命令行显式加 `--watch --ai` 才会订阅模型综述，可能持续产生费用。问题文本须保持一致才能关联同一课题中的历史综述。模型、提示词、文献指纹和样本上限未变化时复用旧结果。原始检索每次最多 500 篇，会额外回查上版结论引用的旧 PMID。复核标签来自来源变更、原记录缺失或与新增文献的图谱关联。旧来源未返回时 AI 任务失败，此时运行相同条件的非 AI 任务查看缺失清单。导入先于模型调用，模型失败不会回滚已导入的文献。

### 解释结果

- **队列**。标题和摘要经 TF-IDF 向量化，初期按英文研究问题匹配。纳入、排除各至少 2 篇后，按当前课题标签训练逻辑回归，每五个待筛位置分配三个高分、一个接近分类边界及一个较少见主题。标签变化后重新运行图谱。未做独立召回率验证，不自动排除低分论文。
- **图谱**。K-means 给出主题关键词。citation 来自 PubMed XML 的参考 PMID，similarity 是每篇最近邻中余弦相似度至少 0.12 的无向关系。主题编号在不同版本之间可能变化。共同参考文献按当前课题内引用次数排列，不能据此判定研究质量。
- **范围**。每轮最多选择 1–24 篇有效摘要，先考虑新增和变化，再考虑人工纳入和待筛顺序。排除项、已标识撤稿及无摘要论文不参与综合。单轮抽样可能漏掉重要文献，不能替代全面的系统综述。
- **证据**。claims 中的 refs 对应 evidence，键为 PMID、摘要段号和句号序号。context 为按 PubMed AbstractText 构造的摘要段，start 与 end 是段内 Unicode 字符偏移，末位不包含。程序检查引用存在以及分歧是否涉及至少两篇不同论文。语义支持、样本可比性、结论有效性仍需核查。输出保存在本地数据库，公开分享前请检查摘要使用权和课题隐私。

## 独立审稿与可重复的小样本检查

在研究工作流的历史版本中选一份含结论的 AI 综述，选择审稿模型，点击「逐条审稿」。每次点击单独调用一次模型，可产生费用。审稿使用冻结的原稿结论、引用原句和这些句子所在的摘要段落，不重跑检索或修改旧稿。旧稿已过期时，审稿仍只针对那个版本，请单独检查最新证据。模型独立调用并不保证独立判断，尤其是同一模型兼任作者和审稿人时。

```bash
# 2 是示例综述任务编号，请替换为本课题实际编号
.venv/bin/python review/agent.py Sleep --audit 2 > audit.json
# 显式选择已配置的审稿模型
.venv/bin/python review/agent.py Sleep --audit 2 --reviewer MODEL_NAME
```

通过 `POST /research/jobs?project=Sleep` 提交 `{"audit":2}`，可附加 `reviewer` 字段指定模型。服务端以 REVIEW_AUDIT_MODEL 为默认值，未设置时使用 REVIEW_MODEL。REVIEW_AUDIT_ALTERNATIVES 可列出逗号分隔的备选模型名。可用配置由 `GET /research/jobs` 的 reviewers 字段返回，实际可用性取决于上游权限和额度。限流时不会切换模型或自动重试。审稿结果单独保存，后续证据更新仍与原始综述比较。同一份原稿有多次成功审稿时，可在最近 100 个任务中选择另一版并排核对判定与引用。

审稿结果在 result.audit 中。source 为原稿任务编号。reviews 的 id 从 1 开始，依次关联原稿 claims。每条判定为支持、部分支持、证据不足或证据相反，给出理由和本条引用范围内的句段编号。非支持项附修订建议。审稿任务检查原句位置与判定覆盖范围，拒绝跨条引用、错误编号和缺项。服务端回传的模型名和 token 数量在可用时记录为 served_model 和 usage。不要将“支持”自动解释为事实已证实或论文可靠。

`review/benchmark_audit.py` 是 6 个合成样例的人工设计检查，涵盖数字方向、因果外推、统计不显著和时间外推。配置模型环境后运行 `.venv/bin/python review/benchmark_audit.py` 会发起一次独立模型请求。预设答案不发送给模型。exact 是四分类一致数，binary 是支持与需复核两组的一致数。该检查不估计真实文献审稿准确率。常规 unittest 仅使用模拟响应。

## 证据图谱和跨研究讨论审查

「更新图谱与队列」用于浏览课题的引用和文字相似关系。「构建证据图谱」使用模型提取每篇研究的证据并比较待检验假设。还可以在既有综述中点击「从本稿构建证据图谱」，保持样本顺序和研究问题不变。此时系统核对每篇论文的元数据、摘要及筛选状态指纹，样本已变化会要求重新生成。派生过程不重跑 PubMed 检索。

1. 每篇研究记录问题、对象与样本、设计、比较条件、结果、统计数据和作者明示的局限。无据可引的字段可为空。非空统计字段必须包含数字并逐字出现在其引用的原句里。其余字段为模型概述，检查引用归属不等于检查了每个数字和语义。
2. 研究方案和综述不进入实证比较。PubMed 类型和标题中的研究方案标识会约束模型分类。研究关系至少需要两篇有结果的论文，每条关系必须引用该篇结果的原句。讨论至少引用两篇关联研究。方向、条件不同、未见差异或不确定均需核查，假设和待研究问题不等于已证实的结论。
3. 选择「审查讨论」可发起一次独立模型调用，仅核查各条讨论及其引用。默认聚焦第一条需复核的讨论，保留原稿和审稿意见。论文各字段、假设本身和建议的后续问题仍需核验。
4. 导出 Excel 包含任务概览、研究提取、假设对照、原句索引。讨论审查完成后多一张讨论审稿表，可在意见、原讨论和原句间跳转。

### 命令行和接口

以下示例互相独立。2 和 8 为示例任务编号。先通过 `--list` 查看本课题编号。

```bash
# 直接使用当前课题，指定 --query 可在提取前增量检索
.venv/bin/python review/agent.py Sleep --question 'sleep and memory consolidation' --evidence --limit 8
# 使用综述 2 的原样本
.venv/bin/python review/agent.py Sleep --evidence-from 2
# 对图谱 8 的跨研究讨论进行审稿
.venv/bin/python review/agent.py Sleep --audit 8
```

| 请求 | 用途 |
|---|---|
| POST /research/jobs?project=Sleep，正文 `{"evidence":true,"question":"sleep and memory","limit":8}` | 新建证据图谱，默认启用模型 |
| POST /research/jobs?project=Sleep，正文 `{"evidence_from":2}` | 从同课题的原综述派生图谱 |
| POST /research/jobs?project=Sleep，正文 `{"audit":8}` | 审查图谱讨论，可选 reviewer |
| GET /research/jobs/8/evidence.xlsx?project=Sleep | 导出该快照，使用审稿任务编号可包含审稿表 |

结果在 `result.knowledge`。studies 按 PMID 关联字段，hypotheses 的 links 描述各研究对假设的关系，discussion 和 gap 分别记录讨论与待验证问题。refs 须在同一任务的 knowledge.evidence 中查找。讨论审稿位于 result.audit，scope 为 discussion，reviews 的 id 从 1 开始对应假设顺序。此处的图谱以 PubMed 摘要为依据。可按下方步骤单独补充开放正文。

### 成本与更新

每轮最多 24 篇。每 8 篇一批提取，有至少两篇实证结果时再进行一次跨研究比较。模型服务可能按调用计费。缓存按课题隔离，模型、研究问题、提示词和输入一致时可复用已通过字段校验的批次。跨研究比较失败后可重新提交；同一问题最近一次证据任务的输入签名相同时复用整张图谱。usage 是服务返回的 token 统计，不是费用账单。

UI 默认监测不调用模型。若需每日自动生成证据图谱，命令行使用 `--watch --evidence --ai` 并提供 `--question` 和 `--query`，会覆盖该课题的原有监测，可能持续计费。旧研究的结果与讨论会用于匹配可能受更新影响的证据；直接提取和固定综述样本两种方式应明确区分。每次更新仅分析本轮样本，不保证覆盖所有历史研究。通过 `--stop-watch` 关闭。

## 从摘要图谱核对开放正文

在摘要证据图谱中点「用开放全文补充证据」。如果打开的是讨论审稿，按钮会回到该审稿的来源图谱取样。完成后，展开「逐篇查看正文来源、许可和补齐项」。点击一篇论文，核对结果、统计数据和研究局限的原句，或回到原摘要图谱对照。全文版 Excel 增加「全文覆盖」表。

```bash
# 8 为已完成的摘要图谱编号，13 为示例全文任务编号
.venv/bin/python review/agent.py Sleep --fulltext-from 8 > fulltext.json
.venv/bin/python review/agent.py Sleep --audit 13 > audited.json
# 对已下载的任务重新获取公开来源，不依赖本地工作台或模型
.venv/bin/python review/verify.py audited.json > source-check.json
```

| 请求 | 作用 |
|---|---|
| POST /research/jobs?project=Sleep，提交 `{"fulltext_from":8}` | 从同一课题的普通摘要证据图谱派生新图谱。限 1–8 篇实证研究，研究方案与综述保留摘要记录 |
| POST /research/jobs/13/verify?project=Sleep，提交 `{}` | 同步联网核验该任务的引文，不改动原快照。可核验综述、图谱及审稿 |
| GET /research/jobs/13/evidence.xlsx?project=Sleep | 下载含正文来源与段落索引的工作簿 |

**来源和范围**

1. 工作台在入队和执行时核对课题的本地文献指纹。它向 [Europe PMC](https://europepmc.org/RestfulWebService) 查询实证论文的 PMID，再用 [NCBI PMC](https://pmc.ncbi.nlm.nih.gov/tools/developers/) EFetch 批量读取标为开放获取的 JATS XML，交叉核对 PMID 与 PMCID。首版仅自动选取文章许可元数据明确为 CC BY 或 CC0 的正文。若记录缺失、许可不符或编号无法唯一核对，会说明原因并沿用摘要。识别到 PMC 撤稿关联等风险标记时停止比较。来源接口整体失败时任务可能失败。分享与再利用请逐篇查阅[原文许可](https://pmc.ncbi.nlm.nih.gov/tools/openftlist/)和署名要求。
2. 正文段号从 1 开始，按可解析的叙述段落顺序编号。优先选取作者讨论的局限、样本、结果和方法，按英文标题和关键词排序，每篇选段与章节标题合计最多 22,000 字符。只取不超过 5,000 字符的段落。忽略图表、补充材料、含公式标签的段落等。未解析 PDF 页码、表格或图像。不要把正文选段当作通读全文。
3. 引文键为 `PMID:body:段号:句序号`，原摘要仍为 `PMID:段号:句序号`。正文使用规范化文本，折叠空白，以 `^(...)` 和 `_(...)` 表示上下标，文献交叉引用用方括号分开。段落内偏移采用 Unicode 字符位置。fulltext_hash 是按顺序对全部解析出的章节名与段落文本做 JSON 序列化后的 SHA-256，未对 PDF 或原 XML 文件计算。按键查看载有引文的章节、完整段落、PMCID 和许可。分句和段号可能随解析规则或原文版本改变。
4. 模型逐篇获得研究问题、论文元数据、摘要和选段。每篇最多调用一次，有新字段且至少两篇可比时再比较一次。研究问题、模型、提示词和输入相同的已核准提取可复用。重新检查会访问外部文献接口，材料变化可能引发新的模型费用。每日监测不会自动发起全文任务。
5. 仅用有正文引用的新字段补充或更新研究卡。非统计字段中的阿拉伯数字若未在引句找到相同数字，会放弃该字段的改写并记录原因。统计量须逐字出现在一条正文引句里，程序还排除部分方法段、判定阈值和样本计数。这些规则无法核实所有单位、正负号、指标对应关系或作者归属。必须核查原始报告，尤其注意讨论部分可能转述其他研究。

**供 Agent 使用**

`result.knowledge.fulltext.source` 为来源图谱编号。`papers` 中每篇都有 status 与 reason，成功取段时有 included_paragraphs 和 total_paragraphs。filled 表示摘要空缺已补齐，revised 表示原字段已重新提取，rejected 记录因数字未匹配而保留原状态的字段。unchanged 为真时沿用原图谱的研究卡和讨论。未取到正文的论文仍可能按原摘要参加比较。全文图谱与审稿均不覆盖原图谱，也不会替换每日监测基准。

**重新核验来源**

在「复核」中点「联网核验原句」，可下载本次核验记录。命令行脚本接受完整的单个任务 JSON，也支持标准输入 `-`。核验会把被引 PMID 发给 PubMed，有正文引用时还会查询 Europe PMC 与 PMC。不会发送研究问题、笔记或模型生成的文字，不消耗模型额度。

核验结果的 counts 汇总逐句状态。refs 中的 uses 指向研究字段、假设关系、讨论或审稿条目。match 要求原句、段落上下文、位置、标题和来源指纹等一致。撤稿、来源未返回、引句或上下文变化、指纹变化会分别报告。publication_flags 列出当前 PubMed 出版提示，也请逐项核实。命令行退出码 0 表示全部匹配，1 表示存在未匹配项，2 表示输入或请求异常。匹配成功只能说明核对时能从所用接口和解析版本复现这些引文，不能证明论文可靠、样本无偏或讨论得到充分支持。

## 自主补检与复审

在已完成的综述审稿或证据图谱讨论审稿中，找到含待复核意见的版本，点击「自动补检与复审」。任务会自动生成检索词、补检 PubMed、阅读候选摘要、修订原结论并另行调用模型复审。初审、筛选记录和监测基准保持不变。现阶段每次只运行一轮，不会自行重复提交。

```bash
# 把 14 替换为当前课题中的初审编号
.venv/bin/python review/agent.py Sleep --loop-from 14 > cycle.json
.venv/bin/python review/verify.py cycle.json > checked.json
```

也可向 `POST /research/jobs?project=Sleep` 提交 `{"loop_from":14}`，使用返回的任务编号读取结果。MCP 客户端可参阅[接入指南](MCP.md)。读取现有结果请使用 `--job`，再次提交同一初审会创建新的付费任务。

- 每轮按原稿顺序处理前 3 条需复核意见，最多调用模型 3 次，限制的是调用次数，费用随输入、输出和模型而变。规划与改写使用工作台模型，复审使用默认审稿模型。两者可能相同。
- 模型给出两组英文关键词，程序构造标题和摘要检索式。若 PubMed 不识别部分条件，可缩减为每组首项再检索一次。仅从最新 500 条命中中选取本课题外的前 18 个 PMID 获取元数据。过滤无摘要、过长、出版提示和可识别的综述、方案后，至多向模型发送 6 篇新摘要。候选不会写入课题。检索词会发送给 PubMed，初审内容与选中材料会发送给所配置的模型。
- 每条修订必须引用该条初审对应的原始证据，可引用新摘要。无法定位的引用、串用其他条目的旧证据或遗漏意见会使任务失败。若仍有未通过复审的修订，交给读者核查。未引用新增研究时只代表对已有主张作了调整，不能据此排除相关研究存在。
- `result.loop` 保存来源编号、初始及实际检索式、命中数、候选标题、已读 PMID、实际引用的新 PMID、调用记录和停止原因。按顺序将 items 与 result.claims 及 result.audit.reviews 对照。items 的 id 指向原审稿。原句在 result.evidence 中，可在「复核」页联网检查。核验原句和评判证据是否充分是两个独立步骤。

### 补回同一篇论文中漏引的证据

程序在初审原句所在段落内向前、向后各查看最多两句。它复用原任务的分句规则和字符位置，不跨段落，也不挪用其他意见专属的旧引文。模型必须明确引用补充句的编号，复审才会把它算作依据。相邻原句、原始引文、新论文在界面和报告里分别标识。额外阅读这些句子可能增加本轮输入长度。

修订复审后，工作台会自动联网核验本轮引用，向 PubMed 发送被引 PMID，涉及正文时还会查询 Europe PMC 与 PMC。不增加模型调用。结果保存在 `result.loop.verification` 中。若核验未完成，仍会保存草稿，标记为需要复核。任务完成只说明工作流已经结束。请同时检查 all_matched、publication_flags 和 result.audit.flagged。复核页可手动重查，完稿时的核验记录保持不变。

在补检结果中点击「下载离线复审报告」，或使用 `GET /research/jobs/18/cycle.html?project=Sleep` 并替换示例任务编号。HTML 可离线打开和打印，包含原文、初审意见、修订、复审结果、检索记录和可跳转的引文。历史任务若没有完稿核验记录，报告中会注明未完成。报告含课题与论文引文，分享前请检查隐私及原文许可。
