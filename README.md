# PMID Review

[在线筛选](https://pmid.modelgate.website/) · [证据复审演示](https://pmid.modelgate.website/workflow.html) · [本地工作台](review/README.md) · [MCP 接入](review/MCP.md) · [English](README_EN.md)

把 PubMed 文献整理成一份可以复查的筛选清单。逐篇阅读标题和摘要，选择纳入、待定或排除，并记录决定的理由。

## 直接在浏览器中筛选

1. 在 [PubMed](https://pubmed.ncbi.nlm.nih.gov/) 检索，选择 **Send to → Citation manager → Create file**。
2. 在 [网页版](https://pmid.modelgate.website/) 打开下载的 `.nbib` 文件，或先点击「体验示例」。
3. 按 PMID 去重后逐篇筛选。导出 CSV 与合作者交流，离开前点击「保存进度」下载 JSON，下次打开此文件继续。

文献与笔记仅在当前浏览器页面中处理。网页不会自动备份，单个文件上限 20 MB。打开 PubMed 原文链接时浏览器会访问对应的 PMID 页面。

## 在本机持续跟踪课题

通过 [研究工作流与 Agent API](review/README.md#agent-研究工作流) 提交检索和综述任务。查看按主题和年份组织的文献图谱，使用纳入、排除反馈调整阅读顺序，展开模型结论核对摘要原句，选择另一个模型逐条审稿并查看修订建议。可按课题订阅每日更新。

在本地选择「构建证据图谱」，或打开一份综述，点击「从本稿构建证据图谱」。按研究对象、比较条件和主要结果对照论文，点击假设关系即可展开原始摘要。可单独审查跨研究讨论，导出附原句和修订建议的 Excel。Agent 可通过[本地 MCP 接口](review/MCP.md)按需读取这些数据。

在摘要图谱中选择「用开放全文补充证据」，可以核对方法、结果和作者明示的局限，逐篇查看选段覆盖与原文许可。通过「复核 → 联网核验原句」重新获取公开来源，找出已变化或无法定位的引文。[查看全文及核验接口](review/README.md#从摘要图谱核对开放正文)。

审稿发现证据缺口后，可启动[自主补检与复审](review/README.md#自主补检与复审)。Agent 会补检 PubMed、对照新摘要修订结论，并在一轮复审后停止。可以逐条对照原稿、审稿意见、修订和实际引用。

本地版支持直接输入 PMID 或检索式、记录导入批次、识别元数据变化、查看出版提示、按篇查询 Crossref 被引数、选配翻译模型及导出 Excel。两版独立运行，筛选进度不互通。

使用 Python 3.11+ 和 uv，在仓库根目录运行以下命令。

```bash
uv venv
uv pip install -r review/requirements.txt
.venv/bin/python review/app.py
```

访问 [127.0.0.1:5186](http://127.0.0.1:5186/)。本地版没有账号隔离，请勿直接暴露到公网。参见[使用说明与测试方法](review/README.md)。

![本地工作台示例](review/preview.png)

## 项目结构

- `web/` 为静态网页版，可独立托管，无构建步骤。
- `review/` 为 Flask 和 SQLite 本地工作台。
- [3.1](3.1/README.md) 为旧版 WebUI，1.0 至 2.1 为早期实现，4.0 为独立实验脚本。

[MIT License](LICENSE)

## 发布静态演示站

在仓库根目录运行 `bash tools/build-demo.sh`，从当前提交生成 `dist/`。目标目录需为空，也可传入新的输出目录。发布目录中的 HTML、CSS、JS 与本地工作台源码 ZIP 可独立托管。GitHub Actions 在主分支及其 PR 上运行离线测试并打包站点。在线演示不连接本机数据库或模型。

[睡眠与记忆案例](https://pmid.modelgate.website/workflow.html)展示一次补检和复审的结果。点击引文可到原始论文核对。需要实际运行时，请下载本地版并按 `review/README.md` 配置。
