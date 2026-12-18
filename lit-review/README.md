# lit-review 配套文件

本目录是 `docs/literature-review.md` 的可审计附件。主报告是面向工程实现的 related-work survey（检索日期 2026-12-18），不是 PRISMA 系统综述。

## 文件

- `candidates.json`：候选文献池（67 条），字段包括：
  - `ref_no`：与主报告 §6 的编号对应；
  - `citation`：作者-年份简写；
  - `title`、`authors`、`year`、`venue`、`volume`、`pages`、`doi`、`url`、`arxiv`；
  - `role`：`target` / `pre` / `post_citing` / `post_adjacent`；
  - `themes`：主题标签；
  - `cites_target`：`true` / `false` / `"unknown"` / `null`（`null` 用于 pre 条目）；
  - `evidence`：`fulltext` / `key_sections` / `abstract` / `metadata`；
  - `note`：核实说明。
- `citation-graph.csv`：OpenAlex 引用图骨架的 21 条 `post_citing` 记录，含年份、题名、DOI、主题、证据级别、备注。
- `search-log.md`：检索入口、查询、结果、失败/限流与全文获取记录。
- `cache/`：关键 HTML/PDF 及提取文本缓存（用于复核；部分文件体积较大）。

## 证据分级

- `fulltext`：已读全文或主要章节（目标论文、NAPAC'19、Dovlatyan 2022）。
- `key_sections`：已获取全文并核对摘要、方法/结论关键段（Neustock 2019、Huebl & Mitchell 2026、Huhn & Velotti 2025、Antonsen 2022 报告幻灯片）。
- `abstract`：只核对到摘要/会议摘要。
- `metadata`：只核对到题名、作者、出处、DOI 等书目信息。

## 引用图口径

- 骨架：OpenAlex 目标 record `W2913433472` 的 21 条 `filter=cites:` 结果。
- 交叉核对：Semantic Scholar 17 条 citations、OpenCitations 17 条、Crossref 被引数 18。
- 2025–2026 年两篇同组论文（Vlasov 2025 PPPS、Vlasov 2026 IVEC helix TWT）为作者检索补入，`cites_target` 为 `"unknown"`，不能视为已证实的引用关系。
- `post_adjacent` 条目多数未被引文库显示为目标论文的 citing works；其中 JuTrack、cheetah、Huhn & Velotti、Qiang 2026、Dhamrait 2026 的参考文献列表已核对为不含目标论文（`false`）。

## 复核方式

- 主报告 §6 的编号与 `candidates.json` 的 `ref_no` 一一对应。
- 对 `fulltext`/`key_sections` 条目，优先查看 `cache/` 中对应的 `.txt` 或原始 HTML/PDF；对 `abstract`/`metadata` 条目，不应把摘要之外的推断当作事实。
- 目标论文的正式书目以 Crossref DOI `10.1063/1.5079629` 与 AIP 页面为准；本地 `paper.fulltext.txt` 是 arXiv v1 内容，主报告已注明可能存在的排版差异。
- 检查引用数、新增 citing works 时，建议重新查询 OpenAlex/Semantic Scholar/OpenCitations，并注意各库对会议论文与预印本的覆盖差异。

## 重要提醒

- 这是一份面向实现的 related-work survey，不是穷尽式综述；引用图会随时间增长，2026 年预印本/会议论文可能尚未被引文库收录。
- 报告中“2018 年前未发现伴随束流光学论文”是本次 Crossref/INSPIRE 题名/主题检索范围内的结论，不能外推为绝对不存在。
- 未核实全文的文献均在主报告与 `candidates.json` 中标注；不要把摘要信息扩展为全文事实。
- 本目录不包含任何授权文本或环境配置；书目信息与 DOI/URL 均为公开可核验信息。
