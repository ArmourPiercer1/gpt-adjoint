# 检索日志（2026-12-18，Asia/Shanghai）

本日志记录本次 related-work survey 的主要检索入口、查询、结果与失败情况。它是 `docs/literature-review.md` 的审计附件；主报告中的结论以实际获取到的元数据/摘要/全文为准。

## 1. 目标论文核实

| 步骤 | 入口/查询 | 结果 |
|---|---|---|
| Crossref 标题检索 | `GET https://api.crossref.org/works?query.bibliographic=Adjoint Approach to Beam Optics Sensitivity Based on Hamiltonian Particle Dynamics&rows=5` | 命中 DOI `10.1063/1.5079629`，*Physics of Plasmas* 26(1), 013109 (2019) |
| Crossref DOI 元数据 | `GET /works/10.1063/1.5079629` | 题名、作者、单位、收稿 2018-11-01、接收 2018-12-14、在线 2019-01-25、ISSN、参考文献数、被引数 18 |
| Semantic Scholar | `GET /graph/v1/paper/DOI:10.1063/1.5079629` | arXiv:1807.07898、CorpusId 119229525、citationCount 17、referenceCount 17 |
| arXiv | `https://arxiv.org/abs/1807.07898` | v1 2018-07-20，9 pages, 3 figures，physics.acc-ph |
| AIP 页面 | 出版社页面（搜索引擎结果） | 核对 Phys. Plasmas 26, 013109 (2019) 与收稿/接收日期 |

## 2. 引用图

| 入口 | 结果 |
|---|---|
| OpenAlex | 目标 record: `W2913433472`，`cited_by_count=21`，`publication_year=2019`；`filter=cites:W2913433472` 返回 21 条，已存入 `citation-graph.csv` |
| Semantic Scholar | `/citations` 返回 17 条；`/references` 返回 17 条 |
| OpenCitations | `https://api.opencitations.net/index/v2/citations/doi:10.1063/1.5079629` 返回 17 条 |
| Crossref | `is-referenced-by-count=18` |

**说明**：引用图以 OpenAlex 21 条为主骨架；Semantic Scholar 与 OpenCitations 的结果与之大部分重合。2025–2026 年的两篇同组会议论文（Vlasov et al. 2025 PPPS；Vlasov et al. 2026 IVEC helix TWT）是通过 Crossref 作者/题名检索补入的，尚未在引用图中出现，故在报告中标记为“关系未确认”。

## 3. 主题检索

### 3.1 Crossref（`api.crossref.org/works`）

代表性查询（`query.bibliographic` 或 `query.title` + `query.author`）：

- `Adjoint Approach to Beam Optics Sensitivity Based on Hamiltonian Particle Dynamics`
- `adjoint electron optics` / `adjoint electron gun` / `adjoint beam optics`
- `adjoint method charged particle optics`
- `adjoint particle-in-cell optimization` / `adjoint particle-in-cell`
- `adjoint charged particle optics`
- `automatic differentiation accelerator beam dynamics`
- `automatic differentiation space charge particle-in-cell` / `automatic differentiation beam dynamics`
- `differentiable particle tracking accelerator` / `differentiable simulations for particle tracking accelerators`
- `adjoint optimization beamline accelerator`
- `symplectic verification tracking codes Taylor series` / `symplectic particle-in-cell`
- `adjoint` + author `Antonsen` / `Vlasov` / `Chernin` / `Petillo`（限制 2025-01-01 之后）
- GPT 核实：`General Particle Tracer adjoint`、`GPT beam optics adjoint`、`GPT electron gun sensitivity`、`General Particle Tracer automatic differentiation`
- 经典文献核对：`A canonical integration technique`（Ruth）、`Fourth-order symplectic integration`、`Construction of higher order symplectic integrators`、`Why is the Boris algorithm so good?`、`Canonical symplectic particle-in-cell method...`、`Higher order volume-preserving schemes...`、`An adjoint method...` 等。

**检索得到的关键新增线索**：

- JuTrack（Wan et al. 2025, CPC 309, 109497）
- Huhn & Velotti（2025, PRAB 28, 114603；arXiv:2507.08476）
- Kaiser et al. 2024 (cheetah, PRAB 27, 054601)
- Dhamrait et al. 2026 (PASC, reverse-mode memory)
- Qiang et al. 2026 (CPC 329, 110367, AD-PIC)
- Navar Root et al. 2026 (IPAC'26 THP5358, symplectic verification)
- Vlasov et al. 2025 PPPS / 2026 IVEC helix TWT（作者检索）

### 3.2 INSPIRE-HEP（`inspirehep.net/api/literature`）

代表性查询：

- `t adjoint and t beam` → 目标论文、2026 arXiv Huebl & Mitchell
- `t adjoint and t particle`、`t adjoint and t accelerator`
- `t sensitivity and t beam optics`
- `t automatic differentiation and t tracking` / `t automatic differentiation and t beam dynamics` / `t automatic differentiation and t accelerator`
- `t symplectic and t particle and t integrator` / `t symplectic and t accelerator`
- `t differential algebra and t accelerator`
- `t "symplectic" and t "sensitivity"` / `t "symplectic" and t "error" and t "tracking"`
- 经典文献与早期 AD：
  - `Reusch & Bruhwiler 1997`（High-order space charge effects using automatic differentiation）
  - `Ostiguy et al. 1997`（Automatic differentiation and lattice function matching）
  - `Berz 1990/1995`
  - `Ruth 1983`、`Forest & Ruth 1990`、`Yoshida 1990`
  - `Qiang 2018`、`Wolski & Herrod 2018`、`Titze 2016`

**GPT 检索**：INSPIRE `t "General Particle Tracer"` 返回 1997 Applications、2000 solver、2008 CSR、2010 spacecharge、2011 adaptive meshing、2015 multi-objective genetic optimization、2021 impact ionization 等。没有发现 “GPT + adjoint” 的论文；2015 遗传优化与 2000 Newton/finite-difference solver 说明 GPT 生态的优化不是伴随梯度路线。

**结果/限制**：INSPIRE 对加速器物理覆盖较好，但对电子枪/PIC 代码内部报告与 IEEE 会议论文覆盖不全；`t adjoint and t beam` 只得到目标论文与 2026 arXiv，说明用“adjoint + beam”为题名检索会漏掉外用 “sensitivity” 或 “differentiable” 的工作，因此需要结合 Crossref 与引文滚雪球。

### 3.3 Semantic Scholar

- 目标论文 metadata、references、citations 成功获取。
- `/paper/search` 端点多次返回 HTTP 429（“Too Many Requests”），主题检索主要改用 Crossref/INSPIRE/web_search。
- 对 AD 文献的 references 核对：
  - `10.1103/PhysRevAccelBeams.27.054601`（cheetah）：54 条 references，未出现目标论文。
  - `10.1016/j.cpc.2024.109497`（JuTrack）：46 条 references，未出现目标论文。
  - `10.1016/j.cpc.2026.110367`（Qiang 2026）：24 条 references，未出现目标论文。
  - `10.1145/3815572.3815749`（Dhamrait 2026）：29 条 references，未出现目标论文。
  - `10.1103/cbds-lst1`（Huhn & Velotti 2025）：S2 以该 DOI 查询返回 404；改读 arXiv HTML 全文，未出现 “Antonsen”。

### 3.4 OpenAlex

- 目标 record 与 21 条 citing works 成功获取。
- 后续 `search=` 请求多次返回 HTTP 429（`Retry-After` 约 35000 s 量级），未继续依赖 OpenAlex 做主题检索。
- 403/429 期间改用 Semantic Scholar、Crossref、INSPIRE、OpenCitations。

### 3.5 OpenCitations

- `GET https://api.opencitations.net/index/v2/citations/doi:10.1063/1.5079629` 返回 17 条；用于交叉核对 Crossref 可索引的引用。

### 3.6 web_search / 出版社页面

代表性查询：

- `"Adjoint approach to beam optics sensitivity based on Hamiltonian particle dynamics" citing 2024`
- `Antonsen adjoint beam optics 2025`
- `NAPAC2019 Adjoint Approach to Accelerator Lattice Design Antonsen Beaudoin Dovlatyan Haber`
- `"Adjoint Equations for Beam-Wave Interaction and Optimization of TWT Design" abstract`
- `"Development and Application of Adjoint Methods in the MICHELLE Beam Optics Code" 2024 abstract`
- `"Adjoint Optimization of Self-Consistent Particle Trajectories Due to External Fields" abstract`
- `Ruth "A canonical integration technique" 1983 ...`
- `"On the impact of non-symplecticity of space charge solvers" HB2016 authors`
- `JACoW IPAC2026 THP5358 symplectic verification tracking codes Taylor series`

**结果**：找到 NAPAC2019 全文和 JACoW 页面、Antonsen UMD 报告幻灯片、HB2016 Titze 全文入口、IPAC'26 THP5358 页面、IEEE 摘要页、2024 MICHELLE 论文引用目标的页面等。

## 4. 全文获取与缓存

`lit-review/cache/` 中保存的主要文件：

| 文件 | 来源 | 用途/证据级别 |
|---|---|---|
| `2612.17314.html` / `.txt` | arXiv HTML (Huebl & Mitchell 2026) | 摘要、§II.3、§III、参考文献 [45]/[46] |
| `2507.08476.html` / `.txt` | arXiv HTML (Huhn & Velotti 2025) | 摘要、FD vs AD 关键段；未出现 Antonsen |
| `neustock2019.html` / `.txt` | Nature/Scientific Reports HTML | 摘要、方法/结果关键段、参考文献（引用目标 arXiv） |
| `napac2019-tuplm03.pdf` / `.txt` | JACoW NAPAC'19 | 包络方程伴随全文 |
| `dovtatyan_2102.07016.pdf` / `.txt` | arXiv:2102.07016 | PRAB 论文全文 |
| `titze2016.pdf` / `.txt` | JACoW HB2016 | 非辛空间电荷求解器的数值检验全文 |
| `antonsen_adjoint_icops.pdf` / `.txt` | UMD 报告幻灯片（78 页） | 作者谱系、Green 互易、束流光学/程序示例 |
| `gpt1997.pdf` / `.txt` | JACoW PAC'97 | GPT 5 阶嵌入式 RK、3D 空间电荷；关键段 |
| `gpt2000-solver.pdf` / `.txt` | JACoW EPAC 2000 | GDFsolve Newton–Raphson + 有限差分 Jacobian；关键段 |
| `vlasov_adjoint_rf2024.pdf` | indico CERN | 下载/解析失败（bad PDF/HTML），未作为证据 |

**获取失败/受限**：

- IEEE Xplore 全文（MICHELLE、Adams、TWT 等）：本环境未获得可下载全文，仅使用摘要/Crossref 元数据。
- IPAC'26 官网页面：SSL `UNEXPECTED_EOF_WHILE_READING`；Navar Root et al. 2026 仅用会议摘要。
- Google Scholar 的 “cited by” 页面：未直接抓取；没有将 Scholar 的引用计数作为独立证据。
- OpenAlex 搜索端点：429；Semantic Scholar `/paper/search`：429。
- Vlasov 2024 RF 报告 PDF：下载文件为 HTML 错误页/无法解析；不影响主结论。

## 5. 日期与快照注意

- 所有检索与页面访问均在 2026-12-18 进行。
- 引用数为该日快照（OpenAlex 21、S2 17、OpenCitations 17、Crossref 18），后续会变化。
- 2026 年 arXiv 预印本（Huebl & Mitchell 2026）和 2026 年会议论文的引用关系可能尚未完全进入各引文库；报告已把它们与“已核实引用”的工作分开表述。
