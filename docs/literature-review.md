# 文献调研报告：基于 Hamilton 粒子动力学的束流光学伴随敏感度

**检索日期**：2026-12-18（Asia/Shanghai）  
**性质**：面向工程实现的 related-work survey，不是 PRISMA 系统综述，也不追求穷尽式检索。重点回答三个问题：目标论文在学术谱系中的位置、它的直接后续和邻近工作、以及对“只做场元件输入函数参数微分、不做 BEM/CSR”的 v1 实现有什么可直接借鉴之处。  
**实现更新**：用户随后明确拒绝有限差分，要求“一次正向 + 一次伴随得到全部参数梯度”的成本结构；因此 §5.2 已从最初的 forward-tangent 建议改写为最终采用的连续伴随（costate）方案。前四节是文献调研本身，不因该实现选择而改变。  
**证据标记**：`[全文]` 表示已读论文全文或主要段落；`[关键段]` 表示已获取全文并核对摘要、方法/结论中的关键段落；`[摘要]` 表示只看到摘要；`[元数据]` 表示只核对到题名、作者、出处、DOI 等书目信息。中文为本报告整理，论文题名保留英文。  
**检索快照**：OpenAlex 记录目标论文 21 条 citing works，Semantic Scholar 17 条，OpenCitations 17 条，Crossref 18 条（各库统计时点与去重口径不同）。本报告以 OpenAlex 的 21 条为引用图骨架，用 Semantic Scholar/OpenCitations 交叉核对；另有 2025–2026 年同组工作是通过作者检索补入的，尚未出现在引用图中，已在文中明确区分。

---

## 1. 目标论文的正式发表信息与定位

**正式书目信息**

- **作者**：Thomas M. Antonsen Jr.（University of Maryland, Institute for Research in Electronics and Applied Physics；Leidos 页脚另有其单位信息）、David Chernin（Leidos, Inc., Billerica, MA）、John J. Petillo（Leidos, Inc., Billerica, MA）
- **题名**：*Adjoint approach to beam optics sensitivity based on Hamiltonian particle dynamics*
- **期刊**：*Physics of Plasmas* **26**(1), 013109 (2019)
- **时间**：Received 2018-11-01；Accepted 2018-12-14；Online 2019-01-25；期次为 2019 年 1 月
- **DOI**：<https://doi.org/10.1063/1.5079629>
- **arXiv**：arXiv:1807.07898，v1 提交于 2018-07-20，题名为 *Adjoint Approach to Beam Optics Sensitivity Based on Hamiltonian Particle Dynamics*，9 pages, 3 figures；<https://arxiv.org/abs/1807.07898>
- **出版社页面**：<https://pubs.aip.org/aip/pop/article/26/1/013109/...>（AIP 页面已核对题名、卷期、页码、收稿/接收日期）
- **核实来源**：Crossref `works/10.1063/1.5079629`；AIP 页面；arXiv 摘要页；Semantic Scholar `DOI:10.1063/1.5079629`（含 arXiv 外链）。

**定位**

这是一篇 9 页的 Letter，而不是系统综述。它做的是：在电子枪/束流光学的自洽粒子模拟框架里，**在本次检索范围内较早地把连续 Hamiltonian 系统的伴随/互易关系写成可计算的“敏感度函数”**，并用二维片状束电子枪的例子验证。其关键观察是“不用先算 δX 就能得到任意参数扰动的 δM”。文中也指出，此前伴随法已用于电路、电磁结构、气动和等离子体，但没有以此方式用于电子枪设计（目标论文 §1 及参考文献 [2]–[6]）。目标论文的主要证据类型是解析推导加一个二维片状束枪（文中称 diode）示例，而非大规模参数优化或 3D 验证。

**引用计数**

截至检索日：OpenAlex 21、Semantic Scholar 17、OpenCitations 17、Crossref 18。引用数不大，但后续引用高度集中在 **Leidos/UMD/NRL 的 MICHELLE、束-波相互作用与 TWT 系列**，以及 **Adams–Werner–Cary 的自洽发射推广**；2026 年出现了直接引用它的 **ImpactX 可逆/伴随粒子追踪**工作。

---

## 2. 目标论文的核心思想

### 2.1 抽象结构

设系统状态为 \(X\)，设计参数为 \(B\in\mathbb{R}^N\)，在基准状态 \(X_0\) 处有线性关系 \(A(X_0)\delta X=\delta B\)，指标为 \(M(X)\)，则 \(\delta M=C^\dagger\delta X\)，其中 \(C=\partial M/\partial X\)。关键是求解伴随方程

\[
A^\dagger(X_0)\delta Y=C,
\]

于是

\[
\delta M=C^\dagger\delta X=\delta Y^\dagger\delta B.
\]

因此，**一次伴随求解就给出指标对任意参数扰动 δB 的梯度**，无需显式求 δX。目标论文把计算量从“参数空间 N 维时的 N+1 次计算”降到“基准解 + 一次伴随解”的两类计算（文中表述为 “as few as two computations”）。这一点与经典伴随法（Lions 1971；Director & Rohrer 1969；Giles & Pierce 2000）完全一致，是该文的方法论骨架。

### 2.2 本问题的特殊结构：Hamilton 互易与辛面积

电子枪/束流光学中，状态不是抽象向量，而是每条轨迹的 \((x_j,p_j)(t)\)。在未扰 Hamilton 量 \(H(p,x)\) 附近，真实扰动 \(X\) 与伴随扰动 \(Y\) 各自满足线性化 Hamilton 方程（目标论文式 (3a),(3b)）。把两组方程叉乘、相减、按束流权重 \(I_j\) 求和并对时间积分，可以得到：

\[
\sum_j I_j\left[\delta p_j^{(X)}\cdot\delta x_j^{(Y)}
-\delta p_j^{(Y)}\cdot\delta x_j^{(X)}\right]_0^{T_j}
=
\text{源项（电荷/电流扰动与伴随势的乘积）}.
\]

左边是**两条扰动轨迹围成的辛面积变化**；右边可以用扰动电荷密度 \(\delta\rho\)、电流密度 \(\delta j\) 表示。再利用 Green 定理，得到目标论文的中心公式（式 (6)）：出射面处的加权辛面积变化，等于边界电势扰动乘以伴随势法向导数的面积分，加上线圈/磁体电流扰动乘以伴随矢势的体积分：

- **敏感度函数**：\(n\cdot\nabla\delta\phi^{(Y)}\)（边界法向场）和 \(\delta A^{(Y)}\)（磁矢势）；
- **可评估的扰动**：任意电极电势/形状变化（\(\delta\phi^{(X)}\) 或边界位移等效的势扰动）以及任意线圈电流、永磁体磁化变化（\(\delta j_m\)）；
- **不需要**为每个参数重新算一遍前向扰动。

这解释了文中“reciprocity”的含义：不是抽象反演，而是 Hamilton 方程在时间反演下的辛结构/互易性。目标是选取伴随解在出射面的终值（由指标对末态坐标的导数决定），然后**把伴随粒子从出射面反向积分回阴极**。因此，他们可以在不改变现有束流光学代码主要结构的情况下，通过一次“带小扰动的反向运行”得到敏感度函数。

### 2.3 三个指标与数值验证

目标论文给出三个指标的例子：束流平均横向位移、RMS 束宽、发射度。比如 RMS 宽度对应的伴随终值取 \(\delta p_{\perp j}^{(Y)}=\lambda x_{\perp j}\)，于是左边化为 \(-\lambda\,\delta\langle x_\perp^2\rangle\)；发射度则取更复杂的二次型终值（式 (10a),(10b)）。随后反向积分并提取表面法向场，作为敏感度函数。

数值示例采用二维片状束枪：约 600 个模拟粒子、120,000 个三角形网格、场与轨迹自洽迭代约 200 次。与直接改变阳极电压的基准结果相比，在 \(\lambda>0.001\) 时伴随结果与直接差分在约 1% 内一致；\(\lambda\) 太大时线性化误差增大，\(\lambda\) 太小时又落入数值微分噪声。文中报告直接差分得到的 \(\delta(\text{RMS width}^2)/\delta V\) 截距约 \(5.96\times 10^{-8}\ \mathrm{m^2/V}\)。这是一个重要工程事实：**伴随方法在本文中并非通过代码自动微分实现精确导数，而是用非线性代码做“小扰动、时间反演”的数值线性化**，因此 λ 的选取和数值噪声控制是实际实现的一部分。

### 2.4 方法边界

- 保持静态电场/磁场，\(\delta H=0\)；场由自洽粒子模拟给出。
- 伴随解与真实解共享同一套自洽场迭代/网格；目标论文强调不必为每个参数重新生成网格。
- 推导假设 \(\delta M\) 可表示为末态坐标的微分（或由末态条件构造），且扰动足够小。
- 目标论文实际展示的是 2D 问题；3D、时间相关场、强集体效应均留作展望（文中提到可推广到 time-varying 情形）。
- “伴随”在这里是**连续方程的伴随**，不是对离散代码做 reverse-mode 自动微分；这点在 4.4 节与 2026 年 ImpactX 工作的对比中非常重要。

---

## 3. 前序研究

### 3.1 经典伴随/敏感度方法

目标论文 §1 明确把伴随法追溯至最优控制、电路、电磁 CAD、气动和等离子体：

- **最优控制/PDE 约束**：Lions (1971) 的 *Optimal Control of Systems Governed by Partial Differential Equations* 给出伴随状态的 Lagrange 乘子/变分框架，是连续伴随的数学母体。
- **电路网络**：Director & Rohrer (1969) 的 generalized adjoint network 与网络灵敏度，说明“解一次伴随网络即可得到全部参数梯度”。
- **电磁结构**：Nikolova, Bandler & Bakr (2004) 将伴随技术用于高频结构的灵敏度分析；这是目标论文直接引用的“小扰动 → 梯度”工程传统。
- **空气动力学**：Jameson (1988) 的 *Aerodynamic design via control theory* 把控制理论与 Euler 方程结合；目标论文引用的是 Jameson 在 *Computational Fluid Dynamics Review* (1995) 中的版本。Giles & Pierce (2000) 的综述则系统解释了离散/连续伴随、边界条件与成本结构。
- **地球物理**：Plessix (2006) 的综述把 adjoint-state method 写成 \(L^\dagger\lambda=\partial J/\partial u\)、梯度为 \(\partial J/\partial m=-(\partial L/\partial m)^\dagger\lambda\) 的标准形式。它清楚说明：**伴随法在参数个数远大于输出个数时最优；前向切线法在参数少时更直接，但成本随参数个数增长**。

这些工作在目标论文中的作用是“方法论合法性”：束流光学只是把变量换成 Hamilton 轨迹，把约束换成 Vlasov/粒子方程，把约束的线性化与内积换成辛互易。

### 3.2 等离子体与输运中的互易/伴随：作者自己的谱系

目标论文把 Antonsen & Chu (1982) 的 *Radio frequency current generation by waves in toroidal geometry* 列为伴随方法在等离子体中的应用。Antonsen 的 2022 ICOPS 报告 *Adjoint Methods in Charged Particle Dynamics*（目录页给出的幻灯片为 UMD 的 Adjoint_ICOPS.pdf）进一步列出作者团队长期使用的“互易/伴随”脉络：

- 新经典输运与 Onsager 对称性（Hinton & Hazeltine 1976）；
- 磁化等离子体中的束驱动电流（Hirshman 1980）；
- RF 电流驱动（Antonsen & Chu 1982，即目标论文的参考文献 [6]）；
- RF 感应输运（Antonsen & Yoshioka 1986）；
- 回旋管束的 shot noise（作者综述幻灯片列有 2001 年工作）。

**证据限制**：这一节的主要证据是作者本人的综述幻灯片和 1982/2001 年论文的摘要，未逐篇核对 1976–2001 年推导细节。特别地，幻灯片把 2001 年 shot-noise 工作列为前身，但标题/作者与本次检索到的最接近论文（Antonsen, Fliflet, Calame & Levush, *Collective theory of shot noise in gyroklystrons*, Phys. Plasmas 8, 4592, 2001）并不完全一致；我们只能确认作者团队把它视为“粒子动力学伴随方法”的前身，不能据此断言该文的全部方法内容。本文只把它作为“作者谱系”的旁证，不作为目标论文核心公式的前身证据。

这条谱系解释了目标论文的“reciprocity”词汇来源：先在一个“非你所求”的辅助问题里计算场/分布函数，再用 Green 互易把源和接收点交换，投影到所求的响应上。目标论文把这种思想从输运方程带到了有限束流光学粒子轨迹。

### 3.3 束流光学、电子枪与 PIC 在目标论文之前的状态

目标论文 §1–§2 给出了清晰的“前状态”：

- 电子枪/收集极设计依赖粒子模拟代码，如 EGUN、DEMEOS、TRAK、UGUN、ARGUS、AVGUN、BOA、COCA、MICHELLE 等。文中列出 9 个代码，并明确说通常需要“launching particles, integrating trajectories, accumulating sources, updating fields”反复迭代。
- 设计优化通常是用多个参数版本做扫描/差分，N 个参数需要 N+1 次计算；目标论文正是针对这个瓶颈。
- 文中示例采用自洽场迭代 200 次、600 粒子、12 万三角形网格；这说明在这些代码中，一次前向计算的成本很高，N+1 次代价不可接受。

**检索结果**：在 Crossref 与 INSPIRE-HEP 对 “adjoint + beam optics / electron gun / charged particle optics” 的题名/主题检索中，2018 年以前没有找到以伴随敏感度直接做电子枪/束流光学的论文。最接近的“伴随粒子输运”是 Jordan (1976) 的 *An Adjoint Charged Particle Transport Method*（IEEE Trans. Nucl. Sci. 23, 1857–1861），但本次只能核对到元数据，无法确认它处理的是束流光学敏感度还是辐射/输运中的伴随重要性函数，因此不能把它当作目标论文的直接前身；更准确的表述是：**在可检索的文献中，目标论文是把伴随/互易敏感度用于电子枪束流光学的早期系统性工作，而不是伴随粒子输运的首次出现。** 这一“空白”本身也是目标论文自述的动机。

### 3.4 自动微分、微分代数与切线/变分方程

这一条线不是目标论文的直接引用链，但对今天“做参数微分”的工程实现最相关。

- **微分代数（DA）/截断幂级数（TPSA）**：Berz (1990) 用任意阶 Taylor 映射描述任意粒子光学系统；Berz (1995) 的 *Modern map methods for charged particle optics* 把方法推广到粒子光学。DA 通过截断 Taylor 级数传播，本质上是一种**前向模式**的算法微分：把每个参数作为 DA 变量，穿过跟踪映射即可得到高阶导数。它在束流物理中早于 AD 的机器学习热潮，是“无需解析推导即可得到映射导数”的传统工具。
- **1997 年的 AD 工作**：Ostiguy, Michelotti & Holt (1997) 的 *Automatic differentiation and lattice function matching* 明确讨论“AD 不只是 Taylor 映射，也可以用于一般的一阶导数和敏感度”；Reusch & Bruhwiler (1997) 的 *High-order space charge effects using automatic differentiation* 用算子重载把空间电荷/Taylor 映射传播到高阶。这些工作说明：**在目标论文之前，AD/DA 已经用于束流动力学中的映射、匹配和空间电荷，但主要是“前向/高阶 Taylor”用法，不是这里的连续伴随敏感度函数。**
- **AD 理论**：Griewank & Walther (2008) 的 *Evaluating Derivatives* 是 forward/reverse mode、计算图与代价模型的经典参考。工程上可以这样对应：  
  - forward tangent / forward-mode AD：传播 \(\dot x=\partial \Phi/\partial \theta\cdot\dot\theta\)，适合参数较少或需要完整 Jacobian 的场合；  
  - reverse-mode AD / adjoint：求 \(v^\top\partial\Phi/\partial\theta\)，适合标量指标、参数很多的场合；  
  - 目标论文的连续伴随：先解析推出伴随方程，再用时间反演的非线性代码近似求解。

这解释了为什么目标论文在 2019 年仍显得“新”：束流物理早已有 DA/Taylor 映射和 AD，但把 Hamilton 互易性显式写成可反向求解的伴随敏感度函数，并用于自洽电子枪，是另一条路线。

### 3.5 Hamilton/辛结构、保辛积分与辛误差检验

目标论文的推导完全依赖于“Hamilton 方程保持辛结构”：

- Morrison (2017) 的 *Structure and structure-preserving algorithms for plasma physics* 被目标论文直接引用，系统讨论 Hamilton/action 形式、symplectic integration、Poisson bracket 离散等。
- 数值积分基础：Ruth (1983) 的 canonical integration technique、Forest & Ruth (1990) 的四阶辛积分、Yoshida (1990) 的高阶辛分拆、Hairer, Lubich & Wanner (2006) 的 *Geometric Numerical Integration*。辛积分器不会逐点保持能量，但能保持辛形式、具有 shadow Hamiltonian、在长期积分中有受控的能量误差；这正对应目标论文“用时间反演的长轨迹”的需求。
- 带电粒子/PIC：Qin et al. (2013) 证明 Boris 算法**保相空间体积但不是辛算法**；Qin et al. (2016) 构造 canonical symplectic PIC 用于 Vlasov–Maxwell；He et al. (2016) 给出高阶 volume-preserving 格式；Higuera & Cary (2017) 的 volume-preserving 格式是相对论粒子跟踪中常用的“结构保持”方法。注意：**volume-preserving ≠ symplectic**，一个只检查 Jacobian 行列式为 1 的校验器无法替代辛校验。
- 束流动力学专用：Qiang (2018) 给出空间电荷束流动力学的 symplectic PIC 模型，并与非辛 PIC、symplectic gridless 模型对比；Wolski & Herrod (2018) 给出 s 依赖静态电磁场、弯曲参考轨道下的显式辛积分器。
- 辛误差检验：Titze (2016) 的 *On the impact of non-symplecticity of space charge solvers* 用两种数值微分方法检查 PyORBIT 中空间电荷求解器的辛性，发现 analytic (Bassetti–Erskine) solver 保辛，而 (2+5)-D PIC solver 在数值精度内不保辛，并伴随横向发射度噪声/增长。这是“为什么必须做辛校验、而且必须用数值 Jacobian 检验”的直接前车之鉴。

目标论文式 (4) 左边的“加权辛面积”就是上述辛结构的直接体现。因此，目标论文的敏感度函数不只是“一个梯度公式”，而是**以辛互易为前提的积分恒等式**；如果跟踪格式不保辛，数值伴随/时间反演会逐步偏离这个恒等式。第 4.5 与第 5 节会回到这一点。

---

## 4. 后续研究（2018–2026）

### 4.1 引用图总览

以 OpenAlex 的 21 条 citing works 为主，按主题归类如下。完整书目见 §6.2。

| 年份 | 工作（简写） | 主题 | 与目标的关系/证据 |
|---|---|---|---|
| 2018 | Lehe & An, AAC WG2 summary | 加速器计算工作组总结 | 提到目标论文的互易方法；外围引用 `[摘要]` |
| 2019 | Antonsen et al., NAPAC'19 | 加速器晶格/包络方程伴随 | 直接继承；把方法用于四维 paraxial 包络；`[全文]` |
| 2019 | Levush, IVEC | 真空电子器件设计与制造 | 外围引用，讨论制造/设计方法；`[摘要]` |
| 2019 | Neustock et al., Sci. Rep. | 离子光学伴随变量法 | 独立实现；FEM + Störmer–Verlet，13,000+ 参数；`[关键段]` |
| 2020 | Vlasov et al., ICOPS | 束-波互作用伴随 | 同组扩展到 TWT；`[摘要]` |
| 2020 | Vlasov et al., IVEC | 束-波互作用敏感度 | 同上；`[摘要]` |
| 2021 | Vlasov et al., ICOPS | 外部电路效应伴随 | 同组；`[摘要]` |
| 2021 | Vlasov et al., IVEC | 外部电路效应优化 | 同组；`[摘要]` |
| 2022 | Dovlatyan et al., PRAB | 带自场的 flat-to-round transformer | 包络矩方程 + 伴随；`[全文]` |
| 2022 | Vlasov et al., IEEE TPS | TWT 伴随方程 | 1D 大信号 CHRISTINE；3 次运行 vs N+1；`[摘要]` |
| 2022 | Vlasov et al., ICOPS | TWT 优化 | 同组；`[摘要]` |
| 2022 | Vlasov et al., IVEC | TWT 优化 | 同组；`[摘要]` |
| 2022 | Petillo et al., ICOPS | MICHELLE 制造参数敏感度 | 2D planar；固定网格；`[摘要]` |
| 2023 | Petillo et al., ICOPS | MICHELLE 2D 轴对称静场 | 扩展到轴对称、E+B；`[摘要]` |
| 2023 | Adams, Werner & Cary, ICOPS | 自洽粒子轨迹伴随优化 | 推广到场依赖发射；明确“新视角看 Antonsen 2019”；`[摘要]` |
| 2023 | Adams, Werner & Cary, IVNC | NVCT 几何优化 | 同上，应用；`[摘要]` |
| 2024 | Antonsen et al., IVEC | MICHELLE 伴随方法实现 | 静态 E+B、最小次数时间反演、制造公差；`[摘要]` |
| 2024 | Petillo et al., IVEC | MICHELLE 功能综述 | 提到 adjoint analysis integration；`[摘要]` |
| 2025 | Petillo et al., IVEC | 光发射/二次发射模型 | 外围引用；`[摘要]` |
| 2026 | Vlasov et al., ICOPS | 2.5D 束-波互作用伴随 | 从 1D 推广到 2.5D；3 次运行；`[摘要]` |
| 2026 | Huebl & Mitchell, arXiv:2612.17314 | 可逆/无 tape 的离散伴随 | 直接引用并与目标连续伴随对比；`[关键段]` |

此外，作者检索发现两篇同组 2025–2026 工作尚未进入上述引用图：Vlasov et al. (2025) 的 PPPS 报告和 Vlasov et al. (2026) 的 IVEC helix TWT 优化（§6.3）。它们是否引用目标论文，本次未从引文库确认，故不当作已证实的引用关系。

### 4.2 直接继承：束流光学、电子枪与 PIC

**（1）从电子枪敏感度到加速器晶格包络：Antonsen et al. (2019, NAPAC)**

这是最直接的理论后续。文中明确以目标论文为参考，把方法推广到“以 z 为独立变量、四维 paraxial 相空间 (x⊥, p⊥)”的加速器晶格。做法是：

- 用 axial momentum 作 Hamilton 量，写出束流包络方程；
- 对真实扰动与伴随扰动写出与目标论文式 (3)/(4) 类似的辛面积恒等式（NAPAC 式 (7),(8)）；
- 对周期包络系统，用 4 个独立伴随解叠加，得到任意聚焦磁场剖面扰动下指标的灵敏度；
- 在双四极铁例子中，与直接扰动结果在 0.2% 内一致；并指出可嵌入 WARP/Vorpal 等现有代码。

它把目标论文的“电子枪出射面指标”扩展为“晶格中的包络指标”，说明目标论文的核心不是电子枪专属技巧，而是 Hamiltonian 束流系统的一般互易结构。`[全文]`（JACoW 论文）

**（2）带自场的矩方程与 flat-to-round transformer：Dovlatyan et al. (2022, PRAB)**

该工作把连续矩方程用于带自场的四极铁/螺线管晶格，并用伴随法计算目标函数梯度。与目标论文相比，它不再以单个粒子轨迹为状态，而是以 RMS 矩/包络为状态；仍保留“矩阵/辛结构 + 反向积分”的思想。论文给出无自场、两种带自场情形的结果，用于电子冷却中的 flat-to-round transformer 优化。2026 年 Huebl & Mitchell 将其称为 beam physics 中“envelope models”的伴随代表。`[全文]`（arXiv:2102.07016）

**（3）MICHELLE 中的工程化：Petillo/Chernin/Antonsen 等 2022–2024**

这是目标论文最接近“实际电子枪代码实现”的后续，且与用户关心的“BEM/CSR、发射、静态场”直接相关：

- 2022 ICOPS：用 MICHELLE 计算束流传输对制造/装配参数的敏感度；强调伴随运行在**原几何和原网格**上进行，避免重新网格化造成差分噪声，提升敏感度保真度。
- 2023 ICOPS：从 planar 扩展到 2D 轴对称静场系统，处理 E+B 与制造对准/装配公差。
- 2024 IVEC：报告在 MICHELLE 中实现伴随方法，采用“最少次数的时间反演模拟”，处理电极形状、磁场分布、电极电压、发射性质等变化，用于制造公差、良率与优化；并展示束流在磁场中传输的应用。
- 2024 IVEC 的另一篇 MICHELLE 综述把 “adjoint analysis integration” 列为其高级能力之一。
- 2025 IVEC 主要讲光发射/二次发射模型，属于外围引用。

**证据限制**：以上 MICHELLE 工作本次只拿到 IEEE 摘要/Crossref 元数据，未获得全文；具体实现细节（离散伴随 vs 连续伴随、如何处理发射、网格/自洽迭代的精确耦合）不能从摘要断言。`[摘要]`

**（4）独立推广：Adams, Werner & Cary (2023)**

两篇 2023 年会议论文（ICOPS 与 IVNC）把目标论文推广到“粒子运动由一般 Hamiltonian 描述、外部参数任意、且发射电流依赖场”的情形：

- 他们明确写道，工作提供了“对 Antonsen et al. (2019) 的新视角”，把方法推广到场依赖的粒子发射，并用于 nanoscale vacuum-channel transistor (NVCT) 的几何优化；
- 摘要称只需两次模拟即可得到目标函数值与梯度；
- 其核心仍是“扰动 Hamilton 方程的结构 → 伴随问题的简单配方”。

这与目标论文“固定发射/固定束流权重”的设定形成互补：一旦发射电流随场变化，伴随推导中需要把发射参数/边界条件也作为变量。`[摘要]`

**（5）关于 GPT（General Particle Tracer）的核实**

任务特别关心“是否把它用于 GPT”。这里的 GPT 按束流物理语境指 Pulsar Physics 的 3D 粒子跟踪代码 General Particle Tracer。本次在 Crossref、INSPIRE-HEP 和 web_search 中用 “General Particle Tracer adjoint”、“GPT beam optics adjoint”、“GPT electron gun sensitivity”等查询检索：

- **没有找到**将目标论文的伴随敏感度方法实现到 GPT 中的同行评议论文或会议论文；目标论文的 21 条 citing works 中也没有 GPT 相关论文。
- GPT 的公开文献显示其优化传统是：1997 年论文采用时间域、嵌入式五阶 Runge–Kutta 自适应步长积分（3D 相对论空间电荷），随后 GDFsolve 用多维 Newton–Raphson，其 Jacobian 由**有限差分**估计；2015 年又加入多目标遗传优化。也就是说，在本次检索到的 GPT 文献中，参数优化/求解依靠有限差分 Newton、扫描或遗传算法，而不是伴随梯度。
- 因此，如果 v1 的外部参照是 GPT，那么“GPT 上已有目标方法的实现”这一先例在可检索文献中不成立；需要自行实现切线/伴随梯度链路。反过来，这也说明 v1 的“保辛校验器”并非形式主义：GPT 类代码常用高阶自适应 Runge–Kutta，而 RK 一般**不是辛积分器**；在把 GPT 风格的轨迹用于敏感度/时间反演之前，应先用辛校验与时间反演测试确认误差水平，或改用/补充辛积分器。

`[关键段]`（GPT 1997/2000 论文全文的关键方法段；2015 遗传优化论文为摘要）

### 4.3 同一方法的横向扩展：束-波互作用与 TWT

同一批作者（Vlasov、Antonsen、Chernin、Chernyavskiy；NRL/Leidos/UMD）把伴随方法从“静场束流光学”扩展到“束-波互作用”：

- 2020–2021 年 ICOPS/IVEC 系列：束-波互作用优化与外部电路效应；
- 2022 年 IEEE TPS：给出 governing TWT beam–wave interaction 的伴随方程，用 CHRISTINE 1D 大信号代码计算 TWT 指标（平均增益、增益平坦度、增益带宽积）对束电压/电路几何的导数，**3 次运行即可得到输出功率与相位对任意多参数的偏导**；
- 2022 年 IVEC/ICOPS 会议版本：W 波段折叠波导 TWT 优化示例；
- 2025 PPPS、2026 IVEC：继续用于 helix TWT 设计（2026 IVEC 标题为 *Efficient Design Optimization of a Helix TWT Using Adjoint Equations*）；
- 2026 ICOPS：从 1D 推广到 2.5D，沿用 2.5D TESLA 场表示，仍然是 “3 runs for arbitrary N instead of N+1”；
- 2022 ICOPS 还给出 Antonsen 的 overview talk *Adjoint Methods In Charged Particle Dynamics*。

这条线对本次工程实现的直接价值主要是“成本与接口经验”：目标论文的连续伴随可以与已有的 1D/2.5D 束-波代码耦合，3 次运行即可给出多参数导数；但它处理的是电路/场幅度/相位等变量，和 v1 的“场元件输入函数参数”不是同一类问题。`[摘要]`（2022 TPS 的摘要来自 IEEE 页面/会议摘要；2025–2026 两组未确认是否引用目标论文）

### 4.4 独立实现：离子光学的伴随变量法

**Neustock, Hansen, Russell & Hesselink (2019, Scientific Reports)** 是最值得注意的独立实现：

- 他们把 adjoint variable method 用于 **FEM 静电场求解 + Störmer–Verlet 粒子推进** 的离子光学器件（电子显微镜/质谱仪的静电透镜）。
- 他们做了不同自由形状 N-element Einzel lens 的灵敏度分析，**设计变量超过 13,000 个**；并进一步用梯度法优化束斑尺寸（spot size），同时优化形状、位置和电压。
- 论文明确引用目标论文的 arXiv 版（1807.07898），把目标论文作为“charged particle optics 中的伴随敏感度”先例。
- 与目标论文的区别：他们用 FEM 场求解 + Störmer–Verlet 推进（辛积分器），对象是静电离子光学，不含 PIC 自洽空间电荷；方法更接近离散/半离散 AVM，而不是目标论文的 Hamilton 连续互易公式。

这证明目标论文的核心思想不依赖某个具体电子枪代码；在另一套数值框架（FEM + 辛积分）中也可以实现。但也要注意：**它没有处理自洽发射/空间电荷，也没有处理目标论文式 (6) 所需的电极边界与线圈源项**；这与 v1 不涉及这些效应的边界是接近的。`[关键段]`（已读 Nature 文章正文的摘要、方法/结果关键段与参考文献；未逐字复核全部补充材料）

### 4.5 自动微分与 differentiable simulation（2019–2026）

这一条线在目标论文之后迅速增长，但**大多数工作不引用目标论文**；它们更多来自机器学习/CFD 的 AD 传统。按 “是否与目标论文有引文关系” 可分为两层：

**（A）直接引用目标论文的 AD 工作：Huebl & Mitchell (2026)**

*Scaling Backward-Differentiable Beam Dynamics Simulations with the Adjoint Method: Reversibility Is All You Need*（arXiv:2612.17314，2026-12-10）是本次检索到的最新、最直接相关的工作：

- 它为 ImpactX 引入 **tape-free adjoint**：对可逆映射，反向传播时通过“每个元件反向跟踪”恢复状态，内存不随跟踪步数/晶格长度增长；
- 如果映射同时是 symplectic 的，则正/逆映射 Jacobian 的奇异值相同，反向每步累积的 round-off 误差有界；论文明确说“symplecticity 比 Liouville 的体积保持更强，并保持 Poincaré 积分不变量”；
- 它把目标论文明确列为 beam physics 中“连续方程、时间反演、有限小扰动”的伴随前身，并对比：目标论文从连续方程的辛结构导出伴随，用稳态电子枪代码的时间反演和小的有限扰动评估；Huebl & Mitchell 则对离散映射做自动微分，梯度在 round-off 意义下精确；
- 实验：200 个参数时 forward+backward 总耗时仅为 gradient-free 的 3.6 倍；IOTA 环 39 个四极铁、1000 圈、100 万粒子，每次梯度评估 6.7 秒（4 GPU），而 tape 方案需约 37 TiB 内存；
- 论文将方法扩展到 collective effects，使用 PIC 原始操作。

这是“目标论文 → 现代可微/伴随束流动力学”最清晰的桥梁，也是 v1 设计“保辛/可逆”路线的最强依据。`[关键段]`（已读 arXiv HTML 摘要、§II.3、§III 与参考文献 [45],[46]）

**（B）不引用目标论文、但方法上直接竞争的 AD/differentiable tracking**

- **JuTrack**（Wan et al. 2025, Comput. Phys. Commun. 309, 109497；arXiv:2409.20522）：Julia 编写的嵌套 AD 加速器建模与粒子跟踪；支持空间电荷发射度增长、非线性动力学、EIC 晶格调谐。S2 参考文献列表 46 条，未含目标论文。`[摘要]`
- **Huhn & Velotti (2025, PRAB 28, 114603；arXiv:2507.08476)**：系统分析并基准测试了 AD 与有限差分的差异，包含带空间电荷的 FODO cell 和 CERN 实际束线；把 AD 梯度嵌入梯度优化，与无梯度方法比较。文中的作用是“为 differentiable tracking 提供首个此类分析/基准测试”。本次核对的 arXiv HTML 未出现 “Antonsen”；S2 对该 DOI 返回 404，未取到其参考文献列表，故不做更强的“已核对 S2 列表”表述。`[关键段]`
- **Kaiser et al. (2024, PRAB 27, 054601)**：cheetah，PyTorch 的可微线性束流动力学代码，用于快速数据集生成和梯度优化；S2 文献列表无目标论文。`[摘要]`
- **Qiang et al. (2026, CPC 329, 110367)**：多语言 AD 模块集成到 MPI 并行 PIC 代码；S2 文献列表无目标论文。`[摘要]`
- **Dhamrait et al. (2026, PASC)**：研究 Cheetah 中反模式 AD + 空间电荷的内存标度，发现内存随 macro-particle 数与网格数线性增长；这是 tape-based AD 的“内存墙”证据，与 Huebl & Mitchell 的 tape-free 动机直接对应。`[摘要]`
- **Huebl et al. (2026, NAPAC2025 TUP101)**：BLAST/ImpactX 的 differentiable beam dynamics 路线图；属于同一团队的方向。`[摘要]`
- **Gonzalez-Aguilera et al. (2023, IPAC WEPA065)** 与 **Kuklev (2023, IPAC WEPL004)**：早期用自动微分做端到端可微 particle tracking / 束流光学 matching 的会议报告；证明 AD 梯度在束线匹配中的加速作用。`[摘要]`
- **Antonsen, Paul & Landreman (2019, J. Plasma Phys. 85, 905850207)**：目标论文第一作者在同一时期把伴随形状梯度用于三维磁约束平衡（stellarator）；这说明作者本人在目标论文之后的另一条伴随应用线。它与束流光学无直接关系，但可用于理解“伴随形状梯度”的一般结构。`[摘要]`

**总结**：在可核对的 AD 文献中，目标论文的直接影响主要集中在 Huebl & Mitchell (2026) 以及 Neustock et al. (2019) 这类“charged particle optics + 伴随”的工作；JuTrack、Huhn & Velotti、cheetah、Qiang 等主流 AD 追踪工作在本次核对的版本/文献列表中**未见引用**目标论文，而是从通用 AD/机器学习传统独立发展。这说明目标论文是“束流光学伴随”的早期节点，但不是今天 differentiable tracking 文献的主引用源。

### 4.6 辛性检验与结构保持算法（2019–2026）

- **Planche & Jung (2019, Int. J. Mod. Phys. A 34, 1942027)**：综述/讨论 symplectic and self-consistent algorithms for particle accelerator simulation，强调自洽场与辛结构的兼容性。`[摘要]`
- **Navar Root, Sagan, Signorelli & Hoffstaetter (2026, IPAC'26 THP5358)**：*Symplectic Verification of Tracking Codes using Taylor Series Methods*。其方法直接对应本次实现的“保辛校验器”需求：将初始相空间坐标表示为 TPS 变量，直接穿过多态跟踪代码；**一阶 TPS 系数给出 Jacobian，高阶系数保留非线性映射**；用于那些解析上难以计算辛性的跟踪代码；会议摘要还指出，由于每个 Jacobian 元素本身也是 TPS，辛条件 J^T S J = S 可以逐阶（order-by-order）检查。该文为 2026 年会议报告，本次只核对到会议摘要/页面，未读全文。`[摘要]`
- **Huebl & Mitchell (2026)**：见 4.5；它把 symplectic 作为反向 pass 的 round-off 误差界，而不只是“好看的数值性质”。
- **Titze (2016)**：见 3.5；给出了非辛 PIC → 发射度噪声的数值证据。

这一组工作为第 5 节的“保辛校验器”提供了三方面依据：**理论**（辛形式/Jacobian 判据）、**数值方法**（有限差分 Jacobian 或 TPS）、**工程后果**（非辛导致反向漂移、发射度噪声、长期跟踪失真）。

---

## 5. 对本次实现的直接启示

### 5.1 先区分三种“伴随/微分”

| | 目标论文的连续伴随 | 离散 reverse-mode AD | forward tangent / 前向 AD |
|---|---|---|---|
| 微分对象 | 连续 Hamilton 方程 + 互易恒等式 | 离散跟踪代码的计算图 | 连续线性化方程或每个元件映射 |
| 典型来源 | Green 定理/辛面积；伴随边界条件 | VJP；tape 或可逆重算 | 切线方程；Jacobian 列；DA/TPSA |
| 成本 | 基准 + 少量反向运行，约 O(1) 于参数数 | 一次 forward + 一次 backward；内存随步数增长（可 checkpoint/可逆化） | O(P) 次前向或一次向量化批量；内存小 |
| 精确度 | 依赖有限小扰动 λ 与自洽迭代，属数值近似 | 对离散映射 round-off 精确 | 对所选离散/连续模型精确到积分误差 |
| 工程复杂度 | 需为每个指标推导伴随终值、处理边界/源项、时间反演 | 需可微代码、tape/checkpoint、反传算子 | 最直接；适合先打通 |
| 适合场景 | 边界形状/电势、自洽场、已有代码“不改架构” | 参数很多、需要精确离散梯度、代码可微 | 参数不多、需要显式 Jacobian/验证、场元件输入函数参数 |

目标论文属于第一列；Huebl & Mitchell (2026) 属于第二列；Berz 的 DA/TPSA 与通常的 tangent-linear 方程属于第三列。三者常被笼统称为“adjoint/AD”，但在实现与误差来源上并不相同，报告后续建议按此区分。

### 5.2 v1 的实现选择：连续伴随（reverse），参数数不影响求解次数

用户明确否定了“对每个参数做小扰动、测输出”的有限差分方案：10 个参数需要 21 次仿真，而目标论文的吸引力正在于一次正向 + 一次伴随即可得到全部参数梯度。因此 v1 **没有**用 forward tangent 求参数梯度；它实现了面向标量指标的连续伴随/代价态（costate）反向求解：

1. **一次 forward**：GPT 积分基准粒子，同时积分 6 个初始状态方向的切线变量，用于计算 6D 传输 Jacobian 并做保辛校验。这个 6 方向的开销是常数，与参数个数 P 无关，不是参数 forward tangent。
2. **一次 adjoint**：代价态从终值条件 \(\lambda_i(T)=\partial M/\partial z_i(T)\) 出发反向积分；所有场元件的 ∂F/∂θ 贡献在沿基准轨迹的积分中累加。P 只影响每步的标量累加长度，不增加 GPT 求解次数。
3. **场元件导数由 dual number 提供**：`gpt-ad/src/ad_elements.cpp` 用固定 3 个空间方向 + 最多 4 个局部参数方向的 Jet 计算 ∂E/∂r、∂B/∂r、∂E/∂θ、∂B/∂θ；这些导数既供 forward 的切线方程，也供 adjoint 的代价态/梯度方程。它们不是有限差分。
4. **与论文的关系**：目标论文的式 (6) 用辛互易把敏感度写成电极边界的面积分/线圈电流的体积分；v1 不做边界/形状参数，所以不实现这些边界项。取而代之的是对“场元件输入函数参数”的连续伴随；它与论文共享“forward + 一次反向/伴随”的成本结构和“用 Hamilton 辛结构做校验”的思想，但不把小 λ 数值微分的近似误差带进来。
5. **实现边界**：不做 BEM/CSR、场地图、RF 腔、空间电荷、发射电流、粒子损失/散射；这些都会被 deck 转换器拒绝，而不是静默给出错误梯度。

**实际实现的顺序**（与最初设想的“先 forward tangent 再 reverse”不同）：

- 第一步：为支持的场元件写出 dual-number 场模型，提供 ∂F/∂z 与 ∂F/∂θ；
- 第二步：在 forward 中积分 6 个状态切线方向，得到 canonical transport Jacobian；用中心差分**仅作验证**；
- 第三步：实现 canonical 化（GPT 的 GB 是 mechanical momentum，需要 \(P=GB+(q/mc)A\)）和保辛门；
- 第四步：实现代价态反向积分 + 梯度累加，一次 adjoint 得到全部选中参数的梯度；
- 第五步：用中心差分和 GPT 自身基准解逐项验证（只用于测试，不在生产路径）；
- 第六步（未做）：若将来要支持电极形状/电势边界、BEM/CSR、自洽场，再引入论文式 (6) 的边界/体积敏感度函数。

### 5.3 为什么 v1 仍然必须做“保辛校验”

即使 v1 的 forward 只用于状态切线（保辛检查）而不做参数 forward tangent，保辛校验仍然应该是**一级验收项**，原因有三：

1. **目标论文的推导依赖辛面积恒等式**。其式 (4) 左边就是两条扰动轨道的辛面积；式 (6) 的成立以 Hamilton 结构和无耗散/无外源为条件。如果跟踪映射在数值上不保辛，那么这个恒等式在离散层面不成立；将来一旦把连续伴随/互易用于边界敏感度，误差会直接进入梯度。
2. **时间反演/反向 pass 需要稳定性**。目标论文的伴随粒子从出射面反向积分；Huebl & Mitchell (2026) 进一步说明：可逆性足以恢复状态，但**辛性给出反向步 round-off 误差的界**（辛映射与其逆的 Jacobian 奇异值相同）。v1 已经从状态切线扩展到 reverse/adjoint；辛性仍是“反向 pass 不发散/不漂移”的结构保障。
3. **非辛误差会被误读为物理效应**。Titze (2016) 中非辛 PIC 会产生发射度噪声/增长；Qiang (2018) 中非辛 PIC 与辛 PIC 的长期发射度结果不同；Qin et al. (2013) 说明 Boris 虽然保体积但不是辛，仍可能长期误差有界但结构不同。对工程实现来说，若把非辛误差混入敏感度，就可能把数值误差当成物理敏感度，或反过来把物理效应吃掉。

**“保辛校验器”具体测什么**：

- 对一段跟踪映射 \( \Phi \)，用数值 Jacobian \(J\)（有限差分或 TPS）检查  
  \[
  J^\top \Omega J \approx \Omega,\qquad \det J\approx 1,
  \]
  其中 \(\Omega\) 是正确排序和符号的辛形式矩阵。**det=1 只是体积保持的必要条件，不是辛的充分条件**；Boris 是反例（Qin et al. 2013）。校验必须做 \(J^\top\Omega J-\Omega\) 的完整残差，而不能只看行列式。
- 检查对象应覆盖：每个元件映射、若干组合/整环、多个相空间点（不同振幅/动量）、不同参考轨道（若适用）、至少若干对共轭变量（x–px、y–py、z–pz 或所用 canonical 变量）。
- 如果代码支持 TPS，优先用 TPS 计算精确 Jacobian（Navar Root et al. 2026 的做法：初始化坐标作为 TPS 变量穿过跟踪，一阶系数给 Jacobian，高阶项还能检查非线性）；否则用中心差分，但要意识到步长误差（有限差分本身的误差会污染残差）。
- 附加**时间反演测试**：检查 \(\Phi^{-1}(\Phi(x))\approx x\) 随步数/迭代数的漂移；这与 Huebl & Mitchell 的 “reversibility” 以及目标论文的时间反演一致。注意：反演测试通过不代表辛；两者应同时检查。
- 附加**伴随一致性测试**：对任意两向量 \(v,w\)，比较 \(\langle A v,w\rangle\) 与 \(\langle v,A^\top w\rangle\)（或 forward 与 reverse 的 dot-product test）。这能捕捉 Jacobian 转置/符号/变量排序错误。
- 记录**最大残差、范数、测试点数量、变量排序、积分器类型**，而不是只输出 pass/fail；在 CI 中设阈值并在每次修改积分器/场插值后回归。

**积分器选择**：若要求严格保辛，应采用可分拆辛积分（drift-kick / Forest–Ruth / Yoshida / 精确元件映射）。Boris、Higuera–Cary 和常见 RK 方法只保证 volume preservation 或高阶精度，不保证辛；如果 v1 使用它们，校验器应如实报告辛残差，不能把“volume-preserving”当作“symplectic”。v1 若暂时用非辛积分器，应在文档中明确“当前只保证体积/精度，不保证辛；梯度/伴随结论仅在测试范围内有效”，并把升级到辛积分器列入后续计划。

### 5.4 v1 边界：只做场元件输入函数参数微分，不做 BEM/CSR

**为什么这个边界在方法上是自洽的**：

- 目标论文的敏感度函数出现在**电极边界表面**（\(n\cdot\nabla\delta\phi\)）和**线圈电流体积**（\(\delta j_m\)）。这需要求解场对边界形状/电势/电流的响应，并与自洽场迭代耦合；如果 v1 不做 BEM/CSR，就不应声称实现了目标论文式 (6) 的完整边界敏感度。
- 如果 v1 只微分**场元件的输入函数参数**，参数依赖是显式的：场 \(F(x;\theta)\) 或元件映射 \( \Phi_i(\theta) \) 直接依赖 θ。其导数可以完全在跟踪/插值层面得到，不需要 Green 定理/边界积分；因此 v1 不需要 BEM/CSR，也不需要为电极形状重新网格化。
- 这样做还能自然满足“固定离散/固定网格”的要求：MICHELLE 2022 摘要强调伴随运行在原始几何/网格上，避免网格改变带来的差分噪声；v1 的输入函数参数化避免了网格变形问题，是更干净的起点。
- 需要注意：**“场元件输入函数参数”仍要包含场插值/场求解链路的参数依赖**。如果场是外部预计算表或解析输入函数，参数导数必须传入跟踪器；如果参数改变会导致场重算，需明确是“固定网格上的场重算”还是“场表达式直接求导”。v1 应把这条链路写清楚，否则 tangent 可能漏项。

**建议明确写入设计文档的“不做”清单**：

- 不实现电极形状/电势边界敏感度的 Green 定理面积分（目标论文式 (6) 的边界项）；如将来需要，先扩展场求解/边界表示，再实现连续伴随；
- 不把 BEM/CSR（按任务书原词）纳入 v1；不实现自洽发射电流、空间电荷、介质/导体边界的变化；
- 不试图用有限差分替代微分链路；有限差分只用于验证；
- v1 确实采用一次 forward + 一次 adjoint 的成本结构；若同时要 K 个不同标量指标，通常需要 K 次 adjoint（每次仍与参数个数无关）。forward 中为保辛门额外积分 6 个状态方向，是常数开销。

### 5.5 验收与验证清单（可直接落地）

1. **单元级**：对每个场元件，比较 dual-number 导数/状态切线与中心差分；记录相对误差随步长（以及 GPT accuracy/dtmax）的变化。
2. **链式级**：组合多个合法、**不重叠**的元件（全局元件或按 GPT 规则分开的局部元件）验证链式法则，并与整体有限差分对比。GPT 的局部元件范围不得越过相邻局部元件中心；本实现的总线/转换器不会替用户改布局，发现重叠时应先修 deck（或按 GPT 规则用 ECS 强制 global），不要调松辛性阈值。
3. **伴随/转置级（已实现 reverse）**：用中心差分对比参数梯度（uniform E、fringe quadrupole、solenoid、20 粒子 emittance）；检查变量排序、单位、符号；forward 状态切线也已与 base map 的中心差分 Jacobian 对比。尚未单独做严格的离散 dot-product test；这可以作为后续 CI 项，但当前正向/反向一致性已由数值对照覆盖。
4. **辛性级**：元件/组合的 \(J^\top\Omega J-\Omega\) 残差；det J；时间反演漂移；使用多组测试点。
5. **物理基准级**：复现目标论文的“阳极电压改变 → RMS 宽度变化”类型的小规模基准（如果 v1 有对应几何）；目标论文报告 λ>0.001 时约 1% 一致，λ 过小会失效；这是一个判断“数值微分是否落入噪声”的现实参考。
6. **成本与内存**：记录一次 forward + 一次 adjoint 的总成本，以及梯度累加随参数数 P 的开销；当前实现不建立离散 tape，代价态/梯度变量由 GPT 的 ODE 求解器积分，内存随粒子数 × (状态切线 36 + 代价态 6) 增长，不随 P 线性增长。
7. **回归**：任何积分器/场插值/变量变换的变更都必须重跑辛性与梯度测试；把残差阈值写入 CI。

---

## 6. 参考文献

> 证据标记沿用报告开头。未核实全文的条目已逐条标明。所有 DOI/URL 均为 2026-12-18 检索时核对到的标识符或页面。  
> 引用图中的 21 项工作列在 6.2；6.3 为作者检索补入但未确认引用关系的近期同组工作；6.4 为目标之前的方法/背景；6.5 为后续但未直接引用目标的邻近工作；6.6 为 GPT（General Particle Tracer）相关核实。重复出现的同一工作只在首次条目中给全信息，后文用 “见 [编号]”。

### 6.1 目标论文

**[1]** Antonsen, T. M., Jr., Chernin, D., & Petillo, J. J. (2019). Adjoint approach to beam optics sensitivity based on Hamiltonian particle dynamics. *Physics of Plasmas*, 26(1), 013109. DOI: 10.1063/1.5079629. arXiv:1807.07898 (2018-07-20). <https://doi.org/10.1063/1.5079629>；<https://arxiv.org/abs/1807.07898> `[全文]`（本报告依据工作区 `paper.fulltext.txt`，并核对 AIP/arXiv 书目信息）

### 6.2 直接引用目标论文的 21 项工作

**[2]** Lehe, R., & An, W. (2018). Summary of Working Group 2: Computations for Accelerator Physics. *2018 IEEE Advanced Accelerator Concepts Workshop (AAC)*. DOI: 10.1109/AAC.2018.8659432. `[摘要]`（外围引用，仅用于引用图覆盖）

**[3]** Antonsen, T. M., Beaudoin, B. L., Dovlatyan, L., & Haber, I. (2019). Adjoint Approach to Accelerator Lattice Design. *Proc. NAPAC'19*, TUPLM03, 376–378. DOI: 10.18429/JACoW-NAPAC2019-TUPLM03. <https://doi.org/10.18429/JACoW-NAPAC2019-TUPLM03> `[全文]`

**[4]** Levush, B. (2019). The Design and Manufacture of Vacuum Electronic Amplifiers: Progress and Challenges. *2019 International Vacuum Electronics Conference (IVEC)*. DOI: 10.1109/IVEC.2019.8745196. `[摘要]`（外围引用）

**[5]** Neustock, L. T., Hansen, P. C., Russell, Z. E., & Hesselink, L. (2019). Inverse Design Tool for Ion Optical Devices using the Adjoint Variable Method. *Scientific Reports*, 9, 11031. DOI: 10.1038/s41598-019-47408-w. <https://doi.org/10.1038/s41598-019-47408-w> `[关键段]`

**[6]** Vlasov, A. N., Chernyavskiy, I. A., Antonsen, T. M., & Chernin, D. P. (2020). Adjoint Approach to Optimization of Beam Wave Interaction. *2020 IEEE International Conference on Plasma Science (ICOPS)*. DOI: 10.1109/ICOPS37625.2020.9717423. `[摘要]`

**[7]** Vlasov, A. N., Antonsen, T. M., Chernin, D. P., & Chernyavskiy, I. A. (2020). Adjoint Approach to Optimization and Sensitivity Analysis of Beam Wave Interaction in Vacuum Electronic Devices. *2020 IEEE 21st International Conference on Vacuum Electronics (IVEC)*. DOI: 10.1109/IVEC45766.2020.9520442. `[摘要]`

**[8]** Vlasov, A. N., Chernyavskiy, I. A., Antonsen, T. M., & Chernin, D. P. (2021). Adjoint Approach to Analysis of External Circuit Effects in Vacuum Electronic Devices. *2021 IEEE International Conference on Plasma Science (ICOPS)*. DOI: 10.1109/ICOPS36761.2021.9588509. `[摘要]`

**[9]** Vlasov, A. N., Antonsen, T. M., Chernin, D. P., & Chernyavskiy, I. A. (2021). Adjoint Approach to Optimization and Sensitivity Analysis of External Circuit Effects in Vacuum Electronic Devices. *2021 22nd International Vacuum Electronics Conference (IVEC)*. DOI: 10.1109/IVEC51707.2021.9722556. `[摘要]`

**[10]** Dovlatyan, L., Beaudoin, B. L., Bernal, S., Haber, I., Sutter, D., & Antonsen, T. M., Jr. (2022). Optimization of flat to round transformers with self-fields using adjoint techniques. *Physical Review Accelerators and Beams*, 25, 044002. DOI: 10.1103/PhysRevAccelBeams.25.044002. arXiv:2102.07016. `[全文]`

**[11]** Vlasov, A. N., Antonsen, T. M., Chernin, D. P., & Chernyavskiy, I. A. (2022). Adjoint Equations for Beam-Wave Interaction and Optimization of TWT Design. *IEEE Transactions on Plasma Science*, 50, 2568–2577. DOI: 10.1109/TPS.2022.3158277. `[摘要]`

**[12]** Vlasov, A. N., Antonsen, T. M., Chernin, D. P., & Chernyavskiy, I. A. (2022). Optimization of TWT Design by Using Adjoint Approach. *2022 IEEE International Conference on Plasma Science (ICOPS)*. DOI: 10.1109/ICOPS45751.2022.9813301. `[摘要]`

**[13]** Vlasov, A. N., Antonsen, T. M., Chernin, D. P., & Chernyavskiy, I. A. (2022). Adjoint Approach to Optimization of TWT Design. *2022 23rd International Vacuum Electronics Conference (IVEC)*. DOI: 10.1109/IVEC53421.2022.10292330. `[摘要]`

**[14]** Petillo, J., Ovtchinnikov, S., Jensen, A., Kuhn, K. F., Beaudoin, B., Antonsen, T. M., & Borchard, P. (2022). The Determination of Beam Transport Manufacturing Parameter Sensitivities Using Adjoint Methods in the Presence of Static Fields With Michelle. *2022 IEEE International Conference on Plasma Science (ICOPS)*. DOI: 10.1109/ICOPS45751.2022.9813350. `[摘要]`

**[15]** Petillo, J., Ovtchinnikov, S., Jensen, A., Shannon, H., Beaudoin, B., Antonsen, T., & Borchard, P. (2023). Beam Transport Parameter Sensitivities Using Adjoint Methods for 2D Axisymmetric Systems in Static Fields with MICHELLE. *2023 IEEE International Conference on Plasma Science (ICOPS)*. DOI: 10.1109/ICOPS45740.2023.10481096. `[摘要]`

**[16]** Adams, L. C., Werner, G. R., & Cary, J. R. (2023). Adjoint Optimization of Self-Consistent Particle Trajectories Due to External Fields. *2023 IEEE International Conference on Plasma Science (ICOPS)*. DOI: 10.1109/ICOPS45740.2023.10481299. `[摘要]`

**[17]** Adams, L. C., Werner, G. R., & Cary, J. R. (2023). Adjoint Optimization of Nanoscale Vacuum-Channel Transistor (NVCT) Geometry. *2023 IEEE 36th International Vacuum Nanoelectronics Conference (IVNC)*. DOI: 10.1109/IVNC57695.2023.10188877. `[摘要]`

**[18]** Antonsen, T., Shannon, H., Boboc, A., Beaudoin, B., Borchard, P., Petillo, J., Ovtchinnikov, S., & Jensen, A. (2024). Development and Application of Adjoint Methods in the MICHELLE Beam Optics Code. *2024 Joint International Vacuum Electronics Conference and International Vacuum Electron Sources Conference (IVEC + IVESC)*. DOI: 10.1109/IVECIVESC60838.2024.10694846. `[摘要]`

**[19]** Petillo, J., Ovtchinnikov, S., Jensen, A., Chernin, D., Nelson, E., Jensen, K., Antonsen, T., Cooke, S., & Vlasov, A. (2024). A Survey of Advanced Features of the MICHELLE Beam Optics Simulation Code. *2024 Joint International Vacuum Electronics Conference and International Vacuum Electron Sources Conference (IVEC + IVESC)*. DOI: 10.1109/IVECIVESC60838.2024.10694906. `[摘要]`

**[20]** Petillo, J., Ovtchinnikov, S., Jensen, K., Jensen, A., Nelson, E., Cooke, S., & Vlasov, A. (2025). Advances in Photoemission and Secondary Emission Models in the MICHELLE Beam Optics Simulation Code. *2025 26th International Vacuum Electronics Conference (IVEC)*. DOI: 10.1109/IVEC63678.2025.11115755. `[摘要]`（外围引用）

**[21]** Vlasov, A., Antonsen, T., Chernin, D., & Chernyavskiy, I. (2026). Adjoint Equations for Beam-Wave Interaction in 2.5D Approximation. *2026 IEEE International Conference on Plasma Science (ICOPS)*. DOI: 10.1109/ICOPS53334.2026.11660118. `[摘要]`

**[22]** Huebl, A., & Mitchell, C. E. (2026). Scaling Backward-Differentiable Beam Dynamics Simulations with the Adjoint Method: Reversibility Is All You Need. arXiv:2612.17314 [physics.acc-ph], submitted 2026-12-10. <https://arxiv.org/abs/2612.17314> `[关键段]`（已读 arXiv HTML 摘要、§II.3、§III、参考文献 [45]/[46]；未核对其代码仓库）

### 6.3 作者检索补入、尚未确认引用目标的 2025–2026 同组工作

**[23]** Vlasov, A. N., Chernin, D., Antonsen, T., & Chernyavskiy, I. (2025). Adjoint Approach to Optimization of Traveling Wave Tube Amplifier Design. *2025 IEEE Pulsed Power & Plasma Science (PPPS)*, 1–1. DOI: 10.1109/PPPS56198.2025.11248783. `[元数据]`

**[24]** Vlasov, A. N., Chernin, D. P., Antonsen, T. M., & Chernyavskiy, I. A. (2026). Efficient Design Optimization of a Helix TWT Using Adjoint Equations. *2026 IEEE International Vacuum Electronics Conference (IVEC)*, 52–53. DOI: 10.1109/IVEC65405.2026.11555821. `[元数据]`

### 6.4 目标论文之前的方法与领域背景

**[25]** Lions, J. L. (1971). *Optimal Control of Systems Governed by Partial Differential Equations*. Springer, New York. DOI: 10.1007/978-3-642-65024-6. `[元数据]`

**[26]** Director, S. W., & Rohrer, R. A. (1969). The Generalized Adjoint Network and Network Sensitivities. *IEEE Transactions on Circuit Theory*, 16(3), 318–323. DOI: 10.1109/TCT.1969.1082965. `[元数据]`

**[27]** Nikolova, N. K., Bandler, J. W., & Bakr, M. H. (2004). Adjoint Techniques for Sensitivity Analysis in High-Frequency Structure CAD. *IEEE Transactions on Microwave Theory and Techniques*, 52(1), 403–419. DOI: 10.1109/TMTT.2003.820905. `[元数据]`

**[28]** Jameson, A. (1988). Aerodynamic design via control theory. *Journal of Scientific Computing*, 3, 233–260. DOI: 10.1007/BF01061285. `[元数据]`（目标论文引用的是 Jameson 在 *Computational Fluid Dynamics Review* (1995) 中的版本）

**[29]** Giles, M. B., & Pierce, N. A. (2000). An Introduction to the Adjoint Approach to Design. *Flow, Turbulence and Combustion*, 65, 393–415. DOI: 10.1023/A:1011430410075. `[元数据]`

**[30]** Plessix, R.-E. (2006). A review of the adjoint-state method for computing the gradient of a functional with geophysical applications. *Geophysical Journal International*, 167(2), 495–503. DOI: 10.1111/j.1365-246X.2006.02978.x. `[元数据]`

**[31]** Antonsen, T. M., Jr., & Chu, K. R. (1982). Radio frequency current generation by waves in toroidal geometry. *The Physics of Fluids*, 25, 1295–1296. DOI: 10.1063/1.863906. `[摘要]`

**[32]** Antonsen, T. M., Jr., Fliflet, A., Calame, J. P., & Levush, B. (2001). Collective theory of shot noise in gyroklystrons. *Physics of Plasmas*, 8, 4592–4607. DOI: 10.1063/1.1401806. `[摘要]`（作者 2022 年综述幻灯片把它列入“粒子动力学伴随方法”谱系；本次仅核对摘要，未核实其伴随推导）

**[33]** Herrmannsfeldt, W. B. (1988). EGUN: An electron optics and gun design program. SLAC-331. DOI: 10.2172/1454040. `[元数据]`

**[34]** Petillo, J., Nelson, E. M., DeFord, J. F., Dionne, N. J., & Levush, B. (2005). Recent Developments to the MICHELLE 2-D/3-D Electron Gun and Collector Modeling Code. *IEEE Transactions on Electron Devices*, 52(5), 742–748. DOI: 10.1109/TED.2005.845800. `[元数据]`

**[35]** Jordan, T. M. (1976). An Adjoint Charged Particle Transport Method. *IEEE Transactions on Nuclear Science*, 23(6), 1857–1861. DOI: 10.1109/TNS.1976.4328590. `[元数据]`（未获全文；无法判断其是否涉及束流光学的参数敏感度，故不作为核心前身）

**[36]** Berz, M. (1990). Arbitrary order description of arbitrary particle optical systems. *Nuclear Instruments and Methods in Physics Research A*, 298, 426–440. DOI: 10.1016/0168-9002(90)90646-N. `[元数据]`

**[37]** Berz, M. (1995). Modern map methods for charged particle optics. *Nuclear Instruments and Methods in Physics Research A*, 363, 100–104. DOI: 10.1016/0168-9002(95)00361-4. `[元数据]`

**[38]** Ostiguy, J.-F., Michelotti, L. P., & Holt, J. A. (1997). Automatic differentiation and lattice function matching. *AIP Conference Proceedings*, 391, 270–275. DOI: 10.1063/1.52380. `[摘要]`

**[39]** Reusch, M. F., & Bruhwiler, D. L. (1997). High-order space charge effects using automatic differentiation. *AIP Conference Proceedings*, 391, 179–184. DOI: 10.1063/1.52340. `[摘要]`

**[40]** Griewank, A., & Walther, A. (2008). *Evaluating Derivatives: Principles and Techniques of Algorithmic Differentiation* (2nd ed.). SIAM. DOI: 10.1137/1.9780898717761. `[元数据]`

**[41]** Morrison, P. J. (2017). Structure and structure-preserving algorithms for plasma physics. *Physics of Plasmas*, 24, 055502. DOI: 10.1063/1.4982054. `[摘要]`

**[42]** Ruth, R. D. (1983). A canonical integration technique. *IEEE Transactions on Nuclear Science*, 30(4), 2669–2671. DOI: 10.1109/TNS.1983.4332919. `[元数据]`

**[43]** Forest, E., & Ruth, R. D. (1990). Fourth-order symplectic integration. *Physica D: Nonlinear Phenomena*, 43(1), 105–117. DOI: 10.1016/0167-2789(90)90019-L. `[元数据]`

**[44]** Yoshida, H. (1990). Construction of higher order symplectic integrators. *Physics Letters A*, 150(5–7), 262–268. DOI: 10.1016/0375-9601(90)90092-3. `[元数据]`

**[45]** Hairer, E., Lubich, C., & Wanner, G. (2006). *Geometric Numerical Integration: Structure-Preserving Algorithms for Ordinary Differential Equations* (2nd ed.). Springer Series in Computational Mathematics, 31. DOI: 10.1007/3-540-30666-8. `[元数据]`

**[46]** Qin, H., Zhang, S., Xiao, J., Liu, J., Sun, Y., & Tang, W. M. (2013). Why is Boris algorithm so good? *Physics of Plasmas*, 20, 084503. DOI: 10.1063/1.4818428. `[摘要]`

**[47]** Qin, H., Liu, J., Xiao, J., Zhang, R., He, Y., Wang, Y., Sun, Y., Burby, J. W., Ellison, L., & Zhou, Y. (2016). Canonical symplectic particle-in-cell method for long-term large-scale simulations of the Vlasov–Maxwell equations. *Nuclear Fusion*, 56, 014001. DOI: 10.1088/0029-5515/56/1/014001. `[摘要]`

**[48]** He, Y., Sun, Y., Liu, J., & Qin, H. (2016). Higher order volume-preserving schemes for charged particle dynamics. *Journal of Computational Physics*, 305, 172–184. DOI: 10.1016/j.jcp.2015.10.032. `[元数据]`

**[49]** Higuera, A. V., & Cary, J. R. (2017). Structure-preserving second-order integration of relativistic charged particle trajectories in electromagnetic fields. *Physics of Plasmas*, 24, 052104. DOI: 10.1063/1.4979989. `[摘要]`

**[50]** Qiang, J. (2018). Symplectic particle-in-cell model for space-charge beam dynamics simulation. *Physical Review Accelerators and Beams*, 21, 054201. DOI: 10.1103/PhysRevAccelBeams.21.054201. `[摘要]`

**[51]** Wolski, A., & Herrod, A. T. (2018). Explicit symplectic integrator for particle tracking in s-dependent static electric and magnetic fields with curved reference trajectory. *Physical Review Accelerators and Beams*, 21, 084001. DOI: 10.1103/PhysRevAccelBeams.21.084001. `[元数据]`

**[52]** Titze, M. (2016). On the Impact of Non-Symplecticity of Space Charge Solvers. *Proc. HB2016*, MOPR029. DOI: 10.18429/JACoW-HB2016-MOPR029. `[全文]`

### 6.5 后续但未直接引用目标的邻近工作

**[53]** Antonsen, T. M., Jr. (2022). Adjoint Methods In Charged Particle Dynamics. *2022 IEEE International Conference on Plasma Science (ICOPS)*. DOI: 10.1109/ICOPS45751.2022.9813217. 同题目报告幻灯片：<https://terpconnect.umd.edu/~antonsen/Data/Adjoint_ICOPS.pdf> `[关键段]`（已读幻灯片正文；用于作者谱系，非同行评议论文）

**[54]** Antonsen, T. M., Jr., Paul, E. J., & Landreman, M. (2019). Adjoint approach to calculating shape gradients for three-dimensional magnetic confinement equilibria. *Journal of Plasma Physics*, 85, 905850207. DOI: 10.1017/S0022377819000254. `[摘要]`

**[55]** Planche, T., & Jung, P. M. (2019). Symplectic and self-consistent algorithms for particle accelerator simulation. *International Journal of Modern Physics A*, 34, 1942027. DOI: 10.1142/S0217751X19420272. `[摘要]`

**[56]** Gonzalez-Aguilera, J. P., Kim, Y.-K., Roussel, R., Edelen, A., & Mayes, C. (2023). Towards fully differentiable accelerator modeling. *Proc. IPAC'23*, WEPA065. DOI: 10.18429/JACoW-IPAC2023-WEPA065. `[摘要]`

**[57]** Kuklev, N. (2023). Differentiable beam optics optimization and measurement. *Proc. IPAC'23*, WEPL004. DOI: 10.18429/JACoW-IPAC2023-WEPL004. `[摘要]`

**[58]** Wan, J., Alamprese, H., Ratcliff, C., Qiang, J., & Hao, Y. (2025). JuTrack: A Julia package for auto-differentiable accelerator modeling and particle tracking. *Computer Physics Communications*, 309, 109497. DOI: 10.1016/j.cpc.2024.109497. arXiv:2409.20522. `[摘要]`

**[59]** Kaiser, J., Xu, C., Eichler, A., & Santamaria Garcia, A. (2024). Bridging the gap between machine learning and particle accelerator physics with high-speed, differentiable simulations. *Physical Review Accelerators and Beams*, 27, 054601. DOI: 10.1103/PhysRevAccelBeams.27.054601. `[摘要]`

**[60]** Huhn, F., & Velotti, F. M. (2025). Differentiable simulations for particle tracking in accelerators: Analysis, benchmarking, and optimization. *Physical Review Accelerators and Beams*, 28, 114603. DOI: 10.1103/cbds-lst1. arXiv:2507.08476. `[关键段]`

**[61]** Huebl, A., Mitchell, C., Lehe, R., Charleux, G., Myers, A., Zhang, W., Qiang, J., & Vay, J.-L. (2026). Towards differentiable beam dynamics modeling in BLAST/ImpactX. *Proc. NAPAC2025*, TUP101. DOI: 10.18429/JACoW-NAPAC2025-TUP101. `[摘要]`

**[62]** Qiang, J., Hao, Y., Qiang, A., & Wan, J. (2026). A multi-language auto-differentiation module and its application to a parallel particle-in-cell code on distributed computers. *Computer Physics Communications*, 329, 110367. DOI: 10.1016/j.cpc.2026.110367. arXiv:2511.21839. `[摘要]`

**[63]** Dhamrait, A., Zoni, E., Huebl, A., Qiang, J., Mitchell, C. E., & Roussel, R. (2026). The Memory Scaling of Reverse-Mode Differentiation in Particle Accelerator Simulations with Space Charge. *Proc. PASC 2026*, 1–11. DOI: 10.1145/3815572.3815749. arXiv:2605.27282. `[摘要]`

**[64]** Navar Root, E. T., Sagan, D., Signorelli, M., & Hoffstaetter, G. (2026). Symplectic Verification of Tracking Codes using Taylor Series Methods. *Proc. IPAC'26*, THP5358. DOI: 10.18429/JACoW-IPAC2026-THP5358. 会议页面：<https://www.ipac26.org/prepress/reference/thp5358-bibtex/index.html>（另见 <https://indico.jacow.org/event/95/contributions/13053/>）。`[摘要]`

### 6.6 GPT（General Particle Tracer）相关核实

**[65]** van der Geer, S. B., & de Loos, M. J. (1997). Applications of the General Particle Tracer code. *Proc. 1997 Particle Accelerator Conference (PAC'97)*. DOI: 10.1109/PAC.1997.751279. PDF: <http://accelconf.web.cern.ch/pac97/papers/pdf/8P090.PDF> `[关键段]`

**[66]** van der Geer, S. B., & de Loos, M. J. (2000). A solver for the General Particle Tracer package. *Proc. EPAC 2000*, TUP7A10. PDF: <http://accelconf.web.cern.ch/e00/PAPERS/TUP7A10.pdf> `[关键段]`（无 DOI）

**[67]** van der Geer, B., & de Loos, M. (2015). Multi-objective Genetic Optimization with the General Particle Tracer (GPT) Code. *Proc. IPAC'15*, MOPJE076. DOI: 10.18429/JACoW-IPAC2015-MOPJE076. `[摘要]`

---

## 7. 检索与覆盖局限

**使用的库/接口**

- **Crossref REST API**：目标论文书目、DOI 元数据、引用计数（`is-referenced-by-count`=18）、参考文献条目核对；用于检索前序/后续论文的 `query.bibliographic`、`query.title`、`query.author`。
- **OpenAlex API**：目标论文记录与 citing works（21 条）；一次成功读取后，后续搜索请求被限流（HTTP 429，`Retry-After` 很大），因此未继续用 OpenAlex 做主题检索。引用图以这次 21 条为骨架。
- **Semantic Scholar Graph API**：目标论文 metadata、17 条 references、17 条 citations；引用文献摘要批量获取；对 JuTrack、cheetah、Qiang 2026、Dhamrait 2026 的参考文献列表核对是否含目标论文。其 `/paper/search` 端点多次返回 429，故主题检索有限。
- **OpenCitations**：按 DOI 取 citing works（17 条），与 Semantic Scholar 交叉核对。
- **INSPIRE-HEP API**：加速器/等离子体物理的题名检索、早期 AD/DA、symplectic 积分与 2019–2026 进展；对 Jean-Luc/ accelerator 文献覆盖较好。
- **arXiv**：目标论文 v1、Huebl & Mitchell 2026、Huhn & Velotti 2025 的摘要/HTML 全文；Dovlatyan 2022 arXiv 全文；检查部分论文是否在 arXiv 有版本。
- **出版社/会议页面**：AIP（目标论文）、Nature/Scientific Reports（Neustock）、JACoW（NAPAC'19、HB2016、IPAC'23、NAPAC'25）、IEEE 页面（部分摘要）。
- **web_search**：用于补足 Google Scholar/出版社页面的线索、确认 JACoW 页面与报告引用；**未把 Google Scholar 作为主索引**（未稳定抓取其 “cited by” 页面），因此可能漏掉未被上述 API 收录的引用。
- **工具限制**：本环境未安装 `pdftotext`；PDF 全文用 `uv run --with pypdf` 在 workspace 缓存中提取。IPAC'26 官方页面在本网络下出现 SSL EOF，因此 Navar Root et al. (2026) 只能依据会议检索结果/JACoW 页面摘要；未获取其 PDF。

**检索查询（代表性）**

- Crossref：`query.bibliographic = "Adjoint Approach to Beam Optics Sensitivity Based on Hamiltonian Particle Dynamics"`；`adjoint electron optics`、`adjoint beam optics`、`adjoint electron gun`、`adjoint particle-in-cell`、`adjoint charged particle optics`、`automatic differentiation accelerator beam dynamics`、`adjoint optimization beamline accelerator`、`symplectic verification tracking codes Taylor series`、`differentiable particle tracking accelerator`、`shot noise gyrotron beams Antonsen` 等。
- INSPIRE：`t adjoint and t beam`、`t adjoint and t particle`、`t sensitivity and t beam optics`、`t automatic differentiation and t tracking`、`t symplectic and t particle and t integrator`、`t symplectic and t accelerator`、`t differential algebra and t accelerator`、`a Antonsen and t shot`、`t "symplectic" and t "sensitivity"` 等。
- Semantic Scholar：目标 DOI/CorpusId 的 `/references`、`/citations`、`/paper/search`；对 AD 论文的 `/references` 检查目标论文是否出现。
- OpenAlex：`search=...`、目标 DOI 的 `filter=cites:W2913433472`；限流后改用 S2/OpenCitations。
- web_search：目标论文标题 + “cited by/2024/2025”、NAPAC2019 题名、JACoW 页面、Antonsen 报告、MICHELLE 摘要等。

**没有拿到全文的条目（按类型）**

- **IEEE 会议/期刊摘要**：MICHELLE 2022/2023/2024/2025、Adams 2023（两篇）、TWT 2022 TPS 及 2020–2026 会议系列、Vlasov 2025/2026、2018 AAC 总结、Levush 2019、JuTrack 内容等。IEEE Xplore 在本环境未提供可下载全文；本报告对这些只使用摘要/元数据。
- **2026 IPAC'26 辛验证论文**：只有会议摘要/页面，未获 PDF（网络 SSL）；不可据此断言其算法细节或结果数值。
- **经典书籍/早期论文**：Lions 1971、Griewank & Walther 2008、Hairer et al. 2006、Berz 1990/1995、Director & Rohrer 1969 等只核对书目/摘要，未读全文；本报告对它们的描述限于公认的方法背景，不引用其具体数值结果。
- **Jordan 1976**：仅有元数据；已明确标注内容无法核实，未纳入核心论证。
- **Hinton & Hazeltine 1976、Hirshman 1980、Antonsen & Yoshioka 1986**：仅在 Antonsen 2022 综述幻灯片中出现；本次未获取并核对原文，因此报告正文只用它们说明作者谱系，不作为独立证据。为控制参考文献质量，未把这三条单列进参考文献表。
- **目标论文的已发表版本 vs arXiv v1**：本报告以工作区全文抽取件（内容对应 arXiv v1，9 页）为主，并用 Crossref/AIP 核对正式题名、卷期、日期。正式发表版与 arXiv 版在文字/编号上可能有细微差异；本报告的核心公式与结论在两者摘要一致。未能逐字比对正式排版版。

**覆盖局限与解释声明**

- 这不是 PRISMA 系统综述：没有预设检索式、没有双人筛选、没有纳入/排除的定量流程，也没有做完整的参考文献滚雪球（仅做了目标论文的 references/citations 与关键后续的 references 抽查）。因此不能宣称“覆盖了全部相关文献”。
- 引用计数和 citing works 会随时间变化；OpenAlex/S2/OpenCitations 对会议论文、预印本、非英文文献的覆盖不一致。本报告在正文中区分了“引用图中”与“作者检索补入但未确认引用关系”的工作。
- 对“2018 年以前没有伴随束流光学论文”的表述是**在本次 Crossref/INSPIRE 题名/主题检索范围内未发现**，不是绝对不存在；可能有未索引的学位论文、内部报告、非英文文献或使用了不同术语（如 sensitivity、adjoint-state、dual）的工作。
- 对目标论文的“first”不作绝对断言；更准确的定位是：它把连续 Hamilton 互易/伴随敏感度函数用于自洽电子枪束流光学，并与已有电子枪代码的工作流相衔接，在可检索文献中具有明显的早期节点意义。
- 对本报告涉及的数值（如 600 粒子、120,000 三角形、λ>0.001、1%、5.96×10⁻⁸ m²/V、13,000+ 参数、3 次运行、3.6×、37 TiB、6.7 s 等）均来自相应论文的摘要/正文；其测试条件、误差定义与适用几何不同，不能直接横向比较或外推到 v1 的场元件参数问题。
- 本报告只记录公开可核验的 DOI/URL/书目信息，不包含任何授权文本或环境配置。

---

### 附：配套文件

- `lit-review/candidates.json`：候选文献池（含 role、主题、引用关系、证据级别、DOI/URL）。
- `lit-review/citation-graph.csv`：OpenAlex 21 条 citing works 的表格。
- `lit-review/search-log.md`：检索式、接口、结果与失败记录。
- `lit-review/README.md`：文件说明、证据分级与复核方式。
- `lit-review/cache/`：本次获取的关键 HTML/PDF 缓存（目标论文全文抽取件在上级目录 `paper.fulltext.txt`）。
