# GPT 3.55 Custom Elements 可行性核实报告

> 说明：本文件记录项目最初的自定义元素可行性核实（当时尚无 AD 实现）。
> 当前的产品状态、已支持/未支持能力和实现范围请以
> [`../docs/status.md`](../docs/status.md) 为准。

- 时间：2026-12-18
- 目标环境：WSL2（Ubuntu 24.04.5 LTS）下的 Windows 宿主机
- GPT 安装：`C:\Program Files\General Particle Tracer`（`readme.txt` 版本 **3.55,1**，二进制日期 2024-10-14）
- 本报告目录：`/home/user/new-tech/gpt/AD/custom-elements-probe/`
- 原则：**未修改原 GPT 安装、未修改论文/AD 其它工作线文件**；所有编译和运行均在私有副本 `build/` 内进行。

## 0. 结论（TL;DR）

**结论：可用（有条件可用）。**

1. GPT 3.55 **正式支持**自定义元素功能，官方术语是 **Custom Elements**（不是 “user-defined element”/“external element”/“C++ element” 等其它名称）。
2. 自定义元素**不是运行时插件**：没有 `.dll`/`.so` 加载机制，必须把元素源码静态编译、链接进一个新的 `gpt.exe`。修改元素后必须重新编译。
3. 本机 Windows 侧有 **Visual Studio Community 2026**（MSVC 19.50 / v145），虽官方 `readme.txt` 写的是 Visual Studio 2019 + Desktop Development with C++，但本次用 GPTwin 同款 CFLAGS 在私有副本中**实际编译、链接、运行成功**。
4. 一个最小场元素 `probe` 已成功加入 deck 并运行；粒子从电场获得能量，结果与解析值一致到约 0.03%（见 §3）。
5. GPT **没有内建的参数自动微分/灵敏度/AD 选项**：没有 `gpt -ad`、`sensitivity`、`derivative` 之类的命令行开关。`-s` 是自旋跟踪，`-a` 是追加输出文件。GPT 的 `GDFsolve` 用有限差分近似导数，`MR` 通过多次独立运行扫描参数（见 §5）。
6. 自定义元素 API 只接收 `double` 数值和字符串；可以在元素自己的 C++ 代码里使用 AD 类型/手写导数，但 GPT 内核不会自动传播这些参数导数。若要做端到端参数灵敏度，最现实的是外部有限差分（MR/CLI/GDFsolve）；若坚持微分方程级灵敏度，需要自行用 `odeaddvar` 增广 ODE（高成本，非现成路径）。

---

## 1. 术语与官方支持证据

| 项目 | 结论 | 证据 |
|---|---|---|
| 官方名称 | **Custom Elements** | `ProgRef.pdf` 标题页：*General Particle Tracer Custom Elements Version 3.55*；Preface（PDF p.iii）：*The functionality of the General Particle Tracer GPT can be extended with custom elements.* |
| 另一类扩展 | **Custom GDFA Programs / Progs** | `ProgRef.pdf` 第 3 章（p.65 起） |
| 是否叫“user-defined / external / C++ element” | 官方文档不使用这些名称；口语中的 “C++ element” 只是指同一个 Custom Elements 机制在 3.55 中实际用 C++ 头文件实现 | `ProgRef.pdf` 全文；“C Programming language” 见 Preface，但 3.55 的 `kernel/elem.h`/`gps.h` 使用 C++ 模板，见 §2.2 |
| 是否支持 | 支持；需重新编译 `gpt.exe` | `ProgRef.pdf` §1.4（p.8）：custom elements are compiled and linked to the GPT kernel，并重建 GPT executable；没有动态加载章节 |
| 运行平台 | 源码可跨平台交换；二进制不通用 | `ProgRef.pdf` §1.2（Linux）和 §1.1（Windows GPTwin）分别给出添加步骤 |
| 是否需要管理员 | GPTwin 直接改安装目录时需要管理员；私有副本不需要 | 安装根 `readme.txt` 的 “Custom Elements require…” 段；`compiler64.rtf` |

`ProgRef.pdf` 关键章节（页码为手册印刷页码）：

- §1.1 GPTwin wizard（p.3）— 图形界面添加元素、自动生成源码；
- §1.2 Linux jumpstart（p.5）— 最小元素源码示例；
- §1.4 Custom Element Interface（p.8）— 编译/链接结构，重建 `gpt.exe`；
- §1.5 Callback functions（p.9）— 回调模型；
- §1.6 The info structure（p.10）— 每个元素实例的参数结构体；
- §1.8/1.9（p.12–13）— 读取参数、计算 E/B 场；
- §2.1 Unix procedure（p.18）— `elemlist` 与 make 流程；
- §2.2（p.19–21）— `gptgetargdouble`/`gptgetargint`/`gptgetargstring`/`gptgetargtype`；
- §2.3（p.22–25）— ECS、`gptaddEBelement`、`X/Y/Z`、`EX…BZ` 宏；
- §2.5（p.27）— C++ 类型/容器可放在 info 结构中（用 `new`，不是 `gptmalloc`）；
- §2.12（p.45）— 可向 ODE 管理器添加自己的微分方程；
- §2.16.8（p.64）— `gptgetvardouble`。

安装目录还提供内建元素源码作为示例（手册 §2.1 p.18 建议从现有元素复制开始）：`elems/sources/BStatic/quad.c`（对应 `quadrupole`）、`elems/sources/Start/setIDs.c`（对应 3.55 新增的 `setIDs`）等；本机 `elems/sources/` 共有 169 个 `.c` 文件。

`UserManual.pdf`：

- §1.2 Running GPT（p.7）：完整命令行参数只有 `-h -H -v -s -j -o -a` 以及 `var=value`；
- §1.12 Automatic solving（p.33）：GDFsolve 明确通过**固定有限距离的额外函数求值**近似导数；GDFMGO 用遗传算法；
- §3.16.2 Variables（p.116）：约束的导数通过 “steps larger or equal to delta” 做有限差分近似。

已提取的全文（带 PDF 页码标记）：

- `manual-text/ProgRef.txt`
- `manual-text/UserManual.txt`
- `manual-text/GPT-BEM.txt`（本任务未用）

---

## 2. 本机编译与运行链路

### 2.1 本机编译器

| 环境 | 检测结果 | 用途结论 |
|---|---|---|
| Windows | `Visual Studio Community 2026`，`installationVersion 18.1.11312.151`，MSVC `cl 19.50.35721`，x64 | 用于实际构建，成功 |
| Windows | `vcvars64.bat` 位于 `C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat` | 构建环境入口 |
| Windows PATH | `cl.exe`、`nmake.exe` 默认不在 PATH；需先 `call vcvars64.bat` | 构建脚本已处理 |
| WSL | `g++ 13.3.0`、`gcc 13.3.0`、`clang++ 18.1.3` | **不能用来生成 Windows GPT 的可执行文件**，本任务未使用 |

官方 `readme.txt` 写的是 Microsoft Visual 2019，且 `compiler64.rtf` 给出 vcvars64.bat 默认路径。本机没有 VS2019，但 VS2026 构建成功；如果以后直接用 GPTwin GUI 编译，需要在 GPTwin 的 `Edit/Settings` 中把 compiler batch file 指到本机 `vcvars64.bat`。

### 2.2 真实构建方式

核心事实：

- `kernel/gps.c`、`kernel/makefile.ele` 在原始安装中**不存在**（只在首次添加自定义元素后生成）。
- `kernel/elemkrnl` 是官方内建元素主列表（193 行非注释项）。其中带 `@` 前缀的是内核内建项（例如 `@screen Output/screen`、`@snapshot Output/tout`、`@tout Output/tout`、`@accuracy Output/accuracy`、`@ccs Misc/axis`）。
- `elems/sources/` 只有 169 个 `.c` 源文件；`screen`/`snapshot`/`tout` 等内核元素源码不在其中，但它们的 `*_init` 符号在预编译的 `kernel/kernel.lib` 中，`csr1d` 在 `kernel/gptelems.lib` 中。
- 因此正确的 `makeelems` 调用是：**`makeelems.exe <kernel/elemkrnl> <kernel/elemlist>`**，其中 `elemlist` 只列出用户自己添加的自定义元素。`makeelems` 从 `elemkrnl` 取全部内建绑定、从用户 `elemlist` 取要编译的元素，生成 `kernel/gps.c` 和 `kernel/makefile.ele`。
- 若只用用户自定义列表重建绑定（不传 `elemkrnl`），会缺少 `screen`/`snapshot`/`tout` 等内建元素，运行时表现为解析报错 `syntax error`；本次调试中实际遇到过。
- `makeelems` 把 `gps.c` 和 `makefile.ele` 写到**当前工作目录**。

GPTwin 的编译选项（从 `GPTwin.exe` 字符串中确认）：

```
/nologo /DMSVC /Ox /W3 /MD /TP /EHsc
```

其中：

- `/MD`：官方 `readme.txt` 明确要求，且**不能使用 `/MT`**；
- `/TP`：把 `.c` 当 C++ 编译。3.55 的 `elem.h` → `gps.h` 使用 C++ 模板/`<array>`/`<vector>`，若用普通 C 模式编译会报 `STL1003: Unexpected compiler, expected C++ compiler`；
- `/EHsc`：C++ 异常处理；
- 链接需要 `gptelems.lib`、`kernel.lib`、`gdf.lib`、`Utils.lib`、`intel/libiomp5md.lib`，并使用 `/DELAYLOAD:OpenCL.dll`、`/nodefaultlib:vcomp`。

### 2.3 本次实际构建步骤（均已成功）

私有副本：`build/`，从安装目录复制了 `bin/`、`kernel/`、`elems/`、`intel/`、`readme.txt`。

1. 将元素加入 `build/kernel/elemlist`：
   
   ```
   probe    probe
   ```

2. 在 `build/kernel` 目录下生成绑定：

   ```
   ..\bin\makeelems.exe elemkrnl elemlist
   ```

   生成 `gps.c` 和 `makefile.ele`。检查：`gps.c` 同时包含 `{ "probe", probe_init }` 和全部内建元素（`screen`、`snapshot`、`tout` 等）。

3. 在 `build/elems` 下用 GPTwin 同款 CFLAGS 运行随安装分发的 `build.bat`（内部调用 `nmake /f makefile.msc`）。它生成 `build/bin/gpt.exe`，其中已包含 `probe` 元素。

实际使用的一键脚本：`build/reproduce_build.bat`。日志：`logs/reproduce_build.stdout.txt`、`logs/reproduce_build.stderr.txt`。

> 注意：在 WSL ext4 副本上，`elems/makefile.msc` 引用小写 `../kernel/utils.lib`，而安装文件是 `Utils.lib`。在 Windows NTFS 上大小写不敏感，无问题；在 WSL 托管的区分大小写的文件系统上，需复制一个 `utils.lib` 别名（本次放在 `build/kernel/utils.lib`）。这是 WSL 副本的部署细节，不是 GPT 本身的缺陷。

---

## 3. 最小示例实测

### 3.1 元素源码

`build/elems/probe.c`，核心结构：

```c
#include <stdio.h>
#include <math.h>
#include "elem.h"

struct probe_info {
  double L, E, G;
  int hasG;
};

static int probe_sim(gptpar *par, double t, struct probe_info *info)
{
  if( fabs(Z) > info->L/2.0 ) return 0;
  EZ = info->E + info->G * Z;   /* 局部 ECS 中的 E_z */
  return 1;
}

void probe_init(gptinit *init)
{
  struct probe_info *info;
  double gv = 0.0;
  int hg;

  gptbuildECS(init);
  if( gptgetargnum(init) != 2 )
    gpterror("Syntax: %s(ECS,L,E)\n", gptgetname(init));

  info = (struct probe_info *)gptmalloc(sizeof(*info));
  info->L = gptgetargdouble(init, 1);
  info->E = gptgetargdouble(init, 2);

  hg = (gptgetvardouble("probeG", &gv) == 0);
  info->hasG = hg;
  info->G = hg ? gv : 0.0;

  printf("PROBE_INIT: ... probeG=%.17g ...\n", info->G);
  gptaddEBelement(init, probe_sim, gptfree, GPTELEM_LOCAL, info);
}
```

该元素同时验证：

- 普通元素参数通过 `gptgetargdouble` 传入；
- 读取 deck 中定义的变量 `probeG`（`gptgetvardouble`），在初始化时取数；
- `gptaddEBelement` 注册局部场元素，回调内使用局部 `X/Y/Z` 与 `EX/EY/EZ` 宏。

### 3.2 输入 deck

`probe-test.in`：

```
# 自定义元素 probe：在 z∈[-0.1,0.1] 内施加 E_z = E + G*z
if( !defined(probeE) ) probeE = -1000.0 ;   # V/m
if( !defined(probeG) ) probeG = 1234.0 ;    # V/m^2
if( !defined(gamma) )  gamma  = 1.01 ;
betaz = sqrt(1 - gamma^-2) ;
dtmax = 1e-11 ;

setstartpar("beam", 0, 0, -0.02, 0, 0, gamma*betaz) ;
probe("wcs", "z", 0.0, 0.2, probeE) ;
screen("wcs", "I", 0.25) ;
```

### 3.3 结果

粒子从 `z=-0.02` 出发，穿过 `z∈[-0.02,0.1]`（元素实际只覆盖这段），电子获得能量。解析电压：

\[
\Delta V = E\cdot (0.1-(-0.02)) + \frac{G}{2}(0.1^2-(-0.02)^2).
\]

电子能量增益为 `-q*ΔV`（取 `q=-e`）：

| 运行 | probeG | 初始 γ | 输出 γ（GDF） | 观测 ΔK | 解析 ΔK |
|---|---:|---:|---:|---:|---:|
| 默认 deck | 1234 | 1.01 | 1.010223178 | 114.04 eV | 114.08 eV |
| CLI `probeG=0` | 0 | 1.01 | 1.010234793 | 119.98 eV | 120.00 eV |
| MR 扫描点 | 2468 | 1.01 | 1.010211702 | 108.18 eV | 108.15 eV |

- 观测值与解析值在有限步长/输出精度范围内一致（相对差异约 0.03%）。
- 改变 `probeG` 会按 `G*z` 项改变能量增益，证明自定义元素、元素参数、deck 变量读取和局部场都真实生效。
- 证据文件：
  - `run/final-probe.gdf` 与其 ASCII：`run/final-probe.txt`
  - `run/probe-cli.gdf`、`run/probe-cli-fine.txt`
  - `run/probe-scan.gdf`、`run/probe-scan.txt`
  - `logs/final_probe.stdout.txt`、`logs/final_probe.stderr.txt`
  - `logs/run_probe_cli.stdout.txt`
  - `logs/run_mr_final.stdout.txt`

命令示例：

```
pushd ...\custom-elements-probe\run
..\build\bin\gpt.exe -o final-probe.gdf ..\probe-test.in
..\build\bin\gdf2a.exe -w 16 -o final-probe.txt final-probe.gdf
```

### 3.4 关键对照：原版 `gpt.exe` 不能加载该元素

用原始安装的 `C:\Program Files\General Particle Tracer\bin\gpt.exe` 跑同一个 deck：

```
C:\Program Files\General Particle Tracer\bin\gpt.exe: ..\probe-test.in(10): Error: syntax error
```

这说明自定义元素不会在运行时从 deck 中按名字动态加载；必须事先编译进可执行文件。日志：`logs/run_original_with_probe.stderr.txt`。

### 3.5 参数扫描（MR）实测

`probe-scan.mr`：

```
probeG 0 2468 1234
```

`mr -j 1 -o probe-scan.gdf probe-scan.mr gpt.exe probe-test.in` 成功生成 3 个 run，初始化输出分别为：

```
PROBE_INIT: ... probeG=0 ...
PROBE_INIT: ... probeG=1234 ...
PROBE_INIT: ... probeG=2468 ...
```

说明 deck 变量可以被 MR 扫描，且每个 MR run 都会重新初始化元素、读到当前值。日志：`logs/run_mr_final.stdout.txt`；结果：`run/probe-scan.gdf`、`run/probe-scan.txt`。

---

## 4. 自定义元素 API：参数、变量、场与粒子

### 4.1 参数如何传入

- deck 中的元素参数是**位置参数**，在 `_init` 中通过：
  - `gptgetargnum(init)`
  - `gptgetargint(init, i)`
  - `gptgetargdouble(init, i)`
  - `gptgetargstring(init, i)`
  - `gptgetargtype(init, i)`
- 参数可以是表达式或变量；GPT 在解析 deck 时把表达式求值为 `double`，元素只看到数值。
- `gptbuildECS(init)` 必须最先调用，它会从参数表中移除 ECS 的 3 个参数（如 `"wcs","z",0.0`）；之后 `gptgetargnum` 才是元素自身参数个数。
- 当前 API 的 `double` 参数**不携带导数/梯度/对偶分量**。

### 4.2 如何读取 deck 变量

- `int gptgetvardouble(const char *name, double *val)`：读取 deck 中定义的变量或预定义常量（如 `m`、`q`、`c`、`me`、`qe`）。返回 0 表示存在。
  - 文档出处：`ProgRef.pdf` §2.16.8（p.64）。
  - 手册明确写：“Using this function to pass parameters to a custom element is strongly not advised.” 建议优先用元素参数。
- 相关头文件 `kernel/parse.h` 还暴露：`gptlookup`、`gptinstall`、`gptinstalldouble`、`gptinstallstring`、`gptinstalldoublefnc`、`gptgetvarstring`、`gptgetvarscatterfnc`。它们操作符号表，但符号值仍只是 `double`/字符串/函数指针，没有导数类型。
- deck 变量举例：`gamma = 100 ;`、`probeG = 1234.0 ;`；未定义时用 `if(!defined(x)) x = ... ;` 给默认值，并允许命令行 `gpt deck.in x=...` 或 MR 覆盖（本次已验证）。
- MR/扫描是**每个参数点重新启动一次 GPT**（独立进程），因此每次 `_init` 都能读到该 run 的当前值；不是在单次积分中动态改变参数对象。

### 4.3 场/粒子/回调接口

- `_init(gptinit *init)`：元素入口，名字必须是 `元素名_init`。
- 场回调：

  ```c
  int sim(gptpar *par, double t, void *info);
  ```

  通过 `gptaddEBelement(init, sim, exitfn, GPTELEM_LOCAL|GPTELEM_GLOBAL, info)` 注册。
- 场回调中可直接使用宏（均在元素局部 ECS 中）：
  - `X, Y, Z`（只读粒子位置）
  - `EX, EY, EZ, BX, BY, BZ`（写电场/磁场）
  - `t`（仿真时间）
- 局部元素回调：粒子在元素内返回 1，否则返回 0；全局元素一般始终参与。
- `gptremoveparticle(par)` 标记删除粒子（实际在成功后步结束时生效）。
- `gptpar`（`kernel/gps.h`）可见字段：`Wr, GBr, m, q, n, r2, spin_g, tstart, r[3], E[3], B[3], G, WE[3], WB[3], axis, newaxis, alive, tokill, ID, set`。手册建议回调中不要直接访问 `par` 的内部布局，优先用宏；高级/空间电荷元素才会直接操作内部结构。
- `gptinit`/`gptpar` 结构、`gptaddEBelement` 模板声明在 `kernel/gps.h`；`elem.h` 是统一伞头。
- 其他回调/扩展点：
  - `gptaddmainfunction(position, func, info)`：在 `GPTMAINFNC_STP/INI/LST/DYN/PAR/SIM/TER/EXT` 阶段插入用户函数；
  - `odeaddvar`、`odeaddfprfunction`、`odeaddoutfunction`、`odeadderrfunction` 等（`kernel/odeman.h`，`ProgRef` §2.12）：可向 GPT 的 ODE 系统添加自定义状态变量和右端函数；
  - 输出：`kernel/output.h` 中的 `gptoutputdouble`、`gptoutputdoublearray`、`gptoutputasciigroup`、`gptoutputendgroup`，以及 `toutaddfnc`/`screenaddfnc` 钩子；
  - 边界/散射：`gptaddboundaryelement`、`kernel/scatter.h`、`gptscatter*` 系列；
  - 粒子集合：`gptcreateparset`、`gptgetparset`、`gptaddpar*`、`gptgetparsetpars` 等（`kernel/parman.h`）。
- 自定义元素可以包含 C++ 类和容器（手册 §2.5，p.27）；但含 C++ 类型的 `info` 必须用 `new` 分配、在结束回调中 `delete`（不能用 `gptmalloc`/`gptfree`）。本机已验证 `/TP` 编译的 C++ 代码可以与 GPT 库链接，说明这条路径在本机可用。

---

## 5. 关于“参数微分/灵敏度/自动微分”

### 5.1 GPT 本身没有内建参数 AD

- 原版 `gpt.exe -H` 只列出：`-h`、`-H`、`-v`、`-s`、`-j nCPU`、`-o outfile`、`-a outfile`。日志：`logs/gpt-H.stderr.txt`。
  - `-s` 是 **spin**（自旋），不是 sensitivity；
  - `-a` 是 append，不是 automatic differentiation；
  - 没有 `-ad`、`--ad`、`sensitivity`、`derivative`、`gradient` 等选项。
- 二进制字符串和手册中也未发现此类选项。
- GPT 中的 “derivative” 通常指场对空间的解析导数（高阶场展开/field map）或 ODE 的时间导数，不是对 deck 参数的自动微分。

### 5.2 GPT 现成的参数研究方式

| 工具 | 机制 | 证据 |
|---|---|---|
| `mr` | 对每个参数值重新运行一次 GPT，输出合并到多层 GDF | `UserManual` §3.18；本次实测 3 个取值成功 |
| `gdfsolve` | 牛顿/鲍威尔型求解；导数用**有限差分**（额外 GPT 运行）近似 | `UserManual` §1.12（p.33）与 §3.16.2（p.116）明确写明 |
| `gdfmgo` | 多目标遗传进化，不做梯度 | `UserManual` §1.12.3 |

### 5.3 对“基于 GPT 的自动微分模块”的 API 建议

1. **若目标是字段表达式/自定义函数的参数导数（function-level AD）**
   - 可以在自定义元素的 C++ 代码内部使用 AD 类型（如 dual number / 头文件型 AD 库）或手写导数；
   - 把 `gptgetargdouble` 得到的参数值复制到 AD 变量中，对关心的参数设 seed；
   - 计算场的值写入 `EX/EY/EZ`，导数只能由你自己的代码使用，或通过 `gptoutputdouble`/自定义 GDF 输出保存；
   - 若使用外部 AD 库，必须用兼容的 C++ 编译器/运行时，并遵循 `/MD`（不能 `/MT`）；头文件型最省事；
   - **不能指望 GPT 内核自动使用这些导数**：内核把 `EX/EY/EZ` 当普通 `double` 积分。

2. **若目标是整条轨迹/输出量对参数的灵敏度（system-level AD）**
   - GPT 没有提供从元素参数到粒子状态/输出量的导数通道；
   - 最可行路径：**外部参数扫描 + 有限差分**。用 MR 或脚本批量调用 `gpt.exe deck.in param=value`，从 GDF 提取输出量（用 GDFA 或 Python 读取 GDF）；中心差分、步长研究、并行扫描即可。GPT 的 GDFsolve 已内置这种有限差分，但若你的 AD 模块需要更底层的有限差分控制（步长、Richardson 外推、参数组合），建议自己在外部实现；
   - 另一条理论路径：用 `odeaddvar`/`odeaddfprfunction` 加入变分方程状态，在每个时间步积分 ∂状态/∂θ。这需要你为所有相关场实现 ∂F/∂x、∂F/∂θ，并处理多粒子/MPI；内建元素的场导数不通过 API 暴露。除非研究目标本身决定必须这样做，否则不建议作为第一步；
   - 注意 GPT 的 `_sim` 回调在每步/每粒子都会被调用，且 MPI/多核并行时每个进程独立。不要在 `_sim` 里做查符号表或复杂 AD（`gptgetvardouble` 应尽量在 `_init` 一次完成）；把参数和预计算常数放进 `info`。

3. **建议的模块设计（黑盒 + 自定义场元素）**
   - 用 ChatGPT/AD 模块生成元素 C++ 源码或直接生成其参数化场表达式；
   - deck 中显式传参数，如 `probe("wcs","z",0.0,0.2,probeE)`；
   - 若用 MR 扫描，每个 run 会重新初始化，能正确拿到当前参数；
   - 必须重编译 `gpt.exe` 才能加载新元素；建议每个项目维护一个私有 GPT 副本，把编译脚本纳入版本控制；
   - 不要修改原安装；如必须使用 GPTwin GUI，请以管理员身份运行并在设置中指定本机 `vcvars64.bat`。

4. **限制清单**
   - 没有 `.dll`/`.so` 插件热加载；元素随 `gpt.exe` 静态链接；
   - 元素接口和内核库 ABI 与编译器/运行库版本及 `/MD` 绑定；升级 GPT 或 VS 需重测；
   - 官方文档只保证 VS2019；本机 VS2026 实测成功，但属于超越文档支持范围的组合；
   - 没有 `double` 之外的标量类型；没有内建复数步长、对偶数或灵敏度 API；
   - 没有内建参数自动微分；
   - 源文件 `.c` 需要按 C++ 编译（`/TP`），纯 C 编译器会失败；
   - WSL 视角下本机 GPT 安装目录显示为只读（未尝试写入）；直接构建需管理员，本报告全部在私有副本中完成。

---

## 6. 复现与文件清单

### 6.1 复现命令（本机私有副本）

已封装为 `build/reproduce_build.bat`，其关键步骤：

```
set "GPTCOMPILER=C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat"
set "CFLAGS=/nologo /DMSVC /Ox /W3 /MD /TP /EHsc"

: 在私有副本的 kernel 目录执行：
..\bin\makeelems.exe elemkrnl elemlist

: 在私有副本的 elems 目录执行：
call build.bat
```

运行（WSL 侧）：

```
cmd.exe /c "\\wsl.localhost\wsl-auto-research\home\user\new-tech\gpt\AD\custom-elements-probe\build\reproduce_build.bat"
```

运行验证：

```
cmd.exe /c "pushd \\wsl.localhost\wsl-auto-research\home\user\new-tech\gpt\AD\custom-elements-probe\run && ..\build\bin\gpt.exe -o final-probe.gdf ..\probe-test.in"
cmd.exe /c "pushd \\wsl.localhost\wsl-auto-research\home\user\new-tech\gpt\AD\custom-elements-probe\run && ..\build\bin\gdf2a.exe -w 16 -o final-probe.txt final-probe.gdf"
```

### 6.2 本次创建/修改的文件

所有位置均在本目录 `/home/user/new-tech/gpt/AD/custom-elements-probe/` 下（另有临时使用 `AD/.uv-cache` 安装/运行 pypdf；`/tmp` 临时清单已删除）：

- 顶层：
  - `REPORT.md`（本报告）
  - `extract_pdf.py`（用 pypdf 提取手册文本）
  - `parse_sources.py`、`elem-bindings.tsv`（统计 `elems/sources` 中的 `_init` 符号，仅用于调查）
  - `probe-test.in`、`probe-scan.mr`
  - `manual-text/UserManual.txt`、`ProgRef.txt`、`GPT-BEM.txt`
  - `build/`：GPT 安装的私有副本（`bin/`、`kernel/`、`elems/`、`intel/`、`readme.txt`），以及本次构建产物/脚本
  - `logs/`：构建、运行和帮助日志（59 个文件）
  - `run/`：GDF 结果、ASCII 输出、临时测试 deck/bat

- `build/` 中新增或修改的关键文件：
  - `build/elems/probe.c`（自定义元素源码）
  - `build/kernel/elemlist`（仅含 `probe probe`）
  - `build/kernel/run_makeelems.cmd`
  - `build/kernel/gps.c`、`build/kernel/makefile.ele`（由 makeelems 生成）
  - `build/kernel/gps.obj`、`build/elems/probe.obj`（编译产物）
  - `build/bin/gpt.exe`（由副本重建，包含 `probe`）
  - `build/bin/gpt_probe.exe`（手工链接验证产物）
  - `build/kernel/utils.lib`（WSL 大小写别名，内容同 `Utils.lib`）
  - `build/compile_gps.bat`、`build/link_probe.bat`、`build/run_official_build.bat`、`build/reproduce_build.bat`、`build/symbols.bat`

- `logs/` 中关键证据文件：
  - `gpt-H.stderr.txt`（原版 GPT 命令行选项）
  - `makeelems5.stderr.txt`、`reproduce_build.stdout.txt`
  - `official_build_plain.stderr.txt`（纯 nmake 因缺 `/TP` 失败）、`official_build2.stdout.txt`（正确 CFLAGS 成功）
  - `run_original_with_probe.stderr.txt`（原版不识别 `probe`）
  - `final_probe.stdout.txt`、`final_probe.stderr.txt`、`run_mr_final.stdout.txt`
  - `gptwin_flags.txt`（GPTwin 的 CFLAGS、readme 摘录、vcvars 路径）
  - `windows_vswhere.txt`、`wsl_compilers.txt`

- `run/` 中关键结果文件：
  - `final-probe.gdf`、`final-probe.txt`（默认参数验证）
  - `probe-scan.gdf`、`probe-scan.txt`（MR 三参数点）
  - `probe-cli.gdf`、`probe-cli-fine.txt`（CLI 覆盖变量验证）
  - `probe.gdf`、`probe-fine.txt`、`probe-official.gdf` 等（过程产物）

### 6.3 未修改的内容

- 原始 GPT 安装目录 `C:\Program Files\General Particle Tracer` 未写入。
- `/home/user/gpt-simulation` 未修改（只读参考其 skill 文档）。
- AD 工作线其他文件（`docs/`、`examples/`、`gpt-ad/`、`lit-review/`、`paper.fulltext.txt` 等）未修改。
- 报告中未记录任何 `GPTLICENSE` 的具体值；仅在检查中确认该环境变量存在且运行成功。
