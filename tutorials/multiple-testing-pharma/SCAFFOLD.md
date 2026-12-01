# 脚手架状态

建库日期：2026-11-02。来源：`claude tutorial/senn-drug-development/`（已完工、构建链验证可用）。

**收尾状态（2026-11-03）**：8 讲全部 `material_ready`；累计 19 张交互图、73 道练习、7 个 R 脚本；已加入 `刷新工作计划.py` 的 `PROJECTS`。详见 `README.md` 的「当前状态」与 `progress.json`。

## 已就绪

| 文件 | 来源 | 改动 |
|---|---|---|
| `build.py` | 原样复制 | 无 |
| `templates/chapter.html` | 复制 | 书名、品牌（MT）、页脚引用、`assets/mtesting.js` |
| `assets/style.css` | 复制 | 全站换色：主色 `#8a3a2f` → `#5b3a7a`（深紫），明暗两套；surface / ink / line 一并改为冷紫灰；补 `min-width:0` 修窄屏 grid 溢出，窄屏放大 SVG 图内字号；新增 `.viz-pair`（双图并排/窄屏堆叠）与 `.meta`（讲义头信息盒） |
| `assets/app.js` | 复制 | localStorage 键 `senn-*` → `mtest-*`，避免与上一本串主题 |
| `assets/katex/` | 原样复制 | 无 |
| `assets/mtesting.js` | 从 `senn.js` 抽出通用层 | 保留 1–4 节（分布函数、随机数、线代、Chart），删除全部 Senn 专属估计量；新增第 5 节「多重性基础」；导出名 `window.MTest` |

## 已验证

- `python3 build.py 00` 成功，生成 `00-plan.html`（20 KB）；`python3 build.py 01` 成功，生成 `01-regulatory-perspective.html`（60 KB）；`python3 build.py 02` 成功，生成 `02-methodology.html`（130 KB，构建器报 90 KB 为压缩前估算）。
- headless Chrome 检查 00、01、02：KaTeX 错误 0，字面 `**` 0，字面 `$` 0，重复 id 0，缺失锚点 0；01 与 02 各 10 个练习答案默认折叠。
- `python3 build.py 03` 成功，生成 `03-dose-response.html`（86 KB）。headless 检查：KaTeX 错误 0、字面 `**` 0、可见 `$` 0、重复 id 0、缺失锚点 0、undefined/NaN 0、10 个练习答案默认折叠、3 个 `data-viz` 块。
- 图 3.1 隔离截图检查：凹/凸两面板、n/σ/α/δ 四个滑块；默认 δ=1.20 时凹形 t₁=.284、t₂=.943，凸形 t₁=.943、t₂=.284，与 `contrastPower` 的 node 计算一致；明暗与窄屏正常。
- 图 3.2 隔离截图检查：MINED/SD1PC 默认第 1 步 H4：单元 t=2.665、程序统计量 3.396、临界值 2.427，拒绝；切到 MAXSD/SD2PC 并连点四次，H1–H4 拒绝、H5 保留，MAXSD=4，路径与表 3.5 一致。x 轴按实际检验顺序标 D4→D1。
- 图 3.3 隔离截图检查：五个候选模型的对比权重由「中心化 + 归一化」实时计算，Emax1 为 (−.813,−.101,.136,.326,.452)，与表 3.9 最大差 .007；空心点叠加印刷值；明暗与窄屏正常。
- `python3 build.py 04` 成功，生成 `04-multiple-endpoints.html`（65 KB）。headless 检查：KaTeX 错误 0、字面 `**` 0、重复 id 0、缺失锚点 0、10 个练习答案默认折叠、3 个 `data-viz` 块；脚本源码中的 `NaN` 仅是 `astar()` 的边界返回值，未出现在页面读数里。
- 图 4.1 隔离截图检查：默认 α=0.050、α₁=0.045，PAAS α₂=0.0052，fallback 在 p₁≤0.045 给 α、否则 0.005，4A α*=0.00030、p₁=0.10 时 0.0298、p₁=0.244 时 0.0050；曲线与 PAAS 在 p₁≈0.239 相交；明暗正常。
- 图 4.2 隔离截图检查：ρ=0.90 时 GLS 权重 (1.400,−0.200,−0.200)、Λ_GLS=0.608，OLS 权重 1/3、Λ_OLS=0.345；出现 2 个负权重，读数与 R 输出逐位一致；ρ=0.50 时权重 (0.091,0.455,0.455)、Λ_GLS=0.308，无负权重但终点 1 权重已被压低。
- 图 4.3 隔离截图检查：默认 t₁(S)=2.45、t₂(S)=1.65、tN_min=2.47，min 检验不拒绝（min=1.65<1.97），非劣效门槛通过、优效条件满足，优效-非劣效拒绝；两程序分岔提示与正文一致；明暗与 480px 窄屏正常。
- `python3 build.py 05` 成功，生成 `05-gatekeeping.html`（65 KB）。headless 检查：KaTeX 错误 0、字面 `**` 0、可见 `$` 0、重复 id 0、缺失锚点 0、10 个练习答案默认折叠、3 个 `data-viz` 块；三个读数栏在交互后均更新。
- 图 5.1 隔离截图检查：默认拒绝 2 个假设，串联与并联都通过；滑块拖到 1 时串联阻断、并联通过，读数明确写出分岔点；明暗与 480px 窄屏（两面板纵向堆叠）正常。
- 图 5.2 隔离截图检查：情形 1、γ=0.25 时 P1 临界 0.025、P2 临界 0.0313、α₂=0.01875，P2 不显著、S1/S2 显著；γ 调到 0.35 时 α₂ 跳到 0.05；情形 2 在 γ=0.5 时 α₂=0.0125，S1/S2 都不显著；精确跳点 0.348 与 R 输出一致；明暗正常。
- 图 5.3 隔离截图检查：默认 H11/H21/H22/H31 拒绝、H32 可检验但不显著、H41 被阻断；H22 切「不显著」时 H31/H32/H41 全阻断，读数指出并联门控会误放行；H32 切「显著」时 H41 可检验但校正 p=0.088 仍不显著；明暗正常，窄屏改为横向滑动。
- `python3 build.py 06` 成功，生成 `06-adaptive-designs.html`（79 KB）。headless 检查：KaTeX 错误 0、字面 `**` 0、可见 `$` 0、重复 id 0、缺失锚点 0、10 个练习答案默认折叠、3 个 `data-viz` 块。
- 图 6.1 隔离截图检查：h=3 时 80% 功效 r=0.778、90% 功效 r=0.762，两条参考线与式 (6.9) 一致；h 从 2 增到 8 时 r 上升并趋近 1，读数与 R 输出一致。
- 图 6.2 隔离截图检查：默认 (p1,p2,w1)=(0.032,0.0102,0.707)，逆正态 C=0.0016、乘积 C=0.0003，均拒绝；p1=0.001 时逆正态边界约 0.63，p1→0 时才趋于 1；边界与 R 的 Cinv 一致。
- 图 6.3 隔离截图检查：默认选 T2、p2=0.0102，四个交集 C 值 H123 0.0004、H12 0.0033、H23 0.0003、H2 0.0016，调整 p=0.0033，低于 0.025；切换治疗与 p2 时条形与读数同步。
- 表格检查：表 6.2（4 列）与表 6.3（10 列）在 1100px 完整显示；500px 时表 6.3 在 `.table-wrap` 内横向滚动，无页面级溢出。
- 窄屏修复：`@media (max-width:980px)` 的 `.content` 加 `width:100%; max-width:100%; margin:0`，修复 500px 视口下内容被撑到 812px 的溢出。
- 第 07 讲构建：`python3 build.py 07` 生成 64 KB；KaTeX 错误 0、`data-viz` 3、练习 `<details>` 10、重复 ID 0、缺失锚点 0、可见 `$` 0、字面 `**` 0、undefined/NaN 0。全书累计 19 张交互图、73 道练习。
- 图 7.1 隔离截图检查：默认 m=10、α=0.05，读数「单标志物 0.401、两两组合 0.940、全子集≈1」，原书曲线读数 0.954，与两两组合最接近；切换三种模型时曲线与读数同步，m=1 时三模型同为 0.05。
- 图 7.2 隔离截图检查：默认 4 鼠×4 样品×2 重复、效应量 1，功效 0.798；每鼠 1 样品 0.583、每样品 1 重复 0.769，与 R 输出逐位一致；方差占比读数小鼠 78.0%、样品 14.6%、误差 7.3%；`pM+pS>0.95` 时出现按比例缩放的提示。
- 图 7.3 隔离截图检查：默认 k=5、m₀=99、α=0.0125，单检验阈值 0.000758，Bonferroni 0.000126，Markov 上界 0.206；k=0/10 时阈值 0.000126/0.001389，与 R 输出一致。
- 表 7.1 截图检查：6 列在 1100px 完整显示，500px 时在 `.table-wrap` 内横向滚动；表头 KaTeX 在整页与隔离截图均正常。SAS 代码块与书中 `proc mixed` 逐行一致，未运行。
- 第 07 讲 R 输出已原样贴入「案例」与 7.8 节：图 7.1 最大差 0.0387、相关 0.507、功效 0.798/0.928/0.977、gFWER 阈值 0.000126/0.000758/0.001389、模拟拒绝数 Holm 94/14/99/92 等。

- 图 2.1 隔离截图检查：默认表 2.1 情形 2（p₁=0.0364、p₂=0.0297、p₃=0.0088、α=0.025），七个节点局部 p 值 H₁ .0364、H₂ .0297、H₃ .0088、H₁₂ .0594、H₁₃ .0176、H₂₃ .0176、H₁₂₃ .0264；拒绝集为 H₃/H₁₃/H₂₃，闭合程序三者均保留，与 Holm 快捷程序一致。p₃ 降到 0.0080 时 H₁₂₃ 局部 p=0.0240，H₃ 才被拒绝。
- 图 2.2 隔离截图检查：情形 2、α=0.025 时六程序拒绝数 0/0/2/0/1/0（Bonferroni/Holm/固定序列/Fallback/Hommel/Hochberg），与表 2.2 一致；桌面与窄屏、明暗两套均正常。
- `node` 冒烟测试 `mtesting.js`：
  - `qnorm(0.975)=1.95996`
  - `pnorm(1.96)=0.97500`
  - `fwerIndependent(10,0.05)=0.40126`
  - `fwerEquicorr(10,0.05,0)=0.40126`（与独立公式一致）
  - `fwerEquicorr(10,0.05,0.5)=0.28695`
  - `fwerEquicorr(10,0.05,0.99)=0.06999`
  - `pAdjust([0.01,0.02,0.03,0.04],"holm")=[0.04,0.06,0.06,0.06]`
  - `pAdjust([0.01,0.02,0.03,0.04],"hochberg")=[0.04,0.04,0.04,0.04]`
  - `simesP([0.01,0.02,0.03,0.04])=0.04`
- 图 0.1 隔离截图检查：ρ=0 与 ρ=0.9、m=60 两种状态；读数与 node 计算一致；标签不撞线。
- 图 1.1 隔离截图检查：δ=0.25、ρ=0.4 与 ρ=0.8 两种状态；读数与 R 输出一致（ρ=0.8 时 m=2 为 294，书中为 293，属已记录的边界取整）；桌面双栏与 500px 单栏、明暗两套均正常。
- 桌面 1000px 与窄屏 500px 截图检查：明暗两套、侧栏、表格、图内字号均正常。
- `fwerEquicorr` 与 R `mvtnorm` 对照：m=2 时 rho=0.5/0.9/0.95 三个值与 `pmvnorm` 逐位一致（8 位小数）；m=10、rho=0.9 时 JS 0.127617，R 高精度 Genz（maxpts=2e6）0.127624，差 7e-6。

## 计算库第 5 节（已实现）

| 函数 | 作用 |
|---|---|
| `fwerIndependent(m, alpha)` | 独立检验、不调整的 FWER |
| `fwerBonferroni(m, alpha)` | Bonferroni 上界 min(1, mα) |
| `fwerEquicorr(m, alpha, rho, sided)` | 等相关正态下不调整的 FWER（Simpson 一维积分） |
| `coPrimaryPower(m, mu, rho, alpha)` | 共同主要终点的把握度（等相关正态，Simpson 一维积分） |
| `coPrimaryMu(m, rho, alpha, power)` | 反解达到目标把握度所需的非中心参数 |
| `coPrimaryN(m, delta, rho, alpha, power)` | 每组所需样本量 $2(\mu/\delta)^2$ |
| `sidakThreshold` / `bonferroniThreshold` | 两种单检验阈值 |
| `expectedFalseRejections(m, alpha)` | 期望假阳性数 |
| `simesP(p)` | Simes 全局 p 值 |
| `fixedSequenceAdjust(p)` | 固定序列调整 p 值 |
| `pAdjust(p, method)` | none / bonferroni / holm / hochberg / simes |
| `rejectSet(p, alpha, method)` | 拒绝集的下标 |
| `betai(a, b, x)` / `tCDF(t, nu)` / `tQuantile(p, nu)` | 正则化不完全 Beta、t 分布 CDF 与分位数（第 3 章） |
| `contrastPower(theta, crit, nu)` | 对比检验的功效：$\int_0^\infty[1-\Phi(crit\,u-\theta)]h_\nu(u)du$，Simpson 800 点 |

## 待做（逐讲追加）

- `assets/mtesting.js` 第 5 节之后：每讲的专属计算（闭检验、Dunnett、MCP-Mod、门控图算法、自适应组合检验、置换检验），写该讲时实现并用 `node` 单测。
- `code/chapter-NN.R`：每讲一个，实跑后贴输出。
- `progress.json` 每讲一条 `notes`，记录实跑内容与核对结果。

## 主色占用（避免撞车）

| 书 | 主色 |
|---|---|
| Clinical Trials（Piantadosi） | `#19354b` 深蓝 |
| Handbook of Survival Analysis | `#0f5f5c` 青绿 |
| Applied Longitudinal Analysis | `#825124` 赭褐 |
| Estimands in Clinical Trials | `#3b4a8f` 靛蓝 |
| Modelling Survival Data | `#0f5f5c` 青绿（重复） |
| Missing Data | `#0b5f6b` 深青 |
| Senn, Statistical Issues in Drug Development | `#8a3a2f` 酒红 |
| **本书** | **`#5b3a7a` 深紫** |
