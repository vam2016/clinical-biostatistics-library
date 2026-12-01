# 《Clinical Trial Design: Bayesian and Frequentist Adaptive Methods》学习教程

本目录是 Guosheng Yin 这本书的**逐章中文学习教程**：离线 HTML + Markdown 源稿，每讲配交互图、折叠答案的练习、英汉术语、易错点与复习清单。

- 原书：Guosheng Yin，*Clinical Trial Design: Bayesian and Frequentist Adaptive Methods*，John Wiley & Sons，2012，*Wiley Series in Probability and Statistics*。
- ISBN：978-0-470-58171-1（布面精装）。
- 原文 PDF：`../../books/Clinical Trial Design Bayesian and Frequentist Adaptive Methods/Clinical Trial Design Bayesian and Frequentist Adaptive Methods.pdf`（355 个 PDF 页）
- 中文译本：`../../books/Clinical Trial Design Bayesian and Frequentist Adaptive Methods/中文译本/`（21 个 HTML）
- 教程入口：[`index.html`](index.html)

## 这本书是什么

作者在前言里说明：本书侧重实用，覆盖临床试验各阶段常用的统计设计，并从贝叶斯与频率学派两种视角讨论，**不偏向任何一方**。早期试验（Ⅰ、Ⅱ 期）样本小、需要灵活借用信息，贝叶斯自适应方法用得多；Ⅲ 期要在假设检验框架内显式控制 Ⅰ/Ⅱ 类错误，频率学派仍占主导。书中多数例子来自 M. D. Anderson 癌症中心的肿瘤临床试验。

全书正文 **10 章**，印刷页 1–309；书末 References 印刷页 311–327、Author Index 329–332、Subject Index 333–336，均不单独成讲。**教程规划 11 讲**（00 + 10 章），不套用其他书的讲次数。

三章主干：

1. **第 3 章**给两套语言：频率学派的 MLE、置信区间、假设检验、GLM 与生存分析；贝叶斯的先验、后验、可信区间、Bayes 因子、BMA、决策与 MCMC。
2. **第 4–5 章**把贝叶斯自适应落到早期试验：3+3、CRM、BMA-CRM、EWOC、Simon 两阶段、后验/预测概率监测、Ⅰ/Ⅱ 期无缝设计。
3. **第 6 章**把频率学派的效能、样本量与成组序贯讲透，并接到自适应设计与非依从问题。

第 7–10 章是专题：自适应随机化、迟发性毒性、药物联合试验、靶向治疗设计。

## 章节映射（已核实）

| 讲次 | 原书章 | 译本文件 | 印刷页 | PDF 物理页 | 偏移 | 标题 | 状态 |
|---|---|---|---|---|---|---|---|
| 00 | — | — | — | — | — | 学习规划与工作流 | material_ready |
| 01 | 1 | `chapter08.html` | 1–11 | 16–26 | +15 | 引言 | material_ready |
| 02 | 2 | `chapter09.html` | 13–28 | 27–42 | +14 | 临床试验基础 | material_ready |
| 03 | 3 | `chapter10.html` | 29–76 | 43–90 | +14 | 频率学派与贝叶斯统计学 | material_ready |
| 04 | 4 | `chapter11.html` | 77–114 | 91–128 | +14 | Ⅰ 期试验设计 | material_ready |
| 05 | 5 | `chapter12.html` | 115–157 | 129–171 | +14 | Ⅱ 期试验设计 | material_ready |
| 06 | 6 | `chapter13.html` | 159–221 | 172–234 | +13 | Ⅲ 期试验设计 | material_ready |
| 07 | 7 | `chapter14.html` | 223–252 | 235–264 | +12 | 自适应随机化 | material_ready |
| 08 | 8 | `chapter15.html` | 253–270 | 265–282 | +12 | 迟发性毒性 | material_ready |
| 09 | 9 | `chapter16.html` | 271–295 | 283–307 | +12 | 药物联合试验 | material_ready |
| 10 | 10 | `chapter17.html` | 297–309 | 308–320 | +11 | 靶向治疗设计 | material_ready |
| — | References | `chapter18.html` | 311–327 | 321–337 | +10 | 参考文献，不单独成讲 | — |
| — | Author Index | `chapter19.html` | 329–332 | 338–341 | +9 | 作者索引，不单独成讲 | — |
| — | Subject Index | `chapter20.html` | 333–336 | 342–345 | +9 | 主题索引，不单独成讲 | — |

**注意：21 个 HTML ≠ 21 章。** `chapter01.html`–`chapter07.html` 是封面、丛书页、扉页、版权页、题献、目录、前言（PDF 1–15）；`chapter08.html` 才是第 1 章；`chapter18.html`–`chapter21.html` 是参考文献、作者索引、主题索引、丛书书目。**HTML 文件编号不是章号。**

## 页码偏移

本书偏移**不恒定**：PDF 省略了部分空白页，章界处逐段递减。

| 章 | 印刷页 | PDF 页 | 偏移 |
|---|---|---|---|
| 1 | 1–11 | 16–26 | +15 |
| 2–5 | 13–157 | 27–171 | +14 |
| 6 | 159–221 | 172–234 | +13 |
| 7–9 | 223–295 | 235–307 | +12 |
| 10 | 297–309 | 308–320 | +11 |

核对方法：用 PyMuPDF 取每章首页的 `CHAPTER N` 与标题，再读该页页脚（奇数印刷页）或页眉（偶数印刷页）的页码；10 个章首锚点逐一核对，并与译本目录交叉验证。**引用一律用印刷页。** 译本 `<p class="meta">` 的“原书第 A–B 页”与正文 `p.N` 标记都是 PDF 物理页，不是印刷页。

## 译本审计（2026-11-05）

译本为标准双语块：英文在 `<div class="bi-src">`，中文紧随；行内公式 `$...$`，独立公式在 `div.math-display` 的 `\[...\]`；插图与表是 `assets/images/` 下的位图。

| 讲次 | 双语块 | 空译 | 独立公式 | 图/表位图 | 表位图 |
|---|---|---|---|---|---|
| 01 | 53 | 0 | 0 | 0 | 0 |
| 02 | 111 | 0 | 4 | 5 | 0 |
| 03 | 419 | 0 | 196 | 19 | 3 |
| 04 | 240 | 0 | 43 | 27 | 8 |
| 05 | 294 | 0 | 64 | 33 | 12 |
| 06 | 482 | 0 | 231 | 20 | 7 |
| 07 | 200 | 0 | 66 | 16 | 5 |
| 08 | 114 | 0 | 21 | 15 | 3 |
| 09 | 161 | 0 | 20 | 15 | 8 |
| 10 | 87 | 0 | 10 | 8 | 4 |

结论：**没有空译块**，公式与图表都在。风险是表格为位图，表内数字无法可靠检索，引用时须看原图并回 PDF 复核。第 4 章的 27 张图、8 张表已核实。

已知坑：

1. 项目通用的 `extract.py` 不抽取 `div.math-display`，读译本时“由下式给出”后面会显示空白；公式在 HTML 里，需另读或回 PDF。
2. 部分表格整体是位图，不能只 grep 文本。
3. `p.N` 是物理页；第 1 章 `p.16` 对应印刷页 1。
4. 目录页的页码是印刷页，正文 meta 的页码不是。

## 当前状态（2026-11-06）

- **00 讲已生成并验收**：`00-plan.html` / `src/00-plan.md`，1 张交互图（图 0.1 Beta 先验与后验），无练习。内容含：十章地图、贝叶斯工具箱与频率学派对照两条先修路径、三条学习路径、每讲固定结构、公式/代码约定、五档进度、分段页码偏移。
- **01 讲已生成并验收**：`01-introduction.html` / `src/01-introduction.md`，1 张交互图（图 1.1 均衡 vs RPW）、10 道练习；含 AZT 2×2、内部/外部效度、BATTLE/I-SPY 2/IPASS 对照与 R 复算。
- **02 讲已生成并验收**：`02-fundamentals.html` / `src/02-fundamentals.md`，2 张交互图（图 2.1 静脉/口服 PK 曲线、图 2.2 Sigmoid Emax）、12 道练习；含方案八要素、主要目标、样本量四输入、盲法、随机化、平行/交叉设计、替代终点、DSMB、PK/PD、Ⅰ–Ⅳ 期与方案审查案例。`code/chapter-02.R` 已实际运行。
- **03 讲已生成并验收**：`03-frequentist-bayesian.html` / `src/03-frequentist-bayesian.md`，3 张交互图（图 3.1 CI vs CrI 覆盖、图 3.2 KM/log-rank、图 3.3 Gibbs）、14 道练习；含分布表、收敛与 Delta 方法、MLE/GMM、GLM/GEE、生存分析、Bayes 后验/BF/BMA/层次模型、MCMC。`code/chapter-03.R` 已实际运行。
- **04 讲已生成并验收**：`04-phase1-design.html` / `src/04-phase1-design.md`，2 张交互图（图 4.1 3+3 路径、图 4.2 CRM 后验）、14 道练习；含 MTD/DLT、3+3/A+B/ATD/BCD/CRM/BMA-CRM/EWOC/混合设计。`code/chapter-04.R` 已实际运行。
- **05 讲已生成并验收**：`05-phase2-design.html` / `src/05-phase2-design.md`，3 张交互图（图 5.1 Simon 运行特性、图 5.2 后验 vs 预测概率、图 5.3 AUSC）、14 道练习；含 Gehan、Simon、Thall–Simon 后验监测、Lee–Liu 预测监测、随机化Ⅱ期、BARPP、Dirichlet-多项式双变量、Ⅰ/Ⅱ期无缝设计与 TTE。`code/chapter-05.R` 已实际运行（2.600 s），并记录例 5.3 设计 2 的 $L_{30}$ 不一致。
- **06 讲已生成并验收**：`06-phase3-design.html` / `src/06-phase3-design.md`，3 张交互图（图 6.1 四类假设的 95% CI、图 6.2 分配比与效能、图 6.3 成组序贯边界与 IF）、15 道练习；含连续/二分类/生存/相关数据的样本量、Pocock/OF/WT 与 α 消耗、条件效能与样本量重估、ITT/PP/AT/IV 与 Ⅳ 期。`code/chapter-06.R` 已实际运行（8.364 s），复算例 6.2–6.10、表 6.1–6.4 与案例；记录例 6.5 的 3:1 口径、译本表题错位、式 (6.30) 的 OF 消耗函数错误与练习 6.5 的消耗函数族问题。
- **07 讲已生成并验收**：`07-adaptive-randomization.html` / `src/07-adaptive-randomization.md`，4 张交互图（图 7.1 四种随机化的累积失衡、图 7.2 BCD/PW/DL、图 7.3 贝叶斯固定/移动参考、图 7.4 非应答者减少）、14 道练习；含简单/区组/分层/最小化、BCD/PW/DL、Neyman 与伦理最优分配、双重自适应 BCD、贝叶斯 AR、疗效-毒性权衡与 FR/AR 之争。`code/chapter-07.R` 已实际运行（15.021 s），复算表 7.1 的 G=5/7、表 7.2 序列、PW/DL 目标比例、最优分配比、表 7.3 的近似值、式 (7.12) 与疗效-毒性示例；记录 §7.9.2 示例与公式矛盾、§7.11.1 的 γ 范围不一致、表 7.3 固定参考实现未说明等问题。
- **08 讲已生成并验收**：`08-late-onset-toxicity.html` / `src/08-late-onset-toxicity.md`，3 张交互图（图 8.1 τ/a 与缺失比例、图 8.2 f3+3t/3+3t/3+3 运行特性、图 8.3 分数化贡献与 TITE 权重）、12 道练习；含延迟结局的缺失机制、五条处理路线、分数化 3+3 与表 8.1、fCRM、TITE-CRM、EM-CRM、稳健 EM 与模型选择/平均、6 例 KM 分数化案例。`code/chapter-08.R` 已实际运行（0.023 s），复算 λ_j、分数化贡献、KM 案例、TITE 权重与 EM 的 E/M 步；表 8.1 的 10,000 次模拟为逐格转录、未重跑。
- **09 讲已生成并验收**：`09-drug-combination.html` / `src/09-drug-combination.md`，3 张交互图（图 9.1 序贯搜索空间收缩、图 9.2 Clayton 毒性曲面与 MTD 等值线、图 9.3 潜在 2×2 表）、12 道练习；含联合试验的偏序与多 MTD 挑战、Loewe/Plackett–Hewlett 交互、序贯子试验、Clayton 型模型 (9.3)、贝叶斯剂量探索算法、表 9.1/9.2、潜在列联表与 Gumbel 模型 (9.5)、Ⅰ/Ⅱ 期无缝设计（表 9.3/9.4）。`code/chapter-09.R` 已实际运行（0.027 s），复算 Loewe 指数、Clayton 三条件、表 9.1/9.2 合计、表 9.3 患者份额、潜在表与序贯 18→13 收缩；2,000 次模拟为逐格转录、未重跑。
- **10 讲已生成并验收（全书完）**：`10-targeted-therapy.html` / `src/10-targeted-therapy.md`，3 张交互图（图 10.1 四类标志物的 2×2 表、图 10.2 基于标志物策略的稀释、图 10.3 自适应阈值的亚组/总体 HR）、13 道练习；含细胞毒性 vs 细胞抑制性、OBD 与 MTD、预后/预测标志物与四张 2×2 表、marker-by-treatment 交互设计、基于标志物策略与改良设计、RDD、自适应标签的分样本与交叉验证、自适应阈值的 Cox 模型 (10.1)/(10.2)、最大统计量与置换 p 值。`code/chapter-10.R` 已实际运行（0.009 s），复算四类 2×2 的预后/预测效应、策略稀释、RDD 人数、总体/亚组 HR 与置换 p 值；记录式 (10.2) 后 HR 分母笔误、策略一阈值下界不一致、常数 2.2 未推导、基于标志物策略不能单独证明预测价值、交叉验证置换未说明重拟合等问题。
- `next_chapter_to_generate` 为 `null`：10 章正文与 11 讲（00–10）全部生成。
- 没有 `studied_on` / `mastery_evidence`：资料生成不等于学习完成，掌握状态等用户实际作答后再填。

## 环境与复现

| 项 | 版本/状态 |
|---|---|
| Python | 3.x；`mistune 3.3.2` |
| R | 4.6.0 (2026-04-24) |
| Node | 可用（用于单测 `assets/clinical.js`） |
| 浏览器验收 | Chrome `--headless=new` |
| 离线资源 | `assets/katex/`（约 2.9 MB） |

`assets/clinical.js` 的数值层已在 Node 中用可手算例子核对：`pnorm(1.96)=0.975002`、`qnorm(0.975)=1.959964`、`pbeta(0.5,2,2)=0.5`、`dbeta(0.5,2,2)=1.5`；`Beta(13,19)` 的 95% 可信区间 `[0.2455, 0.5781]` 与 R 的 `qbeta(c(.025,.975),13,19)` 一致（`0.245476, 0.5781304`）。第 06 讲新增的 `gsCross/gsCritical/gsDrift/gsDesign` 在 Node 与 R 中用同一组参数交叉核对：Pocock $K=3$ 为 2.290（书 2.289），OF $K=5$ 边界 4.564、3.227、2.635、2.282、2.041（书 4.562、3.226、2.634、2.281、2.040）。第 07 讲新增的 `simpleAlloc/blockAlloc/minimizationAlloc/bcdSim/rpwSim/dropLoserSim` 与 `neymanBinary/optimalBinary/neymanContinuous/optimalContinuous/neymanSurvival/optimalSurvival/nonresponderReduction` 已在 Node 中用可手算参数核对；DL 的成功/失败球数规则曾按「成功加球」误实现，已改为「成功保留、失败弃去」，20,000 例模拟的 A 份额与目标比例一致（0.400 vs 0.400）。第 10 讲新增的 `markerEffects/markerStrategy/thresholdOverallHR/adaptiveThresholdStat/permPvalue/rddSplit` 已在 Node 中用表 10.1 与案例数字核对：四类 2×2 的预后/预测效应、策略组 0.16 vs 0.10、改良组 0.13、置换 p=0.021。

## 目录结构

```
clinical-trial-design-adaptive-methods/
├── index.html            教程首页
├── 00-plan.html          00 讲（build.py 生成）
├── src/00-plan.md        00 讲源稿
├── templates/chapter.html
├── assets/
│   ├── style.css         深松绿主色，明暗双主题
│   ├── clinical.js       分布、随机数、Chart、Beta-Binomial
│   ├── app.js            KaTeX / 主题 / 侧栏 / 复习清单
│   └── katex/            离线 KaTeX
├── build.py
├── chapters.json
├── progress.json
├── SCAFFOLD.md
└── README.md
```

## 构建

```bash
cd "/Users/lerist/work/翻译/claude tutorial/clinical-trial-design-adaptive-methods"
python3 build.py 00
```

`build.py` 会跳过尚未写源稿的章节，并自动把图表数与练习数写进 `index.html` 的 `#viz-count` / `#ex-count`。

## 写作约定

- 每讲只对应一个真实章节；长章（第 3、6 章）在同一讲内分学习单元，不擅自拆讲。
- 先读完整章中英内容再动笔；页码用印刷页；译本歧义回英文 PDF 核对。
- 区分并标注作者观点、领域共识、教学补充；模拟数据写“教学构造，非原书数据”。
- 数学与模拟优先 R；代码必须实际运行并报告版本、耗时与真实输出；没装包就说明并给自写实现。
- 只生成资料标 `material_ready`；没有用户作答证据不得标 `mastered`。
