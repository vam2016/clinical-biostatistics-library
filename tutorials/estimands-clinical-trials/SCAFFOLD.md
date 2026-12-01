# 脚手架状态（SCAFFOLD）

本目录是《Estimands in Clinical Trials: A Practical Guide》教程的脚手架记录。
建立于 2026-10-19；同日复核了章节映射、页码与草稿资产，并生成了 00 讲。

> **本文件是历史记录。** 当前有效的章节清单与页码见 `chapters.json`，进度见 `progress.json`。

---

## 一、可直接使用（无需改动）

| 文件 | 来源 | 说明 |
|---|---|---|
| `build.py` | 复制自 modelling-survival-data | Markdown → HTML 构建器。路径全相对自身，整目录搬移后零改动可运行 |
| `assets/app.js` | 复制 | KaTeX 渲染、明暗主题、侧栏、滚动高亮、复习清单记忆 |
| `assets/katex/` | 复制 | 离线 KaTeX + auto-render，约 3 MB |
| `assets/style.css` | 复制后改主色 | 主色由青绿改为靛蓝（`--accent: #3b4a8f`） |
| `templates/chapter.html` | 复制后改文案 | 已换成本书的品牌标记、书名、页脚引用 |

构建验证（2026-10-19）：`python3 build.py 00` 通过，无 KaTeX 报错。

依赖：Python 3 + `mistune` 3.3.2。

---

## 二、草稿资产的处理结果（2026-10-19）

### `assets/estimands.js` —— 已重写

**删除**：原草稿的 `simulateTrial` / `trueEstimands` / `estimateByStrategy` / `TRIAL_DEFAULTS`。

删除理由（已读第 2 章与第 15 章后判定）：

1. 草稿自造了一套「线性自然恶化 + 按阈值触发补救用药 + 停药风险」的数据生成模型。原书第 2 章只有一个 4 人、3 个访视的**示意性**例子；第 15 章的分析方法（RDO 多重填补、参照基准填补、MMRM、复合变量、主要层多重填补）也不是这套参数化。保留它会把自造模型当成原书案例。
2. 草稿 `data.js` 的 8 位受试者数值（如 A1 第 24 周 = 60 mmol/mol）与图 2.1（−23 mmol/mol 的**变化值**）完全对不上，不是「重建」，是另一组数据。
3. 草稿的 `estimateByStrategy("principalStratum")` 实际上是在可观测的「未用补救用药」子集上做均值差——那是**亚组**，不是主要层。原书 2.5.2.5 明确区分二者。这个实现会教错概念。

**保留**：分布函数（`erf`/`pnorm`/`qnorm`/`lgamma`/`pchisq`）、`mulberry32`、线性代数（`solve`/`invert`/`ols`）、`Chart` 绘图类与 `niceTicks`。这些与书籍主题无关，已在上一本书中验证过。

**新增（由本书正文驱动）**：

- `FIG21`：图 2.1 的 4 位受试者、逐格转录（印刷页 20）
- `fig21TreatmentPolicy` / `fig21Hypothetical` / `fig21Composite` / `fig21WhileOnTreatment` / `fig21PrincipalStratum`：五种策略下各人贡献的变量值
- `diffOfMeans`：手算可验证的均值差
- `binarySummaries`：第 16 章的风险差／相对危险度／比值比
- `simulateTTE` / `km` / `cox2`：第 18 章的删失与伴发事件演示（教学构造）

### `assets/data.js` —— 已重写

原草稿的 `hba1cExample`（8 人，与图 2.1 不符）、`regulatory`、`methods` 三张表已删除。

现内容：

- `fig21`：逐格转录的原书数据，附正文与图的数值差异记录
- `strategies`：五策略表，`attribute` 一栏直接取自 2.5.3 节的明确表述
- `analysisRoles`：主分析／敏感性／补充分析的分工（2.6 节）
- `parts`：五部分结构（据原书目录）
- `endpointMatrix`：第 15–20 章覆盖矩阵，只记录原书明确讨论的组合

---

## 三、已核对的章节映射（修正版）

来源：中文译本 `index.html` 的链接文字 + PDF 章首页逐一核对。

> ⚠️ **原版 SCAFFOLD 的「原书页」一栏是 PDF 物理页，不是印刷页。** 本表已改为印刷页码。
> 中文译本每章 meta 里的「原书第 A–B 页」同样沿用 PDF 物理页，引用时不可照抄。

| HTML | 内容 | 原书章 | 印刷页 | PDF 物理页 | 讲次 |
|---|---|---|---|---|---|
| chapter01 | 封面 | — | i–v | 1–5 | — |
| chapter02 | 引言（Foreword, Robert Hemmings） | — | v–ix | 6–10 | 00 讲背景 |
| chapter03 | 前言（Preface） | — | xi–xiii | 11–13 | 00 讲 |
| chapter04 | 致谢 | — | xv | 14 | — |
| chapter05 | 目录 | — | xvii–xix | 15–17 | — |
| chapter06 | 第一部分 导言 | — | — | 18 | — |
| chapter07 | **第 1 章** 使试验规划、设计、实施、分析与解读保持一致 | 1 | 3–11 | 19–27 | 01 |
| chapter08 | **第 2 章** 估计目标、估计量与估计值 | 2 | 13–26 | 28–41 | 02 |
| chapter09 | **第 3 章** 通过多学科协作落实估计目标思维流程 | 3 | 27–47 | 42–62 | 03 |
| chapter10 | **第 4 章** 估计目标的记录与结果报告 | 4 | 49–67 | 63–81 | 04 |
| chapter11 | **第 5 章** 估计目标与因果推断 | 5 | 69–89 | 82–102 | 05 |
| chapter12 | **第 6 章** ICH E9(R1) 发布以来的全球进展 | 6 | 91–112 | 103–124 | 06 |
| chapter13 | 第二部分 导言 | — | — | 124 | — |
| chapter14 | **第 7 章** 肿瘤与血液疾病案例 | 7 | 115–146 | 125–156 | 07 |
| chapter15 | **第 8 章** 免疫与炎症疾病案例 | 8 | 147–172 | 157–182 | 08 |
| chapter16 | **第 9 章** 神经科疾病案例 | 9 | 173–203 | 183–213 | 09 |
| chapter17 | **第 10 章** 心血管、呼吸、感染与疫苗案例 | 10 | 205–230 | 214–239 | 10 |
| chapter18 | 第三部分 导言 | — | — | 239 | — |
| chapter19 | **第 11 章** ICH 指南 | 11 | 233–247 | 240–254 | 11 |
| chapter20 | **第 12 章** EMA 指南 | 12 | 249–273 | 255–279 | 12 |
| chapter21 | **第 13 章** FDA 指南 | 13 | 275–287 | 280–292 | 13 |
| chapter22 | **第 14 章** NMPA 指南 | 14 | 289–298 | 293–302 | 14 |
| chapter23 | 第四部分 导言 | — | — | 302 | — |
| chapter24 | **第 15 章** 连续型终点 | 15 | 301–322 | 303–324 | 15 |
| chapter25 | **第 16 章** 二元终点 | 16 | 323–337 | 325–339 | 16 |
| chapter26 | **第 17 章** 复发事件 | 17 | 339–358 | 340–359 | 17 |
| chapter27 | **第 18 章** 事件发生时间（TTE）终点 | 18 | 359–371 | 360–372 | 18 |
| chapter28 | **第 19 章** 主要分层 | 19 | 373–382 | 373–382 | 19 |
| chapter29 | **第 20 章** 协变量校正 | 20 | 383–403 | 383–403 | 20 |
| chapter30 | 第五部分 导言 | — | — | 403 | — |
| chapter31 | **第 21 章** 整合证据规划 | 21 | 405–431 | 404–430 | 21 |
| chapter32 | **第 22 章** 各类试验设计 | 22 | 433–462 | 431–460 | 22 |
| chapter33 | **第 23 章** 运用框架应对试验中断 | 23 | 463–478 | 461–476 | 23 |
| chapter34 | Index | — | 477–483 | 475–483 | — |

注意部分导言页的印刷页码不单独编号：PDF 18、124、239、302、403 是五个部分扉页。

### 页码偏移表

| PDF 物理页 | 印刷页 | 偏移（PDF − 印刷） |
|---|---|---|
| 19 | 3 | 16 |
| 28 | 13 | 15 |
| 63 | 49 | 14 |
| 82 | 69 | 13 |
| 103 | 91 | 12 |
| 125 | 115 | 10 |
| 214 | 205 | 9 |
| 240 | 233 | 7 |
| 255 | 249 | 6 |
| 280 | 275 | 5 |
| 293 | 289 | 4 |
| 303 | 301 | 2 |
| 340 | 339 | 1 |
| 373 | 373 | 0 |
| 404 | 405 | −1 |
| 431 | 433 | −2 |

查法：印刷页 p 对应的 PDF 物理页 ≈ p + offset（用同一章附近的 offset）。

---

## 四、环境

- R 4.6.0（2026-04-24），211 个包
- 已装：`survival`、`nlme`、`lme4`、`boot`、`MASS`、`mvtnorm`、`numDeriv`、`ggplot2`、`dplyr`、`tidyr`、`data.table`、`tidyverse`
- 未装：`mice`、`mmrm`、`geepack`、`emmeans`、`sandwich`、`clubSandwich`、`metafor`、`maxLik`、`estimatr`、`riskRegression`、`cmprsk`、`frailtypack`、`spef`、`rbmi`、`lmeInfo`、`marginaleffects`、`svglite`

第 15–20 章的核心方法大多落在未装的包里。处理原则：先尝试安装；装不上就手写实现并注明「本机未安装该包，此处为自写实现」；绝不伪造输出。

---

## 五、已完成

- 00 讲 `src/00-plan.md` → `00-plan.html`
- `chapters.json`（24 条，含印刷页码）
- `progress.json`（24 条，00 = `material_ready`，其余 `not_started`）
- `index.html`、`README.md`
- `assets/estimands.js`、`assets/data.js` 重写

## 六、下一步

01 讲（第 1 章，印刷页 3–11）。读完 `chapter07.html` 全文 + 回查 PDF 图 1.1 后动笔。
