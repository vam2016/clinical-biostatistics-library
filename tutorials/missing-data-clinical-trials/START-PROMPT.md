# 新对话开场提示词

把下面整段复制到新对话的第一条消息。

---

我要开始新书：**《Clinical Trials with Missing Data: A Guide for Practitioners》**
（Michael O'Kelly、Bohdana Ratitch 著，Wiley, 2014，Statistics in Practice 丛书）。

请使用 `biostat-book-tutorial` skill，按项目 `AGENTS.md` 的流程执行。

## 位置

- 原文 PDF：`/Users/lerist/work/翻译/books/Clinical Trials with Missing Data A Guide for Practitioners/Clinical Trials with Missing Data A Guide for Practitioners.pdf`（473 页）
- 中文译本：`/Users/lerist/work/翻译/books/Clinical Trials with Missing Data A Guide for Practitioners/中文译本/`（19 个 HTML）
- 输出目录：`/Users/lerist/work/翻译/claude tutorial/missing-data-clinical-trials/`（已建好，本文件就在里面）
- 脚手架来源：`/Users/lerist/work/翻译/claude tutorial/estimands-clinical-trials/`
  （`build.py`、`assets/app.js`、`assets/katex/`、`assets/style.css`、`templates/chapter.html` 都已验证可用，
  整目录复制后改书名、页脚与主色即可。主色请换一套，避免和靛蓝的估计目标教程混淆。）

## 已核实的事实（不要重新猜）

### 1. 这是 8 章的书，不是 23 章

全书只有 **8 章正文**。加上 00 讲，本教程共 **9 讲**，不是 24 讲。章节映射已逐条核对：

| 讲次 | 原书章 | HTML 文件 | PDF 物理页 | 印刷页 | 标题 | 作者 |
|---|---|---|---|---|---|---|
| 00 | — | — | — | — | 学习规划与工作流 | — |
| 01 | 1 | `chapter09.html` | 33–67 | 1–35 | 缺失数据的问题何在？ | O'Kelly, Ratitch |
| 02 | 2 | `chapter10.html` | 68–84 | 36–52 | 缺失数据的预防 | Sara Hughes |
| 03 | 3 | `chapter11.html` | 85–102 | 53–70 | 监管指南速览 | O'Kelly |
| 04 | 4 | `chapter12.html` | 103–161 | 71–129 | 缺失数据的规划指南 | O'Kelly, Ratitch |
| 05 | 5 | `chapter13.html` | 162–216 | 130–184 | 基于分类时间效应的 MMRM | Sonia Davis |
| 06 | 6 | `chapter14.html` | 217–288 | 185–256 | 多重填补 | Ratitch |
| 07 | 7 | `chapter15.html` | 289–400 | 257–368 | 非随机缺失假设下的分析 | O'Kelly, Ratitch |
| 08 | 8 | `chapter16.html` | 401–440 | 369–408 | 双重稳健估计 | Hernández, Lipkovich, O'Kelly |

前置与后置材料（不单独成讲，只作背景）：

- `chapter01` 封面、`chapter02` 书名页、`chapter03` 目录、`chapter04` 前言、`chapter05` 致谢、
  `chapter06` 符号与记号、`chapter07` SAS 代码片段一览、`chapter08` 撰稿人名单
- `chapter17` 参考文献（印刷页 409–422）、`chapter18` 索引（423–439）、`chapter19` 丛书书目

**注意：`chapter01.html` 是封面，`chapter09.html` 才是第 1 章。**

### 2. 页码偏移恒为 +32，但译本的元信息是错的

我逐页读过 folio，结论很干净：

- 前置部分用罗马数字：PDF 17 = xv … PDF 32 = xxx（偏移 +2）
- **正文：PDF 33 = 印刷 1，此后全书恒为 +32**（PDF 163 = 131，PDF 290 = 258，PDF 402 = 370，逐点核对过）

**但译本每个文件顶部标的「原书第 A–B 页」是 PDF 物理页，不是印刷页。**
例如 `chapter09.html` 标「原书第 33–67 页」，而第 1 章的印刷页是 1–35。
八个文件全部如此（`chapter16` 标 401–440，实际 369–408）。

→ 建 `chapters.json` 时用上表的印刷页；讲义引用页码一律用印刷页；
并在「本章可核实的问题」里记下这条译本元信息错误。

### 3. 译本完整，但「已译 n/n（需译）」不是未译

八个章文件全部 `已译 n/n`，正文完整，不需要补译。各章块数：

| 章 | 块数 | 图 | 表 |
|---|---|---|---|
| 1 | 282 | 17 | 7 |
| 2 | 138 | 2 | 4 |
| 3 | 132 | 0 | 2 |
| 4 | 456 | 9 | 6 |
| 5 | 411 | 11 | 11 |
| 6 | 549 | 5 | 10 |
| 7 | 711 | 19 | 14 |
| 8 | 218 | 0 | 5 |

「（需译）」是译文页的显示模式标签，不是待译项。块数大于已译数，是因为图表块没有文字。

译本内嵌了 **154 个 `<img>`**（`assets/images/page_NN_chart_M.jpg`，从 PDF 按页裁出的图）。
这些图可以读、可以用来带读原书图，**但不要拷进教程**；教程里的交互图一律自己重画，
并注明「原书图 X.Y 的重新绘制」或「教学构造」。

### 4. 这本书写于 2014 年，早于 ICH E9(R1)

全书 `estimand` 只出现 **35 次**（第 4 章 18、第 3 章 6、第 1 章 4、第 7 章 4、前言 2、第 6 章 1），
而且不是在 E9(R1) 五要素的意义上用的。这本书的「策略」指的是
**预防 → 主分析假设 → 敏感性分析**这条实务链，和 E9(R1) 的五种伴发事件策略不是同一个层次的东西。

→ 教程必须把这一点讲清楚：**用「教学补充」标注**，把书里的缺失数据策略与 E9(R1) 的
伴发事件策略对接，但绝不能假装原书有这个框架。这是本书与刚做完的
《Estimands in Clinical Trials》教程最重要的接口，值得在 00 讲就说明。

### 5. 这本书是 SAS 书，不是 R 书

全书的方法实现全部用 SAS（`PROC MI`、`PROC MIANALYZE`、`PROC MIXED`、`PROC GLIMMIX`、
`PROC GENMOD`、`PROC PHREG` 等），第 7 章有 8 个 SAS 附录，第 8 章有 3 个。
书里提到的宏在 `www.missingdata.org.uk`（DIA 缺失数据工作组），不在书里。

**本机 R 4.6.0 环境（已核对）：**

- 已装：`nlme`、`lme4`、`boot`、`MASS`、`mvtnorm`、`numDeriv`、`ggplot2`、`dplyr`、
  `tidyr`、`data.table`、`survival`
- **未装**：`mice`、`mmrm`、`geepack`、`emmeans`、`sandwich`、`clubSandwich`、
  `marginaleffects`、`mitools`、`norm`、`pan`、`Amelia`、`VIM`、`naniar`、`rbmi`

这本书的核心方法**大多落在未装的包里**。开工前先决定并写进 README：

1. 先试着装 `mice`、`mmrm`、`geepack`、`sandwich`、`emmeans`（装成功就注明版本与日期）；
2. 装不上就手写实现（MI 的 FCS、Rubin 合并规则、MMRM 的 REML、IPW、AIPW 都可手写），
   并在讲义里注明「本机未安装 X，此处为自写实现」；
3. **绝不能写「运行结果」却没跑。** 每个 `code/chapter-NN.R` 都要实跑，输出贴真实结果。

SAS 代码不必逐行翻译成 R，但要讲清楚它在做什么、对应 R 里哪个函数、结果口径是否一致。

### 6. 三个贯穿全书的案例数据集

第 1.10 节定义了三个教学数据集，后面第 4–8 章反复使用：

- **帕金森病**（Parkinson's disease）：连续型主要终点，进展性疾病，LOCF 的反面教材
- **失眠**（insomnia）：TST 与 MSS 两个量表，多重填补的主要示例
- **躁狂**（mania）：YMRS，二元应答终点，第 8 章双重稳健的示例

原书给了变量定义、脱落比例与各访视的描述统计（如 mania 组安慰剂完成率 70%、试验组 75%）。
**原始受试者级数据没有随书公开**。教程要复现，只能：
(a) 按书里给的边际特征构造仿真数据，并明确标注「教学构造，非原书数据」；
(b) 或只复现书里报告的汇总量，不假装有原始数据。

第 5 章的 CATIE 研究、第 2 章的 HIV / ACS / 疼痛三个例子都是文献案例，同样没有数据。

### 7. 章节体量极不均匀

印刷页数：第 1 章 35、第 2 章 17、第 3 章 18、第 4 章 59、第 5 章 55、
**第 6 章 72、第 7 章 112**、第 8 章 40。

第 6、7 章各是估计目标那本书单章的三到五倍。按 AGENTS.md 第 4 条，
**长章在同一份讲义内分学习单元**，不要拆成多个 HTML，也不要压缩成摘要。

## 这本书讲什么（供写 00 讲时定位）

一句话：**当数据缺失时，试验结果还剩下多少可信度，以及怎么在设计与分析阶段把这件事管住。**

全书可以分成两半：

- **第 1–4 章是非技术部分**，写给整个临床团队（前言明确说非统计人员也应能读懂）：
  缺失数据的定义与分类（MCAR/MAR/MNAR）、LOCF 为什么坏、监管指南怎么说、
  怎么在方案与 SAP 里预先规划。
- **第 5–8 章是技术部分**：MMRM、多重填补、MNAR 下的敏感性分析（模式混合模型、
  δ 调整、临界点分析）、IPW 与双重稳健估计。

贯穿全书的主线有三条，讲义要一直扣住：

1. **没有任何分析是「不做假设」的。** 只用观测数据也隐含了对缺失者的假设。
2. **主分析回答一个问题，敏感性分析回答「如果假设错了会怎样」。** 两者必须都预先写进 SAP。
3. **缺失比例本身不携带偏倚信息。** 20% 的缺失可以是无偏的，5% 的缺失可以是致命的。

## 环境与工具

- Python 3 + `mistune`（`build.py` 依赖，已在估计目标教程验证）
- R 4.6.0（见上）
- 离线 KaTeX 已随脚手架复制，页面不联网
- 交互图用 `window.Est.Chart` 那套 API（`assets/estimands.js` 里的 `Chart` 类与主题无关，
  可原样复制到新书的 `assets/missing.js`；但文件里「本书专属」那几节必须重写）
- `app.js` 会在 `DOMContentLoaded` 时渲染整页 KaTeX，并对每个 `.viz-readout` 挂
  `MutationObserver`。**控件脚本里不要再自己调 `renderMathInElement`**，否则会双重渲染。

## 第一步要做什么

1. 读 `AGENTS.md`、`tutorial/shared/学习计划.md`、`tutorial/shared/catalog.json`。
2. 用 skill 的 `scripts/extract.py` 读完整的前言（`chapter04.html`）、
   符号与记号（`chapter06.html`）与第 1 章（`chapter09.html`），
   确认这本书的读者假设、记号约定与作者立场。
3. 按上表建立 `chapters.json`、`progress.json`、`README.md`、`index.html`，
   复制脚手架并改书名、页脚与主色。
4. 生成 **00 讲（学习规划与工作流）**，然后停下来让我看。

00 讲里请专门用一节讲清楚两件事：这本书的「缺失数据策略」与 ICH E9(R1) 的
「伴发事件策略」是什么关系；以及为什么这本 2014 年的书在今天仍然值得读。

## 约束

- 不要改动 `books/` 下的任何文件，也不要动 `pdf-pipeline/`。
- 每次只生成一个完整真实章节；我说「继续」再往下走。
- 读完整当章中英内容再动笔；英文核对译文歧义；重要公式与表格回查 PDF。
- 没核验就如实说没核验；复现不出就如实列出差异，不要凑数。
- 进度只标 `material_ready`，掌握状态等我实际作答后再更新。
