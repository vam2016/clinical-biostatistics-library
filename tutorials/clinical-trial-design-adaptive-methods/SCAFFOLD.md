# SCAFFOLD — Clinical Trial Design: Bayesian and Frequentist Adaptive Methods

> 新书脚手架状态与已核实的章节映射。开工日期 2026-11-05。
> 本文件是后续每讲的第一手依据；写作时不得用 HTML 文件编号代替原书章号，不得用 PDF 物理页代替印刷页。

## 1. 书目

| 项 | 内容 |
|---|---|
| 作者 | Guosheng Yin（香港大学统计与精算学系；得克萨斯大学 M. D. Anderson 癌症中心生物统计系） |
| 书名 | *Clinical Trial Design: Bayesian and Frequentist Adaptive Methods* |
| 出版社 | John Wiley & Sons，2012 |
| 丛书 | Wiley Series in Probability and Statistics |
| ISBN | 978-0-470-58171-1（布面精装） |
| 正文 | 10 章，印刷页 1–309 |
| 书末 | References 印刷页 311–327；Author Index 329–332；Subject Index 333–336 |
| PDF | 355 个物理页；印刷页 328 为空白页，PDF 未收录 |
| 教程规模 | 11 讲（00 + 10 章）；不套用其他书的讲次数 |

## 2. 真实章节映射（已用 PDF 章首页与页脚复核）

| 讲次 | 译本文件 | 原书章 | 英文标题 | 印刷页 | PDF 物理页 | 偏移 |
|---|---|---|---|---|---|---|
| 01 | `chapter08.html` | 第 1 章 | Introduction | 1–11 | 16–26 | +15 |
| 02 | `chapter09.html` | 第 2 章 | Fundamentals of Clinical Trials | 13–28 | 27–42 | +14 |
| 03 | `chapter10.html` | 第 3 章 | Frequentist versus Bayesian Statistics | 29–76 | 43–90 | +14 |
| 04 | `chapter11.html` | 第 4 章 | Phase I Trial Design | 77–114 | 91–128 | +14 |
| 05 | `chapter12.html` | 第 5 章 | Phase II Trial Design | 115–157 | 129–171 | +14 |
| 06 | `chapter13.html` | 第 6 章 | Phase III Trial Design | 159–221 | 172–234 | +13 |
| 07 | `chapter14.html` | 第 7 章 | Adaptive Randomization | 223–252 | 235–264 | +12 |
| 08 | `chapter15.html` | 第 8 章 | Late-Onset Toxicity | 253–270 | 265–282 | +12 |
| 09 | `chapter16.html` | 第 9 章 | Drug-Combination Trials | 271–295 | 283–307 | +12 |
| 10 | `chapter17.html` | 第 10 章 | Targeted Therapy Design | 297–309 | 308–320 | +11 |

**不是章节的文件**：`chapter01.html`–`chapter07.html` 是封面、丛书页、扉页、版权页、题献、目录、前言（PDF 1–15）；`chapter18.html`–`chapter21.html` 是参考文献、作者索引、主题索引、丛书书目。它们不单独成讲。

### 偏移为什么变

PDF 省略了部分空白页，导致物理页与印刷页的差在前置部分之后逐章递减：第 1 章 +15，第 2–5 章 +14，第 6 章 +13，第 7–9 章 +12，第 10 章 +11。

### 核对方法

1. 用 PyMuPDF 逐页取文本，定位每章首页的 `CHAPTER N` 与英文标题；
2. 读该页页脚（奇数印刷页）或页眉（偶数印刷页）的页码；
3. 与译本目录的章首页码交叉核对；
4. 全书 10 个章首锚点全部满足上表。

核对结果：10/10 一致；章界处无跳页。参考文献与索引的偏移分别为 +10、+9（书末另计，不用于正文引用）。

## 3. 译本结构审计（2026-11-05）

译本为标准双语块格式：

- 英文在 `<div class="bi-src">`，中文紧随其后；
- 行内公式 `$...$`，独立公式在 `<div class="math-display">` 里用 `\[...\]`；
- 插图与表是 `assets/images/` 下的位图（`page_XX_chart_Y.jpg`、`page_XX_table_Y.jpg`、`page_XX_image_Y.jpg`）；
- `p.N` 是 **PDF 物理页**，不是印刷页；`<p class="meta">` 的“原书第 A–B 页”同样是物理页。

| 讲次 | 文件 | 双语块 | 空译 | 独立公式 | 图/表位图 | 其中表位图 |
|---|---|---|---|---|---|---|
| 01 | chapter08 | 53 | 0 | 0 | 0 | 0 |
| 02 | chapter09 | 111 | 0 | 4 | 5 | 0 |
| 03 | chapter10 | 419 | 0 | 196 | 19 | 3 |
| 04 | chapter11 | 240 | 0 | 43 | 27 | 8 |
| 05 | chapter12 | 294 | 0 | 64 | 33 | 12 |
| 06 | chapter13 | 482 | 0 | 231 | 20 | 7 |
| 07 | chapter14 | 200 | 0 | 66 | 16 | 5 |
| 08 | chapter15 | 114 | 0 | 21 | 15 | 3 |
| 09 | chapter16 | 161 | 0 | 20 | 15 | 8 |
| 10 | chapter17 | 87 | 0 | 10 | 8 | 4 |

结论：**没有空译块**；公式与图表都在。风险在于图表是位图：表内数字不能被可靠检索，必须看原图并回 PDF 复核。第 4 章的 27 张图、8 张表与用户抽查一致。

### 读译本的已知坑

1. `scripts/extract.py` 不抽取 `div.math-display`，因此“由下式给出”后面会看起来是空白；公式在 HTML 里，需另读或回 PDF。
2. 部分表格整体是位图，译本的文字层里没有表内数字；不能只 grep 文本。
3. 译本 `p.N` 是物理页；第 1 章 `p.16` 对应印刷页 1，不能直接写进讲义。
4. 目录页（chapter06）的章节页码是印刷页，可直接用；正文 meta 的页码不是。

### 长章处理

- 第 3 章：印刷页 29–76（48 页），按 3.1 基础统计 / 3.2 频率学派 / 3.3 生存分析 / 3.4 贝叶斯 / 3.5 MCMC 五个学习单元写在同一讲。
- 第 6 章：印刷页 159–221（63 页），按 6.1–6.2 / 6.3 / 6.4–6.5 / 6.6 / 6.7 / 6.8–6.9 六个单元写在同一讲。
- **不擅自拆成多讲**；若用户另行指定再改。

## 4. 环境与可复用件

| 项 | 状态 |
|---|---|
| 输出目录 | `/Users/lerist/work/翻译/claude tutorial/clinical-trial-design-adaptive-methods/` |
| Python | 3.x；`mistune 3.3.2` 已安装 |
| R | 4.6.0 (2026-04-24) 已安装 |
| Node | 可用（用于在写页面前单测 `assets/clinical.js`） |
| 浏览器验收 | `/Applications/Google Chrome.app/Contents/MacOS/Google Chrome --headless=new` |
| 复用 | `build.py`、`templates/chapter.html`、`assets/style.css`、`assets/app.js`、`assets/katex/` 来自 `group-sequential-adaptive-methods`，已按本书改品牌、页脚与主色 |
| 主色 | 深松绿 `#2f5d46`（暗色主题 `#8fc4a3`），与其他教程的梅紫/靛蓝/青绿区分 |
| 新建 | `assets/clinical.js`（分布、随机数、Chart、Beta-Binomial 后验与预测概率） |
| 数据 | `data/` 暂空；每讲只放该讲实际用到的 CSV，并标注“教学构造”或“原书数据” |

## 5. 脚手架文件清单

- `build.py` — Markdown → HTML；自动跳过未写源稿，更新 index 图表计数。
- `templates/chapter.html` — 已改书名、品牌、脚本入口 `assets/clinical.js`、页脚。
- `assets/style.css` — 已换深松绿主色与中性底色。
- `assets/app.js` — KaTeX、主题、侧栏、滚动高亮、复习清单记忆；localStorage 键改为 `ctd-*`。
- `assets/clinical.js` — 新写；Chart 类与通用数值层复用已验证实现，贝叶斯基础量为本书新写。
- `chapters.json` — 11 条。
- `progress.json` — 11 讲全部 `material_ready`；`next_chapter_to_generate = null`。
- `index.html`、`README.md`、`src/00-plan.md` — 本步交付。

## 6. 当前进度

- 00–10 讲已全部生成并构建：`00-plan.html`、`01-introduction.html`、`02-fundamentals.html`、`03-frequentist-bayesian.html`、`04-phase1-design.html`、`05-phase2-design.html`、`06-phase3-design.html`、`07-adaptive-randomization.html`、`08-late-onset-toxicity.html`、`09-drug-combination.html`、`10-targeted-therapy.html`。
- 10 讲验收：KaTeX 0 error、无字面加粗标记、id 无重复、3 张交互图、13 个 `<details>` 练习、无死链。`code/chapter-10.R` 已运行（R 4.6.0，0.009 s）。
- `progress.json`：00–10 均为 `material_ready`；`next_chapter_to_generate = null`。全书正文 10 章、教程 11 讲完成。
- 没有 `studied_on` / `mastery_evidence`；掌握状态等用户作答后再填。
