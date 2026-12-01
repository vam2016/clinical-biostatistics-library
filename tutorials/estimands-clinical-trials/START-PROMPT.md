# 新对话开场提示词

把下面整段复制到新对话的第一条消息。

---

我要开始新书：**《Estimands in Clinical Trials: A Practical Guide》**
（J. Wei, L. Meng, F. Bretz, F. Chen, J. Wang 编，Springer, 2025）。

请使用 `biostat-book-tutorial` skill，按项目 `AGENTS.md` 的流程执行。

## 位置

- 原文 PDF：`/Users/lerist/work/翻译/books/Estimands in Clinical Trials A Practical Guide/Estimands in Clinical Trials A Practical Guide.pdf`（483 页）
- 中文译本：`/Users/lerist/work/翻译/books/Estimands in Clinical Trials A Practical Guide/中文译本/`（34 个 HTML）
- 输出目录：`/Users/lerist/work/翻译/claude tutorial/estimands-clinical-trials/`

## 已完成的前期工作

输出目录里已有脚手架和一份 `SCAFFOLD.md`，**先读它**。要点：

- `build.py`、`assets/app.js`、`assets/katex/`、`assets/style.css`、`templates/chapter.html`
  已就位，可直接用，不需要重写。
- `assets/estimands.js` 和 `assets/data.js` 是**草稿**，文件头写明了它们未经原书正文驱动。
  请先读第 2 章与第 15–20 章，再决定改写、保留还是删除；不要因为"已经写好了"而迁就。
- `SCAFFOLD.md` 里有已核对的 34 个 HTML 到真实章节的映射表。请复核后直接建
  `chapters.json`，不要重新猜章号。注意 `chapter01.html` 是封面，`chapter07.html` 才是第 1 章。

## 已核实的事实

- 中文译本 **23 章全部译完**（各章显示"已译 n/n"），不需要补译。
- 全书结构：5 个部分、23 章正文、Index。正文从印刷页 3 开始。
- PDF 物理页与印刷页码有偏移，且逐章变化（印刷 3 = PDF 19，印刷 115 = PDF 125，
  印刷 301 = PDF 303，印刷 405 = PDF 404）。**引用页码一律用印刷页码。**
  用 skill 的 `scripts/page_offset.py` 可重建偏移表。
- R 4.6.0 已装 `survival`、`nlme`、`lme4`、`boot`、`MASS`、`mvtnorm`、`numDeriv`、
  `ggplot2`、`dplyr`、`tidyr`、`data.table`、`tidyverse`；
  **未装** `mice`、`mmrm`、`geepack`、`emmeans`、`sandwich`、`clubSandwich`、`metafor`、
  `maxLik`、`estimatr`、`riskRegression`、`cmprsk`、`frailtypack`、`spef`。
  这本书的核心方法大多落在未装的包里——要么先装，要么手写实现并在讲义中注明，
  绝不能写"运行结果"却没跑。

## 第一步要做什么

1. 读 `AGENTS.md`、`tutorial/学习计划.md`、`SCAFFOLD.md`。
2. 用 skill 的 `scripts/extract.py` 读完整的前言（`chapter03.html`）与引言（`chapter02.html`），
   确认这本书的定位、读者假设与写作范围。
3. 复核章节映射，建立 `chapters.json`、`progress.json`、`README.md`、`index.html`。
4. 生成 **00 讲（学习规划与工作流）**，然后停下来让我看。

## 约束

- 不要改动 `books/` 下的任何文件，也不要动 `pdf-pipeline/`。
- 每次只生成一个完整真实章节；我说"继续"再往下走。
- 读完整当章中英内容再动笔；英文核对译文歧义；重要公式与表格回查 PDF。
- 没核验就如实说没核验；复现不出就如实列出差异，不要凑数。
- 进度只标 `material_ready`，掌握状态等我实际作答后再更新。
