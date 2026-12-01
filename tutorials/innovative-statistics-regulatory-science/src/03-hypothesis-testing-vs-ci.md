# 第 3 章　假设检验与置信区间

> 第 2 章在 2.4.3 留下一个没有拆开的结：FDA 对新药常用 **95% CI**，对仿制药/生物类似药常用 **90% CI**；作者说 TST 与 TOST「都是 size-α 检验」，所以监管标准并没有不同。但这个说法与「90% 看起来比 95% 宽松」的直觉冲突。第 3 章的任务就是把这两件事拆开：**点假设 vs 区间假设**是两套问题，**假设检验 vs 置信区间**是两套推断语言；只有当区间与检验的对应关系被写清楚时，「95% 与 90%」才不再像双重标准。
>
> 本章印刷 65–92 / PDF 88–115，其中 Appendix 在印刷 91–92（PDF 114–115）。译本 `chapter10.html`。原书有 14 幅图、12 张表；本讲只重画 **3 幅教学图**，其余以表格转录与文字说明为主。原书没有随书数据或程序；`code/chapter-03.R` 是教学实现，不是原书代码/SAS 输出。

**建议分三遍读**：第一遍读 3.1–3.2（争议是什么、点假设与区间假设各在检验什么）；第二遍读 3.3–3.4（多个参比的成对比较与同时置信区间、TOST 与四类 CI 的对应）；第三遍读 3.5–3.6 与附录（模拟证据、二分类、样本量、2×2 交叉设计的方差分解）。3.4.2 的「显著性水平 vs 检验规模」是全章最容易读错的一节；如果第一次没读懂，先看本讲 3.4.2.2 的「覆盖率—水平—规模」三层区分，再回原文。

**图号提醒**：本讲的**图 3.1–3.3 是教程重画的教学图**，与原书图 3.1–3.2 不对应；凡引用原书图，一律写「原书图 X」。**表 3.1–3.5 是原书表格的转录**；表 3.6–3.10 只转录关键列并注明省略，补充表标为「补充表 3-A」等。

## 学习目标

学完这一讲，你应该能：

1. 写出点假设 (3.1) 与区间假设 (3.2)–(3.5)，说清「检验相等」与「检验等价/相似」的决策对象不同；
2. 说明 TST 在 α 水平上与 $(1-\alpha)\times100\%$ CI 的对应，以及 TOST 与 $(1-2\alpha)\times100\%$ CI 的对应；
3. 解释「两者都是 size-α」为什么不等于「两种监管标准一样严」，并能用检验效能与假设方向说明差别；
4. 说出「无定论概率」的定义、4% 的算术，以及作者「区间假设克服无定论」这一说法的边界；
5. 描述多个参比下的成对比较法，复述 ODAC 2017 对它的两条批评；
6. 用表 3.1–3.4 说明 Example 1（假阴性）与 Example 2（假阳性），并说出三种同时置信区间版本的保守性差异；
7. 复算表 3.2/3.4 的 EAC 与 90% CI，指出书中实际用的是「参考组 SD 当作已知 σ + z 分位数」，而不是两组合并 SD 的 t 区间；
8. 写出 CI_W、CI_L、CI_E、CI_2α 四个区间，区分**覆盖率、显著性水平、检验规模**三个概念；
9. 说明为什么 $(1-2\alpha)$ CI 可以产生 level-α 检验，以及 $T_W,T_L,T_E,T_{2\alpha}$ 的规模关系；
10. 说出 $CI_W\supset CI_L\supset CI_E\supset CI_{2\alpha}$ 成立的条件，并给出一个不成立的数值反例；
11. 写出式 (3.10) 的效能排序，说明哪些等号是操作等价、哪些严格不等号依赖 $\alpha_1,\alpha_2$ 的选择；
12. 读懂表 3.6–3.8 的模拟设计，说出 90%CI_L/E/W 的 I 类错误为什么膨胀到 6%–9%，哪些方法把错误率控制在 5% 附近；
13. 描述二分类应答的式 (3.11) 与 Adjusted Wald/Tango 的比较，说明小样本下 TOST 与 CI 方法并不同时等价；
14. 写出 2×2 交叉设计附录的模型、$\tau^2$、$\hat\nu$、$\hat\tau^2$、$c$ 与 90% CI，并能用一组教学数据复算；
15. 识别本章的符号与口径问题：$t_\alpha$ 的两种用法、把 CI_L/E 称为 1−α 区间、GMR 与 $\mu_T/\mu_R$ 不一致、表号误引、序列编号冲突。

## 先修检查

这一讲假定你已经掌握第 1–2 讲的假设检验与区间语言，以及基本的 t 分布与交叉设计记号。下面八项里哪一项不熟，先补哪一项。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 点假设与双侧检验 | 第 01 讲 1.2 | $H_0:\mu_T=\mu_R$ vs $H_a:\mu_T\ne\mu_R$；双侧α/2尾 |
| I/II 类错误与效能 | 第 01 讲 1.2.3–1.2.4 | α 是 H0 真时拒绝概率；效能是 Ha 真时正确拒绝概率 |
| size 与 level | 第 02 讲 2.4.3、本讲 3.4.2.2 | size 是 sup 拒绝概率；任何大于 size 的数是 level |
| 置信区间与检验的对应 | 第 02 讲 2.4.3 | 95% 双侧 CI 与双侧 5% 检验对应；90% CI 与两个单侧 5% 对应 |
| t 分布与分位数 | 概率论基础 | $t_{\alpha,\nu}$ 是上 α 分位数；df 随设计变化 |
| 两样本与配对比较 | 第 02 讲 2.5.4 | 平行设计用两样本 t；交叉设计用配对差 |
| 2×2 交叉设计 | 第 2 章附录 | 两个序列、两个时期、无 carryover；受试者随机效应 |
| 生物等效限 | 第 02 讲 2.5 | 比值 0.80–1.25；对数尺度 ±0.2231 |

**术语约定**：本讲按译本把 **size** 译「检验规模」，把 **level** 译「显著性水平」，把 **power** 译「检验效能」。注意「水平为 α 的检验」不等于「规模等于 α」：前者只要求 size ≤ α，后者要求等于 α。这个区别是 3.4.2 的核心。

## 3.1 引言：95% 与 90% 的争议

（印刷 65–66 / PDF 88–89）

### 表面上的双重标准

对新药的安全性与有效性评价，FDA 常用 $(1-\alpha)\times100\%$ CI；对仿制药的生物等效性与生物类似药的相似性，常用 $(1-2\alpha)\times100\%$ CI。若 $\alpha=5\%$，前者是 **95% CI**，后者是 **90% CI**。过去十年，FDA 因此被质疑：新药用的是 5% 的 I 类错误，仿制药/生物类似药却用 10%，是不是对后者更宽松？

作者认为，这个争议「很可能来自把假设检验与置信区间两套概念混用」。他给出两条根本差异：

1. **点假设 vs 区间假设**：新药检验的是相等性点假设，仿制药/生物类似药检验的是等效性/相似性区间假设；
2. **假设检验 vs 置信区间**：假设检验关注**效能分析**（II 类错误），置信区间关注**精密度分析**（I 类错误），两者的样本量逻辑不同。

FDA 推荐的方法分别是：新药用<strong>双侧检验（TST）</strong>检验点假设；仿制药/生物类似药用<strong>两单侧检验（TOST）</strong>检验区间假设。问题在于，**即使都在假设检验框架下，结果又常常被用置信区间来解读**，而这两种解读并不总是操作等价。于是申办方与审评者都会问：什么时候用 90%，什么时候用 95%？

### 本章路线

- **3.2** 分别介绍点假设检验与区间假设检验；
- **3.3** 介绍置信区间法，包括单一参比与多个参比（成对比较、同时置信区间、两个例子）；
- **3.4** 讨论 TOST 与 CI 法的关系，重点是 $(1-\alpha)$ vs $(1-2\alpha)$、水平 vs 规模、四类 CI 的规模；
- **3.5** 在假设检验框架下比较 TOST 与 90%/95% CI 的效能，含连续与二分类模拟；
- **3.6** 样本量要求；
- **3.7** 结语；
- **Appendix** 给出 2×2 交叉设计的模型与区间公式。

**本讲先给结论**（后面各节再证明）：90% CI 不是「放宽的 95%」，它是 TOST 的两个单侧 5% 检验所对应的区间；95% 与 90% 的差别来自**假设不同**（点 vs 区间），而不是监管机构对两类产品采用了两个不同的 α 门槛。两者都控制 size-α，但「都控制 α」不等于「效能、假设与决策含义相同」。

## 3.2 假设检验

（印刷 66–69 / PDF 89–92）

### 3.2.1 点假设检验

设 $\mu_T$、$\mu_R$ 分别是试验产品与参比产品的总体均值。检验相等性的点假设是：

$$
H_0:\ \mu_T=\mu_R
\quad\text{vs.}\quad
H_a:\ \mu_T\ne\mu_R .
\tag{3.1}
$$

对 (3.1)，通常做 $\alpha=5\%$ 水平的**双侧检验（TST）**。拒绝 H0 的结论是「$\mu_T$ 与 $\mu_R$ 有统计学显著差异」。在新药临床评价中，样本量通常按「检出临床有意义差异」的效能来选，而不是按区间宽度来选。

作者指出：**TST 在 α 水平上与 $(1-\alpha)\times100\%$ CI 等价**。因此实践中常把点假设检验与 CI 法混用。但两者的样本量计算不同：点假设检验按效能（II 类错误）算，CI 法按精密度（I 类错误）算，所需样本量可能差很多。

**教学补充**：这里的「等价」指**决策等价**——TST 拒绝 H0 当且仅当 $(1-\alpha)$ CI 不含 0。它不表示两种方法给出同样的信息：CI 还给出差值的方向与精密度，TST 只给二元结论。把「决策等价」误读成「两套方法可以互换」是后文许多混淆的起点。

### 3.2.2 区间假设检验

对仿制药的生物等效性或生物类似药的相似性，检验的是**区间假设**。定性写法是：

$$
H_0:\ \text{Bioinequivalence or dissimilarity}
\quad\text{vs.}\quad
H_a:\ \text{Bioequivalence or similarity}.
\tag{3.2}
$$

定量写法用等效限 $\delta>0$：

$$
H_0:\ \mu_T-\mu_R\le -\delta\ \text{or}\ \mu_T-\mu_R\ge \delta
\quad\text{vs.}\quad
H_a:\ -\delta<\mu_T-\mu_R<\delta .
\tag{3.3}
$$

它可拆成两个单侧假设：

$$
\begin{aligned}
H_{01}&:\ \mu_T-\mu_R\le -\delta
&\text{vs.}\quad H_{a1}&:\ -\delta<\mu_T-\mu_R;\\
H_{02}&:\ \mu_T-\mu_R\ge \delta
&\text{vs.}\quad H_{a2}&:\ \mu_T-\mu_R<\delta .
\end{aligned}
\tag{3.4}
$$

对 (3.4)，FDA 推荐 **TOST**（Schuirmann, 1987; FDA, 2003b）：先在一侧检验「试验产品是否劣于参比」，再在另一侧检验「试验产品是否优于参比」。两个单侧检验都拒绝，才拒绝 H0、判等价/相似。

若先做对数变换，FDA 对 PK 应答推荐等效限取比值 0.80–1.25。于是 (3.3) 写成：

$$
H_0:\ \frac{\mu_T}{\mu_R}\le -0.8\ \text{or}\ \frac{\mu_T}{\mu_R}\ge 1.25
\quad\text{vs.}\quad
H_a:\ 0.8<\frac{\mu_T}{\mu_R}<1.25 .
\tag{3.5}
$$

> **原书问题（第 30 条）**：式 (3.5) 的下限写成 $\mu_T/\mu_R\le -0.8$，多了一个负号。比值若为正，正确写法是 $\mu_T/\mu_R\le 0.8$。这个负号没有数学意义，但会误导读者以为区间跨过 0。后文一律按 $0.8$ 理解。
>
> **原书问题（第 31 条）**：3.2.2 的正文说「等效限取 $\delta=0.8$」，但 (3.3) 的 $\delta$ 是**差值**限，0.8 是**比值**下限；两者不是同一个尺度的量。对数变换后，比值的 0.8/1.25 对应差值尺度的 $\log 0.8=-0.2231$ 与 $\log 1.25=0.2231$。引用时应写「比值限 0.8–1.25」，不要写「$\delta=0.8$」。

**为什么 TOST 的 size 是 α 而不是 2α**：H0 是两个单侧假设的**并集**，拒绝 H0 要求**两个**单侧检验同时拒绝。在 H0 的边界上（例如 $\mu_T-\mu_R=-\delta$），只有一侧的拒绝概率可能达到 α，另一侧的拒绝概率趋近 0；因此总拒绝概率（size）不超过 α。这一点 Chow and Shao (2002b) 在书中被引用为「TOST 是 size-α 检验」的依据。**注意**：size-α 只说明 I 类错误受控，不说明 TOST 与 TST 的效能、假设或决策含义相同。

### 3.2.3 无定论概率

作者提出一个点假设检验的实践问题：**无定论概率（probability of inconclusiveness）**。通常我们在 $\alpha=5\%$ 拒绝 H0；有些研究者更喜欢 $\alpha=1\%$，并把 p 值落在 1% 与 5% 之间视为「无定论」。若 $z_{95\%}$ 与 $z_{99\%}$ 分别是 α=5% 与 α=1% 的临界值，则概率密度在这两个临界值之间的面积称为无定论概率。

**算术**：若按**单侧**口径，$z_{95\%}$ 以外的尾面积是 5%，$z_{99\%}$ 以外是 1%，两者之间的面积是 $5\%-1\%=4\%$。若按**双侧**口径，每侧尾面积分别是 2.5% 与 0.5%，两块「无定论」区域合计也是 $2\times(2.5\%-0.5\%)=4\%$。所以无论单双侧，**「p 在 1% 与 5% 之间」的概率约为 4%**；原书没有说明 z 的分位口径，引用时要补一句。

> **原书问题（第 32 条）**：z95%/z99% 未注明单侧还是双侧；「面积」也没给数值。读者容易把 4% 误算成 2% 或 1%。本讲按上面的算术给出 4%。

作者随后说：「区间假设检验以某种方式克服了无定论问题。」他的论证是：若只看 (3.4) 的一侧（非劣效性），那实际上是在检验「劣效性」的点假设；拒绝它就得到非劣效性。非劣效性概念包含等效与优效，但**检验非劣效性并不等于检验等效/相似**；所以检验等效/相似仍要用 TOST。

**教学评注（不是原书结论）**：TOST 并没有「消除」无定论，它只是把无定论从「p 值 1%–5% 的灰色带」搬到了「CI 跨过某个等效限」的区域。一个 90% CI 部分落在 (0.8, 1.25) 内、部分在外，就是 TOST 的无定论状态。作者说「 overcame the issue」是立场，不是定理；读的时候要把它与 3.4.2 的 size/level 讨论分开。

## 3.3 置信区间法

（印刷 69–76 / PDF 92–99）

### 3.3.1 单一参比的置信区间法

对新药，常见的写法是把 (3.1) 改写成比值形式：

$$
H_0:\ \mu_T/\mu_R=1
\quad\text{vs.}\quad
H_a:\ \mu_T/\mu_R\ne 1 .
\tag{3.6}
$$

拒绝 H0 后，再用 $(1-\alpha)\times100\%$ CI 评估差值的大小与精密度。作者再次强调：TST 与 $(1-\alpha)$ CI 等价，所以实践中常用 CI 代替点假设检验。**但样本量逻辑仍不同**：TST 按效能算，CI 按精度算。

**教学补充**：比值假设 (3.6) 需要 $\mu_R>0$；若 $\mu_R$ 可能为 0 或负，比值没有定义。书中默认 PK 应答为正，所以没有写这个条件。做对数变换后，比值假设变成差值假设，条件自动满足（$\log\mu_T-\log\mu_R$）。

### 3.3.2 多个参比的置信区间法

#### 成对比较

在比较性临床试验中，可能有多个对照/参比。例如生物类似药研究里，可能同时有美国许可的参照产品（US）与欧盟批准的参照版本（EU）。成对比较法会做**三个比较**：试验品 vs US、试验品 vs EU、US vs EU。

作者指出，这个方法「听起来合理」，但在 **2017 年 7 月 13 日** 的肿瘤药物顾问委员会（ODAC）会议上，审查 Avastin 与 Herceptin 的生物类似药时，被专家组批评了两点：

1. **每一次成对比较都只用了三组数据的一部分**，精度与可靠性不足；
2. 分析相似性的等效标准依赖**参照产品的变异度**，三次比较用了**不同的等效标准**，可能给出不一致的相似性结论。

#### 同时置信区间

ODAC 建议考虑**同时置信区间（simultaneous confidence interval）**：利用全部三组数据、使用一致的等效标准。Zheng et al. (2019) 在平行组设计下、基于 fiducial 推断提出了三个版本：**original（原始版）**、**integrated（整合版）**、**least favorable（最不利版）**（另见 Chow, 2018）。

模拟结果显示：original 与 integrated 的效能显著高于成对比较，且能控制 I 类错误；least favorable 的效能最小，但更能控制 I 类错误，因而更保守、适合避免假阳性。

#### Example 1：假阴性

设定：US、EU、T 三个产品均服从正态、方差相等；真实均值分别为 **99、101、100**，真实标准差均为 **6**；每组抽 10 个样本；另外从 US、EU 总体各抽 10 个样本，用来获得「真实」标准差的估计；允许的 I 类错误为 **0.1**（对应 90% CI 的两侧各 5%）。三次成对比较分别以 US、US、EU 为参照。数据见表 3.1，散点见原书图 3.1（本讲图 3.1 是重画）。

| 组 | Lot 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| US | 102.13 | 102.07 | 92.69 | 92.09 | 96.99 | 101.83 | 95.15 | 102.72 | 95.02 | 103.45 |
| EU | 102.93 | 95.29 | 100.21 | 105.77 | 100.87 | 100.72 | 98.33 | 108.55 | 97.74 | 102.46 |
| T | 96.70 | 101.63 | 110.70 | 89.96 | 98.25 | 105.39 | 101.13 | 103.91 | 90.92 | 102.99 |
| US (ref) | 104.38 | 99.39 | 102.71 | 103.81 | 95.35 | 102.41 | 97.56 | 101.56 | 95.10 | 99.96 |
| EU (ref) | 101.39 | 104.90 | 98.09 | 98.32 | 101.82 | 107.23 | 83.62 | 100.30 | 106.98 | 98.52 |

**表 3.1**（原书印刷 72 / PDF 95）：Example 1 的三组随机样本；`ref` 两行用于获得「真实」标准差。

结果（表 3.2）：成对比较 EU vs US 的 90% CI 为 **(0.42, 5.33)**，超过等效接受标准（EAC）**5.01**，判 **Fail**；T vs US 的 90% CI 为 **(−0.72, 4.20)**，EAC 5.01，Pass；T vs EU 的 90% CI 为 **(−6.08, 3.82)**，EAC 10.09，Pass。于是成对法**未能拒绝**「EU 与 US 不够相似」这个零假设，尽管真实均值 99 vs 101、真实标准差 6，相似性本应成立。这是**假阴性**。

同时置信区间：original 的 fiducial probability 0.92、integrated 0.92，二者都判 Pass；least favorable 0.79，判 Fail。所以「两个版本能拒绝三个零假设、least favorable 不能」。

**表 3.2**（原书印刷 73 / PDF 96）：成对比较 vs 同时置信区间（Example 1）。

| 比较 | 均值差 | 90% CI | EAC | 成对判定 | 方法 | Fiducial prob. | Type I 90% CI | Type II 90% CI | 同时判定 |
|---|---|---|---|---|---|---|---|---|---|
| EU vs US | 2.87 | (0.42, 5.33) | 5.01 | Fail | Original | 0.92 | (−4.51, 4.51) | (−4.79, 4.79) | Pass |
| T vs US | 1.74 | (−0.72, 4.20) | 5.01 | Pass | Integrated | 0.92 | (−4.51, 4.51) | (−4.84, 4.84) | Pass |
| T vs EU | −1.13 | (−6.08, 3.82) | 10.09 | Pass | Least Favorable | 0.79 | NA | (−4.15, 4.15) | Fail |

Table 3.2 的脚注：相似性界值 = $1.5\sigma_R$。

#### Example 2：假阳性

设定：真实均值改为 **95、105、100**，真实标准差仍为 6；每组 10 个样本，另抽两组参考样本；I 类错误仍为 0.1。数据见表 3.3，散点见原书图 3.2（本讲图 3.1 重画）。

| 组 | Lot 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| US | 96.41 | 101.81 | 100.58 | 90.98 | 88.06 | 108.19 | 95.49 | 105.62 | 99.98 | 100.66 |
| EU | 94.13 | 119.26 | 106.72 | 99.86 | 101.54 | 101.33 | 105.83 | 112.27 | 94.25 | 93.75 |
| T | 100.46 | 95.53 | 107.85 | 106.19 | 112.90 | 95.75 | 99.85 | 101.27 | 97.50 | 97.32 |
| US (ref) | 89.81 | 105.22 | 95.79 | 93.76 | 95.01 | 96.70 | 104.06 | 98.06 | 90.52 | 88.88 |
| EU (ref) | 94.19 | 100.15 | 104.23 | 116.74 | 103.17 | 109.69 | 106.76 | 118.46 | 104.73 | 106.25 |

**表 3.3**（原书印刷 74 / PDF 97）：Example 2 的三组随机样本。

结果（表 3.4）：三次成对比较的 90% CI 全部落在 EAC 内——EU vs US (0.02, 8.21) vs EAC 8.36；T vs US (−1.41, 6.78) vs 8.36；T vs EU (−6.74, 3.88) vs 10.83。成对法**错误地判相似**。同时置信区间中，original 的 fiducial probability 0.94、integrated 0.95，也错误地判相似；least favorable 0.79，正确地判不相似。这是**假阳性**。

**表 3.4**（原书印刷 75 / PDF 98）：成对比较 vs 同时置信区间（Example 2）。

| 比较 | 均值差 | 90% CI | EAC | 成对判定 | 方法 | Fiducial prob. | Type I 90% CI | Type II 90% CI | 同时判定 |
|---|---|---|---|---|---|---|---|---|---|
| EU vs US | 4.12 | (0.02, 8.21) | 8.36 | Pass | Original | 0.94 | (−6.48, 6.48) | (−7.63, 7.63) | Pass |
| T vs US | 2.68 | (−1.41, 6.78) | 8.36 | Pass | Integrated | 0.95 | (−6.38, 6.38) | (−7.72, 7.72) | Pass |
| T vs EU | −1.43 | (−6.74, 3.88) | 10.83 | Pass | Least Favorable | 0.84 | NA | (−6.60, 6.60) | Fail |

#### 复算：书中的 90% CI 是怎么算的

本讲用表 3.1/3.3 的数据复算，发现一个原书没有明说的细节：**表 3.2/3.4 的 90% CI 不是两组合并 SD 的 t 区间，而是把参照组的样本 SD 当作已知 σ、用 z(0.95)=1.645 算出的区间**。以 Example 1 为例：

- US(ref) 的样本 SD = **3.346**，EAC = $1.5\times3.346=5.019\approx5.01$（书中 5.01）；
- EU vs US：均值差 2.87，参考组 US 的 SD 3.346，区间半宽 $1.645\times3.346\times\sqrt{2/10}=2.455$，CI = (0.41, 5.33)，书中 (0.42, 5.33)；
- T vs US：均值差 1.74，同一参考 SD，CI = (−0.72, 4.21)，书中 (−0.72, 4.20)；
- T vs EU：均值差 −1.13，参考组 EU 的 SD 6.726，半宽 $1.645\times6.726\times\sqrt{2/10}=4.95$，CI = (−6.08, 3.82)，书中一致。

Example 2 同样：US(ref) SD 5.571，EU(ref) SD 7.222，EAC 8.36/10.83；用 z 与参考 SD 得到的 CI 与表 3.4 一致。**若用两组合并 SD 的 t 区间，区间会明显更宽，无法与书中数值对上**（例如 EU vs US 会得到约 (−0.4, 6.1)）。

> **复现说明（不是错误）**：书中把「另抽的参考样本」称为「真实标准差」，并在区间里把它当作已知 σ；这与 EAC = $1.5\sigma_R$ 的做法一致。问题在于正文没有明确写「用 z 而不是 t」。读者若按两样本 t 复算，会对不上表，误以为书算错了。
>
> **原书问题（第 33 条）**：Example 1 的 EAC 复算为 5.02（$1.5\times3.346=5.019$），书中写 5.01；Example 2 的 8.36/10.83 完全一致。0.01 的差异是第二位小数的舍入/印刷问题，不影响判定，但说明表中数字不是从同一套四舍五入规则出来的。
>
> **原书问题（第 34 条）**：表 3.2/3.4 的「均值差」符号约定不一致。EU vs US 写 +2.87（EU−US），T vs US 写 +1.74（T−US），但 T vs EU 写 −1.13（T−EU）。三行合起来看，前两行是「后组减先组」，第三行是「先组减后组」。复算时按行内方向理解，不要假设统一约定。

#### 图 3.1：Example 1/2 的三组散点（原书图 3.1/3.2 的重新绘制）

原书图 3.1 与 3.2 是 US/EU/T 三组的 lot-by-lot 散点。下面的图用表 3.1/3.3 的数值重画，可切换两个例子，并选择一对比较查看均值差、参考 SD、EAC 与 90% CI。**这不是原书图片的复制，而是根据表中数字重绘的教学图**。

```html
<div class="viz" data-viz id="viz-03-scatter">
  <div class="viz-head">
    <p class="viz-title">图 3.1　Example 1/2 的三组散点（据表 3.1/3.3 重绘）</p>
    <p class="viz-sub">点按 lot 排列；US、EU、T 三组用不同颜色。切换例子与比较对，读出均值差、参考组 SD、EAC（1.5×SD）与 z-90% CI。数据是原书表 3.1/3.3 的转录，图是重绘，不是原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v3s-ex">例子</label>
        <select id="v3s-ex">
          <option value="1">Example 1（假阴性）</option>
          <option value="2">Example 2（假阳性）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v3s-cmp">比较</label>
        <select id="v3s-cmp">
          <option value="EU_US">EU vs US</option>
          <option value="T_US">T vs US</option>
          <option value="T_EU">T vs EU</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v3s-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v3s-readout"></div>
  </div>
</div>
<script>
(function () {
  var DATA = {
    "1": {
      US: [102.13,102.07,92.69,92.09,96.99,101.83,95.15,102.72,95.02,103.45],
      EU: [102.93,95.29,100.21,105.77,100.87,100.72,98.33,108.55,97.74,102.46],
      T:  [96.70,101.63,110.70,89.96,98.25,105.39,101.13,103.91,90.92,102.99],
      USref: [104.38,99.39,102.71,103.81,95.35,102.41,97.56,101.56,95.10,99.96],
      EUref: [101.39,104.90,98.09,98.32,101.82,107.23,83.62,100.30,106.98,98.52]
    },
    "2": {
      US: [96.41,101.81,100.58,90.98,88.06,108.19,95.49,105.62,99.98,100.66],
      EU: [94.13,119.26,106.72,99.86,101.54,101.33,105.83,112.27,94.25,93.75],
      T:  [100.46,95.53,107.85,106.19,112.90,95.75,99.85,101.27,97.50,97.32],
      USref: [89.81,105.22,95.79,93.76,95.01,96.70,104.06,98.06,90.52,88.88],
      EUref: [94.19,100.15,104.23,116.74,103.17,109.69,106.76,118.46,104.73,106.25]
    }
  };
  function mean(a) { var s = 0; for (var i=0;i<a.length;i++) s += a[i]; return s/a.length; }
  function sd(a) {
    var m = mean(a), s = 0;
    for (var i=0;i<a.length;i++) s += (a[i]-m)*(a[i]-m);
    return Math.sqrt(s/(a.length-1));
  }
  function init() {
    var host = document.getElementById("v3s-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var selEx = document.getElementById("v3s-ex");
    var selCmp = document.getElementById("v3s-cmp");
    var read = document.getElementById("v3s-readout");

    function draw() {
      var ex = DATA[selEx.value];
      var chart = new P.Chart(host, {
        height: 300,
        margin: { top: 20, right: 24, bottom: 46, left: 56 },
        xDomain: [0.5, 10.5], yDomain: [84, 122],
        xTickValues: [1,2,3,4,5,6,7,8,9,10], xTicks: 10,
        yTicks: 5,
        xFormat: function (v) { return String(v); },
        yFormat: function (v) { return String(v); },
        xLabel: "Lot", yLabel: "Value"
      });
      chart.setScales().axes();

      var groups = [
        { key: "US", color: "var(--series-1)", off: -0.18 },
        { key: "EU", color: "var(--series-2)", off: 0 },
        { key: "T",  color: "var(--series-3)", off: 0.18 }
      ];
      for (var g = 0; g < groups.length; g++) {
        var pts = [];
        for (var i = 0; i < 10; i++) pts.push([i + 1 + groups[g].off, ex[groups[g].key][i]]);
        chart.dots(pts, { color: groups[g].color, r: 3.6, ring: false });
      }
      /* 图例 */
      var lx = chart.W - chart.m.right - 116;
      for (var k = 0; k < groups.length; k++) {
        P.el("circle", { cx: lx, cy: 30 + k * 16, r: 4, fill: groups[k].color }, chart.plotG);
        chart.text(lx + 9, 30 + k * 16, groups[k].key, { size: 11, weight: 600 });
      }

      var cmp = selCmp.value;
      var parts = cmp.split("_");
      var testKey = parts[0], refKey = parts[1];
      var refSample = refKey + "ref";
      var d = mean(ex[testKey]) - mean(ex[refKey]);
      var s = sd(ex[refSample]);
      var eac = 1.5 * s;
      var hw = 1.645 * s * Math.sqrt(2 / 10);
      var lo = d - hw, hi = d + hw;
      var pass = Math.abs(d) + hw < eac;

      var msg = "";
      msg += "<b>Example " + selEx.value + "：" + testKey + " vs " + refKey + "</b><br>";
      msg += "均值：" + groups.map(function (g) { return g.key + "=" + mean(ex[g.key]).toFixed(2); }).join("，") + "。";
      msg += "<br>均值差 = <b>" + d.toFixed(2) + "</b>；参考组 " + refSample + " 的 SD = <b>" + s.toFixed(3) + "</b>，EAC = 1.5×SD = <b>" + eac.toFixed(2) + "</b>。";
      msg += "<br>按书中的 z 法（σ 取参考组 SD，z=1.645）：90% CI = <b>(" + lo.toFixed(2) + ", " + hi.toFixed(2) + ")</b>；";
      msg += pass ? "<b>落在 EAC 内（Pass）</b>。" : "<b>超出 EAC（Fail）</b>。";
      msg += "<br><span class='muted'>图是表 3.1/3.3 数据的重绘；CI 用参考组 SD 当作已知 σ，与表 3.2/3.4 的算法一致。</span>";
      read.innerHTML = msg;
    }
    selEx.addEventListener("change", draw);
    selCmp.addEventListener("change", draw);
    document.getElementById("viz-03-scatter").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

**读图提示**：先看 Example 1：EU 组在 lot 3 有 100.21、lot 8 有 108.55，US 组在 lot 3/4 有 92.69/92.09；两组均值只差 2.87，但参考 SD 只有 3.35，EAC 5.01，90% CI 的上限 5.33 刚好越过 EAC，于是成对法判 Fail。再看 Example 2：US 与 EU 的真实差是 10，但参考 SD 变大（5.57），EAC 8.36，90% CI 上限 8.21 恰好压在 EAC 内，于是成对法判 Pass。**同一个 10 的差，在一个例子里「不相似」、在另一个例子里「相似」，说明成对法的判定被参考组的变异度牵着走**——这正是 ODAC 批评的「不同比较用不同等效标准」。

## 3.4 两单侧检验与置信区间方法

（印刷 76–80 / PDF 99–103）

### 3.4.1 TOST 程序

设 $\mu_T$ 与 $\mu_S$ 分别是试验药与标准治疗（或阳性对照）的均值，$\delta>0$ 是临床重要差异的幅度。

**非劣效性**：

$$
H_0:\ \mu_T-\mu_S\le -\delta
\quad\text{vs.}\quad
H_a:\ \mu_T-\mu_S>-\delta .
$$

**优效性**：

$$
H_0:\ \mu_T-\mu_S\le \delta
\quad\text{vs.}\quad
H_a:\ \mu_T-\mu_S>\delta .
$$

**治疗等效性**：

$$
H_0:\ |\mu_T-\mu_S|\ge \delta
\quad\text{vs.}\quad
H_a:\ |\mu_T-\mu_S|<\delta .
\tag{3.7}
$$

本节聚焦 (3.7)，它也是生物等效性评价的核心。H0 是两个单侧假设的并集：

$$
H_{01}:\ \mu_T-\mu_S\ge \delta
\quad\text{and}\quad
H_{02}:\ \mu_T-\mu_S\le -\delta .
\tag{3.8}
$$

只有当 $H_{01}$ 与 $H_{02}$ **都被拒绝**时，才拒绝 H0。对正态、方差恒定的情形，TOST 的拒绝条件为：

$$
\frac{\bar y_T-\bar y_S+\delta}{se}>t_\alpha
\quad\text{and}\quad
\frac{\bar y_T-\bar y_S-\delta}{se}<-t_\alpha ,
\tag{3.9}
$$

其中 $t_\alpha$ 是相应自由度下中心 t 分布的**上 α 分位数**。两个不等式各定义一个 level-α 单侧检验。

**为什么两个单侧 5% 加起来不是 10%**：H0 在边界 $\mu_T-\mu_S=\delta$ 时，第二个不等式几乎不可能成立（$\bar y_T-\bar y_S-\delta$ 的均值约为 0，除以 se 后不会小于 $-t_\alpha$）；只有第一个不等式可能拒绝，其概率为 α。因此总拒绝概率（size）≤ α。这就是「TOST 是 size-α」的直观证明。

**图 3.2　TST 与 TOST 的判定尺**：下图把同一个观察差 $d$、标准误 $se$ 同时放进两个判定框架。上排是 TST：95% CI 不含 0 就拒绝相等；下排是 TOST：90% CI 完全落在 $(-\delta,\delta)$ 内才判等价。拖动 $d$、$se$、$\delta$，观察「显著」与「等价」何时给出不同结论。图中 t 分位数固定 df=40（$t_{0.975}=2.021$，$t_{0.95}=1.684$）。

```html
<div class="viz" data-viz id="viz-03-decision">
  <div class="viz-head">
    <p class="viz-title">图 3.2　TST 与 TOST 判定尺（教学图，不是原书图）</p>
    <p class="viz-sub">上排：TST 的 95% CI 与 0 比较；下排：TOST 的 90% CI 与 ±δ 比较。两排使用同一观察差与标准误，但检验的假设不同。t 分位数固定 df=40。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v3d-d">观察差 d</label>
        <input type="range" id="v3d-d" min="-0.40" max="0.40" step="0.005" value="0.12">
        <span class="ctl-val" id="v3d-d-val">0.12</span>
      </div>
      <div class="ctl">
        <label for="v3d-se">标准误 se</label>
        <input type="range" id="v3d-se" min="0.02" max="0.15" step="0.005" value="0.05">
        <span class="ctl-val" id="v3d-se-val">0.05</span>
      </div>
      <div class="ctl">
        <label for="v3d-del">等价限 δ</label>
        <input type="range" id="v3d-del" min="0.01" max="0.20" step="0.005" value="0.05">
        <span class="ctl-val" id="v3d-del-val">0.05</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v3d-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v3d-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v3d-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var dIn = document.getElementById("v3d-d");
    var seIn = document.getElementById("v3d-se");
    var delIn = document.getElementById("v3d-del");
    var dVal = document.getElementById("v3d-d-val");
    var seVal = document.getElementById("v3d-se-val");
    var delVal = document.getElementById("v3d-del-val");
    var read = document.getElementById("v3d-readout");
    var T975 = 2.0211, T95 = 1.6839;

    function draw() {
      var d = +dIn.value, se = +seIn.value, del = +delIn.value;
      dVal.textContent = d.toFixed(3);
      seVal.textContent = se.toFixed(3);
      delVal.textContent = del.toFixed(3);

      var ci95 = [d - T975 * se, d + T975 * se];
      var ci90 = [d - T95 * se, d + T95 * se];
      var tstReject = ci95[0] > 0 || ci95[1] < 0;
      var tostPass = ci90[0] > -del && ci90[1] < del;

      var chart = new P.Chart(host, {
        height: 250,
        margin: { top: 22, right: 24, bottom: 44, left: 52 },
        xDomain: [-0.55, 0.55], yDomain: [0, 1],
        xTicks: 6, yTickValues: [],
        xFormat: function (v) { return v.toFixed(2); },
        xLabel: "均值差 d"
      });
      chart.setScales().axes();

      /* 等价带（下排） */
      chart.rect(-del, 0.17, 2 * del, 0.20, { color: "var(--series-3)", opacity: 0.16, radius: 3 });
      chart.vline(-del, { color: "var(--series-3)", dash: "4 4", label: "−δ" });
      chart.vline(del, { color: "var(--series-3)", dash: "4 4", label: "δ" });
      chart.vline(0, { color: "var(--line-strong)", dash: "3 4" });

      /* 上排 TST */
      chart.text(8, 38, "TST（点假设）", { size: 11.5, weight: 700, color: "var(--series-1)" });
      chart.rect(ci95[0], 0.70, ci95[1] - ci95[0], 0.10,
        { color: "var(--series-1)", opacity: 0.55, radius: 3 });
      chart.text(chart.x(ci95[0]), chart.y(0.70) - 10, "95% CI (" + ci95[0].toFixed(3) + ", " + ci95[1].toFixed(3) + ")",
        { size: 10.5, color: "var(--series-1)" });

      /* 下排 TOST */
      chart.text(8, 168, "TOST（区间假设）", { size: 11.5, weight: 700, color: "var(--series-3)" });
      chart.rect(ci90[0], 0.26, ci90[1] - ci90[0], 0.10,
        { color: "var(--series-3)", opacity: 0.55, radius: 3 });
      chart.text(chart.x(ci90[0]), chart.y(0.26) - 10, "90% CI (" + ci90[0].toFixed(3) + ", " + ci90[1].toFixed(3) + ")",
        { size: 10.5, color: "var(--series-3)" });

      var msg = "";
      msg += "<b>TST：</b>95% CI = (" + ci95[0].toFixed(3) + ", " + ci95[1].toFixed(3) + ")；"
           + (tstReject ? "<b>不含 0，拒绝相等</b>。" : "<b>含 0，不拒绝相等</b>。");
      msg += "<br><b>TOST：</b>90% CI = (" + ci90[0].toFixed(3) + ", " + ci90[1].toFixed(3) + ")；"
           + (tostPass ? "<b>完全落在 (−δ, δ) 内，判等价</b>。" : "<b>未完全落在 (−δ, δ) 内，不能判等价</b>。");
      if (tstReject && !tostPass) {
        msg += "<br><b>关键：同一个 d，TST 说有差异，TOST 说不足以证明等价。</b>"
             + "这不是矛盾——两者检验的假设不同，结论的方向也不同。";
      }
      if (tstReject && tostPass) {
        msg += "<br><b>同时「显著」与「等价」：</b>当 δ 相对于 se 足够大时，两套标准可以同时满足；"
             + "但它们的含义仍不同（一个是差异不为 0，一个是差异落在临床上可接受的范围内）。";
      }
      msg += "<br><span class='muted'>图中 t 分位数固定 df=40；实际应用的 df 由设计决定。</span>";
      read.innerHTML = msg;
    }
    dIn.addEventListener("input", draw);
    seIn.addEventListener("input", draw);
    delIn.addEventListener("input", draw);
    document.getElementById("viz-03-decision").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

**读图提示**：把 $d=0.12$、$se=0.05$、$\delta=0.05$ 代入，95% CI 为 (0.019, 0.221)，不含 0；90% CI 为 (0.036, 0.204)，上限 0.204 超过 δ=0.05，所以 TST 拒绝相等、TOST 不能判等价。把 δ 拉到 0.2，90% CI 就落在 (−0.2, 0.2) 内，TOST 判等价。**δ 不是「显著性水平」的另一种写法，它是临床可接受范围的边界**；这就是点假设与区间假设的分水岭。

### 3.4.2 置信区间方法

对 (3.7)，书中给出四个常用区间（记 $\hat F=\bar y_T-\bar y_S$，$se$ 为其标准误）：

$$
\begin{aligned}
CI_W &= \big[\hat F-t_{\alpha_1}se,\ \hat F+t_{\alpha_2}se\big],\quad \alpha_1>0,\alpha_2>0,\alpha_1+\alpha_2=\alpha;\\
CI_L &= \big[-|\hat F|-t_\alpha se,\ |\hat F|+t_\alpha se\big];\\
CI_E &= \big[\min(0,\hat F-t_\alpha se),\ \max(0,\hat F+t_\alpha se)\big];\\
CI_{2\alpha} &= \big[\hat F-t_\alpha se,\ \hat F+t_\alpha se\big].
\end{aligned}
$$

- $CI_W$：Westlake 对称置信区间（Westlake, 1976）；
- $CI_L$：由 $|\mu_T-\mu_S|$ 的置信区间导出（Liu, 1990）；
- $CI_E$：Hsu (1984) 与 Bofinger (1985, 1992) 的扩展置信区间；
- $CI_{2\alpha}$：经典 $(1-2\alpha)\times100\%$ 区间。

书中指出：TOST 在 α 水平上等价于 **$CI_{2\alpha}$ 落在 $(-\delta,\delta)$ 内**。因此 TOST 与 CI 法在操作上相同。

#### 3.4.2.1 1−α 还是 1−2α

书里说：$CI_W,CI_L,CI_E$ 是 $1-\alpha$ 区间，$CI_{2\alpha}$ 是 $1-2\alpha$ 区间。于是产生两个问题：应用 CI 法时该用 1−α 还是 1−2α？为什么 1−2α 区间反而产生 level-α 检验？

Berger and Hsu (1996) 指出：「size-α 生物等效检验一般对应 $(1-2\alpha)\times100\%$ 置信集」是一个误解，应被放弃。理由是：用 $1-\alpha$ 区间保证相应检验是 level-α；用 $1-2\alpha$ 区间只能保证检验是 level-2α。**但这个理由与 $CI_{2\alpha}$ 实际产生 level-α 检验的事实冲突**。要解开冲突，必须区分**显著性水平**与**检验规模**。

#### 3.4.2.2 显著性水平 vs 检验规模

设 $T$ 是一个检验程序。**规模（size）**定义为：

$$
\alpha_T=\sup_{P\text{ under }H_0}P(T\text{ rejects }H_0).
$$

任何 $\alpha_1\ge\alpha_T$ 都称为 $T$ 的**显著性水平（significance level）**。因此：

- 一个 level-α 的检验，也可以被称为 level-α₂（对任何 $\alpha_2>\alpha$）；
- 一个检验的规模可能小于它的名义水平；
- **规模是检验最小的可能水平**；任何比规模大的数（小于 1）都是它的显著性水平。

若目标是 α，必须先保证 $\alpha_T\le\alpha$（检验是 level-α），再尽量让 $\alpha_T=\alpha$；否则检验**过于保守**。

**关键结论**：$CI_{2\alpha}$ 的**覆盖率**是 $1-2\alpha$，但它对应的**检验规模**是 α。所以「用 1−2α 区间」与「检验是 level-α」并不矛盾——它们说的是两个不同的量：前者是区间覆盖概率，后者是 H0 下的最大拒绝概率。书中前面说「1−2α 区间只能保证 level-2α」，是把覆盖率和检验水平混为一谈；后面又说「$T_{2\alpha}$ 的规模是 α」，才是正确的。

> **原书问题（第 35 条）**：$t_\alpha$ 在 (3.9) 里是**单侧**上 α 分位数；在 $CI_L,CI_E,CI_{2\alpha}$ 的公式里又直接用 $t_\alpha$。若按同一定义，$CI_L/CI_E$ 作为双侧区间的覆盖率是 $1-2\alpha$，而书中称它们为 $1-\alpha$ 区间。若要让它们真是 $1-\alpha$ 区间，应把 $t_\alpha$ 换成 $t_{\alpha/2}$；但换掉后，它们与 TOST 的操作等价就不成立。**这不是排版错误，而是「区间覆盖率」与「检验水平」两个口径没有分开**。本讲按书中的公式（$t_\alpha$）计算，并在文字里注明其覆盖率是 $1-2\alpha$。

#### 3.4.2.3 不同区间的检验规模

书中断言：

$$
CI_W\supset CI_L\supset CI_E\supset CI_{2\alpha}.
$$

若四个检验分别为 $T_W,T_L,T_E,T_{2\alpha}$，则规模满足：

$$
\alpha_{T_W}\le\alpha_{T_L}\le\alpha_{T_E}\le\alpha_{T_{2\alpha}}.
$$

已知 $T_{2\alpha}$ 的规模是 α；Berger and Hsu (1996) 证明 $T_E$ 的规模也是 α（尽管 $CI_E$ 总比 $CI_{2\alpha}$ 宽）；$T_L$ 的规模也是 α（尽管 $CI_L$ 比 $CI_E$ 更宽）。书中给出 $T_L$ 的规模推导：

$$
\alpha_{T_L}
=\sup_{|\mu_T-\mu_S|\ge\delta}P(|\bar y_T-\bar y_S|+t_\alpha se<\delta)
=\max\left\{
\sup_{\mu_T-\mu_S=\delta}P(\cdots),\ 
\sup_{\mu_S-\mu_T=\delta}P(\cdots)
\right\}
=\alpha .
$$

而 $T_W$ 的规模是 $\max(\alpha_1,\alpha_2)$，通常小于 α（因为 $\alpha_1+\alpha_2=\alpha$ 且两者都为正）。所以 $T_W$（或 $CI_W$）在目标是 α 时**过于保守**，不推荐。

**包含关系的条件**：上面的链条并不是无条件成立的。把四个区间都放在**同一名义水平 90%**下（$CI_W$ 的 $\alpha=0.10$ 且等尾，$CI_L,CI_E,CI_{2\alpha}$ 的 $t_\alpha=t_{0.05}$），取 $d=-0.10$、$se=0.05$、df=30：

- $CI_W=(-0.1849,-0.0151)$；
- $CI_L=(-0.1849,0.1849)$；
- $CI_E=(-0.1849,0.0000)$；
- $CI_{2\alpha}=(-0.1849,-0.0151)$。

此时 $CI_{2\alpha}\subset CI_E\subset CI_L$ 成立，且等尾时 $CI_W=CI_{2\alpha}$；但 **$CI_L\subset CI_W$ 不成立**（$CI_L$ 的右端 0.1849 超出了 $CI_W$ 的右端 $-0.0151$）。原因是 $|d|=2se$ 大于 $t_{0.05}se=0.0849$，0 落在 $CI_L$ 之外，$CI_W$ 向负方向偏，$CI_L$ 向 0 方向展开，二者交叉而不是包含。若改按书中的 $\alpha=0.05$ 方案（$CI_W$ 用 $t_{0.025}=2.042$，$CI_L/E/2\alpha$ 用 $t_{0.05}=1.697$），$CI_W=(-0.2021,0.0021)$，结论相同：$CI_L\subset CI_W$ 仍不成立。

> **原书问题（第 36 条）**：书中写 $CI_W\supset CI_L\supset CI_E\supset CI_{2\alpha}$ 时没有给条件。这个链条只在 $|d|\le t_\alpha se$（0 落在 $CI_L$ 内）时成立；若 $|d|>t_\alpha se$，$CI_W$ 与 $CI_L$ 的包含方向会反过来。$CI_{2\alpha}\subset CI_E\subset CI_L$ 则不受此影响。引用这条链时，必须补上「0 落在 $CI_L$ 内」这个条件。

**偏倚性**：书中提醒，检验规模不是衡量检验好坏的唯一标准。TOST 是 size-α，但**有偏**：当 H0 为假时，拒绝概率（效能）可能低于 α。$T_E$ 与 $T_L$ 也有偏。Berger and Hsu (1996) 提出几乎无偏且一致更有效的检验；Brown et al. (1997) 提出无偏且一致更有效的检验，但都比 TOST 复杂。

**图 3.3　CI 家族的宽度与包含关系**：下图固定名义水平 90%（$CI_W$ 的 $\alpha=0.10$，$CI_{2\alpha}$ 的 $\alpha=0.05$）、$se=1$、$\delta=0.2$，拖动 $d/se$ 与 $\alpha_1$ 的份额，观察 $CI_W,CI_L,CI_E,CI_{2\alpha}$ 四条横条。注意：当 $\alpha_1=\alpha_2=5\%$ 时 $CI_W$ 与 $CI_{2\alpha}$ 完全相同；当 $|d|$ 较大时，$CI_W$ 与 $CI_L$ 的包含方向会反转。

```html
<div class="viz" data-viz id="viz-03-family">
  <div class="viz-head">
    <p class="viz-title">图 3.3　CI 家族：CI_W、CI_L、CI_E、CI_2α（教学图）</p>
    <p class="viz-sub">固定名义水平 90%（CI_W 的 α=0.10，CI_2α 的 α=0.05）、se=1、δ=0.2；拖动 d/se 与 CI_W 的 α₁ 份额。横条是四个区间，竖虚线是 ±δ。读数给出宽度与包含关系，并提示包含链的条件。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v3f-ratio">d / se</label>
        <input type="range" id="v3f-ratio" min="-2" max="2" step="0.05" value="-2">
        <span class="ctl-val" id="v3f-ratio-val">-2.00</span>
      </div>
      <div class="ctl">
        <label for="v3f-a1">α₁ 份额（CI_W 的 10% 尾）</label>
        <input type="range" id="v3f-a1" min="0.05" max="0.95" step="0.05" value="0.50">
        <span class="ctl-val" id="v3f-a1-val">50%</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v3f-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v3f-readout"></div>
  </div>
</div>
<script>
(function () {
  /* Acklam 逆正态近似 */
  function qnorm(p) {
    var a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
              1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00];
    var b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
              6.680131188771972e+01, -1.328068155288572e+01];
    var c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
             -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00];
    var d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
             3.754408661907416e+00];
    var pl = 0.02425, ph = 1 - pl, q, r;
    if (p <= 0) return -Infinity;
    if (p >= 1) return Infinity;
    if (p < pl) {
      q = Math.sqrt(-2 * Math.log(p));
      return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) /
             ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
    }
    if (p > ph) {
      q = Math.sqrt(-2 * Math.log(1 - p));
      return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) /
              ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
    }
    q = p - 0.5; r = q * q;
    return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q /
           (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1);
  }

  function init() {
    var host = document.getElementById("v3f-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var ratioIn = document.getElementById("v3f-ratio");
    var a1In = document.getElementById("v3f-a1");
    var ratioVal = document.getElementById("v3f-ratio-val");
    var a1Val = document.getElementById("v3f-a1-val");
    var read = document.getElementById("v3f-readout");
    var SE = 1, ALPHAW = 0.10, ALPHA2 = 0.05, DEL = 0.2;

    function draw() {
      var ratio = +ratioIn.value;
      var share = +a1In.value;
      ratioVal.textContent = ratio.toFixed(2);
      a1Val.textContent = Math.round(100 * share) + "%";
      var d = ratio * SE;
      var a1 = ALPHAW * share, a2 = ALPHAW * (1 - share);
      var q1 = qnorm(1 - a1), q2 = qnorm(1 - a2), q = qnorm(1 - ALPHA2);
      var ciw = [d - q1 * SE, d + q2 * SE];
      var cil = [-Math.abs(d) - q * SE, Math.abs(d) + q * SE];
      var cie = [Math.min(0, d - q * SE), Math.max(0, d + q * SE)];
      var ci2 = [d - q * SE, d + q * SE];

      var chart = new P.Chart(host, {
        height: 280,
        margin: { top: 24, right: 24, bottom: 44, left: 56 },
        xDomain: [-4.2, 4.2], yDomain: [0, 1],
        xTicks: 6, yTickValues: [],
        xFormat: function (v) { return v.toFixed(1); },
        xLabel: "均值差（se=1 的单位）"
      });
      chart.setScales().axes();

      chart.rect(-DEL, 0.06, 2 * DEL, 0.88, { color: "var(--series-3)", opacity: 0.12, radius: 3 });
      chart.vline(-DEL, { color: "var(--series-3)", dash: "4 4", label: "−δ" });
      chart.vline(DEL, { color: "var(--series-3)", dash: "4 4", label: "δ" });

      var rows = [
        { name: "CI_W", ci: ciw, y: 0.82, color: "var(--series-1)" },
        { name: "CI_L", ci: cil, y: 0.58, color: "var(--series-2)" },
        { name: "CI_E", ci: cie, y: 0.34, color: "var(--series-3)" },
        { name: "CI_2α", ci: ci2, y: 0.10, color: "var(--series-4)" }
      ];
      for (var i = 0; i < rows.length; i++) {
        var r = rows[i];
        chart.text(6, chart.y(r.y) + 4, r.name, { size: 11, weight: 700, color: r.color });
        chart.rect(r.ci[0], r.y - 0.045, r.ci[1] - r.ci[0], 0.09,
          { color: r.color, opacity: 0.55, radius: 3 });
        chart.text(chart.x(r.ci[1]) + 5, chart.y(r.y) + 4,
          "(" + r.ci[0].toFixed(2) + ", " + r.ci[1].toFixed(2) + ")",
          { size: 10, color: r.color });
      }

      function contains(a, b) { return a[0] <= b[0] && b[1] <= a[1]; }
      var chain1 = contains(ciw, cil);
      var chain2 = contains(cil, cie);
      var chain3 = contains(cie, ci2);

      var msg = "";
      msg += "<b>d/se = " + ratio.toFixed(2) + "，α₁ = " + (100 * share).toFixed(0) + "% of α</b>；";
      msg += "CI_W 宽 " + (ciw[1] - ciw[0]).toFixed(3) + "，CI_L 宽 " + (cil[1] - cil[0]).toFixed(3)
           + "，CI_E 宽 " + (cie[1] - cie[0]).toFixed(3) + "，CI_2α 宽 " + (ci2[1] - ci2[0]).toFixed(3) + "。";
      msg += "<br>包含检查：CI_L ⊂ CI_W？<b>" + (chain1 ? "是" : "否") + "</b>；"
           + "CI_E ⊂ CI_L？<b>" + (chain2 ? "是" : "否") + "</b>；"
           + "CI_2α ⊂ CI_E？<b>" + (chain3 ? "是" : "否") + "</b>。";
      if (!chain1) {
        msg += "<br><b>为什么 CI_L 不在 CI_W 内：</b>|d| = " + Math.abs(d).toFixed(2)
             + "，tα·se = " + (q * SE).toFixed(2) + "；当 |d| > tα·se 时，0 落在 CI_L 外，"
             + "CI_W 偏向观察差一侧，而 CI_L 向 0 展开，二者交叉。";
      }
      if (Math.abs(share - 0.5) < 1e-9) {
        msg += "<br><span class='muted'>α₁ = α₂ = 5% 时，CI_W 与 CI_2α 完全相同；严格不等号不成立。</span>";
      }
      msg += "<br><span class='muted'>图中用正态分位数代替 t 分位数（df 很大时的近似）；四条横条的覆盖率口径见 3.4.2.2。</span>";
      read.innerHTML = msg;
    }
    ratioIn.addEventListener("input", draw);
    a1In.addEventListener("input", draw);
    document.getElementById("viz-03-family").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

#### 3.4.3 评述

Chow and Liu (1992a) 指出：Schuirmann 的 TOST 在很多情形下与 CI 法**操作上（代数上）等价**，前提是某些假设成立。换言之，当构造的 $(1-2\alpha)\times100\%$ CI 完全落在等效/相似限内时，我们判等效/相似。自此以后，区间假设检验与 $(1-2\alpha)$ CI 就被混用了。

**表 3.5**（原书印刷 80 / PDF 103）：仿制药/生物类似药与新药的统计方法比较。

| 特征 | 仿制药/生物类似药 | 新药 |
|---|---|---|
| 假设检验 | 区间假设 | 点假设 |
| FDA 推荐方法 | TOST | TST |
| 控制 α | 是 | 是 |
| 置信区间法 | 操作等价：$(1-2\alpha)\times100\%$ CI；α=5% 时为 90% CI | 等价：$(1-\alpha)\times100\%$ CI；α=5% 时为 95% CI |
| 样本量要求 | 基于 TOST | 基于 TST |

作者强调：TST 与 TOST 都是 FDA 官方推荐程序，都是 size-α，整体 I 类错误受控；实践中不应把「假设检验（基于 II 类错误）」与「置信区间（基于 I 类错误）」混用。

> **教学评注（不是原书结论）**：表 3.5 的「控制 α：是」只回答 I 类错误是否受控，不回答「两种标准的严格程度是否相同」。TST 检验的是「差异是否为 0」，TOST 检验的是「差异是否落在临床可接受范围内」；两者的 H0、H1、效能曲线、样本量都不同。把两行都写「是」然后宣布「标准相同」，是把**错误率控制**误读成**决策等价**。第 2 章 2.4.3 的缺口在这里被形式化了，但并没有被填上。

## 3.5 比较

（印刷 81–88 / PDF 104–111）

### 3.5.1 性能特征

在区间假设 (3.7) 下，当试验品确实等效/相似时，正确判定的概率就是 TOST 的**效能**：

$$
\text{power}=P\{\text{accept }H_a\text{ under }H_a\text{ of hypotheses (3.7) or (3.8)}\}.
$$

作者把 TOST 与 90% CI 比较：若 90% CI 完全落在 (0.80, 1.25) 内，则判等效/相似。于是：

$$
p_{90\%CI}=P\{90\%CI\subset(0.8,1.25)\}.
$$

95% CI 法同理：

$$
p_{95\%CI}=P\{95\%CI\subset(0.8,1.25)\}.
$$

设 $\hat F$ 是 $\log(\mu_T/\mu_R)$ 的点估计，$se$ 是其标准误，$t_\alpha$ 是上 α 分位数。书中给出的 $(1-\alpha)$ 区间为：

$$
\begin{aligned}
CI_W &= \big[\hat F-t_{\alpha_1}se,\ \hat F+t_{\alpha_2}se\big];\\
CI_L &= \big[-|\hat F|-t_\alpha se,\ |\hat F|+t_\alpha se\big];\\
CI_E &= \big[\min(0,\hat F-t_\alpha se),\ \max(0,\hat F+t_\alpha se)\big].
\end{aligned}
$$

并定义经典 $(1-2\alpha)$ 区间：

$$
CI_{2\alpha}=\big[\hat F-t_\alpha se,\ \hat F+t_\alpha se\big].
$$

书中说明：TOST 在 α 水平上等价于 $CI_{2\alpha}\subset(-\delta,\delta)$，其中 $\delta=\log(1.25)$（对数变换后）。进一步可推出 $CI_{2\alpha}\subset(-\delta,\delta)$ **蕴含** $CI_L\subset(-\delta,\delta)$ 与 $CI_E\subset(-\delta,\delta)$（因为 $CI_L,CI_E$ 的半宽由 $CI_{2\alpha}$ 的两个端点决定；这一点本讲在 3.4.2 已用区间算术验证）。因此 $(1-\alpha)$ CI 法（$CI_L,CI_E$）、$(1-2\alpha)$ CI 法（$CI_{2\alpha}$）与 TOST 在 (3.8) 的检验上操作等价。

由 $CI_{2\alpha}\subset CI_W$，书中给出效能关系：

$$
\begin{aligned}
p_{90\%CI_L}&=p_{90\%CI_E}>p_{90\%CI_W}>p_{90\%CI_{2\alpha}}\\
&=p_{\text{TOST}}=p_{95\%CI_L}=p_{95\%CI_E}\\
&>p_{95\%CI_W}>p_{95\%CI_{2\alpha}} .
\end{aligned}
\tag{3.10}
$$

**怎么读 (3.10)**：

- 90%CI_L 与 90%CI_E 的效能最高；它们用的是 $1-\alpha$ 名义水平，但按 3.4.2.2 的口径，其覆盖率实际上是 $1-2\alpha$，所以检验更宽松、效能更高。
- 90%CI_W 次之；它比 90%CI_2α 宽（或等宽但位置偏移），效能略低。
- **TOST、90%CI_2α、95%CI_L、95%CI_E 四者效能相同**：这是全章最反直觉的等式——一个 95% 的 CI_L/E 与一个 90% 的 CI_2α 可以给出相同的检验。
- 95%CI_W 再低一档；95%CI_2α 最低。

> **原书问题（第 37 条）**：(3.10) 写的是严格不等号，但没有给 $\alpha_1,\alpha_2$ 的选择。若取 $\alpha_1=\alpha_2=\alpha/2$，$CI_W$ 与 $CI_{2\alpha}$ 完全相同，$p_{90\%CI_W}=p_{90\%CI_{2\alpha}}$，严格大于不成立。本讲用一组非对称的 $\alpha_1/\alpha_2$（90% 用 0.01/0.09，95% 用 0.01/0.04）做模拟，排序才与 (3.10) 一致；这不是说书中的排序永远错，而是说它**依赖未写出的条件**。

### 3.5.2 模拟研究

为比较小样本表现，书中做了模拟。设计是经典 2×2 交叉、无 carryover；参数见表 3.6。

**表 3.6**（原书印刷 83 / PDF 106）：模拟参数。

| 参数 | 取值 |
|---|---|
| $\mu_T$ | 80, 85, 95, 100, 110, 120, 125 |
| $\mu_R$ | 100 |
| $\sigma_T$ | 10, 20, 30 |
| $\sigma_R$ | 10, 20, 30 |
| $\sigma^2_{BT}/\sigma^2_{TT}=\sigma^2_{BR}/\sigma^2_{TR}$ | 0.75, 0.25 |
| $\rho$ | 0, 0.3, 0.6 |
| $n_1$ | 12, 24 |
| $n_2$ | 12, 24 |

脚注：$\sigma_T,\sigma_R$ 是**对数变换前**的总标准差；$\sigma^2_{BT},\sigma^2_{TT},\sigma^2_{BR},\sigma^2_{TR},\rho$ 的含义见附录；$n_1,n_2$ 是序列 RT 与 TR 的受试者数；period 与 sequence 固定效应设为 0。共有 $7\times3\times2\times3\times2=252$ 个情景。

书中只展示 $n_1=n_2=12$ 与「最后四个 $(\mu_T,\mu_R)$ 组合」（$\mu_T=100,110,120,125$）的结果；其余情景「类似，为简洁不展示」。表 3.7 是 I 类错误，表 3.8 是效能。

**表 3.7 摘录**（原书印刷 84 / PDF 107）：H0 为真时的 I 类错误率（$n_1=n_2=12$）。

| GMR | $\mu_T$ | $\sigma_R$ | $\sigma^2_{BT}/\sigma^2_{TT}$ | $\rho$ | 90%CI_L | 90%CI_W | TOST | 95%CI_W | 95%CI_2α |
|---|---|---|---|---|---|---|---|---|---|
| 1.25 | 125 | 10 | 0.75 | 0 | 0.090 | 0.090 | 0.045 | 0.044 | 0.021 |
| 1.25 | 125 | 10 | 0.75 | 0.3 | 0.084 | 0.084 | 0.043 | 0.043 | 0.023 |
| 1.25 | 125 | 10 | 0.75 | 0.6 | 0.090 | 0.090 | 0.045 | 0.045 | 0.023 |
| 1.26 | 125 | 20 | 0.75 | 0.3 | 0.078 | 0.078 | 0.037 | 0.037 | 0.018 |
| 1.27 | 125 | 30 | 0.75 | 0.3 | 0.065 | 0.064 | 0.031 | 0.030 | 0.013 |

完整表 3.7 有 18 行；这里只摘 5 行，展示三档 $\sigma_R$ 与三档 $\rho$ 的趋势。**读法**：90%CI_L/CI_W 的 I 类错误在 6%–9%，**全部大于 5%**；TOST、95%CI_W 在 2.7%–4.5%；95%CI_2α 不超过 2.3%，**过于保守**。书中没有把 90%CI_2α 和 90%CI_E、95%CI_L/E 单列，因为其中一些与 TOST 操作等价。

**表 3.8 摘录**（原书印刷 84–85 / PDF 107–108）：Ha 为真时的效能（$n_1=n_2=12$）。

| GMR | $\mu_T$ | $\sigma_R$ | $\sigma^2_{BT}/\sigma^2_{TT}$ | $\rho$ | 90%CI_L | 90%CI_W | TOST | 95%CI_W | 95%CI_2α |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 100 | 30 | 0.75 | 0 | 0.804 | 0.798 | 0.632 | 0.606 | 0.421 |
| 1 | 100 | 30 | 0.75 | 0.3 | 0.902 | 0.899 | 0.789 | 0.780 | 0.627 |
| 1 | 100 | 30 | 0.75 | 0.6 | 0.971 | 0.970 | 0.926 | 0.924 | 0.851 |
| 1.1 | 110 | 20 | 0.75 | 0 | 0.832 | 0.831 | 0.718 | 0.717 | 0.591 |
| 1.2 | 120 | 10 | 0.75 | 0.3 | 0.632 | 0.631 | 0.483 | 0.483 | 0.351 |

完整表 3.8 有 72 行（第一页 18 行 + 续页 54 行）。**读法**：90%CI_L/E/W 的效能最高；TOST、90%CI_2α、95%CI_L/E 很接近；95%CI_W 略低；95%CI_2α 最低。与 (3.10) 的排序一致。

作者结论：TOST 以及 90%CI_2α、95%CI_L、95%CI_E 这四种方法在「控制 5% 显著性水平」与「效能」两方面表现最好。

> **原书问题（第 38 条）**：表 3.6 说 $(\sigma_T,\sigma_R)$ 有 **3 个组合**，但没有列出具体是哪三个；表中只给 $\sigma_T$ 与 $\sigma_R$ 各自的 10/20/30。若三个组合是 (10,10),(20,20),(30,30)，则 GMR 应等于 $\mu_T/\mu_R$；但表 3.7/3.8 中 $\mu_T=125$、$\mu_R=100$ 的 GMR 出现 1.25、1.26、1.27 三档，$\mu_T=120$ 出现 1.2、1.21、1.22。说明 GMR 不是简单的算术比，书中也没有给出它的计算公式（脚注只说「geometric mean ratio between T and R」）。这给复算造成困难。
>
> **原书问题（第 39 条）**：3.5.2 正文说比较了 **9 种方法**（90%CI_L、90%CI_E、90%CI_W、90%CI_2α、95%CI_L、95%CI_E、95%CI_W、95%CI_2α、TOST），但表 3.7/3.8 只列 **5 种**（90%CI_L、90%CI_W、TOST、95%CI_W、95%CI_2α）。省略 90%CI_E、90%CI_2α、95%CI_L、95%CI_E 的理由没有写；读者无法从表中直接核对 (3.10) 的每一个等号。

### 3.5.3 二分类应答的例子

对二分类应答，区间假设写成：

$$
H_0:\ p_T-p_R\le -0.2\ \text{or}\ p_T-p_R\ge 0.2
\quad\text{vs.}\quad
H_a:\ -0.2<p_T-p_R<0.2 .
\tag{3.11}
$$

其中 $p_T,p_R$ 是试验品与参比品的应答率。为比较 TOST 与 CI 法的效能/I 类错误，书中做了模拟：TOST 基于 **Adjusted Wald 检验**（Agresti and Min, 2005），CI 法基于 **Tango 的 score 置信区间**（Tango, 1998）。设计是经典 2×2 交叉、无 carryover；总样本量 $n=24,48,100,200$；对二分类应答不考虑 period/sequence 效应，因此样本可视为 $n$ 对独立同分布的匹配对。参数用 $(p_{00},p_{01},p_{10},p_{11})$ 表示，其中 $p_{jk}$ 是「参比为 j、试验为 k」的概率；每个情景 10,000 次重复。

**表 3.9 摘录**（原书印刷 87 / PDF 110）：H0 为真时的 I 类错误率。

| $p_{00}$ | $p_{01}$ | $p_{10}$ | $p_{11}$ | $n$ | $L_1$ | $U_1$ | $L_2$ | $U_2$ | $CR_1$ | $CR_2$ |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.1 | 0 | 0.2 | 0.7 | 24 | 0.049 | 0.322 | 0.079 | 0.359 | 0.118 | 0.036 |
| 0.1 | 0 | 0.2 | 0.7 | 48 | 0.096 | 0.288 | 0.123 | 0.308 | 0.067 | 0.067 |
| 0.1 | 0 | 0.2 | 0.7 | 100 | 0.130 | 0.263 | 0.143 | 0.273 | 0.081 | 0.046 |
| 0.1 | 0 | 0.2 | 0.7 | 200 | 0.152 | 0.245 | 0.158 | 0.250 | 0.062 | 0.041 |

**表 3.10 摘录**（原书印刷 87–88 / PDF 110–111）：Ha 为真时的效能。

| $p_{00}$ | $p_{01}$ | $p_{10}$ | $p_{11}$ | $n$ | $L_1$ | $U_1$ | $L_2$ | $U_2$ | $CR_1$ | $CR_2$ |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 | 0.1 | 0.1 | 0.8 | 24 | −0.148 | 0.147 | −0.163 | 0.162 | 0.483 | 0.306 |
| 0 | 0.1 | 0.1 | 0.8 | 48 | −0.105 | 0.105 | −0.111 | 0.111 | 0.853 | 0.817 |
| 0 | 0.1 | 0.1 | 0.8 | 100 | −0.074 | 0.073 | −0.076 | 0.075 | 0.994 | 0.992 |
| 0 | 0.1 | 0.1 | 0.8 | 200 | −0.052 | 0.052 | −0.053 | 0.053 | 1.000 | 1.000 |

脚注：$L_1,U_1$ 是 95% Adjusted Wald 区间下/上界的**均值**；$L_2,U_2$ 是 95% Tango score 区间下/上界的均值；$CR_1,CR_2$ 分别是基于这两个区间的 TOST 与 CI 法的拒绝率。

**读法**：

- 随 $n$ 增大，两种方法的 I 类错误都趋向 5%；小样本时会远离 5%。表 3.9 第一行 $n=24$ 时 $CR_1=0.118$、$CR_2=0.036$，都偏离 5%。
- 效能上，TOST 通常高于 CI 法，尤其小样本；$n=24$ 时两者都不高（0.483 vs 0.306）。
- 与连续应答相比，二分类需要更大样本才能达到满意的效能与 I 类错误。
- 在模拟设定下，TOST 与 CI 法**并不操作等价**。

> **原书问题（第 40 条）**：表 3.9/3.10 的脚注说 $L_1,U_1$ 是 **95%** Adjusted Wald 区间，$L_2,U_2$ 是 **95%** Tango 区间；但正文的区间假设 (3.11) 与 TOST 通常在 5% 单侧水平（对应 90% 区间）下检验。若同一次检验真的用 95% 区间，其单侧水平是 2.5%，与「5% 水平」的表述不一致。表 3.9 第一行 $n=24$ 的 $CR_1=0.118$ 也远大于 5%，说明 $CR_1$ 不是「95% 区间落在 ±0.2 内」这么简单。可能 $L/U$ 只是描述性的区间均值，而 $CR$ 是另一套 TOST 计算；书中没有把两者关系写清。
>
> **原书问题（第 41 条）**：把多次模拟的**下界均值**与**上界均值**拼成一个区间，并不是一个有效置信区间；它只是两个边缘均值的配对，不能保证覆盖率的解释。表 3.9/3.10 的 $L_1,U_1$ 列应理解为描述性汇总，不宜当作「平均区间」直接判定。

## 3.6 样本量要求

（印刷 89 / PDF 112）

因为 TOST 在 5% 水平上与 90%CI_2α、95%CI_L、95%CI_E 操作等价，所以这些方法达到目标效能所需的样本量相同。类似地：

- TOST 在 **2.5%** 水平 ↔ 95%CI_2α；
- TOST 在 **10%** 水平 ↔ 90%CI_L、90%CI_E。

因此，除 $CI_W$ 外，这些 CI 法的样本量都可以由对应水平的 TOST 推出。为一般性，书中只讨论 TOST 与 $CI_W$ 的样本量。

设 $\theta_0$ 与 $\sigma$ 是被 $\hat F$ 与 $se$ 估计的真值。TOST 与 $CI_W$ 的效能可写成：

$$
\begin{aligned}
p_{\text{TOST}}
&=P\{-\delta<\hat F-t_\alpha se\ \text{and}\ \hat F+t_\alpha se<\delta\}\\
&=P\{-\delta+t_\alpha se<\hat F<\delta-t_\alpha se\}\\
&=E\left[P\left\{
\frac{-\delta+t_\alpha se-\theta_0}{\sigma}
<\frac{\hat F-\theta_0}{\sigma}<
\frac{\delta-t_\alpha se-\theta_0}{\sigma}
\ \middle|\ se
\right\}\right];\\
p_{CI_W}
&=P\{-\delta<\hat F-t_{\alpha_1}se\ \text{and}\ \hat F+t_{\alpha_2}se<\delta\}\\
&=P\{-\delta+t_{\alpha_1}se<\hat F<\delta-t_{\alpha_2}se\}.
\end{aligned}
$$

注意：$t_\alpha,se,\sigma$ 都是样本量的函数；$(\hat F-\theta_0)/\sigma$ 服从一个不依赖样本量与设计参数的分布（如标准正态）；$se$ 服从某个卡方变体。给定目标效能 $1-\beta$ 与备择假设的参数，解 $p_{\text{TOST}}\ge1-\beta$ 对样本量的不等式即可。$CI_W$ 的 $p_{CI_W}$ 没有显式表达，需数值模拟；书中说「模拟效能见 Table 3.4」——**这是表号误引，见下**。TOST 的近似样本量公式可查 Chow and Liu (2008)。

> **原书问题（第 42 条）**：3.6 开头说「...for testing (3)」，括号里少了一个方程号，按上下文应是 (3.7)。
>
> **原书问题（第 43 条）**：3.6 末说「The simulated power for some parameter specifications can be found in Table 3.4」。Table 3.4 是 Example 2 的成对比较结果，不是模拟效能表；模拟效能在 **Table 3.8**。这是表号误引。

**教学实现：近似公式 vs 精确 TOST 效能**。本讲用平行设计、$\sigma=0.20$、$\theta=0.05$、$\delta=0.20$、α=0.05、目标效能 0.80 做核对：

- 常见近似 $n=2\sigma^2(z_{1-\alpha}+z_{1-\beta})^2/(\delta-|\theta|)^2$ 给 **21.98**，即每组 22；
- 用非中心 t 的精确 TOST 效能，$n=22$ 只有 **0.7450**；要到 0.80 需 **n=26**（0.8068）。
- 原因：近似公式按一个方向的单侧检验处理，没有处理 TOST 两个方向的联合。

**教训**：样本量必须在**实际使用的检验框架**下算。用 TST 的公式给 TOST 配样本量，或用近似公式替代精确效能，都会低估所需样本。这与 3.7 的结论一致。

## 3.7 结语

（印刷 90 / PDF 113）

作者把全章结论归纳为五点：

1. **点假设 vs 区间假设**：新药检验相等性点假设，仿制药/生物类似药检验等效/相似性区间假设；
2. **点假设用 TST**：TST 在 α 水平上等价于 $(1-\alpha)\times100\%$ CI；
3. **区间假设用 TOST**：TOST 由两个单侧检验（各 level-α）组成，是 size-α 检验（Chow and Shao, 2002b），在很多情形下与 $(1-2\alpha)\times100\%$ CI 操作等价；但 TOST **一般不等价于** $(1-2\alpha)$ CI；
4. **不要混用**：假设检验与 CI 的概念、解释不同，实践中应分开使用；
5. **样本量按框架算**：在区间假设框架下，用效能函数选样本量，而不是用 TST 的公式。

他最后说：样本量估计应在评价试验品所用的框架下进行；在区间假设框架下，应该用效能函数选择适当样本量，以达到建立等效所需的效能。

**教学评注（不是原书结论）**：这五点把「95% vs 90%」的争议拆成了「点 vs 区间」「检验 vs 区间」「覆盖率 vs 规模」三组区分，但没有给出一个**操作算法**来决定「什么时候用哪个 CI」。书中的建议是「不要混用」；现实中的审评指南则按产品类型直接规定 95% 或 90%。所以本章的理论澄清与监管实践之间仍有一个缺口：**当两种框架给出不同结论时，以哪一个为准？**作者没有回答；第 5 章（非劣效/等效界值）会继续处理界值，但也不会给出统一的裁决规则。

## 附录：2×2 交叉设计

（印刷 91–92 / PDF 114–115）

考虑经典 2×2 交叉、无 carryover。设 $Y_{ijk}$ 是第 $k$ 个序列、第 $j$ 个时期、第 $i$ 个受试者的 PK 应答的对数变换。FDA 建议的模型是：

$$
Y_{ijk}=\mu+F_l+P_j+Q_k+S_{ikl}+e_{ijk},
$$

其中：

- $\mu$：总均值；
- $P_j$：第 $j$ 个时期的固定效应，$j=1,2$，$\sum_{j=1}^2P_j=0$；
- $Q_k$：第 $k$ 个序列的固定效应，$k=1,2$，$\sum_{k=1}^2Q_k=0$；
- $F_l$：第 $l$ 个药物制剂的直接固定效应（$F_T+F_R=0$）；当 $j=k$ 时 $l=T$（试验制剂），否则 $l=R$（参比制剂）；
- $S_{ikl}$：第 $k$ 个序列、第 $i$ 个受试者在制剂 $l$ 下的随机效应；$S_{ik}=(S_{ikT},S_{ikR})$，$i=1,\dots,n_k$，$k=1,2$ 独立同分布，均值 (0,0)，未知协方差矩阵
$$
\begin{pmatrix}
\sigma^2_{BT} & \rho\sigma_{BT}\sigma_{BR}\\
\rho\sigma_{BT}\sigma_{BR} & \sigma^2_{BR}
\end{pmatrix};
$$
- $e_{ijk}$：独立随机误差，$N(0,\sigma^2_{Wl})$；$S_{ik}$ 与 $e_{ijk}$ 独立。

$\sigma^2_{BT},\sigma^2_{BR}$ 是**受试者间**方差；$\sigma^2_{WT},\sigma^2_{WR}$ 是**受试者内**方差；总方差为：

$$
\sigma^2_{TT}=\sigma^2_{BT}+\sigma^2_{WT},\qquad
\sigma^2_{TR}=\sigma^2_{BR}+\sigma^2_{WR}.
$$

平均生物等效性指数 $\nu=F_T-F_R=\mu_T-\mu_R$。设 $y_{jk}$ 是第 $j$ 期、第 $k$ 序列的样本均值。在模型下：

$$
\bar y_{11}-\bar y_{21}\sim N(\nu+P_1-P_2,\ \tau^2/n_1),
$$

$$
\bar y_{12}-\bar y_{22}\sim N(-\nu+P_1-P_2,\ \tau^2/n_2),
$$

其中

$$
\tau^2=\sigma^2_{BT}+\sigma^2_{BR}-2\rho\sigma_{BT}\sigma_{BR}
+\sigma^2_{WT}+\sigma^2_{WR}
=\sigma^2_{TT}+\sigma^2_{TR}-2\rho\sigma_{BT}\sigma_{BR}.
$$

于是 $\nu$ 与 $\tau^2$ 的点估计为：

$$
\hat\nu=\frac{\bar y_{11}-\bar y_{21}-\bar y_{12}+\bar y_{22}}{2},
$$

$$
\hat\tau^2=\frac{(n_1-1)s^2_{D1}+(n_2-1)s^2_{D2}}{n_1+n_2-2},
$$

其中 $s^2_{Dk}$ 是基于差值 $\{y_{i1k}-y_{i2k},i=1,\dots,n_k\}$ 的样本方差，$k=1,2$。

令 $c=(1/n_1+1/n_2)/4$。则：

$$
\hat\nu\sim N(\nu,c\tau^2),
\qquad
\frac{(n_1+n_2-2)\hat\tau^2}{\tau^2}\sim\chi^2(n_1+n_2-2).
$$

于是 $\mu_T-\mu_R$ 的 $(1-2\alpha)\times100\%$ 置信下限与上限为：

$$
L=\hat\nu-Z_\alpha\sqrt{c\hat\tau^2},
\qquad
U=\hat\nu+Z_\alpha\sqrt{c\hat\tau^2},
$$

其中 $Z_\alpha=t_\alpha(n_1+n_2-2)$ 是自由度为 $n_1+n_2-2$ 的 t 分布的 α 分位数。

> **原书问题（第 44 条）**：附录把 t 分位数写成 $Z_\alpha$，并在正文说「$Z_\alpha=t_\alpha(n_1+n_2-2)$」。用 $Z$ 表示 t 分位数容易让读者误以为用标准正态；这是符号混淆，不是公式错误。
>
> **原书问题（第 45 条）**：附录的 $\hat\nu$ 公式（$\bar y_{11}-\bar y_{21}-\bar y_{12}+\bar y_{22}$）隐含「序列 1 = TR、序列 2 = RT」；但表 3.6 的脚注说 $n_1,n_2$ 分别是序列 **RT** 与 **TR** 的受试者数。两处序列编号相反。若按附录公式生成数据，必须把序列 1 设为 TR；若按表 3.6 的编号，$\hat\nu$ 的符号会反。本讲的 R 复算按附录公式设置序列 1=TR，得到正的 $\hat\nu$ 并覆盖真值。

**教学构造的数值例**（不是原书数据）：设 $\mu=0$、$F_T=0.05$、$F_R=0$、$P_1=0.02$、$P_2=0$，$\sigma_{BT}=\sigma_{BR}=0.15$、$\rho=0.30$、$\sigma_{WT}=\sigma_{WR}=0.10$，每序列 $n=12$。用附录公式生成并复算：

- $\hat\nu=0.0771$，$\hat\tau^2=0.03026$，$c=0.04167$，$SE=0.0355$；
- 90% CI = **(0.0161, 0.1381)**，覆盖真值 0.05；
- 2,000 次重复的覆盖率 = **0.9100**（名义 0.90）。

这说明附录的方差分解与区间公式在正确设置序列方向时是可复现的。若把序列方向弄反，$\hat\nu$ 会变成约 −0.05，覆盖率跌到约 0.33——这不是公式错，而是数据生成与公式的序列约定不一致。**这也是第 45 条问题的实际后果**。

## 教学补充：把本章的五个概念串起来

1. **决策对象不同**：点假设问「差异是否为 0」，区间假设问「差异是否落在临床可接受范围内」。前者显著不代表后者等价，后者成立也不代表前者显著（若 δ 很大，CI 可以同时含 0 又落在 δ 内）。
2. **覆盖率、显著性水平、检验规模是三件事**：覆盖率是区间包含真值的概率；水平是检验允许的最大 I 类错误；规模是 H0 下实际的最大拒绝概率。$CI_{2\alpha}$ 的覆盖率是 $1-2\alpha$，检验规模却是 α。
3. **操作等价只在特定区间**：TOST ↔ $CI_{2\alpha}$；TOST 也 ↔ $CI_L,CI_E$（在本书公式与假设下）；但 TOST 不 ↔ 任意 90% CI。$CI_W$ 是保守的，不推荐。
4. **严格排序依赖未写出的条件**：$CI_W\supset CI_L\supset CI_E\supset CI_{2\alpha}$ 需要 0 落在 $CI_L$ 内；式 (3.10) 的严格不等号需要 $\alpha_1\ne\alpha_2$ 与非平凡的 θ。引用时补条件。
5. **样本量按框架算**：TOST 的样本量必须用 TOST 的效能函数或精确模拟，不能用 TST 的近似公式。本讲的 n=22 vs n=26 就是例子。

## R 复算

`code/chapter-03.R` 用 R 4.6.0 实跑，exit 0；下面原样贴入输出。脚本覆盖：对数限度与 t 临界值、无定论概率、TST/TOST 对照、CI 家族算术、表 3.1–3.4 复算、式 (3.10) 的模拟排序、样本量、附录 2×2 交叉设计与覆盖率。**这是教学实现，不是原书代码/SAS 输出**。

```text
============================================================
第 3 章《假设检验与置信区间》复算 —— 教学实现，不是原书代码/SAS 输出
============================================================

=== 1. 生物等效限度、t 临界值与 95%/90% 的算术 ===
log(0.80) = -0.223144，log(1.25) = 0.223144
原书写 (±0.2231)；四舍五入到四位小数 = (-0.2231, 0.2231)

df = 18：t(0.975) = 2.1009，t(0.95) = 1.7341，比值 = 0.8254
即同样数据下 90% 双侧区间比 95% 双侧区间窄约 17.5%；
但 90% CI 对应 TOST 的两个单侧 5% 检验，不是“放宽的 95%”。

按单侧口径：z(0.95) 与 z(0.99) 之间到尾部的面积差 = 5% - 1% = 4%；
按双侧口径：两块尾面积之差 = 2×(2.5% - 0.5%) = 4%。
原书没有说明 z95%/z99% 是单侧还是双侧，所以“无定论概率”要注明口径。

=== 2. 教学构造：TST 与 TOST 的结论可以不同（不是原书数据）===
观察差 d = 0.12，se = 0.05，df = 40，等价限 delta = 0.05
TST：t = 2.400，双侧 p = 0.021，95% CI = (0.019, 0.221)
  -> 拒绝 H0: muT = muR（95% CI 不含 0）
TOST：左单侧 p = 0.0008，右单侧 p = 0.9154，max = 0.9154；90% CI = (0.036, 0.204)
  -> 不拒绝 H0: |muT - muR| >= delta（90% CI 未落在 (-0.05, 0.05)）
读法：同一个 d，TST 说“有差异”，TOST 说“不足以证明等价”。
差异显著与等价成立是两个方向的问题，不能互相替代。

=== 3. CI 家族（原书式 3.9–3.10 的算术核对；d/se = -2 的示例）===
d = -0.10，se = 0.05，df = 30；名义 90%：CI_W 的 alpha = 0.10，CI_2alpha 的 alpha = 0.05
alpha1 = alpha2 = 0.0500
CI_W   = (-0.1849, -0.0151)，宽度 0.1697
CI_L   = (-0.1849, 0.1849)，宽度 0.3697
CI_E   = (-0.1849, 0.0000)，宽度 0.1849
CI_2a  = (-0.1849, -0.0151)，宽度 0.1697
包含检查：CI_2a ⊂ CI_E？TRUE；CI_E ⊂ CI_L？TRUE；CI_L ⊂ CI_W？FALSE
注意：这里 CI_W 取 alpha1 = alpha2 = 0.05（1-0.10 区间），
CI_L/E/2alpha 取 t_alpha = t(0.95)，对应 1-2alpha = 0.90 的覆盖率。
若两个区间取同一名义水平（例如 alpha1 = alpha2 = alpha/2），
CI_W 与 CI_2alpha 会完全相同，严格包含/不等号不成立。
只有 0 落在 CI_L 内时，CI_2a ⊂ CI_E ⊂ CI_L ⊂ CI_W 才可能成立；
若 0 落在 CI_L 外（本例 d=-0.10、t_alpha*se=0.0849），CI_W 与 CI_L 交叉，
CI_L ⊂ CI_W 不成立。
此外，式中的 t_alpha 是上 alpha 分位数，所以 CI_L/E/2a 作为“区间”的覆盖率是 1-2alpha；
把它们称为 1-alpha 置信区间，是“水平/规模”口径混用（见 3.4.2.2 的讨论）。

=== 4. 表 3.1–3.4 复算（原书印刷 72–75 / PDF 95–98）===
例 1（书表 3.2 的 90% CI 与 EAC）：
  EU vs US 均值差 2.87，参考SD 3.346，EAC 5.02，90%CI (0.41, 5.33)
  T vs US  均值差 1.74，参考SD 3.346，EAC 5.02，90%CI (-0.72, 4.21)
  T vs EU  均值差 -1.13，参考SD 6.726，EAC 10.09，90%CI (-6.08, 3.82)
书值：EU vs US (0.42,5.33)，EAC 5.01；T vs US (-0.72,4.20)，EAC 5.01；T vs EU (-6.08,3.82)，EAC 10.09。

例 2（书表 3.4 的 90% CI 与 EAC）：
  EU vs US 均值差 4.12，参考SD 5.571，EAC 8.36，90%CI (0.02, 8.21)
  T vs US  均值差 2.68，参考SD 5.571，EAC 8.36，90%CI (-1.41, 6.78)
  T vs EU  均值差 -1.43，参考SD 7.222，EAC 10.83，90%CI (-6.74, 3.88)
书值：EU vs US (0.02,8.21)，EAC 8.36；T vs US (-1.41,6.78)，EAC 8.36；T vs EU (-6.74,3.88)，EAC 10.83。
复算说明：书中的 90% CI 用参考组的样本 SD 当作已知 sigma，乘 z(0.95)=1.645；
不是两组合并 SD 的 t 区间。差的方向按“后组减先行参考组”约定；
复算按“后组 - 参考组”的方向，与书表 3.2/3.4 的数值对得上；
书中三行的方向约定不一致（T vs US 一行取了绝对值顺序），引用时以符号为准。
参考 SD 复算出的 EAC：例 1 为 5.02/10.09，书为 5.01/10.09；
例 2 为 8.36/10.83，书为 8.36/10.83。例 1 的 5.01 与 5.02 只差 0.01，
是 1.5×3.346=5.019 在第二位小数上的舍入/印刷差异，不影响判定。

=== 5. 式 (3.10) 排序的模拟核对（教学模拟，200000 次）===
 90%CI_L  90%CI_E  90%CI_W 90%CI_2a     TOST  95%CI_L  95%CI_E  95%CI_W 
  0.7617   0.7617   0.7428   0.6372   0.6372   0.6372   0.6372   0.5964 
95%CI_2a 
  0.5144 
设定：theta = 0.10，se = 0.05，delta = 0.20；90% 的 alpha1/alpha2 = 0.01/0.09，
95% 的 alpha1/alpha2 = 0.01/0.04。排序与式 (3.10) 一致：
90%CI_L = 90%CI_E > 90%CI_W > 90%CI_2a = TOST = 95%CI_L = 95%CI_E > 95%CI_W > 95%CI_2a。
注意：若取 alpha1 = alpha2 = alpha/2，CI_W 与 CI_2a 相同，严格大于不成立；
式 (3.10) 的严格不等号依赖 alpha1/alpha2 的非对称选择与 theta 的位置，原书未给条件。

=== 6. 样本量：近似公式与精确 TOST 效能（教学实现）===
近似公式 n/组 = 2 * sigma^2 * (z(1-alpha) + z(power))^2 / (delta - |theta|)^2 = 21.98
精确效能（非中心 t）：
  n = 20：0.7056
  n = 22：0.7450
  n = 24：0.7783
  n = 26：0.8068
  n = 28：0.8314
  n = 30：0.8528
近似公式给 22，但精确效能只有约 0.745；要到 0.80 需 n = 26 左右。
原因：TOST 是两个单侧检验的交，近似公式没有处理两个方向的联合。

=== 7. 附录 2×2 交叉设计：点估计与 90% CI（教学构造，不是原书数据）===
n1 = n2 = 12；v_hat = 0.0771，tau2_hat = 0.03026，c = 0.04167，SE = 0.0355
附录 90% CI = (0.0161, 0.1381)，t(0.95, 22) = 1.7171
真值 nu = F_T - F_R = 0.05；该次区间是否覆盖真值： TRUE 

2000 次模拟的 90% CI 覆盖率 = 0.9100（名义 0.90）
说明：附录公式把 tau^2 用两序列的合并样本方差估计，df = n1+n2-2；
覆盖率接近名义值时，说明该教学实现的方差分解与区间公式一致。

=== 复算结束 ===
```

## 案例 3.1（教学构造，不是原书数据）

某生物类似药项目拟用 2×2 交叉设计比较试验品 T 与参照品 R 的 PK 应答（对数尺度）。设计每序列 12 人，真实 $\nu=F_T-F_R=0.05$，$\tau^2$ 按附录设定约 0.05。分析计划规定：先用 90% CI 判 ABE（落在 (−0.2231, 0.2231) 内），再用 TOST（两个单侧 5%）判等价。

一次教学模拟的数据给出：

- $\hat\nu=0.0771$，$SE=0.0355$，90% CI = (0.0161, 0.1381)；
- 90% CI 完全落在 (−0.2231, 0.2231) 内 → ABE 通过；
- TOST 的两个单侧 p 值都小于 0.05（等价于上述 CI）→ 判等价；
- 若同一数据改用 TST 检验 $H_0:\nu=0$，95% CI 也 excludes 0，p<0.05，结论是「有显著差异」。

**问题**：为什么同一数据可以同时「有显著差异」和「等价」？答：因为 δ=0.2231 远大于观察差 0.0771；临床可接受范围很宽，所以「差异不为 0」与「差异落在可接受范围内」可以同时成立。**这不是矛盾，而是两个问题的答案**。如果 δ 收紧到 0.05，90% CI 的上限 0.1381 就超出 δ，等价不成立，而 TST 仍可能显著——这时两个结论就分道扬镳。

## 练习（10 道，答案折叠）

<details>
<summary>练习 3.1　写出点假设与区间假设，并说明决策对象</summary>

对一个新的降压药 vs 安慰剂，写出点假设；对同一个试验品 vs 已上市参照品，写出 90% CI 对应的区间假设（比值尺度）。说明两者分别在问什么。

**答案**：点假设 $H_0:\mu_T=\mu_R$ vs $H_a:\mu_T\ne\mu_R$（或比值 =1 vs ≠1），问「差异是否为 0」。区间假设 $H_0:\mu_T/\mu_R\le0.8$ 或 $\ge1.25$ vs $H_a:0.8<\mu_T/\mu_R<1.25$，问「差异是否落在临床可接受范围内」。前者显著不蕴含后者等价，后者成立也不蕴含前者显著。
</details>

<details>
<summary>练习 3.2　TST 的 95% CI 与 p 值</summary>

设 $d=0.12$、$se=0.05$、df=40。求 TST 的 t、双侧 p 与 95% CI；判断是否拒绝相等。

**答案**：$t=2.40$，$p=0.021$，95% CI = (0.019, 0.221)，不含 0，拒绝 H0。计算：$t=0.12/0.05=2.4$；$p=2(1-F_t(2.4;40))\approx0.021$；CI = $0.12\pm2.021\times0.05$。
</details>

<details>
<summary>练习 3.3　TOST 的 p 与 90% CI</summary>

同一数据，δ=0.05。求 TOST 的两个单侧 p、max p 与 90% CI；判断是否判等价。

**答案**：左 p = $1-F_t((0.12+0.05)/0.05)=1-F_t(3.4)\approx0.0008$；右 p = $F_t((0.12-0.05)/0.05)=F_t(1.4)\approx0.9154$；max p = 0.9154 > 0.05，不能拒绝 H0；90% CI = $0.12\pm1.684\times0.05=(0.036,0.204)$，上限超过 0.05，不判等价。**注意 max p 很大并不表示「没有差异」，而是右单侧检验几乎没有证据反对「差异 ≥ δ」**。
</details>

<details>
<summary>练习 3.4　为什么 TOST 的 size 是 α 而不是 2α</summary>

用 H0 的边界情形说明。

**答案**：H0 是 $H_{01}\cup H_{02}$。在边界 $\mu_T-\mu_S=\delta$ 上，$H_{02}$ 的拒绝概率趋于 0，只有 $H_{01}$ 可能拒绝，概率 ≤α；在另一边界同理。所以 H0 下最大拒绝概率 ≤α，即 size ≤α；在边界上可达到 α。两个单侧检验的拒绝域在 H0 下不重叠，故不是 2α。
</details>

<details>
<summary>练习 3.5　CI 家族与包含关系</summary>

取 $d=-0.10$、$se=0.05$、df=30、α=0.05、α₁=α₂=0.025。求 $CI_W,CI_L,CI_E,CI_{2\alpha}$，检查包含关系。

**答案**：$t_{0.025}=2.042$，$t_{0.05}=1.697$。$CI_W=(-0.2021,0.0021)$；$CI_L=(-0.1849,0.1849)$；$CI_E=(-0.1849,0)$；$CI_{2\alpha}=(-0.1849,-0.0151)$。$CI_{2\alpha}\subset CI_E\subset CI_L$ 成立；$CI_L\subset CI_W$ 不成立，因为 $|d|=2se>t_\alpha se=0.0849$，0 落在 $CI_L$ 外。
</details>

<details>
<summary>练习 3.6　覆盖率、水平、规模</summary>

用一句话区分三者，并解释「$CI_{2\alpha}$ 的覆盖率是 $1-2\alpha$，检验规模却是 α」。

**答案**：覆盖率是区间包含真值的概率；水平是检验允许的最大 I 类错误；规模是 H0 下实际最大拒绝概率。$CI_{2\alpha}$ 用 ±t_α 构造，双侧尾面积 2α，所以覆盖率为 $1-2α$；但用它做「CI 是否落在 (−δ,δ) 内」的检验时，H0 边界上只有一侧会拒绝，最大拒绝概率是 α，所以规模是 α。
</details>

<details>
<summary>练习 3.7　复算 Example 1 的 EAC 与 CI</summary>

用表 3.1 的 US(ref) 数据，求 US(ref) 的 SD、EAC、EU vs US 的 90% CI，并与表 3.2 比较。

**答案**：US(ref) 的 SD=3.346，EAC=1.5×3.346=5.019≈5.01（书中 5.01；按四舍五入为 5.02）。EU 均值 101.29，US 均值 98.41，差 2.87。90% CI 半宽 $1.645\times3.346\times\sqrt{2/10}=2.455$，CI=(0.41,5.33)，书中 (0.42,5.33)。差异在第二位小数，来自参考 SD 的舍入。
</details>

<details>
<summary>练习 3.8　假阴性与假阳性</summary>

Example 1 与 Example 2 分别说明成对比较法的什么问题？三种同时置信区间版本中，哪一个最保守？

**答案**：Example 1 真实相似（99/101/100），但 EU vs US 的 90% CI 超过 EAC，成对法判不相似——假阴性。Example 2 真实不相似（95/105/100），但三次 CI 都在 EAC 内，成对法判相似——假阳性。least favorable 版本最保守：两个例子中它的 fiducial probability 都是 0.79，Example 1 判 Fail（假阴性），Example 2 判 Fail（正确拒绝）。
</details>

<details>
<summary>练习 3.9　式 (3.10) 的条件</summary>

为什么不能无条件地写 $p_{90\%CI_W}>p_{90\%CI_{2\alpha}}$？

**答案**：若 $\alpha_1=\alpha_2=\alpha/2$，$CI_W$ 与 $CI_{2\alpha}$ 完全相同，两者效能相等，严格大于不成立。严格不等式需要 $\alpha_1\ne\alpha_2$ 且 θ 位于非对称接受区域附近；书中没有给这个条件。本讲的模拟用 90% 的 0.01/0.09、95% 的 0.01/0.04，才复现 (3.10) 的排序。
</details>

<details>
<summary>练习 3.10　样本量：近似 vs 精确</summary>

σ=0.20、θ=0.05、δ=0.20、α=0.05、目标效能 0.80。近似公式给多少？精确 TOST 效能在该 n 是多少？需要多少 n？

**答案**：近似 $n=2(0.2)^2(1.645+0.842)^2/(0.15)^2=21.98$，即 22/组。精确 TOST 效能 n=22 为 0.745；n=26 为 0.807。所以近似公式低估，实际需要约 26/组。
</details>

## 自检（3 道，答案折叠）

<details>
<summary>自检 3.1　用一段话解释 95% 与 90%，不许说「放宽」</summary>

**参考**：95% 用于新药的点假设 TST，90% 用于仿制药/生物类似药的区间假设 TOST。90% 不是把 95% 放宽，而是 TOST 的两个单侧 5% 检验所对应的 $(1-2\alpha)$ 区间；两者都在 α=5% 下控制 size。差别来自假设不同（点 vs 区间）与决策对象不同，不是两个 α 门槛。
</details>

<details>
<summary>自检 3.2　画出 CI 家族并说出包含条件</summary>

**参考**：四条横条 $CI_W$（最宽、可非对称）、$CI_L$（以 0 为中心）、$CI_E$（截在 0）、$CI_{2\alpha}$（以 d 为中心）。当 0 落在 $CI_L$ 内（$|d|\le t_\alpha se$）时，$CI_{2\alpha}\subset CI_E\subset CI_L\subset CI_W$；当 $|d|>t_\alpha se$ 时，$CI_W$ 与 $CI_L$ 的包含方向反转。
</details>

<details>
<summary>自检 3.3　从数据算 TOST 并解释 size</summary>

**参考**：给定 d、se、δ、df，算两个单侧 t 与 p，取 max；算 90% CI，检查是否落在 (−δ,δ)。若两个单侧都拒绝，则 TOST 拒绝 H0。size 是 H0 下最大拒绝概率；在边界上只有一侧可能拒绝，所以 size=α，不是 2α。
</details>

## 英汉术语

| 英文 | 中文 | 备注 |
|---|---|---|
| point hypotheses | 点假设 | 相等性假设 |
| interval hypotheses | 区间假设 | 等效/相似性假设 |
| two-sided test (TST) | 双侧检验 | 新药点假设 |
| two one-sided tests (TOST) | 两单侧检验 | 仿制药/生物类似药 |
| size | 检验规模 | H0 下最大拒绝概率 |
| significance level | 显著性水平 | ≥ size 的任何数 |
| power | 检验效能 | Ha 真时正确拒绝的概率 |
| probability of inconclusiveness | 无定论概率 | p 在 1%–5% 的区域 |
| confidence interval (CI) | 置信区间 | 覆盖概率 |
| coverage | 覆盖率 | 区间包含真值的概率 |
| equivalence acceptance criterion (EAC) | 等效接受标准 | 常为 1.5σ_R |
| pairwise comparisons | 成对比较 | 三次比较 |
| simultaneous confidence interval | 同时置信区间 | original/integrated/least favorable |
| fiducial probability |  fiducial 概率 | 同时置信区间的判定量 |
| false negative | 假阴性 | 真相似判不相似 |
| false positive | 假阳性 | 真不相似判相似 |
| Westlake symmetric CI | Westlake 对称置信区间 | CI_W |
| expanded CI | 扩展置信区间 | CI_E |
| size-α test | size-α 检验 | 规模不超过 α |
| biased test | 有偏检验 | 效能可能低于 α |
| average bioequivalence (ABE) | 平均生物等效性 | 90% CI 落在 0.8–1.25 |
| crossover design | 交叉设计 | 2×2 |
| carryover effect | 携带效应 | 本讲假设无 |
| between-subject variance | 受试者间方差 | σ²_B |
| within-subject variance | 受试者内方差 | σ²_W |
| total variance | 总方差 | σ²_T = σ²_B + σ²_W |
| sequence effect | 序列效应 | Q_k |
| period effect | 时期效应 | P_j |
| direct formulation effect | 制剂直接效应 | F_l |
| adjusted Wald interval | 调整 Wald 区间 | 二分类 |
| Tango score CI | Tango score 置信区间 | 二分类 |
| matched pairs | 匹配对 | 二分类交叉 |
| noncentral t | 非中心 t | 效能计算 |
| operational equivalence | 操作等价 | 决策相同 |
| level-α test | level-α 检验 | 水平不超过 α |
| conservative test | 保守检验 | size < α |
| Type I error | I 类错误 | H0 真时拒绝 |
| Type II error | II 类错误 | Ha 真时不拒绝 |

## 易错点（22 条）

1. **把 90% CI 当成「放宽的 95%」**：它是 TOST 对应的 $(1-2\alpha)$ 区间，不是同一个检验换了置信水平。
2. **把「都是 size-α」当成「两种标准一样严」**：size 只控制 I 类错误，不比较效能、假设或决策对象。
3. **把 TST 显著当成等价成立**：点假设与区间假设方向不同；δ 大时两者可以同时成立，δ 小时可以一个成立一个不成立。
4. **把 TOST 的两个 5% 加成 10%**：H0 是并集，拒绝要求两个单侧都拒绝；size 是 α。
5. **把 max p 当成「没有差异的证据」**：max p 大只说明某一侧没有拒绝，不代表差异为 0。
6. **把「无定论概率」算成 2%**：单侧口径 5%−1%=4%；双侧口径两块合计也是 4%。
7. **把区间假设的 δ 当成显著性水平**：δ 是临床可接受边界，不是 α。
8. **把 (3.5) 的负号照抄**：$\mu_T/\mu_R\le-0.8$ 是印刷错误，应为 0.8。
9. **把 TOST 的无定论当成不存在**：TOST 只是把无定论搬到 CI 跨界的区域。
10. **把 CI_L/CI_E 的覆盖率当成 1−α**：按书中的 t_α 公式，覆盖率是 1−2α；书中标签混用了水平与覆盖率。
11. **把 $CI_{2\alpha}$ 的覆盖率当成检验水平**：覆盖率 1−2α，检验规模 α。
12. **无条件使用 $CI_W\supset CI_L$**：需要 0 落在 CI_L 内；否则方向反转。
13. **无条件使用 (3.10) 的严格不等号**：等尾 α₁=α₂ 时 CI_W=CI_2α。
14. **把 CI_W 当成推荐的 1−α 区间**：它的 size 是 max(α₁,α₂)<α，过于保守。
15. **把 TOST 当成无偏检验**：TOST 是 size-α 但有偏，效能可能低于 α。
16. **把表 3.2/3.4 的 CI 用两样本 t 复算**：书中用参考组 SD 当已知 σ + z；t 区间会更宽。
17. **把 EAC 的 1.5σ_R 用错参考组**：EU vs US、T vs US 用 US(ref) 的 SD；T vs EU 用 EU(ref) 的 SD。
18. **把表 3.2/3.4 的均值差符号当成统一约定**：三行方向不一致，按行内方向读。
19. **把 Example 1 的「成对法 Fail」当成数据错**：它是方法在特定参考变异下的假阴性。
20. **把 least favorable 当成「最差的方法」**：它效能最低，但最能控制 I 类错误，是保守选择。
21. **把二分类表 3.9/3.10 的 L/U 当成有效区间**：它们是边界均值，不是一次模拟的区间。
22. **把附录的序列 1 当成 RT**：附录公式隐含序列 1=TR；按表 3.6 的编号会让 $\hat\nu$ 反号。

## 原书问题记录（第 30–45 条）

30. **式 (3.5) 负号**：$\mu_T/\mu_R\le-0.8$ 应为 $\le0.8$（PDF 92）。
31. **δ=0.8 的尺度混用**：正文说「等效限 δ=0.8」，但 δ 在 (3.3) 是差值限，0.8 是比值下限（PDF 91–92）。
32. **z95%/z99% 未注明单双侧**：无定论概率的面积口径不明；单侧与双侧都可算成 4%（PDF 91）。
33. **EAC 5.01 vs 复算 5.02**：$1.5\times3.346=5.019$，书中 5.01；其余 EAC 一致（PDF 96）。
34. **表 3.2/3.4 均值差符号不一致**：T vs EU 行的方向与 EU vs US、T vs US 相反（PDF 96、98）。
35. **$t_\alpha$ 的两种用法**：在 (3.9) 是单侧上 α 分位数，在 CI_L/E/2α 公式里又直接使用；若按同一定义，CI_L/E 的覆盖率是 1−2α，书中却称 1−α（PDF 101–102）。
36. **包含链缺条件**：$CI_W\supset CI_L\supset CI_E\supset CI_{2\alpha}$ 只在 0 落在 CI_L 内时成立；书中无条件陈述（PDF 102）。
37. **式 (3.10) 的严格不等号缺条件**：等尾 α₁=α₂ 时 CI_W=CI_2α；书中未给 α₁/α₂ 选择（PDF 105）。
38. **表 3.6 的 $(\sigma_T,\sigma_R)$ 三组合未列出**：GMR 与 $\mu_T/\mu_R$ 不一致，GMR 公式未给（PDF 106–108）。
39. **表 3.7/3.8 只列 5 种方法**：正文说比较 9 种，表只展示 5 种，省略理由未写（PDF 107–108）。
40. **表 3.9/3.10 的 95% 区间与 5% 检验口径不一致**：脚注说 95% 区间，正文的区间假设按 5% 单侧；CR1 在 n=24 达 0.118（PDF 109–111）。
41. **L/U 是边界均值**：把多次模拟的下/上界均值拼成区间，不是有效置信区间；只能作描述性汇总（PDF 109–111）。
42. **3.6 的「testing (3)」缺方程号**：按上下文应为 (3.7)（PDF 112）。
43. **3.6 表号误引**：「simulated power ... Table 3.4」应为 Table 3.8（PDF 112）。
44. **附录 Z_α 表示 t 分位数**：$Z_\alpha=t_\alpha(n_1+n_2-2)$，符号混淆（PDF 115）。
45. **附录与表 3.6 的序列编号相反**：附录公式隐含序列 1=TR，表 3.6 脚注说 n1/n2 是 RT/TR；按表 3.6 生成数据会让 $\hat\nu$ 反号（PDF 106、114–115）。

> 顺带记一个拼写问题：PDF 78 把 Westlake 写成 **Westlaske**（第 37 条之外另记，不单独编号）。

## 复习验收清单（28 项）

- [ ] 能写出 (3.1)–(3.5)，并指出 (3.5) 的负号问题；
- [ ] 能解释 TST ↔ 1−α CI、TOST ↔ 1−2α CI；
- [ ] 能解释 TOST 的 size 为什么是 α 不是 2α；
- [ ] 能算无定论概率的 4%；
- [ ] 能说出点假设与区间假设的决策对象差异；
- [ ] 能描述成对比较法的三条批评；
- [ ] 能复述 Example 1/2 的假阴性/假阳性；
- [ ] 能说出三种同时置信区间版本的保守性差异；
- [ ] 能用参考组 SD + z 复算表 3.2/3.4；
- [ ] 能说出 EAC=1.5σ_R 的参考组选择规则；
- [ ] 能写出 CI_W/CI_L/CI_E/CI_2α；
- [ ] 能区分覆盖率、显著性水平、检验规模；
- [ ] 能解释 $CI_{2\alpha}$ 为什么产生 level-α 检验；
- [ ] 能说出 $T_W,T_L,T_E,T_{2\alpha}$ 的规模关系；
- [ ] 能给出 $CI_W\supset CI_L$ 不成立的数值反例；
- [ ] 能写出 (3.10) 的完整排序；
- [ ] 能说出 (3.10) 严格不等号的条件；
- [ ] 能读表 3.7/3.8 的 I 类错误与效能趋势；
- [ ] 能说出 90%CI_L/E/W 的 I 类错误为什么膨胀；
- [ ] 能描述表 3.6 的 252 个情景；
- [ ] 能说出 GMR 与 $\mu_T/\mu_R$ 不一致的问题；
- [ ] 能描述二分类的 (3.11) 与 Adjusted Wald/Tango；
- [ ] 能说出二分类小样本下 TOST 与 CI 不同时等价；
- [ ] 能解释样本量必须按 TOST 框架算；
- [ ] 能复算附录的 $\hat\nu,\hat\tau^2,c$ 与 90% CI；
- [ ] 能说出附录序列编号冲突；
- [ ] 能指出 $t_\alpha$ 与 1−α 标签的口径问题；
- [ ] 能用自己的话回答「95% vs 90% 是不是双重标准」。

## 下一讲

下一讲是**第 4 章　终点选择**（印刷 93–122 / PDF 116–145，`chapter11.html`）。第 3 章把「检验什么假设」讲清楚了；第 4 章要问「用什么终点来检验」：临床终点、替代终点、复合终点、多终点与优先级，以及终点选择如何反过来决定样本量与检验程序。第 3 章的 CI 家族与 size/level 区分，会在第 4 章的多终点与第 5 章的非劣效界值里反复出现。

