# 第 7 章　COVID-19 中的层级复合终点：DARE-19 试验

> 第 6 章讨论的是「样本量不够时怎么加」。这一章换一个问题：**终点本身能不能把患者完整体验到的疾病负担装进去？** 传统复合终点常常只取「第一次事件」或「某个时点的二分类应答」，会把「先好转、后恶化」的信息丢掉，也会把「出院」与「死亡」压成同一个二分类。层级复合终点（hierarchical composite endpoint, HCE）把不同临床事件按严重程度排成一条有序阶梯，用成对比较的**获胜概率 / 获胜优势**来估计疗效。
>
> DARE-19 用这套终点在 COVID-19 住院患者中测试达格列净。试验没有达到显著性，但它把 HCE 的优点与风险都暴露出来：事件端有分离，出院端却贡献了最多患者、且与治疗无关，最终把获胜优势稀释到 1.09。
>
> 作者：Samvel B. Gasparyan、Elaine K. Kowalewski、Joan Buenconsejo、Gary G. Koch（印刷 95–148；7.1 印刷 96–107、7.2 印刷 108–114、附录 A 印刷 116–144）。

## 学习目标

学完这一讲，你应该能：

1. 说出 HCE 与「传统复合终点」「二分类应答者分析」「WHO 有序量表」的区别；
2. 解释 HCE 为什么要求固定随访、每位患者只取一个最重要事件、类别有顺序；
3. 写出成对比较中获胜、失败、并列的定义，以及 $O=W+L+T$ 的计数结构；
4. 写出并互相换算 WP、WO、WR、NB、NNT 五个获胜统计量；
5. 解释 WO 是「获胜概率的 odds」，并列算半胜，且它不是风险比或风险差的同义词；
6. 用正态、对数正态、Bernoulli、比例风险四个例子说明 WO 的分布含义；
7. 复述 ACTT-1 表 7.1 的八类分布，并复算 WP≈0.563、WO≈1.29、NNT=8；
8. 说明为什么同一批 ACTT-1 数据做成应答者分析后 WO≈1.2、NNT=11，序数终点更敏感；
9. 写出 U 统计量的个体获胜比例、SE 与对数尺度置信区间，并解释 A12 的符号问题；
10. 写出无并列/有并列的样本量公式，解释 816、874、826、850 四个数；
11. 复述 DARE-19 的 HCE 五类排序、类内时间/事件数/氧支持子排序；
12. 说出 DARE-19 estimand 的五要素，以及出院、合并治疗、停药分别用什么策略；
13. 说出 DARE-19 的设计参数、主要分析（分层 Cox / log-rank）与结果；
14. 解释为什么「事件端有分离、出院端没影响」会把 WO 拉向 1；
15. 说出 HCE 的随访长度、传递性、缺失数据三类分析风险；
16. 说出附录 A 的分层/协变量调整、与 Fligner–Policello、Somers' D、gamma、Wilcoxon、有序 logistic 的关系。

## 先修检查

| 概念 | 一句话回顾 | 本讲用在哪里 |
|---|---|---|
| 有序终点 | 类别有顺序，但类别间距离未定义 | HCE 的排序基础 |
| 成对比较 | 把处理组每位患者与对照组每位患者比一次 | W/L/T 与 U 统计量 |
| Mann–Whitney / Wilcoxon | 基于秩的两组比较 | WO 的经典等价形式 |
| U 统计量 | 由成对核函数平均得到的估计量 | WP 的 SE 与 CI |
| 比例风险 | 风险比不随时间变化 | WO=1/HR 的特别情形 |
| Cox / log-rank | 半参数生存分析与组间检验 | DARE-19 主要分析 |
| 删失 | 随访未到事件时间 | 缺失随访与传递性 |
| 复合终点 | 多个事件合成一个终点 | HCE 的对照 |
| 应答者分析 | 按阈值把有序终点压成二分类 | ACTT-1 的敏感性对比 |
| Estimand | 精确描述「要估计什么」 | DARE-19 的 ICH 框架 |
| 期中事件 | 治疗后影响终点测量或解释的事件 | 出院、停药、合并治疗 |
| 多重性 / alpha 分割 | 多个主要终点分配总 I 类错误 | DARE-19 双主要终点 |

## 7.1　层级复合终点与获胜优势

### 7.1.1　为什么需要一个「有顺序的复合终点」

设计试验时，主要终点要同时满足三件事：**能被干预改变、临床重要、目标人群 relevant**（印刷 96）。传统做法通常取某一个时点的单个指标，或把多个事件压成「首次事件时间」。这两种做法各有损失：

- **首次事件复合**：只记录第一次心衰住院或心血管死亡，之后的重复事件、出院、症状改善都不进入终点；患者「先好转、后死亡」也只算一次死亡。
- **二分类应答**：把有序量表在某个阈值处切开，阈值往往带有任意性；切得早会丢掉中间状态，切得晚会把「改善」与「恶化」混在一起。
- **时点状态**：只取第 30 天的状态，忽略第 5 天发生的重要恶化；一个患者可能在第 10 天出院、第 20 天死亡，时点量表却只看第 30 天。

HCE 的思路是：**把整个固定随访期内患者经历的最重要事件排成一个有序阶梯，每位患者只落在其中一个类别；类别越高（或越低，取决于编码）代表结局越好。** 这样，改善（出院、症状缓解）与恶化（器官功能障碍、死亡）进入同一个终点，重复事件、事件发生时间、支持治疗强度也可以在类内继续排序（印刷 96–97）。

一个关键例子：患者先症状改善，后来死亡。HCE 不会因为「先好转」而把死亡降级；死亡是最高优先级，患者直接进入死亡类。**排序看的是最严重事件，不是最后状态。**

HCE 与分析方法要分开看。HCE 是**终点定义**；它可以由获胜优势分析，也可以由有序 logistic 回归、比例优势模型分析。反过来，获胜优势也不只用于 HCE：偏态连续指标、有序分类指标都可以用，它本质上是 Mann–Whitney–Wilcoxon 检验的一个效应量版本（印刷 97）。因此方案里要分别写清「HCE 怎么定义」与「主要分析用什么方法」。

### 7.1.2　HCE 的构造：五个决定

一个可解释、可复现的 HCE 至少要做五个决定（印刷 96–97、110）：

1. **固定随访期**：所有患者在同一固定窗口内被评价，例如 30 天、90 天、1 年。固定随访是 HCE 的核心；共享随访期（shared follow-up）虽然也能做两两比较，但会破坏传递性（见 7.1.7）。
2. **类别顺序**：按临床严重程度从最差到最好（或反过来）排列。死亡通常最差；出院/无症状通常最好。
3. **每位患者一个类别**：患者只进入一个类别，取随访期内最重要的事件；不能同时算「出院」又算「死亡」。
4. **类内排序**：同一类别内用事件发生时间、事件次数、氧支持水平等进一步区分，减少并列、提高敏感性。例如 DARE-19 的 IV 类按氧支持从高到低分成 IV.1–IV.3。
5. **编码方向**：全篇统一「数值越大越好」或「数值越大越差」。ACTT-1 的八类量表中 1 最好、8 最差；DARE-19 的五类中 V 最好、I 最差。读表前先确认方向，否则 W/L 会全反。

### 7.1.3　成对比较：获胜、失败与并列

设处理组有 $n_1$ 位患者，对照组有 $n_0$ 位患者。把处理组每一位患者与对照组每一位患者配成一对，共有

$$
O=n_1n_0
$$

次比较。对每一对：

- 处理组患者结局更好：记一次**获胜**（win, $W$）；
- 处理组患者结局更差：记一次**失败**（loss, $L$）；
- 两人结局相同（同一类别且类内无法区分）：记一次**并列**（tie, $T$）。

于是 $O=W+L+T$。如果类别编码「越大越好」，则 $Y_j>X_i$ 为获胜；如果编码「越大越差」（如 ACTT-1），则 $Y_j<X_i$ 为获胜。**符号方向必须跟着编码走。**

在连续、无并列的终点上，$T=0$，$W+L=O$；在有序分类终点上，并列往往很多，尤其当某一类占大多数时。后面会看到，DARE-19 有 7.5% 的成对比较是并列；ACTT-1 若只看类别，约有 20.1% 并列（考虑类内时间后才下降）。

### 7.1.4　五个获胜统计量

由 $W,L,T,O$ 定义五个量（印刷 97–98）：

$$
WP=\frac{W+0.5T}{O},
$$

$$
WR=\frac{W}{L},
$$

$$
WO=\frac{W+0.5T}{L+0.5T}=\frac{WP}{1-WP},
$$

$$
NB=\frac{W-L}{O}=2WP-1=\frac{1}{NNT},
$$

$$
NNT=\frac{1}{2WP-1}=\frac{WO+1}{WO-1}.
$$

逐条解释：

- **WP（win probability，获胜概率）**：所有配对中，处理组获胜的比例；并列一人一半。WP=0.5 表示没有方向性差异；WP>0.5 表示处理组更好。
- **WR（win ratio，获胜比）**：只算获胜与失败，完全忽略并列。它的优点是解释直观（「赢的次数是输的几倍」），缺点是并列多时分子分母都很小、估计不稳定；若 $L=0$，WR 无穷大。
- **WO（win odds，获胜优势）**：获胜的 odds，并列算半胜。它是本讲的主角，因为它在并列多时仍稳定，且与 Mann–Whitney odds 等价。
- **NB（net benefit，净获益）**：获胜比例减失败比例，等于 $2WP-1$；可正可负。
- **NNT（number needed to treat，需治疗人数）**：治多少位患者才能多得到一位「结局更好」的患者。它只对 $WP>0.5$ 有定义；若处理组更差，应报告 NNT to harm，即用 $1-WP$ 反号。

由 WP、WR、O 可以反解 W、L、T（式 (1)，印刷 98）：

$$
L=O\frac{2WP-1}{WR-1},\qquad
W=WR\,L,\qquad
T=O\left[1-(WR+1)\frac{2WP-1}{WR-1}\right].
$$

这组式子说明：**WP、WR、WO 不是三个独立事实，而是同一组 W/L/T 的三种投影。** 报告时最好把 W、L、T 的原始计数一起给出，读者才能判断并列有多严重。

### 7.1.5　WO 的分布解释：它不是「风险比」

把处理组结局看作随机变量 $\eta$，对照组看作 $\xi$，两者独立。定义

$$
\theta=P(\eta>\xi)+0.5P(\eta=\xi),
$$

$$
\kappa=\frac{\theta}{1-\theta}
=\frac{P(\eta>\xi)+0.5P(\eta=\xi)}
{P(\eta<\xi)+0.5P(\eta=\xi)}.
$$

这就是 WO 的总体定义。$\theta>0.5$（$\kappa>1$）表示处理组「赢」；$\theta=0.5$（$\kappa=1$）表示平；$\theta<0.5$（$\kappa<1$）表示输。它与「风险差」「风险比」「 hazard ratio」都不是同一个量，下面四个例子说明它的分布含义（印刷 98–101）。

**例 1：正态分布。** 若 $\xi\sim N(m_1,\sigma_1^2)$、$\eta\sim N(m_2,\sigma_2^2)$，则

$$
\theta=\Phi\left(\frac{m_2-m_1}{\sqrt{\sigma_1^2+\sigma_2^2}}\right).
$$

- $\xi\sim N(0,1)$、$\eta\sim N(1,1)$：$\theta=\Phi(1/\sqrt2)=0.760$；
- $\xi\sim N(0,1)$、$\eta\sim N(1,4)$：$\theta=\Phi(1/\sqrt5)=0.673$。

均值差同为 1，但方差越大，WO 越接近 1。**WO 对分布的形状与离散度敏感，不只是均值差。**

**例 2：对数正态。** 若 $\log\xi\sim N(m_1,\sigma_1^2)$、$\log\eta\sim N(m_2,\sigma_2^2)$，则

$$
\theta=\Phi\left(\frac{m_2-m_1}{\sqrt{\sigma_1^2+\sigma_2^2}}\right)
=\Phi\left(\frac{\log\{\mathrm{median}(\eta)/\mathrm{median}(\xi)\}}
{\sqrt{\sigma_1^2+\sigma_2^2}}\right).
$$

所以 WO 也可以读成「中位数比值的标准化版本」。

**例 3：Bernoulli。** 若 $\xi\sim\mathrm{Bern}(q)$、$\eta\sim\mathrm{Bern}(p)$，则

$$
\theta=\frac{p-q+1}{2}.
$$

$p=0.6$、$q=0.3$ 时 $\theta=0.650$，$\kappa=1.857$。注意：风险差是 0.3，但 WO 是 1.86；两者不能互相替代。

**例 4：比例风险。** 若无删失、无并列、且风险比 $HR$ 恒定，则

$$
S_\eta(t)=S_\xi(t)^{HR},\qquad
\kappa=\frac{1}{HR},\qquad
\theta=\frac{1}{HR+1}.
$$

$HR=0.8$ 时 $\kappa=1.25$、$\theta=0.556$。这就是 DARE-19 用 Cox 回归估计 WO 的理论依据；但要注意，它成立需要**无删失、无并列、比例风险**三个条件。DARE-19 有少量删失、用 Efron 处理并列，因此 Cox 得到的 WO 是近似，不是恒等式。

最后，**WO=1 不一定代表两个分布完全相同**。若两个正态分布均值相同、方差不同，$\theta=0.5$，但分布明显不同。WO 只比较「谁更可能赢」，不检验整个分布的所有特征。

### 7.1.6　ACTT-1：从八类有序量表到 WO

ACTT-1 是一项双盲、随机、安慰剂对照试验，入组住院且有空泡性下呼吸道感染的 COVID-19 成人，比较静脉瑞德西韦与安慰剂（印刷 101）。第 15 天用八类有序量表评价临床状态（表 7.1，印刷 101）：

| 等级 | 瑞德西韦，n（%） | 安慰剂，n（%） |
|---|---|---|
| 1 | 99 (23) | 76 (19) |
| 2 | 158 (36) | 127 (31) |
| 3 | 11 (3) | 6 (1) |
| 4 | 23 (5) | 20 (5) |
| 5 | 34 (8) | 40 (10) |
| 6 | 16 (4) | 14 (3) |
| 7 | 60 (14) | 72 (18) |
| 8 | 33 (8) | 55 (13) |

等级 1 最好、8 最差；两组分别有 434 与 410 位患者有第 15 天非缺失状态。原书报告的比例优势模型 OR=1.5（95% CI 1.2–1.9），$p=0.001$（印刷 101）。

把每位瑞德西韦患者与每位安慰剂患者比一次，共 $434\times410=177{,}940$ 对。因为等级数字越大越差，瑞德西韦患者等级**小于**安慰剂患者时算获胜。本讲 R 脚本 `code/chapter-07.R` 逐对计数得到：

- $W=82{,}272$，$L=59{,}833$，$T=35{,}835$，$O=177{,}940$；
- $WP=(82{,}272+0.5\times35{,}835)/177{,}940=0.5631$；
- $WO=0.5631/(1-0.5631)=1.2886$；
- $NB=2\times0.5631-1=0.1261$；
- $NNT=1/0.1261=7.93$，向上取整 **8**。

原书表 7.2（印刷 101）报告：WP=0.56（95% CI 0.53–0.60），WO=1.29（1.11–1.5），NB=0.13（0.05–0.20），NNT=8（4–15），$p=0.001$。复算与报告值在两位小数内一致；SE/CI 的差异见 7.1.7 的复算说明。

**应答者分析对照。** 若把等级 1–2 定义为「改善」，3–8 定义为「未改善/恶化」，则：

- 瑞德西韦改善 257/434=**59.2%**；安慰剂 203/410=**49.5%**；
- 风险差 $RD=0.097$（约 9.7 个百分点）；
- 二分类的 WO=(0.592×0.505)/(0.408×0.495)≈**1.215**；
- NNT=1/RD≈10.30，向上取整 **11**。

原书报告 59% vs 50%、9%、WO=1.2、NNT=11（印刷 102）。序数分析的 NNT=8，比应答者分析的 11 更小；标准化效应量 SES 也从约 0.20 提高到 0.227（以 SD=0.5578 计），约高 13.5%。**同一批数据，保留顺序信息就能多看见一点疗效。**

### 7.1.7　估计、标准误与置信区间

附录 A.1 用 U 统计量理论给出估计与推断（印刷 116–119）。核心是把每位患者的「个体获胜比例」先算出来：

$$
p_j=\frac{1}{n_1}\sum_{i=1}^{n_1}
\left[I(Y_j>X_i)+0.5I(X_i=Y_j)\right],
$$

$$
q_i=\frac{1}{n_0}\sum_{j=1}^{n_0}
\left[I(X_i<Y_j)+0.5I(X_i=Y_j)\right],
$$

$$
\hat\theta=\frac{1}{n_0}\sum_{j=1}^{n_0}p_j
=1-\frac{1}{n_1}\sum_{i=1}^{n_1}q_i.
$$

其中 $Y_j$ 是处理组第 $j$ 位患者，$X_i$ 是对照组第 $i$ 位患者。$\hat\theta$ 就是 WP，$\hat\kappa=\hat\theta/(1-\hat\theta)$ 就是 WO。

标准误为

$$
SE=\sqrt{\frac{\widehat{var}(Y_2^0)}{n_0}
+\frac{\widehat{var}(Y_1^0)}{n_1}},
$$

其中

$$
\widehat{var}(Y_2^0)=\frac{1}{n_0}\sum_j(p_j-\hat\theta)^2,\qquad
\widehat{var}(Y_1^0)=\frac{1}{n_1}\sum_i(q_i-(1-\hat\theta))^2.
$$

检验 $H_0:\theta=0.5$（等价于 $\kappa=1$）用

$$
Z=\frac{\hat\theta-0.5}{SE}.
$$

WP 的置信区间是 $\hat\theta\pm z_{1-\alpha/2}SE$。WO 的置信区间若直接把 $f(x)=x/(1-x)$ 套到上下界，可能得到负的下界；更好的做法是在对数尺度上构造：

$$
\hat\kappa\exp\left\{\pm z_{1-\alpha/2}
\frac{SE}{\hat\theta(1-\hat\theta)}\right\}.
$$

**A12 的印刷符号问题。** 原书式 (A12)（印刷 118）把上下界都印成 $\exp(-Z\cdot SE/[\hat\theta(1-\hat\theta)])$，这样上下界相同、区间退化成一个点。正确写法应是下界取负号、上界取正号。本讲按正确写法使用，并在「原书问题记录」中单列（#18）。

**秩的捷径。** 逐对比较是 $O(n_1n_0)$，大样本时计算量大。附录 A.1 给出等价公式：把两组患者合并排序，设 $R_{2j}$ 为处理组第 $j 位患者在合并样本中的秩，$\tilde R_{2j}$ 为其在处理组内部的秩，则

$$
p_j=\frac{R_{2j}-\tilde R_{2j}}{n_1},\qquad
\hat\theta=\frac12+\frac{\bar R_2-\bar R_1}{N},\quad N=n_1+n_0.
$$

也就是说，**只要算合并秩与组内秩，就能得到 WP**，不必真的做所有配对。ACTT-1 的 W/L/T 可以用这个公式复核；本讲 R 脚本为了直观用了逐对循环，两种写法应得到同一个 WP。

**复算说明。** 本讲式 (A7)/(A8) 给出 ACTT-1 的 $SE=0.0202$，$Z=3.126$，$p=0.0018$；WP 的 95% CI 为 (0.524, 0.603)，WO 的 95% CI 为 (1.097, 1.513)。原书报告 $SE=0.0192$、$SD=SE\sqrt{844}=0.5578$，WO CI 为 (1.11, 1.5)。点估计（WP、WO、NNT）在两位小数内一致，但复算 CI 略宽。可能原因是原书用了不同的方差估计或 SAS 实现；本讲不声称逐位复现，只把复算当作量级与符号的核对。

### 7.1.8　分析考量：随访长度、传递性、缺失

**（1）随访长度。** HCE 要求固定随访，但试验整体不必是固定随访设计；只要所有患者有一个**最小固定随访期**，就可以在这个窗口内构造 HCE（印刷 104）。例如事件驱动试验可以让患者至少随访 1 年，同时继续随访到预定事件数；1 年窗口的 HCE 可以作为主要或次要终点。

固定随访期内还可以做**纵向 HCE**：把 30 天切成多个固定区间，分别计算 HCE，观察 WO 随时间的变化。图 7.2 的例子把「死亡」与「存活者症状评分变化」合成 HCE；症状端的效应较大，但随访越长，死亡端的贡献越大，整体 WO 反而下降（印刷 104–105）。这说明**随访长度不是中性的设计选择**：它决定各成分在终点中的权重。

**（2）传递性。** 传递性指：若 A<B、B<C，则应有 A<C。共享随访期的成对比较不要求固定随访，不同配对的实际比较窗口不同，因此可能破坏传递性。图 7.3 的例子（印刷 105）：A 与 B 在共享窗口内都只住院一次，但 A 住院更早，所以 A<B；B 死亡，所以 B<C；然而 A 与 C 的共享窗口不同，C 住院更早，比较得到 A>C。于是 A<B<C 但 A>C，形成循环。

固定随访可以避免这种循环，因为所有患者在同一窗口内排序。但即使固定随访，提前退出、删失、缺失事件仍可能重新引入不可传递的比较；这时 U 统计量的标准误理论可能不适用，结果解释也会出现悖论（印刷 105）。**这是 HCE 的硬约束，不是软件能自动修好的。**

**（3）缺失。** HCE 有两类缺失（印刷 106）：

- **随访不完整**：患者失访、撤回知情，固定窗口后半段没有观察到。处理办法是对未观察区间做多重插补：用已观察患者的死亡/住院分布模拟事件，取「已观察 + 插补」中最严重的事件；重复多次，用 Rubin 规则合并。图 7.4 展示了这个思路。
- **类内排序信息缺失**：患者已知进入某一类（例如已知死亡），但死亡日期缺失，无法在类内排序。处理办法是用该类已知日期患者的**中位秩**填补。DARE-19 对缺失日期正是这样做（印刷 112）。

两类缺失要分开处理：前者影响「进哪一类」，后者只影响「类内第几名」。把两者混成一个「缺失」会丢掉重要信息。

### 7.1.9　Maraca 图：把 HCE 的各个成分摊开

HCE 的一个解释难点是：一个 WO 数字把死亡、器官事件、出院、症状评分全压在一起，读者看不出治疗到底在哪一段起作用。Maraca 图（Karpefors、Lindholm、Gasparyan，2023）把 HCE 拆成左右两部分（印刷 107–108）：

- **左半部分**：按临床重要性从最差到较好排列的时间事件，用嵌套的 Kaplan–Meier 曲线显示累计发生率。每个事件类别的曲线从上一类别的终点接续，因此最左边的曲线是「死亡」，往右逐步变成「死亡或 >1 次事件」「死亡或至少 1 次事件」「死亡/事件/仍在住院」的累计比例。
- **右半部分**：连续结局（例如症状评分变化、院外天数）的水平小提琴图 + 嵌套箱线图；中位线越靠右，处理组越好。
- **宽度**：每个类别在整体人群中的占比决定该段在横轴上的宽度。宽度大说明大多数患者由这个成分决定；如果这个成分对治疗不敏感，它就会稀释整体效应。

图 7.5 的教学示例（印刷 107）：处理组 I–IV 累计约 45%，对照组约 65%；连续结局的中位变化约 11 vs 1，差约 10。左段曲线分离说明处理组减少了严重事件，右段右移说明症状改善。**Maraca 图不是替代检验，而是解释 WO 的来源。**

DARE-19 的图 7.6（印刷 113）给出另一个教训：I–IV 的累计曲线有分离（达格列净约 12.0%，安慰剂约 14.5%），但 V 类「出院」占了绝大多数患者，且原书正文明确说 V 类未受治疗影响。出院端贡献了最多配对，却不携带治疗信号，于是总体 WO 只有 1.09。**终点包含了一个「人多但无效」的成分，就把事件端的差异稀释了。**

## 图 7.1　ACTT-1：序数终点 vs 应答者分析

```html
<div class="viz" data-viz id="viz-07-actt">
  <div class="viz-head">
    <p class="viz-title">图 7.1　同一批 ACTT-1 数据，两种切法</p>
    <p class="viz-sub">左/上：八类有序分布（表 7.1，印刷 101）。切换为「应答者」后，等级 1–k 合并为改善，其余为未改善；滑块改变阈值 k。读数给出 WP、WO、NNT 与风险差。k=2 时与原书的 59% vs 50%、WO≈1.2、NNT=11 对齐。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v7-mode">分析方式</label>
        <select id="v7-mode">
          <option value="ordinal">八类有序（WO）</option>
          <option value="responder">二分类应答者</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v7-cut">改善阈值 k（等级 1–k）</label>
        <input id="v7-cut" type="range" min="1" max="7" step="1" value="2">
        <span class="ctl-val" id="v7-cut-val">2</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v7-actt" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v7-actt-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>瑞德西韦</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>安慰剂</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-07-actt");
    var canvas = document.getElementById("v7-actt");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var mode = document.getElementById("v7-mode");
    var cut = document.getElementById("v7-cut");
    var cutVal = document.getElementById("v7-cut-val");
    var read = document.getElementById("v7-actt-readout");
    var rd = [99, 158, 11, 23, 34, 16, 60, 33];
    var pb = [76, 127, 6, 20, 40, 14, 72, 55];
    var nR = 434, nP = 410;

    function stats(W, L, T, O) {
      var WP = (W + 0.5 * T) / O;
      var WO = WP / (1 - WP);
      var NB = 2 * WP - 1;
      var NNT = NB > 0 ? Math.ceil(1 / NB - 1e-9) : Infinity;
      return { WP: WP, WO: WO, NB: NB, NNT: NNT };
    }

    function drawOrdinal() {
      var W = 0, L = 0, T = 0;
      for (var i = 1; i <= 8; i++) {
        for (var j = 1; j <= 8; j++) {
          if (i < j) W += rd[i - 1] * pb[j - 1];
          else if (i > j) L += rd[i - 1] * pb[j - 1];
          else T += rd[i - 1] * pb[j - 1];
        }
      }
      var O = nR * nP;
      var s = stats(W, L, T, O);
      var chart = new C.Chart(canvas, {
        height: 320,
        margin: { top: 34, right: 24, bottom: 58, left: 50 },
        xDomain: [0.4, 8.6], yDomain: [0, 40],
        yTicks: 4, xTickValues: [1, 2, 3, 4, 5, 6, 7, 8],
        xLabel: "有序等级（1 最好 → 8 最差）",
        yLabel: "患者百分比（%）",
        xFormat: function (v) { return String(Math.round(v)); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales().axes();
      var bw = 0.34;
      for (var k = 1; k <= 8; k++) {
        var pr = rd[k - 1] / nR * 100;
        var pp = pb[k - 1] / nP * 100;
        chart.rect(k - 0.40, 0, bw, pr, { color: "var(--series-1)" });
        chart.rect(k + 0.06, 0, bw, pp, { color: "var(--series-2)" });
        chart.text(chart.x(k - 0.23), chart.y(pr) - 7, pr.toFixed(0), {
          anchor: "middle", size: 9, color: "var(--series-1)", weight: 600
        });
        chart.text(chart.x(k + 0.23), chart.y(pp) - 7, pp.toFixed(0), {
          anchor: "middle", size: 9, color: "var(--series-2)", weight: 600
        });
      }
      read.innerHTML =
        "八类有序：W=<b>" + W + "</b>，L=<b>" + L + "</b>，T=<b>" + T + "</b>，O=<b>" + O + "</b>。" +
        "WP=<b>" + s.WP.toFixed(3) + "</b>，WO=<b>" + s.WO.toFixed(3) + "</b>，" +
        "NB=<b>" + s.NB.toFixed(3) + "</b>，NNT=<b>" + s.NNT + "</b>。" +
        "<br>SES≈" + (s.NB / 0.5578).toFixed(3) + "（SD=0.5578；数据独立 SD=0.577 时约 " +
        (s.NB / (1 / Math.sqrt(3))).toFixed(3) + "）。" +
        "<br>原书表 7.2：WP .56（.53–.60），WO 1.29（1.11–1.5），NNT 8（4–15），SES .227。";
    }

    function drawResponder() {
      var k = +cut.value;
      cutVal.textContent = k;
      var impR = 0, impP = 0;
      for (var i = 0; i < k; i++) { impR += rd[i]; impP += pb[i]; }
      var W = impR * (nP - impP);
      var L = (nR - impR) * impP;
      var T = nR * nP - W - L;
      var s = stats(W, L, T, nR * nP);
      var RD = impR / nR - impP / nP;
      var pR = impR / nR * 100, pP = impP / nP * 100;
      var chart = new C.Chart(canvas, {
        height: 320,
        margin: { top: 34, right: 24, bottom: 58, left: 50 },
        xDomain: [0.3, 2.7], yDomain: [0, 100],
        yTicks: 5, xTickValues: [1, 2],
        xLabel: "二分类结局（阈值 k=" + k + "）",
        yLabel: "患者百分比（%）",
        xFormat: function (v) { return v === 1 ? "改善" : "未改善"; },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales().axes();
      var bw = 0.34;
      chart.rect(0.68, 0, bw, pR, { color: "var(--series-1)" });
      chart.rect(1.06, 0, bw, pP, { color: "var(--series-2)" });
      chart.rect(1.68, 0, bw, 100 - pR, { color: "var(--series-1)", opacity: 0.55 });
      chart.rect(2.06, 0, bw, 100 - pP, { color: "var(--series-2)", opacity: 0.55 });
      chart.text(chart.x(0.85), chart.y(pR) - 7, pR.toFixed(1), {
        anchor: "middle", size: 9, color: "var(--series-1)", weight: 600
      });
      chart.text(chart.x(1.23), chart.y(pP) - 7, pP.toFixed(1), {
        anchor: "middle", size: 9, color: "var(--series-2)", weight: 600
      });
      read.innerHTML =
        "改善（等级 1–" + k + "）：瑞德西韦 <b>" + pR.toFixed(1) + "%</b>，" +
        "安慰剂 <b>" + pP.toFixed(1) + "%</b>；风险差 <b>" + RD.toFixed(3) + "</b>。" +
        "WO=<b>" + s.WO.toFixed(3) + "</b>，NNT=<b>" + s.NNT + "</b>，" +
        "SES（SD=0.50）=<b>" + (s.NB / 0.5).toFixed(3) + "</b>。" +
        "<br>k=2 时原书报告 59% vs 50%、WO 1.2、NNT 11；本讲复算 59.2% vs 49.5%、WO 1.215、NNT 11。" +
        "序数分析的 NNT=8 更小，说明保留等级信息更敏感。";
    }

    function draw() {
      cutVal.textContent = cut.value;
      cut.disabled = (mode.value !== "responder");
      if (mode.value === "ordinal") drawOrdinal();
      else drawResponder();
    }
    mode.addEventListener("change", draw);
    cut.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

## 图 7.2　HCE 的排序阶梯与 maraca 读法（DARE-19 示意）

```html
<div class="viz" data-viz id="viz-07-hce">
  <div class="viz-head">
    <p class="viz-title">图 7.2　DARE-19 的五类 HCE：谁在赢，谁在稀释</p>
    <p class="viz-sub">上表是表 7.5（印刷 110）的排序阶梯；下图按图 7.6（印刷 113）目测重绘，只表示类别构成，不是原始 KM 曲线。达格列净 I–IV 累计约 12.0%，安慰剂约 14.5%；其余为 V 类出院。V 类占 85–88%，若它与治疗无关，大量配对会落在同一类，WO 被拉向 1。</p>
  </div>
  <div class="viz-body">
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <table class="table" style="font-size:.84rem;margin:0 0 1em">
      <thead><tr><th>排序</th><th>类别</th><th>方向与类内排序</th></tr></thead>
      <tbody>
        <tr><td>I</td><td>死亡</td><td>最差；死亡越早越差；出院后死亡仍归 I 类</td></tr>
        <tr><td>II</td><td>新发或加重的器官功能障碍事件 &gt;1 次</td><td>事件次数越多越差；事件越早越差</td></tr>
        <tr><td>III</td><td>一次新发或加重的器官功能障碍事件</td><td>同上，仅一次</td></tr>
        <tr><td>IV</td><td>第 30 天仍在住院</td><td>IV.1 高流量氧（较差）→ IV.2 补充氧 → IV.3 不需氧（较好）</td></tr>
        <tr><td>V</td><td>第 30 天前已出院</td><td>最好；出院越早越好</td></tr>
      </tbody>
    </table>
    <div id="v7-maraca" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v7-maraca-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--danger)"></span>I–IV：死亡或器官事件/仍在住院（越低越好）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>V：出院（越高越好）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-07-hce");
    var canvas = document.getElementById("v7-maraca");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var read = document.getElementById("v7-maraca-readout");
    var dapaSevere = 12.0, pboSevere = 14.5;
    var chart = new C.Chart(canvas, {
      height: 300,
      margin: { top: 28, right: 24, bottom: 48, left: 54 },
      xDomain: [0.4, 2.6], yDomain: [0, 108],
      yTickValues: [0, 20, 40, 60, 80, 100], xTickValues: [1, 2],
      xLabel: "治疗组（按图 7.6 目测重绘）",
      yLabel: "患者构成（%）",
      xFormat: function (v) { return v === 1 ? "达格列净 10 mg" : "安慰剂"; },
      yFormat: function (v) { return v.toFixed(0); }
    });
    chart.setScales().axes();
    var bw = 0.76;
    // 底部 V 类（出院），顶部 I–IV 类（严重结局）
    chart.rect(0.62, 0, bw, 100 - dapaSevere, { color: "var(--series-3)", opacity: 0.82 });
    chart.rect(0.62, 100 - dapaSevere, bw, dapaSevere, { color: "var(--danger)", opacity: 0.82 });
    chart.rect(1.62, 0, bw, 100 - pboSevere, { color: "var(--series-3)", opacity: 0.55 });
    chart.rect(1.62, 100 - pboSevere, bw, pboSevere, { color: "var(--danger)", opacity: 0.55 });
    chart.text(chart.x(1), chart.y(103), "I–IV " + dapaSevere.toFixed(1) + "% · V " + (100 - dapaSevere).toFixed(1) + "%", {
      anchor: "middle", size: 10, weight: 700, color: "var(--ink-2)"
    });
    chart.text(chart.x(2), chart.y(103), "I–IV " + pboSevere.toFixed(1) + "% · V " + (100 - pboSevere).toFixed(1) + "%", {
      anchor: "middle", size: 10, weight: 700, color: "var(--ink-2)"
    });
    read.innerHTML =
      "达格列净：I–IV 约 <b>12.0%</b>，V 约 <b>88.0%</b>；安慰剂：I–IV 约 <b>14.5%</b>，V 约 <b>85.5%</b>。" +
      "<br>事件端达格列净更低（好），但 V 类人数最多。原书正文说 V 类「出院」未受治疗影响；" +
      "于是大多数配对在 V 类内部比较，治疗信号被稀释，总体 WO 只有 1.09。" +
      "<br><b>教学结论</b>：HCE 不是「把越多事件塞进去越好」。要问每个成分是否<b>人多</b>、是否<b>对治疗敏感</b>、是否与其它成分<b>相关</b>。" +
      "本图为示意重绘，数值为目测，不可当作 DARE-19 原始数据。";
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

## 7.2　DARE-19 试验

### 7.2.1　COVID-19 的终点难题

DARE-19（NCT04350593）是一项国际、多中心、随机、双盲、安慰剂对照试验，评价达格列净 10 mg 每日一次、共 30 天，用于因 COVID-19 呼吸衰竭住院、且至少有一个心肾代谢危险因素（高血压、2 型糖尿病、动脉粥样硬化性心血管病、心衰、慢性肾病）的成人。试验在 7 个国家 95 个中心随机化 1250 位患者（印刷 108）。目标是回答两个问题：达格列净能否**预防临床恶化**（减少并发症），以及能否**增加无并发症的恢复/出院**。

COVID-19 的终点设计有三个难点（印刷 109）：

- 大多数患者无症状或轻症，但一部分发展为呼吸衰竭、住院、死亡；治疗目标是「治愈」，而「恢复」通常定义为固定窗口内出院或临床状态改善。
- 二分类「恢复」会损失信息、降低功效；阈值「改善多少算改善」又带有任意性，往往需要额外数据来论证。
- 时点有序量表只取某个时点的状态，不记录基线到该时点之间发生的重大事件。

WHO 的八类有序量表（表 7.4，印刷 109）是常用的 COVID-19 终点：1=未住院、活动不受限；2=未住院但活动受限/需家庭氧疗；3=住院、不需辅助氧、不需持续医疗照护；4=住院、不需辅助氧但需持续照护；5=住院、需任何辅助氧；6=住院、需无创通气或高流量氧；7=住院、有创机械通气或 ECMO；8=死亡。等级越高越差。

WHO 量表有三个共同特征（印刷 110）：

1. 包含死亡（最差）与出院（最好）；
2. 只在固定时点评价，不记录时点之前的事件；
3. 取「最新观察状态」，而不是「最严重事件」；只有死亡是例外，死亡可在窗口内任何时间发生。

对以抗病毒为机制、主要改善氧需求与出院时间的药物，WHO 量表是合适的。但它有一个关键局限：**如果患者在住院期间发生器官功能障碍、随后出院，WHO 量表会把他归为「恢复」，因为最后一次观察是出院；DARE-19 的 HCE 则会按住院期间最严重的事件把他归入器官事件类。** 这就是 DARE-19 要定制 HCE 的原因（印刷 110）。

### 7.2.2　达格列净与 DARE-19 的 HCE

达格列净是 SGLT2 抑制剂，在慢性心肾疾病中有器官保护证据，但没有已知抗病毒作用（印刷 110）。因此，DARE-19 的 HCE 不能照搬「抗病毒药」的 WHO 量表，而要把**心肾代谢器官功能障碍事件、死亡、住院延长、出院**放到同一条阶梯上，检验达格列净在急性 COVID-19 中是否有器官保护作用。

表 7.5（印刷 110）给出 DARE-19 HCE 的五类排序。注意：**V 类最好，I 类最差；类别数字越大越好。** 这与 ACTT-1 的八类量表方向相反，读表时必须先确认。

| 排序 | 类别 | 说明 |
|---|---|---|
| I | 死亡 | 最差；包括出院后死亡 |
| II | 新发或加重的器官功能障碍事件超过一次 | 事件次数越多越差 |
| III | 一次新发或加重的器官功能障碍事件 | |
| IV | 随访结束（第 30 天）时仍在住院 | 按氧支持分 IV.1 高流量氧、IV.2 补充氧、IV.3 不需氧；IV.3 最好 |
| V | 第 30 天前已出院 | 最好；出院越早越好 |

HCE 的「恢复」定义比「出院」更严格（印刷 110）：

1. 第 30 天前或当天出院，且住院期间无恶化，第 30 天存活；或
2. 第 30 天仍在住院，但 30 天内无恶化，且不需氧支持。

这个定义把「出院了但住院期间明显恶化」排除在「恢复」之外，因此更接近患者真实疾病负担。类内排序还利用事件时间、事件次数、氧支持水平减少并列、提高敏感性（印刷 110）。

**与 WHO 量表的关键差别**：DARE-19 HCE 记录住院期间器官功能障碍，并纳入出院后死亡；WHO 量表只看最新状态。对于有器官保护作用、但无抗病毒作用的达格列净，这个差别决定了终点能否捕捉到预期效应。

### 7.2.3　Estimand：先定义「要估计什么」

DARE-19 按 ICH E9(R1) 的 estimand 框架写清五要素（印刷 111）：

| 要素 | DARE-19 的定义 |
|---|---|
| 目标人群 | 有心血管、代谢或肾脏危险因素，因 COVID-19 严重（但非危重）呼吸衰竭住院的成人 |
| 治疗条件 | 达格列净 10 mg 每日一次 + 标准治疗，vs 标准治疗，30 天 |
| 终点 | 表 7.5 的 HCE 恢复终点 |
| 人群水平汇总 | 获胜优势 WO |
| 期中事件处理 | 出院：复合策略（写进终点）；合并治疗/停药：治疗政策（忽略）；死亡：写进复合终点 |

Estimand 的核心是**期中事件（intercurrent event）**：治疗开始后发生、影响终点测量或解释的事件。DARE-19 的处理是：

- **出院**：它是 HCE 排序的一部分（V 类），因此用**复合策略**，不是把出院后数据删掉；
- **合并治疗、研究药物停用**：用**治疗政策策略**，即不管是否停药/加药，都按随机化组分析；
- **死亡**：写进复合终点最差类别。

这样一来，「达格列净是否改善恢复」这个问题与「停药后怎么办」「出院怎么算」在定义层面就对齐了，而不是分析完再补解释。**HCE 的定义、estimand 与分析方法是三层，不能混写。**

### 7.2.4　设计、缺失与主要分析

**设计。** HCE 是 DARE-19 的两个双主要终点之一；另一个主要终点针对临床恶化（死亡或器官功能障碍）。总双侧 α=5% 分给两个主要终点，每个 2.5%。设计假设 WO=1.23，80% 功效，按式 (A23) 需要约 1200 位患者；最小可检测 WO=1.15，对应 NNT=15（印刷 112）。实际随机化 1250 位，95 个中心，7 个国家。

本讲按式 (A23) 复算：WO=1.23、双侧 α=0.025、80% 功效、1:1、无并列，得到 **N≈1191**，与原书 1200 接近。按 N=1200、α=0.025 反算最小可检测 WO≈**1.161**，NNT≈**14**；原书写 1.15、NNT=15，更接近表 A.3 在 α=0.05 下的 N=1000→1.15。差异来自 alpha 取值与取整，设计时以原书的 1200/1.15/15 为准，本讲复算只作量级核对。

**缺失处理。** DARE-19 对两类缺失分别处理（印刷 112）：

- **事件日期缺失**：用同类已知日期患者的**中位秩**填补；
- **事件发生缺失**：主要分析用**删失**，因为人数很少；若大量患者缺失，应改用多重插补。

**主要分析。** 对 HCE 的患者水平排序，用**按国家分层的 Cox 比例风险回归**估计 WO，并列用 Efron 方法；检验用**分层 log-rank**（印刷 112–113）。做法是把 HCE 的排序当作「时间」：排序越差，越晚发生「事件」；患者只取一个最重要事件。理由：在无删失、无并列、比例风险下，WO=1/HR（见例 4）；因此 Cox 可以给出 WO 的近似估计，同时用删失处理失访。

这里有一个重要区别：

- 完成 30 天随访的患者，按 HCE 排序作为「事件」进入分析；
- 提前终止随访的患者，按随访期内最严重事件排序，但在 Cox/log-rank 中作为**删失**，因为第 30 天前的状态未知。

Cox 能把这类患者留在 ITT 分析中；但删失会重新引入不可传递的比较，因此原书同时报告一个**直接 WO** 敏感性分析：只纳入完成随访的患者，用 U 统计量构造 CI。直接 WO 与主要 Cox WO 接近（印刷 113）。

### 7.2.5　结果：WO=1.09，p=0.14

DARE-19 的两个双主要终点都没有达到统计学显著（印刷 113）。恢复终点的结果：

- 主要分析（分层 Cox）：**WO=1.09（95% CI 0.97–1.22），p=0.14**；
- 直接 WO（排除 9 例提前终止、仅完整随访）：**WO=1.07（0.94–1.21），p=0.33**；
- **NNT=24**（由 WO=1.09 代入 $(WO+1)/(WO-1)=23.2$，向上取整）；
- 成对比较中 **7.5% 并列、47.8% 达格列净获胜、44.6% 安慰剂获胜**（合计 99.9%，四舍五入）。

WO=1.09 的读法：随机选一位达格列净患者与一位安慰剂患者，前者结局更好的**odds** 是后者的 1.09 倍；对应 WP=1.09/2.09≈0.522。它不是「风险降低 9%」，也不是「有效率提高 9 个百分点」。

9 例提前终止的患者无法完整排序，按停药前观察到的事件排序，并在主要分析中作为删失。直接 WO 排除这 9 例后为 1.07，与 1.09 很接近，说明少量删失对结论影响不大；但原书仍提醒，若删失多，传递性问题会变得重要。

**Maraca 读法。** 图 7.6（印刷 113）显示：大多数患者出院、无住院期间器官事件、第 30 天存活；I–IV 曲线有分离（达格列净约 12.0%，安慰剂约 14.5%）；V 类「出院」的院外天数分布两组接近，原书正文说该成分未受治疗影响。事件端有信号，但 V 类人数最多、且不携带治疗信号，于是总体 WO 被稀释到 1.09。**这不是「治疗无效」的证明，而是「终点把大量无差异患者放进了分母」。**

### 7.2.6　讨论：HCE 的价值与代价

作者在讨论中给出几条判断（印刷 114–115）：

1. **HCE 是灵活的**：可以用于不同疾病领域、不同作用机制；它把患者整个随访期的疾病负担放进一个终点，而不是只看首次事件或某个时点。
2. **所有患者都贡献信息**：传统「首次事件」终点中，没有事件的患者贡献有限；HCE 中每位患者都有一个排序，因此可能更敏感、样本量更小、固定随访更短。
3. **代价是固定随访**：HCE 需要至少一个最小固定随访期，才能做患者水平排序；这对事件驱动、长期随访的试验是额外约束。
4. **科学问题不同**：HCE 适合「急性病、短期恢复」；慢性病、长期结局仍需传统的长期事件终点。
5. **成分选择决定功效**：DARE-19 的教训是，把「出院」这个人数最多、但与治疗无关的成分放进 HCE，会稀释事件端的效应。**HCE 不是成分越多越好；每个成分都要问「人多不多、敏不敏感、与其它成分相关不相关」。**
6. **解释依赖传递性**：有传递性的排序，WO>1 可以读成「处理组分布整体右移」；不可传递时，NNT 仍可解释为「治多少人多一个更好结局」，但「更好」不一定对应一个简单临床尺度。

## 单元 7.A　附录 A：获胜优势的理论与实现

> 这一单元按附录 A 的顺序梳理公式。正文的检验、样本量与 DARE-19 的 Cox 分析都依赖这里的定义。页码为印刷 116–144。

### A.1　估计与 U 统计量

设处理组样本 $Y=(Y_1,\dots,Y_{n_2})$，对照组 $X=(X_1,\dots,X_{n_1})$，均独立同分布。个体获胜比例 $p_j$、$q_i$ 如 7.1.7 所写；WP 的 Mann–Whitney 估计为

$$
\hat\theta_N=\frac{1}{n_1n_2}\sum_i\sum_j
\left[I(Y_j>X_i)+0.5I(X_i=Y_j)\right],
$$

它是相合、渐近正态的。WO 为 $\hat\kappa_N=\hat\theta_N/(1-\hat\theta_N)$。$Z$ 统计量与 SE 见式 (A7)/(A8)。WP 的 CI 用式 (A9)；WO 的 CI 用对数尺度式 (A12)。A12 的印刷符号问题见 #18。

**秩捷径**（式 A13）：$p_j=(R_{2j}-\tilde R_{2j})/n_1$，$\hat\theta=1/2+(\bar R_2-\bar R_1)/N$。这把 $O(n_1n_2)$ 的逐对计算降为排序，是大规模数据的关键。

### A.2　NNT 与标准化效应量

$$
NNT=\frac{1}{2\hat\theta_N-1}=\frac{\hat\kappa+1}{\hat\kappa-1},\qquad
SES=\frac{2\hat\theta_N-1}{SD}.
$$

NNT 先算精确值，再**向上取整**；WO=1.2 → 11，WO=1.4 → 6，WO=2 → 3，WO=3 → 2（表 A.1，印刷 120）。SES 的 SD 可以用历史数据的观测 SD，也可以用数据独立的 $1/\sqrt3$。ACTT-1 用观测 SD=0.5578，SES=0.1261/0.5578≈0.226，原书报 0.227。

NNT 的 CI 有两种：直接对 WO 的 CI 做变换（式 A15），或用 delta 方法（式 A16）。后者覆盖更好，但小样本/大效应时仍可能低于 95%。

### A.3　假设检验

$$
H_0:\kappa=1\quad\Leftrightarrow\quad H_0':\theta=0.5.
$$

检验统计量

$$
\psi_\alpha=I\left\{\left|\frac{\hat\theta_N-0.5}{SE}\right|\ge z_{1-\alpha/2}\right\}.
$$

这就是 7.1.7 的 $Z$ 检验；它不要求比例优势假设，只要求独立抽样与 U 统计量的正则条件。

### A.4　功效与样本量

对给定备择 $\theta$，功效的渐近式为

$$
\pi_\theta(\psi_\alpha)\approx
\Phi\left(-z_{1-\alpha/2}-\frac{\theta-0.5}{SE}\right)
+\Phi\left(-z_{1-\alpha/2}+\frac{\theta-0.5}{SE}\right).
$$

在无并列、1:1 随机化下，零假设下 $\sqrt N(\hat\theta-0.5)$ 的渐近方差为 $1/3$（式 A21）。因此数据独立的 SD 上界是 $1/\sqrt3=0.5774$；用 $SE=1/\sqrt{3N}$ 得

$$
N=\frac{1}{3}\frac{(z_{1-\alpha/2}+z_{1-\beta})^2}{(\theta-0.5)^2}.
$$

例如 WO=1.25 → $\theta=0.5556$，90% 功效、双侧 α=0.05，N=**1135**（表 A.2，印刷 123）。最小可检测效应（50% 功效）为

$$
\theta=0.5+\frac{z_{1-\alpha/2}}{\sqrt{3N}},\qquad
WO=\frac{\theta}{1-\theta}.
$$

表 A.3（印刷 124）给出 N=1000→1.15、1250→1.14、3000→1.09、7200→1.05；本讲 R 脚本逐行复算一致。图 A.1（印刷 124）是功效随 N 的曲线。

**ACTT-1 的四个样本量（表 7.3，印刷 102）：**

| 估计 | 样本量 | 方法 | 备注 |
|---|---|---|---|
| 1.20 | 1272 | WO | 应答者分析，数据依赖 SD=0.50 |
| 1.29 | 816 | WO | 观测 SD=0.5578 |
| 1.29 | 874 | WO | 数据独立 SD=0.5774 |
| 1.29 | 826 | WO | 含并列的公式（Coef≈0.945） |
| 1.37 | 850 | WR | 并列概率 0.201 |

本讲复算：SD=0.5578→815.4；SD=0.5774→873.6；$874\times0.9468=827.1$；WR=1.37、$p_{ties}=0.201$→849.9。四个数与表 7.3 在取整内一致。**816 用的是 ACTT-1 的观测 SD，874 用的是数据独立上界，826 进一步乘并列系数。**

### A.5　有并列时的样本量

Yu–Ganju 的 WR 方差近似为

$$
\mathrm{Var}(\log WR)\approx\frac{1}{N}
\frac{4(1+p_{ties})}{3k(1-k)(1-p_{ties})},
$$

样本量

$$
N\approx\frac{\sigma^2(z_{1-\alpha}+z_{1-\beta})^2}{[\log(WR)]^2}.
$$

$\sigma^2$ 由 $k$、$p_{ties}$ 决定；$p_{ties}$ 可由 WR 与 WP 反解：

$$
p_{ties}=1-(WR+1)\frac{2WP-1}{WR-1}.
$$

WO 的推广式（A29）为

$$
N\approx\frac{Coef}{3k(1-k)}
\frac{(z_{1-\alpha}+z_{1-\beta})^2}
{[(WO-1)/(WO+1)]^2},
\qquad
Coef=1-\sum_i\left(\frac{t_i}{N}\right)^3.
$$

$Coef$ 接近 1 时可用 1；若某一类占 50%，$Coef≈1-0.5^3=0.875$，样本量可降至少 12.5%。ACTT-1 的 $Coef≈0.945$，所以 874→826。**并列不是「噪声」，它既降低方差，也改变 WO 的定义；样本量公式必须明确用的是哪一种。**

### A.6　分层与协变量调整

**分层 WO**（式 A30–A35）：若有两个层，层内 WP 为 $\hat\theta_N$、$\hat\theta_N'$，分层 WP 为

$$
\hat\theta^{str}=\omega\hat\theta_N+(1-\omega)\hat\theta_N',
$$

方差

$$
var(\hat\theta^{str})=\omega^2var(\hat\theta_N)+(1-\omega)^2var(\hat\theta_N').
$$

权重可用 Mantel–Haenszel：

$$
w_j=\frac{n_{Aj}n_{Pj}}{n_{Aj}+n_{Pj}},
$$

或 van Elteren 权重 $w_j^0=n_{Aj}n_{Pj}/(n_j+1)$。多层时

$$
\hat\theta^{str}=\sum_j\frac{w_j}{w}\hat\theta^{(j)},\qquad
(SE^{str})^2=\sum_j\frac{w_j^2}{w^2}(SE^{(j)})^2.
$$

**协变量调整**（式 A38–A39）：若基线有数值协变量 $X^*,Y^*$，调整后的 WP 为

$$
\hat\beta_N=\hat\theta_N-
\frac{\bar Y^*-\bar X^*}{var(Y^*)/n_2+var(X^*)/n_1}
\left[\frac{Cov(Y^0,Y^*)}{n_2}+\frac{Cov(X^0,X^*)}{n_1}\right].
$$

它用协变量与个体获胜比例的协方差减少方差，也修正随机化造成的协变量不平衡。调整后的 WO 仍用对数尺度 CI，只是把 $\hat\theta$ 换成 $\hat\beta$。分层+调整的公式见 A40–A41；DARE-19 的「按国家分层 Cox」在概念上与分层 WO 一致，但实现是 Cox 而非附录的直接分层 WP。

### A.7　与经典统计量的关系

- **Fligner–Policello（FP）**：把个体获胜次数（placements）作为统计量；FP 的 Z 与 WP 的 Z 只差一个方差项，FP 的 CI 总是更宽（式 A43–A44）。SAS `proc npar1way` 的 FP 输出可以反推 WO CI。
- **Somers' D C/R**：$NB=\Sigma_D$，$WP=(\Sigma_D+1)/2$，$SE=ASE/2$（式 A45）。所以 `proc freq` 的 Somers' D 也能给出 WO。
- **Goodman–Kruskal gamma**：$G=(C-D)/(C+D)$，$WR=(1+G)/(1-G)$；对数尺度 CI 见式 A46。
- **Wilcoxon 秩和**：无并列时 $Z^W=\sqrt{12n_1n_2/(N+1)}(\hat\theta-0.5)$（式 A48）；与 WO 检验渐近等价，但小样本标准误不同。Wilcoxon 的 Hodges–Lehmann 估计需要数值差，不适用于纯有序类别。
- **有序 logistic 回归**：比例优势模型 $P(Z\le j\mid J)=1/[1+\exp\{-(\alpha_j+J\beta)\}]$，共同 OR $e^\beta$（式 A49–A50）。它与 Wilcoxon、WO 检验渐近等价，但需要比例优势假设；WO 对缺失更宽容（可把缺失患者与所有人算并列），更适合敏感性分析。

### A.8　软件实现

附录 A.8 用 `resp` 数据集（111 位患者，5 类症状评分，visit 4）演示 SAS 与 R（印刷 136–141）：

- SAS `proc npar1way ... FP` 给出 Fligner–Policello：差值 723，Z=2.2759，单侧 p=0.0114，双侧 p=0.0229；
- `proc freq` 的 Somers' D 给出 WP=0.617446，ASE=0.050856，CI (0.5178, 0.7171)，Z=2.3094，p=0.0209；
- 由 U 统计量得到 WO=1.614（1.058, 2.461）；FP 的 WO CI 稍宽（1.052, 2.477）；
- R 包 `hce` 提供 WO 计算；`sanon` 提供 WP 及其 CI；`maraca` 画 maraca 图。

本机未安装 `hce`/`maraca`/`sanon`，本讲 R 脚本用自写实现（逐对计数、U 统计量、样本量公式），不冒充原书软件输出。DARE-19 的 Cox 分析需要受试者级数据，本讲只用已发表汇总数复算设计参数与结果量级。

## 图 7.3　获胜优势的功效与样本量：从 ACTT-1 到 DARE-19

```html
<div class="viz" data-viz id="viz-07-power">
  <div class="viz-head">
    <p class="viz-title">图 7.3　WO 的功效曲线与样本量计算器</p>
    <p class="viz-sub">按式 (A22)/(A23)/(A29) 的正态近似。滑块选择 WO；可选双侧 α、随机化比例与并列系数。彩色曲线是当前 WO，灰线是其它 WO。读数给出 WP、N80、N90、N=1200 时最小可检测 WO 与 NNT。原书 DARE-19 设计 WO=1.23、α=0.025、80% → 1200；本式复算 1191。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v7-wo">获胜优势 WO</label>
        <input id="v7-wo" type="range" min="1.05" max="1.60" step="0.01" value="1.25">
        <span class="ctl-val" id="v7-wo-val">1.25</span>
      </div>
      <div class="ctl">
        <label for="v7-alpha">双侧 α</label>
        <select id="v7-alpha">
          <option value="0.05" selected>0.05</option>
          <option value="0.025">0.025（DARE-19 每终点）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v7-alloc">随机化</label>
        <select id="v7-alloc">
          <option value="0.5" selected>1:1</option>
          <option value="0.6667">2:1</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v7-coef">并列系数 Coef</label>
        <select id="v7-coef">
          <option value="1" selected>1.00（无并列）</option>
          <option value="0.945">0.945（ACTT-1 近似）</option>
          <option value="0.875">0.875（50% 一类）</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v7-power" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v7-power-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>当前 WO</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>其它 WO（1.10–1.50）</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>N80 / N90 标记</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-07-power");
    var canvas = document.getElementById("v7-power");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var woIn = document.getElementById("v7-wo");
    var woVal = document.getElementById("v7-wo-val");
    var alphaSel = document.getElementById("v7-alpha");
    var allocSel = document.getElementById("v7-alloc");
    var coefSel = document.getElementById("v7-coef");
    var read = document.getElementById("v7-power-readout");
    var zTab = { "0.05": 1.959964, "0.025": 2.241403 };
    var z80 = 0.841621, z90 = 1.281552;

    function erf(x) {
      var s = x < 0 ? -1 : 1;
      x = Math.abs(x);
      var t = 1 / (1 + 0.3275911 * x);
      var y = 1 - (((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t
        - 0.284496736) * t + 0.254829592) * t) * Math.exp(-x * x);
      return s * y;
    }
    function Phi(z) { return 0.5 * (1 + erf(z / Math.SQRT2)); }
    function nFor(wo, power, alpha, k, coef) {
      var zb = power === 0.8 ? z80 : z90;
      var za = zTab[alpha];
      return coef / (3 * k * (1 - k)) * Math.pow(za + zb, 2)
        / Math.pow((wo - 1) / (wo + 1), 2);
    }
    function sdFactor(wo, k, coef) {
      return Math.sqrt(coef / (12 * k * (1 - k)));
    }
    function powerAt(N, wo, alpha, k, coef) {
      var th = wo / (wo + 1);
      var sd = sdFactor(wo, k, coef);
      var delta = Math.sqrt(N) * (th - 0.5) / sd;
      var za = zTab[alpha];
      return Math.min(1, Math.max(0, Phi(-za - delta) + Phi(-za + delta)));
    }

    function draw() {
      var wo = +woIn.value;
      var alpha = alphaSel.value;
      var k = +allocSel.value;
      var coef = +coefSel.value;
      woVal.textContent = wo.toFixed(2);
      var th = wo / (wo + 1);
      var n80 = nFor(wo, 0.8, alpha, k, coef);
      var n90 = nFor(wo, 0.9, alpha, k, coef);
      var thetaMin = 0.5 + zTab[alpha] * sdFactor(wo, k, coef) / Math.sqrt(1200);
      var woMin = thetaMin / (1 - thetaMin);
      var nnt = (wo + 1) / (wo - 1);

      var woList = [1.10, 1.15, 1.20, 1.25, 1.30, 1.40, 1.50];
      var maxN90 = 0;
      for (var q = 0; q < woList.length; q++) {
        var cand = nFor(woList[q], 0.9, alpha, k, coef);
        if (isFinite(cand)) maxN90 = Math.max(maxN90, cand);
      }
      var maxN = Math.min(20000, Math.max(4000,
        Math.ceil(maxN90 * 1.15 / 500) * 500));

      var chart = new C.Chart(canvas, {
        height: 360,
        margin: { top: 30, right: 26, bottom: 56, left: 62 },
        xDomain: [0, maxN], yDomain: [0, 1],
        yTicks: 5, xTicks: 6,
        xLabel: "总样本量 N",
        yLabel: "检验效能",
        xFormat: function (v) { return v >= 1000 ? (v / 1000).toFixed(v >= 10000 ? 0 : 1) + "k" : v.toFixed(0); },
        yFormat: function (v) { return (v * 100).toFixed(0) + "%"; }
      });
      chart.setScales().axes();

      for (var w = 0; w < woList.length; w++) {
        var cur = Math.abs(woList[w] - wo) < 1e-6;
        var pts = [];
        var step = maxN / 80;
        for (var n = 0; n <= maxN + 1e-9; n += step) {
          pts.push([n, powerAt(n, woList[w], alpha, k, coef)]);
        }
        chart.line(pts, {
          color: cur ? "var(--series-1)" : "var(--ink-3)",
          width: cur ? 3 : 1.5,
          opacity: cur ? 1 : 0.42,
          dash: cur ? "none" : "3 3"
        });
      }
      chart.hline(0.8, { color: "var(--line-strong)", dash: "4 4", label: "80%" });
      chart.hline(0.9, { color: "var(--line-strong)", dash: "2 4", label: "90%" });
      if (n80 <= maxN) {
        chart.vline(n80, { color: "var(--accent)", dash: "3 3" });
        chart.text(chart.x(n80) + 5, chart.y(0.56), "N80=" + Math.round(n80),
          { anchor: "start", size: 10, weight: 700, color: "var(--accent)" });
        chart.dots([[n80, 0.8]], { color: "var(--accent)", r: 5 });
      }
      if (n90 <= maxN) {
        chart.vline(n90, { color: "var(--accent)", dash: "3 3" });
        chart.text(chart.x(n90) - 5, chart.y(0.95), "N90=" + Math.round(n90),
          { anchor: "end", size: 10, weight: 700, color: "var(--accent)" });
        chart.dots([[n90, 0.9]], { color: "var(--accent)", r: 5 });
      }

      read.innerHTML =
        "WO=<b>" + wo.toFixed(2) + "</b>，WP=WO/(WO+1)=<b>" + th.toFixed(4) + "</b>；" +
        "双侧 α=" + alpha + "，随机化 " + (k === 0.5 ? "1:1" : "2:1") + "，Coef=" + coef.toFixed(3) + "。" +
        "<br>N80=<b>" + Math.round(n80) + "</b>，N90=<b>" + Math.round(n90) + "</b>。" +
        "N=1200 时最小可检测 WO≈<b>" + woMin.toFixed(3) + "</b>（NNT≈" +
        Math.ceil((woMin + 1) / (woMin - 1) - 1e-9) + "）；当前 WO 的 NNT=<b>" +
        Math.ceil(nnt - 1e-9) + "</b>。" +
        "<br>原书 DARE-19：WO=1.23、双侧 α=0.025、80% → N=1200（本式 1191），最小可检测 1.15（NNT 15）；" +
        "表 A.2 的 1:1、α=0.05 各行可由同一式复现。";
    }
    woIn.addEventListener("input", draw);
    alphaSel.addEventListener("change", draw);
    allocSel.addEventListener("change", draw);
    coefSel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

## 案例复盘：DARE-19 的一条终点链

1. **问题**：住院 COVID-19 患者的疾病负担既有恶化（器官事件、死亡），也有改善（出院、症状缓解）；传统时点量表会漏掉住院期间的恶化，二分类应答会丢信息。
2. **终点**：HCE 五类排序（I 死亡 → V 出院），类内用时间、事件次数、氧支持细分；固定 30 天随访，每位患者只取最重要事件。
3. **估计**：成对比较得到 W/L/T；WP、WO、NNT 描述「处理组更可能赢多少」。主分析用分层 Cox 估计 WO，直接配对用 U 统计量做敏感性分析。
4. **设计**：WO=1.23、α=0.025、80% → N≈1200；最小可检测 WO=1.15、NNT=15；实际 1250。
5. **结果**：WO=1.09（0.97–1.22），p=0.14；直接 WO=1.07；NNT=24；7.5% 并列。
6. **教训**：事件端有分离，但出院端人数最多且与治疗无关，稀释了 WO；HCE 的成分选择必须同时考虑「临床重要」「对治疗敏感」「人群占比」。

**一句话**：HCE 把「患者完整经历」写进终点，WO 把「两两谁赢」写成一个效应量；但终点里每加一个成分，都是在做一次功效与解释的交换。

## 教学补充：HCE、复合终点、应答者、有序量表

| 终点形式 | 信息利用 | 主要优点 | 主要风险 |
|---|---|---|---|
| 首次事件复合 | 只取第一次事件 | 事件驱动、成熟、监管熟悉 | 忽略重复事件与改善；删失多 |
| 二分类应答 | 阈值切开 | 易解释、可用 RD/NNT | 阈值任意；丢中间信息；功效低 |
| 时点有序量表 | 一个时点的等级 | 保留顺序；跨试验可比 | 漏住院期间事件；取最新状态 |
| HCE | 固定窗口内最重要事件 + 类内排序 | 保留改善与恶化；减少并列；患者水平排序 | 需固定随访；成分选择影响功效；传递性/缺失风险 |

**一个有用的检查清单**（设计 HCE 时逐条问）：

1. 固定窗口是否对所有患者可行？是否与主要临床问题匹配？
2. 每个成分是否临床重要、可被治疗改变、在目标人群中有足够事件？
3. 类别顺序是否单一方向？有没有「编码越高越好」与「越高越差」混用？
4. 每位患者是否只进一个类别？「先好转后恶化」是否归入最严重事件？
5. 类内排序是否有客观、可复现的规则？缺失日期怎么填补？
6. 人数最多的成分是否对治疗敏感？若否，它会不会稀释效应？
7. 期中事件（出院、停药、合并治疗）分别用什么策略？与 estimand 是否一致？
8. 主要分析是否需要分层/调整？是否报告直接配对敏感性分析？
9. 是否报告 W/L/T 原始计数、WP、WO、NNT、SES，而不只报一个 p 值？
10. 是否用 maraca 图检查成分效应，避免「总体显著/不显著」掩盖机制？

## 练习

<div class="exercise">
<div class="ex-num">练习 7.1　从 W/L/T 到 WO 与 NNT</div>
<p>ACTT-1 的 W=82,272、L=59,833、T=35,835、O=177,940。算 WP、WO、NB、NNT（精确值并向上取整）。</p>
<details><summary>展开答案</summary>
<div>
<p>WP=(82,272+0.5×35,835)/177,940=0.5631；WO=0.5631/0.4369=1.2886；NB=2×0.5631−1=0.1261；NNT=1/0.1261=7.93→<b>8</b>。原书 WO 1.29、NNT 8 与复算一致。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.2　序数 vs 应答者</div>
<p>ACTT-1 等级 1–2 为改善：59.2% vs 49.5%。算风险差、二分类 WO、NNT；为什么序数分析 NNT=8 比应答者的 11 更小？</p>
<details><summary>展开答案</summary>
<div>
<p>RD=0.592−0.495=0.097；WO=(0.592×0.505)/(0.408×0.495)=1.215；NNT=1/0.097=10.30→<b>11</b>。序数分析利用了等级 3–8 的细分数，把「部分改善」与「明显恶化」区分开，减少了并列、提高了标准化效应量（SES≈0.227 vs 0.20），所以同样样本下 NNT 更小。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.3　四个分布例子</div>
<p>算：N(0,1) vs N(1,1)；N(0,1) vs N(1,4)；Bernoulli p=0.6 vs q=0.3；PH 下 HR=0.8。分别给 θ 与 WO。</p>
<details><summary>展开答案</summary>
<div>
<p>N(0,1) vs N(1,1)：θ=Φ(1/√2)=0.760，WO=3.17；N(0,1) vs N(1,4)：θ=Φ(1/√5)=0.673，WO=2.06；Bernoulli：θ=(0.6−0.3+1)/2=0.650，WO=1.857；PH：θ=1/(0.8+1)=0.556，WO=1.25。方差越大，WO 越靠近 1。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.4　U 统计量与 CI</div>
<p>写出个体获胜比例 p_j、SE 与对数尺度 WO CI。为什么本讲 ACTT-1 的 SE=0.0202 比原书 0.0192 略大？</p>
<details><summary>展开答案</summary>
<div>
<p>p_j=(1/n_1)Σ_i[I(Y_j&gt;X_i)+0.5I(X_i=Y_j)]；θ̂=(1/n_2)Σ_j p_j；SE²=var(Y₂⁰)/n₂+var(Y₁⁰)/n₁。WO CI=κ̂ exp{±z·SE/[θ̂(1−θ̂)]}。本讲 SE 略大，CI 略宽；点估计与 NNT 一致。可能是原书用了不同的方差估计或 SAS 实现，不能据此断定哪一方「错」，但可确认量级与显著性方向一致。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.5　样本量与最小可检测效应</div>
<p>WO=1.25、90% 功效、双侧 α=0.05、1:1、无并列，N 是多少？WO=1.23、α=0.025、80% 呢？N=1200、α=0.025 的最小可检测 WO 与 NNT 是多少？</p>
<details><summary>展开答案</summary>
<div>
<p>WO=1.25→θ=0.5556，N=(1/3)(1.96+1.282)²/(0.0556)²≈<b>1135</b>；WO=1.23、α=0.025、80%：N≈<b>1191</b>（原书 1200）；N=1200、α=0.025 最小 θ=0.5+2.241/√(3×1200)=0.5373，WO≈<b>1.161</b>，NNT=(1.161+1)/(1.161−1)≈13.4→<b>14</b>。原书写 1.15/15，差异来自 alpha 与取整。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.6　并列与四个样本量</div>
<p>ACTT-1 的成对比较约 46.2% 胜、20.1% 并列、33.7% 负。算 WR；若 Coef=1−Σ(t_i/N)³≈0.945，说明 826 与 850 的来源。</p>
<details><summary>展开答案</summary>
<div>
<p>WR=0.462/0.337=1.37。WO 的并列公式给 N≈826：先按数据独立 SD 得 874，再乘 Coef≈0.945（本讲复算 0.9468，874×0.9468≈827）。WR 的 Yu–Ganju 公式用 p_ties=0.201 得 N≈850。两者差别在于备择假设写成 WO 还是 WR；并列多时 WR 会高估分布差异，WO 更稳。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.7　DARE-19 排序分类</div>
<p>把下列患者放入表 7.5 的类别：A 第 5 天出院、第 20 天死亡；B 住院期间一次器官事件、第 10 天出院；C 第 30 天仍住院、需高流量氧；D 第 20 天出院、无事件、第 30 天存活。</p>
<details><summary>展开答案</summary>
<div>
<p>A：<b>I 死亡</b>（出院后死亡仍归 I）；B：<b>III 一次器官事件</b>（虽然出院，但住院期间有恶化，不算 V）；C：<b>IV.1</b>（第 30 天仍住院、高流量氧）；D：<b>V</b>（第 30 天前出院、无事件、存活），出院越早越好。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.8　Estimand 五要素</div>
<p>写出 DARE-19 estimand 的人群、治疗、终点、汇总、期中事件策略；出院为什么用复合策略而不是治疗政策？</p>
<details><summary>展开答案</summary>
<div>
<p>人群：有心血管/代谢/肾脏危险因素、因 COVID-19 严重但非危重呼吸衰竭住院的成人；治疗：达格列净 10 mg qd + 标准治疗 vs 标准治疗 30 天；终点：表 7.5 HCE；汇总：WO；期中事件：出院→复合策略（写进终点），合并治疗/停药→治疗政策（忽略），死亡→写进复合终点。出院是终点排序的一部分，必须保留在结局定义里；若用治疗政策把出院后数据删掉，就改变了「恢复」的含义。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.9　结果解释</div>
<p>DARE-19 的 WO=1.09（0.97–1.22），p=0.14；直接 WO=1.07；NNT=24；7.5% 并列。能不能说「达格列净无效」？出院成分起了什么作用？</p>
<details><summary>展开答案</summary>
<div>
<p>不能。CI 跨 1，p=0.14 只说明「没有足够证据拒绝 H0」，不等于「证明无效」；点估计仍略偏向达格列净。事件端 I–IV 有分离（约 12.0% vs 14.5%），但 V 类出院占 85–88%，且原书说该成分未受治疗影响；大量配对在 V 类内比较，把 WO 拉向 1。这是「终点成分稀释」而不是「药物一定无作用」。要证明无效需要更窄的 CI 或更有力的终点。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.10　设计与复算的差距</div>
<p>DARE-19 设计 WO=1.23、α=0.025、80%、N=1200。本讲复算 N≈1191、最小 WO≈1.161、NNT≈14；原书写 1.15/15。这些差异说明什么？</p>
<details><summary>展开答案</summary>
<div>
<p>差异很小，来自 alpha 取值（原书最小可检测可能按 α=0.05 或表 A.3 的近似）、取整与设计假设，不是方法错误。设计时应以原书的 1200/1.15/15 为准并写进方案；复算用来确认公式方向与量级，不能反过来改原书设计。若按每终点 α=0.025 严格计算，N=1200 的最小 WO 确实约 1.16。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| hierarchical composite endpoint (HCE) | 层级复合终点 | 固定窗口内按严重程度排序的复合终点 |
| prioritized outcome | 优先结局 | 按临床重要性排序的结局集合 |
| win probability (WP) | 获胜概率 | 配对中处理组获胜比例，并列算半胜 |
| win odds (WO) | 获胜优势 | 获胜的 odds，$WP/(1-WP)$ |
| win ratio (WR) | 获胜比 | 获胜次数/失败次数，忽略并列 |
| net benefit (NB) | 净获益 | 获胜比例减失败比例 |
| number needed to treat (NNT) | 需治疗人数 | 多治多少人多一个更好结局 |
| standardized effect size (SES) | 标准化效应量 | $(2WP-1)/SD$ |
| shared follow-up | 共享随访期 | 两两比较取较短随访窗口 |
| fixed follow-up | 固定随访 | 所有患者同一评价窗口 |
| pairwise comparison | 成对比较 | 处理组每人与对照组每人比一次 |
| win / loss / tie | 获胜 / 失败 / 并列 | 三种配对结果 |
| U-statistic | U 统计量 | 成对核平均的估计量 |
| individual win proportion | 个体获胜比例 | 某患者对另一组所有患者的平均获胜 |
| placement | 排位数 | 个体获胜次数 |
| rank shortcut | 秩捷径 | 用合并秩与组内秩算 WP |
| transitivity | 传递性 | A&lt;B、B&lt;C 是否推出 A&lt;C |
| maraca plot | maraca 图 | KM 曲线 + 小提琴图展示 HCE 成分 |
| estimand | 估计目标 | 精确描述要估计的效应 |
| intercurrent event | 期中事件 | 治疗后影响终点测量/解释的事件 |
| composite strategy | 复合策略 | 把期中事件写进终点 |
| treatment policy | 治疗政策 | 忽略停药/合并治疗，按随机组分析 |
| ordinal scale | 有序量表 | 有顺序的分类量表 |
| responder analysis | 应答者分析 | 按阈值压成二分类 |
| stratified analysis | 分层分析 | 按层分别估计后加权合并 |
| covariate adjustment | 协变量调整 | 用基线协变量减少方差 |
| Mantel–Haenszel weights | Mantel–Haenszel 权重 | 分层合并的经典权重 |
| van Elteren weights | van Elteren 权重 | 另一种分层权重 |
| Fligner–Policello test | Fligner–Policello 检验 | 基于 placements 的非参数检验 |
| Somers' D C/R | Somers' D C/R | 净获益的经典统计量 |
| Goodman–Kruskal gamma | Goodman–Kruskal gamma | 与 WR 一一对应的统计量 |
| Wilcoxon rank sum | Wilcoxon 秩和 | 两组秩检验 |
| proportional odds | 比例优势 | 有序 logistic 的平行假设 |
| censoring | 删失 | 未观察到事件时间 |
| multiple imputation | 多重插补 | 对未观察区间模拟并合并 |
| median rank | 中位秩 | 类内缺失日期的填补值 |
| data-independent SD | 数据独立标准差 | 无并列时 $1/\sqrt3$ |
| tie coefficient | 并列系数 | $1-\sum(t_i/N)^3$ |
| dual primary endpoint | 双主要终点 | 两个主要终点分配总 alpha |
| dapagliflozin | 达格列净 | SGLT2 抑制剂 |
| organ dysfunction | 器官功能障碍 | HCE 中的恶化事件 |
| ECMO | 体外膜肺氧合 | 最差的有创支持之一 |

## 易错点

1. **把「等级越高越好」当成全书统一规则**。ACTT-1 是 1 最好、8 最差；DARE-19 是 V 最好、I 最差。先看编码方向，再算 W/L。
2. **把 WO 当风险比或风险差**。WO 是获胜的 odds；ACTT-1 的 WO=1.29 对应 WP=0.563，不是「风险降低 29%」。
3. **把 WR 当 WO**。WR 忽略并列；并列多时 WR 会不稳定，WO 才把并列算半胜。ACTT-1 的 WR=1.37、WO=1.29，不是同一个数。
4. **NNT 忘记向上取整**。WO=1.2 的精确 NNT=11，WO=1.4 的精确值 6；先算精确值再 ceiling，不能先四舍五入。
5. **把「无显著」说成「无效」**。DARE-19 的 CI 0.97–1.22 跨 1，p=0.14；这是证据不足，不是证明无效。
6. **把 PH 下的 WO=1/HR 当无条件恒等式**。它需要无删失、无并列、比例风险；DARE-19 有删失与并列，Cox WO 是近似。
7. **把 HCE 与分析方法混为一谈**。HCE 是终点定义，可以配 WO、有序 logistic 或其它方法；WO 也可用于非 HCE 的偏态连续终点。
8. **把「出院」一律归 V 类**。住院期间有器官事件、随后出院的患者归 III 类（或 II 类），不是 V 类；出院后死亡归 I 类。
9. **把 DARE-19 的 IV.1 当成最好**。IV.1 是高流量氧，IV.3 才是不需氧；IV.3 最好。
10. **把出院当治疗政策**。出院是 HCE 排序的一部分，用复合策略；合并治疗/停药才是治疗政策。
11. **把共享随访当成固定随访**。共享随访可以做两两比较，但不保证传递性；HCE 要求固定窗口，正是为了得到患者水平排序。
12. **把缺失日期与缺失事件混为一谈**。日期缺失用类内中位秩；事件缺失用删失或多重插补。两者影响不同。
13. **忽略 V 类的人数占比**。一个成分「人多」但「不敏感」会把 WO 拉向 1；DARE-19 的出院端就是例子。
14. **A12 上界照抄负号**。原书印刷上下界都用 $-Z$，区间退化；正确上界用 $+Z$。
15. **把 A29 的 Coef 当成 1**。并列多时 Coef 可小于 1；ACTT-1 用 0.945，874→826。
16. **把复算 CI 与原书不一致当成「原书错」**。ACTT-1 的 SE .0202 vs .0192 可能是方差估计/软件差异；点估计一致，CI 略宽，应如实标注而不是强行对齐。

## 原书问题记录

1. **7.2.4 编号重复**（印刷 112 与 114）：先有「7.2.4 Design of DARE-19」，后有「7.2.4 Discussion」；后者按顺序应为 7.2.5。本讲正文用「设计」「讨论」标题定位，不依赖编号（source_issues #16）。
2. **式 (7) 编号重复**（印刷 100–101）：Beta-binomial 离散化公式与「PH 下 WO=1/HR」公式都标成 (7)。本讲分别称为「Beta-binomial 的 (7)」与「PH 的 (7)」，并说明后者是例 4 的结论（source_issues #17）。
3. **A12 上界符号**（印刷 118）：原书式 (A12) 上下界都写成 $\exp(-Z\cdot SE/[\hat\theta(1-\hat\theta)])$，导致区间退化为一个点；正确写法应为下界负号、上界正号。本讲按正确写法使用（source_issues #18）。
4. **交叉引用错位**（印刷 105–112）：正文引用「Section 2.5.3」「Section 2.5」「Section 3.4.2」，分别想指 7.1.5.3（缺失）、7.1.5.2（传递性）、7.2.4.2（DARE-19 缺失数据），但编号指向本书其它章节或不存在的小节。本讲按内容改用 7.1.5.x / 7.2.4.x 的标题定位（source_issues #19）。
5. **复算差异（不是原书错误，需如实标注）**：ACTT-1 的 SE/CI 本讲复算略宽（.0202 vs .0192）；DARE-19 的 N=1191 vs 1200、最小 WO 1.161 vs 1.15、NNT 14 vs 15。前者可能是方差估计/软件实现差异，后者是 alpha 取值与取整。正文已分别注明，不用复算值覆盖原书设计值。

## 复习清单

- [ ] 能说出 HCE 与传统复合终点、二分类应答、WHO 量表的区别
- [ ] 能说出 HCE 的五个构造决定
- [ ] 能写出 W/L/T/O 与 WP/WO/WR/NB/NNT 的定义
- [ ] 能互相换算 WP、WO、NNT
- [ ] 能说出 WO 的总体定义 $\theta=P(\eta>\xi)+0.5P(\eta=\xi)$
- [ ] 能用正态/对数正态/Bernoulli/PH 四个例子解释 WO
- [ ] 能复述 ACTT-1 表 7.1 的八类分布
- [ ] 能复算 ACTT-1 的 W=82,272、L=59,833、T=35,835
- [ ] 能复算 WO=1.29、NNT=8、SES≈0.227
- [ ] 能解释应答者分析 59% vs 50%、WO 1.2、NNT 11
- [ ] 能写出 U 统计量的 p_j、SE 与对数 CI
- [ ] 能解释 A12 的符号问题
- [ ] 能说出 816/874/826/850 四个样本量的来源
- [ ] 能说出 ACTT-1 的 46.2% 胜、20.1% 并列、33.7% 负
- [ ] 能复述 DARE-19 五类 HCE 与 IV.1–IV.3
- [ ] 能说出 DARE-19 estimand 五要素与三种期中事件策略
- [ ] 能说出 DARE-19 设计：WO 1.23、α .025、N 1200、最小 1.15/NNT 15
- [ ] 能说出主要分析：分层 Cox、Efron、分层 log-rank
- [ ] 能说出结果：WO 1.09（0.97–1.22）、p=.14、直接 1.07、NNT 24
- [ ] 能解释 7.5% 并列与 47.8%/44.6% 胜/负
- [ ] 能解释出院成分怎样稀释 WO
- [ ] 能说出随访长度、传递性、两类缺失
- [ ] 能说出分层/调整 WO 的权重与公式
- [ ] 能说出 WO 与 FP、Somers' D、gamma、Wilcoxon、有序 logistic 的关系
- [ ] 能说出下一讲的主题

## 下一讲

第 8 章 **深度学习构造统计量及其在自适应设计中的应用**（印刷 149–155，PDF 160–166；译本 `chapter16.html`）。第 8 章从「用什么终点」转到「用什么检验统计量」：用模拟数据训练检验统计量与临界值，再放进应答自适应与样本量重估设计。第 7 章的 WO 是不依赖模型假设的成对比较；第 8 章则用模型去提高效能，代价是过拟合、可解释性与设计阶段的验证。两章可以对照读：**一个尽量少假设，一个用模型换功效。**

> **读法建议**：先把图 7.1 切到「八类有序」，确认 WO≈1.29、NNT=8；再切到「二分类应答者」、阈值 k=2，确认 WO≈1.22、NNT=11。然后把图 7.2 的注意力放在「V 类 85–88%」：人数最多的成分如果不敏感，就会把 WO 拉向 1。最后在图 7.3 把 WO 拉到 1.23、α 切到 0.025，确认 N80≈1191；再把 α 切回 0.05，观察样本量怎样下降——这就是 DARE-19 设计值与表 A.2 的差别来源。
