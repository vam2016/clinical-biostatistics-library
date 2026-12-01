# 第 7 章　药物基因组学微阵列实验的设计与分析

## 学习目标

读完这一讲，你应该能够：

1. 说清 DNA 微阵列测的是什么，以及「复合生物标志物 / 基因标签」在药物开发中的角色。
2. 区分疾病预后与药物基因组学的「协同开发」：为什么它同时涉及药物与器械。
3. 描述药物基因组学开发的两个阶段，以及敏感性与特异性在第一阶段结束时的作用。
4. 写出并区分Ⅰ类错误率的传统定义 (7.2) 与真参数定义 (7.3)，说明为什么 (7.2) 更适合讨论长期频率。
5. 定义 FWER、gFWER、FDR，并说明 SAM 所控制的 $E(V)/R$ 与通常 FDR 的差别。
6. 从马尔可夫不等式推出 gFWER 的划分阈值 $\alpha(k+1)/|I|$，并解释增广途径。
7. 说明复合生物标志物族 $\{b'\beta=0,\ b\in\mathbb{R}^m\}$ 为什么是无限的，以及卡方阈值的作用。
8. 列出微阵列表达水平的五个变异来源，并说明重复、区组与随机化分别控制什么。
9. 解释置换检验在什么条件下可能不控制错误率，以及为什么作者更倾向建模。
10. 写出边际模型 (7.4)，把它与 Affymetrix 阵列模型 (7.5)、Smyth 模型 (7.6)–(7.7) 对比。
11. 复述概念验证实验的设计数字（5 组、4 鼠、4 样品、16 个 UMRS、8 张阵列、99 个基因），并解释 $4\times99$ 检验的分层策略。
12. 读懂表 7.1：为什么 C vs W 的拒绝数最多、B vs W 最少，以及 $k=5$ 时重抽样为什么更少保守。

## 先修检查

这一讲默认你已经读过：

- **第 2 讲**：FWER、gFWER、FDR、闭检验、划分原则、Simes/Holm/Hochberg。本章会直接使用这些概念；若记不清，先回看 2.2 与 2.3 节。
- **第 4 讲**：多终点的联合分布、相关结构与同时推断。
- **基础线性模型**：固定效应、随机效应、方差分量、$t$ 检验、多元正态。若没有混合模型经验，本章只需要理解「把小鼠、样品、探针效应从残差里分出来」这一层，不必会写 PROC MIXED。

**五行补充：gFWER 与马尔可夫不等式。** 设 $V$ 是错误拒绝的个数，$k$ 是允许的错误发现数。gFWER 是 $P(V>k)$。若共有 $|I|$ 个真原假设，每个边际检验的水平为 $\alpha$，则 $E(V)=|I|\alpha$；马尔可夫不等式给出 $P(V>k)\le E(V)/(k+1)=|I|\alpha/(k+1)$。所以把每个单检验的水平取为 $\alpha(k+1)/|I|$，就能把 $P(V>k)$ 控制在 $\alpha$ 以内。$k=0$ 时这就是 Bonferroni。

---

## 7.1 生物标志物与微阵列

**生物标志物**（biomarker）是「被客观测量与评价的特征」，用作正常生物学过程、致病过程或对治疗干预的药理学应答的指标（Biomarkers Definitions Working Group, 2001; FDA 2005b）。这个定义有三个关键词：客观测量、特征、指标。它不要求生物标志物一定是基因；血压、HbA1c、影像参数都可以是生物标志物。本章只讨论基于微阵列技术的生物标志物。

**DNA 微阵列**是一块芯片，上面排列着微观的 DNA 序列点样点。实验时把荧光标记的 cDNA 或 cRNA 样品与芯片杂交，再测量每个点样点的荧光强度，用相对强度代表样本中核酸序列的相对丰度。一次实验可以同时探测成千上万个基因，这正是它带来多重性问题的原因。

书里给了两个用途不同的例子（印刷页 239）：

- **AmpliChip CYP450**：检测编码 P450 家族中 CYP2D6 与 CYP2C19 两种酶的基因变异，判断患者代谢某些处方药是否有困难。这里的生物标志物是**已知**的、机制清楚的；微阵列只是检测工具。
- **MammaPrint**：用 70 个基因的表达水平预测乳腺癌复发。这个 70 基因复合生物标志物是从 78 名患者约 24,000 个基因的表达数据中，用多重检验与机器学习挑选出来的。挑选依据是错误率控制、敏感性与特异性，而不是这些基因在生物学上是否参与疾病过程。MammaPrint 本身每张阵列检测 8 个患者样本，每个样本对 70 个基因各探测三次。

注意 MammaPrint 的预后**不参照任何特定治疗**。它回答的是「这个患者的复发风险高不高」，不是「这个患者会不会对某个药有应答」。下一节要把这两件事分开。

> **教学补充：预后标志物与预测标志物。** 监管与统计文献常把生物标志物分成两类：**预后性**（prognostic）标志物预测疾病结局，与治疗无关；**预测性**（predictive）标志物预测治疗效应，即「哪些患者会从某个药获益」。MammaPrint 是预后性的；药物基因组学要开发的是预测性的。书里没有用这对术语，但 7.1 与 7.2 的分界正是这对概念。把预后标志物当成预测标志物，是设计验证试验时最常见的概念错误之一。

## 7.2 基因谱型的临床用途与协同开发

作为医疗器械供临床使用的微阵列受美国 FDA 器械与放射健康中心（CDRH）监管。2003 年 FDA 发布基于可遗传标志物多重检测的疾病预后指南；2007 年 Agendia 的 MammaPrint 获 CDRH 批准，作为乳腺癌预后器械上市。微阵列的临床使用由此成为现实（印刷页 240）。

药物基因组学的立论依据是：大多数药物开发计划失败，但一个化合物即使对整个患者人群无效，仍可能对一个亚组有效；即使它会让部分患者出现严重不良事件（SAE），这些 SAE 也可能只集中在某个亚组。按性别、族裔等标准做亚组分析已是常规；微阵列使得按基因谱型划分亚组成为可能，原则上允许更精细的分层。

药物基因组学因此比单纯的疾病预后多走一步：它把**药物**与一个**实施预测算法的器械**耦合起来。这就是**协同开发**（co-development）：药物靶向患者人群中的一个亚组，器械预测某患者是否属于这个亚组。因为同时涉及药物与器械，它须由 FDA 药品评价与研究中心（CDER）与 CDRH 联合审批。2005 年 FDA 发布自愿性基因组数据提交（VGDS）指南与药物—诊断协同开发概念文件；药企开始在知情同意的基础上留存血液与组织样本。

> **时效性提醒。** 书中的监管陈述是 2010 年的状态。此后 FDA 在 2016 年发布过药物—体外伴随诊断协同开发的原则草案，2024 年又对实验室自建检测（LDT）的监管路径有过新的规定与争议。读这一节时应把「CDER + CDRH 联合审批」「VGDS」当作历史背景，具体项目当前走哪条路径，必须查最新指南，不能直接引用本书。

## 7.3 药物基因组学开发的两个阶段

药物基因组学的开发是一个两阶段过程（印刷页 241–242）。

**第一阶段：识别 $G^+$ 亚组。** 目标是找到一个生物标志物阳性（$G^+$）的患者亚组，使化合物对该亚组的疗效高于其补集——生物标志物阴性（$G^-$）亚组。疗效可以定义为相对对照组的平均改善，也可以定义为相对对照组的应答率。书里给了四个应答者定义的例子：

- 阿尔茨海默病：治疗组与对照组相对基线的平均变化；
- 精神分裂症：PANSS 总分相对基线的平均变化，或 PANSS 总分至少下降 30% 的应答率；
- 降压药：收缩压降至不超过 120 mm Hg；
- 糖尿病药：HbA1c 低于 7%。

寻找 $G^+$ 亚组有两条路。一条是基于**已经怀疑影响疾病结局的基因型**，例如在阿尔茨海默病中比较 ApoE $\varepsilon4$ 等位基因携带者与非携带者的疗效。另一条是**从数据中发现**：比较应答者（$R^+$）与非应答者（$R^-$）的基因谱型，挑出在两组间差异明显的生物标志物，再用它们的组合——复合生物标志物或基因标签（gene signature）——构建预后分类算法，预测未来患者是应答者还是非应答者。留存的生物样本通常能提供大量标志物测量值：血液样本的 SNP 类别，或组织样本的基因表达水平。

第一阶段结束时，要估计这个预后算法的**敏感性**与**特异性**：

- 敏感性：已知患者是应答者时，算法判其为 $G^+$ 的概率；
- 特异性：已知患者是非应答者时，算法判其为 $G^-$ 的概率。

两者都足够高，开发才继续；否则进一步的药物基因组学开发很可能是徒劳的。

**第二阶段：独立验证。** 开展一项新的临床试验，独立验证化合物对目标亚组的有效性与安全性，并证明复合生物标志物具有足以供临床使用的敏感性与特异性。注意「独立」二字：第一阶段用来挑选基因、训练算法的数据，不能同时充当第二阶段的验证证据；否则选择偏差会被重复计算。

书里特别强调一个常被忽视的问题：**平台更换**。训练阶段可能用能探测两万多个基因的微阵列，验证阶段与最终临床使用则用只含基因标签中几十个基因的预后芯片（MammaPrint 的验证芯片只探测 70 个基因）。FDA 2005b 的原文说，为诊断目的开发的、包含较少生物标志物的新检验应当得到妥善验证，最好在已入组目标适应证患者的临床试验中验证。另一个尚未充分讨论的问题是如何设计与分析训练研究，才能恰当地设计验证研究；验证研究的样本量确定见 Rao、Lee and Hsu (2009)。

> **教学补充：两阶段的统计边界。** 第一阶段是探索性的：基因选择、算法训练、敏感性/特异性估计都在同一批数据上完成，估计量带有选择偏差。第二阶段是确证性的：算法必须**冻结**，在新数据上一次性检验。把第一阶段算出的敏感性/特异性直接当作临床性能，是最常见的越界。书里没有展开选择偏差的校正，但这是读这一章时必须自己补上的一层。

---

## 7.4 药物基因组学中的多重性

药物基因组学有两个多重性来源（印刷页 243）：

1. **单个生物标志物的多重性**：为了构成复合生物标志物，要在成千上万个基因中挑选；不调整就会挑出一批「差异表达」的基因，即使遗传构成与应答完全无关。
2. **亚组的多重性**：所选基因可以构成众多不同的预测算法，每个算法都把患者分成 $G^+$ 与 $G^-$；算法越多，纯属偶然地「发现」一个有效亚组的机会越大。

为构成复合生物标志物而挑选基因时，可以控制 FWER、gFWER 或 FDR（定义见第 2 讲 2.2 节）。提出预后算法之后，还要证明它有非零的判别能力，即便把所选基因能构成的众多算法的多重性也考虑在内。这一节先处理基因的多重性，再处理亚组的多重性。

### 7.4.1 基因的多重性

假设比较应答者与非应答者的表达谱，探测了 $m$ 个基因。设 $\mu_{Ri},\mu_{Ni}$ 分别是两组中第 $i$ 个基因期望（对数）表达水平，$\theta_i=\mu_{Ri}-\mu_{Ni}$。当前生物信息学文献检验的边际原假设是

$$
H_i:\theta_i=0,\qquad i=1,\ldots,m. \tag{7.1}
$$

多重检验一般就是检验交集假设 $H_I:\theta_i=0$ 对所有 $i\in I$，其中 $I\subseteq\{1,\ldots,m\}$。

#### Ⅰ类错误率的两种定义

设 $\theta=(\theta_1,\ldots,\theta_m)$，$\Sigma$ 泛指观测表达水平依赖的一切参数（方差、协方差、偏度等）；$\theta^0,\Sigma^0$ 是真参数值。**传统定义**（Casella and Berger, 1990, Definition 8.3.3）是

$$
\sup_{\theta_i=0,\,i\in I;\ \Sigma} P\{\text{拒绝 }H_I\mid \theta,\Sigma\}. \tag{7.2}
$$

上确界在一切满足 $\theta_i=0\ (i\in I)$ 的 $\theta$ 与 $\Sigma$ 上取。在基因表达分析中，这意味着对所有可能的联合分布取上确界，包括下标不在 $I$ 中的其他基因的一切相关性与表达水平。这个定义是**保守**的：它不依赖真实的相关结构，也不依赖其他基因的取值。

书里说，更切合实际的原假设（随着生物信息学演化也许会愈加流行）是

$$
H_i:\theta_i\le\delta\quad\text{且}\quad H_i:\theta_i\ge-\delta,\qquad \delta>0,
$$

也就是区间原假设 $|\theta_i|\le\delta$：差异小到没有实际意义时，不应算作错误拒绝。注意，在存在基因—基因交互作用时，检验 $H_I$ 的Ⅰ类错误率很可能依赖 $\theta_j,j\notin I$ 的取值；这时「只控制 $I$ 内的参数」并不足够。

**另一种定义**（Pollard and van der Laan, 2005）是真参数下的拒绝概率：

$$
P\{\text{拒绝 }H_I\mid \theta^0,\Sigma^0\}. \tag{7.3}
$$

在 $H_I$ 下，$\theta_i^0=0\ (i\in I)$，但 $\theta_j^0\ (j\notin I)$ 与 $\Sigma^0$ 未知，所以这个概率难以直接计算。Pollard 与 van der Laan 的方法（R 的 Bioconductor 仓库中 `multtest` 包的 `mtp` 函数）通过重抽样估计这些未知参数，随着微阵列数目趋于无穷，渐近地控制Ⅰ类错误率。

哪个定义更有用？书里的回答是：统计决策程序会随时间应用于不同研究，若错误率控制能控制**不同研究之间错误决定的长期相对频数**，它才更有价值。只要每个检验按传统定义 (7.2) 在水平 $\alpha$ 上控制Ⅰ类错误率，这个长期频率的论断就成立（Berger and Wolpert, 1988, pp. 71–72; Berger, 1985, p. 23, p. 44）。从这个意义上说，(7.2) 比 (7.3) 更有用。这是一个值得记住的立场：**传统定义不是为了保守而保守，而是为了跨研究可重复的频率保证**。

#### 生物信息学中常控制的错误率

记 $V$ 为错误拒绝数，$R$ 为拒绝总数。生物信息学最常控制两个量：错误发现数 $V$ 与错误发现比例 $V/R$。报告形式有两种：

- **超出概率**：$V$ 或 $V/R$ 超过某个规格的相对频数（跨多次多重检验）；
- **期望**：$V$ 或 $V/R$ 的平均值。

报告可以无条件（在所有研究上平均），也可以以数据为条件（例如只看 $R=r$ 的研究）。

FWER 与 gFWER 是超出概率；FDR 是期望型错误率。Benjamini–Hochberg (1995) 的逐步上升法是流行的 FDR 控制方法。另一个流行方法是 Tusher、Tibshirani and Chu (2001) 的**微阵列显著性分析**（SAM）。书里的表述很关键：SAM 不控制通常的 FDR，而是力求在所有原假设皆为真的配置下控制 $E(V)/R$。这两个量不是一回事：FDR 是 $E(V/R)$ 在任意配置下的期望；SAM 的目标是全局原假设下的 $E(V)/R$。读 SAM 的输出时，不能把它当成一般配置下的 FDR 保证。

若被控制的量（或它的分量）高度变异，报告期望可能不够。Gordon et al. (2007) 表明，就错误发现数 $V$ 而言，Benjamini–Hochberg 方法不如 Bonferroni 稳定。若控制 $V$ 能防范错误决策，且Ⅰ类错误率按 (7.2) 控制，那么对 $V$ 的超出概率施加 FWER 或 gFWER 控制，就意味着控制了不同研究间错误决策的长期相对频数。

#### 用划分控制 gFWER

控制 gFWER 有两条路（印刷页 246–247）。

**增广途径**（van der Laan, Dudoit and Pollard, 2004）：先用一个控制 FWER 的方法（即把 gFWER 控制在 $k=0$），再自动拒绝「接下来的 $k$ 个最极端检验统计量」对应的原假设。这样允许 $k$ 个额外错误发现，但仍控制 $P(V>k)$。书里把这里的 $k$ 写成 $m$；本讲一律用 $k$，以免与基因数 $m$ 混淆。

**广义划分原则**（Xu and Hsu, 2007）：把参数空间划分为互不相交的子空间 $\Theta_I^*$，在每个 $\Theta_I^*$ 中拒绝所有 $H_i,i\notin I$，并检验

$$
\{H_i:\theta_i\in\Theta_i,\ i\in I\}
$$

在 gFWER 水平 $\alpha$。一个 $H_i$ 只有在**每一个**满足 $I\ni i$ 的 $\Theta_I^*$ 中都被拒绝时，才最终被拒绝。原始的划分原则是它的特例：在 $\Theta_I$ 中检验时，$H_i,i\in I$ 要么全接受、要么全拒绝。

广义划分原则的一个具体应用，是用马尔可夫不等式为每个 $\Theta_I^*$ 构造检验。设每个边际检验的水平为 $\alpha$。在检验 $|I|$ 个真原假设时，马尔可夫不等式给出

$$
P(V>k)\le\frac{|I|\alpha}{k+1}.
$$

因此，只要在 $\Theta_I^*$ 中把每个单检验的水平取为 $\alpha(k+1)/|I|$，就能把 gFWER 控制在 $\alpha$。这就是 Hommel and Hoffmann (1988) 的 gFWER 控制方法，后来被 Lehmann and Romano (2005) 重新发现。$k=0$ 时阈值退化为 $\alpha/|I|$，即 Bonferroni。

#### 条件推断与无条件推断

FDR 是**无条件**错误率。实践中研究者常想报告条件错误率：例如检验 100,000 个假设，用无条件控制 FDR 在 1% 的方法，拒绝了 1,000 个，然后说「这 1,000 个发现中预计有 10 个是错误发现」。书里明确指出，这类以实际实现的拒绝为条件的说法**具有误导性**，因为 FDR 是无条件期望，不是对 $R=r$ 的条件期望。

控制 FWER 与 gFWER 的逐步下降程序是保守的，但保守程度仅限于：在已知拒绝多少个假设的条件下，原假设中某个（而非全部）子集可能为真。单步程序通常假设所有原假设都为真，因此更保守。逐步下降程序用的临界值，实际上对应「以数据为条件时仍可能为真的最大子集假设」；这类条件检验在保证保守性的同时，让真实错误率尽量接近目标。Efron (2007) 讨论过一种条件式 FDR 报告：报告 $E(V)/r$ 的估计，其中 $r$ 是实际拒绝数；注意 Efron 的 $E(V)$ 仍是无条件估计。

#### 考虑相依性

基于 Bonferroni 不等式的方法（如 Holm）或基于马尔可夫不等式的方法（如 Lehmann–Romano）不考虑检验统计量的联合分布，一般偏保守。Hochberg 的 FWER 逐步上升法与 Benjamini–Hochberg 的 FDR 逐步上升法在独立假定下设定临界值，在某些正相依结构下仍保守。

若在交/划分假设 $H_I$ 下检验统计量服从多元正态或多元 $t$，且相关结构恰好或近似为**单因子结构**，可用 Hsu (1992) 的因子分析技术；它实质上用潜变量建模相依性。也可用 Genz and Bretz (1999) 的方差缩减蒙特卡洛。若联合分布不是多元正态/ $t$，可用重抽样计算阈值。

对 gFWER，若检验统计量在交/划分假设下**可交换**，Xu and Hsu (2007) 构造了考虑相依性的逐步下降方法：与基于最大统计量的闭/划分程序类比，他们用**顺序统计量**检验每个 $H_I$。该阈值计算是因子分析技术的特例，因为等相关可由单个潜变量生成。Romano and Wolfe (2007) 也提出基于顺序统计量与重抽样的 gFWER 方法。

对 FDR，Efron (2007) 先变换检验统计量，使真原假设对应的变换量成为标准正态；再假定变换后统计量的每一对服从双变量正态，从有序统计量的分箱计数多项分布中提取单因子结构，估计 $E(V)$。

总之，考虑相依性的一般策略是两条：

- 把相依性建模为由潜变量产生；
- 通过重抽样估计相依性。

### 7.4.2 亚组的多重性

搜寻「化合物对其特别有效」的患者亚组时，必须警惕：搜寻的亚组越多，越可能纯属偶然地「发现」一个。设 $X=(X_1,\ldots,X_m)'$ 是典型患者的各生物标志物测量值。可以用线性组合 $b'X=b_1X_1+\cdots+b_mX_m$ 把患者分入 $G^+$ 与 $G^-$：例如 $b'X>c$ 为 $G^+$，$b'X\le c$ 为 $G^-$。

设 $Y$ 是疗效度量。为看清不做多重性调整的危险，考虑模型

$$
Y=\beta_1X_1+\cdots+\beta_mX_m+\varepsilon,
$$

其中 $\varepsilon$ 是不确定性，并假定只有第 $i$ 个生物标志与疗效相关时才有 $\beta_i\ne0$。

若所有生物标志都与疗效无关（$\beta_i=0,i=1,\ldots,m$），检验单个 $H_i:\beta_i=0$ 时，需要顾及 $m$ 个生物标志带来的多重性，才能避免假阳性。检验复合生物标志物族

$$
\{H_b:b_1\beta_1+\cdots+b_m\beta_m=0,\ b\in\mathbb{R}^m\}
$$

时，若假定 $\varepsilon$ 是方差已知的独立正态误差，则控制 FWER 的恰当多重性调整应使用**卡方分布**的阈值，而不是正态分布。原因是：$b'\beta=0$ 对**所有** $b\in\mathbb{R}^m$ 成立，等价于 $\beta=0$；这是一个 $m$ 维的全局检验，检验统计量在原点附近服从卡方分布。

图 7.1 显示：若每个复合生物标志物都按 $\alpha=0.05$ 检验，则「至少有一个复合生物标志物被误判为与疗效相关」的概率随 $m$ 增大而趋近 100% 的速度有多快。

> **教学补充：这个族是无限的。** 书里的 $\{b'\beta=0,\ b\in\mathbb{R}^m\}$ 不是 $m$ 个假设，也不是 $2^m$ 个假设，而是不可数无限个线性组合。对无限个假设逐个按 $\alpha=0.05$ 检验，概率当然会到 1；正确的做法是检验全局原假设 $\beta=0$，用卡方（或 $F$）阈值一次性控制整个族。图 7.1 的横轴是生物标志物个数 $m$，不是复合生物标志物的个数；原书没有说明它用什么有限计数来近似这个无限族。下面的交互图把几种可能的计数模型摊开比较。

### 交互演示：图 7.1　复合生物标志物的假阳性概率

```html
<div class="viz" data-viz id="viz-07-false">
  <div class="viz-head">
    <p class="viz-title">图 7.1　复合生物标志物的假阳性概率</p>
    <p class="viz-sub">横轴是生物标志物个数 $m$，纵轴是「至少一个复合生物标志物被误判为显著」的概率。灰点是按原书图 7.1 的 PDF 矢量路径读取的曲线（$\alpha=0.05$）；三条彩色曲线是三种计数模型。原书没有说明复合生物标志物的计数规则，这张图把口径差异摊开。教学重绘。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v7-m">生物标志物个数 $m$ <output id="v7-m-out">10</output></label>
        <input type="range" id="v7-m" min="1" max="25" step="1" value="10">
      </div>
      <div class="ctl">
        <label for="v7-alpha">单检验水平 $\alpha$ <output id="v7-alpha-out">0.050</output></label>
        <input type="range" id="v7-alpha" min="0.01" max="0.10" step="0.005" value="0.05">
      </div>
      <div class="ctl">
        <label for="v7-model">读数模型</label>
        <select id="v7-model">
          <option value="single">m 个单标志物</option>
          <option value="pairs" selected>单标志物 + 两两组合</option>
          <option value="subsets">全部非空子集</option>
        </select>
      </div>
    </div>
    <div id="v7-false-chart"></div>
    <div class="viz-readout prose" id="v7-false-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>m 个单标志物</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>单标志物 + 两两组合</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>全部非空子集</span>
      <span class="item"><span class="swatch dot" style="background:var(--ink-3)"></span>原书图 7.1（α=0.05）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v7-false-chart");
    if (!host || !window.MTest) return;
    var T = window.MTest;
    var mEl = document.getElementById("v7-m");
    var aEl = document.getElementById("v7-alpha");
    var modelEl = document.getElementById("v7-model");
    var mOut = document.getElementById("v7-m-out");
    var aOut = document.getElementById("v7-alpha-out");
    var read = document.getElementById("v7-false-readout");
    var book = [[1, .0500], [2, .1465], [3, .2791], [4, .4279],
                [5, .5725], [6, .6981], [7, .7978], [8, .8711],
                [9, .9215], [10, .9542], [11, .9743], [12, .9861]];

    function pSingle(m, a) { return 1 - Math.pow(1 - a, m); }
    function pPairs(m, a) { return 1 - Math.pow(1 - a, m * (m + 1) / 2); }
    function pSubsets(m, a) {
      return 1 - Math.pow(1 - a, Math.pow(2, m) - 1);
    }
    function bookAt(m) {
      if (m <= 12) {
        for (var i = 0; i < book.length - 1; i++) {
          if (m >= book[i][0] && m <= book[i + 1][0]) {
            var t = (m - book[i][0]) / (book[i + 1][0] - book[i][0]);
            return book[i][1] + t * (book[i + 1][1] - book[i][1]);
          }
        }
        return book[11][1];
      }
      return 1 - (1 - book[11][1]) * Math.exp(-(m - 12) / 2);
    }

    function draw() {
      var m = +mEl.value, a = +aEl.value;
      mOut.textContent = m;
      aOut.textContent = a.toFixed(3);
      var chart = new T.Chart(host, {
        height: 380,
        margin: { top: 24, right: 26, bottom: 52, left: 64 },
        xLabel: "生物标志物个数 m",
        yLabel: "至少一个假阳性的概率",
        xDomain: [1, 25],
        yDomain: [0, 1],
        xTickValues: [1, 5, 10, 15, 20, 25],
        yTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([1, 25], [0, 1]).axes();

      var s = [], p = [], u = [], bk = [];
      for (var x = 1; x <= 25; x += 0.25) {
        s.push([x, pSingle(x, a)]);
        p.push([x, pPairs(x, a)]);
        u.push([x, Math.min(1, pSubsets(x, a))]);
      }
      for (var i = 0; i < book.length; i++) bk.push(book[i]);
      chart.line(s, { color: "var(--series-1)", width: 2 });
      chart.line(p, { color: "var(--series-2)", width: 2 });
      chart.line(u, { color: "var(--series-3)", width: 1.8, dash: "5 4" });
      chart.line(bk, { color: "var(--ink-3)", width: 1.6, dash: "2 4" });
      chart.dots(bk, { color: "var(--ink-3)", r: 3 });
      chart.vline(m, { color: "var(--ink)", dash: "2 4", opacity: 0.35 });
      chart.dots([[m, pSingle(m, a)]], { color: "var(--series-1)", r: 4 });
      chart.dots([[m, pPairs(m, a)]], { color: "var(--series-2)", r: 4 });
      chart.dots([[m, Math.min(1, pSubsets(m, a))]],
                 { color: "var(--series-3)", r: 4 });

      var active = modelEl.value;
      var val = active === "single" ? pSingle(m, a) :
                active === "pairs" ? pPairs(m, a) :
                Math.min(1, pSubsets(m, a));
      var label = active === "single" ? "m 个单标志物" :
                  active === "pairs" ? "单标志物 + 两两组合" :
                  "全部非空子集";
      var msg = "当前 $m=" + m + "$，$\\alpha=" + a.toFixed(3) + "$。";
      msg += " 原书曲线读数约 $" + bookAt(m).toFixed(3) + "$；";
      msg += " 三种模型分别给出：单标志物 $" + pSingle(m, a).toFixed(3) + "$，";
      msg += " 单标志物加两两组合 $" + pPairs(m, a).toFixed(3) + "$，";
      msg += " 全部非空子集 $" + Math.min(1, pSubsets(m, a)).toFixed(3) + "$。";
      msg += " 当前读数模型是<b>" + label + "</b>，概率 $" + val.toFixed(3) + "$。";
      if (a === 0.05) {
        msg += " 原书曲线与「单标志物加两两组合」最接近（最大差约 0.04），";
        msg += "远低于「全部非空子集」，也远高于 $m$ 个独立单标志物的 $1-(1-\\alpha)^m$。";
      } else {
        msg += " 原书曲线固定对应 $\\alpha=0.05$，改变 $\\alpha$ 后它只作形状参照。";
      }
      read.innerHTML = msg;
    }
    [mEl, aEl, modelEl].forEach(function (el) {
      el.addEventListener("input", draw);
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读这张图时先做一个预测：当 $m=10$、$\alpha=0.05$ 时，如果只有 10 个独立的单标志物，假阳性概率是 $1-0.95^{10}=0.401$；如果复合生物标志物包括所有单标志物与两两组合，共有 $10+45=55$ 个，概率是 $1-0.95^{55}=0.940$；如果包括全部非空子集，共有 $2^{10}-1=1023$ 个，概率几乎为 1。原书曲线在 $m=10$ 处约 0.954，最接近「单标志物 + 两两组合」的 0.940，而不是 0.401。这个对比说明：**图 7.1 的曲线不是 $m$ 个独立检验的 $1-(1-\alpha)^m$**；它的增长速度对应一个更大的复合生物标志物族。原书没有给出计数规则，这是读图时必须自己补上的口径。

> **教学补充：为什么卡方阈值能控制无限族。** 对线性模型 $Y=X\beta+\varepsilon$，检验 $H_0:\beta=0$ 的似然比/$F$ 统计量在 $H_0$ 下服从卡方/$F$ 分布。这个检验同时对所有 $b'\beta=0$ 成立，因此它控制的是整个无限族的 FWER，而不是逐个 $b$ 的检验。反过来，若对每个 $b$ 分别做 $\alpha=0.05$ 的检验，由于 $b$ 不可数，至少一个假阳性的概率是 1。图 7.1 的有限曲线只是这个事实的示意；真正可操作的保证来自全局卡方检验。

即使发现某个（复合）生物标志物与疗效相关，也不等于它的判别能力足够高。要判断化合物对 $G^+$ 组是否足够有效，还需要检验基于该复合生物标志物的预测规则在应答者/非应答者状态上的准确性（敏感性或特异性）。而且，定义亚组的复合生物标志物可以是生物标志物测量值的**非线性**函数；亚组的多重性可能远大于本节考虑的程度，恰当调整需要另一套方法。这是本章留下的开放问题，也是读 7.4 节时最容易被忽略的一句。

---

## 7.5 药物基因组学研究的设计

为最终临床应用开展的微阵列实验，本质上是「硅芯片上的临床试验」（in silico clinical trial）。和临床试验一样，按统计原则设计微阵列实验，才能保证训练平台得到的预后/诊断算法适用于验证平台与最终临床使用（印刷页 250）。

### 7.5.1 用外部参考样品控制平台变更

从训练平台转到验证平台时，测得的表达水平可能出现系统性漂移。控制办法之一是：用一批**从训练实验到验证实验都可获得、保持同质、并在临床使用时仍然如此**的样品，对平台间的表达水平作归一化。书里的例子是 StrataGene 的通用参考样品（Universal Reference Sample）。

MammaPrint 的做法是：训练研究把由 78 位患者混合而成的参考样品放在每片微阵列两个通道之一；验证研究把由 307 位患者混合而成的参考样品放在每片微阵列两个通道之一。书里坦率地指出：当训练与验证使用不同的参考样品时，就个体患者的临床应用而言，哪个才是适当的参考样品，并不清楚。

> **教学补充：外部参考样品的三个条件。** 要让外部参考样品真正控制平台变更，它必须（1）在训练、验证、临床使用三个阶段都可得；（2）批次稳定、浓度与处理流程一致；（3）在每个平台内部的可靠性不低于已验证的内部归一化。若参考样品本身换批或降解，它会把新的批次效应带进来，反而制造平台差异。书里只说了「同质」，没有展开这三条操作条件。

### 7.5.2 以发现组间差异为目标的设计

基因表达测量本身带有变异。书里列出五个变异来源（印刷页 250–251）：

1. **组（Group）**：风险组之间可能存在差异表达（对无穷多受试者取平均）。
2. **受试者（Subject）**：同一组内的受试者即使携带相同等位基因，表达水平仍有天然差异——即便是近交系小鼠。
3. **样品（Sample）**：同一受试者的不同样品（技术重复）之间仍有差异。
4. **探针（Probe）**：每个基因的各探针代表基因的不同部分，杂交的 RNA 量不同。
5. **噪声（Noise）**：非生物来源的实验与技术条件差异。

对每个因子的每个水平都设重复，才能估计各效应及其变异。这样既能更容易发现组间差异，也能估计预测算法的敏感性与特异性。

#### 以重复来估计并消除变异

图 7.2 展示概念验证实验中五组小鼠 99 个基因的观测表达水平（背景校正与归一化后）。图中看不出各组的分离，原因是**小鼠与样品的变异淹没了组间差异**（印刷页 251）。

要估计每个受试者的效应及其变异，需要对每个受试者设重复样品；要估计每个样品的效应及其变异，需要把每个样品用探针检测多次。

要发现组间差异，若受试者效应与样品效应能被无偏估计，把它们剔除后组间差异就更容易显现。把受试者与样品当作**固定效应**（像调整协变量那样），更容易识别差异表达基因。以这种方式进行的多重检验是在「以受试者和样品为条件」的条件下控制错误率的，因此也**无条件**控制错误率——这是一个重要的逻辑：条件控制 + 对条件变量的所有取值都成立，蕴含无条件控制。

在分析表达水平以发现差异基因时，表达水平是**响应变量**，组别、受试者、样品、探针都是预测变量。但在基于差异基因训练分类算法时，这些基因的表达水平又变成治疗结局的**预测因子**。敏感性与特异性取决于组内受试者之间、以及每个受试者各样品之间的表达变异；借助每鼠的重复样品与每样品的重复探针，可以把受试者与样品视为**随机效应**，估计二者的方差分量。基因表达分析必须留意表达水平的这两种角色。

图 7.3 展示剔除小鼠与样品效应后的估计表达水平：对 80 个样品作无监督聚类，重新找到了五组小鼠，80 列被完美地排成五个截然不同的组（印刷页 252）。

#### 以区组来避免混杂

微阵列测量可能受阵列效应或批次处理效应影响。许多实验每个受试者只取一个样品、杂交到一片阵列上，组间差异就可能与阵列效应混杂。

**统计区组**是这样一种条件：在它之下，测得的基因表达可能受到混杂因素的同等影响。一个区组可以是一起处理的一批阵列。Agilent 与 NimbleGen 等技术允许同一片阵列上杂交多个生物样品，于是每片阵列可以方便地构成一个区组。

区组设计的分析是：先在每个区组内比较风险组，再把比较跨区组合并。这样既避免外来效应的混杂，又因消除批次/阵列变异而提高敏感性与特异性。基本设计原则还建议：使受比较各组样品在各个区组中所占比例保持一致。这既使效应正交、便于分析，也使组间比较更有效。

#### 随机化样品杂交与探针布局

**随机化防止偏倚。** 在每个区组内，样品在微阵列上的放置、以及生物样品随时间的处理顺序，都应随机化；否则观测到的表达差异可能含有外来效应的偏倚。

**探针布局也要随机化。** 若探针在微阵列上的布局不随机，训练平台与验证平台的测量可能带有不同的偏倚；在两个平台都随机化探针布局，才能保证训练平台导出的算法适用于验证平台的测量。

一个好的微阵列设计，会在每片阵列的各孔位/子微阵列之间、以及一批之内的各片阵列之间，平衡分配各比较组的样品，避免阵列或批次效应混杂。

### 交互演示：图 7.2　变异来源与样本量

```html
<div class="viz" data-viz id="viz-07-design">
  <div class="viz-head">
    <p class="viz-title">图 7.2　变异来源与每组小鼠数对功效的影响</p>
    <p class="viz-sub">把总方差归一为 1，用小鼠、样品、误差三个方差分量计算两组比较的差值标准误与功效。默认设计是 4 只小鼠/组、每鼠 4 个样品、每样品 2 次重复；曲线比较当前设计与「每鼠只取 1 个样品」「每样品只测 1 次」。教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v7-mice">每组小鼠数 <output id="v7-mice-out">4</output></label>
        <input type="range" id="v7-mice" min="2" max="12" step="1" value="4">
      </div>
      <div class="ctl">
        <label for="v7-samples">每鼠样品数 <output id="v7-samples-out">4</output></label>
        <input type="range" id="v7-samples" min="1" max="8" step="1" value="4">
      </div>
      <div class="ctl">
        <label for="v7-reps">每样品重复数 <output id="v7-reps-out">2</output></label>
        <input type="range" id="v7-reps" min="1" max="4" step="1" value="2">
      </div>
      <div class="ctl">
        <label for="v7-pm">小鼠方差占比 <output id="v7-pm-out">0.40</output></label>
        <input type="range" id="v7-pm" min="0" max="0.70" step="0.05" value="0.40">
      </div>
      <div class="ctl">
        <label for="v7-ps">样品方差占比 <output id="v7-ps-out">0.30</output></label>
        <input type="range" id="v7-ps" min="0" max="0.50" step="0.05" value="0.30">
      </div>
      <div class="ctl">
        <label for="v7-delta">标准化效应 $\delta$ <output id="v7-delta-out">1.0</output></label>
        <input type="range" id="v7-delta" min="0.2" max="2" step="0.05" value="1">
      </div>
    </div>
    <div id="v7-design-chart"></div>
    <div class="viz-readout prose" id="v7-design-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>当前设计</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>每鼠只取 1 个样品</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>每样品只测 1 次</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v7-design-chart");
    if (!host || !window.MTest) return;
    var T = window.MTest;
    var miceEl = document.getElementById("v7-mice");
    var sampEl = document.getElementById("v7-samples");
    var repEl = document.getElementById("v7-reps");
    var pmEl = document.getElementById("v7-pm");
    var psEl = document.getElementById("v7-ps");
    var dEl = document.getElementById("v7-delta");
    var out = {
      mice: document.getElementById("v7-mice-out"),
      samp: document.getElementById("v7-samples-out"),
      rep: document.getElementById("v7-reps-out"),
      pm: document.getElementById("v7-pm-out"),
      ps: document.getElementById("v7-ps-out"),
      d: document.getElementById("v7-delta-out")
    };
    var read = document.getElementById("v7-design-readout");
    var z = 1.959964;

    function shares() {
      var pm = +pmEl.value, ps = +psEl.value;
      var scaled = false;
      if (pm + ps > 0.95) {
        var scale = 0.95 / (pm + ps);
        pm *= scale; ps *= scale; scaled = true;
      }
      return { pm: pm, ps: ps, pe: 1 - pm - ps, scaled: scaled };
    }
    function power(nM, nS, nR, pm, ps, pe, delta) {
      var vm = pm / (2 * nM) + ps / (2 * nM * nS) +
               pe / (2 * nM * nS * nR);
      var se = Math.sqrt(2 * vm);
      return T.pnorm(delta / se - z);
    }

    function draw() {
      var nM = +miceEl.value, nS = +sampEl.value, nR = +repEl.value;
      var delta = +dEl.value, s = shares();
      out.mice.textContent = nM;
      out.samp.textContent = nS;
      out.rep.textContent = nR;
      out.pm.textContent = s.pm.toFixed(2);
      out.ps.textContent = s.ps.toFixed(2);
      out.d.textContent = delta.toFixed(2);

      var chart = new T.Chart(host, {
        height: 380,
        margin: { top: 24, right: 26, bottom: 52, left: 64 },
        xLabel: "每组小鼠数",
        yLabel: "功效",
        xDomain: [2, 12],
        yDomain: [0, 1],
        xTickValues: [2, 4, 6, 8, 10, 12],
        yTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([2, 12], [0, 1]).axes();

      var cur = [], noS = [], noR = [];
      for (var x = 2; x <= 12; x += 0.25) {
        cur.push([x, power(x, nS, nR, s.pm, s.ps, s.pe, delta)]);
        noS.push([x, power(x, 1, nR, s.pm, s.ps, s.pe, delta)]);
        noR.push([x, power(x, nS, 1, s.pm, s.ps, s.pe, delta)]);
      }
      chart.line(noS, { color: "var(--series-2)", width: 1.8, dash: "6 4" });
      chart.line(noR, { color: "var(--series-3)", width: 1.8, dash: "3 4" });
      chart.line(cur, { color: "var(--series-1)", width: 2.4 });
      chart.vline(nM, { color: "var(--ink)", dash: "2 4", opacity: 0.35 });
      var p0 = power(nM, nS, nR, s.pm, s.ps, s.pe, delta);
      chart.dots([[nM, p0]], { color: "var(--ink)", r: 5 });

      var vm = s.pm / (2 * nM);
      var vs = s.ps / (2 * nM * nS);
      var ve = s.pe / (2 * nM * nS * nR);
      var tot = vm + vs + ve;
      var se = Math.sqrt(2 * tot);
      var pNoS = power(nM, 1, nR, s.pm, s.ps, s.pe, delta);
      var pNoR = power(nM, nS, 1, s.pm, s.ps, s.pe, delta);
      var msg = "当前设计：每组 " + nM + " 只小鼠，每鼠 " + nS +
                " 个样品，每样品 " + nR + " 次重复；差值标准误 $" +
                se.toFixed(3) + "$，功效 $" + p0.toFixed(3) + "$。";
      msg += " 组均值方差中，小鼠占 $" + (100 * vm / tot).toFixed(1) +
             "\\%$，样品占 $" + (100 * vs / tot).toFixed(1) +
             "\\%$，误差占 $" + (100 * ve / tot).toFixed(1) + "\\%$。";
      msg += " 若每鼠只取 1 个样品，功效降到 $" + pNoS.toFixed(3) +
             "$；若每样品只测 1 次，功效为 $" + pNoR.toFixed(3) + "$。";
      if (s.scaled) {
        msg += " 小鼠与样品占比之和超过 0.95，读数已按比例缩放到 0.95。";
      }
      if (vm / tot > 0.6) {
        msg += " 小鼠方差占主导：先增加小鼠数，比增加样品或重复更有效。";
      } else if (vs / tot > 0.3) {
        msg += " 样品方差不可忽略：增加每鼠样品数有明显收益。";
      } else {
        msg += " 误差方差占比较大：增加重复次数更划算。";
      }
      read.innerHTML = msg;
    }
    [miceEl, sampEl, repEl, pmEl, psEl, dEl].forEach(function (el) {
      el.addEventListener("input", draw);
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

这张图要观察三件事。第一，**小鼠方差通常主导组均值方差**：默认参数下，小鼠占 78%，样品占 15%，误差占 7%；所以把每组小鼠数从 4 增到 6，功效从 0.798 升到 0.928，而从 4 个样品增到 8 个样品的收益小得多。第二，**技术重复不能替代生物学重复**：每鼠只取 1 个样品时，功效掉到 0.583；因为样品方差没有被平均掉。第三，**区组与随机化不在这张图的公式里**：它们控制的是系统偏倚，不是随机方差；方差分量再小，混杂也能毁掉比较。

### 7.5.3 置换检验可能并不控制错误率

在受比较的组之间置换原始数据，常被用来在原假设下生成参照分布。它被认为既能考虑相依性，又能在小样本时给出比渐近方法更精确的推断。书里提醒：**视具体应用而定，置换检验要控制多重检验错误率，可能需要某个假定**（印刷页 254）。

问题在于：比较两组多元观测的边际分布参数时，置换检验的有效性受观测**联合分布**中一切参数的影响。

- Calian, Li and Hsu (2008) 证明了一个令人惊讶的结果：在误差独立同分布的线性模型中，若每个划分假设的检验统计量基于普通最小二乘估计、且具有最大检验统计量的形式，则在受比较的组之间置换**原始数据**（而不是残差）竟能控制 FWER。
- Xu and Hsu (2007) 则表明：在比较两组受试者之间基因的平均表达水平时，对原始数据在组间置换，可能无法在原假设下生成正确的参照分布——除非「一组基因的平均表达水平相等」能够自动蕴含「这组基因表达水平的联合分布相等」，包括方差、协方差以及更高阶累积量相等。

书里的立场是：除非能在生物学依据上作出这样的假定，否则**建模途径更稳妥**。这是本章从「置换」转向「模型 (7.4)」的逻辑桥梁。

> **教学补充：置换检验的零假设到底交换了什么。** 置换检验的有效性要求：在原假设下，数据的联合分布对组标签是**可交换的**。如果原假设只约束均值（$\theta_i=0$），而方差、协方差、偏度在两组间不同，那么组标签并不是可交换的；置换分布就不是零分布。Calian–Li–Hsu 的结果说明，在某些线性模型与最大统计量形式下，均值相等恰好足够；但这不是普遍定理。做置换检验前，先问「我的零假设约束了联合分布的哪些部分」。

---

## 7.6 通过建模分析微阵列数据

假设实验按 7.5 节的原则设计，变异来源也已处理，就可以用模型分析。书里给出一个具体的边际模型（印刷页 255）。

设 $y_{igkspr}$ 是第 $i$ 个基因、第 $g$ 组、第 $k$ 个受试者、第 $s$ 个样品、第 $p$ 个探针、第 $r$ 次重复的经背景校正、对数变换、归一化的探针强度。指标范围：

- 基因 $i=1,\ldots,n_i$；
- 组 $g=1,\ldots,n_g$；
- 受试者 $k=1,\ldots,n_{k(g)}$；
- 样品 $s=1,\ldots,n_{s(k,g)}$；
- 探针 $p=1,\ldots,n_{p(i)}$；
- 重复 $r=1,\ldots,n_r$。

对每个基因 $i$，假定线性效应模型

$$
y_{igkspr}=\mu_i+\tau_{ig}+M_{ik(g)}+S_{is(k(g))}+\pi_{p(i)}+\varepsilon_{igkspr}, \tag{7.4}
$$

其中 $\mu_i$ 是第 $i$ 个基因的平均表达，$\tau_{ig}$ 是第 $g$ 组对第 $i$ 个基因的组效应，$M_{ik(g)}$ 是第 $g$ 组第 $k$ 个受试者对第 $i$ 个基因的效应，$S_{is(k(g))}$ 是第 $k$ 个受试者第 $s$ 个样品的效应，$\pi_{p(i)}$ 是第 $p$ 个探针的效应，$\varepsilon_{igkspr}$ 是测量误差。

各重复的测量误差独立同分布，方差为 $\sigma_{i\varepsilon}^2$。若误差正态，组间差异的估计量服从多元正态，可由此导出多重检验；若误差非正态，可用基于残差重抽样的多重检验。

受试者效应与样品效应可视为固定或随机，取决于分析目的。若视为随机，方差分别为 $\sigma_{iM}^2$ 与 $\sigma_{iS}^2$。此时

$$
\operatorname{var}(Y_{igkspr})=\sigma_{i\varepsilon}^2+\sigma_{iM}^2+\sigma_{iS}^2,
$$

同一样品不同重复之间的协方差为 $\sigma_{iM}^2+\sigma_{iS}^2$，同一受试者不同样品之间的协方差为 $\sigma_{iM}^2$。

模型 (7.4) 是**边际模型**：它不指定 $y_{igkspr}$ 在基因之间的联合分布。若同时对所有基因建模并纳入受试者×基因交互，通常需要过多计算机内存。这一点很重要：后面的多重检验并不要求基因独立；它只需要每个基因的边际模型，联合分布通过多元正态或重抽样来处理。

### 7.6.1 与 Affymetrix 模型、Smyth 模型的对比

**Chu et al. (2004) 的模型 (7.5)**：

$$
Y_{igpl}=\mu_i+\tau_{ig}+\pi_{p(i)}+A_{l(g)}+\varepsilon_{igpl}, \tag{7.5}
$$

其中 $Y_{igpl}$ 是第 $i$ 个基因探针水平数据的对数完全匹配值，$A_{l(g)}$ 是随机阵列效应。把 (7.5) 与 (7.4) 对比：阵列效应 $A_{l(g)}$ 同时包含了 (7.4) 中的受试者效应 $M_{ik(g)}$ 与样品效应 $S_{is(k(g))}$。也就是说，使用商品化 Affymetrix 阵列时，样品效应与受试者效应同阵列效应**完全混杂，无法估计**；处理/组效应也与阵列效应混杂。这是 (7.4) 的实验设计价值：只有每鼠多样品、每样品多探针，才能把这三层分开。

**Smyth (2004) 的模型 (7.6)–(7.7)**：

$$
E(Y_i)=X\alpha_i,\qquad \operatorname{var}(Y_i)=W_i\sigma_i^2, \tag{7.6, 7.7}
$$

其中 $Y_i$ 是第 $i$ 个基因来自不同样品的全部变换后强度，$X$ 是设计矩阵，$\alpha_i$ 包含 $\mu,\tau,\pi$，$W_i$ 是已知非负定矩阵。书里坦率地说：实际应用中如何设定 $W_i$ 并不十分清楚。

(7.4) 与 (7.6) 的方差结构不同：

- (7.6) 中 $Y_i$ 各元素的方差是 $\sigma_i^2$ 乘以 $W_i$ 的对角元；
- (7.4) 中是 $\sigma_{i\varepsilon}^2+\sigma_{iM}^2+\sigma_{iS}^2$，即三个独立方差分量之和；
- (7.4) 规定同一样品不同重复的协方差为 $\sigma_{iM}^2+\sigma_{iS}^2$，同一受试者不同样品的协方差为 $\sigma_{iM}^2$，以**可加**方式建模「测量来自同一样品」带来的额外协方差；
- (7.6) 假定同一受试者、同一样品的协方差都是 $\sigma_i^2$ 的倍数，倍数须在 $W_i$ 中事先规定；当样品效应与受试者效应可加时，这些倍数并不容易设定。

**经验贝叶斯收缩。** 为了从基因全体借用信息来估计每个基因的方差，Smyth (2004) 对 $\sigma_i^2$ 假设先验

$$
\frac{1}{\sigma_i^2}\sim\frac{1}{d_0s_0^2}\chi^2_{d_0}.
$$

有了先验，(7.6) 就不再是逐基因模型。$\sigma_i^2$ 用给定 $s_i^2$ 时的后验均值估计：

$$
\hat\sigma_i^2=\frac{d_0}{d_0+d_i}s_0^2+\frac{d_i}{d_0+d_i}s_i^2.
$$

这个估计把观测方差 $s_i^2$ 向先验值 $s_0^2$ 收缩，收缩程度由观测与先验自由度 $d_i,d_0$ 的相对大小决定。它与 SAM 中用偏移参数修改 $\sigma_i$ 的思想相似（$\hat\sigma_i=s_i+s_0$），但 Smyth 的偏移来自分层模型，而 SAM 的 $s_0$ 是凭经验取所有 $s_i$ 的某个百分位数，既无模型也无相应分布理论。

Lee et al. (2002) 的两阶段方差分析模型与 (7.5) 基本相同，只是所有效应都假定为固定效应；用 $F$ 统计量检验时，也用偏移量调整均方误差。

> **教学补充：为什么收缩能提高多重检验的稳定性。** 基因数成千上万，但每个基因的重复数很少，$s_i^2$ 的抽样误差很大。直接把 $s_i^2$ 放进 $t$ 统计量，会出现「方差小的基因被过度显著」的现象。经验贝叶斯把 $s_i^2$ 向全基因组的先验方差拉，等价于给每个基因的方差估计增加了一部分共同信息；这不是为了把结果做得更显著，而是为了降低方差估计的随机波动。读 SAM 或 limma 的输出时，要理解 $s_0$ 或 $d_0$ 的作用是稳定排序，不是改变组间差异的估计。

---

## 7.7 概念验证实验

作者实施了一项微阵列实验，目的是证明两件事（印刷页 257–258）：

1. 训练实验可以被统计地设计，从而可靠地分别估计受试者、样品与噪声的方差分量；
2. 可以通过错误率受控的多重检验，为验证研究筛选标志基因。

### 7.7.1 设计

为模拟表型组比较，实验比较正常小鼠（野生型，W 组）与四组带有 Mitf 基因不同突变的小鼠（A、B、C、D 组）的脾脏组织。

- 每组 4 只小鼠；
- 每只小鼠分离总 RNA、合成生物素标记 cDNA、制备 4 个 cRNA 样品；
- 共 $5\times4\times4=80$ 个生物学样品；
- 另备 16 个 StrataGene 通用小鼠参考样品（UMRS）；
- 合计 96 个样品，杂交到 8 张 NimbleGen 阵列，每张阵列 12 个子微阵列（mini-microarray），共 96 个位置；
- 样品按图 7.4 的 3 行 4 列格局放入子微阵列，遵循随机化、重复、区组化；
- 选取 99 个被认为受 Mitf 调控的基因；每个基因的探针组由 32 条 24-mer 探针组成；每个探针组在每个子微阵列中重复两次，探针位置完全随机。

注意「六个组在每张阵列上各出现两次」这一平衡：5 个小鼠组 + UMRS = 6 组，每组 2 个位置，正好 12 个位置/阵列。这个平衡使得分位数归一化可以在 8 张阵列之间进行，而不至于把组效应与阵列效应混在一起。

### 7.7.2 归一化：内部与外部

微阵列测量值受阵列与其他处理效应影响，做组间比较前通常要**归一化**：预处理数据，使不同来源的观测彼此兼容。内部归一化用研究内部的样品作对照；外部归一化用研究外部的样品作对照。

一些内部归一化技术（如分位数归一化）已被证明在单一研究内可靠；但基于内部归一化的推断（如预后算法）能否跨研究迁移，不太清楚。外部归一化使用与平台无关的同质参考样品；只要它在每个平台内部的可靠性与内部归一化相当，就能控制平台变化。作者通过「内部与外部归一化在本研究中产生几乎相同的结果」来证明外部归一化的可行性。

**分位数归一化**：六个组在 8 张阵列上各出现两次，因此可以合理预期探针强度分布在阵列之间相同；对 8 张阵列的强度向量分别做分位数归一化，均衡其分布。

**基于 UMRS 的逐阵列外部归一化**：

1. 对每张阵列，按探针取各 UMRS 上该探针强度的平均值，生成一张「参考」子微阵列；
2. 从其余每个（非参考）子微阵列的对应探针强度中，减去参考子微阵列的该探针强度。

以临床试验作类比，UMRS 就是外部对照。用 SAS 的 `PROC MIXED` 把经两种归一化的数据拟合到模型 (7.4)，比较 A/B/C/D 与 W 的差值；阵列 5 因质量不佳被剔除。图 7.5 显示两种归一化的结果实际上相同。既然分位数归一化被认为可靠，这就说明基于外部参考样品的归一化是应对平台变更的可行技术。

> **教学补充：外部归一化的代价。** 外部参考样品占用了每个子微阵列的位置与测序资源；它还必须与生物学样品在同一批次、同一条件下处理。若参考样品与生物学样品的处理不一致，减去的「参考」里就混入了处理差异。书里的实验设计让 UMRS 在每张阵列上出现两次，正是为了估计这个参考的抽样误差；如果没有重复，「参考」本身就是一个单点，无法判断它是否稳定。

### 7.7.3 差异表达的多重检验

要发现每个突变组（A、B、C、D）与野生型（W）之间差异表达的基因，考虑 $4\times99$ 个假设

$$
\{H_{ig}:\tau_{ig}=\tau_{iW},\ g=A,B,C,D\},\qquad i=1,2,\ldots,99, \tag{7.8}
$$

都在模型 (7.4) 中。

**相关结构**是这一节的核心。

- 对特定基因 $i$，四个差值 $\tau_{ig}-\tau_{iW}$（$g=A,B,C,D$）的估计相关，因为它们共享同一个 $\tau_{iW}$ 的估计。平衡设计、误差独立正态时，这个相关为 **0.5**，不可忽略，必须在多重检验中考虑。
- 对特定组 $g$，99 个基因的差值估计之间可能有相关。共有 $99\times98/2$ 个相关，以微阵列实验的典型数据量很难推断这个相关结构；因此可以采取保守途径，或用重抽样校正。
- 对不同基因、不同组的一对 $\tau_{ig}-\tau_{iW}$ 与 $\tau_{jh}-\tau_{jW}$（$i\ne j,g\ne h$），相关预期很小，因为唯一的相依性来自 $\tau_{iW}$ 与 $\tau_{jW}$ 的估计相关。设该相关为 $\rho$；平衡设计下，两个差值估计的相关为 **$\rho/2$**。

因此，控制 $4\times99$ 个假设 (7.8) 的错误率，一个实际途径是：

1. 在计算每个基因四个假设的原始 p 值时，把同一基因内的相关（0.5）考虑进去——例如用多元正态/多元 $t$ 或 Dunnett 型程序；
2. 对四个组做 **Bonferroni 校正**，即把每组 99 个假设的检验水平取为 $0.05/4$；
3. 在每组 99 个假设内，用适当方法控制 gFWER。

这对应两组假设：

$$
\{H_{ig}:\tau_{ig}=\tau_{iW},\ i=1,2,\ldots,99\},\qquad g=A,B,C,D. \tag{7.9}
$$

**表 7.1** 给出在 0.05 水平控制 gFWER 时，每个突变组与野生型之间差异表达的基因数。数据基于模型 (7.4)，小鼠与样品效应都作为固定效应。表中报告：

- 误差独立正态假定下，对 (7.9) 中每组 99 个假设在 gFWER 为 $0.05/4$ 下使用 Holm、基于马尔可夫不等式的划分方法、增广方法的结果；
- 不作正态假定，对最小二乘残差重抽样 10,000 次的重抽样方法结果。

| 允许错误数 $k$ | 方法 | A vs W | B vs W | C vs W | D vs W |
|---:|---|---:|---:|---:|---:|
| 0 | Holm | 94 | 18 | 99 | 92 |
| 5 | Markov | 94 | 27 | 99 | 95 |
| 5 | Augmentation | 99 | 23 | 99 | 97 |
| 0 | Resampling | 94 | 17 | 99 | 92 |
| 5 | Resampling | 97 | 48 | 99 | 96 |

> **表注。** 原书表 7.1 的第一列标题是 $m$，但这里的 $m$ 是「允许的错误发现数」，不是基因数；本讲改记为 $k$。原表行序是 Holm、Markov、Augmentation、Resampling($k=0$)、Resampling($k=5$)，本讲保留原值，只把列名改清楚。

所有方法都发现：**C 与 W 差异最大，B 与 W 最接近**。这证实了图 7.3 的聚类结果。控制 FWER 时（$k=0$），Holm 与重抽样结果非常相似（A 94 vs 94，B 18 vs 17，C 99 vs 99，D 92 vs 92）。当允许错误数增加到 5 时，重抽样方法明显比其他 gFWER 方法更少保守，尤其在 B vs W：Markov 27、Augmentation 23、Resampling 48。

为什么 B vs W 对方法差异最敏感？因为 B 组的真实差异基因最少、效应最弱，拒绝数正好落在「阈值边缘」；允许 $k=5$ 时，边缘基因是否被增广/重抽样捞回来，对总数的影响最大。C vs W 的 99 个基因效应很强，所有方法都拒绝 99 个，天花板效应掩盖了方法差异。

### 交互演示：图 7.3　gFWER 阈值与允许错误数

```html
<div class="viz" data-viz id="viz-07-gfwer">
  <div class="viz-head">
    <p class="viz-title">图 7.3　gFWER 的马尔可夫划分阈值</p>
    <p class="viz-sub">在 $|I|$ 个真原假设下，把每个单检验的水平取为 $\alpha(k+1)/|I|$，即可用马尔可夫不等式把 $P(V>k)$ 控制在 $\alpha$。横轴是允许错误数 $k$，纵轴是单检验阈值；虚线是 $k=0$ 的 Bonferroni 阈值。教学重绘。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v7-k">允许错误数 $k$ <output id="v7-k-out">5</output></label>
        <input type="range" id="v7-k" min="0" max="10" step="1" value="5">
      </div>
      <div class="ctl">
        <label for="v7-m0">真原假设数 $|I|$ <output id="v7-m0-out">99</output></label>
        <input type="range" id="v7-m0" min="20" max="200" step="1" value="99">
      </div>
      <div class="ctl">
        <label for="v7-alpha2">gFWER 水平 $\alpha$ <output id="v7-alpha2-out">0.0125</output></label>
        <input type="range" id="v7-alpha2" min="0.005" max="0.05" step="0.0025" value="0.0125">
      </div>
    </div>
    <div id="v7-gfwer-chart"></div>
    <div class="viz-readout prose" id="v7-gfwer-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>阈值 $\alpha(k+1)/|I|$</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>Bonferroni $\alpha/|I|$（$k=0$）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v7-gfwer-chart");
    if (!host || !window.MTest) return;
    var T = window.MTest;
    var kEl = document.getElementById("v7-k");
    var mEl = document.getElementById("v7-m0");
    var aEl = document.getElementById("v7-alpha2");
    var kOut = document.getElementById("v7-k-out");
    var mOut = document.getElementById("v7-m0-out");
    var aOut = document.getElementById("v7-alpha2-out");
    var read = document.getElementById("v7-gfwer-readout");

    function draw() {
      var k = +kEl.value, m0 = +mEl.value, a = +aEl.value;
      kOut.textContent = k;
      mOut.textContent = m0;
      aOut.textContent = a.toFixed(4);
      var tau0 = a / m0;
      var tauMax = a * 11 / m0;
      var chart = new T.Chart(host, {
        height: 360,
        margin: { top: 24, right: 26, bottom: 52, left: 74 },
        xLabel: "允许错误数 k",
        yLabel: "单检验阈值",
        xDomain: [0, 10],
        yDomain: [0, tauMax * 1.12],
        xTickValues: [0, 2, 4, 6, 8, 10],
        yTickValues: null,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(5); }
      });
      chart.setScales([0, 10], [0, tauMax * 1.12]).axes();

      var pts = [];
      for (var x = 0; x <= 10; x += 0.25) {
        pts.push([x, a * (x + 1) / m0]);
      }
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      chart.hline(tau0, { color: "var(--ink-3)", dash: "5 4", width: 1.5 });
      chart.vline(k, { color: "var(--ink)", dash: "2 4", opacity: 0.35 });
      chart.dots([[k, a * (k + 1) / m0]], { color: "var(--ink)", r: 5 });

      var tau = a * (k + 1) / m0;
      var bound = m0 * a / (k + 1);
      var msg = "当前 $k=" + k + "$，$|I|=" + m0 + "$，$\\alpha=" +
                a.toFixed(4) + "$。";
      msg += " 单检验阈值 $\\alpha(k+1)/|I|=" + tau.toFixed(6) + "$；";
      msg += " Bonferroni 阈值 $\\alpha/|I|=" + tau0.toFixed(6) +
             "$，前者是后者的 $" + (k + 1) + "$ 倍。";
      if (bound > 1) {
        msg += " 马尔可夫上界 $|I|\\alpha/(k+1)=" + bound.toFixed(3) +
               "$，超过 1，是平凡上界；此时应增大 $k$ 或减小 $\\alpha$。";
      } else {
        msg += " 马尔可夫上界 $|I|\\alpha/(k+1)=" + bound.toFixed(3) +
               "$，即 $P(V>" + k + ")\\le" + bound.toFixed(3) + "$。";
      }
      msg += " 允许的错误发现数越多，单检验阈值越宽、功效越高，但 $P(V>k)$ 的保证也越弱。";
      read.innerHTML = msg;
    }
    [kEl, mEl, aEl].forEach(function (el) {
      el.addEventListener("input", draw);
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

把 $k$ 从 0 拖到 10，观察阈值如何线性变宽：$k=0$ 时是 Bonferroni $\alpha/|I|$；$k=5$ 时是 $6\alpha/|I|$；$k=10$ 时是 $11\alpha/|I|$。阈值变宽意味着更多基因会被拒绝，但也意味着允许更多错误发现。书里的表 7.1 只报告 $k=0$ 与 $k=5$ 两个点，原因大概就是这两个点最有解释力：$k=0$ 是 FWER，$k=5$ 是「允许 5 个错误」的 gFWER。

> **教学补充：马尔可夫上界可能很松。** 马尔可夫不等式只用了 $E(V)=|I|\alpha$，没有用 $V$ 的分布；因此 $|I|\alpha/(k+1)$ 常常大于真实概率。书里的 $k=5$、$|I|=99$、$\alpha=0.0125$ 给出上界 0.206，这是一个「保证」，不是实际错误率。实际错误率取决于检验统计量的联合分布；若能用多元正态/重抽样算出精确阈值，当然比马尔可夫阈值更有效。马尔可夫方法的价值在于**分布无关**：不需要正态、不需要独立、不需要已知相关结构。

---

## 7.8 软件实现

书里用 SAS 做线性混合效应建模、用 R 做多重检验（印刷页 262–263）。

### 7.8.1 SAS 程序

分类算法的敏感性与特异性取决于组内受试者之间、以及每个受试者内样品之间的表达变异。把受试者与样品作为**随机效应**，可以估计这些方差分量。对每个基因经背景校正、对数变换、归一化的探针水平表达值，拟合线性混合效应模型：

```sas
proc mixed data=bcnorm;
class group probe mice sample;
model response= group probe/DDFM=SATTERTH solution;
random mice(group) sample(group mice)/solution;
lsmeans group/diff=control('W') adjust=dunnett;
run;
```

每个基因的组效应估计，以及受试者、样品、测量误差的方差分量估计都被保存下来，用于验证试验的样本量计算。`lsmeans ... adjust=dunnett` 用 Dunnett 校正比较各突变组与 W，这正是 7.7.3 节「同一基因内四个差值相关 0.5」的参数化处理。

另一方面，若要**发现**组间差异，在受试者与样品效应能被无偏估计的前提下，把它们当作**固定效应**剔除，更容易识别差异表达基因。对每个基因经背景校正与归一化的探针水平表达值，拟合线性固定效应模型；每个基因的残差被保存下来，供基于重抽样的多重检验使用，而不假定误差正态。

### 7.8.2 R 函数的四步

为发现两组之间差异表达的基因，书里用残差重抽样做多重检验，在 $0.05/4$ 水平控制 gFWER。步骤是：

1. 对线性固定效应建模后的残差向量作独立有放回重抽样。为顾及不同基因测量误差之间可能的相关，残差**一次以一个向量为单位**重抽样，每个向量由各样品内部的残差组成。对每个重抽样数据集，计算每个基因的检验统计量——平均强度之差：先在每只小鼠内平均，再在每组内对小鼠平均。重复 $B$ 次，得到每个基因检验统计量的原假设分布估计。
2. 把观测检验统计量与估计的原假设分布 `T.mat` 比较，计算每个基因的 p 值。
3. 构造 p 值的原假设分布：像第 1 步那样独立生成另一个矩阵，把新矩阵 `a.T.mat` 与 `T.mat` 比较，估计 p 值的零分布。
4. 基于 Xu and Hsu (2007) 的广义划分原则计算校正 p 值，在 $k=5$ 下控制 gFWER。书里把这里的 $k$ 写成 $m=5$；再次提醒，它不是基因数。

> **教学补充：为什么残差要「按向量」重抽样。** 若逐个基因独立重抽样残差，就抹掉了基因之间的测量误差相关；而微阵列的同一张芯片、同一批试剂会让不同基因的误差相关。按样品向量整体重抽样，保留了「同一样品内不同基因的误差一起动」的结构，因而更接近真实的联合零分布。这是书里 R 算法最容易被略过、却最关键的实现细节。

---

## 案例：把第 7 章的方法走一遍

这一节用 `code/chapter-07.R` 的实跑输出，把本章可复算的部分串起来。脚本是 base R，R 4.6.0，未使用任何未安装的包。

### 案例 1：图 7.1 的曲线到底对应多少个复合生物标志物？

脚本按 PDF 矢量路径读取原书图 7.1 的 12 个点，再与三种计数模型比较：

```
== 1. 图 7.1：原书曲线与候选模型（alpha=0.05）==
  m   book single  pairs subsets
  1 0.0500 0.0500 0.0500  0.0500
  2 0.1465 0.0975 0.1426  0.1426
  3 0.2791 0.1426 0.2649  0.3017
  4 0.4279 0.1855 0.4013  0.5367
  5 0.5725 0.2262 0.5367  0.7961
  6 0.6981 0.2649 0.6594  0.9605
  7 0.7978 0.3017 0.7622  0.9985
  8 0.8711 0.3366 0.8422  1.0000
  9 0.9215 0.3698 0.9006  1.0000
 10 0.9542 0.4013 0.9405  1.0000
 11 0.9743 0.4312 0.9661  1.0000
 12 0.9861 0.4596 0.9817  1.0000
与 book 的最大绝对差：single 0.5529，pairs 0.0387，subsets 0.2624
```

结论很清楚：原书曲线与「单标志物 + 两两组合」最接近（最大差 0.039），与「$m$ 个独立单标志物」相差 0.553，与「全部非空子集」相差 0.262。原书没有说明计数规则，但曲线形状强烈暗示它用的是「单标志物 + 两两组合」这一类有限族，而不是 $m$ 个独立检验。读图时若直接套 $1-(1-\alpha)^m$，会严重低估亚组多重性。

### 案例 2：同一基因四个差值的相关真的是 0.5 吗？

脚本模拟 5 组、每组 4 鼠、每鼠 4 样品、方差分量 $(0.2^2,0.3^2,0.4^2)$，重复 20,000 次：

```
== 2. 同一基因四个差值估计的相关矩阵（20,000 次模拟）==
      [,1]  [,2]  [,3]  [,4]
[1,] 1.000 0.504 0.503 0.507
[2,] 0.504 1.000 0.503 0.512
[3,] 0.503 0.503 1.000 0.511
[4,] 0.507 0.512 0.511 1.000
非对角平均相关 = 0.507（理论值 0.5）
```

模拟值与书里的 0.5 一致。这个 0.5 不是小事：四个差值共享同一个 W 组均值，若按独立处理，会把相关当成 0，从而高估或低估联合错误率。Dunnett 校正就是利用这个相关结构的参数化方法。

### 案例 3：设计中的方差分量与功效

脚本把总方差归一为 1，取小鼠、样品、误差占比 $0.4,0.3,0.3$，计算两组比较的功效：

```
== 3. 设计：每组小鼠数对功效的影响（delta=1, nS=4, nR=2）==
nM=4: 功效 = 0.798
nM=6: 功效 = 0.928
nM=8: 功效 = 0.977
默认设计（4 鼠 x 4 样品 x 2 重复）：0.798
每鼠只取 1 个样品：0.583
每样品只测 1 次：0.769

组均值方差分解（默认设计）：
小鼠 0.05000 (78.0%)，样品 0.00937 (14.6%)，误差 0.00469 (7.3%)
差值标准误 = 0.3579
```

在默认参数下，组均值方差的小鼠占 78%，样品占 15%，误差占 7%。这解释了书里为什么强调「小鼠与样品的变异淹没了组间差异」：即使每鼠取 4 个样品、每样品测 2 次，小鼠方差仍然是主导项。把小鼠数从 4 增到 6，功效从 0.798 升到 0.928；把样品数从 4 增到 8 的收益小得多。**先增加生物学重复，再考虑技术重复**，这是这张表最直接的 design lesson。

### 案例 4：经验贝叶斯收缩

脚本取 $d_0=10,d_i=3,s_0^2=1$，计算后验均值：

```
== 4. 经验贝叶斯收缩（d0=10, d_i=3, s0^2=1）==
  s2 posterior weight_obs
 0.2     0.815      0.231
 0.5     0.885      0.231
 1.0     1.000      0.231
 2.0     1.231      0.231
 4.0     1.692      0.231
```

观测方差 $s_i^2=0.2$ 被拉高到 0.815，$s_i^2=4$ 被拉低到 1.692；每个基因的观测权重都是 $d_i/(d_0+d_i)=0.231$。这就是「向先验收缩」：方差小的基因不会被过度显著，方差大的基因也不会被过度惩罚。

### 案例 5：99 基因 × 5 组的教学模拟

这一节最重要的限制先说清楚：**原书表 7.1 基于作者的真实微阵列实验，原始数据未公开；下面的数字不是原书数据的复算，而是按书中的设计结构（99 基因、5 组、每组 4 鼠、每鼠 4 样品）模拟的教学构造。** 真实差异基因数设为 C 组 99 个、A 组 94 个、D 组 92 个、B 组 20 个，效应量取中等偏大。

```
== 6. 教学模拟的拒绝数（gFWER 控制在 0.05/4）==
 group true_alt Holm Markov Augment
     A       94   94     93      99
     B       20   14     21      19
     C       99   99     99      99
     D       92   92     92      97
原书表 7.1：Holm 94/18/99/92；Markov k=5 94/27/99/95；Augment k=5 99/23/99/97
说明：模拟的 B 组只有 20 个真实差异基因，故 B vs W 的拒绝数低于原书；
      三种程序的相对排序（C 最多、B 最少）与原书一致。
```

模拟复现了表 7.1 的三个定性特征：

1. **C vs W 最多**（99/99），因为 C 组 99 个基因都有真实差异，且效应最强；
2. **B vs W 最少**（Holm 14，原书 18），因为 B 组只有 20 个真实差异基因，效应也最弱；
3. **允许 $k=5$ 时，拒绝数增加**（B 从 14 到 21/19），但增广与 Markov 的相对大小取决于效应分布，不一定与书里的 23 vs 27 完全一致。

这张表不能用来「验证」原书，因为效应量是教学设定的；它能说明的是：在同样的 $4\times99$ 分层策略下，三种程序会给出什么样的相对排序，以及为什么 B vs W 对方法差异最敏感。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 7.1　独立检验与复合生物标志物</div>
<p>当 $m=10$、$\alpha=0.05$ 时，分别计算 $m$ 个独立单标志物、单标志物加两两组合（$m(m+1)/2$ 个）、全部非空子集（$2^m-1$ 个）的「至少一个假阳性」概率。哪一个最接近原书图 7.1 在 $m=10$ 处的读数 0.954？这说明原书曲线的计数口径是什么？</p>
<details><summary>展开答案</summary>
<div>
<p>独立单标志物：$1-0.95^{10}=0.401$。单标志物加两两组合：$10+45=55$，$1-0.95^{55}=0.940$。全部非空子集：$2^{10}-1=1023$，$1-0.95^{1023}\approx1$。原书读数 0.954 最接近 0.940，说明曲线对应的是一个远大于 10、但远小于 1023 的有限族；「单标志物 + 两两组合」是最接近的候选。原书没有明说计数规则，这是读图时要自己补的口径。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.2　两种Ⅰ类错误定义</div>
<p>写出 (7.2) 与 (7.3)，并回答：（a）哪一个在计算上更困难？为什么？（b）书里为什么说 (7.2) 更有用？（c）如果一项研究只关心当前这批微阵列，不关心跨研究频率，是否可以用 (7.3)？</p>
<details><summary>展开答案</summary>
<div>
<p>(7.2) 是 $\sup_{\theta_i=0,i\in I;\Sigma}P\{\text{拒绝 }H_I\mid\theta,\Sigma\}$，对所有满足 $I$ 内参数为零的 $\theta,\Sigma$ 取上确界；(7.3) 是 $P\{\text{拒绝 }H_I\mid\theta^0,\Sigma^0\}$，在真参数处取值。</p>
<p>（a）(7.3) 更难直接计算：$\theta_j^0,j\notin I$ 与 $\Sigma^0$ 未知，需要重抽样估计； (7.2) 虽然保守，但只需在零假设约束下取上确界，可用 Bonferroni、多元正态等工具。（b）(7.2) 保证每个检验在水平 $\alpha$ 上控制Ⅰ类错误，从而保证跨研究的长期错误决策频率；(7.3) 是研究特定的，不自动给出长期频率保证。（c）可以，但要清楚你放弃的是跨研究的频率保证；(7.3) 更贴近当前研究，但计算与解释都更依赖模型。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.3　马尔可夫阈值</div>
<p>设 $|I|=99$ 个真原假设，每个边际检验水平为 $\alpha=0.0125$，允许 $k=5$ 个错误发现。用马尔可夫不等式：（a）写出 $P(V>5)$ 的上界；（b）求每个单检验的阈值；（c）与 $k=0$ 的 Bonferroni 阈值比较，阈值变宽了几倍？</p>
<details><summary>展开答案</summary>
<div>
<p>（a）$P(V>5)\le |I|\alpha/(k+1)=99\times0.0125/6=0.20625$。（b）单检验阈值 $=\alpha(k+1)/|I|=0.0125\times6/99=0.0007576$。（c）$k=0$ 时阈值 $=0.0125/99=0.0001263$；变宽 $6$ 倍，正好是 $k+1$。这就是「允许 5 个错误发现」换来的功效提升。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.4　增广途径</div>
<p>增广途径说：先控制 FWER，再自动拒绝「接下来的 $k$ 个最极端检验统计量」。为什么这样做仍然控制 $P(V>k)$，而不是退化成「随便多拒绝 $k$ 个」？</p>
<details><summary>展开答案</summary>
<div>
<p>因为 FWER 步骤已经保证：在全局原假设下，错误拒绝数 $V_0$ 超过 0 的概率不超过 $\alpha$；增广步骤只在 $V_0=0$ 时最多增加 $k$ 个拒绝，所以总错误拒绝数最多为 $k$。若 FWER 步骤已经出现错误拒绝，增广不会让 $V$ 超过「原有错误数 + $k$」，而原有错误数的超出概率已由 FWER 控制。形式化地，$P(V>k)\le P(V_0>0)\le\alpha$。增广不是无条件多拒绝 $k$ 个，而是在「FWER 步骤没有错误拒绝」的前提下多拒绝 $k$ 个，因此 $k$ 是允许的错误发现数，不是额外的无保证拒绝。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.5　无限族与卡方阈值</div>
<p>为什么 $\{H_b:b'\beta=0,\ b\in\mathbb{R}^m\}$ 是无限族？若对每个 $b$ 分别做 $\alpha=0.05$ 的检验，为什么「至少一个假阳性」的概率是 1？正确的全局检验是什么？</p>
<details><summary>展开答案</summary>
<div>
<p>因为 $b$ 取遍 $\mathbb{R}^m$，每个 $b$ 给出一个线性组合 $b'\beta$，不可数无限。对每个 $b$ 分别检验，相当于在不可数无限个假设上做 $\alpha=0.05$ 的检验；只要真实 $\beta\ne0$，总存在某个 $b$ 使 $b'\beta$ 落在拒绝方向；即使 $\beta=0$，由于 $b$ 无限，至少一个假阳性的概率也会趋近 1（严格说，对连续统的逐个检验需要更精细的定义，但直觉是「检验次数无限，错误率无法控制」）。正确的做法是检验全局 $H_0:\beta=0$，用似然比/$F$ 统计量，其在 $H_0$ 下服从卡方/$F$ 分布；这个检验同时覆盖所有 $b'\beta=0$，控制整个无限族的 FWER。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.6　4×99 的相关结构</div>
<p>在 7.7.3 节的设计中：（a）为什么同一基因四个差值估计的相关是 0.5？（b）为什么不同基因、不同组的差值估计相关是 $\rho/2$？（c）如果忽略 0.5，直接用 396 个独立检验的 Bonferroni，会太保守还是太激进？</p>
<details><summary>展开答案</summary>
<div>
<p>（a）四个差值 $\tau_{ig}-\tau_{iW}$ 共享同一个 $\tau_{iW}$ 的估计；在平衡设计、独立正态误差下，共同项的方差占总方差的一半，相关系数为 0.5。（b）不同基因、不同组的差值唯一的相依性来自 $\tau_{iW}$ 与 $\tau_{jW}$ 的估计相关 $\rho$；两个差值各含一半的共同项，相关为 $\rho/2$。（c）忽略 0.5、按 396 个独立检验做 Bonferroni，阈值 $\alpha/396$ 比「先 4 组 Bonferroni 再组内 99」的阈值更严；由于同一基因四个检验正相关，独立 Bonferroni 会过度保守，损失功效。书里的分层策略正是利用「组内 4 个检验相关、组间近似独立」的结构。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.7　固定效应与随机效应</div>
<p>7.5.2 节说：发现差异基因时把受试者与样品当固定效应，训练分类算法时把它们当随机效应。为什么同一批数据要换两种处理？各自的目标量是什么？</p>
<details><summary>展开答案</summary>
<div>
<p>发现差异基因时，目标是检验组效应 $\tau_{ig}$，把受试者与样品当固定效应可以无偏地剔除它们的估计，减少残差方差，使组间差异更容易显现；检验是以受试者与样品为条件的，因此也无条件控制错误率。训练分类算法时，目标是估计算法的敏感性与特异性，它们取决于组内受试者之间、以及受试者内样品之间的表达变异；只有把受试者与样品当随机效应，才能估计这些方差分量，进而计算验证试验的样本量与算法性能。两种处理对应两个不同的目标量：前者是「在当前这批小鼠/样品上，组效应是否显著」，后者是「在更广泛的患者/样品总体上，算法表现如何」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.8　置换检验的陷阱</div>
<p>在比较两组基因平均表达水平时，对原始数据在组间置换，什么条件下才能生成正确的零分布？书里为什么更倾向建模？</p>
<details><summary>展开答案</summary>
<div>
<p>需要「一组基因的平均表达水平相等」自动蕴含「这组基因表达水平的联合分布相等」，包括方差、协方差与更高阶累积量相等。也就是说，零假设必须约束整个联合分布，而不仅是均值；否则组标签不可交换，置换分布不是零分布。书里认为，除非能在生物学依据上作出这种假定，否则建模途径更稳妥：模型 (7.4) 显式地分解受试者、样品、探针与误差，允许用多元正态或残差重抽样处理联合分布，而不依赖「均值相等 ⇒ 联合分布相等」这种强假定。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.9　表 7.1 的解读</div>
<p>（a）为什么 C vs W 在所有方法下都是 99？（b）为什么 B vs W 在 $k=5$ 时对方法最敏感？（c）Holm 与 $k=0$ 的重抽样结果几乎相同，这说明什么？</p>
<details><summary>展开答案</summary>
<div>
<p>（a）C 组的 99 个基因都有强差异，效应远超阈值，所有方法都拒绝，出现天花板效应。（b）B 组的真实差异基因最少、效应最弱，拒绝数落在阈值边缘；允许 $k=5$ 时，增广或重抽样是否把边缘基因捞回来，对总数影响最大，所以 B vs W 的 18/27/23/48 差异最明显。（c）在 $k=0$ 时，Holm 与重抽样都控制 FWER，且都接近「真实差异基因数」；两者结果几乎相同（94/17/99/92 vs 94/18/99/92），说明在这个数据集中，正态假定与重抽样近似的差异不大，主要结论对误差分布不敏感。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.10　设计选择</div>
<p>某微阵列实验每组 4 只小鼠、每鼠 4 个样品、每样品 2 次重复。方差分量占比为小鼠 0.4、样品 0.3、误差 0.3。若只能把总实验规模扩大一倍，你会优先增加小鼠数、样品数还是重复数？用组均值方差公式说明。</p>
<details><summary>展开答案</summary>
<div>
<p>组均值方差为 $\sigma_M^2/(2n_M)+\sigma_S^2/(2n_Mn_S)+\sigma_\varepsilon^2/(2n_Mn_Sn_R)$。当前 $n_M=4,n_S=4,n_R=2$：三项为 $0.4/8=0.05$、$0.3/32=0.009375$、$0.3/64=0.0046875$，合计 $0.06406$，差值标准误 $\sqrt{2\times0.06406}=0.358$。把小鼠数从 4 增到 8，三项变为 $0.025$、$0.0046875$、$0.00234375$，合计 $0.03203$，差值标准误 $0.253$，降约 29%；把样品数从 4 增到 8，合计 $0.05703$，差值标准误 $0.338$，降约 6%；把重复数从 2 增到 4，合计 $0.06172$，差值标准误 $0.351$，降约 2%。所以优先增加小鼠数；生物学重复不能由技术重复替代。若小鼠数已经很大、样品方差占比高，再考虑增加样品数。</p>
</div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 生物标志物 | biomarker | 被客观测量与评价的特征，用作生物学过程或治疗应答的指标 |
| DNA 微阵列 | DNA microarray | 在芯片上排列 DNA 点样点，测量核酸相对丰度 |
| 复合生物标志物 / 基因标签 | composite biomarker / gene signature | 多个生物标志物的组合，用于分类或预测 |
| 生物标志物阳性 / 阴性 | biomarker positive / negative ($G^+$ / $G^-$) | 按预测算法分出的两组 |
| 应答者 / 非应答者 | responder / non-responder ($R^+$ / $R^-$) | 按临床结局分出的两组 |
| 敏感性 | sensitivity | 已知应答者时判为 $G^+$ 的概率 |
| 特异性 | specificity | 已知非应答者时判为 $G^-$ 的概率 |
| 协同开发 | co-development | 药物与预测器械同步开发、联合审批 |
| 器械与放射健康中心 | CDRH | FDA 监管医疗器械的部门 |
| 药品评价与研究中心 | CDER | FDA 监管药品的部门 |
| 自愿性基因组数据提交 | VGDS | FDA 2005 年的自愿提交机制 |
| 族错误率 | FWER | 至少一个错误拒绝的概率 |
| 广义族错误率 | gFWER | 错误拒绝数超过 $k$ 的概率 |
| 错误发现率 | FDR | 错误发现比例 $V/R$ 的期望 |
| 微阵列显著性分析 | SAM | Tusher 等的方法，控制全局零假设下的 $E(V)/R$ |
| 超出概率 | exceedance probability | 错误量超过规格的相对频数 |
| 增广途径 | augmentation | 控制 FWER 后额外拒绝 $k$ 个最极端假设 |
| 广义划分原则 | generalized partitioning principle | Xu–Hsu 的 gFWER 控制框架 |
| 马尔可夫不等式 | Markov's inequality | 用期望给出尾概率上界 |
| 条件 / 无条件错误率 | conditional / unconditional error rate | 是否以实际拒绝数为条件 |
| 因子分析技术 | factor analytic technique | 用潜变量建模检验统计量的相关 |
| 区组 | block | 受混杂因素同等影响的一组实验条件 |
| 随机化 | randomization | 随机分配样品位置与处理顺序 |
| 外部参考样品 | external reference sample | 跨平台、同质的对照样品 |
| 分位数归一化 | quantile normalization | 使各阵列强度分布一致 |
| 探针 | probe | 芯片上代表基因某片段的 DNA 序列 |
| 技术重复 | technical replicate | 同一样品的多次测量 |
| 边际模型 | marginal model | 只指定每个基因的边际分布，不指定基因间联合分布 |
| 固定效应 / 随机效应 | fixed / random effects | 效应被视为常数还是来自分布的随机变量 |
| 经验贝叶斯 | empirical Bayes | 用全基因组信息构造先验并估计后验 |
| 收缩 | shrinkage | 把逐基因方差估计向先验值拉 |
| 残差重抽样 | residual resampling | 对模型残差向量有放回抽样 |
| 平台变更 | platform change | 训练平台与验证平台不同带来的系统漂移 |
| 在硅芯片上 / 计算机中 | in silico | 书里误写为 in silica |

## 易错点

- **把预后标志物当预测标志物。** MammaPrint 预测复发，不预测某个药的应答；药物基因组学要的是后者。概念混了，验证试验的终点和人群都会设计错。
- **把第一阶段和第二阶段合并。** 用同一批数据选基因、训练算法、估计敏感性/特异性，再声称验证通过，是选择偏差的重复计算。第二阶段必须独立、算法必须冻结。
- **把表 7.1 的 $m$ 当成基因数。** 表 7.1 第一列的 $m$ 是允许的错误发现数 $k$；基因数是 99。书里在增广、gFWER、R 步骤 4 都用 $m$ 表示这个 $k$，读的时候必须逐处判断。
- **把图 7.1 当成 $1-(1-\alpha)^m$。** 原书曲线在 $m=10$ 处约 0.954，而 $1-0.95^{10}=0.401$；曲线对应的是更大的复合生物标志物族。直接用独立公式会严重低估亚组多重性。
- **忽略同一基因四个差值的 0.5 相关。** 四个差值共享 W 组均值；按独立处理会改变联合错误率。Dunnett 或多元正态程序就是为这个相关结构设计的。
- **对 396 个检验直接做 Bonferroni。** 书里的策略是先 4 组 Bonferroni、再组内 99 个 gFWER；直接 396 个 Bonferroni 更保守，损失功效。分层策略利用了组内相关、组间近似独立的结构。
- **把 SAM 的 $E(V)/R$ 当成一般 FDR。** SAM 的目标是全局零假设下的 $E(V)/R$，不是任意配置下的 $E(V/R)$。读软件输出时要看它的零假设配置。
- **置换原始数据不检查可交换性。** 均值相等不蕴含联合分布相等；方差、协方差、高阶累积量不同的时候，置换分布不是零分布。
- **发现差异时用随机效应、训练分类时用固定效应。** 两者的目标量不同：前者是条件于当前小鼠/样品的组效应检验，后者是估计总体变异以计算敏感性/特异性。用反了，要么损失功效，要么估不出方差分量。
- **忽略平台变更与参考样品换批。** 训练与验证用不同的参考样品、不同的探针布局，算法可能无法迁移；外部参考样品必须跨阶段同质、同批、同处理。
- **把 2010 年的监管陈述当成现行规定。** CDER/CDRH 联合审批、VGDS 都是历史背景；当前路径要查最新指南。
- **把马尔可夫上界当成实际错误率。** $|I|\alpha/(k+1)$ 是分布无关的保证，通常偏松；实际错误率取决于联合分布。

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---|---|---|---|
| 1 | 7.5 节，印刷页 250 | 把「in silico」（在硅芯片上/计算机中）写成「in silica」（二氧化硅） | 拉丁语拼写错误；本讲按 in silico 理解，并在术语表标注 |
| 2 | 7.6 节，模型 (7.4)，印刷页 255 | 受试者指标写成 $m=1,\ldots,n_{k(g)}$，与基因数 $m$ 冲突 | 记号冲突；本讲把受试者指标改为 $k$，基因数保留 $m$ |
| 3 | 7.4.1、7.8.2、表 7.1，印刷页 246、262、263 | 用 $m$ 同时表示「允许的错误发现数」和「基因数」；增广途径说「接下来的 $m$ 个」，R 步骤 4 说「$m=5$」，表 7.1 列名也是 $m$ | 记号冲突；本讲把允许错误数一律记为 $k$，表 7.1 列名改为「允许错误数 $k$」 |
| 4 | 图 7.1，印刷页 249 | 横轴是生物标志物个数 $m$，但正文没有说明复合生物标志物族的计数规则；曲线在 $m=10$ 处约 0.954，远高于 $1-(1-\alpha)^{10}=0.401$，最接近 $1-(1-\alpha)^{m(m+1)/2}=0.940$ | 口径未说明，不是数值错误；本讲按 PDF 矢量路径读取曲线，并在图 7.1 交互演示中并列三种计数模型 |
| 5 | 表 7.1，印刷页 262 | 行序为 Holm($k=0$)、Markov($k=5$)、Augmentation($k=5$)、Resampling($k=0$)、Resampling($k=5$)，$k=0$ 的重抽样行插在 $k=5$ 行之后；列名 $m$ 与基因数冲突 | 排版/记号问题；本讲保留原值，按方法重排为「$k=0$ 的 Holm/Resampling，$k=5$ 的 Markov/Augmentation/Resampling」并改列名 |
| 6 | 7.4.1 节，印刷页 245 | 「更切合实际的原假设」写成 $H_i:\theta_i\le\delta$ 且 $H_i:\theta_i\ge-\delta$，两条不等式分开写，容易被误读为两个单侧原假设 | 记号简写；本讲明确解释为区间原假设 $|\theta_i|\le\delta$ |
| 7 | 7.4.1 节，印刷页 245–246 | 说 SAM「控制 $E(V)/R$，在所有原假设皆为真的配置下」；这与通常 FDR 的定义不同，但行文容易让读者把 SAM 当成一般 FDR 方法 | 概念澄清，不是错误；本讲在正文与易错点中明确区分 |

## 复习清单

- [ ] 我能用一句话说清 DNA 微阵列测什么，以及它为什么带来多重性问题。
- [ ] 我能区分预后标志物与预测标志物，并各举一个例子。
- [ ] 我能说出药物基因组学协同开发的两个组成部分，以及为什么需要 CDER 与 CDRH 联合审批。
- [ ] 我能描述两阶段开发：第一阶段识别 $G^+$、估计敏感性/特异性；第二阶段独立验证。
- [ ] 我能解释为什么第一阶段的数据不能同时充当第二阶段的验证证据。
- [ ] 我能写出 (7.1)、(7.2)、(7.3)，并说明 (7.2) 与 (7.3) 的区别。
- [ ] 我能解释为什么 (7.2) 更适合讨论跨研究的长期错误频率。
- [ ] 我能定义 FWER、gFWER、FDR，并说出 SAM 的 $E(V)/R$ 与 FDR 的差别。
- [ ] 我能从马尔可夫不等式推出 gFWER 阈值 $\alpha(k+1)/|I|$。
- [ ] 我能解释增广途径为什么控制 $P(V>k)$。
- [ ] 我能说明广义划分原则与原始划分原则的关系。
- [ ] 我能解释为什么 $\{b'\beta=0,b\in\mathbb{R}^m\}$ 是无限族，以及卡方全局检验如何控制它。
- [ ] 我能读懂图 7.1 的曲线，并说明它不是 $1-(1-\alpha)^m$。
- [ ] 我能列出微阵列表达水平的五个变异来源。
- [ ] 我能解释固定效应与随机效应在「发现差异」与「训练分类」中的不同角色。
- [ ] 我能说明区组、随机化、平衡分配各自控制什么。
- [ ] 我能解释置换检验需要什么可交换性假定，以及为什么作者更倾向建模。
- [ ] 我能写出模型 (7.4)，并说明每个下标与方差分量的含义。
- [ ] 我能对比 (7.4)、(7.5)、(7.6)–(7.7) 的方差结构与可估计性。
- [ ] 我能写出经验贝叶斯收缩公式，并解释它为什么能稳定多重检验。
- [ ] 我能复述概念验证实验的设计数字：5 组、4 鼠、4 样品、16 UMRS、96 样品、8 阵列、99 基因。
- [ ] 我能解释 $4\times99$ 检验的分层策略：先 4 组 Bonferroni，再组内 99 个 gFWER。
- [ ] 我能解释同一基因四个差值相关 0.5、不同基因不同组相关 $\rho/2$ 的来源。
- [ ] 我能读懂表 7.1，并说明 C vs W 最多、B vs W 最少、$k=5$ 时重抽样最少保守。
- [ ] 我能复述 R 残差重抽样的四个步骤，以及「按向量重抽样」为什么重要。

> **全书完**：这是本教程的最后一讲。七章正文从监管问题、方法核心，走到剂量-反应、多终点、门控、自适应设计与微阵列；主线始终是同一个问题——**当一项试验要回答多个问题时，如何控制错误率、在什么假定下成立、代价是什么**。回到 [教程首页](index.html) 可以查看全书路线；若想重新走一遍方法链，从 [第 2 讲](02-methodology.html) 的闭检验与划分原则开始。
