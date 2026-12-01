# 第 1 章　为什么要开展 Ⅰ–Ⅱ 期试验？

> “传统观念让我们免去了思考这一苦差事，从而保护了我们。”
>
> —— John Kenneth Galbraith（美国经济学家）
>
> 这一讲是全书的地基。它先用传统 Ⅰ 期—Ⅱ 期—Ⅲ 期的三段式搭起对照，再用 CRM 说明“基于模型的剂量探索”长什么样，最后用 3+3、模拟比较、四格表、迟发结局、拓展队列、给药方案与患者异质性八个角度，拆开传统范式的一个共同问题：**它把疗效与毒性分开决策，因而在真正需要权衡的地方失去信息。**
>
> 本讲的数字与表格已回查英文 PDF（印刷 1–28，PDF 16–43）；原书没有受试者级数据，所有模拟与区间都按书中模型复算或照录，并在图注中区分“原书数据”“教学复算”与“教学构造”。

## 学习目标

读完这一讲，你应该能够：

1. 说出传统 Ⅰ、Ⅱ、Ⅲ 期各自的目标、常用设计与关键假设，并解释“Ⅰ 期只看毒性”隐含了什么样的疗效单调性假设；
2. 写出 CRM 的骨架、幂模型、似然、后验均值与选剂量规则，解释目标毒性概率 $\pi_T^*$ 为什么不是“越低越好”；
3. 说明 3+3 算法为什么是不完整的决策规则，至少举出三种表 1.1 没有规定的情形；
4. 说出 3+3 的两个共同缺陷：记忆短、样本量小，并能用表 1.2 的完整规则解释 3+3A 与 3+3B 的差别；
5. 读出表 1.3 的四个情景，说明 3+3、CRM、EffTox 在同一组真值下选择的剂量分布为什么不同；
6. 用表 1.4 计算独立 beta 后验区间，并解释为什么 18 例之后“MTD=30”几乎不携带可用信息；
7. 用表 1.5 说明“成功 = (有效且无毒)”为什么会把 (1,1) 与 (0,0)、(0,1) 错误地合并；
8. 说明从 Ⅰ 期转入 Ⅱ 期时，所选 MTD 为什么可能在 Ⅱ 期表现为毒性过强，以及无效性停止规则的作用；
9. 说出迟发结局、拓展队列、猜测给药方案、患者异质性四类操作/科学问题，以及它们各自对应的后续章节；
10. 区分原书观点、教学补充与教学复算，并能用 R 复算本讲的关键数字。

## 先修检查

这一讲是概念章，但下面这些工具会反复出现。哪一项不熟，先补哪一项；不要求先会 MCMC。

| 概念 | 一句话回顾 | 本讲哪里用到 |
|---|---|---|
| 二项分布与 beta 分布 | $n$ 次独立试验中事件发生 $x$ 次的概率；beta 是二项似然的共轭先验 | 表 1.4 的独立 beta 区间 |
| 贝叶斯定理 | 后验 $\propto$ 先验 $\times$ 似然；后验均值/可信区间概括不确定性 | CRM 后验、logistic 后验 |
| logistic 回归 | $\operatorname{logit}(p)=\alpha+\beta x$；$p=e^{\eta}/(1+e^{\eta})$ | 表 1.4 右栏、图 1.2 |
| Ⅰ 期剂量寻找 | DLT、MTD、队列、剂量递增/递减、目标毒性概率 | 全讲 |
| 3+3 与 CRM | 3+3 是固定决策规则；CRM 用模型后验选剂量 | 1.2、1.3.1、1.3.2 |
| R 基础 | 会写 `data.frame`、`qbeta`、`dnorm`、`dbinom`、`expand.grid` | `code/chapter-01.R` |

**补丁（3–5 行）**：若记不清 beta 后验，记住：先验 $\mathrm{Beta}(a,b)$ 加 $x/n$ 数据，后验是 $\mathrm{Beta}(a+x,b+n-x)$；95% 可信区间由 `qbeta(c(.025,.975), a+x, b+n-x)` 给出。若记不清 logistic，记住 logit 把概率映射到实数轴，$\alpha$ 是截距、$\beta$ 是斜率；$\beta>0$ 时剂量越高，毒性概率越高。

---

## 1.1 传统范式：三个阶段与一个隐含假定

### 1.1.1 Ⅰ 期、Ⅱ 期、Ⅲ 期各自做什么

作者把“最简单的传统范式”概括为三个阶段。这里的“传统”指的是过去几十年肿瘤学早期试验的主流做法，不是监管法规的逐字规定。

**Ⅰ 期**的目标是**基于毒性**确定一个“可接受地安全”的剂量。单药试验预先指定一组剂量 $d_1<d_2<\cdots<d_J$；两药联合则指定一组剂量对，可能是矩形网格，也可能是阶梯形集合（每前进一步只增加其中一个药）。有些试验把剂量看作连续统：单药是一个区间，联合是一个矩形区域。Ⅰ 期按**小型队列**开展，最常见的是 3 例，也有 2 例或 1 例。每一后续队列的剂量依据**既往队列的剂量–毒性数据**自适应地选；视方法而定，可能升、降或不变。最终选出的剂量常被称为**最大耐受剂量（maximum tolerated dose, MTD）**。

传统 Ⅰ 期设计**不在剂量探索算法中使用疗效**，但通常把疗效作为次要结局记录。有些试验还会在选定的 MTD 上治疗一个“拓展队列”，以得到该剂量下毒性概率更可靠的估计。作者对这个常见做法提出了严厉批评，1.3.6 节展开。

Ⅰ 期起源于细胞毒性化疗的评价。它的潜在动机是一个假定：**随着剂量增加，毒性与疗效的概率都必然增大**。后一个假定只是隐含的，因为传统 Ⅰ 期不用疗效做决策。于是，“只看毒性选 MTD”实际上依赖一个没有写进方案的疗效单调性假设。这个逻辑缺陷的后果，是本讲后半部分的主线。

**Ⅱ 期**在 Ⅰ 期确定 MTD 之后评价疗效。多数 Ⅱ 期设计基于一个**二元疗效指标**，次要目标是估计药代动力学、药效动力学等结局。只用早期疗效来评价 Ⅱ 期治疗，作者列出三个理由：

1. 若达到疗效事件，患者获得长期获益（例如延长生存）的概率增大；
2. 在早期评价中，坐等长期事件往往不切实际；
3. 既然 Ⅰ 期已经确定了 MTD，安全性就不再是主要顾虑。

第三个理由有严重缺陷：**“MTD 是安全的”是一个未经检验的假定，而不是事实**。若 Ⅰ 期样本很小，MTD 的毒性概率估计本身可能很不可靠；在 Ⅱ 期继续治疗更多患者，很可能观察到与“MTD 安全”相矛盾的毒性。1.3.3 节用一个 Simon 设计的算例说明这一点。

在肿瘤学中，多数 Ⅱ 期试验是**单组**的，不与标准治疗随机对照。最常用的是 Simon 两阶段设计：第一阶段后设提前停止规则；两个版本分别最小化期望样本量或最大样本量，均受给定的 Ⅰ、Ⅱ 类错误约束。给定零假设/备择假设下的应答概率与两类错误，设计可迅速算出两阶段的样本量与决策界值。更复杂的 Ⅱ 期设计可以有多次期中决策、容纳延迟疗效、同时监测疗效与毒性。随机化 Ⅱ 期在肿瘤学之外更常见；在肿瘤学内部，尽管 Simon et al. (1985) 早就提出用随机化获得无偏比较，三十年后仍有争议。

**Ⅲ 期**是确证性试验：基于生存时间或其他长期结局，随机分组，用成组序贯检验判断治疗差异，控制总体假阳性概率 $\leq .05$，并对指定治疗效应给出通常为 .80 或 .90 的检验效能。Ⅲ 期往往规模大、持续多年、耗资数百万美元、涉及多中心与大量人员。本讲不展开 Ⅲ 期设计。

**Ⅱ–Ⅲ 期设计**把 Ⅱ 期筛选与 Ⅲ 期确证混进一个试验。它绝不是传统做法，但针对传统范式忽视的问题提供了实用方案。Ellenberg and Eisenberger (1985) 给出基本思想；Thall et al. (1988) 在二元结局下给出首个正式定义，把“选择”与“检验”结合在单一试验的相继阶段，控制总体 Ⅰ 类错误与**广义检验效能**——即先正确选出、再在最终比较中正确认定某一最佳治疗的概率。Schaid et al. (1990) 把它推广到事件时间结局，并控制两两比较的效能。此后文献很多，综述见 Thall (2008)、Parmar et al. (2008)、Korn et al. (2012)。

### 1.1.2 本书为什么以肿瘤学为主

作者坦言：他们早期临床试验的经验大多来自肿瘤学，所以全书的概念呈现、术语、示例、模型与算法都偏癌症试验。癌症治疗的主要手段包括化疗、放疗、手术、干细胞移植与免疫治疗，每种手段都有自身形式的疗效与毒性。书中也会给出肿瘤学之外的应用：急性缺血性卒中的快速救治（第 13 章）、呼吸窘迫综合征早产儿的镇静剂剂量（第 14 章）。

### 1.1.3 “Ⅰ–Ⅱ 期”不是把两期拼在一起

作者把本书讨论的一族设计称为“Ⅰ–Ⅱ 期”，因为它们**结合了传统 Ⅰ 期与传统 Ⅱ 期的要素**。结构取决于临床情境、科学目标、伦理与实际约束。作者给出两个动机：

- **优化**：传统设计在优化新药或新治疗方案方面做得很差。一个有前景的药，若在早期被给予无效、不安全或“安全有效但次优”的剂量/方案，很可能在后期大规模试验中被否定；这种假阴性浪费多年研发，也让患者错失治疗进展。这个问题的严重程度无法量化，但在早期可靠优化的重要性“本应一目了然”。
- **尽早止损**：有些药在人身上根本不存在既安全又有效的剂量–方案组合。临床前结果带来的乐观，未必能转化为人身上的临床进展。越早可靠地查明这一点，越能避免开展注定徒劳的后续试验。

作者写作本书的主要动机，是教从业者识别并应对这些普遍问题；目标是描述最前沿的早期设计，让它们成为临床前研发与大规模确证性试验之间的**桥梁**，也成为**防护屏障**。

<div class="box key">
<div class="box-title">作者观点与教学补充</div>
<p><strong>作者观点：</strong>传统范式在逻辑、科学与伦理上都有缺陷；“只看毒性”的 Ⅰ 期设计依赖一个未明说的疗效单调性假设；把 Ⅰ、Ⅱ 期合并，能同时利用两类信息，减少假阴性与不必要暴露。</p>
<p><strong>教学补充：</strong>“Ⅰ–Ⅱ 期”不是时间上把两个试验首尾相接，而是让**同一个序贯决策规则**同时消费 $Y_E$ 与 $Y_T$。判断一个设计是否真的属于 Ⅰ–Ⅱ 期，不要看它有没有“Ⅰ 期”“Ⅱ 期”两个阶段，而要看下一队列的剂量/方案决策是否使用了疗效信息。</p>
</div>

## 1.2 持续重评估法（CRM）：一个可复算的 Ⅰ 期对照

### 1.2.1 模型、骨架与后验

**持续重评估法（continual reassessment method, CRM）**由 O’Quigley et al. (1990) 提出，是基于模型的序贯自适应 Ⅰ 期剂量探索设计。它**只用毒性，不用疗效**，所以本身不是 Ⅰ–Ⅱ 期设计；把它放在这里，是因为它提供了“基于模型的剂量探索”这一对照，也暴露了“只看毒性”的隐含假设。

设 $d_1<d_2<\cdots<d_J$ 是预先指定的 $J$ 个剂量，$p_1<p_2<\cdots<p_J$ 是预先固定的毒性概率，称为 CRM 的**骨架（skeleton）**。令 $Y_T$ 为毒性指示，定义

$$
\pi_T(d_j,\alpha)=\Pr(Y_T=1\mid d_j,\alpha),\qquad j=1,\ldots,J,
$$

其中 $\alpha$ 是模型参数。CRM 最常用的工作模型是**单参数幂模型**：

$$
\pi_T(d_j,\alpha)=p_j^{\exp(\alpha)},\qquad j=1,\ldots,J. \tag{1.1}
$$

幂模型把骨架 $p_j$ 通过 $\exp(\alpha)$ 次幂“拉伸/压缩”：$\alpha=0$ 时回到骨架；$\alpha>0$ 时每个剂量的毒性概率都高于骨架；$\alpha<0$ 时都低于骨架。这样，一个参数就能在保持剂量间相对次序的同时，整体移动剂量–毒性曲线。书中也提到 Goodman et al. (1995) 的单参数 logistic 模型，以及其他工作模型。

设在试验的某个期中时点，剂量水平 $j$ 上有 $n_j$ 例患者接受治疗，其中 $m_j$ 例出现毒性，$j=1,\ldots,J$，总样本量 $n=\sum_{j=1}^J n_j$。似然为

$$
L_n=\prod_{j=1}^{J}\left\{p_j^{\exp(\alpha)}\right\}^{m_j}
\left\{1-p_j^{\exp(\alpha)}\right\}^{n_j-m_j}.
$$

记前 $n$ 例患者的数据为 $\mathcal D_n=\{(d_{[1]},Y_1),\ldots,(d_{[n]},Y_n)\}$，其中 $d_{[i]}$ 是第 $i$ 例接受的剂量，$Y_i=\mathrm{I}(\text{Toxicity})$。由贝叶斯定理，剂量 $d_j$ 的毒性概率可用后验均值估计：

$$
\hat\pi_{T,n}(d_j,\alpha)
=\mathrm{E}\{\pi_T(d_j,\alpha)\mid\mathcal D_n\}
=\frac{\int p_j^{\exp(\alpha)}L_n f(\alpha)\,d\alpha}
{\int L_n f(\alpha)\,d\alpha},
$$

其中 $f(\cdot)$ 是 $\alpha$ 的先验。另一种做法是用后验均值 $\hat\alpha_n=\mathrm{E}(\alpha\mid\mathcal D_n)$ 作为代入估计，计算近似值 $\pi_T(d_j,\hat\alpha_n)$。通常取正态先验 $\alpha\sim N(0,\sigma_\alpha^2)$，超参数 $\sigma_\alpha^2$ 固定为接近 2 的值：

$$
f(\alpha)=\frac{1}{\sqrt{2\pi}\,\sigma_\alpha}
\exp\left(-\frac{\alpha^2}{2\sigma_\alpha^2}\right).
$$

### 1.2.2 决策规则与安全规则

设 $\pi_T^*$ 是医生指定的**目标毒性概率**，$N$ 是最大样本量。CRM 的流程可以写成三步：

1. 第一队列在最低剂量 $d_1$ 接受治疗，或在医生指定的更高起始剂量接受治疗。
2. 用当前累积数据 $\mathcal D_n$ 计算每个剂量的后验均值毒性概率 $\hat\pi_{T,n}(d_j,\alpha)$；下一队列进入**后验均值最接近 $\pi_T^*$ 的剂量**：
$$
j_n^*=\arg\min_{j=1,\ldots,J}\left|\hat\pi_{T,n}(d_j,\alpha)-\pi_T^*\right|.
$$
3. 达到最大样本量 $N$ 后，把后验均值毒性概率最接近 $\pi_T^*$ 的剂量选为 MTD。

实践中常加两条安全规则：

- **不跳级**：递增时不得跳过尚未试用的剂量（Goodman et al., 1995 建议；最初的 CRM 允许跳级）。
- **最低剂量过毒则停止**：若 $\Pr(\pi_T(d_1,\alpha)>\pi_T^*\mid\mathcal D_n)>p_U$，停止试验；典型 $p_U=.80,.85,.90$ 或 .95。

<div class="box">
<div class="box-title">为什么目标不是“毒性越低越好”？</div>
<p>一个自然的疑问：既然 $\pi_T^*=.30$ 意味着 30% 的毒性，为什么不干脆不治疗，让毒性概率为 0？答案是：CRM 和任何“只看毒性”的 Ⅰ 期方法都依赖一个隐含假设——存在某个疗效结局 $Y_E$，使 $\pi_E(d)=\Pr(Y_E=1\mid d)$ 随 $d$ 增大。若疗效不能早期观察到，就用更长期的结局（如 PFS 时间）来刻画，隐含假设变成“平均 PFS 随剂量增加”。在细胞毒性药物背景下，这个假设通常合理；若疗效曲线出现平台（更高剂量不再改善疗效，而毒性继续上升），那么“只看毒性”的剂量探索就失去意义。这个平台情形会在第 7、9 章讨论。</p>
</div>

### 1.2.3 CRM 的局限与推广

CRM 的行为高度依赖骨架 $(p_1,\ldots,p_J)$ 的数值，而骨架必须预先固定。某些骨架会让 CRM 的行为出现病态（Cheung, 2005）。作者列出若干推广：

| 推广 | 解决什么问题 | 关键想法 |
|---|---|---|
| TITE-CRM（Cheung and Chappell, 2000） | 毒性不能立即观察到，必须在一个时间窗口内定义“发生/未发生” | 用右删失的毒性发生时间数据，按随访时间加权 |
| Braun (2002) | 双变量竞争结局 | 对两个竞争事件联合建模 |
| Liu et al. (2013) | 迟发性毒性 | 贝叶斯数据增广，改进 TITE-CRM 的处理 |
| TTB（Bekele and Thall, 2004） | 多种定性不同的毒性、各严重度 | 专家给各等级权重，定义总毒性负荷，选后验均值 TTB 最接近目标者 |
| Van Meter et al. (2011) | 有序毒性 | 把 CRM 推广到有序毒性结局 |
| BMA-CRM（Yin and Yuan, 2009b） | 单一骨架可能病态 | 设定多个可能骨架，用数据计算平均模型，再做剂量决策 |
| Pan et al. (2014) | 有序毒性 + 骨架不确定性 | 把 BMA-CRM 推广到有序毒性 |

这些推广的共同点：**仍然只用毒性做自适应决策**（TTB 也是毒性负荷），因此仍然依赖疗效随剂量改善的隐含假设。TITE-CRM 只是把“等待毒性评价”这个操作问题形式化，不改变“只看毒性”的本质。

## 1.3 传统剂量探索方法的问题

> “常识并不那么寻常。”
>
> —— Voltaire

### 1.3.1 3+3 算法：规则、歧义与短记忆

#### 表 1.1：一个常见的 3+3 方案模板

原书 Table 1.1 是许多 Ⅰ 期方案里直接复制粘贴的“通用模板”。它的形式非常直观，但并不完整。

<div class="table-wrap">
<table class="compact">
<thead><tr><th style="width:32%">给定剂量水平下出现 DLT 的患者例数</th><th>递增决策规则</th></tr></thead>
<tbody>
<tr><td>0/3</td><td>在下一剂量水平纳入 3 例患者。</td></tr>
<tr><td>1/3</td><td>在本剂量水平至少再纳入 3 例患者。<br>• 若这 3 例中有 0 例发生 DLT，则进入下一剂量水平。<br>• 若该组中有 ≥1 例发生 DLT，则该剂量超过 MTD，剂量递增停止。若上一较低剂量水平此前只治疗过 3 例患者，则在该水平再治疗 3 例。</td></tr>
<tr><td>≥2</td><td>剂量递增停止。该剂量水平被宣布为“最大给药剂量”（已给予的最高剂量）。若上一较低剂量水平此前只治疗过 3 例患者，则在该水平再治疗 3 例。</td></tr>
<tr><td colspan="2"><strong>MTD 定义：</strong>在 6 例可评价患者中 DLT 不超过 1 例的最高剂量。在把某剂量宣布为 MTD 之前应治疗 6 例患者。</td></tr>
</tbody>
</table>
</div>

**表 1.1 至少有三处不完整。** 作者用三个例子说明：

1. **MTD 可能不存在，而算法没有说该怎么办。** 若在最低剂量见到 2/3 例 DLT，或在最高剂量观察到 0/3 例 DLT，按上述定义就找不到 MTD；算法没有规定结论。
2. **“≥2”没有规定分母。** 2/3、2/6、2/9 例 DLT 的含义完全不同：2/3 是三人中两例毒性，2/6 是六人中两例，2/9 是九人中两例。左栏只写“≥2”，执行者必须自己解释。
3. **缺少停止规则。** 设想剂量 1 为 0/3，剂量 2 为 0/3，剂量 3 为 1/3 + 1/3（累计 2/6），于是降到剂量 2，再治疗 3 例并观察 0/3，剂量 2 累计 0/6。此时应该在剂量 2 再治疗 3 例，还是停止并宣布剂量 2 为 MTD？算法没有规定。若再治疗 3 例，剂量 2 可能是 9 例中有 0、1、2、3 例 DLT；对这四种可能分别该怎么做，算法也没有规定。

由于规则不够具体，实际试验中“给每位新患者或每个新队列用哪种剂量”常常必须由医生或研究护士主观决定。作者对此的批评很尖锐：**把医疗实践与临床试验的实施混为一谈**。临床试验是科学实验；以因人而异的主观方式做剂量决策，“并不是临床试验，也不利于患者”。基于理性与伦理标准、使试验中患者与未来患者获益最大化的最优序贯决策，往往并非直觉上显而易见。

#### 表 1.2：两种“完整规定”的 3+3 算法

为了能写程序模拟，作者在 Table 1.2 里给出了两种常用 3+3 算法的完整规定。两者都允许第一队列在高于最低剂量的水平开始。完整规定仍然保留两个严重缺陷：

- **记忆短**：作决策时没有利用既往接受治疗患者的全部可用数据；
- **样本量非常小**：结果极不可靠。

<div class="table-wrap">
<table class="compact">
<thead><tr><th style="width:34%">毒性例数/患者例数</th><th>决策</th></tr></thead>
<tbody>
<tr><td>0/3</td><td>若通用规则 1 允许则递增一个水平，否则在当前水平再治疗 3 例。</td></tr>
<tr><td>0/3 + [0/3 或 1/3]<sup>†</sup></td><td>停止，将当前水平选为 MTD。</td></tr>
<tr><td>0/3 + 2/3<sup>†</sup></td><td>3+3A：停止，将低一级水平选为 MTD；3+3B：停止，将当前水平选为 MTD。</td></tr>
<tr><td>0/3 + 3/3<sup>†</sup></td><td>停止，将低一级水平选为 MTD。</td></tr>
<tr><td>1/3</td><td>在当前水平再治疗 3 例。</td></tr>
<tr><td>1/3 + 1/3</td><td>3+3A：停止，将低一级水平选为 MTD；3+3B：停止，将当前水平选为 MTD。</td></tr>
<tr><td>2/3 或 3/3</td><td>降一个水平。</td></tr>
<tr><td>1/3 + 0/3</td><td>若通用规则 1 允许则递增一个水平，否则将当前水平选为 MTD。</td></tr>
<tr><td>1/3 + [2/3 或 3/3]</td><td>停止，将低一级水平选为 MTD。</td></tr>
</tbody>
</table>
</div>

<p class="muted" style="font-size:.82rem">† 指已从较高水平剂量下调后又回到该水平。通用规则：① 从一个水平下调后，绝不再递增回该水平；② 若决策是下调或选低一级，但当前已是最低水平，则停止且不选任何水平；③ 若决策是递增到高于最高水平，则停止且不选任何水平；④ 若决策是停止并选低一级，但低一级治疗过的患者不超过 3 例，则在该低一级水平再治疗 3 例。</p>

**表 1.2 的 3+3A 与 3+3B 只差几处“选当前还是选低一级”**：例如累计 2/6 时，A 选低一级，B 选当前。同一条数据，两个“完整规定”的 3+3 算法会给出不同 MTD。这不是细枝末节；它说明所谓“3+3”并不是一个统一的统计方法，而是一族带有任意选择的规则。

```html
<div class="viz" data-viz id="viz-01-sim33">
  <div class="viz-head">
    <p class="viz-title">图 1.1　3+3 算法的一次试验：规则、路径与结局</p>
    <p class="viz-sub">按原书 Table 1.2 的 3+3A/3+3B 规则逐步模拟；真实毒性概率取原书 Table 1.3 的四个情景。起始剂量为 d1。这是教学模拟，不是原书数据；书中 10,000 次模拟的起始剂量与实现细节未公开，百分比不会逐格一致。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v1-scen">真值情景</label><select id="v1-scen"><option value="1">情景 1：E 在 d3→d4 跳升</option><option value="2">情景 2：E 在 d1→d2 跳升</option><option value="3">情景 3：高剂量 E 很高、T 都可接受</option><option value="4">情景 4：药物基本无效、T 明显</option></select></div>
      <div class="ctl"><label for="v1-var">算法</label><select id="v1-var"><option value="A">3+3A</option><option value="B">3+3B</option></select></div>
      <div class="ctl"><label>&nbsp;</label><button id="v1-run" class="btn primary">重新模拟</button></div>
      <div class="ctl"><label>&nbsp;</label><button id="v1-many" class="btn">跑 1000 次</button></div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v1-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v1-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>该队列 0/3 DLT</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>1/3 DLT</span>
      <span class="item"><span class="swatch" style="background:var(--danger)"></span>2/3 或 3/3 DLT</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>剂量路径</span>
    </div>
  </div>
</div>
<script>
(function () {
  function mulberry32(a) {
    return function () {
      a |= 0; a = a + 0x6D2B79F5 | 0;
      var t = Math.imul(a ^ a >>> 15, 1 | a);
      t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t;
      return ((t ^ t >>> 14) >>> 0) / 4294967296;
    };
  }
  var SCEN = {
    1: { E: [.05, .10, .30, .55, .60], T: [.10, .20, .35, .40, .60] },
    2: { E: [.30, .60, .65, .70, .75], T: [.20, .25, .45, .60, .70] },
    3: { E: [.05, .10, .30, .50, .70], T: [.05, .10, .20, .30, .35] },
    4: { E: [.01, .02, .04, .06, .07], T: [.12, .15, .30, .50, .55] }
  };
  function simulate(p, variant, rng) {
    var J = p.length, level = 0, n = [], y = [], deesc = [], total = 0, path = [], decisions = [];
    for (var j = 0; j < J; j++) { n.push(0); y.push(0); deesc.push(false); }
    while (true) {
      var k = 3, dlt = 0;
      for (var i = 0; i < k; i++) if (rng() < p[level]) dlt++;
      n[level] += k; y[level] += dlt; total += k;
      path.push({ level: level, dlt: dlt });
      var nn = n[level], xx = y[level], msg = "";
      if (nn === 3) {
        if (xx === 0) {
          if (level === J - 1) { decisions.push("队列 " + path.length + "：d" + (level+1) + " 0/3，已在最高剂量 → 停止，不选"); return { path: path, decisions: decisions, sel: null, total: total }; }
          if (!deesc[level + 1]) { msg = "0/3 → 升到 d" + (level + 2); level++; decisions.push("队列 " + path.length + "：" + msg); continue; }
          msg = "0/3，但规则 1 禁止回到 d" + (level + 2) + " → 同水平再治 3 例"; decisions.push("队列 " + path.length + "：" + msg); continue;
        }
        if (xx === 1) { decisions.push("队列 " + path.length + "：d" + (level+1) + " 1/3 → 同水平再治 3 例"); continue; }
        if (level === 0) { decisions.push("队列 " + path.length + "：d1 2+/3 → 最低剂量过毒，停止，不选"); return { path: path, decisions: decisions, sel: null, total: total }; }
        deesc[level] = true; decisions.push("队列 " + path.length + "：d" + (level+1) + " " + xx + "/3 → 降到 d" + level); level--; continue;
      }
      if (nn >= 6) {
        if (xx <= 1) { decisions.push("队列 " + path.length + "：累计 " + xx + "/" + nn + " ≤1/6 → 选当前 d" + (level+1)); return { path: path, decisions: decisions, sel: level, total: total }; }
        if (xx === 2 && variant === "B") { decisions.push("队列 " + path.length + "：累计 2/6，3+3B → 选当前 d" + (level+1)); return { path: path, decisions: decisions, sel: level, total: total }; }
        if (level === 0) { decisions.push("队列 " + path.length + "：累计 " + xx + "/" + nn + " 在最低剂量，需降级 → 停止，不选"); return { path: path, decisions: decisions, sel: null, total: total }; }
        if (n[level - 1] <= 3) { deesc[level] = true; decisions.push("队列 " + path.length + "：累计 " + xx + "/" + nn + " → 降到 d" + level + "；低一级不足 3 例，补 3 例"); level--; continue; }
        decisions.push("队列 " + path.length + "：累计 " + xx + "/" + nn + " → 选低一级 d" + level); return { path: path, decisions: decisions, sel: level - 1, total: total };
      }
      decisions.push("队列 " + path.length + "：异常 n=" + nn + " → 再治 3 例");
    }
  }
  function init() {
    var host = document.getElementById("v1-fig");
    if (!host || !window.Phase12) return;
    var P = window.Phase12;
    var scen = document.getElementById("v1-scen");
    var vari = document.getElementById("v1-var");
    var runBtn = document.getElementById("v1-run");
    var manyBtn = document.getElementById("v1-many");
    var read = document.getElementById("v1-readout");
    var seed = 123456789;
    var baseMsg = "";

    function draw() {
      var res = simulate(SCEN[+scen.value].T, vari.value, mulberry32(seed));
      var maxX = Math.max(6, res.path.length);
      var chart = new P.Chart(host, {
        height: 330, margin: { top: 26, right: 24, bottom: 46, left: 58 },
        xDomain: [0, maxX], yDomain: [0.4, 5.6],
        yTickValues: [1, 2, 3, 4, 5], xTicks: Math.min(9, maxX),
        xLabel: "队列序号（按时间顺序）", yLabel: "给药剂量水平",
        yFormat: function (v) { return "d" + v; },
        xFormat: function (v) { return String(v); }
      });
      chart.setScales([0, maxX], [0.4, 5.6]).axes();
      var pts = [];
      res.path.forEach(function (p, i) {
        pts.push([i, p.level + 1], [i + 1, p.level + 1]);
        if (i < res.path.length - 1) pts.push([i + 1, res.path[i + 1].level + 1]);
      });
      chart.line(pts, { color: "var(--accent)", width: 2.5, opacity: .9 });
      res.path.forEach(function (p, i) {
        var color = p.dlt === 0 ? "var(--series-3)" : (p.dlt === 1 ? "var(--series-4)" : "var(--danger)");
        chart.dots([[i + 0.5, p.level + 1]], { color: color, r: 5 });
      });
      var totalDlt = res.path.reduce(function (a, p) { return a + p.dlt; }, 0);
      var selTxt = res.sel === null ? "不选任何剂量" : "d" + (res.sel + 1);
      var msg = "本次：共 " + res.path.length + " 个队列、" + res.total + " 例；" + totalDlt + " 例 DLT；最终 <strong>" + selTxt + "</strong>。";
      msg += "<br>真实 π_T = " + SCEN[+scen.value].T.map(function (x) { return x.toFixed(2); }).join(" / ") + "（d1–d5）；算法 3+3" + vari.value + "。";
      msg += "<br><span class='muted'>决策记录：</span><br>" + res.decisions.join("<br>");
      baseMsg = msg;
      read.innerHTML = msg;
    }

    function many() {
      var p = SCEN[+scen.value].T, v = vari.value;
      var rng = mulberry32(seed + 987654321);
      var counts = [0,0,0,0,0,0], ns = [];
      for (var r = 0; r < 1000; r++) {
        var z = simulate(p, v, rng);
        if (z.sel === null) counts[5]++; else counts[z.sel]++;
        ns.push(z.total);
      }
      ns.sort(function (a,b) { return a-b; });
      var pct = counts.map(function (x) { return (x / 10).toFixed(1); });
      read.innerHTML = baseMsg + "<br><span class='muted'>1000 次模拟：</span>d1 " + pct[0] + "%、d2 " + pct[1] + "%、d3 " + pct[2] + "%、d4 " + pct[3] + "%、d5 " + pct[4] + "%、不选 " + pct[5] + "%；样本量中位数 " + ns[500] + "。";
    }

    runBtn.addEventListener("click", function () { seed = Math.floor(Math.random() * 1e9); draw(); });
    scen.addEventListener("change", function () { seed = Math.floor(Math.random() * 1e9); draw(); });
    vari.addEventListener("change", function () { seed = Math.floor(Math.random() * 1e9); draw(); });
    manyBtn.addEventListener("click", many);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**图 1.1 要看三件事。** 第一，路径上的点按毒性结果着色：绿色 0/3、橙色 1/3、红色 2/3 或 3/3。第二，样本量通常只有 9–15 例；红点一出现，往往很快降级或停止。第三，切换 3+3A/3+3B，或在同一情景下点“重新模拟”，路径和最终剂量会变——算法是随机的，单次试验的结果不能说明设计好坏；要看“跑 1000 次”的分布。

<div class="box">
<div class="box-title">教学补充：3+3 到底“记住”了什么？</div>
<p>3+3 的决策只依赖<strong>当前剂量水平上的累计例数与毒性例数</strong>；它不会把其他剂量水平的数据放进一个模型，也不会用后验把信息借给相邻剂量。所谓“短记忆”不是指它完全失忆，而是指它只在一个局部水平上计数，且一旦做出“选低一级/当前”的决定就停止，不再利用其余患者的数据。与 CRM 相比，CRM 的每一次决策都用全部剂量–毒性数据更新同一条曲线；样本量越大，后验越集中。3+3 的样本量由规则本身决定，通常不会因为“想更可靠”而增大。</p>
</div>

### 1.3.2 若干比较：把 3+3、CRM、EffTox 放在同一组情景里

光说“3+3 不好”不够。作者用一组模拟，把 3+3A、3+3B、CRM 与 EffTox 放在同样的真值情景下比较。EffTox 要在第 4 章才详细展开，这里只需要知道它的骨架：它同时使用 $Y_E$ 与 $Y_T$，用一个**权衡函数** $\phi(\pi)=\phi(\pi_E,\pi_T)$ 把“更有效”与“更安全”合成一个偏好；$\phi$ 随 $\pi_E$ 增大而增大、随 $\pi_T$ 增大而减小。它还有两条**剂量可接受性**门控：毒性概率上限 $\bar\pi_T$、疗效概率下限 $\underline\pi_E$。若没有任何剂量可接受，试验提前停止。EffTox 按队列规模 $c$ 与最大样本量 $N$ 实施。

#### 记号：边际概率、联合概率与“真值”

对双变量二元结局，记 $Y=(Y_E,Y_T)$。给定剂量 $d_1<\cdots<d_J$，边际概率为

$$
\pi_{k,j}(\theta)=\Pr(Y_k=1\mid d_j,\theta),\qquad k=E,T,\ j=1,\ldots,J,
$$

简写为 $\pi_{k,j}$ 或 $\pi_k(d_j,\theta)$。联合概率为

$$
\pi(a,b)=\Pr(Y_E=a,Y_T=b),\qquad a,b=0,1.
$$

模拟中固定设定的“真值”记为 $\pi_{k,j}^{true}$。**它和设计模型里的 $\pi_{k,j}(\theta)$ 不是同一个对象**：后者是随机变量（因为 $\theta$ 随机），用于表达设计所假设的不确定性；前者是模拟时固定的数据生成概率。把两者混为一谈，是读模拟表时最常见的错误。

#### 模拟设置

- 数值剂量为 100、200、300、400、500（表 1.3 里记作 $d_1,\ldots,d_5$）。
- EffTox：$\bar\pi_T=.40$，$\underline\pi_E=.20$，$p_{E,L}=p_{T,L}=.10$，先验均值 $\mu_T=(.05,.10,.15,.20,.30)$、$\mu_E=(.20,.30,.45,.60,.70)$，先验有效样本量 ESS $=.90$，目标权衡等值线由 $(.50,0)$、$(1,.70)$、$(.70,.25)$ 三对 $(\pi_E,\pi_T)$ 确定。计算用 EffTox 4.0 程序。
- CRM：目标 $\pi_T^*=.30$，固定骨架 $(p_1,\ldots,p_5)=(.10,.20,.35,.40,.45)$，$\sigma_\alpha^2=2$；若 $\Pr\{\pi_T(d_1,\alpha)>.30\mid data_n\}>.90$，提前停止且不选 MTD。
- 队列规模 3；最大样本量 $N=30,45$ 或 60；每个“设计 × 情景”组合重复 10,000 次。3+3 的样本量由规则决定，通常用不到 $N=45/60$，所以大 $N$ 的行只列 CRM/EffTox。

#### 表 1.3（原书 Table 1.3 重画）

<div class="table-wrap">
<table class="compact">
<thead>
<tr><th rowspan="2" style="width:18%">情景 / N / 方法</th><th colspan="5">剂量水平</th><th rowspan="2">不选</th></tr>
<tr><th>d1</th><th>d2</th><th>d3</th><th>d4</th><th>d5</th></tr>
</thead>
<tbody>
<tr><td colspan="7"><strong>情景 1：真实疗效在 d3 与 d4 之间跳升；真实毒性在 d4 与 d5 之间跳升</strong></td></tr>
<tr><td>真值 π<sub>E</sub>(d<sub>j</sub>)</td><td>.05</td><td>.10</td><td>.30</td><td>.55</td><td>.60</td><td>—</td></tr>
<tr><td>真值 π<sub>T</sub>(d<sub>j</sub>)</td><td>.10</td><td>.20</td><td>.35</td><td>.40</td><td>.60</td><td>—</td></tr>
<tr><td>权衡值</td><td>34</td><td>32</td><td>38</td><td>58</td><td>48</td><td>—</td></tr>
<tr><td>N=30　3+3A</td><td>29</td><td>39</td><td>16</td><td>6</td><td>0</td><td>11</td></tr>
<tr><td>N=30　3+3B</td><td>19</td><td>39</td><td>25</td><td>11</td><td>1</td><td>5</td></tr>
<tr><td>N=30　CRM</td><td>2</td><td>38</td><td>45</td><td>13</td><td>2</td><td>0</td></tr>
<tr><td>N=30　EffTox</td><td>2</td><td>11</td><td>25</td><td>28</td><td>25</td><td>9</td></tr>
<tr><td>N=45　CRM</td><td>0</td><td>36</td><td>52</td><td>10</td><td>1</td><td>0</td></tr>
<tr><td>N=45　EffTox</td><td>1</td><td>8</td><td>28</td><td>37</td><td>16</td><td>10</td></tr>
<tr><td>N=60　CRM</td><td>0</td><td>34</td><td>58</td><td>8</td><td>0</td><td>0</td></tr>
<tr><td>N=60　EffTox</td><td>0</td><td>7</td><td>30</td><td>42</td><td>10</td><td>12</td></tr>
<tr><td colspan="7"><strong>情景 2：真实疗效在最低几个剂量处跳升；毒性随后迅速升高</strong></td></tr>
<tr><td>真值 π<sub>E</sub>(d<sub>j</sub>)</td><td>.30</td><td>.60</td><td>.65</td><td>.70</td><td>.75</td><td>—</td></tr>
<tr><td>真值 π<sub>T</sub>(d<sub>j</sub>)</td><td>.20</td><td>.25</td><td>.45</td><td>.60</td><td>.70</td><td>—</td></tr>
<tr><td>权衡值</td><td>48</td><td>81</td><td>66</td><td>59</td><td>57</td><td>—</td></tr>
<tr><td>N=60　3+3A</td><td>30</td><td>31</td><td>7</td><td>0</td><td>0</td><td>31</td></tr>
<tr><td>N=60　3+3B</td><td>31</td><td>38</td><td>15</td><td>1</td><td>0</td><td>15</td></tr>
<tr><td>N=60　CRM</td><td>9</td><td>70</td><td>17</td><td>0</td><td>0</td><td>4</td></tr>
<tr><td>N=60　EffTox</td><td>14</td><td>54</td><td>28</td><td>3</td><td>1</td><td>1</td></tr>
<tr><td colspan="7"><strong>情景 3：所有剂量的毒性都可接受；最高剂量的疗效很高</strong></td></tr>
<tr><td>真值 π<sub>E</sub>(d<sub>j</sub>)</td><td>.05</td><td>.10</td><td>.30</td><td>.50</td><td>.70</td><td>—</td></tr>
<tr><td>真值 π<sub>T</sub>(d<sub>j</sub>)</td><td>.05</td><td>.10</td><td>.20</td><td>.30</td><td>.35</td><td>—</td></tr>
<tr><td>权衡值</td><td>37</td><td>38</td><td>48</td><td>61</td><td>86</td><td>—</td></tr>
<tr><td>N=60　3+3A</td><td>10</td><td>28</td><td>31</td><td>16</td><td>0</td><td>15</td></tr>
<tr><td>N=60　3+3B</td><td>5</td><td>19</td><td>33</td><td>24</td><td>6</td><td>13</td></tr>
<tr><td>N=60　CRM</td><td>0</td><td>0</td><td>21</td><td>40</td><td>38</td><td>0</td></tr>
<tr><td>N=60　EffTox</td><td>0</td><td>3</td><td>14</td><td>13</td><td>68</td><td>1</td></tr>
<tr><td colspan="7"><strong>情景 4：药物基本无效，却引起明显毒性；任何合理的 Ⅰ–Ⅱ 期设计都应考虑停止</strong></td></tr>
<tr><td>真值 π<sub>E</sub>(d<sub>j</sub>)</td><td>.01</td><td>.02</td><td>.04</td><td>.06</td><td>.07</td><td>—</td></tr>
<tr><td>真值 π<sub>T</sub>(d<sub>j</sub>)</td><td>.12</td><td>.15</td><td>.30</td><td>.50</td><td>.55</td><td>—</td></tr>
<tr><td>权衡值</td><td>30</td><td>30</td><td>24</td><td>18</td><td>17</td><td>—</td></tr>
<tr><td>N=60　3+3A</td><td>18</td><td>38</td><td>27</td><td>3</td><td>0</td><td>15</td></tr>
<tr><td>N=60　3+3B</td><td>15</td><td>32</td><td>38</td><td>9</td><td>1</td><td>6</td></tr>
<tr><td>N=60　CRM</td><td>0</td><td>13</td><td>77</td><td>9</td><td>0</td><td>1</td></tr>
<tr><td>N=60　EffTox</td><td>0</td><td>0</td><td>1</td><td>3</td><td>3</td><td>93</td></tr>
</tbody>
</table>
</div>

<p class="muted" style="font-size:.82rem">表注：每格是 10,000 次模拟中“最终选中该剂量”的百分比；最后一列是“不选任何剂量”。因四舍五入，部分行和为 99 或 101。3+3 的行没有列出 N=45/60，因为 3+3 通常用不到更大的 N，运行特性不随 N 改变。EffTox 的“权衡值”是作者模拟中用于比较的数值，不是本教程另算的。<strong>另：情景 4 的 CRM 行表为 77%，正文 p.15 叙述为 64%；本表照录原书 Table 1.3，差异见“原书问题记录”。</strong></p>

#### 四个情景怎么读

**情景 1**：真实疗效在 d3→d4 从 .30 跳到 .55，真实毒性在 d4→d5 从 .40 跳到 .60。权衡值在 d4 最高（58）。在 N=30 时，3+3A 有 29%+39%=68% 的时间选 d1 或 d2（两个疗效 ≤.10 的无效剂量），11% 不选任何剂量；3+3B 选 d1/d2 的比例是 19%+39%=58%。CRM 只看毒性，目标 .30，因此主要选 d3（N=30/45/60 分别为 45%、52%、58%）。EffTox 同时看疗效与毒性，更可能选 d4（28%、37%、42%）。关键点：**通过权衡函数，EffTox 认为 $(.55,.40)$ 比 $(.30,.35)$ 更可取**；CRM 因为忽略疗效，最常得出 d3 最佳。两个方法不是“谁更准”的问题，而是**目标不同**：CRM 找毒性最接近 .30 的剂量，EffTox 找权衡函数最高的剂量。

**情景 2**：疗效在 d1→d2 从 .30 跳到 .60，毒性随后迅速升高；权衡值在 d2 最高（81）。3+3A 有 30+31=61% 选 d1/d2，但 31% 不选；3+3B 有 31+38=69% 选 d1/d2，15% 不选。CRM 稳定选 d2（70%），因为 $\pi_T(d_2)=.25$ 最接近目标 .30；EffTox 也最常选 d2（54%）。作者说 CRM “只是侥幸成功”：它忽略疗效，但在这个情景里，毒性目标恰好把 d2 选了出来的。

**情景 3**：所有剂量毒性都可接受，d5 的疗效 .70、权衡值 86 最高。3+3 的分布仍很分散，3+3A/3+3B 不选任何剂量的比例分别为 15%/13%。CRM 最常选 d4（40%），因为 $\pi_T(d_4)=.30$ 恰好等于目标；EffTox 有 68% 选 d5。这个情景最清楚：**当毒性不构成约束时，“只看毒性”的 CRM 仍会把 d5 排除在外**，因为它的目标是 .30，而不是最大疗效。

**情景 4**：所有剂量的真实疗效 ≤.07，毒性却明显；最理想的做法是停止且不选任何剂量。EffTox 有 93% 这样做，停止前平均治疗 22 例。3+3A/3+3B 分别有 18+38+27=83%、15+32+38=85% 选 d1–d3，而这些剂量的疗效只有 .01–.04。表 1.3 中 CRM 有 77% 选 d3（真实毒性 .30 恰为目标）；正文 p.15 的叙述写的是 64%，与表 1.3 不一致，本讲以表为准并记入“原书问题记录”。CRM 不知道 d3 的疗效只有 .04，也没有无效性停止规则，几乎一定会治疗全部 60 例，其中平均 16 例出现毒性。**这是本讲最重的伦理论点**：按定义忽略疗效的 Ⅰ 期设计，在药物无效时仍可能让大量患者暴露于毒性；它忽略的正是那些可能推翻“Ⅰ 期方法前提”的数据。

#### 表 1.4：18 例 3+3 试验结束时，我们究竟知道什么？

原书给出一项典型 3+3 试验的剂量–毒性数据：18 例患者，四个剂量 10、20、30、40；毒性例数/患者例数分别为 0/3、0/3、1/6、2/6。通常的说法是“MTD 是 30”。但若对每个 $\pi_T(d_j,\theta)$ 从 $\mathrm{Beta}(.50,.50)$ 先验出发计算 95% 后验可信区间，结果如下（左栏）；若改用 logistic 回归借用剂量间的强度，右栏是书中报告的区间。

<div class="table-wrap">
<table class="compact">
<thead>
<tr><th>剂量 d</th><th>毒性例数/患者例数</th><th>独立 Beta(.5,.5) 先验<br>95% 后验可信区间</th><th>Logistic 回归<br>95% 后验可信区间</th></tr>
</thead>
<tbody>
<tr><td>10</td><td>0/3</td><td>.00 – .54</td><td>.00 – .25</td></tr>
<tr><td>20</td><td>0/3</td><td>.00 – .54</td><td>.02 – .29</td></tr>
<tr><td>30</td><td>1/6</td><td>.02 – .56</td><td>.09 – .37</td></tr>
<tr><td>40</td><td>2/6</td><td>.08 – .71</td><td>.16 – .62</td></tr>
</tbody>
</table>
</div>

<p class="muted" style="font-size:.82rem">表注：左栏区间由 <code>qbeta(c(.025,.975), .5+x, .5+n−x)</code> 复算，与书中 .00–.54、.00–.54、.02–.56、.08–.71 一致（仅显示精度差异）。右栏照录原书 Table 1.4。书中 p.16 有一句话把 $\pi_T(20,\theta)$ 与 MTD 连在一起；按表 1.4，MTD=30 的区间是 .02–.56，而 .00–.54 是剂量 20 的区间。读者以表为准，这句话记入本讲“原书问题记录”。</p>

**左栏告诉我们什么？** 四个独立 beta 区间的**交集**是 .08–.54。也就是说，数据与“四个剂量的毒性概率都在 .08 到 .54 之间”这一组取值相容。对 MTD=30 这一剂量，区间 .02–.56 几乎覆盖了从“很安全”到“很危险”的整个范围。**18 例的 3+3 试验结束后，关于剂量–毒性曲线，人们几乎不知道任何有实际用处的东西。** 基于这样的数据宣称四个剂量中的某一个是“MTD”，是没有意义的。

**右栏有没有变好？** 有，但仍然信息很少。logistic 模型假定 $\pi_{T,j}(\alpha,\beta)=\dfrac{e^{\alpha+\beta\log(d_j)}}{1+e^{\alpha+\beta\log(d_j)}}$，先验 $\alpha\sim N(1,1000)$、$\log(\beta)\sim N(1,10)$。借用剂量间的强度后，四个区间的交集缩小到 .16–.25；但数据仍几乎不能可靠区分 d20 与 d30，对 d40 的毒性风险也几乎一无所知。这个例子的要点不是“logistic 比 beta 好”，而是：**样本量太小，任何模型都救不了**。

```html
<div class="viz" data-viz id="viz-01-ci">
  <div class="viz-head">
    <p class="viz-title">图 1.2　18 例之后，毒性概率的区间有多宽</p>
    <p class="viz-sub">原书 Table 1.4 的数据：10、20、30、40 四个剂量，分别 0/3、0/3、1/6、2/6 例 DLT。可切换书中独立 beta 区间、书中 logistic 区间，或本机网格复算的 logistic 曲线。区间均为 95%。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:220px"><label for="v2-mode">显示哪一组区间</label><select id="v2-mode"><option value="beta">独立 beta(.5,.5)：书中左栏</option><option value="logi">logistic：书中右栏</option><option value="grid">本机网格复算：logistic 曲线</option></select></div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v2-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v2-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>区间 / 后验均值</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>本机网格均值</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>观测比例 x/n</span>
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.45"></span>95% 网格区间</span>
    </div>
  </div>
</div>
<script>
(function () {
  var BETA = [
    { d: 10, x: 0, n: 3, lo: 0.00, hi: 0.54, mean: 0.125 },
    { d: 20, x: 0, n: 3, lo: 0.00, hi: 0.54, mean: 0.125 },
    { d: 30, x: 1, n: 6, lo: 0.02, hi: 0.56, mean: 0.214 },
    { d: 40, x: 2, n: 6, lo: 0.08, hi: 0.71, mean: 0.357 }
  ];
  var LOGI = [
    { d: 10, lo: 0.00, hi: 0.25 }, { d: 20, lo: 0.02, hi: 0.29 },
    { d: 30, lo: 0.09, hi: 0.37 }, { d: 40, lo: 0.16, hi: 0.62 }
  ];
  var GRID = {
    doses: [10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40],
    mean: [0.0579,0.0608,0.0638,0.0669,0.0702,0.0736,0.0772,0.0810,0.0851,0.0894,0.0940,0.0989,0.1041,0.1097,0.1156,0.1220,0.1288,0.1360,0.1437,0.1518,0.1604,0.1695,0.1790,0.1890,0.1993,0.2100,0.2210,0.2322,0.2435,0.2550,0.2665],
    lo: [0.0000,0.0001,0.0001,0.0002,0.0003,0.0005,0.0008,0.0012,0.0017,0.0025,0.0035,0.0048,0.0064,0.0085,0.0109,0.0138,0.0171,0.0206,0.0244,0.0283,0.0321,0.0358,0.0393,0.0423,0.0451,0.0476,0.0498,0.0516,0.0532,0.0548,0.0560],
    hi: [0.2603,0.2633,0.2665,0.2699,0.2728,0.2765,0.2800,0.2834,0.2872,0.2913,0.2954,0.3000,0.3051,0.3106,0.3161,0.3225,0.3300,0.3379,0.3474,0.3578,0.3704,0.3834,0.3991,0.4178,0.4379,0.4615,0.4858,0.5124,0.5417,0.5711,0.6009]
  };
  function init() {
    var host = document.getElementById("v2-fig");
    if (!host || !window.Phase12) return;
    var P = window.Phase12;
    var mode = document.getElementById("v2-mode");
    var read = document.getElementById("v2-readout");
    function draw() {
      var chart = new P.Chart(host, {
        height: 330, margin: { top: 24, right: 26, bottom: 48, left: 76 },
        xDomain: [8, 42], yDomain: [0, 1],
        xTickValues: [10, 15, 20, 25, 30, 35, 40], yTicks: 5,
        xLabel: "剂量 d", yLabel: "毒性概率",
        xFormat: function (v) { return String(v); },
        yFormat: function (v) { return (v * 100).toFixed(0) + "%"; }
      });
      chart.setScales([8, 42], [0, 1]).axes();
      BETA.forEach(function (b) {
        chart.dots([[b.d, b.x / b.n]], { color: "var(--ink-3)", r: 4 });
        chart.text(chart.x(b.d) + 7, chart.y(b.x / b.n) - 7, b.x + "/" + b.n, { anchor: "start", size: 9, color: "var(--ink-3)" });
      });
      var m = mode.value;
      if (m === "beta" || m === "logi") {
        var rows = m === "beta" ? BETA : LOGI;
        rows.forEach(function (r) {
          var c = "var(--series-2)";
          chart.line([[r.d, r.lo], [r.d, r.hi]], { color: c, width: 2.5 });
          chart.line([[r.d - 0.9, r.lo], [r.d + 0.9, r.lo]], { color: c, width: 1.5 });
          chart.line([[r.d - 0.9, r.hi], [r.d + 0.9, r.hi]], { color: c, width: 1.5 });
          if (m === "beta") chart.dots([[r.d, r.mean]], { color: c, r: 4 });
        });
        if (m === "beta") {
          read.innerHTML = "独立 beta(.5,.5) 后验：d10 与 d20 为 .00–.54，d30 为 .02–.56，d40 为 .08–.71。<strong>四个区间的交集是 .08–.54</strong>：数据与四个剂量毒性概率都落在这个范围相容。";
        } else {
          read.innerHTML = "书中 logistic 模型右栏：d10 .00–.25、d20 .02–.29、d30 .09–.37、d40 .16–.62。<strong>四个区间的交集是 .16–.25</strong>：模型借用强度后变窄，但仍几乎不能区分 d20 与 d30，对 d40 的毒性风险也几乎不知道。";
        }
      } else {
        chart.line(GRID.doses.map(function (d, i) { return [d, GRID.lo[i]]; }), { color: "var(--series-1)", width: 1.3, dash: "5 4", opacity: .8 });
        chart.line(GRID.doses.map(function (d, i) { return [d, GRID.hi[i]]; }), { color: "var(--series-1)", width: 1.3, dash: "5 4", opacity: .8 });
        chart.line(GRID.doses.map(function (d, i) { return [d, GRID.mean[i]]; }), { color: "var(--series-1)", width: 2.5 });
        read.innerHTML = "本机网格复算：d10 均值 .058（95% 区间 .000–.260）、d20 .094（.003–.295）、d30 .160（.032–.370）、d40 .267（.056–.601）。<strong>与书中表 1.4 的下界有差异</strong>；这是数值积分/实现差异，讲义按“复算”标注，不冒充原图。";
      }
    }
    mode.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 1.3.3 从 Ⅰ 期转入 Ⅱ 期的问题

小型 Ⅰ 期试验之后，一个极常见的问题是：**所选 MTD 在随后的 Ⅱ 期试验中表现为毒性过强**。作者给了一个与表 1.4 数据相容的例子：若真实毒性概率为 $(.25,.35,.40,.60)$，真实疗效率为 $(.01,.02,.05,.10)$，那么被选中的是 d3：$\pi_E=.05$、$\pi_T=.40$。也就是说，所选 MTD **没有疗效，且带有 40% 的毒性风险**。

若随后用 Simon 两阶段设计评价该 MTD，取零假设 $p_0=.05$、目标 $p_1=.20$、Ⅰ/Ⅱ 类错误均为 .10，则第一阶段需要 37 例。按 $\pi_T=.40$ 计算，第一阶段预计约 15/37 例出现毒性。研究者很可能不得不违背 Simon 设计——它不含任何毒性规则——并在远未达到第一阶段样本量之前就因过度毒性停止试验。此时或许会认为“MTD 以下某个剂量值得进一步研究”，但就已获得的数据、无论用常规 Ⅰ 期还是 Ⅱ 期设计，究竟该怎么做并不清楚。

相反，任何合理的 Ⅰ–Ⅱ 期设计都很可能因药物无效而提前停止，而不论其毒性如何。若用前面讨论的 EffTox，并把剂量水平 1、2、4、5 对应到本例的数值，该设计以 **.93** 的概率因疗效低而提前停止，结论是“不应选择任何剂量”。本质上，EffTox 包含一条用 $\pi_{E,j}$ 表述的 Ⅱ 期无效性停止规则，而它本应是任何合理 Ⅰ–Ⅱ 期设计的组成部分。

作者把这一段归纳成五条，适用于“疗效与毒性都能足够快观察到、从而可以做出自适应决策”的情形：

1. 3+3 算法在选取 MTD 方面做得很差；
2. 常规 Ⅰ 期的样本量实在太小；
3. 把剂量探索仅仅建立在毒性之上，往往没有道理；
4. 仅仅根据疗效来设计 Ⅱ 期试验也没有道理，因为安全性是任何临床试验都必须重视的问题，一旦观察到过度毒性就必须停止；
5. 在 Ⅰ–Ⅱ 期试验中加入基于疗效的无效性停止规则，恰恰说明：**试验完成后已无必要再做常规 Ⅱ 期试验**，因为那样的试验实际上已经做过了。

关于第 3 点，重要例外是：疗效或毒性中有一者观察得不够快，无法据以做出结局自适应决策。此时有两条合理选择：一是基于疗效与毒性的**事件时间（TTE）结局**做自适应剂量探索；二是简单得多地沿用“仅毒性”自适应方法（如 CRM），同时对迟发/纵向疗效做估计。这些情形在第 4、5、12 章展开。

### 1.3.4 忽略信息的后果：为什么 (1,0) 不等于“成功”

在双变量二元 Ⅰ–Ⅱ 期试验中，一种常见做法是把剂量探索建立在“最佳可能事件”的概率上：

$$
[\text{Success}]=(Y_E=1,Y_T=0),
$$

即“有效且无毒”。这看起来把问题降成一维，可以用一个简单的单变量模型 $\Pr(\text{success}\mid d)$ 做剂量探索。作者说，这种做法**很容易导致严重错误的结论**，因为它把三个基本事件

$$
(Y_E,Y_T)=(1,1),\quad (0,0),\quad (0,1)
$$

都当成等价的“失败”。实际上它们极为不同：

- $(1,1)$：有效**且**有毒。它既好（$Y_E=1$）又坏（$Y_T=1$）；
- $(0,0)$：无效且无毒。**不治疗患者也能达到这个结局**；
- $(0,1)$：有毒且无效。这是最差的结局。

对于许多细胞毒性药物、以及剂量通常是输注细胞数的细胞治疗，**加大剂量或强化给药方案往往同时提高 $(1,1)$ 的概率、降低 $(0,0)$ 的概率**。因为更强的治疗往往杀死更多细胞，包括癌细胞与正常细胞。希望“更高剂量会提高 $(1,0)$ 但不提高 $(1,1)$”，作者称之为“乐观、幼稚，且忽视抗癌药物的实际生物学”。

#### 表 1.5（原书 Table 1.5 重画）

<div class="table-wrap">
<table class="compact">
<thead>
<tr><th>剂量</th><th>(0,0)<br>无毒无效</th><th>(1,0)<br>有效无毒 = “成功”</th><th>(0,1)<br>有毒无效</th><th>(1,1)<br>有毒有效</th><th>π<sub>E</sub></th><th>π<sub>T</sub></th><th>Pr(success)</th></tr>
</thead>
<tbody>
<tr><td>d1</td><td>.45</td><td>.25</td><td>.25</td><td>.05</td><td>.30</td><td>.30</td><td>.25</td></tr>
<tr><td>d2</td><td>.45</td><td>.25</td><td>.05</td><td>.25</td><td>.50</td><td>.30</td><td>.25</td></tr>
<tr><td>d3</td><td>.25</td><td>.35</td><td>.25</td><td>.15</td><td>.50</td><td>.40</td><td>.35</td></tr>
</tbody>
</table>
</div>

**d1 与 d2 的比较**：两者的 $\pi_T$ 都是 .30，$\Pr(\text{success})$ 都是 .25。若只看这两个指标，d1 与 d2 似乎等价：同样安全、同样“成功”。但 d1 的 $\pi_E=.30$，d2 的 $\pi_E=.50$。差别来自 $(1,1)$ 的概率：d1 是 .05，d2 是 .25。d2 的毒性更多是“伴随疗效发生的毒性”，而不是“白白的毒性”。把 $(1,0)$ 当作“成功”，完全看不到这一点。

**d2 与 d3 的比较**更难：两者的 $\pi_E$ 都是 .50，但 d3 的毒性更高（.40 vs .30），“成功”也更高（.35 vs .25）。因此 d3 与 d2 之间如何取舍并不显然。对于 $d_1<d_2<d_3$，这个例子可以看作说明：**加大剂量往往使 $(0,0)$ 变小，并使 $(1,0)$ 与 $(1,1)$ 中至少一个变大**；临床问题在于，$\pi_E$ 的增加是否足以补偿 $\pi_T$ 的上升。基于效用的设计（第 6 章）提供了在基本结局概率之间做取舍的合理方法。

由边际概率的定义：

$$
\pi_E=\pi(1,1)+\pi(1,0),\qquad
\pi_T=\pi(1,1)+\pi(0,1).
$$

所以“成功”=(1,0) 只是 $\pi_E$ 的一部分；把 (1,1) 归入失败，就等于把“有效但有毒性”的患者从疗效中抹掉。**这是全书 Ⅰ–Ⅱ 期方法的核心：$(1,1)$ 既好又坏，不能简单地算成功或失败。**

```html
<div class="viz" data-viz id="viz-01-success">
  <div class="viz-head">
    <p class="viz-title">图 1.3　“成功”概率相同，结局并不相同</p>
    <p class="viz-sub">原书 Table 1.5 的三张四格表。拖动滑块把 d1 的（有毒无效）概率移入（有毒有效），成功事件 (Y_E=1, Y_T=0) 的概率始终是 .25，但疗效从 .30 升到 .50、毒性保持 .30。数据照录原书 Table 1.5。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:220px">
        <label for="v3-lambda">从 d1 到 d2：把 (0,1) 移入 (1,1) <output id="v3-lambda-out">0%</output></label>
        <input type="range" id="v3-lambda" min="0" max="1" step="0.01" value="0">
      </div>
      <div class="ctl"><label for="v3-show3">对比</label><label style="display:flex;align-items:center;gap:6px;font-weight:400"><input type="checkbox" id="v3-show3" checked> 显示 d3</label></div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v3-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v3-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--line-strong);opacity:.45"></span>(0,0) 无毒无疗效</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>(1,0) 有效无毒 = “成功”</span>
      <span class="item"><span class="swatch" style="background:var(--danger)"></span>(0,1) 有毒无效</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>(1,1) 有毒有效</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v3-fig");
    if (!host || !window.Phase12) return;
    var P = window.Phase12;
    var slider = document.getElementById("v3-lambda");
    var out = document.getElementById("v3-lambda-out");
    var show3 = document.getElementById("v3-show3");
    var read = document.getElementById("v3-readout");
    function seg(chart, x0, y, w, h, color, label, labelColor) {
      if (w <= 0) return;
      chart.rect(x0, y, w, h, { color: color, opacity: 1, radius: 0 });
      if (w >= .075 && label) chart.text(chart.x(x0 + w / 2), chart.y(y + h / 2), label, { anchor: "middle", size: 10, color: labelColor || "#fff" });
    }
    function row(chart, y, p, label) {
      chart.text(chart.m.left - 10, chart.y(y + .1), label, { anchor: "end", size: 11, color: "var(--ink-2)", weight: 600 });
      var x = 0;
      seg(chart, x, y, p[0], .2, "var(--line-strong)", p[0].toFixed(2), "var(--ink-1)"); x += p[0];
      seg(chart, x, y, p[1], .2, "var(--series-3)", p[1].toFixed(2)); x += p[1];
      seg(chart, x, y, p[2], .2, "var(--danger)", null); x += p[2];
      seg(chart, x, y, p[3], .2, "var(--series-4)", null);
    }
    function draw() {
      var lam = +slider.value;
      out.textContent = Math.round(lam * 100) + "%";
      var pD1D2 = [.45, .25, .25 - .20 * lam, .05 + .20 * lam];
      var pD3 = [.25, .35, .25, .15];
      var chart = new P.Chart(host, {
        height: show3.checked ? 290 : 210,
        margin: { top: 34, right: 24, bottom: 44, left: 82 },
        xDomain: [0, 1], yDomain: [0, 1],
        yTickValues: [], xTicks: 5, xLabel: "概率", yLabel: "",
        yGrid: false,
        xFormat: function (v) { return (v * 100).toFixed(0) + "%"; }
      });
      chart.setScales([0, 1], [0, 1]).axes();
      row(chart, .68, pD1D2, lam >= .99 ? "d2" : "d1 → d2");
      if (show3.checked) row(chart, .30, pD3, "d3");
      var suc = pD1D2[1];
      chart.text(chart.x(.45 + suc / 2), chart.y(.68 + .23), "成功 " + suc.toFixed(2), { anchor: "middle", size: 9, color: "var(--series-3)", weight: 600 });
      var piE = pD1D2[1] + pD1D2[3], piT = pD1D2[2] + pD1D2[3];
      var msg = "当前四格：(0,0)=" + pD1D2[0].toFixed(2) + "，(1,0)=" + pD1D2[1].toFixed(2) + "，(0,1)=" + pD1D2[2].toFixed(2) + "，(1,1)=" + pD1D2[3].toFixed(2) + "。<br>成功 (1,0) = <strong>" + suc.toFixed(2) + "</strong>；疗效 π_E = <strong>" + piE.toFixed(2) + "</strong>；毒性 π_T = <strong>" + piT.toFixed(2) + "</strong>。";
      if (lam >= .99) msg += " 此时就是 d2：与 d1 相比，成功和毒性都没变，疗效却从 .30 升到 .50。";
      else msg += " 从 d1 到 d2，绿色“成功”段长度不变；增加的是橙色 (1,1)，减少的是红色 (0,1)。";
      if (show3.checked) msg += "<br>d3：成功 .35、疗效 .50、毒性 .40。d3 的“成功”比 d2 高，但这是以更高毒性换来的；只看成功会把它当成更好。";
      read.innerHTML = msg;
    }
    slider.addEventListener("input", draw);
    show3.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**图 1.3 的操作建议**：先把滑块留在 0%（d1），读四格与 $\pi_E,\pi_T$；再拖到 100%（d2），观察绿色“成功”段长度不变、橙色 (1,1) 变长、红色 (0,1) 变短。然后勾选/取消 d3，比较 d2 与 d3：两者 $\pi_E$ 都是 .50，但 d3 的毒性与“成功”都更高。这个练习的目标不是记住数字，而是形成条件反射：**看到“成功概率”时，先问另外三个格子的概率是多少。**

### 1.3.5 迟发性结局：当“等待结局”与“继续入组”冲突

前面论证了：只要疗效与毒性都足够快地观察到，就应该同时用它们做自适应剂量探索。操作上，这要求评价窗口相对于入组率足够短。若入组很快，就会出现“上一队列的结局还没评价完，新患者已经到了”的问题。

作者给了一个具体的 28 天例子。试验按每 3 例一个队列自适应选剂量；疗效与毒性都在治疗开始后 28 天内评价；毒性可在第 28 天前任何时间发生；疗效在第 28 天通过影像或组织样本评价。前三例患者在研究的第 5、20、40 天入组并开始治疗。

- 1 号患者：若毒性在治疗开始后第 17 天发生，即研究第 $5+17=22$ 天，此时已知 $Y_T=1$。相反，只有该患者无毒性地到达研究第 $5+28=33$ 天，才能判定 $Y_T=0$。
- $Y_E$：要等到第 33 天才能判定 1 号，第 48 天判定 2 号，第 68 天判定 3 号。
- 若 4 号患者在研究的第 68 天之前到达，如何为他自适应地选剂量？

如果入组足够慢，这类问题不会出现。若入组很快，“选一个剂量、治疗 3 例、观察结局、再选新剂量”这一思路就失效了，因为它没有说明：**在上一队列结局全部评价完之前到达的新患者，应该接受什么治疗**。

一种简单常用的做法是让**队列大小随入组情况变化**，例如 2–4 例。于是 4 号患者按起始剂量治疗；若类似情况出现在试验后期，新患者按自适应设计当前推荐的最优剂量治疗。只要入组率不太高，这种灵活做法往往效果良好。

更极端的情形：某队列 3 例在升到一个新剂量 $d_j$ 后不久接受治疗，随后一周内又入组了 10 例新患者，而最近这个队列的任何结局都尚未评价。若把 10 例都在 $d_j$ 治疗，而 $d_j$ 毒性过强，那将是灾难。作者列出四种做法及其问题：

1. **都在 $d_j$ 治疗**：安全风险。首次升到未试过的剂量时，实际上只能依赖对 $\pi_E(d_j)$、$\pi_T(d_j)$ 的预测。
2. **都在 $d_{j-1}$ 治疗**：若后来发现 $d_j$ 安全且疗效高得多（例如 $\pi_{E,j}=.60$ 而 $\pi_{E,j-1}=.30$），这 10 例就被剥夺了获得更高疗效的机会。
3. **让新患者等待**：通常不可行，可能做不到，或在伦理上不宜。
4. **拒绝入组**：解决了操作问题，但临床问题变成“这 10 例患者究竟应接受何种治疗（如果存在）”。

因此，“新患者在上一队列结局评价完成前一律低一个剂量水平治疗”也行不通。治疗目标是在不伴不可接受毒性风险的前提下取得疗效。**处理这一问题的正式 Ⅰ–Ⅱ 期方法在第 5 章**。

另一类场景是：按临床定义的疗效根本无法用于剂量探索。例如疗效以 PFS 时间刻画，而该疾病的中位 PFS 本身已足够大，等待疾病进展或死亡以自适应选剂量不可行；或疗效是一个在 6–12 个月内观察的纵向过程（如 T 细胞疗法中的免疫学生物标志物）。此时“最好的做法”是：用 CRM 之类的“仅毒性”自适应方法，同时作出常见的隐含假设——疗效随剂量改善——并只在试验结束时估计疗效。

<div class="box">
<div class="box-title">教学补充：迟发结局不是“缺失值”的同义词</div>
<p>迟发结局的核心是<strong>评价窗口</strong>：在窗口结束前，结局不是“缺失”，而是“尚未可判定”。把“尚未判定”当成“无毒性/无疗效”，会系统性低估事件概率；把尚未判定的人排除，又会改变样本量与决策时点。第 5 章会把迟发结局形式化为缺失数据，并给出填补/加权/联合模型；本讲只需要记住：<strong>先定义窗口，再定义决策时点，最后才谈模型</strong>。</p>
</div>

### 1.3.6 拓展队列：一个看似合理的谬误

“在 Ⅰ 期试验中加入拓展队列”起初相当单纯：先按常规 Ⅰ 期（3+3 或 CRM）确定 MTD，再在 MTD 上治疗少量额外患者，以获得 $\Pr(\text{Toxicity}\mid \text{MTD})$ 更可靠的估计。早期拓展队列通常 3–10 例；依据是统计学基本原则：样本量越大，估计越可靠。

遗憾的是，这个做法基于一个**谬误假定**：常规 Ⅰ 期得到的 MTD 在某种意义上就是该药的“正确”剂量。近年拓展队列规模从约 10 例膨胀到数百例。作者说，这会带来严重、往往难以解决的问题，根源是“一旦选定 MTD，它必定是可接受的安全剂量”的短视假定。

用表 1.4 的数据举例。若方案规定在 MTD 上额外治疗 10 例，而在拓展队列最先 3 例中观察到 2 例毒性：

- 累计毒性变为 $1/6+2/3=3/9$；
- 是遵照方案继续治疗 7 例直到 10 例，还是违背方案、放弃 MTD 并降剂量？
- 若继续，最终 10 例中 7 例毒性，累计 $1/6+7/10=8/16$（50%），该得出什么结论？
- 若降剂量，此后应适用什么规则或算法？

作者说，无论方案怎么规定，任何真正这样做并得到 50% 毒性的临床医师都会在伦理上受到指责；最初 2/3 的毒性已经表明“所选 MTD 安全”很可能有误。**在选定 MTD 上治疗固定规模拓展队列的想法看似合理，实践中却非常愚蠢。** 简单实用的替代是：任何合理的序贯自适应设计，只要有一个贯穿始终、用于为后续队列选剂量的明确最优性准则，就能给出界定清晰的决策与答案。

名义上庞大的“Ⅰ 期拓展队列”，实际上是**一项除了可能规定样本量之外没有任何设计的 Ⅱ 期试验**。一种合理替代是从 Ⅰ 期转入 Ⅱ 期，但采用同时包含毒性与疗效停止规则的设计（如 Bryant and Day, 1995; Thall et al., 1995）。但若 Ⅱ 期因所选 MTD 毒性过度而停止，要么放弃药物，要么再开展一项剂量探索试验寻找可接受的低剂量；这又引出“先前 Ⅰ、Ⅱ 期数据能否/如何用于第三项试验”的问题。**只要一开始就开展 Ⅰ–Ⅱ 期试验，这些问题便可完全避免。**

作者用三步讽刺当前“100 例以上超大型拓展队列”的做法：

1. 先用仅基于毒性的标准方法选一个剂量，称之为 MTD；
2. 此后不采用任何试验设计，尤其不规定安全性或无效性停止规则，直接在 MTD 上治疗大量患者，称之为“拓展队列”；
3. 治疗结束后分析数据；如有可能，找出经验疗效率最高的患者子集，以此向 FDA 提交新药申请。

这种做法把小规模拓展队列的问题全部放大：剂量/方案优化极差，不能充分保护患者安全，不能可靠叫停无效试验，并随着患者接受治疗引出大量逻辑与临床问题。对试验中的患者、未来患者和提供药物的公司都很少有裨益。

<div class="box">
<div class="box-title">教学补充：拓展队列与 Ⅱ 期试验的界限</div>
<p>判断一个“拓展队列”是不是 Ⅱ 期试验，不看它的名字，而看它有没有<strong>预先规定的设计</strong>：样本量、主要终点、无效性/安全性停止规则、分析与决策规则。若只有样本量，没有决策规则，它就是一个没有设计的 Ⅱ 期试验；若连样本量都没有，它只是“继续治疗”。这也是作者说“任何合理的序贯自适应设计都能给出界定清晰的决策与答案”的原因：前者把每一个新队列的决策写清楚，后者把决策留给了事后解释。</p>
</div>

### 1.3.7 猜测给药方案：剂量之外的第二个维度

许多药物在**固定总剂量**下的效应高度依赖**给药方案（schedule）**。作者给了一个简单例子：

- $\rho_1$：总剂量 $d$ 在第 1 天以一次 30 分钟推注输注给药；
- $\rho_2$：在第 1 天和第 3 天各以一次 30 分钟推注输注给予 $d/2$。

形式化地，

$$
\rho_1=\{d,1\},\qquad
\rho_2=\{(d/2,d/2),(1,3)\}.
$$

与 $\rho_1$ 相比，$\rho_2$ 完全可能对 $(Y_E,Y_T)$ 的分布产生任何影响，因此对 $\pi_k(\rho_1)$ 与 $\pi_k(\rho_2)$ 之间，**不能对疗效或毒性作单调性假定**。若想评估这两种方案，再加上 $d$ 的五个取值，待评估的（剂量，方案）方案共 10 个。还有许多其他方案：第 1、3、5 天各给 $d/3$；$d/4$ 每周一次连续 4 周。四种方案 × 五种剂量 = 20 个方案。而且，为一个 4 周方案定义并评估 $Y$ 的组织工作，可能与一个 1 天方案大不相同。

因此，确定一个最优或接近最优的（剂量，方案）方案、避开明显较差的方案，非常困难，却极其重要。**剂量与给药方案联合优化的设计在第 11 章。**

实践中，由于可能的方案多到无法逐一研究，多数临床试验专家根本不评估替代方案。最常见做法是：依据动物体内实验、可能还有既往使用其他药物的经验，**猜测一个方案**，然后把注意力集中在用该方案寻找剂量。方案一旦采用往往成为惯例，使研究替代方案的可能性更小、难度更大。要点是：**惯例是猜测方案，而不是依据临床试验中观察到的疗效与毒性结局，凭经验搜索一个最优或更好的方案。** 若在实际上存在实质更优方案的场景里猜中了一个较差方案，就可能把一种药推向失败；有多少临床前非常有前景的药因此失败，无从知晓。

<div class="box">
<div class="box-title">教学补充：“固定总剂量”不等于“固定方案”</div>
<p>总剂量相同，给药时点/间隔/持续时间不同，峰浓度、暴露时间、累积毒性都可能不同。因此，<strong>不能把“剂量–疗效/毒性”曲线看成只由总剂量决定</strong>；方案是第二个维度。第 11 章会把 $(\text{剂量},\text{方案})$ 当作一个 regime 来建模和优化，而不是先猜方案、再找剂量。</p>
</div>

### 1.3.8 患者异质性：个体化剂量是一个函数，不是一个数

本书大多数设计假定：就治疗对 $Y$ 的效应而言，患者是**同质**的。这个假定通常不成立。纯数学上，任何模型都可以加入预后协变量；把协变量放进模型很容易，让决策规则依协变量而定也相对直接。**实践上，真正实施带有这种附加结构的 Ⅰ–Ⅱ 期试验极其困难。**

作者给了一个常见场景：患者按预后分为良好、中等、不良，用分类协变量 $Z_1=-1,0,+1$ 表示；药物以某生物标志物为靶点，用 $Z_2=-1$ 或 $+1$ 表示阴性/阳性。对二元结局，把 $Z=(Z_1,Z_2)$ 纳入模型，需要对每个 $k=E,T$ 设定 $\pi_k(d,Z,\theta)$，看起来像一个简单回归。对某个链接函数 $g$，可以假定线性项

$$
\eta_k=\beta_{k,0}+\beta_{k,1}[Z_1=-1]+\beta_{k,2}[Z_1=1]
+d\left\{\beta_{k,3}[Z_2=-1]+\beta_{k,4}[Z_2=1]\right\},
$$

其中 $[A]$ 是事件 $A$ 的示性函数。$\beta_{k,1},\beta_{k,2}$ 量化预后亚组效应；$\beta_{k,3},\beta_{k,4}$ 量化两个生物标志物亚组内部的剂量效应。在 Copula 定义的双变量模型下，参数总数为 $5+5+1=11$。

实施上，由于 $Z_1$ 按定义是预后协变量，其对 $Y_E$、$Y_T$ 的效应应已充分了解；在贝叶斯模型中，这意味着基线参数 $(\beta_{E,0},\beta_{E,1},\beta_{E,2},\beta_{T,0},\beta_{T,1},\beta_{T,2})$ 应有信息先验，来源可以是历史数据的初步拟合或向熟悉该病的医生提炼。相反，剂量效应参数 $(\beta_{E,3},\beta_{E,4},\beta_{T,3},\beta_{T,4})$ 应先验无信息，否则就没有必要做这项剂量探索研究。模型还需要一个关键假定：**以给定剂量 $d$ 治疗患者的效应在各线性项上可加**，即纳入剂量效应参数时基线参数不变。即使对这个简单场景，建立一个带合理先验的贝叶斯模型也绝非易事。

就试验实施而言，剂量探索算法应允许：$Z$ 不同的患者可能在试验的同一时点接受不同的最优剂量。也就是说，最优决策不是对所有患者取同一个 $d^{opt}$，而是一个函数

$$
d^{opt}(Z):\ Z\mapsto \text{剂量集合}.
$$

实践中这很难。五个剂量水平、$Z$ 六个取值（三个预后亚组 × 两个生物标志物取值）就有 $6\times5=30$ 个 $(Z,d)$ 组合。$Z$ 的六个取值通常远非等可能：若 $Z_1$ 的比例为 $(.20,.50,.30)$，$\Pr(Z_2=1)=.60$，假定独立，六个亚组概率为 $(.12,.30,.18,.08,.20,.12)$；60 例试验结束时，期望亚样本量约为 $(7,18,11,5,12,7)$。在自适应剂量分配下，每个亚样本又会极不均衡地分到 5 个剂量上，于是 30 个 $(d,Z)$ 组合的样本量非常小且分布极不均衡，许多组合没有数据。即便 120 例的 Ⅰ–Ⅱ 期试验，许多 $(d,Z)$ 组合仍然数据很少或没有数据。因此，**任何实际 Ⅰ–Ⅱ 期试验中，个体化剂量函数 $d^{opt}(Z)$ 都不可避免地严重依赖底层模型与先验**，从已有数据的 $(d,Z)$ 组合借用强度。

另外两个实际问题是：

- **生物标志物评估必须足够快**，才能用于计算 $d^{opt}(Z)$。若实验室流程需要一两周，就会延误每位患者的治疗。
- **评估不完美**会导致部分患者生物标志物状态误分类，进而可能给错剂量，使自适应程序失效。
- 若有多个基因组/蛋白质组标志物，把上述模型推广“极有可能导致复杂到无法处理的参数化”，需要替代建模途径。

因此，个体化治疗虽极具吸引力，真正实施挑战极大。**实现这一点的 Ⅰ–Ⅱ 期设计在第 7 章。**

<div class="box">
<div class="box-title">教学补充：为什么“个体化”会放大样本量问题</div>
<p>普通设计只需要估计一条剂量–结局曲线；个体化设计需要估计一个<strong>函数</strong> $d^{opt}(Z)$。在 30 个 $(d,Z)$ 组合上做非参数估计，60 例远远不够；模型与先验因此不是“装饰”，而是把相邻组合的信息借过来的必要结构。读第 7 章时，固定问三件事：协变量以什么形式进入、先验如何分组（基线 vs 剂量效应）、决策规则如何在稀疏格子上保持稳定。</p>
</div>

## 案例：18 例 3+3 试验结束时，我们究竟知道什么？

把表 1.4 的数据放进 R，做两件事：

1. 对每个剂量用 $\mathrm{Beta}(.5,.5)$ 先验，计算 95% 后验可信区间；
2. 用书中写出的 logistic 模型与先验，做网格后验，复算均值曲线与 95% 区间。

`code/chapter-01.R` 的实际输出（R 4.6.0，exit 0）如下。**这是本机运行结果，不是书中模拟输出**；右栏的书中值另列在表 1.4。

```text
== 1. Table 1.3：选择百分比的行和 ==
S1 N=30 3+3A     sum=101  29 39 16 6 0 11
S1 N=30 3+3B     sum=100  19 39 25 11 1 5
S1 N=30 CRM      sum=100  2 38 45 13 2 0
S1 N=30 EffTox   sum=100  2 11 25 28 25 9
S1 N=45 CRM      sum= 99  0 36 52 10 1 0
S1 N=45 EffTox   sum=100  1 8 28 37 16 10
S1 N=60 CRM      sum=100  0 34 58 8 0 0
S1 N=60 EffTox   sum=101  0 7 30 42 10 12
S2 N=60 3+3A     sum= 99  30 31 7 0 0 31
S2 N=60 3+3B     sum=100  31 38 15 1 0 15
S2 N=60 CRM      sum=100  9 70 17 0 0 4
S2 N=60 EffTox   sum=101  14 54 28 3 1 1
S3 N=60 3+3A     sum=100  10 28 31 16 0 15
S3 N=60 3+3B     sum=100  5 19 33 24 6 13
S3 N=60 CRM      sum= 99  0 0 21 40 38 0
S3 N=60 EffTox   sum= 99  0 3 14 13 68 1
S4 N=60 3+3A     sum=101  18 38 27 3 0 15
S4 N=60 3+3B     sum=101  15 32 38 9 1 6
S4 N=60 CRM      sum=100  0 13 77 9 0 1
S4 N=60 EffTox   sum=100  0 0 1 3 3 93

== 2. Table 1.4：独立 beta(.5,.5) 后验 95% 可信区间 ==
 dose tox n   mean        lo     hi
   10   0 3 0.1250 0.0001506 0.5356
   20   0 3 0.1250 0.0001506 0.5356
   30   1 6 0.2143 0.0186201 0.5581
   40   2 6 0.3571 0.0767701 0.7136
四个区间的交集： [0.08, 0.54]

== 3. Figure 1.1：logistic 模型的网格后验 ==
 dose    mean        lo     hi
   10 0.05790 2.886e-05 0.2603
   20 0.09401 3.493e-03 0.2954
   30 0.16043 3.206e-02 0.3704
   40 0.26653 5.603e-02 0.6009
四个区间的交集： [0.06, 0.26]
与书中 Table 1.4 右栏对照：书中为 [.00,.25] [.02,.29] [.09,.37] [.16,.62]。
本机用书中写出的先验做网格积分；与书中 MCMC/实现的下界有差异，讲义按“复算”标注。

== 4. Table 1.5：四格表与边际概率 ==
d1: (0,0)=0.45 (1,0)=0.25 (0,1)=0.25 (1,1)=0.05 | piE=0.30 piT=0.30 success=0.25
d2: (0,0)=0.45 (1,0)=0.25 (0,1)=0.05 (1,1)=0.25 | piE=0.50 piT=0.30 success=0.25
d3: (0,0)=0.25 (1,0)=0.35 (0,1)=0.25 (1,1)=0.15 | piE=0.50 piT=0.40 success=0.35
d1 与 d2：success 与 piT 相同（.25/.30），piE 不同（.30 vs .50）。
d2 与 d3：piE 相同（.50），piT 不同（.30 vs .40），success 不同（.25 vs .35）。

== 5. 3+3 的样本量记忆：一个确定性路径示例 ==
只演示规则，不做 10,000 次模拟；模拟见交互图 1.1。
例：d1 0/3 -> 升 d2；d2 1/3 -> 同水平加 3 例；若加 3 例中 1/3，累计 2/6。
3+3A 选择低一级（d1）；3+3B 选择当前水平（d2）；同一条数据，两个答案。
```

**读这个输出的顺序**：

1. 表 1.3 的行和 99–101 是四舍五入造成的，不是错误；它在提醒你：模拟百分比是估计值，有蒙特卡洛误差。10,000 次重复时，单个百分比的标准误约为 $\sqrt{p(100-p)/10000}$ 个百分点，例如 $p=50$ 时约 0.5 个百分点。
2. beta 区间的交集 .08–.54 与书中文字一致；这是“四个剂量都落在 .08–.54 之间”的相容范围。
3. logistic 网格复算的均值曲线在 d10 为 .058、d40 为 .267；书中图 1.1 的曲线看起来更低一些，且下界更高。差异来自先验参数化/数值积分/MCMC 实现，**不能称为逐位复现**；但“区间很宽、18 例信息很少”的结论不受影响。
4. 表 1.5 的算术是精确的：d1/d2 的成功概率都是 .25，但 $\pi_E$ 差 .20；d2/d3 的 $\pi_E$ 都是 .50，但 $\pi_T$ 差 .10。
5. 3+3A/B 的差别只用一条 2/6 路径就能看出来；这是“规则不是模型”的最小例子。

**这个案例的结论**：18 例、四个剂量，3+3 结束时对剂量–毒性曲线“几乎不知道任何有实际用处的东西”；宣称某个剂量是 MTD 没有意义。这不是说 18 例的试验不能做，而是说：**如果把剂量优化当作目标，18 例远远不够，应该用 Ⅰ–Ⅱ 期设计并让样本量足够大。**

## 教学补充：把第 1 章读成一张设计检查表

这一章是“问题清单”，不是“方法清单”。读后面的设计时，可以用下面八个问题检查它是否真的回应了本章的问题：

| # | 问题 | 本章对应的失败模式 | 后续章节 |
|---|---|---|---|
| 1 | 目标是什么：MTD、最优疗效、效用、还是可行方案？ | 把 MTD 当成“正确剂量” | 2、4、6 |
| 2 | 用哪些结局做决策？评价窗口多长？ | 只看毒性；迟发结局被当成无事件 | 4、5、12 |
| 3 | 模型是什么？剂量–疗效/毒性单调吗？ | 隐含疗效单调性；靶向药平台 | 3、7、9 |
| 4 | 先验从哪来？有效样本量多少？ | 病态先验；小样本被先验支配 | 3、4 |
| 5 | 可接受性标准是什么？ | 没有毒性上限/疗效下限；拓展队列无门控 | 4、6、8 |
| 6 | 下一队列的决策规则是什么？ | 3+3 的歧义；无停止规则 | 2、4、8、10、11 |
| 7 | 何时停止？停止后怎么办？ | 无效仍继续；毒性过强才停 | 4、5、12 |
| 8 | 模拟评估哪些运行特性？ | 只看单次路径；以个例代替分布 | 全书 |

**三类数字，别混在一起**：

- **原书数据/表格**：逐格照录并注明印刷页（如 Table 1.3、1.4、1.5）。
- **教学复算**：用书中模型/先验自己算，可能与书中实现有差异（如本讲的 logistic 网格）。
- **教学构造**：为了让概念可操作而编的数字或模拟，必须标“教学构造，非原书数据”。

**这一章没有证明什么**：它没有证明 EffTox 一定优于 CRM（表 1.3 的四个情景是作者选的，不是随机抽样）；没有证明 3+3 在任何场景都错（在资源极有限、疗效无法早期观察的场景，它仍可能是现实选择）；也没有给出监管可接受的样本量公式。它证明的是：**当疗效与毒性都能较快观察时，“只看毒性”的决策规则会系统性地丢失信息，并可能在药物无效时让患者暴露于毒性。**

## 练习

<div class="exercise">
<div class="ex-num">练习 1.1　表 1.1 的歧义</div>
<p>一项 3+3 试验按表 1.1 执行：剂量 1 为 0/3，剂量 2 为 0/3，剂量 3 为 1/3；于是按规则在剂量 3 再加 3 例，结果为 1/3，累计 2/6。试验降到剂量 2，再治疗 3 例，结果为 0/3，剂量 2 累计 0/6。此时按表 1.1，应该继续在剂量 2 治疗 3 例，还是停止并宣布剂量 2 为 MTD？如果继续，剂量 2 可能出现 0–3/9 例 DLT；对每种可能，表 1.1 规定了什么？</p>
<details><summary>展开答案</summary>
<div>
<p>表 1.1 没有规定。它只写了“MTD 是 6 例中 DLT 不超过 1 例的最高剂量”，但没有给出“累计 0/6 后是否再治 3 例”的停止规则；也没有给出 9 例中 0、1、2、3 例 DLT 时各自的决策。这正是作者说 3+3 “不完整”的第三个例子。完整规定需要像表 1.2 那样，把每种累计模式（0/3+0/3、0/3+1/3、0/3+2/3、1/3+1/3 等）对应的决策写清楚，并规定通用规则（不重新递增、最低/最高剂量的边界、低一级不足 3 例时补足）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.2　分母不同，含义不同</div>
<p>表 1.1 左栏写“≥2”。请分别解释 2/3、2/6、2/9 例 DLT 的含义，并说明为什么同一个“2”在三者中不是同一件事。若方案只写“≥2 就停止递增”，执行者可能做出哪些不同决定？</p>
<details><summary>展开答案</summary>
<div>
<p>2/3 = 3 例中 2 例毒性；2/6 = 6 例中 2 例（累计 33%）；2/9 = 9 例中 2 例（累计 22%）。分母不同，毒性概率的估计与不确定性完全不同：2/3 很强地提示该剂量过毒，2/9 则可能只是小样本波动。若只写“≥2”，执行者可能把 2/6 当作“已经 2 例，停止”，也可能认为“6 例中 2 例还可以再观察”，还可能把 2/9 当成“2 例，停止”。这就是表 1.1 的第二处歧义；完整规定必须写清分母与累计模式。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.3　CRM 的目标与隐含假设</div>
<p>某 CRM 的骨架为 $(p_1,\ldots,p_5)=(.10,.20,.35,.40,.45)$，目标 $\pi_T^*=.30$，当前数据使后验均值毒性概率为 $(.08,.18,.31,.42,.50)$（<strong>教学构造的数值</strong>，不是原书数据）。下一队列应选哪个剂量？若医生问“为什么不选毒性更低的 d1，甚至不治疗”，应怎样解释 CRM 的隐含假设？如果该药的疗效曲线在 d3 达到平台，d4/d5 不再改善疗效，CRM 的行为会有什么问题？</p>
<details><summary>展开答案</summary>
<div>
<p>下一队列选后验均值最接近 .30 的剂量：|.31−.30|=.01 最小，所以选 d3。不能选 d1 的理由不是“毒性越低越好”，而是 CRM 假设存在一个随剂量增加的疗效结局；目标 .30 是在“可接受毒性”与“期望疗效”之间的折中。若疗效在 d3 达到平台，d4/d5 只增加毒性而不增加疗效，CRM 仍可能因为 d4/d5 的毒性后验均值接近 .30 而选择它们，造成不必要毒性；这正是“只看毒性”的失效情形，需要 Ⅰ–Ⅱ 期设计或非单调模型（第 7、9 章）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.4　情景 4 的算术与伦理</div>
<p>用表 1.3 的情景 4 回答：(a) 3+3A 选 d1、d2、d3 的百分比合计是多少？3+3B 呢？(b) CRM 选 d3 的百分比是多少？d3 的真实疗效与毒性分别是多少？(c) EffTox 不选任何剂量的百分比是多少？停止前平均治疗多少例？(d) 用这些数字说明“忽略疗效”的伦理论点。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 3+3A：18+38+27=83%；3+3B：15+32+38=85%。(b) CRM 选 d3 为 77%；d3 的真实 $\pi_E=.04$、$\pi_T=.30$。(c) EffTox 不选任何剂量 93%，停止前平均治疗 22 例。(d) 药物在所有剂量都基本无效（$\pi_E\leq.07$），但 3+3 仍有 83%–85% 的概率选 d1–d3；CRM 因 d3 的毒性恰为目标 .30 而 77% 选它（正文 p.15 叙述为 64%，表 1.3 为 77%；以表为准），且没有无效性停止规则，几乎治疗全部 60 例，平均 16 例出现毒性。相反，EffTox 的疗效下限与权衡规则使 93% 的试验提前停止，避免大量无效暴露。这说明“只看毒性”不是中性的技术选择，而是有伦理后果的决策规则。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.5　构造一个“成功相同”的四格表</div>
<p>表 1.5 中 d1/d2 的 $\Pr(\text{success})=.25$、$\pi_T=.30$，但 $\pi_E$ 从 .30 变到 .50。请你构造第三个剂量 d4，使 $\Pr(\text{success})=.25$、$\pi_T=.30$，但 $\pi_E=.40$。写出四个联合概率，并说明这说明了什么。</p>
<details><summary>展开答案</summary>
<div>
<p>设 $p(1,0)=.25$（成功固定），$p(1,1)=\pi_E-.25=.15$，$p(0,1)=\pi_T-.15=.15$，$p(0,0)=1-.25-.15-.15=.45$。四格为 (.45,.25,.15,.15)，$\pi_E=.40$、$\pi_T=.30$、success=.25。它与 d1/d2 的成功和毒性都相同，但疗效不同；差别仍然藏在 (1,1)。这说明“成功”这个一维指标不能区分不同数量的“有效但有毒性”患者；只看它做剂量决策会漏掉关键信息。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.6　从 Ⅰ 期到 Ⅱ 期的毒性算术</div>
<p>某 Ⅰ 期选出的 MTD 真实 $\pi_T=.40$。随后用 Simon 两阶段设计，第一阶段 37 例，$p_0=.05$、$p_1=.20$、Ⅰ/Ⅱ 类错误均 .10。(a) 第一阶段预计多少例毒性？(b) Simon 设计有没有毒性停止规则？(c) 研究者可能面临什么伦理问题？(d) 一个合理的 Ⅰ–Ⅱ 期设计应怎样避免这个问题？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $37\times.40=14.8$，约 15 例。(b) 标准 Simon 设计只根据疗效应答数设停止界值，不含毒性规则。(c) 在观察到远少于 37 例时，毒性可能已经高到伦理上必须停止，但继续按 Simon 设计入组又不符合“安全性是任何临床试验都必须重视的问题”。研究者可能被迫违背方案，且之后“该用哪个剂量”没有规定。(d) Ⅰ–Ⅱ 期设计在同一个规则里设毒性上限与疗效下限：若毒性后验超过上限或疗效后验低于下限，就提前停止；这样既不会把患者暴露于过毒剂量，也不会在药物无效时继续。EffTox 是第 4 章的例子。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.7　迟发结局的时间线</div>
<p>用 1.3.5 的 28 天例子：前三例在第 5、20、40 天入组。(a) 1 号患者在治疗开始后第 17 天出现毒性，研究第几天可知 $Y_T=1$？(b) 1、2、3 号的 $Y_E$ 分别最早在第几天可判定？(c) 若 4 号在研究第 60 天到达，能否用前三例的完整疗效数据选剂量？(d) 列出至少两种处理办法及其代价。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 第 $5+17=22$ 天。(b) 1 号第 $5+28=33$ 天；2 号第 $20+28=48$ 天；3 号第 $40+28=68$ 天。(c) 不能；第 60 天时 3 号的疗效尚未到第 68 天，$Y_E$ 仍不可判定。(d) 办法一：让 4 号按起始剂量治疗（或按当前推荐剂量治疗），代价是可能错过更优剂量/承担未知毒性；办法二：让 4 号等待到第 68 天，代价是延误治疗，可能不可行或伦理上不宜；办法三：拒绝入组，代价是患者失去试验治疗机会且临床问题未解决；办法四：用 2–4 例的灵活队列，按当前数据做部分自适应。第 5 章会给出正式的缺失数据/事件时间方法。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.8　拓展队列的算术与决策</div>
<p>表 1.4 的 Ⅰ 期数据在 MTD=30 处为 1/6。若在 MTD 上开展 10 例拓展队列，最先 3 例出现 2 例毒性。(a) 累计毒性是多少？(b) 若按方案继续到 10 例，最终 7/10 例毒性，累计是多少？(c) 若降到低一级，此后应用什么规则？(d) 为什么作者说“固定拓展队列”在实践中非常愚蠢？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $1/6+2/3=3/9$。(b) $1/6+7/10=8/16$，即 50%。(c) 方案没有规定；需要一个贯穿始终的序贯自适应规则（例如 CRM/EffTox 的后验决策），否则“降到低一级”之后每一步仍是主观决定。(d) 因为它假定“所选 MTD 安全”，但 2/3 的早期毒性已经反驳了这个假定；继续按方案会让更多患者暴露于 50% 毒性，停止又缺少后续规则。固定拓展队列没有明确的最优性准则，无法给出界定清晰的决策；合理的序贯设计则可以在每个队列用同一准则更新。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.9　剂量与方案</div>
<p>总剂量 $d$ 固定，考虑四种给药方案与五个剂量。(a) 共有多少个（剂量，方案）方案？(b) 为什么不能假定“剂量越高，疗效/毒性一定越高”能直接跨方案成立？(c) 若只猜一个方案、只找剂量，可能付出什么代价？(d) 第 11 章会怎样处理这个问题？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $4\times5=20$ 个。(b) 方案改变给药时点/间隔/持续时间，峰浓度、暴露时间、累积毒性都可能改变；同一总剂量在不同方案下对 $(Y_E,Y_T)$ 的分布可以完全不同，因此跨方案没有单调性保证。(c) 若猜中的是较差方案，即使剂量选对，也可能得到较差的疗效/毒性组合，把有前景的药推向失败；而且方案一旦成为惯例，后续很难再研究替代方案。(d) 第 11 章把 $(\text{剂量},\text{方案})$ 作为一个 regime 联合建模，在二维/多维方案空间中用序贯决策同时优化，而不是先猜方案再找剂量。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.10　异质性与稀疏格子</div>
<p>三个预后亚组 × 两个生物标志物取值 = 6 个 $Z$ 组；五个剂量。若 $Z$ 组概率为 $(.12,.30,.18,.08,.20,.12)$，60 例试验的期望亚样本量是多少？为什么 30 个 $(d,Z)$ 组合会非常稀疏？这对 $d^{opt}(Z)$ 的估计意味着什么？在实施上还要注意哪两件事？</p>
<details><summary>展开答案</summary>
<div>
<p>期望亚样本量为 $60\times(.12,.30,.18,.08,.20,.12)=(7.2,18,10.8,4.8,12,7.2)$，约 $(7,18,11,5,12,7)$。每个亚组还要分到 5 个剂量，平均每个 $(d,Z)$ 组合只有 1–3 例，很多组合没有数据。因此 $d^{opt}(Z)$ 不能靠每个格子单独估计，必须依赖模型/先验从相邻 $(d,Z)$ 组合借用强度；数据本身对个体化函数的支持很弱。实施上要注意：生物标志物评估必须足够快（不能延误治疗），且评估必须足够准确（误分类会把患者分到错误剂量）；多个标志物还会导致参数化不可收拾。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| phase I–II design | Ⅰ–Ⅱ 期设计 | 在同一试验的序贯决策中同时使用疗效与毒性 |
| conventional paradigm | 传统范式 | Ⅰ 期找 MTD、Ⅱ 期看疗效、Ⅲ 期确证的三段式 |
| dose-limiting toxicity (DLT) | 剂量限制毒性 | 定义剂量是否可耐受的关键毒性事件 |
| maximum tolerated dose (MTD) | 最大耐受剂量 | 传统 Ⅰ 期的目标剂量；不等于最优生物学剂量 |
| dose level | 剂量水平 | 预先指定的离散剂量 $d_1<\cdots<d_J$ |
| cohort | 队列 | 同时或相继接受同一剂量决策的一组患者 |
| 3+3 algorithm | 3+3 算法 | 按固定升降规则在 3 人队列中寻找 MTD 的一族决策规则 |
| continual reassessment method (CRM) | 持续重评估法 | 用模型后验逐队列更新剂量–毒性曲线的 Ⅰ 期设计 |
| skeleton | 骨架 | CRM 预先固定的剂量–毒性概率 $(p_1,\ldots,p_J)$ |
| target toxicity probability | 目标毒性概率 | CRM 希望选中的剂量所对应的 $\pi_T^*$ |
| dose admissibility | 剂量可接受性 | 同时满足毒性上限与疗效下限的剂量资格 |
| trade-off function | 权衡函数 | 把 $(\pi_E,\pi_T)$ 映射成一个偏好分数的函数 |
| EffTox | 疗效–毒性权衡设计 | 用疗效/毒性与权衡等值线选剂量的 Ⅰ–Ⅱ 期设计 |
| expansion cohort | 拓展队列 | 在选定 MTD 上额外治疗的一批患者；常缺少设计 |
| phase II–III design | Ⅱ–Ⅲ 期设计 | 把筛选与确证合并在一个试验中的设计 |
| generalized power | 广义检验效能 | 先正确选出、再在最终比较中正确认定最佳治疗的概率 |
| Simon two-stage design | Simon 两阶段设计 | 基于二元疗效、带第一阶段停止规则的 Ⅱ 期设计 |
| success event | “成功”事件 | $(Y_E,Y_T)=(1,0)$，有效且无毒 |
| joint probability | 联合概率 | $\Pr(Y_E=a,Y_T=b)$ |
| marginal probability | 边际概率 | $\pi_E=\Pr(Y_E=1)$、$\pi_T=\Pr(Y_T=1)$ |
| progression-free survival (PFS) | 无进展生存期 | 从治疗到疾病进展或死亡的时间 |
| overall survival (OS) | 总生存期 | 从治疗到死亡的时间 |
| TITE-CRM | 时间–事件 CRM | 用右删失毒性时间处理迟发毒性的 CRM 推广 |
| total toxicity burden (TTB) | 总毒性负荷 | 对多种毒性/严重度加权后的综合毒性指标 |
| BMA-CRM | 贝叶斯模型平均 CRM | 对多个骨架做模型平均，提高 CRM 稳健性 |
| late-onset outcome | 迟发性结局 | 在入组后较晚才能观察到的疗效或毒性 |
| accrual rate | 入组速率 | 单位时间内新入组患者数；决定“等待结局”是否可行 |
| schedule | 给药方案 | 给药的时点、间隔、持续时间；与剂量是两个维度 |
| dose–schedule regime | 剂量–方案 | $(\text{剂量},\text{方案})$ 的组合 |
| patient heterogeneity | 患者异质性 | 治疗效应随预后协变量/生物标志物不同而变化 |
| biomarker | 生物标志物 | 用于分层或预测治疗效应的可测量特征 |
| prognostic covariate | 预后协变量 | 与疾病结局相关、但不一定预测治疗效应的变量 |
| personalized dose | 个体化剂量 | 由协变量映射到剂量的函数 $d^{opt}(Z)$，不是一个固定数 |
| utility | 效用 | 把不同结局映射成一个数值的偏好函数 |
| operating characteristics (OCs) | 运行特性 | 模拟得到的正确选择率、样本量、暴露、停止率等 |
| simulation study | 模拟研究 | 在多个真值情景下重复生成试验，评估设计行为 |
| prior distribution | 先验分布 | 观察数据前对模型参数的分布 |
| posterior mean | 后验均值 | 参数/概率在数据后的条件期望 |
| credible interval | 可信区间 | 贝叶斯后验概率区间；不是频率学置信区间 |
| monotonicity assumption | 单调性假定 | 疗效/毒性随剂量增加而增加；CRM 的隐含前提 |

## 易错点

1. **把 MTD 当成“最优剂量”。** MTD 是“毒性可接受”的上界，不是疗效最大的剂量；在靶向药、免疫治疗中，最优剂量可能远低于 MTD。第 9 章会专门讲非单调剂量–疗效。
2. **把 3+3 当成一个统计模型。** 3+3 是决策规则，没有明确的似然、先验或最优性准则；它甚至不完整。说“3+3 估计了 MTD 的毒性概率”会误导；它只是按计数规则选了一个剂量。
3. **忽略“≥2”的分母。** 2/3、2/6、2/9 不是同一件事；读方案时必须看累计例数与累计毒性数，不能只看分子。
4. **把“只看毒性”当成中性选择。** 它隐含“疗效随剂量增加”的假设；若该假设不成立（平台、非单调），剂量探索就失去意义。
5. **用“成功=(1,0)”做剂量探索。** 它把 (1,1)、(0,0)、(0,1) 都当失败，抹掉了“有效但有毒性”与“无毒但无效”的区别；表 1.5 是最小反例。
6. **把 95% 可信区间当成治疗效应区间。** 表 1.4 的区间是 $\pi_T(d)$ 的后验区间，不是“MTD 的疗效置信区间”，也不是“下一个患者毒性概率的预测区间”。
7. **把拓展队列当成有设计的研究。** 只规定样本量的拓展队列不是 Ⅱ 期设计；它没有停止规则、没有决策准则，出了问题只能事后解释。
8. **把剂量与给药方案混为一谈。** 固定总剂量不等于固定方案；方案改变可以改变 $(Y_E,Y_T)$ 的联合分布，且跨方案没有单调性保证。
9. **把“个体化剂量”理解成“给每个亚组一个固定剂量”。** 它是一个函数 $d^{opt}(Z)$；在稀疏格子上，它严重依赖模型与先验，不能把每个 $(d,Z)$ 格子当成独立估计。
10. **把模拟中的“真值”当成模型参数。** $\pi_{k,j}^{true}$ 是数据生成概率；$\pi_{k,j}(\theta)$ 是模型随机变量。混在一起会误读表 1.3 与后验。
11. **把 Ⅰ–Ⅱ 期理解成“先做 Ⅰ 期，再做 Ⅱ 期”。** 真正的 Ⅰ–Ⅱ 期是同一个序贯规则同时使用疗效与毒性；仅仅把两个试验串起来不构成 Ⅰ–Ⅱ 期设计。

## 原书问题记录

1. **p.16 的 $\pi_T(20,\theta)$ 与 MTD 不一致。** 原文说“the 95% posterior ci for $\pi_T(20,\theta)$ at the MTD runs from .00 to .54”。但本例 MTD=30；按表 1.4，剂量 30 的区间是 .02–.56，而 .00–.54 是剂量 20 的区间。读者以表 1.4 为准；这句话可能是笔误。已记入 `README.md` 与 `progress.json`。
2. **表 1.3 的行和 99–101。** 这是百分比四舍五入，不是错误；读表时不要强行凑成 100。`code/chapter-01.R` 已逐行核对并打印行和。
3. **图 1.1 的 logistic 区间复算差异。** 按书中写出的先验 $\alpha\sim N(1,1000)$、$\log\beta\sim N(1,10)$ 做网格积分，得到的下界（.000、.003、.032、.056）低于书中（.00、.02、.09、.16）。这可能是先验参数化、MCMC 实现或数值方法差异；本讲把书中值与本机复算并列，不声称逐位复现。
4. **译本 `chapter04.html` 的 6 个 `<figure>` 不是 6 张不同的正文图。** 其中 5 个是 Table 1.1–1.5 的图片版，1 个是 Figure 1.1；所以本章的“6 图/5 表”是按标签计数得到的，实际正文图只有 Figure 1.1 一张。教程按“表 1.1–1.5 重画为 HTML 表 + Figure 1.1 重画为图 1.2”处理，不把表格图片当独立图。
5. **p.15 的 CRM 百分比与表 1.3 不一致。** 情景 4 的正文说 CRM“chooses d3 ... 64% of the time”，但表 1.3 的 CRM 行给出 77%。两者都照录；本讲以表 1.3 为准，并把正文值保留在问题记录中，避免读者以为讲义算错。

## 复习清单

- [ ] 能说出传统 Ⅰ、Ⅱ、Ⅲ 期各自的目标与常用设计
- [ ] 能解释“Ⅰ 期只看毒性”隐含的疗效单调性假设
- [ ] 能写出 CRM 的骨架、幂模型 (1.1)、似然与后验均值
- [ ] 能说出 CRM 三步决策与两条安全规则
- [ ] 能解释 $\pi_T^*=.30$ 为什么不是“毒性越低越好”
- [ ] 能说出 3+3 的三处不完整（MTD 不存在、≥2 无分母、无停止规则）
- [ ] 能说出 3+3 的两个共同缺陷（短记忆、小样本）
- [ ] 能区分 3+3A 与 3+3B 在 2/6 时的不同选择
- [ ] 能读出表 1.3 四个情景的关键百分比
- [ ] 能解释 EffTox 的权衡函数与两条可接受性门控
- [ ] 能用 beta 后验复算表 1.4 左栏，并解释交集 .08–.54
- [ ] 能解释 logistic 区间为什么变窄、但仍不能区分 d20/d30
- [ ] 能用表 1.5 说明“成功=(1,0)”的谬误
- [ ] 能写出 $\pi_E=\pi(1,1)+\pi(1,0)$ 与 $\pi_T=\pi(1,1)+\pi(0,1)$
- [ ] 能解释 (1,1) 为什么既好又坏
- [ ] 能复述 Ⅰ 期→Ⅱ 期的毒性算术（37 例、约 15 例毒性）
- [ ] 能说出 Ⅰ–Ⅱ 期无效性停止规则的作用
- [ ] 能画出迟发结局的时间线（33/48/68 天）
- [ ] 能列出处理“新患者早到”的至少三种办法及代价
- [ ] 能解释拓展队列的谬误与 8/16（50%）的例子
- [ ] 能说出“剂量–方案”两个维度与 20 个组合
- [ ] 能解释 $d^{opt}(Z)$ 为什么是函数、为什么稀疏
- [ ] 能说出三类数字（原书/复算/教学构造）的标注规则
- [ ] 能说出下一讲的主题与位置

> **下一讲**：[第 2 章　Ⅰ–Ⅱ 期范式](02-phase-i-ii-paradigm.html) —— 把本章的问题清单变成一般结构：治疗方案、临床结局、序贯自适应、风险–获益权衡、黏性与自适应随机化，以及模拟作为设计工具。
