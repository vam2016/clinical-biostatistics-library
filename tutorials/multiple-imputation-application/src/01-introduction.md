# 第 1 章　引言

## 学习目标

读完这一讲，你应该能够：

1. 区分单元无反应与条目无反应，并说明为什么本书主要处理后者。
2. 用一句话说明「缺失数据机制」是什么，以及为什么它不能被观测数据确证。
3. 写出单调缺失模式的定义，并判断一个缺失模式是否单调。
4. 用记号 $Y_{i,O}$、$Y_{i,M}$、$R_i$ 表示一个缺失数据问题。
5. 分别写出 MCAR、MAR、MNAR 的条件，并各举一个例子。
6. 解释「可忽略性」为什么是相对于某个分析而言的，而不是数据的固有属性。
7. 说明 MAR 下为什么可以用观测数据的条件分布识别未观测数据的条件分布。
8. 判断缺失响应、缺失协变量、两者都缺失时，完整记录回归分别在什么机制下有效。
9. 解释「机制里包含哪些变量」比「哪个变量有缺失」更决定完整记录分析是否有偏。
10. 说明优势比的对称性为什么能让某些完整记录分析在更宽的机制下仍然有效。
11. 说出子样本可忽略似然的基本思想。
12. 给定一个实际数据集，列出检查缺失模式、描述缺失机制、判断完整记录分析风险的基本步骤。

## 先修检查

- **回归与最小二乘**：会写 $Y=\beta_0+\beta_1X+\varepsilon$，知道 $\hat\beta$ 的含义。若不熟，先复习任何一本回归教材的前两章。
- **条件分布与条件期望**：理解 $f(Y\mid X)$、$E(Y\mid X)$，知道「给定 $X$ 后 $Y$ 与 $R$ 独立」是什么意思。
- **概率的乘法公式**：$f(Y,R)=f(Y)f(R\mid Y)=f(R)f(Y\mid R)$。本章的机制分类与选择模型/模式混合模型都靠它。
- **logistic 回归**：知道 logit 链接与 odds ratio；本章用 logistic 回归描述「是否缺失」。
- **R 基础**：会读 `lm()` 输出，会用 `subset=`。本章的 R 复算只用到 base R。

缺先修时，先记住一句话：**本章不要求你会填补，只要求你能判断「哪些分析在什么假定下才配叫有效」。**

---

## 1.1 缺失数据的原因

所有数据集都可以看成「单位 × 条目」的表：横断面问卷里单位是人、条目是各题；家户调查里单位是家户；纵向研究里单位通常是人、条目是各次测量。单位是数据的最高层，除特别说明外，不同单位之间独立。

在这个框架里区分两类缺失：

- **单元无反应（unit non-response）**：某个单位的所有条目都缺失，例如整份问卷没交、整只俑像丢失。
- **条目无反应（item non-response）**：单位提供了部分信息，但某些条目缺失，例如问卷只填了一半、俑像头部损坏。

两者的统计问题在原则上相同，MI 都可以处理；本书的重点是条目无反应。

> **作者观点**：缺失数据的分析首先是一个「为什么缺」的问题，而不是「用什么算法补」的问题。算法只有在关于缺失机制的假定下才可能产生有效推断。

### 1.1.1 缺失机制是「第二层抽样」

可以把缺失机制想成抽样的第二阶段：第一阶段从总体抽到样本；第二阶段是数据收集过程，它作用在我们本来要收集的完整数据上，留下一副部分观测的数据集。

这个类比有两个直接后果：

1. **只看数值本身无法推断**。给你一张只有数值的表，你可以算均值、跑回归，但不知道数据是怎么来的，就不能宣称推断有效。缺失机制的信息在数值之外。
2. **机制通常不可确证**。观测数据可以与多种机制相容；我们只能排除一些明显不相容的机制，不能证明某一个机制为真。

因此，本章的目标不是「识别真实机制」，而是：**在若干可能的机制下，判断一个具体分析是否有效；对可能不稳健的结论，做敏感性分析。**

## 1.2 三个贯穿全书的例子

### 1.2.1 官员俑陈列（示例 1.1）

图 1.1 是香港新界一位高级官员宅邸门面的局部，也是本书封面图案。假设我们关心俑像的数量、身高、面部特征与服饰：

- 整尊俑像缺失 = 单元无反应；
- 俑像头部损坏、只能看到身体 = 条目无反应。

若关心「头部特征的平均值」，缺失的头部就是未观测值；若关心「服饰与头饰的关系」，则身体上的服饰仍提供信息。这个例子反复提醒：**同一个数据集，对不同分析问题，缺失的严重程度不同。**

### 1.2.2 青少年队列研究（示例 1.2）

英格兰与威尔士青少年队列研究（YCS）调查 16–17 岁离校学生。本书使用 1984–2002 年五个队列的调和数据（UK Data Archive SN 5765），关注第 11 学年成绩（GCSE）与社会分层变量的关系。

书中的缺失模式表显示：55,145 条完整记录，8,934 人只有部分信息；缺失主要集中在父母职业，GCSE 成绩、族裔、性别与队列也有少量缺失。这个例子用于说明：

- 缺失模式不是单调的，变量无法重排成单调结构；
- 主要缺失变量是父母职业，而它的缺失与 GCSE 成绩、族裔有关；
- 完整记录分析会丢掉近 9 千人的部分信息，而且这部分人不是随机的。

### 1.2.3 哮喘试验（示例 1.3）

一项五臂随机双盲试验比较布地奈德 200、400、800、1600 mcg 与安慰剂，共 473 名慢性哮喘患者，随访 12 周。本书只看安慰剂与最低剂量组，结局是第 12 周 FEV₁（一秒用力呼气容积，升）。

剔除 3 名中途间断参与的患者后，每组 90 人；第 12 周仍留在试验中的，安慰剂组 37 人、低剂量组 71 人。若假定第 12 周 FEV₁ 在给定治疗组下为 MAR，则两组观测均值之差为

$$
2.23-2.05=0.18\ \text{升}.
$$

这个例子将贯穿缺失模式、敏感性分析与纵向填补：**缺失比例在两组明显不同**，所以同一套 MNAR 假定对两组的影响也不同。

## 1.3 缺失模式

在正式分析前，先看缺失模式。实际项目中，检查模式常常能发现数据管理问题：书中提到，一位同事通过检查缺失问卷的模式，发现一整批问卷被落在搬家时的纸箱里，找回后补录了数据。

### 1.3.1 单调缺失

设 $p$ 个变量可以重新排序。若对每个单位 $i$：

1. 只要单位 $i$ 在变量 $j$（$j=2,\ldots,p$）上被观测，它就在所有 $j'<j$ 上被观测；
2. 只要单位 $i$ 在变量 $j$ 上缺失，它就在所有 $j'>j$ 上缺失；

则称缺失模式是**单调的（monotone）**。

纵向研究是单调模式的典型场景：单位要么随访到失访，要么随访到研究结束。单调模式与「中途缺失、后来又回来」的间歇缺失不相容。问卷也可能产生单调模式：受访者从第一题开始逐题作答，到某一题停止。

单调模式之所以重要，是因为它允许序贯填补：先填补缺失最少的变量，再用它填补下一个，依此类推。第 3–5 章的许多算法在单调模式下有闭式或半闭式解。

**YCS 不是单调的**：父母职业、GCSE 成绩等变量的缺失组合无法通过重排变量变成单调结构。**哮喘试验在剔除 3 名间歇缺失患者后是单调的**：患者一旦退出，后续时间点全部缺失。

### 1.3.2 缺失带来的两个问题

缺失数据造成两类后果：

1. **效率损失**：信息变少，估计的方差变大。效率损失的程度**不与缺失比例成正比**，而取决于分析问题。过马路时，来车后半部分被挡住，缺失比例很大，但对「能否安全通过」几乎没有信息损失；估计罕见病患病率时，少量缺失就可能造成很大影响。
2. **偏倚**：完整记录子集可能不代表总体。偏倚的方向与大小取决于缺失机制，也取决于分析模型。

多数软件默认做完整记录分析（complete records analysis），也称完整病例分析（complete case analysis）。它未必错，但它的有效性需要条件；本章余下部分就是把这些条件说清楚。

> **术语**：本书用「完整记录 / 不完全记录」，而不用「完整病例 / 不完全病例」，因为分析单位不一定是人（也可能是家户、学校、俑像）。

## 1.4 推断框架与记号

本书主要采用频率学视角，但 MI 本身是贝叶斯方法，只是在频率学意义上有良好性质。设样本有 $n$ 个单位，单位 $i$ 本来要收集 $p$ 个变量

$$
\mathbf Y_i=(Y_{i,1},\ldots,Y_{i,p})^{\top},\qquad i=1,\ldots,n.
$$

把 $\mathbf Y_i$ 分成观测部分与缺失部分：

$$
\mathbf Y_i=(\mathbf Y_{i,O},\mathbf Y_{i,M}).
$$

对不同单位，$O$ 与 $M$ 对应的变量子集可以不同。若没有缺失，$\mathbf Y_{i,M}$ 为空。

对每个单位与变量定义缺失指示

$$
R_{i,j}=
\begin{cases}
1, & Y_{i,j}\ \text{被观测},\\
0, & Y_{i,j}\ \text{缺失},
\end{cases}
\qquad
\mathbf R_i=(R_{i,1},\ldots,R_{i,p})^{\top}.
$$

缺失机制是给定完整数据时观测指示的条件分布：

$$
f(\mathbf R_i\mid \mathbf Y_i).
$$

这里有一个重要但常被忽略的假定：**缺失值曾经存在**。我们不是因为「这个值根本不存在」而缺失，而是因为没能在正确的时间、地点观测到它。这与因果推断中的反事实不同：缺失值是同一个单位在同一时点的未观测值，不是「如果接受另一种处理会怎样」。

### 1.4.1 MCAR

若

$$
f(\mathbf R_i\mid \mathbf Y_i)=f(\mathbf R_i),
$$

即缺失与观测到的、未观测到的数据都无关，则称数据**完全随机缺失（missing completely at random, MCAR）**。

MCAR 下，观测数据是总体的代表样本；完整记录分析对均值、回归等通常无偏，但信息有损失。

**俑像例子**：若头部缺失与头部特征无关（例如屋顶漏水恰好砸掉一些头），则观测到的头部可以看作头部总体的随机样本；用观测头围估计平均头围无偏，只是不如完整数据精确。

**关键提醒**：MCAR 是「对某个分析而言」的假定，不是数据的固有属性。头饰可能 MCAR，头部缺失却可能与族裔特征有关；换个分析问题，同一个数据集的机制分类可能改变。

### 1.4.2 MAR

若给定观测数据后，缺失指示与未观测数据条件独立：

$$
f(\mathbf R_i\mid \mathbf Y_i)=f(\mathbf R_i\mid \mathbf Y_{i,O}),
$$

则称数据**随机缺失（missing at random, MAR）**。

MAR 不要求「缺失与变量取值无关」。恰恰相反，缺失概率可以依赖该变量本身，只要在给定其他观测变量后，这种依赖被解释掉。

**收入与职业的例子（示例 1.4）**：调查 200 名 A、B 两类职业的员工收入。高收入者更不愿意披露收入，所以边际地看，观测到的收入偏低。但若在职业 A 内部，是否披露与收入无关；在职业 B 内部也无关，则称「收入在给定职业下为 MAR」。

设 $Y_{i,1}$ 为收入、$Y_{i,2}$ 为职业（总是观测）。MAR 给出

$$
f(Y_{i,1}\mid Y_{i,2},R_{i,1}=0)
=f(Y_{i,1}\mid Y_{i,2},R_{i,1}=1)
=f(Y_{i,1}\mid Y_{i,2}).
$$

所以每个职业内部，观测收入与未观测收入同分布。边际收入要用职业分布加权：

$$
\hat\mu=\frac{n_A}{n}\bar y_A+\frac{n_B}{n}\bar y_B.
$$

注意：我们不需要知道「披露概率如何依赖职业」的具体形式，只需要知道「给定职业后，披露与收入无关」。这是 MAR 的实用之处，也是它容易被滥用的地方。

**MAR 的三个要点**：

1. 说「收入是 MAR」不完整；要说「收入在给定职业下是 MAR」。
2. MAR 下，未观测值的条件分布可由观测数据识别；不需要显式写出缺失机制。
3. MAR 本身**不可检验**：检验它需要未观测值，而那些值恰好缺失。

**示例 1.5（MAR 的微妙之处）**：三个变量、所有缺失模式都出现时，如果对所有人用同一个机制，且机制是 MAR 或 MCAR，则它只能是 MCAR。若要坚持 MAR，就必须把数据分成若干组，每组内允许不同的 MAR 机制。这解释了一个常见误解：MAR 不是「一个全局的、简单的机制」，它可以是「每个单位有自己的机制，但每个机制在给定观测后都不依赖未观测值」。

### 1.4.3 MNAR

若机制既不是 MCAR 也不是 MAR，则称**非随机缺失（missing not at random, MNAR）**：

$$
f(\mathbf R_i\mid \mathbf Y_i)\neq f(\mathbf R_i\mid \mathbf Y_{i,O}).
$$

MNAR 下，即使给定观测数据，缺失仍依赖未观测值。推断必须显式指定：

- **选择模型（selection model）**：$f(\mathbf Y,\mathbf R)=f(\mathbf Y)f(\mathbf R\mid \mathbf Y)$；
- **模式混合模型（pattern mixture model）**：$f(\mathbf Y,\mathbf R)=f(\mathbf R)f(\mathbf Y\mid \mathbf R)$。

两者是同一联合分布的两种分解，给定一个通常可以推出另一个，但相互换算往往很麻烦。

**收入 MNAR 的例子（示例 1.6）**：50 人收入为 $\theta_L$，50 人收入为 $\theta_U$；所有低收入者都披露，只有比例 $\pi$ 的高收入者披露。这是模式混合模型。它对应的选择模型是：观测到高收入的概率为 $\pi$，观测到低收入的概率为 1。观测数据只能识别 $\pi\theta_U$ 之类的组合，不能分别识别 $\pi$ 与 $\theta_U$——这就是 MNAR 的不可识别性。

**哮喘的 delta 调整**：设 $\mu_P,\mu_A$ 为两组的真实 12 周均值，$\Delta_P,\Delta_A$ 为各组「观测者均值 − 未观测者均值」。则

$$
\mu_P=\bar y_P^{\text{obs}}-f_P\Delta_P,\qquad
\mu_A=\bar y_A^{\text{obs}}-f_A\Delta_A,
$$

其中 $f_P=53/90$、$f_A=19/90$ 是缺失比例。MAR 对应 $\Delta_P=\Delta_A=0$，治疗效应为 0.18 升。由于安慰剂组缺失更多，$\Delta_P$ 对结论的影响约为 $\Delta_A$ 的 2.8 倍。$\Delta$ 不能由数据估计，这正是第 10 章敏感性分析的起点。

### 1.4.4 可忽略性

若在某个机制假定下，可以构造一个有效分析，而**不需要显式地把缺失机制模型放进似然**，则称该机制在这个分析的意义下是**可忽略的（ignorable）**。

最常见的例子是：在 MAR 加参数相异（distinctness）下做似然或贝叶斯分析。此时观测数据的似然不依赖缺失机制参数，机制可以「忽略」。

但可忽略性不是 MAR 的同义词：

- 完整记录回归在「缺失只依赖协变量」时有效，即使那是 MNAR；
- 优势比在某些「缺失依赖结局」的情形下也可由完整记录有效估计（见 1.6.4）。

所以更准确的说法是：**可忽略性是「机制 + 分析」的组合性质**。讨论一个机制是否可忽略，必须先说清分析是什么。

## 1.5 用观测数据审视假定

虽然机制不能确证，观测数据仍能帮助我们排除一些明显不合理的假定，并为填补模型提供线索。两个基本工具是：

1. **按缺失模式列描述统计**：对完全观测或近似完全观测的变量，按缺失模式看均值、方差、分布。
2. **对缺失指示做 logistic 回归**：把 $R$ 对其观测变量回归，看哪些变量预测缺失，用 ROC 评估区分度。

### 1.5.1 哮喘试验的探索

按退出模式看各次 FEV₁ 均值：安慰剂组中，退出模式 3、4 的基线 FEV₁ 较低，模式 2–4 从基线到末次访视下降；低剂量组模式 1、2 上升约 0.20 升，模式 3 几乎不变，模式 4 明显下降。低剂量组的方差随时间增大，与安慰剂组不同。

这些现象与「缺失依赖治疗与响应」的 MAR 机制相容，但也提示：**末次观测到第一次缺失之间的进一步下降可能触发了退出**，安慰剂组退出后可能转为使用活性药。这属于 MNAR 的怀疑，需要用敏感性分析检查。

### 1.5.2 YCS 的探索

以父母职业是否缺失为 $R$，对 GCSE 成绩、族裔、性别、队列做 logistic 回归：

- GCSE 成绩是最强预测变量（单变量 ROC 约 0.68）；
- 族裔与队列次之，性别较弱；
- 五变量模型的 ROC 约 0.74。

同时，父母职业被观测者的 GCSE 平均约 39 分，缺失者约 28 分；缺失者中 10% 没有 GCSE 成绩（0 分），观测者中只有 3%。

结论：数据与「父母职业在给定 GCSE 成绩、族裔、队列下为 MAR」相容。注意 ROC 只说明「能否区分缺失与观测」，**不说明未观测值与观测值的差异**；即使 ROC 很高，也不能证明 MAR。

> **教学补充**：ROC 高只意味着缺失不是 MCAR（缺失与观测变量有关），并不告诉我们缺失是否依赖未观测值。把「能预测缺失」误当成「MAR 成立」是应用中最常见的逻辑跳跃之一。

## 1.6 缺失机制对回归分析的后果

本节把机制落实到回归。先看线性回归；结论对大多数回归模型（相对风险回归、生存分析）成立，logistic 回归更微妙，见 1.6.4。

### 1.6.1 缺失响应

设模型

$$
Y_i=\beta_0+\beta_1X_i+\varepsilon_i,\qquad
\varepsilon_i\sim N(0,\sigma^2),
$$

$Y$ 部分缺失，$X$ 完全观测且无测量误差。令 $R_i=1$ 表示 $Y_i$ 被观测。在给定 $X_i$ 下，单位 $i$ 对似然的贡献是

$$
\int f(Y_i\mid X_i;\beta)^{R_i}f(R_i\mid Y_i,X_i)\,dY_i.
$$

若 $Y$ 在给定 $X$ 下为 MAR，则 $f(R_i\mid Y_i,X_i)=f(R_i\mid X_i)$，可提到积分外。$R_i=0$ 的单位贡献为

$$
\int f(Y_i\mid X_i;\beta)\,dY_i=1,
$$

对 $\beta$ 没有信息。因此：

> **缺失响应在给定模型协变量下为 MAR 时，完整记录回归是有效且（对 $\beta$）充分的；缺失响应的单位不提供 $\beta$ 的信息。**

这看起来反直觉：大量单位有 $X$ 但缺 $Y$，怎么会没有信息？原因是 $Y\mid X$ 的参数与 $X$ 的边际分布参数分开；$X$ 的均值与方差不对 $Y\mid X$ 的斜率施加限制。

**哮喘例子**：若第 12 周 FEV₁ 在给定治疗组下为 MAR，直接对完整记录拟合

$$
\text{FEV}_{1,12}=\beta_0+\beta_1\,\text{treat}+\varepsilon
$$

可得到治疗效应的有效估计。若再加入基线 FEV₁，且在给定治疗与基线下为 MAR，则完整记录回归仍有效且更有效。这里的关键不是「有没有缺失」，而是「模型是否包含了使 MAR 成立的那些变量」。

若缺失响应是 MNAR，则 $R_i$ 依赖 $Y_i$，上面的积分不能消去，完整记录回归有偏。书中模拟：$n=200$、真模型 $Y=5+X+N(0,4^2)$，当 $Y\ge 15$ 时缺失，完整记录拟合得到 $(\hat\beta_0,\hat\beta_1)=(5.76,0.62)$，而真值为 $(5,1)$。

### 1.6.2 缺失协变量

设 $Y$ 完全观测、$X$ 部分缺失，关心 $Y$ 对 $X$ 的回归。令 $R_i=1$ 表示 $X_i$ 被观测。在完整记录中，

$$
f(Y_i\mid X_i,R_i=1)
=\frac{f(Y_i\mid X_i)f(R_i=1\mid Y_i,X_i)}{f(R_i=1\mid X_i)}.
$$

若 $R_i$ 依赖 $Y_i$，则右端一般不等于 $f(Y_i\mid X_i)$，完整记录回归有偏。具体地：

- **缺失只依赖 $X$**：$f(R_i=1\mid Y_i,X_i)=f(R_i=1\mid X_i)$，条件分布不变，完整记录回归**无偏**，但 $X$ 的范围变窄、效率降低。
- **缺失依赖 $Y$**：无论这是 MAR（给定 $X$ 时依赖 $Y$）还是 MNAR，完整记录回归**有偏**。
- **缺失依赖 $X$ 与 $Y$**：有偏。

书中模拟：把 $X\ge 12$ 设为缺失（只依赖 $X$），完整记录拟合 $(\hat\beta_0,\hat\beta_1)=(5.73,0.86)$，接近真值 $(5,1)$；若 $X$ 在 $Y\ge 15$ 时缺失（依赖 $Y$），拟合为 $(5.46,0.60)$，明显有偏。

> **核心判据**：完整记录分析是否有效，取决于**缺失机制里包含哪些变量**，而不取决于**哪个变量有缺失**。同样是「协变量缺失」，依赖 $X$ 与依赖 $Y$ 的后果完全不同。

### 1.6.3 响应与协变量都缺失

设 $X,Y$ 在给定完全观测的 $Z$ 下为 MAR。对 $Y$ 关于 $X,Z$ 的回归，缺失 $X$ 或 $Y$ 的单位对似然的贡献可以写成对 $f(Y\mid X,Z;\beta)$ 的积分；在 MAR 下，缺失指示不进入积分，完整记录分析无偏。若还有额外变量能预测 $Y$ 或 $X$，把它们放进模型可以找回信息、提高效率。

### 1.6.4 微妙之处 I：优势比

优势比有一个对称性：在 2×2 表中，既可以按行建模（病例对照），也可以按列建模（队列），优势比的估计与推断相同。Bartlett 等（2015a）指出，这种对称性使优势比在更宽的缺失机制下仍可由完整记录有效估计。

设结局 $Y$ 的缺失只依赖 $Y$ 本身（MNAR），而暴露 $X$ 完全观测。通常我们会认为 logistic 回归 $Y\sim X$ 的系数有偏；但优势比的对称性意味着它等同于「暴露对结局的 logistic 回归」，而在那个方向上看，$Y$ 的缺失是协变量缺失，且机制只依赖 $Y$ 这个「协变量」自身——由 1.6.2 的判据，完整记录有效。

更一般地：若缺失依赖 $Y$ 与 $Z$，则 $X$ 对 $Y$ 的优势比仍可由完整记录有效估计；若缺失依赖 $Y,X,Z$，则一般有偏。书中用 20,000 条模拟数据和七种情景验证了这一点（表 1.9、1.10）。

> **注意**：这是优势比与 logistic 链接的特殊性质，不是所有回归系数都享有。线性回归与 probit 回归只有一阶近似；当 $|\rho|<0.75$ 时，$X$ 的系数偏倚较小，但 $Z$ 的系数偏倚可能很大。

### 1.6.5 对线性回归的启示

把 1.6.4 的结果用到线性回归：若缺失依赖 $Y$ 与 $Z$，完整记录回归中 $Z$ 的系数偏倚最大，$X$ 的系数偏倚较小但不为零。这给应用者一个非正式的检查：**MAR 分析（例如 MI）得到的系数，与完整记录分析相比，变化最大的往往是缺失机制所涉及的那些协变量**。若变化方向与机制预期不符，要回头检查填补模型。

### 1.6.6 微妙之处 II：子样本可忽略

Little 与 Zhang（2011）提出**子样本可忽略似然（sub-sample ignorable likelihood）**。设数据有四种缺失模式，其中：

- 模式 2 内，$X,Y$ 的缺失为 MAR；
- 模式 3 内，$W$ 的缺失为 MNAR，但机制不依赖 $Y$。

若关心 $Y$ 对 $X,W,Z$ 的回归：

- 用全部数据做 MAR 分析无效，因为模式 3 是 MNAR；
- 只用完整记录也无效，因为模式 2 的缺失机制包含响应；
- 但只用模式 1 与模式 2 的数据，机制是 MAR，因此在该子样本上做 MI 或似然分析有效。

这本质上是**部分似然**：把 MNAR 的那一部分数据暂时放在一边，只要剩余部分的机制可忽略，推断仍然有效。它说明：不必因为数据中有一部分 MNAR，就放弃全部数据；关键是找到机制可忽略的子样本。

### 1.6.7 小结：完整记录分析何时有效

| 缺失情形 | 缺失机制 | 完整记录回归 |
|---|---|---|
| 响应 $Y$ 缺失 | 给定模型协变量为 MAR | 有效（且对 $\beta$ 充分） |
| 响应 $Y$ 缺失 | MNAR | 有偏 |
| 协变量 $X$ 缺失 | 只依赖 $X$ | 无偏，但效率降低 |
| 协变量 $X$ 缺失 | 依赖 $Y$（MAR 或 MNAR） | 有偏 |
| 协变量 $X$ 缺失 | 依赖 $X$ 与 $Y$ | 有偏 |
| $X,Y$ 都缺失 | 给定 $Z$ 为 MAR | 对 $Y\sim X,Z$ 有效 |
| 优势比 | 缺失依赖 $Y$ 与 $Z$，不依赖 $X$ | 对 $X$ 的优势比有效 |

记忆口诀：**看机制里有哪些变量，不要只看哪个变量缺。**

## 教学补充：为什么先学机制，再学 MI

MI 的软件很容易跑：一行 `mice()` 就能产出 20 个完整数据集。但 MI 的有效性依赖两个层次：

1. **机制层**：MAR（或某个明确的 MNAR 假定）是否可信？若机制是 MNAR，MAR 下的 MI 会有偏，而且偏倚不会因为 $M$ 增大而消失。
2. **模型层**：填补模型是否包含了实质模型中的变量、交互与非线性？若没有，即使机制是 MAR，填补模型也可能不相容（第 2、6 章）。

所以本章不是「背景介绍」，而是后面所有讲次的检查表。每当你看到一个 MI 分析，先问：

- 缺失模式是什么？单调还是任意？
- 作者声称的机制是什么？依赖哪些变量？
- 这些变量是否都在填补模型里？
- 有没有敏感性分析？若没有，结论对 MNAR 的稳健性未知。

---

## 交互演示

### 图 1.1　收入、职业与 MAR：边际估计为什么有偏

```html
<div class="viz" data-viz id="viz-01-income">
  <div class="viz-head">
    <p class="viz-title">图 1.1　收入、职业与 MAR：边际估计为什么有偏</p>
    <p class="viz-sub">教学构造：两类职业各 100 人，收入分别为 N(60,5²) 与 N(30,5²)。在职业内部，是否披露与收入无关（MAR）；但两类的观测率不同。灰色 × 是模拟中已知、分析中不可见的收入。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v1-strength">两职业观测率差异 <output id="v1-strength-out">1.0</output></label>
        <input type="range" id="v1-strength" min="0" max="1" step="0.05" value="1">
      </div>
    </div>
    <div id="v1-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v1-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>职业 A 观测</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>职业 B 观测</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>未观测（教学可见）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>真实组均值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v1-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var slider = document.getElementById("v1-strength");
    var out = document.getElementById("v1-strength-out");
    var read = document.getElementById("v1-readout");

    var n = 200, data = [];
    for (var i = 0; i < n; i++) {
      var z = P.qnorm((i + 0.5) / n);
      var job = (i % 2 === 0) ? 1 : 2;
      var inc = (job === 1 ? 60 : 30) + 5 * z;
      var u = (i * 0.618033988749895) % 1;
      data.push({ i: i, job: job, inc: inc, u: u,
                  jit: (((i * 37) % 100) / 100 - 0.5) * 0.42 });
    }

    function mean(arr) { return arr.reduce(function (a, b) { return a + b; }, 0) / arr.length; }

    function draw() {
      var s = +slider.value;
      out.textContent = s.toFixed(2);
      var pA = 0.9 - 0.55 * s, pB = 0.9;
      var obsA = [], obsB = [], miss = [], allObs = [];
      for (var i = 0; i < data.length; i++) {
        var d = data[i];
        var p = d.job === 1 ? pA : pB;
        d.obs = d.u < p;
        if (d.obs) {
          allObs.push(d.inc);
          if (d.job === 1) obsA.push(d.inc); else obsB.push(d.inc);
        } else {
          miss.push(d);
        }
      }
      var mA = mean(obsA), mB = mean(obsB);
      var marg = mean(allObs);
      var strat = 0.5 * mA + 0.5 * mB;

      var chart = new P.Chart(host, {
        height: 360,
        margin: { top: 28, right: 110, bottom: 48, left: 60 },
        xDomain: [0.45, 2.55],
        yDomain: [10, 80],
        xTickValues: [1, 2],
        xFormat: function (v) { return v === 1 ? "职业 A" : v === 2 ? "职业 B" : ""; },
        yLabel: "收入（千英镑）"
      });
      chart.setScales().axes();

      [60, 30].forEach(function (v) {
        chart.hline(v, { color: "var(--series-3)", dash: "5 5" });
      });
      chart.hline(45, { color: "var(--line-strong)", dash: "2 5" });

      for (var j = 0; j < data.length; j++) {
        var d = data[j];
        if (d.obs) {
          chart.dots([[d.job + d.jit, d.inc]], { color: d.job === 1 ? "var(--series-1)" : "var(--series-2)", r: 3.2 });
        } else {
          chart.text(chart.x(d.job + d.jit), chart.y(d.inc), "×", { anchor: "middle", color: "var(--ink-3)", size: 11, opacity: 0.85 });
        }
      }
      chart.text(chart.W - chart.m.right + 6, chart.y(60), "A 真均值 60", { size: 10, color: "var(--series-3)" });
      chart.text(chart.W - chart.m.right + 6, chart.y(30), "B 真均值 30", { size: 10, color: "var(--series-3)" });
      chart.text(chart.W - chart.m.right + 6, chart.y(45), "总体 45", { size: 10, color: "var(--ink-3)" });

      read.innerHTML =
        "真实总体均值 <b>45.0</b>；观测到的边际均值 <b>" + marg.toFixed(2) +
        "</b>（偏倚 " + (marg - 45).toFixed(2) + "）；按职业分层加权 <b>" + strat.toFixed(2) +
        "</b>（偏倚 " + (strat - 45).toFixed(2) + "）。<br>" +
        "A 组观测率 <b>" + (pA * 100).toFixed(0) + "%</b>，B 组 <b>" + (pB * 100).toFixed(0) +
        "%</b>；组内观测率与收入无关，但两组观测率不同，所以边际样本偏向低收入。";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 把滑块拖到 0：两组观测率相同，边际均值与分层均值都接近 45。
2. 把滑块拖到 1：A 组观测率降到 35%，边际均值明显低于 45；分层估计仍然接近 45。
3. 两组内部的观测率都不随收入变化，所以「给定职业，收入为 MAR」成立；**MAR 保护的是条件分布，不是边际分布**。若你的分析只报告边际均值而没有按职业分层，MAR 也救不了你。

### 图 1.2　完整记录回归：机制不同，偏倚不同

```html
<div class="viz" data-viz id="viz-01-reg">
  <div class="viz-head">
    <p class="viz-title">图 1.2　完整记录回归：机制不同，偏倚不同</p>
    <p class="viz-sub">教学构造：真模型 Y = 5 + X + N(0, 2²)，n = 120。切换缺失机制，看真实回归线（绿色虚线）与完整记录拟合线（主色实线）。灰色 × 是模拟中已知、分析中不可见的值。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v1-reg-scenario">缺失机制</label>
        <select id="v1-reg-scenario">
          <option value="mcar">响应 MCAR</option>
          <option value="marx">响应 MAR（依赖 X）</option>
          <option value="mnary">响应 MNAR（依赖 Y）</option>
          <option value="xonly">协变量 X（只依赖 X）</option>
          <option value="xy">协变量 X（依赖 X 与 Y）</option>
        </select>
      </div>
    </div>
    <div id="v1-reg-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v1-reg-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>观测点</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>真实回归</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>完整记录拟合</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>未观测（教学可见）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v1-reg-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var sel = document.getElementById("v1-reg-scenario");
    var read = document.getElementById("v1-reg-readout");

    var n = 120, pts = [];
    for (var i = 0; i < n; i++) {
      var x = P.qnorm((i + 0.5) / n) * 1.4;
      var z2 = P.qnorm((((i * 73) % n) + 0.5) / n);
      var y = 5 + x + 2 * z2;
      var u = (i * 0.7548776662466927) % 1;
      pts.push({ x: x, y: y, u: u });
    }
    function plogis(z) { return 1 / (1 + Math.exp(-z)); }
    function ols(arr) {
      var sx = 0, sy = 0, sxx = 0, sxy = 0, m = arr.length;
      for (var i = 0; i < m; i++) {
        sx += arr[i].x; sy += arr[i].y;
        sxx += arr[i].x * arr[i].x; sxy += arr[i].x * arr[i].y;
      }
      var den = m * sxx - sx * sx;
      var b = (m * sxy - sx * sy) / den;
      var a = (sy - b * sx) / m;
      return { a: a, b: b };
    }
    function draw() {
      var mode = sel.value, obs = [], miss = [];
      for (var i = 0; i < pts.length; i++) {
        var p = pts[i], m = false;
        if (mode === "mcar") m = p.u < 0.35;
        if (mode === "marx") m = p.u < plogis(-0.8 + 1.1 * p.x);
        if (mode === "mnary") m = p.u < plogis(-1.4 + 0.30 * p.y);
        if (mode === "xonly") m = p.x >= 1.2;
        if (mode === "xy") m = (p.x >= 1.2) || (p.y >= 7);
        (m ? miss : obs).push(p);
      }
      var fit = ols(obs);
      var chart = new P.Chart(host, {
        height: 360,
        margin: { top: 24, right: 24, bottom: 48, left: 56 },
        xDomain: [-2.6, 2.6], yDomain: [0, 11],
        xLabel: "X", yLabel: "Y"
      });
      chart.setScales().axes();
      chart.line([[-2.6, 5 - 2.6], [2.6, 5 + 2.6]], { color: "var(--series-3)", width: 2, dash: "6 5" });
      chart.line([[-2.6, fit.a - 2.6 * fit.b], [2.6, fit.a + 2.6 * fit.b]], { color: "var(--accent)", width: 2.4 });
      for (var j = 0; j < obs.length; j++) chart.dots([[obs[j].x, obs[j].y]], { color: "var(--series-1)", r: 3 });
      for (var k = 0; k < miss.length; k++) chart.text(chart.x(miss[k].x), chart.y(miss[k].y), "×", { anchor: "middle", color: "var(--ink-3)", size: 11, opacity: 0.8 });
      read.innerHTML =
        "观测 <b>" + obs.length + "/" + n + "</b>；完整记录拟合 <b>Y = " +
        fit.a.toFixed(2) + " + " + fit.b.toFixed(2) + " X</b>；真值 <b>Y = 5 + 1 X</b>。" +
        "<br>斜率偏倚 <b>" + (fit.b - 1).toFixed(2) + "</b>。" +
        (mode === "xonly"
          ? " 缺失只依赖 X：条件关系不变，斜率大致无偏，但 X 的范围被截断、标准误变大。"
          : mode === "mnary" || mode === "xy"
            ? " 缺失依赖 Y：完整记录子集的 Y 偏低，斜率被拉低。"
            : " 缺失不依赖 Y（或只通过 X）：完整记录斜率大致无偏。");
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 切换「响应 MCAR」与「响应 MAR（依赖 X）」：斜率都接近 1。**缺失响应本身不必然导致回归偏倚**；关键是给定模型里的 X 后，缺失是否还依赖 Y。
2. 切换到「响应 MNAR（依赖 Y）」：拟合线明显变平。把高 Y 删掉，剩下的样本无法支撑真实斜率。
3. 切换到「协变量 X（只依赖 X）」：斜率仍接近 1，但观测点集中在 X 的左侧，估计更不稳定；切换到「依赖 X 与 Y」：斜率严重偏离。**同样是 X 缺失，机制不同，结论不同。**

### 图 1.3　哮喘试验：delta 调整下的治疗效应

```html
<div class="viz" data-viz id="viz-01-delta">
  <div class="viz-head">
    <p class="viz-title">图 1.3　哮喘试验：delta 调整下的治疗效应</p>
    <p class="viz-sub">原书图 1.3 的教学重绘，数值取自原书第 1 章（印刷页 17–18）：安慰剂组观测均值 2.05（37/90），低剂量组 2.23（71/90）。delta = 观测者均值 − 未观测者均值。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v1-dp">安慰剂组 ΔP <output id="v1-dp-out">0.00</output></label>
        <input type="range" id="v1-dp" min="-0.3" max="0.3" step="0.01" value="0">
      </div>
      <div class="ctl">
        <label for="v1-da">低剂量组 ΔA</label>
        <select id="v1-da">
          <option value="-0.1">−0.10</option>
          <option value="0" selected>0.00</option>
          <option value="0.1">0.10</option>
        </select>
      </div>
    </div>
    <div id="v1-delta-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v1-delta-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>ΔA = −0.10</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>ΔA = 0</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>ΔA = +0.10</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v1-delta-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var dp = document.getElementById("v1-dp");
    var da = document.getElementById("v1-da");
    var dpOut = document.getElementById("v1-dp-out");
    var read = document.getElementById("v1-delta-readout");
    var fP = 53 / 90, fA = 19 / 90;

    function effect(dP, dA) { return 0.18 - fA * dA + fP * dP; }

    function draw() {
      var dP = +dp.value, dA = +da.value;
      dpOut.textContent = dP.toFixed(2);
      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 24, right: 26, bottom: 50, left: 62 },
        xDomain: [-0.3, 0.3], yDomain: [-0.2, 0.5],
        xLabel: "ΔP（安慰剂组：观测 − 未观测，升）",
        yLabel: "治疗效应（升）"
      });
      chart.setScales().axes();
      chart.hline(0, { color: "var(--line-strong)", dash: "4 4", label: "无效应" });
      var xs = P.linspace(-0.3, 0.3, 61);
      [[-0.1, "var(--series-1)"], [0, "var(--series-2)"], [0.1, "var(--series-3)"]].forEach(function (pair) {
        var pts = xs.map(function (x) { return [x, effect(x, pair[0])]; });
        chart.line(pts, { color: pair[1], width: pair[0] === dA ? 3 : 1.4, opacity: pair[0] === dA ? 1 : 0.45 });
      });
      var e = effect(dP, dA);
      chart.dots([[dP, e]], { color: "var(--accent)", r: 5 });
      chart.vline(dP, { color: "var(--accent)", dash: "3 4", opacity: 0.6 });
      read.innerHTML =
        "当前 ΔP = <b>" + dP.toFixed(2) + "</b>，ΔA = <b>" + dA.toFixed(2) +
        "</b>：治疗效应 <b>" + e.toFixed(3) + " 升</b>；相对 MAR 的 0.18 升变化 <b>" +
        (e - 0.18 >= 0 ? "+" : "") + (e - 0.18).toFixed(3) + "</b>。" +
        "<br>安慰剂组缺失比例 <b>0.589</b>，低剂量组 <b>0.211</b>；所以 ΔP 的杠杆约为 ΔA 的 <b>2.8 倍</b>。" +
        " Δ 不能由观测数据估计，图上每一点都对应一个不同的 MNAR 假定。";
    }
    dp.addEventListener("input", draw);
    da.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 三条线在 ΔP = 0 处的截距不同：ΔA 改变的是低剂量组未观测者的水平，方向与治疗效应相反。
2. 斜率由缺失比例决定：安慰剂组缺失 58.9%，低剂量组缺失 21.1%，所以 ΔP 的斜率约为 ΔA 的 2.8 倍。
3. 所有线都穿过「假定」而不是「估计」：Δ 不能由数据识别。敏感性分析的任务不是选一条线，而是报告一组合理 Δ 下的结论范围。

## 案例 1.1　一次缺失数据分析的六问检查

某团队要分析一项纵向观察研究：结局是 12 个月的生活质量评分，基线协变量包括年龄、性别、BMI、合并症数；约 28% 的受试者在 12 个月时失访，基线变量完整。团队原本打算直接做完整记录线性回归。

用本章的检查表走一遍：

1. **缺了什么、为什么缺？** 结局缺失 28%，基线完整；失访模式近似单调。按失访模式看基线：失访者的 BMI 更高、合并症更多。对失访指示做 logistic 回归，基线 BMI 与合并症数是强预测变量（ROC 约 0.66）。
2. **要估计什么？** 12 个月评分对暴露的回归系数，调整年龄、性别、BMI、合并症数。
3. **机制上完整记录分析是否有效？** 若 12 个月评分在给定基线变量下为 MAR，完整记录回归对暴露系数有效；若失访还依赖 12 个月评分本身（MNAR），则有偏。观测数据无法区分这两者。
4. **效率如何？** 丢掉 28% 的结局信息；若基线变量能预测结局，MI 可以找回部分效率。
5. **该做什么？** 主分析用 MI（第 3 章），填补模型包含暴露、基线变量与结局；同时报告完整记录分析作为对照。若两者差异大，说明填补模型或机制假定值得检查。
6. **假定错了怎么办？** 第 10 章：用 delta 调整或模式混合模型，报告不同 MNAR 假定下暴露系数的范围。

> 本案例是**教学构造**，不是原书案例；数字仅用于演示检查流程。

## R 复算：三种机制下的完整记录回归

`code/chapter-01.R` 是教学实现，不是原书代码；模拟数据为教学构造，非原书数据。2026-11-19 在 R 4.6.0 实跑，退出码 0，输出如下（原样贴入）：

```text
=== 1. 缺失响应：三种机制下完整记录回归的偏倚 ===
真模型：Y = 5 + 1 * X + N(0, 4^2)，X ~ N(0, 1)，n = 300。
每种机制重复 1000 次；报告完整记录回归 Y ~ X 的平均估计。

 mechanism     intercept slope  bias_intercept bias_slope miss_rate mean_n
 MCAR          5.003     0.9924  0.002772      -0.007639  0.3508    194.8 
 MAR (依赖 X)  5.003     0.9862  0.003404      -0.013805  0.3506    194.8 
 MNAR (依赖 Y) 3.826     0.8410 -1.173970     -0.159031  0.3498    195.1 

读法：响应缺失只依赖 X 时，Y ~ X 的完整记录回归仍无偏；
依赖 Y 本身（MNAR）时，斜率被拉低、截距被压低。
注意：若模型漏掉 X，MAR 也会使边际均值有偏——偏倚取决于分析模型，不只取决于机制。

=== 2. 缺失协变量：三种机制下 Y ~ X 完整记录回归 ===
真模型同上；X 的缺失机制不同。重复 1000 次。

 mechanism intercept slope  bias_slope mean_xmin mean_xmax mean_n
 X only    5.000     0.9875 -0.01254   -2.897    0.9865    252.4 
 Y only    2.930     0.4855 -0.51448   -2.859    2.5881    205.7 
 X and Y   2.951     0.5170 -0.48297   -2.859    0.9778    179.9 

读法：缺失只依赖 X 时，Y|X 的条件关系不变，斜率仍无偏，但 X 的范围变窄、
斜率的标准误变大；缺失依赖 Y 时，完整记录回归有偏（本例斜率被拉低）。

=== 3. 哮喘试验：从 MAR 出发的 delta 调整 ===
12 周 FEV1（升）：安慰剂组观测均值 2.05（37/90），低剂量组 2.23（71/90）。
MAR 下差值 = 0.18 升。设 delta = 观测者均值 - 未观测者均值，
则真实组均值 = 观测均值 - (n_miss/n) * delta。

缺失比例：安慰剂 0.589，低剂量 0.211。
真实差值 = (mA - fA * deltaA) - (mP - fP * deltaP)
         = 0.18 - 0.211 * deltaA + 0.589 * deltaP

 deltaP deltaA effect change 
 0.0    0.0    0.180   0.0000
 0.1    0.0    0.239   0.0589
 0.2    0.0    0.298   0.1178
 0.0    0.1    0.159  -0.0211
 0.1    0.1    0.218   0.0378
 0.2    0.1    0.277   0.0967
 0.0    0.2    0.138  -0.0422
 0.1    0.2    0.197   0.0167
 0.2    0.2    0.256   0.0756

读法：安慰剂组缺失更多，所以 deltaP 对结论的影响约为 deltaA 的 2.8 倍。
delta 不能由观测数据估计；这就是第 10 章敏感性分析的起点。
```

**读这个输出时要抓住的四点**：

- **MCAR 与 MAR(X) 的完整记录斜率都接近 1**（偏差在 Monte Carlo 误差内）；MNAR(Y) 的斜率降到 0.841。这验证了「缺失响应在给定 X 下 MAR 时，完整记录回归有效」。
- **缺失协变量只依赖 X 时斜率仍接近 1**（0.9875），但 X 的最大值只剩 0.99，范围严重截断；这解释为什么效率下降、标准误变大。
- **缺失协变量依赖 Y 时斜率降到 0.49**，与「机制里包含响应」的判据一致。
- **delta 表**显示：ΔP 每增加 0.1，治疗效应增加约 0.059 升；ΔA 每增加 0.1，效应减少约 0.021 升。杠杆差异来自缺失比例。

## 练习

<div class="exercise">
<div class="ex-num">练习 1.1　概念判断</div>
<p>判断并说明理由：</p>
<p>（a）「这份数据是 MAR 的」这句话是否完整？<br>
（b）若缺失与某个观测变量强相关，数据一定不是 MCAR，是否一定是 MAR？<br>
（c）若数据是 MNAR，所有分析都无效，这句话对吗？</p>
<details><summary>展开答案</summary>
<div><p>（a）不完整。MAR 必须说明「给定哪些变量后」条件独立；同一份数据可能对分析 A 是 MAR、对分析 B 是 MNAR。<br>
（b）不是 MCAR（因为缺失与观测变量有关），但不一定是 MAR：缺失可能还依赖未观测值。相关只能排除 MCAR，不能证明 MAR。<br>
（c）不对。MNAR 下仍可能对某些分析有效，例如完整记录回归在缺失只依赖协变量时有效；优势比在某些依赖结局的机制下也有效。要针对具体分析判断。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.2　单调模式</div>
<p>三个变量按时间顺序为 Y₁、Y₂、Y₃。四个单位的观测模式如下（✓ 观测，× 缺失）：</p>
<p>单位 A：✓ ✓ ✓；单位 B：✓ ✓ ×；单位 C：✓ × ×；单位 D：✓ × ✓。</p>
<p>（a）这个模式是否单调？（b）若把变量重排成 Y₁、Y₃、Y₂，是否单调？（c）单调模式对填补算法有什么好处？</p>
<details><summary>展开答案</summary>
<div><p>（a）不是单调：单位 D 在 Y₂ 缺失但 Y₃ 观测，违反「j 缺失则 j 之后全缺失」。<br>
（b）重排后单位 D 的模式变为 ✓ ✓ ×，单位 C 变为 ✓ × ×，单位 B 变为 ✓ × ×（原 Y₃ 观测、Y₂ 缺失，重排后 Y₃ 在前、Y₂ 在后：✓ × ×）。四个单位都变成「前缀观测、后缀缺失」，所以是单调的。<br>
（c）单调模式下可以按变量顺序做序贯回归填补：先用完全观测变量填补缺失最少的变量，再用它填补下一个，不需要迭代或 MCMC，计算更简单、更容易收敛。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.3　MCAR 与信息损失</div>
<p>一项研究有 10,000 人，结局 Y 缺失 40%。研究者说：「缺失比例这么高，信息损失一定很严重。」请用本章的「过马路」类比说明这句话为什么可能错，并给出一个信息损失很小的情形与一个信息损失很大的情形。</p>
<details><summary>展开答案</summary>
<div><p>信息损失取决于缺失数据对**当前分析问题**的信息量，而不是缺失比例。若缺失只发生在与结局无关的辅助变量上，或缺失机制已知且与结局条件独立，40% 缺失可能几乎不损失关于目标参数的信息。信息损失很小的情形：结局 Y 在给定强预测变量 X 下为 MAR，且 X 完全观测；Y 的缺失可由 X 解释，完整记录对 Y|X 的回归仍有效。信息损失很大的情形：估计罕见病患病率，缺失恰好集中在患病者（MNAR），少量缺失就能造成大偏倚；或者缺失发生在唯一能识别目标的变量上。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.4　MAR 的条件分布</div>
<p>设 Y 为收入，X 为职业（A/B，完全观测）。已知在每个职业内部，是否披露收入与收入无关。写出 MAR 的数学表达式，并证明 $f(Y\mid X,R=0)=f(Y\mid X,R=1)$。</p>
<details><summary>展开答案</summary>
<div><p>MAR：$f(R\mid Y,X)=f(R\mid X)$。由贝叶斯公式，$f(Y\mid X,R=1)=f(R=1\mid Y,X)f(Y\mid X)/f(R=1\mid X)=f(Y\mid X)$；同理 $f(Y\mid X,R=0)=f(Y\mid X)$。两式相等。直观上，职业内部观测者与未观测者的收入分布相同，所以可以用观测者估计该职业的收入分布，再按职业比例加权得到边际分布。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.5　完整记录回归（响应缺失）</div>
<p>模型 $Y=\beta_0+\beta_1X+\varepsilon$，X 完全观测，Y 部分缺失。</p>
<p>（a）若 Y 在给定 X 下为 MAR，完整记录回归对 $\beta_1$ 是否有效？为什么缺失 Y 的单位对似然没有信息？<br>
（b）若 Y 的缺失还依赖 Y 本身（MNAR），完整记录回归会怎样？<br>
（c）若真实模型还包含 Z，但分析模型漏掉 Z，会有什么后果？</p>
<details><summary>展开答案</summary>
<div><p>（a）有效。缺失 Y 的单位对似然的贡献是 $\int f(Y\mid X;\beta)dY=1$，不含 $\beta$；在 MAR 下缺失指示可提出积分，所以这些单位不提供 $\beta$ 的信息。条件是「给定分析模型中的 X」；若 X 不足以解释缺失，MAR 不成立。<br>
（b）缺失指示依赖 Y，积分不能消去，完整记录子集的 Y 分布与总体不同，$\beta_1$ 有偏。<br>
（c）若 Z 是缺失机制的一部分，漏掉 Z 会使「给定 X 下 MAR」不成立，完整记录回归可能有偏；把 Z 放进模型（即使它不是暴露）可以恢复条件 MAR。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.6　完整记录回归（协变量缺失）</div>
<p>Y 完全观测，X 部分缺失。判断下列情形下 Y 对 X 的完整记录回归是否有偏，并说明理由：</p>
<p>（a）X 的缺失只依赖 X；（b）X 的缺失依赖 Y；（c）X 的缺失依赖 Y 与 X。</p>
<details><summary>展开答案</summary>
<div><p>（a）无偏。$f(R=1\mid Y,X)=f(R=1\mid X)$，所以 $f(Y\mid X,R=1)=f(Y\mid X)$；但 X 的范围变窄、效率下降。<br>
（b）有偏。$f(R=1\mid Y,X)$ 依赖 Y，完整记录的条件分布 $f(Y\mid X,R=1)$ 不等于 $f(Y\mid X)$；无论这是 MAR（给定 X 时依赖 Y）还是 MNAR，都有偏。<br>
（c）有偏。机制同时包含 X 与 Y，条件分布进一步扭曲。注意：是否有偏取决于机制里的变量，而不是「哪个变量缺失」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.7　优势比的对称性</div>
<p>在一个 2×2 表中，结局 Y 的缺失只依赖 Y 本身，暴露 X 完全观测。为什么 $X$ 对 $Y$ 的优势比仍可由完整记录有效估计？若缺失还依赖 X，结论是否仍成立？</p>
<details><summary>展开答案</summary>
<div><p>优势比在「按行建模」与「按列建模」下相同。把 $Y\sim X$ 的 logistic 回归看作「X 对 Y」的回归，则 Y 的缺失变成协变量缺失，且机制只依赖这个协变量自身；由 1.6.2 的判据，完整记录有效。若缺失还依赖 X，机制包含结局与另一个协变量，一般有偏。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.8　子样本可忽略</div>
<p>数据有三种缺失模式：模式 1 完整；模式 2 中 X、Y 为 MAR；模式 3 中 W 为 MNAR（机制不依赖 Y）。关心 Y 对 X、W、Z 的回归。应该用哪些模式的数据？为什么？</p>
<details><summary>展开答案</summary>
<div><p>只用模式 1 与模式 2。模式 2 的机制是 MAR，模式 1 完整，合并后机制可忽略；模式 3 的 W 是 MNAR，但其机制不依赖 Y，若把模式 3 纳入 MAR 分析会破坏可忽略性。丢掉模式 3 会损失效率，但保证了有效性。这是部分似然的思想：把 MNAR 的部分放在一边，剩余部分仍可做有效推断。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.9　ROC 的误用</div>
<p>某研究对「父母职业是否缺失」做 logistic 回归，ROC 为 0.74。研究者说：「ROC 这么高，说明数据是 MAR，可以放心做 MI。」请指出这句话的逻辑问题。</p>
<details><summary>展开答案</summary>
<div><p>ROC 只衡量模型区分「缺失」与「观测」的能力，说明缺失与观测变量有关（因此不是 MCAR），但不说明缺失是否依赖未观测的父母职业本身。MAR 要求「给定这些观测变量后，缺失与未观测值无关」，这是不可检验的。ROC 高只能支持「缺失机制包含这些变量」，不能证明 MAR；还需要领域知识、敏感性分析。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.10　设计一个敏感性分析</div>
<p>一项临床试验的结局在试验组缺失 10%、对照组缺失 35%。主要结论是「试验组优于对照组」。请用 delta 调整的思路，写出治疗效应与两组 delta 的关系，并说明应报告什么。</p>
<details><summary>展开答案</summary>
<div><p>设观测均值为 $\bar y_T,\bar y_C$，缺失比例为 $f_T,f_C$，delta 为各组「观测者均值 − 未观测者均值」，则真实差值 $\mu_T-\mu_C=(\bar y_T-\bar y_C)-f_T\Delta_T+f_C\Delta_C$。应报告：MAR（Δ=0）下的主估计；一组合理的 Δ 网格（例如两组同向、对照组更悲观等情景）下的效应范围；并说明对照组缺失更多，所以 $\Delta_C$ 的杠杆更大。不要只报告一个「显著」的结论而不说明 MNAR 下的稳健性。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 一句话解释 |
|---|---|---|
| 缺失数据 | missing data | 本应观测但未观测到的取值 |
| 缺失机制 | missingness mechanism | 给定完整数据时观测指示的条件分布 |
| 单元无反应 | unit non-response | 某个单位的所有条目都缺失 |
| 条目无反应 | item non-response | 单位只有部分条目缺失 |
| 缺失模式 | missing data pattern | 哪些变量在哪些单位上缺失的结构 |
| 单调缺失 | monotone missingness | 变量可重排为「前缀观测、后缀缺失」 |
| 间歇缺失 | interim missingness | 观测—缺失—再观测的非单调模式 |
| 完全随机缺失 | missing completely at random (MCAR) | 缺失与观测及未观测数据都无关 |
| 随机缺失 | missing at random (MAR) | 给定观测数据后，缺失与未观测数据无关 |
| 非随机缺失 | missing not at random (MNAR) | 给定观测数据后，缺失仍依赖未观测值 |
| 可忽略性 | ignorability | 某分析无需显式建模缺失机制即可有效 |
| 参数相异 | distinctness | 数据参数与机制参数分属不同参数空间 |
| 完整记录分析 | complete records analysis | 只分析所有变量都观测到的单位 |
| 可用记录分析 | available records analysis | 每个分析用当前可用的单位，样本随分析变化 |
| 选择模型 | selection model | 把联合分布分解为数据分布 × 给定数据时的观测概率 |
| 模式混合模型 | pattern mixture model | 把联合分布分解为模式概率 × 模式内数据分布 |
| 缺失指示 | response indicator | $R_{ij}=1$ 观测、0 缺失 |
| 边际估计 | marginal estimate | 对总体（不给定协变量）的估计 |
| 条件估计 | conditional estimate | 给定协变量后的估计 |
| 效率损失 | loss of efficiency | 方差变大、精度下降 |
| 偏倚 | bias | 估计的期望与真值之差 |
| 敏感性分析 | sensitivity analysis | 检查推断对机制假定的稳健性 |
| delta 调整 | delta adjustment | 用假定差值连接观测者与未观测者 |
| 子样本可忽略 | sub-sample ignorable | 在机制可忽略的子样本上做似然推断 |
| ROC | receiver operating characteristic | 衡量模型区分缺失与观测的能力 |
| 反事实 | counterfactual | 与缺失值不同：同一单位在另一处理下的潜在结局 |

## 易错点

1. **把「缺失比例」当成「信息损失」。** 信息损失取决于缺失数据对当前分析问题的信息量；40% 缺失可能几乎不损失目标参数的信息，5% 缺失也可能致命。
2. **把 MAR 当成「缺失与变量无关」。** MAR 允许缺失依赖变量本身，只要给定其他观测变量后条件独立。说「MAR」必须说「给定哪些变量」。
3. **把「能预测缺失」当成「MAR 成立」。** logistic 回归或 ROC 只能说明缺失与观测变量有关，不能证明缺失与未观测值无关。
4. **把 MCAR 当成数据的固有属性。** MCAR/MAR/MNAR 都是相对于某个分析而言的；换一个分析，分类可能改变。
5. **认为缺失响应必然使回归有偏。** 若给定模型协变量后为 MAR，缺失响应不提供 $\beta$ 的信息，完整记录回归有效。
6. **认为协变量缺失必然使回归有偏。** 若缺失只依赖该协变量自身，Y|X 的条件关系不变，完整记录无偏但效率降低。
7. **把「哪个变量缺失」当成判断偏倚的依据。** 关键是缺失机制里包含哪些变量；响应缺失与协变量缺失可能产生相同的有偏完整记录分析。
8. **忽略 MNAR 下的不可识别性。** 选择模型与模式混合模型可以互相推出，但观测数据不能识别所有参数；必须说明假定。
9. **把 delta 当成可以估计的参数。** delta 是敏感性分析的情景设定，不是数据估计出来的。
10. **把子样本可忽略当成「丢掉 MNAR 数据」的借口。** 丢数据必须有机制上的理由；若剩余子样本的机制仍不可忽略，分析仍无效。
11. **在 2×2 表或优势比上过度推广对称性。** 优势比的对称性是 logistic 链接的特殊性质；线性回归与 probit 只有近似，且 $Z$ 的系数可能大幅偏倚。
12. **只看完整记录与 MI 的点估计是否接近，就判断 MI 对不对。** 两者接近可能是因为偏倚方向相同；要结合机制、填补模型与敏感性分析判断。

## 原书问题记录

1. **译本页码是 PDF 物理页。** 本章译本元信息写「原书第 25–60 页」，对应印刷页 3–38；引用时减 22。
2. **公式在译本中以 LaTeX 片段或图片呈现。** 本讲的公式按英文正文与标准定义重写，编号（1.2）、（1.6）、（1.9）、（1.15）、（1.21）对应原书；个别公式的排版与原书可能略有差异，数值与条件以英文正文为准。
3. **表 1.1–1.6、1.9–1.12 未逐格复制。** 本讲只引用书中的关键数字（55,145、8,934、37/90、71/90、2.05、2.23、ROC 0.68/0.74、GCSE 39/28）；表格本身请对照原书印刷页。教程不复制原书表格。
4. **图 1.1–1.7 未复制。** 本讲的三张交互图是教学重绘：图 1.1 按「收入 × 职业」情景构造，图 1.2 按「响应/协变量缺失」机制构造，图 1.3 按原书哮喘 delta 情景重绘；均标注「教学构造」或「原书图 1.3 的教学重绘」。
5. **原书第 1 章使用了 Excel 文件 chapter1.xls（书主页）。** 教程没有下载或复制该文件；练习 1.1 的概念题不依赖它。若以后需要，应另行访问主页并注明日期。
6. **Mohan 与 Pearl（2020）的变量级机制定义**只在正文一句带过；本讲沿用 Rubin 的观测级定义，不展开两套定义的差异。
7. **第 1.6.4 节的表 1.9、1.10 七情景模拟未逐格复现。** 本讲用理论论证与一个概念性练习说明优势比对称性；R 脚本没有重跑 20,000 条七情景模拟，避免把未核对的数字写成原书结果。
8. **哮喘试验的 3 名间歇缺失患者被剔除。** 本讲的 37/90、71/90 与 2.05/2.23 是在剔除后的分析样本上；引用时不要与 90 人全样本混淆。
9. **「Q1」等分位数在译本中可能被排版为公式图片。** 本讲没有依赖这些分位数；若后续章节需要，回查 PDF。

正文数值、公式与表格问题从下一讲开始继续逐条积累，按编号追加到 README 与 progress.json。

## 复习清单

- [ ] 能区分单元无反应与条目无反应
- [ ] 能说出本书为什么主要处理条目无反应
- [ ] 能写出单调缺失模式的两个条件
- [ ] 能判断一个给定的缺失模式是否单调
- [ ] 能写出 $Y_{i,O}$、$Y_{i,M}$、$R_i$ 的含义
- [ ] 能写出缺失机制的定义 $f(R_i\mid Y_i)$
- [ ] 能写出 MCAR、MAR、MNAR 的数学条件
- [ ] 能各举一个 MCAR、MAR、MNAR 的例子
- [ ] 能解释 MAR 为什么允许缺失依赖变量本身
- [ ] 能解释 MAR 为什么不可检验
- [ ] 能说明「可忽略性」是机制与分析的组合性质
- [ ] 能写出 MAR 下 $f(Y_M\mid Y_O,R=0)=f(Y_M\mid Y_O,R=1)$
- [ ] 能用职业—收入的例子推导分层估计
- [ ] 能说出缺失造成的两类后果：效率损失与偏倚
- [ ] 能说明信息损失为什么不与缺失比例成正比
- [ ] 能判断缺失响应时完整记录回归何时有效
- [ ] 能判断缺失协变量时完整记录回归何时有效
- [ ] 能说明「机制里包含哪些变量」比「哪个变量缺失」更重要
- [ ] 能解释优势比对称性带来的例外
- [ ] 能说出子样本可忽略似然的基本思想
- [ ] 能用 delta 调整写出治疗效应与两组 delta 的关系
- [ ] 能说明为什么 delta 不能由观测数据估计
- [ ] 能列出检查缺失模式的两个基本工具
- [ ] 能解释 ROC 高为什么不能证明 MAR
- [ ] 能说出下一讲要解决的核心问题：MI 为什么有效、怎样合并

> **下一讲**：[第 2 章　多重填补程序及其理据](02-mi-procedure-and-justification.html) —— 从「缺失机制」走到「从后验预测分布抽缺失值」，用鲁宾规则把 $M$ 组分析合并成一个推断。
