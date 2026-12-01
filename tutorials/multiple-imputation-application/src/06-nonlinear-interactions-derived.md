# 第 6 章　非线性关系、交互作用与其他派生变量

## 学习目标

读完这一讲，你应该能够：

1. 说明为什么实质模型含交互、平方、比值、总分或复合终点时，默认填补模型会不相容。
2. 判断派生变量本身是否有缺失，以及这两种情形各自需要什么处理。
3. 解释「先填补后变换」「先变换后填补（JAV）」「被动填补」「PMM」「分组填补」的适用条件与失效方式。
4. 写出实质模型相容（SMC）填补的基本分解 $f(X\mid Y)\propto f(Y\mid X)f(X)$，并说明它为什么通常不属于标准参数族。
5. 描述 Metropolis–Hastings 与拒绝抽样两种抽取缺失协变量的方法，并会计算正态线性模型下的接受概率。
6. 比较潜正态联合模型、因子分解条件模型与 SMC-FCS 三种 SMC 路线，说明各自的软件与局限。
7. 说明辅助变量、缺失结局、congeniality（相容）与 compatibility（兼容）之间的关系。
8. 针对比值、样条、分数多项式与跳题这四类结构，选择合适的填补策略。
9. 用 R 实现一个含交互项的模拟，比较完整记录、先填补后变换与 SMC 的偏倚和覆盖率。
10. 在给定数据与实质模型时，写出可执行的分析计划，并列出敏感性分析。

## 先修检查

- 第 2 讲的 Rubin 合并规则、 congeniality 与「填补模型要比实质模型更丰富」。
- 第 3 讲的多元正态条件分布、线性回归填补、FCS 与序贯回归。
- 第 4、5 讲的 logistic 回归、多项 logit、潜正态与分类变量填补。
- 第 1 讲的 MCAR/MAR/MNAR；缺失机制与完整记录分析偏倚。
- 线性代数：条件正态公式、协方差与回归系数；贝叶斯后验抽样的基本概念。

若这些不熟，先回看第 2 讲「相容性」与第 3 讲「条件正态」两节。本讲反复用到的一个事实是

$$
f(X\mid Y)=\frac{f(Y\mid X)f(X)}{f(Y)}\propto f(Y\mid X)f(X),
$$

即：给定实质模型 $f(Y\mid X)$ 和 $X$ 的边际模型 $f(X)$，缺失 $X$ 的条件分布就被确定；但它一般不是正态、logistic 等标准族，因此需要 MCMC 或拒绝抽样。

---

## 6.1 引言：派生变量为什么使填补复杂

应用中的实质模型经常含变量的平方、交互、对数、比值或和。它们的共同点是：都由测量值派生而来。平方只涉及一个变量；交互、比值与和涉及两个或更多变量。除和之外，它们都是原始变量的非线性函数，这正是多重填补的困难所在。

默认的、开箱即用的填补模型通常只对原始变量作线性、可加的正态或 logistic 回归。它没有「看到」实质模型中的派生结构，于是填补数据中的派生关系被削弱、扭曲，甚至被固定成某个值。结果是：即使实质模型设定正确，参数估计也会有偏，Rubin 方差也可能偏小。

本章先给出五类典型问题，再讨论派生变量完全观测这一容易被忽略的情形，然后从简单方法过渡到 SMC。

### 6.1.1 交互作用

设两个协变量 $X_1$ 与 $X_2$（可连续、可分类），实质模型为

$$
E(Y\mid X_1,X_2)=\beta_0+\beta_1X_1+\beta_2X_2+\beta_3X_1X_2. \tag{6.1}
$$

当 $X_1$、$X_2$ 或两者有缺失时，填补不仅要保持 $X_1$–$Y$ 与 $X_2$–$Y$ 的关系，还要保持 $(X_1X_2)$–$Y$ 的关系。

若分别用 $X_1\mid Y$ 与 $X_2\mid Y$ 的标准模型填补，再在填补数据中计算乘积 $X_1X_2$，那么乘积完全由两个边际预测决定。填补模型没有为「交互」留出额外参数，等价于把填补数据中的交互项固定为零。实际后果是 $\beta_3$ 被拉向零（衰减），交互越强、缺失越多，偏倚越大。若真实交互为负，估计会变得不够负；若真实交互为正，估计会变得不够正。

**为什么不能靠「多放主效应」补救？** 主效应模型只能保持每个变量与 $Y$ 的边际关系；交互涉及两个变量在给定 $Y$ 后的联合结构。要保住它，填补模型必须显式包含乘积项，或使用按其中一个变量分组的填补（6.3.5），或使用 SMC（6.4）。

### 6.1.2 平方项

设实质模型为

$$
Y_i=\beta_0+\beta_1X_i+\beta_2X_i^2+\varepsilon_i,\qquad
\varepsilon_i\sim N(0,\sigma^2), \tag{6.2}
$$

且 $X_i$ 边缘正态、部分观测。填补 $X_i$ 时，一个自然要求是

$$
\widehat{(X_i^*)^2}=(X_i^*)^2,
$$

即平方的填补值应当由 $X$ 的填补值平方得到，而不是另做一个独立模型。这个要求本身容易满足：先填 $X_i^*$，再平方即可。难的是**以相容的方式**做到：给定 $Y$，$X$ 的条件分布不再是正态，而可能是双峰的。

图 6.1 展示了这一点。数据由 $X\sim N(0.5,1)$、$Y\sim N(0.2X+2X^2,1)$ 生成。对某个观测到的 $Y$，方程 $Y=0.2X+2X^2$ 可能有两个解，因此 $f(X\mid Y)$ 有两个峰。用一条正态回归去拟合 $X\mid Y$，会把填补值放在两峰之间——那里几乎没有真实数据。这样的填补值看起来「居中」，却系统性地错位。

若不对 $X$ 做条件建模，而是直接对 $X^2$ 另设一个正态模型（JAV），则又忽略了 $X^2=X\cdot X$ 的确定性关系；两个「变量」不可能在给定 $Y$ 时都正态。这是 6.3.2 的主题。

### 6.1.3 比值

把比值写成 $R=X_1X_2^{-1}$（而不是 $X_1/X_2$），可以看出它与交互的相似性。但比值有两个重要差别：

1. 交互很少在不放主效应的情况下进入模型；比值却常单独进入模型（BMI、总胆固醇/HDL、腰臀比、左心室射血分数）。
2. 比值的分子、分母通常只能取正值；填补必须尊重这个约束。

若分子与分母**同时观测或同时缺失**，问题大大简化：分子分母都缺失的记录不含比值信息，可以直接对比值填补，忽略组分。若两者不同时缺失，则仅缺一个组分时，观测到的另一个组分含有信息；最直观的做法是分别填补两个组分，再构造比值。这个做法不相容，正是 Qrisk 事件的根源。

**Qrisk 的例子。** Hippisley-Cox 等（2007）发表英国心血管病风险评分，实质模型是 Cox 模型，其中一个协变量是总胆固醇/HDL，约 70% 缺失。初始多重填补报告的风险比为女性 1.001（95% CI 0.999–1.002）、男性 1.001（0.999–1.003）；比值本身的标准差约 1.3。这个「极精确且接近 1」的结果与既往研究矛盾。作者随后修正填补模型，风险比变为女性 1.20（1.17–1.22）、男性 1.25（1.23–1.27）。与修正后的结果相比，初始方法把风险比向无效值移动了超过 70% 的距离。

机制是：分别填补分子和分母时，分母可能被填成接近 0 的小值，甚至负值；比值随之爆炸，在回归中产生极高杠杆。6.5.1 会给出对数变换与 SMC 的补救。

### 6.1.4 总分

调查中常见多条目量表：实质模型只用总分，但缺失发生在单个条目上。只要一个条目缺失，总分就缺失，完整记录分析即使无偏也很低效。

编制总分的说明常含权宜规则：缺失超过一半就不算总分；不足一半则把观测条目相加，再乘以「观测比例」的倒数。这类规则会引入偏倚，并低估缺失带来的不确定性。

多重填补有两条路线：

- **在总分层填补**：若同一量表的条目总是同时缺失，这是合适的；但若很多人只缺一两个条目，就浪费了其余条目的信息。
- **在条目层填补**：保留更多信息，但条目多时 FCS 的填补模型臃肿，二元条目还容易遇到完美预测。

Plumpton 等（2016）提出折中：在条目层填补，但每个条目的填补模型只用「其他量表的量表总分」加上「本量表除它以外的条目」，并在 FCS 迭代中被动更新总分变量。这样做能缓解完美预测与模型过大的问题，但它不是「正确解」，而是有限数据下的折中。其有效性取决于一个假定：在所用协变量条件下，待填条目与其他量表条目之间的关系，能通过其他量表的总分捕捉。

### 6.1.5 复合终点

复合终点在临床试验中很常见，例如 MACE = 非致死性卒中、非致死性心肌梗死、心血管死亡中的一种或多种。它可能带来一个反直觉的问题：**组分完全随机缺失（MCAR）时，复合终点本身却可能是非随机缺失（MNAR）**（Pham et al., 2021）。

设复合终点 $Y$ 由两个二值组分 $Y_a,Y_b$ 构成：

$$
Y=\max(Y_a,Y_b),\qquad Y=1\iff Y_a=1\text{ 或 }Y_b=1. \tag{6.3}
$$

表 6.1 给出六个假设观测，其中一半的 $Y_b$ 为 MCAR。若只看 $Y_a,Y_b$ 都观测的完整病例，$Y_b=1$ 的比例为 $1/3$，这是无偏的。但若利用 $Y_a=1\Rightarrow Y=1$ 把复合终点补出来，完整病例增加到四个，其中三个 $Y=1$，比例为 $3/4$，反而有偏。原因是：一旦用 $Y_a$ 推导 $Y$，$Y$ 的缺失就与 $Y_a$（从而与 $Y$）相关，构成依赖于结局的缺失机制；完整记录分析因此有偏。

这是一个取舍：不推导 $Y$，保持复合终点的 MCAR，但丢掉观测信息；推导 $Y$，得到更多「完整」记录，却制造了结局依赖的缺失。正确做法不是简单二选一，而是对组分做 MI，再被动生成复合终点，并在填补模型中保留与复合终点相关的信息。

Pham 等（2021）比较了复杂度递增的 MI 方法：第一种用其他组分和随机化组作协变量；第二种按随机化组分层，再用其他组分作协变量。后者隐含了随机化组与每个未填组分之间的交互；由于复合终点不是组分之和，严格来说这对相容性是必要的。但组分数增多时，按所有其他组分分层会产生极臃肿的模型，某些层样本太少而不收敛；实际中常退而使用主效应加低阶交互。这里同样是在「大样本下正确」与「手头数据可拟合」之间权衡。

### 6.1.6 派生变量作为结局

本章多数讨论把派生变量作为协变量，但有些情形它是结局（例如复合终点、总分、比值）。若结局有缺失，填补模型应尽量按实质模型来设定；SMC 也可以直接填补缺失结局（6.4.6）。若结局完全观测，而派生变量由协变量构造，则问题回到协变量填补与派生关系的相容性。

---

## 6.2 派生变量完全观测时

一个常见误解是：既然派生变量完全观测，填补部分观测的原始协变量就可以照常做。事实并非如此。派生变量即使没有缺失，它在实质模型中的非线性形式仍会反过来决定原始协变量的条件分布。

### 6.2.1 一个平方项的例子

设三个连续变量 $Y_i,X_{i1},X_{i2}$，实质模型为

$$
Y_i=\beta_0+\beta_1X_{i1}+\beta_2X_{i2}+\beta_3X_{i2}^2+\varepsilon_i. \tag{6.4}
$$

设 $X_{i1}$ 部分观测，$Y_i$ 与 $X_{i2}$ 完全观测。假定给定 $X_{i2}$ 时 $(Y_i,X_{i1})$ 服从二元正态，且

$$
E(Y_i\mid X_{i2})=\alpha_0+\alpha_1X_{i2}+\alpha_2X_{i2}^2,\qquad
E(X_{i1}\mid X_{i2})=\gamma_0+\gamma_1X_{i2}. \tag{6.5}
$$

由二元正态的条件均值公式，

$$
E(X_{i1}\mid Y_i,X_{i2})
=\gamma_0+\gamma_1X_{i2}
+\frac{\operatorname{Cov}(X_{i1},Y_i\mid X_{i2})}
{\operatorname{Var}(Y_i\mid X_{i2})}
\left(Y_i-\alpha_0-\alpha_1X_{i2}-\alpha_2X_{i2}^2\right). \tag{6.6}
$$

注意最后一项含 $X_{i2}^2$。即使 $X_{i1}$ 对 $X_{i2}$ 的边缘回归是线性的，只要 $Y$ 的均值含 $X_{i2}^2$，填补模型 $X_{i1}\mid Y,X_{i2}$ 就必须含 $X_{i2}^2$。也就是说，**完全观测变量的非线性项要进入每个部分观测协变量的填补线性预测子**。

### 6.2.2 两个部分观测协变量

设实质模型为

$$
Y_i=\beta_0+\beta_1X_{i1}+\beta_2X_{i2}+\beta_3X_{i3}+\beta_4X_{i3}^2+\varepsilon_i, \tag{6.7}
$$

其中 $X_{i1},X_{i2}$ 部分观测，$X_{i3}$ 完全观测。若给定 $X_{i3}$ 时 $(Y_i,X_{i1},X_{i2})$ 三变量正态，且均值都线性依赖于 $X_{i3}$ 与 $X_{i3}^2$，则 $(X_{i1},X_{i2})\mid Y_i,X_{i3}$ 的二元正态条件均值应含 $Y_i$、$X_{i3}$ 与 $X_{i3}^2$。相容的填补模型是

$$
(X_{i1},X_{i2})\mid Y_i,X_{i3}
\sim N\bigl(\boldsymbol{\gamma}_0+\boldsymbol{\gamma}_1Y_i+\boldsymbol{\gamma}_2X_{i3}+\boldsymbol{\gamma}_3X_{i3}^2,\ \Sigma\bigr). \tag{6.8}
$$

在 FCS 中，这意味着 $X_1$ 与 $X_2$ 各自的条件模型都要放入 $X_3$、$X_3^2$（以及 $Y$）；在联合模型中，则使用带协变量的多元正态，把 $X_3^2$ 作为设计矩阵的一列。

### 6.2.3 一般规则与扩展

概括：**实质模型中涉及完全观测变量的任何非线性函数（平方、交互、样条、分数多项式），都必须进入每个部分观测协变量的填补线性预测子**，无论采用联合模型还是 FCS。

- FCS：逐变量把非线性项加入协变量列表即可。
- 联合模型：把非线性项作为设计矩阵的列，使用带协变量的多元正态（第 3.2.2 节）。
- 多水平：第 9 将会扩展为随机系数；三次样条可通过为随机效应指定设计矩阵来拟合（Verbyla et al., 1999；Welham, 2010）。

这条规则只保证「形式上的相容」，不保证系数可识别。如果完全观测变量的非线性项与部分观测变量高度共线，填补模型可能不稳定；此时要考虑简化、惩罚或 SMC。

---

## 6.3 简单方法

本节讨论用标准软件就能实现的方法。它们各有适用场景，但没有一种能通用地解决所有派生变量问题。

### 6.3.1 先填补后变换（impute then transform）

最直接的做法是：填补阶段完全忽略派生变量，只按原始变量建立标准模型；填补完成后再在填补数据中构造平方、交互或比值。

这个做法**即使在 MCAR 下也有偏**（Von Hippel, 2009；Seaman et al., 2012b；Tilling et al., 2016）。原因是标准填补模型不允许实质模型中的非线性/交互效应存在。以 6.1.2 的二次模型为例：默认的 $X\mid Y$ 正态线性回归无法表示双峰的 $f(X\mid Y)$，填补值落在两峰之间，平方项自然被扭曲。Seaman 等（2012b）通过模拟展示了线性回归含二次效应、以及线性回归含交互时的偏倚。

结论：不要用「在实质模型不含派生变量时或许合适」的模型填补协变量，再在填补数据里重新生成派生变量。

### 6.3.2 先变换后填补／仅作另一个变量（JAV）

Von Hippel（2009）提出另一种做法：先变换后填补（transform-then-impute），White 等（2011）称之为「仅作另一个变量」（just another variable，JAV）。以平方为例，把 $Z=X^2$ 也当作一个普通变量，与 $X$ 一起填补，忽略 $Z=X^2$ 的确定性关系。

联合模型可写成

$$
(X_i,Z_i)\mid Y_i\sim N\left(
\begin{pmatrix}\mu_X\\ \mu_Z\end{pmatrix},
\begin{pmatrix}\sigma_X^2&\sigma_{XZ}\\\sigma_{XZ}&\sigma_Z^2\end{pmatrix}
\right), \tag{6.9}
$$

其中均值可依赖 $Y$。FCS 版本则在 $X\mid Y,Z$ 与 $Z\mid Y,X$ 两个线性回归之间循环。

JAV 至多是近似：第一，$X$ 与 $X^2$ 有确定性关系，而模型把它当作随机联合；第二，给定 $Y$ 时 $X$ 与 $X^2$ 不可能都正态。

Seaman 等（2012b）证明：在线性回归实质模型中，JAV 只有在 MCAR 下才给出相合的点估计；即便在 MCAR 下，Rubin 合并规则所依赖的方差估计也没有保证，因为填补模型（6.9）不可能是正确设定的。若数据为 MAR，完整记录对边际矩的估计有偏，JAV 一般给出有偏、不相合的点估计。

他们的模拟还发现：在 logistic 回归实质模型下，JAV 的表现明显更差。MCAR 下，协变量边缘正态时绝对偏倚的中位数为 23%，边缘对数正态时为 66%；MAR 下更差，5/6 的情形比先填补后变换还差。偏倚大时覆盖率可能非常低。

因此，JAV 不能作为通用方法推荐。它偶尔在 MCAR、线性模型、低维情形下接近可用，但这不足以支撑实践中的默认使用。

### 6.3.3 调整标准填补模型与被动填补

既然 JAV 不行，能否对标准填补模型作针对性调整？

**交互作用。** 设实质模型为 $E(Y)=\beta_0+\beta_1X+\beta_2Z+\beta_3XZ$，其中 $X,Z$ 为二元。若 $Y$ 有缺失，直接按实质模型填补 $Y$ 即可。关键是 $X$ 与 $Z$ 的填补模型：Tilling 等（2016）指出，$X$ 的填补模型应包含 $Y\times Z$，$Z$ 的填补模型应包含 $Y\times X$。在 FCS 中，每轮迭代都能根据最新取值被动生成这些交互项。Tilling 等报告的模拟显示，在他们考察的 MAR 情形下，该做法给出无偏估计。

**连续情形不保证。** Seaman 等（2012b）发现：若 $X,Z$ 连续、只有 $X$ 缺失，把 $Y\times Z$ 放进 $X$ 的填补模型并不能普遍消除偏倚；在某些情形下甚至比不放更差。对于二次模型，也不存在与交互平行的通用调整：没有一种「加某个 $Y$ 的函数」能普遍恢复 $f(X\mid Y)$。

**被动填补（passive imputation）** 是 FCS 中的实现技巧：不把派生变量当作独立变量填补，而是在每轮迭代中由原始变量的当前值确定性地更新它（例如先填 $X$，再令 $X^2$ 等于其平方）。它保证了填补数据中 $Z=X^2$ 的确定性关系，但**并不自动修正 $X$ 条件模型的误设**。如果 $X\mid Y$ 仍是线性正态，而真实 $X\mid Y$ 双峰，那么被动更新只是把错误的 $X$ 平方，仍然有偏。被动填补是「保持派生关系」的机制，不是「相容」的证明。

结论：调整标准模型在某些特定设定（如二元交互）下有效，但没有通用解。这正是 SMC 的动机。

### 6.3.4 预测均值匹配（PMM）

PMM 是填补连续变量的一种方法，放松了线性回归填补的正态与线性假定。它不直接使用参数预测值，而是从观测值中「借用」一个相似的供体。

对单一不完全变量 $Y$（结局或协变量）和完全观测的 $X$，一次填补的步骤是：

1. 记 $Y$ 观测的个体为 $i_o$，$Y$ 缺失的个体为 $i_m$。
2. 拟合 $Y\mid X$ 的回归模型，得到 $\hat\beta$ 与 $\hat\sigma^2$。
3. 像线性回归填补一样抽取 $\sigma^{2*}$ 与 $\beta^*$。
4. 对每个个体计算预测均值：$\hat P_i=X_i^{\top}\hat\beta$ 或 $P_i^*=X_i^{\top}\beta^*$。
5. 对每个 $i_m$，按以下距离之一选 $d$ 个潜在供体：
   - 0 型：$|\hat P_{i_o}-\hat P_{i_m}|$；
   - 1 型：$|\hat P_{i_o}-P_{i_m}^*|$；
   - 2 型：$|P_{i_o}^*-P_{i_m}^*|$。
6. 从 $d$ 个供体中随机选一个 $i_o$，令 $Y_{i_m}^*=Y_{i_o}$。

**匹配类型。** 0 型不抽取参数，因而完全不承认填补模型的参数不确定性；同一个个体在多次填补中总是选到同一批供体，导致填补间方差偏小、覆盖率偏低。1 型通常覆盖率最接近名义水平；2 型略低。软件默认不同：Stata 的 `mi impute pmm` 与 SAS 的 `proc mi` 用 2 型；R 的 `mice` 允许 1 型或 2 型；Stata 的 `ice` 允许 0/1/2 型。

**供体池 $d$。** 两个极端说明问题：

- $d=1$：每个缺失值总借同一个供体，填补间方差为 0，Rubin 方差低估。
- $d=n_{i_o}$：相当于跳过回归与匹配，随机借一个观测值，破坏 $Y$–$X$ 关系。

Morris 等（2014a）发现 $d=10$ 通常表现合理；观测点以百万计时可以用更大的 $d$。

**PMM 的失效。** 若缺失集中在匹配变量的尾部，正确取值附近没有合适供体，PMM 会有偏。图 6.2 展示这一点：X 从 1 到 30，Y 与 X 近似线性；若 Y 在 X 的两端缺失，PMM 借不到足够大或足够小的 Y，回归线被拉平；若缺失在 X 中部，PMM 表现良好。

PMM 的一个吸引力是填补值一定是观测过的值，因此有界变量（如只取正值）会被保留。但这不是使用 PMM 的理由：MI 的目标是推断有效，不是填补值表面合理（Rubin, 1996）。

相关方法：局部残差抽取（借残差而非 $Y$ 本身）、基于马氏距离的匹配、固定预测距离或按距离反比给所有供体权重（Siddique 与 Belin, 2008）。

### 6.3.5 为交互作用按组分别填补

设实质模型为

$$
E(Y)=\beta_0+\beta_1X_1+\beta_2X_2+\beta_3X_1X_2, \tag{6.10}
$$

$Y,X_1$ 连续，$X_2$ 二元。若 $X_2$ 完全观测，而 $Y,X_1$ 部分观测，由于模型对 $X_2$ 的每一组各拟合一条直线，可以：

1. 按 $X_2$ 把数据分成两组；
2. 在每组内分别用二元正态模型或等价 FCS 填补 $(Y,X_1)$，各生成 $K$ 个填补数据集；
3. 对 $k=1,\ldots,K$，把两组的第 $k$ 个填补数据集拼起来。

这是最简单、往往最稳健的做法。分组可以由单一分类变量的水平定义，也可以由多个分类变量的交互定义；唯一要求是这些分组变量在每个单位上都完全观测。即使实质模型没有包含该分类变量的全部交互，分组填补也允许——填补模型比实质模型更丰富是允许的。例如在模型中再加一个 $X_3$，即使没有 $X_2X_3$ 项，只要 $X_2$ 完全观测，按 $X_2$ 分组填补仍合理。

若分组变量本身有缺失，且可以合理假定「给定其他协变量时，分组变量缺失与 $Y$ 无关」，那么删去分组变量缺失的个案不会偏倚分析；随后在剩余观测组内分别填补。若缺失比例很大，这会丢掉大量信息，应考虑 SMC 等更复杂的方法，或把分组填补作为敏感性检查。

**示例 6.1（哮喘研究）。** 两个治疗组（活性药与安慰剂），基线及第 2、4、8、12 周测肺功能。基线完全观测；12 周时安慰剂组仅 37/90、活性组 71/90 有观测。中间访视的肺功能是辅助变量。若用六变量正态模型，把治疗组作为协变量或反应的一部分，因治疗组完全观测，二者没有差别。但数据显示两组的协方差矩阵不同：12 周测量对早期测量的依赖随治疗组变化。因此应按治疗组分别填补，各组用无结构多元正态。这个模型与「基线–时间–治疗」完整交互相容，比实质模型更丰富，但按第 2.8.3 节，这不会严重损害推断。用 $K=1000$ 次填补，按组填补得到更大的治疗效应估计；表 6.2 与图 6.3 给出原书结果（本教程不复制数据）。

当组内样本变小时，可以为若干组共享协方差矩阵、保留不同均值结构；进一步可用逆 Wishart 先验对协方差作收缩（Yucel, 2011；第 9.3.2 节）。

### 案例 6.1 哮喘研究（续）

本案例的要点不是某个具体数字，而是：**即使实质模型没有写交互，只要辅助变量与结局的关系随某个完全观测的分类变量变化，按该变量分组填补就值得考虑**。分组填补的代价是组内样本减少；当组内样本太小时，需要共享协方差或收缩。原书表 6.2 的完整记录、无交互填补与带交互填补三列，以及图 6.3 的分组散点与四分位距，都是这一点的证据；本教程只转述定性结论，不复制原图与原表。

---

## 6.4 实质模型相容填补（SMC）

前面看到，当实质模型含非线性或交互时，很多情形下无法用标准填补模型得到有效推断。本节介绍一组相关方法：为部分观测协变量构造与实质模型相容的填补模型。它们统称实质模型相容（substantive-model compatible，SMC）填补。

### 6.4.1 基本思想

先看一个完全观测的连续结局 $Y$ 与部分观测的连续协变量 $X$，实质模型为 $f(Y\mid X)$。要填 $X$，需要从 $f(X\mid Y)$ 抽取。由条件概率，

$$
f(X\mid Y)=\frac{f(Y\mid X)f(X)}{f(Y)}\propto f(Y\mid X)f(X). \tag{6.11}
$$

实质模型给出 $f(Y\mid X)$；再为 $X$ 指定一个边际模型 $f(X)$，就确定了 $f(X\mid Y)$。按构造，这样得到的 $X$ 填补模型与实质模型相容：存在一个联合模型，同时给出所指定的 $f(Y\mid X)$ 与 $f(X)$。

在二次模型的例子里，$f(Y\mid X)$ 是 $N(\beta_0+\beta_1X+\beta_2X^2,\sigma^2)$，$f(X)$ 可取 $N(\mu_X,\sigma_X^2)$。即便这个最简单的组合，$f(X\mid Y)$ 也不属于标准参数族（图 6.1），因此不能用普通回归命令直接拟合。

**MCMC 抽样。** 为参数 $(\beta,\sigma^2)$、$(\mu_X,\sigma_X^2)$ 与缺失 $X$ 选初值，然后循环：

1. 给定当前缺失 $X$ 与观测的 $Y,X$，按第 3.1 节更新实质模型参数 $(\beta,\sigma^2)$。
2. 给定 $(\beta,\sigma^2)$、$(\mu_X,\sigma_X^2)$ 与 $Y_i$，更新每个缺失 $X_i$。
3. 给定完整 $X$（观测部分加当前缺失抽样），更新 $(\mu_X,\sigma_X^2)$。

第 2 步是核心，有两种实现。

**Metropolis–Hastings。** 取提议分布 $X_i^\star\sim N(X_i,\tau^2)$，其中 $X_i$ 是当前值，$\tau^2$ 可取观测 $X$ 边际方差的一半。这是对称提议，Hastings 比为 1。对每个缺失 $i$：

1. 从 $N(X_i,\tau^2)$ 抽 $X_i^\star$；
2. 计算 $L(X_i^\star)$ 与 $L(X_i)$，其中（在二次模型下）
   $$
   L(x)=f(Y_i\mid x)f(x)
   =\frac{1}{\sqrt{2\pi\sigma^2}}\exp\left[-\frac{(Y_i-\beta_0-\beta_1x-\beta_2x^2)^2}{2\sigma^2}\right]
   \cdot\frac{1}{\sqrt{2\pi\sigma_X^2}}\exp\left[-\frac{(x-\mu_X)^2}{2\sigma_X^2}\right];
   $$
3. 以概率 $\min\{1,L(X_i^\star)/L(X_i)\}$ 接受提议，否则保留旧值。

该做法可推广到其他实质模型与派生变量（交互、更复杂的非线性），只要能够计算 $f(Y_i\mid x)$。

**拒绝抽样。** 取一个易于抽取的提议密度 $g(x)$，并找一个不依赖 $x$ 的常数 $\kappa$，使得

$$
\frac{f(Y_i\mid x)f(x)}{g(x)}\le \kappa \quad\text{对所有 }x. \tag{6.12}
$$

每次抽 $X^\star\sim g(x)$，以概率

$$
\frac{f(Y_i\mid X^\star)f(X^\star)}{\kappa\,g(X^\star)} \tag{6.13}
$$

接受；若不接受就重抽，直到接受。被接受的值恰好来自目标分布。与 MH 不同，拒绝抽样的每个接受值都是精确的目标抽样，但可能需要多次提议。

若取 $g(x)=f_X(x)$（$X$ 的边际密度），则比值简化为 $f(Y_i\mid x)/\kappa$。对正态线性实质模型，

$$
\kappa=\sup_x f(Y_i\mid x)=\frac{1}{\sqrt{2\pi\sigma^2}}, \tag{6.14}
$$

因为正态密度在残差为 0 时最大。于是接受概率为

$$
\exp\left[-\frac{(Y_i-\beta_0-\beta_1X^\star-\beta_2(X^\star)^2)^2}{2\sigma^2}\right]. \tag{6.15}
$$

若 $Y$ 是离散的（如 logistic 回归），$f(Y_i\mid x)$ 本身是概率，$\kappa=1$，接受概率就是 $f(Y_i\mid X^\star)$。若 $X$ 是分类变量，可以直接算出 $P(X=x\mid Y_i)$ 并按概率抽签；第 6.4.4 节的 SMC-FCS 与练习 6.2 会用到这一点。

**示例 6.2（原书模拟）。** 原书用 $Y=\beta_0+\beta_1X+\beta_2X^2+\varepsilon$，取 $\sigma^2=3$ 使 $R^2=0.5$，比较完整记录、先填补后变换、JAV 与 SMC（拒绝抽样）。缺失机制为：

1. MCAR：$\Pr(\text{观测 }X_i)=0.5$；
2. MAR：$\operatorname{logit}\Pr(\text{观测 }X_i)=0.37-0.41Y_i$。

每种 MI 用 $K=10$ 次填补，重复 $n_{\text{rep}}=1000$ 次，考察 $\beta_0,\beta_1,\beta_2$ 的偏倚、经验标准误与覆盖率。原书表 6.3 的定性结论是：

- 先填补后变换在 MCAR 下就严重有偏，应避免；
- JAV 在 MCAR 下无偏，MAR 下有偏；
- 完整记录在 MCAR 下无偏（已知），MAR 下有偏；
- SMC 的偏倚最小；即使其他方法无偏，SMC 的效率也不差。

本教程不复制表 6.3 的具体数值；R 复算部分用交互模型演示同一组定性结论。

### 6.4.2 潜正态联合模型 SMC

当有多个部分观测协变量 $\mathbf X=(X_1,\ldots,X_p)$ 时，需要为 $f(\mathbf X\mid\mathbf Z)$ 指定联合模型。第一种路线是（条件）多元正态：对连续变量直接用第 3.2.2 节；对二元/分类变量用第 4.3 节与第 5 章的潜正态扩展。该路线在 R 包 `jomo` 中实现（Quartagno et al., 2019）。

优点是容易推广到多水平模型（第 9 章）。局限是：多元正态意味着变量间线性相依，无法容纳 $\mathbf X$ 内的高阶关系（例如两个协变量的交互、平方）。

**ADNI 例子。** Bartlett 等（2015b）分析 $n=383$ 名轻度认知损害（MCI）患者，实质模型是 Cox 比例风险模型，研究转化为阿尔茨海默病（AD）的风险因素。许多基线变量有不可忽略的缺失。表 6.4 列出风险因素；从脑脊液测得的变量（$A\beta_{1-42}$、Tau、P-tau）的缺失与事件时间/删失/事件指示无关（$p=0.48$），但有证据表明有 AD 家族史者更可能被测量（$p=0.02$）。在不含 CSF 变量的 Cox 模型中，转化风险依赖家族史，且家族史与 CSF 缺失指示存在交互，提示完整记录分析可能有偏。

Jack 等（2010）的 Cox 模型包含 $A\beta_{1-42}$ 的二次效应。标准协变量填补无法同时与这个非线性效应和非线性的 Cox 实质模型相容（第 7.1 节）。因此需要按构造相容的 SMC。

原书表 6.5 比较了完整记录（$n=127$）、FCS 先填补后变换、潜正态 SMC、因子分解 SMC 与 SMC-FCS。定性结论：

- FCS 先填补后变换改变了若干协变量的估计，并**稀释**了 $A\beta_{1-42}$ 的二次效应，进而使线性系数也有偏；这是先填补后变换的典型表现。
- 潜正态 SMC 的 $A\beta_{1-42}$ 线性与二次效应更接近完整记录，因为它在部分观测变量的填补模型中考虑了二次效应。
- MI 的标准误小于完整记录。

具体数值见表 6.5；本教程不复制。

### 6.4.3 因子分解条件模型 SMC

第二种路线是把联合分布分解为单变量条件分布的乘积：

$$
f(\mathbf X\mid\mathbf Z)=f(X_1\mid\mathbf Z)\prod_{j=2}^{p}f(X_j\mid X_1,\ldots,X_{j-1},\mathbf Z). \tag{6.16}
$$

每个因子都是单变量模型，类型可随变量类型定制；计数、二元、有序、连续可以混合。Ibrahim 等（2002）在完全贝叶斯分析中采用这一分解；MCMC 链收敛后，自然可以生成多重填补。Erler 等（2016）在纵向线性混合模型的协变量缺失问题中进一步研究了它，并与 FCS 比较。该路线在 R 的 `JointAI`（Erler et al., 2021）、`mdmb`（Grund et al., 2021）与独立软件 `BLIMP`（Keller, 2022）中实现，也支持多水平模型。

**因子分解次序。** 一个潜在缺点是必须选择次序。Erler 等（2016）建议按缺失多少排序，从观测最完整的变量开始。不同因子分解一般导致不同的联合模型，因此不能保证推断相同；但若能选择合适的条件模型，其灵活性大于潜正态路线。ADNI 分析中用 JointAI、基于 100,000 次 MCMC 迭代得到 SMC-Factor 列；它与 SMC-Latent 大体相似，但 $A\beta_{1-42}$ 的线性系数略大、log(Tau) 系数略小，差异超出蒙特卡洛误差，可归因于对协变量联合模型的不同假定。把默认次序颠倒后结果几乎相同，支持「次序往往不关键」的猜想（Grund et al., 2021）。

### 6.4.4 实质模型相容的完全条件设定（SMC-FCS）

第三种路线不直接指定 $f(\mathbf X\mid\mathbf Z)$，而是改造 FCS：对每个部分观测协变量 $X_j$ 指定

$$
f(X_j\mid X_{-j},\mathbf Z),\qquad
X_{-j}=\{X_1,\ldots,X_{j-1},X_{j+1},\ldots,X_p\}. \tag{6.17}
$$

填补时从与实质模型相容的分布抽取：

$$
f(X_j\mid Y,\mathbf X_{-j},\mathbf Z)
\propto f(Y\mid\mathbf X,\mathbf Z)\,f(X_j\mid X_{-j},\mathbf Z). \tag{6.18}
$$

这个分布一般不是标准族，Bartlett 等（2015b）用拒绝抽样生成：从 $f(X_j\mid X_{-j},\mathbf Z)$ 提议，按 $f(Y\mid\mathbf X,\mathbf Z)/\kappa$ 接受。SMC-FCS 在 Stata 中为 `smcfcs`（Bartlett 与 Morris, 2015），在 R 中为 `smcfcs` 包，也在 BLIMP 中实现。

优点是无需在部分观测变量之间选择次序。缺点是理论基础不如联合模型稳固：若各条件模型 $f(X_j\mid X_{-j},\mathbf Z)$ 彼此不相容，算法究竟从哪个联合分布抽取并不清楚；这与标准 FCS 的理论困难同源。不过至今的经验总体良好。

ADNI 分析用 SMC-FCS、$K=1000$ 次填补，结果总体最接近 SMC-Latent。三种 SMC 方法给出的推断大体相似，而先填补后变换的 FCS 估计不同，尤其在 $A\beta_{1-42}$ 效应上。仅凭一次分析或模拟无法断言三种 SMC 中哪种普遍更优——它们对协变量联合分布作了不同假定；但三者相似说明**最关键的是「与实质模型相容」这件事本身**。

### 6.4.5 辅助变量

MI 的一个吸引力是能纳入辅助变量 $V$：它们进入填补模型，但不在实质模型中。对 SMC 方法，如何纳入 $V$ 并不显然。

一种做法是在填补阶段把 $V$ 放进结局模型（当作实质模型协变量），在分析阶段再省略。这通常可能合理，但一般不能使「含 $V$ 的填补模型」与「不含 $V$ 的实质模型」严格相容：与填补模型相配的联合模型，连同以 $V$ 为条件的结局模型，并不恰好蕴涵「省略 $V$ 后的结局模型」同一形式。例如，若事件时间在给定两个基线协变量时服从 Cox 模型，那么仅给定其中一个协变量时，事件时间不一定仍服从比例风险模型。

另一种做法是把联合填补模型设为 $f(\mathbf V\mid Y,\mathbf X,\mathbf Z)\,f(\mathbf X,\mathbf Z)$ 等，使 $X$ 的填补模型与不含 $V$ 的实质模型相容。技术上可行，但迄今实践很少。

### 6.4.6 缺失结局

若结局 $Y$ 也有缺失，SMC 方法可以直接从指定的实质模型填补 $Y$，因为实质模型常是标准回归。`smcfcs` 支持线性、logistic 与泊松实质模型的缺失结局。注意：填补 $Y$ 与填补协变量的目标不同；若实质模型只关心协变量效应，结局缺失仍可能通过 $Y$ 进入其他变量的填补模型而影响结果。

### 6.4.7 congeniality 与 compatibility 的区别

本章前面把 congeniality 与 compatibility 有些混用；严格说应当区分。

Meng（1994）的 congeniality 不直接提「实质模型」，而是关于分析师的**完整数据程序**：该程序作用于一个数据集，给出参数的点估计与方差。若存在一个贝叶斯模型，使得

1. 给定观测数据时缺失数据的预测分布与填补模型相同；
2. 给定完整数据时参数的后验均值与方差恰好等于分析师的完整数据点估计与方差，

则称完整数据程序与填补模型 congenial。满足时，用 Rubin 规则的 MI 与在该贝叶斯模型下的推断（实质）等价。

Bartlett 等（2015b）在 Liu 等（2013）基础上给出条件模型的 compatibility 定义：一组条件模型 $\{f_j(A_j\mid A_{-j},B,\theta_j)\}$ 是相容的，若存在联合模型 $g(A\mid B,\theta)$ 与一族满射 $t_j:\Theta\to\Theta_j$，使得对每个 $j$ 与 $\theta_j$，联合模型在 $t_j(\theta)=\theta_j$ 时诱导的条件分布等于 $f_j$。

在典型情形——填补数据用极大似然拟合实质模型——非信息先验下的后验均值/方差与 MLE/方差一致，于是填补模型与实质模型的 compatibility 基本等价于与分析师完整数据程序的 congeniality。本章不区分时，可以按这个等价理解。

### 6.4.8 关于 SMC 的讨论

SMC-FCS 还能解决一些实际问题。例如实质模型是 $Y$ 对 $X$ 的回归，$X$ 为右偏、仅取正值的变量（如肿瘤大小），MAR 缺失。相容的正态线性填补可能填出负值，填补值的边际分布也显然不对。可以先对 $X$ 取对数，用 $\log X\mid Y$ 的线性回归填补；但这个模型与实质模型不相容。SMC-FCS 允许「鱼与熊掌兼得」：用变换后的变量构造提议分布，使边际形状合理；拒绝规则仍以原始尺度的实质模型为准；接受后再反变换回原始尺度。这样既保持相容，又避免负值。

需要强调：当填补模型与实质模型不相容时，无需看数据就知道二者不可能同时正确；但相容只是填补模型正确设定的**必要**条件，不是充分条件。实质模型正确、填补模型相容，仍可能因为函数形式、先验、数值问题而错。

本章的 SMC 讨论并不穷尽。Beesley 与 Taylor（2021）提出另一种思路：填补协变量时忽略结局，然后对填补数据集作加权分析，给「在个体结局与实质模型下更可信」的填补记录更高权重。这样不需要专用软件即可让填补与实质模型相容，而且同一组填补数据可用于多个实质模型，权重随模型改变。

---

## 6.5 回到前述问题

介绍完 SMC 后，6.1 中的一些问题已有清楚的处理方式（平方、交互），另一些需要更具体的讨论。

### 6.5.1 比值

比值与交互相似，但有不同的问题。Morris 等（2014b）专门研究了 Qrisk 中的比值填补，主要告诫是：把比值的分子、分母作为独立变量分别填补，再构造比值，可能导致灾难性偏倚。当分母分布左尾接近 0 时，缺失的分母可能被填成接近 0 的小值，比值变得极大，在回归中杠杆极高；若填补不限制正值，分母还可能被填成接近 0 的负值，后验预测均值为 0 时正负随机，杠杆更大。

他们考虑的其他方法都没有这种高风险；对分子、分母取对数再填补似乎是稳妥策略。SMC 有更好的理据：把 SMC-FCS 加入其模拟后，表现至少与其他方法一样好。

### 6.5.2 样条

实质模型中的非线性效应常用（受限）三次样条描述（Harrell, 2015）：协变量对结局的效应（在适当尺度上）是分段三次函数，节点数与位置由分析师指定。

SMC 原则上能处理样条，只要软件能计算实质模型线性预测子中的基函数。对三次样条，R 的 `smcfcs` 可通过 `rcs()` 函数使用；Stata 中可用 `abs()` 编码正部函数（练习 6.3）。样条的基函数是 $X$ 的已知函数，因此可以像平方项一样加入拒绝规则的 $f(Y\mid X)$；难点在软件是否暴露基函数计算，而非方法本身。

### 6.5.3 分数多项式

分数多项式（FP）是另一类非线性模型。常规多项式用递增正整数幂；FP 用分数幂与负幂，且幂次不按顺序。模型写作

$$
E(Y\mid X)=\beta_0+\sum_{d=1}^{D}\beta_d X^{p_d}, \tag{6.19}
$$

$X$ 只取正值；$D$ 是维数，$D=1$ 为 FP1。幂次通常从 $\{-2,-1,-0.5,0,0.5,1,2,3\}$ 中选，$p=0$ 表示 $\log X$。选择方法是：对每个 $D$ 与每个候选幂次拟合模型，取似然最大者。注意：这说明 $p$ 是**待估参数**（离散空间），而不只是 $X$ 的固定变换；这对推断和填补都很重要。

$D>1$ 时同一幂次可重复，但第二项要乘以 $\log X$。例如 FP2 用 $X^{p_1}$ 与 $X^{p_2}\log X$（当 $p_1=p_2$）。图 6.4 展示 $Y=\beta_0+\beta_1X^3+\beta_2\log X$ 的若干曲线；即便只有两个幂次，FP 也比二次函数灵活得多（二次函数是 FP2 的一个特例）。

多变量 FP 模型用后向剔除选择：例如含两个 FP 幂次的 $X$ 与不含 $X$ 的模型可在 4 个自由度上比较（每个 $\beta$ 与每个 $p$ 各占自由度，因为 $p$ 是参数）；若保留 $X$，再把 FP2 与含 $X^1$ 的模型在 3 个自由度上比较，最后与最优 FP1 比较。细节见 Royston 与 Sauerbrei（2008）。

**带缺失 $X$ 的 FP 填补有三个挑战：**

1. $X$ 必须为正，填补必须尊重；
2. 即使固定维数（如 FP1），$p$ 的不确定性也要纳入填补；而在平方项的 SMC 中，指数是固定的；
3. 实质模型通常在填补前并未确定，而要依据 MI 结果选择；很难与候选模型集合中的所有模型都相容。

Morris 等（2015）提出一个近似相容的 FP1 程序（单个不完全 $X$）：

1. 用贝叶斯自助法（或近似贝叶斯自助法）从完整病例中抽一个重加权样本；
2. 对每个候选幂次 $p$，拟合 $X^p$ 对 $Y$ 的线性回归；把其他协变量也放入，使填补模型与「$Y$ 对 $X^p$ 及其他协变量回归」的实质模型相容；
3. 选择使 $\log L+J$ 最大的 $p$，记为 $p^*$；$L$ 是似然，$J$ 是 Jacobian，用于标准化从 $X$ 到 $X^p$ 的变换；
4. 用标准线性回归填补 $X^{p^*}$ 的缺失值；
5. 反变换得到 $X^*$。

$p^*$ 可视为 $p$ 后验的一个抽样，因为它来自贝叶斯自助样本的最大值。程序必须保证 $X^*>0$：可用截断正态或 PMM。该程序是单变量填补，可嵌入 FCS 处理多个不完全变量，也可用于多变量 FP。

**贝叶斯自助法。** 它是不从参数后验抽样、而直接对观测重加权以模拟后验的技巧（Rubin 与 Schenker, 1986）：

1. 抽 $n-1$ 个 $U(0,1)$ 并排序；
2. 令 $p_1=u_1$，$p_i=u_i-u_{i-1}$，$p_n=1-u_{n-1}$；
3. 以概率 $p_i$ 对 $n$ 个观测有放回重抽样。

Rubin（1981）证明这模拟了统计量在正比于 $\prod_i p_i^{-1}$ 的非正常先验下的后验；近似贝叶斯自助法则从缩放多项分布抽权重。对 FP2，可用 SMC-FCS：把实质模型定义为含该对幂次的 FP 模型，比较似然选最优；为保证 $X^*>0$，可对提议分布取 $\log X$ 变换，或使用 PMM（后者尚未在软件中普遍实现）。计算量很大，多变量 FP 尤其如此，可能需要限制候选幂次对。

### 6.5.4 含条件问题或「跳题」的填补

问卷中，某一题的回答常决定后续问题是否适用。例如问「是否有有偿工作」；回答「是」的人继续问工作性质与报酬，回答「否」的人跳过。对这类数据，条件问题只应在跳题变量使其适用时填补。

**示例 6.3（青少年队列研究，YCS）。** GCSE 成绩可想象为一系列问题的结果：

1. 是否取得任何 G 级或以上的 GCSE？
2. 若是，哪些科目、什么等级？（若否，跳过。）

每个等级有分值（$A/A^\star=7$ 到 $G=1$），加总并以 84 封顶。图 6.5 是至少通过一门 G 级或以上者的 GCSE 得分直方图；64,045 人中有 2,468 人（3.9%）没有任何 GCSE。YCS 中 GCSE 得分只有很小比例缺失；假定得分正态、把负的填补值截为 0，可能与更复杂方法相近，且可接受。

更一般地，若变量在某个值有尖峰（大量零），直接建模很棘手；把它看作「二元跳题指示 + 在该指示为 1 时的反应」，可绕开尖峰，并与零膨胀/混合模型文献相连。即使数据没有显式跳题结构，这种表示也可能有用。

设实质模型为

$$
E(Y)=\beta_0+\beta_1X_1+\beta_2X_2+\beta_3X_3+\beta_4X_2X_3, \tag{6.20}
$$

$Y,X_1,X_3$ 连续，$X_2$ 是 $X_3$ 的跳题指示：$X_2=0$ 时 $X_3$ 不问、可能无定义。跳题是交互的特殊情形：通常我们会放 $X_2,X_3,X_2X_3$，但跳题时不放 $X_3$ 主效应（因为 $X_2=0$ 时它不相关）。

关键结构：若 $X_2$ 二元且 $X_3$ 已观测，则 $X_2$ 不可能缺失。个体要么 $(X_2=1,X_3$ 观测或缺失$)$，要么 $(X_2,X_3)$ 都缺失。真实 $X_2=0$ 的人没有「缺失的 $X_3$」；若我们为某人填出 $X_2=0$，就不需要填 $X_3$。这使 FCS 比联合模型更有吸引力：某些 FCS 实现能只在满足另一变量取值的数据行子集内填补。

**跳题变量完全观测。** 若 $X_2$ 无缺失，可在 $X_2=1$ 的子集内用 $f(X_3\mid Y,X_1,X_2=1)$ 填补 $X_3$。若软件不能限制子集，也可以照常填，但从 $X_3$ 的填补模型中删去 $X_2$：因为 $X_2=0$ 时 $X_3$ 总缺失，没有信息估计 $X_2$ 对 $X_3$ 的效应。FCS 每轮只用目标变量最初观测的行拟合，因此只有 $X_3$ 观测者（从而 $X_2=1$）影响 $X_3$ 模型。其他变量的填补模型中，放 $X_2$ 与 $X_2X_3$、不放 $X_3$ 主效应，使 $X_2=0$ 者的 $X_3$ 填补值不影响填补过程。

联合模型做法：以 $X_2$ 为条件，但对 $X_3$ 的模型不以 $X_2$ 为条件；拟合后丢弃 $X_2=0$ 者的 $X_3$ 填补值。注意这些被丢弃的 $X_3$ 值在拟合时似乎会影响 $(Y,X_1)$ 的填补；但它们只是给定 $(Y,X_1,X_2=0)$ 的抽样，预计不会有害。

**跳题变量有缺失。** 设 $X_2$ 有缺失（凡 $X_2$ 缺失而 $X_3$ 观测者，令 $X_2=1$）。FCS 中额外指定 $P(X_2=1\mid Y,X_1)$ 填补 $X_2$，并从该模型删去 $X_3$。联合模型中，把 $X_2$ 通过潜正态结构作为反应纳入，并约束给定 $(Y,X_1)$ 时 $X_3$ 与 $X_2$ 的依赖为零：精度矩阵（协方差矩阵 $\Omega$ 的逆）对应非对角元设为零，$\Omega^{-1}_{3,4}=\Omega^{-1}_{4,3}=0$。

**样本量变化。** 对 $X_2$ 缺失的个体，不同填补数据集里 $X_2$ 可能被填成 0 或 1；若实质模型只拟合 $X_2=1$ 的子集，不同填补的样本量不同。这本身不是计算错误：实质模型仍可在每个填补数据集上拟合并合并；但样本量随填补变化，且小于填补所用数据，Rubin 规则一般不成立，推断偏保守。多数情况下影响不大；亚组分析中若亚组部分缺失，也有同样问题。

**推广。** 多个跳题变量、多个跳题指示都可直接推广。FCS：填补跳题指示时不放入相应条件变量；填补条件变量时限制在其跳题指示的观测值/当前填补值所界定的子集。联合模型：约束协方差矩阵，使跳题指示与相应跳题变量不相关。

## 教学补充：一张方法选择表

| 情形 | 首选 | 次选/检查 | 不要做 |
|---|---|---|---|
| 二元交互，分组变量完全观测 | 按组填补 | 在填补模型放 $Y\times Z$ | 只在边际模型放主效应 |
| 交互，分组变量有缺失但可忽略 | 删去缺失组后按组填补 | SMC | 直接当完全观测分组 |
| 平方/连续非线性，$X$ 缺失 | SMC（拒绝/MH） | 若软件支持，SMC-FCS | 先填补后变换、JAV |
| 比值，组分可能接近 0 | 对数尺度填补或 SMC | 检查负分母与极端比值 | 分别正态填补分子分母 |
| 总分，条目多 | 条目层 FCS + 被动总分 | 总分层次填补（条目同时缺失） | 按观测比例硬缩放 |
| 复合终点 | 填组分，被动生成复合终点 | 按随机化组分层 | 用 $Y_a$ 直接推导 $Y$ 后做完整记录 |
| 派生变量完全观测 | 在部分观测变量的填补模型放其非线性项 | 联合模型加设计列 | 忽略其存在 |
| 跳题 | FCS 子集填补 | 联合模型 + 协方差约束 | 对不适用者填 $X_3$ |
| 辅助变量 | 填补模型含 $V$，分析模型不含 | 敏感性分析 | 宣称严格相容 |

## 交互演示

### 图 6.1　二次模型下的 X|Y：双峰条件分布

```html
<div class="viz" data-viz id="viz-06-cond">
  <div class="viz-head">
    <p class="viz-title">图 6.1　二次模型下的 X|Y：双峰条件分布</p>
    <p class="viz-sub">原书图 6.1 的重新绘制（改为条件密度视图）。教学构造：Y = 0.2X + β₂X² + ε，X ~ N(0.5,1)，ε ~ N(0,1)。拖动 β₂ 与 Y，看 f(X|Y) 何时双峰，以及线性正态近似怎样落在两峰之间。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v6-b2">β₂ <output id="v6-b2-out">2.0</output></label>
        <input type="range" id="v6-b2" min="0" max="2.5" step="0.1" value="2">
      </div>
      <div class="ctl">
        <label for="v6-y0">Y 的取值 <output id="v6-y0-out">3.0</output></label>
        <input type="range" id="v6-y0" min="-1" max="8" step="0.1" value="3">
      </div>
    </div>
    <div id="v6-cond-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v6-cond-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>真实 f(X|Y)（归一化）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>线性正态近似</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v6-cond-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var b2 = document.getElementById("v6-b2");
    var y0 = document.getElementById("v6-y0");
    var ob = document.getElementById("v6-b2-out");
    var oy = document.getElementById("v6-y0-out");
    var read = document.getElementById("v6-cond-readout");

    function raw(x, b, y) {
      var eta = 0.2 * x + b * x * x;
      return Math.exp(-0.5 * (y - eta) * (y - eta)) *
             Math.exp(-0.5 * (x - 0.5) * (x - 0.5));
    }

    function draw() {
      var b = +b2.value, y = +y0.value;
      ob.textContent = b.toFixed(1);
      oy.textContent = y.toFixed(1);
      var xs = P.linspace(-4, 4, 241);
      var vals = xs.map(function (x) { return raw(x, b, y); });
      var mx = Math.max.apply(null, vals);
      vals = vals.map(function (v) { return v / mx; });

      var cov = 0.2 + b;                       // Cov(X,Y)
      var varY = 0.04 + 2 * b * b + 0.4 * b + 1;
      var mu = 0.5 + (cov / varY) * (y - (0.1 + 1.25 * b));
      var sd = Math.sqrt(Math.max(0.08, 1 - cov * cov / varY));
      var norm = xs.map(function (x) {
        var z = (x - mu) / sd;
        return Math.exp(-0.5 * z * z);
      });
      var nmx = Math.max.apply(null, norm);
      norm = norm.map(function (v) { return 0.78 * v / nmx; });

      var chart = new P.Chart(host, {
        height: 360,
        margin: { top: 18, right: 26, bottom: 50, left: 64 },
        xDomain: [-4, 4], yDomain: [0, 1.06],
        xTickValues: [-4, -2, 0, 2, 4],
        xLabel: "X", yLabel: "相对密度"
      });
      chart.setScales().axes();
      chart.line(xs.map(function (x, i) { return [x, vals[i]]; }),
                 { color: "var(--series-1)", width: 2.4 });
      chart.line(xs.map(function (x, i) { return [x, norm[i]]; }),
                 { color: "var(--series-2)", width: 2, dash: "5 4" });

      var peaks = [];
      for (var i = 1; i < vals.length - 1; i++) {
        if (vals[i] > vals[i - 1] && vals[i] >= vals[i + 1] && vals[i] > 0.2) {
          peaks.push([xs[i], vals[i]]);
        }
      }
      if (peaks.length) chart.dots(peaks, { color: "var(--series-1)", r: 4.5 });

      var disc = 0.04 + 4 * b * y;
      var two = (b > 0.05 && disc > 0 && y > 0);
      read.innerHTML =
        "当前 β₂ = <b>" + b.toFixed(1) + "</b>，Y = <b>" + y.toFixed(1) + "</b>；" +
        "判别式 0.2² + 4β₂Y = <b>" + disc.toFixed(2) + "</b>。" +
        (two ? "方程 Y = 0.2X + β₂X² 有两个实根，条件密度呈双峰。"
             : "条件密度只有一个主峰（或双峰不明显）。") +
        "<br>虚线是「最佳线性正态近似」：均值 " + mu.toFixed(2) + "、标准差 " + sd.toFixed(2) +
        "；它把填补值放在两峰之间，而真实条件分布在两峰附近才有质量。" +
        "这就是默认线性填补在二次模型下失效的几何原因。";
    }
    b2.addEventListener("input", draw);
    y0.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 当 $Y$ 高于二次函数的最小值时，方程有两个根，$f(X\mid Y)$ 有两个峰；默认的正态回归只有一个中心。
2. 线性近似不是「略有偏差」，而是把概率质量放在真实分布的低密度区；填补值因此系统性错位。
3. $\beta_2=0$ 时条件分布退化为单峰正态；二次效应越强、$Y$ 越远离顶点，双峰越明显。

### 图 6.2　PMM：尾部缺失与中部缺失

```html
<div class="viz" data-viz id="viz-06-pmm">
  <div class="viz-head">
    <p class="viz-title">图 6.2　PMM：尾部缺失与中部缺失</p>
    <p class="viz-sub">原书图 6.2 的重新绘制。教学构造：X = 1,…,30，Y = X + 噪声；选择缺失位置与供体池 d，看 PMM 的回归线怎样偏。实心点是观测，空心圆是缺失真值，叉号是 PMM 填补值。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v6-miss">缺失位置</label>
        <select id="v6-miss">
          <option value="tails" selected>两端尾部</option>
          <option value="center">中间区域</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v6-d">供体池 d <output id="v6-d-out">5</output></label>
        <input type="range" id="v6-d" min="1" max="15" step="1" value="5">
      </div>
    </div>
    <div id="v6-pmm-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v6-pmm-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>观测</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>缺失真值</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>PMM 填补</span>
      <span class="item"><span class="swatch" style="background:var(--ink-2)"></span>全数据回归</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>PMM 后回归</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v6-pmm-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var sel = document.getElementById("v6-miss");
    var dsl = document.getElementById("v6-d");
    var dout = document.getElementById("v6-d-out");
    var read = document.getElementById("v6-pmm-readout");

    var X = [], Y = [];
    var noise = [0.12, -0.45, 0.33, 0.08, -0.22, 0.51, -0.37, 0.19, 0.42, -0.11,
                 0.27, -0.29, 0.05, 0.36, -0.18, 0.44, -0.51, 0.14, -0.07, 0.23,
                 -0.34, 0.48, 0.02, -0.25, 0.31, -0.41, 0.17, 0.39, -0.13, 0.09];
    for (var i = 0; i < 30; i++) { X.push(i + 1); Y.push(i + 1 + noise[i]); }

    function ols(xs, ys) {
      var n = xs.length, sx = 0, sy = 0, sxx = 0, sxy = 0;
      for (var i = 0; i < n; i++) {
        sx += xs[i]; sy += ys[i]; sxx += xs[i] * xs[i]; sxy += xs[i] * ys[i];
      }
      var b = (n * sxy - sx * sy) / (n * sxx - sx * sx);
      return { b: b, a: (sy - b * sx) / n };
    }

    var seed = 987654321;
    function rnd() {
      seed = (1664525 * seed + 1013904223) >>> 0;
      return seed / 4294967296;
    }

    function draw() {
      var d = +dsl.value;
      dout.textContent = d;
      var missIdx = sel.value === "tails"
        ? [0, 1, 2, 27, 28, 29]
        : [12, 13, 14, 15, 16, 17];
      var obs = [], obY = [];
      for (var i = 0; i < 30; i++) {
        if (missIdx.indexOf(i) < 0) { obs.push(i); obY.push(Y[i]); }
      }
      var obsX = obs.map(function (i) { return X[i]; });
      var fit0 = ols(obsX, obY);
      var pred = X.map(function (x) { return fit0.a + fit0.b * x; });
      var impY = Y.slice();
      seed = 987654321;
      missIdx.forEach(function (i) {
        var donors = obs.slice().sort(function (a, b) {
          return Math.abs(pred[a] - pred[i]) - Math.abs(pred[b] - pred[i]);
        }).slice(0, d);
        impY[i] = Y[donors[Math.floor(rnd() * donors.length)]];
      });
      var fit1 = ols(X, impY);
      var full = ols(X, Y);

      var chart = new P.Chart(host, {
        height: 380,
        margin: { top: 18, right: 26, bottom: 50, left: 58 },
        xDomain: [0, 31], yDomain: [0, 34],
        xLabel: "X", yLabel: "Y"
      });
      chart.setScales().axes();
      chart.line([[1, full.a + full.b], [30, full.a + full.b * 30]],
                 { color: "var(--ink-2)", width: 1.6 });
      chart.line([[1, fit1.a + fit1.b], [30, fit1.a + fit1.b * 30]],
                 { color: "var(--series-2)", width: 2, dash: "5 4" });
      chart.dots(obs.map(function (i) { return [X[i], Y[i]]; }),
                 { color: "var(--series-1)", r: 4 });
      missIdx.forEach(function (i) {
        chart.text(chart.x(X[i]), chart.y(Y[i]), "○",
                   { anchor: "middle", size: 13, color: "var(--ink-3)" });
        chart.text(chart.x(X[i]), chart.y(impY[i]), "×",
                   { anchor: "middle", size: 16, weight: 700, color: "var(--series-2)" });
      });
      var mae = 0;
      missIdx.forEach(function (i) { mae += Math.abs(impY[i] - Y[i]); });
      mae /= missIdx.length;
      read.innerHTML =
        "供体池 d = <b>" + d + "</b>；缺失 " + missIdx.length + " 个。" +
        "全数据斜率 = <b>" + full.b.toFixed(2) + "</b>，PMM 后斜率 = <b>" + fit1.b.toFixed(2) + "</b>；" +
        "填补值平均绝对误差 = <b>" + mae.toFixed(2) + "</b>。" +
        (sel.value === "tails"
          ? "<br>两端缺失时，观测到的 X 没有足够大/小的供体，PMM 借不到尾部 Y，回归线被拉平。"
          : "<br>中间缺失时，两侧都有合适供体，PMM 的回归线接近全数据线。") +
        " d 太小会使同一缺失值反复借同几个供体（填补间方差不足）；d 太大会退化为随机借值。";
    }
    sel.addEventListener("change", draw);
    dsl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 缺失位置决定供体是否存在于正确区域；MAR 本身不保证 PMM 可用，尾部缺失是典型反例。
2. $d$ 控制「借值的随机性」：太小则填补间方差不足，太大则破坏 $Y$–$X$ 关系。
3. 实心/空心/叉号分别是观测、真值、填补；PMM 的填补值一定来自观测，但这不等于推断有效。

### 图 6.3　SMC 拒绝抽样：从 f(X|Y) 抽 X

```html
<div class="viz" data-viz id="viz-06-reject">
  <div class="viz-head">
    <p class="viz-title">图 6.3　SMC 拒绝抽样：从 f(X|Y) 抽 X</p>
    <p class="viz-sub">教学构造（不是原书图）：目标 f(X|Y) ∝ f(Y|X)f(X)，提议分布取 X 的边际正态 N(0.5,1)。在目标曲线下方接受、上方拒绝；柱形是 600 次提议中被接受的 X 的分布。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v6-rb2">β₂ <output id="v6-rb2-out">2.0</output></label>
        <input type="range" id="v6-rb2" min="0" max="2.5" step="0.1" value="2">
      </div>
      <div class="ctl">
        <label for="v6-ry">Y 的取值 <output id="v6-ry-out">3.0</output></label>
        <input type="range" id="v6-ry" min="-1" max="8" step="0.1" value="3">
      </div>
      <div class="ctl">
        <button type="button" id="v6-resample">重新抽 600 次</button>
      </div>
    </div>
    <div id="v6-reject-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v6-reject-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>目标 f(X|Y)</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>提议 N(0.5,1)</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>接受值的直方图</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v6-reject-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var b2 = document.getElementById("v6-rb2");
    var y0 = document.getElementById("v6-ry");
    var ob = document.getElementById("v6-rb2-out");
    var oy = document.getElementById("v6-ry-out");
    var btn = document.getElementById("v6-resample");
    var read = document.getElementById("v6-reject-readout");

    function targetRaw(x, b, y) {
      var eta = 0.2 * x + b * x * x;
      return Math.exp(-0.5 * (y - eta) * (y - eta)) *
             Math.exp(-0.5 * (x - 0.5) * (x - 0.5));
    }
    function prop(x) { return Math.exp(-0.5 * (x - 0.5) * (x - 0.5)); }

    var seed = 24681357;
    function rnd() {
      seed = (1664525 * seed + 1013904223) >>> 0;
      return seed / 4294967296;
    }
    function rnorm() {
      var u1 = Math.max(rnd(), 1e-12), u2 = rnd();
      return Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
    }

    function draw() {
      var b = +b2.value, y = +y0.value;
      ob.textContent = b.toFixed(1);
      oy.textContent = y.toFixed(1);
      var xs = P.linspace(-4, 4, 241);
      var raw = xs.map(function (x) { return targetRaw(x, b, y); });
      var mx = Math.max.apply(null, raw);
      var tar = raw.map(function (v) { return v / mx; });
      var pp = xs.map(prop);
      var pmx = Math.max.apply(null, pp);
      var propn = pp.map(function (v) { return 0.9 * v / pmx; });

      var N = 600, bins = new Array(48).fill(0), acc = 0;
      seed = 24681357;
      for (var k = 0; k < N; k++) {
        var x = 0.5 + rnorm();
        var eta = 0.2 * x + b * x * x;
        var p = Math.exp(-0.5 * (y - eta) * (y - eta));
        if (rnd() < p) {
          acc++;
          var bi = Math.floor((x + 4) / 8 * 48);
          if (bi >= 0 && bi < 48) bins[bi]++;
        }
      }
      var bmax = Math.max.apply(null, bins) || 1;

      var chart = new P.Chart(host, {
        height: 360,
        margin: { top: 18, right: 26, bottom: 50, left: 64 },
        xDomain: [-4, 4], yDomain: [0, 1.06],
        xTickValues: [-4, -2, 0, 2, 4],
        xLabel: "X", yLabel: "相对密度"
      });
      chart.setScales().axes();
      for (var j = 0; j < 48; j++) {
        if (!bins[j]) continue;
        var xb = -4 + j * 8 / 48;
        chart.rect(xb, 0, 8 / 48 * 0.96, 0.72 * bins[j] / bmax,
                   { color: "var(--series-3)", opacity: 0.28 });
      }
      chart.line(xs.map(function (x, i) { return [x, tar[i]]; }),
                 { color: "var(--series-1)", width: 2.4 });
      chart.line(xs.map(function (x, i) { return [x, propn[i]]; }),
                 { color: "var(--series-2)", width: 2, dash: "5 4" });
      read.innerHTML =
        "β₂ = <b>" + b.toFixed(1) + "</b>，Y = <b>" + y.toFixed(1) + "</b>；" +
        "600 次提议中接受 <b>" + acc + "</b> 次，接受率 <b>" + (acc / N).toFixed(3) + "</b>。" +
        "<br>接受概率是 exp[−(Y−0.2X−β₂X²)²/2]；它正是 f(Y|X) 除以正态上界 κ。" +
        "接受值的直方图应贴合目标曲线；若两峰都出现，说明抽样跨过了两个根。" +
        "拒绝抽样的每个接受值都是精确目标抽样，但接受率低时要多次提议。";
    }
    b2.addEventListener("input", draw);
    y0.addEventListener("input", draw);
    btn.addEventListener("click", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 提议分布是 $X$ 的边际正态，目标分布是 $f(Y|X)f(X)$；两者形状不同，接受/拒绝把提议「校正」成目标。
2. 接受概率是 $f(Y|X)/\kappa$，在残差为 0 时最大；$\kappa=1/\sqrt{2\pi\sigma^2}$ 是正态密度的上界。
3. 二次模型下目标可能双峰；只要提议覆盖两峰，接受值的直方图会同时出现两个峰。若接受率太低，计算成本会很高。

---


## 案例 6.2　设计一个含交互与平方的 MI 分析

某临床试验的实质模型为

$$
E(Y)=\beta_0+\beta_1T+\beta_2X+\beta_3X^2+\beta_4TX,
$$

其中 $T$ 是二水平随机化组（完全观测），$X$ 是基线连续协变量（约 20% 缺失），$Y$ 是 12 周连续结局（约 15% 缺失）。分析步骤如下：

1. **写清派生结构**：实质模型含 $X^2$ 与 $TX$。$T$ 完全观测，$X^2$ 由 $X$ 确定，$TX$ 由 $T$ 与 $X$ 确定。
2. **检查缺失模式**：$Y$ 与 $X$ 的缺失是否重叠；若重叠很小，按 $T$ 分组后分别填补是最简单方案。
3. **首选路线**：按 $T$ 分组，每组内用 FCS 或二元正态填补 $(Y,X)$，并在 $X$ 的填补模型里加入 $Y$；若组内样本足够，这一步已经容纳了 $T$ 与 $X$ 的交互。
4. **次选路线**：若组内样本不足，用 SMC（`smcfcs` 或自写拒绝抽样），实质模型直接写含 $X^2$ 与 $TX$；$X$ 的提议分布取正态或对数正态。
5. **不要做**：先用 $X\mid Y,T$ 的线性模型填 $X$，再在填补数据里构造 $X^2$ 与 $TX$——这正是先填补后变换，会稀释二次与交互效应。
6. **敏感性**：改变 $X$ 的边际模型（正态 vs 对数正态）；改变分组填补与 SMC 的比较；检查 $Y$ 缺失机制（MAR vs 更悲观的 MNAR）。
7. **报告**：给出各方法的 $\beta_3,\beta_4$ 估计与 CI，说明是否对填补路线敏感；若结论敏感，以 SMC 为主分析，把分组填补作为支持性分析。

> 本案例是**教学构造**，不是原书案例。

## R 复算：交互模型下的先填补后变换与 SMC

`code/chapter-06.R` 是教学实现，不是原书代码；数据为教学构造，非原书数据。2026-11-19 在 R 4.6.0 实跑，退出码 0，输出如下（原样贴入）：

```text
=== 1. 交互模型的模拟：完整记录、先填补后变换、SMC ===
真值：X1 ~ Bern(0.5)；X2|X1 ~ Bern(0.25 + 0.5 X1)；
Y = X1 + X2 + X1 X2 + N(0,1)，n = 2000。
缺失：MCAR 下 X1、X2 各 50%；MAR 下 logit Pr(观测) = 0.3 - 0.6 (Y-mean(Y))/sd(Y)。
每种 MI 用 K = 10 次填补，重复 100 次。

MCAR（偏倚；交互项的经验标准误与覆盖率）:
 method    b_int     b_X1     b_X2   b_intx se_intx cov_intx
     CR  0.00614  0.00641 -0.00557 -0.00884  0.2211     0.94
    ITT -0.04897  0.20566  0.20430 -0.41164  0.0978     0.09
    SMC  0.00765 -0.01015 -0.01293  0.01701  0.1671     0.95

MAR:
 method    b_int     b_X1    b_X2   b_intx se_intx cov_intx
     CR -0.21991 -0.06144 -0.0435 -0.06953  0.1818     0.93
    ITT -0.04671  0.19815  0.2010 -0.38881  0.0818     0.05
    SMC  0.00051 -0.00313  0.0002  0.00262  0.1466     0.89

读法：先填补后变换把交互项向 0 拉（负偏），SMC 的交互项偏倚最小；
完整记录在 MCAR 下无偏、MAR 下主效应与交互项都有偏。

=== 2. 比值：分母接近 0 时的组件式填补 ===
观测到的分母摘要：min = 0.952 ，1% 分位 = 1.909 
组件式正态填补：负分母 2 个；最小分母 -5.67 ；最大比值 1161 
对数尺度填补：负分母 0 个；最小分母 0.952 ；最大比值 45.29 
观测比值的 99.5% 分位： 30.21 ；对数填补后： 30.21 
说明：组件式填补一旦把分母填成接近 0 或负值，比值会出现极大杠杆；
对数尺度填补天然保持分母为正，尾部也稳定得多。

=== 3. 离散协变量的 SMC 直接抽样公式（练习 6.2 的数值核对） ===
P(X=1)=0.4, P(X=2)=0.6；logit P(Y=1|X=1)=-0.3, X=2: 0.7；观测 Y=1。
似然： 0.4256  0.6682 ；后验 P(X=s|Y)： 0.298  0.702 
直接按后验概率抽签即可；连续 X 时把求和换成积分，就需要拒绝抽样。
```

**读这个输出时要抓住的五点**：

- **先填补后变换（ITT）的交互项被严重拉向 0**：MCAR 下偏倚约 −0.412，MAR 下约 −0.389，而真实交互是 1。覆盖率只有 0.09 与 0.05，即置信区间几乎从不覆盖真值。这与书中「边际模型把交互固定为零」的机制一致；主效应也各有约 0.2 的正偏倚。
- **SMC 的交互项偏倚接近 0**：MCAR 下 0.017，MAR 下 0.003；覆盖率 0.95 与 0.89。MAR 下覆盖率 0.89 略低于名义 0.95，说明有限样本与 MCMC 误差仍有影响。
- **完整记录在 MCAR 下无偏**（交互项偏倚 −0.009，覆盖率 0.94）；MAR 下有偏：截距 −0.220、交互项 −0.070，覆盖率为 0.93。
- **SMC 的经验标准误更大**（0.167 vs ITT 的 0.098）：它没有把交互「固定」掉，而是承认填补的不确定性，因此更保守，换取覆盖率。
- **比值部分**：组件式正态填补把两个分母填成负值，最小分母 −5.67，最大比值 1161；对数尺度填补没有负分母，最大比值 45.29，与观测 99.5% 分位 30.21 同量级。这与 Qrisk 的机制一致：分母接近 0 时，比值的杠杆极大。
- **离散协变量**：$P(X=s\mid Y)\propto f(Y\mid X=s)P(X=s)$，归一化后按概率抽签；本数值核对给 0.298 与 0.702。连续 $X$ 把求和换成积分，就需要拒绝抽样或 MH。

## 练习

<div class="exercise">
<div class="ex-num">练习 6.1　交互项为什么被「固定为零」</div>
<p>设 $X_1,X_2$ 二元，$E(Y)=\beta_0+\beta_1X_1+\beta_2X_2+\beta_3X_1X_2$。若分别用 $X_1\mid Y$ 与 $X_2\mid Y$ 的 logistic 回归填补，再在填补数据中计算 $X_1X_2$。用一句话说明为什么这等价于把 $\beta_3$ 固定为零，并指出这个说法在哪种意义上是「近似」的。</p>
<details><summary>展开答案</summary>
<div><p>分别填补意味着 $X_1$ 与 $X_2$ 在给定 $Y$ 后条件独立；于是 $E(X_1X_2\mid Y)=E(X_1\mid Y)E(X_2\mid Y)$，乘积完全由两个边际预测决定，没有任何额外参数去拟合 $X_1X_2$ 与 $Y$ 的关系。说它「近似」是因为填补模型仍保留 $Y$ 与各主效应的关系，乘积项并非严格等于常数，而是被约束在两个边际预测的乘积上；但相对真实交互，它没有自由度去表达偏离。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.2　离散协变量的 SMC 直接抽样</div>
<p>设 $X\in\{1,2,3\}$，$P(X=s)=(0.2,0.3,0.5)$。实质模型为 logistic：$\operatorname{logit}P(Y=1\mid X=1)=-0.5$，$X=2$ 为 $0.3$，$X=3$ 为 $1.0$。观测到 $Y=1$。求 $P(X=s\mid Y=1)$ 并按它写出一次抽样的算法。</p>
<details><summary>展开答案</summary>
<div><p>$f(Y=1\mid X=s)$ 分别为 $0.3775,0.5744,0.7311$。乘先验：$0.0755,0.1723,0.3656$，和 $0.6134$。归一化：$0.123,0.281,0.596$。算法：抽 $U\sim U(0,1)$；若 $U<0.123$ 取 1，若 $U<0.404$ 取 2，否则取 3。连续 $X$ 时把这三个概率换成密度并按 6.4.1 的拒绝抽样处理。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.3　拒绝抽样的接受概率</div>
<p>在正态线性实质模型 $Y\sim N(\beta_0+\beta_1X+\beta_2X^2,\sigma^2)$ 下，取提议分布 $g(x)=f_X(x)$。证明 $\kappa=1/\sqrt{2\pi\sigma^2}$，并写出接受概率。若 $Y$ 是二元的呢？</p>
<details><summary>展开答案</summary>
<div><p>$f(Y\mid x)/\kappa=\sqrt{2\pi\sigma^2}f(Y\mid x)=\exp[-(Y-\beta_0-\beta_1x-\beta_2x^2)^2/(2\sigma^2)]\le 1$，等号在残差为 0 时成立，所以 $\kappa$ 是上界。接受概率即该指数式。若 $Y$ 二元，$f(Y\mid x)$ 本身是概率，$\kappa=1$，接受概率就是 $f(Y_i\mid x)$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.4　JAV 在 MCAR 下为什么「近似」可用</div>
<p>说明 JAV 在 MCAR、线性回归实质模型下为什么给出相合的点估计，并指出它在哪些方面仍然不可靠。</p>
<details><summary>展开答案</summary>
<div><p>MCAR 时完整记录对均值、交叉乘积等边际矩相合；JAV 的联合正态模型（6.9）只需这些矩就能确定参数，因此从填补数据算出的平方和与交叉乘积相合，进而实质模型参数相合。不可靠之处：$X$ 与 $X^2$ 不可能在给定 $Y$ 时都正态，填补模型必然误设，Rubin 方差不保证有效；MAR 下边际矩本身有偏，点估计也不相合；logistic 实质模型下偏倚更大。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.5　PMM 的供体池</div>
<p>$d=1$ 与 $d=n_{i_o}$ 分别会有什么后果？为什么 Morris 等建议 $d=10$？</p>
<details><summary>展开答案</summary>
<div><p>$d=1$ 时每个缺失值总借同一个供体，填补间方差为 0，Rubin 方差低估、覆盖率偏低。$d=n_{i_o}$ 时相当于随机借一个观测值，破坏 $Y$–$X$ 关系，等价于无信息填补。$d=10$ 在两者之间：既保留匹配的信息，又给随机选择留出空间，模拟显示统计性质通常合理。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.6　派生变量完全观测时的填补模型</div>
<p>实质模型为 $E(Y)=\beta_0+\beta_1X_1+\beta_2X_2^2$，$X_1$ 部分观测，$X_2$ 完全观测。写出相容的 $X_1\mid Y,X_2$ 填补模型，并说明为什么不能只用 $X_2$ 的主效应。</p>
<details><summary>展开答案</summary>
<div><p>由 6.2.1 的推导，$E(X_1\mid Y,X_2)$ 含 $X_2^2$ 项，因此填补模型应为 $X_1=\gamma_0+\gamma_1Y+\gamma_2X_2+\gamma_3X_2^2+\varepsilon$。只用主效应会遗漏 $X_2^2$ 对 $Y$ 的影响经条件正态传递到 $X_1$ 的部分，导致 $X_1$ 的填补与实质模型不相容，$\beta_2$ 的估计被稀释。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.7　分组填补还是 SMC</div>
<p>实质模型含 $TX$ 交互，$T$ 完全观测、$X$ 缺失 20%。在什么情况下你会优先按 $T$ 分组填补？什么情况下改用 SMC？</p>
<details><summary>展开答案</summary>
<div><p>若两组样本都足够大（例如各数百）、且组内 $X$ 与 $Y$ 的关系可以分别拟合，分组填补最简单、最稳健，并自动容纳 $T$ 与所有变量的交互。若某组样本很小、组内模型不稳定，或实质模型还含 $X$ 的二次项、样条等更复杂结构，则 SMC 更合适；它直接用实质模型作拒绝规则，不受组内样本限制。两者可以互为敏感性分析。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.8　复合终点与 MNAR</div>
<p>用表 6.1 的逻辑解释：为什么 $Y_b$ MCAR 时，利用 $Y_a=1\Rightarrow Y=1$ 推导出 $Y$ 后做完整记录分析会有偏？正确的 MI 策略是什么？</p>
<details><summary>展开答案</summary>
<div><p>用 $Y_a$ 推导 $Y$ 后，$Y$ 是否缺失取决于 $Y_a$，而 $Y_a=1$ 意味着 $Y=1$，于是缺失与结局本身相关，构成结局依赖的缺失；只看「完整」记录会高估 $Y=1$ 的比例（表 6.1 中从正确的 1/3 变成 3/4）。正确策略是对组分做 MI（保留 $Y_a$ 的观测信息），再被动生成 $Y$，并考虑按随机化组分层以容纳交互。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.9　SMC-FCS 的条件分布</div>
<p>写出 SMC-FCS 对协变量 $X_j$ 的抽样分布，并说明它为什么一般不能用标准回归直接抽。</p>
<details><summary>展开答案</summary>
<div><p>$f(X_j\mid Y,X_{-j},Z)\propto f(Y\mid X,Z)f(X_j\mid X_{-j},Z)$。第一因子来自实质模型，第二因子来自条件填补模型；二者相乘后通常不属于正态、logistic 等标准族（例如实质模型含 $X_j^2$ 时会出现双峰），因此要用拒绝抽样或 MH，而不是直接调用回归命令。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.10　congeniality 与 compatibility</div>
<p>用自己的话说明 Meng 的 congeniality 与 Bartlett 等的 compatibility 的区别，以及为什么在「用极大似然拟合实质模型」的常见情形下二者基本等价。</p>
<details><summary>展开答案</summary>
<div><p>congeniality 是「分析师的完整数据程序」与填补模型之间的关系：存在一个贝叶斯模型，使缺失数据预测分布匹配填补模型、后验均值/方差匹配分析程序的点估计/方差。compatibility 是「实质模型」与「填补模型」之间的关系：存在一个联合模型，在参数映射下诱导出二者。用 MLE 拟合实质模型时，非信息先验下的后验均值/方差与 MLE/方差一致，于是「填补模型与实质模型相容」正好保证「填补模型与分析程序 congen」。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 派生变量 | derived variable | 由测量值计算出的平方、交互、比值、和等 |
| 实质模型 | substantive model | 分析师关心的结局模型 |
| 实质模型相容（SMC） | substantive-model compatible | 填补模型按构造与实质模型相容 |
| 先填补后变换 | impute then transform | 先按标准模型填原始变量，再构造派生变量；有偏 |
| 先变换后填补 | transform then impute | 先构造派生变量，再把它当普通变量填补 |
| 仅作另一个变量 | just another variable (JAV) | 同上，White 等的叫法 |
| 被动填补 | passive imputation | 每轮由原始变量确定性更新派生变量 |
| 预测均值匹配 | predictive mean matching (PMM) | 借观测值填补，放松线性/正态 |
| 供体池 | donor pool | PMM 中候选供体的集合，规模 d |
| 局部残差抽取 | local residual draws | 借残差而非借 Y 本身 |
| 拒绝抽样 | rejection sampling | 从提议分布抽、按目标/提议比接受 |
| Metropolis–Hastings | Metropolis–Hastings | 对称提议、按似然比接受 |
| 潜正态 | latent normal | 用潜变量表示分类变量 |
| 因子分解条件模型 | factorised conditional model | 把联合分布分解为单变量条件乘积 |
| SMC-FCS | substantive model compatible FCS | 逐变量条件模型 + 拒绝抽样 |
| 相容（congenial） | congeniality | Meng 1994，分析程序与填补模型 |
| 兼容（compatible） | compatibility | 条件模型与联合模型的存在性 |
| 复合终点 | composite endpoint | 由多个组分「或」构成的结局 |
| 跳题 | skip | 由前一题回答决定后续题是否适用 |
| 跳题指示 | skip indicator | 表示后续题是否适用的二元变量 |
| 零膨胀 | zero-inflated | 在 0 处有尖峰的分布 |
| 分数多项式 | fractional polynomial | 分数/负幂的多项式模型 |
| 贝叶斯自助法 | Bayesian bootstrap | 用 Dirichlet 权重模拟后验 |
| 马氏距离匹配 | Mahalanobis matching | 基于马氏距离选供体 |
| 辅助变量 | auxiliary variable | 进入填补模型、不在实质模型中的变量 |
| 经验标准误 | empirical standard error | 重复模拟中估计量的标准差 |

## 易错点

1. **先填补后变换只是「简单」，不是「近似无偏」。** 它在 MCAR 下就有偏；交互、平方、比值都受影响。
2. **把 JAV 当成通用解。** JAV 只在 MCAR + 线性模型下近似相合；MAR 或 logistic 模型中偏倚可能很大，Rubin 方差也无保证。
3. **以为被动填补等于相容。** 被动更新只保证派生关系 $Z=X^2$ 在填补数据中成立；如果 $X\mid Y$ 的条件模型本身误设，被动更新仍然错。
4. **只给部分观测变量放主效应。** 实质模型中涉及完全观测变量的非线性项，必须进入每个部分观测变量的填补线性预测子。
5. **在交互的填补模型里放错方向。** 二元 $X,Z$ 的交互 $XZ$ 对应 $X$ 的模型中放 $Y\times Z$、$Z$ 的模型中放 $Y\times X$；方向放反等于没放。
6. **PMM 用了 0 型匹配。** 0 型不抽参数，填补间方差偏小，覆盖率低；优先 1 型。
7. **PMM 供体池设成 1 或全样本。** $d=1$ 方差为 0，$d=n$ 破坏关系；$d=10$ 左右通常是好的起点。
8. **以为 PMM 保证推断有效。** 它保证填补值是观测值，不保证置信区间覆盖；尾部缺失时会系统性偏。
9. **比值分别填分子分母。** 分母接近 0 时比值爆炸；应先取对数或使用 SMC。
10. **把复合终点当普通二值结局填。** 组分的 MCAR 会变成复合终点的 MNAR；应填组分、被动生成。
11. **分数多项式把 $p$ 当作固定变换。** $p$ 是待估参数；FP1 的贝叶斯自助法正是为了把 $p$ 的不确定性纳入。
12. **跳题数据对所有行填 $X_3$。** $X_2=0$ 时 $X_3$ 无定义；应只在 $X_2=1$ 的子集填，或填后丢弃。
13. **以为辅助变量随便放就行。** 把 $V$ 放进结局模型再省略，一般不严格相容；Cox 等非线性模型尤其如此。
14. **把 congeniality 与 compatibility 完全等同。** 二者在 MLE 分析下基本等价，但定义不同；用贝叶斯分析或不同估计量时要小心。

## 原书问题记录

1. **译本页码是 PDF 物理页。** 本章译本元信息写「原书第 157–196 页」，对应印刷页 135–174；引用减 22。
2. **公式在译本中多为图片或被截断。** (6.1)–(6.21) 的编号按英文正文保留；具体公式按正态条件分布、拒绝抽样、对数线性结构重写，个别上下标可能与原书排版不同。
3. **表 6.1–6.5 的数值未复制。** 本讲只转述定性结论；R 复算用教学构造数据。
4. **图 6.1–6.5 为教学重绘或教学构造。** 不是原书图片。
5. **示例 6.1 的哮喘数据未下载。** 本讲只转述表 6.2 与图 6.3 的定性结论；未复现 $K=1000$ 的具体估计。
6. **ADNI 数据未下载。** 表 6.4/6.5 的 Cox 模型结果只作定性转述；`jomo`、`JointAI`、`smcfcs` 均未在本机安装，未实测其输出。
7. **YCS 的 GCSE 数据未下载。** 示例 6.3 只转述 64,045 人与 2,468 人的计数，未复现直方图。
8. **FP1 的贝叶斯自助法未在本机实现。** 6.5.3 只给出算法与公式；未做数值复现。
9. **三种 SMC 的软件未实测。** 本机只跑自写的拒绝抽样与 logistic 条件抽样；`smcfcs`、`jomo`、`JointAI`、`BLIMP` 均未安装。
10. **时变/多水平扩展留给第 9 章。** 本章只在 6.2.3 与 6.3.5 提及，未展开。

## 复习清单

- [ ] 能说出五类派生变量（交互、平方、比值、总分、复合终点）各自的问题
- [ ] 能解释「把交互固定为零」的机制
- [ ] 能画出二次模型下 $f(X\mid Y)$ 的双峰形状，并说明线性近似为何落在两峰之间
- [ ] 能写出 $f(X\mid Y)\propto f(Y\mid X)f(X)$，并说明它为什么一般不是标准族
- [ ] 能推导正态线性模型下拒绝抽样的 $\kappa$ 与接受概率
- [ ] 能说明 MH 与拒绝抽样的区别：前者近似、后者精确但可能多次提议
- [ ] 能说出 JAV 在 MCAR 下近似相合的理由，以及它在 MAR 下的失效
- [ ] 能说明被动填补保证什么、不保证什么
- [ ] 能写出 PMM 的六个步骤，并解释 0/1/2 型匹配
- [ ] 能解释 $d=1$ 与 $d=n$ 的极端后果
- [ ] 能说明 PMM 在尾部缺失时为何失效
- [ ] 能描述按分组填补的三个步骤与适用条件
- [ ] 能说明派生变量完全观测时，非线性项为何要进入部分观测变量的填补模型
- [ ] 能比较潜正态、因子分解与 SMC-FCS 三种路线
- [ ] 能说出 SMC-FCS 的优点与理论基础上的弱点
- [ ] 能解释辅助变量进入 SMC 的困难（Cox 模型的例子）
- [ ] 能说明 congeniality 与 compatibility 的定义差异与等价条件
- [ ] 能说出比值分别填补的灾难性偏倚机制（Qrisk）
- [ ] 能说明复合终点「组分 MCAR、终点 MNAR」的机制
- [ ] 能说出分数多项式填补的三个挑战
- [ ] 能写出贝叶斯自助法的三步
- [ ] 能描述跳题数据在 FCS 与联合模型中的处理
- [ ] 能解释跳题变量缺失时精度矩阵约束的含义
- [ ] 能读懂本讲 R 输出的交互项偏倚与覆盖率
- [ ] 能针对一个具体实质模型写出填补计划与敏感性分析

> **下一讲**：[第 7 章　生存数据](07-survival-data.html) —— 从 Cox 模型与 Nelson–Aalen 累积风险出发，讨论删失、事件指示与时间依赖协变量的多重填补。
