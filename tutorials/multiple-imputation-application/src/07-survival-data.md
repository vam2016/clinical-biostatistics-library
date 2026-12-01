# 第 7 章　生存数据

## 学习目标

读完这一讲，你应该能够：

1. 写出生存数据在 Cox 模型下的对数似然，并说明删失观测对似然的贡献。
2. 从 $f(T,D\mid X_1,X_2)f(X_1\mid X_2)$ 推出给定 $T,D,X_2$ 时 $X_1$ 的条件分布，解释它为什么一般不属于正态或 logistic 族。
3. 写出 White–Royston 累积风险法的六种实现，说明删失指示 $D$、累积风险 $H_0(T)$ 及其与协变量交互项各自的作用。
4. 说明「事件时间作变换后当正态填补」与「事件时间离散化为分类变量」的适用条件、优点与失效方式。
5. 描述联合模型与 SMC-FCS 两种实质模型相容方法，写出 Metropolis–Hastings 与拒绝抽样的接受概率。
6. 复述 Bartlett 等（2015b）的模拟结论：近似相容 FCS 在 $n=1000$ 时对连续协变量的覆盖率可低至 47%，SMC-FCS 无偏且覆盖率正确。
7. 区分 CCAR、CAR 与 CNAR，说明在什么情况下填补删失事件时间有价值，并写出「条件生存分布抽签」的三步算法。
8. 描述热卡填补与 Hsu 等的最近邻 Kaplan–Meier 方法，解释双重稳健性的来源与 $N=10$ 的经验选择。
9. 描述病例队列设计、伪偏似然、三类数据可得情形，以及加权累积风险与修正 Breslow 估计量。
10. 用 R 复算 Cox 协变量填补的偏倚与覆盖率、删失时间填补的组间差异，以及病例队列的点估计。

## 先修检查

- 第 2 讲的 Rubin 合并规则、 congeniality，以及「填补模型要比实质模型更丰富」。
- 第 3 讲的 FCS、条件正态与线性回归填补。
- 第 6 讲的实质模型相容（SMC）、拒绝抽样与接受概率。
- 生存分析基础：风险函数 $h(t)$、生存函数 $S(t)$、累积风险 $H(t)$、右删失、Cox 偏似然、Nelson–Aalen 与 Kaplan–Meier。若没学过，先记住四件事：
  1. $S(t)=\exp\{-H(t)\}$，$h(t)=f(t)/S(t)$；
  2. 删失观测只知道事件时间大于删失时间，似然贡献是 $S(T_i)$；
  3. Cox 模型只估计 $\beta$，基线风险 $h_0(t)$ 非参数；
  4. 偏似然比较的是每个事件时刻「谁在风险集中」，不需要 $h_0(t)$ 的具体形式。
- 微积分：$\frac{d}{dx}e^{ax}=ae^{ax}$，以及对数似然的二阶近似。

本讲反复用到的一个事实是：

$$
f(X_1\mid T,D,X_2)\propto f(T,D\mid X_1,X_2)\,f(X_1\mid X_2). \tag{7.0}
$$

右边的第一项由实质模型决定，第二项是协变量的边际模型；两者相乘通常不是任何标准分布，这正是生存数据填补困难的根源。

---

## 7.1 事件发生时间数据中的缺失协变量

设个体 $i$ 从进入研究起被随访，直到事件发生或删失。记随访结束时间为 $T_i$，事件示性变量为

$$
D_i=\begin{cases}1,& \text{随访在事件发生时结束},\\ 0,& \text{随访在删失时结束}.\end{cases}
$$

$D_i=1$ 时 $T_i$ 是事件时间；$D_i=0$ 时 $T_i$ 是删失时间。标准假定是：给定基线协变量 $X_1,X_2$，事件时间 $\tilde T$ 与删失时间 $C$ 条件独立。本节只考虑基线协变量；时变协变量需要纵向–生存联合模型（Rizopoulos, 2012），不在本书范围。

### 7.1.1 近似相容的途径

#### 从似然出发

在条件独立删失下，$(T_i,D_i)$ 的对数似然为

$$
\ell_i=D_i\log f(T_i\mid X_{i,1},X_{i,2})+(1-D_i)\log S(T_i\mid X_{i,1},X_{i,2})
=D_i\log h(T_i\mid X_{i,1},X_{i,2})-H(T_i\mid X_{i,1},X_{i,2}). \tag{7.1}
$$

第一项只在事件发生时出现，第二项对事件与删失都出现。Cox 比例风险模型为

$$
h(t\mid X_{i,1},X_{i,2})=h_0(t)\exp(\beta_1X_{i,1}+\beta_2X_{i,2}), \tag{7.2}
$$

其中 $h_0(t)$ 是任意基线风险，$\beta_1,\beta_2$ 是对数风险比。于是 $H(t\mid X)=H_0(t)\exp(\beta_1X_1+\beta_2X_2)$，代入 (7.1) 得

$$
\ell_i=D_i\{\log h_0(T_i)+\beta_1X_{i,1}+\beta_2X_{i,2}\}
-H_0(T_i)\exp(\beta_1X_{i,1}+\beta_2X_{i,2}). \tag{7.3}
$$

设 $X_1$ 部分观测、$X_2$ 完全观测。由贝叶斯公式，

$$
f(X_1\mid T,D,X_2)
=\frac{f(T,D\mid X_1,X_2)f(X_1\mid X_2)}{f(T,D\mid X_2)}
\propto f(T,D\mid X_1,X_2)f(X_1\mid X_2). \tag{7.4}
$$

分母与 $X_1$ 无关，可以忽略。把 (7.1) 的对数似然代入，得到（不计常数）

$$
\log f(X_1\mid T,D,X_2)
=\log f(X_1\mid X_2)+D\{\log h_0(T)+\beta_1X_1+\beta_2X_2\}
-H_0(T)\exp(\beta_1X_1+\beta_2X_2). \tag{7.5}
$$

注意两点：第一，$D$ 与 $H_0(T)$ 都进入了条件分布；第二，最后一项含 $\exp(\beta_1X_1)$，使分布不再是正态或 logistic。

#### 二元协变量

设 $X_1$ 二元，且 $\operatorname{logit}P(X_1=1\mid X_2)=\eta_0+\eta_1X_2$。由 (7.5) 计算 $X_1=1$ 与 $X_1=0$ 的对数几率差：

$$
\operatorname{logit}P(X_1=1\mid T,D,X_2)
=\operatorname{logit}P(X_1=1\mid X_2)+D\beta_1
-H_0(T)(e^{\beta_1}-1)e^{\beta_2X_2}. \tag{7.6}
$$

更精确地说，上式右端是**精确**的；把它近似成线性，需要 $\operatorname{Var}(X_2)$ 较小。此时

$$
\operatorname{logit}P(X_1=1\mid T,D,X_2)
\approx \varsigma_0+\varsigma_1X_2+\varsigma_2D+\varsigma_3H_0(T)+\varsigma_4H_0(T)X_2. \tag{7.6'}
$$

也就是说，$X_1$ 的填补模型应包含 $X_2$、$D$、$H_0(T)$，以及 $X_2$ 与 $H_0(T)$ 的交互。若 $X_2$ 不存在，这个 logistic 回归是精确的；若 $X_2$ 存在，$H_0(T)$ 与 $X_2$ 的交互来自 $e^{\beta_2X_2}$ 的线性化，$X_2$ 的方差越大，近似越差。

#### 连续协变量

设 $X_1\mid X_2\sim N(\alpha_0+\alpha_1X_2,\sigma^2)$。由 (7.5)，

$$
\log f(X_1\mid X_2,T,D)
\propto-\frac{(X_1-\alpha_0-\alpha_1X_2)^2}{2\sigma^2}
+D\beta_1X_1-H_0(T)e^{\beta_1X_1+\beta_2X_2}. \tag{7.7}
$$

指数项使 (7.7) 既非正态，也非常见分布。White 和 Royston（2009）指出：若 $\operatorname{Var}(X_1)$ 与 $\operatorname{Var}(X_2)$ 都较小，则可把 (7.7) 近似为对 $D,H_0(T),X_2,H_0(T)\times X_2$ 的线性回归。直观上，$e^{\beta_1X_1}$ 在均值附近可用二次函数近似，$H_0(T)e^{\beta_2X_2}$ 把 $X_2$ 的系数变成随 $H_0(T)$ 变化的量，因此需要交互项。

**关键含意。** 默认的「$X_1$ 对 $X_2$ 回归」填补模型漏掉了 $D$ 与 $H_0(T)$：它把事件与删失看成可交换的，也把随访时间看成无关的。结果是协变量与结局的关联被稀释，风险比向 1 移动。这不是小样本问题，而是模型误设。

#### 六种实现

$H_0(t)$ 在填补阶段未知，White 和 Royston（2009）比较了六种做法：

1. $X_1$ 对 $X_2,D,\log T$ 回归；
2. $X_1$ 对 $X_2,D,T$ 回归（适合指数风险，$H_0(t)\propto t$）；
3. $X_1$ 对 $X_2,D,T^2$ 回归（适合形状参数 $\kappa=2$ 的 Weibull 风险）；
4. $X_1$ 对 $X_2,D,\hat H(T)$ 回归，$\hat H(T)$ 是边际累积风险的 Nelson–Aalen 估计；
5. 在 4 的基础上加入 $X_2\times\hat H(T)$；
6. 在 FCS 每轮迭代中拟合 Cox 实质模型，抽取基线累积风险 $\hat H_0(T)$ 作为协变量；前两轮之后不再重估。

模拟设定：指数风险 $h(t)=\lambda\exp(\beta_1X_1+\beta_2X_2)$，$\lambda=0.002$；$(X_1,X_2)$ 二元正态、均值 0、方差 1、相关 $\rho$；删失独立指数，约 50% 删失；只允许 $X_1$ 缺失约 50%，考察 MCAR 与依赖 $X_2$ 的 MAR。

主要结果（示例 7.1）：

- **MCAR**：$\beta_1$ 有向 0 的偏倚，随 $\beta_1,\beta_2,\rho$ 增大而加重。方法 4 偏倚最小，在 $\beta_1=\beta_2=\rho=0.5$ 时最大约 $-5\%$；方法 3 最大约 $10\%$。加入交互（方法 5）没有可察觉的收益。
- **MAR**：同样模式；方法 4 与方法 5 偏倚最小，在最强设定下约 $-10\%$。MI 标准误普遍高于经验标准误，方法 5 最多高 12%，方法 1 与方法 4 最多高 15–16%。置信区间覆盖率 94–97%。
- 对 $\beta_2$，各方法偏倚都较小，最大约 $+5\%$；覆盖率与方法间差异也不大。
- 结论：**方法 4（$D$ + Nelson–Aalen 累积风险）是「一般情形下最好的方法」**；方法 5 的交互项在 MAR 下略好，但总体差别不大；方法 6 每轮重估基线风险没有实质改变。

为什么方法 4 好？因为 $D$ 区分事件与删失，$\hat H(T)$ 携带随访时间信息；用边际累积风险代替基线累积风险会引入近似误差，但它比完全忽略结局好得多。用 $T$ 或 $T^2$ 只在风险形状恰好匹配时才好，形状错了会系统偏倚。

#### 事件时间作为变换后的正态变量

另一条路：对事件时间作保序变换（如 $\log T$），使其近似正态，再与其他变量一起用正态模型填补；删失观测通过 Tobit 型似然处理：若个体在 $T_{i1}$ 处删失，则对 $[0,T_{i1}]$ 赋予点质量 0、对 $(T_{i1},\infty)$ 赋予非正常先验，并把 $T_i$ 视为缺失。

优点是不必直接对删失示性变量建模。缺点是第二点条件很难满足：若比例风险成立、对数风险对协变量线性，那么变换后生存时间的对数风险一般**不再**对协变量线性。因此只有当事件时间近似对数正态时，这个做法才比较可靠；否则可能引入偏倚。FCS 版本用线性回归拟合变换后的时间，删失观测按累积分布进入似然，这类模型常称为 Tobit 模型。

#### 事件时间作为分类变量

把事件时间离散化为分类变量（最好是无序分类），再放入填补模型。无序分类不强调「时间线性」；它允许风险随区间自由变化，因此能近似多种事件时间分布。删失通过先验处理：若个体在类别 $m_i'$ 对应的区间删失，则把事件时间设为缺失，对类别 $\le m_i'$ 赋先验 0，对其余类别赋均匀先验。之后按第 5 章的无序分类变量填补，其他变量按第 3–4 章处理。

若数据本身已按周、月、年分组，这是自然选择。若未分组，可按「风险近似恒定」的区间归并；可用 Nelson–Aalen 累积风险图帮助选区间。类别数相对于样本量太大时，计算量大且不稳定。FCS 版本用多项 logit 填补分类时间，并为每个删失观测设定单位特定的先验。

#### 示例 7.2：癌症登记库

Nur 等（2010）对英格兰西北部 1997–2004 年登记的 29,563 例结直肠癌患者作相对生存分析。缺失情况：诊断分期 40%、形态学 12%、分级 25%；缺失比例随年龄、剥夺程度与非手术治疗升高，且与生存状态、生存时间强相关。完整记录分析只剩 16,233 例（55%）。

他们用 FCS 填补，随访时间分为 0–6 个月、6–12 个月、此后按年直到 5 年、>5 年；每段内风险近似恒定。三个填补模型都包含实质模型中的其他变量、生死状态、分类随访时间，以及两个交互：剥夺程度×随访时间、年龄×随访时间。分期与分级用有序 logistic，形态学用多项 logit；共 10 个填补数据集。

结果（表 7.1）：MI 分析找回了部分观测记录的信息，置信区间变窄；年龄的超额风险比明显升高，剥夺程度略升高，III、IV 期的超额风险仍占主导但明显下降。数据显然不是 MCAR，缺失概率与结局相关；在模型中已有较多预测变量的情况下，MAR 是合理的工作近似。

### 7.1.2 实质模型相容的方法

近似相容法的共同问题是：条件分布 (7.5) 不是标准族，线性/ logistic 近似会带来偏倚。与第 6 章一样，可以构造**相容**的填补模型：先设定 $f(T,D\mid X)$ 与 $f(X)$，再从它们的乘积抽取缺失 $X$。

#### 联合模型

把联合分布分解为

$$
f(T,D,X_1,X_2)=f(T,D\mid X_1,X_2)f_{1,2}(X_1,X_2),
$$

并设 $(X_1,X_2)$ 边际二元正态 $N_2(\mu,\Omega)$。MCMC 抽样器：

1. 给定 $X_1,X_2$ 的观测值与当前缺失值抽样，更新比例风险模型的 $\beta$ 与基线累积风险 $H_0(t)$；
2. 给定 $X_1,X_2$ 的当前值，更新 $(\mu,\Omega)$（二元正态，按第 2 章）；
3. 对每个缺失一个或两个协变量的个体，抽取新的 $(X_{i,1},X_{i,2})$。

第 1 步若用完全贝叶斯 Cox，需要专门的 MCMC（Clayton, 1991）；也可用偏似然近似：从 $N(\hat\beta,\operatorname{Var}(\hat\beta))$ 抽 $\beta$，再提取基线风险。后者严格来说是非适当填补，可能略降覆盖率，但其余不确定性都已计入，误差通常很小。

第 3 步用 Metropolis–Hastings：从以当前值为均值、方差为 $\tau\hat\Sigma$ 的二元正态提议 $(\boldsymbol X_{i,1}^\star,\boldsymbol X_{i,2}^\star)$，其中 $\hat\Sigma$ 是观测协变量的样本协方差，$\tau$ 可在预热期调整，常取 0.5。接受概率为

$$
\min\left\{1,\frac{L(\boldsymbol X_{i,1}^\star,\boldsymbol X_{i,2}^\star)}{L(\boldsymbol X_{i,1},\boldsymbol X_{i,2})}\right\},
\quad
L(x_1,x_2)=\exp\{\ell(T_i,D_i,x_1,x_2;\beta)\}f_{1,2}(x_1,x_2;\mu,\Omega), \tag{7.8}
$$

其中 $\ell$ 由 (7.3) 给出。由于提议对称，MH 比就是目标密度比。这个填补模型由联合分布直接推出，因而与 Cox 实质模型相容；若实质模型是参数型，把 $\ell$ 换成相应的参数对数似然即可。它可扩展到二元/分类协变量、交互与非线性变换；R 包 `jomo` 实现了这一路线。

#### SMC-FCS

SMC-FCS 把第 6 章的「实质模型相容 FCS」移植到 Cox 模型（Bartlett et al., 2015b）。每轮循环：

1. 对当前观测值与填补值拟合 Cox 模型，得 $\hat\beta$ 与 $\operatorname{Var}(\hat\beta)$；从 $N(\hat\beta,\operatorname{Var}(\hat\beta))$ 抽 $\beta$，并在该 $\beta$ 处提取 $H_0(t)$ 的估计。
2. 对每个缺失 $X_1$ 的个体，从提议分布 $g(X_1\mid X_2)$ 抽 $X_{i,1}^\star$，按以下概率接受：

$$
\text{若 }D_i=0:\quad
\frac{S(T_i\mid X_1^\star,X_2;\beta,H_0)}
{\max_{X_1}S(T_i\mid X_1,X_2;\beta,H_0)}, \tag{7.9}
$$

$$
\text{若 }D_i=1:\quad
\frac{f(T_i\mid X_1^\star,X_2;\beta,H_0)}
{\max_{X_1}f(T_i\mid X_1,X_2;\beta,H_0)}. \tag{7.10}
$$

对删失观测，$S$ 的最大值为 1，所以 (7.9) 简化为

$$
S(T_i\mid X_{i,1}^\star,X_{i,2};\beta,H_0). \tag{7.11}
$$

对未删失观测，需计算 $f(t)=h(t)S(t)$ 关于 $X_1$ 的最大值：

$$
\max_{X_1}f(t)
=\max_{X_1}\left[h_0(t)\exp\{(X_1\beta_1+X_2\beta_2)-H_0(t)e^{X_1\beta_1+X_2\beta_2}\}\right]. \tag{7.12}
$$

令 $\eta=X_1\beta_1+X_2\beta_2$。对 $\eta-H_0(t)e^\eta$ 求导并令其为 0，得 $H_0(t)e^\eta=1$，即 $\log H_0(t)=-\eta$。代回 (7.12)，最大值为 $h_0(t)e^{-1}/H_0(t)$。因此当 $D_i=1$ 时接受概率为

$$
\frac{f(T_i\mid X_1^\star,X_2)}{f_{\max}}
=H_0(T_i)\exp\left[1+\eta^\star-H_0(T_i)e^{\eta^\star}\right], \tag{7.13}
$$

其中 $\eta^\star=X_{i,1}^\star\beta_1+X_{i,2}\beta_2$。这个表达式在 $H_0(T_i)e^{\eta^\star}=1$ 时取最大值 1，因此可以直接与 $U(0,1)$ 比较。

**为什么提议分布可以任意？** 拒绝抽样只要求提议分布覆盖目标的支持集；接受概率中的 $g$ 会在目标/提议的比值中约掉。实际中 $g$ 常取 $X_1\mid X_2$ 的 logistic 或线性回归，拟合观测数据即可。与联合模型一样，SMC-FCS 可扩展到交互与非线性；R 与 Stata 的 `smcfcs` 实现了 Cox 版本。

#### 模拟比较

Bartlett 等（2015b）比较 SMC-FCS 与 White–Royston 累积风险法。设定：$h(t\mid X_1,X_2)=0.002\exp(\beta_1X_1+\beta_2X_2)$，$\beta_1=\beta_2=1$；删失指数风险 0.002；$X_1\sim\text{Bern}(0.5)$，$X_2\mid X_1\sim N(X_1,1)$；$X_1,X_2$ 各自独立 MCAR，观测概率 0.7；$n=1000$ 与 $n=100$，各 1000 次模拟。

- $n=1000$：完整记录分析基本无偏；FCS（事件示性变量 + Nelson–Aalen 累积风险）有偏，连续协变量 $\beta_2$ 的覆盖率仅 **47%**；SMC-FCS 无偏，覆盖率正确。
- $n=100$：完整记录有轻微向上有限样本偏倚；FCS 的偏倚被方向相反的有限样本偏倚部分抵消，覆盖率约 95%；SMC-FCS 也有轻微向上偏倚，但效率更高，覆盖率正确。
- 值得注意的是：SMC-FCS 的实现忽略了基线风险函数的不确定性，但覆盖率仍正确。这是经验结果，不是定理；不能据此认为基线风险的不确定性永远可以忽略。

扩展：竞争风险（Bartlett 和 Taylor, 2016）为每个病因特异性风险分别设 Cox 模型；时变效应（Keogh 和 Morris, 2018）允许协变量效应随时间变化。

---

## 7.2 删失事件时间的填补

标准生存分析已经能处理删失，为什么还要填补删失事件时间？

先区分三种删失机制，它们分别平行于 MCAR、MAR、MNAR：

1. **完全随机删失（CCAR）**：删失时间与事件时间完全独立。研究随访结束时统一删失，且入组时间与事件时间独立，通常属于这一类。
2. **随机删失（CAR）**：给定生存模型中的协变量（如治疗组、暴露水平），删失时间与事件时间独立。
3. **非随机删失（CNAR）**：即使给定协变量，删失时间仍依赖事件时间。

前两类常被称为「非信息性」「独立」或「可忽略」删失；第三类称为「信息性」删失。

**什么时候填补有价值？** 若我们相信删失在实质模型的全部协变量下是 CAR，且实质模型包含这些协变量，那么填补删失时间不会带来额外信息。但以下情形有价值：

- 我们想估计**边际生存分布**，或只含协变量子集的生存回归。此时观测数据中的删失机制依赖于未进入模型的其他变量，直接拟合子集模型会违反 CAR。
- 我们有**辅助变量**能预测事件时间，希望用它们改善对删失时间的预测，但不希望把它们放进实质模型。
- 我们想做**敏感性分析**，比较 CAR 与更悲观的 CNAR 假设（第 10 章 10.3.3）。

做法：

1. 用包含全部 $p$ 个协变量（以及辅助变量）的事件时间模型作为填补模型，填补删失事件时间，得到 $K$ 个无删失的「已补全」数据集；
2. 对每个数据集拟合实质模型；
3. 用 Rubin 规则合并。

填补模型必须包含使 CAR 成立的全部协变量，以及与实质模型中交互/非线性相容的项。Rubin 规则只应用于抽样分布近似正态的量。

### 7.2.1 条件生存分布抽签

本章的算法都包含更新生存模型系数的步骤，由此可得生存函数估计 $\hat S(t\mid\beta,X_1,\ldots,X_p)$。每次迭代中，紧接系数更新之后：

1. 对在 $T_{i1}$ 处删失的个体 $i$，计算

$$
p_i=1-\hat S(T_{i1}\mid\beta,X_{i,1},\ldots,X_{i,p}); \tag{7.14}
$$

2. 抽 $u_i\sim U(p_i,1)$；
3. 解方程

$$
u_i=1-\hat S(T_i^\star\mid\beta,X_{i,1},\ldots,X_{i,p}) \tag{7.15}
$$

得到填补的事件时间 $T_i^\star$。

因为 $u_i\ge p_i$，解出的 $T_i^\star$ 必然大于 $T_{i1}$，这与「删失者的事件时间晚于删失时间」一致。图 7.3 展示这一过程：把生存曲线在 $T_{i1}$ 处截断，再按条件生存分布 $S(t)/S(T_{i1})$ 抽取尾部。

若 $\hat S$ 是 Cox + Breslow 的阶梯函数，最后一段可能没有事件，尾部无法外推到很小的 $u$；此时可用参数尾（指数/Weibull）外推，或把最后一段视为指数分布。实际软件通常这样处理。

**敏感性分析。** 若怀疑 CNAR，可把风险乘以一个修正因子（如 $e^{\gamma}$ 或随时间的函数），再按修正后的生存分布填补。改变 $\gamma$ 得到一系列结果，报告结论对 $\gamma$ 的敏感程度；这就是第 10 章的主题。


---

## 7.3 非参数填补，或称「热卡」填补

到目前为止，我们只讨论了参数填补：选择、估计一个参数模型，再从中抽样。非参数填补不设参数模型，而是从观测值中「借」一个相似的个体。

### 7.3.1 算法

设 $Y_1,\ldots,Y_{p'}$ 是完全观测的离散变量，$Y_{p'+1},\ldots,Y_p$ 是任意类型的部分观测变量。前 $p'$ 个变量把数据分成 $G$ 个互斥子组，第 $g$ 组有 $n_g$ 个成员。假设每组内至少有一个单位对其余变量完全观测。把每组内的观测排序：$i=1,\ldots,n_{g_O}$ 完全观测，$i=n_{g_O}+1,\ldots,n_g$ 部分观测。

在每组 $g$ 内独立进行：

1. 从完全观测的单位中以等概率 $1/n_{g_O}$ 有放回抽取 $n_{g_O}$ 次，形成供体池；
2. 对每个部分观测的单位，从供体池中等概率有放回抽一个供体，用供体的取值填补其缺失值。

两步得到一个完整的组；对所有组重复，得到一个完整数据集。重复整个过程 $K$ 次，对每个填补数据集拟合实质模型，用 Rubin 规则合并。

这个算法由 Rubin 和 Schenker（1986）提出。名称来自穿孔卡片时代：正在处理的一叠卡片是「热」的，缺失单位从当前的「热卡」叠中取一张替换。

**为什么双重抽样？** 第一次抽样近似贝叶斯自助（Rubin, 1981），反映「组内重抽样概率 $p_i$」的不确定性；第二次抽样给缺失单位抽供体。若只从固定供体池抽，填补间方差会偏小。

Rubin 和 Schenker 证明了：$n$ 大、$K$ 固定时，Rubin 规则给出的置信区间有效；样本量与填补数都趋于无穷时，方差估计相合。但 Kim（2002）指出，对样本均值作非参数填补时，MI 方差公式会低估方差，偏倚量级 $n^{-2}$；他给出缩小供体组规模的修正公式。Rao 和 Wu（1988）在抽样调查中有相关讨论。

**供体组怎么定？** 实践中主要问题不是 Rubin 规则，而是「哪些单位可交换」。若完全观测变量是分类变量，直接用其取值分组；否则可用马氏距离、$k$ 近邻，或倾向评分：用 logistic 回归估计缺失概率，把概率相近的单位分到一组（Rosenbaum 和 Rubin, 1983；Lavori et al., 1995）。

**优缺点。** 优点：与数据内所有交互和复杂关系相容，无须事先设定函数形式。缺点：若匹配本身引入偏倚，这个优点就消失了；若匹配无偏，非参数填补仍然比正确设定的参数填补效率低。可以看成偏倚–方差权衡：供体池有效时无偏，但参数估计不够精确。

在普查这类超大数据集中，有足够信息构造供体池，精确度不是主要问题，非参数填补很有吸引力；在本书讨论的小规模研究中，参数填补通常更可取。Andridge 和 Little（2010）综述了非参数填补的多样性，并指出「如何从填补后数据获得有效推断」仍缺乏共识。

### 7.3.2 事件发生时间数据的非参数填补

比例风险模型是半参数的，基线风险未设定，因此非参数填补很自然。Hsu、Taylor 和 Murray 在一系列文章中提出以下方法（Taylor et al., 2002；Hsu et al., 2006, 2007；Hsu 和 Taylor, 2009）。

对每个单位 $i$，数据为 $(T_i,D_i,\mathbf X_i)$，$\mathbf X_i$ 是 $p$ 维协变量。算法：

1. 对 $n$ 个单位有放回抽样，构造自助法数据集；
2. 用自助法数据估计距离度量 $d(i,j)$；
3. 对每个删失单位 $i$：
   (a) 用距离度量找 $N$ 个最近邻；
   (b) 用最近邻的数据计算 Kaplan–Meier 生存函数 $\hat S_i$；
   (c) 从 $\hat S_i$ 抽取事件时间 $T_i^\star$，并强制 $T_i^\star\ge T_i$（删失时间）。

步骤 1–3 得到一个填补数据集；重复得到 $K$ 个。每次填补都重新执行步骤 1 很重要，它保证填补间变异，从而使 MI 方差估计合理。用 KM 估计时，填补值总是最近邻中观测到的事件时间；除非最近邻中最后一个观测时间是删失，此时偶尔会填出一个删失时间。

**距离度量。** 在自助法数据上拟合比例风险模型（用全部协变量），得 $\hat\beta$；计算每个单位的风险评分 $Z_i=\mathbf X_i^\top\hat\beta$；标准化

$$
d_i^S=\frac{Z_i-\bar Z}{\hat\sigma_Z},
\qquad
d^S(i,j)=(d_i^S-d_j^S)^2. \tag{7.16}
$$

在当前自助法数据集中，取 $d^S(i,j)$ 最小的 $N$ 个单位为供体池。若协变量有缺失，可先用 7.1 节的方法做一次单一填补，得到计算距离的工作数据集。

**双重稳健性。** Hsu 等（2006）建议在步骤 (i) 之外，再拟合一个以删失时间为结局的模型：把事件示性变量从 $D_i$ 改为 $1-D_i$，得到 $d_i^C$ 与 $d^C(i,j)$。然后按

$$
\sqrt{w_Sd^S(i,j)+w_Cd^C(i,j)} \tag{7.17}
$$

选最近邻，$w_S,w_C\ge0$，$w_S+w_C=1$，通常各 0.5。只要事件时间模型或删失时间模型中有一个正确，大样本下生存估计就有良好性质：给定两个风险评分，事件时间与删失时间独立。小样本中，邻域内两者未必独立，可能有偏。模拟显示 $N=10$ 是合理选择；若一个模型正确，可加大它的权重。R 包 `InformativeCensoring` 实现了这一方法。

**区间删失。** Hsu 等（2007）把方法扩展到区间删失：距离与邻域内填补不再用 Cox/KM，而用区间删失的非参数模型（Peto, 1973）。他们还发现，填补前对估计的生存函数作线性插值平滑可以减少偏倚：区间删失数据的生存函数跳跃更少、更大，插值可补偿这一点。

**蒙特卡洛误差。** 非参数填补的蒙特卡洛误差通常大于参数填补，因此可能需要更多填补，例如 $K=100$。

---

## 7.4 病例队列设计

病例队列设计是在前瞻性队列内开展子研究的主要方式之一；另一种常见设计是嵌套病例对照。子研究的目的通常是降低成本：只对发生结局的个体（病例）和非病例的一个子集测量昂贵协变量。

在病例队列研究中，随访开始时从全队列随机抽取一部分个体，称为**子队列**；病例队列样本 = 子队列 + 全队列中所有病例（包括子队列内的病例）。Borgan 和 Samuelsen（2013）综述了这一设计，其应用日益增多（Sharp et al., 2014）。

### 7.4.1 标准分析

设兴趣在于风险如何依赖 $X_1,X_2,Z$。$X_1$ 只在子研究中测量，因而在全队列其余部分按设计缺失；$X_2,Z$ 在全队列测量。实质模型是 Cox 模型

$$
h(t\mid X_1,X_2,Z)=h_0(t)\exp(\beta_1X_1+\beta_2X_2+\beta_3Z). \tag{7.18}
$$

若只分析子队列数据，由于 $X_1$ 的缺失是设计性的、完全随机，Cox 模型可以拟合，完整记录分析有效，但没有利用子队列外病例的信息，因而效率不足。

标准病例队列分析把子队列外病例纳入偏似然。设 $\tau_1,\ldots,\tau_J$ 是全队列中互不相同的事件时间（忽略并列），$i_j$ 是在 $\tau_j$ 发生事件的个体，$\mathcal R_j$ 是全队列在 $\tau_j$ 的风险集。全队列偏似然为

$$
L_{\text{full}}=\prod_{j=1}^J
\frac{\exp(\eta_{i_j})}{\sum_{l\in\mathcal R_j}\exp(\eta_l)}. \tag{7.19}
$$

病例队列分析知道所有病例的协变量，但风险集中只有子研究成员的协变量。用

$$
\mathcal R_j^\star=\{\text{子研究中在 }\tau_j\text{ 仍处风险的个体}\}\cup\{\text{若 }i_j\text{ 在子队列外，则加入 }i_j\}
$$

代替 $\mathcal R_j$，得到伪偏似然

$$
L_{\text{substudy}}=\prod_{j=1}^J
\frac{\exp(\eta_{i_j})}{\sum_{l\in\mathcal R_j^\star}\exp(\eta_l)}. \tag{7.20}
$$

$L_{\text{substudy}}$ 是伪偏似然，标准误不能用普通 Cox 的 Fisher 信息，而要用三明治估计或适当的替代方法（Borgan 和 Samuelsen, 2013）。

### 7.4.2 两类缺失与三种数据可得情形

病例队列中有两类缺失：

- **设计性缺失**：$X_1$ 只在子研究中测量，在全队列其余部分按设计缺失。
- **零星缺失**：$X_2$ 在全队列测量，但常有零星缺失；假定 MAR 可能合理。

视分析师能拿到哪些数据，有三种情形：

1. 只有子研究数据（子队列 + 子队列外病例）；
2. 全队列的全部观测数据，加上子研究中的 $X_1$；
3. 子研究数据，加上全队列的 $(T,D)$ 信息。

不同情形对应不同的 MI 策略。

### 7.4.3 全队列方法

若拥有全队列全部观测数据与子研究中的 $X_1$，可以填补 $X_1$ 的设计性缺失与 $X_2$ 的零星缺失，此即「全队列方法」。虽然 $X_1$ 的系数不一定有明显效率增益，其他系数可能受益。

在观测到的全队列数据中，$X_1$ 的缺失依赖于完全观测的 $(T,D)$，因此只要 $X_2$ 的零星缺失是 MAR，整体缺失就是 MAR。可用 7.1.1 的近似相容方法，或 7.1.2 的 SMC 方法。然后对每个填补数据集拟合全队列 Cox 模型，用 Rubin 规则合并。Keogh 和 White（2013）表明，与传统的子研究分析相比，全队列 MI 可带来重要的效率增益。

### 7.4.4 中间方法

子队列可能只占全队列的很小比例。此时全队列 MI 要填补很大比例的缺失值，若填补模型有轻微误设，偏倚可能不可忽略。

折中：用全队列生成填补数据集，但只对子研究数据拟合实质模型。这样，$X_1$ 的填补模型是否必须正确，只取决于子研究中 $X_1$ 是否有零星缺失；代价是效率不如全队列方法。它比「只用子研究数据」更有效，因为填补模型参数是在全队列上拟合的，不确定性更小。由于填补模型用的是同一份全队列观测数据，其缺失假定与全队列方法相同。

### 7.4.5 子研究方法

假设只能使用子研究数据，且子研究中 $X_1$ 没有零星缺失，任务只是填补 $X_2$ 的零星缺失。填补分布为

$$
f(X_2\mid T,D,X_1,Z,S=1),
$$

其中 $S=1$ 表示个体属于子研究。由于

$$
P(S=1\mid T,D,X_1,X_2,Z)=P(S=1\mid D),
$$

可得

$$
f(X_2\mid T,D,X_1,Z,S=1)=f(X_2\mid T,D,X_1,Z).
$$

也就是说，应当拟合**全人群**的 $X_2\mid T,D,X_1,Z$ 模型，而不是只在子研究内拟合。这为以下两种 MI 改编提供了依据。

#### 近似相容 MI

7.1.1 的方法需要基线累积风险 $H_0(t)$ 的估计，通常用边际累积风险 $H(t)$ 近似。若全队列的 $(T,D)$ 可得，直接用全队列的 Nelson–Aalen 估计；否则只能用子队列的 Nelson–Aalen 估计，但这样会丢掉子队列外病例的信息。

Keogh 等（2018）提出加权估计量：

$$
\hat H_{CC}(t)=\frac{n_S(0)}{n}\sum_{\tau_k\le t}\frac{d(\tau_k)}{n_S(\tau_k)}, \tag{7.21}
$$

其中 $d(\tau_k)$ 是 $\tau_k$ 处的事件数（本设定下为 1），$n_S(\tau_k)$ 是子队列在 $\tau_k$ 的风险人数，$n$ 是全队列人数。它利用了「全队列风险人数与子队列风险人数之比近似为常数 $n/n_S(0)$」这一事实，而该事实由子队列的随机抽样保证。

实用上，$\hat H_{CC}(t)$ 与

$$
\sum_{\tau_k\le t}\frac{d(\tau_k)}{n_S(\tau_k)}
$$

成比例，而后者近似等于

$$
\hat H_{CC}^\star(t)=\sum_{\tau_k\le t}\frac{d(\tau_k)}{n_{cc}(\tau_k)}, \tag{7.22}
$$

其中若 $\tau_k$ 的病例在子队列中，$n_{cc}(\tau_k)=n_S(\tau_k)$，否则 $n_{cc}(\tau_k)=n_S(\tau_k)+1$。这意味着 $\hat H_{CC}^\star(t)$ 可以直接对子研究数据应用 Nelson–Aalen 得到；两者只差一个常数 $n_S(0)/n$，而常数不影响填补模型中的相对风险。

#### 实质模型相容 MI

若 $X_2$ 有缺失，SMC 方法需要 $f(X_2\mid X_1,Z)$（全人群）与 $H_0(t)$。一般而言，$f(X_2\mid X_1,Z,S=1)\ne f(X_2\mid X_1,Z)$，子研究中的累积基线风险也与全队列不同；因此不能直接把 SMC 用于子研究数据而不加修改。

- 协变量模型 $f(X_2\mid X_1,Z)$：只用子队列成员（不含子队列外病例）拟合，可得有效估计。
- 累积基线风险：在 SMC 的每轮迭代中，用修正的 Breslow 估计量（Borgan 和 Samuelsen, 2013）：

$$
\hat H_{CC,0}(t)=\frac{n_S(0)}{n}\sum_{\tau_k\le t}
\frac{1}{\sum_{l\in S_k}\exp(\hat\beta_{X_1}X_{1,l}+\hat\beta_{X_2}X_{2,l}+\hat\beta_ZZ_l)}, \tag{7.23}
$$

其中 $S_k$ 是在 $\tau_k$ 仍处风险的子队列成员，回归系数取当前值。该估计量用到子队列抽样比 $n_S(0)/n$，通常是已知的。R 包 `smcfcs` 实现了这些修正。

#### 示例 7.3：ARIC 队列

Keogh 等（2018）把上述方法用于 ARIC 研究，考察心血管病死亡与传统危险因素（收缩压、总胆固醇、HDL 胆固醇、吸烟、BMI）的关联，并调整性别、年龄、种族、教育程度。全队列 15,792 人，随访期间 1089 例心血管病死亡。按真实例子（Sanders et al., 2014）抽取 650 人的子队列。

总胆固醇与 HDL 在子研究之外设为缺失（设计性缺失）；收缩压、吸烟、BMI、种族、教育程度引入偶然缺失，缺失概率依赖性别与年龄，全队列每个变量约 10% 缺失。

结果（表 7.3）：不同分析的 log 风险比估计大体相似；MI 全队列方法的标准误通常不到完整记录病例队列分析的一半，两个胆固醇变量的效率增益较小（因为它们是设计性缺失）；MI 子研究与中间方法增益较小但仍可观。所有分析中，男性、年龄较大、吸烟、非白人、较高 BMI 与风险升高显著相关；较低教育程度、较高收缩压、较低 HDL 在完整记录分析中不显著，但在全队列 MI 与多数 MI 分析中显著。

### 7.5 讨论

本章的核心是：**填补缺失协变量时，必须把事件时间与删失信息恰当地纳入填补模型**。若不这样做，效应估计会严重向原假设值偏倚。Hippisley-Cox 等（2007）的 Qrisk 例子部分就是如此；Sterne 等（2009）也有相关讨论。

生存数据的 MI 没有「一个模型打天下」的方案。近似相容法（$D$ + 累积风险）在低维、风险形状不太极端时表现良好；SMC-FCS 与 `jomo` 在需要严格相容、含交互/非线性时更可靠；事件时间近似对数正态时可用变换正态/Tobit；分组时间可用分类时间模型；超大数据可用热卡；病例队列则要区分设计性缺失与零星缺失，并正确使用加权累积风险或修正 Breslow。

## 教学补充：一张方法选择表

| 情形 | 首选 | 次选/检查 | 不要做 |
|---|---|---|---|
| 协变量缺失，标准 Cox，低维 | FCS + $D$ + Nelson–Aalen 累积风险（方法 4） | 加 $X\times\hat H(T)$ 交互（方法 5） | 只对协变量回归，忽略结局 |
| 需要严格相容，含交互/非线性 | SMC-FCS（`smcfcs`） | 联合模型（`jomo`） | 先填补后变换 |
| 事件时间近似对数正态 | 变换正态/Tobit | 与 Cox 结果比较 | 对任意分布强行变换 |
| 事件时间已分组 | 无序分类时间模型 | 有序分类（若单调） | 把组中值当连续 |
| 删失事件时间需填补 | 条件生存分布抽签 | 非参数最近邻 KM（Hsu） | 把删失当事件或直接删除 |
| 超大数据/普查 | 热卡填补 | 倾向评分供体组 | 拟合庞大参数模型 |
| 病例队列，全队列数据可得 | 全队列 MI | 中间方法 | 只用子队列 CRA 并声称高效 |
| 病例队列，只有子研究数据 | 子研究 MI + 加权 $H_{CC}$ | 修正 Breslow + SMC | 直接用子研究 $H_0$ 而不修正 |

## 交互演示

### 图 7.1　结局信息怎样改写条件分布

```html
<div class="viz" data-viz id="viz-07-cond">
  <div class="viz-head">
    <p class="viz-title">图 7.1　f(X₁ | T, D, X₂) 随 D 与 H₀(T) 的变化</p>
    <p class="viz-sub">教学构造（按式 7.5 直接计算，未用原书图）。二元 X₁、logit P(X₁=1|X₂) = 1.2X₂；Cox 模型 β₁ = 0.8、β₂ = −0.3。拖动随访时间 H₀(T) 与 D，看条件概率如何偏离「只用 X₂ 的 logistic」。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v7-h0">基线累积风险 H₀(T) <output id="v7-h0-out">0.80</output></label>
        <input type="range" id="v7-h0" min="0" max="4" step="0.05" value="0.8">
      </div>
      <div class="ctl">
        <label for="v7-x2">协变量 X₂ <output id="v7-x2-out">0.0</output></label>
        <input type="range" id="v7-x2" min="-2.5" max="2.5" step="0.1" value="0">
      </div>
      <div class="ctl">
        <label for="v7-d">结局指标 D</label>
        <select id="v7-d">
          <option value="0">D = 0（删失）</option>
          <option value="1">D = 1（事件）</option>
        </select>
      </div>
    </div>
    <div id="v7-cond-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v7-cond-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>真实 P(X₁=1 | T, D, X₂)（式 7.5）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>忽略结局的 logistic（只用 X₂）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v7-cond-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var h0 = document.getElementById("v7-h0");
    var x2 = document.getElementById("v7-x2");
    var dd = document.getElementById("v7-d");
    var oh = document.getElementById("v7-h0-out");
    var ox = document.getElementById("v7-x2-out");
    var read = document.getElementById("v7-cond-readout");
    var b1 = 0.8, b2 = -0.3, a0 = 0, a1 = 1.2;

    function prob(x2v, H0, D) {
      var l0 = a0 + a1 * x2v;
      var l1 = l0 + b1 * D - H0 * (Math.exp(b1) - 1) * Math.exp(b2 * x2v);
      return 1 / (1 + Math.exp(-(l1 - l0)));
    }

    function draw() {
      var H0 = +h0.value, x2v = +x2.value, D = +dd.value;
      oh.textContent = H0.toFixed(2);
      ox.textContent = x2v.toFixed(1);
      var xs = P.linspace(-2.5, 2.5, 201);
      var truth = xs.map(function (z) { return prob(z, H0, D); });
      var naive = xs.map(function (z) { return 1 / (1 + Math.exp(-(a0 + a1 * z))); });

      var chart = new P.Chart(host, {
        height: 350,
        margin: { top: 18, right: 26, bottom: 50, left: 64 },
        xDomain: [-2.5, 2.5], yDomain: [0, 1],
        xTickValues: [-2, -1, 0, 1, 2],
        yTickValues: [0, 0.25, 0.5, 0.75, 1],
        yFormat: function (v) { return v.toFixed(2); },
        xLabel: "X₂", yLabel: "P(X₁ = 1 | ·)"
      });
      chart.setScales().axes();
      chart.line(xs.map(function (z, i) { return [z, truth[i]]; }),
                 { color: "var(--accent)", width: 2.6 });
      chart.line(xs.map(function (z, i) { return [z, naive[i]]; }),
                 { color: "var(--series-2)", width: 2, dash: "5 4" });
      chart.vline(x2v, { color: "var(--line-strong)", dash: "2 4" });
      chart.dots([[x2v, prob(x2v, H0, D)]], { color: "var(--accent)", r: 5 });
      chart.dots([[x2v, 1 / (1 + Math.exp(-(a0 + a1 * x2v)))]],
                 { color: "var(--series-2)", r: 4 });

      var pt = prob(x2v, H0, D);
      var pn = 1 / (1 + Math.exp(-(a0 + a1 * x2v)));
      var dev = pt - pn;
      read.innerHTML =
        "当前 X₂ = <b>" + x2v.toFixed(1) + "</b>，H₀(T) = <b>" + H0.toFixed(2) +
        "</b>，D = <b>" + D + "</b>：真实条件概率 <b>" + pt.toFixed(3) +
        "</b>，忽略结局的 logistic 给出 <b>" + pn.toFixed(3) + "</b>，差 " +
        (dev >= 0 ? "+" : "") + dev.toFixed(3) + "。<br>" +
        (D === 1 ? "事件发生时，" : "删失时，") +
        "指数项 −H₀(T)(e^β₁ − 1)e^{β₂X₂} 把整条曲线" +
        (D === 1 ? "抬高（β₁ > 0 时高风险个体更可能已发生事件）" : "压低") +
        "；H₀(T) 越大、X₂ 越负，偏离越大。只看 X₂ 的填补模型无法表达这一点，" +
        "于是把事件与删失混为一谈，把关联稀释。";
    }
    h0.addEventListener("input", draw);
    x2.addEventListener("input", draw);
    dd.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 实线（式 7.5 的精确条件概率）与虚线（忽略 $D$、$H_0(T)$ 的 logistic）在 $H_0(T)$ 大、$X_2$ 远离 0 时分开最明显；$H_0(0)$ 附近两者重合。
2. 把 $D$ 从 0 切到 1，整条曲线平移：事件信息本身就是一个强预测变量，这正是方法 4 把 $D$ 放进填补模型的理由。
3. 曲线的**形状**也不完全是 logistic——严格说式 (7.5) 不是 logistic 族。图上差异不大是因为 $X_2$ 只有一项；$X_2$ 维度升高、方差变大时，线性近似（式 7.6′）的误差会累积，这就是后文转向 SMC-FCS 的动机。

### 图 7.2　SMC 接受概率的形状

```html
<div class="viz" data-viz id="viz-07-smc">
  <div class="viz-head">
    <p class="viz-title">图 7.2　删失与事件观测的接受概率随 X₁ 的变化</p>
    <p class="viz-sub">原书式 (7.11)、(7.13) 的重新绘制。教学构造：β₁ = 0.8、β₂ = −0.3，X₂ = 0；H₀(T) 由滑杆控制。虚线是 H₀(T)e^{η} = 1，即事件观测接受概率的最大点。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v7s-h">H₀(T) <output id="v7s-h-out">1.20</output></label>
        <input type="range" id="v7s-h" min="0.15" max="4" step="0.05" value="1.2">
      </div>
      <div class="ctl">
        <label for="v7s-x2">X₂ <output id="v7s-x2-out">0.0</output></label>
        <input type="range" id="v7s-x2" min="-2" max="2" step="0.1" value="0">
      </div>
    </div>
    <div id="v7-smc-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v7-smc-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>D = 0：S(T|X₁) = exp(−H₀e^{η})</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>D = 1：H₀e^{1+η−H₀e^{η}}</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v7-smc-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var hs = document.getElementById("v7s-h");
    var xs2 = document.getElementById("v7s-x2");
    var oh = document.getElementById("v7s-h-out");
    var ox = document.getElementById("v7s-x2-out");
    var read = document.getElementById("v7-smc-readout");
    var b1 = 0.8, b2 = -0.3;

    function draw() {
      var H0 = +hs.value, x2v = +xs2.value;
      oh.textContent = H0.toFixed(2);
      ox.textContent = x2v.toFixed(1);
      var xs = P.linspace(-3, 3, 241);
      var cen = xs.map(function (x1) {
        return Math.exp(-H0 * Math.exp(b1 * x1 + b2 * x2v));
      });
      var evt = xs.map(function (x1) {
        var e = Math.exp(b1 * x1 + b2 * x2v);
        return Math.min(1, H0 * Math.exp(1 + b1 * x1 + b2 * x2v - H0 * e));
      });

      var chart = new P.Chart(host, {
        height: 350,
        margin: { top: 18, right: 26, bottom: 50, left: 64 },
        xDomain: [-3, 3], yDomain: [0, 1.08],
        xTickValues: [-3, -2, -1, 0, 1, 2, 3],
        yTickValues: [0, 0.25, 0.5, 0.75, 1],
        yFormat: function (v) { return v.toFixed(2); },
        xLabel: "X₁", yLabel: "接受概率"
      });
      chart.setScales().axes();
      chart.line(xs.map(function (z, i) { return [z, evt[i]]; }),
                 { color: "var(--series-2)", width: 2.4 });
      chart.line(xs.map(function (z, i) { return [z, cen[i]]; }),
                 { color: "var(--series-1)", width: 2.4 });
      var peak = (Math.log(1 / H0) - b2 * x2v) / b1;
      if (peak > -3 && peak < 3) {
        chart.vline(peak, { color: "var(--line-strong)", dash: "3 4" });
        chart.dots([[peak, 1]], { color: "var(--series-2)", r: 4.5 });
      }
      read.innerHTML =
        "当前 H₀(T) = <b>" + H0.toFixed(2) + "</b>，X₂ = <b>" + x2v.toFixed(1) + "</b>。" +
        "蓝色（删失）曲线随 X₁ 增大单调下降：风险越高，存活到 T 越不可能，" +
        "所以「删失在 T」越不支持大的 X₁。橙色（事件）曲线是单峰的，峰在 " +
        "H₀(T)e^{η} = 1 处" +
        (peak > -3 && peak < 3 ? "，此处 X₁ ≈ <b>" + peak.toFixed(2) + "</b>" : "（当前落在图示范围外）") +
        "。<br>把 H₀(T) 调到很小（随访刚开始）时，事件曲线几乎平；" +
        "调到很大（随访晚期）时，峰向左移，大 X₁ 几乎不可能。接受概率比较的是" +
        "「这个 X₁ 有多契合观测到的结局」，而不是「X₁ 有多常见」——后者由提议分布负责。";
    }
    hs.addEventListener("input", draw);
    xs2.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 两条曲线形状完全不同：删失只贡献生存概率（单调），事件贡献密度 $hS$（单峰）。这就是 (7.9) 与 (7.10) 要分开写的原因。
2. 事件曲线的峰随 $H_0(T)$ 移动：随访越长（$H_0$ 越大），越倾向于接受**小**的 $X_1$。缺失值与随访时间通过这一机制关联起来。
3. 峰值恒为 1，所以 (7.13) 可以直接与 $U(0,1)$ 比较，不需要再归一化。

### 图 7.3　删失事件时间的条件生存抽签

```html
<div class="viz" data-viz id="viz-07-condsurv">
  <div class="viz-head">
    <p class="viz-title">图 7.3　把生存曲线在 T₁ 处截断，从尾部抽事件时间</p>
    <p class="viz-sub">原书式 (7.14)–(7.15) 的重新绘制。教学构造：Weibull 基线 S₀(t) = exp(−0.02t^{1.5})，β₁ = 0.7、X₂ = 0，X₁ 由滑杆控制。拖动 T₁ 与 X₁，看 p₁、抽签区间与填补值 T* 如何变化。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v7c-t">删失时间 T₁ <output id="v7c-t-out">6.0</output></label>
        <input type="range" id="v7c-t" min="0.5" max="14" step="0.1" value="6">
      </div>
      <div class="ctl">
        <label for="v7c-x1">协变量 X₁ <output id="v7c-x1-out">0</output></label>
        <input type="range" id="v7c-x1" min="0" max="1" step="1" value="0">
      </div>
      <div class="ctl">
        <label for="v7c-u">尾部位置 q <output id="v7c-u-out">0.75</output></label>
        <input type="range" id="v7c-u" min="0" max="1" step="0.01" value="0.75">
      </div>
    </div>
    <div id="v7-condsurv-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v7-condsurv-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>S(t | X₁)：整条生存曲线</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>t ≥ T₁ 的尾部（重新归一化）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v7-condsurv-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var tt = document.getElementById("v7c-t");
    var xx = document.getElementById("v7c-x1");
    var uu = document.getElementById("v7c-u");
    var ot = document.getElementById("v7c-t-out");
    var ox = document.getElementById("v7c-x1-out");
    var ou = document.getElementById("v7c-u-out");
    var read = document.getElementById("v7-condsurv-readout");
    var b1 = 0.7, lam = 0.02, kap = 1.5;

    function S(t, x1) { return Math.exp(-lam * Math.pow(t, kap) * Math.exp(b1 * x1)); }

    function draw() {
      var T1 = +tt.value, x1 = +xx.value, u = +uu.value;
      ot.textContent = T1.toFixed(1);
      ox.textContent = x1;
      ou.textContent = u.toFixed(2);
      var p1 = 1 - S(T1, x1);
      var ut = p1 + (1 - p1) * u;            // 条件尾部内的分位
      // 解 1 - S(T*) = ut
      var Tstar = Math.pow(-Math.log(1 - ut) / (lam * Math.exp(b1 * x1)), 1 / kap);
      var tmax = Math.max(Tstar * 1.35, T1 * 1.8, 6);

      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 18, right: 26, bottom: 50, left: 64 },
        xDomain: [0, tmax], yDomain: [0, 1.04],
        yTickValues: [0, 0.25, 0.5, 0.75, 1],
        yFormat: function (v) { return v.toFixed(2); },
        xLabel: "t", yLabel: "S(t | X₁)"
      });
      chart.setScales().axes();

      var ts = P.linspace(0, tmax, 241);
      chart.line(ts.map(function (t) { return [t, S(t, x1)]; }),
                 { color: "var(--series-1)", width: 2.4 });
      var tail = ts.filter(function (t) { return t >= T1; });
      chart.line(tail.map(function (t) { return [t, S(t, x1) / S(T1, x1)]; }),
                 { color: "var(--series-2)", width: 2.2, dash: "6 4" });
      chart.vline(T1, { color: "var(--line-strong)", dash: "3 4" });
      chart.hline(p1, { color: "var(--line)", dash: "2 4" });
      chart.dots([[T1, S(T1, x1)]], { color: "var(--series-1)", r: 4.5 });
      chart.dots([[Tstar, S(Tstar, x1)]], { color: "var(--series-2)", r: 5.5 });

      read.innerHTML =
        "当前 T₁ = <b>" + T1.toFixed(1) + "</b>，X₁ = <b>" + x1 + "</b>，q = <b>" +
        u.toFixed(2) + "</b>：" +
        "S(T₁|X₁) = <b>" + S(T1, x1).toFixed(3) + "</b>，所以 p₁ = 1 − S(T₁) = <b>" +
        p1.toFixed(3) + "</b>。" +
        "u = p₁ + (1 − p₁)q = " + ut.toFixed(3) + "，反解 (7.15) 得到填补值 T* = <b>" +
        Tstar.toFixed(2) + "</b>（恒大于 T₁ = " + T1.toFixed(1) + "）。<br>" +
        "q → 1 时 T* 冲向无穷（尾部无事件时无法外推），q → 0 时 T* → T₁。" +
        "X₁ = 1 风险大，同样 T₁ 下 p₁ 更高、尾部更短，抽出的 T* 更靠近 T₁；" +
        "这正是它把协变量信息带进填补的方式。";
    }
    tt.addEventListener("input", draw);
    xx.addEventListener("input", draw);
    uu.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 实线是完整的 $S(t\mid X_1)$；虚线只是把 $t\ge T_1$ 的部分除以 $S(T_1)$——它就是「已知活过 $T_1$ 之后」的剩余生存曲线。
2. 抽签 $u$ 只在 $[p_1,1]$ 上取值，所以反解必然给出 $T^\star>T_1$。这是算法强制满足「事件时间晚于删失时间」的方式，而不是事后截断。
3. $u$ 接近 1 意味着落入曲线的最尾部：若 $\hat S$ 是 Cox 阶梯函数，最后一段可能根本没有事件，$S$ 永远降不到那么低。这时必须用参数尾外推，否则抽签会卡住——这是实践中最常见的实现失败。


## 案例：ARIC 病例队列的三种分析

把 7.4 节的思路落到一个具体分析计划：

1. **明确缺失类型**：总胆固醇、HDL 是设计性缺失（只在子研究测量）；收缩压、吸烟、BMI、种族、教育是零星缺失。前者依赖 $(T,D)$，在全队列中是 MAR；后者假定 MAR。
2. **选择数据可得情形**：若全队列数据可得，用全队列 MI，填补设计性缺失与零星缺失；若只有子研究数据，用子研究 MI，并用 $\hat H_{CC}$ 或修正 Breslow。
3. **填补模型**：连续变量用含 $D$、$\hat H(T)$ 的线性回归；分类变量用含 $D$、$\hat H(T)$ 的 logistic/多项 logit；若用 SMC，实质模型写成 Cox，协变量模型按子队列拟合。
4. **分析模型**：每个填补数据集拟合 Cox；全队列方法用全队列，子研究方法用子研究；用 Rubin 规则合并。
5. **报告**：给出各变量的 log 风险比、标准误、95% CI；比较 CRA、近似相容 MI、SMC 的结果；说明效率增益与结论稳健性。
6. **敏感性**：改变 $H(T)$ 的估计（全队列 NA vs 子队列加权 NA）；比较全队列、中间、子研究三种方法；检查零星缺失的 MAR 假设。

> 本案例的数值与设计来自原书示例 7.3；具体分析是教学重述，不是原书代码。

## R 复算：Cox 协变量填补、删失时间填补与病例队列

`code/chapter-07.R` 是教学实现，不是原书代码；数据为教学构造，非原书数据。2026-11-19 在 R 4.6.0 实跑，退出码 0，输出如下（原样贴入）：

```text
=== 1. Cox 实质模型下的协变量填补：完整记录、忽略结局的 FCS、
       累积风险 FCS（White-Royston 方法 4） ===
真值：h(t|X1,X2) = 0.03 exp(0.7 X1 - 0.5 X2)，X1 ~ Bern(0.5)，
X2|X1 ~ N(0.5 X1, 1)；删失 Exp(0.03)，约 50% 事件。
n = 1000；X1、X2 各自 30% MCAR；K = 10，重复 100 次。

 method bias_X1 bias_X2 empse_X1 empse_X2 cov_X1 cov_X2
     CR  0.0247 -0.0168   0.1284   0.0672   0.97   0.96
   FCS0 -0.2893  0.1876   0.0741   0.0328   0.11   0.03
   FCSH -0.0229  0.0142   0.1106   0.0492   0.96   0.96

读法：忽略结局的 FCS 把两个系数都拉向 0；纳入删失指示 D 与
Nelson-Aalen 累积风险的 FCS 明显改善，偏倚与覆盖率都接近完整记录。

=== 1b. SMC 接受概率的数值核对（式 7.9-7.11） ===
单个缺失的二元 X1：精确枚举 X1=0/1 的后验，与拒绝抽样比较。

单位  D  精确后验  拒绝抽样频率  绝对差
   1  0   0.1378      0.1427       0.0049
   8  1   0.5442      0.5499       0.0057
  11  0   0.5087      0.5184       0.0096
  12  1   0.2631      0.2651       0.0020
  23  0   0.3436      0.3510       0.0074
  27  0   0.2704      0.2677       0.0026
最大绝对差： 0.0096 （8000 次接受值；蒙特卡洛误差约 0.006）

=== 2. 填补删失事件时间：Weibull 实质模型 ===
真值：X1 ~ Bern(0.5)，X2 ~ N(0.5 X1, 1)，
S(t|X) = exp[-0.02 t^1.5 exp(0.7 X1 - 0.4 X2)]，删失 Exp(0.02)。
用 survreg 拟合 Weibull，抽参数，按条件生存分布填补删失时间。

删失人数： 122 
删失者真实事件时间中位数： 13.425 
20 次参数抽样的填补中位数均值：
  总体： 13.375 ；X1=0： 14.255 （真实  15.529 ） ；X1=1： 12.136 （真实  11.461 ）
  忽略协变量的边际填补：X1=0 中位数  14.026 ；X1=1 中位数  14.703 
读法：条件填补恢复了「X1=1 风险高、事件时间短」的组间差异；
忽略协变量时两组被填成相近的分布，组间差异被压缩。

=== 3. 病例队列设计：全队列、子队列 CRA 与伪偏似然 ===
全队列 n = 2000；子队列 400 人；X1 仅在子研究（子队列 + 全部病例）测量。

全队列 Cox：      beta1 = 0.837 ，beta2 = -0.405 
子队列 CRA：      beta1 = 0.793 ，beta2 = -0.443 
病例队列伪偏似然：beta1 = 0.794 （朴素 SE 0.061 ），beta2 = -0.452 （朴素 SE 0.03 ）
说明：伪偏似然的 SE 需用三明治估计；此处只作点估计演示。

加权累积风险核对（t 为事件时间的 25%、50%、75% 分位）：
t = 5.74 ：H_CC = 0.1747 ，H_CC* = 0.8715 ，比值 = 0.2 ；风险人数比 n(t)/n_S(t) = 5.01 
t = 14.93 ：H_CC = 0.4131 ，H_CC* = 2.0599 ，比值 = 0.201 ；风险人数比 n(t)/n_S(t) = 5 
t = 32.54 ：H_CC = 0.8114 ，H_CC* = 4.0415 ，比值 = 0.201 ；风险人数比 n(t)/n_S(t) = 5.162 
n/n_S(0) = 5 
说明：H_CC 与 H_CC* 的比值约等于子队列抽样比 n_S(0)/n；
因此 H_CC* 可直接由子研究数据用 Nelson-Aalen 得到，二者只差一个常数。
```

### 结果解读

**第一部分**比较完整记录、忽略结局的 FCS、纳入 $D$ 与累积风险的 FCS。完整记录在 MCAR 下近似无偏；忽略结局的 FCS 把两个系数都大幅拉向 0（$\beta_1$ 偏倚约 $-0.29$，$\beta_2$ 约 $+0.19$），覆盖率极低；纳入 $D$ 与 $\hat H(T)$ 后偏倚降到约 $-0.03$ 与 $+0.02$，覆盖率接近名义水平。这正是 White–Royston 方法 4 的要点：**结局信息不能省**。

**第一部分 1b** 核对 SMC 的接受概率：对单个缺失的二元 $X_1$，精确枚举 $X_1=0/1$ 的后验，与拒绝抽样的接受频率比较。两者应在蒙特卡洛误差内一致；这验证了式 (7.9)–(7.11) 的实现。注意，本机未安装 `smcfcs`，因此没有给出完整的 SMC-FCS 覆盖率模拟；原书表 7.2 的结果在本讲 7.1.2 节复述。

**第二部分**用 Weibull 模型填补删失事件时间。条件填补（含 $X_1,X_2$）的总体中位数 13.375，与删失者的真实事件时间中位数 13.425 几乎相同；分组看，$X_1=1$ 的填补中位数（12.1）短于 $X_1=0$（14.3），与真实方向一致。忽略协变量的边际填补把两组填成 14.0 与 14.7——不仅组间差异被压缩，连方向都反了。这是「填补模型必须含实质模型协变量」的直接演示。填补值全部大于删失时间，这是算法构造保证的。

**第三部分**构造一个病例队列：全队列 2000 人，子队列 400 人，$X_1$ 只在子研究测量。全队列 Cox、子队列 CRA、病例队列伪偏似然给出相近的点估计（$\beta_1$ 分别为 0.837、0.793、0.794）；子队列 CRA 略有损失，因为它丢掉了子队列外病例的信息。加权累积风险核对显示 $H_{CC}$ 与 $H_{CC}^\star$ 的比值约为子队列抽样比 0.2，说明两者只差一个常数；这正是可以用子研究数据的 Nelson–Aalen 估计代替全队列累积风险的原因。

## 练习

<div class="exercise">
<div class="ex-num">练习 7.1　从似然推出条件分布</div>
<p>从 (7.1) 与 (7.4) 推出 (7.5)。说明为什么 $D$ 与 $H_0(T)$ 必须进入 $X_1$ 的条件分布，而 $h_0(T)$ 在 $D=1$ 时只贡献一个与 $X_1$ 无关的常数。</p>
<details><summary>展开答案</summary>
<div><p>(7.4) 的分子是 $f(T,D\mid X_1,X_2)f(X_1\mid X_2)$；取对数，$f(T,D\mid X_1,X_2)$ 的对数就是 (7.1)。把 (7.1) 展开：$D\log h_0(T)+D(\beta_1X_1+\beta_2X_2)-H_0(T)e^{\beta_1X_1+\beta_2X_2}$。其中 $D\log h_0(T)$ 与 $X_1$ 无关，可并入常数；剩下 $D(\beta_1X_1+\beta_2X_2)-H_0(T)e^{\beta_1X_1+\beta_2X_2}$ 加上 $\log f(X_1\mid X_2)$。因此 $D$ 与 $H_0(T)$ 都出现；$h_0(T)$ 只在 $D=1$ 时以 $\log h_0(T)$ 出现，且不含 $X_1$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.2　二元情形的线性化</div>
<p>从 (7.5) 推出 (7.6)，并说明在什么条件下可以把它近似为对 $X_2,D,H_0(T),X_2\times H_0(T)$ 的 logistic 回归。若 $X_2$ 不存在，为什么是精确的？</p>
<details><summary>展开答案</summary>
<div><p>对 $X_1=1$ 与 $X_1=0$ 的对数密度作差：$\operatorname{logit}P(X_1=1\mid T,D,X_2)=\operatorname{logit}P(X_1=1\mid X_2)+D\beta_1-H_0(T)(e^{\beta_1}-1)e^{\beta_2X_2}$。最后一项含 $e^{\beta_2X_2}$；当 $\operatorname{Var}(X_2)$ 小时，可在 $X_2=0$ 附近线性化，$e^{\beta_2X_2}\approx1+\beta_2X_2$，于是得到 $\varsigma_0+\varsigma_1X_2+\varsigma_2D+\varsigma_3H_0(T)+\varsigma_4H_0(T)X_2$。若 $X_2$ 不存在，$e^{\beta_2X_2}=1$，最后一项只是 $H_0(T)$ 的线性项，logistic 回归精确。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.3　指数风险下的 $H_0(T)$</div>
<p>设 $h_0(t)=\lambda$。写出 $H_0(t)$，并说明 White–Royston 方法 2（用 $T$）与方法 4（用 $\hat H(T)$）在指数风险下为什么近似等价。</p>
<details><summary>展开答案</summary>
<div><p>$H_0(t)=\lambda t$，所以 $H_0(T)\propto T$。方法 2 用 $T$ 作协变量，方法 4 用 $\hat H(T)$；在指数风险下二者只差一个常数 $\lambda$，对线性/ logistic 填补模型的拟合（斜率）等价。若风险不是指数，$H_0(T)$ 与 $T$ 的关系非线性，用 $T$ 就会误设；方法 4 用非参数累积风险，适应面更广。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.4　为什么会有向 0 的偏倚</div>
<p>忽略结局的 FCS 把 $X_1$ 只对 $X_2$ 回归。用 (7.6) 解释：为什么这会稀释 $X_1$ 与事件时间的关联？为什么偏倚方向是向 0（风险比向 1）？</p>
<details><summary>展开答案</summary>
<div><p>真实条件分布含 $D\beta_1$ 与 $-H_0(T)(e^{\beta_1}-1)e^{\beta_2X_2}$。忽略 $D$ 与 $H_0(T)$ 的模型把事件者和删失者、早期和晚期随访者混在一起，填补值不区分「谁发生了事件」。于是填补后的 $X_1$ 与事件时间的条件关联被平均掉，Cox 回归的 $\beta_1$ 向 0 收缩。偏倚方向向 0，是因为遗漏的项 $D\beta_1$ 与事件风险同号：事件者的 $X_1$ 应更高（若 $\beta_1>0$），忽略它就把事件者的 $X_1$ 填得不够高，关联被稀释。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.5　SMC 的接受概率（事件）</div>
<p>对 $D_i=1$，从 (7.12) 推出 (7.13)，并验证最大值在 $H_0(T)e^{\eta}=1$ 处取 1。</p>
<details><summary>展开答案</summary>
<div><p>令 $g(\eta)=\eta-H_0e^\eta$。$g'(\eta)=1-H_0e^\eta=0$ 得 $H_0e^\eta=1$；此时 $g=-1-\log H_0$，$e^g=e^{-1}/H_0$。因此 $\max f=h_0(t)e^{-1}/H_0(t)$。接受概率 $f(\eta^\star)/f_{\max}=h_0e^{\eta^\star-H_0e^{\eta^\star}}/(h_0e^{-1}/H_0)=H_0\exp(1+\eta^\star-H_0e^{\eta^\star})$。在 $H_0e^{\eta^\star}=1$ 时，指数为 $1+(-1)=0$，概率为 1。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.6　SMC 的接受概率（删失）</div>
<p>对 $D_i=0$，证明接受概率是 $S(T_i\mid X_1^\star,X_2)$，并说明为什么不需要再除以一个小于 1 的最大值。</p>
<details><summary>展开答案</summary>
<div><p>$D=0$ 时目标密度是 $S(T\mid X)=\exp\{-H_0(T)e^{\eta}\}$。它在 $\eta\to-\infty$ 时趋于 1，因此最大值是 1（在实数轴上；对二元 $X_1$，真正的最大值是 $\max\{S(0),S(1)\}\le1$，用 1 作上界仍然有效，只是接受率略低）。所以接受概率就是 $S(T_i\mid X^\star)$。若用二元支撑的真实最大值，接受率会更高，但不会改变抽样的目标分布。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.7　删失时间抽签</div>
<p>设 $S(t)=\exp(-0.2t)$，某人在 $T_{i1}=2$ 处删失。计算 $p_i$；若抽到 $u_i=0.6$，求填补的事件时间 $T_i^\star$。验证 $T_i^\star>T_{i1}$。</p>
<details><summary>展开答案</summary>
<div><p>$S(2)=e^{-0.4}=0.6703$，$p_i=1-S(2)=0.3297$。解 $0.6=1-e^{-0.2T^\star}$，即 $e^{-0.2T^\star}=0.4$，$T^\star=-\log0.4/0.2=4.581$。$4.581>2$，符合删失者事件时间晚于删失时间。若 $u_i$ 从 $U(0.3297,1)$ 抽，任何 $u_i>0.3297$ 都给出 $T^\star>2$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.8　热卡的双重抽样</div>
<p>解释热卡填补中「先从完全观测单位抽供体池，再从供体池抽供体」为什么是两次抽样。若只做第二次（固定供体池），会低估哪一部分方差？</p>
<details><summary>展开答案</summary>
<div><p>第一次抽样模拟「组内重抽样概率 $p_i$」的不确定性，近似贝叶斯自助；第二次抽样给每个缺失单位抽一个供体，模拟给定供体池后的抽样变异。若固定供体池、只做第二次，则每次填补的供体池相同，填补间变异只反映「从同一池中抽谁」，漏掉了「池本身可能不同」的不确定性，因而低估填补间方差，Rubin 方差偏小、覆盖率偏低。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.9　病例队列的伪偏似然</div>
<p>设全队列 1000 人，子队列 200 人；某事件时刻 $\tau$ 的风险集中有 300 人，其中 60 人在子队列；事件者不在子队列。写出该时刻伪偏似然分母中的风险集人数，并解释为什么不能直接用全队列的 300 人。</p>
<details><summary>展开答案</summary>
<div><p>$\mathcal R^\star$ 包含子队列中在 $\tau$ 仍处风险的 60 人，再加上事件者本人（不在子队列），共 61 人。全队列风险集 300 人中有 240 人的 $X_1$ 未测量，无法进入分母；伪偏似然只用子研究成员 + 事件者，因此是 61 人。这样得到的估计相合，但标准误需用三明治方法，因为风险集是抽样的、不是全队列。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.10　设计性缺失与 MAR</div>
<p>在病例队列中，$X_1$ 只在子研究测量。为什么说它在全队列中是 MAR，而在「只分析子研究」时又不能简单地把 $S=1$ 忽略？给出使 $f(X_2\mid T,D,X_1,Z,S=1)=f(X_2\mid T,D,X_1,Z)$ 成立的关键等式。</p>
<details><summary>展开答案</summary>
<div><p>在全队列中，$X_1$ 是否缺失完全由子队列抽样与病例状态决定，而这两者都由完全观测的 $(T,D)$ 与随机抽样决定，因此给定 $(T,D)$ 后缺失与 $X_1$ 无关，是 MAR。只分析子研究时，$S=1$ 的抽样依赖于 $D$（子队列随机、病例全部纳入），所以一般 $f(X_2\mid T,D,X_1,Z,S=1)\ne f(X_2\mid T,D,X_1,Z)$；关键等式是 $P(S=1\mid T,D,X_1,X_2,Z)=P(S=1\mid D)$，它成立时条件分布中的 $S=1$ 可以去掉。注意这个等式对 $X_2$ 的填补成立，但对 $X_1$ 的设计性缺失不适用；后者需要全队列或加权方法。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 事件发生时间 | time-to-event | 从随访开始到事件发生的时间 |
| 右删失 | right censoring | 只知道事件时间晚于删失时间 |
| 风险函数 | hazard function | $h(t)=f(t)/S(t)$，瞬时事件率 |
| 生存函数 | survival function | $S(t)=P(T>t)$ |
| 累积风险 | cumulative hazard | $H(t)=\int_0^t h(s)\,ds$ |
| 比例风险模型 | proportional hazards model | Cox 模型，风险比不随时间变 |
| 偏似然 | partial likelihood | Cox 的估计方法，不需基线风险 |
| 基线风险 | baseline hazard | $h_0(t)$，协变量为 0 时的风险 |
| Nelson–Aalen 估计 | Nelson–Aalen estimator | 累积风险的非参数估计 |
| Breslow 估计 | Breslow estimator | 给定 $\beta$ 的基线累积风险估计 |
| 近似相容 | approximately compatible | 填补模型与实质模型近似一致 |
| 实质模型相容 | substantive model compatible | 填补模型由实质模型与协变量模型推出 |
| 拒绝抽样 | rejection sampling | 从提议分布抽，按接受概率保留 |
| 提议分布 | proposal distribution | 拒绝抽样中用来生成候选值的分布 |
| 接受概率 | acceptance probability | 候选值被保留的概率 |
| 事件示性变量 | event indicator | $D=1$ 事件，$D=0$ 删失 |
| 完全随机删失 | censoring completely at random (CCAR) | 删失与事件时间完全独立 |
| 随机删失 | censoring at random (CAR) | 给定协变量后删失独立 |
| 非随机删失 | censoring not at random (CNAR) | 给定协变量后仍依赖事件时间 |
| 信息性删失 | informative censoring | 删失携带事件时间信息 |
| 热卡填补 | hot-deck imputation | 从相似观测中借值 |
| 供体池 | donor pool | 热卡/匹配中候选供体的集合 |
| 贝叶斯自助 | Bayesian bootstrap | 用随机权重重抽样的贝叶斯方法 |
| 最近邻 | nearest neighbour | 按距离选出的相似个体 |
| 风险评分 | risk score | $X^\top\hat\beta$，线性预测子 |
| 双重稳健 | doubly robust | 两个模型中有一个正确即可 |
| 病例队列设计 | case–cohort design | 子队列 + 全部病例的子研究 |
| 子队列 | subcohort | 随访开始时随机抽取的子样本 |
| 设计性缺失 | missing by design | 按研究设计只在部分样本测量 |
| 零星缺失 | sporadic missingness | 非设计性的偶然缺失 |
| 伪偏似然 | pseudo-partial likelihood | 病例队列的修正偏似然 |
| 三明治估计 | sandwich estimator | 稳健方差估计 |
| 超额风险比 | excess hazard ratio (EHR) | 相对生存模型中的风险比 |
| 相对生存 | relative survival | 癌症患者生存与一般人群生存之比 |
| Tobit 模型 | Tobit model | 含删失/截断的回归模型 |
| 区间删失 | interval censoring | 只知道事件发生在某区间内 |

## 易错点

1. **填补协变量时只放其他协变量，不放 $D$ 与随访时间。** 这会把事件者与删失者混在一起，风险比向 1 偏；本书模拟中偏倚可达 $-0.3$（对数风险比）。
2. **用 $T$ 或 $T^2$ 代替 $H_0(T)$ 而不检查风险形状。** 只有指数/特定 Weibull 风险下才合适；形状错了会系统偏倚。优先用 Nelson–Aalen 累积风险。
3. **把边际 Nelson–Aalen 当成基线累积风险。** 两者只在协变量效应弱时接近；效应大时方法 4 也会有偏。若需严格相容，用 SMC 或联合模型。
4. **加入所有交互导致模型臃肿。** $H_0(T)$ 与每个协变量的交互会使填补模型维度迅速增加，可能不收敛；可先基于完整记录做变量选择。
5. **把删失当成事件，或把删失观测直接删除。** 前者低估事件时间，后者在 CAR 下也可能有偏；标准生存分析已能处理删失，不要额外破坏。
6. **认为 CAR 下填补删失时间总能提高效率。** 若实质模型已含使 CAR 成立的全部协变量，填补不会带来额外信息；它的价值在边际估计、协变量子集或辅助变量。
7. **把 CCAR/CAR 与 MCAR/MAR 混为一谈。** 它们平行但不同：删失机制作用于「事件时间是否被观察到」，缺失机制作用于「协变量值是否被观察到」。
8. **热卡供体组过大或过小。** 组太大，供体不相似，引入偏倚；组太小，供体池空或方差大。供体组应建立在「可交换」的单位上。
9. **病例队列中只用子队列 CRA，却声称利用了全部病例。** 子队列 CRA 有效但效率低；要利用子队列外病例，必须用伪偏似然或全队列 MI。
10. **病例队列伪偏似然用普通 Cox 标准误。** 伪偏似然不是真正的偏似然，普通 Fisher 信息会低估方差；要用三明治估计。
11. **认为 SMC-FCS 忽略基线风险不确定性就一定覆盖率不足。** Bartlett 等的模拟显示覆盖率仍正确，但这是经验结果；在别的设定下要检查。
12. **把设计性缺失当成普通 MAR 而不检查抽样机制。** 在全队列中它依赖 $(T,D)$，可以是 MAR；在子研究中若忽略 $S$，条件分布会变。关键等式是 $P(S=1\mid T,D,X_1,X_2,Z)=P(S=1\mid D)$。
13. **区间删失直接用 KM 填补。** 区间删失的 KM 跳跃更少、更大；先用线性插值平滑，再填补。
14. **非参数填补用太少的填补数。** 蒙特卡洛误差大，$K=10$ 可能不够；Hsu 等建议可到 $K=100$。

## 原书问题记录

1. **式 (7.1) 的排版。** 译本 HTML 将 $D_i\log f+(1-D_i)\log S$ 与 $D_i\log h-H$ 分成两行，等号在第二行开头；阅读时按 PDF 第 179 页核对，确认等价。
2. **式 (7.8) 的花括号。** PDF 第 184 页印为 $\exp\{\ell(T_i,D_i,x_1,x_2;\beta\}f_{12}(...)$，缺少右花括号；按上下文应为 $\exp\{\ell(\cdot)\}f_{12}(\cdot)$。这是排版错误，不是数学错误。
3. **式 (7.13) 的 $e^1H_0(t)/h_0(t)$。** PDF 第 185 页把 $e\,H_0(t)/h_0(t)$ 排成 $e1H_0(t)/h_0(t)$（$e$ 与 $1$ 连写）；按推导应为 $e\cdot H_0(t)/h_0(t)$。
4. **式 (7.16) 的编号。** 本讲把 Hsu 等的距离定义为 (7.16)，原书未给它单独编号；为便于引用，本讲编号，非原书编号。
5. **式 (7.17) 的编号。** 同上，原书式 (7.14) 是 $\sqrt{w_Sd^S+w_Cd^C}$；本讲为叙述方便写成 (7.17)，内容对应原书 (7.14)。
6. **7.1.1 节「two covariates」句子。** 译本第 197 页在「设我们有两个协变量 $X_{i,1},X_{i,2}$」后直接进入生存函数定义，英文原文也在此处断句；PDF 第 179 页同样如此，属于原文省略，不是缺页。
7. **表 7.2 的数值。** 译本只保留表题与说明，未保留完整表格；本讲只引用正文中的关键数字（$n=1000$ 时 $\beta_2$ 覆盖率 47%），未编造表格数值。
8. **表 7.3 的数值。** 译本未保留完整表格；本讲只复述正文的定性结论（标准误减半、年龄 EHR 升高等），未编造具体估计。
9. **示例 7.2 的随访时间分类。** 译本写作「0–6 个月、6–12 个月、此后按年直至 5 年、>5 年」；PDF 第 181 页相同。注意第一段是 6 个月，不是 1 年。
10. **7.4.5 的 $H_{CC}$ 公式。** 译本把 $n_S(0)/n$ 放在求和号外，PDF 第 195 页相同；本讲按此写。注意 $H_{CC}$ 与 $H_{CC}^\star$ 只差常数 $n_S(0)/n$，不要误以为两者相等。
11. **「245 块」与「已译 214/214」。** 译本元信息只统计已有块，不等于整章覆盖；本讲已逐节对照 PDF 第 197–221 页，未发现缺页。表 7.1–7.3 的表格数值在译本中不完整，已如实记录。

## 复习清单

- [ ] 能写出生存数据的对数似然 (7.1)
- [ ] 能写出 Cox 模型 (7.2) 与 (7.3)
- [ ] 能推出给定 $T,D,X_2$ 时 $X_1$ 的条件分布 (7.5)
- [ ] 能写出二元情形的精确 logit (7.6) 与线性近似 (7.6')
- [ ] 能解释为什么连续情形 (7.7) 不是正态
- [ ] 能列出 White–Royston 的六种方法
- [ ] 能说出方法 4 为什么是「一般情形下最好」
- [ ] 能说明 $T$、$T^2$ 方法何时合适、何时失效
- [ ] 能描述变换正态/Tobit 方法的适用条件
- [ ] 能描述分类时间法的删失先验
- [ ] 能复述示例 7.1 的主要数字
- [ ] 能描述示例 7.2 的缺失比例与 FCS 模型
- [ ] 能写出联合模型的分解与 MH 接受概率 (7.8)
- [ ] 能写出 SMC-FCS 的三步与接受概率 (7.9)–(7.13)
- [ ] 能解释为什么提议分布可以任意
- [ ] 能复述 Bartlett 等模拟的 $n=1000$ 与 $n=100$ 结论
- [ ] 能区分 CCAR、CAR、CNAR
- [ ] 能说明何时值得填补删失事件时间
- [ ] 能写出条件生存分布抽签的三步
- [ ] 能描述热卡填补的双重抽样与贝叶斯自助
- [ ] 能描述 Hsu 等的最近邻 KM 方法与双重稳健性
- [ ] 能描述病例队列的标准分析与伪偏似然
- [ ] 能区分设计性缺失与零星缺失
- [ ] 能描述全队列、中间、子研究三种 MI
- [ ] 能写出加权 $H_{CC}$ 与修正 Breslow
- [ ] 能复述示例 7.3 的 ARIC 结论

> **下一讲**：[第 8 章　预后模型、缺失数据与多重填补](08-prognostic-models.html) —— 从生存数据的单个风险模型，走向预后模型的构建、表现评估与验证：缺失发生在建模阶段还是实施阶段，MI 在其中扮演什么角色。
