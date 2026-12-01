# 第 11 章　测量误差与误分类的多重填补

## 学习目标

读完这一讲，你应该能够：

1. 区分**缺失**与**测量误差**：前者是「该看的没看到」，后者是「看到的值不等于真值」；并说明为什么测量误差可以被改写成「真协变量缺失」的填补问题。
2. 写出验证数据（validation data）下 $f(X\mid W,Y,Z)$ 的分解 (11.1)，并说明三个因子各自对应什么模型、为什么不需要为无误差协变量 $Z$ 建模。
3. 解释**非差异误差假定**（non-differential error）$Y\perp\!\!\!\perp W\mid X,Z$ 与 $\alpha_W=0$ 的等价关系，以及它在联合模型里引入了什么约束。
4. 对连续暴露的经典测量误差，推导衰减因子 $\mathrm{Var}(X\mid Z)/(\mathrm{Var}(X\mid Z)+\sigma_U^2)$；并说明为什么正确测量的混杂变量 $Z$ 的系数也会产生偏倚。
5. 在验证数据下用正态回归填补连续 $X$、用 logistic 回归填补二元 $X$，并说明填补模型为什么必须含结局 $Y$。
6. 解释复制数据（replication data）下 $\sigma_U^2$ 的可识别性：$\mathrm{Var}(W_1-W_2)=2\sigma_U^2$，以及 $(W_1,W_2)\mid(Y,Z)$ 的随机截距混合模型表示。
7. 说明验证数据、复制数据与外部信息三种设计分别需要哪些模型、哪些假定，以及标准 MI 软件能否直接使用。
8. 复述 Reiter (2008) 的嵌套两阶段填补：$K_1$ 组外部后验参数、每组 $K_2$ 次填补，以及方差估计量 $\bar W-B_{K_2}+(1+1/K_1)B_{K_1}-B_{K_2}/K_2$。
9. 说明为什么直接把 $K_1K_2$ 次嵌套填补当作独立填补会让 Rubin 方差高估，以及为什么该估计量可能为负、负时怎么办。
10. 识别高缺失信息比例带来的实践问题：需要更多填补、MCMC 收敛更慢、Rubin 规则的正态基础可能失效，何时应改用完全贝叶斯。
11. 判断结局变量测量误差在什么情况下可以忽略、在什么情况下不能忽略。
12. 为一个含协变量测量误差的研究写出可审计的填补分析计划，包括主分析、非差异假定、敏感性分析与报告要点。

## 先修检查

- **第 2 讲**：Rubin 规则、proper imputation、 congeniality（相容性）。测量误差填补的核心风险正是填补模型与分析模型不相容——例如填补 $X$ 时用了 $W$，但分析模型只含 $X$；或者填补模型假定了非差异误差，分析模型却没有利用这个约束。
- **第 6 讲**：协变量缺失的填补、SMC-FCS（substantive model compatible FCS）。第 11 章的很多算法是第 6 章思想在测量误差下的特例：把 $X$ 当作缺失协变量，把 $W$ 当作辅助变量。
- **第 7 讲**：生存结局的填补模型。例 11.1 的结局是删失生存时间，填补 $X$ 时该用基线累积风险 $H_0(t)$ 还是 $\log T$，结论直接来自 White 与 Royston (2009)。
- **第 9 讲**：多水平模型与随机效应。复制数据下的联合模型就是带随机截距的线性混合模型。
- **基础统计**：多元正态的条件分布、线性回归的衰减公式、logistic 回归、灵敏度与特异度、Cox 模型。若这些不熟，先复习第 3、4、7 讲的相关小节。

一个 5 行的补充：若 $X\sim N(\mu_X,\sigma_X^2)$，$W=X+U$，$U\sim N(0,\sigma_U^2)$ 且独立，则
$E[X\mid W]=\mu_X+\frac{\sigma_X^2}{\sigma_X^2+\sigma_U^2}(W-\mu_X)$，
$\mathrm{Var}(X\mid W)=\frac{\sigma_X^2\sigma_U^2}{\sigma_X^2+\sigma_U^2}$。
这两个公式是本章所有「正态填补」的算术基础。

---

## 11.1 问题：当协变量本身测不准

### 11.1.1 缺失与测量误差是两类问题

缺失数据问的是：$X_i$ **没有记录**。测量误差问的是：$X_i$ 记录了，但记录的是 $W_i=X_i+U_i$，其中 $U_i$ 是测量噪声。二者在数据上的表现不同：

- 缺失：观测数据是 $(Y_i,Z_i)$，$X_i$ 完全不可见；缺失机制 $P(R_i=1\mid Y,X,Z)$ 决定谁能被看到。
- 测量误差：观测数据是 $(Y_i,W_i,Z_i)$，每个个体都有 $W_i$，但没有人（或只有少数人）有真正的 $X_i$。

**关键观察**：若把 $X$ 看成「真正想分析的变量」，那么测量误差数据就是「$X$ 缺失、$W$ 是辅助变量」的缺失数据问题。Heitjan 与 Rubin (1991) 把这种现象称为**粗化**（coarsening）：观测到的 $W$ 是对 $X$ 的粗化版本，缺失只是粗化的一种极端形式（粗化到「什么都不知道」）。这个视角把第 1–10 章的工具直接搬到测量误差上。

但有一个重要差别：**谁来告诉我们 $X$ 与 $W$ 的关系？** 缺失数据下，$X$ 与 $Y,Z$ 的关系可以从观测数据估计；测量误差下，若从没有人观测到 $X$，则 $f(W\mid X)$ 与 $f(X)$ 的某些参数不可识别。第 11 章按「谁知道 $X$」分成三种设计：

| 设计 | 谁有真实 $X$ | 典型场景 | 本章位置 |
|---|---|---|---|
| 验证数据（validation） | 一个随机子样本 | 研究内设验证子研究；金标准测量成本高 | 11.2 |
| 复制数据（replication） | 没有人；子样本有第二次误差测量 $W_2$ | 同一人重复测量，如两次血压 | 11.3 |
| 外部信息（external） | 另一项研究有 $(Y,X,W)$ | 外部研究只发表参数估计 | 11.4 |

### 11.1.2 经典测量误差的衰减公式

设真实模型为

$$
Y_i=\beta_0+\beta_X X_i+\varepsilon_i,\qquad \varepsilon_i\sim N(0,\sigma_Y^2),
$$

测量模型为 $W_i=X_i+U_i$，$U_i\sim N(0,\sigma_U^2)$ 且与 $X_i,\varepsilon_i$ 独立。用 $W$ 代替 $X$ 做回归，得到的系数是

$$
\beta_W=\frac{\mathrm{Cov}(Y,W)}{\mathrm{Var}(W)}
=\frac{\beta_X\mathrm{Var}(X)}{\mathrm{Var}(X)+\sigma_U^2}
=\beta_X\cdot\frac{\mathrm{Var}(X)}{\mathrm{Var}(X)+\sigma_U^2}.
$$

因子 $\mathrm{Var}(X)/(\mathrm{Var}(X)+\sigma_U^2)$ 称为**可靠性比**（reliability ratio）。它永远小于 1，所以 $\beta_W$ 向 0 衰减——这就是**衰减偏倚**（attenuation bias），也叫稀释（dilution）。$\sigma_U^2$ 越大，衰减越严重；当测量噪声与真实变异同量级时，系数只剩一半。

更麻烦的是**混杂变量**。若 $X$ 与正确测量的 $Z$ 相关，而分析模型是 $Y=\beta_0+\beta_X X+\beta_Z Z+\varepsilon$，那么把 $W$ 代入后，不仅 $\beta_W$ 衰减，$\beta_Z$ 也会偏离真值。原因是 $W$ 里的噪声与 $X$ 相关，而 $X$ 又与 $Z$ 相关，回归会把一部分 $X$ 的效应错误地分配给 $Z$。本讲图 11.1 会把这个偏倚画出来；R 复算第 1 节给出一个具体数值：真值 $\beta_X=1,\beta_Z=0.8$，$\sigma_U=1$ 时天真分析得到 $0.426$ 与 $1.083$。

**注意**：这里的「天真分析」不是指「没有做 MI」，而是指「把 $W$ 当成 $X$ 直接放进分析模型」。后文的 MI 之所以有效，是因为它把 $X$ 当作缺失变量、用 $W$ 和 $Y,Z$ 去填补，而不是把 $W$ 当作 $X$。

### 11.1.3 三种设计对应的三个问题

在进入 11.2 之前，先把三种设计各自要回答的问题列清楚。它们不是三种软件选项，而是三种**识别策略**：

1. **验证数据**：$X$ 在一个随机子样本中被观测。由于子样本是随机的，验证子样本中的 $X$ 缺失是**由设计决定的 MCAR**；于是可以直接在验证子样本上拟合 $f(X\mid W,Y,Z)$，再对全样本填补。标准 MI 软件（如 `mice`）就能做，只要把 $X$ 指定为待填补变量。识别靠的是「有人有真值」。
2. **复制数据**：没有人有真值，但子样本有第二次误差测量。若两次误差独立且方差相同，则 $\mathrm{Var}(W_1-W_2)=2\sigma_U^2$，误差方差被识别。$X$ 对所有人都缺失，标准 MI 软件无法直接拟合 $f(X\mid W_1,W_2,Y,Z)$，因为 $X$ 从未出现在任何人的数据里；需要专门算法（如 `smcfcs` 的复制测量功能，或自写 MCMC）。
3. **外部信息**：真值只出现在另一项研究里。可以把外部研究的后验分布「搬运」过来，但外部数据不进入实质模型的分析；这会产生**不相容性**（uncongeniality），Reiter (2008) 证明直接用 Rubin 规则会高估方差，需要嵌套两阶段算法与修正方差。

---

## 11.2 验证数据下的多重填补

### 11.2.1 分解与三个模型

设实质模型（substantive model）为 $f(Y\mid X,Z)$，**不含 $W$**。填补需要 $f(X\mid W,Y,Z)$。一个自然的分解是

$$
f(X\mid W,Y,Z)\;\propto\;f(Y,W,X,Z)\;\propto\;f(Y\mid W,X,Z)\,f(W\mid X,Z)\,f(X\mid Z). \tag{11.1}
$$

三个因子分别是：

- $f(Y\mid W,X,Z)$：**扩展的结局模型**。它比实质模型多了一个 $W$，用来容纳「$W$ 在给定 $X,Z$ 后仍与 $Y$ 有关」的可能性。
- $f(W\mid X,Z)$：**测量模型**。描述误差测量如何产生。
- $f(X\mid Z)$：**真实协变量模型**。

为什么不需要为 $Z$ 建模？因为 (11.1) 是条件在 $W,Y,Z$ 上对 $X$ 的分布；$Z$ 完全观测，它的边际分布不进入条件分布。这是一个常见的困惑点：$Z$ 出现在三个因子的右端作为条件变量，但不需要 $f(Z)$。

对连续 $Y$，假设

$$
Y=\alpha_0+\alpha_X X+\alpha_Z Z+\alpha_W W+\varepsilon_Y,\qquad
\varepsilon_Y\sim N(0,\sigma_Y^2),\ \varepsilon_Y\perp\!\!\!\perp(X,Z,W). \tag{11.2}
$$

**非差异误差假定**（non-differential error）是说 $Y\perp\!\!\!\perp W\mid X,Z$，在本模型中等价于 $\alpha_W=0$。直观上：测量误差只是随机噪声，与结局无关；知道 $W$ 不会在 $X,Z$ 之外提供关于 $Y$ 的信息。若 $\alpha_W\neq0$，误差是**差异的**（differential）：例如病情重的人血压测得更不准，此时 $W$ 本身携带结局信息。

无论 $\alpha_W$ 是否为 0，实质模型都只含 $X,Z$，不含 $W$。这是本章与第 6 章「协变量缺失」最像的地方：$W$ 是辅助变量，不是实质模型的自变量。

### 11.2.2 连续 $X$：正态测量误差

对测量模型，先考虑非经典形式

$$
W=\delta_0+\delta_X X+\delta_Z Z+\varepsilon_W,\qquad
\varepsilon_W\sim N(0,\sigma_W^2),\ \varepsilon_W\perp\!\!\!\perp(X,Z). \tag{11.3}
$$

它允许系统偏倚（$\delta_0\neq0$）、尺度偏差（$\delta_X\neq1$），也允许 $Z$ 在给定 $X$ 后影响 $W$。真实协变量模型设为

$$
X=\gamma_0+\gamma_Z Z+\varepsilon_X,\qquad
\varepsilon_X\sim N(0,\sigma_X^2),\ \varepsilon_X\perp\!\!\!\perp Z. \tag{11.4}
$$

在 (11.2)–(11.4) 下，$(Y,W,X)$ 在给定 $Z$ 后是三元正态，每个变量的均值都是 $Z$ 的线性函数。由多元正态的条件分布性质，$f(X\mid W,Y,Z)$ 也是正态，均值是 $W,Y,Z$ 的线性函数，方差为常数。于是**标准正态回归 MI 软件可以直接用来填补 $X$**：在验证子样本上拟合 `X ~ W + Y + Z`，抽参数、抽缺失值。

同样由三元正态可知 $f(Y\mid X,Z)$ 是正态线性模型——这与实质模型相符，所以填补模型是**相容的**（compatible）。这是本章反复出现的论证模式：先假设一个联合模型，再验证它诱导的条件分布恰好是软件能拟合的形式，最后检查实质模型是否是联合模型的边际。

注意 (11.3) 中的 $\delta_X$ 不必等于 1。经典误差是它的特例 $\delta_0=0,\delta_X=1,\delta_Z=0$。**经典误差是一个更强的假定**，因为它声称 $W$ 是 $X$ 的无偏测量；非经典模型只要求线性关系。后文 11.2.4 会说明：经典误差的额外约束在验证数据下很难被标准软件利用。

### 11.2.3 二元 $X$：误分类

设 $X$ 是二元真实暴露，$W$ 是误分类版本。把 (11.3)–(11.4) 换成

$$
P(W=1\mid X,Z)=\delta_0+\delta_X X, \tag{11.5}
$$

$$
\operatorname{logit}P(X=1\mid Z)=\gamma_0+\gamma_Z Z. \tag{11.6}
$$

(11.5) 是**线性概率模型**：它假设 $Z$ 在给定 $X$ 后不影响 $W$，且误分类概率随 $X$ 线性变化。这里不写成 logistic，是为了后面推导的代数简洁；代价是 $\delta_0+\delta_X$ 必须落在 $[0,1]$，否则不是合法概率。教学补充会说明：若改用 logistic 测量模型，结论不变，而且自动满足概率有界。

由 (11.1)，可以证明（练习 11.1）$P(X=1\mid W,Y,Z)$ 是**含 $W,Y,Z$ 主效应的 logistic 回归**。推导的核心是后验几率分解：

$$
\frac{P(X=1\mid W,Y,Z)}{P(X=0\mid W,Y,Z)}
=\underbrace{\frac{f(Y\mid W,X=1,Z)}{f(Y\mid W,X=0,Z)}}_{\text{正态均值差}\Rightarrow\ \text{线性于 }Y,W,Z}
\times
\underbrace{\frac{P(W\mid X=1,Z)}{P(W\mid X=0,Z)}}_{\text{二元}\Rightarrow\ \text{常数}}
\times
\underbrace{\frac{P(X=1\mid Z)}{P(X=0\mid Z)}}_{\text{logistic}\Rightarrow\ \text{线性于 }Z}.
$$

三个因子取对数后都是 $W,Y,Z$ 的线性函数，所以后验 logit 是线性的。于是标准 logistic 回归 MI 软件可以填补二元 $X$，填补模型为 `X ~ W + Y + Z`。

一个微妙之处：当 $W,X$ 都是二元、$f(Y\mid W,X,Z)$ 是 (11.2) 的线性模型时，$f(Y\mid X,Z)$ **一般不再是同方差正态**，除非 $\alpha_W=0$。但 $E(Y\mid X,Z)$ 仍然是 $X,Z$ 的线性函数（练习 11.2），所以 MI 对实质模型系数的估计仍可能相合；代价是**组内方差**需要用稳健三明治估计，否则 Rubin 规则的组内方差项不准。实践上，若用 `mice` 填补二元 $X$、再用 `lm` 分析，建议对每个填补数据集用稳健标准误（如 `sandwich::vcovHC`），或者直接使用 SMC-FCS。

### 示例 11.1　验证数据下的误分类：Cole 等 (2006)

Cole 等 (2006) 用模拟研究评估上述方法，结局是**删失生存时间**。设定：

- 真实二元暴露 $X\sim\mathrm{Bernoulli}(0.4)$。
- 事件时间服从 Weibull 分布，形状参数 2，暴露的风险比为 2.25。
- 删失时间服从 Weibull 形状 2、尺度 $\exp(-1.85)$，结果约 80% 的事件时间被删失。
- 每个模拟数据集 $n=600$；真实 $X$ 在 15% 或 25% 的个体中被观测，所有人都有误分类版本 $W$。
- 实质模型是 Cox 比例风险模型，协变量为 $X$。

填补模型为

$$
\operatorname{logit}\Pr(X=1)=\beta_0+\beta_1 W+\beta_2 D+\beta_3\log(T), \tag{11.7}
$$

其中 $T$ 是事件或删失时间，$D$ 是事件指示。比较五种方法：

- (a) 直接用 $W$ 代替 $X$；
- (b) 只用 $X$ 被观测的子集；
- (c) 按 (11.7) 做 MI；
- (d) 回归校准（regression calibration）：把 (a) 的估计除以「$X$ 对 $W$ 的线性回归系数」（Spiegelman 等，2000）；
- (e) 用完整的真实 $X$（模拟中已知，作为基准）。

灵敏度与特异度取 0.7 或 0.9，验证子样本取 15% 或 25%，共 8 种情景。结果：

- (a) 在所有情景下都有严重偏倚，覆盖率很差；
- (e) 无偏，功效最高，覆盖率接近 95%；
- (b)–(d) 偏倚都较小；
- 8 种情景中有 6 种，回归校准 (d) 的功效略高于 MI (c)，且明显高于 (b)；
- 剩下 2 种（灵敏度 = 特异度 = 0.7，验证比例 15% 与 25%）中，MI 的功效高于 (b)，(b) 又高于 (d)；
- 覆盖率 (b) 接近名义 95%，(c) 与 (d) 略高，且 MI 有高于回归校准的迹象。

作者的解释：MI 本应更好，因为它使用了 $X$ 已知时的真值；但 Cole 等的 MI **没有利用非差异误差假定**，而且 (11.7) 在生成机制下是**误设的**。按第 7 讲与 White、Royston (2009)，生存结局的填补模型应包含基线累积风险 $H_0(t)$，而不是 $\log(T)$。本例 Weibull 形状参数为 2，$H_0(t)\propto t^2$，所以用 $T^2$ 作为协变量更合适。例 11.2 会重跑这个比较。

### 示例 11.2　重访 Cole 等 (2006)：填补模型形式与 SMC-FCS

例 11.2 在 Cole 等的模拟上增加两种方法：

- FCS 用 $\log(T)$ 作填补协变量（原做法）；
- FCS 用 $T^2$ 作填补协变量（按 White–Royston）；
- SMC-FCS：把 $W$ 放进 $X$ 的协变量模型、但不放进实质模型 $Y\mid X$，从而利用非差异误差假定。

$K=40$ 次填补。表 11.1 给出偏倚与经验标准误（2000 次重复；真实 log 风险比 $\log(2.25)=0.811$）。

**表 11.1　误分类二元暴露的模拟结果（原书表 11.1，印刷第 301 页）**

| 灵敏度, 特异度 | 验证比例 | 回归校准 | FCS log(T) | FCS $T^2$ | SMC-FCS |
|---|---:|---:|---:|---:|---:|
| **偏倚** | | | | | |
| 0.7, 0.7 | 15% | 0.034 | −0.001 | 0.009 | 0.009 |
| 0.7, 0.7 | 25% | 0.023 | −0.018 | −0.002 | −0.002 |
| 0.7, 0.9 | 15% | −0.021 | −0.003 | 0.003 | 0.003 |
| 0.7, 0.9 | 25% | −0.013 | −0.011 | 0.000 | 0.002 |
| 0.9, 0.7 | 15% | 0.055 | 0.002 | 0.009 | 0.010 |
| 0.9, 0.7 | 25% | 0.036 | −0.015 | −0.002 | 0.007 |
| 0.9, 0.9 | 15% | 0.003 | −0.001 | 0.004 | 0.005 |
| 0.9, 0.9 | 25% | 0.007 | −0.005 | 0.002 | 0.007 |
| **经验标准误** | | | | | |
| 0.7, 0.7 | 15% | 0.470 | 0.193 | 0.196 | 0.195 |
| 0.7, 0.7 | 25% | 0.469 | 0.206 | 0.210 | 0.210 |
| 0.7, 0.9 | 15% | 0.282 | 0.189 | 0.191 | 0.190 |
| 0.7, 0.9 | 25% | 0.288 | 0.200 | 0.204 | 0.204 |
| 0.9, 0.7 | 15% | 0.321 | 0.189 | 0.191 | 0.191 |
| 0.9, 0.7 | 25% | 0.326 | 0.201 | 0.204 | 0.203 |
| 0.9, 0.9 | 15% | 0.226 | 0.188 | 0.189 | 0.188 |
| 0.9, 0.9 | 25% | 0.235 | 0.196 | 0.198 | 0.197 |

说明：偏倚的 Monte Carlo 标准误 = 经验标准误 $/\sqrt{2000}$，约为 0.004–0.011。

读数：

1. **回归校准有可察觉的偏倚**（最大 0.055），而三种 MI 的偏倚都在 Monte Carlo 误差内。这与例 11.1 的方向一致：MI 更稳健。
2. 用 $\log(T)$ 的 FCS 本应因模型误设而有偏，实际偏倚却很小。作者的解释是：$W$ 对 $X$ 的预测太好，结局变量以何种函数形式进入填补模型并不关键。这是一个**经验性的安慰**，不是理论保证；若 $W$ 与 $X$ 的关联较弱，错误函数形式可能造成明显偏倚。
3. 三种 MI 的经验标准误**几乎相同**，SMC-FCS 并没有因为利用非差异假定而更有效。作者同样归因于 $W$ 是很好的代理变量：额外的约束在信息已经充足时收益有限。
4. 与回归校准相比，MI 的经验标准误在所有情景下都更小；灵敏度与特异度越低，优势越大。原因是 MI 在 $X$ 已知时使用了真值，而回归校准没有。

### 11.2.4 利用非差异假定：SMC-FCS

若愿意假定误差非差异，就应当在填补中利用它，以提高效率。在 (11.2)–(11.4) 的联合模型里，非差异假定就是 $\alpha_W=0$。这个约束会在 $f(X\mid W,Y,Z)$ 的参数之间产生限制；标准 MI 软件把 $X$ 对 $W,Y,Z$ 的回归系数当作自由参数，无法施加这个限制。

**SMC-FCS**（第 6 讲）可以：把 $W$ 放进 $X$ 的协变量模型，但不放进 $Y$ 的实质模型。这样填补分布由实质模型与协变量模型共同决定，非差异约束被自动尊重。R 的 `smcfcs` 与 Stata 的实现支持这种写法（练习 11.3）。本机没有安装 `smcfcs`，本讲的 R 复算用 base R 演示了「含 $W$ 的填补模型」与「不含 $Y$ 的填补模型」的差别，但没有实现完整的 SMC-FCS。

若进一步假定**经典误差** $\delta_0=0,\delta_X=1,\delta_Z=0$，约束更强。作者指出：在写作时，无论是标准 MI 软件还是 SMC-FCS 实现，都还不能在验证数据下利用这些约束。这是一个开放的方法学缺口，不是软件配置问题。

### 11.2.5 非线性结局模型

前面的推导假设 $Y$ 连续、$f(Y\mid W,X,Z)$ 是正态线性模型。若实质模型是非线性的（logistic、Cox、含交互或样条），直接指定的 $f(X\mid W,Y,Z)$ 一般**不再与实质模型相容**——这正是第 6 章的主题。

例外仍然存在。例如 $Y$ 二元，且 $(X,Z)\mid Y$ 联合正态，则 $Y\mid X,Z$ 是 logistic（Freedman 等，2004）。若再假定 $W\mid X,Z$ 是 (11.3) 的正态模型、误差非差异，则仍可用正态回归填补 $X$。这个结论的实用价值有限：它要求 $(X,Z)\mid Y$ 正态，而实际数据很少满足；但它说明了「相容性」是可以按模型逐例验证的，不是一条绝对的禁令。

更一般的建议是：**在验证数据下优先使用 SMC-FCS**。理由是它按设计保证填补分布与实质模型相容，并且可以选择性地利用非差异假定；它还能容纳 $Y$ 与 $X$ 之间的交互、非线性效应。经典测量误差会让非线性关系「看起来更线性」（Keogh 等，2012）：若真实关系是 U 形，误差会把两端拉向中间，掩盖非线性。SMC-FCS 可以在填补 $X$ 时保留非线性效应（Gray，2018），从而避免这种掩盖。

**软件现实**（写作时）：

- 验证数据 + 连续 $X$ + 线性结局：`mice` 的 `norm` 方法即可。
- 验证数据 + 二元 $X$：`mice` 的 `logreg` 方法即可，但组内方差要用稳健估计。
- 验证数据 + 生存/非线性结局：`smcfcs`（R/Stata）是主要实现；`mice` 的 `2l.norm` 不适用。
- 复制数据：`smcfcs` 支持正态经典误差下的复制测量；其他实现很少。
- 外部信息：没有现成的一键实现，需要按 11.4 自写嵌套循环。

---

## 11.3 复制数据下的多重填补

### 11.3.1 连续 $X$：用重复测量识别误差方差

复制数据的设计是：$X$ 对**所有**个体都不可见；每个人有一个误差测量 $W_1$，一个子样本另有第二次误差测量 $W_2$。最简单且最常用的测量模型是**正态经典误差**：

$$
W_{i1}=X_i+U_{i1},\qquad W_{i2}=X_i+U_{i2},
$$

其中 $U_{i1},U_{i2}$ 是均值为 0 的正态，彼此独立，且与 $X_i,Z_i$ 独立。于是

$$
\mathrm{Var}(W_1-W_2)
=\mathrm{Var}\big((X+U_1)-(X+U_2)\big)
=\mathrm{Var}(U_1-U_2)
=2\sigma_U^2.
$$

（原书在这一步把中间式写成 $\mathrm{Var}(U_1+U_2)$，符号应为 $U_1-U_2$；结果 $2\sigma_U^2$ 不变。见「原书问题记录」第 2 条。）

**这就是可识别性的来源**：虽然没有人有 $X$，但重复测量的差只含两次误差，不含 $X$；差值方差的一半就是误差方差。若没有复制测量，$W$ 的方差只能分解成 $\sigma_X^2+\sigma_U^2$，两个参数一个方程，不可识别。这是测量误差文献中的基本事实，也是「重复测量为什么值钱」的统计解释。

对复制子样本中的个体，需要从 $f(X\mid W_1,W_2,Y,Z)$ 填补；对其余个体，从 $f(X\mid W_1,Y,Z)$ 填补。若采用 (11.2) 的正态结局模型（非差异，$\alpha_W=0$）与 (11.4) 的真实协变量模型，则由多元正态性质，两个条件分布都是正态线性模型。但 $X$ 从未被观测，**无法直接拟合**这两个模型。

突破口是**边缘化**：把 $X$ 积掉，得到 $(W_1,W_2)\mid(Y,Z)$ 的联合模型。在经典误差与非差异假定下，这个联合模型是**带随机截距的线性混合模型**（Bartlett 等，2009）：

$$
W_{ij}=\beta_0+\beta_Y Y_i+\beta_Z Z_i+b_i+\varepsilon_{ij},\qquad
b_i\sim N(0,\sigma_b^2),\ \varepsilon_{ij}\sim N(0,\sigma_U^2), \tag{11.8}
$$

其中 $j=1,2$ 表示重复测量，$b_i$ 是**个体随机截距**，代表真实 $X_i$ 在给定 $Y,Z$ 后的剩余变异。这里 $\sigma_b^2=\mathrm{Var}(X\mid Y,Z)$，$\sigma_U^2$ 是测量误差方差。

为什么是这个模型？把 $X_i=\beta_0+\beta_Y Y_i+\beta_Z Z_i+b_i$ 代入 $W_{ij}=X_i+U_{ij}$，立刻得到 (11.8)。反过来，若 (11.8) 成立，则 $b_i$ 就是 $X_i$ 减去其在 $Y,Z$ 上的线性投影。**填补 $X$ 等价于估计随机截距 $b_i$ 并加上固定效应部分。**

用贝叶斯方法拟合 (11.8)：从后验抽 $(\beta,\sigma_b^2,\sigma_U^2)$，再对每个个体从 $b_i\mid W_i,Y_i,Z_i$ 的条件后验抽 $b_i^*$，最后令

$$
X_i^*=\beta_0+\beta_Y Y_i+\beta_Z Z_i+b_i^*.
$$

对只有一次测量的个体，$b_i\mid W_{i1}$ 的后验均值为

$$
E[b_i\mid W_{i1}]=\frac{\sigma_b^2}{\sigma_b^2+\sigma_U^2}(W_{i1}-\mu_i),
\qquad
\mathrm{Var}(b_i\mid W_{i1})=\frac{\sigma_b^2\sigma_U^2}{\sigma_b^2+\sigma_U^2},
$$

其中有 $\mu_i=\beta_0+\beta_Y Y_i+\beta_Z Z_i$。对两次测量的个体，把 $W_{i1}$ 换成 $\bar W_i=(W_{i1}+W_{i2})/2$，把 $\sigma_U^2$ 换成 $\sigma_U^2/2$：

$$
E[b_i\mid W_{i1},W_{i2}]=\frac{\sigma_b^2}{\sigma_b^2+\sigma_U^2/2}(\bar W_i-\mu_i),
\qquad
\mathrm{Var}(b_i\mid W_{i1},W_{i2})=\frac{\sigma_b^2(\sigma_U^2/2)}{\sigma_b^2+\sigma_U^2/2}.
$$

这两组公式就是本讲 R 复算第 3 节使用的填补分布。它们与第 9 讲的「从随机效应条件分布抽样」是同一件事。

若 $Y$ 是二元，只要假定 $f(X\mid Y,Z)$ 是正态，同样的混合模型方法仍可用（Bartlett 等，2009）。这是因为填补分布只需要 $X\mid Y,Z$ 的正态性，不需要 $Y\mid X,Z$ 的正态性。但若实质模型含 $X$ 的非线性函数或交互，直接指定的填补模型可能与实质模型不相容；这又回到 SMC-FCS 的动机。**然而**，大多数 SMC-FCS 实现不支持「$X$ 完全缺失但有复制测量」的数据结构；`smcfcs` 是少数例外，且只支持正态经典误差。

### 示例 11.3　NHANES III：协变量测量误差 + 协变量缺失

Bartlett 与 Keogh (2018) 分析美国第三次国家健康与营养调查（NHANES III）。调查在 1988–1994 年进行，共 33,994 人（年龄 ≥ 2 个月）。分析限制在调查时年龄 ≥ 60 岁者，共 6,526 人；结局是心血管疾病（CVD）死亡，随访至 2011 年。

实质模型是**死因别风险**的 Cox 模型：

$$
h_i(t)=h_0(t)\exp\big(\beta_1\mathrm{sbp}_i+\beta_2\mathrm{male}_i+\beta_3\mathrm{age}_i
+\beta_4\mathrm{smoker}_i+\beta_5\mathrm{diabetes}_i\big).
$$

收缩压 $\mathrm{sbp}_i$ 是真实值，观测到的是第一次测量 $\mathrm{sbp}_{i1}$，假定它服从正态经典误差。约 5% 的子样本参加了第二次检查，平均在第一次检查后 17.5 天再次测量 $\mathrm{sbp}_{i2}$；假定第二次测量是独立的误差测量。

**表 11.2　NHANES III 基线变量分布与缺失（原书表 11.2，印刷第 303 页）**

| 变量 | 均值 (SD) 或人数 (%) | 缺失人数 (%) |
|---|---:|---:|
| SBP$_1$（mmHg） | 142.0 (24.1) | 1488 (22.8%) |
| SBP$_2$（mmHg） | 137.4 (21.1) | 6125 (93.9%) |
| 男性 | 3076 (47.1%) | 0 (0%) |
| 年龄（岁） | 72.9 (8.4) | 0 (0%) |
| 吸烟 | 981 (28.5%) | 3088 (47.3%) |
| 糖尿病 | 1019 (15.6%) | 7 (0.1%) |

结局：在 6,526 人中，1,472 人（22.6%）死于 CVD，931 人（14.3%）死于癌症，2,714 人（41.6%）死于其他原因。

分析比较四种方法：

- (a) **完整记录 + 天真 Cox**：用 $\mathrm{sbp}_{i1}$ 代替真实 $\mathrm{sbp}_i$，忽略测量误差；
- (b) **完整记录 + 回归校准**：对重复测量拟合线性混合模型（固定效应为实质模型协变量，随机个体截距），用条件均值代替真实 $\mathrm{sbp}_i$，再做 Cox；置信区间用 10,000 次百分位 bootstrap；
- (c) **SMC-FCS（生存）**：用 logistic 模型填补 $\mathrm{smoker}$ 与 $\mathrm{diabetes}$，用正态经典误差模型处理 $\mathrm{sbp}$，填补与 CVD 死因别风险的 Cox 模型相容，其他死因当作删失；`smcfcs` 生成 $K=100$ 次填补，每次 100 次迭代；
- (d) **SMC-FCS（竞争风险）**：与 (c) 相同，但填补同时与三个死因别风险模型（CVD、癌症、其他）相容，三个模型进入相同协变量。

**表 11.3　NHANES III 的 log 风险比估计与 95% 置信区间（原书表 11.3，印刷第 305 页）**

| 协变量 | CRA 天真 | CRA 回归校准 | SMC-FCS 生存 | SMC-FCS 竞争风险 |
|---|---:|---:|---:|---:|
| SBP$^a$ | 0.088 (0.016, 0.159) | 0.118 (0.014, 0.222) | 0.138 (0.062, 0.214) | 0.126 (0.053, 0.198) |
| 男性 | 0.49 (0.31, 0.68) | 0.5 (0.32, 0.69) | 0.47 (0.37, 0.58) | 0.47 (0.37, 0.57) |
| 年龄$^b$ | 0.92 (0.8, 1.04) | 0.91 (0.79, 1.03) | 1.04 (0.97, 1.12) | 1.05 (0.98, 1.13) |
| 吸烟 | 0.28 (0.08, 0.47) | 0.28 (0.08, 0.47) | 0.26 (0.09, 0.44) | 0.3 (0.14, 0.45) |
| 糖尿病 | 0.52 (0.3, 0.74) | 0.52 (0.29, 0.74) | 0.7 (0.56, 0.83) | 0.7 (0.57, 0.83) |

$^a$ 每 20 mmHg；$^b$ 每 10 岁。

读数：

1. 从 (a) 到 (b)，SBP 的 log 风险比从 0.088 升到 0.118，方向符合衰减校正：天真分析低估了效应。完整记录分析只用 $n=2667$。
2. 两个 SMC-FCS 分析使用全部 $n=6526$，置信区间如预期更窄。
3. 从回归校准到 SMC-FCS，年龄与糖尿病的系数有实质变化（年龄 0.91→1.04/1.05；糖尿病 0.52→0.70）。这说明**测量误差校正与缺失数据填补会同时改变多个系数**，不能只盯暴露变量。
4. SMC-FCS 生存与竞争风险的估计大多接近；SBP 的系数在竞争风险下略小（0.138→0.126），吸烟略大（0.26→0.30）。作者解释：吸烟（而非 SBP）与癌症死因别风险相关；吸烟与 SBP 都与其他死因相关。因此，若被填补的协变量与**其他死因**的风险有关，只对 CVD 风险建模是不够的——Bartlett 与 Taylor (2016) 证明，此时必须同时为其他死因别风险建模并相容地填补。

### 11.3.2 不当先验的危险

复制数据下的 MI 依赖 MCMC 拟合混合模型。许多 MI 实现默认使用**不当均匀先验**（improper flat prior），例如对均值用常数先验。作者提醒：

- 不当先验**不保证**后验是正常分布（proper posterior）。在复制数据的测量误差模型里，对条件模型方差使用默认不当先验可能导致后验不存在（Gustafson，2003）。
- 更隐蔽的是：基于不当先验的 MCMC 采样器**可能照常运行**，看起来收敛，但实际上它在目标一个不存在的后验（Hobert 与 Casella，1996）。诊断图不会告诉你这件事。
- `smcfcs` 的实现遵循 Gustafson (2003) 的建议，对测量误差方差 $\sigma_U^2$ 与 $X\mid Z$ 的条件方差使用**模糊但正常**（vague proper）的逆伽马先验。这不是「保守」，而是保证后验存在。

这条教训对自写算法尤其重要：不要因为「平的先验看起来更客观」就默认使用它；在方差成分模型里，先验的正常性是后验存在性的前提。

### 11.3.3 二元 $X$ 的复制数据：不可识别

若 $X$ 二元、$W_1,W_2$ 是两次误分类，并假定：

- 给定 $X$ 后 $W_1,W_2$ 条件独立；
- 两次误分类概率相同：$P(W_1=1\mid X=1)=P(W_2=1\mid X=1)$，$P(W_1=0\mid X=0)=P(W_2=0\mid X=0)$；

那么即使有这两个强假定，**误分类概率仍不可识别**（练习 11.4）。直观地说，$W_1+W_2$ 的分布只有两个自由参数（取 0、1、2 的概率之和为 1），而要估的参数有 $P(X=1)$、灵敏度、特异度三个，两个方程解不出三个未知数。

这不是技术限制，而是信息不足。要识别，必须再加假定或加数据。例如 Hui 与 Walter (1980) 在病例对照研究（$Y$ 二元）中证明：若允许 $W_1,W_2$ 有不同的误分类概率，似然推断可行。实际中 $W_1,W_2$ 常由不同方法获得，误分类机制不同，所以「概率不同」比「概率相同」更可信。贝叶斯推断与 MI 在原则上也可行，但据作者所知，尚无针对该设置的 MI 实现；主要障碍仍是 $X$ 完全缺失，标准 MI 软件无法直接使用。

---

## 11.4 外部信息：Reiter 的嵌套两阶段填补

### 11.4.1 问题设定

设外部研究收集了 $D_{\text{ext}}=\{(Y_i,X_i,W_i),i=1,\dots,n_{\text{ext}}\}$，并发表了 $f(X\mid W,Y)$ 中参数 $\theta$ 的估计，但没有公开个体数据。内部研究只有 $D_{\text{int}}=\{(Y_i,W_i),i=1,\dots,n_{\text{int}}\}$，没有 $X$。若愿意假定「外部研究的条件分布可以搬运到内部研究」，一个自然的做法是：

1. 从外部估计构造 $\theta$ 的近似后验，例如 $\theta\sim N(\hat\theta,\hat V)$；
2. 抽 $\theta_k$，从 $f(X\mid W_i,Y_i,\theta_k)$ 填补内部数据的 $X$；
3. 对每个填补数据集拟合实质模型，用 Rubin 规则合并。

**Reiter (2008) 证明这个做法给出的方差估计有向上偏倚。** 原因是**不相容性**（uncongeniality）：填补模型假定 $f(X\mid W,Y)$ 在两项研究中相同，而实质模型只拟合内部数据，相当于允许两项研究有不同的参数。填补模型比实质模型**更强**；按 Xie 与 Meng (2017) 的结果（第 2 讲），当填补模型比实质模型更强时，Rubin 方差会高估。直观地说，外部参数的不确定性被重复计入了：它既影响填补值，又被当成「额外的缺失信息」，而实质分析并不需要为外部研究的抽样变异买单。

### 11.4.2 嵌套两阶段算法

Reiter 的修正分两层：

**第一阶段**：对 $k=1,\dots,K_1$，从外部后验抽
$$
\theta^{(k)}\sim f(\theta\mid D_{\text{ext}}).
$$

**第二阶段**：对每个 $k$，生成 $K_2$ 次填补：
$$
X_{il}^{(k)}\sim f(X_i\mid W_i,Y_i,\theta^{(k)}),\qquad l=1,\dots,K_2.
$$

于是得到 $K_1K_2$ 个**嵌套**的填补数据集。记 $\hat\beta_{kl}$ 为第 $(k,l)$ 个填补数据集的点估计，$\hat V_{kl}$ 为其方差估计。定义

$$
\bar\beta_k=\frac{1}{K_2}\sum_{l=1}^{K_2}\hat\beta_{kl},
\qquad
\hat\beta_{K_1K_2}=\frac{1}{K_1}\sum_{k=1}^{K_1}\bar\beta_k
=\frac{1}{K_1K_2}\sum_{k=1}^{K_1}\sum_{l=1}^{K_2}\hat\beta_{kl}.
$$

方差估计为

$$
\widehat{\mathrm{Var}}(\hat\beta_{K_1K_2})
=\bar W-B_{K_2}+\left(1+\frac{1}{K_1}\right)B_{K_1}-\frac{B_{K_2}}{K_2}, \tag{11.9}
$$

其中

$$
B_{K_2}=\frac{1}{K_1}\sum_{k=1}^{K_1}\frac{1}{K_2-1}\sum_{l=1}^{K_2}(\hat\beta_{kl}-\bar\beta_k)^2,
$$

$$
B_{K_1}=\frac{1}{K_1-1}\sum_{k=1}^{K_1}(\bar\beta_k-\hat\beta_{K_1K_2})^2,
\qquad
\bar W=\frac{1}{K_1K_2}\sum_{k=1}^{K_1}\sum_{l=1}^{K_2}\hat V_{kl}.
$$

三个成分的含义：

- $\bar W$：组内（within-imputation）方差，和普通 Rubin 规则一样。
- $B_{K_2}$：**同一组 $\theta^{(k)}$ 内**、不同填补之间的方差。它度量的是「给定外部参数后，填补噪声有多大」。这一项在 (11.9) 中被**减去**，因为普通 Rubin 把它当成了缺失信息，但在外部信息设定下它不是。
- $B_{K_1}$：**不同 $\theta^{(k)}$ 之间**的方差，度量外部参数的不确定性。它乘以 $(1+1/K_1)$，与 Rubin 规则中 $(1+1/K)$ 的角色类似。

**该估计量可能为负。** 当 $B_{K_2}$ 很大而 $B_{K_1}$ 很小时（例如外部数据很大、内部数据很小），$\bar W-B_{K_2}$ 可能把总和拉到 0 以下。Reiter 建议此时改用

$$
\left(1+\frac{1}{K_1}\right)B_{K_1}.
$$

置信区间与检验的自由度计算见 Reiter (2008)，本讲不展开；要点是自由度不再等于普通 Rubin 的 $(K-1)$ 公式，需要按两层结构计算。

### 11.4.3 一个直觉检验

把 $K_1K_2$ 个嵌套填补**误当成互相独立**，用普通 Rubin 规则：

$$
T_{\text{Rubin}}=\bar W+\left(1+\frac{1}{K_1K_2}\right)B_{\text{all}},
\qquad
B_{\text{all}}=\mathrm{Var}\{\hat\beta_{kl}:k=1,\dots,K_1;l=1,\dots,K_2\}.
$$

由于 $B_{\text{all}}$ 约等于 $B_{K_1}+B_{K_2}$，(11.9) 与 $T_{\text{Rubin}}$ 的差约为

$$
\left(1+\frac{1}{K_1K_2}\right)(B_{K_1}+B_{K_2})
-\left[\left(1+\frac{1}{K_1}\right)B_{K_1}-\left(1+\frac{1}{K_2}\right)B_{K_2}\right]
=\frac{1}{K_1}B_{K_1}+\left(2+\frac{1}{K_2}+\frac{1}{K_1K_2}\right)B_{K_2}.
$$

只要 $B_{K_2}>0$，Rubin 方差就更大；$K_1$ 越小、$B_{K_1}$ 越大，差距越明显。本讲 R 复算第 4 节（$K_1=10,K_2=5$，1000 次重复）得到经验方差 0.00800，Reiter 估计 0.00814（比值 1.02），普通 Rubin 0.01192（比值 1.49）。**高估约五成**，与上面的代数一致。

### 11.4.4 更广的用途

Reiter 的方法不限于测量误差。它的本质是：**在一个数据集中填补一个从未记录过的变量，而另一个数据集有该变量与一组共同变量**。例如：

- 内部研究没有记录某个生物标志物，外部研究有；两项研究共享年龄、性别、其他标志物。
- 内部研究没有某段随访期的暴露，外部研究有。
- 试验与观察性研究之间搬运某个未测协变量。

适用性的关键是一个**不可检验的假定**：外部研究的 $f(X\mid W,Y)$ 可以搬运到内部研究。若两项研究的人群、测量方法、变量定义不同，这个假定就值得怀疑。作者提醒：外部数据不进入实质模型的分析，所以它**不能**用来检验这个假定；只能靠设计知识。

---

## 11.5 讨论

作者对本章方法的总体评价是：MI 是处理协变量测量误差与误分类的有吸引力的方案，尤其在「常规缺失 + 测量误差」同时存在时（如例 11.3）。由于 MI 与似然方法的关系，如果实现能够利用分析者愿意做的假定（例如非差异误差），MI 分析有望达到有效。

但有若干实践问题：

1. **缺失信息比例高**。复制数据下 $X$ 对所有人都缺失，FMI 必然高。这意味着需要**更多填补**才能把 Monte Carlo 误差降到可接受水平（见第 14 讲的 §14.6），而不是默认的 $K=5$ 或 $K=20$；也意味着若用 MCMC 拟合填补模型，**收敛更慢**，需要更多迭代（Bartlett，2019）。
2. **Rubin 规则的正态基础可能失效**。经典测量误差校正后的估计量，抽样分布常常相当偏斜，尤其当误差模型的估计不精确时。基于正态的 Rubin 区间可能覆盖不足或过于保守。此时**完全贝叶斯**可能更合适：可以得到实质模型参数的完整后验（或后验样本），并用轻度信息先验稳定推断（Bartlett 与 Keogh，2018）。当只有外部误差参数的估计时，贝叶斯方法也更容易把外部信息作为先验纳入。
3. **结局变量的测量误差**常被忽略，但有时可以忽略。若实质模型是线性回归、$Y$ 的误差与 $X,Z$ 独立，则 $Y$ 的误差只是并入残差，不造成系数偏倚（但会增加标准误）。若 $Y$ 的误差是差异的、或模型是非线性的（logistic、Cox），则不能忽略。作者把这一主题指向 Carroll 等 (2006)、Keogh 等 (2020)、Shaw 等 (2020)、Grace 等 (2021)。
4. **本章没有覆盖的主题**：误差与误分类同时出现在多个协变量、误差方差随协变量变化、非正态误差、纵向测量误差、以及误差模型本身的敏感性分析。这些是活跃的研究领域，不是「已解决的问题」。

一个总结性的判断：测量误差的 MI 与缺失数据的 MI 共享同一套算法骨架，但**识别来源不同**。缺失数据靠缺失机制假定（MAR）与观测变量之间的关系；测量误差靠验证数据、复制测量或外部信息。算法可以复用，假定不能复用。

---

## 教学补充

### 表 11.4　三种设计的对照（教学整理，不是原书表格）

| 维度 | 验证数据 | 复制数据 | 外部信息 |
|---|---|---|---|
| 谁观测到 $X$ | 随机子样本 | 没有人 | 另一项研究 |
| 识别来源 | 子样本中的真值 | $\mathrm{Var}(W_1-W_2)=2\sigma_U^2$ | 外部后验 + 可搬运假定 |
| 需要的模型 | $f(X\mid W,Y,Z)$ | $f(W_1,W_2\mid Y,Z)$ 的混合模型 | $f(X\mid W,Y)$ + 外部后验 |
| 标准 MI 软件 | 可用（`mice`） | 一般不可用（`smcfcs` 例外） | 不可直接用；需嵌套算法 |
| 主要假定 | 验证子样本随机；测量模型正确 | 两次误差独立同方差；非差异 | 条件分布可搬运；外部后验近似 |
| 方差合并 | Rubin | Rubin + 混合模型参数不确定性 | Reiter (11.9) |
| 主要风险 | 验证样本太小 → 填补模型不稳 | 后验可能不存在（不当先验） | Rubin 方差高估；不相容 |

### 六个开工前问题

在为一个含测量误差的研究设计 MI 分析前，按顺序回答：

1. **谁是 $X$，谁是 $W$？** 实质模型到底需要哪个变量？若分析目标本身只关心 $W$（例如「用现有检测方法测得的血压」），就不需要校正测量误差；若关心的是真实 $X$，才需要。
2. **$X$ 在谁身上被观测？** 验证子样本、复制子样本、还是外部研究？这决定识别策略，而不是软件选择。
3. **误差是差异的还是非差异的？** 若 $W$ 在给定 $X$ 后仍与 $Y$ 有关（例如病情影响测量精度），非差异假定不成立，标准 MI 的填补模型必须包含 $W$（即 $\alpha_W\neq0$），而实质模型仍不含 $W$。此时不能使用「把 $W$ 从 $Y$ 模型中排除」的 SMC-FCS 技巧来「利用非差异」——因为假定本身不成立。
4. **实质模型是什么形式？** 线性、logistic、Cox、含交互/样条？这决定填补模型是否相容，以及是否需要 SMC-FCS。
5. **$K$ 取多少？** 复制数据与外部信息的 FMI 通常很高；先跑一个小规模试点估计 FMI，再按第 14 讲的公式定 $K$，不要默认 $K=5$。
6. **敏感性分析做什么？** 至少应包括：非差异 vs 差异（$\alpha_W\neq0$）、经典 vs 非经典误差（$\delta_0,\delta_X,\delta_Z$ 的不同取值）、验证比例或复制子样本比例的影响。若这些变动会改变结论，报告必须说明。

### 三个常见误解

- **误解 1：「MI 可以无中生有地校正测量误差。」** 不能。MI 只是在假定下把 $X$ 的不确定性传播到最终推断；若没有人观测到 $X$、也没有复制测量或外部信息，$\sigma_U^2$ 不可识别，任何「校正」都是把假定当数据。
- **误解 2：「把 $W$ 放进填补模型就等于利用了非差异假定。」** 不等于。标准 MI 把 $W$ 的系数当作自由参数，它不施加 $\alpha_W=0$ 的约束；要利用非差异，必须用 SMC-FCS 或显式约束参数。
- **误解 3：「验证数据下的 MI 一定比回归校准好。」** 例 11.1 中有 6/8 情景回归校准功效略高；例 11.2 中 MI 的经验标准误更小，但 SMC-FCS 没有额外收益。方法优劣取决于 $W$ 的信息量、验证比例与填补模型是否正确，不能一概而论。

---

## 交互演示

### 图 11.1　衰减与混杂偏倚：测量误差如何同时改变两个系数

```html
<div class="viz" data-viz id="viz-11-atten">
  <div class="viz-head">
    <p class="viz-title">图 11.1　测量误差下两个回归系数的联合偏倚</p>
    <p class="viz-sub">教学构造。真实模型 Y = 0.5 + 1.0 X + 0.8 Z + e，X = 0.5 Z + 误差，W = X + U，U 的标准差为 σ_U。曲线是「把 W 当 X」时的系数理论值；拖动 σ_U，看暴露系数如何衰减、正确测量的 Z 系数如何被推高。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v11-su">误差标准差 σ_U <output id="v11-su-out">1.00</output></label>
        <input type="range" id="v11-su" min="0" max="2" step="0.05" value="1">
      </div>
    </div>
    <div id="v11-atten-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v11-atten-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>W 的系数（真值 1.0）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Z 的系数（真值 0.8）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v11-atten-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var su = document.getElementById("v11-su");
    var out = document.getElementById("v11-su-out");
    var read = document.getElementById("v11-atten-readout");

    function draw() {
      var s = +su.value;
      out.textContent = s.toFixed(2);
      var c = 0.5, bx = 1.0, bz = 0.8;
      var xs = P.linspace(0, 2, 81);
      var bw = xs.map(function (x) {
        var D = 1 + x * x - c * c;
        return bx * (1 - c * c) / D;
      });
      var bzc = xs.map(function (x) {
        var D = 1 + x * x - c * c;
        return ((bx * c + bz) * (1 + x * x) - (bx + bz * c) * c) / D;
      });
      var Ds = 1 + s * s - c * c;
      var bwS = bx * (1 - c * c) / Ds;
      var bzS = ((bx * c + bz) * (1 + s * s) - (bx + bz * c) * c) / Ds;

      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 18, right: 30, bottom: 50, left: 68 },
        xDomain: [0, 2], yDomain: [0, 1.5],
        xTickValues: [0, 0.5, 1, 1.5, 2],
        yTickValues: [0, 0.5, 1, 1.5],
        xLabel: "误差标准差 σ_U", yLabel: "系数估计（把 W 当 X）"
      });
      chart.setScales().axes();
      chart.hline(1.0, { color: "var(--line-strong)", dash: "5 4", label: "真 β_X = 1.0" });
      chart.hline(0.8, { color: "var(--line-strong)", dash: "2 4", label: "真 β_Z = 0.8" });
      chart.line(xs.map(function (x, i) { return [x, bw[i]]; }),
                 { color: "var(--series-1)", width: 2.4 });
      chart.line(xs.map(function (x, i) { return [x, bzc[i]]; }),
                 { color: "var(--series-2)", width: 2.4 });
      chart.vline(s, { color: "var(--accent)", dash: "3 3" });
      chart.dots([[s, bwS]], { color: "var(--series-1)", r: 4 });
      chart.dots([[s, bzS]], { color: "var(--series-2)", r: 4 });

      read.innerHTML =
        "当前 σ_U = <b>" + s.toFixed(2) + "</b>：W 的系数 <b>" + bwS.toFixed(3) +
        "</b>（真值 1.0），Z 的系数 <b>" + bzS.toFixed(3) + "</b>（真值 0.8）。<br>" +
        "衰减因子 = Var(X|Z)/(Var(X|Z)+σ_U²) = 0.75/(0.75+σ_U²) = <b>" +
        (0.75 / (0.75 + s * s)).toFixed(3) + "</b>。当 σ_U = 0，两个系数都回到真值；" +
        "σ_U 增大时，W 的系数趋于 0，而 Z 的系数被推高——" +
        "因为 W 的噪声与 X 相关，而 X 又与 Z 相关，回归把 X 的一部分效应错误地分配给了 Z。";
    }
    su.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. σ_U = 0 时两个点都落在真值线上；这是「没有测量误差」的基准。
2. σ_U 增大，W 的系数单调衰减到 0；衰减速度由可靠性比决定，不是线性的。
3. Z 的系数**不是不变**：它从 0.8 被推到 1.3（σ_U → ∞）。这提醒我们，测量误差的偏倚会扩散到整个模型，而不只是暴露变量。

### 图 11.2　复制数据为什么能识别误差方差

```html
<div class="viz" data-viz id="viz-11-repl">
  <div class="viz-head">
    <p class="viz-title">图 11.2　重复测量的差只含误差</p>
    <p class="viz-sub">教学构造，仿原书第 11.3.1 节的复制数据设定。每人有真实值 X（绿色虚线）与两次测量 W1、W2（蓝点）；两点之间的差只由两次测量误差决定。拖动 σ_U，看差值如何变化，以及 Var(W1−W2)/2 如何估计 σ_U²。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v11-su2">误差标准差 σ_U <output id="v11-su2-out">0.80</output></label>
        <input type="range" id="v11-su2" min="0.2" max="1.6" step="0.05" value="0.8">
      </div>
    </div>
    <div id="v11-repl-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v11-repl-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>真实 X（虚线）</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>两次测量 W1、W2</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v11-repl-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var su = document.getElementById("v11-su2");
    var out = document.getElementById("v11-su2-out");
    var read = document.getElementById("v11-repl-readout");

    var X = [-1.60, -1.10, -0.80, -0.50, -0.25, 0.00, 0.20, 0.45,
             0.70, 0.95, 1.20, 1.50, -1.35, 0.10, 1.85, -0.95];
    function makeRng(seed) {
      var t = seed >>> 0;
      return function () {
        t = (t * 1664525 + 1013904223) >>> 0;
        return (t + 0.5) / 4294967296;
      };
    }
    var rng = makeRng(20261201);
    var U1 = X.map(function () { return P.qnorm(rng()); });
    var U2 = X.map(function () { return P.qnorm(rng()); });

    function draw() {
      var s = +su.value;
      out.textContent = s.toFixed(2);
      var W1 = X.map(function (x, i) { return x + s * U1[i]; });
      var W2 = X.map(function (x, i) { return x + s * U2[i]; });
      var diffVar = 0;
      for (var i = 0; i < X.length; i++) {
        diffVar += (W1[i] - W2[i]) * (W1[i] - W2[i]);
      }
      diffVar = diffVar / (2 * X.length);
      var rel = 1 / (1 + s * s);

      var ylo = -4.2, yhi = 4.2;
      var chart = new P.Chart(host, {
        height: 360,
        margin: { top: 18, right: 30, bottom: 50, left: 58 },
        xDomain: [0.65, 2.35], yDomain: [ylo, yhi],
        xTickValues: [1, 2], xFormat: function (v) { return v.toFixed(0); },
        yTickValues: [-4, -2, 0, 2, 4],
        xLabel: "测量次数 j", yLabel: "测量值 W"
      });
      chart.setScales().axes();
      chart.hline(0, { color: "var(--line)", dash: "2 3" });
      for (var j = 0; j < X.length; j++) {
        chart.line([[0.80, X[j]], [2.20, X[j]]],
                   { color: "var(--series-3)", width: 1.2, dash: "5 4" });
        chart.line([[1, W1[j]], [2, W2[j]]],
                   { color: "var(--series-1)", width: 1.2 });
        chart.dots([[1, W1[j]]], { color: "var(--series-1)", r: 3.4 });
        chart.dots([[2, W2[j]]], { color: "var(--series-1)", r: 3.4 });
      }

      read.innerHTML =
        "本图 16 人：Var(W1−W2)/2 的样本值 = <b>" + diffVar.toFixed(3) +
        "</b>，真值 σ_U² = <b>" + (s * s).toFixed(3) + "</b>。<br>" +
        "可靠性比 Var(X)/(Var(X)+σ_U²) = <b>" + rel.toFixed(3) + "</b>。" +
        "绿色虚线是每个人的真实 X；蓝色两点是两次误差测量。两次测量的差 W1−W2 " +
        "消掉了 X，只剩 U1−U2，所以差值的方差是 2σ_U²。" +
        "这就是复制数据能在「没有人知道 X」的情况下识别误差方差的全部秘密。" +
        "样本只有 16 人，估计会有明显抽样波动；增大复制子样本会提高精度，但不会消除识别所需的独立性假定。";
    }
    su.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 绿色虚线与蓝色点之间的垂直距离就是测量误差；σ_U 增大，点离虚线更远。
2. 同一人的 W1 与 W2 围绕同一条绿色虚线上下波动，两次波动的**差**与 X 无关。
3. 随 σ_U 增大，Var(W1−W2)/2 跟随 σ_U² 上升；这就是矩估计的直观内容。图上的 16 人样本会有波动，真实研究中复制子样本越大，估计越稳。

### 图 11.3　嵌套填补的方差从哪来

```html
<div class="viz" data-viz id="viz-11-reiter">
  <div class="viz-head">
    <p class="viz-title">图 11.3　K1 组外部参数 × K2 次填补的方差分解</p>
    <p class="viz-sub">原书第 11.4 节嵌套两阶段填补的重新绘制；格子数值为教学构造，参数取自本讲 R 复算第 4 节的量级。每列是一组外部后验参数 θ(k)，每行是组内的一次填补；颜色越深表示该次填补的 β 估计越大。拖动 K1、K2，看 Reiter 方差与普通 Rubin 方差的差距。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v11-k1">外部参数组数 K1 <output id="v11-k1-out">10</output></label>
        <input type="range" id="v11-k1" min="2" max="10" step="1" value="10">
      </div>
      <div class="ctl">
        <label for="v11-k2">每组填补次数 K2 <output id="v11-k2-out">5</output></label>
        <input type="range" id="v11-k2" min="2" max="8" step="1" value="5">
      </div>
    </div>
    <div id="v11-reiter-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v11-reiter-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.85"></span>β 估计较大</span>
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.2"></span>β 估计较小</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v11-reiter-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var k1s = document.getElementById("v11-k1");
    var k2s = document.getElementById("v11-k2");
    var o1 = document.getElementById("v11-k1-out");
    var o2 = document.getElementById("v11-k2-out");
    var read = document.getElementById("v11-reiter-readout");

    function makeRng(seed) {
      var t = seed >>> 0;
      return function () {
        t = (t * 1664525 + 1013904223) >>> 0;
        return (t + 0.5) / 4294967296;
      };
    }
    var rng = makeRng(11);
    var B = [];
    for (var k = 0; k < 10; k++) {
      var row = [];
      var ak = 0.072 * P.qnorm(rng());
      for (var l = 0; l < 8; l++) {
        row.push(0.79 + ak + 0.048 * P.qnorm(rng()));
      }
      B.push(row);
    }
    var Wbar = 0.00516;

    function draw() {
      var K1 = +k1s.value, K2 = +k2s.value;
      o1.textContent = K1; o2.textContent = K2;

      var bkl = [], bbar = [], all = [], lo = Infinity, hi = -Infinity;
      for (var k = 0; k < K1; k++) {
        bkl[k] = B[k].slice(0, K2);
        var m = 0;
        for (var l = 0; l < K2; l++) {
          m += bkl[k][l];
          all.push(bkl[k][l]);
          if (bkl[k][l] < lo) lo = bkl[k][l];
          if (bkl[k][l] > hi) hi = bkl[k][l];
        }
        bbar[k] = m / K2;
      }
      var BK2 = 0;
      for (k = 0; k < K1; k++) {
        var mm = 0;
        for (l = 0; l < K2; l++) mm += bkl[k][l];
        mm = mm / K2;
        var vv = 0;
        for (l = 0; l < K2; l++) vv += (bkl[k][l] - mm) * (bkl[k][l] - mm);
        BK2 += vv / (K2 - 1);
      }
      BK2 = BK2 / K1;
      var gm = 0;
      for (k = 0; k < K1; k++) gm += bbar[k];
      gm = gm / K1;
      var BK1 = 0;
      for (k = 0; k < K1; k++) BK1 += (bbar[k] - gm) * (bbar[k] - gm);
      BK1 = BK1 / (K1 - 1);
      var vall = 0;
      for (var i = 0; i < all.length; i++) vall += (all[i] - gm) * (all[i] - gm);
      vall = vall / (all.length - 1);
      var T_reiter = Wbar - BK2 + (1 + 1 / K1) * BK1 - BK2 / K2;
      var T_rubin = Wbar + (1 + 1 / (K1 * K2)) * vall;

      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 18, right: 30, bottom: 52, left: 66 },
        xDomain: [0, K1], yDomain: [0, K2],
        xTickValues: Array.from({ length: K1 + 1 }, function (_, i) { return i; }),
        yTickValues: Array.from({ length: K2 + 1 }, function (_, i) { return i; }),
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); },
        xLabel: "外部参数抽样 k（共 K1 组）", yLabel: "组内填补 l（共 K2 次）"
      });
      chart.setScales().axes();
      var span = hi - lo;
      if (span < 0.05) span = 0.05;
      for (k = 0; k < K1; k++) {
        for (l = 0; l < K2; l++) {
          var v = bkl[k][l];
          var op = 0.15 + 0.8 * (v - lo) / span;
          chart.rect(k + 0.06, K2 - (l + 0.94), 0.88, 0.88,
                     { color: "var(--series-1)", opacity: op, radius: 2 });
        }
      }

      read.innerHTML =
        "当前 K1 = <b>" + K1 + "</b>，K2 = <b>" + K2 + "</b>：B_K1 = <b>" +
        BK1.toFixed(5) + "</b>（列间方差，外部参数不确定性），B_K2 = <b>" +
        BK2.toFixed(5) + "</b>（列内方差，填补噪声），W̄ 固定为 0.00516。<br>" +
        "Reiter 方差 = W̄ − B_K2 + (1+1/K1)B_K1 − B_K2/K2 = <b>" +
        T_reiter.toFixed(5) + "</b>；普通 Rubin（把 " + (K1 * K2) +
        " 次当独立）= W̄ + (1+1/(K1K2))B_all = <b>" + T_rubin.toFixed(5) + "</b>。" +
        "比值 <b>" + (T_rubin / T_reiter).toFixed(2) + "</b>。" +
        "列内方差 B_K2 被 Reiter 减去，因为它不是关于 β 的缺失信息；" +
        "普通 Rubin 把 K1 组参数的变异重复计入，所以高估。";
    }
    k1s.addEventListener("input", draw);
    k2s.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **列之间**的颜色差异代表外部参数 $\theta^{(k)}$ 的不确定性（$B_{K_1}$）；列内颜色的深浅代表同一组参数下的填补噪声（$B_{K_2}$）。
2. 普通 Rubin 把 $K_1K_2$ 个格子都当成独立信息，于是把列间的变异重复计入；Reiter 把 $B_{K_2}$ 减去，并只对 $B_{K_1}$ 用 $(1+1/K_1)$。
3. 增减 $K_1$、$K_2$ 可以看到两个方差估计的差距如何变化；$K_1$ 越小，$(1+1/K_1)$ 的修正越大，但 Reiter 与 Rubin 的比值主要由 $B_{K_2}$ 的相对大小决定。

> 说明：图 11.3 的格子数值是按 $0.79+0.072a_k+0.048e_{kl}$ 生成的教学构造，$B_{K_1}$、$B_{K_2}$ 的量级取自 R 复算第 4 节；不是原书数据。

---

## 案例：一份可审计的验证数据 MI 分析计划

**情境（教学构造，非原书数据）**：某队列研究关心收缩压（SBP）对心血管事件的影响，$n=2000$。SBP 有测量误差，10% 的随机子样本有金标准测量。分析目标是校正测量误差后的 log 风险比。下面按 8 步写出分析计划，沿用本章的论证结构。

1. **明确实质模型**：Cox 模型，$h(t)=h_0(t)\exp(\beta_X X+\beta_Z Z)$，$X$ 是真实 SBP，$Z$ 是年龄与性别。$W$ 不进入实质模型。
2. **明确测量模型**：$W=\delta_0+\delta_X X+\delta_Z Z+\varepsilon_W$，先假定非差异（$\alpha_W=0$）；把经典误差 $\delta_0=0,\delta_X=1,\delta_Z=0$ 作为主分析的简化，把非经典作为敏感性分析。
3. **确认验证设计**：验证子样本是随机抽取的，因此子样本中 $X$ 的「缺失」是设计决定的 MCAR。若验证子样本不是随机的（例如病情重的人更可能被抽中），则需在填补模型中包含抽样机制变量，或把设计权重纳入。
4. **指定填补模型**：在验证子样本上拟合 $X\sim W+Y+Z$（连续 $X$）或 $\operatorname{logit}P(X=1)=\beta_0+\beta_1W+\beta_2Y+\beta_3Z$（二元 $X$）。生存结局时，按第 7 讲用基线累积风险 $H_0(t)$ 或 $T^2$（Weibull 形状 2），不要用 $\log T$。
5. **检查相容性**：实质模型是 Cox，而第 4 步的正态/logistic 填补模型并不自动与 Cox 相容。若使用 `smcfcs`，把 $W$ 放进 $X$ 的协变量模型、不放进 $Y$ 的模型，并指定 Cox 实质模型；若只能用 `mice`，则把 $T^2$ 与事件指示 $D$ 放进填补模型，并在报告中说明这是近似。
6. **定 $K$**：先跑 $K_0=20$ 的试点，估计 FMI；按第 14 讲 §14.6 的公式定 $K$，使 Monte Carlo 误差相对于总方差可忽略。复制数据或外部信息情形要把 $K$ 提高一个量级。
7. **敏感性分析**：(i) 非差异 vs 差异（$\alpha_W\neq0$，即在填补模型之外让 $W$ 与 $Y$ 的关联进入）; (ii) 经典 vs 非经典误差（$\delta_0,\delta_X,\delta_Z$ 的先验或固定值）; (iii) 验证比例的影响（若可模拟）; (iv) 与回归校准、完整记录分析对比。
8. **报告**：按第 14 讲的报告清单，写清数据设计、验证子样本大小、测量模型、填补模型、$K$、FMI、敏感性分析的结论，以及「若测量误差假定不成立，结论会怎样变化」。

**R 复算给出的教学数值**（第 1 节，$n=2000$，10% 验证）：

| 分析 | $X$ 的系数 | 标准误 |
|---|---:|---:|
| 完整数据（基准） | 1.039 | 0.026 |
| 天真分析（$W$ 当 $X$） | 0.426 | 0.020 |
| 验证子样本（只用 10%） | 1.113 | 0.078 |
| MI：$X\sim W+Y+Z$ | 1.037 | 0.062 |
| MI：$X\sim W+Z$（不含 $Y$） | 0.452 | 0.046 |

读法：天真分析严重衰减；只用验证子样本虽然无偏，但标准误是 MI 的 1.26 倍；MI 用全部样本、借 $W$ 的信息，把标准误压回 0.062。**不含 $Y$ 的填补模型**在本例中仍近似无偏（因为 $W$ 对 $X$ 的预测很强），但这是数据相关的经验，不是一般规律；理论上 (11.1) 要求含 $Y$，实践中应默认包含。

---

## R 复算：验证数据、误分类、复制数据与 Reiter 嵌套填补

`code/chapter-11.R` 是教学实现，不是原书代码；数据为教学构造，非原书数据。2026-11-19 在 R 4.6.0 实跑（base R + `MASS` + `nlme`），退出码 0，输出如下（原样贴入）：

```text
=== 1. 验证数据 + 连续 X：衰减偏倚与 MI 恢复 ===
教学构造：n = 2000，Z ~ N(0,1)，X = 0.5 Z + sqrt(0.75) e_X（Var X = 1），
W = X + U，U ~ N(0,1)；Y = 0.5 + 1.0 X + 0.8 Z + e_Y，e_Y ~ N(0,1)。
10% 随机子样本（内部验证数据）观测到真实 X，其余只有 W。K = 100。

真实系数：X = 1.000，Z = 0.800
完整数据（基准）       1.039 (0.026)
天真分析 Y ~ W + Z         0.426 (0.020)
  （同上，Z 的系数）   1.083 (0.030)
验证子样本 Y ~ X + Z      1.113 (0.078)
MI：X ~ W + Y + Z             1.037 (0.062)
MI：X ~ W + Z（不含 Y）   0.452 (0.046)

读法：W 的系数被稀释到约 0.43——衰减因子 Var(X|Z)/(Var(X|Z)+Var(U))
= 0.75/1.75 = 0.429。同时 Z 的系数从 0.8 被推到约 1.08（理论 1.05）：
测量误差不只稀释暴露，也让正确测量的混杂系数产生偏倚。
MI 用 W、Y、Z 填补 X 后，X 与 Z 的系数都回到真值附近；
不含 Y 的填补模型仍可近似无偏（W 很强），但少了 Y 提供的信息，标准误略大。

=== 2. 验证数据 + 二元 X：误分类与 logistic 填补 ===
教学构造：n = 4000，X ~ Bernoulli(0.4)，灵敏度 0.80，特异度 0.85；
Y = 0.5 + 1.0 X + 0.5 Z + e；10% 子样本观测到真实 X。K = 100。

真实系数：X = 1.000，Z = 0.500
完整数据（基准）       0.962 (0.033)
天真分析 Y ~ W + Z         0.589 (0.035)
验证子样本 Y ~ X + Z      0.979 (0.102)
MI：logistic 填补 X         0.998 (0.073)

读法：非差异误分类把 W 的系数压到约 0.6（信号只有 sens + spec - 1 = 0.65 倍，
再被误分类产生的额外方差稀释）；MI 用 P(X=1|W,Y,Z) 的 logistic 模型填补，
恢复 X 的效应。填补模型必须包含结局 Y——这正是 (11.1) 的分解所要求的。

=== 3. 复制数据：Var(W1-W2)/2 识别测量误差方差 ===
教学构造：n = 1500，X ~ N(0,1)，W1 = X + U1，W2 = X + U2，sigma_U = 0.8；
20% 随机子样本有第二次测量；Y = 0.5 + 1.0 X + 0.8 Z + e，Z ~ N(0,1)。
X 对所有个体都不可见。K = 100。

真实 sigma_U^2 = 0.640
复制子样本 Var(W1-W2)/2 = 0.638（n_rep = 309）
天真分析 Y ~ W1 + Z：beta_W1 = 0.603 (0.024)，真实 1.000

混合模型：随机截距方差（Var(X|Y,Z)）= 0.496；残差方差（sigma_U^2）= 0.646
固定效应：-0.281  0.485  -0.382

完整数据（基准）           1.015 (0.027)
复制数据 MI（混合模型填补） 1.002 (0.037)

读法：X 从未被观测，但 Var(W1-W2) = 2 sigma_U^2，所以复制测量把误差方差识别出来；
在非差异误差下，(W1,W2) 对 (Y,Z) 的联合模型是带随机截距的线性混合模型，
随机截距方差就是 Var(X|Y,Z)。用该模型的条件后验抽 b_i，再加上 mu_i，即得 X 的填补。
MI 把 W1 的衰减系数 0.61 拉回真值 1.00。

=== 4. 外部信息与 Reiter 嵌套两阶段填补 ===
教学构造：外部 n_ext = 100，内部 n_int = 200；X ~ N(0,1)，W = X + U，
U ~ N(0,1)，Y = 0.5 + 0.8 X + e。外部数据有 (X,W,Y)，内部只有 (W,Y)。
K1 = 10 组外部后验参数，每组 K2 = 5 次填补；1000 次重复。

真实 beta_X = 0.800；重复 1000 次，点估计均值 0.785

方差成分（重复平均）：Wbar =  0.00516 ，B_K2 =  0.00228 ，B_K1 =  0.00520 

方差估计                               均值 与经验方差比
经验方差（基准）                  0.00800       1.00
Reiter 嵌套方差                       0.00814       1.02
Rubin（把 K1K2 当独立）             0.01192       1.49

读法：把 K1K2 次嵌套填补当成互相独立，Rubin 方差高估约五成——
因为 K1 组参数抽样的变异性被重复计入了 B。Reiter 的估计量减去 B_K2、
对 B_K1 用 (1+1/K1)，把「外部参数不确定性」与「填补噪声」分开，
与经验方差之比接近 1。注意：该估计量可能为负，此时按原书改用 (1+1/K1) B_K1。
```

### 结果解读

**第 1 部分（验证数据 + 连续 X）**：

- 天真分析把 $W$ 当 $X$，$X$ 的系数从真值 1.0 衰减到 0.426，Z 的系数从 0.8 被推到 1.083。这验证了图 11.1 的两个机制：暴露衰减 + 混杂系数偏倚。
- 验证子样本分析只用 10% 的数据，估计 1.113（SE 0.078），无偏但低效；这正是「有真值但样本小」的代价。
- MI 用全部 $n=2000$、含 $Y$ 的填补模型，估计 1.037（SE 0.062），与完整数据基准 1.039（SE 0.026）接近；标准误仍大于完整数据，因为 90% 的 $X$ 是填补出来的。
- 不含 $Y$ 的填补模型估计 0.452，几乎和天真分析一样差。这是一个重要的教学点：**填补模型必须包含结局**，否则填补值只是 $W$ 的平滑版本，测量误差的衰减没有被校正。本例中 $W$ 对 $X$ 的预测很强，含 $Y$ 与不含 $Y$ 的差别仍然巨大，说明「$W$ 很强」不能成为省略 $Y$ 的理由。

**第 2 部分（验证数据 + 二元 $X$）**：

- 天真分析 0.589，相对真值 1.0 严重衰减；这是非差异误分类的典型后果：$W$ 的信号只有 $\text{sens}+\text{spec}-1=0.65$ 倍，再被误分类方差稀释。
- 验证子样本 0.979（SE 0.102），MI 0.998（SE 0.073）。MI 用全部数据，标准误比只用验证子样本低约 28%。
- 填补模型是 `X ~ W + Y + Z` 的 logistic 回归，与 (11.1) 的分解一致；这验证了 11.2.3 的推导：后验 $P(X=1\mid W,Y,Z)$ 是含三个主效应的 logistic。

**第 3 部分（复制数据）**：

- $\mathrm{Var}(W_1-W_2)/2=0.638$，真值 0.640；复制子样本 309 人，估计非常准。这是识别性的直接证据。
- 混合模型的随机截距方差 0.496（真值 0.5，因为 $\mathrm{Var}(X\mid Y,Z)=0.5$），残差方差 0.646（真值 0.64）。两个方差成分都被合理地估计出来。
- 天真分析 0.603，与理论 $1/(1+\sigma_U^2)=1/1.64=0.610$ 一致；复制数据 MI 得到 1.002（SE 0.037），完整数据基准 1.015（SE 0.027）。$X$ 对所有人都缺失，MI 仍然把系数拉回真值，靠的就是复制测量识别出的 $\sigma_U^2$ 与混合模型的条件后验。

**第 4 部分（Reiter 嵌套填补）**：

- 点估计均值 0.785，真值 0.8；1000 次重复的 Monte Carlo 标准误约 $\sqrt{0.008/1000}=0.0028$，所以均值偏低约 5 个标准误。这是有限样本的轻微衰减（内部 $n=200$、外部 $n=100$），不是算法错误；增大样本后会消失。
- 方差成分：$\bar W=0.00516$，$B_{K_2}=0.00228$，$B_{K_1}=0.00520$。列间方差（外部参数不确定性）比列内填补噪声还大，这正是 $K_1$ 组参数抽样的影响不可忽略的原因。
- Reiter 方差 0.00814，与经验方差 0.00800 的比值为 1.02；普通 Rubin 0.01192，比值 1.49。普通 Rubin 高估约五成，方向与 Reiter (2008) 的结论一致。
- 该估计量可能为负：若 $\bar W$ 小而 $B_{K_2}$ 大，$ \bar W-B_{K_2}$ 会把总和拉到 0 以下；此时按原书改用 $(1+1/K_1)B_{K_1}$。本模拟的平均值为正，但不排除个别重复为负。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 11.1　验证数据下的 logistic 填补（原书练习 1）</div>
<p>设 $f(Y\mid W,X,Z)$ 由 (11.2) 给出，$W,X$ 二元，$P(W=1\mid X,Z)=\delta_0+\delta_X X$，$\operatorname{logit}P(X=1\mid Z)=\gamma_0+\gamma_Z Z$。证明：$P(X=1\mid W,Y,Z)$ 是含 $W,Y,Z$ 主效应的 logistic 回归。</p>
<details><summary>展开答案</summary>
<div><p>由贝叶斯公式，后验几率为</p>
<p>$$\frac{P(X=1\mid W,Y,Z)}{P(X=0\mid W,Y,Z)}=\frac{f(Y\mid W,X=1,Z)}{f(Y\mid W,X=0,Z)}\cdot\frac{P(W\mid X=1,Z)}{P(W\mid X=0,Z)}\cdot\frac{P(X=1\mid Z)}{P(X=0\mid Z)}.$$</p>
<p>第一项：两个正态密度的均值分别为 $\alpha_0+\alpha_X+\alpha_W W+\alpha_Z Z$ 与 $\alpha_0+\alpha_W W+\alpha_Z Z$，方差同为 $\sigma_Y^2$。取对数后是 $Y,W,Z$ 的线性函数（交叉项 $\alpha_X\alpha_W W$ 使 $W$ 进入）。第二项：二元 $W$ 下为常数 $\log\{(\delta_0+\delta_X)/(1-\delta_0-\delta_X)\}$。第三项：由 (11.6) 是 $\gamma_0+\gamma_Z Z$。三部分相加仍是 $W,Y,Z$ 的线性函数，所以后验 logit 是线性的，即含三个主效应的 logistic 回归。</p>
<p><strong>要点</strong>：若改用 logistic 测量模型，第二项变成常数 $\delta_X$，结论不变，且自动避免线性概率模型越界的问题。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.2　误分类下 $E(Y\mid X,Z)$ 仍是线性（原书练习 2）</div>
<p>设 $Y$ 由 (11.2) 给出，$W$ 是 $X$ 的误分类版本，$P(W=1\mid X,Z)=\delta_0+\delta_X X$。证明 $E(Y\mid X,Z)$ 是 $X,Z$ 的线性函数，并说明方差是否恒定。</p>
<details><summary>展开答案</summary>
<div><p>对 $W$ 取条件期望：</p>
<p>$$E(Y\mid X,Z)=\alpha_0+\alpha_X X+\alpha_Z Z+\alpha_W E(W\mid X,Z)
=(\alpha_0+\alpha_W\delta_0)+(\alpha_X+\alpha_W\delta_X)X+\alpha_Z Z.$$</p>
<p>这是 $X,Z$ 的线性函数。但条件方差</p>
<p>$$\mathrm{Var}(Y\mid X,Z)=\sigma_Y^2+\alpha_W^2\mathrm{Var}(W\mid X,Z),$$</p>
<p>而 $\mathrm{Var}(W\mid X,Z)=P(W=1\mid X,Z)\{1-P(W=1\mid X,Z)\}$ 随 $X$ 变化。因此除非 $\alpha_W=0$（非差异），$Y\mid X,Z$ 是异方差的；组内方差需要用稳健三明治估计。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.3　验证数据的模拟（原书练习 3）</div>
<p>模拟 $n=10{,}000$：$X\sim N(0,1)$，$W=X+U$，$U\sim N(0,1)$，$Y=X+\varepsilon$，$\varepsilon\sim N(0,1)$；随机删除 90% 的 $X$。(a) 用 $W$ 做天真回归，系数是否如预期？(b) 用 $K=50$ 的正态 MI（$X\sim W+Y$）填补，与天真分析比较。(c) 用 SMC-FCS（把 $W$ 放进 $X$ 的协变量模型、不放进 $Y$ 的模型）比较估计与标准误。(d) 取 $n=200$ 重做，估计 $X$ 系数的 FMI，判断需要多少次填补。(e) 用一次填补、100 次迭代，画实质模型系数轨迹，判断收敛。</p>
<details><summary>展开答案</summary>
<div><p>(a) 无偏系数为 1，天真系数约为 $\mathrm{Var}(X)/(\mathrm{Var}(X)+\sigma_U^2)=1/2=0.5$；本讲 R 复算第 1 节在含混杂的设计中得到 0.426，机制相同。</p>
<p>(b) 正态 MI 用 $W,Y$ 填补 $X$，应恢复到接近 1；本讲第 2 节（二元误分类）与第 1 节（连续误差）都显示 MI 能把系数拉回真值。</p>
<p>(c) SMC-FCS 把 $W$ 作为 $X$ 的协变量、排除在 $Y$ 模型外，利用非差异假定；理论上应至少与 (b) 同效，若 $W$ 信息弱则更有效。本机未安装 <code>smcfcs</code>，无法实际运行；本讲以 base R 的「含 $W$ 的填补模型」近似，并注明这不是完整 SMC-FCS。</p>
<p>(d) $n=200$、90% 缺失时 FMI 很高（通常 > 0.7）。按第 14 讲 §14.6，$K\gtrsim 100\times\mathrm{FMI}$ 才能把 Monte Carlo 误差压到可接受水平；若 FMI≈0.8，$K$ 至少 80，实际建议 100 以上。</p>
<p>(e) 高 FMI 下 MCMC 收敛慢；100 次迭代可能不够。应看轨迹是否充分混合、是否围绕稳定值波动，而不是只看一条链的最后几个值。若轨迹仍有趋势或周期性，增加迭代并检查先验是否过弱。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.4　二元复制数据的不可识别（原书练习 4）</div>
<p>设 $X$ 二元，$W_1,W_2$ 在给定 $X$ 后条件独立，且两次误分类概率相同。证明：仅观测 $(W_1,W_2)$ 时，$P(X=1)$、灵敏度、特异度不可识别。提示：考虑 $W_1+W_2$ 的分布。</p>
<details><summary>展开答案</summary>
<div><p>令 $p=P(X=1)$，$s=P(W=1\mid X=1)$，$c=P(W=0\mid X=0)$。在条件独立与两次概率相同的假定下：</p>
<p>$$P(W_1+W_2=2)=p s^2+(1-p)(1-c)^2,$$</p>
<p>$$P(W_1+W_2=1)=2p s(1-s)+2(1-p)c(1-c).$$</p>
<p>$W_1+W_2$ 的分布只有两个自由参数（三个概率之和为 1），而未知参数有 $p,s,c$ 三个。两个方程解三个未知数，一般有无穷多组解。例如取 $p=0.5,s=0.9,c=0.9$ 与另一组参数可能给出相同的 $W_1+W_2$ 分布。因此不可识别。</p>
<p><strong>推论</strong>：要识别，必须增加假定（例如已知灵敏度）或增加数据（例如第三次测量、病例对照设计下的 $Y$ 信息）。Hui 与 Walter (1980) 在病例对照研究中允许两次误分类概率不同，利用 $Y$ 的信息实现识别。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.5　Reiter 嵌套填补的模拟（原书练习 5）</div>
<p>模拟 $X\sim N(0,1)$，$W\mid X\sim N(X,1)$，$Y\mid X\sim N(X,1)$。外部数据 $n_{\text{ext}}=100$，内部数据 $n_{\text{int}}=200$（不含 $X$）。(a)–(g) 实现 $K_1=10,K_2=5$ 的嵌套填补与 Reiter 方差；(h) 重复 1000 次，比较经验方差与 Reiter 方差、普通 Rubin 方差。</p>
<details><summary>展开答案</summary>
<div><p>本题就是本讲 R 复算第 4 节。实现步骤：</p>
<p>1. 外部拟合 <code>lm(X ~ W + Y)</code>，抽 $K_1$ 组 $(\beta,\sigma^2)$；2. 每组对内部数据抽 $K_2$ 次 $X^*=\beta^\top(1,W,Y)+\varepsilon^*$；3. 每个填补数据集拟合 <code>lm(Y ~ X*)</code>，保存 $\hat\beta_{kl}$ 与 $\hat V_{kl}$；4. 按 (11.9) 计算 Reiter 方差，按普通 Rubin 计算对照；5. 重复 1000 次，比较均值。</p>
<p>本讲结果：经验方差 0.00800；Reiter 0.00814（比值 1.02）；普通 Rubin 0.01192（比值 1.49）。普通 Rubin 高估约五成，Reiter 接近经验方差。注意点估计均值 0.785 略低于真值 0.8，这是 $n_{\text{int}}=200$ 的有限样本衰减，不是方差估计的问题。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.6　推导衰减因子与混杂偏倚</div>
<p>设 $\mathrm{Var}(X)=\mathrm{Var}(Z)=1$，$\mathrm{Cov}(X,Z)=c$，$W=X+U$，$\mathrm{Var}(U)=\sigma^2$。真实模型 $Y=\beta_X X+\beta_Z Z+\varepsilon$。证明：(i) $W$ 的系数为 $\beta_X(1-c^2)/(1+\sigma^2-c^2)$；(ii) $Z$ 的系数为 $[(\beta_X c+\beta_Z)(1+\sigma^2)-(\beta_X+\beta_Z c)c]/(1+\sigma^2-c^2)$。并解释当 $c=0$ 时 $Z$ 的系数是否仍有偏。</p>
<details><summary>展开答案</summary>
<div><p>记 $\mathrm{Var}(W)=1+\sigma^2$，$\mathrm{Cov}(W,Z)=c$，$\mathrm{Cov}(Y,W)=\beta_X+\beta_Z c$，$\mathrm{Cov}(Y,Z)=\beta_X c+\beta_Z$。对 $(W,Z)$ 做多元回归，系数为</p>
<p>$$\begin{pmatrix}\beta_W\\\beta_Z^*\end{pmatrix}=\begin{pmatrix}1+\sigma^2&c\\c&1\end{pmatrix}^{-1}\begin{pmatrix}\beta_X+\beta_Z c\\\beta_X c+\beta_Z\end{pmatrix}.$$</p>
<p>行列式为 $1+\sigma^2-c^2$。展开即得两个公式。(ii) 当 $c=0$：$\beta_W=\beta_X/(1+\sigma^2)$，$\beta_Z^*=\beta_Z$。所以**若 $X$ 与 $Z$ 独立，正确测量的 $Z$ 的系数不作偏**；偏倚只在 $X$ 与 $Z$ 相关时出现。这解释了为什么图 11.1 取 $c=0.5$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.7　为什么验证数据能用标准 MI 软件，复制数据不能？</div>
<p>从「$X$ 是否出现在任何人的观测数据中」出发，解释两种设计的算法差别。</p>
<details><summary>展开答案</summary>
<div><p>验证数据：验证子样本中 $X$ 被观测，所以可以直接拟合 $f(X\mid W,Y,Z)$（例如 `lm` 或 `glm`），再用标准 MI 软件对全样本的缺失 $X$ 抽填补值。标准软件只需要「$X$ 部分观测」这一条件。</p>
<p>复制数据：$X$ 对所有人都缺失，数据里没有任何一行含 $X$。标准 MI 软件无法拟合 $f(X\mid W_1,W_2,Y,Z)$，因为因变量从未出现。必须把 $X$ 视为潜变量，写出 $(W_1,W_2)\mid(Y,Z)$ 的边缘模型（随机截距混合模型），从它的后验抽 $X$。`smcfcs` 的复制测量功能就是按这个思路实现的。</p>
<p><strong>要点</strong>：识别与算法是两件事。验证数据与复制数据都能识别 $\sigma_U^2$（前者靠真值，后者靠重复测量），但只有验证数据能直接用「因变量可观测」的现成软件。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.8　非差异假定的约束</div>
<p>在 (11.2)–(11.4) 的联合模型中，说明为什么 $\alpha_W=0$ 会在 $f(X\mid W,Y,Z)$ 的参数之间产生约束，并解释 SMC-FCS 如何利用它。</p>
<details><summary>展开答案</summary>
<div><p>由多元正态条件分布，$f(X\mid W,Y,Z)$ 的回归系数是联合协方差的函数。若 $\alpha_W=0$，$Y$ 在给定 $X,Z$ 后与 $W$ 独立，联合协方差中 $Y$ 与 $W$ 的偏相关被设为零；这会迫使 $X\mid W,Y,Z$ 中 $W$ 与 $Y$ 的系数满足一个线性关系。标准 MI 软件把这两个系数当自由参数，因此无法施加约束。</p>
<p>SMC-FCS 不直接拟合 $f(X\mid W,Y,Z)$，而是分别指定实质模型 $f(Y\mid X,Z)$ 与协变量模型 $f(X\mid W,Z)$（$W$ 在 $X$ 模型中、不在 $Y$ 模型中），再由这两个模型共同诱导填补分布。这样 $\alpha_W=0$ 被结构性地尊重，效率提高。代价是需要专门的 SMC-FCS 实现，且需要正确指定两个模型。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.9　Reiter 方差为负时怎么办？</div>
<p>说明 (11.9) 中哪一项可能导致方差为负，为什么负值不是「数据有问题」，以及原书的处理。</p>
<details><summary>展开答案</summary>
<div><p>$\bar W-B_{K_2}$ 可能为负：当组内填补方差 $B_{K_2}$ 很大、而组内方差 $\bar W$ 很小时（例如外部数据很大、内部数据很小，或填补模型非常不稳定），减法会把总和拉到 0 以下。这是估计量的有限样本行为，不是数据错误。</p>
<p>原书的处理：若 (11.9) 为负，改用 $(1+1/K_1)B_{K_1}$。这个替代量只保留外部参数不确定性，丢弃 $B_{K_2}$ 与 $\bar W$ 的差；它是保守的吗？不一定，但在该情形下比负方差更合理。报告时应说明使用了替代公式及原因。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.10　设计选择与报告</div>
<p>某研究关心空气污染暴露 $X$ 对哮喘住院 $Y$ 的影响，$X$ 有测量误差。可选的方案有：(A) 在 10% 随机子样本中安装高精度监测器；(B) 对 20% 子样本重复测量低成本监测器；(C) 使用另一项研究的暴露模型参数。分别讨论三种方案的识别假定、所需样本量、软件与主要风险，并给出你的推荐。</p>
<details><summary>展开答案</summary>
<div><p>(A) 验证数据：识别靠子样本真值，假定子样本随机、测量模型正确。优点是可直接用 `mice`；风险是 10% 子样本可能太小，填补模型不稳，且高精度监测器的安装可能与暴露水平相关（非随机验证）。</p>
<p>(B) 复制数据：识别靠重复测量的差值方差，假定两次误差独立同方差、非差异。优点是不需要金标准；风险是若两次测量在同一时间、同一设备，误差可能相关，$\mathrm{Var}(W_1-W_2)=2\sigma_U^2$ 失效；软件支持有限（`smcfcs`），需要自写 MCMC 时要注意先验正常性。</p>
<p>(C) 外部信息：假定外部 $f(X\mid W,Y)$ 可搬运。优点是成本最低；风险是人群、测量方法、变量定义不同，且 Rubin 方差高估，需要 Reiter 嵌套算法。若外部研究与内部研究差异大，这个假定最不可信。</p>
<p>推荐：优先 (A) 或 (B)。若预算允许，选 (A) 并在验证子样本中同时记录测量质量指标；若无法安装金标准，选 (B)，并尽量让两次测量在时间上分开、使用不同设备，以支持独立性假定。(C) 只作为补充，不作为唯一识别来源。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 测量误差 | measurement error | 观测值与真实值之差 |
| 误分类 | misclassification | 二元/分类变量的测量误差 |
| 验证数据 | validation data | 一个子样本观测到真实 $X$ |
| 复制数据 | replication data | 子样本有第二次误差测量，无人观测到 $X$ |
| 经典误差模型 | classical error model | $W=X+U$，$E(U\mid X)=0$ |
| 非经典误差 | non-classical error | 允许系统偏倚、尺度偏差、$Z$ 影响 |
| 差异误差 | differential error | $Y$ 与 $W$ 在给定 $X,Z$ 后仍相关（$\alpha_W\neq0$） |
| 非差异误差 | non-differential error | $Y\perp\!\!\!\perp W\mid X,Z$，$\alpha_W=0$ |
| 衰减偏倚 | attenuation bias | 系数向 0 收缩 |
| 稀释 | dilution | 同 attenuation，强调效应被「稀释」 |
| 可靠性比 | reliability ratio | $\mathrm{Var}(X)/(\mathrm{Var}(X)+\sigma_U^2)$ |
| 回归校准 | regression calibration | 用 $E[X\mid W]$ 代替 $X$ 的分析方法 |
| 粗化 | coarsening | 观测值是真实值的粗化版本 |
| 误差测量 | error-prone measurement | 含测量误差的 $W$ |
| 金标准 | gold standard | 无误差的真实测量 |
| 灵敏度 | sensitivity | $P(W=1\mid X=1)$ |
| 特异度 | specificity | $P(W=0\mid X=0)$ |
| 真实协变量 | true covariate | 实质模型需要的 $X$ |
| 实质模型 | substantive model | 分析目标模型，通常不含 $W$ |
| 测量模型 | measurement model | $f(W\mid X,Z)$ |
| 外部信息 | external information | 另一项研究的参数估计 |
| 可搬运性 | transportability | 外部条件分布可用于内部研究 |
| 不相容性 | uncongeniality | 填补模型与实质模型假定不一致 |
| 嵌套填补 | nested imputation | $K_1$ 组参数 × $K_2$ 次填补 |
| 组内方差 | within-imputation variance | $\bar W$ |
| 组间方差 | between-imputation variance | $B_{K_1}$、$B_{K_2}$ |
| 随机截距 | random intercept | 混合模型中个体层面的随机效应 |
| 潜变量 | latent variable | 从未被观测的 $X$ |
| 不当先验 | improper prior | 积分不为有限值的先验 |
| 正常先验 | proper prior | 合法概率密度 |
| 后验存在性 | posterior propriety | 后验是否为正常分布 |
| 缺失信息比例 | fraction of missing information (FMI) | 缺失导致的方差比例 |
| 完全贝叶斯 | fully Bayesian | 对全部参数设先验、从联合后验推断 |
| 稳健三明治方差 | robust sandwich variance | 异方差下的一致方差估计 |

---

## 易错点

1. **把 $W$ 放进实质模型**。实质模型是 $f(Y\mid X,Z)$，$W$ 只是辅助变量。若把 $W$ 也放进分析模型，估计的是「$W$ 的效应」，不是「$X$ 的效应」，测量误差没有被校正，反而引入了新的解释问题。
2. **填补模型不含 $Y$**。由 (11.1)，$f(X\mid W,Y,Z)$ 必须含 $Y$。本讲 R 复算第 1 节显示：不含 $Y$ 的填补模型给出 0.452，几乎和天真分析一样差。有人以为「$W$ 已经很强，$Y$ 可省」，这是错的；$Y$ 提供的是关于 $X$ 的独立信息，不是 $W$ 的替代品。
3. **以为非差异假定是「软件选项」**。标准 MI 软件不施加 $\alpha_W=0$ 的约束；要利用非差异，必须用 SMC-FCS 或显式约束。把 $W$ 放进填补模型不等于利用非差异。
4. **把验证子样本当成「完整数据」直接分析**。只用验证子样本虽然无偏，但浪费了其余 90% 的信息；本讲例子中标准误是 MI 的 1.26 倍。
5. **忽略验证子样本的抽样机制**。验证子样本若不是随机抽取的（例如病情重的人更可能被抽中），则 $X$ 的「缺失」不是 MCAR，需要在填补模型中包含抽样机制变量或权重。
6. **在复制数据中假定 $\mathrm{Var}(W_1-W_2)=2\sigma_U^2$ 而不检查独立性**。若两次测量在同一时间、同一设备、同一操作者，误差可能正相关，差值方差小于 $2\sigma_U^2$，$\sigma_U^2$ 被低估。
7. **在复制数据中使用默认不当先验**。方差成分模型的后验可能不存在，而 MCMC 仍会「正常」运行（Hobert 与 Casella，1996）。应使用模糊但正常的逆伽马先验，或至少检查后验是否存在。
8. **把嵌套填补当独立填补，直接用 Rubin 规则**。这会高估方差（本讲模拟中约五成）。应使用 Reiter (11.9)，或至少报告两种方差并说明差异。
9. **忘记 Reiter 方差可能为负**。负值不是数据错误，而是 $\bar W-B_{K_2}$ 的有限样本行为；按原书改用 $(1+1/K_1)B_{K_1}$，并在报告中说明。
10. **在 Cox 模型中用 $\log T$ 作填补协变量**。按 White 与 Royston (2009)，应使用基线累积风险 $H_0(t)$（或 Weibull 形状已知时的 $T^2$）。例 11.1 的原始做法就是误设的，作者自己指出了这一点。
11. **忽略竞争风险**。若被填补的协变量与其它死因的风险有关，只对目标死因建模不够（Bartlett 与 Taylor，2016）；例 11.3 的 (c) 与 (d) 就是这一点的对照。
12. **把 $K$ 默认成 5 或 20**。复制数据与外部信息的 FMI 很高，需要更多填补；先估计 FMI，再按第 14 讲公式定 $K$。
13. **以为「完全贝叶斯」一定更好**。完全贝叶斯在偏斜抽样分布、弱识别、外部信息等情形下可能更稳健，但它需要指定先验，且计算成本更高；它不是 MI 的免费替代品。
14. **忽略结局测量误差**。线性回归中独立的 $Y$ 误差只并入残差；但 logistic/Cox 或差异误差下，$Y$ 的误差会造成偏倚。不要因为「$Y$ 总是有误差」就一概忽略。
15. **把本章方法用于「$X$ 完全不可识别」的设计**。若既无验证数据、也无复制测量、也无外部信息，$\sigma_U^2$ 不可识别；此时任何「校正」都是把假定当数据。应在报告中明确说明这一限制。

---

## 原书问题记录

1. **译文缺少 (11.1)–(11.7) 的独立公式块**。`chapter22.html` 的「已译 129/129」只统计已有块；若干 display 公式在译本中以行内或缺失形式出现。本讲按 PDF（印刷第 296–298 页）补全了 (11.1)–(11.7) 的编号与内容，并以 PDF 为准核对符号。
2. **$\mathrm{Var}(W_1-W_2)$ 的中间步骤符号错误**。原书（印刷第 302 页）写作
   $\mathrm{Var}((X+U_1)-(X+U_2))=\mathrm{Var}(U_1+U_2)=2\sigma_U^2$；
   应为 $\mathrm{Var}(U_1-U_2)=2\sigma_U^2$。结果正确，中间式应为减号。
3. **(11.5) 使用线性概率模型**。$P(W=1\mid X,Z)=\delta_0+\delta_X X$ 未说明 $\delta_0+\delta_X\in[0,1]$ 的约束；若 $\delta_X$ 较大，可能给出越界「概率」。教学上可改用 logistic 测量模型，后验 logistic 的结论不变（见练习 11.1 的要点）。
4. **交叉引用「Exercise 11.3」与章末编号不一致**。11.2.3 节说 SMC-FCS 可见「(Exercise 11.3)」，而章末练习按 1–5 编号，对应的是练习 3。读者需要在两种编号体系之间转换。
5. **表 11.2 的「约 5% 子样本」与缺失比例不完全一致**。SBP$_2$ 缺失 6125/6526 = 93.9%，即约 6.1% 有第二次测量；正文说「约 5%」，是近似表述，不是精确值。引用时以表为准。
6. **表 11.3 的小数位不一致**。Male 的 CRA 天真估计写作 0.49、回归校准写作 0.5，同一列内精度不统一；数值本身无矛盾，但转录时容易误读为「0.5 是四舍五入后的 0.50」。
7. **(11.8) 与 (11.9) 出现在练习中**。正文的模型编号到 (11.7) 为止，练习 1 又使用 (11.8)–(11.9)；编号连续但位置在练习，读者若只读正文会以为公式缺失。本讲在练习中保留了原编号。
8. **复制数据的混合模型未给出完整方程**。11.3.1 只说「(W1,W2) 对 (Y,Z) 的联合模型是带随机截距的线性混合模型」，未写出固定效应、随机效应分布与协方差结构；读者需回查 Bartlett 等 (2009)。本讲补写了 (11.8) 作为教学补充，并注明不是原书公式。
9. **Reiter 方差公式跨页排版**。(11.9) 的 $\bar W$、$B_{K_2}$、$B_{K_1}$ 定义分散在印刷第 307–308 页，符号 $B_{K_1}$/$B_{K_2}$ 与 $K_1$/$K_2$ 的对应关系需要对照定义才能记住。本讲用一个公式块重排，未改动内容。
10. **第 11 章没有图**。全章只有表 11.1–11.3，没有示意图；本讲的三张图均为自绘：图 11.1 与图 11.2 标「教学构造」，图 11.3 标「原书第 11.4 节嵌套填补的重新绘制」。

---

## 复习清单

- [ ] 我能用自己的话区分「缺失」与「测量误差」，并说明为什么后者可以改写成「$X$ 缺失、$W$ 是辅助变量」。
- [ ] 我能写出 (11.1) 的三个因子，并解释为什么不需要为 $Z$ 建模。
- [ ] 我能说明非差异假定 $Y\perp\!\!\!\perp W\mid X,Z$ 与 $\alpha_W=0$ 的等价关系。
- [ ] 我能推导经典误差下的衰减因子 $\mathrm{Var}(X)/(\mathrm{Var}(X)+\sigma_U^2)$。
- [ ] 我能解释为什么 $X$ 与 $Z$ 相关时，正确测量的 $Z$ 的系数也会有偏。
- [ ] 我能写出验证数据下连续 $X$ 的填补模型，并说明它与实质模型的相容性。
- [ ] 我能写出二元 $X$ 误分类下的 logistic 填补模型，并说明为什么它含 $W,Y,Z$ 主效应。
- [ ] 我能说明什么时候需要用稳健三明治方差，为什么。
- [ ] 我能复述 Cole 等 (2006) 的五种方法与主要结论。
- [ ] 我能解释为什么 (11.7) 用 $\log T$ 是误设的，正确做法是什么。
- [ ] 我能说明 SMC-FCS 如何利用非差异假定，以及标准 MI 为什么不能。
- [ ] 我能由 $\mathrm{Var}(W_1-W_2)=2\sigma_U^2$ 解释复制数据的识别性。
- [ ] 我能写出复制数据的随机截距混合模型，并说明随机截距方差的含义。
- [ ] 我能写出 $b_i\mid W_{i1}$ 与 $b_i\mid W_{i1},W_{i2}$ 的后验均值与方差。
- [ ] 我能解释为什么复制数据下标准 MI 软件不能直接用。
- [ ] 我能复述例 11.3 的四种方法与表 11.3 的主要读数。
- [ ] 我能说明 Bartlett 与 Taylor (2016) 的竞争风险要求。
- [ ] 我能解释不当先验为什么可能导致后验不存在，以及 `smcfcs` 的处理。
- [ ] 我能说明二元复制数据为什么不可识别（练习 11.4 的论证）。
- [ ] 我能写出 Reiter 嵌套两阶段算法与 (11.9) 的三个方差成分。
- [ ] 我能解释为什么普通 Rubin 在嵌套填补下高估方差，以及负方差时怎么办。
- [ ] 我能说明外部信息的「可搬运性」假定为什么不可检验。
- [ ] 我能列出高 FMI 带来的三个实践问题。
- [ ] 我能判断结局测量误差何时可忽略、何时不能。
- [ ] 我能为一个含协变量测量误差的研究写出 8 步分析计划。

> **下一讲**：[第 12 章　加权多重填补](12-weights.html) —— 当样本不是总体的随机样本（抽样权重、无应答权重）时，把权重放进填补模型与分析模型，以及为什么「先加权再填补」和「先填补再加权」不是一回事。
