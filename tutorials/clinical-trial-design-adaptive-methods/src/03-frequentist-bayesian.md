# 第 3 章　频率学派与贝叶斯统计学

> 这一章是全书的方法库：前半章把频率学派的估计、检验、回归与生存分析讲成一条线；后半章把贝叶斯定理、先验、后验、可信区间、Bayes 因子、模型平均、层次模型与 MCMC 讲成另一条线。它不要求你站队，而要求你知道**同一组数据在两套语言里各自能说什么、不能说什么**。这一讲篇幅长，按 3.1–3.6 六个单元读，每单元结束停一下。

## 学习目标

读完这一讲，你应该能够：

1. 写出概率空间、cdf、pdf/pmf、期望与方差的定义，并说出临床试验常用分布之间的关系；
2. 区分联合、边际、条件分布，写出全期望与全方差公式；
3. 用 Sklar 定理说明 Copula 如何把边际分布与相依结构分开；
4. 区分依概率收敛、几乎必然收敛与依分布收敛，并写出大数定律、CLT、Slutsky 与 Delta 方法；
5. 写出似然、得分函数、观测信息与 Fisher 信息，说明 MLE 的渐近性质及正则条件；
6. 写出矩估计与 GMM 的目标函数，说明 GMM 何时比 MLE 更稳健；
7. 构造正态均值与二项比例的置信区间，解释置信区间的频率学含义；
8. 写出假设检验的 Ⅰ/Ⅱ 类错误、功效与 p 值，说明 p 值在 $H_0$ 下的分布；
9. 区分 GLM、GEE 与随机效应模型，说明群体平均与受试者特定参数的不同；
10. 写出 KM、log-rank 与 Cox 偏似然，解释删失、风险集与比例风险假定；
11. 写出 Bayes 定理、后验、后验预测分布，说明共轭先验与先验敏感性；
12. 区分置信区间与可信区间，解释 HPD 区间；
13. 写出 Bayes 因子、BMA 与层次模型，说明它们各自解决什么问题；
14. 说出逆变换、拒绝抽样、Gibbs 与 Metropolis–Hastings 的适用条件与诊断要点。

## 先修检查

这一讲默认你会：

| 先修 | 在哪补 | 最小要求 |
|---|---|---|
| 微积分 | 基础 | 积分、求导、泰勒展开、极限 |
| 概率 | 3.1 | 条件概率、独立性、期望与方差 |
| 矩阵 | 3.1.2 | 矩阵乘法、转置、逆、正定 |
| 假设检验 | 3.2.5 | 原假设、备择假设、p 值 |
| 生存分析 | 3.3 | 删失、风险集、生存函数 |
| 贝叶斯 | 3.4 | 先验、似然、后验 |

如果矩阵不熟，先记住：$Z_i$ 是列向量，$Z_i^{\top}$ 是行向量，$Z_iZ_i^{\top}$ 是矩阵；求逆就是解线性方程组。其余可以在阅读中补。

---

## 3.0 这一章怎么读

本章有两条主线，建议先各读一遍，再做对照：

| 单元 | 频率学派路线 | 贝叶斯路线 |
|---|---|---|
| 3.1 | 概率、分布、收敛 | 同样的概率基础 |
| 3.2 | MLE、矩、GMM、CI、检验、GLM | — |
| 3.3 | KM、log-rank、Cox、治愈模型 | — |
| 3.4 | — | Bayes 定理、先验、后验、BF、BMA、层次、决策 |
| 3.5 | — | MCMC |
| 3.6 | 两条路线的分工 | 两条路线的分工 |

**作者立场**（前言与 3.6）：本书不试图证明贝叶斯优于频率学派，也不反过来。早期试验样本小、需要借用信息，贝叶斯方法自然；确证性试验要控制错误率，频率学派仍是监管语言。读每一节时问：这个方法在什么阶段、用什么信息、控制什么错误？

---

## 3.1 统计学基础

### 3.1.1 概率与单变量分布

概率空间记作 $(\Omega,\mathcal{F},P)$：$\Omega$ 是样本空间，$\mathcal{F}$ 是 $\sigma$ 域（可测事件的集合），$P$ 是概率测度，满足非负性、规范性 $P(\Omega)=1$ 与可列可加性。随机变量 $X$ 是从 $\Omega$ 到实轴的映射；累积分布函数为

$$F(x)=P(X\le x).$$

连续型随机变量的密度 $f(x)=\mathrm{d}F(x)/\mathrm{d}x$，且 $F(x)=\int_{-\infty}^{x}f(u)\,\mathrm{d}u$；离散型用概率质量函数 $P(X=x)$。期望与方差：

$$\mathrm{E}(X)=\int x f(x)\,\mathrm{d}x,\qquad
\operatorname{Var}(X)=\mathrm{E}(X^2)-\{\mathrm{E}(X)\}^2.$$

临床试验常用的离散分布：

| 分布 | 概率质量函数 | 均值 / 方差 | 典型用途 |
|---|---|---|---|
| 离散均匀 | $P(X=x_k)=1/K$ | — | 模型/假设的先验 |
| Bernoulli$(p)$ | $p^x(1-p)^{1-x}$ | $p$；$p(1-p)$ | 毒性、应答 |
| 二项 Bin$(n,p)$ | $\binom{n}{y}p^y(1-p)^{n-y}$ | $np$；$np(1-p)$ | $n$ 人中应答/毒性人数 |
| Beta-二项 | $\binom{n}{x}\frac{B(\alpha+x,\beta+n-x)}{B(\alpha,\beta)}$ | $\frac{n\alpha}{\alpha+\beta}$；见下 | Ⅱ 期后验预测 |
| 负二项 | $\binom{x+r-1}{x}p^r(1-p)^x$ | $\frac{rp}{1-p}$；$\frac{rp}{(1-p)^2}$ | 直到 $r$ 次成功前的失败数 |
| Poisson$(\lambda)$ | $e^{-\lambda}\lambda^x/x!$ | $\lambda$；$\lambda$ | 事件计数 |
| 超几何 | $\frac{\binom{m}{x}\binom{N-m}{n-x}}{\binom{N}{n}}$ | $np$；$\frac{N-n}{N-1}np(1-p)$ | 不放回抽样；log-rank |

Beta-二项的方差为

$$\operatorname{Var}(X)=\frac{n\alpha\beta(\alpha+\beta+n)}{(\alpha+\beta)^2(\alpha+\beta+1)}.$$

它比二项分布多了一个过度离散因子；当 $\alpha,\beta\to\infty$ 且 $\alpha/(\alpha+\beta)\to p$ 时，方差趋于 $np(1-p)$。

连续分布：

| 分布 | 密度 | 均值 / 方差 | 备注 |
|---|---|---|---|
| 均匀 Unif$(a,b)$ | $1/(b-a)$ | $(a+b)/2$；$(b-a)^2/12$ | 最简单的无信息先验 |
| 正态 N$(\mu,\sigma^2)$ | $\frac{1}{\sqrt{2\pi}\sigma}e^{-(x-\mu)^2/(2\sigma^2)}$ | $\mu$；$\sigma^2$ | 连续终点的基准 |
| 对数正态 | $\frac{1}{\sqrt{2\pi}\sigma y}e^{-\{\log y-\mu\}^2/(2\sigma^2)}$ | — | 偏态、正值 |
| Gamma Ga$(\alpha,\beta)$ | $\frac{\beta^\alpha}{\Gamma(\alpha)}x^{\alpha-1}e^{-\beta x}$ | $\alpha/\beta$；$\alpha/\beta^2$ | $\alpha=1$ 为指数 |
| 卡方 $\chi^2_\nu$ | Ga$(\nu/2,1/2)$ | $\nu$；$2\nu$ | 检验统计量 |
| 逆 Gamma IG$(\alpha,\beta)$ | $\frac{\beta^\alpha}{\Gamma(\alpha)}y^{-\alpha-1}e^{-\beta/y}$ | $\beta/(\alpha-1)$ | 方差分量的先验 |
| Beta$(\alpha,\beta)$ | $\frac{\Gamma(\alpha+\beta)}{\Gamma(\alpha)\Gamma(\beta)}x^{\alpha-1}(1-x)^{\beta-1}$ | $\frac{\alpha}{\alpha+\beta}$；$\frac{\alpha\beta}{(\alpha+\beta)^2(\alpha+\beta+1)}$ | 概率参数的先验 |
| $t_\nu(\mu,\sigma^2)$ | 见原书 | $\mu$；$\sigma^2\nu/(\nu-2)$ | 厚尾；$\nu=1$ 为 Cauchy |
| Weibull$(\alpha,\beta)$ | $\alpha\beta x^{\alpha-1}e^{-\beta x^\alpha}$ | — | $S(t)=e^{-\beta t^\alpha}$ |

**参数化陷阱**：本书的 Gamma 写成 $f(x)=\beta^\alpha x^{\alpha-1}e^{-\beta x}/\Gamma(\alpha)$，均值 $\alpha/\beta$。这里的 $\beta$ 是**率参数**（rate），不是尺度参数；尺度参数应是 $1/\beta$。Weibull 同理：$S(t)=e^{-\beta t^\alpha}$ 中 $\beta$ 是率，尺度是 $\beta^{-1/\alpha}$。R 的 `rgamma(shape, rate)` 用 rate，`rweibull(shape, scale)` 用 scale；混用会让数值差一个幂次。

**变量变换**：若 $Y=g(X)$，$g$ 单调、反函数可导，则

$$f_Y(y)=f_X\{g^{-1}(y)\}\left|\frac{\mathrm{d}g^{-1}(y)}{\mathrm{d}y}\right|.$$

### 3.1.2 多元分布

对双变量 $(X,Y)$，联合密度 $f(x,y)$ 满足 $P\{(X,Y)\in A\}=\iint_A f(x,y)\,\mathrm{d}x\mathrm{d}y$。边际密度 $f_X(x)=\int f(x,y)\,\mathrm{d}y$；条件密度

$$f(y\mid x)=\frac{f(x,y)}{f(x)}.$$

若 $f(x,y)=f_X(x)f_Y(y)$，则独立，且 $f(y\mid x)=f_Y(y)$。协方差与相关系数：

$$\operatorname{Cov}(X,Y)=\mathrm{E}(XY)-\mathrm{E}(X)\mathrm{E}(Y),\qquad
\rho=\frac{\operatorname{Cov}(X,Y)}{\sqrt{\operatorname{Var}(X)\operatorname{Var}(Y)}}.$$

全期望与全方差公式：

$$\mathrm{E}(X)=\mathrm{E}\{\mathrm{E}(X\mid Y)\},\qquad
\operatorname{Var}(X)=\mathrm{E}\{\operatorname{Var}(X\mid Y)\}+\operatorname{Var}\{\mathrm{E}(X\mid Y)\}.$$

第二项是“组间变异”，第一项是“组内变异”；随机效应模型与 Meta 分析都靠这个分解。

若 $X,Y$ 独立，$Z=X+Y$ 的密度为卷积

$$f_Z(z)=\int f_X(x)f_Y(z-x)\,\mathrm{d}x.$$

比较两个独立随机变量时，

$$P(X>Y)=\int_{-\infty}^{\infty}f_X(x)F_Y(x)\,\mathrm{d}x.$$

这个量在随机化试验中直接对应“随机选一个试验组患者、一个对照组患者，前者优于后者的概率”，也是后面自适应随机化与优效性讨论的基础。

多元分布：

- **多项分布**：$K$ 个类别，$n$ 次试验，$P(\mathbf{x})=\frac{n!}{x_1!\cdots x_K!}p_1^{x_1}\cdots p_K^{x_K}$；每个边际是二项，类别间负相关。
- **多元正态** $N_K(\mu,\Sigma)$：密度含 $(\mathbf{x}-\mu)^{\top}\Sigma^{-1}(\mathbf{x}-\mu)$；线性变换仍正态，边际与条件仍正态。
- **Dirichlet** $Dir(\alpha_1,\ldots,\alpha_K)$：多项分布的共轭先验；$K=2$ 退化为 Beta。
- **Wishart / 逆 Wishart**：多元正态协方差矩阵的共轭先验；Wishart 是 Gamma 的多元对应。

### 3.1.3 Copula

Copula 把边际分布与相依结构分开。Sklar 定理：存在 Copula $C_\gamma$，使联合 cdf

$$H(x,y)=C_\gamma\{F(x),G(y)\},$$

其中 $F,G$ 是边际 cdf，$\gamma$ 是关联参数。高斯 Copula 取双变量正态 cdf $\Psi_\rho$：

$$C_\rho(u,v)=\Psi_\rho\{\Phi^{-1}(u),\Phi^{-1}(v)\}.$$

阿基米德 Copula 取生成元 $\eta_\gamma$：

$$H(x,y)=\eta_\gamma^{-1}[\eta_\gamma\{F(x)\}+\eta_\gamma\{G(y)\}].$$

常见生成元：Clayton $\eta(u)=u^{-\gamma}-1$；Gumbel $\eta(u)=(-\log u)^{1/\gamma}$；Frank $\eta(u)=-\log\{(e^{-\gamma u}-1)/(e^{-\gamma}-1)\}$。

**为什么临床试验关心 Copula**：毒性与疗效、两个生存时间、联合主要终点都可能相关；Copula 允许你先分别建模边际，再单独建模相依，不需要假设联合正态。第 9 章药物联合试验会用到 Clayton Copula。

> **原书笔误**：Frank Copula 的生成元写成 $e^{-\alpha u}$，但联合分布用 $\gamma$；应统一为 $\gamma$。

### 3.1.4 随机变量序列的收敛

三种收敛：

1. **依概率收敛** $X_n\xrightarrow{P}X$：对任意 $\epsilon>0$，$\lim_{n\to\infty}P(|X_n-X|<\epsilon)=1$。
2. **几乎必然收敛** $X_n\xrightarrow{a.s.}X$：$P(\lim_{n\to\infty}|X_n-X|<\epsilon)=1$。
3. **依分布收敛** $X_n\xrightarrow{D}X$：$F_{X_n}(x)\to F_X(x)$ 在所有连续点成立。

关系：几乎必然收敛 ⇒ 依概率收敛 ⇒ 依分布收敛；反之不成立。

**弱大数定律**：i.i.d.、$\mathrm{E}(X_i)=\mu$，则 $\bar X_n\xrightarrow{P}\mu$。**强大数定律**把结论加强为几乎必然。**连续映射定理**：$X_n\xrightarrow{P}X$，$g$ 连续，则 $g(X_n)\xrightarrow{P}g(X)$。

**Slutsky 定理**：$X_n\xrightarrow{D}X$，$Y_n\xrightarrow{P}a$（常数），则

$$X_nY_n\xrightarrow{D}aX,\qquad X_n+Y_n\xrightarrow{D}X+a.$$

**中心极限定理**：i.i.d.、均值 $\mu$、方差 $\sigma^2$，则

$$\sqrt{n}\left(\frac{\bar X_n-\mu}{\sigma}\right)\xrightarrow{D}N(0,1).$$

**Delta 方法**：若 $\sqrt{n}(\bar X_n-\mu)\xrightarrow{D}N(0,\sigma^2)$，$g'(\mu)\neq0$，则

$$\sqrt{n}\{g(\bar X_n)-g(\mu)\}\xrightarrow{D}N(0,\sigma^2\{g'(\mu)\}^2).$$

若 $g'(\mu)=0$、$g''(\mu)\neq0$，则

$$n\{g(\bar X_n)-g(\mu)\}\xrightarrow{D}\frac{\sigma^2g''(\mu)}{2}\chi_1^2.$$

**用途**：MLE 的渐近正态、对数优势比的 SE、样本量公式、变换后的置信区间，全靠这一组工具。例：$\hat p$ 的 SE 为 $\sqrt{\hat p(1-\hat p)/n}$；$\log\{\hat p/(1-\hat p)\}$ 的 SE 用 Delta 方法为 $1/\sqrt{n\hat p(1-\hat p)}$。

---

## 3.2 频率学派方法

### 3.2.1 极大似然估计

设 $Y$ 的密度为 $f(y\mid\theta)$，样本 $\mathbf{y}=(y_1,\ldots,y_n)$，似然

$$L(\theta)=\prod_{i=1}^n f(y_i\mid\theta).$$

MLE 极大化 $L$ 或 $\log L$。得分函数

$$\mathbf{U}_n(\theta)=\frac{\partial\log L(\theta)}{\partial\theta}
=\sum_{i=1}^n\frac{\partial\log f(y_i\mid\theta)}{\partial\theta},\tag{3.2}$$

MLE 解 $\mathbf{U}_n(\hat\theta)=0$。观测信息

$$\mathbf{I}_n(\theta)=-\frac{\partial^2\log L(\theta)}{\partial\theta\partial\theta^{\top}},$$

Fisher 信息

$$\mathcal{I}(\theta)=-n\mathrm{E}\left\{\frac{\partial^2\log f(Y\mid\theta)}{\partial\theta\partial\theta^{\top}}\right\}.$$

Newton–Raphson 迭代：

$$\hat\theta_{(k)}=\hat\theta_{(k-1)}
-\left\{\frac{\partial\mathbf{U}_n(\theta)}{\partial\theta^{\top}}\right\}^{-1}
\mathbf{U}_n(\hat\theta_{(k-1)}).\tag{3.3}$$

用期望信息替代观测信息就是 Fisher scoring。

**渐近性质**（正则条件下）：$\hat\theta$ 相合、渐近正态，

$$\sqrt{n}(\hat\theta-\theta_0)\xrightarrow{D}N(0,\mathcal{I}^{-1}(\theta_0)),$$

且渐近有效（达到 Cramér–Rao 下界）。正则条件包括：参数空间开、密度对参数可微、支撑不依赖参数、信息正定等。有限样本下这些性质不一定成立；小样本、边界参数、弱识别时要用精确方法或模拟。

**二项例子**：$Y\sim Bin(n,p)$，$L(p)\propto p^y(1-p)^{n-y}$，得分 $y/p-(n-y)/(1-p)=0$，得 $\hat p=y/n$；$\operatorname{Var}(\hat p)=p(1-p)/n$。

### 3.2.2 矩方法

用样本矩匹配总体矩。$\nu$ 个未知参数需要 $\nu$ 个方程：

$$\frac1n\sum_{i=1}^n y_i^k=\mathrm{E}(Y^k),\qquad k=1,\ldots,\nu.$$

正态例子：$\hat\mu=\bar y$，$\hat\sigma^2=\frac1n\sum(y_i-\bar y)^2$。注意分母是 $n$，是有偏的；无偏估计用 $n-1$。MLE 与矩估计在正态下相同（$\sigma^2$ 的 MLE 也用 $n$），但一般不同。

### 3.2.3 广义矩方法

GMM 从估计方程出发，不要求写出完整似然。样本矩

$$\mathbf{U}_n(\theta)=\frac1n\sum_{i=1}^n\mathbf{u}_i(\theta),$$

GMM 极小化

$$Q_n(\theta)=n\mathbf{U}_n^{\top}(\theta)\Sigma_n^{-1}(\theta)\mathbf{U}_n(\theta),$$

其中 $\Sigma_n$ 是 $\mathbf{u}_i$ 的经验协方差。两步法：先给初值估 $\Sigma_n$，再固定 $\Sigma_n$ 极小化 $Q_n$，迭代到收敛。正则条件下 $\hat\theta$ 相合、渐近正态，$Q_n(\hat\theta)$ 渐近卡方。

**什么时候用 GMM**：似然难写（复杂删失、测量误差、工具变量），但矩条件可得；矩条件个数多于参数个数时，GMM 提供过度识别检验。代价是效率可能低于正确设定的 MLE，且对矩条件选择敏感。

### 3.2.4 置信区间

置信区间用枢轴量构造。正态均值、$\sigma$ 已知：

$$\sqrt{n}\left(\frac{\bar y-\mu}{\sigma}\right)\sim N(0,1),$$

所以

$$\left[\bar y-z_{\alpha/2}\frac{\sigma}{\sqrt n},\ \bar y+z_{\alpha/2}\frac{\sigma}{\sqrt n}\right].$$

$\sigma$ 未知时用 $s_n$ 与 $t_{n-1,\alpha/2}$。

**二项比例**：$\hat p=y/n$，Wald 区间

$$\hat p\pm z_{\alpha/2}\sqrt{\frac{\hat p(1-\hat p)}{n}}.$$

例 3.2：$n=65$，$y=13$，$\hat p=0.2$，$\widehat{\mathrm{SE}}\approx0.05$，Wald 95% 区间为

$$[0.2-1.96\times0.0496,\ 0.2+1.96\times0.0496]=[0.103,0.297]\approx[0.1,0.3].$$

**原书这里印成 $[0.1,0.2]$，是错的**；图 3.1 的横轴也画到 0.4，区间上界在 0.3 附近。正确区间的上界 0.297 仍略小于 0.3，所以“上界小于 0.3 就停止”的无效性规则在这个例子中会触发停止，但数值不是 0.2。

Wald 区间在 $\hat p$ 接近 0 或 1、$n$ 小时表现差，可能超出 $[0,1]$。更好的选择：Wilson score 区间、Clopper–Pearson 精确区间。R 的 `prop.test`（默认带连续性校正）与 `binom.test` 分别给近似与精确区间；本例 Wilson 约 $[0.121,0.313]$，Clopper–Pearson 约 $[0.111,0.318]$（实际数值见复现记录）。

**解释**：95% 置信区间不是“参数有 95% 概率落在里面”。参数固定，区间随机；重复抽样大量次数，约 95% 的区间覆盖真值。对已经算出的一个区间，要么覆盖，要么不覆盖，没有 95% 的概率可言。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.1　置信区间与可信区间：重复实验的覆盖率（教程图）</p>
    <p class="viz-sub">固定真应答率、样本量与先验强度，重复 400 次试验；每行是一条 95% 区间。实线为 Wald 置信区间，虚线为 Beta 后验的可信区间。教学模拟，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v31-p">真应答率 $p$ <output id="v31-p-out">0.20</output></label>
        <input type="range" id="v31-p" min="0.1" max="0.8" step="0.01" value="0.2"></div>
      <div class="ctl"><label for="v31-n">样本量 $n$ <output id="v31-n-out">65</output></label>
        <input type="range" id="v31-n" min="20" max="200" step="5" value="65"></div>
      <div class="ctl"><label for="v31-m">先验强度 $m$（Beta$(m/2,m/2)$）<output id="v31-m-out">4</output></label>
        <input type="range" id="v31-m" min="2" max="40" step="2" value="4"></div>
    </div>
    <div id="fig31"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Wald 置信区间</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>贝叶斯可信区间</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>真值 $p$</span>
    </div>
    <div class="viz-readout" id="readout31"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig31");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var pIn = document.getElementById("v31-p"), nIn = document.getElementById("v31-n"), mIn = document.getElementById("v31-m");
    var pOut = document.getElementById("v31-p-out"), nOut = document.getElementById("v31-n-out"), mOut = document.getElementById("v31-m-out");
    var out = document.getElementById("readout31");
    function draw() {
      var p = +pIn.value, n = +nIn.value, m = +mIn.value, a = m / 2, b = m / 2;
      pOut.textContent = p.toFixed(2); nOut.textContent = n; mOut.textContent = m;
      var rng = C.mulberry32(20260301 + Math.round(p * 100) * 7 + n * 13 + m * 17);
      var reps = 400, coverW = 0, coverB = 0, lenW = 0, lenB = 0, rows = [];
      for (var r = 0; r < reps; r++) {
        var y = C.rbinom(rng, n, p), ph = y / n;
        var se = Math.sqrt(ph * (1 - ph) / n);
        var loW = Math.max(0, ph - 1.96 * se), hiW = Math.min(1, ph + 1.96 * se);
        var loB = C.qbeta(0.025, a + y, b + n - y), hiB = C.qbeta(0.975, a + y, b + n - y);
        if (p >= loW && p <= hiW) coverW++;
        if (p >= loB && p <= hiB) coverB++;
        lenW += hiW - loW; lenB += hiB - loB;
        if (r < 30) rows.push({ loW: loW, hiW: hiW, loB: loB, hiB: hiB });
      }
      var chart = new C.Chart(host, {
        height: 330, xLabel: "应答率 p", yLabel: "模拟试验（前 30 次）",
        xDomain: [0, 1], yDomain: [0, 30], yTickValues: [], yTicks: 0
      });
      chart.setScales([0, 1], [0, 30]).axes();
      chart.vline(p, { color: "var(--ink-3)", dash: "3 4" });
      rows.forEach(function (row, i) {
        var yy = 29 - i;
        chart.line([[row.loW, yy + 0.14], [row.hiW, yy + 0.14]], { color: "var(--series-1)", width: 4, opacity: 0.78 });
        chart.line([[row.loB, yy - 0.14], [row.hiB, yy - 0.14]], { color: "var(--series-3)", width: 4, opacity: 0.78 });
      });
      out.innerHTML = "400 次模拟：Wald 覆盖率 " + C.pct(coverW / reps, 1) +
        "，平均长度 " + C.fmt(lenW / reps, 3) + "；可信区间覆盖率 " + C.pct(coverB / reps, 1) +
        "，平均长度 " + C.fmt(lenB / reps, 3) + "。<br>先验均值固定 0.5；当真值偏离 0.5 且先验强度 $m$ 很大时，可信区间的覆盖率会明显低于 95%。";
    }
    pIn.oninput = nIn.oninput = mIn.oninput = draw; draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读**：先把 $m$ 拉到 4（弱先验），红蓝覆盖率都接近 95%；再把真值调到 0.2、$m$ 拉到 40，蓝线整体向 0.5 收缩，覆盖率掉到 70% 以下。结论不是“贝叶斯不好”，而是：**可信区间的 95% 是后验概率，不是重复抽样覆盖率；先验错了，覆盖率没有保证**。

### 3.2.5 假设检验

原假设 $H_0$ 与备择假设 $H_1$。简单假设指定单点，复合假设指定集合；单侧检验只在一个方向拒绝，双侧在两个方向拒绝。

两类错误：

| | $H_0$ 为真 | $H_1$ 为真 |
|---|---|---|
| 接受 $H_0$ | 正确 | Ⅱ 类错误（$\beta$） |
| 拒绝 $H_0$ | Ⅰ 类错误（$\alpha$） | 正确（功效 $1-\beta$） |

p 值：在 $H_0$ 为真时，获得与观测同等极端或更极端数据的概率。p 值小，反对 $H_0$ 的证据强；p 值小于显著性水平则拒绝。

**例 3.3**：正态样本，$\sigma^2$ 未知，检验 $H_0:\mu=0$ vs $H_1:\mu\neq0$。统计量

$$T_n=\frac{\sqrt n\,\bar y_n}{s_n}\sim t_{n-1}\quad(H_0).$$

**例 3.4**：$\theta$ 为 $\nu$ 维，$H_0:\theta=\theta_0$。三个渐近等价统计量：

- Wald：$(\hat\theta-\theta_0)^{\top}\mathbf{I}_n(\hat\theta)(\hat\theta-\theta_0)$；
- 似然比：$-2\{\log L(\theta_0)-\log L(\hat\theta)\}$；
- Rao 得分：$\mathbf{U}_n^{\top}(\theta_0)\mathbf{I}_n^{-1}(\theta_0)\mathbf{U}_n(\theta_0)$。

在 $H_0$ 下都渐近 $\chi^2_\nu$。三者对小样本可能给出不同 p 值；Wald 对参数化敏感，LRT 通常更稳健但需拟合全模型，Rao 只需零模型。

**p 值的分布**：对连续检验统计量，若 $H_0$ 为真且检验水平精确，则

$$P(p\text{-value}\le\alpha\mid H_0)=\alpha,$$

即 p 值 $\sim Unif(0,1)$。对离散数据，p 值只是**随机地大于等于**均匀分布（保守），所以“p 值均匀”不能无条件使用。

**p 值不是**：$P(H_0\mid D)$；不是效应大小；不是重复实验成功的概率。贝叶斯后验概率与 p 值回答的是不同问题，不能直接互换。

### 3.2.6 广义线性模型与准似然

GLM 由三部分组成：随机成分（指数族）、线性预测子 $\eta_i=\beta^{\top}Z_i$、链接函数 $g(\mu_i)=\eta_i$。

- 连续：$y_i=\beta^{\top}Z_i+\epsilon_i$，$\epsilon_i\sim N(0,\sigma^2)$；恒等链接。
- 二分类：$\operatorname{logit}(p_i)=\beta^{\top}Z_i$；logit 链接。
- 计数：$\log(\mu_i)=\beta^{\top}Z_i$；log 链接。

线性模型的得分：

$$\mathbf{U}_n(\beta)=\sum_{i=1}^nZ_i(y_i-\beta^{\top}Z_i),$$

有闭式解

$$\hat\beta=\left(\sum Z_iZ_i^{\top}\right)^{-1}\sum Z_iy_i.$$

Logistic 的得分：

$$\mathbf{U}_n(\beta)=\sum_{i=1}^nZ_i\left\{y_i-\frac{e^{\beta^{\top}Z_i}}{1+e^{\beta^{\top}Z_i}}\right\},$$

无闭式解，用 Newton–Raphson / IRLS。Poisson 的得分：

$$\mathbf{U}_n(\beta)=\sum_{i=1}^nZ_i\{y_i-e^{\beta^{\top}Z_i}\}.$$

其他链接：互补 log-log $\log\{-\log(\cdot)\}$、probit $\Phi^{-1}(\cdot)$。

**准似然**：只指定均值与方差，不指定完整分布，估计方程

$$\sum_{i=1}^n\frac{\partial\mu_i}{\partial\beta}V_i^{-1}(y_i-\mu_i)=0.$$

**GEE**：纵向/聚类数据中，边际均值 $\eta(\mu_{ik})=\beta^{\top}Z_{ik}$，工作相关矩阵 $C_i$，协方差 $V_i=\Gamma_i^{1/2}C_i\Gamma_i^{1/2}$，估计方程

$$\sum_{i=1}^n\left(\frac{\partial\mu_i}{\partial\beta}\right)^{\top}V_i^{-1}(y_i-\mu_i)=0.\tag{3.4}$$

即使 $C_i$ 设错，$\hat\beta$ 仍相合、渐近正态，方差用三明治（稳健）估计。GEE 的 $\beta$ 是**群体平均**效应；随机效应模型的 $\beta$ 是**受试者特定**效应。对非线性链接，两者不可互换：logistic 的群体平均 OR 通常比条件 OR 更接近 1。

### 3.2.7 随机效应模型

线性随机效应模型：

$$y_{ik}=\beta^{\top}Z_{ik}+b_i^{\top}X_{ik}+\epsilon_{ik},\tag{3.5}$$

$b_i\sim N(0,G)$，$\epsilon_i\sim N(0,R)$，$b_i$ 与 $\epsilon_i$ 独立。写成矩阵：

$$y_i=Z_i\beta+X_ib_i+\epsilon_i,\qquad \Sigma_i=X_iGX_i^{\top}+R.$$

给定 $\Sigma_i$，$\beta$ 的 GLS/MLE：

$$\hat\beta=\sum_{i=1}^n(Z_i^{\top}\Sigma_i^{-1}Z_i)^{-1}Z_i^{\top}\Sigma_i^{-1}y_i.$$

实践中在 $\beta$ 的 GLS 与方差分量的残差极大似然（REML）之间迭代。REML 通常优于普通 MLE，因为后者低估方差分量。

---

## 3.3 生存分析

### 3.3.1 Kaplan–Meier 估计量

生存数据常右删失：观测 $X_i=\min(T_i,C_i)$，$\Delta_i=I(T_i\le C_i)$，假定 $T_i\perp C_i$（独立删失）。风险函数

$$\lambda(t)=\lim_{\delta\to0}\frac{P(t\le T<t+\delta\mid T\ge t)}{\delta},$$

累积风险 $\Lambda(t)=\int_0^t\lambda(u)\,\mathrm{d}u$，且 $S(t)=\exp\{-\Lambda(t)\}$、$\lambda(t)=f(t)/S(t)$。

KM 估计量：

$$\hat S(t)=\prod_{i:X_i\le t}\left(1-\frac{D_i}{R_i}\right),\tag{3.6}$$

$D_i$ 是时刻 $X_i$ 的事件数，$R_i$ 是紧邻 $X_i$ 前的风险人数。Greenwood 方差：

$$\widehat{\operatorname{Var}}\{\hat S(t)\}=\hat S^2(t)\sum_{i:X_i\le t}\frac{D_i}{R_i(R_i-D_i)}.$$

KM 是非增阶梯函数，只在事件时间跳跃；删失只减少风险集，不改变阶梯高度。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.2　Kaplan–Meier 曲线、删失与 log-rank 检验（教学模拟）</p>
    <p class="viz-sub">两组指数生存时间，按风险比生成；圆圈为删失。拖动风险比、每组样本量与删失比例，观察曲线分离与 log-rank p 值。教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v32-hr">风险比 HR <output id="v32-hr-out">0.60</output></label>
        <input type="range" id="v32-hr" min="0.4" max="1.6" step="0.05" value="0.6"></div>
      <div class="ctl"><label for="v32-n">每组样本量 <output id="v32-n-out">60</output></label>
        <input type="range" id="v32-n" min="30" max="150" step="10" value="60"></div>
      <div class="ctl"><label for="v32-c">删失比例 <output id="v32-c-out">0.25</output></label>
        <input type="range" id="v32-c" min="0" max="0.5" step="0.05" value="0.25"></div>
    </div>
    <div id="fig32"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>对照组</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>试验组</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>删失</span>
    </div>
    <div class="viz-readout" id="readout32"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig32");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var hrIn = document.getElementById("v32-hr"), nIn = document.getElementById("v32-n"), cIn = document.getElementById("v32-c");
    var hrOut = document.getElementById("v32-hr-out"), nOut = document.getElementById("v32-n-out"), cOut = document.getElementById("v32-c-out");
    var out = document.getElementById("readout32");
    function km(arr) {
      var times = [];
      arr.forEach(function (d) { if (times.indexOf(d.t) < 0) times.push(d.t); });
      times.sort(function (a, b) { return a - b; });
      var s = 1, curve = [[0, 1]], cens = [];
      times.forEach(function (t) {
        var atRisk = 0, events = 0, drop = 0;
        arr.forEach(function (d) { if (d.t >= t) atRisk++; if (d.t === t && d.delta === 1) events++; if (d.t === t && d.delta === 0) drop++; });
        if (events > 0) { s *= 1 - events / atRisk; curve.push([t, s]); }
        if (drop > 0 && s > 0.001) cens.push([t, s]);
      });
      return { curve: curve, cens: cens };
    }
    function med(curve) {
      for (var i = 0; i < curve.length; i++) if (curve[i][1] <= 0.5) return curve[i][0];
      return null;
    }
    function draw() {
      var hr = +hrIn.value, n = +nIn.value, censRate = +cIn.value;
      hrOut.textContent = hr.toFixed(2); nOut.textContent = n; cOut.textContent = censRate.toFixed(2);
      var rng = C.mulberry32(4242 + Math.round(hr * 100) * 3 + n * 7 + Math.round(censRate * 100) * 11);
      var rate0 = Math.log(2) / 12, rate1 = rate0 * hr, groups = [[], []];
      for (var g = 0; g < 2; g++) {
        for (var i = 0; i < n; i++) {
          var T = -Math.log(1 - rng()) / (g === 0 ? rate0 : rate1);
          var cens = rng() < censRate;
          var Ct = cens ? T * (0.2 + 0.7 * rng()) : Infinity;
          groups[g].push({ t: Math.min(T, Ct), delta: T <= Ct ? 1 : 0 });
        }
      }
      var k0 = km(groups[0]), k1 = km(groups[1]), tmax = 0;
      groups[0].concat(groups[1]).forEach(function (d) { if (d.t > tmax) tmax = d.t; });
      tmax = Math.max(24, Math.ceil(tmax / 6) * 6);
      var chart = new C.Chart(host, {
        height: 320, xLabel: "时间（月）", yLabel: "生存概率",
        xDomain: [0, tmax], yDomain: [0, 1],
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0, tmax], [0, 1]).axes();
      chart.step(k0.curve, { color: "var(--series-1)", width: 2.4 });
      chart.step(k1.curve, { color: "var(--series-3)", width: 2.4 });
      chart.dots(k0.cens, { color: "var(--ink-3)", r: 3, ring: false });
      chart.dots(k1.cens, { color: "var(--ink-3)", r: 3, ring: false });
      var times = [];
      groups[0].concat(groups[1]).forEach(function (d) { if (d.delta === 1 && times.indexOf(d.t) < 0) times.push(d.t); });
      times.sort(function (a, b) { return a - b; });
      var O1 = 0, E1 = 0, V = 0;
      times.forEach(function (t) {
        var n1 = 0, n2 = 0, d1 = 0, d2 = 0;
        groups[0].forEach(function (d) { if (d.t >= t) n1++; if (d.t === t && d.delta === 1) d1++; });
        groups[1].forEach(function (d) { if (d.t >= t) n2++; if (d.t === t && d.delta === 1) d2++; });
        var d = d1 + d2, N = n1 + n2;
        if (d > 0 && N > 1) {
          O1 += d1; E1 += d * n1 / N;
          V += n1 * n2 * d * (N - d) / (N * N * (N - 1));
        }
      });
      var z = V > 0 ? (O1 - E1) / Math.sqrt(V) : 0;
      var p = 2 * (1 - C.pnorm(Math.abs(z)));
      var m0 = med(k0.curve), m1 = med(k1.curve);
      out.innerHTML = "对照组中位生存 " + (m0 === null ? "未达到" : C.fmt(m0, 1) + " 月") +
        "，试验组 " + (m1 === null ? "未达到" : C.fmt(m1, 1) + " 月") +
        "；log-rank $z$ = " + C.fmt(z, 2) + "，$p$ = " + C.fmt(p, 4) +
        "。<br>删失用圆圈标在曲线上；删失比例越高，曲线尾部越不稳定，置信带越宽（本图未画带）。";
    }
    hrIn.oninput = nIn.oninput = cIn.oninput = draw; draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读**：先固定 HR=0.6、n=60，把删失从 0 拉到 0.5，看曲线尾部如何变短、圆圈如何增多；再把 HR 拉到 1.0，看两条曲线重合、p 值变大。注意：p 值同时受 HR、样本量与删失影响；HR 是效应量，p 值是“效应 + 信息量”的合并。

### 3.3.2 对数秩检验

两样本 $H_0:S_1(t)=S_2(t)$ 对所有 $t$。把互异失效时间排序 $t_1<\cdots<t_m$，在每个 $t_i$ 构造 2×2 表：

| | 组 1 | 组 2 | 合计 |
|---|---|---|---|
| 失效 | $D_{1i}$ | $D_{2i}$ | $D_i$ |
| 存活 | $R_{1i}-D_{1i}$ | $R_{2i}-D_{2i}$ | $R_i-D_i$ |
| 风险 | $R_{1i}$ | $R_{2i}$ | $R_i$ |

在 $H_0$ 下，$D_{1i}\sim Hypergeometric(R_i,R_{1i},D_i)$，

$$\mathrm{E}(D_{1i})=\frac{R_{1i}D_i}{R_i},\qquad
V_i=\frac{R_{1i}R_{2i}D_i(R_i-D_i)}{R_i^2(R_i-1)}.$$

检验统计量

$$T_n=\frac{\sum_i(D_{1i}-R_{1i}D_i/R_i)}{\sqrt{\sum_iV_i}}\xrightarrow{D}N(0,1).$$

平方后为 $\chi^2_1$。log-rank 对早期与晚期差异赋予不同权重；它最敏感于比例风险备择。若曲线交叉，log-rank 可能不显著，应看 KM 图或使用加权 log-rank（Peto–Prentice 等）。

### 3.3.3 比例风险模型

Cox 模型：

$$\lambda(t\mid Z_i)=\lambda_0(t)\exp(\beta^{\top}Z_i),\tag{3.7}$$

$\lambda_0(t)$ 未指定，是半参数模型。$\exp(\beta_j)$ 是协变量 $Z_j$ 每增加一个单位的风向比，假定不随时间变化。

偏似然：

$$L_p(\beta)=\prod_{i=1}^n\left\{\frac{\exp(\beta^{\top}Z_i)}{\sum_{j\in\mathcal{R}(X_i)}\exp(\beta^{\top}Z_j)}\right\}^{\Delta_i},$$

其中 $\mathcal{R}(t)=\{j:X_j\ge t\}$ 是风险集。得分

$$\mathbf{U}_n(\beta)=\sum_{i=1}^n\Delta_i\left\{Z_i-\frac{\sum_{j\in\mathcal{R}(X_i)}Z_je^{\beta^{\top}Z_j}}{\sum_{j\in\mathcal{R}(X_i)}e^{\beta^{\top}Z_j}}\right\},\tag{3.8}$$

MLE 解 $\mathbf{U}_n(\beta)=0$。基线累积风险的 Breslow 估计：

$$\hat\Lambda_0(t,\beta)=\int_0^t\frac{\sum_i\mathrm{d}N_i(u)}{\sum_iY_i(u)e^{\beta^{\top}Z_i}}.$$

**比例风险假定**要检验：Schoenfeld 残差、log(-log KM) 平行、时变系数。若假定不成立，HR 只是一个时间平均，解释要谨慎。

### 3.3.4 治愈率模型

总体中有一部分人永远不会经历事件（治愈/不易感）。混合治愈模型：

$$S_{\mathrm{pop}}(t\mid Z_i)=1-\theta(Z_i)+\theta(Z_i)S(t),$$

其中 $1-\theta(Z_i)$ 是治愈比例，$\theta(Z_i)=\operatorname{logit}^{-1}(\beta^{\top}Z_i)$。另一种“促进时间”模型：

$$S_{\mathrm{pop}}(t\mid Z_i)=\exp\{-\theta(Z_i)F(t)\},\tag{3.9}$$

$\theta(Z_i)=e^{\beta^{\top}Z_i}$，$F(t)$ 是基线累积分布；治愈率 $\lim_{t\to\infty}S_{\mathrm{pop}}(t\mid Z_i)=e^{-\theta(Z_i)}$，总体风险 $\lambda_{\mathrm{pop}}(t\mid Z_i)=\theta(Z_i)f(t)$。治愈模型用于长期随访中生存曲线出现平台的情形；普通 Cox 会把平台误读为“风险持续存在但很小”。

---

## 3.4 贝叶斯方法

### 3.4.1 贝叶斯定理与后验

事件形式：

$$P(A\mid B)=\frac{P(B\mid A)P(A)}{P(B)}.$$

划分形式：若 $\{A_1,\ldots,A_m\}$ 是 $\Omega$ 的划分，

$$P(A_i\mid B)=\frac{P(B\mid A_i)P(A_i)}{\sum_jP(B\mid A_j)P(A_j)}.$$

推断形式：先验 $p(\theta)$，似然 $L(\mathbf{y}\mid\theta)$，后验

$$p(\theta\mid\mathbf{y})=\frac{L(\mathbf{y}\mid\theta)p(\theta)}{\int L(\mathbf{y}\mid\theta)p(\theta)\,\mathrm{d}\theta}\propto L(\mathbf{y}\mid\theta)p(\theta).$$

后验预测：

$$f(\tilde y\mid\mathbf{y})=\int f(\tilde y\mid\theta)p(\theta\mid\mathbf{y})\,\mathrm{d}\theta.$$

**贝叶斯范式**：数据固定，参数随机；先验代表试验前的不确定性；后验代表更新后的不确定性。**频率学派范式**：参数固定，数据随机；概率是重复抽样下的频率。

### 3.4.2 例 3.5：似然原理与 p 值的抽样方案依赖

一枚硬币抛 12 次，9 正 3 反，检验 $H_0:\theta=0.5$ vs $H_1:\theta>0.5$。

**二项抽样**（固定 12 次，数正面数）：

$$L_1(\theta)=\binom{12}{9}\theta^9(1-\theta)^3.$$

p 值

$$p_1=P(Y\ge9\mid\theta=0.5)=\sum_{y=9}^{12}\binom{12}{y}0.5^{12}\approx0.073.$$

**负二项抽样**（直到第 3 次反面，数正面数）：

$$L_2(\theta)=\binom{11}{9}\theta^9(1-\theta)^3.$$

p 值

$$p_2=P(Y\ge9\mid\theta=0.5)=\sum_{y=9}^{\infty}\binom{y+2}{y}0.5^{y+3}\approx0.033.$$

两个似然只差一个常数，$L_1\propto L_2$，所以**贝叶斯后验完全相同**；频率学派 p 值却从 0.073 变成 0.033，在 $\alpha=0.05$ 下一个不拒绝、一个拒绝。原因是频率学派推断依赖“如果重复实验会怎样”的抽样方案，而贝叶斯只依赖观测到的似然。这就是**似然原理**。

> **作者观点**：作者用这个例子说明贝叶斯不受抽样方案影响。**教学补充**：这不是说频率学派“错”。频率学派要控制的是特定抽样方案下的错误率；换方案就是换参考集，p 值当然可以不同。两套推断回答的问题不同，关键是预先声明方案并保持一致。

### 3.4.3 先验的获取与分类

先验来源：

- **专家意见**：问医生典型应答/毒性、各事件比例、最大无毒剂量、预测区间、中位生存等；把回答匹配到先验超参数。
- **历史数据**：因人群、入选标准、治疗与评估差异，历史患者与当前患者未必可交换；需要折减（放大先验方差、只取部分数据、幂先验、稳健先验）。

四类先验：

| 类型 | 含义 | 用途 |
|---|---|---|
| 非信息性 | 平坦/模糊，后验近似正比于似然 | 与频率学派比较 |
| 怀疑论 | 保守，把先验质量放在“无效”附近 | 监管视角 |
| 乐观 | 把先验质量放在“有效”附近 | 研究者视角 |
| 临床先验 | 多位专家先验的平均 | 降低个体主观性 |

**先验敏感性分析**是贝叶斯分析的必做项：至少报告非信息性先验与一两个有信息先验下的结论。若结论随先验大幅变化，说明数据信息不足，不能把后验当成“客观真相”。

### 3.4.4 共轭先验

Beta-二项：$\theta\sim Beta(\alpha,\beta)$，$y\mid\theta\sim Bin(n,\theta)$，则

$$\theta\mid y\sim Beta(\alpha+y,\beta+n-y).\tag{3.10}$$

$\alpha,\beta$ 可看作先验成功/失败数，$\alpha+\beta$ 是先验样本量。均匀先验 $Beta(1,1)$ 相当于加 1 成功 1 失败；后验均值

$$\frac{\alpha+y}{\alpha+\beta+n}=\frac{1+y}{2+n}.$$

**例 3.6**：$\theta\sim Beta(2,6)$，$n=25$，$y=15$，后验 $Beta(17,16)$。先验均值 $2/8=0.25$，后验均值 $17/33\approx0.515$；数据把分布向右推。

Dirichlet-多项：$\theta\sim Dir(\alpha_1,\ldots,\alpha_K)$，$\mathbf{y}\sim Mult(n,\theta)$，后验

$$\theta\mid\mathbf{y}\sim Dir(\alpha_1+y_1,\ldots,\alpha_K+y_K).$$

共轭的代价是先验族受限；好处是计算简单、超参数可解释、便于做敏感性分析。

### 3.4.5 贝叶斯广义矩方法

没有完整似然时，用 GMM 的二次型构造伪似然：

$$\widetilde L(\mathbf{y}\mid\theta)\propto\exp\left\{-\frac12Q_n(\theta)\right\},$$

伪后验

$$\widetilde p(\theta\mid\mathbf{y})\propto\widetilde L(\mathbf{y}\mid\theta)p(\theta).$$

它只依赖矩条件，因而对似然误设更稳健；代价是伪后验非标准、抽样困难，且矩条件选择会影响结论。第 9 章的联合试验会看到类似“用矩/伪似然绕开完整模型”的思路。

### 3.4.6 可信区间与 HPD

后验分布 $f(\theta\mid\mathbf{y})$，可信集 $A$ 的后验概率

$$P(\theta\in A\mid\mathbf{y})=\int_Af(\theta\mid\mathbf{y})\,\mathrm{d}\theta.$$

等尾 95% 可信区间：

$$\left[F^{-1}(0.025\mid\mathbf{y}),\ F^{-1}(0.975\mid\mathbf{y})\right].$$

HPD 区间：密度值不低于某个阈值 $\pi_\alpha$ 的区域，

$$A(\pi_\alpha)=\{\theta:f(\theta\mid\mathbf{y})\ge\pi_\alpha\},\qquad
\int_{A(\pi_\alpha)}f(\theta\mid\mathbf{y})\,\mathrm{d}\theta=1-\alpha.$$

若后验对称单峰，可信区间与 HPD 重合；若偏斜，HPD 更短，但不一定等尾。

**解释差异**：

- 95% 置信区间：重复抽样中 95% 的区间覆盖真值；参数固定，区间随机。
- 95% 可信区间：给定数据，参数落入区间的后验概率为 0.95；数据固定，参数随机。

图 3.1 已经展示：可信区间的 95% 是后验概率，不是频率覆盖；先验强且错时，覆盖会崩。

### 3.4.7 贝叶斯因子

模型 $M_0,M_1$，边际似然

$$P(D\mid M_k)=\int L(D\mid\theta_k,M_k)f(\theta_k\mid M_k)\,\mathrm{d}\theta_k.\tag{3.11}$$

后验模型概率

$$P(M_k\mid D)=\frac{P(D\mid M_k)P(M_k)}{\sum_jP(D\mid M_j)P(M_j)}.$$

Bayes 因子

$$BF_{1,0}=\frac{P(D\mid M_1)}{P(D\mid M_0)}
=\frac{P(M_1\mid D)/P(M_0\mid D)}{P(M_1)/P(M_0)}.$$

简单假设 $H_0:\theta=\theta_0$ vs $H_1:\theta=\theta_1$ 时，$BF_{1,0}$ 退化为似然比。证据等级（$\log_{10}BF$）：$0$–$0.5$ 不值一提；$0.5$–$1$ 实质；$1$–$2$ 强；$>2$ 决定性。

**注意**：BF 对先验很敏感，尤其是宽先验会惩罚复杂模型（Occam 因子）；不能把 BF 当成“客观的 p 值替代品”。Lindley 悖论：样本量很大时，一个固定的 $p<0.05$ 可能对应支持 $H_0$ 的 BF，因为大样本下微小偏离也会显著。

### 3.4.8 贝叶斯模型平均

$K$ 个候选模型，后验模型概率

$$P(M_k\mid D)=\frac{P(D\mid M_k)P(M_k)}{\sum_jP(D\mid M_j)P(M_j)}.$$

等先验时

$$P(M_k\mid D)=\frac{BF_{k,0}}{\sum_jBF_{j,0}}.$$

BMA 估计

$$\bar\theta=\sum_{k=1}^K\hat\theta_kP(M_k\mid D),$$

其中 $\hat\theta_k$ 是模型 $M_k$ 下的后验均值。BMA 把模型不确定性纳入推断：预测区间通常比单一模型更宽，参数估计向拟合好的模型收缩。代价是要枚举/抽样模型空间，且对先验模型概率敏感；第 4 章的 BMA-CRM 就是它在剂量探索中的应用。

### 3.4.9 贝叶斯层次模型

层次模型通过超参数在不同亚组/研究之间借用信息。例 3.7：五个治疗组应答率

$$y_k\mid\theta_k\sim Bin(n_k,\theta_k),\qquad
\theta_k\mid(\alpha,\beta)\sim Beta(\alpha,\beta),\qquad
\alpha,\beta\sim Ga(\xi,\xi).$$

联合后验

$$f(\theta_1,\ldots,\theta_5,\alpha,\beta\mid\mathbf{y})
\propto\left\{\prod_{k=1}^5L_k(y_k\mid\theta_k)f(\theta_k\mid\alpha,\beta)\right\}f(\alpha)f(\beta).$$

全条件：

$$\theta_k\mid(\alpha,\beta,\mathbf{y})\sim Beta(\alpha+y_k,\beta+n_k-y_k),$$

$\alpha,\beta$ 的全条件没有闭式解，需要 MCMC 或数值积分。$\xi$ 取小值（如 0.001）可诱导近似无信息先验；但要检查后验是否正常、是否对 $\xi$ 敏感。

** shrinkage**：某个亚组样本少，其 $\theta_k$ 会被拉向总体均值；样本多的亚组受影响小。这是“借力”的核心，也是层次模型在罕见亚组、联合试验、Meta 分析中流行的原因。

### 3.4.10 决策论

效用 $\mathcal U(r)$，损失 $\mathcal L(\theta,a)$。后验期望损失

$$\mathrm{E}\{\mathcal L(\theta,a)\mid\mathbf{y}\}=\int_\Theta\mathcal L(\theta,a)f(\theta\mid\mathbf{y})\,\mathrm{d}\theta,\tag{3.13}$$

最小化得贝叶斯行动。常见损失：

- 平方误差 $(\theta-a)^2$ → 后验均值；
- 绝对误差 $|\theta-a|$ → 后验中位数；
- 0-1 损失 → 后验众数（MAP）。

临床试验的决策不只是“均值估计”：还要把获益、毒性、成本、监管后果写进损失函数。第 4–7 章的停止规则、剂量推荐，本质都是后验决策。

---

## 3.5 马尔可夫链蒙特卡洛

### 3.5.1 逆变换抽样

若 $U\sim Unif(0,1)$，$F$ 是连续 cdf，则 $X=F^{-1}(U)$ 的 cdf 为 $F$。证明：$P(X\le x)=P(F^{-1}(U)\le x)=P(U\le F(x))=F(x)$。这是所有分布随机数生成的基础。

### 3.5.2 拒绝抽样

目标 $f$，提议 $g$，包络常数 $K$ 满足 $f(x)\le Kg(x)$。步骤：

1. 从 $g$ 抽 $x$，从 $Unif(0,1)$ 抽 $u$；
2. 若 $u\le f(x)/\{Kg(x)\}$ 接受，否则拒绝并重抽。

接受概率为 $1/K$；$K$ 越接近 1 越高效。拒绝抽样产生独立样本，但高维时 $K$ 可能极大，效率崩溃。

### 3.5.3 Gibbs 抽样

目标 $f(x_1,\ldots,x_K)$，全条件 $f(x_k\mid x_{-k})$ 可得。从初值出发，依次抽

$$x_1^{(t)}\sim f(x_1\mid x_2^{(t-1)},\ldots,x_K^{(t-1)}),$$
$$x_2^{(t)}\sim f(x_2\mid x_1^{(t)},x_3^{(t-1)},\ldots,x_K^{(t-1)}),$$
$$\vdots$$
$$x_K^{(t)}\sim f(x_K\mid x_1^{(t)},\ldots,x_{K-1}^{(t)}).$$

每次迭代只更新一个坐标，接受率恒为 1。温和条件下链的平稳分布就是目标联合分布。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.3　Gibbs 抽样：路径、样本与自相关（教学模拟）</p>
    <p class="viz-sub">目标为相关系数 $\rho$ 的二元标准正态；全条件为 $X\mid Y=y\sim N(\rho y,1-\rho^2)$、$Y\mid X=x\sim N(\rho x,1-\rho^2)$。浅线为前 300 步路径，点为预热后的样本。教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v33-rho">相关系数 $\rho$ <output id="v33-rho-out">0.70</output></label>
        <input type="range" id="v33-rho" min="0" max="0.9" step="0.05" value="0.7"></div>
      <div class="ctl"><label for="v33-it">迭代次数 <output id="v33-it-out">1000</output></label>
        <input type="range" id="v33-it" min="200" max="3000" step="100" value="1000"></div>
    </div>
    <div id="fig33"></div>
    <div class="viz-readout" id="readout33"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig33");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var rhoIn = document.getElementById("v33-rho"), itIn = document.getElementById("v33-it");
    var rhoOut = document.getElementById("v33-rho-out"), itOut = document.getElementById("v33-it-out");
    var out = document.getElementById("readout33");
    function draw() {
      var rho = +rhoIn.value, iters = +itIn.value;
      rhoOut.textContent = rho.toFixed(2); itOut.textContent = iters;
      var rng = C.mulberry32(777 + Math.round(rho * 100) * 5 + iters);
      var x = -2.5, y = 2.5, sd = Math.sqrt(1 - rho * rho), path = [], samples = [], xs = [];
      var burn = Math.floor(iters * 0.2);
      for (var i = 0; i < iters; i++) {
        x = rho * y + sd * C.rnorm(rng);
        y = rho * x + sd * C.rnorm(rng);
        if (i < 300) path.push([x, y]);
        if (i >= burn) { samples.push([x, y]); xs.push(x); }
      }
      var chart = new C.Chart(host, {
        height: 330, xLabel: "X", yLabel: "Y", xDomain: [-3, 3], yDomain: [-3, 3]
      });
      chart.setScales([-3, 3], [-3, 3]).axes();
      chart.line(path, { color: "var(--ink-3)", width: 1, opacity: 0.55 });
      chart.dots(samples, { color: "var(--series-1)", r: 1.8, ring: false });
      var sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0, n = samples.length;
      samples.forEach(function (p) { sx += p[0]; sy += p[1]; sxx += p[0] * p[0]; syy += p[1] * p[1]; sxy += p[0] * p[1]; });
      var mx = sx / n, my = sy / n;
      var vx = sxx / n - mx * mx, vy = syy / n - my * my, cxy = sxy / n - mx * my;
      var cor = cxy / Math.sqrt(vx * vy);
      var ac = 1;
      if (xs.length > 2) {
        var m = xs.reduce(function (a, b) { return a + b; }, 0) / xs.length;
        var num = 0, den = 0;
        for (var j = 0; j < xs.length; j++) { den += (xs[j] - m) * (xs[j] - m); if (j > 0) num += (xs[j] - m) * (xs[j - 1] - m); }
        ac = num / den;
      }
      out.innerHTML = "预热 " + burn + " 步，保留 " + n + " 个样本；样本均值 (" + C.fmt(mx, 2) + ", " + C.fmt(my, 2) +
        ")，样本相关系数 " + C.fmt(cor, 3) + "（真值 " + rho.toFixed(2) + "），$X$ 的滞后 1 自相关 " + C.fmt(ac, 2) +
        "。<br>$\\rho$ 越大，路径越沿对角线缓慢移动，自相关越高，所需迭代越多。";
    }
    rhoIn.oninput = itIn.oninput = draw; draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读**：$\rho=0$ 时路径像随机游走，样本近似独立；$\rho=0.9$ 时路径沿对角线缓慢爬行，滞后 1 自相关接近 0.8，1000 次迭代可能还没充分探索。增加迭代次数看样本相关系数是否稳定到真值；这就是“收敛诊断”的直觉。

### 3.5.4 Metropolis–Hastings

目标 $f(x)$，提议 $p(x,y)$。从 $x^{(i)}$ 生成 $y\sim p(x^{(i)},\cdot)$，以概率

$$\pi(x,y)=\min\left\{\frac{f(y)p(y,x)}{f(x)p(x,y)},1\right\}$$

接受 $y$，否则留在原处。重复得到马尔可夫链，平稳分布为 $f$。对称提议 $p(x,y)=p(y,x)$ 时，接受概率简化为 $\min\{f(y)/f(x),1\}$。

实践要点：

- 预热（burn-in）：丢弃前数百/数千次；
- 抽稀（thinning）：每隔若干次保留一个，减少自相关；
- 收敛诊断：轨迹图、Geweke、Gelman–Rubin、有效样本量；
- 接受率：随机游走 MH 在高维目标下约 23% 是常用经验，不是普适定律；独立提议、Gibbs、Hamiltonian Monte Carlo 的“最优接受率”不同。

---

## 3.6 小结：两套语言怎么分工

| 问题 | 频率学派 | 贝叶斯 |
|---|---|---|
| 参数是什么 | 固定未知常数 | 随机变量 |
| 概率指什么 | 重复抽样的频率 | 信念/不确定性 |
| 主要输出 | 估计、SE、CI、p 值 | 后验、可信区间、预测分布、BF |
| 先验信息 | 非正式（样本量假设、效应量） | 正式（先验分布） |
| 期中分析 | 需 α 消耗/成组序贯控制 | 后验决策自然，但需模拟校准 |
| 小样本 | 渐近近似可能不可靠 | 可借先验/层次信息 |
| 监管沟通 | 错误率控制成熟 | 先验敏感性与可重复性受审视 |

**作者观点**：早期试验用贝叶斯自适应更自然；确证性试验仍以频率学派的错误率控制为主。**领域共识**：两种方法不是互斥的，很多设计同时报告频率学派的 operating characteristics 与贝叶斯后验概率。**教学补充**：选择方法时先问“决策者需要什么保证”——是长期错误率，还是给定数据下的后验概率；再问“先验是否可信、是否可审计”。

---

## 案例：同一组 13/65 数据的两种报告

某 Ⅱ 期试验，65 名受试者中 13 例应答。

**频率学派报告**：

- $\hat p=13/65=0.200$；
- Wald 95% CI $[0.103,0.297]$；
- 若历史对照 $p_0=0.10$，单侧检验 $H_0:p\le0.10$ vs $H_1:p>0.10$：$z=(0.2-0.1)/\sqrt{0.1\times0.9/65}\approx2.81$，$p\approx0.0025$，拒绝 $H_0$；
- 若无效性规则是“95% CI 上界 <0.30 则停止”，本例上界 0.297，刚好触发停止。注意：这是在同一数据上既估计又决定，若反复查看，名义覆盖率不成立（第 6 章）。

**贝叶斯报告**（先验 $Beta(2,6)$，均值 0.25）：

- 后验 $Beta(15,58)$；
- 后验均值 $15/73=0.205$；
- 95% 等尾可信区间 $[0.122,0.305]$；
- 后验概率 $P(p>0.10\mid y)\approx0.995$（用 R 计算）。

**先验敏感性**：

| 先验 | 后验 | 后验均值 | 95% 可信区间 |
|---|---|---|---|
| $Beta(1,1)$ | $Beta(14,53)$ | 0.209 | $[0.121,0.313]$ |
| $Beta(2,6)$ | $Beta(15,58)$ | 0.205 | $[0.122,0.305]$ |
| $Beta(5,15)$ | $Beta(18,67)$ | 0.212 | $[0.132,0.304]$ |

三个先验下结论接近，说明数据信息占主导；若把先验换成 $Beta(50,50)$（均值 0.5、强度 100），后验会被拉向 0.5，可信区间明显上移。这就是为什么贝叶斯报告必须带敏感性分析。

## 练习

<div class="exercise">
<div class="ex-num">练习 3.1　卷积与 $P(X>Y)$</div>
<p>设 $X,Y$ 独立，密度分别为 $f_X,f_Y$。证明 $Z=X+Y$ 的密度为 $f_Z(z)=\int f_X(x)f_Y(z-x)\,\mathrm{d}x$，并证明 $P(X>Y)=\int f_X(x)F_Y(x)\,\mathrm{d}x$。</p>
<details><summary>展开答案</summary>
<div><p>卷积：$F_Z(z)=P(X+Y\le z)=\iint_{x+y\le z}f_X(x)f_Y(y)\,\mathrm{d}y\mathrm{d}x=\int f_X(x)\left\{\int_{-\infty}^{z-x}f_Y(y)\,\mathrm{d}y\right\}\mathrm{d}x=\int f_X(x)F_Y(z-x)\,\mathrm{d}x$。对 $z$ 求导，得 $f_Z(z)=\int f_X(x)f_Y(z-x)\,\mathrm{d}x$。第二式：$P(X>Y)=\iint_{x>y}f_X(x)f_Y(y)\,\mathrm{d}y\mathrm{d}x=\int f_X(x)\left\{\int_{-\infty}^{x}f_Y(y)\,\mathrm{d}y\right\}\mathrm{d}x=\int f_X(x)F_Y(x)\,\mathrm{d}x$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.2　概率积分变换</div>
<p>设 $X$ 连续，cdf 为 $F$。证明 $Y=F(X)\sim Unif(0,1)$。若 $F$ 不连续，结论还成立吗？</p>
<details><summary>展开答案</summary>
<div><p>对 $y\in(0,1)$，$P(Y\le y)=P(F(X)\le y)=P(X\le F^{-1}(y))=F(F^{-1}(y))=y$，故 $Y$ 的 cdf 是 $y$，即 $Unif(0,1)$。若 $F$ 不连续（离散），$F(X)$ 只取离散值，分布不是连续均匀；此时 $F(X)$ 随机地大于等于 $Unif(0,1)$（概率积分变换的保守版本），不能直接用于精确抽样。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.3　p 值的分布</div>
<p>在 $H_0$ 下，p 值一定服从 $Unif(0,1)$ 吗？给出连续与离散两种情形。</p>
<details><summary>展开答案</summary>
<div><p>不一定。若检验统计量连续、$H_0$ 简单且检验精确，则 $p$ 值 $\sim Unif(0,1)$，因为 $P(p\le\alpha)=P(T\ge t_\alpha)=\alpha$。若统计量离散（如二项精确检验），p 值只能取离散值，$P(p\le\alpha)\le\alpha$，分布随机地大于均匀分布，检验保守。若 $H_0$ 是复合的，p 值在边界参数处才均匀，内部可能更保守。因此“p 值均匀”是特定条件下的结论，不是定义。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.4　生存期望的积分表示</div>
<p>设 $T\ge0$，生存函数 $S(t)=P(T>t)$。证明 $\mathrm{E}(T)=\int_0^\infty S(t)\,\mathrm{d}t$。</p>
<details><summary>展开答案</summary>
<div><p>$\int_0^\infty S(t)\,\mathrm{d}t=\int_0^\infty\int_t^\infty f(u)\,\mathrm{d}u\,\mathrm{d}t$。交换积分次序：$=\int_0^\infty f(u)\int_0^u\mathrm{d}t\,\mathrm{d}u=\int_0^\infty uf(u)\,\mathrm{d}u=\mathrm{E}(T)$。要求 $\mathrm{E}(T)<\infty$ 以保证交换合法；否则等式两边都为无穷。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.5　平均剩余寿命</div>
<p>定义 $m(t)=\mathrm{E}(T-t\mid T>t)$。证明 $S(t)=\frac{m(0)}{m(t)}\exp\left\{-\int_0^t\frac{1}{m(u)}\,\mathrm{d}u\right\}$。</p>
<details><summary>展开答案</summary>
<div><p>由 $m(t)=\frac{\int_t^\infty S(u)\,\mathrm{d}u}{S(t)}$，得 $\int_t^\infty S(u)\,\mathrm{d}u=m(t)S(t)$。两边求导：$-S(t)=m'(t)S(t)+m(t)S'(t)$，即 $S'(t)/S(t)=-1/m(t)-m'(t)/m(t)$。从 0 到 $t$ 积分：$\log S(t)-\log S(0)=-\int_0^t\frac{1}{m(u)}\mathrm{d}u-\log m(t)+\log m(0)$。用 $S(0)=1$ 整理得 $S(t)=\frac{m(0)}{m(t)}\exp\{-\int_0^t\frac{1}{m(u)}\mathrm{d}u\}$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.6　Cox 的完整似然与偏似然</div>
<p>数据如下（$X_i$ 观测时间，$\Delta_i$ 事件指示，$Z_i$ 治疗指示）：(0.3,1,0)、(0.1,1,0)、(0.2,0,1)、(0.4,1,0)、(0.5,0,1)、(0.6,1,1)。设 $\lambda(t\mid Z_i)=\lambda_0(t)e^{\beta Z_i}$，且 $\lambda_0(t)=\lambda$ 为常数。写出完整似然与偏似然；求 $\beta$ 的 MLE 与极大偏似然估计，并解释为什么后者的估计可能不存在。</p>
<details><summary>展开答案</summary>
<div><p>完整似然（指数基线）：$L(\lambda,\beta)=\prod_i\{\lambda e^{\beta Z_i}\}^{\Delta_i}\exp\{-X_i\lambda e^{\beta Z_i}\}$。对 $\lambda$ 最大化得 $\hat\lambda=4/\sum_iX_ie^{\beta Z_i}$，代回得到仅含 $\beta$ 的 profile likelihood，可数值求 $\hat\beta$。偏似然只按事件时间排序：事件时间 0.1（Z=0）、0.3（Z=0）、0.4（Z=0）、0.6（Z=1）；风险集分别为 {0.1,0.2,0.3,0.4,0.5,0.6}、{0.2,0.3,0.4,0.5,0.6}、{0.4,0.5,0.6}、{0.6}。偏似然 $L_p(\beta)=\frac{e^{0}}{e^0+e^{\beta}+e^0+e^0+e^{\beta}+e^{\beta}}\times\frac{e^0}{e^{\beta}+e^0+e^0+e^{\beta}+e^{\beta}}\times\frac{e^0}{e^0+e^{\beta}+e^{\beta}}\times1$。随着 $\beta\to-\infty$，前三个因子都增大（Z=0 相对 Z=1 的风险比变大），$L_p$ 单调上升，最大值在 $\beta=-\infty$，故极大偏似然估计不存在（R 的 `coxph` 会报不收敛，系数约 -21.5）。加入第 7 例 (0.2,1,1) 后，风险集中同时有 Z=1 事件与 Z=1 风险个体，偏似然在有限 $\beta$ 处取最大（R 给 -1.54）。这说明偏似然估计的存在性依赖风险集内的协变量变异；完整似然由于参数化基线而仍可估。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.7　逆 Wishart 共轭</div>
<p>说明为什么逆 Wishart 是多元正态协方差矩阵的共轭先验（不必写完整归一化常数）。</p>
<details><summary>展开答案</summary>
<div><p>设 $y_i\mid\Sigma\sim N_p(\mu,\Sigma)$，$\Sigma\sim Inv\text{-}Wishart(\Psi,\nu)$。似然含 $|\Sigma|^{-n/2}\exp\{-\frac12\operatorname{tr}(\Sigma^{-1}S)\}$，逆 Wishart 先验含 $|\Sigma|^{-(\nu+p+1)/2}\exp\{-\frac12\operatorname{tr}(\Sigma^{-1}\Psi)\}$。相乘后仍是逆 Wishart 形式，参数更新为 $\nu+n$ 与 $\Psi+S$（$\mu$ 已知时）。关键是二次型 $\sum(y_i-\mu)(y_i-\mu)^{\top}$ 与先验的 $\Psi$ 相加，指数部分保持 $\operatorname{tr}(\Sigma^{-1}\cdot)$ 结构。$\mu$ 未知时需对 $\mu$ 积分，得到矩阵 $t$ 或逆 Wishart 的变体。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.8　随机效应模型的条件与边际似然</div>
<p>在线性随机效应模型 $y_i=Z_i\beta+X_ib_i+\epsilon_i$ 下，写出给定 $b_i$ 的条件似然与积分掉 $b_i$ 的边际似然；并写出 $\beta$、$b_i$、$G$、$R$ 的全条件（贝叶斯版本）。</p>
<details><summary>展开答案</summary>
<div><p>条件似然：$y_i\mid b_i\sim N(Z_i\beta+X_ib_i,R)$。边际似然：$y_i\sim N(Z_i\beta,\Sigma_i)$，$\Sigma_i=X_iGX_i^{\top}+R$，$L(\beta,G,R)=\prod_i(2\pi)^{-p/2}|\Sigma_i|^{-1/2}\exp\{-\frac12(y_i-Z_i\beta)^{\top}\Sigma_i^{-1}(y_i-Z_i\beta)\}$。贝叶斯全条件：$\beta\mid b,G,R,y\sim N(\cdot,\cdot)$（正态）；$b_i\mid\beta,G,R,y\sim N(\cdot,\cdot)$（正态）；$G\mid b\sim Inv\text{-}Wishart$；$R\mid y,\beta,b\sim Inv\text{-}Wishart$（或逆 Gamma，若对角）。具体均值与协方差由 GLS 公式给出。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.9　三种二项区间</div>
<p>对 $n=65,y=13$ 计算 Wald、Wilson、Clopper–Pearson 95% 区间，并与原书的 $[0.1,0.2]$ 比较。</p>
<details><summary>展开答案</summary>
<div><p>Wald：$0.2\pm1.96\sqrt{0.2\times0.8/65}=[0.103,0.297]$。Wilson（无连续性校正）：$[0.121,0.313]$（R `prop.test(correct=FALSE)`）。Clopper–Pearson：$[0.111,0.318]$（R `binom.test`）。原书 $[0.1,0.2]$ 的上界错误，应为约 0.3；下界 0.1 只是四舍五入后的近似。三个区间都以 0.2 为中心附近，Wald 最窄但在小样本/极端比例下覆盖差；Wilson 与 Clopper–Pearson 更稳健。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.10　似然原理</div>
<p>用 12 次抛掷 9 正 3 反的例子，写出二项与负二项抽样下的似然、p 值与贝叶斯后验，并解释为什么 p 值不同而后验相同。</p>
<details><summary>展开答案</summary>
<div><p>二项：$L_1\propto\theta^9(1-\theta)^3$，$p_1=P(Y\ge9\mid\theta=.5)=0.073$。负二项（直到 3 次反面）：$L_2\propto\theta^9(1-\theta)^3$，$p_2=\sum_{y=9}^\infty\binom{y+2}{y}0.5^{y+3}=0.0327$。两似然只差常数，乘同一先验后后验相同。p 值不同是因为频率学派把“未观测到的继续抛掷”纳入参考分布：负二项方案下，“9 正 3 反”已经固定了反面数，极端结果的定义不同。贝叶斯只条件于已观测数据，故不受抽样方案影响（似然原理）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.11　Beta 后验与先验敏感性</div>
<p>先验 $Beta(2,6)$，观测 $n=25,y=15$。求后验、后验均值、95% 等尾可信区间；若改用 $Beta(50,50)$，后验均值如何变化？</p>
<details><summary>展开答案</summary>
<div><p>$Beta(2,6)$ 下后验 $Beta(17,16)$，均值 $17/33=0.515$，95% 等尾区间用 R `qbeta(c(.025,.975),17,16)` 得约 $[0.347,0.681]$（实际值见复现记录）。$Beta(50,50)$ 下后验 $Beta(65,60)$，均值 $65/125=0.52$，区间约 $[0.433,0.607]$。强先验把区间收窄并拉向 0.5；若数据与先验冲突，后验会被先验“拖住”，这正是先验敏感性分析要揭示的。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.12　Bayes 因子</div>
<p>两个简单假设 $H_0:\theta=0.5$，$H_1:\theta=0.7$，观测 $y=9$（$n=12$）。求 $BF_{1,0}$，并用 $\log_{10}$ 刻度解释证据强度。</p>
<details><summary>展开答案</summary>
<div><p>$BF_{1,0}=\frac{0.7^9 0.3^3}{0.5^{12}}=\frac{0.04035\times0.027}{0.000244}\approx4.46$（用精确值计算）。$\log_{10}BF\approx0.65$，落在 $0.5$–$1$，属于“实质证据”支持 $H_1$。注意这是简单假设、无自由参数的情形；复合假设的 BF 需要对先验积分，数值会随先验宽度变化。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.13　置信区间 vs 可信区间</div>
<p>用一句话分别解释 95% 置信区间与 95% 可信区间；为什么“参数有 95% 概率落在置信区间内”是错的？</p>
<details><summary>展开答案</summary>
<div><p>95% 置信区间：重复抽样大量次数，约 95% 的随机区间覆盖固定真值。95% 可信区间：给定本次数据与先验，参数落入该区间的后验概率为 0.95。前者参数固定、区间随机；后者数据固定、参数随机。说“参数有 95% 概率落在置信区间内”混淆了两套概率观；对已算出的区间，它要么覆盖要么不覆盖。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.14　Gibbs 全条件</div>
<p>目标为二元标准正态，相关系数 $\rho$。写出两个全条件，并说明 $\rho=0.9$ 时为什么链的混合变慢。</p>
<details><summary>展开答案</summary>
<div><p>全条件：$X\mid Y=y\sim N(\rho y,1-\rho^2)$，$Y\mid X=x\sim N(\rho x,1-\rho^2)$。$\rho$ 大时，每个坐标的更新只沿另一个坐标的当前值附近移动，步长标准差 $\sqrt{1-\rho^2}$ 很小；链沿对角线方向缓慢爬行，滞后自相关高，有效样本量低，混合慢。极端 $\rho\to1$ 时链几乎不动，需要重参数化或联合抽样。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 概率空间 | probability space | $(\Omega,\mathcal{F},P)$ |
| 累积分布函数 | cumulative distribution function (cdf) | $F(x)=P(X\le x)$ |
| 概率密度函数 | probability density function (p.d.f.) | 连续型 |
| 概率质量函数 | probability mass function (p.m.f.) | 离散型 |
| 似然函数 | likelihood function | 数据的联合密度视为参数的函数 |
| 得分函数 | score function | 对数似然一阶导 |
| 观测信息 | observed information | 负二阶导 |
| Fisher 信息 | Fisher information | 观测信息的期望 |
| 极大似然估计 | maximum likelihood estimate (MLE) | 最大化似然 |
| 矩估计 | method of moments | 样本矩匹配总体矩 |
| 广义矩方法 | generalized method of moments (GMM) | 矩条件的二次型 |
| 置信区间 | confidence interval | 频率覆盖 |
| 假设检验 | hypothesis testing | $H_0$ vs $H_1$ |
| Ⅰ 类错误 | type I error | 假阳性 |
| Ⅱ 类错误 | type II error | 假阴性 |
| 检验效能 | power | $1-\beta$ |
| p 值 | p-value | $H_0$ 下极端概率 |
| 广义线性模型 | generalized linear model (GLM) | 链接函数 + 指数族 |
| 广义估计方程 | generalized estimating equations (GEE) | 边际模型，稳健方差 |
| 随机效应 | random effects | 受试者特定效应 |
| 生存函数 | survival function | $S(t)=P(T>t)$ |
| 风险函数 | hazard function | 瞬时失败率 |
| 删失 | censoring | 事件时间未完全观测 |
| Kaplan–Meier 估计 | Kaplan–Meier estimator | 乘积极限 |
| 对数秩检验 | log-rank test | 比较生存曲线 |
| 比例风险模型 | proportional hazards model | Cox 模型 |
| 偏似然 | partial likelihood | Cox 的估计基础 |
| 治愈率模型 | cure rate model | 含不易感人群 |
| 先验分布 | prior distribution | 试验前不确定性 |
| 后验分布 | posterior distribution | 更新后不确定性 |
| 共轭先验 | conjugate prior | 后验同族 |
| 可信区间 | credible interval | 后验概率 |
| 最高后验密度 | highest posterior density (HPD) | 最短后验区间 |
| 贝叶斯因子 | Bayes factor | 边际似然比 |
| 贝叶斯模型平均 | Bayesian model averaging (BMA) | 按后验模型概率加权 |
| 层次模型 | hierarchical model | 超参数借力 |
| 马尔可夫链蒙特卡洛 | Markov chain Monte Carlo (MCMC) | 后验抽样 |
| 吉布斯抽样 | Gibbs sampler | 全条件轮流抽 |
| Metropolis–Hastings | Metropolis–Hastings | 提议-接受 |
| 预热 | burn-in | 丢弃初期样本 |
| 抽稀 | thinning | 隔次保留 |

## 易错点

- **把 Gamma 的 $\beta$ 当尺度。** 本书参数化下 $\beta$ 是率，均值 $\alpha/\beta$；R 的 `rgamma` 默认 `rate`，`rweibull` 用 `scale`，混用会错。
- **把置信区间解释成参数概率。** 参数固定，区间随机；95% 是重复覆盖，不是本次区间的概率。
- **认为 p 值一定均匀。** 连续精确检验才均匀；离散检验保守，复合假设下也未必。
- **把 p 值当 $P(H_0\mid D)$。** 两者方向、参考集都不同；贝叶斯后验需要先验。
- **把 MLE 的渐近性质当有限样本保证。** 小样本、边界、弱识别时可能偏或不存在。
- **把 GEE 与随机效应系数混用。** 非线性链接下群体平均 ≠ 受试者特定。
- **忽略独立删失假定。** 若删失依赖事件时间，KM 有偏；需竞争风险/联合模型。
- **把 log-rank 用在交叉曲线上。** 它最敏感于比例风险；交叉时可能不显著，应看图形与加权检验。
- **把 Cox 的 HR 当固定时间效应。** PH 不成立时 HR 是时间平均，需时变系数/分层。
- **把可信区间当置信区间。** 先验错时覆盖率无保证；图 3.1 已演示。
- **先验不做敏感性分析。** 强先验可以把结论“做出来”；必须报告多组先验。
- **把 BF 当客观 p 值。** BF 对先验宽度敏感，宽先验惩罚复杂模型。
- **MCMC 不看收敛。** 只跑一条短链、只看后验均值，可能得到没混合的样本；要轨迹、Rhat、ESS。
- **把“贝叶斯期中分析不受多重比较约束”误读为“可以随便看”。** 后验决策不受 α 消耗约束，但频率学 operating characteristics 仍需模拟校准；反复看后验概率仍可能夸大证据。

## 原书问题记录

1. **例 3.2 的置信区间上界印错**（印刷页 45–46）：$13/65$ 的 Wald 95% 区间是 $[0.103,0.297]$，原书写作 $[0.1,0.2]$。已核对 PDF 第 60 页（印刷页 46），原文确为 $[0.1,0.2]$；图 3.1 的横轴到 0.4，区间上界应在 0.3 附近。教程按正确值讲，并在练习 3.9 让读者复算。
2. **Gamma/Weibull 的 $\beta$ 被称为尺度参数**（印刷页 33、35）：在本书公式中 $\beta$ 是率参数（Gamma 均值 $\alpha/\beta$，Weibull $S=e^{-\beta t^\alpha}$）。这是参数化命名问题，不是公式错误；但读者用 R/Python 时容易混。
3. **“p 值在 $H_0$ 下服从 $Unif(0,1)$”**（印刷页 48）：只对连续检验统计量且精确检验成立；离散数据（二项、log-rank）的 p 值保守，分布随机地大于均匀。教程在 3.2.5 与练习 3.3 补上条件。
4. **“贝叶斯期中分析不受多重比较约束”**（印刷页 74）：这是作者观点，须加限定。贝叶斯后验概率不依赖“看了几次”，但若要用它控制频率学 Ⅰ 类错误或声称 95% 覆盖，反复查看仍需校准；后验概率本身也会随查看次数增加而“看起来更强”。教程在 3.6 与易错点中标注。
5. **“MLE 是有效估计，方差达到 Cramér–Rao 下界”**（印刷页 42）：这是渐近结论，且需正则条件；有限样本下 MLE 可能偏、方差可能高于下界，边界参数下渐近分布也不是正态。
6. **“Metropolis–Hastings 最优接受率约 23%”**（印刷页 74）：这是高维随机游走 MH 的经验法则；独立提议、Gibbs、HMC 的最优接受率不同。不要把它当所有 MCMC 的通用标准。
7. **Frank Copula 生成元的 $\alpha$ 与 $\gamma$ 混用**（印刷页 39）：生成元写 $e^{-\alpha u}$，分布写 $\gamma$；应统一。
8. **负二项例子的 p 值**（印刷页 60）：$0.033$ 的计算依赖“直到 3 次反面”的停止规则；若把停止规则视为随机，p 值的参考分布不同。作者用来说明似然原理，数值本身没错，但读者要理解“p 值依赖抽样方案”正是例子要表达的点。

## 复现记录

- `code/chapter-03.R` 已用 R 4.6.0（2026-04-24）实际运行；使用 base R 与 `survival` 包（已安装）；总耗时 0.275 秒。
- 例 3.2：$n=65,y=13$，Wald 95% CI $[0.1028,0.2972]$；Wilson（无校正）$[0.1208,0.3127]$；Clopper–Pearson $[0.1110,0.3177]$。原书 $[0.1,0.2]$ 的上界错误。
- 例 3.5：二项 p 值 $0.072998$；负二项 p 值 $0.032715$。
- 例 3.6：$Beta(2,6)$ 先验 + $15/25$ → 后验 $Beta(17,16)$，后验均值 $0.51515$，95% 等尾 CrI 约 $[0.347,0.681]$（精确值见运行输出）。
- 覆盖模拟（$p=0.2,n=65$，10,000 次）：Wald 覆盖率 0.9478（平均长度 0.1922），$Beta(2,2)$ 可信区间 0.9442（0.1904），$Beta(10,10)$ 强先验 0.6873（0.1863）。这与图 3.1 的结论一致：强先验错时，可信区间覆盖率崩。
- 练习 3.6 的 6 例数据：`survdiff` log-rank $\chi^2=3.85$，$p\approx0.0498$；`coxph` 不收敛，系数 $-21.5258$（极大偏似然不存在）。加入第 7 例后 `coxph` 收敛，$\hat\beta=-1.5387$，HR $=0.2147$。
- Gibbs 验证（$\rho=0.7$，20,000 次，预热 4,000）：样本均值 $(0.0086,0.0003)$，样本相关系数 $0.7040$，$X$ 的滞后 1 自相关 $0.4962$。具体输出见 `code/chapter-03.R` 的运行记录；本文数字为本次运行的真实输出。

## 复习清单

- [ ] 我能写出概率空间三要素与 cdf/pdf/pmf 的定义。
- [ ] 我能说出二项、Beta-二项、负二项、Poisson、超几何的均值与方差。
- [ ] 我能解释 Gamma/Weibull 的 $\beta$ 是率还是尺度，以及 R 函数怎么用。
- [ ] 我能写出全期望与全方差公式，并说明组间/组内分解。
- [ ] 我能用 Sklar 定理说明 Copula 的作用，并各举一个临床试验场景。
- [ ] 我能区分三种收敛，写出弱大数定律、CLT、Slutsky 与 Delta 方法。
- [ ] 我能写出似然、得分、观测信息、Fisher 信息与 Newton–Raphson 迭代。
- [ ] 我能说明 MLE 的渐近性质与正则条件，举一个有限样本失效的例子。
- [ ] 我能写出矩估计与 GMM 的目标函数，说明 GMM 的稳健性与代价。
- [ ] 我能构造正态均值与二项比例的置信区间，并解释覆盖含义。
- [ ] 我能写出 Ⅰ/Ⅱ 类错误、功效与 p 值的定义，说明 p 值均匀的条件。
- [ ] 我能区分 GLM、GEE 与随机效应模型，解释群体平均 vs 受试者特定。
- [ ] 我能写出 KM、Greenwood、log-rank 与 Cox 偏似然。
- [ ] 我能解释独立删失假定、比例风险假定及违反后的后果。
- [ ] 我能写出治愈率模型的两种形式与治愈率。
- [ ] 我能写出 Bayes 定理、后验、后验预测与共轭 Beta-二项更新。
- [ ] 我能解释似然原理，并用硬币例子说明 p 值与后验的差异。
- [ ] 我能区分四类先验，说明先验获取与折减。
- [ ] 我能区分置信区间、可信区间与 HPD，解释图 3.1 的覆盖率现象。
- [ ] 我能写出 Bayes 因子、BMA 与层次模型，说明它们的适用条件与风险。
- [ ] 我能写出三种损失函数对应的贝叶斯行动。
- [ ] 我能说出逆变换、拒绝抽样、Gibbs、MH 的步骤与诊断要点。
- [ ] 我能解释为什么 MCMC 需要预热、抽稀与收敛诊断。
- [ ] 我能比较两套范式在期中分析、先验信息与小样本上的分工。

> **下一讲**：[第 4 章　Ⅰ 期试验设计](04-phase1.html) —— 从 MTD/DLT 开始，进入 3+3、CRM、BMA-CRM、EWOC 与贝叶斯混合设计。
