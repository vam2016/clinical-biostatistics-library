# 第 3 章　广义线性模型

> **一句话地图**：第 1 章的线性模型默认结局是连续、正态、方差恒定；但临床试验最常见的结局是「是否缓解」「是否 DLT」「不良事件次数」这类二分类/计数，硬套线性回归会给出负概率、异方差和错的标准误——本章用「指数分布族 + 联接函数」把线性预测子接到非正态均值上。这是第 6 章疗效-毒性 Probit 模型、第 9 章 Copula 边缘、第 11 章二分类样本量的共同零件。属于第一部分统计基础，先修：第 1 章 MLE / Fisher 信息 / Delta 方法，读者只学过线性回归。

## 学习目标

读完这一讲，你应该能够：

1. 解释为什么二分类、计数终点不能直接用正态线性模型；
2. 写出指数分布族的统一个形式，并认出 Bernoulli、Poisson、正态都属于它；
3. 说出方差函数 $V(\mu)$ 与均值 $\mu$ 的关系，解释「二分类方差随均值变」；
4. 定义联接函数 $g(\cdot)$，区分 logit、probit、log 与恒等联接的适用情形；
5. 用 2×2 表手算 logit 与优势比，并把它翻译回概率；
6. 推导 Bernoulli GLM 的 score 方程与 Fisher 信息，说明 MLE 为什么没有闭式解；
7. 写出 IRLS 的牛顿/费雪得分迭代步，解释权重为何依赖当前拟合值；
8. 说明贝叶斯线性模型与贝叶斯 GLM 的后验形式，以及为何前者有闭式解、后者通常没有；
9. 用潜变量阈值化解释 probit / logistic 回归，指出潜变量尺度不可辨识；
10. 判断完全分离、过离散、错用联接三种失效情形，并给出补救；
11. 复现本讲的 Logistic MLE、IRLS 与 Fisher 信息数值。

## 先修检查

| 概念 | 在哪补 | 一句话回顾 |
|---|---|---|
| 线性回归与最小二乘 | 已会 | $\E(Y\mid x)=\mathbf x^\top\boldsymbol\beta$，残差正态同方差 |
| MLE、score、Fisher 信息 | 第 1 讲 1.6.1 | $\hat\theta$ 解 $U(\theta)=0$，$\mathrm{se}\approx1/\sqrt{n\mathcal I_1}$ |
| Delta 方法 | 第 1 讲 1.5 | 非线性变换的方差用 $[g'(\theta)]^2\var(\hat\theta)$ |
| 指数族、Beta/Gamma | 第 1 讲 1.2.2、第 2 讲 2.2 | 共轭与后验的基本工具 |
| 牛顿法/迭代 | 数值常识 | $\theta_{\text{new}}=\theta-H^{-1}\nabla$ |

> **先修补课（约 12 行）**：线性回归写的是 $\E(Y\mid\mathbf x)=\eta=\mathbf x^\top\boldsymbol\beta$，并隐含三条：结局连续、方差与均值无关、$Y$ 近似正态。二分类结局违反全部三条：它只取 0/1；$\var(Y)=p(1-p)$ 随 $p$ 变；分布是 Bernoulli 不是正态。若硬用线性概率模型 $P(Y=1)=\mathbf x^\top\boldsymbol\beta$，拟合值可能落到 $[0,1]$ 之外，且在边界附近方差被错误地当成常数。GLM 的修法分两步：第一，用**分布**把随机性写对（指数族）；第二，用**联接函数**把「无界的线性预测子 $\eta$」映到「分布允许的范围」（如 $(0,1)$）。记住这条主线：不是换一个更复杂的模型，而是把「均值与线性预测子」之间的那座桥换成合适的形状。第 2 章的后验工具会在 3.3–3.4 节回来。

---

## 3.1 线性模型（回顾，主线必读）

**记号**：$\mathbf y=(y_1,\dots,y_n)^\top$，设计矩阵 $\mathbf X$（$n\times p$），$\boldsymbol\beta$ 参数，$\eta_i=\mathbf x_i^\top\boldsymbol\beta$。

$$
y_i=\mathbf x_i^\top\boldsymbol\beta+\varepsilon_i,\qquad \varepsilon_i\stackrel{\text{iid}}{\sim}\mathrm{N}(0,\sigma^2).
$$

等价于 $y_i\sim\mathrm{N}(\mu_i,\sigma^2)$，$\mu_i=\eta_i$，联接是恒等 $g(\mu)=\mu$。最小二乘解 $\hat{\boldsymbol\beta}=(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf y$，恰也是 MLE（因为正态对数似然是平方误差的负倍数）。

> **教学补充**：这一步的价值是给出「参照物」。GLM 的每一次推广，都可以对照问：分布换成了什么？联接换成了什么？$\mu$ 与 $\eta$ 还相不相等？估计还能不能闭式解？

**边界**：异方差、非线性、结局离散时，$\hat{\boldsymbol\beta}$ 仍无偏但标准误与预测区间错；这是 GLM 要解决的起点。

### 3.1.1 线性模型的四条假设与诊断

把线性模型拆成四条可检查的假设，后面 GLM 的推广就是逐条放松：

1. **线性（linearity）**：$\E(Y\mid\mathbf x)=\mathbf x^\top\boldsymbol\beta$。诊断：残差 vs 拟合值图、偏残差图；若呈弯曲，需加非线性项或换联接。
2. **独立（independence）**：观测间独立。诊断：重复测量/中心内相关要用混合模型或 GEE；整群随机化的设计效应不能用朴素标准误。
3. **同方差（homoscedasticity）**：$\var(\varepsilon_i)=\sigma^2$ 常数。诊断：残差 vs 拟合值呈漏斗形；补救：加权最小二乘、稳健标准误、变换。
4. **正态（normality）**：$\varepsilon_i\sim\mathrm N(0,\sigma^2)$。诊断：QQ 图、Shapiro–Wilk；大样本下轻微偏离可接受，重尾/偏态需变换或稳健方法。

**Gauss–Markov 定理**：若前三条成立（正态不必），OLS 是**最佳线性无偏估计**（BLUE）——在所有线性无偏估计中方差最小。**注意**：BLUE 只保证「线性无偏」这一类；若允许非线性/有偏估计，或第四条不成立，OLS 未必最优。GLM 的 MLE 在指数族下是渐近有效，但小样本可能不如惩罚/贝叶斯估计。

**为什么临床数据常违反**：血压、生物标志物可能偏态（违反正态）；不同中心方差不同（违反同方差）；同一病人重复测量（违反独立）；剂量-反应非线性（违反线性）。这四条不是「考试假设」，而是设计时要正面处理的结构。

## 3.2 广义线性模型

> **阅读层级**：主线必读（3.2.1–3.2.2 的定义与联系）；推导选读（3.2.3 IRLS 推导）。

### 3.2.1 指数分布族

**定义**（**领域共识**，原书印刷页 73 起）：一个分布属于指数族，若其密度可写为

$$
f(y\mid\theta,\phi)=\exp\Big\{\frac{y\theta-b(\theta)}{a(\phi)}+c(y,\phi)\Big\},
$$

$\theta$ 称自然参数，$\phi$ 是离散参数，$b(\cdot)$ 是累积量函数。由 $\frac{\dd}{\dd\theta}\log\int f=0$ 可得两条恒等式：

$$
\mu=\E(Y)=b'(\theta),\qquad \var(Y)=a(\phi)\,b''(\theta)=a(\phi)\,V(\mu),
$$

其中 $V(\mu)=b''(\theta(\mu))$ 称**方差函数**。

| 分布 | $\theta$ | $b(\theta)$ | $V(\mu)$ | 典型终点 |
|---|---|---|---|---|
| 正态 | $\mu$ | $\theta^2/2$ | $1$（常数） | 连续 |
| Bernoulli | $\ln\frac{p}{1-p}$ | $\ln(1+e^\theta)$ | $\mu(1-\mu)$ | DLT、缓解 |
| Poisson | $\ln\lambda$ | $e^\theta$ | $\mu$ | 事件计数 |
| Gamma | $-1/\mu$ | $-\ln(-\theta)$ | $\mu^2$ | 正的右偏 |

> **教学补充推导（原书未展开）：Bernoulli 为何是指数族**。$f(y\mid p)=p^y(1-p)^{1-y}=\exp\{y\ln\frac{p}{1-p}+\ln(1-p)\}$。令 $\theta=\ln\frac{p}{1-p}$，则 $\ln(1-p)=-\ln(1+e^\theta)$，故 $b(\theta)=\ln(1+e^\theta)$，$b'(\theta)=\frac{e^\theta}{1+e^\theta}=p=\mu$，$b''(\theta)=p(1-p)=\mu(1-\mu)$。于是 $\var(Y)=p(1-p)$ 自动随均值变——这正是「线性模型同方差假设」被破坏的根源，也是 GLM 必须用权重的原因。

**另外三个指数族的验算**（把「认出指数族」变成可操作动作）：

- **Poisson**：$f(y)=e^{-\mu}\mu^y/y!=\exp\{y\ln\mu-\mu-\ln y!\}$。取 $\theta=\ln\mu$，则 $b(\theta)=e^\theta$，$b'(\theta)=e^\theta=\mu$，$b''(\theta)=\mu$，故 $V(\mu)=\mu$；$a(\phi)=1$。
- **正态**：$f(y)=\frac1{\sqrt{2\pi}\sigma}e^{-(y-\mu)^2/(2\sigma^2)}=\exp\{\frac{y\mu-\mu^2/2}{\sigma^2}-\frac{y^2}{2\sigma^2}-\frac12\ln(2\pi\sigma^2)\}$。取 $\theta=\mu$，$b(\theta)=\theta^2/2$，$V(\mu)=1$，$a(\phi)=\sigma^2$。
- **Gamma**：取 $\theta=-1/\mu$，$b(\theta)=-\ln(-\theta)$，$b'(\theta)=1/(-\theta)=\mu$，$b''(\theta)=1/\theta^2=\mu^2$，故 $V(\mu)=\mu^2$；$a(\phi)=1/\alpha$（$\alpha$ 为形状参数）。

**离散参数 $\phi$ 的角色**：Bernoulli/Poisson 的 $\phi=1$（方差完全由均值决定）；正态的 $\phi=\sigma^2$；Gamma 的 $\phi=1/\alpha$。**过离散**就是「实际方差大于 $a(\phi)V(\mu)$」；此时可估一个 $\phi>1$ 的准似然，或换负二项。**准似然**只需要「均值-方差关系」$V(\mu)$，不需要完整分布；这是它比换分布更灵活的地方，但代价是没有真正的似然，AIC/BF 不能直接用。

**边界**：并非所有分布都在指数族（如负二项当离散参数未知时、Cauchy）；此时 GLM 的标准 IRLS 与 $\mathrm{se}$ 公式不再直接适用。负二项在**离散参数已知**时可写成指数族；未知时要用两参数似然或准似然。

### 3.2.2 联接函数

线性预测子 $\eta=\mathbf x^\top\boldsymbol\beta$ 取值无界，而 $\mu$ 受分布限制（Bernoulli 要求 $\mu\in(0,1)$、Poisson 要求 $\mu>0$）。联接函数 $g$ 满足

$$
g(\mu_i)=\eta_i=\mathbf x_i^\top\boldsymbol\beta,\qquad \mu_i=g^{-1}(\eta_i).
$$

| 联接 | $g(\mu)$ | $g^{-1}(\eta)$ | 适用 | 解释 |
|---|---|---|---|---|
| 恒等 | $\mu$ | $\eta$ | 正态 | 线性模型 |
| logit | $\ln\frac{\mu}{1-\mu}$ | $\frac{1}{1+e^{-\eta}}$ | 二分类 | 对数优势（log-odds） |
| probit | $\Phi^{-1}(\mu)$ | $\Phi(\eta)$ | 二分类 | 潜变量正态阈值 |
| log | $\ln\mu$ | $e^\eta$ | 计数/正值 | 对数均值，效应 multiplicative |
| 互补双对数 | $\ln[-\ln(1-\mu)]$ | $1-e^{-e^\eta}$ | 生存/极端 | 非对称 |

**自然联接**（canonical link）取 $\theta=\eta$，即 $g=(b')^{-1}$。Bernoulli 的自然联接就是 logit，Poisson 的是 log。自然联接下 score 方程有简化形式 $\mathbf X^\top(\mathbf y-\boldsymbol\mu)=0$，但**非自然联接（如 probit）仍可估计**，只是没有这个简化。

> **教学补充（原书未展开）：2×2 表手算 logit 与优势比**。设试验组 30 人 12 缓解、对照组 30 人 6 缓解：

| | 缓解 | 未缓解 | 合计 |
|---|---|---|---|
| 试验 | 12 | 18 | 30 |
| 对照 | 6 | 24 | 30 |

> $\hat p_T=0.4,\ \hat p_C=0.2$；优势 $\mathrm{odds}_T=0.4/0.6=0.667$，$\mathrm{odds}_C=0.2/0.8=0.25$；优势比 $\mathrm{OR}=0.667/0.25=2.667$；$\ln\mathrm{OR}=\mathrm{logit}(0.4)-\mathrm{logit}(0.2)=(-0.405)-(-1.386)=0.981$，而 $e^{0.981}=2.667$ 一致。Logistic 回归里 $\beta_1$ 就是「试验组指示变量」的 log-OR；用第 1 章 Delta 方法（1.5）可给 $\mathrm{se}(\ln\mathrm{OR})\approx\sqrt{1/12+1/18+1/6+1/24}=0.589$。这个「2×2 表 → logit → 系数」的链条，是第 11 章二分类样本量与第 6 章毒性模型的公共入口。

**系数怎么翻译回概率（边际效应）**：logit 模型的系数是 log-OR，临床读者往往更关心「概率变化多少」。对 $\mu=\mathrm{logit}^{-1}(\mathbf x^\top\boldsymbol\beta)$，
$$
\frac{\partial\mu}{\partial x_j}=\beta_j\,\mu(1-\mu).
$$
在 $\mu=0.5$ 处，边际效应是 $\beta_j/4$；在 $\mu=0.1$ 处只有 $\beta_j\times0.09$。所以**同一个 $\beta_j$ 在不同基线风险下对应的概率变化不同**。报告时可给「平均边际效应」（AME）：对每个观测算 $\beta_j\hat\mu_i(1-\hat\mu_i)$ 再平均。probit 的边际效应是 $\beta_j\phi(\mathbf x^\top\boldsymbol\beta)$，与 logit 的形状不同，但在中部接近。

**logit vs probit 的换算**：若只想粗比，$\beta_{\text{logit}}\approx1.6\text{–}1.8\times\beta_{\text{probit}}$；更稳妥的是都换算成 AME 或预测概率差。**不要直接说「logit 系数更大所以效应更强」**——这只是尺度约定。

**联接函数怎么选**：
- **logit**：系数可解释为 log-OR，监管与临床最熟悉；二分类默认。
- **probit**：潜变量正态，适合剂量-毒性/剂量-反应模型（第 6、7 章），与正态阈值理论一致。
- **cloglog**：$\ln[-\ln(1-\mu)]$，对应「事件随时间累积」的生存模型，比例风险下有自然解释。
- **log**：计数/率，系数是 log 率比；若不同病人随访时间不同，加 offset $\ln(\text{暴露时间})$，模型为 $\ln\mu=\mathbf x^\top\boldsymbol\beta+\ln t$。
- **恒等**：连续、方差近似恒定；否则回到线性模型的老问题。

**边界**：logit 与 probit 在 $\mu\in(0.2,0.8)$ 时几乎线性重合、系数约差 1.6–1.8 倍（尺度不同，不可直接比大小）；尾部才有差别。错用 log 联接到二分类会把概率映到 $(0,\infty)$，越界。**稀疏事件**（$\mu<0.05$）时 logit 与 cloglog 差别变大，选哪个要看数据生成机制，不能只看拟合优度。

### 3.2.3 模型参数的估计：MLE、Fisher 信息与 IRLS

**推导（推导选读）**：对数似然 $\ell(\boldsymbol\beta)=\sum_i\frac{y_i\theta_i-b(\theta_i)}{a(\phi)}+c$。由链式法则 $\frac{\partial\ell}{\partial\beta_j}=\sum_i\frac{(y_i-\mu_i)}{a(\phi)V(\mu_i)}\cdot\frac{\dd\mu_i}{\dd\eta_i}\cdot x_{ij}$。记 $w_i=\big[a(\phi)V(\mu_i)(g'(\mu_i))^2\big]^{-1}$，score 为 $U=\mathbf X^\top\mathbf W(\mathbf y-\boldsymbol\mu)\frac{\dd\boldsymbol\eta}{\dd\boldsymbol\mu}$ 的紧凑形式。

> **教学补充推导（原书未展开）：IRLS 的牛顿步**。对 $\ell$ 用费雪得分（用 $-\E[\ell'']$ 代替 $-\ell''$）：
> $$\boldsymbol\beta^{(t+1)}=\boldsymbol\beta^{(t)}+(\mathbf X^\top\mathbf W^{(t)}\mathbf X)^{-1}\mathbf X^\top\mathbf W^{(t)}(\mathbf z^{(t)}-\boldsymbol\eta^{(t)}),$$
> 其中工作响应 $z_i=\eta_i+(y_i-\mu_i)g'(\mu_i)$，权重 $w_i=1/[V(\mu_i)(g'(\mu_i))^2]$（省略 $a(\phi)$）。这恰是「对 $z$ 做加权最小二乘」。Bernoulli-logit 时 $g'(\mu)=1/[\mu(1-\mu)]$、$V=\mu(1-\mu)$，故 $w_i=\mu_i(1-\mu_i)$——均值靠近 0/1 的观测权重自动变小，因为它们的方差大。每一步 $\mu_i$ 变、权重随之变，所以叫**迭代**重加权最小二乘。收敛后 $\widehat{\mathrm{Cov}}(\hat{\boldsymbol\beta})=(\mathbf X^\top\hat{\mathbf W}\mathbf X)^{-1}$（$\phi$ 已知时），标准误由对角元开方。

**可手算小例子（单参数）**：只有截距的 Bernoulli-logit，$n=20,x=6$。score $U(\beta)=\sum(y_i-\mu)=x-n\frac{e^\beta}{1+e^\beta}=0\Rightarrow\hat\beta=\mathrm{logit}(0.3)=-0.847$。Fisher 信息 $\mathcal I=n\mu(1-\mu)=20\times0.21=4.2$，故 $\mathrm{se}(\hat\beta)=1/\sqrt{4.2}=0.488$。用第 1 章 Delta 方法，$\mathrm{se}(\hat p)=\sqrt{\hat p(1-\hat p)/n}=0.1025$，而 $\mathrm{se}(\mathrm{logit}\,\hat p)=\mathrm{se}(\hat p)/[\hat p(1-\hat p)]=0.1025/0.21=0.488$，两条路一致——这就是 1.5 节 Delta 方法在 GLM 里的兑现。

**矩阵形式与收敛**：把 score 与 Hessian 写成矩阵，
$$
U(\boldsymbol\beta)=\mathbf X^\top\mathbf W(\mathbf y-\boldsymbol\mu),\qquad
\mathcal I(\boldsymbol\beta)=\mathbf X^\top\mathbf W\mathbf X,
$$
其中 $\mathbf W=\mathrm{diag}\{w_i\}$，$w_i=1/[V(\mu_i)(g'(\mu_i))^2]$。Fisher 得分迭代就是
$$
\boldsymbol\beta^{(t+1)}=\boldsymbol\beta^{(t)}+(\mathbf X^\top\mathbf W^{(t)}\mathbf X)^{-1}\mathbf X^\top\mathbf W^{(t)}(\mathbf z^{(t)}-\boldsymbol\eta^{(t)}).
$$
**收敛判据**：相邻两次的偏差（deviance）变化小于 $10^{-8}$、或 score 的最大绝对值足够小、或参数变化小于阈值；R 的 `glm()` 默认 `epsilon=1e-8`、`maxit=25`。**不收敛不等于模型错**：可能是初值差、共线、分离、或数据尺度悬殊；先看 `glm()` 的 warning 与迭代次数。

**偏差与拟合**：饱和模型（每个观测一个参数）的对数似然记为 $\ell_{\text{sat}}$，则偏差
$$
D=2[\ell_{\text{sat}}-\ell(\hat{\boldsymbol\beta})].
$$
大样本下 $D\sim\chi^2_{n-p}$（若模型正确、$\phi=1$）。Poisson 的偏差有闭式 $D=2\sum[y\ln(y/\hat\mu)-(y-\hat\mu)]$；Bernoulli 的偏差是 $2\sum[y\ln(y/\hat p)+(1-y)\ln((1-y)/(1-\hat p))]$。**注意**：$D$ 不是「模型好坏」的绝对分数——样本大时微小误设也显著，样本小时功效低；应结合残差图与临床意义。

**Pearson 残差**：$r_i=(y_i-\hat\mu_i)/\sqrt{V(\hat\mu_i)}$；$\sum r_i^2$ 是 Pearson 卡方，可用于估离散参数 $\hat\phi=\sum r_i^2/(n-p)$。**模型-based vs 稳健标准误**：前者用 $(\mathbf X^\top\hat{\mathbf W}\mathbf X)^{-1}$，假设方差函数正确；后者用夹心估计，模型误设时仍一致。**临床报告**：若怀疑过离散/误设，主分析用稳健标准误，并说明。

**失效情形**：
- **完全分离**（complete separation）：某个 $x$ 能完美预测 $y$（如剂量 $\ge d_0$ 全响应、以下全不响应），logit 的 MLE $\hat\beta\to\infty$，IRLS 不收敛、$\mathrm{se}$ 爆炸。补救：Firth 惩罚、贝叶斯先验、或精确 logistic。
- **过离散**（overdispersion）：Poisson 里 $\var(Y)\gg\mu$（病人异质），$\mathrm{se}$ 被低估。补救：负二项、准似然（$\phi$ 估计）、稳健夹心方差。
- **错用联接/漏交互**：拟合值系统偏差，残差图能看出。

## 3.3 贝叶斯学派的线性模型（主线必读）

**记号与假设**：$y_i\sim\mathrm{N}(\mathbf x_i^\top\boldsymbol\beta,\sigma^2)$，先验 $\boldsymbol\beta\sim\mathrm{N}(\mathbf b_0,\mathbf B_0)$（$\sigma^2$ 先固定）。由正态-正态共轭，后验仍是正态：

$$
\boldsymbol\beta\mid\mathbf y,\sigma^2\sim\mathrm{N}(\mathbf b_n,\mathbf B_n),\qquad
\mathbf B_n=(\mathbf B_0^{-1}+\sigma^{-2}\mathbf X^\top\mathbf X)^{-1},\quad
\mathbf b_n=\mathbf B_n(\mathbf B_0^{-1}\mathbf b_0+\sigma^{-2}\mathbf X^\top\mathbf y).
$$

> **教学补充**：后验精度是先验精度 + 数据精度 $\sigma^{-2}\mathbf X^\top\mathbf X$；数据越多，先验被压得越轻。若 $\mathbf B_0^{-1}\to0$（无信息先验），$\mathbf b_n\to(\mathbf X^\top\mathbf X)^{-1}\mathbf X^\top\mathbf y=\hat{\boldsymbol\beta}_{\mathrm{OLS}}$，贝叶斯与最小二乘点估计重合——解释仍不同（第 2 章 2.3）。若 $\sigma^2$ 也未知并用逆 Gamma 先验，则 $(\boldsymbol\beta,\sigma^2)$ 的后验是正态-逆 Gamma，可解析。

**边界**：先验过强会收缩系数；$\mathbf X$ 共线时 $\mathbf X^\top\mathbf X$ 近奇异，后验不确定方向被先验主导，需检查。

## 3.4 贝叶斯广义线性模型（拓展选读）

Logistic / probit 没有「似然 × 正态先验 = 闭式后验」的共轭，原因是指数族里的 $b(\theta)$ 与高斯先验的二次型不匹配。常见做法：

- **MCMC**（第 2 章 2.12）：MH 或 Gibbs（probit 可用 Albert–Chib 潜变量增广做 Gibbs）；
- **拉普拉斯近似**：在后验众数处二阶展开成正态；
- **共轭近似**：用 Pólya-Gamma 增广把 logistic 变成条件共轭。

**边界**：小样本 + 分离数据时，后验是否 proper 取决于先验；无信息 improper 先验在完全分离下可能给 improper 后验。方案须用弱信息 proper 先验。

## 3.5 两分类型数据的潜变量模型（主线必读）

**临床问题**：毒性/疗效常是「潜在连续倾向」被阈值化后的观测。设潜变量 $Y_i^*=\mathbf x_i^\top\boldsymbol\beta+\varepsilon_i$，观测 $Y_i=I(Y_i^*>0)$。

- $\varepsilon_i\sim\mathrm{N}(0,1)$ $\Rightarrow$ $P(Y_i=1)=\Phi(\mathbf x_i^\top\boldsymbol\beta)$：**probit**；
- $\varepsilon_i\sim$ Logistic $\Rightarrow$ $P(Y_i=1)=\frac{1}{1+e^{-\mathbf x_i^\top\boldsymbol\beta}}$：**logit**。

> **教学补充推导（原书未展开）：阈值化与尺度不可辨识**。$P(Y=1)=P(\varepsilon>-\mathbf x^\top\boldsymbol\beta)=1-F_\varepsilon(-\mathbf x^\top\boldsymbol\beta)$。因为潜变量 $Y^*$ 没有观测单位，把 $Y^*$ 与 $\boldsymbol\beta$ 同时乘以 $c>0$、$\varepsilon$ 方差乘以 $c^2$，观测 $Y$ 完全不变。所以**潜变量的尺度不可辨识**：必须固定 $\var(\varepsilon)=1$（probit）或 $\pi^2/3$（logit）。这也解释了为什么 logit 系数约是 probit 的 1.6–1.8 倍：只是不同的尺度约定，不可直接比较「谁效应大」。要比较，应换算成边际效应或预测概率差。

**边界**：潜变量模型假设「单一连续倾向 + 固定阈值」，若真实决策是多阶段/多因素，阈值化会误导；且 $Y^*$ 不可观测，模型无法被数据直接证伪。

## 3.6 模型诊断与拟合

GLM 拟合完不能只看系数和 p 值，至少做下面三类检查。

### 3.6.1 残差与线性假设

- **偏差残差**：$r_i^D=\mathrm{sign}(y_i-\hat\mu_i)\sqrt{d_i}$，$d_i$ 为第 $i$ 个观测对偏差的贡献；比原始残差更接近对称。
- **Pearson 残差**：$r_i=(y_i-\hat\mu_i)/\sqrt{V(\hat\mu_i)}$，用于看异方差与离群。
- **残差 vs 拟合值**：应无系统趋势；若呈 U 形/漏斗形，说明联接或方差函数选错。
- **残差 vs 协变量**：若某协变量有未建模的趋势，需加非线性项/交互。
- **QQ 图**：二分类/计数残差是离散的，QQ 图只能粗略看；不要用「QQ 图不直」直接否定模型。

### 3.6.2 区分度与校准

- **区分度（discrimination）**：ROC 曲线下面积 AUC，衡量「随机取一个事件和一个非事件，模型给事件的预测概率更高的概率」。AUC=0.5 无区分、1.0 完美；临床试验里 0.7–0.8 已不错。**AUC 不反映校准**：一个把所有概率都乘 2 的模型 AUC 不变，但预测全错。
- **校准（calibration）**：预测概率与实际发生率是否一致。常用校准图（把预测概率分箱，画观测 vs 预测）、校准斜率/截距（理想 1/0）、Hosmer–Lemeshow 检验（注意它对分箱敏感）、Brier 分数（预测概率与 0/1 结局的均方误差）。
- **临床意义**：一个 AUC 高但校准差的模型不能直接用于「这个病人风险 30%」的沟通；决策曲线分析（DCA）可看净获益。

### 3.6.3 影响点与共线

- **Cook 距离**：衡量删除第 $i$ 个观测后系数变化；大值提示影响点，但不要自动删除，先核对数据。
- **杠杆值**：$\mathbf X$ 的帽子矩阵对角元；高杠杆 + 大残差才危险。
- **方差膨胀因子（VIF）**：$1/(1-R_j^2)$；VIF>10 提示共线，系数标准误膨胀、符号可能反转。处理：删冗余变量、合并、岭/贝叶斯先验（第 2 章）。

## 3.7 GLM 在临床试验中的接口

| 后续章节 | 用到的 GLM 零件 | 具体接口 |
|---|---|---|
| 第 6 章 适应性随机化 | logistic/probit 疗效-毒性模型 | 按后验/效用分配 |
| 第 7 章 一期剂量 | probit/logistic 剂量-毒性 | CRM/BMA 的骨架与似然 |
| 第 9 章 联合用药 | 边缘 GLM + Copula | 每个药单独拟合边缘，再拼联合 |
| 第 10 章 二期 | 二项/泊松似然 | Simon 两阶段、贝叶斯后验 |
| 第 11 章 三期 | logit 的 OR、log 的率比 | 样本量与效应量 |
| 第 12 章 成组序贯 | Wald 统计量 | 期中 Z 来自 GLM 系数/标准误 |

**一句话**：GLM 不是「第 3 章的一个模型」，而是后面所有二分类/计数分析的**语法**。看到 logistic、probit、Poisson、负二项，先问：分布是什么、联接是什么、方差函数是什么、标准误是模型-based 还是稳健。

---

## 交互演示：图 3.1　联接函数把线性预测子映到均值

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.1　四种联接函数的逆映射 $\mu=g^{-1}(\eta)$</p>
    <p class="viz-sub">拖动线性预测子 $\eta$，看均值 $\mu$ 如何被压进分布允许的范围。数据为教学构造（解析公式），不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c3-eta">线性预测子 $\eta$ <output id="c3-eta-out">0.0</output></label>
        <input type="range" id="c3-eta" min="-4" max="4" step="0.1" value="0">
      </div>
      <div class="ctl">
        <label for="c3-link">联接</label>
        <select id="c3-link">
          <option value="logit">logit</option>
          <option value="probit">probit</option>
          <option value="log">log</option>
          <option value="identity">恒等</option>
        </select>
      </div>
    </div>
    <div id="c3-fig1"></div>
    <div class="viz-readout" id="c3-readout1"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c3-fig1");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var eIn = document.getElementById("c3-eta"), lIn = document.getElementById("c3-link"),
        out = document.getElementById("c3-readout1");
    function inv(eta, link) {
      if (link === "logit") return 1 / (1 + Math.exp(-eta));
      if (link === "probit") return C.pnorm(eta);
      if (link === "log") return Math.exp(eta);
      return eta;
    }
    function draw() {
      var eta = +eIn.value, link = lIn.value;
      document.getElementById("c3-eta-out").textContent = C.fmt(eta, 1);
      var pts = [];
      for (var j = 0; j <= 200; j++) { var x = -4 + 8 * j / 200; pts.push([x, inv(x, link)]); }
      var y1 = link === "log" ? Math.exp(4) : link === "identity" ? 4 : 1.1;
      var y0 = link === "log" ? 0 : link === "identity" ? -4 : -0.1;
      var mu = inv(eta, link);
      var chart = new C.Chart(host, { height: 320, xDomain: [-4, 4], yDomain: [y0, y1],
        xLabel: "线性预测子 eta", yLabel: "均值 mu", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 0); }, yFormat: function (v) { return C.fmt(v, 1); } });
      chart.setScales([-4, 4], [y0, y1]).axes();
      chart.line(pts, { color: "var(--series-1)", width: 2.6 });
      chart.dots([[eta, mu]], { color: "var(--series-2)", r: 6 });
      chart.vline(eta, { color: "var(--series-2)", dash: "3 3" });
      var note = link === "logit" ? "S 形，把无界 eta 压进 (0,1)，系数是对数优势比。" :
                 link === "probit" ? "S 形，尾部比 logit 更薄，系数尺度约小 1.7 倍。" :
                 link === "log" ? "指数，保证 mu>0，但二分类用它会越界到 >1。" :
                 "直线，不保证 mu 落在 (0,1)——正是线性概率模型的问题。";
      out.innerHTML = "<p><strong>$\\eta=" + C.fmt(eta, 1) + "$ → $\\mu=" + C.fmt(mu, 4) + "$</strong>（" + link + "）</p>" +
        "<p>" + note + "</p><p>切到恒等联接并把 $\\eta$ 拉到 3：$\\mu=3$ 已经不是合法概率；切到 log 联接拉到 2：$\\mu\\approx7.4$ 同样越界。这解释了为什么二分类必须用 logit/probit 这类把值域限制在 $(0,1)$ 的联接。</p>";
    }
    eIn.oninput = lIn.onchange = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) logit 下 $\eta=0$，先猜 $\mu$（提示：0.5），再看读数。(2) 切到恒等、$\eta=3$，预测会发生什么。(3) 对比 logit 与 probit 在 $\eta=2$ 的 $\mu$，看是否接近、尾部谁更低。

**最后解释**：联接函数的核心任务是把无界的 $\eta$ 映到分布允许的 $\mu$ 范围；选错联接，模型会给出非法均值。logit/probit 的差别主要是尺度，不是结论方向。

## 交互演示：图 3.2　Bernoulli 对数似然、MLE 与 Fisher 信息

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.2　单参数 Logistic：似然峰、score 与信息</p>
    <p class="viz-sub">调 $n,x$ 看对数似然曲线、MLE 与曲率（Fisher 信息）。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c3-n">样本量 n <output id="c3-n-out">20</output></label>
        <input type="range" id="c3-n" min="10" max="80" step="5" value="20">
      </div>
      <div class="ctl">
        <label for="c3-x">成功数 x <output id="c3-x-out">6</output></label>
        <input type="range" id="c3-x" min="0" max="20" step="1" value="6">
      </div>
    </div>
    <div id="c3-fig2"></div>
    <div class="viz-readout" id="c3-readout2"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c3-fig2");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var nIn = document.getElementById("c3-n"), xIn = document.getElementById("c3-x"),
        out = document.getElementById("c3-readout2");
    function loglik(beta, n, x) {
      var eta = beta, p = 1 / (1 + Math.exp(-eta));
      if (p <= 0 || p >= 1) return -1e9;
      return x * Math.log(p) + (n - x) * Math.log(1 - p);
    }
    function draw() {
      var n = +nIn.value, x = Math.min(+xIn.value, n);
      document.getElementById("c3-n-out").textContent = n;
      document.getElementById("c3-x-out").textContent = x;
      var pts = [], lmax = -Infinity, bhat = 0;
      for (var j = 0; j <= 300; j++) {
        var b = -5 + 10 * j / 300, l = loglik(b, n, x);
        pts.push([b, l]);
        if (l > lmax) { lmax = l; bhat = b; }
      }
      var base = lmax - 12;
      var show = pts.filter(function (q) { return q[1] >= base; }).map(function (q) { return [q[0], q[1] - base]; });
      var phat = x / n, mu = phat, info = n * mu * (1 - mu), se = 1 / Math.sqrt(info);
      var chart = new C.Chart(host, { height: 320, xDomain: [-5, 5], yDomain: [0, 12.5],
        xLabel: "beta = logit(p)", yLabel: "相对对数似然", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 0); }, yFormat: function (v) { return C.fmt(v, 0); } });
      chart.setScales([-5, 5], [0, 12.5]).axes();
      chart.area(show, { color: "var(--series-1)", opacity: 0.12 });
      chart.line(show, { color: "var(--series-1)", width: 2.4 });
      chart.vline(bhat, { color: "var(--accent)", dash: "3 3", label: "MLE" });
      chart.hline(12 - (1.96 * 1.96 / 2), { color: "var(--ink-3)", dash: "2 3" });
      out.innerHTML = "<p><strong>$n=" + n + ", x=" + x + "$，$\\hat p=" + C.fmt(phat, 3) + "，$\\hat\\beta=\\mathrm{logit}(\\hat p)=" + C.fmt(Math.log(phat / (1 - phat)), 3) + "$</strong></p>" +
        "<p>Fisher 信息 $\\mathcal I=n\\mu(1-\\mu)=" + C.fmt(info, 3) + "$，$\\mathrm{se}(\\hat\\beta)=1/\\sqrt{\\mathcal I}=" + C.fmt(se, 3) + "$。</p>" +
        "<p>把 $x$ 拉到 0 或 $n$：似然峰滑向 $-\\infty$ 或 $+\\infty$ 且变平（完全分离/边界），信息趋近 0、$\\mathrm{se}$ 发散——IRLS 会不收敛。水平虚线是似然比 95% 阈值的位置。</p>";
    }
    nIn.oninput = xIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) $n=20,x=6$，先手算 $\hat\beta=\mathrm{logit}(0.3)\approx-0.847$、$\mathcal I=4.2$、$\mathrm{se}=0.488$，再看读数核对。(2) 把 $x$ 拖到 0，预测似然峰往哪走、$\mathrm{se}$ 怎么变。(3) 把 $n$ 拉大、$x$ 按比例变，看峰是否变尖（信息随 $n$ 线性增长）。

**最后解释**：Fisher 信息就是似然在峰处的曲率；峰越尖，$\mathrm{se}$ 越小。边界 $x=0$ 时曲率趋零，正是「零事件不能靠大样本近似硬推」的 GLM 版本（对照第 1 章练习 1.9、第 2 章 Beta 后验）。

## 交互演示：图 3.3　IRLS 迭代收敛与权重

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.3　IRLS 从初值走向 MLE</p>
    <p class="viz-sub">单参数 Logistic 的费雪得分迭代：每次用当前 $\mu$ 重算权重 $w=\mu(1-\mu)$。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c3-start">初值 beta_0 <output id="c3-start-out">2.0</output></label>
        <input type="range" id="c3-start" min="-3" max="3" step="0.5" value="2">
      </div>
      <div class="ctl">
        <label for="c3-xx">成功数 x / n=20 <output id="c3-xx-out">6</output></label>
        <input type="range" id="c3-xx" min="1" max="19" step="1" value="6">
      </div>
    </div>
    <div id="c3-fig3"></div>
    <div class="viz-readout" id="c3-readout3"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c3-fig3");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var sIn = document.getElementById("c3-start"), xIn = document.getElementById("c3-xx"),
        out = document.getElementById("c3-readout3");
    function draw() {
      var beta = +sIn.value, x = +xIn.value, n = 20;
      document.getElementById("c3-start-out").textContent = C.fmt(beta, 1);
      document.getElementById("c3-xx-out").textContent = x;
      var target = Math.log((x / n) / (1 - x / n));
      var hist = [beta], weights = [];
      for (var t = 0; t < 12; t++) {
        var p = 1 / (1 + Math.exp(-beta));
        var w = n * p * (1 - p);
        var z = beta + (x / n - p) / (p * (1 - p));
        weights.push(w);
        beta = z; // 单参数无截距设计：加权最小二乘解即 z
        hist.push(beta);
      }
      var chart = new C.Chart(host, { height: 300, xDomain: [0, 12], yDomain: [-3, 3.5],
        xLabel: "迭代步 t", yLabel: "beta", xTicks: 6, yTicks: 6,
        xFormat: function (v) { return String(Math.round(v)); }, yFormat: function (v) { return C.fmt(v, 1); } });
      chart.setScales([0, 12], [-3, 3.5]).axes();
      var pts = hist.map(function (b, t) { return [t, b]; });
      chart.line(pts, { color: "var(--series-1)", width: 2.2 });
      chart.dots(pts, { color: "var(--series-1)", r: 3.5 });
      chart.hline(target, { color: "var(--series-2)", dash: "4 3", label: "MLE" });
      out.innerHTML = "<p><strong>目标 $\\hat\\beta=" + C.fmt(target, 3) + "$</strong>，从初值 " + C.fmt(+sIn.value, 1) + " 出发，12 步后 $\\beta=" + C.fmt(beta, 3) + "$。</p>" +
        "<p>工作权重 $w=n\\mu(1-\\mu)$ 首步 = " + C.fmt(weights[0], 3) + "，收敛步 = " + C.fmt(weights[weights.length - 1], 3) + "。$\\mu$ 靠近 0/1 时权重变小，因方差大——这正是指数族方差函数进入估计的地方。</p>" +
        "<p>把初值拉到 ±3，看仍收敛到同一橙线；把 $x$ 拉到 1 或 19（近分离），看步子变大、收敛变慢。</p>";
    }
    sIn.oninput = xIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认初值 2.0，猜迭代是否单调逼近 $\hat\beta\approx-0.847$。(2) 换初值到 −3，看收敛路径是否仍到同一处。(3) 把 $x$ 拉到 19，预测步子如何变化。

**最后解释**：IRLS 把「非线性 MLE」化成「反复做加权最小二乘」；权重来自方差函数，是 GLM 区别普通回归的本质。近分离时信息变小，步子变大且可能不收敛。

## 交互演示：图 3.4　2×2 表 → logit / 优势比手算

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.4　2×2 表的 logit 与优势比</p>
    <p class="viz-sub">调四格人数，实时算 $\hat p_T,\hat p_C$、logit、OR 与 $\ln$OR 的标准误。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c3-at">试验组缓解 a <output id="c3-at-out">12</output></label>
        <input type="range" id="c3-at" min="1" max="29" step="1" value="12">
      </div>
      <div class="ctl">
        <label for="c3-ac">对照组缓解 c <output id="c3-ac-out">6</output></label>
        <input type="range" id="c3-ac" min="1" max="29" step="1" value="6">
      </div>
      <div class="ctl">
        <label for="c3-nn3">每组人数 n <output id="c3-nn3-out">30</output></label>
        <input type="range" id="c3-nn3" min="10" max="60" step="5" value="30">
      </div>
    </div>
    <div id="c3-fig4"></div>
    <div class="viz-readout" id="c3-readout4"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c3-fig4");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var aT = document.getElementById("c3-at"), aC = document.getElementById("c3-ac"),
        nIn = document.getElementById("c3-nn3"), out = document.getElementById("c3-readout4");
    function draw() {
      var n = +nIn.value, a = Math.min(+aT.value, n - 1), c = Math.min(+aC.value, n - 1);
      document.getElementById("c3-at-out").textContent = a;
      document.getElementById("c3-ac-out").textContent = c;
      document.getElementById("c3-nn3-out").textContent = n;
      var b = n - a, d = n - c, pT = a / n, pC = c / n;
      var lT = Math.log(pT / (1 - pT)), lC = Math.log(pC / (1 - pC));
      var lor = lT - lC, OR = Math.exp(lor);
      var se = Math.sqrt(1 / a + 1 / b + 1 / c + 1 / d);
      var lo = Math.exp(lor - 1.96 * se), hi = Math.exp(lor + 1.96 * se);
      var chart = new C.Chart(host, { height: 260, xDomain: [-3, 3], yDomain: [0, 3],
        xLabel: "log-odds", yLabel: "", xTicks: 6, yTicks: 3,
        xFormat: function (v) { return C.fmt(v, 0); }, yFormat: function () { return ""; } });
      chart.setScales([-3, 3], [0, 3]).axes();
      chart.dots([[lC, 2], [lT, 2]], { color: "var(--series-1)", r: 7 });
      chart.line([[lC, 2], [lT, 2]], { color: "var(--series-2)", width: 3 });
      chart.label(lC, 2, "对照", { dy: -16, anchor: "middle" });
      chart.label(lT, 2, "试验", { dy: -16, anchor: "middle" });
      chart.label((lC + lT) / 2, 2, "lnOR=" + C.fmt(lor, 2), { dy: 22, anchor: "middle", color: "var(--series-2)" });
      out.innerHTML = "<p><strong>2×2 表：试验 " + a + "/" + n + "，对照 " + c + "/" + n + "</strong></p>" +
        "<p>$\\hat p_T=" + C.fmt(pT, 3) + ",\\ \\hat p_C=" + C.fmt(pC, 3) + "$；$\\mathrm{logit}_T=" + C.fmt(lT, 3) + ",\\ \\mathrm{logit}_C=" + C.fmt(lC, 3) + "$。</p>" +
        "<p>$\\ln\\mathrm{OR}=" + C.fmt(lor, 3) + "$，$\\mathrm{OR}=" + C.fmt(OR, 3) + "$；$\\mathrm{se}(\\ln\\mathrm{OR})=\\sqrt{1/a+1/b+1/c+1/d}=" + C.fmt(se, 3) + "$，95% CI for OR = [" + C.fmt(lo, 3) + ", " + C.fmt(hi, 3) + "]。</p>" +
        "<p>把两格都拉到接近 0 或 $n$：某格变小时 $\\mathrm{se}$ 迅速变大（1/a 主导），这就是稀有事件下 OR 不稳的原因，需加 0.5 校正或精确法。</p>";
    }
    aT.oninput = aC.oninput = nIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 12/30 vs 6/30，先手算 $\mathrm{OR}=(12/18)/(6/24)=2.667$，核对读数。(2) 把 $c$ 拉到 1，看 $\mathrm{se}$ 与 OR 的区间怎么变。(3) 把 $n$ 拉到 60、两格按比例翻倍，看 $\mathrm{se}$ 是否约缩小 $\sqrt2$ 倍。

**最后解释**：logit 系数就是两组 log-odds 之差；$\ln$OR 的标准误只依赖四格倒数之和，与第 1 章 Delta 方法一致。这个手算链条是第 11 章二分类样本量的起点。

## 案例

**教学构造，非原书数据**：某二期试验比较新药（$T$）与对照（$C$）的缓解率，每组 30 人，试验组 12 缓解、对照组 6 缓解。用全章工具走一遍：

1. **建模**（3.2.1–3.2.2）：$Y_i\sim\mathrm{Bern}(p_i)$，logit 联接，$\mathrm{logit}(p_i)=\beta_0+\beta_1 I(T_i)$。
2. **2×2 表**（3.2.2）：$\hat p_T=0.4,\hat p_C=0.2$，$\hat\beta_1=\ln\mathrm{OR}=0.981$，$\mathrm{se}=0.589$，95% CI for OR $=[0.840,8.464]$。
3. **MLE/IRLS**（3.2.3）：因饱和模型，IRLS 一步即收敛到上面闭式解。$\hat\beta_1$ 的 Fisher 信息是 $\mathcal I(\hat\beta_1)=1/\mathrm{se}^2=1/0.3472=2.88$，故 $\mathrm{se}=1/\sqrt{2.88}=0.589$。**注意**：不能把 $n_T p_T(1-p_T)+n_C p_C(1-p_C)=30(0.24)+30(0.16)=12$ 直接当 $\beta_1$ 的信息——那是两组各自「组内信息」的和，而 $\beta_1$ 比较的是两组之差，信息是两组方差倒数之和的倒数：$\mathcal I(\beta_1)=[1/(n_T p_T(1-p_T))+1/(n_C p_C(1-p_C))]^{-1}=[1/7.2+1/4.8]^{-1}=2.88$。
4. **检验**（第 1 章 1.6.3）：Wald $z=0.981/0.589=1.665$，双侧 $p\approx0.096$；结论是「无统计学显著证据」，但 $\hat p_T-\hat p_C=0.2$ 的点估计仍有临床讨论价值。若按第 1 章的双侧 0.05 阈值，这个 2×2 表不能宣布有效；它恰好说明「点估计看起来不错」与「证据是否足够」是两件事。
5. **边界与对比**：若把试验组拉到 29/30、对照 1/30，出现近分离，$\hat\beta_1\to\infty$、$\mathrm{se}$ 爆炸，IRLS 不稳——应改用 Firth / 精确 logistic 或贝叶斯弱信息先验（3.4）；若数据来自 Poisson 计数且方差远大于均值，则 log 联接的 Poisson GLM 会低估标准误，需负二项或准似然。

## 原书例题精讲

原书第 3 章的例子主要嵌在定义与公式之后，没有编号例题。这里挑三处，补完整计算与印刷页定位。

### 例 3.1　Poisson 的 log 联接（印刷页 89）

原书用「$Y_i\sim\mathrm{Poisson}(\mu_i)$，$\mu_i>0$」说明线性模型的 $\mu_i=\mathbf x_i^\top\boldsymbol\beta$ 可能为负，因此取 $\eta_i=\ln\mu_i$。设某不良事件计数的模型为
$$
\ln\mu_i=\beta_0+\beta_1 x_i,\qquad \beta_0=1,\ \beta_1=0.5,
$$
$x_i=0$ 为对照、$x_i=1$ 为试验。则 $\mu_{\text{对照}}=e^1=2.718$，$\mu_{\text{试验}}=e^{1.5}=4.481$，率比 $=e^{0.5}=1.649$。**读法**：log 联接把「加法」变成「乘法」——$\beta_1=0.5$ 表示试验组的事件率是对照的 1.65 倍，而不是「多 0.5 次」。若用恒等联接，$\mu$ 可能被估成负数，且方差函数 $V(\mu)=\mu$ 被忽略。

### 例 3.2　Logistic 似然的显式形式（印刷页 90）

原书把 Bernoulli 似然写成
$$
L(\boldsymbol\beta\mid\mathbf y)=\exp\left\{\sum_{i=1}^n\left[y_i\mathbf x_i^\top\boldsymbol\beta-\ln(1+e^{\mathbf x_i^\top\boldsymbol\beta})\right]\right\}.
$$
取单参数（只有截距）$n=20,x=6$：$\ell(\beta)=6\beta-20\ln(1+e^\beta)$。求导：
$$
\ell'(\beta)=6-20\frac{e^\beta}{1+e^\beta}=0
\iff \frac{e^\beta}{1+e^\beta}=0.3
\iff \hat\beta=\mathrm{logit}(0.3)=-0.847.
$$
二阶导 $\ell''(\beta)=-20\mu(1-\mu)$，在 $\hat\beta$ 处 $-20\times0.21=-4.2$，故 Fisher 信息 $4.2$、$\mathrm{se}=1/\sqrt{4.2}=0.488$。**读法**：logistic 的 MLE 没有闭式解（除非只有截距），但单参数时 score 方程可手解；多参数时要用 IRLS/牛顿法。这个例子也是图 3.2、图 3.3 的基准。

### 例 3.3　Probit 潜变量与尺度不可辨识（印刷页 94）

原书设 $Y_i^*=\mathbf x_i^\top\boldsymbol\beta+U_i$，$U_i\sim\mathrm N(0,1)$，$Y_i=I(Y_i^*>0)$，则
$$
P(Y_i=1\mid\mathbf x_i)=P(U_i>-\mathbf x_i^\top\boldsymbol\beta)=\Phi(\mathbf x_i^\top\boldsymbol\beta).
$$
若把 $Y^*$ 与 $\boldsymbol\beta$ 同时乘以 $c>0$、$U_i$ 标准差乘以 $c$，观测 $Y_i$ 不变：
$$
P(cY_i^*>0)=P(Y_i^*>0).
$$
所以 $\boldsymbol\beta$ 的绝对尺度不可辨识，必须固定 $\mathrm{var}(U_i)=1$。**临床含义**：probit 系数不能直接解释为「概率变化多少」，要乘 $\phi(\mathbf x^\top\boldsymbol\beta)$ 或换算成预测概率；报告时应给预测概率/边际效应，而不是只给 $\beta$。

## 练习

<div class="exercise">
<div class="ex-num">练习 3.1　归类：三种终点的分布与联接</div>
<p>为 ① 收缩压（mmHg）、② 是否缓解、③ 6 个月内不良事件次数 各选一个指数族分布 + 自然联接，并说理由。</p>
<details><summary>展开答案</summary>
<div><p>① 正态 + 恒等：连续、对称、方差近似恒定。② Bernoulli + logit（自然联接）：取值 0/1、方差 $\mu(1-\mu)$，logit 把 $\eta$ 压进 $(0,1)$。③ Poisson + log：非负计数、$V(\mu)=\mu$，log 保证 $\mu>0$。若③过离散则换负二项/准 Poisson。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.2　推导：Bernoulli 的方差函数</div>
<p>由指数族 $b(\theta)=\ln(1+e^\theta)$ 推导 $\mu=b'(\theta)$、$V(\mu)=b''(\theta)=\mu(1-\mu)$，并说明它为何破坏线性模型的同方差假设。</p>
<details><summary>展开答案</summary>
<div><p>$b'(\theta)=\frac{e^\theta}{1+e^\theta}=\mu$；$b''(\theta)=\frac{e^\theta}{(1+e^\theta)^2}=\mu(1-\mu)$。故 $\var(Y)=a(\phi)V(\mu)=\mu(1-\mu)$ 随均值变化，在 $\mu=0.5$ 最大、$\mu\to0/1$ 趋零。线性模型假设 $\var$ 与 $\mu$ 无关（常数 $\sigma^2$），这里不成立，因此需 IRLS 权重而非普通最小二乘。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.3　推导：IRLS 权重从哪来</div>
<p>写出加权最小二乘的权重 $w_i$，并代入 Bernoulli-logit 化简；说明为什么均值靠近 0/1 的观测权重小。</p>
<details><summary>展开答案</summary>
<div><p>$w_i=1/[V(\mu_i)(g'(\mu_i))^2]$。Bernoulli-logit：$V=\mu(1-\mu)$，$g'(\mu)=1/[\mu(1-\mu)]$，故 $w_i=\mu_i(1-\mu_i)$。$\mu\to0$ 或 $1$ 时 $w\to0$：在 logit 尺度上，单个观测对 $\beta$ 的 Fisher 信息正是 $\mu(1-\mu)$，边界处信息少；同时工作响应 $z=\eta+(y-\mu)/[\mu(1-\mu)]$ 的分母极小、数值极不稳定，所以权重自动下调，避免这些低信息观测过度拉动迭代。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.4　推导：Delta 方法与 logit 标准误</div>
<p>$n=20,x=6$。用 Delta 方法从 $\mathrm{se}(\hat p)$ 推 $\mathrm{se}(\mathrm{logit}\,\hat p)$，再与 Fisher 信息 $1/\sqrt{n\hat p(1-\hat p)}$ 核对。</p>
<details><summary>展开答案</summary>
<div><p>$\hat p=0.3$，$\mathrm{se}(\hat p)=\sqrt{0.3\times0.7/20}=0.1025$。$g'(p)=1/[p(1-p)]=1/0.21=4.762$，故 $\mathrm{se}(\mathrm{logit})=4.762\times0.1025=0.488$。Fisher 信息 $\mathcal I=n\mu(1-\mu)=4.2$，$1/\sqrt{4.2}=0.488$。两条路一致，验证了 3.2.3 的手算例。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.5　反例与边界：完全分离</div>
<p>数据：剂量 $\ge 3$ 的 10 人全缓解、$<3$ 的 10 人全未缓解。用 logistic 拟合「剂量指示」系数会怎样？给两种补救。</p>
<details><summary>展开答案</summary>
<div><p>存在完全分离：MLE $\hat\beta\to+\infty$，似然单调增无内点极大，IRLS 不收敛，报告的标准误巨大或软件报警。补救：① Firth 惩罚似然（加 Jeffreys 先验惩罚）；② 贝叶斯弱信息 proper 先验（3.4）；③ 精确 logistic；④ 若合理，合并剂量层。根因是「数据对某个参数组合提供无穷信息」的边界情形，不是软件 bug。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.6　反例与边界：过离散</div>
<p>Poisson GLM 拟合不良事件计数，残差方差是均值的 4 倍。直接用它报 $\mathrm{se}$ 有什么后果？怎么修？</p>
<details><summary>展开答案</summary>
<div><p>标准 Poisson 假设 $\var=\mu$，实际 $\var=4\mu$ 时模型-based $\mathrm{se}$ 被低估约一半（$\sqrt{4}=2$ 倍），置信区间过窄、假阳性膨胀。补救：估计离散参数 $\hat\phi=4$ 并用准 Poisson（$\mathrm{se}\times\sqrt{\hat\phi}$）、换负二项、或用稳健夹心方差。第 1 章 1.2.1 的 Beta-binomial 过度离散是二分类里的对应物。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.7　数值/代码：2×2 表 OR 与区间</div>
<p>试验 12/30、对照 6/30，手算 OR、$\ln$OR 的 $\mathrm{se}$ 与 95% CI；写 R 代码核对。</p>
<details><summary>展开答案</summary>
<div><p>$\mathrm{OR}=(12/18)/(6/24)=2.667$，$\ln\mathrm{OR}=0.981$，$\mathrm{se}=\sqrt{1/12+1/18+1/6+1/24}=\sqrt{0.3472}=0.589$，95% CI for OR $=[\exp(0.981-1.96\times0.589),\exp(0.981+1.96\times0.589)]=[0.840,8.464]$。R：<code>a&lt;-12;b&lt;-18;c&lt;-6;d&lt;-24;lor&lt;-log((a*d)/(b*c));se&lt;-sqrt(1/a+1/b+1/c+1/d);exp(c(lor-1.96*se,lor+1.96*se))</code>。见 `code/chapter-03.R` 第 2 节；区间跨 1，与 Wald $p\approx0.096$ 一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.8　数值/代码：IRLS 与 glm() 对照</div>
<p>对 $n=20,x=6$ 的单参数 logistic，手写 6 步 IRLS，报告收敛值，并与 `glm(cbind(x,n-x)~1,family=binomial)` 对照。</p>
<details><summary>展开答案</summary>
<div><p>IRLS 从 $\beta_0=2$ 出发，几步内收敛到 $\mathrm{logit}(0.3)=-0.8473$。`glm` 给 $\hat\beta=-0.8473,\ \mathrm{se}=0.4879$，与 Fisher 信息 $1/\sqrt{4.2}=0.488$ 一致。见 `code/chapter-03.R` 第 3 节的真实输出。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.9　概念：logit vs probit 系数</div>
<p>同一数据下 logit 系数约是 probit 的 1.7 倍，能否说「logit 模型发现效应更大」？</p>
<details><summary>展开答案</summary>
<div><p>不能。差别来自潜变量误差尺度的约定（logistic 方差 $\pi^2/3$ vs 正态方差 1），不是效应大小。要比较应换算成预测概率差或边际效应（如平均边际效应），或在相同 $\mu$ 下比较 $\mathrm{d}\mu/\mathrm{d}x$。3.5 的「尺度不可辨识」正是此点。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.10　设计判断：贝叶斯 GLM 何时必要</div>
<p>小样本、出现分离、且要借历史信息时，频率 MLE 与贝叶斯 GLM 各会怎样？</p>
<details><summary>展开答案</summary>
<div><p>频率 MLE：分离下发散、标准误不可用（练习 3.5）。贝叶斯 GLM：proper 弱信息先验把后验收住，可直接给 $\beta$ 的可信区间与 $P(\beta>0\mid y)$，且可用幂方先验借历史（第 2 章 2.2.5）；代价是需选先验、做 MCMC/近似、报告先验敏感性。第 6 章疗效-毒性 Probit 模型正是这种小样本场景。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.11　推导：Poisson 的指数族形式与 $V(\mu)=\mu$</div>
<p>把 $P(Y=y)=e^{-\mu}\mu^y/y!$ 写成指数族形式，认出 $\theta,b(\theta),a(\phi)$，并推导 $\E Y=\mu$、$\var(Y)=\mu$。</p>
<details><summary>展开答案</summary>
<div><p>$e^{-\mu}\mu^y/y!=\exp\{y\ln\mu-\mu-\ln y!\}$。取 $\theta=\ln\mu$，$b(\theta)=e^\theta$，$a(\phi)=1$，$c(y,\phi)=-\ln y!$。$b'(\theta)=e^\theta=\mu$，$b''(\theta)=e^\theta=\mu$，故 $\E Y=\mu$、$\var(Y)=a(\phi)b''(\theta)=\mu$。**注意**：Poisson 的均值=方差不是额外假设，而是指数族结构的推论；过离散时这个等式被破坏，需准似然/负二项。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.12　推导：Poisson-log 的 IRLS 权重</div>
<p>对 log 联接的 Poisson GLM，推导工作权重 $w_i=1/[V(\mu_i)(g'(\mu_i))^2]$ 的显式形式，并解释为什么它随均值增大。</p>
<details><summary>展开答案</summary>
<div><p>$V(\mu)=\mu$，$g(\mu)=\ln\mu$，$g'(\mu)=1/\mu$，故 $w_i=1/[\mu_i\cdot(1/\mu_i)^2]=\mu_i$。均值越大，权重越大：Poisson 的方差等于均值，均值大的观测虽然绝对波动大，但相对信息（方差倒数）也大；这与 Bernoulli 的 $w=\mu(1-\mu)$ 相反——后者在 $\mu\to0/1$ 时信息趋零。**直觉**：不同分布的方差函数决定了「哪些观测更值得信任」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.13　推导：logit 与 probit 的边际效应</div>
<p>分别写出 logit 与 probit 模型中 $\partial P(Y=1\mid x)/\partial x$ 的表达式，并说明为什么同一个 $\beta$ 在不同基线风险下对应不同的概率变化。</p>
<details><summary>展开答案</summary>
<div><p>logit：$\mu=\mathrm{logit}^{-1}(\eta)$，$\partial\mu/\partial x=\beta\mu(1-\mu)$。probit：$\mu=\Phi(\eta)$，$\partial\mu/\partial x=\beta\phi(\eta)=\beta\phi(\Phi^{-1}(\mu))$。两者都在 $\mu=0.5$ 附近最大、在 $\mu\to0/1$ 时趋零；故同一个 $\beta$ 在基线风险 0.1 时只带来很小的绝对概率变化，在 0.5 时最大。报告应给平均边际效应或特定基线下的预测概率，不能只给 $\beta$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.14　数值/代码：2×2 表的正确标准误</div>
<p>试验 12/30、对照 6/30。有人算 $\mathrm{se}(\ln\mathrm{OR})=\sqrt{1/12+1/18+1/6+1/24}=0.471$，错在哪？给出正确值、OR 的 95% CI 与 Wald p 值。</p>
<details><summary>展开答案</summary>
<div><p>逐项算是 $1/12=0.0833$、$1/18=0.0556$、$1/6=0.1667$、$1/24=0.0417$，和 $=0.3472$，开方 $=0.589$，不是 0.471。$\ln\mathrm{OR}=0.981$，95% CI $=\exp(0.981\pm1.96\times0.589)=[0.840,8.464]$；Wald $z=0.981/0.589=1.665$，双侧 $p\approx0.096$。**结论**：区间跨 1、p>0.05，不能宣布统计学显著；点估计 OR=2.67 看起来不错，但样本量不足。这个错误在案例 3.1 已修正，说明「手算 + R 复核」的必要性。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.15　反例/边界：完全分离的三种补救</div>
<p>剂量 $\ge3$ 的 10 人全缓解、$<3$ 的 10 人全未缓解。logistic 的 MLE 是什么？比较 Firth、贝叶斯弱先验、精确 logistic 三种补救的差别。</p>
<details><summary>展开答案</summary>
<div><p>完全分离：似然在 $\beta_1\to+\infty$ 时单调增，MLE 不存在（或说在无穷远处），IRLS 不收敛、$\mathrm{se}$ 爆炸。补救：① **Firth**：加 Jeffreys 先验惩罚，把 MLE 拉回有限值，偏差更小；② **贝叶斯弱先验**：proper 先验使后验 proper，给可信区间，可借历史（第 2 章）；③ **精确 logistic**：条件似然/精确分布，适合小样本但计算复杂。三者都不能「创造信息」——分离数据本身对效应大小提供的信息很少，报告时必须说明区间很宽。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.16　设计判断：剂量-毒性用 logit 还是 probit</div>
<p>一期 CRM/BOIN 的剂量-毒性模型，为什么常用 probit/logistic 而不是线性概率模型？两者选哪个更好？</p>
<details><summary>展开答案</summary>
<div><p>线性概率模型 $P(\text{DLT})=\beta_0+\beta_1 d$ 可能给出 <0 或 >1 的预测，且方差 $p(1-p)$ 随剂量变，普通最小二乘标准误错。probit/logit 把 $\mu$ 限制在 $(0,1)$，且方差函数自动随均值变。probit 的潜变量正态假设与「耐受阈值」的生理直觉一致，CRM 常用；logit 的系数是 log-OR、解释更直观，BOIN/临床更熟悉。两者在中部几乎重合，选哪个对 MTD 推荐影响通常小于骨架/先验的选择；**关键是预先规定、做敏感性分析**。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.17　概念：模型-based 与稳健标准误</div>
<p>Poisson GLM 的模型-based $\mathrm{se}$ 与稳健（夹心）$\mathrm{se}$ 分别在什么假设下一致？过离散时哪个更可信？</p>
<details><summary>展开答案</summary>
<div><p>模型-based $\mathrm{se}$ 在「方差函数 $V(\mu)$ 正确、观测独立」下一致；稳健夹心 $\mathrm{se}$ 只要求均值模型正确、观测独立，不要求方差函数正确。过离散时模型-based 低估方差（因为假设 $\var=\mu$），稳健 $\mathrm{se}$ 更可信；但稳健 $\mathrm{se}$ 在样本小、聚类数少时可能偏小/不稳定，需有限样本校正。若过离散严重，换负二项/准似然比只换稳健 $\mathrm{se}$ 更有效，因为后者只修标准误、不修点估计。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 广义线性模型 | generalized linear model (GLM) | 指数族 + 联接函数 + 线性预测子 |
| 线性预测子 | linear predictor | $\eta=\mathbf x^\top\boldsymbol\beta$ |
| 指数分布族 | exponential family | $f=\exp\{(y\theta-b(\theta))/a(\phi)+c\}$ |
| 自然参数 | natural / canonical parameter | $\theta$ |
| 离散参数 | dispersion parameter | $\phi$，控制方差尺度 |
| 累积量函数 | cumulant function | $b(\theta)$，其导给均值与方差 |
| 方差函数 | variance function | $V(\mu)=b''(\theta(\mu))$ |
| 联接函数 | link function | $g(\mu)=\eta$ |
| 自然联接 | canonical link | 取 $\theta=\eta$ |
| logit 联接 | logit link | $\ln[\mu/(1-\mu)]$ |
| probit 联接 | probit link | $\Phi^{-1}(\mu)$ |
| 对数联接 | log link | $\ln\mu$，计数/正值 |
| 恒等联接 | identity link | $g(\mu)=\mu$，线性模型 |
| 优势 | odds | $p/(1-p)$ |
| 优势比 | odds ratio (OR) | 两组优势之比 |
| 对数优势比 | log odds ratio | logistic 的回归系数 |
| 最大似然估计 | maximum likelihood estimate | GLM 无闭式解，用 IRLS |
| score 方程 | score equation | $\mathbf X^\top(\mathbf y-\boldsymbol\mu)=0$（自然联接） |
| Fisher 信息 | Fisher information | 似然曲率，给标准误 |
| 迭代重加权最小二乘 | iteratively reweighted least squares (IRLS) | 反复做加权最小二乘 |
| 工作响应 | working response | $z=\eta+(y-\mu)g'(\mu)$ |
| 完全分离 | complete separation | 某协变量完美预测结局，MLE 发散 |
| 过离散 | overdispersion | 方差大于模型假定 |
| 准似然 | quasi-likelihood | 用估计的 $\phi$ 修正标准误 |
| 潜变量模型 | latent variable model | $Y=I(Y^*>0)$ |
| 阈值化 | thresholding | 连续潜变量转二分类 |
| 尺度不可辨识 | scale non-identifiability | 潜变量单位任意，须固定误差方差 |
| 贝叶斯 GLM | Bayesian GLM | 后验无闭式解，用 MCMC/拉普拉斯 |
| Firth 惩罚 | Firth correction | 用 Jeffreys 先验惩罚消除分离偏倚 |
| 得分向量 | score vector | 对数似然的一阶导向量 |
| Hessian 矩阵 | Hessian matrix | 对数似然的二阶导矩阵 |
| 偏差 | deviance | 饱和模型与拟合模型对数似然之差的两倍 |
| Pearson 残差 | Pearson residual | $(y-\hat\mu)/\sqrt{V(\hat\mu)}$ |
| 离散参数 | dispersion parameter | 控制方差尺度的 $\phi$ |
| 准似然 | quasi-likelihood | 只指定均值-方差关系的拟似然 |
| 边际效应 | marginal effect | $\partial\mu/\partial x$ |
| 平均边际效应 | average marginal effect (AME) | 对观测平均的边际效应 |
| offset | offset | 已知的加性线性预测项（如 log 暴露时间） |
| ROC 曲线 | receiver operating characteristic curve | 灵敏度 vs 1-特异度 |
| AUC | area under the ROC curve | 区分度指标 |
| 校准 | calibration | 预测概率与实际发生率的一致性 |
| Hosmer–Lemeshow 检验 | Hosmer–Lemeshow test | 分组校准检验 |
| Brier 分数 | Brier score | 预测概率的均方误差 |
| 方差膨胀因子 | variance inflation factor (VIF) | 共线诊断 |
| Cook 距离 | Cook's distance | 影响点诊断 |
| Gauss–Markov 定理 | Gauss–Markov theorem | OLS 在四条假设下是 BLUE |
| 夹心标准误 | sandwich standard error | 稳健标准误 |

## 易错点

1. **对二分类硬套线性概率模型**：预测值可越出 $[0,1]$，且方差非常数；应改用 logit/probit。
2. **把 $V(\mu)$ 当常数**：Bernoulli 的 $\mu(1-\mu)$、Poisson 的 $\mu$ 都随均值变，这是 IRLS 权重存在的理由。
3. **混淆 logit / probit 系数大小**：差约 1.7 倍只是尺度约定，比效应要换算成概率尺度。
4. **用 log 联接到二分类**：$\mu=e^\eta$ 可大于 1，非法概率。
5. **忽略完全分离**：MLE 发散、$\mathrm{se}$ 爆炸，须惩罚/贝叶斯/精确法。
6. **Poisson 过离散仍用模型-based $\mathrm{se}$**：低估标准误、假阳性膨胀，须准似然/负二项。
7. **把自然联接当唯一选择**：probit 等非自然联接也可估，只是失去 score 简化。
8. **IRLS 不收敛就硬报结果**：近分离、初值差、共线都会导致；须诊断迭代轨迹与权重。
9. **把 $\ln$OR 的 $\mathrm{se}$ 与模型-based $\mathrm{se}$ 混为一谈**：前者用观测四格、后者用拟合概率，饱和模型下数值可不同，口径要说明。
10. **零格 OR 不校正**：某格为 0 时 $\ln$OR 与 $\mathrm{se}$ 发散，需 +0.5 连续性校正或精确法。
11. **潜变量尺度不固定就解释系数**：$\boldsymbol\beta$ 与 $\varepsilon$ 方差可同时缩放，必须约定。
12. **贝叶斯 GLM 用 improper 先验**：分离数据下后验可能 improper，须用弱信息 proper 先验。
13. **把 GLM 的「线性」误解为 $Y$ 线性**：线性的是 $\eta=g(\mu)$，不是 $\mu$ 本身也不是 $Y$。
14. **照抄 OCR 公式**：原书整理把绝对值识别成 `\rangle`、分段函数变竖线；关键公式回 PDF 核对。
15. **沿用上一本英文书的符号/数据**：本书 $\mathbf x$ 不加粗规则、$p(\cdot)$ 用法、1 基下标都不同，按本讲符号表。
16. **手算 $\mathrm{se}(\ln\mathrm{OR})$ 加错项**：$\sqrt{1/12+1/18+1/6+1/24}=0.589$ 不是 0.471；逐项写清、用 R 复核。
17. **把模型-based $\mathrm{se}$ 当稳健 $\mathrm{se}$**：过离散/误设时模型-based 低估；主分析应说明用哪种，必要时用夹心。
18. **把系数当边际效应**：logit 的 $\beta$ 是 log-OR，概率变化还要乘 $\mu(1-\mu)$；不同基线风险下差别很大。
19. **直接比 logit 与 probit 系数**：差约 1.6–1.8 倍是尺度约定；应换算成 AME/预测概率。
20. **用偏差 $D$ 的 p 值判断模型好坏**：大样本下微小误设也显著，小样本下功效低；看残差图与校准。
21. **AUC 高就以为模型好**：AUC 只看排序，不看校准；概率预测还要校准图/Brier。
22. **Poisson 率忘记 offset**：不同随访时间的计数要用 $\ln t$ 作 offset，否则率被 Exposure 混杂。
23. **把 Gamma 的自然联接写成 log**：Gamma 的自然联接是 $\eta=1/\mu$（inverse），log 是常用但非自然联接；两者都可估，解释不同。
24. **分离数据硬报 MLE**：完全分离时 MLE 不存在，IRLS 不收敛；用 Firth/贝叶斯/精确法并说明区间很宽。

## 原书问题记录

| 位置 | 现象 | 处理 |
|---|---|---|
| 3.6 小结（印刷页 82） | HTML 出现两个 3.6 小结标题 | 判定为整理重复；本讲只保留一个，标「待核」 |
| 3.2.3 参数估计 | IRLS 权重公式 OCR 可能缺 $a(\phi)$ 或括号 | 待核：回 PDF 印刷页 76–77 核对；本讲按标准费雪得分形式重写并注明 |
| 章内表格 | 分布/联接对照表多为位图，文本层无数字 | 待核：本讲按标准指数族表重建，标「领域共识」，不冒充原书表 |
| 3.5 潜变量 | 原书未显式讨论尺度不可辨识 | 教学补充：本讲补一段推导并标注，不冒充原书结论 |
| 表 3.1（印刷页 88） | 四种指数族分布的 $b(\theta)$、$V(\mu)$ 以位图呈现，文本层无表内数字 | 待核：回 PDF 印刷页 88 对表；本讲按标准指数族重算并标「领域共识」 |
| (3.4) 附近（印刷页 90） | 原书写 $\sqrt n(\hat\beta-\beta)\sim N(0,I^{-1})$，CI 用 $I^{-1}/n$；若 $I$ 是总信息还是单观测信息，需确认 | 待核：本讲统一把 $I$ 当总信息，CI 用 $I(\hat\beta)^{-1}$ 的对角元；若按单观测信息，需除以 $n$ |
| 3.3 贝叶斯线性模型（印刷页 91–93） | 原书对 $\tau=\sigma^{-2}$ 用 Gamma 先验；本讲为简化先固定 $\sigma^2$，只给 $\beta$ 的条件后验 | 教学简化：本讲在 3.3 注明；完整正态–Gamma 后验见原书或第 2 章分层模型 |

> 说明：以上「待核」项在对应精读时回 PDF 核实；核实前不当作定论。

## 复现记录

- 环境：R 4.6.0（以集成者实际运行为准）。
- 脚本：`code/chapter-03.R`，固定种子 `20261203`；只用 R 基础包（含 `stats::glm`）。
- 复算内容：① 2×2 表 logit/OR/$\ln$OR 标准误（图 3.4、练习 3.7）；② 单参数 Logistic MLE、Fisher 信息与 Delta 方法对照（图 3.2、练习 3.4）；③ IRLS 手写 6 步与 `glm()` 对照（图 3.3、练习 3.8）；④ 联接函数逆映射数值（图 3.1）；⑤ 过离散下准 Poisson 标准误修正演示。
- 实际运行（2026-11-07，命令 `/usr/bin/time -p Rscript code/chapter-03.R`）：

```text
R: R version 4.6.0 (2026-04-24) 

[1] 联接函数逆映射 mu = g^-1(eta)
  eta=-2 logit=0.1192 probit=0.0228 log=0.1353 identity=-2
  eta=0 logit=0.5 probit=0.5 log=1 identity=0
  eta=2 logit=0.8808 probit=0.9772 log=7.3891 identity=2

[2] 2x2 表 试验 12/30, 对照 6/30
pT= 0.4  pC= 0.2  lnOR= 0.9808  OR= 2.6667 
se(lnOR)=0.5893 95% CI for OR = [0.8402, 8.4636]

[3] 单参数 Logistic n=20, x=6
phat= 0.3  betahat=logit(phat)= -0.8473 
Fisher 信息 I= 4.2  se(Fisher)= 0.488  se(Delta)= 0.488 

[4] IRLS 从 beta0=2 出发
迭代轨迹 = 2 -> -3.5317 -> 6.3028 -> -376.3615 -> 8.48847305531975e+162 -> -Inf -> NaN 
glm(): betahat= -0.8473  se= 0.488 

[5] 过离散：Poisson 模型-based se 与准 Poisson 修正
phi_hat=4 se(准 Poisson)=se*sqrt(phi)=0.5（原 0.25）

完成。
real 0.08
user 0.05
sys 0.01
```

- 未执行：无。本脚本退出码 0；上方 `real` 行为实际耗时。

## 复习清单

- [ ] 我能说出二分类/计数终点为何不能直接用正态线性模型。
- [ ] 我能写出指数分布族通式，并认出正态/Bernoulli/Poisson/Gamma 的 $b(\theta)$ 与 $V(\mu)$。
- [ ] 我能推导 Bernoulli 的 $\mu=b'(\theta)$、$V=\mu(1-\mu)$。
- [ ] 我能定义联接函数，并说出 logit/probit/log/恒等各自的值域保证。
- [ ] 我知道自然联接是什么、非自然联接能否估计。
- [ ] 我能用 2×2 表手算 logit、OR、$\ln$OR 与其标准误。
- [ ] 我能写 Bernoulli GLM 的 score 方程与 Fisher 信息。
- [ ] 我能推导 IRLS 的加权最小二乘步，并化简 Bernoulli-logit 的权重。
- [ ] 我知道 $\mathrm{se}(\mathrm{logit}\,\hat p)$ 与 Fisher 信息、Delta 方法三者一致。
- [ ] 我能解释完全分离、过离散、错用联接三种失效及补救。
- [ ] 我能写出贝叶斯线性模型的后验闭式解。
- [ ] 我知道贝叶斯 GLM 为何通常没有闭式后验、常用哪些近似。
- [ ] 我能用潜变量阈值化推出 probit 与 logit，并解释尺度不可辨识。
- [ ] 我知道 logit/probit 系数不可直接比大小。
- [ ] 我能用 `glm()` 对照手写 IRLS 的结果。
- [ ] 我知道零格 OR 要加校正。
- [ ] 我能把 `pagemark p.N` 换算成印刷页（减 14）。
- [ ] 我能复现 `code/chapter-03.R` 的 IRLS 与 OR 数值。
- [ ] 我知道本章哪些内容是「教学补充」而非原书正文。
- [ ] 我能说出线性模型的四条假设与各自的诊断图。
- [ ] 我能写出 Gauss–Markov 定理的结论与前提。
- [ ] 我能把 Poisson、Gamma 写成指数族并算出 $V(\mu)$。
- [ ] 我能解释离散参数 $\phi$ 在 Bernoulli/Poisson/正态/Gamma 中分别是什么。
- [ ] 我能写出 score 向量与 Fisher 信息矩阵的矩阵形式。
- [ ] 我能解释偏差 $D$ 与 Pearson 卡方的用途和局限。
- [ ] 我能区分模型-based 与夹心标准误，并说出过离散时用哪个。
- [ ] 我能把 logit/probit 系数换算成边际效应或预测概率差。
- [ ] 我能解释 AUC 与校准的区别，并说出至少两个校准指标。
- [ ] 我能用 VIF/Cook 距离诊断共线与影响点。
- [ ] 我能说出 Poisson 率模型为什么需要 offset。
- [ ] 我知道 Gamma 的自然联接是 inverse 而不是 log。
- [ ] 我能说出完全分离的三种补救及其代价。
- [ ] 我能按 3.7 的表说出 GLM 在第 6、7、9、10、11、12 章的接口。

## 延伸阅读

- 原书第 3 章（印刷页 72–82）给出指数族、联接函数、MLE/IRLS、贝叶斯线性模型、贝叶斯 GLM 与潜变量模型；本讲补了矩阵推导、诊断、边际效应与设计接口。
- 原书参考文献（印刷页 323–342）中与本章相关的经典包括 Nelder–Wedderburn 的 GLM 原始论文、McCullagh–Nelder 的 *Generalized Linear Models*、Firth 的惩罚似然；具体页码以原书参考文献为准。
- 想深入 GLM，可读 McCullagh & Nelder；想深入临床预测模型，可读 Steyerberg 的 *Clinical Prediction Models*（区分度/校准/决策曲线）。这些是**领域经典**，不冒充原书内容。
- 代码练习：跑 `code/chapter-03.R`，改 2×2 表四格与 `glm()` 的 `family`，观察 OR、标准误与 IRLS 轨迹；再试 `glm(..., family=quasipoisson)` 看准 Poisson 标准误如何放大。

> **下一讲**：[第 4 章　生存分析](04-survival-analysis.html) —— 当结局是「到事件发生的时间」且有人随访结束仍没发生（删失），均值与线性回归都不再够用；用风险集、KM 曲线与 Cox 模型把时间维度补上。
