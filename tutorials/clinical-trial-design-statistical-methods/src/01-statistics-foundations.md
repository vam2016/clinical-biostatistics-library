# 第 1 章　统计学基础

> **一句话地图**：后面 12 章的所有设计方法，都要先把「病人 + 结局」写成随机变量与分布，再用似然、区间和检验做推断——本章就是把这套语言一次备齐的临床/统计桥梁；它是全书四章基础的第一章，读到第 7 章 CRM 与第 12 章成组序贯时会反复回来查。属于「工具准备」而非某一期试验，先修只需一元微积分、基础概率与线性回归。

## 学习目标

读完这一讲，你应该能够：

1. 说出一个临床结局（如 DLT、缓解、生存时间）为什么可以、以及应该被建模成哪种随机变量；
2. 写出常见离散/连续分布的 pmf 或 pdf、期望与方差，并判断某个终点适合哪一个；
3. 用可手算的小例子推导二项分布的期望与方差，说明它与 Bernoulli 试验的关系；
4. 解释正态、卡方、t、F 四个分布之间的构造关系，并说出各自出现在哪种检验里；
5. 用一阶泰勒展开推导 Delta 方法，并用它近似一个非线性估计量的方差；
6. 解释中心极限定理成立的条件，并给出一个它失效的反例；
7. 写出似然函数、score 方程与 Fisher 信息，求一个单参数模型的 MLE 与标准误；
8. 推导已知方差时正态均值的置信区间，并正确解释「95%」的含义；
9. 区分 Wald、似然比、得分三种检验，说出双侧检验的 p 值怎么算；
10. 判断一个方法在假设被破坏（独立性、方差有限、模型误设）时会怎样失效；
11. 复现本讲的 CLT 覆盖率与 Delta 方法数值模拟，说明种子与重复次数的影响。

## 先修检查

| 概念 | 在哪用 | 一句话回顾 |
|---|---|---|
| 随机变量、期望、方差 | 1.2 全章 | 分布描述取值规律；期望是长期平均，方差是离散程度 |
| 微积分（求导、泰勒展开、积分换元） | 1.5、1.6 | 密度积分得概率，导数为零给极值，一阶展开给近似 |
| 概率（条件概率、独立性） | 1.2、1.3 | $P(A\cap B)=P(A)P(B)$ 当且仅当独立 |
| 假设检验、p 值、$\alpha$ | 1.6.3 | 在 $H_0$ 下控制错误拒绝率；p 值是极端程度不是 $H_0$ 概率 |
| 线性回归的最小二乘 | 3.1 的前置 | 用平方误差最小化拟合线性预测子 |

> **先修补课（约 12 行）**：若你对「分布」只记得「正态曲线」，先把这三件事打通。第一，随机变量 $Y$ 是把随机试验结果映成数字的函数，分布 $F(y)=P(Y\le y)$ 完整刻画它的随机性；离散型用 pmf $p(y)$、连续型用 pdf $f(y)$，区别只在求和还是积分。第二，$\E(Y)=\sum y\,p(y)$ 或 $\int y f(y)\dd y$ 是「长期平均」，$\var(Y)=\E[(Y-\E Y)^2]$ 是「平均偏离平方」，两者不是同一件事——$\var$ 大不代表均值难估，因为标准误还要除以 $\sqrt n$。第三，似然把「已观测到的数据」的概率看成未知参数 $\theta$ 的函数 $L(\theta\mid y)$； maximize 它得到 MLE，这在 1.6.1 会成为后面所有模型估计的通用动作。第 00 讲图 0.2 已经用置信区间演练过「重复抽样覆盖率」的直觉，本讲 1.6.2 会把它写成一个可证明的等式。

---

## 1.1 统计学在医学中的应用

> **阅读层级**：主线必读。这一节建立「为什么临床问题需要统计」，不涉及计算。

**临床问题**：一项抗癌新药的一期试验，20 名病人接受不同剂量，结局是「是否出现剂量限制性毒性（DLT）」。医生想知道：哪个剂量是最大耐受剂量（MTD）？为什么不能凭「这一组 3 个人里没出毒性」就下结论？

**为什么需要统计**：单个病人的结局是随机的——同样剂量，有人耐受、有人不耐受。原书（印刷页 1）开宗明义：统计学是「在变异与不确定性中做推断」的工具。临床试验的核心困难是，我们只看到有限个病人、且他们只是目标人群的一个样本；要从样本推到「这个剂量对全体病人的毒性概率」，必须把随机性写进模型，才能量化「结论有多可靠」。

**领域共识**：医学推断里有三类不确定性——抽样变异（谁被招募）、测量误差、以及模型假设（毒性是否随剂量单调）。统计方法不消除它们，而是把它们翻译成概率、区间和错误率，让决策者知道代价。**作者观点**：本书前言强调频率与贝叶斯「各有所依」，第 1 章专讲频率学派这套「把参数当固定、把数据当随机」的语言，第 2 章再补另一套；两章不是替代关系，而是按问题选工具。

**边界**：若结局不是随机而是确定性的（如「按方案给药必发生某事件」），统计推断失去意义；若病人不是来自目标人群（入组标准过窄），再漂亮的区间也推不到临床实践——这是第 5、11 章要处理的外部有效性问题。

### 1.1.1 临床结局的四种基本类型

统计分析的第一步不是选检验，而是**认清终点属于哪一类**。同一个临床问题，终点类型不同，后面的分布、效应量、样本量与设计都会换一套。下表是全书反复使用的分类，建议先背下来。

| 终点类型 | 临床试验例子 | 每名病人的观测 | 常用汇总 | 基本模型 | 后续章节 |
|---|---|---|---|---|---|
| 二分类 | 是否出现 DLT、是否缓解、28 天死亡 | $Y_i\in\{0,1\}$ | 比例 $\hat p$、风险差、RR、OR | Bernoulli / 二项 | 第 7、10、11 章 |
| 计数 | 每名病人的不良事件数、住院次数 | $Y_i\in\{0,1,2,\dots\}$ | 率 $\hat\lambda$、率比 | Poisson / 负二项 | 第 5、10 章 |
| 连续 | 血压变化、生物标志物、生活质量评分 | $Y_i\in\mathbb R$ | 均值差、标准化效应量 | 正态 / t | 第 11 章 |
| 生存时间 | 至疾病进展或死亡的时间，含删失 | $(T_i,\delta_i)$ | 中位生存、HR、生存率 | KM / Cox / AFT | 第 4、11、12 章 |
| 有序/多分类 | 毒性分级 1–5、RECIST 疗效分类 | $Y_i\in\{1,\dots,K\}$ | 累积比例、众数 | 比例优势 / 多项 | 第 5、9 章 |

**为什么先分类**：二分类终点只携带「发生/未发生」一位信息，连续终点携带更多信息但需要分布假设；生存终点还多一个「删失」结构。把连续终点强行二分会损失信息、增大样本量；把二分类终点当连续处理会写出无意义的均值。**教学补充**：这张表也是后面读论文的检查表——看到「主要终点」四个字，先问它属于哪一行。

### 1.1.2 统计在四期试验中的角色

原书（印刷页 15–16）按试验阶段列举了统计的任务。把它们压缩成一张表，后面每章就知道自己站在哪一格：

| 阶段 | 核心问题 | 典型终点 | 统计任务 | 本书章节 |
|---|---|---|---|---|
| 一期 | 剂量爬坡，找 MTD | DLT、毒性分级 | 小样本剂量探寻、控制过毒暴露 | 第 7、8、9 章 |
| 二期 | 有没有初步疗效 | 缓解率、生物标志物 | 两阶段筛选、后验/预测概率 | 第 10 章 |
| 三期 | 确证优效/非劣效/等效 | 临床终点、生存 | 随机化、样本量、成组序贯、第一类错误 | 第 11、12 章 |
| 四期 | 上市后安全与真实世界效果 | 稀有不良事件、长期结局 | 暴露人数、监测、因果推断 | 第 5、11 章 |

**关键差别**：一期关心「哪个剂量安全」，二期关心「值不值得继续」，三期关心「有没有确证性证据」，四期关心「广泛人群里是否仍然安全有效」。统计方法不是按阶段随意换，而是**按问题的不确定性结构换**：一期样本小、剂量间可借信息，所以用 CRM/BOIN；三期要严格控制假阳性，所以用随机化与成组序贯。这个「问题决定方法」的视角，比记住每个方法的名字更重要。

### 1.1.3 推断的三层目标

同一批数据可以回答三类问题，混用会闹笑话：

1. **估计**：效应有多大？给点估计与置信区间（1.6.2）。临床决策更关心「效应大小的区间」，而不是「是否显著」。
2. **检验**：效应是否为零？给 p 值与错误率控制（1.6.3）。它回答「数据与 $H_0$ 有多不相容」，不回答「效应多大」。
3. **预测/决策**：下一个病人会怎样？该不该继续试验？这需要后验预测分布（第 2、10 章）或决策论（第 2.11 节），不能只靠 p 值。

**易错**：把「$p<0.05$」当成「效应大」或「下一个病人会受益」。前者忽略区间宽度，后者忽略个体异质性与外部有效性。

## 1.2 随机变量及统计分布

> **阅读层级**：主线必读（每个分布的「是什么、用在哪」）；推导选读（期望方差的推导）；拓展选读（1.3 多元与 1.4 Copula）。

这一节是全书的工具目录。先立一个统一的记号表，后面 12 章不再重复定义。

| 记号 | 含义 |
|---|---|
| $Y$ | 随机变量（如一名病人的结局）；$y_i$ 为第 $i$ 个观测 |
| $p(y)$ / $f(y)$ | 概率质量函数 / 概率密度函数 |
| $\E(Y)$, $\var(Y)$ | 期望、方差 |
| $\theta$, $\Theta$ | 参数（如毒性概率）与参数空间 |
| $n$, $\bar Y_n$ | 样本量、样本均值 |

判断一个终点用哪个分布，先问两件事：**取值是离散还是连续**，**是否有「成功次数」「等待时间」「计数」「非负时间」这类结构**。下面按这个逻辑串起来。

### 1.2.0 分布选择决策树

把 1.2.1–1.2.2 的清单压缩成一张「先问什么」的流程图，遇到新终点时按顺序问：

1. **取值是离散还是连续？** 离散跳 2，连续跳 3。
2. **离散的结构是什么？**
   - 只有 0/1 两次结果 → Bernoulli；
   - 固定 $n$ 次独立 0/1 的和 → 二项；
   - 每次的 $p$ 本身随机（病人异质）→ Beta 二项；
   - 等第 $r$ 次成功出现 → 负二项（$r=1$ 为几何）；
   - 单位时间/面积内稀有事件计数 → Poisson；
   - 有限总体不放回抽 → 超几何；
   - 一次试验落入 $K$ 类 → 多项。
3. **连续的结构是什么？**
   - 对称、轻尾、可正可负 → 正态；
   - 正值、右偏（浓度、费用、时间）→ 对数正态 / Gamma / Weibull；
   - 取值在 $(0,1)$（比例、概率）→ Beta；
   - 平方和、方差、似然比 → 卡方；
   - 两个方差之比 → $F$；
   - 小样本均值、方差未知 → $t$；
   - 尾部极厚、方差不存在 → Cauchy（警告：不要用正态近似）。
4. **是否多个相关终点？** 是 → 多元正态 / Dirichlet / Wishart；边缘不同、相关结构单独建模 → Copula。

**一张随身表**（期望与方差均按 1.2.1–1.2.2 的参数化）：

| 分布 | 参数 | 期望 | 方差 | R 函数 | 临床试验中的典型用途 |
|---|---|---|---|---|---|
| Bernoulli | $p$ | $p$ | $p(1-p)$ | `dbinom(1,1,p)` | 单个病人的 DLT/缓解 |
| 二项 | $n,p$ | $np$ | $np(1-p)$ | `dbinom` | 一组病人的事件数 |
| Beta 二项 | $n,\alpha,\beta$ | $\frac{n\alpha}{\alpha+\beta}$ | $\frac{n\alpha\beta(\alpha+\beta+n)}{(\alpha+\beta)^2(\alpha+\beta+1)}$ | `dbinom`+`dbeta` 数值积分 | 过离散的二分类、后验预测 |
| 负二项 | $r,p$ | $\frac{rp}{1-p}$ | $\frac{rp}{(1-p)^2}$ | `dnbinom` | 过离散计数、招募等待 |
| 几何 | $p$ | $\frac{1-p}{p}$ | $\frac{1-p}{p^2}$ | `dgeom` | 首次成功前的失败数 |
| Poisson | $\lambda$ | $\lambda$ | $\lambda$ | `dpois` | 不良事件计数、四期监测 |
| 超几何 | $N,m,n$ | $n\frac{m}{N}$ | $\frac{N-n}{N-1}n\frac{m}{N}(1-\frac{m}{N})$ | `dhyper` | Log-rank 的风险集 2×2 表 |
| 正态 | $\mu,\sigma^2$ | $\mu$ | $\sigma^2$ | `dnorm` | 连续终点、大样本近似 |
| 对数正态 | $\mu,\sigma^2$ | $e^{\mu+\sigma^2/2}$ | $(e^{\sigma^2}-1)e^{2\mu+\sigma^2}$ | `dlnorm` | 药物浓度、费用、生存时间 |
| Gamma | $\alpha,\beta$ | $\alpha/\beta$ | $\alpha/\beta^2$ | `dgamma` | 生存参数模型、共轭先验 |
| 卡方 | $\nu$ | $\nu$ | $2\nu$ | `dchisq` | 似然比、方差检验 |
| $F$ | $\nu_1,\nu_2$ | $\frac{\nu_2}{\nu_2-2}$（$\nu_2>2$） | 见标准表 | `df` | 方差比、回归整体检验 |
| Beta | $a,b$ | $\frac{a}{a+b}$ | $\frac{ab}{(a+b)^2(a+b+1)}$ | `dbeta` | 概率的先验/后验 |
| $t$ | $\nu$ | $0$（$\nu>1$） | $\frac{\nu}{\nu-2}$（$\nu>2$） | `dt` | 小样本均值检验 |
| Weibull | $\lambda,\gamma$ | $\lambda^{-1/\gamma}\Gamma(1+1/\gamma)$ | 见标准表 | `dweibull` | 生存时间、危险率形状 |

> **使用说明**：这张表是「查字典」，不是「背公式」。真正要记的是**参数化**：Gamma 的 $\beta$ 是率还是尺度、Weibull 的 $\lambda$ 是尺度还是率，不同软件/书可能相反；R 的 `dgamma(x, shape, rate)` 默认 `rate`，写代码时务必显式命名。第 4 章会再核对一次。

### 1.2.1 离散型分布

**先看 2×2 直觉**：把一名病人「出现 DLT」记 $Y=1$、「未出现」记 $Y=0$，$P(Y=1)=p$。这就是 Bernoulli($p$)。一期试验把 3 人一组、或一个剂量下 $n$ 人的 DLT 人数 $X=\sum Y_i$，就是二项分布。用一张小表建立它：

| 结局 | 取值 | 概率 |
|---|---|---|
| 出现 DLT | 1 | $p$ |
| 未出现 | 0 | $1-p$ |

1. **离散均匀分布**：$Y\in\{1,\dots,m\}$，$p(y)=1/m$。用于「无先验倾向的等可能抽签」，是简单随机化的概率模型（第 6 章）。$\E=\frac{m+1}{2}$，$\var=\frac{m^2-1}{12}$。

2. **Bernoulli($p$)**：$p(1)=p,\ p(0)=1-p$。$\E(Y)=p$，$\var(Y)=p(1-p)$。它是所有二分类终点（DLT、缓解、响应）的原子。

3. **二项分布 $\mathrm{Bin}(n,p)$**：$n$ 次独立 Bernoulli 中成功的次数，$P(X=k)=\binom nk p^k(1-p)^{n-k}$。$\E(X)=np$，$\var(X)=np(1-p)$。这是第 7 章 3+3、第 10 章 Simon 两阶段的基本分布。

> **教学补充推导（原书未展开）：二项期望与方差**。把 $X=\sum_{i=1}^n Y_i$，$Y_i\stackrel{\text{iid}}{\sim}\mathrm{Bern}(p)$。线性性给 $\E X=\sum\E Y_i=np$。独立性给 $\var(X)=\sum\var(Y_i)=np(1-p)$（交叉项 $\Cov(Y_i,Y_j)=0$）。若直接从 pmf 求 $\sum k\binom nk p^k(1-p)^{n-k}$ 也能得 $np$，但用「成功次数 = 指示变量之和」的分解，把「为什么方差是 $np(1-p)$ 而不是 $n^2p(1-p)$」一眼看清：**独立相加，方差可加；若完全相关则方差是 $n^2$ 倍**。这条分解在第 12 章信息累积里还会用。

4. **Beta 二项分布**：若 $p$ 本身随机、来自 $\mathrm{Beta}(a,b)$，则 $X$ 的边缘分布是 Beta-binomial，$P(X=k)=\binom nk \frac{B(k+a,n-k+b)}{B(a,b)}$。它比二项多一层「病人间异质性」，方差更大（过离散）。这是第 2 章共轭、第 7 章 BMA-CRM 的前置直觉。

5. **负二项**：固定成功次数 $r$，所需试验总次数 $N$ 的分布；或等价地「第 $r$ 次成功前的失败数」。用于「要观察到若干例响应需筛查多少人」的招募问题。

6. **几何**：负二项在 $r=1$ 的特例，$\E=1/p$，无记忆性 $P(N>s+t\mid N>s)=P(N>t)$。

7. **Poisson($\lambda$)**：单位时间/空间内稀有事件计数，$P(Y=k)=e^{-\lambda}\lambda^k/k!$，$\E=\var=\lambda$。用于不良事件报告、四期监测的计数（第 5 章 5.1.4）。注意它要求「均值=方差」，data 若方差明显更大就要换负二项——这正是练习里的边界题。

8. **超几何**：有限总体 $N$ 中 $K$ 个「成功」，不放回抽 $n$ 个的成功数。用于 Log-rank 检验在每个事件时刻的风险集 2×2 表（第 4 章 4.2），因为抽到的人不再回到风险集，是不放回。

**离散族边界/对比**：二项要求「独立 + 每次 $p$ 相同」；病人异质、$p$ 随时间漂移时，Beta-binomial 或负二项更合适。把超几何当二项用，在总体很小时会低估方差。

> **教学补充推导（原书未展开）：负二项、Poisson 极限、超几何与 Beta 二项的均值/方差**。
>
> **(a) 负二项**。按原书写法 $P(X=x)=\binom{x+r-1}{x}p^x(1-p)^r$，$x$ 是第 $r$ 次成功前的失败数。把 $X$ 拆成 $r$ 段：$X=\sum_{i=1}^r X_i$，$X_i$ 是第 $i-1$ 次成功后到第 $i$ 次成功之间的失败数，独立同分布。若 $p$ 是**失败**概率，则每段服从参数为 $1-p$ 的几何分布，$\E X_i=p/(1-p)$，$\var(X_i)=p/(1-p)^2$，故 $\E X=rp/(1-p)$、$\var(X)=rp/(1-p)^2$，与原书一致。**注意参数化**：若 $p$ 是成功概率（R 的 `dnbinom(x, size=r, prob=p)` 就是这样），公式应改为 $P(X=x)=\binom{x+r-1}{x}(1-p)^x p^r$，均值 $r(1-p)/p$。原书写法与 R 的 `prob` 含义相反，代码里必须核对；本条已记入「原书问题记录」。
>
> **(b) Poisson 是二项的极限**。令 $n\to\infty$、$p_n=\lambda/n$，固定 $x$：
> $$\binom nx p_n^x(1-p_n)^{n-x}
> =\frac{n(n-1)\cdots(n-x+1)}{n^x}\frac{\lambda^x}{x!}\left(1-\frac\lambda n\right)^n\left(1-\frac\lambda n\right)^{-x}
> \to 1\cdot\frac{\lambda^x}{x!}\cdot e^{-\lambda}\cdot 1.$$
> 这解释了为什么「单位时间大量人、每人事件概率很小」的计数可以用 Poisson；也解释了 Poisson 的均值=方差不是额外假设，而是「稀有 + 独立」的结果。若事件在病人间聚集（同一病人多次发生），独立性破坏，方差大于均值，需负二项。
>
> **(c) 超几何的方差**。令 $I_i$ 为第 $i$ 次抽到 A 球的指示变量，$X=\sum_{i=1}^n I_i$，$p=m/N$。每次边际 $\E I_i=p$，但**不放回**使 $\Cov(I_i,I_j)=\frac{m(m-1)}{N(N-1)}-p^2=-\frac{p(1-p)}{N-1}$（$i\ne j$）。于是
> $$\var(X)=n p(1-p)+n(n-1)\left[-\frac{p(1-p)}{N-1}\right]
> =n p(1-p)\frac{N-n}{N-1}.$$
> 因子 $\frac{N-n}{N-1}$ 是「有限总体校正」。当 $N\gg n$ 时它趋近 1，超几何趋近二项；风险集很小时它显著小于 1，这正是第 4 章 Log-rank 在每个事件时刻用超几何、而不用二项的原因。
>
> **(d) Beta 二项的方差**。用全方差公式：$\var(X)=\E[\var(X\mid p)]+\var(\E[X\mid p])=n\E[p(1-p)]+n^2\var(p)$。若 $p\sim\mathrm{Beta}(a,b)$，记 $\mu=a/(a+b)$、$\phi=a+b$，则 $\var(p)=\mu(1-\mu)/(\phi+1)$，$\E[p(1-p)]=\mu(1-\mu)\phi/(\phi+1)$。代入得
> $$\var(X)=n\mu(1-\mu)\frac{\phi}{\phi+1}+n^2\mu(1-\mu)\frac{1}{\phi+1}
> =\frac{n\alpha\beta(\alpha+\beta+n)}{(\alpha+\beta)^2(\alpha+\beta+1)}.$$
> 第一项是「组内二项变异」，第二项是「病人间异质性」；后者使方差大于 $np(1-p)$，这就是过离散的定量来源。

### 1.2.2 连续型分布

1. **均匀 $\mathrm{U}(a,b)$**：$f(y)=\frac1{b-a}$，$\E=\frac{a+b}2$，$\var=\frac{(b-a)^2}{12}$。逆变换抽样的基础（第 2 章 2.12.1）。
2. **正态 $\mathrm{N}(\mu,\sigma^2)$**：$f(y)=\frac1{\sigma\sqrt{2\pi}}e^{-(y-\mu)^2/(2\sigma^2)}$。连续终点（血压、生物标志物）与所有大样本近似的核心；第 11 章样本量、第 12 章成组序贯都建立在它上。
3. **对数正态**：$\ln Y\sim\mathrm{N}(\mu,\sigma^2)$，右偏、正值，用于药物浓度、生存时间的粗略模型。
4. **Gamma$(\alpha,\beta)$**：正值、右偏，$\E=\alpha/\beta$；是指数分布（$\alpha=1$）的推广，也是第 4 章生存参数模型与第 2 章共轭先验的常客。
5. **逆 Gamma**：若 $1/Y\sim$Gamma 则 $Y\sim$ 逆 Gamma；贝叶斯里作正态方差的共轭先验。
6. **卡方 $\chi^2_\nu$**：$\nu$ 个独立标准正态平方和；是 Gamma 的特例，出现在似然比检验与方差检验。
7. **F**：两个独立卡方除各自自由度之比；用于方差比较、整体回归显著性。
8. **Beta$(a,b)$**：定义在 $(0,1)$，$\E=\frac a{a+b}$，$\var=\frac{ab}{(a+b)^2(a+b+1)}$。它是「概率的参数」的分布，第 2、7、10 章反复出现。
9. **t$_\nu$**：$Z/\sqrt{V/\nu}$（$Z$ 标准正态、$V\sim\chi^2_\nu$ 独立）；小样本均值检验用，$\nu\to\infty$ 趋近正态。
10. **Cauchy**：位置-尺度族，尾部极厚，**期望与方差都不存在**。它是 CLT 失效的经典反例（见 1.5）。
11. **Weibull**：$h(t)=\lambda\gamma t^{\gamma-1}$，危险率可增可减，是第 4 章 AFT/参数生存模型的主力。

> **教学补充推导（原书未展开）：正态→卡方 / t / F 的构造链**。设 $Z_1,\dots,Z_\nu$ 独立标准正态。
> - 平方和 $\sum Z_i^2\sim\chi^2_\nu$（定义）。
> - $T=Z_0/\sqrt{\frac1\nu\sum Z_i^2}\sim t_\nu$（$Z_0$ 与分母独立）：分母是样本标准差的模型化，这正是「用 $s$ 代替 $\sigma$」带来厚尾的原因。
> - $F=\frac{U/\nu_1}{V/\nu_2}\sim F_{\nu_1,\nu_2}$（$U,V$ 独立卡方）。
> 三者的层次是：正态是原子，卡方是平方和，t 是「正态 ÷ 卡方根」，F 是「卡方 ÷ 卡方」。这也解释了为什么似然比统计量大样本下是 $\chi^2$（1.6.3）。

> **教学补充推导（原书未展开）：对数正态、Gamma 与 Weibull 的均值/方差**。
>
> **(a) 对数正态**。设 $X\sim\mathrm{N}(\mu,\sigma^2)$，$Y=e^X$。正态的矩母函数为 $\E[e^{tX}]=e^{\mu t+\sigma^2t^2/2}$，令 $t=1$ 得 $\E Y=e^{\mu+\sigma^2/2}$；令 $t=2$ 得 $\E Y^2=e^{2\mu+2\sigma^2}$，故
> $$\var(Y)=e^{2\mu+2\sigma^2}-e^{2\mu+\sigma^2}=e^{2\mu+\sigma^2}(e^{\sigma^2}-1).$$
> 关键直觉：对数正态的**中位数**是 $e^\mu$，均值被右尾拉高到 $e^{\mu+\sigma^2/2}$；$\sigma$ 越大，均值与中位数差得越远。临床上报「平均费用」时，若费用近似对数正态，均值会被少数极高值主导，中位数/分位数更稳健。
>
> **(b) Gamma**。密度 $f(x)=\frac{\beta^\alpha}{\Gamma(\alpha)}x^{\alpha-1}e^{-\beta x}$，矩母函数 $M(t)=(1-t/\beta)^{-\alpha}$（$t<\beta$）。于是 $M'(0)=\alpha/\beta$，$M''(0)=\alpha(\alpha+1)/\beta^2$，故 $\E X=\alpha/\beta$、$\var(X)=\alpha/\beta^2$。$\beta$ 是**率**（rate），不是尺度；若用尺度参数 $\theta=1/\beta$，则 $\E X=\alpha\theta$、$\var=\alpha\theta^2$。R 的 `dgamma(x, shape, rate)` 默认 `rate`，写代码时显式写 `rate=` 或 `scale=`。
>
> **(c) Weibull**。按原书参数化，危险率 $h(t)=\lambda\gamma t^{\gamma-1}$，生存函数 $S(t)=\exp(-\lambda t^\gamma)$。令 $U=\lambda T^\gamma$，则 $U\sim\mathrm{Exp}(1)$，$T=(U/\lambda)^{1/\gamma}$。于是
> $$\E T=\lambda^{-1/\gamma}\Gamma(1+1/\gamma),\qquad
> \var(T)=\lambda^{-2/\gamma}\big[\Gamma(1+2/\gamma)-\Gamma(1+1/\gamma)^2\big].$$
> 中位生存 $t_{1/2}=(\ln 2/\lambda)^{1/\gamma}$。$\gamma<1$ 时危险率递减（早期风险高、后期下降），$\gamma=1$ 退化为指数（恒定危险率），$\gamma>1$ 时危险率递增（老化/累积毒性）。R 的 `dweibull(x, shape, scale)` 用尺度 $b=\lambda^{-1/\gamma}$，中位数为 $b(\ln2)^{1/\gamma}$，与原书参数化只差一个换算。
>
> **参数化警告**：Gamma 的 rate/scale、Weibull 的 $\lambda$/scale、负二项的 $p$ 是成功还是失败概率，是三个最常把公式算反的地方。凡写进代码，先用一个已知答案的数值例核对（例如指数分布中位 = $\ln2/\lambda$）。

**连续族边界**：正态假设「对称、轻尾」；若真实数据偏态或重尾，基于正态的区间会覆盖不足，此时需变换、稳健方法或非参数检验。

> **原书问题记录预告**：本章整理版 1.2.2 的编号从 (5) 跳到 (8)，(6) 指数分布、(7) 卡方分布仅以标题层级丢失的形式出现。本讲按数学含义补齐为 11 个分布，详见文末「原书问题记录」，标「待核」。

### 1.3 多元统计分布（拓展选读）

当一个病人有多个相关结局（疗效 + 毒性），或参数本身是向量时，需要联合分布。

- **多项分布**：二项的多元推广，$n$ 次试验落入 $m$ 类，概率 $(p_1,\dots,p_m)$。第 9 章联合用药列联表的基础。
- **多元正态 $\mathrm{N}(\boldsymbol\mu,\boldsymbol\Sigma)$**：由协方差矩阵 $\boldsymbol\Sigma$ 刻画分量间的相关性；条件分布仍是正态，是第 12 章 $Z(t_k)$ 联合分布的核心。
- **Dirichlet**：Beta 的多元推广，定义在单纯形上，是多项分布参数的共轭先验（第 9 章列联表先验）。
- **Wishart / 逆 Wishart**：卡方 / 逆 Gamma 的矩阵推广，是多元正态协方差矩阵的共轭先验。

**边界**：多元正态要求「线性相关 + 各分量轻尾」；用 Copula（1.4）可以把边缘分布与相关结构拆开，处理「一个二分类 + 一个连续」的混合结局。

#### 1.3.1 多元正态的条件分布（为什么成组序贯要用它）

设 $\boldsymbol Y\sim\mathrm N(\boldsymbol\mu,\boldsymbol\Sigma)$，把 $\boldsymbol Y$ 分成两块 $\boldsymbol Y_1,\boldsymbol Y_2$，对应地把均值与协方差分块：
$$
\boldsymbol\mu=\begin{pmatrix}\boldsymbol\mu_1\\\boldsymbol\mu_2\end{pmatrix},\qquad
\boldsymbol\Sigma=\begin{pmatrix}\boldsymbol\Sigma_{11}&\boldsymbol\Sigma_{12}\\\boldsymbol\Sigma_{21}&\boldsymbol\Sigma_{22}\end{pmatrix}.
$$
则在给定 $\boldsymbol Y_2=\boldsymbol y_2$ 下，
$$
\boldsymbol Y_1\mid\boldsymbol y_2\sim\mathrm N\!\left(\boldsymbol\mu_1+\boldsymbol\Sigma_{12}\boldsymbol\Sigma_{22}^{-1}(\boldsymbol y_2-\boldsymbol\mu_2),\ \boldsymbol\Sigma_{11}-\boldsymbol\Sigma_{12}\boldsymbol\Sigma_{22}^{-1}\boldsymbol\Sigma_{21}\right).
$$
**教学补充**：这个公式是第 12、13 章「期中看到 $Z(t_1)$ 后，预测未来 $Z(t_2)$」的数学基础。若 $Z(t)$ 是信息时间 $t$ 上的 Wald 统计量，则 $\Cov(Z(t_j),Z(t_k))=\sqrt{t_j/t_k}$（$j<k$），代入上式就能算出条件分布与条件效能 $\mathrm{CP}$。没有这个公式，只能做模拟；有了它，可以手算。

#### 1.3.2 Dirichlet–多项分布

若 $\boldsymbol p=(p_1,\dots,p_K)\sim\mathrm{Dir}(\boldsymbol\alpha)$，且给定 $\boldsymbol p$ 时 $(X_1,\dots,X_K)\sim\mathrm{Mult}(n,\boldsymbol p)$，则边缘分布为 Dirichlet–多项：
$$
P(\boldsymbol x)=\frac{n!}{\prod_k x_k!}\frac{\Gamma(\alpha_0)}{\Gamma(\alpha_0+n)}\prod_{k=1}^K\frac{\Gamma(\alpha_k+x_k)}{\Gamma(\alpha_k)},\qquad \alpha_0=\sum_k\alpha_k.
$$
它相当于「多项版的 Beta–二项」：比多项多一层类别概率的异质性，方差更大。第 9 章联合用药的列联表若每格计数有过离散，可用它做先验。

#### 1.3.3 Wishart 与逆 Wishart

Wishart 是卡方的矩阵推广：若 $\boldsymbol Z_1,\dots,\boldsymbol Z_\nu$ 独立同分布 $\mathrm N(\boldsymbol 0,\boldsymbol\Sigma)$，则 $\sum_i\boldsymbol Z_i\boldsymbol Z_i^\top\sim W_\nu(\boldsymbol\Sigma)$。逆 Wishart 是它的倒数（矩阵意义），是贝叶斯多元正态中协方差矩阵的共轭先验。**边界**：维度高时参数太多（$d(d+1)/2$ 个），小样本不稳定；实际建模常用对角/低秩近似或分层先验。

### 1.4 Copula 函数（拓展选读）

**临床问题**：联合用药试验里，两个药的毒性相关，但各自的边缘毒性概率来自不同模型。怎么把「边缘」粘成「联合」而不强行假设多元正态？

**Sklar 定理（领域共识）**：对任意 $d$ 维联合分布 $F(y_1,\dots,y_d)$，存在 Copula $C:[0,1]^d\to[0,1]$，使得
$$
F(y_1,\dots,y_d)=C\big(F_1(y_1),\dots,F_d(y_d)\big),
$$
其中 $F_j$ 是第 $j$ 个边缘分布。若所有边缘连续，则 $C$ 唯一；若边缘离散，$C$ 只在边缘的取值点上唯一。反过来，任给边缘 $F_j$ 与 Copula $C$，上式都定义一个合法的联合分布。**这就是「边缘」与「相关结构」可以分开建模的定理依据**。

原书介绍 **Clayton Copula**：
$$
C(u,v)=\big(u^{-\theta}+v^{-\theta}-1\big)^{-1/\theta},\qquad \theta>0.
$$
- $\theta\to0$ 时 $C(u,v)\to uv$，即独立；
- $\theta\to\infty$ 时 $C(u,v)\to\min(u,v)$，即完全正相关（comonotonic）；
- 它只刻画**正**相关，且是**下尾相关**：$u,v$ 同时很小时，$C(u,v)$ 明显大于 $uv$，对应「两药同时高毒」；上尾相关为 0，对应「两药同时低毒」没有额外聚集。

**教学补充推导（原书未展开）：Clayton 的 Kendall $\tau$ 与下尾相关系数**。
- Kendall $\tau$ 与 $\theta$ 的关系为 $\tau=\theta/(\theta+2)$，反解 $\theta=2\tau/(1-\tau)$。若从数据估出 $\hat\tau=0.4$，则 $\hat\theta=2(0.4)/(0.6)=1.333$。
- 下尾相关系数 $\lambda_L=\lim_{u\to0}P(V\le u\mid U\le u)=2^{-1/\theta}$。$\theta=2$ 时 $\lambda_L=2^{-0.5}=0.707$；$\theta=50$ 时 $\lambda_L=2^{-0.02}=0.986$。这说明 $\theta$ 越大，尾部越「同生共死」，但整体 $\tau$ 未必很大——**尾部相关与整体相关不是一回事**。

**数值例（与 `code/chapter-09.R` 第 1 节一致）**：取 $u=v=0.2$。独立时 $uv=0.04$；$\theta=2$ 时 $C=0.142857$，是独立的 3.57 倍；$\theta=50$ 时 $C=0.197247$，已接近 $\min(u,v)=0.2$。再取 $u=0.1,v=0.4,\theta=50$，$C=0.1=\min(u,v)$—— Clayton 在极端参数下把「一个很小、一个不小」也拉向完全相关，这是它的局限，不是临床真实。

**怎么估**：常用两阶段法——先对每个边缘拟合参数模型（第 3 章的 GLM），把观测转成概率积分变换 $u_i=\hat F_1(y_{i1})$、$v_i=\hat F_2(y_{i2})$，再最大化 Copula 的伪似然估 $\theta$。**边界**：两阶段法把边缘估计的不确定性丢掉，$\theta$ 的区间会偏窄；样本小、尾部事件少时 $\hat\theta$ 很不稳定；若真实相关是负的或上尾相关，Clayton 会系统性错。此时应换 Frank/Gumbel/高斯 Copula，或直接用第 9 章的双药 BOIN/ROI 离散决策，不要把 Copula 当万能胶。

**临床解释**：Copula 的价值不是「多一个模型」，而是让你能分别回答两个问题——「A 药的毒性边缘是多少」「A、B 同时高毒的相关有多强」。前者决定单药剂量，后者决定联合用药的过毒风险；把两者混在一个多元正态里，往往两个问题都答不清。

## 1.5 中心极限定理与 Delta 方法

> **阅读层级**：主线必读（结论与条件）；推导选读（两个补充推导）。

### 中心极限定理（CLT）

设 $Y_1,\dots,Y_n$ 独立同分布，$\E Y_i=\mu$，$\var(Y_i)=\sigma^2<\infty$。则

$$
\sqrt n\,\frac{\bar Y_n-\mu}{\sigma}\ \xrightarrow{\ d\ }\ \mathrm{N}(0,1),\qquad n\to\infty.
$$

**为什么重要**（临床语言）：不管单个病人的结局分布多怪（只要方差有限），很多病人平均后的不确定性近似正态。这是第 11 章样本量公式、第 12 章 Wald 统计量 $Z(t_k)$ 的正态性来源。

> **教学补充推导（原书未展开）：用矩母函数看 CLT 的直觉**。设 $Z_i=(Y_i-\mu)/\sigma$（均值 0、方差 1），$S_n=\frac1{\sqrt n}\sum Z_i$。矩母函数 $M_{S_n}(t)=\big[M_Z(t/\sqrt n)\big]^n$，而 $M_Z(s)=1+\frac{s^2}{2}+o(s^2)$，于是 $M_{S_n}(t)=\big(1+\frac{t^2}{2n}+o(1/n)\big)^n\to e^{t^2/2}$，正是标准正态的矩母函数。关键步是「$s^2/2$ 项」来自方差有限；若方差不存在，这一项就不是这个形式，结论崩塌。

**失效反例**：若 $Y_i\sim$ Cauchy，$\var$ 不存在，$\bar Y_n$ 仍是 Cauchy，**完全不向正态收敛**——样本量再大也没用。这就是「重尾 + 期望/方差不存在」时所有基于 CLT 的区间、检验、样本量公式集体失效的情形。练习 1.5 会让你用模拟看到它。

### Delta 方法

**问题**：已知 $\sqrt n(\hat\theta-\theta)\to\mathrm{N}(0,\sigma^2)$，但临床关心的是 $g(\hat\theta)$（如 $p$ 的 logit、OR、$\ln$HR），它的方差是多少？

> **教学补充推导（原书未展开）**：对 $g$ 在 $\theta$ 处一阶泰勒展开：$g(\hat\theta)\approx g(\theta)+g'(\theta)(\hat\theta-\theta)$。于是 $\sqrt n\big(g(\hat\theta)-g(\theta)\big)\approx g'(\theta)\sqrt n(\hat\theta-\theta)\to\mathrm{N}\big(0,[g'(\theta)]^2\sigma^2\big)$。即
> $$\var\big(g(\hat\theta)\big)\approx [g'(\theta)]^2\,\var(\hat\theta).$$
> 例：$\hat p$ 的 $\var=p(1-p)/n$，则 $\mathrm{logit}(\hat p)=\ln\frac{\hat p}{1-\hat p}$ 的 $g'(p)=\frac1{p(1-p)}$，故 $\var(\mathrm{logit}(\hat p))\approx\frac1{n p(1-p)}$。这个结果直接给出第 3、11 章优势比与 logistic 系数标准误的来历。

**边界**：$g'(\theta)=0$ 时一阶项消失，需二阶 Delta 方法；$g$ 在 $\theta$ 不可导、或 $\hat\theta$ 落在边界（如 $\hat p=0$）时近似失效——这是「$\hat p=0$ 时 logit 无穷大」的根源，需连续性校正。

### 1.5.1 CLT 的条件与收敛速度

CLT 不是一句「$n$ 大就正态」，它有几个层次：

1. **独立同分布、方差有限**（Lindeberg–Lévy）：$\sqrt n(\bar Y_n-\mu)/\sigma\to\mathrm N(0,1)$。这是最常用版本，条件是 $\sigma^2<\infty$。
2. **独立但不同分布**（Lindeberg–Feller）：若每个 $Y_i$ 的方差 $\sigma_i^2$ 有限、总方差 $s_n^2=\sum\sigma_i^2\to\infty$，且满足 Lindeberg 条件（没有单个变量主导总方差），则 $\sum(Y_i-\mu_i)/s_n\to\mathrm N(0,1)$。**临床含义**：多中心试验中各中心方差不同、样本量不同，只要没有一家中心独占信息，合并估计仍近似正态。
3. **不独立**：若观测强相关（同一病人重复测量、整群随机化），朴素 CLT 失效，方差要用稳健/聚类 sandwich 估计，或改用混合模型。这是第 11 章「设计效应」的来源。

**Berry–Esseen 定理**给出收敛速度：存在常数 $C$，使
$$
\sup_z\left|P\!\left(\frac{\sqrt n(\bar Y_n-\mu)}{\sigma}\le z\right)-\Phi(z)\right|\le \frac{C\,\E|Y-\mu|^3}{\sigma^3\sqrt n}.
$$
**读法**：偏度 $\E|Y-\mu|^3/\sigma^3$ 越大，需要的 $n$ 越大；「$n\ge30$」只是偏度中等时的经验阈值，不是定理。二项比例在 $p$ 接近 0 或 1 时偏度大，所以 Wald 区间在 $p$ 小、$n$ 小时覆盖率差；这正是后面要用 Wilson/Clopper–Pearson 的原因。

### 1.5.2 多元 Delta 方法与常见效应量

设 $\sqrt n(\hat{\boldsymbol\theta}-\boldsymbol\theta)\to\mathrm N(\boldsymbol 0,\boldsymbol\Sigma)$，$g:\mathbb R^d\to\mathbb R$ 可微，则
$$
\sqrt n\big(g(\hat{\boldsymbol\theta})-g(\boldsymbol\theta)\big)\to\mathrm N\!\left(0,\ \nabla g(\boldsymbol\theta)^\top\boldsymbol\Sigma\,\nabla g(\boldsymbol\theta)\right).
$$
**例 1（风险差）**：$g(p_1,p_0)=p_1-p_0$，$\nabla g=(1,-1)^\top$，故
$$
\var(\hat p_1-\hat p_0)=\frac{p_1(1-p_1)}{n_1}+\frac{p_0(1-p_0)}{n_0}.
$$
**例 2（对数优势比）**：$g(p_1,p_0)=\ln\frac{p_1}{1-p_1}-\ln\frac{p_0}{1-p_0}$，$\partial g/\partial p_1=1/[p_1(1-p_1)]$，故
$$
\var(\ln\widehat{\mathrm{OR}})=\frac{1}{n_1p_1(1-p_1)}+\frac{1}{n_0p_0(1-p_0)}.
$$
这就是第 3 章 2×2 表 OR 区间、第 11 章非劣效样本量的标准误来源。**例 3（对数风险比）**：$\var(\ln\widehat{\mathrm{RR}})=\frac{1-p_1}{n_1p_1}+\frac{1-p_0}{n_0p_0}$。**例 4（对数 HR）**：Cox 模型下 $\var(\ln\widehat{\mathrm{HR}})\approx 4/D$，$D$ 为事件数（第 4 章），这是「事件数决定精度」的定量表达。

**二阶 Delta**：若 $g'(\theta)=0$，一阶项消失，则
$$
g(\hat\theta)-g(\theta)\approx \tfrac12 g''(\theta)(\hat\theta-\theta)^2,
\qquad
\var(g(\hat\theta))\approx \tfrac12[g''(\theta)]^2[\var(\hat\theta)]^2.
$$
例：$g(p)=p(1-p)$ 在 $p=0.5$ 处 $g'=0$，一阶 Delta 给出方差 0（荒谬），必须用二阶。**边界**：二阶公式仍假设 $\hat\theta$ 近似正态；若 $\hat\theta$ 在边界，正态近似本身就不成立，应改用 bootstrap 或精确方法。

**什么时候不用 Delta**：$g$ 不可导、$\hat\theta$ 在边界、样本很小、或 $g$ 强非线性（如 $1/p$ 在 $p$ 接近 0）。此时 bootstrap（百分位/BCa）更稳，但 bootstrap 不能修复有偏抽样；若样本不代表目标人群，再漂亮的区间也没用（第 11 章外部有效性）。

## 1.6 频率学派的统计方法

> **阅读层级**：主线必读。这是全书使用最频繁的一套工具。

### 1.6.0 频率学派推断的三步

频率学派把参数 $\theta$ 看成**固定但未知**的常数，把数据看成随机变量。推断分三步：

1. **建模**：写出 $f(y\mid\theta)$，并说明哪些假设（独立、同分布、分布族）是关键的。
2. **估计**：用 MLE、矩估计或最小二乘给出点估计 $\hat\theta$。
3. **量化不确定性**：用标准误、置信区间、p 值或检验，回答「如果重复做试验，结论会怎样波动」。

**与贝叶斯的对照**（第 2 章）：频率学派说「$\theta$ 固定，区间随机」；贝叶斯说「$\theta$ 随机，区间固定（给定数据）」。两套语言在正则、大样本、先验不强的条件下数值接近，但解释不同。**不要把两者的区间混着解释**——这是本书反复强调的边界。

### 1.6.1 最大似然估计（MLE）

**记号与假设**：$y_1,\dots,y_n$ 独立，来自 $f(y\mid\theta)$。似然 $L(\theta\mid\mathbf y)=\prod_i f(y_i\mid\theta)$，对数似然 $\ell(\theta)=\sum_i\ln f(y_i\mid\theta)$。MLE $\hat\theta=\arg\max_\theta \ell(\theta)$。

> **教学补充推导（原书未展开）：score 方程与 Fisher 信息**。在正则条件下，极值满足 score 方程 $U(\theta)=\ell'(\theta)=0$。Fisher 信息 $\mathcal I(\theta)=-\E[\ell''(\theta)]=\var(U(\theta))$。大样本下
> $$\sqrt n(\hat\theta-\theta_0)\to\mathrm{N}\big(0,\ \mathcal I_1(\theta_0)^{-1}\big),\qquad \mathrm{se}(\hat\theta)\approx\frac1{\sqrt{n\mathcal I_1(\hat\theta)}},$$
> 其中 $\mathcal I_1$ 是单个观测的信息。推导要点：$\ell'(\hat\theta)\approx\ell'(\theta_0)+\ell''(\theta_0)(\hat\theta-\theta_0)=0$，故 $\hat\theta-\theta_0\approx-\ell'(\theta_0)/\ell''(\theta_0)$；分子 $\ell'$ 是均值 0、方差 $n\mathcal I_1$ 的和，分母 $\ell''\approx-n\mathcal I_1$，于是方差为 $1/(n\mathcal I_1)$。
> 手算例：$y_i\stackrel{\text{iid}}{\sim}\mathrm{Bern}(p)$，$\ell(p)=x\ln p+(n-x)\ln(1-p)$，$U(p)=\frac xp-\frac{n-x}{1-p}=0\Rightarrow\hat p=x/n$；$\mathcal I_1(p)=\frac1{p(1-p)}$，故 $\mathrm{se}(\hat p)=\sqrt{\hat p(1-\hat p)/n}$。这正是二项比例的标准误，第 10、11 章都会用。

**边界**：似然可能多峰（混合模型）、无界（logistic 完全分离时 $\hat\beta\to\infty$）、或 MLE 落在参数空间边界（方差分量为 0）。这些情形下标准误公式与正态近似都不可靠。

**MLE 的四条性质**（正则条件下）：

1. **相合性**：$\hat\theta\to\theta_0$（依概率）。样本越大，估计越靠近真值。
2. **渐近正态**：$\sqrt n(\hat\theta-\theta_0)\to\mathrm N(0,\mathcal I_1^{-1})$。这是所有 Wald 区间/检验的根基。
3. **不变性**：若 $\hat\theta$ 是 $\theta$ 的 MLE，则 $g(\hat\theta)$ 是 $g(\theta)$ 的 MLE（对任意函数 $g$）。**注意**：不变性只保证「最大似然」，不保证无偏；例如 $\hat\lambda$ 无偏时 $1/\hat\lambda$ 通常有偏。
4. **渐近有效**：在正则模型里，MLE 的渐近方差达到 Cramér–Rao 下界 $1/(n\mathcal I_1)$；没有相合估计能比它更小。

**观测信息 vs 期望信息**：Fisher 信息有两种算法——
$$
\mathcal I(\theta)=-\E[\ell''(\theta)]\quad\text{（期望信息）},\qquad
J(\hat\theta)=-\ell''(\hat\theta)\quad\text{（观测信息）}.
$$
大样本下两者近似相等，但小样本时观测信息更常用（它依赖实际数据，不需要对分布求期望）。R 的 `glm()` 默认用观测信息算标准误；第 3 章会看到 `summary(glm)` 的 `Std. Error` 就是 $J(\hat\beta)^{-1/2}$。

**手算例（Bernoulli）**：$n=20,x=6$，$\hat p=0.3$。单观测 Fisher 信息 $\mathcal I_1(p)=1/[p(1-p)]=1/0.21=4.7619$，总信息 $n\mathcal I_1=95.238$，故 $\mathrm{se}(\hat p)=1/\sqrt{95.238}=0.1025$，与 $\sqrt{\hat p(1-\hat p)/n}=\sqrt{0.21/20}=0.1025$ 一致。**Poisson**：$\mathcal I_1(\lambda)=1/\lambda$，$\hat\lambda=\bar y$，$\mathrm{se}(\hat\lambda)=\sqrt{\hat\lambda/n}$。**正态均值（方差已知）**：$\mathcal I_1(\mu)=1/\sigma^2$，$\mathrm{se}(\bar y)=\sigma/\sqrt n$。三个例子说明：Fisher 信息就是「一个观测平均携带多少关于参数的信息」，样本量把它线性放大。

### 1.6.2 置信区间

设 $\hat\theta$ 渐近正态、$\mathrm{se}$ 已知或可估，则 $\theta$ 的 $(1-\alpha)$ 置信区间为

$$
\Big[\hat\theta-z_{1-\alpha/2}\,\mathrm{se},\ \ \hat\theta+z_{1-\alpha/2}\,\mathrm{se}\Big].
$$

> **教学补充推导（原书未展开）：已知 $\sigma$ 的正态均值区间为何覆盖率恰为 $1-\alpha$**。$Y_i\sim\mathrm{N}(\mu,\sigma^2)$，$\bar Y_n\sim\mathrm{N}(\mu,\sigma^2/n)$，故 $Z=\sqrt n(\bar Y_n-\mu)/\sigma\sim\mathrm{N}(0,1)$。由 $P(-z_{1-\alpha/2}\le Z\le z_{1-\alpha/2})=1-\alpha$，对不等式关于 $\mu$ 反解即得 $[\bar Y_n\pm z_{1-\alpha/2}\sigma/\sqrt n]$。**关键**：随机的是区间、固定的是 $\mu$，所以 $1-\alpha$ 是「方法在重复抽样下覆盖 $\mu$ 的比例」，不是「这个已算出的区间含 $\mu$ 的概率」。第 00 讲图 0.2 用 100 个区间演示过它；练习 1.6 要你给出反例。

**边界**：小样本 + 非正态 → 覆盖率偏离；$\sigma$ 需用 $s$ 估计时改用 t 分位数；参数在边界时用 bootstrap 或精确区间（如二项的 Clopper–Pearson，见 1.6 图的 `binomCI`）。

**同一个参数，四种区间**（以二项比例 $p$ 为例，$x$ 次事件 / $n$ 人）：

| 方法 | 公式/定义 | 覆盖率 | 宽度 | 适用 |
|---|---|---|---|---|
| Wald | $\hat p\pm z\sqrt{\hat p(1-\hat p)/n}$ | 在 $p$ 靠近 0/1 时低于名义 | 最窄 | 大样本、$p$ 不靠近边界 |
| Wilson 得分 | $\frac{\hat p+\frac{z^2}{2n}\pm z\sqrt{\frac{\hat p(1-\hat p)}n+\frac{z^2}{4n^2}}}{1+\frac{z^2}n}$ | 接近名义 | 中等 | 中小样本、$p$ 靠近边界 |
| Clopper–Pearson | 反解二项尾概率，使 $\sum_{k=x}^n\binom nk p_L^k(1-p_L)^{n-k}=\alpha/2$ 等 | 至少名义（保守） | 最宽 | 小样本、安全性终点、零事件 |
| 似然区间 | $\{\theta:2[\ell(\hat\theta)-\ell(\theta)]\le\chi^2_{1,1-\alpha}\}$ | 大样本接近名义 | 中—宽 | 有似然、想避免 Wald 不对称 |

**数值例（$n=20,x=3$，与第 2 章输出一致）**：$\hat p=0.15$，Wald 截断后 $[0,0.3065]$；Wilson 约 $[0.052,0.360]$；Clopper–Pearson $[0.0321,0.3789]$。Wald 下界被截到 0，宽度看似最窄，但覆盖率在小 $p$ 时明显不足；CP 最宽，是因为它要在所有 $p$ 上保证「至少 95%」。**没有免费午餐**：精确区间的「稳」是用宽度换来的。

**区间与检验的对偶**：若检验 $H_0:\theta=\theta_0$ 在水平 $\alpha$ 下不被拒绝，则 $\theta_0$ 落在 $1-\alpha$ 置信区间内（对同一构造）。所以「$p>0.05$」与「区间包含 0」通常一致；但若区间和检验用了不同近似（如 Wald 检验配 CP 区间），可能矛盾。**报告时要说清用了哪种区间**。

**解释边界**：$[0.032,0.379]$ 不是「$p$ 有 95% 概率在里面」，而是「若重复抽样并每次用同样方法造区间，约 95% 的区间会覆盖真 $p$」。单个区间要么覆盖、要么不覆盖；概率属于方法，不属于这个具体区间。第 2 章的可信区间才允许说「给定数据，$p$ 在区间内的后验概率是 95%」——两种「95%」不是同一件事。

### 1.6.3 假设检验

设 $H_0:\theta=\theta_0$（或复合），备择 $H_1$。三类大样本检验：

| 检验 | 统计量 | 大样本零分布 |
|---|---|---|
| Wald | $(\hat\theta-\theta_0)/\mathrm{se}(\hat\theta)$ | $\mathrm{N}(0,1)$ |
| 得分（Score） | $U(\theta_0)/\sqrt{\mathcal I(\theta_0)}$ | $\mathrm{N}(0,1)$ |
| 似然比（LRT） | $2[\ell(\hat\theta)-\ell(\theta_0)]$ | $\chi^2_1$ |

> **教学补充推导（原书未展开）：为何 LRT 是 $\chi^2$**。在 $H_0$ 下对 $\ell$ 在 $\hat\theta$ 处二阶展开：$\ell(\theta_0)\approx\ell(\hat\theta)+\tfrac12\ell''(\hat\theta)(\theta_0-\hat\theta)^2$（一阶项为 0）。于是 $2[\ell(\hat\theta)-\ell(\theta_0)]\approx-\ell''(\hat\theta)(\hat\theta-\theta_0)^2\approx n\mathcal I_1(\hat\theta-\theta_0)^2=\big[\sqrt{n\mathcal I_1}(\hat\theta-\theta_0)\big]^2$，即标准正态的平方 $=\chi^2_1$。三者一阶渐近等价，但小样本下 LRT 与 Score 通常比 Wald 更稳（Wald 依赖 $\mathrm{se}$ 在备择处的估计）。

**p 值**：$H_0$ 下出现「当前或更极端」结果的概率，双侧 $p=2[1-\Phi(|z_{\text{obs}}|)]$。**p 值不是 $P(H_0\mid\text{data})$**，它只在 $H_0$ 下计算、不含 $H_1$ 信息；第 2 章 2.5 会把它与后验概率正面比较。控制第一类错误率 $\alpha$、功效 $1-\beta=P(\text{拒绝}\mid H_1)$，是第 11、12 章的主轴。

**Neyman–Pearson 引理**（简单 vs 简单）：在水平 $\alpha$ 下，最有效（most powerful）的检验拒绝「似然比 $\frac{L(\theta_0)}{L(\theta_1)}$ 小」的区域。换句话说，**把拒绝域放在 $H_1$ 相对更可能的数据上**。对单参数指数族，若似然比关于统计量单调，则单侧检验是一致最有效（UMP）。这解释了为什么「单侧 vs 双侧」不是口味问题：双侧检验把 $\alpha$ 分到两端，在另一端根本不可能有效应时浪费了功效；但监管通常要求双侧，因为要同时防「有效」和「有害」。

**三种检验的数值对照**（$n=50,x=8$，$H_0:p=0.2$）：
- Wald：$\hat p=0.16$，$\mathrm{se}=0.0518$，$z=(0.16-0.2)/0.0518=-0.771$，双侧 $p\approx0.441$；
- 得分：$U(0.2)=8/0.2-42/0.8=-12.5$，$\mathcal I(0.2)=50/[0.2\times0.8]=312.5$，$z=-12.5/\sqrt{312.5}=-0.707$，$p\approx0.480$；
- 似然比：$2[\ell(0.16)-\ell(0.2)]=2[8\ln(0.16/0.2)+42\ln(0.84/0.8)]\approx0.528$，$p\approx0.467$。
三者结论一致（都不拒绝），但数值不同；大样本下会靠拢。**报告时要说明用了哪种**，不能把三个 p 值混着挑最小的。

**p 值的校准**：若 $H_0$ 为真且检验连续，$p$ 值服从 $\mathrm{Unif}(0,1)$——所以「$p=0.05$ 恰好是边界」不是自然定律，只是人为阈值。把 p 值转成 **S 值**（surprisal）$S=-\log_2 p$ 更直观：$p=0.05$ 约 4.3 bit，$p=0.01$ 约 6.6 bit，$p=0.001$ 约 10 bit。S 值不是「$H_0$ 为真的概率」，只是「数据与 $H_0$ 的不相容程度」的对数刻度。**p 值大不等于 $H_0$ 为真**：样本小、功效低时，真效应也可能给出大 p 值；这时应看区间与功效，而不是宣布「无差异」。

**区间比 p 值多给了什么**：p 值只回答「$H_0$ 是否相容」，区间回答「哪些效应值与数据相容、效应可能有多大」。临床决策通常更需要后者：一个 $p=0.049$、95% CI 为 $[0.001,0.8]$ 的结果，统计上「显著」，但效应可能小到无临床意义；应把 CI 与预设的临床界值一起看（第 5、11 章）。

**边界/失效**：多重比较使整体 $\alpha$ 膨胀（第 12 章成组序贯要解决）；样本量过大时微小无临床意义的差异也显著（要把「统计显著」与「临床意义」分开，第 5 章研究目标）；模型误设时 p 值分布不再是 $\mathrm{Unif}(0,1)$；若检验是离散的（二项），p 值分布也不是连续均匀，需用精确方法或随机化检验。

## 1.7 方法对照与设计决策

本章工具很多，真正做设计时按下面的顺序走，不要从「我会什么检验」出发，而要从「终点是什么、要估什么」出发。

### 1.7.1 估计、区间、检验的选择表

| 场景 | 点估计 | 区间 | 检验 | 备注 |
|---|---|---|---|---|
| 大样本、连续、近似正态 | 样本均值/OLS | Wald $z$ 或 $t$ | Wald/$t$ | 检查偏度与离群值 |
| 二分类、$p$ 不靠近边界 | $\hat p=x/n$ | Wald 或 Wilson | Wald/得分 | $np$ 与 $n(1-p)$ 都 $\ge5$ 时 Wald 尚可 |
| 二分类、小样本/零事件 | $\hat p$ | Clopper–Pearson | 精确二项 | 安全性终点优先精确 |
| 计数、可能过离散 | $\hat\lambda=\bar y$ | 负二项/稳健 | 得分/似然比 | 先检验过离散 |
| 生存、有删失 | KM/Cox | log-log 变换后 Wald | Log-rank/Wald | 事件数决定精度 |
| 模型可能误设 | 稳健估计（sandwich） | bootstrap | 稳健 Wald | 大样本才可靠 |
| 有先验信息 | 后验均值/中位数 | 可信区间 | 后验概率/BF | 第 2 章 |

### 1.7.2 一张可执行的设计清单

1. **写清主要终点**：二分类/计数/连续/生存/有序？有没有删失、重复测量、多个终点？
2. **写清效应量**：风险差、RR、OR、均值差、HR？临床有意义的最小值是多少？
3. **选分布**：按 1.2.0 的决策树；若拿不准，先用图看形状，再做敏感性分析。
4. **选估计**：MLE/矩估计/稳健估计；有没有边界、完全分离、过离散？
5. **选区间**：大样本 Wald；小样本/边界用 Wilson/CP/精确；生存用 log-log；贝叶斯用可信区间。
6. **选检验**：主分析用与区间对偶的检验；多重性、期中分析、亚组要事先写进方案（第 12 章）。
7. **算样本量**：用第 11 章的公式；把效应量、方差、脱落率、设计效应都写清。
8. **做敏感性分析**：换分布、换区间、换缺失处理，看结论是否稳。**若结论随方法翻转，说明证据不够强**。

### 1.7.3 与后续章节的接口

| 本章工具 | 后面用在哪 | 具体接口 |
|---|---|---|
| 二项/Beta–二项 | 第 7、10 章 | 3+3、CRM、Simon 两阶段的似然与后验 |
| 生存分布/KM | 第 4、11、12 章 | Log-rank、Cox、事件数样本量 |
| CLT/Delta | 第 3、11、12 章 | GLM 标准误、样本量、Wald 统计量 |
| 多元正态条件分布 | 第 12、13 章 | 成组序贯的联合分布与条件效能 |
| Copula | 第 9 章 | 双药毒性联合建模 |
| MLE/Fisher 信息 | 第 3、7、10 章 | GLM、CRM、贝叶斯两阶段 |
| 置信区间/检验 | 第 11、12 章 | 优效/非劣效/等效、序贯边界 |

**一句话**：第 1 章不是「基础课复习」，而是后面 12 章的**接口协议**。每次遇到新方法，先问它用的是本章哪个分布、哪个估计、哪个区间；问清了，方法就不再是黑箱。

---

## 交互演示：图 1.1　分布形状与参数

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 1.1　二项、Beta 与正态：参数怎么改变形状</p>
    <p class="viz-sub">切换分布族并拖动参数，观察 pmf/pdf 的形状与均值标记。数据为教学构造（由公式实时计算），不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c1-fam">分布族</label>
        <select id="c1-fam">
          <option value="binom">二项 Bin(n, p)</option>
          <option value="beta">Beta(a, b)</option>
          <option value="norm">正态 N(mu, sigma^2)</option>
        </select>
      </div>
      <div class="ctl">
        <label for="c1-a">参数 A <output id="c1-a-out">10</output></label>
        <input type="range" id="c1-a" min="2" max="40" step="1" value="10">
      </div>
      <div class="ctl">
        <label for="c1-b">参数 B <output id="c1-b-out">0.3</output></label>
        <input type="range" id="c1-b" min="0.05" max="0.95" step="0.05" value="0.3">
      </div>
    </div>
    <div id="c1-fig1"></div>
    <div class="viz-readout" id="c1-readout1"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c1-fig1");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var fam = document.getElementById("c1-fam"), A = document.getElementById("c1-a"),
        B = document.getElementById("c1-b"), out = document.getElementById("c1-readout1");
    function lchoose(n, k) { var s = 0; for (var i = 1; i <= k; i++) s += Math.log(n - k + i) - Math.log(i); return s; }
    function dbinom(k, n, p) { if (k < 0 || k > n) return 0; return Math.exp(lchoose(n, k) + k * Math.log(p) + (n - k) * Math.log(1 - p)); }
    function draw() {
      var f = fam.value, a = +A.value, b = +B.value, pts = [], mean = 0, varr = 0, x0, x1, disc = false, note = "";
      if (f === "binom") {
        var n = a, p = b; disc = true; x0 = 0; x1 = n;
        for (var k = 0; k <= n; k++) pts.push([k, dbinom(k, n, p)]);
        mean = n * p; varr = n * p * (1 - p);
        note = "二项 Bin(" + n + ", " + C.fmt(p, 2) + ")：E = " + C.fmt(mean, 2) + "，Var = " + C.fmt(varr, 2) + "。";
      } else if (f === "beta") {
        x0 = 0; x1 = 1;
        var aa = a, bb = Math.max(0.5, b * 20);
        for (var j = 0; j <= 200; j++) { var xx = j / 200; pts.push([xx, C.dbeta(xx, aa, bb)]); }
        mean = aa / (aa + bb); varr = aa * bb / ((aa + bb) * (aa + bb) * (aa + bb + 1));
        note = "Beta(" + aa + ", " + C.fmt(bb, 1) + ")：E = " + C.fmt(mean, 3) + "，Var = " + C.fmt(varr, 4) + "。";
      } else {
        var mu = 0, sd = Math.max(0.3, b * 6); x0 = -6; x1 = 6;
        for (var j2 = 0; j2 <= 240; j2++) { var x2 = -6 + 12 * j2 / 240; pts.push([x2, C.dnorm((x2 - mu) / sd) / sd]); }
        mean = mu; varr = sd * sd;
        note = "正态 N(0, " + C.fmt(sd, 2) + "^2)：E = 0，Var = " + C.fmt(varr, 2) + "。";
      }
      var ymax = 0; pts.forEach(function (q) { ymax = Math.max(ymax, q[1]); });
      var chart = new C.Chart(host, { height: 320, xDomain: [x0, x1], yDomain: [0, ymax * 1.12],
        xLabel: "取值 y", yLabel: "概率 / 密度", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 1); }, yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([x0, x1], [0, ymax * 1.12]).axes();
      if (disc) {
        pts.forEach(function (q) { chart.rect(q[0] - 0.38, 0, 0.76, q[1], { color: "var(--series-1)", opacity: 0.85 }); });
      } else {
        chart.area(pts, { color: "var(--series-1)", opacity: 0.15 });
        chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      }
      chart.vline(mean, { color: "var(--series-2)", dash: "4 3", label: "均值" });
      out.innerHTML = "<p><strong>" + note + "</strong></p><p>橙色虚线标记 $\\E(Y)$；分布越集中，均值估计越稳。方差 Var 才决定 $\\mathrm{se}=\\sqrt{\\mathrm{Var}/n}$。</p>";
    }
    fam.onchange = A.oninput = B.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 二项下把 $n$ 固定、$p$ 从 0.05 拉到 0.5，先猜均值标记往哪走、形状何时最对称；再看读数栏的 E 与 Var。(2) 切到 Beta，猜 $a=b$ 时是否对称。(3) 切到正态，把 $\sigma$ 拉大，看密度峰怎么变——手算验证「峰值 $=1/(\sigma\sqrt{2\pi})$」。

**最后解释**：参数改变的是「位置、离散、形状」三者；分布的**结构**（离散/连续、支撑集）由终点类型决定，不能靠调参数改。这正是 1.2 分类的意义。

## 交互演示：图 1.2　中心极限定理的收敛与失效

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 1.2　CLT 随样本量收敛；Cauchy 不收敛</p>
    <p class="viz-sub">对同一总体重复抽 $n$ 个样本、算标准化均值，画 4000 次重复的直方图，与标准正态密度对照。数据为教学构造（浏览器内实时模拟），不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c1-n">每组样本量 $n$ <output id="c1-n-out">5</output></label>
        <input type="range" id="c1-n" min="1" max="40" step="1" value="5">
      </div>
      <div class="ctl">
        <label for="c1-dist">总体分布</label>
        <select id="c1-dist">
          <option value="exp">指数（方差有限、右偏）</option>
          <option value="unif">均匀（方差有限）</option>
          <option value="cauchy">Cauchy（无方差）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="c1-seed">模拟批次 <output id="c1-seed-out">1</output></label>
        <input type="range" id="c1-seed" min="1" max="8" step="1" value="1">
      </div>
    </div>
    <div id="c1-fig2"></div>
    <div class="viz-readout" id="c1-readout2"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c1-fig2");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var nIn = document.getElementById("c1-n"), dIn = document.getElementById("c1-dist"),
        sIn = document.getElementById("c1-seed"), out = document.getElementById("c1-readout2");
    function draw() {
      var n = +nIn.value, dist = dIn.value, seed = 7000 + (+sIn.value);
      document.getElementById("c1-n-out").textContent = n;
      document.getElementById("c1-seed-out").textContent = sIn.value;
      var rng = C.mulberry32(seed), reps = 4000, vals = [];
      var mu, sigma;
      if (dist === "exp") { mu = 1; sigma = 1; }
      else if (dist === "unif") { mu = 0.5; sigma = Math.sqrt(1 / 12); }
      else { mu = 0; sigma = null; }
      for (var r = 0; r < reps; r++) {
        var s = 0;
        for (var i = 0; i < n; i++) {
          var u;
          if (dist === "exp") u = -Math.log(1 - rng());
          else if (dist === "unif") u = rng();
          else u = Math.tan(Math.PI * (rng() - 0.5));
          s += u;
        }
        var xb = s / n;
        if (sigma === null) vals.push(xb);
        else vals.push(Math.sqrt(n) * (xb - mu) / sigma);
      }
      var x0 = dist === "cauchy" ? -20 : -4, x1 = dist === "cauchy" ? 20 : 4;
      var bins = 60, hist = new Array(bins).fill(0), kept = 0;
      vals.forEach(function (v) {
        if (v >= x0 && v < x1) { hist[Math.floor((v - x0) / (x1 - x0) * bins)]++; kept++; }
      });
      var bw = (x1 - x0) / bins;
      var pts = [], ymax = 0;
      for (var b = 0; b < bins; b++) { var d = hist[b] / reps / bw; pts.push([x0 + (b + 0.5) * bw, d]); ymax = Math.max(ymax, d); }
      var ref = [];
      for (var j = 0; j <= 200; j++) { var xx = x0 + (x1 - x0) * j / 200; ref.push([xx, dist === "cauchy" ? 0 : C.dnorm(xx)]); }
      ymax = Math.max(ymax, dist === "cauchy" ? 0.3 : 0.45);
      var chart = new C.Chart(host, { height: 320, xDomain: [x0, x1], yDomain: [0, ymax * 1.1],
        xLabel: "标准化均值", yLabel: "密度", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 0); }, yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([x0, x1], [0, ymax * 1.1]).axes();
      pts.forEach(function (q) { chart.rect(q[0] - bw / 2, 0, bw * 0.9, q[1], { color: "var(--series-1)", opacity: 0.55 }); });
      if (dist !== "cauchy") chart.line(ref, { color: "var(--series-2)", width: 2.4 });
      var sd = C.sd(vals.filter(function (v) { return isFinite(v) && Math.abs(v) < 100; }));
      out.innerHTML = "<p><strong>总体：" + dIn.options[dIn.selectedIndex].text + "，$n=" + n + "$，4000 次重复</strong>（种子 " + seed + "）。</p>" +
        "<p>蓝柱是标准化均值的直方图，橙线是 $\\mathrm{N}(0,1)$。切到指数/均匀并把 $n$ 从 1 拉到 40：直方图向橙线靠拢，这就是 CLT。切到 Cauchy：无论 $n$ 多大都不收敛，甚至出现极端离群值——因为 $\\mathrm{Var}$ 不存在。</p>";
    }
    nIn.oninput = dIn.onchange = sIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 选指数、$n=1$，直方图明显右偏；预测 $n=30$ 时会不会对称。(2) 切到 Cauchy，把 $n$ 拉到 40，先猜直方图会不会变成钟形——多半不会，且尾部会冒出孤柱。(3) 换模拟批次，看有限重复次数带来的抖动。

**最后解释**：CLT 的前提「方差有限」是硬条件，不是技术细节。Cauchy 的 $\bar Y_n$ 与单个 $Y$ 同分布，样本量不带来任何「平均掉噪声」的好处；这提醒我们：遇到重尾终点，先检查方差是否存在，再决定能否用基于正态的区间与样本量。

## 交互演示：图 1.3　MLE、似然曲线与置信区间

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 1.3　二项比例的似然、MLE 与两种区间</p>
    <p class="viz-sub">给定 $n$ 名病人中出现 $x$ 例 DLT，画对数似然并比较 Wald 区间与 Clopper–Pearson 精确区间。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c1-x">DLT 例数 $x$ <output id="c1-x-out">3</output></label>
        <input type="range" id="c1-x" min="0" max="20" step="1" value="3">
      </div>
      <div class="ctl">
        <label for="c1-nn">病人数 $n$ <output id="c1-nn-out">20</output></label>
        <input type="range" id="c1-nn" min="10" max="60" step="5" value="20">
      </div>
      <div class="ctl">
        <label for="c1-lv">置信水平 <output id="c1-lv-out">0.95</output></label>
        <input type="range" id="c1-lv" min="0.80" max="0.99" step="0.01" value="0.95">
      </div>
    </div>
    <div id="c1-fig3"></div>
    <div class="viz-readout" id="c1-readout3"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c1-fig3");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var xIn = document.getElementById("c1-x"), nIn = document.getElementById("c1-nn"),
        lvIn = document.getElementById("c1-lv"), out = document.getElementById("c1-readout3");
    function loglik(p, x, n) {
      if (p <= 0 || p >= 1) return x === 0 ? 0 : -1e9;
      return x * Math.log(p) + (n - x) * Math.log(1 - p);
    }
    function draw() {
      var n = +nIn.value, x = Math.min(+xIn.value, n), lv = +lvIn.value;
      document.getElementById("c1-x-out").textContent = x;
      document.getElementById("c1-nn-out").textContent = n;
      document.getElementById("c1-lv-out").textContent = C.fmt(lv, 2);
      var phat = x / n, pts = [], lmax = -Infinity;
      for (var j = 1; j < 200; j++) {
        var p = j / 200, l = loglik(p, x, n);
        pts.push([p, l]); if (l > lmax) lmax = l;
      }
      var base = lmax - 8;
      var show = pts.filter(function (q) { return q[1] >= base; }).map(function (q) { return [q[0], q[1] - base]; });
      var ymax = 8.4;
      var z = C.qnorm(1 - (1 - lv) / 2);
      var se = Math.sqrt(Math.max(phat * (1 - phat), 1e-9) / n);
      var wlo = Math.max(0, phat - z * se), whi = Math.min(1, phat + z * se);
      var cp = C.binomCI(x, n, lv);
      var chart = new C.Chart(host, { height: 320, xDomain: [0, 1], yDomain: [0, ymax],
        xLabel: "毒性概率 p", yLabel: "相对对数似然", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 2); }, yFormat: function (v) { return C.fmt(v, 0); } });
      chart.setScales([0, 1], [0, ymax]).axes();
      chart.area(show, { color: "var(--series-1)", opacity: 0.12 });
      chart.line(show, { color: "var(--series-1)", width: 2.4 });
      chart.vline(phat, { color: "var(--accent)", dash: "3 3", label: "MLE" });
      chart.hline(8 - (z * z / 2), { color: "var(--ink-3)", dash: "2 3" });
      out.innerHTML = "<p><strong>$x=" + x + "$ / $n=" + n + "$，$\\hat p=" + C.fmt(phat, 3) + "$</strong>，$\\mathrm{se}=\\sqrt{\\hat p(1-\\hat p)/n}=" + C.fmt(se, 3) + "$。</p>" +
        "<p>Wald 区间（正态近似）：[" + C.fmt(wlo, 3) + ", " + C.fmt(whi, 3) + "]；Clopper–Pearson 精确区间：[" + C.fmt(cp[0], 3) + ", " + C.fmt(cp[1], 3) + "]。</p>" +
        "<p>把 $x$ 拉到 0 或 $n$：Wald 区间会退化成一个点甚至越界，精确区间仍给出合理宽度——这正是 1.6.2 说的「边界失效」。虚线水平线对应似然比阈值 $\\chi^2_1$ 的 $z^2/2$ 处。</p>";
    }
    xIn.oninput = nIn.oninput = lvIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 固定 $n=20,x=3$，先手算 $\hat p=0.15,\mathrm{se}\approx0.08$，再拖置信水平看两条区间怎么变宽。(2) 把 $x$ 拖到 0，预测 Wald 区间会发生什么。(3) 把 $n$ 拉到 60、$x$ 按比例增大，看两种区间何时靠近。

**最后解释**：MLE 是似然峰；Wald 区间是峰处的「二次近似」，在 $p$ 靠近 0 或 1、或 $n$ 小时近似差；精确区间用二项分布本身反解，边界也稳。第 10 章 Simon 设计、第 7 章 BOIN 都建立在二项比例上，这个「近似 vs 精确」的取舍会反复出现。

## 案例

### 案例 1.1　一期剂量爬坡的三组 DLT 数据（教学构造，非原书数据）

某靶向药一期试验设 50、100、200 mg 三个剂量组，每组 12 人，观察到 DLT 人数分别为 1、3、7。目标毒性概率为 $\phi=0.30$。用本章工具完整走一遍。

| 剂量 | $n$ | $x$ | $\hat p$ | 95% Clopper–Pearson | 95% Wilson |
|---|---|---|---|---|---|
| 50 mg | 12 | 1 | 0.083 | [0.0021, 0.3848] | [0.0149, 0.3539] |
| 100 mg | 12 | 3 | 0.250 | [0.0549, 0.5719] | [0.0889, 0.5323] |
| 200 mg | 12 | 7 | 0.583 | [0.2767, 0.8483] | [0.3195, 0.8067] |

**第 1 步：建模**（1.2.1）。每名病人 $Y_i\sim\mathrm{Bern}(p_d)$ 独立，$X_d=\sum_i Y_i\sim\mathrm{Bin}(12,p_d)$。这里有两个假设要写清：病人间独立、同一剂量下 $p_d$ 相同。若病人异质（如体能状态差异大），应改用 Beta–二项，方差会更大、区间更宽。

**第 2 步：点估计**（1.6.1）。$\hat p_{50}=1/12=0.083$，$\hat p_{100}=3/12=0.250$，$\hat p_{200}=7/12=0.583$。点估计排序符合「剂量越高、毒性越高」的单调预期，但 100 mg 的 $\hat p$ 恰好等于目标 0.30 以下，200 mg 明显超过。

**第 3 步：区间**（1.6.2）。三组的 Wald 区间分别为 $[-0.043,0.210]$、$[0.005,0.495]$、$[0.304,0.863]$；50 mg 下界为负、200 mg 下界 0.304 刚好超过 0.30。**Wald 在 $x=1$ 和 $x=7$ 都不可靠**：前者 $p$ 靠近 0，后者 $n$ 小且 $p$ 靠近 0.5。改用 Clopper–Pearson 后，50 mg 区间 $[0.002,0.385]$、100 mg $[0.055,0.572]$、200 mg $[0.277,0.848]$——注意 100 mg 的区间**包含 0.30**，200 mg 的下界 0.277 也接近 0.30，三组区间大量重叠。**12 人一组根本分不清相邻剂量**，这是本期试验最重要的结论。

**第 4 步：检验**（1.6.3）。若想问「100 mg 的毒性是否低于历史对照 0.35」，$H_0:p=0.35$ vs $H_1:p<0.35$。Wald $z=(0.25-0.35)/\sqrt{0.25\times0.75/12}=( -0.10)/0.125=-0.80$，单侧 $p\approx0.21$；得分检验 $z=-0.78$，$p\approx0.22$；似然比 $p\approx0.22$。三者都不拒绝，但**不拒绝不等于证明安全**——$n=12$ 的功效很低，区间仍然很宽。若把「未拒绝」写成「100 mg 安全」，就是典型的把「缺乏证据」当「证据缺乏」。

**第 5 步：决策**（1.7）。按「区间与目标 $\phi=0.30$ 的关系」而不是「点估计最接近 0.30」来选：50 mg 的整个区间上限 0.385 虽包含 0.30，但点估计过低，可能无效；100 mg 的区间跨 0.30，是最合理的起点；200 mg 的区间下界接近 0.30，过毒风险偏高。**结论**：把 100 mg 作为二期推荐剂量，但必须写明「基于每组 12 人、区间很宽，需在二期继续收集安全性」。这正是第 7 章 CRM/BOIN 要借「剂量间单调信息」、而不是每组硬估的原因。

**敏感性分析**：若 100 mg 实际观察到 $x=2$ 而非 3，$\hat p=0.167$，CP 区间 $[0.021,0.484]$，仍包含 0.30，结论不变；若 $x=5$，$\hat p=0.417$，CP 区间约 $[0.152,0.723]$，点估计与下界都偏高，推荐剂量可能降到 50 mg。**一个病人的差别就能改变剂量选择**——这不是统计的缺陷，而是小样本试验的真实不确定性；报告时必须把区间和敏感性一起给出。

### 案例 1.2　连续终点：两组血压变化（教学构造，非原书数据）

某二期试验比较新药与安慰剂，主要终点是 12 周收缩压相对基线的变化。新药组 $n_1=40$，$\bar y_1=-8.2$ mmHg，$s_1=9.1$；安慰剂组 $n_0=40$，$\bar y_0=-3.4$ mmHg，$s_0=8.7$。用本章工具：

1. **模型**：$Y_{ji}\sim\mathrm N(\mu_j,\sigma^2)$，两组合并方差 $s_p^2=\frac{(n_1-1)s_1^2+(n_0-1)s_0^2}{n_1+n_0-2}=\frac{39(82.81+75.69)}{78}=79.25$，$s_p=8.90$。
2. **效应量**：均值差 $\hat\Delta=-8.2-(-3.4)=-4.8$ mmHg；标准误 $\mathrm{se}=s_p\sqrt{1/40+1/40}=8.90\times0.2236=1.99$。
3. **区间**：$t_{78,0.975}\approx1.99$，95% CI $=-4.8\pm1.99\times1.99=[-8.76,-0.84]$。区间不含 0，但下限接近 0；临床上预设的最小有意义差异是 3 mmHg，区间上限（绝对值）0.84 小于 3，说明「统计学显著」但「临床意义不确定」。
4. **检验**：$t=-4.8/1.99=-2.41$，双侧 $p\approx0.018$。若只看 p 值会宣布有效；结合 CI 与临床界值，应写成「可能有效，但证据不足以证明超过 3 mmHg 的临床阈值」。
5. **边界**：$n=40$ 不算大，若血压变化严重偏态，$t$ 区间覆盖率会偏离；应看直方图/QQ 图，或改用 bootstrap。若两组基线不均衡，需用 ANCOVA 调整基线（第 3 章 GLM），而不是直接比较变化值。

**两个案例的共同教训**：本章的公式只负责「把不确定性算出来」，**是否值得继续、剂量选哪个、结果是否有临床意义，必须把区间、效应量、临床界值与设计假设放在一起判断**。只报 p 值是远远不够的。

## 原书例题精讲

原书第 1 章的例子多为「定义后紧跟一句临床用途」，没有编号例题。这里挑三处原文例子，补上完整计算与印刷页定位，方便对照。

### 例 1.1　二项分布与一期毒性人数（印刷页 17–18）

原书用二项分布描述「$n$ 次试验中成功次数」，并举例「对试验中经历了毒性或对药物显示出疗效反应的人数进行建模」。设某剂量组 $n=12$、真实 DLT 概率 $p=0.30$，问观察到 0、1、2、3 例的概率。

$$
P(X=x)=\binom{12}{x}0.3^x0.7^{12-x}.
$$
手算：$P(0)=0.7^{12}=0.0138$；$P(1)=12\times0.3\times0.7^{11}=0.0712$；$P(2)=66\times0.09\times0.7^{10}=0.1678$；$P(3)=220\times0.027\times0.7^9=0.2397$。**读法**：即使真实毒性率正好是目标 0.30，观察到 0 例的概率仍有 1.4%，观察到 $\le1$ 例的概率约 8.5%。所以「3 人组里 0 例 DLT 就升剂量」的 3+3 设计，在真实 $p=0.30$ 时也有不低的概率误升（第 7 章会算到 34.3%）。这不是设计「错」，而是小样本的固有随机性。

### 例 1.2　MLE 与二期反应率（印刷页 30–31）

原书在 1.6.1 用「试验药物的反应率 $p$」演示 MLE：若 $n$ 名病人中 $x$ 人响应，则 $\hat p=x/n$。设二期试验 $n=40,x=9$，求 $\hat p$、标准误与 95% Wald 区间。

$$
\hat p=\frac{9}{40}=0.225,\qquad
\mathrm{se}=\sqrt{\frac{0.225\times0.775}{40}}=0.0660,\qquad
95\%\ \text{CI}=0.225\pm1.96\times0.0660=[0.096,0.354].
$$
**读法**：点估计 22.5%，但区间下限 9.6%、上限 35.4%，跨度很大。若二期预设「$p\ge0.20$ 才值得进三期」，这个区间同时包含「不值得」与「值得」，说明 $n=40$ 不足以决策；应继续入组或用贝叶斯后验/预测概率（第 10 章）把「继续/停止」的把握度算出来。

### 例 1.3　p 值的正确解释（印刷页 33–35）

原书在 1.6.3 解释 p 值：「在 $H_0$ 成立的条件下，从总体中随机抽取的样本比当前样本更极端（或同样极端）的概率」。设某试验得到 $p=0.03$，下列说法哪句正确？

- A. 「$H_0$ 为真的概率是 3%」——错。p 值不是后验概率。
- B. 「重复试验有 97% 概率得到显著结果」——错。p 值不预测重复试验。
- C. 「若 $H_0$ 为真，出现当前或更极端结果的概率是 3%」——对，这是定义。
- D. 「效应很大」——错。p 值小可能只是样本大，效应可能很小。

**延伸**：若把 $p=0.03$ 转成 S 值，$S=-\log_2(0.03)\approx5.06$ bit；它表示「数据与 $H_0$ 的不相容程度」，不是「$H_0$ 为真的概率」。第 2 章 2.5 会用 Lindley 悖论说明：同样的 $p=0.05$，在 $n$ 很大时后验概率 $P(H_0\mid\text{data})$ 反而可能很高——频率与贝叶斯的两套语言不能混着读。

## 练习

<div class="exercise">
<div class="ex-num">练习 1.1　离散分布归类</div>
<p>把下列终点配到最合适的分布，并各说一句理由：① 20 人中 DLT 人数；② 观察到第 1 例缓解前筛查的人数；③ 每名病人 6 个月内不良事件次数；④ 从 40 人的风险集里不放回抽中 3 名事件者的事件数。</p>
<details><summary>展开答案</summary>
<div><p>① 二项 $\mathrm{Bin}(20,p)$：固定 $n$ 次独立 Bernoulli 的成功数。② 几何（$r=1$ 的负二项）：等待第一次成功的试验数，$\E=1/p$。③ Poisson($\lambda$)：单位时间稀有事件计数，需检查均值是否约等于方差。④ 超几何：有限总体不放回抽样，不能当二项。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.2　推导：二项分布的方差</div>
<p>不用 pmf 求和，用指示变量分解推导 $\mathrm{Bin}(n,p)$ 的方差，并说明「若 $Y_i$ 完全相关」方差会变成多少。</p>
<details><summary>展开答案</summary>
<div><p>$X=\sum_{i=1}^n Y_i$，$Y_i\sim\mathrm{Bern}(p)$ 独立。$\var(X)=\sum_i\var(Y_i)+2\sum_{i<j}\Cov(Y_i,Y_j)$。独立时协方差为 0，$\var=np(1-p)$。若完全相关（$Y_1=\dots=Y_n$），则 $X\in\{0,n\}$，$\var(X)=n^2p(1-p)$，是独立情形的 $n$ 倍。这解释了 Beta-binomial「过离散」：病人间异质性引入正协方差，方差大于 $np(1-p)$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.3　推导：Delta 方法求 logit 的方差</div>
<p>设 $\hat p$ 是 $\mathrm{Bin}(n,p)/n$，用 Delta 方法推导 $\mathrm{logit}(\hat p)=\ln\frac{\hat p}{1-\hat p}$ 的近似方差，并代入 $n=100,p=0.2$ 给数值。</p>
<details><summary>展开答案</summary>
<div><p>$g(p)=\ln\frac p{1-p}$，$g'(p)=\frac1p+\frac1{1-p}=\frac1{p(1-p)}$。$\var(\hat p)=\frac{p(1-p)}n$，故 $\var(g(\hat p))\approx[g'(p)]^2\var(\hat p)=\frac1{p(1-p)n}$。代入 $p=0.2,n=100$：$p(1-p)n=0.16\times100=16$，方差 $\approx0.0625$，标准误 $\approx0.25$。这就是 logistic 回归里系数标准误随 $p\to0$ 而爆炸的原因（练习 1.9 的边界）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.4　推导：LRT 为何是卡方</div>
<p>用 $\ell(\theta)$ 在 $\hat\theta$ 处的二阶泰勒展开，说明 $2[\ell(\hat\theta)-\ell(\theta_0)]\xrightarrow{d}\chi^2_1$。</p>
<details><summary>展开答案</summary>
<div><p>$\ell(\theta_0)\approx\ell(\hat\theta)+\ell'(\hat\theta)(\theta_0-\hat\theta)+\frac12\ell''(\hat\theta)(\theta_0-\hat\theta)^2$，一阶项 $\ell'(\hat\theta)=0$。故 $2[\ell(\hat\theta)-\ell(\theta_0)]\approx-\ell''(\hat\theta)(\hat\theta-\theta_0)^2\approx n\mathcal I_1(\hat\theta-\theta_0)^2$。由 1.6.1，$\sqrt{n\mathcal I_1}(\hat\theta-\theta_0)\to\mathrm{N}(0,1)$，其平方即 $\chi^2_1$。条件：$\theta_0$ 为内点、模型正则、$n$ 大。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.5　反例与边界：CLT 何时失效</div>
<p>某人声称「只要样本量够大，样本均值一定近似正态，所以任何终点都能用 $t$ 检验」。给出一个具体反例，并说明错在哪一步。</p>
<details><summary>展开答案</summary>
<div><p>反例：$Y_i\sim$ Cauchy(0,1)。$\bar Y_n$ 仍是 Cauchy，不随 $n$ 收敛到正态；$t$ 统计量也不是 $t$ 分布。错误在于漏掉 CLT 的硬条件「$\E|Y|<\infty$ 且 $\var(Y)<\infty$」。更贴近临床的例子是「极少数病人住院费用高到主导均值」的重尾成本数据：此时应报告中位数/分位数、用 bootstrap 或变换，而不是硬套均值检验。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.6　反例与边界：95% 置信区间的解释</div>
<p>「算得 $p$ 的 95% 区间为 [0.02, 0.18]，所以真值有 95% 概率落在这段里。」指出错误，并给一个能暴露错误的边界情形。</p>
<details><summary>展开答案</summary>
<div><p>频率学派下 $p$ 固定、区间随机；区间一旦算出，真值要么在内要么不在，无「95% 概率」可言。95% 是「重复抽样下该方法产生的区间覆盖真值的比例」。边界：若真值 $p=0.30$，这个具体区间不覆盖它，但方法仍有 95% 长期覆盖率；若模型误设（如 $p$ 近 0 时用 Wald），实际覆盖率可能远低于名义值。要谈「参数落在区间内的概率」需贝叶斯可信区间（第 2 章 2.3）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.7　数值/代码：MLE 与标准误</div>
<p>二项数据 $n=50,x=8$。手算 $\hat p$、$\mathrm{se}$、95% Wald 区间；写出等价的 R 代码（用 `qnorm`），并说明 $Rscript` 运行结果应与手算一致到几位小数。</p>
<details><summary>展开答案</summary>
<div><p>$\hat p=0.16$，$\mathrm{se}=\sqrt{0.16\times0.84/50}=0.0518$，区间 $[0.16-1.96\times0.0518,\ 0.16+1.96\times0.0518]=[0.0585,\ 0.2615]$。R 代码：<br><code>p &lt;- 8/50; se &lt;- sqrt(p*(1-p)/50); z &lt;- qnorm(0.975); c(p - z*se, p + z*se)</code><br>输出 <code>[1] 0.05846 0.26154</code>。与手算一致到 4 位小数；差别只来自四舍五入。见 `code/chapter-01.R` 第 3 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.8　设计判断：三种检验怎么选</div>
<p>小样本、$H_0$ 靠近参数空间边界时，Wald / 得分 / 似然比哪个更值得信赖？为什么？</p>
<details><summary>展开答案</summary>
<div><p>三者大样本等价，但 Wald 用 $\mathrm{se}(\hat\theta)$（在备择处估），边界或 $\hat p\to0$ 时最不稳；得分检验只在 $H_0$ 处算信息，似然比同时拟合约束与无约束模型，通常更稳健、且区间不越界。小样本二项比例应优先用精确/得分区间，而非 Wald。这也是图 1.3 中 Wald 在 $x=0$ 退化的原因。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.9　边界：Delta 方法在 $\hat p=0$ 时</div>
<p>$n=20$ 且 $x=0$，有人用 Delta 方法报 $\mathrm{logit}(\hat p)$ 的标准误。指出会发生什么，并给一个补救。</p>
<details><summary>展开答案</summary>
<div><p>$\hat p=0$，$\mathrm{logit}(0)=-\infty$，$g'(0)=\infty$，Delta 近似完全失效（条件「$g$ 在 $\theta$ 可导且 $\hat\theta$ 不在边界」被破坏）。补救：加连续性校正（如 $\hat p=(x+0.5)/(n+1)$）、用精确区间、或改用贝叶斯 Beta 后验（第 2 章）。根本原因是「零事件」提供的关于 $p$ 的信息有限，不能靠渐进公式硬推。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.10　概念辨析：p 值不是什么</div>
<p>列出 p 值**不是**的三样东西，并各给一句正确表述。</p>
<details><summary>展开答案</summary>
<div><p>① 不是 $P(H_0\mid\text{data})$：p 值只在 $H_0$ 下计算，不含先验/备择信息。② 不是「效应大小」：大样本下微小差异也能极小 p 值。③ 不是「结果可重复的概率」：它不预测重复试验。正确：$p=P(\text{当前或更极端数据}\mid H_0)$；效应大小看置信区间与临床意义；可重复性看设计与功效。第 2 章 2.5 会进一步把 p 值与后验概率对照。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.11　推导：负二项的均值与方差</div>
<p>设 $X$ 为第 $r$ 次成功前失败的次数，按原书写法 $P(X=x)=\binom{x+r-1}{x}p^x(1-p)^r$。把 $X$ 拆成 $r$ 段几何变量，推导 $\E X$ 与 $\var(X)$；并说明若 $p$ 改为「成功概率」，公式与 R 的 `dnbinom` 应如何改。</p>
<details><summary>展开答案</summary>
<div><p>把过程分成 $r$ 段：第 $i-1$ 次成功后到第 $i$ 次成功之间的失败数 $X_i$ 独立同分布。按原书 $p$ 为失败概率，每段 $\E X_i=p/(1-p)$、$\var(X_i)=p/(1-p)^2$，故 $\E X=rp/(1-p)$、$\var(X)=rp/(1-p)^2$。若 $p$ 为成功概率，则 $P(X=x)=\binom{x+r-1}{x}(1-p)^x p^r$，$\E X=r(1-p)/p$、$\var=r(1-p)/p^2$；R 的 `dnbinom(x, size=r, prob=p)` 采用后者，`prob` 是成功概率。写代码前先用 $r=1$ 的几何分布核对：R 的 `dgeom` 也是「失败数、prob=成功概率」，均值 $(1-p)/p$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.12　推导：Poisson 是二项的极限</div>
<p>令 $p_n=\lambda/n$，从二项 pmf 出发证明 $\lim_{n\to\infty}\binom nx p_n^x(1-p_n)^{n-x}=e^{-\lambda}\lambda^x/x!$，并说明「均值=方差」在什么条件下会被破坏。</p>
<details><summary>展开答案</summary>
<div><p>把二项 pmf 写成 $\frac{n(n-1)\cdots(n-x+1)}{n^x}\frac{\lambda^x}{x!}(1-\lambda/n)^n(1-\lambda/n)^{-x}$。当 $n\to\infty$，第一个因子 $\to1$，$(1-\lambda/n)^n\to e^{-\lambda}$，最后一个因子 $\to1$，故极限为 $e^{-\lambda}\lambda^x/x!$。均值=方差来自「稀有 + 独立 + 单位时间事件率恒定」；若事件在病人间聚集（同一病人反复发生）、或事件率随时间/季节变化，方差大于均值，应改用负二项或带随机效应的 Poisson。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.13　推导：超几何方差与有限总体校正</div>
<p>用指示变量 $I_i$ 与 $\Cov(I_i,I_j)=-p(1-p)/(N-1)$ 推导 $\var(X)=np(1-p)\frac{N-n}{N-1}$，并说明为什么 Log-rank 的风险集 2×2 表要用超几何而不是二项。</p>
<details><summary>展开答案</summary>
<div><p>$X=\sum_{i=1}^n I_i$，$\var(X)=n p(1-p)+n(n-1)\Cov(I_i,I_j)$。不放回抽样下 $\Cov(I_i,I_j)=\frac{m(m-1)}{N(N-1)}-p^2=-\frac{p(1-p)}{N-1}$，代入得 $np(1-p)[1-\frac{n-1}{N-1}]=np(1-p)\frac{N-n}{N-1}$。Log-rank 在每个事件时刻把「当前风险集」看成有限总体，事件是「不放回」地从中抽出；当风险集人数接近事件数时，有限总体校正显著小于 1，用二项会低估方差、高估检验统计量。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.14　推导：Beta–二项的方差</div>
<p>用全方差公式 $\var(X)=\E[\var(X\mid p)]+\var(\E[X\mid p])$ 推导 Beta–二项的方差，并解释两项各代表什么。</p>
<details><summary>展开答案</summary>
<div><p>给定 $p$，$X\mid p\sim\mathrm{Bin}(n,p)$，故 $\E[X\mid p]=np$、$\var(X\mid p)=np(1-p)$。于是 $\var(X)=n\E[p(1-p)]+n^2\var(p)$。若 $p\sim\mathrm{Beta}(a,b)$，$\mu=a/(a+b)$、$\phi=a+b$，则 $\var(p)=\mu(1-\mu)/(\phi+1)$、$\E[p(1-p)]=\mu(1-\mu)\phi/(\phi+1)$。代入得 $\var(X)=n\mu(1-\mu)\frac{\phi}{\phi+1}+n^2\mu(1-\mu)\frac1{\phi+1}=\frac{n ab(a+b+n)}{(a+b)^2(a+b+1)}$。第一项是组内二项变异，第二项是病人间异质性；后者使方差大于 $np(1-p)$，即过离散。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.15　数值/代码：Wilson 与 Clopper–Pearson</div>
<p>$n=20,x=3$。手算 Wilson 区间的中心与半宽，写出 R 代码同时给出 Wald、Wilson、Clopper–Pearson 三种区间，并说明哪一个最适合「安全性终点」。</p>
<details><summary>展开答案</summary>
<div><p>$\hat p=0.15$，$z=1.96$，$z^2=3.8416$。Wilson 中心 $\frac{0.15+3.8416/40}{1+3.8416/20}=\frac{0.24604}{1.19208}=0.2064$；半宽 $\frac{1.96}{1.19208}\sqrt{0.15\times0.85/20+3.8416/1600}=1.6442\sqrt{0.008776}=0.1540$，区间约 $[0.052,0.360]$。R 代码：<br><code>binom.test(3,20)$conf.int</code>（CP）；<code>prop.test(3,20,correct=FALSE)$conf.int</code>（Wilson）；Wald 手算。安全性终点优先 Clopper–Pearson：它保证覆盖率不低于名义水平，代价是区间更宽；若只关心「是否超过某阈值」，也可用精确单侧界。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.16　反例/边界：Copula 的相关不是「一个数」</div>
<p>有人说「Clayton Copula 的 $\theta$ 越大，两个毒性就越相关，所以看 $\theta$ 就够了」。给出一个反例或边界，说明为什么还要看尾部相关与边缘。</p>
<details><summary>展开答案</summary>
<div><p>Clayton 的 Kendall $\tau=\theta/(\theta+2)$ 是整体相关，但下尾相关 $\lambda_L=2^{-1/\theta}$ 才是「两药同时高毒」的概率。$\theta=2$ 时 $\tau=0.5$、$\lambda_L=0.707$；$\theta=0.5$ 时 $\tau=0.2$、$\lambda_L=0.25$。整体 $\tau$ 相同或相近的两个 Copula，尾部行为可以差很多；而且 Clayton 只允许正相关、上尾相关为 0。若两药毒性是「一个高另一个低」的替代关系（负相关），Clayton 完全不适合。临床决策关心的是尾部（同时过毒），所以必须同时报 $\tau$、$\lambda_L$ 与边缘概率，不能只看一个 $\theta$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.17　设计判断：三组 12 人的一期数据怎么报</div>
<p>回到案例 1.1：50/100/200 mg 三组各 12 人，DLT 为 1/3/7，目标 $\phi=0.30$。有人只报「100 mg 的 $p$ 值 > 0.05，所以安全」。请写出更完整的报告要点，并说明下一步设计。</p>
<details><summary>展开答案</summary>
<div><p>报告至少包含：① 每组 $n$、$x$、点估计；② 精确（Clopper–Pearson）95% 区间；③ 区间与目标 $\phi=0.30$ 的关系；④ 三组区间大量重叠、无法区分相邻剂量；⑤ 预设的临床/统计决策规则。$p>0.05$ 只说明「未发现显著差异」，不证明安全；$n=12$ 的功效很低。下一步：把 100 mg 作为二期起点，但继续收集安全性；或改用 CRM/BOIN 借剂量间单调信息（第 7 章），并预先规定过毒控制规则。报告里应明确「这是小样本、宽区间下的暂定推荐」，不能写成「已证明安全」。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 随机变量 | random variable | 把随机结果映成数字的函数 |
| 概率质量/密度函数 | probability mass / density function (pmf/pdf) | 离散型取各值概率；连续型积分为概率 |
| 累积分布函数 | cumulative distribution function | $F(y)=P(Y\le y)$ |
| 期望 | expectation | 分布的长期平均 |
| 方差 | variance | 偏离均值的平方平均 |
| 伯努利/二项分布 | Bernoulli / binomial distribution | 单次二分类；$n$ 次独立 Bernoulli 成功数 |
| Beta 二项分布 | beta-binomial distribution | $p$ 随机化后的过离散二项 |
| 负二项分布 | negative binomial distribution | 达 $r$ 次成功所需试验数 |
| 泊松分布 | Poisson distribution | 单位时间稀有事件计数 |
| 超几何分布 | hypergeometric distribution | 有限总体不放回抽样 |
| 正态分布 | normal distribution | 连续对称轻尾，CLT 极限 |
| 卡方分布 | chi-squared distribution | 标准正态平方和 |
| t 分布 | t-distribution | 正态除以卡方根，小样本 |
| F 分布 | F-distribution | 两卡方之比 |
| 柯西分布 | Cauchy distribution | 重尾，期望与方差不存在 |
| 威布尔分布 | Weibull distribution | 生存分析常用参数族 |
| 中心极限定理 | central limit theorem (CLT) | 标准化均值依分布收敛到正态 |
| Delta 方法 | delta method | 用一阶泰勒近似非线性估计量方差 |
| 似然函数 | likelihood function | 把数据概率看成参数的函数 |
| 最大似然估计 | maximum likelihood estimate (MLE) | 最大化似然得到的估计 |
| 得分函数 | score function | 对数似然的一阶导 |
| Fisher 信息 | Fisher information | score 的方差 / 负二阶导期望 |
| 置信区间 | confidence interval | 重复抽样下具指定覆盖率的随机区间 |
| Wald 检验 | Wald test | 用 $\hat\theta$ 与其标准误构造 |
| 似然比检验 | likelihood ratio test | 约束与无约束对数似然之差的两倍 |
| 得分检验 | score test | 只需在 $H_0$ 下拟合 |
| p 值 | p-value | $H_0$ 下出现当前或更极端结果的概率 |
| 第一类错误 | type I error | $H_0$ 真却拒绝，率 $\alpha$ |
| 统计效能 | statistical power | $H_1$ 真时拒绝的概率 $1-\beta$ |
| Copula | copula | 把边缘分布与相关结构拼成联合分布的函数 |
| 离散/连续均匀分布 | discrete / continuous uniform distribution | 有限个等可能取值；区间上密度恒定 |
| 对数正态分布 | lognormal distribution | 取对数后正态，正值右偏 |
| Gamma 分布 | gamma distribution | 正值右偏；指数、卡方是特例 |
| 逆 Gamma 分布 | inverse-gamma distribution | Gamma 的倒数，方差共轭先验 |
| 指数分布 | exponential distribution | 恒定危险率，Gamma 的特例 |
| 几何分布 | geometric distribution | 首次成功前的失败数 |
| 多项分布 | multinomial distribution | 二项的多类别推广 |
| Dirichlet 分布 | Dirichlet distribution | 多项概率向量的共轭先验 |
| Wishart 分布 | Wishart distribution | 卡方的矩阵推广 |
| 逆 Wishart 分布 | inverse-Wishart distribution | 协方差矩阵的共轭先验 |
| Sklar 定理 | Sklar's theorem | 联合分布 = Copula + 边缘 |
| 尾部相关系数 | tail dependence coefficient | 一个分量极小时另一个也极小的条件概率极限 |
| Kendall 秩相关 | Kendall's tau | 基于 concordant/discordant 对的秩相关 |
| Wilson 区间 | Wilson score interval | 二项比例的得分区间，边界表现优于 Wald |
| 覆盖概率 | coverage probability | 重复抽样下区间包含真值的比例 |
| 观测/期望信息 | observed / expected information | $-\ell''(\hat\theta)$ vs $-\E[\ell''(\theta)]$ |
| 相合性 | consistency | 样本趋于无穷时估计依概率趋于真值 |
| 渐近有效性 | asymptotic efficiency | 渐近方差达到 Cramér–Rao 下界 |
| 有限总体校正 | finite population correction | 不放回抽样方差乘 $(N-n)/(N-1)$ |
| S 值 | S-value / surprisal | $-\log_2 p$，用比特表示不相容程度 |

## 易错点

1. **把 pdf 值当概率**：连续型 $f(y)$ 可大于 1，只有积分 $\int_a^b f(y)\dd y$ 才是概率。错在把密度与 pmf 混用；正确做法是「离散求和、连续积分」。
2. **以为二项方差是 $n^2p(1-p)$**：忽略独立性分解，见练习 1.2。病人异质时方差更大，应换 Beta-binomial。
3. **对 Poisson 数据硬套「均值=方差」**：真实不良事件常过离散，需负二项或稳健标准误。
4. **把超几何当二项**：风险集不放回，小总体时低估方差，影响第 4 章 Log-rank。
5. **用正态近似处理重尾/无方差数据**：Cauchy 或极端成本数据下 CLT 不成立，先检查方差有限性。
6. **把 CLT 当成「$n>30$ 就一定正态」**：偏态越强所需 $n$ 越大，且前提永远是方差有限；这是经验阈值不是定理。
7. **Delta 方法用在边界或 $g'=0$**：$\hat p=0$ 时 logit 标准误发散；用校正或精确法。
8. **把「95% 置信区间」说成「参数有 95% 概率落入」**：区间随机、参数固定，95% 是方法覆盖率。见练习 1.6。
9. **把 p 值当 $P(H_0\mid\text{data})$ 或效应大小**：见练习 1.10；第 2 章会展开。
10. **MLE 落在边界仍用 $\chi^2$/正态近似**：方差分量为 0、logistic 完全分离时，标准误与似然比分布都变。
11. **忽略多重检验使 $\alpha$ 膨胀**：多次期中分析各用 1.96 会让整体错误率远超 0.05，第 12 章专门处理。
12. **用 `pagemark p.N` 当印刷页**：本书 PDF 物理页 = 印刷页 + 14，$p.36$ 其实是印刷页 22。
13. **照抄 OCR 公式**：原书整理把绝对值识别成 `\rangle`、分段函数变竖线；关键公式回 PDF 复核。
14. **把「统计显著」等同「临床有意义」**：大样本下微小差异也显著，需预设临床界值（第 5、11 章）。
15. **负二项参数化搞反**：原书写法 $p^x(1-p)^r$ 里 $p$ 是失败概率；R 的 `dnbinom(..., prob=p)` 里 `prob` 是成功概率。同一组数字代进去，均值会差一个倒数。
16. **Gamma 的 rate/scale 搞混**：$\beta$ 是率时 $\E=\alpha/\beta$，是尺度时 $\E=\alpha\beta$；R 默认 `rate`。Weibull 的 $\lambda$ 与 R 的 `scale` 也差一个 $1/\gamma$ 次方。
17. **把对数正态的均值当典型值**：对数正态均值 $e^{\mu+\sigma^2/2}$ 被右尾拉高；临床「平均费用」可能远高于「典型病人费用」，应同时报中位数/分位数。
18. **用 Clayton 处理负相关或上尾相关**：Clayton 只允许正相关、只刻画下尾；两药毒性「此消彼长」或「同时低毒」聚集时，应换 Frank/Gumbel 或不用 Copula。
19. **把「$p>0.05$」当「安全/无差异」**：小样本功效低，未拒绝只说明证据不足；应看区间与功效，必要时报告「不能排除临床重要差异」。
20. **区间与检验用了不同近似**：Wald 检验配 Clopper–Pearson 区间，可能出现「检验拒绝但区间含 0」或反之；报告时统一口径。
21. **把「$n\ge30$」当 CLT 保证**：偏度大、重尾、$p$ 靠近 0/1 时需要更大 $n$；先看 Berry–Esseen 的偏度项，或直接模拟覆盖率。
22. **把 Fisher 信息当方差**：信息越大，估计方差越小；$\mathrm{se}\approx1/\sqrt{n\mathcal I_1}$。把信息直接当标准误会把精度说反。

## 原书问题记录

| 位置 | 现象 | 处理 |
|---|---|---|
| 1.2.2 连续型分布列表（印刷页 21–22） | 整理版编号从 (5) 跳到 (8)，(6) 指数分布、(7) 卡方分布标题层级丢失 | 待核：需回 PDF 印刷页 21–22 确认是 OCR 层级问题还是原书编号问题；本讲按数学含义补齐为 11 个分布，不改原书编号 |
| 1.7 小结（印刷页 36） | HTML 出现两个 1.7 标题（`sec-sec:0029` 与 `p36-b2`） | 判定为整理重复；本讲只保留一个小结 |
| 全章分布表 | 部分期望/方差以位图呈现，文本层无数字 | 每处回 PDF 或按标准分布表核对后重算，标「领域共识」 |
| 1.4 Copula | 仅列 Clayton，未给 Sklar 定理的一般形式 | 教学补充：本讲补 Sklar 分解，标「拓展选读」，不冒充原书内容 |
| 1.2.1 (5) 负二项（印刷页 18） | 正文说 $p$ 是「每次实验成功的概率」，但 pmf 写成 $\binom{x+r-1}{x}p^x(1-p)^r$、均值 $rp/(1-p)$，这组公式对应的是「$p$ 为失败概率」；与 R 的 `dnbinom(prob=)` 含义相反 | 待核：回 PDF 印刷页 18 确认原书参数化；本讲 1.2.1 同时给出两种写法，并在代码中显式换算，避免照抄 |
| 1.5 CLT 表述（印刷页 23–25） | 原书以「大样本近似正态」叙述，未列出 Lindeberg–Feller 条件与收敛速度 | 教学补充：本讲补 Berry–Esseen 与「$n\ge30$ 不是定理」的边界，标「教学补充」 |

> 说明：以上「待核」项在后续精读时回 PDF 核实；核实前不当作定论。

## 复现记录

- 环境：R 4.6.0（以集成者实际运行为准）。
- 脚本：`code/chapter-01.R`，固定种子 `20261201`；只用 R 基础包。
- 复算内容：① 二项 MLE 与标准误（练习 1.7、图 1.3）；② Delta 方法 logit 方差（练习 1.3）；③ CLT 覆盖率模拟（指数/均匀总体）与 Cauchy 失效对照；④ Wald 置信区间覆盖率。
- 实际运行（2026-11-07，命令 `/usr/bin/time -p Rscript code/chapter-01.R`）：

```text
R: R version 4.6.0 (2026-04-24) 

[1] 二项 MLE
n = 50 x = 8 phat = 0.16 se = 0.0518 
95% Wald CI = [0.05838, 0.26162]
95% Clopper-Pearson CI = [0.0717, 0.29113]

[2] Delta 方法 logit(phat)
p = 0.2 n = 100  Var(logit) ~ 0.0625  SE ~ 0.25 
模拟 logit 方差 = 0.06648 （Delta 近似 0.0625 ）

[3] 正态均值 95% 区间覆盖率
n = 25 reps = 20000 覆盖率 = 0.9509  MC 标准误 = 0.0015 

[4] CLT：标准化均值应与 N(0,1) 接近（均值~0，方差~1，|Z|>1.96 约 0.05）
  n= 1  指数: mean=+0.010 var=1.024 tail=0.056 | 均匀: mean=+0.007 var=0.995 tail=0.000
  n= 5  指数: mean=+0.007 var=1.006 tail=0.044 | 均匀: mean=-0.000 var=0.991 tail=0.045
  n=30  指数: mean=+0.003 var=1.002 tail=0.048 | 均匀: mean=+0.007 var=0.993 tail=0.050

[5] Cauchy（无方差）：样本均值随 n 仍重尾
  n=  1  中位数=-0.030  IQR=1.980  |mean|>10 比例=0.064
  n= 10  中位数=-0.018  IQR=1.985  |mean|>10 比例=0.062
  n=100  中位数=0.043  IQR=1.971  |mean|>10 比例=0.064
  对照：正态分布 n=100 时 |mean|>10 比例应为 0.000

[6] 边界：x=0, n=20
phat =0se =0 Wald CI 退化为 [0, 0]
Clopper-Pearson 仍为 [0, 0.1684]

完成。
real 0.39
user 0.36
sys 0.02
```

- 未执行：无。本脚本退出码 0；上方 `real` 行为实际耗时。

## 复习清单

- [ ] 我能把一个临床结局写成随机变量，并说明为什么它属于某个分布族。
- [ ] 我能写出 8 种离散、11 种连续分布的期望与方差，并各举一个临床用途。
- [ ] 我能用指示变量分解推导二项方差，并解释过离散从哪来。
- [ ] 我能说出正态、卡方、t、F 之间的构造链。
- [ ] 我能用一阶泰勒展开推导 Delta 方法，并算 logit($\hat p$) 的近似方差。
- [ ] 我能解释 CLT 的两个前提，并给出 Cauchy 这个失效反例。
- [ ] 我能写出似然、score 方程、Fisher 信息与 MLE 标准误公式。
- [ ] 我能手算二项比例的 $\hat p$、$\mathrm{se}$ 与 95% Wald 区间。
- [ ] 我能推导「已知 $\sigma$ 的正态均值区间覆盖率为 $1-\alpha$」。
- [ ] 我能区分 Wald / 得分 / 似然比检验，并说出 LRT 为何是 $\chi^2$。
- [ ] 我能解释「95%」指的是方法覆盖率，不是单个区间的概率。
- [ ] 我能列出 p 值不是的三样东西。
- [ ] 我知道 Wald 区间在 $\hat p=0$ 或 $n$ 小时会失效，并知道两种补救。
- [ ] 我知道 Delta 方法在边界/不可导时失效。
- [ ] 我能说出多重检验为何使 $\alpha$ 膨胀，以及它在第 12 章的地位。
- [ ] 我能把 `pagemark p.N` 换算成印刷页（减 14）。
- [ ] 我能解释「统计显著」与「临床意义」的差别。
- [ ] 我能复现 `code/chapter-01.R` 的覆盖率模拟，并说明种子与重复次数的影响。
- [ ] 我知道本讲哪些内容是「教学补充」而非原书正文。
- [ ] 我能说出第 1 章的工具会在第 7、11、12 章的哪一步被用到。
- [ ] 我能写出负二项的两种参数化，并说出原书与 R 的 `dnbinom(prob=)` 差在哪。
- [ ] 我能说出 Gamma 的 rate/scale、Weibull 的 $\lambda$/scale 的换算关系。
- [ ] 我能解释对数正态的均值为什么大于中位数，以及临床上报哪个更合适。
- [ ] 我能从 Clayton 的 $\theta$ 算出 Kendall $\tau$ 与下尾相关 $\lambda_L$。
- [ ] 我能写出 Wald、Wilson、Clopper–Pearson、似然区间，并说出各自适用场景。
- [ ] 我能说出 MLE 的四条性质，并解释「不变性不等于无偏」。
- [ ] 我能区分观测信息与期望信息，并说出 R 的 `glm()` 用哪个。
- [ ] 我能把 $p=0.05$ 转成 S 值，并解释它不是 $P(H_0\mid\text{data})$。
- [ ] 我能解释置信区间与假设检验的对偶关系，以及「区间含 0」与「$p>0.05$」何时会矛盾。
- [ ] 我能用有限总体校正解释 Log-rank 为何用超几何。
- [ ] 我能用 Berry–Esseen 解释「$n\ge30$」为什么不是定理。
- [ ] 我能按 1.7.2 的清单为一个新终点写出分布、估计、区间、检验、样本量五步。

## 延伸阅读

- 原书第 1 章（印刷页 1–36）给出了分布表与频率学派工具的定义；本讲在此之上补了推导、区间比较与设计清单。
- 原书参考文献（印刷页 323–342）中与本章直接相关的经典条目包括 Kaplan–Meier（1958）、Cox（1972）与 Sklar 的 Copula 工作；具体页码以原书参考文献为准，本讲不逐一标注。
- 想深入 CLT 的收敛速度，可查任何标准数理统计教材的 Berry–Esseen 定理；想深入 Copula，可查 Nelsen 的 *An Introduction to Copulas*。这些是**领域经典**，不冒充原书内容。
- 想练习本章代码，先跑 `code/chapter-01.R`，再把种子改掉、重复次数改小，观察 Monte Carlo 标准误如何变化。

> **下一讲**：[第 2 章　贝叶斯统计方法](02-bayesian-methods.html) —— 把「参数固定、数据随机」翻成「参数也有分布」，用先验 + 似然 = 后验重做本章的区间与检验，并第一次看见 p 值与后验概率的冲突。
