# 第 2 章　贝叶斯统计方法

> **一句话地图**：第 1 章把参数当固定、数据当随机；本章反过来，给参数本身一个分布——先验 + 似然 = 后验，用后验直接说「毒性概率大于 0.3 的概率是多少」。这是第 7 章 CRM、第 10 章二期贝叶斯设计、第 12 章贝叶斯成组序贯的共同语言。全书最长一章（49 页），在同一讲内分四个学习单元，不拆讲。先修：第 1 章的分布、似然、区间与检验。

## 学习目标

读完这一讲，你应该能够：

1. 写出贝叶斯公式，并解释先验、似然、后验、边际似然各自的角色；
2. 用 Beta-Binomial 共轭手算一次后验更新，并给出后验均值、方差与可信区间；
3. 区分可信区间与置信区间，并解释为何数值接近但含义不同；
4. 说出六类先验（共轭、Jeffreys、参照、幂方、相称、无信息）的动机与失效情形；
5. 用单参数硬币例子推导 Lindley 悖论，解释固定 p 值下大样本为何反而支持 $H_0$；
6. 计算并对照 p 值与后验概率，说明二者冲突的根源；
7. 写出贝叶斯因子的边际似然积分，解释它如何做模型比较、为何对先验敏感；
8. 解释 BMA 的权重、分层模型借力的机制、GMM 的动机；
9. 用后验期望损失写出一个贝叶斯决策规则，说明与频率检验的差别；
10. 解释 MH / Gibbs 为何收敛到后验，并手跑一个单参数 MH 例子；
11. 判断何时该用贝叶斯（小样本、要借历史信息、要随时更新），何时该用频率（要事先承诺错误率）。

## 先修检查

| 概念 | 在哪补 | 一句话回顾 |
|---|---|---|
| 条件概率、乘法公式 | 第 1 讲 1.2 | $P(A\cap B)=P(A)P(B\mid A)=P(B)P(A\mid B)$ |
| 似然函数 $L(\theta\mid y)$ | 第 1 讲 1.6.1 | 把已观测数据的概率看成参数的函数 |
| 置信区间与 p 值 | 第 1 讲 1.6.2–1.6.3 | 频率学派：参数固定、区间/检验统计量随机 |
| Beta 分布、Gamma 函数 | 第 1 讲 1.2.2 | Beta 定义在 $(0,1)$，是「概率的分布」 |
| 积分/换元、基础 R | 第 00 讲 0.9 | 后验归一化常数常是积分 |

> **先修补课（约 13 行）**：你此前学的检验里，$\theta$ 是一个未知的**固定数**，随机性全在数据。贝叶斯换一个记账方式：$\theta$ 也有不确定性，观测前用先验 $p(\theta)$ 描述，观测后用后验 $p(\theta\mid y)$ 描述。两句话要记牢：第一，贝叶斯公式只是条件概率的移项——$p(\theta\mid y)=p(y\mid\theta)p(\theta)/p(y)$，其中 $p(y)=\int p(y\mid\theta)p(\theta)\dd\theta$ 是「边际似然」，只起归一化作用，所以常写 $p(\theta\mid y)\propto p(y\mid\theta)p(\theta)$。第二，「后验 = 先验 × 似然」不是哲学口号，是一次实打实的乘法：似然是数据带来的新信息，先验是旧信息，乘完再归一化。频率学派问「若 $H_0$ 真，数据有多极端」；贝叶斯问「给定这批数据，$\theta$ 落在某范围的概率多大」。**作者观点**（前言）：本书不宣布谁取代谁，而是按试验阶段选工具——一期/二期要借历史、要随时更新，后验很自然；三期要事先承诺 $\alpha$，频率框架仍是主干。

---

## 单元一　贝叶斯公式与先验（2.1–2.2）

> **阅读层级**：主线必读（2.1、2.2.1–2.2.2）；推导选读（共轭更新推导）；拓展选读（2.2.3–2.2.6 各类先验的构造）。

### 2.1 贝叶斯公式

**临床问题**（承第 5 章一期）：某剂量下 3 名病人出现 0 例 DLT。频率学派给 $\hat p=0$ 与一个退化的 Wald 区间（第 1 章练习 1.9）；临床却需要回答「这个剂量的毒性概率小于目标 0.3 的概率有多大」。把 $p$ 本身当成未知随机变量，才能问这句话。

**记号与假设**：参数 $\theta\in\Theta$（标量或向量），先验 $p(\theta)$，数据分布 $p(y\mid\theta)$（作为 $\theta$ 的函数即似然），后验

$$
p(\theta\mid y)=\frac{p(y\mid\theta)\,p(\theta)}{\int_\Theta p(y\mid\theta')\,p(\theta')\dd\theta'}\ \propto\ p(y\mid\theta)\,p(\theta).
$$

分母 $p(y)$ 称边际似然（或证据）。假设：模型 $p(y\mid\theta)$ 正确、先验已量化全部先验信息、参数空间与积分合法。

> **教学补充推导（原书未展开）：2×2 表看一次诊断试验的贝叶斯更新**。设患病率 $P(D)=0.01$，检测灵敏度 $P(+\mid D)=0.99$、假阳性率 $P(+\mid \bar D)=0.05$。由全概率 $P(+)=0.99\times0.01+0.05\times0.99=0.0594$，故
> $$P(D\mid +)=\frac{0.99\times0.01}{0.0594}=0.167.$$
> 阳性后患病概率只有 16.7%，因为基线患病率太低。把 $D$ 换成「$\theta$ 落在某区间」、$+$ 换成「观测数据」，结构与后验公式完全一样。这张 2×2 表是理解「先验会强烈影响后验」的最小例子，也是 Lindley 悖论（2.4）的伏笔。

**边界/失效**：先验选得极端（把真值附近概率压成 0）会把后验锁死，再多数据也拉不回来；模型误设时后验收敛到「错模型里最接近真的参数」，不是真值。

#### 2.1.1 贝叶斯更新的三条性质

1. **序贯更新（today's posterior is tomorrow's prior）**：若先看到数据 $y_1$，再看到 $y_2$，则
   $$
   p(\theta\mid y_1,y_2)\propto p(y_2\mid\theta)p(\theta\mid y_1).
   $$
   先算 $p(\theta\mid y_1)$，把它当第二段的先验，结果与一次性合并 $y_1,y_2$ 相同（在独立条件下）。这正是一期试验「每入组一批病人就更新一次」的理论依据，也是第 7 章 CRM、第 10 章贝叶斯两阶段可以逐队列更新的原因。
2. **似然原理（likelihood principle）**：给定模型，后验只通过似然依赖数据；两个试验若似然成比例，后验相同。频率派的 p 值不满足这条（它依赖「更极端数据」的抽样空间），这是两派分歧的深层来源之一。
3. **充分统计量**：若 $T(y)$ 是 $\theta$ 的充分统计量，则 $p(\theta\mid y)=p(\theta\mid T(y))$。二项数据只用 $(n,x)$，不用每个病人的顺序；指数/Weibull 生存数据在删失下用总事件数与总暴露时间。这解释了为什么第 4、7 章的似然可以写成很紧凑的形式。

**教学补充**：序贯更新有一个容易忽略的前提——**数据独立**。若同一病人重复测量、或剂量间共享信息，$p(y_2\mid\theta,y_1)\ne p(y_2\mid\theta)$，简单相乘会把相关性重复计算。第 9 章联合用药、第 12 章重复测量都要显式建模相关结构。

### 2.2 先验分布

#### 2.2.1 先验分布的类型（主线必读）

原书按「信息从哪来」把先验分类，本讲用一张表对齐：

| 类型 | 构造动机 | 典型例子 | 主要风险 |
|---|---|---|---|
| 共轭先验 | 后验与先验同族，可手算 | Beta–Binomial、Gamma–Poisson | 为方便而选，可能不代表真实信念 |
| 无信息/均匀先验 | 「让数据自己说话」 | $p(\theta)\propto 1$ |  improper 先验可能导致后验不正；参数化依赖 |
| Jeffreys 先验 | 对参数变换不变 | $p(\theta)\propto\sqrt{\mathcal I(\theta)}$ | 多参数时可能有问题 |
| 参照先验 | 最大化数据带来的信息 | 由 Fisher 信息导出 | 构造复杂 |
| 幂方先验（历史数据） | 用历史试验借力，打折扣 $a_0$ | $L_0(\theta)^{a_0}\pi_0(\theta)$ | 历史与当前人群漂移会引入偏倚 |
| 相称先验 | 动态度量历史与当前的可比性 | 自适应权重 | 权重估计需额外数据 |

> **教学补充（原书未展开）**：Jeffreys 先验为何「不变」？Fisher 信息在重参数化 $\phi=g(\theta)$ 下按 $\mathcal I_\phi(\phi)=\mathcal I_\theta(\theta)[g'(\theta)]^{-2}$ 变换，而 $\sqrt{\mathcal I_\phi}\dd\phi=\sqrt{\mathcal I_\theta}\cdot|g'|^{-1}\cdot|g'|\dd\theta=\sqrt{\mathcal I_\theta}\dd\theta$，所以密度形式不随参数化改变。对 Bernoulli($p$)，$\mathcal I(p)=1/[p(1-p)]$，故 Jeffreys 先验是 $\mathrm{Beta}(1/2,1/2)$。

**先验怎么来（elicitation）**：先验不是「拍脑袋」，常用三条路——

1. **历史数据**：把既往试验的似然（或汇总的均值/方差）作为先验的一部分；若有多项历史研究，可先做 meta-analysis 得到合并估计与不确定性。
2. **专家意见**：问临床专家「最可能的毒性率是多少」「90% 把握的范围有多宽」，再把答案映射到 Beta/Gamma。例如专家给中位数 0.2、90% 区间 $[0.05,0.45]$，可反解 Beta 参数；若只给均值 $\mu$ 与「等效历史样本量」$n_0$，则 $a=\mu n_0$、$b=(1-\mu)n_0$。案例 2.1 的 $\mathrm{Beta}(2,8)$ 就是「均值 0.2、等效 10 人」。
3. **折扣历史（power prior）**：把历史似然取幂 $L_0(\theta)^{a_0}$，$a_0\in[0,1]$ 控制借力强度：
   $$
   \pi(\theta\mid D_0,a_0)\propto L_0(\theta)^{a_0}\pi_0(\theta).
   $$
   $a_0=0$ 完全不借、$a_0=1$ 完全合并；$a_0=0.5$ 相当于把历史样本量打五折。**注意**：幂方先验的归一化常数依赖 $a_0$，做 BF/BMA 时必须写全，否则模型比较会错。
4. **相称先验（commensurate prior）**：设当前参数 $\theta$ 与历史参数 $\theta_0$ 的关系为 $\theta\mid\theta_0\sim\mathrm N(\theta_0,\tau^2)$，$\tau$ 控制「允许漂移多少」。$\tau\to0$ 完全借力，$\tau\to\infty$ 不借力；用当前数据估 $\tau$，实现「历史与当前可比就借、不可比就少借」。

**敏感性分析**：无论用哪种先验，方案里都应预先规定 $a_0$ 或 $\tau$ 的网格（如 $a_0=0,0.5,1$），并报告后验结论是否随先验变化。**若结论只在某一特定先验下成立，说明证据不强**。

#### 2.2.2 共轭先验分布（主线必读，推导选读）

> **教学补充推导（原书未展开）：Beta–Binomial 共轭更新**。设 $X\mid p\sim\mathrm{Bin}(n,p)$，先验 $p\sim\mathrm{Beta}(a,b)$，密度 $p(p)\propto p^{a-1}(1-p)^{b-1}$。似然 $L(p)\propto p^{x}(1-p)^{n-x}$。故
> $$p(p\mid x)\propto p^{a+x-1}(1-p)^{b+n-x-1}=\mathrm{Beta}(a+x,\ b+n-x).$$
> 后验均值 $\frac{a+x}{a+b+n}$，方差 $\frac{(a+x)(b+n-x)}{(a+b+n)^2(a+b+n+1)}$。把 $a,b$ 读成「先验伪成功数/伪失败数」：数据把成功数加 $x$、失败数加 $n-x$。手算例：先验 $\mathrm{Beta}(1,1)$（均匀），$n=3,x=0$ $\Rightarrow$ $\mathrm{Beta}(1,4)$，后验均值 $1/5=0.2$，95% 可信区间由 Beta 分位数得约 $[0.006,0.527]$——比频率 $\hat p=0$ 的退化区间有信息得多。这正是第 7 章 CRM、第 10 章贝叶斯两阶段的更新规则。

**边界**：共轭为方便，不代表真实先验；当历史数据强烈冲突时，幂方先验的折扣 $a_0$ 决定「借多少力」，$a_0=0$ 退化为无历史、$a_0=1$ 完全合并。

### 2.2.3–2.2.6 其余先验（拓展选读）

Jeffreys（2.2.3）用 Fisher 信息给不变先验；参照先验（2.2.4）在「让后验尽量由数据主导」意义下最优；幂方先验（2.2.5）把历史似然 $L_0(\theta)^{a_0}$ 当作先验的一部分，$a_0\in[0,1]$ 控制借用强度；相称先验（2.2.6）用当前数据动态判断历史是否「相称」，不相称时自动降低 $a_0$。**领域共识**：借历史能显著减小小样本试验所需人数，但人群/治疗标准漂移（drift）是最大隐患，方案里必须预先规定折扣与敏感性分析。

---

## 单元二　可信区间、Lindley 悖论与 p 值（2.3–2.6）

> **阅读层级**：主线必读（2.3、2.5、2.6 的结论）；推导选读（Lindley 悖论渐近）；拓展选读（2.5 两类数据的细节）。

### 2.3 可信区间

**定义**：后验的 $\alpha/2$ 与 $1-\alpha/2$ 分位数 $[\,q_{\alpha/2},\ q_{1-\alpha/2}\,]$ 构成 $(1-\alpha)$ 等尾可信区间；或取最高后验密度（HPD）区间。

**与置信区间的根本差别**（第 1 章 1.6.2 对照）：

| | 置信区间（频率） | 可信区间（贝叶斯） |
|---|---|---|
| 随机的是 | 区间 | 参数（给定数据后） |
| 陈述 | 重复抽样下覆盖率 $1-\alpha$ | 给定数据与先验，$\theta$ 落在区间内的概率 $1-\alpha$ |
| 依赖先验 | 否 | 是 |
| 数值 | 大样本+无信息先验时常接近 | 同左 |

> **教学补充**：为什么数值会接近？在正则条件与大样本下，后验渐近 $\mathrm{N}(\hat\theta, [n\mathcal I_1(\hat\theta)]^{-1})$（Bernstein–von Mises 定理，**领域共识**），与 MLE 的抽样分布同形；此时无信息先验的可信区间 ≈ Wald 置信区间。但解释仍不同，小样本/强先验/边界时数值也会分道扬镳。

**边界**：先验不当（improper）会让可信区间无意义；等尾区间在非对称后验下可能不含众数，HPD 更合适但计算更难。

**等尾 vs HPD**：等尾区间取 $q_{\alpha/2}$ 与 $q_{1-\alpha/2}$，两尾各留 $\alpha/2$；HPD 区间是「包含 $1-\alpha$ 后验质量的最短区间」，在非对称后验下会向众数移动。以 $\mathrm{Beta}(2,8)$ 为例，后验均值 0.2、众数 $(a-1)/(a+b-2)=1/8=0.125$，95% 等尾区间 $[0.028,0.483]$；HPD 会更靠近 0.125、上界略低。**两者都合法**，但报告时要说明用哪种；等尾区间在单调变换下保持不变（先算 $p$ 的区间再取 logit，与先算 logit 再取区间一致），HPD 不具备这个不变性。

**可信区间不是预测区间**：可信区间描述**参数** $\theta$ 的不确定性；若问「下一个病人出现 DLT 的概率」，要用后验预测分布
$$
p(\tilde y\mid y)=\int p(\tilde y\mid\theta)p(\theta\mid y)\dd\theta.
$$
对 Beta–二项，给定 $x/n$ 后，新病人 $\tilde Y$ 的预测概率是后验均值 $(a+x)/(a+b+n)$，但「下一个 10 人中出现几个 DLT」要用 Beta–二项分布，方差比二项大（因为 $p$ 本身不确定）。第 10 章的预测概率停止规则正是建立在这个分布上。

### 2.4 Lindley 悖论（推导选读）

**问题**：固定一个「刚好显著」的 p 值（如 0.05），样本量 $n$ 越大，贝叶斯后验反而越支持 $H_0$？

> **教学补充推导（原书未展开）**：设 $y_1,\dots,y_n\sim\mathrm{N}(\theta,1)$，检验 $H_0:\theta=0$，先验给 $H_0$ 点质量 $\pi_0$，在 $H_1$ 下 $\theta\sim\mathrm{N}(0,\tau^2)$。记 $\bar y=z/\sqrt n$（$z$ 固定，对应固定 p 值，如 $z=1.96$）。$H_0$ 下边际似然 $m_0\propto\exp(-z^2/2)$；$H_1$ 下 $\bar y\sim\mathrm{N}(0,1/n+\tau^2)$，边际似然 $m_1\propto(1+n\tau^2)^{-1/2}\exp\!\big(-\frac{z^2}{2(1+n\tau^2)}\big)$。贝叶斯因子
> $$\mathrm{BF}_{01}=\frac{m_0}{m_1}=\sqrt{1+n\tau^2}\,\exp\!\Big(-\frac{z^2}{2}\cdot\frac{n\tau^2}{1+n\tau^2}\Big)\xrightarrow[n\to\infty]{}\infty.$$
> 所以 $n\to\infty$ 时后验 $P(H_0\mid y)\to1$，无论 p 值多小（只要固定）。直觉：大样本下「$\theta$ 恰好为 0」比「$\theta$ 在 $\mathrm{N}(0,\tau^2)$ 里恰好取到 $\bar y$ 这个越来越窄的位置附近」更可能；频率 p 值只问「$H_0$ 下数据极端吗」，不惩罚 $H_1$ 的弥散先验。**结论**：p 值与后验概率衡量的是不同东西，冲突不是计算错误。

**数值表（$z=1.96$、$\tau=1$、$\pi_0=0.5$，与 `code/chapter-02.R` 第 4 节一致）**：

| $n$ | $\mathrm{BF}_{01}$ | $P(H_0\mid y)$ |
|---|---|---|
| 10 | 0.579 | 0.367 |
| 100 | 1.50 | 0.600 |
| 1000 | 4.64 | 0.823 |
| 10000 | 14.65 | 0.936 |

**关键读法**：固定 $z=1.96$ 意味着 $\bar y=1.96/\sqrt n$——**效应量随 $n$ 增大而缩小**。$n=10$ 时 $\bar y=0.62$，$n=10000$ 时 $\bar y=0.0196$。频率 p 值只问「这个效应相对于标准误是否极端」，所以始终 0.05；贝叶斯则把「$\theta$ 恰好为 0」与「$\theta$ 在 $\mathrm N(0,\tau^2)$ 里取一个越来越窄的值」相比，后者在 $n$ 大时更「昂贵」，于是倒向 $H_0$。**这不是说大样本下 p 值一定错**，而是说：固定 p 值、只增大 $n$，对应的效应量在变小，临床意义也在变弱；两套语言对「同样的 p 值」给出的证据强度本来就不同。

**边界**：悖论依赖「$H_0$ 有点质量 + $H_1$ 先验固定扩散」这一设定；若改用连续先验、或让 $\tau$ 随 $n$ 缩小，结论会变。第 13 章自适应设计里，这个「大样本下 p 值与后验分歧」会直接影响停止规则。

### 2.5–2.6 p 值与后验概率的关系

**2.5.1 连续型数据**：单侧检验 $H_0:\theta\le0$，$z=\sqrt n\bar y/\sigma$，$p=1-\Phi(z)$；在 $\theta\sim\mathrm{N}(0,\tau^2)$ 下可算 $P(\theta\le0\mid y)$，二者通常不等。

**2.5.2 两分类型数据**：二项 $x\sim\mathrm{Bin}(n,p)$，检验 $p\le p_0$；单侧 p 值 $P(X\ge x\mid p_0)$，后验概率 $P(p\le p_0\mid x)$（用 Beta 后验）。**可手算小例子**：$n=20,x=8,p_0=0.3$，先验 $\mathrm{Beta}(1,1)$ $\Rightarrow$ 后验 $\mathrm{Beta}(9,13)$；$p=1-\mathrm{pbinom}(7,20,0.3)\approx0.228$，而 $P(p\le0.3\mid x)\approx\mathrm{pbeta}(0.3,9,13)\approx0.20$——此例接近，但换 $n$、换先验就能拉开。

**2.6 简单假设下的比较**：原书用「平均 p 值 / 平均后验概率」与数值模拟显示二者系统性差异。

> **教学补充（领域共识）**：在 $H_0$ 为真时，p 值服从 $\mathrm{Unif}(0,1)$（第 1 章已证），其平均是 0.5；而点质量先验下的后验 $P(H_0\mid y)$ 在 $H_0$ 真时平均远大于 0.5。这不是谁对谁错，而是「$H_0$ 下的数据极端程度」与「$H_0$ 为真的概率」本就不是同一个量。第 2.6.2 的模拟（本讲 R 脚本复现）会给出具体数值对照。

**边界**：把 p 值阈值 0.05 直接当「$H_0$ 为真的概率 5%」是常见误读；第 1 章练习 1.10 已列，这里给出后验侧的量化。

---

## 单元三　贝叶斯因子、BMA、分层与 GMM（2.7–2.10）

> **阅读层级**：主线必读（2.7、2.8 的结论）；推导选读（BF 积分、BMA 权重）；拓展选读（2.9、2.10）。

### 2.7 贝叶斯因子

**模型比较问题**：有模型 $M_0$（如「无疗效」）与 $M_1$（「有效」），各自先验 $p(M_k)$、参数先验 $p(\theta_k\mid M_k)$。贝叶斯因子

$$
\mathrm{BF}_{01}=\frac{p(y\mid M_0)}{p(y\mid M_1)}=\frac{\int p(y\mid\theta_0,M_0)p(\theta_0\mid M_0)\dd\theta_0}{\int p(y\mid\theta_1,M_1)p(\theta_1\mid M_1)\dd\theta_1}.
$$

后验模型概率 $P(M_0\mid y)\propto \mathrm{BF}_{01}\,p(M_0)$。

> **教学补充推导（原书未展开）：BF 对先验敏感的原因**。分子分母都是「先验平均下的似然」。若 $M_1$ 的参数先验很弥散（$\tau$ 大），大部分先验质量落在与数据不符的 $\theta$ 上，$\int$ 被拉低，BF 偏向 $M_0$——这就是 2.4 Lindley 悖论里 $\sqrt{1+n\tau^2}$ 项的来源，也称 Occam 因子：复杂模型为「参数空间大」付出惩罚。因此 BF 必须报告所用先验并做敏感性分析，不能只给一个数。

**BF 怎么读**：$\mathrm{BF}_{01}=3$ 的意思是「数据在 $M_0$ 下出现的可能性是 $M_1$ 下的 3 倍」，**不是**「$M_0$ 的概率是 75%」。要得到后验模型概率，还需先验模型概率：
$$
\frac{P(M_0\mid y)}{P(M_1\mid y)}=\mathrm{BF}_{01}\times\frac{P(M_0)}{P(M_1)}.
$$
只有先验 odds 为 1 时，$\mathrm{BF}_{01}=3$ 才对应后验概率 $3/4=0.75$。常见的 Jeffreys 刻度（近似）：$1$–$3$ 弱证据、$3$–$10$ 中等、$10$–$30$ 强、$>100$ 决定性；这些阈值是**领域惯例**，不是定理。

**Savage–Dickey 恒等式**（嵌套模型、点 null 的常用技巧）：若 $M_1$ 在 $\theta=\theta_0$ 处退化为 $M_0$，且先验在 $\theta_0$ 处连续，则
$$
\mathrm{BF}_{01}=\frac{p(\theta=\theta_0\mid y,M_1)}{p(\theta=\theta_0\mid M_1)}.
$$
即「后验在零点的密度 ÷ 先验在零点的密度」。它把 BF 变成「后验收缩了多少」，在正态模型里可手算：若 $\theta\mid M_1\sim\mathrm N(0,\tau^2)$，$\bar y\sim\mathrm N(\theta,1/n)$，则 $\mathrm{BF}_{01}=\sqrt{1+n\tau^2}\exp[-\frac{n\bar y^2}{2(1+n\tau^2)}]$，与 2.4 的式子一致（把 $z=\sqrt n\bar y$ 代入）。

**BF 的一致性**：在真实模型下，$n\to\infty$ 时 BF 以指数速度支持真模型；但前提是**两个模型都 proper、且真模型在候选集里**。若真模型不在候选集，BF 会在错误模型间选「最接近」的，不能拯救模型误设。**边界**：improper 先验使边际似然未定义，BF 不可用；高维模型积分难算，需 MCMC/数值积分（2.12）或 bridge sampling。

### 2.8 贝叶斯模型平均（BMA）

**问题**：CRM（第 7 章）里剂量-毒性曲线的「骨架」有多个候选，选哪个？BMA 不硬选，按后验模型概率加权：

$$
p(\theta\mid y)=\sum_{m} p(\theta\mid y,M_m)\,p(M_m\mid y),\qquad p(M_m\mid y)\propto p(y\mid M_m)p(M_m).
$$

> **教学补充**：权重 $p(M_m\mid y)$ 就是由各模型的边际似然归一化而来。好处是避免「选错骨架全盘皆输」，代价是计算量随模型数增长。第 7 章 BMA-CRM 正是把多个骨架的后验 MTD 推荐按此权重合成。

### 2.9 贝叶斯分层模型（拓展选读）

多中心试验里，各中心参数 $\theta_j$ 来自共同超分布 $\theta_j\sim p(\theta_j\mid\phi)$，$\phi$ 再有超先验。最简单的正态–正态分层：
$$
\theta_j\mid\mu,\tau^2\sim\mathrm N(\mu,\tau^2),\qquad
\mu\sim\mathrm N(\mu_0,\sigma_0^2),
$$
$\tau$ 控制中心间异质性（$\tau=0$ 时所有中心完全同质，$\tau\to\infty$ 时各中心独立）。若第 $j$ 中心的数据给出 $\bar y_j\sim\mathrm N(\theta_j,\sigma_j^2/n_j)$，则后验均值近似为
$$
\hat\theta_j=B_j\bar y_j+(1-B_j)\hat\mu,\qquad
B_j=\frac{\tau^2}{\tau^2+\sigma_j^2/n_j}.
$$
$B_j$ 是**收缩因子**：中心内标准误大（样本小、方差大）或中心间异质性小时，$B_j$ 小，估计更多向整体均值 $\hat\mu$ 收缩；反之保留中心个性。这就是「部分池化」（partial pooling）——完全池化（$B_j=0$）假设所有中心一样，完全不池化（$B_j=1$）各算各的；分层模型在两者之间。

**数值直觉**：若 $\tau=0.2$、中心 A 的 $\sigma_A/\sqrt{n_A}=0.1$，则 $B_A=0.04/(0.04+0.01)=0.8$，中心 A 保留 80% 自己的信息；中心 B 的 $\sigma_B/\sqrt{n_B}=0.4$，$B_B=0.04/(0.04+0.16)=0.2$，只保留 20%，大幅向整体收缩。**临床含义**：小中心借大中心的信息，避免「10 个人的中心说有效、100 人的中心说无效」时被小中心噪声带偏。

**边界**：分层模型的核心假设是**可交换性**（exchangeability）——各中心在未观测的层面上「相似但不必相同」。若中心间标准治疗、人群基线差异巨大（不可交换），收缩会把真实差异抹平；$\tau$ 的先验若压得太小，也会过度收缩。方案里应报告 $\tau$ 的后验与收缩因子，不能只报合并均值。第 9 章联合用药的多剂量、第 6 章多臂自适应都靠它借力。

### 2.10 贝叶斯广义矩方法（GMM，拓展选读）

当完整似然难写、但能写出若干矩条件 $\E[g(y,\theta)]=0$ 时，用矩条件的加权二次型构造「拟后验」。**领域共识**：这是频率 GMM 的贝叶斯推广，适合似然误设风险高的情形；代价是后验不再是真正 Bayesian 后验，覆盖率解释要小心。

---

## 单元四　决策理论与 MCMC（2.11–2.12）

> **阅读层级**：主线必读（2.11 决策规则、2.12.4 MH 直觉）；推导选读（MH 平稳分布证明）；拓展选读（2.12.1–2.12.3 抽样法）。

### 2.11 统计决策理论

**问题**：一期试验选 MTD，选高了病人中毒、选低了药被埋没——这不是「假阳性」问题，是**损失**问题（第 00 讲练习 0.11 已埋伏笔）。

定义损失函数 $L(\theta,a)$（$a$ 是行动，如「选剂量 $d$」），贝叶斯规则最小化后验期望损失：

$$
a^*=\arg\min_a\ \E_{\theta\mid y}\big[L(\theta,a)\big]=\arg\min_a\int L(\theta,a)\,p(\theta\mid y)\dd\theta.
$$

> **教学补充**：若 $L(\theta,a)=(\theta-a)^2$（平方损失），最优 $a^*=\E(\theta\mid y)$ 后验均值；若 $L=|\theta-a|$，最优是后验中位数；若 $L$ 是 0–1 损失，最优是后验众数。这解释了「贝叶斯点估计到底报哪个」——取决于你怕什么损失。第 12 章 12.4 用损失函数 + 反向推演做成组序贯决策，第 6 章疗效-毒性权衡也是效用函数。

**二行动例子（继续 vs 停止）**：设「继续」在药物无效时的损失为 $C_{\text{无效}}=100$，「停止」在药物有效时的损失为 $C_{\text{错停}}=50$。给定后验有效概率 $p=P(\text{有效}\mid y)$，则
$$
\E[L\mid\text{继续}]=100(1-p),\qquad \E[L\mid\text{停止}]=50p.
$$
继续优于停止当且仅当 $100(1-p)<50p\iff p>100/150=2/3$。**决策阈值不是 0.95，也不是 0.05，而是由损失比决定**：$p^*=\frac{C_{\text{错停}}}{C_{\text{错停}}+C_{\text{无效}}}$。若「无效药进三期」的代价远高于「有效药被错过」，阈值就低；反之阈值高。这解释了为什么同一批数据在不同决策环境下会得出不同推荐——不是统计结果变了，是损失变了。

**完全信息的期望价值（EVPI）**：若能先知道药物是否有效再决定，就不会有损失；在当前信息下，最优决策的期望损失是 $\min\{100(1-p),50p\}$，这就是「完美信息最多能省下的损失」。若 $p=0.5$，EVPI $=\min(50,25)=25$。**含义**：多做一点试验、把 $p$ 估得更准，其价值不可能超过 EVPI；若试验成本大于 EVPI，就不值得为决策再做更大样本。第 10 章的二阶段设计、第 13 章的自适应加样，本质上都在比较「继续收集信息的价值」与「成本」。

**边界**：损失难量化（毒性 vs 疗效如何换算）是实际应用最大障碍；方案须预先规定，不能事后挑一个「顺眼」的损失。EVPI 也只考虑当前决策，不考虑上市后的长期收益/声誉等；真实决策分析要把这些写进效用函数。

### 2.12 马尔可夫链蒙特卡罗方法（MCMC）

后验常无闭式解（高维、非共轭），需从 $p(\theta\mid y)$ 抽样再算均值/区间。

- **2.12.1 逆变换抽样**：若 $F^{-1}$ 可求，$U\sim\mathrm{U}(0,1)$ 则 $F^{-1}(U)\sim F$。一维基础。
- **2.12.2 拒绝抽样**：用易抽的建议分布 $g$ 包住目标，$M g\ge f$，按 $f/(Mg)$ 概率接受。维数高时接受率崩塌。
- **2.12.3 Gibbs 抽样**：轮流从每个参数的满条件分布 $p(\theta_j\mid\theta_{-j},y)$ 抽样，是 MH 的特例（接受率恒 1）。
- **2.12.4 Metropolis–Hastings**：从当前 $\theta$ 按建议 $q(\theta'\mid\theta)$ 提议，以
  $$\alpha=\min\Big(1,\ \frac{p(\theta'\mid y)q(\theta\mid\theta')}{p(\theta\mid y)q(\theta'\mid\theta)}\Big)$$
  接受。

> **教学补充推导（原书未展开）：MH 为何收敛到后验**。只需验证**细致平衡**：若转移核 $T(\theta\to\theta')=q(\theta'\mid\theta)\alpha(\theta,\theta')$ 满足 $\pi(\theta)T(\theta\to\theta')=\pi(\theta')T(\theta'\to\theta)$（$\pi=p(\cdot\mid y)$），则 $\pi$ 是平稳分布。代入 $\alpha$：当 $\frac{\pi(\theta')q(\theta\mid\theta')}{\pi(\theta)q(\theta'\mid\theta)}<1$ 时，$\pi(\theta)q(\theta'\mid\theta)\alpha=\pi(\theta)q(\theta'\mid\theta)\frac{\pi(\theta')q(\theta\mid\theta')}{\pi(\theta)q(\theta'\mid\theta)}=\pi(\theta')q(\theta\mid\theta')$，恰等于反向流的接受部分；对称情形同理。因为归一化常数 $p(y)$ 在比值里抵消，**MH 只需知道后验的未归一化形式**，这正是它能处理复杂后验的原因。链需满足不可约、非周期、正常返才收敛到唯一平稳分布。

**MCMC 诊断清单**（比「跑一条链」重要得多）：

1. **轨迹图**：链是否在均值附近稳定波动、有没有长期漂移或卡住；多峰后验要看到链在峰间跳转。
2. **多链**：至少 4 条不同初值的链；若各链停在不同的峰，说明未收敛。
3. **$\hat R$（R-hat）**：链间方差与链内方差之比，经验阈值 $\hat R<1.01$；$\hat R$ 大说明链还没混匀。
4. **有效样本量（ESS）**：扣除自相关后的等效独立样本数；报告均值/分位数时 ESS 至少几百，尾部概率需要更多。
5. **接受率**：随机游走 MH 在低维约 0.4–0.5、高维约 0.234 时效率较高；过高说明步长太小（链走得慢），过低说明步长太大（多数提议被拒）。图 2.4 的步长实验就是这条。
6. **后验预测检查**：从后验抽参数、模拟新数据，看模拟数据与观测数据的分布是否相似；不相似说明模型误设，不是 MCMC 的错。

**MCMC 的常见失败模式**：多峰后验（链困在一个峰）、漏斗形后验（如分层模型的 $\tau$ 接近 0 时）、强相关参数（Gibbs 逐坐标更新极慢）、不可识别模型（后验有平坦脊）。现代替代包括 Hamiltonian Monte Carlo / NUTS（利用梯度，混合更快）和变分推断（快但只给近似）；本书第 7、12 章的概念演示仍以 MH/Gibbs 为主，因为最容易手算和理解。

**边界**：链未收敛（burn-in 不够）、自相关高、多峰后验困在局部——都会让「抽样均值」偏。必须看轨迹、多链、有效样本量，不能跑完就报数。

## 2.13 贝叶斯与频率的对照清单

本章不是要你「改信贝叶斯」，而是让你在两套语言之间**有意识地选**。下面这张表是全书的设计决策总表。

| 问题 | 频率学派回答 | 贝叶斯回答 | 何时优先 |
|---|---|---|---|
| 参数是什么 | 固定未知常数 | 随机变量，有先验 | 有可靠历史/专家信息 → 贝叶斯 |
| 区间含义 | 重复抽样覆盖率 | 给定数据的后验概率 | 需要「参数在区间内概率」→ 贝叶斯 |
| 证据强度 | p 值、错误率 | BF、后验概率 | 需要支持 $H_0$ 或模型比较 → BF |
| 期中更新 | 需事先规定 alpha 消耗 | 后验随数据自然更新 | 一期/二期、剂量探索 → 贝叶斯 |
| 确证性试验 | 严格控制第一类错误 | 需校准后验/模拟错误率 | 三期注册 → 频率为主 |
| 小样本 | 渐近近似可能失效 | 后验仍可算，但依赖先验 | 小样本 + 可靠先验 → 贝叶斯 |
| 多重性 | alpha 膨胀需校正 | 后验不自动控制错误率 | 确证性多重终点 → 频率校正 |
| 模型比较 | 假设检验、AIC/BIC | BF、BMA | 模型不确定性重要 → 贝叶斯 |

**选择清单**：

1. **目标是确证还是探索？** 确证（注册申报）优先频率，因为错误率可审计；探索（剂量、信号）可用贝叶斯，因为要借信息、随时更新。
2. **有没有可靠先验？** 有历史数据/专家共识，且能做敏感性分析 → 贝叶斯可借力；没有 → 无信息先验下贝叶斯与频率数值接近，但别假装「客观」。
3. **需不需要「支持 $H_0$」？** p 值不能证明无差异；BF/后验可以给「支持 $H_0$」的证据，但依赖先验。
4. **期中分析多不多？** 贝叶斯后验更新自然，但若用于确证性试验，必须用模拟校准频率性质（第 12 章）。
5. **监管环境？** 多数注册试验仍要求频率的第一类错误控制；贝叶斯设计需与监管事先沟通，并提供 operating characteristics。

**报告规范（贝叶斯）**：① 先验的完整设定与来源；② 敏感性分析（至少 2–3 组先验）；③ MCMC 诊断（$\hat R$、ESS、轨迹）；④ 后验估计与可信区间（说明等尾/HPD）；⑤ 若用于决策，写明损失函数与阈值。**缺任何一项，后验结果都难以复现或审计**。

**报告规范（频率）**：① 主要终点与检验；② 效应量、标准误、区间；③ 样本量与功效假设；④ 多重性/期中分析校正；⑤ 模型假设与敏感性。两套规范不是互斥的——好的三期方案常同时报频率主分析与贝叶斯敏感性分析。

---

## 交互演示：图 2.1　Beta 先验 → 后验随数据更新

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 2.1　先验、似然与后验：一次 Beta-Binomial 更新</p>
    <p class="viz-sub">调先验参数与观测数据，看后验密度如何被数据拉动。数据为教学构造（公式实时计算），不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c2-a">先验 a <output id="c2-a-out">1</output></label>
        <input type="range" id="c2-a" min="0.5" max="10" step="0.5" value="1">
      </div>
      <div class="ctl">
        <label for="c2-b">先验 b <output id="c2-b-out">1</output></label>
        <input type="range" id="c2-b" min="0.5" max="10" step="0.5" value="1">
      </div>
      <div class="ctl">
        <label for="c2-x">成功数 x / n=20 <output id="c2-x-out">4</output></label>
        <input type="range" id="c2-x" min="0" max="20" step="1" value="4">
      </div>
    </div>
    <div id="c2-fig1"></div>
    <div class="viz-readout" id="c2-readout1"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>先验</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>似然(缩放)</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>后验</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c2-fig1");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var aIn = document.getElementById("c2-a"), bIn = document.getElementById("c2-b"),
        xIn = document.getElementById("c2-x"), out = document.getElementById("c2-readout1");
    function logchoose(n, k) { var s = 0; for (var i = 1; i <= k; i++) s += Math.log(n - k + i) - Math.log(i); return s; }
    function draw() {
      var a = +aIn.value, b = +bIn.value, x = +xIn.value, n = 20;
      document.getElementById("c2-a-out").textContent = a;
      document.getElementById("c2-b-out").textContent = b;
      document.getElementById("c2-x-out").textContent = x;
      var A = a + x, B = b + n - x;
      var prior = [], like = [], post = [], ymax = 0;
      for (var j = 1; j < 200; j++) {
        var p = j / 200;
        var pv = C.dbeta(p, a, b), qv = C.dbeta(p, A, B);
        var lv = Math.exp(logchoose(n, x) + x * Math.log(p) + (n - x) * Math.log(1 - p));
        prior.push([p, pv]); post.push([p, qv]);
        ymax = Math.max(ymax, pv, qv);
      }
      // 似然单独缩放到同图可见
      var lmax = 0;
      for (var j2 = 1; j2 < 200; j2++) { var p2 = j2 / 200;
        lmax = Math.max(lmax, Math.exp(logchoose(n, x) + x * Math.log(p2) + (n - x) * Math.log(1 - p2))); }
      for (var j3 = 1; j3 < 200; j3++) { var p3 = j3 / 200;
        var lv3 = Math.exp(logchoose(n, x) + x * Math.log(p3) + (n - x) * Math.log(1 - p3));
        like.push([p3, lv3 / lmax * ymax * 0.9]); }
      var chart = new C.Chart(host, { height: 320, xDomain: [0, 1], yDomain: [0, ymax * 1.1],
        xLabel: "概率 p", yLabel: "密度", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 1); }, yFormat: function (v) { return C.fmt(v, 1); } });
      chart.setScales([0, 1], [0, ymax * 1.1]).axes();
      chart.line(prior, { color: "var(--ink-3)", width: 2, dash: "5 3" });
      chart.line(like, { color: "var(--series-2)", width: 2, dash: "2 2" });
      chart.area(post, { color: "var(--series-1)", opacity: 0.14 });
      chart.line(post, { color: "var(--series-1)", width: 2.6 });
      var cri = [C.qbeta(0.025, A, B), C.qbeta(0.975, A, B)];
      chart.vline(A / (A + B), { color: "var(--accent)", dash: "3 3" });
      out.innerHTML = "<p><strong>先验 Beta(" + a + ", " + b + ") + 数据 $x=" + x + "/" + n + "$ → 后验 Beta(" + A + ", " + B + ")</strong></p>" +
        "<p>后验均值 $= " + C.fmt(A / (A + B), 3) + "$，95% 可信区间 [" + C.fmt(cri[0], 3) + ", " + C.fmt(cri[1], 3) + "]。深赭红虚线是后验均值。</p>" +
        "<p>把 x 从 0 拉到 20：后验峰随数据右移；把先验 a、b 同时拉大（伪样本变多），同样数据对后验的拉动变小——这就是「先验强度」。</p>";
    }
    aIn.oninput = bIn.oninput = xIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 先验 Beta(1,1)、$x=4/20$，先猜后验均值（提示：$(1+4)/(1+1+20)=5/22\approx0.227$），再看读数栏。(2) 把先验改成 Beta(10,10)，同样 $x=4$，猜后验均值往哪边偏。(3) 把 $x$ 拉到 0，看 95% 可信区间是否还给出合理宽度——对照第 1 章练习 1.9 的 Wald 区间退化。

**最后解释**：共轭把「先验伪计数 + 数据计数」变成一条简单加法；先验越强（$a+b$ 越大），数据越难拉动。可信区间直接读后验分位数，不依赖大样本正态近似，所以在 $x=0$ 的边界仍可用。

## 交互演示：图 2.2　可信区间与置信区间数值对照

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 2.2　同一批二项数据：可信区间 vs 置信区间</p>
    <p class="viz-sub">对比 Beta 后验等尾可信区间、Clopper–Pearson 精确区间与 Wald 区间。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c2-n2">样本量 n <output id="c2-n2-out">20</output></label>
        <input type="range" id="c2-n2" min="5" max="80" step="5" value="20">
      </div>
      <div class="ctl">
        <label for="c2-x2">成功数 x <output id="c2-x2-out">3</output></label>
        <input type="range" id="c2-x2" min="0" max="20" step="1" value="3">
      </div>
      <div class="ctl">
        <label for="c2-prior">先验</label>
        <select id="c2-prior">
          <option value="11">Beta(1,1) 均匀</option>
          <option value="0505">Beta(0.5,0.5) Jeffreys</option>
          <option value="55">Beta(5,5) 较强</option>
        </select>
      </div>
    </div>
    <div id="c2-fig2"></div>
    <div class="viz-readout" id="c2-readout2"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c2-fig2");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var nIn = document.getElementById("c2-n2"), xIn = document.getElementById("c2-x2"),
        pIn = document.getElementById("c2-prior"), out = document.getElementById("c2-readout2");
    function draw() {
      var n = +nIn.value, x = Math.min(+xIn.value, n), pk = pIn.value, a, b;
      if (pk === "11") { a = 1; b = 1; } else if (pk === "0505") { a = 0.5; b = 0.5; } else { a = 5; b = 5; }
      document.getElementById("c2-n2-out").textContent = n;
      document.getElementById("c2-x2-out").textContent = x;
      var A = a + x, B = b + n - x;
      var cri = [C.qbeta(0.025, A, B), C.qbeta(0.975, A, B)];
      var cp = C.binomCI(x, n, 0.95);
      var phat = x / n, se = Math.sqrt(Math.max(phat * (1 - phat), 1e-9) / n), z = 1.959964;
      var wald = [Math.max(0, phat - z * se), Math.min(1, phat + z * se)];
      var rows = [
        { lab: "可信区间", lo: cri[0], hi: cri[1], col: "var(--series-1)" },
        { lab: "精确 CI", lo: cp[0], hi: cp[1], col: "var(--series-3)" },
        { lab: "Wald CI", lo: wald[0], hi: wald[1], col: "var(--series-2)" }
      ];
      var chart = new C.Chart(host, { height: 260, xDomain: [0, 1], yDomain: [0, 4],
        xLabel: "概率 p", yLabel: "", xTicks: 6, yTicks: 4,
        xFormat: function (v) { return C.fmt(v, 2); }, yFormat: function (v) { return ""; } });
      chart.setScales([0, 1], [0, 4]).axes();
      rows.forEach(function (r, i) {
        var y = 3 - i;
        chart.line([[r.lo, y], [r.hi, y]], { color: r.col, width: 6 });
        chart.dots([[r.lo, y], [r.hi, y]], { color: r.col, r: 4 });
        chart.label(r.lo, y, r.lab, { dx: 0, dy: -12, color: r.col });
      });
      chart.vline(phat, { color: "var(--ink-3)", dash: "3 3" });
      out.innerHTML = "<p><strong>$n=" + n + "$，$x=" + x + "$，先验 Beta(" + a + "," + b + ")</strong></p>" +
        "<p>可信区间 [" + C.fmt(cri[0], 3) + ", " + C.fmt(cri[1], 3) + "]；精确 CI [" + C.fmt(cp[0], 3) + ", " + C.fmt(cp[1], 3) + "]；Wald [" + C.fmt(wald[0], 3) + ", " + C.fmt(wald[1], 3) + "]。</p>" +
        "<p>把 $x$ 拉到 0 或 $n$：Wald 退化，精确 CI 与可信区间仍合理；换较强先验 Beta(5,5)，可信区间向 0.5 收缩，而两个频率区间完全不变——后验依赖先验，这是含义之差，不是计算错。</p>";
    }
    nIn.oninput = xIn.oninput = pIn.onchange = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $n=20,x=3$，猜三条区间里哪条最宽。(2) 把 $x$ 拖到 0，预测 Wald 会怎样、另两条会不会退化。(3) 切到 Beta(5,5)，看只有哪条区间移动。

**最后解释**：可信区间随先验变，频率区间只随数据变；数值接近是 Bernstein–von Mises 的大样本巧合，含义始终不同。第 2.3 节的表是这张图的文字版。

## 交互演示：图 2.3　Lindley 悖论与 p 值-后验对照

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 2.3　固定 p 值，样本量增大时后验如何倒向 H0</p>
    <p class="viz-sub">左：BF_01 与后验 P(H0|y) 随 n 变化；右：p 值固定时后验概率。数据为教学构造（解析公式），不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c2-z">z 统计量（决定 p 值） <output id="c2-z-out">1.96</output></label>
        <input type="range" id="c2-z" min="1" max="4" step="0.05" value="1.96">
      </div>
      <div class="ctl">
        <label for="c2-tau">H1 先验标准差 tau <output id="c2-tau-out">1</output></label>
        <input type="range" id="c2-tau" min="0.2" max="3" step="0.1" value="1">
      </div>
      <div class="ctl">
        <label for="c2-pi0">H0 先验概率 <output id="c2-pi0-out">0.5</output></label>
        <input type="range" id="c2-pi0" min="0.1" max="0.9" step="0.05" value="0.5">
      </div>
    </div>
    <div id="c2-fig3"></div>
    <div class="viz-readout" id="c2-readout3"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c2-fig3");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var zIn = document.getElementById("c2-z"), tIn = document.getElementById("c2-tau"),
        piIn = document.getElementById("c2-pi0"), out = document.getElementById("c2-readout3");
    function draw() {
      var z = +zIn.value, tau = +tIn.value, pi0 = +piIn.value;
      document.getElementById("c2-z-out").textContent = C.fmt(z, 2);
      document.getElementById("c2-tau-out").textContent = C.fmt(tau, 1);
      document.getElementById("c2-pi0-out").textContent = C.fmt(pi0, 2);
      var ns = [], bf = [], post = [], pval = 2 * (1 - C.pnorm(z));
      for (var n = 1; n <= 2000; n += 10) {
        var b = Math.sqrt(1 + n * tau * tau) *
                Math.exp(-z * z / 2 * (n * tau * tau) / (1 + n * tau * tau));
        ns.push(n); bf.push(Math.log(b) / Math.LN10);
        post.push(pi0 * b / (pi0 * b + (1 - pi0)));
      }
      var chart = new C.Chart(host, { height: 300, xDomain: [0, 2000], yDomain: [0, 1.05],
        xLabel: "样本量 n", yLabel: "后验 P(H0|y)", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return String(Math.round(v)); }, yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([0, 2000], [0, 1.05]).axes();
      var pts = ns.map(function (n, i) { return [n, post[i]]; });
      chart.area(pts, { color: "var(--series-1)", opacity: 0.12 });
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      chart.hline(pi0, { color: "var(--ink-3)", dash: "3 3", label: "先验 P(H0)" });
      // 找 n=100 与 n=2000 的值
      function at(n) { var b = Math.sqrt(1 + n * tau * tau) * Math.exp(-z * z / 2 * (n * tau * tau) / (1 + n * tau * tau));
                       return pi0 * b / (pi0 * b + (1 - pi0)); }
      out.innerHTML = "<p><strong>$z=" + C.fmt(z, 2) + "$ → 双侧 p 值固定为 " + C.fmt(pval, 4) + "（与 $n$ 无关）</strong></p>" +
        "<p>后验 $P(H_0\\mid y)$：$n=10$ 时 " + C.fmt(at(10), 3) + "，$n=100$ 时 " + C.fmt(at(100), 3) + "，$n=2000$ 时 " + C.fmt(at(2000), 3) + "。</p>" +
        "<p>无论 p 值多小，只要固定 $z$，$n$ 够大后后验都趋向 1。把 $\\tau$ 调小：$H_1$ 先验更集中，后验不再那么极端。这就是 Lindley 悖论：p 值不惩罚弥散的备择先验。</p>";
    }
    zIn.oninput = tIn.oninput = piIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $z=1.96$（p≈0.05），先把 $n$ 在读数里从 10 读到 2000，猜后验 $P(H_0)$ 是升还是降。(2) 把 $\tau$ 从 1 拉到 0.2，看曲线是否还那么陡。(3) 把 $z$ 拉到 3（p≈0.0027），看大样本下是否仍倒向 $H_0$。

**最后解释**：这是 2.4 推导的可视化。它不说明「贝叶斯对、频率错」，而是提醒：p 值与后验概率回答不同问题，设计停止规则（第 10、12、13 章）时必须明确用哪一套语言。

## 交互演示：图 2.4　MH 采样轨迹与收敛

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 2.4　Metropolis–Hastings 从后验抽样</p>
    <p class="viz-sub">目标为 Beta 后验（共轭，可对照解析解），用随机游走 MH 采样看轨迹与直方图。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c2-step">建议步长 <output id="c2-step-out">0.15</output></label>
        <input type="range" id="c2-step" min="0.02" max="0.6" step="0.02" value="0.15">
      </div>
      <div class="ctl">
        <label for="c2-seed4">批次 <output id="c2-seed4-out">1</output></label>
        <input type="range" id="c2-seed4" min="1" max="8" step="1" value="1">
      </div>
    </div>
    <div id="c2-fig4"></div>
    <div class="viz-readout" id="c2-readout4"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c2-fig4");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var sIn = document.getElementById("c2-step"), bIn = document.getElementById("c2-seed4"),
        out = document.getElementById("c2-readout4");
    function logpost(p, a, b) { if (p <= 0 || p >= 1) return -Infinity; return (a - 1) * Math.log(p) + (b - 1) * Math.log(1 - p); }
    function draw() {
      var step = +sIn.value, seed = 9000 + (+bIn.value), a = 3, b = 7;
      document.getElementById("c2-step-out").textContent = C.fmt(step, 2);
      document.getElementById("c2-seed4-out").textContent = bIn.value;
      var rng = C.mulberry32(seed), M = 4000, chain = [], cur = 0.5, acc = 0;
      for (var i = 0; i < M; i++) {
        var prop = cur + (rng() * 2 - 1) * step;
        if (prop > 0 && prop < 1 && Math.log(rng()) < logpost(prop, a, b) - logpost(cur, a, b)) { cur = prop; acc++; }
        chain.push(cur);
      }
      var burn = 500, keep = chain.slice(burn);
      var chart = new C.Chart(host, { height: 300, xDomain: [0, 1200], yDomain: [0, 1],
        xLabel: "迭代次数（前 1200 步）", yLabel: "p", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return String(Math.round(v)); }, yFormat: function (v) { return C.fmt(v, 1); } });
      chart.setScales([0, 1200], [0, 1]).axes();
      var traj = []; for (var t = 0; t < 1200; t++) traj.push([t, chain[t]]);
      chart.line(traj, { color: "var(--series-1)", width: 1, opacity: 0.8 });
      chart.hline(a / (a + b), { color: "var(--series-2)", dash: "4 3", label: "真后验均值" });
      var m = C.mean(keep), sd = C.sd(keep);
      out.innerHTML = "<p><strong>目标 Beta(" + a + "," + b + ")，解析均值 " + C.fmt(a / (a + b), 3) + "</strong></p>" +
        "<p>MH 采样均值（去 burn-in 500）= " + C.fmt(m, 3) + "，SD = " + C.fmt(sd, 3) + "，接受率 = " + C.fmt(acc / M, 3) + "（种子 " + seed + "）。</p>" +
        "<p>步长太小：链走得慢、自相关高；步长太大：接受率骤降、链卡住。把步长从 0.02 拉到 0.6，看接受率与均值偏差如何变化——这是 MCMC 诊断的最小演示。</p>";
    }
    sIn.oninput = bIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认步长 0.15，先猜接受率大致区间，再看读数。(2) 把步长拉到 0.02，预测接受率升高但链是否更快覆盖空间。(3) 拉到 0.6，看接受率与均值偏差。

**最后解释**：MH 只需未归一化后验（归一化常数在比值中抵消）；但「跑出一条链」不等于「收敛到后验」，要看接受率、轨迹混合、burn-in 与有效样本量。第 7 章 BMA-CRM、第 12 章贝叶斯决策都依赖这一步。

## 案例

### 案例 2.1　二期单臂贝叶斯设计：先验、后验、预测概率（教学构造，非原书数据）

某二期单臂试验，历史对照响应率 $p_0=0.20$，新药希望达到 $p_1=0.40$。先验用历史数据折扣形成 $\mathrm{Beta}(2,8)$（均值 0.2、等效历史样本量 10）。第一阶段入组 $n=10$ 人，观察到 $x=5$ 例响应。

**第 1 步：后验更新**（2.2.2）。$\mathrm{Beta}(2+5,8+5)=\mathrm{Beta}(7,13)$，后验均值 $7/20=0.35$，95% 等尾可信区间 $[0.163,0.566]$，$P(p>0.2\mid x)=0.932$。

**第 2 步：频率侧对照**（2.5.2）。单侧 p 值 $P(X\ge5\mid p_0=0.2)=1-\mathrm{pbinom}(4,10,0.2)\approx0.033$；它回答「若真实率只有 0.2，看到 ≥5/10 的概率」，不是「$p>0.2$ 的概率」。两者都提示「可能有效」，但含义不同：p 值小说明数据与 $H_0$ 不相容；后验概率 0.932 说明在给定先验与数据下，$p>0.2$ 的把握较大。

**第 3 步：先验敏感性**（2.2.1）。把先验换成 Beta(1,1)（均匀）与 Beta(10,10)（较强、均值 0.5），同样 $x=5/10$：

| 先验 | 后验 | 后验均值 | 95% 可信区间 | $P(p>0.2\mid x)$ |
|---|---|---|---|---|
| Beta(2,8)（历史折扣） | Beta(7,13) | 0.350 | [0.163, 0.566] | 0.932 |
| Beta(1,1)（均匀） | Beta(6,6) | 0.500 | [0.234, 0.766] | 0.988 |
| Beta(10,10)（较强） | Beta(15,15) | 0.500 | [0.325, 0.675] | 1.000 |

**读法**：三种先验下「$p>0.2$」的结论都成立，但点估计从 0.35 变到 0.50，区间宽度也差很多。**结论对「方向」稳健、对「大小」不稳健**——报告时必须把先验与敏感性一起给出，不能只报一个后验均值。

**第 4 步：预测概率**（2.3 的后验预测）。若计划再入组 $m=20$ 人，最终成功的标准是「最终后验 $P(p>0.2\mid y_{\text{final}})>0.95$」。用 Beta–二项预测分布算：未来响应数 $Y$ 的分布为 Beta–二项$(20,7,13)$，$P(Y\ge6)=0.675$，且 $Y\ge6$ 时最终后验 $P(p>0.2)$ 才超过 0.95（$Y=6$ 时 0.965）。所以**当前预测继续并最终成功的概率约 67.5%**；若只要求 $Y\ge5$，概率 79.1%，但 $Y=5$ 时最终后验只有 0.926，达不到 0.95。**预测概率把「现在的不确定性」和「未来的决策规则」连在一起**，这是第 10 章贝叶斯两阶段停止规则的核心。

**第 5 步：决策**（2.11）。若「无效药进入三期」的损失 $C_{\text{无效}}=100$、「有效药被错停」的损失 $C_{\text{错停}}=50$，继续的阈值是 $p^*=50/(50+100)=1/3$。当前 $P(p>0.2)=0.932$ 远高于阈值，继续；若阈值改成 0.95（更怕无效药），则需等更多数据。**阈值由损失比决定，必须在揭盲前写进方案**。

**边界**：先验借了 10 个「历史伪病人」；若当前人群与历史人群漂移（如既往患者更晚期），后验会偏。应做 $a_0=0$（不借历史）与 $a_0=0.5$ 的敏感性分析；若结论翻转，说明历史借力过强。第 10 章会把这一整套变成正式的两阶段设计，并用模拟校准频率性质。

### 案例 2.2　用后验决策选剂量（教学构造，非原书数据）

某一期试验有两个候选剂量：低剂量 $d_L$ 的 DLT 后验为 $\mathrm{Beta}(2,10)$（均值 0.167），高剂量 $d_H$ 为 $\mathrm{Beta}(6,6)$（均值 0.5），目标毒性 $\phi=0.30$。若「选到过毒剂量」的损失是 100、「选到无效剂量」的损失是 40，问选哪个？

- $P(p_L>\phi)=1-\mathrm{pbeta}(0.3,2,10)\approx0.19$；$P(p_H>\phi)=1-\mathrm{pbeta}(0.3,6,6)\approx0.85$。
- 选 $d_L$ 的期望损失 $=100\times0.19=19$；选 $d_H$ 的期望损失 $=100\times0.85=85$。
- 选 $d_L$。但若「无效剂量」的损失升到 200，则选 $d_L$ 为 19、选 $d_H$ 为 85 仍选 $d_L$；只有当「过毒」损失相对「无效」损失足够低时，才会改选 $d_H$。**贝叶斯决策不是「选后验均值最接近 $\phi$ 的」**，而是把两个方向的损失都算进去。

## 练习

<div class="exercise">
<div class="ex-num">练习 2.1　公式：后验归一化</div>
<p>写出 $p(\theta\mid y)$ 的完整分母，并说明为何实际计算常只写 $p(\theta\mid y)\propto p(y\mid\theta)p(\theta)$。</p>
<details><summary>展开答案</summary>
<div><p>$p(y)=\int_\Theta p(y\mid\theta')p(\theta')\dd\theta'$（离散时求和），称边际似然/证据。它与 $\theta$ 无关，只把分子归一化成密度，所以在求众数、做 MH 比值、比较同数据的 $\theta$ 时都抵消。但做模型比较（BF、BMA）时它本身是关键量，不能丢。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.2　推导：Beta-Binomial 共轭更新</div>
<p>由 $X\mid p\sim\mathrm{Bin}(n,p)$ 与 $p\sim\mathrm{Beta}(a,b)$，推导后验，并给后验均值与方差。</p>
<details><summary>展开答案</summary>
<div><p>$p(p\mid x)\propto p^x(1-p)^{n-x}\cdot p^{a-1}(1-p)^{b-1}=p^{a+x-1}(1-p)^{b+n-x-1}$，即 $\mathrm{Beta}(a+x,b+n-x)$。均值 $\frac{a+x}{a+b+n}$，方差 $\frac{(a+x)(b+n-x)}{(a+b+n)^2(a+b+n+1)}$。手算：$a=b=1,n=3,x=0\Rightarrow\mathrm{Beta}(1,4)$，均值 0.2。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.3　推导：Lindley 悖论的 BF 极限</div>
<p>对 2.4 的设定，证明 $n\to\infty$ 时 $\mathrm{BF}_{01}\to\infty$，并解释 Occam 因子。</p>
<details><summary>展开答案</summary>
<div><p>$\mathrm{BF}_{01}=\sqrt{1+n\tau^2}\exp[-\frac{z^2}{2}\frac{n\tau^2}{1+n\tau^2}]$。$\sqrt{1+n\tau^2}\to\infty$，指数项 $\to e^{-z^2/2}$（常数），故整体 $\to\infty$。$\sqrt{1+n\tau^2}$ 是 Occam 因子：$H_1$ 的弥散先验把似然摊薄，数据越能定位 $\theta$，$H_1$ 为其「参数空间大」付的惩罚越重。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.4　反例与边界：improper 先验与 BF</div>
<p>某人用 $p(\theta)\propto 1$（$\theta\in\mathbb R$）算两个模型的贝叶斯因子，说「先验无信息所以客观」。指出问题。</p>
<details><summary>展开答案</summary>
<div><p>improper 先验只定义到一个任意常数 $c$，$p(y\mid M)=\int p(y\mid\theta)c\,\dd\theta$ 随 $c$ 变，BF 是两模型之比，$c_0/c_1$ 未定 → BF 无定义。无信息先验也不是「客观」：它在参数变换下会变（Jeffreys 先验才是为不变性设计的）。做模型比较必须用 proper 先验并报告敏感性。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.5　反例与边界：强先验锁死后验</div>
<p>先验 $\mathrm{Beta}(50,1)$（几乎认定 $p\approx1$），但数据 $n=20,x=0$。后验是什么？这暴露了什么？</p>
<details><summary>展开答案</summary>
<div><p>后验 $\mathrm{Beta}(50,21)$，均值 $\approx0.704$——20 个全失败仍拉不回 0.5 以下。暴露「先验把真值附近概率压得过低时，有限数据无法纠正」。补救：做先验敏感性、用较弱先验、或用幂方先验的折扣显式限制历史强度。方案里必须预先规定先验。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.6　数值/代码：p 值与后验概率对照</div>
<p>$n=20,x=8,p_0=0.3$，先验 Beta(1,1)。手算单侧 p 值 $P(X\ge8\mid0.3)$ 与后验 $P(p>0.3\mid x)$，并写出 R 验证代码。</p>
<details><summary>展开答案</summary>
<div><p>p 值 $=1-\mathrm{pbinom}(7,20,0.3)\approx0.228$。后验 $\mathrm{Beta}(9,13)$，$P(p>0.3)=1-\mathrm{pbeta}(0.3,9,13)\approx0.80$（注意 p 值是「$\ge x$」的尾概率，后验是「$p>p_0$」的概率，方向定义不同，数值不必接近）。R：<code>1-pbinom(7,20,0.3); 1-pbeta(0.3,9,13)</code>。见 `code/chapter-02.R` 第 3 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.7　数值/代码：MH 采样均值</div>
<p>用随机游走 MH 从 $\mathrm{Beta}(3,7)$ 抽 4000 步、去前 500，报告采样均值与解析均值 $0.3$ 的差，并说明步长过大/过小的后果。</p>
<details><summary>展开答案</summary>
<div><p>合适步长（约 0.1–0.2）时采样均值约 0.30±0.01。步长过小：接受率高但链移动慢、自相关大、有效样本少，均值偏差/蒙特卡洛误差大；步长过大：多数提议被拒、链长时间不动，同样混合差。R 实现见 `code/chapter-02.R` 第 5 节，输出给真实数值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.8　概念：可信区间 vs 置信区间</div>
<p>两者数值常常接近，能否互换解释？给一个它们明显分开的设置。</p>
<details><summary>展开答案</summary>
<div><p>不能。数值接近是 Bernstein–von Mises 大样本 + 弱先验的巧合，解释始终不同。明显分开：小样本 + 强先验（如图 2.2 的 Beta(5,5)）、或参数在边界（$x=0$，Wald CI 退化而可信区间正常）。可信区间依赖先验，置信区间不依赖。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.9　设计判断：何时用贝叶斯</div>
<p>一期剂量探索与三期确证试验，各更倾向哪套语言？为什么？</p>
<details><summary>展开答案</summary>
<div><p>一期：样本小、需借历史/剂量间信息、需随累积数据更新 → 后验概率与决策损失自然（第 7 章 CRM/BOIN）。三期：注册要求事先承诺整体 $\alpha$、错误率可审计 → 频率检验与成组序贯为主干（第 11、12 章）。**作者观点**：本书按阶段选工具，不判谁对。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.10　方法对比：BF 与 p 值</div>
<p>列出 BF 相对 p 值的两个优点与两个代价。</p>
<details><summary>展开答案</summary>
<div><p>优点：① 直接比较两模型、可给「支持 $H_0$」的证据（p 值不能）；② 纳入先验、能做模型平均（BMA）。代价：① 对先验（尤其 $H_1$ 弥散度）高度敏感，需敏感性分析；② 边际似然积分高维难算、improper 先验不可用，计算成本高。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.11　推导：序贯更新与一次性更新等价</div>
<p>设 $y_1,y_2$ 在给定 $\theta$ 下独立。证明先更新 $y_1$ 得到 $p(\theta\mid y_1)$、再把它当先验更新 $y_2$，与一次性用 $(y_1,y_2)$ 更新得到同一后验。</p>
<details><summary>展开答案</summary>
<div><p>先更新：$p(\theta\mid y_1)\propto p(y_1\mid\theta)p(\theta)$；再更新：$p(\theta\mid y_1,y_2)\propto p(y_2\mid\theta)p(\theta\mid y_1)\propto p(y_2\mid\theta)p(y_1\mid\theta)p(\theta)$。一次性：$p(\theta\mid y_1,y_2)\propto p(y_1,y_2\mid\theta)p(\theta)=p(y_1\mid\theta)p(y_2\mid\theta)p(\theta)$（独立）。两式相同。**前提**：给定 $\theta$ 时 $y_1,y_2$ 独立；若同一病人重复测量，需改用联合似然。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.12　推导：由均值与等效样本量定 Beta 先验</div>
<p>若先验均值 $\mu$、等效历史样本量 $n_0$，证明 $\mathrm{Beta}(a,b)$ 的参数为 $a=\mu n_0$、$b=(1-\mu)n_0$；并说明 $n_0$ 的临床含义。</p>
<details><summary>展开答案</summary>
<div><p>Beta 均值 $a/(a+b)=\mu$，总参数 $a+b=n_0$，解得 $a=\mu n_0$、$b=(1-\mu)n_0$。$n_0$ 是「先验相当于多少个病人」：$n_0$ 越大，先验越强，同样数据对后验的拉动越小。案例 2.1 的 Beta(2,8) 就是 $\mu=0.2,n_0=10$。**注意**：$n_0$ 不是实际历史样本量，而是折扣后的等效量；人群漂移时应把 $n_0$ 调小。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.13　推导：正态–正态的 Savage–Dickey BF</div>
<p>设 $H_0:\theta=0$，$H_1:\theta\sim\mathrm N(0,\tau^2)$，$\bar y\mid\theta\sim\mathrm N(\theta,1/n)$。用 Savage–Dickey 恒等式推导 $\mathrm{BF}_{01}$。</p>
<details><summary>展开答案</summary>
<div><p>$H_1$ 下先验 $\theta\sim\mathrm N(0,\tau^2)$，后验 $\theta\mid y\sim\mathrm N(\frac{n\tau^2\bar y}{1+n\tau^2},\frac{\tau^2}{1+n\tau^2})$。Savage–Dickey：$\mathrm{BF}_{01}=p(\theta=0\mid y)/p(\theta=0)$。先验密度在 0 处 $\frac{1}{\sqrt{2\pi}\tau}$；后验密度在 0 处 $\frac{\sqrt{1+n\tau^2}}{\sqrt{2\pi}\tau}\exp[-\frac{n^2\tau^2\bar y^2}{2(1+n\tau^2)}]$。相除得 $\sqrt{1+n\tau^2}\exp[-\frac{n\bar y^2}{2(1+n\tau^2)}]$，把 $z=\sqrt n\bar y$ 代入即 $\sqrt{1+n\tau^2}\exp[-\frac{z^2}{2}\frac{n\tau^2}{1+n\tau^2}]$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.14　数值/代码：先验敏感性</div>
<p>数据 $x=5,n=10$。分别用 Beta(1,1)、Beta(2,8)、Beta(10,10) 计算后验均值、95% 可信区间与 $P(p>0.2)$，写出 R 代码，并说明哪个结论最稳健、哪个最不稳健。</p>
<details><summary>展开答案</summary>
<div><p>后验分别为 Beta(6,6)、Beta(7,13)、Beta(15,15)；均值 0.500、0.350、0.500；95% CI [0.234,0.766]、[0.163,0.566]、[0.325,0.675]；$P(p>0.2)$ 分别为 0.988、0.932、1.000。R：<code>a&lt;-c(1,2,10); b&lt;-c(1,8,10); A&lt;-a+5; B&lt;-b+5; cbind(A/(A+B), qbeta(.025,A,B), qbeta(.975,A,B), 1-pbeta(.2,A,B))</code>。结论「$p>0.2$」在三种先验下都成立（方向稳健）；后验均值从 0.35 到 0.50、区间宽度差近一倍（大小不稳健）。因此报告应以区间与敏感性为主，不要只报一个点估计。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.15　反例/边界：improper 先验的后验也可能 improper</div>
<p>取 $p(\theta)\propto1$（$\theta\in\mathbb R$），数据 $y\mid\theta\sim\mathrm N(\theta,1)$，$n=1$。后验是否 proper？若先验改成 $p(\theta)\propto1$ 但 $\theta>0$，后验是否 proper？</p>
<details><summary>展开答案</summary>
<div><p>第一种：$p(\theta\mid y)\propto\exp[-(y-\theta)^2/2]$，是正常密度，后验 proper（均匀先验在实数轴上 improper，但与正态似然相乘后可归一化）。第二种：后验是截断正态在 $\theta>0$ 上，仍 proper。**但**：若似然也很平（如 $n=0$ 或数据不提供信息），improper 先验会导致 improper 后验，所有后验均值/区间都无定义。判断方法：检查 $\int p(y\mid\theta)p(\theta)\dd\theta<\infty$。做 BF 时更严格：improper 先验的边际似然差任意常数，BF 无定义。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.16　设计判断：贝叶斯三期需要什么额外工作</div>
<p>某团队想用贝叶斯后验概率作为三期主要决策依据，声称「后验概率 0.95 就推出有效」。列出至少三项必须先做的工作。</p>
<details><summary>展开答案</summary>
<div><p>① **校准频率性质**：用模拟计算该贝叶斯规则在 $H_0$/$H_1$ 下的第一类错误率与功效（operating characteristics），因为后验概率 0.95 不自动保证 5% 的假阳性率。② **先验预注册与敏感性**：先验必须在揭盲前固定，报告多组先验下的结论；否则「先验」可被事后调参。③ **决策规则与损失**：写明阈值、停止规则、样本量重估规则，并证明不会引入未控制的偏倚。④ **监管沟通**：多数注册试验仍要求频率的第一类错误控制，贝叶斯设计需事先与监管达成一致。⑤ **可复现性**：MCMC 诊断、种子、软件版本。只报一个后验概率远远不够。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.17　概念：等尾可信区间 vs HPD</div>
<p>为什么等尾可信区间在单调变换下不变，而 HPD 不一定？各举一个适用场景。</p>
<details><summary>展开答案</summary>
<div><p>等尾区间由分位数定义：若 $g$ 单调，$g(\theta)$ 的 $\alpha/2$ 分位数就是 $g(q_{\alpha/2})$，所以变换后的区间正好是原区间的变换。HPD 依赖后验密度的形状；非线性变换会改变密度、改变「最短区间」的位置，因此 HPD 变换后不再是变换后的 HPD。适用：等尾用于需要与参数化无关、便于报告的场景（如 OR 的 log 区间）；HPD 用于后验强不对称、希望区间最短且包含众数的场景（如小样本 Beta 后验）。两者都要说明。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 先验分布 | prior distribution | 观测前对参数的信念 |
| 后验分布 | posterior distribution | 观测后更新的参数分布 |
| 似然 | likelihood | $p(y\mid\theta)$ 作为 $\theta$ 的函数 |
| 边际似然 | marginal likelihood / evidence | $p(y)=\int p(y\mid\theta)p(\theta)\dd\theta$ |
| 共轭先验 | conjugate prior | 后验与先验同族 |
| Beta-二项共轭 | Beta-Binomial conjugacy | $\mathrm{Beta}(a,b)\to\mathrm{Beta}(a+x,b+n-x)$ |
| Jeffreys 先验 | Jeffreys prior | $\propto\sqrt{\mathcal I(\theta)}$，重参数化不变 |
| 参照先验 | reference prior | 最大化数据信息的先验 |
| 幂方先验 | power prior | 历史似然打折扣 $L_0^{a_0}$ |
| 相称先验 | commensurate prior | 按历史-当前可比性调权 |
| 可信区间 | credible interval | 后验分位数区间 |
| 最高后验密度区间 | highest posterior density (HPD) | 含众数的最短区间 |
| 置信区间 | confidence interval | 频率学派的覆盖率区间 |
| Lindley 悖论 | Lindley's paradox | 固定 p 值下大样本后验倒向 $H_0$ |
| p 值 | p-value | $H_0$ 下当前或更极端数据的概率 |
| 贝叶斯因子 | Bayes factor (BF) | 两模型边际似然之比 |
| Occam 因子 | Occam factor | 复杂模型因弥散先验受的惩罚 |
| 贝叶斯模型平均 | Bayesian model averaging (BMA) | 按后验模型概率加权 |
| 分层模型 | hierarchical model | 参数来自共同超分布，实现部分池化 |
| 部分池化 | partial pooling | 小组向整体收缩 |
| 广义矩方法 | generalized method of moments (GMM) | 用矩条件构造拟后验 |
| 损失函数 | loss function | $L(\theta,a)$ 量化决策代价 |
| 后验期望损失 | posterior expected loss | 贝叶斯决策的最小化目标 |
| 逆变换抽样 | inverse transform sampling | 用 $F^{-1}(U)$ 抽样 |
| 拒绝抽样 | rejection sampling | 用建议分布包住目标 |
| Gibbs 抽样 | Gibbs sampling | 轮流抽满条件分布 |
| Metropolis–Hastings | Metropolis–Hastings (MH) | 按接受率构造平稳分布为后验的链 |
| 细致平衡 | detailed balance | $\pi T=\pi T'$，保证平稳 |
| burn-in | burn-in | 丢弃未收敛的前段链 |
| 有效样本量 | effective sample size | 扣除自相关后的等效独立样本数 |
| 序贯更新 | sequential updating | 今日后验作明日先验 |
| 似然原理 | likelihood principle | 后验只通过似然依赖数据 |
| 充分统计量 | sufficient statistic | 包含参数全部信息的统计量 |
| 先验诱导 | prior elicitation | 把专家/历史信息转成先验分布 |
| 等效样本量 | effective sample size (prior) | 先验相当于多少个病人 |
| Savage–Dickey 恒等式 | Savage–Dickey density ratio | 用零点前后验密度比算 BF |
| 后验预测分布 | posterior predictive distribution | 给定数据下新观测的分布 |
| 收缩因子 | shrinkage factor | 分层模型中向整体均值收缩的权重 |
| 可交换性 | exchangeability | 单位间相似但不必相同的假设 |
| 完全信息期望价值 | expected value of perfect information (EVPI) | 完美信息最多能省下的损失 |
| R-hat | R-hat / potential scale reduction | 多链收敛诊断 |
| 操作特征 | operating characteristics | 设计在 H0/H1 下的错误率与功效 |

## 易错点

1. **把 $p(y\mid\theta)$ 与 $p(\theta\mid y)$ 方向写反**：前者是数据分布/似然，后者是后验；贝叶斯公式连接二者，不能互换。
2. **丢掉边际似然却去做 BF/BMA**：求后验众数可省，模型比较时 $p(y)$ 正是被比的核心量。
3. **把可信区间解释成置信区间**：可信区间可说「参数落在其中的概率」，置信区间只能说「方法的覆盖率」；反过来也不行。
4. **用 improper 先验算 BF**：边际似然差一个任意常数，BF 无定义。
5. **先验强度没做敏感性**：强先验锁死后验（练习 2.5），方案须预先规定并报告 $a_0$ 变化的影响。
6. **把 p 值当 $P(H_0\mid y)$**：Lindley 悖论与 2.6 的数值对照都显示二者不是一回事。
7. **以为 BF 客观**：$\mathrm{BF}_{01}$ 随 $H_1$ 先验弥散度 $\tau$ 变（图 2.3），必须报先验。
8. **把 BMA 当「选一个最好模型」**：BMA 是加权平均，权重来自边际似然；硬选会低估模型不确定性。
9. **分层模型过度收缩**：中心间真实异质时，强超先验会抹平差异；需检查池化程度。
10. **MH 跑完就报均值**：未收敛/自相关高会让均值偏；要看轨迹、多链、有效样本量。
11. **步长/建议分布不调**：接受率过高或过低都意味着混合差（图 2.4）。
12. **决策损失事后挑**：阈值与损失须预先写进方案，否则等于事后改规则（第 12、13 章）。
13. **把「贝叶斯」等同于「小样本万能」**：借历史人群漂移、模型误设同样会让后验偏。
14. **照抄 OCR 公式**：原书整理把绝对值识别成 `\rangle`、分段函数变竖线；关键公式回 PDF 核对。
15. **沿用上一本英文书的符号/数据**：本书第 2 章用 $p(\cdot)$ 而非 $\pi(\cdot)$，下标从 1 开始，是独立中文教材。
16. **把等效样本量 $n_0$ 当真实历史样本量**：$n_0$ 是折扣后的「伪样本」，人群漂移时应调小；真实历史 100 人经 $a_0=0.3$ 折扣后可能只相当于 30 人。
17. **序贯更新忽略相关性**：同一病人重复测量、剂量间共享信息时，简单把后验当先验相乘会重复计算信息；要显式建模相关结构。
18. **把 BF 当后验概率**：$\mathrm{BF}_{01}=3$ 只说明数据在 $M_0$ 下可能性是 $M_1$ 的 3 倍；后验概率还要乘先验 odds。
19. **Savage–Dickey 用在非嵌套或 improper 先验**：它要求 $M_1$ 在 $\theta_0$ 处退化为 $M_0$、先验在 $\theta_0$ 连续且 proper；否则恒等式不成立。
20. **分层模型过度收缩**：中心间不可交换（基线/标准治疗差异大）时，部分池化会抹平真实差异；要报告 $\tau$ 与收缩因子。
21. **MCMC 单链、不看 $\hat R$/ESS**：一条链跑完就报均值，可能停在局部峰；至少 4 条链、$\hat R<1.01$、ESS 几百以上。
22. **把贝叶斯后验概率 0.95 当频率错误率 5%**：后验概率是给定先验与数据的信念，不是重复试验的假阳性率；用于确证性试验必须模拟校准。
23. **把可信区间当预测区间**：可信区间描述参数，预测区间描述新观测；后者更宽，且要用后验预测分布。

## 原书问题记录

| 位置 | 现象 | 处理 |
|---|---|---|
| 2.13 小结（印刷页 71 附近） | HTML 出现两个 2.13 小结标题 | 判定为整理重复；本讲只保留一个，标「待核」 |
| 2.5–2.6 数值模拟表 | 原书模拟表格多为位图，文本层无表内数字 | 待核：需回 PDF 印刷页相应页核对；本讲用可手算例子与 R 复算替代，不编造原书数值 |
| 2.12 MCMC 公式 | 个别积分上下限/接受率公式 OCR 可能缺右括号 | 待核：本讲按标准 MH 形式重写并注明 |
| 全章 | 先验类型名称（幂方/相称/参照）在不同文献译名不一 | 按原书中文名保留，括注英文，不回译对照 |
| 2.2.5 幂方先验 | 原书给出 $L_0^{a_0}$ 的形式，但未强调归一化常数依赖 $a_0$ | 教学补充：本讲补归一化说明；做 BF/BMA 时必须写全，否则模型比较有偏 |
| 2.11 决策理论 | 原书给损失函数定义，数值例子较少 | 教学补充：本讲补「继续/停止」二行动例子与 EVPI，标「教学构造」 |

> 说明：以上「待核」项在对应精读时回 PDF 核实；核实前不当作定论。

## 复现记录

- 环境：R 4.6.0（以集成者实际运行为准）。
- 脚本：`code/chapter-02.R`，固定种子 `20261202`；只用 R 基础包。
- 复算内容：① Beta-Binomial 后验与可信区间（图 2.1、练习 2.2）；② 可信区间 vs 精确/Wald CI（图 2.2）；③ p 值与后验概率对照（练习 2.6）；④ Lindley 悖论 BF 极限（图 2.3、练习 2.3）；⑤ 随机游走 MH 从 Beta(3,7) 采样（图 2.4、练习 2.7）。
- 实际运行（2026-11-07，命令 `/usr/bin/time -p Rscript code/chapter-02.R`）：

```text
R: R version 4.6.0 (2026-04-24) 

[1] Beta-Binomial 共轭
先验 Beta(1,1) + x=4/n=20 -> 后验 Beta(5,17)
后验均值 =0.2273 方差 =0.00764 95% 可信区间 = [0.0822, 0.4191]
强先验 Beta(50,1) + x=0/20 -> 后验均值 = 0.7042 

[2] 区间对照 n=20, x=3, 先验 Beta(1,1)
可信区间   = [0.0545, 0.3634]
Clopper-Pearson = [0.0321, 0.3789]
Wald       = [0, 0.3065]

[3] p 值与后验概率
单侧 p 值 P(X>=8|p0=0.3) = 0.2277 
后验 P(p>0.3|x) (Beta(9,13)) = 0.8523 

[4] Lindley 悖论 (z=1.96, 双侧 p=0.05)
  n=   10 BF01=  0.5785 P(H0|y)=0.3665
  n=  100 BF01=     1.5 P(H0|y)=0.6001
  n= 1000 BF01=   4.644 P(H0|y)=0.8228
  n=10000 BF01=   14.65 P(H0|y)=0.9361
  tau=0.2 时 n=10000 的 P(H0|y) = 0.7467

[5] MH 采样 Beta(3,7)，解析均值 = 0.3
  step=0.02 采样均值=0.3523 SD=0.1104 接受率=0.9715
  step=0.15 采样均值=0.3092 SD=0.1414 接受率=0.7905
  step= 0.6 采样均值=0.3063 SD=0.1427 接受率=0.3602

完成。
real 0.10
user 0.07
sys 0.01
```

- 未执行：无。本脚本退出码 0；上方 `real` 行为实际耗时。

## 复习清单

- [ ] 我能写出贝叶斯公式并解释四项（先验/似然/后验/边际似然）的角色。
- [ ] 我能用 2×2 表解释「先验如何强烈影响后验」。
- [ ] 我能手算一次 Beta-Binomial 共轭更新并给均值、方差、可信区间。
- [ ] 我能说出六类先验的动机与主要风险。
- [ ] 我知道 Jeffreys 先验为何对重参数化不变。
- [ ] 我能区分可信区间与置信区间，并给出二者明显分开的设置。
- [ ] 我能推导 Lindley 悖论的 BF 极限并解释 Occam 因子。
- [ ] 我能说明 p 值与后验概率为何冲突而非谁算错。
- [ ] 我能写出 BF 的边际似然积分并说明它对先验敏感。
- [ ] 我能解释 BMA 权重、分层部分池化、GMM 的动机。
- [ ] 我能用后验期望损失写出一个贝叶斯决策规则。
- [ ] 我能说明平方/绝对/0-1 损失分别对应哪个后验点估计。
- [ ] 我能用细致平衡说明 MH 为何收敛到后验。
- [ ] 我知道 MH 跑完要检查 burn-in、接受率、自相关与有效样本量。
- [ ] 我知道 improper 先验不能用于 BF。
- [ ] 我能为一期/三期各选一套语言并说明理由（作者观点）。
- [ ] 我知道借历史数据的风险是人群漂移，须做敏感性分析。
- [ ] 我能把 `pagemark p.N` 换算成印刷页（减 14）。
- [ ] 我能复现 `code/chapter-02.R` 的 MH 采样与 p 值-后验对照。
- [ ] 我知道本章哪些内容是「教学补充」而非原书正文。
- [ ] 我能证明序贯更新与一次性更新等价，并说出「独立」这个前提。
- [ ] 我能由均值与等效样本量写出 Beta 先验参数。
- [ ] 我能解释幂方先验的归一化常数为何影响 BF。
- [ ] 我能把 $\mathrm{BF}_{01}=3$ 正确翻译成后验 odds，而不是「75% 概率」。
- [ ] 我能用 Savage–Dickey 恒等式推导正态–正态 BF。
- [ ] 我能区分等尾可信区间与 HPD，并说出各自适用场景。
- [ ] 我能写出后验预测分布，并解释它为何比二项预测更宽。
- [ ] 我能写出分层模型的收缩因子，并解释小中心为何收缩更多。
- [ ] 我能用损失矩阵算「继续/停止」阈值与 EVPI。
- [ ] 我能列出 MCMC 的五项诊断（轨迹、多链、$\hat R$、ESS、接受率）。
- [ ] 我能说出贝叶斯三期设计必须额外做的频率校准与先验预注册。
- [ ] 我能按 2.13 的报告规范列出一份贝叶斯分析清单。

## 延伸阅读

- 原书第 2 章（印刷页 23–71）是全书最长的一章，覆盖先验、可信区间、Lindley 悖论、BF/BMA、分层、GMM、决策与 MCMC；本讲按四个单元重排，并补了推导与数值例。
- 原书参考文献（印刷页 323–342）中与本章相关的经典包括 Lindley（1957）的悖论、Jeffreys 的先验工作、Savage–Dickey 密度比、以及 MCMC 的 Metropolis–Hastings/Gibbs 原始文献；具体页码以原书参考文献为准。
- 想深入贝叶斯计算，可读 Gelman 等 *Bayesian Data Analysis*；想深入先验诱导，可读 O'Hagan 等的 elicitation 综述。这些是**领域经典**，不冒充原书内容。
- 代码练习：跑 `code/chapter-02.R`，改先验参数与 MH 步长，观察后验均值、区间宽度与接受率；再把种子换掉，看 Monte Carlo 误差。

> **下一讲**：[第 3 章　广义线性模型](03-generalized-linear-models.html) —— 把第 1 章的线性模型经联接函数推广到二分类/计数终点，为第 6 章毒性模型与第 11 章二分类样本量备好零件。
