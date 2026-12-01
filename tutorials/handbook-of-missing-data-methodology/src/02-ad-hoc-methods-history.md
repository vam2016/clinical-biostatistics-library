# 第 2 章　部分观测数据分析方法的发展与对 ad hoc 方法的评析

> 原书第 2 章，印刷页 23–46（PDF 物理页 48–71）。作者：James R. Carpenter、Michael G. Kenward。
> 本章记号：与第 1 章一致，$Y_i^{o}$、$Y_i^{m}$、$R_i$；选择模型处用 $\pi_i=\Pr(R_i=1)$。第 2 章的历史叙述按作者自己的经历写成，本讲标注「作者观点」处即原书立场。

## 学习目标

读完这一讲，你应该能够：

1. 说出缺失数据方法的三条主流：计算类、推断类、半参数类，并各举两个代表工作。
2. 叙述 EM 算法的历史渊源（1926–1977）与三步结构，说明它为什么属于「计算类」。
3. 写出 EM 的收敛速率由 $J_{M|O}J_C^{-1}$ 的最大特征值给出，并解释这个比值的含义。
4. 说明直接似然（direct likelihood）与 EM 的关系，以及在协变量缺失时为什么计算会变复杂。
5. 复述 Rubin (1976) 分类的历史意义：它把「缺失机制」从算法问题变成推断问题。
6. 解释「MAR 不是数据集的固有属性，而是某一次分析的假定」；说明贝叶斯与频率学对 MCAR/MAR/NMAR 定义的差别。
7. 说明 Robins and Gill (1997) 关于非单调缺失的论证：为什么一个共同的、可忽略的非单调机制往往只能是 MCAR 或 NMAR。
8. 写出条件预测分布 $f(Y^{m}\mid Y^{o})$，并证明 MAR 等价于「观测到与否不改变给定 $Y^{o}$ 时 $Y^{m}$ 的分布」。
9. 写出 IPW 均值方程 (2.6)、回归方程 (2.7) 与 AIPW 方程 (2.8)，并说明双重稳健的含义。
10. 说出完整记录分析与可用记录分析分别在什么条件下有效；解释 CD-MAR。
11. 复述边际均值填补、条件均值填补、LOCF 三种 ad hoc 方法的偏倚来源与精度问题。
12. 用 Isolde 试验的数字说明：完整记录分析得到 p=0.63，LOCF 得到 p=0.02，为什么不能据此二选一。
13. 列出 LOCF 的五条批评，并说明它对应的 NMAR 假定。
14. 解释为什么单一填补「即使估计量相合，精度估计仍是错的」。

## 先修检查

- **第 1 章**：MCAR/MAR/NMAR、可忽略性、观测数据似然、完整数据与完整病例的区别。若不熟，先回看第 1 讲 1.3 节。
- **回归与 t 检验**：会读两样本 t 检验的输出（均值、差值、置信区间、p 值）。
- **EM 的直观**：知道 E 步与 M 步交替；不要求会证明收敛性。
- **IPW 的直观**：知道「观测概率的倒数」加权；第 1 章 1.5.2 已给单调退出的权重公式。

本讲是历史与批评章，公式不多，但概念密度高。读的时候把「哪条主流、什么假定、什么后果」三件事分开记。

---

## 2.1 引言：三条主流

原书开篇说，缺失数据与实证研究一样古老；但统计学家对它的系统认识从 20 世纪 50 年代起才稳步发展。计算能力与软件的进步让许多方法变得可用，研究者反而面临「方法太多」的风险。本章的目的不是教一种方法，而是画一张地图：各条思路如何演进、彼此如何影响、哪些 ad hoc 做法应当被淘汰。

作者把思想分成三条主流（原书图 2.1 的时间线）：

| 主流 | 核心问题 | 代表方法 | 本书位置 |
|---|---|---|---|
| 计算类 | 缺失使数据非平衡，标准计算做不下去 | EM、直接似然、MI 的算法实现 | 第 3–6 章、第 11–14 章 |
| 推断类 | 缺失机制对推断意味着什么 | Rubin 分类、选择模型、模式混合 | 第 4–6 章、第 15–20 章 |
| 半参数类 | 少依赖分布假定，靠加权识别 | IPW、AIPW、双稳健 | 第 7–10 章 |

作者自己说，没有一种分类体系完全令人满意；这一划分凸显的是「研究者应对缺失数据的不同进路」。第 2.5 节转向批评：完整记录、均值填补、LOCF 这些 ad hoc 方法在什么条件下有偏，为什么不应再作为主分析。

**作者观点**：ad hoc 一词「并非在所有场合都含贬义」，但它确实表明方法主要是出于便利而非方法学原理提出的。本讲会区分「在特定假定下可以成立」与「在一般情形下没有依据」。

---

## 2.2 主流一：计算类

### 2.2.1 从缺失小区到 EM

早期统计分析依赖平衡设计。缺失让数据非平衡，标准方差分析做不下去。于是 20 世纪 30 年代的农业试验统计发展出一套做法：用合适的值把缺失小区填上，在填补后的数据集上做标准分析，迭代更新。Allan and Wishart (1930) 是第一例；Yates (1933)、Yates and Hale (1939)、Cornish (1940a,b) 推广到更复杂的设计；Nair (1940) 指出协方差分析可以达到同样目的；Healy and Westmacott (1956) 给出一般形式。算法三步：

1. 在当前参数值下估计缺失数据；
2. 用观测数据与缺失数据的当前估计，更新参数；
3. 反复迭代至收敛。

这正是 EM 的雏形。Orchard and Woodbury (1972) 阐述其普遍性；Dempster、Laird 和 Rubin (1977) 把它公理化并命名为 **EM 算法**（expectation-maximization）。第 (1) 步是 E 步，第 (2) 步是 M 步。他们还证明，在相当一般的条件下，每次迭代都使对数似然不减。

**为什么叫「计算类」**：EM 的动机是「让标准分析在非平衡数据上可算」，而不是回答「缺失机制如何影响推断」。它默认缺失机制可忽略（或至少不显式建模），把缺失值当作「待估的隐变量」。

### 2.2.2 EM 的性质与变体

在正则条件下，EM 线性收敛；收敛速率由

$$
\rho=\lambda_{\max}\left(J_{M|O}J_C^{-1}\right)
$$

给出（McLachlan and Krishnan 2008），其中 $J_{M|O}$ 是「给定观测数据时缺失数据的条件期望信息」，$J_C$ 是完整数据的期望信息。这个比值度量「缺失数据损失之后还保留多少信息」：若缺失不损失信息，比值为 0，收敛快；若缺失损失大量信息，比值接近 1，收敛慢。

M 步可能很难。于是有：

- **GEM**（generalized EM）：用一个只要能提高似然的步骤代替完整 M 步。
- **ECME**（expectation-conditional maximization）：用条件最大化步代替。
- **MCEM**（Monte Carlo EM）：E 步用模拟近似（Tanner and Wong 1987）。
- **SEM**（stochastic EM）：用 MCMC 代替迭代最大化，生成参数链，平稳分布的众数对应 MLE（Celeux and Diebolt 1985）。其基本形式只适用于很受限的情形；Wang and Robins (1998)、Nielsen (2000)、Robins and Wang (2000) 讨论其性质与局限。

EM 不直接给精度估计。Louis (1982) 给出一个巧妙办法：把缺失信息用全数据的量表达，从而在 EM 内计算观测信息矩阵；期望可用模拟估计。

### 2.2.3 直接似然

计算能力提升后，直接最大化观测数据似然变得可行。在可忽略性下，回归模型中结局缺失的单元对对数似然没有贡献，可以略去；纵向数据的信息只来自观测应答的边际分布，通常容易写出。

**协变量缺失则复杂得多**。设 $Y$ 对二元 $X$ 的线性回归，若 $X_i$ 缺失，要为 $X_i$ 指定边际模型 $\pi(X;\phi)$，单元 $i$ 的似然贡献为

$$
\int f(Y_i\mid X_i,\beta)\,f(X_i\mid\phi)\,dX_i
$$

（离散 $X$ 为求和）。连续协变量更麻烦，协变量个数增加时缺失模式迅速复杂。直接似然在结构方程模型与潜变量模型中广泛使用（Skrondal and Rabe-Hesketh 2004）；Mplus 的核心估计引擎就是 EM 实现的直接似然。

式 (2.1) 显示直接似然与 EM 的紧密联系：右端是似然关于缺失数据分布的期望。沿此思路，单元 $i$ 的观测数据得分等于全数据得分在「给定观测数据的缺失数据条件分布」下的期望：

$$
S_{\mathrm{obs}}(\theta;Y_i^{o})=\int S_{\mathrm{full}}(\theta;Y_i^{o},Y_i^{m})\,f(Y_i^{m}\mid Y_i^{o};\eta)\,dY_i^{m}.
\tag{2.2}
$$

只要能估计 $\eta$（通常借助以完全观测变量为条件、对部分观测变量建立的模型），并算出期望，就能解得分方程。实践中解析期望难处理，可以用模拟估计：抽 $Y_{1}^{m},\ldots,Y_{K}^{m}\sim f(Y^{m}\mid Y^{o};\eta)$，用

$$
\widehat S(\theta)=\frac{1}{K}\sum_{k=1}^{K}S_{\mathrm{full}}(\theta;Y_k^{m},Y^{o})
$$

近似 (2.2)，再数值求解。这就是平均得分法（Reilly and Pepe 1995），与第 2.4 节的 IPW 有密切联系。

**顺序颠倒就得到 MI**。先抽 $Y_k^{m}$，对每个 $k$ 解出 $\hat\theta_k$，再平均：

$$
\bar\theta=\frac{1}{K}\sum_{k=1}^{K}\hat\theta_k.
$$

这实质上是 Rubin 的多重填补（Rubin 1978, 1987）。MI 的吸引力在于：只需要 (i) 实质模型，(ii) 以观测数据为条件的填补模型；拟合每个填补数据集后用 Rubin 规则合并。Rubin 规则在很广的应用中「惊人地稳健」（作者语）。MI 最初用于抽样调查，现已推广到绝大多数定量研究领域；第 11–14 章展开。

---

## 2.3 主流二：推断类

### 2.3.1 Rubin 的分类

早期工作主要是算法性的，依赖可忽略性。缺失比例很大时对推断有什么后果？这个问题在 Rubin (1976) 之前被相对忽视。该文提出 MCAR/MAR/NMAR 分类，并说明它们对分析与推断的影响。第 1 章已给出定义；本节补充三点历史与解释。

**第一，分类的核心结论**：MAR 下分析可以不必显式建模缺失机制（可以「忽略」它）。这非常有用，但假定相当强。

**第二，MAR 不是数据集的固有属性，而是某一次特定分析的假定。** 同一个数据生成机制，对不同的分析（不同的 $Y^{o}$、不同的模型）可能属于不同类别。鲁宾是从贝叶斯视角定义这些概念的，以手头数据为条件；同一个机制可能产生分属 MCAR/MAR 与 NMAR 的数据集。频率学派则把类别看作缺失机制的属性，必须对机制能生成的所有数据集成立（Diggle and Kenward 1994）。这个差别在读不同章节时要留意。

**第三，MAR 无法用手头数据检验**，所以考察推断对偏离 MAR 的稳健性很重要。这直接通向第 5 部分。

**非单调缺失的尖锐问题**。Robins and Gill (1997) 指出：若面对非单调缺失，且只有一个共同的缺失机制，那么这个机制往往只能是 MCAR 或 NMAR 二者之一。直观地说，表 2.1 那种「变量 X、Y、Z 都有缺失」的模式里，若机制要可忽略，它不能依赖任何一个变量（因为它们都有缺失），于是只能是 MCAR；若依赖其中一个或多个，由于这些变量本身有缺失，机制就必须是 NMAR。除非——数据的不同子集各有不同的缺失模式，合起来才可忽略。例如模式 (1,2) 的机制依赖 $Y,Z$（MAR），模式 (3,4) 的机制依赖 $X$（MAR），但标示「属于哪个子集」的变量被隐藏了。

Robins and Gill 由此提出**随机化单调缺失**（randomized monotone missingness, RMM），它是 MAR 的子类，并论证这是唯一站得住脚的非单调、非 MCAR 的 MAR 机制。他们证明存在属于 MAR 却不属于 RMM 的机制，但要让计算机生成这样的数据，必须先知道一个随后被「隐藏」的变量——实质上等价于「不同部分适用不同 MAR 机制，而标示变量被隐藏」。调查数据发布时扣住识别风险变量，就可能出现这种情形。由于 MAR 而非 RMM 需要极苛刻的条件，他们认为「不能表示为 RMM 过程的天然缺失数据过程将是 NMAR」。非单调纵向数据的相关问题见 Vansteelandt、Rotnitzky 和 Robins (2007)。

### 2.3.2 MAR 与条件预测分布

**关键认识**：对缺失机制作假定，就隐含地对缺失数据的分布作了假定，即**条件预测分布** $f(Y^{m}\mid Y^{o})$。Carpenter and Kenward (2013, pp. 12–21) 有详细讨论。这里给一个示意。

两个变量 $Y_1,Y_2$，$Y_1$ 有缺失，$R$ 指示 $Y_1$ 是否观测。若

$$
\Pr(R_i=1\mid Y_{i1},Y_{i2})=\Pr(R_i=1\mid Y_{i2}),
$$

则 $Y_1$ 的缺失是 MAR。要看这对 $Y_1\mid Y_2$ 的分布意味着什么，注意

$$
f(Y_{i1}\mid Y_{i2},R_i=1)
=\frac{\Pr(R_i=1\mid Y_{i1},Y_{i2})\,f(Y_{i1}\mid Y_{i2})}{\Pr(R_i=1\mid Y_{i2})}
=f(Y_{i1}\mid Y_{i2}).
\tag{2.4}
$$

因此 MAR 下，无论是否观测到 $Y_{i1}$，$Y_{i1}\mid Y_{i2}$ 的分布都相同。若

$$
\Pr(Y_{i1}\mid Y_{i2})\neq\Pr(Y_{i1}\mid Y_{i2},R_i),
$$

则是 NMAR；$\Pr(Y_{i1}\mid Y_{i2},R_i=1)$ 与 $\Pr(Y_{i1}\mid Y_{i2},R_i=0)$ 的差异程度，体现 NMAR 选择机制的强度。

把 $Y_1,Y_2,R$ 替换为「部分观测变量组、完全观测变量组、相应应答示性变量」，结论仍然成立。**透过条件预测分布看 MAR，会发现它是分析部分观测数据的自然出发点**，即便从严格的选择机制角度未必精确成立。因此实际应用中，精细讨论 MAR 选择机制通常是次要的；更重要的是纳入适当的（相对）完全观测变量，因为它们改善「给定观测数据时缺失数据分布」的估计。

### 2.3.3 NMAR 与选择模型

MAR 的关键含义是：观测数据足以打破「某变量缺失的概率」与「该变量取值」之间的依赖。**选择偏倚**正源于这种依赖。若 MAR 不成立，要有效推断就不能忽略缺失机制。

Heckman (1976) 提出**选择模型**（selection model）校正这种依赖；模型有多种写法，但都以某种方式包含未观测数据与缺失概率的依赖。Heckman 用两阶段回归拟合，在计量经济学、社会科学、生命科学引发大量后续工作。纵向退出情形下，缺失成分用离散风险模型，称为 **Diggle–Kenward 模型**（Diggle and Kenward 1994; Diggle 2005）。NMAR 选择模型是第 4.2 节的主题。

**争议**：估计的参数与推断对不可检验假定十分敏感。Little (1986) 最早系统指出；Little and Rubin (2002, §15.4) 有讨论。这类模型结构特殊，在通常意义下**非正则**，渐近性质的收敛也非常规（Rotnitzky et al. 2000）。因此在生命科学中，选择模型通常不用于主分析，更常见的是作为敏感性分析的一部分。

作者给出一个方法论立场（**作者观点**）：与其追求单一的「经过校正的、因而有效」的推断，不如 (i) 明确陈述假定，(ii) 在这些假定下作有效推断，(iii) 考察与观测数据一致、并受实质设定约束的推断范围。

---

## 2.4 主流三：半参数类

### 2.4.1 从 Horvitz–Thompson 到 IPW

第三条主流是**逆概率加权**（IPW），第 3 部分的主题。它最早来自 Horvitz and Thompson (1952) 的抽样调查：用样本权重的倒数加权。用样本均值说明。设从总体抽 $\{Y_{i1}\}$，共同均值 $\theta$，解

$$
\sum_{i=1}^{N}(Y_{i1}-\theta)=0
\tag{2.5}
$$

得到相合估计，因为 (2.5) 的期望为零。

若部分 $Y_{i1}$ 缺失，$R_i$ 如 (2.3)，$\mathrm{E}[R_i]=\pi_i$。解

$$
\sum_{i=1}^{N}R_i(Y_{i1}-\theta)=0
$$

只在 MCAR 下相合；而解**逆概率加权方程**

$$
\sum_{i=1}^{N}\frac{R_i}{\pi_i}(Y_{i1}-\theta)=0
\tag{2.6}
$$

给出相合估计。证明只需先对 $R$ 取期望、再对 $Y$ 取期望：

$$
\mathrm{E}\left[\frac{R_i}{\pi_i}(Y_{i1}-\theta)\right]
=\mathrm{E}\left[\frac{\mathrm{E}[R_i\mid Y_{i1}]}{\pi_i}(Y_{i1}-\theta)\right]
=\mathrm{E}[Y_{i1}-\theta]=0.
$$

关键在 $\pi_i$ 只依赖观测数据（这里是常数）；若 $\pi_i$ 依赖 $Y_{i1}$ 本身，则 $\mathrm{E}[R_i\mid Y_{i1}]\neq\pi_i$，方程不再无偏。

### 2.4.2 回归与 AIPW

现在估计 $Y_{i2}$ 对 $Y_{i1}$ 的回归

$$
Y_{i2}=\beta Y_{i1}+e_i,\qquad e_i\overset{i.i.d.}{\sim}N(0,\sigma^2).
$$

设 $Y_{i1}$ 的缺失是 MAR、依赖 $Y_{i2}$，$\pi_i$ 可由 $R_i$ 对 $Y_{i2}$ 的 logistic 回归估计。解

$$
\sum_{i=1}^{N}\frac{R_i}{\pi_i}(Y_{i2}-\beta Y_{i1})Y_{i1}=0
\tag{2.7}
$$

给出 $\beta$ 的相合估计：先对 $R$、再对 $Y_{i2}\mid Y_{i1}$ 取期望，得零。实践中 $\pi_i$ 也要估计，但 MAR 下用 logistic 回归并不困难。

**缺点**：$Y_{i1}$ 缺失（但 $Y_{i2}$ 观测）的单元被完全略去。相对 MI，效率较低。Scharfstein、Rotnitzky 和 Robins (1999) 提出**增广**：在估计方程中加一项，期望为零且可由观测数据计算，得到 **AIPW**（augmented IPW）。在这个简单例子里，最有效的一项是

$$
\sum_{i=1}^{N}\left\{\frac{R_i}{\pi_i}\left[(Y_{i2}-\beta Y_{i1})Y_{i1}\right]
+\left(1-\frac{R_i}{\pi_i}\right)
\mathrm{E}_{Y_{i1}\mid Y_{i2}}\left[(Y_{i2}-\beta Y_{i1})Y_{i1}\right]\right\}=0.
\tag{2.8}
$$

也就是说，对 $Y_{i1}$ 缺失的记录，把估计方程在「给定观测数据时缺失数据的分布」上取期望，再加到 (2.7) 中。逐次取条件期望可证 (2.8) 期望为零；若 $Y_{i2}\mid Y_{i1}$ 的条件分布设定正确，还是有效率的。

### 2.4.3 双重稳健与效率

形如 (2.8) 的估计量有额外性质：只要

- $R_i$ 的模型正确（不论 $Y_{i2}\mid Y_{i1}$ 分布模型如何），或
- $Y_{i2}\mid Y_{i1}$ 的分布模型正确（不论 $R_i$ 模型如何），

就得到 $\beta$ 的相合估计。这称为**双重稳健性**（double robustness）。Vansteelandt、Carpenter 和 Kenward (2010) 有通俗介绍；一般理论见 Tsiatis (2006)。

AIPW 使逆概率方法在效率上可与 MI 等参数方法相提并论。两者都需要一个「给定观测数据时缺失数据」的模型；区别是 AIPW 借助观测概率模型，对其中一个模型的误设提供一定稳健性。

**实践限制**：Kang and Schafer (2007) 的讨论表明，双重稳健的收益在有限样本中未必实现。权重估计很差、个别权重很大时，稳健性收益有限。这推动权重稳定性研究（Tsiatis, Davidian and Cao 2011），仍是活跃领域。第 1 章图 1.3 已展示权重重尾的后果。

最后，所有填补方法都涉及「给定观测数据时缺失数据」的模型；AIPW 也说明如何让填补方法本身更稳健。Bang and Robins (2005) 讨论这一点，Daniel and Kenward (2012) 在 MI 框架下承接（亦见 Carpenter and Kenward 2013 第 12 章）。

### 交互演示：图 2.1

```html
<div class="viz" data-viz id="viz-02-timeline">
  <div class="viz-head">
    <p class="viz-title">图 2.1　三条主流的时间线</p>
    <p class="viz-sub">教学构造（按原书 2.1–2.4 节叙述与参考文献整理，不是原书图 2.1 的复制）。三行分别是计算类、推断类、半参数类；点表示年份，事件名称按年份列在下方读数栏，避免标签重叠。选择一条主流可高亮它的节点。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v02-stream">主流</label>
        <select id="v02-stream">
          <option value="all">全部</option>
          <option value="comp">计算类</option>
          <option value="inf">推断类</option>
          <option value="semi">半参数类</option>
        </select>
      </div>
    </div>
    <div id="v02-tl-fig"></div>
    <div class="viz-readout prose" id="v02-tl-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>计算类</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>推断类</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>半参数类</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v02-tl-fig");
    var sel = document.getElementById("v02-stream");
    var rd = document.getElementById("v02-tl-readout");
    if (!host || !window.MDM) return;

    var EV = [
      { y: 1926, s: "comp", t: "McKendrick：EM 雏形" },
      { y: 1930, s: "comp", t: "Allan–Wishart：缺失小区" },
      { y: 1956, s: "comp", t: "Healy–Westmacott：一般迭代" },
      { y: 1977, s: "comp", t: "Dempster et al.：EM" },
      { y: 1982, s: "comp", t: "Louis：观测信息" },
      { y: 1985, s: "comp", t: "Celeux–Diebolt：SEM" },
      { y: 1952, s: "semi", t: "Horvitz–Thompson" },
      { y: 1994, s: "semi", t: "Robins et al.：IPW/GEE" },
      { y: 1999, s: "semi", t: "Scharfstein et al.：AIPW" },
      { y: 2006, s: "semi", t: "Tsiatis：半参数理论" },
      { y: 1976, s: "inf", t: "Rubin：缺失机制分类" },
      { y: 1976, s: "inf", t: "Heckman：选择模型" },
      { y: 1987, s: "inf", t: "Rubin：MI 专著" },
      { y: 1988, s: "inf", t: "Wu–Carroll：随机效应选择" },
      { y: 1994, s: "inf", t: "Diggle–Kenward" },
      { y: 2010, s: "inf", t: "Vansteelandt et al.：教程" }
    ];
    var ROW = { comp: 2, inf: 1, semi: 0 };
    var COL = { comp: "var(--series-1)", inf: "var(--series-2)", semi: "var(--series-3)" };
    var NAME = { comp: "计算类", inf: "推断类", semi: "半参数类" };
    var DESC = {
      comp: "把缺失当作「待估的隐变量」，用 EM、直接似然、MI 的算法让标准分析可算；默认可忽略性，不回答「机制如何影响推断」。",
      inf: "Rubin (1976) 把缺失机制变成推断问题：MCAR / MAR / NMAR、可忽略性、选择模型、模式混合；核心是识别靠什么假定。",
      semi: "Horvitz–Thompson 的加权思想发展为 IPW、AIPW、双稳健；用观测概率模型换取对结局分布模型的较少依赖，代价是权重模型必须正确。"
    };

    function draw() {
      var pick = sel.value;
      var C = new MDM.Chart(host, {
        height: 310,
        margin: { top: 26, right: 24, bottom: 42, left: 76 },
        xDomain: [1920, 2016], yDomain: [-0.55, 2.55],
        xTickValues: [1920, 1940, 1960, 1980, 2000, 2015],
        yTickValues: [], xFormat: function (v) { return String(v); },
        yFormat: function () { return ""; }
      });
      C.setScales([1920, 2015], [0, 2]).axes();

      ["comp", "inf", "semi"].forEach(function (s) {
        var yy = ROW[s];
        C.line([[1920, yy], [2015, yy]], { color: "var(--line)", width: 1 });
        C.text(C.x(1920) - 10, C.y(yy), NAME[s], {
          anchor: "end", size: 12, weight: pick === s || pick === "all" ? 600 : 400,
          color: pick === s || pick === "all" ? COL[s] : "var(--ink-3)"
        });
      });

      EV.forEach(function (e) {
        var active = pick === "all" || pick === e.s;
        var yy = ROW[e.s];
        C.dots([[e.y, yy]], { color: active ? COL[e.s] : "var(--line-strong)", r: active ? 5.5 : 4 });
      });

      if (pick === "all") {
        rd.innerHTML = "<p><strong>三条主流并置。</strong>计算类解决「算得出」，推断类解决「凭什么识别」，半参数类解决「少依赖分布假定」。</p>" +
          "<p>选择一条主流可看它的节点。注意 1976 年是分水岭：Rubin 与 Heckman 的两篇论文同年，把缺失数据从计算问题推向推断与建模问题。</p>";
      } else {
        var evs = EV.filter(function (e) { return e.s === pick; })
          .map(function (e) { return e.y + " " + e.t; }).join("；");
        rd.innerHTML = "<p><strong>" + NAME[pick] + "：</strong>" + DESC[pick] + "</p>" +
          "<p><strong>节点：</strong>" + evs + "。</p>";
      }
    }

    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图时注意：时间线的位置只表示年份，不表示重要性；同一行的事件不一定有直接传承关系。1976 年的两个点分别属于推断类的两条不同路径（Rubin 的机制分类与 Heckman 的选择模型），它们后来在缺失数据文献中汇合。

---

## 2.5 对 ad hoc 方法的评析

### 2.5.1 先问两个问题

原书把评价标准拆成两个问题：

1. **所选方法能否对实质模型给出相合估计量？** 对简单的单变量边际量（均值、百分位数）容易；对回归系数、关联度量等多变量量，方法不仅要重构边际表现，还要重构变量间的依赖关系。
2. **能否给出恰当的精密度度量？** ad hoc 方法的共同点是构造一个「完整」数据集（行=单元，列=变量），让常规分析方法可以直接套用。但「能跑回归」不等于「所有方面都有效」。

构造完整数据集有两种方式：

- **缩减**：删去部分观测的单元——完整记录分析（complete records analysis）。
- **增广**：用填补值替代缺失——单一填补（single imputation）。

此外还有**缺失示性变量法**（missing indicator method）：为每个部分观测的分类变量加一个「缺失」类别。它既不是缩减也不是增广。问题在于：归入「缺失」类别的单元是其他类别的混合，混合比例取决于缺失机制；MCAR 下比例与总体一致，其他机制则不同。Greenland and Finkle (1995) 透彻评析并建议避免：这样构造的分类变量一般会造成偏倚，无论作为暴露还是调整协变量。唯一可用的特殊场合是临床试验的基线协变量缺失（White and Thompson 2005; Carpenter and Kenward 2008, §2.4）。

### 2.5.2 Isolde 试验

Isolde 试验（Burge et al. 2000）：751 例 COPD 患者随机接受 50 mg/天丙酸氟替卡松（FP）或安慰剂，随访 3 年，每 3 个月记录 FEV1（升），本章只用每 6 个月的测量。关注治疗随时间的应答，尤其是治疗×时间交互。

原书表 2.2：FP 组 45% 完成试验，安慰剂组 38%；完成者中许多人仍有间断缺失。为找退出预测变量，作者做退出概率对基线变量、随机化后急性加重率与 FEV1 变化率的 logistic 回归。表 2.3（剔除 p>0.06 的变量后）：

| 变量 | OR | 95% CI | p |
|---|---|---|---|
| 急性加重率（次/年） | 1.51 | (1.35, 1.69) | <0.001 |
| BMI（kg/m²） | 0.95 | (0.92, 0.99) | 0.025 |
| FEV1 斜率（ml/年） | 0.98 | (0.96, 0.99) | 0.003 |
| 年龄（岁） | 1.03 | (1.01, 1.06) | 0.011 |
| 性别（男 vs 女） | 1.51 | (0.99, 2.32) | 0.057 |

年龄、性别、BMI 的效应与其他研究一致。校正后，**治疗应答是退出的关键预测变量**；与试验者的讨论提示，较高急性加重率很可能直接触发退出。这是「缺失依赖基线后数据」的证据，完整记录分析不太可能有效。

### 2.5.3 完整记录分析与可用记录分析

商业软件的回归几乎都自动做完整记录分析（删除在模型变量上有缺失的单元）。MCAR 下它有效但可能低效。回归场合还有其他情形也有效，取决于缺失机制与模型；因果图的透彻讨论见 Daniel et al. (2012) 与 Carpenter and Kenward (2013, §1.6)。

纵向临床试验中，若机制不是 MCAR，完整记录分析通常无效。一个例外：以观测到的基线协变量（含治疗组）为条件，缺失与任何结局（无论是否观测）都不相关，并且分析以这些协变量为条件。这称为**依赖协变量的 MAR**（covariate-dependent MAR, CD-MAR; Bell et al. 2013）。许多设定下不太合理，但确有例外。从表 2.3 看，Isolde 不太可能属于这种情形，因为缺失强烈依赖基线后数据。

**关键数字**：估计 3 年时治疗效应，完整记录分析的 t 检验（原书表 2.4）：

| 组 | n | 均值 FEV1 (L) | s.d. |
|---|---|---|---|
| FP | 168 | 1.33 | 0.46 |
| 安慰剂 | 141 | 1.30 | 0.49 |

$t=0.48$，307 df，$p=0.63$；差值 95% CI $(-0.08,0.13)$。表面上看没有治疗效应。但 705 例随机化患者中只有 309 例（44%）完成并被纳入。若全数据集可得，结论完全可能不同。

**完整记录 vs 可用记录**：设试验已到随访终点，要估计随访中点处的治疗效应。完整记录分析只纳入最终完成者；可用记录分析（all observed data analysis）纳入中点时尚未退出的所有人。若机制是 MCAR 或 CD-MAR，两者都合理；此时可用记录分析更可取，因为纳入更多人、更精确。若机制不是 MCAR 也不是 CD-MAR，两者都不合理。只有「早期 MCAR/CD-MAR、后期不满足」时，可用记录分析才合理而完整记录分析不合理——这在实践中很罕见，Isolde 也不是。

### 2.5.4 边际均值填补与条件均值填补

**边际均值填补**用该变量观测值的平均数填所有缺失。问题：

1. 忽略其他变量，削弱并扭曲真实关联；
2. 与所有单一填补一样，把填补值当真实观测分析，精度被高估——数据是「编造」的，而且缺失值几乎绝不会恰好等于边际均值。

特殊场合（如抽样调查的某些估计量）有专门的方差估计量，但那是例外。

**Isolde 数字**：安慰剂组 375 例，随机化后 6 个月 FEV1 有 87 例缺失；其余 288 例均值 1.36 L。边际均值填补把 87 个缺失都设为 1.36。

**条件均值填补**（Buck 方法; Buck 1960）：设完全观测的 $x$ 与缺失的 $y$ 线性相关，用观测对 $(x_i,y_i)$ 拟合

$$
\mathrm{E}(Y_i)=\alpha+\beta x_i,
\tag{2.9}
$$

得 $(\hat\alpha,\hat\beta)$，对缺失的 $y_i$ 填补 $\hat y_i=\hat\alpha+\hat\beta x_i$。Isolde 安慰剂组 288 例拟合得

$$
\widehat{\mathrm{E}}(Y_i)=0.024+0.947\,x_i.
\tag{2.10}
$$

基线 0.645 L 的患者，6 个月填补值 $0.024+0.947\times0.645=0.635$ L。条件填补远比边际填补合理。但**填补值的变异远小于观测数据**；把它们当观测数据分析，标准误与 p 值会被低估。

Buck (1960) 证明：在各回归均为线性（如多元正态）时，MCAR 下该方法在估计意义上有效；Little and Rubin (2002) 指出某些 MAR 机制下也能给出相合估计。但除非专门调整方差，精度问题仍在。


### 交互演示：图 2.3

```html
<div class="viz" data-viz id="viz-02-meanimp">
  <div class="viz-head">
    <p class="viz-title">图 2.3　边际均值填补与条件均值填补：散点上的差别</p>
    <p class="viz-sub">教学构造，n=300，30% MCAR。观测点与填补点用不同颜色；灰色虚线是观测数据的回归线。切换填补方法、拖动残差 σ，看标准差、相关与斜率如何被改变。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v02-imp">填补方法</label>
        <select id="v02-imp">
          <option value="obs">不填补（仅观测）</option>
          <option value="mar">边际均值填补</option>
          <option value="cond">条件均值填补</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v02-sigma">残差 σ <output id="v02-sigma-out">0.30</output></label>
        <input type="range" id="v02-sigma" min="0.15" max="0.60" step="0.05" value="0.30">
      </div>
    </div>
    <div id="v02-imp-fig"></div>
    <div class="viz-readout prose" id="v02-imp-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>观测</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>填补</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>观测拟合线</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v02-imp-fig");
    var sel = document.getElementById("v02-imp");
    var sl = document.getElementById("v02-sigma");
    var out = document.getElementById("v02-sigma-out");
    var rd = document.getElementById("v02-imp-readout");
    if (!host || !window.MDM) return;

    function mulberry32(a) {
      return function () {
        a |= 0; a = a + 0x6D2B79F5 | 0;
        var t = Math.imul(a ^ a >>> 15, 1 | a);
        t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t;
        return ((t ^ t >>> 14) >>> 0) / 4294967296;
      };
    }
    function rnorm(rng) {
      var u = rng() || 1e-12, v = rng();
      return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
    }

    function draw() {
      var method = sel.value, sigma = parseFloat(sl.value);
      out.textContent = sigma.toFixed(2);
      var rng = mulberry32(20261119), n = 300;
      var xs = [], ys = [], mis = [], i;
      for (i = 0; i < n; i++) {
        var x = 1.3 + 0.45 * rnorm(rng);
        var y = 0.024 + 0.947 * x + sigma * rnorm(rng);
        xs.push(x); ys.push(y); mis.push(rng() < 0.30);
      }
      var oi = [];
      for (i = 0; i < n; i++) if (!mis[i]) oi.push(i);
      var mx = 0, my = 0;
      oi.forEach(function (k) { mx += xs[k]; my += ys[k]; });
      mx /= oi.length; my /= oi.length;
      var sxx = 0, sxy = 0;
      oi.forEach(function (k) { sxx += (xs[k] - mx) * (xs[k] - mx); sxy += (xs[k] - mx) * (ys[k] - my); });
      var b = sxy / sxx, a = my - b * mx;

      var filled = [];
      for (i = 0; i < n; i++) {
        if (!mis[i]) filled.push(ys[i]);
        else if (method === "mar") filled.push(my);
        else filled.push(a + b * xs[i]);
      }
      var use = method === "obs" ? oi.map(function (k) { return ys[k]; }) : filled;
      var ux = method === "obs" ? oi.map(function (k) { return xs[k]; }) : xs;
      var m2 = use.reduce(function (s, v) { return s + v; }, 0) / use.length;
      var sd = Math.sqrt(use.reduce(function (s, v) { return s + (v - m2) * (v - m2); }, 0) / (use.length - 1));
      var uxm = ux.reduce(function (s, v) { return s + v; }, 0) / ux.length;
      var uym = use.reduce(function (s, v) { return s + v; }, 0) / use.length;
      var cxx = 0, cyy = 0, cxy = 0;
      for (i = 0; i < use.length; i++) {
        cxx += (ux[i] - uxm) * (ux[i] - uxm);
        cyy += (use[i] - uym) * (use[i] - uym);
        cxy += (ux[i] - uxm) * (use[i] - uym);
      }
      var cor = cxy / Math.sqrt(cxx * cyy);
      var slope = cxy / cxx;

      var C = new MDM.Chart(host, {
        height: 360,
        margin: { top: 22, right: 24, bottom: 46, left: 58 },
        xDomain: [0.2, 2.5], yDomain: [0.2, 2.6],
        xTickValues: [0.5, 1.0, 1.5, 2.0, 2.5],
        yTickValues: [0.5, 1.0, 1.5, 2.0, 2.5],
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); },
        xLabel: "基线 FEV1（L）", yLabel: "6 个月 FEV1（L）"
      });
      C.setScales([0.2, 2.5], [0.2, 2.6]).axes();
      C.line([[0.3, a + b * 0.3], [2.4, a + b * 2.4]], { color: "var(--ink-3)", width: 1.5, dash: "5 4" });
      if (method === "mar") C.hline(my, { color: "var(--series-2)", dash: "5 4" });

      function inView(x, y) { return x >= 0.2 && x <= 2.5 && y >= 0.2 && y <= 2.6; }
      oi.forEach(function (k) {
        if (inView(xs[k], ys[k])) C.dots([[xs[k], ys[k]]], { color: "var(--series-1)", r: 3.2 });
      });
      if (method !== "obs") {
        for (i = 0; i < n; i++) {
          if (mis[i] && inView(xs[i], filled[i])) C.dots([[xs[i], filled[i]]], { color: "var(--series-2)", r: 3.2 });
        }
      }

      rd.innerHTML = "<p><strong>" + (method === "obs" ? "仅观测数据" : method === "mar" ? "边际均值填补" : "条件均值填补") +
        "</strong>（缺失 " + (n - oi.length) + " / " + n + "）：sd=" + sd.toFixed(3) +
        "，cor=" + cor.toFixed(3) + "，斜率=" + slope.toFixed(3) + "。</p>" +
        (method === "obs"
          ? "<p>灰色虚线是观测数据的回归线；这是后面两种填补的参照。</p>"
          : method === "mar"
            ? "<p>所有填补点落在同一条水平线上（橙色虚线），与 $x$ 无关：关联被削弱，斜率与相关都下降。</p>"
            : "<p>填补点落在回归线上，斜率保住了，但填补点没有残差：sd 仍被压低，相关甚至可能被抬高。</p>");
    }

    sel.addEventListener("change", draw);
    sl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 2.3 的数字与 R 复算第 2 部分同源（同一 DGP 的不同实现，浏览器与 R 的随机数不同，数值不必逐一相同）。要点：边际填补把点压成一条水平线，条件填补把点压到回归线上；两者都在「制造数据」，只是扭曲的方式不同。

### 2.5.5 末次观测结转（LOCF）

**LOCF**：用同一单元该测量最后一次观测值填补其后所有缺失。它给出无缺失数据集，原本为完整数据准备的分析可直接使用。「缺失单元的应答等于其最后一次观测应答」称为 **LOCF 假定**。

Isolde 示例（原书表 2.5）：4 位患者，第一位完成，后三位退出后用 LOCF 填补（填补值斜体）。实际分析中，除 134 例在首次随访前就退出者外，其余退出后的缺失用最后一次观测填补。原书图 2.4 按治疗组给出各次随访 FEV1 均值：实线用每次访视的全部可用数据，虚线用 LOCF。FP 组 LOCF 均值与原来相近，安慰剂组明显偏低；最后一次访视例外，LOCF 给出 FP 组更高均值。

**结果反转**：基于 LOCF 的 t 检验（原书表 2.6）：

| 组 | n | 均值 FEV1 (L) | s.d. |
|---|---|---|---|
| FP | 316 | 1.35 | 0.47 |
| 安慰剂 | 301 | 1.26 | 0.48 |

$t=2.28$，615 df，$p=0.02$；差值 95% CI $(0.01,0.16)$。与表 2.4 相反，治疗效应在 5% 水平显著。

**这引出的问题**：LOCF 在哪些机制下合理？这些机制在本例中站得住脚吗？在得出「治疗效应存在」之前必须回答。

### 2.5.6 对 LOCF 的五条批评

LOCF 曾广泛用于临床试验退出，甚至推广到基线观测结转（BOCF）。如今渐失青睐，批评可归纳为五条：

1. **单一填补，不考虑填补过程**。后续分析把填补应答与真实观测同等对待；用一个单一值估计一个分布，精度必然向下偏。
2. **估计量未必代表有意义的治疗对比**。可以证明 LOCF 在 MCAR 与 MAR 下都会使「治疗中」（on-treatment）估计量有偏（Molenberghs et al. 2004）。只有在极特殊、限制性强且不现实的假定下，LOCF 分析才对应有效的 ITT 估计。Kenward and Molenberghs (2009) 证明这些假定蕴含一种特殊的 NMAR 机制：最后一次观测与作为分析目标的缺失观测（通常是最后一次）之间可交换。等价地，假定退出患者围绕边际（治疗组）均值的分布不变，且每位退出者在最后一次观测前病情已稳定、其应答分布在剩余研究期内完全不变。Isolde 没有这类行为的证据。
3. **「保守估计」不成立**。偏倚方向取决于未知的真实治疗效应、缺失机制，以及估计量瞄准的目标（on-treatment 还是 ITT）；一般不可能总是保守（Molenberghs and Thijs 2004）。
4. **即使完整记录分析合理，LOCF 仍可能有偏**（Molenberghs and Thijs 2004）。若研究者或监管方对缺失与观测应答的关系有强先验，正确做法是敏感性分析，而不是 LOCF。
5. **「保持 5% Ⅰ 类错误」不足以证成**。在有限意义下（两组应答与退出分布完全相同）确实如此，但问题在备择假设：存在许多治疗效应与退出模式，使 LOCF 检验的效能等于检验水平。仅维持检验水平并不够——否则掷一枚 20 面骰子也能构造标称 5% 的检验。LOCF 在备择下严重失效，无法检出很广范围的真实治疗效应（Carpenter et al. 2004）。

**作者的核心建议**：若真想在退出后「结转」信息，应当结转**分布**，而不是结转观测值。这并不难，且能在远为一般的情形下给出有效推断；第 19 章会给示例。

**LOCF 的实质**：它不过是对每位患者最后一次观测值的分析（last observation analysis, LOA）。若真正感兴趣的是 LOA，按定义应分析最后一次观测，但「该事件发生的时间」也必然相关，而这类分析几乎从不考虑。估计试验结束时的治疗效应时，LOA 无用，因为它很可能反映误导性的暂时效应。LOCF 绝不是第 5 部分意义上的敏感性分析。Pocock (1996) 重申 Heyting et al. (1992) 的看法：「这一做法究竟是否回答了一个科学上有意义的问题，实在令人怀疑。」

### 交互演示：图 2.2

```html
<div class="viz" data-viz id="viz-02-isolde">
  <div class="viz-head">
    <p class="viz-title">图 2.2　Isolde 试验：完整记录分析与 LOCF 的相反结论</p>
    <p class="viz-sub">原书数值（表 2.4 与表 2.6，印刷页 35 与 40）。选择一种分析，比较两组的 3 年 FEV1 均值、差值与 p 值；数据不是本教程模拟，直接转录自原书。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v02-method">分析</label>
        <select id="v02-method">
          <option value="cr">完整记录（表 2.4）</option>
          <option value="locf">LOCF（表 2.6）</option>
        </select>
      </div>
    </div>
    <div id="v02-isolde-fig"></div>
    <div class="viz-readout prose" id="v02-isolde-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>FP</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>安慰剂</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v02-isolde-fig");
    var sel = document.getElementById("v02-method");
    var rd = document.getElementById("v02-isolde-readout");
    if (!host || !window.MDM) return;

    var DATA = {
      cr:   { fp: 1.33, pbo: 1.30, nfp: 168, npbo: 141, sd1: 0.46, sd0: 0.49, t: 0.48, df: 307, p: 0.63, lo: -0.08, hi: 0.13 },
      locf: { fp: 1.35, pbo: 1.26, nfp: 316, npbo: 301, sd1: 0.47, sd0: 0.48, t: 2.28, df: 615, p: 0.02, lo: 0.01, hi: 0.16 }
    };

    function draw() {
      var key = sel.value, d = DATA[key];
      var C = new MDM.Chart(host, {
        height: 320,
        margin: { top: 26, right: 24, bottom: 50, left: 56 },
        xDomain: [0, 2], yDomain: [1.0, 1.55],
        xTickValues: [], yTickValues: [1.0, 1.1, 1.2, 1.3, 1.4, 1.5],
        xFormat: function () { return ""; },
        yFormat: function (v) { return v.toFixed(1); }
      });
      C.setScales([0, 1], [1.0, 1.55]).axes();

      var bars = [
        { x: 0.18, v: d.fp, c: "var(--series-1)", lab: "FP", n: d.nfp },
        { x: 1.02, v: d.pbo, c: "var(--series-2)", lab: "安慰剂", n: d.npbo }
      ];
      bars.forEach(function (b) {
        C.rect(b.x, 1.0, 0.8, b.v - 1.0, { color: b.c, opacity: 0.86, radius: 3 });
        C.text(C.x(b.x + 0.4), C.y(b.v) - 9, b.v.toFixed(2), { anchor: "middle", size: 12, weight: 600, color: b.c });
        C.text(C.x(b.x + 0.4), C.y(1.0) + 18, b.lab + "（n=" + b.n + "）", { anchor: "middle", size: 11 });
      });
      C.text(C.x(1.0), C.y(1.0) + 36, key === "cr" ? "完整记录分析" : "LOCF 填补后的分析", {
        anchor: "middle", size: 11, color: "var(--ink-3)"
      });

      var diff = d.fp - d.pbo;
      rd.innerHTML = "<p><strong>" + (key === "cr" ? "完整记录" : "LOCF") + "：</strong>FP " +
        d.fp.toFixed(2) + "（s.d. " + d.sd1.toFixed(2) + "，n=" + d.nfp + "）；安慰剂 " +
        d.pbo.toFixed(2) + "（s.d. " + d.sd0.toFixed(2) + "，n=" + d.npbo + "）；差值 " +
        diff.toFixed(2) + " L，95% CI (" + d.lo.toFixed(2) + ", " + d.hi.toFixed(2) + ")，t=" +
        d.t.toFixed(2) + "，" + d.df + " df，p=" + d.p.toFixed(2) + "。</p>" +
        (key === "cr"
          ? "<p>完整记录分析只纳入 309/705（44%）完成者；表面无治疗效应。但表 2.3 显示退出依赖治疗应答，完成者是有偏样本。</p>"
          : "<p>LOCF 把退出后的缺失填为最后一次观测；安慰剂组退出更多、最后一次观测更低，于是两组差距被拉大。p=0.02 不能直接当成治疗有效的证据。</p>");
    }

    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 2.2 只转录原书表 2.4 与表 2.6 的汇总数字，不复制散点或原图。注意两张表的 n 不同：完整记录 168+141=309；LOCF 316+301=617（134 例无基线后读数被排除）。p 值的反差正是「同一数据、两种 ad hoc 处理、相反结论」的典型。

---

## 2.6 讨论：为什么单一填补不够

原书第 2.6 节把 ad hoc 方法概括为「正日益带有历史意味」：它们反映早期计算条件下的简化方法；除完整记录分析外，其余都基于各种形式的单一填补。热卡（hot deck）等匹配填补也属此类。几乎所有单一填补都有两个局限：

1. **表现不可靠**：难以区分「确实起作用」与「被证明误导」的情形；为了满意结果往往还要 ad hoc 调整；给不出简单而有效的精度估计量。
2. **大多要求 MCAR**，有些要求更强。

优点（与完整病例分析共有）是能使用完整数据软件。但若不作恰当调整，即使估计量相合，精度估计仍是错的。

**本书余下的立场**（作者观点）：方法学进展与计算能力已基本消除使用权宜方法的理由；挑战在于为手头分析识别恰当的方法学。三条主流仍在发展并彼此借鉴。

---

## 教学补充：把 IPW 与均值填补算到底

### 补充 A：IPW 方程为什么无偏

设 $R\perp Y\mid X$（MAR），$\pi(X)=\Pr(R=1\mid X)$。对任意函数 $h(Y,X)$，

$$
\mathrm{E}\left[\frac{R\,h(Y,X)}{\pi(X)}\right]
=\mathrm{E}\left[\mathrm{E}\left(\frac{R}{\pi(X)}\mid Y,X\right)h(Y,X)\right]
=\mathrm{E}\left[\frac{\pi(X)}{\pi(X)}h(Y,X)\right]
=\mathrm{E}[h(Y,X)].
$$

取 $h(Y,X)=Y-\theta$ 得 (2.6) 的无偏性；取 $h(Y,X)=(Y_2-\beta Y_1)Y_1$ 得 (2.7)。注意条件必须是「给定 $X$ 后 $R$ 与 $Y$ 独立」；若 $\pi$ 还依赖 $Y$ 的未观测部分，则 $\mathrm{E}[R\mid Y,X]\neq\pi(X)$，恒等式断裂。这就是第 1 章 MNAR 下 IPW 有偏的代数原因。

### 补充 B：边际均值填补的方差压缩

Isolde 安慰剂组：$n=375$，缺失 $m=87$，观测 $n_1=288$。若把 87 个缺失都填为观测均值 $\bar y=1.36$，则填补后数据的样本方差近似

$$
s_{\text{filled}}^2\approx\frac{(n_1-1)s_{\text{obs}}^2}{n-1}.
$$

方差比约 $(288-1)/(375-1)=287/374=0.767$，标准差比 $\sqrt{0.767}=0.876$。也就是说，仅因「把缺失钉在均值上」，标准差就被压低约 12%。真实数据中缺失值不会都等于均值，这个压低是人为的。条件均值填补稍好（填补值随 $x$ 变化），但残差仍被抹平：R 复算中填补点上的残差 sd 精确为 0。

### 补充 C：条件均值填补会「夸大」相关

R 复算第 2 部分：全数据 $x,y$ 的相关系数 0.833，边际均值填补后降到 0.655（关联被削弱），条件均值填补后升到 0.876（关联被夸大）。原因：条件填补值精确落在回归线上，没有残差；填补点「太完美」，把相关性推高。这提醒：**条件均值填补既压低方差，又扭曲关联**；它不是一个「无害的近似」。

### 补充 D：LOCF 对应的 NMAR 假定

Kenward and Molenberghs (2009) 的刻画可以这样理解。设个体 $i$ 在 $D_i$ 后退出，最后一次观测为 $Y_{i,D_i}$，目标为 $Y_{i,T}$（$T$ 为研究终点）。LOCF 假定 $Y_{i,T}=Y_{i,D_i}$。这不是「缺失值等于最后一次观测」这么简单；它等价于：给定退出前的观测史，$Y_{i,T}$ 的分布与 $Y_{i,D_i}$ 的分布相同（可交换），且退出后不再变化。这是一个非常强的 NMAR 假定，且方向反直觉：患者通常在病情变化时才退出，而不是在稳定后退出。

---

## 案例：Isolde 试验的两种分析

> 本案例的数字来自原书表 2.2–2.6（印刷页 34–40），不是教学模拟；原书未附受试者级数据，教程无法重跑原始分析，只做汇总层面的解读。

**背景**：751 例 COPD 患者，FP vs 安慰剂，3 年随访，每 6 个月 FEV1。退出预测：急性加重率 OR 1.51、BMI OR 0.95、FEV1 斜率 OR 0.98、年龄 OR 1.03、男性 OR 1.51（p=0.057）。退出与治疗应答相关。

**完整记录分析**：168+141=309 例完成者（44%）。FP 1.33 vs 安慰剂 1.30，差 0.03 L，95% CI (−0.08,0.13)，p=0.63。结论：无治疗效应。

**LOCF**：316+301=617 例（134 例无基线后读数被排除）。FP 1.35 vs 安慰剂 1.26，差 0.09 L，95% CI (0.01,0.16)，p=0.02。结论：治疗有效。

**为什么不能二选一**：

- 完整记录分析在 MAR 下无效：完成者是有偏样本（表 2.3 已证明退出依赖应答）。
- LOCF 在 MCAR 与 MAR 下都使 on-treatment 估计有偏；它对应的 NMAR 假定（退出后病情稳定、最后一次观测可代表终点）在 Isolde 中不可信。
- 两个 p 值都不是「数据本身」的属性，而是「数据 + 处理方式 + 假定」的产物。

**正确方向**：用似然/混合模型或 MI 在 MAR 下做主要分析，再用第 5 部分的敏感性分析考察偏离 MAR 的后果。原书第 19 章会给 MI 框架下的示例。

**原书内部数字不一致**（见「原书问题记录」）：正文说 751 例随机化，后文说 705 例随机化；6 个月安慰剂组缺失 87 例（375−288），图 2.3 标题却说 88 例。教程按正文表格使用 87/288；引用时注明两处差异。

---

## R 复算

脚本 `code/chapter-02.R`，R 4.6.0，使用 base R 与 `nlme`（已装）。所有模拟为教学构造。以下为实际运行输出（`Rscript code/chapter-02.R`，exit 0）：

```text
== 1. 模拟试验：完整记录、LOCF 与混合模型 ==
完成试验（D=7）比例：FP 42.0%，安慰剂 41.0%
真实（全数据）3 年时差异: +0.0641 L
完整记录：FP n=252, mean=1.731；安慰剂 n=246, mean=1.774；差异=-0.0428，95% CI (-0.119, 0.034)，p=0.273
LOCF：FP mean=1.404；安慰剂 mean=1.333；差异=+0.0715，95% CI (0.007, 0.135)，p=0.029
随机效应模型（3 年时治疗效应）：+0.0559，SE=0.0325，95% CI (-0.008, 0.120)
各方法相对真值的偏差：完整记录 -0.1069，LOCF +0.0074，混合模型 -0.0082

== 2. 边际均值填补 vs 条件均值填补 ==
全数据：sd=0.531, cor(x,y)=0.833, 斜率=0.974
边际均值填补：sd=0.432, cor(x,y)=0.655, 斜率=0.623
条件均值填补：sd=0.510, cor(x,y)=0.876, 斜率=0.983
条件均值填补点上残差 sd：0.0000（观测数据约 0.294；填补点上残差被完全抹平）

== 3. EM 算法：二元正态、Y2 缺失 ==
迭代  1：mu=(1.0333, 1.4902), sigma2=(0.8394, 2.2419), rho=0.5905
迭代  2：mu=(1.0333, 1.8984), sigma2=(0.8394, 1.7637), rho=0.8064
迭代  5：mu=(1.0333, 2.0518), sigma2=(0.8394, 1.4349), rho=0.9322
迭代 10：mu=(1.0333, 2.0553), sigma2=(0.8394, 1.4241), rho=0.9357
迭代 20：mu=(1.0333, 2.0553), sigma2=(0.8394, 1.4240), rho=0.9357
迭代 50：mu=(1.0333, 2.0553), sigma2=(0.8394, 1.4240), rho=0.9357
完整数据真值：mu=(1.0333, 2.0524), sigma2=(0.8411, 1.4657), rho=0.9264
完整病例估计：mu2=2.0871, sigma22=1.4977, rho=0.9388
```

### 结果解读

**第 1 部分：LOCF 模拟。** 真实治疗差异 0.0641 L（教学构造，不是 Isolde 的真实效应）。完整记录分析得到 −0.0428（p=0.273），把效应完全抹掉；LOCF 得到 +0.0715（p=0.029），把效应放大到「显著」。随机效应模型得到 +0.0559，接近真值。偏倚列显示：完整记录 −0.107、LOCF +0.007、混合模型 −0.008。这里 LOCF 的偏倚看似小，是因为真值本身约 0.064，而 LOCF 的 0.0715 恰好接近；换个真值或退出模式，LOCF 可能严重偏。关键不是「LOCF 总是高估」，而是**它的偏倚方向由未知的真实效应、缺失机制与估计目标共同决定**，这正是原书第 3 条批评的意思。

**第 2 部分：均值填补。** 边际均值填补把 sd 从 0.531 压到 0.432，把斜率从 0.974 压到 0.623，把相关从 0.833 压到 0.655：关联被系统性削弱。条件均值填补保住了斜率（0.983），但 sd 仍降到 0.510，相关反而升到 0.876；填补点上的残差 sd 为 0。两个方法都以不同方式扭曲分布：一个抹平关联，一个抹平残差。

**第 3 部分：EM。** 从粗糙初值 $(\mu_1,\mu_2)=(0,0)$、$S=I$ 出发，1 次迭代后 $\mu_2$ 从 0 跳到 1.49，2 次到 1.90，5 次到 2.05，之后基本收敛。50 次迭代的 $\hat\mu_2=2.0553$、$\hat\sigma_{22}=1.4240$、$\hat\rho=0.9357$，与完整数据真值 $(2.0524, 1.4657, 0.9264)$ 接近；完整病例估计 $\hat\mu_2=2.0871$ 偏得更远。这个例子说明 EM 如何「用观测数据的条件期望」把缺失信息补回来，也说明为什么早期文献把它视为计算工具。

**代码说明**：第 1 部分是教学模拟，不是 Isolde 数据；第 2、3 部分的数字也不能与 Isolde 的表 2.4/2.6 直接比较。`nlme` 已安装；若换机器没有 `nlme`，混合模型部分会失败，其余部分仍可跑。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 2.1　三条主流</div>
<p>把下列工作归入计算类、推断类或半参数类，并说明理由：(a) Dempster–Laird–Rubin (1977) 的 EM；(b) Rubin (1976) 的 MCAR/MAR/NMAR 分类；(c) Horvitz–Thompson (1952) 加权；(d) Heckman (1976) 选择模型；(e) Scharfstein–Rotnitzky–Robins (1999) AIPW。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 计算类：让非平衡数据的似然可算。(b) 推断类：回答「机制对识别意味着什么」。(c) 半参数类：用已知抽样权重做加权估计。(d) 推断类：为 NMAR 建选择模型。(e) 半参数类：增广 IPW，双重稳健。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.2　EM 三步</div>
<p>写出 EM 的三步，并说明「每次迭代对数似然不减」为什么不等于「收敛到全局最大」。</p>
<details><summary>展开答案</summary>
<div>
<p>三步：在当前参数下估计缺失数据（E 步）；用观测数据与缺失估计更新参数（M 步）；迭代至收敛。单调性只保证似然不下降，可能停在局部极大或鞍点；EM 对初值敏感，多峰似然需要多起点或其它诊断。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.3　收敛速率</div>
<p>EM 的收敛速率 $\rho=\lambda_{\max}(J_{M|O}J_C^{-1})$。若缺失比例很小，$\rho$ 接近 0 还是 1？若缺失很多，$\rho$ 接近哪端？解释。</p>
<details><summary>展开答案</summary>
<div>
<p>缺失很少时，$J_{M|O}$（缺失部分的条件信息）相对 $J_C$ 很小，$\rho$ 接近 0，收敛快。缺失很多时，缺失部分携带的信息占比大，$\rho$ 接近 1，收敛慢。$\rho$ 度量「缺失损失后保留的信息比例」的补。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.4　直接似然与协变量缺失</div>
<p>线性回归 $Y\mid X\sim N(\beta_0+\beta_1X,\sigma^2)$，$X$ 二元且部分缺失。写出单元 $i$ 的观测数据似然贡献（分 $X$ 观测与缺失两种情形），并说明为什么连续协变量会更复杂。</p>
<details><summary>展开答案</summary>
<div>
<p>$X$ 观测：$f(Y_i\mid X_i;\beta,\sigma^2)$。$X$ 缺失：$\sum_{x=0}^{1}f(Y_i\mid X_i=x;\beta,\sigma^2)\pi(x;\phi)$，其中 $\pi$ 是 $X$ 的边际模型。连续 $X$ 需对 $f(Y_i\mid x;\beta,\sigma^2)\pi(x;\phi)$ 积分，协变量个数增加时缺失模式组合爆炸，积分维度与模式数迅速增大。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.5　MAR 是分析的属性</div>
<p>「这份数据的缺失机制是 MAR」这句话为什么不严谨？用第 2.3.1 节的贝叶斯/频率学差别说明。</p>
<details><summary>展开答案</summary>
<div>
<p>MAR 是「给定本次分析所定义的 $Y^{o}$ 后，$R$ 与 $Y^{m}$ 条件独立」。换一个分析（不同的 $Y^{o}$、不同的模型），同一个数据生成机制可能属于不同类别。贝叶斯定义以手头观测数据为条件，类别专属于该数据集；频率学定义把类别看作机制的属性，要求对机制能生成的所有数据集成立。所以说「这份数据是 MAR」省略了「对哪个分析、在哪个范式下」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.6　非单调缺失</div>
<p>三个变量 X、Y、Z 都有缺失，且只有一个共同的缺失机制。若机制可忽略，为什么它往往只能是 MCAR 或 NMAR？RMM 是什么？</p>
<details><summary>展开答案</summary>
<div>
<p>可忽略要求机制不依赖任何未观测变量。若 X、Y、Z 都可能有缺失，机制不能依赖其中任何一个（否则依赖了某个变量的未观测部分），于是只能是 MCAR；若依赖一个或多个，就必然是 NMAR。例外是不同数据子集各有不同的 MAR 机制，但标示子集的变量被隐藏。RMM（随机化单调缺失）是 Robins–Gill 提出的 MAR 子类，是唯一「站得住脚」的非单调、非 MCAR 的 MAR 机制；MAR 而非 RMM 需要极苛刻的隐藏变量结构。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.7　条件预测分布</div>
<p>设 $Y_1$ 有缺失，$R$ 指示 $Y_1$ 是否观测。证明：若 $\Pr(R=1\mid Y_1,Y_2)=\Pr(R=1\mid Y_2)$，则 $f(Y_1\mid Y_2,R=1)=f(Y_1\mid Y_2)$。</p>
<details><summary>展开答案</summary>
<div>
<p>用 Bayes 公式：$f(Y_1\mid Y_2,R=1)=\Pr(R=1\mid Y_1,Y_2)f(Y_1\mid Y_2)/\Pr(R=1\mid Y_2)$。代入条件 $\Pr(R=1\mid Y_1,Y_2)=\Pr(R=1\mid Y_2)$，分子分母约去，得 $f(Y_1\mid Y_2)$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.8　IPW 与 AIPW</div>
<p>说明 (2.6) 为什么相合、(2.7) 为什么相合；AIPW (2.8) 的增广项起什么作用？双重稳健的条件是什么？</p>
<details><summary>展开答案</summary>
<div>
<p>(2.6)：先对 $R$ 取期望得 $\mathrm{E}[Y-\theta]=0$。(2.7)：给定 $Y_1$ 后 $R$ 的条件期望是 $\pi$，加权后回到完整数据的估计方程，再对 $Y_2\mid Y_1$ 取期望得 0。增广项把 $Y_1$ 缺失但 $Y_2$ 观测的单元的信息利用起来：对这部分记录，用给定观测数据时缺失数据的条件期望替代不可见的得分，提高效率。双重稳健：只要 $R$ 模型正确或 $Y_2\mid Y_1$ 分布模型正确之一，估计相合。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.9　完整记录 vs 可用记录</div>
<p>某纵向试验在随访中点估计治疗效应。完整记录分析与可用记录分析各纳入谁？在什么条件下两者都合理？什么条件下只有可用记录分析合理？</p>
<details><summary>展开答案</summary>
<div>
<p>完整记录只纳入最终完成试验的人；可用记录纳入中点时尚未退出的所有人。MCAR 或 CD-MAR 下两者都合理，可用记录更精确。只有「早期 MCAR/CD-MAR、后期不满足」时，可用记录合理而完整记录不合理；这种情形在实践中罕见。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.10　LOCF 的边界</div>
<p>举一个 LOCF 会给出严重误导的例子（不必计算），并说明它对应什么 NMAR 假定。为什么「保持 5% Ⅰ 类错误」不能为 LOCF 辩护？</p>
<details><summary>展开答案</summary>
<div>
<p>例：病情快速恶化的患者更早退出，其最后一次观测已低于真实终点；LOCF 把低值冻结，安慰剂组（退出更多）被系统性压低，制造出虚假治疗效应。它对应「退出后病情稳定、最后一次观测与终点可交换」的 NMAR 假定。保持 Ⅰ 类错误只说明零假设下的表现；备择假设下 LOCF 的效能可能等于检验水平，无法检出真实效应，因此不能证成检验程序。</p>
</div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 计算类 | computational stream | EM、直接似然、算法实现 |
| 推断类 | inferential stream | 缺失机制分类、选择模型 |
| 半参数类 | semi-parametric stream | IPW、AIPW、双稳健 |
| 期望最大化 | expectation-maximization (EM) | E 步与 M 步交替 |
| 广义 EM | generalized EM (GEM) | 用能提高似然的步骤代替 M 步 |
| 蒙特卡洛 EM | Monte Carlo EM (MCEM) | E 步用模拟 |
| 随机 EM | stochastic EM (SEM) | MCMC 代替迭代最大化 |
| 直接似然 | direct likelihood | 直接最大化观测数据似然 |
| 观测信息 | observed information | Louis (1982) 的方法 |
| 平均得分法 | mean score method | Reilly–Pepe |
| 缺失示性变量法 | missing indicator method | 加「缺失」类别，通常有偏 |
| 完整记录分析 | complete records analysis | 只保留所有变量完整的单元 |
| 可用记录分析 | available records analysis | 使用每个时点可得的数据 |
| 依赖协变量的 MAR | covariate-dependent MAR (CD-MAR) | 以基线协变量为条件后缺失与结局无关 |
| 边际均值填补 | marginal mean imputation | 用变量均值填 |
| 条件均值填补 | conditional mean imputation | Buck 方法，用回归预测值填 |
| 末次观测结转 | last observation carried forward (LOCF) | 用最后一次观测填后续缺失 |
| 基线观测结转 | baseline observation carried forward (BOCF) | 用基线值填 |
| 末次观测分析 | last observation analysis (LOA) | 只分析最后一次观测 |
| 单一填补 | single imputation | 生成一个完整数据集 |
| 热卡填补 | hot deck imputation | 用匹配单元的值填 |
| 条件预测分布 | conditional predictive distribution | $f(Y^{m}\mid Y^{o})$ |
| 随机化单调缺失 | randomized monotone missingness (RMM) | Robins–Gill 的 MAR 子类 |
| 选择模型 | selection model | $f(Y)f(R\mid Y)$ |
| 选择偏倚 | selection bias | 缺失与未观测结局相关导致 |
| 逆概率加权 | inverse probability weighting (IPW) | 以 $1/\pi_i$ 加权 |
| 增广 IPW | augmented IPW (AIPW) | 加增广项提高效率 |
| 双重稳健 | double robustness | 两个模型之一正确即相合 |
| 权重稳定性 | weight stability | 控制极端权重 |
| 意向治疗 | intention to treat (ITT) | 按随机分组分析 |
| 治疗中估计量 | on-treatment estimator | 按实际治疗/依从分析 |

---

## 易错点

1. **把 EM 当成推断方法**。EM 是算法，默认可忽略性；它不回答「机制是否 MAR」。
2. **以为 EM 一定收敛到全局最大**。单调性只保证不下降；多峰时需要多起点。
3. **以为直接似然只需建模均值**。协变量缺失时需要协变量的边际模型；结局模型也要完整分布。
4. **把 MAR 当成数据的固有标签**。MAR 是对某次分析的假定；换分析可能换类别。
5. **以为「拒绝 MCAR」就支持 MAR**。非单调缺失下，共同的可忽略机制往往只能是 MCAR 或 NMAR；MAR 需要 RMM 之类的特殊结构。
6. **把条件预测分布与边际分布混为一谈**。MAR 说的是给定 $Y^{o}$ 后 $Y^{m}$ 的分布，不是 $Y^{m}$ 与 $Y^{o}$ 边际同分布。
7. **以为 IPW 只要加权就无偏**。权重模型必须正确；漏掉预测缺失的变量就不相合。
8. **以为 AIPW 一定比 IPW 好**。有限样本中权重估计差、极端权重大时，稳健性收益有限（Kang–Schafer）。
9. **以为完整记录分析「至少保守」**。偏倚方向取决于机制；MAR 下可以高估也可以低估。
10. **把 CD-MAR 当成普通 MAR**。CD-MAR 要求以基线协变量为条件后缺失与所有结局无关，并且分析要以这些协变量为条件；不是所有 MAR 都满足。
11. **以为边际均值填补只损失方差**。它还系统性削弱变量间关联，扭曲回归系数。
12. **以为条件均值填补「更合理所以没问题」**。它抹平残差、夸大相关；精度仍被高估。
13. **把 LOCF 当成敏感性分析**。LOCF 是一个具体的 NMAR 假定下的单一填补，不是第 5 部分意义上的敏感性分析。
14. **用 LOCF 的 p 值证明疗效**。LOCF 的偏倚方向由真实效应、机制与估计目标共同决定；p 值不能单独作为证据。
15. **忽略表格之间的 n 差异**。完整记录 309 例，LOCF 617 例；比较 p 值前先看人群是否相同。

---

## 原书问题记录

逐节对照 PDF 物理页 48–71（印刷页 23–46）与译本 `chapter11.html` 后，记录如下：

1. **随机化例数不一致**：2.5.1 节说「751 patients ... were randomised」（PDF 第 59 页），2.5.2 节说「of the 705 patients randomised」（PDF 第 60 页）。两个数字不能同时成立；可能是 751 入组、705 进入某分析集。教程在案例中并列两数并注明，不擅自统一。
2. **6 个月缺失例数不一致**：正文说安慰剂组 375 例中 87 例缺失、288 例观测（PDF 第 61 页），图 2.3 标题说「88 placebo patients with missing 6 month FEV1」（PDF 第 62 页）。教程按正文使用 87/288。
3. **公式 (2.1)、(2.3) 在译本抽取文本中缺失**：译本只余编号或空白；本讲按 PDF 第 55–56 页补全 (2.2)–(2.8) 的公式体。式 (2.1) 是协变量缺失的积分表达式，PDF 中亦以行内形式给出；本讲按上下文重述，未强行编号。
4. **「Vaansteelandt」拼写**：译本 1.5.2 引 Rotnitzky (2009) 时出现「Vaansteelandt」，正确为 Vansteelandt（PDF 第 42 页亦误？）。本讲统一用 Vansteelandt，并在参考文献中保留原拼写差异。
5. **「Econometrika」**：参考文献 Little (1986) 的期刊名写作「Econometrika」（PDF 第 67 页），正确为 *Econometrica*。教程引用时用正确刊名。
6. **Louis (1982) 重复列出**：参考文献中 Louis (1982) 出现两次（一次在 Lavori 前，一次在 Little–Rubin 后），页码与卷号相同。教程只引一次。
7. **「pattern-mixture」与「selection model」译名**：译本第 1 章用「模式混合模型」，本章用「选择模型」；一致。教程统一。
8. **「ad hoc」译法**：译本作「权宜」，有时保留英文。教程用「权宜（ad hoc）」，首次出现给英文。
9. **表 2.2 的百分比**：译本与 PDF 均给 45%（FP）与 38%（安慰剂）完成率，但未给各组随机化人数；由表 2.4 的 168/141 完成者反推，完成率与 45%/38% 大致相容（若各组约 375 人，168/375=44.8%，141/375=37.6%）。教程不反推人数，只引百分比与完成者数。
10. **「on-treatment」译法**：译本作「治疗中」；有的文献作「在治疗中」「实际治疗」。教程保留「治疗中（on-treatment）」并注英文。
11. **「conditional predictive distribution」译法**：译本作「条件预测分布」；也有「条件预测分布」。一致。
12. **图 2.1 时间线**：原书图为作者手绘风格的时间线，教程不复制；图 2.1 是按正文与参考文献重建的教学图，节点选择有取舍，已标注「教学构造」。

以上不影响本章的主论证；引用具体数字时以表格为准，并注明原书内部差异。

---

## 复习清单

- [ ] 我能说出三条主流及各自的两个代表工作。
- [ ] 我能叙述 EM 的史前史（1926–1956）与 1977 年的公理化。
- [ ] 我能写出 EM 的三步，并解释 E 步与 M 步各做什么。
- [ ] 我能解释收敛速率 $\lambda_{\max}(J_{M|O}J_C^{-1})$ 的含义。
- [ ] 我能说出 GEM、ECME、MCEM、SEM 各在替换哪一步。
- [ ] 我能写出协变量缺失时的似然贡献，并说明连续协变量为何更复杂。
- [ ] 我能说明 Rubin (1976) 为什么是分水岭。
- [ ] 我能解释「MAR 是分析的属性」以及贝叶斯/频率学的差别。
- [ ] 我能复述 Robins–Gill 关于非单调缺失的论证与 RMM。
- [ ] 我能写出条件预测分布，并证明 MAR 下 $f(Y_1\mid Y_2,R=1)=f(Y_1\mid Y_2)$。
- [ ] 我能写出 IPW 均值方程 (2.6) 并证明其无偏。
- [ ] 我能写出回归 IPW (2.7) 与 AIPW (2.8)，说明增广项的作用。
- [ ] 我能解释双重稳健的条件与有限样本限制。
- [ ] 我能区分完整记录分析与可用记录分析，并解释 CD-MAR。
- [ ] 我能说出缺失示性变量法为什么一般有偏。
- [ ] 我能复述 Isolde 的完整记录与 LOCF 结果（表 2.4/2.6 的数字）。
- [ ] 我能解释边际均值填补如何削弱关联、条件均值填补如何抹平残差。
- [ ] 我能复述 LOCF 的五条批评。
- [ ] 我能说出 LOCF 对应的 NMAR 假定。
- [ ] 我能解释为什么「保持 Ⅰ 类错误」不能证成 LOCF。
- [ ] 我能解释单一填补「估计量相合但精度错」的含义。
- [ ] 我能说出本章 R 复算中完整记录、LOCF、混合模型三者的偏差方向。
- [ ] 我能解释 EM 迭代中 $\mu_2$ 与 $\rho$ 的变化。
- [ ] 我能复述本章的一句话总结：方法学史是「算得出 → 凭什么识别 → 少依赖假定」的三步，而 ad hoc 方法的问题在于把「能跑」当成「有效」。

> **下一讲**：[第 3 章　似然与贝叶斯方法：导论与概述](03-likelihood-bayesian-overview.html) —— 从历史转入第 2 部分：观测数据似然、EM 的形式化、贝叶斯后验与数据增广，为选择模型、模式混合与联合建模搭好语言。
