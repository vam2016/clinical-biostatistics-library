# 第 13 章　多重事件与事件史

## 学习目标

读完这一讲，你应该能够：

1. 说清**多重事件数据**的三种形态——同一事件的**复发**（recurrent events）、同一患者身上的**多种事件**（multiple events）、以及把疾病进程拆成若干**状态**的**事件史**（event history）——并各举一个医学例子；
2. 写出**计数过程** $N_i(t)$ 与**处于风险中的过程** $Y_i(t)$ 的定义，解释为什么 $Y_i(t)$ 必须是**可预测的**（predictable，在 $t-$ 时刻已知）；
3. 写出强度函数 (13.1) $\lambda_i(t)=\frac{1}{\dd t}\P\{\dd N_i(t)=1\mid\mathcal H(t-)\}$，说明它与风险函数的关系 $\lambda_i(t)=Y_i(t)h_i(t)$，并解释累积强度 $\Lambda_i(t)=\E\{N_i(t)\}$ 的含义；
4. 写出**乘积强度模型** $\lambda_i(t)=Y_i(t)\exp\{\beta'x_i(t)\}\lambda_0(t)$ 与计数过程形式的偏似然 (13.2)，说明它如何退化为第 3 章的 Cox 偏似然；
5. 写出**鞅** (13.3) $M_i(t)=N_i(t)-\Lambda_i(t)$，说明 $\E\{M_i(t)\}=0$，并指出它就是第 4 章鞅残差的来源；
6. 把一份普通的 $(t_i,\delta_i)$ 生存数据改写成计数过程格式 $(t_{j-1},t_j],N_i(t_j)$，并用表 13.1 的 379 天患者走一遍；
7. 写出**三明治（稳健）方差** $I^{-1}(\hat\beta)A(\hat\beta)I^{-1}(\hat\beta)$，说明 $A=U'U$、等价形式 $D'D$，以及为什么个体内事件相关时**必须**用它；
8. 写出 **AG 模型** (13.5)，说明它的风险集是"所有仍在随访的人"、基线风险对所有复发共用，因此它估计的是**总复发率**；
9. 写出 **PWP 模型** (13.6)，说明它的风险集是"已发生前 $j-1$ 次复发的人"、每次复发有各自的基线 $h_{0j}(t)$，因此它是**条件模型**；
10. 复述例 13.2：48 只大鼠、212 次肿瘤，AG 模型 $\hat\beta=-0.816$（稳健 se 0.198），HR 0.44（0.30, 0.65）；45 天时对照组期望 2 个肿瘤、治疗组 1 个；中位复发时间 17 天 vs 31 天；
11. 读懂表 13.4：前四次复发的 HR 为 0.503 / 0.884 / 0.436 / 1.062，第五次及以后约 0.41–0.43，共同 $\hat\beta=-0.531$、HR 0.59（0.45, 0.76），LR 检验 $P=0.37$——**没有证据表明各次复发的 HR 不同**；
12. 写出 **WLW 模型**的风险集定义，说明它与 PWP 的唯一差别（$Y_{ij}$ 只看第 $j$ 个事件是否发生，**不要求**前 $j-1$ 个事件已发生），并解释为什么用 WLW 分析复发事件"系数难以解释"；
13. 复述例 13.3：他莫昔芬试验中不加放疗使局部复发风险增至 10.30 倍（$P<0.001$）、腋窝复发 3.14 倍（$P=0.092$），而远处复发、第二恶性肿瘤、死亡均不显著；
14. 写出多状态模型的转移率 $h_{ijk}(t)=Y_{ijk}(t)\exp\{\beta_{jk}'x_i\}h_{0jk}(t)$，说明如何用**按转移类型分层**的 Cox 模型一次拟合所有转移，并复述例 13.4 的三状态骨髓移植模型与表 13.11 的主要结论。

## 先修检查

- 第 1 讲：风险函数、累积风险、删失机制；
- 第 2 讲：Kaplan–Meier、Nelson–Aalen、log-rank；
- 第 3 讲：Cox 模型、偏似然、风险集、Breslow 基线；
- 第 4 讲：鞅残差、得分残差、delta-beta——本章 13.1 节会把它们统一到计数过程语言下；
- 第 8 讲：计数过程格式 $(Start,Stop]$、时变变量、左截断；
- 第 10 讲（若已读）：脆弱性模型、gamma 与 lognormal 随机效应；
- 第 11 讲：分层 Cox 模型、共同系数约束、$-2\log\hat L$ 比较嵌套模型；
- 基础：指示变量运算、条件期望、多元微积分。

> **一句话路线图**：13.1 建立统一的语言——**计数过程**；13.2 用它处理**同一事件反复发生**（AG、PWP、脆弱性）；13.3 处理**同一患者身上的不同事件**（WLW）；13.4 处理**状态之间的转移**（多状态模型）。13.1 是地基，后面三节都是它的特例。

> **本章的贯穿问题**：前十讲讲的是"一个人、一个终点、一次"。现实中一个人可以**反复**发生同一事件（肿瘤一次次复发），也可以发生**多种**事件（局部复发、远处转移、死亡），还可以在不同**状态**之间来回转移（透析→移植→排斥）。问题随之变成：**风险集到底该包含谁？** 本章的三个模型——AG、PWP、WLW——的全部差别，都归结为对这一句话的不同回答。

---

## 13.1 计数过程

### 13.1.1 从"一个时间"到"一条路径"

前面的讲义把一个个体的观测压缩成一对 $(t_i,\delta_i)$：一个时间、一个指示变量。这对复发事件是不够的——一只大鼠可能在 3、8、24、35、92 天各长一个肿瘤，最后在 122 天被删失。它的信息不是"一个时间"，而是**一条随时间累积的路径**。

**计数过程**（counting process）就是描述这条路径的工具。对第 $i$ 个个体，定义

$$
N_i(t)=\text{在 }(0,t]\text{ 内发生的事件数},\qquad t\ge 0 .
$$

它的一个实现是一个**阶梯函数**：从 0 出发，每发生一次事件上升一格，每格高度为 1。对右删失的普通生存数据，$N_i(t)$ 只会从 0 跳到 1 一次；对复发事件，它可以跳到 2、3、4……

与之配套的是**处于风险中的过程**（at-risk process）

$$
Y_i(t)=
\begin{cases}
1, & \text{第 }i\text{ 个个体在 }t\text{ 时刻处于风险中},\\
0, & \text{否则}.
\end{cases}
$$

$Y_i(t)$ 把"这个人还在不在观察之下、还可不可能发生事件"编码成一个 0/1 过程。**它是计数过程模型里最容易被忽视、却最关键的一个量**：所有关于"风险集"的讨论，最终都是在说 $Y_i(t)$ 怎么取。

### 13.1.2 强度函数与可预测性

计数过程本身只是"数数"，它没有概率结构。概率结构由**强度**（intensity）给出：

$$
\lambda_i(t)=\frac{1}{\dd t}\P\{\dd N_i(t)=1\mid\mathcal H(t-)\}. \tag{13.1}
$$

逐项读：

- $\dd N_i(t)=N_i(t+\dd t)-N_i(t)$ 是在长度 $\dd t$ 的无穷小区间上的增量，只取 0 或 1；
- $\mathcal H(t-)$ 是过程在 **$t$ 之前（不含 $t$）** 的全部历史，称为**滤过**（filtration），由 $\{N_i(s),Y_i(s)\}$ 对一切 $s<t$ 的取值决定；
- 所以 $\lambda_i(t)$ 读作："**给定到 $t-$ 为止发生的一切**，下一个瞬间发生一次事件的速率。"

因为 $\dd N_i(t)$ 只取 0/1，条件期望就是条件概率，于是

$$
\lambda_i(t)=\frac{1}{\dd t}\E\{\dd N_i(t)\mid\mathcal H(t-)\},
$$

即强度是**单位时间内事件数的条件期望**。把它积分起来，

$$
\Lambda_i(t)=\int_0^t\lambda_i(u)\,\dd u
$$

称为**累积强度**（cumulative intensity）或积分强度，满足 $\Lambda_i(t)=\E\{N_i(t)\}$。

> **为什么强调"可预测"**：$Y_i(t)$ 的取值必须在 $t-$ 时刻就已知。这条要求排除了"用未来信息决定现在是否在风险中"的情形——例如"因为这个人下周死亡，所以本周把他移出风险集"。可预测性是计数过程理论能推出鞅性质、进而推出渐近正态性的前提。第 8 讲的时变协变量也受同一条约束：$x_i(t)$ 必须是**外部**协变量，其取值在 $t-$ 已知。

### 13.1.3 强度函数的建模与偏似然

最通用的强度模型把强度拆成两部分：一个可观测、可预测的 $Y_i(t)$，和一个依赖于时间与协变量的未知函数 $g\{t,x_i(t)\}$：

$$
\lambda_i(t)=Y_i(t)\,g\{t,x_i(t)\}.
$$

取 $g\{t,x_i(t)\}=\exp\{\beta'x_i(t)\}\lambda_0(t)$，得到**乘积强度模型**（multiplicative intensity model）

$$
\lambda_i(t)=Y_i(t)\exp\{\beta'x_i(t)\}\lambda_0(t),
$$

其中 $\lambda_0(t)$ 是仅依赖时间的基线强度。这与 Cox 模型长得一模一样，唯一的差别是多了 $Y_i(t)$——而 $Y_i(t)$ 正是"风险集"的数学表达。

把第 3 章推导偏似然的论证搬过来（Collett 略去细节），计数过程形式下的偏似然是

$$
\prod_{i=1}^n\prod_{t\ge0}
\left\{
\frac{Y_i(t)\exp\{\beta'x_i(t)\}}
{\sum_{l=1}^n Y_l(t)\exp\{\beta'x_l(t)\}}
\right\}^{\dd N_i(t)}. \tag{13.2}
$$

读法：对**每一个时间点** $t$，分母是所有在 $t$ 时刻 $Y_l(t)=1$ 的人的风险评分之和；分子是**在 $t$ 时刻真正发生事件**的那个人的风险评分；指数 $\dd N_i(t)$ 保证只有发生事件的人才贡献一项。把乘积展开，就是第 3 章熟悉的偏似然——只是现在同一个人可以在多个时间点各贡献一项。

**这正是复发事件建模的全部秘密**：把每个个体在每个区间上的观测当成一行，用 $(Start,Stop]$ 表示区间，用 $status$ 表示区间终点有没有事件，然后跑一个普通的 `coxph`。计数过程语言的价值不在于换了算法，而在于**说清了风险集是怎么定义的**。

### 13.1.4 鞅与残差

定义

$$
M_i(t)=N_i(t)-\Lambda_i(t). \tag{13.3}
$$

对一切 $t$ 有 $\E\{M_i(t)\}=0$，且 $M_i(t)$ 是一个**鞅**（martingale）——直观地说，"已经数到的事件数"减去"按模型应该数到的事件数"，是一个公平游戏的累积收益，不会系统性地偏向一边。

这个式子是第 4 章**鞅残差**的来源：把 $\Lambda_i(t)$ 用拟合的模型估计出来，$\hat M_i=\delta_i-\hat\Lambda_i(t_i)$ 就是鞅残差。第 4 讲用它检查函数形式，本章用它推导稳健方差。

> **教学补充（鞅为什么重要）**：计数过程理论的核心结果是：在可预测性、乘积强度等条件下，$M_i(t)$ 是鞅，而鞅的线性组合仍然性质良好。于是**得分函数** $U(\beta)=\sum_i\int\{x_i(t)-\bar x(t)\}\,\dd M_i(t)$ 可以写成鞅的积分，中心极限定理随即可用。这就是为什么偏似然估计渐近正态、为什么三明治方差有闭式表达。Collett 不展开这些证明，但本章所有"稳健"二字背后都是这套理论。

### 13.1.5 生存数据作为计数过程

普通的右删失生存数据是计数过程的一个特例。取

$$
N_i(t)=
\begin{cases}
1, & t\ge t_i\text{ 且 }\delta_i=1,\\
0, & \text{否则},
\end{cases}
\qquad
Y_i(t)=
\begin{cases}
1, & t\le t_i,\\
0, & t>t_i .
\end{cases}
$$

也就是说：事件发生前 $N_i=0$，事件发生时跳到 1，删失者永远停在 0；$Y_i$ 在事件或删失之前为 1，之后为 0。

由 (13.1)，

$$
\lambda_i(t)\,\dd t=\P\{\dd N_i(t)=1\mid\mathcal H(t-)\}
=\P\{t\le T_i\le t+\dd t\mid\mathcal H(t-)\}.
$$

而在生存数据里，$t$ 时刻的相关历史只有"这个人到 $t-$ 仍处于风险中"，即 $T_i\ge t$，于是

$$
\lambda_i(t)\,\dd t=Y_i(t)h_i(t)\,\dd t, \tag{13.4}
$$

其中 $h_i(t)$ 就是第 1 章定义的风险函数。**强度 = 风险，但只在 $Y_i(t)=1$ 时**；$Y_i(t)$ 的作用是保证不在风险中的人强度为 0。

把 (13.4) 代回 (13.2)，$\dd N_i(t)$ 只在事件时刻非零，偏似然立刻化为

$$
\prod_{i=1}^n\left\{
\frac{\exp\{\beta'x_i(t)\}}{\sum_{l\in R(t_i)}\exp\{\beta'x_l(t)\}}
\right\}^{\delta_i},
$$

正是第 3 章的 (3.5)。所以**计数过程不是一套新方法，而是把老方法放进了更一般的框架**。这个框架的收益是：时变协变量、左截断、复发事件、多状态、依赖性删失（第 14 章）都能用同一套语言写出来。

### 13.1.6 计数过程格式的数据

把 $(t_i,\delta_i)$ 改写成计数过程格式，就是把区间 $(0,t_i]$ 切成若干段：

$$
(0,t_1],\ (t_1,t_2],\ \dots,\ (t_{r-1},t_i],
$$

切点取在**时变协变量改变取值的时刻**、以及**事件发生的时刻**。每一段对应一行，记录 `start`、`stop`、`status`。第 $j$ 行的 `status` 是 $N_i(t_j)-N_i(t_{j-1})$：区间终点发生了事件就是 1，否则是 0。

例 13.1（原书例 8.1 的同一位患者）：某患者存活 379 天，一个时变变量在基线、88、172、245、357 天各测一次。它的计数过程格式是：

<div class="table-wrap">

| $j$ | 时间区间 | $t_{i,j-1}$ | $t_{ij}$ | $N_i(t_{ij})$ |
|---:|:---|---:|---:|---:|
| 1 | $(0,88]$ | 0 | 88 | 0 |
| 2 | $(88,172]$ | 88 | 172 | 0 |
| 3 | $(172,245]$ | 172 | 245 | 0 |
| 4 | $(245,357]$ | 245 | 357 | 0 |
| 5 | $(357,379]$ | 357 | 379 | 1 |

</div>

五行、一个事件。前四行的 `status` 都是 0，最后一行的 `status` 是 1——因为事件发生在第 5 段的终点。如果这位患者在 379 天被删失，最后一行的 `status` 就是 0，其余不变。

**关键细节**：`stop` 取在**事件时刻**，而不是任意时刻。这是因为偏似然 (13.2) 只在事件时刻有贡献；把区间切在事件时刻，可以保证每一段内的 $Y_i$ 与协变量都不变。如果区间切在别处（比如每月一次），只要切点包含了所有事件时刻，结果不变；但如果漏掉了某个事件时刻，那个事件就会被"抹平"。

### 13.1.7 稳健（三明治）方差

复发事件的数据有一个绕不开的问题：**同一个体内的事件时间不独立**。一只大鼠长了第一个肿瘤之后，可能因为体质、遗传、暴露史而更容易长第二个。普通 Cox 的模型型方差假定观测之间独立，因此会**低估**标准误。

解决办法是**三明治估计**（sandwich estimator，Lin & Wei, 1989）：

$$
\var(\hat\beta)=I^{-1}(\hat\beta)\,A(\hat\beta)\,I^{-1}(\hat\beta),
$$

其中 $I(\hat\beta)$ 是观测信息矩阵，$A(\hat\beta)=U'(\hat\beta)U(\hat\beta)$ 是**有效得分矩阵**的叉积，$U$ 是 $n\times p$ 的得分残差矩阵（第 4 章 4.3.1 节的 $r_{Ui}$ 按行排列）。

为什么叫"三明治"：校正项 $A$ 被夹在**两份信息矩阵之逆**中间。直观理解：$I^{-1}$ 是"如果模型全对，方差该是多少"；$A$ 是"数据实际表现出的得分变异"；两者相乘就是"允许模型部分错位之后的方差"。

**个体内聚合**。本章的数据在每个个体内只有少数几次事件。这时更好的做法是把**同一个体各次事件的得分相加**，得到一个 $n\times p$ 矩阵，再做 $U'U$。这样得到的方差允许个体内任意相关，而不需要为相关结构建 parametric 模型。

**与 delta-beta 的联系**。第 4 章讲过，略去第 $i$ 个观测时 $\beta$ 的改变近似为 $r_{Ui}'\var(\hat\beta)$。记 $D(\hat\beta)=U(\hat\beta)I^{-1}(\hat\beta)$，则 $D$ 的第 $i$ 行就是第 $i$ 个个体的 delta-beta。于是

$$
I^{-1}A I^{-1}=I^{-1}U'UI^{-1}=D'D .
$$

**三明治方差就是 delta-beta 矩阵的叉积**。这也解释了为什么 `coxph(..., cluster=id)` 与 `resid(fit, type="dfbeta")` 给出的信息是一致的。

> **软件提示**：R 里写 `coxph(Surv(start,stop,status) ~ x + cluster(id))`。`cluster(id)` 同时做两件事：把得分按 `id` 聚合、把方差换成三明治。不加 `cluster()` 就只有模型型方差。Stata 用 `stcox ..., cluster(id)`，SAS 用 `COVS(AGGREGATE)`。

---

## 13.2 重复事件数据的建模

### 13.2.1 三个模型的分野

同一事件反复发生，最常见的三个模型是：

| | **AG**（Andersen–Gill, 1982） | **PWP**（Prentice–Williams–Peterson, 1981） | **WLW**（Wei–Lin–Weissfeld, 1989） |
|:---|:---|:---|:---|
| 第 $j$ 次事件的风险集 | 所有仍在随访者 | 已发生前 $j-1$ 次、且仍在随访者 | 所有仍在随访、且第 $j$ 次尚未发生者 |
| 基线风险 | 一个 $h_0(t)$，所有复发共用 | 每次复发一个 $h_{0j}(t)$ | 每个事件一个 $h_{0j}(t)$ |
| 系数 | 共同 $\beta$ | $\beta_j$，可约束为共同 | $\beta_j$，可约束 |
| 模型类型 | 边际/总体 | **条件** | **边际** |
| 回答的问题 | 总复发率 | 第 $j$ 次复发的条件风险 | 第 $j$ 类事件的边际风险 |
| 典型用途 | 总体复发率、卫生经济学 | 复发次数是否改变效应 | **不同类型**的事件 |

这张表是本章的骨架。三者的数学形式几乎相同，**全部差别都在 $Y_{ij}(t)$ 的定义里**。

### 13.2.2 AG 模型

AG 模型把强度写成

$$
h_i(t)=Y_i(t)\exp\{\beta'x_i(t)\}h_0(t), \tag{13.5}
$$

其中 $Y_i(t)$ 在个体**仍在随访**时为 1。注意它**不因发生过事件而变成 0**：长了一个肿瘤的大鼠仍然处于"再长一个"的风险中。因此 $t$ 时刻的风险集就是**所有仍在随访的人**，与标准 Cox 完全一样。

三条建模假定，逐条记住：

1. **基线共用**：所有复发共享同一个 $h_0(t)$，第几次复发不改变基线；
2. **复发独立**：同一个体内的复发时间相互独立（这条最强，通常不成立）；
3. **风险集不因事件而缩小**：发生过事件的人继续留在风险集里。

AG 的系数怎么解释？$\exp(\beta)$ 是**任意时刻、任意一次复发**的风险比——它是一个**总体平均**的复发率比。所以 AG 适合回答"这个治疗把总的肿瘤发生率降低了多少"，而不适合回答"它对第二次复发和第一次复发的作用一样吗"。

**数据格式**：把每个个体切成若干区间 $(t_{j-1},t_j]$，第 $j$ 段的终点是第 $j$ 次复发时间，最后一段的终点是删失时间。`status` 在事件终点为 1、在删失终点为 0。**分层变量不设**（或者全部取 1）。

**放松独立假定**有两条路：一是加一个随机效应 $u_i\sim N(0,\sigma_u^2)$，

$$
h_i(t)=Y_i(t)\exp\{\beta'x_i(t)+u_i\}h_0(t),
$$

即第 10 章的**脆弱性模型**；二是保留 AG 的系数解释、但用三明治方差。前者能估计个体内相关的**大小**（$\sigma_u^2$），后者不能，但更稳健。

### 13.2.3 例 13.2　雌性大鼠的乳腺肿瘤

**实验设计**。48 只雌性大鼠先注射致癌剂，再全部用 retinyl acetate（一种维生素 A 的天然形式）处理 60 天。60 天后仍无肿瘤的 48 只被随机分到两组：继续用类维生素 A（retinoid，23 只）或不治疗（control，25 只）。每周检查两次，观察期在随机分组后 **122 天**结束。122 天仍无肿瘤者，复发时间删失。

**数据**（表 13.2）按每只大鼠列出肿瘤检出时间，带 `*` 的是删失。两点要注意：

- 不是每天检查，所以一次检查可能发现多个肿瘤。例如对照组有一只大鼠在第 42 天被发现长了三个肿瘤。为避免并列，书中把这些时间改成 **42、42.1、42.2**；
- 48 只中只有 **2 只**始终无肿瘤（都在治疗组），其余 46 只至少一个肿瘤。总事件数 **212**。

**先做首次事件分析**。只用每只大鼠的第一个肿瘤时间，拟合普通 Cox：

$$
\hat\beta=-0.686,\quad \mathrm{se}=0.312,\quad \HR=0.503,\quad 95\%\ \text{CI }(0.273,\,0.928),\quad P=0.028 .
$$

原书报告 HR 0.50、CI (0.27, 0.93)、$P=0.027$，与我们逐位一致。**结论**：类维生素 A 使首次肿瘤的风险大约减半。

> **并列时间与软件默认值（重要）**：上面的 0.503 只有在 **Breslow** 处理并列时间时才能得到。R 的 `coxph` 默认用 **Efron**，对同一份数据给出 $\hat\beta=-0.7425$、HR $=0.476$——与书中对不上。本书所有结果都用 Breslow。这不是数据错误，而是**软件默认值与书中方法不同**：本例中大量大鼠在同一检查日被检出肿瘤（42、42.1、42.2 这样的时间就是为了拆并列而人为造的），Efron 与 Breslow 的差别因此不可忽略。复现本书结果时务必写 `ties = "breslow"`。

但这个分析**浪费了 166 个事件**。一只长了 7 个肿瘤的大鼠与只长 1 个的大鼠，在首次事件分析里贡献相同。

**改成计数过程格式**。以治疗组第 5 只大鼠为例：肿瘤时间 70、74、85、92，之后随访到 122 天无新肿瘤。表 13.3 给出它在 AG 与 PWP 下的两种表示：

<div class="table-wrap">

| 模型 | 事件号 | 区间 | 状态 | 分层 | 治疗 |
|:---|---:|:---|---:|---:|---:|
| AG | 1 | $(0,70]$ | 1 | 1 | 1 |
| AG | 2 | $(70,74]$ | 1 | 1 | 1 |
| AG | 3 | $(74,85]$ | 1 | 1 | 1 |
| AG | 4 | $(85,92]$ | 1 | 1 | 1 |
| AG | 5 | $(92,122]$ | 0 | 1 | 1 |
| PWP | 1 | $(0,70]$ | 1 | 1 | 1 |
| PWP | 2 | $(70,74]$ | 1 | 2 | 1 |
| PWP | 3 | $(74,85]$ | 1 | 3 | 1 |
| PWP | 4 | $(85,92]$ | 1 | 4 | 1 |
| PWP | 5 | $(92,122]$ | 0 | 5 | 1 |

</div>

两种表示的行完全一样，**只有分层变量不同**：AG 的五段全在 stratum 1，PWP 的五段分别在 stratum 1–5。这就是"AG 与 PWP 的差别只在风险集"这句话的字面含义。

**AG 的拟合结果**。对 254 行数据拟合 (13.5)，`cluster(id)` 给三明治方差：

$$
\hat\beta=-0.8164,\quad \mathrm{se}_{\text{robust}}=0.1981,\quad \HR=0.442,\quad 95\%\ \text{CI }(0.300,\,0.652),\quad P<0.001 .
$$

原书报告 $\hat\beta=-0.801$、se $=0.198$、HR 0.45、CI (0.30, 0.66)。**稳健标准误到三位小数完全一致**；点估计差 0.015，HR 差 0.008。

> **复现说明（诚实标注）**：我们试过约二十种数据编码（删去 ≥6 次的复发、把 ≥6 次删失、`start` 全部取 0、gap time、只保留前五次、把 122.1 并到 122、每只大鼠一行、加上 122 天的删失行、不同的分层上限、Efron 与 Breslow），**没有任何一种同时给出 $-0.801$ 且保持首次事件 HR $=0.503$**。最接近的是"删去第 47 号大鼠的 122.1"（$-0.837$）与"删去 122 天事件的两只大鼠"（$-0.866$）。我们判断差异来自书中未写明的某处数据整理细节，而不是模型本身。本讲一律报告自己的数值，并同时给出书中值，供读者对照。

**累积强度与累积发病率**。AG 模型下，第 $i$ 组的累积强度是

$$
\hat H_i(t)=\exp(\hat\beta x_i)\hat H_0(t),
$$

它同时是"到 $t$ 为止**期望发生的肿瘤个数**"。图 13.1 画的就是它。原书的关键读数：

- **第 45 天**：治疗组约 **1** 个，对照组约 **2** 个。我们的计算：$\hat H_0(45)=2.360$，治疗组 $2.360\times0.442=1.043$，对照组 $2.360$——**完全吻合**；
- 到 122 天：对照组 7.0，治疗组 3.09。

累积发病率由 $1-\hat S_0(t)^{\exp(\hat\beta x)}$ 给出，其中 $\hat S_0(t)=\exp\{-\hat H_0(t)\}$。中位复发时间：**治疗组 31 天，对照组 17 天**（原书同）。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 13.1　48 只大鼠的计数过程路径</p>
    <p class="viz-sub">每条细线是一只大鼠的 N(t)：从 0 出发，每长一个肿瘤上升一格。粗线是组内平均 N(t)/n，也就是非参数的累积强度估计。切换分组看两条粗线的斜率差别——斜率就是复发强度。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="cp-grp">分组</label>
        <select id="cp-grp">
          <option value="both" selected>两组平均对照</option>
          <option value="1">类维生素 A（23 只）</option>
          <option value="0">对照（25 只）</option>
        </select>
      </div>
      <div class="ctl" style="min-width:260px">
        <label for="cp-t">时间 t（天）</label>
        <input type="range" id="cp-t" min="0" max="122" step="1" value="45">
        <output id="cp-t-val">45 天</output>
      </div>
      <div class="ctl">
        <label for="cp-show">叠加</label>
        <select id="cp-show">
          <option value="paths" selected>个体路径 + 均值</option>
          <option value="mean">只看均值</option>
        </select>
      </div>
    </div>
    <div id="cp-chart"></div>
    <div class="viz-legend" style="margin-top:8px">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>类维生素 A</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>对照</span>
      <span class="item"><span class="swatch dash" style="color:var(--ink-3)"></span>当前时刻 t</span>
    </div>
    <div class="viz-readout" id="cp-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("cp-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch13;
    if (!D || !D.rat) return;
    var grpSel = document.getElementById("cp-grp");
    var slider = document.getElementById("cp-t");
    var sliderOut = document.getElementById("cp-t-val");
    var showSel = document.getElementById("cp-show");
    var readout = document.getElementById("cp-readout");

    function pathOf(rat) {
      // 阶梯路径：[0,0] -> 每个事件上升一格 -> 122 保持
      var pts = [[0, 0]], n = 0;
      for (var i = 0; i < rat.t.length; i++) {
        if (rat.s[i] === 1) { n += 1; pts.push([rat.t[i], n]); }
      }
      pts.push([122, n]);
      return pts;
    }
    function valueAt(pts, t) {
      var v = 0;
      for (var i = 0; i < pts.length; i++) { if (pts[i][0] <= t) v = pts[i][1]; }
      return v;
    }
    function meanPath(group) {
      // 组内平均 N(t)/n，在所有事件时刻更新
      var rats = D.rat.filter(function (r) { return r.g === group; });
      var times = {};
      rats.forEach(function (r) {
        r.t.forEach(function (t) { if (t <= 122) times[t] = 1; });
      });
      var ts = Object.keys(times).map(Number).sort(function (a, b) { return a - b; });
      var pts = [[0, 0]];
      for (var k = 0; k < ts.length; k++) {
        var t = ts[k], sum = 0;
        rats.forEach(function (r) { sum += valueAt(pathOf(r), t); });
        pts.push([t, sum / rats.length]);
      }
      pts.push([122, pts[pts.length - 1][1]]);
      return pts;
    }

    function draw() {
      var t = +slider.value;
      sliderOut.textContent = t + " 天";
      host.innerHTML = "";
      var mode = grpSel.value;
      var showPaths = showSel.value === "paths";

      var c = new Surv.Chart(host, {
        height: 300, xLabel: "随机分组后天数", yLabel: "肿瘤数 N(t)",
        xDomain: [0, 122], yDomain: [0, 14], xTicks: 7, yTicks: 7,
        xTickValues: [0, 20, 40, 60, 80, 100, 122],
        yFormat: function (v) { return v.toFixed(0); }
      });
      c.setScales([0, 122], [0, 13]).axes();

      function drawGroup(g, color) {
        var rats = D.rat.filter(function (r) { return r.g === g; });
        if (showPaths) {
          rats.forEach(function (r) {
            c.step(pathOf(r), { color: color, width: 1, opacity: 0.28 });
          });
        }
        c.step(meanPath(g), { color: color, width: 2.8 });
      }
      if (mode === "both" || mode === "1") drawGroup(1, "var(--series-1)");
      if (mode === "both" || mode === "0") drawGroup(0, "var(--series-2)");

      c.vline(t, { color: "var(--ink-3)", dash: "3 3" });
      var out = [];
      if (mode === "both" || mode === "1") {
        var m1 = valueAt(meanPath(1), t);
        out.push('<div>类维生素 A：平均 <b>' + m1.toFixed(2) + '</b> 个肿瘤（n = 23）</div>');
      }
      if (mode === "both" || mode === "0") {
        var m0 = valueAt(meanPath(0), t);
        out.push('<div>对照：平均 <b>' + m0.toFixed(2) + '</b> 个肿瘤（n = 25）</div>');
      }
      if (mode === "both") {
        var a = valueAt(meanPath(1), t), b = valueAt(meanPath(0), t);
        out.push('<div>比值（对照 / 治疗）= <b>' + (a > 0 ? (b / a).toFixed(2) : "—") + '</b></div>');
      }
      out.push('<div style="color:var(--ink-3)">粗线的斜率就是该组的复发强度；两条粗线若近似成比例，AG 模型就合适。</div>');
      readout.innerHTML = out.join("");
    }

    grpSel.addEventListener("change", draw);
    slider.addEventListener("input", draw);
    showSel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **看图要点**：细线越密，说明个体差异越大；同一组的个体路径在 122 天时从 0 个到 13 个不等（治疗组有 2 只始终无肿瘤，对照组最多的一只长了 13 个）。这种**过度离散**（over-dispersion）正是 AG 的"复发独立"假定可疑的证据——如果复发真的独立且同质，个体路径应该更集中。13.2.6 节的脆弱性模型就是为这件事准备的。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 13.2　AG 模型的累积强度与累积发病率</p>
    <p class="viz-sub">上图：exp(βx)·Ĥ₀(t)，即到 t 为止的期望肿瘤个数。下图：1 − Ŝ₀(t)^exp(βx)，即"至少长过一个肿瘤"的概率。拖动滑杆核对书中的读数：45 天时治疗组 1 个、对照组 2 个。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:280px">
        <label for="ag-t">时间 t（天）</label>
        <input type="range" id="ag-t" min="0" max="122" step="1" value="45">
        <output id="ag-t-val">45 天</output>
      </div>
      <div class="ctl">
        <label for="ag-view">显示</label>
        <select id="ag-view">
          <option value="both" selected>两图对照</option>
          <option value="cum">只看累积强度</option>
          <option value="cif">只看累积发病率</option>
        </select>
      </div>
    </div>
    <div id="ag-chart"></div>
    <div class="viz-legend" style="margin-top:8px">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>类维生素 A</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>对照</span>
    </div>
    <div class="viz-readout" id="ag-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ag-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch13;
    if (!D || !D.ratAG || !D.ratAG.Hgrid) return;
    var slider = document.getElementById("ag-t");
    var sliderOut = document.getElementById("ag-t-val");
    var viewSel = document.getElementById("ag-view");
    var readout = document.getElementById("ag-readout");
    var H = D.ratAG.Hgrid, beta = D.ratAG.beta;

    function valueAt(pts, t) {
      var v = 0;
      for (var i = 0; i < pts.length; i++) { if (pts[i][0] <= t) v = pts[i][1]; }
      return v;
    }
    function scale(pts, k) {
      return pts.map(function (p) { return [p[0], p[1] * k]; });
    }
    function cif(pts, k) {
      return pts.map(function (p) { return [p[0], 1 - Math.exp(-p[1] * k)]; });
    }
    function toEnd(pts, tMax) {
      var out = pts.slice();
      if (out[out.length - 1][0] < tMax) out.push([tMax, out[out.length - 1][1]]);
      return out;
    }

    function draw() {
      var t = +slider.value;
      sliderOut.textContent = t + " 天";
      host.innerHTML = "";
      var mode = viewSel.value;
      var wrap = document.createElement("div");
      wrap.style.display = "grid";
      wrap.style.gridTemplateColumns = "1fr";
      wrap.style.gap = "10px";
      host.appendChild(wrap);

      function panel(kind) {
        var box = document.createElement("div");
        wrap.appendChild(box);
        var title = document.createElement("div");
        title.style.cssText = "font-size:.8rem;font-weight:650;color:var(--ink-2);margin:0 0 4px 6px";
        title.textContent = kind === "cum" ? "① 累积强度 Ĥ(t)：期望肿瘤个数" : "② 累积发病率 1 − Ŝ(t)：至少一个肿瘤的概率";
        box.appendChild(title);
        var plot = document.createElement("div");
        box.appendChild(plot);
        var c = new Surv.Chart(plot, {
          height: 250, xLabel: "随机分组后天数",
          yLabel: kind === "cum" ? "Ĥ(t)" : "累积发病率",
          xDomain: [0, 122], yDomain: kind === "cum" ? [0, 8] : [0, 1.04],
          xTicks: 6, yTicks: 5, xTickValues: [0, 20, 40, 60, 80, 100, 122],
          yFormat: function (v) { return kind === "cum" ? v.toFixed(1) : v.toFixed(2); }
        });
        c.setScales([0, 122], kind === "cum" ? [0, 8] : [0, 1.04]).axes();
        var f = kind === "cum" ? scale : cif;
        c.step(toEnd(f(H, 1), 122), { color: "var(--series-2)", width: 2.4 });
        c.step(toEnd(f(H, Math.exp(beta)), 122), { color: "var(--series-1)", width: 2.4 });
        c.vline(t, { color: "var(--ink-3)", dash: "3 3" });
        return c;
      }
      if (mode !== "cif") panel("cum");
      if (mode !== "cum") panel("cif");

      var h0 = valueAt(H, t), h1 = h0 * Math.exp(beta);
      var c0 = 1 - Math.exp(-h0), c1 = 1 - Math.exp(-h1);
      readout.innerHTML =
        '<div>t = <b>' + t + '</b> 天：对照组期望 <b>' + h0.toFixed(2) + '</b> 个肿瘤，治疗组 <b>' + h1.toFixed(2) + '</b> 个；比值 <b>' + (h1 > 0 ? (h1 / h0).toFixed(2) : "—") + '</b>。</div>' +
        '<div>同一时刻"至少一个肿瘤"的概率：对照组 <b>' + c0.toFixed(3) + '</b>，治疗组 <b>' + c1.toFixed(3) + '</b>。</div>' +
        '<div style="color:var(--ink-3)">注意：累积强度可以超过 1（它不是概率），累积发病率永远不超过 1。</div>';
    }

    slider.addEventListener("input", draw);
    viewSel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **两个量不要混**：累积强度 $\hat H(t)$ 是**期望个数**，可以大于 1（对照组 122 天是 7.0）；累积发病率 $1-\hat S(t)$ 是**概率**，永远在 $[0,1]$。第 12 讲的累积发病率是"至少一次事件"的概率，本章的累积强度是"事件总次数"的期望——两者在复发事件里不是一回事。

### 13.2.4 PWP 模型

PWP 把 AG 的强度按**复发次数**分层：

$$
h_{ij}(t)=Y_{ij}(t)\exp\{\beta_j'x_i(t)\}h_{0j}(t), \tag{13.6}
$$

其中 $Y_{ij}(t)$ 在**第 $(j-1)$ 次复发之前**为 1，之后为 0。**这句话是 PWP 的全部内容**：第 $j$ 次复发的风险集只包含**已经发生过 $j-1$ 次复发的人**。

三个直接后果：

1. **基线可以随复发次数变**：$h_{0j}(t)$ 各有各的。第二次复发可能比第一次更"凶猛"，也可能更"温和"，模型不预设方向；
2. **复发时间不再独立**：因为风险集是**条件**的（条件于前一次已经发生），个体内相关被结构性地吸收了；
3. **系数可以随复发次数变**：$\beta_j$ 各有各的，于是可以问"治疗对第一次复发和第三次复发的作用一样吗"。

**拟合方法**：把数据写成与 AG 相同的计数过程格式，但加一个**分层变量** = 复发次数，然后跑分层 Cox。若要约束 $\beta_j$ 相同，就去掉交互项；$-2\log\hat L$ 的变化给出检验。

**关于时间尺度**。PWP 在文献里有两种写法：**日历时间**（$t$ 从起点算，区间是 $(t_{j-1},t_j]$）与**间隔时间**（gap time，$t$ 从上次事件算，区间是 $(0,t_j-t_{j-1}]$）。Collett 用的是**日历时间**——我们的复现证实了这一点：用日历时间，前四层的 $\hat\beta$ 与书中逐位相同；用 gap time，第一层不变（因为起点都是 0），但第二层变成 $-0.190$ 而不是 $-0.123$。**做 PWP 时必须说清用的是哪一种**。

### 13.2.5 表 13.4：PWP 的拟合结果

<div class="table-wrap">

| 复发次数 | $\hat\beta_j$ | $\exp(\hat\beta_j)$ | se（模型） | se（三明治） | 我们的 $\hat\beta_j$ | 我们的稳健 se |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | −0.686 | 0.503 | 0.312 | 0.283 | −0.686 | 0.283 |
| 2 | −0.123 | 0.884 | 0.349 | 0.317 | −0.123 | 0.317 |
| 3 | −0.831 | 0.436 | 0.425 | 0.381 | −0.831 | 0.381 |
| 4 | 0.060 | 1.062 | 0.482 | 0.296 | 0.060 | 0.296 |
| ≥5 | −0.850 | 0.427 | 0.419 | 0.274 | −0.888 | 0.276 |

</div>

前四行**逐位相同**（点估计与两种标准误都对到三位小数）。第五行差 0.038，标准误差 0.002。

**怎么读这张表**：

- 第 1 次复发的 HR 是 **0.503**，与只分析首次事件得到的 0.503 **完全相同**——这是必然的，因为第 1 层的风险集就是全部大鼠，第 1 层的偏似然就是首次事件的偏似然。**这是检验数据整理对不对的最好办法**；
- 第 2、4 次复发的 HR 接近 1（0.884、1.062），$P=0.697$、$0.839$，不显著；
- 第 3 次复发（0.436，$P=0.029$）与第 5 次及以后（约 0.41，$P=0.001$）显著小于 1；
- 但这些"显著/不显著"是**逐层**看的，不能直接当成"效应随复发次数变化"的证据——那是下面 LR 检验的事。

**共同系数与 LR 检验**。把五层的 $\beta_j$ 全部约束为同一个 $\beta$：

$$
-2\log\hat L_{\text{分层}}=808.83,\qquad
-2\log\hat L_{\text{共同}}=813.13,\qquad
\text{LR}=4.29,\quad \text{df}=4,\quad P=0.37 .
$$

原书：$812.82\to816.95$，LR $=4.13$，$P=0.39$。**结论一致：没有证据表明各次复发的 HR 不同**。

共同估计 $\hat\beta=-0.531$（se 0.132），HR $=0.588$，95% CI $(0.454,\,0.762)$。原书：$\hat\beta=-0.523$，HR 0.59，CI (0.46, 0.77)。**几乎相同**。

> **复现说明（PWP 的"≥5"层）**：这是本章唯一一处需要解释的差异。书中的"five or more"如果按字面理解成"把第 5 次及以后的所有复发**放进同一个层**（共用一条基线 $h_{05}(t)$、各自估计 $\beta_5$）"，我们得到 $-2\log\hat L=1056.19$、$\hat\beta_5=-1.093$（稳健 se 0.261）；若再把系数也约束为共同值，$-2\log\hat L=1062.11$、$\hat\beta=-0.603$——两种都与书中 812.82 / −0.850 相差很远。反过来，如果**每次复发各有一条基线**（13 条），但把第 5–13 次的**系数约束为同一个**，就得到 $-2\log\hat L=808.83$、$\hat\beta_5=-0.888$（0.276），与书中 812.82 / −0.850（0.274）非常接近，LR 检验也一致。所以书中的"≥5"应当是**系数约束**，不是基线合并。剩下的 4 个 $-2\log\hat L$ 单位与 0.038 的系数差，我们无法用任何数据编码消除，判断来自书中未写明的并列时间处理或个别观测的整理方式。讲义报告两套数值，不强行凑数。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 13.3　PWP 各次复发的风险比（森林图）</p>
    <p class="viz-sub">左图是本讲用 R 复算的估计与 95% 置信区间，右图是原书表 13.4 的数值。切换"模型"可以看到：分层模型允许每层有自己的 HR，共同系数模型强制一条竖线。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="pw-view">显示</label>
        <select id="pw-view">
          <option value="both" selected>本讲复算 vs 原书</option>
          <option value="ours">只看本讲复算</option>
          <option value="book">只看原书</option>
        </select>
      </div>
      <div class="ctl">
        <label for="pw-model">模型</label>
        <select id="pw-model">
          <option value="sep" selected>分层（每层一个 β）</option>
          <option value="common">共同系数</option>
        </select>
      </div>
    </div>
    <div id="pw-chart"></div>
    <div class="viz-legend" style="margin-top:8px">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>本讲复算</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>原书表 13.4</span>
      <span class="item"><span class="swatch dash" style="color:var(--ink-3)"></span>HR = 1</span>
    </div>
    <div class="viz-readout" id="pw-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("pw-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch13;
    if (!D || !D.ratPWP) return;
    var viewSel = document.getElementById("pw-view");
    var modelSel = document.getElementById("pw-model");
    var readout = document.getElementById("pw-readout");
    var P = D.ratPWP;

    function draw() {
      host.innerHTML = "";
      var view = viewSel.value, model = modelSel.value;
      var labels = ["第 1 次", "第 2 次", "第 3 次", "第 4 次", "第 5 次及以后"];
      var rows = [], vals = [];
      if (model === "common") {
        vals.push({ label: "共同 β", hr: P.common.hr, lo: P.common.lo, hi: P.common.hi,
                    book: { hr: P.book.hr, lo: P.book.lo, hi: P.book.hi } });
      } else {
        for (var i = 0; i < 5; i++) {
          vals.push({ label: labels[i], hr: P.hr[i], lo: P.lo[i], hi: P.hi[i],
                      book: { hr: Math.exp(P.book.beta[i]), lo: null, hi: null } });
        }
      }
      var n = vals.length;
      var LO = Math.log(0.18), HI = Math.log(2.1);
      var c = new Surv.Chart(host, {
        height: 90 + n * 42, xLabel: "风险比（对数刻度）", yLabel: "",
        xDomain: [LO, HI], yDomain: [0.4, n + 0.6],
        xTicks: 6, yTicks: n, yTickValues: vals.map(function (v, i) { return n - i; }),
        yFormat: function (v) { var i = Math.round(n - v); return (vals[i] ? vals[i].label : ""); },
        xFormat: function (v) { return Math.exp(v).toFixed(2); }
      });
      c.m.left = 92;
      c.setScales([LO, HI], [0.4, n + 0.6]).axes();
      c.vline(0, { color: "var(--ink-3)", dash: "4 4" });
      for (var k = 0; k < n; k++) {
        var y = n - k, v = vals[k];
        if (view !== "book") c.errorBar(Math.log(v.hr), Math.log(v.lo), Math.log(v.hi), y, { color: "var(--series-1)" });
        if (view !== "ours" && v.book.hr) {
          c.dots([[Math.log(v.book.hr), y - 0.16]], { color: "var(--series-2)", r: 4 });
        }
      }
      var out = [];
      if (model === "common") {
        out.push('<div>共同系数：HR <b>' + P.common.hr.toFixed(3) + '</b>，95% CI (' +
          P.common.lo.toFixed(3) + ', ' + P.common.hi.toFixed(3) + ')</div>');
        out.push('<div>原书：HR <b>' + P.book.hr.toFixed(2) + '</b>，95% CI (' +
          P.book.lo.toFixed(2) + ', ' + P.book.hi.toFixed(2) + ')</div>');
        out.push('<div>LR 检验（各层 β 相同）：本讲 <b>' + P.lr.toFixed(2) + '</b>（P = ' +
          P.lrP.toFixed(2) + '），原书 <b>' + P.book.lr.toFixed(2) + '</b>（P = ' + P.book.lrP.toFixed(2) + '）</div>');
      } else {
        out.push('<div>第 3 次与第 5 次及以后显著小于 1；第 2、4 次不显著。但 LR 检验 P = ' +
          P.lrP.toFixed(2) + '，<b>不能</b>据此说"效应随复发次数变化"。</div>');
        out.push('<div style="color:var(--ink-3)">书中的"≥5"行没有印置信区间，右图只画点估计。</div>');
      }
      readout.innerHTML = out.join("");
    }
    viewSel.addEventListener("change", draw);
    modelSel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

### 13.2.6 脆弱性扩展

AG 的"复发独立"假定可以用一个**随机效应**放松：

$$
h_i(t)=Y_i(t)\exp\{\beta'x_i(t)+u_i\}h_0(t),\qquad u_i\sim N(0,\sigma_u^2).
$$

$u_i$ 是第 $i$ 只大鼠的"易感程度"，对它自己的所有复发**相同**。$\sigma_u^2=0$ 就退回 AG；$\sigma_u^2>0$ 说明个体之间确有未被协变量解释的差异。

我们对大鼠数据拟合 gamma 脆弱性（`frailty(id, dist="gaussian")`）：

$$
\hat\beta=-0.779,\quad \mathrm{se}=0.211,\quad \hat\sigma_u^2=0.258,\quad \text{脆弱性检验 }P=0.0005 .
$$

原书：随机效应方差 **0.25**、HR **0.46**（0.31, 0.71）。我们：$\hat\sigma_u^2=0.258$、HR $=e^{-0.7795}=0.459$（0.303, 0.694）。**两项都对上了**。

> **教学补充（脆弱性与三明治的区别）**：两者都处理个体内相关，但目标不同。三明治方差**不估计**相关有多大，只把标准误修正到"允许任意相关"；脆弱性模型**显式估计** $\sigma_u^2$，还能给出个体层面的预测。代价是脆弱性模型对 $u_i$ 的分布形式敏感（gamma、lognormal、inverse Gaussian 给的结果略有不同），而且 $\hat\beta$ 的解释变成"条件于 $u_i$ 的 HR"，与边际 HR 不是一回事（第 10 章）。Collett 的建议是：**两者都拟合，看结论是否一致**。本例中 HR 0.442（三明治）与 0.459（脆弱性）几乎一样，说明结论稳健。

### 13.2.7 选哪个模型

三句话的判断规则：

1. **只关心"总复发率降了多少"** → AG。系数好解释，样本量利用最充分。**必须**用三明治方差或脆弱性。
2. **关心"效应是否随复发次数变化"** → PWP。它允许基线随次数变，也允许系数随次数变；条件风险集的解释最自然。Collett 称它是"供一般使用而言最令人满意的模型"。
3. **事件是不同类型、不是同一事件反复发生** → 不要用 AG/PWP，用 13.3 的 WLW。

还有一条实践规则：**永远先跑首次事件分析**。它是 PWP 第 1 层的特例，也是最好的数据整理检查——如果首次事件的 HR 与 PWP 第 1 层对不上，数据一定整理错了。

---

## 13.3 多种事件：WLW 模型

### 13.3.1 与复发事件的区别

复发事件有**天然的时间顺序**：第 1 次、第 2 次、第 3 次，次序不会颠倒。多种事件（multiple events）没有这个性质。一名肝病患者可能先出现腹水、再出现静脉曲张，另一名患者可能反过来；有人先做了移植再死亡，有人没等到移植就死亡。每个事件**至多发生一次**，但事件之间**不构成次序**。

这就带来一个根本区别：对复发事件，"第 $j$ 次"是一个有意义的标签；对多种事件，"第 $j$ 个事件"只在**按类型编号**时才有意义，与发生先后无关。

WLW 模型的处理办法是：**给每种事件类型一个层**，共 $r$ 层（$r$ = 事件类型数），每层有自己的基线 $h_{0j}(t)$ 和系数 $\beta_j$：

$$
h_{ij}(t)=Y_{ij}(t)\exp\{\beta_j'x_i(t)\}h_{0j}(t),
$$

其中

$$
Y_{ij}(t)=1\ \text{当且仅当个体 } i \text{ 在 } t \text{ 仍在随访、且第 } j \text{ 类事件尚未发生}.
$$

### 13.3.2 与 PWP 的唯一差别

把 WLW 的 $Y_{ij}$ 与 PWP 的 $Y_{ij}$ 并排看：

| | PWP | WLW |
|:---|:---|:---|
| $Y_{ij}(t)=1$ 的条件 | 已发生第 $1,\dots,j-1$ 次复发 | 第 $j$ 类事件**尚未**发生 |
| 一个只发生过 1 次事件的人 | 只对第 2 次复发有风险 | 对第 2、3、4、5 类事件**都**有风险 |
| 时间原点 | 每次复发的起点（日历时间或 gap time） | **统一的随访起点** |
| 模型性质 | 条件模型 | **边际模型** |

一句话：**PWP 问"已经复发过 $j-1$ 次的人，下一次的风险是多少"；WLW 问"如果把这个事件单独拿出来看，它的风险是多少"。**

正因为 WLW 让一个只发生过局部复发的人同时"有风险"发生腋窝复发、远处复发、第二肿瘤、死亡——即使他实际上不可能再发生"第一次局部复发"——它的风险集在**复发事件**场景下是自相矛盾的。这就是 13.3.4 节要讲的争议。

### 13.3.3 例 13.3　他莫昔芬临床试验

**背景**。1992 年启动的多中心试验，入组 50 岁及以上、因直径 $\le5$ cm 的浸润性腺癌接受保乳手术的女性。随机分为：他莫昔芬（20 mg/日，共 5 年）**加**乳腺放疗，或**单用**他莫昔芬。本例用其中一个中心的 320 + 321 = **641** 名女性（Pintilie 2006 的数据）。

**五种事件**：局部复发（local relapse）、腋窝复发（axillary relapse）、远处复发（distant relapse）、第二恶性肿瘤（second malignancy）、死亡。每位患者有五个时间与五个指示变量；无事件者在最后已知存活日删失。

**数据重排**。虽然没有患者经历五种事件中的三种以上，重排后的数据库仍对每位患者有**五行**——五种事件各一行。表 13.6 给了四位患者（0、1、2、3 个事件），表 13.7 是重排后的样子。注意第 349 号患者：局部复发 949 天、腋窝复发 2117 天、远处复发 2775 天，三个事件时间**递增**；而第 2 号患者只有一个远处复发（493 天），其余四行都是删失。

**拟合**。按 `Event` 分层的 Cox 模型，每层系数不同（即 `Event` 与所有协变量的交互），校正 Age、Size、Hist、HR、Hb、ANdis，用稳健方差。

**表 13.8 的结果**（治疗 = 单用他莫昔芬，对照 = 他莫昔芬 + 放疗）：

<div class="table-wrap">

| 事件 | HR | $P$ | 95% CI |
|:---|---:|---:|:---|
| 1 局部复发 | **10.30** | $<0.001$ | (3.68, 28.82) |
| 2 腋窝复发 | 3.14 | 0.092 | (0.83, 11.91) |
| 3 远处复发 | 0.84 | 0.588 | (0.45, 1.57) |
| 4 第二恶性肿瘤 | 1.19 | 0.502 | (0.72, 1.98) |
| 5 死亡 | 0.79 | 0.416 | (0.45, 1.39) |

</div>

**怎么读**：

- **局部复发**：不加放疗使风险增至 **10.3 倍**，高度显著。这是放疗最直接的作用部位，符合生物学预期；
- **腋窝复发**：3.14 倍，$P=0.092$，在 10% 水平上"有一些证据"。注意 $P>0.05$，不能按 5% 水平宣称显著；
- **远处复发、第二肿瘤、死亡**：HR 都接近 1 且不显著。**没有证据**表明加放疗改变了这些结局——但这是"没有证据"，不是"证明没有作用"。CI 的上限（1.57、1.98、1.39）仍允许中等程度的危害或获益；
- **死亡 HR 0.79**：点估计偏向"加放疗有益"，但不显著。若试验的主要终点是总生存，这个样本量不足以检出这个量级的差异。

> **教学补充（为什么这五个 HR 不能直接比较）**：它们来自**同一个模型的不同层**，各自有自己的基线风险，因此 10.30 与 0.84 不是"同一把尺子"上的两个数。它们的**统计显著性**可以比较（都是 Wald 检验），但**效应大小**不能直接相减或相除。想比较"放疗对哪种事件作用更大"，需要额外的检验（例如约束 $\beta_1=\beta_3$ 后看 $-2\log\hat L$ 的变化）。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 13.4　WLW 与 PWP 的风险集：一个只发生过 1 次事件的人</p>
    <p class="viz-sub">横轴是随访时间。拖动"事件时间"滑杆，看同一个人在不同模型下对"第 2 次事件"和"第 3 类事件"是否处于风险中。深色条 = 处于风险，浅色 = 不在风险。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:260px">
        <label for="rs-t">首次事件时间（天）</label>
        <input type="range" id="rs-t" min="20" max="200" step="10" value="100">
        <output id="rs-t-val">100 天</output>
      </div>
      <div class="ctl">
        <label for="rs-end">随访终点（天）</label>
        <select id="rs-end">
          <option value="300" selected>300</option>
          <option value="365">365</option>
          <option value="500">500</option>
        </select>
      </div>
    </div>
    <div id="rs-chart"></div>
    <div class="viz-legend" style="margin-top:8px">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>处于风险（Y = 1）</span>
      <span class="item"><span class="swatch" style="background:var(--line-soft)"></span>不在风险（Y = 0）</span>
    </div>
    <div class="viz-readout" id="rs-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("rs-chart");
    if (!host) return;
    var slider = document.getElementById("rs-t");
    var sliderOut = document.getElementById("rs-t-val");
    var endSel = document.getElementById("rs-end");
    var readout = document.getElementById("rs-readout");

    function draw() {
      var te = +slider.value, T = +endSel.value;
      sliderOut.textContent = te + " 天";
      host.innerHTML = "";
      // 5 行：PWP 第2次、PWP 第3次、WLW 第2类、WLW 第3类、WLW 第1类
      var rows = [
        { label: "PWP：第 2 次复发", on: [[te, T]], note: "要求已发生第 1 次" },
        { label: "PWP：第 3 次复发", on: [], note: "要求已发生第 2 次（本例从未发生）" },
        { label: "WLW：第 1 类事件", on: [[0, te]], note: "第 1 类事件发生前" },
        { label: "WLW：第 2 类事件", on: [[0, T]], note: "第 2 类事件未发生 → 全程在风险" },
        { label: "WLW：第 3 类事件", on: [[0, T]], note: "第 3 类事件未发生 → 全程在风险" }
      ];
      var n = rows.length;
      var c = new Surv.Chart(host, {
        height: 80 + n * 46, xLabel: "随访时间（天）", yLabel: "",
        xDomain: [0, T], yDomain: [0.4, n + 0.6], xTicks: 6, yTicks: n,
        yTickValues: rows.map(function (r, i) { return n - i; }),
        yFormat: function (v) { var i = Math.round(n - v); return rows[i] ? rows[i].label : ""; },
        xFormat: function (v) { return v.toFixed(0); }
      });
      c.m.left = 132;
      c.setScales([0, T], [0.4, n + 0.6]).axes();
      rows.forEach(function (r, i) {
        var y = n - i;
        c.rect(0, y - 0.16, T, 0.32, { color: "var(--line-soft)", opacity: 0.45 });
        r.on.forEach(function (seg) {
          var a = seg[0], b = seg[1];
          if (b > a) c.rect(a, y - 0.16, b - a, 0.32, { color: "var(--series-1)", opacity: 0.9, radius: 2 });
        });
      });
      c.vline(te, { color: "var(--series-2)", dash: "4 4", label: "首次事件" });
      readout.innerHTML =
        '<div>首次事件发生在 <b>' + te + '</b> 天，随访到 <b>' + T + '</b> 天。</div>' +
        '<div>PWP 只让他在 <b>' + te + '–' + T + '</b> 天这一段对"第 2 次"有风险；对"第 3 次"<b>全程无风险</b>。</div>' +
        '<div>WLW 让他对第 2、3 类事件<b>从 0 到 ' + T + ' 全程</b>都有风险，尽管第 1 类事件已经发生。</div>' +
        '<div style="color:var(--ink-3)">这就是 WLW 用在复发事件上"风险集自相矛盾"的字面含义。</div>';
    }
    slider.addEventListener("input", draw);
    endSel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

### 13.3.4 争议：WLW 能不能用于复发事件

WLW 最初是为**复发事件**提出的（Wei, Lin & Weissfeld 1989）。争议在于它的风险集定义：一个人只复发过一次，却同时"有风险"发生第 2、3、4、5 次复发。这些风险集**互相重叠**，得到的 $\hat\beta_j$ 不再对应任何一个可解释的条件风险。

Kelly & Lim (2000) 仔细比较了各种复发事件模型，结论是 **WLW 不适合复发事件**。Metcalfe & Thompson (2007) 给出了正反两方的论据。Collett 的立场（13.3.1 节末）是折中的：**只在"各事件的时间自然从同一时间原点起算"时使用 WLW**——也就是多种事件的场景。

> **作者的观点**：Collett 明确写道，由于这种不一致性，"仅建议在那些把各事件的时间自然地视为从同一时间原点起算的情形下使用该模型"。这句话是本章对 WLW 的最终判决。

### 13.3.5 实现要点

- **数据**：每位患者 $r$ 行（$r$ = 事件类型数）。每行给出该类事件的时间与状态；未发生该类事件者，时间为删失时间；
- **分层**：`strata(Event)`；
- **系数随事件变**：加 `Event` 与协变量的交互，或对每个 `Event` 分别拟合（后者不能共享信息，效率低）；
- **方差**：`cluster(id)`。同一位患者的 $r$ 行显然相关（共享协变量、共享随访史），必须用三明治方差；
- **基线成比例**：可加一个 `Event` 主效应把各层基线约束成比例（类似 PWP 的 $\zeta_j$），再用 $-2\log\hat L$ 检验；
- **脆弱性**：也可加 `frailty(id)`，显式建模同一患者各事件时间的相关。

R 的写法：

```r
# 宽数据 -> 长数据
long <- reshape(dat, varying = list(c("Lsurv","Asurv","Dsurv","Msurv","Tsurv"),
                                    c("Ls","As","Ds","Ms","Ts")),
                v.names = c("time","status"), timevar = "Event",
                times = 1:5, direction = "long")
fit <- coxph(Surv(time, status) ~ (Age + Size + Hist + HR + Hb + ANdis) * factor(Event) +
               strata(Event), data = long, cluster = id)
```

> **注意**：`(协变量) * factor(Event)` 会同时产生主效应与交互；由于 `strata(Event)` 已经吸收了事件类型的主效应，`factor(Event)` 的主效应会被吸收，只剩交互——这正是 WLW 想要的"每类事件一套系数"。

---

## 13.4 事件史分析：多状态模型

### 13.4.1 从"终点"到"状态"

前面两节把"事件"看成孤立的点。事件史（event history）把它们看成**状态之间的转移**：

- 两状态模型（图 13.3）：存活 → 死亡，转移率 $h(t)$。这就是普通的生存分析；
- 四状态模型（图 13.4，移植患者）：移植（T）→ 移植物衰竭（F）→ 再次移植（R）→ 死亡（D）。可能的转移有 $T\to D$、$T\to F$、$F\to R$、$F\to D$、$R\to D$ 五条。

注意 $h_{TD}(t)$、$h_{FD}(t)$、$h_{RD}(t)$ **都表示死亡风险**，但取值可以完全不同——因为它们以"患者处于哪个状态"为条件。这正是多状态模型的价值：**同一个终点，在不同状态下可以有不同的风险**。

### 13.4.2 转移率模型

对从状态 $j$ 到状态 $k$ 的转移，模型是

$$
h_{ijk}(t)=Y_{ijk}(t)\exp\{\beta_{jk}'x_i\}h_{0jk}(t),
$$

其中 $Y_{ijk}(t)=1$ 当且仅当个体 $i$ 在 $t$ 处于状态 $j$、且面临进入状态 $k$ 的风险。**这是本章所有模型的一般形式**：AG、PWP、WLW 都是它在特定 $Y$ 定义下的特例。

**拟合方法**：把每位患者的随访史拆成"每种可能转移一行"，每行给出：

- `Start`：进入状态 $j$ 的时间；
- `Stop`：离开状态 $j$ 的时间（发生转移、删失、或随访结束）；
- `status`：1 如果发生了 $j\to k$ 转移，0 否则；
- `trans`：转移类型的标签（$1\to2$、$1\to3$、$2\to3$）。

然后跑 `coxph(Surv(Start,Stop,status) ~ x + strata(trans))`。**每种转移有自己的基线，这就是"按转移分层"**。

### 13.4.3 例 13.4　骨髓移植后的三状态模型

**数据**。EBMT 登记库中 2204 名白血病患者（Putter, Fiocco & Geskus 2007）。三个状态：

- 状态 1：移植后（血小板未恢复）；
- 状态 2：血小板恢复；
- 状态 3：复发或死亡。

三条转移：$1\to2$（血小板恢复）、$1\to3$（未恢复即复发/死亡）、$2\to3$（恢复后复发/死亡）。

**事件计数**（这是理解数据整理的关键）：

- 1169 人实现血小板恢复；
- 458 人在恢复前复发或死亡；
- 383 人在恢复后复发或死亡；
- **152 人已复发但仍继续观察血小板恢复**（表 13.9 的第 10、18、20 号患者）。

最后这 152 人怎么处理？图 13.5 的模型**不允许**从"复发/死亡"回到"血小板恢复"，所以他们的血小板恢复时间在**复发时刻删失**。这不是普通删失，而是**由模型结构决定的删失**——如果模型允许 $3\to2$ 转移，这 152 人就会贡献一条 $3\to2$ 的记录。

**数据格式**。表 13.10 给出前 10 位患者的重排结果。以第 10 号患者（CML，>40 岁，未匹配，无 T 细胞去除，Ptime=1102 删失，RDtime=338 事件）为例：

<div class="table-wrap">

| 转移 | Start | Stop | 状态 |
|:---|---:|---:|---:|
| $1\to2$ | 0 | 338 | 0 |
| $1\to3$ | 0 | 338 | 1 |
| $2\to3$ | — | — | 无此行 |

</div>

他的血小板恢复时间 1102 在**复发时刻 338** 被删失（所以 $1\to2$ 行的 Stop 是 338 而不是 1102）；他在 338 天复发，所以 $1\to3$ 行 status=1；他从未进入状态 2，所以**没有** $2\to3$ 行。

对比第 9 号患者（Ptime=1264 删失，RDtime=1264 删失）：$1\to2$ 行是 $(0,1264]$、status 0；$1\to3$ 行是 $(0,1264]$、status 0；没有 $2\to3$ 行。

对比第 1 号患者（Ptime=23 事件，RDtime=744 删失）：$1\to2$ 行 $(0,23]$、status 1；$1\to3$ 行 $(0,23]$、status 0（他在 23 天进入状态 2，故在状态 1 期间未发生 $1\to3$）；$2\to3$ 行 $(23,744]$、status 0。

**关键点**：$1\to3$ 行的 Stop 是**离开状态 1 的时间**（无论是因为 $1\to2$ 还是 $1\to3$），不是随访终点。第 1 号患者的 $1\to3$ 行只到 23 天——因为 23 天之后他就不在状态 1 了，不可能再发生 $1\to3$。

**模型选择**。先拟合全交互模型（Leukaemia、Age、Match、Tcell 各自与转移类型交互），用 $-2\log\hat L$ 逐步简化：

1. Tcell 与 Match 的交互不显著 → 去掉；
2. Match 的主效应不显著 → 去掉；
3. 保留：Leukaemia、Age、Tcell 主效应 + Leukaemia×Transition + Age×Transition。

**表 13.11 的结果**（HR 与 95% CI）：

<div class="table-wrap">

| 因素 | 转移 $1\to2$ | 转移 $1\to3$ | 转移 $2\to3$ |
|:---|:---|:---|:---|
| **白血病** | | | |
| AML | 1.00 | 1.00 | 1.00 |
| ALL | 0.96 (0.83, 1.11) | 1.29 (0.98, 1.69) | 1.16 (0.86, 1.56) |
| CML | **0.74 (0.65, 0.85)** | 1.02 (0.82, 1.26) | **1.31 (1.04, 1.64)** |
| **年龄** | | | |
| $\le20$ | 1.00 | 1.00 | 1.00 |
| 21–40 | **0.86 (0.74, 0.99)** | 1.29 (0.96, 1.72) | 1.02 (0.76, 1.38) |
| $>40$ | 0.92 (0.78, 1.08) | **1.69 (1.25, 2.29)** | **1.68 (1.23, 2.30)** |
| **T 细胞去除** | | | |
| 否 | 1.00 | 1.00 | 1.00 |
| 是 | **1.42 (1.27, 1.59)** | **1.42 (1.27, 1.59)** | **1.42 (1.27, 1.59)** |

</div>

**逐条读**：

- **CML**：血小板恢复速率是 AML 的 0.74 倍（慢 26%），恢复后复发/死亡风险是 1.31 倍（高 31%）。两个 CI 都不含 1；
- **ALL**：恢复前复发/死亡 1.29 倍，CI (0.98, 1.69) 刚好含 1，边缘；
- **年龄 21–40**：恢复速率 0.86（慢 14%），显著；
- **年龄 >40**：恢复前 1.69 倍、恢复后 1.68 倍，都显著——高龄在两个状态下都更危险；
- **T 细胞去除**：三条转移**共用**一个 1.42，因为交互被检验掉了。这是模型简化的结果，不是先验假定。

**基线曲线**。图 13.6 是三条基线累积风险（$\le20$ 岁、AML、无 T 细胞去除），图 13.7 是对应的累积发病率。要点：**$1\to2$ 的累积风险远高于另外两条**——血小板恢复发生得比复发/死亡快得多。图 13.7 中，基线组一年的"从任一状态复发/死亡"的累积发病率约为血小板恢复的 **1/3**。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 13.5　三状态模型的结构与风险集</p>
    <p class="viz-sub">点击三条转移之一，看它在数据里对应哪些行、风险集包含谁。右侧是表 13.11 中该类转移的 HR 汇总。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ms-trans">转移</label>
        <select id="ms-trans">
          <option value="12" selected>1→2　血小板恢复</option>
          <option value="13">1→3　恢复前复发/死亡</option>
          <option value="23">2→3　恢复后复发/死亡</option>
        </select>
      </div>
    </div>
    <div id="ms-chart"></div>
    <div class="viz-readout" id="ms-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ms-chart");
    if (!host) return;
    var sel = document.getElementById("ms-trans");
    var readout = document.getElementById("ms-readout");
    var INFO = {
      "12": {
        rows: "每位患者 1 行：Start = 0，Stop = min(血小板恢复时间, 复发时间, 删失时间)",
        risk: "所有仍在状态 1（移植后、血小板未恢复）的患者",
        n: "2204 人全部入风险集；1169 人发生该转移",
        hr: "CML 0.74 (0.65, 0.85)；21–40 岁 0.86 (0.74, 0.99)；Tcell 1.42 (1.27, 1.59)"
      },
      "13": {
        rows: "每位患者 1 行：Start = 0，Stop = 离开状态 1 的时间（发生 1→3 或 1→2 或删失）",
        risk: "所有仍在状态 1 的患者；一旦进入状态 2 即移出",
        n: "2204 人全部入风险集；458 人发生该转移",
        hr: "ALL 1.29 (0.98, 1.69)；>40 岁 1.69 (1.25, 2.29)；Tcell 1.42 (1.27, 1.59)"
      },
      "23": {
        rows: "仅血小板恢复者 1 行：Start = 恢复时间，Stop = 复发/死亡/删失时间",
        risk: "只有已进入状态 2 的患者；未恢复者不在风险集",
        n: "1169 人入风险集；383 人发生该转移",
        hr: "CML 1.31 (1.04, 1.64)；>40 岁 1.68 (1.23, 2.30)；Tcell 1.42 (1.27, 1.59)"
      }
    };
    function draw() {
      var key = sel.value, info = INFO[key];
      host.innerHTML = "";
      var c = new Surv.Chart(host, {
        height: 230, xDomain: [0, 10], yDomain: [0, 10],
        xTickValues: [], yTickValues: [],
        xLabel: "", yLabel: ""
      });
      c.setScales([0, 10], [0, 10]).axes();
      function node(x, y, label, sub, color) {
        c.rect(x - 0.9, y - 0.7, 1.8, 1.4, { color: color, opacity: 0.16, radius: 8 });
        var svg = c.svg;
        var g = document.createElementNS("http://www.w3.org/2000/svg", "g");
        svg.appendChild(g);
        var t1 = document.createElementNS("http://www.w3.org/2000/svg", "text");
        t1.setAttribute("x", c.x(x)); t1.setAttribute("y", c.y(y) + 2);
        t1.setAttribute("text-anchor", "middle");
        t1.setAttribute("style", "font-size:13px;font-weight:650;fill:var(--ink)");
        t1.textContent = label; g.appendChild(t1);
        var t2 = document.createElementNS("http://www.w3.org/2000/svg", "text");
        t2.setAttribute("x", c.x(x)); t2.setAttribute("y", c.y(y) + 18);
        t2.setAttribute("text-anchor", "middle");
        t2.setAttribute("style", "font-size:10.5px;fill:var(--ink-3)");
        t2.textContent = sub; g.appendChild(t2);
      }
      node(2, 6, "状态 1", "移植后", "var(--series-1)");
      node(6, 8.2, "状态 2", "血小板恢复", "var(--series-3)");
      node(8.4, 3.4, "状态 3", "复发或死亡", "var(--series-2)");

      function arrow(x1, y1, x2, y2, label, active, curve) {
        var svg = c.svg;
        var p = document.createElementNS("http://www.w3.org/2000/svg", "path");
        var mx = (x1 + x2) / 2 + (curve || 0), my = (y1 + y2) / 2 - 0.4;
        p.setAttribute("d", "M " + c.x(x1) + " " + c.y(y1) + " Q " + c.x(mx) + " " + c.y(my) + " " + c.x(x2) + " " + c.y(y2));
        p.setAttribute("fill", "none");
        p.setAttribute("stroke", active ? "var(--series-1)" : "var(--line-strong)");
        p.setAttribute("stroke-width", active ? 3 : 1.2);
        p.setAttribute("marker-end", "url(#arrowhead)");
        svg.appendChild(p);
        var t = document.createElementNS("http://www.w3.org/2000/svg", "text");
        t.setAttribute("x", c.x(mx)); t.setAttribute("y", c.y(my) - 4);
        t.setAttribute("text-anchor", "middle");
        t.setAttribute("style", "font-size:11px;font-weight:600;fill:" + (active ? "var(--series-1)" : "var(--ink-3)"));
        t.textContent = label; svg.appendChild(t);
      }
      var defs = document.createElementNS("http://www.w3.org/2000/svg", "defs");
      defs.innerHTML = '<marker id="arrowhead" markerWidth="8" markerHeight="8" refX="6" refY="3" orient="auto"><path d="M0,0 L6,3 L0,6 Z" style="fill:var(--ink-3)"/></marker>';
      c.svg.insertBefore(defs, c.svg.firstChild);
      arrow(2.9, 6.3, 5.1, 7.9, "1→2", key === "12", 0.5);
      arrow(2.9, 5.7, 7.5, 3.9, "1→3", key === "13", 0);
      arrow(6.9, 7.6, 8.1, 4.2, "2→3", key === "23", -0.8);

      readout.innerHTML =
        '<div><b>数据行：</b>' + info.rows + '</div>' +
        '<div><b>风险集：</b>' + info.risk + '</div>' +
        '<div><b>规模：</b>' + info.n + '</div>' +
        '<div><b>主要 HR：</b>' + info.hr + '</div>';
    }
    sel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

### 13.4.4 多状态模型能回答什么

多状态模型的价值不只是"多几个 HR"，而是能回答**普通生存分析回答不了的问题**：

1. **状态特异的风险**：同一个协变量对"恢复"和"复发"的作用可以相反（CML 就是：恢复慢、复发快）；
2. **状态的分布随时间变化**：$t$ 时刻处于各状态的概率，可由转移率矩阵数值积分得到（Aalen–Johansen 在多状态下的推广）；
3. **干预的作用路径**：某治疗是"加快恢复"还是"降低恢复后的复发"，多状态模型能拆开；
4. **中间事件的中介效应**：$\beta_{12}$ 与 $\beta_{23}$ 合起来告诉你"治疗通过改变恢复速度间接影响生存"。

**代价**：模型结构（哪些转移允许、哪些不允许）是**先验假定**，数据不能检验。例 13.4 中"不允许 $3\to2$"就是这样一个假定——它决定了那 152 人的删失方式。

> **教学补充（多状态 vs 竞争风险）**：第 12 章的竞争风险是多状态模型的特例：所有竞争事件都是"吸收态"（一旦进入就不能离开），且只允许从初始状态出发。多状态模型允许**中间状态**和**往返**（例如 $T\to F\to R\to D$）。所以第 12 讲的 Aalen–Johansen 累积发病率，可以看成三状态模型 $1\to2$、$1\to3$ 的 $F_{13}(t)$。

---

## 13.5 本章小结与选型

把四个模型放在一张表里：

| 模型 | $Y$ 的定义 | 基线 | 系数 | 回答的问题 |
|:---|:---|:---|:---|:---|
| **Cox**（第 3 章） | 随访中 | $h_0(t)$ | $\beta$ | 一次事件的风险比 |
| **AG** | 随访中（事件后仍在） | $h_0(t)$ 共用 | $\beta$ 共用 | 总复发率 |
| **PWP** | 已发生 $j-1$ 次 | $h_{0j}(t)$ 分层 | $\beta_j$ 可约束 | 第 $j$ 次复发的条件风险 |
| **WLW** | 第 $j$ 类事件未发生 | $h_{0j}(t)$ 分层 | $\beta_j$ 可约束 | 第 $j$ 类事件的边际风险 |
| **多状态** | 处于状态 $j$、可进入 $k$ | $h_{0jk}(t)$ 分层 | $\beta_{jk}$ | 状态间转移率 |

**三条实践建议**：

1. **先画数据**。把每个个体的 $N_i(t)$ 路径画出来（教程图 13.1）。如果个体路径高度分散，AG 的"复发独立"假定可疑，必须用三明治方差或脆弱性；
2. **先跑首次事件**。它是 PWP 第 1 层的特例，也是数据整理的试金石；
3. **方差永远用三明治**。除非你确信个体内独立（几乎从不），`cluster(id)` 是默认选项。报告时同时给出模型型与稳健标准误，让读者看到差别。

---

## 练习

> 标注"书中"的题目答案可在原书对应例题中找到；标注"补充"的是教学扩展，答案需要自己推导或计算。

<div class="exercise">
<div class="ex-num">练习 13.1　书中，13.1 节</div>
<div>
写出计数过程强度的定义 (13.1)，并说明为什么 $Y_i(t)$ 必须是"可预测的"。如果允许 $Y_i(t)$ 依赖 $t$ 时刻之后的信息，偏似然 (13.2) 会出什么问题？
</div>
<details><summary>展开答案</summary>
<div>
(13.1)：$\lambda_i(t)=\frac{1}{\dd t}\P\{\dd N_i(t)=1\mid\mathcal H(t-)\}$，其中 $\mathcal H(t-)$ 是 $t$ 之前的全部历史。

**可预测性**：$Y_i(t)$ 的取值必须在 $t-$ 时刻已知。这不是技术洁癖，而是偏似然合法性的前提。

若 $Y_i(t)$ 依赖未来：分母 $\sum_l Y_l(t)\exp\{\beta'x_l(t)\}$ 就包含了 $t$ 之后的信息。后果有两个：

1. **偏似然不再是似然**。它的每一项不再是"给定风险集时，事件发生在 $i$ 的条件概率"，乘积也就没有概率意义；
2. **估计有偏且方差错误**。一个直观的例子：如果让"将在 $t$ 之后死亡的人"提前退出风险集，分母变小，风险比会被系统性放大。

这与第 8 讲时变协变量的"外部性"要求是同一件事：$x_i(t)$ 也必须在 $t-$ 已知。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.2　书中，例 13.1</div>
<div>
某患者存活 379 天，时变变量在 0、88、172、245、357 天测量。写出它的计数过程格式。如果该患者在 300 天被删失，格式如何变化？
</div>
<details><summary>展开答案</summary>
<div>
**379 天事件**（表 13.1）：

| $j$ | 区间 | $t_{j-1}$ | $t_j$ | $N(t_j)$ |
|---:|:---|---:|---:|---:|
| 1 | $(0,88]$ | 0 | 88 | 0 |
| 2 | $(88,172]$ | 88 | 172 | 0 |
| 3 | $(172,245]$ | 172 | 245 | 0 |
| 4 | $(245,357]$ | 245 | 357 | 0 |
| 5 | $(357,379]$ | 357 | 379 | 1 |

**300 天删失**：切点只到 245（因为 357 > 300，不再需要这一段），最后一段是 $(245,300]$，status = 0：

| $j$ | 区间 | $t_{j-1}$ | $t_j$ | $N(t_j)$ |
|---:|:---|---:|---:|---:|
| 1 | $(0,88]$ | 0 | 88 | 0 |
| 2 | $(88,172]$ | 88 | 172 | 0 |
| 3 | $(172,245]$ | 172 | 245 | 0 |
| 4 | $(245,300]$ | 245 | 300 | 0 |

**要点**：删失时刻本身也是一个切点；删失之后的测量不再进入数据。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.3　书中，13.1.4 节</div>
<div>
证明三明治方差可以写成 $D'D$，其中 $D=UI^{-1}$ 是 delta-beta 矩阵。并说明为什么复发事件必须用它。
</div>
<details><summary>展开答案</summary>
<div>
**推导**：

$$
I^{-1}AI^{-1}=I^{-1}(U'U)I^{-1}=(UI^{-1})'(UI^{-1})=D'D .
$$

第一步用了 $A=U'U$；第二步把 $I^{-1}$ 拆成 $I^{-1}$ 与 $I^{-1}$ 并注意 $I^{-1}$ 对称；第三步定义 $D=UI^{-1}$。

**为什么必须用**：普通 Cox 的模型型方差 $I^{-1}$ 是在"$n$ 个观测相互独立"下推出来的。复发事件里，同一个体的多次复发共享体质、遗传、暴露史，**不独立**。忽略相关会低估方差（标准误偏小、$P$ 值偏小、CI 偏窄）。

三明治方差把每个个体的得分**先加总**再取叉积，因此允许个体内任意相关结构，不需要为它建 parametric 模型。代价是它只在小样本下略保守（需要足够多的个体，而不是足够多的事件）。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.4　书中，例 13.2</div>
<div>
大鼠数据中，治疗组第 5 只大鼠的肿瘤时间是 70、74、85、92，随访到 122 天。写出它在 AG 与 PWP 下的计数过程格式，并说明两种格式的唯一差别。
</div>
<details><summary>展开答案</summary>
<div>
见 13.2.3 节的表 13.3。两种格式的**行完全相同**：

| 区间 | status | AG stratum | PWP stratum |
|:---|---:|---:|---:|
| $(0,70]$ | 1 | 1 | 1 |
| $(70,74]$ | 1 | 1 | 2 |
| $(74,85]$ | 1 | 1 | 3 |
| $(85,92]$ | 1 | 1 | 4 |
| $(92,122]$ | 0 | 1 | 5 |

**唯一差别是分层变量**。AG 全部在 stratum 1（共用基线、共用系数）；PWP 每段一层（各自基线）。

**含义**：AG 认为"第 5 次复发的风险"与"第 1 次"服从同一条基线；PWP 认为它们各有各的基线。这就是"AG 是总体模型、PWP 是条件模型"的具体表现。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.5　书中，表 13.4</div>
<div>
PWP 模型第 1 层的 $\hat\beta_1=-0.686$，与只分析首次事件得到的 $\hat\beta=-0.686$ 完全相同。这是巧合吗？如果不同，说明什么？
</div>
<details><summary>展开答案</summary>
<div>
**不是巧合，是必然**。

PWP 第 1 层的风险集是"所有尚未发生第 1 次复发的人"——也就是**所有仍在随访的人**，与普通 Cox 的风险集完全一样。第 1 层的偏似然因此就是首次事件的偏似然，最大化得到同一个 $\hat\beta$。

**如果不同**，说明数据整理有问题。常见原因：

1. 首次事件时间取错（例如把第二次事件当成了第一次）；
2. 删失记录被错误地分到了别的层；
3. 数据里混入了重复行；
4. 用了 gap time 而不是日历时间（第 1 层不受影响，但如果你以为第 1 层也变了，说明理解有误）。

**实践建议**：把"首次事件 $\hat\beta$ = PWP 第 1 层 $\hat\beta$"当成一条**断言**写进分析脚本，不成立就停下来查数据。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.6　书中，例 13.2</div>
<div>
AG 模型给出 $\hat\beta=-0.816$（稳健 se 0.198），HR 0.442。解释这个 HR 的含义。它和"首次事件的 HR 0.503"为什么不同？哪个更适合回答"治疗是否减少了肿瘤总发生数"？
</div>
<details><summary>展开答案</summary>
<div>
**HR 0.442 的含义**：在**任意时刻、任意一次复发**上，治疗组的肿瘤发生强度是对照组的 0.442 倍。注意它是**总体平均**的复发率比，不是"第 $j$ 次"的条件比。

**为什么与 0.503 不同**：

- 首次事件分析只用 46 个事件（48 只大鼠中 46 只有肿瘤），**丢弃了其余 166 个事件**；
- AG 用全部 212 个事件，且事件后个体仍留在风险集里，因此对"高复发者"给了更大的权重；
- 两个估计回答的**不是同一个问题**：0.503 是"首次肿瘤的风险比"，0.442 是"总复发率的比"。

**哪个更适合**："治疗是否减少了肿瘤总发生数" → **AG**。因为它的强度直接对应"期望肿瘤个数"，累积强度 $\hat H(t)$ 就是期望计数。首次事件分析只回答"是否推迟了第一个肿瘤"，不回答"总共少了几个"。

**注意**：AG 的 0.442 依赖"复发独立"假定。本例中脆弱性模型给出 0.459、$\hat\sigma_u^2=0.258$，与 0.442 很接近，说明结论稳健。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.7　书中，13.3.1 节</div>
<div>
WLW 与 PWP 的模型形式相同，都是 $h_{ij}(t)=Y_{ij}(t)\exp\{\beta_j'x_i\}h_{0j}(t)$。请指出两者 $Y_{ij}$ 的定义差别，并说明为什么这个差别使 WLW 不适合复发事件。
</div>
<details><summary>展开答案</summary>
<div>
**定义差别**：

- PWP：$Y_{ij}(t)=1$ 当且仅当**已发生第 $j-1$ 次**复发、且仍在随访；
- WLW：$Y_{ij}(t)=1$ 当且仅当**第 $j$ 类事件尚未发生**、且仍在随访。

**为什么 WLW 不适合复发事件**：设一个人只复发过 1 次。在 WLW 下，他对"第 2 次"有风险（合理），但对"第 3 次、第 4 次、第 5 次"**也有风险**——尽管他还没有发生第 2 次，按定义不可能发生第 3 次。这些风险集**互相重叠且逻辑上不可能**。

后果：$\hat\beta_3$ 不是"第 3 次复发的条件风险比"，而是"一个混合了'已发生 2 次'与'只发生 1 次'人群的边际比"。这个量没有清晰的临床解释。

**什么时候可以用**：多种事件（不同类型），且每类事件的时间自然从同一原点起算——例如他莫昔芬试验的五种事件。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.8　书中，例 13.3</div>
<div>
表 13.8 中局部复发的 HR 是 10.30（3.68, 28.82），死亡是 0.79（0.45, 1.39）。能否据此说"放疗对局部复发的作用远大于对死亡的作用"？还缺什么？
</div>
<details><summary>展开答案</summary>
<div>
**不能直接这样说**，理由有三：

1. **尺度不同**。两个 HR 来自不同层，各有自己的基线风险。HR 是**相对**量，10.30 与 0.79 不在同一把绝对尺子上；
2. **没有做正式检验**。要宣称"作用大小不同"，需要检验 $H_0:\beta_{\text{局部}}=\beta_{\text{死亡}}$。在 WLW 框架下这可通过对 $\beta$ 施加约束、比较 $-2\log\hat L$ 实现（类似 PWP 的共同系数检验）；
3. **终点不同、随访信息不同**。局部复发是"首次局部复发"，死亡是"全因死亡"；两者的事件数、删失模式都不同，精度也不同（CI 宽度：局部 3.68–28.82 很宽，死亡 0.45–1.39 相对窄）。

**可以说的**是："放疗显著降低了局部复发风险（HR 10.30，$P<0.001$），而对死亡没有检出显著作用（HR 0.79，$P=0.416$）。"这是两个**分别**的结论，不是大小的比较。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.9　书中，例 13.4</div>
<div>
表 13.9 的第 10 号患者：Ptime = 1102（删失），RDtime = 338（事件）。写出他的三行（或两行）计数过程记录，并解释为什么 Ptime 在 338 天删失而不是 1102 天。
</div>
<details><summary>展开答案</summary>
<div>
**记录**：

| 转移 | Start | Stop | status |
|:---|---:|---:|---:|
| $1\to2$ | 0 | 338 | 0 |
| $1\to3$ | 0 | 338 | 1 |
| $2\to3$ | — | — | 无此行 |

**为什么在 338 删失**：图 13.5 的模型**不允许** $3\to2$ 转移。患者在 338 天复发，进入状态 3（吸收态），此后不可能再进入状态 2。所以他的"血小板恢复"观测在 338 天终止——不是因为他被删失，而是因为**模型结构规定他不能再贡献 $1\to2$ 的信息**。

**如果模型允许 $3\to2$**（例如"复发后仍可能恢复"），就需要加一条 $3\to2$ 的记录：Start = 338，Stop = 1102 或随访终点。这就是多状态模型"结构决定数据"的含义。

**注意**：这 152 人（已复发但仍观察血小板恢复）在书中的处理正是如此。若不这样处理，$1\to2$ 的风险集会错误地包含已进入状态 3 的人。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.10　补充</div>
<div>
某研究比较两种药物对哮喘发作的预防作用，随访 1 年，记录每位患者的发作次数与时间。研究者 A 用 AG 模型，得到 HR 0.65（稳健 se 0.12）；研究者 B 用 PWP 模型，发现第 1 次发作 HR 0.70、第 2 次 0.62、第 3 次及以上 0.58，LR 检验 $P=0.31$。两人的结论是否矛盾？应该如何报告？
</div>
<details><summary>展开答案</summary>
<div>
**不矛盾**。

- A 的 0.65 是**总发作率**的比（任意时刻、任意一次发作的平均）；
- B 的三个数是**条件**风险比（第 $j$ 次发作，给定已发生 $j-1$ 次）；
- B 的 LR 检验 $P=0.31$ 说明**没有证据**表明三个 $\beta_j$ 不同。也就是说，B 的数据与"共同 HR"相容，而 B 的共同估计应当接近 A 的 0.65。

**报告方式**：

1. 主分析用 AG（或 PWP 共同系数），报告总发作率 HR 0.65（0.51, 0.83），并说明用了稳健方差；
2. 附上 PWP 的分层结果作为**敏感性分析**，说明"各次发作的 HR 无显著差异（LR $P=0.31$）"；
3. 明确说明"总发作率"与"第 $j$ 次发作"是两个不同的问题，不把 0.65 解释成"每次发作都降低 35%"以外的含义（虽然在本例中两者数值接近，但这是数据的结果，不是定义）。

**不能做的**：只报告 B 中"第 3 次及以上 0.58"并宣称"药物对反复发作效果更好"——LR 检验不支持这个结论。
</div>
</details>
</div>

---

## 英汉术语对照

| 英文 | 中文 | 说明 |
|---|---|---|
| counting process | 计数过程 | $N_i(t)$，到 $t$ 为止的事件数 |
| at-risk process | 处于风险中的过程 | $Y_i(t)$，0/1 |
| predictable | 可预测的 | $Y_i(t)$ 在 $t-$ 已知 |
| filtration | 滤过 | $\mathcal H(t-)$，$t$ 之前的全部历史 |
| intensity | 强度 | (13.1)，单位时间事件数的条件期望 |
| cumulative / integrated intensity | 累积强度 / 积分强度 | $\Lambda_i(t)=\E\{N_i(t)\}$ |
| multiplicative intensity model | 乘积强度模型 | $\lambda_i=Y_i\exp(\beta'x)\lambda_0$ |
| partial likelihood | 偏似然 | (13.2) |
| martingale | 鞅 | (13.3)，$\E\{M_i(t)\}=0$ |
| martingale residual | 鞅残差 | 第 4 章 (4.6) |
| counting process format | 计数过程格式 | $(Start,Stop,status]$ |
| robust / sandwich variance | 稳健方差 / 三明治方差 | $I^{-1}AI^{-1}$ |
| efficient score | 有效得分 | $U(\hat\beta)$ 的行 |
| score residual | 得分残差 | $r_{Ui}$ |
| delta-beta | delta-beta | $D=UI^{-1}$ 的行 |
| aggregate within individual | 个体内聚合 | 同一人的得分相加 |
| recurrent event | 复发事件 | 同一事件反复发生 |
| AG model | Andersen–Gill 模型 | (13.5) |
| PWP model | Prentice–Williams–Peterson 模型 | (13.6) |
| WLW model | Wei–Lin–Weissfeld 模型 | 多种事件的边际模型 |
| risk set | 风险集 | 由 $Y$ 定义 |
| conditional model | 条件模型 | PWP |
| marginal model | 边际模型 | WLW |
| gap time | 间隔时间 | 从上次事件起算 |
| calendar time | 日历时间 | 从研究起点起算 |
| frailty | 脆弱性 | 随机效应 $u_i$ |
| multiple events | 多种事件 | 不同类型，各至多一次 |
| event history | 事件史 | 状态转移序列 |
| multistate model | 多状态模型 | 转移率 $h_{ijk}(t)$ |
| transition rate | 转移率 | $j\to k$ 的风险 |
| absorbing state | 吸收态 | 进入后不能离开 |
| left truncation | 左截断 | 随访晚于时间原点开始 |
| baseline intensity | 基线强度 | $\lambda_0(t)$ 或 $h_{0jk}(t)$ |
| over-dispersion | 过度离散 | 个体间未解释的异质性 |

---

## 易错点

1. **把 $Y_i(t)$ 当成"是否发生事件"**。$Y_i(t)=1$ 表示"**仍处于风险**"，不是"已经发生"。AG 模型里发生过事件的人 $Y$ 仍然是 1。

2. **把强度当概率**。$\lambda_i(t)$ 是**速率**，可以大于 1；$\Lambda_i(t)$ 是**期望个数**，也可以大于 1（对照组 122 天是 7.0）。只有累积发病率 $1-S(t)$ 才是概率。

3. **忘了 $Y_i(t)$ 必须可预测**。用未来信息构造风险集会让偏似然失去意义（练习 13.1）。

4. **把 AG 的 HR 解释成"每次复发的效应"**。它是**总体平均**的复发率比。要说"第 $j$ 次"，得用 PWP。

5. **用 AG 却不用稳健方差**。这是本章最常见的错误。个体内相关会让模型型标准误偏小，$P$ 值偏乐观。`cluster(id)` 是默认选项，不是可选项。

6. **把 `cluster(id)` 当成"加了随机效应"**。`cluster()` 只改方差，不改变点估计，也不估计相关的大小。要估计 $\sigma_u^2$ 得用 `frailty()`。

7. **PWP 用了 gap time 却以为是日历时间**。Collett 用的是日历时间。两者在第 2 层及以后给出不同的 $\hat\beta$（本例 $-0.123$ vs $-0.190$）。报告时必须说清。

8. **PWP 的"≥5"层按字面合并基线**。书中的"five or more"如果理解成"合并成一层、共用一条基线"，会得到完全不同的 $-2\log\hat L$（1056 vs 813）。正确做法是**每次复发一条基线、系数约束为同一值**（见 13.2.5 的复现说明）。

9. **以为"逐层显著/不显著"就是"效应随次数变化"**。要看 LR 检验（本例 $P=0.37$）。逐层看会因多重比较而误导。

10. **WLW 用于复发事件**。风险集自相矛盾，系数无法解释。只在多种事件、统一时间原点时使用。

11. **WLW 忘了 `cluster(id)`**。同一位患者有 $r$ 行，显然相关。不加 `cluster()` 会严重低估标准误。

12. **把 WLW 各层的 HR 直接比较大小**。它们各有基线，不是同一把尺子（练习 13.8）。

13. **多状态模型里让"吸收态"的人继续留在风险集**。例 13.4 中，已复发者不能再贡献 $1\to2$ 的信息，其血小板恢复时间必须在复发时刻删失。

14. **把多状态模型的"结构"当成数据能检验的东西**。"不允许 $3\to2$"是假定，不是检验结果。

15. **把 $1\to3$ 行的 Stop 写成随访终点**。Stop 是**离开状态 1 的时间**——可能因为 $1\to2$、$1\to3$ 或删失。第 1 号患者只到 23 天。

16. **把累积强度曲线外推到观察期之后**。$t>122$ 后没有数据，曲线不再有意义。

17. **把三明治方差当"万能药"**。它修正方差，但不修正**偏倚**。如果 AG 的"复发独立"假定导致 $\hat\beta$ 本身有偏（例如复发会改变个体的易感性），三明治方差救不了点估计。

18. **忘记报告事件数**。复发事件分析里，"212 个事件、48 只大鼠"比"48 只大鼠"重要得多——有效样本量是**事件数**，不是个体数。

---

## 复习验收清单

- [ ] 我能写出 $N_i(t)$、$Y_i(t)$ 的定义，并解释"可预测"的含义；
- [ ] 我能写出强度 (13.1) 与累积强度 $\Lambda_i(t)=\E\{N_i(t)\}$；
- [ ] 我能写出乘积强度模型与偏似然 (13.2)，并说明它如何退化为 Cox 偏似然；
- [ ] 我能写出鞅 (13.3)，并说明它与第 4 章鞅残差的关系；
- [ ] 我能把一份 $(t_i,\delta_i)$ 数据改写成计数过程格式，并处理删失；
- [ ] 我能写出三明治方差并推导 $D'D$；
- [ ] 我能说明为什么个体内聚合是复发事件的标准做法；
- [ ] 我能写出 AG 模型 (13.5)，并说明它的三条假定；
- [ ] 我能复述例 13.2 的 AG 结果（$\hat\beta=-0.816$，稳健 se 0.198，HR 0.44），以及 45 天时 1 vs 2 个肿瘤；
- [ ] 我能写出 PWP 模型 (13.6)，并说明 $Y_{ij}$ 的定义；
- [ ] 我能解释为什么 PWP 第 1 层必须等于首次事件分析；
- [ ] 我能读懂表 13.4，并复述 LR 检验 $P=0.37$ 的含义；
- [ ] 我能写出 WLW 模型，并指出它与 PWP 的唯一差别；
- [ ] 我能说明 WLW 为什么不适合复发事件、适合什么场景；
- [ ] 我能复述例 13.3 的 10.30 / 3.14 / 0.84 / 1.19 / 0.79；
- [ ] 我能写出多状态转移率 $h_{ijk}(t)$，并说明如何按转移分层拟合；
- [ ] 我能解释例 13.4 中 152 人的删失处理；
- [ ] 我能复述表 13.11 中 CML、年龄 >40、Tcell 的主要 HR；
- [ ] 我能根据研究问题在 AG / PWP / WLW / 多状态之间做出选择，并说明理由；
- [ ] 我能识别本章至少 12 个易错点。

---

> **下一讲**：第 14 章处理一个更根本的问题——**删失本身是否携带信息**。本章的计数过程语言（尤其是 $Y_i(t)$ 与强度）正是第 14 章 IPCW 的基础：当删失依赖于预后时，$Y_i(t)$ 不再独立于事件过程，需要用逆概率加权把它"还原"成独立删失的情形。第 15 章则回到设计阶段，讨论"需要多少个事件"——那里的事件数公式，本质上是在为本章的偏似然估计量计算信息量。

<p class="muted">本讲依据 Collett《Modelling Survival Data in Medical Research》(4th ed.) 第 13 章编写。表 13.1、13.3、13.6、13.7、13.9、13.10、13.11 已与 PDF 原文（纸书 pp. 373–393）逐行核对；例 13.2 的 48 只大鼠数据完整收录于 <code>data/rat.csv</code>，AG / PWP / 脆弱性结果用 R 4.6.0 / survival 3.8.6 复算，复现细节与两处未完全复现的数值（AG 点估计 −0.816 vs 书中 −0.801；PWP ≥5 层 −0.888 vs −0.850）见 <code>code/chapter-13.R</code> 与 README。例 13.3 的 641 例原始数据、例 13.4 的 2204 例 EBMT 数据未公开，相关数值只讲结构、不核对。</p>
