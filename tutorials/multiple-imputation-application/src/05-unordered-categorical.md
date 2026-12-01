# 第 5 章　无序分类数据的多重填补

## 学习目标

读完这一讲，你应该能够：

1. 把单调模式下的 logistic 序贯填补推广到多项 logistic。
2. 写出多项 logit 的基准类别参数化与填补概率公式。
3. 说明为什么后续变量要把分类变量以 $M-1$ 个哑变量纳入。
4. 描述「导哑变量 → 多元正态填补 → 按哑变量大小归类」的流程。
5. 说出为什么分类变量不能先自适应取整再归类。
6. 解释哑变量法在多个分类变量下的过参数化风险，以及「组内协方差为零」的提议。
7. 写出最大指标模型的潜变量构造与归类规则。
8. 验证三类别、$\beta_{0,1}=\beta_{0,2}=0$ 时 $\pi=(0.375,0.375,0.25)$。
9. 描述最大指标模型的 MCMC 三步。
10. 写出连续 + 三水平分类的联合模型与条件正态抽签。
11. 说明条件化连续变量为什么会让潜变量之间产生相关。
12. 比较潜正态/最大指标与广义位置模型的结构差异。
13. 说出广义位置模型与 logistic/对数线性模型的相容性，以及多水平推广的困难。
14. 描述分类数据 FCS 的相容性结论：两者、三者、混合类型各自对应什么对数线性结构。
15. 说明分类数据完美预测更常见的原因，以及 Dirichlet 先验 / 潜变量区间约束两种补救。

## 先修检查

- **多项 logistic 回归**：基准类别、$M-1$ 组系数、softmax 概率。没学过的话，本讲 5.1 会给最小必需。
- **对数线性模型**：列联表的饱和模型、二向交互、比值比。第 5.5 节会用到。
- **潜正态与 probit**：第 4 讲 4.3 节。
- **多元正态条件分布**：第 2 讲附录 B。
- **Gibbs 与 MH**：第 2 讲附录 A、第 4 讲 4.3.4。

缺先修时，先记住三件事：**多项 logit 是「每个非基准类别一组系数」**、**最大指标是「谁最大就归谁」**、**分类变量的 FCS 只有在含全部交互时才与饱和对数线性模型一致**。

---

## 5.1 单调缺失数据

沿用 4.1 节的序贯填补。设 $j=2,\ldots,p$ 依次处理，$\mathbf Y_j$ 是第一个**无序分类**变量（$M$ 个水平）。把 logistic 回归换成多项 logistic 回归。

### 5.1.1 算法

1. 设 $Y_{i,j}$ 已观测的单位有 $n_j$ 个。构造 $\mathbf W=(\mathbf 1,\mathbf Y_1,\ldots,\mathbf Y_{j-1})$，行 $\mathbf w_i$。

2. 选 $m=1$ 为基准类别。令 $\pi_{i,j,m}=\Pr(Y_{i,j}=m)$。拟合
   $$
   \log\frac{\pi_{i,j,m}}{\pi_{i,j,1}}=\mathbf w_i^{\top}\boldsymbol\beta_{j,m},
   \qquad m=2,\ldots,M,
   \tag{5.1}
   $$
   得到 MLE $(\hat{\boldsymbol\beta}_{j,2},\ldots,\hat{\boldsymbol\beta}_{j,M})$ 与协方差 $\hat\Sigma_j$。

3. 抽签：

   (a) 从多元正态抽 $(\boldsymbol\beta_{j,2}^{*},\ldots,\boldsymbol\beta_{j,M}^{*})$，均值与协方差为 MLE 及其渐近协方差；

   (b) 对每个缺失的 $Y_{i,j}$，计算
   $$
   \pi_{i,j,m}^{*}=\frac{\exp(\mathbf w_i^{\top}\boldsymbol\beta_{j,m}^{*})}
   {1+\sum_{l=2}^{M}\exp(\mathbf w_i^{\top}\boldsymbol\beta_{j,l}^{*})},
   \quad m=2,\ldots,M,
   \qquad
   \pi_{i,j,1}^{*}=1-\sum_{m=2}^{M}\pi_{i,j,m}^{*},
   \tag{5.2}
   $$
   然后从多项分布 $\operatorname{Multinomial}(1;\pi_{i,j,1}^{*},\ldots,\pi_{i,j,M}^{*})$ 抽 $Y_{i,j}^{*}$。

对 $j=2,\ldots,p$ 走完一遍，得到一个完整数据集；重复得到 $K$ 个。

**后续变量**：当分类变量 $\mathbf Y_j$ 作为后面变量的协变量时，要把它展开成 $M-1$ 个哑变量，不能当成一个连续整数（否则会强加「类别 2 在类别 1 与 3 之间」的虚假顺序）。

### 5.1.2 完美预测更常见

类别数越多、分类变量越多，越容易出现某个单元格的某个 $\pi_{i,j,m}$ 被估成 0。第 4 章 4.6 节的完美预测问题在这里更严重。缓解办法：

- 在上下文允许时合并稀有类别；
- 使用 White 等（2010）的增广（可推广到多项情形）；
- 用惩罚或先验把概率推离 0/1。

## 5.2 分类数据的多元正态填补

与二元数据一样，可以把多元正态模型用于分类数据。设 $\mathbf Y_1$ 连续、$\mathbf Y_2$ 有 $M$ 个水平的分类变量。

### 5.2.1 哑变量法

Allison（2002）等人的做法：

1. 必要时重排类别，使**出现频次最高的类别**为 $m=1$（基准）。
2. 对 $m=2,\ldots,M$ 定义哑变量
   $$
   Z_{2,m}=1\{Y_2=m\}.
   $$
3. 把 $\mathbf Y_1,Z_{2,2},\ldots,Z_{2,M}$ 一起做多元正态填补（第 3 章 3.2）。
4. 填补后，由哑变量恢复分类：
   $$
   Y_2=\begin{cases}
   1,&\text{若所有 }Z_{2,m}<0.5,\\
   \arg\max_{m\ge2}Z_{2,m},&\text{否则}.
   \end{cases}
   \tag{5.4}
   $$

**不要先自适应取整再归类**：自适应取整是为二元变量设计的，对哑变量逐个取整会破坏「同一单位只有一个类别为 1」的约束，也可能打乱类别排序。

### 5.2.2 过参数化问题

哑变量法让每个哑变量的条件均值都是 $\mathbf Y_1$ 与其他所有哑变量的线性函数。若有多个分类变量、每个 $M\ge2$，参数会迅速膨胀：$k$ 个变量、每个 $M$ 水平，就有约 $k(M-1)$ 个哑变量，协方差矩阵是 $(k(M-1))\times(k(M-1))$。

一个自然的提议：**固定同一分类变量内部各哑变量之间的协方差为 0**，即
$$
\operatorname{Cov}(Z_{2,m},Z_{2,m'})=0,\qquad m\ne m'.
$$
这样每个分类变量内部不引入多余的相关结构，只保留「不同变量之间」的关联。书中指出这一做法尚未被大量研究，但二元数据的经验（4.7 节）提示它在实践中可接受。

## 5.3 最大指标模型

Aitchison 与 Bennett（1970）的**最大指标模型**（maximum indicant model）是哑变量法的自然发展，能与第 4 章的潜正态框架衔接。

### 5.3.1 三类别的情形

设 $Y_i\in\{1,2,3\}$。定义三个独立的潜正态「指标」：
$$
V_{i,m}\sim N(\alpha_m,0.5),\qquad m=1,2,3,
$$
方差固定为 0.5（也可固定为其他值）。规则：
$$
Y_i=m\iff V_{i,m}=\max(V_{i,1},V_{i,2},V_{i,3}).
\tag{5.5}
$$

实际不直接拟合 (5.5)，而是做变换。令
$$
Z_{i,m}=V_{i,m}-V_{i,3},\qquad m=1,2,
$$
则 $Y_i=3\iff Z_{i,1}\le0$ 且 $Z_{i,2}\le0$；$Y_i=1\iff Z_{i,1}>Z_{i,2}$ 且 $Z_{i,1}>0$；$Y_i=2\iff Z_{i,2}>Z_{i,1}$ 且 $Z_{i,2}>0$。

$(Z_{i,1},Z_{i,2})$ 服从二元正态，边际均值 $\beta_{0,1}=\alpha_1-\alpha_3$、$\beta_{0,2}=\alpha_2-\alpha_3$。参数多了一个（三个 $\alpha$ 只能定出两个差），所以只保留两个均值参数；实际中常把相关系数设为 0，简化计算。

### 5.3.2 一般 M 类

对 $Y_i\in\{1,\ldots,M\}$，定义 $M-1$ 个**相互独立**的潜正态
$$
Z_{i,m}\sim N(\beta_{0,m},1),\qquad m=1,\ldots,M-1,
$$
规则：
$$
Y_i=m\ (m<M)\iff Z_{i,m}>0\ \text{且}\ Z_{i,m}>Z_{i,l}\ \forall l\ne m,
\qquad
Y_i=M\iff Z_{i,m}<0\ \forall m.
\tag{5.7}
$$

有 $M-1$ 个参数 $\beta_{0,m}$ 定义 $M-1$ 个自由概率；它们与「$Y=M$」一起覆盖全部 $M$ 类，概率和为 1。

**手算核对**：三类别、$\beta_{0,1}=\beta_{0,2}=0$，$Z_1,Z_2$ 独立标准正态。

- $\pi_3=\Pr(Z_1<0\ \&\ Z_2<0)=0.5\times0.5=0.25$；
- 由对称性，$\Pr(Z_1>Z_2\ \&\ Z_1>0)=\Pr(Z_2>Z_1\ \&\ Z_2>0)$；
- 三者之和为 1，所以 $\pi_1=\pi_2=(1-0.25)/2=0.375$。

### 5.3.3 概率计算与 MCMC

给定 $\beta_{0,m}$ 后，$\pi_m$ 一般需要一维数值积分（高斯求积）；因为潜变量独立，只需一维。若同时有连续变量、要对连续变量条件化，潜变量之间会产生相关，计算更复杂。实践中通常直接用 MCMC。

**单变量 MCMC**（初始化 $\beta_{0,m}^0=0$）：

1. 对每个 $i$：
   (a) 抽提议 $\mathbf Z_i^{*}\sim N(\boldsymbol\beta_0^{r-1},\mathbf I)$；
   (b) 若 $Y_i=m<M$：要求 $Z_{i,m}^{*}>0$ 且 $Z_{i,m}^{*}>Z_{i,l}^{*}$；若 $Y_i=M$：要求所有 $Z_{i,m}^{*}<0$；满足则接受，否则重抽。
2. 计算 $\bar Z_m^{r}$，抽
   $$
   \beta_{0,m}^{r}\sim N(\bar Z_m^{r},1/n),\qquad m=1,\ldots,M-1.
   $$

缺失响应的单位：在第 1 步照常抽潜变量，然后按 (5.7) 归类填补。

与第 4 章有序数据的讨论一样，可以用逆累积分布函数直接抽、免去拒绝步骤，加快计算。

### 5.3.4 连续 + 三水平分类

设 $\mathbf Y_1$ 连续、$\mathbf Y_2$ 三水平无序分类。联合模型：
$$
\begin{pmatrix}\mathbf Y_{i,1}\\ Z_{i,2,1}\\ Z_{i,2,2}\end{pmatrix}
\sim N_3\left(
\begin{pmatrix}\beta_{0,1}\\ \beta_{0,2,1}\\ \beta_{0,2,2}\end{pmatrix},
\boldsymbol\Omega
\right),
\tag{5.8}
$$
约束：两个潜变量**边际不相关**、方差为 1。这样只有两个参数 $\beta_{0,2,1},\beta_{0,2,2}$ 定义两个自由概率，模型不过参数化。

**MCMC**：

1. 对每个 $i$：
   (a) 从给定 $Y_{i,1}$ 的条件二元正态（由 (5.8) 推出）抽提议 $(Z_{i,2,1}^{*},Z_{i,2,2}^{*})$；
   (b) 按 (5.7) 的符号/大小规则接受或重抽；
2. 给定 $\mathbf Y_1,\mathbf Z_{2,1}^{r},\mathbf Z_{2,2}^{r}$，在 (5.8) 的约束下逐元素 MH 更新 $\Omega$（同第 4 章 4.3.4）；
3. 计算 $\bar Y_1,\bar Z_{2,m}^{r}$，抽
   $$
   (\beta_{0,1}^{r},\beta_{0,2,1}^{r},\beta_{0,2,2}^{r})\sim
   N_3\left((\bar Y_1,\bar Z_{2,1}^{r},\bar Z_{2,2}^{r})^{\top},n^{-1}\Omega^{r}\right).
   $$

**缺失数据**：

- 分类 $Y_{i,2}$ 缺失：在步骤 1(a) 从条件正态抽 $(Z_{i,2,1},Z_{i,2,2})$，按 (5.7) 归类填补。
- 连续 $Y_{i,1}$ 缺失：先从边际二元正态抽 $(Z_{i,2,1},Z_{i,2,2})$，接受满足已观测 $Y_{i,2}=m$ 约束的值；再从给定这对潜变量的条件正态抽 $Y_{i,1}$。

### 5.3.5 统一性与局限

潜正态结构的吸引力在于**统一**：二元、有序、无序分类、连续都能放进同一个多元正态框架（第 9 章的多水平推广也靠它）。局限：

- 类别概率的计算相对困难（需数值积分或 MCMC）；
- 假定二元/分类观测来自潜正态的离散化，不含高阶关联；
- 完美预测时潜变量会发散，需要界约束。

## 5.4 广义位置模型

Olkin 与 Tate（1961）的**广义位置模型**（general location model）：

- 连续变量 $(Y_{i,1},Y_{i,2})$；
- 分类变量定义列联表的单元格 $g=1,\ldots,G$，概率 $\pi_g$；
- 给定单位属于单元格 $g$：
  $$
  (Y_{i,1},Y_{i,2})\mid g\sim N_2(\boldsymbol\mu_g,\boldsymbol\Sigma_g).
  \tag{5.10}
  $$

### 5.4.1 与潜正态模型的关键差别

(5.10) 允许**每个单元格**有不同的均值与协方差；潜正态模型用公共协方差矩阵，均值通过线性预测子随协变量变化。

- 若把 (5.10) 的协方差限制为各单元格相同，它就是**线性判别分析**模型。
- 组别特异的协方差在应用中很少是关键；潜正态模型可以通过在协方差模型中纳入协变量引入一定灵活性（Browne, 2006）。

### 5.4.2 优缺点

- **优点**：对分类变量可用饱和对数线性模型，对连续变量可按单元格拟合；与 logistic/对数线性实质模型**严格 congenial**（潜正态模型则不是）。
- **缺点**：参数多，通常要简化分类模型与连续模型；稀疏单元格不稳定；**多水平结构推广不自然**（若每层都要允许全部变量类型）。

### 案例 5.1　青少年队列研究（原书例 5.1）

YCS 研究（第 1 章例 1.2）的实质模型扩展为：GCSE 成绩（0–84）对队列、性别、父母社会分组、族裔的线性回归。

缺失情况：

- 主要是父母社会分组缺失；
- 族裔有少量缺失，但组别太多，填补极其耗时且无实际收益，因此只保留族裔完全观测的 54,872 个案例（表 5.1 给缺失模式）。

填补模型用潜正态 (5.11)：

- $Y_{i,1}$ = GCSE 成绩，$Y_{i,2}$ = 三水平父母社会分组；
- 队列、性别、族裔的哑变量作为**协变量**放进 $\mathbf X$（12 列：常数、4 个队列对比、性别、6 个族裔对比），而不是作为额外的分类响应。原因：完全观测的连续变量作为响应更省事，但分类变量作为响应需要拒绝抽样，计算更贵。
- REALCOM-impute：burn-in 1000，10 次填补，每次间隔 1000 次更新。

结果（表 5.2，原书只给定性结论）：完整记录 vs MI 的对比中，族裔系数变化最明显——黑人、巴基斯坦裔、孟加拉裔的估计进一步偏离原假设；孟加拉裔从完整记录的不显著变为 0.1% 水平显著。这与「缺失的关键预测变量是 GCSE 成绩与族裔」一致。

> 原书表 5.1/5.2 的具体数值未复制；本讲只转述定性结论。

## 5.5 分类数据的 FCS

### 5.5.1 算法

连续、二元、分类混合时，FCS 按 4.5 节进行，只是每个分类变量用**多项 logistic（或多项 probit）回归**，以所有其他变量为协变量。

**关键**：当 $M$ 水平分类变量作为预测变量进入其他回归时，必须用 $M-1$ 个哑变量，不能当成连续整数。

单调模式下，设定恰当的 FCS 收敛后与序贯回归填补给出相同的填补分布：补 $j>1$ 时，$j'>j$ 的变量总是缺失的，没有「被遗漏、可由 FCS 找回」的信息。

### 5.5.2 相容性：两个分类变量

设 $\mathbf Y_1,\mathbf Y_2$ 分别有 $L,M$ 个水平，列联表 $LM$ 个单元格，均值计数 $\mu_{l,m}$。饱和对数线性模型：
$$
\log\mu_{l,m}=\mu+\lambda_l^1+\lambda_m^2+\lambda_{l,m}^{12},
$$
约束 $\lambda_1^1=\lambda_1^2=\lambda_{1,\cdot}^{12}=\lambda_{\cdot,1}^{12}=0$。$\lambda_l^1$ 是 $\mathbf Y_2=1$ 时 $\mathbf Y_1$ 取 $l$ 对取 1 的对数几率；$\lambda_{l,m}^{12}$ 是 $(L-1)(M-1)$ 个对数比值比。

- $\mathbf Y_1$ 对 $\mathbf Y_2$（把 $\mathbf Y_2$ 作为 $M$ 水平分类协变量）做多项 logit：估计 $\lambda_l^1$ 与 $\lambda_{l,m}^{12}$；
- $\mathbf Y_2$ 对 $\mathbf Y_1$ 做多项 logit：估计 $\lambda_m^2$ 与同一组 $\lambda_{l,m}^{12}$。

两个模型**彼此相容**，填补数据与饱和对数线性模型 congenial。而且 $\mathbf Y_1\mid\mathbf Y_2$ 的回归不约束 $\mathbf Y_2$ 的边际分布——这正是 Hughes 等（2014）分离条件的类比。于是：先验适当时，Gibbs 拟合的饱和对数线性模型与「每个多项模型含分类协变量完整交互」的 FCS 一致。

### 5.5.3 三个分类变量

- 每个多项回归只把另外两个变量作为**主效应**（不加它们的交互）：FCS 对应对数线性模型中的**全部二向交互**，即「部分关联模型」——在调整第三个因素后估计任意两因素的比值比。
- 若要允许比值比随第三因素变化（对应**饱和**对数线性模型），每个填补模型都要纳入协变量的**完整交互**。第 6 章会展开。

### 5.5.4 连续 + 分类

与连续 + 二元（4.5.1）同理：

- 给定分类变量时，连续变量的条件均值是哑变量的线性函数；
- 给定连续变量时，分类变量的条件分布在 logistic 尺度上线性；
- 但连续变量的**边际分布**（混合分布）含有条件模型参数的信息，所以 FCS 不等价于联合模型的 MCMC。Hughes 等（2014）的模拟显示差异在实践中不太可能重要。

## 5.6 分类数据的完美预测

第 4 章 4.6 节的完美预测在分类数据中**更常见**：类别多，小概率类别多。

### 5.6.1 贝叶斯视角

- 二元：Beta(1,1) 先验把概率推离 0/1。
- 分类：对应的是 **Dirichlet 先验**，所有参数设为 1。

Dirichlet 先验可以正式纳入贝叶斯联合模型（Schafer 1997 第 7 章在广义位置模型下讨论过），但对最大指标模型（用潜正态拟合）很别扭。

### 5.6.2 潜变量的区间约束

一个简单、实践上等价的替代：把潜正态限制在
$$
[C,D]=[-3,4].
$$
**为什么不对称**：除最高类别外，类别概率由「对应潜变量为正**且大于所有其他潜变量**」定义；最高类别则由「所有潜变量为负」定义。两种事件对尾部的要求不同，所以区间不对称。

作为更新的一部分，可以用蒙特卡洛估计每个单位的边际或条件类别概率，检查完美预测是否临近。

### 5.6.3 FCS 的增广

FCS 下，只要软件能识别完美预测，就可以套用第 4 章 4.6.3 的增广（可推广到多项）。书中指出：除二元情形外，尚无模拟研究系统评估这些调整；但预期在类别较多时也令人满意。

## 5.7 软件

- **联合对数线性 / 广义位置模型**：Schafer 的 CAT（分类）与 MIX（分类 + 连续）独立软件，已移植到 R。
- **FCS**：Stata `mi impute chained`、R `mice`（`polyreg`、`polr` 等方法）。
- **最大指标 / 潜正态**：REALCOM-impute、R `jomo`。

## 5.8 讨论

三条路线的一致性：

- 所有方法都与**含二向交互的对数线性模型**一致；
- 都可以扩展为与**饱和对数线性模型**一致（FCS 需在每个回归中含完整交互）。

潜正态模型的取舍：

- 统一处理所有数据类型，天然推广到多水平（第 9 章）；
- 类别概率的估计相对困难，但这不影响填补本身；
- 不含高阶关联。

广义位置模型：

- 更一般（允许组别特异协方差），与 logistic/对数线性模型严格 congenial；
- 多水平推广不自然；参数多、稀疏时不稳定。

FCS：

- 分类 + 分类时，含完整交互的 FCS 等价于饱和对数线性模型的联合建模；
- 混合类型时，等价性不再正式成立，但实践中通常不成问题。

**下一步**：本章的填补模型都假定线性关系（在线性预测子/潜正态尺度上）。若关心**非线性关系与交互**，填进去的数据不会有这些结构；第 6 章处理。生存数据第 7 章，多水平第 9 章。

## 教学补充：三类「类别」不要混

1. **无序分类**：没有顺序，用多项 logit / 最大指标 / 哑变量。
2. **有序分类**：有顺序，用比例优势/比例 probit（第 4 章 4.3.8）。
3. **计数/二项**：$m$ 次试验的成功数，用二项模型或 arcsin 变换（第 4 章 4.3.7）。

把有序当无序会浪费信息、增加参数；把无序当有序会强加虚假顺序；把二项当二元会丢掉「次数」信息。判断标准是**类别之间是否可比大小**。

---

## 交互演示

### 图 5.1　多项 logit 的决策区域

```html
<div class="viz" data-viz id="viz-05-multi">
  <div class="viz-head">
    <p class="viz-title">图 5.1　三类别多项 logit 的决策区域</p>
    <p class="viz-sub">教学构造：基准类别 1，β₂=(β₀,₂, β₁,₂)、β₃=(β₀,₃, β₁,₃) 可调。三条曲线是 X 处三类的填补概率；竖线为当前 X。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v5-b02">β₀,₂ <output id="v5-b02-out">0.0</output></label>
        <input type="range" id="v5-b02" min="-2" max="2" step="0.1" value="0">
      </div>
      <div class="ctl">
        <label for="v5-b12">β₁,₂ <output id="v5-b12-out">1.0</output></label>
        <input type="range" id="v5-b12" min="-2" max="2" step="0.1" value="1">
      </div>
      <div class="ctl">
        <label for="v5-b03">β₀,₃ <output id="v5-b03-out">0.5</output></label>
        <input type="range" id="v5-b03" min="-2" max="2" step="0.1" value="0.5">
      </div>
      <div class="ctl">
        <label for="v5-b13">β₁,₃ <output id="v5-b13-out">-1.0</output></label>
        <input type="range" id="v5-b13" min="-2" max="2" step="0.1" value="-1">
      </div>
    </div>
    <div id="v5-multi-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v5-multi-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>类别 1（基准）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>类别 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>类别 3</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v5-multi-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var ids = ["v5-b02", "v5-b12", "v5-b03", "v5-b13"];
    var outs = ids.map(function (id) { return document.getElementById(id + "-out"); });
    var read = document.getElementById("v5-multi-readout");

    function probs(x, b) {
      var e2 = Math.exp(b[0] + b[1] * x);
      var e3 = Math.exp(b[2] + b[3] * x);
      var den = 1 + e2 + e3;
      return [1 / den, e2 / den, e3 / den];
    }

    function draw() {
      var b = ids.map(function (id) { return +document.getElementById(id).value; });
      ids.forEach(function (id, i) { outs[i].textContent = b[i].toFixed(1); });
      var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)"];
      var chart = new P.Chart(host, {
        height: 360,
        margin: { top: 20, right: 26, bottom: 50, left: 64 },
        xDomain: [-3, 3], yDomain: [0, 1],
        xLabel: "X", yLabel: "P(Y = m)"
      });
      chart.setScales().axes();
      var xs = P.linspace(-3, 3, 240);
      var pr = xs.map(function (x) { return probs(x, b); });
      for (var m = 0; m < 3; m++) {
        chart.line(xs.map(function (x, i) { return [x, pr[i][m]]; }),
                   { color: colors[m], width: 2.2 });
      }
      var x0 = 0.5;
      var p0 = probs(x0, b);
      chart.vline(x0, { color: "var(--ink-3)", dash: "2 4", opacity: 0.5 });
      read.innerHTML =
        "在 X = 0.5 处：π₁ = <b>" + p0[0].toFixed(3) + "</b>，π₂ = <b>" +
        p0[1].toFixed(3) + "</b>，π₃ = <b>" + p0[2].toFixed(3) + "</b>。" +
        "<br>三条曲线之和恒为 1；类别 1 的曲线是 1/(1+e₂+e₃)，不是简单的 logistic。" +
        "调整系数看哪一类在哪个 X 区间占优；这正是填补时每次抽签的依据。";
    }
    ids.forEach(function (id) {
      document.getElementById(id).addEventListener("input", draw);
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 三条概率曲线之和恒为 1；某类上升时，其余至少一类下降。
2. 基准类别的概率不是单调函数；它取决于两个指数项的相对大小。
3. 改变 $\beta_{1,2}$ 的符号，类别 2 占优的区间从右移到左；线性预测子越大的类别概率越高，但经过 softmax 后不是线性的。

### 图 5.2　最大指标模型的归类区域

```html
<div class="viz" data-viz id="viz-05-indicant">
  <div class="viz-head">
    <p class="viz-title">图 5.2　三类别最大指标模型的归类</p>
    <p class="viz-sub">教学构造：Z₁ ~ N(β₀,₁, 1)、Z₂ ~ N(β₀,₂, 1) 独立。归类规则：Z₁&gt;0 且 Z₁&gt;Z₂ → 类别 1；Z₂&gt;0 且 Z₂&gt;Z₁ → 类别 2；其余 → 类别 3。拖动两个均值看区域位置。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v5-m1">β₀,₁ <output id="v5-m1-out">0.0</output></label>
        <input type="range" id="v5-m1" min="-2" max="2" step="0.1" value="0">
      </div>
      <div class="ctl">
        <label for="v5-m2">β₀,₂ <output id="v5-m2-out">0.0</output></label>
        <input type="range" id="v5-m2" min="-2" max="2" step="0.1" value="0">
      </div>
    </div>
    <div id="v5-indicant-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v5-indicant-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>类别 1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>类别 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>类别 3</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v5-indicant-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var m1 = document.getElementById("v5-m1");
    var m2 = document.getElementById("v5-m2");
    var o1 = document.getElementById("v5-m1-out");
    var o2 = document.getElementById("v5-m2-out");
    var read = document.getElementById("v5-indicant-readout");

    function draw() {
      var b1 = +m1.value, b2 = +m2.value;
      o1.textContent = b1.toFixed(1);
      o2.textContent = b2.toFixed(1);
      var chart = new P.Chart(host, {
        height: 380,
        margin: { top: 20, right: 26, bottom: 50, left: 64 },
        xDomain: [-4, 4], yDomain: [-4, 4],
        xLabel: "Z₁", yLabel: "Z₂"
      });
      chart.setScales().axes();
      // 三个归类区域都是多边形，直接用 area 填充，避免网格接缝
      chart.area([[0, -4], [0, 0], [4, 4], [4, -4]],
                 { baseline: -4, color: "var(--series-1)", opacity: 0.22 });
      chart.area([[-4, 0], [-4, 4], [4, 4], [0, 0]],
                 { baseline: 0, color: "var(--series-2)", opacity: 0.22 });
      chart.area([[-4, -4], [-4, 0], [0, 0], [0, -4]],
                 { baseline: -4, color: "var(--series-3)", opacity: 0.22 });
      chart.line([[-4, 0], [4, 0]], { color: "var(--ink-2)", width: 1.2 });
      chart.line([[0, -4], [0, 4]], { color: "var(--ink-2)", width: 1.2 });
      chart.line([[-4, -4], [4, 4]], { color: "var(--ink-2)", width: 1, dash: "4 4" });
      chart.dots([[b1, b2]], { color: "var(--accent)", r: 5, ring: true });
      read.innerHTML =
        "均值 = (<b>" + b1.toFixed(1) + "</b>, <b>" + b2.toFixed(1) + "</b>)。" +
        "颜色区域：类别 1（Z₁&gt;0 且 Z₁&gt;Z₂，对角线下方、右半平面）；类别 2（Z₂&gt;0 且 Z₂&gt;Z₁，对角线上方、上半平面）；类别 3（Z₁&lt;0 且 Z₂&lt;0，左下象限）。" +
        "<br>β₀,₁ = β₀,₂ = 0 时，三个区域概率为 0.375、0.375、0.25；均值往右上移，类别 1 的概率上升。" +
        "填补时从二维正态抽 (Z₁, Z₂)，落到哪个区域就补哪一类。";
    }
    m1.addEventListener("input", draw);
    m2.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 三个区域由 $Z_1=0$、$Z_2=0$、$Z_1=Z_2$ 三条线划分；类别 3 是左下角「双负」区域。
2. 概率由二维正态质量决定，不是 $\beta$ 的 softmax；这就是为什么需要数值积分或 MCMC。
3. $\beta$ 移动时，区域形状不变、正态密度中心移动；尾部概率的估计对完美预测很敏感。

### 图 5.3　FCS 相容性：二向交互 vs 饱和

```html
<div class="viz" data-viz id="viz-05-fcs">
  <div class="viz-head">
    <p class="viz-title">图 5.3　三分类变量：FCS 对应的对数线性结构</p>
    <p class="viz-sub">教学构造：三个分类变量 A、B、C。选一种 FCS 协变量结构，看它对应哪个对数线性模型，以及每个多项回归应放入哪些项。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v5-struct">FCS 的协变量结构</label>
        <select id="v5-struct">
          <option value="indep">独立：每个回归只含截距</option>
          <option value="two" selected>部分关联：另外两个变量作主效应</option>
          <option value="sat">饱和：另外两个变量的完整交互</option>
        </select>
      </div>
    </div>
    <div id="v5-fcs-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v5-fcs-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v5-fcs-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var sel = document.getElementById("v5-struct");
    var read = document.getElementById("v5-fcs-readout");

    function draw() {
      var mode = sel.value;
      var chart = new P.Chart(host, {
        height: 380,
        margin: { top: 10, right: 14, bottom: 10, left: 14 },
        xDomain: [0, 10], yDomain: [0, 10],
        xTickValues: [], yTickValues: []
      });
      chart.setScales().axes();
      // 隐藏坐标轴，只保留绘图区
      Array.prototype.forEach.call(host.querySelectorAll(".axis-line"), function (n) {
        n.style.display = "none";
      });

      var A = [1.8, 7.2], B = [4.4, 7.2], C = [3.1, 4.0];
      var ghost = mode === "indep";
      var edgeColor = ghost ? "var(--line-strong)" : "var(--series-1)";
      var edgeOpt = ghost
        ? { color: edgeColor, width: 1.5, dash: "4 4", opacity: 0.8 }
        : { color: edgeColor, width: 2 };

      chart.line([A, B], edgeOpt);
      chart.line([A, C], edgeOpt);
      chart.line([B, C], edgeOpt);

      if (mode === "sat") {
        // 用 SVG path 直接填充三角形（area 会补一条基线，不适合任意多边形）
        var tri = document.createElementNS("http://www.w3.org/2000/svg", "path");
        tri.setAttribute("d", "M " + chart.x(A[0]) + " " + chart.y(A[1]) +
          " L " + chart.x(B[0]) + " " + chart.y(B[1]) +
          " L " + chart.x(C[0]) + " " + chart.y(C[1]) + " Z");
        tri.setAttribute("fill", "var(--series-4)");
        tri.setAttribute("opacity", "0.16");
        chart.plotG.insertBefore(tri, chart.plotG.firstChild);
        chart.text(chart.x(3.1), chart.y(6.1), "+ λ_ABC",
                   { anchor: "middle", size: 12, weight: 600, color: "var(--ink)" });
      } else if (mode === "two") {
        chart.text(chart.x(3.1), chart.y(3.3), "无 λ_ABC",
                   { anchor: "middle", size: 11, color: "var(--ink-3)" });
      } else {
        chart.text(chart.x(3.1), chart.y(3.3), "无任何两两关联",
                   { anchor: "middle", size: 11, color: "var(--ink-3)" });
      }

      function node(p, label) {
        chart.rect(p[0] - 0.55, p[1] - 0.42, 1.1, 0.84, {
          color: "var(--surface-1)", stroke: edgeColor, strokeWidth: 2, radius: 7
        });
        chart.text(chart.x(p[0]), chart.y(p[1]), label,
                   { anchor: "middle", size: 15, weight: 700, color: "var(--ink)" });
      }
      node(A, "A"); node(B, "B"); node(C, "C");

      // 边标签：AB、AC、BC
      var ecol = ghost ? "var(--ink-3)" : "var(--ink-2)";
      chart.text(chart.x(3.1), chart.y(7.45), "AB", { anchor: "middle", size: 10, color: ecol });
      chart.text(chart.x(2.28), chart.y(5.55), "AC", { anchor: "middle", size: 10, color: ecol });
      chart.text(chart.x(3.92), chart.y(5.55), "BC", { anchor: "middle", size: 10, color: ecol });

      // 左栏标题与模型公式
      chart.text(chart.x(0.35), chart.y(9.5), "对数线性模型",
                 { anchor: "start", size: 12, weight: 600, color: "var(--ink)" });
      chart.text(chart.x(0.35), chart.y(8.65),
                 mode === "indep" ? "μ + λ_A + λ_B + λ_C"
                 : mode === "two" ? "全部二向项；无 λ_ABC"
                 : "全部二向项 + λ_ABC",
                 { anchor: "start", size: 10.5, color: "var(--accent)" });

      // 右栏：FCS 回归与解释
      chart.text(chart.x(5.55), chart.y(9.5), "FCS 填补回归",
                 { anchor: "start", size: 12, weight: 600, color: "var(--ink)" });
      var forms = mode === "indep" ? ["A ~ 1", "B ~ 1", "C ~ 1"]
                : mode === "two" ? ["A ~ B + C", "B ~ A + C", "C ~ A + B"]
                : ["A ~ B * C", "B ~ A * C", "C ~ A * B"];
      forms.forEach(function (t, i) {
        chart.text(chart.x(5.55), chart.y(8.3 - i * 1.05), t,
                   { anchor: "start", size: 11.5, mono: true, color: "var(--ink)" });
      });
      var note = mode === "indep"
        ? ["每个变量只按自身边际填补，", "两两比值比全被抹平。"]
        : mode === "two"
        ? ["另外两个变量作为分类协变量，", "但不含二者交互。"]
        : ["另外两个变量的完整交互", "都进入回归，比值比可随", "第三变量变化。"];
      note.forEach(function (t, i) {
        chart.text(chart.x(5.55), chart.y(4.85 - i * 0.65), t,
                   { anchor: "start", size: 10.5, color: "var(--ink-2)" });
      });

      read.innerHTML = mode === "indep"
        ? "独立模型：对数线性只有主效应，三个 FCS 回归都只含截距。填补数据保留各自边际分布，但任意两变量的比值比都无法保留。"
        : mode === "two"
        ? "部分关联模型：对数线性含全部二向交互、不含三向交互。FCS 中每个回归把另外两个变量作为分类协变量（主效应），不加二者交互。这是书中的默认相容配置。"
        : "饱和模型：每个 FCS 回归含另外两个变量的完整交互（B*C 等），对应对数线性加入 λ_ABC。三向交互使两两比值比可随第三变量变化。";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. FCS 的「每个回归放什么协变量」直接决定它对应哪个对数线性模型。
2. 每个回归只含截距 → 独立模型；把另外两个变量作为分类协变量、不加二者交互 → 全部二向交互（部分关联）；再把二者交互加入 → 饱和模型。
3. 若实质模型关心某个交互，填补模型必须在相应回归里包含它，否则填补数据会把该交互「抹平」。

## 案例 5.2　设计一个含无序分类的 MI 分析

某调查有连续收入 $Y$、连续教育年限 $X$、三水平就业状态 $E$（全职/兼职/失业）、二水平地区 $R$。缺失：$E$ 约 25%、$X$ 约 10%、$R$ 完全观测。实质模型是 $Y$ 对 $X$、$E$、$R$ 的线性回归，关心 $E$ 的系数。

分析步骤：

1. **检查类别频率**：若「失业」很少（<5%），考虑合并或使用惩罚；完美预测风险高。
2. **选择路线**：
   - FCS：$E$ 用 `polyreg`，$X$ 用 `norm`，$Y$ 完整；检查每个多项回归的拟合概率。
   - 多元正态哑变量：$E$ 转成两个哑变量，与 $X,Y$ 一起 `norm`，填补后按最大哑变量归类。
   - 潜正态/最大指标：若软件支持（`jomo`），适合多水平或复杂结构。
3. **填补模型变量**：$Y$ 必须进；$R$ 作为哑变量进；若 $E$ 与 $X$ 的关系随 $R$ 变，考虑交互。
4. **K**：20–50；分类变量多时 FMI 可能较大。
5. **检查**：完美预测（每个单元格的频率）、收敛、归类后的类别分布是否与观测接近。
6. **敏感性**：改变 FCS 的变量顺序；比较哑变量归类规则；若关心 $E$ 与 $X$ 的交互，填补模型要含它。

> 本案例是**教学构造**，不是原书案例。

## R 复算：多项 logit、FCS 与哑变量法

`code/chapter-05.R` 是教学实现，不是原书代码；数据为教学构造，非原书数据。2026-11-19 在 R 4.6.0 实跑，退出码 0，输出如下（原样贴入）：

```text
=== 1. 教学构造：连续 + 三水平无序分类 + 二元 ===
n = 800；X ~ N(0,1)；Z ∈ {1,2,3}，概率 0.2/0.3/0.5；W ~ Bern(0.4)。
Y = 0.5 + 0.8X + 1.0·I(Z=2) − 0.5·I(Z=3) + 0.6W + N(0,1)。
缺失：Z 的缺失依赖 Y（MAR）；W 有 15% MCAR；Y 完全观测。

Z 缺失 308 ；W 缺失 94 ；完整记录 440 / 800 

=== 2. 完整记录 vs FCS（mice，polyreg） vs 多元正态哑变量 ===
完整记录（n = 440 ）：
            Estimate Std. Error t value Pr(>|t|)
(Intercept)    0.130      0.102   1.273    0.204
X              0.768      0.051  15.024    0.000
Z2             1.036      0.135   7.701    0.000
Z3            -0.347      0.114  -3.039    0.003
W1             0.508      0.095   5.347    0.000

FCS（X norm、Z polyreg、W logreg、Y 完整）：
        term    est    se     lo     hi
 (Intercept)  0.357 0.095  0.169  0.545
           X  0.863 0.039  0.787  0.940
          Z2  1.170 0.113  0.948  1.393
          Z3 -0.399 0.107 -0.609 -0.188
          W1  0.652 0.083  0.489  0.815

多元正态 + 哑变量 + 最大哑变量归类：
        term    est    se   fmi     lo     hi
 (Intercept)  0.478 0.104 0.320  0.274  0.682
           X  0.862 0.044 0.197  0.776  0.948
          Z2  0.958 0.131 0.339  0.699  1.217
          Z3 -0.475 0.117 0.321 -0.705 -0.245
           W  0.667 0.087 0.224  0.495  0.839

真值：截距 0.5，X 0.8，Z2 1.0，Z3 −0.5，W 0.6。
读法：完整记录因 Z 缺失依赖 Y 而有偏；FCS 与多元正态哑变量都更接近真值。
哑变量法的归类规则是：两个哑变量都 <0.5 → 类别 1；否则取较大的哑变量。

=== 3. 多项 logit 的系数与预测概率（一个模拟数据集） ===
完整记录多项 logit（基准类别 Z=1）：
  (Intercept)      X    W1
2       0.045 -0.167 0.005
3       0.985  0.233 0.096
示例：X = 0, W = 0 的预测概率：
    1     2     3 
0.212 0.221 0.567 

注：多项 logit 有 M−1 组系数；填补时每组系数都要从渐近正态后验抽。
类别数多、样本小时，完美预测更常见；应考虑合并稀有类别或使用惩罚/增广。
```

**读这个输出时要抓住的四点**：

- **完整记录的截距 0.130** 明显低于真值 0.5：$Z$ 的缺失依赖 $Y$，完整记录偏向 $Y$ 较小（更容易缺失）的单位。MI 把截距拉回 0.478（哑变量法）或 0.357（FCS）。
- **$Z_2$ 与 $Z_3$ 的系数**：真值 1.0 与 −0.5；FCS 给 1.170 与 −0.399，哑变量法给 0.958 与 −0.475。两者都覆盖真值附近，哑变量法更接近。
- **FMI**：$Z_2$、$Z_3$ 约 0.32–0.34，明显高于 $X$（0.20）与 $W$（0.22），因为 $Z$ 缺失最多。
- **多项 logit 的预测概率**：$X=0,W=0$ 时为 0.212/0.221/0.567，接近设计概率 0.2/0.3/0.5；$Z=3$ 的系数把类别 3 推高。填补时要按这个 softmax 抽签，不能取最大类。

## 练习

<div class="exercise">
<div class="ex-num">练习 5.1　多项 logit 的概率</div>
<p>设基准类别为 1，$\beta_2=(0.5,1.0)$、$\beta_3=(-0.5,0.5)$，$x=1$。计算 $\pi_1,\pi_2,\pi_3$。</p>
<details><summary>展开答案</summary>
<div><p>$\eta_2=0.5+1.0=1.5$，$\eta_3=-0.5+0.5=0$。$e^{1.5}=4.4817$，$e^{0}=1$。$\pi_2=4.4817/(1+4.4817+1)=4.4817/6.4817=0.6914$；$\pi_3=1/6.4817=0.1543$；$\pi_1=1/6.4817=0.1543$。注意 $\pi_1$ 与 $\pi_3$ 相等，因为 $\eta_1=\eta_3=0$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.2　哑变量归类</div>
<p>某单位填补后 $Z_{2,2}=0.7$、$Z_{2,3}=0.4$（三个类别，基准 1）。按 (5.4) 应归为哪一类？若 $Z_{2,2}=0.3$、$Z_{2,3}=0.8$ 呢？若两者都 0.2 呢？</p>
<details><summary>展开答案</summary>
<div><p>（1）不全 <0.5，取较大者：$Z_{2,2}=0.7>0.4$，归类别 2。（2）$Z_{2,3}=0.8>0.3$，归类别 3。（3）两者都 <0.5，归类别 1（基准）。注意规则是「都 <0.5 → 基准；否则取最大」，不是「取最大，若都小则 1」以外的其他变体。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.3　最大指标的概率</div>
<p>验证：三类别、$\beta_{0,1}=0,\beta_{0,2}=0$、潜变量独立标准正态时，$\pi=(0.375,0.375,0.25)$。</p>
<details><summary>展开答案</summary>
<div><p>$Z_1,Z_2$ 独立 $N(0,1)$。<br>$\pi_3=\Pr(Z_1<0\ \&\ Z_2<0)=0.5\times0.5=0.25$。<br>由对称性 $\Pr(Z_1>Z_2\ \&\ Z_1>0)=\Pr(Z_2>Z_1\ \&\ Z_2>0)$，两者之和 $=1-0.25=0.75$，所以各 $0.375$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.4　为什么不能自适应取整</div>
<p>解释为什么在哑变量法归类前不能对每个哑变量做自适应取整。</p>
<details><summary>展开答案</summary>
<div><p>自适应取整按单个二元变量的均值定阈值，对每个哑变量分别处理会破坏「同一单位只有一个类别为 1」的约束（可能两个哑变量都变成 1，或都变成 0 而基准又不合适）；它也不考虑哑变量之间的排序关系（哪个更大），可能改变类别归属。正确做法是直接按 (5.4) 的「都 <0.5 为基准，否则取最大」归类，保留哑变量的相对大小。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.5　最大指标 MCMC</div>
<p>写出三类别最大指标模型一次 Gibbs 迭代的两步。为什么第 2 步的方差是 $1/n$？</p>
<details><summary>展开答案</summary>
<div><p>（1）对每个 $i$，从 $N(\beta_0^{r-1},I_2)$ 抽 $(Z_{i,1}^{*},Z_{i,2}^{*})$，按 (5.7) 的符号/大小规则接受或重抽；（2）计算 $\bar Z_m^{r}$，抽 $\beta_{0,m}^{r}\sim N(\bar Z_m^{r},1/n)$。方差 $1/n$ 是因为 $Z$ 的方差固定为 1，$\bar Z$ 的方差是 $1/n$；截距的后验（平坦先验）就是以 $\bar Z$ 为均值、$1/n$ 为方差的正态。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.6　条件化的相关性</div>
<p>为什么在连续 + 分类的联合模型中，给定连续变量后两个潜变量会相关？这对概率计算有什么影响？</p>
<details><summary>展开答案</summary>
<div><p>联合模型中连续变量与两个潜变量都有协方差；给定 $Y_1$ 后，$(Z_1,Z_2)$ 的条件协方差是边际协方差减去与 $Y_1$ 相关的部分，一般不再是对角阵，所以两个潜变量相关。原本独立的潜变量可以一维积分算概率；条件化后需要二维或更高维积分（或用 MCMC），计算更复杂。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.7　对数线性与 FCS</div>
<p>三个分类变量 A、B、C，每个多项回归把另外两个作为主效应（不加它们的交互）。对应的对数线性模型包含哪些项？若要饱和模型，应怎样改？</p>
<details><summary>展开答案</summary>
<div><p>只放主效应时，FCS 对应全部二向交互 $\lambda_{AB},\lambda_{AC},\lambda_{BC}$（「部分关联模型」）：在调整第三个因素后估计任意两因素的比值比。若要饱和模型（含三向交互 $\lambda_{ABC}$），每个多项回归都要把另外两个变量的**完整交互**（主效应 + 交互）作为协变量。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.8　广义位置 vs 潜正态</div>
<p>说出广义位置模型与潜正态/最大指标模型的两个关键差别，以及各自多水平推广的难易。</p>
<details><summary>展开答案</summary>
<div><p>（1）广义位置模型允许每个列联表单元格有各自的均值与协方差；潜正态模型用公共协方差、均值随协变量线性变化。（2）广义位置模型与 logistic/对数线性实质模型严格 congenial；潜正态模型不是。多水平推广：潜正态/最大指标天然可扩展（第 9 章），广义位置模型较难，因为每个层级都要允许各种变量类型时要处理大量单元格与参数。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.9　完美预测</div>
<p>某三水平分类变量的最小类别只有 8 个观测，且都集中在某个协变量区间。做多项 logit 填补时会发生什么？如何缓解？</p>
<details><summary>展开答案</summary>
<div><p>该类别在部分协变量组合下的概率可能被估成 0；MLE 系数发散、标准误极大；抽签时可能抽到符号相反的极端系数，填补出大量错误类别。缓解：（1）合并稀有类别（8 个观测通常太少）；（2）用 Dirichlet / Beta 先验或惩罚；（3）用 White 增广；（4）潜正态框架下把潜变量限制在 $[-3,4]$；（5）检查每个单元格的频率与拟合概率。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.10　方法选择</div>
<p>某数据有 4 个无序三水平分类变量、3 个连续变量、10% 缺失。你会选哪种方法？说明理由与主要风险。</p>
<details><summary>展开答案</summary>
<div><p>可选 FCS（每个分类用 `polyreg`，连续用 `norm`）或潜在正态/最大指标（若软件支持）。4 个三水平变量 → 8 个哑变量；多元正态哑变量法的协方差矩阵是 11×11，参数较多但可处理，需注意过参数化。主要风险：完美预测（每个三水平变量有 3 个类别，稀疏单元格多）、FCS 全条件不相容（混合类型）、归类规则对结果的影响。建议先做频率检查、考虑合并稀有类别，并用两种方法交叉验证。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 一句话解释 |
|---|---|---|
| 无序分类 | unordered categorical | 类别之间没有大小顺序 |
| 多项 logistic 回归 | multinomial logistic regression | 每个非基准类别一组系数 |
| 基准类别 | base category | 多项 logit 中作为参照的类别 |
| 哑变量 | dummy indicator | 分类变量的 0/1 编码 |
| 最大指标模型 | maximum indicant model | 取最大潜变量所属类别 |
| 指标 | indicant | 最大指标模型中的潜正态变量 |
| 潜正态 | latent normal | 分类背后的连续变量 |
| 广义位置模型 | general location model | 每个单元格拟合多元正态 |
| 线性判别分析 | linear discriminant analysis | 协方差相同的广义位置模型 |
| 对数线性模型 | log-linear model | 列联表的乘法结构 |
| 饱和模型 | saturated model | 含全部交互的对数线性模型 |
| 二向交互 | two-way interaction | 两个分类变量的关联项 |
| 部分关联模型 | partial association model | 调整第三因素后的两两关联 |
| 比值比 | odds ratio | 列联表的关联度量 |
| 多项 probit | multinomial probit | 用潜正态建模多分类 |
| 拒绝抽样 | rejection sampling | 抽到不满足约束的值就重抽 |
| Dirichlet 先验 | Dirichlet prior | 分类概率的共轭先验 |
| 完美预测 | perfect prediction | 某类别概率被估成 0/1 |
| 数据增广 | data augmentation | 处理完美预测的增广算法 |
| 稀疏单元格 | sparse cell | 观测很少的类别组合 |
| 高阶关联 | higher-order association | 三个及以上变量的交互 |
| 条件分布 | conditional distribution | 给定其他变量时的分布 |
| 边际分布 | marginal distribution | 单个/部分变量的分布 |
| 相容性 | congeniality | 填补模型与实质模型可嵌入共同模型 |

## 易错点

1. **把无序分类当连续整数。** 会强加虚假顺序；必须用 $M-1$ 个哑变量或多项模型。
2. **把有序分类当无序。** 浪费顺序信息、增加参数；有序变量应用比例模型。
3. **哑变量归类取「四舍五入」。** 正确规则是「都 <0.5 → 基准，否则取最大」；四舍五入可能两个都为 1。
4. **归类前做自适应取整。** 破坏「只有一个类别为 1」的约束，打乱排序。
5. **多个分类变量全用哑变量后不检查参数数。** 协方差矩阵迅速膨胀；考虑组内协方差为零或减少变量。
6. **认为最大指标模型的概率就是 softmax。** 它是潜变量「谁最大」的概率，需要积分/MCMC；与多项 logit 不是同一个参数化。
7. **忽略条件化后的潜变量相关。** 连续 + 分类时，给定连续变量后潜变量相关，概率计算更难。
8. **FCS 回归只放截距。** 对应的是无两两关联的独立模型；要保留比值比，每个回归须把另外两个变量作为分类协变量（全部二向交互），要饱和再加入二者交互。只把另外两个变量作主效应并不等于「没有交互」。
9. **以为 FCS 在混合类型下仍与联合模型等价。** 连续变量的混合边际含条件参数信息；只是实践中差异常不大。
10. **稀有类别直接填补。** 完美预测风险高；先合并或加先验/惩罚。
11. **Dirichlet 先验与潜变量区间约束混用。** 两者是不同框架的补救；按所用模型选择，不要重复施加。
12. **忽略多水平推广的差异。** 潜正态可扩展，广义位置模型较难；选方法时要考虑数据结构。

## 原书问题记录

1. **译本页码是 PDF 物理页。** 本章译本元信息写「原书第 141–154 页」，对应印刷页 119–132；引用减 22。
2. **大量公式在译本中是图片或被截断。** (5.1)–(5.11) 的编号按英文正文保留；具体公式按多项 logit、最大指标、多元正态理论重写，个别上下标可能与原书排版不同。
3. **表 5.1/5.2 的数值未复制。** 本讲只转述原书定性结论；R 复算使用教学构造数据。
4. **图 5.1–5.3 为教学重绘/教学构造。** 不是原书图片。
5. **最大指标模型的「方差 0.5」按原书。** 该常数不影响模型类；书中也说明可固定为其他值。
6. **广义位置模型的软件（CAT/MIX）未在本机测试。** 本教程只在 R 4.6.0 实测 `mice`；REALCOM-impute、jomo、CAT/MIX 未实测。
7. **青少年队列研究数据未下载。** 本讲只转述例 5.1 的结论；未复现表 5.2。
8. **分类数据完美预测的调整缺少系统模拟证据。** 书中明确说除二元外没有模拟研究；本讲如实转述这一空白。
9. **练习 1 的 Quartagno 等（2019）情形未复现。** 本讲的 R 复算不是该模拟的再现。

## 复习清单

- [ ] 能写出多项 logit 的基准参数化与概率公式
- [ ] 能计算给定系数下的三类概率
- [ ] 能说明为什么后续变量要用哑变量
- [ ] 能描述哑变量法的三步
- [ ] 能写出哑变量的归类规则
- [ ] 能说明为什么不能先自适应取整
- [ ] 能说出哑变量法的过参数化风险与组内协方差为零的提议
- [ ] 能写出最大指标模型的潜变量构造
- [ ] 能验证 $\pi=(0.375,0.375,0.25)$
- [ ] 能描述最大指标 MCMC 的两步
- [ ] 能写出连续 + 三水平分类的联合模型与约束
- [ ] 能说明条件化后潜变量为什么相关
- [ ] 能比较潜正态与广义位置模型
- [ ] 能说出广义位置模型的优缺点
- [ ] 能描述 YCS 例的填补模型与定性结论
- [ ] 能写出两个分类变量的对数线性模型
- [ ] 能说明 FCS 何时对应二向交互、何时对应饱和
- [ ] 能说明混合类型下 FCS 的等价性为何不成立
- [ ] 能说出分类完美预测更常见的原因
- [ ] 能描述 Dirichlet 先验与潜变量 $[-3,4]$ 约束
- [ ] 能说出 CAT/MIX/jomo/REALCOM 的适用场景
- [ ] 能区分无序、有序、二项三类「类别」
- [ ] 能说出第 6 章的核心：非线性与交互
- [ ] 能根据变量类型与结构选择第 5 章的方法

> **下一讲**：[第 6 章　非线性关系、交互作用与派生变量](06-nonlinear-interactions-derived.html) —— 当实质模型含非线性或交互时，填补模型必须「尊重」它：JAV、SMCFCS、被动填补与转化变量。
