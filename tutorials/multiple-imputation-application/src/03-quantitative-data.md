# 第 3 章　定量数据的多重填补

## 学习目标

读完这一讲，你应该能够：

1. 识别单调缺失模式，并说明它为什么常见于纵向研究。
2. 写出单调模式下序贯回归填补的完整算法，包括 $\sigma^2$ 与 $\beta$ 的抽签。
3. 解释自由度为什么是 $n_j-j$，而不是 $n_j-1$。
4. 用联合分布的分解说明序贯回归填补为什么在 MAR 下有效。
5. 写出多元正态填补模型 $Y_i\sim N(\beta,\Omega)$ 及其参数个数。
6. 描述多元正态模型的 Gibbs 抽样：抽 $\beta$、抽 $\Omega^{-1}$、抽 $Y_M$、更新充分统计量。
7. 写出给定观测变量时缺失变量的条件正态均值与方差，并用它填补。
8. 说明 REML + 后验抽签的近似算法，以及它与完整 Gibbs 的关系。
9. 写出带协变量时 $Z_i=I_2\otimes W_i$ 的模型与 Gibbs 步骤。
10. 描述 FCS 的循环、收敛与「填补间间隔」，并说明它为什么不是真正的 Gibbs。
11. 说明 FCS 与联合建模在多元正态下等价的条件与文献依据。
12. 根据数据形状、变量类型与软件可用性选择填补算法。
13. 解释偏态变量变换的两难：线性关系时变换可能引入偏倚（Lee & Carlin 2017）。
14. 读懂表 3.2 一类「完整记录 / 全部可得 / REML / 序贯 MI / Gibbs MI」的对照。

## 先修检查

- **线性回归**：OLS、残差方差、$ (X^{\top}X)^{-1}$、自由度。第 2 讲已用。
- **多元正态**：联合密度、分块协方差、条件分布。附录 B 与第 2 讲已复习。
- **Wishart 与逆 Wishart**：至少知道它是协方差矩阵的共轭分布。
- **Gibbs 抽样**：全条件更新、burn-in、mixing。第 2 讲附录 A。
- **R 的 `lm()`、`vcov()`、`mice`**：本讲 R 复算会用到。

缺先修时，先抓住三件事：**条件正态公式**、**先抽方差再抽系数**、**联合分布分解**。本章的算法都是这三件事的组合。

---

## 3.1 单调缺失模式下的回归填补

设有 $i=1,\ldots,n$ 个单位，$p$ 个变量 $Y_{i,1},\ldots,Y_{i,p}$。记 $\mathbf Y_j=(Y_{1,j},\ldots,Y_{n,j})^{\top}$。

实质模型是线性回归，响应变量是 $p$ 个变量之一，其余 $p-1$ 个都可能重要。最简单的情形是响应对常数回归，即估计边际均值。

本节假设缺失模式**单调**：$\mathbf Y_1$ 完全观测，越靠后的变量缺失越多；若某单位 $Y_{i,j}$ 缺失，则 $Y_{i,j+1},\ldots,Y_{i,p}$ 也缺失。纵向研究中的退出（dropout）常产生这种模式：患者一旦缺席某次访视，之后的访视也不再回来。

假设 MAR，且对每个 $j=2,\ldots,p$，回归

$$
Y_{i,j}=\beta_{0j}+\beta_{1j}Y_{i,1}+\cdots+\beta_{j-1,j}Y_{i,j-1}+\varepsilon_{ij},
\qquad \varepsilon_{ij}\sim N(0,\sigma_j^2)
$$

都能由 $\mathbf Y_1,\ldots,\mathbf Y_j$ 的完整记录有效估计。记 $\hat{\boldsymbol\beta}_j$、$\hat\sigma_j^2$ 为第 $j$ 个回归的 OLS 估计。

### 3.1.1 算法

对 $j=2,\ldots,p$ 依次执行：

1. 设 $Y_{i,j}$ 已观测的单位有 $n_j$ 个。由单调性，这些单位的 $Y_{i,1},\ldots,Y_{i,j-1}$ 也都观测。令
   $$
   \mathbf x_{i,j}=(1,Y_{i,1},\ldots,Y_{i,j-1})^{\top},
   $$
   用这 $n_j$ 个单位拟合上述回归，得到 $\hat{\boldsymbol\beta}_j$ 与 $\hat\sigma_j^2$。

2. 抽签：

   (a) 从 $\chi^2_{n_j-j}$ 抽 $z$，令
   $$
   \sigma_j^{*2}=\hat\sigma_j^2\,\frac{n_j-j}{z}.
   \tag{3.1}
   $$
   再从
   $$
   \boldsymbol\beta_j^{*}\sim N\!\left(\hat{\boldsymbol\beta}_j,\ \sigma_j^{*2}(\mathbf X_j^{\top}\mathbf X_j)^{-1}\right)
   $$
   抽 $\boldsymbol\beta_j^{*}$。

   (b) 对每个缺失的 $Y_{i,j}$（$i=n_j+1,\ldots,n$），抽
   $$
   e_{ij}^{*}\sim N(0,\sigma_j^{*2}),
   $$
   并填补
   $$
   Y_{i,j}^{*}=\mathbf x_{i,j}^{\top}\boldsymbol\beta_j^{*}+e_{ij}^{*}.
   \tag{3.2}
   $$

对 $j=2,\ldots,p$ 走完一遍，得到第一个完整数据集；重复整个过程得到后续数据集。这就是**序贯回归多重填补**（sequential regression multiple imputation）。

**关键细节**：对 $j\ge 3$，某些单位可能既缺 $Y_{i,j}$，又缺 $Y_{i,2},\ldots,Y_{i,j-1}$。这些先前缺失的值已经在第 $2,\ldots,j-1$ 步被填补；式 (3.2) 中的 $\mathbf x_{i,j}$ 用的就是这些**已填补值**。因此顺序不能颠倒：必须先补前面的变量，再补后面的变量。

### 3.1.2 为什么自由度是 $n_j-j$

第 $j$ 个回归有 $j$ 个参数：1 个截距 + $j-1$ 个斜率。残差平方和的自由度是 $n_j-j$。在正态线性模型下，

$$
\frac{(n_j-j)\hat\sigma_j^2}{\sigma_j^2}\sim\chi^2_{n_j-j}.
$$

所以给定 $\hat\sigma_j^2$ 时，$\sigma_j^{*2}=\hat\sigma_j^2(n_j-j)/z$ 是从 $\sigma_j^2$ 的后验（取平坦先验）中抽的。若误用 $n_j-1$，会高估残差方差，进而过度分散填补值。

### 3.1.3 与单调模式相容的 MAR 机制

单调模式下可以把缺失看成「退出」。MAR 的含义是：个体在 $j$ 处退出的概率，可以依赖此前历史 $Y_{i,1},\ldots,Y_{i,j-1}$，但不依赖 $Y_{i,j},\ldots,Y_{i,p}$ 的未观测值。等价地，条件分布

$$
Y_{i,j},\ldots,Y_{i,p}\mid Y_{i,1},\ldots,Y_{i,j-1}
$$

在「观测到」与「未观测到」两种情形下相同。完全观测的变量（如随机对照试验的治疗组别）可以放进历史。

> **注意**：单调模式下的 MAR 是「逐次退出」的 MAR，比一般 MAR 更强、更容易解释，但也更容易被违反。若患者退出与未来未观测的病情有关，则仍是 MNAR。

### 案例 3.1　哮喘研究（原书例 3.1）

原书继续第 1 章的五组哮喘试验，考察安慰剂组。$\mathrm{FEV_1}$ 在基线、第 2、4、8、12 周测量；缺失模式单调（表 1.3）。直方图与 Q–Q 图与多元正态相容，因此本章算法都可用。

基线（$Y_1$）与第 2 周（$Y_2$）无缺失；第 4、8、12 周分别有 74、52、37 人观测（基线 90 人）。对 $j=3,4,5$ 拟合 $Y_j$ 对之前所有访视的回归，得到表 3.1 的系数。

用序贯回归填补 100 次、Rubin 规则合并后，原书表 3.2 的定性结论是：

- **完整记录**（37 名完成者）与**全部可得数据**（每次访视的所有观测者）在研究末期的均值明显高于 REML；
- **REML** 在「给定先前访视后 MAR」下有效，给出较低的第 12 周均值；
- **序贯 MI** 与 **Gibbs 联合建模 MI** 都与 REML 极为接近。

> 原书表 3.2 的具体数值没有复制到本教程；本讲的 R 复算使用教学构造的哮喘样数据，数值不可与原表逐格对照。

## 3.2 联合建模

若缺失模式不是单调的，3.1 的逐次回归不再成立：对某个 $j$，可能存在 $Y_{i,j}$ 观测、但 $Y_{i,1},\ldots,Y_{i,j-1}$ 中某个缺失的单位，因此该回归无法由「完整记录」有效估计。此时需要显式建模联合分布。

本节假定缺失机制可忽略（第 1 章 1.4.4），不必建模缺失机制。填补模型是多元正态：

$$
\mathbf Y_i\sim N_p(\boldsymbol\beta,\boldsymbol\Omega),\qquad i=1,\ldots,n,
\tag{3.4}
$$

其中 $\boldsymbol\Omega$ 是无结构 $p\times p$ 协方差矩阵，含 $p(p+1)/2$ 个参数。加上 $p$ 个均值参数，共 $p(p+3)/2$ 个参数。

### 3.2.1 拟合填补模型：Gibbs 抽样

把缺失数据 $Y_M$ 当作参数，后验为 $f(Y_M,\beta,\Omega\mid Y_O)$。取 $\beta$ 的平坦非正常先验、$\Omega^{-1}$ 的 Wishart 先验。在没有缺失数据时，后验可写成

$$
\beta\mid\Omega^{-1},Y\sim N\!\left(\bar{\mathbf Y},\ n^{-1}\Omega\right),
\qquad
\Omega^{-1}\mid Y\sim W\!\left(n-1,\ \mathbf S^{-1}\right),
\tag{3.5}
$$

其中

$$
\bar{\mathbf Y}=\frac1n\sum_{i=1}^n\mathbf Y_i,\qquad
\mathbf S=\sum_{i=1}^n(\mathbf Y_i-\bar{\mathbf Y})(\mathbf Y_i-\bar{\mathbf Y})^{\top}.
$$

注意 $\bar{\mathbf Y}$ 与 $(n-1)^{-1}\mathbf S$ 分别是样本均值与样本协方差矩阵。

有缺失时，Gibbs 在每次迭代 $r$ 做：

1. 抽 $\boldsymbol\beta^r\sim N(\bar{\mathbf Y}^{r-1},n^{-1}\boldsymbol\Omega^{r-1})$；
2. 抽 $(\boldsymbol\Omega^{-1})^r\sim W\{n-1,(\mathbf S^{r-1})^{-1}\}$；
3. 对每个有缺失的单位 $i$，从条件正态分布抽 $\mathbf Y_{Mi}^r$；
4. 用 $(\mathbf Y_M^r,\mathbf Y_O)$ 更新 $\bar{\mathbf Y}^r$；
5. 用 $(\mathbf Y_M^r,\mathbf Y_O)$ 更新 $\mathbf S^r$；
6. 回到第 1 步。

**条件正态抽签**。对单位 $i$，把变量重排为「先观测 $p_1$ 个、后缺失 $p-p_1$ 个」，对应分块

$$
\boldsymbol\beta=\begin{pmatrix}\boldsymbol\beta_1\\ \boldsymbol\beta_2\end{pmatrix},\qquad
\boldsymbol\Omega=\begin{pmatrix}
\boldsymbol\Omega_{11}&\boldsymbol\Omega_{12}\\
\boldsymbol\Omega_{21}&\boldsymbol\Omega_{22}
\end{pmatrix}.
$$

则

$$
\mathbf Y_{Mi}\mid\mathbf Y_{Oi},\boldsymbol\beta,\boldsymbol\Omega
\sim N\!\left(
\boldsymbol\beta_2+\boldsymbol\Omega_{21}\boldsymbol\Omega_{11}^{-1}(\mathbf Y_{Oi}-\boldsymbol\beta_1),
\ 
\boldsymbol\Omega_{22}-\boldsymbol\Omega_{21}\boldsymbol\Omega_{11}^{-1}\boldsymbol\Omega_{12}
\right).
\tag{3.6}
$$

每个单位的缺失模式可能不同，因此条件分布要**逐个单位**重排、分块、计算。这是联合建模实现上最繁琐的部分，也是通用软件存在的理由。

**初始化**：

- $\beta^0,\Omega^0$ 用观测数据估计（例如完整记录或 EM）；
- 缺失值 $Y_M^0$ 从该变量的观测值中有放回抽取；
- 用 $(\mathbf Y_M^0,\mathbf Y_O)$ 计算 $\bar{\mathbf Y}^0$ 与 $\mathbf S^0$。

**生成 MI 数据集**：

1. 先更新 $n_{\text{burn}}$ 次，丢弃 burn-in；
2. 取当前的 $Y_M$ 与 $Y_O$ 组成第一个填补数据集；
3. 再更新 $n_{\text{between}}$ 次，取第二个；
4. 重复，直到 $K$ 个。

$n_{\text{between}}$ 的作用是降低相邻填补数据集之间的相关性；若每次迭代都取，$K$ 个数据集高度相关，组间方差 $B$ 会被低估。

**经验设置**：变量数约 10、用观测数据作初值时，$n_{\text{burn}}=1000$、$n_{\text{between}}=500$ 通常够用。变量更多或共线性更强时，需要更多迭代，并检查轨迹图。

### 3.2.2 用 REML 近似后验

若不想跑完整 Gibbs，可以用 REML 拟合 (3.4) 得 $\hat\beta,\hat\Omega$，再对每个数据集：

1. 抽 $(\boldsymbol\Omega^{-1})^{*}\sim W\{n-p,(n\hat{\boldsymbol\Omega})^{-1}\}$；
2. 抽 $\boldsymbol\beta^{*}\sim N(\hat{\boldsymbol\beta},n^{-1}\boldsymbol\Omega^{*})$；
3. 用 $\beta^{*},\Omega^{*}$ 按 (3.6) 填补。

这是把后验近似为「以 MLE/REML 为中心的正态–逆 Wishart」。$n$ 增大时，它与完整 Gibbs 非常接近。优点是 REML 不收敛会立刻暴露数据问题；缺点是忽略了 $\hat\beta,\hat\Omega$ 的抽样误差（$n$ 小时可能不够）。

### 3.2.3 加入协变量

设 $\mathbf Y_i=(Y_{i,1},Y_{i,2})^{\top}$，协变量 $X_{i,1},X_{i,2},X_{i,3}$。令

$$
W_i=(1,X_{i,1},X_{i,2},X_{i,3}),\qquad
\mathbf Z_i=I_2\otimes W_i,
$$

其中 $\otimes$ 是 Kronecker 积。$\mathbf Z_i$ 是 $2\times 8$ 矩阵：第一行是 $W_i$ 与零，第二行是零与 $W_i$。记 $\boldsymbol\beta=(\boldsymbol\beta_1^{\top},\boldsymbol\beta_2^{\top})^{\top}$（$8\times1$）。模型为

$$
\mathbf Y_i\mid \mathbf Z_i\sim N_2(\mathbf Z_i\boldsymbol\beta,\boldsymbol\Omega).
\tag{3.8}
$$

Gibbs 步骤：

1. 给定 $\Omega$，抽
   $$
   \boldsymbol\beta\sim N\!\left(
   \Big(\sum_i\mathbf Z_i^{\top}\boldsymbol\Omega^{-1}\mathbf Z_i\Big)^{-1}
   \sum_i\mathbf Z_i^{\top}\boldsymbol\Omega^{-1}\mathbf Y_i,
   \ \Big(\sum_i\mathbf Z_i^{\top}\boldsymbol\Omega^{-1}\mathbf Z_i\Big)^{-1}
   \right).
   $$
2. 给定 $\beta$，计算残差 $\mathbf e_i=\mathbf Y_i-\mathbf Z_i\beta$，抽
   $$
   \boldsymbol\Omega^{-1}\sim W(n+n_p,\mathbf S_u),
   \qquad
   \mathbf S_u=\Big(\mathbf S_p^{-1}+\sum_i\mathbf e_i\mathbf e_i^{\top}\Big)^{-1},
   $$
   其中 $W(n_p,\mathbf S_p)$ 是 $\Omega^{-1}$ 的先验。取 $n_p=p+1$、$\mathbf S_p=\mathbf 0$ 给出 $\Omega$ 上的均匀先验。
3. 对有缺失的 $\mathbf Y_i$，用 (3.6) 的条件正态抽缺失部分；若两个响应中一个已观测，就以它为条件。

完全观测的分类变量可以作为哑变量放进 $W_i$（每个水平一个，参照水平除外）。若分类变量本身有缺失，则不能用这套连续变量算法，需要第 4、5 章的方法。

## 3.3 完全条件设定（FCS）

单调模式下序贯回归只需线性回归命令，容易实现。若缺失模式接近单调，也可以把它当作近似。进一步放宽「所有协变量都必须观测」的要求，就得到**链式方程填补**（ICE），现在更常称为**完全条件设定**（FCS）。

### 3.3.1 算法

先把变量重排，使缺失模式尽可能接近单调；再为每个变量的缺失值填入初始值（通常从该变量的观测值中有放回抽）。

然后对 $j=1,\ldots,p$ 依次：

(a) 把 $Y_j$ 的观测部分对其余所有变量回归，其余变量的缺失值用当前填补值；
(b) 用 3.1 的回归填补算法（抽 $\sigma_j^{*2}$、抽 $\beta_j^{*}$、抽残差）填补 $Y_j$ 的缺失值。

对 $j=1,\ldots,p$ 走一遍称为一个**循环**（cycle）。第一个循环结束后，所有初始值都已被填补值替代。再运行若干循环使算法「收敛」，当前的完整数据构成第一个填补数据集；然后再运行若干循环，使当前值与第一个数据集随机独立，记录第二个；依此类推。

名称「完全条件设定」来自：每个变量都从它关于其余所有变量的**全条件分布**填补。

### 3.3.2 为什么 FCS 不是真正的 Gibbs

在多元正态下，联合分布与条件分布一一对应。若没有缺失数据、$p=2$，可以写

$$
f(\beta,\Omega\mid Y)=f(\beta\mid\Omega,Y)f(\Omega\mid Y),
$$

按 Gibbs 先抽 $\Omega$、再抽 $\beta$。另一种做法是分别拟合 $Y_1\mid Y_2$ 与 $Y_2\mid Y_1$，从两个条件后验抽参数：

$$
Y_1\mid Y_2\sim N(\alpha_{1|2}+\beta_{1|2}Y_2,\sigma_{1|2}^2),\qquad
Y_2\mid Y_1\sim N(\alpha_{2|1}+\beta_{2|1}Y_1,\sigma_{2|1}^2).
\tag{3.10}
$$

两条回归共 6 个参数，而二元正态只有 5 个；多出的一个参数在计算 $(\beta,\Omega)$ 前被丢弃。FCS 与标准 Gibbs 还有两个差别：

1. 每个回归只用「响应可观测」的单位拟合，而不是用全部单位（含填补值）；
2. 它在变量之间循环，而不是在参数之间循环。

因此 FCS 曾被称为「穷人的 Gibbs 抽样」（Tanner, 1996, §5.6）。

### 3.3.3 为什么仍然可用

多元正态有一个特殊性质：**任一条件分布都不约束对应边际分布的参数**。例如二元正态中，$Y_1\mid Y_2$ 的回归参数不限制 $Y_2$ 的边际分布。Hughes 等（2014）与 Liu 等（2013）利用这一点证明：在先验选取适当的情况下，多元正态的 FCS 与联合分布的 Gibbs 等价。因此本章的设定下，两种算法不应有推断上的差异。

> **边界**：这个等价性依赖多元正态。变量类型混合、非线性、交互、多水平时，FCS 的全条件可能彼此不相容（incompatible），联合分布可能不存在；这时 FCS 仍常作为工作方法，但理据不再是「等价于某个联合模型」。第 5、6、9 章会展开。

## 3.4 FCS 与联合建模的比较

在多元正态设定下，两者没有实质性的推断差异，选择主要看实现与辅助信息：

| 维度 | 联合建模 | FCS |
|---|---|---|
| 速度 | 通常更快（有高效算法） | 通常更慢 |
| 实现 | 需要分块条件分布，较繁琐 | 只需回归命令，容易实现 |
| 先验 | 自然纳入参数/缺失值先验 | 不便于定义先验 |
| 收敛 | 可用 EM 初值，收敛诊断明确 | 循环收敛较难判断 |
| 高维 $p$ | 可用 ridge 稳定协方差（第 7 章） | 每个回归可正则化，但整体兼容性更难 |
| 软件 | norm、jomo、REALCOM-impute、SAS PROC MI、Stata mi impute mvn | mice、SAS proc mi fcs、Stata mi impute chained |

若 $p$ 相对 $n$ 很大，协方差矩阵可能奇异或接近奇异；联合建模可用 ridge 参数稳定，FCS 则靠每个回归的变量选择或惩罚。两者都需要谨慎。

## 3.5 软件

- **序贯回归（单调）**：SAS `PROC MI`（会先检查单调，不满足则拒绝运行）；Stata `mi impute monotone`。
- **联合建模**：R `norm`（Schafer 算法的实现）；SAS `PROC MI`；Stata `mi impute mvn`；Windows 独立软件 REALCOM-impute；R `jomo`（第 9 章）。
- **FCS**：R `mice`（最流行）；SAS `proc mi fcs`；Stata `mi impute chained`。

软件会变；书中选择的只是作者日常使用的包，不构成对其他软件的否定。

## 3.6 讨论

### 3.6.1 偏态变量

若变量明显偏态，可以变换到近似正态、填补、再变换回来。但 Lee 与 Carlin（2017）指出：**怎么变换取决于变量间关系的形状**。

- 若关系在**未变换尺度**上是线性的，变换可能破坏线性、引入偏倚；
- 若关系在未变换尺度上是非线性的，变换可能是刻画关系的必要条件。

实践上先看单变量分布，再看变量间的散点图；不要机械地对所有偏态变量取对数。

### 3.6.2 收敛与数值问题

使用随机算法必须检查收敛：轨迹图、Gelman–Rubin、自相关。所有软件都能保存链，只是方便程度不同。

高风险情形：

- 变量之间高度相关（共线性）；
- 变量数相对样本量很大；
- 类别很多、稀疏单元格；
- 分布严重偏态或厚尾。

这些情形下，协方差矩阵可能不稳定，MCMC 可能混合很差。解决方向包括：合并类别、去掉冗余变量、ridge 稳定、改用 FCS 的惩罚回归，或改用第 5、6 章的方法。

### 3.6.3 本章之后

本章只处理连续变量。实践中很少有数据集只有连续变量，因此第 4 章讲二元与有序分类，第 5 章讲无序多分类。两章的核心问题是：**分类变量的条件分布没有多元正态那样的简单形式，FCS 与联合建模的等价性也不再成立**。

## 教学补充：三个容易混淆的「顺序」

1. **变量顺序**：单调模式下必须从缺失最少的变量补到缺失最多的变量。若先补后面的变量，它的回归协变量里就有未补的前面变量，算法不自洽。
2. **抽签顺序**：每次填补必须先抽 $\sigma^{*2}$，再抽 $\beta^{*}$，最后抽残差。若固定 $\hat\beta,\hat\sigma^2$ 重复抽残差，是 improper，组间方差偏小。
3. **迭代顺序**：Gibbs 的 burn-in 与 between 是两段不同的更新。burn-in 是为了到达平稳分布；between 是为了让相邻填补数据集独立。两者不能合并成一个「迭代次数」。

---

## 交互演示

### 图 3.1　单调缺失模式

```html
<div class="viz" data-viz id="viz-03-monotone">
  <div class="viz-head">
    <p class="viz-title">图 3.1　单调缺失模式与逐次退出</p>
    <p class="viz-sub">教学构造：90 个单位、5 次访视；每个单位一旦退出，后续访视全部缺失。滑块控制退出强度；个体按退出时间排序，颜色表示观测/缺失。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v3-sev">退出强度（越大越少退出） <output id="v3-sev-out">1.00</output></label>
        <input type="range" id="v3-sev" min="0.5" max="2.5" step="0.05" value="1">
      </div>
    </div>
    <div id="v3-mono-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v3-mono-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>观测</span>
      <span class="item"><span class="swatch" style="background:var(--line)"></span>缺失</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v3-mono-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var sev = document.getElementById("v3-sev");
    var out = document.getElementById("v3-sev-out");
    var read = document.getElementById("v3-mono-readout");
    var n = 90, J = 5;
    var labels = ["0 周", "2 周", "4 周", "8 周", "12 周"];

    function draw() {
      var a = +sev.value;
      out.textContent = a.toFixed(2);
      var L = [];
      for (var i = 0; i < n; i++) {
        var u = (i + 0.5) / n;
        L.push(Math.min(5, 1 + Math.floor(5 * (1 - Math.pow(u, a)))));
      }
      L.sort(function (x, y) { return y - x; });
      var counts = [0, 0, 0, 0, 0];
      for (var r = 0; r < n; r++) for (var j = 0; j < L[r]; j++) counts[j]++;

      var chart = new P.Chart(host, {
        height: 360,
        margin: { top: 24, right: 92, bottom: 54, left: 64 },
        xDomain: [0.4, 5.6], yDomain: [0, n],
        xTickValues: [1, 2, 3, 4, 5],
        xFormat: function (v) { return labels[v - 1]; },
        yLabel: "单位（按退出时间排序）"
      });
      chart.setScales().axes();
      for (var jj = 0; jj < J; jj++) {
        chart.rect(jj + 0.55, 0, 0.9, n,
                   { color: "var(--line)", opacity: 0.45 });
        chart.rect(jj + 0.55, n - counts[jj], 0.9, counts[jj],
                   { color: "var(--series-1)", opacity: 0.85 });
      }
      chart.text(chart.W - chart.m.right + 6, chart.y(n * 0.5),
                 "完整 " + (counts[4] / n * 100).toFixed(0) + "%",
                 { anchor: "start", size: 11, color: "var(--ink-2)" });
      read.innerHTML =
        "5 次访视的观测人数：<b>" + counts.join(" / ") + "</b>；" +
        "完成全部 5 次访视的单位：<b>" + counts[4] + " / " + n + "（" +
        (counts[4] / n * 100).toFixed(0) + "%）</b>。" +
        "<br>每一行是一个单位：左段为观测，右段为缺失。阶梯边界说明「一旦退出，后续全部缺失」，这就是单调模式。" +
        "若边界参差不齐（某次缺失、下次又观测），就不是单调模式，3.1 的序贯回归不再直接适用。";
    }
    sev.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 缺失模式是「阶梯」：每个单位只有一段连续的观测，之后全缺。这就是单调性。
2. 退出强度越大，阶梯越靠左，后期访视的观测人数越少，完成者比例越低。
3. 单调模式让「补后面变量」时前面变量的协变量都可用；非单调模式下这个前提破裂，必须转向 3.2 的联合建模。

### 图 3.2　条件正态：填补的核心公式

```html
<div class="viz" data-viz id="viz-03-cond">
  <div class="viz-head">
    <p class="viz-title">图 3.2　二元正态的边际与条件分布</p>
    <p class="viz-sub">教学构造：标准化二元正态，均值 0、方差 1。虚线是 Y₂ 的边际密度；实线是给定 Y₁ = y₁ 时 Y₂ 的条件密度。拖动 ρ 与 y₁ 看均值与方差怎样变化。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v3-rho">相关系数 ρ <output id="v3-rho-out">0.70</output></label>
        <input type="range" id="v3-rho" min="0" max="0.95" step="0.01" value="0.7">
      </div>
      <div class="ctl">
        <label for="v3-y1">给定 Y₁ <output id="v3-y1-out">1.00</output></label>
        <input type="range" id="v3-y1" min="-2.5" max="2.5" step="0.05" value="1">
      </div>
    </div>
    <div id="v3-cond-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v3-cond-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>边际 Y₂ ~ N(0,1)</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>条件 Y₂ | Y₁</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v3-cond-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var rs = document.getElementById("v3-rho");
    var ys = document.getElementById("v3-y1");
    var rOut = document.getElementById("v3-rho-out");
    var yOut = document.getElementById("v3-y1-out");
    var read = document.getElementById("v3-cond-readout");

    function draw() {
      var rho = +rs.value, y1 = +ys.value;
      rOut.textContent = rho.toFixed(2);
      yOut.textContent = y1.toFixed(2);
      var cm = rho * y1;
      var cv = 1 - rho * rho;
      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 26, right: 26, bottom: 50, left: 64 },
        xDomain: [-3.6, 3.6], yDomain: [0, 0.82],
        xLabel: "Y₂", yLabel: "密度"
      });
      chart.setScales().axes();
      var xs = P.linspace(-3.6, 3.6, 220);
      chart.line(xs.map(function (x) { return [x, P.dnorm(x, 0, 1)]; }),
                 { color: "var(--series-2)", width: 1.6, dash: "5 4", opacity: 0.8 });
      if (cv > 1e-6) {
        var sdc = Math.sqrt(cv);
        chart.line(xs.map(function (x) {
          var z = (x - cm) / sdc;
          return [x, Math.exp(-0.5 * z * z) / (Math.sqrt(2 * Math.PI) * sdc)];
        }), { color: "var(--accent)", width: 2.6 });
      }
      chart.vline(y1, { color: "var(--ink-3)", dash: "2 4", opacity: 0.5 });
      read.innerHTML =
        "ρ = <b>" + rho.toFixed(2) + "</b>，Y₁ = <b>" + y1.toFixed(2) + "</b>：" +
        "条件均值 = <b>" + cm.toFixed(3) + "</b>，条件方差 = <b>" + cv.toFixed(3) +
        "</b>，条件 SD = <b>" + Math.sqrt(cv).toFixed(3) + "</b>。" +
        "<br>条件均值 = ρ·(σ₂/σ₁)·(y₁−μ₁) + μ₂；条件方差 = σ₂²(1−ρ²)。" +
        "ρ 越大，条件均值越靠近 y₁、条件方差越小；ρ = 0 时条件分布就是边际分布。" +
        "<br>填补时，先抽参数（β、Ω），再用这个条件分布抽缺失值；两步都不能省。";
    }
    rs.addEventListener("input", draw);
    ys.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 条件均值随 $y_1$ 线性移动，斜率是 $\rho\sigma_2/\sigma_1$；标准化后就是 $\rho$。
2. 条件方差是 $\sigma_2^2(1-\rho^2)$，永远不超过边际方差；$\rho$ 越大，条件分布越窄。
3. 填补值不是「回归线」上的点，而是从条件分布中抽的随机点；只取均值会低估方差。

### 图 3.3　完整记录、全部可得与 MI

```html
<div class="viz" data-viz id="viz-03-compare">
  <div class="viz-head">
    <p class="viz-title">图 3.3　三种估计在各次访视的均值</p>
    <p class="viz-sub">教学模拟数据（n = 90，MAR 单调退出），非原书表 3.2。真值为设计均值；完整记录只保留 5 次访视都完成者（46 人）；全部可得用每次访视的观测者；MI 用序贯回归与 FCS 各 20 次填补。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v3-method">高亮方法</label>
        <select id="v3-method">
          <option value="all">全部</option>
          <option value="cr">完整记录</option>
          <option value="av">全部可得</option>
          <option value="seq">序贯 MI</option>
          <option value="fcs">FCS MI</option>
        </select>
      </div>
    </div>
    <div id="v3-compare-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v3-compare-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>真值</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>完整记录</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>全部可得</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>序贯 MI</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>FCS MI</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v3-compare-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var sel = document.getElementById("v3-method");
    var read = document.getElementById("v3-compare-readout");
    var visits = [1, 2, 3, 4, 5];
    var labels = ["0 周", "2 周", "4 周", "8 周", "12 周"];
    var series = {
      truth: { name: "真值", color: "var(--ink-3)", vals: [2.55, 2.50, 2.44, 2.38, 2.32], dash: "5 4", width: 1.8 },
      cr: { name: "完整记录", color: "var(--series-2)", vals: [2.603, 2.578, 2.539, 2.468, 2.421], width: 2.1 },
      av: { name: "全部可得", color: "var(--series-4)", vals: [2.544, 2.523, 2.467, 2.422, 2.421], width: 2.1 },
      seq: { name: "序贯 MI", color: "var(--series-1)", vals: [2.544, 2.523, 2.449, 2.379, 2.324], width: 2.4 },
      fcs: { name: "FCS MI", color: "var(--series-3)", vals: [2.544, 2.523, 2.448, 2.373, 2.324], width: 2.4 }
    };
    function draw() {
      var chosen = sel.value;
      var chart = new P.Chart(host, {
        height: 350,
        margin: { top: 26, right: 26, bottom: 54, left: 64 },
        xDomain: [0.8, 5.2], yDomain: [2.25, 2.65],
        xTickValues: visits,
        xFormat: function (v) { return labels[v - 1]; },
        yLabel: "平均 FEV₁（升）"
      });
      chart.setScales().axes();
      Object.keys(series).forEach(function (k) {
        var s = series[k];
        var dim = chosen !== "all" && chosen !== k;
        chart.line(visits.map(function (v, i) { return [v, s.vals[i]]; }),
                   { color: s.color, width: dim ? 1.2 : s.width, dash: s.dash, opacity: dim ? 0.18 : 1 });
        if (!dim) {
          chart.dots(visits.map(function (v, i) { return [v, s.vals[i]]; }),
                     { color: s.color, r: k === "truth" ? 2.5 : 3.2 });
        }
      });
      var focus = chosen === "all" ? ["cr", "av", "seq", "fcs"] : [chosen];
      read.innerHTML = focus.map(function (k) {
        var s = series[k];
        return "<b>" + s.name + "</b>：12 周 " + s.vals[4].toFixed(3) +
          "，与真值偏差 " + (s.vals[4] - 2.32 >= 0 ? "+" : "") + (s.vals[4] - 2.32).toFixed(3);
      }).join("；") +
        "。<br>完整记录与全部可得在末期偏高，因为它们只看到「幸存者」；MI 用全部 90 人的信息，最接近真值。";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 完整记录线与全部可得线在后期都高于真值，且差距随访视增加——这是退出依赖上一期低值造成的选择偏倚。
2. 序贯 MI 与 FCS MI 几乎重合，且贴近真值；这与 3.3.3 的等价性一致。
3. MI 的曲线不是「平滑真值」，它仍有抽样波动；不要期待逐点完全相等。

## 案例 3.2　设计一个单调模式的填补分析

某 COPD 试验有 5 次半年期 $\mathrm{FEV_1}$、基线 BMI 与年均急性加重率（取对数）。约 30% 患者退出，模式单调。实质模型是 3 年 $\mathrm{FEV_1}$ 对治疗组与基线的回归。

分析步骤：

1. **检查模式**：按访视排序，确认每个患者只有一段连续观测；若有非单调的零星缺失，先用联合建模补少数几个值，或直接改用 FCS。
2. **选变量**：所有 5 次 $\mathrm{FEV_1}$、基线 BMI、log 急性加重率都进填补模型；治疗组也进（完全观测）。实质模型只含治疗组与基线，但填补模型要更宽。
3. **按治疗组分别填补**：若治疗组与变量关系不同（交互），合并填补会错；按组分别填补等价于允许所有参数随组变化。若样本量允许，优先分组。
4. **选 K 与迭代**：先 K=20、burn-in 1000、between 500；若 FMI 大或要报告 p 值，增到 50–100。
5. **检查收敛**：看 $\beta$ 与 $\Omega$ 元素的轨迹；若趋势未消，增加 burn-in。
6. **拟合实质模型**：对每个完整数据集拟合 3 年 $\mathrm{FEV_1}$ ~ 治疗 + 基线，Rubin 规则合并治疗效应。
7. **敏感性**：改变退出机制假设（MNAR delta 调整，第 10 章）；比较完整记录、全部可得与 MI。

> 本案例是**教学构造**，不是原书练习 3 的再现。

## R 复算：单调模式、序贯 MI 与 FCS

`code/chapter-03.R` 是教学实现，不是原书代码；数据为教学构造，非原书数据。2026-11-19 在 R 4.6.0 实跑，退出码 0，输出如下（原样贴入）：

```text
=== 1. 教学构造的单调缺失纵向数据 ===
n = 90，5 次访视（0, 2, 4, 8, 12 周），多元正态，AR(1) 协方差。
退出机制：第 3 次访视起，退出概率依赖上一次观测值；值越低越容易退出（MAR，单调）。

各次访视的观测人数： 90 90 75 56 46 
是否单调： TRUE 

=== 2. 各次访视均值：真值、完整记录、全部可得、序贯 MI、FCS MI ===
 访视  真值 完整记录 全部可得 序贯MI 序贯SE FCS_MI FCS_SE
 0 周  2.55 2.603    2.544    2.544  0.032  2.544  0.032 
 2 周  2.50 2.578    2.523    2.523  0.033  2.523  0.033 
 4 周  2.44 2.539    2.467    2.449  0.032  2.448  0.032 
 8 周  2.38 2.468    2.422    2.379  0.044  2.373  0.048 
 12 周 2.32 2.421    2.421    2.324  0.047  2.324  0.059 

完整记录人数 = 46 ；全部可得人数 = 90 90 75 56 46 

=== 3. 与真值的偏差 ===
 访视  完整记录 全部可得 序贯MI FCS_MI
 0 周  0.053    -0.006   -0.006 -0.006
 2 周  0.078     0.023    0.023  0.023
 4 周  0.099     0.027    0.009  0.008
 8 周  0.088     0.042   -0.001 -0.007
 12 周 0.101     0.101    0.004  0.004

读法：完整记录只保留 5 次访视都完成的人，末期偏差最大；
全部可得在末期只用到幸存者，也偏高；MI 使用全部信息，偏差最小。

=== 4. FMI 与 95% 区间（序贯 MI） ===
 访视  mean  se    fmi   lo    hi   
 0 周  2.544 0.032 0.000 2.481 2.607
 2 周  2.523 0.033 0.000 2.458 2.588
 4 周  2.449 0.032 0.136 2.387 2.512
 8 周  2.379 0.044 0.358 2.291 2.467
 12 周 2.324 0.047 0.287 2.231 2.416

注：0 周与 2 周无缺失，FMI 接近 0，区间与完整数据几乎相同；
4 周以后 FMI 明显大于 0，区间随之变宽。FMI 不只由缺失人数决定，
还取决于该变量与其余变量的关联强度与缺失机制。

=== 5. 二元正态的条件分布（图 3.2 的数值核对） ===
标准化二元正态，rho = 0.7 ，给定 Y1 = 1 ：
E(Y2 | Y1) = 0.7 ；Var(Y2 | Y1) = 0.51 ；SD = 0.7141 
条件均值 = rho * (sigma2/sigma1) * (y1 - mu1) + mu2；
条件方差 = sigma2^2 * (1 - rho^2)。
```

**读这个输出时要抓住的四点**：

- **单调性检查通过**（`TRUE`），各次访视人数 90 / 90 / 75 / 56 / 46；完成者 46 人。
- **完整记录在 12 周偏高 0.101 升**，全部可得也偏高 0.101；MI 的偏差只有 0.004。序贯 MI 与 FCS 几乎相同（12 周均为 2.324），符合 3.3.3 的等价性。
- **FMI 不是缺失比例的单调函数**：8 周缺失比 12 周少（56 vs 46），但 FMI 更大（0.358 vs 0.287），因为 8 周变量与其余变量的关联/缺失机制不同。FMI 取决于分析问题，不只是缺失人数。
- **SE 随缺失增加**：4 周 0.032、8 周 0.044、12 周 0.047；FCS 在 12 周的 SE 更大（0.059），反映其抽样波动。

## 练习

<div class="exercise">
<div class="ex-num">练习 3.1　单调模式识别</div>
<p>某纵向数据集有 4 次访视。患者 A 在第 3 次缺失、第 4 次观测；患者 B 在第 2、3 次缺失、第 4 次观测；患者 C 在第 3、4 次缺失。哪些患者符合单调模式？整个数据集是否单调？</p>
<details><summary>展开答案</summary>
<div><p>只有 C 符合「一旦缺失，后续全缺」。A 和 B 都在缺失后又出现观测，破坏单调性。因此整个数据集不是单调的，3.1 的序贯回归不能直接按访视顺序使用；需要联合建模或 FCS（或先补少数非单调值）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.2　自由度</div>
<p>在单调模式第 $j=4$ 个回归中，$n_4=60$。模型含截距与 3 个斜率。若 $\hat\sigma_4^2=0.25$，抽到 $z=55$，求 $\sigma_4^{*2}$。自由度为什么不是 59？</p>
<details><summary>展开答案</summary>
<div><p>$\sigma_4^{*2}=0.25\times(60-4)/55=0.25\times56/55=0.2545$。自由度是 $n_j-j=60-4=56$，因为模型有 4 个参数（截距 + 3 个斜率），残差自由度是 $n-j$。用 59 会高估 $\sigma^2$ 的抽样变异，导致填补值过度分散。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.3　条件正态</div>
<p>设 $(Y_1,Y_2)$ 服从二元正态，$\mu_1=10,\mu_2=20,\sigma_1=2,\sigma_2=3,\rho=0.6$。给定 $Y_1=12$，求 $Y_2$ 的条件均值与条件方差。</p>
<details><summary>展开答案</summary>
<div><p>条件均值 $=20+0.6\times(3/2)\times(12-10)=20+1.8=21.8$。条件方差 $=9\times(1-0.36)=5.76$，条件 SD $=2.4$。填补时从这个 $N(21.8,5.76)$ 抽，而不是直接填 21.8。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.4　Gibbs 的三步</div>
<p>写出多元正态填补模型在有缺失数据时的一次 Gibbs 迭代。为什么第 3 步要逐个单位做，而不能用同一个条件分布？</p>
<details><summary>展开答案</summary>
<div><p>（1）$\beta^r\sim N(\bar Y^{r-1},n^{-1}\Omega^{r-1})$；（2）$(\Omega^{-1})^r\sim W\{n-1,(S^{r-1})^{-1}\}$；（3）对每个有缺失的单位，按它自己的观测/缺失分块，从 $N(\beta_2+\Omega_{21}\Omega_{11}^{-1}(Y_O-\beta_1),\Omega_{22}-\Omega_{21}\Omega_{11}^{-1}\Omega_{12})$ 抽缺失部分；然后更新 $\bar Y,S$。每个单位的缺失模式不同，观测变量的集合与分块都不同，所以条件分布不同，不能共用一个。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.5　burn-in 与 between</div>
<p>某 Gibbs 填补设置 burn-in = 1000、between = 500、K = 20。总迭代次数是多少？若把 between 改成 1，会对 $B$ 产生什么影响？</p>
<details><summary>展开答案</summary>
<div><p>总迭代约 $1000+20\times500=11000$（最后一次后可能不再需要 between，按实现略有差异）。若 between = 1，相邻填补数据集高度相关，$K$ 个 $Q_k$ 不能视为近似独立的后验抽样，组间方差 $B$ 会被低估，进而低估 $T$、区间过窄。between 的作用就是降低这种自相关。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.6　FCS 与 Gibbs 的差别</div>
<p>说明 FCS 与标准 Gibbs 的两个关键差别。为什么说 FCS 是「穷人的 Gibbs」？在什么条件下两者等价？</p>
<details><summary>展开答案</summary>
<div><p>差别：（1）FCS 的每个回归只用响应可观测的单位拟合，标准 Gibbs 用全部单位（含当前填补值）；（2）FCS 在变量之间循环，标准 Gibbs 在参数之间循环；二元情形下 FCS 抽 6 个参数而联合模型只有 5 个，多出的一个被丢弃。称「穷人的 Gibbs」是因为它不具备标准 Gibbs 的理论保证。Hughes et al. (2014) 与 Liu et al. (2013) 证明：在多元正态、先验适当选取时，FCS 与联合分布的 Gibbs 等价。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.7　Kronecker 积</div>
<p>设 $W_i=(1,X_{i1},X_{i2})$，$\mathbf Y_i=(Y_{i1},Y_{i2})^{\top}$。写出 $Z_i=I_2\otimes W_i$ 的维数与显式形式，并说明 $\beta$ 的维数。</p>
<details><summary>展开答案</summary>
<div><p>$W_i$ 是 $1\times3$，$I_2$ 是 $2\times2$，$Z_i$ 是 $2\times6$：第一行为 $(W_i,0,0,0)$，第二行为 $(0,0,0,W_i)$。$\beta=(\beta_{01},\beta_{11},\beta_{21},\beta_{02},\beta_{12},\beta_{22})^{\top}$，维数 $6\times1$。这样 $Z_i\beta=(\beta_{01}+\beta_{11}X_{i1}+\beta_{21}X_{i2},\ \beta_{02}+\beta_{12}X_{i1}+\beta_{22}X_{i2})^{\top}$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.8　偏态变量</div>
<p>某变量明显右偏。研究者取对数后填补，再变换回来。什么情况下这个做法可能引入偏倚？应该先检查什么？</p>
<details><summary>展开答案</summary>
<div><p>若该变量与其他变量的关系在原始尺度上是线性的，取对数会破坏线性，填补模型在变换尺度上正确、回到原始尺度后关系错了，可能引入偏倚（Lee & Carlin 2017）。应先看原始尺度的散点图与残差：若关系线性，考虑不变换或用保序变换；若关系非线性，变换可能是必要的。还要检查变换后是否近似正态、填补值变换回来是否合理。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.9　软件选择</div>
<p>某数据有 8 个连续变量、缺失模式非单调、样本量 500。你会在 R 中选 `norm`、`jomo` 还是 `mice`？各有什么理由？</p>
<details><summary>展开答案</summary>
<div><p>若假定多元正态且想要联合建模，`norm` 或 `jomo` 都可；`norm` 是 Schafer 算法的直接实现，`jomo` 更适合多水平/混合类型。`mice` 的 FCS 最容易上手，且在多元正态下与联合建模等价；若模式非单调、变量间可能有非线性，`mice` 更灵活。实际选择还看是否需要先验、是否多水平、是否需要诊断输出。三者在本章设定下应给出相近结果。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.10　读表</div>
<p>某研究表格给出：完整记录 12 周均值 2.42（SE 0.05），全部可得 2.42（SE 0.05），REML 2.32（SE 0.05），序贯 MI 2.32（SE 0.05），Gibbs MI 2.32（SE 0.05）。请解释为什么前两者相同、后三者相同，以及这说明什么。</p>
<details><summary>展开答案</summary>
<div><p>12 周时只有完成者仍有观测，所以「完整记录」与「全部可得」用的是同一批人，估计相同。REML 在 MAR（给定历史）下使用全部纵向信息，序贯 MI 与 Gibbs MI 都近似同一联合模型，因此三者接近。前两者与后三者的差距就是选择偏倚：退出者系统性不同，只看幸存者会高估。这说明在单调纵向数据中，MI 的价值是恢复了退出者的信息。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 一句话解释 |
|---|---|---|
| 单调缺失模式 | monotone missingness pattern | 一旦某变量缺失，后续变量全缺 |
| 序贯回归填补 | sequential regression imputation | 按变量顺序逐个回归填补 |
| 联合建模 | joint modelling | 显式指定所有变量的联合分布 |
| 多元正态模型 | multivariate normal model | 连续变量的标准联合模型 |
| 完全条件设定 | full conditional specification (FCS) | 对每个变量用其余变量的条件模型 |
| 链式方程填补 | imputation by chained equations (ICE) | FCS 的旧称 |
| 条件正态分布 | conditional normal distribution | 给定部分变量时另一部分的正态分布 |
| 分块协方差 | partitioned covariance matrix | 条件分布公式的核心 |
| Wishart 分布 | Wishart distribution | 精度矩阵的共轭后验 |
| 逆 Wishart | inverse Wishart | 协方差矩阵的后验 |
| 充分统计量 | sufficient statistics | 均值与平方和交叉积矩阵 |
| 预热 | burn-in | 达到平稳前丢弃的迭代 |
| 填补间间隔 | between-imputation interval | 相邻填补数据集之间的迭代数 |
| 混合 | mixing | 链在后验中探索的效率 |
| 轨迹图 | trace plot | 检查收敛的常用图 |
| 残差极大似然 | restricted maximum likelihood (REML) | 纵向/混合模型的常用估计 |
| Kronecker 积 | Kronecker product | 构造多响应设计矩阵的工具 |
| 哑变量 | dummy indicator | 分类变量进入回归的编码 |
| 选择偏倚 | selection bias | 只分析观测者造成的偏差 |
| 退出 | dropout | 纵向研究中不再回访 |
| 可忽略性 | ignorability | MAR + 参数 distinctness |
| 偏态变换 | transformation for skewness | 先变换、填补、再变换回来 |
| 收敛诊断 | convergence diagnostics | 判断 MCMC 是否平稳 |
| 共线性 | collinearity | 变量高度相关导致矩阵不稳 |

## 易错点

1. **把非单调模式硬套序贯回归。** 若某单位在缺失后又观测，前面变量的回归无法由「完整记录」估计；应改用联合建模/FCS。
2. **填补顺序颠倒。** 必须先补缺失少的变量，再补缺失多的；否则协变量里用的是未填补的缺失值。
3. **用 $n_j-1$ 代替 $n_j-j$。** 自由度算错会高估残差方差，填补值过度分散。
4. **固定参数重复填补。** 只抽残差、不抽 $\beta$ 与 $\sigma^2$，是 improper，组间方差偏小。
5. **Gibbs 每次迭代都取一个数据集。** 相邻数据集高度相关，$B$ 低估；要用 between 间隔。
6. **忽略 burn-in。** 链未到平稳分布时取出的填补值不是后验样本。
7. **认为 FCS 一定是「正确」的。** 在多元正态下可等价；混合类型/非线性/多水平下全条件可能不相容。
8. **把分类变量当连续变量填补。** 会产生非整数值、超出取值范围的填补；第 4、5 章处理。
9. **对偏态变量机械取对数。** 若原始尺度关系线性，变换可能引入偏倚。
10. **只看点估计，不看 FMI 与收敛。** MI 的结果需要诊断；FMI 大时 K 要增加。
11. **忘记把辅助变量放进填补模型。** 漏掉与缺失相关的变量会使 MAR 不可信、点估计有偏。
12. **把「完整记录」与「全部可得」混为一谈。** 前者只用完成者，后者用每次访视的所有观测者；在末期两者可能相同，在早期不同。

## 原书问题记录

1. **译本页码是 PDF 物理页。** 本章译本源信息写「原书第 103–117 页」，对应印刷页 81–95；引用减 22。
2. **部分公式在译本中是图片或被截断。** (3.1)、(3.2)、(3.5)、(3.6)、(3.8)、(3.10) 按英文正文与标准多元正态理论重写；编号对应原书，排版可能不同。
3. **表 3.1 与表 3.2 的数值未复制。** 本讲只转述定性结论；R 复算使用教学构造数据，不能与原表逐格对照。
4. **图 3.1（原书轨迹图）未复制。** 本讲的图 3.1 是教学构造的单调模式图，不是原书图。
5. **原书例 3.1 的哮喘数据未下载。** 书主页提供数据；本教程未使用，以免把教学模拟冒充原书数据。
6. **Hughes et al. (2014)、Liu et al. (2013) 的等价性只给结论。** 证明涉及先验与条件分布的相容性，本讲不展开。
7. **软件版本会变。** 书中提到 norm、jomo、REALCOM-impute、SAS/Stata 命令；本教程只在 R 4.6.0 实测 `mice`，未测 Stata/SAS。
8. **练习 3 的 COPD 伪数据未提供。** 本讲案例 3.2 是教学构造，不是原书练习数据的再现。
9. **Lee & Carlin (2017) 的细节只给结论。** 变换与否取决于关系形状；本讲未复现其模拟。

## 复习清单

- [ ] 能判断一个缺失模式是否单调
- [ ] 能写出序贯回归填补的两步算法
- [ ] 能解释 $\sigma_j^{*2}=\hat\sigma_j^2(n_j-j)/z$ 的由来
- [ ] 能说明为什么填补顺序不能颠倒
- [ ] 能用联合分布分解证明序贯回归的合理性
- [ ] 能写出多元正态填补模型与参数个数
- [ ] 能写出 $\beta\mid\Omega,Y$ 与 $\Omega^{-1}\mid Y$ 的后验
- [ ] 能写出条件正态的均值与方差公式
- [ ] 能描述 Gibbs 的五个更新步骤
- [ ] 能说明 burn-in 与 between 的区别
- [ ] 能写出 REML 近似后验的三步
- [ ] 能写出带协变量模型的 $Z_i=I_2\otimes W_i$
- [ ] 能描述 FCS 的一个循环
- [ ] 能说明 FCS 为什么不是真正的 Gibbs
- [ ] 能说出 FCS 与联合建模等价的条件
- [ ] 能比较联合建模与 FCS 的优缺点
- [ ] 能说出至少三个多元正态填补的软件
- [ ] 能解释偏态变量变换的风险
- [ ] 能列出收敛诊断的常用工具
- [ ] 能解释完整记录、全部可得、REML、MI 在纵向数据中的差异
- [ ] 能说明为什么 FMI 不由缺失比例单独决定
- [ ] 能根据变量类型选择第 3/4/5 章的方法
- [ ] 能说出下一讲的核心：二元与有序分类的填补

> **下一讲**：[第 4 章　二元与有序数据的多重填补](04-binary-and-ordinal.html) —— 从连续变量转到分类变量：logistic 与 proportional odds 模型、潜在正态构造、FCS 的相容性问题。
