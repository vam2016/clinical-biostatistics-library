# 第 4 章　二元与有序数据的多重填补

## 学习目标

读完这一讲，你应该能够：

1. 把第 3 章的序贯回归填补改写成单调模式下的 logistic 回归填补。
2. 写出二元填补中 $\beta^{*}$ 的抽签分布与 $\pi^{*}$ 的计算。
3. 说明二项与有序变量在序贯算法中的替换方式。
4. 描述「把二元变量当连续、填补后取整」的联合正态做法。
5. 比较简单取整、抛硬币与自适应取整，并写出自适应阈值公式。
6. 说明自适应取整为什么在概率接近 0 或 1 时保留更多变异。
7. 写出潜正态模型与 probit 模型的等价关系。
8. 描述 Albert–Chib 的潜正态 Gibbs 抽样。
9. 写出连续 + 二元变量的联合模型与条件正态抽签。
10. 说明为什么潜正态模型的协方差矩阵要逐元素用 Metropolis–Hastings 更新。
11. 写出有序潜正态模型与比例 probit 模型，并描述切点更新。
12. 解释 FCS 在二元 + 连续数据下为什么不再是严格的 Gibbs。
13. 识别完美预测，并说明它为什么会让 MI 结果崩坏。
14. 描述 White 等（2010）的增广算法与潜正态的界约束两种补救。
15. 根据数据规模、缺失比例与概率范围选择 FCS、联合正态或潜正态方法。

## 先修检查

- **logistic 回归**：logit、expit、MLE、信息矩阵、Wald 标准误。第 1、2 讲用过。
- **probit 模型**：$\Pr(Y=1)=\Phi(\beta^{\top}x)$，与 logit 的关系。
- **多元正态条件分布**：第 2 讲附录 B、第 3 讲 3.2 节。
- **Gibbs 与 Metropolis–Hastings**：第 2 讲附录 A。
- **有序回归**：比例优势/比例 probit、切点。若没学过，本讲 4.3.1 会给最小必需。

缺先修时，先记住三件事：**二元变量没有「残差」**、**潜正态把二分看成阈值**、**完美预测会让 MLE 发散**。

---

## 4.1 单调缺失模式下的序贯填补

沿用第 3 章记号：$\mathbf Y_1$ 完全观测，缺失模式单调，数据 MAR。设 $j=2,\ldots,p$ 依次处理，$\mathbf Y_j$ 是第一个二元变量。把线性回归换成 logistic 回归即可。

### 4.1.1 算法

1. 设 $Y_{i,j}$ 已观测的单位有 $n_j$ 个。构造回归矩阵
   $$
   \mathbf W=(\mathbf 1,\mathbf Y_1,\ldots,\mathbf Y_{j-1}),
   $$
   其行 $\mathbf w_i$ 对应第 $i$ 个单位。拟合
   $$
   \operatorname{logit}\Pr(Y_{i,j}=1)=\mathbf w_i^{\top}\boldsymbol\beta_j,
   \tag{4.1}
   $$
   得到 MLE $\hat{\boldsymbol\beta}_j$ 与协方差
   $$
   \hat{\boldsymbol\Sigma}_j=(\mathbf W^{\top}\hat{\mathbf V}^{-1}\mathbf W)^{-1},
   \qquad
   \hat{\mathbf V}=\operatorname{diag}\{\hat\pi_{i,j}(1-\hat\pi_{i,j})\}.
   $$

2. 抽签：

   (a) 从 $N(\hat{\boldsymbol\beta}_j,\hat{\boldsymbol\Sigma}_j)$ 抽 $\boldsymbol\beta_j^{*}$；

   (b) 对每个缺失的 $Y_{i,j}$，计算
   $$
   \pi_{i,j}^{*}=\operatorname{expit}(\mathbf w_i^{\top}\boldsymbol\beta_j^{*}),
   $$
   并从 Bernoulli$(\pi_{i,j}^{*})$ 抽 $Y_{i,j}^{*}$。

对 $j=2,\ldots,p$ 走完一遍，得到一个完整数据集；重复得到 $K$ 个。

**与连续情形的区别**：

- 没有 $\sigma^{2*}$ 的抽签；二元变量的方差由均值决定，$\pi(1-\pi)$。
- $\beta^{*}$ 的协方差直接用 MLE 的渐近协方差，不再乘 $\sigma^{*2}$。
- 填补值只能是 0 或 1，不能是小数。

### 4.1.2 二项与有序变量

- **二项数据**：$Y_{i,j}$ 是 $m_{i,j}$ 次试验的成功数，$m_{i,j}$ 已知。把 (4.1) 换成二项回归，步骤 2(b) 从 $\operatorname{Bin}(m_{i,j},\pi_{i,j}^{*})$ 抽。
- **有序数据**：若满足比例优势模型（McCullagh, 1980），把 (4.1) 换成有序 logistic 回归，步骤 2(b) 从相应的有序 logistic 分布抽。

### 4.1.3 单调模式下的完美预测

当 $j$ 较大、协变量较多时，某些单元格可能所有观测都是 1 或都是 0。此时：

- $\hat\beta_j$ 的某些分量趋于 $\pm\infty$；
- $\hat\Sigma_j$ 的对应方差极大；
- 抽出的 $\beta_j^{*}$ 可能符号相反、绝对值很大；
- $\pi_{i,j}^{*}$ 接近「拟合概率的反面」，填补值系统性错误。

这不是罕见的数值小问题，而是二元 MI 的**主要陷阱**。4.6 节专门处理。

## 4.2 用多元正态分布联合建模：先当连续，再取整

非单调模式下，一个简单而有吸引力的做法是：

1. 把二元、二项、有序变量都当作连续变量，用第 3 章的多元正态算法填补；
2. 对离散变量的连续填补值取整到合法取值；
3. 用取整后的数据拟合实质模型。

若这些变量完全观测、只作为协变量，把二元变量当连续等价于「以它的线性函数为条件」，与直接放进回归模型没有实质差别。若它们本身有缺失，取整方式就很重要。

### 4.2.1 三种取整方式

Bernaards 等（2007）比较了三种：

1. **简单取整**：取最近的 0 或 1。
2. **抛硬币**：若填补值 $\le 0$ 取 0，$\ge 1$ 取 1；否则以概率 $Y_{i,j}$ 取 1。
3. **自适应取整**：按每个填补数据集的均值调整阈值。

自适应取整的步骤：

1. 对第 $k$ 个填补数据集中的二元变量 $j$，计算观测值（0/1）与连续填补值的总均值 $\bar Y_{j,k}$。
2. 构造阈值
   $$
   c_{j,k}=\bar Y_{j,k}-\Phi^{-1}(\bar Y_{j,k})\sqrt{\bar Y_{j,k}(1-\bar Y_{j,k})}.
   \tag{4.2}
   $$
3. 把连续填补值 $\le c_{j,k}$ 重新编码为 0，$>c_{j,k}$ 为 1；观测值不变。

**为什么这样定阈值**：把连续填补值近似看成
$$
X\sim N\{\bar Y,\ \bar Y(1-\bar Y)\}.
$$
取 $c=\bar Y-\Phi^{-1}(\bar Y)\sqrt{\bar Y(1-\bar Y)}$，则
$$
\Pr(X\le c)=\Phi\!\left(\frac{c-\bar Y}{\sqrt{\bar Y(1-\bar Y)}}\right)
=\Phi\{-\Phi^{-1}(\bar Y)\}=1-\bar Y.
$$
所以取整后 0 的比例约为 $1-\bar Y$、1 的比例约为 $\bar Y$，**均值被保留**。当 $\bar Y$ 接近 0 或 1 时，阈值离 $\bar Y$ 更远，取整保留的变异更大；简单取整在同样的尾部会过度确定。

### 4.2.2 模拟证据

Bernaards 等（2007）考察了边际比例、优势比、组间均值差与 logistic 回归系数的偏倚与覆盖率：

- 抛硬币最差；
- 自适应取整略优于简单取整；
- 除「结局罕见时 logistic 截距」外，自适应取整的偏倚低于 12%，通常小得多；
- 95% 区间覆盖率全部高于 90%，但在 50% 缺失、真实比例低于 0.1 时离名义水平最远。

实践建议：**优先自适应取整**；若潜在概率在 0.1–0.9 之间，通常表现满意。

### 4.2.3 二项与有序

- **二项**：把 $Y_{i,j}$ 当连续、取整到 $0,\ldots,m_{i,j}$ 的最近整数。也可以用 $p_{i,j}=Y_{i,j}/m_{i,j}$ 作响应，取整到 $(0,1)$ 后再从 $\operatorname{Bin}(m_{i,j},p_{i,j})$ 抽；但抛硬币的模拟结果不支持后者。
- **有序**：简单取整回有序得分通常足够；自适应取整的额外收益有限。

## 4.3 用潜正态变量为二元数据建模

取整法的覆盖率仍可能不理想，尤其在事件概率很小或很大时。替代方案是给每个二元变量一个**潜正态变量** $Z_{i,j}$：

$$
Y_{i,j}=0\iff Z_{i,j}\le 0,\qquad
Y_{i,j}=1\iff Z_{i,j}>0.
$$

潜正态变量与连续变量一起服从多元正态，只需把二元对应的方差固定为 1。

### 4.3.1 与 probit 模型等价

考虑单个二元变量与仅含截距的 probit 回归：

$$
\Pr(Y_i=1)=\Phi(\beta).
\tag{4.3}
$$

令 $Z_i\sim N(\beta,1)$，$Y_i=1\iff Z_i>0$，则

$$
\Pr(Y_i=1)=\Pr(Z_i>0)=\Pr(Z_i-\beta>-\beta)=1-\Phi(-\beta)=\Phi(\beta).
\tag{4.4}
$$

所以潜正态表述与 probit 模型完全等价。probit 与 logit 的拟合概率差别很小：probit 的线性预测子约为 logit 的 $0.6$ 倍。图 4.2 画 $\Phi(0.6x)$ 与 $\operatorname{expit}(x)$，两者几乎重合。

### 4.3.2 Albert–Chib 抽样

最简单情形（单变量、仅截距）：

1. 初始化 $\beta^0=0$。对 $r=1,2,\ldots$：

   (a) 对每个 $i$，提议 $Z_i^{*}\sim N(\beta^{r-1},1)$；

   (b) 若 $Y_i=1$ 且 $Z_i^{*}>0$，或 $Y_i=0$ 且 $Z_i^{*}\le 0$，接受并令 $Z_i^{r}=Z_i^{*}$；否则重抽。

2. 由于 $\operatorname{Var}(Z)=1$，抽
   $$
   \beta^{r}\sim N(\bar Z^{r},1/n),\qquad
   \bar Z^{r}=\frac1n\sum_i Z_i^{r}.
   $$

第 1 步是「在截断正态上抽签」；可以用逆累积分布函数直接抽，避免拒绝：

- 计算条件正态下 $Z<0$ 的概率 $p_i$；
- 若 $Y_i=0$，从 $\operatorname{Unif}[0,p_i]$ 抽 $u_i$；否则从 $\operatorname{Unif}[p_i,1]$ 抽；
- 令 $Z_i=\Phi_c^{-1}(u_i)$，$\Phi_c^{-1}$ 是条件正态的逆累积分布。

### 4.3.3 连续 + 二元

设 $\mathbf Y_1$ 连续、$\mathbf Y_2$ 二元。联合模型为

$$
\begin{pmatrix}\mathbf Y_{i,1}\\ Z_{i,2}\end{pmatrix}
\sim N_2\left(
\begin{pmatrix}\beta_{0,1}\\ \beta_{0,2}\end{pmatrix},
\begin{pmatrix}
\Omega_{11}&\Omega_{12}\\
\Omega_{21}&1
\end{pmatrix}
\right),
\tag{4.5}
$$

注意 $\operatorname{Var}(Z_{i,2})=1$ 的约束。给定 $Y_{i,1}$，条件分布为

$$
Z_{i,2}\mid Y_{i,1}\sim
N\!\left(
\beta_{0,2}+\frac{\Omega_{21}}{\Omega_{11}}(Y_{i,1}-\beta_{0,1}),
\ 1-\frac{\Omega_{21}^{2}}{\Omega_{11}}
\right).
\tag{4.6}
$$

模型有 4 个自由参数：$\beta_{0,1},\beta_{0,2},\Omega_{11},\Omega_{21}$。

### 4.3.4 Gibbs 与 Ω 的逐元素更新

初始化 $\beta_{0,1}^0,\beta_{0,2}^0,\Omega^0$（可用完整记录的边际估计）。第 $r$ 步：

1. 对每个 $i$：

   (a) 用 (4.6) 抽提议 $Z_{i,2}^{*}$；

   (b) 若符号与 $Y_{i,2}$ 一致，接受；否则重抽。

2. 给定 $(\mathbf Y_1,\mathbf Z_2^r)$，更新 $\Omega$ 的元素。**麻烦**：$\Omega_{22}=1$ 的约束使你不能直接抽 Wishart。Browne（2006）建议逐元素用 Metropolis–Hastings：

   - 提议 $\Omega_{k,l}^{*}\sim N(\Omega_{k,l},\gamma_{k,l}^{2})$；
   - 检查替换后矩阵正定；不正定就重抽；
   - 以似然比乘先验比的概率接受（对称提议，Hastings 比为 1）。

3. 给定 $(\mathbf Y_1,\mathbf Z_2^r)$，抽
   $$
   (\beta_{0,1}^{r},\beta_{0,2}^{r})\sim N_2\left(
   (\bar Y_1,\bar Z_2^{r})^{\top},\ n^{-1}\Omega^{r}
   \right).
   $$

**提议方差**：Browne（2006）建议以约 50% 接受率为目标。REALCOM-impute 默认：

- 方差项：$\gamma_{l,l}=\Omega_{l,l}\sqrt{2\times5.8/n}$；
- 协方差项：$\gamma_{k,l}=0.1\sqrt{\Omega_{k,k}\Omega_{l,l}}$；
- 方差项的负提议立即拒绝。

### 4.3.5 缺失值

- 二元 $Y_{i,2}$ 缺失：从条件正态 (4.6) 抽 $Z_{i,2}^{r}$；若 $Z>0$ 令 $Y=1$，否则 $Y=0$。
- 连续 $Y_{i,1}$ 缺失：先从边际 $N(\beta_{0,2}^{r-1},1)$ 抽 $Z_{i,2}^{r}$，按符号接受/拒绝；再从给定 $Z_{i,2}^{r}$ 的条件正态抽 $Y_{i,1}^{r}$。

### 4.3.6 从 EM 取初值

probit 模型没有充分统计量，EM 实现较麻烦。一个近似办法：把二元响应当连续，1 编码为 2.5、0 编码为 −2.5，跑 EM 得到初值，并初步检查模型是否可估。这个编码使正态近似的均值与 probit 的尺度大致对齐。

### 4.3.7 多于两个变量；二项数据

- $p$ 个变量时，条件正态 (4.6) 从 $p$ 元正态算出；$\Omega_{1,2}$ 是向量，逐元素用 MH 更新。
- 二项数据（$m_{i,j}>1$）：最简单用方差稳定变换
  $$
  Z_{i,j}=\arcsin\sqrt{Y_{i,j}/m_{i,j}},
  $$
  把 $Z$ 当正态响应。也可以为每次试验抽一个潜正态（协方差为 0），但计算量大。$m$ 大于 3 左右时，正态近似 + 取整通常够用。

### 4.3.8 有序数据的潜正态模型

设有序变量 $Y_i\in\{1,\ldots,M\}$，$\pi_{i,m}=\Pr(Y_i=m)$，$\gamma_{i,m}=\Pr(Y_i\le m)$。比例 probit 模型为

$$
\Phi^{-1}(\gamma_{i,m})=\alpha_m-\mathbf x_i^{\top}\boldsymbol\beta,
\qquad m=1,\ldots,M-1.
\tag{4.9}
$$

令 $\alpha_0=-\infty,\alpha_M=\infty$，则等价于

$$
Y_i=m\iff \alpha_{m-1}<Z_i\le\alpha_m,\qquad Z_i\sim N(0,1),
\tag{4.11}
$$

其中 $\mathbf x_i^{\top}\beta$ 被吸收进切点？更常见的写法是 $Z_i\sim N(\mathbf x_i^{\top}\beta,1)$、$Y_i=m\iff \alpha_{m-1}<Z_i\le\alpha_m$；书中 (4.11) 采用 $Z\sim N(0,1)$ 并把线性预测子放进切点。两种参数化等价，切点的解释不同。本讲按 (4.11) 的「切点含协变量」形式理解即可。

**切点更新**：

- Albert–Chib/Chib–Greenberg 的区间抽样：对每个 $\alpha_m$，找出当前潜正态值中「小于 $\alpha_m$ 的最大值」与「大于 $\alpha_m$ 的最小值」，在这个区间内均匀抽。简单，但更新慢，尤其样本大时区间很窄。
- Cowles（1996）的 MH：对每个 $\alpha_m$ 提议 $\alpha^{*}\sim N(\alpha_m^{r-1},\nu^{2})$，用似然比接受；取 $\nu^{2}=5.8/n$。这是更常用的做法。

**连续 + 有序**：联合模型对 $(\mathbf Y_1,\mathbf Z_2)$ 取多元正态，约束 $\beta_{0,2}=0$（有序变量的位置由切点吸收），$\operatorname{Var}(Z_2)=1$。Gibbs 依次更新 $\alpha$、$\mathbf Z_2$、$\Omega$、$\beta_{0,1}$；$\beta_{0,2}$ 固定为 0。缺失的有序值：抽 $Z$，找它落在哪个切点区间，填补对应的 $m$。

## 4.4 广义位置模型

连续 + 分类数据的另一种联合模型是 Olkin–Tate 的**广义位置模型**：

- 把变量分成连续与分类两部分；
- 对分类变量形成的列联表每个单元格，分别拟合一个多元正态模型给连续变量；
- 分类变量的联合分布用对数线性模型。

它适用于一般分类变量，不只是二元；第 5 章 5.4 节会展开。代价是单元格多时参数爆炸、稀疏单元格不稳定。

## 4.5 完全条件设定（FCS）

二元 + 连续数据的 FCS 与第 3 章相同，只是把二元变量的线性回归换成 logistic 回归：

1. 排序变量，使缺失模式尽量接近单调；从观测值中有放回抽初始填补值。
2. 对 $j=1,\ldots,p$：
   - 若 $Y_j$ 二元，用 logistic 回归；若连续，用线性回归；
   - 把 $Y_j$ 的观测部分对其余所有变量回归，其余变量的缺失值取当前填补值；
   - 用相应的回归填补算法（连续见 3.1，二元见 4.1）补 $Y_j$。
3. 循环 $n_{\text{burn}}$ 次到收敛，取第一个填补数据集；再循环 $n_{\text{between}}$ 次取第二个；依此类推。

### 4.5.1 为什么 FCS 在二元 + 连续下不再等价于联合 Gibbs

第 3 章的等价性依赖一个条件：**每个条件分布的参数空间与对应边际分布的参数空间分离**，边际参数不约束条件参数。二元 + 连续时这个条件一般不成立。

考虑二元 $Y_2$ 与连续 $Y_1$，联合分布是广义位置模型：

$$
Y_2\sim\operatorname{Bern}(\pi),\qquad
Y_1\mid Y_2=0\sim N(\mu_0,\sigma^2),\qquad
Y_1\mid Y_2=1\sim N(\mu_1,\sigma^2).
\tag{4.17}
$$

边际分布是混合正态：

$$
f(Y_1)=(1-\pi)N(\mu_0,\sigma^2)+\pi N(\mu_1,\sigma^2).
$$

条件 $Y_2\mid Y_1$ 是 logistic：

$$
\operatorname{logit}\Pr(Y_2=1\mid Y_1)
=\operatorname{logit}(\pi)+\frac{\mu_0^2-\mu_1^2}{2\sigma^2}
+\frac{\mu_1-\mu_0}{\sigma^2}Y_1.
\tag{4.18}
$$

**关键**：边际 $f(Y_1)$ 含有 $\pi,\mu_0,\mu_1,\sigma^2$ 的信息。例如 $\mu_0$ 与 $\mu_1$ 相距超过 $4\sigma$ 时，混合分布的双峰形状强烈约束这些参数。这违反了 Hughes 等（2014）的分离条件，所以 FCS 不是 (4.17) 的精确 Gibbs。

**后果：末端效应（end effect）**。填补数据的分布会略微依赖「最后一步是 $Y_1$ 对 $Y_2$ 回归，还是 $Y_2$ 对 $Y_1$ 回归」。Hughes 等（2014）的模拟证实了这一点，但在许多应用中影响很小。

> **实践含义**：FCS 仍可用，但不要声称它与某个联合模型严格等价；变量顺序可能影响结果，尤其在极端概率或强关联时。报告结果时可以做「改变变量顺序」的敏感性检查。

## 4.6 过拟合与完美预测

### 4.6.1 什么是完美预测

拟合离散数据模型时，如果某些协变量组合形成的单元格中所有响应都是 1 或都是 0，MLE 的概率就是 1 或 0。在 logit/probit 链接下，对应的线性预测子趋于 $\pm\infty$，系数估计绝对值很大，标准误也很大。并非所有软件都会警告。

### 4.6.2 为什么会让 MI 崩坏

MI 每次从 $N(\hat\beta,\hat\Sigma)$ 抽 $\beta^{*}$。若 $\hat\Sigma$ 极大，$\beta^{*}$ 可能：

- 绝对值很大；
- 符号与 $\hat\beta$ 相反。

于是 $\pi^{*}=\operatorname{expit}(\mathbf w^{\top}\beta^{*})$ 可能接近「拟合概率的反面」：本来该单元格全是 1，抽出的 $\pi^{*}$ 却接近 0。填补值系统性错误，后续实质模型的估计紊乱、标准误膨胀。

受影响的不只是 FCS 与单调序贯：

- **联合潜正态**：若单元格概率为 1 或 0，对应的潜正态会发散到 $\pm\infty$；
- **多元正态 + 取整**：相对稳健，但协方差矩阵可能接近奇异。

### 4.6.3 White 等（2010）的增广算法

在单调填补或 FCS 中，若对二元 $Y_1$ 关于 $Y_2,\ldots,Y_p$ 的 logistic 回归检测到完美预测：

1. 对每个 $j=2,\ldots,p$，计算样本均值 $\bar Y_j$ 与方差 $S_j^2$。
2. 对每个 $j$，向数据追加 4 条记录（具体协变量取值按 $\bar Y_j$ 与 $S_j$ 构造，响应覆盖 0 与 1），共 $4(p-1)$ 条。每条新记录权重
   $$
   w=\frac{p}{4(p-1)}\approx\frac14,
   $$
   原始观测权重为 1。权重之和为 $p$，即 $Y_1$ 填补模型（含截距）的参数个数。
3. 用增广数据拟合 logistic 回归并填补 $Y_1$；完成后删除这 $4(p-1)$ 条记录，处理下一个变量。

若响应有 $m$ 个水平，每个水平加 2 条记录，共 $m(p-1)$ 条，每条权重
$$
w=\frac{p}{2(p-1)m}\approx\frac{1}{2m}.
$$

**模拟证据**（White 等 2010，500 个观测、两个二元 + 一个连续）：

- 忽略完美预测：显著偏倚、标准误大幅膨胀；
- 增广、贝叶斯自助、Firth 惩罚三种方法：偏倚可忽略，覆盖率与名义水平相差不超过 1%，效能彼此相差不超过 2%。

### 4.6.4 联合建模的补救

增广算法不自然适用于联合建模。潜正态框架下，最简单的办法是**限制潜正态的可接受抽取值**：

$$
Z_{i,j}\in\left[\Phi^{-1}(1/n),\ \Phi^{-1}\{(n-1)/n\}\right].
$$

这相当于在概率 $\pi_{i,j}$ 上取 $[1/n,(n-1)/n]$ 的均匀先验。若想要其他先验 $f(\pi)$，可以用拒绝抽样：提议 $Z$、计算 $\pi$，以 $f(\pi)/M$ 接受，$M=\max_\pi f(\pi)$。取 Beta(1,1) 先验时：

- $n$ 次中 0 次事件 → 后验平均概率 $1/(n+2)$；
- $n$ 次中 $n$ 次事件 → 后验平均概率 $n/(n+2)$。

有序模型则要在切点 $\alpha$ 的 MH 更新中加入相应先验。

### 案例 4.1　牙痛数据（原书例 4.1/4.2）

366 名第三磨牙拔除后中度/重度疼痛的受试者，随机接受五种剂量的药 A、阳性对照 C 或安慰剂。疼痛缓解为 0–4 的有序评分，在拔牙前及术后 24 小时内测 18 次。分析聚焦术后 6 小时，把评分二分为 0（原 0–2）与 1（原 3–4）。

特点：

- 缺失模式单调（退出）；
- 6 小时时 212 名仍有观测者中 179 名为 1；
- 162 名在退出前反应不变（152 名始终为 0），其余 80% 只转变 1 次；
- 信息不足以支持对全部历史时间点的一般依赖，改用「每个治疗组对前一次观测的 logistic 依赖」。

**未处理完美预测的序贯 MI（K=50）**：相对安慰剂的对数优势比发生大幅变化，不再随剂量呈趋势，标准误意外增大，所有比较都不显著。原因正是完美预测：某些剂量组/时间点单元格全为 0 或全为 1。

**用 White 增广处理后**：

- 除一个标准误外，其余略小于完整记录分析（符合「纳入退出者信息」的预期）；
- 对数优势比随药 A 剂量稳步增大，更合理；
- 450 vs 1800 mcg 的 p 值从 0.03 变为 0.09；450 vs 2250 mcg 从 0.03 变为 0.02。

> 原书表 4.1/4.2 的完整数值未复制；本案例只转述原书报告的定性结论与关键 p 值。

## 4.7 各种方法的利弊

### 4.7.1 完美预测是首要陷阱

无论条件填补还是联合填补，未被察觉的完美预测都是最可能的问题。软件检测并非万无一失。建议：

- 填补前用完整记录拟合每个条件模型，检查是否存在单元格全 0/全 1；
- 检查拟合概率是否接近 0 或 1；
- FCS 中，即使完整记录没有完美预测，填补过程中也可能因协变量的填补值而出现。

### 4.7.2 联合建模 vs FCS

- **理论**：离散数据下联合建模有更坚实的基础（良定义的联合分布 + 有效 MCMC）；FCS 的全条件可能不相容（4.5.1）。
- **实践**：联合模型的 MCMC 涉及循环，用高级语言实现通常比 FCS 慢；FCS 利用底层回归代码，速度快。
- **模拟**：Lee 与 Carlin（2010）比较 FCS 与「多元正态 + 自适应取整」：1000 人、6 个协变量（1 连续、1 二元、3 有序五水平、1 二分类）、约 33% 缺失；未发现联合正态劣于 FCS，部分参数覆盖率还略好。Demirtas 等（2008）也报告联合正态在非正态下表现良好。
- **边界**：稀疏数据下联合正态可能失效；多元正态填补不可能与观测分布完全相容（Yu et al., 2007; van Buuren, 2007）。

### 4.7.3 什么时候两者难以区分

综合文献，若：

1. 部分观测个案比例小于约 $1/3$；
2. 完整记录回归的拟合概率落在 $(0.1,0.9)$ 内，

则「联合正态 + 自适应取整」与 FCS 在实践中难以区分。更一般地，MI 恢复的大部分信息来自「额外纳入的部分观测单位」，而不是填补模型的花哨程度。

### 4.7.4 潜正态方法

Quartagno 等（2019）显示，潜正态方法在广泛的模拟中与 FCS 几乎相同甚至更优（覆盖率与偏倚）。潜在问题是完美预测可能让收敛困难，可用更有信息的先验缓解。大型数据集（如 50 个以上变量）中，联合正态/潜正态对半自动使用更稳健；FCS 往往需要精简每个条件模型的协变量。小规模情形 FCS 可能略占优势。

### 4.7.5 高阶关联

潜正态、联合正态与 FCS 都**不捕捉二元变量之间的高阶关联**：它们假定二元观测来自某个潜正态的二分。若确实关心高阶矩，需要广义位置模型（Bahadur, 1961; Bowman & George, 1995）。但除非高阶矩是推断目标，额外建模通常没有实际价值。

## 4.8 软件

- **单调序贯（二元 + 连续混合）**：多数软件包的线性/logistic 回归即可；要确保每次填补前重新抽系数（proper）。
- **联合多元正态**：第 3 章的选择；有些包内置自动取整，自适应取整通常要自己写后处理。对完美预测较稳健，但高度相关时 $\Omega$ 可能接近奇异，可用 ridge 稳定（第 14 章 14.8.1）。
- **潜正态**：REALCOM-impute、`jomo`。REALCOM 可以显式处理所有二元变量，或对概率不极端的变量用正态 + 自适应取整、其余用潜正态。
- **FCS**：第 3 章的所有包（`mice`、SAS `proc mi fcs`、Stata `mi impute chained`）。Stata 实现了完美预测的自动检测与增广；但检测不保证成功。

## 4.9 讨论

本章处理了横断面数据中二元与连续混合的填补。三条路线：

1. **联合多元正态 + 取整**：简单、稳健、易实现；概率极端时需自适应取整。
2. **潜正态**：理论统一，可扩展到多水平（第 9 章）；计算复杂，需处理约束与完美预测。
3. **FCS**：灵活、软件成熟；离散 + 连续时全条件可能不相容，存在末端效应。

共同局限：不捕捉二元变量的高阶关联。若这不是推断目标，通常无关紧要。

下一章把二元推广到**无序多分类**：联合建模需要广义位置模型或多项 logit 潜变量；FCS 用多项 logistic。核心难题仍是「条件模型之间是否相容」。

## 教学补充：三个诊断问题

在拟合任何二元 MI 之前，问三个问题：

1. **每个单元格有 0 和有 1 吗？** 用完整记录交叉表检查；若某格全 0/全 1，完美预测风险高。
2. **拟合概率的范围是多少？** 若大量落在 (0,0.05) 或 (0.95,1)，取整/潜正态都要小心；考虑 White 增广或更强先验。
3. **变量顺序会改变结果吗？** 在 FCS 中改变变量顺序，比较关键估计；若差异明显，说明全条件不相容或末端效应不可忽略。

---

## 交互演示

### 图 4.1　自适应取整的阈值

```html
<div class="viz" data-viz id="viz-04-adapt">
  <div class="viz-head">
    <p class="viz-title">图 4.1　自适应取整阈值随均值的变化</p>
    <p class="viz-sub">原书图 4.1 的教学重绘：阈值 c = p − Φ⁻¹(p)√(p(1−p))。虚线为简单阈值 c = p。拖动 p 看阈值与取整后 0/1 的比例。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v4-p">填补值均值 p <output id="v4-p-out">0.50</output></label>
        <input type="range" id="v4-p" min="0.02" max="0.98" step="0.01" value="0.5">
      </div>
    </div>
    <div id="v4-adapt-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v4-adapt-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>自适应阈值 c(p)</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>简单阈值 c = p</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v4-adapt-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var ps = document.getElementById("v4-p");
    var out = document.getElementById("v4-p-out");
    var read = document.getElementById("v4-adapt-readout");

    function thr(p) { return p - P.qnorm(p) * Math.sqrt(p * (1 - p)); }

    function draw() {
      var p = +ps.value;
      out.textContent = p.toFixed(2);
      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 26, right: 26, bottom: 50, left: 64 },
        xDomain: [0, 1], yDomain: [0, 1],
        xLabel: "填补值的均值 p", yLabel: "阈值 c"
      });
      chart.setScales().axes();
      var xs = P.linspace(0.01, 0.99, 200);
      chart.line(xs.map(function (x) { return [x, x]; }),
                 { color: "var(--series-2)", width: 1.4, dash: "5 4", opacity: 0.8 });
      chart.line(xs.map(function (x) { return [x, thr(x)]; }),
                 { color: "var(--accent)", width: 2.6 });
      chart.vline(p, { color: "var(--ink-3)", dash: "2 4", opacity: 0.5 });
      chart.dots([[p, thr(p)]], { color: "var(--accent)", r: 5 });
      read.innerHTML =
        "p = <b>" + p.toFixed(2) + "</b>：自适应阈值 c = <b>" + thr(p).toFixed(3) +
        "</b>，取整后 0 的比例约 <b>" + ((1 - p) * 100).toFixed(1) +
        "%</b>、1 的比例约 <b>" + (p * 100).toFixed(1) + "%</b>。" +
        "<br>p 接近 0 或 1 时，c 与 p 的差距变大：这是为了在尾部保留更多变异。" +
        "简单取整（c = p）会过度确定，尤其在极端概率下。";
    }
    ps.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 曲线在 $p=0.5$ 处过 $(0.5,0.5)$；两端偏离对角线。
2. $p<0.5$ 时 $c>p$，$p>0.5$ 时 $c<p$；阈值被推向 0.5 的方向，使取整后 0/1 的比例仍约为 $1-p$ 与 $p$。
3. 简单取整用 $c=p$，在极端概率下会把本应保留的变异压掉；自适应取整的阈值偏移正是修正。

### 图 4.2　probit 与 logit 几乎重合

```html
<div class="viz" data-viz id="viz-04-probit">
  <div class="viz-head">
    <p class="viz-title">图 4.2　Φ(0.6x) 与 expit(x)</p>
    <p class="viz-sub">原书图 4.2 的教学重绘：x 在 −4 到 4 之间。实线为 logit 的 expit(x)，虚线为 probit 的 Φ(0.6x)。拖动 x 看两条曲线的概率差。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v4-x">线性预测子 x <output id="v4-x-out">1.00</output></label>
        <input type="range" id="v4-x" min="-4" max="4" step="0.05" value="1">
      </div>
    </div>
    <div id="v4-probit-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v4-probit-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>logit：expit(x)</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>probit：Φ(0.6x)</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v4-probit-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var xsIn = document.getElementById("v4-x");
    var out = document.getElementById("v4-x-out");
    var read = document.getElementById("v4-probit-readout");
    function expit(x) { return 1 / (1 + Math.exp(-x)); }
    function draw() {
      var x0 = +xsIn.value;
      out.textContent = x0.toFixed(2);
      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 26, right: 26, bottom: 50, left: 64 },
        xDomain: [-4, 4], yDomain: [0, 1],
        xLabel: "线性预测子 x", yLabel: "概率"
      });
      chart.setScales().axes();
      var xs = P.linspace(-4, 4, 240);
      chart.line(xs.map(function (x) { return [x, expit(x)]; }),
                 { color: "var(--series-1)", width: 2.2 });
      chart.line(xs.map(function (x) { return [x, P.pnorm(0.6 * x, 0, 1)]; }),
                 { color: "var(--accent)", width: 2.2, dash: "5 4" });
      chart.vline(x0, { color: "var(--ink-3)", dash: "2 4", opacity: 0.5 });
      var a = expit(x0), b = P.pnorm(0.6 * x0, 0, 1);
      read.innerHTML =
        "x = <b>" + x0.toFixed(2) + "</b>：logit 概率 = <b>" + a.toFixed(4) +
        "</b>，probit 概率 = <b>" + b.toFixed(4) + "</b>，差 = <b>" +
        Math.abs(a - b).toFixed(4) + "</b>。" +
        "<br>两条曲线在 −4 到 4 之间几乎重合；最大差只有几个百分点。" +
        "因此用潜正态（probit）还是 logistic 填补，通常不是结果差异的主要来源。";
    }
    xsIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. $\Phi(0.6x)$ 与 $\operatorname{expit}(x)$ 在中心几乎重合，尾部略有差异。
2. 差异最大处也只有几个百分点；**链接函数的选择通常不是关键**，完美预测、模型相容性与变量选择才是。
3. 潜正态的便利在于能接入多元正态框架，而不是因为 probit 比 logit 更「正确」。

### 图 4.3　完美预测与惩罚

```html
<div class="viz" data-viz id="viz-04-sep">
  <div class="viz-head">
    <p class="viz-title">图 4.3　完全分离下的 logistic 拟合</p>
    <p class="viz-sub">教学构造：x = 1,…,10，前 5 个 y = 0、后 5 个 y = 1（完全分离）。虚线为无惩罚 MLE（系数发散，数值上停在有限大值），实线为 ridge 惩罚 λ 的拟合；拖动 λ 看曲线怎样变平滑。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v4-lam">惩罚 λ <output id="v4-lam-out">1.0</output></label>
        <input type="range" id="v4-lam" min="0.2" max="5" step="0.1" value="1">
      </div>
    </div>
    <div id="v4-sep-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v4-sep-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>无惩罚 MLE（截断）</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>ridge 惩罚</span>
      <span class="item"><span class="swatch" style="background:var(--ink-2)"></span>观测 0/1</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v4-sep-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var lamIn = document.getElementById("v4-lam");
    var out = document.getElementById("v4-lam-out");
    var read = document.getElementById("v4-sep-readout");
    var x = [1,2,3,4,5,6,7,8,9,10];
    var y = [0,0,0,0,0,1,1,1,1,1];

    function fit(lam) {
      var b0 = 0, b1 = 0;
      for (var it = 0; it < 80; it++) {
        var g0 = 0, g1 = 0, h00 = lam, h01 = 0, h11 = lam;
        for (var i = 0; i < x.length; i++) {
          var eta = b0 + b1 * x[i];
          var p = 1 / (1 + Math.exp(-eta));
          var w = Math.max(p * (1 - p), 1e-8);
          g0 += y[i] - p - lam * b0 / x.length;
          g1 += (y[i] - p) * x[i] - lam * b1 / x.length;
          h00 += w; h01 += w * x[i]; h11 += w * x[i] * x[i];
        }
        var det = h00 * h11 - h01 * h01;
        if (Math.abs(det) < 1e-12) break;
        var d0 = (h11 * g0 - h01 * g1) / det;
        var d1 = (-h01 * g0 + h00 * g1) / det;
        var step = Math.max(Math.abs(d0), Math.abs(d1));
        if (step > 5) { d0 *= 5 / step; d1 *= 5 / step; }
        b0 += d0; b1 += d1;
        if (step < 1e-9) break;
        if (Math.abs(b1) > 60) { b1 = (b1 > 0 ? 60 : -60); break; }
      }
      return [b0, b1];
    }

    function draw() {
      var lam = +lamIn.value;
      out.textContent = lam.toFixed(1);
      var penal = fit(lam);
      var raw = fit(0);
      var chart = new P.Chart(host, {
        height: 350,
        margin: { top: 26, right: 26, bottom: 54, left: 64 },
        xDomain: [0.5, 10.5], yDomain: [-0.05, 1.05],
        xLabel: "x", yLabel: "P(Y = 1)"
      });
      chart.setScales().axes();
      var xs = P.linspace(0.5, 10.5, 220);
      chart.line(xs.map(function (v) { return [v, 1 / (1 + Math.exp(-(raw[0] + raw[1] * v)))]; }),
                 { color: "var(--series-2)", width: 1.8, dash: "5 4" });
      chart.line(xs.map(function (v) { return [v, 1 / (1 + Math.exp(-(penal[0] + penal[1] * v)))]; }),
                 { color: "var(--accent)", width: 2.6 });
      chart.dots(x.map(function (v, i) { return [v, y[i]]; }), { color: "var(--ink-2)", r: 3.6 });
      read.innerHTML =
        "λ = <b>" + lam.toFixed(1) + "</b>：ridge 系数 β₁ = <b>" + penal[1].toFixed(2) +
        "</b>；无惩罚拟合被截断在 β₁ = <b>" + raw[1].toFixed(2) + "</b>。" +
        "在 x = 5.5 处，ridge 概率 = <b>" +
        (1 / (1 + Math.exp(-(penal[0] + penal[1] * 5.5)))).toFixed(3) + "</b>。" +
        "<br>完全分离时无惩罚 MLE 不存在（系数发散）；ridge/惩罚把它拉回有限值。" +
        "实际 MI 应使用 White et al. (2010) 的增广或 Firth 惩罚；这里的 ridge 只是教学演示。";
    }
    lamIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 无惩罚曲线（虚线）在 $x=5$ 与 $x=6$ 之间几乎垂直：MLE 把概率推到 0/1，系数发散。
2. 惩罚曲线（实线）被拉平；λ 越大，斜率越小、概率越接近 0.5。
3. MI 中若从发散的 $\hat\beta$ 与巨大的 $\hat\Sigma$ 抽 $\beta^{*}$，会得到方向相反的极端概率；这就是完美预测让填补崩坏的机制。

## 案例 4.2　设计一个二元 + 连续的 MI 分析

某横断面研究有 8 个变量：连续结局 $Y$、连续暴露 $X$、二元的吸烟/性别/合并症、有序的疾病分级（4 级）。缺失比例 20–35%。实质模型是 $Y$ 对 $X$、吸烟、性别、合并症的线性回归。

分析步骤：

1. **检查模式**：非单调；不能直接用单调序贯。
2. **检查完美预测**：用完整记录拟合「吸烟 ~ 其他变量」「合并症 ~ 其他变量」的 logistic，看拟合概率是否落在 (0.1,0.9)；有序分级用比例优势模型检查。
3. **选择路线**：
   - 若概率不极端、缺失 <1/3：联合正态 + 自适应取整或 FCS 都可，结果应接近。
   - 若概率极端：优先 White 增广（FCS）或潜正态 + 界约束。
4. **填补模型变量**：结局 $Y$ 必须进填补模型（否则关联被稀释）；有序分级可以作为连续或有序模型处理。
5. **K 与迭代**：K=20–50；FCS 的 burn-in 与 between 要检查轨迹。
6. **实质模型**：线性回归；Rubin 规则合并。
7. **敏感性**：改变 FCS 变量顺序；比较取整方式；检查 FMI 与区间。

> 本案例是**教学构造**，不是原书案例。

## R 复算：混合数据、取整与完美预测

`code/chapter-04.R` 是教学实现，不是原书代码；数据为教学构造，非原书数据。2026-11-19 在 R 4.6.0 实跑，退出码 0，输出如下（原样贴入）：

```text
=== 1. 教学构造：连续 + 二元混合数据，MAR 缺失 ===
n = 400；X ~ N(0,1)，Z ~ Bern(0.5)，Y ~ Bern(expit(-0.5 + 0.8X + 0.7Z))。
缺失：X 的缺失依赖 Y 与 Z（MAR）；Z 有 15% MCAR；Y 完全观测。

X 缺失 173 ；Z 缺失 56 ；完整记录 194 / 400 

=== 2. 完整记录 vs FCS（mice） vs 多元正态 + 自适应取整 ===
完整记录（n = 194 ）：
            Estimate Std. Error z value Pr(>|z|)
(Intercept)   -1.179      0.241  -4.887    0.000
X              1.189      0.223   5.341    0.000
Z              0.933      0.353   2.642    0.008

FCS（mice，X 用 norm、Z 用 logreg、Y 完整）：
        term    est    se     lo     hi
 (Intercept) -0.588 0.172 -0.928 -0.249
           X  1.012 0.193  0.628  1.396
          Z1  0.976 0.261  0.461  1.490

多元正态 + 简单取整：
        term    est    se     lo     hi
 (Intercept) -0.593 0.180 -0.947 -0.240
           X  1.026 0.192  0.646  1.406
           Z  0.999 0.259  0.490  1.507

多元正态 + 自适应取整：
        term    est    se     lo     hi
 (Intercept) -0.592 0.179 -0.944 -0.240
           X  1.026 0.192  0.646  1.406
           Z  0.997 0.259  0.489  1.505

真值（logit 尺度）：截距 -0.5，X 0.8，Z 0.7。
读法：完整记录因 X 缺失依赖 Y 而有偏；FCS 与自适应取整都更接近真值，
自适应取整通常略优于简单取整；本例样本量中等，差异不大。

=== 3. 自适应取整的阈值：一个填补数据集的例子 ===
Z 的观测+连续填补均值 = 0.4882 ；阈值 c = 0.503 
简单取整后 Z=1 的比例 = 0.49 ；自适应取整后 = 0.49 
注意：阈值使取整后均值尽量接近取整前均值，且在均值接近 0/1 时保留更多变异。

=== 4. 完美预测：教学构造的小数据 ===
警告信息:
1: glm.fit:算法没有聚合 
2: glm.fit:拟合概率算出来是数值零或一 
标准 logistic 回归（完全分离）：
             Estimate Std. Error z value Pr(>|z|)
(Intercept) -245.8473  337834.19  -7e-04   0.9994
x             44.6995   61172.12   7e-04   0.9994
拟合概率范围： 0 到 1 
ridge（lambda = 1）系数：截距 -1.195 ，x 0.324 
在 x = 5.5 处的预测概率：标准 0.5 ；ridge 0.6426 
标准 MLE 的斜率绝对值很大、标准误也很大；这是完美预测的典型表现。
实际 MI 中应使用 White et al. (2010) 的增广或 Firth 惩罚，而不是这里的 ridge 演示。
```

**读这个输出时要抓住的四点**：

- **完整记录的截距 −1.179、Z 系数 0.933** 明显偏离真值（−0.5、0.7），因为 $X$ 的缺失依赖 $Y$：完整记录是选择样本。
- **FCS 与两种取整都把截距拉回 −0.59 左右**，接近真值；$Z$ 系数也从 0.93 降到约 1.00（真值 0.7，仍在 1 个 SE 左右）。
- **简单取整与自适应取整在本例几乎相同**（0.999 vs 0.997），因为 $Z$ 的均值约 0.49、概率不极端；自适应取整的优势主要在尾部。
- **完美预测演示**：无惩罚 MLE 的截距 −245.8、斜率 44.7，标准误 33 万/6 万；ridge 把它拉回有限值。实际 MI 不能用这里的 ridge 代替 White 增广/Firth。

## 练习

<div class="exercise">
<div class="ex-num">练习 4.1　序贯 logistic 填补</div>
<p>在单调模式第 $j$ 个变量是二元时，写出 $\beta_j^{*}$ 的抽签分布与 $Y_{i,j}^{*}$ 的抽签分布。为什么没有 $\sigma^{2*}$ 这一步？</p>
<details><summary>展开答案</summary>
<div><p>$\beta_j^{*}\sim N(\hat\beta_j,\hat\Sigma_j)$，$\hat\Sigma_j=(W^{\top}\hat V^{-1}W)^{-1}$，$\hat V=\operatorname{diag}\{\hat\pi_{i,j}(1-\hat\pi_{i,j})\}$。然后 $\pi_{i,j}^{*}=\operatorname{expit}(w_i^{\top}\beta_j^{*})$，$Y_{i,j}^{*}\sim\operatorname{Bern}(\pi_{i,j}^{*})$。二元变量的方差由均值决定（$\pi(1-\pi)$），没有独立的方差参数，所以不需要抽 $\sigma^{2*}$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.2　自适应阈值</div>
<p>某填补数据集二元变量的观测+连续填补均值为 $\bar Y=0.2$。计算自适应阈值 $c$，并说明取整后 0/1 的期望比例。</p>
<details><summary>展开答案</summary>
<div><p>$\Phi^{-1}(0.2)=-0.8416$，$\sqrt{0.2\times0.8}=0.4$，$c=0.2-(-0.8416)\times0.4=0.5366$。取整后 0 的比例约 $1-0.2=80\%$，1 的比例约 20%。阈值高于均值，是为了让连续填补值中低于 $c$ 的较大一部分被判为 0，从而保留均值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.3　三种取整</div>
<p>填补值为 −0.3、0.4、0.8、1.2 的四个缺失二元变量，分别用简单取整、抛硬币（按给定值作为概率）与自适应取整（假设 $\bar Y=0.5$）处理，结果各是什么？</p>
<details><summary>展开答案</summary>
<div><p>简单取整：0、0、1、1（0.4 距 0 更近，0.8 距 1 更近）。抛硬币：−0.3→0，1.2→1；0.4 以 0.4 概率取 1、0.6 概率取 0；0.8 以 0.8 概率取 1。自适应：$\bar Y=0.5$ 时 $c=0.5$，所以 −0.3、0.4→0，0.8、1.2→1。注意抛硬币的结果是随机的，不能给出确定值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.4　潜正态等价</div>
<p>证明：若 $Z\sim N(\beta,1)$ 且 $Y=1\iff Z>0$，则 $\Pr(Y=1)=\Phi(\beta)$。</p>
<details><summary>展开答案</summary>
<div><p>$\Pr(Y=1)=\Pr(Z>0)=\Pr(Z-\beta>-\beta)=1-\Phi(-\beta)$。由正态对称性 $1-\Phi(-x)=\Phi(x)$，所以等于 $\Phi(\beta)$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.5　条件正态抽签</div>
<p>在连续 + 二元模型 (4.5) 中，设 $\beta_{0,1}=2,\beta_{0,2}=-1,\Omega_{11}=4,\Omega_{21}=1.2$。给定 $Y_1=3$，求 $Z_2\mid Y_1$ 的均值与方差。</p>
<details><summary>展开答案</summary>
<div><p>均值 $=-1+(1.2/4)(3-2)=-1+0.3=-0.7$。方差 $=1-1.2^2/4=1-0.36=0.64$，SD $=0.8$。抽 $Z_2\sim N(-0.7,0.64)$，若 $Z_2>0$ 则 $Y_2=1$，否则 0。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.6　Ω 的约束</div>
<p>为什么潜正态模型的 Gibbs 不能直接抽 Wishart 来更新 $\Omega$？Browne（2006）的方案是什么？</p>
<details><summary>展开答案</summary>
<div><p>因为二元变量对应的方差被固定为 1（如 $\Omega_{22}=1$），Wishart 抽样产生的矩阵一般不满足这个约束。Browne 建议对 $\Omega$ 的元素逐个用 Metropolis–Hastings 更新：从以当前值为中心的对称正态提议，检查正定性，按似然比接受；方差项负提议直接拒绝。目标是约 50% 接受率。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.7　有序潜正态</div>
<p>设有序变量有 3 个水平，切点 $\alpha_1=0.5,\alpha_2=1.5$。若抽到 $Z=1.2$，应填补哪个水平？若 $Z=-0.3$ 呢？</p>
<details><summary>展开答案</summary>
<div><p>$Z=1.2$ 落在 $(0.5,1.5]$，填补 $Y=2$。$Z=-0.3$ 落在 $(-\infty,0.5]$，填补 $Y=1$。注意切点区间是左开右闭（或按软件约定），边界值不影响实际抽签概率。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.8　FCS 的末端效应</div>
<p>解释为什么二元 + 连续数据的 FCS 不是严格的 Gibbs。Hughes 等（2014）的模拟发现了什么？实践中应如何检查？</p>
<details><summary>展开答案</summary>
<div><p>因为连续变量的边际分布（混合正态）含有条件 logistic 模型全部参数的信息，违反「条件参数空间与边际参数空间分离」的条件。模拟发现末端效应：填补数据分布略依赖最后一步回归的方向。实践中可改变 FCS 的变量顺序，比较关键估计；若差异明显，说明问题不可忽略。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.9　完美预测的后果</div>
<p>某单元格 20 个观测全为 1。忽略完美预测做 logistic MI，抽出的 $\beta^{*}$ 会怎样？填补概率与最终标准误会怎样？</p>
<details><summary>展开答案</summary>
<div><p>MLE 的截距/斜率趋于很大的正值（或组合），标准误极大；$\beta^{*}$ 的抽样方差极大，可能抽到符号相反、绝对值很大的系数，使该单元格的 $\pi^{*}$ 接近 0。填补值变成大量 0，与观测的「全 1」相反。后续实质模型估计紊乱，标准误膨胀，区间失去意义。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.10　方法选择</div>
<p>某数据有 60 个变量、20% 缺失、二元变量概率多在 0.2–0.8。你会选 FCS 还是联合潜正态/多元正态？说明理由。</p>
<details><summary>展开答案</summary>
<div><p>可优先联合潜正态或多元正态 + 自适应取整：变量多时 FCS 需要为每个条件模型精简协变量，半自动使用不如联合模型稳健；概率不极端、缺失不高时两者结果应接近（4.7.3 的条件）。若软件与计算允许，也可用 FCS 并做变量顺序/协变量集的敏感性检查。关键是检查完美预测与收敛，而不是教条地选一边。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 一句话解释 |
|---|---|---|
| 完美预测 | perfect prediction | 某单元格全为 0 或全为 1，MLE 发散 |
| 分离 | separation | 协变量完全区分响应，导致 MLE 不存在 |
| 简单取整 | simple rounding | 取最近的合法离散值 |
| 抛硬币 | coin flip | 以连续填补值作为概率抽 0/1 |
| 自适应取整 | adaptive rounding | 按均值调整阈值后取整 |
| 潜正态变量 | latent normal variable | 二分背后的连续变量 |
| probit 模型 | probit model | 用正态累积分布作链接 |
| 比例 probit | proportional probit | 有序数据的潜正态模型 |
| 切点 | cut point | 潜正态划分有序类别的阈值 |
| 广义位置模型 | general location model | 分类单元格内分别拟合多元正态 |
| 末端效应 | end effect | FCS 结果依赖最后一步回归方向 |
| 数据增广 | data augmentation | White 等处理完美预测的增广算法 |
| Firth 惩罚 | Firth penalty | 减少分离偏倚的惩罚似然 |
| 方差稳定变换 | variance stabilising transformation | 二项数据的 arcsin√ 变换 |
| 协方差约束 | covariance constraint | 潜正态方差固定为 1 |
| Metropolis–Hastings | Metropolis–Hastings | 逐元素更新协方差矩阵 |
| 接受率 | acceptance rate | MH 提议被接受的比例 |
| 正定性 | positive definiteness | 协方差矩阵的合法性检查 |
| 高阶关联 | higher-order association | 二元变量间的交互/联合结构 |
| 多项 logit | multinomial logit | 无序多分类的回归模型 |
| 阈值 | threshold | 连续值转为分类的界 |
| 边际分布 | marginal distribution | 混合正态，含条件参数信息 |
| 条件分布 | conditional distribution | 给定其他变量时的分布 |
| 可估性 | estimability | 参数能否由数据有限估计 |

## 易错点

1. **把二元变量当连续后忘记取整。** 实质模型是 logistic 时，非整数响应会报错或给出无意义结果。
2. **用简单取整处理极端概率。** 概率接近 0/1 时简单取整过度确定；优先自适应取整或潜正态。
3. **认为自适应取整一定优于简单取整。** 优势主要在尾部，概率 0.1–0.9 时差异很小。
4. **忽略完美预测。** 软件不总是警告；要自己检查单元格与拟合概率。
5. **完美预测时只看点估计。** 标准误膨胀、符号反转更隐蔽；要看完整结果与轨迹。
6. **在潜正态模型中直接抽 Wishart。** 方差固定为 1 的约束使 Wishart 不适用；要逐元素 MH。
7. **把 probit 与 logit 的系数直接比较。** 尺度差约 0.6；概率可以比较，系数不能直接比。
8. **认为 FCS 在二元 + 连续下仍与联合模型严格等价。** 边际混合分布含条件参数信息；有末端效应。
9. **二项数据用抛硬币。** 模拟显示抛硬币最差；用取整或直接二项抽签。
10. **有序变量当无序处理。** 会丢失顺序信息、增加参数；应使用比例优势/比例 probit。
11. **忽略二元变量的高阶关联。** 若推断目标涉及交互/联合结构，潜正态与 FCS 都不够。
12. **变量多时 FCS 不精简协变量。** 容易过拟合与完美预测；联合模型或精简条件模型更稳。

## 原书问题记录

1. **译本页码是 PDF 物理页。** 本章译本元信息写「原书第 118–140 页」，对应印刷页 96–118；引用减 22。
2. **大量公式在译本中是图片或被截断。** (4.1)–(4.18) 的编号按英文正文保留，具体公式按标准 logistic/潜正态/多元正态理论重写；个别上下标可能与原书排版不同。
3. **表 4.1/4.2 的数值未复制。** 本讲只转述原书报告的定性结论与关键 p 值；R 复算使用教学构造数据。
4. **图 4.1/4.2 为教学重绘。** 公式与坐标范围按原书；曲线由本教程绘制，不是原书图片。
5. **White 等（2010）增广的 4 条记录的具体取值未在译本中完整呈现。** 本讲给出记录条数、权重与用途；R 复算没有实现该增广，完美预测部分用 ridge 仅作机制演示，并明确标注不是 White 算法。
6. **广义位置模型只点到为止。** 第 5 章 5.4 节展开；本讲不重复其对数线性模型细节。
7. **潜正态的 Ω 更新公式按 Browne（2006）与 REALCOM 默认描述。** 译本中协方差提议标准差有 OCR 歧义（$\Omega_{k,k}\Omega_{k,l}$ 与 $\Omega_{k,k}\Omega_{l,l}$），本讲按标准形式 $\sqrt{\Omega_{k,k}\Omega_{l,l}}$ 写。
8. **原书牙痛数据未下载。** 书主页提供；本教程未使用，以免把教学模拟冒充原书数据。
9. **Quartagno 等（2019）、Lee & Carlin（2010）等模拟只给结论。** 本讲未复现其模拟。

## 复习清单

- [ ] 能写出单调模式下 logistic 填补的两步
- [ ] 能写出 $\hat\Sigma_j=(W^{\top}\hat V^{-1}W)^{-1}$
- [ ] 能说明二元填补为什么没有 $\sigma^{2*}$
- [ ] 能说出二项与有序变量的替换方式
- [ ] 能描述「当连续再取整」的三步
- [ ] 能写出简单取整、抛硬币、自适应取整的规则
- [ ] 能推导自适应阈值并解释均值保留
- [ ] 能说出 Bernaards 等（2007）的主要结论
- [ ] 能写出潜正态与 probit 的等价关系
- [ ] 能描述 Albert–Chib 的两步
- [ ] 能写出连续 + 二元模型与条件正态公式
- [ ] 能说明 Ω 为什么不能直接抽 Wishart
- [ ] 能描述 Browne 的逐元素 MH
- [ ] 能写出有序潜正态模型与切点区间
- [ ] 能描述 Cowles 的切点 MH 与 $\nu^2=5.8/n$
- [ ] 能解释 FCS 在二元 + 连续下的末端效应
- [ ] 能识别完美预测及其对 MI 的后果
- [ ] 能描述 White 增广的记录数与权重
- [ ] 能描述潜正态的界约束与 Beta(1,1) 先验
- [ ] 能比较 FCS、联合正态、潜正态的优缺点
- [ ] 能说出两者难以区分的两个条件
- [ ] 能说出高阶关联的局限与广义位置模型
- [ ] 能列出二元 MI 前的三个诊断问题
- [ ] 能说出下一讲的核心：无序多分类的填补

> **下一讲**：[第 5 章　无序分类数据的多重填补](05-unordered-categorical.html) —— 从二元到多分类：多项 logit、广义位置模型、FCS 的相容性，以及分类变量之间的复杂关联。
