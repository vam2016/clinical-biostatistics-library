# 第 12 章　加权多重填补

## 学习目标

读完这一讲，你应该能够：

1. 说明抽样调查为什么需要权重，以及加权估计量回答的**估计目标**与不加权估计量有什么不同。
2. 解释「在各层内分别填补」在什么条件下有效，以及它的两个适用性限制。
3. 写出 Kim 等 (2006) 的线性估计量形式 (12.2)，并说明为什么它不能直接覆盖「Y 与权重都有缺失」的情形。
4. 复述 Rubin 方差在加权设定下产生偏倚的机制：三个成分相关、自效率失效。
5. 写出偏倚公式 (12.6) 与 (12.9)，并说明「权重落在回归设计矩阵张成的空间内」时偏倚为什么变为 0。
6. 由 (12.10) 推导实用做法：把权重放进填补模型的线性预测子。
7. 复述 Seaman 等 (2012a) 的四个相合性条件，并解释每个条件在实践中的含义。
8. 说明为什么方差相合性需要填补模型 (12.13) 含 $\mathbf{W}\mathbf{X}$ 与 $\mathbf{W}\mathbf{Z}$，以及省略 $\mathbf{W}\mathbf{Z}$ 的后果。
9. 解释多水平填补 (12.14) 如何近似满足 Rubin 方差准则，以及它与分层填补 (12.21) 的关系。
10. 读懂表 12.1 的八种方法比较，说明 MLMI-Het 与 MLMI-SMC 为什么胜出。
11. 说明域估计中「点估计可以无偏、方差通常偏大」的分裂结论，以及填补者与分析师分离时的处理。
12. 描述两阶段分析（单元无反应加权 + 条目无反应填补）的逻辑与用途。

## 先修检查

- **第 2 讲**：Rubin 规则、自效率（self-efficiency）、congeniality。本章的核心问题是「加权设定下自效率失效」，不理解第 2 讲的推导就无法理解偏倚从哪来。
- **第 9 讲**：多水平模型、随机截距、第一水平协方差矩阵、jomo 的 2 水平填补。12.4 节的多水平方法就是第 9 讲模型在「权重层」上的应用。
- **第 6 讲**：SMC-FCS 与协变量缺失。12.3 节说「权重与部分观测变量的交互」需要第 6 章的方法。
- **基础统计**：加权最小二乘、三明治方差、逆概率加权（IPW）、分层抽样。若这些不熟，先看第 1 讲与第 7 讲的相关小节。

一个 5 行补充：加权最小二乘估计 $\hat\beta_W=(\mathbf X^T\mathbf W\mathbf X)^{-1}\mathbf X^T\mathbf W\mathbf Y$，其中 $\mathbf W=\mathrm{diag}(w_i)$。它的三明治方差是 $(\mathbf X^T\mathbf W\mathbf X)^{-1}\mathbf X^T\mathbf W\hat\varepsilon\hat\varepsilon^T\mathbf W\mathbf X(\mathbf X^T\mathbf W\mathbf X)^{-1}$。若权重来自抽样设计，$\hat\beta_W$ 估计的是**总体**（有限总体或超总体）的回归参数；不加权估计的则是样本所在混合分布的参数。两者只有在权重与模型无关时才一致。

---

## 12.1 在各层内使用模型基预测

### 12.1.1 分层 + 层内随机抽样 = 层内 MI

设想数据分为 $N$ 个簇（或层），第 $j$ 簇的实质模型参数为 $\boldsymbol\beta_j$。分析目标是某个预测的加权组合

$$
\theta=\sum_{j=1}^N w_j\,g(\boldsymbol\beta_j), \tag{12.1}
$$

其中 $w_j$ 是已知权重。**关键前提**：实质模型参数必须允许在各簇之间不同；否则加权对偏倚（进而相合性）没有影响，只影响精密度。最简单的例子是估计各簇均值的加权平均，此时 $g(\boldsymbol\beta_j)=\beta_j$：

$$
\theta=\sum_{j=1}^N w_j\beta_j.
$$

若**簇内抽样完全随机**、缺失为 MAR，就可以在每簇内部分别做常规 MI，得到 $\hat{\boldsymbol\beta}_{MI,j}$ 与 $\hat{\mathbf V}_{MI,j}$。$\theta$ 的相合估计为

$$
\hat\theta=\sum_{j=1}^N w_j\,g(\hat{\boldsymbol\beta}_{MI,j}),
$$

方差估计为 $\sum_j w_j^2\hat{\mathbf V}_{MI,j}$（当 $g$ 为线性时）。这之所以有效，是因为**每个簇内用的都是有效的 MI 程序**——簇内没有抽样权重，只有普通的缺失问题。

### 12.1.2 为什么这个办法不够

三个限制：

1. **数据结构可能比简单分层复杂**。多阶段抽样、整群抽样、事后分层，权重不是「每层一个数」。
2. **每层要足够大**才能支持层内 MI。层太小，填补模型参数估不准，填补值噪声大。
3. **权重可能每个单位都不同**（例如逆应答概率权重）。此时「层」退化为「每人一层」，层内 MI 不可行。除非把相近权重的人归成一组——这是 ad hoc 的，但常常可用。

若放弃分层办法、对整个加权数据做 MI，则会出现后文的核心问题：**Rubin 方差公式有偏，点估计也可能有偏**。原因是填补所遵循的抽样结构与数据的抽样结构不匹配。这引出 12.2 的偏倚分析与 12.4 的多水平方法。

---

## 12.2 MI 方差估计量中的偏倚

### 12.2.1 Kim 等 (2006) 的线性估计量框架

Kim 等把分析限定为如下形式的线性估计量：

$$
\hat\theta_C=\mathbf a_O^T\mathbf Y_O+\mathbf a_M^T\mathbf Y_M, \tag{12.2}
$$

其中 $C$ 表示完整（或经填补补全）数据的估计；$\mathbf a_O$（$n_O\times1$）与 $\mathbf a_M$（$n_M\times1$）是**无缺失**的系数向量——它们包含调查设计的权重、协变量取值等。练习 12.1 说明：线性回归参数 $\boldsymbol\beta$ 的任意线性函数 $\mathbf c^T\boldsymbol\beta$ 的估计都可以写成这个形式。

这个框架覆盖不了「$\mathbf Y$ 与 $\mathbf a$ 同时缺失」的情形。但它给出的洞见足以指导实践：**偏倚来自填补值与权重结构的不匹配**。

### 12.2.2 三个成分的分解

对标量情形，常规 MI 方差估计是

$$
\hat V_{MI}=\hat W+\left(1+\frac{1}{K}\right)\hat B,
\qquad
\hat B=\frac{1}{K-1}\sum_{k=1}^K(\hat\theta_k-\hat\theta_{MI})^2.
$$

把 MI 估计量分解为

$$
\hat\theta_{MI}
=\hat\theta_C+(\hat\theta_{MI,\infty}-\hat\theta_C)+(\hat\theta_{MI}-\hat\theta_{MI,\infty}), \tag{12.3}
$$

其中 $\hat\theta_{MI,\infty}=\lim_{K\to\infty}\hat\theta_{MI}$。三项分别是：完整数据估计、$K\to\infty$ 时填补带来的系统移动、有限 $K$ 的 Monte Carlo 噪声。

Kim 等证明：要使 Rubin 方差近似无偏，**(12.3) 右端三项必须互不相关**。一个直接推论是

$$
\mathrm{Var}(\hat\theta_{MI,\infty})\simeq\mathrm{Var}(\hat\theta_C)+\mathrm{Var}(\hat\theta_{MI,\infty}-\hat\theta_C), \tag{12.4}
$$

这正是 Meng (1994) 的**自效率**要求（第 2 讲 §2.8.3）。等价地：在整个抽样过程上取期望时，$\hat\theta_C$ 与 $(\hat\theta_k-\hat\theta_C)$ 的平均协方差为零。若成立，则

$$
E(\hat B)\simeq\mathrm{Var}(\hat\theta_{MI,\infty}-\hat\theta_C).
$$

对第 2 章的相容例子、完全随机抽样，只要填补值的期望是观测数据的线性函数，即

$$
E(\mathbf Y_{M,k}^*\mid\mathbf Y_O)=\mathbf H\mathbf Y_O \tag{12.5}
$$

对某个固定的 $n_M\times n_O$ 矩阵 $\mathbf H$ 成立，这个条件就精确成立。第 2 章 §2.7 的线性回归填补就是这样的例子：可以算出 $\mathrm{Var}(\hat{\boldsymbol\beta}_{MI,\infty}-\hat{\boldsymbol\beta}_C)=\sigma^2\{(\mathbf X_O^T\mathbf X_O)^{-1}-(\mathbf X^T\mathbf X)^{-1}\}$，恰好等于 $E(\hat B)$。

### 12.2.3 权重进入后为什么失效

当调查权重进入 $\hat\theta_C$ 的定义后，上面的等式不再成立。Kim 等把偏倚写成 $\hat\theta_C$ 与 $\hat\theta_{MI,\infty}$ 的协方差的函数：

$$
E(\hat V_{MI})-\mathrm{Var}(\hat\theta_{MI})\simeq-2E\{\mathrm{Cov}(\hat\theta_k-\hat\theta_C,\hat\theta_C)\}.
$$

在 $Y_i$ 独立同方差 $\sigma^2$ 的情形下，

$$
\mathrm{Cov}(\hat\theta_k-\hat\theta_C,\hat\theta_C)=\sigma^2\mathbf a_M^T(\mathbf H\mathbf a_O-\mathbf a_M),
$$

于是

$$
\mathrm{Bias}=E(\hat V_{MI})-\mathrm{Var}(\hat\theta_{MI})
=2\sigma^2\mathbf a_M^T(\mathbf a_M-\mathbf H\mathbf a_O). \tag{12.6}
$$

**直觉**：权重让「填补值」与「完整数据估计」的误差方向相关。若缺失单位的权重高（它们代表更多总体单位），填补值的误差会被放大；而这个放大在 Rubin 规则里没有对应的项，于是方差估计偏离。

### 12.2.4 线性回归 + 逆概率加权

设实质模型与填补模型都是

$$
\mathbf Y\sim N(\mathbf X\boldsymbol\theta,\sigma^2\mathbf I), \tag{12.7}
$$

但由于抽样设计，估计要用加权最小二乘

$$
\hat{\boldsymbol\theta}=(\mathbf X^T\mathbf W\mathbf X)^{-1}\mathbf X^T\mathbf W\mathbf Y, \tag{12.8}
$$

其中 $\mathbf W=\mathrm{diag}(w_i)$。此时 (12.6) 化为

$$
\mathrm{Bias}=2\sigma^2\left[\mathbf w_M^T\mathbf w_M
-\mathrm{tr}\{\mathbf w_O^T\mathbf X_O(\mathbf X_O^T\mathbf X_O)^{-1}\mathbf X_M^T\mathbf w_M\}\right]. \tag{12.9}
$$

**关键的实用推论**：若权重落在回归变量张成的空间内，即存在固定的 $(1\times p)$ 向量 $\mathbf d$ 使

$$
\mathbf w_O=\mathbf X_O\mathbf d,\qquad \mathbf w_M=\mathbf X_M\mathbf d,
$$

则

$$
\mathrm{Bias}=2\sigma^2\left[\mathbf d^T\mathbf X_M^T\mathbf X_M\mathbf d
-\mathrm{tr}\{\mathbf d^T\mathbf X_O^T\mathbf X_O(\mathbf X_O^T\mathbf X_O)^{-1}\mathbf X_M^T\mathbf X_M\mathbf d\}\right]
=2\sigma^2[\mathbf d^T\mathbf X_M^T\mathbf X_M\mathbf d-\mathbf d^T\mathbf X_M^T\mathbf X_M\mathbf d]=0. \tag{12.10}
$$

**实用含义**：至少在线性回归下，**把权重加进线性预测子**就能消除 Rubin 方差的偏倚。这是 12.3 节「填补模型必须含权重」的最初动机。

---

## 12.3 带权重的 MI

### 12.3.1 点估计的相合性条件

Seaman 等 (2012a) 把 Kim 等的结果推广到一般回归。先看无权重时，实质模型的估计是某个无偏估计方程的解：

$$
\sum_{i=1}^n\mathbf U(\hat{\boldsymbol\theta};\mathbf Y_i)=\mathbf 0.
$$

有抽样设计时，改为解加权估计方程：

$$
\sum_{i=1}^n w_i\mathbf U(\hat{\boldsymbol\theta};\mathbf Y_i)=\mathbf 0.
$$

若有缺失，第 $i$ 个单位的第 $k$ 个填补值记为 $\mathbf Y_{i,k}^*$，则每份填补数据解

$$
\sum_{i\in O}w_i\mathbf U(\hat{\boldsymbol\theta};\mathbf Y_i)+\sum_{i\in M}w_i\mathbf U(\hat{\boldsymbol\theta};\mathbf Y_{i,k}^*)=\mathbf 0.
$$

Seaman 等给出的四个条件：

1. **设计权重正确。**
2. **给定用于计算权重的变量，个体被抽入样本的概率不依赖于其数据 $\mathbf Y_i$。**
3. **在样本内，给定权重与观测数据，数据满足 MAR。**
4. **填补模型包含权重且设定正确。**

则 MI 估计量

$$
\hat{\boldsymbol\theta}_{MI}=\frac{1}{K}\sum_{k=1}^K\hat{\boldsymbol\theta}_k \tag{12.11}
$$

在 $K=\infty$ 时对 $\theta$ 相合。

逐条解读：

- 条件 2 在设计权重下自动成立（数据按设计收集）；估计权重下要求权重模型正确。
- 条件 3 把 MAR 的「条件」从「观测数据」扩展到「权重 + 观测数据」。若权重本身携带缺失信息（例如高权重者更可能缺失），MAR 必须在给定权重后成立。
- 条件 4 是本章的核心操作要求：**填补模型至少要把权重作为额外变量纳入**。更强的要求是纳入权重与所有变量的交互；由于部分变量有缺失，这意味着要处理「权重 × 部分观测变量」的交互，需要第 6 章的方法。

实践建议：在许多情形下，纳入**权重与完全观测变量**的交互就够了。纳入全部交互会损失效率或引发拟合问题。

关于估计权重：若用估计权重（例如单元无反应权重）对单元无反应加权、再对条目无反应填补，只要权重模型正确，(12.11) 仍相合；设计权重与估计权重也可以结合使用。

**$K=\infty$ 只是形式上的要求**。实践中并不比其他情形需要更多填补——这一点与第 11 讲的测量误差形成对比（那里 FMI 高，需要更多 $K$）。

这个结果对**任何缺失模式、任何概率模型或链接函数**都成立，只要估计方程是得分方程。这是本章最一般的结论。

### 12.3.2 方差估计的相合性条件

Rubin 方差在加权设定下，**只在「结局部分观测、协变量完全观测」的线性回归**中得到了形式证明。协变量也缺失时只有渐近上偏；Seaman 等的模拟显示上偏 < 4%，大多数参数 < 1%。

设定：$Y_i$ 部分观测，$p$ 个解释变量 $\mathbf X_i$，$q$ 个辅助变量 $\mathbf Z_i$；$\mathbf W$ 是 $n\times n$ 权重对角阵。实质模型与估计量遵循 (12.7)–(12.8)。完整数据的三明治方差为

$$
\hat{\mathbf V}=(\mathbf X^T\mathbf W\mathbf X)^{-1}
\{\mathbf X^T\mathbf W(\mathbf Y-\mathbf X\hat{\boldsymbol\theta})(\mathbf Y-\mathbf X\hat{\boldsymbol\theta})^T\mathbf W\mathbf X\}
(\mathbf X^T\mathbf W\mathbf X)^{-1}. \tag{12.12}
$$

构造扩展协变量矩阵

$$
\mathbf X_{\text{ext}}=(\mathbf X,\ \mathbf W\mathbf X,\ \mathbf Z,\ \mathbf W\mathbf Z).
$$

Seaman 等证明：若

1. 12.3.1 的四个条件成立；
2. 缺失 $Y_i$ 的填补模型为
$$
\mathbf Y\sim N(\mathbf X_{\text{ext}}\boldsymbol\beta,\sigma^2\mathbf I); \tag{12.13}
$$
3. 每份填补数据用加权估计量与三明治方差，再按 Rubin 规则合并，

则 $\hat{\boldsymbol\theta}_{MI}$ 相合、$\hat{\mathbf V}_{MI}$ 渐近无偏、$K=\infty$ 时相合。

**若省略 $\mathbf W\mathbf Z$**、只用 $\mathbf X,\mathbf Z$ 标准填补，则方差相合性失败，MI 方差**通常偏大**。这解释了 12.2.4 的推论为什么不够：权重加进预测子只处理了 $\mathbf W\mathbf X$，没有处理 $\mathbf W\mathbf Z$。

两个进一步结论：

- 若权重是**估计**的，严格来说要用考虑权重不确定性的三明治方差（Robins 等，1994），否则方差上偏。
- 对 logistic 实质模型、协变量缺失，Seaman 等的模拟显示方差有很小（可忽略）的上偏。

**小结**：加权估计量可以做 MI，最低要求是**填补模型含权重**；理想情况还要含权重与所有变量的交互。后者在很多应用中不做也不会造成严重高估。

---

## 12.4 多水平方法

### 12.4.1 从「权重作为线性项」到「权重层作为第二水平」

前文的结论是：要让 Rubin 方差有效，填补模型必须含权重（必要时含全部交互），而且必须正确设定。问题在于「正确设定」可能要求权重的**非线性**效应或**倒数权重**。结果是一个复杂、噪声大的填补模型。

一个替代思路来自 (12.10)：偏倚在权重落入回归变量张成空间时消失。具体地，若 $p$ 个协变量中第一个是截距、第二个是权重，取 $\mathbf d=(0,1,0,\dots,0)^T$ 就满足条件。但这只对**均值**的方差估计充分；一旦有协变量（包括标识组的变量，即「域」），就需要同时纳入协变量及其与权重的交互。

**分组近似**：把权重分成 $g=1,\dots,G$ 组，在 $\mathbf X$ 最左侧加 $G$ 个组虚拟变量，取 $\mathbf d=(\bar w_1,\dots,\bar w_G,0,\dots,0)^T$，其中 $\bar w_g$ 是第 $g$ 组的平均权重。此时 (12.10) 的准则**近似**满足；组内权重标准差越小，近似越好。实际中权重常由一组分类预测变量算出，所以按这些变量分组往往可行。

这个做法的优点：**不要求权重与因变量的关系是线性的**，组间完全无结构。缺点：要拟合大量固定参数。

**改进**：让 $G$ 个权重组定义数据的**第二层**，加入随机截距。这仍近似满足准则，但可以跨组汇聚信息。若还允许第一水平变量的协方差矩阵随层变化，就得到异方差版本。

### 12.4.2 模型 (12.14)

设实质模型是 $y_{i,j}$ 对 $x_{1,i,j},x_{2,i,j}$ 的加权线性回归，$i=1,\dots,n_j$ 是层 $j=1,\dots,J$ 内的单位，权重为 $w_j$。令权重层为第二水平：

$$
\begin{pmatrix}y_{i,j}\\x_{1,i,j}\\x_{2,i,j}\end{pmatrix}
\sim N\left(
\begin{pmatrix}\theta_{0,0,j}+u_{0,j}\\\theta_{1,0,j}+u_{1,j}\\\theta_{2,0,j}+u_{2,j}\end{pmatrix},
\boldsymbol\Omega_j\right),
\qquad
\begin{pmatrix}u_{0,j}\\u_{1,j}\\u_{2,j}\end{pmatrix}\sim N(\mathbf 0,\boldsymbol\Psi),
$$

$$
\boldsymbol\Omega_j\sim W^{-1}(a,\mathbf A^{-1}). \tag{12.14}
$$

要点：

- 每个变量都有**随机截距**，所以各层可以有不同的均值水平。
- **第一水平协方差矩阵 $\boldsymbol\Omega_j$ 随层变化**，所以 $y,x_1,x_2$ 之间的关联（包括「权重与变量的关系」）可以随层不同。这等价于允许权重与变量的交互，但不需要线性形式。
- 逆 Wishart 先验是共轭的，简化计算。

与「权重作为线性项 + 全部交互」相比，(12.14) 的优点：跨层关系不必线性，由数据驱动，并跨层汇聚信息。它只**近似**满足 Rubin 方差的准则，但在许多应用中经验方差与 Rubin 方差的差异很小。

一个极限情形：若每层内权重相同，当每层观测数增大时，这个方法趋于「每层内分别填补」——后者是自然的、常常最优的做法。但若某些层缺失比例高，多水平方法可以借力其他层。

### 12.4.3 模拟评估

**数据生成 (12.15)**：三个变量 $Y,X_1,X_2$；$n=400$，10 层、每层 40 人，对应已知权重。

$$
\begin{pmatrix}x_{1,i,j}\\x_{2,i,j}\end{pmatrix}\sim N\left(\begin{pmatrix}0\\0\end{pmatrix},\begin{pmatrix}0.5&0.2\\0.2&0.5\end{pmatrix}\right),
\qquad e_{i,j}\sim N(0,1),
$$

$$
\boldsymbol\beta_0=(1,2,\dots,10),\quad
\boldsymbol\beta_1=0.2\boldsymbol\beta_0,\quad
\boldsymbol\beta_2=0.5\boldsymbol\beta_0,
$$

$$
y_{i,j}=\beta_{0,j}+\beta_{1,j}x_{1,i,j}+\beta_{2,j}x_{2,i,j}+e_{i,j}. \tag{12.15}
$$

实质模型是加权线性回归

$$
Y_{i,j}=\alpha_0+\alpha_1X_{1,i,j}+\alpha_2X_{2,i,j}+\epsilon_{i,j}, \tag{12.16}
$$

权重为

$$
\mathbf w=\left(\frac{1}{0.1},\frac{1}{0.2},\dots,\frac{1}{1}\right)=(10,5,\dots,1). \tag{12.17}
$$

总体值（数值估计）为 $(\alpha_0,\alpha_1,\alpha_2)=(3.414,0.685,1.707)$。这个取值刻意极端，以便区分各方法；实际应用中权重与参数通常更接近。

缺失机制：三个变量都缺失，缺失比例与权重成正比：

$$
p_{\text{miss},j}=\frac{2w_j}{\sum_{s=1}^{10}w_s}. \tag{12.24}
$$

**八种方法**（$K=20$，jomo，预热 500、间隔 500）：

| 代号 | 填补模型 | 公式 |
|---|---|---|
| MI-noW | 三元正态，不含权重 | (12.18) |
| MI-W | 三元正态，权重作线性协变量 | (12.19) |
| MI-xW | SMC：$X$ 的联合分布 + $Y\mid X,w$ 含 $w$ 与 $w\times X$ 交互 | (12.20) |
| MI-S | 层内分别三元正态 | (12.21) |
| MLMI-Hom | 随机截距，共同 $\boldsymbol\Omega$ | (12.22) |
| MLMI-Het | 随机截距，层间随机 $\boldsymbol\Omega_j$ | (12.14) |
| MLMI-SMC | (12.20) 加第二层随机效应 | (12.23) |

**表 12.1　模拟结果（原书表 12.1，印刷第 326 页；1000 次重复，$K=20$）**

| 方法 | $\alpha_0$ 均值 | SE$_{\text{emp}}$ | SE$_{MI}$ | 覆盖 | $\alpha_1$ 均值 | SE$_{\text{emp}}$ | SE$_{MI}$ | 覆盖 | $\alpha_2$ 均值 | SE$_{\text{emp}}$ | SE$_{MI}$ | 覆盖 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 真值 | 3.414 | | | | 0.685 | | | | 1.707 | | | |
| 完整数据 | 3.428 | 0.097 | 0.096 | 0.946 | 0.682 | 0.278 | 0.276 | 0.942 | 1.723 | 0.292 | 0.283 | 0.939 |
| 完整记录 | 5.343 | 0.177 | 0.199 | 0.000 | 1.077 | 0.372 | 0.355 | 0.775 | 2.676 | 0.405 | 0.372 | 0.302 |
| MI-noW | 5.182 | 0.133 | 0.272 | 0.000 | 1.204 | 0.341 | 0.448 | 0.846 | 2.775 | 0.341 | 0.432 | 0.285 |
| MI-W | 2.435 | 0.247 | 0.316 | 0.070 | 1.102 | 0.580 | 0.619 | 0.907 | 1.899 | 0.653 | 0.726 | 0.961 |
| MI-xW | 2.142 | 0.478 | 0.509 | 0.281 | 0.100 | 0.763 | 0.801 | 0.926 | 0.771 | 0.667 | 0.923 | 0.939 |
| MI-S | 3.476 | 0.155 | 0.182 | 0.974 | 0.796 | 0.353 | 0.422 | 0.961 | 1.461 | 0.420 | 0.501 | 0.958 |
| MLMI-Hom | 3.567 | 0.283 | 0.248 | 0.859 | 1.187 | 0.335 | 0.355 | 0.729 | 2.650 | 0.397 | 0.394 | 0.353 |
| MLMI-Het | 3.527 | 0.175 | 0.191 | 0.928 | 0.781 | 0.450 | 0.445 | 0.924 | 1.656 | 0.483 | 0.482 | 0.942 |
| MLMI-SMC | 3.535 | 0.157 | 0.193 | 0.959 | 0.717 | 0.354 | 0.393 | 0.958 | 1.783 | 0.393 | 0.432 | 0.941 |

读数：

1. **完整记录最差**：三个参数的覆盖率 0.000 / 0.775 / 0.302。缺失与权重成正比时，完整记录样本的系统性偏差极大。
2. **MI-noW 同样糟糕**：$\alpha_0$ 覆盖率 0.000，$\alpha_1$ 的 MI SE（0.448）远大于经验 SE（0.341）——这正是 12.2 的方差偏倚。
3. **MI-W 与 MI-xW 矫枉过正**：$\alpha_0$ 从 3.414 降到 2.4 与 2.1，$\alpha_1$ 从 0.685 降到 1.1 与 0.1。线性权重项在极端权重下不够灵活，交互项又引入了不稳定。
4. **MI-S 并无偏**（$\alpha_0$ 3.476、$\alpha_1$ 0.796、$\alpha_2$ 1.461），覆盖率也好（0.974/0.961/0.958）；但 MI SE 与经验 SE 的差距在各方法中都存在。
5. **MLMI-Hom 在 $\alpha_1,\alpha_2$ 上很差**（1.187、2.650），覆盖率 0.729、0.353。共同协方差矩阵无法容纳层间斜率差异，这是 (12.22) 的结构性缺陷。
6. **MLMI-Het 与 MLMI-SMC 胜出**：三个参数的覆盖率都在 0.92–0.96，偏倚最小。MLMI-Het 的经验 SE 与 MI SE 更一致（如 $\alpha_1$：0.450 vs 0.445）；MLMI-SMC 的偏倚更低（$\alpha_1$：0.717 vs 0.781）。
7. 对 logistic 实质模型，Quartagno 等 (2020) 发现 (12.22) 略优于 (12.14)。

### 示例 12.1　千年队列研究

千年队列研究（MCS）追踪约 19,000 名 2000/2001 年出生于英国的儿童（Plewis，2007）。分析聚焦第二波（约 3 岁），家庭收入与听力问题约 12% 缺失。实质模型是 Bracken 入学准备度得分对三个变量的加权回归：家庭收入对数、听力问题（1 = 有）、兄弟姐妹数。

比较：完整记录（CR）、MI-noW、MI-xW、MI-S、MLMI-Het（(12.14)）。jomo，预热 500、间隔 500，$K=20$。权重只有 9 个不同取值，用来定义 MI-S 的层与多水平的第二层。

**表 12.2　千年队列研究分析（原书表 12.2，印刷第 328 页）**

| 方法 | 常数 均值 | SE | 收入对数 均值 | SE | 听力问题 均值 | SE | 兄弟姐妹 均值 | SE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| CR | −0.683 | 0.051 | 0.292 | 0.013 | 0.101 | 0.033 | −0.198 | 0.011 |
| MI-noW | −0.749 | 0.047 | 0.313 | 0.012 | 0.090 | 0.030 | −0.208 | 0.009 |
| MI-xW | −0.744 | 0.049 | 0.311 | 0.011 | 0.089 | 0.032 | −0.208 | 0.009 |
| MI-S | −0.703 | 0.083 | 0.309 | 0.021 | 0.074 | 0.049 | −0.206 | 0.016 |
| MLMI-Het | −0.772 | 0.046 | 0.320 | 0.011 | 0.090 | 0.031 | −0.206 | 0.009 |

读数：

1. MI 后的点估计与 CR 略有不同，提示缺失机制涉及结局。这是 MAR 下 CR 有偏的典型信号。
2. MI-xW 与 MI-S 理论上正确，但 SE 更大——它们效率低于 MLMI-Het。
3. MLMI-Het 的 SE 小于 CR（0.046 vs 0.051；0.011 vs 0.013），提示找回了部分信息。
4. **但不要过度解读 SE 的缩小**：若缺失机制涉及结局，CR 本身就是无效的，比较 SE 没有意义。这句话是作者对读者的重要提醒。

---

## 12.5 进一步议题

### 12.5.1 域中的估计

域（domain）是数据的子集，例如按社会群体或族裔分类汇总经济数据。

**点估计**：若填补模型正确，即使域示性变量没有出现在填补模型中，域内估计**不会**有偏。原因是：填补模型给出的是 $f(X\mid \text{观测})$，正确的模型在域内与域外都正确；把域内记录挑出来分析，不引入偏倚。

**方差**：若域示性变量及其与权重的交互不在填补模型中，MI 方差**通常偏大**。这与 12.2 的机制相同：域内的权重结构没有被填补模型捕捉。

处理：

- 若填补者 = 分析师，用多水平方法即可避免。
- 若填补者 ≠ 分析师（如公开数据），理想情形是公布填补模型。若未公布或未含域变量，由 congeniality 的讨论可知：MI 方差通常仍小于完整记录方差，所以 MI 区间虽然可能过度覆盖，仍优于 CR。

### 12.5.2 两阶段分析

把缺失分成两类：

- **单元无反应**（unit non-response）：整个单位没有数据 → 用**加权**处理。
- **条目无反应**（item non-response）：单位有部分数据 → 用**填补**处理，且填补要考虑权重。

这就是 Seaman 等 (2012a) 的动机。好处：加权模型与填补模型都被简化，更可能正确设定。代价：两阶段都只用一种工具，效率可能低于「两阶段都用 MI」。

**实用价值**：把加权用于第一阶段是一种**稳健性诊断**。若两阶段的点估计有实质差异，说明数据结构（尤其是交互作用）值得进一步检查。

### 12.5.3 权重模型中的缺失值

若权重是估计的，用于推导权重的变量可能有缺失，导致**权重本身缺失**。作者提出的思路（文献中尚未探索）：用 SMC-MI 把权重作为额外协变量纳入填补模型，其缺失值按与实质模型相容的方式填补。填补后每个单位有观测或平均填补的权重，再用来构造权重层，套用多水平方法。若缺失权重很少，也可以用 Carpenter 与 Plewis (2011) 的校准程序代入「最佳猜测」值。

---

## 12.6 讨论

本章的核心结论：

1. **若填补模型不含权重，却对每份填补数据拟合加权实质模型并套 Rubin 规则，点估计通常不相合、标准误通常向上偏。**
2. Kim 等 (2006) 因域估计问题得出「MI 通常不建议用于公开数据」的结论；作者认为**这个结论过于消极**。本章的多水平方法提供了可行的替代。
3. **纳入权重在具体分析中有多重要，难以预测**。若 CR 分析在纳入/省略设计权重时几乎没有差别，那么填补模型如何纳入权重就是次要问题。当实质模型是回归时常常如此，因为 MAR 所需的协变量与辅助变量往往正是定义权重之变量的良好替代。
4. 若权重要紧，建议 **MI-xW（SMC-MI）** 或更好——**MLMI-Het / MLMI-SMC**。

一个诚实的判断：本章的很多结果依赖「权重正确」「MAR 给定权重后成立」这些不可检验的假定；方法选择只能在假定下比较效率与稳健性。

---

## 教学补充

### 表 12.3　加权 MI 的方法选择（教学整理）

| 场景 | 推荐 | 理由 |
|---|---|---|
| 各层内随机抽样、层足够大 | 层内 MI（12.1） | 理论最干净，层内无权重问题 |
| 权重取值少（如 9 种） | MI-S 或 MLMI | 层可直接定义 |
| 权重连续、层内斜率相同 | MLMI-Hom | 简单、稳定 |
| 权重连续、层间关系不同 | MLMI-Het 或 MLMI-SMC | 允许层间协方差/斜率变化 |
| 只有结局缺失 | 权重作为线性项 + 交互即可 | (12.13) 的简化形式 |
| 权重本身有缺失 | SMC-MI 填补权重，再分层 | 12.5.3，尚无文献实践 |
| 公开数据、填补者≠分析师 | 公布填补模型；否则用 MI 区间但注明可能过度覆盖 | 12.5.1 |

### 三个必须记住的公式

1. **(12.2)**：$\hat\theta_C=\mathbf a_O^T\mathbf Y_O+\mathbf a_M^T\mathbf Y_M$——线性估计量框架，权重藏在 $\mathbf a$ 里。
2. **(12.10)**：权重落在设计矩阵张成空间内 ⇒ 方差偏倚为 0——这是「把权重加进预测子」的理论依据。
3. **(12.13)**：$\mathbf Y\sim N(\mathbf X_{\text{ext}}\boldsymbol\beta,\sigma^2\mathbf I)$，$\mathbf X_{\text{ext}}=(\mathbf X,\mathbf W\mathbf X,\mathbf Z,\mathbf W\mathbf Z)$——方差相合的充分填补模型。

### 一个反直觉的事实

**MI-noW 的方差可以比完整记录还糟**。表 12.1 中，MI-noW 的 $\alpha_0$ MI SE（0.272）大于完整记录的 MI SE（0.199），而完整记录本身已经严重有偏。原因是：不含权重的填补模型把高权重层的缺失值按低权重层的分布填补，产生系统性错位；Rubin 规则把这个错位当成「填补间方差」，于是方差被夸大。**填补模型的错误可以同时污染点估计与方差估计。**

---

## 交互演示

### 图 12.1　加权与不加权估计的是不同的目标

```html
<div class="viz" data-viz id="viz-12-target">
  <div class="viz-head">
    <p class="viz-title">图 12.1　层斜率、权重与两个估计目标</p>
    <p class="viz-sub">教学构造。4 层，斜率 beta_j = j，权重 w = (2, 1.6, 1.3, 1)。绿色横线是不加权平均 2.5，橙色横线是加权平均。拖动某一层的权重，看加权目标如何移动；蓝点是各层斜率。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v12-w1">第 1 层权重 w1（基准 2.0） <output id="v12-w1-out">2.00</output></label>
        <input type="range" id="v12-w1" min="0.2" max="4" step="0.05" value="2">
      </div>
    </div>
    <div id="v12-target-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v12-target-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>各层斜率 β_j</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>不加权平均</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>加权平均</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v12-target-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var w1 = document.getElementById("v12-w1");
    var o1 = document.getElementById("v12-w1-out");
    var read = document.getElementById("v12-target-readout");
    var beta = [1, 2, 3, 4];

    function draw() {
      var w = [+w1.value, 1.6, 1.3, 1];
      o1.textContent = w[0].toFixed(2);
      var sw = w[0] + w[1] + w[2] + w[3];
      var wavg = (w[0] * beta[0] + w[1] * beta[1] + w[2] * beta[2] + w[3] * beta[3]) / sw;
      var uavg = 2.5;

      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 18, right: 30, bottom: 50, left: 66 },
        xDomain: [0.5, 4.5], yDomain: [0.6, 4.4],
        xTickValues: [1, 2, 3, 4], yTickValues: [1, 2, 3, 4],
        xFormat: function (v) { return "层 " + v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); },
        xLabel: "层", yLabel: "斜率 / 估计目标"
      });
      chart.setScales().axes();
      chart.hline(uavg, { color: "var(--series-3)", dash: "5 4", label: "不加权平均 2.50" });
      chart.hline(wavg, { color: "var(--series-2)", width: 2, label: "加权平均 " + wavg.toFixed(2) });
      for (var j = 0; j < 4; j++) {
        chart.dots([[j + 1, beta[j]]], { color: "var(--series-1)", r: 5 });
        chart.vline(j + 1, { color: "var(--line)", dash: "2 3" });
      }
      chart.text(chart.x(4) + 6, chart.y(beta[3]) - 2,
                 "w = " + w[3].toFixed(1), { size: 11, color: "var(--ink-3)" });

      read.innerHTML =
        "当前权重 (" + w.map(function (v) { return v.toFixed(2); }).join(", ") +
        ")：加权目标 = <b>" + wavg.toFixed(3) + "</b>，不加权平均 = <b>" +
        uavg.toFixed(2) + "</b>，差距 <b>" + (wavg - uavg).toFixed(3) + "</b>。" +
        "斜率随层递增，所以给低层（小斜率）更多权重会把目标往下拉。" +
        "加权估计不是「更准确的不加权估计」，而是<b>另一个参数</b>；" +
        "若研究目标是总体参数，就必须加权，反之亦然。";
    }
    w1.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 四个层斜率固定为 1,2,3,4；不加权平均恒为 2.5。
2. 增大第 1 层权重（斜率最小）会把加权平均向下拉；减小则向上拉，趋近 2.5。
3. 加权与不加权**不是同一个参数的两个估计**；选择哪个取决于研究问题，而不是「哪个更精确」。

### 图 12.2　填补模型不含权重时，方差为什么被高估

```html
<div class="viz" data-viz id="viz-12-bias">
  <div class="viz-head">
    <p class="viz-title">图 12.2　权重与填补模型错配的机制</p>
    <p class="viz-sub">教学构造。两层：低权重层（w=1，均值 0）与高权重层（w=4，均值 2）。两层的 X 都部分缺失。拖动「高权重层缺失比例」，比较三种填补：分层填补（正确）、合并填补不含权重（错配）、合并填补含权重（部分修正）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v12-pm">高权重层缺失比例 <output id="v12-pm-out">0.50</output></label>
        <input type="range" id="v12-pm" min="0.1" max="0.85" step="0.05" value="0.5">
      </div>
    </div>
    <div id="v12-bias-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v12-bias-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>分层填补（正确）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>合并、不含权重</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>合并、权重作线性项</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v12-bias-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var pm = document.getElementById("v12-pm");
    var om = document.getElementById("v12-pm-out");
    var read = document.getElementById("v12-bias-readout");

    var mu = [0, 2], sd = [1, 1], w = [1, 4];
    var nun = [200, 200];

    function draw() {
      var p = +pm.value;
      om.textContent = p.toFixed(2);
      var pmiss = [0.3, p];
      // 观测均值与观测比例
      var n_obs = nun.map(function (n, j) { return n * (1 - pmiss[j]); });
      var obs_mean = mu.slice();
      // 合并样本的观测均值（不含层信息）
      var pooled = (n_obs[0] * mu[0] + n_obs[1] * mu[1]) / (n_obs[0] + n_obs[1]);
      // 三种填补下的总体均值估计（权重按层总量）
      var Ntot = [nun[0] * w[0], nun[1] * w[1]];
      var Wtot = Ntot[0] + Ntot[1];
      // 分层：每层用本层观测均值
      var est_S = (Ntot[0] * obs_mean[0] + Ntot[1] * obs_mean[1]) / Wtot;
      // 合并不含权重：所有缺失值用 pooled 均值
      var est_noW = (Ntot[0] * ((n_obs[0] * mu[0] + (nun[0] - n_obs[0]) * pooled) / nun[0]) +
                     Ntot[1] * ((n_obs[1] * mu[1] + (nun[1] - n_obs[1]) * pooled) / nun[1])) / Wtot;
      // 合并含权重线性项：用 w 预测 X，近似为 pooled + b*(w - wbar)
      var wbar = (n_obs[0] * w[0] + n_obs[1] * w[1]) / (n_obs[0] + n_obs[1]);
      var cov = (n_obs[0] * (w[0] - wbar) * (mu[0] - pooled) + n_obs[1] * (w[1] - wbar) * (mu[1] - pooled)) / (n_obs[0] + n_obs[1]);
      var vw = (n_obs[0] * Math.pow(w[0] - wbar, 2) + n_obs[1] * Math.pow(w[1] - wbar, 2)) / (n_obs[0] + n_obs[1]);
      var b = vw > 1e-9 ? cov / vw : 0;
      function impW(j) { return pooled + b * (w[j] - wbar); }
      var est_W = (Ntot[0] * ((n_obs[0] * mu[0] + (nun[0] - n_obs[0]) * impW(0)) / nun[0]) +
                   Ntot[1] * ((n_obs[1] * mu[1] + (nun[1] - n_obs[1]) * impW(1)) / nun[1])) / Wtot;

      var truth = (Ntot[0] * mu[0] + Ntot[1] * mu[1]) / Wtot;
      var vals = [["分层填补", est_S, "var(--series-3)"],
                  ["合并，不含权重", est_noW, "var(--series-2)"],
                  ["合并，权重线性", est_W, "var(--series-1)"]];
      var lo = Math.min(est_S, est_noW, est_W, truth) - 0.3;
      var hi = Math.max(est_S, est_noW, est_W, truth) + 0.3;
      var chart = new P.Chart(host, {
        height: 320,
        margin: { top: 18, right: 30, bottom: 46, left: 150 },
        xDomain: [lo, hi], yDomain: [0.4, 3.6],
        xLabel: "总体加权均值的估计", yTickValues: [1, 2, 3],
        yFormat: function () { return ""; }
      });
      chart.setScales().axes();
      chart.vline(truth, { color: "var(--ink-3)", dash: "5 4", label: "真值 " + truth.toFixed(3) });
      for (var i = 0; i < 3; i++) {
        chart.hline(3 - i, { color: "var(--line)", dash: "2 3" });
        chart.dots([[vals[i][1], 3 - i]], { color: vals[i][2], r: 6 });
        chart.text(chart.m.left - 10, chart.y(3 - i), vals[i][0],
                   { size: 12, anchor: "end", color: "var(--ink-2)" });
        chart.text(chart.x(vals[i][1]) + 8, chart.y(3 - i),
                   vals[i][1].toFixed(3), { size: 11, color: vals[i][2], mono: true });
      }
      var bias_noW = est_noW - truth, bias_W = est_W - truth;
      read.innerHTML =
        "高权重层缺失 " + (p * 100).toFixed(0) + "%：真值 <b>" + truth.toFixed(3) +
        "</b>。分层填补 <b>" + est_S.toFixed(3) + "</b>（偏 " + (est_S - truth).toFixed(3) +
        "）；合并不含权重 <b>" + est_noW.toFixed(3) + "</b>（偏 " + bias_noW.toFixed(3) +
        "）；合并含权重线性项 <b>" + est_W.toFixed(3) + "</b>（偏 " + bias_W.toFixed(3) + "）。<br>" +
        "机制：合并填补把两层的观测值混在一起，高权重层的缺失值被低权重层的均值拉低；" +
        "缺失越多，偏倚越大。权重线性项能部分纠正，但当层内关系非线性或层数多时仍不够——" +
        "这就是原书主张多水平方法的原因。";
    }
    pm.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 分层填补的点估计始终落在真值上（因为每层用自己的观测均值）。
2. 合并、不含权重的点估计随高权重层缺失比例上升而**向下偏**：高层的缺失值被低层的低均值填补。
3. 权重线性项把偏倚压小，但不能完全消除；这对应原书「MI-W 不够、MI-xW 与多水平更好」的层级。

### 图 12.3　MLMI 的随机截距与层间协方差

```html
<div class="viz" data-viz id="viz-12-mlmi">
  <div class="viz-head">
    <p class="viz-title">图 12.3　权重层的随机截距：收缩如何稳定小层</p>
    <p class="viz-sub">原书第 12.4 节模型 (12.14) 的直观重新绘制；数值为教学构造。5 层，每层 8 个观测，真实层均值围绕总体均值波动。橙点是层内样本均值，蓝点是收缩后的 MLMI 估计。拖动 λ，看小层如何被拉向总体。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v12-lam">层内均值权重 λ <output id="v12-lam-out">0.60</output></label>
        <input type="range" id="v12-lam" min="0" max="1" step="0.05" value="0.6">
      </div>
    </div>
    <div id="v12-mlmi-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v12-mlmi-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>层内样本均值</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>MLMI 收缩估计</span>
      <span class="item"><span class="swatch" style="background:var(--series-3);opacity:.5"></span>真实层均值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v12-mlmi-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var lam = document.getElementById("v12-lam");
    var ol = document.getElementById("v12-lam-out");
    var read = document.getElementById("v12-mlmi-readout");

    var theta = [4.2, 4.9, 5.1, 5.6, 6.3];
    var theta_bar = 0;
    for (var j = 0; j < 5; j++) theta_bar += theta[j];
    theta_bar = theta_bar / 5;
    var obs = [3.9, 5.4, 5.3, 5.5, 6.9];

    function draw() {
      var l = +lam.value;
      ol.textContent = l.toFixed(2);
      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 18, right: 30, bottom: 50, left: 66 },
        xDomain: [0.5, 5.5], yDomain: [3, 7.4],
        xTickValues: [1, 2, 3, 4, 5], yTickValues: [3, 4, 5, 6, 7],
        xFormat: function (v) { return "层 " + v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); },
        xLabel: "权重层", yLabel: "层均值"
      });
      chart.setScales().axes();
      chart.hline(theta_bar, { color: "var(--ink-3)", dash: "5 4",
                               label: "总体均值 " + theta_bar.toFixed(2) });
      for (var j = 0; j < 5; j++) {
        var shrunk = theta_bar + l * (obs[j] - theta_bar);
        chart.line([[j + 0.7, theta[j]], [j + 1.3, theta[j]]],
                   { color: "var(--series-3)", width: 5, opacity: 0.35 });
        chart.dots([[j + 1, obs[j]]], { color: "var(--series-2)", r: 4.5 });
        chart.dots([[j + 1, shrunk]], { color: "var(--series-1)", r: 5.5 });
      }
      read.innerHTML =
        "λ = <b>" + l.toFixed(2) + "</b>：MLMI 估计 = 总体均值 + λ × (层内均值 − 总体均值)。" +
        "λ = 1 时是层内均值，λ = 0 时所有层都被压到总体均值。" +
        "λ 由「层间方差 / (层间方差 + 层内抽样方差)」决定：" +
        "样本越小、层间差异越小，λ 越小，收缩越强。" +
        "原书 (12.14) 的随机截距就是这个机制的多变量版本；" +
        "它的作用是让小层借用大层的信息，代价是引入一点偏倚。";
    }
    lam.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 五个层各有 8 个观测；层内样本均值与真实层均值有偏离（抽样噪声）。
2. λ 控制收缩：λ = 1 时用层内均值，λ = 0 时全部拉向总体；实际 λ 由方差成分估计。
3. 小层、层间差异小时收缩更强——这正是多水平模型比「分层填补」稳的原因，也是 MLMI-Hom 在层间斜率差异大时反而有偏的原因（收缩过头）。

---

## 案例：一份加权 MI 分析计划

**情境（教学构造，非原书数据）**：某全国调查估计「家庭收入对数」对儿童认知得分的影响，$n=8000$，抽样为分层多阶段，权重范围 0.3–6.0，收入与认知各有约 15% 缺失。

1. **明确估计目标**：是总体（加权）参数，还是样本（不加权）参数？若政策目标是总体，必须加权；若只关心样本内的关联，可不加权。本案例取总体。
2. **检查 CR 的加权敏感性**：分别做加权与不加权 CR，比较点估计。若差异很小，填补模型是否含权重是次要问题（原书 §12.6 的建议）。
3. **选择填补模型**：权重连续且层数多，优先 **MLMI-Het**（(12.14)）：权重分组定义第二层，随机截距 + 层间随机协方差。若软件不可用，退到 **MLMI-Hom**（共同协方差）或 **MI-xW**（权重 × 变量交互）。
4. **检查权重分组**：把权重按分位数（或按原始取值）分成 $G$ 组，尽量让**组内权重标准差小**；这是近似满足 (12.10) 的关键。
5. **定 $K$**：先跑 $K_0=20$ 试点，估计 FMI；按第 14 讲 §14.6 定 $K$。加权 MI 的 FMI 通常高于普通缺失数据。
6. **域估计**：若要按族裔/地区汇总，把域示性变量及其与权重的交互放进填补模型；否则域内方差会偏大。
7. **敏感性分析**：(i) 含权重 vs 不含权重的填补模型；(ii) 分组数 $G$ 的影响；(iii) 分层填补 vs 多水平；(iv) 两阶段（加权 + 填补）vs 一体化 MI 的点估计比较。
8. **报告**：权重来源与范围、填补模型（含权重层定义）、$K$、FMI、域估计的注意事项、敏感性分析的结论。

**R 复算的教学数值**（第 2 节，$n=400$，10 层，$K=20$，200 次重复，真值 4.000）：

| 方法 | 均值 | 偏倚 | 经验 SE | 平均 MI SE | 覆盖率 |
|---|---:|---:|---:|---:|---:|
| 完整记录 | 4.271 | 0.271 | 0.224 | 0.146 | 0.570 |
| MI-noW | 4.260 | 0.260 | 0.217 | 0.147 | 0.580 |
| MI-W | 4.259 | 0.259 | 0.219 | 0.147 | 0.565 |
| MI-xW | 4.220 | 0.220 | 0.201 | 0.130 | 0.610 |
| MI-S | 3.954 | −0.046 | 0.203 | 0.165 | 0.880 |
| MLMI-Hom | 4.239 | 0.239 | 0.219 | 0.149 | 0.615 |

读法：完整记录与三种「合并填补」都有约 0.22–0.27 的偏倚，覆盖率只有 0.57–0.62。只有**层内填补（MI-S）**接近无偏（−0.05），但层内样本小（40 人）、缺失多（最高 36%），MI SE 偏低，覆盖率 0.88 仍不足。MLMI-Hom 因共同协方差无法容纳层间斜率差异而失败。**这正是原书主张 MLMI-Het/MLMI-SMC 的原因**；本机 `jomo` 的 `meth = "random"`（MLMI-Het）接口在 R 4.6.0 下崩溃，所以本讲没有实跑 MLMI-Het。

---

## R 复算：加权与不加权、六种填补方法、jomo 细节

`code/chapter-12.R` 是教学实现，不是原书代码；数据为教学构造，非原书数据。2026-11-19 在 R 4.6.0 实跑（base R + `MASS` + `jomo` 2.7.6），退出码 0，输出如下（原样贴入）：

```text
=== 1. 设计权重改变估计目标：加权 vs 不加权 ===
教学构造（仿原书练习 2）：4 层，每层 40 人，共 n = 160；
X ~ N(0, 2)；Y = j X + e，第 j 层斜率 beta_j = j，e ~ N(0,1)；
层权重 w = (2, 1.6, 1.3, 1)。实质模型为 Y = alpha0 + alpha1 X。
加权估计目标是 sum(w_j beta_j)/sum(w_j)，不是 beta_j 的简单平均。

真实加权斜率 alpha1 = sum(w_j j)/sum(w_j) = 2.2203
不加权斜率 beta_j 的简单平均 = 2.5000

不加权回归 Y ~ X        2.341 (0.101)
加权回归 Y ~ X（权重 wt） 2.114 (0.096)

读法：不加权回归的期望是层斜率的等权平均 2.5；加权回归的期望是
总体加权目标 2.22。本次实现的估计为 2.341 与 2.114，两个 95% CI 都覆盖
各自的期望值。二者都不是「错误」，但回答的是不同问题；若目标是总体
加权参数却用不加权估计，长期偏倚约 0.28。

=== 2. 权重依赖的条目缺失：六种方法比较 ===
改用 10 层、每层 40 人（n = 400），权重 w_j = 11 - j（10, 9, ..., 1），
beta_j = j；X ~ N(0,2)；Y = j X + e。真实加权 alpha1 = 220/55 = 4.000，
不加权平均 = 5.500。X 的缺失概率 p_miss,j = 2 w_j / 55（给定层为 MAR），
即高权重层缺失更多。K = 20 次填补，R = 200 次重复。方法：
完整记录；MI-noW（X ~ Y）；MI-W（X ~ Y + wt）；MI-xW（X ~ Y * wt）；
MI-S（层内 X ~ Y）；MLMI-Hom（jomo1rancon，层为第二水平）。

核对：真实加权 alpha1 = 4.0000，不加权平均 = 5.5000

方法         均值   偏倚  经验SE 平均MI SE 覆盖率
完整记录    4.271    0.271     0.224     0.146    0.570
MI-noW          4.260    0.260     0.217     0.147    0.580
MI-W            4.259    0.259     0.219     0.147    0.565
MI-xW           4.220    0.220     0.201     0.130    0.610
MI-S            3.954   -0.046     0.203     0.165    0.880
MLMI-Hom        4.239    0.239     0.219     0.149    0.615

读法：完整记录与 MI-noW 的偏倚约 0.27，覆盖率只有 0.57–0.58；
前者丢掉了缺失层的信息，后者的填补模型不含权重。
MI-W 把权重作为线性项，但 X|Y 与权重的关系是非线性的，偏倚几乎不变；
MI-xW 加入权重×Y 交互后降到约 0.22，仍不够。
MI-S 在层内填补，偏倚 −0.05，是唯一接近无偏的方法；
但层内样本小、缺失多，MI SE 偏低，覆盖率 0.88 仍不足。
MLMI-Hom 用共同协方差与随机截距，无法容纳层间斜率差异，
偏倚 0.24、覆盖率 0.62——这正是原书主张 MLMI-Het/MLMI-SMC 的原因。

=== 3. jomo 多水平填补的实跑细节（单个数据集） ===
同一生成机制，取一个数据集，K = 20，展示 jomo1rancon 的输出结构。

jomo 返回数据框：行数 = 8400 ，Imputation 取值： 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 
其中 Imputation = 0 是原始数据（含缺失），1–20 是 20 份填补数据。
第 1 份填补中前 5 个缺失 X 的填补值：
  -0.563   0.226   -0.762   -1.842   -0.347 

MLMI-Hom：alpha1 = 4.515 (0.141)
层内 MI-S：alpha1 = 4.275 (0.162)

读法：jomo1rancon 对应 MLMI-Hom（各层共同的第一水平协方差矩阵）；
本机 jomo 的 meth = "random"（MLMI-Het）接口在 R 4.6.0 下崩溃，
因此本讲没有实跑 MLMI-Het，只在正文中给出其模型 (12.14)。
实务上若 MLMI-Het 可用，按原书表 12.1 它通常比 MLMI-Hom 更稳。
```

### 结果解读

**第 1 部分（加权 vs 不加权）**：

- 加权目标 2.220，不加权平均 2.500。本次实现的估计 2.114 与 2.341，两个 95% CI 都覆盖各自的目标。
- 这不是「谁更准」的问题：加权估计回答总体参数，不加权估计回答样本混合分布的参数。**估计目标先于估计方法**。
- 若研究目标确实是总体参数，用不加权估计的长期偏倚约 $2.5-2.22=0.28$——相当于真实效应的 12.6%。

**第 2 部分（六种方法）**：

- 完整记录与 MI-noW 的偏倚约 0.26–0.27，覆盖率 0.57–0.58。完整记录的问题在抽样端（高权重层缺失更多，剩下的样本系统性偏向低权重层）；MI-noW 的问题在填补端（不含权重的填补模型把高权重层的缺失值按低权重层的分布填补）。
- MI-W 的偏倚 0.259，与 MI-noW 几乎相同：因为本例中 $X\mid Y$ 与权重的关系是非线性的（层斜率随层号线性变化），单一的线性权重项不足以捕捉。
- MI-xW 加入加权交互后偏倚降到 0.220，略好但仍不够；这说明「权重 × 已观测变量」的交互在层数多、层间差异大时需要更灵活的形式。
- MI-S 偏倚 −0.046，是唯一接近无偏的方法；覆盖率 0.880，主要问题是 MI SE（0.165）高于经验 SE（0.203 的经验值对比 0.165 的 MI 值——这里是 MI SE 低于经验 SE，导致覆盖不足）。层内 40 人、最高 36% 缺失，填补模型不稳。
- MLMI-Hom 偏倚 0.239、覆盖率 0.615：共同的协方差矩阵强迫各层有相同的 $Y$-$X$ 关系，而真实斜率从 1 到 10 变化。这是**结构性误设**，不是随机误差。
- 结论与原书一致：**层间关系不同时，必须用 MLMI-Het 或 MLMI-SMC**；MLMI-Hom 只在层间关系相似时可用。

**第 3 部分（jomo 实跑）**：

- `jomo1rancon` 返回长格式数据框：原始数据（`Imputation = 0`）+ 每份填补（`1..K`），行数为 $n(K+1)$。本讲 8400 行 = 400 × 21。
- 单数据集上 MLMI-Hom 给出 4.515（SE 0.141），MI-S 给出 4.275（SE 0.162）；真值 4.000。单次实现会有抽样波动，不能据此判断方法优劣——要看 200 次重复的汇总。
- `meth = "random"`（MLMI-Het）在本机 jomo 2.7.6 + R 4.6.0 下触发段错误（segfault）。这是环境问题，不是模型问题；正文仍按原书介绍 (12.14)，并注明本讲未实跑。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 12.1　线性估计量的 (12.2) 形式（原书练习 1）</div>
<p>对 $(n\times1)$ 向量 $\mathbf Y$ 关于 $(n\times p)$ 矩阵 $\mathbf X$ 的线性回归，证明最小二乘估计可写成 $\hat{\boldsymbol\beta}=(\sum_i\mathbf x_i^T\mathbf x_i)^{-1}\sum_i(\mathbf x_i^Ty_i)$。再设 $\mathbf Y$ 有缺失，分为 $\mathbf Y_O,\mathbf Y_M$，证明 $\hat{\boldsymbol\beta}$ 及其任意线性变换都可写成 (12.2) 的形式。</p>
<details><summary>展开答案</summary>
<div><p>第一问：$\hat{\boldsymbol\beta}=(\mathbf X^T\mathbf X)^{-1}\mathbf X^T\mathbf Y=(\sum_i\mathbf x_i^T\mathbf x_i)^{-1}\sum_i\mathbf x_i^Ty_i$，直接展开矩阵乘法即得。</p>
<p>第二问：把 $\hat{\boldsymbol\beta}$ 写成 $\mathbf c^T\hat{\boldsymbol\beta}$，则 $\mathbf c^T\hat{\boldsymbol\beta}=\mathbf c^T(\mathbf X^T\mathbf X)^{-1}\mathbf X^T\mathbf Y$。令 $\mathbf a^T=\mathbf c^T(\mathbf X^T\mathbf X)^{-1}\mathbf X^T$，按观测/缺失分块：$\mathbf a_O^T=\mathbf c^T(\mathbf X^T\mathbf X)^{-1}\mathbf X_O^T$，$\mathbf a_M^T=\mathbf c^T(\mathbf X^T\mathbf X)^{-1}\mathbf X_M^T$。于是 $\mathbf c^T\hat{\boldsymbol\beta}=\mathbf a_O^T\mathbf Y_O+\mathbf a_M^T\mathbf Y_M$，即 (12.2)。注意 $\mathbf a$ 依赖 $\mathbf X$（完全观测）与 $\mathbf c$，不含缺失值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.2　四层模拟（原书练习 2）</div>
<p>按原书设定生成 160 个观测：4 层、每层 40 人；$X\sim N(0,2)$；$Y=jX+e$，$e\sim N(0,1)$；权重 (2, 1.6, 1.3, 1)。(a) 计算加权实质模型 (12.25) 的期望系数；(b) 对 X 的 25% MCAR 缺失，比较 CR、MI-noW、分层 MI、MI-W、多水平 MI；(c) 改用 MAR 缺失机制重复，讨论。</p>
<details><summary>展开答案</summary>
<div><p>(a) 加权斜率的期望是 $\sum_j w_j\beta_j/\sum_j w_j$。按本讲设定 $\beta_j=j$，权重 (2,1.6,1.3,1)，加权平均 $=(2\cdot1+1.6\cdot2+1.3\cdot3+1\cdot4)/5.9=2.220$；不加权平均为 2.5。加权截距为 0（各层截距都是 0）。</p>
<p>(b) 本讲 R 复算第 1 节给出：不加权 2.341 (0.101)，加权 2.114 (0.096)，两个 CI 都覆盖各自目标。MCAR 缺失下，CR 无偏但低效；MI-noW 在层间斜率不同且权重与层相关时会有偏；分层 MI 无偏；MI-W 部分纠正；多水平 MI 接近分层但可借力。</p>
<p>(c) MAR 机制若使高层缺失更多，CR 会有偏（本讲第 2 节的 10 层设计给出 0.271 的偏倚）。MI-noW 的偏倚来自填补模型不含权重；分层 MI 仍无偏但效率受层内样本限制。结论：缺失机制与权重的交互决定了「合并填补」是否可用。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.3　自效率与加权</div>
<p>用 (12.3)–(12.4) 说明：为什么加权进入 $\hat\theta_C$ 后，自效率可能失效？举一个直观的例子。</p>
<details><summary>展开答案</summary>
<div><p>(12.4) 要求 $\mathrm{Var}(\hat\theta_{MI,\infty})=\mathrm{Var}(\hat\theta_C)+\mathrm{Var}(\hat\theta_{MI,\infty}-\hat\theta_C)$，即两项协方差为零。加权后，$\hat\theta_C$ 的误差方向与「哪些单位被观测」相关；而填补值 $\hat\theta_{MI,\infty}-\hat\theta_C$ 也依赖同样的观测集合。若高权重单位更可能缺失，$\hat\theta_C$ 的误差（偏向观测到的低权重单位）与填补造成的移动（把缺失的高权重单位拉回）方向相反、大小相关，协方差不为零。</p>
<p>直观例子：两层，低权重层 $w=1$、均值 0，高权重层 $w=4$、均值 2；高层缺失 50%。$\hat\theta_C$ 偏向低层（低估），填补把高层拉回（上调）——两者的误差负相关。Rubin 方差把填补移动全部当作「额外不确定性」，但这个移动其实在纠正 $\hat\theta_C$ 的已知偏差，不是纯粹的噪声。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.4　(12.10) 的推导与局限</div>
<p>证明 (12.10)：若 $\mathbf w_O=\mathbf X_O\mathbf d$、$\mathbf w_M=\mathbf X_M\mathbf d$，则 (12.9) 的偏倚为 0。再说明为什么这个结论对「有协变量/域的均值估计」不够。</p>
<details><summary>展开答案</summary>
<div><p>代入 (12.9)：第一项 $\mathbf w_M^T\mathbf w_M=\mathbf d^T\mathbf X_M^T\mathbf X_M\mathbf d$；第二项的迹为 $\mathrm{tr}\{\mathbf d^T\mathbf X_O^T\mathbf X_O(\mathbf X_O^T\mathbf X_O)^{-1}\mathbf X_M^T\mathbf X_M\mathbf d\}=\mathbf d^T\mathbf X_M^T\mathbf X_M\mathbf d$。两者相减为 0。</p>
<p>局限：这个条件只保证**均值**（或单个线性组合）的方差偏倚消失。若有协变量或域示性变量，$\hat\theta$ 是多个参数的函数，每个参数的偏倚可不同；域内权重结构不同，单一 $\mathbf d$ 无法同时满足所有域。因此需要把协变量与域示性变量及其与权重的交互都放进填补模型。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.5　四个相合性条件</div>
<p>逐条解释 Seaman 等 (2012a) 的四个条件，并指出每个条件在什么情况下最容易失败。</p>
<details><summary>展开答案</summary>
<div><p>1. 设计权重正确：权重来自抽样设计或正确的权重模型。失败情形：权重模型误设、权重未更新（如无应答权重的非应答模型遗漏关键变量）。</p>
<p>2. 给定权重变量，入选概率不依赖 $\mathbf Y_i$：设计权重下自动成立；估计权重下要求权重模型的条件独立成立。失败情形：抽样与结局直接相关（如按病情严重程度抽样）而权重未捕捉。</p>
<p>3. 样本内给定权重与观测数据 MAR：失败情形：缺失依赖未观测的 $Y$ 本身（MNAR），且权重不携带该信息。</p>
<p>4. 填补模型含权重且正确设定：最常失败。仅把权重作线性项，在权重与变量关系非线性、或层间关系不同时不充分。</p>
<p>结论：条件 2、3 是设计/机制假定，无法用数据检验；条件 1、4 是建模假定，可以用诊断（如权重分布、填补模型残差）部分检查。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.6　为什么 (12.13) 要含 $\mathbf W\mathbf Z$</div>
<p>用 (12.9) 的结构解释：省略 $\mathbf W\mathbf Z$ 时，MI 方差为什么会偏大？</p>
<details><summary>展开答案</summary>
<div><p>(12.9) 的偏倚来自 $\mathbf a_M^T(\mathbf a_M-\mathbf H\mathbf a_O)$ 不为零。$\mathbf H$ 是填补值的线性预测矩阵；若填补模型只含 $\mathbf X,\mathbf Z$，$\mathbf H$ 无法表达「权重与辅助变量 $\mathbf Z$ 的交互」，于是 $\mathbf H\mathbf a_O$ 与 $\mathbf a_M$ 的差在加权方向上残留。这个残差被 Rubin 规则当成填补间方差，导致 MI 方差系统性偏大。</p>
<p>(12.13) 用 $\mathbf X_{\text{ext}}=(\mathbf X,\mathbf W\mathbf X,\mathbf Z,\mathbf W\mathbf Z)$ 让 $\mathbf H$ 覆盖所有一阶交互，从而在 $\mathbf a$ 的加权组合上精确匹配。实践含义：只把权重加进预测子（$\mathbf W\mathbf X$）不够，辅助变量与权重的交互（$\mathbf W\mathbf Z$）也要进模型。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.7　表 12.1 的读数</div>
<p>在表 12.1 中，MI-noW 的 $\alpha_0$ MI SE（0.272）大于完整记录的 MI SE（0.199）。解释为什么「错误的填补模型」会让方差估计更糟，而不只是点估计。</p>
<details><summary>展开答案</summary>
<div><p>MI-noW 的填补模型不含权重，把高权重层的缺失值按低权重层的分布填补，产生系统性错位。这个错位在每份填补数据中方向一致，但幅度随填补抽样变化——于是它被 Rubin 规则计入填补间方差 $\hat B$。$\hat B$ 本应只反映「给定观测数据后参数的不确定性」，现在混入了「填补模型的系统偏差」，方差被夸大。</p>
<p>完整记录的方差虽然也低估（因为它没有计入缺失信息），但至少只反映观测数据的抽样变异。因此 MI-noW 的方差可以比 CR 更糟。**填补模型的错误会同时污染点估计与方差估计**，这是本章最重要的实践教训之一。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.8　MLMI-Hom 与 MLMI-Het 的选择</div>
<p>表 12.1 中 MLMI-Hom 在 $\alpha_1,\alpha_2$ 上很差，而 MLMI-Het 很好。用模型结构解释这个差异，并说明什么情况下 MLMI-Hom 够用。</p>
<details><summary>展开答案</summary>
<div><p>MLMI-Hom 假定第一水平协方差矩阵 $\boldsymbol\Omega$ 在各层相同，等价于假定 $y,x_1,x_2$ 的线性关系（包括回归斜率）不随层变化。数据生成 (12.15) 中 $\beta_{1,j}=0.2\beta_{0,j}$、$\beta_{2,j}=0.5\beta_{0,j}$，斜率随层号线性变化（从 0.2 到 2.0、从 0.5 到 5.0），所以共同协方差是结构性误设。</p>
<p>MLMI-Het 让 $\boldsymbol\Omega_j$ 随层随机变化，允许斜率随层不同，因此能匹配数据。MLMI-SMC 则在实质模型层面允许斜率随机（随机斜率），也匹配。</p>
<p>MLMI-Hom 够用的情形：层间关系确实相似（例如权重只影响水平、不影响斜率），或层数少、每层样本大且斜率差异在抽样误差内。诊断方法：先做分层探索性分析，看各层斜率是否可比。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.9　域估计的分裂结论</div>
<p>解释为什么「域内点估计可以无偏，但方差通常偏大」。若你是公开数据的填补者，应该怎么做？</p>
<details><summary>展开答案</summary>
<div><p>点估计：若填补模型正确，$f(X\mid\text{观测})$ 在域内与域外都正确；把域内记录挑出来分析，条件分布不变，所以域内估计无偏。</p>
<p>方差：Rubin 方差依赖「填补模型捕捉了分析所用的结构」。域示性变量及其与权重的交互不在填补模型中时，域内的权重结构没有被表达，$\hat B$ 把「域内权重错配」当成缺失信息，方差偏大。</p>
<p>填补者的做法：公布填补模型，并在模型中包含常用域变量及其与权重的交互；若无法包含所有域，至少公布模型，让分析师判断。分析师若拿到的是未含域变量的公开填补数据，应使用 MI 区间但注明可能过度覆盖——由 congeniality 的讨论，这仍优于完整记录。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.10　两阶段分析的取舍</div>
<p>某调查有 30% 单元无反应、10% 条目无反应。比较「两阶段（加权 + 填补）」与「一体化 MI（同时处理两类缺失）」的优缺点，并说明何时两阶段是更好的选择。</p>
<details><summary>展开答案</summary>
<div><p>两阶段：先用（估计的）无反应权重处理单元无反应，再对条目无反应做考虑权重的 MI。优点：加权模型与填补模型都更简单、更可能正确设定；第一阶段可用标准调查软件。缺点：两阶段都只用一种工具，效率可能低于一体化 MI；若单元无反应的权重模型与条目缺失机制相关，两阶段的分离假定可能不成立。</p>
<p>一体化 MI：把单元无反应也视为缺失，用同一个 MI 模型处理。优点：理论上更有效，避免两阶段假定不一致。缺点：模型复杂、需要指定单元层面的完整数据分布、软件支持有限。</p>
<p>两阶段更好的情形：单元无反应的机制清楚、权重可靠，而条目缺失相对简单；或数据提供方已经给出权重，分析师无法重构单元层面的模型。此时两阶段是务实的选择，并可用「两阶段 vs 一体化」的点估计差异作为稳健性诊断。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 设计权重 | design weight | 由抽样方案导出的权重 |
| 估计权重 | estimated weight | 由权重模型估计的权重（如无反应权重） |
| 逆概率加权 | inverse probability weighting (IPW) | 权重 = 1/入选概率 |
| 自效率 | self-efficiency | Meng (1994)；Rubin 方差无偏的条件 |
| 相容性 | congeniality | 填补模型与实质模型假定一致 |
| 线性估计量 | linear estimator | (12.2) 的形式 |
| 加权最小二乘 | weighted least squares | (12.8) |
| 三明治方差 | sandwich variance | (12.12) |
| 扩展协变量矩阵 | extended covariate matrix | $\mathbf X_{\text{ext}}=(\mathbf X,\mathbf W\mathbf X,\mathbf Z,\mathbf W\mathbf Z)$ |
| 分层填补 | imputation by stratum | 12.1 与 (12.21) |
| 多水平填补 | multilevel MI | 12.4 |
| 随机截距 | random intercept | 各层水平差异 |
| 随机协方差 | random covariance | $\boldsymbol\Omega_j$ 随层变化 |
| 逆 Wishart 分布 | inverse-Wishart distribution | 协方差矩阵的共轭先验 |
| 收缩 | shrinkage | 小层向总体均值靠拢 |
| 域 | domain | 数据的子集 |
| 域估计 | domain estimation | 12.5.1 |
| 单元无反应 | unit non-response | 整个单位无数据 |
| 条目无反应 | item non-response | 部分变量缺失 |
| 两阶段分析 | two-stage analysis | 加权 + 填补 |
| 事后分层 | post-stratification | 按已知总体分布调整权重 |
| 校准 | calibration | 使加权样本匹配已知总量 |
| 完全记录分析 | complete records analysis | 只分析完整单位 |
| 边际模型 | marginal model | 12.4.1 的加权实质模型 |
| 实质模型相容 | substantive model compatible | SMC-MI |
| 蒙特卡洛误差 | Monte Carlo error | 有限 $K$ 的填补噪声 |

---

## 易错点

1. **以为「加权」只是提高精度**。加权改变的是**估计目标**（总体参数 vs 样本参数），不只是效率。本讲第 1 节：2.114 vs 2.341 回答的是不同问题。
2. **填补模型不含权重**。这是本章的核心错误。表 12.1 中 MI-noW 的覆盖率在 $\alpha_0$ 上是 0.000；本讲模拟中覆盖率 0.58。
3. **只把权重作为线性项就以为够了**。若权重与变量的关系非线性、或层间关系不同，单一线性项不足。本讲模拟中 MI-W 与 MI-noW 的偏倚几乎相同（0.259 vs 0.260）。
4. **用 MLMI-Hom 处理层间斜率不同的数据**。共同协方差矩阵是结构性误设；本讲模拟中偏倚 0.239、覆盖率 0.615。层间关系不同时应用 MLMI-Het 或 MLMI-SMC。
5. **以为分层填补总是最好的**。分层填补理论上正确，但层内样本小、缺失多时效率低；本讲模拟中 MI-S 的 MI SE 低于经验 SE，覆盖率 0.88 仍不足。
6. **忘记 (12.13) 要含 $\mathbf W\mathbf Z$**。只加 $\mathbf W\mathbf X$ 不够，辅助变量与权重的交互也要进模型，否则方差偏大。
7. **在域估计中忽略域示性变量**。点估计可以无偏，但方差通常偏大；若填补者与分析者分离，问题更严重。
8. **把估计权重当已知权重**。严格来说，估计权重的不确定性要进入三明治方差（Robins 等，1994），否则方差上偏。
9. **以为 $K=\infty$ 的条件意味着需要很多填补**。原书明确说实践中并不比其他情形需要更多 $K$；形式条件是渐近论证的需要。
10. **在权重与缺失机制相关时仍假定 MAR**。条件 3 要求「给定权重与观测数据后 MAR」；若权重不携带缺失信息，MAR 可能不成立。
11. **用两阶段分析替代一体化 MI 却不做诊断**。两阶段的点估计差异是重要的稳健性信号，应报告并解释。
12. **忽略权重本身缺失的问题**。若权重由部分观测的变量导出，权重可能缺失；12.5.3 的 SMC-MI 思路是潜在方案，但尚无文献实践。
13. **以为「纳入全部交互」总是更好**。纳入全部交互会损失效率或引发拟合问题；原书建议至少纳入权重与完全观测变量的交互，必要时再用第 6 章的方法。
14. **把本章的结论套到非调查数据**。权重也出现在因果推断（IPTW）、病例对照等场景；本章的推导基于「线性估计量 + 调查权重」，其他场景需要单独论证。

---

## 原书问题记录

1. **译本缺 (12.1)–(12.24) 的独立公式块**。`chapter23.html` 的「已译 197/197」只统计已有块；若干 display 公式在译本中以行内或缺失形式出现。本讲按 PDF（印刷第 313–330 页）补全了主要公式的编号与内容。
2. **(12.14) 的排版跨页断行**。PDF 第 321 页的矩阵与分布符号跨行排列，`W−1` 的负号与上标容易误读；本讲重排为单行公式，内容未改动。
3. **12.4.1 节末的「(12.14) 与 (12.22)」对应关系在正文中有一处不一致**。12.4.2 节说「最好的结果是 MLMI-Het 或 MLMI-SMC——即 (12.14) 与 (12.22)」，但 (12.22) 是 MLMI-Hom 的公式，MLMI-SMC 是 (12.23)。这是原书的笔误，应为「(12.14) 与 (12.23)」。
4. **表 12.1 的「Mean」列实际是各方法 1000 次重复的估计均值**，不是偏倚；正文用「bias」描述，但表中没有单独的偏倚列。读者需自行用均值减真值。本讲在转录时保留了原表结构，并在读数中计算偏倚。
5. **表 12.2 没有给出 MLMI-Hom 与 MI-noW 之外的对照**。原书正文说比较了五种方法，但表中只有 CR、MI-noW、MI-xW、MI-S、MLMI-Het 五行，与正文的「(i)–(iv) + 多水平」不完全对应。转录时按表为准。
6. **12.1 节的「$N$ 个簇」与 12.4 节的「$J$ 个层」是两套记号**。前者用 $j=1,\dots,N$，后者用 $j=1,\dots,J$；$N$ 在 12.1 指簇数，在 12.2 指样本量（$n_O,n_M$ 的上层）。读者容易混淆。
7. **原书练习 2 的数据文件 `svyweight.dta` 是 Stata 格式**，R 用户需要 `foreign::read.dta` 或 `haven::read_dta`；原书没有给出 R 的读取说明。
8. **本章没有图**。全章只有表 12.1 与 12.2；本讲的三张图均为自绘：图 12.1 标「教学构造」，图 12.2 标「教学构造」，图 12.3 标「原书第 12.4 节模型 (12.14) 的直观重新绘制，数值为教学构造」。
9. **12.4.1 节说「(12.22) 在 logistic 实质模型下略优于 (12.14)」，但正文只给出结论，没有给出模拟细节**；读者需回查 Quartagno 等 (2020)。
10. **「MI-XW*」在讨论中的星号未解释**。12.6 节说「建议采用 $\mathrm{MI}-\mathrm{XW}^{*}$ 方法」，星号可能指「使用 SMC-MI 的版本」，但正文没有定义。本讲按上下文解释为 MI-xW 的 SMC 版本。

---

## 复习清单

- [ ] 我能解释加权估计与不加权估计回答的是**不同参数**，而不只是精度不同。
- [ ] 我能说明分层内 MI（12.1）在什么条件下有效，以及它的两个限制。
- [ ] 我能写出 Kim 等的线性估计量 (12.2)，并说明 $\mathbf a$ 里包含什么。
- [ ] 我能复述 (12.3) 的三项分解与「三项不相关」的条件。
- [ ] 我能说明自效率 (12.4) 在加权设定下为什么可能失效。
- [ ] 我能写出偏倚公式 (12.6) 与 (12.9)，并解释各符号。
- [ ] 我能证明 (12.10)：权重落在设计矩阵张成空间内 ⇒ 方差偏倚为 0。
- [ ] 我能复述 Seaman 等的四个相合性条件，并各举一个失败情形。
- [ ] 我能说明为什么 (12.13) 要含 $\mathbf W\mathbf X$ 与 $\mathbf W\mathbf Z$。
- [ ] 我能解释「省略 $\mathbf W\mathbf Z$ ⇒ MI 方差偏大」的机制。
- [ ] 我能说明估计权重时为什么要用考虑权重不确定性的三明治方差。
- [ ] 我能写出多水平模型 (12.14) 的三个成分：随机截距、层间随机协方差、逆 Wishart 先验。
- [ ] 我能解释 (12.14) 如何近似满足 Rubin 方差准则。
- [ ] 我能说明 MLMI-Hom 与 MLMI-Het 的结构差异，以及各自的适用场景。
- [ ] 我能读懂表 12.1 的八种方法比较，指出哪几种在哪些参数上失败。
- [ ] 我能解释为什么 MI-noW 的方差可以比完整记录更糟。
- [ ] 我能复述千年队列研究的主要读数，以及作者「不要过度解读 SE」的提醒。
- [ ] 我能说明域估计的「点估计无偏、方差偏大」分裂结论。
- [ ] 我能描述两阶段分析的逻辑（单元无反应加权 + 条目无反应填补）与用途。
- [ ] 我能说明权重缺失时的潜在处理（SMC-MI 权重 + 分层）。
- [ ] 我能解释为什么 Kim 等的「MI 不建议用于公开数据」结论被作者认为过于消极。
- [ ] 我能为一个加权调查数据写出 8 步 MI 分析计划。
- [ ] 我能说明本讲模拟中 MI-S 覆盖率 0.88 的原因（层内样本小、缺失多）。
- [ ] 我能解释 MLMI-Hom 在层间斜率不同时为什么失败（共同协方差的结构性误设）。
- [ ] 我能列出至少三个本章未覆盖、需要读者自行查阅文献的主题（logistic 实质模型、多阶段抽样、权重不确定性）。

> **下一讲**：[第 13 章　因果推断的多重填补](13-causal-inference.html) —— 当目标是因果效应而非关联时，MI 要填补的是「反事实」，而不是「缺失值」；把潜在结果、倾向得分与双重稳健估计放进同一套框架。
