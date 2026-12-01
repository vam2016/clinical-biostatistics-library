# 第 7 章　参数模型的检验

## 学习目标

读完这一讲，你应该能够：

1. 说清参数模型检验与 Cox 模型检验的**共同点与不同点**：残差的形式几乎一样，但参数模型的基线是光滑函数而不是阶梯，所以残差图更可信；
2. 写出四种残差的定义——标准化残差 (7.1)、Cox–Snell 残差 (7.2)、鞅残差 (7.4)、偏差残差 (7.5)——并说明它们之间的换算关系；
3. 推导得分残差的一般形式 (7.6)，并写出 Weibull、对数逻辑、对数正态三种分布下的具体表达式；
4. 解释为什么 **Weibull 模型的鞅残差之和恒为零**，并说清这不是"数据好"的证据，而是模型结构决定的；
5. 读懂 Cox–Snell 累积风险图：什么形状说明模型合适，什么形状说明风险被低估或高估；
6. 说出参数模型的 Cox–Snell 图为什么比 Cox 模型的更可信（估计的参数更少）；
7. 用风险评分把个体分成低/中/高三组，比较各组的**平均拟合生存函数**与 Kaplan–Meier 估计（7.3 节）；
8. 写出 delta-beta (7.9)、似然位移、$F_i$ (7.10)、$C_i$ (7.11) 四个影响度量，并说清它们各自回答什么问题；
9. 解释为什么 delta-beta 大不等于"这个观测是错的"——它只说明"删掉它估计会变"；
10. 用 7.5 节的方法检验 Weibull 模型的形状参数在各组间是否相同，并说清自由度为什么是 $g-1$；
11. 看懂原书表 7.1、7.2 与图 7.1–7.10，并知道哪些数字我们独立复现了、哪些没有；
12. 识别本章的几个陷阱：把秩次当患者编号、把"残差和为 0"当成拟合好、把影响大当成数据错、把 Cox–Snell 图当成万能检验。

## 先修检查

- 第 1 讲：$S(t)$、$h(t)$、$H(t)=-\log S(t)$、删失指示 $\delta_i$、独立删失；
- 第 3 讲：Cox 模型的残差（标准化、Cox–Snell、鞅、偏差、得分）、$-\log\hat S(r_C)$ 图、delta-beta 与似然位移；
- 第 5 讲：加速失效时间模型 $\log T=\mu+\boldsymbol\alpha'\boldsymbol x+\sigma\epsilon$、Weibull/对数逻辑/对数正态的 $S_\epsilon(\epsilon)$、`survreg` 的参数化；
- 第 6 章：灵活参数模型（本章的检验方法同样适用于它们，只是残差表达式换成对应分布）；
- 微积分：对数似然求导、链式法则；
- 线性代数：方差–协方差矩阵、二次型 $\boldsymbol u'\boldsymbol V\boldsymbol u$。

> **一句话路线图**：7.1 定义四种残差与得分残差；7.2 给出三种分布下的具体表达式；7.2.4 讲怎么用这些残差作图；7.3 换一个角度——直接比较拟合与观测的生存函数；7.4 找影响点；7.5 专门检验 Weibull 的比例风险假定。

> **本章的贯穿例子**：卵巢癌数据（表 5.6，$n=26$，12 个事件），Weibull 模型含 Age 与 Treat。这个模型我们在第 5 讲已经拟合过，本章反复用它，是因为原书的表 7.1、7.2 和图 7.1–7.10 **全部**基于它——可以逐项核对。

---

## 7.1 参数模型的残差

### 7.1.1 为什么参数模型也需要残差

第 4 章讲 Cox 模型的检验时，核心工具是残差。参数模型完全一样：模型拟合完了，你要回答"它对不对"，而不是"它收敛了没有"。收敛只说明优化器找到了一个局部极大值，不说明模型与数据相符。

Collett 在章首把这件事说得很直白：

> **作者的观点**：诊断程序在参数建模中与在 Cox 回归中**同样重要**。基于残差的方法尤其相关，因为其中一些残差直接来自第 4 章为 Cox 模型发展的那些。

参数模型与 Cox 模型的残差有一处关键差别，值得先点明：

| | Cox 模型 | 参数模型 |
|---|---|---|
| 基线风险 | 非参数（Breslow 阶梯） | 参数（Weibull 等，2 个参数） |
| 残差里"估计了什么" | 每个事件时间一个跳跃 | 只有 $\mu,\sigma$ 与 $\alpha_j$ |
| Cox–Snell 图的可信度 | 受非参数基线影响，容易失真 | 参数少，更接近单位指数 |
| 生存函数 | 事件之间恒定、无法外推 | 光滑、任意时刻可算、可外推 |

最后一行正是第 6 章反复讲的：参数模型用"假定"换来了"光滑"。代价是假定可能错——所以检验更重要。

### 7.1.2 模型与记号

设第 $i$ 个个体的生存时间 $T_i$，协变量 $x_{1i},\ldots,x_{pi}$。加速失效时间（AFT）模型：

$$
\log T_i=\mu+\alpha_1x_{1i}+\alpha_2x_{2i}+\cdots+\alpha_px_{pi}+\sigma\epsilon_i
$$

其中 $\epsilon_i$ 的分布由所选的 $T_i$ 分布决定（Weibull → Gumbel，对数逻辑 → 逻辑，对数正态 → 正态），$\mu,\sigma,\alpha_j$ 未知。

**一个必须一开始就记住的事实**：若第 $i$ 个观测是删失的，它的残差**也是删失的**。你只知道"真实残差比算出来的这个大（或小）"，不知道具体值。这使残差的解释比线性回归复杂得多——第 4 章已经踩过这个坑，这里同样。

### 7.1.3 标准化残差 (7.1)

最自然的形式是"观测减拟合"，再除以尺度：

$$
r_{Si}=\frac{\log t_i-\hat\mu-\hat\alpha_1x_{1i}-\cdots-\hat\alpha_px_{pi}}{\hat\sigma} \tag{7.1}
$$

它长得就像线性回归的标准化残差。**如果模型正确**，$r_{Si}$ 应当表现得像 $\epsilon_i$ 的一个（可能含删失的）样本：

- Weibull → Gumbel 分布；
- 对数逻辑 → 逻辑分布；
- 对数正态 → 标准正态。

这就是全部诊断逻辑的起点：**把 $r_{Si}$ 的分布与 $\epsilon_i$ 的理论分布比**。

由第 4 章 4.1.1 节的一般结论，$-\log S_{\epsilon_i}(\epsilon)$ 服从单位指数分布。于是

$$
-\log S_{\epsilon_i}(r_{Si})
$$

也近似服从单位指数分布——这正是下一小节 Cox–Snell 残差的定义。

> **教学补充**：注意这里的逻辑顺序。不是"先定义 Cox–Snell 残差，再发现它服从指数分布"，而是"标准化残差应当服从 $\epsilon$ 的分布 → 对它做概率积分变换 → 得到单位指数"。Cox–Snell 残差本质上是**标准化残差经过概率积分变换**的结果。理解这一点，后面三种分布的具体表达式就都是机械推导，不用背。

### 7.1.4 Cox–Snell 残差 (7.2)

$$
r_{Ci}=\hat H_i(t_i)=-\log\hat S_i(t_i) \tag{7.2}
$$

其中 $\hat H_i(t_i)$ 是估计的累积风险，$\hat S_i(t_i)$ 是估计的生存函数，都在 $t_i$ 处取值。

拟合 AFT 模型时，第 $i$ 个个体的估计生存函数为（第 5 章式 5.65）：

$$
\hat S_i(t)=S_{\epsilon_i}\!\left(\frac{\log t-\hat\mu-\hat\alpha_1x_{1i}-\cdots-\hat\alpha_px_{pi}}{\hat\sigma}\right) \tag{7.3}
$$

把 (7.3) 代进 (7.2)：

$$
r_{Ci}=-\log S_{\epsilon_i}(r_{Si})
$$

**这一行是全章最重要的恒等式**。它说明：Cox–Snell 残差只是标准化残差的函数，两者携带的信息完全相同。所以"检验 $r_{Si}$ 是否服从某个分布"与"检验 $r_{Ci}$ 是否服从单位指数"是**同一件事**，只是后者作图更方便（单位指数有固定的参照线 $y=x$）。

删失观测的 $r_{Ci}$ 也是删失的——这是 Cox–Snell 图必须用 Kaplan–Meier 而不是简单经验分布函数的原因。

### 7.1.5 鞅残差 (7.4)

$$
r_{Mi}=\delta_i-r_{Ci} \tag{7.4}
$$

直觉：$\delta_i$ 是区间 $(0,t_i)$ 内**实际**观察到的死亡数（0 或 1），$r_{Ci}=\hat H_i(t_i)$ 是模型**预测**的死亡数（累积风险就是期望事件数）。两者之差就是"模型没解释掉的那部分"。

- $r_{Mi}$ 接近 0：模型对该观测拟合得好；
- $r_{Mi}$ 接近 1：模型严重低估了该个体的风险（事件发生得比模型预期的早）；
- $r_{Mi}$ 很负：模型高估了风险（个体活得比预期久）。

**关键性质**：对参数 AFT 模型，$\sum_i r_{Mi}=0$。证明见 7.2.1 节——它来自得分残差之和为零，不是数据性质。

> **作者的观点（措辞上的诚实）**：严格说来，把这些量叫"鞅残差"已不恰当，因为推导所依据的鞅方法不能推广到 AFT 模型。但为了语义方便，Collett 仍沿用这个名称。读文献时要知道：参数模型里的"martingale residual"是**类比命名**，不是真正的鞅。

### 7.1.6 偏差残差 (7.5)

鞅残差关于零**不对称**（取值范围大致是 $(-\infty,1]$），作图时不好判断"多大算大"。偏差残差把它对称化：

$$
r_{Di}=\operatorname{sgn}(r_{Mi})\left[-2\left\{r_{Mi}+\delta_i\log(\delta_i-r_{Mi})\right\}\right]^{1/2} \tag{7.5}
$$

对事件观测（$\delta_i=1$）：$r_{Di}=\operatorname{sgn}(r_{Mi})\sqrt{-2\{r_{Mi}+\log(1-r_{Mi})\}}$，恒为负（因为 $r_{Mi}<1$）。
对删失观测（$\delta_i=0$）：$r_{Di}=\operatorname{sgn}(r_{Mi})\sqrt{-2r_{Mi}}$。

**符号约定陷阱**：式 (7.5) 给出的 $r_{Di}$ 通常与标准化残差 $r_{Si}$ **符号相反**。原因：AFT 模型建立在 $\log T$ 上，而不是风险上。所以有些软件把 AFT 的偏差残差定义为 $-r_{Di}$。R 的 `survreg` 用的是哪一种，要查文档、不要猜——我们下面的复算用的是式 (7.5) 的原始定义。

还有一点：式 (7.5) 的 $r_{Di}$ **不是**拟合模型偏差的分解项（不像广义线性模型那样）。名字是借来的。

### 7.1.7 得分残差 (7.6)

得分残差是**对数似然关于每个参数的导数中，每个观测贡献的那一项**，在极大似然估计处取值。

n 个观测的对数似然（第 5 章式 5.74）：

$$
\log L(\boldsymbol\alpha,\mu,\sigma)=\sum_{i=1}^{n}\left\{-\delta_i\log(\sigma t_i)+\delta_i\log f_{\epsilon_i}(z_i)+(1-\delta_i)\log S_{\epsilon_i}(z_i)\right\}
$$

其中 $z_i=(\log t_i-\mu-\boldsymbol\alpha'\boldsymbol x_i)/\sigma$。

对 $\mu,\sigma,\alpha_j$ 求导：

$$
\frac{\partial\log L}{\partial\mu}=\sigma^{-1}\sum_i g(z_i),\qquad
\frac{\partial\log L}{\partial\sigma}=\sigma^{-1}\sum_i\{z_ig(z_i)-\delta_i\},\qquad
\frac{\partial\log L}{\partial\alpha_j}=\sigma^{-1}\sum_i x_{ji}g(z_i)
$$

其中

$$
g(z_i)=(1-\delta_i)\frac{f_{\epsilon_i}(z_i)}{S_{\epsilon_i}(z_i)}-\delta_i\frac{f'_{\epsilon_i}(z_i)}{f_{\epsilon_i}(z_i)} \tag{7.6}
$$

于是三个得分残差分别是：

$$
\hat\sigma^{-1}g(r_{Si}),\qquad
\hat\sigma^{-1}\{r_{Si}g(r_{Si})-\delta_i\},\qquad
r_{Uji}=\hat\sigma^{-1}x_{ji}g(r_{Si})
$$

**最重要的性质**：得分残差之和等于对数似然在极大值处的导数，而极大值处导数为零，所以

$$
\sum_i r_{Uji}=0\quad\text{对每个 }j
$$

这条性质在 7.2.1 节会直接推出"鞅残差之和为零"。

---

## 7.2 三种分布下的具体残差

### 7.2.1 Weibull 分布

Weibull 的 PH 形式：

$$
h_i(t)=\exp(\beta_1x_{1i}+\cdots+\beta_px_{pi})h_0(t),\qquad h_0(t)=\lambda\gamma t^{\gamma-1}
$$

累积风险：

$$
\hat H_i(t)=\exp(\hat\beta_1x_{1i}+\cdots+\hat\beta_px_{pi})\hat\lambda t^{\hat\gamma}
$$

这就是 Cox–Snell 残差 $r_{Ci}$。

AFT 形式下 $\epsilon_i$ 服从 Gumbel 分布：

$$
S_{\epsilon_i}(\epsilon)=\exp(-e^{\epsilon}) \tag{7.7}
$$

于是

$$
r_{Ci}=-\log S_{\epsilon_i}(r_{Si})=-\log\{\exp(-e^{r_{Si}})\}=e^{r_{Si}}
$$

**Weibull 的 Cox–Snell 残差就是标准化残差取指数**。这是三种分布里最简单的一个，也是最容易记的。

得分残差：由 (7.7)，$f_{\epsilon_i}(z)=e^z\exp(-e^z)$，$f'_{\epsilon_i}(z)=(1-e^z)f_{\epsilon_i}(z)$。代入 (7.6)：

$$
g(z)=(1-\delta)\frac{f}{S}-\delta\frac{f'}{f}=(1-\delta)e^z-\delta(1-e^z)=e^z-\delta
$$

所以

$$
r_{Uji}=\hat\sigma^{-1}x_{ji}\left(e^{r_{Si}}-\delta_i\right)
$$

**现在证明 $\sum r_{Mi}=0$**。$\mu$ 的得分残差是 $\hat\sigma^{-1}(e^{r_{Si}}-\delta_i)=\hat\sigma^{-1}(r_{Ci}-\delta_i)$。它之和为零：

$$
\sum_i(r_{Ci}-\delta_i)=0\;\Longrightarrow\;\sum_i r_{Ci}=\sum_i\delta_i=D
$$

而 $r_{Mi}=\delta_i-r_{Ci}$，所以

$$
\sum_i r_{Mi}=\sum_i\delta_i-\sum_i r_{Ci}=D-D=0
$$

证毕。注意这个证明**没有用到任何数据性质**——它对任何 Weibull 拟合都成立，哪怕模型完全错误。所以"鞅残差和为零"**不是**拟合良好的证据，只是 Weibull 模型的一个代数恒等式。

> **教学补充**：这是本章最容易被误读的一条。很多教材把"鞅残差和为零"列为模型诊断的一条，好像它能说明什么。它不能。它只说明你的软件确实解出了得分方程。真正有信息的是残差的**分布形状**和**随协变量的走势**。

### 7.2.2 对数逻辑分布

对数逻辑 AFT 中 $\epsilon_i$ 服从逻辑分布：

$$
S_{\epsilon_i}(\epsilon)=(1+e^{\epsilon})^{-1}
$$

标准化残差应表现为逻辑样本。Cox–Snell 残差：

$$
r_{Ci}=-\log S_{\epsilon_i}(r_{Si})=\log\{1+\exp(r_{Si})\}
$$

得分残差：$f(z)=e^z/(1+e^z)^2$，$f'/f=(1-e^z)/(1+e^z)$，代入 (7.6)：

$$
g(z)=\frac{e^z-\delta}{1+e^z}
$$

所以

$$
r_{Uji}=\hat\sigma^{-1}x_{ji}\frac{\exp(r_{Si})-\delta_i}{1+\exp(r_{Si})}
$$

> **教学补充**：自己推一遍这个式子，比背下来有用。步骤是固定的：写出 $S$，求导得 $f$，算 $f/S$ 与 $f'/f$，代进 (7.6)。三种分布都是这个流程，只是初等函数不同。

### 7.2.3 对数正态分布

对数正态 AFT 中 $\epsilon_i$ 服从标准正态。估计生存函数（第 5 章式 5.73）：

$$
\hat S_i(t)=1-\Phi\!\left(\frac{\log t-\hat\mu-\hat\alpha_1x_{1i}-\cdots-\hat\alpha_px_{pi}}{\hat\sigma}\right)
$$

Cox–Snell 残差：

$$
r_{Ci}=-\log\{1-\Phi(r_{Si})\}
$$

得分残差：

$$
r_{Uji}=\hat\sigma^{-1}\left\{(1-\delta_i)\frac{f_{\epsilon_i}(r_{Si})}{1-\Phi(r_{Si})}+\delta_ir_{Si}\right\}
$$

其中 $f_{\epsilon_i}$ 是标准正态密度。推导留作练习 7.5。

> **注意**：对数正态的 $r_{Ci}$ 在 $r_{Si}$ 很大时会数值爆炸（$1-\Phi(r_{Si})\to0$）。实际计算要用 `-pnorm(z, lower.tail=FALSE, log.p=TRUE)` 这类数值稳定的函数，不要直接算 $1-\Phi$ 再取对数。

### 7.2.4 残差怎么用：Cox–Snell 图

最有用的一张图是**Cox–Snell 残差的累积风险图**：

1. 算出所有 $r_{Ci}$（删失的也保留，标记为删失）；
2. 对 $r_{Ci}$ 做 Kaplan–Meier，得 $\hat S(r_{Ci})$；
3. 把 $-\log\hat S(r_{Ci})$ 对 $r_{Ci}$ 作图。

**判读规则**：若模型合适，点应落在**过原点、斜率 1** 的直线上。

- 点在直线**上方**（$-\log\hat S>r_C$）：残差偏小 → 模型预测的生存时间偏长 → **风险被低估**；
- 点在直线**下方**：残差偏大 → 模型预测的生存时间偏短 → **风险被高估**；
- 曲线**弯曲**：分布形状不对（例如真实风险单峰而模型只能单调）；
- 尾部**发散**：通常是少数长生存期个体在起作用，结合删失比例看。

也可以画 log–log 版本：$\log\{-\log\hat S(r_{Ci})\}$ 对 $\log r_{Ci}$，参照线是过原点、斜率 1 的直线。

> **作者的观点（重要）**：第 4 章 4.2.1 节对 Cox 模型的 Cox–Snell 图提出了相当严厉的批评。Collett 明确说，这些批评**对参数模型不那么有力**。理由：Cox 模型里基线累积风险是非参数估计（每个事件时间一个跳跃），估计的参数多、噪声大；参数模型里它只是一个两参数函数（$\mu,\sigma$），估计的参数少得多。所以**正确模型下，参数模型的 Cox–Snell 残差更接近单位指数分布**。

> **教学补充（我们补的一句）**：这不等于"参数模型的 Cox–Snell 图没有缺点"。它仍然：(a) 用同一批数据既拟合又检验；(b) 残差之间不独立，KM 曲线上的点相关；(c) 对某些方向的偏离不敏感（例如整体尺度错了，图可能仍近似一条直线）。所以它是**筛查工具**，不是判决书。真正要确认模型，还得结合 7.3 节的生存函数比较和 7.4 节的影响分析。

### 7.2.5 其他残差图

除了 Cox–Snell 图，Collett 还推荐：

| 图 | 横轴 | 看什么 |
|---|---|---|
| 鞅/偏差残差序号图 | 观测序号或时间秩次 | 有没有个别离群点 |
| 鞅/偏差残差 vs 生存时间 | $t_i$ 或秩次 | 模型在哪些时间段拟合差 |
| 鞅/偏差残差 vs 协变量 | $x_{ji}$ | 模型在哪些协变量取值上拟合差 |
| 鞅/偏差残差 vs 加速因子 | $\exp(-\hat{\boldsymbol\alpha}'\boldsymbol x_i)$ | 残差与"预期寿命长短"的关系 |
| 得分残差序号图 | 秩次 | 哪些观测对哪个系数影响大 |

**加速因子的方向要记清**：加速因子 $\exp(-\hat{\boldsymbol\alpha}'\boldsymbol x_i)$ 大的个体，生存时间**短**。因为 $\log T=\mu+\boldsymbol\alpha'\boldsymbol x+\sigma\epsilon$，$\boldsymbol\alpha'\boldsymbol x$ 越大，$T$ 越长；所以 $-\boldsymbol\alpha'\boldsymbol x$ 越大（加速因子越大），$T$ 越短。

---

## 7.3 例 7.1：卵巢癌数据的残差分析

第 5 章例 5.11 的卵巢癌数据，Weibull PH 模型含 Age 与 Treat。AFT 表示下：

$$
\hat S_i(t)=S_{\epsilon_i}\!\left(\frac{\log t-\hat\mu-\hat\alpha_1\text{Age}_i-\hat\alpha_2\text{Treat}_i}{\hat\sigma}\right),\qquad S_{\epsilon_i}(\epsilon)=\exp(-e^{\epsilon})
$$

即

$$
\hat S_i(t)=\exp\left\{-\exp\left(\frac{\log t-10.4254+0.0790\,\text{Age}_i-0.5615\,\text{Treat}_i}{0.5489}\right)\right\}
$$

标准化残差：

$$
r_{Si}=\frac{\log t_i-10.4254+0.0790\,\text{Age}_i-0.5615\,\text{Treat}_i}{0.5489},\qquad i=1,\ldots,26
$$

Cox–Snell 残差 $r_{Ci}=\exp(r_{Si})$。

**我们的复算**（`code/chapter-07.R` 第 1 节）：用 `survreg` 拟合得 $\hat\mu=10.4254$、$\hat\alpha_{\text{Age}}=-0.0790$、$\hat\alpha_{\text{Treat}}=0.5615$、$\hat\sigma=0.5489$，与书中完全一致。26 个 $r_{Si}$ 与 $r_{Ci}$ **逐行复现**了表 7.1：

| 患者 | $r_{Si}$ | $r_{Ci}$ | 患者 | $r_{Si}$ | $r_{Ci}$ |
|---|---|---|---|---|---|
| 1 | −1.320 | 0.267 | 14 | −1.782 | 0.168 |
| 2 | −1.892 | 0.151 | 15 | −0.193 | 0.825 |
| 3 | −2.228 | 0.108 | 16 | −1.587 | 0.204 |
| 4 | −2.404 | 0.090 | 17 | −0.917 | 0.400 |
| 5 | −3.270 | 0.038 | 18 | −1.771 | 0.170 |
| 6 | −0.444 | 0.642 | 19 | −1.530 | 0.217 |
| 7 | −1.082 | 0.339 | 20 | −2.220 | 0.109 |
| 8 | −0.729 | 0.482 | 21 | −0.724 | 0.485 |
| 9 | 0.407 | 1.503 | 22 | −1.799 | 0.165 |
| 10 | 0.817 | 2.264 | 23 | 0.429 | 1.535 |
| 11 | −1.321 | 0.267 | 24 | −0.837 | 0.433 |
| 12 | −0.607 | 0.545 | 25 | −1.287 | 0.276 |
| 13 | −1.796 | 0.166 | 26 | −1.886 | 0.152 |

**Cox–Snell 图（书中图 7.1）的判读**：Collett 说点大致落在截距 0、斜率 1 的直线上，但**有系统性偏离**，对模型 adequacy 有些担心。

> **教学补充（我们的复算，含一处方向更正）**：交互图 7.1 显示，三种分布的 Cox–Snell 曲线在 $r_C<0.2$ 时几乎落在 $y=x$ 上，之后**系统性高于**直线，最大偏离出现在 $r_C\approx0.3$–$0.5$，约为 $+0.22$ 到 $+0.27$。按 7.2.4 节的判读规则，**高于直线 = 残差偏小 = 模型预测的生存时间偏长 = 风险被低估**。
>
> 这与"风险单峰、术后先升后降"的临床背景一致：Weibull（$\gamma>1$）的风险单调上升，在术后早期（风险还在爬升）低估了风险，所以早期事件发生得比模型预期的早，残差偏小。
>
> **注意方向**：Collett 在正文里只说"有系统性偏离"，没有指明方向；我们按图读出的是"高于直线"。读任何 Cox–Snell 图都要先确认软件画的是 $-\log\hat S(r_C)$ 对 $r_C$（本书的做法），而不是反过来——轴一换，方向就全反了。
>
> 另外，这只有 26 个观测、12 个事件，最大偏离 0.27 是否"显著"无法从图上看出来。Cohen and Barnett (1995) 的模拟包络正是为解决这个问题提出的。

> **交互图 7.1**（见下）把三种分布的 Cox–Snell 图叠在一起：切换分布看哪条曲线更贴近 $y=x$。这是"用同一张图比较三个模型"的直接办法——比只看 AIC 更有形状上的信息。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 7.1　Cox–Snell 累积风险图：三种分布的比较</p>
    <p class="viz-sub">卵巢癌数据（n = 26，12 个事件），同一个 Age + Treat 模型分别按 Weibull、对数逻辑、对数正态拟合。参照线是过原点、斜率 1 的直线；点越贴近它，拟合越好。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="cs-dist">显示</label>
        <select id="cs-dist">
          <option value="weibull" selected>Weibull</option>
          <option value="loglogistic">对数逻辑</option>
          <option value="lognormal">对数正态</option>
          <option value="all">三条一起</option>
        </select>
      </div>
    </div>
    <div id="cs-chart"></div>
    <div class="viz-readout" id="cs-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("cs-chart");
    if (!host) return;
    if (!window.SurvData || !window.SurvData.ovarianCS) return;

    var D = window.SurvData.ovarianCS;
    var readout = document.getElementById("cs-readout");
    var sel = document.getElementById("cs-dist");
    var COLORS = {
      weibull: "var(--series-1)",
      loglogistic: "var(--series-2)",
      lognormal: "var(--series-3)"
    };
    var NAMES = {
      weibull: "Weibull",
      loglogistic: "对数逻辑",
      lognormal: "对数正态"
    };

    function draw() {
      var mode = sel.value;
      var keys = mode === "all" ? ["weibull", "loglogistic", "lognormal"] : [mode];

      var allPts = [];
      keys.forEach(function (k) {
        D[k].forEach(function (p) { allPts.push([p.rc, p.H]); });
      });
      var xMax = Math.max.apply(null, allPts.map(function (p) { return p[0]; }));
      var yMax = Math.max.apply(null, allPts.map(function (p) { return p[1]; }));
      var lim = Math.max(xMax, yMax) * 1.12;

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 330, margin: { top: 20, right: 26, bottom: 50, left: 62 },
        xDomain: [0, lim], yDomain: [0, lim], xTicks: 6, yTicks: 6,
        xLabel: "Cox–Snell 残差 r_C", yLabel: "−log Ŝ(r_C)",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      c.setScales([0, lim], [0, lim]).axes();

      // 参照线 y = x
      c.line([[0, 0], [lim, lim]], {
        color: "var(--line-strong)", width: 1.4, dash: "5 4"
      });
      c.label(lim * 0.72, lim * 0.72, "y = x", {
        color: "var(--ink-3)", dx: 8, dy: -6
      });

      keys.forEach(function (k) {
        var pts = D[k].map(function (p) { return [p.rc, p.H]; });
        c.line(pts, { color: COLORS[k], width: 2.0, dash: k === "weibull" ? null : "6 4" });
        c.dots(pts, { color: COLORS[k], r: 3.2 });
        var last = pts[pts.length - 1];
        c.label(last[0], last[1], NAMES[k], { color: COLORS[k], dx: 8, dy: -2 });
      });

      // 读数：每条曲线与 y=x 的最大偏离
      var rows = keys.map(function (k) {
        var mx = 0;
        D[k].forEach(function (p) {
          mx = Math.max(mx, Math.abs(p.H - p.rc));
        });
        return "<span><span class='k' style='color:" + COLORS[k] + "'>" + NAMES[k] +
               "</span><b>最大 |H − r_C| = " + mx.toFixed(3) + "</b></span>";
      }).join("");
      readout.innerHTML = rows +
        "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        "AIC 依次为 " +
        ["weibull", "loglogistic", "lognormal"].map(function (k) {
          return NAMES[k] + " " + D.aic[k].toFixed(2);
        }).join("、") +
        "。三条曲线都在 r_C ≈ 0.3–0.5 处系统性高于 y = x（最大偏离 0.22–0.27），" +
        "说明模型在这一段低估了风险；但三者彼此几乎重合，AIC 只差 2.3 个单位——" +
        "这说明 Cox–Snell 图能发现“有偏离”，却分不开“哪个分布更好”，后者要靠 AIC 与分组生存函数。" +
        "</span>";
    }

    sel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **教学补充（这张图能告诉你什么、不能告诉你什么）**：
>
> **能**：三条曲线都明显偏离 $y=x$，且方向一致（高于直线）。这说明"模型对中段风险有系统性低估"是一个**跨分布稳健**的结论——换成对数逻辑或对数正态，偏离依然存在。所以问题不在分布选择，而在"风险随时间的形状"这个更基本的层面。这正是第 6 章灵活参数模型的动机。
>
> **不能**：三条曲线彼此几乎重合（最大偏离 0.267 / 0.217 / 0.252），而 AIC 是 185.50 / 183.97 / 183.19，只差 2.3 个单位。图看不出这 2.3 个单位的差别。原因是**图的分辨率有限**：26 个观测、12 个事件，每条曲线只有 12 个点。AIC 利用了完整的似然信息，在这里更灵敏。
>
> **一般原则**：图用来发现"明显不对"（方向性偏离），AIC 用来区分"细微更好"。两者不替代。

**鞅残差与偏差残差图（书中图 7.2、7.3）**：两图都显示长生存期（多为删失）的残差略小。Collett 的解释是：这些正是删失观测，残差天然偏向一侧。**这不是模型错误，是删失的必然结果**。

**得分残差图（书中图 7.4）**：Age 的得分残差有三个明显大的点，Treat 的得分残差也有一个大点。

> **一处原书编号约定问题（我们的核验）**：7.4 节正文里的"patient 1, 4, 5, 14, 26"指的是**按生存时间排序后的秩次**，不是表 5.6 里的 patient 编号。三条独立证据：
>
> 1. **逐一删除的系数**：只有按秩次删除才与书中六位数字完全吻合。删除秩次 1/4/5/14/26 得 Age 系数 0.142/0.175/0.177/0.149/0.159、Treat 系数 −1.016/−1.190/−0.710/−1.318/−0.697、HR 0.36/0.30/0.49/0.27/0.50——与书中逐位相同。按 patient 编号删除则完全对不上。
> 2. **年龄描述**：书中说 delta-beta 最大的两位"一位 74 岁、一位 43 岁"。秩次 4 与 5 对应患者 10（74 岁）与患者 5（43 岁）；而 patient 4 是 53 岁，与"74 岁"不符。
> 3. **图 7.4 的横轴**：三个大残差点落在 $x=4,14,26$，对应患者 10、23、9，与"patients 14, 4 and 26"的**秩次**一致。
>
> 所以本讲义在引用这些结论时，一律写明"秩次"。这不是原书的算术错误，是**编号约定没有交代清楚**——读者若按 patient 编号去核对，会得到完全不同的结果。

---

## 7.4 比较观测与拟合的生存函数

### 7.4.1 基本做法

残差图看的是"个体层面的偏离"。另一种更直观的方法是**直接比较拟合的生存函数与 Kaplan–Meier 估计**。

**情形一：没有协变量**。拟合的 $\hat S(t)$ 直接与 KM 估计叠在一起。若接近，模型是数据的合理概括。

**情形二：有一两个分类变量**。按因子组合分组，每组内比较 $\hat S(t)$ 与 KM。

**情形三：有很多协变量**。这时无法直接分组——每个个体的协变量组合都不同。做法是：

1. 计算每个个体的**风险评分** $\hat\eta_i=\hat{\boldsymbol\beta}'\boldsymbol x_i$（PH 模型）或 $\hat{\boldsymbol\alpha}'\boldsymbol x_i$（AFT 模型）；
2. 按风险评分**升序排列**，分成若干组（3 组、5 组或 7 组，取决于样本量）；
3. 对第 $j$ 组的第 $i$ 个个体，算模型拟合的生存函数 $\hat S_{ij}(t)$；
4. 求组内平均：

$$
\bar S_j(t)=\frac{1}{n_j}\sum_{i=1}^{n_j}\hat S_{ij}(t)
$$

5. 把 $\bar S_j(t)$ 与第 $j$ 组的 KM 估计叠图。

**为什么要平均？** 因为组内每个人的协变量不同，拟合的生存函数也不同。平均之后得到的是一条光滑曲线，代表"这一组的典型个体"。KM 是这一组所有人的**实际**生存经验。两者比较，就是"模型说这组应该怎样" vs "这组实际怎样"。

### 7.4.2 这个方法的两个批评

Collett 自己指出了两条：

1. **用同一批数据既分组又拟合**。分组用的风险评分来自拟合的模型，拟合的生存函数也来自同一个模型。如果模型系统性偏差，分组和拟合会**一起**偏，图上看不出来。解决办法：样本足够大时，用一半数据拟合、另一半评估。
2. **只看风险评分，忽略协变量组合的差异**。两个个体风险评分相同，但协变量可以完全不同（例如一个年老、一个年轻但肿瘤更大）。他们的拟合生存函数相同（PH 模型下），但真实风险可能不同。平均之后，这种差异被抹掉了。

> **教学补充**：这两条批评适用于所有"用模型自己检验自己"的方法。第 4 章的 Cox 模型检验也有同样问题。实践中的折中是：**把它当作"发现明显错误"的工具，而不是"确认正确"的证据**。图上明显分开 → 模型有问题，这个结论可信；图上重合 → 只能说"没有发现明显问题"，不能说"模型正确"。

---

## 7.5 例 7.2：三组风险评分

卵巢癌数据，Weibull PH 模型含 Age 与 Treat：

$$
\hat S_i(t)=\exp\left(-e^{\hat\eta_i}\hat\lambda t^{\hat\gamma}\right) \tag{7.8}
$$

其中风险评分

$$
\hat\eta_i=0.144\,\text{Age}_i-1.023\,\text{Treat}_i
$$

注意这里用的是 **PH 表示**（$\hat\eta$ 是 log 风险比），与例 7.1 的 AFT 表示（$\hat\alpha$ 是 log 时间比）不同，但两者等价：$\hat\eta_i=-\hat{\boldsymbol\alpha}'\boldsymbol x_i/\hat\sigma$。

把 26 个 $\hat\eta_i$ 升序排列，分成三组（每组 9、9、8 人），得表 7.2：

| 组 | 风险评分（患者号） |
|---|---|
| 1（低） | 4.29 (14), 4.45 (2), 4.59 (20), 5.15 (22), 5.17 (5), 5.17 (19), 5.31 (17), 5.59 (4), 5.59 (12) |
| 2（中） | 5.87 (16), 6.02 (13), 6.16 (8), 6.18 (18), 6.31 (26), 6.45 (6), 6.45 (9), 6.45 (11), 7.03 (25) |
| 3（高） | 7.04 (15), 7.04 (24), 7.17 (7), 8.19 (23), 8.48 (1), 9.34 (3), 9.63 (10), 9.63 (21) |

**我们的复算**：26 个风险评分与三组划分**完全一致**（个别分数在小数第二位差 0.01，来自系数精度；例如我们得 4.28 而非 4.29）。这个例子里的 patient 编号是**真的** patient 编号——与 7.4 节的情况不同，因为表 7.2 明确列出了编号。

对 $t=0,1,\ldots,1230$ 逐点算 $\bar S_j(t)$，再叠上各组的 KM 估计，就是书中图 7.5。

**Collett 的结论**：

- **高风险组**：拟合很好；
- **中风险组**：拟合值**偏高**（模型认为他们活得比实际久）；
- **低风险组**：只有 1 例死亡，几乎无法评价。

**我们的复算**确认了这三点。具体数字（$t=500$）：

| 组 | $n$ | 事件数 | $\bar S_j(500)$ | KM(500) |
|---|---|---|---|---|
| 1（低） | 9 | 1 | 0.925 | 0.889 |
| 2（中） | 9 | 5 | 0.765 | 0.508 |
| 3（高） | 8 | 6 | 0.254 | 0.375 |

中风险组在 500 天处，模型说 76.5% 存活，实际 KM 只有 50.8%——差 26 个百分点。这就是"拟合值偏高"的量化版本。

> **教学补充**：高风险组在 $t=1000$ 处无法比较，因为该组最长生存时间是 638 天，KM 在 638 天之后没有定义。这不是软件问题，是**数据边界**。作图时 KM 曲线应当在最后一个观测处停止，不要外推成水平线——那会造成"拟合与观测完全一致"的假象。

> **教学补充（为什么中风险组拟合差，但整体 AIC 仍然可以）**：模型是全样本一起拟合的，中风险组的系统性偏差被低风险组和高风险组"平均"掉了。这正说明**整体拟合指标不能替代分组检查**。一个模型可以 AIC 很好，却在某个子群上系统性偏离。

> **交互图 7.2**（见下）把三组的平均拟合生存函数与 Kaplan–Meier 估计叠在一起。切换分组看哪一组的拟合偏离最大——中风险组在 500 天附近差 26 个百分点，一眼就能看出来。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 7.2　平均拟合生存函数 vs Kaplan–Meier</p>
    <p class="viz-sub">卵巢癌数据按风险评分分三组（低 9 人 / 中 9 人 / 高 8 人）。实线是组内平均拟合生存函数 S̄ⱼ(t)，阶梯线是该组的 KM 估计。曲线末端停在最后一个观测处，不外推。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="grp-sel">分组</label>
        <select id="grp-sel">
          <option value="1" selected>低风险（9 人，1 个事件）</option>
          <option value="2">中风险（9 人，5 个事件）</option>
          <option value="3">高风险（8 人，6 个事件）</option>
        </select>
      </div>
    </div>
    <div id="grp-chart"></div>
    <div class="viz-readout" id="grp-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("grp-chart");
    if (!host) return;
    if (!window.SurvData || !window.SurvData.ovarianGroups) return;

    var G = window.SurvData.ovarianGroups;
    var readout = document.getElementById("grp-readout");
    var sel = document.getElementById("grp-sel");
    var COLORS = { 1: "var(--series-1)", 2: "var(--series-4)", 3: "var(--series-2)" };
    var NAMES = { 1: "低风险", 2: "中风险", 3: "高风险" };

    function byGroup(j) {
      for (var i = 0; i < G.length; i++) if (G[i].group === j) return G[i];
      return null;
    }

    // KM 阶梯：从 (0,1) 开始，每个时间点先水平再垂直
    function kmSteps(d) {
      var pts = [[0, 1]];
      for (var i = 0; i < d.kmt.length; i++) {
        pts.push([d.kmt[i], i === 0 ? 1 : d.kms[i - 1]]);
        pts.push([d.kmt[i], d.kms[i]]);
      }
      return pts;
    }

    function draw() {
      var j = +sel.value;
      var d = byGroup(j);
      if (!d) return;

      var tMax = Math.max(d.t[d.t.length - 1], d.kmt[d.kmt.length - 1]);
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 320, margin: { top: 20, right: 150, bottom: 50, left: 62 },
        xDomain: [0, tMax], yDomain: [0, 1.02], xTicks: 6, yTicks: 6,
        xLabel: "时间 t（天）", yLabel: "生存函数 S(t)",
        yFormat: function (v) { return v.toFixed(2); }
      });
      c.setScales([0, tMax], [0, 1.02]).axes();

      // 平均拟合生存函数（光滑）——截到最后一个观测，不外推
      var lastT = d.kmt[d.kmt.length - 1];
      var fitPts = [];
      for (var i = 0; i < d.t.length; i++) {
        if (d.t[i] <= lastT) fitPts.push([d.t[i], d.S[i]]);
      }
      c.line(fitPts, { color: COLORS[j], width: 2.4 });

      // KM（阶梯）——只画到最后一次观测
      c.step(kmSteps(d), { color: "var(--ink-2)", width: 1.8, dash: "5 4" });

      // 末端直接标注
      var last = fitPts[fitPts.length - 1];
      c.label(last[0], last[1], "拟合 S̄", { color: COLORS[j], dx: 8, dy: 4 });
      var kmLast = [d.kmt[d.kmt.length - 1], d.kms[d.kms.length - 1]];
      c.label(kmLast[0], kmLast[1], "KM", { color: "var(--ink-2)", dx: 8, dy: -8 });

      // 读数：t = 500 与 1000 的对比
      function valAt(ts, ss, t) {
        var v = 1;
        for (var k = 0; k < ts.length; k++) {
          if (ts[k] <= t) v = ss[k]; else break;
        }
        return v;
      }
      var f500 = valAt(d.t, d.S, 500), k500 = valAt(d.kmt, d.kms, 500);
      var f1000 = valAt(d.t, d.S, 1000), k1000 = valAt(d.kmt, d.kms, 1000);
      var has1000 = d.kmt[d.kmt.length - 1] >= 1000;

      readout.innerHTML =
        "<span><span class='k'>" + NAMES[j] + "组 n</span><b>" + d.ids.length + "</b></span>" +
        "<span><span class='k'>t = 500 拟合</span><b>" + f500.toFixed(3) + "</b></span>" +
        "<span><span class='k'>t = 500 KM</span><b>" + k500.toFixed(3) + "</b></span>" +
        "<span><span class='k'>差</span><b>" + (f500 - k500 >= 0 ? "+" : "") + (f500 - k500).toFixed(3) + "</b></span>" +
        "<span><span class='k'>最长随访</span><b>" + lastT + " 天</b></span>" +
        (has1000
          ? "<span><span class='k'>t = 1000 拟合</span><b>" + f1000.toFixed(3) + "</b></span>" +
            "<span><span class='k'>t = 1000 KM</span><b>" + k1000.toFixed(3) + "</b></span>"
          : "<span><span class='k'>t = 1000</span><b>超出该组随访范围（" + lastT + " 天封顶）</b></span>") +
        "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        (j === 1
          ? "低风险组只有 1 个事件，KM 几乎是一条水平线。拟合曲线缓慢下降，两者在 500 天处差 0.036——样本太小，这个差没有诊断意义。"
          : j === 2
          ? "中风险组是三者中偏离最大的：500 天处拟合 0.765，KM 只有 0.508，差 0.257。模型高估了这一组的生存率。这正是书中图 7.5 的结论。"
          : "高风险组拟合最好：500 天处拟合 0.254，KM 0.375，方向相反但量级接近。注意该组最长随访 638 天，t=1000 处 KM 没有定义——曲线到 638 天就停了，不要外推。") +
        "</span>";
    }

    sel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 7.6 影响点的识别

### 7.6.1 两种"影响"

一个观测"有影响"可以指两件不同的事：

1. **对某个特定参数的影响**：删掉它，$\hat\alpha_j$ 变多少；
2. **对整个参数向量的影响**：删掉它，所有参数一起变多少、似然变多少。

这两件事不一定同时发生。一个观测可能对 Age 的系数影响很大，但对 Treat 的系数几乎没影响；也可能两个都影响，但似然几乎不变（参数沿似然面的"脊"移动）。

记参数向量 $\boldsymbol\theta'=(\mu,\alpha_1,\ldots,\alpha_p,\sigma)$，共 $p+2$ 个。

### 7.6.2 对单个参数：delta-beta (7.9)

删除第 $i$ 个观测后 $\theta_j$ 的估计变化量的近似：

$$
\Delta_i\hat\theta_j=\left[\operatorname{var}(\hat{\boldsymbol\theta})\boldsymbol u_i\right]_j \tag{7.9}
$$

其中 $\operatorname{var}(\hat{\boldsymbol\theta})$ 是参数估计的方差–协方差矩阵，$\boldsymbol u_i$ 是第 $i$ 个观测的**得分残差向量**（7.1.7 节的 $p+2$ 个分量）。

**为什么是这个公式？** 一阶泰勒展开：删除一个观测相当于对得分方程加一个小扰动 $-\boldsymbol u_i$，解的变化是 $-\boldsymbol V(-\boldsymbol u_i)=\boldsymbol V\boldsymbol u_i$。这是**近似**，不是精确的删除估计。精确值要真的删掉重拟合——7.6.5 节会做。

$\Delta_i\hat\alpha_j$ 称为 **delta-beta**（虽然参数叫 $\alpha$，Collett 仍沿用这个名字，因为 Cox 模型里叫 delta-beta）。除以 $\hat\alpha_j$ 的标准误得**标准化 delta-beta**。

### 7.6.3 对整个参数向量：似然位移

删除第 $i$ 个观测后 $-2\log\hat L$ 的变化：

$$
\text{LD}_i=(-2\log\hat L_{\text{full}})-(-2\log\hat L_{(-i)})
$$

它等于矩阵 $\boldsymbol U\operatorname{var}(\hat{\boldsymbol\theta})\boldsymbol U'$ 的第 $i$ 个对角元，其中 $\boldsymbol U$ 是 $n\times(p+2)$ 的得分残差矩阵。

**似然位移大**说明：这个观测对"模型整体像什么"影响大。它不告诉你**哪个**参数变了，只告诉你"变了多少"。

### 7.6.4 两个综合统计量：$F_i$ 与 $C_i$

Hall, Rogers and Pregibon (1982) 提出：

$$
F_i=\frac{\boldsymbol u_i'\boldsymbol R^{-1}\boldsymbol u_i}{(p+2)\{1-\boldsymbol u_i'\boldsymbol R^{-1}\boldsymbol u_i\}} \tag{7.10}
$$

其中 $\boldsymbol R=\sum_i\boldsymbol u_i\boldsymbol u_i'=\boldsymbol U'\boldsymbol U$ 是得分残差的叉积矩阵。

$$
C_i=\frac{\boldsymbol u_i'\operatorname{var}(\hat{\boldsymbol\theta})\boldsymbol u_i}{\{1-\boldsymbol u_i'\operatorname{var}(\hat{\boldsymbol\theta})\boldsymbol u_i\}^2} \tag{7.11}
$$

两者数值通常差很多（量纲不同），但**判读方式相同**：相对大的值 = 有影响。

> **教学补充**：注意 $F_i$ 的分母里有 $(p+2)$，$C_i$ 没有。所以 $F_i$ 可以粗略理解为"平均每个参数的影响"，$C_i$ 更像"总影响的平方放大"。不要跨数据集比较绝对数值，只在同一张图上比相对大小。

### 7.6.5 例 7.3：卵巢癌数据的影响分析

**delta-beta（书中图 7.6、7.7）**：Age 的 delta-beta 有两个明显大的点。按秩次是第 4、5 位，对应患者 10（74 岁）与患者 5（43 岁）——都是短生存期，一个很老、一个很年轻。Treat 的 delta-beta 没有异常。

**我们的复算**：Age 的 delta-beta 最大两位是患者 5（0.0102）与患者 10（0.0092），与上述一致。Treat 的最大两位是患者 9（0.1806）与患者 5（0.1504）。

**似然位移（图 7.8）**：最大值约 0.6。我们的复算：患者 5（0.595）、9（0.569）、10（0.445）、23（0.368）。

**$F_i$（图 7.9）**：书中说患者 5 明显有影响，1、4、14、26 需细查。我们的复算按 $F$ 排序：患者 5（0.385）、23（0.236）、10（0.210）、3（0.192）、9（0.191）——换算成秩次正是 5、14、4、1、26，与书中列表**完全一致**（再次印证 7.4 节的编号问题）。

**$C_i$（图 7.10）**：书中说患者 5 和 26 有影响。我们的复算：患者 5（3.63）、9（3.07）——秩次 5 和 26。一致。

**逐一删除的精确结果**（书中给出了六位数字）：

| 删除 | Age 系数 | Treat 系数 | HR | $-2\log L$ |
|---|---|---|---|---|
| 无 | 0.144 | −1.023 | 0.36 | 177.500 |
| 秩次 1（患者 3） | 0.142 | −1.016 | 0.36 | 165.338 |
| 秩次 4（患者 10） | 0.175 | −1.190 | 0.30 | 177.316 |
| 秩次 5（患者 5） | 0.177 | −0.710 | 0.49 | 159.761 |
| 秩次 14（患者 23） | 0.149 | −1.318 | 0.27 | 177.151 |
| 秩次 26（患者 9） | 0.159 | −0.697 | 0.50 | 177.189 |

**Collett 的解读**：

- 删除患者 1（秩次 1）影响很小；
- 删除患者 4（秩次 4）主要影响 Age 的系数；
- 删除患者 14（秩次 14）主要影响 Treat 的系数；
- 删除患者 5 和 26（秩次 5、26）**两个系数都明显受影响**；
- 治疗的风险比从 0.36 分别变成 0.36、0.30、0.49、0.27、0.50。**秩次 5 和 26 让 HR 变大**（治疗效果变弱），**秩次 4 和 14 让 HR 变小**（治疗效果变强）。

> **教学补充（怎么读这张表）**：HR 在 0.27–0.50 之间摆动，而全样本估计是 0.36。这个区间相当宽——说明**治疗效应的估计对这个 26 人的小样本很敏感**。但注意：没有哪一个删除让 HR 跨过 1。所以"治疗可能有益"这个**方向**是稳的，"益处的具体大小"不稳。这正是小样本研究的典型处境：方向可信，幅度不可信。

> **交互图 7.3**（见下）把四种影响度量画在同一张序号图上：切换指标看哪些观测突出；再把鼠标移到点上，读该观测的原始数据与删除后的系数。这比看四张分开的图更容易发现"同一个观测在多个指标上都突出"。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 7.3　影响诊断：四种度量与删除后的系数变化</p>
    <p class="viz-sub">卵巢癌数据，26 个观测按生存时间秩次排列。切换指标看哪些点突出；下方读数给出该观测的原始数据与逐一删除重拟合的结果。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="inf-metric">影响度量</label>
        <select id="inf-metric">
          <option value="LD" selected>似然位移</option>
          <option value="F">F 统计量</option>
          <option value="C">C 统计量</option>
          <option value="dbAge">delta-beta（Age）</option>
          <option value="dbTreat">delta-beta（Treat）</option>
        </select>
      </div>
      <div class="ctl" style="min-width:210px">
        <label for="inf-rank">定位到秩次</label>
        <input type="range" id="inf-rank" min="1" max="26" step="1" value="5">
        <output id="inf-rank-val">5</output>
      </div>
    </div>
    <div id="inf-chart"></div>
    <div class="viz-readout" id="inf-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("inf-chart");
    if (!host) return;
    if (!window.SurvData || !window.SurvData.ovarianResid) return;

    var R = window.SurvData.ovarianResid;
    var DEL = window.SurvData.ovarianDel || [];
    var readout = document.getElementById("inf-readout");
    var sel = document.getElementById("inf-metric");
    var slider = document.getElementById("inf-rank");
    var sliderOut = document.getElementById("inf-rank-val");

    var METRIC_NAME = {
      LD: "似然位移", F: "F 统计量", C: "C 统计量",
      dbAge: "delta-beta（Age）", dbTreat: "delta-beta（Treat）"
    };

    function delFor(patient) {
      for (var i = 0; i < DEL.length; i++) if (DEL[i].patient === patient) return DEL[i];
      return null;
    }

    function rowAtRank(r) {
      for (var i = 0; i < R.length; i++) if (R[i].rank === r) return R[i];
      return null;
    }

    function draw() {
      var key = sel.value;
      var pts = R.map(function (d) { return [d.rank, d[key]]; });
      var ys = pts.map(function (p) { return p[1]; });
      var lo = Math.min.apply(null, ys), hi = Math.max.apply(null, ys);
      var pad = (hi - lo) * 0.12 || 0.01;

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 280, margin: { top: 22, right: 30, bottom: 48, left: 78 },
        xDomain: [0.5, 26.5], yDomain: [lo - pad, hi + pad],
        xTicks: 7, yTicks: 5,
        xLabel: "生存时间秩次", yLabel: METRIC_NAME[key],
        yFormat: function (v) {
          return Math.abs(v) >= 1 ? v.toFixed(1) : v.toFixed(3);
        }
      });
      c.setScales([0.5, 26.5], [lo - pad, hi + pad]).axes();

      // 零线（delta-beta 有正负）
      if (lo < 0 && hi > 0) c.hline(0, { color: "var(--line-strong)", dash: "3 3" });

      c.dots(pts, { color: "var(--series-1)", r: 3.6 });

      // 当前选中点
      var r0 = +slider.value;
      var cur = rowAtRank(r0);
      if (cur) {
        c.vline(r0, { color: "var(--series-2)", dash: "3 3" });
        c.dots([[r0, cur[key]]], { color: "var(--series-2)", r: 5.2 });
      }

      // 读数
      if (cur) {
        var dl = delFor(cur.patient);
        var full = { bAge: 0.1439, bTreat: -1.0228, HR: 0.36, n2ll: 177.4996 };
        var txt = "<span><span class='k'>秩次 " + r0 + "</span><b>患者 " + cur.patient + "</b></span>" +
          "<span><span class='k'>时间</span><b>" + cur.time + " 天" + (cur.status ? "（事件）" : "（删失）") + "</b></span>" +
          "<span><span class='k'>年龄</span><b>" + cur.age + "</b></span>" +
          "<span><span class='k'>治疗</span><b>" + cur.treat + "</b></span>" +
          "<span><span class='k'>" + METRIC_NAME[key] + "</span><b>" + cur[key].toFixed(4) + "</b></span>";
        if (dl) {
          txt += "<span><span class='k'>删除后 Age 系数</span><b>" + dl.bAge.toFixed(3) +
                 "（全样本 " + full.bAge.toFixed(3) + "）</b></span>" +
                 "<span><span class='k'>删除后 Treat 系数</span><b>" + dl.bTreat.toFixed(3) +
                 "（全样本 " + full.bTreat.toFixed(3) + "）</b></span>" +
                 "<span><span class='k'>删除后 HR</span><b>" + dl.HR.toFixed(2) +
                 "（全样本 " + full.HR.toFixed(2) + "）</b></span>";
        }
        var maxRow = R.reduce(function (m, d) {
          return Math.abs(d[key]) > Math.abs(m[key]) ? d : m;
        }, R[0]);
        txt += "<span style='flex-basis:100%;color:var(--ink-3)'>" +
          "该指标绝对值最大的是秩次 " + maxRow.rank + "（患者 " + maxRow.patient +
          "，值 " + maxRow[key].toFixed(4) + "）。" +
          "拖动滑块逐个检查：秩次 5（患者 5）在似然位移、F、C 与 delta-beta(Age) 上都排第一，" +
          "只有 delta-beta(Treat) 的第一名是秩次 26（患者 9）——这说明「影响大」是分指标的，" +
          "不存在「这一个观测整体上最有影响」的唯一答案。删除患者 5 后 HR 从 0.36 升到 0.49，" +
          "治疗效应变弱，方向不变。" +
          "</span>";
        readout.innerHTML = txt;
      }
    }

    sel.addEventListener("change", draw);
    slider.addEventListener("input", function () {
      sliderOut.textContent = slider.value;
      draw();
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **教学补充（影响大 ≠ 数据错）**：Collett 明确说，这些观测"似乎并无异常之处"。影响大只说明它们**携带的信息多**（短生存期 + 极端年龄），不代表记录错误。处理方式不是删掉，而是：(a) 报告敏感性分析；(b) 检查是否有录入错误；(c) 在讨论中说明结论对这个观测的依赖程度。**因为影响大就删掉，是最常见的统计错误之一。**

---

## 7.7 检验 Weibull 模型的比例风险假定

### 7.7.1 问题的形式

Weibull 模型最常作为**比例风险模型**使用。PH 假定在 Weibull 里有一个非常具体的含义：

$$
h_i(t)=\psi_i\lambda\gamma t^{\gamma-1}
$$

两组之间的风险比是 $\psi_1/\psi_2$，**与 $t$ 无关**。这要求两组的**形状参数 $\gamma$ 相同**，只有尺度参数不同。

所以：**检验 PH ⟺ 检验各组的形状参数是否相等**。

> **作者的观点**：Cox 模型里用"时变变量 × 时间"来检验 PH（第 4 章 4.4.3 节）。参数模型里含时变变量更复杂，而且软件支持不广，所以 Collett 不在本书展开。Weibull 的"形状参数齐性"检验是一个更简单、更直接的替代。

### 7.7.2 检验的构造

设共有 $g$ 组。

**第一步**：对每组**单独**拟合 Weibull 模型，线性部分相同（同样的协变量、同样的系数含义），但**形状参数与尺度参数都可以不同**。记各组的 $-2\log\hat L$ 为 $-2\log\hat L_1,\ldots,-2\log\hat L_g$，求和：

$$
-2\log\hat L_1=\sum_{j=1}^{g}(-2\log\hat L_j)
$$

这个模型有 $g(p+2)$ 个参数（每组 $p$ 个回归系数 + 2 个基线参数）。

**第二步**：合并全部数据，拟合一个含**组因子、组×协变量交互、共同形状参数**的模型。组因子带来不同的尺度参数，交互项带来不同的协变量效应，但形状参数强制相同。记其 $-2\log\hat L$ 为 $-2\log\hat L_0$。

**第三步**：似然比统计量

$$
\Lambda=-2\log\hat L_0-(-2\log\hat L_1)
$$

在"各组形状参数相同"的原假设下，$\Lambda\sim\chi^2_{g-1}$。

**自由度为什么是 $g-1$？** 因为两个模型只差在形状参数上：单独拟合有 $g$ 个形状参数，合并模型只有 1 个，约束了 $g-1$ 个。其他参数（尺度、回归系数）在两个模型里数量相同——合并模型用组因子和交互项把它们的自由度补齐了。

### 7.7.3 例 7.4：卵巢癌数据

两组（单药 vs 联合），检验形状参数是否相同。

**第一步**：每组单独拟合 Weibull，含 Age：

| 组 | $-2\log\hat L$（书中口径） |
|---|---|
| 单药（Treat = 1） | 22.851 |
| 联合（Treat = 2） | 16.757 |
| 合计 | 39.608 |

**第二步**：合并数据，拟合含组因子、Age、Age×组 的模型（共同形状）：

$$
-2\log\hat L_0=39.708
$$

**第三步**：

$$
\Lambda=39.708-39.608=0.10,\qquad \text{df}=1,\qquad p=0.75
$$

不显著。两组的形状参数可以认为相同，**PH 假定成立**。

**我们的复算**：四个数字 22.851 / 16.757 / 39.608 / 39.708 **逐位复现**，$\Lambda=0.100$，$p=0.752$。

> **一处口径说明（我们的核验）**：书中的 22.851 与 16.757 不是 `survreg` 直接给出的 $-2\log L$（那是 98.418 与 77.563），而是减去了 $2\sum\delta_i\log t_i$（单药组 75.567，联合组 60.806）。这是第 5 章讨论过的"软件口径"问题：Collett 书里的 $-2\log L$ 与 R 的 `survreg` 相差一个只依赖数据的常数。
>
> **好消息**：这个常数在**组间相同**（都是全部事件的和），所以在计算 $\Lambda$ 时**完全抵消**。用 `survreg` 的原始 $-2\log L$ 直接算，得到的 $\Lambda$ 也是 0.100。所以这个检验的结果不受口径影响——但报告数字时要说明用的是哪一种。

> **教学补充（这个检验的局限）**：形状参数相同是 PH 的**充分条件**（在 Weibull 族内），但不是必要条件。更准确地说：在 Weibull 模型里，两组形状相同 ⟺ 风险比恒定 ⟺ PH 成立。所以这个检验对 Weibull 模型是**恰当**的。但它只检验了"组"这个因子的 PH，没有检验连续协变量的 PH——后者需要别的方法（第 11 章）。

---

## 7.8 延伸阅读

Collett 在 7.6 节列出的文献，按主题分：

- **Weibull 模型的残差与影响度量**：Hall, Rogers and Pregibon (1982)——本章 (7.10)、(7.11) 的来源；
- **删失样本的分布检验**：Hollander and Proschan (1979)；
- **参数模型的残差综述**：Weissfeld and Schneider (1994)；
- **Cox–Snell 图的模拟包络**：Cohen and Barnett (1995)——用模拟判断"偏离多远才算远"，解决了本章反复提到的"读图靠眼力"问题；
- **影响诊断**：Weissfeld and Schneider (1990)、Escobar and Meeker (1992)；局部影响的一般理论见 Cook (1986)，综述见 Rancel and Sierra (2001)；
- **PH 与 AFT 的通用检验**：Ciampi and Etezadi-Amoli (1985)；
- **带模型检验的应用案例**：Copas and Heydari (1997)——假释犯再犯时间。

> **教学补充**：这一节的文献普遍偏老（1979–2001），因为参数模型的检验在 2000 年后研究得少——大家的注意力转向了 Cox 模型和灵活参数模型。但本章的方法对第 6 章的 Royston–Parmar 模型**同样适用**：把 Weibull 的 $S_\epsilon$ 换成对应的分布，残差公式照搬。这也是为什么第 6 章讲完灵活参数模型，第 7 章还要回头讲残差——工具是通用的。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 7.1　手算四种残差</div>
<p>卵巢癌数据的患者 1：$t=156$，$\delta=1$，Age $=66$，Treat $=1$。拟合的 Weibull 模型为 $\hat\mu=10.4254$、$\hat\alpha_{\text{Age}}=-0.0790$、$\hat\alpha_{\text{Treat}}=0.5615$、$\hat\sigma=0.5489$。</p>
<p>(a) 算 $r_{S1}$；(b) 算 $r_{C1}$；(c) 算 $r_{M1}$；(d) 算 $r_{D1}$；(e) 与书中表 7.1 对照。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $\log 156=5.0499$。</p>
<p>$$r_{S1}=\frac{5.0499-10.4254+0.0790\times66-0.5615\times1}{0.5489}=\frac{5.0499-10.4254+5.2140-0.5615}{0.5489}=\frac{-0.7230}{0.5489}=-1.317$$</p>
<p>书中给 $-1.320$，差异来自系数的四舍五入（用更多位小数得 $-1.3198$）。</p>
<p><strong>(b)</strong> Weibull 的 $r_C=e^{r_S}$：$r_{C1}=e^{-1.317}=0.268$。书中 $0.267$。</p>
<p><strong>(c)</strong> $r_{M1}=\delta_1-r_{C1}=1-0.268=0.732$。</p>
<p><strong>(d)</strong> $\delta=1$，$r_{D}=\operatorname{sgn}(r_M)\sqrt{-2\{r_M+\log(1-r_M)\}}$。$r_M=0.732$，$1-r_M=0.268$，$\log 0.268=-1.317$。$-2(0.732-1.317)=-2(-0.585)=1.170$，$\sqrt{1.170}=1.082$。符号为正，$r_{D1}=1.082$。</p>
<p><strong>(e)</strong> 表 7.1 只给了 $r_S$ 与 $r_C$，与我们一致。$r_M$ 与 $r_D$ 书中没列表，但可以从图 7.2、7.3 间接核对：患者 1 的秩次是 3，图 7.2 在 $x=3$ 处的鞅残差约为 0.73——一致。</p>
<p><strong>要点</strong>：事件观测的 $r_M$ 在 $[0,1)$ 内，$r_D$ 为正；删失观测的 $r_M\le0$，$r_D$ 为负。这是两个残差的符号规律。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.2　证明鞅残差之和为零</div>
<p>对任意 Weibull AFT 拟合，证明 $\sum_i r_{Mi}=0$。并说明这个结论能否作为"模型拟合良好"的证据。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>证明</strong>：$\mu$ 的得分残差为 $\hat\sigma^{-1}(e^{r_{Si}}-\delta_i)=\hat\sigma^{-1}(r_{Ci}-\delta_i)$。得分残差之和等于对数似然对 $\mu$ 的导数在 MLE 处的值，而 MLE 处导数为零，所以</p>
<p>$$\sum_i(r_{Ci}-\delta_i)=0\;\Longrightarrow\;\sum_i r_{Ci}=\sum_i\delta_i=D$$</p>
<p>于是 $\sum_i r_{Mi}=\sum_i\delta_i-\sum_i r_{Ci}=D-D=0$。</p>
<p><strong>能否作为拟合良好的证据</strong>：<strong>不能</strong>。这个恒等式对**任何** Weibull 拟合都成立，无论数据是否真的服从 Weibull。它只反映"软件解出了得分方程"，是极大似然估计的定义性质，不是数据性质。用它来判断拟合优度，等于用"优化器收敛了"来判断"模型对了"。</p>
<p><strong>正确的用法</strong>：看 $r_{Mi}$ 的**分布形状**（是否大致对称、有没有极端值）和**随协变量的走势**（有没有系统趋势），而不是看它的和。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.3　推导 Weibull 的 $g(z)$</div>
<p>从 $S_\epsilon(z)=\exp(-e^z)$ 出发，推导 (7.6) 式中的 $g(z)=e^z-\delta$。再由此写出 $X_j$ 的得分残差。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>第一步：求密度</strong>。$f(z)=-S'(z)=e^z\exp(-e^z)$。</p>
<p><strong>第二步：求 $f/S$</strong>。$f/S=e^z$。</p>
<p><strong>第三步：求 $f'/f$</strong>。$\log f(z)=z-e^z$，所以 $f'/f=1-e^z$。</p>
<p><strong>第四步：代入 (7.6)</strong>。</p>
<p>$$g(z)=(1-\delta)\frac{f}{S}-\delta\frac{f'}{f}=(1-\delta)e^z-\delta(1-e^z)=e^z-\delta e^z-\delta+\delta e^z=e^z-\delta$$</p>
<p><strong>得分残差</strong>：$r_{Uji}=\hat\sigma^{-1}x_{ji}(e^{r_{Si}}-\delta_i)=\hat\sigma^{-1}x_{ji}(r_{Ci}-\delta_i)$。</p>
<p><strong>检验</strong>：若所有 $x_{ji}=1$（只有截距），$r_{U}=\hat\sigma^{-1}(r_C-\delta)$，求和为零——正是练习 7.2 的结论。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.4　读 Cox–Snell 图</div>
<p>某 Weibull 拟合的 Cox–Snell 累积风险图显示：在 $r_C<0.5$ 的区间，点几乎落在 $y=x$ 上；在 $r_C>1.5$ 的区间，点明显**高于**直线。</p>
<p>(a) 这说明模型在哪个时间段有问题？(b) 是风险被高估还是低估？(c) 什么样的真实风险形状会造成这种偏离？(d) 如果换一个对数逻辑模型重拟合，你预期图会怎么变？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $r_C$ 大对应**长生存期**（$r_C=\hat H(t)$，$t$ 越大 $r_C$ 越大）。所以问题出在长生存期一端。</p>
<p><strong>(b)</strong> 点高于直线意味着 $-\log\hat S(r_C)>r_C$，即残差的累积风险比单位指数**大**，残差分布偏向小值。残差小 ⟺ 实际生存时间比模型预测的短 ⟺ 模型**低估了风险**（高估了生存）。</p>
<p><strong>(c)</strong> 真实风险在后期**上升**（例如 Weibull 的 $\gamma>1$ 但真实上升更快，或真实风险是"先降后升"的 U 形）。Weibull 只能单调，无法同时拟合早期和晚期，于是晚期风险被低估。另一种可能是存在**长期幸存者**（治愈模型），他们的风险很低，Weibull 无法表达这种异质性。</p>
<p><strong>(d)</strong> 对数逻辑的风险是单峰、后期下降。若真实风险后期上升，对数逻辑会更差——图在长生存期一端偏离更大。若真实风险是"先升后降"，对数逻辑可能明显改善，Weibull 的偏离会消失。**所以换分布重画图，本身就是模型比较的一种方式**。</p>
<p><strong>注意</strong>：$r_C>1.5$ 的区间通常只有少数几个观测，读图时要看点的**数量和删失比例**，不要被两三个点带偏。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.5　推导对数正态的得分残差</div>
<p>设 $\epsilon\sim N(0,1)$，$S(z)=1-\Phi(z)$，$f(z)=\phi(z)$。推导 (7.6) 式给出的 $g(z)$，并写出 $X_j$ 的得分残差。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>第一步：$f/S$</strong>。$\dfrac{f(z)}{S(z)}=\dfrac{\phi(z)}{1-\Phi(z)}$，这是**逆 Mills 比**，记作 $\lambda(z)$。</p>
<p><strong>第二步：$f'/f$</strong>。$\log\phi(z)=-\tfrac12z^2-\tfrac12\log(2\pi)$，所以 $\phi'(z)/\phi(z)=-z$。</p>
<p><strong>第三步：代入 (7.6)</strong>。</p>
<p>$$g(z)=(1-\delta)\frac{\phi(z)}{1-\Phi(z)}-\delta(-z)=(1-\delta)\frac{\phi(z)}{1-\Phi(z)}+\delta z$$</p>
<p><strong>得分残差</strong>：$r_{Uji}=\hat\sigma^{-1}x_{ji}\left\{(1-\delta_i)\dfrac{\phi(r_{Si})}{1-\Phi(r_{Si})}+\delta_ir_{Si}\right\}$，与书中一致。</p>
<p><strong>数值注意</strong>：$1-\Phi(z)$ 在 $z>5$ 时会下溢为 0。要用 $\Phi$ 的上尾函数或对数形式计算，例如 R 的 `pnorm(z, lower.tail=FALSE)` 或 `dnorm(z)/pnorm(z, lower.tail=FALSE)`。直接算 $\phi/(1-\Phi)$ 在 $z$ 大时会得到 `Inf` 或 `NaN`。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.6　为什么参数模型的 Cox–Snell 图更可信</div>
<p>Collett 说第 4 章对 Cox–Snell 图的批评"对参数模型不那么有力"。请给出至少两个理由，并说明这不等于"参数模型的 Cox–Snell 图没有缺点"。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>理由一：估计的参数更少</strong>。Cox 模型的基线累积风险是非参数估计，每个事件时间一个跳跃，事件多时参数很多，残差里的"估计噪声"大。参数模型的基线只有 $\mu,\sigma$ 两个参数（Weibull），残差更接近理论分布。</p>
<p><strong>理由二：残差与基线的一致性更强</strong>。Cox 模型的 $r_C$ 依赖 Breslow 估计，而 Breslow 估计本身在时间上是阶梯的、不平滑。参数模型的 $\hat H(t)$ 是光滑函数，$r_C$ 的分布在理论上有明确的单位指数目标。</p>
<p><strong>理由三（补充）</strong>：参数模型下 $r_C=-\log S_\epsilon(r_S)$ 是**精确的**概率积分变换（在模型正确时），而 Cox 模型下这一步只是渐近成立。</p>
<p><strong>但仍有缺点</strong>：(a) 同一批数据既拟合又检验；(b) 残差之间不独立，KM 曲线上的点相关；(c) 对某些偏离不敏感——例如整体尺度错了，图可能仍近似直线；(d) 小样本时点太少，读图全靠眼力（这正是 Cohen and Barnett 1995 提出模拟包络的动机）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.7　风险评分分组</div>
<p>用卵巢癌的 Weibull 模型 $\hat\eta=0.144\,\text{Age}-1.023\,\text{Treat}$。</p>
<p>(a) 算患者 10（Age $=74$，Treat $=1$）与患者 14（Age $=44$，Treat $=2$）的风险评分；</p>
<p>(b) 判断他们属于表 7.2 的哪一组；</p>
<p>(c) 患者 10 的 $\hat\eta=9.63$，患者 14 的 $\hat\eta=4.29$。解释这个差别的主要来源。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 患者 10：$\hat\eta=0.144\times74-1.023\times1=10.656-1.023=9.633$。</p>
<p>患者 14：$\hat\eta=0.144\times44-1.023\times2=6.336-2.046=4.290$。</p>
<p><strong>(b)</strong> 患者 10 是 9.63，属于第 3 组（高风险）。患者 14 是 4.29，属于第 1 组（低风险）。</p>
<p><strong>(c)</strong> 年龄差 30 岁贡献 $0.144\times30=4.32$；治疗差 1 个单位贡献 $1.023$。年龄的贡献是治疗的 4 倍多。所以在这个模型里，**年龄是风险评分的主要驱动因素**，治疗是次要的。</p>
<p><strong>这也解释了为什么表 7.2 的分组看起来"年龄混杂"**：低风险组多为年轻患者，高风险组多为年长患者。用风险评分分组会把年龄和治疗混在一起——这是 7.4.2 节第二条批评的具体体现。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.8　delta-beta 的解读</div>
<p>某观测的 Age delta-beta 为 $+0.05$，Age 系数的标准误为 $0.02$。回答：</p>
<p>(a) 删除这个观测后，Age 系数大致会变多少、朝哪个方向？</p>
<p>(b) 标准化 delta-beta 是多少？算"大"吗？</p>
<p>(c) 这个观测一定是录入错误吗？如果不是，应该怎么处理？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> delta-beta 是"删除后估计的**变化量**"的近似，所以删除后 $\hat\alpha_{\text{Age}}$ 会**减少**约 0.05（因为 delta-beta 为正，意思是"包含它时估计偏高，删掉会降低"）。</p>
<p><strong>符号约定要小心</strong>：不同软件对 delta-beta 的符号定义可能相反（有的定义为"删除后减全样本"，有的是"全样本减删除后"）。R 的 `residuals(w, type="dfbeta")` 用的是前者。用之前先用一个小例子验证符号。</p>
<p><strong>(b)</strong> 标准化 delta-beta $=0.05/0.02=2.5$。这相当于"删除一个观测让系数移动 2.5 个标准误"——**相当大**。作为参照，$|标准化\ delta\text{-}beta|>1$ 就值得注意，$>2$ 通常要专门讨论。</p>
<p><strong>(c)</strong> <strong>不一定</strong>。影响大可能来自：(a) 录入错误；(b) 这个观测的协变量取值极端（杠杆高）；(c) 这个观测的生存时间与模型预测差异大（残差大）；(d) 它只是携带了别的观测没有的信息。正确做法：先核对原始记录，再做敏感性分析（删除 vs 不删除，报告两套结果），最后在讨论中说明。**不能因为影响大就默认删掉。**</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.9　形状参数齐性检验</div>
<p>某研究有 4 个治疗组，用 Weibull 模型检验 PH 假定。</p>
<p>(a) 分别拟合 4 个模型，$-2\log\hat L$ 为 45.2、38.7、41.0、36.5；合并模型（共同形状）为 165.1。算检验统计量与自由度。</p>
<p>(b) 若 $\Lambda=3.6$，结论是什么？</p>
<p>(c) 若 $\Lambda=12.4$，结论是什么？下一步怎么做？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 分开拟合之和：$45.2+38.7+41.0+36.5=161.4$。</p>
<p>$$\Lambda=165.1-161.4=3.7,\qquad \text{df}=g-1=3$$</p>
<p><strong>(b)</strong> $\chi^2_3$ 的 95% 分位数是 7.81。$3.7<7.81$，$p\approx0.30$，不显著。不能拒绝"四组形状参数相同"，PH 假定可接受。</p>
<p><strong>(c)</strong> $12.4>7.81$，$p\approx0.006$，显著。PH 假定**不成立**。下一步：(a) 找出是哪几组的形状不同（两两比较，注意多重比较校正）；(b) 考虑分层 Weibull（每组自己的基线）；(c) 考虑第 6 章的灵活参数模型（RP 或比例优势）；(d) 考虑第 11 章的非比例风险方法。**不要**在 PH 不成立时硬报一个"调整 HR"。</p>
<p><strong>自由度为什么是 3 而不是更多</strong>：合并模型用组因子吸收了尺度差异、用组×协变量交互吸收了回归系数的差异，唯一被约束的是 4 个形状参数变成 1 个，所以只损失 3 个自由度。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.10　设计一份诊断方案</div>
<p>某研究拟合了一个含 6 个协变量的 Weibull 模型，$n=400$，事件 180 个。请设计一套完整的模型检验方案，说明每一步用什么工具、看什么、发现问题怎么办。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>第一步：整体拟合</strong>。画 Cox–Snell 累积风险图（$-\log\hat S(r_C)$ vs $r_C$），看是否过原点、斜率 1。偏离 → 分布假定可能不对，换对数逻辑/对数正态重拟合，比较 AIC 与图。</p>
<p><strong>第二步：残差分布</strong>。画 $r_S$ 的直方图或 Q–Q 图，与理论分布（Gumbel/逻辑/正态）比。看尾部是否有系统偏离。</p>
<p><strong>第三步：残差 vs 协变量</strong>。把鞅残差或偏差残差对 6 个协变量逐一作图（或做平滑散点）。若某个协变量呈现系统趋势（例如 U 形），说明该变量的函数形式不对——考虑加二次项、样条或分层。</p>
<p><strong>第四步：残差 vs 时间</strong>。鞅/偏差残差对生存时间秩次作图。若呈系统趋势，说明风险形状不对——考虑第 6 章的灵活参数模型。</p>
<p><strong>第五步：分组生存函数</strong>。按风险评分分 5 组（每组 80 人），比较 $\bar S_j(t)$ 与 KM。哪一组偏离，回到第三步查该组的协变量特征。</p>
<p><strong>第六步：影响分析</strong>。画 delta-beta（每个协变量一张）、似然位移、$F_i$、$C_i$。找出前 5 个最大的，逐一删除重拟合，报告系数变化。若某个观测让关键系数变化超过 1 个标准误，在讨论中专门说明。</p>
<p><strong>第七步：PH 假定</strong>。若关心分组效应，用 7.5 节的形状参数齐性检验。若关心连续协变量，用第 11 章的方法（时变系数、Schoenfeld 残差）。</p>
<p><strong>发现问题怎么办</strong>：(a) 函数形式不对 → 加项/样条；(b) 分布不对 → 换分布或换灵活参数模型；(c) 有影响点 → 核对数据 + 敏感性分析；(d) PH 不成立 → 分层、时变系数或非 PH 模型。**不要**发现问题就删数据。</p>
</div>
</details>
</div>

---

## 英汉术语对照

| 英文 | 中文 | 说明 |
|---|---|---|
| standardised residual | 标准化残差 | $r_S$，式 (7.1) |
| Cox–Snell residual | Cox–Snell 残差 | $r_C=\hat H(t)$，式 (7.2) |
| martingale residual | 鞅残差 | $r_M=\delta-r_C$，式 (7.4) |
| deviance residual | 偏差残差 | $r_D$，式 (7.5) |
| score residual | 得分残差 | 对数似然导数的逐观测分量 |
| Schoenfeld residual | Schoenfeld 残差 | Cox 模型里的得分残差 |
| delta-beta | delta-beta | 删除一个观测对单个系数的影响，式 (7.9) |
| likelihood displacement | 似然位移 | 删除一个观测对 $-2\log L$ 的影响 |
| influential observation | 有影响的观测 | 删除后估计明显变化 |
| leverage | 杠杆 | 协变量取值的极端程度 |
| outlier | 离群点 | 与模型预测差异大 |
| cumulative hazard plot | 累积风险图 | $-\log\hat S(r_C)$ vs $r_C$ |
| probability integral transform | 概率积分变换 | 把任意连续分布变成均匀分布 |
| unit exponential | 单位指数分布 | 均值 1 的指数分布 |
| Gumbel distribution | Gumbel 分布 | Weibull 的 $\epsilon$ 分布 |
| logistic distribution | 逻辑分布 | 对数逻辑的 $\epsilon$ 分布 |
| log-logistic | 对数逻辑 | 一种 AFT 分布 |
| lognormal | 对数正态 | 一种 AFT 分布 |
| accelerated failure time (AFT) | 加速失效时间 | $\log T=\mu+\alpha'x+\sigma\epsilon$ |
| acceleration factor | 加速因子 | $\exp(-\alpha'x)$，越大生存越短 |
| time ratio | 时间比 | $\exp(\alpha'x)$ |
| risk score | 风险评分 | $\beta'x$ 或 $\alpha'x$ |
| baseline cumulative hazard | 基线累积风险 | $H_0(t)$ |
| shape parameter | 形状参数 | Weibull 的 $\gamma$ |
| scale parameter | 尺度参数 | Weibull 的 $\lambda$，AFT 的 $\sigma$ |
| proportional hazards | 比例风险 | 风险比不随时间变 |
| likelihood ratio test | 似然比检验 | $-2\log L_0-(-2\log L_1)$ |
| simulation envelope | 模拟包络 | 用模拟判断偏离是否显著 |
| sensitivity analysis | 敏感性分析 | 改变假定看结论是否稳 |
| omitted variable | 遗漏变量 | 模型里没放的协变量 |

---

## 易错点

1. **把 7.4 节正文里的"patient N"当成表 5.6 的 patient 编号。** 它是按生存时间排序后的**秩次**。按 patient 编号核对会得到完全不同的结果——我们已在 7.3 节给出三条证据。读原书时遇到"patient 1, 4, 5, 14, 26"，先看上下文用的是哪种编号。

2. **把"鞅残差之和为零"当成拟合良好的证据。** 它对任何 Weibull 拟合都成立，是代数恒等式，不是数据性质（练习 7.2）。

3. **把偏差残差的符号搞反。** 式 (7.5) 的 $r_D$ 与 $r_S$ 通常**符号相反**，因为 AFT 建立在 $\log T$ 上。不同软件的定义可能相反，用之前先验证。

4. **忘记删失观测的残差也是删失的。** 不能把 $r_C$ 当完全观测做经验分布函数，必须用 Kaplan–Meier。

5. **把 Cox–Snell 图的"点高于直线"读成"风险被高估"。** 方向正好相反：点高于直线 = 残差偏小 = 模型预测的生存时间偏长 = 风险被**低估**（练习 7.4）。

6. **把影响大当成数据错误。** 影响大只说明这个观测携带的信息多。正确做法是核对 + 敏感性分析，不是删除（练习 7.8）。

7. **用同一批数据既拟合又分组又检验，然后说"图上看不出问题，所以模型对"。** 图重合只能说明"没有发现明显问题"，不能说明"模型正确"。样本大时用分半验证。

8. **在 PH 不成立时硬报一个"调整 HR"。** 形状参数齐性检验显著时，应改用分层、时变系数或非 PH 模型，而不是继续报一个恒定 HR。

9. **把 7.5 节的检验自由度算成 $g(p+2)-1$。** 合并模型用组因子和交互项补齐了其他参数的自由度，只有形状参数被约束，所以 df $=g-1$。

10. **忽略 $-2\log L$ 的口径差异。** Collett 书里的 $-2\log L$ 与 R `survreg` 相差 $2\sum\delta_i\log t_i$。做似然比检验时这个常数在模型间**相同**（同一批数据），所以差值不受影响；但报告绝对数值时要说明口径。

11. **在 $r_C$ 很大时直接算 $1-\Phi(r_S)$ 再取对数。** 会数值下溢。用 `pnorm(..., lower.tail=FALSE, log.p=TRUE)`。

12. **把 Cox–Snell 图当成万能检验。** 它对某些偏离不敏感（例如整体尺度错了可能仍是直线），对另一些过度敏感（尾部少数点）。它只是筛查工具，要结合分组生存函数和影响分析。

---

## 复习验收清单

- [ ] 能说出参数模型检验与 Cox 模型检验的共同点与不同点；
- [ ] 能写出四种残差的定义 (7.1)、(7.2)、(7.4)、(7.5)，并说明它们之间的换算；
- [ ] 能证明 $r_C=-\log S_\epsilon(r_S)$，并说明这是概率积分变换；
- [ ] 能推导 (7.6) 的一般形式，并写出 Weibull、对数逻辑、对数正态三种分布的 $g(z)$（练习 7.3、7.5）；
- [ ] 能证明 Weibull 的鞅残差之和为零，并说明这不能作为拟合良好的证据（练习 7.2）；
- [ ] 能读懂 Cox–Snell 图：过原点斜率 1 是参照，上方/下方各说明什么（练习 7.4）；
- [ ] 能说出参数模型的 Cox–Snell 图为什么比 Cox 模型的更可信，以及它仍有哪些缺点（练习 7.6）；
- [ ] 能用风险评分分组、计算 $\bar S_j(t)$、与 KM 比较（练习 7.7）；
- [ ] 能说出 7.4 节方法的两条批评（同批数据、只看风险评分）；
- [ ] 能写出 delta-beta (7.9)、似然位移、$F_i$ (7.10)、$C_i$ (7.11)，并说清各自回答什么问题；
- [ ] 能正确解读 delta-beta 的符号与大小，知道影响大不等于数据错（练习 7.8）；
- [ ] 能用 7.5 节的方法检验形状参数齐性，并说清自由度为什么是 $g-1$（练习 7.9）；
- [ ] 能复现表 7.1 的 26 对残差、表 7.2 的三组划分、例 7.4 的四个 $-2\log L$；
- [ ] 知道原书 7.4 节的"patient N"是秩次，并能给出至少两条证据；
- [ ] 能针对一个具体研究设计完整的诊断方案（练习 7.10）；
- [ ] 能用 `code/chapter-07.R` 复现本章全部数字，并理解每一步的公式来源。

---

> **下一讲**：[第 8 章　时变变量](08-time-dependent.html) —— 当协变量随时间改变（治疗切换、复发、移植），Cox 模型怎么扩展？计数过程格式、内部/外部变量、以及"看起来像时变其实不是"的常见错误。
