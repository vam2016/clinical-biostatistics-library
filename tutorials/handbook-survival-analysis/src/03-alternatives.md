## 学习目标

本章沿原书 3.1–3.3 展开，比较可加风险、加速失效时间与删失分位数回归。读完应能：

1. 根据科学问题选择风险率差、时间比或分位数时间比。
2. 写出 Aalen 模型并手算一次累计系数更新。
3. 区分累计系数、瞬时系数、风险率差与概率差。
4. 解释常系数、模型残差和变点检验分别检验什么。
5. 区分条件、边际与因果效应，说明脆弱性带来的选择效应。
6. 对照两种 AFT 正负号约定，并转换 Weibull AFT 与 PH 参数。
7. 说明秩估计与 Buckley–James 估计处理删失的方式及边界。
8. 写出删失分位数的目标，辨认各估计方法对删失的不同条件。
9. 解释 Peng–Huang 鞅估计的递推结构与分位数可识别范围。
10. 正确阅读胃癌与透析病例，报告模型假设、效应单位及不确定性。

## 先修检查

需掌握 [第 1 章](01-cox.html) 的风险集、$N_i(t)$、$Y_i(t)$、计数过程与 martingale（鞅），以及独立删失的含义。$U_i=\min(T_i,C_i)$、$\delta_i=I(T_i\le C_i)$；下文 $\delta=1$ 始终表示事件。

**短补充**：条件分位数 $Q_T(\tau\mid z)$ 满足 $P\{T\le Q_T(\tau\mid z)\mid z\}=\tau$（连续分布）。单调变换保持分位点，所以 $Q_{\log T}=\log Q_T$。矩阵最小二乘需要风险集内设计矩阵满秩；删失减少风险集，可能使原来可估计的系数在尾部不可估计。

本讲病例数字是原书结果转述；推导、交互图与八人/360 人数据均为**教学补充或教学构造**。不以模型拟合代替因果识别。

---

## 3.1 可加风险模型

### 3.1.1 从绝对风险率差到 Aalen 估计

Cox 的 $\exp(\beta)$ 回答相对风险率；若研究问题是「相同条件下每单位时间多发生多少事件」，可加尺度更直接。含截距的向量 $X_i(t)$ 给出：

$$
\lambda_i(t)=X_i(t)^\top\beta(t),\qquad
B(t)=\int_0^t\beta(s)ds.\tag{3.1}
$$

二元 $x$ 下，$\lambda(t\mid x)=\beta_0(t)+x\beta_x(t)$。$\beta_x(t)$ 是瞬时风险率差，单位为时间的倒数；$B_x(t)$ 是累积风险差，没单位。$B_x=0.2$ 不是事件概率多 20 个百分点。固定协变量时：

$$
S(t\mid x)=\exp\{-B_0(t)-xB_x(t)\},\quad
S(t\mid1)/S(t\mid0)=e^{-B_x(t)}.
$$

负的 $\beta_x(t)$ 可以表示保护作用，但总风险率必须在目标协变量范围内非负。无约束最小二乘并不自动保证这一点；不能把负的预测风险悄悄截成零而当成原估计。

令 $\mathsf X(t)$ 的第 $i$ 行是 $Y_i(t)X_i(t)^\top$，$dN(t)$ 是各人的事件增量。由 $dN=\mathsf XdB+dM$ 作局部最小二乘：

$$
 d\widehat B(t)=\{\mathsf X(t)^\top\mathsf X(t)\}^{-1}\mathsf X(t)^\top dN(t),
 \quad\widehat B(t)=\sum_{t_j\le t}d\widehat B(t_j).
$$

**手算**：某时点风险集有四个 $x=0$、四个 $x=1$，事件发生在 $x=1$ 组。

$$
\mathsf X^\top\mathsf X=\begin{pmatrix}8&4\\4&4\end{pmatrix},\quad
\mathsf X^\top dN=\binom11,\quad d\widehat B=\binom0{1/4}.
$$

若事件发生在 $x=0$ 组，更新为 $(1/4,-1/4)^\top$。因此累计差的曲线可以上下波动；基线或个体累计风险的合法性则另须检查。在有截距和一个二元变量的饱和设计中，两组各自的累计风险恰为组内 Nelson–Aalen 估计，$\widehat B_x$ 是其差。

常见累计协方差估计是对事件影响增量 $v_j$ 求 $\sum_jv_jv_j^\top$；有簇内相依时应累加**整簇**影响后再作外积，不能仍按独立个体计算。累计估计可有 $\sqrt n$ 极限，瞬时 $\beta(t)$ 通常还要平滑微分及带宽选择，二者的推断难度不同。

原书还允许部分参数不随时间变化：

$$
\lambda_i(t)=X_i(t)^\top\beta(t)+Z_i(t)^\top\gamma.\tag{3.2}
$$

令 $\mathsf Z$ 同样含风险示性，$H=I-\mathsf X(\mathsf X^\top\mathsf X)^{-1}\mathsf X^\top$ 投影掉时变部分，则：

$$
\widehat\gamma=\left\{\int\mathsf Z^\top H\mathsf Zdt\right\}^{-1}
\int\mathsf Z^\top HdN,\tag{3.3}
$$

$$
\widehat B(t)=\int_0^t\mathsf X^-dN-\int_0^t\mathsf X^-\mathsf Zdt\,\widehat\gamma,
\quad\mathsf X^-=(\mathsf X^\top\mathsf X)^{-1}\mathsf X^\top.\tag{3.4}
$$

常系数利用整段观察时间，因此积分既含事件也含删失造成的风险集变化。Lin–Ying 模型是只有截距随时间变化、其他效应固定的特例。风险集中协变量退化时，不应靠盲目求逆继续画出「精确」尾部。

### 3.1.2 模型检验：看斜率，还是看模型剩下什么

若 $\beta_p(t)=c$，则 $B_p(t)=ct$。原书式 (3.5) 使用类似桥过程：

$$
\sqrt n\left\{\widehat B_p(t)-\frac t\tau\widehat B_p(\tau)\right\}.
$$

这是常效应的整体检验；另一问题「是否完全没有效应」检验 $B_p\equiv0$，不可混为一谈。逐点 95% 区间覆盖零，不等于全曲线检验不显著；挑一个偏离最大的时点再套逐点区间，会增加假阳性。

拟合后残差为 $\widehat M_i(t)=N_i(t)-\int_0^tY_i(s)X_i(s)^\top d\widehat B(s)$，含常参数时也减去其积分。可对预设亚组累加，或画 $\sum_iI(X_{ik}\le z)\widehat M_i(\tau)$ 检查协变量函数形式。曲线的系统偏离提示遗漏的结构，但不是自动指出是哪一个机制。

原书用乘子重抽样近似零假设波动：给每个独立个体一个随机乘子并作用于其整条影响路径；同一人的不同时点不能各抽一个独立乘子。簇数据按簇给乘子。需区分诊断图、全局检验与用同一数据反复选模型造成的选择不确定性。

### 3.1.3 发展与扩展

#### 结构、边际化与因果关系

若 $\lambda(t\mid X,Z)=\beta_0(t)+\beta_X(t)X+\beta_Z(t)Z$，则固定 $X=x$ 的边际生存为：

$$
S(t\mid x)=e^{-B_0(t)-xB_X(t)}L_{Z\mid x}\{B_Z(t)\},
\quad L_{Z\mid x}(u)=E(e^{-uZ}\mid X=x).
$$

令 $\psi_{Z\mid x}(u)=-\partial_u\log L_{Z\mid x}(u)$，对负对数生存求导得到：

$$
\lambda(t\mid x)=\beta_0(t)+x\beta_X(t)+\beta_Z(t)\psi_{Z\mid x}\{B_Z(t)\}.
$$

若 $X\perp Z$，最后一项不随 $x$，条件与边际的 $X$ 风险率差一致，这是可加尺度吸引人的性质之一。有关矩需存在，且原始风险须合法；不能无条件推广到任意相关协变量。**核对提示**：原书印刷第 54 页某行写成 $+\beta_Z+\psi$，与上述求导及随后干预公式不一致；这里给出乘积形式与理由。

作者讨论结构方程、干预与中介。教学上必须补上：从条件关联到 $do(X=x)$ 需要一致性、可交换性、正值性及适当删失条件。把中介放进可加回归并不自动识别直接/间接效应；受处理影响的混杂、暴露后选择等须另行处理。

#### 成簇事件与脆弱性

乘法脆弱性 $V$ 乘在可加风险外侧时，若 $V\sim Ga(1/\theta,1/\theta)$，给定协变量的单个个体生存为 $(1+\theta A_x(t))^{-1/\theta}$，边际风险为：

$$
\lambda_m(t\mid x)=\frac{\lambda_c(t\mid x,V=1)}{1+\theta A_x(t)}.
$$

高风险个体较早失效，存活者中的脆弱性组成改变，因此边际上未必仍是同一可加结构。共享 $V$ 的簇若已有多人的事件记录，条件于**整个簇历史**的脆弱性后验还依赖全部事件数与暴露量；不能只用一个人的上述边际式。

另一结构是在风险率上加均值为零的簇效应，也需限制总风险非负。随机效应建模描述簇内联合分布；稳健方差的边际模型主要修正推断，两者的估计目标不同。

#### 变点模型

原书式 (3.11) 是：

$$
\lambda(t\mid x)=\beta_0(t)+x\{\gamma_1+\gamma_2I(t>\vartheta)\}.
$$

变点前风险率差 $\gamma_1$，后为 $\gamma_1+\gamma_2$。检验 $\gamma_2=0$ 时，$\vartheta$ 在零假设下没有定义，常规「多一个参数，用一自由度卡方」不成立；需要适当的扫描统计量与重抽样或专门理论。根据图选变点后再当预先指定时点，低估了选择的不确定性。

#### 高维、筛选与惩罚

Lin–Ying 的估计具有二次损失 $\gamma^\top A\gamma-2\gamma^\top b$ 的结构（原书式 (3.12)）。加 Lasso 或 Ridge 惩罚可以处理多变量；它是可加风险的估计准则，不是 Cox 部分似然。变量筛选、惩罚调参和任何缺失处理都应置于训练折内部，避免信息泄漏。预测有效不等于所选变量的普通 Wald $p$ 值有效。

#### Cox–Aalen 及模型比较

混合结构 $\lambda(t\mid X,Z)=\{X^\top\beta(t)\}\exp(Z^\top\gamma)$ 可让某些因素作用在可加尺度，另一些在乘法尺度。它要求可加部分在目标范围内非负。普通 Cox 与普通可加模型通常不嵌套，不宜直接相减其不同准则当标准似然比；可借助包容模型、残差、预测表现与研究问题比较。

#### 胃癌例子：交叉生存曲线的效应方向

**原书结果**：胃癌随机试验的生存曲线交叉，PH 诊断提示明显偏离，所报整体检验 $p<0.001$。可加变点拟合为 $\widehat\vartheta=315$ 天、$\widehat\gamma_1=0.00175$/天、$\widehat\gamma_2=-0.00255$/天。因此早期风险率差为正，后期为 $-0.00080$/天；累计差为：

$$
\widehat B_x(t)=0.00175t-0.00255(t-315)_+.
$$

315 天时累计差约 0.5513；晚期风险率已较低，累计差仍可能为正。按这条折线外推，约 1004 天才回到零。瞬时作用转向与累计生存曲线追平不是同一时刻。外推仅是模型代数，不保证该远期有足够观察。

原书附近文字对早晚期作用方向的描述有不一致；本讲按上述系数、事件风险的定义与编码解释，$x=1$ 组早期风险更高、后期更低。不把 $e^{0.00175}$ 当 HR。

```html
<div class="viz" id="c3-change" data-viz><div class="viz-head"><p class="viz-title">交互 3.1 · 风险率差何时转向，累计差何时归零？</p><p class="viz-sub">教学敏感性图。固定原书报告的前后斜率，改变变点；只有 315 天设置对应原书的参数组合。蓝线为累计差，橙虚线标变点。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c3-theta">变点（天）<output id="c3-theta-out">315</output></label><input id="c3-theta" type="range" min="100" max="500" step="5" value="315"></div></div><div id="c3-change-plot"></div><div class="viz-readout" id="c3-change-readout" aria-live="polite"></div></div></div>
```

```html
<figure class="original-figure"><img src="assets/figures/page_71_chart_3.jpg" alt="原书图 3.2 右图：胃癌累计效应及逐点区间"><figcaption>原书图 3.2 右图：累计效应、逐点区间与变点拟合。曲线斜率对应瞬时作用；局部区间不承担全局覆盖保证。</figcaption></figure>
```

## 3.2 加速失效时间模型

### 3.2.1 为什么先把正负号说清楚

原书这一节采用：

$$
S(t\mid z)=S_0(te^{z^\top\beta}).\tag{3.13}
$$

$$
\log T=-z^\top\beta+\epsilon.\tag{3.14}
$$

本讲代码及许多软件常写 $\log T=a+z^\top b+\sigma\epsilon$。两者 $b=-\beta$。在加号约定下，$e^{b_k}$ 是协变量增加一单位后的**时间比**，所有分位点共享该倍数。原书 3.3 的分位数式改用加号，不能把 3.2 的负号原封不动带过去。

| 加号约定 $b$ | 原书 3.2 的 $\beta$ | 时间比 | 生存解释 |
|---|---|---|---|
| $+\log2$ | $-\log2$ | 2 | 分位数时间延长到两倍 |
| $-\log2$ | $+\log2$ | 1/2 | 分位数时间缩短一半 |

加号约定下 $S(t\mid z)=S_0(te^{-z^\top b})$，$\lambda(t\mid z)=e^{-z^\top b}\lambda_0(te^{-z^\top b})$。一般不产生常 HR。**时间比不是平均生存时间差**；均值若存在也受基线分布影响，若不存在就不能谈均值的倍数。

时间依赖协变量的结构需用运行时钟，例如原书负号约定下 $\int_0^t\exp\{Z(s)^\top\beta\}ds$。把随访末的协变量填进 $te^{Z(t)^\top\beta}$ 通常不是同一模型；还要明确协变量是外生还是事件过程所影响的内部变量。

### 3.2.2 参数模型：Weibull 是 PH 与 AFT 的交集

若 $S_0(t)=\exp\{-(t/a)^k\}$，在加号 AFT 约定下：

$$
S(t\mid z)=\exp\{-(t/a)^ke^{-kz^\top b}\},\quad
\beta_{PH}=-kb.
$$

$\log T$ 的极值误差给 Weibull；正态误差给 log-normal，logistic 误差给 log-logistic。后三者的风险形状及尾部不同，不能因为图上拟合相近就把系数当 HR。

R 的 `survreg(..., dist="weibull")` 中 `scale` 为 $\sigma=1/k$，不是 `rweibull` 的 shape，也不是时间尺度 $a$；截距为 $\log a$。这一转换依据 [survival 官方说明](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/survreg.html)。

```html
<div class="viz" id="c3-aft" data-viz><div class="viz-head"><p class="viz-title">交互 3.2 · 同一个 AFT 系数，在两种约定下是什么符号？</p><p class="viz-sub">教学 Weibull：基线尺度 4、shape=1.4。蓝线 x=0，橙线 x=1；控制的是加号约定 b。此处 HR 恒定是 Weibull 的特殊性质。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c3-b">加号 AFT 系数 b <output id="c3-b-out">0.45</output></label><input id="c3-b" type="range" min="-0.8" max="0.8" step="0.05" value="0.45"></div></div><div id="c3-aft-plot"></div><div class="viz-readout" id="c3-aft-readout" aria-live="polite"></div></div></div>
```

### 3.2.3 半参数秩估计与 Gehan 损失

不想指定整个误差分布时，令 $e_i(b)=\log U_i-z_i^\top b$。在正确 $b$ 下，这些是共同误差尺度上的右删失记录。每次改变 $b$，残差排序和风险集都改变，不能先用原始时间排好风险集再一直复用。

秩估计比较发生事件者的协变量与其**残差风险集**平均协变量：

$$
U_W(b)=\sum_i\delta_i W\{e_i(b),b\}
\left[z_i-\frac{\sum_jI\{e_j(b)\ge e_i(b)\}z_j}
{\sum_jI\{e_j(b)\ge e_i(b)\}}\right].
$$

log-rank 权重为 1，Gehan 权重与残差风险集人数成比例。理论最优权重涉及未知基线风险及导数，实际很难直接获得。得分不连续，未必有精确零点；Gehan 估计可最小化凸的成对损失：

$$
\sum_{i,j}\delta_i\{e_j(b)-e_i(b)\}_+.
$$

这里写的是加号约定；若改回原书的负号，就要同步改变残差。秩方法仍需独立个体、适当条件独立删失和误差模型；半参数不意味着对所有删失机制稳健。

### 3.2.4 Buckley–James：补的是尾部条件期望

若没有删失，最小二乘对 $\log T$ 回归即可。删失者只知道误差 $\epsilon_i>e_i(b)$，Buckley–James 在当前 $b$ 下估计残差分布，再用：

$$
\widetilde y_i(b)=\delta_i\log U_i+(1-\delta_i)
\left[z_i^\top b+E\{\epsilon\mid\epsilon>e_i(b)\}\right]
$$

代替未观测的 $\log T_i$，更新回归并迭代。残差分布常以 Kaplan–Meier 估计；截距可通过误差中心约束处理。**补的是给定超过删失阈值的期望，不是把删失时间当真实事件时间**。

最大残差若仍被删失，尾部均值可能不可识别，需要明确尾部约束或限制目标。不同起点、迭代稳定性与方差估计也需检查。只删除删失者再做 OLS 会选择性保留较早事件，不是 Buckley–James。

### 3.2.5 更广的加速模型

原书讨论 $\lambda(t\mid z)=\lambda_0(te^{z^\top\beta_1})e^{z^\top\beta_2}$：$\beta_1=0$ 为 PH，$\beta_1=\beta_2$ 为本节负号 AFT，$\beta_2=0$ 为 accelerated hazards。对同一数据放宽结构可以诊断 PH/AFT 是否过强，但参数可识别性、复杂度与推断须随之检查；并非模型越大越能解释。

## 3.3 分位数回归

### 3.3.1 目标与全局、局部模型

以含截距的 $\widetilde z$ 写：

$$
Q_{\log T}(\tau\mid z)=\widetilde z^\top b(\tau),\qquad
Q_T(\tau\mid z)=\exp\{\widetilde z^\top b(\tau)\}.\tag{3.25}
$$

对一个二元变量，$e^{b_x(\tau)}$ 是两组同一条件分位点的时间比。它既不是 HR，也不表示「处于某个生存排名的那个人」的处理效应。没有个体反事实秩保持等强假设，不能用群体分位数差回答同一个人的获益。

全局模型在一段分位数上同时成立；局部模型只在指定 $\tau$ 附近成立。AFT 是斜率不随 $\tau$ 变的特例，截距仍可随 $\tau$ 变。$b_x(\tau)$ 随分位点变化也不等于 $\beta_x(t)$ 随随访时间变化，两条横轴与估计目标不同。

同一个 $z$ 的分位数必须随 $\tau$ 非递减；不同组的分位数曲线相交可以反映真实分布相交。删失会限制可估计的上分位数，不能因为软件能输出数字就报告没有数据支持的 0.9 分位点。

```html
<div class="viz" id="c3-quantile" data-viz><div class="viz-head"><p class="viz-title">交互 3.3 · 时间比可以随分位点改变</p><p class="viz-sub">教学分布：两组都是 Weibull，但 log 分位数的尺度差为 κ。蓝线为常斜率 AFT 对照 b=0.3，橙线为 b(τ)=0.3+κ log[-log(1-τ)]；不是透析数据拟合。</p></div><div class="viz-body"><div class="viz-controls"><div class="ctl"><label for="c3-kappa">误差尺度差 κ <output id="c3-kappa-out">0.20</output></label><input id="c3-kappa" type="range" min="-0.3" max="0.3" step="0.02" value="0.2"></div></div><div id="c3-quantile-plot"></div><div class="viz-readout" id="c3-quantile-readout" aria-live="polite"></div></div></div>
```

### 3.3.2 Powell：固定且对所有人已知的删失界限

check 损失 $\rho_\tau(u)=u\{\tau-I(u<0)\}$ 的非删失版本产生普通分位数回归。Powell 的删失版本比较 $\log U_i$ 与 $\min\{\widetilde z_i^\top b,\log C_i\}$，最小化其 check 损失。关键是每个人的删失界限都已知，包括事件先发生者。

这不是一般随机右删失记录天然提供的信息。若事件者只记录了 $U=T$，不知道其潜在 $C$，不能把 $U$ 填成 $C$。目标函数可能非凸、有局部解，应说明初始化和优化策略。

### 3.3.3 独立删失与逆概率权重

原书这里先作较强条件 $C\perp T$ 且 $C\perp Z$，用删失生存 $G_C(t)=P(C\ge t)$。一个估计方程（式 (3.26)）利用 $I\{U>q_\tau(z)\}/G_C(q_\tau(z))$ 恢复生存概率 $1-\tau$；另一个（式 (3.27)）利用可见事件：

$$
\sum_i\widetilde z_i\left[
\frac{\delta_i I\{\log U_i\le\widetilde z_i^\top b\}}{\widehat G_C(U_i-)}-\tau\right]=0.
$$

由 $E\{\delta f(T,Z)/G_C(T-)\}=E\{f(T,Z)\}$ 理解权重。删失分布可用交换事件/删失角色的 KM 估计，并须处理并列时点的左极限口径。目标范围必须满足 $G_C>0$，很小的分母会放大方差。

若仅有 $C\perp T\mid Z$，应采用适当的条件删失分布或允许条件删失的方法；边际 KM 权重一般不再有效。给所有观察时间直接跑普通 `rq`，或只留下事件者跑 `rq`，都没有解决随机删失。

### 3.3.4 自洽与鞅两条路线

#### 自洽：把删失个体的概率质量放到其后面

删失者在 $C_i$ 之前不可能发生事件，但其概率质量并未消失。自洽法依当前模型，把该质量分配到超过 $C_i$ 的分位点；从低分位点向高分位点递推，通过加权 check 损失更新估计。权重依赖已估计的低分位数，故需要全局结构或足够的前序模型条件，不能把每个分位点完全独立拟合。

递推起点的 $\exp\{q(0)\}=0$ 是非负、下端点为零的时间分布的极限，不是说有限的 log 分位数系数等于零。若研究时间有正的下端点，应调整边界；$\log0$ 也不是可直接输入计算机的数值。

#### Peng–Huang：把时间变换到分位数时钟

记 $H(\tau)=-\log(1-\tau)$，$q_i(\tau)=\widetilde z_i^\top b(\tau)$ 是 **log 时间**阈值，$N_i(v)=I(\log U_i\le v,\delta_i=1)$。原书式 (3.35) 的结构为：

$$
\frac1n\sum_i\widetilde z_i\left[
N_i\{q_i(\tau)\}-\int_0^\tau I\{\log U_i\ge q_i(u)\}dH(u)
\right]\approx0.
$$

第一项为观察到的累计事件，第二项为分位数时钟下的预测累计事件；在低分位点网格的解上继续递推。这里的 PH 缩写若出现，是 **Peng–Huang**，与 proportional hazards 不同。输入 $N$ 的阈值必须同为 log 时间；不可再取一次指数却仍与 $\log U$ 比较。

自洽与鞅法在相应条件下有紧密渐近联系，有限样本的解不必完全相同。对上端点、网格间隔、不可估计分位点及解的单调性都应诊断。`quantreg::crq` 支持不同删失算法，具体方法必须显式指定，见 [quantreg 官方手册的 crq](https://www.stat.ethz.ch/CRAN/web/packages/quantreg/refman/quantreg.html#crq)。

### 3.3.5 推断与整体效应

分位数估计的 sandwich 涉及条件密度或导数，直接估计可能不稳定；原书讨论逆校准、扰动与 bootstrap，以回避部分平滑步骤。独立个体应整人重抽样，簇数据按整簇重抽样；有重复记录时不能把行当独立人。

逐点 $b_x(\tau)=0$、全区间无效应、斜率是否恒定，是三个不同检验。使用整条估计路径的整体统计量时，重抽样也要重估整条路径；不能把多个逐点检验当成已校正的全局结论。

若概括 $[l,u]$ 上作用，$\int_l^u b_x(\tau)d\tau$ 为积分效应；真正的平均系数需再除以 $u-l$。原书用「average effect」时应核对归一化口径，不能将不同区间的未归一化积分直接比较。先平均系数后取指数也不等于平均时间比。

### 3.3.6 扩展与边界

原书介绍左删失、左截断及竞争风险等方向。左截断表示只有活到进入时点才能进入样本，必须调整风险集或似然；不是把进入前时间当普通无事件观察。竞争事件会改变目标：全因生存分位数、潜在原因特异时间分位数与累积发生函数分位点不同，不能无条件将另一原因删失后称为同一目标。

### 3.3.7 透析研究：平均与分位数特异效应

**原书结果**：191 名透析患者，分析死亡时间；AGE、FISHH（第一年鱼类食用情况）、BHDPD（基线透析方式）、BLEGS（不宁腿）、HIEDU（教育）和 BLACK 为协变量。原书表 3.1 的部分 AFT 结果采用加号 log 时间约定：

| 变量 | Gehan 系数（SE） | log-rank 系数（SE） | Gehan 的时间比解释 |
|---|---|---|---|
| AGE | -0.031（0.005） | -0.035（0.004） | 年龄增加 10 单位：$e^{-0.31}=0.733$ |
| FISHH | 0.402（0.139） | 0.485（0.128） | 对应编码差的时间比 1.495 |
| BHDPD | -0.505（0.156） | -0.473（0.136） | 约 0.604，需核对方式编码 |
| BLEGS | -0.340（0.166） | -0.173（0.145） | 估计及显著性依方法而变 |
| HIEDU | -0.352（0.133） | -0.364（0.161） | 不能将系数方向当教育的因果效应 |
| BLACK | 0.640（0.144） | 0.591（0.138） | 条件关联，不能作生物本质解释 |

**核对提示**：PDF 表 3.1 的 least-squares 列将 AGE、HIEDU 分别印为正的 0.033、0.335，与另两列和表 3.2 的方向冲突。现有书内材料不足以确定应如何改正，故不据此列制造「复现值」，也不把正号悄悄改掉。

原书表 3.2 的分位数概括系数为 AGE -0.030、FISHH 0.327、BHDPD -0.489、BLEGS -0.369、HIEDU -0.350、BLACK 0.654。图 3.3 在约 $\tau=0.1$–0.6 展示各系数；BLEGS 在低分位点更负，随后趋近零，提示 AFT 的共同时间倍数可能过于简单。分位数处估计不确定性也在变化。

```html
<figure class="original-figure"><img src="assets/figures/page_84_chart_5.jpg" alt="原书图 3.3：BLEGS 系数随分位点变化"><figcaption>原书图 3.3 的 BLEGS 子图：低分位点的负系数逐渐趋近零，虚线为逐点区间。</figcaption></figure>
```

需审查第一年饮食测量相对生存起点的位置：若使用未来才获知的信息预测基线起算的生存，会引入时间对齐与选择问题。原书观察性关联不是「建议吃鱼即可延长寿命」的干预结论。

## 案例：从八人手算到可复算模型

### 八人数据的 Aalen 累计差

复用 [八人教学数据](data/tiny-cohort.csv)，事件时点 2、4、5、7、8。每次使用当时完整风险集，所得：

| 时间 | $d\widehat B_0$ | $d\widehat B_x$ | $\widehat B_x$ | 累计差 SE |
|---|---|---|---|---|
| 2 | 0 | 0.2500 | 0.2500 | 0.2500 |
| 4 | 0.3333 | -0.3333 | -0.0833 | 0.4167 |
| 5 | 0 | 0.3333 | 0.2500 | 0.5336 |
| 7 | 0.5000 | -0.5000 | -0.2500 | 0.7312 |
| 8 | 0 | 1.0000 | 0.7500 | 1.2388 |

末期每组风险人数很少，系数跳跃与标准误变大，这是信息量不足的真实表现。8 天时 $\widehat H_0=5/6$、$\widehat H_1=19/12$，二者差为 3/4。不能将其当成原书胃癌研究。

### 360 人 Weibull AFT 模拟

教学机制为 $T=4E^{1/1.4}e^{0.45x-0.25z}$，$E\sim Exp(1)$，$x$ 为二元、$z$ 标准正态；独立指数删失与 8 单位行政截止。固定随机种子后有 232 个事件，删失比例 35.56%。这是已知 AFT 真值的比较练习。

**本次实际运行**：Weibull AFT 估计 $\widehat b_x=0.52426$、$\widehat b_z=-0.31122$，`scale=0.73472`、shape=1.36107，时间比为 1.68921、0.73256；等价 Weibull PH 系数为 -0.71355、0.42359。

Peng–Huang 在 0.25、0.50 分位点给出 $x$ 系数 0.36267、0.65764，$z$ 系数 -0.22110、-0.28148。生成机制的真实斜率虽恒定，有限样本估计仍会波动；不能只凭两点差异就宣称拒绝 AFT。

```r
library(survival)
library(quantreg)
d <- read.csv("data/ch03-aft-teaching.csv")
aft <- survreg(Surv(time,event) ~ x+z, data=d, dist="weibull")
qr <- crq(Surv(log(time),event) ~ x+z, data=d,
          method="PengHuang", taus=seq(.05,.7,.01))
coef(qr, taus=c(.25,.5))
exp(coef(aft)[-1])      # 时间比
-coef(aft)[-1]/aft$scale # 同一 Weibull 分布的 PH 系数
```

完整 [R 脚本](code/chapter-03.R)、[实际输出](code/chapter-03-results.txt)、[模拟数据](data/ch03-aft-teaching.csv)、[Aalen 逐事件结果](data/ch03-aalen.csv)。运行环境 R 4.6.0、survival 3.8.6、quantreg 6.1。Aalen 为明确实现的局部最小二乘，本机未安装 timereg，未声称运行该包。代码未重拟合胃癌或透析原始病例，也未计算本模拟的整体分位数检验。

## 练习与答案

```html
<div class="exercise"><div class="ex-num">练习 3.1 · 三种尺度</div><p>可加系数 0.02/年、AFT 加号系数 log(1.5)、中位数系数 log(1.5)，分别怎样解释？</p><details><summary>展开答案</summary><div><p>可加：目标条件下瞬时风险率每年多 0.02，并非年事件概率多 2%。AFT：所有条件分位时间乘 1.5。中位数回归：仅条件中位数乘 1.5，其他分位点未必同倍数。后两者均不是 HR。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习 3.2 · 一次 Aalen 更新</div><p>风险集中 x=0 有 3 人、x=1 有 2 人。x=0 发生一个事件，累计截距和累计差各更新多少？</p><details><summary>展开答案</summary><div><p>组 0 的 Nelson–Aalen 增量 1/3，组 1 为零，因此截距加 1/3，差系数减 1/3。风险集必须包含恰在该时点前仍在观察者；事后删失不应提前移除。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习 3.3 · 斜率与累计差</div><p>胃癌模型在 500 天时瞬时风险率差和累计差各是多少？可说此时 x=1 的生存概率已经更高吗？</p><details><summary>展开答案</summary><div><p>瞬时差为 -0.0008/天。累计差为 0.00175×500−0.00255×185=0.40325，仍为正。固定二元加性结构下 S1/S0=exp(-0.40325)，约 0.668，尚未追平。较低的当前风险不抹去过去累计的不利作用。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习 3.4 · AFT 符号与 Weibull</div><p>软件加号系数 b=0.4、scale=0.8。时间比、原书 3.2 的系数和等价 Weibull PH 系数是什么？</p><details><summary>展开答案</summary><div><p>时间比 exp(0.4)=1.492；原书负号约定 β=-0.4；shape=1/0.8=1.25，PH 系数 -0.4/0.8=-0.5，HR=0.607。最后的常 HR 依赖 Weibull 假设。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习 3.5 · 删失尾部反例</div><p>最大残差被删失，有人建议 Buckley–James 把该人的剩余寿命设为零。错在哪里？</p><details><summary>展开答案</summary><div><p>已知真实 log 时间超过阈值，剩余误差的条件期望不能因此设零；未观察的尾部可能使均值不可识别。应明确尾部约束、限制可估计范围或改用不依赖该尾均值的目标，并作敏感性分析。无信息不等于剩余寿命为零。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习 3.6 · 权重条件</div><p>删失时间由年龄决定，给定年龄后与事件独立。可以用全样本边际删失 KM 给所有年龄相同权重吗？</p><details><summary>展开答案</summary><div><p>通常不可以。只有条件独立，边际删失分布不足以恢复每个条件下的缺失事件；需正确的条件删失模型或允许该机制的删失分位数方法，并检查目标范围内观察概率为正。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习 3.7 · 两种变化不是一回事</div><p>发现 b(0.2)=-0.5、b(0.6)=0。能否说治疗在早期有害、晚期无效？</p><details><summary>展开答案</summary><div><p>不能。这里是不同条件分位点的 log 时间比：0.2 分位时间更短，0.6 分位时间近似相同。横轴不是随访时间，不直接给瞬时风险的早晚效应。还需不确定性与整体检验，且若非随机/可识别的因果设计，只能解释条件关联。</p></div></details></div>
<div class="exercise"><div class="ex-num">练习 3.8 · 审阅一个分析方案</div><p>对每条住院记录独立 bootstrap、报告 20 个分位点的逐点 p 值，再选显著点宣称整体有效；同时把事件者 U 当作 Powell 删失界限。指出至少三处问题。</p><details><summary>展开答案</summary><div><p>同一个人的记录相依，应整人或按设计整簇重抽样；多点选择后的结论需整体检验或多重性处理；Powell 需要所有人的真实删失界限，事件时间 U 不是其潜在 C；还应检查目标分位数可识别、曲线单调性与删失条件。</p></div></details></div>
```

## 英汉术语

| 中文 | English | 关键区分 |
|---|---|---|
| 可加风险 | additive hazards | 系数在风险率差尺度 |
| 累计回归系数 | cumulative regression coefficient | 瞬时系数的积分 |
| 局部最小二乘 | local least squares | 在风险集内求事件增量 |
| 常系数检验 | test of time-constant effect | 不等于零效应检验 |
| 乘子重抽样 | multiplier resampling | 保留个体整条过程 |
| 边际化 | marginalization | 积掉其他变量，可能改变结构 |
| 脆弱性 | frailty | 未观察异质性/共享相依 |
| 变点 | change point | 零假设下可能不可识别 |
| 加速失效时间 | accelerated failure time | 作用于时间倍数 |
| 时间比 | time ratio | 不是风险比 |
| Gehan 估计 | Gehan rank estimator | 成对凸损失对应权重 |
| Buckley–James 估计 | Buckley–James estimator | 删失残差的条件尾均值 |
| 条件分位数 | conditional quantile | 同一协变量条件下的分布位置 |
| check 损失 | check loss | 非对称绝对损失 |
| 逆删失概率权重 | inverse probability of censoring weighting | 需观察概率和独立性条件 |
| 自洽 | self-consistency | 依当前分布重新分配删失质量 |
| 分位数过程 | quantile regression process | 整段分位点的系数路径 |
| 左截断 | left truncation | 进入样本依赖活到进入时点 |

## 易错点

- **把累计差当概率差**：$B_x$ 在指数内作用，需结合基线计算概率。
- **忘记总风险非负**：负的效应合理，负的总风险不合法；检查协变量支持和预测范围。
- **把模型正负号靠记忆解释**：先写 $\log T=+zb$ 还是 $-z\beta$，再转换时间比。
- **把删失者删掉就跑普通回归**：可见事件不是总体的随机子样本。
- **对所有方法只写「独立删失」**：Powell 已知界限、边际 IPCW 与条件删失的要求不同。
- **把分位点当个体类型或随访时间**：群体分位数不是可观测反事实的个人排名。
- **把不同模型的系数显著性差异当效应差异检验**：需直接比较目标与其联合不确定性。
- **自动修正原书表格符号**：书内不一致应保留证据边界，不凭期望填结果。

## 复习清单

- [ ] 能说明三种模型分别回答什么问题。
- [ ] 能区分 $\beta_x(t)$、$B_x(t)$ 和事件概率差。
- [ ] 能手算二元风险集的一次 Aalen 更新。
- [ ] 能解释风险集退化与尾部不稳定。
- [ ] 能区别零效应、常效应及模型残差检验。
- [ ] 能解释边际可加性保持的条件与因果识别的额外条件。
- [ ] 能说明乘法脆弱性如何改变边际风险。
- [ ] 能解释未知变点的非正则性。
- [ ] 能对照两种 AFT 符号约定。
- [ ] 能由 survreg scale 转换 Weibull shape 和 PH 系数。
- [ ] 能说明 Gehan 风险集为何依赖待估参数。
- [ ] 能说明 Buckley–James 尾均值何时不可识别。
- [ ] 能比较 Powell、IPCW、自洽、Peng–Huang 的条件。
- [ ] 能写出分位数时钟与累计事件的鞅平衡。
- [ ] 能区分分位点变化与时间变化。
- [ ] 能为相依数据选正确的重抽样单位。
- [ ] 能阅读透析病例而不作无依据因果解释。
- [ ] 能独立重跑教学脚本并解释与真值的有限样本差异。

## 对照阅读与依据

原书真实第 3 章，作者 Torben Martinussen、Limin Peng，印刷页 49–75，对应 PDF 物理页 64–90、译本 `chapter11.html`。已完整阅读中英正文与参考文献，并回查 PDF 的关键估计式、胃癌参数及表 3.1–3.2；印刷页与 PDF 物理页在此明确区分。原书研究数据未重新取得，病例数字为转述。软件参数含义依据上述官方文档；其余解释与反例为教学补充。

> **下一讲**：[第 4 章　变换模型](04-transformation.html) —— 用统一的累计风险变换连接 PH、比例优势与联合模型。
