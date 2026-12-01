# 第 4 章　Cox 模型的检验

## 学习目标

读完这一讲，你应该能够：

1. 说清"模型检验"在生存分析里查的是哪三件事：**整体拟合**、**强影响观测**、**比例风险假定**，以及它们各自对应哪类残差；
2. 写出 Cox-Snell 残差 $r_{Ci}=\exp(\hat{\boldsymbol\beta}'\boldsymbol x_i)\hat H_0(t_i)$，并从概率积分变换证明：模型正确时它近似服从均值为 1 的指数分布；
3. 写出两种修正 Cox-Snell 残差（删失加 1、删失加 $\log 2$），说明它们各自修正的是什么；
4. 写出鞅残差 $r_{Mi}=\delta_i-r_{Ci}$ 与偏差残差 $r_{Di}$，解释为什么鞅残差落在 $(-\infty,1]$、为什么偏差残差更对称；
5. 写出 Schoenfeld 残差 $r_{Sji}=\delta_i(x_{ji}-\hat a_{ji})$ 与 $\hat a_{ji}$ 的定义，说明它为什么只在事件时刻有定义、为什么对 Sex 会出现一连串 0；
6. 写出得分残差 $r_{Uji}$，理解它是"第 $i$ 个观测对得分函数的贡献"，因而可用来近似删除该观测后 $\hat\beta$ 的变化；
7. 用 Cox-Snell 残差的累积风险图判断整体拟合，并说明这张图为什么**不敏感**、为什么空模型下必然是一条 $y=x$ 直线；
8. 用偏差残差对风险评分的散点图识别拟合不佳的个体；
9. 用空模型的鞅残差对协变量作图（加 LOWESS）检查函数形式，判断该用 $X$、$\log X$ 还是二次项；
10. 计算 delta-beta、近似似然位移 $LD_i$ 与 $|l_{\max}|_i$，区分"影响单个参数"与"影响整组参数"，并说明发现强影响点后应当怎么办；
11. 画对数累积风险图，理解"曲线平行 $\iff$ 比例风险"；
12. 用缩放 Schoenfeld 残差图与 Grambsch–Therneau 检验（式 4.19、4.20）检验比例风险，并解释**本书的公式与 R 的 `cox.zph` 为什么给出不同的数**；
13. 用"协变量 × 时间"的时变变量（式 4.21–4.23）做比例风险检验，并说明为什么不能直接用观测生存时间构造这个乘积。

## 先修检查

- 第 1 讲：风险函数、累积风险 $H(t)=-\log S(t)$、$S(t)=\exp\{-H(t)\}$、删失指示 $\delta_i$；
- 第 2 讲：Kaplan-Meier、Greenwood 方差、log-rank；
- 第 3 讲：Cox 模型 (3.3)、偏似然 (3.4)、得分向量与观测信息矩阵、方差–协方差矩阵 $\mathrm{var}(\hat{\boldsymbol\beta})$、基线累积风险的 Nelson–Aalen 型估计 (3.29)；
- 线性回归里的残差、杠杆值、Cook 距离——本章是它们在 Cox 模型中的对应物，但**不能照搬**；
- 矩阵求逆、二次型 $\boldsymbol u'\boldsymbol V\boldsymbol u$、$\chi^2$ 分布。

---

## 4.1 残差：模型拟合好了，然后呢

第 3 章做完，你手上有一个模型：若干 $\hat\beta_j$、标准误、$-2\log\hat L$、几张生存曲线。接下来的问题不是"系数显著吗"，而是：

> **这个模型配得上这份数据吗？**

这个问题要拆成三问，本章按这个顺序回答：

| 问题 | 诊断工具 | 本节位置 |
|---|---|---|
| 整体拟合好不好？有没有系统性的偏离？ | Cox-Snell 残差、鞅/偏差残差、鞅残差对协变量 | 4.1–4.2 |
| 有没有一两个观测在"绑架"结果？ | delta-beta、似然位移、$l_{\max}$ | 4.3 |
| 比例风险假定成立吗？ | 对数累积风险图、Schoenfeld 残差、GT 检验、时变变量 | 4.4 |

> **作者的观点**：Collett 在 4.2 节开头特别提醒，线性回归里那套"残差对拟合值作图"的经验**不能直接搬过来**。即使拟合的是正确模型，Cox 模型的残差对生存时间（或其秩）作图也常常呈现明显的规律性图案。原因是残差与生存时间通过 $\hat H_0(t_i)$ 绑在一起，而 $\hat H_0$ 本身是估计出来的。所以本章只推荐少数几张真正有用的图，而不是把所有线性回归的诊断图都翻译一遍。

### 4.1.1 Cox-Snell 残差

设第 $i$ 个个体的拟合风险函数为 $\hat h_i(t)=\exp(\hat{\boldsymbol\beta}'\boldsymbol x_i)\hat h_0(t)$。**Cox-Snell 残差**定义为

$$
r_{Ci}=\exp(\hat{\boldsymbol\beta}'\boldsymbol x_i)\,\hat H_0(t_i) \tag{4.1}
$$

也就是"用拟合模型算出的、该个体到 $t_i$ 为止的累积风险"。

它为什么叫"残差"？因为如果模型完全正确、参数已知，那么

$$
H_i(T_i)=\int_0^{T_i}h_i(u)\,\mathrm du
$$

作为随机变量服从**均值为 1 的指数分布**。这不是巧合，而是概率积分变换（PIT）的直接推论。设 $T$ 的生存函数为 $S(t)$，令 $Y=-\log S(T)$，则对 $y\geqslant 0$

$$
\mathrm{P}(Y>y)=\mathrm{P}\{-\log S(T)>y\}=\mathrm{P}\{S(T)<e^{-y}\}=\mathrm{P}\{T>S^{-1}(e^{-y})\}=e^{-y}
$$

最后一步用了 $S\{S^{-1}(u)\}=u$。所以 $Y$ 服从 $\mathrm{Exp}(1)$，密度 $f_Y(y)=e^{-y}$、均值与方差都为 1。

把 $T$ 换成 $T_i$、把 $H_i$ 换成它的估计 $\hat H_i(t_i)=\exp(\hat{\boldsymbol\beta}'\boldsymbol x_i)\hat H_0(t_i)$，就得到 $r_{Ci}$。于是：

> **核心结论**：若模型正确，$r_{C1},\dots,r_{Cn}$ 近似是来自 $\mathrm{Exp}(1)$ 的一个样本。删失个体的 $r_{Ci}$ 也视为删失观测（因为 $T_i$ 被删失，$H_i(T_i)$ 也被删失）。

这个"近似"有两个折扣，必须记住：

1. $\boldsymbol\beta$ 和 $H_0$ 都是估计的，代入估计值后分布**不再精确**是 $\mathrm{Exp}(1)$，其精确分布未知；
2. 小样本下偏差很大。Lagakos (1981) 证明 $n=3$ 时 Cox-Snell 残差的分布与 $\mathrm{Exp}(1)$ 样本"相当不同"。

> **术语提醒**：Cox-Snell 残差不是"观测减期望"那种残差。它的量纲是**累积风险**，取值非负、右偏、均值约 1。看到有人把它当作"标准化残差"去和 $\pm2$ 比较，那是用错了。

### 4.1.2 修正的 Cox-Snell 残差

Cox-Snell 残差有个技术麻烦：删失观测的 $r_{Ci}$ 系统性偏小，因为 $H_i(T_i)$ 在删失处被截断了。两种修正：

$$
r'_{Ci}=\begin{cases}r_{Ci}, & \text{未删失}\\[2pt] r_{Ci}+1, & \text{删失}\end{cases}
\qquad\text{即}\qquad r'_{Ci}=1-\delta_i+r_{Ci} \tag{4.3–4.4}
$$

$$
r''_{Ci}=\begin{cases}r_{Ci}, & \text{未删失}\\[2pt] r_{Ci}+\log 2\approx r_{Ci}+0.693, & \text{删失}\end{cases} \tag{4.5}
$$

$+1$ 的理由来自指数分布的无记忆性。若 $T\sim\mathrm{Exp}(\lambda)$，则对 $t_0,t_1\geqslant 0$

$$
\mathrm{P}(T\geqslant t_0+t_1\mid T\geqslant t_0)=\frac{e^{-\lambda(t_0+t_1)}}{e^{-\lambda t_0}}=e^{-\lambda t_1}
$$

即在 $t_0$ 处仍存活的人，**剩余**生存时间仍服从同一个指数分布，期望为 $1/\lambda$。对均值为 1 的指数分布，剩余期望就是 1，所以删失观测"补"上 1。

$+\log 2$ 的理由不同：它是让修正后的残差在**中位数**意义上无偏——指数分布的中位数是 $\log 2$，所以删失观测补上"中位剩余寿命"。

> **该用哪个？** 本书说：删失比例不大时，两种修正差别很小，用哪个都行。删失比例很大时，$+1$ 的修正更常见（它对应均值），但两种都只是近似。**报告时要写清用了哪一种**，因为数值会不同。

例 4.1 的透析数据只有一个删失（6 号患者），所以两种修正只在这一行不同：$r'_{C6}=1.265$，$r''_{C6}=0.958$（原值 $r_{C6}=0.265$）。

### 4.1.3 鞅残差

$$
r_{Mi}=\delta_i-r_{Ci} \tag{4.6}
$$

把 $r_{Ci}$ 理解为"到 $t_i$ 为止的**期望**死亡数"（累积风险正是期望事件数的意思），$\delta_i$ 是"**观测**死亡数"（0 或 1），那么 $r_{Mi}$ 就是"观测减期望"——这正是线性回归残差的生存分析版本。

由此立刻得到两条性质：

- **上界为 1**：$\delta_i\leqslant 1$ 且 $r_{Ci}\geqslant 0$，所以 $r_{Mi}\leqslant 1$。残差接近 1 表示"死得比模型预期的早得多"。
- **和为 0**：$\sum_i r_{Mi}=\sum_i\delta_i-\sum_i r_{Ci}=d-d=0$（在 Breslow/Nelson–Aalen 基线、无并列的前提下精确成立）。这是表 4.2 中"鞅残差之和为零"的来源。
- **左偏**：$r_{Ci}$ 右偏且非负，减去它之后残差向左拖尾，可以到很大的负值。长生存、但协变量提示应该早死的个体，会得到很大的负残差。

> **教学补充**：鞅残差是"计数过程"语言的产物。把 $N_i(t)$ 记为该个体到 $t$ 为止观测到的事件数，$A_i(t)=\int_0^t Y_i(u)\exp(\boldsymbol\beta'\boldsymbol x_i)\,\mathrm dH_0(u)$ 为相应的补偿子，则 $M_i(t)=N_i(t)-A_i(t)$ 是鞅；$r_{Mi}$ 就是 $M_i(t_i)$ 的估计。第 13 章讲多重事件时会再用到这个框架。

### 4.1.4 偏差残差

鞅残差左偏严重，画图不好看也不好看懂。偏差残差把它"拉直"：

$$
r_{Di}=\operatorname{sgn}(r_{Mi})\left[-2\left\{r_{Mi}+\delta_i\log(\delta_i-r_{Mi})\right\}\right]^{1/2} \tag{4.7}
$$

注意 $\delta_i-r_{Mi}=r_{Ci}$，所以括号里是 $-2\{r_{Mi}+\delta_i\log r_{Ci}\}$。这是把鞅残差看作"泊松型偏差"后开方：$\delta=1$ 时它形如 $\operatorname{sgn}(m)\sqrt{-2(m+\log(1-m))}$，$\delta=0$ 时形如 $\operatorname{sgn}(m)\sqrt{-2m}$。

性质：

- 比鞅残差**对称得多**，大致落在 $(-3,3)$，便于目视；
- 大负值仍对应"活得太久"，大正值对应"死得太早"；
- **和不为零**（本例为 2.772），不要拿它做"和为零"的检查。

> **易错点**：$r_{Di}$ 里的 $\log$ 在 $\delta_i=1$ 且 $r_{Mi}\to 1$（即 $r_{Ci}\to0$）时会炸。编程时要加保护（例如把 $r_{Ci}$ 截断在 $10^{-300}$）。理论上 $r_{Ci}=0$ 只在 $t_i$ 处风险集为空或 $\hat H_0(t_i)=0$ 时出现，实际数据里少见，但数值实现必须防。

### 4.1.5 Schoenfeld 残差

前四种残差有两个共同缺点：**强烈依赖观测到的生存时间**，而且都需要估计累积风险 $\hat H_0$。Schoenfeld (1982) 提出的残差避开了这两点。

对第 $j$ 个解释变量、第 $i$ 个个体：

$$
r_{Sji}=\delta_i\left\{x_{ji}-\hat a_{ji}\right\} \tag{4.8}
$$

其中

$$
\hat a_{ji}=\frac{\sum_{l\in R(t_i)}x_{jl}\exp(\hat{\boldsymbol\beta}'\boldsymbol x_l)}{\sum_{l\in R(t_i)}\exp(\hat{\boldsymbol\beta}'\boldsymbol x_l)} \tag{4.9}
$$

是在时刻 $t_i$ 的**风险集内**、按 $\exp(\hat{\boldsymbol\beta}'\boldsymbol x)$ 加权的 $X_j$ 的均值。换句话说：

> Schoenfeld 残差 = 事件发生时，该个体的 $X_j$ 值 **减去** 风险集里"按风险加权"的 $X_j$ 平均值。

几点必须掌握：

1. **只在事件时刻有定义**。$\delta_i=0$ 时 $r_{Sji}=0$（按定义），软件通常报为缺失；本书表 4.2 对 6 号患者留空。
2. **每个个体有 $p$ 个值**（每个协变量一个），不是单个值。
3. **不需要 $\hat H_0$**，只需要 $\hat{\boldsymbol\beta}$，所以它对基线的估计方式不敏感——这是它的最大优点。
4. **每个协变量的残差之和为零**：因为 $\sum_i\delta_i x_{ji}$ 正是得分函数的第一项，而 $\sum_i\delta_i\hat a_{ji}$ 是第二项，二者在 $\hat{\boldsymbol\beta}$ 处相等。这就是式 (4.10) 的得分方程。

**为什么 Sex 的 Schoenfeld 残差有一串 0？** 透析数据里，30 天以后所有患者都是女性（Sex = 2）。当 $t_i>30$ 时，风险集里只剩下 Sex = 2 的人，于是 $\hat a_{2i}=2$；而事件个体的 $x_{2i}$ 也是 2，所以 $r_{S2i}=2-2=0$。表 4.2 中 7–13 号患者全是 0，正是这个原因。这不是程序错误，而是数据结构的直接后果——也提示你这批数据里"性别效应"其实只由前 6 个事件决定。

**缩放 Schoenfeld 残差**：

$$
\boldsymbol r^*_{Si}=d\,\mathrm{var}(\hat{\boldsymbol\beta})\,\boldsymbol r_{Si} \tag{4.18 前}
$$

其中 $d$ 是事件总数。缩放的作用是让残差的量纲回到"$\beta$ 的尺度"，从而可以直接和 $\hat\beta_j$ 相加、相减。表 4.2 里 $r^*_{S1i}$ 的量级（0.03–0.16）就与 $\hat\beta_{\text{Age}}=0.030$ 同量级。

> **为什么乘 $d$ 而不是 $n$？** 因为 Schoenfeld 残差只有 $d$ 个非零值，$d\,\mathrm{var}(\hat{\boldsymbol\beta})$ 才是这 $d$ 个残差的协方差矩阵的正确缩放。用 $n$ 会系统性偏小。

### 4.1.6 得分残差

偏对数似然对 $\beta_j$ 的导数是

$$
\frac{\partial\log L(\boldsymbol\beta)}{\partial\beta_j}=\sum_{i=1}^n\delta_i\{x_{ji}-a_{ji}\} \tag{4.10}
$$

其中 $a_{ji}$ 是式 (4.9) 在真实 $\boldsymbol\beta$ 处的值。把每个个体的贡献拆出来，就是**得分残差**：

$$
r_{Uji}=\delta_i(x_{ji}-\hat a_{ji})+\exp(\hat{\boldsymbol\beta}'\boldsymbol x_i)\sum_{t_r\leqslant t_i}\frac{(\hat a_{jr}-x_{ji})\delta_r}{\sum_{l\in R(t_r)}\exp(\hat{\boldsymbol\beta}'\boldsymbol x_l)} \tag{4.13}
$$

第一项就是 Schoenfeld 残差；第二项是"该个体在 $t_i$ 之前一直待在风险集里，对每个更早的事件时刻的得分所做的贡献"。所以

$$
\sum_{i=1}^n r_{Uji}=0
$$

在 $\hat{\boldsymbol\beta}$ 处精确成立（这是得分方程），表 4.2 中得分残差每列之和为 0 正是这个原因。

得分残差的重要性在于：**它是删除诊断的原材料**。若把第 $i$ 个观测删掉，得分函数就少了 $r_{Ui}$ 这一项，参数估计随之移动。4.3 节的全部公式都建立在它上面。

### 4.1.7 例 4.1：透析数据的全部残差

例 4.1 的数据（表 4.1，13 名透析患者，12 个事件、1 个删失）拟合

$$
\hat h_i(t)=\exp\{0.030\,\text{Age}_i-2.711\,\text{Sex}_i\}\,\hat h_0(t) \tag{4.14}
$$

精确值为 $\hat\beta_{\text{Age}}=0.0304$（se 0.0262），$\hat\beta_{\text{Sex}}=-2.7108$（se 1.0959），$-2\log\hat L=34.468$。全部残差列于表 4.2。

<div class="table-wrap">

| 患者 | $r_{Ci}$ | $r_{Mi}$ | $r_{Di}$ | $r_{S1i}$ | $r_{S2i}$ | $r^*_{S1i}$ | $r^*_{S2i}$ | $r_{U1i}$ | $r_{U2i}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.280 | 0.720 | 1.052 | −1.085 | −0.242 | 0.033 | −3.295 | −0.781 | −0.174 |
| 2 | 0.072 | 0.928 | 1.843 | 14.493 | 0.664 | 0.005 | 7.069 | 13.432 | 0.614 |
| 3 | 1.214 | −0.214 | −0.200 | 3.129 | −0.306 | 0.079 | −4.958 | −0.322 | 0.058 |
| 4 | 0.084 | 0.916 | 1.765 | −10.222 | 0.434 | −0.159 | 8.023 | −9.214 | 0.384 |
| 5 | 1.506 | −0.506 | −0.439 | −16.588 | −0.550 | −0.042 | −5.064 | 9.833 | 0.130 |
| 6 | 0.265 | −0.265 | −0.728 | — | — | — | — | −3.826 | −0.145 |
| 7 | 0.235 | 0.765 | 1.168 | −17.829 | 0.000 | −0.147 | 3.083 | −15.401 | −0.079 |
| 8 | 0.484 | 0.516 | 0.648 | −7.620 | 0.000 | −0.063 | 1.318 | −7.091 | −0.114 |
| 9 | 1.438 | −0.438 | −0.387 | 17.091 | 0.000 | 0.141 | −2.955 | −15.811 | −0.251 |
| 10 | 1.212 | −0.212 | −0.199 | 10.239 | 0.000 | 0.085 | −1.770 | 1.564 | −0.150 |
| 11 | 1.187 | −0.187 | −0.176 | 2.857 | 0.000 | 0.024 | −0.494 | 6.575 | −0.101 |
| 12 | 1.828 | −0.828 | −0.670 | 5.534 | 0.000 | 0.046 | −0.957 | 4.797 | −0.104 |
| 13 | 2.195 | −1.195 | −0.904 | 0.000 | 0.000 | 0.000 | 0.000 | 16.246 | −0.068 |
| **和** | 11.999 | 0.000 | 2.772 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |

</div>

（表 4.2，数值由 `code/chapter-04.R` 复算，与书中逐位一致。）

读这张表要看出四件事：

1. **Cox-Snell 残差右偏、均值约 0.92**（书中说"以 1 为中心"，是就总体而言；13 个观测的样本均值不可能正好是 1）。
2. **鞅残差、Schoenfeld 残差、得分残差三列各自求和为 0**；偏差残差不是。
3. **Sex 的 Schoenfeld 残差从 7 号起全为 0**，原因见 4.1.5。
4. **13 号患者的 Schoenfeld 残差为 0**：他是生存时间最长的人，在他死亡的那一刻风险集里只有他自己，$\hat a_{ji}=x_{ji}$，残差自然为 0。这条"最后一个事件者的 Schoenfeld 残差必为 0"是一条通用规律。

> **复算说明**：书中明确说表 4.2 的数值用的是式 (3.29) 的 **Nelson–Aalen 型基线累积风险** $\hat H_0(t)=\sum_{t_j\leqslant t}d_j/S_0(\hat{\boldsymbol\beta})$，也就是第 3 章讲的 Breslow 基线。若改用式 (3.23) 的 Kalbfleisch–Prentice 型估计，除 Schoenfeld 残差外全部会变，而且由于最长生存时间处 $\hat S_0=0$，13 号患者的 Cox-Snell、鞅、偏差残差都将无定义，鞅残差之和也不再为 0。这不是"哪个对"的问题，而是**定义不同**；报告时必须写明基线估计方法。

> **交互图 4.1**（见下）把表 4.2 的九列做成可切换的索引图。切换时注意三件事：哪几列的均值/和是固定的、哪一列有结构性 0、哪一列右偏最厉害。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.1　九种残差的索引图（透析数据）</p>
    <p class="viz-sub">表 4.2 的可视化。横轴是患者编号，纵轴是残差值。切换残差类型，观察偏态、零值与离群点。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:210px">
        <label for="res-kind">残差类型</label>
        <select id="res-kind">
          <option value="rC">Cox-Snell r_Ci</option>
          <option value="rM">鞅 r_Mi</option>
          <option value="rD">偏差 r_Di</option>
          <option value="rS1">Schoenfeld（Age）</option>
          <option value="rS2">Schoenfeld（Sex）</option>
          <option value="rS1s">缩放 Schoenfeld（Age）</option>
          <option value="rS2s">缩放 Schoenfeld（Sex）</option>
          <option value="rU1">得分（Age）</option>
          <option value="rU2">得分（Sex）</option>
        </select>
      </div>
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn on" data-zero="1">显示零线</button>
      </div>
    </div>
    <div id="res-chart"></div>
    <div class="viz-readout" id="res-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("res-chart");
    if (!host) return;
    var readout = document.getElementById("res-readout");
    var rows = window.SurvData.dialysis;
    var fit = window.Surv.coxFit(rows, ["age", "sex"], { ties: "breslow" });
    var r = window.Surv.coxResiduals(rows, fit);
    var kind = "rC", showZero = true;

    var meta = {
      rC:   { vals: r.rC,    label: "Cox-Snell r_Ci", note: "非负、右偏；模型正确时近似 Exp(1)" },
      rM:   { vals: r.rM,    label: "鞅 r_Mi", note: "上界为 1，左偏，和为 0" },
      rD:   { vals: r.rD,    label: "偏差 r_Di", note: "更对称，和不为 0" },
      rS1:  { vals: r.rS.map(function (v) { return v ? v[0] : null; }), label: "Schoenfeld r_S1i（Age）", note: "只在事件时刻有定义" },
      rS2:  { vals: r.rS.map(function (v) { return v ? v[1] : null; }), label: "Schoenfeld r_S2i（Sex）", note: "30 天后全为 0" },
      rS1s: { vals: r.rSstar.map(function (v) { return v ? v[0] : null; }), label: "缩放 Schoenfeld r*_S1i（Age）", note: "量纲回到 β 的尺度" },
      rS2s: { vals: r.rSstar.map(function (v) { return v ? v[1] : null; }), label: "缩放 Schoenfeld r*_S2i（Sex）", note: "与 β_Sex 同量级" },
      rU1:  { vals: r.rU.map(function (v) { return v[0]; }), label: "得分 r_U1i（Age）", note: "和为 0；删除诊断的原材料" },
      rU2:  { vals: r.rU.map(function (v) { return v[1]; }), label: "得分 r_U2i（Sex）", note: "和为 0" },
    };

    function draw() {
      var m = meta[kind];
      var pts = [];
      m.vals.forEach(function (v, i) {
        if (v !== null && v !== undefined && isFinite(v)) pts.push([i + 1, v]);
      });
      var lo = Math.min.apply(null, pts.map(function (p) { return p[1]; }));
      var hi = Math.max.apply(null, pts.map(function (p) { return p[1]; }));
      var pad = Math.max(0.15, (hi - lo) * 0.12);
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 280, margin: { top: 24, right: 26, bottom: 46, left: 64 },
        xDomain: [0.4, 13.6], yDomain: [lo - pad, hi + pad],
        xTicks: 7, yTicks: 5,
        xLabel: "患者编号", yLabel: m.label,
        xFormat: function (v) { return v.toFixed(0); },
      });
      c.setScales([0.4, 13.6], [lo - pad, hi + pad]).axes();
      if (showZero) c.hline(0, { color: "var(--line-strong)", dash: "4 4" });
      pts.forEach(function (p) {
        var isOut = Math.abs(p[1]) > (kind === "rC" ? 1.6 : (hi - lo) * 0.72);
        c.dots([p], { color: isOut ? "var(--series-2)" : "var(--series-1)", r: isOut ? 5.5 : 4.2 });
      });
      var vals = pts.map(function (p) { return p[1]; });
      var sum = vals.reduce(function (a, b) { return a + b; }, 0);
      var mean = sum / vals.length;
      var vmax = pts.reduce(function (a, b) { return Math.abs(b[1]) > Math.abs(a[1]) ? b : a; }, pts[0]);
      readout.innerHTML =
        "<span><span class='k'>类型</span><b>" + m.label + "</b></span>" +
        "<span><span class='k'>有效值个数</span><b>" + pts.length + "</b></span>" +
        "<span><span class='k'>和</span><b>" + sum.toFixed(3) + "</b></span>" +
        "<span><span class='k'>均值</span><b>" + mean.toFixed(3) + "</b></span>" +
        "<span><span class='k'>绝对值最大</span><b>患者 " + vmax[0] + "（" + vmax[1].toFixed(3) + "）</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>" + m.note + "</span>";
    }

    document.getElementById("res-kind").addEventListener("change", function (e) {
      kind = e.target.value; draw();
    });
    document.querySelectorAll("[data-zero]").forEach(function (b) {
      b.addEventListener("click", function () {
        showZero = !showZero;
        b.classList.toggle("on", showZero);
        draw();
      });
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

- 选 **Cox-Snell**：所有点都在 0 以上，最大的两个是 13 号（2.195）和 12 号（1.828）。这不是"离群"，是指数分布本来就该有的右尾。
- 选 **Schoenfeld（Sex）**：7–13 号全是 0。再选 **Schoenfeld（Age）**，13 号是 0。这两种 0 的成因不同（一个是风险集里没有男性，一个是风险集里只有自己），但都提示"这一列的有效信息比表面看起来少"。
- 选 **得分（Age）**：9 号是 −15.811，13 号是 +16.246，两端很大。这两个人正是后面 4.3 节里对 Age 系数影响最大的两个（13 号最大，9 号次之）。

---

## 4.2 模型拟合的评估

### 4.2.1 基于 Cox-Snell 残差的图

如果 $r_{Ci}$ 近似来自 $\mathrm{Exp}(1)$，那么它的生存函数应为 $S(r)=e^{-r}$，累积风险 $H(r)=-\log S(r)=r$。所以：

> 把 Cox-Snell 残差当作"生存时间"，做 KM 估计 $\hat S(r_{Ci})$，再画 $\hat H(r_{Ci})=-\log\hat S(r_{Ci})$ 对 $r_{Ci}$ 的图。**若模型正确，应得到一条过原点、斜率为 1 的直线。**

做法（例 4.2）：

1. 对每个个体算 $r_{Ci}$；
2. 以 $r_{Ci}$ 为"时间"、以原来的 $\delta_i$ 为"事件指示"做 KM；
3. 在每个残差取值处算 $\hat H=-\log\hat S$；
4. 画 $\hat H$ 对 $r_C$，加一条 $y=x$ 参考线。

表 4.3 是这组计算的结果：

<div class="table-wrap">

| $r_{Ci}$ | $\hat S(r_{Ci})$ | $\hat H(r_{Ci})$ |
|---:|---:|---:|
| 0.072 | 0.9231 | 0.080 |
| 0.084 | 0.8462 | 0.167 |
| 0.235 | 0.7692 | 0.262 |
| 0.265 | — | — |
| 0.280 | 0.6838 | 0.380 |
| 0.484 | 0.5983 | 0.514 |
| 1.187 | 0.5128 | 0.668 |
| 1.212 | 0.4274 | 0.850 |
| 1.214 | 0.3419 | 1.073 |
| 1.438 | 0.2564 | 1.361 |
| 1.506 | 0.1709 | 1.767 |
| 1.828 | 0.0855 | 2.459 |
| 2.195 | 0.0000 | — |

</div>

（表 4.3。6 号患者的 $r_C=0.265$ 是删失观测，不产生 $\hat S$ 与 $\hat H$ 的台阶；最后一行的 $\hat S=0$，$\hat H$ 无定义。）

图 4.2 的点大致落在 $y=x$ 附近，所以例 4.2 的结论是"没有明显证据说模型不对"。

但是——这是本章最需要记住的警告之一：

> **作者的观点**：Cox-Snell 累积风险图**在实践中并不很有用**。理由有三：
> 1. 它依赖 $\hat{\boldsymbol\beta}$ 与 $\hat H_0$ 两套估计，小样本下"近似 Exp(1)"不可靠（Lagakos 1981 的 $n=3$ 反例）；
> 2. 实践经验是：**模型要错得相当厉害**，这张图才会明显偏离 $y=x$；
> 3. 对**空模型**，这张图必然是 $y=x$ 直线，哪怕本该加入协变量。因为空模型下 $r_{Ci}=-\log\hat S_0(t_i)$，而在无并列时 $\hat H_0(t_{(k)})=\sum_{j=1}^k 1/n_j=\sum_{j=1}^k 1/(n-j+1)$，恰好是 $\mathrm{Exp}(1)$ 样本第 $k$ 个顺序统计量的期望值。也就是说，空模型的 Cox-Snell 图是"按构造"落在直线上的，不提供任何信息。

第 3 点值得展开。设 $n$ 个观测、无删失、无并列，KM 估计为 $\hat S(t_{(k)})=\prod_{j=1}^k(n-j)/(n-j+1)=(n-k)/n$，于是

$$
\hat H(t_{(k)})=-\log\frac{n-k}{n}=\sum_{j=1}^{k}\frac{1}{n-j+1}
$$

而 $\mathrm{Exp}(1)$ 的第 $k$ 个顺序统计量期望正是 $\sum_{j=1}^k 1/(n-j+1)$。所以**空模型的 Cox-Snell 图恒为直线**——这不是"拟合好"，是同义反复。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.2　Cox-Snell 残差的累积风险图</p>
    <p class="viz-sub">透析数据。切换模型，看残差图如何（或如何不）变化。虚线是 $y=x$。注意空模型也落在直线上。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn" data-m="none">空模型</button>
        <button class="btn" data-m="age">+ Age</button>
        <button class="btn" data-m="sex">+ Sex</button>
        <button class="btn on" data-m="both">+ Age + Sex</button>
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
    var readout = document.getElementById("cs-readout");
    var rows = window.SurvData.dialysis;
    var models = {
      none: { covs: [], label: "空模型" },
      age:  { covs: ["age"], label: "Age" },
      sex:  { covs: ["sex"], label: "Sex" },
      both: { covs: ["age", "sex"], label: "Age + Sex" },
    };
    var cur = "both";

    function draw() {
      var m = models[cur];
      var fit = window.Surv.coxFit(rows, m.covs, { ties: "breslow" });
      var r = window.Surv.coxResiduals(rows, fit);
      var km = window.Surv.km(r.rC, rows.map(function (x) { return x.status; }));
      var pts = [];
      km.steps.forEach(function (s) {
        if (s.d > 0 && s.S > 0) pts.push([s.t, -Math.log(s.S)]);
      });
      var hi = Math.max.apply(null, pts.map(function (p) { return Math.max(p[0], p[1]); }));
      hi = Math.ceil(hi * 1.12 * 2) / 2;
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 300, margin: { top: 22, right: 28, bottom: 48, left: 62 },
        xDomain: [0, hi], yDomain: [0, hi], xTicks: 5, yTicks: 5,
        xLabel: "Cox-Snell 残差 r_Ci", yLabel: "Ĥ(r_Ci)",
      });
      c.setScales([0, hi], [0, hi]).axes();
      c.line([[0, 0], [hi, hi]], { color: "var(--line-strong)", width: 1.4, dash: "6 5" });
      c.step(pts, { color: "var(--series-1)", width: 2 });
      c.dots(pts, { color: "var(--series-1)", r: 3.2 });
      // 过原点的最小二乘斜率
      var sxy = 0, sxx = 0;
      pts.forEach(function (p) { sxy += p[0] * p[1]; sxx += p[0] * p[0]; });
      var slope = sxy / sxx;
      readout.innerHTML =
        "<span><span class='k'>模型</span><b>" + m.label + "</b></span>" +
        "<span><span class='k'>$-2\\log\\hat L$</span><b>" + (-2 * fit.ll).toFixed(3) + "</b></span>" +
        "<span><span class='k'>事件数</span><b>" + r.d + "</b></span>" +
        "<span><span class='k'>过原点斜率</span><b>" + slope.toFixed(3) + "</b></span>" +
        "<span><span class='k'>与 1 的差</span><b>" + (slope - 1).toFixed(3) + "</b></span>";
    }
    document.querySelectorAll("[data-m]").forEach(function (b) {
      b.addEventListener("click", function () {
        cur = b.getAttribute("data-m");
        document.querySelectorAll("[data-m]").forEach(function (x) { x.classList.toggle("on", x === b); });
        draw();
      });
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：四个模型的斜率都在 1.0–1.13 之间，**空模型是 1.128，反而离 1 最远**；加了协变量之后斜率向 1 靠拢（Age + Sex 为 1.022）。也就是说，这张图看不出哪个模型更好，但它也没有给出"模型不对"的证据。这正说明它对"该不该加协变量"几乎没有分辨力。它只能告诉你"整体形状有没有系统性歪掉"，不能告诉你"变量选对没有"。

### 4.2.2 基于鞅残差与偏差残差的图

鞅残差的解释很直观：**观测死亡数减期望死亡数**。

- 大负值：活得比模型预期的久（协变量说他该早死，他却活了下来）；
- 接近 1：死得比模型预期的早（上界就是 1）；
- 索引图能把这类个体挑出来，称为**离群值**（outlier）。

偏差残差因为更对称，图更好读。除了索引图，最有用的组合是

> **偏差残差对风险评分作图。**

风险评分 $\hat\eta_i=\hat{\boldsymbol\beta}'\boldsymbol x_i$ 衡量"模型认为这个人的风险有多高"。把偏差残差放上去，可以同时看到两件事：谁的生存时间与模型不符（纵轴），以及这些人的协变量组合是什么样（横轴）。

例 4.3（透析数据）：2 号患者的鞅残差最大（0.928），说明他拔管比模型预期的早。12 号是第二大负鞅残差（−0.828），6 号是第二大负偏差残差（−0.728）——**两类残差对观测的排序并不完全一致**，但最极端的几个通常是同一批人。

图 4.3 是偏差残差对风险评分。注意 2 号和 4 号：他们的风险评分最低（−4.1 与 −4.9，因为都是女性且年轻），却都早早拔管，所以偏差残差很大（1.84 与 1.77）。这正是"低风险却早失败"的典型。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.3　偏差残差对风险评分（透析数据）</p>
    <p class="viz-sub">每个点是一名患者，标注为患者编号。悬停可看年龄、性别与拔管时间。</p>
  </div>
  <div class="viz-body">
    <div id="dr-chart"></div>
    <div class="viz-readout" id="dr-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("dr-chart");
    if (!host) return;
    var readout = document.getElementById("dr-readout");
    var rows = window.SurvData.dialysis;
    var fit = window.Surv.coxFit(rows, ["age", "sex"], { ties: "breslow" });
    var r = window.Surv.coxResiduals(rows, fit);
    var pts = r.eta.map(function (e, i) { return [e, r.rD[i]]; });
    var xlo = Math.min.apply(null, r.eta) - 0.3, xhi = Math.max.apply(null, r.eta) + 0.3;
    var ylo = Math.min.apply(null, r.rD) - 0.25, yhi = Math.max.apply(null, r.rD) + 0.25;
    host.innerHTML = "";
    var c = new window.Surv.Chart(host, {
      height: 300, margin: { top: 24, right: 30, bottom: 50, left: 66 },
      xDomain: [xlo, xhi], yDomain: [ylo, yhi], xTicks: 5, yTicks: 5,
      xLabel: "风险评分 η̂_i", yLabel: "偏差残差 r_Di",
    });
    c.setScales([xlo, xhi], [ylo, yhi]).axes();
    c.hline(0, { color: "var(--line-strong)", dash: "4 4" });
    pts.forEach(function (p, i) {
      var big = Math.abs(p[1]) > 1.5;
      c.dots([p], { color: big ? "var(--series-2)" : "var(--series-1)", r: big ? 5.2 : 4 });
      c.label(p[0], p[1], String(rows[i].id), { dx: 6, dy: -5, color: "var(--ink-3)" });
    });
    // 第三分量带上行号，hover 才能回指到患者
    c.hover(pts.map(function (p, i) { return [p[0], p[1], i]; }), function (q) {
      var d = rows[q[2]];
      return "<div class='tt-row'><span class='tt-key'>患者</span><b>" + d.id + "</b></div>" +
        "<div class='tt-row'><span class='tt-key'>年龄</span><b>" + d.age + "</b></div>" +
        "<div class='tt-row'><span class='tt-key'>性别</span><b>" + (d.sex === 1 ? "男" : "女") + "</b></div>" +
        "<div class='tt-row'><span class='tt-key'>拔管时间</span><b>" + d.time + " 天" + (d.status ? "" : "（删失）") + "</b></div>" +
        "<div class='tt-row'><span class='tt-key'>风险评分</span><b>" + q[0].toFixed(2) + "</b></div>" +
        "<div class='tt-row'><span class='tt-key'>偏差残差</span><b>" + q[1].toFixed(2) + "</b></div>";
    });
    var worst = pts.map(function (p, i) { return [Math.abs(p[1]), i]; })
      .sort(function (a, b) { return b[0] - a[0]; }).slice(0, 3);
    readout.innerHTML =
      "<span><span class='k'>$\\hat\\beta$</span><b>" + fit.beta.map(function (v) { return v.toFixed(3); }).join(", ") + "</b></span>" +
      "<span><span class='k'>|偏差残差| 最大的三人</span><b>" +
      worst.map(function (w) { return "患者 " + rows[w[1]].id + "（" + r.rD[w[1]].toFixed(2) + "）"; }).join("、") +
      "</b></span>" +
      "<span><span class='k'>风险评分范围</span><b>" + Math.min.apply(null, r.eta).toFixed(2) + " 到 " + Math.max.apply(null, r.eta).toFixed(2) + "</b></span>";
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 4.2.3 检查协变量的函数形式

模型假定 $X_j$ 以**线性**方式进入 $\log h$。这个假定对不对？用**空模型的鞅残差对 $X_j$ 作图**来查。

理论依据（Therneau, Grambsch & Fleming 1990）：若 $X$ 的线性项正确，则空模型鞅残差对 $X$ 的散点应当呈**直线**；若真实关系是 $\log h=\beta\,g(X)$，散点会呈现 $g$ 的形状（减去一个常数）。

用法有三种：

1. **直接看图**：散点加 LOWESS 平滑。直线 ⟹ 线性项够用；弯曲 ⟹ 需要变换。
2. **试一个变换**：怀疑该用 $\log X$，就把鞅残差对 $\log X$ 重画。若变直，说明变换对了。
3. **对照拟合**：直接拟合 $X$ 与 $\log X$ 两个模型，比较 $-2\log\hat L$。

> **易错点**：这张图的纵轴是**鞅残差**，不是"效应大小"。图的**斜率方向**对应系数的符号（Hb 的图向下斜，因为 $\hat\beta_{\mathrm{Hb}}<0$），但斜率的大小不等于 $\hat\beta$，因为鞅残差的尺度被 $\hat H_0$ 决定了。别试图从图上读 HR。

例 4.4（透析，Age）：图 4.4 的平滑曲线接近水平，说明 Age 用线性项即可——而 Age 本身不显著，这并不意外。

例 4.5（骨髓瘤，Hb 与 Bun）：

- Hb 的图向下斜、近似直线 ⟹ 线性项合适；
- Bun 的图向上斜，但 Bun 的取值范围 6–172 强右偏，两端点很少，图形容易被极值拉动；
- 作为演示，把 Bun 换成 $\log\text{Bun}$ 再看（原书图 4.9）：平滑曲线呈明显的**倒 U**，说明 $\log\text{Bun}$ 的线性项不够，可能还要二次项。

书里进一步验证：在 Hb + $\log$Bun 的模型里加 $(\log\text{Bun})^2$，$-2\log\hat L$ 从 208.175 降到 201.458，显著；但这个 201.458 只比 Hb + Bun 的 202.938 略小。结论：**用原始的 Hb 与 Bun 线性项就够了**，换成 log 尺度反而要多一个参数、结果还差不多。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.4　空模型鞅残差对协变量（骨髓瘤数据）</p>
    <p class="viz-sub">切换协变量与尺度。平滑曲线若为直线，说明该尺度下的线性项合适。虚线是 $y=0$。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn on" data-x="hb">Hb</button>
        <button class="btn" data-x="bun">Bun</button>
        <button class="btn" data-x="logbun">log Bun</button>
      </div>
      <div class="ctl" style="min-width:150px">
        <label for="sm-frac">平滑带宽 <output id="sm-out">0.8</output></label>
        <input type="range" id="sm-frac" min="0.3" max="1" step="0.05" value="0.8">
      </div>
    </div>
    <div id="mg-chart"></div>
    <div class="viz-readout" id="mg-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("mg-chart");
    if (!host) return;
    var readout = document.getElementById("mg-readout");
    var out = document.getElementById("sm-out");
    var rows = window.SurvData.myeloma;
    var f0 = window.Surv.coxFit(rows, [], { ties: "breslow" });
    var r = window.Surv.coxResiduals(rows, f0);
    var xvar = "hb", frac = 0.8;
    var names = { hb: "Hb", bun: "Bun", logbun: "log Bun" };
    function xval(d) { return xvar === "logbun" ? Math.log(d.bun) : d[xvar]; }

    function draw() {
      var raw = rows.map(function (d, i) { return [xval(d), r.rM[i]]; })
        .sort(function (a, b) { return a[0] - b[0]; });
      var fit = window.Surv.lowess(raw.map(function (p) { return p[0]; }),
                                   raw.map(function (p) { return p[1]; }), frac);
      var xs = raw.map(function (p) { return p[0]; });
      var ys = raw.map(function (p) { return p[1]; });
      var xlo = Math.min.apply(null, xs), xhi = Math.max.apply(null, xs);
      var ylo = Math.min.apply(null, ys), yhi = Math.max.apply(null, ys);
      var ypad = Math.max(0.15, (yhi - ylo) * 0.1);
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 300, margin: { top: 22, right: 28, bottom: 50, left: 64 },
        xDomain: [xlo, xhi], yDomain: [ylo - ypad, yhi + ypad], xTicks: 5, yTicks: 5,
        xLabel: names[xvar], yLabel: "鞅残差（空模型）",
      });
      c.setScales([xlo, xhi], [ylo - ypad, yhi + ypad]).axes();
      c.hline(0, { color: "var(--line-strong)", dash: "4 4" });
      c.dots(raw, { color: "var(--series-1)", r: 3.6 });
      c.line(xs.map(function (x, i) { return [x, fit[i]]; }), { color: "var(--series-2)", width: 2.6 });
      var lo = fit[0], hi = fit[fit.length - 1];
      var mid = fit[Math.floor(fit.length / 2)];
      var yRange = yhi - ylo;
      var sag = ((lo + hi) / 2 - mid) / yRange;
      readout.innerHTML =
        "<span><span class='k'>协变量</span><b>" + names[xvar] + "</b></span>" +
        "<span><span class='k'>平滑起点</span><b>" + lo.toFixed(2) + "</b></span>" +
        "<span><span class='k'>中点</span><b>" + mid.toFixed(2) + "</b></span>" +
        "<span><span class='k'>终点</span><b>" + hi.toFixed(2) + "</b></span>" +
        "<span><span class='k'>中点相对两端连线下垂</span><b>" + (sag * 100).toFixed(1) + "%（纵轴范围）</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>这个百分比只用于横向比较三种尺度，不是检验；" +
        "书中对 Hb、Bun 判“线性够用”，对 log Bun 判“需要二次项”，依据是形状加上后面的似然比。</span>";
    }
    document.querySelectorAll("[data-x]").forEach(function (b) {
      b.addEventListener("click", function () {
        xvar = b.getAttribute("data-x");
        document.querySelectorAll("[data-x]").forEach(function (x) { x.classList.toggle("on", x === b); });
        draw();
      });
    });
    document.getElementById("sm-frac").addEventListener("input", function (e) {
      frac = +e.target.value; out.textContent = frac.toFixed(2); draw();
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：把带宽从 0.3 拉到 1.0，看曲线的弯曲程度怎么变。带宽小时曲线跟着噪声跑，带宽大时被抹平——**LOWESS 的形状依赖带宽**，所以"看起来是直线"这个判断本身有主观成分。这也是为什么书里建议"试一个具体变换，看是否变直"，而不是只凭肉眼。

> **复算说明（诚实标注）**：用本讲义内置的 LOWESS（局部线性、三次权、稳健重加权），在带宽 0.6–0.9 下，Hb 与 Bun 的平滑曲线都接近直线；$\log\text{Bun}$ 的曲线呈 U 形（中点比两端连线低约 0.47–0.64），**方向与书中图 4.9 一致**。但“弯到什么程度算弯”没有客观阈值——原书图 4.9 的平滑曲线其实也只弯了一点点，作者判“不合适”是结合了形状与后续似然比。书里的正式证据是：Hb + $\log$Bun + $(\log\text{Bun})^2$ 的 $-2\log\hat L=201.458$，只比 Hb + Bun 的 202.938 小 1.48——**二次项带来的改善在实用上可以忽略**，所以最终仍用原始尺度。图 4.4 的读数栏给的是“中点相对两端连线下垂占纵轴范围的比例”，只用于横向比较，不是检验。

---

## 4.3 强影响观测的识别

残差回答"哪个观测与模型不符"；**影响诊断**回答"哪个观测在改变结论"。两者不是一回事：一个观测可以残差很大却对 $\hat{\boldsymbol\beta}$ 毫无影响（比如它处在协变量空间的边缘、杠杆值很小），也可以残差不大却把系数拉得很远。

### 4.3.1 对单个参数的影响：delta-beta

想判断第 $i$ 个观测对 $\hat\beta_j$ 的影响，最直接的办法是"删掉它再拟合一次"。但 $n$ 个观测就要拟合 $n$ 次，代价高。Cain 和 Lange (1984) 给出的一阶近似是

$$
\Delta_i\hat\beta_j\approx\hat\beta_j-\hat\beta_{j(i)}
$$

即向量

$$
\boldsymbol r_{Ui}'\;\mathrm{var}(\hat{\boldsymbol\beta}) \tag{4.3.1}
$$

的第 $j$ 个分量。这里 $\boldsymbol r_{Ui}$ 是第 $i$ 个观测的得分残差向量（式 4.13）。**全部信息都来自一次拟合**。

解释：

- $\Delta_i\hat\beta_j>0$ 表示"删掉这个观测，$\hat\beta_j$ 会变小"；
- 绝对值大 ⟹ 这个观测对 $\hat\beta_j$ 影响大；
- 除以 $\mathrm{se}(\hat\beta_j)$ 得到**标准化 delta-beta**，可以解释为"删掉它之后 $z$ 统计量变化多少"，直接对应显著性会不会翻盘。

> **易错点**：delta-beta 是**近似**。近似的好坏取决于"删除一个观测"是不是一个小扰动。若某个观测杠杆值很大（协变量取值极端），一阶近似会系统性低估实际变化。本书的例子就出现了这种情况：Sex 的近似 delta-beta 系统性偏小，2 号患者的实际变化 0.820 对近似值 0.543，差了 0.276（约四分之一个标准误）。所以**看到大的 delta-beta 要回去做真实的删除拟合确认**。

例 4.6（透析数据）的结论：

- Age 的最大 delta-beta 在 13 号（0.0122），实际删掉后 $\hat\beta_{\text{Age}}$ 从 0.0304 变到 0.0109，变化 0.0195，约为标准误 0.026 的四分之三；
- Sex 的两个大值是 2 号（0.5433）与 4 号（0.5943），实际变化分别是 0.820 与 0.818；
- 最大的"实际 − 近似"差：Age 是 0.010（9 号），Sex 是 0.276（2 号），都约为各自标准误的四分之一。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.5　delta-beta 对生存时间秩次（透析数据）</p>
    <p class="viz-sub">切换 Age / Sex。竖线高度是近似 delta-beta；点击任一观测，读数栏给出真实删除该患者后的系数变化。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn on" data-v="0">Age</button>
        <button class="btn" data-v="1">Sex</button>
      </div>
    </div>
    <div id="db-chart"></div>
    <div class="viz-readout" id="db-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("db-chart");
    if (!host) return;
    var readout = document.getElementById("db-readout");
    var rows = window.SurvData.dialysis;
    var fit = window.Surv.coxFit(rows, ["age", "sex"], { ties: "breslow" });
    var r = window.Surv.coxResiduals(rows, fit);
    var vi = 0, picked = null;

    // 生存时间秩次
    var order = rows.map(function (d, i) { return [d.time, i]; })
      .sort(function (a, b) { return a[0] - b[0]; });
    var rankOf = {};
    order.forEach(function (o, k) { rankOf[o[1]] = k + 1; });

    function draw() {
      var vals = r.dfbeta.map(function (v) { return v[vi]; });
      var lo = Math.min.apply(null, vals), hi = Math.max.apply(null, vals);
      var pad = Math.max(0.002, (hi - lo) * 0.16);
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 300, margin: { top: 24, right: 28, bottom: 50, left: 74 },
        xDomain: [0.4, 13.6], yDomain: [lo - pad, hi + pad], xTicks: 6, yTicks: 5,
        xLabel: "生存时间秩次", yLabel: "Δ_i β̂（" + (vi ? "Sex" : "Age") + "）",
        xFormat: function (v) { return v.toFixed(0); },
      });
      c.setScales([0.4, 13.6], [lo - pad, hi + pad]).axes();
      c.hline(0, { color: "var(--line-strong)", dash: "4 4" });
      // 竖线
      vals.forEach(function (v, i) {
        c.line([[rankOf[i], 0], [rankOf[i], v]], { color: "var(--line-strong)", width: 1 });
      });
      vals.forEach(function (v, i) {
        var on = picked === i;
        c.dots([[rankOf[i], v]], { color: on ? "var(--series-2)" : "var(--series-1)", r: on ? 6.5 : 5 });
      });
      if (picked !== null) {
        c.vline(rankOf[picked], { color: "var(--series-2)", dash: "3 3" });
        c.label(rankOf[picked], vals[picked], "患者 " + rows[picked].id, { dy: -14, anchor: "middle", color: "var(--series-2)" });
      }
      var maxAbs = 0, maxI = 0;
      vals.forEach(function (v, i) { if (Math.abs(v) > Math.abs(maxAbs)) { maxAbs = v; maxI = i; } });
      var msg = "<span><span class='k'>最大 |Δ|</span><b>患者 " + rows[maxI].id + "（" + maxAbs.toFixed(4) + "）</b></span>" +
        "<span><span class='k'>标准误</span><b>" + fit.se[vi].toFixed(4) + "</b></span>";
      if (picked !== null) {
        var sub = rows.filter(function (_, k) { return k !== picked; });
        var fi = window.Surv.coxFit(sub, ["age", "sex"], { ties: "breslow" });
        var actual = fit.beta[vi] - fi.beta[vi];
        msg += "<span><span class='k'>患者 " + rows[picked].id + " 实际变化</span><b>" + actual.toFixed(4) + "</b></span>" +
          "<span><span class='k'>近似</span><b>" + vals[picked].toFixed(4) + "</b></span>" +
          "<span><span class='k'>差</span><b>" + (actual - vals[picked]).toFixed(4) + "</b></span>";
      } else {
        msg += "<span style='color:var(--ink-3)'>点击柱子查看真实删除效应</span>";
      }
      readout.innerHTML = msg;
    }

    // 点击命中：用 SVG 坐标反算最近的秩次
    host.addEventListener("click", function (ev) {
      var svg = host.querySelector("svg");
      if (!svg) return;
      var bb = svg.getBoundingClientRect();
      var px = ((ev.clientX - bb.left) / bb.width) * 800;
      var best = null, bd = 1e9;
      rows.forEach(function (_, i) {
        var rk = rankOf[i];
        var xx = 74 + ((rk - 0.4) / 13.2) * (800 - 74 - 28);
        var dd = Math.abs(xx - px);
        if (dd < bd) { bd = dd; best = i; }
      });
      if (bd < 30) { picked = best; draw(); }
    });
    document.querySelectorAll("[data-v]").forEach(function (b) {
      b.addEventListener("click", function () {
        vi = +b.getAttribute("data-v"); picked = null;
        document.querySelectorAll("[data-v]").forEach(function (x) { x.classList.toggle("on", x === b); });
        draw();
      });
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：点 2 号与 4 号，看"实际变化"与"近似"差多少。两人的近似值都在 0.55–0.60，实际都在 0.82 左右——近似低估了约 40%。再点 13 号：Age 的近似 0.0122、实际 0.0195，也低估。这就是书里说的"近似值有低估实际变化量的倾向"。

### 4.3.2 对整组参数的影响：似然位移与 $l_{\max}$

delta-beta 是"一个参数一个参数地看"。若要问"这个观测对**整组** $\hat{\boldsymbol\beta}$ 的影响"，用**似然位移**（likelihood displacement）：

$$
LD_i=\boldsymbol r_{Ui}'\;\mathrm{var}(\hat{\boldsymbol\beta})\;\boldsymbol r_{Ui} \tag{4.15}
$$

它是"删掉第 $i$ 个观测后，最大化对数似然会下降多少"的近似（差一个因子 2）。$LD_i$ 越大，说明这个观测对整组估计的联合影响越大。

但 $LD_i$ 只给一个标量，看不出"影响的是哪个方向"。Cook 式的做法是看矩阵

$$
\boldsymbol B=\boldsymbol U\,\mathrm{var}(\hat{\boldsymbol\beta})\,\boldsymbol U' \tag{4.16}
$$

其中 $\boldsymbol U$ 是 $n\times p$ 的得分残差矩阵（第 $i$ 行是 $\boldsymbol r_{Ui}'$）。$\boldsymbol B$ 的最大特征向量 $\boldsymbol l_{\max}$ 指出"哪个观测组合最能把估计推向某个方向"；各分量的绝对值 $|l_{\max}|_i$ 就是每个观测在这个方向上的贡献。

性质（本例验证）：

- $\sum_i |l_{\max}|_i^2=1$（特征向量归一化）；
- $LD_i$ 与 $|l_{\max}|_i$ 通常高度相关，但排序可以不同；
- $|l_{\max}|$ 更适合"找出一小组共同起作用的观测"。

例 4.7（透析数据，表 4.5）：

<div class="table-wrap">

| 患者 | $LD_i$ | $\lvert l_{\max}\rvert_i$ | 患者 | $LD_i$ | $\lvert l_{\max}\rvert_i$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.033 | 0.161 | 8 | 0.027 | 0.054 |
| 2 | 0.339 | 0.309 | 9 | 0.133 | 0.124 |
| 3 | 0.005 | 0.068 | 10 | 0.035 | 0.193 |
| 4 | 0.338 | 0.621 | 11 | 0.061 | 0.264 |
| 5 | 0.050 | 0.104 | 12 | 0.043 | 0.224 |
| 6 | 0.019 | 0.058 | 13 | 0.219 | 0.464 |
| 7 | 0.136 | 0.291 | | | |

</div>

（表 4.5。$LD$ 最大的是 2 号（0.339）与 4 号（0.338）；$|l_{\max}|$ 最大的是 4 号（0.621），其次 13 号（0.464）、2 号（0.309）。）

$|l_{\max}|$ 中 2、4、13 号的平方和为 $0.309^2+0.621^2+0.464^2=0.696\approx0.70$，占总和 1.00 的约七成。**三个人贡献了七成的变异**——这就是"少数观测在绑架整组估计"的定量表述。

逐个删去的真实结果：

| 剔除 | $\hat\beta_{\text{Age}}$ | $\hat\beta_{\text{Sex}}$ | 线性组件 |
|---|---:|---:|---|
| 无（全数据） | 0.0304 | −2.7108 | $0.030\,\text{Age}-2.711\,\text{Sex}$ |
| 2 号 | 0.0311 | −3.5304 | $0.031\,\text{Age}-3.530\,\text{Sex}$ |
| 4 号 | 0.0447 | −3.5292 | $0.045\,\text{Age}-3.529\,\text{Sex}$ |
| 13 号 | 0.0109 | −2.2337 | $0.011\,\text{Age}-2.234\,\text{Sex}$ |

（与书中给出的一字不差。）

把这些变化翻译成风险比，才看得出影响有多大。50 岁相对 40 岁的感染风险比：

| 数据 | $\hat\beta_{\text{Age}}$ | $e^{10\hat\beta_{\text{Age}}}$ |
|---|---:|---:|
| 全数据 | 0.0304 | 1.355 |
| 剔除 2 号 | 0.0311 | 1.365 |
| 剔除 4 号 | 0.0447 | 1.564 |
| 剔除 13 号 | 0.0109 | 1.115 |

男性相对女性的风险比（$\hat\beta_{\text{Sex}}$ 的符号是"女性相对男性"，所以男性相对女性要取倒数）：

| 数据 | $\hat\beta_{\text{Sex}}$ | $e^{-\hat\beta_{\text{Sex}}}$ |
|---|---:|---:|
| 全数据 | −2.7108 | 15.041 |
| 剔除 2 号 | −3.5304 | 34.138 |
| 剔除 4 号 | −3.5292 | 34.097 |
| 剔除 13 号 | −2.2337 | 9.334 |

Age 的风险比从 1.355 变到 1.115–1.564，变化有限；Sex 的风险比却从 15 变到 9 或 34，**翻了三倍多**。作者对此的判断是"对风险函数的影响并不十分显著"，但紧接着提醒：男性只有 2 人，这个风险比本来就估不准。

> **原书勘误（已核对英文原版第 154 页）**：书中说，剔除 13 号后男性相对女性的风险比"95% 置信区间从 0.012 横跨到 82.96"。我们按 $\exp\{-\hat\beta_{\text{Sex}}\pm1.96\,\mathrm{se}\}$ 复算，剔除 13 号后 $\hat\beta_{\text{Sex}}=-2.2337$、$\mathrm{se}=1.1146$，得到 $(1.050,\;82.95)$；而 $\exp\{\hat\beta_{\text{Sex}}\pm1.96\,\mathrm{se}\}=(0.0121,\;0.9521)$。也就是说，**0.012 与 82.96 分别属于两个相反方向的区间**：前者是女性相对男性，后者是男性相对女性。原书把两个方向的端点拼在了一起。正确写法应是"男性相对女性 $(1.05,\;82.95)$"或"女性相对男性 $(0.012,\;0.952)$"。这不是中译本的错误——英文原版同一页就是这么印的。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.6　似然位移与 $|l_{\max}|$（透析数据）</p>
    <p class="viz-sub">左：逐个体诊断值；右：按大小排序后的累积贡献。切换 $LD$ 与 $|l_{\max}|$，看三个人占了多少。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn on" data-d="LD">$LD_i$</button>
        <button class="btn" data-d="lmax">$|l_{\max}|_i$</button>
      </div>
    </div>
    <div style="display:grid;grid-template-columns:1.25fr 1fr;gap:18px">
      <div id="inf-bar"></div>
      <div id="inf-cum"></div>
    </div>
    <div class="viz-readout" id="inf-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var hostB = document.getElementById("inf-bar");
    var hostC = document.getElementById("inf-cum");
    if (!hostB) return;
    var readout = document.getElementById("inf-readout");
    var rows = window.SurvData.dialysis;
    var fit = window.Surv.coxFit(rows, ["age", "sex"], { ties: "breslow" });
    var r = window.Surv.coxResiduals(rows, fit);
    var which = "LD";

    function draw() {
      var vals = which === "LD" ? r.LD.slice() : r.lmax.map(function (v) { return v; });
      var sq = which === "LD" ? null : vals.map(function (v) { return v * v; });
      var hi = Math.max.apply(null, vals) * 1.18;
      hostB.innerHTML = ""; hostC.innerHTML = "";

      var c = new window.Surv.Chart(hostB, {
        height: 300, margin: { top: 22, right: 18, bottom: 50, left: 58 },
        xDomain: [0.4, 13.6], yDomain: [0, hi], xTicks: 6, yTicks: 5,
        xLabel: "患者编号", yLabel: which === "LD" ? "LD_i" : "|l_max|_i",
        xFormat: function (v) { return v.toFixed(0); },
      });
      c.setScales([0.4, 13.6], [0, hi]).axes();
      vals.forEach(function (v, i) {
        var top = [1, 3, 12].indexOf(i) >= 0;
        c.rect(i + 0.68, 0, 0.64, v, { color: top ? "var(--series-2)" : "var(--series-1)", opacity: top ? 1 : 0.62, radius: 3 });
      });
      c.label(4.4, hi * 0.93, "2、4、13 号", { color: "var(--series-2)" });

      // 排序后的累积贡献
      var sorted = vals.map(function (v, i) { return [v, i]; }).sort(function (a, b) { return b[0] - a[0]; });
      var total = sorted.reduce(function (s, p) { return s + p[0]; }, 0);
      var cum = [], acc = 0;
      sorted.forEach(function (p, k) { acc += p[0]; cum.push([k + 1, acc / total]); });
      var c2 = new window.Surv.Chart(hostC, {
        height: 300, margin: { top: 22, right: 22, bottom: 50, left: 62 },
        xDomain: [0.5, 13.5], yDomain: [0, 1.02], xTicks: 5, yTicks: 5,
        xLabel: "按大小排序的名次", yLabel: "累积占比",
        yFormat: function (v) { return (v * 100).toFixed(0) + "%"; },
        xFormat: function (v) { return v.toFixed(0); },
      });
      c2.setScales([0.5, 13.5], [0, 1.02]).axes();
      c2.line(cum, { color: "var(--series-1)", width: 2.4 });
      c2.dots(cum, { color: "var(--series-1)", r: 3.2 });
      c2.hline(0.7, { color: "var(--series-3)", dash: "5 4" });
      c2.label(13.4, 0.72, "70%", { anchor: "end", color: "var(--series-3)" });

      var top3 = sorted.slice(0, 3);
      var share = which === "LD"
        ? top3.reduce(function (s, p) { return s + p[0]; }, 0) / total
        : (top3.reduce(function (s, p) { return s + p[0] * p[0]; }, 0) / sq.reduce(function (s, v) { return s + v; }, 0));
      readout.innerHTML =
        "<span><span class='k'>诊断量</span><b>" + (which === "LD" ? "近似似然位移" : "$|l_{\\max}|$") + "</b></span>" +
        "<span><span class='k'>前三名</span><b>" +
        top3.map(function (p) { return "患者 " + rows[p[1]].id; }).join("、") + "</b></span>" +
        "<span><span class='k'>前三名占比</span><b>" + (share * 100).toFixed(1) + "%</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        (which === "LD" ? "LD 按数值直接相加" : "$|l_{\\max}|$ 按平方和计算占比（特征向量归一化）") + "</span>";
    }
    document.querySelectorAll("[data-d]").forEach(function (b) {
      b.addEventListener("click", function () {
        which = b.getAttribute("data-d");
        document.querySelectorAll("[data-d]").forEach(function (x) { x.classList.toggle("on", x === b); });
        draw();
      });
    });
    draw();
    hostB.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：切到 $|l_{\max}|$，前三名（4、13、2）的平方和占比正好约 70%。切回 $LD$，前三名（2、4、13）的**数值**占比约 67%——两种诊断选出同一批人，但权重不同。这不是巧合：$LD_i$ 与 $|l_{\max}|_i^2$ 都是 $\boldsymbol r_{Ui}'\boldsymbol V\boldsymbol r_{Ui}$ 的不同侧面。

### 4.3.3 发现了强影响点，怎么办

这是本章最"不技术"的一节，但作者写得很明确：

1. **先查数据错误**。转录、录入错误在分类变量与数值变量上都很常见。发现错误就改正、重跑。
2. **无法改正但明显不合理的值**（例如生存时间记录成 9999），从数据库中剔除后重跑。
3. **无法确认数据是否有误时，不要径直删除**。正确做法是量化它的实际影响：
   - 报告"含/不含该观测"两套结果；
   - 若两者在实际意义上差别很小，保留；
   - 若差别具有实际重要性，**两套都报告**，并说明取舍理由。
4. **与领域专家讨论**。统计学家不能单方面决定删不删。

例 4.8（骨髓瘤）是个正面示范。Hb + Bun 模型里：

- **Hb**：delta-beta 最大的是 13 号（0.0224），45 号次之（0.0196），再往下是 25 号（−0.0169）、31 号（0.0165）。没有谁一枝独秀；
- **Bun**：delta-beta 最大的是 38 号（−0.00197）与 32 号（+0.00125），两人生存时间都只有 1 个月；
- 32 号 Bun = 165（全数据第二大），删掉它 $\hat\beta_{\text{Bun}}$ 从 0.0186 降到 0.0167；
- 38 号 Bun = 20（对只活 1 个月的人来说偏低），删掉它 $\hat\beta_{\text{Bun}}$ 升到 0.0208；
- 13 号 Hb = 6.6（异常低）却活了 65 个月，删掉它 $\hat\beta_{\text{Hb}}$ 从 −0.134 变到 −0.157，Bun 系数纹丝不动（0.0186）。

作者的结论不是"删掉 13 号"，而是：**13 号的记录对估计风险函数的形式影响很小**（Bun 系数不变，Hb 系数略降、显著性略增），所以保留。这正是第 3 条原则的示范。

> **教学补充**：注意 13 号在**单变量 delta-beta 图**上并不突出——Hb 的 0.0224 只比 45 号的 0.0196 略大，Bun 的 delta-beta 甚至不在前几名；但在 $|l_{\max}|$ 上他是**第一**（0.372，其次是 45 号的 0.318）。原因是 $|l_{\max}|$ 衡量"对整组参数的联合影响"，而 13 号同时拉动 Hb 与 Bun 两个方向（删掉他，Hb 从 −0.134 变到 −0.157，Bun 不变）。**单参数诊断与联合诊断会选出不同的人**，两个都要看。

---

## 4.4 比例风险假定的检验

到此为止，本章查的都是"线性组件对不对"。Cox 模型还有一个更根本的假定：

> **风险之比不随时间变化。**

若某个协变量的系数随时间变，或存在未纳入的时变变量，比例风险就不成立。本节给四种检查手段，从"看图"到"正式检验"。

### 4.4.1 对数累积风险图

由 $h_i(t)=\exp(\boldsymbol\beta'\boldsymbol x_i)h_0(t)$ 两边积分：

$$
H_i(t)=\exp(\boldsymbol\beta'\boldsymbol x_i)H_0(t) \tag{4.17 后}
$$

取对数：

$$
\log H_i(t)=\boldsymbol\beta'\boldsymbol x_i+\log H_0(t)
$$

右边第一项**不依赖 $t$**。所以：

> 两组个体的 $\log H(t)$ 曲线之差是常数 ⟹ 两条曲线**平行** ⟹ 比例风险成立。

实操：

1. 按某个因素（或连续变量的分组）把数据分组；
2. 每组做 KM，得 $\hat S_g(t)$；
3. 算 $\hat H_g(t)=-\log\hat S_g(t)$；
4. 画 $\log\hat H_g(t)$ 对 $\log t$。

> **为什么用 $\log t$ 而不是 $t$？** 本书说这是参数建模的习惯（第 5 章会看到，Weibull 等模型的 $\log H$ 对 $\log t$ 是直线）。用 $\log t$ 时，指数/Weibull 型的基线会变成直线，两组曲线的"平行"更容易判断。若用 $t$，曲线会弯曲，平行与否不好读。

例 4.9（骨髓瘤，按 Hb 分四组：$\leqslant7$、$7$–$10$、$10$–$13$、$>13$）：前三组大致平行；第三组（$10<\text{Hb}\leqslant13$）在最长生存时间处翘起，但那一端只有很少的观测，且该组没有校正 Bun。总体结论：**没有理由怀疑比例风险**。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.7　对数累积风险图（骨髓瘤数据）</p>
    <p class="viz-sub">按 Hb 四组（与例 3.8 相同的切点）。曲线平行 ⟹ 比例风险成立。切换分组变量可对比。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn on" data-g="hb">按 Hb 四组</button>
        <button class="btn" data-g="bun">按 Bun 四组</button>
      </div>
    </div>
    <div id="lch-chart"></div>
    <div class="viz-legend" id="lch-legend"></div>
    <div class="viz-readout" id="lch-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("lch-chart");
    if (!host) return;
    var readout = document.getElementById("lch-readout");
    var legend = document.getElementById("lch-legend");
    var rows = window.SurvData.myeloma;
    var which = "hb";
    var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];

    function groups() {
      if (which === "hb") {
        return [
          { name: "Hb ≤ 7", f: function (d) { return d.hb <= 7; } },
          { name: "7 < Hb ≤ 10", f: function (d) { return d.hb > 7 && d.hb <= 10; } },
          { name: "10 < Hb ≤ 13", f: function (d) { return d.hb > 10 && d.hb <= 13; } },
          { name: "Hb > 13", f: function (d) { return d.hb > 13; } },
        ];
      }
      return [
        { name: "Bun ≤ 15", f: function (d) { return d.bun <= 15; } },
        { name: "15 < Bun ≤ 25", f: function (d) { return d.bun > 15 && d.bun <= 25; } },
        { name: "25 < Bun ≤ 45", f: function (d) { return d.bun > 25 && d.bun <= 45; } },
        { name: "Bun > 45", f: function (d) { return d.bun > 45; } },
      ];
    }

    function draw() {
      var gs = groups();
      var series = [];
      gs.forEach(function (g, k) {
        var sub = rows.filter(g.f);
        if (sub.length < 3) return;
        var km = window.Surv.km(sub.map(function (d) { return d.time; }), sub.map(function (d) { return d.status; }));
        var pts = [];
        km.steps.forEach(function (s) {
          if (s.d > 0 && s.S > 0 && s.S < 1) pts.push([Math.log(s.t), Math.log(-Math.log(s.S))]);
        });
        if (pts.length) series.push({ g: g, pts: pts, color: colors[k], n: sub.length, ev: km.events });
      });
      var all = series.reduce(function (a, s) { return a.concat(s.pts); }, []);
      var xlo = Math.min.apply(null, all.map(function (p) { return p[0]; }));
      var xhi = Math.max.apply(null, all.map(function (p) { return p[0]; }));
      var ylo = Math.min.apply(null, all.map(function (p) { return p[1]; }));
      var yhi = Math.max.apply(null, all.map(function (p) { return p[1]; }));
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 320, margin: { top: 24, right: 26, bottom: 52, left: 66 },
        xDomain: [xlo - 0.1, xhi + 0.1], yDomain: [ylo - 0.15, yhi + 0.15],
        xTicks: 5, yTicks: 5,
        xLabel: "log t", yLabel: "log Ĥ(t)",
      });
      c.setScales([xlo - 0.1, xhi + 0.1], [ylo - 0.15, yhi + 0.15]).axes();
      series.forEach(function (s) {
        c.step(s.pts, { color: s.color, width: 2.2 });
        c.dots(s.pts, { color: s.color, r: 2.6 });
      });
      legend.innerHTML = series.map(function (s) {
        return '<span class="item"><span class="swatch" style="background:' + s.color + '"></span>' +
          s.g.name + '（n=' + s.n + '，事件 ' + s.ev + '）</span>';
      }).join("");
      readout.innerHTML =
        "<span><span class='k'>分组变量</span><b>" + (which === "hb" ? "Hb" : "Bun") + "</b></span>" +
        "<span><span class='k'>曲线数</span><b>" + series.length + "</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>判断标准：曲线大致平行 ⟹ 比例风险；某条在尾部翘起 ⟹ 该组尾部估计不稳（观测太少），先看风险人数再下结论。</span>";
    }
    document.querySelectorAll("[data-g]").forEach(function (b) {
      b.addEventListener("click", function () {
        which = b.getAttribute("data-g");
        document.querySelectorAll("[data-g]").forEach(function (x) { x.classList.toggle("on", x === b); });
        draw();
      });
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：切到"按 Bun 四组"，四条曲线明显不平行——Bun 高的一组在尾部急速上升。这**不一定**说明比例风险不成立，也可能只是那一组尾部只有两三个人。判断"平行"时必须同时看每条曲线末端的风险人数，否则会把"估计不稳"误读成"比例风险不成立"。

### 4.4.2 用 Schoenfeld 残差看图

Grambsch 和 Therneau (1994) 证明：

$$
\mathrm{E}\left(r^*_{Sji}\right)\approx\beta_j(t_i)-\hat\beta_j \tag{4.18}
$$

其中 $\beta_j(t)$ 是"若允许系数随时间变化"时的时变系数。于是：

> 把缩放 Schoenfeld 残差对生存时间作图（加平滑曲线）。**若曲线是水平线**，说明 $\beta_j(t)$ 不随时间变，比例风险成立；若单调上升或下降，说明系数在漂移。

这是 4.4.3 正式检验的图形版本，比 4.4.1 的 log-cumulative hazard 图更有针对性：它校正了其他协变量，而且**每个变量一张图**，能指出是哪个变量出了问题。

例 4.10（透析数据）：Age 与 Sex 的缩放 Schoenfeld 残差对拔管时间作图，平滑曲线几乎水平，没有非比例风险的迹象。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.8　缩放 Schoenfeld 残差对时间（透析数据）</p>
    <p class="viz-sub">切换变量与时间尺度。水平虚线是 0；曲线若系统性偏离 0，提示该变量的系数随时间变化。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn on" data-v="0">Age</button>
        <button class="btn" data-v="1">Sex</button>
      </div>
      <div class="ctl" style="min-width:180px">
        <label for="ph-scale">时间尺度</label>
        <select id="ph-scale">
          <option value="identity">原尺度 t</option>
          <option value="log">log t</option>
          <option value="rank">秩次</option>
          <option value="km" selected>1 − S(t−)（cox.zph 默认）</option>
        </select>
      </div>
    </div>
    <div id="sch-chart"></div>
    <div class="viz-readout" id="sch-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("sch-chart");
    if (!host) return;
    var readout = document.getElementById("sch-readout");
    var rows = window.SurvData.dialysis;
    var fit = window.Surv.coxFit(rows, ["age", "sex"], { ties: "breslow" });
    var r = window.Surv.coxResiduals(rows, fit);
    var vi = 0, scale = "km";

    function transformed() {
      var ev = [];
      rows.forEach(function (d, i) { if (d.status === 1) ev.push(i); });
      var t = ev.map(function (i) { return rows[i].time; });
      if (scale === "log") return ev.map(function (_, k) { return Math.log(t[k]); });
      if (scale === "rank") {
        var sorted = t.slice().sort(function (a, b) { return a - b; });
        return ev.map(function (_, k) {
          var lo = sorted.indexOf(t[k]), hi = sorted.lastIndexOf(t[k]);
          return (lo + hi) / 2 + 1;
        });
      }
      if (scale === "km") {
        var km = window.Surv.km(rows.map(function (d) { return d.time; }), rows.map(function (d) { return d.status; }));
        return ev.map(function (_, k) {
          var S = 1;
          km.steps.forEach(function (s) { if (s.t < t[k]) S = s.S; });
          return 1 - S;
        });
      }
      return t;
    }

    function draw() {
      var ev = [];
      rows.forEach(function (d, i) { if (d.status === 1) ev.push(i); });
      var xs = transformed();
      var ys = ev.map(function (i) { return r.rSstar[i][vi]; });
      var pts = xs.map(function (x, k) { return [x, ys[k]]; });
      var order = pts.map(function (p, k) { return [p[0], p[1], k]; })
        .sort(function (a, b) { return a[0] - b[0]; });
      var sx = order.map(function (p) { return p[0]; });
      var sy = order.map(function (p) { return p[1]; });
      var sm = window.Surv.lowess(sx, sy, 0.85);
      var xlo = Math.min.apply(null, sx), xhi = Math.max.apply(null, sx);
      var ylo = Math.min.apply(null, sy), yhi = Math.max.apply(null, sy);
      var pad = Math.max(0.02, (yhi - ylo) * 0.18);
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 300, margin: { top: 24, right: 28, bottom: 50, left: 66 },
        xDomain: [xlo, xhi], yDomain: [ylo - pad, yhi + pad], xTicks: 5, yTicks: 5,
        xLabel: { identity: "拔管时间（天）", log: "log t", rank: "秩次", km: "1 − Ŝ(t⁻)" }[scale],
        yLabel: "r*_S" + (vi + 1) + "i（" + (vi ? "Sex" : "Age") + "）",
      });
      c.setScales([xlo, xhi], [ylo - pad, yhi + pad]).axes();
      c.hline(0, { color: "var(--line-strong)", dash: "4 4" });
      c.dots(pts, { color: "var(--series-1)", r: 4.2 });
      c.line(sx.map(function (x, k) { return [x, sm[k]]; }), { color: "var(--series-2)", width: 2.6 });
      var drift = sm[sm.length - 1] - sm[0];
      readout.innerHTML =
        "<span><span class='k'>变量</span><b>" + (vi ? "Sex" : "Age") + "</b></span>" +
        "<span><span class='k'>事件数</span><b>" + ev.length + "</b></span>" +
        "<span><span class='k'>平滑曲线端点差</span><b>" + drift.toFixed(3) + "</b></span>" +
        "<span><span class='k'>$\\hat\\beta$</span><b>" + fit.beta[vi].toFixed(3) + "</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        (Math.abs(drift) < 0.05 ? "接近水平：该变量的比例风险假定未见异常" : "有明显斜率：提示系数随时间变化") + "</span>";
    }
    document.querySelectorAll("[data-v]").forEach(function (b) {
      b.addEventListener("click", function () {
        vi = +b.getAttribute("data-v");
        document.querySelectorAll("[data-v]").forEach(function (x) { x.classList.toggle("on", x === b); });
        draw();
      });
    });
    document.getElementById("ph-scale").addEventListener("change", function (e) {
      scale = e.target.value; draw();
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：Sex 只有 12 个点，其中 6 个是 0，平滑曲线的"斜率"几乎完全由前 6 个点决定。**Schoenfeld 残差图在事件数少时极不稳定**，这时正式检验的 P 值反而更可信（因为它把不确定性算进去了）。

### 4.4.3 非比例风险的正式检验：Grambsch–Therneau

把"系数线性依赖时间"写成

$$
\beta_j(t_i)=\beta_j+\nu_j(t_i-\bar t)
$$

则 $\mathrm{E}(r^*_{Sji})=\nu_j(t_i-\bar t)$，检验 $\nu_j=0$ 就是检验比例风险。GT 统计量是

$$
\frac{\left\{\sum_{i=1}^d(\tau_i-\bar\tau)\,r^*_{Sji}\right\}^2}{d\,\mathrm{var}(\hat\beta_j)\sum_{i=1}^d(\tau_i-\bar\tau)^2} \tag{4.19}
$$

在 $H_0$ 下服从 $\chi^2_1$。其中 $\tau_1,\dots,\tau_d$ 是 $d$ 个事件时间，$\bar\tau$ 是它们的均值。

全局检验把各变量的信息合起来：

$$
\frac{(\boldsymbol\tau-\bar\tau)'\boldsymbol S\,\mathrm{var}(\hat{\boldsymbol\beta})\,\boldsymbol S'(\boldsymbol\tau-\bar\tau)}{\sum_{i=1}^d(\tau_i-\bar\tau)^2/d} \tag{4.20}
$$

其中 $\boldsymbol S$ 是 $d\times p$ 的**未缩放** Schoenfeld 残差矩阵，服从 $\chi^2_p$。

例 4.11（透析数据）：

- $\mathrm{var}(\hat\beta_{\text{Age}})=0.000688$，$\mathrm{var}(\hat\beta_{\text{Sex}})=1.20099$；
- $\sum(\tau_i-\bar\tau)^2=393418.92$；
- 式 (4.19)：Age 得 0.811（$P=0.368$），Sex 得 0.224（$P=0.636$）；
- 式 (4.20) 的分子为 26578.805（书中；我们复算 26593.47，差异来自缩放残差的舍入），统计量 0.811，$\chi^2_2$ 下 $P=0.667$。

结论：两个变量都没有非比例风险的证据。

> **复算说明（重要）**：**R 的 `cox.zph()` 给出的数不是式 (4.19)/(4.20) 的数**。原因是 `cox.zph` 用的不是这个公式，而是"在模型里加入 $g(t)\cdot X$ 后对新增系数做得分检验"，分母来自完整的信息矩阵；而且它默认把时间换成 $g(t)=1-\hat S(t^-)$（`transform="km"`），不是原时间。同一份透析数据：

<div class="table-wrap">

| 时间尺度 | 式 (4.19) Age | 式 (4.19) Sex | 式 (4.20) 全局 | `cox.zph` Age | `cox.zph` Sex | `cox.zph` 全局 |
|---|---:|---:|---:|---:|---:|---:|
| 原尺度 $t$ | **0.811** | **0.224** | **0.811** | 2.139 | 0.388 | 2.355 |
| $\log t$ | 0.445 | 0.174 | 0.454 | 0.549 | 0.096 | 0.659 |
| 秩次 | 0.460 | 0.293 | 0.514 | 0.499 | 0.343 | 0.919 |
| $1-\hat S(t^-)$ | 0.524 | 0.302 | 0.571 | 0.650 | 0.343 | 1.125 |

</div>

只有第一行第一列（原尺度 + 书中公式）能复现书中的 0.811/0.224/0.811。**两套数都对，只是问的问题略有不同**：

- 式 (4.19)/(4.20) 是"残差与时间的加权协方差有多大"，分母用 $\mathrm{var}(\hat\beta_j)$ 的简单缩放；
- `cox.zph` 是"加入时变项后模型能改进多少"的得分检验，分母用完整信息矩阵，因此自动处理了变量间的相关。

实践建议：**报告时写清用的哪一种、哪个时间尺度**。若审稿人拿 `cox.zph` 的数来对书上的 0.811，你会需要这一页。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.9　两套比例风险检验的对照（透析数据）</p>
    <p class="viz-sub">左：书中式 (4.19)/(4.20)；右：R 的 <code>cox.zph</code> 得分检验。切换时间尺度，看两套数如何变化。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:190px">
        <label for="gt-scale">时间尺度</label>
        <select id="gt-scale">
          <option value="identity" selected>原尺度 t</option>
          <option value="log">log t</option>
          <option value="rank">秩次</option>
          <option value="km">1 − S(t−)</option>
        </select>
      </div>
    </div>
    <div id="gt-chart"></div>
    <div class="viz-readout" id="gt-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("gt-chart");
    if (!host) return;
    var readout = document.getElementById("gt-readout");
    var rows = window.SurvData.dialysis;
    var fit = window.Surv.coxFit(rows, ["age", "sex"], { ties: "breslow" });
    var scale = "identity";

    function draw() {
      var a = window.Surv.phTest(rows, fit, { transform: scale });
      var b = window.Surv.phTestScore(rows, fit, { transform: scale });
      var labels = ["Age", "Sex", "全局"];
      var left = [a.perVar[0].chisq, a.perVar[1].chisq, a.global.chisq];
      var right = [b.perVar[0].chisq, b.perVar[1].chisq, b.global.chisq];
      // 纵轴要同时容纳柱高与两条 5% 临界值，否则参考线会画到坐标区外
      var hi = Math.max(Math.max.apply(null, left.concat(right)) * 1.18, 6.4);
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 320, margin: { top: 34, right: 30, bottom: 52, left: 64 },
        xDomain: [0, 3], yDomain: [0, hi], xTicks: 3, yTicks: 6,
        xLabel: "", yLabel: "χ²",
        xFormat: function (v) { return ""; },
      });
      c.setScales([0, 3], [0, hi]).axes();
      // 每组两根柱，居中在 k+0.5 两侧
      left.forEach(function (v, k) {
        c.rect(k + 0.17, 0, 0.30, v, { color: "var(--series-1)", opacity: 0.92, radius: 3 });
        c.rect(k + 0.53, 0, 0.30, right[k], { color: "var(--series-2)", opacity: 0.92, radius: 3 });
        c.label(k + 0.17, v, v.toFixed(2), { dy: -7, anchor: "middle", color: "var(--series-1)" });
        c.label(k + 0.53, right[k], right[k].toFixed(2), { dy: -7, anchor: "middle", color: "var(--series-2)" });
      });
      labels.forEach(function (s, k) {
        c.label(k + 0.5, 0, s, { anchor: "middle", dy: 20, color: "var(--ink-2)" });
      });
      // 5% 临界值
      var crit1 = 3.841, crit2 = 5.991;
      c.hline(crit1, { color: "var(--ink-3)", dash: "5 4" });
      c.label(2.96, crit1, "χ²(1) 5%", { anchor: "end", dy: -5, color: "var(--ink-3)" });
      c.hline(crit2, { color: "var(--ink-3)", dash: "2 3" });
      c.label(2.96, crit2, "χ²(2) 5%", { anchor: "end", dy: -5, color: "var(--ink-3)" });
      readout.innerHTML =
        "<span><span class='k'>式 (4.19)/(4.20)</span><b>" + left.map(function (v) { return v.toFixed(3); }).join(" / ") + "</b></span>" +
        "<span><span class='k'>cox.zph 得分检验</span><b>" + right.map(function (v) { return v.toFixed(3); }).join(" / ") + "</b></span>" +
        "<span><span class='k'>P（书公式，全局）</span><b>" + a.global.p.toFixed(3) + "</b></span>" +
        "<span><span class='k'>P（cox.zph，全局）</span><b>" + b.global.p.toFixed(3) + "</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>蓝 = 书中公式，橙 = cox.zph。两者在“是否显著”上通常一致，但数值可以差一倍以上。</span>";
    }
    document.getElementById("gt-scale").addEventListener("change", function (e) {
      scale = e.target.value; draw();
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：在原尺度下，书中公式给 Age 0.811，`cox.zph` 给 2.139——差 2.6 倍。切到 $1-\hat S(t^-)$ 尺度，两者变成 0.524 与 0.650，接近多了。这说明**差异主要来自时间尺度与检验构造**，不是数据或软件出错。

### 4.4.4 加入时变变量

最直接的检验思路：如果比例风险成立，那么"协变量 × 时间"这一项的系数应当为 0。把它加进模型，检验它显不显著。

两组比较的情形。设 $X_1$ 是新治疗指示（标准 = 0，新 = 1），模型

$$
h_i(t)=\exp(\beta_1x_{1i})h_0(t) \tag{4.21}
$$

加入时变变量 $X_2=X_1t$：

$$
h_i(t)=\exp(\beta_1x_{1i}+\beta_2x_{2i})h_0(t) \tag{4.22}
$$

此时相对风险

$$
\frac{h_{\text{新}}(t)}{h_{\text{标准}}(t)}=\exp(\beta_1+\beta_2t) \tag{4.23}
$$

- $\beta_2<0$：相对风险随时间下降（新治疗的优势越来越明显）；
- $\beta_2>0$：相对风险随时间上升；
- $\beta_2=0$：回到比例风险。

所以**检验 $\beta_2=0$ 就是检验比例风险**。

数值上更稳的写法是用 $X_2=X_1(t-t_0)$：

$$
\frac{h_{\text{新}}(t)}{h_{\text{标准}}(t)}=\exp\{\beta_1+\beta_2(t-t_0)\}
$$

此时 $e^{\beta_1}$ 是"时刻 $t_0$ 处的相对风险"。$t_0$ 常取事件时间的均值或中位数，这样 $\beta_1$ 与 $\beta_2$ 的相关性低，迭代更稳。

> **注意 $\beta_2$ 不变**：把 $X_1t$ 换成 $X_1(t-t_0)=X_1t-t_0X_1$，只是把 $-t_0X_1$ 这一项并进了 $\beta_1X_1$。所以 $\hat\beta_2$ 及其标准误、$-2\log\hat L$ 都完全不变，变的只有 $\hat\beta_1$ 的含义（从"$t=0$ 处的效应"变成"$t_0$ 处的效应"）。本例中 $\hat\beta_{T}=0.000447$，两种写法一致；$\hat\beta_{\text{Age}}$ 则从 0.0332 变成 0.0656。

连续变量同理：在含 $X$ 的模型里加 $Xt$，检验其系数是否为 0。

> **最关键的技术细节**：**不能**用观测到的生存时间直接算 $X_it_i$ 然后当成普通协变量放进 `coxph()`。因为时变变量在每个事件时刻都要取**当时**的值，而观测到的 $t_i$ 只是最后一个时刻。正确的做法是把数据展开成"计数过程"格式 $(t_{\text{start}},t_{\text{stop}},\delta]$，每个个体在相邻事件时刻之间切成一段，每段用该段的 $t_{\text{stop}}$ 计算 $X(t)$。R 里用 `survSplit()`，第 8 章会详细讲。

例 4.12（透析数据）：

- 基准模型 Age + Sex：$-2\log\hat L=34.468$；
- 加 $T_{\text{age}}=\text{Age}\times t$：$-2\log\hat L=32.006$，下降 2.462，$\chi^2_1$ 下 $P=0.117$；
- 加 $T_{\text{sex}}=\text{Sex}\times t$：$-2\log\hat L=34.104$，下降 0.364，$P=0.546$。

两个都不显著，与 4.4.1–4.4.3 的结论一致。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.10　时变系数下的相对风险</p>
    <p class="viz-sub">式 (4.23)：$\mathrm{HR}(t)=\exp(\beta_1+\beta_2t)$。拖动 $\beta_2$，看风险比如何随时间漂移；$\beta_2=0$ 就是比例风险。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:220px">
        <label for="b2">$\beta_2$（时间交互系数）<output id="b2-out">0.000</output></label>
        <input type="range" id="b2" min="-0.02" max="0.02" step="0.001" value="0">
      </div>
      <div class="ctl" style="min-width:180px">
        <label for="b1">$\beta_1$（$t=0$ 处的对数 HR）<output id="b1-out">−0.693</output></label>
        <input type="range" id="b1" min="-1.5" max="0.7" step="0.05" value="-0.693">
      </div>
    </div>
    <div id="td-chart"></div>
    <div class="viz-readout" id="td-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("td-chart");
    if (!host) return;
    var readout = document.getElementById("td-readout");
    var b2 = 0, b1 = -0.693;

    function draw() {
      var tmax = 550;
      var pts = [];
      for (var t = 0; t <= tmax; t += 5) pts.push([t, Math.exp(b1 + b2 * t)]);
      var hi = Math.max.apply(null, pts.map(function (p) { return p[1]; }));
      hi = Math.min(hi, 8);
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 300, margin: { top: 24, right: 30, bottom: 50, left: 66 },
        xDomain: [0, tmax], yDomain: [0, Math.max(2, hi * 1.1)], xTicks: 6, yTicks: 5,
        xLabel: "时间 t（天）", yLabel: "相对风险 exp(β₁+β₂t)",
      });
      c.setScales([0, tmax], [0, Math.max(2, hi * 1.1)]).axes();
      c.hline(1, { color: "var(--line-strong)", dash: "4 4" });
      c.line(pts, { color: "var(--series-1)", width: 2.8 });
      // 半衰期标注
      if (Math.abs(b2) > 1e-9) {
        var tHalf = -Math.log(2) / b2;
        if (tHalf > 0 && tHalf < tmax) {
          c.vline(tHalf, { color: "var(--series-2)", dash: "4 4" });
          c.label(tHalf, Math.exp(b1 + b2 * tHalf), "HR 减半", { dx: 6, dy: -8, color: "var(--series-2)" });
        }
      }
      var hrEnd = Math.exp(b1 + b2 * tmax);
      readout.innerHTML =
        "<span><span class='k'>$\\beta_1$</span><b>" + b1.toFixed(3) + "</b></span>" +
        "<span><span class='k'>$\\beta_2$</span><b>" + b2.toFixed(3) + "</b></span>" +
        "<span><span class='k'>$t=0$ 处 HR</span><b>" + Math.exp(b1).toFixed(3) + "</b></span>" +
        "<span><span class='k'>$t=550$ 处 HR</span><b>" + hrEnd.toFixed(3) + "</b></span>" +
        "<span><span class='k'>结论</span><b>" +
        (Math.abs(b2) < 1e-9 ? "比例风险（HR 恒定）" : (b2 < 0 ? "HR 随时间下降" : "HR 随时间上升")) +
        "</b></span>";
    }
    document.getElementById("b2").addEventListener("input", function (e) {
      b2 = +e.target.value;
      document.getElementById("b2-out").textContent = b2.toFixed(3);
      draw();
    });
    document.getElementById("b1").addEventListener("input", function (e) {
      b1 = +e.target.value;
      document.getElementById("b1-out").textContent = b1.toFixed(3);
      draw();
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：把 $\beta_2$ 从 0 拉到 −0.005，HR 在 550 天里从 0.50 掉到 0.03——**"平均 HR"这种汇总在非比例风险下几乎没有意义**。这正是第 11 章要处理的问题（限制平均生存时间、风险比随时间变化时的报告方式）。

---

## 4.5 建议：常规做什么，深入做什么

作者在 4.5 节给了一份"该用哪些诊断"的清单，可以整理成下表：

| 目的 | 常规 | 深入 |
|---|---|---|
| 整体拟合 | 偏差残差对风险评分 | Cox-Snell 累积风险图；残差对时间/秩/协变量 |
| 单个参数的影响 | — | 该参数的 delta-beta 对时间秩作图 |
| 整组参数的影响 | — | $\lvert l_{\max}\rvert$ 对时间秩（或协变量）作图 |
| 比例风险（初筛） | 对数累积风险图 | — |
| 比例风险（正式） | 缩放 Schoenfeld 残差图 + GT 检验 | 时变变量法；分段时间模型 |

> **作者的观点**：偏差残差对风险评分的图，**通常比 Cox-Snell 的累积风险图信息更多**。理由是前者直接指向"哪些观测拟合不好、它们的协变量长什么样"，后者只能回答"整体形状歪没歪"，而且对中等程度的模型错误不敏感。

还有一句值得抄下来：

> 一旦模型确定、检验通过，建模的最后一步是**与领域专家一起批判性地审视模型**——它是否是一个可被接受的、对底层生存数据的概括。统计诊断只能排除明显的错误，不能证明模型"正确"。

---

## 4.6 延伸阅读

作者列出的主要文献（按主题）：

- **残差理论**：Cox & Snell (1968) 的一般定义；Kay (1977)、Crowley & Hu (1977) 的早期应用；Crowley & Storer (1983) 的经验评估（结论是 Cox-Snell 累积风险图不敏感）；Lagakos (1981) 的小样本反例。
- **鞅残差**：Barlow & Prentice (1988)；Therneau, Grambsch & Fleming (1990)（同时提出偏差残差）。
- **Schoenfeld 残差**：Schoenfeld (1982)；Grambsch & Therneau (1994) 的缩放与检验。
- **影响诊断**：Cain & Lange (1984)、Reid & Crépeau (1985)、Storer & Crowley (1985)、Pettitt & Bin Daud (1989, 1990)、Weissfeld (1990)。
- **平滑**：Cleveland (1979) 的 LOWESS。
- **拟合优度检验**：Schoenfeld (1980)、Andersen (1982)、Gill & Schumacher (1987)、Grønnesby & Borgan (1996)、May & Hosmer (1998) 等；综述见 Lin & Wei (1991)。
- **计数过程视角**：Fleming & Harrington (2005)、Therneau & Grambsch (2000)。这两本是本章内容的标准参考书。

> **教学补充**：现代 R 生态里，`survival::cox.zph()` 是最常用的比例风险检验，`survminer::ggcoxzph()` 画图；影响诊断用 `survival::resid(type="dfbeta")` 与 `dfbetas`。`influence()` 与 `dfbeta()` 在 `survival` 包中对 `coxph` 对象都有方法。本书的 $l_{\max}$ 没有现成函数，需要按式 (4.16) 自己算（见 `code/chapter-04.R` 第 8 节）。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 4.1　辨认残差</div>
<p>下面四个数值来自同一个 Cox 模型的同一名患者。判断它们分别是哪种残差，并说明理由：</p>
<p>(a) $0.62$；(b) $-0.38$；(c) $-0.71$；(d) $1.85$（该患者是事件，$\hat H_i(t_i)=0.38$）。</p>
<details><summary>展开答案</summary>
<div>
<p>先由 $\hat H_i(t_i)=0.38$、$\delta=1$ 算出可以确定的三类：</p>
<p>$$r_C=0.38,\qquad r_M=\delta-r_C=1-0.38=0.62,\qquad r_D=\operatorname{sgn}(0.62)\sqrt{-2\{0.62+\log(0.38)\}}\approx1.85$$</p>
<p>于是 <strong>(a) 是鞅残差 0.62</strong>，<strong>(d) 是偏差残差 1.85</strong>。剩下的 (b) $-0.38$ 与 (c) $-0.71$ 只能是 Schoenfeld 或得分残差：两者都可正可负，量级由协变量的尺度决定。</p>
<p>区分它们看"是否只在事件时刻有定义"。Schoenfeld 残差对删失观测无定义、对最后一个事件恒为 0，取值就是 $x_{ji}-\hat a_{ji}$，通常与协变量的原始尺度同量级；得分残差对每个观测都有定义，且全列之和为 0，量级往往更大（它累积了该个体在风险集里的全部贡献）。<strong>(c) $-0.71$ 是 Schoenfeld 残差</strong>（假定该协变量取值为 0/1 或个位数尺度），<strong>(b) $-0.38$ 是得分残差</strong>。</p>
<p><strong>注意</strong>：单看数值无法唯一判定——同样的数可以由不同的协变量尺度产生。真正的判据是定义与结构性质：$r_C\geqslant0$、$r_M=\delta-r_C\leqslant1$、Schoenfeld 有结构性缺失与零、得分残差列和为 0。</p>
<p><strong>关键判别</strong>：Cox-Snell 非负；鞅残差 $\leqslant1$ 且与 Cox-Snell 满足 $r_M=\delta-r_C$；偏差残差是鞅残差的单调变换，$|r_D|$ 通常比 $|r_M|$ 大；Schoenfeld 与得分残差可正可负、量级由协变量尺度决定。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.2　Cox-Snell 的分布</div>
<p>设 $T\sim\mathrm{Exp}(\lambda)$，$H(t)=\lambda t$。证明 $Y=H(T)$ 服从 $\mathrm{Exp}(1)$，并说明这对 Cox-Snell 残差意味着什么。</p>
<details><summary>展开答案</summary>
<div>
<p>$S(t)=e^{-\lambda t}$，所以 $\mathrm{P}(Y>y)=\mathrm{P}(\lambda T>y)=\mathrm{P}(T>y/\lambda)=e^{-\lambda\cdot y/\lambda}=e^{-y}$。这正是 $\mathrm{Exp}(1)$ 的生存函数。</p>
<p>对 Cox-Snell 残差：若模型正确且 $\boldsymbol\beta$、$H_0$ 已知，则 $H_i(T_i)=\exp(\boldsymbol\beta'\boldsymbol x_i)H_0(T_i)$ 服从 $\mathrm{Exp}(1)$，均值与方差都为 1。用 $\hat{\boldsymbol\beta}$、$\hat H_0$ 代替后只是近似。注意这个结论**不要求**基线是指数分布——它对任何 $H_0$ 都成立，这是 PIT 的威力。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.3　手算五个残差</div>
<p>六个个体，生存时间与协变量如下（$\ast$ 表示删失）：</p>
<div class="table-wrap">
<table><thead><tr><th>个体</th><th>$t$</th><th>$\delta$</th><th>$x$</th></tr></thead><tbody>
<tr><td>1</td><td>1</td><td>1</td><td>1</td></tr>
<tr><td>2</td><td>2</td><td>1</td><td>0</td></tr>
<tr><td>3</td><td>3</td><td>0 $\ast$</td><td>1</td></tr>
<tr><td>4</td><td>4</td><td>1</td><td>0</td></tr>
<tr><td>5</td><td>5</td><td>0 $\ast$</td><td>1</td></tr>
<tr><td>6</td><td>6</td><td>1</td><td>0</td></tr>
</tbody></table>
</div>
<p>拟合 Cox 模型得 $\hat\beta=-0.3401$（$\mathrm{se}=1.236$），$-2\log\hat L=8.921$，即 $e^{\hat\beta}=0.7117$。</p>
<p>(a) 用 Breslow 基线算六人的 $r_C$、$r_M$、$r_D$；(b) 算 $t=1$ 与 $t=2$ 处的 Schoenfeld 残差；(c) 验证 $\sum r_M=0$、$\sum r_U=0$、$\sum r_S=0$。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a) 先算基线。</strong>Breslow 增量是 $d_j/S_0(\hat\beta)$，其中 $S_0=\sum_{l\in R(t_j)}\exp(\hat\beta x_l)$：</p>
<div class="table-wrap">
<table><thead><tr><th>事件时刻</th><th>风险集</th><th>$S_0$</th><th>增量 $1/S_0$</th><th>$\hat H_0(t)$</th></tr></thead><tbody>
<tr><td>1</td><td>1,2,3,4,5,6</td><td>$3(0.7117)+3=5.1350$</td><td>0.1947</td><td>0.1947</td></tr>
<tr><td>2</td><td>2,3,4,5,6</td><td>$2(0.7117)+3=4.4233$</td><td>0.2261</td><td>0.4208</td></tr>
<tr><td>4</td><td>4,5,6</td><td>$0.7117+2=2.7117$</td><td>0.3688</td><td>0.7896</td></tr>
<tr><td>6</td><td>6</td><td>$1$</td><td>1.0000</td><td>1.7896</td></tr>
</tbody></table>
</div>
<p>再乘 $\exp(\hat\beta x_i)$（$x=1$ 的三人乘 0.7117，$x=0$ 的三人乘 1）：</p>
<div class="table-wrap">
<table><thead><tr><th>个体</th><th>$\hat H_0(t_i)$</th><th>$r_C$</th><th>$r_M=\delta-r_C$</th><th>$r_D$</th></tr></thead><tbody>
<tr><td>1</td><td>0.1947</td><td>0.1386</td><td>0.8614</td><td>1.493</td></tr>
<tr><td>2</td><td>0.4208</td><td>0.4208</td><td>0.5792</td><td>0.757</td></tr>
<tr><td>3</td><td>0.4208</td><td>0.2995</td><td>−0.2995</td><td>−0.774</td></tr>
<tr><td>4</td><td>0.7896</td><td>0.7896</td><td>0.2104</td><td>0.227</td></tr>
<tr><td>5</td><td>0.7896</td><td>0.5619</td><td>−0.5619</td><td>−1.060</td></tr>
<tr><td>6</td><td>1.7896</td><td>1.7896</td><td>−0.7896</td><td>−0.644</td></tr>
</tbody></table>
</div>
<p>偏差残差以个体 1 为例：$\sqrt{-2\{0.8614+\log 0.1386\}}=\sqrt{-2(0.8614-1.9758)}=\sqrt{2.2288}=1.493$。</p>
<p><strong>(b)</strong> $t=1$：风险集是全部六人，加权均值</p>
<p>$$\hat a_{11}=\frac{3\times0.7117\times1}{5.1350}=0.4158,\qquad r_{S11}=1-0.4158=0.584$$</p>
<p>$t=2$：风险集为 2–6 号（两个 $x=1$），</p>
<p>$$\hat a_{12}=\frac{2\times0.7117}{4.4233}=0.3218,\qquad r_{S21}=0-0.3218=-0.322$$</p>
<p>$t=4$ 时 $\hat a=0.7117/2.7117=0.2624$，$r_{S41}=-0.262$；$t=6$ 时风险集只有 6 号，$\hat a=x=0$，$r_{S61}=0$。</p>
<p><strong>(c)</strong> 鞅残差之和 $=0.8614+0.5792-0.2995+0.2104-0.5619-0.7896=0$；得分残差之和与 Schoenfeld 之和同样为 0（在 $\hat\beta$ 处得分方程成立）。</p>
<p><strong>要点</strong>：第一个事件者的 Schoenfeld 残差不必为 0（这里风险集有六人），最后一个事件者必为 0（风险集只剩自己）。这与 4.1.5 的说明一致。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.4　为什么 Sex 的残差是 0</div>
<p>透析数据中，为什么 Sex 的 Schoenfeld 残差在 30 天以后全是 0？如果数据里 30 天后还有男性，会发生什么？这对"性别效应"的推断意味着什么？</p>
<details><summary>展开答案</summary>
<div>
<p>30 天后风险集里只剩女性（Sex = 2），所以 $\hat a_{2i}=2$；而事件个体也是女性，$x_{2i}=2$，故 $r_{S2i}=2-2=0$。</p>
<p>若 30 天后仍有男性，$\hat a_{2i}$ 会落在 1 与 2 之间，残差非零，Schoenfeld 图与 GT 检验都会有更多信息。</p>
<p><strong>推断含义</strong>：Sex 的 12 个事件里，只有前 6 个（30 天内）携带性别对比信息。也就是说，$\hat\beta_{\text{Sex}}$ 实际上是由 6 个事件撑起来的，标准误 1.096 很大、置信区间很宽（$e^{-2.711}=0.066$，95% CI 约 0.008–0.58），这是数据本身的限制，不是模型的问题。这也解释了为什么删掉 2 号或 4 号会让 Sex 的 HR 翻倍——他们俩是仅有的几个"男性 + 早失败"的观测。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.5　空模型的 Cox-Snell 图</div>
<p>证明：对无删失、无并列的 $n$ 个观测，空模型的 Cox-Snell 累积风险图必然落在 $y=x$ 直线上。这说明这张图有什么局限？</p>
<details><summary>展开答案</summary>
<div>
<p>空模型下 $r_{Ci}=\hat H_0(t_i)$。无并列无删失时，KM 为 $\hat S(t_{(k)})=\prod_{j=1}^k\frac{n-j}{n-j+1}=\frac{n-k}{n}$，所以</p>
<p>$$\hat H(t_{(k)})=-\log\frac{n-k}{n}=\sum_{j=1}^{k}\frac{1}{n-j+1}$$</p>
<p>而 $\mathrm{Exp}(1)$ 样本的第 $k$ 个顺序统计量期望为 $\sum_{j=1}^k\frac{1}{n-j+1}$。所以残差的累积风险恰好等于"理论期望值"，图必然是 $y=x$。</p>
<p><strong>局限</strong>：空模型下这张图不提供任何关于"该不该加协变量"的信息；即使真实模型需要协变量，图也是直线。它只能检测"加了协变量之后是否反而变差"这类问题，对"漏掉变量"不敏感。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.6　delta-beta 与真实删除</div>
<p>某 Cox 模型给出 $\hat\beta=0.80$（se 0.25）。删去第 7 个观测后重拟合，$\hat\beta_{(7)}=0.55$。该观测的近似 delta-beta 为 0.18。</p>
<p>(a) 真实变化是多少？(b) 近似低估了百分之多少？(c) 标准化 delta-beta 是多少？怎么解释？(d) 若 $\hat\beta$ 的 Wald $z=3.2$，删掉这个观测后 $z$ 大约变成多少？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $0.80-0.55=0.25$。</p>
<p><strong>(b)</strong> $(0.25-0.18)/0.25=28\%$。一阶近似在杠杆值大的观测上会低估。</p>
<p><strong>(c)</strong> $0.18/0.25=0.72$。意思是"删掉它，$z$ 统计量约下降 0.72"。</p>
<p><strong>(d)</strong> 若标准误基本不变，$z$ 从 3.2 降到约 $3.2-0.72=2.48$——仍然显著（5% 临界值 1.96），但边际性明显减弱。若 $z$ 原本是 2.1，删掉后可能就不到 1.96 了。这就是"一个观测决定显著性"的情形，必须报告两套结果。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.7　GT 检验的自由度</div>
<p>一个含 4 个协变量的 Cox 模型，$n=200$，事件数 $d=60$。对每个变量做式 (4.19) 的检验，得到 $\chi^2$ 值 2.1、0.4、5.9、1.2。</p>
<p>(a) 各自的自由度与 P 值；(b) 全局检验的自由度；(c) 能否把四个 $\chi^2$ 相加当作全局统计量？为什么？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 都是 $\chi^2_1$。$P$ 分别约为 0.147、0.527、0.015、0.273。只有第三个变量在 5% 水平显著。</p>
<p><strong>(b)</strong> $\chi^2_4$。</p>
<p><strong>(c)</strong> <strong>不能。</strong> 式 (4.20) 不是四个式 (4.19) 的简单相加，因为 $\mathrm{var}(\hat{\boldsymbol\beta})$ 有非对角元——变量之间相关，四个检验统计量也相关。直接把 $\chi^2$ 相加会高估全局统计量（相当于假设四个变量正交）。正确做法是用矩阵二次型 (4.20)。</p>
<p><strong>补充</strong>：若四个变量确实正交（$\mathrm{var}$ 为对角阵），那么 (4.20) 退化为四个 (4.19) 之和，这时相加才对。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.8　读对数累积风险图</div>
<p>某研究按治疗组分两层画对数累积风险图，得到两条几乎平行、斜率约为 1.2 的直线，但治疗组整体高 0.4。</p>
<p>(a) 比例风险成立吗？(b) 相对风险是多少？(c) 若两条线在 $t$ 较大处交叉，说明什么？(d) 为什么横轴用 $\log t$ 而不是 $t$？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 平行 ⟹ $\log H_1-\log H_0$ 为常数 ⟹ $H_1/H_0$ 为常数 ⟹ 比例风险成立。</p>
<p><strong>(b)</strong> $\log H_1(t)-\log H_0(t)=0.4$，所以 $H_1/H_0=e^{0.4}=1.492$。而 $H_1/H_0=h_1/h_0=\mathrm{HR}$，故 HR ≈ 1.49。</p>
<p><strong>(c)</strong> 交叉意味着两组的累积风险在某时刻相等，之后反转——这直接违反比例风险（HR 从 &gt;1 变到 &lt;1）。此时 Cox 模型给出的"平均 HR"会接近 1，掩盖了两个方向相反的阶段。应改用分段模型、时变系数或第 11 章的方法。</p>
<p><strong>(d)</strong> 参数模型（指数、Weibull）的 $\log H(t)$ 对 $\log t$ 是直线，用 $\log t$ 作横轴时"直线"对应一类标准模型，"平行"也更容易判断。用 $t$ 作横轴时曲线会弯曲，视觉上不易比较。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.9　时变变量为什么不能直接乘</div>
<p>有人想检验 Age 的比例风险，直接在数据里加一列 <code>Tage = age * time</code>，然后 <code>coxph(Surv(time,status) ~ age + sex + Tage)</code>。为什么这是错的？正确做法是什么？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>错在哪</strong>：Cox 偏似然在每个事件时刻 $t$ 都要计算风险集内每个人的 $X(t)$。时变变量 $X_2(t)=X_1t$ 在 $t=100$ 时的值是 $100X_1$，但一个人若在 $t=50$ 死亡，他的观测行里只有 $t=50$ 时的值 $50X_1$。直接乘观测时间相当于假设"这个人的时变变量在整个随访期都等于终点值"，模型与实际不符。后果可能是迭代不收敛、系数无意义（本例中直接用会得到 $-2\log\hat L=21.35$ 之类的荒谬结果）。</p>
<p><strong>正确做法</strong>：把数据展开成计数过程格式 $(t_{\text{start}},t_{\text{stop}},\delta]$，每个个体在每两个相邻事件时刻之间一段，每段用该段的 $t_{\text{stop}}$ 计算 $X(t)$。R 里：</p>
<pre><code>sp &lt;- survSplit(Surv(time, status) ~ ., data = d,
                cut = unique(d$time[d$time &lt; max(d$time)]))
sp$Tage &lt;- sp$age * sp$time
coxph(Surv(tstart, time, status) ~ age + sex + Tage, data = sp)</code></pre>
<p>本例这样算得 $-2\log\hat L=32.006$，与书中一致。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.10　综合判断</div>
<p>某 Cox 模型（$n=150$，$d=90$，3 个协变量）的诊断结果如下：</p>
<ul>
<li>偏差残差对风险评分：有两个点偏离到 2.8 与 −2.6，其余在 $\pm2$ 内；</li>
<li>某变量的 delta-beta 有一个值 0.42，该变量 se = 0.18；</li>
<li>GT 检验：变量 A 的 $\chi^2_1=6.8$（$P=0.009$），B、C 不显著，全局 $\chi^2_3=8.1$（$P=0.044$）；</li>
<li>缩放 Schoenfeld 残差图：A 的平滑曲线单调上升。</li>
</ul>
<p>请给出你的处理顺序与理由。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>第一步：查数据。</strong> 两个偏差残差 2.8 与 −2.6 对应的观测先核查原始记录。若是录入错误，改正后重跑；若无法确认，标记为可疑但暂不删除。</p>
<p><strong>第二步：量化影响。</strong> delta-beta = 0.42、se = 0.18，标准化后是 2.33——删掉这一个观测会让该变量的 $z$ 统计量变化 2.33，很可能翻转显著性。做一次真实删除拟合，比较两套 $\hat\beta$ 与 HR。若差异有实际意义，两套都报告。</p>
<p><strong>第三步：处理比例风险。</strong> A 的 GT 检验 $P=0.009$ 且 Schoenfeld 图单调上升，两条证据一致，说明 A 的效应随时间变化。全局 $P=0.044$ 主要由 A 驱动（$6.8/8.1$）。可选方案：</p>
<ul>
<li>在模型中加入 $A\times t$（或 $A\times\log t$），报告时变效应；</li>
<li>按随访时间分段拟合，报告各段的 HR；</li>
<li>若 A 是分层变量，改用分层 Cox（第 3 章 3.11.2）；</li>
<li>改用第 11 章的限制平均生存时间等不依赖比例风险的汇总。</li>
</ul>
<p><strong>第四步：不要做的。</strong> 不要因为 $P=0.044$ 就删掉 B、C 或改模型结构；不要只报告"全局检验显著"而不说是哪个变量；不要在未查数据的情况下直接删除那两名患者。</p>
<p><strong>顺序的理由</strong>：数据错误优先于一切统计调整（错了的数据怎么建模都没用）；影响诊断先于模型形式的选择（否则你可能在为一个被单个观测绑架的模型做诊断）；比例风险的修正会改变所有系数，所以要放在最后。</p>
</div>
</details>
</div>

---

## 术语表

| 中文 | English | 说明 |
|---|---|---|
| 残差 | residual | 观测与模型预期之差 |
| Cox-Snell 残差 | Cox-Snell residual | $\exp(\hat\beta'x)\hat H_0(t)$ |
| 修正 Cox-Snell 残差 | modified Cox-Snell residual | 删失观测加 1 或 $\log2$ |
| 鞅残差 | martingale residual | $\delta-r_C$，观测减期望死亡数 |
| 偏差残差 | deviance residual | 鞅残差的对称化变换 |
| Schoenfeld 残差 | Schoenfeld residual | $x-\hat a$，只在事件时刻有定义 |
| 偏残差 | partial residual | Schoenfeld 残差的旧称 |
| 缩放 Schoenfeld 残差 | scaled Schoenfeld residual | $d\,\mathrm{var}(\hat\beta)r_S$ |
| 得分残差 | score residual | 单个观测对得分函数的贡献 |
| 索引图 | index plot | 残差对观测编号的散点图 |
| 累积风险图 | cumulative hazard plot | $\hat H$ 对时间（或残差）作图 |
| 对数累积风险图 | log-cumulative hazard plot | $\log\hat H$ 对 $\log t$ |
| 风险评分 | risk score | $\hat\beta'x$ |
| 强影响观测 | influential observation | 删除后显著改变推断的观测 |
| delta-beta | delta-beta | 删除一个观测对单个系数的近似影响 |
| 标准化 delta-beta | standardised delta-beta | delta-beta 除以标准误 |
| 似然位移 | likelihood displacement | $r_U'\mathrm{var}(\hat\beta)r_U$ |
| 杠杆值 | leverage | 观测在协变量空间中的极端程度 |
| 离群值 | outlier | 与模型预测明显不符的观测 |
| 删除诊断 | deletion diagnostic | 逐一删除观测评估影响 |
| 比例风险 | proportional hazards | 风险比不随时间变化 |
| 非比例风险 | non-proportional hazards | 风险比随时间变化 |
| Grambsch–Therneau 检验 | Grambsch–Therneau test | 基于 Schoenfeld 残差的 PH 检验 |
| zph 检验 | zph test | GT 检验的别称 |
| 时变变量 | time-dependent variable | 取值随时间变化的协变量 |
| 时变系数 | time-varying coefficient | $\beta(t)$ |
| 计数过程格式 | counting process format | $(t_{\text{start}},t_{\text{stop}},\delta]$ 数据布局 |
| LOWESS | locally weighted scatterplot smoothing | 局部加权散点平滑 |
| LOESS | locally estimated scatterplot smoothing | 局部估计散点平滑 |
| 平滑带宽 | smoothing span | 参与局部拟合的点的比例 |
| 删失比例 | censoring proportion | 删失观测占全部观测的比例 |
| 拟合优度 | goodness of fit | 模型对数据的适配程度 |
| 模型诊断 | model diagnostics | 检验模型假定的全套方法 |
| 影响函数 | influence function | 一阶近似下的影响度量 |
| 得分检验 | score test | 在零假设处评估得分函数 |
| 信息矩阵 | information matrix | 对数似然的负二阶导 |
| 特征向量 | eigenvector | $\boldsymbol B$ 的主方向 |
| 基线累积风险 | baseline cumulative hazard | $\hat H_0(t)$ |
| Nelson–Aalen 估计 | Nelson–Aalen estimator | 累积风险的乘积限型估计 |
| 概率积分变换 | probability integral transform | $H(T)\sim\mathrm{Exp}(1)$ 的来源 |

---

## 复习清单

- [ ] 能写出 Cox-Snell 残差，并用 PIT 证明它近似服从 $\mathrm{Exp}(1)$。
- [ ] 能说出两种修正 Cox-Snell 残差各自修正什么、什么时候用哪个。
- [ ] 能写出鞅残差，解释它为什么上界为 1、为什么和为 0、为什么左偏。
- [ ] 能写出偏差残差，说明它比鞅残差好在哪里。
- [ ] 能写出 Schoenfeld 残差与 $\hat a_{ji}$，说明它为什么只在事件时刻有定义。
- [ ] 能解释为什么最后一个事件者的 Schoenfeld 残差必为 0。
- [ ] 能解释透析数据里 Sex 的 Schoenfeld 残差为什么有一串 0。
- [ ] 能写出得分残差，并说明它与 delta-beta 的关系。
- [ ] 能画并解释 Cox-Snell 累积风险图，说清它为什么不敏感、空模型为什么必然落在 $y=x$。
- [ ] 能用偏差残差对风险评分识别拟合不佳的个体。
- [ ] 能用空模型鞅残差 + LOWESS 检查函数形式，并说明斜率方向与系数符号的关系。
- [ ] 能算 delta-beta、$LD_i$、$|l_{\max}|_i$，并说清三者各回答什么问题。
- [ ] 能解释为什么 delta-beta 会低估实际变化（杠杆值大时）。
- [ ] 能复述"发现强影响点后的四条处理原则"。
- [ ] 能画对数累积风险图，并说明"平行 ⟺ 比例风险"的推导。
- [ ] 能写出式 (4.19) 与 (4.20)，数对自由度。
- [ ] 能解释本书公式与 R `cox.zph` 给出不同数值的原因。
- [ ] 能用时变变量法检验比例风险，并说明为什么必须用计数过程格式。
- [ ] 能说出常规诊断与深入诊断的分工（4.5 节的表）。
- [ ] 能对一个"残差 + 影响 + PH 检验"的综合诊断结果给出有条理的处理方案。

---

> **下一讲**：[第 5 章　参数回归模型](05-parametric.html) —— 如果愿意假定一个具体的生存分布，能得到什么？指数、Weibull、AFT 与比例优势模型。
