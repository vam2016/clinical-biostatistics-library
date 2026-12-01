# 第 24 章　模型诊断

> **本章作者**：Dimitris Rizopoulos（Erasmus University Medical Center，荷兰）、Geert Molenberghs（Universiteit Hasselt & KU Leuven，比利时）、Geert Verbeke（KU Leuven & Universiteit Hasselt，比利时）。
> 原书第 24 章，印刷页 547–564（正文 547–561，参考文献 562–563；PDF 物理页 572–589，印刷页 = PDF 页 − 25），译本 `chapter38.html`（167 块，111/111 已译；译本页眉写的是 PDF 物理页 572–589，换算见 README）。
>
> **本章的独特之处**：前面各章都在问「缺失数据下怎样估计」，本章问一个更靠后的问题——**估计完了，怎么检查模型假定？** 答案是：完整数据的残差图在缺失数据下会「继承」缺失机制的性质，MAR 下甚至样本矩都不是总体矩的无偏估计，所以观测残差图里的趋势可能来自退出而不是失拟。作者的办法是「多重填补残差」：在拟合模型下把缺失的纵向反应补成完整数据，再在完整数据上算残差、画诊断图。读的时候要抓住两条线：**观测残差 ≠ 完整残差**，以及**用模型填补再诊断模型不是循环论证**——它检查的是观测部分，不是看不见的缺失部分。

## 学习目标

读完这一讲，你应该能够：

1. 写出边际多元正态模型与线性混合效应模型的层次形式，以及后者蕴含的边际模型；
2. 说明完整数据下协方差结构误设只影响效率、缺失数据下却可能影响无偏性的原因；
3. 区分边际残差、标准化边际残差、受试者特异残差与混合模型的边际残差，并说出各自能检查什么；
4. 解释为什么混合模型的原始残差彼此相关，标准化在什么条件下才能「白化」；
5. 写出缺失指示、退出指示 $d_i$ 与观测/缺失子向量的记号；
6. 说明 MCAR、MAR、NMAR 三种机制下观测残差图分别能得出什么结论；
7. 复述 AIDS 与 PBC 两个残差图的系统趋势，并解释为什么不能直接归因于设计矩阵误设；
8. 写出多重填补残差的后验预测分布 (24.7)，以及在边际模型与随机效应模型下的两种条件分布；
9. 按 S1–S3 描述固定访视时间下的模拟方案，并说明每一步处理的是哪一种不确定性；
10. 解释加权 loess 为什么对填补残差取权重 $1/L$，不取会怎样；
11. 描述随机访视时间下为什么固定网格会扭曲残差图，以及 (24.8)、(24.10)、(24.11) 三个非信息性假定的强弱；
12. 写出 Weibull + Gamma 脆弱性模型 (24.9) 与 S1–S3 的随机访视模拟方案；
13. 说明「用模型填补再诊断模型」为什么不是循环论证，以及它不能检查什么；
14. 用本讲的 R 复算说明表 24.2 可以被公开数据复现，以及观测残差趋势在 MI 残差下消失。

## 先修检查

- **纵向数据与混合模型**：随机截距/随机斜率、边际协方差 $V_i=Z_iDZ_i'+\sigma^2I$、经验贝叶斯预测 $\hat b_i$。见第 15、16 讲；本讲 24.2 会复习，但不从头推导。
- **残差与标准化**：普通线性回归残差、Cholesky 分解、杠杆值。任何回归课的基础。
- **缺失机制**：MCAR/MAR/NMAR、可忽略性。见第 1 讲与第 15 讲。
- **多重填补**：后验预测分布、Rubin 规则、$L$ 次填补。见第 11–14 讲；本讲只用到「从后验预测分布抽样」这一层。
- **生存分析（24.4.2）**：风险函数、Weibull 分布、脆弱性模型、Cox 模型。没学过也不要紧，24.4.2 会给出最小背景；只要理解「访视间隔也是随机变量」即可。
- **R 基础**：本讲 R 脚本用 `nlme` 拟合线性混合模型、用 `survival::pbcseq` 读取 PBC 数据；其余为 base R。

缺先修时，至少记住三句话：**残差图检查的是假定，不是数据**；**缺失数据下观测样本不是目标人群的随机样本**；**填补值不是数据，用它算残差时必须把填补的不确定性算进去**。

---

## 24.1 引言：缺失数据让「检查假定」也变难

### 24.1.1 两类文献的不对称

关于缺失数据的文献，绝大多数在讨论**怎么估计**：选择模型、模式混合模型、共享参数模型、逆概率加权、双重稳健估计……这些内容本手册第 4、8 部分已经覆盖。作者指出，这些工作最重要的教益是：**缺失数据下推断强烈依赖建模假定**，所以敏感性分析很受重视。

但另一件事受到的关注少得多：**缺失数据下怎么诊断模型**。残差的性质在完整数据下被研究得很透，可一旦有缺失，这些性质不一定延续。本章就补这个缺口，重点是**退出（attrition/dropout）情形下的纵向结局**。

### 24.1.2 两个数据集

本章用两个著名的随机纵向研究贯穿全章。先把它们的基本信息放在一张表里：

| 项目 | AIDS 研究 | PBC 研究 |
|---|---|---|
| 受试者 | 467 名 HIV 感染者（对 zidovudine 失败或不耐受） | 312 名原发性胆汁性胆管炎患者 |
| 随机分组 | ddI vs ddC | D-青霉胺 158 vs 安慰剂 154 |
| 纵向结局 | $\sqrt{\text{CD4}}$ 细胞计数 | 血清胆红素的对数 |
| 计划/实际访视 | 入组、2、6、12、18 个月 | 访视时间不固定；平均 6.23 次（SD 3.77） |
| 观测数 | 279 人完成，退出 40.4% | 1,945 个观测；169 人移植或死亡，退出 54.2% |
| 本章模型 | 边际多元正态 + 一阶自回归误差 | 线性混合模型（随机截距、斜率、二次斜率） |

PBC 的退出是**死亡或移植**，作者提醒这类「终止性事件」带来的退出与普通失访不同，Dufouil et al. (2004)、Kurland and Heagerty (2005)、Frangakis et al. (2007) 给了不同处理策略。本章仍把它当作缺失数据处理，但在 24.4.1 会专门讨论「事件之后还有没有潜在结局」这个概念问题。

---

## 24.2 多元模型

### 24.2.1 边际模型与混合效应模型

设 $y_{ij}$ 是受试者 $i$（$i=1,\ldots,N$）在时点 $t_{ij}$（$j=1,\ldots,n_i$）的反应，$y_i=(y_{i1},\ldots,y_{in_i})'$。本章只讲正态连续反应，但思想可以推广。

**边际模型**把简单线性回归直接搬到多元情形：

$$
y_i = X_i\beta + \varepsilon_i^*,\qquad
\varepsilon_i^* \sim N(0,V_i). \tag{24.1}
$$

$X_i$ 是设计矩阵，纵向研究里几乎总含时间效应及其与基线协变量的交互；$\beta$ 的解释与普通线性回归相同。重复测量之间的相关全部放进 $V_i$，可用一阶自回归、复合对称、空间相关等结构。多数情况下 $V_i$ 的参数是滋扰参数。

完整数据下，$V_i$ 结构误设**不影响相合性**，只影响 $\hat\beta$ 的效率。但作者强调：**有缺失时，视缺失机制而定，$V_i$ 必须恰当建模才能保证 $\beta$ 的估计无偏**（Fitzmaurice, Laird, and Ware 2004）。这是本章反复出现的主题——完整数据下可以「容忍」的误设，在缺失数据下可能变成偏倚。

**线性混合效应模型**写成层次形式：

$$
\begin{cases}
y_i = X_i\beta + Z_i b_i + \varepsilon_i,\\
b_i \sim N(0,D),\qquad \varepsilon_i \sim N(0,\sigma^2 I_{n_i}),
\end{cases} \tag{24.2}
$$

且 $\operatorname{cov}(b_i,\varepsilon_i)=0$。$X_i$、$Z_i$ 分别是固定效应与随机效应的设计矩阵；$b_i$ 解释为第 $i$ 个受试者的部分回归参数相对总体的偏离。混合模型的好处是既能估计总体平均轨迹，又能预测个体轨迹；随机效应以简约方式解释个体内相关——**给定 $b_i$，该受试者的纵向反应条件独立**：

$$
p(y_i\mid b_i;\theta)=\prod_{j=1}^{n_i}p(y_{ij}\mid b_i;\theta),
$$

其中 $\theta$ 含 $\beta$、$\sigma^2$ 与 $D$ 的唯一元素。若随机效应结构不足以刻画相关（尤其随机效应个数很少时），可以把误差协方差放宽为 $\varepsilon_i\sim N(0,\Sigma_i)$，$\Sigma_i$ 只通过维数 $n_i$ 依赖 $i$。

由于随机效应线性进入条件均值、且 $\{y_i\mid b_i\}$ 与 $\{b_i\}$ 都是正态，边际分布可闭式写出：

$$
\begin{cases}
y_i = X_i\beta + \varepsilon_i^*,\\
\varepsilon_i^* \sim N(0,\; Z_iDZ_i' + \sigma^2 I_{n_i}).
\end{cases} \tag{24.3}
$$

也就是说，**混合模型蕴含一个边际模型**，其协方差是「随机效应方差 + 测量误差」的叠加。24.3 节的「混合模型边际残差」就是针对这个蕴含模型定义的。

### 24.2.2 AIDS 与 PBC 的两个分析

利用两项研究的随机化，作者只允许每个治疗组有不同的平均纵向演变，不控制其他协变量。

**AIDS**：拟合

$$
y_i(t)=\beta_0+\beta_1 t+\beta_2\{t\times \mathrm{ddI}_i\}+\varepsilon_i^*(t),
$$

$y_i(t)$ 是 $\sqrt{\text{CD4}}$，$\mathrm{ddI}_i$ 是 ddI 组虚拟变量，误差协方差 $V_i=\sigma^2 H_i(\phi)$，$H_i(\phi)$ 是一阶自回归相关结构。因为随机化在 $t=0$ 处进行，不纳入治疗主效应。结果见表 24.1。

**表 24.1　AIDS 边际模型的参数估计（原书表 24.1）**

| 参数 | 估计 | 标准误 | p 值 |
|---|---:|---:|---:|
| $\beta_0$ | 7.148 | 0.222 | < 0.0001 |
| $\beta_1$ | −0.138 | 0.024 | < 0.0001 |
| $\beta_2$ | 0.012 | 0.033 | 0.7173 |
| $\sigma$ | 4.869 | 0.143 | — |
| $\phi$ | 0.861 | 0.009 | — |

$\beta_2$ 的 p 值 0.7173 说明几乎没有证据显示两种治疗的平均纵向演变不同。

**PBC**：固定效应含时间的线性、二次效应及其与治疗的交互，随机效应含随机截距、随机斜率与二次随机斜率：

$$
\begin{aligned}
y_i(t) ={}& \beta_0+\beta_1 t+\beta_2 t^2+\beta_3\{\mathrm{D\text{-}pnc}_i\times t\}+\beta_4\{\mathrm{D\text{-}pnc}_i\times t^2\}\\
&+b_{i0}+b_{i1}t+b_{i2}t^2+\varepsilon_i(t),\qquad \varepsilon_i(t)\sim N(0,\sigma^2),
\end{aligned}
$$

$y_i(t)$ 是对数血清胆红素，$\mathrm{D\text{-}pnc}_i$ 是 D-青霉胺组虚拟变量。结果见表 24.2。检验 D-青霉胺是否稳定胆红素的平均纵向演变，等价于 $H_0:\beta_3=\beta_4=0$；似然比检验给 LRT = 0.234，df = 2，p = 0.8895，没有证据显示两组不同。

**表 24.2　PBC 线性混合模型的参数估计（原书表 24.2）**

| 参数 | 估计 | 标准误 | p 值 | 参数 | 估计 | 标准误 |
|---|---:|---:|---:|---|---:|---:|
| $\beta_0$ | 0.513 | 0.058 | < 0.0001 | $\sigma_{b0}$ | 1.000 | 0.046 |
| $\beta_1$ | 0.161 | 0.031 | < 0.0001 | $\sigma_{b1}$ | 0.304 | 0.022 |
| $\beta_2$ | 0.001 | 0.003 | 0.6870 | $\sigma_{b2}$ | 0.025 | 0.003 |
| $\beta_3$ | 0.010 | 0.043 | 0.8217 | $\rho_{b0,b1}$ | 0.171 | 0.115 |
| $\beta_4$ | −0.002 | 0.004 | 0.6745 | $\rho_{b0,b2}$ | 0.011 | 0.210 |
| $\sigma$ | 0.305 | 0.006 | — | $\rho_{b1,b2}$ | −0.882 | 0.053 |

> **教学补充 24.B** 会用公开的 `survival::pbcseq` 数据和 `nlme` 重新拟合这个模型：固定效应与书中值的最大绝对差 0.0003，LRT 0.234（p = 0.8894），六个方差/相关参数也基本对齐。这是本讲最硬的一次「原书数字可复现」验证。

---

## 24.3 混合效应模型与边际模型的残差

### 24.3.1 三类残差

做任何最终论断之前，先要评估模型假定；回归里最常用的工具是残差图。

**边际模型**的边际误差 $\varepsilon_i^*$ 用残差估计：

$$
r_i^m = y_i - X_i\hat\beta, \tag{24.4}
$$

标准化版本

$$
r_i^{ms} = \hat V_i^{-1/2}(y_i-X_i\hat\beta),
$$

其中 $\hat V_i$ 是 $y_i$ 边际协方差矩阵的估计，$\hat V_i^{-1/2}$ 是 $\hat V_i^{-1}$ 的 Cholesky 因子。这组残差既能查均值结构 $X_i\beta$ 的误设，也能验证个体内协方差 $V_i$ 的假定。

**线性混合模型**有两类残差（Nobre and Singer 2007）：

- **受试者特异（条件）残差**

$$
r_i^s = y_i - X_i\hat\beta - Z_i\hat b_i, \tag{24.5}
$$

标准化版本 $r_i^{ss}=\{y_i-X_i\hat\beta-Z_i\hat b_i\}/\hat\sigma$。它预测条件误差 $\varepsilon_i$，可用于检查方差齐性与正态性。

- **边际（总体平均）残差**：定义与 (24.4) 相同，但标准化用混合模型蕴含的协方差：

$$
r_i^{ms}=\hat V_i^{-1/2}(y_i-X_i\hat\beta),\qquad
\hat V_i=Z_i\hat DZ_i'+\hat\sigma^2 I_{n_i}. \tag{24.6}
$$

它预测边际误差 $y_i-X_i\beta=Z_ib_i+\varepsilon_i$，可查均值结构误设，也可验证层次模型蕴含的 $V_i$ 结构。

**一个重要但容易忽略的点**：混合模型的原始残差 $\hat\varepsilon_i=y_i-X_i\hat\beta-Z_i\hat b_i$ 彼此**不独立**，因为 $\hat b_i$ 是经验贝叶斯估计，把个体信息「借」给了每个残差；即使标准化，残差之间仍可能有相关。标准化只有在 $V_i$ 正确时才能真正白化；如果 $V_i$ 错了，残差相关本身就是诊断信号。习题 24.3 会让你手算一个随机截距模型的残差相关。

### 24.3.2 AIDS 与 PBC 的残差图

作者画了两类图：

- **图 24.1（原书）**：AIDS 的边际残差对边际拟合值，叠 loess。拟合值较小时正残差更多。
- **图 24.2（原书）**：PBC 的左面板是边际残差对边际拟合值（拟合值较大时负残差更多），右面板是受试者特异残差对受试者特异拟合值。

两个数据集都出现系统性趋势。乍看之下，这是「设计矩阵 $X_i$ 形式不对」和/或「$V_i$ 误设」的警报。

> 本讲不复制原书图。我们用本次 R 复算核对这个趋势：按边际拟合值五分位分组，PBC 的平均边际残差从最低组的 **+0.028** 单调降到最高组的 **−1.258**（端点差 1.286）；而按受试者特异拟合值分组，条件残差五组均值是 **−0.017、−0.017、−0.020、+0.005、+0.049**，基本平坦。也就是说，趋势存在于**边际残差**，不在**条件残差**——这正是「总体平均模型 vs 个体模型」的差别。

### 24.3.3 退出与残差

纵向缺失的标准记号：受试者 $i$ 计划在 $t_{i1},\ldots,t_{in_i}$ 被测量，定义

$$
r_{ij}=\begin{cases}1,& y_{ij}\ \text{被观测},\\0,&\text{否则}.\end{cases}
$$

于是 $y_i$ 分成观测子向量 $y_i^o$ 与缺失子向量 $y_i^m$。若缺失只限退出，$r_i$ 总有 $(1,\ldots,1,0,\ldots,0)$ 的形式，可用标量

$$
d_i = 1+\sum_{j=1}^{n_i} r_{ij}
$$

代替：不完整序列的 $d_i$ 是退出发生的时点，完整序列的 $d_i=n_i+1$；两种情况下都等于「已观测序列长度 + 1」。

残差用得是否恰当，取决于缺失机制：

- **MCAR**：观测数据是目标人群的随机样本，残差图可以照常使用，无需考虑缺失过程。
- **MAR**：缺失机制依赖 $y_i^o$，所以 $y_i^o$ 的分布与 $y_i$ 不同，**观测数据不能视为目标人群的随机样本**。只有「给定 $y_i^o$ 时 $y_i^m$ 的条件分布」与目标人群相同。因此**样本矩不是总体矩的无偏估计**；基于样本矩的 loess 图、只用观测数据算的残差散点图都可能误导。
- **NMAR**：观测数据更不是随机样本，而且 $y_i^m$ 的预测分布还依赖 $p(r_i\mid y_i)$，残差图更不会呈现「均值为零、相互独立」的完整数据性质。

再回看两个数据集：AIDS 里拟合值小对应 $\sqrt{\text{CD4}}$ 低，也就是病情恶化、退出概率高；PBC 里胆红素高对应病情恶化、死亡率高。**所以残差图的趋势既可能是 $X_i$ 误设，也可能只是退出造成的选择**，两者无法从观测残差图分辨。这就是本章要解决的核心问题。

### 交互演示：图 24.1　退出如何制造残差趋势

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 24.1　退出强度与观测残差图的系统趋势</p>
    <p class="viz-sub">教学模拟：200 名受试者 × 8 个时点，真实均值 2 + 0.55t，随机截距 N(0,0.9)，AR(1) 误差；退出概率随上一时点的结局升高。灰虚线是完整数据残差（模拟中已知，仅作参照），黑线是观测残差的分箱均值。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f241-g">退出依赖强度 γ <output id="f241-g-out">1.5</output></label>
        <input type="range" id="f241-g" min="0" max="3" step="0.5" value="1.5">
      </div>
    </div>
    <div id="f241"></div>
    <div class="viz-readout" id="f241-out"></div>
  </div>
</div>
<script>
(function () {
  function mulberry32(a) {
    return function () {
      a |= 0; a = a + 0x6D2B79F5 | 0;
      var t = Math.imul(a ^ a >>> 15, 1 | a);
      t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t;
      return ((t ^ t >>> 14) >>> 0) / 4294967296;
    };
  }
  function makeNorm(rand) {
    var spare = null;
    return function () {
      if (spare !== null) { var v = spare; spare = null; return v; }
      var u = 0, v = 0;
      while (u === 0) u = rand();
      while (v === 0) v = rand();
      var r = Math.sqrt(-2 * Math.log(u));
      spare = r * Math.sin(2 * Math.PI * v);
      return r * Math.cos(2 * Math.PI * v);
    };
  }
  function init() {
    var host = document.getElementById("f241");
    if (!host || !window.MDM) return;
    var slider = document.getElementById("f241-g");
    var outG = document.getElementById("f241-g-out");
    var out = document.getElementById("f241-out");
    var N = 200, T = 8, beta = [], j, i;
    for (j = 0; j < T; j++) beta.push(2 + 0.55 * j);
    var rand = mulberry32(20261120), norm = makeNorm(rand);
    var b = [], y = [], e0;
    for (i = 0; i < N; i++) {
      var bi = 0.9 * norm();
      b.push(bi);
      var row = [], e = 0.6 * norm();
      for (j = 0; j < T; j++) {
        if (j > 0) e = 0.6 * e + 0.6 * Math.sqrt(1 - 0.36) * norm();
        row.push(beta[j] + bi + e);
      }
      y.push(row);
    }
    function draw() {
      var g = parseFloat(slider.value);
      outG.textContent = g.toFixed(1);
      var rand2 = mulberry32(4242), last = [], obsPts = [], obsDraw = [], compPts = [];
      var tot = 0, miss = 0;
      for (i = 0; i < N; i++) {
        var li = T - 1;
        for (j = 1; j < T; j++) {
          var p = 1 / (1 + Math.exp(-(-2.4 + g * (y[i][j - 1] - beta[j - 1]))));
          if (rand2() < p) { li = j - 1; break; }
        }
        last.push(li);
        for (j = 0; j < T; j++) {
          var r = y[i][j] - beta[j];
          compPts.push([beta[j], r]);
          if (j <= li) {
            obsPts.push([beta[j], r]);
            if (r > -1.5 && r < 1.0) obsDraw.push([beta[j], r]);
          }
          tot++;
          if (j > li) miss++;
        }
      }
      function binMean(pts) {
        var k, nb = 10, lo = 2, hi = beta[T - 1];
        var s = [], c = [];
        for (k = 0; k < nb; k++) { s.push(0); c.push(0); }
        for (k = 0; k < pts.length; k++) {
          var bi2 = Math.floor((pts[k][0] - lo) / (hi - lo) * nb);
          if (bi2 < 0) bi2 = 0; if (bi2 >= nb) bi2 = nb - 1;
          s[bi2] += pts[k][1]; c[bi2] += 1;
        }
        var o = [];
        for (k = 0; k < nb; k++) {
          o.push([lo + (hi - lo) * (k + 0.5) / nb, c[k] ? s[k] / c[k] : 0]);
        }
        return o;
      }
      var obsCurve = binMean(obsPts), compCurve = binMean(compPts);
      host.innerHTML = "";
      var C = new MDM.Chart(host, {
        height: 320, margin: { top: 18, right: 24, bottom: 48, left: 58 },
        xDomain: [1.8, 6.1], yDomain: [-1.6, 1.1],
        xTicks: 5, yTicks: 5, xLabel: "拟合值（真实均值 2 + 0.55t）",
        yLabel: "残差", xFormat: function (v) { return v.toFixed(1); }
      });
      C.setScales([1.8, 6.1], [-1.6, 1.1]).axes();
      C.hline(0, { color: "var(--line-strong)", dash: "3 4", opacity: 0.6 });
      C.dots(obsDraw, { r: 1.8, color: "var(--ink-3)", opacity: 0.16, ring: false });
      C.line(compCurve, { color: "var(--ink-3)", width: 2.2, dash: "6 4" });
      C.line(obsCurve, { color: "var(--ink)", width: 2.6 });
      var drop = 100 * miss / tot;
      var dObs = obsCurve[0][1] - obsCurve[obsCurve.length - 1][1];
      var dComp = compCurve[0][1] - compCurve[compCurve.length - 1][1];
      out.textContent = "γ = " + g.toFixed(1) + "，退出 " + drop.toFixed(1) +
        "%。观测残差曲线的端点差 = " + dObs.toFixed(2) +
        "；完整数据残差（灰虚线）的端点差 = " + dComp.toFixed(2) +
        "。γ = 0（MCAR）时两条线都接近水平；γ 增大，观测曲线越来越弯，而完整曲线保持水平——弯曲完全来自退出。";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 24.1 读法**：先把 γ 拉到 0，确认两条线都平；再逐步加大 γ，看黑线（观测残差）弯下去而灰虚线（完整残差）不动。这里的「完整残差」在真实数据里看不到，只有模拟中才知道——这正是为什么需要 24.4 的 MI 残差：用填补值近似那个看不见的完整残差。

---

## 24.4 多重填补残差

### 24.4.1 固定访视时间

目标：构造一种残差，使它在缺失数据下仍具有完整数据残差的性质，可以直接放进诊断图。

思路：在完整数据模型下，用随机填补的纵向反应扩充观测数据，对应「患者若未退出本应观测到」的结局；然后在扩充后的完整数据上算残差；用多重填补反映填补值的不确定性（Rizopoulos et al. 2010; Gelman et al. 2005）。

为简单，聚焦 MAR/随机退出。设多元模型已拟合，得到 MLE $\hat\theta$ 与渐近协方差 $\widehat{\mathrm{var}}(\hat\theta)$；所有受试者计划在同一组时点 $t_0,t_1,\ldots,t_{\max}$ 测量，都有基线，且第 $i$ 个受试者在 $d_i$ 之前最后一个计划访视点之前有观测。要从后验分布

$$
p(y_i^m\mid y_i^o,d_i)=\int p(y_i^m\mid y_i^o,d_i;\theta)\,p(\theta\mid y_i^o,d_i)\,d\theta \tag{24.7}
$$

重复抽样。在随机退出与多元正态模型 (24.1) 下，被积函数第一项是

$$
p(y_i^m\mid y_i^o,d_i;\theta)=p(y_i^m\mid y_i^o;\theta_y),
$$

即多元正态的条件分布，均值与协方差用标准公式：

$$
\mu_{m|o}=\mu_m+\Sigma_{mo}\Sigma_{oo}^{-1}(y_i^o-\mu_o),\qquad
\Sigma_{m|o}=\Sigma_{mm}-\Sigma_{mo}\Sigma_{oo}^{-1}\Sigma_{om}.
$$

对混合模型 (24.2)，后验预测分布可写成对随机效应的积分：

$$
p(y_i^m\mid y_i^o;\theta_y)=\int p(y_i^m\mid b_i;\theta_y)\,p(b_i\mid y_i^o;\theta_y)\,db_i,
$$

两项都是多元正态密度。第二项是**随机效应的后验分布**（不是固定参数的后验；原书这里写成「parameters」，见问题记录 9）。

实际按 MLE 拟合、不是贝叶斯拟合，所以用标准渐近贝叶斯理论（Cox and Hinkley 1974, §10.6）近似：

$$
\{\theta\mid y_i^o\}\approx N\{\hat\theta,\widehat{\mathrm{var}}(\hat\theta)\}.
$$

于是得到模拟方案：

- **S1**：抽 $\hat\theta^{(l)}\sim N\{\hat\theta,\widehat{\mathrm{var}}(\hat\theta)\}$；
- **S2**：对随机效应模型，抽 $\hat b_i^{(l)}\sim\{b_i\mid y_i^o,\hat\theta^{(l)}\}$；
- **S3**：得到 $y_i^m$ 的实现：
  - **S3a**（边际模型）：对未观测的计划访视 $t_{ij}$，抽
    $[y_i^m(t_{ij})]^{(l)}\sim N(X_i\hat\beta^{(l)},\hat V_i^{(l)})$；
  - **S3b**（随机效应模型）：抽
    $[y_i^m(t_{ij})]^{(l)}\sim N(X_i\hat\beta^{(l)}+Z_i\hat b_i^{(l)},[\hat\sigma^2]^{(l)})$。

对每个受试者重复 $l=1,\ldots,L$ 次，$L$ 是填补次数。**S1 处理参数估计的不确定性，S2 处理经验贝叶斯估计的不确定性，S3 填补缺失反应**；显然只有随机效应模型需要 S2。所有步骤都只是从多元正态抽样，容易实现。

关键优点：**多重填补残差继承完整数据模型的性质**，所以常见的图形检查可以直接用，不需要推导观测残差的参照分布。关于 $L$，作者认为中等数目（比如 5 到 10）足以传播不确定性。

但有一个概念问题：在以死亡为终止事件的临床研究里（AIDS、PBC），考虑事件之后的潜在纵向结局可能不合理（Kurland and Heagerty 2005）。作者的辩护是：**MI 残差只是帮助检查模型拟合的装置，我们并不关心事件之后的推断**。这句话很重要，24.5 还会回来。

**AIDS 例子**：对每个缺失的 $\sqrt{\text{CD4}}$ 做五次填补。图 24.3（原书）把观测标准化边际残差（黑点）与全部 MI 残差（灰点）叠在一起；黑色实线是只用观测残差的 loess，灰色实线是**加权** loess。权重是：观测残差取 1，MI 残差取 $1/L=1/5=0.2$。两条 loess 比较，观测残差里的系统趋势消失，说明它更可能来自退出而不是模型失拟。

> **为什么要 $1/L$**：每个缺失时点产生 $L$ 个残差，如果每个都按 1 计权，缺失区域在 loess 里的代表就被放大了 $L$ 倍。取 $1/L$ 后，$L$ 个残差的总权重等于 1，正好和该时点原本的一个观测残差对等。教学补充 24.C 给出推导，本次 R 复算也量化了后果：PBC 数据上，加权 loess 的端点差是 **0.006**，不加权是 **0.223**，而观测残差是 **1.435**。

### 24.4.2 随机访视时间

24.4.1 假定访视时间固定且对所有人都一样。观察性研究里，测量时点常由医生甚至患者决定；即使随机化研究也可能发生。PBC 就是例子：随访前两年胆红素在基线、0.5、1、2 年测量，变异很小；之后访视时间变异显著增大。

只要多元模型正确，忽略访视过程（生成测量时点的随机或确定性机制）仍可对感兴趣参数作出有效推断（Lipsitz et al. 2002）。这个**非信息性假定**类似于缺失过程的 MAR。

但随机访视让 24.4.1 的填补变复杂：第 $i$ 个受试者退出后本应提供测量的时点未知，设计矩阵 $X_i$、$Z_i$ 在 $t_{ij}\ge d_i$ 的行 $x_i'(t_{ij})$、$z_i'(t_{ij})$ 无法设定。一个「省事」的办法是在任意固定时点填补，但在观测稀少的区间会造成正残差过多或过少，扭曲残差图。

作者的做法：**给访视过程建模型，为每个个体模拟未来的访视时间**。记 $u_{ik}$（$k=2,\ldots,n_i$）为第 $i$ 个受试者第 $k-1$ 次与第 $k$ 次访视之间经过的时间，$Y_i^*$ 是若未退出到时间 $t$ 为止本应观测到的完整纵向反应向量。非信息性假定写成

$$
p(u_{ik}\mid u_{i2},\ldots,u_{i,k-1},Y_i^*;\theta_v)
=p\{u_{ik}\mid u_{i2},\ldots,u_{i,k-1},y_i(t_1),\ldots,y_i(t_{k-1});\theta_v\}, \tag{24.8}
$$

$\theta_v$ 参数化访视过程密度，且与 $\theta$ 的参数空间不相交。

多元生存数据的模型有两类：边际模型（类似 GEE：对多元数据拟合普通 Cox，把同一受试者的事件视为独立，再用三明治估计量校正标准误）与条件/脆弱性模型（用潜变量显式建模相关，给定脆弱性项后条件独立）。本章要**为每个受试者模拟访视时间**，需要完整的条件分布 $p\{u_{ik}\mid u_{i2},\ldots,u_{i,k-1},y_i(t_1),\ldots,y_i(t_{k-1});\theta_v\}$，所以选条件模型，具体是**带乘法型 Gamma 脆弱性的 Weibull 模型**：

$$
\lambda(u_{ik}\mid x_{vi},\omega_i)=\lambda_0(u_{ik})\,\omega_i\,\exp(x_{vi}'\gamma_v),\qquad
\omega_i\sim\mathrm{Gamma}(\sigma_\omega,\sigma_\omega), \tag{24.9}
$$

$\lambda_0(u_{ik})=\phi\psi u_{ik}^{\psi-1}$，$\psi,\phi>0$；$x_{vi}$ 可含观测纵向反应的函数形式。选这个模型，除了灵活、简洁，还因为**给定观测数据后脆弱性项的后验分布是标准形式**（Sahu et al. 1997），便于模拟。教学补充 24.D 会推出 $\omega_i\mid\text{数据}\sim\mathrm{Gamma}(A,B)$。

与 24.4.1 一样，假定联合模型与访视过程模型都已拟合，得到 $\hat\theta$、$\hat\theta_v$ 及各自的渐近协方差；$t_{\max}$ 是研究终点，$\delta_{v,ik}$ 是 $u_{ik}$ 的事件指示。由 (24.8)，未来访视间隔 $u_{i,n_i+1}$ 可与 $y_i^m(t_{i,n_i+1})$ 独立模拟。方案：

- **S1 参数**：
  - a. 抽 $\hat\theta_v^{(l)}\sim N\{\hat\theta_v,\widehat{\mathrm{var}}(\hat\theta_v)\}$；
  - b. 抽 $\hat\theta^{(l)}\sim N\{\hat\theta,\widehat{\mathrm{var}}(\hat\theta)\}$。
- **S2 脆弱性与随机效应**：
  - a. 抽 $\hat\omega_i^{(l)}\sim\mathrm{Gamma}(A,B)$，其中
    $A=\hat\sigma_\omega^{(l)}+\sum_{k=2}^{n_i}\delta_{v,ik}$，
    $B=\hat\sigma_\omega^{(l)}+\hat\phi^{(l)}\sum_{k=2}^{n_i}u_{ik}^{\hat\psi^{(l)}}\exp(x_{vi}'\hat\gamma_v^{(l)})$（两次及以上访视者）；只有一次访视者取 $\mathrm{Gamma}(\hat\sigma_\omega^{(l)},\hat\sigma_\omega^{(l)})$；
  - b. 抽 $\hat b_i^{(l)}\sim\{b_i\mid y_i^o,\hat\theta^{(l)}\}$。
- **S3 结局**：
  - a. 抽一次未来访视间隔 $\hat u_i^{(l)}\sim\mathrm{Weibull}\{\hat\psi^{(l)},\hat\phi^{(l)}\hat\omega_i^{(l)}\exp(x_{vi}'\hat\gamma_v^{(l)})\}$；
  - b. 令 $\tilde t_i=\hat u_i^{(l)}+t_{in_i}$（$t_{in_i}$ 是最后观测到的访视时间）。若 $\tilde t_i>t_{\max}$，该受试者不需填补；否则对混合模型抽 $y_i^{m(l)}(\tilde t_i)\sim N\{x_i'(\tilde t_i)\hat\beta^{(l)}+z_i'(\tilde t_i)\hat b_i^{(l)},\hat\sigma^{2,(l)}\}$，边际模型则抽 $N\{x_i'(\tilde t_i)\hat\beta^{(l)},\hat V_i^{(l)}\}$；
  - c. 令 $t_{in_i}=\tilde t_i$，重复 a–b 直到所有 $i$ 都有 $t_{in_i}>t_{\max}$。

S1–S3 重复 $l=1,\ldots,L$ 次，同时处理联合模型与访视过程的不确定性。只有一次纵向测量的受试者对访视过程模型不提供信息；这类情形只能用从 Gamma 先验抽到的脆弱性来模拟未来访视间隔。

作者还给出两个更强、但可能更合理的假定：

$$
p(u_{ik}\mid u_{i2},\ldots,u_{i,k-1},Y_i^*;\theta_v)
=p\{u_{ik}\mid u_{i2},\ldots,u_{i,k-1},y_i(t_{k-1});\theta_v\}, \tag{24.10}
$$

$$
p(u_{ik}\mid u_{i2},\ldots,u_{i,k-1},Y_i^*;\theta_v)
=p\{u_{ik}\mid y_i(t_{k-1});\theta_v\}. \tag{24.11}
$$

(24.10) 说访视间隔依赖既往间隔与**最后观测的**纵向测量；(24.11) 说只依赖最后观测的测量。这正是医生根据「上次结果和既往访视模式」决定下次访视的情形。注意三个假定一个比一个强：**(24.8) 最弱但参数最多、可能不稳定**；(24.10)、(24.11) 更强、更简约。

**PBC 例子**：作者用一个简单访视模型，令间隔 $u_{ik}$ 依赖既往访视时间与当前胆红素，对应 (24.10)，形式为

$$
\lambda(u_{ik}\mid y_i^*(t),\omega_i)=\lambda_0(u_{ik})\,\omega_i\,\exp\{\gamma_v y_i(t_{k-1})\},\qquad
\omega_i\sim\mathrm{Gamma}(\sigma_\omega,\sigma_\omega).
$$

基于这个访视模型与 24.2.2 的 PBC 混合模型，做五次填补。图 24.4（原书）同样用加权 loess（退出后残差权重 $1/5$）。结果与 AIDS 类似：加权 loess 不再呈现观测残差里清晰的系统趋势，说明趋势主要来自退出而非模型失拟。

> 本次 R 复算没有实现随机访视的 frailty 模型（需要额外的访视过程建模与大量模拟），而是用**固定网格**的简化版本：从末次访视后 0.5 年起、每 0.5 年一格、一直补到 $t_{\max}=14.3$ 年，$L=5$，只对固定效应参数做渐近正态抽样，方差成分固定在 MLE。这是「教学实现，不是原书代码」。结果：观测残差 loess 端点差 1.435，加权 MI 残差端点差 0.006，不加权 0.223。

### 交互演示：图 24.2　PBC：观测残差与 MI 残差的五分位均值

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 24.2　PBC 观测残差、加权 MI 残差与不加权 MI 残差的五分位均值</p>
    <p class="viz-sub">本次 R 复算（code/chapter-24.R 第 4–5 节），不是原书图 24.4 的复制。横轴是边际拟合值的五分位（Q1 最低，Q5 最高），纵轴是该组的平均残差。数据：survival::pbcseq，312 人、1,945 个观测。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f242-series">曲线</label>
        <select id="f242-series">
          <option value="obs" selected>观测残差</option>
          <option value="w">MI 残差（加权 1/L）</option>
          <option value="u">MI 残差（不加权）</option>
        </select>
      </div>
    </div>
    <div id="f242"></div>
    <div class="viz-readout" id="f242-out"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f242");
    if (!host || !window.MDM) return;
    var sel = document.getElementById("f242-series");
    var out = document.getElementById("f242-out");
    var series = {
      obs: { label: "观测残差", color: "var(--series-1)",
             v: [0.028, -0.170, -0.173, -0.615, -1.258], loess: 1.435 },
      w:   { label: "MI 加权", color: "var(--series-2)",
             v: [0.059, -0.055, 0.186, 0.220, 0.051], loess: 0.006 },
      u:   { label: "MI 不加权", color: "var(--series-3)",
             v: [0.167, 0.201, 0.438, 0.487, 0.140], loess: 0.223 }
    };
    function draw() {
      var s = series[sel.value], pts = [], k;
      for (k = 0; k < 5; k++) pts.push([k + 1, s.v[k]]);
      host.innerHTML = "";
      var C = new MDM.Chart(host, {
        height: 300, margin: { top: 18, right: 26, bottom: 48, left: 64 },
        xDomain: [0.5, 5.5], yDomain: [-1.45, 0.65],
        xTickValues: [1, 2, 3, 4, 5], yTicks: 5,
        xLabel: "边际拟合值五分位（Q1 最低 → Q5 最高）", yLabel: "平均残差",
        xFormat: function (v) { return "Q" + v; }
      });
      C.setScales([0.5, 5.5], [-1.45, 0.65]).axes();
      C.hline(0, { color: "var(--line-strong)", dash: "3 4", opacity: 0.7 });
      C.line(pts, { color: s.color, width: 2.6 });
      C.dots(pts, { r: 5, color: s.color });
      for (k = 0; k < 5; k++) {
        C.text(C.x(k + 1), C.y(s.v[k]) + (s.v[k] >= 0 ? -12 : 16),
               s.v[k].toFixed(3), { anchor: "middle", size: 10.5, color: s.color });
      }
      var diff = s.v[0] - s.v[4];
      out.textContent = s.label + "：五分位均值 " + s.v.map(function (x) {
        return x.toFixed(3);
      }).join("、") + "；Q1 − Q5 = " + diff.toFixed(3) +
        "，loess 端点差 = " + s.loess.toFixed(3) +
        "。观测残差从低到高单调下降；加权 MI 把曲线拉回零附近；不加权 MI 被大量填补点抬高，整体偏移——这就是 1/L 权重的作用。";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 24.2 读法**：先看观测残差（默认），Q1 到 Q5 从 +0.028 掉到 −1.258；再切到加权 MI，五组都回到 0 附近（Q1 − Q5 = 0.008）；最后切到不加权 MI，曲线整体被抬高到 0.14–0.49——因为每个缺失时点的 5 个填补残差都被按 1 计权，缺失区域被放大了 5 倍。注意：这张图是本次简化实现的结果，不是原书图 24.4；它说明的是机制，不是原书的精确数值。

### 交互演示：图 24.3　MI 残差能查什么、不能查什么

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 24.3　模型失拟与退出：四种组合下诊断图能告诉你什么</p>
    <p class="viz-sub">教学整理，依据 24.5 的「看似循环」段落；不是原书图。选一种模型设定与一种残差，查看结论。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f243-model">模型设定</label>
        <select id="f243-model">
          <option value="ok" selected>均值结构正确</option>
          <option value="bad">均值漏掉二次项</option>
        </select>
      </div>
      <div class="ctl">
        <label for="f243-view">看哪种残差</label>
        <select id="f243-view">
          <option value="obs" selected>只用观测残差</option>
          <option value="mi">MI 完整残差</option>
        </select>
      </div>
    </div>
    <div id="f243" style="overflow-x:auto;padding:8px 0"></div>
    <div class="viz-readout" id="f243-out"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f243");
    var out = document.getElementById("f243-out");
    var mdl = document.getElementById("f243-model");
    var view = document.getElementById("f243-view");
    if (!host || !out) return;
    var cells = {
      "ok-obs":  { row: "均值正确", col: "观测", label: "假警报：趋势来自退出", tone: "warn" },
      "ok-mi":   { row: "均值正确", col: "MI",   label: "趋势消失：无失拟证据", tone: "good" },
      "bad-obs": { row: "均值漏项", col: "观测", label: "失拟与退出混在一起", tone: "warn" },
      "bad-mi":  { row: "均值漏项", col: "MI",   label: "趋势仍在：失拟被检出", tone: "bad" }
    };
    var msgs = {
      "ok-obs": "模型均值正确，退出依赖上一时点的结局（MAR）。观测残差图仍会弯，因为它继承了退出造成的选择；此时若据此改模型，就是被退出带偏。",
      "ok-mi": "模型均值正确。用拟合模型填补缺失值后，完整残差恢复完整数据的性质，趋势消失；这说明观测部分的均值结构没有问题。",
      "bad-obs": "真实均值含二次项，拟合模型只含线性项；同时又有退出。观测残差图当然有趋势，但你无法判断多少来自失拟、多少来自退出。",
      "bad-mi": "真实均值含二次项，拟合模型只含线性项。MI 残差由拟合模型生成，缺失部分永远与模型相符；但观测部分的失拟仍会留下趋势。所以 MI 残差仍能检出观测部分的失拟，只是不能检验缺失部分的拟合。"
    };
    function draw() {
      var key = mdl.value + "-" + view.value;
      host.innerHTML = "";
      var table = document.createElement("table");
      table.style.cssText = "border-collapse:separate;border-spacing:6px;width:100%;font-size:12.5px";
      var thead = document.createElement("thead");
      var tr = document.createElement("tr");
      var th0 = document.createElement("th");
      th0.textContent = "\u771f\u5b9e\u6a21\u578b \\ \u8bca\u65ad\u5de5\u5177";
      th0.style.cssText = "text-align:left;padding:4px 8px;color:var(--ink-3);font-weight:600;white-space:nowrap";
      tr.appendChild(th0);
      ["只看观测残差", "看 MI 残差"].forEach(function (t) {
        var th = document.createElement("th");
        th.textContent = t;
        th.style.cssText = "text-align:center;padding:4px 8px;color:var(--ink-3);font-weight:600;white-space:nowrap";
        tr.appendChild(th);
      });
      thead.appendChild(tr); table.appendChild(thead);
      var tbody = document.createElement("tbody");
      [{ r: "ok", label: "均值正确" }, { r: "bad", label: "均值漏项" }].forEach(function (row) {
        var tr2 = document.createElement("tr");
        var td0 = document.createElement("td");
        td0.textContent = row.label;
        td0.style.cssText = "padding:12px 8px;font-weight:600;color:var(--ink);white-space:nowrap";
        tr2.appendChild(td0);
        ["obs", "mi"].forEach(function (c) {
          var k = row.r + "-" + c, cell = cells[k];
          var td = document.createElement("td");
          td.textContent = cell.label;
          var bg = cell.tone === "good" ? "var(--series-3)" :
                   (cell.tone === "bad" ? "var(--series-4)" : "var(--series-2)");
          td.style.cssText = "padding:14px 10px;text-align:center;color:var(--surface-0);background:" + bg +
            ";opacity:" + (k === key ? "1" : "0.35") +
            ";border-radius:8px;font-size:12px;cursor:pointer";
          td.addEventListener("click", function () {
            mdl.value = row.r; view.value = c; draw();
          });
          tr2.appendChild(td);
        });
        tbody.appendChild(tr2);
      });
      table.appendChild(tbody); host.appendChild(table);
      out.textContent = msgs[key];
    }
    mdl.addEventListener("change", draw);
    view.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 24.3 读法**：先把「模型设定」设为正确、残差设为观测——趋势出现，但它是假警报；再切到 MI——趋势消失。然后把模型设为漏掉二次项：观测残差有趋势（但混着退出），MI 残差**仍有**趋势（观测部分的失拟被保留）。结论：MI 残差不是「永远说模型好」；它只是把缺失部分固定为与模型相符，从而让观测部分的失拟不被退出掩盖。

---

## 24.5 讨论与推广

本章的要点有两方面。

第一，**缺失数据不仅让统计分析变复杂，也让检查分析背后的假定变复杂**。标准软件能对多种回归模型给出标准图形与诊断，但这些工具是为完整数据设计的。用于不完全数据时，它们的统计性质与缺失机制绑定：MCAR 下可以照用；更常见的 MAR 下就有问题，因为警告信号可能来自退出而不是失拟——**即使你用的拟合程序在 MAR 下能给出有效的参数估计与标准误（比如极大似然），诊断图仍可能误导**。

第二，作者给出一个相对容易实施的方法，让回归诊断在缺失数据下仍可用：基于多重填补，为不完全数据创建随机构造的完整版本，在完整版本上算残差或其他诊断量，按通常方式使用，因为它们会呈现与「没有缺失」时相同的性质。

但作者主动提出一个尖锐的质疑：用 MI 时，我们是用**在某种意义上与所设模型「相符」（agree）的值**填补缺失数据；乍看之下这是恶性循环，因为基于填补值的残差永远不会显示缺失部分的失拟。作者的回应是：

> 「目的实际上并不是检验缺失部分的拟合；这一点做不到，因为我们无法看到 $y_i^m$。目的是在不被退出所干扰的情况下，基于观测部分检验模型的拟合。」

这句话是本章的「总开关」。它把 MI 残差的定位说清楚了：

- **能查**：观测部分的均值结构、协方差结构、方差齐性、正态性；
- **不能查**：缺失部分是否真的服从所设模型（这需要敏感性分析，见第 5 部分）；
- **不能替代**：敏感性分析、选择模型比较。

推广：这些残差可直接用于其他层次数据（如多水平设计）；对非正态反应，适当修改 (24.4)、(24.5) 的定义，同样的思想可用于广义线性混合模型（Breslow and Clayton 1993）与广义估计方程（Liang and Zeger 1986）；本章聚焦随机退出，但稍作调整也可用于非随机退出，并与选择模型、模式混合模型或共享参数模型结合（Rizopoulos et al. 2010）。

---

## 教学补充 24.A　条件正态与残差的相关结构

设 $y\sim N(\mu,\Sigma)$，分成观测部分 $o$ 与缺失部分 $m$。条件分布是

$$
y_m\mid y_o\sim N\left(\mu_m+\Sigma_{mo}\Sigma_{oo}^{-1}(y_o-\mu_o),\;
\Sigma_{mm}-\Sigma_{mo}\Sigma_{oo}^{-1}\Sigma_{om}\right).
$$

S3a 就是把这个公式里的 $\mu$、$\Sigma$ 换成 $\hat\beta^{(l)}$、$\hat V_i^{(l)}$。

对随机截距模型 $y_{ij}=\mu_{ij}+b_i+\varepsilon_{ij}$，$b_i\sim N(0,\tau^2)$，$\varepsilon_{ij}\sim N(0,\sigma^2)$：

$$
b_i\mid y_i^o\sim N\left(\frac{\tau^2}{\tau^2+\sigma^2/m_i}\bar r_i,\;
\frac{\tau^2\sigma^2/m_i}{\tau^2+\sigma^2/m_i}\right),
$$

其中 $m_i$ 是观测个数，$\bar r_i$ 是观测残差均值。S2 就是从这团后验里抽 $b_i^{(l)}$。

**为什么原始残差相关**：即使 $\varepsilon_{ij}$ 独立，

$$
\operatorname{cov}(y_{ij}-\mu_{ij},y_{ik}-\mu_{ik})=\tau^2\neq 0,\quad j\neq k,
$$

因为两个残差共享同一个 $b_i$。标准化用 $V_i^{-1/2}$ 才能把 $\tau^2$ 从非对角线上消掉——但前提是 $V_i$ 估得对。若 $V_i$ 误设，残差相关本身就是诊断线索。

**标准化的 Cholesky 细节**：$r_i^{ms}=\hat V_i^{-1/2}(y_i-X_i\hat\beta)$，$\hat V_i^{-1/2}$ 是 $\hat V_i^{-1}$ 的 Cholesky 因子（下三角 $L$ 使 $LL'=\hat V_i^{-1}$）。原书 p.552 写成「$H^{-1/2}$ 是 $H^{-1}$ 的 Cholesky 因子」，是把 $V$ 误写成 $H$（$H_i(\phi)$ 只是相关结构），见问题记录 3。

## 教学补充 24.B　用 nlme + pbcseq 复现表 24.2

`survival::pbcseq` 是 Mayo Clinic PBC 数据的公开版本，含 312 名受试者、1,945 条观测，与原书描述完全一致（每人平均 6.23 次访视，SD 3.77；D-青霉胺 158、安慰剂 154；169 人移植或死亡，54.2%）。令 $t=\text{day}/365.25$，$\mathrm{Dpmc}=1$ 表示 D-青霉胺，拟合

```r
lme(log(bili) ~ t + I(t^2) + Dpmc:t + Dpmc:I(t^2),
    random = ~ t + I(t^2) | id, data = pbcseq, method = "ML")
```

本次实跑（R 4.6.0，nlme）得到：

| 参数 | 书中 | 本次 | 差 |
|---|---:|---:|---:|
| $\beta_0$ | 0.513 | 0.5129 | −0.0001 |
| $\beta_1$ | 0.161 | 0.1612 | +0.0002 |
| $\beta_2$ | 0.001 | 0.0013 | +0.0003 |
| $\beta_3$ | 0.010 | 0.0098 | −0.0002 |
| $\beta_4$ | −0.002 | −0.0018 | +0.0002 |

最大绝对差 0.0003。方差/相关参数：残差 SD 0.3051（书 0.305）、$\sigma_{b0}=0.9988$（书 1.000）、$\sigma_{b1}=0.3021$（书 0.304）、$\sigma_{b2}=0.0249$（书 0.025）、$\rho_{01}=0.171$（书 0.171）、$\rho_{02}=0.015$（书 0.011）、$\rho_{12}=-0.883$（书 −0.882）。$H_0:\beta_3=\beta_4=0$ 的 LRT = 0.234（书 0.234），p = 0.8894（书 0.8895）。

**没有复现的部分**：书中方差成分的标准误（0.046、0.022、0.003）需要数值 Hessian 或 profile 似然，本次没有计算；$\rho_{b0,b2}$ 的 0.011 与 0.015 差 0.004，远小于其标准误 0.210，属于版本/舍入差异。AIDS 受试者级数据不在本机（`JM` 包未安装、无网络），表 24.1 只做了算术核对：$\beta_2$ 的 z = 0.012/0.033 = 0.364，双侧 p = 0.7161，书 0.7173，属舍入。

**这说明什么**：表 24.2 不是「不可复现的插图」，而是可以用公开数据重算的；这对理解本章的残差分析很关键——后面的观测残差趋势与 MI 残差都基于同一个可复现的模型。

## 教学补充 24.C　加权 loess 的权重为什么是 $1/L$

设观测残差 $n_o$ 个，每个权重 1；缺失时点 $n_m$ 个，每个时点有 $L$ 个 MI 残差。若每个 MI 残差权重 $1/L$，则

$$
\text{总权重}=n_o+n_m\cdot L\cdot \frac1L=n_o+n_m,
$$

正好等于「完整数据」里每个时点一个残差的总权重。若不取 $1/L$，

$$
\text{总权重}=n_o+n_mL,
$$

缺失区域被放大 $L$ 倍，loess 会被填补值主导。本次 PBC 复算：加权 loess 端点差 0.006，不加权 0.223，观测 1.435——不加权会把「已经拉平」的曲线重新拉弯。

注意：$1/L$ 的权重不是「把 $L$ 个填补当成 $1/L$ 个观测」这么简单，它对应的是**每个缺失时点在完整数据里只有一个潜在值**这一事实；$L$ 个填补只是这个潜在值的 $L$ 个后验抽样。

## 教学补充 24.D　Gamma 脆弱性的后验

Weibull 风险 $\lambda_0(u)=\phi\psi u^{\psi-1}$，乘性脆弱性 $\omega$，协变量 $x$。一次访视间隔 $u$ 的似然（事件指示 $\delta$）为

$$
L(\omega)=(\phi\psi u^{\psi-1}\omega e^{x'\gamma})^\delta
\exp\{-\phi u^\psi\omega e^{x'\gamma}\}.
$$

先验 $\omega\sim\mathrm{Gamma}(\sigma_\omega,\sigma_\omega)$（形状=率=$\sigma_\omega$，均值 1，方差 $1/\sigma_\omega$）。合并得后验

$$
\omega\mid\text{data}\sim\mathrm{Gamma}\left(\sigma_\omega+\sum_k\delta_k,\;
\sigma_\omega+\phi\sum_k u_k^\psi e^{x'\gamma}\right).
$$

对第 $i$ 个受试者的多次访视求和，就得到 S2a 的

$$
A=\sigma_\omega+\sum_{k=2}^{n_i}\delta_{v,ik},\qquad
B=\sigma_\omega+\phi\sum_{k=2}^{n_i}u_{ik}^{\psi}\exp(x_{vi}'\gamma_v).
$$

只有一次访视者没有事件信息，后验退化为先验 $\mathrm{Gamma}(\sigma_\omega,\sigma_\omega)$——这正是 S2a 的第二行。后验是 Gamma，所以抽样只需 `rgamma`；这是作者选 Gamma 脆弱性的重要原因。

---

## 案例：PBC 数据的诊断链

把本章的方法在 PBC 上走一遍（本次 R 复算，教学整理）：

| 环节 | 做什么 | 本次结果 |
|---|---|---|
| 1. 拟合 | 线性混合模型：时间线性/二次 × 治疗 + 随机截距/斜率/二次斜率 | 表 24.2 复现，固定效应最大差 0.0003；LRT 0.234（p=0.8894） |
| 2. 看观测残差 | 边际残差对边际拟合值，按五分位汇总 | 从 +0.028 降到 −1.258，端点差 1.286；条件残差基本平坦 |
| 3. 判断 | 趋势是失拟还是退出？ | 胆红素高 → 死亡/移植 → 退出；无法从观测残差分辨 |
| 4. MI 残差 | 固定网格简化实现，$L=5$，权重 $1/L$ | 加权五分位均值 0.059/−0.055/0.186/0.220/0.051，端点差 0.008；loess 端点差 0.006 |
| 5. 结论 | 趋势主要来自退出 | 观测部分均值结构没有明显失拟证据；但缺失部分（死亡后轨迹）无法检验，仍需敏感性分析 |

这个案例的教学价值在于：**同一个模型、同一批数据，观测残差和 MI 残差给出不同结论**；差别不在数据，而在「你把缺失部分怎么办」。另外，第 4 步是简化实现（固定网格、方差成分固定），不是原书的随机访视 frailty 方案；它能说明机制，但不能替代原书的完整算法。

---

## R 复算

以下输出由 `Rscript code/chapter-24.R` 实际运行得到（R 4.6.0，`nlme` + `survival`，exit 0）。第 2 节是原书表 24.2 的真实复现；第 5 节是固定网格的简化教学实现（不是原书代码）。AIDS 受试者级数据不在本机，表 24.1 只做算术核对。

```text
== 1. PBC 数据核对（survival::pbcseq）==
观测数 1945，受试者 312
每人访视数：均值 6.23，标准差 3.77
治疗组人数（按受试者）：

  0   1 
154 158 
移植或死亡 169 人，占 54.2%

== 2. 表 24.2 复现：PBC 线性混合模型 ==
参数             估计  标准误      p 值
(Intercept)        0.5129     0.0582     0.0000
t                  0.1612     0.0310     0.0000
I(t^2)             0.0013     0.0031     0.6863
t:Dpmc             0.0098     0.0436     0.8229
I(t^2):Dpmc       -0.0018     0.0044     0.6781
残差 SD = 0.3051；随机效应 SD = 0.9988 / 0.3021 / 0.0249
随机效应相关 = 0.171 / 0.015 / -0.883

表 24.2 书中值与本次复现的差（固定效应）：
  b0   书 +0.513，本次 +0.5129，差 -0.0001
  b1   书 +0.161，本次 +0.1612，差 +0.0002
  b2   书 +0.001，本次 +0.0013，差 +0.0003
  b3   书 +0.010，本次 +0.0098，差 -0.0002
  b4   书 -0.002，本次 -0.0018，差 +0.0002
最大绝对差 = 0.0003
H0: b3 = b4 = 0 的 LRT = 0.234，df = 2，p = 0.8894（书 0.234 / 0.8895）

== 3. 表 24.1 的算术核对（AIDS 数据不在本机）==
         est    se       z      p
b0     7.148 0.222 32.1982 0.0000
b1    -0.138 0.024 -5.7500 0.0000
b2     0.012 0.033  0.3636 0.7161
sigma  4.869 0.143 34.0490 0.0000
phi    0.861 0.009 95.6667 0.0000
书中 b2 的 p = 0.7173；由 0.012/0.033 得 z = 0.364，p = 0.7161

== 4. PBC 观测残差的系统趋势 ==
按边际拟合值五分位分组的平均边际残差：
[0.513,0.594] (0.594,0.695]  (0.695,1.02]   (1.02,1.51]   (1.51,3.04] 
        0.028        -0.170        -0.173        -0.615        -1.258 
最低与最高五分位的差 = 1.286
按受试者特异拟合值五分位分组的平均条件残差：
[-1.17,-0.374] (-0.374,0.076]  (0.076,0.704]   (0.704,1.62]    (1.62,3.47] 
        -0.017         -0.017         -0.020          0.005          0.049 

== 5. 多重填补残差：固定网格的简化教学实现 ==
填补网格：从末次访视后 0.5 年起、每 0.5 年一格、一直补到研究终点 t_max = 14.3 年
（原书同样在终点事件之后填补，只把填补值当作诊断装置；跳过 15 个受试者-次）
填补点数：L=5 次填补合计 29255，观测残差 1945
填补后加权平均残差（同一组分位）：
[0.513,0.594] (0.594,0.695]  (0.695,1.02]   (1.02,1.51]   (1.51,3.04] 
        0.059        -0.055         0.186         0.220         0.051 
加权后最低与最高五分位的差 = 0.008
同一组分位但不加权的平均残差：
[0.513,0.594] (0.594,0.695]  (0.695,1.02]   (1.02,1.51]   (1.51,3.04] 
        0.167         0.201         0.438         0.487         0.140 
不加权时最低与最高五分位的差 = 0.027
观测残差 loess 在低端与高端的差 = 1.435
完整（加权）残差 loess 在同一网格上的端点差 = 0.006
完整但不加权时 loess 的端点差 = 0.223

全部完成。第 2 节为原书表 24.2 的真实复现；第 5 节为教学简化实现。
```

> **注意**：第 3 节里 `sigma` 的 z 值 34.0490 是正确的（4.869/0.143 = 34.05）；`phi` 的 95.6667 与 `b0` 的 32.1982 也都是 est/se 的直接结果。这里只核对算术，不涉及分布假定——$\sigma$ 与 $\phi$ 的「z/p」只是机械除法，没有真正的推断含义（原书表 24.1 也没给它们的 p 值）。

## 结果解读：五层

1. **机制层**：完整数据的残差均值为零、彼此独立；缺失数据下观测残差继承了「谁留下来」的选择，MAR 下样本矩不是总体矩的无偏估计，所以残差图会弯。图 24.1 把这一点做成了可操作的演示。
2. **模型层**：边际模型与混合模型蕴含不同的协方差；混合模型的边际残差用 $V_i=Z_iDZ_i'+\sigma^2I$ 标准化，条件残差用 $\sigma^2$。同一批数据，两种残差回答不同问题。
3. **诊断层**：PBC 的边际残差从 +0.028 降到 −1.258，条件残差基本平坦；这说明趋势在总体平均模型，而不是个体内的误差分布。但观测残差本身无法区分「均值误设」与「退出」。
4. **方法层**：MI 残差通过「在拟合模型下补全」恢复完整数据性质；加权 loess 的 $1/L$ 是让每个缺失时点的总权重回到 1。本次复算：观测 1.435 → 加权 0.006，不加权 0.223。
5. **边界层**：MI 残差不能检验缺失部分的拟合；死亡后潜在结局的概念问题无法用统计解决；随机访视需要额外的访视过程模型，且三个非信息性假定一个比一个强。真实分析里，MI 残差应与敏感性分析一起报告。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 24.1　三种残差</div>
<p>对线性混合模型，说明边际残差、标准化边际残差、受试者特异残差各自预测什么误差、能检查什么假定。为什么受试者特异残差不能用来检查 $V_i$ 的结构？</p>
<details><summary>展开答案</summary>
<div><p>边际残差 $r_i^m=y_i-X_i\hat\beta$ 预测 $Z_ib_i+\varepsilon_i$，可查均值结构 $X_i\beta$ 与边际协方差 $V_i$；标准化边际残差用 $\hat V_i^{-1/2}$ 白化，若 $V_i$ 正确则各分量近似独立同方差。受试者特异残差 $r_i^s=y_i-X_i\hat\beta-Z_i\hat b_i$ 预测 $\varepsilon_i$，用于检查条件方差齐性与正态性；它已经把 $Z_i\hat b_i$ 减掉，所以看不到 $V_i=Z_iDZ_i'+\sigma^2I$ 中 $D$ 的部分，不能检验随机效应结构。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.2　手算标准化残差</div>
<p>设某受试者两次测量，$\hat V=\begin{pmatrix}4&2\\2&9\end{pmatrix}$，残差向量 $(1,-1)'$。求 $\hat V^{-1}$、其 Cholesky 因子 $L$（$LL'=\hat V^{-1}$），以及标准化残差 $L'(y-X\hat\beta)$ 的欧氏长度。这个长度与马氏距离有什么关系？</p>
<details><summary>展开答案</summary>
<div><p>$\det=32$，$\hat V^{-1}=\frac1{32}\begin{pmatrix}9&-2\\-2&4\end{pmatrix}$。Cholesky（下三角）$L=\frac1{\sqrt{32}}\begin{pmatrix}3&0\\-2/\sqrt{5}&? \end{pmatrix}$ 需按 $LL'=\hat V^{-1}$ 逐项算；更稳妥的做法是用 $\hat V^{-1/2}$ 作用于残差，平方和等于 $r'\hat V^{-1}r$，即马氏距离的平方。本题 $r'\hat V^{-1}r=(9+4+4+4)/32=21/32\approx0.656$，所以标准化残差向量长度约 0.81。要点：标准化残差的平方和 = 马氏距离平方，与 Cholesky 因子的具体取法无关。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.3　随机截距残差的相关</div>
<p>随机截距模型 $y_{ij}=\mu_{ij}+b_i+\varepsilon_{ij}$，$b_i\sim N(0,\tau^2)$，$\varepsilon_{ij}\sim N(0,\sigma^2)$ 独立。求 $\operatorname{cov}(y_{ij}-\mu_{ij},y_{ik}-\mu_{ik})$ 与相关系数。若 $\tau^2=1$、$\sigma^2=0.5$，相关系数是多少？</p>
<details><summary>展开答案</summary>
<div><p>协方差 $=\tau^2$（共享 $b_i$），方差 $=\tau^2+\sigma^2$，相关 $=\tau^2/(\tau^2+\sigma^2)$。代入得 $1/1.5=0.667$。所以同一受试者的原始残差高度相关；标准化必须用完整 $V_i$，只用 $\sigma$ 去除不够。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.4　读表 24.2</div>
<p>解释 $\beta_3$、$\beta_4$ 的含义；为什么模型中不纳入治疗主效应？LRT = 0.234、df = 2、p = 0.8895 说明什么？如果把 $H_0$ 改成 $\beta_3=0$（只检验线性交互），df 是多少？</p>
<details><summary>展开答案</summary>
<div><p>$\beta_3$ 是 D-青霉胺组与安慰剂组在对数胆红素线性斜率上的差，$\beta_4$ 是二次项系数的差。随机化在 $t=0$ 进行，两组基线均值应相同，所以不纳入治疗主效应（否则会拟合基线差异）。LRT 0.234 很小、p 0.8895，没有证据显示两组平均纵向演变不同。若只检验 $\beta_3=0$，df = 1；但通常应联合检验 $\beta_3=\beta_4=0$，因为治疗可能改变曲率而不改变平均斜率。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.5　趋势的来源</div>
<p>AIDS 的边际残差在拟合值小时更正，PBC 在拟合值大时更负。用退出机制解释这两个方向，并说明为什么不能据此断定 $X_i$ 误设。</p>
<details><summary>展开答案</summary>
<div><p>AIDS：拟合值小 = $\sqrt{\text{CD4}}$ 低 = 病情重 = 退出概率高；在低拟合值处，留下来的人相对「被删掉的人」有更高的 CD4，所以观测残差偏正。PBC：拟合值大 = 胆红素高 = 病情重 = 死亡/移植概率高；在高拟合值处，留下来的人胆红素相对低，所以观测残差偏负。两者都可由「退出依赖结局」解释，不需要 $X_i$ 误设；观测残差图无法区分这两者，这正是 MI 残差的动机。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.6　写出 S1–S3</div>
<p>对随机截距模型，写出固定访视时间下的 S1–S3，明确每一步抽什么、用什么分布。为什么 S2 只对随机效应模型需要？</p>
<details><summary>展开答案</summary>
<div><p>S1：$\hat\theta^{(l)}\sim N(\hat\theta,\widehat{\mathrm{var}}(\hat\theta))$，$\theta=(\beta,\sigma^2,\tau^2)$；S2：$b_i^{(l)}\sim N(\hat b_i,\widehat{\mathrm{var}}(\hat b_i\mid y_i^o))$，其中后验方差为 $\tau^2\sigma^2/(\tau^2+\sigma^2/m_i)$ 形式；S3：对未观测时点抽 $y_{ij}^{m(l)}\sim N(x_{ij}'\beta^{(l)}+b_i^{(l)},\sigma^{2(l)})$。边际模型没有 $b_i$，S3 直接抽 $N(x_{ij}'\beta^{(l)},\hat V_i^{(l)})$，所以不需要 S2。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.7　1/L 权重</div>
<p>设观测残差 1,000 个，缺失时点 200 个，$L=5$。若每个 MI 残差权重 1，缺失区域的总权重占比是多少？若权重 $1/L$，占比是多少？用这两个数解释本次 PBC 复算中「加权 0.006、不加权 0.223」的差别。</p>
<details><summary>展开答案</summary>
<div><p>权重 1 时总权重 1000+200×5=2000，缺失占 50%；权重 $1/L$ 时总权重 1000+200=1200，缺失占 16.7%。不加权把缺失区域放大 5 倍，loess 被填补值主导，所以端点差从 0.006 升到 0.223。$1/L$ 的作用是让每个缺失时点的总权重回到 1。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.8　随机访视的困难</div>
<p>为什么随机访视时间下不能简单地在固定网格上填补？比较 (24.8)、(24.10)、(24.11) 三个假定的强弱与参数个数，说明作者为什么说 (24.8) 最弱但可能不稳定。</p>
<details><summary>展开答案</summary>
<div><p>固定网格会在观测稀少的区间产生过多或过少的正残差，扭曲残差图；而且退出后的设计矩阵行 $x_i'(t_{ij})$、$z_i'(t_{ij})$ 本来未知。(24.8) 允许访视间隔依赖全部既往间隔与全部既往结局，约束最少但参数最多；(24.10) 只依赖既往间隔与最后观测值；(24.11) 只依赖最后观测值。假定越弱越不容易错，但需要估的参数越多、越不稳定；作者用 frailty 模型把「弱假定」变成可操作的模拟方案。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.9　循环论证吗？</div>
<p>「用拟合模型填补，再在填补数据上检查拟合，岂不是永远说模型好？」请用图 24.3 的四种组合回答：MI 残差能查什么、不能查什么？</p>
<details><summary>展开答案</summary>
<div><p>不完全是。MI 残差由拟合模型生成，所以缺失部分永远与模型相符，不能检验缺失部分的拟合；但观测部分的残差仍按观测数据计算，如果均值结构在观测区域失拟，MI 残差图仍会出现趋势（图 24.3 的「漏项 + MI」）。它能查观测部分的均值/协方差/分布假定，不能查缺失部分的分布，也不能替代敏感性分析。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.10　死亡之后的潜在结局</div>
<p>PBC 中 169 人移植或死亡。MI 残差要填补他们「若未退出本应观测到」的胆红素。这个概念困难在哪里？作者的辩护是什么？什么情况下你会拒绝使用 MI 残差？</p>
<details><summary>展开答案</summary>
<div><p>死亡后不存在「本应观测到」的胆红素（移植后更是换了器官），潜在结局的定义本身有争议；这就是 Kurland–Heagerty 等人讨论的「终止性事件」。作者的辩护是：MI 残差只是诊断装置，用来检查观测部分的模型拟合，不用于事件之后的推断。若研究目标本身是事件后的因果效应，或缺失机制明显 NMAR 且填补模型无法辩护，就应拒绝 MI 残差，改用模式混合/选择模型与敏感性分析。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 模型诊断 | model diagnostics | 检查模型假定的工具与图形 |
| 模型评估 | model assessment | 拟合优度、残差、影响诊断的总称 |
| 边际模型 | marginal model | 直接对 $E(y_i)$ 与 $V_i$ 建模 |
| 混合效应模型 | mixed-effects model | 固定效应 + 随机效应 |
| 层次模型 | hierarchical model | 条件分布 + 随机效应分布 |
| 随机截距 | random intercept | $b_{i0}$ |
| 随机斜率 | random slope | $b_{i1}$ |
| 固定效应 | fixed effects | $\beta$ |
| 随机效应 | random effects | $b_i$ |
| 方差成分 | variance components | $D$、$\sigma^2$ 的元素 |
| 设计矩阵 | design matrix | $X_i$、$Z_i$ |
| 边际协方差 | marginal covariance | $V_i=Z_iDZ_i'+\sigma^2I$ |
| 一阶自回归 | first-order autoregressive, AR(1) | $H_i(\phi)$ |
| 残差 | residual | $y_i-X_i\hat\beta$ |
| 标准化残差 | standardized residual | 用 $\hat V_i^{-1/2}$ 或 $\hat\sigma$ 去除尺度 |
| 边际残差 | marginal residual | 预测 $Z_ib_i+\varepsilon_i$ |
| 受试者特异残差 | subject-specific residual | 预测 $\varepsilon_i$ |
| 条件残差 | conditional residual | 同 subject-specific |
| 经验贝叶斯估计 | empirical Bayes estimate | $\hat b_i$ |
| Cholesky 因子 | Cholesky factor | $LL'=\hat V_i^{-1}$ |
| 缺失数据指示 | missing data indicator | $r_{ij}$ |
| 退出 | dropout / attrition | 后续全部缺失 |
| 退出时点 | dropout time | $d_i$ |
| 观测子向量 | observed sub-vector | $y_i^o$ |
| 缺失子向量 | missing sub-vector | $y_i^m$ |
| 完全随机缺失 | missing completely at random (MCAR) | 缺失与 $y$ 无关 |
| 随机缺失 | missing at random (MAR) | 给定观测后缺失与缺失值无关 |
| 非随机缺失 | not missing at random (NMAR) | 缺失依赖未观测值 |
| 样本矩 | sample moments | 均值、方差等 |
| loess 平滑 | loess smoother | 局部加权回归 |
| 多重填补残差 | multiply-imputed residuals | MI residuals |
| 后验预测分布 | posterior predictive distribution | $p(y^m\mid y^o)$ |
| 渐近贝叶斯 | asymptotic Bayes | $\theta\mid y^o\approx N(\hat\theta,\widehat{\mathrm{var}})$ |
| 填补次数 | number of imputations $L$ | 通常 5–10 |
| 加权 loess | weighted loess | 观测权重 1，填补权重 $1/L$ |
| 案例权重 | case weights | loess 的 weights |
| 访视过程 | visiting process | 生成测量时点的机制 |
| 非信息性访视 | non-informative visiting | 类似于 MAR |
| 访视间隔 | inter-visit time | $u_{ik}$ |
| 脆弱性模型 | frailty model | 条件/潜变量生存模型 |
| Gamma 脆弱性 | gamma frailty | $\omega_i\sim\mathrm{Gamma}(\sigma_\omega,\sigma_\omega)$ |
| Weibull 风险 | Weibull hazard | $\lambda_0(u)=\phi\psi u^{\psi-1}$ |
| 事件指示 | event indicator | $\delta_{v,ik}$ |
| 研究终点 | study end | $t_{\max}$ |
| 终止性事件 | terminating event | 死亡、移植 |
| 模式混合模型 | pattern-mixture model | 按缺失模式分层 |
| 选择模型 | selection model | 联合建模 $y$ 与 $r$ |
| 共享参数模型 | shared-parameter model | 潜变量连接两个过程 |
| 敏感性分析 | sensitivity analysis | 改变关键假定的分析 |
| 失拟 | lack of fit | 模型均值/协方差设定错误 |
| 过度代表 | over-representation | 填补点被重复计权 |
| 广义线性混合模型 | generalized linear mixed model (GLMM) | 非正态反应的混合模型 |
| 广义估计方程 | generalized estimating equations (GEE) | 边际半参数方法 |
| 多水平设计 | multilevel design | 层次数据的推广 |

## 易错点

1. **把观测残差图当完整数据诊断**。MAR 下样本矩有偏，图上的趋势可能只是退出。正确做法：MCAR 才可直接用；MAR 下用 MI 残差或至少把退出机制纳入解释。
2. **把 MAR 当成「残差可以用」**。MAR 保证的是似然/MI 推断有效（在模型正确时），不是保证观测残差图无偏。
3. **看到 loess 趋势就判定失拟**。趋势可能来自退出；先问「缺失机制是什么、谁退出了」。
4. **忘记混合模型残差相关**。原始残差共享随机效应；标准化要用完整 $V_i$，不能只用 $\sigma$。
5. **混淆条件残差与边际残差**。条件残差查个体内误差分布；边际残差查总体平均模型与 $V_i$。
6. **用原始残差做正态性检验**。原始残差尺度不同、相关；应标准化后再做。
7. **以为 MI 残差能检验缺失部分**。它由拟合模型生成，缺失部分永远「相符」；它检验的是观测部分。
8. **忘记 $1/L$ 权重**。每个缺失时点有 $L$ 个残差；不加权会把缺失区域放大 $L$ 倍。
9. **以为 $L$ 越大越好**。5–10 通常足够传播不确定性；$L$ 太大只增加计算，不改变结论。
10. **在死亡后填补并做推断**。填补值只能当诊断装置；事件后的潜在结局在概念上可能不存在。
11. **随机访视用固定网格**。会在观测稀少区间扭曲残差图；应建模访视过程或至少做敏感性分析。
12. **把访视非信息性当自动成立**。它类似于 MAR，是不可检验的假定；医生可能根据病情决定访视。
13. **把 frailty 当随机效应解释**。frailty 是生存模型的潜变量，尺度与解释都不同。
14. **用 MI 残差替代敏感性分析**。MI 残差查观测部分拟合；缺失部分的假定要靠敏感性分析。
15. **把教学模拟的数字当原书数字**。本讲的图 24.1、图 24.2 与 R 第 5 节都是教学构造/简化实现，原书没有给出这些数字。

## 原书问题记录

1. **译本页眉页码**：译本 `chapter38.html` 写「原书第 572–589 页」，这是 PDF 物理页；印刷页是 547–564，引用时须减 25。
2. **译本公式丢失**：chapter38 的公式在提取文本中多为空白/占位（24.1–24.11、S1–S3 的分布），本讲公式按 PDF 印刷页 547–563 重排，未依赖译本公式块。
3. **p.552 的 Cholesky 笔误**：原文「$H^{-1/2}$ denotes the Choleski factor of $H^{-1}$」应为 $\hat V_i^{-1/2}$ 是 $\hat V_i^{-1}$ 的 Cholesky 因子；$H_i(\phi)$ 只是 AR(1) 相关结构，不是协方差矩阵。
4. **参考文献拼写**：正文与文献写「Pinheiro and Bate, 2000」，正确是 **Bates**（原书漏了末尾的 s）。
5. **AIDS 退出比例**：467 人中 279 人完成，退出 188 人，188/467 = 40.26%，应约 40.3%；书中写 40.4%。可能「279 完成」是 278 的笔误，或分母口径不同。
6. **表 24.2 的 $\rho_{b0,b2}$**：书 0.011，本次复现 0.015；差 0.004，远小于标准误 0.210，属版本/舍入差异，不是实质性矛盾。
7. **表 24.2 的 $\sigma_{b0}$**：书 1.000 整，本次 0.9988；书中可能做了四舍五入或使用了不同的优化器。
8. **LRT 的 p 值**：书 0.8895，本次 0.8894；舍入差异。
9. **p.581 的「parameters」**：原文说被积函数第二项是「the posterior distribution of the parameters」，但在 $p(y^m\mid y^o;\theta_y)=\int p(y^m\mid b;\theta_y)p(b\mid y^o;\theta_y)db$ 里，第二项是**随机效应**的后验，不是固定参数的后验；固定参数的后验在 (24.7) 的外层积分里。
10. **参考文献 Malincho**：Murtaugh et al. (1994) 的作者应为 **Malinchoc, M.**，书中拼成 Malincho。
11. **Nobre and Singer (2007) 文献条目**：只写「Biometrical Journal 6, 863–875」，缺卷号 49；不影响引用，但检索时要注意。
12. **图 24.3/24.4 的轴标签**：图题说「Observed standardized marginal residuals」，纵轴却写「MI Marginal Residuals」；图中同时有观测与 MI 残差，轴标签只写 MI 容易误读。
13. **「standardized」在图 24.3 中的范围**：图题说 standardized，但正文 24.4.1 的模拟方案没有明确残差是标准化还是原始；本讲按「标准化边际残差」理解，并在图 24.2 中用本次复算的边际残差（未标准化）作对照，数值不可直接对比。
14. **表 24.1 的 $\sigma$**：模型写 $\varepsilon^*\sim N(0,V_i)$、$V_i=\sigma^2H_i(\phi)$，表中 $\sigma$ 是边际残差标准差（4.869），不是方差；读表时不要当 $\sigma^2$。
15. **p.549 的「unbiased estimates for $\beta$」**：严格说，MAR 下似然推断的相合性需要联合模型正确；把 $V_i$ 误设说成「导致有偏」是简化说法，读者应理解为「在给定模型族内，$V_i$ 的误设会破坏相合性」。
16. **「randomization valid」与「randomization-valid」**：本章没有出现，但相邻章节混用；引用时统一。
17. **表 24.1 的 $\sigma$、$\phi$ 没有 p 值**：原书只给估计与标准误，不给 p 值；本讲 R 脚本机械计算了 est/se 的 z 与双侧 p，仅作算术核对，不应解读为对 $\sigma$、$\phi$ 的假设检验（方差参数的推断通常用 Wald 区间或似然比，不直接用正态 p 值）。
18. **AIDS 数据不可得**：`JM` 包未安装、本机无网络，表 24.1 未重新拟合；只做了 z/p 的算术核对。这不是原书的问题，是本讲环境限制，特此说明。

## 复习清单

- [ ] 我能写出边际模型 (24.1)、混合模型 (24.2) 与蕴含边际模型 (24.3)。
- [ ] 我能解释完整数据下 $V_i$ 误设只影响效率、缺失数据下可能影响无偏性。
- [ ] 我能区分边际残差、标准化边际残差、受试者特异残差、混合模型边际残差。
- [ ] 我能写出 (24.4)、(24.5)、(24.6) 并说出各自检查什么。
- [ ] 我能解释混合模型原始残差为什么相关，标准化在什么条件下白化。
- [ ] 我能写出 $r_{ij}$、$d_i$、$y_i^o$、$y_i^m$ 的定义。
- [ ] 我能说明 MCAR、MAR、NMAR 下观测残差图分别能得出什么结论。
- [ ] 我能复述 AIDS 与 PBC 残差图的方向，并用退出机制解释。
- [ ] 我能写出 (24.7) 与多元正态条件分布公式。
- [ ] 我能按 S1–S3 描述固定访视的模拟方案，并说明 S2 只对混合模型需要。
- [ ] 我能解释 $L=5$–10 的选择与 $1/L$ 权重。
- [ ] 我能说明随机访视下固定网格为什么扭曲残差图。
- [ ] 我能写出 (24.8)、(24.10)、(24.11) 并比较强弱。
- [ ] 我能写出 Weibull + Gamma 脆弱性模型 (24.9)。
- [ ] 我能按 S1–S3 描述随机访视的模拟方案。
- [ ] 我能推出 Gamma 脆弱性后验的 $A,B$。
- [ ] 我能说明 MI 残差「能查观测部分、不能查缺失部分」。
- [ ] 我能用图 24.3 的 2×2 解释为什么不是循环论证。
- [ ] 我能解释死亡作为终止性事件带来的概念困难与作者的辩护。
- [ ] 我能复述表 24.2 的复现结果（最大差 0.0003，LRT 0.234）。
- [ ] 我能解释 PBC 观测残差五分位从 +0.028 到 −1.258，MI 加权后回到 0.008。
- [ ] 我能解释加权与不加权 loess 的差别（0.006 vs 0.223）。
- [ ] 我能说出本章方法的四个推广方向。
- [ ] 我能指出本章至少三条不能做的事（缺失部分拟合、死亡后推断、替代敏感性分析）。
- [ ] 我能把本章的操作结论压成一句：缺失数据下，观测残差继承了退出；MI 残差把「完整数据」造出来，让诊断回到熟悉的地面——但它只诊断看得见的部分。

> **下一讲**：没有下一章了——第 6 部分与全书到此结束。回到[教程首页](index.html)可以查看全书路线、术语索引与复现记录；如果想重读本章的前置内容，[第 15 讲](15-sensitivity-analysis-overview.html)的缺失机制与[第 11 讲](11-mi-introduction.html)的多重填补是最直接的先修。
