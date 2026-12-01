# 第 13 章　动脉内 tPA 的优化

## 学习目标

读完这一讲，你应该能够：

1. 说明急性缺血性卒中（AIS）为什么有 6 小时治疗窗，以及动脉内（IA）tPA 的给药方式与静脉（IV）tPA 的区别。
2. 写出 IA tPA 方案的两个设计变量 $(c,q)$，并解释在 $V=1$ 的约定下最大总剂量、推注量与持续输注量各是什么。
3. 说明疗效 $Y_E$ 为什么在 $0$ 处有点质量、为什么在 $t^*$ 处右删失、为什么实际是**区间删失**。
4. 写出混合分布的概率密度与分布函数，解释点质量项 $p_0$ 与连续风险项 $\lambda$ 各自负责什么。
5. 写出 $p_0(c,q,\alpha)$ 与累积给药剂量 $d(s,c,q)$ 的公式 (13.1)–(13.2)，说明两个关键临床假定。
6. 写出风险函数 (13.3) 与累积风险 $\Lambda$，解释 $\alpha_3$（基线风险）、$\alpha_5$（log-logistic 形状）与 $\alpha_1,\alpha_2$ 的作用。
7. 写出毒性模型 (13.4)，说明推注项、持续输注项、未溶解指示项与基线风险各对应哪个 $\beta$。
8. 说明为什么 $Y_T$ 的条件分布依赖 $Y_E$，以及 $q=0$ 时模型怎样降维（dim 11 → 9）。
9. 写出连续观测与区间删失两种似然，说明第二项为什么被 (13.5) 的和式替换。
10. 写出平均效用 $\bar U(c,q\mid\theta)$ 与后验均值目标，说明可接受性规则 (13.6)–(13.7) 与「不跳级」约束。
11. 说明 Table 13.1 的效用取值、Table 13.2 的 40 个先验均值、Table 13.3 的六情景，以及 Figure 13.1–13.3 各展示什么。
12. 说明伪抽样三步先验、MCMC 与 MCSE 收敛判据，并区分「原书模拟值」与「本教程教学参数」。

## 先修检查

本讲假定你已掌握：

- **贝叶斯后验与后验均值决策**（第 2–4 讲）：给定数据 $D_n$，用后验期望效用比较方案。
- **比例风险与累积风险**（第 5 讲的事件时间部分）：$h(t)$、$H(t)=\int_0^t h$、$S(t)=e^{-H(t)}$。
- **删失与区间删失**（第 5、11 讲）：右删失、区间删失似然、为什么区间只贡献 $F(b)-F(a)$。
- **log-logistic 风险**：形如 $\alpha_4\alpha_5 d^{\alpha_5-1}/(1+\alpha_4 d^{\alpha_5})$ 的风险函数，其累积风险是对数形式。
- **网格搜索与可接受集**：在有限个 $(c,q)$ 组合上比较后验均值，用后验概率门控剔除太毒或太无效的方案。

若对区间删失不熟，先回看第 11 讲 11.5 节：只知道 $a$ 与 $b$ 之间时，似然贡献是 $F(b)-F(a)$，而不是密度 $f(y)$。

---

## 13.0 本章地图

这一章把「剂量」拆成两个可以分别调整的维度：**浓度** $c$ 与**推注比例** $q$。它要回答四个问题：

| 问题 | 本章位置 |
|---|---|
| 为什么 IA tPA 的「剂量」不是单一数字？ | 13.1：$c$ 与 $q$ 分别控制总量与给药节奏 |
| 疗效与毒性怎样随 $(c,q)$ 变化？ | 13.2：点质量 + 连续风险的混合模型、毒性条件模型 |
| 怎样用效用把疗效时间与 SICH 放在同一把尺上？ | 13.3：Table 13.1、平均效用、可接受性规则 |
| 先验与模拟怎样评估设计？ | 13.4–13.5：伪抽样先验、六情景、Figure 13.1–13.3 |

与第 11 讲的「剂量–方案」不同，本章的方案空间只有 8 个点：$q\in\{.10,.20\}$、$c\in\{.20,.30,.40,.50\}$。设计不是找连续最优，而是在这个矩形网格上做序贯选择。

---

## 13.1 卒中的快速治疗

### 13.1.1 临床背景：为什么必须快

急性缺血性卒中（acute ischemic stroke, AIS）是成人死亡与残疾的主要原因之一。IA 纤溶治疗必须在卒中发作后 **6 小时内**完成。操作方式是把溶栓药物经两根套叠导管直接送到脑动脉中引发卒中的血栓部位：

- 支撑导管置于颈动脉内；
- 较细的微导管套在支撑导管内，直接置入血栓；
- 两根导管经股动脉鞘引入，在 X 线透视引导下沿颈动脉送到血栓处；
- 药物经微导管输注，目标是溶解血栓。

组织型纤溶酶原激活剂（tPA）用于成人 AIS 的**静脉**治疗已比较成熟；而 **IA tPA 的安全且有效浓度尚未确立**。本章的设计就是为 IA tPA 找一个既安全又能快速溶解血栓的 $(c,q)$。

**教学补充（不是原书内容）。**「6 小时」是临床入组窗，不是随访窗。本章的疗效随访窗是 $t^*=120$ 分钟：从开始输注起，最多观察 120 分钟血栓是否溶解。两个时间尺度不要混。

### 13.1.2 两个设计变量：浓度 c 与推注比例 q

设 $V$ 为固定的最大输注体积，$c$ 为按体重计的 tPA 浓度（mg/kg）。最大总剂量是 $cV$。不失一般性取 $V=1$，于是：

- 最大总剂量 = $c$；
- 初始推注量 = $cq$；
- 剩余量 = $c(1-q)$，在最长 $t^*$ 的固定时段内以恒定速率连续输注。

因此一个方案是二维的 $\rho=(c,q)$，而不是单一剂量。$c$ 决定「一共有多少药」，$q$ 决定「多少药先一次性推入、多少药慢慢输」。

**为什么推注重要？** 推注可能让血栓在 $s=0$ 处**瞬间**溶解；这是后面点质量 $p_0$ 的来源。连续输注则提供持续溶解的机会，对应连续风险 $\lambda(s,\cdot)$。

### 13.1.3 疗效：带点质量的溶解时间

疗效定义为溶解血栓所需的时间 $Y_E$，包括「推注后立即溶解」的情形。这意味着

$$
\Pr(Y_E=0)>0,
$$

即 $Y_E$ 的分布在 $0$ 处有一个**点质量**。一旦判定血栓已溶解就停止输注；否则 $Y_E$ 在 $t^*$ 处右删失。

把时间标准化为 $s=t/t^*\in[0,1]$。若疗效能被连续观测，每位患者的疗效数据就是「$Y_E$ 的精确时间」或「在 $s=1$ 处删失」。实际不是连续观测：

- 开始输注并给推注时先做一次影像；
- 若未立即溶解，此后每 15 分钟检查一次，直到 $t^*=120$ 分钟；
- 观测区间是 $[0,15],(15,30],\ldots,(105,120],(120,\infty]$。

所以 $Y_E$ 在 $0$ 到 $t^*$ 之间是**区间删失**（只知落在哪个 15 分钟格子），在 $t^*$ 处是行政右删失。例如第 45 分钟未溶、第 60 分钟已溶，只能写成「$Y_E$ 落在 $45$–$60$ 分钟之间」。

### 13.1.4 毒性：SICH

毒性定义为症状性脑内出血（symptomatic intra-cerebral hemorrhage, SICH）的二元示性变量 $Y_T$。SICH 的特征是：按标准化卒中严重度量表与基线相比出现神经功能恶化；它与高致残率和高死亡率相关。SICH 在输注开始后固定时间（通常 24 或 48 小时）用头部 CT 或 MRI 评估。

**关键依赖关系。** 毒性在输注完成后才评定，而患者实际接受的药量取决于 $Y_E$（溶解早就早停药），所以 $Y_T$ 的分布依赖 $Y_E$。这不是普通的两端点二元模型，而是「先看疗效时间，再决定毒性概率」的条件模型。

### 13.1.5 设计目标与两个子问题

Thall et al. (2011) 给出基于效用的设计：在考察的 $(c,q)$ 矩形网格上，用结局自适应序贯设计找最优方案。两个子问题是：

1. 给出 $Y_E$ 与 $[Y_T\mid Y_E]$ 的概率模型，既要灵活，又要作为 $(c,q)$ 的函数容易处理，并且反映给药与观测方式；
2. 构造自适应决策规则，为相继的患者队列选择 $(c,q)$。

原书的网格是 $q=.10,.20$ 与 $c=.20,.30,.40,.50$ 的 8 个组合；最大样本量 $N=36$，队列规模 1。评估指标包括每个组合的选中比例、接受治疗的患者数，以及汇总指标 $R_{\mathrm{select}}$。

**教学补充。** 这里的「剂量探索」本质上是在 8 个点上的**多目标决策**：每个点有疗效时间分布与 SICH 风险，需要用效用把两者合成一个数。第 6 讲的效用框架在这里第一次处理「结局本身是时间、且被区间删失」的情形。

---

## 13.2 概率模型

### 13.2.1 混合分布：点质量 + 连续风险

设 $\alpha$ 是 $[Y_E\mid c,q,\alpha]$ 的参数向量。该分布是两部分混合：

- 在 $s=0$ 处对应推注的**离散点质量** $p_0(c,q,\alpha)$；
- 在 $(0,\infty)$ 上对应连续输注的**连续成分**，由风险函数 $\lambda(s,c,q,\alpha)$ 刻画。

记连续风险的积分为

$$
\Lambda(s,c,q,\alpha)=\int_0^s \lambda(y,c,q,\alpha)\,dy,
$$

则 $Y_E$ 的累积风险函数是

$$
-\log\{1-p_0(c,q,\alpha)\}+\Lambda(s,c,q,\alpha),\qquad s\ge0.
$$

这个式子的读法：点质量把「存活到 $s>0$」的概率一次性扣掉 $1-p_0$，之后再由连续风险累积。由此得到概率密度

$$
f_E(y,c,q,\alpha)
=p_0(c,q,\alpha)\mathbf 1(y=0)
+\{1-p_0(c,q,\alpha)\}\lambda(y,c,q,\alpha)e^{-\Lambda(y,c,q,\alpha)}\mathbf 1(y>0),
$$

和分布函数

$$
F_E(y,c,q,\alpha)=1-\{1-p_0(c,q,\alpha)\}e^{-\Lambda(y,c,q,\alpha)},\qquad y\ge0.
$$

因为 $\Lambda(0,c,q,\alpha)=0$，所以 $F_E(0,c,q,\alpha)=p_0(c,q,\alpha)$。这两条是后面算似然与区间概率的基础。

### 13.2.2 点质量模型 (13.1)

下面的参数模型允许 $p_0$ 与 $\lambda$ 都随 $c$ 与 $q$ **非线性**变化，把它们定义为 $c^{\alpha_1}$ 与 $q^{\alpha_2}$ 的函数，其中 $\alpha_1,\alpha_2>0$。模型基于两个关键临床假定：

1. $p_0(c,q,\alpha)$ 随 $c$ 与 $q$ 递增；
2. 只有给了推注，血栓才可能在 $s=0$ 处瞬间溶解。

因此对所有 $c>0$ 有 $p_0(c,0,\alpha)=0$，对所有 $0\le q\le1$ 有 $p_0(0,q,\alpha)=0$。满足这些性质的一个简单而灵活的函数是

$$
p_0(c,q,\alpha)=1-\exp\left(-\alpha_0 c^{\alpha_1}q^{\alpha_2}\right),\qquad \alpha_0>0.
\tag{13.1}
$$

**逐项读法：**

- $q=0$ 时 $q^{\alpha_2}=0$，指数为 0，$p_0=0$：没有推注就没有瞬时溶解。
- $c=0$ 时同理 $p_0=0$：没有药就没有瞬时溶解。
- $\alpha_0$ 控制整体尺度；$\alpha_1$ 控制对浓度的曲率；$\alpha_2$ 控制对推注比例的曲率。
- 原书没有给 $\alpha$ 的数值；13.4 节用 Table 13.2 的 8 个先验均值反推先验，而不是直接指定 $\alpha$。

### 13.2.3 累积给药剂量 (13.2)

在连续输注期间，标准化时间 $s$ 之前已经给的**累积剂量**是

$$
d(s,c,q)=c\{q+(1-q)s\}.
\tag{13.2}
$$

它关于 $s$ 线性递增：斜率 $c(1-q)$，在 $s=0$ 取最小值 $d(0,c,q)=cq$（推注量），在 $s=1$ 取 $d(1,c,q)=c$（最大总剂量）。

为了得到更灵活的 $\lambda$，再把 $c$ 与 $q$ 分别换成 $c^{\alpha_1}$ 与 $q^{\alpha_2}$：

$$
d(s,c^{\alpha_1},q^{\alpha_2})
=c^{\alpha_1}\left\{q^{\alpha_2}+(1-q^{\alpha_2})s\right\}.
$$

这叫**有效累积给药剂量**。它仍然在 $s$ 上线性，但两个端点是 $c^{\alpha_1}q^{\alpha_2}$ 与 $c^{\alpha_1}$。

### 13.2.4 连续风险 (13.3) 与累积风险

连续输注期间血栓溶解的风险函数必须满足五条性质：

1. 关于 $s$ 连续；
2. 关于 $s$ 可单调递增、单调递减或非单调；
3. $\lambda(s,0,q,\alpha)>0$，允许未给 tPA 时的非零基线风险；
4. $\lambda(s,c,0,\alpha)>0$，允许没有推注时仍可能溶解；
5. 随 $c$ 与 $q$ 递增，且可对 $c$ 或 $q$ 非线性。

构造方式是先用 (13.2) 的剂量，再写成

$$
\lambda(s,c,q,\alpha)
=\alpha_3+
\frac{\alpha_4\alpha_5\{d(s,c^{\alpha_1},q^{\alpha_2})\}^{\alpha_5-1}}
{1+\alpha_4\{d(s,c^{\alpha_1},q^{\alpha_2})\}^{\alpha_5}},
\qquad s>0,
\tag{13.3}
$$

其中所有 $\alpha_j>0$（$j=1,\ldots,5$）。逐项读法：

- $\alpha_3$ 是**未给 tPA 时的基线溶解风险**；
- 加在 $\alpha_3$ 上的比值项是以有效累积剂量为自变量、以 $\alpha_5$ 为形状参数的 **log-logistic 风险**；
- $\alpha_1$ 让 $\lambda$ 关于 $c$ 非线性；
- $\alpha_2$ 决定连续输注贡献 $c^{\alpha_1}(1-q^{\alpha_2})s$ 与推注贡献 $c^{\alpha_1}q^{\alpha_2}$ 的相对大小。

相应的累积风险是

$$
\Lambda(s,c,q,\alpha)
=\alpha_3s+
\frac{1}{c^{\alpha_1}(1-q^{\alpha_2})}
\log\left[
\frac{1+\alpha_4\{d(s,c^{\alpha_1},q^{\alpha_2})\}^{\alpha_5}}
{1+\alpha_4(c^{\alpha_1}q^{\alpha_2})^{\alpha_5}}
\right],
\qquad s>0.
$$

**教学补充：这个闭式怎么来的。** 对 $s$ 求导时，$d$ 的导数是 $c^{\alpha_1}(1-q^{\alpha_2})$。把比值项的导数写出来：

$$
\frac{d}{ds}\left[\frac{1}{c^{\alpha_1}(1-q^{\alpha_2})}
\log\{1+\alpha_4 d^{\alpha_5}\}\right]
=\frac{\alpha_4\alpha_5 d^{\alpha_5-1}}{1+\alpha_4 d^{\alpha_5}}
=\lambda-\alpha_3.
$$

所以 $\Lambda$ 的导数正好是 $\lambda$。R 脚本第 3 节用数值积分核对，最大绝对差 $8.9\times10^{-16}$。

**$q=0$ 的简化。** 若不给初始推注，$q=0$，有效剂量退化为 $d(s,c^{\alpha_1},0)=c^{\alpha_1}s$。此时 $\alpha_2$ 从模型中删去，风险函数变为

$$
\lambda(s,c,0,\alpha)=\alpha_3+
\frac{\alpha_4\alpha_5(c^{\alpha_1}s)^{\alpha_5-1}}
{1+\alpha_4(c^{\alpha_1}s)^{\alpha_5}},
\qquad s>0,
$$

累积风险变为

$$
\Lambda(s,c,0,\alpha)=\alpha_3s+c^{-\alpha_1}\log\{1+\alpha_4(c^{\alpha_1}s)^{\alpha_5}\},
\qquad s>0,
$$

且 $\dim(\alpha)$ 由 6 减为 5。

### 13.2.5 毒性模型 (13.4)

$Y_T$ 的分布定义为在给定 $Y_E$ 下的条件分布，因为毒性在 48 小时经影像评定，此时 $Y_E$ 已观测，且它是 $c,q,Y_E$ 的非线性函数。模型要容纳两种机制：$Y_E$ 更大（持续输注的药量更多）或血栓未溶解，都可能增加毒性风险。

记 $a\wedge b=\min(a,b)$，$\beta=(\beta_0,\ldots,\beta_4)$，模型为

$$
\pi_T(Y_E,c,q,\beta)
=\Pr(Y_T=1\mid Y_E,c,q,\beta)
=1-\exp\{-\eta_T(Y_E,c,q,\beta)\},
\tag{13.4}
$$

其中线性项是

$$
\eta_T(Y_E,c,q,\beta)
=\beta_0+\beta_2c^{\beta_1}q
+\beta_3c^{\beta_1}(1-q)(Y_E\wedge1)
+\beta_4\mathbf 1(Y_E>1).
$$

**逐项读法：**

- $\beta_2c^{\beta_1}q$ 是**推注**的效应；
- $\beta_3c^{\beta_1}(1-q)(Y_E\wedge1)$ 是**连续输注部分**的效应，输注越久累积越多，但 $Y_E\wedge1$ 把它截到最多 1；
- $\beta_4$ 是**血栓未溶解**（$Y_E>1$）的额外效应；
- $1-e^{-\beta_0}$ 是**未给 tPA 时**的基线毒性概率（按 $\Pr(Y_T=1)=1-e^{-\eta_T}$ 代入 $\eta_T=\beta_0$）。

由于 $Y_E$ 在每个评估区间末被观测，作为 $\eta_T$ 的协变量时它只取区间端点的值（Table 13.1），除非它出现在 $\mathbf 1(Y_E>1)$ 中。若某些患者的评估时间偏离计划，似然可以按实际观测时间记录的实际区间修正。

模型参数向量 $\theta=(\alpha,\beta)$ 的维数是 **11**（$\alpha$ 6 个 + $\beta$ 5 个）。

### 13.2.6 交互演示：教程图 13-A　三个函数的灵活性

原书 Figure 13.1 用四个面板展示 $p_0(c,q)$ 与 $\pi_T(c,q,.5)$ 作为 $c$ 与 $q$ 的函数可以多么灵活。原书没有报告画图所用的参数值；下面的重画使用三组**教学参数**，只求形状上与原文同类，不能反推原书数值。

```html
<div class="viz" data-viz id="viz-13-flex">
  <div class="viz-head">
    <p class="viz-title">教程图 13-A（重画 Figure 13.1）　点质量与毒性的灵活性</p>
    <p class="viz-sub">左列是推注瞬时溶解概率 $p_0(c,q)$，右列是毒性概率 $\pi_T(c,q,Y_E)$（$Y_E$ 用滑块选）。三组曲线 A/B/C 是教学参数，不是原书 Figure 13.1 的参数；只用于观察形状可以怎样变化。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:300px">
        <label for="ye-13">右列取 $Y_E$ 的值 <output id="ye-13-out">0.50</output></label>
        <input type="range" id="ye-13" min="0" max="1" step="0.05" value="0.5">
      </div>
    </div>
    <div style="display:grid;grid-template-columns:1fr;gap:10px">
      <div><p class="mini-title">$p_0(c,q)$，$q=.10$</p><div id="fig-13-flex-1" class="chart-scroll"></div></div>
      <div><p class="mini-title">$\pi_T(c,q,Y_E)$，$q=.10$</p><div id="fig-13-flex-2" class="chart-scroll"></div></div>
      <div><p class="mini-title">$p_0(c,q)$，$c=.30$</p><div id="fig-13-flex-3" class="chart-scroll"></div></div>
      <div><p class="mini-title">$\pi_T(c,q,Y_E)$，$c=.30$</p><div id="fig-13-flex-4" class="chart-scroll"></div></div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-13-flex"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>参数组 A（实线）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>参数组 B（虚线）</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>参数组 C（点线）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var Chart = window.Phase12 && window.Phase12.Chart;
    var host1 = document.getElementById("fig-13-flex-1");
    if (!host1 || !Chart) return;
    var out = document.getElementById("ro-13-flex");
    var yeIn = document.getElementById("ye-13"), yeOut = document.getElementById("ye-13-out");
    var setsP = [
      { a0: .80, a1: 1.0, a2: .5 },
      { a0: 2.00, a1: .5, a2: .5 },
      { a0: 6.00, a1: 2.0, a2: 1.0 }
    ];
    var setsT = [
      { b0: .05, b2: 2.50, b3: 1.67, b4: 1.0 },
      { b0: .50, b2: 5.00, b3: 1.02, b4: 1.0 },
      { b0: -.90, b2: 10.0, b3: 6.20, b4: 1.0 }
    ];
    var cols = ["var(--series-1)", "var(--series-2)", "var(--series-5)"];
    var dashes = [null, "5 4", "1 4"];
    function p0(set, c, q) { return 1 - Math.exp(-set.a0 * Math.pow(c, set.a1) * Math.pow(q, set.a2)); }
    function piT(set, c, q, ye) {
      var eta = set.b0 + set.b2 * c * q + set.b3 * c * (1 - q) * Math.min(ye, 1) + set.b4 * (ye > 1 ? 1 : 0);
      return 1 - Math.exp(-Math.max(eta, 0));
    }
    function makeChart(host, xLabel, yLabel, xDomain, xTickValues, yMax) {
      return new Chart(host, {
        height: 210, xDomain: xDomain, yDomain: [0, yMax],
        xTickValues: xTickValues, yTicks: 5,
        xLabel: xLabel, yLabel: yLabel,
        xFormat: function (v) { return v.toFixed(2).replace(/0$/,""); },
        yFormat: function (v) { return v.toFixed(1); },
        margin: { top: 18, right: 16, bottom: 38, left: 58 }
      }).setScales(xDomain, [0, yMax]).axes();
    }
    function draw() {
      var ye = +yeIn.value;
      yeOut.textContent = ye.toFixed(2);
      var cGrid = [.20, .24, .28, .32, .36, .40, .44, .48, .50];
      var qGrid = [0, .125, .25, .375, .5, .625, .75, .875, 1];
      var host2 = document.getElementById("fig-13-flex-2");
      var host3 = document.getElementById("fig-13-flex-3");
      var host4 = document.getElementById("fig-13-flex-4");
      var ch1 = makeChart(host1, "c", "p0", [.18, .52], [.2, .3, .4, .5], .40);
      var ch2 = makeChart(host2, "c", "πT", [.18, .52], [.2, .3, .4, .5], .80);
      var ch3 = makeChart(host3, "q", "p0", [0, 1], [0, .25, .5, .75, 1], 1);
      var ch4 = makeChart(host4, "q", "πT", [0, 1], [0, .25, .5, .75, 1], 1);
      for (var k = 0; k < 3; k++) {
        var pPts = cGrid.map(function (c) { return [c, p0(setsP[k], c, .10)]; });
        var tPts = cGrid.map(function (c) { return [c, piT(setsT[k], c, .10, ye)]; });
        var pPts2 = qGrid.map(function (q) { return [q, p0(setsP[k], .30, q)]; });
        var tPts2 = qGrid.map(function (q) { return [q, piT(setsT[k], .30, q, ye)]; });
        ch1.line(pPts, { color: cols[k], width: k === 0 ? 1.8 : 1.4, dash: dashes[k] });
        ch2.line(tPts, { color: cols[k], width: k === 0 ? 1.8 : 1.4, dash: dashes[k] });
        ch3.line(pPts2, { color: cols[k], width: k === 0 ? 1.8 : 1.4, dash: dashes[k] });
        ch4.line(tPts2, { color: cols[k], width: k === 0 ? 1.8 : 1.4, dash: dashes[k] });
      }
      var vals = [setsT[0], setsT[1], setsT[2]].map(function (s) { return piT(s, .30, .20, ye); });
      out.innerHTML = "<strong>$Y_E=" + ye.toFixed(2) + "$：</strong>在 $(c,q)=(.30,.20)$ 处，三组教学参数的 $p_0$ 分别为 " +
        p0(setsP[0], .30, .20).toFixed(3) + " / " + p0(setsP[1], .30, .20).toFixed(3) + " / " +
        p0(setsP[2], .30, .20).toFixed(3) + "；$\\pi_T$ 分别为 " + vals[0].toFixed(3) + " / " +
        vals[1].toFixed(3) + " / " + vals[2].toFixed(3) +
        "。<br><span class='muted'>原书 Figure 13.1 的目的是展示函数形状的灵活性，没有给出参数值；本图不能用于反推原书曲线。$Y_E>1$ 时 $\\pi_T$ 还加 $\\beta_4$；滑块上限为 1，不展示这一项。</span>";
    }
    yeIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点（原书立场）。** 左列说明 $p_0$ 可以对 $c$ 或 $q$ 呈凸、凹、近线性等不同形状；右列说明毒性同样可以随 $c$ 或 $q$ 呈不同形状。模型的价值不是「曲线一定长这样」，而是**在同一个参数族里允许这些形状**，再由先验与数据决定具体形状。

### 13.2.7 联合分布与连续观测似然

给定 $\pi_T(y_E,c,q,\beta)$ 与 $Y_E$ 的边际密度 $f_E(y_E\mid c,q,\alpha)$，$Y=(Y_E,Y_T)$ 的联合分布是

$$
f_{E,T}(y_E,y_T\mid c,q,\theta)
=f_E(y_E\mid c,q,\alpha)\Pr(Y_T=y_T\mid y_E,c,q,\beta),
\qquad y_T=0,1,\ y_E\ge0.
$$

也就是说：先按 $f_E$ 抽疗效时间，再按条件概率 $\pi_T(y_E,\cdot)$ 抽毒性。这个分解是后面所有似然与区间概率的基础。

若 $Y_E$ 被**连续观测**，记 $\bar\pi_T=1-\pi_T$，每位患者的似然是三项之和：

$$
\begin{aligned}
L(Y\mid c,q,\theta)
={}&\big[p_0(c,q,\alpha)\,
\pi_T(0,c,q,\beta)^{Y_T}\bar\pi_T(0,c,q,\beta)^{1-Y_T}\big]^{\mathbf 1(Y_E=0)}\\
&\times\big[f_E(Y_E\mid c,q,\alpha)\,
\pi_T(Y_E,c,q,\beta)^{Y_T}\bar\pi_T(Y_E,c,q,\beta)^{1-Y_T}\big]^{\mathbf 1(0\lt Y_E\le1)}\\
&\times\big[\{1-F_E(1\mid c,q,\alpha)\}\,
\pi_T(1,c,q,\beta)^{Y_T}\bar\pi_T(1,c,q,\beta)^{1-Y_T}\big]^{\mathbf 1(Y_E\gt1)}.
\end{aligned}
$$

三项分别对应：

1. **推注瞬时溶解**（$Y_E=0$）：概率 $p_0$，毒性取 $\pi_T(0,c,q,\beta)$；
2. **连续输注期间溶解**（$0\lt Y_E\le1$）：密度 $f_E$，毒性取 $\pi_T(Y_E,c,q,\beta)$；
3. **到 $s=1$ 仍未溶解**（$Y_E\gt1$）：概率 $1-F_E(1)$，毒性取 $\pi_T(1,c,q,\beta)$（协变量截到 1，另加 $\beta_4$ 的未溶解效应）。

每个指示函数只让一项生效，所以三者不会重复计数。

### 13.2.8 区间删失似然 (13.5)

实际中 $Y_E$ 只能在相继区间末端被评估，似然必须处理区间删失。对时间区间 $I_E=(y_E^a,y_E^b]\subset[0,1]$，记

$$
\pi_{E,T}(I_E,y_T\mid c,q,\theta)
=\Pr(y_E^a\lt Y_E\le y_E^b,\ Y_T=y_T\mid c,q,\theta).
$$

这是仅知道 $y_E^a\lt Y_E\le y_E^b$ 时的概率。此时 tPA 输注在时间 $y_E^b$ 停止，毒性概率取 $\pi_T(y_E^b,c,q,\beta)$，于是

$$
\begin{aligned}
\pi_{E,T}(I_E,y_T\mid c,q,\theta)
&=\Pr(y_E^a\lt Y_E\le y_E^b\mid c,q,\alpha)\,
f_{T\mid E}(y_T\mid y_E^b,c,q,\beta)\\
&=\{F_E(y_E^b\mid c,q,\alpha)-F_E(y_E^a\mid c,q,\alpha)\}\,
\pi_T(y_E^b,c,q,\beta)^{y_T}
\{1-\pi_T(y_E^b,c,q,\beta)\}^{1-y_T}.
\end{aligned}
$$

**为什么用上端点？** 因为区间内具体何时溶解未知，但「输注在 $y_E^b$ 停止」是已知的，所以实际给药量由 $y_E^b$ 决定。毒性模型因此取上端点的 $Y_E$。这是原书的建模约定（原书写 $\beta_T$，实际指向量 $\beta$；见问题 133）。

设 $\{I_{E,1},\ldots,I_{E,M}\}$ 是把 $(0,1]$ 划分成 $Y_E$ 可能落入的子区间（这里 $M=8$：$[0,15],\ldots,(105,120]$）。在连续观测似然的乘积中，第二项替换为

$$
\prod_{m=1}^{M}
\big[\pi_{E,T}(I_{E,m},1\mid c,q,\theta)^{Y_T}
\pi_{E,T}(I_{E,m},0\mid c,q,\theta)^{1-Y_T}\big]^{\mathbf 1(Y_E\in I_{E,m})}.
\tag{13.5}
$$

点质量项（$Y_E=0$）与第三项（$Y_E\gt1$，即 $I_{E,M+1}=(1,\infty)$）保持不变。

**教学补充：区间删失改变了什么、没改变什么。** 改变的是第二项的「密度」：$f_E(y_E)$ 换成了区间概率 $F_E(b)-F_E(a)$，而且毒性的 $Y_E$ 协变量用上端点。没改变的是点质量项与未溶解项——它们本来就是概率，不是密度。这个替换也解释了为什么 Table 13.1 的效用必须按区间定义，而不是按精确时间定义。

---

## 13.3 判定标准与试验实施

### 13.3.1 Table 13.1：把时间与 SICH 放在同一把尺上

对 $Y_T=0$ 或 1 与 $Y_E$ 的十个计划时间格，原书提炼的数值效用如下（照录原书 Table 13.1）：

| 溶解血栓所需分钟数 | $0$ | 1–15 | 16–30 | 31–45 | 46–60 | 61–75 | 76–90 | 91–105 | 106–120 | $\gt120$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 无 SICH | 100 | 95 | 90 | 85 | 80 | 75 | 70 | 60 | 50 | 30 |
| 有 SICH | 7 | 6.5 | 6 | 5 | 4.5 | 4 | 2 | 1 | 0 | 0 |

**读法：**

- 无 SICH 时，溶解越快效用越高：0 分钟 100，120 分钟 50，未溶解 30。
- 一旦发生 SICH，效用骤降到 7 以下；时间再快也救不回来。这说明 SICH 是**主导性**不良结局，不是可以和时间线性交换的小扣分。
- 效用不是「概率」，是人为提炼的相对可取度（0–100 的刻度）。原书没有说明提炼对象与量纲，只给数值；因此不能把它当 QALY 或货币解释。
- 区间 $[0,15]$ 包含 $Y_E=0$ 吗？不包含：$Y_E=0$ 是单独的「推注瞬时溶解」格，效用 100；$[0,15]$ 是「0 分钟之后到 15 分钟」的连续溶解格，效用 95。实现时第一个格是点质量，其余是区间。

### 13.3.2 平均效用与后验均值目标

给定 $\theta$，接受方案 $(c,q)$ 的一位患者的平均效用是

$$
\bar U(c,q\mid\theta)
=\sum_{y_T=0}^1\int_{y_E=0}^{\infty}
U(y_E,y_T)f_{E,T}(y_E,y_T\mid c,q,\theta)\,dy_E.
$$

每个新队列的最优 $(c,q)$ 由最大化**后验均值效用**得到：

$$
(c,q)^{\mathrm{opt}}(\mathcal D_n)
=\arg\max_{c,q}\ E_\theta\{\bar U(c,q\mid\theta)\mid\mathcal D_n\}.
$$

由于 $Y_E$ 是序贯评估、只知区间，实用做法是先对

$$
\{I_{E,1},\ldots,I_{E,M},I_{E,M+1}\}\times\{0,1\}
$$

的 $2(M+1)$ 个 $Y$ 取值逐一提炼效用 $U(I_{E,m},y_T)$，其中 $I_{E,M+1}=(1,\infty)$ 表示到输注结束仍未溶解。目标函数变为

$$
u(c,q,\mathcal D_n)
=\sum_{y_T=0}^1\sum_{m=1}^{M+1}
U(I_{E,m},y_T)\,
E_\theta\{\pi_{E,T}(I_{E,m},y_T\mid c,q,\theta)\mid\mathcal D_n\}.
$$

**读法：** 外层是效用与后验区间概率的乘积和；每一个 $(c,q)$ 的后验均值效用都是「所有可能观测格」的加权平均。决策只看这个标量，不再分开看 $\pi_E$ 与 $\pi_T$——它们已经通过 $U$ 与联合模型合成。

### 13.3.3 可接受性规则 (13.6)–(13.7)

与所有 Ⅰ–Ⅱ 期设计一样，还要剔除毒性过大或疗效不可接受的 $(c,q)$。给定 $\mathcal D_n$，若满足下面任一条，则 $(c,q)$ 不可接受：

$$
\Pr\{\pi_T(1,c,q,\theta)\gt\pi_T^*\mid\mathcal D_n\}\gt p_T,
\tag{13.6}
$$

或

$$
\Pr\{F_E(1,c,q,\alpha)\lt\pi_E^*\mid\mathcal D_n\}\gt p_E,
\tag{13.7}
$$

其中 $\pi_T^*$ 是允许的最大毒性概率，$\pi_E^*$ 是在 $t^*$ 之前溶解血栓的最小允许概率。原书取 $\pi_T^*=.15$、$\pi_E^*=.50$、$p_E=p_T=.90$。

**逐条读法：**

- (13.6) 用 $\pi_T(1,c,q,\theta)$，即把 $Y_E$ 固定在上端点 1 的毒性概率；这是「输注满 120 分钟」的最坏情形，不是平均毒性。
- (13.7) 用 $F_E(1,c,q,\alpha)$，即 120 分钟内溶解的总概率；它把点质量与连续部分都算进去。
- 两个都是**后验概率**，不是点估计。$p_T=p_E=.90$ 表示「有九成后验把握认为越界才剔除」。
- 规则是「或」：任一越界就不可接受。

### 13.3.4 试验实施

- 最多治疗 $N=36$ 位患者，队列规模为 1。
- 方案网格：$q=.10,.20$ 与 $c=.20,.30,.40,.50$ 组合的 8 个点。
- 初始方案：$(c,q)=(.20,.10)$，即最低浓度、最低推注比例。
- 若任一时刻不存在可接受的 $(c,q)$，停止试验。
- 否则每个后续队列在**最佳可接受** $(c,q)$ 处治疗，但受「不跳级」约束：递增时不得跳过尚未尝试的浓度 $c$。
- 最终根据数据选 $(c,q)^{\mathrm{opt}}(\mathcal D_n)$。

**为什么不跳级只约束 c、不约束 q？** 因为原书假定 $\pi_T(Y_E,c,q,\beta)$ 随 $c$ 递增（尽管关于 $q$ 未必单调），跳过浓度会带来未观测的高浓度暴露风险；$q$ 方向没有同样的单调安全性保证，所以规则只写在 $c$ 上。

**教学补充。**「不跳级」是安全约束，不是统计最优性约束。它可能让设计在早期多花几个患者去试中间浓度，但避免直接把患者送到未验证的高浓度。第 9 讲的「阶段 I 区域」与这里的思路相同。

---

## 13.4 先验

### 13.4.1 Table 13.2：40 个先验均值

原书用伪抽样建立先验，第一步是对 $(c,q,s,Y_E)$ 的不同取值提炼概率的先验均值。Table 13.2 给出每个 $(c,q)$ 组合在标准化时间下的五个先验均值（照录原书 Table 13.2）：

| $q$ | 量 | $c=.20$ | $c=.30$ | $c=.40$ | $c=.50$ |
|---|---|---:|---:|---:|---:|
| .10 | $E\{p_0(c,q,\theta)\}$ | .10 | .15 | .15 | .25 |
| .10 | $E\{F_E(\tfrac12\mid c,q,\theta)\}$ | .25 | .30 | .45 | .50 |
| .10 | $E\{F_E(1\mid c,q,\theta)\}$ | .35 | .45 | .60 | .70 |
| .10 | $E\{\pi_T(0,c,q,\theta)\}$ | .02 | .03 | .03 | .03 |
| .10 | $E\{\pi_T(1,c,q,\theta)\}$ | .04 | .06 | .08 | .12 |
| .20 | $E\{p_0(c,q,\theta)\}$ | .15 | .20 | .25 | .30 |
| .20 | $E\{F_E(\tfrac12\mid c,q,\theta)\}$ | .40 | .45 | .50 | .60 |
| .20 | $E\{F_E(1\mid c,q,\theta)\}$ | .50 | .60 | .70 | .80 |
| .20 | $E\{\pi_T(0,c,q,\theta)\}$ | .02 | .03 | .03 | .03 |
| .20 | $E\{\pi_T(1,c,q,\theta)\}$ | .04 | .06 | .08 | .12 |

8 个 $(c,q)$ × 5 个量 = **40 个先验均值**，与正文一致。读表注意：

- $p_0$、$F_E(.5)$、$F_E(1)$ 在 $c$ 与 $q$ 方向都非降（R 第 2 节核对全部 TRUE）。
- 毒性先验均值只随 $c$ 增大，关于 $q$ 不变；这与「推注与持续输注对毒性都有贡献」并不矛盾——Table 13.2 是先验**均值**的提炼结果，不是模型结构的全部。
- $\pi_T(1)$ 总大于 $\pi_T(0)$：输注满 120 分钟比瞬时溶解更毒，符合条件模型的设定。

R 脚本第 2 节用 (13.1) 对 8 个 $p_0$ 先验均值做最小二乘拟合，得到 $\alpha_0=1.579$、$\alpha_1=.945$、$\alpha_2=.511$，RMSE 为 .0161；在 $(c,q)=(.30,.20)$ 处拟合值 .1994，与表中的 .20 几乎一致。这只是一个**教学核对**：原书并没有用这 8 个数直接拟合 $\alpha$，而是走下面的伪抽样。

### 13.4.2 伪抽样三步

原书的先验不是直接指定分布，而是用「伪抽样」把临床判断转成先验：

**第 1 步：提炼先验均值。** 对 $(c,q,s,Y_E)$ 的不同取值提炼 $p_0(c,q,\theta)$、$F_E(s,c,q,\alpha)$ 与 $\pi_T(y_E\mid c,q,\beta)$ 的先验均值。$s$ 取 $1/2$（输注 60 分钟）与 $1$（最长 120 分钟）；毒性概率分三种 $Y_E$：瞬时溶解（$y_E=0$）、120 分钟内溶解（$y_E=1$）、输注期间未溶解（$y_E\gt1$）。共 40 个先验均值（Table 13.2 只展示其中一部分，$Y_E=1$ 与 $Y_E=0$ 的毒性均值）。

**第 2 步：把均值当「真值」，模拟伪数据。** 将提炼出的均值视为真实的自然状态，模拟 1000 个伪样本，每个样本量 400，其中每个 $(c,q)$ 组合恰好 50 位患者。以关于 $\theta$ 的非信息伪先验为起点——每一分量的对数服从均值 0、标准差 20 的正态分布——用每个伪数据集算一个伪后验。1000 个伪后验均值的平均值即作为先验均值。取伪样本量 400 是为了「足够大」，使先验均值再增大伪样本量时不会实质变化。

**第 3 步：用 ESS 校准先验方差。** 对 $\pi_T(s,c,q,\theta)$ 与 $F_E(s,c,q,\theta)$ 在 $s=0$ 或 1 的每一取值，用 beta 矩匹配近似其先验 ESS。对 $\theta$ 的每一分量 $\theta_j$，设 $\operatorname{var}\{\log(\theta_j)\}=81$，得到的 ESS 介于 0.17 与 0.22，均值 0.19。

**为什么要绕这一圈？** 直接给 $\alpha,\beta$ 指定先验，很难把临床医生对「概率」的判断（Table 13.2）翻译成对「回归系数」的判断。伪抽样反过来做：先固定概率尺度上的均值，再通过模拟找到能产生这些均值的系数分布。ESS 校准则控制「先验相当于多少个患者」。

**教学补充：** $\operatorname{var}\{\log\theta_j\}=81$ 对应 $\log\theta_j$ 的标准差 9，这是很宽的分布；ESS 只有 0.19，说明先验信息量非常小。原书没有解释为什么选 81，只报告了结果 ESS。复现这一数字需要完整的伪抽样与矩匹配；本教程没有重跑，只转录。

### 13.4.3 MCMC 与收敛判据

- 用带 Gibbs 抽样的 MCMC 计算后验平均效用及可接受性标准中的后验概率。
- 参数样本 $\theta^{(1)},\ldots,\theta^{(N)}$ 由 Braun et al. (2007) 的两层算法生成（与后验被积函数成比例）。
- 蒙特卡洛标准误（MCSE）用批均值法，针对 $(c,q)$ 组合取最高与最低者时的 $F_E(1,c,q)$、$\pi_T(1,c,q)$ 与 $u(c,q)$ 计算。
- 当 MCSE 与这些量的后验标准差之比 $\lt3\%$ 时，认为 MCMC 收敛。

**读法：** 收敛判据不是看 trace plot，而是看「蒙特卡洛误差相对于后验变异是否可忽略」。3% 是原书设定的阈值；不同软件与实现会给出不同诊断，不能把 3% 当成普适标准。

---

## 13.5 模拟

### 13.5.1 情景怎样构造

每个模拟情景通过固定边际概率 $\pi_T(s,c,q)^{\mathrm{true}}$ 与 $F_E(s,c,q)^{\mathrm{true}}$ 在 $s=0$ 与 $s=1$ 处的取值来设定。用内插法得到 $[0,1]$ 上所有 $s$ 的固定真概率，从而允许这两个函数作为 $s$ 的函数呈现多种形状（递增、递减、非单调等）。细节见 Thall et al. (2011)。

每个情景下，设计的表现用三个量评估：

- 每个 $(c,q)$ 的**选中比例**（%Sel）；
- 每个 $(c,q)$ 的**接受治疗患者数**（%Pat 或平均例数 n）；
- 汇总指标 $R_{\mathrm{select}}$。

原书设计了六个情景：

| 情景 | 名称 | 特征 |
|---|---|---|
| 1 | Prior Means | 真值大致按 Table 13.2 的先验均值设定 |
| 2 | Safe, high c and q=.20 best | 高浓度、较高推注比例最优 |
| 3 | Safe, middle c and q=.10 best | 中间浓度、低推注比例最优 |
| 4 | Safe, low c and q=.10 best | 低浓度、低推注比例最优 |
| 5 | Unsafe | 所有 $(c,q)$ 都太毒，没有可接受方案 |
| 6 | Safe, but no (c,q) acceptable | 安全性尚可，但没有方案满足疗效下限 |

### 13.5.2 Table 13.3：六情景的完整结果

Table 13.3 每个情景有 8 个 $(c,q)$ 组合；每格给出真平均效用 $u^{\mathrm{true}}$、选中比例与接受治疗患者数。**粗体是最佳组合的 $u^{\mathrm{true}}$；带 `*` 的效用值在原书用灰底标示「不可接受组合」。**

**情景 1（Prior Means，%none = 6）**

| $q$ | 量 | $c=.20$ | $c=.30$ | $c=.40$ | $c=.50$ |
|---|---|---:|---:|---:|---:|
| .10 | $u^{\mathrm{true}}$ | 46.9* | 51.5* | 59.2 | 64.4 |
| .10 | %Sel (n) | 2% (3.2) | 2% (1.6) | 7% (3.4) | 29% (8.7) |
| .20 | $u^{\mathrm{true}}$ | 56.1 | 60.5 | 65.1 | **70.6** |
| .20 | %Sel (n) | 2% (0.8) | 2% (0.8) | 11% (4.5) | 38% (11.5) |

**情景 2（Safe, high c and q=.20 best，%none = 2）**

| $q$ | 量 | $c=.20$ | $c=.30$ | $c=.40$ | $c=.50$ |
|---|---|---:|---:|---:|---:|
| .10 | $u^{\mathrm{true}}$ | 49.0* | 54.9 | 62.4 | 71.5 |
| .10 | %Sel (n) | 1% (2.6) | 1% (1.2) | 4% (2.3) | 17% (5.9) |
| .20 | $u^{\mathrm{true}}$ | 52.6* | 58.4* | 65.9 | **73.8** |
| .20 | %Sel (n) | 1% (0.5) | 1% (0.6) | 13% (5.3) | 60% (16.9) |

**情景 3（Safe, middle c and q=.10 best，%none = 9）**

| $q$ | 量 | $c=.20$ | $c=.30$ | $c=.40$ | $c=.50$ |
|---|---|---:|---:|---:|---:|
| .10 | $u^{\mathrm{true}}$ | 57.3* | 68.9 | **70.1** | 64.0* |
| .10 | %Sel (n) | 3% (2.4) | 8% (3.6) | 33% (9.0) | 33% (9.3) |
| .20 | $u^{\mathrm{true}}$ | 57.1* | 68.6 | 69.7 | 63.5* |
| .20 | %Sel (n) | 2% (0.5) | 2% (0.9) | 7% (5.4) | 3% (2.8) |

**情景 4（Safe, low c and q=.10 best，%none = 12）**

| $q$ | 量 | $c=.20$ | $c=.30$ | $c=.40$ | $c=.50$ |
|---|---|---:|---:|---:|---:|
| .10 | $u^{\mathrm{true}}$ | **61.1** | 58.7 | 51.6* | 48.0* |
| .10 | %Sel (n) | 43% (14.4) | 7% (3.3) | 6% (3.4) | 5% (2.8) |
| .20 | $u^{\mathrm{true}}$ | 58.2 | 53.9 | 49.5* | 45.0* |
| .20 | %Sel (n) | 22% (5.0) | 3% (1.5) | 2% (2.2) | 1% (0.9) |

**情景 5（Unsafe，%none = 91）**

| $q$ | 量 | $c=.20$ | $c=.30$ | $c=.40$ | $c=.50$ |
|---|---|---:|---:|---:|---:|
| .10 | $u^{\mathrm{true}}$ | 44.8* | 45.2* | 45.2* | 45.0* |
| .10 | %Sel (n) | 4% (6.5) | 1% (1.5) | 1% (2.0) | 1% (2.2) |
| .20 | $u^{\mathrm{true}}$ | 45.2* | 45.2* | 45.0* | 44.3* |
| .20 | %Sel (n) | 1% (0.9) | 0% (0.4) | 0% (0.8) | 0% (0.6) |

**情景 6（Safe, but no (c,q) acceptable，%none = 83）**

| $q$ | 量 | $c=.20$ | $c=.30$ | $c=.40$ | $c=.50$ |
|---|---|---:|---:|---:|---:|
| .10 | $u^{\mathrm{true}}$ | 38.2* | 40.0* | 41.9* | 43.3* |
| .10 | %Sel (n) | 0% (2.8) | 0% (1.1) | 1% (1.6) | 7% (5.2) |
| .20 | $u^{\mathrm{true}}$ | 39.3* | 40.4* | 43.1* | 44.4* |
| .20 | %Sel (n) | 0% (0.4) | 0% (0.4) | 1% (1.4) | 7% (4.3) |

**三条读法：**

1. **情景 1–4：设计选得中。** 四个情景的最佳组合都可接受，选中比例最高的是情景 2 的 $(.50,.20)$：60% 选中、16.9 例（47% 的患者）。情景 1 的高剂量组合 $(.50,.20)$ 选中 38%、11.5 例；情景 3 的 $(.40,.10)$ 选中 33%、9.0 例；情景 4 的 $(.20,.10)$ 选中 43%、14.4 例。样本量向更可取的组合倾斜，不是均匀分配。
2. **情景 3 的分裂。** $(.40,.10)$ 与 $(.50,.10)$ 的选中比例都是 33%，但后者的真实效用 64.0 已低于前者 70.1，并且被标为不可接受。33% 的选中比例说明设计仍有相当概率选到高浓度；这是「中间浓度最优」情景的难点，也是 Figure 13.3 里情景 3 最难的原因。
3. **情景 5–6：不选也是正确决策。** 情景 5 有 91% 的概率提前停止、不选任何组合；情景 6 为 83%。此时 $R_{\mathrm{select}}$ 不适用，因为最佳决策就是停止。表里的 %Sel 只是少数未停止试验中的错误选择。

**算术核对（R 第 5 节）：** 每情景 %Sel 合计加 %none 为 99–101（四舍五入）；患者数合计 14.9–35.3，均不超过 $N=36$。S1–S4 的「最佳可接受效用」等于「全局最佳效用」，S5–S6 没有可接受组合。$R_{\mathrm{select}}$ 在本章没有定义（问题 137），R 脚本不计算它。

### 13.5.3 交互演示：教程图 13-B　情景 1 的效用从哪来

原书 Figure 13.2 用 8 个面板展示情景 1 的每个 $(c,q)$：毒性与疗效概率、效用、选中比例、受治患者比例；教程把八个小面板合并为一张分组柱图。原图的数对标签写成 $(c,q)=(.1,.2)$，但设计网格的 $c$ 只有 .20–.50，实际顺序是 $(q,c)$（问题 129）。下面按 $(q,c)$ 纠正标签，数值全部来自 Figure 13.2 的目测读数；它们与 Table 13.3 的 $u^{\rm true}$ 一致。

```html
<div class="viz" data-viz id="viz-13-pairs">
  <div class="viz-head">
    <p class="viz-title">教程图 13-B（重画 Figure 13.2）　情景 1：效用、毒性、疗效与选择</p>
    <p class="viz-sub">八个组合各五根柱，依次是真实毒性概率、真实 120 分钟溶解概率、真实平均效用、选中比例、接受治疗患者比例。点按钮选中一个组合看读数。数值目测自 Figure 13.2，不是原书表格。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:100%">
        <label>选择组合 $(q,c)$</label>
        <div style="display:flex;gap:5px;margin-top:5px;flex-wrap:wrap" id="pairs-13-btns"></div>
      </div>
    </div>
    <div id="fig-13-pairs" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-13-pairs"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>毒性 %</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>疗效 %</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>效用</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>选中 %</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>受治患者 %</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var Chart = window.Phase12 && window.Phase12.Chart;
    var host = document.getElementById("fig-13-pairs");
    if (!host || !Chart) return;
    var DATA = [
      { q: .10, c: .20, tox: 4,  eff: 35, util: 46.9, sel: 2,  pat: 9 },
      { q: .10, c: .30, tox: 6,  eff: 45, util: 51.5, sel: 2,  pat: 4 },
      { q: .10, c: .40, tox: 8,  eff: 60, util: 59.2, sel: 7,  pat: 9 },
      { q: .10, c: .50, tox: 12, eff: 70, util: 64.4, sel: 29, pat: 24 },
      { q: .20, c: .20, tox: 4,  eff: 50, util: 56.1, sel: 2,  pat: 2 },
      { q: .20, c: .30, tox: 6,  eff: 60, util: 60.5, sel: 2,  pat: 2 },
      { q: .20, c: .40, tox: 8,  eff: 70, util: 65.1, sel: 11, pat: 13 },
      { q: .20, c: .50, tox: 12, eff: 80, util: 70.6, sel: 38, pat: 32 }
    ];
    var COLS = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)", "var(--series-5)"];
    var out = document.getElementById("ro-13-pairs");
    var btns = document.getElementById("pairs-13-btns");
    var selected = 7;
    function label(d) { return "(" + d.q.toFixed(1) + "," + d.c.toFixed(2) + ")"; }
    function draw() {
      var chart = new Chart(host, {
        height: 360, xDomain: [0.5, 8.5], yDomain: [0, 100],
        xTickValues: [1, 2, 3, 4, 5, 6, 7, 8], yTicks: 5,
        xFormat: function (v) { return label(DATA[v - 1]); },
        xLabel: "组合 (q,c)", yLabel: "概率 / 效用 / 比例（%）",
        yFormat: function (v) { return v.toFixed(0); },
        margin: { top: 24, right: 18, bottom: 58, left: 54 }
      }).setScales([0.5, 8.5], [0, 100]).axes();
      chart.rect(selected + 1 - .44, 0, .88, 100, {
        color: "var(--series-1)", opacity: .07, stroke: "var(--ink)", strokeWidth: 1.5, radius: 2
      });
      DATA.forEach(function (d, i) {
        var vals = [d.tox, d.eff, d.util, d.sel, d.pat];
        var offs = [-.32, -.16, 0, .16, .32];
        var dec = [0, 0, 1, 0, 0];
        vals.forEach(function (v, k) {
          chart.rect(i + 1 + offs[k] - .065, 0, .13, v, { color: COLS[k], opacity: .84 });
          var label = dec[k] ? v.toFixed(1) : String(v);
          chart.text(chart.x(i + 1 + offs[k]), chart.y(v) + (k === 2 ? -6 : -6),
            label, { anchor: "middle", size: 7.5, color: k === 2 ? "var(--series-3)" : "var(--ink)" });
        });
      });
      var d = DATA[selected];
      out.innerHTML = "<strong>$(q,c)=(" + d.q.toFixed(1) + "," + d.c.toFixed(2) + ")$：</strong>真实毒性 " +
        d.tox + "%，真实 120 分钟内溶解 " + d.eff + "%，真实平均效用 " + d.util.toFixed(1) +
        "；模拟中选中 " + d.sel + "%、接受治疗 " + d.pat + "% 的患者。<br><span class='muted'>效用由 $U(y_E,y_T)$ 与完整的 $(Y_E,Y_T)$ 分布决定，不是 Tox 与 Eff 的简单函数；图只展示两个边际。数值目测自 Figure 13.2，与 Table 13.3 的 $u^{\\rm true}$ 一致；原图把数对写成 $(c,q)$，实际顺序是 $(q,c)$（问题 129）。</span>";
    }
    DATA.forEach(function (d, i) {
      var b = document.createElement("button");
      b.className = "btn" + (i === selected ? " on" : "");
      b.setAttribute("data-pair", i);
      b.textContent = label(d);
      b.addEventListener("click", function () {
        selected = i;
        Array.prototype.forEach.call(btns.querySelectorAll(".btn"), function (x) {
          x.classList.toggle("on", +x.getAttribute("data-pair") === i);
        });
        draw();
      });
      btns.appendChild(b);
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点：** 效用随疗效上升、随毒性上升而下降，但不是 $\text{Eff}-\text{Tox}$ 的简单差。比如 $(.50,.10)$ 与 $(.50,.20)$ 的毒性都是 12%，疗效从 70% 升到 80%，效用从 64.4 升到 70.6；$(.50,.20)$ 与 $(.20,.20)$ 的疗效差 30 个百分点，效用差 14.5。效用的数值来自完整的时间分布与 SICH 惩罚，不只看两个端点概率。

### 13.5.4 Figure 13.3：Rselect 对样本量的敏感性

Figure 13.3 展示存在可接受方案的情景 1–4 中，$R_{\mathrm{select}}$ 随最大样本量 $N$ 的变化。$N$ 取 24、36、60、240。原图没有数值表，柱高只能目测（问题 138）：

| 情景 | $N=24$ | $N=36$ | $N=60$ | $N=240$ |
|---|---:|---:|---:|---:|
| 1 | 78 | 80 | 88 | 98 |
| 2 | 88 | 90 | 91 | 98 |
| 3 | 75 | 75 | 76 | 82 |
| 4 | 78 | 82 | 87 | 91 |

原书结论：$R_{\mathrm{select}}$ 随 $N$ 增大；四种情景中情景 2 最容易、情景 3 最难。R 第 7 节按目测值核对：四行都随 $N$ 非降；$N=36$ 时排序为 S2 > S4 > S1 > S3，与「S2 最容易、S3 最难」一致。**数值只是目测近似，不能当精确结果。**

### 13.5.5 交互演示：教程图 13-C　Rselect 与样本量

```html
<div class="viz" data-viz id="viz-13-n">
  <div class="viz-head">
    <p class="viz-title">教程图 13-C（重画 Figure 13.3）　Rselect 随 N 的变化</p>
    <p class="viz-sub">四个情景 × 四个最大样本量。柱高按原书 Figure 13.3 目测读取（±1–2 个百分点），原书没有数值表。选一个 N，看该列在各情景中的高低。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:300px">
        <label>最大样本量 N</label>
        <div style="display:flex;gap:6px;margin-top:5px" id="n-13-btns">
          <button class="btn" data-n="0">24</button>
          <button class="btn on" data-n="1">36</button>
          <button class="btn" data-n="2">60</button>
          <button class="btn" data-n="3">240</button>
        </div>
      </div>
    </div>
    <div id="fig-13-n" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-13-n"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.32"></span>N=24</span>
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.55"></span>N=36</span>
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.78"></span>N=60</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>N=240</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var Chart = window.Phase12 && window.Phase12.Chart;
    var host = document.getElementById("fig-13-n");
    if (!host || !Chart) return;
    var RS = [[78, 80, 88, 98], [88, 90, 91, 98], [75, 75, 76, 82], [78, 82, 87, 91]];
    var NS = [24, 36, 60, 240];
    var OPS = [.32, .55, .78, 1];
    var out = document.getElementById("ro-13-n");
    var sel = 1;
    function draw() {
      var chart = new Chart(host, {
        height: 340, xDomain: [0.5, 4.5], yDomain: [0, 100],
        xTickValues: [1, 2, 3, 4], yTicks: 5,
        xFormat: function (v) { return "情景 " + v; },
        yLabel: "R_select", xLabel: "情景",
        yFormat: function (v) { return v.toFixed(0); },
        margin: { top: 24, right: 24, bottom: 44, left: 62 }
      }).setScales([0.5, 4.5], [0, 100]).axes();
      for (var s = 0; s < 4; s++) {
        for (var k = 0; k < 4; k++) {
          var x0 = s + 1, off = -.36 + k * .24;
          chart.rect(x0 + off, 0, .20, RS[s][k], { color: "var(--series-1)", opacity: OPS[k] });
          if (k === sel) chart.rect(x0 + off, 0, .20, RS[s][k], { color: "transparent", opacity: 1, stroke: "var(--ink)", strokeWidth: 2 });
          chart.text(chart.x(x0 + off + .10), chart.y(RS[s][k]) - 5, String(RS[s][k]),
            { anchor: "middle", size: 8.5, color: k === sel ? "var(--ink)" : "var(--ink-2)" });
        }
      }
      var col = RS.map(function (r) { return r[sel]; });
      var ord = col.slice().sort(function (a, b) { return b - a; });
      out.innerHTML = "<strong>N=" + NS[sel] + "：</strong>四情景 R_select 为 " +
        col.join(" / ") + "；最高 " + ord[0] + "（情景 " + (col.indexOf(ord[0]) + 1) + "），最低 " +
        ord[3] + "（情景 " + (col.indexOf(ord[3]) + 1) + "）。<br><span class='muted'>柱高目测自 Figure 13.3（±1–2 个百分点）；原书只报告「随 N 增大」与「情景 2 最容易、情景 3 最难」的定性结论。本图不是模拟输出。</span>";
    }
    var nb = document.querySelectorAll("#n-13-btns [data-n]");
    Array.prototype.forEach.call(nb, function (b) {
      b.addEventListener("click", function () {
        sel = +b.getAttribute("data-n");
        Array.prototype.forEach.call(nb, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**为什么情景 2 容易、情景 3 难？** 情景 2 的最优 $(.50,.20)$ 在效用上明显领先（73.8 对次优 65.9），且毒性仍可接受，数据一多就能把它与低效方案分开；情景 3 的最优 $(.40,.10)$ 与 $(.50,.10)$ 只差 4 个效用点，后者虽不可接受却因毒性边界模糊而常被选中，所以需要更大 $N$ 才能稳定。这个解释是教学补充，原书只报告现象，没有逐情景分析原因。

### 13.5.6 稳健性与简约模型比较

原书在 Thall et al. (2011) 的附加模拟中还评估了：

- **队列规模**取 1、2、3；
- 先验的尺度参数 $\sigma$ 从 7 变到 20；
- 用来构造真值的内插方法。

结论是：在 $N=36$ 下，(1) $R_{\mathrm{select}}$ 与提前停止概率对队列规模或 $\sigma$ 没有一般模式；(2) 设计对内插方法稳健。这不是「所有设定都一样」，而是「没有看到系统性恶化」。

**简约模型。** 一个自然的问题是：13.2 的复杂模型能否换成更简约的模型？原书试了一个 **Weibull 型**替代：

$$
\lambda(y,c,q,\alpha)=\{\alpha_3cq+\alpha_4c(1-q)\}\psi y^{\psi-1},
$$

并通过固定 $\alpha_1=\alpha_2\equiv\beta_1\equiv1$、$\beta_0\equiv\beta_4=0$ 来简化混合分布。由此

$$
\pi_T(y_E,c,q,\beta)=1-e^{-\beta_2cq-\beta_3c(1-q)(y_E\wedge1)},
$$

以及

$$
p_0=1-e^{\alpha_0cq}.
$$

原书写成 $1-e^{\alpha_0cq}$，按 (13.1) 的符号应为 $1-e^{-\alpha_0cq}$（问题 132）。该模型有 6 个参数 $(\alpha_0,\alpha_4,\alpha_3,\psi,\beta_2,\beta_3)$，而原模型有 11 个。

**结果：** 简约模型在情景 1 与 2 中正确选中最佳组合的比例很高（96% 与 99%），但对不可接受组合的选中比例也很高；于是情景 3 与 4 表现很差，情景 5 的提前停止比例从 91% 降到 69%，情景 6 从 83% 降到 70%。原书的结论是：**更简约的代价是可靠性与安全性的重大损失**。

**教学补充。** 这不是说「参数越多越好」。复杂模型的优势在于它能同时表达「推注瞬时溶解」「连续输注形状」「未溶解的额外毒性」三种机制；简约模型把这些机制压成几个乘积项，在简单情景里够用，在边界情景里就会把不可接受方案误判为可接受。模型选择的判据应是**设计运行特性**，不是参数个数本身。

---

## 13.6 案例：一位患者的区间删失似然怎样算

这一节用 R 脚本第 4 节的**教学参数**走一遍，参数不是原书设定。设一位患者：

- 方案 $(c,q)=(.30,.20)$；
- 第 45 分钟未溶、第 60 分钟已溶，所以 $Y_E\in(45,60]$，标准化后 $I_E=(.375,.5]$；
- 毒性 $Y_T=0$（无 SICH）。

教学参数：$\alpha=(.05,2.0,1.2)$（依次为 $\alpha_3,\alpha_4,\alpha_5$）、$\alpha_1=1.2$、$\alpha_2=.8$；$\beta_0=.05$、$\beta_1=1$、$\beta_2=.60$、$\beta_3=.40$、$\beta_4=1$。$p_0$ 用第 2 节拟合值在 $(.30,.20)$ 处的 .1994。

### 13.6.1 第一步：两个端点的分布函数

由 (13.3) 与累积风险闭式，R 算出

$$
F_E(.375)=.524053,\qquad F_E(.5)=.601062.
$$

区间概率是

$$
F_E(.5)-F_E(.375)=.077008.
$$

### 13.6.2 第二步：上端点的毒性概率

$$
\eta_T=.05+.60\times.30\times.20+.40\times.30\times.80\times.5
=.05+.036+.048=.182,
$$

所以

$$
\pi_T(.5,.30,.20,\beta)=1-e^{-.182}=.12541.
$$

### 13.6.3 第三步：两种毒性的区间贡献

$$
\pi_{E,T}(I_E,0)=.077008\times(1-.12541)=.067351,
$$

$$
\pi_{E,T}(I_E,1)=.077008\times.12541=.009658.
$$

两者的比是

$$
\frac{\pi_{E,T}(I_E,1)}{\pi_{E,T}(I_E,0)}
=\frac{.12541}{1-.12541}=.143393.
$$

也就是说，在同样观测到「45–60 分钟溶解」的条件下，发生 SICH 的似然只有不发生 SICH 的 14.3%。

### 13.6.4 和「用密度近似」比一比

如果错误地把 $Y_E$ 当成精确观测在 $s=.5$，会写成

$$
f_E(.5)=.563501,
$$

再乘毒性项。区间概率 .077 与密度 .5635 相差 7 倍多；但密度要乘区间宽度 .125，得到 .0704，才与区间概率 .077 接近。这说明：

- **区间概率不是密度**；直接把 $f_E$ 用在区间数据上会系统性改变尺度。
- 区间越窄，$F(b)-F(a)$ 越接近 $f(a)(b-a)$；15 分钟区间不算特别窄，所以差异仍有约 9%。
- 毒性项用的是上端点 $s=.5$，不是区间中点 .4375；这是原书约定。

**读法。** 这个案例只算**一位患者、一个区间**的似然贡献，没有乘其他患者，也没有做后验。它的作用是把手算链条走通：区间概率 → 上端点毒性 → 两个 $y_T$ 的贡献。实际设计要对 36 位患者、8 个方案、11 个参数做 MCMC，计算量远大于此。

---

## 13.7 R 复算

`code/chapter-13.R`（base R，R 4.6.0）做七件事：

1. 转录 Table 13.1，检查效用关于时间非增、无 SICH 恒高于 SICH；
2. 转录 Table 13.2，检查单调性，并用 (13.1) 对 8 个 $p_0$ 先验均值做最小二乘拟合；
3. 算累积剂量 $d(s,c,q)$ 与有效剂量，核对 (13.3) 的 $\Lambda$ 闭式与数值积分；
4. 算 13.6 节那位患者的区间删失似然贡献；
5. 转录 Table 13.3，核对 %Sel + %none、患者数合计、最佳组合与不可接受格；
6. 核对简约模型的参数个数与两条公式（含 $p_0$ 的符号问题）；
7. 转录 Figure 13.3 的目测 $R_{\mathrm{select}}$，核对随 $N$ 非降与情景排序。

脚本**没有**做：MCMC、后验平均效用、自适应试验模拟、先验伪抽样与 ESS 重算。Table 13.1–13.3 与 Figure 13.3 的数值是转录或目测；模型计算用的是教学参数，不是原书未报告的真值。

实际输出（原样贴入）：

```
R version: R version 4.6.0 (2026-04-24) 

== 1. Table 13.1 utilities ==
 minutes U_noSICH U_SICH diff
       0      100    7.0 93.0
    1-15       95    6.5 88.5
   16-30       90    6.0 84.0
   31-45       85    5.0 80.0
   46-60       80    4.5 75.5
   61-75       75    4.0 71.0
   76-90       70    2.0 68.0
  91-105       60    1.0 59.0
 106-120       50    0.0 50.0
    >120       30    0.0 30.0
No-SICH non-increasing: TRUE; SICH non-increasing: TRUE; every no-SICH > SICH: TRUE
Intervals: [0,15], (15,30], ..., (105,120], (120,Inf); 10 utility cells.
Midpoints (minutes): 0, 7.5, 22.5, 37.5, 52.5, 67.5, 82.5, 97.5, 112.5, NA 

== 2. Table 13.2 prior mean probabilities ==
   c   q   p0 FE_half FE_1 piT_0 piT_1
 0.2 0.1 0.10    0.25 0.35  0.02  0.04
 0.3 0.1 0.15    0.30 0.45  0.03  0.06
 0.4 0.1 0.15    0.45 0.60  0.03  0.08
 0.5 0.1 0.25    0.50 0.70  0.03  0.12
 0.2 0.2 0.15    0.40 0.50  0.02  0.04
 0.3 0.2 0.20    0.45 0.60  0.03  0.06
 0.4 0.2 0.25    0.50 0.70  0.03  0.08
 0.5 0.2 0.30    0.60 0.80  0.03  0.12
Monotone in c (q=.10): p0 TRUE, F_E(.5) TRUE, F_E(1) TRUE, piT(1) TRUE
Monotone in c (q=.20): p0 TRUE, F_E(.5) TRUE, F_E(1) TRUE, piT(1) TRUE
p0 and F_E increase in q at every c: TRUE

p0 fit by least squares: alpha0=1.579, alpha1=0.945, alpha2=0.511, RMSE=0.0161
observed: 0.10 0.15 0.15 0.25 0.15 0.20 0.25 0.30 
fitted  : 0.10 0.14 0.19 0.22 0.14 0.20 0.25 0.30 

== 3. Dose and hazard at teaching parameters ==
    s d_plain
 0.00    0.06
 0.25    0.12
 0.50    0.18
 0.75    0.24
 1.00    0.30
effective d with alpha1=1.2, alpha2=0.8: 0.0651 0.1078 0.1504 0.1931 0.2358 
    s lambda Lambda_closed
 0.00 1.3422       0.00000
 0.25 1.4007       0.34427
 0.50 1.4125       0.69656
 0.75 1.4016       1.04866
 1.00 1.3784       1.39635
closed vs numerical Lambda, max abs diff: 8.881784e-16 
p0(c=.3, q=.2) with fitted parameters: 0.1994 

q=0 check: Lambda(1,.3,0) closed = 1.332907 ; numerical = 1.332907 

== 4. One patient with YE in (45,60] minutes ==
F_E(s_a)=0.524053, F_E(s_b)=0.601062, interval prob=0.077008
piT at s_b, YE=.5: 0.12541 
yT=0 contribution: 0.067351 ; yT=1 contribution: 0.009658 ; ratio (1 vs 0): 0.143393 
point-mass at 0 (p0) and continuous density at s=.5, if YE were exact:
  p0= 0.199398 ; f_E(.5)= 0.563501 

== 5. Table 13.3 simulation results ==
scenario  %Sel sum + %none  patient sum  best u  best pair (q,c)  acceptable?
S1         93 +  6 =  99       34.5       70.6   (0.2,0.50)     has acceptable pair
S2         98 +  2 = 100       35.3       73.8   (0.2,0.50)     has acceptable pair
S3         91 +  9 = 100       33.9       70.1   (0.1,0.40)     has acceptable pair
S4         89 + 12 = 101       33.5       61.1   (0.1,0.20)     has acceptable pair
S5          8 + 91 =  99       14.9       45.2   (0.1,0.30)     none acceptable
S6         16 + 83 =  99       17.2       44.4   (0.2,0.50)     none acceptable
%Sel+%none range: 99 101 ; patient sums range: 14.9 35.3 (N=36)
best acceptable u vs best overall u:
  S1: max overall 70.6; max acceptable 70.6
  S2: max overall 73.8; max acceptable 73.8
  S3: max overall 70.1; max acceptable 70.1
  S4: max overall 61.1; max acceptable 61.1
  S5: max overall 45.2; max acceptable NA
  S6: max overall 44.4; max acceptable NA
R_select is not defined in the chapter, so it is not computed here.

== 6. Reduced model check ==
Full model dim(theta)=11; reduced model has 6 parameters:
  (alpha0, alpha4, alpha3, psi, beta2, beta3)
p0 reduced with alpha0=5, c=.3, q=.2: 0.2592  (book prints 1 - exp(alpha0*c*q); the minus sign is treated as a typo)
piT reduced with beta2=.6, beta3=.4, c=.3, q=.2, YE=.5: 0.0806 
lambda reduced with alpha3=1, alpha4=2, psi=1.5, c=.3, q=.2, y=.5: 0.5728 
Reported comparison: best-pair selection 96% (S1), 99% (S2);
early stopping 69% (S5) and 70% (S6), versus 91% and 83% for the full model.

== 7. Figure 13.3 approximate Rselect ==
   N24 N36 N60 N240
S1  78  80  88   98
S2  88  90  91   98
S3  75  75  76   82
S4  78  82  87   91
increasing in N: TRUE TRUE TRUE TRUE 
at N=36 order (high to low): S2 > S4 > S1 > S3 
Book says Scenario 2 easiest and Scenario 3 hardest.

NOTE: No MCMC, no adaptive trial simulation, no posterior mean utility.
Table 13.1--13.3 and Figure 13.3 values are transcribed/read visually;
model calculations above use teaching parameters, not the book's values.
```

**输出读法：**

- 第 1 节：Table 13.1 的 10 个效用格，两个单调性都为 TRUE，且每个无 SICH 效用都高于有 SICH。
- 第 2 节：Table 13.2 的 8 行 × 5 个量；p0 与 F_E 在 c、q 方向都非降；(13.1) 拟合的 RMSE 为 .0161，在 $(.30,.20)$ 处拟合 .1994 对表中 .20。
- 第 3 节：$d$ 从 .06 线性升到 .30；有效剂量从 .0651 升到 .2358；$\Lambda$ 闭式与数值积分差 $8.9\times10^{-16}$；$q=0$ 的闭式也一致。
- 第 4 节：区间概率 .077008，毒性 .12541，两个贡献 .067351 与 .009658。
- 第 5 节：六情景 %Sel+ %none 为 99–101，患者和 14.9–35.3；S1–S4 最佳可接受效用等于全局最佳；S5–S6 无可接受组合。
- 第 6 节：简约模型 6 个参数；$p_0$ 的例子 .2592（若按原书漏掉负号会得到负概率，见问题 132）。
- 第 7 节：四行 $R_{\mathrm{select}}$ 随 $N$ 非降；$N=36$ 排序 S2 > S4 > S1 > S3。

---

## 13.8 小结

本章的主线可以压缩成五步：

1. **两个设计变量** $c$（浓度、最大总剂量）与 $q$（推注比例）。网格 8 个点。
2. **疗效模型**：点质量（推注瞬时溶解）+ 连续风险（log-logistic 型），由 (13.1)–(13.3) 与累积风险闭式给出；实际观测是 15 分钟区间删失。
3. **毒性模型**：条件于 $Y_E$ 的指数形式 (13.4)，推注、持续输注、未溶解各有系数；$q=0$ 时降维到 9 个参数。
4. **决策**：Table 13.1 的效用把时间与 SICH 合成 0–100 的分数；最大化后验均值效用，用 (13.6)–(13.7) 剔除太毒或太无效的方案，不跳级约束保护高浓度。
5. **评估**：六情景 + Table 13.3 + Figure 13.2/13.3；S5/S6 说明「停止不选」也是正确决策；简约模型比较说明复杂模型的价值在可靠性与安全性。

与第 5 讲的迟发结局、第 11 讲的事件时间设计相比，本章有三个新东西：**点质量**（0 处的瞬时溶解）、**区间删失**（15 分钟评估）、**条件毒性**（$Y_T\mid Y_E$）。三者都是因为「给药方式与观测方式」才进入模型，不是纯统计装饰。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 13.1　为什么 p0 在 q=0 和 c=0 时为 0</div>
<p>用 (13.1) 验证文章中的两条断言：$p_0(c,0,\alpha)=0$、$p_0(0,q,\alpha)=0$。再用文字解释：这两条对应什么临床事实？</p>
<details><summary>展开答案</summary>
<div><p>代入 (13.1)：$p_0(c,0)=1-\exp(-\alpha_0c^{\alpha_1}0^{\alpha_2})=1-e^0=0$；$p_0(0,q)=1-\exp(-\alpha_0 0^{\alpha_1}q^{\alpha_2})=0$。第一条：不给推注，血栓不可能在 $s=0$ 处被瞬时溶解。第二条：不给药，就谈不上药物溶解血栓。注意 $\alpha_1,\alpha_2>0$ 是取 0 次幂有意义的前提。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.2　累积剂量 d(s,c,q) 的两个端点</div>
<p>设 $c=.40$、$q=.10$。求 $d(0,c,q)$、$d(.5,c,q)$、$d(1,c,q)$，并说明它们各自对应「推注量」「输注 60 分钟时的总量」「输注结束时的总量」的哪个。</p>
<details><summary>展开答案</summary>
<div><p>$d(0)=c q=.04$（推注量）；$d(.5)=c[q+(1-q).5]=.40[.10+.45]=.22$（60 分钟时的总给药量）；$d(1)=c=.40$（最大总剂量）。斜率是 $c(1-q)=.36$，即每分钟（标准化）给药 $0.36$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.3　区间概率与密度</div>
<p>若 $F_E(.375)=.524$、$F_E(.5)=.601$，区间 $(.375,.5]$ 的概率是多少？若把区间中点处的密度近似为 $f_E(.4375)=.60$，用「密度 × 区间宽度」算出的近似概率是多少？两者差多少？</p>
<details><summary>展开答案</summary>
<div><p>区间概率 $=.601-.524=.077$。近似 $=.60\times.125=.075$。差 .002（约 2.6%）。区间越宽、密度变化越大，近似误差越大；本例 15 分钟不算宽，误差较小，但换成 $(0,.125]$ 这种密度陡变的区间，误差会明显增大。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.4　毒性的上端点约定</div>
<p>为什么区间删失似然的毒性概率用 $y_E^b$（上端点），而不用区间中点或下端点？如果一位患者在 $(45,60]$ 内溶解，他的实际给药量接近 $d(.375)$ 还是 $d(.5)$？</p>
<details><summary>展开答案</summary>
<div><p>用上端点是因为：只有上端点（第 60 分钟）的评估确认了血栓已溶解，输注在此之前不会停；按计划，输注在 $y_E^b$ 停止（原书 13.2.8 的约定）。因此实际给药量最多到 $d(.5)$，毒性模型取 $y_E^b$ 是偏保守的上界。若用中点会低估给药量；用下端点更会低估。真实给药量介于 $d(.375)$ 与 $d(.5)$ 之间，但模型取上端点作为已知的停输时刻。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.5　q=0 时参数为什么降维</div>
<p>说明 $q=0$ 时 $\alpha_2$ 与 $\beta_2$ 为什么从模型中删去，此时 $\dim(\theta)$ 是多少。若 $\alpha_1$ 也被固定为 1，会再减少几个参数？</p>
<details><summary>展开答案</summary>
<div><p>$q=0$ 时 $q^{\alpha_2}=0$，有效剂量只剩 $c^{\alpha_1}s$，$\alpha_2$ 不再出现在任何函数中，所以删去；推注量为 0，$\beta_2c^{\beta_1}q$ 项恒为 0，$\beta_2$ 也删去。$\dim(\alpha)$ 从 6 减到 5，$\dim(\beta)$ 从 5 减到 4，共 9。固定 $\alpha_1=1$ 只去掉一个参数（$\alpha_1$），变成 8；这与简约模型还不同，简约模型同时固定了 $\alpha_2=\beta_1=1$、$\beta_0=\beta_4=0$，并换用 Weibull 风险。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.6　Table 13.1 的效用解读</div>
<p>一位患者在 30 分钟内溶解且无 SICH，效用约多少？若同一时间但发生 SICH，效用约多少？两个数说明效用的什么性质？</p>
<details><summary>展开答案</summary>
<div><p>30 分钟内无 SICH：16–30 分钟格为 90（若 0 分钟瞬时溶解为 100）。同时间有 SICH：6。两者差 84，说明 SICH 是主导性不良结局，时间再快也无法弥补。效用刻度是提炼值，不是概率或 QALY。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.7　情景 5 的「停止」为什么是正确决策</div>
<p>情景 5 的 %none 是 91%，而 %Sel 合计只有 8%。为什么原书说此时 $R_{\mathrm{select}}$ 不适用？如果强行计算「选中最佳组合的比例」，会得出什么误导性结论？</p>
<details><summary>展开答案</summary>
<div><p>情景 5 的「真值」是没有任何 $(c,q)$ 可接受（全被标灰），最佳决策就是停止、不选任何组合。$R_{\mathrm{select}}$ 度量的是「选中真实最优组合的比例」，但这里不存在可接受的最优组合，指标没有定义对象。若强行计算，91% 的正确停止会被记成「未选中」，反而显得设计很差，与事实相反。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.8　情景 3 的分裂</div>
<p>情景 3 中 $(.40,.10)$ 与 $(.50,.10)$ 的选中比例都是 33%，但真实效用分别是 70.1 与 64.0，后者还不可接受。这个现象说明 Table 13.3 的哪个局限？</p>
<details><summary>展开答案</summary>
<div><p>说明只报「选中比例」不够：同样 33% 的选中比例，一个是对准最优，另一个是对准不可接受方案，后果完全不同。评估 Ⅰ–Ⅱ 期设计要同时看「选得对不对」与「选错的代价有多大」——这里选错的代价是患者暴露于更高毒性。也说明情景 3 的效用差异小，需要更大 $N$ 才能分开（与 Figure 13.3 一致）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.9　可接受性规则用上端点的毒性</div>
<p>(13.6) 用 $\pi_T(1,c,q,\theta)$ 而不是平均毒性。这样做的理由是什么？如果改成用后验平均毒性，可能发生什么？</p>
<details><summary>展开答案</summary>
<div><p>用 $\pi_T(1,\cdot)$ 是「最坏情形」：输注满 120 分钟、药量最大。Ⅰ–Ⅱ 期设计的安全性门槛应针对最坏暴露，而不是平均暴露；平均会把「快速溶解、少给药」的低毒患者也算进去，从而放松对高毒子组的保护。改成平均毒性可能让某些「平均可接受、但满输注时很毒」的方案通过，增加严重 SICH 风险。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.10　不跳级约束的方向</div>
<p>不跳级规则只写在 $c$ 上，不写在 $q$ 上。请给出一个理由，并说明如果 $q$ 也强制不跳级，会带来什么代价。</p>
<details><summary>展开答案</summary>
<div><p>理由：$\pi_T$ 随 $c$ 递增（虽然关于 $q$ 未必单调），跳过浓度会让患者暴露于未观测的高浓度，风险不可控；$q$ 方向没有同样的单调安全性保证，且 $q$ 只影响推注与输注的分配，不一定越界越毒。若 $q$ 也强制不跳级，会增加早期试点的数量、拖慢找到最优组合，且在 $q$ 方向没有对应的安全收益——这可能是一种过度约束。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.11　先验 ESS 的含义</div>
<p>原书写 $\operatorname{var}\{\log\theta_j\}=81$ 得到 ESS 0.17–0.22。ESS 0.19 大致相当于「先验等价于多少个患者」？这对后验意味着什么？</p>
<details><summary>展开答案</summary>
<div><p>ESS 约 0.19 表示先验信息量不到五分之一位患者，非常弱。后验几乎由数据主导；先验主要起稳定与可识别的作用，不实质决定结论。这也是为什么 Table 13.2 的 40 个均值要通过伪抽样转成宽分布——临床上重要的「概率尺度」判断保留，但系数尺度的先验被放得很宽。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.12　简约模型的失效方式</div>
<p>简约模型在情景 1、2 中选中最佳组合的比例高达 96%、99%，为什么仍在情景 3、4 表现差？请用「不可接受组合的误选」解释。</p>
<details><summary>展开答案</summary>
<div><p>因为「选得中最佳」与「不选不可接受者」是两件事。简约模型没有 $\beta_0$（基线毒性）与 $\beta_4$（未溶解的额外毒性），也把推注与输注压成乘积项，难以表达「高浓度、满输注」的毒性风险；于是它会把一些真实不可接受的方案判为可接受并高比例选中。情景 1、2 里最佳组合远离毒性边界，问题暴露不出来；情景 3、4 的最优靠近边界，错误就放大。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 急性缺血性卒中 | acute ischemic stroke (AIS) | 本章适应症 |
| 动脉内 | intra-arterial (IA) | 经导管把药送到血栓处 |
| 静脉内 | intravenous (IV) | tPA 的对照给药途径 |
| 组织型纤溶酶原激活剂 | tissue plasminogen activator (tPA) | 溶栓药 |
| 症状性脑内出血 | symptomatic intra-cerebral hemorrhage (SICH) | 本章毒性终点 |
| 推注 | bolus | $s=0$ 一次给的药量，占 $q$ |
| 持续输注 | continuous infusion | 余下 $1-q$ 在 $t^*$ 内匀速给 |
| 标准化时间 | standardized time | $s=t/t^*\in[0,1]$ |
| 点质量 | point mass | $Y_E=0$ 处的离散概率 $p_0$ |
| 连续成分 | continuous component | $(0,\infty)$ 上的风险 $\\lambda$ |
| 混合分布 | mixture distribution | 离散 + 连续 |
| 累积给药剂量 | cumulative delivered dose | $d(s,c,q)=c\\{q+(1-q)s\\}$ |
| 有效累积剂量 | effective cumulative dose | 用 $c^{\\alpha_1}$、$q^{\\alpha_2}$ 替换 |
| log-logistic 风险 | log-logistic hazard | $\\alpha_4\\alpha_5 d^{\\alpha_5-1}/(1+\\alpha_4 d^{\\alpha_5})$ |
| 基线风险 | baseline hazard | $\\alpha_3$（未给 tPA 时） |
| 条件毒性概率 | conditional toxicity probability | $\\pi_T(Y_E,c,q,\\beta)$ |
| 线性项 | linear term | $\\eta_T$ |
| 区间删失 | interval censoring | 15 分钟评估只知区间 |
| 行政右删失 | administrative right-censoring | $t^*$ 处未溶解 |
| 效用 | utility | Table 13.1 的 0–100 刻度 |
| 平均效用 | mean utility | $\\bar U(c,q\\mid\\theta)$ |
| 后验均值效用 | posterior mean utility | 决策目标 |
| 可接受性规则 | acceptability rules | (13.6)–(13.7) |
| 最大允许毒性概率 | maximum allowed toxicity | $\\pi_T^*$ |
| 最小允许疗效概率 | minimum allowed efficacy | $\\pi_E^*$ |
| 概率截点 | probability cut-off | $p_T,p_E$ |
| 不跳级 | do-not-skip rule | 递增不得跳过未试浓度 |
| 选中比例 | selection percentage | %Sel |
| 接受治疗患者数 | number treated | %Pat / n |
| 伪抽样 | pseudo sampling | 三步先验建立 |
| 伪先验 | pseudo-prior | 对数正态、均值 0、标准差 20 |
| 有效样本量 | effective sample size (ESS) | 先验信息量 |
| 矩匹配 | moment matching | beta 矩匹配 |
| 马尔可夫链蒙特卡洛 | Markov chain Monte Carlo (MCMC) | 后验计算 |
| 吉布斯抽样 | Gibbs sampling | MCMC 的一种 |
| 蒙特卡洛标准误 | Monte Carlo standard error (MCSE) | 批均值法 |
| 批均值 | batch means | MCSE 估计 |
| 加速失效时间模型 | accelerated failure time (AFT) | 替代模型背景 |
| Weibull 风险 | Weibull hazard | 简约模型 |
| 网格 | grid | 8 个 $(c,q)$ 组合 |
| 序贯设计 | sequential design | 逐队列决策 |

---

## 易错点

1. **把 $c$ 当「剂量」、$q$ 当「时间」。** $c$ 是浓度（最大总剂量），$q$ 是推注占最大总量的比例；两者都是方案维度，乘起来才是实际推注量 $cq$。
2. **把 $Y_E=0$ 和区间 $[0,15]$ 混为一谈。** $Y_E=0$ 是点质量（推注瞬时溶解），效用 100、概率 $p_0$；$[0,15]$ 是连续部分的第一个区间，效用 95。两者在似然里走不同项。
3. **把区间概率当密度。** 似然里是 $F_E(b)-F_E(a)$，不是 $f_E(y)$；乘区间宽度只是在窄区间下的近似。
4. **毒性协变量用错端点。** 区间删失时用上端点 $y_E^b$，因为输注在那时停；用中点或下端点会低估给药量与毒性。
5. **忘记 $Y_T$ 条件于 $Y_E$。** 毒性在输注结束后评估，给药量取决于 $Y_E$，所以 $[Y_T\\mid Y_E]$ 是模型的核心，不是边际二元模型。
6. **把 $\pi_T(1,c,q,\theta)$ 当平均毒性。** (13.6) 用的是满输注的最坏情形；平均毒性会放松安全门槛。
7. **认为 $p_T=p_E=.90$ 是显著性水平。** 它们是后验概率门控，不是频率学 p 值；方向也相反（越大越严）。
8. **把 $R_{\mathrm{select}}$ 用到情景 5、6。** 这两情景没有可接受方案，最佳决策是停止；$R_{\mathrm{select}}$ 无对象。
9. **把 Table 13.1 的效用当 QALY。** 它是提炼的相对可取度，刻度 0–100，不能外推到成本或寿命。
10. **以为网格是连续的。** 只有 8 个 $(c,q)$ 点，设计在这 8 点间选择，不做连续优化。
11. **以为不跳级同时约束 q。** 原书只约束浓度 $c$。
12. **把 $\alpha_3$ 当「药效」。** 它是未给 tPA 时的基线溶解风险；药效体现在 log-logistic 比值项。
13. **把 $\alpha_2$ 当固定形状参数。** 它决定推注项与输注项的相对大小，$q=0$ 时被删去。
14. **把 $\beta_0$ 当毒性截距的普通回归。** 它对应 $1-e^{-\beta_0}$ 的基线毒性概率，在 $q=0$、无 tPA 的极端情形才有直接解释。
15. **忽略 $\beta_4$ 的指示项。** $Y_E>1$（未溶解）会额外加 $\beta_4$，是「失败溶解」的毒性代价。
16. **把 $q=0$ 时的 $\Lambda$ 记成 $c^{-\alpha_1}$ 之外的式子。** 闭式是 $\alpha_3s+c^{-\alpha_1}\log\{1+\alpha_4(c^{\alpha_1}s)^{\alpha_5}\}$，可从主闭式令 $q=0$ 得到。
17. **把伪抽样的第 2 步当「模拟试验」。** 它只用来建立先验均值，不评估设计；试验模拟在 13.5 节。
18. **把 ESS 0.19 当「0.19 个患者的信息」。** ESS 是相对于某个基准先验的等效样本量，不是患者数；原书没有说明基准，只能定性读「很弱」。
19. **以为 3% 的 MCSE 比是普适收敛标准。** 它是原书的设定；不同实现、不同量可能需要不同阈值。
20. **把 Figure 13.1 当原书参数曲线。** 原书没给参数值；教程图 13-A 用教学参数，形状同类型但数值不可比。
21. **把 Figure 13.2 的标签顺序当 $(c,q)$。** 原图写 $(c,q)=(.1,.2)$，但 $c$ 网格是 .20–.50，实际是 $(q,c)$；教程图纠正为 $(q,c)$。
22. **把 Figure 13.3 的目测值当精确结果。** 原书无数值表，柱高只能读到 ±1–2 个百分点。
23. **把「简约模型 96%/99%」当它更好。** 它同时在不可接受组合上误选很多，情景 3、4 很差，提前停止也弱。
24. **把 S5/S6 的 %Sel 当「设计失败」。** 少量选中发生在未提前停止的少数试验里；正确决策是停止。
25. **把本章的 6 小时与 $t^*=120$ 分钟混淆。** 6 小时是入组窗，120 分钟是疗效观察窗。

---

## 原书问题（129–138）

**129. Figure 13.2 的标签顺序与设计网格矛盾。** 图写 $(c,q)=(.1,.2)$、$(.1,.3)$、…、$(.2,.5)$，但设计网格 $c\in\{.20,.30,.40,.50\}$、$q\in\{.10,.20\}$，所以第一个分量只能是 $q$。按 $(q,c)$ 读才与 Table 13.3 一致。教程图 13-B 按 $(q,c)$ 标注并在正文说明。

**130. Figure 13.1 标题写 $\pi_T(c,q,0,5)$。** 正文与图内的轴标题都是 $\pi_T(c,q,.5)$，即 $Y_E=.5$；标题的 `0,5` 是排版把 `.5` 拆成 `0,5`，不是「$Y_E=0$ 与 $Y_E=5$ 两条曲线」。教程按 $\pi_T(c,q,.5)$ 解读（印刷 p.257 / PDF 272）。

**131. Table 13.2 只列了 $\pi_T(0)$ 与 $\pi_T(1)$，但正文说毒性概率分三种 $Y_E$、共 40 个先验均值。** 若按 8 个 $(c,q)$ × 5 个量 = 40 计，表中没有 $Y_E>1$ 的毒性均值；原文的 40 可能包含未列入表格的第三种 $Y_E$。两种计数都对不上「三种 $Y_E$」的说法，原书未澄清。教程按表内 40 个值讲解，并在正文标注这个不一致。

**132. 简约模型的 $p_0$ 漏了负号。** 原书写 $p_0=1-e^{\alpha_0cq}$，按 (13.1) 应为 $1-e^{-\alpha_0cq}$；漏负号时 $p_0$ 为负，不是概率。R 第 6 节按带负号计算并注明。

**133. 区间删失公式里的 $\beta_T$ 与正文的 $\beta$ 不一致。** 正文写 $\pi_T(y_E^b,c,q,\beta_T)$，但模型 (13.4) 的参数向量是 $\beta=(\beta_0,\ldots,\beta_4)$；$\beta_T$ 应是 $\beta$ 的笔误（或沿用第 12 章的记号）。教程统一写 $\beta$。

**134. 「不跳级」只约束 $c$，但 $\pi_T$ 关于 $q$ 未必单调这一点没有展开。** 原书只给安全性理由，没有说明若 $q$ 方向也有单调性该怎么改规则。教程按原文讲，并在教学补充里指出这是过度约束/欠约束的取舍。

**135. 初始方案 $(.20,.10)$ 的选择理由未说明。** 它是最低浓度与最低推注比例，显然最保守，但原书没有说明是否因为「最安全」还是「最易观测」。教程按「最低浓度 + 最低推注」解读，不把它当统计最优。

**136. 六情景的真值只给 $s=0$ 与 $s=1$ 端点，内插方法未在本书给出。** 正文说「详见 Thall et al. (2011)」，本书没有内插公式，因此 Table 13.3 的真值无法从本章独立重建；只能转录 $u^{\rm true}$。教程第 13.5.1 节如实说明。

**137. $R_{\mathrm{select}}$ 在本章没有定义。** 第 11 讲已记录同一问题（问题 117）；本章再次使用但没有给出公式。教程不计算 $R_{\mathrm{select}}$，只转录 Figure 13.3 的目测值并做排序核对。

**138. Figure 13.3 没有数值表。** 四条情景 × 四个 $N$ 的柱高只能目测（±1–2 个百分点）；原书只报告「随 $N$ 增大」与「情景 2 最容易、情景 3 最难」。教程图 13-C 与 R 第 7 节都标注目测。

---

## 复习清单

- [ ] 我能说出 AIS 的 6 小时治疗窗与 $t^*=120$ 分钟的区别。
- [ ] 我能写出 $(c,q)$ 的两个设计变量与最大总剂量 $cV$（$V=1$）。
- [ ] 我能解释 $Y_E$ 在 0 处有点质量、在 $t^*$ 处右删失、实际为 15 分钟区间删失。
- [ ] 我能写出混合分布的 pdf 与 cdf，并说明 $F_E(0)=p_0$。
- [ ] 我能写出 (13.1) 并验证 $q=0$、$c=0$ 时 $p_0=0$。
- [ ] 我能写出 $d(s,c,q)$ 与有效剂量 $d(s,c^{\\alpha_1},q^{\\alpha_2})$。
- [ ] 我能写出 (13.3) 的 $\lambda$ 与对应的 $\Lambda$ 闭式，并说明 $\alpha_3$ 的含义。
- [ ] 我能推导 $\Lambda$ 闭式的导数等于 $\lambda-\alpha_3$。
- [ ] 我能写出 $q=0$ 时的 $\lambda$、$\Lambda$ 与降维结果。
- [ ] 我能写出 (13.4) 并逐个解释 $\beta_0$–$\beta_4$。
- [ ] 我能说明 $[Y_T\\mid Y_E]$ 为什么必须条件化。
- [ ] 我能写出连续观测似然的三项与区间删失的替换 (13.5)。
- [ ] 我能解释区间删失时毒性协变量用 $y_E^b$ 的理由。
- [ ] 我能读出 Table 13.1 的效用并解释 SICH 的主导性。
- [ ] 我能写出 $\bar U(c,q\\mid\theta)$ 与后验均值目标。
- [ ] 我能写出 (13.6)–(13.7) 并说明为什么用 $\pi_T(1,\\cdot)$。
- [ ] 我能解释不跳级只约束 $c$。
- [ ] 我能读出 Table 13.2 的 40 个先验均值并核对单调性。
- [ ] 我能复述伪抽样三步与 ESS 0.19 的含义。
- [ ] 我能说明 MCSE/后验标准差 <3% 的收敛判据。
- [ ] 我能画出 Table 13.3 六情景的「最佳组合」与 %none。
- [ ] 我能解释情景 3 的分裂与 Figure 13.3 的「S2 易、S3 难」。
- [ ] 我能说明情景 5、6 为什么 $R_{\mathrm{select}}$ 不适用。
- [ ] 我能说明简约模型的失效方式。
- [ ] 我能手算一位患者的区间删失似然贡献（13.6 节）。

> **下一讲**：[第 14 章　早产儿镇静剂剂量的优化](14-preterm-sedative-dose.html) —— 把同样的效用 + 自适应思路用到新生儿：INSURE 流程、丙泊酚六档剂量、五项有序镇静评估，以及有序结局的联合模型。

