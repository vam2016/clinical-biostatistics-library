# 第 18 章　贝叶斯视角：评估对未观测数据假定的敏感性

> 原书第 18 章，Joseph W. Hogan（布朗大学）、Michael J. Daniels（得克萨斯大学奥斯汀分校）、Liangyuan Hu（布朗大学）。
> 印刷页 405–434（PDF 物理页 430–459）。译本 `chapter31.html`，227 块全部已译。
> 本讲按 18.1–18.5 节顺序讲解，18.6 的讨论放在末尾；「教学补充」是本教程加的，原书没有。

## 学习目标

读完这一讲，你应该能够：

1. 说清为什么**关于未观测数据的假定本质上不可检验**，以及这与频率学派／贝叶斯学派之争无关；
2. 写出式 (18.1) 的混合分解，并解释为什么 $f_0(y\mid x)$ 即使有无穷样本也推不出来；
3. 区分**非参数不可识别**、**部分识别**与**参数化识别**三种状态，并各举一例；
4. 用「条件独立」的贝叶斯判据 (Dawid 1979) 判断一个参数是否被数据识别；
5. 复述 Heckman 型参数化选择模型的三个问题（$\rho$ 被识别、$f_1$ 受 $\rho$ 限制、对正态性极敏感），并说明为什么 $\rho$ 不适合当敏感性参数；
6. 写出敏感性参数的三条件定义，并能判断位置平移 $\Delta$ 与指数倾斜 $\lambda$ 是否合格；
7. 构造以 MAR 为中心的先验 $p(\Delta\mid\boldsymbol\theta_D)$，并解释「点质量 / 正态 / 半正态 / 以可识别量为尺度」四种设定的含义；
8. 在加法模型下**手工算出**表 18.2 的三个后验均值，并在乘性模型下解释为什么 $\lambda\sim N(0,100)$ 会把先验质量堆到 $\mu_0=0,1$；
9. 解释「贝叶斯可信区间一般窄于频率学派不确定区域」的原因，并能把它同第 17 章的 ignorance region 对齐；
10. 用表 18.4 的汇总统计量核算表 18.5 中治疗效应后验 SD 被放大 4–6 倍的说法。

## 先修检查

- **缺失机制 MCAR / MAR / NMAR 的定义**：第 01 讲；本讲 18.2.3 节会按其自身口径重述一遍。
- **模式混合模型与选择模型的对偶**：第 04 讲。本讲的「外推分布 / 观测数据分布」分解就是模式混合思路。
- **可忽略性（ignorability）**：第 05 讲。原书明确说「更强的可忽略性条件见第 5 章」，本章只讲 MAR 及其补集 NMAR。
- **贝叶斯基本操作**：先验、似然、后验、共轭 Beta–二项、可信区间。若陌生，下面五行够用：后验 $\propto$ 似然 $\times$ 先验；观测数据只通过似然影响后验；如果某参数不出现在似然里，它的后验就等于先验——这正是本章全部论证的支点。
- **敏感性分析与 ignorance region**：第 17 章 17.3.6 节。本章 18.5.2 节末尾会做直接对照。

---

## 18.1 引言：主观性不是学派问题

本章的主题可以压缩成一句话：**拟合不完全数据所需的假定针对的是观测不到的数据，因此本质上不可检验；这些假定是主观的，而贝叶斯框架能把「主观在哪、主观多少」写成先验。**

原书开篇对比了两类假定。当预期样本完整观测时，分布假定、线性假定、对离群值的敏感性，都能凭经验核查：样本量越大，驳倒假定所需的把握就越大，所以这类假定「可以经受经验性的评析」。拟合不完全数据的假定不同，它们约束的是 $f(y\mid R=0)$ 这种永远看不到的东西。

**注意这个措辞。** 原书说「不完全数据的分析之所以需要主观性，与频率学派还是贝叶斯学派、参数化还是非参数化无关；它只是问题本身的一个特征」。这是本章的立场，也是本讲要反复回到的锚点：贝叶斯不是「引入」了主观性，而是把本来就在那里的主观性**显式化**了。

原书把处理不完全数据的做法归为三类（教学补充：这个三分法很好用，建议记住）：

| 进路 | 做法 | 代价 |
|---|---|---|
| (i) 直接假定 | 假定 MAR 成立，不加评析 | 假定错了，结论无从纠正 |
| (ii) 多模型比较 | 在若干缺失假定下拟合、比较 | 只能比较**已经想到**的假定；没有权重 |
| (iii) 报告界 | 给部分识别区间 | 对极端假定与合理假定等权；连续结局无天然界时无信息 |

本章走的是 (ii) 的贝叶斯版本：不是罗列几个假定做比较，而是给敏感性参数一个**分布**，让后验同时反映数据信息与假定不确定性。

**为什么界有缺点（18.4 节开头）。** 原书给了两条，都值得记：

1. **等权问题。** 戒烟研究的结局是二元「戒了／没戒」。界给两个极端假定相同权重：「所有缺失者都在吸烟」与「所有缺失者都没吸烟」。研究戒烟的人几乎一致认为后者不可信，但界本身不知道这一点。
2. **连续结局无信息。** 除非测量尺度天然有界（体重、血压），给均值加界时必须主观决定 $a\le\mu_0\le b$ 的 $a,b$；专家之间对界该定在哪里也有分歧。

贝叶斯框架的回应是：把这些界做成「软」的——界不必取固定值，界在哪里的不确定性也进入后验（18.3.3 节末）。

---

## 18.2 记号与定义

### 18.2.1 结局、协变量与应答示性变量

对个体，$Y_j$ 是第 $j$ 个预期要观测的结局，$R_j=\mathbf 1\{Y_j\text{ 被观测到}\}$；$J$ 可因个体而异，纵向数据里 $J=T$。$\boldsymbol X_j$ 是 $1\times K$ 协变量，允许随 $j$ 变化（时变协变量）或不变。**本章假定所有协变量 $\boldsymbol X$ 与辅助协变量 $\boldsymbol W$ 完全观测**——这条假定贯穿全章，18.2.3 节会用到 $W$。

三个数据概念（原书反复用，必须分清）：

- **全数据** $(\boldsymbol Y,\boldsymbol R,\boldsymbol X)$：预期收集的数据 + 应答示性。有辅助变量时扩为 $(\boldsymbol Y,\boldsymbol R,\boldsymbol X,\boldsymbol W)$。
- **观测数据** $(\boldsymbol Y_{\mathrm{obs}},\boldsymbol R,\boldsymbol X)$，其中 $\boldsymbol Y_{\mathrm{obs}}=\{Y_j:R_j=1\}$。全数据可拆为 $(\boldsymbol Y_{\mathrm{obs}},\boldsymbol Y_{\mathrm{mis}},\boldsymbol R,\boldsymbol X)$。
- **目标分布** $f(\boldsymbol y\mid\boldsymbol x)$：全数据结局给定协变量的分布，由全数据分布对 $\boldsymbol R$ 求和得到：

$$
f(\boldsymbol y\mid\boldsymbol x)=\sum_{\boldsymbol r\in\mathcal R}f(\boldsymbol y,\boldsymbol r\mid\boldsymbol x),
\qquad \mathcal R=\{0,1\}^{\otimes J}.
$$

**要推断的是目标分布，能看到的只有观测数据分布。** 二者之间的桥，就是本章全部技术内容的所在。

### 18.2.2 分布与模型

记号分工：$f(\cdot)$ 指真实的分布，$p(\cdot\mid\boldsymbol\theta)$ 指模型——「模型带有假定与结构」。贝叶斯框架下 $p(\boldsymbol y\mid\boldsymbol x,\boldsymbol\theta)$ 是数据模型，$p(\boldsymbol\theta)$ 是先验，$p(\boldsymbol\theta\mid\boldsymbol y,\boldsymbol x)\propto L(\boldsymbol\theta\mid\boldsymbol y,\boldsymbol x)p(\boldsymbol\theta)$。

教学补充：原书没有展开的一个细节，理解后文很有用。**观测数据似然并不是全数据似然。** 把全数据密度对缺失部分积分，

$$
L(\boldsymbol\theta)=p(\boldsymbol y_{\mathrm{obs}},\boldsymbol r\mid\boldsymbol x,\boldsymbol\theta)
=\int p(\boldsymbol y_{\mathrm{obs}},\boldsymbol y_{\mathrm{mis}},\boldsymbol r\mid\boldsymbol x,\boldsymbol\theta)\,\mathrm d\boldsymbol y_{\mathrm{mis}}.
$$

「某个参数不出现在 $L$ 里」等价于「该参数与观测数据条件独立」，这就是 18.3.4 节的贝叶斯识别判据。第 4 讲已经讲过：在模式混合参数化下，外推部分的参数**不进入**这个积分里的可识别部分，所以似然对它们完全平坦。这正是本章要利用的结构。

### 18.2.3 缺失机制：按本章口径重述

标量 $Y$ 的情形最清楚。令 $\pi(\boldsymbol x)=\Pr(R=1\mid\boldsymbol x)$、$f_r(y\mid\boldsymbol x)=f(y\mid\boldsymbol x,R=r)$，目标分布是混合：

$$
f(y\mid\boldsymbol x)=\pi(\boldsymbol x)f_1(y\mid\boldsymbol x)+\{1-\pi(\boldsymbol x)\}f_0(y\mid\boldsymbol x).\tag{18.1}
$$

**这张式子是全章的发动机。** 观测数据能告诉你 $f_1$ 与 $\pi$（样本够大时还能告诉你整条曲线），但 $f_0$ 那一项，数据一句话也说不上。于是：

> 无论多少观测数据都不能用于推断 $f_0(y\mid\boldsymbol x)$；要推断 $f(y\mid\boldsymbol x)$，就不得不使用不可检验的假定。

有辅助协变量 $\boldsymbol W$ 时，目标分布要再对 $W$ 积分：

$$
f(y\mid\boldsymbol x)=\int f(y\mid\boldsymbol x,\boldsymbol w)\,\mathrm dF(\boldsymbol w\mid\boldsymbol x),\tag{18.2}
$$

而被积函数本身又是一个混合：

$$
f(y\mid\boldsymbol x,\boldsymbol w)=\pi(\boldsymbol x,\boldsymbol w)f_1(y\mid\boldsymbol x,\boldsymbol w)+\{1-\pi(\boldsymbol x,\boldsymbol w)\}f_0(y\mid\boldsymbol x,\boldsymbol w).\tag{18.3}
$$

原书对 MAR 的陈述有两点值得注意：

1. **MAR 的定义是相对目标分布的。** 若目标分布以 $\boldsymbol X$ 为条件，缺失机制默认也在给定 $\boldsymbol X$ 的条件下定义；「不考虑不以 $\boldsymbol X$ 为条件的缺失机制，似乎并无价值」。这样就不必再细分「依赖协变量」「依赖辅助变量」等名目。
2. **MAR 的等价形式是 $f_0=f_1$。** $Y\perp\!\!\!\perp R\mid(\boldsymbol X,\boldsymbol W)$ 蕴含 $f_0(y\mid\boldsymbol x,\boldsymbol w)=f_1(y\mid\boldsymbol x,\boldsymbol w)$；代回 (18.1) 立刻得到 $f(y\mid\boldsymbol x)=f_1(y\mid\boldsymbol x)$。没有辅助变量时同理。

NMAR 的定义也要精确：$Y\perp\!\!\!\perp R\mid\boldsymbol V$（$\boldsymbol V=(\boldsymbol X,\boldsymbol W)$）不成立，即**存在**支撑中至少一个 $\boldsymbol v^*$ 使 $f_0(y\mid\boldsymbol v^*)\neq f_1(y\mid\boldsymbol v^*)$。

---

## 18.3 基于欠识别模型的推断

### 18.3.1 概述

推断目标通常是目标分布的一个特征，记 $\phi=\phi\{f(y\mid\boldsymbol x)\}$：均值、分位数向量、回归系数。参数模型下 $\phi$ 是 $\boldsymbol\theta$ 的函数，例如 $E(Y\mid\boldsymbol x)=\boldsymbol x'\boldsymbol\beta$ 时 $\phi=\boldsymbol\beta$。

本节不罗列可识别性条件，而是**用反例说话**：先给一个不可识别的，再给一个「靠主观假定识别」的。

### 18.3.2 建模假定的真伪可否评估

理想设定下（完全样本、随机抽样、大样本），观测数据分布上的假定可以实证检验；有限样本下检验不能定论时，可以拟合多个模型比较失拟。贝叶斯版本用后验预测分布（Gelman, Meng and Stern 1996）。

**关键转折**：样本不完全时，这一整套做法失效。回到 (18.1)，当 $R=1$ 观测 $(Y,X)$，$R=0$ 只观测 $X$：观测数据提供 $f_1$ 与 $\pi$ 的信息，**即使 $n\to\infty$ 也不提供 $f_0$ 的任何信息**。所以「需要主观性」与推断是贝叶斯还是频率学派**毫无关系**；它只是说数据本身不够。

原书随后用潜在结局做了类比，这个类比在本章里是第二个「同一件事的另一种说法」：

$$
(Y,A)=\begin{cases}(Y_1,1)&A=1,\\ (Y_0,0)&A=0,\end{cases}
$$

要推断 $f(y_1)$，问题与缺失数据**一模一样**：$A=1$ 时 $Y_1$ 被观测，$A=0$ 时「缺失」。随机化试验中可以指望类似 MAR 的假定成立；观察性研究里这些假定**完全是主观的**，无穷样本也无法评估。

### 18.3.3 非参数（不）可识别性

判断思路很朴素：**设想有无穷多观测数据。**

若对每个 $\boldsymbol x$ 都有 $\pi(\boldsymbol x)<1$，则 $Y$ 可能缺失。无穷样本给出 $f_1$ 与 $\pi$ 的完全认知，但对 $f_0$ 一无所知。所以 $f(y\mid\boldsymbol x)$ **非参数不可识别**。

只关心部分特征时能有点进展。$Y$ 二元、关心 $\mu(\boldsymbol x)=\Pr(Y=1\mid\boldsymbol x)$ 时，

$$
\mu(\boldsymbol x)=\pi(\boldsymbol x)\mu_1(\boldsymbol x)+\{1-\pi(\boldsymbol x)\}\mu_0(\boldsymbol x).\tag{18.4}
$$

$\mu_0(\boldsymbol x)$ 不知道，但知道它在 $[0,1]$ 内，于是 $\mu$ 被**部分识别**：

$$
\pi(\boldsymbol x)\mu_1(\boldsymbol x)\ \le\ \mu(\boldsymbol x)\ \le\ 1-\pi(\boldsymbol x)\{1-\mu_1(\boldsymbol x)\}.\tag{18.5}
$$

**均值一般是坏的，比例和分位数是好的。** 连续且无界的 $Y$：$\mu_0$ 无界、$\pi<1$，则 $\mu$ 也无界——(18.4) 的连续对应物连部分识别都做不到。除非给 $\mu_0$ 加约束 $a\le\mu_0\le b$，但 $a,b$ 的选择**完全是主观的**（体重、血压这类测量有天然界，属于例外）。原书同时承认：实践中很少遇到对界的取值毫无先验知识的场景；专家意见分歧不等于没有信息。


### 交互演示 图 18.1　二元结局的混合分解与部分识别界

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 18.1　二元结局的混合分解与部分识别界（式 18.4–18.5 的重绘）</p>
    <p class="viz-sub">数据为教学构造：默认值取 CTQ 对照组的 $n=147$、观测 96、戒烟 30、缺失 51，滑杆可自由调节。蓝色段是观测者对 $\mu$ 的贡献 $\pi\mu_1$，橙色段是缺失者的贡献 $(1-\pi)\mu_0$；下方绿色横线是式 (18.5) 的部分识别界。本图不是原书图 18.1 的复制。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f181-pi">观测比例 $\pi$ <output id="f181-pi-out">0.653</output></label>
        <input type="range" id="f181-pi" min="0.40" max="0.90" step="0.001" value="0.653">
      </div>
      <div class="ctl">
        <label for="f181-mu1">观测者戒烟率 $\mu_1$ <output id="f181-mu1-out">0.312</output></label>
        <input type="range" id="f181-mu1" min="0.15" max="0.55" step="0.001" value="0.312">
      </div>
      <div class="ctl">
        <label for="f181-d">位置平移 $\Delta$（$\mu_0=\mu_1+\Delta$） <output id="f181-d-out">0.000</output></label>
        <input type="range" id="f181-d" min="-0.31" max="0.68" step="0.005" value="0">
      </div>
    </div>
    <div id="f181"></div>
    <div class="viz-readout" id="f181-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>观测者贡献 $\pi\mu_1$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>缺失者贡献 $(1-\pi)\mu_0$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3);opacity:.5"></span>部分识别界</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f181");
    if (!host || !window.MDM) return;
    var pIn = document.getElementById("f181-pi");
    var mIn = document.getElementById("f181-mu1");
    var dIn = document.getElementById("f181-d");
    var pOut = document.getElementById("f181-pi-out");
    var mOut = document.getElementById("f181-mu1-out");
    var dOut = document.getElementById("f181-d-out");
    var out = document.getElementById("f181-out");

    function draw() {
      var p = parseFloat(pIn.value), m1 = parseFloat(mIn.value);
      var m0 = m1 + parseFloat(dIn.value);
      if (m0 < 0) m0 = 0;
      if (m0 > 1) m0 = 1;
      var d = m0 - m1;
      var mu = p * m1 + (1 - p) * m0;
      var lo = p * m1, hi = 1 - p * (1 - m1);
      pOut.textContent = p.toFixed(3);
      mOut.textContent = m1.toFixed(3);
      dOut.textContent = d.toFixed(3);
      host.innerHTML = "";
      var C = new MDM.Chart(host, {
        height: 340, margin: { top: 20, right: 24, bottom: 50, left: 66 },
        xDomain: [0, 1], yDomain: [0, 1],
        xTicks: 6, yTicks: 2,
        xLabel: "概率 / 对 μ 的贡献", yLabel: "",
        xFormat: function (v) { return MDM.fmt(v, 1); },
        yFormat: function (v) { return ""; }
      });
      C.setScales([0, 1], [0, 1]).axes();

      var yb = 0.66, hb = 0.20;
      C.rect(0, yb, p * m1, hb, { color: "var(--series-1)", opacity: 0.88, radius: 1 });
      C.rect(p * m1, yb, (1 - p) * m0, hb, { color: "var(--series-2)", opacity: 0.88, radius: 1 });
      C.vline(mu, { color: "var(--ink)", dash: "3 3", opacity: 0.85 });
      C.text(C.x(mu) + 5, C.y(yb + hb) - 4, "μ = " + MDM.fmt(mu, 3),
        { size: 11, color: "var(--ink)", mono: true });
      if (p * m1 > 0.09) {
        C.text(C.x(p * m1 / 2), C.y(yb + hb / 2), "πμ1",
          { anchor: "middle", size: 10, color: "var(--surface-0)" });
      }
      if ((1 - p) * m0 > 0.09) {
        C.text(C.x(p * m1 + (1 - p) * m0 / 2), C.y(yb + hb / 2), "缺失贡献",
          { anchor: "middle", size: 10, color: "var(--surface-0)" });
      }

      var yl = 0.46;
      C.line([[lo, yl], [hi, yl]], { color: "var(--series-3)", width: 6, opacity: 0.35 });
      C.vline(lo, { color: "var(--series-3)", dash: "3 3", opacity: 0.75 });
      C.vline(hi, { color: "var(--series-3)", dash: "3 3", opacity: 0.75 });
      C.text(C.x(lo), C.y(yl) - 9, "下界 " + MDM.fmt(lo, 3),
        { anchor: "middle", size: 10, color: "var(--series-3)" });
      C.text(C.x(hi), C.y(yl) - 9, "上界 " + MDM.fmt(hi, 3),
        { anchor: "middle", size: 10, color: "var(--series-3)" });

      var yc = 0.20;
      C.line([[0, yc], [1, yc]], { color: "var(--line)", width: 1 });
      if (Math.abs(m0 - m1) < 0.004) {
        C.dots([[m1, yc]], { color: "var(--series-1)", r: 5 });
        C.text(C.x(m1), C.y(yc) - 10, "μ1 = μ0 = " + MDM.fmt(m1, 2),
          { anchor: "middle", size: 9, color: "var(--ink-2)" });
      } else {
        C.dots([[m1, yc]], { color: "var(--series-1)", r: 5 });
        C.dots([[m0, yc]], { color: "var(--series-2)", r: 5 });
        C.text(C.x(m1), C.y(yc) - 10, "μ1=" + MDM.fmt(m1, 2),
          { anchor: "middle", size: 9, color: "var(--series-1)" });
        C.text(C.x(m0), C.y(yc) - 10, "μ0=" + MDM.fmt(m0, 2),
          { anchor: "middle", size: 9, color: "var(--series-2)" });
        C.line([[m1, yc + 0.05], [m0, yc + 0.05]], { color: "var(--ink-3)", width: 1.2, dash: "2 3" });
        C.text(C.x((m1 + m0) / 2), C.y(yc + 0.05) - 4, "Δ=" + MDM.fmt(d, 2),
          { anchor: "middle", size: 9, color: "var(--ink-3)" });
      }

      out.innerHTML = "当前 $\\pi=" + p.toFixed(3) + "$，$\\mu_1=" + m1.toFixed(3) +
        "$，$\\mu_0=\\mu_1+\\Delta=" + m0.toFixed(3) + "$，故 $\\mu=\\pi\\mu_1+(1-\\pi)\\mu_0=" +
        MDM.fmt(mu, 3) + "$；部分识别界 $[" + MDM.fmt(lo, 3) + ", " + MDM.fmt(hi, 3) + "]$。" +
        (Math.abs(d) < 1e-9
          ? " 当前 $\\Delta=0$，即 MAR：$\\mu=\\mu_1$，后验与观测者相同。"
          : " $\\Delta$ 偏离 0 后，$\\mu$ 在界内的位置由它决定；数据本身不给 $\\Delta$ 任何信息。");
    }
    pIn.addEventListener("input", draw);
    mIn.addEventListener("input", draw);
    dIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 18.3.4 参数化识别

**贝叶斯判据（Dawid 1979）**：在给定模型内其他参数的条件下，某参数若与观测数据条件独立，就说它未被数据识别。形式化：模型 $p(y\mid\theta_1,\theta_2)$ 中，$\theta_2$ 不可识别当且仅当

$$
p(\theta_2\mid y,\theta_1)=p(\theta_2\mid\theta_1).
$$

这个判据后面会在例 9、例 10 反复用来验证「$\Delta$ 是敏感性参数」。

**示例 5（正态混合）**。全数据模型

$$
p(y,r\mid\boldsymbol\theta)=\pi p_1(y\mid\boldsymbol\theta_1)+(1-\pi)p_0(y\mid\boldsymbol\theta_0),
$$

其中 $\boldsymbol\theta_r=(\mu_r,\sigma^2)$、$\boldsymbol\theta=(\mu_0,\mu_1,\sigma,\pi)$。注意这里**两个成分的方差相同**——原书这样设定是为了让不可识别性只落在 $\mu_0$ 上。先验可取

$$
p(\mu_0,\mu_1,\sigma,\pi)=p(\mu_0)\,p(\mu_1,\sigma,\pi).
$$

于是 $p(\mu_0\mid\text{Data},\mu_1,\sigma,\pi)=p(\mu_0)$：**后验等于先验**，数据对 $\mu_0$ 零信息。任何依赖 $\mu_0$ 的函数，例如

$$
E(Y\mid\boldsymbol\theta)=\pi\mu_1+(1-\pi)\mu_0,
$$

都不能仅由数据识别。

教学补充：用 18.2.2 节的似然眼光看，这个结论是显然的。混合模型里 $\mu_0$ 只进入 $\pi p_1+(1-\pi)p_0$ 这个**整体**；而 $Y$ 的观测分布只有 $R=1$ 那部分可观测，$\mu_0$ 无法从观测似然中被分开。**但是**——这一点原书没有明说——混合模型的完整似然（含 $R$）里，$\mu_0$ 其实通过「未观测者的存在」进入了；不可识别的原因是**没有数据能约束它**，而不是它不在模型里。两条路径的差别在例 6 会看得更清楚。

**示例 6（参数化选择模型，Heckman 1979）**。联合分布按下式建模：

$$
\begin{pmatrix}Y\\ U\end{pmatrix}\sim N\!\left(\begin{pmatrix}\mu\\0\end{pmatrix},
\begin{pmatrix}\sigma^2&\rho\sigma\\ \rho\sigma&1\end{pmatrix}\right),
\qquad R=\mathbf 1\{U>0\}.
$$

隐含的缺失机制是 $R$ 对 $Y$ 的 probit 回归：

$$
\Phi^{-1}\{\Pr(R=1\mid Y=y)\}=\frac{\rho}{\sigma\sqrt{1-\rho^2}}\,(y-\mu).\tag{18.6}
$$

$y$ 的系数（即 $\rho$ 的函数）刻画缺失机制；$\rho=0$ 当且仅当 MAR。模型还蕴含 $E(Y\mid R=1)=\mu+\rho\sigma\,\phi(0)/\Phi(0)$。

**原书对这三个「注」是本章最值钱的部分之一，逐条看：**

**注 1（$\rho$ 被识别，所以不是合格的敏感性参数）。** 即便先验取 $p(\rho,\mu,\sigma,\boldsymbol\alpha)=p(\rho)p(\mu,\sigma)$，条件后验 $p(\rho\mid\text{Data},\mu,\sigma)$ 仍依赖其他参数，因此 $\rho$ 实际可从数据学到东西。教学补充：机制很直白——$\rho$ 通过 (18.6) 同时影响**观测分布** $f_1(y)$ 的形状（它改变 $E(Y\mid R=1)$ 与方差结构），所以观测数据对 $\rho$ 有信息。一个「被数据部分识别」的参数，把它固定住做敏感性分析，就不是在考察纯主观假定。

**注 2（观测分布被 $\rho$ 绑住）。** 选择模型里所有 $\boldsymbol\theta$ 分量都可识别，所以 $p_0(y\mid\boldsymbol\theta)$ 也「可识别」——但这只是参数化带来的假象。更要紧的是，$p_1(y\mid\boldsymbol\theta)$ 是 $\rho$ 的**显函数**。于是常规敏感性做法「固定 $y$ 的系数（等价于固定 $\rho$）」会在改变缺失假定的同时**顺带改变观测数据分布**，对观测数据施加不必要的限制。这是本章推荐模式混合参数化的核心动机。

**注 3（正态性主导一切）。** 选择模型便于直接设定 $p(y\mid\boldsymbol\theta)$，协变量效应好解释；但**模型的一切参数**（包括协变量效应）都由 $Y,U$ 联合正态识别，该假定还蕴含 $\Pr(R=1\mid Y=y)$ 对 $y$ 单调。正态性的任何方面都不可检验，实践中模型对它**极为敏感**（Kenward 1998）。


### 教学补充 18.B　Heckman 模型的三个推导

**推导 1：式 (18.6) 的 probit 系数。** 联合正态下，给定 $Y=y$ 时 $U$ 的条件分布是 $N\big(\rho(y-\mu)/\sigma,\ 1-\rho^2\big)$。于是

$$
\Pr(R=1\mid Y=y)=\Pr(U>0\mid Y=y)=\Phi\!\left(\frac{\rho(y-\mu)}{\sigma\sqrt{1-\rho^2}}\right),
$$

反解即得 (18.6)。原书 PDF 把 $\sigma\sqrt{1-\rho^2}$ 排成「$\sigma\,7\,1-\rho^2$」，是抽取乱码，不是「7 乘」。

**推导 2：$E(Y\mid R=1)$ 与 $E(Y\mid R=0)$。** 由截断正态的矩，

$$
E[Y\mathbf 1\{U>0\}]=\int y\,\Phi\!\left(\frac{\rho(y-\mu)}{\sigma\sqrt{1-\rho^2}}\right)\frac1\sigma\varphi\!\left(\frac{y-\mu}{\sigma}\right)\mathrm dy
=\mu\Phi(0)+\rho\sigma\varphi(0).
$$

除以 $\Phi(0)=1/2$，得 $E(Y\mid R=1)=\mu+2\rho\sigma\varphi(0)=\mu+0.7979\rho\sigma$；同理 $E(Y\mid R=0)=\mu-0.7979\rho\sigma$。**两条直线关于 $\mu$ 对称**，正是图 18.2 的形状。

**推导 3：为什么 $\rho$ 被数据识别。** 观测似然为

$$
L(\mu,\sigma,\rho)=\prod_{i:R_i=1}\left[\frac1\sigma\varphi\!\left(\frac{y_i-\mu}{\sigma}\right)\Phi\!\left(\frac{\rho(y_i-\mu)}{\sigma\sqrt{1-\rho^2}}\right)\right]\times\left(\frac12\right)^{n_0}.
$$

$\rho$ 出现在被观测者的 probit 因子中，$\partial\log L/\partial\rho$ 一般不为零，所以 $p(\rho\mid\text{Data},\mu,\sigma)\neq p(\rho\mid\mu,\sigma)$——违反敏感性参数定义的条件 (i)。**注意**：缺失者对该似然的贡献是常数 $(1/2)$，这是无协变量 Heckman 模型的一个特殊性质；一旦加入协变量，缺失者的贡献也会依赖参数，但 $\rho$ 仍通过观测者的选择项被识别。


### 交互演示 图 18.2　Heckman 选择模型：$\rho$ 同时移动两条条件均值

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 18.2　Heckman 选择模型：$\rho$ 同时移动观测者与缺失者的条件均值（式 18.6 的教学重绘）</p>
    <p class="viz-sub">教学构造：设 $\mu=0$，$\sigma$ 可调。$\rho=0$ 是 MAR；$\rho\neq0$ 时 $E(Y\mid R=1)=\mu+0.7979\rho\sigma$、$E(Y\mid R=0)=\mu-0.7979\rho\sigma$。两线对称说明：固定 $\rho$ 的同时也固定了观测数据的均值——这正是 $\rho$ 不适合当敏感性参数（18.3.4 注 1、注 2）的根本原因。本图不是原书图的复制。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f182-r">相关系数 $\rho$ <output id="f182-r-out">0.00</output></label>
        <input type="range" id="f182-r" min="-0.95" max="0.95" step="0.01" value="0">
      </div>
      <div class="ctl">
        <label for="f182-s">$Y$ 的标准差 $\sigma$ <output id="f182-s-out">1.0</output></label>
        <input type="range" id="f182-s" min="0.5" max="2.5" step="0.05" value="1">
      </div>
    </div>
    <div id="f182"></div>
    <div class="viz-readout" id="f182-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$E(Y\mid R=1)$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>$E(Y\mid R=0)$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>$\rho=0$（MAR）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f182");
    if (!host || !window.MDM) return;
    var rIn = document.getElementById("f182-r");
    var sIn = document.getElementById("f182-s");
    var rOut = document.getElementById("f182-r-out");
    var sOut = document.getElementById("f182-s-out");
    var out = document.getElementById("f182-out");
    var C0 = Math.sqrt(2 / Math.PI);

    function draw() {
      var rho = parseFloat(rIn.value), sd = parseFloat(sIn.value);
      rOut.textContent = rho.toFixed(2);
      sOut.textContent = sd.toFixed(2);
      host.innerHTML = "";
      var C = new MDM.Chart(host, {
        height: 380, margin: { top: 24, right: 24, bottom: 52, left: 66 },
        xDomain: [-1, 1], yDomain: [-2.2, 2.2],
        xTicks: 5, yTicks: 5,
        xLabel: "相关系数 ρ", yLabel: "条件均值 E(Y|R=r)",
        xFormat: function (v) { return MDM.fmt(v, 1); },
        yFormat: function (v) { return MDM.fmt(v, 1); }
      });
      C.setScales([-1, 1], [-2.2, 2.2]).axes();
      C.hline(0, { color: "var(--line)", width: 1 });
      C.vline(0, { color: "var(--series-3)", dash: "4 4", opacity: 0.8 });
      var n = 121, e1 = [], e0 = [];
      for (var i = 0; i < n; i++) {
        var r = -0.99 + 1.98 * i / (n - 1);
        e1.push([r, C0 * r * sd]);
        e0.push([r, -C0 * r * sd]);
      }
      C.line(e1, { color: "var(--series-1)", width: 2.4 });
      C.line(e0, { color: "var(--series-2)", width: 2.4, dash: "5 3" });
      C.dots([[rho, C0 * rho * sd]], { color: "var(--series-1)", r: 5.5 });
      C.dots([[rho, -C0 * rho * sd]], { color: "var(--series-2)", r: 5.5 });
      C.text(C.x(0) + 5, C.m.top + 6, "MAR：ρ=0，两条线在 0 相交",
        { size: 10, color: "var(--series-3)" });
      C.text(C.x(0.9), C.y(C0 * 0.9 * sd) + 16, "E(Y|R=1)",
        { anchor: "middle", size: 10, color: "var(--series-1)" });
      C.text(C.x(0.9), C.y(-C0 * 0.9 * sd) - 8, "E(Y|R=0)",
        { anchor: "middle", size: 10, color: "var(--series-2)" });
      var slope = rho / (sd * Math.sqrt(1 - rho * rho));
      out.innerHTML = "当前 $\\rho=" + rho.toFixed(2) + "$，$\\sigma=" + sd.toFixed(2) +
        "$：$E(Y\\mid R=1)=" + MDM.fmt(C0 * rho * sd, 3) +
        "$，$E(Y\\mid R=0)=" + MDM.fmt(-C0 * rho * sd, 3) +
        "$；probit 斜率 $\\rho/(\\sigma\\sqrt{1-\\rho^2})=" + MDM.fmt(slope, 3) + "$。" +
        (Math.abs(rho) < 1e-9
          ? " 当前 $\\rho=0$：MAR，观测者与缺失者的条件均值相同。"
          : " 固定这个 $\\rho$ 就等于把观测均值固定在 " + MDM.fmt(C0 * rho * sd, 3) +
            "——缺失假定与观测分布被绑在一起。");
    }
    rIn.addEventListener("input", draw);
    sIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 18.3.5 小结

- $f(y\mid\boldsymbol x)$ 非参数不可识别；
- 参数模型下参数可能可识别，但驱动识别的假定总是主观的：示例 5 靠对 $\mu_0$ 的主观假定，示例 6 靠联合正态；
- 理想的模型应当**把纯粹主观的假定写成不可识别参数**：这样主观与可检验被分开，也自然区分了适合做敏感性分析的模型与不适合的模型。

---

## 18.4 敏感性分析的贝叶斯视角

### 18.4.1 似然的参数化

全数据分布分解为

$$
f(\boldsymbol y,\boldsymbol r\mid\boldsymbol x)
=f(\boldsymbol y_{\mathrm{mis}}\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r,\boldsymbol x)\,f(\boldsymbol y_{\mathrm{obs}},\boldsymbol r\mid\boldsymbol x).
$$

**第一部分叫外推分布**（extrapolation distribution）：由观测数据外推缺失数据的规则。第二部分是观测数据分布，原则上可以由数据批评。

**示例 7（无协变量双变量数据）**。$R=1$ 表示 $Y_2$ 被观测。原书把分解写成

$$
f(y_1,y_2,r)=\underbrace{f(y_2\mid y_1,r=0)^{1-r}}_{\text{外推分布}}\times\underbrace{f(y_1,r=0)^{1-r}f(y_1,y_2,r=1)^{r}}_{\text{观测数据分布}}.
$$

教学补充：这个写法有点绕，展开就三步——

$$
\begin{aligned}
f(y_1,y_2,r)&=f(y_1,y_2,r=0)^{1-r}f(y_1,y_2,r=1)^{r}\\
&=\{f(y_2\mid y_1,r=0)f(y_1,r=0)\}^{1-r}\,f(y_1,y_2,r=1)^r\\
&=f(y_2\mid y_1,r=0)^{1-r}\cdot f(y_1,r=0)^{1-r}f(y_1,y_2,r=1)^{r}.
\end{aligned}
$$

**观察数据分布里含 $f(y_1,r=0)$**——基线 $Y_1$ 在缺失者中的分布是看得见的（基线人人可测）。这一点在下文示例 8 的参数化里会变成 $Y_1\mid R=0\sim N(\mu_0,\sigma_0^2)$，它**可识别**，别和 $Y_2\mid Y_1,R=0$ 混淆。

**示例 8（双变量正态）**。对观测数据分布作参数假定：

$$
Y_1\mid R=0\sim N(\mu_0,\sigma_0^2),\quad
Y_1\mid R=1\sim N(\mu_1,\sigma_1^2),\quad
Y_2\mid Y_1=y_1,R=1\sim N(\alpha_1+\beta_1y_1,\tau_1^2),\quad
R\sim\mathrm{Ber}(\pi).\tag{18.7}
$$

剩下 $f(y_2\mid y_1,r=0)$ 不可识别，需要**用敏感性参数把它连到可识别部分**。

### 18.4.2 敏感性参数：三条件定义

> **定义（敏感性参数）**。全数据模型分解为
> $$p(\boldsymbol y,\boldsymbol r\mid\boldsymbol\theta)=p(\boldsymbol y_{\mathrm{mis}}\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r,\boldsymbol\theta_E)\,p(\boldsymbol y_{\mathrm{obs}},\boldsymbol r\mid\boldsymbol\theta_D),$$
> $\Delta$ 是支撑在 $\mathcal D$ 上的 $d\times1$ 向量，$g:\Theta_D\times\mathcal D\to\Theta_E$，$g(\boldsymbol\theta_D,\Delta)=\boldsymbol\theta_E$。若
> (i) $p(\Delta\mid\boldsymbol\theta_D,\boldsymbol y_{\mathrm{obs}},\boldsymbol r)=p(\Delta\mid\boldsymbol\theta_D)$（不可识别）；
> (ii) $\boldsymbol\theta_D$ 可识别；
> (iii) $g(\boldsymbol\theta_D,\Delta)$ 关于 $\Delta$ 非常数，
> 则 $\Delta$ 是敏感性参数。

三个条件的读法：**(i) 数据对 $\Delta$ 零信息；(ii)+(iii) 固定 $\Delta$ 就把模型补全为可识别模型。** 与 18.3.4 的贝叶斯判据对照：(i) 就是 $p(\Delta\mid\boldsymbol\theta_D,\text{Data})=p(\Delta\mid\boldsymbol\theta_D)$。

**示例 9（位置平移）**。继续示例 8，把不可识别分布相对可识别分布平移：

$$
f_0(y_2\mid y_1)=f_1(y_2-\Delta\mid y_1)=p_1(y_2-\Delta\mid y_1,\alpha_1,\beta_1,\tau_1),
$$

即 $Y_2\mid Y_1=y_1,R=0\sim N(\Delta+\alpha_1+\beta_1y_1,\tau_1^2)$。**注意符号**：原书印刷为 $f_1(y_2+\Delta\mid y_1)$，但按密度平移理解，$f_1(y_2+\Delta)$ 对应的均值是 $-\Delta$，与下文 $g$ 及表 18.5 的 NMAR 方向相反；本讲按 $f_1(y_2-\Delta)$ 使用，见原书问题记录第 5 条。更一般的模式混合设定 $[Y_2\mid Y_1,R=0]\sim N(\alpha_0+\beta_0y_1,\tau_0^2)$ 下，位置平移由下式诱导：

$$
\theta_E=\begin{pmatrix}\alpha_0\\\beta_0\\\tau_0\end{pmatrix}
=\begin{pmatrix}\alpha_1+\Delta\\ \beta_1\\ \tau_1\end{pmatrix}=g(\theta_D,\Delta),\qquad
\theta_D=(\alpha_1,\beta_1,\tau_1,\mu_1,\mu_0,\sigma_1,\sigma_0,\pi),\ \theta_E=(\alpha_0,\beta_0,\tau_0).\tag{18.8}
$$

**这个参数化以 MAR 为中心**：$\Delta=0$ 给出 $f_0=f_1$，即 MAR；$\Delta\neq0$ 是 NMAR。$\Delta$ 满足定义：它不出现在观测似然里（(i)），$\theta_D$ 可识别（(ii)），$g$ 随 $\Delta$ 变化（(iii)）。

**示例 10（指数倾斜，Birmingham, Rotnitzky and Fitzmaurice 2003）**。用

$$
f_0(y_2\mid y_1)=\frac{\exp(\lambda y_2)f_1(y_2\mid y_1)}{K(y_1,\lambda)},\qquad
K(y_1,\lambda)=\int\exp(\lambda y_2)f_1(y_2\mid y_1)\,\mathrm dy_2\tag{18.9}
$$

把不可识别分布连到可识别分布。把 $f_1$ 换成 $N(\alpha_1+\beta_1y_1,\tau_1^2)$，经代数运算（下面 18.A 节给出完整推导）得到

$$
Y_2\mid Y_1=y_1,R=0\ \sim\ N(\lambda\tau_1^2+\alpha_1+\beta_1y_1,\ \tau_1^2),\qquad
g(\theta_D,\lambda)=\begin{pmatrix}\alpha_1+\lambda\tau_1^2\\\beta_1\\\tau_1\end{pmatrix}.
$$

所以 $\lambda$ 与位置平移 $\Delta$ 是**同一族模型**，只是尺度按 $\tau_1^2$ 换算：$\Delta=\lambda\tau_1^2$。倾斜模型的妙处在于它**同时有模式混合与选择模型两种表示**。用贝叶斯法则可得

$$
\operatorname{logit}\{\Pr(R=1\mid Y_1=y_1,Y_2=y_2)\}=\operatorname{logit}(\pi)+\log\{K(y_1,\lambda)\}-\lambda y_2,
$$

即 $\lambda$ 是一个**对数优势比**，刻画 $y_2$ 与缺失概率的关联。教学补充：注意 $K$ 是对 $f_1$ 取的期望，因此也是 $\theta_D$ 的函数——$\lambda$ 的解释要随 $\theta_D$ 走，不能当常数用。

### 18.4.3 先验

先验分解为

$$
p(\Delta,\boldsymbol\theta_E,\boldsymbol\theta_D)=p(\boldsymbol\theta_E\mid\Delta,\boldsymbol\theta_D)\,p(\Delta\mid\boldsymbol\theta_D)\,p(\boldsymbol\theta_D),
$$

其中 $p(\boldsymbol\theta_E\mid\Delta,\boldsymbol\theta_D)=\mathbf 1\{\boldsymbol\theta_E=g(\boldsymbol\theta_D,\Delta)\}$ 只是换元。**关键是 $p(\Delta\mid\boldsymbol\theta_D)$**——它是那些无法被数据批评的假定的全部载体。原书给了四种设定（本讲稍作重排）：

| 设定 | 含义 | 对应原文 |
|---|---|---|
| $p(\Delta\mid\boldsymbol\theta_D)=\delta_0$（点质量） | 绝对确信 MAR；若 $\boldsymbol\theta_D$ 用弥散先验，贝叶斯后验与频率学派 MLE 渐近一致 | 第 1 条 |
| $\Delta\mid\boldsymbol\theta_D\sim N(0,\xi^2)$ | 以 MAR 为中心的信念，$\xi^2$ 是「信念强度」；也可用偏斜先验突出某个偏离方向 | 第 2 条 |
| 由历史数据或专家意见提炼 | 正式纳入推断（第 20 章展开） | 第 3 条 |
| $\Delta\mid\tau_1\sim N(\kappa\tau_1,\tau_1^2)$，$p(\kappa)$ 为超先验 | 以**可识别量**（残差 SD）为尺度校准偏离程度 | 第 4 条 |

第 4 条的完整形式是

$$
p(\Delta\mid\tau_1)=\int\varphi\!\left(\frac{\Delta-\kappa\tau_1}{\tau_1}\right)p(\kappa)\,\mathrm d\kappa,\tag{18.10}
$$

其中 $\varphi$ 是标准正态密度，$p(\kappa)$ 例如 $\mathrm{Unif}(a,b)$。

**两条对偶关系，考试常考：**

1. **频率学派的「固定 $\Delta$ 网格」= 贝叶斯「点质量先验」的敏感性考察。** 若 $\boldsymbol\theta_D$ 先验平坦或足够模糊，固定 $\Delta$ 的 MLE 相当于在 $p(\Delta\mid\boldsymbol\theta_D)$ 上赋点质量的后验。
2. **频率学派的「界 + 不确定区域」= 贝叶斯先验的特例。** 用先验表示缺失分布的不确定性时，贝叶斯能在（可预先设定的）界内对 $\Delta$ 加权；界在哪里的不确定性也能附上先验。

教学补充（为什么第 1 条只是「渐近」等价）：点质量先验下 $\Delta$ 无后验变异，而频率学派的 profile 似然在 $\Delta$ 固定时也不计 $\Delta$ 的不确定性；两者的一致要求 $\boldsymbol\theta_D$ 的先验不引入额外信息，且后验近似正态。有限样本下二者会有差别，差别大小取决于 $\boldsymbol\theta_D$ 先验的弥散程度。

### 18.4.4 小结

- 理想的敏感性参数**代表关于缺失机制的假定**，一般可以 MAR 为中心；
- 先验被分成「数据模型的先验」与「以数据参数为条件的敏感性参数先验」；
- 贝叶斯敏感性 = 对主观成分先验信念的比较；
- 这个框架还能**刻画**随机效应模型、Heckman 选择模型，并判断它们在「分离主观与可检验」上的适用性——这正好回到 18.3.4 注 1–3。

---

## 教学补充 18.A：指数倾斜为什么等于正态位置平移

原书说「经过一些代数运算可以证明」，本讲把运算补全。目标是验证 (18.9) 在 $f_1=N(\alpha_1+\beta_1y_1,\tau_1^2)$ 下给出 $N(\alpha_1+\beta_1y_1+\lambda\tau_1^2,\tau_1^2)$。

记 $\mu_1^*=\alpha_1+\beta_1y_1$，$f_1(y_2)=\frac{1}{\tau_1}\varphi\!\big(\frac{y_2-\mu_1^*}{\tau_1}\big)$。先算归一化常数：

$$
\begin{aligned}
K(y_1,\lambda)&=\int\exp(\lambda y_2)\frac{1}{\tau_1}\varphi\!\Big(\frac{y_2-\mu_1^*}{\tau_1}\Big)\mathrm dy_2
=\mathbb E_{f_1}\big[e^{\lambda Y_2}\big]\\
&=\exp\!\Big(\lambda\mu_1^*+\tfrac12\lambda^2\tau_1^2\Big).
\end{aligned}
$$

正态的矩母函数，一步到位。于是

$$
\begin{aligned}
f_0(y_2)&=\exp(\lambda y_2-\lambda\mu_1^*-\tfrac12\lambda^2\tau_1^2)\,f_1(y_2)\\
&=\frac{1}{\tau_1}\exp\!\Big(\lambda(y_2-\mu_1^*)-\tfrac12\lambda^2\tau_1^2\Big)
\frac{1}{\sqrt{2\pi}}\exp\!\Big(-\frac{(y_2-\mu_1^*)^2}{2\tau_1^2}\Big)\\
&=\frac{1}{\tau_1\sqrt{2\pi}}\exp\!\Big(-\frac{(y_2-\mu_1^*-\lambda\tau_1^2)^2}{2\tau_1^2}\Big),
\end{aligned}
$$

最后一步把指数里的 $-\frac{(y_2-\mu)^2}{2\tau^2}+\lambda(y_2-\mu)-\frac{\lambda^2\tau^2}{2}$ 配方成 $-\frac{(y_2-\mu-\lambda\tau^2)^2}{2\tau^2}$。所以 $f_0=N(\mu_1^*+\lambda\tau_1^2,\tau_1^2)$——**指数倾斜 = 在可识别分布上加一个均值平移，平移量 $\lambda\tau_1^2$**，方差不变。

**这个恒等式有两个后果：**

1. **$\Delta$ 与 $\lambda$ 的换算依赖 $\tau_1$。** 同一个物理意义上的偏离（均值差 $\Delta$），在对数优势比尺度的表述是 $\lambda=\Delta/\tau_1^2$。给 $\Delta$ 定先验与给 $\lambda$ 定先验，形状会完全不同（这也是 18.5.2 节说「尺度选择重要」的原因）。
2. **倾斜模型的选择模型版本里，$\lambda$ 的边界不像 $\Delta$ 那样受限。** 这正是乘性模型比加法模型好用的地方：加法模型要求 $-\mu_1<\Delta<1-\mu_1$，乘性模型 $\lambda\in\mathbb R$ 无界，以 0 为中心「加方差」简单直接。代价是 $\mu$ 成为 $\lambda$ 的非线性函数，先验设定要更小心。

---

## 18.5 实证示例：Commit to Quit 研究

### 18.5.1 概述

CTQ（Commit to Quit）是随机临床试验，以强力监护下运动促进女性戒烟（Marcus et al. 1999）。281 名女性随机分入运动组与对照组，12 周随访，每周评估吸烟状态。

本讲用到的两个结局：**第 12 周戒烟状态**（是／否）、**第 12 周体重**（磅）。缺失率很高：281 人中第 12 周只有 189 人测到吸烟状态、161 人测到体重（无应答率分别 32%、44%）。

**表 18.1（原书表，转录）**

| 治疗 | 第 12 周状态 | 戒烟 | 未戒 | 合计 |
|---|---|---|---:|---:|---:|
| 对照 | 观测 | 30 | 66 | 96 |
| 对照 | 缺失 | ? | ? | 51 |
| 运动 | 观测 | 40 | 53 | 93 |
| 运动 | 缺失 | ? | ? | 41 |

本节**只分析对照组**（$n=147$，观测 96 人，其中戒烟 30 人）。原书的理由是示例够简单，加法模型与乘性模型的对比已足以说明问题；更深入的分析见 Roy, Hogan and Marcus (2008)、Daniels and Hogan (2008)、Liu, Daniels and Marcus (2009)。

### 18.5.2 比例的推断

**目标**：对照组全部人（$n=147$）第 12 周戒烟率 $\mu=E(Y)$。观测到的样本均值 $30/96=.3125$，书中取 .31。

#### 加法模型

$$
Y\mid R=r\sim\mathrm{Ber}(\mu_r),\quad r=0,1;\qquad R\sim\mathrm{Ber}(\pi).
$$

全数据模型（原书用括号把两块标了出来）：

$$
f(y,r\mid\mu_0,\mu_1,\pi)=\underbrace{\pi^r(1-\pi)^{1-r}}_{\text{观测}}\underbrace{\big\{\mu_1^y(1-\mu_1)^{1-y}\big\}^r\big\{\mu_0^y(1-\mu_0)^{1-y}\big\}^{1-r}}_{\text{外推}}.
$$

$\boldsymbol\theta_D=(\mu_1,\pi)$，$\theta_E=\mu_0$。敏感性参数取位置平移

$$
\mu_0=g(\boldsymbol\theta_D,\Delta)=\mu_1+\Delta,
$$

于是 $Y\mid R=0\sim\mathrm{Ber}(\mu_1+\Delta)$，且

$$
\mu=\mu_1+(1-\pi)\Delta.
$$

约束 $0<\mu_0<1$ 给出 $-\mu_1<\Delta<1-\mu_1$。先验取

$$
p(\mu_1,\pi,\Delta)=p(\Delta\mid\mu_1)\,p(\mu_1)\,p(\pi),\qquad \mu_1,\pi\sim\mathrm{Unif}(0,1),
$$

$p(\Delta\mid\mu_1)$ 分三种：

1. $\Delta=0$ 处点质量（MAR）；
2. $\mathrm{Unif}(-\mu_1,1-\mu_1)$，对 $\Delta$ 的一切可能取值等权——**注意它不以 MAR 为中心**；
3. $\mathrm{Unif}(-\mu,0)$，即「缺失者的戒烟率系统性地低于观测者」，在此条件下等权。

（原书写 $\mathrm{Unif}(-\mu,0)$，按上下文应为 $(-\mu_1,0)$；见原书问题记录第 12 条。）

**表 18.2（原书表，转录）**

| $p(\Delta\mid\mu_1)$ | $p(\mu\mid\text{Data})$ 均值 (SD) | 95% CI | $p(\Delta\mid\text{Data})$ 均值 (SD) | 95% CI |
|---|---|---|---|---:|---:|
| $(\Delta=0)$ | .32 (.047) | (.23, .41) | — | — |
| $\mathrm{Unif}(-\mu_1,1-\mu_1)$ | .38 (.106) | (.20, .57) | .18 (.29) | (–.31, .67) |
| $\mathrm{Unif}(-\mu_1,0)$ | .26 (.051) | (.17, .37) | –.16 (.10) | (–.34, –.01) |

**这张表可以完全手工算出来**，三个均值逐个验算（教学补充 18.C 给展开）：

- **MAR 列**：$\Delta=0$ 时 $\mu=\mu_1$，后验是 Beta(31, 67)，均值 $31/98=.316$，SD $\sqrt{31\cdot67/(98^2\cdot99)}=.0467$。$\checkmark$
- **第二行**：$\Delta$ 的后验等于先验 $U(-\mu_1,1-\mu_1)$，条件均值 $(-\mu_1+1-\mu_1)/2=1/2-\mu_1$，故 $E[\Delta]=\frac12-E[\mu_1]=\frac12-.316=.184$。$\mu=\mu_1+(1-\pi)\Delta$ 的均值 $=E[\mu_1]+E[1-\pi]E[\Delta]=.316+.347\times.184=.380$。$\checkmark$
- **第三行**：$\Delta\sim U(-\mu_1,0)$，条件均值 $-\mu_1/2$，$E[\Delta]=-E[\mu_1]/2=-.158$。$E[\mu]=.316+.347\times(-.158)=.261$。$\checkmark$

**为什么 $\mu$ 的 SD 从 .047 跳到 .106？** 因为 $\Delta\mid\mu_1$ 的**条件方差是 $1/12$**（区间 $U(-\mu_1,1-\mu_1)$ 的宽度恒为 1），经 $(1-\pi)$ 传到 $\mu$ 上。第三个先验把 $\Delta$ 压到 $[-\mu_1,0]$，方差小得多，SD 只到 .051——**「收窄假定范围、只保留方向性信念」能大幅省下不确定性**，这是有用的信息，不是缺陷。

图 18.1 的视觉信息（原书图，本讲不复制）：左面板 $\mu$ 的后验在 $U(-\mu_1,1-\mu_1)$ 下**在 .3 与 .5 之间几乎是平的**，说明数据与先验都无法区分这一段；右面板 $\Delta$ 的边际后验 $p(\Delta\mid\text{Data})=\int p(\Delta\mid\mu_1)p(\mu_1\mid\text{Data})\mathrm d\mu_1$ 只在**两端平滑**，而不是硬边界。后一点要特别留心：$\Delta$ 不可识别，但它的**边际**后验仍通过 $\mu_1$ 的后验依赖数据。

#### 乘性模型（logit 尺度）

令 $\mu_r=P(Y=1\mid R=r)$、$\operatorname{logit}(\mu_r)=\alpha_1r+\alpha_0(1-r)$。$\boldsymbol\theta_D=(\alpha_1,\pi)$、$\theta_E=\alpha_0$，引入

$$
\alpha_0=g(\alpha_1,\pi,\lambda)=\alpha_1+\lambda,
\qquad\text{即}\qquad
\operatorname{logit}(\mu_r)=\alpha_1+\lambda(1-r).\tag{18.11}
$$

与加法模型的两点不同：

1. **$\lambda=0$ 仍是 MAR，但 $\lambda$ 无约束**，以 0 为中心加方差很直接；
2. **$\mu$ 是 $\lambda$ 的非线性函数**，先验设定要更小心。

$$
\mu(\alpha_1,\pi,\lambda)=\pi\,\frac{e^{\alpha_1}}{1+e^{\alpha_1}}+(1-\pi)\,\frac{e^{\alpha_1+\lambda}}{1+e^{\alpha_1+\lambda}}=\pi\mu_1(\alpha_1)+(1-\pi)\mu_0(\alpha_1,\lambda).
$$

$\lambda\to-\infty$ 时 $\mu_0\to0$；$\lambda\to\infty$ 时 $\mu_0\to1$。**所以总体均值的界是 $[\pi\mu_1,\ 1-\pi(1-\mu_1)]$**——这就是 (18.5)。教学补充：把这个式子与 (18.5) 逐项对照，$\pi\mu_1$ 对应下界、$1-\pi(1-\mu_1)$ 对应上界，说明**频率学派的界在贝叶斯语言里就是「把 $\lambda$ 推到 $\pm\infty$ 的点质量先验」**。原书 18.5.2 节末尾正是这么说的。

先验 $p(\alpha_1,\pi,\lambda)=p(\lambda)p(\pi)p(\alpha_1)$，$\pi\sim U(0,1)$、$\alpha_1\sim N(0,10^6)$（弥散但正常）。$\lambda$ 用三类：点质量、以 0 为中心、偏离 0 中心。

**点质量先验。** 表 18.3 前两行：MAR（$\lambda=0$）给 .32/.046——与加法模型 $\Delta=0$ 一致（教学补充：两边都归结为「$\mu=\mu_1$ 的后验」，$\mu_1$ 的后验在 logit 尺度平坦时与 Beta 尺度几乎相同，仅因变换的 Jacobian 有微小差别）。$\lambda=-1$ 给 .26/.040，$\lambda=-10$ 给 .21/.033。

**为什么 $\lambda=-10$ 的 SD 反而更小？** 原书点破了：$\lambda=-10$ 实际上是把 $\mu_0$ 的先验点质量放在 0，**假定缺失结局零变异**。这不是信息更多，而是假定更极端——把一整个自由度杀掉了。

**原书图 18.2 的关键读数**：$\mu$ 的后验均值在 $\lambda\approx-4$ 处到达**下渐近线**。所以 $\lambda<-4$ 的点质量先验与「$\mu_0=0$」等价，再往负走不产生新信息。这给校准先验一个实用判据：**先画点质量曲线，找到渐近线，再决定正态先验的方差该多大**。

**以 MAR 为中心的正态先验。** 表 18.3 第 2–5 行：$N(0,1),N(0,2^2),N(0,3^2),N(0,10^2)$ 的 $\mu$ 后验 SD 依次 .081/.115/.133/.164，均值都接近 .32。**方差越大，均值越向 .37 偏、SD 越大**——因为大方差把先验质量推向 $\mu_0$ 的边界（见下）。

**原书图 18.3 的机制（本讲用数据重绘于图 18.3）**。$\mu_0=e^{\alpha_1+\lambda}/(1+e^{\alpha_1+\lambda})$，$\alpha_1$ 的 MLE 是 $\widehat\alpha_1=\operatorname{logit}(.32)=-.75$（原书此处误写为 $\alpha_0$，见问题记录第 4 条）。给定 $\widehat\alpha_1$，$\lambda$ 的先验通过 S 形变换诱导出 $\mu_0$ 的**条件先验** $p(\mu_0\mid\widehat\alpha_1)$。原书用 $10^6$ 次模拟抽样画这个变换：

- $\lambda\sim N(0,1)$：$\mu_0$ 集中在 .32 附近；
- $\lambda\sim N(0,4)$：分布变宽；
- $\lambda\sim N(0,100)$：**先验质量堆到 $\mu_0=0$ 与 $\mu_0=1$ 两端**，$\mu$ 的后验变成**双峰**，两个众数靠近频率学派的界 $\widehat\pi\widehat\mu_1=.21$ 与 $1-\widehat\pi(1-\widehat\mu_1)=.56$。

教学补充（这条直觉要建立）：**logit 尺度的「平坦」不等于概率尺度的「平坦」**。$\lambda$ 上方差 $\to\infty$ 时，$\mu_0$ 上先验质量被压到 0 和 1 两个点上，等价于「缺失者要么全戒烟、要么全不戒烟」。所以「给 $\lambda$ 一个很大的方差」**不是**无害的默认选择，它是强假定。

**表示 NMAR 的先验。** 半正态 $\lambda\sim N(0,3^2)$、$\lambda<0$：原书表 18.3 后半部分，均值在 .24–.27、SD 在 .049–.050。**在不同方差下几乎不变**——这说明在「缺失者戒烟率更低」这一**类**机制内部，推断对先验形状相对不敏感。对比 MAR 列 SD 从 .046 涨到 .164，可见**不确定性主要来自「偏离 MAR 多少」，而不是「偏离的方向长什么样」**。

#### 与频率学派界的比较

原书用 Vansteelandt et al. (2006) 4.1 节的方法：界的估计值 $[.21,.56]$，用正态单侧临界值扩展得到 95% 不确定区域 $[.15,.62]$。

**这个不确定区域与 $\lambda\sim N(0,10^2)$ 的 95% 后验区间紧密吻合**（原书图 18.3 左下）。原书的解释很到位：$\lambda$ 的「平坦」先验在 $\mu_0=0$ 与 $\mu_0=1$ 两点上均等分散质量；**只要先验在 $(0,1)$ 内部给 $\mu_0$ 分了一点质量，贝叶斯可信区间就会比频率学派不确定区域窄**。也就是说：频率学派的界相当于「把全部先验质量放在极端」的那一个贝叶斯特例。

**这句话值得抄下来**：界不是「无假定」，它是「一个特定的、极端的先验」。


### 交互演示 图 18.3　CTQ 戒烟率的后验：先验怎样改变结论

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 18.3　CTQ 对照组戒烟率 $\mu$ 的后验（本讲按表 18.1 重绘）</p>
    <p class="viz-sub">数据取表 18.1 对照组：$n=147$，观测 96，戒烟 30，缺失 51。密度由本讲 R 脚本的 40 万次精确／网格后验抽样做核密度估计并归一化；下图是点质量先验 $\lambda$ 从 $-10$ 到 $10$ 时 $\mu$ 的后验均值与 95% 区间（对应原书图 18.2 的读数）。本图不是原书图 18.3 的复制。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f183-prior">$\lambda$ 的先验</label>
        <select id="f183-prior">
          <option value="pm0">点质量 λ=0（MAR）</option>
          <option value="pm1">点质量 λ=−1（NMAR）</option>
          <option value="n3">N(0, 3²)（以 MAR 为中心）</option>
          <option value="hn3">半正态 N(0, 3²)，λ&lt;0</option>
          <option value="pm10">点质量 λ=−10（≈ μ0=0）</option>
        </select>
      </div>
    </div>
    <div id="f183"></div>
    <div id="f183b"></div>
    <div class="viz-readout" id="f183-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>后验密度 $p(\mu\mid\text{Data})$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>点质量先验下的后验均值与 95% 区间</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>当前点质量位置</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f183");
    var host2 = document.getElementById("f183b");
    if (!host || !host2 || !window.MDM) return;
    var sel = document.getElementById("f183-prior");
    var out = document.getElementById("f183-out");
    var MU = [0.0200, 0.0296, 0.0392, 0.0488, 0.0584, 0.0680, 0.0776, 0.0872, 0.0968, 0.1064, 0.1160, 0.1256, 0.1352, 0.1448, 0.1544, 0.1640, 0.1736, 0.1832, 0.1928, 0.2024, 0.2120, 0.2216, 0.2312, 0.2408, 0.2504, 0.2600, 0.2696, 0.2792, 0.2888, 0.2984, 0.3080, 0.3176, 0.3272, 0.3368, 0.3464, 0.3560, 0.3656, 0.3752, 0.3848, 0.3944, 0.4040, 0.4136, 0.4232, 0.4328, 0.4424, 0.4520, 0.4616, 0.4712, 0.4808, 0.4904, 0.5000, 0.5096, 0.5192, 0.5288, 0.5384, 0.5480, 0.5576, 0.5672, 0.5768, 0.5864, 0.5960, 0.6056, 0.6152, 0.6248, 0.6344, 0.6440, 0.6536, 0.6632, 0.6728, 0.6824, 0.6920, 0.7016, 0.7112, 0.7208, 0.7304, 0.7400, 0.7496, 0.7592, 0.7688, 0.7784, 0.7880, 0.7976, 0.8072, 0.8168, 0.8264, 0.8360, 0.8456, 0.8552, 0.8648, 0.8744, 0.8840, 0.8936, 0.9032, 0.9128, 0.9224, 0.9320, 0.9416, 0.9512, 0.9608, 0.9704, 0.9800];
    var D = { pm0: [0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0004, 0.0009, 0.0025, 0.0059, 0.0143, 0.0301, 0.0548, 0.0947, 0.1530, 0.2326, 0.3324, 0.4453, 0.5755, 0.7020, 0.8231, 0.9210, 0.9775, 1.0000, 0.9831, 0.9313, 0.8379, 0.7293, 0.6248, 0.5058, 0.3961, 0.3080, 0.2256, 0.1644, 0.1125, 0.0740, 0.0484, 0.0316, 0.0175, 0.0104, 0.0066, 0.0040, 0.0018, 0.0009, 0.0004, 0.0001, 0.0000, 0.0000, 0.0001, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000], pm1: [0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0001, 0.0007, 0.0017, 0.0053, 0.0149, 0.0355, 0.0746, 0.1367, 0.2245, 0.3480, 0.4868, 0.6456, 0.7930, 0.9127, 0.9852, 1.0000, 0.9758, 0.8852, 0.7719, 0.6512, 0.5081, 0.3905, 0.2869, 0.2055, 0.1392, 0.0897, 0.0565, 0.0352, 0.0193, 0.0109, 0.0060, 0.0034, 0.0014, 0.0007, 0.0004, 0.0002, 0.0000, 0.0000, 0.0001, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000], n3: [0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0001, 0.0008, 0.0031, 0.0085, 0.0248, 0.0587, 0.1223, 0.2229, 0.3526, 0.5139, 0.6756, 0.8170, 0.9285, 0.9936, 1.0000, 0.9746, 0.9146, 0.8184, 0.7364, 0.6617, 0.5955, 0.5297, 0.4858, 0.4497, 0.4277, 0.4026, 0.3859, 0.3730, 0.3658, 0.3641, 0.3604, 0.3518, 0.3456, 0.3450, 0.3538, 0.3560, 0.3675, 0.3788, 0.3924, 0.4151, 0.4378, 0.4572, 0.4755, 0.4976, 0.5162, 0.5319, 0.5178, 0.4927, 0.4541, 0.4007, 0.3409, 0.2903, 0.2254, 0.1667, 0.1185, 0.0818, 0.0531, 0.0328, 0.0177, 0.0101, 0.0050, 0.0024, 0.0018, 0.0006, 0.0001, 0.0001, 0.0001, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000], hn3: [0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0001, 0.0007, 0.0026, 0.0082, 0.0241, 0.0594, 0.1207, 0.2177, 0.3478, 0.5119, 0.6758, 0.8259, 0.9315, 0.9904, 1.0000, 0.9534, 0.8831, 0.7841, 0.6813, 0.5851, 0.4970, 0.4140, 0.3382, 0.2750, 0.2201, 0.1750, 0.1358, 0.1027, 0.0773, 0.0545, 0.0384, 0.0274, 0.0177, 0.0113, 0.0075, 0.0053, 0.0028, 0.0015, 0.0009, 0.0006, 0.0004, 0.0001, 0.0001, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000], pm10: [0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0002, 0.0013, 0.0046, 0.0154, 0.0459, 0.1091, 0.2074, 0.3549, 0.5404, 0.7339, 0.8937, 0.9848, 1.0000, 0.9369, 0.8168, 0.6550, 0.4947, 0.3476, 0.2338, 0.1505, 0.0875, 0.0489, 0.0273, 0.0130, 0.0056, 0.0029, 0.0014, 0.0004, 0.0003, 0.0001, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000, 0.0000] };
    var LAM = [-10.00, -9.75, -9.50, -9.25, -9.00, -8.75, -8.50, -8.25, -8.00, -7.75, -7.50, -7.25, -7.00, -6.75, -6.50, -6.25, -6.00, -5.75, -5.50, -5.25, -5.00, -4.75, -4.50, -4.25, -4.00, -3.75, -3.50, -3.25, -3.00, -2.75, -2.50, -2.25, -2.00, -1.75, -1.50, -1.25, -1.00, -0.75, -0.50, -0.25, 0.00, 0.25, 0.50, 0.75, 1.00, 1.25, 1.50, 1.75, 2.00, 2.25, 2.50, 2.75, 3.00, 3.25, 3.50, 3.75, 4.00, 4.25, 4.50, 4.75, 5.00, 5.25, 5.50, 5.75, 6.00, 6.25, 6.50, 6.75, 7.00, 7.25, 7.50, 7.75, 8.00, 8.25, 8.50, 8.75, 9.00, 9.25, 9.50, 9.75, 10.00];
    var LMEAN = [0.2034, 0.2034, 0.2034, 0.2034, 0.2034, 0.2034, 0.2034, 0.2035, 0.2035, 0.2035, 0.2035, 0.2035, 0.2036, 0.2036, 0.2037, 0.2037, 0.2038, 0.2039, 0.2041, 0.2043, 0.2045, 0.2048, 0.2052, 0.2057, 0.2063, 0.2072, 0.2082, 0.2095, 0.2112, 0.2134, 0.2161, 0.2196, 0.2239, 0.2292, 0.2359, 0.2440, 0.2538, 0.2654, 0.2791, 0.2948, 0.3125, 0.3318, 0.3524, 0.3738, 0.3953, 0.4163, 0.4362, 0.4545, 0.4710, 0.4854, 0.4979, 0.5084, 0.5171, 0.5243, 0.5301, 0.5348, 0.5385, 0.5415, 0.5439, 0.5457, 0.5472, 0.5483, 0.5492, 0.5499, 0.5505, 0.5509, 0.5513, 0.5515, 0.5517, 0.5519, 0.5520, 0.5521, 0.5522, 0.5522, 0.5523, 0.5523, 0.5524, 0.5524, 0.5524, 0.5524, 0.5524], LLO = [0.1425, 0.1425, 0.1425, 0.1425, 0.1425, 0.1425, 0.1425, 0.1425, 0.1425, 0.1425, 0.1425, 0.1426, 0.1426, 0.1426, 0.1427, 0.1427, 0.1428, 0.1428, 0.1429, 0.1431, 0.1432, 0.1434, 0.1437, 0.1441, 0.1445, 0.1451, 0.1458, 0.1467, 0.1479, 0.1494, 0.1513, 0.1538, 0.1568, 0.1606, 0.1654, 0.1713, 0.1784, 0.1871, 0.1975, 0.2098, 0.2240, 0.2401, 0.2581, 0.2775, 0.2978, 0.3187, 0.3392, 0.3588, 0.3769, 0.3932, 0.4076, 0.4199, 0.4303, 0.4388, 0.4456, 0.4512, 0.4557, 0.4593, 0.4621, 0.4643, 0.4660, 0.4674, 0.4685, 0.4693, 0.4700, 0.4705, 0.4709, 0.4712, 0.4714, 0.4716, 0.4717, 0.4719, 0.4720, 0.4720, 0.4721, 0.4721, 0.4722, 0.4722, 0.4722, 0.4722, 0.4722], LHI = [0.2720, 0.2720, 0.2720, 0.2720, 0.2720, 0.2720, 0.2721, 0.2721, 0.2721, 0.2721, 0.2721, 0.2722, 0.2722, 0.2723, 0.2724, 0.2724, 0.2726, 0.2727, 0.2729, 0.2732, 0.2735, 0.2739, 0.2744, 0.2751, 0.2760, 0.2770, 0.2784, 0.2802, 0.2824, 0.2853, 0.2889, 0.2935, 0.2993, 0.3064, 0.3150, 0.3255, 0.3380, 0.3526, 0.3693, 0.3881, 0.4085, 0.4302, 0.4523, 0.4743, 0.4954, 0.5154, 0.5336, 0.5499, 0.5642, 0.5766, 0.5871, 0.5958, 0.6030, 0.6089, 0.6136, 0.6174, 0.6205, 0.6230, 0.6249, 0.6264, 0.6277, 0.6286, 0.6294, 0.6299, 0.6304, 0.6307, 0.6310, 0.6312, 0.6314, 0.6315, 0.6316, 0.6317, 0.6317, 0.6318, 0.6318, 0.6318, 0.6319, 0.6319, 0.6319, 0.6319, 0.6319];
    var SUM = {
      pm0:  { m: 0.31,  sd: 0.047, lo: 0.22, hi: 0.41, tag: "MAR" },
      pm1:  { m: 0.25,  sd: 0.041, lo: 0.18, hi: 0.34, tag: "NMAR" },
      n3:   { m: 0.35,  sd: 0.133, lo: 0.16, hi: 0.59, tag: "MAR-centered" },
      hn3:  { m: 0.23,  sd: 0.049, lo: 0.15, hi: 0.35, tag: "NMAR half-normal" },
      pm10: { m: 0.20,  sd: 0.033, lo: 0.14, hi: 0.27, tag: "μ0≈0" }
    };
    var LAMMARK = { pm0: 0, pm1: -1, pm10: -10 };

    function draw() {
      var key = sel.value, s = SUM[key];
      host.innerHTML = ""; host2.innerHTML = "";
      var C = new MDM.Chart(host, {
        height: 300, margin: { top: 20, right: 24, bottom: 44, left: 64 },
        xDomain: [0, 1], yDomain: [0, 1.06],
        xTicks: 6, yTicks: 4,
        xLabel: "戒烟率 μ", yLabel: "后验密度（归一化）",
        xFormat: function (v) { return MDM.fmt(v, 1); },
        yFormat: function (v) { return MDM.fmt(v, 1); }
      });
      C.setScales([0, 1], [0, 1.06]).axes();
      var pts = [];
      for (var i = 0; i < MU.length; i++) pts.push([MU[i], D[key][i]]);
      C.area(pts, { color: "var(--series-1)", opacity: 0.12 });
      C.line(pts, { color: "var(--series-1)", width: 2.6 });
      C.vline(s.m, { color: "var(--series-1)", dash: "3 3", opacity: 0.55 });
      C.text(C.x(s.m) + 4, C.m.top + 12, "均值 " + MDM.fmt(s.m, 2),
        { size: 10, color: "var(--series-1)", mono: true });

      var C2 = new MDM.Chart(host2, {
        height: 280, margin: { top: 18, right: 24, bottom: 44, left: 64 },
        xDomain: [-10, 10], yDomain: [0.1, 0.7],
        xTicks: 6, yTicks: 4,
        xLabel: "λ 的点质量位置", yLabel: "μ 的后验均值",
        xFormat: function (v) { return MDM.fmt(v, 0); },
        yFormat: function (v) { return MDM.fmt(v, 2); }
      });
      C2.setScales([-10, 10], [0.1, 0.7]).axes();
      var up = [], lo = [], mid = [];
      for (var j = 0; j < LAM.length; j++) {
        mid.push([LAM[j], LMEAN[j]]);
        up.push([LAM[j], LHI[j]]);
        lo.push([LAM[j], LLO[j]]);
      }
      C2.line(up, { color: "var(--series-3)", width: 1.1, dash: "4 3", opacity: 0.6 });
      C2.line(lo, { color: "var(--series-3)", width: 1.1, dash: "4 3", opacity: 0.6 });
      C2.line(mid, { color: "var(--series-3)", width: 2.2 });
      C2.vline(-4, { color: "var(--ink-3)", dash: "2 3", opacity: 0.7 });
      C2.text(C2.x(-4) + 4, C2.m.top + 6, "λ≈−4：下渐近线",
        { size: 9, color: "var(--ink-3)" });
      if (LAMMARK[key] !== undefined) {
        C2.vline(LAMMARK[key], { color: "var(--series-2)", dash: "5 3", width: 1.6 });
        C2.text(C2.x(LAMMARK[key]) + 4, C2.m.top + 22,
          "当前 λ=" + LAMMARK[key], { size: 10, color: "var(--series-2)" });
      }
      out.innerHTML = "当前先验为 <strong>" + s.tag + "</strong>：$p(\\mu\\mid\\text{Data})$ 的均值 " +
        MDM.fmt(s.m, 2) + "、SD " + MDM.fmt(s.sd, 3) + "、95% 区间 $[" +
        MDM.fmt(s.lo, 2) + ", " + MDM.fmt(s.hi, 2) + "]$。" +
        (key === "pm0"
          ? " MAR 参照：与加法模型 $\\Delta=0$ 的 .32 一致（差 .01 来自 logit 尺度与近似平坦先验）。"
          : key === "pm10"
            ? " $\\lambda=-10$ 实际上把 $\\mu_0$ 的先验点质量放在 0：SD 更小不是信息更多，而是假定更极端。"
            : key === "n3"
              ? " 方差越大，先验质量越被推向 $\\mu_0=0$ 与 $1$，后验收敛到频率学派的界 $[.21,.56]$。"
              : " 在「缺失者戒烟率更低」这一机制类内部，不同半正态先验给出的推断相当接近。");
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 18.5.3 连续双变量分布：第 12 周体重

**表 18.4（原书表，转录）**，$Y_1$ 基线体重、$Y_2$ 第 12 周体重，表值为样本均值（样本 SD）：

| 治疗 | 状态 | $n$ | $Y_1$ | $Y_2$ | $Y_2-Y_1$ | $\mathrm{SD}(Y_2\mid Y_1)$ | $\mathrm{Corr}(Y_1,Y_2)$ |
|---|---|---:|---:|---:|---:|---:|---:|
| 对照 | 观测 | 81 | 144 (28) | 148 (30) | 3.5 (5.1) | 4.9 | .98 |
| 对照 | 缺失 | 64 | 144 (31) | | | | |
| 运动 | 观测 | 80 | 151 (32) | 155 (34) | 4.3 (6.3) | 6.2 | .98 |
| 运动 | 缺失 | 52 | 152 (30) | | | | |
| 合计 | | | 148 (30) | | | | |

模型是示例 9 位置平移的版本：

$$
\begin{aligned}
Y_2\mid Y_1=y_1,Z=z,R=r&\sim N\{\mu_{zr}(y_1),\sigma_{zr}^2\},\\
Y_1\mid Z=z,R=r&\sim N(\eta,\tau^2),\\
R\mid Z=z&\sim\mathrm{Ber}(\pi_z),
\end{aligned}\tag{18.12}
$$

条件均值用线性模型 $\mu_{zr}(y_1)=\alpha_{zr}+\beta_{zr}(y_1-\bar y_0)$。**注意 $Y_1$ 的分布跨治疗组与缺失模式共用**（$\eta,\tau^2$ 无下标 $z,r$）——这是原书的建模选择，理由在下面「标准化」处。

$$
\boldsymbol\theta_D=\{(\pi_z,\eta,\tau,\alpha_{z1},\beta_{z1},\sigma_{z1}):z=0,1\},\qquad
\boldsymbol\theta_E=\{(\alpha_{z0},\beta_{z0},\sigma_{z0}):z=0,1\}.
$$

敏感性参数定义（式 18.13）：

$$
\Delta_z(y_1)=E(Y_2\mid Y_1=y_1,Z=z,R=1)-E(Y_2\mid Y_1=y_1,Z=z,R=0).\tag{18.13}
$$

**用文字说**：在基线体重同为 $y_1$ 的人内部，$Y_2$ 的均值在「测到了」与「没测到」两类人之间差多少。这是一个**条件**均值差，不是边际差。

**方向提醒（本讲按 $g$ 的方向使用）**：原书式 (18.13) 按「观测 $-$ 缺失」定义，但紧随的 $g$ 取 $\alpha_{z0}=\alpha_{z1}+\Delta_z$，这要求 $\Delta_z=E(\text{缺失})-E(\text{观测})$。表 18.5 的 NMAR 先验 $\Delta_z>0$ 使缺失者体重更高，也支持后一方向。本讲按 $\Delta_z=E(Y_2\mid R=0)-E(Y_2\mid R=1)$ 使用，见原书问题记录第 2 条。

变换 $g$：

$$
\begin{pmatrix}\alpha_{z0}\\\beta_{z0}\\\sigma_{z0}\end{pmatrix}
=\begin{pmatrix}\alpha_{z1}+\Delta_z\\ \beta_{z1}\\ \sigma_{z1}\end{pmatrix}=g(\boldsymbol\theta_D,\Delta),
$$

把 $10\times1$ 的 $\boldsymbol\theta_D$ 映成 $6\times1$ 的 $\boldsymbol\theta_E$。

**标准化与两个简化：**

$$
E(Y_2\mid Z=z)=\sum_{r=0}^1\Pr(R=r\mid Z=z)\int\mu_{zr}(y_1)\,f(y_1)\,\mathrm dy_1=\pi_z\alpha_{z1}+(1-\pi_z)(\alpha_{z1}+\Delta_z).
$$

（这一步用了 $\beta_{z0}=\beta_{z1}$，所以 $\int\beta_{z1}(y_1-\bar y_0)f(y_1)\mathrm dy_1=0$ 自动消失。教学补充：原书写的第一个等号用 $\Pr(R=1\mid Z=z)$ 乘第二项，从上下文应为 $\Pr(R=0\mid Z=z)$；见原书问题记录第 13 条。）

两个简化：

- **令 $\beta_{0z}=\beta_{1z}$**：$\Delta_z$ 不再依赖 $y_1$；
- **把 $\mu_{zr}$ 在 $\bar y_0$ 处中心化**：消除对 $f(y_1)$ 参数的依赖。

于是 $\Delta_z$ 只是一个数（每组一个），可以按**残差 SD** $\sigma_{z1}=\mathrm{SD}(Y_2\mid Y_1,Z=z,R=1)$ 来校准——「与 $Y_2$ 同尺度，但已扣掉 $Y_1$ 解释的变异」。

**先验**：$p(\Delta_0\mid\boldsymbol\theta_D)p(\Delta_1\mid\boldsymbol\theta_D)p(\boldsymbol\theta_D)$，其中 $p(\Delta_z\mid\boldsymbol\theta_D)=p(\Delta_z\mid\sigma_{1z})$（原书下标 $\sigma_{1z}$ 即 $\sigma_{z1}$）。$\boldsymbol\theta_D$ 各分量独立：回归参数 $N(0,10^6)$、方差分量 $U(0,100)$、比例 $U(0,1)$。

三组以 MAR 为中心的先验（均值偏离均为 $\sigma_1$）：

1. $\Delta\mid\sigma_1\sim U(-2\sigma_1,2\sigma_1)$：允许缺失者与观测者的均值差至多 2 个残差 SD；
2. $\Delta\mid\kappa,\sigma_1\sim U(-\kappa\sigma_1,\kappa\sigma_1)$，$\kappa\mid\sigma_1\sim N(0,2\pi)$ 且取 $\kappa>0$，方差选得使 $E(|\kappa|)=2$；
3. $\Delta\mid\sigma_1\sim N(0,\tfrac12\pi\sigma_1^2)$，方差选得使 $E(|\Delta|\mid\sigma_1)=\sigma_1$。

（这里的 $\pi$ 是常数 3.14159，不是缺失比例——原书专门提醒过，**读这一节时千万别混**。）

三组 NMAR 对应版本：(i) $U(0,2\sigma_1)$；(ii) $U(0,\kappa\sigma_1)$ 配同一 $\kappa$ 先验；(iii) 半正态 $N(0,\tfrac12\pi\sigma_1^2)$ 且 $\Delta>0$。三者的均值都是 $\sigma_1$。

教学补充（为什么要 $\kappa>0$）：原书写 $\kappa\mid\sigma_1\sim N(0,2\pi)$ 同时要求 $E(|\kappa|)=2$。若 $\kappa$ 可取负，「边界宽度」$-\kappa\sigma_1$ 会变负，区间翻转。原书表 18.5 与图 18.5 的标注里用 $(\kappa>0)$ 或 $|\kappa|$，本讲采用**半正态** $\kappa$：这样 $E|\kappa|=\sqrt{2\cdot2\pi/\pi}=2$ **自动成立**——方差 $2\pi$ 正是为此选的。这是个漂亮的巧合，值得记。

**表 18.5（原书表，转录）**

| $\Delta_z$ 先验 | $E(Y_2\mid Z=1)$ | $E(Y_2\mid Z=0)$ | $\gamma$ |
|---|---:|---:|---:|
| MAR（$\Delta_z=0$） | 151.3 (.55) | 151.8 (.70) | .51 (.89) |
| $U(-2,2)$〔原文如此〕 | 151.3 (2.6) | 151.8 (3.0) | .44 (3.9) |
| $U(-\kappa\sigma_{1z},\kappa\sigma_{1z})$，$\kappa\sim N(0,2\pi)$，$\kappa>0$ | 151.3 (3.3) | 151.8 (3.8) | .52 (5.0) |
| $N(0,\tfrac12\pi\sigma_{1z}^2)$ | 151.3 (2.9) | 151.9 (3.2) | .60 (4.3) |
| NMAR $U(0,2)$ | 153.5 (1.4) | 153.8 (1.4) | .25 (2.0) |
| NMAR $U(0,\kappa\sigma_{1z})$，$\kappa\sim N(0,2\pi)$，$\kappa>0$ | 153.5 (2.4) | 153.8 (2.2) | .28 (2.4) |
| NMAR $N(0,\tfrac12\pi\sigma_{1z}^2)$，$\Delta_z>0$ | 153.5 (1.8) | 154.3 (2.1) | .81 (2.7) |

四个要点（原书结论 + 本讲复算）：

1. **治疗效应 $\gamma$ 的 SD 被放大 4–6 倍**（.89 → 3.9–5.0）。教学补充 18.D 用表 18.4 的 $\pi_z,\sigma_{z1}$ 做了纯先验诱导方差的核算，得到的放大倍数是 3.8–4.7 倍，再加上抽样变异恰好落在 4–6 倍区间。
2. **NMAR 使 $Y_2$ 的均值向上调整**（151.3 → 153.5），**但对 $\gamma$ 影响很小**（.51 → .25–.81，区间大体重叠）。原书的解释：两个治疗组中，$Y_1$ 在 $Y_2$ 可观测者与缺失者之间都相近（144/144、151/152），所以组间差异不受缺失机制选择的主导。
3. **「加入界的不确定性」的效果**：比较 $U(-2\sigma,2\sigma)$ 与 $U(-\kappa\sigma,\kappa\sigma)$ 两行，$\gamma$ 的 SD 从 3.9 涨到 5.0。原书据此指出：这种先验容许「退出者体重平均比完成者高至多 40 磅」，在 12 周研究里**过于极端**，应调整。
4. **表的门道**：$U(-2,2)$ 若按字面理解（$[-2,2]$ 磅），SD 应约为 1.15，与表中的 3.0 不符；按 $U(-2\sigma_{1z},2\sigma_{1z})$ 理解则吻合（$2\times4.9/\sqrt3=5.66$）。见问题记录。

图 18.5 的读法（原书图；本讲图 18.3 用可交互的密度与点质量曲线重绘同类逻辑）：每一行一组先验，列依次是 $\Delta_0$ 的 MAR 先验后验、$\Delta_0$ 的 NMAR 先验后验、$E(Y_2\mid Z=0)$、$\gamma$。**底部须状短线**（rug）是 MAR 点质量下后验抽样的位置，用来对照「放宽先验后后验移动了多少」。

### 18.5.4 小结

两个例子演示了三件事：模型参数化、先验构造、先验选择对后验的影响。

- 比例例子说明**尺度选择**的重要性：logit 尺度的弥散 ≠ 概率尺度的弥散；
- 连续例子说明**敏感性参数取合适边界**的重要性，以及怎么校准边界、怎么给边界加不确定性；
- 两者共同的结论：先验让分析师能做出**符合情境**的假定（如退出者更可能吸烟），同时保留对机制具体取值的相当程度不确定性。

---

## 教学补充 18.C：表 18.2 的完整手工推导

这一节把 18.5.2 的三个后验均值从头算一遍，供做练习 18.5 时核对。关键是三块，缺一不可。

**第一块：$\mu_1$ 的后验。** 观测 96 人、戒烟 30 人，二项似然 $\mu_1^{30}(1-\mu_1)^{66}$，先验 $U(0,1)$，后验 Beta(31, 67)。均值与方差：

$$
E[\mu_1]=\frac{31}{98}=.3163,\qquad
\mathrm{Var}[\mu_1]=\frac{31\cdot67}{98^2\cdot99}=.002186,\qquad \mathrm{SD}=.0468.
$$

这解释了表 18.2 第一行 .32（.047）。

**第二块：$\pi$ 的后验。** 147 人里 96 人观测、51 人缺失，后验 Beta(97, 52)：

$$
E[\pi]=\frac{97}{149}=.6510,\qquad E[1-\pi]=\frac{52}{149}=.3490.
$$

**第三块：$\Delta$ 的后验。** 因为 $\Delta$ 只进入外推部分，观测似然不含 $\Delta$，所以 $p(\Delta\mid\mu_1,\text{Data})=p(\Delta\mid\mu_1)$。**这一步是全部计算的枢纽**：$\Delta$ 的边际后验是「条件先验对 $\mu_1$ 后验的混合」：

$$
p(\Delta\mid\text{Data})=\int p(\Delta\mid\mu_1)\,p(\mu_1\mid\text{Data})\,\mathrm d\mu_1.
$$

三种先验下，$\Delta$ 的条件期望分别是 $0$、$\tfrac12-\mu_1$、$-\mu_1/2$；对 $\mu_1$ 取期望（用 $E[\mu_1]=.3163$）：

| 先验 | $E[\Delta\mid\mu_1]$ | $E[\Delta]$ |
|---|---:|---:|
| $\Delta=0$ | 0 | 0 |
| $U(-\mu_1,1-\mu_1)$ | $\tfrac12-\mu_1$ | $-.3163+.5=.1837$ |
| $U(-\mu_1,0)$ | $-\mu_1/2$ | $-.1581$ |

**这里有个微妙点。** $\Delta$ 与 $\mu_1$ 在联合后验中**不独立**（$\Delta$ 的条件分布依赖 $\mu_1$），但计算 $E[\mu]$ 时用到的是 $E[(1-\pi)\Delta]$。若 $\pi$ 与 $(\mu_1,\Delta)$ 独立（先验 $p(\pi)\perp p(\mu_1,\Delta)$ 且似然可分解——这里确实可分解，$\pi$ 只由「观测/缺失」计数识别），则

$$
E[\mu]=E[\mu_1]+E[1-\pi]\,E[\Delta].\qquad(\star)
$$

于是三行分别是

$$
.3163+.3490\times0=.316,\qquad
.3163+.3490\times.1837=.380,\qquad
.3163+.3490\times(-.1581)=.261.
$$

与表 18.2 的 .32 / .38 / .26 逐位一致。

**方差为什么这样大（第二行）？** 展开 $\mu=\mu_1+(1-\pi)\Delta$ 的方差：

$$
\mathrm{Var}[\mu]=\mathrm{Var}[\mu_1]+E[(1-\pi)^2]\,\mathrm{Var}[\Delta]+E[\Delta]^2\,\mathrm{Var}[1-\pi],
$$

这里要把三项都算对。关键的一步是：$\Delta\mid\mu_1\sim U(-\mu_1,1-\mu_1)$ 的**区间宽度恒为 1**，所以条件方差是 $1/12$，而**不是** $(1-\mu_1)^2/12$（这是本讲初稿踩过的坑）。于是

$$
\mathrm{Var}[\Delta]=\tfrac1{12}+\mathrm{Var}[\mu_1]=.0833+.0022=.0855.
$$

又 $\mathrm{Cov}(\Delta,\mu_1)=-\mathrm{Var}[\mu_1]=-.0022$（因为 $E[\Delta\mid\mu_1]=1/2-\mu_1$），而 $\pi$ 与 $(\mu_1,\Delta)$ 独立，故 $\mathrm{Cov}\big((1-\pi)\Delta,\mu_1\big)=.349\times(-.0022)=-.00076$。代入：

$$
\mathrm{Var}[\mu]=.0022+.1233\times.0855+.0338\times.0015+2\times(-.00076)=.0112,
$$

$\mathrm{SD}=.106$——**与表中 .106 逐位一致**。所以第二行的方差不是「近似不够」或「尾部效应」，而是 $\Delta$ 的条件方差被低估了。**教学补充：手推方差必须先把条件分布的宽度与条件均值分清；本讲的 R 脚本用 40 万次抽样直接验证，是最稳的做法。**

---

## 教学补充 18.D：表 18.5 的 SD 放大，纯先验核算

原书说「治疗效应的后验 SD 被放大 4 至 6 倍」。这句话能不能用表 18.4 的汇总数**独立核一遍**？能，而且不带任何随机数。

由 18.5.3 的标准化，

$$
\gamma=E(Y_2\mid Z=1)-E(Y_2\mid Z=0)
=[\alpha_{11}+(1-\pi_1)\Delta_1]-[\alpha_{01}+(1-\pi_0)\Delta_0].
$$

若 $\Delta_0,\Delta_1$ 先验独立、且与外推部分以外的参数独立，则

$$
\mathrm{Var}[\gamma]=(1-\pi_1)^2\mathrm{Var}[\Delta_1]+(1-\pi_0)^2\mathrm{Var}[\Delta_0].
$$

代入表 18.4：

$$
\pi_0=\frac{81}{145}=.559,\quad\pi_1=\frac{80}{132}=.606,\quad\sigma_{10}=4.9,\quad\sigma_{11}=6.2.
$$

各先验下 $\Delta_z$ 的方差（用 $\sigma_{1z}$ 作尺度）：

| 先验 | $\mathrm{Var}[\Delta_z]$ | $\mathrm{SD}[\gamma]$ |
|---|---|---:|
| 点质量 | 0 | 0 |
| $U(-2\sigma,2\sigma)$ | $(2\sigma)^2/3=4\sigma^2/3$ | **3.8** |
| $U(-\kappa\sigma,\kappa\sigma)$，$\kappa$ 半正态 $N(0,2\pi)$ | $\sigma^2E[\kappa^2]/3=\sigma^2\cdot\tfrac23\pi$ | **4.7** |
| $N(0,\tfrac12\pi\sigma^2)$ | $\tfrac12\pi\sigma^2$ | **4.1** |
| NMAR $U(0,2\sigma)$ | $\sigma^2/3$ | **1.9** |
| NMAR $U(0,\kappa\sigma)$，$\kappa$ 半正态 | $\sigma^2\cdot\tfrac16\pi$ | **2.3** |
| NMAR 半正态 $N(0,\tfrac12\pi\sigma^2)$ 截断 | $\sigma^2\tfrac12\pi(1-\tfrac2\pi)$ | **2.5** |

（$E[\kappa^2]=2\pi$ 是半正态 $N(0,2\pi)$ 的方差；$E[\kappa^2]/3=2\pi/3$。）

再加抽样变异（MAR 列已有 SD .89，约等于 $\sqrt{.55^2/.81+.70^2/.80}$ 量级的组间 SE 合成），结果就是表 18.5 的 3.9/5.0/4.3 与 2.0/2.4/2.7。**结论：原书「放大 4–6 倍」的说法在算术上完全站得住；放大主要来自 $(1-\pi)$ 的系数与小 $\pi$（缺失多）的组合，不是来自 $\Delta_z$ 本身的极端。**

**这张核算表还顺手解决一个问题**：它证实了表中 $U(-2,2)$ 必须读作 $U(-2\sigma_{1z},2\sigma_{1z})$——否则 $\mathrm{Var}[\Delta]=16/12=1.33$，$\mathrm{SD}[\gamma]$ 只有 1.1，与 3.9 差得远。

---

## 18.6 小结与讨论

原书把本章的立场收束为三句：

1. **贝叶斯方法特别适合不完全数据**，因为支配缺失观测分布的假定纯粹是主观的；
2. **推荐的参数化**：观测数据分布用可核查的假定直接建模，缺失数据分布（外推）由一个或多个敏感性参数标记，这些参数必须在给定可识别参数的条件下与观测数据条件独立，一般可以 MAR 为中心；
3. **报告方式**：若先验有共识，给一个汇总推断；否则比较不同先验下的推断。

原书还提到两个现实背景：美国国家研究委员会（NRC）2012 年报告（Little et al. 2012）与 PCORI 的方法学标准（Gabriel and Normand 2012），两份文件都明确建议把敏感性分析纳入常规统计推断。含义是：**敏感性分析不再只是方法学家的自选动作，而是监管与资助语境下的报告要求。**

原书列出三条未来方向：(i) 贝叶斯方法依赖参数模型以便计算，非参数/半参数方法提供灵活性，两者如何结合；(ii) 部分识别模型中贝叶斯与频率学派推断的联系（Gustafson 2012）；(iii) **如何把缺失机制假定及其敏感性有效地可视化与传达**——这正是原书图 18.1、18.5 的用意，也是本讲图 18.1–18.3 试图延续的。

**教学补充：本章没有回答的一个问题。** 先验从哪里来？18.4.3 的第 3 条只说「从历史数据或专家处提炼」，没有给操作细节。这是第 20 章的主题，也是敏感性分析在实际项目中最大的瓶颈：**统计学家可以算得很快，但「缺失者比观测者差多少」这个数，往往要临床专家、监管者和患者共同商量。**

---

## 案例：把 CTQ 的两种参数化并排看

这个案例把本章两条路走一遍，**数字全部来自原书表，不做假装复算**；每步都标出它在讲什么。

**第 1 步：选定目标与参照。** 目标是 $\mu=E(Y)$（对照组全体戒烟率），参照假定是 MAR（$\Delta=0$ 或 $\lambda=0$）。

**第 2 步：参数化。** 加法模型给 $\Delta\in(-\mu_1,1-\mu_1)$；乘性模型给 $\lambda\in\mathbb R$。**这一步决定了先验能不能「以 MAR 为中心加方差」**——加法模型不能直接对称加方差（边界不对称），乘性可以。这是原书推荐乘性参数化的直接原因。

**第 3 步：先验标定。** 加法模型用 $U(-\mu_1,0)$ 表达「缺失者戒烟率更低」，SD 只涨到 .051；乘性模型用半正态，SD 稳定在 .049–.050。**两种参数化在「有方向性信念」时给出一致的结论**（$\mu$ 约 .24–.27），这是对结果可信度的交叉验证。

**第 4 步：对照极端假定。** $\lambda=-10$（实际等价于 $\mu_0=0$）给出 .21、SD .033。**注意 SD 变小**——极端假定杀掉了一个自由度，但它不是「更多信息」。

**第 5 步：与频率学派对齐。** 界 $[.21,.56]$、不确定区域 $[.15,.62]$；$N(0,10^2)$ 先验的 95% 后验区间与之吻合。**含义：想得到「与界一样保守」的贝叶斯结论，就要用「几乎全放极端」的先验；想要更窄的结论，就要接受「缺失者不在极端」这种情境性假定。** 没有免费午餐。

**第 6 步：连续结局。** 表 18.5 的 4–6 倍放大说明：**当敏感性参数以残差 SD 为尺度时，治疗效应的不确定性对缺失假定非常敏感；而对 $Y_2$ 均值本身的影响方向可预期（NMAR 下均值上移），对组间对比影响小（因为两组基线分布相似）。**

把原书与本章的复算并排：

| 维度 | 原书 | 本讲 |
|---|---|---|
| 表 18.2 三行 | .32/.38/.26 | 精确 Beta 抽取：.32/.38/.26，SD .047/.106/.051 逐位一致 |
| 表 18.3 MAR | .32 (.046) | 网格 + 逆 CDF：.31 (.047)（差 .01，来自 $\alpha_1$ 网格与近似平坦先验） |
| 表 18.3 $N(0,3^2)$ | .35 (.133) | .35 (.133) |
| 表 18.3 $\lambda=-10$ | .21 (.033) | .20 (.033) |
| 界 $[\hat\pi\hat\mu_1,1-\hat\pi(1-\hat\mu_1)]$ | [.21,.56] | 用 .32 舍入值：[.209,.556]；用精确 .3125：[.204,.551] |
| 不确定区域 | [.15,.62] | 单侧 1.645 扩展：[.149,.618] |
| 表 18.5 放大倍数 | 4–6 倍 | 纯先验核算 3.8–4.7 倍，加抽样变异落在 4–6 |

**差异要如实说**：表 18.3 的 MAR 行差 .01，是因为本讲用 $\alpha_1$ 的近似平坦先验（$N(0,10^6)$ 的网格离散化）而非精确的 Jacobian 校正；表 18.2 的 Delta 区间 (–.30, .67) 与书中 (–.31, .67) 差 .01 是蒙特卡洛误差（40 万次抽样）。其余各格基本一致，说明本章的推导是对的。

---

## R 复算

脚本 `code/chapter-18.R`（教学实现，不是原书代码；原书未给代码，CTQ 受试者级数据未公开，只用表 18.1、表 18.4 的汇总数）。以下是本次运行的真实输出（R 4.6.0，base R）：

```text
== 1. 表 18.2：加法模型的精确后验（CTQ 对照组，n=147） ==
观测 96 人，其中戒烟 30 人；缺失 51 人。
mu1|Data ~ Beta(31,67)，pi|Data ~ Beta(97,52)；Delta|mu1 的后验=先验。
精确 Beta 分位数核对：mu1 95% CI = (0.229, 0.411)，pi 均值 = 0.651

先验 p(Delta|mu1)            mu 均值(SD)         mu 95% CI        Delta 均值(SD)     Delta 95% CI
Delta=0                    0.32 (0.047)   (0.23, 0.41)   —              —
Unif(-mu1,1-mu1)           0.38 (0.106)   (0.20, 0.57)   0.18 (0.29)   (-0.30, 0.67)
Unif(-mu1,0)               0.26 (0.051)   (0.17, 0.37)   -0.16 (0.10)   (-0.34, -0.01)
原书表 18.2：
  Delta=0              .32 (.047) (.23,.41)
  Unif(-mu1,1-mu1)     .38 (.106) (.20,.57)  Delta .18 (.29) (-.31,.67)
  Unif(-mu1,0)         .26 (.051) (.17,.37)  Delta -.16 (.10) (-.34,-.01)

== 2. 表 18.3：乘性模型（logit 尺度） ==
alpha1 后验均值 = -0.798，SD = 0.222；logit(30/96) = -0.788

先验 p(lambda)                mu 后验均值   SD      95% CI
MAR (lambda=0)               0.31        0.047   (0.22, 0.41)
N(0,1)                       0.32        0.081   (0.19, 0.50)
N(0,2^2)                     0.34        0.114   (0.17, 0.56)
N(0,3^2)                     0.35        0.133   (0.16, 0.59)
N(0,10^2)                    0.37        0.164   (0.15, 0.61)
NMAR (lambda=-1)             0.25        0.041   (0.18, 0.34)
N(0,1) (lambda<0)            0.27        0.050   (0.18, 0.37)
N(0,2^2) (lambda<0)          0.25        0.050   (0.16, 0.36)
N(0,3^2) (lambda<0)          0.23        0.049   (0.15, 0.35)
N(0,10^2) (lambda<0)         0.21        0.041   (0.15, 0.31)
NMAR (lambda=-10)            0.20        0.033   (0.14, 0.27)
原书表 18.3：MAR .32/.046/(.24,.42)；N(0,3^2) .35/.133/(.17,.59)；
  N(0,10^2) .37/.164/(.16,.62)；lambda=-1 .26/.040/(.19,.34)；
  half-normal N(0,3^2) .24/.050/(.16,.35)；lambda=-10 .21/.033/(.15,.28)。

== 3. 部分识别界与不确定区域（18.3.3 节、18.5.2 节末） ==
pi_hat = 0.6531，mu1_hat = 0.3125
用精确 mu1_hat 的界：[0.204, 0.551]
用书中四舍五入 mu1=.32 的界：[0.209, 0.556]（书中 [.21,.56]）
界的 SE：下界 0.0332，上界 0.0410；单侧 1.645 扩展：
不确定区域 [0.149, 0.618]（书中 [.15,.62]）

== 4. 原书图 18.2 的核对：lambda 点质量先验下的 mu ==
lambda=-10：均值 0.203；lambda=-4：0.206；lambda=0：0.312；lambda=4：0.539；lambda=10：0.552
渐近线：pi*mu1 = 0.204，1-pi*(1-mu1) = 0.551

== 5. 表 18.5 的 SD 放大核对（只算先验诱导方差） ==
pi0 = 0.559，pi1 = 0.606，sigma10 = 4.9，sigma11 = 6.2
先验类型                      SD(Delta0) SD(Delta1) 先验诱导 SD(gamma)  书中 SD(gamma)
MAR 点质量                        0.00       0.00               0.00            0.9
Unif(-2sigma,2sigma)                 5.66       7.16               3.77            3.9
Unif(-ksigma,ksigma), k half-N       7.01       8.87               4.67            5.0
N(0,pi*sigma^2/2)                    6.14       7.77               4.09            4.3
NMAR Unif(0,2sigma)                  2.83       3.58               1.88            2.0
NMAR Unif(0,ksigma), k half-N        3.51       4.44               2.33            2.4
NMAR 半正态 N(0,pi*sigma^2/2)     3.70       4.68               2.46            2.7
说明：最后一列是原书表 18.5 的 gamma 列 SD；本列只含 Delta 先验诱导的方差，
      加上抽样变异后与表中数值同量级，即可解释「放大 4-6 倍」。
      表中 Unif(-2,2) 实际指 Unif(-2sigma1z,2sigma1z)，否则无法产生 3.9 的 SD。

== 6. 为原书图 18.2/18.3 写作图数据 ==
已写入 data/chapter-18-posterior.csv： 101 行
已写入 data/chapter-18-lambda.csv： 81 行
原书图 18.3 的密度数组与原书图 18.2 的曲线数值已写入上述两个 CSV，
讲义中的交互图直接嵌入由这两个 CSV 读取的数组。
```

**读这段输出要注意的四处：**

1. **第 1 节不是近似。** Beta 后验与 $p(\Delta\mid\mu_1)$ 都是精确的，抽 40 万次后与表 18.2 每格差 ≤ .01（蒙特卡洛误差）。这一节是本讲最强的验证：**表 18.2 的全部数字都可以从这个模型精确复现。**
2. **第 2 节的网格是近似。** 用 $\alpha_1$ 的近似平坦先验代替 $N(0,10^6)$，MAR 行差 .01。这不是 bug，是「近似平坦」与「精确平坦」的差别；$\alpha_1$ 的后验均值 $-.798$ 与 MLE $-.788$ 的差正是先验的痕迹。
3. **第 3 节用书中的 0.32 舍入值。** 若用精确的 $30/96$，界是 $[.204,.551]$，仍四舍五入为 $[.21,.56]$——**原书的界对舍入不敏感**。
4. **第 5 节是纯算术。** 表中 4–6 倍的说法，只用表 18.4 的四个数就能核出 3.8–4.7 倍的先验诱导部分。**这是本章最有教学价值的一次「不用蒙特卡洛也能验证」。**

---

## 结果解读

**第一层：不可识别不是技术困难，是信息缺失。** 18.2.3 节那句「无论多少观测数据都不能用于推断 $f_0$」，在 18.5 节被完整兑现。$\mu_1$ 有观测数据支撑，后验 SD .047；$\mu$ 把 $f_0$ 卷进来，SD 立刻取决于先验。**同一个数据，报告 .32（95% 区间 .23–.41）还是 .26（.17–.37），差别不在统计方法，而在对「缺失者戒烟率如何」的信念。**

**第二层：敏感性参数的定义不是学究气。** 例 6 的 $\rho$ 被数据识别（注 1），所以固定 $\rho$ 的「敏感性分析」实际上在改变观测分布（注 2）。这就是**为什么需要一个「数据对它零信息」的参数**：只有这样的参数被固定时，观测分布才不变，比较才干净。18.4.2 的 (i) 就是在形式化这一点。

**第三层：先验的形状比先验的「宽度」更重要。** 乘性模型里 $N(0,10^2)$ 看起来「很宽、很无知」，实际上是**很极端**——它把先验质量全推到 $\mu_0=0,1$。**这是本章最容易被误用的地方**：不要以为大方差先验等于弱假定。要画 $p(\mu_0\mid\widehat\alpha_1)$ 看形状（原书图 18.3、本讲图 18.3）。

**第四层：贝叶斯与频率学派在此并非对立。** 界 = 极端先验；不确定区域 = $N(0,10^2)$ 的先验区间；频率学派的网格 = 点质量先验。**三对关系原书都点到了，这比「贝叶斯好还是频率好」有用得多。**

**第五层：报告什么。** 原书 18.6 节的建议很克制：如果先验有共识，给一个汇总推断；如果没有，比较不同先验下的推断。**两个都做，并展示图**（见原书图 18.1、18.5 的讨论）。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 18.1　式 (18.1) 的信息账</div>
<p>设 $Y$ 二元、$\pi(x)=.7$ 已知，观测到 $n_1=300$ 人中 $Y=1$ 的占 $40\%$，另有 $n_0=100$ 人缺失。写出 $\mu$ 的部分识别区间。若有人告诉你「缺失者的戒烟率低于观测者」，这句话能把区间缩到多少？</p>
<details><summary>展开答案</summary>
<div><p>$\mu=\pi\mu_1+(1-\pi)\mu_0=.7\times.4+.3\times\mu_0$。$\mu_0\in[0,1]$ 给出 $\mu\in[.28,1.0]$？不对——重算：$0\le\mu_0\le1$ 给出 $\mu\in[.28, .58]$。用式 (18.5)：下界 $\pi\mu_1=.28$，上界 $1-\pi(1-\mu_1)=1-.7\times.6=.58$。<strong>注意不要误算成 $[.28,1]$</strong>：$\mu_0$ 的上限 1 对应 $\mu=.7\times.4+.3\times1=.58$。</p><p>「缺失者更低」即 $\mu_0\le\mu_1=.4$，区间缩为 $[.28,\ .7\times.4+.3\times.4]=[.28,.40]$。方向性信念把上界从 .58 压到 .40——<strong>这正是 18.5.2 第三个先验的机制</strong>。代价是：这个上界的正确性依赖于「更低」这一信念本身不可检验。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.2　贝叶斯识别判据</div>
<p>模型 $p(y\mid\theta_1,\theta_2)$，观测数据 $y$。若先验 $p(\theta_1,\theta_2)=p(\theta_1)p(\theta_2)$，判断 $\theta_2$ 是否可识别。若先验改为 $p(\theta_1,\theta_2)=p(\theta_2\mid\theta_1)p(\theta_1)$ 但似然不含 $\theta_2$，结论变吗？</p>
<details><summary>展开答案</summary>
<div><p>判据是 $p(\theta_2\mid y,\theta_1)=p(\theta_2\mid\theta_1)$。</p><p><strong>情形一</strong>：似然不含 $\theta_2$（即 $p(y\mid\theta_1,\theta_2)=p(y\mid\theta_1)$），先验独立。则 $p(\theta_2\mid y,\theta_1)=p(\theta_2)$ 且 $p(\theta_2\mid\theta_1)=p(\theta_2)$，<strong>不可识别</strong>。</p><p><strong>情形二</strong>：先验相依但似然不含 $\theta_2$。则 $p(\theta_2\mid y,\theta_1)=p(\theta_2\mid\theta_1)$，<strong>仍不可识别</strong>。</p><p><strong>关键点</strong>：不可识别是「数据零信息」，与先验是否相依无关。18.3.4 的混合模型正是情形一；18.4.2 的敏感性参数条件 (i) 是情形二的一般形式。若似然<em>含</em> $\theta_2$ 而先验独立，则 $p(\theta_2\mid y,\theta_1)\neq p(\theta_2)$，<strong>可识别</strong>——这就是 Heckman 模型里 $\rho$ 的处境（注 1）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.3　指数倾斜 = 位置平移（核 18.A）</div>
<p>设 $f_1=N(0,1)$，$f_0(y)\propto e^{\lambda y}f_1(y)$。求 $f_0$ 的均值与方差，并说明 $\lambda\tau_1^2$ 的形式从哪里来。<em>不许查表。</em></p>
<details><summary>展开答案</summary>
<div><p>$K=\int e^{\lambda y}\varphi(y)\mathrm dy=e^{\lambda^2/2}$（标准正态 MGF 在 $t=\lambda$ 处）。</p><p>$f_0(y)=e^{\lambda y-\lambda^2/2}\varphi(y)$。配平方：$\lambda y-\lambda^2/2-y^2/2=-\tfrac12(y-\lambda)^2$。所以 $f_0=N(\lambda,1)$。</p><p>均值 $\lambda$、方差 1。一般 $\tau_1^2$ 的情形下平移是 $\lambda\tau_1^2$——<strong>因为 MGF 里 $\tfrac12\lambda^2\tau_1^2$ 的 $\tau_1^2$ 直接落进均值</strong>。这解释了为什么 $\Delta=\lambda\tau_1^2$，也解释了为什么在倾斜模型里给 $\lambda$ 定先验等价于给 $\Delta$ 定一个尺度依赖 $\tau_1$ 的先验。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.4　敏感性参数合格性判断</div>
<p>以下三个候选参数，哪些符合 18.4.2 的定义？(a) 位置平移 $\Delta$（例 9）；(b) 倾斜参数 $\lambda$（例 10）；(c) Heckman 模型的 $\rho$。</p>
<details><summary>展开答案</summary>
<div><p><strong>(a) 合格</strong>：$\Delta$ 不进观测似然（$Y_2\mid Y_1,R=1$ 的模型不含 $\Delta$），$\theta_D$ 可识别，$g$ 随 $\Delta$ 变化。</p><p><strong>(b) 合格</strong>：$\lambda$ 只通过 $f_0$ 进入似然；$K$ 虽依赖 $\theta_D$，但这不影响 (i)——注意 $K$ 是对 $f_1$ 求期望，属于观测部分。<strong>这里容易误判</strong>：看到 $K(y_1,\lambda)$ 依赖 $\lambda$ 就以为不可识别是错的，因为它只出现在 $f_0$ 的归一化里。</p><p><strong>(c) 不合格</strong>：$\rho$ 通过 (18.6) 进入 $\Pr(R=1\mid Y)$，而 $Y$ 的观测分布是 $\Pr(R=1\mid Y)f_1(y)$，所以 $\rho$ 改变观测似然。注 1 明说：条件后验 $p(\rho\mid\text{Data},\mu,\sigma)$ 依赖其他参数，因此 $\rho$ 被数据部分识别。把它当敏感性参数，会把「改变缺失假定」和「改变观测分布」混在一起（注 2）。</p><p><strong>判据的实用版</strong>：把候选参数从模型里拿掉，观测似然变不变？变了就不合格。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.5　手算表 18.2 的一格</div>
<p>用 18.B 节的框架，计算 $U(-\mu_1,1-\mu_1)$ 先验下 $E[\mu]$ 与 $E[\Delta]$，并解释为什么 SD 从 .047 涨到 .106。不许用 R。</p>
<details><summary>展开答案</summary>
<div><p>$\mu_1\mid\text{Data}\sim\mathrm{Beta}(31,67)$，$E[\mu_1]=31/98=.316$；$\pi\mid\text{Data}\sim\mathrm{Beta}(97,52)$，$E[1-\pi]=52/149=.349$。</p><p>$\Delta\mid\mu_1\sim U(-\mu_1,1-\mu_1)$，条件均值 $\tfrac12-\mu_1$，故 $E[\Delta]=\tfrac12-.316=.184$（表 18.2 的 .18）。</p><p>$E[\mu]=.316+.349\times.184=.380$（表的 .38）。</p><p><strong>SD 为何涨</strong>：关键是 $\Delta\mid\mu_1$ 的区间宽度恒为 1，故 $\mathrm{Var}[\Delta\mid\mu_1]=1/12$，于是 $\mathrm{Var}[\Delta]=1/12+\mathrm{Var}[\mu_1]=.0833+.0022=.0855$。传给 $\mu$ 乘 $E[(1-\pi)^2]\approx.123$，贡献 $\approx.0105$；加上 $\mathrm{Var}[\mu_1]=.0022$ 与 $\Delta$ 项 $.0338\times.0015$，再减协方差 $2\times.349\times.0022\approx.0015$，总 $\approx.0112$，$\mathrm{SD}\approx.106$——与表一致。<strong>别把宽度 1 误当成 $1-\mu_1$</strong>（这正是 18.C 节纠正的坑）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.6　logit 尺度的「平坦」陷阱</div>
<p>设 $\alpha_0=-.75$，$\lambda\sim N(0,100)$。近似计算 $\mu_0$ 取在 $[0,.1]$ 与 $[.9,1]$ 的先验概率，说明为什么「大方差 ≠ 弱先验」。</p>
<details><summary>展开答案</summary>
<div><p>$\mu_0=\operatorname{logit}^{-1}(-.75+\lambda)$。要使 $\mu_0<.1$，需 $-.75+\lambda<\operatorname{logit}(.1)=-2.197$，即 $\lambda< -1.447$；$P(\lambda<-1.447\mid N(0,100))=\Phi(-.1447)=.442$。</p><p>要使 $\mu_0>.9$，需 $-.75+\lambda>2.197$，即 $\lambda>2.947$；$P=\Phi(-.2947)=.384$。</p><p><strong>两端合计 83% 的先验质量落在 $\mu_0<.1$ 或 $.9$ 上</strong>——一个「很宽」的先验实际上是「缺失者几乎全戒烟或全不戒烟」的强断言。这就是原书图 18.3 左下与「双峰后验」的机制。</p><p><strong>正确做法</strong>：要么在概率尺度直接给 $\mu_0$ 定先验，要么在 $\lambda$ 上用小方差；无论哪种，都要画 $p(\mu_0\mid\widehat\alpha_1)$ 检查形状。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.7　界的四舍五入稳健性</div>
<p>用 $30/96=.3125$ 与书中舍入的 .32 分别算部分识别界，比较差异。这说明原书的界对什么敏感、对什么不敏感？</p>
<details><summary>展开答案</summary>
<div><p>$\pi=96/147=.6531$。</p><p>精确：$[.6531\times.3125,\ 1-.6531\times(1-.3125)]=[.2041,\ .5510]$。</p><p>舍入：$[.6531\times.32,\ 1-.6531\times.68]=[.2090,\ .5559]$。</p><p>差约 .005，四舍五入到两位都是 $[.21,.56]$。<strong>对 $\mu_1$ 的舍入不敏感</strong>（一阶小量），<strong>对 $\pi$ 的估计更敏感</strong>（界两端都线性含 $\pi$，且 $\pi$ 直接由观测与缺失人数决定，样本少时 SE 不小）。教学补充：18.3.3 的界是**识别**界限，18.5.2 的不确定区域才把 $\hat\pi,\hat\mu_1$ 的抽样误差算进去——两者不能混。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.8　$E(Y_2\mid Z=z)$ 的标准化</div>
<p>用 18.5.3 的标准化公式，在前三个先验下算 $E(Y_2\mid Z=0)$ 的均值，验证「NMAR 使均值上移」。</p>
<details><summary>展开答案</summary>
<div><p>公式：$E(Y_2\mid Z=z)=\pi_z\alpha_{z1}+(1-\pi_z)(\alpha_{z1}+\Delta_z)=\alpha_{z1}+(1-\pi_z)\Delta_z$。</p><p><strong>第一步：从表 18.5 反推 $\alpha_{01}$。</strong> MAR 行（$\Delta_0=0$）给 $E(Y_2\mid Z=0)=151.8$，所以 $\alpha_{01}=151.8$。<em>注意它不等于表 18.4 里对照观测组的 $Y_2$ 均值 148</em>——因为 $\mu_{zr}$ 在 $\bar y_0$（三个基线组的加权总体均值）处中心化，$\alpha_{01}$ 是「$Y_1=\bar y_0$ 时缺失模式下 $Y_2$ 的期望」，不是观测组的边际均值。这是本练习最容易出错的地方。</p><p><strong>第二步：MAR（$\Delta_0=0$）。</strong> $E(Y_2\mid Z=0)=151.8$。$\checkmark$</p><p><strong>第三步：NMAR $U(0,2\sigma_{10})$。</strong> $E[\Delta_0]=\sigma_{10}=4.9$，$1-\pi_0=64/145=.441$，故 $151.8+.441\times4.9=153.96$，表给 153.8（差 .16，蒙特卡洛误差）。$\checkmark$</p><p><strong>第四步：NMAR 半正态 $N(0,\tfrac12\pi\sigma^2)$、$\Delta>0$。</strong> 这个方差的设定使截断正态的均值恰为 $\sigma$（$E[|Z|]=\sqrt{2/\pi}$，乘 $\sigma\sqrt{\pi/2}$ 得 $\sigma$），故 $E[\Delta_0]=4.9$，结果同 153.96；表给 154.3，差 .3 来自后验抽样。</p><p><strong>结论</strong>：三种先验下 $E(Y_2\mid Z=0)$ 都从 151.8 上移到约 153.5–154.3，即 <strong>NMAR 使均值上移约 2 磅</strong>；量级等于 $(1-\pi_0)\sigma_{10}=.441\times4.9=2.16$。用表 18.5 的 SD 列还能读出：先验越宽（$U(-\kappa\sigma,\kappa\sigma)$），后验 SD 越大（1.4 → 2.2）；这不是信息少了，而是假定更宽。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.9　为什么治疗效应不敏感</div>
<p>表 18.5 中 $\gamma$ 在 MAR 下 .51 (SD .89)，NMAR 下 .25–.81。$Y_2$ 均值上移 2 磅，$\gamma$ 却基本不动。用表 18.4 与式 (18.13) 后的标准化公式解释。</p>
<details><summary>展开答案</summary>
<div><p>$\gamma=[\alpha_{11}+(1-\pi_1)\Delta_1]-[\alpha_{01}+(1-\pi_0)\Delta_0]$。$\Delta_z$ 的影响被 $(1-\pi_z)$ 缩放：$\pi_0=.559$、$\pi_1=.606$，故 $(1-\pi_0)=.441$、$(1-\pi_1)=.394$。</p><p>若两个治疗组的 $\Delta$ 同分布（原书 NMAR 先验对两组相同），$\gamma$ 的移动是 $(1-\pi_1)E\Delta_1-(1-\pi_0)E\Delta_0=(.394-.441)\times4.9\approx-0.23$——<strong>很小</strong>，因为两组的缺失比例相近（.44 与 .39）。</p><p><strong>更深的原因（原书点明）</strong>：两个治疗组中 $Y_1$ 的分布在 $Y_2$ 可观测者与缺失者之间都相近（对照 144/144，运动 151/152），所以「谁缺失」与「基线体重」的关联在两组间几乎相同，组间对比不受缺失机制选择的主导。</p><p><strong>反例条件（本讲补充）</strong>：如果两组缺失模式不对称——例如运动组退出者基线明显更重——那么 $(1-\pi_z)$ 与 $\Delta_z$ 的乘积在两组差得远，$\gamma$ 就会对 $\Delta_z$ 敏感得多。<strong>做敏感性分析时，先看 $Y_1$ 在 $R=1$ 与 $R=0$ 两组中的分布是否相近；相近则组间效应稳健，不相近则必须重点报告。</strong></p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.10　一个反例：不该用 $\rho$</div>
<p>某研究者拟合 Heckman 选择模型，把 (18.6) 中 $y$ 的系数固定为 $0,.5,1,2$ 做敏感性分析，报告「结论稳健」。指出这个做法的问题，并说明正确做法。</p>
<details><summary>展开答案</summary>
<div><p><strong>问题一（注 2）</strong>：固定 $y$ 的系数等价于固定 $\rho$，而 $\rho$ 同时决定 $E(Y\mid R=1)=\mu+\rho\sigma_1\phi(0)/\Phi(0)$。所以每换一个系数，**观测数据的拟合目标也被改了**——这不再是「同一个观测分布、不同缺失假定」，而是「不同观测分布」。结论稳健可能只是因为模型强行把观测均值拉回。</p><p><strong>问题二（注 1）</strong>：$\rho$ 被数据部分识别，固定值本身与数据冲突时，模型会通过调整 $\mu,\sigma$ 来补偿，导致参数解释混乱。</p><p><strong>问题三（注 3）</strong>：整个模型的识别依赖 $Y,U$ 联合正态，而这个假定极不可靠（Kenward 1998）。结论对正态性敏感，而敏感性分析没有覆盖这一维。</p><p><strong>正确做法</strong>：改用模式混合参数化——把观测分布 $f(y_{\mathrm{obs}},r)$ 用可检验的模型直接建模，缺失分布由一个**不进观测似然**的敏感性参数（位置平移 $\Delta$ 或倾斜 $\lambda$）标记；对 $\Delta$ 给先验而非固定网格；同时展示先验诱导的 $\mu_0$ 分布。这正是 18.4 节的全部内容。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 目标分布 | target distribution | $f(y\mid x)$，全数据结局给定协变量 |
| 全数据 / 观测数据 | full data / observed data | 前者含缺失部分与 $R$ |
| 外推分布 | extrapolation distribution | $f(y_{\mathrm{mis}}\mid y_{\mathrm{obs}},r,x)$，由观测外推缺失的规则 |
| 观测数据分布 | observed-data distribution | $f(y_{\mathrm{obs}},r\mid x)$，可由数据批评 |
| 敏感性参数 | sensitivity parameter | 数据零信息、固定后模型识别的参数 |
| 位置平移模型 | location shift model | $f_0(y_2\mid y_1)=f_1(y_2-\Delta\mid y_1)$（见问题记录第 5 条） |
| 指数倾斜 | exponential tilt | $f_0\propto e^{\lambda y_2}f_1$，等价于位置平移 |
| 模式混合模型 | pattern-mixture model | 按缺失模式分层建模 |
| 选择模型 | selection model | 对 $f(r\mid y)$ 建模（Heckman 型） |
| 非参数不可识别 | non-parametric non-identifiability | 无参数假定时 $f(y\mid x)$ 不可确定 |
| 部分识别 | partial identification | 参数被可估量约束在区间内 |
| 界 / 不确定区域 | bounds / uncertainty region | 后者把抽样误差算进界 |
| 点质量先验 | point mass prior | 对应「固定 $\Delta$」的敏感性分析 |
| 半正态先验 | half-normal prior | 表达方向性信念（如 $\lambda<0$） |
| 超先验 | hyperprior | 对先验参数的先验（如 $p(\kappa)$） |
| 残差标准差 | residual SD | $\sigma_{1z}=\mathrm{SD}(Y_2\mid Y_1,Z=z,R=1)$，用于校准 $\Delta_z$ |
| 可识别性 | identifiability | 有无穷观测数据时参数能否被确定 |
| 后验预测分布 | posterior predictive distribution | 贝叶斯模型检验工具 |
| 对数优势比 | log odds ratio | 倾斜参数 $\lambda$ 的解释 |
| 潜在结局 | potential outcomes | $Y_1,Y_0$，与缺失数据同构 |
| 可信区间 | credible interval | 贝叶斯区间的标准名 |
| 须状图 | rug plot | 图底部的抽样位置短线 |
| 双峰后验 | bimodal posterior | $N(0,10^2)$ 先验下 $\mu$ 的后验形态 |
| 渐近线 | asymptote | 原书图 18.2 中 $\lambda\to-\infty$ 的下界 |
| 可忽略性 | ignorability | 比 MAR 更强的似然推断条件，见第 5 章 |

---

## 易错点

1. **把 $f_0$ 当「不可估但可从数据学到一点」。** 不是「学得少」，是**零信息**（18.2.3）。哪怕 $n\to\infty$ 也一样。任何声称「数据支持 $\mu_0$ 大约是多少」的说法，都在偷偷用假定。
2. **把混合模型的 $\mu_0$ 与选择模型的 $\mu_0$ 混为一谈。** 例 5 的 $\mu_0$ 不可识别；例 6 的所有参数都可识别，**但识别靠的是联合正态**。可识别 ≠ 可信。
3. **用 $\rho$ 当敏感性参数。** 它在观测似然里，被数据部分识别；固定它会改变观测分布。判据：拿掉参数，观测似然变不变。
4. **认为「大方差先验 = 弱先验」。** 在 logit 尺度，方差 $\to\infty$ 把 $\mu_0$ 推向上、下边界。**永远画一下 $p(\mu_0\mid\widehat\alpha_1)$**。
5. **把 $\pi$ 当缺失比例用。** 18.5.3 节里 $\pi=3.14159$（原书明说）。混淆会算出完全错误的先验 SD。
6. **把 $\Delta$ 与 $\lambda$ 当同一尺度。** $\Delta=\lambda\tau_1^2$。同一个物理偏离在两个尺度上的先验形状完全不同。
7. **把界当「无假定」的结果。** 界 = 极端先验的特例；有内部质量的可信区间总比界窄（18.5.2 末）。
8. **把表 18.2 的后验均值和 $p(\Delta\mid\text{Data})$ 的边际性搞混。** $\Delta$ 不可识别，但 $p(\Delta\mid\text{Data})=\int p(\Delta\mid\mu_1)p(\mu_1\mid\text{Data})\mathrm d\mu_1$ **依赖数据**，因为 $\mu_1$ 的后验在积分里。
9. **忘了两方差的设定。** 例 5 两个成分方差相同，才使不可识别性只落在 $\mu_0$ 上；方差不同则混合模型有额外的标签交换与不可识别问题。
10. **把 $Y_1\mid R=0$ 当成不可识别。** 示例 7–8 里 $f(y_1,r=0)$ 属观测数据分布，**可识别**（基线人人可测）。不可识别的是 $Y_2\mid Y_1,R=0$。
11. **认为 NMAR 一定使均值上移。** 表 18.5 的上移来自「缺失者体重更高」这一特定先验方向。换方向先验，上移变下移。**方向来自先验，不来自数据。**
12. **以为「加入了界的不确定性」必然更好。** 表 18.5 的 $U(-\kappa\sigma,\kappa\sigma)$ 容许 40 磅差异，在 12 周研究里离谱。**校准要结合情境**，原书 18.5.3 明说。
13. **忘了 $Y_1$ 的分布共用。** 式 (18.12) 的 $\eta,\tau^2$ 无下标。这是「标准化到同一基线分布」的关键，也是 $E(Y_2\mid Z=z)$ 能化简的原因。
14. **把 $\alpha_1$ 的先验 $N(0,10^6)$ 当精确平坦。** 在本讲的网格实现里它造成 .01 的偏移；在 MCMC 里会造成更麻烦的收敛问题。弥散先验永远要检查实际影响。

---

## 原书问题记录

1. **译本页眉用 PDF 物理页。** 译本元信息与本章页眉写「原书第 430–459 页」，这是 PDF 物理页；印刷页是 405–434（正文到 432，参考文献 433–434）。
2. **式 (18.13) 的符号与紧随其后的 $g$ 矛盾。** 式 (18.13) 把 $\Delta_z(y_1)$ 定义为 $E(Y_2\mid Y_1=y_1,Z=z,R=1)-E(Y_2\mid Y_1=y_1,Z=z,R=0)$，但 $g$ 取 $\alpha_{z0}=\alpha_{z1}+\Delta_z$。按 $\mu_{zr}(y_1)=\alpha_{zr}+\beta_{zr}(y_1-\bar y_0)$ 且 $\beta_{z0}=\beta_{z1}$，$E(Y_2\mid R=1)-E(Y_2\mid R=0)=-\Delta_z$，与式 (18.13) 差一个负号。按 $g$ 与表 18.5 的 NMAR 方向（正 $\Delta_z$ 使缺失者均值上移），式 (18.13) 应写成 $E(R=0)-E(R=1)$。本讲按后一方向使用。
3. **表 18.5 的 $\gamma$ 列符号与同表列均值矛盾。** 表中 $E(Y_2\mid Z=1)=151.3$、$E(Y_2\mid Z=0)=151.8$，按正文 $\gamma=E(Y_2\mid Z=1)-E(Y_2\mid Z=0)$ 应为 $-0.5$，但表中写 $.51$（SD .89 的符号被取反）。正文又用「$\gamma$ 的后验 SD 放大」作论据，SD 不受符号影响，故结论不变；但读者按列均值自行相减会得到相反符号。
4. **18.5.2 节把 $\alpha_1$ 写成了 $\alpha_0$。** 原书写「由式 (18.11) 得 $\mu_0=e^{\alpha_0+\lambda}/(1+e^{\alpha_0+\lambda})$。$\alpha_1$ 的 MLE 为 $\widehat\alpha_0=\operatorname{logit}(\widehat\mu_1)=-.75$」。由 (18.11)，$\mu_0$ 的 logit 是 $\alpha_1+\lambda$；$\widehat\alpha_1=\operatorname{logit}(.32)=-.75$ 是观测数据的 MLE，而 $\alpha_0=\alpha_1+\lambda$ 不是可估量（除非 $\lambda$ 固定）。正确写法是 $\mu_0=e^{\alpha_1+\lambda}/(1+e^{\alpha_1+\lambda})$、$\widehat\alpha_1=\operatorname{logit}(\widehat\mu_1)$。图 18.3 的模拟（$\mu_0^*=e^{\widehat\alpha_0+\lambda^*}/(1+\cdots)$）实际用的也是 $\widehat\alpha_1$。
5. **示例 9 的位置平移符号不一致。** 原书写 $f_0(y_2\mid y_1)=f_1(y_2+\Delta\mid y_1)$，随即推出 $p_0\sim N(\Delta+\alpha_1+\beta_1y_1,\tau_1^2)$。按密度平移，$f_1(y_2+\Delta)$ 对应均值 $-\Delta$；要与推出的 $+\Delta$ 及 $g$ 一致，应写作 $f_1(y_2-\Delta)$。本讲按后者。
6. **表 18.5 的「$\Delta_z\sim\mathrm{Unif}(-2,2)$」（印刷页 430）省略了 $\sigma_{1z}$。** 若按字面 $[-2,2]$ 磅，$\mathrm{Var}[\Delta_z]=1.33$，$\gamma$ 的 SD 不可能是 3.9；按 $U(-2\sigma_{1z},2\sigma_{1z})$ 解释，本讲 18.D 核算得 3.77，与表中 3.9 相符。同表「$U(0,2)$」同理应为 $U(0,2\sigma_{1z})$。
7. **表 18.5 的「$N(0,\tfrac12\pi\sigma_{1z})$」量纲错误。** 正态方差应是 $\sigma^2$；同页正文写的是 $N(0,\tfrac12\pi\sigma_1^2)$。本讲按正文的 $\sigma^2$ 版本。
8. **表 18.4 的人数与表 18.1 不一致。** 体重分析中对照 $81+64=145$（表 18.1 对照组为 $96+51=147$），运动 $80+52=132$（表 18.1 为 134），合计 277，比随机化的 281 少 4 人。正文说「基线体重在每个人身上都可观测」，但这 4 人连基线都未进入表格，原书未说明。
9. **无应答率 44% 与 161/281 不符。** 第 12 周体重测得 161 人，缺失率 $1-161/281=42.7\%$，应四舍五入为 43%，原书写 44%。吸烟状态的 32% 与 $1-189/281=32.7\%$ 相符（应为 33%，但差距小）。
10. **表 18.4 的 $\mathrm{Corr}(Y_1,Y_2)=.98$ 与 $\mathrm{SD}(Y_2\mid Y_1)=4.9$ 不自洽。** 对照观测组 $\mathrm{SD}(Y_2)=30$，若 $r=.98$，残差 SD 应为 $30\sqrt{1-.98^2}\approx6.0$；反解 $4.9=30\sqrt{1-r^2}$ 得 $r\approx.987$。推测表中的相关系数只保留了两位小数（实际约 .987），但四个数字放在同一行容易被读者拿来互相验算。
11. **表 18.2 与正文的两处小数不一致。** 正文说 $\mu_1$ 的 95% 可信区间是 $(.23,.42)$，表中 $\Delta=0$ 行是 $(.23,.41)$；正文说 $\Delta$ 的边际后验均值为 .19，表中是 .18。可能是正文取自另一轮 MCMC，表取自最终汇总，原书未说明。
12. **18.5.2 节第三个先验写成 $\mathrm{Unif}(-\mu,0)$（印刷页 420），应为 $\mathrm{Unif}(-\mu_1,0)$。** 表 18.2 第三行的 $\Delta$ 下界 $-.34$ 与 $-\mu_1\approx-.32$ 一致，可证。译本照抄，未改。
13. **式 (18.12) 的 $\eta,\tau^2$ 无下标，且 $\bar y_0$ 未定义；同页 $E(Y_2\mid Z=z)$ 的求和权重印刷有误。** 正文写 $\sum_{r=0}^1\Pr(R=1\mid Z=z)\big(\int\mu_{zr}f(y_1)\mathrm dy_1\big)$，但 $r=0$ 项应配 $\Pr(R=0\mid Z=z)$，否则得不到 $\pi_z\alpha_{z1}+(1-\pi_z)(\alpha_{z1}+\Delta_z)$。
14. **示例编号从 5 开始，未说明是跨章连续编号。** 本章的示例 5–10 承接第 17 章的示例 1–4（第 17 章 17.2–17.3 节用了 4 个示例），不是排版错误。读者若从本章开始读，会以为丢了示例 1–4。
15. **图 18.2 的标题「for for $\mu$」重复一个词（印刷页 424）；注 1 的先验 $p(\rho,\mu,\sigma,\boldsymbol\alpha)=p(\rho)p(\mu,\sigma)$ 漏掉 $\boldsymbol\alpha$。** 前者是排版笔误；后者按上下文应为 $p(\rho)p(\mu,\sigma,\boldsymbol\alpha)$，否则等式两边参数集不同。
16. **译本与参考文献的若干问题。** (i) 译本把边注「Table 18.1」放在正文中且表格丢失，表 18.1 的内容需回 PDF 印刷页 419 转录；(ii) 表 18.2、18.3 只剩 `[FIGURE]` 占位，数值需回 PDF 印刷页 421、423；(iii) 表 18.3 的上标丢失，「N(0, 102)」「N(0, 22)」「N(0, 32)」应读作 $N(0,10^2)$、$N(0,2^2)$、$N(0,3^2)$；(iv) 参考文献 Rosenbaum, R. and Rubin, D.B. (1983) 的第一作者应为 Rosenbaum, P.R.；(v) 正文（印刷页 420）引「Moon (2012)」，文献表为 Moon, H.R. and Schorfheide, F. (2012)，单作者引用不当。

---

## 复习清单

- [ ] 能否不看书写出式 (18.1)，并解释为什么「$n\to\infty$ 也不能识别 $f_0$」？
- [ ] 非参数不可识别、部分识别、参数化识别三者的区别是什么？各举一个本章例子。
- [ ] 式 (18.5) 的上下界怎么来的？连续无界 $Y$ 时为什么连部分识别都没有？
- [ ] Dawid 的贝叶斯识别判据怎么写？它和「参数不出现在观测似然里」等价吗？
- [ ] 例 5 中为什么 $\mu_0$ 的后验等于先验？需要什么先验结构？
- [ ] Heckman 模型的注 1、注 2、注 3 各说了什么？为什么 $\rho$ 不适合当敏感性参数？
- [ ] 敏感性参数的三条件定义是什么？(ii) 和 (iii) 各自的作用？
- [ ] 位置平移与指数倾斜的关系？$\Delta=\lambda\tau_1^2$ 怎么推出来的？
- [ ] 为什么倾斜模型的选择模型版本里 $\lambda$ 是无界的，而加法模型 $\Delta$ 有界？
- [ ] 先验分解 $p(\Delta,\theta_E,\theta_D)=p(\theta_E\mid\Delta,\theta_D)p(\Delta\mid\theta_D)p(\theta_D)$ 里，哪一项承载不可检验假定？
- [ ] 18.4.3 的四种先验设定分别传达什么？「以可识别量为尺度」指什么？
- [ ] 频率学派「固定 $\Delta$ 网格」对应贝叶斯的哪种先验？
- [ ] 频率学派的「界 + 不确定区域」对应贝叶斯的哪种先验？为什么说「界 = 极端先验」？
- [ ] 表 18.2 的三行能否手算？关键步骤是哪两块后验？
- [ ] 为什么 $\Delta$ 不可识别、但 $p(\Delta\mid\text{Data})$ 仍依赖数据？
- [ ] 乘性模型里 $\mu$ 作为 $\lambda$ 的函数，上下界怎么算？
- [ ] 为什么 $N(0,100)$ 在 $\lambda$ 上是「强先验」？画一下 $p(\mu_0\mid\widehat\alpha_1)$。
- [ ] 原书图 18.2 的「$\lambda\approx-4$ 处下渐近线」意味着什么？怎么用它校准先验方差？
- [ ] 表 18.4 的哪几个数能用来核表 18.5 的 SD？公式是什么？
- [ ] 为什么 NMAR 使 $E(Y_2)$ 上移约 2 磅，而 $\gamma$ 基本不动？
- [ ] 如果两组缺失模式不对称，$\gamma$ 还会不敏感吗？
- [ ] 你能指出本章至少三条原书问题记录吗？

> **下一讲**：[第 19 章　结合多重填补的敏感性分析](19-sensitivity-with-mi.html) —— 把敏感性参数装进多重填补的框架：δ 调整、模式混合填补、NAR FCS 与参照臂设计。
