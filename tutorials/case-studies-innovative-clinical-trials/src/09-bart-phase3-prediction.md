# 第 9 章　借助 BART 扩展纳入历史数据预测 Ⅲ 期结果

> 第 8 章把「检验统计量」本身当成学习对象；这一章换一个方向：**手里只有 Ⅱ 期尚未成熟的生存数据，能不能借助已完成的 Ⅲ 期历史数据，预测「如果继续随访到成熟，生存曲线会是什么样」？** 如果预测足够可靠，申办方就能更早判断治疗是否值得推进 Ⅲ 期，而不必等到事件数攒够。
>
> Bradley Hupf、Yinpu Li、Rachael Liu、Jianchang Lin 提出 **CoxBART**：保留 Cox 模型的比例风险结构，用 BART（Bayesian additive regression trees）的非参数树和模型替掉线性协变量项。模拟研究 S1/S2/S3 把 CoxBART 与 CoxLinear0、CoxLinear、RSF 比较；案例用 281 对历史「孪生」患者和 69 对内部「孪生」患者，预测内部 Ⅱ 期的成熟生存曲线，报告对照中位生存 12.2 个月、治疗 22.0 个月。
>
> 作者：Bradley Hupf、Yinpu Li、Rachael Liu、Jianchang Lin（印刷 156–172；9.1 方法 157–162、9.2 模拟 162–166、9.3 案例 166–169、9.4 讨论 169–170、参考文献 170–172）。
>
> **先打预防针**：这是**预测与决策支持**，不是用历史数据做确证性检验。CoxBART 仍然假设比例风险；案例数据是**生成的**（原书称 generated real data example），不是真实受试者记录；原书没有给出代码、模拟种子或受试者级数据，因此表 9.1 只能逐格转录，不能逐位复现。把「预测中位 22.0 个月」当成「治疗一定延长 9.8 个月」，是读这一章最容易犯的错。

## 学习目标

学完这一讲，你应该能：

1. 写出右删失生存数据 $(Y_i,\delta_i,X_i)$ 的含义，说明独立删失假设；
2. 写出 Cox 比例风险模型与偏似然，解释基线风险为什么可以不被指定；
3. 说出 Cox 模型的两个核心假设——比例风险与对数线性协变量效应——以及 CoxBART 只放松了哪一个；
4. 说出随机生存森林（RSF）怎样用终端节点的 Nelson–Aalen 估计构造集成累积风险；
5. 写出 BART 的树和模型 $f(x)=\sum_{m=1}^{M}\operatorname{Tree}(x;\mathcal T_m,\mathcal M_m)$，解释叶节点、分裂规则与分段常数；
6. 解释 BART 为什么用「小树 + 叶值收缩」而不是交叉验证来防过拟合；
7. 写出 BART 的树结构先验、叶值先验与稀疏 Dirichlet 分裂变量先验；
8. 解释 $\sigma_\mu\propto M^{-1/2}$ 怎样让 $\operatorname{Var}\{g(x)\}=M\sigma_\mu^2$ 不随树数 $M$ 变；
9. 写出 CoxBART 的 $h(t\mid x)=\lambda(t)\exp\{g(x)\}$ 与伪后验 $\Pi(g\mid D)\propto PL(g)\Pi(g)$；
10. 解释离散时间增广变量 $\phi_i$ 怎样把偏似然变成可抽样的积分似然；
11. 说出 log-Gamma 叶值先验、Half-Cauchy $\sigma_\mu$ 与近似 $\alpha_\mu=\sigma_\mu^{-2}+1/2,\ \beta_\mu=\sigma_\mu^{-2}$；
12. 描述 S1/S2/S3 的真实风险、共同特征生成机制、四种方法与积分均方误差；
13. 逐格读表 9.1，并指出 CoxBART **并非每一格都最好**；
14. 复述案例的 281/69 对、5000 个后验样本、97.5% 质量与 12.2/22.0 个月，并说明它能支持什么、不能支持什么。

## 先修检查

| 概念 | 一句话回顾 | 本讲用在哪里 |
|---|---|---|
| 右删失 | 只知道 $T_i$ 至少到 $Y_i$，不知道真实失效时间 | 数据 $D$ 的定义 |
| 独立删失 | 给定 $X$，$C_i$ 与 $T_i$ 独立 | 偏似然与生存估计的可识别性 |
| 生存函数 | $S(t\mid x)=P(T\gt t\mid X=x)$ | 预测目标 |
| 风险函数 | $h(t\mid x)=-d\log S(t\mid x)$ | Cox/BART 的建模对象 |
| 累积风险 | $H(t\mid x)=-\log S(t\mid x)$ | Nelson–Aalen 与 Cox 基线 |
| Cox 比例风险 | $h(t\mid x)=\lambda(t)\exp\{x^{\top}\beta\}$ | 第 9 章的出发点 |
| 偏似然 | 只对事件时间的排序建模，不指定基线风险 | CoxBART 的伪后验 |
| 风险集 | 在 $Y_i$ 时刻仍未失效、仍在观察的人 | 偏似然的分母 |
| Nelson–Aalen 估计 | $\hat\Lambda(t)=\sum_{t_l\le t}d_l/R_l$ | RSF 终端节点 |
| 决策树 | 用分裂规则把协变量空间切成矩形 | BART 的构建单元 |
| 集成学习 | 多棵树/多个学习器平均或相加 | RSF 与 BART |
| 贝叶斯非参数 | 不对 $f$ 指定有限维参数形式，而给先验 | BART 的定位 |
| 共轭先验 | 后验与先验同族，便于抽样 | 叶值正态先验 |
| Dirichlet 分布 | 概率向量上的分布 | 分裂变量的稀疏先验 |
| Gamma / log-Gamma | 正数上的分布；取对数后为 log-Gamma | CoxBART 叶值先验 |
| digamma / trigamma | $\psi(\alpha)=d\log\Gamma(\alpha)/d\alpha$，$\psi'(\alpha)$ 为其导数 | log-Gamma 的均值/方差 |
| Half-Cauchy | 正半轴上的重尾先验 | $\sigma_\mu$ 的先验 |
| MCMC / 切片抽样 | 从后验抽样本的数值方法 | CoxBART 的计算 |
| 积分均方误差 | $\int\int(\hat S-S_0)^2dt\,F_X(dx)$ | 表 9.1 的评价指标 |
| 分位数 | 生存时间分布的 10%、25%、50% 等切点 | 案例的多分位比较 |

## 9.1　生存数据、Cox 模型与机器学习

### 9.1.1　数据与目标

设 $(T_i,C_i)$ 分别是第 $i$ 位受试者的生存时间与删失时间。我们观测到（印刷 157）：

$$
D=\{(Y_i,\delta_i,X_i):i=1,\ldots,N\},\quad
Y_i=\min(T_i,C_i),\quad
\delta_i=I(T_i\le C_i),
$$

其中 $X_i\in\mathbb R^P$ 是协变量向量。$Y_i$ 是观测到的（右删失）生存时间，$\delta_i=1$ 表示观察到事件、$\delta_i=0$ 表示删失。目标是估计条件生存函数

$$
S_0(t\mid x)=P(T\gt t\mid X=x),
$$

以及对应的累积风险与风险函数

$$
H_0(t\mid x)=-\log S_0(t\mid x),\qquad
h_0(t\mid x)=\frac{d}{dt}H_0(t\mid x).
$$

本章全程假设**给定 $X_i$ 时删失时间 $C_i$ 与 $T_i$ 独立**。这不是「删失随机」，而是「删失不携带生存信息」：如果病情重的人更容易退出，独立删失就不成立，后面的偏似然和预测都会偏。

协变量可以包含治疗分组、预后标志物、反应指示变量等。案例里的 $X$ 还包括年龄、性别、吸烟、种族、基线肿瘤大小、肿瘤变化百分比与转移。注意：**治疗本身可以作为 $X$ 的一列**；CoxBART 学的是 $g(x)$ 的整个形状，不是只估计一个治疗系数。

### 9.1.2　生存分析概述：Cox 与机器学习

#### Cox 模型与偏似然

最常用的半参数模型是 Cox 比例风险模型（印刷 157–158）：

$$
h(t\mid x)=\lambda(t)\exp\{x^{\top}\beta\},
$$

其中 $\lambda(t)$ 是未指定的基线风险，$\beta$ 是回归系数。它有两个核心假设：

1. **比例风险**：任意两个人的风险比 $h(t\mid x_1)/h(t\mid x_2)=\exp\{(x_1-x_2)^{\top}\beta\}$ 不随 $t$ 变；
2. **对数线性**：协变量通过 $x^{\top}\beta$ 进入指数，效应是可加的线性组合。

因为 $\lambda(t)$ 没有参数形式，无法写完整似然；Cox 用**偏似然**只利用「谁在谁之前失效」的信息（印刷 158）：

$$
PL(\beta)=\prod_{i:\delta_i=1}
\frac{\exp\{x_i^{\top}\beta\}}
{\sum_{j\in\mathcal R_i}\exp\{x_j^{\top}\beta\}},
\qquad
\mathcal R_i=\{j:Y_j\ge Y_i\}.
$$

$\mathcal R_i$ 是 $Y_i$ 时刻的风险集：所有观察时间不短于 $Y_i$ 的人。每个事件贡献一个「该事件发生在 $i$ 而不是风险集里其他人」的条件概率；删失者不贡献分子，但仍留在风险集里。最大偏似然估计可用 Newton–Raphson 迭代求得。基线风险 $\lambda(t)$ 可以在估计 $\beta$ 后用 Breslow 或 Nelson–Aalen 型方法回估，但它不进入 $\beta$ 的偏似然。

> **关键区分**：CoxBART **放松的是第 2 条**（用 $g(x)$ 代替 $x^{\top}\beta$），**没有放松第 1 条**。它仍然假设 $h(t\mid x)=\lambda(t)\exp\{g(x)\}$，所以任意两个 $x$ 的风险比仍不随 $t$ 变。S3 模拟就是专门问：如果第 1 条也不成立，CoxBART 会损失多少？

#### 从 Cox 到随机生存森林

树方法不假设线性，也不假设比例风险。随机生存森林（RSF）把随机森林扩展到右删失数据（印刷 158–159）：

1. 生长许多二元生存树，每棵树递归地把样本分到终端节点；
2. 每个终端节点 $b$ 内，用 Nelson–Aalen 估计累积风险：
$$
\hat\Lambda_b(t)=\sum_{\{l:t_{l,b}\le t\}}\frac{d_{l,b}}{R_{l,b}},
$$
其中 $d_{l,b}$ 是节点 $b$ 在时间 $t_{l,b}$ 的事件数，$R_{l,b}$ 是该时刻的风险集大小；
3. 对新样本 $X_i$，把它沿树分流到终端节点，取该节点的 $\hat\Lambda_b$；对森林中所有树取平均，得到袋外（OOB）集成累积风险 $\hat\Lambda^{OOB}(t\mid X_i)$；
4. 生存曲线为 $\hat S(t\mid X_i)=\exp\{-\hat\Lambda^{OOB}(t\mid X_i)\}$。

RSF 的优点是几乎不依赖模型形式，预测稳健；缺点是变量重要性和区间估计不如贝叶斯模型直接，且纯数据驱动在小样本、强删失时可能不稳。本章把它作为「非参数机器学习」的对照。

### 9.1.3　BART：树之和、先验与正则化

#### 树和模型：把函数写成很多小树的叠加

BART 是一种贝叶斯非参数、基于树的集成预测方法（印刷 158–160）。它把未知函数 $f(x)$ 写成 $M$ 棵决策树之和：

$$
Y=f(x)+\epsilon,\qquad
f(x)=\sum_{m=1}^{M}\operatorname{Tree}(x;\mathcal T_m,\mathcal M_m),
\qquad
\epsilon\sim N(0,\sigma^2),
$$

其中 $\mathcal T_m$ 是第 $m$ 棵树的拓扑结构与分裂规则，$\mathcal M_m=\{\mu_{ml}\}$ 是该树各叶节点的预测值。若 $x$ 落入树 $m$ 的叶节点 $l$，则 $\operatorname{Tree}(x;\mathcal T_m,\mathcal M_m)=\mu_{ml}$。

每棵树都诱导出协变量空间的一个划分：在每个等价类（矩形）上，树输出一个常数。图 9.1 是原书的示意图：根节点按 $X_1\le 0.4$ 分裂，左枝再按 $X_2\le 0.7$ 分裂，得到三个叶子 $\eta_1,\eta_2,\eta_3$；右图把这三个常数画在单位正方形上。

> **读法**：单棵树是「分段常数」，不平滑；但 $M$ 棵树相加后，边界可以互相错开、台阶可以叠加，整体 $g(x)$ 能逼近复杂的非线性曲面。BART 不是「一棵大树」，而是「很多棵小树」——每棵树只允许很浅、每个叶子只允许很少样本，单棵树是弱学习器，靠集成和先验收缩来防过拟合。

#### 先验：让每棵树都「小」且「弱」

BART 的贝叶斯结构由两个先验组成（印刷 160–161）：

$$
\mathcal T_m\stackrel{i.i.d.}{\sim}\pi_{\mathcal T},\qquad
\mu_{ml}\stackrel{i.i.d.}{\sim}\pi_{\mathcal M}\ \text{given}\ \{\mathcal T_m\}.
$$

**（1）树结构先验。** 从深度 $d=0$ 的单个根节点开始；一个节点成为分支的概率是

$$
\frac{\gamma}{(1+d)^{\beta}},
$$

否则成为叶节点。若成为分支，就在深度 $d+1$ 加两个子节点，并对所有节点递归。深度越大，继续分裂的概率越小，所以树自然长得浅。常用默认值使大多数树只有 1–3 层。

**（2）叶值先验。** 标准 BART 取

$$
\mu_{ml}\sim N(0,\sigma_\mu^2),\qquad
\sigma_\mu\propto M^{-1/2}.
$$

这样

$$
\operatorname{Var}\{g(x)\}=\operatorname{Var}\left\{\sum_{m=1}^{M}\mu_{ml}\right\}
=M\sigma_\mu^2
$$

不随树数 $M$ 变：增加树只增加「分辨率」，不自动增加函数的先验方差。原书用 $\sigma_\mu=1.5/\sqrt M$ 这一档，于是 $M\sigma_\mu^2=2.25$，在 log 风险尺度上是一个相当宽的先验。

**（3）分裂变量先验。** 每个分支 $b$ 先选变量 $j_b$，再在祖先节点给出的超矩形 $(L_j,R_j)$ 内选切点 $C_b$：

$$
j_b\sim\operatorname{Categorical}(s),\qquad
C_b\mid j_b,(\text{祖先切点})\sim\operatorname{Uniform}(L_j,R_j).
$$

稀疏性来自 Dirichlet 先验（印刷 161）：

$$
s\sim\operatorname{Dirichlet}\left(\frac{\alpha}{P},\ldots,\frac{\alpha}{P}\right),
\qquad
\frac{\alpha}{\alpha+P}\sim\operatorname{Beta}(0.5,1).
$$

这个先验鼓励 $s$ 集中在少数几个变量上：大多数变量的分裂概率接近 0，少数相关变量得到较大的概率。它不是硬变量选择，而是「软稀疏」——后验仍会给弱变量一些小权重，但不会让它们主导拟合。

> **为什么不需要交叉验证？** 树的深度、叶值大小、分裂变量都由先验控制；先验是「低信息」的默认设置，用贝叶斯后验自动做正则化。BART 的调参主要是 $M$、$\sigma_\mu$ 的先验尺度、树深度参数；原书强调它在很多问题上用默认值就能给出合理拟合，但这不等于「没有假设」。

```html
<div class="viz" data-viz id="viz-09-tree">
  <div class="viz-head">
    <p class="viz-title">图 9.1　一棵树怎样把协变量空间切成常数块</p>
    <p class="viz-sub">对应原书图 9.1（印刷 159）。左：深度 2 的决策树；右：同一棵树在单位正方形上的划分。拖动阈值与查询点，看 $x$ 落入哪个叶子、$f(x)$ 取哪个常数。叶子数值为教学示意，不是原书拟合结果。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v9-c1">根分裂 $X_1\le c_1$：<span id="v9-c1-val">0.40</span></label>
        <input id="v9-c1" type="range" min="0.10" max="0.90" step="0.01" value="0.40">
      </div>
      <div class="ctl">
        <label for="v9-c2">左枝分裂 $X_2\le c_2$：<span id="v9-c2-val">0.70</span></label>
        <input id="v9-c2" type="range" min="0.10" max="0.90" step="0.01" value="0.70">
      </div>
      <div class="ctl">
        <label for="v9-q1">查询点 $x_1$：<span id="v9-q1-val">0.25</span></label>
        <input id="v9-q1" type="range" min="0" max="1" step="0.01" value="0.25">
      </div>
      <div class="ctl">
        <label for="v9-q2">查询点 $x_2$：<span id="v9-q2-val">0.85</span></label>
        <input id="v9-q2" type="range" min="0" max="1" step="0.01" value="0.85">
      </div>
    </div>
    <svg id="v9-tree-svg" viewBox="0 0 800 350" style="width:100%;height:auto;display:block"></svg>
    <div class="viz-readout prose" id="v9-tree-readout"></div>
  </div>
</div>
<script>
(function () {
  var NS = "http://www.w3.org/2000/svg";
  function el(tag, attrs, parent) {
    var e = document.createElementNS(NS, tag);
    attrs = attrs || {};
    for (var k in attrs) {
      if (k === "text") e.textContent = attrs[k];
      else e.setAttribute(k, attrs[k]);
    }
    if (parent) parent.appendChild(e);
    return e;
  }
  function fmt2(v) { return v.toFixed(2); }
  function init() {
    var host = document.getElementById("viz-09-tree");
    if (!host) return;
    var svg = document.getElementById("v9-tree-svg");
    var c1 = document.getElementById("v9-c1");
    var c2 = document.getElementById("v9-c2");
    var q1 = document.getElementById("v9-q1");
    var q2 = document.getElementById("v9-q2");
    var read = document.getElementById("v9-tree-readout");
    var vals = {
      c1: document.getElementById("v9-c1-val"),
      c2: document.getElementById("v9-c2-val"),
      q1: document.getElementById("v9-q1-val"),
      q2: document.getElementById("v9-q2-val")
    };
    var LEAF = { eta1: 0.8, eta2: 1.5, eta3: -0.6 };
    var COL = {
      eta1: "var(--series-1)",
      eta2: "var(--series-2)",
      eta3: "var(--series-3)"
    };
    function node(g, cx, cy, r, label, fill) {
      el("circle", { cx: cx, cy: cy, r: r, fill: fill || "var(--surface-2)",
                     stroke: "var(--line-strong)", "stroke-width": 1.4 }, g);
      el("text", { x: cx, y: cy + 4, "text-anchor": "middle", "font-size": 13,
                   fill: "var(--ink-1)", "font-family": "ui-monospace, Menlo, monospace",
                   text: label }, g);
    }
    function draw() {
      var C1 = +c1.value, C2 = +c2.value, Q1 = +q1.value, Q2 = +q2.value;
      vals.c1.textContent = fmt2(C1);
      vals.c2.textContent = fmt2(C2);
      vals.q1.textContent = fmt2(Q1);
      vals.q2.textContent = fmt2(Q2);
      svg.innerHTML = "";
      var g = el("g", {}, svg);
      // ---- 左：树 ----
      var root = { x: 190, y: 62 }, lc = { x: 105, y: 138 },
          rc = { x: 275, y: 138 }, l1 = { x: 48, y: 218 }, l2 = { x: 162, y: 218 };
      el("line", { x1: root.x, y1: root.y + 24, x2: lc.x, y2: lc.y - 24,
                   stroke: "var(--line-strong)", "stroke-width": 1.6 }, g);
      el("line", { x1: root.x, y1: root.y + 24, x2: rc.x, y2: rc.y - 24,
                   stroke: "var(--line-strong)", "stroke-width": 1.6 }, g);
      el("line", { x1: lc.x, y1: lc.y + 24, x2: l1.x, y2: l1.y - 24,
                   stroke: "var(--line-strong)", "stroke-width": 1.6 }, g);
      el("line", { x1: lc.x, y1: lc.y + 24, x2: l2.x, y2: l2.y - 24,
                   stroke: "var(--line-strong)", "stroke-width": 1.6 }, g);
      node(g, root.x, root.y, 28, "X1≤" + fmt2(C1));
      node(g, lc.x, lc.y, 28, "X2≤" + fmt2(C2));
      node(g, rc.x, rc.y, 27, "η3", COL.eta3);
      node(g, l1.x, l1.y, 24, "η1", COL.eta1);
      node(g, l2.x, l2.y, 24, "η2", COL.eta2);
      el("text", { x: 138, y: 111, "text-anchor": "middle", "font-size": 11,
                   fill: "var(--ink-3)", text: "是" }, g);
      el("text", { x: 241, y: 111, "text-anchor": "middle", "font-size": 11,
                   fill: "var(--ink-3)", text: "否" }, g);
      el("text", { x: 48, y: 262, "text-anchor": "middle", "font-size": 11,
                   fill: "var(--ink-2)", text: "η1=0.8" }, g);
      el("text", { x: 162, y: 262, "text-anchor": "middle", "font-size": 11,
                   fill: "var(--ink-2)", text: "η2=1.5" }, g);
      el("text", { x: 275, y: 184, "text-anchor": "middle", "font-size": 11,
                   fill: "var(--ink-2)", text: "η3=-0.6" }, g);

      // ---- 右：划分 ----
      var bx = 455, by = 55, bw = 320, bh = 250;
      var px = bx + bw * C1;
      var py = by + bh * (1 - C2);
      el("rect", { x: bx, y: by, width: px - bx, height: py - by,
                   fill: COL.eta2, opacity: 0.12, stroke: "none" }, g);
      el("rect", { x: bx, y: py, width: px - bx, height: by + bh - py,
                   fill: COL.eta1, opacity: 0.12, stroke: "none" }, g);
      el("rect", { x: px, y: by, width: bx + bw - px, height: bh,
                   fill: COL.eta3, opacity: 0.12, stroke: "none" }, g);
      el("rect", { x: bx, y: by, width: bw, height: bh,
                   fill: "none", stroke: "var(--line-strong)", "stroke-width": 1.4 }, g);
      el("line", { x1: px, y1: by, x2: px, y2: by + bh,
                   stroke: "var(--series-4)", "stroke-width": 2 }, g);
      el("line", { x1: bx, y1: py, x2: px, y2: py,
                   stroke: "var(--series-4)", "stroke-width": 2 }, g);
      el("text", { x: (bx + px) / 2, y: (by + py) / 2,
                   "text-anchor": "middle", "font-size": 14, fill: "var(--ink-1)",
                   "font-family": "ui-monospace, Menlo, monospace", text: "η2" }, g);
      el("text", { x: (bx + px) / 2, y: (py + by + bh) / 2,
                   "text-anchor": "middle", "font-size": 14, fill: "var(--ink-1)",
                   "font-family": "ui-monospace, Menlo, monospace", text: "η1" }, g);
      el("text", { x: (px + bx + bw) / 2, y: by + bh / 2,
                   "text-anchor": "middle", "font-size": 14, fill: "var(--ink-1)",
                   "font-family": "ui-monospace, Menlo, monospace", text: "η3" }, g);
      var qx = bx + bw * Q1, qy = by + bh * (1 - Q2);
      el("circle", { cx: qx, cy: qy, r: 9, fill: "var(--surface-1)",
                     stroke: "var(--ink-1)", "stroke-width": 1.2 }, g);
      var leaf;
      if (Q1 <= C1) leaf = (Q2 <= C2) ? "eta1" : "eta2";
      else leaf = "eta3";
      el("circle", { cx: qx, cy: qy, r: 5.5, fill: COL[leaf] }, g);
      el("text", { x: bx + bw / 2, y: by + bh + 22, "text-anchor": "middle",
                   "font-size": 12, fill: "var(--ink-2)", text: "x1 →" }, g);
      el("text", { x: bx - 16, y: by + bh / 2, "text-anchor": "middle",
                   "font-size": 12, fill: "var(--ink-2)",
                   transform: "rotate(-90 " + (bx - 16) + " " + (by + bh / 2) + ")",
                   text: "x2 →" }, g);

      var label = { eta1: "η1", eta2: "η2", eta3: "η3" }[leaf];
      var value = LEAF[leaf];
      var cond;
      if (leaf === "eta3") cond = "x1=" + fmt2(Q1) + " 大于 c1=" + fmt2(C1) +
        "，走根节点的「否」枝，直接到 η3";
      else if (leaf === "eta1") cond = "x1=" + fmt2(Q1) + " 不大于 c1=" + fmt2(C1) +
        "，且 x2=" + fmt2(Q2) + " 不大于 c2=" + fmt2(C2) + "，到 η1";
      else cond = "x1=" + fmt2(Q1) + " 不大于 c1=" + fmt2(C1) +
        "，但 x2=" + fmt2(Q2) + " 大于 c2=" + fmt2(C2) + "，到 η2";
      read.innerHTML = "<b>查询点 (x1, x2) = (" + fmt2(Q1) + ", " + fmt2(Q2) +
        ")。</b> " + cond + "。单棵树在该叶子上输出常数 <b>f(x)=" +
        value.toFixed(1) + "</b>。改变阈值时，划分线与树的分裂同步移动；BART 把 " +
        "<i>M</i> 棵这样的树相加，再通过先验让每棵树只贡献一小块，得到比单棵树平滑得多的 <i>g</i>(x)。";
      if (window.Cases && window.Cases.typeset) window.Cases.typeset(host);
    }
    [c1, c2, q1, q2].forEach(function (s) { s.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 9.1 读法**：先把 $c_1$ 拖到 0.9，看右图竖线右移、左图根节点的「否」枝变宽；再把 $c_2$ 拖到 0.1，看左下的 η1 区域缩小。查询点在左上半区时落到 η2，在左下半区落到 η1，在右半区落到 η3。**树只做「分区 + 常数」；BART 的灵活性来自很多棵树的叠加，不来自单棵树本身。**

### 9.1.4　CoxBART：把 BART 放进 Cox 偏似然

#### 模型与伪后验

CoxBART 保留 Cox 的比例风险结构，但把线性项换成 BART（印刷 161–162）：

$$
h(t\mid x)=\lambda(t)\exp\{g(x)\},\qquad
g\sim\operatorname{BART}(\pi_{\mathcal T},\pi_{\mathcal M}).
$$

其中 $\lambda(t)$ 仍是非参数基线风险，$g(x)$ 是树和模型。偏似然变成

$$
PL(g)=\prod_{i:\delta_i=1}
\frac{\exp\{g(X_i)\}}{\sum_{j\in\mathcal R_i}\exp\{g(X_j)\}}.
$$

因为 $PL(g)$ 不是完整数据的似然，作者把它与先验结合，定义**伪后验**：

$$
\Pi(g\mid D)\propto PL(g)\,\Pi(g).
$$

这不是标准的贝叶斯后验：它没有对基线风险 $\lambda(t)$ 做完整的概率建模，也没有把删失机制写进似然。它的合法性来自下面的离散时间表示。

#### 离散时间增广：为什么偏似然可以抽样

考虑离散时间比例风险模型（印刷 162）：

$$
S(t\mid x)=\exp\left\{e^{g(x)}\sum_{t_i\le t}\phi_i\right\},
$$

其中 $\phi_i$ 是每个事件时间点的基线风险增量。给 $\phi=(\phi_1,\ldots,\phi_N)$ 一个依赖数据的非正常先验：

$$
\pi(\phi_1,\ldots,\phi_N)\propto
\sum_{i=2}^{N}\left\{\delta_i\phi_i^{-1}+(1-\delta_i)\delta_0(\phi_i)\right\},
$$

$\delta_0(\cdot)$ 是 0 处的点质量。在这个模型下，把 $\phi$ 积分掉，得到的 $g$ 的积分似然正好是 $PL(g)$。给定 $(g,D)$，各 $\phi_i$ 条件独立：

$$
\phi_i\mid g,D\stackrel{ind}{\sim}
\operatorname{Gamma}\left(1,\sum_{j\in\mathcal R_i}\exp\{g(X_j)\}\right).
$$

> **读法**：这句话是 CoxBART 计算的核心。我们本来只想抽 $g$，但 $PL(g)$ 的表达式不容易直接构造 MCMC；于是**引入辅助变量 $\phi_i$**，在增广空间里 $\phi_i$ 有简单的 Gamma 条件分布，$g$ 的条件分布也可以用 BART 的 Gibbs 步骤抽。抽完 $\phi$ 后把它积分掉，留下的边缘分布就是偏似然。原书把 $\phi_i$ 的率写成 $\sum_{j\in\mathcal R_i}\exp\{g(X_i)\}$，按风险集定义应为 $g(X_j)$；这是排版/OCR 的指标问题（见问题记录）。

#### 叶值先验：log-Gamma、Half-Cauchy 与近似

CoxBART 的叶值先验不是标准 BART 的正态，而是 log-Gamma（印刷 162）：

$$
\mu_{ml}\sim\log\text{-Gamma}(\alpha_\mu,\beta_\mu).
$$

原书说，为让 $\mu_{ml}$ 的「均值为 0」，设

$$
\log\beta_\mu=\psi(\alpha_\mu),
$$

其中 $\psi(\alpha)=d\log\Gamma(\alpha)/d\alpha$ 是 digamma 函数。$\mu_{ml}$ 的方差为

$$
\sigma_\mu^2=\psi'(\alpha_\mu),
$$

$\psi'$ 是 trigamma 函数。再给尺度参数一个 Half-Cauchy 先验：

$$
\sigma_\mu\sim\operatorname{Half\text{-}Cauchy}\left(0,\frac{1.5}{\sqrt M}\right),
$$

并用切片抽样更新 $\sigma_\mu$。当 $\sigma_\mu$ 较小时，可用近似

$$
\alpha_\mu=\sigma_\mu^{-2}+\frac12,\qquad
\beta_\mu=\sigma_\mu^{-2}.
$$

**这里要停一下。** log-Gamma 的支撑是 $(0,\infty)$，所以 $\mu_{ml}$ 永远为正，**不可能**有 $E[\mu_{ml}]=0$。方程 $\log\beta_\mu=\psi(\alpha_\mu)$ 实际给出的是

$$
E[\log\mu_{ml}]=\psi(\alpha_\mu)-\log\beta_\mu=0,
$$

即「对数值的均值为 0」，不是「$\mu$ 的均值为 0」。原书的「mean 0」是表述不严谨；本讲按公式把它理解为「log 尺度中心为 0」。这也解释了为什么 CoxBART 的叶值全为正：$g(x)$ 是若干正叶值之和，$\exp\{g(x)\}\gt 1$，基线风险 $\lambda(t)$ 需要相应调整。读这一节时不要把 log-Gamma 当成「以 0 为中心的正态」。

> **为什么用 log-Gamma？** 它保证叶值为正，适合「风险乘子」的建模；Half-Cauchy 让 $\sigma_\mu$ 有重尾，数据可以把它推到较小（强收缩）或较大（弱收缩）。代价是：先验不再是共轭正态，MCMC 更复杂；而且「全为正的叶值」本身是一个很强的结构性假设，不是无信息的。

## 9.2　模拟研究：S1、S2、S3 与表 9.1

### 9.2.1　三种真实风险

原书用三个模拟设定比较模型（印刷 162–164）。每个设定都有 $N=300$、$P=10$，特征生成机制相同：

- $x_1,x_2,x_3\sim\operatorname{Unif}(0,1)$；
- $x_4\sim\operatorname{Bin}(p_x)$ 是反应指示变量，$p_x=\operatorname{expit}\{g(X)\}$，
$$
g(X)=\frac{1}{10}x_1x_3+|x_2-1|-0.5,
$$
使 $p_x$ 大约在 0.38–0.64；
- $x_5\sim\operatorname{Bin}(0.5)$；
- $x_j,j\gt 5\sim\operatorname{Unif}(0,1)$。

**S1：半参数指数/非线性指数。** 风险为

$$
h(t\mid x)=\exp\{f(x)\},
$$

$$
f_{ctr}(x)=\sin(\pi x_1x_2)+2(x_3-0.5)^2+x_4+0.5x_5,
$$

$$
f_{trt}(x)=0.5\left(\sin(\pi x_1)+\sin(\pi x_2)\right)
-2.5(x_3-0.5)^2-1.2x_4+0.5x_5x_2^2.
$$

这是指数分布（风险不随时间变），但 $f$ 含交互、二次项和三角函数，线性 Cox 会错设。

**S2：非参数/非线性 Cox。** 风险为

$$
h(t\mid x)=\exp\{f(x)\}h(t),
$$

$f_{ctr}$、$f_{trt}$ 与 S1 相同，$h(t)$ 是未指定的基线风险。比例风险成立，但协变量效应是非线性的。**原书没有给出 $h(t)$ 的具体形式**；因此 S2 的真实生存曲线不能从本章文字逐位复现。本讲的 R 脚本用一个明确标注的 Weibull 基线做教学演示，不冒充原书设定（见问题记录）。

**S3：违背 Cox 假定的 Weibull 半参数。** 该设定改编自文献 [10]，作者说它「强烈违背比例风险假定」（印刷 164）。对照与治疗组的生存时间都服从 Weibull，率参数为

$$
\kappa(x)=0.7+1.3x_7,
$$

对照组的第二参数为

$$
s_{ctr}(x)=1+0.25\sum_{j=1}^{6}x_j+2.5x_7,
$$

治疗组为

$$
s_{trt}(x)=1.25+0.25\left(x_1+0.4x_2+1.5x_3+1.2x_4+x_5+x_6\right)+4x_7.
$$

> **参数命名的坑**：原书把第二参数叫「scale parameter」。如果它真的是 Weibull 的 scale，而两臂的 shape 都是 $\kappa(x)$，那么条件风险比
> $$h_{trt}(t\mid x)/h_{ctr}(t\mid x)=(s_{ctr}/s_{trt})^{\kappa(x)}$$
> 不随 $t$ 变，比例风险反而成立，和作者「强烈违背」的说法矛盾。按「$\kappa$ 是 rate、第二参数是 shape」的读法复算，风险比会随 $t$ 明显变化（R 脚本中一个示例 $x$ 从 $t=1$ 的 1.30 变到 $t=20$ 的 12.69），才与「强违背」一致。故本讲把第二参数按 shape 使用；这是原书参数命名的歧义，不是我们要「修正」作者的结果。

### 9.2.2　四种方法与评价指标

原书比较四种方法（印刷 163–164）：

| 方法 | 模型 | 说明 |
|---|---|---|
| CoxLinear0 | $h(t\mid x)=h_0(t)\exp\{\beta x_4\}$ | 只用反应指示变量，作为「只用最少信息」的基准 |
| CoxLinear | $h(t\mid x)=h_0(t)\exp\{x^{\top}\beta\}$ | 用全部 10 个协变量的线性 Cox |
| RSF | 随机生存森林 | 完全非参数，不假设 PH |
| CoxBART | $h(t\mid x)=\lambda(t)\exp\{g(x)\}$，$g\sim$ BART | 保留 PH，放松线性 |

评价指标是**积分均方误差**（印刷 164）：

$$
MSE=\int\int_0^{T_{max}}
\left(\hat S(t\mid x)-S_0(t\mid x)\right)^2dt\,F_X(dx),
$$

其中 $F_X$ 是预测变量的真实分布，$T_{max}$ 是样本中最大观测生存时间。实际计算用 $N'=100$ 名新受试者和 500 个时间点的网格近似：

$$
\widehat{MSE}=\frac{1}{N'}\sum_{i=1}^{N'}
\int_0^{T_{max}}
\left(\hat S(t\mid X_i^*)-S_0(t\mid X_i^*)\right)^2dt.
$$

表 9.1 的每个条目都**相对于该列表现最好的方法**：最好者的结果为 1.00，其它方法的数值是它的倍数。所以 1.04 表示「比最好者高 4% 的积分 MSE」，2.67 表示「高 167%」，不是「准确率 2.67 倍」。

### 9.2.3　表 9.1 逐格读

表 9.1（印刷 166）的完整转录如下。列名中的「均值/中位数」指**跨模拟重复的积分 MSE 的均值/中位数**，不是生存时间的均值/中位数。

| 设定 | 方法 | 平均时间（分钟） | 治疗组 IMSE 均值 | 治疗组 IMSE 中位 | 对照组 IMSE 均值 | 对照组 IMSE 中位 |
|---|---|---:|---:|---:|---:|---:|
| S1 | CoxBART | 2.45 | 1.04 | 1.00 | 1.00 | 1.00 |
| S1 | RSF | 5.03 | 1.25 | 1.54 | 1.44 | 1.45 |
| S1 | CoxLinear0 | 0.06 | 1.00 | 1.26 | 2.27 | 2.33 |
| S1 | CoxLinear | 0.06 | 1.46 | 1.83 | 1.15 | 1.20 |
| S2 | CoxBART | 3.31 | 1.05 | 1.00 | 1.00 | 1.00 |
| S2 | RSF | 2.66 | 1.04 | 1.26 | 1.45 | 1.50 |
| S2 | CoxLinear0 | 0.01 | 1.00 | 1.25 | 2.55 | 2.67 |
| S2 | CoxLinear | 0.01 | 1.58 | 2.00 | 1.79 | 1.81 |
| S3 | CoxBART | 3.38 | 1.00 | 1.00 | 1.27 | 1.19 |
| S3 | RSF | 2.75 | 1.21 | 1.20 | 1.00 | 1.00 |
| S3 | CoxLinear0 | 0.01 | 2.36 | 2.40 | 1.88 | 1.93 |
| S3 | CoxLinear | 0.02 | 1.24 | 1.36 | 1.23 | 1.92 |

读表要点：

- **S1、S2（PH 成立）**：CoxBART 在「治疗组中位」「对照组均值」「对照组中位」三列都是 1.00；但在**治疗组均值**列，CoxBART 是 1.04/1.05，CoxLinear0 才是 1.00。原书说 CoxBART「在均值或中位数上最好」，不是「每一格都最好」——这句话必须逐格核对。
- **S2 治疗组均值**：RSF 1.04 与 CoxBART 1.05 几乎持平，CoxLinear0 1.00 最好。说明「只用反应指示变量」在 S2 的均值指标上并不差；这和 S2 的 $f$ 里 $x_4$ 的系数较小有关，也提醒我们：**基准模型不一定处处差**。
- **S3（PH 违背）**：治疗组 CoxBART 均值/中位都是 1.00，最好；对照组 RSF 是 1.00，CoxBART 是 1.27/1.19，排第二。原书说 CoxBART「performs reasonably well」，不是「仍然全面最好」。CoxLinear 在 S3 对照中位是 1.92，CoxLinear0 是 1.93，明显变差；这与「PH 违背时线性 Cox 退化」一致。
- **计算时间**：CoxBART 约 2.45–3.38 分钟，RSF 2.66–5.03 分钟；CoxLinear0/CoxLinear 只要 0.01–0.06 分钟。CoxBART 比线性 Cox 慢 40–300 倍，和 RSF 同一量级。表里的「平均时间」是原书环境下的实现时间，不能直接搬到你的机器上。
- **S1 的 CoxLinear 对照均值 1.15 反而优于 CoxBART 的 1.00？** 不，1.15 大于 1.00，CoxBART 仍更好；但 CoxLinear 的 1.15 比 CoxLinear0 的 2.27 好，说明「用全部协变量做线性模型」在 S1 对照上虽错设，仍比只用反应变量强。**不要用单一排序替代逐格比较。**

```html
<div class="viz" data-viz id="viz-09-performance">
  <div class="viz-head">
    <p class="viz-title">图 9.2（本讲）　表 9.1 的相对积分 MSE 与计算时间</p>
    <p class="viz-sub">逐格取自表 9.1（印刷 166）。切换设定、治疗/对照与指标；柱高是「相对于该列最好方法」的倍数（最好=1.00），越低越好；时间模式为分钟。所有数字是原书模拟结果，不是本讲重跑。注意这是本讲图 9.2，不是原书图 9.2；原书图 9.2 是三个设定的真实生存曲线，见 9.2.4。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v9-scenario">模拟设定</label>
        <select id="v9-scenario">
          <option value="S1">S1：指数 / 非线性</option>
          <option value="S2">S2：非参数 Cox</option>
          <option value="S3">S3：Weibull，违背 PH</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v9-endpoint">比较组</label>
        <select id="v9-endpoint">
          <option value="trt">治疗组</option>
          <option value="ctl">对照组</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v9-metric">指标</label>
        <select id="v9-metric">
          <option value="mean">相对 IMSE · 均值</option>
          <option value="median">相对 IMSE · 中位数</option>
          <option value="time">平均计算时间（分钟）</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v9-perf" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v9-perf-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>CoxBART</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>RSF</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>CoxLinear0（仅反应）</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>CoxLinear（全协变量）</span>
    </div>
  </div>
</div>
<script>
(function () {
  var DATA = {
    S1: {
      trt: {
        mean:   { coxbart: 1.04, rsf: 1.25, lin0: 1.00, lin: 1.46 },
        median: { coxbart: 1.00, rsf: 1.54, lin0: 1.26, lin: 1.83 },
        time:   { coxbart: 2.45, rsf: 5.03, lin0: 0.06, lin: 0.06 }
      },
      ctl: {
        mean:   { coxbart: 1.00, rsf: 1.44, lin0: 2.27, lin: 1.15 },
        median: { coxbart: 1.00, rsf: 1.45, lin0: 2.33, lin: 1.20 },
        time:   { coxbart: 2.45, rsf: 5.03, lin0: 0.06, lin: 0.06 }
      }
    },
    S2: {
      trt: {
        mean:   { coxbart: 1.05, rsf: 1.04, lin0: 1.00, lin: 1.58 },
        median: { coxbart: 1.00, rsf: 1.26, lin0: 1.25, lin: 2.00 },
        time:   { coxbart: 3.31, rsf: 2.66, lin0: 0.01, lin: 0.01 }
      },
      ctl: {
        mean:   { coxbart: 1.00, rsf: 1.45, lin0: 2.55, lin: 1.79 },
        median: { coxbart: 1.00, rsf: 1.50, lin0: 2.67, lin: 1.81 },
        time:   { coxbart: 3.31, rsf: 2.66, lin0: 0.01, lin: 0.01 }
      }
    },
    S3: {
      trt: {
        mean:   { coxbart: 1.00, rsf: 1.21, lin0: 2.36, lin: 1.24 },
        median: { coxbart: 1.00, rsf: 1.20, lin0: 2.40, lin: 1.36 },
        time:   { coxbart: 3.38, rsf: 2.75, lin0: 0.01, lin: 0.02 }
      },
      ctl: {
        mean:   { coxbart: 1.27, rsf: 1.00, lin0: 1.88, lin: 1.23 },
        median: { coxbart: 1.19, rsf: 1.00, lin0: 1.93, lin: 1.92 },
        time:   { coxbart: 3.38, rsf: 2.75, lin0: 0.01, lin: 0.02 }
      }
    }
  };
  function init() {
    var host = document.getElementById("viz-09-performance");
    var canvas = document.getElementById("v9-perf");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var scenarioSel = document.getElementById("v9-scenario");
    var endpointSel = document.getElementById("v9-endpoint");
    var metricSel = document.getElementById("v9-metric");
    var read = document.getElementById("v9-perf-readout");
    var KEYS = ["coxbart", "rsf", "lin0", "lin"];
    var NAMES = ["CoxBART", "RSF", "CoxL0", "CoxL"];
    var COLORS = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];
    var ENDLABEL = { trt: "治疗组", ctl: "对照组" };

    function draw() {
      var sc = scenarioSel.value, ep = endpointSel.value, mt = metricSel.value;
      var d = DATA[sc][ep][mt];
      var isTime = mt === "time";
      var chart = new C.Chart(canvas, {
        height: 320,
        margin: { top: 20, right: 18, bottom: 52, left: 62 },
        xDomain: [-0.6, 3.6],
        yDomain: isTime ? [0, 6] : [0, 3],
        yTickValues: isTime ? [0, 1, 2, 3, 4, 5, 6] : [0, 0.5, 1, 1.5, 2, 2.5, 3],
        xTickValues: [0, 1, 2, 3],
        xFormat: function (v) {
          var i = Math.round(v);
          return (i >= 0 && i < 4) ? NAMES[i] : "";
        },
        yFormat: function (v) { return isTime ? v.toFixed(2) : v.toFixed(1); },
        xLabel: "方法",
        yLabel: isTime ? "平均时间（分钟）" : "相对积分 MSE（最好=1.00）"
      }).setScales([], []).axes();
      var vals = KEYS.map(function (k) { return d[k]; });
      for (var i = 0; i < 4; i++) {
        chart.rect(i - 0.30, 0, 0.60, vals[i], { color: COLORS[i], radius: 2 });
        chart.text(chart.x(i), chart.y(vals[i]) - 8,
                   vals[i].toFixed(isTime ? 2 : 2),
                   { anchor: "middle", size: 10, color: "var(--ink-2)" });
      }
      if (!isTime) {
        chart.hline(1.0, { color: "var(--line-strong)", dash: "4 4", label: "该列最好 = 1.00" });
      }
      var bestIdx = vals.indexOf(Math.min.apply(null, vals));
      var lines = KEYS.map(function (k, i) {
        return NAMES[i] + " " + vals[i].toFixed(2);
      }).join("；");
      var note = "";
      if (!isTime) {
        note = "本列最好的是 <b>" + NAMES[bestIdx] + "</b>（" +
          vals[bestIdx].toFixed(2) + "）。";
        if (sc !== "S3" && ep === "trt" && mt === "mean") {
          note += " 注意这不是 CoxBART：CoxBART 为 " + d.coxbart.toFixed(2) +
            "，CoxLinear0 为 " + d.lin0.toFixed(2) + "。原书说 CoxBART 在「均值或中位数」上最好，指的是它至少在其中一个指标最好，而不是每一格都第一。";
        } else if (sc === "S3" && ep === "ctl") {
          note += " 这是 CoxBART 不是全面最好的典型格：对照组 RSF=1.00，CoxBART=" +
            d.coxbart.toFixed(2) + "（中位 " + DATA.S3.ctl.median.coxbart.toFixed(2) +
            "），排第二；作者只说「reasonably well」。";
        } else if (sc === "S2" && ep === "trt" && mt === "mean") {
          note += " RSF " + d.rsf.toFixed(2) + " 与 CoxBART " + d.coxbart.toFixed(2) +
            " 几乎持平，CoxLinear0 反而最好；说明基准模型并非处处差。";
        } else {
          note += " CoxBART=" + d.coxbart.toFixed(2) + "；数值越低越好，>1 表示比最好者更差。";
        }
      } else {
        note = "CoxBART " + d.coxbart.toFixed(2) + " 分钟，RSF " + d.rsf.toFixed(2) +
          " 分钟，线性 Cox " + d.lin0.toFixed(2) + "–" + d.lin.toFixed(2) +
          " 分钟。CoxBART 比线性 Cox 慢几十到几百倍，和 RSF 同一量级；表中时间依赖原书实现环境，不能直接外推到你的机器。";
      }
      read.innerHTML = "<b>" + sc + " · " + ENDLABEL[ep] + " · " +
        (isTime ? "平均计算时间" : (mt === "mean" ? "IMSE 均值" : "IMSE 中位数")) +
        "。</b> " + lines + "。" + note;
    }
    scenarioSel.addEventListener("change", draw);
    endpointSel.addEventListener("change", draw);
    metricSel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 9.2 读法**：先切到 S1、治疗组、IMSE 均值，看 CoxBART 1.04 与 CoxLinear0 1.00——CoxBART 在这一格不是最好；再切到 S3、对照组，看 RSF 1.00、CoxBART 1.27/1.19。然后把指标切到「计算时间」，比较 CoxBART 与线性 Cox 的数量级差异。**这张图的主要作用不是记排名，而是让你看到「最好」是逐列、逐指标定义的。**

### 9.2.4　原书图 9.2：真实生存曲线的样子

原书图 9.2（印刷 165）对每个设定、每个治疗组随机抽 10 个 $X_i$，画出真实 $S(t\mid X_i)$。读图要点：

- 两个治疗组的曲线**相互重叠**；也就是说，边际上看治疗效应并不悬殊，预测难在个体层面的非线性结构，而不是「治疗组一眼就高」。
- S3 在较早阶段治疗组与对照组差别不显著；治疗效应主要体现在较晚的时间段。这与 S3 的时变风险比一致，也解释了为什么只用一个平均 HR 或 log-rank 会丢失信息。
- 曲线是**真实**的（模拟设定已知），不是模型估计；表 9.1 的 IMSE 衡量的是模型估计与这些真实曲线的距离。

> 本讲没有重绘原书图 9.2 的曲线（原书没有给出 S2 基线 $h(t)$ 与随机种子，无法逐条复现）；R 脚本只复算 S1/S3 的公式并检查 S3 的风险比是否随时间变化，明确标注为教学复算。

### 9.2.5　教学代理：不训练 BART 也能看到「线性代价」

原书的 CoxBART 用了 MCMC 与树集成，本机没有 BART 包，无法逐位复现。为了不把「读表」变成「背数字」，R 脚本做了一个**明确标注的代理**：在 S1 数据上比较

- CoxLinear0：只用 $x_4$；
- CoxLinear：10 个协变量的线性 Cox；
- CoxSpline：只对非线性最强的 $x_1,x_2,x_3$ 用自然样条，其余协变量保持线性。

每臂 80 次重复，$N=300$，测试 $N'=100$，时间网格 500，评价同样的积分 MSE。结果（相对该臂最好者，最好=1.00）：

| 臂 | 指标 | CoxLinear0 | CoxLinear | CoxSpline |
|---|---|---:|---:|---:|
| 对照 | IMSE 均值 | 2.10 | 1.10 | 1.00 |
| 对照 | IMSE 中位 | 2.12 | 1.10 | 1.00 |
| 治疗 | IMSE 均值 | 1.13 | 1.44 | 1.00 |
| 治疗 | IMSE 中位 | 1.22 | 1.57 | 1.00 |

读法：

- 对照臂里，只用 $x_4$ 的 CoxLinear0 明显最差（约 2.1 倍），线性 Cox 也比样条差 10%；说明非线性结构确实存在，灵活模型能改善。
- 治疗臂里，CoxLinear 反而比 CoxLinear0 差（1.44 vs 1.13）。原因是治疗的 $f$ 中 $x_4$ 系数是负的、且 $x_5x_2^2$ 交互强；线性模型把 10 个变量硬塞进一个可加结构，反而破坏了 $x_4$ 的简单信号。样条模型仍然最好。
- **这不是 CoxBART**：样条是固定的基函数，BART 是带先验的树集成；代理数字不能与表 9.1 逐格对照，也不能证明 CoxBART 的增益。它只说明一件事：**当真实函数非线性时，「线性 Cox + 全部变量」不一定优于「只用少数变量」的基准；灵活性与正则化要一起看。**

## 9.3　案例研究：用成熟历史数据预测 Ⅱ 期成熟生存

### 9.3.1　设计：历史 Ⅲ 期 + 内部 Ⅱ 期

案例是**生成的数据**，不是真实试验记录（印刷 166–167）。设定如下：

- 历史数据来自一项已完成的相似 Ⅲ 期试验，生存数据已成熟；
- 内部数据来自一项已完成的 Ⅱ 期研究，探索性终点是总体反应（ORR），**生存数据尚未成熟**；
- 历史数据有 $N_{historical}=281$ 对「孪生」患者（562 人）；
- 内部数据有 $N_{internal}=69$ 对「孪生」患者（138 人）；
- 一对孪生患者共享相同的协变量 $X$，区别只在是否接受治疗以及由此产生的反应；
- 协变量包括年龄、性别、吸烟状态、种族、基线肿瘤大小、肿瘤大小变化百分比、治疗后反应、是否存在转移。

目标是：用历史数据拟合 CoxBART，预测内部 Ⅱ 期患者「如果随访到成熟」的生存曲线，并据此判断治疗是否具有足够的生存获益、值得推进 Ⅲ 期。

> **「孪生」是生成机制，不是现实**：现实中不可能找到协变量完全相同、只有治疗不同的两个人。孪生构造是为了让治疗组与对照组在个体层面可比，便于演示「同一个人接受/不接受治疗」的预测差异。它把「治疗分配」之外的差异全部拿掉，因此**不能**据此估计真实人群中的治疗效应；真实试验仍有混杂、依从性、选择等问题。

### 9.3.2　预测与蒙特卡洛推断

用历史数据拟合 CoxBART 后，对内部每位患者，从后验预测分布抽生存时间（印刷 168–169）：

1. 每位患者保留 5000 个后验样本；
2. 对每个后验样本，从预测生存分布抽一个生存时间；
3. 对患者本人及其孪生对照分别重复，得到两条生存时间分布；
4. 对差值分布做统计推断。

原书举了一个具体孪生对：男性、32 岁、基线肿瘤 67 mm、无吸烟史、两位患者都没有反应、无转移。结果：治疗组患者生存时间显著更长，**治疗差值分布有超过 97.5% 的质量在 0 个月以上**。这不是「p<0.05」的正式检验，而是「后验预测差值大概率为正」的描述。

随后比较 10%、25%、50%、75%、90% 五个生存时间分位数（印刷 169）：

- 10% 与 25% 分位数在孪生对中相近；
- 50%、75%、90% 分位数治疗组明显更长；
- 说明治疗的影响主要是**拉长上尾**，而不是把整条曲线等比例平移；
- 对全部内部患者重复同样的蒙特卡洛过程，治疗组同样右移；
- 总体预测中位生存时间：对照组 **12.2 个月**，治疗组 **22.0 个月**；
- 差值 **9.8 个月**，相对提高 **9.8/12.2≈80.3%**。

```html
<div class="viz" data-viz id="viz-09-prediction">
  <div class="viz-head">
    <p class="viz-title">图 9.3（本讲）　预测的成熟生存曲线与中位生存</p>
    <p class="viz-sub">本讲图 9.3，对应案例部分；原书图 9.3–9.5 分别是协变量分布、蒙特卡洛样本与分位数分布。对照中位 12.2 个月、治疗中位 22.0 个月是原书数字（印刷 169）；两条曲线与其它分位点由教学 Weibull 重建，用于演示「多分位比较」的读法，<b>不是原书拟合曲线</b>。勾选分位点可看 10%/25%/50%/75%/90% 的位置。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:220px">
        <label style="display:flex;align-items:center;gap:8px;cursor:pointer">
          <input id="v9-quantiles" type="checkbox" checked>
          显示 10/25/50/75/90% 分位点
        </label>
      </div>
    </div>
    <div id="v9-pred" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v9-pred-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>对照组（中位 12.2）</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>治疗组（中位 22.0）</span>
    </div>
  </div>
</div>
<script>
(function () {
  var MED = { ctl: 12.2, trt: 22.0 };
  var SHAPE = { ctl: 1.8, trt: 1.2 };   // 教学重建的形状参数
  function weibullSurv(t, med, k) {
    var lam = med / Math.pow(Math.log(2), 1 / k);
    return Math.exp(-Math.pow(t / lam, k));
  }
  function weibullQuant(med, k, q) {
    var lam = med / Math.pow(Math.log(2), 1 / k);
    return lam * Math.pow(-Math.log(q), 1 / k);
  }
  function init() {
    var host = document.getElementById("viz-09-prediction");
    var canvas = document.getElementById("v9-pred");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var cb = document.getElementById("v9-quantiles");
    var read = document.getElementById("v9-pred-readout");
    function draw() {
      var chart = new C.Chart(canvas, {
        height: 330,
        margin: { top: 22, right: 24, bottom: 52, left: 62 },
        xDomain: [0, 60],
        yDomain: [0, 1.02],
        xTickValues: [0, 10, 20, 30, 40, 50, 60],
        yTickValues: [0, 0.25, 0.5, 0.75, 1],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return (v * 100).toFixed(0) + "%"; },
        xLabel: "随访时间（月）",
        yLabel: "生存概率 S(t)"
      }).setScales([], []).axes();
      var grid = [];
      for (var i = 0; i <= 120; i++) grid.push(60 * i / 120);
      var cCtl = grid.map(function (t) { return [t, weibullSurv(t, MED.ctl, SHAPE.ctl)]; });
      var cTrt = grid.map(function (t) { return [t, weibullSurv(t, MED.trt, SHAPE.trt)]; });
      chart.line(cCtl, { color: "var(--series-2)", width: 2.5 });
      chart.line(cTrt, { color: "var(--series-1)", width: 2.5 });
      chart.hline(0.5, { color: "var(--line-strong)", dash: "4 4", label: "S=50%" });
      chart.vline(MED.ctl, { color: "var(--series-2)", label: "对照 12.2" });
      chart.vline(MED.trt, { color: "var(--series-1)", label: "治疗 22.0" });
      if (cb.checked) {
        [0.9, 0.75, 0.5, 0.25, 0.1].forEach(function (q) {
          var tc = weibullQuant(MED.ctl, SHAPE.ctl, q);
          var tt = weibullQuant(MED.trt, SHAPE.trt, q);
          chart.dots([[tc, q]], { color: "var(--series-2)", r: 4.5 });
          chart.dots([[tt, q]], { color: "var(--series-1)", r: 4.5 });
          chart.text(chart.x(tc) - 7, chart.y(q), ((1 - q) * 100).toFixed(0) + "%",
                    { anchor: "end", size: 9, color: "var(--ink-3)" });
        });
      }
      read.innerHTML = "<b>原书数字：</b>对照组预测中位生存 <b>12.2 个月</b>，治疗组 <b>22.0 个月</b>；差值 <b>9.8 个月</b>，相对提高 <b>80.3%</b>。原书还报告：孪生对的 10%/25% 分位相近，50%/75%/90% 分位治疗组明显更长；整个人群也右移。<br><b>教学重建的注意：</b>图中两条曲线用 Weibull（对照 shape 1.8、治疗 shape 1.2）按两个中位数重绘，其它分位点（例如 10% 约 4.3/4.6，90% 约 23.8/59.8 个月）只是示意，<b>不是原书数值</b>；原文没有给出这些分位数的具体值。";
      if (window.Cases && window.Cases.typeset) window.Cases.typeset(host);
    }
    cb.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 9.3 读法**：先看两条中位线与 50% 水平线的交点：12.2 与 22.0 是原书数字。再勾选/取消分位点，看 10%、25% 的位置比较接近，50%、75%、90% 治疗组明显右移。**但不要引用除 12.2、22.0、9.8、80.3% 之外的数字**：原书只给了中位数；其它分位点在本图中是教学重建，用来演示「多分位比较」，不是作者报告的结果。

### 9.3.3　决策解读：预测能支持什么、不能支持什么

原书说，利用这些「患者层面 + 汇总层面」的预测成熟生存分布，公司可以判断「预测的成熟生存差异是否足够大、值得进一步开发」（印刷 169）。这句话要拆开读：

**能支持的：**

- 在给定历史数据、模型与协变量分布下，内部 Ⅱ 期患者「如果随访到成熟」的生存曲线大致会是什么样；
- 治疗组相对对照组的预测分布是否在多个分位数上一致右移，而不是只在某一个分位数上好看；
- 事件时间预测的不确定性范围（后验分布），可以用来做情景分析和开发决策。

**不能支持的：**

- **不是确证性疗效证据**。内部生存数据未成熟，治疗组与对照组的成熟生存差异是**预测**出来的，不是随机化比较出来的；历史数据的相似性、孪生构造、CoxBART 的 PH 假设都会影响结果。
- **不是因果结论**。孪生对把协变量差异拿掉，但真实世界仍有治疗选择、依从性、中心效应等混杂；预测模型不能替代随机化。
- **不是「9.8 个月一定成立」**。9.8 是后验预测中位数的差；后验分布有宽度，决策要看区间和情景敏感性，而不是单点。
- **不是外部可推广的**。模型在历史试验的人群、终点定义、随访方案下拟合；换人群、换治疗线、换联合方案，都需要重新校准。

> 最稳妥的定位：**CoxBART 是「用历史成熟数据给 Ⅱ 期决策提供一条预测曲线」的工具，不是「用历史数据替代 Ⅲ 期」的工具。** 它可以帮你更早发现「可能值得推进」，也可以帮你更早发现「预测差异不够大」；但推进 Ⅲ 期的确证性结论仍要由随机化试验回答。

## 9.4　讨论：CoxBART 的位置与局限

原书讨论（印刷 169–170）把贡献总结为：CoxBART 是 Cox 比例风险模型的非参数变体，$g(x)$ 非参数、基线风险非参数，比 CoxLinear 更灵活；模拟中 PH 成立时各模型表现接近，PH 违背时 CoxLinear 明显退化；案例展示了用成熟历史数据预测未成熟 Ⅱ 期生存曲线的流程；贝叶斯方法给出完整预测分布，支持多分位比较。

需要补上的限制：

1. **仍然假设 PH**。CoxBART 只放松线性，没放松「风险比不随时间变」。S3 显示 PH 违背时它「reasonably well」，但不是「无假设」；如果时变效应是核心科学问题，应考虑时变系数、分层、加速失效时间或联合模型。
2. **伪后验不是完整后验**。它把基线风险以非正常先验的方式积分掉，推断是近似；先验敏感性、MCMC 收敛、有效样本量都要检查。
3. **log-Gamma 叶值全为正**。这是一个强结构性假设；叶值之和为正意味着 $\exp\{g(x)\}\gt 1$，基线风险要吸收整体水平。不同先验可能改变预测，尤其在外推区域。
4. **历史数据的可交换性**。CoxBART 不会自动判断历史试验和当前试验是否相似；人群、标准治疗、终点定义、随访时长都可能不同。需要临床和统计共同论证，并做敏感性分析。
5. **计算成本**。每次拟合分钟级，MCMC 多次运行、多个情景、多个终点会放大成本；RSF 更快或更慢取决于实现，但两者都比线性 Cox 贵得多。
6. **案例是生成的**。孪生构造、协变量分布、成熟历史数据都是模拟出来的；它演示方法，不提供真实临床证据。
7. **预测校准没有被单独检验**。原书没有报告预测区间的覆盖率、校准曲线或外部验证；IMSE 衡量的是模拟中估计曲线与真实曲线的距离，不等于真实病例的预测校准。

## 案例回顾

| 问题 | 作者的做法 | 结果 | 教训 |
|---|---|---|---|
| Ⅲ 期太贵、太久，能否用早期数据预测？ | 用成熟历史 Ⅲ 期拟合 CoxBART，预测内部 Ⅱ 期成熟生存 | 对照中位 12.2、治疗 22.0 个月 | 预测可以支持开发决策，但不能替代确证性试验 |
| 协变量效应非线性、有交互，CoxLinear 不够 | BART 的 $g(x)$ 代替 $x^{\top}\beta$ | S1/S2 中 CoxBART 多数指标最好 | 非参数函数形式能捕捉复杂结构 |
| PH 不成立时会不会崩？ | S3 的 Weibull 时变风险 | CoxBART 治疗组仍最好，对照组排第二 | 保留 PH 的模型在 PH 违背时不是无损失 |
| 只有单一中位数够不够？ | 10/25/50/75/90% 多分位比较 | 治疗组上尾明显更长 | 多分位能揭示「平移」还是「拉长上尾」 |
| 预测的不确定性怎么表达？ | 5000 个后验样本、蒙特卡洛 | 差值 >97.5% 质量在 0 以上 | 贝叶斯方法给完整分布，不只给点估计 |

## 项目复核清单

下面是一份审阅清单，不是原书内容，但把本章的风险点落到可操作问题上：

1. **历史数据是否可交换？** 人群、标准治疗、终点定义、随访方案、中心效应是否与当前试验足够相似？不能只凭「都是 Ⅲ 期」就借用。
2. **PH 是否被检验？** CoxBART 仍假设 PH；用 Schoenfeld 残差、时变系数图、分层分析检查。若 PH 明显违背，别把 CoxBART 当成「自动修复」。
3. **孪生构造是否被误解？** 孪生对是生成机制，不是现实匹配；报告里要写清「这是预测演示，不是配对因果设计」。
4. **预测校准是否验证？** 在留出数据或外部数据上看预测区间覆盖率、校准曲线、Brier score；只看 IMSE 不够。
5. **MCMC 是否收敛？** 检查 trace plot、$\hat R$、有效样本量、叶值先验与 $\sigma_\mu$ 的后验；5000 个样本是否足够取决于自相关。
6. **先验是否敏感？** 改变 $\sigma_\mu$ 的 Half-Cauchy 尺度、$M$、log-Gamma 参数，看预测中位数与分位数是否稳定；外推区域尤其要查。
7. **计算成本是否可接受？** 分钟级拟合 × 情景数 × 终点数 × 敏感性分析；决策时间表能否承受。
8. **决策规则是否预先写清？** 预测差异多大才推进 Ⅲ 期？是看中位数、某个分位、还是后验概率阈值？不能在看到结果后才定。
9. **有没有独立的确证计划？** 预测只用于 Go/No-Go；Ⅲ 期的样本量、终点、分析计划仍要按确证性标准设计。
10. **监管沟通材料是否完整？** 历史数据选择、可交换性论证、模型先验、MCMC 诊断、敏感性分析、预测校准、局限性，都要能说清。

## 练习

<div class="exercise">
<div class="ex-num">练习 9.1　右删失数据与独立删失</div>
<p>写出 $(Y_i,\delta_i)$ 的定义。为什么 Cox 偏似然只要求「给定 $X$ 时删失独立」，而不要求删失机制完全已知？如果病情重的人更容易退出，会破坏什么？</p>
<details><summary>展开答案</summary>
<div>
<p>$Y_i=\min(T_i,C_i)$，$\delta_i=I(T_i\le C_i)$。偏似然把每个事件写成「风险集里谁先失效」的条件概率；它不需要知道 $C_i$ 的分布，只需要删失不改变「谁在风险集里、谁在何时失效」的可比性。若病情重的人更容易退出，删失就携带生存信息：风险集不再是随机样本，事件发生的条件概率被扭曲，偏似然和预测都会有偏。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.2　偏似然的分母</div>
<p>对一位在 $Y_i$ 时刻失效的受试者 $i$，偏似然贡献什么？风险集 $\mathcal R_i$ 包含哪些人？删失者为什么留在风险集里，却不进入分子？</p>
<details><summary>展开答案</summary>
<div>
<p>贡献为 $\exp\{x_i^{\top}\beta\}/\sum_{j\in\mathcal R_i}\exp\{x_j^{\top}\beta\}$。$\mathcal R_i=\{j:Y_j\ge Y_i\}$，即在 $Y_i$ 时刻仍未失效、仍在观察的人。删失者在 $Y_i$ 之前没有失效，仍属于风险集，所以出现在分母；但他们没有在 $Y_i$ 失效，不贡献分子。偏似然只对事件时间排序建模，不估计基线风险。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.3　从树到分段常数</div>
<p>图 9.1 的根节点为 $X_1\le 0.4$，左枝为 $X_2\le 0.7$，叶子为 $\eta_1,\eta_2,\eta_3$。写出 $(x_1,x_2)=(0.2,0.9)$、$(0.2,0.3)$、$(0.8,0.5)$ 各落入哪个叶子，以及单棵树的预测值。若有三棵这样的树，BART 的 $g(x)$ 是什么？</p>
<details><summary>展开答案</summary>
<div>
<p>$(0.2,0.9)$：$x_1\le0.4$ 且 $x_2\gt0.7$，落 $\eta_2$；$(0.2,0.3)$：$x_1\le0.4$ 且 $x_2\le0.7$，落 $\eta_1$；$(0.8,0.5)$：$x_1\gt0.4$，落 $\eta_3$。单棵树输出对应叶值 $\eta_1,\eta_2,\eta_3$（图 9.1 只标符号；本讲交互图给的是 0.8/1.5/-0.6 的教学值）。三棵树的 BART 预测是三个叶值之和，边界由每棵树自己的分裂决定，相加后不再是简单的单棵树分段常数。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.4　$M$ 与先验方差</div>
<p>设 $M=50$、$\sigma_\mu=1.5/\sqrt M$。算 $\sigma_\mu$、$M\sigma_\mu^2$，并解释为什么增加 $M$ 不会自动增加 $\operatorname{Var}\{g(x)\}$。若改成 $M=200$，$\sigma_\mu$ 与 $M\sigma_\mu^2$ 各是多少？</p>
<details><summary>展开答案</summary>
<div>
<p>$M=50$：$\sigma_\mu=1.5/\sqrt{50}\approx0.212$，$M\sigma_\mu^2=50\times0.045=2.25$。$M=200$：$\sigma_\mu=1.5/\sqrt{200}\approx0.106$，$M\sigma_\mu^2=200\times0.01125=2.25$。因为 $\sigma_\mu\propto M^{-1/2}$，$M$ 增大时每片叶子的先验方差按 $1/M$ 缩小，总和保持不变；增加 $M$ 主要增加树的数目/分辨率，而不是先验的总体离散度。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.5　稀疏 Dirichlet 先验</div>
<p>分裂变量先验 $s\sim\operatorname{Dirichlet}(\alpha/P,\ldots,\alpha/P)$，且 $\alpha/(\alpha+P)\sim\operatorname{Beta}(0.5,1)$。当 $P$ 很大时，这个先验对 $s$ 有什么影响？它是硬变量选择吗？</p>
<details><summary>展开答案</summary>
<div>
<p>每个分量的先验均值是 $1/P$，$P$ 越大，单个变量被选中的先验概率越小；$\alpha/(\alpha+P)$ 的 Beta(0.5,1) 让 $\alpha$ 相对 $P$ 较小，进一步鼓励稀疏。后验会把多数权重集中在少数相关变量上，但仍是「软稀疏」：弱变量可能保留很小的概率，不是把变量一刀切掉。它的作用是正则化，不是自动做模型选择。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.6　伪后验与 $\phi$ 增广</div>
<p>为什么 $PL(g)$ 不能直接当作完整似然？引入 $\phi_i$ 后，给定 $(g,D)$ 的条件分布是什么？把 $\phi$ 积分掉得到什么？</p>
<details><summary>展开答案</summary>
<div>
<p>$PL(g)$ 只对事件排序建模，没有指定基线风险和删失机制，所以不是完整数据的似然；把它与先验相乘得到的是伪后验。离散时间模型给每个事件时间点一个风险增量 $\phi_i$，在非正常先验下，$\phi_i\mid g,D\stackrel{ind}{\sim}\operatorname{Gamma}(1,\sum_{j\in\mathcal R_i}\exp\{g(X_j)\})$；把 $\phi$ 积分掉，$g$ 的边缘似然正好是 $PL(g)$。这就是「增广变量让偏似然可抽样」的意思。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.7　log-Gamma 的「均值 0」</div>
<p>设 $\mu\sim\log\text{-Gamma}(\alpha,\beta)$，且 $\log\beta=\psi(\alpha)$。$E[\mu]$ 是多少？$E[\log\mu]$ 是多少？原书说「mean 0」为什么不严谨？用 $\alpha=22.72,\beta=22.22$ 近似验证。</p>
<details><summary>展开答案</summary>
<div>
<p>log-Gamma 的支撑是 $(0,\infty)$，所以 $E[\mu]\gt0$。由定义 $E[\log\mu]=\psi(\alpha)-\log\beta$；若 $\log\beta=\psi(\alpha)$，则 $E[\log\mu]=0$，即「对数值的均值为 0」，不是 $\mu$ 的均值为 0。$\alpha=22.72,\beta=22.22$ 时 $\psi(22.72)\approx\log(22.22)$，$E[\log\mu]\approx0$；$\psi'(22.72)\approx1/22.72\approx0.044$，与 $\sigma_\mu^2=0.045$ 接近。原书的「mean 0」应理解为 log 尺度中心 0。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.8　表 9.1 的逐格阅读</div>
<p>在 S1 治疗组均值列，CoxBART 是 1.04、CoxLinear0 是 1.00。这是否推翻「CoxBART 表现最好」？在 S3 对照组，谁最好？CoxBART 排第几？读表时还应注意什么？</p>
<details><summary>展开答案</summary>
<div>
<p>不推翻，但要把话说准：原书说 CoxBART 在 S1/S2 的「均值或中位数」上最好；S1/S2 治疗组均值列是 CoxLinear0=1.00、CoxBART=1.04/1.05，CoxBART 不是这一格的第一。S3 对照组 RSF=1.00 最好，CoxBART=1.27（均值）/1.19（中位），排第二。读表还要注意：所有数值是相对最好者的倍数，越低越好；均值/中位数是跨模拟重复的 IMSE 汇总，不是生存时间；平均时间依赖实现环境。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.9　S1/S2/S3 的 PH</div>
<p>S1、S2 是否满足比例风险？S3 按原书说法是否满足？为什么 S3 的参数命名会影响结论？如果两臂的 Weibull shape 都是 $\kappa(x)$、只有 scale 不同，条件风险比会怎样？</p>
<details><summary>展开答案</summary>
<div>
<p>S1 的风险 $\exp\{f(x)\}$ 不随 $t$ 变，任意两人的风险比是常数，PH 成立；S2 是 $\exp\{f(x)\}h(t)$，同样 PH 成立。S3 原书说强烈违背 PH。若把第二参数当真正的 scale、两臂 shape 都是 $\kappa(x)$，则 $h_{trt}/h_{ctr}=(s_{ctr}/s_{trt})^{\kappa(x)}$ 不随 $t$ 变，PH 反而成立；只有把第二参数当 shape（$\kappa$ 当 rate），两臂 shape 不同，风险比才随 $t$ 变。因此原书的「rate/scale」命名有歧义，需按作者意图（强违背 PH）读作 rate=$\kappa$、第二参数=shape。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.10　案例的数字与边界</div>
<p>案例有多少对历史/内部孪生患者？每位患者保留多少后验样本？「97.5% 质量在 0 以上」是什么意思？中位生存 12.2 vs 22.0 的差值与相对提高是多少？哪些结论不能从这个案例得出？</p>
<details><summary>展开答案</summary>
<div>
<p>历史 281 对（562 人），内部 69 对（138 人）；每位患者 5000 个后验样本。97.5% 质量在 0 以上指治疗减对照的预测生存时间差值分布中，超过 97.5% 的后验抽样为正；这是后验预测描述，不是正式 p 值。差值 22.0−12.2=9.8 个月，相对提高 9.8/12.2≈80.3%。不能得出：确证性疗效、因果关系、9.8 个月一定成立、可外推到其他人群；案例数据是生成的，孪生构造不是现实配对设计。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| right-censored survival time | 右删失生存时间 | 只知道真实失效时间不早于观测时间 |
| censoring indicator | 删失指示变量 | $\delta=1$ 事件，$0$ 删失 |
| independent censoring | 独立删失 | 给定协变量，删失不携带生存信息 |
| survival function | 生存函数 | $S(t\mid x)=P(T\gt t\mid X=x)$ |
| hazard function | 风险函数 | 瞬时失效率 |
| cumulative hazard | 累积风险 | $H=-\log S$ |
| Cox proportional hazards model | Cox 比例风险模型 | $h(t\mid x)=\lambda(t)\exp\{x^{\top}\beta\}$ |
| partial likelihood | 偏似然 | 只对事件排序建模的似然 |
| risk set | 风险集 | 某时刻仍未失效的人 |
| baseline hazard | 基线风险 | $\lambda(t)$，未指定参数形式 |
| Newton–Raphson | 牛顿–拉夫森迭代 | 求最大偏似然的数值方法 |
| random survival forest (RSF) | 随机生存森林 | 多棵生存树的集成 |
| Nelson–Aalen estimator | Nelson–Aalen 估计 | 终端节点的累积风险估计 |
| out-of-bag (OOB) | 袋外 | 未进入某棵树训练集的样本 |
| Bayesian additive regression trees (BART) | 贝叶斯加法回归树 | 多棵小树的贝叶斯集成 |
| sum-of-trees model | 树和模型 | $f(x)=\sum_m\operatorname{Tree}_m(x)$ |
| tree topology | 树拓扑 | 分裂结构 |
| leaf node | 叶节点 | 不再分裂的终端节点 |
| branch node | 分支节点 | 带分裂规则的内部节点 |
| weak learner | 弱学习器 | 单独预测能力有限的模型 |
| shrinkage prior | 收缩先验 | 把参数拉向 0 的先验 |
| Dirichlet prior | Dirichlet 先验 | 概率向量上的稀疏先验 |
| variable selection | 变量选择 | 让模型聚焦少数相关变量 |
| log-Gamma prior | log-Gamma 先验 | 正叶值的先验 |
| digamma function | 双 Gamma 函数 | $\psi(\alpha)=d\log\Gamma(\alpha)/d\alpha$ |
| trigamma function | 三 Gamma 函数 | $\psi'(\alpha)$ |
| Half-Cauchy prior | Half-Cauchy 先验 | 正半轴重尾先验 |
| slice sampling | 切片抽样 | 一种 MCMC 更新方法 |
| pseudo-posterior | 伪后验 | 偏似然 × 先验，不是完整后验 |
| discrete-time proportional hazards | 离散时间比例风险 | 用风险增量表示的 Cox 模型 |
| data augmentation | 数据增广 | 引入辅助变量使抽样可行 |
| integrated mean squared error (IMSE) | 积分均方误差 | $\int\int(\hat S-S_0)^2dt\,F_X(dx)$ |
| test set | 测试集 | 评价预测的留出样本 |
| survival quantile | 生存分位数 | 生存时间分布的切点 |
| posterior predictive distribution | 后验预测分布 | 用后验样本预测新观测 |
| Monte Carlo study | 蒙特卡洛研究 | 从预测分布抽样做推断 |
| twin pair | 孪生对 | 协变量相同、治疗不同的生成配对 |
| exchangeability | 可交换性 | 历史与当前人群可视为同质 |
| calibration | 校准 | 预测概率与实际频率的一致性 |

## 易错点

1. **把 CoxBART 当成「无假设」**。它放松线性，但保留比例风险；S3 就是 PH 违背的代价。
2. **把伪后验当完整后验**。$PL(g)\Pi(g)$ 没有完整基线风险与删失模型；区间和校准是近似的。
3. **把 log-Gamma 的「mean 0」当成 $E[\mu]=0$**。实际是 $E[\log\mu]=0$；log-Gamma 支撑为正，$E[\mu]\gt0$。
4. **把 $\sigma_\mu\propto M^{-1/2}$ 忘掉**。若直接用固定 $\sigma_\mu$，增加 $M$ 会把先验方差放大到 $M\sigma_\mu^2$，树越多函数越「野」。
5. **把表 9.1 的 1.00 当成「准确率 100%」**。1.00 是「该列最好」的相对基准；>1 是更差的倍数。
6. **把「均值/中位数」当生存时间**。表 9.1 的均值/中位数是跨模拟重复的积分 MSE 汇总。
7. **说 CoxBART 每一格都最好**。S1/S2 治疗组均值 CoxLinear0 是 1.00；S3 对照组 RSF 是 1.00。
8. **把平均时间当成算法固有复杂度**。表 9.1 的时间依赖实现、硬件、MCMC 设置，不能直接外推。
9. **把 S2 的真实曲线当成可从本章复现**。原书没有给 $h(t)$ 的具体形式；本讲 R 用教学 Weibull 基线，明确标注。
10. **把 S3 的「scale parameter」按字面当 scale**。两臂 shape 都是 $\kappa(x)$ 时 PH 反而成立；要按作者「强违背 PH」的意图读成 rate=$\kappa$、第二参数=shape。
11. **把案例的孪生对当现实配对**。孪生是生成机制，现实中没有协变量完全相同、只有治疗不同的两个人。
12. **把 97.5% 当 p 值**。它是后验预测差值分布的质量，不是频率学检验的 p 值，也不是确证性证据。
13. **把 9.8 个月当「治疗一定延长 9.8 个月」**。它是预测中位数之差；后验分布有宽度，换人群/先验会变。
14. **把预测当确证**。内部生存未成熟，治疗效应是预测出来的；Ⅲ 期仍需随机化确证。
15. **忽略历史数据的可交换性**。CoxBART 不会自动判断历史试验与当前试验是否相似；人群、标准治疗、终点定义都要论证。
16. **只看中位数**。多分位比较能揭示「平移」还是「拉长上尾」；只看中位数会丢失形状信息。
17. **不看 MCMC 诊断**。5000 个样本不等于 5000 个有效样本；自相关、收敛、先验敏感性都要查。

## 原书问题记录

1. **S3 的 Weibull 参数命名与 PH 结论冲突**（印刷 164）：原书说对照组/治疗组的 Weibull「rate $\kappa(x)=0.7+1.3x_7$、scale parameter 为 ...」。若第二参数真是 scale、两臂 shape 都是 $\kappa(x)$，条件风险比 $(s_{ctr}/s_{trt})^{\kappa(x)}$ 不随 $t$ 变，PH 成立，与「strongly violates the proportional hazards assumption」矛盾。按「rate=$\kappa$、第二参数=shape」读法，风险比随时间明显变化，才与作者意图一致。本讲按后者复算，并在此标注命名歧义；最终以原文代码/文献 [10] 为准（source_issues #24）。
2. **S2 的基线 $h(t)$ 未给出**（印刷 163–164）：S2 定义为 $h(t\mid x)=\exp\{f(x)\}h(t)$，但正文没有给出 $h(t)$ 的参数形式或模拟方法。没有它就无法从本章文字复现 S2 的真实生存曲线。本讲 R 脚本用明确标注的教学 Weibull 基线演示，不冒充原书设定（source_issues #25）。
3. **log-Gamma「mean 0」的表述不严谨**（印刷 162）：$\log\beta_\mu=\psi(\alpha_\mu)$ 给出的是 $E[\log\mu_{ml}]=0$，不是 $E[\mu_{ml}]=0$；log-Gamma 支撑为正，后者不可能。本讲按公式解释为「log 尺度中心 0」，并提醒读者不要把它当正态先验（source_issues #26）。
4. **案例被称为「generated real data example」**（印刷 166）：原书同时说数据是生成的、又用「real data」形容；实际没有真实受试者记录、没有数据文件、没有代码。它是模拟案例，不能当真实临床证据引用。本讲统一称「生成案例」（source_issues #27）。
5. **图 9.5 的分位数只有定性描述**（印刷 169）：原书只给出中位数 12.2/22.0 与「10%/25% 相近、50%/75%/90% 治疗组更长」的定性描述，没有给出其它分位数的具体数值；读者无法逐点核对。本讲图 9.3 除 12.2/22.0 外的分位点均为教学重建，并明确标注（source_issues #28）。
6. **$\phi_i$ 条件分布的指标疑似 OCR 错误**（印刷 162–163）：原书英文块写 $\operatorname{Gamma}(1,\sum_{j\in\mathcal R_i}\exp\{g(X_i)\})$，按风险集定义应为 $g(X_j)$。这是指标排版问题，不影响模型含义；本讲统一写 $X_j$（记录为表述问题，不单列编号）。

## 复习清单

- [ ] 能写出 $(Y_i,\delta_i,X_i)$ 与独立删失假设
- [ ] 能写出 Cox 模型与偏似然，解释风险集和基线风险
- [ ] 能说出 Cox 的两个假设，以及 CoxBART 只放松线性
- [ ] 能写出 BART 的树和模型与分段常数解释
- [ ] 能说出树结构先验、叶值先验、稀疏 Dirichlet 先验
- [ ] 能算 $M=50$ 时 $\sigma_\mu$ 与 $M\sigma_\mu^2$，解释为什么不随 $M$ 变
- [ ] 能写出 CoxBART 的 $h(t\mid x)$、$PL(g)$ 与伪后验
- [ ] 能解释 $\phi_i$ 增广与 Gamma 条件分布
- [ ] 能说出 log-Gamma 叶值先验、Half-Cauchy $\sigma_\mu$ 与近似公式
- [ ] 能复述 S1/S2/S3 的风险与特征生成
- [ ] 能写出 IMSE 的定义与 $N'=100$、500 网格
- [ ] 能逐格读表 9.1，指出 CoxBART 不是每格最好
- [ ] 能说出案例的 281/69 对、5000 样本、97.5%、12.2/22.0、9.8、80.3%
- [ ] 能说出预测能支持什么、不能支持什么
- [ ] 能说出 CoxBART 的至少四个局限
- [ ] 能说出下一讲的主题

## 下一讲

第 10 章 **释放临床试验中数字工具的力量：数字测量考量系统综述**（印刷 173–190，PDF 184–201；译本 `chapter18.html`）。第 9 章用 BART 处理生存预测；第 10 章转向**数字测量**：可穿戴设备、传感器、电子报告结局等数字工具怎样进入试验，哪些验证、监管与实施问题必须先回答。两章的共同点是「新工具进入确证性开发前，先要有一套可审计的假设与验证路径」。

> **读法建议**：先读 9.1–9.3，把「CoxBART 保留 PH、只放松线性」这句话记住；再看表 9.1，用图 9.2 逐格切换，确认 CoxBART 在哪些格最好、哪些格不是；最后读 9.5 的案例，把「预测」与「确证」分开。**这一章最重要的不是记住 12.2/22.0，而是理解：历史数据能帮你更早做决定，但不能替你做确证。**
