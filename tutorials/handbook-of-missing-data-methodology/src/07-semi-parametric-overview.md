# 第 7 章　半参数方法：导论与概述

> 原书第 7 章，印刷页 139–148（PDF 物理页 164–173）。作者：Garrett M. Fitzmaurice（哈佛大学）。
> 这是第 3 部分「半参数方法」的导言章：它不推导估计量，只交代**问题、动机与三条路线**（IPW、双稳健、伪似然），并把细节留给第 8–10 章。
> 本章记号沿用原书：$\boldsymbol Y_i$ 为第 $i$ 人的反应向量，$\boldsymbol X_i$ 为协变量，$\boldsymbol R_i$ 为缺失示性向量，$D_i$ 为退出时点，$\beta$ 为科学上感兴趣的回归参数，$\alpha$ 为滋扰参数（受试者内关联/方差分量），$\gamma=(\beta',\alpha')'$。

## 学习目标

读完这一讲，你应该能够：

1. 说明参数方法（选择模型、模式混合、共享参数）对 $\beta$ 的推断为什么依赖对滋扰参数 $\alpha$ 的假定，并举例说明误设的后果。
2. 写出半参数缺失数据模型的关键结构：对 $f(\boldsymbol Y_i\mid\boldsymbol X_i)$ 半参数/非参数，对 $f(\boldsymbol R_i\mid\boldsymbol Y_i,\boldsymbol X_i)$ 参数化。
3. 说明为什么半参数模型让「外推分布」$f(\boldsymbol Y_i^m\mid\boldsymbol Y_i^o,\boldsymbol R_i,\boldsymbol X_i)$ 不可识别，以及敏感性分析如何补上这一块。
4. 写出 IPW 权重的连乘表达式 $w_i=(\pi_{i1}\cdots\pi_{in})^{-1}$，并解释 $\pi_{ik}$ 的条件。
5. 用「复制 $w_i$ 次」的直觉解释加权完整病例分析，并说明 Horvitz–Thompson 与缺失数据权重的区别。
6. 说明 IPW 相合的前提（缺失模型正确、MAR 下 $\pi$ 只依赖观测部分），以及权重极端时的效率代价。
7. 写出 IPWA 估计函数的两个组成部分（IPW 项 + 增广项），说明增广项的选取条件（给定完整数据条件均值为零）。
8. 陈述双稳健的定义：缺失模型或完整数据模型**二者之一**正确即相合，并说明两个都正确时效率更高。
9. 写出成对伪似然 $\mathcal{PL}_i(\gamma^*)=\prod_{1\le j<k\le n_i}f(Y_{ij},Y_{ik}\mid\boldsymbol X_i,\gamma^*)$，说明为什么 $\gamma^*$ 是 $\gamma$ 的子向量。
10. 说明伪似然为什么必须用三明治方差，以及「工作独立」在此处的含义。
11. 比较二分类重复应答下 ML、PL 与 GEE 的取舍：饱和多项模型为什么计算上不可行。
12. 说明缺失数据下伪似然如何纳入缺失机制（成对联合密度分解 / 加权伪得分）。
13. 复述本章对半参数方法现状的判断：理论进展快、软件实现落后。

## 先修检查

- **第 1–4 章**：缺失机制（MCAR/MAR/MNAR）、可忽略性、选择模型/模式混合/共享参数模型的分解。本章把这些统称「参数方法」并指出其共同局限。
- **第 5 章**：贝叶斯方法与外推分布。本章的「外推分布不可识别」与第 5 章的敏感性参数是同一件事的两种语言。
- **GEE 基础**：知道工作相关矩阵、稳健（三明治）方差。若不熟，先看第 8 章 8.3 节的 m-估计回顾。
- **估计方程**：知道「无偏估计函数 + 相合性」的基本逻辑。本章反复使用这个词。
- **R**：本讲 R 复算用 base R（glm、lm），无需额外包。

本章几乎没有公式推导，重点在**概念地图**。读的时候抓住一条主线：**参数方法把 $\beta$ 和 $\alpha$ 捆在一个似然里；半参数方法把 $\alpha$ 放开，改用权重或伪似然，代价是要么依赖缺失模型，要么依赖三明治方差。**

---

## 7.1 引言：参数方法的局限

处理缺失数据的参数方法自 20 世纪 70 年代初以来已相当成熟，Little and Rubin (1987) 的里程碑著作总结了大部分文献，2002 年第 2 版补充了更新进展。这些方法的一个潜在局限是：**关于科学上感兴趣的参数 $\beta$ 的推断，严重依赖于对其他滋扰参数 $\alpha$ 所作的参数假定**。

以参数选择模型为例。它直接对完整数据的边际分布 $f(\boldsymbol Y_i\mid\boldsymbol X_i,\boldsymbol\gamma)$ 建模，而常见的推断目标是 $E(\boldsymbol Y_i\mid\boldsymbol X_i,\beta)$，其中 $\gamma=(\beta',\alpha')'$：$\beta$ 把 $\boldsymbol Y_i$ 的均值与 $\boldsymbol X_i$ 联系起来，$\alpha$ 是受试者内关联（协方差、方差分量）的参数。$\beta$ 的估计量要相合，要求**整个** $f(\boldsymbol Y_i\mid\boldsymbol X_i,\boldsymbol\gamma)$ 正确设定；识别还来自为「无反应过程对未观测结局的依赖」所设定的**不可验证**模型。模式混合模型与共享参数模型同理：有效推断要求对反应向量与缺失机制的联合参数模型正确设定。

这里有一个结构性问题：$\alpha$ 通常不是科学问题，却决定了 $\beta$ 的相合性；而 $\alpha$ 的模型往往无法用数据检验（尤其当缺失是 MNAR）。参数方法把「你不关心的东西」和「你关心的东西」绑在同一个似然里，一损俱损。

**半参数方法**的回应：过去 20 年大量研究致力于避免对 $f(\boldsymbol Y_i\mid\boldsymbol X_i)$ 中**并非科学兴趣所在**的方面作假定。关键结构是把

- 关于 $f(\boldsymbol Y_i\mid\boldsymbol X_i)$ 的**非参数或半参数**模型，与
- 关于 $f(\boldsymbol R_i\mid\boldsymbol Y_i,\boldsymbol X_i)$ 的**参数**模型（有时半参数）

结合起来。例如：对缺失机制用 logistic 回归，对 $E(\boldsymbol Y_i\mid\boldsymbol X_i)$ 用合适的回归模型，而对 $f(\boldsymbol Y_i\mid\boldsymbol X_i)$ 的其余部分不作分布假定。由于约束更弱，推断对「刻画数据次要特征的参数模型」的误设更稳健。

**代价**：半参数模型让所谓的**外推分布**（Daniels and Hogan, 2008）

$$
f(\boldsymbol Y_i^m\mid\boldsymbol Y_i^o,\boldsymbol R_i,\boldsymbol X_i)
$$

**无法从观测数据识别**。这与第 5 章的结论一致：MNAR 下缺失部分与观测部分的关系不可检验。半参数框架下的敏感性分析，通常就是引入额外的敏感性参数，对上述外推分布作出不可验证的假定。

本章是第 3 部分的导言。它聚焦三大方法学进展：(i) 逆概率加权（第 8 章），(ii) 双稳健估计（第 9 章），(iii) 伪似然方法（第 10 章）。估计理论的系统参考是 Tsiatis (2006)。

### 交互演示：图 7.1

```html
<div class="viz" data-viz id="viz-07-map">
  <div class="viz-head">
    <p class="viz-title">图 7.1　参数方法与半参数方法把假定放在哪里</p>
    <p class="viz-sub">教学构造的概念图（不是原书图）。选择「参数似然 / IPW / 双稳健 / 伪似然」，看每种方法对 f(Y|X)、f(R|Y,X)、方差三处的假定强度。拖动「滋扰参数误设程度」，看 β 的偏倚如何随方法变化——数值是按各方法的典型行为构造的示意，不是模拟输出。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v07-method">方法</label>
        <select id="v07-method">
          <option value="ml" selected>参数似然（选择/模式混合/共享参数）</option>
          <option value="ipw">IPW 完整病例</option>
          <option value="dr">双稳健（IPWA）</option>
          <option value="pl">伪似然（成对 + 三明治）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v07-misspec">滋扰结构误设程度 <output id="v07-misspec-out">0.5</output></label>
        <input type="range" id="v07-misspec" min="0" max="1" step="0.1" value="0.5">
      </div>
    </div>
    <div id="v07-map-fig"></div>
    <div class="viz-readout prose" id="v07-map-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>对 f(Y|X) 的假定</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>对 f(R|Y,X) 的假定</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>β 的偏倚（示意）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v07-map-fig");
    var sel = document.getElementById("v07-method");
    var ms = document.getElementById("v07-misspec");
    var rd = document.getElementById("v07-map-readout");
    if (!host || !window.MDM) return;
    var MDM = window.MDM;

    var info = {
      ml: {
        name: "参数似然",
        fy: 0.95, fr: 0.95, var: 0.2,
        bias: function (m) { return 0.30 * m; },
        note: "对 f(Y|X) 与 f(R|Y,X) 都作完整参数假定。滋扰参数 α 误设直接污染 β；MNAR 部分不可检验。"
      },
      ipw: {
        name: "IPW",
        fy: 0.15, fr: 0.95, var: 0.9,
        bias: function (m) { return 0.02 + 0.55 * m; },
        note: "只要求缺失模型正确；f(Y|X) 几乎不作假定。缺失模型误设时偏倚迅速上升；权重极端时方差大。"
      },
      dr: {
        name: "双稳健",
        fy: 0.6, fr: 0.9, var: 0.55,
        bias: function (m) { return 0.02 + 0.10 * m * m; },
        note: "两个模型各承担一部分；只要一个正确就相合。误设同时落在两个模型上时才开始失效（示意为 m² 增长）。"
      },
      pl: {
        name: "伪似然",
        fy: 0.4, fr: 0.8, var: 0.8,
        bias: function (m) { return 0.03 + 0.35 * m; },
        note: "只对均值与成对关联建模，高阶矩不作假定；标准误必须用三明治。缺失机制需另行纳入（成对联合密度或加权伪得分）。"
      }
    };

    function draw() {
      var key = sel.value, m = +ms.value;
      var it = info[key];
      var C = new MDM.Chart(host, {
        height: 300,
        margin: { top: 20, right: 24, bottom: 52, left: 74 },
        xDomain: [0, 1], yDomain: [0, 1.05],
        xLabel: "假定强度（0 = 不作假定，1 = 完整参数模型）",
        yLabel: "强度", xTicks: 6, yTicks: 5
      });
      var xs = [0, 1];
      C.setScales(xs, [0, 1.05]).axes();

      var groups = [
        { lab: "f(Y|X)", v: it.fy, c: "var(--series-2)" },
        { lab: "f(R|Y,X)", v: it.fr, c: "var(--series-4)" },
        { lab: "β 偏倚（示意）", v: Math.min(1, it.bias(m) * 3.33), c: "var(--series-1)" }
      ];
      groups.forEach(function (g, i) {
        var x0 = 0.1 + i * 0.3, w = 0.2;
        C.rect(x0, 0, w, g.v, { color: g.c, opacity: 0.75, radius: 3 });
        C.text(C.x(x0 + w / 2), C.y(g.v + 0.04), g.v.toFixed(2), {
          anchor: "middle", size: 11, color: "var(--ink-2)"
        });
        C.text(C.x(x0 + w / 2), C.y(0.045), g.lab, {
          anchor: "middle", size: 9.5, color: "#ffffff", weight: 600
        });
      });

      document.getElementById("v07-misspec-out").textContent = m.toFixed(1);
      var bias = it.bias(m);
      rd.innerHTML =
        "<p><strong>" + it.name + "。</strong>" + it.note + "</p>" +
        "<p>当前误设程度 $m=" + m.toFixed(1) + "$，示意性 $\\beta$ 偏倚约 $+" +
        bias.toFixed(3) + "$（纵轴已压缩显示，真实数量级取决于具体模型）。" +
        "把 $m$ 拖到 0：四种方法都无偏，但假定强度不同——IPW 最依赖缺失模型，" +
        "参数似然最依赖完整分布。把 $m$ 拖到 1：参数似然与 IPW 的偏倚最快，" +
        "双稳健的曲线最平。</p>" +
        "<p><strong>读图要点：</strong>没有一种方法在所有方向上「假定最少」；" +
        "选择方法等于选择你愿意把赌注押在哪个模型上。</p>";
    }

    sel.addEventListener("change", draw);
    ms.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：三根柱子分别表示对完整数据分布、对缺失机制的假定强度，以及 $\beta$ 的示意偏倚。参数似然在两边都押满；IPW 把赌注全押在缺失模型；双稳健两边各押一部分、偏倚曲线最平；伪似然押在均值与成对关联上、标准误靠三明治补救。**这张图的数值是示意，不是模拟输出**——它的作用是让你看清「假定放在哪里」，而不是比较具体数值。

---

## 7.2 逆概率加权（IPW）

在含缺失数据的半参数模型中构造 $\beta$ 估计量的一般方法，由 Robins 和 Rotnitzky 及其合作者的一系列开创性论文发展而来（Robins and Rotnitzky, 1992; Robins, Rotnitzky and Zhao, 1994, 1995）。他们建议使用**逆概率加权（IPW）估计函数**。

有趣的是，IPW 最早出现在**抽样调查**文献中（Horvitz and Thompson, 1952），那里的权重已知、由抽样设计决定。在缺失数据设定中，权重通常未知，必须从观测数据估计（例如用一系列重复的 logistic 回归）。这个区别很重要：设计的权重是「已知常数」，估计的权重带抽样误差，方差计算要额外考虑（第 8 章处理）。

### 7.2.1 纵向退出下的权重

考虑一个简化版本：缺失仅限于**退出**（dropout），只对**研究完成者**估计单个权重 $w_i$。每个个体的权重表示「留于研究中直至最后一个预定测量时点」的逆概率：

$$
w_i=\{\Pr(D_i=n+1)\}^{-1}.
$$

它可以依次写成每个时点「继续留在研究中」的条件概率之积的倒数：

$$
\begin{aligned}
w_i
&=\{\Pr(D_i=n+1)\}^{-1}\\
&=\{\Pr(D_i>1\mid D_i\ge1)\times\Pr(D_i>2\mid D_i\ge2)\times\cdots\times\Pr(D_i>n\mid D_i\ge n)\}^{-1}\\
&=(\pi_{i1}\times\pi_{i2}\times\cdots\times\pi_{in})^{-1},
\end{aligned}
\tag{7.1}
$$

其中

$$
\pi_{ik}=\Pr(D_i>k\mid D_i\ge k)
$$

以 $\boldsymbol Y_i$ 与 $\boldsymbol X_i$（可能还有辅助变量 $W_i$）为条件。注意：要确保 $w_i$ 可从观测数据识别，需要对 $\pi_{ik}$ 依赖 $\boldsymbol Y_i,\boldsymbol X_i,W_i$ 的方式作额外假定——MAR 就是其中一种。

### 7.2.2 加权完整病例分析

给定估计权重 $\hat w_i$，即可做**加权完整病例分析**。例如，广义估计方程（GEE；Liang and Zeger, 1986）可以改造为处理缺失数据：对**研究完成者**做逆概率加权 GEE，每个受试者的贡献按 $\hat w_i$ 加权，从而提供均值反应趋势的有效估计。

直觉是：每个受试者对加权分析的贡献被**复制 $w_i$ 次**——一次为自己，$(w_i-1)$ 次为「反应与协变量相同但未完成研究」的受试者。权重为 4 的受试者完成概率 0.25（$1/w_i=0.25$），在完整病例分析中其数据应为自己计 1 次、为未完成者计 3 次。一般地，权重校正了某些反应剖面因退出而在观测数据中代表性不足的问题：对完成者重新加权，使其相当于来自全人群的一个样本。

**注意这只是特例**。Robins et al. (1995) 讨论了纵向数据更一般的加权估计方程，以及「半参数有效」加权估计方程的构造——这就是**增广 IPW（IPWA）**。

### 7.2.3 什么时候有效

上述 IPW 完整病例分析在估计 $w_i$ 的模型正确时有效。**只要无应答模型未被误设，加权方法就给出相合估计量。** 在 MAR 下，$\pi_{ij}$ 被假定仅为「观测协变量与退出前观测应答」的函数，也可依赖能预测退出的观测辅助变量 $W_i$。

对未观测应答的依赖也可以纳入 IPW（Rotnitzky and Robins, 1997; Rotnitzky, Robins, and Scharfstein, 1998）；Scharfstein, Rotnitzky, and Robins (1999) 等讨论了在敏感性分析背景下使用 NMAR 模型。

**IPW 的三个代价**：

1. **对缺失模型全押**：模型错，估计就错，没有后备。
2. **方差**：权重极端（完成概率很低）时，少数个体主导估计，有效样本量骤降。
3. **MAR 之外不可行**：默认 $\pi$ 只依赖观测部分；若退出依赖未观测结局，需要额外的 NMAR 机制模型，而那又回到「不可验证假定」的老问题。

### 交互演示：图 7.2

```html
<div class="viz" data-viz id="viz-07-ipw">
  <div class="viz-head">
    <p class="viz-title">图 7.2　IPW 的权重分布与估计偏倚</p>
    <p class="viz-sub">教学构造：5000 人的一次模拟，Y1~N(0,1)，P(R=1|Y1)=logit⁻¹(a+0.8Y1)，Y2=0.5+0.8Y1+ε。拖动「缺失模型斜率」看权重长尾；切换「完整病例 / IPW」看估计如何移动。数值来自浏览器内重算，与 R 脚本同设定但随机流不同，故不逐位一致。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v07-ipw-slope">缺失模型斜率 <output id="v07-ipw-slope-out">0.8</output></label>
        <input type="range" id="v07-ipw-slope" min="0" max="1.6" step="0.1" value="0.8">
      </div>
      <div class="ctl">
        <label for="v07-ipw-est">估计量</label>
        <select id="v07-ipw-est">
          <option value="cc" selected>完整病例均值</option>
          <option value="ipw">IPW 均值</option>
        </select>
      </div>
    </div>
    <div id="v07-ipw-fig"></div>
    <div class="viz-readout prose" id="v07-ipw-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>权重累积分布</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>最大权重</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v07-ipw-fig");
    var sl = document.getElementById("v07-ipw-slope");
    var es = document.getElementById("v07-ipw-est");
    var rd = document.getElementById("v07-ipw-readout");
    if (!host || !window.MDM) return;
    var MDM = window.MDM;

    // mulberry32
    var seed = 20260707;
    function rnd() {
      seed |= 0; seed = seed + 0x6D2B79F5 | 0;
      var t = Math.imul(seed ^ seed >>> 15, 1 | seed);
      t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t;
      return ((t ^ t >>> 14) >>> 0) / 4294967296;
    }
    function gauss() {
      var u = 0, v = 0;
      while (u === 0) u = rnd();
      while (v === 0) v = rnd();
      return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
    }
    var N = 5000;
    var y1 = [], y2 = [], u = [];
    for (var i = 0; i < N; i++) {
      var a = gauss();
      y1.push(a);
      y2.push(0.5 + 0.8 * a + 0.5 * gauss());
      u.push(rnd());
    }

    // 校准截距使完成率约 70%
    function calib(beta) {
      var lo = -8, hi = 8;
      for (var it = 0; it < 60; it++) {
        var mid = (lo + hi) / 2, s = 0;
        for (var j = 0; j < N; j++) s += 1 / (1 + Math.exp(-(mid + beta * y1[j])));
        if (s / N > 0.70) hi = mid; else lo = mid;
      }
      return (lo + hi) / 2;
    }

    function draw() {
      var beta = +sl.value;
      var a0 = calib(beta);
      var r = [], pi = [], w = [];
      var ncomp = 0, sumW = 0, sumW2 = 0;
      for (var j = 0; j < N; j++) {
        var p = 1 / (1 + Math.exp(-(a0 + beta * y1[j])));
        pi.push(p);
        var rr = u[j] < p ? 1 : 0;
        r.push(rr);
        if (rr) { ncomp++; w.push(1 / p); sumW += 1 / p; sumW2 += 1 / (p * p); }
      }
      var cc = 0, ipwNum = 0, ipwDen = 0;
      for (var k = 0; k < N; k++) {
        if (r[k]) {
          cc += y2[k];
          ipwNum += y2[k] / pi[k];
          ipwDen += 1 / pi[k];
        }
      }
      cc /= ncomp;
      var ipw = ipwNum / ipwDen;
      var ess = sumW * sumW / sumW2;
      var wmax = Math.max.apply(null, w);

      var est = es.value === "cc" ? cc : ipw;
      var C = new MDM.Chart(host, {
        height: 300,
        margin: { top: 22, right: 24, bottom: 52, left: 62 },
        xDomain: [0, 6], yDomain: [0, 1],
        xLabel: "权重 w = 1/π（截断到 6）", yLabel: "累积比例", xTicks: 7, yTicks: 5
      });
      C.setScales([0, 6], [0, 1]).axes();
      var ws = w.slice().sort(function (p, q) { return p - q; });
      var pts = [[0, 0]];
      for (var m = 0; m < ws.length; m++) {
        pts.push([Math.min(ws[m], 6), (m + 1) / ws.length]);
      }
      C.line(pts, { color: "var(--series-3)", width: 2.2 });
      C.vline(wmax, { color: "var(--line-strong)", dash: "4 4" });
      C.text(C.x(Math.min(wmax, 6)) - 6, C.y(0.9), "最大 w=" + wmax.toFixed(2), {
        anchor: "end", size: 10.5, color: "var(--ink-3)"
      });

      sl.nextElementSibling; // noop
      document.getElementById("v07-ipw-slope-out").textContent = beta.toFixed(1);
      var trueVal = 0.5;
      rd.innerHTML =
        "<p>完成 <strong>" + ncomp + "/" + N + "</strong>（" + (100 * ncomp / N).toFixed(1) +
        "%）；完成者 $\\bar Y_1=" + meanOf(y1, r) + "$，退出者 $\\bar Y_1=" +
        meanOf(y1, r, true) + "$；权重最大 " + wmax.toFixed(2) +
        "，Kish 有效样本量 <strong>" + ess.toFixed(0) + "</strong>。</p>" +
        "<p><strong>完整病例均值 = " + cc.toFixed(3) + "</strong>（真值 0.500，偏倚 " +
        (cc - trueVal).toFixed(3) + "）；<strong>IPW 均值 = " + ipw.toFixed(3) +
        "</strong>（偏倚 " + (ipw - trueVal).toFixed(3) + "）。当前图显示 " +
        (es.value === "cc" ? "完整病例" : "IPW") + " 估计。</p>" +
        "<p>斜率越大，退出越集中在低 $Y_1$ 者，完整病例越偏高，权重长尾越重。" +
        "把斜率调到 0（MCAR），两者都无偏，权重全为 1；调到 1.5，完整病例偏倚明显，" +
        "IPW 仍接近真值但有效样本量下降——<strong>这就是 IPW 的「无偏但低效」</strong>。</p>";

      function meanOf(arr, rr, wantMissing) {
        var s = 0, n = 0;
        for (var q = 0; q < N; q++) {
          var ok = wantMissing ? rr[q] === 0 : rr[q] === 1;
          if (ok) { s += arr[q]; n++; }
        }
        return (s / n).toFixed(3);
      }
    }

    sl.addEventListener("input", draw);
    es.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：横轴是权重，纵轴是累积比例。斜率 0 时权重全为 1，曲线是竖直的台阶；斜率 1.5 时曲线向右拖出长尾，最大权重可达 5 以上。切换估计量：完整病例的红线随斜率上升而偏离 0.500，IPW 基本贴住真值但有效样本量（读数栏）下降。**IPW 用方差换无偏**。

---

## 7.3 双重稳健性

### 7.3.1 从 IPW 到 IPWA

完整病例 IPW 只看完整病例，忽略了可用数据中的信息。这推动了对含**增广项**的 IPW 方法的研究。通过纳入一个从可用数据提取信息的增广项，**逆概率加权增广（IPWA）** 给出比未增广 IPW **效率更高**的 $\beta$ 估计量。其中有一类特殊的 IPWA 估计量，称为**双稳健**估计量，性质极有吸引力（Robins, 2000; Robins and Rotnitzky, 2001），是第 9 章的主要焦点。

IPWA 估计函数由两项组成：

1. **IPW 项**：以 $\beta$ 的完整数据无偏估计函数为基础；
2. **增广项**：观测数据的某个函数，选取使其**在给定完整数据的条件下条件均值为零**。

一般地，把增广项加入 IPW 项会提高估计效率。原因直观：增广项在完整数据下均值为零，不影响相合性，却把「完整病例之外的信息」投影进来，减小了残差方差。

### 7.3.2 双稳健的定义

双稳健的关键特征是：它**放宽了缺失概率模型 $\pi_{ij}$ 正确设定的假定**，代价是对 $f(\boldsymbol Y_i\mid\boldsymbol X_i)$ 的模型附加假定。也就是说，双稳健方法要设定**两个**模型：

- 一个用于缺失概率；
- 一个用于不完全数据的分布。

以 $\beta$ 的双稳健估计为例：用观测数据的某个函数增广 IPW GEE。若增广项按完整数据分布**正确选取并建模**，则即使缺失机制模型误设，$\beta$ 的估计量仍相合；反之，若缺失机制模型正确，增广项不需要正确设定，$\beta$ 的估计量也相合（Scharfstein, Rotnitzky, and Robins, 1999, Rejoinder 3.2 节；Robins and Rotnitzky, 2001; van der Laan and Robins, 2003; Bang and Robins, 2005；另见 Lipsitz, Ibrahim, and Zhao, 1999; Lunceford and Davidian, 2004）。

因此，从构造上看：**只要「不完全数据模型」或「缺失机制模型」之一正确——不必两者皆然——就得到 $\beta$ 的无偏估计函数。** 这叫「双重」保护。

两个模型都正确时，双稳健估计量比未增广 IPW 效率更高；效率增益来自它对不完全数据模型的依赖。因此双稳健兼取稳健性与效率。

**注意「双重稳健」不是「永远稳健」**：两个模型都错时，它和任何方法一样有偏；而且它的有限样本行为可能很差（增广项估计不稳定、权重极端时尤甚）。第 9 章会详细讨论。

### 交互演示：图 7.3

```html
<div class="viz" data-viz id="viz-07-dr">
  <div class="viz-head">
    <p class="viz-title">图 7.3　双稳健的「或」逻辑：四种模型组合</p>
    <p class="viz-sub">教学构造的概念图（不是原书图）。纵轴是「估计是否有偏」，横轴是四种组合：缺失模型对/错 × 结果模型对/错。拖动切换方法，看每种方法在哪几格失效。IPW 只看缺失模型；OR（回归插补）只看结果模型；DR 只在两个都错时失效。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v07-dr-method">方法</label>
        <select id="v07-dr-method">
          <option value="ipw">IPW</option>
          <option value="or">OR（结果回归）</option>
          <option value="dr" selected>双稳健 DR</option>
        </select>
      </div>
    </div>
    <div id="v07-dr-fig"></div>
    <div class="viz-readout prose" id="v07-dr-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>无偏</span>
      <span class="item"><span class="swatch" style="background:var(--series-6)"></span>有偏</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v07-dr-fig");
    var sel = document.getElementById("v07-dr-method");
    var rd = document.getElementById("v07-dr-readout");
    if (!host || !window.MDM) return;
    var MDM = window.MDM;

    // 四格：(缺失模型, 结果模型) = (对,对) (对,错) (错,对) (错,错)
    var cells = [
      { miss: "对", out: "对", ok: { ipw: true, or: true, dr: true } },
      { miss: "对", out: "错", ok: { ipw: true, or: false, dr: true } },
      { miss: "错", out: "对", ok: { ipw: false, or: true, dr: true } },
      { miss: "错", out: "错", ok: { ipw: false, or: false, dr: false } }
    ];

    function draw() {
      var method = sel.value;
      var C = new MDM.Chart(host, {
        height: 300,
        margin: { top: 16, right: 20, bottom: 56, left: 20 },
        xDomain: [0, 4], yDomain: [0, 1],
        xTickValues: [], yTickValues: [],
        xFormat: function () { return ""; }, yFormat: function () { return ""; }
      });
      C.setScales([0, 4], [0, 1]).axes();

      cells.forEach(function (c, i) {
        var ok = c.ok[method];
        C.rect(i + 0.08, 0.15, 0.84, 0.6, {
          color: ok ? "var(--series-2)" : "var(--series-6)",
          opacity: 0.72, radius: 6
        });
        C.text(C.x(i + 0.5), C.y(0.72), ok ? "无偏" : "有偏", {
          anchor: "middle", size: 13, color: "#ffffff", weight: 700
        });
        C.text(C.x(i + 0.5), C.y(0.53), "缺失模型：" + c.miss, {
          anchor: "middle", size: 10.5, color: "#ffffff"
        });
        C.text(C.x(i + 0.5), C.y(0.42), "结果模型：" + c.out, {
          anchor: "middle", size: 10.5, color: "#ffffff"
        });
      });

      var texts = {
        ipw: "<p><strong>IPW：</strong>只有缺失模型正确时无偏。第 2 格（缺失对、结果错）无偏；" +
             "第 3 格（缺失错、结果对）<strong>有偏</strong>——结果模型再对也救不了它。" +
             "这就是「对缺失模型全押」。</p>",
        or: "<p><strong>OR（结果回归 / 回归插补）：</strong>只有结果模型正确时无偏。" +
            "第 3 格（缺失错、结果对）无偏；第 2 格（缺失对、结果错）<strong>有偏</strong>。" +
            "与 IPW 恰好互补。</p>",
        dr: "<p><strong>双稳健：</strong>第 2、3 格都无偏——两个模型只要一个对就行；" +
            "只有第 4 格（两个都错）失效。代价是它需要<strong>同时</strong>设定两个模型，" +
            "且有限样本下增广项估计可能不稳定。</p>"
      };
      rd.innerHTML = texts[method];
    }

    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：四种组合排成四格。IPW 只在「缺失模型对」的前两格无偏；OR 只在「结果模型对」的第 1、3 格无偏；DR 在第 1、2、3 格都无偏，只输在第 4 格。**「双重」的意思不是「双倍保险」，而是「两个模型各提供一层保护，任意一层在就行」。**

---

## 7.4 伪似然

### 7.4.1 为什么要伪似然

前两节讨论的是**基于估计函数**的半参数方法。发展这些方法的动因是避免对 $f(\boldsymbol Y_i\mid\boldsymbol X_i)$ 中并非主要科学关注的方面作假定。另一条密切相关但不同的进路，是把估计建立在**伪似然（PL）函数**上（Gong and Samaniego, 1982; Arnold and Strauss, 1991; Liang and Self, 1996）。

伪似然的重要特征：**它逼近真实似然，但求值与极大化远为简单**。最常见的构造是把一系列**低维似然**相乘。

### 7.4.2 成对伪似然

广泛使用的版本是**成对（pairwise）似然**（Cox and Reid, 2004）：把 $f(\boldsymbol Y_i\mid\boldsymbol X_i,\boldsymbol\gamma)$ 替换为反应向量 $\boldsymbol Y_i$ 内**所有可能数对**上的成对密度之积：

$$
\mathcal{PL}_i(\gamma^*)=\prod_{1\le j<k\le n_i}f(Y_{ij},Y_{ik}\mid\boldsymbol X_i,\gamma^*).
\tag{7.2}
$$

参数 $\gamma^*$ 通常是 $\gamma$ 的一个**子向量**。PL 估计 $\hat\gamma^*$ 极大化对数伪似然，令其关于 $\gamma^*$ 的偏导数为零求解。

因为 $\gamma^*$ 是子向量，PL 避免了对许多高阶矩——它们不是科学关注目标——作假定。**只对均值与成对关联建模，PL 推断对高阶矩参数模型的误设稳健。** 代价是：成对似然的各项之间设有「工作独立」假定（它们并非真的独立，因为共享同一个 $Y_{ij}$），因此**标准误必须基于经验或所谓「三明治」方差**（Huber, 1967; White, 1982; Royall, 1986）。

### 7.4.3 其他复合形式

成对似然只是最常用的一种。PL 的一般形态可以复合**任意**一系列低维似然，组成项的选择取决于具体背景，并影响推断的准确性与效率：

- **成对条件似然**：用 $\prod_{1\le j<k\le n_i}f(Y_{ij}\mid Y_{ik},\boldsymbol X_i,\gamma^*)$ 替代联合密度（纵向背景下见 Molenberghs and Verbeke, 2005）；
- **全条件密度复合**：对 $f(Y_{ij}\mid \boldsymbol Y_{i(-j)},\boldsymbol X_i,\gamma^*)$（$j=1,\ldots,n_i$）作复合，其中 $\boldsymbol Y_{i(-j)}$ 是剔除 $Y_{ij}$ 后的向量。这与 FCS（第 13 章）在形式上有亲缘关系，但目标不同：FCS 是填补引擎，PL 是估计方程。

当组成项限定为边际密度和/或条件密度时，通常称为**复合似然**；近期综述见 Varin, Reid and Firth (2011)。

### 7.4.4 二分类重复应答的例子

原文用一个**不涉及缺失数据**的例子说明 PL 的动机，这个例子值得完整走一遍。

设 $\boldsymbol Y_i$ 是二分类应答向量，主要推断目标是 $E(\boldsymbol Y_i\mid\boldsymbol X_i,\beta)$。ML 估计要求完整设定联合分布 $f(\boldsymbol Y_i\mid\boldsymbol X_i,\boldsymbol\gamma)$，其中 $\gamma=(\beta',\alpha')'$，$\alpha$ 是 $\boldsymbol Y_i$ **高阶矩**的参数向量。具体地：$\beta$ 参数化二分类应答向量的均值，$\alpha$ 参数化成对应答的联合概率、三元应答、四元应答，依此类推。

联合分布是多项分布，已有许多替代多项模型，差别在**高阶矩如何参数化**：

| 参数化方式 | 代表文献 |
|---|---|
| 相关系数（Bahadur 展开） | Bahadur (1961); Kupper and Haseman (1978); Altham (1978) |
| 边际比值比 | Dale (1984); McCullagh and Nelder (1989); Lipsitz, Laird, and Harrington (1990); Liang, Zeger, and Qaqish (1992); Becker and Balagtas (1993); Molenberghs and Lesaffre (1994); Lang and Agresti (1994); Glonek and McCullagh (1995) |
| 条件关联（「混合参数」模型） | Fitzmaurice and Laird (1993); Glonek (1996); Molenberghs and Ritter (1996) |

**ML 估计在多数应用中不可行**，至少受三个因素制约：

1. 除 Bahadur 展开外，没有用模型参数计算联合概率的简单表达式，极大化特别困难；
2. 即便有现代计算，除非二分类应答数目很少，拟合仍十分费力；
3. 许多模型对高阶矩误设**不稳健**。

于是宜采用避免对 $f(\boldsymbol Y_i\mid\boldsymbol X_i)$ 许多方面作假定的方法。伪似然在不作完整分布假定的情况下给出 $\beta$ 的估计量：基于成对伪似然时，只要**均值模型与成对关联模型正确设定**，PL 估计量相合。

**「饱和模型参数数」的算术**能让你直观看到问题规模：$n_i$ 个二分类应答的饱和联合分布有 $2^{n_i}-1$ 个自由参数，而成对似然只涉及 $n_i(n_i-1)/2$ 个成对密度。下表对比：

| 每人测量次数 $n_i$ | 成对数 $n_i(n_i-1)/2$ | 饱和联合分布参数 $2^{n_i}-1$ |
|---:|---:|---:|
| 4 | 6 | 15 |
| 6 | 15 | 63 |
| 8 | 28 | 255 |
| 10 | 45 | 1023 |

$n_i=10$ 时，饱和模型要估 1023 个参数，而成对似然只碰 45 个成对结构。这就是 PL 的「降维」：**把指数增长的联合建模，换成二次增长的成对建模**。

### 7.4.5 缺失数据下的伪似然

主要目标仍是 $E(\boldsymbol Y_i\mid\boldsymbol X_i,\beta)$，但数据不完全。两种做法：

**做法一：成对联合密度分解。** 把全数据密度 $f(\boldsymbol Y_i,\boldsymbol R_i\mid\boldsymbol X_i,\boldsymbol\gamma,\boldsymbol\psi)$ 替换为成对联合密度之积：

$$
f(Y_{ij},Y_{ik},R_{ij},R_{ik}\mid\boldsymbol X_i,\gamma^*,\psi)
=\tilde f(Y_{ij},Y_{ik}\mid\boldsymbol X_i,\gamma^*)\,
f(R_{ij},R_{ik}\mid Y_{ij},Y_{ik},\boldsymbol X_i,\psi)
\tag{7.3}
$$

对 $1\le j<k\le n_i$ 取积。这样得到的伪似然**只要求对完整数据分布与成对时点上的缺失示性变量作部分设定**。且 $\gamma^*=(\beta',\alpha^{*\prime})'$，$\alpha^*$ 是 $\alpha$ 中仅对应「成对反应之间关联」的子向量，避免了对许多高阶矩的假定。

**做法二：加权伪得分。** 推断基于**伪得分向量**

$$
S(\gamma^*)=\sum_{i=1}^N\frac{\partial}{\partial\gamma^*}\log\mathcal{PL}_i(\gamma^*),
\tag{7.4}
$$

但每个个体对 $S(\gamma^*)$ 的贡献按**缺失的逆概率**加权。这就是第 10 章详述的 IPW 估计量类。

### 7.4.6 与估计方程方法的关系

伪似然方法与 7.2 节的估计方程方法有许多共同性质：

- 都避免对高阶矩作假定，因而对高阶矩模型的误设稳健；
- 都需要用三明治方差，因为组成项之间不独立；
- 缺失数据下都必须显式考虑缺失机制，才能基于观测数据作有效推断。

第 10 章会说明 IPW 与双稳健思想如何纳入伪似然：每个受试者的贡献按「完全被观测的概率」或「观测至某一时点的概率」的逆概率加权；MAR 下只要权重正确，估计量对完整数据似然函数的误设稳健；双稳健 PL 估计量也会被发展。

### 交互演示：图 7.4

```html
<div class="viz" data-viz id="viz-07-pl">
  <div class="viz-head">
    <p class="viz-title">图 7.4　成对伪似然：参数数目的指数 vs 二次</p>
    <p class="viz-sub">教学构造的算术图（不是原书图）。横轴是每人测量次数 n，纵轴是参数个数（线性轴，看指数增长在末段爆发）。蓝线是饱和联合分布的 2ⁿ−1，橙线是成对伪似然的 n(n−1)/2。拖动 n 看两条线的差距如何拉开。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v07-pl-n">每人测量次数 n <output id="v07-pl-n-out">8</output></label>
        <input type="range" id="v07-pl-n" min="2" max="14" step="1" value="8">
      </div>
    </div>
    <div id="v07-pl-fig"></div>
    <div class="viz-readout prose" id="v07-pl-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>饱和联合 2ⁿ−1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>成对 n(n−1)/2</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v07-pl-fig");
    var sl = document.getElementById("v07-pl-n");
    var rd = document.getElementById("v07-pl-readout");
    if (!host || !window.MDM) return;
    var MDM = window.MDM;

    function draw() {
      var nsel = +sl.value;
      var ns = MDM.linspace(2, 14, 13);
      var sat = ns.map(function (n) { return Math.pow(2, n) - 1; });
      var pair = ns.map(function (n) { return n * (n - 1) / 2; });
      var ymax = Math.pow(2, 14) - 1;
      var ylim = ymax;

      var C = new MDM.Chart(host, {
        height: 320,
        margin: { top: 22, right: 24, bottom: 52, left: 66 },
        xDomain: [2, 14], yDomain: [0, ylim],
        xLabel: "每人测量次数 n", yLabel: "参数个数",
        xTicks: 7, yTicks: 5,
        yFormat: function (v) { return v >= 1000 ? (v / 1000).toFixed(1) + "k" : v.toFixed(0); }
      });
      C.setScales([2, 14], [0, ylim]).axes();
      C.line(ns.map(function (n, i) { return [n, sat[i]]; }), {
        color: "var(--series-1)", width: 2.4
      });
      C.line(ns.map(function (n, i) { return [n, pair[i]]; }), {
        color: "var(--series-2)", width: 2.4
      });
      C.vline(nsel, { color: "var(--line-strong)", dash: "4 4" });
      C.dots([[nsel, Math.pow(2, nsel) - 1]], { color: "var(--series-1)", r: 4.5 });
      C.dots([[nsel, nsel * (nsel - 1) / 2]], { color: "var(--series-2)", r: 4.5 });

      document.getElementById("v07-pl-n-out").textContent = nsel;
      var s = Math.pow(2, nsel) - 1, p = nsel * (nsel - 1) / 2;
      rd.innerHTML =
        "<p>$n=" + nsel + "$ 时：饱和联合分布需要 <strong>" + s +
        "</strong> 个自由参数，成对伪似然只涉及 <strong>" + p +
        "</strong> 个成对密度，比例 <strong>" + (s / p).toFixed(1) + " : 1</strong>。</p>" +
        "<p>这就是 7.4.4 节说的「ML 不可行」：$n=10$ 就要 1023 个参数，" +
        "$n=14$ 需要 16383 个，而 PL 只要 91 个成对项。" +
        "代价是：PL 只用了成对信息，未使用三阶及以上矩；若真实数据结构依赖高阶关联，" +
        "PL 可能损失效率——但相合性只要求均值与成对关联正确。</p>";
    }

    sl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：蓝线（饱和联合）以 $2^n$ 指数上升，橙线（成对）以 $n^2/2$ 二次上升。$n=4$ 时 15 vs 6，$n=10$ 时 1023 vs 45，$n=14$ 时 16383 vs 91。**PL 的卖点不是「更准」，而是「在联合模型不可行时仍能估 $\beta$」**——代价是放弃高阶矩信息、标准误必须用三明治。

---

## 7.5 结语：本章的三个判断

原文的结语给出三个判断，值得当作本章的复习骨架：

1. **参数方法已经成熟，但依赖强假定**。早期文献聚焦于为数据生成机制与缺失机制同时发展参数模型；这些模型许多已成经典，理论基础扎实。但推断的主要目标往往只是相对低维的参数成分（均值反应及其对协变量的依赖），为它绑定整个联合分布模型并不经济。

2. **半参数方法的稳健性来自「少假定」**。无论基于估计函数还是基于伪似然目标函数，半参数估计量都具有稳健性性质，在许多科学应用中格外有吸引力。近年的研究热点是双稳健估计量——在某些模型误设下仍保持良好性质。

3. **软件实现严重落后于理论**。原文的原话是：过去二十年半参数方法进展颇多，但「它们在统计软件中的实现远远落后于理论发展」；若要兑现这些方法处理缺失数据的潜力，「这种局面亟需尽快改观」。

**教学补充**：从 2015 年原书出版到现在的十余年，情况有所改善但仍不均衡。IPW 与双稳健在 causal inference 生态（如 R 的 `tmle`、`drtmle`、`SuperLearner`，Python 的 `econml`）中已较成熟；但针对纵向缺失数据、带复杂缺失模式的半参数估计，仍多依赖研究者自己写估计方程。读这一章时，把「软件落后」当作一个现实约束：方法论文献里的估计量，不一定有开箱即用的实现。

---

## 案例

**教学构造，不是原书数据。** 三个小案例分别对应本章三条路线，全部在 `code/chapter-07.R` 中实跑。

### 案例 1：IPW 校正退出偏倚

5000 人，$Y_1\sim N(0,1)$，$Y_2=0.5+0.8Y_1+\varepsilon$，$\varepsilon\sim N(0,0.5^2)$。完成概率 $\Pr(R=1\mid Y_1)=\mathrm{logit}^{-1}(a+0.8Y_1)$，校准 $a$ 使完成率约 70%。

结果：完成 3432/5000（68.6%）；完成者 $\bar Y_1=0.211$，退出者 $-0.487$；完整数据均值 0.5013。

| 方法 | 估计 | 偏差 |
|---|---:|---:|
| 完整病例 | 0.6746 | +0.1733 |
| IPW（已知权重） | 0.4931 | −0.0082 |
| IPW（估计权重） | 0.4960 | −0.0052 |

权重范围 1.02–5.63，Kish 有效样本量 3195（完成者 3432 人）。**IPW 几乎消除偏倚，代价是有效样本量下降约 7%。**

### 案例 2：双稳健的两个情景

$N=200{,}000$，两个情景各让一个模型正确、一个模型误设。

**情景 A：缺失模型误设，结果模型正确。** 真实 $Y_2=0.5+0.8Y_1+0.3Y_1^2+\varepsilon$，真实退出依赖 $Y_1^2$；分析者的缺失模型只用线性 $Y_1$，结果模型含 $Y_1+Y_1^2$。

| 方法 | 估计 | 偏差 |
|---|---:|---:|
| 真值 | 0.8019 | — |
| IPW | 0.8633 | +0.0614 |
| OR | 0.8020 | +0.0001 |
| DR | 0.8020 | +0.0001 |

**情景 B：缺失模型正确，结果模型误设。** 真实 $Y_2=0.5+0.8Y_1+\varepsilon$，真实退出依赖线性 $Y_1$；分析者的缺失模型正确，结果模型只含截距。

| 方法 | 估计 | 偏差 |
|---|---:|---:|
| 真值 | 0.5006 | — |
| IPW | 0.5000 | −0.0005 |
| OR | 0.6684 | +0.1678 |
| DR | 0.5003 | −0.0003 |

两个情景下 DR 都贴住真值；IPW 在 A 中偏、OR 在 B 中偏。**这就是「或」逻辑的实证版。**

### 案例 3：成对伪似然的参数账本与三明治方差

饱和参数 vs 成对项：$n=4$ 时 15 vs 6，$n=10$ 时 1023 vs 45。三明治演示：300 个整群、每群 4 人、群内相关 0.5；聚类均值的 naive SE 0.0427，按整群的三明治 SE 0.0686，比值 1.61。**忽略群内相关会让标准误偏小约 38%**——成对伪似然面对的是同一类问题。

---

## R 复算

脚本 `code/chapter-07.R`，R 4.6.0，仅用 base R（`glm`、`lm`、`uniroot`），无额外包。所有模拟为教学构造。以下为实际运行输出（`Rscript code/chapter-07.R`，exit 0）：

```text
== 1. IPW：退出依赖已观测的 Y1（MAR），加权完整病例 ==
完成 3432/5000（68.6%）；完成者 Y1 均值 0.211，退出者 -0.487
完整数据均值（基准）0.5013
完整病例均值 0.6746（偏差 +0.1733）
IPW（已知权重）0.4931（偏差 -0.0082）
IPW（估计权重）0.4960（偏差 -0.0052）
权重范围 1.02–5.63，Kish 有效样本量 3195（完成者 3432 人）

== 2. 双稳健：两个模型只有一个正确时 ==
情景 A：缺失模型误设（真实依赖 Y1^2，分析只用 Y1），结果模型正确
  真值 0.8019；IPW 0.8633（偏差 +0.0614）；OR 0.8020（偏差 +0.0001）；DR 0.8020（偏差 +0.0001）
情景 B：缺失模型正确，结果模型误设（只含截距）
  真值 0.5006；IPW 0.5000（偏差 -0.0005）；OR 0.6684（偏差 +0.1678）；DR 0.5003（偏差 -0.0003）
说明：两种情景下 DR 都接近真值；IPW 与 OR 各在一个情景中失效。
这是有限样本模拟，偏差大小随 N 与完成率变化，不应把小数点后数字当作定律。

== 3. 成对伪似然：组合计数与三明治方差 ==
每人测量次数 n  成对数 n(n-1)/2  饱和联合分布的自由参数 2^n-1
             4                6                             15
             6               15                             63
             8               28                            255
            10               45                           1023
聚类均值：naive SE 0.0427；三明治（按整群）SE 0.0686；比值 1.61
naive SE 假设 N*n 个独立观测，忽略同一受试者内的相关，因而偏小；
三明治方差按整群求和，允许群内任意相关。成对伪似然的标准误同理。
```

### 结果解读

**第 1 节**：完整病例偏 +0.173，方向与机制一致（退出者 $Y_1$ 低，故完成者 $\bar Y_1$ 高、$\bar Y_2$ 也偏高）。IPW 用已知权重与估计权重都恢复到 0.493–0.496，偏差不到 0.01。注意估计权重的偏差并不比已知权重更大——这是大样本下的正常现象；小样本中估计权重会带入额外方差。有效样本量 3195 比完成人数 3432 少 237，说明权重长尾确实有代价。

**第 2 节**：情景 A 中 IPW 偏 +0.061，因为缺失模型误设；DR 用正确的结果模型补上了这一块。情景 B 中 OR 偏 +0.168（只含截距，等于用完成者均值代替条件均值），IPW 与 DR 都靠正确的缺失模型保持无偏。注意 DR 在两组里的偏差都在 0.0005 以内，但**这不代表 DR 永远更好**：本模拟中两个模型之一总是正确的，而现实中可能两个都错。

**第 3 节**：参数账本验证了 $2^n-1$ 与 $n(n-1)/2$ 的算术。三明治演示里 naive SE 0.0427 明显偏小（真值应按整群算约 0.0686），比值 1.61 与群内相关 0.5、群大小 4 下的理论膨胀 $\sqrt{1+(4-1)\times0.5}=\sqrt{2.5}\approx1.58$ 接近。**成对伪似然的标准误必须用三明治，这不是可选项。**

---

## 练习

<div class="exercise">
<div class="ex-num">练习 7.1　参数方法的绑定</div>
<p>以选择模型为例，说明为什么 $\beta$ 的相合性要求 $f(\boldsymbol Y_i\mid\boldsymbol X_i,\boldsymbol\gamma)$ 的<strong>整个</strong>模型正确，而不只是均值部分正确。举一个 $\alpha$ 误设导致 $\beta$ 有偏的具体机制。</p>
<details><summary>展开答案</summary>
<div><p>选择模型的观测数据似然是 $f(Y^o,R\mid X)=\int f(Y\mid X,\gamma)f(R\mid Y,X,\psi)dY^m$。积分把 $f(Y\mid X)$ 的完整形状（含 $\alpha$）带进 $R=1$ 的条件分布；若 $\alpha$ 误设，$f(Y\mid X)$ 在 $Y^m$ 区域的形状错，积分结果错，$\beta$ 的估计方程不再是无偏估计函数。具体机制：若真实 $Y$ 的方差随 $X$ 变化而模型假定同方差，退出概率依赖 $Y$ 时，观测到的 $Y$ 分布被非随机地截断，均值的估计方程混入了方差结构的偏差。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.2　写出 IPW 权重</div>
<p>对 $n=4$ 个随访时点、单调退出，写出 $w_i$ 的连乘形式。若某人在第 3 次访视后退出，他的权重是多少？他是否进入加权完整病例分析？</p>
<details><summary>展开答案</summary>
<div><p>$w_i=(\pi_{i1}\pi_{i2}\pi_{i3}\pi_{i4})^{-1}$，$\pi_{ik}=\Pr(D_i>k\mid D_i\ge k)$。第 3 次后退出意味着 $D_i=4$（第 4 次未观测），$\Pr(D_i=5)=0$，权重未定义——他<strong>不进入</strong>完整病例分析，因为完整病例分析只用 $D_i=n+1=5$ 的人。这正是完整病例 IPW 的信息损失：退出者的数据完全不用，只通过权重间接体现。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.3　复制的直觉</div>
<p>解释「权重 $w_i=4$ 的受试者为未完成者计 3 次」这句话。为什么这个复制直觉在权重是估计值时不完全成立？</p>
<details><summary>展开答案</summary>
<div><p>$1/w_i=0.25$ 是他完成研究的概率；在完整病例分析中他代表 $1/0.25=4$ 个同类个体：自己 1 个 + 未完成者 3 个。权重是估计值时，$\hat w_i$ 带抽样误差，复制次数本身是随机的；此外估计权重之间相关（同一 logistic 模型拟合出），复制直觉不能直接用来算方差，必须用线性化或 bootstrap。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.4　IPW 什么时候失效</div>
<p>列出 IPW 相合性的两个关键条件，并各举一个违反的例子。</p>
<details><summary>展开答案</summary>
<div><p>(1) 缺失模型正确：$\pi_{ik}$ 的 logistic 形式与实际依赖一致。违反例：真实退出依赖 $Y_1^2$，模型只用 $Y_1$（本讲情景 A，IPW 偏 +0.061）。(2) $\pi$ 只依赖观测部分（MAR）：若退出依赖未观测的 $Y_2$，即使模型形式对，权重也无法从观测数据识别。违反例：病情恶化者退出，而恶化程度未被观测。两个条件之外还有实践条件：权重不能极端（完成概率接近 0 时方差爆炸）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.5　增广项的条件</div>
<p>IPWA 估计函数中，增广项要满足什么条件？为什么这个条件保证它不破坏相合性、却能提高效率？</p>
<details><summary>展开答案</summary>
<div><p>增广项在给定完整数据下条件均值为零。因此它的期望为零，加入后估计函数的期望仍为零（相合性不变）；但它与 IPW 项相关时能降低估计函数的方差（效率提高）。直观：增广项把完整病例没有覆盖的信息（如未完成者的协变量分布）投影进来，相当于用结果模型「预测」缺失部分，残差项的方差因此变小。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.6　双稳健的边界</div>
<p>「双稳健估计量在两个模型都误设时仍有偏。」这句话是否意味着双稳健没有价值？请从「假定空间」的角度说明它的实际意义。</p>
<details><summary>展开答案</summary>
<div><p>不意味着没价值。双稳健把「必须猜对一个模型」变成「两个模型不能同时错」；在假定空间中，失效区域从「缺失模型错」或「结果模型错」缩小为两者的交集。实际意义：研究者通常对结果模型（科学模型）较有把握、对缺失模型较没把握，双稳健让前者保护后者。但要记住：交集不一定小（两个模型可能因同一未观测混杂而同时错），且有限样本下双稳健可能因增广项不稳定而表现更差。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.7　成对伪似然的参数</div>
<p>为什么成对伪似然的 $\gamma^*$ 通常是 $\gamma$ 的子向量？如果真实数据的高阶关联很强，PL 会损失什么？</p>
<details><summary>展开答案</summary>
<div><p>成对密度 $f(Y_{ij},Y_{ik}\mid X_i,\gamma^*)$ 只涉及均值、方差与成对关联，不含三阶及以上矩的参数，故 $\gamma^*$ 是 $\gamma$ 的子向量。若高阶关联强，PL 忽略这些信息：估计仍相合（只要均值与成对关联模型对），但效率低于正确设定的联合 ML；标准误用三明治后推断仍有效，只是区间更宽。换句话说，PL 用「可能损失效率」换「不依赖高阶矩假定」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.8　三明治方差</div>
<p>成对伪似然为什么不能直接用 Fisher 信息算标准误？用「工作独立」这个词解释。</p>
<details><summary>展开答案</summary>
<div><p>成对似然的各项共享 $Y_{ij}$（例如 $(Y_1,Y_2)$ 与 $(Y_1,Y_3)$ 都含 $Y_1$），彼此不独立；把它们当独立相乘只是「工作独立」的构造，不是真实联合密度。Fisher 信息 $-\partial^2\log\mathcal{PL}/\partial\gamma^2$ 基于「模型正确」的假似然，会低估方差。三明治方差用经验得分的外积（bread 与 meat），不依赖「各项独立」的假定，因此对工作独立的误设稳健。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.9　三种路线的选择</div>
<p>面对一份纵向二分类数据（每人 10 次、20% 退出），你会如何在 IPW、双稳健、伪似然之间选择？至少说出两个决定因素。</p>
<details><summary>展开答案</summary>
<div><p>决定因素示例：(1) 对缺失模型的把握——若退出机制有丰富协变量、logistic 模型可信，IPW 简单直接；若没把握，双稳健用结果模型兜底。(2) 联合分布的可处理性——10 次二分类的饱和联合有 1023 个参数，ML 不可行，伪似然（成对，45 项）是自然选择；若只关心均值与成对关联，PL 最省假定。(3) 软件可用性——IPW/DR 有现成实现（如 `geepack` 的 IPW、`drtmle`），PL 多需自写。(4) 效率要求——DR 在两个模型都对时最有效；PL 放弃高阶矩信息，效率可能较低。合理答法是指出「没有唯一正确选择，取决于你愿意押注哪个模型」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.10　边界与反例</div>
<p>构造一个反例说明：IPW 在 MAR 下相合，但若完成概率的模型正确、权重却极端（某些 $\pi$ 接近 0），估计量在实践中可能不可用。提示：考虑一个罕见但权重巨大的亚组。</p>
<details><summary>展开答案</summary>
<div><p>设 1% 的受试者 $\pi=0.005$（几乎必然退出），其中少数完成者的 $w=200$。这些人的 $Y$ 值若与总体不同，加权均值会被他们主导；估计量在理论上仍相合（大样本、权重正确时），但有限样本方差极大，且对「完成者是否随机」的微小偏离极度敏感。Kish 有效样本量 $(\sum w)^2/\sum w^2$ 会骤降。实践上常用权重截断（如 99 分位）或稳定化权重，但截断会引入少量偏倚——又是一个「偏倚-方差」权衡。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 半参数模型 | semi-parametric model | 对 $f(Y\mid X)$ 部分假定，对缺失机制参数化 |
| 参数方法 | parametric methods | 选择/模式混合/共享参数模型的统称 |
| 滋扰参数 | nuisance parameter | $\alpha$，受试者内关联/方差分量 |
| 外推分布 | extrapolation distribution | $f(Y^m\mid Y^o,R,X)$，观测数据不可识别 |
| 逆概率加权 | inverse probability weighting (IPW) | 按完成概率的倒数加权 |
| 加权完整病例分析 | weighted complete-case analysis | 只分析完成者，但每人加权 |
| 继续概率 | continuation probability | $\pi_{ik}=\Pr(D_i>k\mid D_i\ge k)$ |
| Horvitz–Thompson 估计 | Horvitz–Thompson estimator | 抽样调查中的 IPW 原型 |
| 逆概率加权增广 | inverse probability weighted augmentation (IPWA) | IPW 项 + 增广项 |
| 增广项 | augmentation term | 完整数据下条件均值为零的观测数据函数 |
| 双稳健 | doubly robust | 两模型之一正确即相合 |
| 结果回归 | outcome regression (OR) | 对 $E(Y\mid X)$ 建模后插补/预测 |
| 伪似然 | pseudo-likelihood (PL) | 低维似然之积，逼近真实似然 |
| 成对似然 | pairwise likelihood | $\prod_{j<k}f(Y_j,Y_k\mid X,\gamma^*)$ |
| 成对条件似然 | pairwise conditional likelihood | $\prod_{j<k}f(Y_j\mid Y_k,X,\gamma^*)$ |
| 复合似然 | composite likelihood | 边际/条件密度复合的伪似然 |
| 工作独立 | working independence | 伪似然各项按独立相乘的假定 |
| 三明治方差 | sandwich variance | 经验得分外积构造的稳健方差 |
| 伪得分 | pseudo-score | $\partial\log\mathcal{PL}/\partial\gamma^*$ 之和 |
| 饱和多项模型 | saturated multinomial model | $2^n-1$ 个自由参数 |
| Bahadur 展开 | Bahadur expansion | 用相关系数参数化高阶矩 |
| 边际比值比 | marginal odds ratio | 一种高阶矩参数化 |
| 混合参数模型 | mixed-parameter model | 条件关联参数化 |
| 无偏估计函数 | unbiased estimating function | 期望为零的估计方程 |
| 影响函数 | influence function | 估计量大样本性质的载体（第 8 章） |
| 敏感性参数 | sensitivity parameter | 对不可识别部分作显式假定 |

---

## 易错点

1. **把「半参数」理解成「不作任何假定」**。半参数仍对缺失机制参数化（或半参数化），只是放开 $f(Y\mid X)$ 的分布形状。IPW 对缺失模型全押。
2. **把 IPW 权重当成已知**。缺失数据中权重通常由 logistic 模型估计，带抽样误差；方差计算要考虑估计权重的效应。
3. **以为 IPW 能处理 MNAR**。MAR 下 $\pi$ 只依赖观测部分；MNAR 需要额外的机制模型，那又回到不可验证假定。
4. **把「双稳健」当成「两个模型都错也无偏」**。两个都错时有偏；双稳健只是把失效区域从「任一模型错」缩小到「两个都错」。
5. **以为双稳健永远比 IPW 好**。两个模型都对时 DR 效率更高；但增广项估计不稳定时，DR 的有限样本表现可能比 IPW 差。
6. **把伪似然的标准误按 Fisher 信息算**。成对项共享变量，不独立；必须用三明治方差。
7. **把成对伪似然当成「用了全部信息」**。它只用成对信息，三阶及以上矩被忽略；相合性只要求均值与成对关联正确，效率可能低于联合 ML。
8. **把 $\gamma^*$ 当成 $\gamma$**。$\gamma^*$ 是子向量，PL 估计的是 $\beta$ 与成对关联参数，不是完整的 $\gamma$。
9. **在缺失数据下直接用完整数据伪似然**。缺失机制必须显式纳入（成对联合密度分解或加权伪得分），否则推断基于错误的目标。
10. **把「工作独立」当成「真的独立」**。GEE 与伪似然里的工作独立只是构造简化，不是数据生成假定；标准误必须相应修正。
11. **混淆 IPW 与 MI**。IPW 是重加权观测数据，MI 是生成多个完整数据集；两者都可处理 MAR，但假定与诊断不同。
12. **忽略权重截断的偏倚**。截断极端权重降低方差，但引入少量偏倚；截断点应在敏感性分析中变动。
13. **把「软件没有」当成「方法不能用」**。原文明确指出软件落后于理论；很多半参数估计量需要自己写估计方程，这不代表方法无效。
14. **把本章当技术章**。这是导言章，不推导估计量；真正的技术在第 8–10 章。读本章要建立地图，而不是背公式。

---

## 原书问题记录

1. **「estimating functions」与「estimating equations」混用**：7.2 节说 IPW「estimating functions」，7.5 节说「estimating equations approach」。两者在文献中常互换，但严格说估计函数是方程的左端、估计方程是「函数 = 0」。不影响理解，读时注意。
2. **「Part」指代不明**：原文「The focus of this part of the book」指第 3 部分（第 7–10 章），但本章本身是第 7 章、属该部分；中文译本译为「本书这一部分」尚可，英文读者可能误以为是「本章」。
3. **图 7.1 的「IPWA」与「DR」关系**：原文说 IPWA 是更广的类、DR 是其中特殊子类，但未给出 DR 的具体构造；读者需到第 9 章。本讲图 7.1 用「假定强度」示意，不是原书图。
4. **7.2 节的 $w_i$ 定义与「仅对完成者估计」**：原文说「a single weight, say $w_i$, is estimated only for the study completers」，但 $w_i$ 的公式 $\{\Pr(D_i=n+1)\}^{-1}$ 对退出者也成立（只是他们不进入分析）。措辞略含混，本讲在练习 7.2 澄清。
5. **$\pi_{ik}$ 的条件变量**：原文说 $\pi_{ik}$ 以 $Y_i$ 与 $X_i$ 为条件，但又说 MAR 下只依赖观测部分；两句话不矛盾（$Y_i$ 指观测到的部分），但连续阅读易误解为「依赖全部 $Y_i$」。本讲在 7.2.3 明确。
6. **「semi-parametric」拼写**：原文标题与正文一律用「semi-parametric」（带连字符），而统计文献常写「semiparametric」。本书统一带连字符，引用时按原文。
7. **成对伪似然的 $\gamma^*$ 子向量关系**：原文说「usually a sub-vector」，未给反例；存在 $\gamma^*=\gamma$ 的特例（如二元应答的饱和成对模型），此时 PL 不省参数。本讲未展开，留给第 10 章。
8. **7.4.4 的 ML 三因素**：原文列「至少三个主要因素」，但第三点（对高阶矩误设不稳健）严格说是「模型性质」而非「计算障碍」；三点并列略有范畴混搭。本讲按原文列出，并注明第三点的性质。
9. **参考文献年份疑点**：Rotnitzky, Scharfstein, Su, and Robins (2000) 标注 Biometrics 57, 111–121，但 2000 年 Biometrics 应为第 56 卷；57 卷是 2001 年。疑似排版错误，正文引用未受影响。
10. **「software implementation lags」的判断**：原文说「亟需尽快改观」，这是 2015 年的判断；到 2026 年部分领域已改善（causal inference 生态），但纵向复杂缺失仍不均衡。本讲在 7.5 节的教学补充中说明，不把原书判断当现状。

---

## 复习清单

- [ ] 我能说明参数方法为什么把 $\beta$ 与 $\alpha$ 绑在一起。
- [ ] 我能写出半参数缺失数据模型的两层结构（$f(Y\mid X)$ 放开、$f(R\mid Y,X)$ 参数化）。
- [ ] 我能解释外推分布为什么不可识别，以及敏感性参数如何补上。
- [ ] 我能写出 $w_i=(\pi_{i1}\cdots\pi_{in})^{-1}$ 并说明 $\pi_{ik}$ 的条件。
- [ ] 我能用「复制 $w_i$ 次」解释加权完整病例分析。
- [ ] 我能说出 IPW 相合的两个条件，并各举一个违反的例子。
- [ ] 我能说明 Horvitz–Thompson 权重与缺失数据权重的区别（已知 vs 估计）。
- [ ] 我能写出 IPWA 估计函数的两个组成部分。
- [ ] 我能说明增广项的条件（完整数据下条件均值为零）及其作用。
- [ ] 我能陈述双稳健的「或」逻辑，并画出四格图。
- [ ] 我能说明双稳健在两个模型都错时仍有偏。
- [ ] 我能写出成对伪似然 (7.2) 并说明 $\gamma^*$ 是子向量。
- [ ] 我能解释伪似然为什么必须用三明治方差。
- [ ] 我能复述二分类重复应答的例子：为什么 ML 不可行（三因素）。
- [ ] 我能算出 $n=10$ 时饱和模型 1023 个参数、成对 45 个。
- [ ] 我能写出缺失数据下伪似然的两种做法（成对联合密度 / 加权伪得分）。
- [ ] 我能说明本章与第 8、9、10 章的分工。
- [ ] 我能复述原文结语的三个判断。
- [ ] 我能用本讲案例解释 IPW 如何校正退出偏倚。
- [ ] 我能用情景 A/B 解释 DR 的「或」逻辑。
- [ ] 我能解释三明治 SE 1.61 倍的来源。
- [ ] 我能说出至少三个选择 IPW/DR/PL 的决定因素。

> **下一讲**：[第 8 章　缺失数据方法：半参数视角](08-semi-parametric-perspective.html) —— 从概念地图进入技术核心：影响函数、估计量的几何结构，以及如何构造既稳健又有效的 IPW 估计量类。
