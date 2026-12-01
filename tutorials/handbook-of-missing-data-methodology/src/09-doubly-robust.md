# 第 9 章　双重稳健方法

> 原书第 9 章，印刷页 185–212（PDF 物理页 210–237）。作者：Andrea Rotnitzky、Stijn Vansteelandt。
> 本章讨论 MAR 下总体均值与回归参数的**双重稳健**（double-robust, DR）估计：只要结果模型 $\mathcal M_{sub}$ 与缺失模型 $\mathcal G_{sub}$ 中**至少有一个**正确，估计量就相合且渐近正态。重点是 DR 的代数来源、有限样本缺陷，以及 2006–2012 年间为修补这些缺陷而发展的估计量。
> 记号沿用原书：$\mathbf Z=(\mathbf W,Y)$ 为完整数据，$R$ 为观测示性变量，$\pi_0(\mathbf W)=\Pr(R=1\mid\mathbf W)$，$m_0(\mathbf W)=E(Y\mid\mathbf W,R=1)$；$\beta$ 为感兴趣参数，$\mathcal M_{sub}$ 与 $\mathcal G_{sub}$ 分别为结果与缺失过程的工作模型。

## 学习目标

读完这一讲，你应该能够：

1. 写出横断面缺失数据的目标参数 (9.1)–(9.2)、观测数据与 MAR 假定，并说明 $m_0(\mathbf W)=E(Y\mid\mathbf W,R=1)$ 与 $E(Y\mid\mathbf W)$ 在 MAR 下何时相同。
2. 解释为什么非参数 MLE $\hat\beta_{NPML}=E_N\{E_N(Y\mid\mathbf W,R=1)\}$ 在 $\mathbf W$ 含连续变量时不可行，从而必须引入降维假定。
3. 写出 RI 估计量 $\hat\beta_{RI}(\hat m)=E_N\{\hat m(\mathbf W)\}$ 与 IPW 估计量 $\hat\beta_{IPW}(\hat\pi)=E_N\{R Y/\hat\pi(\mathbf W)\}$，并说明样本有界 IPW (9.6) 为什么落在观测 $Y$ 的最小值与最大值之间。
4. 写出 IPWA 估计方程 (9.8) 与均值形式 (9.9)，说明增广项 $\{R/\hat\pi-1\}m(\mathbf W)$ 的作用。
5. 由 (9.10) 推导双重稳健性：分别假设 $\mathcal M_{sub}$ 正确与 $\mathcal G_{sub}$ 正确，证明 $\hat\beta(\hat\pi,\hat m)$ 相合。
6. 说明未归一化 AIPW 与归一化（Hájek）AIPW 的区别，并解释为什么归一化会破坏双重稳健性。
7. 列举 DR 估计量的四个缺陷 (a)–(d)：极端权重、$\mathcal M_{sub}$ 误设时效率差、估计值可能落在参数空间外、估计方程可能无唯一解。
8. 复述 Scharfstein et al. (1999)、Kang & Schafer (2007) 与 TMLE 三种 DR RI 的构造，并说明它们各自如何保证 (9.13)。
9. 解释 Kang–Schafer 批评：两个模型都轻微误设时，DR RI 的 MSE 可能远大于普通 RI；原因包括外推与 $1/\hat\pi$ 作为协变量。
10. 写出样本有界 DR IPW 的校准条件 (9.19) 与扩展缺失模型 (9.22)–(9.23)，说明 $\varphi$ 的唯一性。
11. 说明 Tan (2006a, 2006b) 如何在 $\mathcal G_{sub}$ 下使 DR 估计量的效率不逊于 IPW，以及为什么 2006a 的估计量本身还不 DR。
12. 说明 9.4.4–9.4.6 的三条效率改进路线：在 IPWA 参数类中同时最小化 $(\nu,\tau)$、Tan (2010a) 的样本有界 IPW、Rotnitzky et al. (2012) 的 DR RI。
13. 写出纵向退出下的离散风险 $\lambda_{0,j}$、乘积权重 $\pi_j$、递归 RI 与递归 DR 的算法。
14. 说明模型选择（尤其是把「只预测缺失、不预测结局」的变量选入缺失模型）为什么会影响 DR 的有限样本表现，并复述 C-TMLE 的处理思路。
15. 用本章 R 复算的结果解释：DR 在何种模型组合下有效、归一化 AIPW 为什么会失效、样本有界性如何体现、纵向递归如何实现双重稳健。

## 先修检查

- **第 7 章**：参数方法与半参数方法的区别、IPW/AIPW 的直觉、成对伪似然。本章把第 7 章的 DR 概念做成系统的估计量构造。
- **第 8 章**：影响函数、M 估计量、三明治方差、正则渐近线性（RAL）。本章的 DR 证明可以只用条件期望完成，但效率讨论需要这些概念。
- **logistic 回归与加权最小二乘**：知道 MLE 的得分方程、WLS 的权重、比值形式的加权均值。
- **条件期望与 MAR**：知道 $E\{R\,g(\mathbf W)\}=E[\pi_0(\mathbf W)g(\mathbf W)]$，以及 $E\{R\,h(Y,\mathbf W)/\pi_0(\mathbf W)\}=E\{h(Y,\mathbf W)\}$。
- **R**：本讲 R 复算只用 base R（`glm`、`lm`、`uniroot`），不需要 JM、joineRML、Stata 或 SAS。

本章的主线可以概括为一句话：**RI 与 IPW 各自依赖一个工作模型；把两者按 (9.9) 的方式相加，就得到一个「或」逻辑的估计量；但「或」逻辑只在大样本、且两个模型都按参数化方式良好逼近时成立，有限样本与模型选择仍会决定成败。**

---

## 9.1 引言：双重稳健的承诺与 Kang–Schafer 的警告

缺失数据分析通常有两条路。一条是**结果回归/回归填补**（regression imputation, RI）：对完整数据的结果模型 $m_0(\mathbf W)=E(Y\mid\mathbf W,R=1)$ 建模，把缺失的 $Y$ 用 $\hat m(\mathbf W)$ 填上。另一条是**逆概率加权**（inverse probability weighting, IPW）：对缺失概率 $\pi_0(\mathbf W)=\Pr(R=1\mid\mathbf W)$ 建模，用 $1/\hat\pi(\mathbf W)$ 给观测者加权。两条路依赖不同的假定：RI 依赖结果模型，IPW 依赖缺失模型。它们各自的风险也很清楚：结果模型外推错了，RI 会偏；某个 $\hat\pi$ 接近 0，IPW 的权重会爆炸。

**双重稳健**的想法是：把两者组合起来，使得只要两个工作模型中有一个正确，估计量就相合。这个想法最早由 Scharfstein, Rotnitzky, and Robins (1999) 在总体均值与回归参数的估计中提出；Robins, Rotnitzky, and van der Laan (2000) 与 Robins and Rotnitzky (2001) 进一步指出，它不是偶然，而是 MAR 下观测数据似然分解的直接结果。

但双重稳健并不是免费午餐。Kang and Schafer (2007) 给出了一个著名的反例：可以构造这样的数据生成机制，使两个工作模型都只是**轻微**误设，而某些 DR 程序的均方误差却大得惊人，甚至远差于普通的 RI。这个批评推动了 2006–2012 年间一系列新估计量的发展：样本有界的 DR IPW、效率不逊于 IPW 的 DR 估计量、在 IPWA 参数类中达到有效的估计量、以及纵向数据的递归 DR。本章按这一历史顺序展开，并在最后讨论模型选择这一仍未解决的问题。

**作者观点与教学补充的区分**：本章 9.2–9.6 的结构、定义与结论均转述原书；标有「教学补充」的段落是本教程加入的解释、数值实验或实践建议，不代表原书立场。所有模拟数据均标为「教学构造，非原书数据」。

---

## 9.2 数据配置、目标参数与识别假定

### 9.2.1 完整数据、观测数据与 MAR

设从一个总体中随机抽取 $N$ 个单元。完整数据为 $\mathbf Z=(\mathbf W,Y)$，其中 $Y$ 是标量结局，$\mathbf W$ 是协变量向量（可能包含用于后续分析的变量）。观测数据为
$$
\mathbf O=(R,\;R\mathbf Z+(1-R)\mathbf W),
$$
即 $R=1$ 时看到 $(Y,\mathbf W)$，$R=0$ 时只看到 $\mathbf W$。$R$ 的观测机制由 $\pi_0(\mathbf W)=\Pr(R=1\mid\mathbf W)$ 刻画。

科学参数 $\beta$ 由完整数据模型 $\mathcal M_{full}$ 定义。本章主要讨论两种情形：

- 总体均值：$\beta=E(Y)$，见 (9.1)。
- logistic 回归参数：$E(Y\mid\mathbf X)=\operatorname{expit}\{[1,\mathbf X^T]\beta\}$，其中 $\mathbf X$ 是 $\mathbf W$ 的子集，见 (9.2)。

识别需要缺失假定。本章的主假定是**随机缺失**（missing at random, MAR）：
$$
R\perp\!\!\!\perp Y\mid\mathbf W.
$$
在横断面情形，它等价于说：在给定 $\mathbf W$ 后，观测与否不携带 $Y$ 的额外信息。MAR 不是对观测数据的可检验限制：当 $\mathcal M_{full}$ 是非参数模型时，观测数据模型本身就是非参数的，任何观测分布都能被某个 MAR 机制拟合（Gill, Rotnitzky, and van der Laan, 1997）。因此 MAR 必须靠背景知识、敏感性分析或外部数据来支持，而不能靠拟合优度检验来证明。

### 9.2.2 非参数 MLE 为什么不可行

在非参数 $\mathcal M_{full}$ 与 MAR 下，$\beta=E(Y)$ 的识别公式是
$$
E(Y\mid\mathbf X)=E\{E(Y\mid\mathbf W,R=1)\mid\mathbf X\}.
$$
于是形式上，非参数 MLE 可以写成
$$
\hat\beta_{NPML}=E_N\{E_N(Y\mid\mathbf W,R=1)\},
$$
其中 $E_N(Y\mid\mathbf W=\mathbf w,R=1)$ 是观测者中 $\mathbf W=\mathbf w$ 那一小撮人的 $Y$ 经验均值。问题在于：当 $\mathbf W$ 含连续变量或维数较高时，对每个缺失单元 $i$，满足 $\mathbf W_j=\mathbf W_i$ 的观测者往往一个也没有，$E_N(Y\mid\mathbf W=\mathbf W_i,R=1)$ 根本不存在。即使 $\mathbf W$ 是离散的，单元格一多，每个单元格的样本量也会少到无法估计。

这就是**维数灾难**。要继续，必须对 $m_0(\mathbf W)=E(Y\mid\mathbf W,R=1)$ 或 $\pi_0(\mathbf W)$ 施加降维假定。前者导向 RI，后者导向 IPW。两种假定都是对观测数据分布的限制，因而是**可检验的**（至少原则上可以用拟合优度或交叉验证来检查），这与 MAR 本身不同。

### 9.2.3 两个工作模型与「或」逻辑

记

- $\mathcal M_{sub}$：对 $m_0(\mathbf W)=E(Y\mid\mathbf W,R=1)$ 的参数或半参数模型；
- $\mathcal G_{sub}$：对 $\pi_0(\mathbf W)=\Pr(R=1\mid\mathbf W)$ 的参数或半参数模型。

$\mathcal M_{sub}$ 与 $\mathcal G_{sub}$ 分别诱导出观测数据的子模型。DR 估计量的目标是：在**并集模型** $\mathcal M_{sub}\cup\mathcal G_{sub}$ 下对 $\beta$ 相合且渐近正态（CAN）。也就是说，只要 $\mathcal M_{sub}$ 正确，或者 $\mathcal G_{sub}$ 正确，无论哪一个，估计量都有效；不要求两者同时正确。

这个「或」逻辑是 DR 的全部卖点，也是它最容易被误读的地方。它说的是**大样本相合性**，不是有限样本的均方误差，也不是「两个模型都错时仍然稳健」。9.4.2 节的 Kang–Schafer 例子会说明：两个模型都错时，DR 的有限样本表现可以比普通 RI 更差。

### 交互演示：图 9.1　四种模型组合下的偏差与 MSE

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 9.1　四种模型组合下的偏差与 MSE</p>
    <p class="viz-sub">数值来自本章 R 复算的第 1 节（300 次重复，N = 4000；教学构造，非原书数据）。纵轴为绝对偏差或 MSE；选择情景与指标，观察 DR 何时与 RI/IPW 同步、何时失效。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="sc91">模型组合</label>
        <select id="sc91">
          <option value="m_ok_g_bad" selected>结果模型正确、缺失模型错误</option>
          <option value="both_correct">两个模型都正确</option>
          <option value="g_ok_m_bad">缺失模型正确、结果模型错误</option>
          <option value="both_bad">两个模型都错误</option>
        </select>
      </div>
      <div class="ctl">
        <label for="metric91">指标</label>
        <select id="metric91">
          <option value="bias">绝对偏差 |均值 − 2.5|</option>
          <option value="mse">均方误差 MSE</option>
        </select>
      </div>
    </div>
    <div id="fig91"></div>
    <div class="viz-readout" id="readout91"></div>
  </div>
</div>
<script>
(function () {
  var DATA = {
    both_correct: {
      name: "两个模型都正确",
      mean: [2.497, 2.497, 2.498, 2.497],
      mse: [0.006, 0.006, 0.005, 0.005]
    },
    m_ok_g_bad: {
      name: "结果模型正确、缺失模型错误",
      mean: [4.276, 4.274, 2.498, 2.498],
      mse: [3.169, 3.162, 0.005, 0.005]
    },
    g_ok_m_bad: {
      name: "缺失模型正确、结果模型错误",
      mean: [2.497, 2.497, 4.272, 2.497],
      mse: [0.006, 0.006, 3.156, 0.006]
    },
    both_bad: {
      name: "两个模型都错误",
      mean: [4.276, 4.274, 4.272, 4.276],
      mse: [3.169, 3.162, 3.156, 3.169]
    }
  };
  var EST = ["IPW", "IPW-H", "RI", "DR"];
  var COLORS = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];

  function init() {
    var host = document.getElementById("fig91");
    var sc = document.getElementById("sc91");
    var metric = document.getElementById("metric91");
    var readout = document.getElementById("readout91");
    if (!host || !sc || !metric || !window.MDM) return;

    function draw() {
      var d = DATA[sc.value];
      var isBias = metric.value === "bias";
      var vals = isBias ? d.mean.map(function (v) { return Math.abs(v - 2.5); })
                        : d.mse.slice();
      var ymax = isBias ? 1.95 : 3.45;
      var C = new MDM.Chart(host, {
        height: 320,
        margin: { top: 24, right: 18, bottom: 58, left: 58 },
        xDomain: [0, 4],
        yDomain: [0, ymax],
        yTicks: 5,
        xTicks: 4,
        xTickValues: [0.5, 1.5, 2.5, 3.5],
        xFormat: function () { return ""; },
        yFormat: function (v) { return MDM.fmt(v, 2); },
        yLabel: isBias ? "|偏差|" : "MSE",
        xLabel: "估计量"
      });
      C.setScales([0, 1], [0, ymax]).axes();
      C.hline(0, { color: "var(--line-strong)", dash: "none" });
      for (var i = 0; i < vals.length; i++) {
        var v = vals[i];
        C.rect(i + 0.16, 0, 0.68, v, {
          color: COLORS[i], opacity: 0.9, radius: 3
        });
        C.text(C.x(i + 0.5), C.y(v) - 7, MDM.fmt(v, isBias ? 3 : 3), {
          anchor: "middle", baseline: "bottom", color: "var(--ink)", size: 11
        });
        C.text(C.x(i + 0.5), C.H - C.m.bottom + 20, EST[i], {
          anchor: "middle", baseline: "top", color: "var(--ink-2)", size: 12
        });
      }
      var drBias = d.mean[3] - 2.5;
      var drMse = d.mse[3];
      readout.innerHTML = "当前情景：<strong>" + d.name + "</strong>。" +
        "DR 的有符号偏差 = <strong>" + MDM.fmt(drBias, 4) + "</strong>，" +
        "MSE = <strong>" + MDM.fmt(drMse, 4) + "</strong>。" +
        (sc.value === "m_ok_g_bad"
          ? " 结果模型正确时，RI 与 DR 都接近 2.5；IPW 因缺失模型错误而明显偏高。图中未画归一化 AIPW：它的 MSE 为 12.65，会把纵轴压缩得看不清。"
          : sc.value === "g_ok_m_bad"
          ? " 缺失模型正确时，IPW 与 DR 都接近 2.5；RI 因结果模型错误而明显偏高。"
          : sc.value === "both_bad"
          ? " 两个模型都错误时，四种估计量都偏离 2.5；DR 并没有「两个都错也稳健」的魔法。"
          : " 两个模型都正确时，四种估计量都接近 2.5，差异主要是模拟误差。");
    }

    sc.addEventListener("change", draw);
    metric.addEventListener("change", draw);
    draw();
  }

  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 9.1 的读法：先选「结果模型正确、缺失模型错误」，看 RI 与 DR 的柱子几乎为零、IPW 的柱子很高；再选「缺失模型正确、结果模型错误」，看角色互换；最后选「两个模型都错误」，看所有柱子都变高。这个「或」逻辑正是 DR 的定义，但它只在两种模型组合的边界上成立，不是对任意误设的保险。

---

## 9.3 两种降维策略

### 9.3.1 回归填补（RI）

RI 对
$$
m_0(\mathbf W)=E(Y\mid\mathbf W,R=1)
$$
建模。注意这里的条件是 $R=1$：$m_0$ 是**观测者中**给定 $\mathbf W$ 的 $Y$ 条件均值。只有在 MAR 下，它才等于完整数据条件均值 $E(Y\mid\mathbf W)$。这一点在写作与代码中都容易搞错：R 里拟合 `lm(Y ~ W, subset = R == 1)` 是对的；用全部数据（包括缺失 $Y$）拟合则根本不可能。

在模型 $\mathcal M_{sub}$ 下得到 $\hat m(\cdot)$ 后，总体均值的 RI 估计量为
$$
\hat\beta_{RI}(\hat m)=E_N\{\hat m(\mathbf W)\}.
$$
对回归参数 $\beta$，则把填补后的 $\hat Y=\hat m(\mathbf W)$ 当作完整数据结局，对 $\mathbf X$ 做默认的 OLS 或加权最小二乘。

**优点**：

- 若 $\mathcal M_{sub}$ 正确，RI 是 $\mathcal M_{sub}$ 下的 MLE（在正态/恒等链接等默认条件下），因而在 $\mathcal M_{sub}$ 下渐近有效。
- 对均值估计，只要 $\hat m$ 的取值落在参数空间内，RI 也落在参数空间内；对二值 $Y$，这要求 $\hat m\in[0,1]$。
- 它直接利用结果与协变量的关系，通常在结果模型正确时比 IPW 更有效。

**缺点**：

- 若 $\mathcal M_{sub}$ 错误，偏差取决于模型在**无应答者协变量区域**的外推。当应答者与无应答者的 $\mathbf W$ 分布集中在不同区域时，轻微误设就能造成很大偏差。
- 常规的 bootstrap 或正态近似标准误只反映抽样不确定性，**不反映外推不确定性**。在极端情况下，观测数据对目标参数几乎没有信息，但标准误仍可能看起来很小，从而掩盖问题。
- 对回归参数，如果完整数据模型以 $\mathbf X\subset\mathbf W$ 为条件，而填补模型需要以整个 $\mathbf W$ 为条件，现成的模型形式可能冲突。例如 (9.2) 的 logistic 模型下，$E[\operatorname{expit}\{\gamma^T[1,\mathbf W^T]^T\}\mid\mathbf X]$ 一般不再是 $\operatorname{expit}\{\beta^T[1,\mathbf X^T]^T\}$ 的形式。

### 9.3.2 逆概率加权（IPW）

IPW 对
$$
\pi_0(\mathbf W)=\Pr(R=1\mid\mathbf W)
$$
建模。得到 $\hat\pi(\mathbf W)$ 后，两种常见的 IPW 估计量为
$$
\hat\beta_{IPW}(\hat\pi)=E_N\!\left\{\frac{R Y}{\hat\pi(\mathbf W)}\right\},
\qquad
\hat\beta_{B,IPW}(\hat\pi)=
\frac{E_N\{R Y/\hat\pi(\mathbf W)\}}{E_N\{R/\hat\pi(\mathbf W)\}}.
$$
第一个是未归一化（Horvitz–Thompson 型）形式；第二个是比值（Hájek）形式，原书称为**样本有界 IPW**（subscript B）。对均值估计，$\hat\beta_{B,IPW}$ 是观测者 $Y$ 的加权平均，权重为 $1/\hat\pi$，所以它一定落在观测到的 $Y$ 的最小值与最大值之间。这是它相对未归一化 IPW 的一个有限样本优点。

IPW 的识别依据是恒等式
$$
E(Y\mid\mathbf X)=E\{R\,\pi_0(\mathbf W)^{-1}Y\mid\mathbf X\},
$$
见 (9.7)。直观上，$R/\pi_0(\mathbf W)$ 把每个观测者「代表」了约 $1/\pi_0$ 个像他一样的人；加权后，观测者的分布被还原为完整数据分布。

**优点**：

- 只需要缺失模型；不需要对结果模型外推。即使应答者与无应答者的 $\mathbf W$ 分布不重叠，IPW 也不直接外推 $Y$，而是依赖 $\pi_0$ 的正确设定。
- 容易推广到复杂的数据结构与目标参数；现成软件多。

**缺点**：

- 当某个 $\pi_0(\mathbf W_i)$ 接近 0 时，$1/\pi_0$ 很大；$\hat\pi$ 的微小低估就会给该观测者不成比例的权重，导致有限样本偏倚与方差爆炸。
- 即使 $\mathcal G_{sub}$ 正确，IPW 在 $\mathcal G_{sub}$ 下通常不是有效的；它的渐近方差可能远大于利用结果模型的估计量。
- 若 $\mathcal G_{sub}$ 错误，偏差不会因为结果模型正确而自动消失——这正是 DR 要解决的问题。

### 9.3.3 IPWA：两者之间的桥

把 IPW 与一个填补函数 $m(\mathbf W)$ 组合，得到**逆概率加权增广**（IPWA）估计量。对一般参数 $\beta$，它由估计方程
$$
E_N\!\left[
R\hat\pi(\mathbf W)^{-1}d(\mathbf Z;\beta)
-\left\{R\hat\pi(\mathbf W)^{-1}-1\right\}d^0(\mathbf W;\beta)
\right]=0
$$
定义，见 (9.8)，其中 $d(\mathbf Z;\beta)$ 是完整数据的默认得分/估计函数，$d^0(\mathbf W;\beta)$ 是把 $Y$ 换成 $m(\mathbf W)$ 后的同一函数。对总体均值，$d(\mathbf Z;\beta)=Y-\beta$，$d^0(\mathbf W;\beta)=m(\mathbf W)-\beta$，上式化简为
$$
\hat\beta(\hat\pi,m)
=\hat\beta_{IPW}(\hat\pi)
-E_N\!\left[\left\{\frac{R}{\hat\pi(\mathbf W)}-1\right\}m(\mathbf W)\right],
$$
见 (9.9)。换句话说，IPWA = IPW 减去一个「增广项」；增广项用 $m(\mathbf W)$ 修正 IPW 的抽样波动。

IPWA 的三个关键性质（原书 9.3.2 末与 9.4 开头）：

1. 在 $\mathcal G_{sub}$ 下，若 $\hat\pi$ 是 $\pi_0$ 的有效估计，则 $\hat\beta(\hat\pi,m)$ 在「使用同一 $d$ 的 IPWA 类」中局部有效；当 $m$ 已知时，它达到该类的方差下界。
2. 当 $m$ 取遍所有函数、$d$ 取遍所有完整数据无偏估计函数时，IPWA 类在渐近意义上等价于 $\mathcal G_{sub}$ 下所有 CAN 估计量（Robins, Rotnitzky, and Zhao, 1994）。
3. 若 $m=m_0$ 且 $\mathcal M_{sub}$ 正确，则增广项在 $\pi_0$ 处均值为零，$\hat\beta(\hat\pi,m_0)$ 即使 $\mathcal G_{sub}$ 错误也相合——这就是下一节的双重稳健性。

---

## 9.4 随机缺失数据下的双重稳健估计

### 9.4.1 DR 的代数来源

把 (9.9) 改写为
$$
\hat\beta(\hat\pi,\hat m)
=\hat\beta_{RI}(\hat m)
+E_N\!\left[
\frac{R}{\hat\pi(\mathbf W)}\{Y-\hat m(\mathbf W)\}
\right],
$$
见 (9.10)。这个恒等式是 DR 的全部秘密：

- **若 $\mathcal M_{sub}$ 正确**，则 $\hat m\to m_0$，且对任意 $\pi$，
  $$
  E\!\left[\frac{R}{\pi(\mathbf W)}\{Y-m_0(\mathbf W)\}\right]
  =E\!\left[\frac{\pi_0(\mathbf W)}{\pi(\mathbf W)}
  E\{Y-m_0(\mathbf W)\mid\mathbf W,R=1\}\right]=0.
  $$
  所以 (9.10) 的第二项以 $1/\sqrt N$ 速率趋于零，$\hat\beta(\hat\pi,\hat m)$ 与 $\hat\beta_{RI}(\hat m)$ 有相同的极限，后者在 $\mathcal M_{sub}$ 下相合。注意这里**不需要 $\pi$ 正确**。
- **若 $\mathcal G_{sub}$ 正确**，则 $\hat\pi\to\pi_0$，第二项是均值为零的无偏估计函数；第一项 $\hat\beta_{RI}(\hat m)$ 即使 $\hat m$ 不趋于 $m_0$，第二项的期望也会把偏差抵消，使得整个表达式在 $\beta$ 处收敛到零。更具体地，对均值估计，
  $$
  E\!\left[\frac{R}{\pi_0}\{Y-\hat m\}\right]
  =E(Y)-E\{\hat m(\mathbf W)\},
  $$
  恰好抵消 $\hat\beta_{RI}(\hat m)=E_N\{\hat m(\mathbf W)\}$ 的偏差。

两个方向合起来：只要 $\mathcal M_{sub}$ 或 $\mathcal G_{sub}$ 有一个正确，$\hat\beta(\hat\pi,\hat m)$ 就是 CAN。这就是「双重稳健」的代数来源。

对回归参数，同样的论证通过 (9.11)–(9.12) 完成：把 (9.8) 的左端重排为
$$
E_N\{d^0(\mathbf W;\beta)\}
+E_N\!\left[
R\hat\pi^{-1}\{d(\mathbf Z;\beta)-d^0(\mathbf W;\beta)\}
\right]=0,
$$
见 (9.11)。在 $\mathcal M_{sub}$ 下，第一个经验均值在真值处趋于零；第二个经验均值在任意 $\pi$ 下也趋于零。对 logistic 模型 (9.2)，(9.12) 把这两个部分写成得分与增广项的和。

**历史注记**：Scharfstein et al. (1999) 首先证明了总体均值的局部有效 IPWA 估计量的 DR 性质；Robins, Rotnitzky, and van der Laan (2000) 与 Robins and Rotnitzky (2001) 指出，这是 MAR 下似然分解的必然结果——一个因子只依赖缺失概率，另一个因子不依赖缺失概率，因此两个因子可以分别由 $\mathcal G_{sub}$ 与 $\mathcal M_{sub}$ 捕捉。

**DR 的四个缺陷**（原书明确列出，后文逐一修补）：

a. 当某些 $\pi_0(\mathbf W)$ 接近 0 时，有限样本表现差。
b. 当 $\mathcal M_{sub}$ 误设时，在 $\mathcal G_{sub}$ 下的大样本效率可能很差；甚至不如 $\hat\beta_{B,IPW}(\hat\pi)$ 或 $\hat\beta_{IPW}(\hat\pi)$。
c. 均值估计 $\hat\beta(\hat\pi,\hat m)$ 可能落在参数空间之外（例如二值 $Y$ 的估计小于 0 或大于 1）。
d. 回归参数的估计方程可能没有唯一解。

**教学补充（归一化的代价）**：很多教材与软件把 AIPW 写成比值形式
$$
\hat\beta_{AIPW,H}=
\frac{E_N\{R Y/\hat\pi+(R-\hat\pi)\hat m/\hat\pi\}}
{E_N\{R/\hat\pi\}}.
$$
这个形式是样本有界的（它是观测 $Y$ 的加权平均加上增广修正），但它**一般不再双重稳健**。原因是分母 $E_N\{R/\hat\pi\}$ 在 $\hat\pi$ 错误时收敛到 $E\{\pi_0/\hat\pi\}\neq 1$，把分子的无偏性破坏了。本章 R 复算第 1 节给出了直接证据：在「结果模型正确、缺失模型错误」的情景下，未归一化 DR 的均值是 2.498（真值 2.5），而归一化 AIPW 的均值是 6.051。9.4.3 节的校准条件 (9.19)–(9.23) 正是为了在保持样本有界性的同时恢复 DR。

### 9.4.2 三个 DR RI 估计量

DR RI 的思路是：不直接计算 $\hat\beta(\hat\pi,\hat m)$，而是构造一个填补 $\hat m$，使它满足
$$
E_N\!\left[
R\hat\pi(\mathbf W)^{-1}\{Y-\hat m(\mathbf W)\}
\right]=0,
$$
见 (9.13)。一旦 (9.13) 成立，由 (9.10) 可知 RI 估计量 $\hat\beta_{RI}(\hat m)=E_N\{\hat m(\mathbf W)\}$ 恰好等于 DR 估计量 $\hat\beta(\hat\pi,\hat m)$，因而自动 DR。对回归参数，对应的条件是 (9.14)。

历史上提出了三种构造：

**（1）Scharfstein et al. (1999) 的扩展 GLM**。假定 $\mathcal G_{sub}$ 给出参数缺失模型 $\pi(\mathbf W;\alpha_0)$，得到 MLE $\hat\pi_{ML}(\mathbf W)$；假定 $\mathcal M_{sub}$ 给出广义线性模型
$$
m_0(\mathbf W)=\Psi^{-1}\{\tau_0^T v(\mathbf W)\},
$$
见 (9.16)。为强制 (9.13)，拟合扩展模型
$$
\Psi\{m(\mathbf W)\}=\tau^T v(\mathbf W)
+\delta\,\hat\pi_{ML}(\mathbf W)^{-1},
$$
见 (9.17)。在 $\mathcal M_{sub}$ 正确时，扩展模型在 $\delta=0$ 处正确；而扩展模型中关于 $\delta$ 的得分方程恰好是 (9.13)。因此 $\hat m$ 满足 (9.13)，所得 RI 估计量在 $\mathcal M_{sub}\cup\mathcal G_{sub}$ 下 DR。

**（2）Kang & Schafer (2007) 的加权最小二乘**。在应答者中，用权重 $1/\hat\pi_{ML}(\mathbf W)$ 对 (9.16) 做 WLS，并**包含截距项**。WLS 的截距得分方程是
$$
\sum_{i:R_i=1}\frac{1}{\hat\pi_{ML}(\mathbf W_i)}
\{Y_i-\hat m(\mathbf W_i)\}=0,
$$
正是 (9.13)。因此所得 RI 估计量也 DR。它比第一种简单，且在 Kang–Schafer 的模拟中通常比第一种稳定。

**（3）目标极大似然估计（TMLE）**。先得到初始填补 $\hat m_{init}(\mathbf W)$（可以是参数模型、平滑器或集成学习器），再拟合单参数扩展模型
$$
\Psi\{m(\mathbf W)\}=\Psi\{\hat m_{init}(\mathbf W)\}
+\delta\,\hat\pi_{ML}(\mathbf W)^{-1},
$$
见 (9.18)。这实际上是 (9.17) 的「单参数」版本：只含一个协变量 $1/\hat\pi_{ML}$，并以 $\Psi\{\hat m_{init}\}$ 为 offset。对二值 $Y$，取 $\Psi=\operatorname{logit}$，用加权 logistic 回归拟合 $\delta$，得到 $\hat m_{TMLE}$；由于 $\operatorname{expit}$ 的值域是 $(0,1)$，估计量自动落在参数空间内。对一般有界 $Y\in[a,b]$，Gruber and van der Laan (2010) 先变换 $Y^\dagger=(Y-a)/(b-a)$，用 logistic 链接估计 $\beta^\dagger=E(Y^\dagger)$，再反变换 $a+(b-a)\hat\beta^\dagger$，从而保证样本有界性。

TMLE 与前两种的区别在于：它不要求 $\mathcal M_{sub}$ 是参数模型；$\hat m_{init}$ 可以来自非参数平滑或 super learner，扩展模型只负责「瞄准」目标参数。代价是计算更复杂，且 $\hat m_{init}$ 的收敛速率会影响渐近性质。

**Kang–Schafer 批评**：这三种 DR RI 在 $\mathcal G_{sub}$ 与 $\mathcal M_{sub}$ 都正确时有相同的渐近分布，但当其中一个轻微误设时，表现可能天差地别。Kang and Schafer (2007) 的模拟显示：在恒等链接下，第一种 DR RI 的 MSE 可能远大于第二种，而第二种又可能差于普通的 OLS RI。原因有两个：

- 当应答者与无应答者的协变量分布集中在不同区域时，RI 本来就需要外推；缺失模型错误时，(9.13) 中的 $1/\hat\pi$ 会给协变量空间中「远离无应答者区域」的观测者过大权重，使外推更糟。
- 第一种与第三种把 $1/\hat\pi$ 作为**协变量**放进 $m_0$ 的模型，高权重观测者对模型拟合施加不当影响，问题更严重。

这不是对 DR 定理的反驳：DR 是渐近、逐点于并集模型的陈述；在有限样本、两个模型都误设、且存在外推时，MSE 的排序可以反过来。本章 R 复算第 2 节用一个 Kang–Schafer 风格的教学构造复现了这一点：DR RI 的 MSE 为 8.82，普通 RI 为 3.27，AIPW 为 1.16。

### 9.4.3 双重稳健的样本有界 IPW

另一条路线从 IPW 出发，构造一个既样本有界又 DR 的估计量。关键是让 $\hat\pi$ 满足
$$
E_N\!\left[
\left\{R\hat\pi(\mathbf W)^{-1}-1\right\}d^0(\mathbf W;\hat\beta_{RI}(\hat m))
\right]=0,
$$
见 (9.19)。在这个条件下，样本有界 IPW 估计量 $\hat\beta_{B,IPW}(\hat\pi)$（即 (9.6) 的解）也满足增广估计方程
$$
E_N\!\left[
R\hat\pi^{-1}d(\mathbf Z;\beta)
-\left\{R\hat\pi^{-1}-1\right\}d^0(\mathbf W;\hat\beta_{RI}(\hat m))
\right]=0,
$$
见 (9.20)。DR 的证明比 9.4.1 更精细，因为增广项是在一个初步的 DR RI 估计量 $\hat\beta_{RI}(\hat m)$ 处取值的；但结论相同：在 $\mathcal G_{sub}$ 下，增广项趋于零；在 $\mathcal M_{sub}$ 下，(9.21) 的第一项恒为零，第二项收敛到 $\beta$ 的无偏估计函数。

对总体均值，Robins et al. (2007) 给出一个具体的 $\hat\pi$：拟合扩展模型
$$
\pi_{ext}(\mathbf W;\varphi)
=\operatorname{expit}\!\left[
\operatorname{logit}\{\hat\pi_{ML}(\mathbf W)\}
+\varphi\{\hat m(\mathbf W)-\hat\beta_{RI}(\hat m)\}
\right],
$$
见 (9.22)，其中 $\hat\pi_{ML}$ 是 $\mathcal G_{sub}$ 下的 MLE，$\hat m$ 是某个结果模型拟合，$\hat\beta_{RI}(\hat m)=E_N\{\hat m(\mathbf W)\}$。$\varphi$ 不由极大似然估计，而由校准方程
$$
E_N\!\left[
\{\hat m(\mathbf W)-\hat\beta_{RI}(\hat m)\}
\left\{R\,\pi_{ext}(\mathbf W;\varphi)^{-1}-1\right\}
\right]=0
$$
确定，见 (9.23)。原书指出：该方程左端是 $\varphi$ 的连续、严格递减函数，上下无界，因此有唯一解；由估计方程的无偏性，$\hat\varphi\to0$，从而 $\hat\pi=\pi_{ext}(\cdot;\hat\varphi)$ 在 $\mathcal G_{sub}$ 下收敛到 $\pi_0$。

得到 $\hat\pi$ 后，样本有界 IPW 估计量为
$$
\hat\beta_{B,IPW}(\hat\pi)
=\frac{E_N\{R Y/\hat\pi(\mathbf W)\}}{E_N\{R/\hat\pi(\mathbf W)\}}.
$$
它是观测 $Y$ 的加权平均，必然落在 $[\min_i Y_i,\max_i Y_i]$ 内；同时，由于 $\hat\pi$ 满足 (9.19)，它又是 DR 的。

**与抽样调查的联系**：这个构造与有限总体均值的**校准估计量**（calibration estimator）密切相关。给定辅助变量及其已知总体均值，校准估计量要求：把辅助变量代替结局代入估计量时，恰好还原其已知总体均值。Lumley, Shaw, and Dai (2011) 综述了 DR 与校准的联系；Tan (2013) 把 9.4.5 节的样本有界高效估计量改造为泊松拒绝抽样/高熵抽样下的校准估计量；Kott and Liao (2012) 讨论了简单随机抽样下与 $\hat\beta_{B,IPW}$ 一致的估计量。

### 交互演示：图 9.2　样本有界性与参数空间

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 9.2　样本有界性与参数空间</p>
    <p class="viz-sub">教学构造的小例子，非原书数据：10 个观测者的 $Y\in\{0,1\}$ 固定为 0,0,0,0,1,1,1,1,1,1；另有 2 个无应答者，其 $W$ 分别为 $-d$ 与 $-2d$。拖动 $d$，看线性 RI 的均值何时离开参数空间 $[0,1]$；logistic RI 始终留在带内。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="dist92">无应答者的外推距离 $d$：<output id="dist92-out">100</output></label>
        <input type="range" id="dist92" min="10" max="100" step="5" value="100">
      </div>
    </div>
    <div id="fig92"></div>
    <div class="viz-readout" id="readout92"></div>
  </div>
</div>
<script>
(function () {
  // 观测者的 W = 0..9，Y = 0,0,0,0,1,1,1,1,1,1；
  // 用这 10 个点拟合 Y ~ W 的 OLS，得到截距 -0.055、斜率 0.145（本章 R 复算）。
  var A = -0.055, B = 0.145;
  var OBS_Y = [0, 0, 0, 0, 1, 1, 1, 1, 1, 1];

  function init() {
    var host = document.getElementById("fig92");
    var slider = document.getElementById("dist92");
    var out = document.getElementById("dist92-out");
    var readout = document.getElementById("readout92");
    if (!host || !slider || !window.MDM) return;

    function draw() {
      var d = +slider.value;
      out.textContent = d;
      var preds = [];
      for (var i = 0; i < 10; i++) preds.push(A + B * i);
      preds.push(A + B * (-d));
      preds.push(A + B * (-2 * d));
      var ri = preds.reduce(function (s, v) { return s + v; }, 0) / preds.length;
      var obsMean = OBS_Y.reduce(function (s, v) { return s + v; }, 0) / OBS_Y.length;
      var logitRI = 0.5; // 10 个观测点上 logistic 完全分离，预测为 0/1；均值为 6/12

      var C = new MDM.Chart(host, {
        height: 260,
        margin: { top: 34, right: 26, bottom: 44, left: 30 },
        xDomain: [-4.2, 1.6],
        yDomain: [-1, 1],
        xTicks: 6,
        yTicks: 3,
        xLabel: "估计值",
        yLabel: "",
        yFormat: function () { return ""; }
      });
      C.setScales([-4.2, 1.6], [-1, 1]).axes();
      // 参数空间 [0,1] 的色带
      C.rect(0, -0.45, 1, 0.9, {
        color: "var(--series-2)", opacity: 0.13, radius: 4
      });
      C.text(C.x(0.5), C.y(0.58), "参数空间 [0,1]", {
        anchor: "middle", color: "var(--ink-2)", size: 12
      });
      C.hline(0, { color: "var(--line-strong)", dash: "none" });

      // 参数空间 [0,1] 的色带与边界
      var inSpace = (ri >= 0 && ri <= 1);

      // logistic RI
      C.vline(logitRI, { color: "var(--series-4)", dash: "3 3" });
      C.dots([[logitRI, 0]], { color: "var(--series-4)", r: 5 });
      C.text(C.x(logitRI), C.y(0) + 20, "logistic RI 0.500", {
        anchor: "middle", color: "var(--series-4)", size: 11
      });

      // 线性 RI
      var col = (ri < 0 || ri > 1) ? "var(--series-6)" : "var(--series-1)";
      C.vline(ri, { color: col, dash: "none" });
      C.dots([[ri, 0]], { color: col, r: 7 });
      C.text(C.x(ri), C.y(0) - 18, "线性 RI " + MDM.fmt(ri, 3), {
        anchor: "middle", color: col, size: 12, weight: 600
      });

      readout.innerHTML = "外推距离 $d=" + d + "$：线性 RI $= " + MDM.fmt(ri, 3) +
        "$，" + (inSpace ? "仍在 $[0,1]$ 内" : "<strong>已离开参数空间</strong>") +
        "；logistic RI $=0.500$；观测者均值 $=0.600$。" +
        " 线性模型对 $W=-d,-2d$ 的预测分别为 " + MDM.fmt(preds[10], 2) +
        " 与 " + MDM.fmt(preds[11], 2) + "。";
    }

    slider.addEventListener("input", draw);
    draw();
  }

  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 9.2 想说明三件事。第一，**样本有界性是一个真实约束**：二值结局的均值必须在 $[0,1]$ 内，线性 RI 在远离观测区域的外推下可以给出负数。第二，**有界性不等于正确性**：logistic RI 始终在带内，但在这个小例子里它因完全分离而退化为 0/1 预测，均值恰好是 0.5，不能据此说它无偏。第三，**校准/变换是构造性的**：TMLE 通过对 $Y^\dagger$ 用 logistic 链接并反变换来保证有界性；9.4.3 节的样本有界 IPW 通过校准 $\hat\pi$ 来同时保证有界性与 DR。

### 9.4.4 效率不逊于 IPW 的 DR 估计量

前面两类估计量解决了缺陷 (c)、(d)，在一定程度上缓解了 (a)，但都仍有缺陷 (b)：当 $\mathcal M_{sub}$ 误设、$\mathcal G_{sub}$ 正确时，标准 AIPW 的渐近方差可能大于 IPW。Tan (2006a) 提出了一个只比标准 IPWA 多一点点计算量的 DR 估计量，部分弥补 (b)。

考虑 IPWA 参数类
$$
\hat\beta(\hat\pi_{ML},\,\nu_1+\nu_2 m_{\hat\tau}),
$$
其中 $m_\tau(\mathbf W)=\Psi^{-1}\{\tau^T v(\mathbf W)\}$ 是 (9.16) 的参数化结果模型，$\hat\tau$ 是 $\tau_0$ 的任一相合估计，$\nu=(\nu_1,\nu_2)^T$ 是固定常数。对均值估计，Tan (2006a) 的估计量取 $\hat\nu=(\hat\nu_1,\hat\nu_2)^T$ 为渐近方差最小点 $\nu_{opt}$ 的相合估计。具体地，把 (9.24) 看成
$$
R\pi_0(\mathbf W)^{-1}Y
\quad\text{对}\quad
\{R\pi_0(\mathbf W)^{-1}-1\}[1,\,m_\tau(\mathbf W),\,l(\mathbf W)]
$$
的回归，其中 $l(\mathbf W)=\{1-\pi_0(\mathbf W)\}^{-1}\partial\pi(\mathbf W;\alpha)/\partial\alpha^T$；残差方差就是 $V(\nu,\tau^\dagger,\rho_{\nu,\tau^\dagger})$。由最小二乘理论，最优系数是 $[\nu_{opt}^T,\rho^T]^T=C^{-1}B$，其中 $C,B$ 由 (9.26) 定义。用样本矩 $\hat C,\hat B$ 代替后，
$$
[\breve\nu^T,\breve\rho^T]^T=\hat C^{-1}\hat B.
$$

在 $\mathcal G_{sub}$ 下，所得估计量 $\hat\beta(\hat\pi_{ML},\breve\nu_1+\breve\nu_2 m_{\hat\tau})$ 的渐近效率不低于任何形如 $\hat\beta(\hat\pi_{ML},\nu_1+\nu_2 m_{\hat\tau})$ 的 IPWA 估计量，特别是不低于局部有效 IPWA（$\nu_1=0,\nu_2=1$）、IPW（$\nu_1=\nu_2=0$）与有界 IPW（$\nu_1=\beta,\nu_2=0$）。**但它本身不是 DR**：当 $\mathcal G_{sub}$ 误设时，即使 $\mathcal M_{sub}$ 正确，$\breve\nu$ 也可能不收敛到 $[0,1]^T$，估计量不再相合。

Tan (2006b) 修补了这一点：构造一个 $\hat\nu$，在 $\mathcal G_{sub}$ 下相合于 $\nu_{opt}$，在 $\mathcal M_{sub}$ 下收敛到 $[0,1]^T$。关键是对 $C$ 改用另一个估计量 $\hat C$，使其在 $\mathcal M_{sub}$ 下与 $\hat B$ 的第二行有相同的概率极限。所得 $\hat\beta(\hat\pi_{ML},\hat\nu_1+\hat\nu_2 m_{\hat\tau})$ 既 DR，又保留前述效率性质。

**教学补充**：Tan (2006a) 的估计量常被误读为「DR 且高效」。准确的说法是：2006a 在 $\mathcal G_{sub}$ 下高效，但不 DR；2006b 通过修改 $\nu$ 的估计恢复了 DR。效率与稳健性是两条轴，不能用一个「DR」标签概括。

### 9.4.5 在 IPWA 参数类中达到有效

9.4.4 节只对 $\nu$ 做最小化，$\tau$ 取一个数据决定的固定估计 $\hat\tau$。9.4.4 节（原书 9.4.4）进一步对 $(\nu,\tau)$ 同时最小化。关键观察是：在 $\mathcal G_{sub}$ 下，
$$
V(\nu,\tau,\rho_{\nu,\tau})=\operatorname{var}(Y)
+\mathcal E(\nu,\tau,\rho_{\nu,\tau}),
$$
其中 $\mathcal E$ 由 (9.27) 给出（Cao et al., 2009）。于是 $V$ 的最小点与 $\mathcal E$ 在 $(\nu,\tau)$ 上的最小点一致。用样本版本 $\hat{\mathcal E}$ 的最小点 $(\tilde\nu,\tilde\tau,\tilde\rho)$ 的前两部分构造估计量
$$
\hat\beta(\hat\pi_{ML},\,\tilde\nu_1+\tilde\nu_2 m_{\tilde\tau}).
$$
它在 $\mathcal G_{sub}$ 下的渐近效率不低于任何 $\hat\beta(\hat\pi_{ML},\nu_1+\nu_2 m_\tau)$（对任意常数 $\nu_1,\nu_2,\tau$），且是 DR 的。这个估计量最早由 Rubin and van der Laan (2008) 给出简化版本，Tan (2008) 在讨论中补上了 DR 性质，Cao, Tsiatis, and Davidian (2009) 独立导出完整版本。

但它仍可能受极端权重之累。Cao et al. (2009) 对缺失模型做了扩充，使 $\hat\pi_{ML}$ 满足 $E_N\{R/\hat\pi_{ML}(\mathbf W)\}=1$；这能缓解权重过大，但不能保证估计量落在参数空间内。Tsiatis, Davidian, and Cao (2011) 把方法推广到纵向退出；对向量 $\beta$，只能对事先给定的线性组合 $\sigma^T\beta$ 保证「不逊于任意 IPWA」的效率，而不能对整个向量同时保证。

### 9.4.6 Tan (2010a) 与 Rotnitzky et al. (2012)

两条几乎同时的路线，分别给出**样本有界 IPW** 与**RI** 形式的、既高效又 DR 的估计量。

**Tan (2010a)**：在 $\mathcal G_{sub}$ 为参数缺失模型 (9.15) 时，考虑扩展模型
$$
\pi_{Tan}(\mathbf W;\alpha,\lambda)
=\operatorname{expit}\!\left[
[1,\mathbf W^T]\alpha
+\lambda_0\{\hat m(\mathbf W)-\hat\beta_{RI}\}
+\lambda_1\{\hat m(\mathbf W)-\hat\beta_{RI}\}^2
\right],
$$
（原书 (9.27) 附近；具体参数化见原文）。当缺失模型正确时，该模型在 $\lambda=0$ 处正确。第一阶段固定 $\lambda=0$ 估 $\alpha$，再估 $\lambda$；第二阶段对 $(\lambda_0,\lambda_1)$ 重新估计，使目标函数 (9.28) 最大。该目标函数严格凹、有唯一全局极大值，可用 `trust` 等全局收敛算法。最终得到的 $\hat\beta_{B,IPW}(\hat\pi_{Tan})$ 是样本有界的，在 $\mathcal G_{sub}$ 下效率不低于任意 $\hat\beta(\hat\pi_{ML},\nu_1+\nu_2 m_\tau)$，且在并集模型下 DR。

**Rotnitzky et al. (2012)**：给出 RI 形式的对应物。记 $\hat\tau_{WLS}$ 为应答者中以 $1/\hat\pi_{ML}$ 为权重对 (9.16) 的 WLS 估计，$\tilde\tau$ 为 9.4.4 节中固定 $\nu_1=0,\nu_2=1$ 的估计。Rotnitzky et al. 提出
$$
\hat\beta_{RI}(m_{\tilde\tau_{WLS}}),
$$
其中 $\tilde\tau_{WLS}$ 是以 $1/\hat\pi_{ext,ML}$ 为权重对 (9.16) 的 WLS 估计，而 $\hat\pi_{ext,ML}$ 来自扩展缺失模型 (9.29)，其协变量为 (9.30) 中的 $\kappa_1,\kappa_2$ 项。该估计量在并集模型下 DR；在 $\mathcal G_{sub}$ 下，其渐近方差是 (9.30) 对 $\kappa_1,\kappa_2,\rho$ 的最小值，因此不小于任意 $\hat\beta(\hat\pi_{ML},m_\tau)$ 的效率，也不小于 $\hat\beta_{B,IPW}(\hat\pi_{ML})$ 的效率。

**小结表**（教学整理，不是原书表格）：

| 估计量 | 形式 | 样本有界 | 效率改进 | DR |
|---|---|---|---|---|
| 标准 AIPW (9.9) | IPWA | 否 | 在 $\mathcal G_{sub}\cap\mathcal M_{sub}$ 局部有效 | 是 |
| Scharfstein et al. (1999) | DR RI（扩展 GLM） | 否 | 否 | 是 |
| Kang & Schafer (2007) | DR RI（WLS） | 否 | 否 | 是 |
| TMLE | DR RI（单参数波动） | 是（经变换） | 否 | 是 |
| 校准 B-IPW (9.22)–(9.23) | 样本有界 IPW | 是 | 否 | 是 |
| Tan (2006a) | IPWA，$\nu$ 最小化 | 否 | 在 $\mathcal G_{sub}$ 下不逊于 IPWA 类 | 否 |
| Tan (2006b) | IPWA，修改 $\nu$ | 否 | 同上 | 是 |
| Cao et al. (2009) | IPWA，$(\nu,\tau)$ 最小化 | 否 | 在 $\mathcal G_{sub}$ 下不逊于 IPWA 类 | 是 |
| Tan (2010a) | 样本有界 IPW | 是 | 在 $\mathcal G_{sub}$ 下不逊于 IPWA 类 | 是 |
| Rotnitzky et al. (2012) | DR RI | 是 | 在 $\mathcal G_{sub}$ 下不逊于 IPWA 与 B-IPW | 是 |

这张表只概括渐近性质；有限样本表现仍取决于权重、外推与模型选择，不能从「DR = 是」推出「可以放心使用」。

---

## 9.5 伴有退出的纵向研究中的双重稳健估计

### 9.5.1 数据、MAR 与离散风险

纵向研究中，每个单元的计划数据为
$$
\mathbf Z=(\mathbf W,\mathbf Z_1,\ldots,\mathbf Z_n),
$$
其中 $\mathbf W$ 在基线测量，$\mathbf Z_j$ 在时点 $j$ 测量。$R_j=1$ 表示个体在时点 $j$ 仍留在研究中；若 $R_j=0$，则 $\mathbf Z_j,\ldots,\mathbf Z_n$ 缺失。记历史 $\overline{\mathbf Z}_{j-1}=(\mathbf W,\mathbf Z_1,\ldots,\mathbf Z_{j-1})$。

MAR 的纵向版本是：在给定历史且仍在研究中的条件下，时点 $j$ 的退出与未来数据独立：
$$
R_j\perp\!\!\!\perp(\mathbf Z_j,\ldots,\mathbf Z_n)
\mid R_{j-1}=1,\ \overline{\mathbf Z}_{j-1}.
$$
离散风险（discrete hazard）为
$$
\lambda_{0,j}(\overline{\mathbf Z}_{j-1})
=\Pr(R_j=1\mid R_{j-1}=1,\overline{\mathbf Z}_{j-1}),
$$
乘积权重为
$$
\pi_j(\overline{\mathbf Z}_{j-1})
=\lambda_1(\mathbf Z_0)\lambda_2(\overline{\mathbf Z}_1)\cdots
\lambda_j(\overline{\mathbf Z}_{j-1}),
$$
并约定 $R_0=1$、$\pi_0=1$。

### 9.5.2 IPW、递归 RI 与递归 DR

IPW 有界估计量由
$$
E_N\!\left[
\frac{R_n}{\hat\pi_n(\overline{\mathbf Z}_{n-1})}
d(\mathbf Z;\beta)
\right]=0
$$
定义（原书 (9.33) 附近），其中 $d(\mathbf Z;\beta)$ 是完整数据估计函数；对 (9.31) 的对数线性模型，$d(\mathbf Z;\beta)=[1,\mathbf X^T]^T\{Y-\exp([1,\mathbf X^T]\beta)\}$。IPWA 估计量则解
$$
E_N\!\left[
\sum_{j=1}^{n}
\left\{
\frac{R_j}{\hat\pi_j(\overline{\mathbf Z}_{j-1})}
-\frac{R_{j-1}}{\hat\pi_{j-1}(\overline{\mathbf Z}_{j-2})}
\right\}
d^{j-1}(\overline{\mathbf Z}_{j-1};\beta)
\right]=0,
$$
其中 $d^{j-1}$ 是把 $Y$ 换成 $m_j(\overline{\mathbf Z}_{j-1})$ 的同一函数。这个「差分」形式把每个时点的观测者贡献拼接起来，是纵向 IPWA 的标准写法。

**递归 RI**：与横断面不同，不能只用最后一个时点的观测者拟合 $E(Y\mid\mathbf W,R_n=1)$，因为 MAR 不意味着 $E(Y)=E\{E(Y\mid\mathbf W,R_n=1)\}$。正确做法是从 $j=n$ 开始反向递归：

1. $j=n$：在 $R_n=1$ 的个体中，用默认完整数据估计量拟合 $E(Y\mid\overline{\mathbf Z}_{n-1})$，记为 $\hat m_n(\overline{\mathbf Z}_{n-1})$。
2. $j=n-1,\ldots,1$：在 $R_j=1$ 的个体中，把前一步的估计 $\hat m_{j+1}(\overline{\mathbf Z}_j)$ 当作「结局」，对 $\overline{\mathbf Z}_{j-1}$ 拟合 $\hat m_j(\overline{\mathbf Z}_{j-1})$。
3. 最终 RI 估计量：$E_N\{\hat m_1(\mathbf W)\}$（或对回归参数，把 $\hat m_1$ 当作填补值代入完整数据估计量）。

在 MAR 下，每一步都有
$$
E\{Y\mid\overline{\mathbf Z}_{j-1},R_j=1\}
=E\{E(Y\mid\overline{\mathbf Z}_j)\mid\overline{\mathbf Z}_{j-1},R_j=1\},
$$
所以递归在正确模型下相合。

**递归 DR RI**：要求每一步的 $\hat m_j$ 满足
$$
E_N\!\left[
\left\{
\frac{R_j}{\hat\pi_j(\overline{\mathbf Z}_{j-1})}-1
\right\}
\left\{
\hat m_{j+1}(\overline{\mathbf Z}_j)
-\hat m_j(\overline{\mathbf Z}_{j-1})
\right\}
\right]=0,
$$
见 (9.36)。当 $n=1$ 时，它退化为横断面的 (9.14)。Bang and Robins (2005)、Stitelman, De Gruttola, and van der Laan (2012)、Rotnitzky et al. (2012) 给出了实现这一条件的方案。递归 DR 的直观是：在每一步，用 IPW 修正「上一层的伪结局」与「当前回归填补」之间的差异；只要每一层的风险模型或结果模型有一个正确，最终估计就相合。

**教学补充（为什么不能直接用最终时点的 AIPW）**：最终时点的 AIPW 需要 $\hat m_n(\overline{\mathbf Z}_{n-1})$ 对所有个体取值，包括在时点 $n$ 之前已经退出、因而 $\overline{\mathbf Z}_{n-1}$ 部分缺失的个体。递归的作用正是用早期时点的模型把信息「倒推」回去，避免对缺失历史做不可行的外推。本章 R 复算第 4 节用 4 个时点的教学构造演示了这一点。

### 交互演示：图 9.3　纵向退出的反向递归

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 9.3　纵向退出的反向递归</p>
    <p class="viz-sub">教学构造的示意图，非原书图。拖动步骤，观察递归 RI 从最后一个时点 $n$ 向前拟合 $m_n,m_{n-1},\ldots,m_1$；每一步只使用当时仍在研究中的个体。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="step93">当前步骤：<output id="step93-out">1 / 4</output></label>
        <input type="range" id="step93" min="0" max="3" step="1" value="0">
      </div>
    </div>
    <div id="fig93"></div>
    <div class="viz-readout" id="readout93"></div>
  </div>
</div>
<script>
(function () {
  var STEPS = [
    {
      title: "拟合 m3",
      text: "在 R3=1 的个体中，用 Y=X3 对 (W,X1,X2) 回归，得到 m3。",
      active: 0
    },
    {
      title: "拟合 m2",
      text: "在 R2=1 的个体中，用 m3hat 对 (W,X1) 回归，得到 m2；对 R3=0 的个体，m3hat 就是填补值。",
      active: 1
    },
    {
      title: "拟合 m1",
      text: "在 R1=1 的个体中，用 m2hat 对 W 回归，得到 m1；对 R2=0 的个体，m2hat 就是填补值。",
      active: 2
    },
    {
      title: "汇总",
      text: "对所有个体（包括 R1=0 者）取 m1hat 的均值，得到总体均值的递归 RI 估计。",
      active: 3
    }
  ];

  function init() {
    var host = document.getElementById("fig93");
    var slider = document.getElementById("step93");
    var out = document.getElementById("step93-out");
    var readout = document.getElementById("readout93");
    if (!host || !slider || !window.MDM) return;

    function box(C, x, y, w, h, label, active, color) {
      C.rect(x, y, w, h, {
        color: active ? color : "var(--surface-2)",
        opacity: active ? 0.95 : 1,
        stroke: active ? color : "var(--line)",
        strokeWidth: 1.2,
        radius: 6
      });
      C.text(C.x(x + w / 2), C.y(y + h / 2), label, {
        anchor: "middle", color: active ? "#fff" : "var(--ink)",
        size: 13, weight: active ? 600 : 400
      });
    }

    function draw() {
      var step = +slider.value;
      out.textContent = (step + 1) + " / 4";
      var C = new MDM.Chart(host, {
        height: 330,
        margin: { top: 18, right: 22, bottom: 18, left: 22 },
        xDomain: [0, 10],
        yDomain: [0, 6],
        xTickValues: [],
        yTickValues: [],
        xFormat: function () { return ""; },
        yFormat: function () { return ""; }
      });
      C.setScales([0, 10], [0, 6]).axes();

      // 时点列
      var xs = [1.45, 4.25, 7.05, 9.2];
      var labels = ["时点 1", "时点 2", "时点 3", "汇总"];
      for (var j = 0; j < xs.length; j++) {
        C.text(C.x(xs[j]), C.y(5.55), labels[j], {
          anchor: "middle", color: "var(--ink-2)", size: 12, weight: 600
        });
      }

      // 观测数据
      box(C, 0.2, 4.55, 2.5, 0.65, "W, X1（若 R1=1）", false, "var(--series-1)");
      box(C, 3.0, 4.55, 2.5, 0.65, "X2（若 R2=1）", false, "var(--series-1)");
      box(C, 5.8, 4.55, 2.5, 0.65, "Y=X3（若 R3=1）", false, "var(--series-1)");
      box(C, 8.6, 4.55, 1.2, 0.65, "均值", false, "var(--series-1)");

      // 递归回归盒
      box(C, 7.1, 2.95, 2.5, 0.75, "m3: Y ~ W + X1 + X2", step === 0, "var(--series-3)");
      box(C, 4.0, 2.95, 2.3, 0.75, "m2: m3hat ~ W + X1", step === 1, "var(--series-3)");
      box(C, 0.9, 2.95, 2.3, 0.75, "m1: m2hat ~ W", step === 2, "var(--series-3)");

      // 箭头：向左表示递归
      function arrow(x1, x2, y, label) {
        C.line([[x1, y], [x2, y]], { color: "var(--line-strong)", width: 1.4 });
        C.line([[x2 + 0.12, y + 0.09], [x2, y]], { color: "var(--line-strong)", width: 1.4 });
        C.line([[x2 + 0.12, y - 0.09], [x2, y]], { color: "var(--line-strong)", width: 1.4 });
        C.text(C.x((x1 + x2) / 2), C.y(y) - 10, label, {
          anchor: "middle", color: "var(--ink-3)", size: 10
        });
      }
      arrow(7.0, 6.35, 3.92, "代入");
      arrow(3.95, 3.25, 3.92, "代入");

      // 当前步骤说明
      var s = STEPS[step];
      C.text(C.x(5), C.y(1.55), s.title, {
        anchor: "middle", color: "var(--ink)", size: 14, weight: 600
      });
      C.text(C.x(5), C.y(0.95), s.text, {
        anchor: "middle", color: "var(--ink-2)", size: 11
      });

      readout.innerHTML = "<strong>" + s.title + "</strong>：" + s.text +
        (step === 3
          ? " 注意 $m_1$ 是对所有个体（包括 $R_1=0$ 者）取值的，因为 $\\mathbf W$ 在基线总是观测到的。"
          : " 每一步只使用 $R_j=1$ 的个体；这正是 MAR 下递归可识别的原因。");
    }

    slider.addEventListener("input", draw);
    draw();
  }

  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 9.3 的关键是「倒着走」：先在最完整的时点 $n$ 拟合，再把预测值当作上一层结局，逐层向前。每一步的样本都更小（因为退出），但每一步的条件均值在 MAR 下都是可识别的。DR 版本在每一步额外加一个 IPW 修正项，使得风险模型或结果模型有一个正确即可。

---

## 9.6 讨论：模型选择与开放问题

### 9.6.1 双重稳健的收益与代价

原书对 DR 的总结可以概括为三句话：

1. **它削弱了对单一建模策略的依赖**：不必承诺「结果模型一定对」或「缺失模型一定对」，只要两者之一对。
2. **它兼有两类方法的优点**：由于依赖缺失模型，它不像 RI 那样直接外推结局；由于依赖结果模型，它通常比 IPW 更有效。
3. **它没有消除假定**：仍然需要 MAR、正性（$\pi_0$ 远离 0）、以及至少一个工作模型的正确性；模型选择、外推与有限样本问题仍然存在。

### 9.6.2 其他数据结构

DR 已被推广到多种缺失数据配置：

- **结局缺失的横断面研究**：本章的主题；可推广到指数倾斜模型 (9.37)，其中 $\gamma=0$ 对应 MAR，$\gamma\neq0$ 表示对 MAR 的偏离。
- **纵向退出**：9.5 节的离散风险与递归 DR；Bang and Robins (2005)、Tsiatis et al. (2011)、Rotnitzky et al. (2012)。
- **非单调缺失**：困难在于 MAR 难以解释，且很难为缺失概率设定一个不额外施加条件独立限制的模型（Robins and Gill, 1997）；目前只有部分进展（Chen and Zhou, 2011; Tchetgen Tchetgen and Rotnitzky, 2011）。
- **协变量缺失**：比结局缺失更复杂；DR 方法仍不成熟。
- **因果推断**：时不变/时变治疗的平均效应、分位数处理效应、最优治疗规则、中介分析中的自然直接/间接效应、工具变量因果参数等；见 9.6.1 的文献列表。

### 9.6.3 模型选择：DR 的「阿喀琉斯之踵」

本章大部分讨论假定 $\mathcal M_{sub}$ 与 $\mathcal G_{sub}$ 是事先给定的。实践中，模型通常由数据选择：前向/后向逐步回归是默认策略。模型选择会从三个方面破坏 DR 的性质：

1. **选择过程影响估计量的分布**：即使每个候选模型都是参数模型，选中的模型是随机的，估计量的渐近分布不再是固定模型的分布；常规标准误与 bootstrap 可能失效。
2. **把「只预测缺失、不预测结局」的变量选入缺失模型**：这会增大权重的变异，降低精度，并在有限样本中增大偏倚（Brookhart and van der Laan, 2006）。这类变量是「工具变量」式的：它们预测 $R$，但与 $Y$ 无关；在 IPW 中它们只增加方差，不减少偏倚。
3. **把「只预测结局、不预测缺失」的变量选入结果模型**：通常有益于效率，但如果模型选择过程以 DR 估计量的方差为目标，标准逐步回归并不是最优的。

已有的应对方案：

- **Brookhart and van der Laan (2006)**：从大的结果模型与缺失模型出发，用交叉验证估计候选 DR 估计量的 MSE，选 MSE 最小的工作模型。
- **Vansteelandt, Bekaert, and Claeskens (2012)**：用渐近近似构造 MSE，并画出不同候选模型下目标参数的估计与置信区间，帮助判断协变量校正对偏倚与精度的权衡。
- **C-TMLE（collaborative TMLE）**：把 TMLE 与缺失模型的选取结合，构造复杂度递增的嵌套工作模型序列，用惩罚对数似然选择；惩罚项可以是 V 折交叉验证的 DR 估计量的 MSE。这样，那些使权重过度变异的缺失模型不太可能被选中。

这些方案的共同弱点是：MSE 的计算依赖一个大模型下的初始估计，而初始估计可能很差；此外，选择后的推断仍缺乏统一理论，非参数 bootstrap 对非正则估计量没有理论保证。

### 9.6.4 开放问题

原书列出的开放问题包括：

- 当 $\mathcal M_{sub}$ 正确而 $\mathcal G_{sub}$ 错误时，9.4.4–9.4.6 的高效 DR 估计量的渐近方差能否有一个可量化的下界？
- 能否构造一个估计量，在 $\mathcal G_{sub}$ 正确时保留 9.4.4 的效率优势，同时在 $\mathcal M_{sub}$ 正确时接近该下界？
- 非单调缺失、协变量缺失、复杂纵向结构下的 DR 构造；
- 模型选择后的有效推断；
- 正性假定接近违反时的稳健方法。

---

## 案例：横断面与纵向的教学构造

本章的「案例」不是原书数据，而是两个教学构造，用来把 9.4–9.5 的估计量放在同一张桌子上比较。

**案例 A（横断面，9.4 节）**：$W_1,W_2\sim N(0,1)$，
$$
Y=2.5+2W_1+3(W_1^2-1)+0.8W_2+\varepsilon,\qquad \varepsilon\sim N(0,1),
$$
所以 $E(Y)=2.5$。缺失机制为
$$
\operatorname{logit}\Pr(R=1\mid\mathbf W)=a+2(W_1^2-1)+0.5W_2,
$$
校准到约 55% 观测。分析者有两个工作模型：

- 正确的结果模型：$Y\sim W_1+(W_1^2-1)+W_2$；
- 错误的结果模型：$Y\sim W_1+W_2$（漏掉二次项）；
- 正确的缺失模型：$R\sim W_1+(W_1^2-1)+W_2$；
- 错误的缺失模型：$R\sim W_1+W_2$。

四种组合下比较 IPW、Hájek IPW、RI、未归一化 AIPW 与归一化 AIPW。这个设计的关键是：二次项同时驱动结局与缺失，所以漏掉它会让两个工作模型都明显误设；但只保留一个正确模型时，DR 应当恢复相合性。

**案例 B（纵向，9.5 节）**：4 个时点，$W\sim N(0,1)$，
$$
X_1=0.5W+\varepsilon_1,\quad
X_2=0.5W+0.5X_1+\varepsilon_2,\quad
X_3=0.5W+0.5X_2+\varepsilon_3,
$$
$Y=X_3$，所以 $E(Y)=0$。离散风险为
$$
\operatorname{logit}\lambda_1=a_1+0.6W,\quad
\operatorname{logit}\lambda_2=a_2+0.7X_1-0.4W,\quad
\operatorname{logit}\lambda_3=a_3+0.7X_2-0.3W,
$$
每个时点的保留率校准到约 85%，最终约 61% 的个体仍被观测。比较 CC、IPW、递归 RI 与递归 DR，在「风险模型正确/错误」与「结果回归正确/错误」的组合下看双重稳健性。

---

## R 复算

以下脚本为 `code/chapter-09.R`，已在 R 4.6.0 下实际运行；输出为本次运行的原样粘贴。脚本只使用 base R。

```r
# 第 9 章 R 复算：双重稳健方法
# 教学实现，不是原书代码。所有模拟与数值均为教学构造，非原书数据。
# 本章使用 base R；不依赖 JM / joineRML / Stata / SAS。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(2026)

cat("== 1. 四种模型组合下的 DR、RI 与 IPW ==\n")
# 数据生成（教学构造）：
#   W1, W2 ~ N(0,1)
#   Y = 2.5 + 2 W1 + 3 (W1^2 - 1) + 0.8 W2 + N(0,1)，真实 E[Y] = 2.5
#   logit P(R=1|W) = a + 2 (W1^2 - 1) + 0.5 W2，校准到约 55% 观测
# 分析者的两个工作模型：
#   “正确”模型含 W1^2 - 1； “错误”模型只含 W1, W2（漏掉二次项）
sim4 <- function(N = 4000) {
  W1 <- rnorm(N); W2 <- rnorm(N); W1c <- W1^2 - 1
  Y <- 2.5 + 2 * W1 + 3 * W1c + 0.8 * W2 + rnorm(N)
  a <- uniroot(function(a) mean(plogis(a + 2 * W1c + 0.5 * W2)) - 0.55,
               c(-12, 12))$root
  R <- rbinom(N, 1, plogis(a + 2 * W1c + 0.5 * W2))
  d <- data.frame(Y = Y, R = R, W1 = W1, W2 = W2, W1c = W1c)
  # 强缺失机制下个别拟合概率在数值上接近 0/1，glm 会警告；这里抑制警告，
  # 因为估计量仍可计算，且警告不影响下面的比较。
  p_c <- fitted(suppressWarnings(glm(R ~ W1 + W1c + W2,
                                      family = binomial, data = d)))
  p_w <- fitted(suppressWarnings(glm(R ~ W1 + W2,
                                      family = binomial, data = d)))
  m_c <- predict(lm(Y ~ W1 + W1c + W2, data = d, subset = R == 1), newdata = d)
  m_w <- predict(lm(Y ~ W1 + W2, data = d, subset = R == 1), newdata = d)
  est <- function(p, m) {
    num <- sum(R * Y / p + (R - p) * m / p)
    c(ipw = mean(R * Y / p),
      ipwH = sum(R * Y / p) / sum(R / p),
      ri = mean(m),
      dr = mean(R * Y / p - (R - p) * m / p),
      drH = num / sum(R / p))
  }
  rbind(both_correct = est(p_c, m_c),
        m_ok_g_bad   = est(p_w, m_c),
        g_ok_m_bad   = est(p_c, m_w),
        both_bad     = est(p_w, m_w))
}
B1 <- 300
res4 <- array(NA, dim = c(4, 5, B1),
              dimnames = list(c("both_correct", "m_ok_g_bad", "g_ok_m_bad", "both_bad"),
                              c("ipw", "ipwH", "ri", "dr", "drH"), NULL))
for (b in 1:B1) res4[, , b] <- sim4()
cat("目标 E[Y] = 2.5；300 次重复，N = 4000\n")
cat("估计量均值：\n"); print(round(apply(res4, c(1, 2), mean), 3))
cat("均方误差 MSE：\n"); print(round(apply(res4, c(1, 2), function(x) mean((x - 2.5)^2)), 3))
cat("说明：ipw 为未归一化 IPW；ipwH 为 Hájek 比值形式；ri 为 OLS 回归填补；\n")
cat("      dr 为未归一化 AIPW；drH 为分子分母都除以 N 的归一化 AIPW。\n")

cat("\n== 2. Kang-Schafer 风格的 DR RI 有限样本表现 ==\n")
# 四个协变量经非线性变换后才被分析者看到；两个工作模型都线性于 Z，因而都误设。
# 真实的 p 依赖于标准化 Z 的非线性组合，但分析者只能拟合 Z 的线性 logistic 模型。
simKS <- function(N = 2000) {
  X <- matrix(rnorm(N * 4), N, 4)
  Y <- 210 + 27.4 * X[, 1] + 13.7 * X[, 2] + 13.7 * X[, 3] +
    13.7 * X[, 4] + rnorm(N)
  Z1 <- exp(X[, 1] / 2)
  Z2 <- X[, 2] / (1 + exp(X[, 1])) + 10
  Z3 <- (X[, 1] * X[, 3] / 25 + 0.6)^3
  Z4 <- (X[, 2] + X[, 4] + 20)^2
  Zs <- scale(cbind(Z1, Z2, Z3, Z4))
  a <- uniroot(function(a) mean(plogis(a + 1.2 * Zs[, 1] - 0.8 * Zs[, 2] +
                                        0.6 * Zs[, 3] - 0.4 * Zs[, 4])) - 0.55,
               c(-8, 8))$root
  ptrue <- plogis(a + 1.2 * Zs[, 1] - 0.8 * Zs[, 2] +
                    0.6 * Zs[, 3] - 0.4 * Zs[, 4])
  R <- rbinom(N, 1, ptrue)
  d <- data.frame(Y = Y, R = R, Z1 = Z1, Z2 = Z2, Z3 = Z3, Z4 = Z4)
  phat <- fitted(suppressWarnings(glm(R ~ Z1 + Z2 + Z3 + Z4,
                                      family = binomial, data = d)))
  m_ols <- predict(lm(Y ~ Z1 + Z2 + Z3 + Z4, data = d, subset = R == 1),
                   newdata = d)
  ext <- data.frame(Y = Y[R == 1], Z1 = Z1[R == 1], Z2 = Z2[R == 1],
                    Z3 = Z3[R == 1], Z4 = Z4[R == 1], invp = 1 / phat[R == 1])
  m_ext <- predict(lm(Y ~ Z1 + Z2 + Z3 + Z4 + invp, data = ext),
                   newdata = data.frame(Z1 = Z1, Z2 = Z2, Z3 = Z3,
                                        Z4 = Z4, invp = 1 / phat))
  c(cc = mean(Y[R == 1]),
    ipw = mean(R * Y / phat),
    ipwH = sum(R * Y / phat) / sum(R / phat),
    ri = mean(m_ols),
    dr = mean(R * Y / phat - (R - phat) * m_ols / phat),
    drri = mean(m_ext))
}
B2 <- 300
resKS <- replicate(B2, simKS())
cat("目标 E[Y] = 210；300 次重复，N = 2000\n")
cat("估计量均值：\n"); print(round(rowMeans(resKS), 2))
cat("均方误差 MSE：\n")
print(round(apply(resKS, 1, function(x) mean((x - 210)^2)), 2))
cat("单次重复的最大绝对误差：\n")
print(round(apply(resKS, 1, function(x) max(abs(x - 210))), 1))
cat("说明：drri 使用带 1/pihat 协变量的扩展线性模型（Kang-Schafer 的第二个 DR RI 估计量）。\n")
cat("      两个工作模型都误设时，DR RI 的 MSE 可能大于普通 RI。\n")

cat("\n== 3. 样本有界性与参数空间 ==\n")
# 3a. 构造的小例子：无应答者的 W 远离应答者，线性外推给出负数。
W <- c(0:9, -100, -200)
Y <- c(0, 0, 0, 0, 1, 1, 1, 1, 1, 1, NA, NA)
R <- c(rep(1, 10), 0, 0)
mfit <- lm(Y ~ W, data = data.frame(Y, W), subset = R == 1)
m_lin_small <- predict(mfit, newdata = data.frame(W))
cat(sprintf("小例子：RI = %.4f（Y 的观测范围是 [0, 1]）\n", mean(m_lin_small)))
cat("线性模型的预测值：\n"); print(round(m_lin_small, 3))
cat("说明：RI 的均值 = -3.15，落在参数空间 [0,1] 之外；问题来自对 W=-100,-200 的外推。\n")

# 3b. 二值结局的模拟：线性结果模型会给出 <0 或 >1 的预测；
#     logistic 波动（TMLE）与校准的样本有界 IPW 都落在 [0,1] 内。
N3 <- 3000
W3 <- rnorm(N3)
ptrue_y <- plogis(-0.5 + 3 * W3)
Y3 <- rbinom(N3, 1, ptrue_y)
truth3 <- mean(ptrue_y)
a3 <- uniroot(function(a) mean(plogis(a + 1.5 * W3)) - 0.5, c(-15, 15))$root
R3 <- rbinom(N3, 1, plogis(a3 + 1.5 * W3))
phat3 <- fitted(glm(R3 ~ W3, family = binomial))
m3fit <- lm(Y3 ~ W3, data = data.frame(Y3, W3), subset = R3 == 1)
m3lin <- predict(m3fit, newdata = data.frame(W3))
cc3 <- mean(Y3[R3 == 1])
ipwH3 <- sum(R3 * Y3 / phat3) / sum(R3 / phat3)
ri3 <- mean(m3lin)
aipw3 <- mean(R3 * Y3 / phat3 - (R3 - phat3) * m3lin / phat3)

# logistic 波动：以线性预测的截断值为 offset，用权重 R/pihat 拟合单参数模型
m_init3 <- pmin(pmax(m3lin, 0.001), 0.999)
H3 <- 1 / phat3
fit_tmle <- suppressWarnings(glm(Y3 ~ H3 - 1, family = binomial,
                offset = qlogis(m_init3), weights = R3 / phat3))
eps3 <- coef(fit_tmle)
m_star3 <- plogis(qlogis(m_init3) + eps3 * H3)
tmle3 <- mean(m_star3)

# 校准的样本有界 IPW：式 (9.22)-(9.23)
beta_ri3 <- mean(m_init3)
D3 <- m_init3 - beta_ri3
fcal <- function(phi) sum(D3 * (R3 / plogis(qlogis(phat3) + phi * D3) - 1))
phi3 <- uniroot(fcal, c(-50, 50))$root
pi_ext3 <- plogis(qlogis(phat3) + phi3 * D3)
bcal3 <- sum(R3 * Y3 / pi_ext3) / sum(R3 / pi_ext3)

cat(sprintf("\n二值结局模拟：真实 E[Y] = %.4f\n", truth3))
cat(sprintf("CC        %.4f（偏差 %+.4f）\n", cc3, cc3 - truth3))
cat(sprintf("IPW-H     %.4f（偏差 %+.4f）\n", ipwH3, ipwH3 - truth3))
cat(sprintf("RI-lin    %.4f（偏差 %+.4f；预测范围 [%.3f, %.3f]）\n",
            ri3, ri3 - truth3, min(m3lin), max(m3lin)))
cat(sprintf("AIPW-lin  %.4f（偏差 %+.4f）\n", aipw3, aipw3 - truth3))
cat(sprintf("TMLE      %.4f（偏差 %+.4f；m* 范围 [%.4f, %.4f]）\n",
            tmle3, tmle3 - truth3, min(m_star3), max(m_star3)))
cat(sprintf("校准 IPW  %.4f（偏差 %+.4f；phi = %.4f；pi_ext 范围 [%.2e, %.4f]）\n",
            bcal3, bcal3 - truth3, phi3, min(pi_ext3), max(pi_ext3)))
cat(sprintf("校准方程 (9.23) 在根处的值：%.2e\n", fcal(phi3)))

cat("\n== 4. 纵向退出：IPW、递归 RI 与递归 DR ==\n")
# 教学构造：4 个时点 W, X1, X2, X3；Y = X3；离散风险依赖已观测历史。
# 目标 E[Y] = 0。退出机制为 MAR（给定历史，退出与未来无关）。
set.seed(2027)
N4 <- 50000
W4 <- rnorm(N4)
X1 <- 0.5 * W4 + rnorm(N4)
X2 <- 0.5 * W4 + 0.5 * X1 + rnorm(N4)
X3 <- 0.5 * W4 + 0.5 * X2 + rnorm(N4)
Y4 <- X3
a1 <- uniroot(function(a) mean(plogis(a + 0.6 * W4)) - 0.85, c(-8, 8))$root
lam1 <- plogis(a1 + 0.6 * W4); R1 <- rbinom(N4, 1, lam1)
a2 <- uniroot(function(a) mean(plogis(a + 0.7 * X1 - 0.4 * W4)[R1 == 1]) - 0.85,
              c(-8, 8))$root
lam2 <- plogis(a2 + 0.7 * X1 - 0.4 * W4); R2 <- R1 * rbinom(N4, 1, lam2)
a3 <- uniroot(function(a) mean(plogis(a + 0.7 * X2 - 0.3 * W4)[R2 == 1]) - 0.85,
              c(-8, 8))$root
lam3 <- plogis(a3 + 0.7 * X2 - 0.3 * W4); R3l <- R2 * rbinom(N4, 1, lam3)
cat(sprintf("观测比例：时点1 %.3f；时点2 %.3f；时点3 %.3f\n",
            mean(R1), mean(R2), mean(R3l)))

# 正确/错误的离散风险模型
fit_haz <- function(correct = TRUE) {
  if (correct) {
    l1 <- fitted(glm(R1 ~ W4, family = binomial))
    l2 <- rep(NA, N4); l2[R1 == 1] <- fitted(glm(R2 ~ W4 + X1, family = binomial,
                                                 subset = R1 == 1))
    l3 <- rep(NA, N4); l3[R2 == 1] <- fitted(glm(R3l ~ W4 + X1 + X2,
                                                 family = binomial, subset = R2 == 1))
  } else {
    l1 <- fitted(glm(R1 ~ 1, family = binomial))
    l2 <- rep(NA, N4); l2[R1 == 1] <- fitted(glm(R2 ~ X1, family = binomial,
                                                 subset = R1 == 1))
    l3 <- rep(NA, N4); l3[R2 == 1] <- fitted(glm(R3l ~ X1 + X2,
                                                 family = binomial, subset = R2 == 1))
  }
  l2[is.na(l2)] <- 1; l3[is.na(l3)] <- 1
  list(l1 = l1, l2 = l2, l3 = l3)
}

# 递归 RI 与递归 DR；outcome_correct=FALSE 时，各步回归都漏掉 W4
long_est <- function(h, outcome_correct = TRUE) {
  l1 <- h$l1; l2 <- h$l2; l3 <- h$l3
  pi2 <- l1 * l2; pi3 <- l1 * l2 * l3
  cc <- mean(Y4[R3l == 1])
  ipwH <- sum(R3l * Y4 / pi3) / sum(R3l / pi3)

  if (outcome_correct) {
    m3 <- predict(lm(X3 ~ W4 + X1 + X2, data = data.frame(X3, X1, X2, W4),
                     subset = R3l == 1), newdata = data.frame(W4, X1, X2))
    m2 <- predict(lm(m3 ~ W4 + X1, data = data.frame(m3, W4, X1),
                     subset = R2 == 1), newdata = data.frame(W4, X1))
    m1 <- predict(lm(m2 ~ W4, data = data.frame(m2, W4),
                     subset = R1 == 1), newdata = data.frame(W4))
    d3 <- data.frame(X3, X1, X2, W4, w = 1 / pi3)
    m3h <- predict(lm(X3 ~ W4 + X1 + X2, data = d3, subset = R3l == 1,
                      weights = w), newdata = data.frame(W4, X1, X2))
    Y2 <- ifelse(R3l == 1, Y4 / l3 + (1 - 1 / l3) * m3h, m3h)
    d2 <- data.frame(Y2, W4, X1, w = 1 / pi2)
    m2h <- predict(lm(Y2 ~ W4 + X1, data = d2, subset = R2 == 1,
                      weights = w), newdata = data.frame(W4, X1))
    Y1 <- ifelse(R2 == 1, Y2 / l2 + (1 - 1 / l2) * m2h, m2h)
    d1 <- data.frame(Y1, W4, w = 1 / l1)
    m1h <- predict(lm(Y1 ~ W4, data = d1, subset = R1 == 1,
                      weights = w), newdata = data.frame(W4))
  } else {
    m3 <- predict(lm(X3 ~ X1 + X2, data = data.frame(X3, X1, X2),
                     subset = R3l == 1), newdata = data.frame(X1, X2))
    m2 <- predict(lm(m3 ~ X1, data = data.frame(m3, X1),
                     subset = R2 == 1), newdata = data.frame(X1))
    m1 <- predict(lm(m2 ~ 1, data = data.frame(m2), subset = R1 == 1),
                  newdata = data.frame(row.names = 1:N4))
    d3 <- data.frame(X3, X1, X2, w = 1 / pi3)
    m3h <- predict(lm(X3 ~ X1 + X2, data = d3, subset = R3l == 1,
                      weights = w), newdata = data.frame(X1, X2))
    Y2 <- ifelse(R3l == 1, Y4 / l3 + (1 - 1 / l3) * m3h, m3h)
    d2 <- data.frame(Y2, X1, w = 1 / pi2)
    m2h <- predict(lm(Y2 ~ X1, data = d2, subset = R2 == 1,
                      weights = w), newdata = data.frame(X1))
    Y1 <- ifelse(R2 == 1, Y2 / l2 + (1 - 1 / l2) * m2h, m2h)
    d1 <- data.frame(Y1, w = 1 / l1)
    m1h <- predict(lm(Y1 ~ 1, data = d1, subset = R1 == 1, weights = w),
                   newdata = data.frame(row.names = 1:N4))
  }
  Y0 <- ifelse(R1 == 1, Y1 / l1 + (1 - 1 / l1) * m1h, m1h)
  c(cc = cc, ipwH = ipwH, ri = mean(m1), dr = mean(Y0))
}

haz_ok <- fit_haz(TRUE)
haz_bad <- fit_haz(FALSE)
cat("真实 E[Y] = 0\n")
cat("(a) 风险模型正确、结局回归也正确：\n")
print(round(long_est(haz_ok, TRUE), 4))
cat("(b) 风险模型错误（漏掉 W）、结局回归正确：\n")
print(round(long_est(haz_bad, TRUE), 4))
cat("(c) 风险模型正确、结局回归错误（漏掉 W）：\n")
print(round(long_est(haz_ok, FALSE), 4))
cat("说明：(b) 中 IPW 有偏而 RI/DR 接近 0；(c) 中 RI 有偏而 IPW/DR 接近 0。\n")
cat("      这正是纵向数据中的双重稳健性：两个工作模型只要有一个正确即可。\n")
```

本次运行的输出：

```text
== 1. 四种模型组合下的 DR、RI 与 IPW ==
目标 E[Y] = 2.5；300 次重复，N = 4000
估计量均值：
               ipw  ipwH  ri    dr   drH
both_correct 2.497 2.497 2.498 2.497 2.497
m_ok_g_bad   4.276 4.274 2.498 2.498 6.051
g_ok_m_bad   2.497 2.497 4.272 2.497 2.497
both_bad     4.276 4.274 4.272 4.276 4.274
均方误差 MSE：
               ipw  ipwH    ri    dr   drH
both_correct 0.006 0.006 0.005 0.005 0.007
m_ok_g_bad   3.169 3.162 0.005 0.005 12.646
g_ok_m_bad   0.006 0.006 3.156 0.006 0.006
both_bad     3.169 3.162 3.156 3.169 3.163
说明：ipw 为未归一化 IPW；ipwH 为 Hájek 比值形式；ri 为 OLS 回归填补；
      dr 为未归一化 AIPW；drH 为分子分母都除以 N 的归一化 AIPW。

== 2. Kang-Schafer 风格的 DR RI 有限样本表现 ==
目标 E[Y] = 210；300 次重复，N = 2000
估计量均值：
    cc    ipw   ipwH     ri     dr   drri 
212.48 209.14 209.95 211.50 210.05 208.09 
均方误差 MSE：
   cc   ipw  ipwH    ri    dr  drri 
 7.36 26.64  1.43  3.27  1.16  8.82 
单次重复的最大绝对误差：
  cc  ipw  ipwH   ri  dr drri 
 5.6 24.9  4.7  4.9 3.1 11.9 
说明：drri 使用带 1/pihat 协变量的扩展线性模型（Kang-Schafer 的第二个 DR RI 估计量）。
      两个工作模型都误设时，DR RI 的 MSE 可能大于普通 RI。

== 3. 样本有界性与参数空间 ==
小例子：RI = -3.1455（Y 的观测范围是 [0, 1]）
线性模型的预测值：
 -0.055 0.091 0.236 0.382 0.527 0.673 0.818 0.964 1.109 1.255 -14.600 -29.145 
说明：RI 的均值 = -3.15，落在参数空间 [0,1] 之外；问题来自对 W=-100,-200 的外推。

二值结局模拟：真实 E[Y] = 0.4296
CC        0.6277（偏差 +0.1982）
IPW-H     0.4365（偏差 +0.0070）
RI-lin    0.4372（偏差 +0.0077；预测范围 [-0.735, 1.530]）
AIPW-lin  0.4405（偏差 +0.0109）
TMLE      0.4122（偏差 -0.0174；m* 范围 [0.0000, 0.9989]）
校准 IPW  0.4349（偏差 +0.0053；phi = 0.0328；pi_ext 范围 [8.11e-03, 0.9895]）
校准方程 (9.23) 在根处的值：9.33e-04

== 4. 纵向退出：IPW、递归 RI 与递归 DR ==
观测比例：时点1 0.852；时点2 0.725；时点3 0.616
真实 E[Y] = 0
(a) 风险模型正确、结局回归也正确：
     cc    ipwH      ri      dr 
 0.1770 -0.0066 -0.0060 -0.0074 
(b) 风险模型错误（漏掉 W）、结局回归正确：
     cc    ipwH      ri      dr 
 0.1770  0.0214 -0.0060 -0.0072 
(c) 风险模型正确、结局回归错误（漏掉 W）：
     cc    ipwH      ri      dr 
 0.1770 -0.0066  0.0218 -0.0076 
说明：(b) 中 IPW 有偏而 RI/DR 接近 0；(c) 中 RI 有偏而 IPW/DR 接近 0。
      这正是纵向数据中的双重稳健性：两个工作模型只要有一个正确即可。
```

### 结果解读

**第 1 节：DR 的「或」逻辑与归一化的代价。** 两个模型都正确时，五种估计量的均值都在 2.497–2.498，MSE 都在 0.005–0.007，差异来自模拟误差。结果模型正确、缺失模型错误时，IPW 与 Hájek IPW 的均值升到 4.274–4.276（偏差约 +1.78），而 RI 与未归一化 DR 保持 2.498；这说明结果模型单独正确足以救回 DR。缺失模型正确、结果模型错误时，RI 升到 4.272，而 IPW 与 DR 保持 2.497；角色互换。两个模型都错误时，所有估计量都在 4.27 左右，DR 没有任何优势。最值得注意的是归一化 AIPW `drH`：在「结果模型正确、缺失模型错误」时均值 6.051，MSE 12.646，远差于未归一化 DR。原因是它的分母 $E_N\{R/\hat\pi\}$ 在缺失模型错误时不收敛到 1，破坏 (9.10) 的抵消。**不要因为一个估计量写成「AIPW」就假定它 DR；先看它是否归一化、是否满足 (9.19) 型的校准条件。**

**第 2 节：Kang–Schafer 的反例。** 四个协变量经过非线性变换后才被分析者看到；两个线性工作模型都误设。普通 RI 的 MSE 为 3.27，AIPW 为 1.16，但 DR RI（带 $1/\hat\pi$ 协变量的扩展模型）为 8.82，反而比普通 RI 更差。未归一化 IPW 的 MSE 为 26.64，单次最大误差 24.9，说明极端权重的影响。这个结果与 Kang–Schafer 的结论一致：DR 的渐近保证不能防止两个模型都误设时的有限样本灾难。注意这里的 DR RI 只用了线性主效应加 $1/\hat\pi$；如果结果模型正确，它会恢复；这里两个都错，所以没有保证。

**第 3 节：样本有界性。** 小例子中，10 个观测者的 $Y$ 在 $\{0,1\}$ 内，但线性 RI 对 $W=-100,-200$ 的外推给出 $-14.6$ 与 $-29.1$，均值 $-3.15$，远在参数空间外。二值结局模拟中，线性结果模型的预测范围是 $[-0.735,1.530]$，但均值 0.4372 恰好还在 $[0,1]$ 内——这说明**个别预测越界不等于均值越界**，但一旦协变量分布把大量无应答者放在外推区，均值就会越界。TMLE 的 $m^*$ 范围是 $[0.0000,0.9989]$，估计 0.4122（偏差 $-0.0174$）；校准 IPW 为 0.4349，$\varphi=0.0328$，校准方程在根处的值 $9.33\times10^{-4}$。TMLE 在这里略偏低，说明「有界」不等于「无偏」；它的偏差来自初始线性模型的误设与单参数波动的近似。

**第 4 节：纵向双重稳健。** CC 为 0.1770，明显高于真值 0（因为后续时点的退出与 $X_2$ 相关）。三个模型都正确时，IPW、RI、DR 分别为 $-0.0066$、$-0.0060$、$-0.0074$，都在 0 附近。风险模型错误（漏掉 $W$）、结果回归正确时，IPW 偏到 0.0214，而 RI 与 DR 仍为 $-0.0060$、$-0.0072$；结果回归错误（漏掉 $W$）、风险模型正确时，RI 偏到 0.0218，而 IPW 与 DR 仍为 $-0.0066$、$-0.0076$。这正是纵向 DR 的「或」逻辑。需要诚实说明：第 4 节是**单个数据集**（N=50000），没有重复模拟，因此这些 0.006–0.02 的差异应视为教学示意，而不是精确的偏差估计；如果要比较 MSE，需要像第 1、2 节那样做重复模拟。

**环境说明**：R 4.6.0；只使用 base R；没有使用 Stata、SAS、JM 或 joineRML。第 1 节的缺失模型过强，部分拟合概率在数值上接近 0/1，脚本已抑制 `glm` 的相应警告；这不影响估计量的计算，但提醒我们正性假定在有限样本中可能很脆弱。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 9.1　DR 的两个方向</div>
<p>从 (9.10) 出发，分别证明：(a) 若 $m_0$ 正确、$\hat\pi$ 任意（但固定），$\hat\beta(\hat\pi,\hat m)$ 相合；(b) 若 $\pi_0$ 正确、$\hat m$ 任意（但固定），$\hat\beta(\hat\pi,\hat m)$ 相合。指出两个证明分别用了哪个条件期望为零。</p>
<details><summary>展开答案</summary>
<div><p>(a) 若 $m_0$ 正确，则 $E[R/\pi\{Y-m_0(\mathbf W)\}\mid\mathbf W]=(\pi_0/\pi)E[Y-m_0\mid\mathbf W,R=1]=0$，所以 (9.10) 第二项以 $1/\sqrt N$ 速率趋于 0；第一项 $\hat\beta_{RI}(\hat m)=E_N\{\hat m(\mathbf W)\}\to E\{m_0(\mathbf W)\}=\beta$。</p>
<p>(b) 若 $\pi_0$ 正确，则 $E[R/\pi_0\{Y-\hat m\}]=E(Y)-E\{\hat m(\mathbf W)\}$，恰好抵消 $\hat\beta_{RI}(\hat m)=E_N\{\hat m(\mathbf W)\}$ 的偏差；两项相加在 $\beta$ 处收敛到 0。用到的分别是 $E\{Y-m_0\mid\mathbf W,R=1\}=0$ 与 $E\{R/\pi_0\mid\mathbf W\}=1$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.2　归一化为什么破坏 DR</div>
<p>设 $\hat\beta_{AIPW,H}=\{E_N(RY/\hat\pi)+E_N[(R-\hat\pi)\hat m/\hat\pi]\}/E_N(R/\hat\pi)$。在 $m_0$ 正确、$\hat\pi\to\pi^*\neq\pi_0$ 的假设下，求它的概率极限，并说明它一般不等于 $\beta$。用本章第 1 节的数字验证。</p>
<details><summary>展开答案</summary>
<div><p>分子在 $m_0$ 正确时收敛到 $E\{m_0(\mathbf W)\}=\beta$（因为增广项均值为零），分母收敛到 $E\{\pi_0(\mathbf W)/\pi^*(\mathbf W)\}$。所以极限是 $\beta/E\{\pi_0/\pi^*\}$，一般不等于 $\beta$。只有 $\pi^*=\pi_0$ 时分母为 1。第 1 节中该情景的未归一化 DR 均值为 2.498，而归一化 AIPW 为 6.051，正是因为分母偏离 1。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.3　样本有界性</div>
<p>证明：对均值估计，$\hat\beta_{B,IPW}(\hat\pi)=E_N(RY/\hat\pi)/E_N(R/\hat\pi)$ 一定落在 $\min_i Y_i$ 与 $\max_i Y_i$ 之间。再说明为什么 (9.9) 的未归一化 AIPW 没有这个性质。</p>
<details><summary>展开答案</summary>
<div><p>$\hat\beta_{B,IPW}$ 是观测者 $Y_i$ 的非负加权平均，权重为 $R_i/\hat\pi_i$，所以它是 $\{Y_i:R_i=1\}$ 的凸组合，必在观测 $Y$ 的最小值与最大值之间。未归一化 AIPW 含增广项 $(R-\hat\pi)\hat m/\hat\pi$，当 $\hat m$ 外推到 $[0,1]$ 之外或权重很大时，增广项可以把总和推出参数空间；它不是观测 $Y$ 的凸组合。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.4　校准方程的唯一性</div>
<p>写出 (9.22)–(9.23)。说明为什么 (9.23) 的左端是 $\varphi$ 的严格递减函数，并解释 $\hat m-\hat\beta_{RI}$ 这一因子在方程中的作用。若把它换成 $\hat m$，会发生什么？</p>
<details><summary>展开答案</summary>
<div><p>(9.22)：$\pi_{ext}(\mathbf W;\varphi)=\operatorname{expit}[\operatorname{logit}\hat\pi_{ML}(\mathbf W)+\varphi\{\hat m(\mathbf W)-\hat\beta_{RI}\}]$；(9.23)：$E_N[\{\hat m-\hat\beta_{RI}\}\{R/\pi_{ext}-1\}]=0$。对 $\varphi$ 求导，$\partial/\partial\varphi\{R/\pi_{ext}-1\}=-R\{\hat m-\hat\beta_{RI}\}\pi_{ext}^{-2}\partial\pi_{ext}/\partial\varphi$，再乘上外面的 $\{\hat m-\hat\beta_{RI}\}$，得到负的平方项；因此左端严格递减（在正则条件下），且上下无界，故有唯一根。因子 $\hat m-\hat\beta_{RI}$ 把校准目标放在「填补值相对其均值的偏离」上；若换成 $\hat m$，方程不再以 $\hat\beta_{RI}$ 为中心，校准条件 (9.19) 也不再对应，DR 证明失效。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.5　Kang–Schafer 的外推机制</div>
<p>构造一个简化的协变量分布不重叠例子：应答者的 $W$ 集中在 $[0,1]$，无应答者的 $W$ 集中在 $[5,6]$。若结果模型在 $W=5$ 处的预测误差为 $\delta$，$1/\hat\pi$ 加权会如何放大这个误差？这与把 $1/\hat\pi$ 作为协变量放进结果模型有什么关系？</p>
<details><summary>展开答案</summary>
<div><p>在无应答者区域，RI 的误差是 $\delta$，但 DR RI 的增广项以 $1/\hat\pi$ 加权，若该区域的 $\hat\pi$ 很小，权重约为 $1/\pi$，误差被放大为约 $\delta/\pi$。把 $1/\hat\pi$ 作为协变量放进结果模型时，高权重应答者会主导拟合，使 $\hat m$ 在无应答者区域更偏向这些高权重点，进一步加剧外推误差。这就是 Kang–Schafer 说「第一个和第三个 DR RI 问题更严重」的原因。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.6　TMLE 的构造</div>
<p>对二值 $Y$，写出 TMLE 的单参数波动模型 $m^*(\mathbf W)=\operatorname{expit}[\operatorname{logit}\hat m_{init}(\mathbf W)+\delta/\hat\pi_{ML}(\mathbf W)]$。说明为什么 $m^*\in(0,1)$，以及 $\delta$ 的估计方程如何与 (9.13) 对应。</p>
<details><summary>展开答案</summary>
<div><p>因为 $\operatorname{expit}$ 的值域是 $(0,1)$，无论 $\delta$ 取何值，$m^*$ 都在 $(0,1)$ 内。$\delta$ 通过加权 logistic 回归（权重 $R/\hat\pi$，offset 为 $\operatorname{logit}\hat m_{init}$）估计，其得分方程在观测者中为 $\sum R/\hat\pi\{Y-m^*(\mathbf W)\}=0$，正是 (9.13)。因此 $E_N\{m^*(\mathbf W)\}$ 既是 RI 又是 DR 估计量，且样本有界。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.7　Tan (2006a) 的回归直觉</div>
<p>解释为什么 Tan (2006a) 的 $\hat\nu=\hat C^{-1}\hat B$ 可以看成「把 $R/\pi\,Y$ 对 $\{R/\pi-1\}[1,m_\tau,l]$ 做回归」的系数。这个估计量在 $\mathcal G_{sub}$ 下为什么不逊于 IPW？它为什么在 $\mathcal M_{sub}$ 下不一定是 DR？</p>
<details><summary>展开答案</summary>
<div><p>由 (9.24)，渐近方差 $V(\nu,\tau,\rho)$ 是上述回归的残差方差；最小二乘系数使残差方差最小，所以 $\hat C^{-1}\hat B$ 收敛到最优 $\nu_{opt}$。在 $\mathcal G_{sub}$ 下，IPW 对应 $\nu_1=\nu_2=0$，是 IPWA 类的一个成员；最优 $\nu$ 的方差不超过任何成员，所以不逊于 IPW。但在 $\mathcal G_{sub}$ 错误、$\mathcal M_{sub}$ 正确时，$\hat\nu$ 不一定收敛到 $[0,1]^T$，而 DR 需要这个极限；因此 2006a 本身不 DR，2006b 通过修改 $\hat C$ 修补了这一点。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.8　纵向递归</div>
<p>对 3 个时点，写出乘积权重 $\pi_3$ 与递归 RI 的算法。说明为什么不能直接用最后一个时点的 AIPW：它需要哪些在退出者中缺失的变量？递归如何避免这个问题？</p>
<details><summary>展开答案</summary>
<div><p>$\pi_3=\lambda_1(\mathbf Z_0)\lambda_2(\overline{\mathbf Z}_1)\lambda_3(\overline{\mathbf Z}_2)$。递归 RI：在 $R_3=1$ 中拟合 $m_3(\mathbf W,X_1,X_2)$；在 $R_2=1$ 中把 $m_3$ 当结局拟合 $m_2(\mathbf W,X_1)$；在 $R_1=1$ 中把 $m_2$ 当结局拟合 $m_1(\mathbf W)$；最后取 $E_N\{m_1(\mathbf W)\}$。最终时点的 AIPW 需要 $m_3(\mathbf W,X_1,X_2)$ 对所有个体取值，但在时点 3 之前退出者的 $X_1$ 或 $X_2$ 可能缺失。递归在每一层只用当时仍在研究中的个体，并把上一层的预测值当作结局，从而避免对缺失历史做不可行的外推。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.9　模型选择与工具变量</div>
<p>假设 $Z$ 强烈预测缺失（$\pi$ 很小或很大），但与 $Y$ 无关。把 $Z$ 选入缺失模型会怎样影响 IPW 与 DR 的有限样本表现？C-TMLE 用什么准则避免这种选择？为什么选择后的推断仍然困难？</p>
<details><summary>展开答案</summary>
<div><p>$Z$ 只预测缺失、不预测结局，选入 $\pi$ 模型会使权重 $1/\hat\pi$ 的变异增大，降低有效样本量、增大方差；在有限样本中还会因 $\hat\pi$ 的估计误差引入偏倚。它不减少偏倚，因为 $Z$ 与 $Y$ 无关。C-TMLE 用惩罚对数似然（如交叉验证的 DR 估计量 MSE）选择缺失模型，使权重过度变异的模型不太可能被选中。选择后的推断困难在于：选中的模型是随机的，估计量不再正则，非参数 bootstrap 与常规标准误缺乏理论保证；目前没有统一的、广泛适用的推断方法。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.10　边界与反例</div>
<p>(a) 构造一个 $\pi_0(\mathbf W)$ 在某些点接近 0 的例子，使未归一化 IPW 的方差很大，而 DR 仍有限。(b) 用本章第 2 节的模拟说明：两个模型都误设时，DR 的 MSE 可以大于普通 RI。为什么这不与 DR 定理矛盾？</p>
<details><summary>展开答案</summary>
<div><p>(a) 令 $W\sim N(0,1)$，$\operatorname{logit}\pi_0(W)=a+3W$，校准到 50% 观测；在 $W$ 很小处 $\pi_0$ 接近 0，若该处恰有观测者，$1/\pi_0$ 很大，未归一化 IPW 的方差爆炸。DR 的增广项在 $m_0$ 正确时可以把这些大权重的影响抵消一部分，因而方差有限（但不是无条件有限；若 $m_0$ 也错，仍可能很大）。</p>
<p>(b) 第 2 节中 DR RI 的 MSE 为 8.82，普通 RI 为 3.27。DR 定理说的是：在并集模型 $\mathcal M_{sub}\cup\mathcal G_{sub}$ 下，当 $N\to\infty$ 时估计量相合；它不保证在有限样本、两个模型都误设时的 MSE 排序。两个模型都误设时，估计量不在定理的保护范围内，有限样本表现由外推、权重与模型逼近误差决定。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 双重稳健 | double robustness (DR) | 两个工作模型只要有一个正确，估计量就 CAN |
| 并集模型 | union model | $\mathcal M_{sub}\cup\mathcal G_{sub}$ |
| 随机缺失 | missing at random (MAR) | $R\perp Y\mid\mathbf W$ |
| 回归填补 | regression imputation (RI) | 用 $\hat m(\mathbf W)$ 填补缺失 $Y$ |
| 逆概率加权 | inverse probability weighting (IPW) | 用 $1/\hat\pi(\mathbf W)$ 加权观测者 |
| 增广 | augmentation | IPWA 中的 $\{R/\hat\pi-1\}m$ 项 |
| 样本有界 | sample bounded | 估计量落在观测 $Y$ 的最小值与最大值之间 |
| 校准估计量 | calibration estimator | 用辅助变量已知均值校准权重 |
| 局部有效 | locally efficient | 在子模型 $\mathcal G_{sub}\cap\mathcal M_{sub}$ 下达到方差下界 |
| 目标极大似然 | targeted maximum likelihood (TMLE) | 用单参数波动模型瞄准目标参数 |
| 聪明协变量 | clever covariate | TMLE 波动模型中的 $1/\hat\pi$ 等 |
| 扩展模型 | extended model | 在缺失模型中加入 $\varphi\{\hat m-\hat\beta_{RI}\}$ |
| 正性 | positivity | $\pi_0(\mathbf W)$ 有界远离 0 |
| 外推 | extrapolation | 用模型预测观测区域之外的 $Y$ |
| 离散风险 | discrete hazard | $\lambda_{0,j}=\Pr(R_j=1\mid R_{j-1}=1,\overline{\mathbf Z}_{j-1})$ |
| 单调缺失 | monotone missingness | 一旦退出就不再回来 |
| 非单调缺失 | nonmonotone missingness | 缺失状态可以反复 |
| 协作 TMLE | collaborative TMLE (C-TMLE) | 把 TMLE 与缺失模型选择结合 |
| 工具变量式协变量 | instrumental covariate | 只预测缺失、不预测结局的变量 |
| 正则渐近线性 | regular asymptotically linear (RAL) | 影响函数存在且渐近正态 |

## 易错点

- **把 DR 当成有限样本保证**：DR 是渐近、逐点于并集模型的陈述；两个模型都误设时，MSE 可以比普通 RI 更差（9.4.2 与本章模拟）。
- **把归一化 AIPW 当成 DR**：比值形式在 $\hat\pi$ 错误时分母不收敛到 1，DR 失效；除非像 (9.19)–(9.23) 那样校准。
- **把 $m_0$ 写成 $E(Y\mid\mathbf W)$**：原书定义 $m_0=E(Y\mid\mathbf W,R=1)$；只有在 MAR 下才等于 $E(Y\mid\mathbf W)$。
- **在全部数据上拟合结果模型**：缺失 $Y$ 不可用，必须用 `subset = R == 1`；R 里 `lm(Y ~ W)` 会静默丢弃缺失行，等价于 CC，不是 RI。
- **忽略 $\hat\pi$ 接近 0**：权重爆炸会让 IPW/AIPW 的方差与有限样本偏倚失控；要检查权重分布、有效样本量，必要时用样本有界或校准方法。
- **把「有界」当成「无偏」**：TMLE 与校准 IPW 保证落在参数空间内，但不保证无偏；本章模拟中 TMLE 偏差为 $-0.0174$。
- **把 $1/\hat\pi$ 随便放进结果模型**：这是 Kang–Schafer 警告的核心；高权重观测者会主导拟合，外推更糟。
- **纵向直接用最终时点的 AIPW**：它需要退出者缺失的历史协变量；要用递归 RI/DR。
- **把强预测缺失的变量选进缺失模型**：它们只增加权重变异，不减少偏倚；模型选择应以 DR 估计量的 MSE 为目标，而不是以 $\pi$ 模型的拟合优度为目标。
- **选择后直接用常规标准误**：模型选择使估计量非正则，bootstrap 与正态近似可能失效；这是仍开放的推断问题。

## 原书问题记录

- **公式提取缺口**：译本在 (9.10)、(9.13)、(9.17)–(9.24)、(9.29)–(9.30) 等多处只保留文字，公式本身在提取文本中缺失。本讲按 PDF 印刷页 187–202（PDF 物理页 212–227）核对补全；其中 (9.10)、(9.13)、(9.19)–(9.23) 已逐页对照 PDF 渲染图确认。
- **公式编号核对**：第 9 章的公式编号为 (9.1)–(9.37)（PDF 自动提取，印刷页 187–206）。本讲引用的 (9.1)–(9.30) 均在此范围内；9.5 节引用的 (9.31)–(9.36) 也已核对编号，但未逐式渲染核对全部符号。
- **疑似笔误**：译本 9.4.3 节（Tan 2006a）把 $\nu$ 写成「$\nu=(\nu_2,\nu_2)^T$」，按上下文应为 $\nu=(\nu_1,\nu_2)^T$。本讲按后者表述；建议对照原书 PDF 印刷页 198 附近确认。
- **译文措辞**：9.6 节末尾出现「后续各节将讨论更多的开放问题」，但 9.6.2 已是本章最后一小节；这可能是译文对 "later sections" 的直译，实际指后续章节或后续文献。本讲按「开放问题」处理，不将其视为本节结构。
- **参考文献拼写**：原书参考文献中 "Sarndal" 与 "Särndal" 两种拼写并存（Deville and Särndal, 1992; Sarndal, Swensson and Wretman, 1989）。这是原书排版不一致，不影响引用。
- **未逐页核验的部分**：9.4.4–9.4.6 的效率公式 (9.24)–(9.30) 与 9.5 节的 (9.31)–(9.36) 只核对了编号与译文大意，未逐符号对照 PDF 渲染图；本讲对这些公式采取「概念 + 关键结构」的讲法，没有逐项复现所有矩阵定义。9.6 节及参考文献按译本通读，未逐条对照 PDF。
- **页码映射**：原书第 9 章印刷页 185–212，对应 PDF 物理页 210–237（偏移 25）。本讲所有页码均为印刷页。

## 复习清单

- [ ] 我能写出目标参数 (9.1)–(9.2)、观测数据与 MAR 的正式定义。
- [ ] 我能解释为什么非参数 MLE 在连续 $\mathbf W$ 下不可行。
- [ ] 我能写出 RI、IPW、样本有界 IPW 与 IPWA 的估计量。
- [ ] 我能由 (9.10) 分别证明「结果模型正确」与「缺失模型正确」两个方向的 DR。
- [ ] 我能解释归一化 AIPW 为什么失去 DR，并给出一个数值例子。
- [ ] 我能列出 DR 的四个缺陷 (a)–(d)。
- [ ] 我能复述三种 DR RI 的构造，并说明它们如何保证 (9.13)。
- [ ] 我能解释 Kang–Schafer 批评的两个机制：外推与 $1/\hat\pi$ 协变量。
- [ ] 我能写出样本有界 DR IPW 的校准条件 (9.19) 与扩展模型 (9.22)–(9.23)。
- [ ] 我能说明 Tan (2006a) 的效率性质与「不 DR」的原因，以及 2006b 的修补。
- [ ] 我能说明 Cao et al. (2009)、Tan (2010a)、Rotnitzky et al. (2012) 各自解决什么问题。
- [ ] 我能写出纵向离散风险、乘积权重与递归 RI 的算法。
- [ ] 我能写出递归 DR 的条件 (9.36)，并解释为什么不能直接用最终时点的 AIPW。
- [ ] 我能解释模型选择对 DR 有限样本表现的影响，以及 C-TMLE 的思路。
- [ ] 我能用本章 R 复算的数字说明：DR 在何种组合下有效、归一化 AIPW 如何失效、样本有界性如何体现、纵向递归如何实现 DR。
- [ ] 我能说出至少三个本章未解决的开放问题。
- [ ] 我知道本章的模拟都是教学构造，不是原书数据；R 脚本已实际运行，输出为原样粘贴。

> **下一讲**：[第 10 章　不完全数据的伪似然方法](10-pseudo-likelihood.html) —— 当完整数据联合分布难以参数化时，如何用成对或低维边际的伪似然替代全似然，并在 MAR/MNAR 下保持相合性与三明治方差。
