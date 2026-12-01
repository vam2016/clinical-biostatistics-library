# 第 5 章　参数回归模型

## 学习目标

读完这一讲，你应该能够：

1. 说出参数模型与 Cox 模型的根本交换：**用分布假定换效率**——假定对了，标准误更小、百分位数可估、外推有依据；假定错了，一切推断都建立在沙子上；
2. 写出指数、Weibull、对数逻辑、对数正态、Gompertz 五种分布的 $h(t)$、$S(t)$、$t(p)$，并说出各自的形状参数如何决定风险函数的走向；
3. 解释 Weibull 为什么在生存分析里地位特殊：它是**唯一同时具有比例风险性质与加速失效时间性质**的分布；
4. 用对数累积风险图 $\log\{-\log\hat S(t)\}$ 对 $\log t$ 判断 Weibull 是否合适，并从截距、斜率读出 $\log\lambda$ 与 $\gamma$；用对数优势图与 probit 图判断对数逻辑与对数正态；
5. 写出含右删失的似然 (5.14)/(5.15)，并说清独立删失假定在推导中起什么作用；
6. 推导指数模型下 $\hat\lambda=r/\sum t_i$、$\mathrm{se}(\hat\lambda)=\hat\lambda/\sqrt r$、$\hat t(p)=\hat t(p)/\sqrt r$，并解释为什么百分位数的置信区间要在对数尺度上构造；
7. 写出 Weibull 的 MLE 方程 (5.24)–(5.27)，说明为什么 $\hat\gamma$ 只能数值求解；
8. 用 delta 方法（式 5.33、5.51）算 Weibull 百分位数的标准误，并说清协方差项为什么不能丢；
9. 拟合 Weibull 比例风险模型 (5.42)，在 PH 参数化 $(\beta,\lambda,\gamma)$ 与对数线性参数化 $(\mu,\sigma,\alpha)$ 之间来回换算（式 5.53），并由 $\hat\alpha,\hat\sigma$ 的方差–协方差算 $\mathrm{se}(\hat\beta)$（式 5.55）；
10. 用 $-2\log\hat L$ 比较嵌套的参数模型，并注意**书中用式 (5.46) 的似然，与某些软件的输出差一个 $2\sum\delta_i\log t_i$**；
11. 写出一般 AFT 模型 $S_i(t)=S_0\{t/\exp(\eta_i)\}$，解释时间比、加速因子，并说明它和 PH 模型在解释上的差别；
12. 画百分位数–百分位数图判断 AFT 是否合适，并从斜率读出加速因子；
13. 写出比例优势模型 (5.76)，证明风险比从 $e^{-\eta_i}$ 收敛到 1，并说明对数逻辑是唯一同时具有 AFT 与比例优势性质的分布；
14. 写出治愈率混合模型 (5.79)，说清治愈比例如何进入生存函数与风险函数；
15. 解释"加入协变量不一定提高治疗效应估计的精度"这一生存分析与线性回归的关键差别（5.17 节）。

## 先修检查

- 第 1 讲：$S(t)=\exp\{-H(t)\}$、$h(t)=f(t)/S(t)$、删失指示 $\delta_i$、独立删失；
- 第 2 讲：Kaplan–Meier、对数累积风险图（4.4.1 节已引入）、百分位数；
- 第 3 讲：Cox 模型、偏似然、$-2\log\hat L$、嵌套模型的似然比检验；
- 附录 A 的极大似然理论：得分方程、观测信息矩阵、渐近正态、delta 方法；
- 微积分：对数求导、链式法则；矩阵二次型 $\boldsymbol d'\boldsymbol V\boldsymbol d$。

> **一句话路线图**：5.1 讲分布，5.2 讲"先看图"，5.3–5.4 讲单样本拟合，5.5–5.9 讲 Weibull 比例风险模型，5.10–5.13 讲加速失效时间模型，5.14–5.17 讲解释、比例优势、治愈与协变量校正。

---

## 5.1 风险函数的模型

Cox 模型不对 $h_0(t)$ 作任何假定。参数模型反过来：**先指定 $h(t)$ 的函数形式，再由它推出 $S(t)$ 与 $f(t)$**。两者由第 1 章的关系式连接：

$$
S(t)=\exp\{-H(t)\},\qquad H(t)=\int_0^t h(u)\,\mathrm du,\qquad f(t)=h(t)S(t) \tag{5.1}
$$

所以"选一个分布"与"选一个风险函数"是同一件事。下面七个分布，本质上就是七种风险函数形状。

### 5.1.1 指数分布

$$
h(t)=\lambda,\qquad S(t)=e^{-\lambda t},\qquad f(t)=\lambda e^{-\lambda t} \tag{5.2–5.3}
$$

风险恒定，**无记忆**：已经活了多久，不影响下一刻的风险。均值为 $\lambda^{-1}$，中位数与第 $p$ 百分位数为

$$
t(50)=\frac{\log 2}{\lambda},\qquad t(p)=\frac{1}{\lambda}\log\left(\frac{100}{100-p}\right)
$$

$\lambda=1,0.1,0.01$ 对应均值 $1,10,100$，中位数 $0.69,6.93,69.31$。

> **教学补充**：指数分布是生存分析的"零模型"。它的重要性不在拟合现实数据（恒定风险几乎从不成立），而在于**它是所有参数模型的比较基准**：Weibull 在 $\gamma=1$ 时退化为它，Gompertz 在 $\theta=0$ 时退化为它，gamma 在 $\rho=1$ 时退化为它。任何参数模型报告 $\hat\gamma$ 或 $\hat\theta$ 时，你都可以问一句："它离指数有多远？"

### 5.1.2 Weibull 分布

$$
h(t)=\lambda\gamma t^{\gamma-1},\qquad S(t)=\exp(-\lambda t^{\gamma}),\qquad f(t)=\lambda\gamma t^{\gamma-1}\exp(-\lambda t^{\gamma}) \tag{5.4–5.5}
$$

$\lambda>0$ 是**尺度参数**，$\gamma>0$ 是**形状参数**：

| $\gamma$ | 风险函数 | 含义 |
|---|---|---|
| $\gamma<1$ | 单调递减 | 早期风险高，幸存者"越活越结实" |
| $\gamma=1$ | 恒定 $\lambda$ | 指数分布 |
| $\gamma>1$ | 单调递增 | 老化、磨损 |

均值 $\mathrm E(T)=\lambda^{-1/\gamma}\Gamma(\gamma^{-1}+1)$，中位数与百分位数

$$
t(50)=\left\{\frac{\log 2}{\lambda}\right\}^{1/\gamma},\qquad
t(p)=\left\{\frac{1}{\lambda}\log\left(\frac{100}{100-p}\right)\right\}^{1/\gamma} \tag{5.7}
$$

> **为什么 Weibull 是本章的主角**：它是唯一同时具有比例风险性质与加速失效时间性质的分布（Cox and Oakes, 1984）。这句话的确切含义在 5.5 与 5.12 节展开：同一个模型，既可以写成 $h_i(t)=e^{\boldsymbol\beta'\boldsymbol x_i}\lambda\gamma t^{\gamma-1}$，也可以写成 $\log T_i=\mu+\boldsymbol\alpha'\boldsymbol x_i+\sigma\epsilon_i$，两套参数由式 (5.53) 一一对应。**这不是两个模型，是同一个模型的两套语言。**

### 5.1.3 对数逻辑分布

Weibull 的风险函数只能单调。心脏移植术后那种"先升后降"的风险需要单峰形式：

$$
h(t)=\frac{e^{\theta}\kappa t^{\kappa-1}}{1+e^{\theta}t^{\kappa}},\qquad
S(t)=\left\{1+e^{\theta}t^{\kappa}\right\}^{-1} \tag{5.8–5.9}
$$

$\kappa\leqslant 1$ 时单调递减；$\kappa>1$ 时先升后降，峰值在 $t=\{( \kappa-1)/e^{\theta}\}^{1/\kappa}$。百分位数

$$
t(p)=\left(\frac{p\,e^{-\theta}}{100-p}\right)^{1/\kappa},\qquad t(50)=e^{-\theta/\kappa}
$$

名字的来历：$\log T$ 服从 logistic 分布。它的尾部比 Weibull 厚（更"重尾"），所以对晚期才出现的死亡更宽容。

### 5.1.4 对数正态分布

$\log T\sim N(\mu,\sigma^2)$：

$$
S(t)=1-\Phi\left(\frac{\log t-\mu}{\sigma}\right),\qquad
t(p)=\exp\{\sigma\Phi^{-1}(p/100)+\mu\} \tag{5.10}
$$

风险函数在 $t=0$ 处为 0，先升后降，最终趋于 0。生存函数只能用 $\Phi$ 表示（没有初等闭式），这是它的实用短板。由于 logistic 与正态形状接近，**对数正态模型与对数逻辑模型的结果通常很接近**。

### 5.1.5 Gompertz 分布

$$
h(t)=\lambda e^{\theta t},\qquad S(t)=\exp\left\{\frac{\lambda}{\theta}(1-e^{\theta t})\right\}
$$

$\theta=0$ 时退化为指数；$\theta>0$ 时风险指数增长。注意对数的区别：

- Gompertz：$\log h(t)=\log\lambda+\theta t$，是 $t$ 的**线性**函数；
- Weibull：$\log h(t)=\log(\lambda\gamma)+(\gamma-1)\log t$，是 $\log t$ 的线性函数。

Gompertz 在人口学与生物衰老研究里常见，因为"死亡率随年龄指数上升"是它的直接含义。

### 5.1.6 gamma 分布与广义 gamma

$$
f(t)=\frac{\lambda^{\rho}t^{\rho-1}e^{-\lambda t}}{\Gamma(\rho)},\qquad
S(t)=1-\Gamma_{\lambda t}(\rho) \tag{5.11}
$$

$\rho>1$ 风险递增，$\rho<1$ 递减，$t\to\infty$ 时趋于 $\lambda$。生存函数只能用不完全 gamma 函数表示。

广义 gamma 增加形状参数 $\theta$，**把 Weibull（$\rho=1$）、gamma（$\theta=1$）、对数正态（$\rho\to\infty$）都作为特例**。因此它可以在似然框架内做"分布选择"：拟合广义 gamma，看 $\hat\rho$、$\hat\theta$ 落在哪个特例附近。

### 5.1.7 逆高斯与其他

逆高斯分布的生存函数形式复杂（含两个 $\Phi$ 项），实践中很少直接用。5.1.8 节还列了几种"定制形状"的风险函数：

- $h(t)=\theta-\beta e^{-\gamma t}$：从 $\theta-\beta$ 递增到渐近线 $\theta$（Gompertz–Makeham）；
- $h(t)=\theta+\beta e^{-\gamma t}$：从 $\theta+\beta$ 递减到 $\theta$；
- $h(t)=\theta+\beta t+\gamma t^2$：先降后升、关于最小值对称；
- $h(t)=\alpha t+\beta/(1+\gamma t)$：浴缸形。

> **作者的观点**：Collett 并不鼓励无休止地发明新的风险函数。这些形式的用途是"当你确实看到浴缸形或单峰形时，有一个现成的参数族可用"，而不是常规建模的备选清单。常规建模仍然是 Weibull、对数逻辑、对数正态三选一，加上 Gompertz 作对照。

> **交互图 5.1**（见下）把七种分布的风险函数画在同一套坐标里，参数可调。先建立形状直觉，再谈似然。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.1　七种参数分布的风险函数</p>
    <p class="viz-sub">拖动滑块改变形状参数，观察风险函数的走向。所有曲线都归一到中位数处相对风险 = 1，纵轴截断在 3。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:180px">
        <label for="dist-kind">分布</label>
        <select id="dist-kind">
          <option value="exponential">指数 Exponential</option>
          <option value="weibull" selected>Weibull</option>
          <option value="loglogistic">对数逻辑 log-logistic</option>
          <option value="lognormal">对数正态 lognormal</option>
          <option value="gompertz">Gompertz</option>
          <option value="gengamma">广义 gamma（形状）</option>
          <option value="bathtub">浴缸形</option>
        </select>
      </div>
      <div class="ctl">
        <label for="shape-a">形状参数 A</label>
        <input type="range" id="shape-a" min="-1" max="2.4" step="0.05" value="0.5">
        <output id="shape-a-val">1.65</output>
      </div>
      <div class="ctl">
        <label for="shape-b">形状参数 B</label>
        <input type="range" id="shape-b" min="-1" max="2.4" step="0.05" value="0">
        <output id="shape-b-val">1.00</output>
      </div>
    </div>
    <div id="dist-chart"></div>
    <div class="viz-readout" id="dist-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("dist-chart");
    if (!host) return;
    var readout = document.getElementById("dist-readout");
    var kind = "weibull", a = 0.5, b = 0;

    // 统一让中位数落在 t=20 附近，形状才好比较
    function hazards(t) {
      var out = [];
      var med = 20;
      if (kind === "exponential") {
        var lam = Math.log(2) / med;
        out = t.map(function (x) { return [x, lam]; });
      } else if (kind === "weibull") {
        var g = Math.exp(a);
        var lamw = Math.log(2) / Math.pow(med, g);
        out = t.map(function (x) { return [x, lamw * g * Math.pow(x, g - 1)]; });
      } else if (kind === "loglogistic") {
        var k = Math.exp(a);
        var th = -k * Math.log(med);
        out = t.map(function (x) {
          return [x, Math.exp(th) * k * Math.pow(x, k - 1) / (1 + Math.exp(th) * Math.pow(x, k))];
        });
      } else if (kind === "lognormal") {
        var sig = Math.exp(a);
        var mu = Math.log(med);
        out = t.map(function (x) {
          var z = (Math.log(x) - mu) / sig;
          var phi = Math.exp(-0.5 * z * z) / Math.sqrt(2 * Math.PI);
          return [x, phi / (sig * x * Math.max(1e-12, 1 - window.Surv.pnorm(z)))];
        });
      } else if (kind === "gompertz") {
        var thg = a * 0.05;
        var lamg = Math.log(2) * thg / (Math.exp(thg * med) - 1);
        out = t.map(function (x) { return [x, lamg * Math.exp(thg * x)]; });
      } else if (kind === "gengamma") {
        // 广义 gamma：用形状参数 rho 的倒数控制尾，t 用 gamma 密度/生存函数
        var rho = Math.exp(a * 1.5);
        var th2 = Math.exp(b);
        var lam2 = Math.pow(Math.log(2), 1 / th2) / med;
        out = t.map(function (x) {
          var lt = Math.pow(lam2 * x, th2);
          var f = th2 * Math.pow(lam2, rho * th2) * Math.pow(x, rho * th2 - 1) * Math.exp(-lt) / Math.exp(window.Surv.lgamma(rho));
          var S = 1 - lowerGamma(rho, lt);
          return [x, f / Math.max(1e-12, S)];
        });
      } else {
        // 浴缸形 h = alpha t + beta/(1+gamma t)
        var al = Math.exp(a) * 0.004, be = Math.exp(-a) * 0.35, ga = 0.12;
        out = t.map(function (x) { return [x, al * x + be / (1 + ga * x)]; });
      }
      return out;
    }

    // 正则化下不完全 gamma P(rho, x)，级数展开
    function lowerGamma(rho, x) {
      var s = 0, term = 1 / rho;
      for (var k = 0; k < 200; k++) {
        s += term;
        term *= x / (rho + k + 1);
        if (Math.abs(term) < 1e-14 * Math.abs(s)) break;
      }
      return s * Math.exp(-x + rho * Math.log(x) - window.Surv.lgamma(rho));
    }

    function draw() {
      var t = [];
      for (var i = 1; i <= 160; i++) t.push(i * 0.75);
      var raw = hazards(t);
      // 按 h(20) 归一化：所有曲线都过 (20, 1)，形状才可比。
      // 不归一化的话，尺度参数会把曲线压到贴地，什么也看不出来。
      var ref = raw.reduce(function (best, p) {
        return Math.abs(p[0] - 20) < Math.abs(best[0] - 20) ? p : best;
      }, raw[0])[1];
      if (!(ref > 0)) ref = 1;
      var pts = raw.map(function (p) { return [p[0], p[1] / ref]; })
                   .filter(function (p) { return isFinite(p[1]) && p[1] >= 0 && p[1] <= 3; });
      var maxT = 120;
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 300, margin: { top: 20, right: 26, bottom: 46, left: 62 },
        xDomain: [0, maxT], yDomain: [0, 3], xTicks: 6, yTicks: 6,
        xLabel: "t", yLabel: "h(t) / h(20)",
      });
      c.setScales([0, maxT], [0, 3]).axes();
      c.line(pts, { color: "var(--series-1)", width: 2.4 });
      // 中位数参考线
      c.vline(20, { color: "var(--line-strong)", dash: "4 4" });
      c.hline(1, { color: "var(--line-strong)", dash: "2 4" });
      c.label(20, 2.85, "中位数", { dx: 6, dy: 0, color: "var(--ink-3)" });
      var hmax = pts.reduce(function (m, p) { return Math.max(m, p[1]); }, 0);
      var imax = pts.reduce(function (m, p) { return p[1] > m[1] ? p : m; }, pts[0]);
      var dir = "—";
      var first = pts[0][1], last = pts[pts.length - 1][1];
      if (kind === "bathtub") dir = "浴缸形（谷底 t≈8）";
      else if (hmax > 1.02 * Math.max(first, last)) dir = "单峰（峰值 t≈" + imax[0].toFixed(0) + "）";
      else if (last > first * 1.08) dir = "单调递增";
      else if (last < first * 0.92) dir = "单调递减";
      else dir = "近似恒定";
      readout.innerHTML =
        "<span><span class='k'>形状</span><b>" + dir + "</b></span>" +
        "<span><span class='k'>h(20)/h(20)</span><b>1.000</b></span>" +
        "<span><span class='k'>最大相对风险</span><b>" + hmax.toFixed(2) + "×</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>所有曲线都调到中位数 = 20，并除以 h(20)，所以纵轴是「相对风险」。不归一化的话，尺度参数会把曲线压到贴地，形状完全看不出来。</span>";
    }

    document.getElementById("dist-kind").addEventListener("change", function (e) {
      kind = e.target.value; draw();
    });
    ["shape-a", "shape-b"].forEach(function (id) {
      var el = document.getElementById(id);
      el.addEventListener("input", function () {
        if (id === "shape-a") { a = +el.value; document.getElementById("shape-a-val").textContent = Math.exp(a).toFixed(2); }
        else { b = +el.value; document.getElementById("shape-b-val").textContent = Math.exp(b).toFixed(2); }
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

- 选 **Weibull**，把 A 从 $-1$ 拉到 $2$：$\gamma$ 从 0.37 到 7.4，风险从陡降变成陡升，$\gamma=1$ 时是一条水平线；
- 选 **对数逻辑**，A 调到 1 以上：风险先升后降，这是 Weibull 做不到的；
- 选 **Gompertz**：曲线是 $\log$ 线性的，看起来"越来越陡"，而 Weibull 的 $\gamma>1$ 曲线在双对数坐标下才是直线；
- 选 **浴缸形**：先降后升，对应"婴儿期死亡 + 老年磨损"。

> **术语提醒**：$\lambda$ 在指数模型里是风险（rate），在 Weibull 里是尺度（scale）——量纲不是"每单位时间"。$\lambda$ 的单位是 $(\text{时间})^{-\gamma}$。看到 $\hat\lambda=5.6\times10^{-9}$ 不要惊讶，那只是时间以天为单位、$\gamma\approx1.8$ 时的尺度参数。

---

## 5.2 评估参数模型的适配性

拟合之前先看图。这一节给出三张"直线化"图，思想完全一致：**对 $S(t)$ 作一个变换，使得若假定成立，变换后的量对 $\log t$ 是线性的**。

### 5.2.1 对数累积风险图：检验 Weibull

由 $S(t)=\exp(-\lambda t^\gamma)$，取两次对数：

$$
\log\{-\log S(t)\}=\log\lambda+\gamma\log t \tag{5.12}
$$

把 $S(t)$ 换成 Kaplan–Meier 估计 $\hat S(t)$，作 $\log\{-\log\hat S(t)\}$ 对 $\log t$ 的图。若 Weibull 成立，点应落在一条直线上，**斜率给出 $\hat\gamma$，截距给出 $\log\hat\lambda$**。

- 斜率接近 1 $\Rightarrow$ 指数分布可能就够；
- 两条曲线平行 $\Rightarrow$ 比例风险成立（5.5.1 节展开）；
- 曲线明显弯曲 $\Rightarrow$ Weibull 不合适。

> **注意**：图上的 $\hat S(t)=0$ 或 $1$ 处无法取对数，这些点必须去掉。$S=1$ 出现在最早的事件之前，$S=0$ 只在最后一个观测是事件且无删失时出现。

### 5.2.2 对数优势图与 probit 图

**对数逻辑**：由 (5.9)，

$$
\frac{S(t)}{1-S(t)}=e^{-\theta}t^{-\kappa}
\quad\Longrightarrow\quad
\log\left\{\frac{S(t)}{1-S(t)}\right\}=-\theta-\kappa\log t
$$

所以 $\log\{\hat S/(1-\hat S)\}$ 对 $\log t$ 应为直线，斜率 $-\kappa$、截距 $-\theta$。

**对数正态**：由 (5.10)，

$$
\Phi^{-1}\{1-S(t)\}=\frac{\log t-\mu}{\sigma}
$$

所以 $\Phi^{-1}\{1-\hat S(t)\}$ 对 $\log t$ 应为直线，斜率 $1/\sigma$、截距 $-\mu/\sigma$。

例 5.1–5.2（IUD 数据）三张图都"大致是直线"，说明这份 18 人的小数据**同时兼容 Weibull、对数逻辑与对数正态**。这不是巧合：样本小的时候，几种分布都能把同样的几个点拟合得差不多，而它们外推出去的风险函数可能差很远。

> **作者的观点**：Collett 在例 5.2 末尾明确说，图 5.9 与图 5.10 偏离直线的程度"几乎没有差别"，因此"当生存数据来自相对较少数的个体时，数据的不同分布模型之间往往难以取舍。此时便可采用对当前目的最为方便的模型"。这是本章反复出现的实用主义立场：**分布选择常常是便利性选择，而不是真理选择**。

> **交互图 5.2**（见下）把 IUD 数据的三种直线化图放在一起。切换变换，看同一组点在不同坐标下有多"直"。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.2　同一组数据的三种直线化图（IUD，$n=18$）</p>
    <p class="viz-sub">Kaplan–Meier 估计经不同变换后对 $\log t$ 作图。若对应分布成立，点应落在直线上。虚线是最小二乘拟合。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:230px">
        <label for="lin-kind">变换</label>
        <select id="lin-kind">
          <option value="weibull" selected>Weibull：log(−log S) 对 log t</option>
          <option value="loglogistic">对数逻辑：logit(S) 对 log t</option>
          <option value="lognormal">对数正态：Φ⁻¹(1−S) 对 log t</option>
        </select>
      </div>
    </div>
    <div id="lin-chart"></div>
    <div class="viz-readout" id="lin-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("lin-chart");
    if (!host) return;
    var readout = document.getElementById("lin-readout");
    var kind = "weibull";
    var rows = window.SurvData.iud;

    function points() {
      var km = window.Surv.km(rows.map(function (r) { return r[0]; }),
                              rows.map(function (r) { return r[1]; }));
      var out = [];
      km.steps.forEach(function (s) {
        // 只取事件时刻（s.d>0）：删失时刻的 S 没有下降，重复点会把直线拉平
        if (!s.d || s.t <= 0 || s.S <= 0 || s.S >= 1) return;
        var y;
        if (kind === "weibull") y = Math.log(-Math.log(s.S));
        else if (kind === "loglogistic") y = Math.log(s.S / (1 - s.S));
        else y = window.Surv.qnorm(1 - s.S);
        out.push([Math.log(s.t), y, s.t]);
      });
      return out;
    }

    function draw() {
      var pts = points();
      var xs = pts.map(function (p) { return p[0]; });
      var ys = pts.map(function (p) { return p[1]; });
      var x0 = Math.min.apply(null, xs) - 0.15, x1 = Math.max.apply(null, xs) + 0.15;
      var y0 = Math.min.apply(null, ys), y1 = Math.max.apply(null, ys);
      var pad = (y1 - y0) * 0.12; y0 -= pad; y1 += pad;
      // 最小二乘
      var n = pts.length, sx = 0, sy = 0, sxx = 0, sxy = 0;
      pts.forEach(function (p) { sx += p[0]; sy += p[1]; sxx += p[0] * p[0]; sxy += p[0] * p[1]; });
      var bhat = (n * sxy - sx * sy) / (n * sxx - sx * sx);
      var ahat = (sy - bhat * sx) / n;
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 320, margin: { top: 22, right: 28, bottom: 48, left: 66 },
        xDomain: [x0, x1], yDomain: [y0, y1], xTicks: 5, yTicks: 5,
        xLabel: "log t", yLabel: kind === "weibull" ? "log(−log S)" : (kind === "loglogistic" ? "logit(S)" : "Φ⁻¹(1−S)"),
      });
      c.setScales([x0, x1], [y0, y1]).axes();
      c.line([[x0, ahat + bhat * x0], [x1, ahat + bhat * x1]],
             { color: "var(--series-2)", width: 1.8, dash: "6 4" });
      c.dots(pts.map(function (p) { return [p[0], p[1]]; }), { color: "var(--series-1)", r: 4.2 });
      // R²
      var ybar = sy / n, ssr = 0, sst = 0;
      pts.forEach(function (p) { var fit = ahat + bhat * p[0]; ssr += (p[1] - fit) * (p[1] - fit); sst += (p[1] - ybar) * (p[1] - ybar); });
      var r2 = 1 - ssr / sst;
      var txt;
      if (kind === "weibull") {
        txt = "<span><span class='k'>斜率 γ̂</span><b>" + bhat.toFixed(3) + "</b></span>" +
              "<span><span class='k'>截距 log λ̂</span><b>" + ahat.toFixed(3) + "</b></span>" +
              "<span><span class='k'>λ̂ = exp(截距)</span><b>" + Math.exp(ahat).toFixed(5) + "</b></span>";
      } else if (kind === "loglogistic") {
        txt = "<span><span class='k'>斜率 −κ̂</span><b>" + bhat.toFixed(3) + "</b></span>" +
              "<span><span class='k'>κ̂</span><b>" + (-bhat).toFixed(3) + "</b></span>" +
              "<span><span class='k'>θ̂ = −截距</span><b>" + (-ahat).toFixed(3) + "</b></span>";
      } else {
        txt = "<span><span class='k'>斜率 1/σ̂</span><b>" + bhat.toFixed(3) + "</b></span>" +
              "<span><span class='k'>σ̂</span><b>" + (1 / bhat).toFixed(3) + "</b></span>" +
              "<span><span class='k'>μ̂ = −截距/斜率</span><b>" + (-ahat / bhat).toFixed(3) + "</b></span>";
      }
      readout.innerHTML = txt +
        "<span><span class='k'>R²（线性）</span><b>" + r2.toFixed(4) + "</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>点 = KM 估计（只取事件时刻，去掉 S=0 与 S=1）；虚线 = 最小二乘。R² 只说明「像不像直线」，不说明模型对不对。</span>";
    }

    document.getElementById("lin-kind").addEventListener("change", function (e) {
      kind = e.target.value; draw();
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

- 三种变换的 $R^2$ 都在 0.97 以上——**这组数据区分不了三种分布**；
- Weibull 图给出的 $\hat\gamma\approx1.24$（与书中"斜率约 1.25"一致），但精确 MLE 是 1.676（5.4 节）。图形估计与 MLE 的差别来自：图形用的是 KM 点、未加权、且受少数点影响；
- 把图放大看两端：$\log t$ 最小的点（$t=10$）与最大的点（$t=107$）偏离直线最多。**尾部永远是最难拟合的部分**，而尾部恰恰是外推时最要紧的部分。

> **复算说明**：书中例 5.1 从图上读出"截距约 $-6.0$、斜率约 1.25"，我们按同样的 KM 点做最小二乘，得到截距 $-5.75$、斜率 $1.24$。截距的差别来自读图精度；斜率一致。书中据此得到 $\hat\lambda=\exp(-6.0)=0.002$，我们得到 $0.0032$——都只是粗略估计，正式估计见 5.4.2 节。

---

## 5.3 对单个样本拟合参数模型

### 5.3.1 含右删失的似然函数

若 $n$ 个生存时间都观测到确切值，似然就是 $\prod_i f(t_i)$。有删失时，**删失观测也提供信息**：知道某人在 $t^*$ 仍存活，贡献的是 $S(t^*)$ 而不是 $f(t^*)$。于是

$$
L=\prod_{j=1}^{r}f(t_j)\prod_{l=1}^{n-r}S(t_l^*) \tag{5.13}
$$

用示性变量 $\delta_i$ 统一写：

$$
L(\boldsymbol\theta)=\prod_{i=1}^{n}\{f(t_i)\}^{\delta_i}\{S(t_i)\}^{1-\delta_i} \tag{5.14}
$$

利用 $f=hS$，等价的"风险函数形式"是

$$
L=\prod_{i=1}^{n}\{h(t_i)\}^{\delta_i}S(t_i) \tag{5.15}
$$

> **为什么 (5.15) 更好用**：当 $f(t)$ 形式复杂时（对数正态、gamma），$h$ 与 $S$ 的组合往往比 $f$ 好写；而且 (5.15) 把"事件贡献风险、所有人贡献生存"这一结构显示得很清楚。Weibull 的 (5.46) 与 AFT 的 (5.74) 都从它出发。

### 5.3.2 独立删失假定在推导中的作用

把删失时间看成随机变量 $C_i$，观测到的是 $Y_i=\min(T_i,C_i)$。对删失观测：

$$
\mathrm P(Y_i=t,\delta_i=0)=\mathrm P(C_i=t,T_i\geqslant t)=f_{C_i}(t)S_{T_i}(t)
$$

对事件观测：

$$
\mathrm P(Y_i=t,\delta_i=1)=f_{T_i}(t)S_{C_i}(t)
$$

两式相乘再拆开：

$$
L=\prod_i f_{C_i}(t_i)^{1-\delta_i}S_{C_i}(t_i)^{\delta_i}\times\prod_i f_{T_i}(t_i)^{\delta_i}S_{T_i}(t_i)^{1-\delta_i}
$$

**第一个连乘只含删失分布，不含生存分布的参数**，可以当常数丢掉，剩下的正是 (5.14)。这一步用到的就是"$T_i$ 与 $C_i$ 独立"——没有它，$\mathrm P(C_i=t,T_i\geqslant t)$ 不能拆成两个边缘概率的乘积。

> **作者的观点**：Collett 还指出，固定时长的研究（到研究结束时未发生事件者被删失）得到的是同一个似然。所以"行政删失"与"随机删失"在似然层面没有区别，区别只在解释。

---

## 5.4 拟合指数模型与 Weibull 模型

### 5.4.1 指数分布：全部闭式

代入 $f=\lambda e^{-\lambda t}$、$S=e^{-\lambda t}$：

$$
L(\lambda)=\prod_i\lambda^{\delta_i}e^{-\lambda t_i}
\quad\Longrightarrow\quad
\log L(\lambda)=r\log\lambda-\lambda\sum_i t_i \tag{5.16}
$$

求导令零：

$$
\hat\lambda=\frac{r}{\sum_i t_i} \tag{5.17}
$$

**估计量 = 事件数 / 总随访时间**，也就是"每单位人时的发生率"。均值 $\mu=1/\lambda$ 的估计是"总随访时间 / 事件数"。

二阶导给出

$$
\mathrm{se}(\hat\lambda)=\hat\lambda/\sqrt r \tag{5.18}
$$

百分位数的估计与标准误：

$$
\hat t(p)=\frac{1}{\hat\lambda}\log\left(\frac{100}{100-p}\right) \tag{5.19}
$$

$$
\mathrm{se}\{\hat t(p)\}=\hat t(p)/\sqrt r \tag{5.22}
$$

置信区间要在**对数尺度**上构造，再取指数：

$$
\hat t(p)\exp\{\pm z_{\alpha/2}/\sqrt r\}
$$

> **为什么要取对数**：$\hat t(p)$ 恒正、分布右偏，直接用 $\hat t(p)\pm1.96\,\mathrm{se}$ 可能给出负的下限。对数变换后近似对称，取指数又保证下限为正。

**例 5.3（IUD）**：$r=9$，$\sum t_i=1046$，所以

$$
\hat\lambda=9/1046=0.0086,\quad \mathrm{se}=0.0086/\sqrt9=0.0029
$$

$$
\hat t(50)=\log 2/0.0086=80.56,\quad \mathrm{se}=80.56/3=26.85
$$

95% 置信区间 $80.56\exp\{\pm1.96/3\}=(41.9,\;154.8)$。第 90 百分位数 $\hat t(90)=\log 10/0.0086=267.6$。

> **复算说明**：书中写 $\hat\lambda=0.0086$、$\mathrm{se}=0.0029$、中位数 80.56 天、区间"42 到 155 天"、$\hat t(90)=267.61$。我们复算为 $\hat\lambda=0.008604$、$\mathrm{se}=0.002868$、中位数 80.559、区间 $(41.92,154.83)$、$\hat t(90)=267.61$。**逐项一致**（书中区间取整为整数天）。

### 5.4.2 Weibull 分布：$\hat\gamma$ 只能数值求解

似然为

$$
L(\lambda,\gamma)=\prod_i\{\lambda\gamma t_i^{\gamma-1}\}^{\delta_i}\exp(-\lambda t_i^{\gamma})
$$

对数似然

$$
\log L=r\log(\lambda\gamma)+(\gamma-1)\sum_i\delta_i\log t_i-\lambda\sum_i t_i^{\gamma}
$$

两个得分方程：

$$
\frac{r}{\hat\lambda}-\sum_i t_i^{\hat\gamma}=0 \tag{5.24}
$$

$$
\frac{r}{\hat\gamma}+\sum_i\delta_i\log t_i-\hat\lambda\sum_i t_i^{\hat\gamma}\log t_i=0 \tag{5.25}
$$

由 (5.24) 解出 $\hat\lambda=r/\sum t_i^{\hat\gamma}$ (5.26)，代回 (5.25)：

$$
\frac{r}{\hat\gamma}+\sum_i\delta_i\log t_i-\frac{r}{\sum_i t_i^{\hat\gamma}}\sum_i t_i^{\hat\gamma}\log t_i=0 \tag{5.27}
$$

这是 $\hat\gamma$ 的**非线性方程**，没有闭式解，只能迭代。实践中直接用 Newton–Raphson 同时求 $(\hat\lambda,\hat\gamma)$，其副产物是观测信息矩阵的逆，即方差–协方差矩阵。

**例 5.4（IUD）**：$\hat\lambda=0.000454$，$\hat\gamma=1.676$，$\mathrm{se}(\hat\lambda)=0.000965$，$\mathrm{se}(\hat\gamma)=0.460$。$\hat\gamma\pm1.96\,\mathrm{se}=(0.774,\;2.578)$ 包含 1，说明指数模型也说得过去。

$$
\hat t(50)=\left\{\frac{\log 2}{0.000454}\right\}^{1/1.676}=79.27,\qquad \mathrm{se}=15.795
$$

$$
\mathrm{se}\{\log\hat t(50)\}=15.795/79.27=0.199,\qquad
95\%\ \text{CI}=(53.6,\;117.1)
$$

> **复算说明**：我们用三种独立方法（对 $(\mu,\log\sigma)$ 做数值 Hessian 再作 delta 变换、在 $(\lambda,\gamma)$ 参数化下用数值 Hessian 求观测信息、`survreg` 的 `vcov`）复算，$\hat\lambda=0.0004541$、$\hat\gamma=1.6764$、$\mathrm{se}(\hat\gamma)=0.4604$、$\hat t(50)=79.27$、$\mathrm{se}=15.79$、区间 $(53.64,117.15)$，**与书中逐位吻合**。$\mathrm{se}(\hat\lambda)$ 我们得到 0.000943（delta）与 0.000938（观测信息），书中印作 0.000965——相差约 3%，属于参数化与观测/期望信息的选择差异；中位数及其区间不受影响。

> **与指数模型对比**：中位数几乎一样（80.6 vs 79.3），但标准误从 26.9 降到 15.8。**多用一个参数，换来的是精度**。这就是参数模型的核心交易。

### 5.4.3 Weibull 百分位数的标准误

要算 $\mathrm{se}\{\hat t(p)\}$，先算 $\log\hat t(p)$ 的方差。由 (5.28)

$$
\log\hat t(p)=\frac{1}{\hat\gamma}\left\{c_p-\log\hat\lambda\right\},\qquad
c_p=\log\log\left(\frac{100}{100-p}\right)
$$

对 $\hat\lambda$ 与 $\hat\gamma$ 求偏导：

$$
\frac{\partial\log\hat t(p)}{\partial\hat\lambda}=-\frac{1}{\hat\lambda\hat\gamma},\qquad
\frac{\partial\log\hat t(p)}{\partial\hat\gamma}=-\frac{c_p-\log\hat\lambda}{\hat\gamma^2}
$$

代入二元 delta 方法 (5.30)：

$$
\mathrm{var}\{\log\hat t(p)\}\approx
\frac{\mathrm{var}(\hat\lambda)}{\hat\lambda^2\hat\gamma^2}
+\frac{(c_p-\log\hat\lambda)^2}{\hat\gamma^4}\mathrm{var}(\hat\gamma)
+\frac{2(c_p-\log\hat\lambda)}{\hat\lambda\hat\gamma^3}\mathrm{cov}(\hat\lambda,\hat\gamma) \tag{5.31}
$$

再由 $\mathrm{var}\{\hat t(p)\}\approx\hat t(p)^2\mathrm{var}\{\log\hat t(p)\}$ (5.32)，开方得 (5.33)。

> **协方差项不能丢**：IUD 数据里 $\mathrm{corr}(\hat\lambda,\hat\gamma)=-0.987$，几乎完全负相关。丢掉协方差项会得到错误的（通常是偏大的）标准误。这不是技术细节——**参数估计之间的强相关是参数模型输出里最容易被忽视的信息**。

> **指数是特例**：令 $\gamma=1$，式 (5.33) 退化为 $\hat t(p)\,\mathrm{se}(\hat\lambda)/\hat\lambda=\hat t(p)/\sqrt r$，与 (5.22) 一致。这是一个很好的自检。

> **交互图 5.3**（见下）把 IUD 的指数与 Weibull 拟合放在一起，并给出百分位数与标准误的对照。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.3　IUD：指数与 Weibull 拟合的生存函数</p>
    <p class="viz-sub">粗线 = Weibull MLE，细虚线 = 指数 MLE，阶梯 = Kaplan–Meier。拖动百分位滑块，比较两种模型对 $t(p)$ 的估计与精度。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="pct-p">百分位数 p</label>
        <input type="range" id="pct-p" min="10" max="95" step="5" value="50">
        <output id="pct-p-val">50</output>
      </div>
      <div class="ctl" style="flex-direction:row;gap:8px;align-items:flex-end">
        <button class="btn on" data-km>显示 KM</button>
      </div>
    </div>
    <div id="iud-chart"></div>
    <div class="viz-readout" id="iud-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("iud-chart");
    if (!host) return;
    var readout = document.getElementById("iud-readout");
    var rows = window.SurvData.iud;
    var pct = 50, showKM = true;

    var r = rows.reduce(function (s, x) { return s + x[1]; }, 0);
    var Ttot = rows.reduce(function (s, x) { return s + x[0]; }, 0);
    var lamE = r / Ttot;

    var wf = window.Surv.aftFit(rows.map(function (x) { return { time: x[0], status: x[1] }; }), [], { dist: "weibull" });
    var lamW = wf.lambda, gamW = wf.gamma;

    function draw() {
      var ptsE = [], ptsW = [];
      for (var i = 1; i <= 240; i++) {
        var t = i * 0.5;
        ptsE.push([t, Math.exp(-lamE * t)]);
        ptsW.push([t, Math.exp(-lamW * Math.pow(t, gamW))]);
      }
      var km = window.Surv.km(rows.map(function (x) { return x[0]; }), rows.map(function (x) { return x[1]; }));
      var kmPts = [[0, 1]];
      km.steps.forEach(function (s) { kmPts.push([s.t, s.S]); });
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 320, margin: { top: 22, right: 28, bottom: 48, left: 62 },
        xDomain: [0, 120], yDomain: [0, 1], xTicks: 6, yTicks: 5,
        xLabel: "t（天）", yLabel: "S(t)",
      });
      c.setScales([0, 120], [0, 1]).axes();
      if (showKM) c.step(kmPts, { color: "var(--ink-3)", width: 1.6, dash: "3 3" });
      c.line(ptsE, { color: "var(--series-2)", width: 1.8, dash: "6 4" });
      c.line(ptsW, { color: "var(--series-1)", width: 2.4 });
      // 百分位数标记
      var u = 1 - pct / 100;
      var tE = Math.log(1 / u) / lamE;
      var tW = Math.pow(Math.log(1 / u) / lamW, 1 / gamW);
      c.hline(u, { color: "var(--line-strong)", dash: "2 4" });
      c.vline(Math.min(tE, 119), { color: "var(--series-2)", dash: "4 4" });
      c.vline(Math.min(tW, 119), { color: "var(--series-1)", dash: "4 4" });
      c.dots([[Math.min(tE, 119), u], [Math.min(tW, 119), u]], { color: "var(--ink-2)", r: 3.4 });

      var seE = tE / Math.sqrt(r);
      // Weibull 百分位数 SE：用 MLE 的 vcov（已含 mu, log sigma）
      var V = wf.vcov;
      var cp = Math.log(Math.log(1 / u));
      var sig = wf.sigma;
      var vlog = V[0][0] + Math.pow(sig * cp, 2) * V[1][1] + 2 * sig * cp * V[0][1];
      var seW = tW * Math.sqrt(Math.max(0, vlog));

      readout.innerHTML =
        "<span><span class='k'>指数 t̂(p)</span><b>" + tE.toFixed(2) + "</b></span>" +
        "<span><span class='k'>指数 se</span><b>" + seE.toFixed(2) + "</b></span>" +
        "<span><span class='k'>Weibull t̂(p)</span><b>" + tW.toFixed(2) + "</b></span>" +
        "<span><span class='k'>Weibull se</span><b>" + seW.toFixed(2) + "</b></span>" +
        "<span><span class='k'>se 之比</span><b>" + (seE / seW).toFixed(2) + "×</b></span>" +
        "<span><span class='k'>γ̂</span><b>" + gamW.toFixed(3) + "</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        (pct < 25
          ? "p=10 时 Weibull 的 se 反而更大：它把 26 天这个远早于数据密集区的时间点当成形状约束，付出了代价。参数模型不是无条件更准。"
          : (pct >= 75
            ? "p≥75 后指数模型的 se 迅速膨胀（se 与 t̂(p) 成正比），Weibull 的 se 只有它的一半。但两个模型对 t̂(p) 本身的估计差了 65%——精度高不等于估得对。"
            : "p=50 时两种模型给出的时间几乎相同（80.6 vs 79.3），Weibull 的 se 小 1.7 倍。这是参数模型在数据中心区域最典型的收益。")) +
        "</span>";
    }

    document.getElementById("pct-p").addEventListener("input", function (e) {
      pct = +e.target.value;
      document.getElementById("pct-p-val").textContent = pct;
      draw();
    });
    document.querySelectorAll("[data-km]").forEach(function (b) {
      b.addEventListener("click", function () {
        showKM = !showKM; b.classList.toggle("on", showKM); draw();
      });
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (function () {
    // survival.js 的 dist 表与 aftFit 都用同一套分布；这里只等 DOM 就绪
    if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
    else init();
  })();
})();
</script>
```

**观察要点**：

- 把 $p$ 拖到 50：两条曲线在 $S=0.5$ 处给出的时间几乎相同（80.6 vs 79.3），但 Weibull 的标准误小 1.7 倍；
- 把 $p$ 拖到 90：指数给出 267.6，Weibull 给出 162.2。**两个模型对尾部的看法差 65%**，而数据本身根本区分不了它们。这是参数模型最危险的地方：**外推的自信来自假定，不来自数据**；
- 把 $p$ 拖到 10：方向反过来——指数 12.2 天、Weibull 25.8 天，Weibull 的 se 还更大。**"参数模型更精确"不是无条件成立的**，它在分布假定的支撑区之外也可能更差；
- KM 阶梯在 $t>107$ 之后没有信息（最后一个观测是删失），任何曲线在那之后的形状都是模型说了算。

> **复算说明**：图中 Weibull 的 se 由 `aftFit` 返回的 $(\mu,\log\sigma)$ 协方差矩阵经 delta 变换得到；对 $p=50$ 给出 15.79，对 $p=90$ 给出 43.94，与 R 的复算一致（书中第 90 百分位数写 162.23、区间 $95.41$–$275.84$，我们复算为 162.23 与 $(95.41,275.84)$）。

---

## 5.5 用于两组比较的 Weibull 模型

### 5.5.1 探索性分析：平行 ⟺ 比例风险

两组比较的比例风险模型：

$$
h_i(t)=e^{\beta x_i}h_0(t),\qquad x_i=\begin{cases}0,&\text{第一组}\\1,&\text{第二组}\end{cases} \tag{5.35}
$$

若第一组服从 $W(\lambda,\gamma)$，则第二组服从 $W(\psi\lambda,\gamma)$，其中 $\psi=e^\beta$。**形状参数相同，尺度参数乘以 $\psi$**——这就是 Weibull 的比例风险性质。

取对数累积风险：

$$
\log\{-\log S_0(t)\}=\log\lambda+\gamma\log t
$$

$$
\log\{-\log S_1(t)\}=\log(\psi\lambda)+\gamma\log t=\log\psi+\log\lambda+\gamma\log t
$$

两式**斜率相同、截距相差 $\log\psi$**。所以：

- 两条直线平行 $\Rightarrow$ 比例风险 + Weibull 都成立；
- 直线但斜率不同 $\Rightarrow$ 形状参数不同，风险不成比例；
- 弯曲 $\Rightarrow$ Weibull 不合适（但可能 Cox 仍可用）。

**例 5.5（乳腺癌）**：两组曲线"相当平直"、斜率"非常接近"，纵向距离约 1.0，所以 $\hat\psi\approx e^{1.0}=2.72$。

> **复算说明**：我们对两组 KM 分别做 $\log\{-\log\hat S\}$ 对 $\log t$ 的回归，斜率分别为 0.977 与 1.067（相差 0.09）；由于斜率不完全相同，两线的纵向距离随时间从约 0.99 缓慢变到 1.15（$t$ 从 23 到 143 天），对应 $\hat\psi$ 在 2.7–3.2 之间。书中"约 1.0"是目测的粗估。正式估计 $\hat\psi=2.55$（Weibull）或 2.59（指数）比图形值低，因为拟合利用了"斜率相同"这一约束，而图形拟合没有。

> **交互图 5.4**（见下）画乳腺癌两组对数累积风险图，可切换"按组"与"合并斜率"两种拟合。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.4　乳腺癌：两组对数累积风险图</p>
    <p class="viz-sub">点 = 各组 KM 估计；虚线 = 强制相同斜率的拟合。取消勾选后改为各组分别拟合（实线）。两线纵向距离即 $\log\hat\psi$。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;gap:8px;align-items:flex-end">
        <button class="btn on" data-pool>强制平行</button>
      </div>
    </div>
    <div id="lc-chart"></div>
    <div class="viz-readout" id="lc-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("lc-chart");
    if (!host) return;
    var readout = document.getElementById("lc-readout");
    var pool = true;
    var D = window.SurvData.breast;
    var groups = [
      { name: "染色阴性", rows: D.negative, color: "var(--series-1)" },
      { name: "染色阳性", rows: D.positive, color: "var(--series-2)" },
    ];

    function ptsOf(rows) {
      var km = window.Surv.km(rows.map(function (r) { return r[0]; }), rows.map(function (r) { return r[1]; }));
      var out = [];
      km.steps.forEach(function (s) {
        if (s.d > 0 && s.S > 0 && s.S < 1) out.push([Math.log(s.t), Math.log(-Math.log(s.S))]);
      });
      return out;
    }

    function fitLine(pts) {
      var n = pts.length, sx = 0, sy = 0, sxx = 0, sxy = 0;
      pts.forEach(function (p) { sx += p[0]; sy += p[1]; sxx += p[0] * p[0]; sxy += p[0] * p[1]; });
      var b = (n * sxy - sx * sy) / (n * sxx - sx * sx);
      var a = (sy - b * sx) / n;
      return { a: a, b: b };
    }

    function draw() {
      var series = groups.map(function (g) { return { g: g, pts: ptsOf(g.rows) }; });
      var all = series.reduce(function (s, x) { return s.concat(x.pts); }, []);
      var x0 = Math.min.apply(null, all.map(function (p) { return p[0]; })) - 0.2;
      var x1 = Math.max.apply(null, all.map(function (p) { return p[0]; })) + 0.2;
      var yAll = all.map(function (p) { return p[1]; });
      var y0 = Math.min.apply(null, yAll), y1 = Math.max.apply(null, yAll);
      var padY = (y1 - y0) * 0.10; y0 -= padY; y1 += padY;

      // 合并斜率：以组为哑变量、共享斜率的最小二乘
      var fits = series.map(function (s) { return fitLine(s.pts); });
      var bPool = 0, denom = 0;
      series.forEach(function (s) {
        var mx = s.pts.reduce(function (a, p) { return a + p[0]; }, 0) / s.pts.length;
        var my = s.pts.reduce(function (a, p) { return a + p[1]; }, 0) / s.pts.length;
        s.pts.forEach(function (p) { bPool += (p[0] - mx) * (p[1] - my); denom += (p[0] - mx) * (p[0] - mx); });
      });
      bPool /= denom;
      var aPool = series.map(function (s) {
        var mx = s.pts.reduce(function (a, p) { return a + p[0]; }, 0) / s.pts.length;
        var my = s.pts.reduce(function (a, p) { return a + p[1]; }, 0) / s.pts.length;
        return my - bPool * mx;
      });

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 330, margin: { top: 22, right: 28, bottom: 48, left: 66 },
        xDomain: [x0, x1], yDomain: [y0, y1], xTicks: 5, yTicks: 5,
        xLabel: "log t", yLabel: "log(−log S)",
      });
      c.setScales([x0, x1], [y0, y1]).axes();
      series.forEach(function (s, k) {
        var a = pool ? aPool[k] : fits[k].a;
        var b = pool ? bPool : fits[k].b;
        var xa = Math.min.apply(null, s.pts.map(function (p) { return p[0]; }));
        var xb = Math.max.apply(null, s.pts.map(function (p) { return p[0]; }));
        c.line([[xa, a + b * xa], [xb, a + b * xb]],
               { color: s.g.color, width: 2, dash: pool ? "7 5" : null });
        c.dots(s.pts, { color: s.g.color, r: 3.8 });
      });
      var gap = aPool[1] - aPool[0];
      readout.innerHTML =
        "<span><span class='k'>斜率（合并）</span><b>" + bPool.toFixed(3) + "</b></span>" +
        "<span><span class='k'>斜率（分组）</span><b>" + fits[0].b.toFixed(3) + " / " + fits[1].b.toFixed(3) + "</b></span>" +
        "<span><span class='k'>截距差 log ψ̂</span><b>" + gap.toFixed(3) + "</b></span>" +
        "<span><span class='k'>ψ̂</span><b>" + Math.exp(gap).toFixed(2) + "</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>斜率越接近，比例风险越可信；截距差给出风险比。合并斜率后 ψ̂ 比分别拟合更稳定。</span>";
    }

    document.querySelectorAll("[data-pool]").forEach(function (b) {
      b.addEventListener("click", function () {
        pool = !pool; b.classList.toggle("on", pool); draw();
      });
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 5.5.2 模型拟合：指数两组的闭式解

设第一组 $n_1$ 人、$r_1$ 次事件、总时间 $T_1$；第二组 $n_2,r_2,T_2$。似然为

$$
\log L=(r_1+r_2)\log\lambda+r_2\log\psi-\lambda(T_1+\psi T_2)
$$

两个得分方程给出

$$
\hat\psi=\frac{r_2T_1}{r_1T_2},\qquad \hat\lambda=\frac{r_1}{T_1} \tag{5.38}
$$

$\hat\psi$ 是两组**平均生存时间之比**，$\hat\lambda$ 是第一组平均生存时间的倒数。标准误

$$
\mathrm{se}(\hat\psi)=\hat\psi\sqrt{\frac{r_1+r_2}{r_1r_2}},\qquad
\mathrm{se}(\log\hat\psi)=\sqrt{\frac{r_1+r_2}{r_1r_2}} \tag{5.39–5.40}
$$

**例 5.6（乳腺癌）**：$r_1=5$，$r_2=21$，$T_1=1652$，$T_2=2679$，

$$
\hat\psi=\frac{21\times1652}{5\times2679}=2.59,\qquad
\mathrm{se}(\hat\psi)=2.59\sqrt{\frac{26}{105}}=1.289
$$

$\mathrm{se}(\log\hat\psi)=0.498$，95% 区间 $(e^{-0.024},e^{1.927})=(0.98,\;6.87)$，**刚好包含 1**，与第 2 章 log-rank 的 $P=0.061$ 一致。

> **复算说明**：我们复算 $\hat\psi=2.5899$、$\mathrm{se}=1.2888$、$\mathrm{se}(\log\hat\psi)=0.4976$、区间 $(0.977,6.869)$，与书中 2.59、1.289、0.498、$(0.98,6.87)$ 一致。

> **注意置信区间的构造**：书中用 $\log\hat\psi\pm1.96\,\mathrm{se}(\log\hat\psi)$ 再取指数。不要用 $\hat\psi\pm1.96\,\mathrm{se}(\hat\psi)$——后者会给出负数下限。这与 5.4.1 节的道理相同。

---

## 5.6 Weibull 比例风险模型

### 5.6.1 一般形式与似然

$$
h_i(t)=\exp(\boldsymbol\beta'\boldsymbol x_i)\lambda\gamma t^{\gamma-1} \tag{5.42}
$$

$$
S_i(t)=\exp\{-\exp(\boldsymbol\beta'\boldsymbol x_i)\lambda t^{\gamma}\} \tag{5.43}
$$

解释变量的作用是**改变尺度参数**：第 $i$ 个个体服从 $W(\lambda e^{\boldsymbol\beta'\boldsymbol x_i},\gamma)$，形状参数不变。

对数似然（式 5.46）：

$$
\ell=\sum_i\left[\delta_i\{\boldsymbol\beta'\boldsymbol x_i+\log(\lambda\gamma)+\gamma\log t_i\}-\lambda e^{\boldsymbol\beta'\boldsymbol x_i}t_i^{\gamma}\right] \tag{5.46}
$$

> **关键的记账问题**：式 (5.45) 的完整对数似然比 (5.46) 多一项 $-\sum_i\delta_i\log t_i$。这一项不含未知参数，**不影响估计**，但**影响 $-2\log\hat L$ 的绝对值**。书中所有 $-2\log\hat L$ 都用 (5.46)，所以与某些软件（用完整似然）相差
> $$2\sum_i\delta_i\log t_i$$
> 在肾上腺样瘤数据里这个差是 197.93，在卵巢癌数据里是 136.37。比较嵌套模型时差值抵消，所以**似然比检验不受影响**；但把书中的 $-2\log\hat L$ 与软件输出直接对数字，会一头雾水。
>
> **一处原书数字勘误（我们的核验）**：原书在表 5.2 之后说“本例中该量为 136.3733”。但用表 3.6 的 36 个生存时间直接计算，肾上腺样瘤数据的 $2\sum\delta_i\log t_i=197.9262$，而 136.3733 是**卵巢癌数据**（表 5.6，26 例）的值。证据是自洽性：肾上腺样瘤的 `survreg` 完整对数似然给出 $-2\log L=302.8116$，减去 197.9262 得 104.8854，正是表 5.2 的 104.886；若减去 136.3733 则得 166.438，与书中自己的表 5.2 不符。所以这句话里的常数应为 197.93，书中的 136.37 应是从后文卵巢癌例子误植。**本讲义采用 197.93**，并在 `code/chapter-05.R` 里用两种数据分别复算过这两个常数。

### 5.6.2 百分位数的标准误：矩阵形式

$$
\log\hat t(p)=\frac{1}{\hat\gamma}\left(c_p-\log\hat\lambda-\hat{\boldsymbol\beta}'\boldsymbol x_i\right) \tag{5.49}
$$

对 $k=p+2$ 个参数用一般的 delta 方法：

$$
\mathrm{var}\{g(\hat{\boldsymbol\theta})\}\approx\boldsymbol d(\hat{\boldsymbol\theta})'\mathrm{var}(\hat{\boldsymbol\theta})\boldsymbol d(\hat{\boldsymbol\theta}) \tag{5.50}
$$

其中 $\boldsymbol d$ 是 $g$ 对各参数的梯度。对 $\log\hat t(p)$：

$$
\frac{\partial}{\partial\hat\lambda}=-\frac{1}{\hat\lambda\hat\gamma},\qquad
\frac{\partial}{\partial\hat\gamma}=-\frac{c_p-\log\hat\lambda-\hat{\boldsymbol\beta}'\boldsymbol x_i}{\hat\gamma^2},\qquad
\frac{\partial}{\partial\hat\beta_j}=-\frac{x_{ji}}{\hat\gamma}
$$

把梯度写成 $-\hat\gamma^{-1}\boldsymbol d_0$，则

$$
\mathrm{se}\{\log\hat t(p)\}=\hat\gamma^{-1}\sqrt{\boldsymbol d_0'\boldsymbol V\boldsymbol d_0} \tag{5.51}
$$

$$
\mathrm{se}\{\hat t(p)\}=\hat t(p)\,\mathrm{se}\{\log\hat t(p)\} \tag{5.52}
$$

> **空模型自检**：不含解释变量时 (5.52) 应退化为 (5.33)。这是一个必须通过的数值检验——如果你的实现过不了这一关，梯度或协方差矩阵一定有一处错了。

### 5.6.3 对数线性形式：同一模型的另一套参数

多数软件（包括 R 的 `survreg`）用的是

$$
h_i(t)=\frac{1}{\sigma t}\exp\left(\frac{\log t-\mu-\boldsymbol\alpha'\boldsymbol x_i}{\sigma}\right)
$$

两套参数的换算：

$$
\lambda=e^{-\mu/\sigma},\qquad \gamma=\sigma^{-1},\qquad \beta_j=-\alpha_j/\sigma \tag{5.53}
$$

**为什么软件偏爱对数线性形式**：它就是 $\log T=\mu+\boldsymbol\alpha'\boldsymbol x+\sigma\epsilon$，与线性回归同构，数值上更稳定，而且 $\alpha_j$ 直接是"时间比"的对数（5.11 节）。

**代价**：软件只给 $\hat\alpha$ 的标准误，$\hat\beta$ 的标准误要自己算。由 delta 方法：

$$
\mathrm{var}\left(-\frac{\hat\alpha}{\hat\sigma}\right)\approx
\frac{1}{\hat\sigma^4}\left\{\hat\sigma^2\mathrm{var}(\hat\alpha)+\hat\alpha^2\mathrm{var}(\hat\sigma)-2\hat\alpha\hat\sigma\mathrm{cov}(\hat\alpha,\hat\sigma)\right\} \tag{5.55}
$$

**例 5.8（乳腺癌）**：$\hat\alpha=-0.9967$，$\hat\mu=5.8544$，$\hat\sigma=1.0668$，$\mathrm{se}(\hat\alpha)=0.5441$，$\mathrm{se}(\hat\sigma)=0.1786$，$\mathrm{cov}(\hat\alpha,\hat\sigma)=-0.0213$。代入 (5.55)：

$$
\mathrm{var}(\hat\beta)\approx0.2498,\qquad \mathrm{se}(\hat\beta)=0.4998
$$

> **复算说明**：用 `survreg` 的完整 `vcov`（含 $\log\sigma$ 的参数化）做 delta 变换，我们得到 $\mathrm{se}(\hat\beta)=0.4996$，与书中 0.4998 一致。注意 $\mathrm{cov}(\hat\alpha,\hat\sigma)$ 在默认输出里**不显示**，必须从 `vcov()` 取——这是用软件时最常见的漏项。

### 5.6.4 探索性分析：忽略因子的陷阱

例 5.9 是本章最重要的教学例子。37 名患者按两个二水平因子 A、B 分类：

- 按 **A** 分组（忽略 B）：两条线平行、笔直——"Weibull + 比例风险都成立"；
- 按 **B** 分组（忽略 A）：两条线**相交**——"风险不成比例"；
- 按 **A×B** 四组：四条线平行——"比例风险成立"。

三个结论互相矛盾。原因：**A 与 B 之间存在交互**，忽略任一因子都会把交互效应混入主效应。

> **作者的观点**：Collett 由此提出一条实用警告——对数累积风险图在"少数死亡时间分散在相对较多的组"时无法估计每组的生存函数；而为了避免这个问题去忽略因子，得到的图"可能极具误导性"。他的建议是：能分到最细就分到最细；分不动时，改用 Cox 模型估计基线风险，再与 Weibull 基线比较（5.6.4 节末）。

> **交互图 5.5**（见下）复现例 5.9 的三张图。切换分组方式，亲眼看到"平行—相交—平行"的翻转。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.5　例 5.9：同一份数据，三种分组，三种结论</p>
    <p class="viz-sub">37 名患者，因子 A、B 各两水平。切换分组方式，观察对数累积风险图的斜率与平行性。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:220px">
        <label for="grp-mode">分组方式</label>
        <select id="grp-mode">
          <option value="A">按 A 分组（忽略 B）</option>
          <option value="B">按 B 分组（忽略 A）</option>
          <option value="AB" selected>按 A×B 四组</option>
        </select>
      </div>
    </div>
    <div id="art-chart"></div>
    <div class="viz-readout" id="art-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("art-chart");
    if (!host) return;
    var readout = document.getElementById("art-readout");
    var mode = "AB";
    var rows = window.SurvData.artificial;

    function groups() {
      if (mode === "A") {
        return [
          { name: "A=1", rows: rows.filter(function (r) { return r.A === 1; }), color: "var(--series-1)" },
          { name: "A=2", rows: rows.filter(function (r) { return r.A === 2; }), color: "var(--series-2)" },
        ];
      }
      if (mode === "B") {
        return [
          { name: "B=1", rows: rows.filter(function (r) { return r.B === 1; }), color: "var(--series-1)" },
          { name: "B=2", rows: rows.filter(function (r) { return r.B === 2; }), color: "var(--series-2)" },
        ];
      }
      return [
        { name: "A=1,B=1", rows: rows.filter(function (r) { return r.A === 1 && r.B === 1; }), color: "var(--series-1)" },
        { name: "A=1,B=2", rows: rows.filter(function (r) { return r.A === 1 && r.B === 2; }), color: "var(--series-2)" },
        { name: "A=2,B=1", rows: rows.filter(function (r) { return r.A === 2 && r.B === 1; }), color: "var(--series-3)" },
        { name: "A=2,B=2", rows: rows.filter(function (r) { return r.A === 2 && r.B === 2; }), color: "var(--series-4)" },
      ];
    }

    function ptsOf(rows) {
      var km = window.Surv.km(rows.map(function (r) { return r.time; }), rows.map(function (r) { return r.status; }));
      var out = [];
      km.steps.forEach(function (s) {
        if (s.d > 0 && s.S > 0 && s.S < 1) out.push([Math.log(s.t), Math.log(-Math.log(s.S))]);
      });
      return out;
    }

    function slope(pts) {
      var n = pts.length, sx = 0, sy = 0, sxx = 0, sxy = 0;
      pts.forEach(function (p) { sx += p[0]; sy += p[1]; sxx += p[0] * p[0]; sxy += p[0] * p[1]; });
      return (n * sxy - sx * sy) / (n * sxx - sx * sx);
    }

    function draw() {
      var gs = groups().map(function (g) { return { g: g, pts: ptsOf(g.rows) }; });
      var all = gs.reduce(function (s, x) { return s.concat(x.pts); }, []);
      var x0 = Math.min.apply(null, all.map(function (p) { return p[0]; })) - 0.2;
      var x1 = Math.max.apply(null, all.map(function (p) { return p[0]; })) + 0.2;
      // 纵轴按数据点范围定；拟合线只在本组数据区间内绘制，不会再溢出
      var yAll = all.map(function (p) { return p[1]; });
      var y0 = Math.min.apply(null, yAll), y1 = Math.max.apply(null, yAll);
      var pad = (y1 - y0) * 0.10; y0 -= pad; y1 += pad;
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 330, margin: { top: 22, right: 28, bottom: 48, left: 66 },
        xDomain: [x0, x1], yDomain: [y0, y1], xTicks: 5, yTicks: 5,
        xLabel: "log t", yLabel: "log(−log S)",
      });
      c.setScales([x0, x1], [y0, y1]).axes();
      var slopes = [], lines = [];
      gs.forEach(function (s) {
        var pts = s.pts;
        var n = pts.length, sx = 0, sy = 0, sxx = 0, sxy = 0;
        pts.forEach(function (p) { sx += p[0]; sy += p[1]; sxx += p[0] * p[0]; sxy += p[0] * p[1]; });
        var b = (n * sxy - sx * sy) / (n * sxx - sx * sx);
        var a = (sy - b * sx) / n;
        slopes.push(b);
        lines.push({ a: a, b: b });
        // 拟合线只画在该组数据覆盖的 log t 区间内；外推到数据之外会把纵轴撑爆，
        // 也会让人误以为模型在那个区间有信息。
        var xa = Math.min.apply(null, pts.map(function (p) { return p[0]; }));
        var xb = Math.max.apply(null, pts.map(function (p) { return p[0]; }));
        c.line([[xa, a + b * xa], [xb, a + b * xb]], { color: s.g.color, width: 1.9, dash: "6 4" });
        c.dots(pts, { color: s.g.color, r: 3.6 });
      });
      var spread = Math.max.apply(null, slopes) - Math.min.apply(null, slopes);
      // 更可靠的判据：两条拟合线是否在绘图范围内相交
      var crosses = 0, crossAt = [];
      for (var i = 0; i < lines.length; i++) {
        for (var j = i + 1; j < lines.length; j++) {
          var xc = (lines[j].a - lines[i].a) / (lines[i].b - lines[j].b);
          if (isFinite(xc) && xc > x0 && xc < x1) { crosses++; crossAt.push(Math.exp(xc)); }
        }
      }
      var verdict = crosses === 0
        ? "无交点 → 平行 → 比例风险成立"
        : "有 " + crosses + " 对线相交 → 比例风险不成立";
      readout.innerHTML =
        "<span><span class='k'>各组斜率</span><b>" + slopes.map(function (v) { return v.toFixed(2); }).join(" / ") + "</b></span>" +
        "<span><span class='k'>极差</span><b>" + spread.toFixed(2) + "</b></span>" +
        "<span><span class='k'>图内交点</span><b>" + (crosses ? crosses + " 处（t≈" + crossAt.map(function (v) { return v.toFixed(0); }).join(", ") + "）" : "无") + "</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>" + verdict + "。同一份数据在 A、B、A×B 三种分组下结论不同，因为 A 与 B 有交互。</span>";
    }

    document.getElementById("grp-mode").addEventListener("change", function (e) {
      mode = e.target.value; draw();
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

- 选 **按 A**：两条线几乎平行（斜率 1.47 与 1.44），看起来"完美"；
- 选 **按 B**：两条线明显相交（斜率 1.68 与 0.77），看起来"比例风险彻底失败"；
- 选 **A×B**：四条线又平行了（1.92 / 1.50 / 1.58 / 1.64，极差 0.42 主要由 A=1,B=1 这一组的小样本波动造成；四条拟合线在绘图范围内两两不相交）。
- 这个例子说明：**图不会说谎，但会回答你没问的问题**。你必须先想清楚"哪一层是真正的分层变量"。

---

## 5.7 比较不同的 Weibull 比例风险模型

嵌套模型用 $-2\log\hat L$ 之差作似然比检验，自由度是参数个数之差。与第 3 章完全一样，只是把偏似然换成了全似然。

**例 5.10（肾上腺样瘤）**：五个模型

| 模型 | 项 | $-2\log\hat L$（式 5.46） |
|---|---|---|
| (1) | 空模型 | 104.886 |
| (2) | $\alpha_j$（年龄组） | 96.400 |
| (3) | $\nu_k$（肾切除） | 94.384 |
| (4) | $\alpha_j+\nu_k$ | 87.758 |
| (5) | $\alpha_j+\nu_k+(\alpha\nu)_{jk}$ | 83.064 |

交互项：$87.758-83.064=4.69$，$\mathrm{df}=2$，$P=0.096$——**10% 水平边缘显著**。作为对比，同一数据的 Cox 模型交互项 $P=0.220$。**同一个交互，参数模型比 Cox 模型"看到"得更多**，因为前者借用了 Weibull 形状的假定，效率更高。

含交互模型的参数估计（表 5.3）：

| 参数 | 估计 | 含义 |
|---|---|---|
| $\alpha_2$ | $-0.085$ | 60–70 岁 vs <60（未切除） |
| $\alpha_3$ | $0.115$ | >70 vs <60（未切除） |
| $\nu_2$ | $-2.436$ | 切除 vs 未切除（<60） |
| $(\alpha\nu)_{22}$ | $0.121$ | 60–70 的交互 |
| $(\alpha\nu)_{32}$ | $2.538$ | >70 的交互 |

风险比表（表 5.4）与中位生存时间表（表 5.5）：

| 年龄组 | 未切除 HR | 切除 HR | 未切除中位 | 切除中位 |
|---|---|---|---|---|
| <60 | 1.00 | 0.09 | 10.21 | 48.94 |
| 60–70 | 0.92 | 0.09 | 10.78 | 47.81 |
| >70 | 1.12 | 1.24 | 9.48 | 8.87 |

解读：肾切除对最年轻两组把风险降到约 1/11、中位生存延长到约 4.8 倍；对 >70 组几乎没有影响（HR 1.24，中位 9.48 → 8.87）。

> **复算说明**：我们用 `survreg` 复算五个模型的 $-2\log\hat L$（式 5.46 口径）为 104.885 / 96.400 / 94.384 / 87.758 / 83.064，与书中完全一致；$\hat\lambda=0.0188$、$\hat\gamma=1.5538$；表 5.4 的六个 HR 为 1.000 / 0.0875 / 0.9184 / 0.0908 / 1.122 / 1.2428（书中 1.00 / 0.09 / 0.92 / 0.09 / 1.12 / 1.24）；表 5.5 的六个中位数为 10.21 / 48.94 / 10.78 / 47.82 / 9.48 / 8.87（书中 47.81，差 0.01 来自舍入）。**逐项吻合。**

> **作者的警告**：Collett 在例 5.10 末尾特别提醒，某些组合（尤其是未切除组）的估计只基于很少的生存时间，标准误很大。**表 5.4 与 5.5 的精确数字不应被当作可靠的临床结论**，它们的作用是展示交互的解释方式。

---

## 5.8 Gompertz 比例风险模型

$$
h_i(t)=\exp(\boldsymbol\beta'\boldsymbol x_i)\lambda e^{\theta t}
$$

Gompertz 也有比例风险性质：$\psi h_0(t)=\psi\lambda e^{\theta t}$ 仍是 Gompertz，形状参数 $\theta$ 不变。

**例 5.12（卵巢癌）**：在含 Age 的模型上加 Treat，

$$
\hat h_i(t)=\exp\{0.122\,\mathrm{Age}_i-0.848\,\mathrm{Treat}_i\}\hat\lambda\exp(\hat\theta t)
$$

$\hat\lambda=1.706\times10^{-6}$，$\hat\theta=0.00138$。$-2\log\hat L$ 减少 1.686（$P=0.184$），HR $=e^{0.848}=2.34$——比 Weibull 的 2.78 更小、更不显著。

> **复算说明**：我们复算 Gompertz 的 $\hat\beta=(0.1217,-0.8497)$、$\hat\lambda=1.764\times10^{-6}$、$\hat\theta=0.001368$，$-2\log\hat L$ 从 182.83 降到 181.14（差 1.686），与书中 $(0.122,-0.848)$、$1.706\times10^{-6}$、$0.00138$、1.686 一致。

> **为什么同一个治疗效应在两个模型下差这么多**：因为"治疗效应"在两个模型里的含义不同。Weibull 假定风险按 $t^{\gamma-1}$ 变化，Gompertz 假定按 $e^{\theta t}$ 变化；基线形状不同，$\beta$ 的最优值自然不同。**这不是矛盾，是模型依赖**。报告时必须写清用的是哪个模型。

---

## 5.9 模型选择：Cox 还是 Weibull

Collett 给出三条实用准则：

1. **看基线风险的形状**：拟合 Cox，估计 $\hat H_0(t)$。若它单调且接近 $t^\gamma$，Weibull 是更简洁的概括；若形状不规则，Cox 更安全。
2. **看标准误**：若 Weibull 的 $\mathrm{se}(\hat\beta)$ 明显小于 Cox，从效率角度选 Weibull；若相近，选 Cox（假定更少）。
3. **看样本量**：除非死亡时间很多，否则很难在两者之间作出统计上可信的区分。

> **作者的观点**：Collett 说得很直白——"只有在例外情形下，模型核查的诊断手段才会为两个模型中某一个更可取提供令人信服的证据"。这与很多教科书"用残差检验选模型"的乐观态度不同。他的立场是：**当拟合优度差不多时，按效率和假定的可接受性来选，而不是假装数据能告诉你答案。**

> **教学补充**：一个可以操作的流程——
> 1. 拟合 Cox 与 Weibull，比较 $\hat\beta$ 与 $\mathrm{se}$；
> 2. 画 $\log\{-\log\hat S_0^{\text{Cox}}(t)\}$ 对 $\log t$（用 Cox 基线），看是否直线；
> 3. 若直线且 $\mathrm{se}$ 明显更小，用 Weibull；否则 Cox；
> 4. 无论选哪个，都在报告里写明另一个模型的结果作为敏感性分析。

> **一个反例，值得记住**：乳腺癌数据（45 人、26 次死亡）里，
> Cox 的 $\mathrm{se}(\hat\beta)=0.501$，Weibull 的 $\mathrm{se}(\hat\beta)=0.510$——
> **参数模型反而更差**。原因：多估一个形状参数 $\gamma$ 的代价，超过了
> Weibull 假定带来的效率收益。同一章的卵巢癌数据里方向相反
> （0.046 vs 0.036, 0.633 vs 0.619），因为那里的样本与分布更匹配。
> 所以"参数模型更有效"是一个**条件命题**，不是定律。

---

## 5.10 用于两组的加速失效时间模型

### 5.10.1 时间比与加速因子

AFT 模型的出发点是**时间尺度**而不是风险尺度。设标准治疗组生存函数 $S_S(t)$、新治疗组 $S_N(t)$，AFT 规定

$$
S_N(t)=S_S(t/\phi)
$$

$\phi$ 是**时间比**：新治疗组的寿命是标准组的 $\phi$ 倍。$\phi^{-1}$ 是**加速因子**。

由此推出：

$$
t_N(p)=\phi\,t_S(p)
$$

**所有百分位数按同一比例缩放**——这是 AFT 模型最直观、也最容易被临床医生接受的性质。

密度与风险的关系：

$$
f_N(t)=\phi^{-1}f_S(t/\phi),\qquad h_N(t)=\phi^{-1}h_S(t/\phi)
$$

用指示变量 $x_i$（标准组 0，新组 1）：

$$
h_i(t)=\phi^{-x_i}h_0(t/\phi^{x_i}) \tag{5.57}
$$

令 $\phi=e^\alpha$：

$$
h_i(t)=e^{-\alpha x_i}h_0(t/e^{\alpha x_i}) \tag{5.58}
$$

> **与 PH 的差别，一句话**：PH 是"**风险乘以常数**"，AFT 是"**时间乘以常数**"。前者把两条生存曲线在垂直方向拉开，后者在水平方向拉开。只有 Weibull（以及对数逻辑对比例优势）能让两者重合。

### 5.10.2 一个分段指数的对照实验

书中用一个两段常数的基线风险说明差别：

$$
h_0(t)=\begin{cases}0.5,&t\leqslant1\\1.0,&t>1\end{cases}
$$

对应 $S_0(t)=e^{-0.5t}$（$t\leqslant1$），$S_0(t)=e^{-0.5-(t-1)}$（$t>1$）。中位数在第二段，解 $e^{-0.5-(t-1)}=0.5$ 得 $t=1.19$。

取 $\psi=\phi^{-1}=2$：

- **PH**：$S_P(t)=S_0(t)^2$，中位数 $0.69$；
- **AFT**：$S_A(t)=S_0(t/0.5)=S_0(2t)$，中位数 $0.60$。

> **复算说明**：我们数值求解得到 PH 中位数 0.6931、AFT 中位数 0.5966，与书中 0.69、0.60 一致。AFT 下第二组的风险"提前"到 $t=0.5$ 就翻倍，PH 下要到 $t=1$ 才翻倍——**这就是"时间被加速"与"风险被放大"的几何差别**。

> **交互图 5.6**（见下）画这个分段指数例子。拖动 $\psi$，同时看 PH 与 AFT 两条风险曲线怎么分道扬镳。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.6　PH 与 AFT 不是一回事：分段指数基线</p>
    <p class="viz-sub">基线风险在 $t=1$ 处从 0.5 跳到 1.0。拖动倍数，比较 PH（风险乘以 ψ）与 AFT（时间除以 φ）下第二组的风险函数。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="mult">ψ = 1/φ</label>
        <input type="range" id="mult" min="0.4" max="3" step="0.05" value="2">
        <output id="mult-val">2.00</output>
      </div>
      <div class="ctl" style="flex-direction:row;gap:8px;align-items:flex-end">
        <button class="btn on" data-showph>PH</button>
        <button class="btn on" data-showaft>AFT</button>
      </div>
    </div>
    <div id="phaf-chart"></div>
    <div class="viz-readout" id="phaf-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("phaf-chart");
    if (!host) return;
    var readout = document.getElementById("phaf-readout");
    var psi = 2, showPH = true, showAFT = true;

    function h0(t) { return t <= 1 ? 0.5 : 1.0; }
    function S0(t) { return t <= 1 ? Math.exp(-0.5 * t) : Math.exp(-0.5 - (t - 1)); }

    function median(fn) {
      var lo = 0.01, hi = 6;
      for (var i = 0; i < 80; i++) {
        var mid = (lo + hi) / 2;
        if (fn(mid) > 0.5) lo = mid; else hi = mid;
      }
      return (lo + hi) / 2;
    }

    function draw() {
      var phi = 1 / psi;
      var pts0 = [], ptsP = [], ptsA = [];
      for (var i = 1; i <= 300; i++) {
        var t = i * 0.02;
        pts0.push([t, h0(t)]);
        ptsP.push([t, psi * h0(t)]);
        // AFT: h_A(t) = phi^-1 h0(t/phi)
        ptsA.push([t, (1 / phi) * h0(t / phi)]);
      }
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 310, margin: { top: 22, right: 28, bottom: 48, left: 62 },
        xDomain: [0, 6], yDomain: [0, Math.max(3, psi * 1.1)], xTicks: 6, yTicks: 5,
        xLabel: "t（月）", yLabel: "h(t)",
      });
      c.setScales([0, 6], [0, Math.max(3, psi * 1.1)]).axes();
      c.line(pts0, { color: "var(--ink-3)", width: 1.6, dash: "2 4" });
      if (showPH) c.line(ptsP, { color: "var(--series-1)", width: 2.2 });
      if (showAFT) c.line(ptsA, { color: "var(--series-2)", width: 2.2 });
      var mPH = median(function (t) { return Math.pow(S0(t), psi); });
      var mAFT = median(function (t) { return S0(t / phi); });
      readout.innerHTML =
        "<span><span class='k'>ψ</span><b>" + psi.toFixed(2) + "</b></span>" +
        "<span><span class='k'>φ</span><b>" + phi.toFixed(2) + "</b></span>" +
        "<span><span class='k'>PH 中位数</span><b>" + mPH.toFixed(3) + "</b></span>" +
        "<span><span class='k'>AFT 中位数</span><b>" + mAFT.toFixed(3) + "</b></span>" +
        "<span><span class='k'>AFT 风险跳变点</span><b>t = " + phi.toFixed(2) + "</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>PH 曲线在 t=1 处跳变；AFT 曲线在 t=φ 处跳变。ψ 越大，两者的中位数与形状差得越远。</span>";
    }

    document.getElementById("mult").addEventListener("input", function (e) {
      psi = +e.target.value;
      document.getElementById("mult-val").textContent = psi.toFixed(2);
      draw();
    });
    document.querySelectorAll("[data-showph]").forEach(function (b) {
      b.addEventListener("click", function () { showPH = !showPH; b.classList.toggle("on", showPH); draw(); });
    });
    document.querySelectorAll("[data-showaft]").forEach(function (b) {
      b.addEventListener("click", function () { showAFT = !showAFT; b.classList.toggle("on", showAFT); draw(); });
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 5.10.3 百分位数–百分位数图

AFT 下 $t_1(p)=\phi\,t_0(p)$，所以把两组的第 $p$ 百分位数作图，**应得到一条过原点的直线，斜率 = $\phi$**。

**例 5.13（乳腺癌）**：由于死亡数少、删失模式不同，只有 4 对百分位数可估：

| $p$ | 阴性 | 阳性 |
|---|---|---|
| 10 | 47 | 13 |
| 20 | 69 | 26 |
| 30 | 148 | 35 |
| 40 | 181 | 48 |

四点大致在一条直线上，斜率约 3，即加速因子 $\approx3$，时间比 $\approx1/3$。

> **复算说明**：我们用 KM 估计复算这四对值，得到 $(47,13)$、$(69,26)$、$(148,35)$、$(181,48)$，与表 5.8 完全一致。斜率 $48/181\approx0.265$ 对应 $\phi^{-1}\approx3.8$；用四点回归得约 3.4。书中"约 3"是目测。

> **交互图 5.7**（见下）画这张 Q–Q 图，并叠加过原点的拟合线。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.7　乳腺癌：百分位数–百分位数图</p>
    <p class="viz-sub">横轴 = 染色阴性组 $t_0(p)$，纵轴 = 阳性组 $t_1(p)$。AFT 成立时点应落在过原点的直线上，斜率 = 时间比 φ。</p>
  </div>
  <div class="viz-body">
    <div id="qq-chart"></div>
    <div class="viz-readout" id="qq-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("qq-chart");
    if (!host) return;
    var readout = document.getElementById("qq-readout");
    var pts = [[47, 13, 10], [69, 26, 20], [148, 35, 30], [181, 48, 40]];

    var sx = 0, sy = 0, sxx = 0, sxy = 0;
    pts.forEach(function (p) { sx += p[0]; sy += p[1]; sxx += p[0] * p[0]; sxy += p[0] * p[1]; });
    var b = (pts.length * sxy - sx * sy) / (pts.length * sxx - sx * sx);
    // 过原点斜率
    var b0 = pts.reduce(function (s, p) { return s + p[0] * p[1]; }, 0) /
             pts.reduce(function (s, p) { return s + p[0] * p[0]; }, 0);

    host.innerHTML = "";
    var c = new window.Surv.Chart(host, {
      height: 330, margin: { top: 22, right: 28, bottom: 48, left: 66 },
      xDomain: [0, 200], yDomain: [0, 70], xTicks: 5, yTicks: 5,
      xLabel: "阴性组 t₀(p)", yLabel: "阳性组 t₁(p)",
    });
    c.setScales([0, 200], [0, 70]).axes();
    c.line([[0, 0], [200, b0 * 200]], { color: "var(--series-2)", width: 1.8, dash: "6 4" });
    c.dots(pts.map(function (p) { return [p[0], p[1]]; }), { color: "var(--series-1)", r: 5 });
    pts.forEach(function (p) { c.label(p[0], p[1], "p=" + p[2], { dx: 7, dy: -7, color: "var(--ink-3)" }); });
    readout.innerHTML =
      "<span><span class='k'>过原点斜率 φ̂</span><b>" + b0.toFixed(3) + "</b></span>" +
      "<span><span class='k'>加速因子 1/φ̂</span><b>" + (1 / b0).toFixed(2) + "</b></span>" +
      "<span><span class='k'>含截距斜率</span><b>" + b.toFixed(3) + "</b></span>" +
      "<span style='flex-basis:100%;color:var(--ink-3)'>只有 4 个点，且每个点都来自 KM 的阶梯，斜率估计很不稳定。书中「约 3」与这里的 "
      + (1 / b0).toFixed(1) + " 同量级。</span>";
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

- 四个点确实近似一条过原点的直线，**但这四个点并不独立**：它们来自同两条 KM 曲线，相邻百分位数高度相关；
- 斜率对"用哪几个 $p$"很敏感。只用 $p=10,20$ 得 $\phi\approx0.37$；只用 $p=30,40$ 得 $\phi\approx0.24$。**Q–Q 图是探索工具，不是估计方法**；
- 书中据此说"AFT 并非不适宜"，但同时强调"鉴于点的数目有限，这一结论必须谨慎看待"。

---

## 5.11 一般的加速失效时间模型

### 5.11.1 模型形式

$$
h_i(t)=e^{-\eta_i}h_0(t/e^{\eta_i}),\qquad \eta_i=\boldsymbol\alpha'\boldsymbol x_i \tag{5.60}
$$

$$
S_i(t)=S_0\{t/\exp(\eta_i)\} \tag{5.63}
$$

$\exp(\eta_i)$ 是第 $i$ 个个体的**时间比**：该个体的生存时间分布是基线的 $\exp(\eta_i)$ 倍。

### 5.11.2 对数线性形式

$$
\log T_i=\mu+\boldsymbol\alpha'\boldsymbol x_i+\sigma\epsilon_i \tag{5.61}
$$

$\epsilon_i$ 的分布决定 $T_i$ 的分布：

| $\epsilon$ 的分布 | $T$ 的分布 | 软件里的名字 |
|---|---|---|
| Gumbel（极值） | Weibull | `dist="weibull"` |
| logistic | 对数逻辑 | `dist="loglogistic"` |
| 标准正态 | 对数正态 | `dist="lognormal"` |
| 单位指数（$\sigma=1$ 的 Gumbel） | 指数 | `dist="exponential"` |

由 (5.61)，

$$
S_i(t)=S_\epsilon\left(\frac{\log t-\mu-\boldsymbol\alpha'\boldsymbol x_i}{\sigma}\right) \tag{5.65}
$$

这个式子说明：**AFT 模型的全部工作，就是把 $\log t$ 标准化后交给一个已知分布**。不同的 AFT 模型只差一个 $\epsilon$ 的分布。

> **解释的差别**：
> - $\alpha_j>0$：$X_j$ 增大一个单位，生存时间变为 $e^{\alpha_j}$ 倍（**时间比**）；
> - $\beta_j>0$（PH）：$X_j$ 增大一个单位，风险变为 $e^{\beta_j}$ 倍（**风险比**）。
>
> 两者由 $\beta_j=-\alpha_j/\sigma$ 联系（Weibull）。**符号相反**：让寿命变长的因素，在 PH 里系数为负、在 AFT 里系数为正。读软件输出时先看清用的是哪套参数化。

---

## 5.12 参数型加速失效时间模型

### 5.12.1 Weibull AFT

若 $T\sim W(\lambda,\gamma)$，代入 (5.60)：

$$
h_i(t)=e^{-\eta_i}\lambda\gamma(e^{-\eta_i}t)^{\gamma-1}=(e^{-\eta_i})^{\gamma}\lambda\gamma t^{\gamma-1}
$$

所以 $T_i\sim W(\lambda e^{-\gamma\eta_i},\gamma)$。**Weibull 具有 AFT 性质**。

与 PH 参数的对应：

$$
\lambda_{\text{PH}}=e^{-\mu/\sigma},\qquad \gamma=\sigma^{-1},\qquad \beta_j=-\alpha_j/\sigma \tag{5.53}
$$

时间比 $\phi=e^{\alpha}$ 对应风险比 $\phi^{-\gamma}=e^{-\gamma\alpha}$。

百分位数：

$$
t_i(p)=\exp\left[\sigma\log\left\{-\log\left(\frac{100-p}{100}\right)\right\}+\mu+\boldsymbol\alpha'\boldsymbol x_i\right] \tag{5.69}
$$

> **注意符号**：式 (5.69) 里是 $\log\{-\log((100-p)/100)\}=\log\{-\log(1-p/100)\}$，与 5.4.3 节的 $c_p$ 一致。写代码时容易把 $p/100$ 与 $(100-p)/100$ 弄反，导致百分位数随 $p$ 递减——一个立刻能看出来的错误。

### 5.12.2 对数逻辑 AFT

$$
S_i(t)=\left\{1+\exp\left(\frac{\log t-\mu-\boldsymbol\alpha'\boldsymbol x_i}{\sigma}\right)\right\}^{-1} \tag{5.70}
$$

$$
h_i(t)=\frac{1}{\sigma t}\left\{1+\exp\left[-\left(\frac{\log t-\mu-\boldsymbol\alpha'\boldsymbol x_i}{\sigma}\right)\right]\right\}^{-1} \tag{5.71}
$$

$$
t_i(p)=\exp\left\{\sigma\log\left(\frac{p}{100-p}\right)+\mu+\boldsymbol\alpha'\boldsymbol x_i\right\},\qquad
t_i(50)=\exp(\mu+\boldsymbol\alpha'\boldsymbol x_i) \tag{5.72}
$$

**中位数就是 $\exp(\mu+\boldsymbol\alpha'\boldsymbol x_i)$**——这是对数逻辑最方便的地方。参数换算：$\theta=-\mu/\sigma$，$\kappa=1/\sigma$。

> **对数逻辑不具有比例风险性质**。两组的时间比是 $e^\alpha$，但风险比随时间变化（先大后小，最终趋于 1）。这是 5.15 节比例优势模型的基础。

### 5.12.3 对数正态 AFT

$$
S_i(t)=1-\Phi\left(\frac{\log t-\eta_i-\mu}{\sigma}\right) \tag{5.73}
$$

$$
t_i(p)=\exp\{\sigma\Phi^{-1}(p/100)+\mu+\boldsymbol\alpha'\boldsymbol x_i\}
$$

风险函数形式复杂，但中位数仍是 $\exp(\mu+\boldsymbol\alpha'\boldsymbol x_i)$。

> **三个 AFT 模型的形状对比**：
> - Weibull：风险单调；
> - 对数逻辑：风险先升后降，尾部按 $t^{-1}$ 衰减（重尾）；
> - 对数正态：风险先升后降，尾部衰减得快得多（轻尾）。
>
> 所以"选哪个 AFT"在很大程度上是"**你认为尾部有多重**"。

> **交互图 5.8**（见下）用乳腺癌数据同时拟合三个 AFT 模型，比较风险函数与对数似然。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.8　乳腺癌：三种 AFT 模型的风险函数</p>
    <p class="viz-sub">同一份数据，分别用 Weibull、对数逻辑、对数正态拟合。切换分布，观察尾部行为的差别；读数给出 $-2\log\hat L$（式 5.46 口径）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:200px">
        <label for="aft-kind">分布</label>
        <select id="aft-kind">
          <option value="weibull" selected>Weibull</option>
          <option value="loglogistic">对数逻辑</option>
          <option value="lognormal">对数正态</option>
        </select>
      </div>
      <div class="ctl" style="min-width:170px">
        <label for="aft-grp">组</label>
        <select id="aft-grp">
          <option value="0">染色阴性</option>
          <option value="1">染色阳性</option>
        </select>
      </div>
    </div>
    <div id="aft-chart"></div>
    <div class="viz-readout" id="aft-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("aft-chart");
    if (!host) return;
    var readout = document.getElementById("aft-readout");
    var kind = "weibull", grp = 0;
    var D = window.SurvData.breast;
    var rows = D.negative.concat(D.positive).map(function (r, i) {
      return { time: r[0], status: r[1], grp: i < D.negative.length ? 0 : 1 };
    });
    var Dconst = 2 * rows.reduce(function (s, r) { return s + r.status * Math.log(r.time); }, 0);
    var fits = {};

    function getFit(k) {
      if (!fits[k]) fits[k] = window.Surv.aftFit(rows, ["grp"], { dist: k });
      return fits[k];
    }

    function hazard(k, x, t) {
      var f = getFit(k);
      var eta = window.Surv.aftLinear(f, { grp: x });
      var sig = f.sigma;
      var z = (Math.log(t) - eta) / sig;
      var S = window.Surv.aftSurv(f, { grp: x }, t);
      var logf;
      if (k === "weibull") logf = z - Math.exp(z);
      else if (k === "loglogistic") logf = z - 2 * Math.log1p(Math.exp(z));
      else logf = -0.5 * z * z - 0.5 * Math.log(2 * Math.PI);
      return Math.exp(logf - Math.log(sig) - Math.log(t)) / Math.max(1e-12, S);
    }

    function draw() {
      var pts = [];
      for (var i = 1; i <= 400; i++) {
        var t = i * 0.8;
        var h = hazard(kind, grp, t);
        if (isFinite(h) && h < 0.5) pts.push([t, h]);
      }
      // 纵轴按本组曲线的实际范围缩放；固定 0–0.02 会把三种分布压成同一条直线
      var hmax = pts.reduce(function (m, p) { return Math.max(m, p[1]); }, 0);
      var yTop = Math.max(0.004, hmax * 1.25);
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 310, margin: { top: 22, right: 28, bottom: 48, left: 66 },
        xDomain: [0, 320], yDomain: [0, yTop], xTicks: 6, yTicks: 5,
        xLabel: "t（月）", yLabel: "h(t)", yFormat: function (v) { return v.toFixed(4); },
      });
      c.setScales([0, 320], [0, yTop]).axes();
      c.line(pts, { color: grp === 0 ? "var(--series-1)" : "var(--series-2)", width: 2.4 });
      var f = getFit(kind);
      var ll46 = -2 * f.loglik - Dconst;
      readout.innerHTML =
        "<span><span class='k'>μ̂</span><b>" + f.mu.toFixed(3) + "</b></span>" +
        "<span><span class='k'>α̂</span><b>" + f.alpha[0].toFixed(3) + "</b></span>" +
        "<span><span class='k'>σ̂</span><b>" + f.sigma.toFixed(3) + "</b></span>" +
        "<span><span class='k'>时间比 e^α̂</span><b>" + Math.exp(f.alpha[0]).toFixed(3) + "</b></span>" +
        "<span><span class='k'>−2logL̂（式 5.46）</span><b>" + ll46.toFixed(3) + "</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>三个模型的时间比都在 0.32–0.37，但风险函数的尾部形状不同：Weibull 单调下降，对数逻辑与对数正态先升后降。</span>";
    }

    document.getElementById("aft-kind").addEventListener("change", function (e) { kind = e.target.value; draw(); });
    document.getElementById("aft-grp").addEventListener("change", function (e) { grp = +e.target.value; draw(); });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

- 三个模型的 $-2\log\hat L$（式 5.46 口径）：Weibull 121.77，对数逻辑 118.50，对数正态 117.33。**对数正态最好，但差距只有 4.4**（$\mathrm{df}=0$，因为参数个数相同，不能做 LRT——只能比 AIC/BIC 或看残差）；
- 阴性组三条风险曲线几乎重合；阳性组的尾部差别明显。**差别集中在信息最少的区域**；
- 时间比都约 0.32–0.37。**对"治疗效应有多大"这个问题，三个模型给出一致答案**；对"风险如何随时间变化"，它们分歧很大。

> **复算说明**：`survreg` 给出 Weibull $\hat\mu=5.854$、$\hat\alpha=-0.997$、$\hat\sigma=1.067$；对数逻辑 $5.461/-1.149/0.805$；对数正态 $5.492/-1.151/1.359$。式 (5.46) 口径的 $-2\log\hat L$ 为 121.768 / 118.495 / 117.332，与书中 121.77 / 118.495 一致（书中未给对数正态）。

---

## 5.13 加速失效时间模型的拟合与比较

AFT 的似然由对数线性形式导出。记 $z_i=(\log t_i-\mu-\boldsymbol\alpha'\boldsymbol x_i)/\sigma$：

$$
L(\boldsymbol\alpha,\mu,\sigma)=\prod_i(\sigma t_i)^{-\delta_i}\{f_\epsilon(z_i)\}^{\delta_i}\{S_\epsilon(z_i)\}^{1-\delta_i}
$$

$$
\log L=\sum_i\{-\delta_i\log\sigma-\delta_i\log t_i+\delta_i\log f_\epsilon(z_i)+(1-\delta_i)\log S_\epsilon(z_i)\} \tag{5.74}
$$

> **同一笔记账**：式 (5.74) 也含 $-\sum\delta_i\log t_i$。多数 AFT 软件**不包含**这一项。所以：
> - 比较嵌套 AFT 模型：不受影响；
> - 比较 AFT 与 Weibull PH：如果两者都按"不含 $-\sum\delta_i\log t_i$"的口径，可以直接比；
> - 与书中的数对表：要加上 $2\sum\delta_i\log t_i$。

**例 5.14（乳腺癌）**：

| 模型 | $\hat\mu$ | $\hat\sigma$ | $\hat\alpha$ | 时间比 | $-2\log\hat L$（5.46） |
|---|---|---|---|---|---|
| Weibull AFT | 5.854 | 1.067 | $-0.997$ | 0.37 | 121.77 |
| 对数逻辑 AFT | 5.461 | 0.805 | $-1.149$ | 0.32 | 118.50 |

Weibull 的 $\hat\lambda=e^{-5.854/1.067}=0.00414$、$\hat\gamma=1/1.067=0.937$、$\hat\beta=0.997/1.067=0.934$，风险比 $e^{0.934}=2.55$——与 5.6 节的 PH 参数化完全一致。

对数逻辑的中位数：阴性 $e^{5.461}=235$ 天，阳性 $e^{5.461-1.149}=75$ 天。Weibull 的对应值为 236 与 87 天。

> **复算说明**：`survreg` 的对数逻辑给出 $\hat\mu=5.4611$、$\hat\alpha=-1.1491$、$\hat\sigma=0.8047$，中位数 235.36 与 74.59；Weibull 给出 235.89 与 87.07。与书中 235/75、236/87 一致。

**例 5.15（前列腺癌）**：对数逻辑 AFT，变量选择结果为 Size + Index（Gleason），加入 Treat 后 $-2\log\hat L$ 从 23.112 降到 21.245（差 1.867，$P=0.172$）。

最终模型：

$$
\log T_i=\mu+\alpha_1\mathrm{Size}_i+\alpha_2\mathrm{Index}_i+\alpha_3\mathrm{Treat}_i+\sigma\epsilon_i
$$

$$
\hat\mu=7.661,\quad\hat\sigma=0.338,\quad\hat\alpha_1=-0.029,\quad\hat\alpha_2=-0.293,\quad\hat\alpha_3=0.573
$$

时间比 $e^{0.573}=1.77$：**在考虑肿瘤大小与 Gleason 指数后，己烯雌酚治疗几乎使生存时间加倍**，但 $P=0.226$，不显著。

> **复算说明**：`survreg` 给出 $\hat\mu=7.6608$、$\hat\sigma=0.3383$、$\hat\alpha=(-0.0289,-0.2927,0.5727)$，$-2\log\hat L$（5.46）=21.245，时间比 1.773，95% 区间 $(0.70,4.48)$，与书中逐项一致。表 5.9 的 16 个模型我们也全部复算：空模型 35.806、Size+Index 23.111（书中 23.112）、Age+Size+Index 23.002、Shb+Size+Index 22.895、四变量 22.727，均在 $\pm0.001$ 内吻合。

> **注意符号陷阱**：书中写"治疗效应的时间比的对数是风险函数模型中 Treat 的估计系数 $-0.573$"。这句话把两套参数化混在一起说了：在 PH 参数化下 $\hat\beta_{\text{Treat}}=-0.573$（风险比 $e^{-0.573}=0.56$），在 AFT 参数化下 $\hat\alpha_{\text{Treat}}=+0.573$（时间比 $1.77$）。**两者是同一个效应的两种写法**，$0.56=1/1.77$。

> **交互图 5.9**（见下）画前列腺癌的拟合生存曲线，按肿瘤大小与 Gleason 指数分组。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.9　前列腺癌：对数逻辑 AFT 的拟合生存曲线</p>
    <p class="viz-sub">拖动滑块改变肿瘤大小、Gleason 指数与治疗臂。粗线是当前设定，细虚线是同一协变量下的另一治疗臂——两者的水平距离即时间比。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="pr-size">肿瘤大小 Size</label>
        <input type="range" id="pr-size" min="0" max="40" step="1" value="10">
        <output id="pr-size-val">10</output>
      </div>
      <div class="ctl">
        <label for="pr-gleason">Gleason 指数</label>
        <input type="range" id="pr-gleason" min="5" max="12" step="1" value="9">
        <output id="pr-gleason-val">9</output>
      </div>
      <div class="ctl" style="min-width:140px">
        <label for="pr-treat">治疗</label>
        <select id="pr-treat">
          <option value="0">安慰剂</option>
          <option value="1">己烯雌酚</option>
        </select>
      </div>
    </div>
    <div id="pr-chart"></div>
    <div class="viz-readout" id="pr-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("pr-chart");
    if (!host) return;
    var readout = document.getElementById("pr-readout");
    var size = 10, gleason = 9, treat = 0;
    var rows = window.SurvData.prostate.map(function (r) {
      return { time: r.time, status: r.status, size: r.size, gleason: r.gleason, treat: r.trt - 1 };
    });
    var fit = window.Surv.aftFit(rows, ["size", "gleason", "treat"], { dist: "loglogistic" });

    function curve(x) {
      var out = [];
      for (var i = 1; i <= 300; i++) out.push([i, window.Surv.aftSurv(fit, x, i)]);
      return out;
    }

    function draw() {
      var x = { size: size, gleason: gleason, treat: treat };
      // 对照组：同样协变量、治疗换到另一臂。两条线同时画，才能看出时间比。
      var xOther = { size: size, gleason: gleason, treat: 1 - treat };
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 300, margin: { top: 22, right: 28, bottom: 48, left: 62 },
        xDomain: [0, 300], yDomain: [0, 1], xTicks: 6, yTicks: 5,
        xLabel: "t（月）", yLabel: "S(t)",
      });
      c.setScales([0, 300], [0, 1]).axes();
      c.line(curve(xOther), { color: "var(--ink-3)", width: 1.8, dash: "6 4" });
      c.line(curve(x), { color: treat === 0 ? "var(--series-1)" : "var(--series-2)", width: 2.4 });
      var med = window.Surv.aftPercentile(fit, x, 50);
      var medOther = window.Surv.aftPercentile(fit, xOther, 50);
      var tr = Math.exp(fit.alpha[2]);
      readout.innerHTML =
        "<span><span class='k'>中位生存</span><b>" + med.toFixed(1) + " 月</b></span>" +
        "<span><span class='k'>另一臂中位</span><b>" + medOther.toFixed(1) + " 月</b></span>" +
        "<span><span class='k'>时间比</span><b>" + tr.toFixed(3) + "（恒定）</b></span>" +
        "<span><span class='k'>α̂ (Size, Index, Treat)</span><b>" + fit.alpha.map(function (v) { return v.toFixed(3); }).join(", ") + "</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>粗线 = 当前设定，细虚线 = 同一协变量下另一治疗臂。两线在水平方向的距离就是时间比：对数逻辑 AFT 下它恒为 1.773，与 t 无关。</span>";
    }

    document.getElementById("pr-size").addEventListener("input", function (e) {
      size = +e.target.value; document.getElementById("pr-size-val").textContent = size; draw();
    });
    document.getElementById("pr-gleason").addEventListener("input", function (e) {
      gleason = +e.target.value; document.getElementById("pr-gleason-val").textContent = gleason; draw();
    });
    document.getElementById("pr-treat").addEventListener("change", function (e) { treat = +e.target.value; draw(); });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 5.14 参数模型中解释变异的度量

由 AFT 的对数线性形式 $Y_i=\log T_i=\mu+\boldsymbol\alpha'\boldsymbol x_i+\sigma\epsilon_i$，仿照线性回归的 $R^2$：

$$
R_P^2=\frac{\hat V_P}{\hat V_P+\hat\sigma^2\mathrm{var}(\epsilon_i)} \tag{5.75}
$$

其中 $\hat V_P$ 是风险评分的样本方差。$\mathrm{var}(\epsilon_i)$ 取决于分布：

| 分布 | $\mathrm{var}(\epsilon)$ |
|---|---|
| Weibull | $\pi^2/6\approx1.645$ |
| 对数逻辑 | $\pi^2/3\approx3.290$ |
| 对数正态 | $1$ |

$R_D^2$ 同理，把 $\hat V_P$ 换成 $D_0^2$：

$$
R_D^2=\frac{D_0^2}{D_0^2+\hat\sigma^2\mathrm{var}(\epsilon_i)}
$$

> **与 Cox 的联系**：令 $\sigma=1$、$\mathrm{var}(\epsilon)=\pi^2/6$，就回到第 3 章的 $R_P^2$ 与 $R_D^2$。**参数模型的 $R^2$ 是 Cox 版本的自然推广**，多出来的 $\hat\sigma^2$ 项刻画了"分布本身的离散度"。

**例 5.16（骨髓瘤）**：Hb+Bun 的 Weibull 模型 $R_P^2=0.25$、$R_D^2=0.23$；全模型 $R_P^2=0.30$、$R_D^2=0.34$。与 Cox 模型的对应值（0.27/0.31、0.20/0.27）非常接近。

> **复算说明**：我们复算 Hb+Bun 的 $R_P^2=0.2523$、$R_D^2=0.2307$；全模型 $R_P^2=0.3008$、$R_D^2=0.3427$。与书中 0.25/0.23、0.30/0.34 一致。

> **注意**：$R_D^2$ 在全模型下**大于** $R_P^2$（0.34 vs 0.30），而在 Hb+Bun 下略小（0.23 vs 0.25）。这两个量衡量的是不同的东西：$R_P^2$ 看风险评分的分散程度，$R_D^2$ 看风险评分与生存时间的秩相关。**不要期待它们一致，也不要在同一张表里混用。**

---

## 5.15 比例优势模型

### 5.15.1 模型与解释

$$
\frac{S_i(t)}{1-S_i(t)}=e^{\eta_i}\frac{S_0(t)}{1-S_0(t)},\qquad \eta_i=\boldsymbol\beta'\boldsymbol x_i \tag{5.76}
$$

解释变量以乘性方式作用于**存活超过 $t$ 的优势**。$e^{\beta_j}$ 是**优势比**（odds ratio），不随时间变化——这就是"比例优势"。

### 5.15.2 风险比收敛于 1

由 (5.76) 解出 $S_i(t)$：

$$
S_i(t)=S_0(t)\left\{e^{-\eta_i}+(1-e^{-\eta_i})S_0(t)\right\}^{-1}
$$

取对数再对 $t$ 求导，经过代数整理：

$$
\frac{h_i(t)}{h_0(t)}=\{1+(e^{\eta_i}-1)S_0(t)\}^{-1}
$$

当 $t=0$ 时 $S_0=1$，风险比为 $e^{-\eta_i}$；当 $t\to\infty$ 时 $S_0\to0$，风险比 $\to1$。

> **这个性质为什么有用**：临床试验里治疗效应常常随时间衰减；把病人与健康对照比较时，有效治愈会让两组生存经历趋同。**比例优势模型恰好刻画"风险比从 $e^{-\eta}$ 收敛到 1"这种情形**，而比例风险模型强制风险比恒定。
>
> **为什么实践中不常用**：Collett 给了两条理由——(1) 基线未指定时缺少现成软件；(2) 结果很可能与"用时间依赖变量的 Cox 模型"相似，而后者更灵活。

### 5.15.3 对数逻辑比例优势模型

若 $S_0(t)=\{1+e^{\theta}t^{\kappa}\}^{-1}$，则

$$
\frac{S_0(t)}{1-S_0(t)}=e^{-\theta}t^{-\kappa}
$$

$$
\frac{S_i(t)}{1-S_i(t)}=e^{\eta_i-\theta}t^{-\kappa}
$$

所以第 $i$ 个个体服从参数为 $\theta-\eta_i$ 与 $\kappa$ 的对数逻辑分布。**对数逻辑是唯一同时具有 AFT 性质与比例优势性质的分布**（Cox and Oakes, 1984）。

参数换算：

$$
\beta_{\text{PO}}=-\kappa\alpha_{\text{AFT}}=-\frac{\alpha_{\text{AFT}}}{\sigma}
$$

**例 5.17（乳腺癌）**：对数逻辑 AFT 给出 $\hat\kappa=1.243$、$\hat\theta=-6.787$、$\hat\alpha=-1.149$，所以

$$
\hat\beta_{\text{PO}}=-1.149\times1.243=-1.428,\qquad e^{-1.428}=0.24
$$

阴性者的存活优势是阳性者的 $1/0.24\approx4$ 倍。

> **复算说明**：我们复算 $\hat\kappa=1.2427$、$\hat\theta=-6.7865$、$\hat\beta_{\text{PO}}=-1.428$，与书中 1.243、$-6.787$、$-1.428$ 一致。

> **交互图 5.10**（见下）画比例优势模型下两组风险比随时间的收敛。拖动 $\eta$，看曲线从 $e^{-\eta}$ 出发、以 1 为极限。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.10　比例优势：风险比从 $e^{-\eta}$ 收敛到 1</p>
    <p class="viz-sub">基线取对数逻辑（$\theta=-6.787$，$\kappa=1.243$）。拖动 $\eta$，观察两组风险比随时间的变化；与恒定的比例风险对照。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="po-eta">η</label>
        <input type="range" id="po-eta" min="-2" max="2" step="0.1" value="1.4">
        <output id="po-eta-val">1.40</output>
      </div>
      <div class="ctl" style="flex-direction:row;gap:8px;align-items:flex-end">
        <button class="btn on" data-showph2>对照：PH</button>
      </div>
    </div>
    <div id="po-chart"></div>
    <div class="viz-readout" id="po-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("po-chart");
    if (!host) return;
    var readout = document.getElementById("po-readout");
    var eta = 1.4, showPH = true;
    var theta = -6.787, kappa = 1.243;

    function S0(t) { return 1 / (1 + Math.exp(theta) * Math.pow(t, kappa)); }

    function draw() {
      // 用 log10(t) 作横轴：收敛发生在几千个月以后，线性轴上看不出来
      var pts = [];
      for (var i = 1; i <= 400; i++) {
        var lt = i * 0.01;                    // log10 t 从 0.01 到 4
        var t = Math.pow(10, lt);
        var s0 = S0(t);
        var hr = 1 / (1 + (Math.exp(eta) - 1) * s0);
        if (isFinite(hr)) pts.push([lt, hr]);
      }
      function hrAt(t) { return 1 / (1 + (Math.exp(eta) - 1) * S0(t)); }
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 310, margin: { top: 22, right: 28, bottom: 48, left: 66 },
        xDomain: [0, 4], yDomain: [0, 1.05], xTicks: 5, yTicks: 5,
        xLabel: "log₁₀ t（月）", yLabel: "h₁(t) / h₀(t)",
        xFormat: function (v) { return v.toFixed(0); },
      });
      c.setScales([0, 4], [0, 1.05]).axes();
      if (showPH) c.hline(Math.exp(-eta), { color: "var(--ink-3)", dash: "5 4" });
      c.line(pts, { color: "var(--series-1)", width: 2.4 });
      c.hline(1, { color: "var(--line-strong)", dash: "2 4" });
      readout.innerHTML =
        "<span><span class='k'>η</span><b>" + eta.toFixed(2) + "</b></span>" +
        "<span><span class='k'>t=1 时</span><b>" + hrAt(1).toFixed(3) + "</b></span>" +
        "<span><span class='k'>t=100 时</span><b>" + hrAt(100).toFixed(3) + "</b></span>" +
        "<span><span class='k'>t=10000 时</span><b>" + hrAt(10000).toFixed(3) + "</b></span>" +
        "<span><span class='k'>优势比 e^η</span><b>" + Math.exp(eta).toFixed(3) + "</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>实线 = 比例优势下的风险比，从 exp(−η) 单调升向 1；虚线 = 比例风险下的恒定风险比。横轴是对数尺度，收敛发生在很晚的时间点，临床上未必看得到。</span>";
    }

    document.getElementById("po-eta").addEventListener("input", function (e) {
      eta = +e.target.value;
      document.getElementById("po-eta-val").textContent = eta.toFixed(2);
      draw();
    });
    document.querySelectorAll("[data-showph2]").forEach(function (b) {
      b.addEventListener("click", function () { showPH = !showPH; b.classList.toggle("on", showPH); draw(); });
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

- $\eta=1.4$ 时，风险比从 $e^{-1.4}=0.247$ 出发，$t=100$ 个月时才升到 0.306，要到 $t\approx10^4$ 个月（约 800 年）才接近 0.97；
- 比例风险模型（虚线）在整个时间轴上都是 0.247——**它强制了一个在数据里可能根本不成立的恒定关系**；
- **收敛是数学性质，不是临床性质**。横轴是对数尺度，所以"最终趋于 1"看起来很快；换回线性时间轴，这条曲线在人的一生里几乎是平的。这正说明 PO 模型与 PH 模型在**实际观测窗口内**往往给出相似的风险比，差别只在解释上；
- $\eta=0$ 时两条线重合（无效应）；$\eta$ 越大，PO 与 PH 的差别越大。

---

## 5.16 治愈率的建模

标准生存分析假定"随访足够长，所有人最终都会经历事件"。但肿瘤试验中，治疗可能治愈一部分患者，他们**永远不会死于该病**。这时生存函数在大于零的水平上趋于平坦。

混合模型：

$$
S(t)=(1-\pi)S_n(t)+\pi \tag{5.79}
$$

其中 $\pi$ 是**治愈比例**，$S_n(t)$ 是未治愈者的生存函数。$t\to\infty$ 时 $S(t)\to\pi$。

风险函数：

$$
h(t)=-\frac{\mathrm d\log S(t)}{\mathrm dt}=\frac{f_n(t)}{S_n(t)+\pi/(1-\pi)} \tag{5.80}
$$

治愈概率可以对协变量建模（logistic 链接）：

$$
\mathrm{logit}(\pi_i)=\phi_0+\boldsymbol\phi'\boldsymbol z_i
$$

若未治愈者服从 Weibull PH：

$$
h_{ni}(t)=\exp(\boldsymbol\beta'\boldsymbol x_i)\lambda\gamma t^{\gamma-1} \tag{5.81}
$$

$$
S_{ni}(t)=\exp\{-e^{\boldsymbol\beta'\boldsymbol x_i}\lambda t^{\gamma}\} \tag{5.82}
$$

> **教学补充**：治愈模型有两个容易混淆的点——
> 1. **"治愈"是统计概念，不是临床概念**。它指"该个体的事件时间在观测窗口内不会发生"，不等于"病好了"。
> 2. **治愈比例与删失比例不是一回事**。重度删失（heavy censoring）会让生存曲线看起来平坦，但那是"信息不足"，不是"治愈"。区分它们需要足够的随访时间——这正是治愈模型最脆弱的地方。

---

## 5.17 协变量校正的效应

这是本章最反直觉的一节。

线性回归里，加入与结局相关的协变量会减小残差方差，从而提高处理效应估计的精度。**生存分析里不一定**。

Collett 用一个可精确计算的例子说明。两组各 $n/2$ 人，$z_{1i}=\pm0.5$（治疗），$z_{2i}$ 是另一个协变量（中心化）。模型 (1)：

$$
h_i(t)=\lambda\exp(\beta_1z_{1i}+\beta_2z_{2i}) \tag{5.83}
$$

可以证明

$$
\mathrm{var}(\hat\beta_1)=\frac{4}{n[1-\{\mathrm{corr}(z_1,z_2)\}^2]} \tag{5.85}
$$

而只含 $z_1$ 的模型 (2) 给出 $\mathrm{var}(\hat\beta_1)=4/n$。

由于 $1-\{\mathrm{corr}(z_1,z_2)\}^2\leqslant1$，**模型 (1) 的方差至少与模型 (2) 一样大**。加入协变量不可能减小治疗效应估计的方差。

> **为什么**：模型 (1) 与 (2) 不可能对同一数据同时成立。若 (1) 正确而拟合 (2)，残差项变成 $\epsilon_i-\beta_2z_{2i}$，模型设定错误；若 (2) 正确而拟合 (1)，就多估了一个不必要的参数 $\beta_2$，精度必然下降。**在生存分析里，"校正"的代价通常不低于它的收益**，因为风险集的结构使得协变量与治疗之间的信息重叠不像线性回归那样直接转化为方差缩减。

> **作者的观点**：Collett 引用 Ford, Norrie and Ahmadi (1995)，结论是"在生存数据模型中加入解释变量，并不能期望提高治疗效应估计的精度"。但他同时强调：**为了保证得到治疗效应的恰当估计（即校正混杂），仍然必须纳入相关协变量并检查模型**。精度不是唯一目标，无偏才是。

> **教学补充**：这与"precision by covariate adjustment"在流行病学里的讨论是同一个问题。实践含义：
> - 不要把"加入协变量后标准误变小"当作模型变好的证据；
> - 协变量的选择应基于**混杂判断**，不是基于标准误；
> - 若加入协变量后治疗效应的点估计大幅变化，说明存在混杂，这比标准误的变化重要得多。

---

## 5.18 延伸阅读

- 分布性质：Johnson, Kotz and Blanchlan (1994)；
- 逆高斯：Chhikara and Folks (1989)；
- 二次风险与浴缸形：Gaver and Acar (1979)、Hjorth (1980)；
- 极大似然：Barnett (1999)、Cox and Hinkley (1974)；
- Newton–Raphson：Everitt (1987)、Thisted (1988)；
- Weibull 唯一性：Cox and Oakes (1984)；
- 对数线性模型：Kalbfleisch and Prentice (2002)、Klein and Moeschberger (2005)、Lawless (2002)；
- 比例优势：Bennett (1983a, 1983b)、Yang and Prentice (1999)；
- 治愈模型：Farewell (1982)、Kuk and Chen (1992)、Sy and Taylor (2000)、Peng and Dear (2000)；
- 广义 F 分布：Kalbfleisch and Prentice (2002)。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 5.1　从风险函数到生存函数</div>
<p>对下列三个风险函数，求 $S(t)$、$f(t)$ 与中位数：(a) $h(t)=\lambda$；(b) $h(t)=\lambda\gamma t^{\gamma-1}$；(c) $h(t)=\lambda e^{\theta t}$。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $H(t)=\lambda t$，$S(t)=e^{-\lambda t}$，$f(t)=\lambda e^{-\lambda t}$，$t(50)=\log2/\lambda$。</p>
<p><strong>(b)</strong> $H(t)=\lambda t^\gamma$，$S(t)=e^{-\lambda t^\gamma}$，$f(t)=\lambda\gamma t^{\gamma-1}e^{-\lambda t^\gamma}$，$t(50)=(\log2/\lambda)^{1/\gamma}$。</p>
<p><strong>(c)</strong> $H(t)=\int_0^t\lambda e^{\theta u}\mathrm du=\frac{\lambda}{\theta}(e^{\theta t}-1)$，$S(t)=\exp\{-\frac{\lambda}{\theta}(e^{\theta t}-1)\}$，$f(t)=\lambda e^{\theta t}S(t)$。中位数解 $e^{\theta t}=1+\frac{\theta}{\lambda}\log2$，即 $t(50)=\frac1\theta\log(1+\frac{\theta}{\lambda}\log2)$。</p>
<p><strong>要点</strong>：三者都是"先积分风险、再取指数"。$h$ 的形式决定 $H$ 的形式，$H$ 决定 $S$。注意 (c) 在 $\theta\to0$ 时的极限要回到 (a)——可以用洛必达法则验证。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.2　指数模型的手算</div>
<p>一项研究随访 20 人，共观察到 6 次事件，总随访时间为 480 人月。(a) 求 $\hat\lambda$、$\mathrm{se}(\hat\lambda)$、$\hat t(50)$ 及其 95% 置信区间；(b) 求 $\hat t(90)$ 及其 95% 置信区间；(c) 有人报告"中位生存 55.5 月 ± 22.6 月"，这个写法有什么问题？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $\hat\lambda=6/480=0.0125$ 每人月，$\mathrm{se}=0.0125/\sqrt6=0.00510$。$\hat t(50)=\log2/0.0125=55.45$ 月，$\mathrm{se}=55.45/\sqrt6=22.64$ 月。95% CI：$55.45\exp\{\pm1.96/\sqrt6\}=55.45\exp\{\pm0.800\}=(24.9,\;123.5)$。</p>
<p><strong>(b)</strong> $\hat t(90)=\log10/0.0125=184.2$ 月，$\mathrm{se}=184.2/\sqrt6=75.2$ 月。95% CI：$184.2\exp\{\pm1.96/\sqrt6\}=184.2\exp\{\pm0.800\}=(82.7,\;410.2)$。</p>
<p><strong>(c)</strong> 问题有三：(i) 生存时间右偏，"±"对称区间可能给出负的下限——本例下限 $55.5-1.96\times22.6=11.2$ 侥幸为正，但只要中位数再小一点就会变成负数；(ii) 更根本的是，"±1.96 se"隐含正态近似，而 $\hat t(p)$ 的抽样分布在对数尺度上才近似对称；(iii) 应报告 $\hat t(p)\exp\{\pm1.96/\sqrt r\}$，本例为 $(24.9,\;123.4)$，它与对称区间 $(11.2,\;99.8)$ 明显不同，且下限更可信。</p>
<p><strong>要点</strong>：指数模型的全部公式都可以手算，这是它作为"教学基线"的价值。任何参数模型的输出，都应该能用指数特例做量纲检查。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.3　对数累积风险图的读数</div>
<p>某数据的对数累积风险图在 $\log t\in[1,4]$ 上近似直线，截距 $-3.2$，斜率 $1.8$。(a) 写出对应的 Weibull 参数；(b) 中位生存时间是多少？(c) 若另一组的截距为 $-2.1$、斜率相同，风险比是多少？(d) 若第二组斜率是 $0.9$，你还能用 Weibull 比例风险模型吗？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $\log\lambda=-3.2\Rightarrow\lambda=e^{-3.2}=0.0408$，$\gamma=1.8$。</p>
<p><strong>(b)</strong> $t(50)=\{\log2/0.0408\}^{1/1.8}=(16.99)^{0.556}=4.85$（时间单位取决于 $t$ 的单位）。</p>
<p><strong>(c)</strong> 截距差 $=-2.1-(-3.2)=1.1$，$\psi=e^{1.1}=3.00$。</p>
<p><strong>(d)</strong> 不能。斜率不同意味着两组的形状参数不同（$\gamma_1=1.8$ vs $\gamma_2=0.9$），风险不成比例。此时应考虑 Cox 模型（不要求 PH 以外的分布假定），或对两组分别拟合 Weibull，或用带时间依赖效应的模型。</p>
<p><strong>要点</strong>：对数累积风险图的截距和斜率都有直接解释；"平行"是比例风险的图形判据。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.4　Weibull 的两种参数化</div>
<p>某软件输出：$\hat\mu=4.2$，$\hat\alpha=-0.6$，$\hat\sigma=0.8$（Weibull AFT）。(a) 求 $\hat\lambda$、$\hat\gamma$、$\hat\beta$；(b) 求风险比与时间比；(c) 若 $\mathrm{se}(\hat\alpha)=0.25$、$\mathrm{se}(\hat\sigma)=0.12$、$\mathrm{cov}(\hat\alpha,\hat\sigma)=-0.01$，求 $\mathrm{se}(\hat\beta)$；(d) 忽略协方差项会怎样？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $\hat\lambda=e^{-\hat\mu/\hat\sigma}=e^{-5.25}=0.00525$，$\hat\gamma=1/0.8=1.25$，$\hat\beta=-\hat\alpha/\hat\sigma=0.75$。</p>
<p><strong>(b)</strong> 风险比 $e^{0.75}=2.12$；时间比 $e^{-0.6}=0.549$。验证：$0.549^{-1.25}=2.12$ ✓。</p>
<p><strong>(c)</strong> 由 (5.55)，注意 $\hat\alpha=-0.6$ 是负数：
$$\mathrm{var}(\hat\beta)=\frac{1}{0.8^4}\left\{0.8^2(0.25^2)+(-0.6)^2(0.12^2)-2(-0.6)(0.8)(-0.01)\right\}$$
$$=\frac{0.04+0.005184-0.0096}{0.4096}=\frac{0.035584}{0.4096}=0.0869,\qquad \mathrm{se}(\hat\beta)=0.295.$$</p>
<p><strong>(d)</strong> 忽略协方差项：$\mathrm{var}=(0.04+0.005184)/0.4096=0.1103$，$\mathrm{se}=0.332$——**偏大 13%**。方向取决于 $-2\hat\alpha\hat\sigma\,\mathrm{cov}(\hat\alpha,\hat\sigma)$ 的符号：本例 $\hat\alpha<0$、$\mathrm{cov}<0$，该项为负，忽略它会把标准误算大（保守）；若 $\hat\alpha>0$ 且 $\mathrm{cov}<0$，同一项为正，忽略它就会把标准误算小、**高估显著性**。所以不能凭"协方差是负的"猜方向，必须真的把 `vcov()` 取出来算。</p>
<p><strong>要点</strong>：软件输出通常只给 $\hat\alpha$ 与 $\hat\sigma$ 的标准误，协方差要从 `vcov()` 取。换算 $\hat\beta$ 的标准误时必须用它，而且必须保留符号。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.5　两个 Weibull 模型的比较</div>
<p>模型 A：$-2\log\hat L=87.758$（3 个参数）；模型 B：$-2\log\hat L=83.064$（5 个参数）。(a) 做似然比检验；(b) 若两个模型的 $-2\log\hat L$ 都按式 (5.46) 计算，而软件按完整似然给出 285.684 与 280.990，检验结果会变吗？(c) 若把 A 与一个非嵌套模型 C（$-2\log\hat L=84.0$，4 个参数）比较，能用 LRT 吗？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $\Lambda=87.758-83.064=4.694$，$\mathrm{df}=5-3=2$，$P=\mathrm P(\chi^2_2>4.694)=0.0958$。10% 水平边缘显著。</p>
<p><strong>(b)</strong> 不会。两个模型的完整似然都比 (5.46) 多同一个常数 $2\sum\delta_i\log t_i=197.93$（肾上腺样瘤数据），相减时抵消。$\Lambda$ 不变。</p>
<p><strong>(c)</strong> 不能。LRT 要求嵌套。非嵌套模型要用 AIC、BIC，或 Vuong 检验等。AIC：A $=87.758+2\times3=93.758$；C $=84.0+2\times4=92.0$——C 略优，但差距很小。</p>
<p><strong>要点</strong>：LRT 只对嵌套模型有效；常数项不影响 LRT，但影响与软件输出的对表。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.6　AFT 的时间比</div>
<p>对数逻辑 AFT 输出：$\hat\mu=5.0$，$\hat\sigma=0.7$，$\hat\alpha_1=0.4$（治疗），$\hat\alpha_2=-0.02$（年龄，每岁）。(a) 求 60 岁治疗组相对于 50 岁对照组的生存时间比；(b) 求两组的中位生存时间；(c) 若把年龄中心化到 60 岁，$\hat\mu$ 变成多少？$\hat\alpha$ 会变吗？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 时间比 $=\exp\{0.4\times1-0.02\times(60-50)\}=\exp\{0.4-0.2\}=e^{0.2}=1.221$。</p>
<p><strong>(b)</strong> 对数逻辑的中位数是 $\exp(\mu+\alpha'x)$。50 岁对照组：$e^{5.0}=148.4$；60 岁治疗组：$e^{5.0+0.4-0.2}=e^{5.2}=181.3$。</p>
<p><strong>(c)</strong> 年龄中心化 $x_2'=x_2-60$，模型变为 $\log T=\mu'+0.4x_1-0.02x_2'+\sigma\epsilon$，其中 $\mu'=\mu-0.02\times60=5.0-1.2=3.8$。$\hat\alpha_1$、$\hat\alpha_2$ 不变，$\hat\sigma$ 不变，对数似然不变。**只有截距的含义变了**：现在它对应"60 岁对照组"。</p>
<p><strong>要点</strong>：AFT 的系数是时间比的对数，与 PH 的系数符号相反。中心化只改变截距，不改变斜率与拟合。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.7　比例优势与比例风险</div>
<p>某比例优势模型给出 $\hat\beta=0.8$。(a) 解释 $e^{\hat\beta}$；(b) 写出 $t=0$ 与 $t\to\infty$ 时的风险比；(c) 若同一数据用 Cox 模型拟合，风险比大约会是多少？为什么？(d) 什么情况下 PO 模型比 Cox 更合适？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $e^{0.8}=2.23$ 是**优势比**：协变量增加 1 单位，存活超过 $t$ 的优势变为 2.23 倍。它对所有 $t$ 相同。</p>
<p><strong>(b)</strong> 由 $h_i/h_0=\{1+(e^{\eta}-1)S_0(t)\}^{-1}$：$t=0$ 时 $S_0=1$，风险比 $=e^{-\eta}=e^{-0.8}=0.449$；$t\to\infty$ 时 $S_0\to0$，风险比 $\to1$。</p>
<p><strong>(c)</strong> Cox 会给出一个"平均"风险比，大致在 $0.449$ 与 $1$ 之间——通常接近早期值（因为早期事件信息最多），可能在 0.5–0.7 之间。**Cox 的风险比是加权平均，PO 的风险比是随时间变化的函数**，两者不是同一个量。</p>
<p><strong>(d)</strong> 当治疗效应随时间衰减、两组风险最终趋同时（如手术后的短期风险升高、长期趋于一致），PO 模型更贴合机制。但实践中 Cox + 时间依赖变量更常用，因为软件支持更好、解释更灵活。</p>
<p><strong>要点</strong>：PO 的系数是优势比，PH 的系数是风险比，两者在数值上接近但含义不同。不要混用。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.8　治愈模型</div>
<p>某治愈模型给出 $\hat\pi=0.3$，未治愈者用 Weibull，$\hat\lambda=0.01$，$\hat\gamma=1.5$。(a) 写出 $S(t)$；(b) $t\to\infty$ 时 $S(t)$ 趋向多少？(c) 中位生存时间是多少？(d) 若随访只有 24 个月，你能否可靠地估计 $\pi$？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $S(t)=0.7\exp(-0.01t^{1.5})+0.3$。</p>
<p><strong>(b)</strong> $S(\infty)=0.3$，即治愈比例。</p>
<p><strong>(c)</strong> 解 $0.7\exp(-0.01t^{1.5})+0.3=0.5$：$\exp(-0.01t^{1.5})=0.2857$，$t^{1.5}=125.3$，$t=25.0$ 月。</p>
<p><strong>(d)</strong> 很不可靠。$\pi$ 的识别依赖"生存曲线已经平坦"这一信息。若 24 个月时曲线仍在下降，$\pi$ 与 Weibull 的尾部参数高度共线，估计不稳定。**治愈模型需要长随访**，这是它最大的实践限制。</p>
<p><strong>要点</strong>：治愈比例是 $S(\infty)$，只能由"平台"识别。没有平台，就没有治愈比例。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.9　协变量校正的悖论</div>
<p>一项两臂试验，$n=200$，$z_1=\pm0.5$，$z_2$ 与 $z_1$ 的相关系数为 0.3。(a) 用 (5.85) 算校正模型下 $\hat\beta_1$ 的方差；(b) 算未校正模型的方差；(c) 标准误之比是多少？(d) 这是否意味着不应该校正 $z_2$？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $\mathrm{var}=\frac{4}{200(1-0.09)}=\frac{4}{182}=0.02198$，$\mathrm{se}=0.148$。</p>
<p><strong>(b)</strong> $\mathrm{var}=4/200=0.02$，$\mathrm{se}=0.141$。</p>
<p><strong>(c)</strong> $0.148/0.141=1.05$，校正后标准误大 5%。</p>
<p><strong>(d)</strong> 不意味着。若 $z_2$ 是混杂因素（与治疗和结局都相关），不校正会导致 $\hat\beta_1$ 有偏。**5% 的精度损失换无偏，几乎总是值得的**。Collett 的论点是"不要期待精度收益"，不是"不要校正"。</p>
<p><strong>要点</strong>：协变量选择的第一原则是混杂判断，不是标准误最小化。这个原则在生存分析与线性回归里同样成立，只是生存分析里"精度收益"更不可靠。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.10　综合判断</div>
<p>一份分析报告称："Weibull 比例风险模型拟合良好（对数累积风险图为直线），治疗组 HR=0.65（95% CI 0.45–0.94，P=0.02）。Cox 模型给出 HR=0.71（0.52–0.97，P=0.03）。因此 Weibull 模型更优。"请指出这段推理的问题，并给出改进建议。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>问题一：把"两个模型都显著"当作"Weibull 更优"的证据。</strong>两个模型的 HR 与 CI 高度重叠，数据根本无法区分它们。Weibull 的 CI 更窄，恰恰是因为它多了一个分布假定——**窄不等于对**。</p>
<p><strong>问题二：对数累积风险图"是直线"不足以证明 Weibull。</strong>如 5.2 节所示，小样本下多种分布都能给出近似直线；而且当存在影响生存时间的协变量时，这张图往往不提供有用信息（5.6.4 节）。</p>
<p><strong>问题三：没有报告模型选择的过程。</strong>为什么一开始就选 Weibull？是否比较过 Gompertz、对数逻辑？是否检查了 PH 假定（第 4 章）？</p>
<p><strong>改进建议</strong>：(1) 以 Cox 为主分析（假定更少），Weibull 作为敏感性分析；(2) 若坚持用 Weibull，报告 $\hat\gamma$ 及其 CI，说明形状参数是否合理；(3) 用第 4 章的方法检查 PH；(4) 报告两种模型的结果并解释差异，而不是只挑 CI 窄的那个；(5) 若样本量足够，用第 7 章的残差方法做正式比较。</p>
<p><strong>要点</strong>：模型选择的依据是假定合理性、稳健性与效率的平衡，不是 P 值或 CI 宽度。</p>
</div>
</details>
</div>

---

## 术语表

| 中文 | English | 说明 |
|---|---|---|
| 参数模型 | parametric model | 对生存时间假定具体分布的模型 |
| 尺度参数 | scale parameter | Weibull 的 $\lambda$、对数正态的 $\sigma$ 等 |
| 形状参数 | shape parameter | Weibull 的 $\gamma$、对数逻辑的 $\kappa$ |
| 风险函数 | hazard function | $h(t)=f(t)/S(t)$ |
| 累积风险 | cumulative hazard | $H(t)=\int_0^t h(u)\mathrm du$ |
| 对数累积风险图 | log-cumulative hazard plot | $\log\{-\log\hat S(t)\}$ 对 $\log t$ |
| 对数优势图 | log-odds plot | $\log\{\hat S/(1-\hat S)\}$ 对 $\log t$ |
| 概率单位图 | probit plot | $\Phi^{-1}\{1-\hat S(t)\}$ 对 $\log t$ |
| 加速失效时间模型 | accelerated failure time (AFT) model | 协变量作用于时间尺度 |
| 时间比 | time ratio | AFT 中 $\phi=e^{\alpha}$ |
| 加速因子 | acceleration factor | $\phi^{-1}$ |
| 比例风险 | proportional hazards | 风险比恒定 |
| 比例优势 | proportional odds | 存活优势比恒定 |
| 对数线性模型 | log-linear model | $\log T=\mu+\alpha'x+\sigma\epsilon$ |
| 截距 | intercept | 对数线性模型中的 $\mu$ |
| 尺度参数（AFT） | scale (AFT) | 对数线性模型中的 $\sigma$ |
| 极值分布 | extreme value (Gumbel) distribution | Weibull 的 $\epsilon$ 分布 |
| 百分位数 | percentile | $t(p)$ |
| 百分位数–百分位数图 | percentile–percentile (Q–Q) plot | 检验 AFT |
| 治愈比例 | cured fraction | 混合模型中的 $\pi$ |
| 混合模型 | mixture model | $S=(1-\pi)S_n+\pi$ |
| 观测信息矩阵 | observed information matrix | 负二阶导矩阵 |
| delta 方法 | delta method | 非线性函数的方差近似 |
| 嵌套模型 | nested models | 一个模型是另一个的特例 |
| 似然比检验 | likelihood ratio test | $-2\log\hat L$ 之差 |
| 解释变异 | explained variation | $R_P^2$、$R_D^2$ |
| 协变量校正 | covariate adjustment | 在模型中纳入协变量 |
| 独立删失 | independent censoring | $T\perp C$ |
| 行政删失 | administrative censoring | 研究结束时统一删失 |

---

## 复习清单

- [ ] 能写出指数、Weibull、对数逻辑、对数正态、Gompertz 的 $h$、$S$、$t(p)$。
- [ ] 能说出 Weibull 的 $\gamma$ 如何决定风险函数的单调性与方向。
- [ ] 能解释为什么 Weibull 是唯一同时具有 PH 与 AFT 性质的分布。
- [ ] 能画并读懂对数累积风险图，从截距与斜率读出 $\lambda$ 与 $\gamma$。
- [ ] 能说出对数逻辑与对数正态的直线化变换。
- [ ] 能写出含右删失的似然 (5.14)/(5.15)，并说明独立删失的作用。
- [ ] 能推导指数模型的 $\hat\lambda$、$\mathrm{se}(\hat\lambda)$、$\hat t(p)$、$\mathrm{se}\{\hat t(p)\}$。
- [ ] 能写出 Weibull 的两个得分方程，并说明为什么 $\hat\gamma$ 只能数值求解。
- [ ] 能用 delta 方法算 Weibull 百分位数的标准误，并解释协方差项为什么不能丢。
- [ ] 能在 PH 参数化与对数线性参数化之间换算（式 5.53）。
- [ ] 能由 $\hat\alpha,\hat\sigma$ 的方差–协方差算 $\mathrm{se}(\hat\beta)$（式 5.55）。
- [ ] 能说清式 (5.45) 与 (5.46) 的差别，以及它对 $-2\log\hat L$ 的影响。
- [ ] 能写出一股 AFT 模型，解释时间比与加速因子。
- [ ] 能画百分位数–百分位数图并从斜率读出加速因子。
- [ ] 能说出三个 AFT 模型在尾部行为上的差别。
- [ ] 能写出比例优势模型，并证明风险比从 $e^{-\eta}$ 收敛到 1。
- [ ] 能说出对数逻辑在 AFT 与比例优势之间的桥梁作用。
- [ ] 能写出治愈率混合模型，并说明为什么需要长随访。
- [ ] 能复述"加入协变量不一定提高精度"的论证与其实践含义。
- [ ] 能对一个参数模型的分析报告做出批判性评估（练习 5.10）。

---

> **下一讲**：[第 6 章　灵活参数模型](06-flexible.html) —— 当 Weibull 的形状不够用时：分段指数、B 样条与限制性立方样条如何在"参数"与"灵活"之间取得平衡。
