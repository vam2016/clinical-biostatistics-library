# 第 8 章　信息监查：错误消耗进路

> “固定边界的成组序贯检验假设你知道什么时候会有多少信息。真实试验里，你往往只知道‘又看到了一批数据’，却不知道这批数据值多少信息。错误消耗的答案不是预测信息，而是把错误概率写成已获得信息分数的函数。”——对原书第 8 章论证的转述

## 学习目标

读完这一讲，你应该能够：

1. 说明为什么第 4–7 章的显著性水平进路在信息增量高度不均匀时会失效，以及错误消耗为什么能给出**精确**的 I 类错误。
2. 写出 Slud–Wei 的固定 $K$ 消耗方程 (8.1)，并解释 $\pi_k$ 与名义显著性水平的区别。
3. 写出最大信息量试验的 $t_k$、$\pi_k=f(t_k)-f(t_{k-1})$ (8.2)，以及停止条件 $K=\min\{k:\mathcal I_k\ge\mathcal I_{\max}\}$。
4. 写出 OBF、Pocock、Gamma 与 $\rho$ 族消耗函数 (8.3)–(8.6)，并说明 $\rho=1,2,3$ 分别接近哪种经典边界。
5. 用表 8.1 的 $R_{LD}(K,\alpha,\beta,\rho)$ 把固定样本信息量膨胀为 $\mathcal I_{\max}$，并解释为什么设计时可以假设等距信息。
6. 复算 §8.2.2.4 的例子：$\mathcal I_{f,2}=10.51$、$\mathcal I_{\max}=11.30$、每组 91 人；说明 under-running 与 over-running 对功效的影响。
7. 说明最长时限试验的两种做法：按最终信息估计值消耗 (8.8)，或按日历时间消耗 (8.9)，并复述 BHAT 的边界。
8. 写出单侧约束性无效边界的四个方程 (8.10)–(8.13)，并用表 8.6 的 $R_{OS}$ 设计。
9. 区分无无效边界 (8.17) 与非约束性无效边界 (8.19)，并说出 $R_{NoFB}$ 与 $R_{NBF}$ 的差别。
10. 解释为什么未来分析时点不能依赖当前治疗效应估计，并复述 $|Z_1|<1.2$ 跳过第二次分析使 I 类错误升到 0.0525 的例子。
11. 描述未知方差、二分类与生存数据的信息监查：估计 $\hat{\mathcal I}_k$、用 $t$ 统计量、按事件数近似 $\mathcal I_k\approx d_k/4$。
12. 写出子密度方程 (8.28) 与 Armitage 递推，并说明为什么错误消耗边界必须逐次分析计算、不能在设计阶段一次算完。

## 先修检查

- **第 4 章**：显著性水平进路、信息增量不等、成组序贯 $t$ 检验、对数秩。
- **第 5 章**：单侧检验的 $(a_k,b_k)$、binding / non-binding、幂函数族。
- **第 6 章**：内楔与双侧停止规则；第 7 章：等效性检验的决策替换。
- **第 3 章**：典范联合分布、B 尺度、Armitage 递推。
- **基础**：非中心正态、示性函数、分段函数、数值积分。

> **教学补充：本章的关键词是“分数”，不是“次数”。** 第 2–7 章按“第 $k$ 次查看”分配错误；本章按“已获得信息的比例 $t_k$”分配。前者要求 $K$ 固定、信息等距；后者允许 $K$ 随信息到达速度变化。把 $t_k$ 误当成 $k/K$，是读本章最常见的错误。

---

## 8.1 不可预见的信息量序列

### 8.1.1 为什么信息不可预见

第 2–7 章的检验假设 $K$ 个等规模观测组，给出等距信息 $\{\mathcal I_1,\ldots,\mathcal I_K\}$。第 4 章用显著性水平进路处理不相等的信息增量，但它有两个局限：

1. 信息增量越不均匀，近似越差；
2. 最大分析次数 $K$ 必须在设计阶段固定。

真实试验中，信息不可预见的原因很多：

- 期中分析按**日历时间**安排，入组率不均匀，两次分析之间的新增观测数会变；
- 线性模型中，信息增量取决于新受试者的协变量取值；
- 对数秩检验中，$\mathcal I_k$ 约等于累计死亡数的四分之一，而死亡何时发生无法精确预测；
- 方差、基线率等**滋扰参数**未知，信息只能边做边估。

本章的方法对**任何观测到的信息序列**都保证 I 类错误恰好为 $\alpha$，且不要求预先固定最大分析次数。

### 8.1.2 一个必须遵守的条件

设第 $k$ 次分析时 $\theta$ 的估计为 $\hat\theta^{(k)}$，信息为 $\mathcal I_k=\{\widehat{\operatorname{Var}}(\hat\theta^{(k)})\}^{-1}$。在给定 $\{\mathcal I_1,\ldots,\mathcal I_K\}$ 的条件下，标准化统计量 $\{Z_1,\ldots,Z_K\}$ 服从典范联合分布 (3.1)。

但这里有一个新条件：

\[
\mathcal I_{k+1}\ \text{与}\ \{\hat\theta^{(1)},\ldots,\hat\theta^{(k)}\}
\ \text{在给定}\ \{\mathcal I_1,\ldots,\mathcal I_k\}\ \text{下条件独立}.
\]

实际含义：试验管理委员会在决定后续入组速度或分析时点时，必须对治疗效应估计**保持盲态**。根据观测到的信息量调整分析时点是允许的；根据观测到的疗效调整分析时点则不允许。第 8.5 节会看到，违反这条会使 I 类错误膨胀。

> **作者观点**：原书把这条假设放在章首，而不是藏在技术附录里。原因是错误消耗的精确性完全依赖它；一旦允许“看到疗效好就增加分析次数”，再漂亮的消耗函数也救不了 I 类错误。

---

## 8.2 双侧检验

### 8.2.1 Slud–Wei：固定 $K$ 的精确消耗

先固定最大分析次数 $K$，把 I 类错误分成 $\pi_1,\ldots,\pi_K$，$\sum\pi_k=\alpha$。随着 $\mathcal I_1,\ldots,\mathcal I_K$ 被观测到，依次计算临界值 $c_k$，使得在给定 $\mathcal I_1,\ldots,\mathcal I_k$ 的条件下

\[
\Pr_{\theta=0}\{|Z_1|<c_1,\ldots,|Z_{k-1}|<c_{k-1},\,|Z_k|\ge c_k\}=\pi_k.
\tag{8.1}
\]

检验按停止规则 (4.2) 进行：$|Z_k|\ge c_k$ 时拒绝 $H_0$；到第 $K$ 次仍未拒绝则接受。

$\pi_k$ 是“在第 $k$ 阶段消耗的错误”，**不是**名义显著性水平 $2\{1-\Phi(c_k)\}$。后者是第 4 章显著性水平进路在第 $k$ 次分析使用的水平；前者是**无条件**的停止概率。由于 $\sum\pi_k=\alpha$，总 I 类错误恰好为 $\alpha$。

第一次分析：

\[
c_1=\Phi^{-1}(1-\pi_1/2).
\]

后续 $c_k$ 需要求解 (8.1)，用到 $\{Z_1,\ldots,Z_k\}$ 的联合分布。第 $k$ 阶段的 $c_k$ 只依赖 $\mathcal I_1,\ldots,\mathcal I_k$，不依赖尚未观测到的 $\mathcal I_{k+1},\ldots$。

Slud–Wei 的局限：$K$ 固定，难以适应信息积累速度的意外变化。Lan–DeMets 的改进是把 $\pi_k$ 写成**观测信息分数的函数**。

### 8.2.2 最大信息量试验

#### 8.2.2.1 消耗函数与信息分数

选定非递减的**错误消耗函数** $f(t)$，满足 $f(0)=0$、$f(t)=\alpha$（$t\ge1$）。$f(t)$ 表示获得最大预期信息的比例 $t$ 时，累计应消耗的 I 类错误。

同时指定目标最大信息 $\mathcal I_{\max}$。第 $k$ 次分析的信息分数为

\[
t_k=\frac{\mathcal I_k}{\mathcal I_{\max}},
\]

分配给第 $k$ 次分析的 I 类错误为

\[
\pi_1=f(t_1)=f(\mathcal I_1/\mathcal I_{\max}),
\qquad
\pi_k=f(t_k)-f(t_{k-1}),
\quad k=2,3,\ldots.
\tag{8.2}
\]

临界值仍由 (8.1) 依次计算。最大分析次数 $K$ 不再是预先固定的，而是

\[
K=\min\{k:\mathcal I_k\ge\mathcal I_{\max}\}.
\]

因为 $f(\mathcal I_K/\mathcal I_{\max})=\alpha$，所以 $\sum\pi_k=\alpha$，总 I 类错误恰好为 $\alpha$。

#### 8.2.2.2 常用消耗函数

**OBF 型**（Lan–DeMets 1983）：

\[
f(t)=\min\left\{4-4\Phi\left(\frac{z_{\alpha/4}}{\sqrt t}\right),\ \alpha\right\},
\tag{8.3}
\]

其中 $z_{\alpha/4}=\Phi^{-1}(1-\alpha/4)$。

**Pocock 型**：

\[
f(t)=\min\left\{\alpha\log[1+(e-1)t],\ \alpha\right\}.
\tag{8.4}
\]

**Gamma 族**（Hwang–Shih–De Cani 1990）：

\[
f(t)=
\begin{cases}
\alpha(1-e^{-\gamma t})/(1-e^{-\gamma}), & \gamma\ne0,\\
\alpha t, & \gamma=0,
\end{cases}
\tag{8.5}
\]

$\gamma$ 可正、可负或为零。

**$\rho$ 族**：

\[
f(t)=\min\{\alpha t^\rho,\alpha\},\qquad \rho>0.
\tag{8.6}
\]

原书主要使用 $\rho$ 族。$\rho=1$ 接近 Pocock，$\rho=3$ 接近 OBF，$\rho=2$ 介于两者之间。图 8.1 把五条累计消耗曲线放在一起。

### 交互演示：图 8.1　五条错误消耗曲线

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 8.1　累计 I 类错误消耗函数（α=0.05）</p>
    <p class="viz-sub">OBF、Pocock 与 ρ 族（ρ=1,2,3）。拖动 t 看“已获得多少比例的信息、累计花掉多少 α”。曲线越靠下，早期越保守、后期越集中。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v81-t">信息分数 t = <output id="v81-t-out">0.50</output></label>
        <input type="range" id="v81-t" min="0.05" max="1" step="0.01" value="0.5">
      </div>
    </div>
    <div id="v81-chart"></div>
    <div class="viz-readout" id="v81-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>OBF</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Pocock</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>ρ=1</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>ρ=2</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>ρ=3</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v81-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var alpha = 0.05, z4 = S.qnorm(1 - alpha / 4);
    var fns = [
      { name: "OBF", color: "var(--series-1)", f: function (t) { return Math.min(4 - 4 * S.pnorm(z4 / Math.sqrt(t)), alpha); } },
      { name: "Pocock", color: "var(--series-2)", f: function (t) { return Math.min(alpha * Math.log(1 + (Math.E - 1) * t), alpha); } },
      { name: "ρ=1", color: "var(--series-3)", f: function (t) { return Math.min(alpha * t, alpha); } },
      { name: "ρ=2", color: "var(--series-4)", f: function (t) { return Math.min(alpha * t * t, alpha); } },
      { name: "ρ=3", color: "var(--series-5)", f: function (t) { return Math.min(alpha * t * t * t, alpha); } }
    ];
    var slider = document.getElementById("v81-t");
    var out = document.getElementById("v81-t-out");
    var read = document.getElementById("v81-readout");

    function draw() {
      host.innerHTML = "";
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 18, right: 28, bottom: 48, left: 78 },
        xLabel: "信息分数 t = I_k / I_max",
        yLabel: "累计消耗的 I 类错误",
        xDomain: [0, 1], yDomain: [0, 0.052],
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(3); }
      });
      chart.setScales([0, 1], [0, 0.052]).axes();

      fns.forEach(function (o) {
        var pts = [];
        for (var i = 0; i <= 120; i++) {
          var t = i / 120;
          pts.push([t, o.f(t)]);
        }
        chart.line(pts, { color: o.color, width: 2.3 });
      });

      var t = +slider.value;
      out.textContent = t.toFixed(2);
      chart.vline(t, { color: "var(--muted)", dash: "4 4" });
      var rows = [];
      fns.forEach(function (o) {
        var v = o.f(t);
        chart.dots([[t, v]], { color: o.color, r: 3.5 });
        rows.push(o.name + "：" + (100 * v).toFixed(2) + "%");
      });
      read.innerHTML = "<p>在 t=" + t.toFixed(2) + " 时，五条曲线分别累计花掉 " +
        rows.join("；") + " 的 α。</p>" +
        "<p>OBF 与 ρ=3 在 t=0.50 分别只花约 0.31% 与 0.63%；ρ=2 约 1.25%；ρ=1 为 2.50%，Pocock 约 3.10%。曲线越靠下，早期越保守、后期越集中。</p>";
    }

    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示**：OBF 曲线在 $t<0.3$ 几乎贴着 0，说明早期分析几乎不花 $\alpha$，因此早期边界很宽；Pocock 曲线接近线性，早期就花掉可观的一部分；$\rho$ 族按 $t^\rho$ 增长，$\rho=1$ 就是线性。**曲线越靠下，越像 OBF；越靠上，越像 Pocock。**

#### 8.2.2.3 膨胀因子 $R_{LD}$

在等距信息假设

\[
\mathcal I_k=\frac{k}{K}\mathcal I_{\max},\qquad k=1,\ldots,K
\tag{8.7}
\]

下，为在 $\theta=\pm\delta$ 处达到功效 $1-\beta$ 所需的 $\mathcal I_{\max}$ 与 $1/\delta^2$ 成正比，可写成

\[
\mathcal I_{\max}=R_{LD}(K,\alpha,\beta,\rho)\,\mathcal I_{f,2},
\]

其中

\[
\mathcal I_{f,2}=\frac{(z_{\alpha/2}+z_\beta)^2}{\delta^2}
\]

是固定样本双侧检验所需的信息。

表 8.1 给出 $\alpha=0.05$ 的 $R_{LD}$。节选：

| $K$ | $\rho=1$（功效 .8） | $\rho=2$（.8） | $\rho=3$（.8） | $\rho=1$（.9） | $\rho=2$（.9） | $\rho=3$（.9） |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 2 | 1.082 | 1.028 | 1.010 | 1.075 | 1.025 | 1.009 |
| 3 | 1.117 | 1.045 | 1.020 | 1.107 | 1.041 | 1.018 |
| 5 | 1.150 | 1.063 | 1.032 | 1.136 | 1.058 | 1.030 |
| 10 | 1.178 | 1.081 | 1.045 | 1.162 | 1.075 | 1.042 |
| 20 | 1.193 | 1.092 | 1.054 | 1.176 | 1.085 | 1.050 |

$\rho=3$ 的膨胀只有 1–5%，$\rho=1$ 则可达 19%。这解释了为什么实际试验偏好 $\rho=2$ 或 3。

### 8.2.3 检验的性质与例子

表 8.2/8.3 给出最大与期望样本量（以固定样本百分比表示）。节选 $\alpha=0.05$、功效 0.8：

| $K$ | 设计 | 最大 | $\theta=0$ | $0.5\delta$ | $\delta$ | $1.5\delta$ |
|---:|---|---:|---:|---:|---:|---:|
| 2 | $\rho=1$ | 108.2 | 106.9 | 102.1 | 85.0 | 64.8 |
| 5 | $\rho=1$ | 115.0 | 112.7 | 104.8 | 78.5 | 51.0 |
| 5 | $\rho=2$ | 106.3 | 105.1 | 99.3 | 78.8 | 55.0 |
| 5 | $\rho=3$ | 103.2 | 102.4 | 97.9 | 80.6 | 58.8 |
| 10 | $\rho=3$ | 104.5 | 103.4 | 97.9 | 77.8 | 54.6 |

与第 2 章表 2.7/2.8 比较：$\rho=1$ 的边界接近 Pocock，但最大样本量更小；$\rho=3$ 接近 OBF，但在 $\theta=1.5\delta$ 处的期望样本量更低。原书因此认为，没有必要使用更复杂的 (8.3)/(8.4) 去“精确模仿” Pocock 或 OBF。

#### 8.2.3.1 §8.2.2.4 的例子

两平行组，$\sigma_A^2=\sigma_B^2=4$，检验 $H_0:\mu_A=\mu_B$，$\alpha=0.05$，在 $\mu_A-\mu_B=\pm1$ 处功效 0.9。固定样本信息

\[
\mathcal I_{f,2}=\frac{(1.960+1.282)^2}{1^2}=10.51.
\]

每组 85 人可达到。若用 $\rho=2$、$K=10$，表 8.1 给 $R_{LD}(10,0.05,0.1,2)=1.075$，于是

\[
\mathcal I_{\max}=1.075\times10.51=11.30.
\]

因为 $\mathcal I=n/8$（每组 $n$ 人），$n=11.30\times8=90.4$，取每组 91 人。若每阶段每组收 10 人，10 组后达到 $\mathcal I_{\max}$。

若成本把总观测限制在 160（每组 80），最终信息只有

\[
\mathcal I_{10}=\frac{80}{8}=10.0.
\]

以 $\mathcal I_{\max}=10.0$ 实施，功效 0.9 对应的 $\delta$ 满足 $\mathcal I_{f,2}=10.0/1.075=9.30$，即 $\delta=1.06$。所以该设计在 $\pm1.06$ 处功效 0.9；在 $\pm1$ 处略低于 0.9。

#### 8.2.3.2 under-running 与 over-running

若外部约束迫使研究在第 $K$ 次分析停止，而 $\mathcal I_K<\mathcal I_{\max}$，称为 **under-running**。此时把剩余 I 类错误全部花在最后一次：

\[
\pi_K=\alpha-f(\mathcal I_{K-1}/\mathcal I_{\max}),
\]

再解 (8.1) 得 $c_K$。若 $\mathcal I_K>\mathcal I_{\max}$，称为 **over-running**；由于 $f(t)=\alpha$（$t\ge1$），程序在 $\mathcal I_k\ge\mathcal I_{\max}$ 的分析自动停止，功效通常高于设计值。

原书例子：若 10 组中每组 8–9 人交替，总数 85/组，$\mathcal I_{10}=10.62$，功效降到 0.89；若每组 12 人，第 8 次分析 $\mathcal I_8=12.0$，功效升到 0.91。

#### 8.2.3.3 功效对信息序列的稳健性

表 8.4 设计假设 $\tilde K$ 个等距信息，实际信息为

\[
\mathcal I_k=\pi(k/\tilde K)^r\mathcal I_{\max}.
\]

$\pi$ 控制最终信息是设计值的比例，$r$ 控制间距。主要结论：

- 只要 $\pi=1$（最终达到 $\mathcal I_{\max}$），实际功效与 0.9 的偏差不超过 0.002；
- $\pi=0.9$（under-running）时功效低于 0.9，$\pi=1.1$ 时高于 0.9，但偏离比显著性水平进路小；
- 一旦分析次数与最终信息固定，$r$ 的影响很小。

表 8.5 则改变分析次数 $K$ 而保持等距：分析次数少于计划时功效略高，多于计划时略低。原书据此说：**可以按等距信息设计，即使实际信息序列很不相同。**

### 交互演示：图 8.2　under-running / over-running 对功效的影响

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 8.2　最终信息偏离设计值时的实际功效（ρ=2，K=5，目标 0.9）</p>
    <p class="viz-sub">横轴 π 是“最终信息 / 设计最大信息”。π=0.9 为 under-running，π=1.1 为 over-running。三条线对应信息间距 r=0.8、1、1.25。数据取自原书表 8.4 的 ρ=2、K=5 列。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v82-r">信息间距 r</label>
        <select id="v82-r">
          <option value="all" selected>三条一起</option>
          <option value="0.8">r = 0.8（前松后紧）</option>
          <option value="1">r = 1（等距）</option>
          <option value="1.25">r = 1.25（前紧后松）</option>
        </select>
      </div>
    </div>
    <div id="v82-chart"></div>
    <div class="viz-readout" id="v82-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>r = 0.8</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>r = 1</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>r = 1.25</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v82-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var pi = [0.9, 1.0, 1.1];
    var data = {
      "0.8": [0.873, 0.899, 0.922],
      "1":   [0.874, 0.900, 0.918],
      "1.25":[0.874, 0.900, 0.921]
    };
    var colors = { "0.8": "var(--series-1)", "1": "var(--series-2)", "1.25": "var(--series-3)" };
    var sel = document.getElementById("v82-r");
    var read = document.getElementById("v82-readout");
    var chart = new S.Chart(host, {
      height: 330,
      margin: { top: 18, right: 30, bottom: 48, left: 76 },
      xLabel: "π = 最终信息 / 设计最大信息",
      yLabel: "实际功效",
      xDomain: [0.88, 1.12], yDomain: [0.86, 0.93],
      xTickValues: [0.9, 1.0, 1.1], yTicks: 5,
      xFormat: function (v) { return v.toFixed(1); },
      yFormat: function (v) { return v.toFixed(2); }
    });
    chart.setScales([0.88, 1.12], [0.86, 0.93]).axes();
    chart.hline(0.9, { color: "var(--muted)", dash: "5 4" });
    chart.label(0.885, 0.902, "目标 0.90", { color: "var(--muted)", align: "left" });

    function draw() {
      // 清空重画：用 chart 的 svg 组清掉除坐标轴外的内容较麻烦，这里直接重建
      var parent = host;
      parent.innerHTML = "";
      chart = new S.Chart(host, {
        height: 330,
        margin: { top: 18, right: 30, bottom: 48, left: 76 },
        xLabel: "π = 最终信息 / 设计最大信息",
        yLabel: "实际功效",
        xDomain: [0.88, 1.12], yDomain: [0.86, 0.93],
        xTickValues: [0.9, 1.0, 1.1], yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0.88, 1.12], [0.86, 0.93]).axes();
      chart.hline(0.9, { color: "var(--muted)", dash: "5 4" });
      chart.label(0.885, 0.902, "目标 0.90", { color: "var(--muted)", align: "left" });

      var keys = sel.value === "all" ? ["0.8", "1", "1.25"] : [sel.value];
      keys.forEach(function (k) {
        var pts = pi.map(function (x, i) { return [x, data[k][i]]; });
        chart.line(pts, { color: colors[k], width: 2.4 });
        chart.dots(pts, { color: colors[k], r: 4 });
      });
      var v = sel.value === "all" ? "三条线" : "r=" + sel.value;
      read.innerHTML = "<p><b>" + v + "：</b>π=0.9 时功效约 0.873–0.874（比目标低 0.026–0.027）；π=1.0 时约 0.899–0.900；π=1.1 时约 0.918–0.922（高 0.018–0.022）。</p>" +
        "<p>I 类错误在所有情况下都恰好是 0.05；变化的只是实际功效。这就是“用功效吸收信息序列的不确定性”的含义。</p>";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示**：先看 π=1 的三个点，它们几乎压在 0.90 上；再看 π=0.9 的三个点，全部低于 0.90；π=1.1 全部高于 0.90。三条线的差异（不同 $r$）很小。**最终信息是否达到设计值，比信息如何分布更重要。**

### 8.2.4 最长时限试验

如果最终信息高度不可预测，以 $\mathcal I_{\max}$ 定义设计可能不现实：目标可能永远达不到，也可能很早就被超过。最长时限试验固定试验持续时间 $T_{\max}$，在每次分析 $k$ 时用**当前对最终信息的估计** $\hat{\mathcal I}_K^{(k)}$ 计算累计消耗：

\[
\pi_k=f\left(\frac{\mathcal I_k}{\hat{\mathcal I}_K^{(k)}}\right)
-f\left(\frac{\mathcal I_{k-1}}{\hat{\mathcal I}_K^{(k-1)}}\right).
\tag{8.8}
\]

Lan–Lachin (1990)、Kim–Boucher–Tsiatis (1995) 把这种方法用于生存研究。

更简单的替代是**按日历时间消耗**：

\[
\pi_k=f\left(\frac{T_k}{T_{\max}}\right)
-f\left(\frac{T_{k-1}}{T_{\max}}\right),
\tag{8.9}
\]

其中 $T_k$ 是第 $k$ 次分析距试验开始的时间。只要信息随时间大致均匀积累，这种做法就把 $\alpha$ 按信息增量成比例地花掉。协方差仍由信息比给出；在第 $k$ 次分析时，$\operatorname{Cov}(Z_{k_1},Z_{k_2})=\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$ 对 $k_1<k_2\le k$ 已知，足以解 (8.1)。

**BHAT 例子。** $\beta$-受体阻滞剂心脏病发作试验，计划 48 个月，3837 名患者，六次分析在 11、16、21、28、34、40 个月。取 $f(t)=\alpha\min(t,1)$、$\alpha=0.05$，按日历时间消耗。原书报告边界

\[
(c_1,\ldots,c_6)=(2.53,2.59,2.63,2.50,2.51,2.47),
\]

观测的对数秩统计量为 $(1.68,2.24,2.37,2.30,2.34,2.82)$，第六次越过边界，拒绝 $H_0$。边界在 2.47–2.63 之间，接近 Pocock 型，因为线性消耗对应 $\rho=1$。

### 8.2.5 关于“信息时间”的说明

有些作者把 $t$ 称为“信息时间”，分母可能是：

1. 设计时指定的目标 $\mathcal I_{\max}$；
2. 当前对最终信息 $\mathcal I_K$ 的估计 $\hat{\mathcal I}_K^{(k)}$；
3. 日历时间 $T_k/T_{\max}$。

这三种含义不同。原书建议直接说“信息分数”，并明确分母是什么，避免“信息时间”一词的歧义。

### 8.2.6 允许提前接受 $H_0$ 的内楔

错误消耗也可用于双侧内楔：用 $f(t)$ 消耗 I 类错误，用 $g(t)$ 消耗 II 类错误，$f(0)=g(0)=0$，$f(t)=\alpha$、$g(t)=\beta$（$t\ge1$）。停止规则仍为 (6.1)，$(a_k,b_k)$ 满足

\[
\Pr_{\theta=0}\{|Z_1|<b_1,\ldots,|Z_{k-1}|<b_{k-1},|Z_k|\ge b_k\}=\pi_k,
\]

\[
\Pr_{\theta=\pm\delta}\{|Z_1|<a_1,\ldots,|Z_{k-1}|<a_{k-1},|Z_k|<a_k\}=\pi_k^{(II)}.
\]

若希望前几次分析不宣布等效，可令 $g(t)=0$ 直到 $t>t^*$。极端情形是 Gould (1983) 的“放弃无望之举”：外边界全为无穷大，只在无效时提前停止，即 $f(t)=0$（$0<t<1$）、$f(1)=\alpha$。

---

## 8.3 具有约束性无效边界的单侧检验

### 8.3.1 错误消耗表述

检验 $H_0:\theta\le0$ 对 $H_A:\theta>0$，$\alpha$ 为 I 类错误，在 $\theta=\delta$ 处功效 $1-\beta$。指定 $\mathcal I_{\max}$ 与两个消耗函数 $f,g$，满足 $f(0)=g(0)=0$，$f(t)=\alpha$、$g(t)=\beta$（$t\ge1$）。I 类错误分配：

\[
\pi_{1,1}=f(t_1),\qquad
\pi_{1,k}=f(t_k)-f(t_{k-1}),
\tag{8.10}
\]

II 类错误分配：

\[
\pi_{2,1}=g(t_1),\qquad
\pi_{2,k}=g(t_k)-g(t_{k-1}).
\tag{8.11}
\]

边界 $(a_k,b_k)$ 由两个方程定义：

\[
\Pr_{\theta=0}\{a_1<Z_1<b_1,\ldots,a_{k-1}<Z_{k-1}<b_{k-1},\,Z_k\ge b_k\}=\pi_{1,k},
\tag{8.12}
\]

\[
\Pr_{\theta=\delta}\{a_1<Z_1<b_1,\ldots,a_{k-1}<Z_{k-1}<b_{k-1},\,Z_k<a_k\}=\pi_{2,k}.
\tag{8.13}
\]

依次从 $a_1,b_1$ 开始解。若到 $\mathcal I_k\ge\mathcal I_{\max}$ 仍未停止，最后一次分析 $K$ 由 (8.12) 解出 $b_K$，并令 $a_K=b_K$。

若 under-running，最终分析 $K$ 的 I 类错误增量改为

\[
\pi_{1,K}=\alpha-f(\mathcal I_{K-1}/\mathcal I_{\max}),
\tag{8.14}
\]

再解 (8.12)，令 $a_K=b_K$。若在某个 $\mathcal I_k<\mathcal I_{\max}$ 处解出 $a_k>b_k$，也可提前终止：取该 $k$ 为最终分析，令 $a_K=b_K$。

### 8.3.2 $\rho$ 族与表 8.6

取

\[
f(t)=\min\{\alpha t^{\rho_1},\alpha\},
\qquad
g(t)=\min\{\beta t^{\rho_2},\beta\}.
\tag{8.15}
\]

通常取 $\rho_1=\rho_2=\rho$。在等距信息下选择 $\mathcal I_{\max}$ 使 $a_K=b_K$，误差恰好为 $\alpha,\beta$。定义

\[
\mathcal I_{\max}=R_{OS}(K,\alpha,\beta,\rho)\,\mathcal I_{f,1},
\qquad
\mathcal I_{f,1}=\frac{(z_\alpha+z_\beta)^2}{\delta^2}.
\]

表 8.6 节选（$\alpha=0.025$）：

| $K$ | $\rho=2$, 功效 .8 | $\rho=3$, 功效 .8 | $\rho=2$, 功效 .9 | $\rho=3$, 功效 .9 |
|---:|---:|---:|---:|---:|
| 2 | 1.043 | 1.015 | 1.044 | 1.016 |
| 3 | 1.070 | 1.029 | 1.072 | 1.031 |
| 4 | 1.087 | 1.039 | 1.089 | 1.042 |
| 5 | 1.098 | 1.047 | 1.100 | 1.049 |
| 10 | 1.124 | 1.065 | 1.126 | 1.068 |
| 20 | 1.138 | 1.076 | 1.141 | 1.079 |

在 $K=5$ 时，$\rho=2$ 约增加 10%，$\rho=3$ 约增加 5%。原书没有列 $\rho=1$，因为它的最大信息量比固定样本高 14%（$K=2$）到 32%（$K=10$），不值得。

表 8.7–8.9 给出期望样本量。与第 5 章幂函数族比较：在相同最大样本量下，$\rho$ 族的期望样本量在 $\theta=\delta$ 处显著更低，在 $\theta=0,\delta/2$ 处相近或更低。原书认为它接近最优。

### 8.3.3 只提前接受 $H_0$

若希望阳性结果也继续到完成，以便收集安全性与亚组信息，可令

\[
f(t)=0\ (0<t<1),\qquad f(t)=\alpha\ (t\ge1).
\]

于是 $b_1=\cdots=b_{K-1}=+\infty$，只有下边界可以在期中终止。Gould (1983) 称这种策略为“放弃无望之举”。此时仍要指定 $g(t)$ 来分配 $\beta$。

---

## 8.4 无无效边界或非约束性无效边界

### 8.4.1 完全没有无效边界

若忽略下边界，I 类错误只由上边界控制。指定 $f(t)$，分配

\[
\pi_{1,1}=f(t_1),\qquad
\pi_{1,k}=f(t_k)-f(t_{k-1}),
\tag{8.16}
\]

上边界由

\[
\Pr_{\theta=0}\{Z_1<b_1,\ldots,Z_{k-1}<b_{k-1},\,Z_k\ge b_k\}=\pi_{1,k}
\tag{8.17}
\]

依次解出。在等距信息下，选择 $\mathcal I_{\max}$ 使

\[
\Pr_{\theta=\delta}\{Z_k>b_k\ \text{对某个}\ k\}=1-\beta.
\tag{8.18}
\]

膨胀因子记为 $R_{NoFB}(K,\alpha,\beta,\rho)$，表 8.10。$\rho=3$、$K=5$、功效 0.9 时为 1.030；比有约束性无效边界的 1.049 小，因为没有无效停止会“浪费”信息。

但代价是：在 $\theta=0$ 或 $\delta/2$ 处，期望样本量接近固定样本，可能在一项注定阴性的研究上耗尽资源。原书因此不建议完全没有无效边界，而是建议设置**非约束性**无效边界作为指导。

### 8.4.2 非约束性无效边界

上边界仍由 (8.17) 确定。另指定 II 类错误消耗函数 $g(t)$，下边界 $a_k$ 满足

\[
\Pr_{\theta=\delta}\{a_1<Z_1<b_1,\ldots,a_{k-1}<Z_{k-1}<b_{k-1},\,Z_k\le a_k\}=\pi_{2,k}.
\tag{8.19}
\]

膨胀因子记为 $R_{NBF}(K,\alpha,\beta,\rho)$，表 8.12。$\rho=3$、$K=5$、功效 0.9 时为 1.068，高于 $R_{OS}=1.049$。

非约束性的含义：即使越过了下边界，试验仍可继续；若最终越过上边界，仍可合法拒绝 $H_0$。代价是：若真的遵守下边界停止，I 类错误会低于 $\alpha$（保守），功效会略低于设计值。原书认为，约束性与非约束性设计的性能差异很小（期望样本量相差 1–2%），因此非约束性没有严重劣势。

---

## 8.5 分析的数据依赖时机

错误消耗的灵活性使其看似可以“看着数据决定下次什么时候分析”。但第 8.1 节的条件独立性是精确性的前提。若 $ \mathcal I_k $ 依赖 $Z_1,\ldots,Z_{k-1}$，条件分布不再是 (3.1)，I 类错误可能膨胀。

原书的三阶段例子：每次一组单位信息，$Z_1\sim N(\theta,1)$、$Z_2\sim N(\theta\sqrt2,1)$、$Z_3\sim N(\theta\sqrt3,1)$。$\alpha=0.05$、$\mathcal I_{\max}=3$、$f(t)=\min(\alpha t,\alpha)$ 的双侧边界为

\[
|Z_1|\ge2.394,\quad |Z_2|\ge2.294,\quad |Z_3|\ge2.200.
\]

现在假设研究者规定：若 $|Z_1|<1.2$，跳过第二次分析，把第 2、3 组合并，只做一次分析。此时第三次的临界值变为 2.076（因为只观测到 $Z_1,Z_3$）。完整的检验为：

- $|Z_1|\ge2.394$：拒绝；
- $1.2\le|Z_1|<2.394$：观测 $Z_2$，若 $|Z_2|\ge2.294$ 拒绝，否则观测 $Z_3$；
- $|Z_1|<1.2$：合并第 2、3 组，若 $|Z_3|\ge2.076$ 拒绝。

数值积分给出 I 类错误 **0.0525**，比 0.05 高。类似的四阶段程序（$|Z_1|<1.2$ 合并 2、3 组，$|Z_2|<1.2$ 合并 3、4 组）为 **0.0522**。影响不大，但确实存在。

原书引用的其他结论：

- Lan–DeMets (1989b) 用模拟研究“接近边界时增加分析频率”，未发现严重失真，但扰动可能与模拟标准误同量级。
- 从成组序贯切换到连续监测不会自动带来有用的提前停止收益；分析次数超过 5–10 后，期望样本量下降很有限。
- Proschan–Follman–Waclawiw (1992)：只要错误作为信息或日历时间的**平滑函数**消耗，I 类错误对偏离方案稳健；用不连续消耗函数或 Slud–Wei 的迂回实施，可能膨胀两倍以上。
- Fleming–DeMets (1993)：方案中必须完整、清楚地预先指定消耗函数。中途改成“当 $|Z_k|$ 首次超过 $z_{\alpha/2}$ 时花完全部 $\alpha$”会使 I 类错误严重膨胀。

> **作者观点**：最大信息量设计的一个被低估的优点是——**“继续到 $\mathcal I_{\max}$”这条规则在设计阶段就写死了**，因此不会出现“研究进行到一半再改设计”的可信度问题。它和 Fleming–Harrington–O'Brien 的延长研究提议动机相同，但程序上是预先规定的。

---

## 8.6 用于处理滋扰参数的信息监查

### 8.6.1 一般方法

当 $\mathcal I_k$ 依赖未知滋扰参数时，在每次分析 $k$ 用累积数据估计 $\hat{\mathcal I}_k$，把 (8.2)、(8.10)–(8.11)、(8.16) 中的 $\mathcal I_k$ 替换为 $\hat{\mathcal I}_k$。目标 $\mathcal I_{\max}$ 仍由设计阶段的错误率、消耗函数与预期信息模式决定，不依赖滋扰参数的真值。

只要估计的信息量不受治疗效应估计影响，I 类错误仍精确为 $\alpha$；功效会因信息估计误差而围绕设计值波动。这与 Chow–Robbins (1965) 固定宽度置信区间的完全序贯程序精神相同。

### 8.6.2 未知方差的正态应答

#### 8.6.2.1 方法

两平行组，共同方差 $\sigma^2$。效应 $\theta=\mu_A-\mu_B$ 的信息为

\[
\mathcal I=\left(\frac{\sigma^2}{n_A}+\frac{\sigma^2}{n_B}\right)^{-1}.
\tag{8.20}
\]

方差未知时，第 $k$ 次分析用合并方差

\[
s_k^2=\frac{\sum_{i=1}^{n_{Ak}}(X_{Ai}-\bar X_{Ak})^2+\sum_{i=1}^{n_{Bk}}(X_{Bi}-\bar X_{Bk})^2}{n_{Ak}+n_{Bk}-2}.
\tag{8.21}
\]

估计信息

\[
\hat{\mathcal I}_k=\left(\frac{s_k^2}{n_{Ak}}+\frac{s_k^2}{n_{Bk}}\right)^{-1}.
\]

把 Z 边界的显著性水平应用到 $t$ 统计量

\[
T_k=\frac{\bar X_{Ak}-\bar X_{Bk}}{s_k\sqrt{n_{Ak}^{-1}+n_{Bk}^{-1}}}.
\tag{8.22}
\]

具体做法：由 (8.1) 得到 Z 边界 $c_k$ 后，把 $c_k$ 转成显著性水平 $2\{1-\Phi(c_k)\}$，再与 $t_{\nu_k}$ 的相应分位数比较。**不要**直接把 $T_k$ 与 $c_k$ 比较；原书模拟发现，在中等样本量下这会膨胀 I 类错误。

#### 8.6.2.2 例 2：未知方差

仍用 §8.2.2.4 的设定：$\alpha=0.05$、在 $\pm1$ 处功效 0.9、$\rho=2$、$K=10$、$\mathcal I_{\max}=11.30$。初始 $s_0^2=4.0$，每组目标 $n_{\max}^{(0)}=91$，第一次分析每组 10 人。

| 分析 | $n_k$ | $\hat\theta_k$ | $s_k^2$ | $\hat{\mathcal I}_k$ | $t_k$ | $\pi_k$ | $c_k$ | $T_k$ | 临界 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 10 | 1.16 | 4.5 | 1.11 | .098 | .00048 | 3.49 | 1.22 | 4.25 |
| 2 | 21 | 1.39 | 4.4 | 2.39 | .211 | .00175 | 3.11 | 2.15 | 3.33 |
| 3 | 31 | 1.48 | 4.1 | 3.78 | .335 | .00337 | 2.87 | 2.88 | 2.97 |
| 4 | 40 | 1.52 | 4.6 | 4.35 | .385 | .00181 | 2.86 | 3.17 | 3.01 |

第四次 $T_4=3.17>3.01$，拒绝 $H_0$。

每次分析后按新 $s_k^2$ 重估目标样本量：

\[
\hat n_{\max}^{(k)}=2s_k^2\mathcal I_{\max}.
\]

例如 $s_1^2=4.5$ → 101.7，剩余 9 次分析，每组下一组 $m_2=(101.7-10)/9=10.2\to11$。后续 $m_3=10$、$m_4=9$。

**两个警告：**

1. **方差估计的向下偏倚。** 若某次 $s_k^2$ 偏高，后续样本量增大，最终方差估计可能被拉低；若 $s_k^2$ 偏低，后续样本量小，没有机会纠正。最终 $s_K^2$ 向下偏，$t$ 统计量分母偏小，I 类错误可能膨胀。第 18 章与 23.3 节的组合检验可以完全避免这个问题。
2. **信息估计可能下降。** 由于 $\chi^2$ 方差大，可能出现 $\hat{\mathcal I}_k<\hat{\mathcal I}_{k-1}$。例如 $n_1=10,n_2=20$ 时概率约 0.013。处理：该次分析不分配 I 类错误，自动继续；若最终分析仍下降，用 $\operatorname{Cov}(Z_{K-1},Z_K)=\sqrt{n_{K-1}/n_K}$ 消耗剩余 $\alpha-f(\hat{\mathcal I}_{K-1})$。

若两组方差不等，可分别用 $s_{Ak}^2,s_{Bk}^2$，信息为

\[
\hat{\mathcal I}_k=\left(\frac{s_{Ak}^2}{n_{Ak}}+\frac{s_{Bk}^2}{n_{Bk}}\right)^{-1},
\]

并用 Welch–Satterthwaite 自由度。

### 8.6.3 二分类应答

#### 8.6.3.1 例 3：优效性

主要终点为 30 天内再入院或死亡。$p_A,p_B$ 为两治疗再入院率，$\theta=p_A-p_B$。检验 $H_0:\theta\le0$ 对 $\theta>0$，$\alpha=0.025$，在 $\theta=\delta=0.05$ 处功效 0.9。固定样本信息

\[
\mathcal I_{f,1}=\frac{(1.960+1.282)^2}{0.05^2}=4203.0.
\tag{8.23}
\]

等样本量 $n_A=n_B=n$ 时

\[
\mathcal I_{f,1}=\left[\frac{p_A(1-p_A)}{n}+\frac{p_B(1-p_B)}{n}\right]^{-1}.
\tag{8.24}
\]

取 $p_A=0.25,p_B=0.20$，得 $n=1461$/组。用 $\rho=3$、$K=5$，表 8.6 给 $R_{OS}=1.049$：

\[
\mathcal I_{\max}=1.049\times4203.0=4409.9.
\tag{8.25}
\]

在 $p_A=.25,p_B=.20$ 下需 $n=1533$/组，分 5 组每组约 307 人。设计边界：

\[
(a_1,\ldots,a_5)=(-1.671,-0.415,0.501,1.275,2.012),
\]

\[
(b_1,\ldots,b_5)=(3.540,2.974,2.605,2.306,2.012).
\tag{8.26}
\]

实际信息估计：

\[
\hat{\mathcal I}_k=\left[\frac{\hat p_{Ak}(1-\hat p_{Ak})}{n_{Ak}}
+\frac{\hat p_{Bk}(1-\hat p_{Bk})}{n_{Bk}}\right]^{-1}.
\]

表 8.15 的三次分析：

| 分析 | $n_A,n_B$ | $y_A,y_B$ | $\hat\theta_k$ | $\hat{\mathcal I}_k$ | $t_k$ | $a_k$ | $b_k$ | $Z_k$ |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 310,306 | 73,70 | .0067 | 864.1 | .196 | −1.704 | 3.556 | .198 |
| 2 | 612,602 | 152,147 | .0042 | 1635.0 | .371 | −0.577 | 3.048 | .169 |
| 3 | 955,950 | 240,232 | .0071 | 2555.6 | .580 | 0.417 | 2.636 | .359 |

第三次 $Z_3=0.359<0.417$，越过下边界，因无效停止。因为下边界被视为约束性，此后不能再拒绝 $H_0$。

**关于例 3 的注记。** 新治疗可能有一些益处（不良事件少、住院短、成本低），监查委员会可能希望继续。但继续后若越过上边界，不能合法拒绝 $H_0$：I 类错误的计算假设下边界约束性。事后看，申办方应考虑非约束性无效边界（例 4），或直接设计非劣效性试验（例 5）。

#### 8.6.3.2 例 4：非约束性无效边界

**完全没有无效边界：** 用 $\rho_1=3$ 消耗 I 类错误，上边界由 (8.17) 解出：

\[
(b_1,\ldots,b_5)=(3.540,2.974,2.605,2.306,2.045).
\tag{8.27}
\]

与 (8.26) 相比，$b_2,b_3,b_4$ 到小数点后三位相同，只有 $b_5$ 从 2.012 变为 2.045。目标信息

\[
\mathcal I_{\max}=R_{NoFB}(5,0.025,0.1,3)\times4203.0
=1.030\times4203.0=4327.9.
\]

**非约束性下边界：** 仍用 (8.27) 的上边界，另取 $g(t)=\beta t^3$，由 (8.19) 解下边界。目标信息

\[
\mathcal I_{\max}=R_{NBF}(5,0.025,0.1,3)\times4203.0
=1.068\times4203.0=4487.3.
\]

若实际遵守下边界，功效 0.9；若越过下边界后继续并最终越过上边界，仍可合法拒绝 $H_0$，I 类错误不超过 $\alpha$。

#### 8.6.3.3 例 5：非劣效性

$H_I:p_A-p_B\le-0.05$ 对 $H_E:p_A-p_B>-0.05$，$\alpha=0.025$，在 $\theta=0$ 处功效 0.9。固定样本信息同为 4203.0；在 $p_A=p_B=.25$ 下 $n=1577$/组，高于优效性的 1461。

用 $\rho=3$、$K=5$、$R_{OS}=1.049$，$\mathcal I_{\max}=4409.9$，$p_A=p_B=.25$ 时需 1654/组，5 组每组 331。检验统计量改为

\[
Z_k=(\hat\theta_k+0.05)\sqrt{\hat{\mathcal I}_k}.
\]

用表 8.15 的同一批数据，得到

\[
(Z_1,Z_2,Z_3)=(1.667,2.191,2.886).
\]

第三次 $Z_3=2.886>b_3=2.636$，拒绝 $H_I$，接受非劣效。前两次继续。这个例子说明：**同一批数据，用不同假设可以得出不同结论**；非劣效的 $Z$ 加了 0.05 的平移。

### 8.6.4 生存数据

#### 8.6.4.1 对数秩的信息

比例风险模型，标准治疗风险率是新治疗的 $\lambda$ 倍，$\theta=\log\lambda$。检验 $H_0:\lambda\le1$ 对 $\lambda>1$，即 $\theta\le0$ 对 $\theta>0$。对数秩统计量 $S_k$ 的方差近似为信息：

\[
\mathcal I_k\approx d_k/4,
\]

$d_k$ 是第 $k$ 次分析时累计事件数。若两组风险人数相近且 $\lambda\approx1$，该近似很准。信息取决于事件数，因此需要根据入组模式与事件率预测分析时点；但**看疗效估计的人不能参与定时**。

#### 8.6.4.2 例 6：生存试验

新治疗降低 MACE 风险。对照组风险率 0.0015/月，目标 $\lambda=1.25$（即新治疗风险为对照的 1/1.25=0.8），$\theta=\log1.25=0.223$。$\alpha=0.025$、功效 0.9、$\rho=2$、$K=4$。固定样本信息

\[
\mathcal I_{f,1}=\frac{(1.960+1.282)^2}{0.223^2}=211.0.
\]

表 8.6 给 $R_{OS}(4,0.025,0.1,2)=1.089$，故

\[
\mathcal I_{\max}=1.089\times211.0=229.8.
\]

需要事件数 $4\times229.8=919$。在平均事件率 $0.00135$/月下，需要 $919/0.00135=681{,}000$ 人月。若每月入组 465 人、入组 36 个月、再随访 24 个月，共 16,740 人，预计在 $\lambda=1.25$ 下约 684,000 人月；第 21、39、50、60 个月的事件数约 230、460、705、925。

实际入组较慢（400/月）、对照事件率较低（0.0014/月），入组延长到 42 个月，分析在第 22、43、54、64 个月。表 8.16 的数据显示前三次 $Z_k$ 都在继续域，第四次拒绝 $H_0$。注意 $Z_2,Z_3$ 略高于 1.96，但在成组序贯设计中不足以提前停止；若第三次 $Z_3>2.435$，会提前公布结果，尽管入组已完成、样本量不会再减少。

---

## 8.7 错误消耗检验的计算

设计阶段的边界可以一次算完；错误消耗边界必须在每次分析、观测到 $\mathcal I_k$ 后计算。核心是子分布函数

\[
G_k(z;\theta)=\Pr_\theta\{T\ge k,\ Z_k\le z\}
\]

及其导数 $g_k(z;\theta)$。

双侧检验：

\[
G_k(z;\theta)=\Pr_\theta\{|Z_1|<c_1,\ldots,|Z_{k-1}|<c_{k-1},\,Z_k\le z\}.
\]

依次解

\[
G_k(-c_k;0)=\pi_k/2,\qquad k=1,\ldots,K.
\tag{8.28}
\]

$k=1$ 时 $c_1=\Phi^{-1}(1-\pi_1/2)$。后续用 Armitage–McPherson–Rowe 递推：

\[
\frac{Z_k}{\sqrt{\mathcal I_k}}-\frac{Z_{k-1}}{\sqrt{\mathcal I_{k-1}}}
\sim N(\theta\Delta_k,\Delta_k),
\qquad
\Delta_k=\mathcal I_k-\mathcal I_{k-1}.
\]

单侧约束性无效边界：继续域 $C_k=(a_k,b_k)$，子分布为

\[
G_k(z;\theta)=\Pr_\theta\{a_1<Z_1<b_1,\ldots,a_{k-1}<Z_{k-1}<b_{k-1},\,Z_k\le z\},
\]

边界由

\[
\int_{b_k}^{\infty}g_k(z;0)\,dz=\pi_{1,k},
\qquad
\int_{-\infty}^{a_k}g_k(z;\delta)\,dz=\pi_{2,k}
\]

解出。无无效边界时 $\pi_1=\cdots=\pi_{K-1}=0$，故 $b_1=\cdots=b_{K-1}=+\infty$。非约束性无效边界则同时维护两个子密度：一个在 $\theta=0$ 下只截断上边界，一个在 $\theta=\delta$ 下截断上下边界。

---

## 案例：慢入组试验的信息监查（教学构造）

> 本案例的数据与情景为教学构造，不是原书数据。

某两臂试验，主要终点为连续变量，计划 $\alpha=0.05$（双侧）、在 $\delta=0.4$ 处功效 0.9，$\sigma=1.2$。固定样本信息

\[
\mathcal I_{f,2}=\frac{(1.96+1.282)^2}{0.4^2}=65.72.
\]

采用 $\rho=2$、$K=5$ 的错误消耗设计。表 8.1 给 $R_{LD}(5,0.05,0.1,2)=1.058$，故

\[
\mathcal I_{\max}=1.058\times65.72=69.53.
\]

每臂样本量 $n=\mathcal I_{\max}\times2\sigma^2=69.53\times2.88=200.2$，取 201/臂。

### 问题与解答

**问题 1：第一次分析时只有 60/臂，信息分数是多少？**

两臂等样本量时 $\mathcal I=n/(2\sigma^2)=60/2.88=20.83$，$t_1=20.83/69.53=0.300$。$\rho=2$ 的累计消耗 $f(t)=0.05\times0.300^2=0.0045$，所以第一次最多花 0.45% 的 $\alpha$。

**问题 2：若第一次实际 $s_1^2=1.6$，估计信息怎么变？**

$\hat{\mathcal I}_1=60/(2\times1.6)=18.75$，$t_1=0.270$，$\pi_1=0.05\times0.270^2=0.00365$。方差比预期大，信息比预期少，第一次消耗更少。

**问题 3：按估计信息，目标样本量应调到多少？**

$\hat n_{\max}^{(1)}=2s_1^2\mathcal I_{\max}=2\times1.6\times69.53=222.5$，取 223/臂。剩余 4 次分析，每组下一次 $m_2=(223-60)/4=40.75$，取 41。

**问题 4：若最终只做到 180/臂，会怎样？**

最终信息 $180/3.2=56.25$，低于 $\mathcal I_{\max}=69.53$，属于 under-running。最终分析把剩余 $\alpha-f(\mathcal I_4/\mathcal I_{\max})$ 全部花掉，I 类错误仍为 0.05，但功效低于 0.9。若实际 $s^2$ 接近 1.44（设计值），功效约 0.84。

**问题 5：能不能因为第一次疗效很好就增加分析次数？**

不能。分析次数可以依赖已观测的信息量，但不能依赖 $\hat\theta$。否则条件分布 (3.1) 不成立，I 类错误可能膨胀（§8.5 的例子是 0.0525）。

**问题 6：若伦理上希望尽早停止无效，应选哪种设计？**

用单侧约束性无效边界（§8.3），或至少非约束性无效边界（§8.4）。前者 I 类错误精确、功效可设计；后者允许越过无效后继续，但 I 类错误保守、最大信息量略高。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 8.1　$\pi_k$ 与名义水平</div>
<p>为什么 (8.1) 中的 $\pi_k$ 不是第 $k$ 次分析的名义显著性水平？请用“无条件/条件”解释。</p>
<details><summary>展开答案</summary>
<div><p>$\pi_k$ 是无条件概率：从试验开始到第 $k$ 次分析、前面所有分析都未停止、且在第 $k$ 次拒绝的概率。名义水平 $2\{1-\Phi(c_k)\}$ 是假设只做这一次分析时的尾概率，不考虑前面已经停止的路径。两者数值不同；只有 $k=1$ 时 $\pi_1=2\{1-\Phi(c_1)\}$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.2　信息分数</div>
<p>某试验 $\mathcal I_{\max}=80$，第三次分析 $\mathcal I_3=28$。求 $t_3$。若 $f(t)=0.05t^2$，前两次累计消耗 0.004，第三次应消耗多少？</p>
<details><summary>展开答案</summary>
<div><p>$t_3=28/80=0.35$。$f(0.35)=0.05\times0.1225=0.006125$。第三次增量 $=0.006125-0.004=0.002125$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.3　OBF 消耗函数</div>
<p>取 $\alpha=0.05$，计算 $f_{OBF}(0.25)$ 与 $f_{OBF}(1)$。它为什么在早期几乎不花 $\alpha$？</p>
<details><summary>展开答案</summary>
<div><p>$z_{\alpha/4}=\Phi^{-1}(0.9875)=2.241$。$f(0.25)=4-4\Phi(2.241/0.5)=4-4\Phi(4.482)\approx4-4(0.999996)=0.000015$。$f(1)=4-4\Phi(2.241)=4-4(0.9875)=0.05$。早期 $z_{\alpha/4}/\sqrt t$ 很大，$\Phi$ 接近 1，所以几乎不消耗；这对应很宽的早期边界。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.4　$R_{LD}$ 与样本量</div>
<p>固定样本 $\mathcal I_{f,2}=12$，取 $K=5$、$\rho=3$、功效 0.9。查表 8.1 求 $\mathcal I_{\max}$，并说明为什么它只比固定样本高约 3%。</p>
<details><summary>展开答案</summary>
<div><p>$R_{LD}(5,0.05,0.1,3)=1.030$，$\mathcal I_{\max}=12.36$，高 3.0%。$\rho=3$ 的消耗函数早期极省、后期集中，边界接近 OBF；OBF 的膨胀因子在 $K=5$ 时约 1.026，所以错误消耗版也很小。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.5　under-running</div>
<p>设计 $\mathcal I_{\max}=50$，实际最终 $\mathcal I_K=45$。已知第 $K-1$ 次累计消耗 $f(t_{K-1})=0.03$。最后一次应分配多少 $\alpha$？</p>
<details><summary>展开答案</summary>
<div><p>$\pi_K=\alpha-f(t_{K-1})=0.05-0.03=0.02$。若按原计划 $f(1)-f(t_{K-1})$ 也是 0.02；但如果 $t_{K-1}$ 因 under-running 更小，$\pi_K$ 会更大。这里关键是：剩余 $\alpha$ 必须在最后一次全部花完，否则总 I 类错误小于 0.05，浪费了错误预算。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.6　BHAT 的边界</div>
<p>BHAT 的六次分析在 11、16、21、28、34、40 个月，$T_{\max}=48$。取 $f(t)=0.05\min(t,1)$。计算前三次的 $\pi_k$。</p>
<details><summary>展开答案</summary>
<div><p>$t=(0.229,0.333,0.438)$。$f(t)=0.01146,0.01667,0.02188$。$\pi_1=0.01146$，$\pi_2=0.00521$，$\pi_3=0.00521$。前三次累计 0.02188。原书边界 $c_1=2.53,c_2=2.59,c_3=2.63$ 与这些增量一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.7　单侧 binding</div>
<p>为什么 (8.12) 与 (8.13) 必须联立求解，而不能先解 $b_k$ 再随意选 $a_k$？</p>
<details><summary>展开答案</summary>
<div><p>$b_k$ 控制 I 类错误，$a_k$ 控制 II 类错误；两者共同决定继续域 $(a_k,b_k)$，而后续阶段的子密度依赖这两个边界。若随意选 $a_k$，虽然当前阶段的 II 类错误可能对上，但后续阶段的 I/II 类错误分配会被破坏。设计阶段还要选 $\mathcal I_{\max}$ 使 $a_K=b_K$，这要求两个方程一起满足。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.8　非约束性无效</div>
<p>非约束性无效边界下，若越界后继续并最终拒绝 $H_0$，I 类错误会膨胀吗？为什么？</p>
<details><summary>展开答案</summary>
<div><p>不会超过 $\alpha$。上边界是按“忽略下边界”构造的，即 (8.17) 保证即使从不因无效停止，I 类错误也不超过 $\alpha$。下边界只是额外的停止机会；越界后继续相当于回到“忽略下边界”的路径，所以 I 类错误仍受控。实际若遵守下边界，I 类错误更低（保守）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.9　数据依赖时机</div>
<p>§8.5 的例子中，若研究者规定 $|Z_1|<1.2$ 时跳过第二次分析，I 类错误从 0.05 升到 0.0525。请解释为什么“跳过”会改变分布。</p>
<details><summary>展开答案</summary>
<div><p>是否观测 $Z_2$ 现在依赖 $Z_1$ 的取值。原来 $Z_3$ 的分布是在“观测了 $Z_1,Z_2$”的条件下定义的；跳过 $Z_2$ 后，$Z_3$ 是在“只观测 $Z_1$、把第 2、3 组合并”的条件下定义的，二者的协方差与信息不同。错误消耗的临界值 2.076 是按只观测 $Z_1,Z_3$ 算的，但选择“是否跳过”本身用了 $Z_1$，于是 $Z_1$ 与未来的分析时点相关，条件分布不再是 (3.1)，I 类错误改变。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.10　未知方差</div>
<p>例 2 中第一次分析 $n=10$、$s_1^2=4.5$、$\mathcal I_{\max}=11.30$。求 $\hat{\mathcal I}_1$、$t_1$、$\pi_1$（$\rho=2$）。</p>
<details><summary>展开答案</summary>
<div><p>$\hat{\mathcal I}_1=10/(2\times4.5)=1.111$，$t_1=1.111/11.30=0.0983$，$\pi_1=0.05\times0.0983^2=0.000483$。与原书 0.00048 一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.11　二分类非劣效</div>
<p>例 5 中 $\hat\theta_3=0.0071$、$\hat{\mathcal I}_3=2555.6$。求 $Z_3=(\hat\theta_3+0.05)\sqrt{\hat{\mathcal I}_3}$，并与 $b_3=2.636$ 比较。</p>
<details><summary>展开答案</summary>
<div><p>$Z_3=0.0571\times50.55=2.886$。$2.886>2.636$，拒绝 $H_I$，接受非劣效。注意同样的数据在优效性检验中 $Z_3=0.359$，远未越过上边界；差异来自 0.05 的平移。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 错误消耗函数 | error spending function | $f(t)$，累计 I 类错误 |
| 信息分数 | information fraction | $t=\mathcal I/\mathcal I_{\max}$ |
| 信息时间 | information time | 含义有歧义，原书建议避免 |
| 最大信息量试验 | maximum information trial | 目标是达到 $\mathcal I_{\max}$ |
| 最长时限试验 | maximum duration trial | 固定日历时间 |
| 膨胀因子 | inflation factor | $R_{LD},R_{OS},R_{NoFB},R_{NBF}$ |
| 欠量 | under-running | 最终信息低于 $\mathcal I_{\max}$ |
| 超量 | over-running | 最终信息高于 $\mathcal I_{\max}$ |
| 名义显著性水平 | nominal significance level | 单次分析的 $\alpha$ |
| 约束性无效边界 | binding futility boundary | 越过即必须停止 |
| 非约束性无效边界 | non-binding futility boundary | 越过可继续 |
| 子分布函数 | sub-distribution function | $G_k(z;\theta)$ |
| 子密度 | sub-density | $g_k(z;\theta)$ |
| 信息监查 | information monitoring | 用估计信息实施检验 |
| 滋扰参数 | nuisance parameter | 方差、基线率等 |
| 合并方差 | pooled variance | $s_k^2$ |
| 日历时间 | calendar time | $T_k$ |
| 放弃无望之举 | abandon a lost cause | Gould 的无效停止策略 |
| 数据依赖时机 | data-dependent timing | 分析时点依赖数据，可能膨胀 I 类错误 |
| 条件独立 | conditional independence | 信息与疗效估计 |
| 对数秩 | log-rank | 生存数据检验 |
| 事件数 | number of events | $d_k\approx4\mathcal I_k$ |
| 实际达到的功效 | attained power | 观测信息序列下的功效 |
| 逐次分析计算 | sequential computation | 边界每次分析重算 |

---

## 易错点

1. **把 $\pi_k$ 当成名义显著性水平。** $\pi_k$ 是无条件停止概率；名义水平只看单次尾概率。
2. **把 $t_k$ 写成 $k/K$。** $t_k=\mathcal I_k/\mathcal I_{\max}$；只有等距信息时才等于 $k/K$。
3. **以为 $K$ 必须预先固定。** 最大信息量试验的 $K$ 由 $\mathcal I_k\ge\mathcal I_{\max}$ 决定。
4. **把 $f(t)$ 的累计值与增量混用。** 第 $k$ 次分配的是 $f(t_k)-f(t_{k-1})$，不是 $f(t_k)$。
5. **在 $t>1$ 时继续消耗。** $f(t)=\alpha$（$t\ge1$），程序应在首次 $\mathcal I_k\ge\mathcal I_{\max}$ 时停止。
6. **under-running 时忘记花完剩余 $\alpha$。** 最终应取 $\pi_K=\alpha-f(t_{K-1})$。
7. **以为信息序列变化会破坏 I 类错误。** 只要时点不依赖疗效估计，I 类错误精确为 $\alpha$；变的是功效。
8. **把 $R_{LD}$ 用于单侧检验。** 单侧要用 $R_{OS}$，固定样本信息是 $\mathcal I_{f,1}=(z_\alpha+z_\beta)^2/\delta^2$。
9. **把约束性无效边界当成“建议”。** 一旦越过还继续并拒绝 $H_0$，I 类错误会膨胀。
10. **以为非约束性无效边界会膨胀 I 类错误。** 上边界按“忽略下边界”构造，I 类错误不超过 $\alpha$，通常保守。
11. **把 $T_k$ 与 $c_k$ 直接比较。** 未知方差时应把 $c_k$ 转成 $t$ 分布显著性水平，再与 $T_k$ 比较。
12. **用信息估计下降时的分析。** 该次不分配 $\alpha$，继续到下一次；最终下降时用协方差花完剩余。
13. **让看到疗效的人决定分析时点。** 这违反条件独立，I 类错误可能膨胀。
14. **把“日历时间消耗”用于信息积累很不均匀的试验。** 它假设信息随时间大致均匀；否则应改用信息分数。
15. **以为分析次数越多越好。** 超过 5–10 次后，期望样本量下降很有限，操作负担却增加。

---

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---|---|---|---|
| 1 | 原书表 8.4 与 §8.2.2.6（印刷页 157–158，PDF 182–183） | 表 8.4 的 $\pi=0.9$ 功效值在原书排版中与 $\rho$、$\tilde K$、$r$ 的层级容易错位；本讲只引用 $\rho=2,K=5$ 的三个值（0.873/0.899/0.915） | 这三个值经 R 复算与表 8.1 的 $R_{LD}$ 一致；其余格未逐格转录 |
| 2 | 原书 §8.2.3 BHAT 段（印刷页 155，PDF 180） | 正文说“以大约六个月的间隔监查”，但六次分析的实际间隔为 5、5、7、6、6 个月；这是叙述性近似，不是错误 | 本讲按实际月份 11、16、21、28、34、40 讲解 |
| 3 | 原书 §8.6.2.1（印刷页 175，PDF 200） | 式 (8.20) 把 $\hat{\mathcal I}_k$ 写成 $(s_k^2/n_{Ak}+s_k^2/n_{Bk})^{-1}$，但正文先说“信息为方差的倒数”；两处一致，只是 (8.20) 省略了“估计”下标 | 本讲明确写 $\hat{\mathcal I}_k$，避免与真值混淆 |
| 4 | 原书 §8.6.2.2 表 8.14（印刷页 178，PDF 203） | 表中 $c_4=2.86$ 与第三次 $c_3=2.87$ 几乎相等；这是因为第三次信息分数 .335、第四次 .385，增量很小，不是排版错误 | 保留原书数值；R 复算给出 2.87、2.86 |

---

## 复习清单

- [ ] 我能说出显著性水平进路失效的两个原因。
- [ ] 我能写出条件独立假设，并解释它在实践中的含义。
- [ ] 我能写出 Slud–Wei 的 (8.1) 与 $c_1$。
- [ ] 我能写出 (8.2) 并区分累计消耗与增量消耗。
- [ ] 我能画出 OBF、Pocock、$\rho$ 族的消耗曲线。
- [ ] 我能由 $R_{LD}$ 计算 $\mathcal I_{\max}$ 与每组样本量。
- [ ] 我能解释为什么设计时可以假设等距信息。
- [ ] 我能复算 §8.2.2.4 的 10.51、11.30、91。
- [ ] 我能解释 under-running 与 over-running 对功效的方向。
- [ ] 我能说出表 8.4/8.5 的主要结论。
- [ ] 我能写出最长时限试验的两种 $\pi_k$。
- [ ] 我能复述 BHAT 的边界与结论。
- [ ] 我能写出单侧 binding 的 (8.10)–(8.13)。
- [ ] 我能区分 $R_{OS}$、$R_{NoFB}$、$R_{NBF}$。
- [ ] 我能解释非约束性无效边界为什么保守。
- [ ] 我能复述 $|Z_1|<1.2$ 导致 0.0525 的例子。
- [ ] 我能描述未知方差的信息监查步骤。
- [ ] 我能写出二分类的 $\hat{\mathcal I}_k$ 与 $Z_k$。
- [ ] 我能说明生存数据 $\mathcal I_k\approx d_k/4$。
- [ ] 我能写出子密度递推 (8.28)。
- [ ] 我能解释为什么错误消耗边界必须逐次计算。
- [ ] 我能说出至少三条“不要做”的时点操纵。

> **下一讲**：[第 9 章　序贯检验后的分析](09-analysis-after-sequential.html) —— 停止规则改变了样本空间，朴素的最大似然估计有偏，P 值与置信区间也不再是固定样本的那一套。第 9 章讨论偏差校正、最小方差无偏估计、P 值排序与中位数无偏估计。
