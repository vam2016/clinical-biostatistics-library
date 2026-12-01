# 第 5 章　不完全数据的贝叶斯方法

> 原书第 5 章，印刷页 91–116（PDF 物理页 116–141）。作者：Michael J. Daniels（得克萨斯大学奥斯汀分校）、Joseph W. Hogan（布朗大学）。
> 本章记号：$\boldsymbol Y$ 为全数据反应，$\boldsymbol Y_{\mathrm{obs}}$、$\boldsymbol Y_{\mathrm{mis}}$ 为观测与缺失部分，$\boldsymbol R$ 为观测示性变量（观测到取 1），$\boldsymbol\theta$ 为全数据模型参数。外推分解把 $\boldsymbol\theta$ 分成观测数据参数 $\boldsymbol\theta_O$ 与外推参数 $\boldsymbol\theta_E$。

## 学习目标

读完这一讲，你应该能够：

1. 写出似然、先验与后验 (5.1)，说明为什么基于抽样的贝叶斯计算只需要后验的分子，并解释共轭先验在全条件分布上的作用。
2. 复述单变量缺失例子：推导 $E(\mu\mid y_{\mathrm{obs}},r)=\theta a_0+(1-\theta)(B\bar y_1+(1-B)a_1)$ 与 $\operatorname{Var}(\mu\mid y_{\mathrm{obs}},r)=\theta^2\tau_0+(1-\theta)^2/(1/\tau_1+\sum_iR_i/\sigma^2)$，说明为什么后验标准差以 $\theta\sqrt{\tau_0}$ 为下界、不随 $N\to\infty$ 消失。
3. 解释「MAR 是一个极强信息性的退化先验」这句话的含义，并说明为什么在不完全数据中信息性先验不是可选项，而是必需品。
4. 写出外推分解 (5.2)，给出「对外推分布的不变性」准则，并判断贝叶斯因子、CPO、DIC、后验预测核查中哪些满足该性质。
5. 列出贝叶斯可忽略性的三个条件（MAR、参数互异、先验独立），写出后验分解，并说明可忽略性下外推分布为何可识别。
6. 说明多重填补与完全贝叶斯程序的关系：为什么 MI 是「有限个数据集 + 方差校正」的近似，什么叫贝叶斯适当填补。
7. 定义辅助协变量与 A-MAR，说明为什么 A-MAR 下必须联合建模 $p(\boldsymbol y,\boldsymbol r,\boldsymbol w\mid\boldsymbol x)$，以及 (5.3) 中为什么要对 $\boldsymbol w$ 积分。
8. 说明「相容」（congenial）与「不相容」（uncongenial）的含义，以及 (5.4) 不成立时多重填补会发生什么。
9. 给出敏感性参数 $\xi_S$ 的正式定义（三个条件），并解释为什么它必须是 $\boldsymbol\theta_E$ 的函数、观测似然对它平坦。
10. 写出双变量正态混合模型与外推参数 $\boldsymbol\theta_E=(\beta_0^{(0)},\beta_1^{(0)},\tau^{(0)})$；写出 ACMV、NCMV、NFMV 在单调三时点数据下的限制，说明 ACMV 与 MAR 的等价性及「不可忽略 MAR」的来源。
11. 说出由建模假定识别外推分布的三种做法（协方差齐性、修正 Cholesky、均值线性趋势），并说明哪些做法隐含敏感性参数、哪些不容许。
12. 写出 Gibbs 抽样、Metropolis–Hastings 接受概率与数据增强的迭代步骤，说明数据增强为何能恢复条件共轭性、它与 EM 算法的对应关系。
13. 说明贝叶斯非参数方法在混合模型、选择模型、共享参数模型中各自能做到什么、难在哪里。

## 先修检查

- **第 1 章**：缺失机制 MCAR/MAR/NMAR 的定义，联合分布的两种分解，可忽略性。若不熟，回看第 1 讲 1.3–1.4 节。
- **第 3 章**：观测数据似然、MAR 下似然为何只依赖观测数据参数。本讲的贝叶斯可忽略性是同一事实的后验版本。
- **第 4 章**：选择模型、模式混合模型、共享参数模型；ACMV/NCMV/NFMV 的直观。本讲 5.5 节把它们放进贝叶斯框架，并给出敏感性参数的正式定义。
- **贝叶斯基础**：知道先验、似然、后验、共轭先验、可信区间；知道正态—逆 Gamma 是正态模型的条件共轭先验。若没学过，下面 5.2 节会补足最低限度。
- **MCMC**：听说过 Gibbs 抽样与 Metropolis–Hastings；不要求会证明收敛性。
- **矩阵**：看得懂多元正态的均值向量与协方差矩阵，知道逆 Wishart 分布用于协方差矩阵。

本章的主线只有一句：**缺失数据让全数据分布的一部分永远无法由数据识别，贝叶斯方法用先验把这块不确定性显式地摆到桌面上。** 读每一节都问：哪些参数由数据识别？哪些靠先验？先验的信息性有多强？

---

## 5.1 引言：缺失数据天然是贝叶斯问题

不完全数据的贝叶斯推断在 20 世纪 70 年代中期开始形式化。作者开篇给出一个立场鲜明的论证：

- 有缺失数据时，模型与推断**内在地缺乏可识别性**。没有无法由数据核查的假定，全数据分布的泛函通常不可识别。
- 这些假定可以是对全数据模型的参数假定，也可以是对缺失机制的具体假定。
- 贝叶斯方法通过先验分布，为「缺失情况的不确定性」与「可识别性的缺乏」提供了一种**规范**的表达方式。

作者顺手批评了文献中的常见做法：参数化选择模型往往把不可识别的参数固定住，然后当作已知；基于矩的方法（如 Scharfstein et al., 1999）变动这些参数做敏感性分析，却没有正式方式把参数本身的不确定性纳入最终推断。「我们对可识别参数的不确定性如此在意，却对不可识别参数不容许任何不确定性，这难以令人满意。」

这句话是本章的价值判断，也是后面所有技术选择的理由。**作者观点**：不可识别参数应当有先验，而先验的强弱应当明说；把不可识别参数悄悄固定为某个值，等于偷偷使用了一个无限强的退化先验。

本章结构：

| 节 | 内容 |
|---|---|
| 5.2 | 贝叶斯推断入门；先验在不完全数据中的核心作用 |
| 5.3 | 正确模型设定的重要性；外推分解与模型选择准则的不变性 |
| 5.4 | 贝叶斯可忽略性、与多重填补的联系、辅助协变量 |
| 5.5 | 贝叶斯不可忽略性：敏感性参数、混合模型、识别性限制、建模假定 |
| 5.6 | 后验计算：Gibbs、M–H、数据增强 |
| 5.7 | 非参数贝叶斯推断 |
| 5.8 | 结语与未来方向 |

本章不讨论缺失协变量的贝叶斯方法，也不展开因果推断中的反事实框架；后者与本讲的识别问题结构相似，第 18 章会再谈。

---

## 5.2 贝叶斯推断入门

### 5.2.1 后验、点估计与先验

设有向量值反应 $\boldsymbol Y_i:i=1,\ldots,N$，模型 $p(\boldsymbol y_i\mid\boldsymbol\theta)$，似然

$$
L(\boldsymbol\theta\mid\boldsymbol y)=\prod_{i=1}^{N}p(\boldsymbol y_i\mid\boldsymbol\theta).
$$

先验 $p(\boldsymbol\theta)$ 与似然结合，得到后验

$$
p(\boldsymbol\theta\mid\boldsymbol y)=\frac{L(\boldsymbol\theta\mid\boldsymbol y)\,p(\boldsymbol\theta)}{\int L(\boldsymbol\theta\mid\boldsymbol y)\,p(\boldsymbol\theta)\,d\boldsymbol\theta}.
\tag{5.1}
$$

后验与分子成正比。这一点对计算极其重要：分母常是高维、难以处理的积分，而基于抽样的方法（MCMC）只需要评估分子。5.6 节会展开。

**点估计**：常用后验均值 $E(\boldsymbol\theta\mid\boldsymbol y)$ 或后验中位数 $\tilde\theta_j$，后者满足

$$
\int_{-\infty}^{\tilde\theta_j}p(\theta_j\mid\boldsymbol y)\,d\theta_j=0.5.
$$

**不确定性**：用 $100(1-\alpha)\%$ 可信区间，取后验的 $\alpha/2$ 与 $1-\alpha/2$ 分位数。注意可信区间的解释是「给定数据与先验，参数落在此区间的后验概率为 $1-\alpha$」，与频率学派的置信区间不同。

**假设的证据**：例如 $H_0:\theta_j=0$ 的证据可量化为 $P(\theta_j>0\mid\boldsymbol y)$。

**先验的分类**：

1. **条件共轭先验**：参数的全条件分布与先验同族。例：$Y_i\mid\mu,\sigma\sim N(\mu,\sigma^2)$，$\mu\sim N(a,b)$，$\sigma\sim IG(c,d)$。则 $p(\mu\mid\sigma,\boldsymbol y)$ 是正态，$p(\sigma\mid\mu,\boldsymbol y)$ 是逆 Gamma；但边际后验 $p(\mu\mid\boldsymbol y)$ 不是正态。共轭先验之所以有用，是因为 Gibbs 抽样正是从这些全条件分布中轮流抽样。
2. **信息先验 vs 弥散/默认/非信息先验**：后者让数据主导。文献从 Laplace 的平坦先验、Jeffreys 先验到 Bernardo 的参照先验。弥散先验常是**非正常**的（不可积），此时必须验证后验正常（(5.1) 的分母有限）；基于抽样的算法**不会**自动发现这个问题（Hobert and Casella, 1996）。为避免核验，常用正常的弥散先验等价形式。
3. **典型默认选择**：均值/回归参数用大方差正态先验；方差参数见 Gelman (2006)，对随机效应方差建议对标准差用平坦先验，若需正常先验可截断平坦先验或用半正态；协方差矩阵默认用逆 Wishart，但尺度矩阵不易指定，自由度有下界，小样本中不可能真正无信息（Daniels and Kass, 1999）。

### 5.2.2 缺失部分：先验不会被数据淹没

这是全章最重要的小例子。考虑单变量反应 $Y_i:i=1,\ldots,N$，只观测到一个子集。令 $R_i=1$ 表示观测到、$R_i=0$ 表示缺失。给定 $R_i$，反应服从

$$
Y_i\mid R_i=r\sim N(\mu_r,\sigma^2),\qquad r=0,1.
$$

定义无条件边际均值 $\mu=E(Y)$。把它写成对 $r$ 的混合：

$$
\mu=\mu_0\theta+\mu_1(1-\theta),\qquad \theta=P(R=0).
$$

数据对 $\mu_0$ 没有任何信息——这是关键。为简单且不失一般性，只对 $\mu_1,\mu_0$ 设先验，并假定 $\theta$ 已知：

$$
\mu_0\sim N(a_0,\tau_0),\qquad \mu_1\sim N(a_1,\tau_1).
$$

$\mu$ 的后验是正态混合，其期望为

$$
E(\mu\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r)
=\theta a_0+(1-\theta)\bigl(B\bar y_1+(1-B)a_1\bigr),
$$

其中 $N_1=\sum_iR_i$，$\bar y_1=\sum_{i:R_i=1}y_i/N_1$，$B=\dfrac{\tau_1}{\tau_1+\sigma^2/N_1}$。后验方差为

$$
\operatorname{Var}(\mu\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r)
=\theta^2\tau_0+(1-\theta)^2\left(\frac{1}{1/\tau_1+\sum_iR_i/\sigma^2}\right).
$$

逐项读：

- 观测组的先验被数据淹没：$N_1\to\infty$ 时 $B\to1$，$\mu_1$ 的后验收缩到 $\bar y_1$。
- 缺失组的先验**不会**被淹没：数据对 $\mu_0$ 没有信息，后验就是先验，均值为 $a_0$、方差为 $\tau_0$。
- 因此 $a_0$ 在 $\mu$ 的后验均值中占权重 $\theta=P(R=0)$。缺失越多，先验越重要。
- 后验方差的第一项 $\theta^2\tau_0$ 是 $O(1)$，所以 $N\to\infty$ 时方差趋于 $\theta^2\tau_0$ 而不是 0；后验标准差以 $\theta\sqrt{\tau_0}$ 为下界，且与缺失比例成正比。

最后一句是本章的「定律」：**缺失比例给不可识别部分定了权重，样本量再大也消不掉这部分不确定性。**

作者接着指出：一个简单假定如 MAR，会设定

$$
p(\mu_0\mid\mu_1)=I\{\mu_0=\mu_1\},
$$

这是一个**极强信息性的退化先验**。换句话说，MAR 不是「没有假定」，而是「把两个可能不同的均值强行设为相等」。在缺失比例很大时，这个假定的影响与先验一样大，只是它常被默认为真。

因为信息性先验不可避免，提炼先验就成了关键环节。回归设定下建议提炼**可观测量**而非回归系数（Bedrick et al., 1996）：例如让专家预测某个可观测组的比例或均值，再反推系数。文献中的例子包括 Daniels and Hogan (2008, 第 10 章案例 2) 与 Lee et al. (2012) 提炼概率以构造优势比的先验，Scharfstein et al. (2006) 与 Wang et al. (2011) 提炼相对危险度，Paddock and Ebener (2009) 用结构化问卷提炼专家意见。

除先验外，贝叶斯方法还有三个实际优势：基于后验预测分布的模型核查、与多重填补的联系、数据增强计算。

### 交互演示：图 5.1

```html
<div class="viz" data-viz id="viz-05-prior">
  <div class="viz-head">
    <p class="viz-title">图 5.1　缺失比例决定先验的权重，后验不确定性不会随 N 消失</p>
    <p class="viz-sub">教学构造。按原书第 95 页的后验均值与方差公式绘制：Y|R=r ~ N(μr, σ²)，μ0 ~ N(a0, 1)，μ1 ~ N(0, 1)，σ = 1，ȳ1 = 1。拖动 θ、a0、N1，观察四条先验均值曲线与当前点的位置。不是原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v05-theta">缺失比例 θ <output id="v05-theta-out">0.30</output></label>
        <input type="range" id="v05-theta" min="0" max="0.9" step="0.02" value="0.3">
      </div>
      <div class="ctl">
        <label for="v05-a0">缺失组先验均值 a0 <output id="v05-a0-out">+2</output></label>
        <input type="range" id="v05-a0" min="-2" max="4" step="1" value="2">
      </div>
      <div class="ctl">
        <label for="v05-n">观测人数 N1 <output id="v05-n-out">100</output></label>
        <input type="range" id="v05-n" min="100" max="10000" step="100" value="100">
      </div>
    </div>
    <div id="v05-prior-fig"></div>
    <div class="viz-readout prose" id="v05-prior-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>a0 = −2</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>a0 = 0</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>a0 = +2</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>a0 = +4</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v05-prior-fig");
    var th = document.getElementById("v05-theta");
    var a0 = document.getElementById("v05-a0");
    var ns = document.getElementById("v05-n");
    var rd = document.getElementById("v05-prior-readout");
    if (!host || !window.MDM) return;
    var MDM = window.MDM;
    var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];
    var avals = [-2, 0, 2, 4];

    function draw() {
      var theta = +th.value, a0v = +a0.value, n1 = +ns.value;
      var B = 1 / (1 + 1 / n1);
      var xs = MDM.linspace(0, 0.9, 46);
      var C = new MDM.Chart(host, {
        height: 330,
        xDomain: [0, 0.9], yDomain: [-2.2, 4.2],
        xLabel: "缺失比例 θ = P(R = 0)", yLabel: "μ 的后验均值",
        xTicks: 6, yTicks: 7
      });
      C.setScales(xs, [-2.2, 4.2]).axes();

      avals.forEach(function (a, i) {
        var pts = xs.map(function (t) { return [t, t * a + (1 - t) * B]; });
        C.line(pts, {
          color: colors[i],
          width: a === a0v ? 2.8 : 1.6,
          opacity: a === a0v ? 1 : 0.5
        });
      });

      C.hline(1, { color: "var(--line-strong)", dash: "5 4", label: "ȳ1 = 1" });
      C.vline(theta, { color: "var(--ink-3)", dash: "3 4" });

      var pm = theta * a0v + (1 - theta) * B;
      var pv = theta * theta + Math.pow(1 - theta, 2) / (1 + n1);
      var ps = Math.sqrt(pv);
      C.dots([[theta, pm]], { color: colors[avals.indexOf(a0v)], r: 5.5 });

      document.getElementById("v05-theta-out").textContent = theta.toFixed(2);
      document.getElementById("v05-a0-out").textContent = (a0v >= 0 ? "+" : "") + a0v;
      document.getElementById("v05-n-out").textContent = n1;

      var lo = pm - 1.96 * ps, hi = pm + 1.96 * ps;
      var priorPart = theta * theta;
      var dataPart = Math.pow(1 - theta, 2) / (1 + n1);
      rd.innerHTML =
        "<p><strong>当前 θ = " + theta.toFixed(2) + "，a0 = " + a0v + "，N1 = " + n1 + "：</strong>" +
        "后验均值 $E(\\mu\\mid y_{\\mathrm{obs}},r)=" + pm.toFixed(3) + "$；" +
        "后验 sd $=" + ps.toFixed(3) + "$；95% 可信区间 $(" + lo.toFixed(3) + ",\\ " + hi.toFixed(3) + ")$。</p>" +
        "<p>方差分解：先验部分 $\\theta^2\\tau_0=" + priorPart.toFixed(3) + "$；" +
        "数据部分 $(1-\\theta)^2/(1/\\tau_1+N_1/\\sigma^2)=" + dataPart.toFixed(4) + "$。" +
        "即使 N1 从 100 增到 10000，先验部分一分不减，后验 sd 不会低于 $\\theta\\sqrt{\\tau_0}=" + theta.toFixed(2) + "$。</p>" +
        (theta === 0
          ? "<p>θ = 0 时没有缺失，先验被完全淹没，四条曲线交于同一点。</p>"
          : "<p>缺失比例 θ 越大，四条曲线分得越开：<strong>先验均值 a0 的权重就是 θ</strong>。这就是「不可识别部分靠先验」的算术形式。</p>");
    }

    [th, a0, ns].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：横轴是缺失比例，纵轴是总体均值 $\mu$ 的后验均值。四条线对应四个 $a_0$。在 $\theta=0$ 处四条线交于 0.99（只有观测组，先验被数据淹没）；随着 $\theta$ 增大，线按 $a_0$ 扇形展开。拖动 $N_1$ 从 100 到 10000，曲线几乎不动——因为缺失组的后验方差 $\theta^2\tau_0$ 与 $N_1$ 无关。**这张图把「样本量不能解决不可识别性」画成了几何事实。**

---

## 5.3 正确模型设定的重要性

### 5.3.1 外推分解

基于模型的缺失数据推断，总有一个潜在的联合模型 $p(\boldsymbol y,\boldsymbol r\mid\boldsymbol\omega)$。把全数据记为 $(\boldsymbol y,\boldsymbol r)$，全数据反应记为 $\boldsymbol y$。理解可识别性的便捷方式是把联合分布分解为

$$
p(\boldsymbol y,\boldsymbol r\mid\boldsymbol\theta)
=p(\boldsymbol y_{\mathrm{obs}},\boldsymbol r\mid\boldsymbol\theta_O)\,
 p(\boldsymbol y_{\mathrm{mis}}\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r,\boldsymbol\theta_E),
\tag{5.2}
$$

其中 $\boldsymbol\theta=(\boldsymbol\theta_O,\boldsymbol\theta_E)$。Daniels and Hogan (2008) 称之为**外推分解**（extrapolation factorization）：第一项是观测数据模型，第二项是**外推分布**。在模式混合模型的语境中，Little (1993) 把第二项称为缺失值分布。

数据本身不包含关于第二项的任何信息，所以对全数据反应模型的推断需要无法检验的假定：

$$
\boldsymbol\gamma(\boldsymbol\theta)=\text{全数据反应模型的参数},
$$

它们是全数据模型参数的函数。注意这与第 4 章的分解是同一件事，只是把「哪些参数由观测数据识别」写得更明确。

### 5.3.2 对外推分布的不变性

既然模型选择只能依据观测数据，准则就应满足：

> **性质（对外推分布的不变性）**：两个全数据模型，若对观测数据的模型设定相同 $p(\boldsymbol y_{\mathrm{obs}},\boldsymbol r;\boldsymbol\theta_O)$，且先验相同 $p(\boldsymbol\theta_O)$，则应给出相同的贝叶斯模型选择准则值（Daniels et al., 2012）。

满足该性质的准则：

- 基于观测数据似然的贝叶斯因子；
- 条件预测纵坐标（CPO）；
- 基于观测数据似然的 DIC；
- Daniels et al. (2012) 提出的基于**复制观测数据**的后验预测准则。

不满足的：

- 不基于观测数据似然的 DIC 版本（Celeux et al., 2006; Mason et al., 2012）；
- 基于**复制完整数据**的后验预测核查。

后验预测核查的细节值得记住。复制观测数据从

$$
p(\boldsymbol y^{\mathrm{rep}}_{\mathrm{obs}}\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r)
=\int p(\boldsymbol y^{\mathrm{rep}}_{\mathrm{obs}}\mid\boldsymbol\theta)\,
 p(\boldsymbol\theta\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r)\,d\boldsymbol\theta
$$

中抽样，只保留 $r^{\mathrm{rep}}=1$ 的部分，因此不依赖外推分布。复制完整数据则要从 $p(\boldsymbol y^{\mathrm{rep}}\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r)$ 抽样，在可忽略模型下可行，但它依赖模型对缺失部分的填补，因此不同 NMAR 模型会给出不同的核查值（Chatterjee and Daniels, 2013）。代价是：复制观测数据只用了复制反应的一部分（$r^{\mathrm{rep}}=1$），检验效能较低；复制完整数据用假定的模型填补了缺失，看起来信息更多，却把不可检验的假定混进了「模型核查」。

**教学补充**：这解释了一个常见困惑——为什么两个模型对观测数据拟合得一样好，后验预测图却可能不同。若后验预测图基于复制完整数据，它检验的是「全数据模型」，而全数据模型的一部分永远无法被数据检验；此时图上的差异反映的是外推假定的差异，不是拟合优劣。做模型核查时，先问一句：这张图用的是观测数据还是完整数据？

最后，作者强调相关数据（如纵向数据）中**相依结构的设定至关重要**。完整数据下，协方差结构误设定通常只损失均值参数的效率，不产生渐近偏倚；有缺失数据时，相依结构误设定同样导致偏倚。原因还是外推：缺失部分的预测依赖相关结构，结构错了，填补就错了。

---

## 5.4 贝叶斯可忽略性与多重填补

### 5.4.1 三个条件

全数据模型 $p(\boldsymbol y,\boldsymbol r\mid\boldsymbol x;\boldsymbol\theta)$ 可分解为

$$
p(\boldsymbol y,\boldsymbol r\mid\boldsymbol x;\boldsymbol\theta)
=p(\boldsymbol y\mid\boldsymbol x;\boldsymbol\gamma(\boldsymbol\theta))\,
 p(\boldsymbol r\mid\boldsymbol y,\boldsymbol x;\boldsymbol\psi(\boldsymbol\theta)),
$$

即全数据反应模型与缺失数据机制（mdm）的乘积，称为选择模型分解。略去 $(\boldsymbol\gamma,\boldsymbol\psi)$ 对 $\boldsymbol\theta$ 的依赖。**贝叶斯可忽略性**成立当且仅当：

1. **MAR 缺失**：$p(\boldsymbol r\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol y_{\mathrm{mis}},\boldsymbol x;\boldsymbol\psi)=p(\boldsymbol r\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol x;\boldsymbol\psi)$。
2. **参数互异**：参数集 $\boldsymbol\gamma$ 与 $\boldsymbol\psi$ 互不相同，其中 $\boldsymbol\gamma$ 参数化全数据反应模型 $p(\boldsymbol y\mid\boldsymbol x;\boldsymbol\gamma)$，$\boldsymbol\psi$ 参数化缺失机制 $p(\boldsymbol r\mid\boldsymbol y,\boldsymbol x;\boldsymbol\psi)$。
3. **先验独立**：$p(\boldsymbol\theta)=p(\boldsymbol\gamma,\boldsymbol\psi)=p(\boldsymbol\gamma)p(\boldsymbol\psi)$。

则后验分解为

$$
p(\boldsymbol\theta\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r,\boldsymbol x)
=p(\boldsymbol\gamma\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol x)\,
 p(\boldsymbol\psi\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r,\boldsymbol x).
$$

于是对 $\boldsymbol\gamma$ 的推断只需指定全数据反应模型与 $\boldsymbol\gamma$ 的先验，因为

$$
p(\boldsymbol\gamma\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol x)
\propto p(\boldsymbol y_{\mathrm{obs}}\mid\boldsymbol x;\boldsymbol\gamma)\,p(\boldsymbol\gamma).
$$

**外推分布可识别**。忽略 $\boldsymbol x$ 时，

$$
p(\boldsymbol y_{\mathrm{mis}}\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r)
=\frac{p(\boldsymbol r\mid\boldsymbol y_{\mathrm{mis}},\boldsymbol y_{\mathrm{obs}})\,p(\boldsymbol y_{\mathrm{mis}},\boldsymbol y_{\mathrm{obs}})}{p(\boldsymbol y_{\mathrm{obs}},\boldsymbol r)}
=\frac{p(\boldsymbol r\mid\boldsymbol y_{\mathrm{obs}})\,p(\boldsymbol y_{\mathrm{mis}}\mid\boldsymbol y_{\mathrm{obs}})\,p(\boldsymbol y_{\mathrm{obs}})}{p(\boldsymbol r\mid\boldsymbol y_{\mathrm{obs}})\,p(\boldsymbol y_{\mathrm{obs}})}
=p(\boldsymbol y_{\mathrm{mis}}\mid\boldsymbol y_{\mathrm{obs}}).
$$

例如双变量反应 $\boldsymbol y=(y_1,y_2)$，只有 $y_2$ 缺失（$R=0$）：

$$
p(y_2\mid y_1,r=0)=p(y_2\mid y_1)=p(y_2\mid y_1,r=1).
$$

注意三个条件的角色。MAR 决定「机制不依赖什么」；参数互异与先验独立决定「后验能否分解」。很多人只记住 MAR，却忘了后两个条件——第 4 章的「不可忽略 MAR」正是参数互异失效的例子。

### 5.4.2 从后验到多重填补

在贝叶斯可忽略性下，关心的后验是**观测数据反应后验**（已把缺失反应积分掉）：

$$
p(\boldsymbol\gamma\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol x)
=\int p(\boldsymbol\gamma,\boldsymbol y_{\mathrm{mis}}\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol x)\,d\boldsymbol y_{\mathrm{mis}}.
$$

或者，直接从外推分布 $p(\boldsymbol y_{\mathrm{mis}}\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol x)$ 填补缺失数据。这个分布是填补模型的基础，直接由全数据反应模型导出。

作者给出一个精确的定位：**贝叶斯可忽略性是「对有限数目的数据集进行多重填补、再对方差加以校正」的极限情形**（Rubin, 1987）。因此多重填补本质上是对完全贝叶斯程序的**近似**；这类填补称为**贝叶斯适当填补**（Bayesianly proper imputation, Schafer, 1997）。填补次数 $m\to\infty$ 时，MI 的推断趋近完全贝叶斯后验；$m$ 有限时，Rubin 规则用组间方差补上这部分蒙特卡洛误差。

这个定位很重要：MI 不是与贝叶斯无关的「经验方法」，而是贝叶斯后验的一种计算策略。反过来说，若填补模型与推断模型不相容，MI 的方差校正就失去理论依据——这正是 5.4.4 节的问题。

### 5.4.3 辅助协变量与 A-MAR

**辅助协变量**（auxiliary covariates）$\boldsymbol w$ 是已收集的（通常在基线）、但不是主要分析关注的协变量，尤其在随机化临床试验中常见。它们可能预测缺失情况，也可能预测反应。

此时需要联合建模 $p(\boldsymbol y,\boldsymbol r,\boldsymbol w\mid\boldsymbol\theta_v)$。MAR 可能**相对于辅助协变量条件成立**，而不是无条件成立，称为**辅助变量 MAR** 或 **A-MAR**：

$$
p(\boldsymbol r\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol y_{\mathrm{mis}},\boldsymbol w,\boldsymbol x;\boldsymbol\psi)
=p(\boldsymbol r\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol w,\boldsymbol x;\boldsymbol\psi)
\quad\text{对所有 }\boldsymbol y_{\mathrm{mis}},
$$

但忽略 $\boldsymbol w$ 时

$$
p(\boldsymbol r\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol y_{\mathrm{mis}},\boldsymbol x;\boldsymbol\psi)
\neq p(\boldsymbol r\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol y'_{\mathrm{mis}},\boldsymbol x;\boldsymbol\psi)
$$

可能成立——即无条件 MAR 不成立。因此必须联合建模 $p(\boldsymbol y,\boldsymbol r,\boldsymbol w\mid\boldsymbol x)$。

可忽略性的定义修改为：

1. 缺失为 **A-MAR**；
2. **参数互异**：$(\boldsymbol\gamma_w,\boldsymbol\nu)$ 与 $\boldsymbol\psi$ 互异，其中 $\boldsymbol\gamma_w$ 参数化以辅助协变量为条件的全数据反应模型 $p(\boldsymbol y\mid\boldsymbol w,\boldsymbol x;\boldsymbol\gamma_w)$，$\boldsymbol\psi$ 给出缺失机制 $p(\boldsymbol r\mid\boldsymbol y,\boldsymbol w,\boldsymbol x;\boldsymbol\psi)$，$\boldsymbol\nu$ 给出辅助协变量分布 $p(\boldsymbol w\mid\boldsymbol x;\boldsymbol\nu)$；
3. **先验独立**：$p(\boldsymbol\theta_w)=p(\boldsymbol\gamma_w,\boldsymbol\psi,\boldsymbol\nu)=p(\boldsymbol\gamma_w,\boldsymbol\nu)p(\boldsymbol\psi)$。

后验分解为

$$
p(\boldsymbol\theta_w\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r,\boldsymbol x)
=p(\boldsymbol\gamma_w,\boldsymbol\nu\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol w,\boldsymbol x)\,
 p(\boldsymbol\psi\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r,\boldsymbol w,\boldsymbol x).
$$

但要最终对 $p(\boldsymbol y\mid\boldsymbol x;\boldsymbol\gamma(\boldsymbol\gamma_w,\boldsymbol\nu))$ 作推断，需要对 $\boldsymbol w$ 积分：

$$
p(\boldsymbol y\mid\boldsymbol x;\boldsymbol\gamma(\boldsymbol\theta))
=\int p(\boldsymbol y\mid\boldsymbol w,\boldsymbol x;\boldsymbol\gamma_w)\,p(\boldsymbol w\mid\boldsymbol x;\boldsymbol\nu)\,d\boldsymbol w.
\tag{5.3}
$$

这个积分是 5.4.4 节复杂性的来源：$\boldsymbol w$ 的分布本质上是一个可能高维的滋扰参数。

### 5.4.4 相容性：填补模型与推断模型

在辅助协变量设定中，通常构造一个**填补模型** $p^\star(\boldsymbol y\mid\boldsymbol x,\boldsymbol w;\boldsymbol\gamma_w)$，在 A-MAR 下填补缺失数据；而**推断模型** $p(\boldsymbol y\mid\boldsymbol x;\boldsymbol\gamma)$ 是人们真正想用于推断的模型。理想情况下

$$
p^\star(\boldsymbol y\mid\boldsymbol w;\boldsymbol\gamma_w)
=p(\boldsymbol y\mid\boldsymbol w;\boldsymbol\gamma_w).
\tag{5.4}
$$

当等式不成立时，填补称为**不相容**（uncongenial, Meng, 1994）。

历史上，填补模型与推断模型常由不同的人分别构建，做推断的人甚至不知道填补模型的形式，因此 (5.4) 一般不成立。如今常由同一团队构建，但不相容仍常见。

**教学补充**：什么叫「不相容」？直观地说，填补模型隐含了一个关于 $\boldsymbol y$ 与 $\boldsymbol w$ 联合分布的模型；推断模型隐含了另一个。若两者不能由同一个联合分布导出，则填补出的数据集在推断模型下不是从正确的后验预测分布抽出的。Rubin 规则的方差校正假设填补是「适当」的，而适当性正是相对于推断模型而言；不相容时，校正公式失去依据，区间可能过窄或过宽。诊断方法包括比较包含与不包含 $\boldsymbol w$ 的分析、检查填补值与观测值的分布、以及用模拟研究校准。

要有一致的概率模型，两个模型必须**相容**（congenial），但仍有解释性与高维滋扰参数的问题。纵向数据中的一个解决方案涉及贝叶斯收缩先验（估计辅助协变量分布）与边际化模型（Heagerty, 2002; Roy and Daniels, 2008），使全数据反应模型的解释保持简单；细节见 Daniels et al. (2013)。

---

## 5.5 贝叶斯不可忽略性

当可忽略性不成立时（即便有辅助协变量），缺失称为**不可忽略**。这通常源于条件 1 被违背，即 NMAR；也可能通过条件 2、3 被违背发生。后一种情形常出现在混合模型中假定 MAR 时，称为**不可忽略 MAR**（non-ignorable MAR）。这个术语听起来矛盾，5.5.3 节会解释：在模式混合模型中，MAR 的限制把未识别参数写成观测参数的函数，而全数据反应模型的参数与缺失机制的参数并不互异。

此设定下，整个全数据模型 $p(\boldsymbol y,\boldsymbol r\mid\boldsymbol\theta)$ 都需要正确指定，且任何有效方法都必须显式或隐式地识别外推分布。三条途径：

1. 关于缺失情况的（无法验证的）假定，例如**识别性限制**；
2. **建模假定**；
3. 为 $\boldsymbol\theta_E$ 设定**信息性先验**。

贝叶斯方法的一大优势，是能用信息性而非退化的先验刻画对外推分布（等价地，对缺失机制）的不确定性。作者随后给出敏感性参数的正式定义。

### 5.5.1 敏感性参数

回顾外推分解

$$
p(\boldsymbol y,\boldsymbol r\mid\boldsymbol\theta)
=p(\boldsymbol y_{\mathrm{obs}},\boldsymbol r\mid\boldsymbol\theta_O)\,
 p(\boldsymbol y_{\mathrm{mis}}\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r,\boldsymbol\theta_E),
\tag{5.5}
$$

数据不提供关于 $p(\boldsymbol y_{\mathrm{mis}}\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r,\boldsymbol\theta_E)$ 的信息。因此敏感性参数应是 $\boldsymbol\theta_E$ 的某个函数。

> **定义（Daniels and Hogan, 2008）**：若存在全数据模型参数的一个重参数化 $\boldsymbol\xi(\boldsymbol\theta)=(\boldsymbol\xi_S,\boldsymbol\xi_M)$，使得
> 1. $\boldsymbol\xi_S$ 是 $\boldsymbol\theta_E$ 的非常数函数；
> 2. 观测数据似然作为 $\boldsymbol\xi_S$ 的函数保持恒定；
> 3. 在 $\boldsymbol\xi_S$ 固定时，观测数据似然是 $\boldsymbol\xi_M$ 的非常数函数，
>
> 则称 $\boldsymbol\xi_S$ 为**敏感性参数**。

三个条件缺一不可：

- 条件 1 把它与可识别参数分开；
- 条件 2 说明数据无法区分不同的 $\boldsymbol\xi_S$——似然面在 $\boldsymbol\xi_S$ 方向是平的；
- 条件 3 说明剩下的参数仍由数据识别，否则整个模型都没有信息。

在这个定义下，「为 $\boldsymbol\theta_E$ 设先验」与「把 $\boldsymbol\theta_E$ 固定为 $g(\boldsymbol\theta_O)$」的关系一目了然：后者是退化先验 $p(\boldsymbol\theta_E\mid\boldsymbol\theta_O)=I\{\boldsymbol\theta_E=g(\boldsymbol\theta_O)\}$。识别性限制与建模假定，本质上都是这种退化先验的特例。

### 5.5.2 为什么用混合模型

混合模型对不可忽略缺失有优势，因为它们可以按外推分解参数化，把「观测数据识别什么、不识别什么」显式化。一般地，混合模型写成

$$
p(\boldsymbol y\mid\boldsymbol r)\,p(\boldsymbol r)
=p(\boldsymbol y_{\mathrm{mis}}\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r)\,
 p(\boldsymbol y_{\mathrm{obs}}\mid\boldsymbol r)\,p(\boldsymbol r).
$$

第一项是外推分布，后两项的乘积是观测数据分布。混合模型分解与外推分解的联系，为寻找敏感性参数和设定信息性先验提供了自然基础。

双变量纵向反应的简单例子（只有第二个分量可缺失，$R=0$）：

$$
\begin{aligned}
p(y_1\mid R=r)&\sim N(\mu^{(r)},\sigma^{(r)}):\ r=0,1,\\
p(y_2\mid y_1,R=r)&\sim N(\beta_0^{(r)}+\beta_1^{(r)}y_1,\tau^{(r)}):\ r=0,1,\\
R&\sim \mathrm{Ber}(\phi).
\end{aligned}
$$

这里

$$
\boldsymbol\theta_O=(\mu^{(0)},\mu^{(1)},\sigma^{(0)},\sigma^{(1)},\beta_0^{(1)},\beta_1^{(1)},\tau^{(1)}),
\qquad
\boldsymbol\theta_E=(\beta_0^{(0)},\beta_1^{(0)},\tau^{(0)}).
$$

$\boldsymbol\theta_E$ 的函数是敏感性参数的候选，可为其设信息性先验。注意途径 1 与途径 2 事实上是途径 3 的特例：它们假定

$$
p(\boldsymbol\theta_E\mid\boldsymbol\theta_O)=I\{\boldsymbol\theta_E=g(\boldsymbol\theta_O)\},
$$

其中 $g$ 固定且已知。

### 5.5.3 识别性限制

识别不完全纵向数据混合模型中未识别参数的一种途径是**识别性限制**。最常用的是**可用数据案例缺失值限制**（ACMV），在单调缺失下它与 MAR 等价（Molenberghs et al., 1998）。在上面的双变量混合模型中，该限制令

$$
p(y_2\mid y_1,R=0)=p(y_2\mid y_1,R=1),
$$

于是

$$
\beta_0^{(0)}=\beta_0^{(1)}\equiv g_0(\boldsymbol\theta_O),\quad
\beta_1^{(0)}=\beta_1^{(1)}\equiv g_1(\boldsymbol\theta_O),\quad
\tau^{(0)}=\tau^{(1)}\equiv g_2(\boldsymbol\theta_O).
$$

对贝叶斯推断而言，这些只是退化先验：

$$
p(\boldsymbol\theta_E\mid\boldsymbol\theta_O)=I\{\boldsymbol\theta_E=g(\boldsymbol\theta_O)\},\qquad
g(\boldsymbol\theta_O)=(g_0(\boldsymbol\theta_O),g_1(\boldsymbol\theta_O),g_2(\boldsymbol\theta_O)).
$$

**这是一个不可忽略 MAR 的情形**。为什么？看全数据反应模型的一个泛函

$$
E[Y_1]=\mu^{(1)}\phi+\mu^{(0)}(1-\phi),
$$

它同时依赖两个模式的参数；而缺失机制

$$
P(R=1\mid Y_1=y_1)
=\frac{\phi\,p(y_1\mid R=1)}{\phi\,p(y_1\mid R=1)+(1-\phi)\,p(y_1\mid R=0)}
$$

也依赖 $\mu^{(j)}:j=0,1$ 与 $\phi$。因此缺失机制的参数与全数据反应模型的参数**并不互异**，条件 2 失效，缺失不可忽略。ACMV 只是把缺失机制「变成」MAR 的样子，但全数据模型的参数化仍让机制依赖缺失部分。

这解释了术语「不可忽略 MAR」：数据生成机制在观测层面满足 MAR，但在模式混合参数化下，全数据反应与缺失机制共享参数，因此不是贝叶斯可忽略。

识别性限制作为刻画不确定性的工具并不令人满意，因为它们把未识别参数固定了；但它们可以作为敏感性参数信息先验的**中心定位点**：以 ACMV 为 $\Delta=0$，在其周围设先验。

#### 三时点单调缺失：ACMV、NCMV、NFMV

定义 $S=\sum_{j=1}^{3}R_j$，其中 $R_j=I\{Y_j\text{ 观测到}\}$。考虑基于 $S$ 的混合模型：

$$
\begin{aligned}
p(y_1\mid S=s)&\sim N(\mu^{(s)},\sigma^{(s)}),\\
p(y_2\mid y_1,S=s)&\sim N(\beta_{01}^{(s)}+\beta_{11}^{(s)}y_1,\tau_1^{(s)}),\\
p(y_3\mid y_2,y_1,S=s)&\sim N(\beta_{02}^{(s)}+\beta_{12}^{(s)}y_1+\beta_{22}^{(s)}y_2,\tau_2^{(s)}),\\
S&\sim \mathrm{Mult}(\phi).
\end{aligned}
$$

显然，分布 $p(y_2\mid y_1,S=1)$、$p(y_3\mid y_2,y_1,S=1)$、$p(y_3\mid y_2,y_1,S=2)$ 及其参数未被观测数据识别。

**ACMV**（可用数据案例缺失值限制）通过以下限制识别它们：

$$
\begin{aligned}
p(y_2\mid y_1,S=1)&=p(y_2\mid y_1,S\ge 2),\\
p(y_3\mid y_2,y_1,S=1)&=p(y_3\mid y_2,y_1,S=3),\\
p(y_3\mid y_2,y_1,S=2)&=p(y_3\mid y_2,y_1,S=3).
\end{aligned}
$$

**NCMV**（邻近情形缺失值限制）把未识别模式中的参数等同于其**最近邻**已识别模式中的参数：

$$
\begin{aligned}
p(y_2\mid y_1,S=1)&=p(y_2\mid y_1,S=2),\\
p(y_3\mid y_2,y_1,S=1)&=p(y_3\mid y_2,y_1,S=3),\\
p(y_3\mid y_2,y_1,S=2)&=p(y_3\mid y_2,y_1,S=3).
\end{aligned}
$$

**NFMV**（非未来依赖缺失值限制，Kenward et al., 2003）通过下式**部分**识别：

$$
p(y_3\mid y_2,y_1,S=1)=p(y_3\mid y_2,y_1,S\ge 2).
\tag{5.6}
$$

(5.6) 右端隐含一个未识别分布 $p(y_3\mid y_2,y_1,S=2)$；模式 $S=1$ 中也有一个未识别分布 $p(y_2\mid y_1,S=1)$。该限制降低了未识别参数空间的维数；一般而言，每增加一个模式，就多出一个未识别分布。

名称来自以下事实：缺失机制依赖**过去的反应与当前的反应，而不依赖未来的反应**：

$$
p(R_j=1\mid R_{j-1}=1,y_1,\ldots,y_n)
=p(R_j=1\mid R_{j-1}=1,y_1,\ldots,y_{j-1},y_j).
$$

NFMV 大大减少了潜在敏感性参数的数目。$n>3$ 的精确设定见 Thijs et al. (2002) 与 Kenward et al. (2003)；Wang and Daniels (2011) 给出更一般设定下的贝叶斯敏感性分析。

### 5.5.4 由建模假定识别

介绍几个通过建模假定识别外推分布的例子。有些容许敏感性参数，有些不容许。

#### 例 1：协方差齐性

考虑有 $n$ 个可能退出时点（单调缺失）、按退出时点（等价地，按观测反应个数）定义模式的正态混合模型。令 $S$ 为观测反应个数，取值 $\{1,\ldots,n\}$。识别每个模式内协方差矩阵 $\Sigma_s$ 的一种方式是假定它在各模式间为常数：

$$
\Sigma_s=\Sigma,\qquad s=1,\ldots,n.
$$

这相当于对协方差参数设退化先验。该假定**可部分检验**：对 $k\ge j$ 的模式，方差 $\sigma_{jj}$ 可识别，且各模式间的相等性可检验；对 $k<j$ 的模式则不然。

另一种做法是假定某模式中未识别的**修正 Cholesky 参数**（Pourahmadi, 1999; Daniels and Pourahmadi, 2002）等于其对应的已识别参数（例如设为 MAR 下的取值）。更具体地，考虑

$$
p(y_j\mid y_{j-1},\ldots,y_1,S=s)
=N\Bigl(\beta_0^{(s)}+\sum_{k=1}^{j-1}\beta_k^{(s)}y_k,\ \tau^{(s)}\Bigr),
$$

并令 $\beta_k^{(s)}=\beta_k^{(\ge s)}$（对 $j<s$）、$\tau^{(s)}=\tau^{(\ge s)}$，它们是条件分布 $p(y_j\mid y_{j-1},\ldots,y_1,S\ge j)$ 的相应系数与方差。

#### 例 2：均值线性趋势

每个模式内假定均值随时间线性变化。不失一般性，时间点为 $\{1,\ldots,n\}$。$S=j$（模式 $j$）时，

$$
Y_{ik}\mid S=j\sim N(\beta_0^{(j)}+\beta_1^{(j)}k,\ \Sigma).
$$

只要 $j>1$，$(\beta_0^{(j)},\beta_1^{(j)})$ 就能依据线性假定识别。但时间 $j$ 之后的斜率不可识别（模式 $j$ 中没有超过时间 $j$ 的数据）。因此斜率应更确切地写成

$$
\beta_1^{(j)}k\,I\{j\ge k\}+\beta_1^{(j)\star}k\,I\{j<k\},
$$

于是隐含条件先验

$$
p(\beta_1^{(j)\star}\mid\beta_1^{(j)})=I\{\beta_1^{(j)\star}=\beta_1^{(j)}\}.
$$

**这里的敏感性参数被隐式设为零。** 想让斜率在退出后改变，就要把 $\beta_1^{(j)\star}$ 放开并设先验；线性趋势假定相当于给它一个点质量先验。

#### 例 3：参数化选择模型与共享参数模型

另外一些通过参数化建模假定识别外推分布的方法**不容许敏感性参数**（见第 18 章）：参数化选择模型（Diggle and Kenward, 1994; Cowles et al., 1996; Nandram and Choi, 2010）与参数化共享参数模型（Wu and Carroll, 1988; Li et al., 2007; Yuan and Yin, 2010）。它们的所有参数都可识别，因此没有空间容纳敏感性参数；这既是优点（模型简洁）也是缺点（无法做敏感性分析）。

#### 例 4：横断面选择模型

一个简明的横断面例子：

$$
\begin{aligned}
g(P(R_i=0\mid y_i,\boldsymbol\psi))&=\psi_0+\psi_1y_i,\\
Y_i\mid\mu,\sigma&\sim N(\mu,\sigma).
\end{aligned}
$$

若观测数据像原书图 5.1（印刷页 104）那样，是一个**左尾缺失**的正态分布，由于假定全数据反应服从正态，这表明 $y$ 的小值不太可能被观测到，因此 $\psi_1$ 将为负。这里 $\psi_1$ 可识别，但仍可对其设信息先验。5.7 节会讨论用贝叶斯非参数方法避免识别并容许敏感性参数。

#### 例 5：纵向选择模型中的 $\psi_2$

更一般的参数化选择模型（带协变量与单调缺失）：

$$
\begin{aligned}
g(P(R_{ij}=0\mid R_{i,j-1}=1,\boldsymbol y,\boldsymbol\psi))
&=\psi_0+\psi_1y_{j-1}+\psi_2y_j,\\
Y_i\mid\boldsymbol\gamma&\sim N(\boldsymbol X_i\boldsymbol\beta,\Sigma).
\end{aligned}
$$

看似敏感性参数的是 $\psi_2$，因为 $R_j=0$ 时 $y_j$ 未观测。然而该参数通常会被识别（Diggle and Kenward, 1994；Daniels and Hogan, 2008 第 8 章）。可以对其设信息先验，但先验与后验通常会**非常不同**（OASIS 案例，Daniels and Hogan, 2008 第 10 章）：数据通过观测到的 $y_{j-1}$ 与缺失模式间接提供了关于 $\psi_2$ 的信息，先验被数据「推开」。这提醒我们：**「参数出现在缺失模型里」不等于「参数不可识别」**，要具体分析。

### 交互演示：图 5.2

```html
<div class="viz" data-viz id="viz-05-delta">
  <div class="viz-head">
    <p class="viz-title">图 5.2　敏感性参数 Δ：观测似然完全平坦，边际结论由先验决定</p>
    <p class="viz-sub">教学构造（数值同本讲 R 复算第 2 节）。两模式模型：可识别的 E[Y2|R=1] = 1.10 固定不动；不可识别的 E[Y2|R=0] = 0.50 + Δ 随滑块移动；边际 E[Y2] = 0.6×1.10 + 0.4×E[Y2|R=0]。不是原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v05-delta">敏感性参数 Δ <output id="v05-delta-out">0.0</output></label>
        <input type="range" id="v05-delta" min="-2" max="2" step="0.1" value="0">
      </div>
      <div class="ctl">
        <label for="v05-pm">Δ 的先验均值</label>
        <select id="v05-pm">
          <option value="-1">−1</option>
          <option value="0" selected>0</option>
          <option value="1">1</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v05-ps">Δ 的先验 sd</label>
        <select id="v05-ps">
          <option value="0.3" selected>0.3</option>
          <option value="1">1.0</option>
        </select>
      </div>
    </div>
    <div id="v05-delta-fig"></div>
    <div class="viz-readout prose" id="v05-delta-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>边际 E[Y2]</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>E[Y2|R=0]（不可识别）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>E[Y2|R=1]（可识别）</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>先验驱动的后验</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v05-delta-fig");
    var sl = document.getElementById("v05-delta");
    var pm = document.getElementById("v05-pm");
    var ps = document.getElementById("v05-ps");
    var rd = document.getElementById("v05-delta-readout");
    if (!host || !window.MDM) return;
    var MDM = window.MDM;

    function draw() {
      var d = +sl.value, m = +pm.value, s = +ps.value;
      var xs = MDM.linspace(-2, 2, 41);
      var C = new MDM.Chart(host, {
        height: 330,
        xDomain: [-2, 2], yDomain: [-2, 2.8],
        xLabel: "敏感性参数 Δ", yLabel: "E[Y2]",
        xTicks: 5, yTicks: 6
      });
      C.setScales(xs, [-2, 2.8]).axes();

      C.line(xs.map(function (z) { return [z, 0.5 + z]; }), {
        color: "var(--series-2)", width: 2, dash: "6 4"
      });
      C.line(xs.map(function (z) { return [z, 0.86 + 0.4 * z]; }), {
        color: "var(--series-1)", width: 2.6
      });
      C.hline(1.1, { color: "var(--series-3)", dash: "2 4",
        label: "可识别：E[Y2|R=1] = 1.10" });
      C.vline(d, { color: "var(--ink-3)", dash: "3 4" });

      C.dots([[d, 0.86 + 0.4 * d]], { color: "var(--series-1)", r: 5.5 });
      C.dots([[d, 1.1]], { color: "var(--series-3)", r: 4.5 });

      var lo = 0.86 + 0.4 * (m - 1.96 * s);
      var hi = 0.86 + 0.4 * (m + 1.96 * s);
      C.line([[m, lo], [m, hi]], { color: "var(--series-4)", width: 2.2 });
      C.dots([[m, lo]], { color: "var(--series-4)", r: 3.5 });
      C.dots([[m, hi]], { color: "var(--series-4)", r: 3.5 });
      C.dots([[m, 0.86 + 0.4 * m]], { color: "var(--series-4)", r: 5 });

      document.getElementById("v05-delta-out").textContent = d.toFixed(1);
      var e0 = 0.5 + d, em = 0.86 + 0.4 * d;
      rd.innerHTML =
        "<p><strong>当前 Δ = " + d.toFixed(1) + "：</strong>不可识别部分 $E[Y_2\\mid R=0]=" + e0.toFixed(2) + "$，" +
        "边际 $E[Y_2]=0.6\\times1.10+0.4\\times" + e0.toFixed(2) + "=" + em.toFixed(3) + "$。" +
        "观测似然对 Δ <strong>完全平坦</strong>：上面这些 Δ 值给出同一个似然，数据无法挑出一个。</p>" +
        "<p>把先验 $\\Delta\\sim N(" + m + ",\\ " + s + "^2)$ 放在 Δ 上，因似然平坦，后验就是该先验：" +
        "$\\Delta\\mid y\\sim N(" + m + ",\\ " + s + "^2)$，于是 $E[Y_2]$ 的后验为 " +
        (0.86 + 0.4 * m).toFixed(3) + "，95% 可信区间 $(" + lo.toFixed(3) + ",\\ " + hi.toFixed(3) + ")$。" +
        "先验越窄，区间越窄——窄的是<strong>假定</strong>，不是数据。</p>";
    }

    [sl, pm, ps].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：三条线分别是可识别的 $E[Y_2\mid R=1]=1.10$、不可识别的 $E[Y_2\mid R=0]=0.50+\Delta$、以及边际 $E[Y_2]=0.86+0.4\Delta$。拖动 Δ，前两条线的相对位置变了，但观测似然一条也没变——图上没有「似然」这条线，因为它是一条水平线，画不出变化。右下角的紫色区间是「先验驱动的后验」：先验均值 $m$ 决定其位置，先验 sd 决定其长度。试把先验 sd 从 0.3 调到 1.0，区间立刻变宽；数据没有提供任何信息把它收窄。

### 5.5.5 混合模型的困难

作者一直主张混合模型是处理不可忽略缺失的最佳方法，但也列出几个挑战。

**模式太多**。一般混合模型按每个缺失模式定义混合。$p$ 个反应、始终观测首个值、单调缺失时有 $p$ 个模式；$p$ 大时按模式拟合很困难。纵向数据中已提出按数据依赖的方式对退出时点分组以减少模式数（Roy and Daniels, 2008）。对连续退出时间，Hogan, Lin, and Herman (2004)、Daniels and Hogan (2008, 案例 3)、Su and Hogan (2010)、Su (2012) 提出变系数模型。定义 $U$ 为退出时间，混合模型为

$$
\begin{aligned}
Y_{ij}\mid\boldsymbol\beta_i,U&\sim N(\beta_0(u)+b_{0i}+(\beta_1(u)+b_{1i})t_j,\ \sigma^2),\\
\boldsymbol\beta_i&\sim N(\boldsymbol 0,\boldsymbol\Theta(u)),\\
U&\sim F_{\boldsymbol\theta}.
\end{aligned}
$$

$F_{\boldsymbol\theta}$ 可非参数设定（5.7 节）；回归系数 $\beta(u)$ 需建模为退出时间的函数，惩罚样条（Ruppert et al., 2003）是简便选择。最终推断通常基于

$$
E[\boldsymbol Y]=\int E[\boldsymbol Y\mid U=u]\,dF(u).
$$

对 $Y\mid U$ 的非线性链接函数，解释可能成问题，可用边际化模型克服（Su, 2012）。按此设定没有敏感性参数；但与有限混合模型中的线性趋势类似，存在一个被隐式设为零的敏感性参数 $\Delta$：

$$
E[Y_{ij}\mid U]=\beta_0(u)+\beta_1(u)t_j+\Delta(t_j-u)_+.
$$

可以对 $\Delta$ 设先验，把它放开。

**无序或非单调缺失**。对无序的单调缺失或非单调缺失，如何构造模式并不清楚。Little (1993) 基于特定的缺失「簇」定义模式，但构造这些集合往往不直接。Lin et al. (2004) 用潜在亚组模型构造集合（类）；在属于某个集合的条件下，剩余缺失通常假定为可忽略。例如模式按退出时点定义且存在间断性缺失时，默认假定是「给定退出时间，间断性缺失可忽略」。这是**部分可忽略性**（Harel and Schafer, 2009）的特例，先前的模型已隐含此假定（如 Hogan and Laird, 1997）。在贝叶斯（及频率学派）推断中，以恰当而灵活的方式同时处理间断性缺失与退出缺失，仍是开放的研究领域。

---

## 5.6 后验分布的计算

### 5.6.1 Gibbs 抽样与 Metropolis–Hastings

大多数不完全数据模型，无论可忽略或不可忽略，都用 MCMC 对后验抽样。最常用的是 **Gibbs 抽样**：从每个参数（或参数块）的全条件分布中依次抽样。设参数向量 $\boldsymbol\theta=(\theta_1,\ldots,\theta_p)$，第 $k$ 次迭代：

$$
\begin{aligned}
\theta_1^{(k)}&\sim p(\theta_1\mid\theta_2^{(k-1)},\theta_3^{(k-1)},\ldots,\theta_p^{(k-1)},\boldsymbol y),\\
\theta_2^{(k)}&\sim p(\theta_2\mid\theta_1^{(k)},\theta_3^{(k-1)},\ldots,\theta_p^{(k-1)},\boldsymbol y),\\
&\ \vdots\\
\theta_p^{(k)}&\sim p(\theta_p\mid\theta_1^{(k)},\ldots,\theta_{p-1}^{(k)},\boldsymbol y).
\end{aligned}
$$

也可分块。例如全数据反应服从 $N(\boldsymbol\mu,\Sigma)$、对 $\boldsymbol\mu$ 与 $\Sigma$ 用条件共轭先验时，全条件分布分别是多元正态与逆 Wishart，一块抽 $\boldsymbol\mu$、一块抽 $\Sigma$。

若没有共轭先验，全条件分布没有闭式解，可用 **Metropolis–Hastings** 或切片抽样（Neal, 2003）。M–H 从候选分布抽样，以一定概率接受，使所得样本来自目标分布。设目标为 $p(\cdot)$、候选为 $q(\cdot\mid\cdot)$，第 $k$ 次抽

$$
\boldsymbol\theta^{(k)}\sim q(\cdot\mid\boldsymbol\theta^{(k-1)}),
$$

以概率

$$
\min\left\{1,\ 
\frac{p(\boldsymbol\theta^{(k)})\,q(\boldsymbol\theta^{(k-1)}\mid\boldsymbol\theta^{(k)})}
{p(\boldsymbol\theta^{(k-1)})\,q(\boldsymbol\theta^{(k)}\mid\boldsymbol\theta^{(k-1)})}
\right\}
$$

接受。随机游走 M–H 取 $q(\cdot\mid\boldsymbol\theta^{(k-1)})$ 为均值 $\boldsymbol\theta^{(k-1)}$、方差 $\tau^2$ 的正态（或 $t$）分布；$\tau^2$ 应调到接受概率约 30%（Gelman et al., 1997）。另一种是从 $p(\cdot)$ 的近似抽样（如拉普拉斯近似，Tierney and Kadane, 1986），此时 $q(\cdot\mid\boldsymbol\theta)=\hat p(\cdot)$ 常不依赖 $\boldsymbol\theta$，希望接受概率接近 1。

### 5.6.2 数据增强

不完全数据带来额外难题。以贝叶斯可忽略下的多元正态模型为例：把 $\boldsymbol y$ 换成 $\boldsymbol y_{\mathrm{obs}}$ 后，$\Sigma$ 的全条件分布不再是逆 Wishart。一般而言，针对全数据反应后验设定的条件共轭先验，对观测数据反应后验的全条件分布往往并不共轭。

**数据增强**（data augmentation, Hobert, 2010）解决这个问题：每次迭代把缺失数据 $\boldsymbol y_{\mathrm{mis}}$ 与参数一起抽。于是从参数的全条件分布抽样就等同于没有缺失数据的情形。这相当于在每次迭代**显式**填补缺失数据，而不是像 5.4 节那样把缺失数据积分掉、在观测数据后验上操作；因此仍然是从观测数据后验中获得参数的样本。第 $k$ 次迭代依次抽

$$
\begin{aligned}
\boldsymbol y_{\mathrm{mis}}^{(k)}&\sim p(\boldsymbol y_{\mathrm{mis}}\mid\boldsymbol\mu^{(k-1)},\Sigma^{(k-1)},\boldsymbol y_{\mathrm{obs}}),\\
\boldsymbol\mu^{(k)}&\sim p(\boldsymbol\mu\mid\Sigma^{(k-1)},\boldsymbol y_{\mathrm{mis}}^{(k)},\boldsymbol y_{\mathrm{obs}}),\\
\Sigma^{(k)}&\sim p(\Sigma\mid\boldsymbol\mu^{(k)},\boldsymbol y_{\mathrm{mis}}^{(k)},\boldsymbol y_{\mathrm{obs}}).
\end{aligned}
$$

现在参数的全条件分布基于全数据 $\boldsymbol y^{(k)}=(\boldsymbol y_{\mathrm{mis}}^{(k)},\boldsymbol y_{\mathrm{obs}})$，条件共轭性得以保持：$\boldsymbol\mu$ 与 $\Sigma$ 的全条件分别是多元正态与逆 Wishart。数据增强这一步本身只是一个（多元）正态分布。

在贝叶斯不可忽略模型中也有类似优势。考虑参数化选择模型

$$
g(P(R_{ij}=0\mid R_{i,j-1}=1,\boldsymbol y,\boldsymbol\psi))
=\psi_0+\psi_1y_{j-1}+\psi_2y_j,
\tag{5.7}
$$

$$
Y_i\mid\boldsymbol\gamma\sim N(\boldsymbol X_i\boldsymbol\beta,\Sigma),
\tag{5.8}
$$

其中 $j=1,\ldots,n$，$\boldsymbol\gamma=(\boldsymbol\beta,\Sigma)$。单调缺失下假定个体 $i$ 有 $n_i-1$ 个观测反应。观测数据后验正比于

$$
\begin{aligned}
\prod_i\int\Bigl\{&\prod_{j=1}^{n_i-1}p(r_{ij}=1\mid r_{i,j-1}=1,y_{i,j-1},y_{ij};\boldsymbol\psi)\,
p(y_{ij}\mid y_{i1},\ldots,y_{i,j-1};\boldsymbol\gamma)\Bigr\}\\
&\times p(r_{i,n_i}=0\mid r_{i,n_i-1}=1,y_{i,n_i-1},y_{i,n_i};\boldsymbol\psi)\,
p(y_{i,n_i}\mid y_{i1},\ldots,y_{i,n_i-1};\boldsymbol\gamma)\\
&\times dy_{i,n_i}\,p(\boldsymbol\psi,\boldsymbol\gamma).
\end{aligned}
\tag{5.9}
$$

它带来两个问题：观测数据似然没有闭式解，参数的全条件分布也没有一个闭式解。借助数据增强，给定已填补的缺失数据 $(y_{i,n_i},\ldots,y_{in})$ 后，抽样就在一个无缺失的二元数据模型 (5.7) 与一个无缺失的多元正态模型 (5.8) 上进行。

共享参数模型也有类似优势。简单共享参数模型：

$$
g(P(R_{ij}=0\mid R_{i,j-1}=1,\boldsymbol y,\boldsymbol\beta_i,\boldsymbol\psi))
=\psi_0+\psi_1b_i,
\tag{5.10}
$$

$$
Y_i\mid\boldsymbol\gamma,b_i\sim N(\boldsymbol X_i\boldsymbol\beta+b_i\boldsymbol 1,\sigma^2\boldsymbol I),
\tag{5.11}
$$

$$
b_i\mid\tau^2\sim N(0,\tau^2),
\tag{5.12}
$$

其中 $j=1,\ldots,n$，$\boldsymbol\gamma=(\boldsymbol\beta,\sigma^2)$。观测数据后验为

$$
\begin{aligned}
\prod_i\int\Bigl\{&\prod_{j=1}^{n_i-1}p(r_{ij}=1\mid r_{i,j-1}=1,b_i;\boldsymbol\psi)\,
p(y_{ij}\mid y_{i1},\ldots,y_{i,j-1};\boldsymbol\gamma,b_i)\Bigr\}\\
&\times p(r_{i,n_i}=0\mid r_{i,n_i-1}=1,b_i;\boldsymbol\psi)\,
p(y_{i,n_i}\mid y_{i1},\ldots,y_{i,n_i-1};\boldsymbol\gamma)\\
&\times p(b_i\mid\tau^2)\,db_i\,dy_{i,n_i}\,p(\boldsymbol\psi,\boldsymbol\gamma,\tau^2).
\end{aligned}
\tag{5.13}
$$

它同样难以处理；但通过从全条件分布抽 $b_i$、并对缺失的 $y$ 作数据增强，抽样就在一个贝叶斯 logistic 回归（无缺失）与一个带随机效应的多元正态回归上进行。

对混合模型，观测数据分布的参数通常直接赋先验，往往不需要数据增强。例如单调缺失下的混合模型

$$
Y_j\mid y_1,\ldots,y_{j-1},S=k
\sim N\Bigl(\beta_0^{(k)}+\sum_{k'=1}^{j-1}\beta_{k'}^{(k)}y_{k'},\ \tau^{(k)}\Bigr).
$$

对 $j\le k$，参数可识别；先验通常直接加在 $\boldsymbol\beta$ 与 $\tau$（即观测数据模型参数）上。数据增强（对 $S=k$ 增强 $(Y_{k+1},\ldots,Y_n)$）不带来计算优势。

**与 EM 的关系**：数据增强与 EM 算法（Dempster, Laird, and Rubin, 1977）密切相关。两者都在全数据似然（后验）比观测数据似然（后验）更易处理时使用。MCMC 的数据增强步骤有闭式解，正对应 EM 的 E 步有闭式解。

**软件**：WinBUGS（Lunn et al., 2012）最常用，用户只需指定模型与先验，无需推导全条件分布；但必须检查 MCMC 的混合与收敛（Gelman et al., 2010）。Daniels and Hogan (2008) 的大多数算例用它。

### 交互演示：图 5.3

```html
<div class="viz" data-viz id="viz-05-da">
  <div class="viz-head">
    <p class="viz-title">图 5.3　数据增强：每轮先填补缺失值，再抽参数</p>
    <p class="viz-sub">教学构造：30 个观测、8 个缺失的 Gibbs 抽样，两条链各 400 轮，前 100 轮为烧入期。红线与蓝线是 μ 的两条链；灰绿细线是第 9 个个体的填补值。拖动轮次滑块，看参数与填补值如何交替更新。不是原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v05-k">显示到第 k 轮 <output id="v05-k-out">200</output></label>
        <input type="range" id="v05-k" min="50" max="400" step="10" value="200">
      </div>
    </div>
    <div id="v05-da-fig"></div>
    <div class="viz-readout prose" id="v05-da-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>μ 链 1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>μ 链 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>第 9 个个体的填补值</span>
      <span class="item"><span class="swatch" style="background:var(--series-6);opacity:.35"></span>烧入期</span>
    </div>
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
  function rnorm(rng) {
    var u = 0, v = 0;
    while (u === 0) u = rng();
    while (v === 0) v = rng();
    return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
  }
  function rgamma(rng, shape) {
    if (shape < 1) return rgamma(rng, shape + 1) * Math.pow(rng(), 1 / shape);
    var d = shape - 1 / 3, c = 1 / Math.sqrt(9 * d);
    while (true) {
      var x = rnorm(rng), v = 1 + c * x;
      if (v <= 0) continue;
      v = v * v * v;
      var u = rng();
      if (u < 1 - 0.0331 * x * x * x * x) return d * v;
      if (Math.log(u) < 0.5 * x * x + d * (1 - v + Math.log(v))) return d * v;
    }
  }

  function init() {
    var host = document.getElementById("v05-da-fig");
    var sl = document.getElementById("v05-k");
    var rd = document.getElementById("v05-da-readout");
    if (!host || !window.MDM) return;
    var MDM = window.MDM;

    var n = 30, miss = [8, 11, 15, 19, 21, 24, 27, 29];
    var rng = mulberry32(20260505);
    var y = [], yobs = [], i;
    for (i = 0; i < n; i++) y.push(1.5 + 2 * rnorm(rng));
    for (i = 0; i < n; i++) yobs.push(miss.indexOf(i) >= 0 ? NaN : y[i]);

    function gibbs(iter, startMu, startS2, seed) {
      var g = mulberry32(seed), mu = startMu, s2 = startS2;
      var out = { mu: [], s2: [], imp: [] };
      for (var k = 0; k < iter; k++) {
        var yf = yobs.slice(), firstImp = null;
        for (var j = 0; j < miss.length; j++) {
          var idx = miss[j];
          yf[idx] = mu + Math.sqrt(s2) * rnorm(g);
          if (j === 0) firstImp = yf[idx];
        }
        var ybar = 0;
        for (i = 0; i < n; i++) ybar += yf[i];
        ybar /= n;
        var prec = 1e-4 + n / s2;
        var m = (n / s2 * ybar) / prec;
        mu = m + Math.sqrt(1 / prec) * rnorm(g);
        var ss = 0;
        for (i = 0; i < n; i++) ss += Math.pow(yf[i] - mu, 2);
        s2 = (0.01 + ss / 2) / rgamma(g, 0.01 + n / 2);
        out.mu.push(mu); out.s2.push(s2); out.imp.push(firstImp);
      }
      return out;
    }

    var c1 = gibbs(400, 0, 1, 12345);
    var c2 = gibbs(400, 5, 10, 67890);
    var obsMean = 0;
    var nObs = 0;
    for (i = 0; i < n; i++) if (!isNaN(yobs[i])) { obsMean += yobs[i]; nObs++; }
    obsMean /= nObs;

    function draw() {
      var K = +sl.value;
      var xs = [], a1 = [], a2 = [], ai = [];
      for (var k = 1; k <= K; k++) {
        xs.push(k);
        a1.push([k, c1.mu[k - 1]]);
        a2.push([k, c2.mu[k - 1]]);
        ai.push([k, c1.imp[k - 1]]);
      }
      var C = new MDM.Chart(host, {
        height: 330,
        xDomain: [1, K], yDomain: [-4, 5.5],
        xLabel: "迭代轮次 k", yLabel: "取值",
        xTicks: 6, yTicks: 6
      });
      C.setScales(xs, [-4, 5.5]).axes();

      if (K > 100) {
        C.rect(1, -4, 99, 9.5, {
          color: "var(--series-6)", opacity: 0.10, radius: 0
        });
        C.text(C.x(50), 16, "烧入期", { anchor: "middle", size: 10, color: "var(--ink-3)" });
      }
      C.hline(obsMean, { color: "var(--ink-3)", dash: "2 4" });
      C.text(C.x(1) + 8, C.m.top + 14, "虚线：观测均值 " + obsMean.toFixed(2), {
        anchor: "start", size: 10, color: "var(--ink-2)"
      });
      C.line(ai, { color: "var(--series-3)", width: 1, opacity: 0.4 });
      C.line(a1, { color: "var(--series-1)", width: 2 });
      C.line(a2, { color: "var(--series-2)", width: 2 });

      document.getElementById("v05-k-out").textContent = K;
      var m1 = c1.mu[K - 1], m2 = c2.mu[K - 1], im = c1.imp[K - 1];
      var mean1 = 0, mean2 = 0, cnt = 0;
      for (var j = 200; j < 400; j++) { mean1 += c1.mu[j]; mean2 += c2.mu[j]; cnt++; }
      mean1 /= cnt; mean2 /= cnt;
      rd.innerHTML =
        "<p><strong>第 " + K + " 轮：</strong>链 1 的 $\\mu^{(" + K + ")}$ = " + m1.toFixed(3) +
        "；链 2 的 $\\mu^{(" + K + ")}$ = " + m2.toFixed(3) +
        "；第 9 个个体的 Y2 填补值 $y_{\\mathrm{mis}}^{(" + K + ")}$ = " + im.toFixed(3) + "。</p>" +
        "<p>每一轮的顺序是：<strong>①</strong> 从 $p(y_{\\mathrm{mis}}\\mid\\mu,\\sigma^2)$ 抽缺失值；" +
        "<strong>②</strong> 从 $p(\\mu\\mid\\sigma^2,y_{\\mathrm{mis}},y_{\\mathrm{obs}})$ 抽 μ；" +
        "<strong>③</strong> 从 $p(\\sigma^2\\mid\\mu,y_{\\mathrm{mis}},y_{\\mathrm{obs}})$ 抽 σ²。" +
        "参数与缺失值交替更新，所以填补值不是一次定死的，而是每轮都在动。</p>" +
        "<p>后 200 轮：链 1 均值 " + mean1.toFixed(3) + "，链 2 均值 " + mean2.toFixed(3) +
        "，差 " + Math.abs(mean1 - mean2).toFixed(4) + "。两条链从 0 与 5 出发，很快混到一起；" +
        "但相邻轮次仍有相关性（lag-1 约 0.3），有效样本量小于迭代次数。单轮取值可以差很多，这是 MCMC 相关性的正常表现；比较收敛要看后段均值，而不是某一轮的两个数。</p>";
    }

    sl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：前 100 轮为烧入期（浅色带），两条链分别从 $\mu=0$ 与 $\mu=5$ 出发，很快收敛到观测均值附近。灰绿细线是第 9 个个体的缺失值在每轮的填补值：它围绕 $\mu$ 上下波动，因为每次迭代都从 $N(\mu,\sigma^2)$ 重抽，而不是把第一次的填补值固定下来。这正是数据增强与「一次填补」的区别：**填补的不确定性被保留在链中**。拖动滑块到 50 轮，链还没混好；到 400 轮，两条链的均值差已在千分位。

---

## 5.7 非参数贝叶斯推断

原则上，若要对全数据模型作推断，可以用贝叶斯非参数方法估计**观测数据模型**，但外推分布估计不到。Wang et al. (2011) 针对带不可忽略退出的纵向二元数据采用了这一思路：二分类反应与观测示性变量的联合分布是多项分布，但观测时点增加时维数迅速增大、单元格稀疏或为空，饱和多项模型估不好。

策略：对多项分布的单元格概率设一个以**简约且恰当的模型**（含未知参数）为中心的 Dirichlet 先验，再引入未知的精度参数。更具体地，令 $\boldsymbol W$ 服从带共轭 Dirichlet 先验的饱和多项分布，

$$
\boldsymbol\theta\sim\mathrm{Dirichlet}\bigl(\eta\,\boldsymbol\pi(\boldsymbol\alpha)\bigr),
$$

其中 $E[\boldsymbol\theta]=\boldsymbol\pi(\boldsymbol\alpha)$，$\mathrm{Var}[\boldsymbol\theta]\propto\eta$。$\boldsymbol\pi$ 可设为基于对数线性模型的简约收缩目标，$\eta$ 可赋均匀收缩先验（Daniels, 1999），它是正常先验；推导见 Daniels, Wang, and Marcus (2013)。对连续型反应向量，可用 Dirichlet 过程混合（MacEachern and Müller, 1998）。

对连续反应，选择模型与共享参数模型要想超出单变量设定而真正非参数，很困难。Scharfstein et al. (2003) 在单变量反应下对全数据反应分布用 Dirichlet 过程（DP）先验，对缺失机制用参数 logistic 模型。$G_0$ 设为均值为 $\mu$、方差为 $\sigma^2$ 的正态；此时 $\psi_1$ 不可识别，是敏感性参数。**让全数据反应模型保持非参数，就为缺失机制中的敏感性参数腾出了空间**——参数模型把所有参数都识别了，反而没有位置放敏感性参数。

纵向连续反应下，全数据反应模型仍可非参数，但缺失机制的非参数设定很难：

$$
p(\boldsymbol r_i\mid\boldsymbol y_i;\boldsymbol\psi)
=\prod_j p(r_{ij}\mid r_{i,j-1}=1,\bar{\boldsymbol y}_{ij};\boldsymbol\psi_0),
$$

其中 $\bar{\boldsymbol y}_{ij}=(y_{i1},\ldots,y_{i,j-1})$，高维函数 $h_j(\bar{\boldsymbol y}_{ij};\boldsymbol\psi_0)$ 需非参数估计，很困难。共享参数模型也有类似问题。

在混合模型中，对**观测数据模型**完全非参数更可行：

- 分类数据：带收缩的饱和多项分布；
- 连续数据：Dirichlet 过程混合（Escobar and West, 1995）。

之后可通过为外推分布设信息先验（Wang et al., 2011）或借助识别性限制（Linero and Daniels, 2013）完成全数据反应模型的识别。也有作者只对模型的一部分作非参数设定：辅助协变量边际分布（Daniels, Wang, and Marcus, 2013）、连续时间退出时间的边际分布（Su, 2012）、选择模型中的样条（Chen and Ibrahim, 2006）、随退出时间变化的均值（Daniels and Hogan, 2008; Su and Hogan, 2010; Su, 2012）、共享参数模型中的非参数随机效应（Rizopoulos and Ghosh, 2011）。

但作者提醒：这些做法虽比全参数模型稳健，**大多数仍不允许引入敏感性参数**；此外，全数据模型对观测数据的拟合可能在这一过程中被「丢失」，因此 5.3 节讨论的模型拟合评估变得必不可少。

---

## 5.8 结语与未来方向

本章回顾并介绍了不完全数据推断的贝叶斯方法：模型选择与拟合评估的恰当做法、有辅助协变量时一致的贝叶斯推断、不可忽略缺失的建模方法与先验之间的联系、数据增强与多重填补的联系、以及贝叶斯非参数方法。

作者列出的开放问题：

1. **分位数回归**：多数方法隐含聚焦均值回归，但协变量对各分位数的影响也可能重要。Yuan and Yin (2010) 用共享参数模型做不可忽略缺失下的贝叶斯分位数回归，完全可识别，但不允许敏感性参数；仍需发展允许敏感性参数的方法。
2. **可忽略与不可忽略模型的比较**：5.3 节的原则在「可忽略 vs 不可忽略」的比较中仍悬而未决，因为可忽略模型没有为缺失情况显式指定模型。
3. **辅助协变量的扩展**：容纳对可忽略性的偏离（借助敏感性参数），允许连续型与/或时变辅助协变量。
4. **同时处理退出与间断性缺失**：完全模型基方法仍需发展；混合模型框架下其他替代假定难以设定。
5. **先验提炼**：在具体应用背景下，给出易于理解的参数化，使专家能在此基础上提供信息。
6. **因果推断中的缺失**：反事实通常被视为缺失数据，但除此之外，本可观测的数据本身也有缺失；许多现有方法没有为处理缺失提供有依据的途径。

---

## 教学补充

### 补充 A：后验方差下界的推导

第 95 页的方差公式不是近似，而是精确的。推导只用两步。

第一步，把 $\mu$ 写成

$$
\mu=\theta\mu_0+(1-\theta)\mu_1.
$$

第二步，注意在给定数据的后验中，$\mu_0$ 与 $\mu_1$ 条件独立：先验独立，且似然只涉及 $\mu_1$（因为只有 $R=1$ 的 $y_i$ 进入 $\mu_1$ 的更新；$\mu_0$ 不出现在任何观测数据的似然里）。因此

$$
\operatorname{Var}(\mu\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r)
=\theta^2\operatorname{Var}(\mu_0\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r)
+(1-\theta)^2\operatorname{Var}(\mu_1\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r).
$$

而

$$
\operatorname{Var}(\mu_0\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r)=\tau_0
$$

（数据不更新 $\mu_0$），

$$
\operatorname{Var}(\mu_1\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r)
=\frac{1}{1/\tau_1+N_1/\sigma^2}
$$

（正态—正态共轭）。代入即得第 95 页的方差公式。

这个推导说明：**下界不是技术性副产品，而是「缺失部分的后验等于先验」的直接后果。** 若把 $\tau_0$ 设得很大，下界 $\theta\sqrt{\tau_0}$ 很大，区间很宽——这是诚实的代价。若把 $\tau_0$ 设得很小，区间很窄，但窄的是先验的信念，不是数据的信息。R 复算第 1 节的表把这一点列成了 16 行数字：$\theta=0.8$、$a_0=+4$ 时后验均值 3.398、后验 sd 0.800，恰好等于 $\theta\sqrt{\tau_0}$；改变先验均值 $a_0$，后验均值随之平移，sd 不变。

### 补充 B：为什么观测似然对敏感性参数平坦

以 5.5 节的双模式模型为例。设 $R=1$ 的比例为 $\pi_1=0.6$，$R=0$ 的比例为 $\pi_0=0.4$。可识别部分：

$$
E[Y_2\mid R=1]=\beta_0+\beta_1\mu_1=1.10.
$$

不可识别部分：

$$
E[Y_2\mid R=0]=\beta_0+\Delta+\beta_1\mu_0=0.50+\Delta.
$$

边际：

$$
E[Y_2]=\pi_1E[Y_2\mid R=1]+\pi_0E[Y_2\mid R=0]
=0.86+0.4\Delta.
$$

观测数据包含 $R=1$ 的 $Y_2$ 与全部 $R$，但不包含任何 $R=0$ 的 $Y_2$。$\Delta$ 只进入 $p(y_2\mid R=0)$，而这项从未被观测，所以似然对 $\Delta$ 的导数为零：

$$
\frac{\partial}{\partial\Delta}\ell_{\mathrm{obs}}(\Delta,\boldsymbol\xi_M)=0
\quad\text{对所有 }\Delta.
$$

于是后验

$$
p(\Delta,\boldsymbol\xi_M\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r)
\propto p(\boldsymbol y_{\mathrm{obs}},\boldsymbol r\mid\boldsymbol\xi_M)\,
p(\Delta)\,p(\boldsymbol\xi_M),
$$

对 $\Delta$ 的边缘后验就是先验 $p(\Delta)$。R 复算第 2 节的六个先验给出六个后验：$N(-1,0.3^2)\to0.460\ (0.225,0.695)$，$N(+1,1.0^2)\to1.260\ (0.476,2.044)$。**数据没有参与选择，选择完全由先验做出。** 这不是贝叶斯方法的缺陷，而是它的诚实：它把选择摆在了明处，并且允许你换一个先验看结论是否稳健。

### 补充 C：数据增强、EM 与多重填补的关系

| 方法 | 缺失值怎么处理 | 参数怎么更新 | 不确定性来源 |
|---|---|---|---|
| EM | E 步计算缺失数据的条件期望 | M 步最大化全数据似然 | 只给点估计；渐近方差需另算 |
| 数据增强 | 每轮从条件分布**抽**缺失值 | 从全条件分布抽参数 | MCMC 后验，含参数与缺失值双重不确定性 |
| 多重填补 | 抽 $m$ 组完整数据 | 每组分别拟合，Rubin 规则合并 | 组内方差 + 组间方差 |

三者的共同点：都把「全数据似然易处理、观测数据似然难处理」转化为「在完整数据上做简单事」。差别在**如何表示缺失值的不确定性**：EM 用期望（点），数据增强用抽样（分布），MI 用有限个填补（近似分布）。当 $m\to\infty$ 且填补模型与推断模型相容时，MI 与数据增强给出相同的后验。数据增强的填补步骤有闭式解，对应 EM 的 E 步有闭式解；数据增强的参数抽步骤没有闭式解时，用 M–H 或切片抽样。

---

## 案例

### 设计

一项两臂试验，$n=300$，1:1 随机分组。基线 $Y_1\sim N(0,1)$；第 2 次测量

$$
Y_2=0.5+0.8\,\mathrm{arm}+(0.6+0.6\,\mathrm{arm})Y_1+\varepsilon,\qquad
\varepsilon\sim N(0,1).
$$

因此真实的平均治疗效应（ATE）为 0.8。退出只发生在第 2 次测量：完成概率

$$
P(R_2=1\mid Y_1)=\operatorname{logit}^{-1}(1.2+0.9Y_1).
$$

**教学构造，不是原书数据。** 这个设计的要点：退出依赖 $Y_1$，而 $Y_1$ 与 $Y_2$ 的关系在两组不同（对照组斜率 0.6，试验组斜率 1.2）。因此完整病例分析会因「完成者的 $Y_1$ 分布不同」而产生偏倚：试验组完成者的 $Y_2$ 被 $Y_1$ 抬得更高，ATE 被高估。

### 分析

R 复算第 4 节给出：

- 完成率：对照组 68.0%，试验组 70.7%；
- 完成者 $Y_1$ 均值 0.22，退出者 $-0.55$——完成与 $Y_1$ 正相关；
- 完整病例 ATE = 0.992（95% CI 0.602, 1.381）；
- 含 $Y_1$ 交互的 MAR 回归 ATE = 0.893（0.590, 1.196）；
- MI（MAR，$m=20$）ATE = 0.938（0.558, 1.317）；
- 真值 0.800。

完整病例高估约 0.19，置信区间仍覆盖真值但明显上偏；MAR 回归与 MI 把偏倚拉回一半以上。**为什么 MAR 方法能纠偏？** 因为缺失机制只依赖 $Y_1$，而 $Y_1$ 被完整观测；给定 $Y_1$ 与 arm，$Y_2$ 的缺失与取值无关。回归与 MI 都用了这个条件分布，完整病例没有。

### 敏感性分析

MAR 只是一个假定。若试验组退出者的 $Y_2$ 比 MAR 预测低 $\Delta$，则填补值整体下移，ATE 随之下调。R 复算第 4 节：

| Δ | ATE | 95% CI |
|---|---|---|
| −1.0 | 1.231 | (0.855, 1.607) |
| −0.5 | 1.084 | (0.709, 1.460) |
| 0.0 | 0.938 | (0.558, 1.317) |
| +0.5 | 0.791 | (0.404, 1.178) |
| +1.0 | 0.644 | (0.245, 1.043) |

注意 Δ 每改变 0.5，ATE 改变约 0.147，而不是 0.5。原因：Δ 只加在试验组**被填补**的个体上。试验组 150 人中约 44 人缺失，占 29.3%；试验组均值因此移动 $0.293\Delta$，ATE 也随之移动 $0.293\Delta$。表中 Δ 的步长是 0.5，所以每格约 0.147。读表时要看清「Δ 加在谁身上、占多大比例」。

结论：在 MAR 下 ATE 约 0.94；若试验组退出者差 0.5 分，ATE 降到 0.79；差 1 分则降到 0.64。区间在 Δ=+1 时仍不包含 0，说明「治疗有效」这一结论对中等程度的 NMAR 偏离是稳健的；但效应大小的不确定性很大。**这就是敏感性分析的正确用法：不是找一个「真 Δ」，而是看结论在合理范围内的变化。**

---

## R 复算

脚本 `code/chapter-05.R`，R 4.6.0。第 1–3 节为 base R；第 4 节使用 mice 3.19.0（已安装）。所有模拟与数据为教学构造。以下为实际运行输出（`Rscript code/chapter-05.R`，exit 0）：

```text
== 1. 缺失部分的先验不会被数据淹没 ==
N1=100，ybar1=1.0，sigma=1.0，B=0.9901（观测部分的后验收缩因子）
theta  a0   后验均值   后验sd   95% 可信区间
0.0  -2.0     0.990    0.100   ( 0.795,  1.185)
0.0  +0.0     0.990    0.100   ( 0.795,  1.185)
0.0  +2.0     0.990    0.100   ( 0.795,  1.185)
0.0  +4.0     0.990    0.100   ( 0.795,  1.185)
0.2  -2.0     0.392    0.215   (-0.030,  0.814)
0.2  +0.0     0.792    0.215   ( 0.370,  1.214)
0.2  +2.0     1.192    0.215   ( 0.770,  1.614)
0.2  +4.0     1.592    0.215   ( 1.170,  2.014)
0.5  -2.0    -0.505    0.502   (-1.490,  0.480)
0.5  +0.0     0.495    0.502   (-0.490,  1.480)
0.5  +2.0     1.495    0.502   ( 0.510,  2.480)
0.5  +4.0     2.495    0.502   ( 1.510,  3.480)
0.8  -2.0    -1.402    0.800   (-2.970,  0.167)
0.8  +0.0     0.198    0.800   (-1.370,  1.767)
0.8  +2.0     1.798    0.800   ( 0.230,  3.367)
0.8  +4.0     3.398    0.800   ( 1.830,  4.967)
注意：theta 固定、N1 增大时，后验 sd 趋于 theta*sqrt(tau0)，不会趋于 0。
MAR 相当于 mu0=mu1 的退化先验；本例中它把两个不同的均值强行设为相等。

== 2. 敏感性参数：观测似然不变，结论随假定变 ==
可识别：E[Y2|R=1] = 1.100；pi0=0.4, pi1=0.6
Delta     E[Y2|R=0]   E[Y2]（边际）
 -2.0        -1.500         0.060
 -1.0        -0.500         0.460
 +0.0         0.500         0.860
 +0.5         1.000         1.060
 +1.0         1.500         1.260
 +2.0         2.500         1.660
所有 Delta 给出相同的观测数据似然（Delta 只进入不可识别的 R=0 条件分布）。
若给 Delta 一个先验 N(m, s^2)，后验就是该先验（似然平坦）：
先验            后验 E[Y2]   95% 可信区间
N(-1.0, 0.3^2)       0.460      ( 0.225,  0.695)
N(-1.0, 1.0^2)       0.460      (-0.324,  1.244)
N(+0.0, 0.3^2)       0.860      ( 0.625,  1.095)
N(+0.0, 1.0^2)       0.860      ( 0.076,  1.644)
N(+1.0, 0.3^2)       1.260      ( 1.025,  1.495)
N(+1.0, 1.0^2)       1.260      ( 0.476,  2.044)

== 3. 数据增强（Gibbs 抽样）：缺失值每轮填补 ==
n=200，缺失 60 个；观测均值 1.489，观测 sd 2.030
链 1（初值 mu=0, sigma2=1）：
    mean       sd  lo.2.5% hi.97.5% 
   1.485    0.173    1.136    1.822 
    mean       sd  lo.2.5% hi.97.5% 
   2.044    0.123    1.817    2.298 
链 2（初值 mu=5, sigma2=10）：
    mean       sd  lo.2.5% hi.97.5% 
   1.484    0.174    1.149    1.830 
    mean       sd  lo.2.5% hi.97.5% 
   2.046    0.125    1.816    2.311 
两条链的 mu 后验均值差：0.0006；sigma 后验均值差：0.0020
mu 的 lag-1 自相关：0.318；按 100 阶自相关估计的有效样本量约 2202
完整数据（含缺失值真值）的均值 1.523，sd 1.969；观测部分均值 1.489

== 4. 案例：两臂试验的退出与 Delta 敏感性分析 ==
完成率：对照组 68.0%，试验组 70.7%
完成者 Y1 均值 0.22，退出者 Y1 均值 -0.55（完成与 Y1 正相关）
真值 ATE = 0.800
完整病例 ATE = 0.992（95% CI 0.602, 1.381）
含 Y1 交互的 MAR 回归 ATE = 0.893（95% CI 0.590, 1.196）
MI（MAR）ATE = 0.938（95% CI 0.558, 1.317）
Delta 敏感性分析：试验组缺失的 Y2 比 MAR 预测低 Delta
Delta   ATE     95% CI
-1.0    1.231   ( 0.855,  1.607)
-0.5    1.084   ( 0.709,  1.460)
+0.0    0.938   ( 0.558,  1.317)
+0.5    0.791   ( 0.404,  1.178)
+1.0    0.644   ( 0.245,  1.043)
Delta=0 即 MAR 的 MI 结果；Delta>0 表示试验组退出者更差，ATE 相应下调。
同一条观测数据、同一组填补模型，只有 Delta 这一个不可识别假定在变。
```

### 结果解读

**第 1 节**：$\theta=0$ 时四行完全相同（0.990），因为缺失组不存在，先验被数据淹没。$\theta=0.2$ 时后验 sd 0.215，不是 $\theta\sqrt{\tau_0}=0.2$，因为数据部分还贡献了 $(0.8)^2/101=0.0063$。$\theta=0.8$ 时 sd 恰好 0.800 $=\theta\sqrt{\tau_0}$，数据部分仅 0.04/101，可以忽略。后验均值随 $a_0$ 线性平移，斜率就是 $\theta$：$\theta=0.8$ 时 $a_0$ 每增 2，后验均值增 1.6。

**第 2 节**：六个 $\Delta$ 给出六个边际均值（0.060 到 1.660），但它们的观测似然完全相同。先验表更直接：先验均值决定后验位置（−1→0.460，0→0.860，+1→1.260），先验 sd 只决定区间宽度，不改变位置。这正是第 95 页方差公式的道理：当似然平坦时，后验等于先验。

**第 3 节**：两条链从 $(0,1)$ 与 $(5,10)$ 出发，后验均值差 0.0006、sigma 后验均值差 0.0020，收敛良好。lag-1 自相关 0.318，按 100 阶自相关估计的有效样本量约 2202，远小于 5000 次保留抽样——MCMC 的样本不是独立的。后验均值 1.485 接近观测均值 1.489，而不是完整数据均值 1.523；在 MCAR 下，观测均值是无偏的，后验围绕它波动，差 0.038 来自抽样误差。

**第 4 节**：完整病例 0.992 比真值高 0.192；MAR 回归 0.893、MI 0.938，分别把偏倚缩小到 0.093 与 0.138。MI 比回归更接近真值并非必然（单次模拟），两者的区间都覆盖 0.8。$\Delta$ 表显示 ATE 每 0.5 下移约 0.147：试验组 150 人中约 44 人被填补（29.3%），故 ATE 随 Δ 的斜率约为 0.293。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 5.1　先验权重的算术</div>
<p>设 $N=200$，缺失比例 $\theta=0.4$，$\bar y_1=2$，$\sigma=2$，$\tau_1=4$，$a_1=0$，$\tau_0=1$，$a_0=5$。用第 95 页的后验均值与方差公式计算、后验 sd 与 95% 可信区间。若把 $N$ 增到 20000，哪些量变了、哪些没变？</p>
<details><summary>展开答案</summary>
<div><p>$B=4/(4+4/200)=0.9950$；后验均值 $=0.4\times5+0.6\times(0.995\times2)=2+1.194=3.194$。方差 $=0.16\times1+0.36/(1/4+200/4)=0.16+0.00717=0.1672$，sd $=0.409$，区间 $(2.393,3.995)$。$N=20000$ 时 $B=0.99995$，均值 $3.1999$，方差 $0.16+0.0000717=0.16007$，sd $=0.4001$。变化的是数据部分（几乎消失），不变的是先验部分 $0.16$；sd 趋于 $\theta\sqrt{\tau_0}=0.4$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.2　MAR 作为退化先验</div>
<p>在 5.2.2 节的模型里，若 $\theta=0.5$、$a_0=a_1=0$、$\tau_0=\tau_1=1$，MAR 假定 $\mu_0=\mu_1$ 会给出什么后验均值？把它与不施加 MAR、令 $a_0=5$ 的结果比较，并解释为什么 MAR 的「方差」不能靠增加样本量来检验。</p>
<details><summary>展开答案</summary>
<div><p>MAR 下 $\mu_0=\mu_1=\mu$，后验均值就是 $B\bar y_1+(1-B)a_1$（所有观测都用于一个均值），方差为 $1/(1/\tau_1+N_1/\sigma^2)$，$N\to\infty$ 时趋于 0。不施加 MAR 且 $a_0=5$ 时，后验均值 $=0.5\times5+0.5\times(B\bar y_1)=2.5+0.5B\bar y_1$，方差含 $0.25\tau_0=0.25$，不趋于 0。MAR 把 $\mu_0$ 的先验方差从 1 压到 0（点质量），这是一个无限强、无法由数据检验的假定；数据只能检验可识别部分，不能检验「$\mu_0=\mu_1$」这个等式本身。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.3　外推不变性</div>
<p>两个模型对 $p(\boldsymbol y_{\mathrm{obs}},\boldsymbol r\mid\boldsymbol\theta_O)$ 与 $p(\boldsymbol\theta_O)$ 的设定完全相同，但对 $p(\boldsymbol y_{\mathrm{mis}}\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r,\boldsymbol\theta_E)$ 的设定不同。下列量哪些会不同：(a) 观测数据似然；(b) 贝叶斯因子；(c) 基于复制完整数据的后验预测 $p$ 值；(d) 基于复制观测数据的后验预测 $p$ 值？</p>
<details><summary>展开答案</summary>
<div><p>(a) 相同；(b) 相同；(c) 可能不同；(d) 相同。复制完整数据要从 $p(\boldsymbol y^{\mathrm{rep}}\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r)$ 抽样，依赖外推分布；复制观测数据只保留 $r^{\mathrm{rep}}=1$，不依赖外推分布。这就是「对外推分布的不变性」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.4　三个条件缺一不可</div>
<p>贝叶斯可忽略性要求 MAR、参数互异、先验独立。分别构造一个反例说明：满足 MAR 但参数不互异时，后验不能分解，且外推分布可能不可识别。</p>
<details><summary>展开答案</summary>
<p>取 5.5.3 节的双变量模式混合模型并施加 ACMV。观测层面 MAR 成立（$p(y_2\mid y_1,R=0)=p(y_2\mid y_1,R=1)$），但全数据反应模型参数 $\mu^{(0)},\mu^{(1)}$ 同时决定 $E[Y_1]$ 与 $P(R=1\mid Y_1)$，$\boldsymbol\gamma$ 与 $\boldsymbol\psi$ 不互异。此时后验不能写成 $p(\boldsymbol\gamma\mid\boldsymbol y_{\mathrm{obs}})p(\boldsymbol\psi\mid\boldsymbol y_{\mathrm{obs}},\boldsymbol r)$，且 $\boldsymbol\theta_E$ 被写成 $\boldsymbol\theta_O$ 的函数，外推分布由假定而非数据识别。这就是「不可忽略 MAR」。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.5　敏感性参数的定义检验</div>
<p>某模型有参数 $(\alpha,\beta,\delta)$，观测似然为 $\ell(\alpha,\beta)$，与 $\delta$ 无关；全数据分布的边际均值依赖于 $\delta$。令 $\xi_S=\delta$、$\xi_M=(\alpha,\beta)$。验证 $\xi_S$ 是否满足敏感性参数的三个条件。若令 $\xi_S=\delta^2$ 呢？若令 $\xi_S=(\delta,\alpha)$ 呢？</p>
<details><summary>展开答案</summary>
<div><p>$\xi_S=\delta$ 满足：非常数函数 of $\theta_E$；似然对它平坦；固定 $\delta$ 后似然是 $(\alpha,\beta)$ 的非常数函数。$\xi_S=\delta^2$ 也满足（只要 $\delta$ 的符号不影响外推），但它把 $\delta$ 与 $-\delta$ 合并，信息更粗。$\xi_S=(\delta,\alpha)$ 不满足条件 2：似然依赖 $\alpha$，不是常数。定义的关键是「似然在该方向上完全平坦」，不是「参数出现在缺失模型里」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.6　ACMV 与 MAR</div>
<p>在双变量混合模型中，ACMV 令 $p(y_2\mid y_1,R=0)=p(y_2\mid y_1,R=1)$。写出对应的三个参数等式，并说明为什么这等价于 MAR 却又被称为「不可忽略 MAR」。</p>
<details><summary>展开答案</summary>
<div><p>$\beta_0^{(0)}=\beta_0^{(1)}$、$\beta_1^{(0)}=\beta_1^{(1)}$、$\tau^{(0)}=\tau^{(1)}$。等价于 MAR：给定 $Y_1$，缺失与 $Y_2$ 无关。称「不可忽略 MAR」是因为在全数据反应模型的参数化下，$E[Y_1]=\mu^{(1)}\phi+\mu^{(0)}(1-\phi)$ 与 $P(R=1\mid Y_1)$ 都依赖 $\mu^{(0)},\mu^{(1)},\phi$，缺失机制参数与反应模型参数不互异，条件 2 失效。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.7　三种识别性限制</div>
<p>对三时点单调缺失，写出 ACMV、NCMV、NFMV 各自把 $p(y_2\mid y_1,S=1)$ 限制成什么，并说明哪个限制留下的未识别参数最多。</p>
<details><summary>展开答案</summary>
<div><p>ACMV：$p(y_2\mid y_1,S=1)=p(y_2\mid y_1,S\ge2)$；NCMV：$=p(y_2\mid y_1,S=2)$；NFMV 不直接限制 $p(y_2\mid y_1,S=1)$，它限制 $p(y_3\mid y_2,y_1,S=1)=p(y_3\mid y_2,y_1,S\ge2)$，留下 $p(y_2\mid y_1,S=1)$ 与 $p(y_3\mid y_2,y_1,S=2)$ 未识别。NFMV 留下的未识别参数最多（每增加一个模式多一个未识别分布），但它的假定最弱、最可解释（机制不依赖未来）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.8　数据增强为什么恢复共轭</div>
<p>在多元正态模型中，为什么 $\Sigma$ 在观测数据后验下的全条件分布不是逆 Wishart，而在数据增强下又变回逆 Wishart？用「全数据充分统计量」解释。</p>
<details><summary>展开答案</summary>
<div><p>逆 Wishart 共轭性依赖全数据平方和 $\sum_i(\boldsymbol y_i-\boldsymbol\mu)(\boldsymbol y_i-\boldsymbol\mu)^\top$。有缺失时，观测数据后验要对 $\boldsymbol y_{\mathrm{mis}}$ 积分，平方和中含未知的 $\boldsymbol y_{\mathrm{mis}}$，积分后不再是 $\Sigma^{-1}$ 的线性函数，共轭性破坏。数据增强把 $\boldsymbol y_{\mathrm{mis}}$ 抽出来，条件在完整数据上，平方和可计算，逆 Wishart 共轭性恢复。代价是参数与缺失值交替抽样，样本相关。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.9　MI 与完全贝叶斯</div>
<p>某分析用 $m=5$ 次填补、Rubin 规则得到 $\hat\theta=1.20$、组内方差 $W=0.04$、组间方差 $B=0.01$。计算总方差与 95% 区间。若 $m\to\infty$ 且填补模型与推断模型相容，区间会怎样变化？若两模型不相容呢？</p>
<details><summary>展开答案</summary>
<div><p>$T=W+(1+1/m)B=0.04+1.2\times0.01=0.052$，se $=0.228$，区间约 $(0.753,1.647)$（用正态近似）。$m\to\infty$ 时 $T\to W+B=0.05$，区间略窄。若不相容，Rubin 规则的「组间方差」不再代表填补分布的正确后验方差，$T$ 可能低估，区间过窄、覆盖率不足；此时需要改用相容的填补模型，或用模拟校准。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.10　边界与反例</div>
<p>有人说：「只要样本量足够大，贝叶斯方法与频率学派方法会给出相同结论，所以先验不重要。」用本章第 95 页的方差公式与 5.5 节的例子反驳这句话，并指出在什么条件下这句话才对。</p>
<details><summary>展开答案</summary>
<div><p>这句话只在**所有参数都由数据识别**时成立（后验渐近正态、先验被淹没）。有缺失数据时，$\theta_E$ 不由数据识别，后验方差含 $\theta^2\tau_0$ 这一项，不随 $N$ 消失；敏感性参数方向上似然完全平坦，后验等于先验，样本量再大也不会「洗掉」先验。反例：5.2.2 节 $\theta=0.8$ 时 sd 下界 $0.8\sqrt{\tau_0}$；5.5 节 $\Delta$ 的先验直接决定边际均值。条件：可忽略性成立且模型正确时，可识别参数的推断确实渐近由数据主导，但外推部分仍由假定主导。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 后验分布 | posterior distribution | 先验与似然的乘积归一化，见 (5.1) |
| 先验分布 | prior distribution | 编码参数的外部信息 |
| 条件共轭先验 | conditionally conjugate prior | 全条件分布与先验同族 |
| 弥散先验 | diffuse prior | 让数据主导的先验，常为非正常 |
| 非正常先验 | improper prior | 不可积；须验证后验正常 |
| 可信区间 | credible interval | 后验分位数区间 |
| 外推分解 | extrapolation factorization | $p(y,r)=p(y_{\mathrm{obs}},r)p(y_{\mathrm{mis}}\mid y_{\mathrm{obs}},r)$，见 (5.2) |
| 外推分布 | extrapolation distribution | $p(y_{\mathrm{mis}}\mid y_{\mathrm{obs}},r)$，数据不识别 |
| 观测数据模型 | observed-data model | $p(y_{\mathrm{obs}},r\mid\theta_O)$ |
| 对外推分布的不变性 | invariance to extrapolation | 模型选择准则应只依赖观测数据模型 |
| 贝叶斯可忽略性 | Bayesian ignorability | MAR + 参数互异 + 先验独立 |
| 参数互异 | distinct parameters | $\gamma$ 与 $\psi$ 的参数空间不相交 |
| 先验独立 | a priori independence | $p(\gamma,\psi)=p(\gamma)p(\psi)$ |
| 辅助协变量 | auxiliary covariates | 不进入推断模型但可预测缺失/反应的变量 |
| 辅助变量 MAR | A-MAR | 给定辅助协变量时 MAR |
| 相容 | congenial | 填补模型与推断模型可由同一联合分布导出 |
| 不相容 | uncongenial | (5.4) 不成立；Rubin 规则失去依据 |
| 贝叶斯适当填补 | Bayesianly proper imputation | 从后验预测分布抽出的填补 |
| 敏感性参数 | sensitivity parameter | 观测似然对其平坦的不可识别参数 |
| 识别性限制 | identifying restriction | 把未识别参数写成观测参数的函数 |
| 可用数据案例缺失值限制 | ACMV | Available Case Missing Value restriction |
| 邻近情形缺失值限制 | NCMV | Neighboring Case Missing Value restriction |
| 非未来依赖缺失值限制 | NFMV | Non-Future Dependent Missing Value restriction |
| 不可忽略 MAR | non-ignorable MAR | 观测层面 MAR 但参数不互异 |
| 数据增强 | data augmentation | 每轮抽缺失值再抽参数的 MCMC |
| 吉布斯抽样 | Gibbs sampling | 轮流从全条件分布抽样 |
| 梅特罗波利斯–黑斯廷斯 | Metropolis–Hastings | 从候选分布抽样并按接受概率接受 |
| 收缩先验 | shrinkage prior | 把估计拉向中心，常用于高维滋扰参数 |
| 狄利克雷过程 | Dirichlet process | 非参数先验，用于分布的不确定性 |
| 部分可忽略性 | partial ignorability | 给定退出时间后，间断缺失可忽略 |

---

## 易错点

1. **把 MAR 当成「没有假定」**。MAR 等价于 $\mu_0=\mu_1$ 的退化先验，是极强假定。说「我们做了 MAR 分析」应同时说明这是一个假定，不是数据的事实。
2. **以为样本量大就能解决不可识别性**。后验 sd 的下界 $\theta\sqrt{\tau_0}$ 与 $N$ 无关；敏感性参数方向上似然完全平坦，样本量再大也不会把先验「洗掉」。
3. **把敏感性参数的「不可识别」与「出现在缺失模型中」混为一谈**。$\psi_2$ 出现在选择模型中，但通常可识别；敏感性参数的定义是「观测似然对它平坦」，不是「它描述缺失」。
4. **忘记参数互异与先验独立**。只检查 MAR 就宣称可忽略，可能落入「不可忽略 MAR」：ACMV 下观测层面 MAR，但全数据参数与机制参数共享。
5. **把 ACMV 当成唯一的识别性限制**。ACMV 等价于 MAR，是最强、最方便的假定；NCMV 借用最近邻，NFMV 只限制未来依赖，假定更弱但留下更多未识别参数。
6. **用复制完整数据的后验预测图做模型核查**。这种图依赖外推分布，不同 NMAR 模型会给出不同图，差异不反映拟合优劣。应用复制观测数据。
7. **把「相容」理解为「两个模型形式相同」**。相容是指两个模型可由同一联合分布导出；形式相同不一定相容，形式不同也可能相容。
8. **在 MI 中忽略不相容**。填补模型含辅助协变量、推断模型不含时，Rubin 规则的方差校正可能失效；这不是「多填几次」能解决的。
9. **把数据增强的链当成独立样本**。相邻迭代相关，有效样本量小于迭代次数；必须检查自相关、收敛与烧入期。
10. **把非正常先验直接丢进 Gibbs**。非正常先验可能导致非正常后验，抽样算法不会报错，但结果没有意义；必须验证后验正常或用正常的弥散先验。
11. **在混合模型中按每个模式单独拟合而不设约束**。模式多时参数爆炸，且未识别参数无法由数据估计；必须用识别性限制或建模假定。
12. **把「建模假定识别」当成「没有假定」**。协方差齐性、均值线性趋势都是退化先验；线性趋势尤其把退出后的斜率固定为退出前的斜率。
13. **以为 Delta 调整只改变试验组**。Delta 加在谁身上、占多大比例，决定了 ATE 移动多少；本例中试验组约 29.3% 的个体被填补，所以 ATE 移动约为 $0.293\Delta$。
14. **把敏感性分析的区间当成置信区间**。它混合了抽样不确定性与先验/假定不确定性；区间的宽度主要反映假定，不是数据的精度。

---

## 原书问题记录

1. **译本元信息页码错误**：译本写「原书第 116–141 页」，这是 PDF 物理页；按全章核对的偏移 25，印刷页应为 91–116。本讲引用一律用印刷页。
2. **5.4.1 条件 2 的笔误**（印刷页 97）：英文原文写「$\gamma$ parameterizes the full data response model, $p(\boldsymbol y\mid\boldsymbol x;\boldsymbol\psi)$」，其中 $\boldsymbol\psi$ 应为 $\boldsymbol\gamma$。同句后半段才正确地说 $\boldsymbol\psi$ 参数化缺失机制。译本照译，未改正。
3. **Wu and Carroll 的年份不一致**：5.5.4 节正文引用「Wu and Carroll, 1989」，参考文献列表为 Wu and Carroll (1988)，并注明 1989、1991 年有更正。按参考文献应为 1988。
4. **Daniels and Kass (1999) 页码疑似缺位**：参考文献写「94, 254–1263」，JASA 该文页码应为 1254–1263（首位数 1 丢失）。属排版问题。
5. **Ruppert et al. (2003) 出版社拼写**：参考文献写「Cambridge Univeristy Press」，应为 University。
6. **5.5.4 节「按此设定，没有敏感性参数」与下一句的张力**：作者说变系数模型「按此设定没有敏感性参数」，紧接着又说「存在一个被隐式设为零的敏感性参数 $\Delta$」。这不是矛盾，而是术语的两种用法：前者指模型显式参数中没有 $\xi_S$，后者指可以把 $\Delta$ 放开。但初学者容易误读，需结合上下文。
7. **原书图 5.1 的直方图没有给出样本量与拟合参数**：原书只展示左尾缺失的形状，未说明数据来源与 $\mu,\sigma$ 的估计值，因此无法复算。本讲未复制该图；本讲的图 5.1 是按第 95 页公式的教学绘制，与直方图无关。
8. **5.2.2 节公式编号缺失**：后验均值与方差公式在原文中未编号（夹在 (5.1) 与 (5.2) 之间）。本讲不另编编号，统一以「第 95 页公式」指代，避免与原书 (5.2) 的外推分解混淆。
9. **外推分解出现两次**：5.3 节编号 (5.2)，5.5 节再次写出并编号 (5.5)，内容相同。本讲沿用原书编号，两处均按原书标注。
10. **5.6.2 节公式的译本缺失**：原书 (5.9)、(5.13) 是跨多行的复杂积分，译本抽取时公式丢失。本讲按 PDF 印刷页 108 回查后补全 (5.9) 与 (5.13)，标号沿用原书；若与原书排版有细微差异，以原书为准。

---

## 复习清单

- [ ] 我能写出 (5.1) 并解释为什么 MCMC 只需分子。
- [ ] 我能区别条件共轭先验与边际共轭，并说出正态—逆 Gamma 例子。
- [ ] 我能默写单变量缺失模型的 $\mu=\mu_0\theta+\mu_1(1-\theta)$。
- [ ] 我能推导第 95 页的后验均值与方差公式，并说明 $B$ 的含义。
- [ ] 我能解释为什么后验 sd 的下界是 $\theta\sqrt{\tau_0}$。
- [ ] 我能说明 MAR 是退化先验，并给出「不可忽略 MAR」的例子。
- [ ] 我能写出外推分解并区分观测数据模型与外推分布。
- [ ] 我能判断一个模型选择准则是否满足对外推分布的不变性。
- [ ] 我能说出贝叶斯可忽略性的三个条件，并各举一个反例。
- [ ] 我能解释为什么可忽略性下外推分布可识别。
- [ ] 我能说明 MI 与完全贝叶斯的关系，以及什么叫贝叶斯适当填补。
- [ ] 我能定义 A-MAR，并写出含辅助协变量时需要联合建模的三个部分。
- [ ] 我能解释相容与不相容，以及不相容对 Rubin 规则的影响。
- [ ] 我能复述敏感性参数的三个条件。
- [ ] 我能写出双变量混合模型的 $\theta_O$ 与 $\theta_E$。
- [ ] 我能写出 ACMV、NCMV、NFMV 在三时点数据下的限制。
- [ ] 我能解释 ACMV 为什么等价于 MAR 却称为「不可忽略 MAR」。
- [ ] 我能说出三种由建模假定识别的方法，以及各自的隐含先验。
- [ ] 我能写出 Gibbs 的迭代步骤与 M–H 的接受概率。
- [ ] 我能解释数据增强为什么恢复条件共轭性。
- [ ] 我能说明数据增强、EM、MI 的异同。
- [ ] 我能说出非参数贝叶斯在混合模型与选择模型中各自的难点。
- [ ] 我能用 $\Delta$ 敏感性分析解释案例中 ATE 的移动幅度。
- [ ] 我能指出本章至少三个开放问题。

> **下一讲**：[第 6 章　纵向数据与事件发生时间数据的联合建模](06-joint-models-longitudinal-survival.html) —— 当纵向反应与生存时间互为因果时，分开建模会双重利用同一份信息；本讲把共享随机效应写进一个联合似然。
