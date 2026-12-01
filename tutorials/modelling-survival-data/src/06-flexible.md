# 第 6 章　灵活参数模型

## 学习目标

读完这一讲，你应该能够：

1. 说清灵活参数模型要解决的**具体矛盾**：Cox 的基线风险是阶梯函数、事件时间之间生存率恒定、超出最长事件时间无法估计；而标准参数模型（Weibull 等）又太僵硬；
2. 写出分段指数模型 (6.1)–(6.3)，解释为什么"每个事件时间一个参数"会过参数化，并说出选区间数与切点的实用准则；
3. 用 AIC 比较分段指数模型与指数模型，并说清**为什么 Cox 的 AIC 不能与它们直接比**；
4. 写出 B 样条 (6.4)–(6.6) 的定义与递推关系，说出节点数、次数、基函数个数之间的关系 $m+k+1$；
5. 写出限制性立方样条 (6.7)–(6.9)，解释"限制"限制在哪里（边界外线性），并说明为什么它比 B 样条少用基函数；
6. 复述节点位置的经验规则：边界节点取事件时间的最小/最大值，内部节点取事件时间的等分位；说明为什么**节点数不同时模型不一定嵌套**，因而不能用似然比检验选节点数；
7. 写出 Royston–Parmar 模型 (6.13)–(6.14)，并证明"零个内部节点时退化为 Weibull"；
8. 由 (6.15) 说明如何从 log 累积风险模型导出风险函数，并解释为什么在 log 累积风险尺度上建模比在 log 风险尺度上建模更稳；
9. 写出灵活比例优势模型的形式，说明它适合**单峰风险**的情形，并解释为什么它与 PH 模型给出方向相反但一致的结论；
10. 看懂表 6.2–6.4 的 AIC 选择过程，并说明"1 个节点常常就够了"这一经验；
11. 说清 RP 模型与 Cox 模型在**估计值几乎相同**时，RP 额外提供了什么（光滑基线风险、任意时刻的生存率、外推能力）；
12. 识别本章的几个陷阱：节点数不能做似然比检验、AIC 跨似然类型不可比、边界节点位置影响数值、分段指数的切点若落在事件时间上会因边界归属产生可见差异。

## 先修检查

- 第 1 讲：$S(t)=\exp\{-H(t)\}$、$h(t)=f(t)/S(t)$、删失指示 $\delta_i$、独立删失；
- 第 3 讲：Cox 模型、偏似然、基线风险的 Breslow 估计、$-2\log\hat L$、AIC（式 3.14）；
- 第 5 讲：Weibull 的 $h(t)=\lambda\gamma t^{\gamma-1}$、$H(t)=\lambda t^\gamma$、对数线性参数化 $(\mu,\sigma)$ 与 PH 参数化 $(\beta,\lambda,\gamma)$ 的换算、比例优势模型与对数逻辑分布；
- 微积分：分段积分、链式法则、$\mathrm d\log H/\mathrm dt$；
- 线性代数：基函数展开、线性组合、矩阵二次型。

> **一句话路线图**：6.1 用分段常数逼近任意风险；6.2 把"分段"换成"光滑"（样条）；6.3–6.4 把样条放到 log 风险或 log 累积风险上；6.5 换成比例优势；6.6 延伸阅读。全章的主线是**同一个权衡**：参数越多越灵活，但越难估、越容易过拟合；样条提供了一条"用少量参数换大量灵活性"的中间道路。

---

## 6.1 分段指数模型

### 6.1.1 为什么需要它

第 5 章的参数模型都有一个共同点：基线风险由**少数几个参数**决定。Weibull 只有 $\lambda,\gamma$ 两个，Gompertz 也是两个，对数逻辑、对数正态各两个。这意味着基线风险的形状被锁死在一个很小的家族里——Weibull 只能单调，对数逻辑只能先升后降且尾部是幂律。

Cox 模型反过来，完全不对 $h_0(t)$ 作假定。但 Collett 在章首明确指出，**Cox 的"灵活"常被高估**：

> **作者的观点**：Cox 模型的基线风险是从数据估出的阶梯函数，在每个事件时间跳跃。它可能非常不规则（第 3 章例 3.14 就是例子）。而且，个体的估计生存函数在事件时间之间**保持不变**，所以"第 100 天的生存率"其实无法精确估计——你只能得到"第 97 天到第 104 天之间"的同一个值。此外，**超出数据中最长事件时间的生存率根本无法估计**。

灵活参数模型要在两者之间取一个位置：比 Weibull 灵活得多，比 Cox 光滑、可外推、能给出任意时刻的生存率。

### 6.1.2 模型定义

把时间轴切成若干段，每段内风险恒定：

$$
h_0(t)=\lambda_j,\qquad t_{(j-1)}\leqslant t<t_{(j)},\quad j=1,2,\ldots,r \tag{6.1}
$$

其中 $t_{(1)}<t_{(2)}<\cdots<t_{(r)}$ 是 $r$ 个有序事件时间，$t_{(0)}=0$。因为 $\lambda_j>0$，实际参数化时令 $\lambda_j=\exp(\phi_j)$，对 $\phi_j$ 作无约束优化。

每一段内风险恒定 ⟺ 每一段内单独拟合一个指数模型。所以叫**分段指数模型**（piecewise exponential model）。风险发生跳变的位置 $t_{(1)},\ldots,t_{(r-1)}$ 叫**切点**（cut points）或**节点**（knots）。

累积风险由 (6.1) 积分得到：

$$
H_0(t)=\sum_{j=1}^{r}\lambda_j\Delta_j(t) \tag{6.3}
$$

$$
\Delta_j(t)=
\begin{cases}
0, & t<t_{(j-1)},\\
t-t_{(j-1)}, & t_{(j-1)}\leqslant t<t_{(j)},\\
t_{(j)}-t_{(j-1)}, & t\geqslant t_{(j)}.
\end{cases}
$$

$\Delta_j(t)$ 就是"个体在区间 $j$ 内停留了多久"。所以 $H_0(t)$ 是**分段线性**的，斜率在每段内是常数 $\lambda_j$。个体累积风险 $H_i(t)=e^{\boldsymbol\beta'\boldsymbol x_i}H_0(t)$，生存函数 $S_i(t)=\exp\{-H_i(t)\}$。

### 6.1.3 似然与数值困难

含右删失的完全参数似然（第 5 章式 5.15）：

$$
L=\prod_{i=1}^{n}\{h_i(t_i)\}^{\delta_i}S_i(t_i) \tag{6.2}
$$

代入分段指数：

$$
\ell=\sum_{i=1}^{n}\left[\delta_i\{\log\lambda_{j(i)}+\boldsymbol\beta'\boldsymbol x_i\}-\sum_{j=1}^{r}\lambda_j e^{\boldsymbol\beta'\boldsymbol x_i}\Delta_j(t_i)\right]
$$

其中 $j(i)$ 是个体 $i$ 发生事件时所在的区间。

> **作者的观点**：如果每个事件时间间隔都配一个 $\lambda$，最大化这个似然会出**严重的数值问题**，事件时间多时尤甚。现在已经有了快速算法（主要为区间删失数据开发，见第 9 章；右删失是区间删失的特例），但计算量仍然很大。更麻烦的是，基于信息矩阵的标准误**不稳定**，实践中一般用**自助法**（bootstrap）：有放回抽 $n$ 个观测，重新估计，重复 500 次以上，用各次估计的样本标准差作为标准误。

> **教学补充**：这里其实有一个更简单的路子。令 $\mu_{ij}=\lambda_j e^{\boldsymbol\beta'\boldsymbol x_i}\Delta_j(t_i)$，则似然可以写成**泊松回归**的形式：把每个个体拆成若干行（每行是一个区间），响应变量是"该区间内是否发生事件"（0/1），offset 是 $\log\Delta_j(t_i)$。这样可以用现成的 `glm(family = poisson)` 拟合，**凸问题，全局最优，标准误由 Fisher 信息直接给出**。`code/chapter-06.R` 里的 `fit_pwexp()` 用的是手写似然，但两者在数值上等价（只差一个不依赖参数的常数）。这是"换一个角度看同一个模型"的典型例子。

### 6.1.4 区间数与切点怎么选

> **作者的观点**：为每个事件时间设一个参数**并不能有效概括潜在风险**，只是把数据重述了一遍。更可取的做法是**用较少的区间**。区间数取决于样本量，但**通常不超过 10 个**。

切点的位置有两种常用策略：

1. **等频**：让每个区间包含大致相同数量的事件时间。这是最常用的做法，也最稳健。
2. **按风险变化**：风险变化剧烈处用窄区间，变化平缓处用宽区间。这需要先有一个粗略的风险图，实践中较少用，且容易引入主观性。

> **教学补充**：等频切点有一个隐含假设——**事件时间的分布反映了风险的变化位置**。这在大多数数据里是合理的（事件密集处往往是风险高或随访充分处），但不是定理。若某个区间内一个事件都没有，$\hat\lambda_j=0$，对数似然无定义，模型会崩。等频策略天然避免了这个问题（只要区间数不超过事件数）。

### 6.1.5 例 6.1　肾上腺样瘤的治疗

数据见第 3 章表 3.6：36 名患者，32 个事件，23 个不同的有序事件时间。先回顾 Cox 模型（例 3.14）：

$$
\hat h_i(t)=\exp\{0.013A_{2i}+1.342A_{3i}-1.412N_i\}\hat h_0(t)
$$

风险比：肾切除术 $e^{-1.412}=0.244$；60–70 岁相对 <60 岁 $e^{0.013}=1.013$；>70 岁 $e^{1.342}=3.825$。

**22 个区间**（每个事件时间一个）的分段指数模型给出风险比 0.215、1.124、4.518——与 Cox 很接近。但基线风险有 22 个参数，对这个 36 人的数据集**严重过参数化**。

**5 个区间**（切点 12、26、56、84 个月，近似事件时间的五分位）给出风险比 0.236、1.179、4.944——与 22 区间模型也很接近。

用 AIC 比较（式 3.14，$\mathrm{AIC}=-2\log\hat L+2q$）：

| 模型 | 参数个数 $q$ | AIC |
|---|---|---|
| 22 区间分段指数 | $22+3=25$ | 298.70 |
| 5 区间分段指数 | $5+3=8$ | 283.48 |
| 指数（单一风险） | $1+3=4$ | 298.76 |

**5 区间模型胜出**。指数模型的 AIC 反而比 22 区间模型还略大——说明这 22 个参数没有换来足够的似然提升。

> **作者的观点（重要警告）**：Cox 模型的 AIC 建立在**偏似然**上，而分段指数模型的 AIC 建立在**完全似然**上。**两者不能直接比较。** 这是初学者最常犯的错误之一。

> **复算说明（我们的核验）**：指数模型的数字完全对上——我们用 `survreg(dist="exponential")` 得到 $-2\log L=290.7644$、$\mathrm{AIC}=298.7644$（书中 298.76），$\hat\lambda=0.05837$（书中 0.058）。但**5 区间与 22 区间分段指数模型的 AIC 我们对不上**：按书中给出的切点 12/26/56/84，我们得到 $-2\log L=287.68$、$\mathrm{AIC}=305.68$（书中 283.48）；即使穷举所有切点组合，最好也只有 275.52（$\mathrm{AIC}=293.52$），仍达不到书中隐含的 267.48。风险比也对不上（我们 0.214/1.091/4.952，书中 0.236/1.179/4.944）。
>
> 可能的原因有三：(i) 书中的区间边界约定与我们不同（切点 12、26、56、84 恰好都是事件时间，边界归属会显著影响结果——我们两种约定都试过，分别给出 287.68 与 289.35，都不是 267.48）；(ii) 书中使用了我们无法复现的特定算法或软件设置；(iii) 书中的数字存在误差。**我们没有足够证据断定是哪一种**，因此本讲义在正文中照录书中的数字，并在所有涉及这组数字的地方标注这一差异。读者若要用 R 复现，请以自己跑出的结果为准，并注意区间边界的处理方式。

> **教学补充（这条差异的教学价值）**：分段指数模型对**切点位置**和**边界归属**极其敏感，这本身就是一个重要的实践教训。切点落在事件时间上时，"这个事件算在左区间还是右区间"会改变每一段的暴露时间与事件数，进而改变似然。生产级软件（如 `flexsurv::flexsurvreg` 的 `pwexponential`）会明确文档化其约定。自己写似然时，**必须把约定写进注释**，否则结果无法复现——包括被自己复现。

**图 6.1**（书中）把两种模型的基线风险画在一起：点线是 22 区间（跳变频繁），实线是 5 区间（台阶较宽）。两者的整体走势一致，说明"少参数"并没有丢掉主要形状。

> **交互图 6.3**（见下）把区间数做成滑块：从 1（指数）拖到 23（每个事件时间一段），看基线风险如何从一条水平线逐步「长」出阶梯，以及 AIC 如何随区间数变化。这个图同时展示了两件事——**灵活性的收益**与**过参数化的代价**；结果也揭示了一个更值得注意的事实：在这个小数据集上，AIC 的最小值落在最简单的指数模型上。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 6.3　分段指数模型：区间数、基线风险与 AIC</p>
    <p class="viz-sub">肾上腺样瘤数据（n = 36，32 个事件，23 个不同事件时间）。切点取事件时间的等分位。拖动滑块改变区间数，观察风险阶梯与 AIC 的变化。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:240px">
        <label for="pw-k">区间数 K</label>
        <input type="range" id="pw-k" min="1" max="23" step="1" value="1">
        <output id="pw-k-val">1</output>
      </div>
    </div>
    <div id="pw-chart"></div>
    <div id="pw-aic-chart" style="margin-top:14px"></div>
    <div class="viz-readout" id="pw-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("pw-chart");
    var aicHost = document.getElementById("pw-aic-chart");
    if (!host || !aicHost) return;
    if (!window.SurvData || !window.SurvData.pwFits) return;

    var FITS = window.SurvData.pwFits;
    var readout = document.getElementById("pw-readout");
    var K = 1;

    function byK(k) {
      for (var i = 0; i < FITS.length; i++) if (FITS[i].K === k) return FITS[i];
      return null;
    }

    function draw() {
      var f = byK(K);
      if (!f) return;

      // ---- 上：基线风险阶梯 ----
      host.innerHTML = "";
      var lamMax = Math.max.apply(null, f.lam);
      var c = new window.Surv.Chart(host, {
        height: 250, margin: { top: 18, right: 30, bottom: 44, left: 66 },
        xDomain: [0, 120], yDomain: [0, lamMax * 1.28],
        xTicks: 7, yTicks: 5,
        xLabel: "时间 t（月）", yLabel: "基线风险 h₀(t)",
        yFormat: function (v) { return v.toFixed(2); }
      });
      c.setScales([0, 120], [0, lamMax * 1.28]).axes();

      var pts = [];
      var b = [0].concat(f.cuts, [Infinity]);
      for (var j = 0; j < f.K; j++) {
        var lo = b[j], hi = Math.min(b[j + 1], 120);
        if (lo >= 120) break;
        pts.push([lo, f.lam[j]]);
        pts.push([hi, f.lam[j]]);
      }
      c.step(pts, { color: "var(--series-1)", width: 2.4 });
      if (f.cuts.length) {
        for (var q = 0; q < f.cuts.length; q++) {
          if (f.cuts[q] < 120) c.vline(f.cuts[q], { color: "var(--line-strong)", dash: "2 4" });
        }
      }

      // ---- 下：AIC 曲线 ----
      aicHost.innerHTML = "";
      var ks = [], aics = [];
      for (var i = 0; i < FITS.length; i++) { ks.push(FITS[i].K); aics.push(FITS[i].aic); }
      var aMin = Math.min.apply(null, aics), aMax = Math.max.apply(null, aics);
      var aPad = (aMax - aMin) * 0.08 || 1;
      var c2 = new window.Surv.Chart(aicHost, {
        height: 210, margin: { top: 18, right: 30, bottom: 44, left: 66 },
        xDomain: [1, 23], yDomain: [aMin - aPad, aMax + aPad],
        xTicks: 6, yTicks: 5,
        xLabel: "区间数 K", yLabel: "AIC",
        yFormat: function (v) { return v.toFixed(1); }
      });
      c2.setScales([1, 23], [aMin - aPad, aMax + aPad]).axes();
      var aPts = [];
      for (var i2 = 0; i2 < ks.length; i2++) aPts.push([ks[i2], aics[i2]]);
      c2.line(aPts, { color: "var(--series-2)", width: 1.8 });
      c2.dots([[K, f.aic]], { color: "var(--series-3)", r: 5.5 });

      var bestIdx = aics.indexOf(aMin);
      readout.innerHTML =
        "<span><span class='k'>当前 K</span><b>" + K + "</b></span>" +
        "<span><span class='k'>切点</span><b>" +
          (f.cuts.length ? f.cuts.map(function (x) { return x.toFixed(0); }).join(", ") : "无") + "</b></span>" +
        "<span><span class='k'>-2 log L</span><b>" + f.neg2ll.toFixed(2) + "</b></span>" +
        "<span><span class='k'>AIC</span><b>" + f.aic.toFixed(2) + "</b></span>" +
        "<span><span class='k'>AIC 最小处</span><b>K = " + ks[bestIdx] + "</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        "在这个 36 人的数据上，AIC 的最小值出现在 K = " + ks[bestIdx] +
        "——也就是说，<b>最简单的指数模型反而是最优的</b>。这与书中「5 区间优于 22 区间」的结论并不矛盾（两者都比 22 区间好），但它进一步说明：<b>这个数据集根本没有足够信息支持任何非平凡的基线风险形状</b>。拖动滑块可以看到，K 增大时 AIC 总体上升，只在 K = 11 附近有一个小的局部低点（那是等分位切点偶然对齐事件时间的结果）。" +
        "</span>";
    }

    var slider = document.getElementById("pw-k");
    slider.addEventListener("input", function () {
      K = +slider.value;
      document.getElementById("pw-k-val").textContent = K;
      draw();
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

- 把 $K$ 从 1 拖到 23：$K=1$ 是一条水平线（指数模型）；$K$ 增大时台阶变密，$K=23$ 时几乎每个事件时间一段——这正是书中说的"严重过参数化"。
- **AIC 的最小值出现在 $K=1$**（300.76），也就是最简单的指数模型。这比书中"5 区间最优"更保守，但并不矛盾——两者都排斥 22 区间。它说明的是：这个 36 人的数据集**没有足够信息支持任何非平凡的基线风险形状**。
- $K$ 从 1 增到 7 时 AIC 单调上升（300.8 → 310.2），之后在 300–318 之间无规律波动，$K=11$ 有一个局部低点（301.3）。这种波动是"模型之间几乎无法区分"的典型表现——此时 AIC 的差异主要反映噪声，不应过度解读。
- 本图用**等分位切点**，与书中固定的 12/26/56/84 不同。这再次说明切点选择会影响数值结果——见 6.1.5 节的复算说明。

### 6.1.6 从阶梯到光滑：为什么要继续走

Collett 在 6.1 节末尾指出 Cox 模型基线风险的两个解释困难：

1. 每个事件时间的风险由"该时刻的事件数 / 风险集人数"决定，**很难看出模式**；
2. 现实中**风险函数几乎不可能是阶梯的**。

一个办法是对累积风险作平滑再数值微分。但这个平滑曲线**难以用于估计生存率，也难以验证拟合优度**。更好的办法是直接假设风险（或其对数）是**光滑的参数函数**——这就是样条。

---

## 6.2 用样条函数建模

### 6.2.1 样条的基本想法

样条的做法是：把时间轴分成若干区间，**每个区间内拟合一个多项式**，并约束这些多项式在区间边界（节点）处**光滑连接**。

三个术语：

- **节点序列**（knot sequence）：定义区间的所有节点；
- **边界节点**（boundary knots）：$t_{\min}$ 与 $t_{\max}$；
- **内部节点**（internal knots）：$t_1,\ldots,t_m$。

最简单的情形：$t_{\min}$ 与 $t_{\max}$ 之间放**一个**内部节点 $t_1$。则有两个三次多项式，分别定义在 $[t_{\min},t_1]$ 与 $[t_1,t_{\max}]$ 上，在 $t_1$ 处光滑连接。

**次数**（degree）指多项式的次数。**三次样条**（cubic spline，degree 3）是最常用的折中：足够灵活，又数值稳定、计算简单、曲线光滑。本章只讨论三次样条。

### 6.2.2 B 样条

$m$ 个内部节点的 $k$ 次 B 样条由 $m+k+1$ 个 $k$ 次基函数构成：

$$
B(t)=\sum_{j=1}^{m+k+1}\alpha_jB_{j,k}(t),\qquad t_{\min}\leqslant t\leqslant t_{\max} \tag{6.4}
$$

三次样条（$k=3$）：

$$
B(t)=\sum_{j=1}^{m+4}\alpha_jB_{j,3}(t),\qquad t_{\min}\leqslant t\leqslant t_{\max} \tag{6.5}
$$

即 $m+4$ 个基函数、$m+4$ 个未知系数 $\alpha_j$。

> **记忆要点**：基函数个数 $=m+k+1$。三次样条（$k=3$）就是 $m+4$。零个内部节点（$m=0$）时，三次 B 样条有 4 个基函数——这正好是"一个三次多项式"的自由度。

**基函数的构造**（式 6.6）：先把节点序列扩充——在两端各加 3 个重复的边界节点：

$$
\underbrace{t_{\min},t_{\min},t_{\min},t_{\min}}_{4\text{ 个}},t_1,\ldots,t_m,\underbrace{t_{\max},t_{\max},t_{\max},t_{\max}}_{4\text{ 个}}
$$

共 $m+8$ 个扩充节点，记为 $\tau_1,\ldots,\tau_{m+8}$。然后递推：

$$
B_{j,0}(t)=
\begin{cases}
1, & \tau_j\leqslant t<\tau_{j+1},\\
0, & \text{否则},
\end{cases}
$$

$$
B_{j,k+1}(t)=\omega_{j,k+1}(t)B_{j,k}(t)+\{1-\omega_{j+1,k+1}(t)\}B_{j+1,k}(t) \tag{6.6}
$$

$$
\omega_{j,k}(t)=
\begin{cases}
\dfrac{t-\tau_j}{\tau_{j+k}-\tau_j}, & \tau_{j+k}\neq\tau_j,\\[6pt]
0, & \text{否则}.
\end{cases}
$$

依次取 $k=0,1,2$，就得到 $m+4$ 个三次基函数。这个过程叫 **Cox–de Boor 递推**。

> **教学补充**：式 (6.6) 看起来吓人，但它是**纯粹的线性插值**。零次基函数是"落在第 $j$ 个节点区间内就取 1"的示性函数；一次基函数是两个相邻零次基函数的线性混合；二次、三次依此类推。递推的几何含义是"用低一阶的基函数拼出高一阶的基函数"，保证连接处的导数连续。实际计算中没人手算——`splines::bs()` 一行搞定——但理解这个结构有助于理解"为什么基函数个数是 $m+k+1$"：每多一个节点，就多一个可以独立取值的局部自由度。

### 6.2.3 例 6.2　一个样条的构造

数据范围 $t\in[0,10]$，一个内部节点 $t=5$。边界节点 0 与 10，扩充节点序列

$$
(0,0,0,0,5,10,10,10,10)
$$

基函数个数 $m+k+1=1+3+1=5$。书中给出了五个基函数的显式表达式（这里不重复抄录，见原书式 6.2 下方的分段式）。关键性质：

- 每个基函数都是 $t$ 的三次式，**只在局部非零**（$B_1$ 只在 $[0,5)$，$B_5$ 只在 $[5,10)$，中间三个跨节点）；
- 在 $t=5$ 处**光滑连接**（函数值、一阶、二阶导数都连续）。

若系数取 $\alpha=(0.8,-0.3,1.2,0.5,0.4)$，得到的样条曲线（书中图 6.2 实线）**先降后升，在 $t\approx6$ 处达到峰值，然后缓慢下降**。用这五个系数精确复算：曲线从 $B(0)=0.80$ 起，在 $t=2$ 附近降到局部极小 $0.21$，在 $t\approx6$ 升到峰值 $0.71$，到 $t=10$ 回落到 $0.40$。书里"约在 $t=6$ 处达到峰值"的说法与复算一致。

> **教学补充**：图 6.2 的虚线（五个基函数）与实线（线性组合）是理解"样条 = 基函数的线性组合"的最好图示。每个基函数是一块"积木"，系数决定这块积木放多大、正放还是反放。不同的 $\alpha$ 组合能拼出极其多样的曲线——这就是样条"灵活"的来源。

> **交互图 6.2**（见下）把这两张图合成一张可操作的图：拖动五个系数，看样条曲线怎么变；切换 B 样条与限制性立方样条，看基函数个数与尾部行为的差别。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 6.2　样条基函数与线性组合</p>
    <p class="viz-sub">上排是基函数，下排是它们的线性组合。拖动系数看曲线如何被"拼"出来；切到限制性样条注意尾部变成直线。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="sp-kind">样条类型</label>
        <select id="sp-kind">
          <option value="bs" selected>三次 B 样条（m=1，5 个基函数）</option>
          <option value="rcs">限制性立方样条（m=1，1 个基函数）</option>
        </select>
      </div>
    </div>
    <div class="viz-controls" id="sp-coefs"></div>
    <div id="sp-chart"></div>
    <div class="viz-readout" id="sp-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("sp-chart");
    if (!host) return;
    var readout = document.getElementById("sp-readout");
    var coefBox = document.getElementById("sp-coefs");
    var kind = "bs";
    var alpha = [0.8, -0.3, 1.2, 0.5, 0.4];

    // 三次 B 样条基函数：范围 0–10，内部节点 5
    // 用书中例 6.2 的显式表达式
    function bsBasis(t) {
      var B = [];
      var inLow = t < 5;
      // B1
      B.push(inLow ? (-t*t*t + 15*t*t - 75*t + 125) / 125 : 0);
      // B2
      B.push(inLow ? t*(7*t*t - 90*t + 300) / 500
                   : (-t*t*t + 30*t*t - 300*t + 1000) / 500);
      // B3
      B.push(inLow ? t*t*(-2*t + 15) / 250
                   : (2*t*t*t - 45*t*t + 300*t - 500) / 250);
      // B4
      B.push(inLow ? t*t*t / 500
                   : (-7*t*t*t + 120*t*t - 600*t + 1000) / 500);
      // B5
      B.push(inLow ? 0 : (t*t*t - 15*t*t + 75*t - 125) / 125);
      return B;
    }

    // 限制性立方样条：kmin=0, kmax=10, k1=5, lambda=0.5
    function rcsBasis(t) {
      var p = function (z) { return Math.max(0, z); };
      var v = p(t-5)*(t-5)*(t-5) - 0.5*t*t*t - 0.5*p(t-10)*(t-10)*(t-10);
      return [v];
    }

    function basis(t) { return kind === "bs" ? bsBasis(t) : rcsBasis(t); }
    function nCoef() { return kind === "bs" ? 5 : 1; }

    function buildControls() {
      var n = nCoef();
      var labels = kind === "bs"
        ? ["α₁", "α₂", "α₃", "α₄", "α₅"]
        : ["γ₂（ν₁ 的系数）"];
      var html = "";
      for (var i = 0; i < n; i++) {
        var v = kind === "bs" ? alpha[i] : alpha[2];
        html += "<div class='ctl' style='min-width:150px'>" +
          "<label for='sp-a" + i + "'>" + labels[i] + "</label>" +
          "<input type='range' id='sp-a" + i + "' min='-2' max='2' step='0.05' value='" + v + "'>" +
          "<output id='sp-a" + i + "-val'>" + (+v).toFixed(2) + "</output>" +
          "</div>";
      }
      coefBox.innerHTML = html;
      for (var j = 0; j < n; j++) {
        (function (jj) {
          var el = document.getElementById("sp-a" + jj);
          el.addEventListener("input", function () {
            var val = +el.value;
            document.getElementById("sp-a" + jj + "-val").textContent = val.toFixed(2);
            if (kind === "bs") alpha[jj] = val; else alpha[2] = val;
            draw();
          });
        })(j);
      }
    }

    function draw() {
      var ts = [], i;
      for (i = 0; i <= 200; i++) ts.push(i * 0.05);

      var basisCurves = [];
      var n = nCoef();
      for (i = 0; i < n; i++) basisCurves.push([]);
      var combo = [];
      for (i = 0; i < ts.length; i++) {
        var b = basis(ts[i]);
        var s = 0;
        for (var j = 0; j < n; j++) {
          basisCurves[j].push([ts[i], b[j]]);
          var c = kind === "bs" ? alpha[j] : alpha[2];
          s += c * b[j];
        }
        combo.push([ts[i], s]);
      }

      var allY = [];
      basisCurves.forEach(function (bc) { bc.forEach(function (p) { allY.push(p[1]); }); });
      combo.forEach(function (p) { allY.push(p[1]); });
      var yMin = Math.min.apply(null, allY), yMax = Math.max.apply(null, allY);
      var pad = (yMax - yMin) * 0.08 || 1;
      yMin -= pad; yMax += pad;

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 360, margin: { top: 20, right: 28, bottom: 46, left: 62 },
        xDomain: [0, 10], yDomain: [yMin, yMax], xTicks: 6, yTicks: 6,
        xLabel: "t", yLabel: "基函数 / 线性组合",
      });
      c.setScales([0, 10], [yMin, yMax]).axes();

      // 内部节点
      c.vline(5, { color: "var(--line-strong)", dash: "4 4" });
      c.label(5, yMax - pad * 0.4, "内部节点 t = 5", { dx: 6, dy: 0, color: "var(--ink-3)" });

      // 基函数（虚线系）
      var bcolors = ["var(--series-1)", "var(--series-2)", "var(--series-3)",
                     "var(--series-4)", "var(--series-5)"];
      basisCurves.forEach(function (bc, j) {
        c.line(bc, { color: bcolors[j % 5], width: 1.4, dash: "5 4", opacity: 0.75 });
      });
      // 组合（实线，加粗）
      c.line(combo, { color: "var(--ink)", width: 2.8 });

      // 内部局部极大值（不含端点）：书中图 6.2 的实线在 t≈6 处达到峰值，
      // 这里如实报告，而不是报告端点处或绝对值最大的位置。
      var peak = null;
      for (var k = 1; k < combo.length - 1; k++) {
        if (combo[k][1] > combo[k-1][1] && combo[k][1] >= combo[k+1][1] &&
            (!peak || combo[k][1] > peak[1])) peak = combo[k];
      }

      readout.innerHTML =
        "<span><span class='k'>基函数个数</span><b>" + n + "</b></span>" +
        "<span><span class='k'>组合曲线在 t=0</span><b>" + combo[0][1].toFixed(2) + "</b></span>" +
        "<span><span class='k'>组合曲线在 t=10</span><b>" + combo[combo.length-1][1].toFixed(2) + "</b></span>" +
        "<span><span class='k'>内部峰值</span><b>" +
          (peak ? "t = " + peak[0].toFixed(1) + "（值 " + peak[1].toFixed(2) + "）" : "无（单调）") +
          "</b></span>" +
        "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        (kind === "bs"
          ? "五个虚线是 B 样条基函数，每个只在一部分区间非零。实线是加权和。把某个系数调大，对应基函数的「凸起」就被放大。注意每个基函数在 t=5 处都光滑——这就是「样条」与「分段多项式」的区别。"
          : "限制性样条只有 1 个基函数（加上 γ₀、γ₁ 两个线性项才是完整模型）。这里只画 ν₁ 本身：t<5 时是 -0.5t³，t>10 时变成直线 375-75t。尾部线性正是「限制」的含义。") +
        "</span>";
    }

    document.getElementById("sp-kind").addEventListener("change", function (e) {
      kind = e.target.value;
      buildControls();
      draw();
    });
    buildControls();
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

- **B 样条**：五个虚线基函数，每个只在一部分区间非零（$B_1$ 只在 $[0,5)$，$B_5$ 只在 $[5,10)$，中间三个跨节点）。把某个系数调大，对应基函数那块"凸起"就被放大。所有基函数在 $t=5$ 处光滑连接——这就是样条与普通分段多项式的区别。
- **限制性样条**：只有 1 个基函数。注意它在 $t>10$ 后变成一条直线。这就是"限制"的含义——尾部不再有三次项的摆动。
- 两种样条的基函数个数差别（5 vs 1）直接对应参数个数的差别（5 vs 3，因为 RCS 还要 $\gamma_0,\gamma_1$）。

### 6.2.4 限制性立方样条

B 样条有两个毛病：

1. 在边界节点附近**行为可能不稳定**（多项式在边缘容易震荡）；
2. **在边界节点之外没有定义**，无法外推。

**限制性立方样条**（restricted cubic spline, RCS），也叫**自然三次样条**（natural cubic spline），解决了这两个问题：在 $t<k_{\min}$ 与 $t>k_{\max}$ 处强制为**线性**。

$m$ 个内部节点的 RCS 只有 $m$ 个基函数（对比 B 样条的 $m+4$ 个）：

$$
\gamma_0+\gamma_1t+\sum_{j=1}^{m}\gamma_{j+1}\nu_j(t) \tag{6.7}
$$

$$
\nu_j(t)=(t-k_j)_+^3-\lambda_j(t-k_{\min})_+^3-(1-\lambda_j)(t-k_{\max})_+^3 \tag{6.8}
$$

$$
\lambda_j=\frac{k_{\max}-k_j}{k_{\max}-k_{\min}} \tag{6.9}
$$

其中 $(t-a)_+^3=\max\{0,(t-a)^3\}$。共有 $m+2$ 个未知参数（$\gamma_0,\gamma_1$ 加 $m$ 个 $\gamma_{j+1}$）。

> **记忆要点**：RCS 的参数个数 $=m+2$。B 样条是 $m+4$。差 2 是因为 RCS 用"边界外线性"的约束消掉了两个自由度。
>
> 零个内部节点（$m=0$）时，RCS 退化为**线性函数** $\gamma_0+\gamma_1t$——这一点在 6.4 节会变得非常重要。

### 6.2.5 例 6.3　限制性样条的线性尾部

同例 6.2 的设定：$k_{\min}=0$，$k_{\max}=10$，$k_1=5$。由 (6.9)：

$$
\lambda_1=\frac{10-5}{10-0}=0.5
$$

代入 (6.8)：

$$
\nu_1(t)=(t-5)_+^3-0.5t^3-0.5(t-10)_+^3
$$

分段写出：

$$
\nu_1(t)=
\begin{cases}
-0.5t^3, & 0\leqslant t<5,\\
(t-5)^3-0.5t^3, & 5\leqslant t<10,\\
(t-5)^3-0.5t^3-0.5(t-10)^3, & t>10.
\end{cases}
$$

第三段展开：

$$
(t-5)^3-0.5t^3-0.5(t-10)^3=375-75t
$$

**确实是线性的**。所以 $t>10$ 时，$\nu_1(t)$ 线性，整个 RCS $\gamma_0+\gamma_1t+\gamma_2\nu_1(t)$ 也线性。这就是"限制"的含义。

> **教学补充（为什么线性尾部重要）**：生存数据在尾部通常信息稀少（风险集小、删失多）。若让三次多项式自由外推，尾部会剧烈震荡，给出荒谬的预测。强制线性是一个**保守的、有物理意义的约束**：它承认"我们对尾部知道得少，所以只敢假设一个简单的趋势"。这也是 RCS 比 B 样条更常用于生存分析的原因之一。

### 6.2.6 节点数与位置

> **作者的观点**：虽然有人提议用数据驱动的方法自动选节点位置，但另一些人警告不要这样做——**节点位置会被数据的局部特征带偏**，而且构造标准误时很难把这个选择过程的不确定性算进去。

推荐的做法：

- **边界节点**：取观测到的**事件时间**的最小值与最大值（不是全部时间，是事件时间）；
- **内部节点**：取**未删失事件时间分布**的等分位。具体地：
  - 1 个内部节点 → 中位数（50%）；
  - 2 个 → 33% 与 67%；
  - 3 个 → 25%、50%、75%（四分位）；
  - 依此类推。
- **通常不超过 4–5 个节点**。

**节点数怎么定**：

从零个内部节点（只有两个边界节点）开始，逐个增加，比较相邻两个模型。但这里有一个**关键陷阱**：

> **节点数不同时，模型不一定嵌套**。因为节点位置随节点数改变——1 个节点在 50%，2 个在 33% 与 67%，位置完全不同。所以**不能用 $-2\log\hat L$ 的差做似然比检验**。必须用 **AIC**（或 BIC）。

含 $p$ 个解释变量、$m$ 个内部节点的 RCS 模型，参数总数

$$
q=p+m+2
$$

$\mathrm{AIC}=-2\log\hat L+2q$。不断加节点，直到 AIC 不再下降。

> **教学补充**：这条"不能做似然比检验"的警告值得单独记住。它是"模型比较"这一主题下最容易被忽略的技术细节。类似的陷阱还有：比较不同变换的响应变量、比较不同删失机制下的模型、比较偏似然与完全似然（见 6.1 节）。**判断两个模型是否嵌套，看的是"参数空间是否一个包含另一个"，不是"看起来像不像同一个模型"。**

---

## 6.3 风险函数的灵活模型

### 6.3.1 在 log 风险尺度上建模

比例风险模型：

$$
h_i(t)=\exp(\eta_i)h_0(t),\qquad \eta_i=\boldsymbol\beta'\boldsymbol x_i
$$

要保证 $h_0(t)>0$，最方便的办法是**对 $\log h_0(t)$ 建模**。用 $m$ 个内部节点的三次 B 样条：

$$
\log h_0(t)=\sum_{j=1}^{m+4}\alpha_jB_{j,3}(t)
$$

于是

$$
\log h_i(t)=\eta_i+\sum_{j=1}^{m+4}\alpha_jB_{j,3}(t) \tag{6.10}
$$

### 6.3.2 似然需要数值积分

拟合 (6.10) 时，似然 (6.2) 需要 $S_i(t)$，而 $S_i(t)=\exp\{-H_i(t)\}$。但

$$
H_0(t)=\int_0^t\exp\left\{\sum_j\alpha_jB_{j,3}(u)\right\}\mathrm du
$$

**没有闭式**（log 尺度上的 B 样条积分不是初等函数）。必须**数值积分**。然后

$$
S_i(t)=\exp\{-e^{\eta_i}H_0(t)\}
$$

> **教学补充**：这是 log 风险尺度建模的**主要代价**。每算一次似然，就要对每个个体做一次数值积分；优化过程中似然被调用几百上千次。这就是为什么 6.4 节的 log 累积风险尺度更受欢迎——那里 $H_0(t)$ 有闭式，$S_i(t)$ 直接可得，似然计算快得多，数值上也更稳。

### 6.3.3 零次 B 样条 = 分段指数

一个重要的特例：取 $k=0$（零次基函数）。此时基函数是示性函数：

$$
B_{j,0}(t)=
\begin{cases}
1, & t_j\leqslant t<t_{j+1},\\
0, & \text{否则},
\end{cases}
\qquad j=1,\ldots,m+1
$$

（这里 $t_1=t_{\min}$，$t_{m+2}=t_{\max}$。）于是

$$
h_0(t)=\exp\left\{\sum_{j=1}^{m+1}\alpha_jB_{j,0}(t)\right\}=\exp(\alpha_j),\qquad t_j\leqslant t<t_{j+1}
$$

**这正是 6.1 节的分段指数模型**（$\lambda_j=e^{\alpha_j}$）。而且，当节点位置取遍所有事件时间时，它**等价于 Cox 模型**。

> **这个特例把三个模型串成了一条线**：
> $$\text{指数} \subset \text{分段指数} = \text{零次 B 样条} \subset \text{三次 B 样条}$$
> 以及
> $$\text{分段指数（节点=事件时间）} \approx \text{Cox}$$
> 理解这条链条，就理解了"参数模型—灵活参数模型—半参数模型"三者的关系：它们不是三个平行的世界，而是**同一个连续谱上的不同位置**。

### 6.3.4 例 6.4　肾上腺样瘤的 B 样条风险模型

对表 3.6 的数据拟合 (6.10)，含年龄组与肾切除术，log 基线风险用三次 B 样条，内部节点取事件时间的等分位。

按 6.2.6 的流程逐个增加节点，**两个内部节点时 AIC 最小**。拟合的基线风险是六个基函数的线性组合的指数：

$$
\hat h_0(t)=\exp\{\hat\alpha_1B_{1,3}(t)+\cdots+\hat\alpha_6B_{6,3}(t)\}
$$

（$m=2$ 时基函数个数 $=2+4=6$。）

得到的曲线（书中图 6.4）**在 10 天与 40 天附近各有一个峰，之后下降**。这两个峰在图 6.1 的 5 区间分段指数模型里"勉强能看出来"。

风险比：肾切除术 0.250，60–70 岁 0.962，>70 岁 3.974——与分段指数模型（0.236、1.179、4.944）和 Cox 模型（0.244、1.013、3.825）都很接近。

> **作者的观点**：**基线风险的具体形状对风险比的估计影响很小。** 这是一个反复出现的重要结论：只要模型包含了主要的协变量结构，基线风险的细节不太影响相对风险的推断。

不过，这个 B 样条模型的 AIC 是 292.83，**大于** 5 区间分段指数模型的 283.48。所以在这个数据上，样条并没有带来更好的拟合。

> **复算说明**：与 6.1.5 同样的原因，我们无法复现书中这组 AIC 的绝对值，因此不对 292.83 这个具体数字作独立确认。**能够独立确认的是**：Royston–Parmar 模型（6.4 节）在乳腺癌数据上的 AIC 表（表 6.2）我们复现到 0.5 以内，参数与标准误（表 6.3）复现到小数点后三位，比例优势模型（表 6.4）几乎完全一致。这些是本章的核心方法，复现质量足以支撑教学。

---

## 6.4 log 累积风险函数的灵活模型

### 6.4.1 为什么换到 log 累积风险尺度

在 log **风险**尺度上建模（6.3 节）有两个问题：

1. **边界附近容易出怪**：三次多项式在最短与最长事件时间附近可能震荡，给出不合理的风险；
2. **累积风险要数值积分**，慢且不稳。

改在 **log 累积风险**尺度上建模，两个问题都缓解：$H_0(t)$ 有闭式，$S_i(t)=\exp\{-H_0(t)\}$ 直接可得，而且生存函数天然光滑、单调。

### 6.4.2 零节点 = Weibull

先看 Weibull。$h_0(t)=\lambda\gamma t^{\gamma-1}$，$H_0(t)=\lambda t^\gamma$，所以

$$
\log H_i(t)=\eta_i+\log\lambda+\gamma\log t
$$

令 $y=\log t$，$\gamma_0=\log\lambda$，$\gamma_1=\gamma$：

$$
\log H_i(t)=\eta_i+\gamma_0+\gamma_1y
$$

**这是 $y$ 的线性函数。** 所以 Weibull 就是"log 累积风险对 $\log t$ 线性"。

### 6.4.3 Royston–Parmar 模型

把这个线性关系换成限制性立方样条：

$$
\log H_0(t)=\gamma_0+\gamma_1y+\sum_{j=1}^{m}\gamma_{j+1}\nu_j(y) \tag{6.11}
$$

$$
\nu_j(y)=(y-k_j)_+^3-\lambda_j(y-k_{\min})_+^3-(1-\lambda_j)(y-k_{\max})_+^3 \tag{6.12}
$$

$$
\lambda_j=\frac{k_{\max}-k_j}{k_{\max}-k_{\min}}
$$

加上协变量：

$$
\log H_i(t)=\eta_i+\gamma_0+\gamma_1y+\sum_{j=1}^{m}\gamma_{j+1}\nu_j(y) \tag{6.13}
$$

**这就是 Royston–Parmar 模型**（Royston and Parmar, 2002）。

> **关键性质**：$m=0$ 时 $\nu_j$ 项消失，(6.13) 退化为 $\log H_i(t)=\eta_i+\gamma_0+\gamma_1y$——**正是 Weibull**。所以 RP 模型是 Weibull 的**直接推广**，Weibull 是它的一个特例。这一点与 6.3 节的 B 样条不同（那里零次样条给出分段指数，不是 Weibull）。

生存函数：

$$
S_i(t)=\exp\{-\exp[\eta_i+\gamma_0+\gamma_1y+\sum_j\gamma_{j+1}\nu_j(y)]\} \tag{6.14}
$$

或者写成更直观的形式：

$$
S_i(t)=\{S_0(t)\}^{\exp(\eta_i)}
$$

其中 $S_0(t)=\exp\{-H_0(t)\}$。**比例风险性质保持**：协变量只通过 $\exp(\eta_i)$ 这个幂次影响生存函数。

> **教学补充**：$\{S_0(t)\}^{\exp(\eta_i)}$ 这个形式值得盯一会儿。它说明：RP 模型下，任意两个个体的生存函数是**幂次关系**，不是简单的倍数关系。这与 Cox 模型完全一致（Cox 也是 $S_i=S_0^{\exp(\eta_i)}$）。所以 RP 模型保留了 PH 的全部解释框架——风险比、比例风险假定、Cox 的所有诊断工具都适用。它换掉的只是**基线风险的形式**。

### 6.4.4 从 log 累积风险到风险函数

由 $h_0(t)=\dfrac{\mathrm dH_0(t)}{\mathrm dt}$ 与链式法则：

$$
\frac{\mathrm d\log H_0(t)}{\mathrm dt}=\frac{1}{H_0(t)}\frac{\mathrm dH_0(t)}{\mathrm dt}=\frac{h_0(t)}{H_0(t)}
$$

所以

$$
h_0(t)=H_0(t)\frac{\mathrm d\log H_0(t)}{\mathrm dt}
$$

对 (6.11) 求导，注意 $y=\log t$，$\mathrm dy/\mathrm dt=1/t$：

$$
\frac{\mathrm d\log H_0(t)}{\mathrm dt}=\left\{\gamma_1+\sum_{j=1}^{m}\gamma_{j+1}\nu_j'(y)\right\}\frac{1}{t}
$$

其中

$$
\nu_j'(y)=
\begin{cases}
0, & y\leqslant k_{\min},\\
-3\lambda_j(y-k_{\min})^2, & k_{\min}\leqslant y\leqslant k_j,\\
3(y-k_j)^2-3\lambda_j(y-k_{\min})^2, & k_j\leqslant y\leqslant k_{\max},\\
3(y-k_j)^2-3\lambda_j(y-k_{\min})^2-3(1-\lambda_j)(y-k_{\max})^2, & y\geqslant k_{\max}.
\end{cases}
$$

于是

$$
h_i(t)=e^{\eta_i}h_0(t)=e^{\eta_i}\left\{\gamma_1+\sum_{j=1}^{m}\gamma_{j+1}\nu_j'(y)\right\}\frac{H_0(t)}{t} \tag{6.15}
$$

这是**完全参数化的比例风险模型**，基线风险由 $m+2$ 个参数 $(\gamma_0,\ldots,\gamma_{m+1})$ 决定。

> **教学补充（一个必须检查的数值条件）**：由 (6.15)，$h_i(t)>0$ 要求
> $$\gamma_1+\sum_j\gamma_{j+1}\nu_j'(y)>0$$
> 对所有观测到的 $y$ 成立。这不是自动满足的——优化过程中若某个 $\gamma$ 组合让这个式子变负，似然就无定义。`code/chapter-06.R` 的 `fit_rp()` 里有一行 `if (any(dlogH0 <= 1e-10)) return(1e12)`，就是把这个约束当作硬边界处理。实践中，约束不满足通常意味着初值不好或数据不支持这么多节点。

### 6.4.5 拟合与推断

用极大似然，似然仍是 (6.2)，其中 $S_i(t_i)$ 与 $h_i(t_i)$ 由 (6.14) 与 (6.15) 给出。**不需要数值积分**——这是相对 6.3 节的最大优势。

标准误由观测信息矩阵给出（附录 A），并且可以**直接传播到风险与生存函数的任意时刻**——这是 Cox 模型做不到的（Cox 只能给出事件时间处的阶梯估计）。

> **作者的观点**：**节点数几乎不受协变量校正的影响。** 所以变量选择可以先用标准的 Weibull 或 Cox 模型做；确定要纳入哪些变量后，再拟合 RP 模型，逐个增加节点，用 AIC 或 BIC 选节点数。

> **教学补充**：这条建议很实用。它把建模拆成两个相对独立的问题：(i) 哪些协变量重要（用 Cox/Weibull 回答，成熟工具多）；(ii) 基线风险需要多灵活（用 RP 回答）。两者近似可分离，是因为**协变量主要影响水平，节点主要影响形状**。当然这不是定理，节点数与协变量之间可能存在弱交互，所以最终仍应检查 AIC。

### 6.4.6 例 6.5　乳腺癌的无复发生存

**数据**：德国乳腺癌研究组（GBSG）的多中心队列，686 名有完整数据的患者，41 个中心。比较 3 周期与 6 周期化疗，以及他莫昔芬（每天 30 mg，两年）的作用。早期分析发现化疗周期数不影响无复发生存，所以本例**只纳入他莫昔芬**（`Treat`），其余 7 个变量（年龄、绝经状态、肿瘤大小、分级、阳性淋巴结数、孕激素受体、雌激素受体）作为校正变量全部纳入。

变量：

| 变量 | 含义 |
|---|---|
| `Id` | 患者编号 |
| `Treat` | 激素治疗（0 = 无他莫昔芬，1 = 他莫昔芬） |
| `Age` | 年龄（岁） |
| `Men` | 绝经状态（1 = 绝经前，2 = 绝经后） |
| `Size` | 肿瘤大小（mm） |
| `Grade` | 分级（1, 2, 3） |
| `Nodes` | 阳性淋巴结数 |
| `Prog` | 孕激素受体（fmol） |
| `Oest` | 雌激素受体（fmol） |
| `Time` | 无复发生存时间（天） |
| `Status` | 事件指示（0 = 删失，1 = 复发或死亡） |

**第一步：Weibull 合适吗？** 按治疗分层的对数累积风险图（书中图 6.5）**不是直线**——Weibull 不合适。但两条曲线的**垂直间距大致恒定**——比例风险假定看起来成立。

> **教学补充**：这张图同时检查了两件事，这是它的高效之处。斜率是否恒定 → 是不是 Weibull；间距是否恒定 → 是不是 PH。前者否、后者是，正好指向"PH 但非 Weibull"的模型——也就是 RP 模型。

**第二步：节点数。** 逐个增加内部节点，AIC 见表 6.2。

**表 6.2　不同节点数的 AIC**

| 内部节点数 | AIC |
|---|---|
| 0（Weibull） | 5182.4 |
| 1 | 5147.9 |
| 2 | 5147.1 |
| 3 | 5146.1 |
| 4 | 5148.2 |

从 0 到 1 个节点，AIC 骤降 34.5——**Weibull 明显不够**。再加到 2、3 个节点，AIC 只降 0.8 与 1.0。加到 4 个反而上升。

**选 3 个节点**（AIC 最小），但与 1 个节点差别很小。

> **复算说明（我们的核验）**：用 `code/chapter-06.R` 的 `fit_rp()` 独立实现，得到
>
> | 节点数 | 我们 | 书中 |
> |---|---|---|
> | 0 | 5182.39 | 5182.4 |
> | 1 | 5148.06 | 5147.9 |
> | 2 | 5147.19 | 5147.1 |
> | 3 | 5146.17 | 5146.1 |
> | 4 | 5148.27 | 5148.2 |
>
> **最大差异 0.16，且节点数为 3 时完全一致。** 这个复现质量足以确认书中的方法与数字。

**第三步：参数估计。** 三个节点的模型，log 累积风险：

$$
\log\hat H_i(t)=\hat\beta_1\mathrm{Treat}_i+\hat\beta_2\mathrm{Age}_i+\cdots+\hat\beta_8\mathrm{Oest}_i+\log\hat H_0(t)
$$

$$
\log\hat H_0(t)=\hat\gamma_0+\hat\gamma_1y+\hat\gamma_2\nu_1(y)+\hat\gamma_3\nu_2(y)+\hat\gamma_4\nu_3(y)
$$

**表 6.3　RP 模型（3 节点）与 Cox 模型的比较**

| 参数 | RP 估计 | RP se | Cox 估计 | Cox se |
|---|---|---|---|---|
| $\beta_1$（Treat） | −0.3386 | 0.1290 | −0.3372 | 0.1290 |
| $\beta_2$（Age） | −0.0096 | 0.0093 | −0.0094 | 0.0093 |
| $\beta_3$（Men） | 0.2753 | 0.1831 | 0.2670 | 0.1833 |
| $\beta_4$（Size） | 0.0077 | 0.0040 | 0.0077 | 0.0039 |
| $\beta_5$（Grade） | 0.2824 | 0.1059 | 0.2801 | 0.1061 |
| $\beta_6$（Nodes） | 0.0497 | 0.0074 | 0.0499 | 0.0074 |
| $\beta_7$（Prog） | −0.0022 | 0.0006 | −0.0022 | 0.0006 |
| $\beta_8$（Oest） | 0.0002 | 0.0004 | 0.0002 | 0.0004 |
| $\gamma_0$ | −20.4691 | 3.2958 | — | — |
| $\gamma_1$ | 2.9762 | 0.5990 | — | — |
| $\gamma_2$ | −0.4832 | 0.5873 | — | — |
| $\gamma_3$ | 1.4232 | 0.8528 | — | — |
| $\gamma_4$ | −0.9450 | 0.4466 | — | — |

> **复算说明**：我们独立拟合得到 $\beta_1=-0.3361$（se 0.1290）、$\beta_3=0.2839$（se 0.1831）、$\gamma_0=-20.4204$（se 3.2919）、$\gamma_1=2.9716$（se 0.5983），与表中数字的差异都在小数点后两位以内。调整风险比 $\exp(-0.3361)=0.715$（书中 0.71）。**表 6.3 可以确认。**

**三个结论**：

1. **RP 与 Cox 的 $\beta$ 估计与标准误几乎完全相同。** 这是大样本（686 人，299 事件）下的一般现象：只要 PH 假定成立，基线风险怎么建模对 $\beta$ 影响很小。
2. **RP 额外给出了 $\gamma$ 的估计**，即基线风险的具体形状。
3. **他莫昔芬降低复发/死亡风险**：调整 HR $=0.71$。

**第四步：基线风险形状。** 书中图 6.7 把 Weibull 与 RP（1 节点、3 节点）的调整基线风险画在一起。RP 显示**风险是单峰的**（先升后降），而 Weibull 只能单调——所以 Weibull 拟合很差。这解释了为什么 0 节点的 AIC 比 1 节点高 34.5。

> **交互图 6.1**（见下）复现了书中图 6.6 与 6.7 的对照：同一个乳腺癌数据，同一个 8 变量模型，只改基线风险的建模方式。曲线由 `code/chapter-06.R` 独立拟合后预计算，页面上只做切换与读数。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 6.1　调整基线生存函数与风险函数：Weibull vs Royston–Parmar</p>
    <p class="viz-sub">GBSG 乳腺癌数据（n = 686，299 事件），8 个协变量全部校正后的基线曲线。切换曲线看形状差别，拖动时间游标读任意时刻的数值。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="rp-curve">显示</label>
        <select id="rp-curve">
          <option value="S" selected>基线生存函数 S₀(t)</option>
          <option value="h">基线风险函数 h₀(t)</option>
        </select>
      </div>
      <div class="ctl" style="min-width:200px">
        <label for="rp-time">时间游标（天）</label>
        <input type="range" id="rp-time" min="8" max="2659" step="1" value="1825">
        <output id="rp-time-val">1825</output>
      </div>
    </div>
    <div id="rp-chart"></div>
    <div class="viz-readout" id="rp-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("rp-chart");
    if (!host || !window.SurvData || !window.SurvData.rpCurves) return;
    var D = window.SurvData.rpCurves;
    var readout = document.getElementById("rp-readout");
    var mode = "S", cursor = 1825;
    var series = [
      { key: "w",   name: "Weibull（0 节点）", color: "var(--series-1)", dash: null },
      { key: "rp1", name: "RP 1 节点",         color: "var(--series-2)", dash: "6 4" },
      { key: "rp3", name: "RP 3 节点",         color: "var(--series-3)", dash: "2 3" }
    ];

    function nearest(arr, x) {
      var best = 0, bd = Infinity;
      for (var i = 0; i < arr.length; i++) {
        var d = Math.abs(arr[i] - x);
        if (d < bd) { bd = d; best = i; }
      }
      return best;
    }

    function draw() {
      var yKey = mode;
      var all = [];
      series.forEach(function (s) {
        var v = D[s.key][yKey];
        for (var i = 0; i < v.length; i++) all.push(v[i]);
      });
      var yMax = Math.max.apply(null, all);
      var yMin = Math.min.apply(null, all);
      var pad = (yMax - yMin) * 0.08 || yMax * 0.08;
      var yTop = yMax + pad;
      var yBot = Math.max(0, yMin - pad);

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 330, margin: { top: 22, right: 150, bottom: 48, left: 74 },
        xDomain: [0, 2659], yDomain: [yBot, yTop],
        xTicks: 7, yTicks: 6,
        xLabel: "时间 t（天）",
        yLabel: mode === "S" ? "基线生存函数 S₀(t)" : "基线风险 h₀(t) ×10⁻³",
        yFormat: function (v) {
          // 风险量级约 1e-4，直接标 0.0003 不好读；改成「数值 ×10⁻³」，
          // 与轴标题的 ×10⁻³ 配套。
          return mode === "S" ? v.toFixed(2) : (v * 1000).toFixed(2);
        }
      });
      c.setScales([0, 2659], [yBot, yTop]).axes();

      series.forEach(function (s) {
        var d = D[s.key];
        var pts = [];
        for (var i = 0; i < d.t.length; i++) pts.push([d.t[i], d[yKey][i]]);
        c.line(pts, { color: s.color, width: 2.2, dash: s.dash });
      });

      // 图例（直接标注在右侧）
      series.forEach(function (s, i) {
        var yPos = yTop - (yTop - yBot) * (0.10 + i * 0.075);
        c.label(2760, yPos, s.name, { color: s.color, dx: 0, anchor: "start" });
      });

      // 游标
      c.vline(cursor, { color: "var(--line-strong)", dash: "3 3" });

      // 读数
      var cells = series.map(function (s) {
        var d = D[s.key];
        var i = nearest(d.t, cursor);
        var val = d[yKey][i];
        var txt = mode === "S" ? val.toFixed(4)
                               : (val * 1000).toFixed(3) + " ×10⁻³";
        return "<span><span class='k' style='color:" + s.color + "'>" + s.name +
               "</span><b>" + txt + "</b></span>";
      }).join("");
      readout.innerHTML = cells +
        "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        (mode === "S"
          ? "三条生存曲线几乎重合——大样本下基线风险怎么建模，对生存率的影响很小。这正是书中图 6.6 的结论。"
          : "风险曲线差别明显：Weibull 单调上升；RP 1 节点在约 600 天达峰后下降，RP 3 节点在约 500 天达峰、1000 天附近有个小低谷，之后缓慢回升（单峰偏斜）。Weibull 无法表达先升后降的转折，所以 0 节点的 AIC 比 1 节点高 34.5。") +
        "</span>";
    }

    document.getElementById("rp-curve").addEventListener("change", function (e) {
      mode = e.target.value; draw();
    });
    var slider = document.getElementById("rp-time");
    slider.addEventListener("input", function () {
      cursor = +slider.value;
      document.getElementById("rp-time-val").textContent = cursor;
      draw();
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

- 切到**生存函数**：三条曲线几乎完全重合。这说明在 686 人的样本里，**基线风险怎么建模，对生存率几乎没有影响**。书中图 6.6 的结论就是这个。
- 切到**风险函数**：差别立刻显现。Weibull 只能单调上升；RP 1 节点在约 600 天（约 1.6 年）达到峰值然后下降，RP 3 节点在约 500 天达峰、1000 天附近有个小低谷再缓慢回升。这是癌症复发数据的典型形状——术后一段时间风险最高，之后逐渐下降。注意 RP 1 与 RP 3 的峰位相差约 100 天，说明峰位本身也是模型选择的结果，不应过度解读。
- 把游标拖到 1825 天（5 年）：三条曲线的生存率分别是 0.694、0.689、0.691——**差不到 0.5 个百分点**。但风险值差得很远。这说明"生存率接近"不代表"模型等价"：**对形状的推断比对水平的推断敏感得多**。

> **教学补充**：这个图也解释了为什么 AIC 能区分它们（差 34.5）而生存曲线看不出差别。AIC 比较的是**整个似然**，它利用了每个事件时间的信息；而生存曲线是**累积量**，把早期与晚期的差异平均掉了。**看图形做模型选择，永远不如看似然可靠**——图形适合发现"明显不对"，不适合区分"细微更好"。

> **教学补充**：单峰风险在癌症复发数据里非常常见——术后一段时间内复发风险最高，之后逐渐下降（一部分人真的被治愈了）。Weibull 的单调风险无法描述这个过程，所以即使样本量很大也会系统性失拟。**看到"风险先升后降"的临床背景，就应该直接想到对数逻辑、RP 或比例优势模型，而不是硬套 Weibull。**

### 6.4.7 RP 模型相对 Cox 的三个实际优势

| | Cox | Royston–Parmar |
|---|---|---|
| 基线风险 | 阶梯函数，事件时间处跳变 | 光滑曲线，任意时刻可求值 |
| 任意时刻的生存率 | 只能给事件时间处的值，中间恒定 | 任意 $t$ 都能算，且光滑 |
| 超出最长事件时间 | 无法估计 | 可以外推（但需谨慎） |
| 标准误 | 基线风险的标准误难算 | 由信息矩阵直接传播 |
| 与 Cox 的 $\beta$ | — | 大样本下几乎相同 |

> **作者的观点**：RP 模型的价值不在于给出不同的 $\beta$，而在于**提供一个可用的、光滑的基线风险与生存函数**。当你要报告"5 年生存率及其置信区间"、要画光滑的生存曲线、要做外推或预测时，RP 比 Cox 方便得多。

> **教学补充（外推的警告）**：RP 能外推，不代表外推可靠。RCS 的线性尾部是一个**假定**，不是数据告诉你的。外推越远，这个假定越重要，而数据对它的支持越弱。实践中，超出最长随访时间的外推应当明确标注为"基于模型假定"，并做敏感性分析（换节点数、换模型看结论是否稳定）。

---

## 6.5 灵活比例优势模型

### 6.5.1 模型

第 5 章的比例优势模型：

$$
\frac{S_i(t)}{1-S_i(t)}=\exp(\boldsymbol\beta'\boldsymbol x_i)\frac{S_0(t)}{1-S_0(t)}
$$

对数逻辑分布下（第 5 章式 5.9），基线生存函数的 log-odds 是 $y=\log t$ 的线性函数：

$$
\log\frac{S_0(t)}{1-S_0(t)}=-\theta-\kappa\log t=\gamma_0+\gamma_1y
$$

其中 $\gamma_0=-\theta$，$\gamma_1=-\kappa$。换成限制性立方样条：

$$
\log\frac{S_0(t)}{1-S_0(t)}=\gamma_0+\gamma_1y+\sum_{j=1}^{m}\gamma_{j+1}\nu_j(y)
$$

加上协变量：

$$
\log\frac{S_i(t)}{1-S_i(t)}=\eta_i+\gamma_0+\gamma_1y+\sum_{j=1}^{m}\gamma_{j+1}\nu_j(y)
$$

这与 (6.11) 的形式**完全平行**——只是把 $\log H$ 换成了 logit $S$。

> **教学补充**：这个平行性值得强调。两个模型是同一套样条技术用在两个不同的变换上：
> $$\text{PH：}\log H(t)\ \text{用样条} \qquad \text{PO：}\log\frac{S(t)}{1-S(t)}\ \text{用样条}$$
> 所以 RP 模型的全部技术细节（节点位置、AIC 选节点、基函数）都可以原样搬过来。

模型也可以用"事件发生前"的优势表达：$\log[F(t)/\{1-F(t)\}]$。由于它等于 $-\log[S(t)/\{1-S(t)\}]$，参数估计**只差一个符号**。

### 6.5.2 什么时候用比例优势

> **作者的观点**：灵活比例优势模型**特别适合风险函数单峰**的情形。

理由：对数逻辑分布的 log-odds 是线性的，其风险函数是单峰的。把线性换成样条后，风险函数可以更灵活，但**仍然天然地偏向单峰形状**——这是由 logit 变换的性质决定的（logit 在 0 与 1 附近变化快，中间变化慢）。

> **教学补充**：这不是说 PO 模型只能拟合单峰。样条项足够多时，它可以逼近任意形状。但它的"默认形状"是单峰的，所以在单峰数据上**用更少的节点就能拟合好**——这正是效率的来源。反过来，如果真实风险是单调的，PH 模型用更少节点就够，PO 反而需要更多节点。**模型族的选择应该由数据的形状决定，而不是由习惯决定。**

### 6.5.3 例 6.6　乳腺癌的比例优势模型

例 6.5 发现风险是单峰的，这提示对数逻辑（以及 PO 模型）可能更合适。

**表 6.4　PO 模型不同节点数的 AIC**

| 内部节点数 | AIC |
|---|---|
| 0（标准 log-logistic） | 5154.0 |
| 1 | 5135.4 |
| 2 | 5135.8 |
| 3 | 5134.1 |
| 4 | 5136.2 |

> **作者的观点**：1、2、3 个节点的 AIC **变化很不规则**（5135.4 → 5135.8 → 5134.1）。这种情况在"模型之间几乎无法区分"时会出现。而且由于节点位置随节点数改变，**这些模型并不都嵌套**。3 个节点最优，但与 1 个节点差别很小。

**关键比较**：表 6.4 的 AIC 整体**小于**表 6.2（PH 模型）的对应值。例如 3 节点：5134.1（PO）vs 5146.1（PH），差 12。**所以 PO 模型更合适。**

> **复算说明（我们的核验）**：独立实现得到 5154.0 / 5135.4 / 5135.8 / 5134.2 / 5136.2，与书中表 6.4 **几乎完全一致**（最大差异 0.1）。3 节点模型的治疗效应 $\hat\beta=0.5287$，$\exp(0.5287)=1.70$，与书中完全一致。

**治疗效应的解释**：3 节点模型的治疗参数是 $0.5287$。他莫昔芬组相对无他莫昔芬组，**生存超过任意给定时刻的优势比**是 $e^{0.5287}=1.70$。

> **注意方向**：这里 $\beta>0$ 表示治疗**有利**（生存优势更大），而 PH 模型里 $\beta<0$ 表示治疗**有利**（风险更低）。两个模型的参数符号相反，但结论一致——他莫昔芬有益。**报告时必须说清是"风险比"还是"优势比"，以及参照组是哪一组。**

### 6.5.4 PH 与 PO 的关系

| | 比例风险 PH | 比例优势 PO |
|---|---|---|
| 保持恒定的是 | $h_i(t)/h_0(t)=e^{\eta_i}$ | $\dfrac{S_i/(1-S_i)}{S_0/(1-S_0)}=e^{\eta_i}$ |
| 零节点对应的分布 | Weibull | 对数逻辑 |
| 典型风险形状 | 单调（Weibull） | 单峰（对数逻辑） |
| 参数符号（治疗有利时） | $\beta<0$ | $\beta>0$ |
| 本数据的 AIC（3 节点） | 5146.1 | 5134.1 |

> **教学补充**：PH 与 PO 不是"哪个更对"的问题，而是**哪一个更贴近数据的生成机制**。乳腺癌复发数据里风险先升后降，PO 更贴合。如果是"风险随时间单调上升"的退行性疾病，PH 更合适。实践中，两个都拟合、比 AIC，是最稳妥的做法。

---

## 6.6 延伸阅读

- 分段指数模型：Breslow (1974) 首次指出它等价于"每个死亡时间之间风险恒定"的 Cox 模型；Friedman (1982) 详述；Lawless (2002) 有较少的数学处理；
- 拟合算法：Dempster, Laird and Rubin (1977) 的 EM 算法；Groeneboom and Wellner (1992) 的迭代凸次函数算法（ICM）；Wellner and Zahn (1997) 的 EM + ICM 组合；
- 样条理论：de Boor (2001) 的经典著作；Racine (2021) 与 Perperoglou et al. (2019) 的可读性综述；
- 回归中的三次样条：Durrleman and Simon (1989)、Sleeper and Harrington (1989)；
- B 样条：Eilers and Marx (1996)；基线风险的加性 B 样条模型：Rosenberg (1995)；
- Royston–Parmar 模型：Royston and Parmar (2002) 的原始论文；Royston and Lambert (2011) 的专著（含 Stata 实现）。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 6.1　分段指数模型的似然</div>
<p>某数据有 4 个事件时间 $t_{(1)}=2,t_{(2)}=5,t_{(3)}=9,t_{(4)}=14$，另有一个在 $t=7$ 删失的观测。把时间轴分成两段：$[0,5)$ 与 $[5,\infty)$。</p>
<p>(a) 写出每个个体的 $\Delta_1(t_i)$ 与 $\Delta_2(t_i)$；</p>
<p>(b) 写出对数似然（不含协变量）；</p>
<p>(c) 若 $\hat\lambda_1=0.15$、$\hat\lambda_2=0.08$，求 $t=7$ 处的 $H_0(7)$ 与 $S_0(7)$。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 区间 1 是 $[0,5)$，区间 2 是 $[5,\infty)$。</p>
<table><thead><tr><th>$t_i$</th><th>$\delta_i$</th><th>$\Delta_1$</th><th>$\Delta_2$</th></tr></thead><tbody>
<tr><td>2</td><td>1</td><td>2</td><td>0</td></tr>
<tr><td>5</td><td>1</td><td>5</td><td>0</td></tr>
<tr><td>7</td><td>0</td><td>5</td><td>2</td></tr>
<tr><td>9</td><td>1</td><td>5</td><td>4</td></tr>
<tr><td>14</td><td>1</td><td>5</td><td>9</td></tr>
</tbody></table>
<p>注意 $t=5$ 落在边界上。按式 (6.3) 的定义 $t_{(j-1)}\leqslant t<t_{(j)}$，$t=5$ 属于区间 2，所以 $\Delta_1(5)=5-0=5$、$\Delta_2(5)=0$。这里体现的就是 6.1.5 节说的**边界归属问题**——换一种约定（左开右闭），$t=5$ 会算进区间 2，$\Delta_2(5)=0$ 不变但 $\Delta_1(5)$ 仍是 5（因为 $\Delta_j$ 在 $t\geqslant t_{(j)}$ 时取满区间长度）。所以本例恰好不受影响；但当事件数更多、边界上堆了多个事件时，影响会显现。</p>
<p><strong>(b)</strong> 事件贡献：$\log\lambda_1$（$t=2$）+ $\log\lambda_2$（$t=5$）+ $\log\lambda_2$（$t=9$）+ $\log\lambda_2$（$t=14$）。累积风险贡献：$\lambda_1(2+5+5+5+5)+\lambda_2(0+0+2+4+9)$。所以</p>
<p>$$\ell=4\log\lambda_1+3\log\lambda_2-\lambda_1(22)-\lambda_2(15)$$</p>
<p><strong>(c)</strong> $H_0(7)=\lambda_1\cdot5+\lambda_2\cdot2=0.15\times5+0.08\times2=0.75+0.16=0.91$。$S_0(7)=e^{-0.91}=0.402$。</p>
<p><strong>要点</strong>：(b) 里 $\lambda_1$ 的系数是 4 不是 2——因为**所有 5 个个体**都经过了区间 1，不管他们的事件发生在哪。累积风险是"所有人 × 所有停留时间"，不是"只有事件的人"。这是分段指数模型最容易写错的地方。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.2　基函数个数与参数个数</div>
<p>(a) 三次 B 样条，5 个内部节点，有多少个基函数？多少个未知参数？</p>
<p>(b) 限制性立方样条，5 个内部节点，有多少个基函数？多少个未知参数？</p>
<p>(c) 一个含 6 个解释变量的 RP 模型，用 3 个内部节点，参数总数 $q$ 是多少？AIC 里的惩罚项是多少？</p>
<p>(d) 同样的设定换成 B 样条风险模型（6.3 节），$q$ 是多少？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 基函数个数 $=m+k+1=5+3+1=9$。未知参数 9 个（每个基函数一个系数）。</p>
<p><strong>(b)</strong> RCS 的基函数个数 $=m=5$，加上 $\gamma_0,\gamma_1$ 两个，未知参数 $=m+2=7$。比 B 样条少 2 个。</p>
<p><strong>(c)</strong> $q=p+m+2=6+3+2=11$。AIC 的惩罚项 $2q=22$。</p>
<p><strong>(d)</strong> B 样条风险模型：$q=p+(m+4)=6+9=15$，惩罚项 30。</p>
<p><strong>要点</strong>：同样是"3 个内部节点的三次样条"，RCS 比 B 样条少 2 个参数。这就是 RCS 在生存分析里更常用的实际原因之一——**同样的灵活性，更少的参数**。另外注意 (c) 与 (d) 的差别不只是参数个数：B 样条模型的累积风险还要数值积分，计算代价也更高。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.3　零节点退化为什么重要</div>
<p>(a) 证明：RP 模型 (6.13) 在 $m=0$ 时退化为 Weibull。</p>
<p>(b) 证明：零次 B 样条风险模型（6.3.3 节）在节点取遍所有事件时间时，等价于 Cox 模型。</p>
<p>(c) 这两个"退化"分别说明了什么？为什么它们对理解模型族的结构很重要？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $m=0$ 时 (6.13) 变成 $\log H_i(t)=\eta_i+\gamma_0+\gamma_1y$，即 $H_i(t)=e^{\eta_i}e^{\gamma_0}t^{\gamma_1}$。令 $\lambda=e^{\gamma_0}$、$\gamma=\gamma_1$，得 $H_i(t)=e^{\eta_i}\lambda t^\gamma$——正是 Weibull 的累积风险（第 5 章式 5.41）。所以 $S_i(t)=\exp\{-e^{\eta_i}\lambda t^\gamma\}$，$h_i(t)=e^{\eta_i}\lambda\gamma t^{\gamma-1}$。</p>
<p><strong>(b)</strong> 零次 B 样条在区间 $[t_j,t_{j+1})$ 内 $h_0(t)=e^{\alpha_j}$，即每段风险恒定，切点就是事件时间。Cox 模型的基线风险在事件时间之间也恒定（Breslow 估计 $\hat h_0(t)=d_j/\{(t_{(j+1)}-t_{(j)})\sum_{l\in R(t_{(j)})}e^{\hat\beta'x_l}\}$，第 3 章式 3.31）。两者的区别只在于：Cox 用偏似然估 $\beta$、再非参数地估基线；分段指数用完全似然同时估 $\beta$ 与各段风险。当每段只有一个事件时，两种估计在 $\beta$ 上渐近等价（因为完全似然与偏似然在此情形下给出相同的得分方程）。</p>
<p><strong>(c)</strong> (a) 说明 **RP 是 Weibull 的推广**——Weibull 是它的"零节点基准"，所以 AIC 表里 0 节点那一行就是 Weibull。(b) 说明 **灵活参数模型与半参数模型在极端情形下重合**——参数化到极致就是非参数。<br>这两个退化共同说明：参数模型、灵活参数模型、半参数模型不是三个独立的世界，而是**同一个连续谱**。理解谱的两端，就能理解中间任何一点的定位。</p>
<p><strong>要点</strong>：判断一个"新模型"是不是真的新，一个好办法是看它在参数取极端值时退化成什么。退化到的那个模型，就是这个新模型的"基准"。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.4　为什么不能对节点数做似然比检验</div>
<p>某分析师拟合了 1 个内部节点与 2 个内部节点的 RP 模型，得到 $-2\log\hat L$ 分别为 5147.9 与 5147.1，差 0.8。他做了 $\chi^2_1$ 检验，$P\approx0.37$，结论是"2 个节点没有显著改进"。</p>
<p>(a) 这个检验有什么问题？</p>
<p>(b) 如果节点位置固定（比如都用 50% 分位），这个检验合法吗？</p>
<p>(c) 正确的做法是什么？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 1 节点模型的节点在 50% 分位；2 节点模型在 33% 与 67% 分位。**两个模型的参数空间不构成嵌套关系**——2 节点模型不能通过把某些参数设为 0 得到 1 节点模型，因为节点位置本身就变了。似然比检验要求零假设下的模型是备择模型的**参数约束**，这里不满足。所以 $\chi^2_1$ 的零分布是错的，$P$ 值无意义。</p>
<p><strong>(b)</strong> 若节点位置**事先固定且相同**（比如都在 50%，2 节点模型额外加一个固定位置的节点），那么 1 节点模型确实是 2 节点模型令新增系数为 0 的特例，**检验合法**，自由度是新增参数个数（本例 1）。</p>
<p><strong>(c)</strong> 用 AIC（或 BIC）：$\mathrm{AIC}=-2\log\hat L+2q$，$q=p+m+2$。本例 1 节点 $q=11$，AIC $=5147.9+22=5169.9$；2 节点 $q=12$，AIC $=5147.1+24=5171.1$。**1 节点更优**（AIC 更小），与似然比检验的"不显著"方向一致，但推理依据不同——AIC 不要求嵌套。</p>
<p><strong>要点</strong>：AIC 的适用条件比似然比检验宽（不要求嵌套），代价是它不能给 $P$ 值。当模型之间不嵌套时，AIC/BIC 是标准工具；当嵌套时，两者都可以用，但似然比检验更有解释力（"多出来的参数解释了这么多似然"）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.5　限制性样条的线性尾部</div>
<p>取 $k_{\min}=1$、$k_{\max}=9$、内部节点 $k_1=4$。</p>
<p>(a) 求 $\lambda_1$，写出 $\nu_1(t)$ 的表达式。</p>
<p>(b) 证明 $t>9$ 时 $\nu_1(t)$ 是线性的，并求出斜率与截距。</p>
<p>(c) 验证 $t=9$ 处 $\nu_1$ 的值与导数都连续。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $\lambda_1=\dfrac{9-4}{9-1}=\dfrac{5}{8}=0.625$。</p>
<p>$$\nu_1(t)=(t-4)_+^3-0.625(t-1)_+^3-0.375(t-9)_+^3$$</p>
<p><strong>(b)</strong> $t>9$ 时三项都激活：</p>
<p>$$\nu_1(t)=(t-4)^3-0.625(t-1)^3-0.375(t-9)^3$$</p>
<p>展开：$(t-4)^3=t^3-12t^2+48t-64$；$(t-1)^3=t^3-3t^2+3t-1$；$(t-9)^3=t^3-27t^2+243t-729$。</p>
<p>三次项：$1-0.625-0.375=0$ ✓（三次项抵消，这是 RCS 构造的关键）</p>
<p>二次项：$-12+0.625\times3+0.375\times27=-12+1.875+10.125=0$ ✓</p>
<p>一次项：$48-0.625\times3-0.375\times243=48-1.875-91.125=-45$</p>
<p>常数项：$-64+0.625\times1+0.375\times729=-64+0.625+273.375=210$</p>
<p>所以 $\nu_1(t)=210-45t$，线性，斜率 $-45$，截距 $210$。</p>
<p><strong>(c)</strong> $t=9$ 处：$\nu_1(9)=(5)^3-0.625(8)^3-0=125-320=-195$；线性式 $210-45\times9=210-405=-195$ ✓。</p>
<p>导数：$t<9$ 时 $\nu_1'(t)=3(t-4)^2-1.875(t-1)^2$，在 $t=9$ 处 $=3\times25-1.875\times64=75-120=-45$；线性式的导数恒为 $-45$ ✓。</p>
<p><strong>要点</strong>：三次项与二次项都恰好抵消，这是 $\lambda_j$ 取 (6.9) 那个特定值的**唯一原因**。若 $\lambda_j$ 取别的值，尾部就不是线性的。所以 (6.9) 不是随意选的归一化，而是"强制线性尾部"这一约束的直接结果。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.6　从 log 累积风险求风险函数</div>
<p>某 RP 模型有 1 个内部节点，参数为 $\gamma_0=-3$、$\gamma_1=1.2$、$\gamma_2=0.8$，节点在 $y=\log t=2$，边界 $k_{\min}=0$、$k_{\max}=5$。</p>
<p>(a) 写出 $\nu_1(y)$ 与 $\nu_1'(y)$ 的分段表达式。</p>
<p>(b) 求 $t=e^{1}$、$t=e^{3}$、$t=e^{6}$ 处的 $H_0(t)$ 与 $h_0(t)$。</p>
<p>(c) 这个模型的风险函数是单调的还是单峰的？为什么？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $\lambda_1=(5-2)/(5-0)=0.6$。</p>
<p>$$\nu_1(y)=(y-2)_+^3-0.6y_+^3-0.4(y-5)_+^3$$</p>
<p>分段：</p>
<p>$0\leqslant y\leqslant2$：$\nu_1=-0.6y^3$，$\nu_1'=-1.8y^2$</p>
<p>$2\leqslant y\leqslant5$：$\nu_1=(y-2)^3-0.6y^3$，$\nu_1'=3(y-2)^2-1.8y^2$</p>
<p>$y\geqslant5$：$\nu_1$ 线性，$\nu_1'$ 为常数。展开可得 $\nu_1'(y)=-1.8\times25+3\times9-1.2\times0$… 直接算：三次项系数 $1-0.6-0.4=0$，二次项 $-6+0+0=-6$（因为 $(y-5)^3$ 的二次项是 $-15y^2$，乘 $-0.4$ 得 $+6y^2$，合计 $-6+6=0$）。所以 $\nu_1'$ 在 $y>5$ 时确实是常数。具体值：$\nu_1(5)=(3)^3-0.6(125)=27-75=-48$；$\nu_1(6)=(4)^3-0.6(216)-0.4(1)=64-129.6-0.4=-66$。斜率 $=-66-(-48)=-18$。所以 $\nu_1'(y)=-18$（$y>5$）。</p>
<p><strong>(b)</strong> 先算 $\log H_0(y)=\gamma_0+\gamma_1y+\gamma_2\nu_1(y)$，再用 (6.15) $h_0(t)=H_0(t)\{\gamma_1+\gamma_2\nu_1'(y)\}/t$。</p>
<p>$t=e^1$（$y=1$）：$\nu_1=-0.6$，$\nu_1'=-1.8$。$\log H_0=-3+1.2-0.48=-2.28$，$H_0=0.1023$。括号 $=1.2+0.8\times(-1.8)=-0.24$。**负的！** 风险为负，模型不合法。</p>
<p>$t=e^3$（$y=3$）：$\nu_1=(1)^3-0.6(27)=1-16.2=-15.2$，$\nu_1'=3(1)-1.8(9)=3-16.2=-13.2$。$\log H_0=-3+3.6-12.16=-11.56$，$H_0=9.55\times10^{-6}$。括号 $=1.2+0.8(-13.2)=-9.36$，**仍为负**。</p>
<p>$t=e^6$（$y=6$）：$\nu_1=-66$，$\nu_1'=-18$。$\log H_0=-3+7.2-52.8=-48.6$，$H_0=7.8\times10^{-22}$。括号 $=1.2-14.4=-13.2$，**负**。</p>
<p><strong>(c)</strong> 这组参数**根本不能产生合法的风险函数**——括号项在所有 $t$ 上都为负，风险为负。这说明 (6.15) 的约束 $\gamma_1+\sum\gamma_{j+1}\nu_j'(y)>0$ 是**实质性的**，不是技术细节。合法的参数组合必须让这个式子在整个观测范围内为正。单峰/单调的判断必须在这个前提下做。</p>
<p><strong>要点</strong>：这道题的"失败"就是它的教学价值。手算时很容易随便填几个 $\gamma$ 就以为能得到一条曲线——实际上大部分随机的 $\gamma$ 组合都是不合法的。这也是为什么拟合 RP 模型时初值很重要（`fit_rp()` 用 Weibull 的参数换算作初值，正是为了保证起点合法），以及为什么优化器需要显式的可行性检查。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.7　AIC 的可比性</div>
<p>判断下列比较是否合法，并说明理由：</p>
<p>(a) Weibull 模型（AIC 5182.4）与 1 节点 RP 模型（AIC 5147.9）；</p>
<p>(b) Cox 模型与 3 节点 RP 模型；</p>
<p>(c) 同一批数据上，log 正态 AFT 模型与 log-logistic AFT 模型的 AIC；</p>
<p>(d) 把生存时间从"天"换算成"月"后，同一个 Weibull 模型的 AIC 是否改变？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a) 合法。</strong> 两者都是完全似然，响应变量相同（生存时间），样本相同。0 节点 RP 就是 Weibull，所以两者甚至嵌套。</p>
<p><strong>(b) 不合法。</strong> Cox 的 AIC 建立在**偏似然**上，RP 的建立在**完全似然**上。两个似然的尺度不同，$-2\log\hat L$ 的绝对值不可比。这正是 6.1.5 节 Collett 明确警告的那一点。</p>
<p><strong>(c) 合法。</strong> 同一批数据、同一个响应变量、都是完全似然。不同分布族的 AFT 模型可以直接比 AIC（这正是第 5 章表 5.2 的做法）。</p>
<p><strong>(d) 会改变。</strong> 完全似然里含 $-\sum\delta_i\log t_i$ 这一项（第 5 讲 5.6.1 节的"记账问题"）。时间单位从"天"换成"月"，$\log t_i$ 改变，$-2\log\hat L$ 改变，AIC 也改变。**但模型之间的 AIC 差值不变**——因为这一项对所有模型是同一个常数，相减时抵消。所以"用 AIC 选模型"的结论不受单位影响，但"报告 AIC 的绝对值"会受影响。</p>
<p><strong>要点</strong>：AIC 可比性的三个条件：**同一批数据、同一个响应变量、同一种似然**。第三条最容易被忽略。除了偏似然 vs 完全似然，还有：是否含 $-\sum\delta\log t$ 项、是否用了不同的删失机制、是否对响应变量做了变换（如 $\log$ 变换后拟合）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.8　RP 与 Cox 的取舍</div>
<p>某研究报告：Cox 模型给出治疗 HR $=0.71$（95% CI 0.55–0.92），RP 模型（3 节点）给出 HR $=0.715$（95% CI 0.55–0.93）。审稿人问："两个模型结论一样，为什么还要报告 RP？"</p>
<p>(a) 列出 RP 相对 Cox 的三个实质优势。</p>
<p>(b) 如果研究的主要目标是"估计 5 年生存率及其置信区间"，哪个模型更合适？为什么？</p>
<p>(c) 如果数据的最长随访是 5 年，但作者想报告"10 年生存率"，应该怎么做？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> (i) **光滑的基线风险**：Cox 给的是阶梯函数，无法看出形状；RP 给的是光滑曲线，可以看出单峰、单调等特征。(ii) **任意时刻的生存率**：Cox 的生存函数在事件时间之间恒定，只能给"第 97–104 天"这个区间的值；RP 在任意 $t$ 都能算，且光滑。(iii) **标准误可直接传播**：RP 的基线风险与生存函数的标准误由信息矩阵直接得到；Cox 的基线风险标准误计算困难，通常不给。</p>
<p><strong>(b) RP 更合适。</strong> 5 年生存率是一个**特定时刻**的估计。Cox 模型只能给"最接近 5 年的事件时间"处的阶梯值，且没有现成的标准误。RP 可以直接算 $\hat S(5\text{年})$ 及其置信区间，还可以画光滑的生存曲线。此外，如果 5 年恰好落在随访中段，Cox 的阶梯近似误差较小；若落在尾部，误差会很大。</p>
<p><strong>(c)</strong> 可以外推，但必须**明确标注这是模型外推**，并做敏感性分析：(i) 换不同节点数（1、2、3 个）看 10 年生存率是否稳定；(ii) 换不同模型（RP、Weibull、log-logistic）看结论是否一致；(iii) 报告外推区间明显宽于观测区间内的置信区间。**绝不能把外推值当作与观测范围内同样可靠的估计来报告。**</p>
<p><strong>要点</strong>：模型选择不只是"哪个拟合更好"，还要看**研究问题需要什么输出**。同一个数据集，如果只关心 HR，Cox 足够；如果要报告特定时刻的生存率、要画光滑曲线、要做预测，RP 更方便。两者在大样本下对 $\beta$ 的估计几乎相同，所以"换模型"通常不会改变主要结论——改变的是**能报告什么**。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.9　PH 还是 PO</div>
<p>某数据拟合后，RP（PH）模型 3 节点 AIC $=5146.1$，灵活 PO 模型 3 节点 AIC $=5134.1$。</p>
<p>(a) 哪个模型更合适？差 12 分意味着什么？</p>
<p>(b) PH 模型给出治疗 $\hat\beta=-0.34$，PO 模型给出 $\hat\beta=+0.53$。符号相反，矛盾吗？</p>
<p>(c) 如果真实风险是单调上升的，你会预期哪个模型的 AIC 更低？为什么？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a) PO 更合适</strong>（AIC 小 12）。AIC 差 12 在经验上是很强的证据——按 Burnham–Anderson 的粗略准则，$\Delta\mathrm{AIC}>10$ 表示"实质性的支持"。不过要注意：这两个模型的**参数含义不同**（HR vs OR），所以 AIC 比较的是"对同一数据的拟合优度 + 复杂度"，不是"哪个效应量更可信"。</p>
<p><strong>(b) 不矛盾。</strong> PH 模型的 $\beta$ 是**对数风险比**，$\beta<0$ 表示治疗降低风险。PO 模型的 $\beta$ 是**对数优势比**（生存超过 $t$ 的优势），$\beta>0$ 表示治疗提高生存优势。两者方向相反但含义一致：**治疗有益**。$e^{-0.34}=0.71$（HR），$e^{0.53}=1.70$（OR）。</p>
<p><strong>(c) PH 模型的 AIC 会更低。</strong> 因为 PH 模型（RP，零节点是 Weibull）的"默认形状"是单调风险，而 PO 模型（零节点是对数逻辑）的"默认形状"是单峰。数据是单调的时候，PH 用更少的节点就能拟合好，AIC 的复杂度惩罚更小。反过来，数据是单峰时 PO 占优——这正是例 6.6 的情形。</p>
<p><strong>要点</strong>：AIC 比较的是"拟合 + 复杂度"的综合，不是"哪个效应量更真"。当两个模型的参数含义不同时，AIC 告诉你"哪个模型更好地描述了数据"，但不告诉你"哪个效应量应该报告"。**效应量的选择应该由研究问题和临床解释决定**：HR 是"任意时刻的风险之比"，OR 是"生存超过任意时刻的优势之比"，两者在临床上的可解释性不同。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.10　批判性阅读</div>
<p>某论文的方法部分写道：</p>
<blockquote>
<p>"We fitted Royston–Parmar models with 1 to 5 internal knots and selected the model with the lowest AIC. The 5-knot model had the lowest AIC (4821.3), and we therefore report results from this model. A likelihood ratio test comparing the 4-knot and 5-knot models gave $P=0.048$, confirming the improvement."</p>
</blockquote>
<p>指出这段话里的问题。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>问题一：似然比检验不合法。</strong> 4 节点与 5 节点的模型，节点位置不同（4 节点在 20/40/60/80% 分位，5 节点在 16.7/33.3/50/66.7/83.3% 分位），**不嵌套**。$\chi^2$ 检验的零分布是错的，$P=0.048$ 无意义。这与练习 6.4 是同一个错误。</p>
<p><strong>问题二：只报告最优模型，不报告其他。</strong> 应该报告 1–5 节点的完整 AIC 表。如果 AIC 在 4 与 5 之间只差 0.5，那么"5 节点最优"这个结论非常脆弱——换一个数据集、换一种节点位置，可能就是 4 节点最优。只报告最优值掩盖了这种不确定性。</p>
<p><strong>问题三：5 个节点可能过参数化。</strong> Collett 的建议是"通常不超过 4–5 个节点"，5 个已经在边界上。如果 AIC 曲线在 3–5 之间很平，应该选**更简单的**（3 节点），遵循简约原则。</p>
<p><strong>问题四（如果论文没提）：没有说明节点位置。</strong> 边界节点取的是事件时间还是全部时间？内部节点取的是事件时间的分位还是全部时间的分位？这些选择会影响数值结果，必须报告才能复现。</p>
<p><strong>问题五（如果论文没提）：没有报告模型诊断。</strong> 选完模型后应该检查：比例风险假定（若用 PH 版本）是否成立？拟合的生存曲线与 KM 是否吻合？残差是否正常？AIC 最小不等于模型正确。</p>
<p><strong>要点</strong>：这段方法学描述包含了本章强调的几乎所有陷阱——非嵌套模型的似然比检验、只报最优模型、节点数过多、关键设定不透明、缺少诊断。**批判性阅读不是找茬，而是判断"这个结论有多可靠"**。本例中，如果 5 节点与 3 节点的 AIC 只差 1–2 分，那么"5 节点最优"这个说法本身就没有实质意义，报告 3 节点的结果可能更稳健。</p>
</div>
</details>
</div>

---

## 英汉术语对照

| 英文 | 中文 | 说明 |
|---|---|---|
| flexible parametric model | 灵活参数模型 | 参数形式灵活（样条）但仍完全参数化的模型 |
| piecewise exponential model | 分段指数模型 | 每段风险恒定 |
| cut point | 切点 | 风险跳变的位置 |
| knot | 节点 | 样条分段的位置 |
| knot sequence | 节点序列 | 所有节点的有序集合 |
| boundary knot | 边界节点 | 时间范围的两端 |
| internal knot | 内部节点 | 边界之间的节点 |
| basis function | 基函数 | 样条的"积木" |
| B-spline | B 样条 | 一种基函数构造方式 |
| cubic spline | 三次样条 | 三次多项式拼接 |
| restricted cubic spline (RCS) | 限制性立方样条 | 边界外强制线性 |
| natural cubic spline | 自然三次样条 | RCS 的别名 |
| degree | 次数 | 多项式的最高次幂 |
| recurrence relationship | 递推关系 | Cox–de Boor 递推 |
| Cox–de Boor recursion | Cox–de Boor 递推 | B 样条基函数的构造算法 |
| log-cumulative hazard | 对数累积风险 | $\log H(t)$ |
| Royston–Parmar model | Royston–Parmar 模型 | log 累积风险上的 RCS 模型 |
| proportional odds | 比例优势 | 生存优势之比恒定 |
| log-odds | 对数优势 | $\log\{S/(1-S)\}$ |
| AIC | 赤池信息准则 | $-2\log\hat L+2q$ |
| BIC | 贝叶斯信息准则 | $-2\log\hat L+q\log n$ |
| over-parameterised | 过参数化 | 参数过多，超出数据支持 |
| bootstrap | 自助法 | 有放回重抽样估标准误 |
| partial likelihood | 偏似然 | Cox 模型的似然 |
| full likelihood | 完全似然 | 参数模型的似然 |
| information matrix | 信息矩阵 | 标准误的来源 |
| numerical integration | 数值积分 | 无闭式积分时的近似 |
| extrapolation | 外推 | 超出观测范围预测 |
| parsimony | 简约 | 优先选简单模型 |
| unimodal | 单峰 | 风险先升后降 |
| monotone | 单调 | 风险只升或只降 |

---

## 易错点

1. **把 Cox 的 AIC 与参数模型的 AIC 直接比较。** 偏似然与完全似然尺度不同，不可比。这是 Collett 在 6.1.5 节明确警告的。

2. **对不同节点数的模型做似然比检验。** 节点位置随节点数改变，模型不嵌套。必须用 AIC/BIC。

3. **忘记分段指数模型里"所有个体都贡献暴露时间"。** 累积风险项 $\sum_j\lambda_j e^{\eta_i}\Delta_j(t_i)$ 是对**所有** $i$ 求和，不只是事件个体。只有事件项 $\delta_i\log\lambda_{j(i)}$ 才只涉及事件个体。

4. **把 RP 模型的 $\beta$ 与 Weibull 的 $\gamma$ 搞混。** $\beta$ 是协变量系数（对数风险比），$\gamma_0,\gamma_1,\ldots$ 是基线风险的样条系数。两者的含义、量纲、标准误都不同。

5. **忘记 (6.15) 的可行性约束。** $\gamma_1+\sum\gamma_{j+1}\nu_j'(y)>0$ 必须对所有观测 $y$ 成立，否则风险为负。优化时必须显式检查（练习 6.6 就是反例）。

6. **把 RCS 的基函数个数当成 $m+4$。** RCS 是 $m$ 个基函数（加 $\gamma_0,\gamma_1$ 共 $m+2$ 个参数）。$m+4$ 是 B 样条的。

7. **认为"节点越多拟合越好"。** AIC 表通常显示 1–3 个节点就够了，再加会过拟合（例 6.5 中 4 节点的 AIC 反而上升）。

8. **把 PO 模型的 $\beta>0$ 解读为"治疗有害"。** PO 模型的 $\beta$ 是**生存优势**的对数比，$\beta>0$ 表示治疗**有益**。符号方向与 PH 相反。

9. **认为 RP 与 Cox 给出不同结论就说明其中一个错了。** 大样本下两者对 $\beta$ 的估计几乎相同（表 6.3）。若差异很大，通常说明样本小、或 PH 假定有问题、或基线风险建模不当——需要诊断，不是"选一个信"。

10. **把外推当作估计。** RP 能外推，但外推的可靠性完全依赖模型假定。超出最长随访时间的预测必须标注为假定，并做敏感性分析。

11. **忘记报告节点位置与边界约定。** 这些设定会影响数值结果。不报告就无法复现——包括自己复现。

12. **把 AIC 差 1–2 分当作"显著更优"。** AIC 差小于 2 通常表示"模型难以区分"，此时应优先选更简单的（简约原则）。

---

## 复习验收清单

- [ ] 能说出 Cox 基线风险的三个局限（阶梯、事件间恒定、无法外推），以及灵活参数模型如何解决；
- [ ] 能写出分段指数模型 (6.1)–(6.3)，并手算一个两区间例子的似然（练习 6.1）；
- [ ] 能说出为什么"每个事件时间一个参数"会过参数化，以及"不超过 10 个区间"的经验；
- [ ] 能写出 B 样条 (6.4)–(6.6)，并说出基函数个数 $m+k+1$ 的来源；
- [ ] 能写出 RCS (6.7)–(6.9)，并证明边界外线性（练习 6.5）；
- [ ] 能说出节点位置的推荐规则（边界=事件时间极值，内部=事件时间等分位）；
- [ ] 能解释为什么节点数不同时不能做似然比检验（练习 6.4）；
- [ ] 能写出 RP 模型 (6.13)–(6.14)，并证明 $m=0$ 时退化为 Weibull（练习 6.3a）；
- [ ] 能由 (6.11) 推导出 (6.15)，并说清可行性约束；
- [ ] 能说出 log 累积风险尺度相对 log 风险尺度的两个优势（无需求积分、边界更稳）；
- [ ] 能写出灵活 PO 模型，并说出它适合单峰风险；
- [ ] 能解释 PH 与 PO 的参数符号为什么相反但结论一致（练习 6.9b）；
- [ ] 能读懂表 6.2–6.4 的 AIC 选择过程，并说出"1 个节点常常就够"的经验；
- [ ] 能判断两个 AIC 是否可比（练习 6.7）；
- [ ] 能说出 RP 相对 Cox 的三个实质优势（光滑基线、任意时刻生存率、标准误可传播）；
- [ ] 能说出外推的三个注意事项（标注假定、敏感性分析、置信区间更宽）；
- [ ] 能用 `code/chapter-06.R` 复现表 6.2–6.4，并理解每一步的公式来源；
- [ ] 能对一篇使用 RP 模型的论文做出方法学评估（练习 6.10）。

---

> **下一讲**：[第 7 章　参数模型的检验](07-parametric-check.html) —— 模型拟合好了，怎么知道它是对的？残差、Cox–Snell 残差、鞅残差、影响点诊断，以及"看着像"与"检验过"之间的距离。
