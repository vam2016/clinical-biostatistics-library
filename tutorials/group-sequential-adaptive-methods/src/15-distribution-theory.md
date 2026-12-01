# 第 15 章　成组序贯分布的一般理论

> 「The distribution (15.3) of the standardized statistics $Z_k$ is the canonical joint distribution (3.1).」
>
> —— 原书第 286 页

本讲对应原书第 15 章，印刷页 285–296（PDF 物理页 310–321）。这是一章「把前面的方法收进一个定理」的章节：第 2–14 章反复使用的典范联合分布，在这里被证明不是巧合，而是极大似然/广义最小二乘估计的内在生产物；方差未知时，t 统计量序列另有精确的联合分布；非正态数据下，同一结构在渐近意义下再次出现。

---

## 学习目标

读完这一讲，你应该能够：

1. 写出参数向量估计序列的标准联合分布 (15.1)，并解释协方差等式 $\operatorname{Cov}(\hat{\boldsymbol\beta}^{(k_1)},\hat{\boldsymbol\beta}^{(k_2)})=\operatorname{Var}(\hat{\boldsymbol\beta}^{(k_2)})$ 的方向和含义。
2. 从 (15.1) 推出标量参数 $c^T\beta$ 的得分统计量 $S_k$ 与 Wald 统计量 $Z_k$ 的联合分布 (15.2)–(15.3)。
3. 说明为什么 $S_1,\ldots,S_K$ 具有独立增量，而 $Z_1,\ldots,Z_K$ 只是马尔可夫；并解释这一差别对数值计算的意义。
4. 复述定理 15.1 的证明主线：线性估计、边际分布、$A^TD^{(k_2)}=I_p$、协方差计算。
5. 区分「$\beta$ 可估计」「$c^T\beta$ 可估计」「必须用广义逆」三种情形。
6. 解释为什么普通最小二乘估计（OLS）而不是广义最小二乘估计（GLS）会破坏标准分布。
7. 写出方差未知时的 $s_k^2$、$T_k$，并说明 $T_1,\ldots,T_K$ 为什么不是马尔可夫序列。
8. 写出定理 15.2 的两个条件分布，并核对自由度分解。
9. 构造精确单样本成组序贯 t 检验：由 $d_k$ 得到 $|T_k|$ 的临界值 $t_{mk-1,1-\Phi(d_k)}$。
10. 读懂表 15.1 的三处特殊结构：$K=1$、$m=1$、$m\to\infty$。
11. 用精确 t 边界与近似边界复算书中例子，解释 0.05 与 0.056 的差别。
12. 用 t 统计量构造重复置信区间，并说明它和固定样本置信区间的区别。
13. 陈述定理 15.3 的正则条件，特别是「单个观测的信息占比趋于零」这一设计约束。
14. 说明哪些估计量/检验统计量不满足标准结构，并给出至少三类反例。

## 先修检查

这一讲默认你已经掌握：

- **典范联合分布**（第 03 讲）：$Z_k\sim N(\theta\sqrt{\mathcal I_k},1)$，$\operatorname{Cov}(Z_{k_1},Z_{k_2})=\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$。
- **成组序贯 t 检验的近似做法**（第 04、05 讲）：把 t 统计量当作 Z 统计量，套用 Pocock/OBF 边界。
- **重复置信区间**（第 10 讲）：在每次分析构造一个区间，使所有区间同时覆盖的概率为 $1-\alpha$。
- **正态线性模型**：$X\sim N(D\beta,\Sigma\sigma^2)$，GLS 估计 $(D^T\Sigma^{-1}D)^{-1}D^T\Sigma^{-1}X$。
- **极大似然与 Fisher 信息**：得分 $U(\beta)=\partial\log L/\partial\beta$，信息 $\mathcal I(\beta)=E[-\partial U^T/\partial\beta]$。
- **渐近工具**：弱大数定律、多元中心极限定理、Slutsky 定理、Taylor 展开。
- **分布工具**：$\chi^2_\nu$、Student $t_\nu$、条件正态、独立性。

若其中某一条不熟，先回对应讲次；本章不会重复这些基础。

---

## 15.1 三条路线：精确、t、渐近

原书开篇把全章分成三层，这个分层比任何单个公式都重要：

| 层次 | 数据/模型 | 统计量 | 分布性质 | 典型章节 |
|---|---|---|---|---|
| 精确正态 | 正态线性模型，协方差已知（或尺度 $\sigma^2$ 已知） | $Z_k$ | 精确典范联合分布 | 第 2–4、8–10 章 |
| 精确 t | 正态线性模型，$\sigma^2$ 未知 | $T_k$ | 精确但非典范；成对序列马尔可夫 | 第 4.6、5.6 节；本章 15.4–15.5 |
| 渐近 | 独立观测的一般参数模型，如 GLM | $Z_k$ 或得分统计量 | 渐近典范联合分布 | 第 3.4、4.4、11.6 节；本章 15.6 |

**作者观点（§15.1）**：这三层不是三套互不相干的方法，而是同一个「信息累积」结构在不同假设下的表现。只要估计量序列是有效的极大似然/广义最小二乘序列，标准协方差结构就出现；一旦偏离极大似然（例如普通最小二乘、秩估计、独立性估计方程），结构可能失效。

**教学补充**：把这一章读成「为什么第 2–14 章可以放心使用」比读成「一堆证明」更有用。每一个定理都在回答同一个问题：**我手上的这列统计量，什么时候可以当成典范联合分布来处理？**

---

## 15.2 参数向量估计的标准联合分布

### 15.2.1 联合分布 (15.1)

设有 $K$ 次分析，第 $k$ 次分析得到参数向量 $\boldsymbol\beta=(\beta_1,\ldots,\beta_p)^T$ 的估计 $\hat{\boldsymbol\beta}^{(k)}$。标准假设是

$$
\begin{cases}
\hat{\boldsymbol\beta}^{(k)}\sim N\!\left(\boldsymbol\beta,\ \mathcal I^{-1}(k,\boldsymbol\beta)\right), & k=1,\ldots,K,\\[4pt]
\operatorname{Cov}\!\left(\hat{\boldsymbol\beta}^{(k_1)},\hat{\boldsymbol\beta}^{(k_2)}\right)
=\operatorname{Var}\!\left(\hat{\boldsymbol\beta}^{(k_2)}\right)=\mathcal I^{-1}(k_2,\boldsymbol\beta),
& k_1\le k_2.
\end{cases}
\tag{15.1}
$$

这里 $\mathcal I(k,\boldsymbol\beta)$ 是**不施加停止规则时** $\hat{\boldsymbol\beta}^{(k)}$ 的方差矩阵的逆，也就是第 $k$ 次分析处的 Fisher 信息矩阵。

这个协方差等式值得停留：

- 它说的是「早期估计与后期估计的协方差，等于**后期**估计的方差」，不是等于早期方差。
- 因为 $\operatorname{Var}(\hat{\boldsymbol\beta}^{(k_2)})\preceq\operatorname{Var}(\hat{\boldsymbol\beta}^{(k_1)})$（信息增加，方差减小），所以协方差矩阵的「大小」由后期决定。
- 当 $k_1=k_2$ 时，它退化为普通的方差。

**教学补充（投影直觉）**：在正态线性模型里，$\hat{\boldsymbol\beta}^{(k_2)}$ 是 $\hat{\boldsymbol\beta}^{(k_1)}$ 在更大信息集上的某种投影。投影的协方差与「被投影到的空间」的方差相同，这正是 $\operatorname{Cov}(\hat\beta^{(k_1)},\hat\beta^{(k_2)})=\operatorname{Var}(\hat\beta^{(k_2)})$ 的几何来源。第 15.3 节会把这个直觉变成矩阵计算。

### 15.2.2 从向量到标量：$\theta$、$\mathcal I_k$、$S_k$、$Z_k$

实际检验通常只关心一个线性组合 $c^T\beta$。设

$$
H_0:\ c^T\beta=\gamma,
\qquad
\theta=c^T\beta-\gamma.
$$

第 $k$ 次分析处关于 $c^T\beta$ 的 Fisher 信息是

$$
\mathcal I_k
=\left\{\operatorname{Var}(c^T\hat{\boldsymbol\beta}^{(k)})\right\}^{-1}
=\left(c^T\mathcal I^{-1}(k,\boldsymbol\beta)c\right)^{-1}.
\tag{15.2a}
$$

注意 $\mathcal I_k$ 是**标量**，而 $\mathcal I(k,\boldsymbol\beta)$ 是 $p\times p$ 矩阵。

得分统计量与 Wald 统计量分别是

$$
S_k=\mathcal I_k\left(c^T\hat{\boldsymbol\beta}^{(k)}-\gamma\right),
\qquad
Z_k=\left(c^T\hat{\boldsymbol\beta}^{(k)}-\gamma\right)\sqrt{\mathcal I_k},
\qquad k=1,\ldots,K.
$$

它们满足

$$
\begin{cases}
S_k\sim N(\theta\mathcal I_k,\ \mathcal I_k),\\[2pt]
\operatorname{Cov}(S_{k_1},S_{k_2})=\operatorname{Var}(S_{k_1})=\mathcal I_{k_1},
& k_1\le k_2,
\end{cases}
\tag{15.2}
$$

以及

$$
\begin{cases}
Z_k\sim N(\theta\sqrt{\mathcal I_k},\ 1),\\[2pt]
\operatorname{Cov}(Z_{k_1},Z_{k_2})=\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}},
& k_1\le k_2.
\end{cases}
\tag{15.3}
$$

(15.3) 就是第 3 章的典范联合分布 (3.1)。把 (15.2) 的协方差代入相关系数：

$$
\operatorname{Corr}(Z_{k_1},Z_{k_2})
=\frac{\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}}{\sqrt{1}\sqrt{1}}
=\sqrt{\frac{\mathcal I_{k_1}}{\mathcal I_{k_2}}}.
$$

### 15.2.3 独立增量与马尔可夫性

由 (15.2) 直接计算增量 $S_k-S_{k-1}$ 的协方差。对 $j<k$，

$$
\operatorname{Cov}(S_j,\ S_k-S_{k-1})
=\operatorname{Cov}(S_j,S_k)-\operatorname{Cov}(S_j,S_{k-1})
=\mathcal I_j-\mathcal I_j=0.
$$

更一般地，任意两个不重叠的增量协方差为零；联合正态下零协方差即独立。所以

$$
S_1,\quad S_2-S_1,\quad \ldots,\quad S_K-S_{K-1}
$$

相互独立。这就是「独立增量」的准确含义。

**但 $Z_k$ 没有独立增量。** $Z_k=S_k/\sqrt{\mathcal I_k}$ 是对 $S_k$ 做了时变标准化；$Z_k-Z_{k-1}$ 的协方差一般不为零。$Z$ 序列只具有马尔可夫性：给定 $Z_k$，未来的 $Z_{k+1},\ldots$ 与更早的 $Z_1,\ldots,Z_{k-1}$ 条件独立。

**为什么这很重要？** 第 31 章计算成组序贯概率时，只需要在每一阶段对「当前值」积分，而不需要对整条路径的 $K$ 维联合密度积分。若没有马尔可夫结构，计算量随 $K$ 指数增长。第 14 章的 DRGST 递推能跑起来，也是因为 $(Z_k,\tilde Z_k)$ 在每个分析点满足类似的马尔可夫结构。

### 交互演示：图 15.1　典范联合分布的相关矩阵

下图把 $\operatorname{Corr}(Z_j,Z_k)=\sqrt{\min(j,k)/\max(j,k)}$ 画成矩阵。对角线上是 1；越靠左上（早期分析之间），相关性越高；越靠右下（后期分析之间），相关性也高；早期与晚期之间相关性最低。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 15.1　典范联合分布的相关矩阵</p>
    <p class="viz-sub">等距信息 $\mathcal I_k\propto k$ 时的 $\operatorname{Corr}(Z_j,Z_k)$；颜色越深相关越强。数据为公式计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f151-k">分析次数 <span class="math">K</span> <output id="f151-k-out">5</output></label>
        <input type="range" id="f151-k" min="2" max="8" step="1" value="5">
      </div>
    </div>
    <div id="f151"></div>
    <div class="viz-readout" id="f151-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>对角（方差 1）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>非对角（相关）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f151");
    var slider = document.getElementById("f151-k");
    var out = document.getElementById("f151-k-out");
    var ro = document.getElementById("f151-readout");
    if (!host || !window.Sequential || !slider) return;
    var S = window.Sequential;
    function draw() {
      var K = +slider.value;
      out.textContent = K;
      var ticks = [];
      for (var i = 1; i <= K; i++) ticks.push(i);
      var chart = new S.Chart(host, {
        height: 360,
        margin: { top: 18, right: 24, bottom: 46, left: 52 },
        xDomain: [0.5, K + 0.5], yDomain: [0.5, K + 0.5],
        xTickValues: ticks, yTickValues: ticks,
        xFormat: function (v) { return String(Math.round(v)); },
        yFormat: function (v) { return String(Math.round(v)); },
        xLabel: "分析 k", yLabel: "分析 j"
      });
      chart.setScales([1, K], [1, K]).axes();
      for (var j = 1; j <= K; j++) {
        for (var k = 1; k <= K; k++) {
          var r = Math.sqrt(Math.min(j, k) / Math.max(j, k));
          var diag = j === k;
          chart.rect(j - 0.45, k - 0.45, 0.9, 0.9, {
            color: diag ? "var(--series-1)" : "var(--series-2)",
            opacity: diag ? 0.85 : 0.10 + 0.55 * r,
            radius: 2
          });
          chart.label(j, k + 0.02, r.toFixed(2), {
            anchor: "middle", color: "var(--ink)"
          });
        }
      }
      ro.textContent = "K=" + K + "：相邻分析 Corr(Z1,Z2)=" +
        Math.sqrt(1 / 2).toFixed(3) + "；首末分析 Corr(Z1,Z" + K + ")=" +
        Math.sqrt(1 / K).toFixed(3) + "。信息越接近，相关越高。";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：相关矩阵不是「越往后越独立」；恰恰相反，$Z_j$ 与 $Z_k$ 的相关只由两者信息量的比值决定。$Z_1$ 与 $Z_K$ 的相关最低，但它们仍然通过共同的信息累积路径相连。这正是「马尔可夫但不独立」的含义。

### 交互演示：图 15.2　信息时钟与独立增量

把横轴换成信息量 $\mathcal I_k$，得分过程 $S_k$ 的增量就变得独立；$Z_k=S_k/\sqrt{\mathcal I_k}$ 则是把 $S_k$ 拉回单位方差后的结果。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 15.2　信息时钟：S 的独立增量与 Z 的标准化</p>
    <p class="viz-sub">三条模拟样本路径，$\mathcal I_k=10t_k$；虚线为期望漂移 $\theta\mathcal I$。教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f152-theta">漂移 <span class="math">θ</span> <output id="f152-theta-out">0.5</output></label>
        <input type="range" id="f152-theta" min="-0.5" max="1.5" step="0.1" value="0.5">
      </div>
      <div class="ctl">
        <label for="f152-seed">随机种子 <output id="f152-seed-out">3</output></label>
        <input type="range" id="f152-seed" min="1" max="20" step="1" value="3">
      </div>
    </div>
    <div id="f152"></div>
    <div class="viz-readout" id="f152-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>路径 1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>路径 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>路径 3</span>
      <span class="item"><span class="swatch" style="background:var(--muted)"></span>期望</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f152");
    var th = document.getElementById("f152-theta");
    var sd = document.getElementById("f152-seed");
    var thOut = document.getElementById("f152-theta-out");
    var sdOut = document.getElementById("f152-seed-out");
    var ro = document.getElementById("f152-readout");
    if (!host || !window.Sequential || !th) return;
    var S = window.Sequential;
    var t = [0.12, 0.25, 0.40, 0.58, 0.78, 1.00];
    var Imax = 10;
    var I = t.map(function (x) { return Imax * x; });
    function path(seed, theta) {
      var rng = S.mulberry32(seed * 7919 + 13);
      var s = 0, pts = [[0, 0]];
      for (var k = 0; k < I.length; k++) {
        var dI = k === 0 ? I[0] : I[k] - I[k - 1];
        s += theta * dI + Math.sqrt(dI) * S.rnorm(rng);
        pts.push([I[k], s]);
      }
      return pts;
    }
    function draw() {
      var theta = +th.value, seed = +sd.value;
      thOut.textContent = theta.toFixed(1);
      sdOut.textContent = seed;
      var p1 = path(seed, theta), p2 = path(seed + 1, theta), p3 = path(seed + 2, theta);
      var expected = [[0, 0], [Imax, theta * Imax]];
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 18, right: 24, bottom: 46, left: 56 },
        xDomain: [0, Imax], yDomain: null,
        xLabel: "信息量 I_k", yLabel: "得分 S_k"
      });
      var all = p1.concat(p2, p3, expected);
      chart.setScales(all.map(function (p) { return p[0]; }), all.map(function (p) { return p[1]; })).axes();
      chart.line(expected, { color: "var(--muted)", width: 1.5, dash: "5 4" });
      chart.line(p1, { color: "var(--series-1)", width: 2 });
      chart.line(p2, { color: "var(--series-2)", width: 2 });
      chart.line(p3, { color: "var(--series-3)", width: 2 });
      for (var j = 0; j < p1.length; j++) {
        chart.dots([p1[j]], { color: "var(--series-1)", r: 2.4 });
        chart.dots([p2[j]], { color: "var(--series-2)", r: 2.4 });
        chart.dots([p3[j]], { color: "var(--series-3)", r: 2.4 });
      }
      var z = p1.slice(1).map(function (p, k) { return p[1] / Math.sqrt(I[k]); });
      ro.textContent = "θ=" + theta.toFixed(1) + "：路径 1 的终点 Z=" +
        z[z.length - 1].toFixed(2) + "；各期 Z 依次为 " +
        z.map(function (x) { return x.toFixed(2); }).join(", ") +
        "。S 的增量独立，Z 的增量不独立。";
    }
    th.addEventListener("input", draw);
    sd.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：三条路径的**斜率**由 $\theta$ 控制；每条路径在信息轴上的增量彼此独立。若把每条路径在每个时点除以 $\sqrt{\mathcal I_k}$，就得到 $Z$ 路径；它的增量不再独立，但仍是马尔可夫的。

---

## 15.3 正态线性模型

### 15.3.1 模型、设计矩阵与 GLS

设完整观测向量

$$
X^{(K)}=(X_1,\ldots,X_{n_K})^T\sim N\!\left(D^{(K)}\boldsymbol\beta,\ \Sigma^{(K)}\sigma^2\right),
$$

其中 $D^{(K)}$ 是 $n_K\times p$ 设计矩阵，$\Sigma^{(K)}$ 是已知的相关结构，$\sigma^2$ 是尺度因子。第 $k$ 次分析只看到前 $n_k$ 个分量：

$$
X^{(k)}\sim N\!\left(D^{(k)}\boldsymbol\beta,\ \Sigma^{(k)}\sigma^2\right),
$$

$D^{(k)}$、$\Sigma^{(k)}$ 是 $D^{(K)}$、$\Sigma^{(K)}$ 的左上角子矩阵。

若 $\boldsymbol\beta$ 可由 $X^{(k)}$ 估计，其 MLE 就是广义最小二乘估计

$$
\hat{\boldsymbol\beta}^{(k)}
=\left({D^{(k)}}^T{\Sigma^{(k)}}^{-1}D^{(k)}\right)^{-1}
{D^{(k)}}^T{\Sigma^{(k)}}^{-1}X^{(k)},
\qquad k=1,\ldots,K.
\tag{15.4}
$$

记

$$
V_k=\left({D^{(k)}}^T{\Sigma^{(k)}}^{-1}D^{(k)}\right)^{-1}.
$$

$V_k$ 只由设计和相关结构决定，不依赖 $\boldsymbol\beta$。

### 15.3.2 定理 15.1

**定理 15.1.** 在上述模型下，$\hat{\boldsymbol\beta}^{(1)},\ldots,\hat{\boldsymbol\beta}^{(K)}$ 服从 (15.1) 的多元正态联合分布，其中

$$
\mathcal I^{-1}(k,\boldsymbol\beta)
=\operatorname{Var}\!\left(\hat{\boldsymbol\beta}^{(k)}\right)
=\sigma^2\left({D^{(k)}}^T{\Sigma^{(k)}}^{-1}D^{(k)}\right)^{-1}
=\sigma^2V_k.
\tag{15.5}
$$

特别地，对 $k_1\le k_2$，

$$
\operatorname{Cov}\!\left(\hat{\boldsymbol\beta}^{(k_1)},\hat{\boldsymbol\beta}^{(k_2)}\right)
=\operatorname{Var}\!\left(\hat{\boldsymbol\beta}^{(k_2)}\right).
$$

**证明主线**（原书 §15.3）：

1. 每个 $\hat{\boldsymbol\beta}^{(k)}$ 都是 $X^{(K)}$ 的线性函数，所以联合分布是多元正态。
2. 每个 $\hat{\boldsymbol\beta}^{(k)}$ 的边际分布是已知的 GLS 分布，剩下只需算协方差。
3. 对 $k_1<k_2$，早期数据是后期数据的子集，因此存在 $n_{k_2}\times p$ 矩阵 $A$，使
   $$
   \hat{\boldsymbol\beta}^{(k_1)}=A^TX^{(k_2)}.
   $$
4. 由于 $\hat{\boldsymbol\beta}^{(k_1)}$ 无偏，
   $$
   E(A^TX^{(k_2)})=A^TD^{(k_2)}\boldsymbol\beta=\boldsymbol\beta
   \quad\text{对所有 }\boldsymbol\beta,
   $$
   所以 $A^TD^{(k_2)}=I_p$。
5. 于是
   $$
   \begin{aligned}
   \operatorname{Cov}\!\left(\hat{\boldsymbol\beta}^{(k_1)},\hat{\boldsymbol\beta}^{(k_2)}\right)
   &=\operatorname{Cov}\!\left(A^TX^{(k_2)},\ V_{k_2}{D^{(k_2)}}^T{\Sigma^{(k_2)}}^{-1}X^{(k_2)}\right)\\
   &=A^T\operatorname{Var}(X^{(k_2)}){\Sigma^{(k_2)}}^{-1}D^{(k_2)}V_{k_2}\\
   &=A^TD^{(k_2)}V_{k_2}\sigma^2\\
   &=\sigma^2V_{k_2}
   =\operatorname{Var}\!\left(\hat{\boldsymbol\beta}^{(k_2)}\right).
   \end{aligned}
   $$
   证毕。$\square$

**教学补充（为什么一定要 GLS）**：证明的枢纽是 $A^TD^{(k_2)}=I_p$，而这一步只对**广义**最小二乘估计成立。普通最小二乘估计是 $(D^TD)^{-1}D^TX$，它不满足这个正交性，协方差等式随之失效。这不是技术细节，而是「标准分布为什么常见、又什么时候不常见」的分水岭。

### 15.3.3 从向量到标量检验

对 $H_0:c^T\beta=\gamma$，第 $k$ 次分析的标准化统计量是

$$
Z_k=\left(c^T\hat{\boldsymbol\beta}^{(k)}-\gamma\right)\sqrt{\mathcal I_k},
\qquad
\mathcal I_k=\left(\sigma^2c^TV_kc\right)^{-1}.
\tag{15.6}
$$

定理 15.1 保证 $(Z_1,\ldots,Z_K)$ 服从 (15.3)。因此第 2–14 章的任何成组序贯程序都可以直接使用，不需要重新推导边界。

**可估计性的三种情形**：

| 情形 | 条件 | 处理 |
|---|---|---|
| 完整可估计 | $\beta$ 在每次分析都可估计 | 直接用 (15.4)–(15.6) |
| 部分可估计 | 早期 $\beta$ 不可估计，但 $c^T\beta$ 可估计 | $V_k$ 用广义逆；$c^T\hat\beta^{(k)}$ 与 $Z_k$ 仍唯一 |
| 不可估计 | 连 $c^T\beta$ 都不可估计 | 该分析点不能提供该对比的信息；需要改变设计或推迟分析 |

纵向研究是第二种情形的典型：早期分析时，尚未入组的受试者的随机效应无法估计，但治疗组与对照组的**平均差异** $c^T\beta$ 仍可估计。原书 §3.3.4 给了例子。

**易错点**：广义逆不是「随便求个逆」。它要求 $c^T\beta$ 可估计；如果连对比都不可估计，$Z_k$ 没有定义，不能靠数值技巧硬算。

---

## 15.4 方差未知：成组序贯 t 检验

### 15.4.1 $s_k^2$ 与 $T_k$

设同样的模型，但 $\sigma^2$ 未知。若 $n_k>p$，第 $k$ 次分析的残差方差估计为

$$
s_k^2
=\frac{(X^{(k)}-D^{(k)}\hat{\boldsymbol\beta}^{(k)})^T{\Sigma^{(k)}}^{-1}(X^{(k)}-D^{(k)}\hat{\boldsymbol\beta}^{(k)})}{n_k-p}.
\tag{15.8}
$$

边际上，

$$
s_k^2\sim\frac{\sigma^2\chi^2_{n_k-p}}{n_k-p}.
$$

检验 $H_0:c^T\beta=\gamma$ 的 t 统计量是

$$
T_k=\frac{c^T\hat{\boldsymbol\beta}^{(k)}-\gamma}{\sqrt{c^TV_kc\,s_k^2}}.
\tag{15.9}
$$

在 $H_0$ 下，边际上 $T_k\sim t_{n_k-p}$。

### 15.4.2 为什么 $T_1,\ldots,T_K$ 不是马尔可夫

$Z_k$ 只依赖一个「累积得分」，而 $T_k$ 把累积得分与**累积方差估计**混在一起：

$$
T_k=\frac{\text{累积信号}}{\sqrt{\text{累积方差估计}}}.
$$

知道 $T_k$ 的数值，并不能反推出分子和分母各是多少；而下一步的 $T_{k+1}$ 同时依赖分子、分母以及新增数据。两个不同的状态 $(c^T\hat\beta^{(k)},s_k^2)$ 可能给出相同的 $T_k$，却有不同的预测分布。因此 $T_k$ 单独不构成马尔可夫状态。

**但成对序列是马尔可夫的：**

$$
\left\{\left(c^T\hat{\boldsymbol\beta}^{(k)},\ s_k^2\right);\ k=1,\ldots,K\right\}.
$$

这就是定理 15.2 的内容。

### 15.4.3 定理 15.2

**定理 15.2.** 在正态线性模型下，若 $\beta$ 可由 $X^{(1)}$ 估计，则成对序列 $\{(c^T\hat\beta^{(k)},s_k^2)\}$ 是马尔可夫的，且

$$
c^T\hat{\boldsymbol\beta}^{(1)}\sim N(c^T\beta,\ c^TV_1c\,\sigma^2),
\qquad
s_1^2\sim\frac{\sigma^2\chi^2_{n_1-p}}{n_1-p}.
$$

对 $k=1,\ldots,K-1$，给定 $(c^T\hat\beta^{(k)},s_k^2)$，

$$
\begin{aligned}
c^T\hat{\boldsymbol\beta}^{(k+1)}
\mid c^T\hat{\boldsymbol\beta}^{(k)},s_k^2
&\ \sim\ N\!\left(\mu_{k+1\mid k},\ \sigma^2_{k+1\mid k}\right),\\
\mu_{k+1\mid k}
&=c^T\beta+\frac{c^TV_{k+1}c}{c^TV_kc}\,c^T(\hat{\boldsymbol\beta}^{(k)}-\beta),\\
\sigma^2_{k+1\mid k}
&=c^TV_{k+1}c\,\sigma^2-\frac{(c^TV_{k+1}c)^2}{c^TV_kc}\,\sigma^2.
\end{aligned}
\tag{15.10a}
$$

并且

$$
\begin{aligned}
(n_{k+1}-p)s_{k+1}^2
\mid c^T\hat{\boldsymbol\beta}^{(k+1)},c^T\hat{\boldsymbol\beta}^{(k)},s_k^2
\sim\ &
(n_k-p)s_k^2\\
&+\frac{\{c^T(\hat{\boldsymbol\beta}^{(k+1)}-\hat{\boldsymbol\beta}^{(k)})\}^2}
{c^T(V_k-V_{k+1})c}
+\sigma^2\chi^2_{n_{k+1}-n_k-1},
\end{aligned}
\tag{15.10b}
$$

前提是 $c^T(\hat\beta^{(k+1)}-\hat\beta^{(k)})$ 非退化。若 $c^T\beta$ 不能由新增观测估计，则 $c^T\hat\beta^{(k+1)}=c^T\hat\beta^{(k)}$，且

$$
(n_{k+1}-p)s_{k+1}^2
\mid c^T\hat{\boldsymbol\beta}^{(k+1)},c^T\hat{\boldsymbol\beta}^{(k)},s_k^2
\sim
(n_k-p)s_k^2+\sigma^2\chi^2_{n_{k+1}-n_k}.
\tag{15.10c}
$$

**逐项解释**：

- 条件均值是「把早期估计向后期信息投影」：系数 $c^TV_{k+1}c/(c^TV_kc)\in(0,1)$，后期方差更小，所以条件均值把早期估计往 $\beta$ 的方向收缩。
- 条件方差是「后期方差减去被早期信息解释的部分」：
  $$
  \sigma^2c^TV_{k+1}c\left(1-\frac{c^TV_{k+1}c}{c^TV_kc}\right).
  $$
  因为 $c^TV_{k+1}c<c^TV_kc$，括号为正。
- (15.10b) 是方差分析的递推：旧残差平方和 + 新对比解释的平方和 + 新自由度上的 $\chi^2$。
- 自由度核对：
  $$
  (n_k-p)+1+(n_{k+1}-n_k-1)=n_{k+1}-p.
  $$
  若新增观测不能估计 $c^T\beta$，则少掉「1」，变成 $n_{k+1}-n_k$，仍然配平。

**关键结论**：在 $H_0$ 下，$\sigma^2$ 同时出现在 $c^T\hat\beta^{(k)}$ 的方差和 $s_k^2$ 的分布中，二者相消，所以 $\{T_k\}$ 的分布**与 $\sigma^2$ 无关**。计算原假设下的性质时可以令 $\sigma^2=1$。注意：算功效时 $\sigma^2$ 不会消掉，必须指定。

### 15.4.4 精确计算怎么做

由定理 15.2，状态是二维的 $(c^T\hat\beta^{(k)},s_k^2)$。第 31.6.2 节用嵌套数值积分沿这二维状态递推：外层对 $c^T\hat\beta$ 积分，内层对 $s^2$ 积分。由于 $K$ 通常不超过 10，二维网格加递归可以承受。

**教学补充**：本讲的 R 脚本没有实现嵌套积分，而是用 $2\times10^6$ 条路径的模拟核对表 15.1 的若干格。模拟的标准误约 $0.0002$，足以区分 $0.050$ 与 $0.056$，但不足以复现表中第三位小数。讲义中凡标「模拟」的数字都按此口径报告。

---

## 15.5 示例：精确的单样本成组序贯 t 检验

### 15.5.1 单样本特例

设 $X_1,X_2,\ldots$ 独立同分布 $N(\mu,\sigma^2)$，检验 $H_0:\mu=\mu_0$。取 $c^T\beta=\mu$、$\gamma=\mu_0$，则

$$
c^T\hat{\boldsymbol\beta}^{(k)}=\bar X^{(k)}=\frac1{n_k}\sum_{i=1}^{n_k}X_i,
\qquad
s_k^2=\frac1{n_k-1}\sum_{i=1}^{n_k}(X_i-\bar X^{(k)})^2,
$$

且 $c^TV_kc=n_k^{-1}$。于是 (15.9) 变成通常的单样本 t 统计量：

$$
T_k=\frac{\bar X^{(k)}-\mu_0}{\sqrt{s_k^2/n_k}}.
\tag{15.11}
$$

设每新增 $m$ 个观测做一次分析，$n_k=mk$。双侧检验在第 $k$ 阶段拒绝 $H_0$ 的条件是

$$
|T_k|\ge t_{mk-1,\,1-\Phi(d_k)}.
\tag{15.12}
$$

这里 $t_{\nu,q}$ 是自由度为 $\nu$ 的 t 分布的**上 $q$ 分位点**，$\Phi$ 是标准正态分布函数。常数序列 $d_1,\ldots,d_K$ 就是 Z 尺度上的边界。

**为什么用 $1-\Phi(d_k)$ 而不是 $\alpha/2$？** 因为 $d_k$ 是 Z 尺度上的临界值；把它映射到 t 尺度时，要求尾概率相同：

$$
\Pr(T_k\ge t_{\nu,1-\Phi(d_k)})=1-\Phi(d_k)=\Pr(Z\ge d_k).
$$

所以 $d_k$ 控制的是「名义尾概率」，而 $t$ 临界值随自由度变化。$d_k$ 在每个阶段固定时，$|T_k|$ 的临界值会随 $m k-1$ 增大而**下降**。

### 15.5.2 Pocock 型与 OBF 型

- **Pocock 型**：每个阶段用相同的 $d_k$：
  $$
  d_k=Z_P(K,m,\alpha),\qquad k=1,\ldots,K.
  $$
- **OBF 型**：边界按 $\sqrt{K/k}$ 递减：
  $$
  d_k=Z_B(K,m,\alpha)\sqrt{K/k},\qquad k=1,\ldots,K.
  $$

$Z_P(K,m,\alpha)$ 与 $Z_B(K,m,\alpha)$ 通过定理 15.2 的精确分布求得，使总 Ⅰ 类错误**恰好**为 $\alpha$。

**与近似检验的关系**：第 4.6 节的近似检验把 $d_k$ 直接取成第 2 章的已知方差常数 $C_P(K,\alpha)$ 或 $C_B(K,\alpha)\sqrt{K/k}$。因为忽略了 t 的厚尾，近似检验的实际 Ⅰ 类错误会略高于 $\alpha$。

### 15.5.3 表 15.1 的结构

表 15.1 给出 $\alpha=0.05$ 时 $Z_P$ 与 $Z_B$ 的取值，$K=1,\ldots,10$，$m=1,2,3,5,10,\infty$。三个特殊位置必须理解：

| 位置 | 含义 | 结果 |
|---|---|---|
| $K=1$ | 固定样本双侧 t 检验 | $Z_P=Z_B=z_{0.025}=1.960$ |
| $m=1$ | 第一阶段不做分析（$s_1^2$ 无定义） | 该列从 $K=2$ 起才有值；$K=2$ 退化为一次分析，$Z_P=Z_B=1.960$ |
| 极限 | 方差已知的极限（$m\to\infty$） | $Z_P\to C_P(K,\alpha)$，$Z_B\to C_B(K,\alpha)$ |

**表 15.1（上）：Pocock 型 $Z_P(K,m,0.05)$**

| $K$ | $m=1$ | $m=2$ | $m=3$ | $m=5$ | $m=10$ | $m=\infty$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | — | 1.960 | 1.960 | 1.960 | 1.960 | 1.960 |
| 2 | 1.960 | 2.220 | 2.210 | 2.198 | 2.188 | 2.178 |
| 3 | 2.203 | 2.344 | 2.329 | 2.315 | 2.303 | 2.289 |
| 4 | 2.323 | 2.418 | 2.404 | 2.389 | 2.376 | 2.361 |
| 5 | 2.400 | 2.472 | 2.457 | 2.442 | 2.428 | 2.413 |
| 6 | 2.455 | 2.512 | 2.498 | 2.482 | 2.468 | 2.453 |
| 7 | 2.495 | 2.543 | 2.530 | 2.514 | 2.500 | 2.485 |
| 8 | 2.532 | 2.570 | 2.556 | 2.541 | 2.527 | 2.512 |
| 9 | 2.558 | 2.591 | 2.579 | 2.563 | 2.550 | 2.535 |
| 10 | 2.582 | 2.611 | 2.598 | 2.583 | 2.569 | 2.555 |

**表 15.1（下）：O'Brien–Fleming 型 $Z_B(K,m,0.05)$**

| $K$ | $m=1$ | $m=2$ | $m=3$ | $m=5$ | $m=10$ | $m=\infty$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | — | 1.960 | 1.960 | 1.960 | 1.960 | 1.960 |
| 2 | 1.960 | 1.995 | 1.993 | 1.989 | 1.984 | 1.977 |
| 3 | 2.047 | 2.034 | 2.027 | 2.019 | 2.012 | 2.004 |
| 4 | 2.077 | 2.058 | 2.050 | 2.041 | 2.033 | 2.024 |
| 5 | 2.097 | 2.075 | 2.065 | 2.056 | 2.048 | 2.040 |
| 6 | 2.112 | 2.084 | 2.077 | 2.068 | 2.061 | 2.053 |
| 7 | 2.117 | 2.094 | 2.088 | 2.078 | 2.071 | 2.063 |
| 8 | 2.128 | 2.100 | 2.096 | 2.086 | 2.079 | 2.072 |
| 9 | 2.133 | 2.105 | 2.102 | 2.093 | 2.087 | 2.080 |
| 10 | 2.138 | 2.109 | 2.108 | 2.099 | 2.093 | 2.087 |

**读表要点**：

- 同一 $K$ 下，$m$ 越小，$Z_P$ 越大（t 尾部越厚，边界要更保守）。
- $Z_B$ 对 $m$ 的敏感度低得多，因为 OBF 早期边界本来就很保守。
- $m=1$ 列不是「每组 1 人」的普通设计，而是「第一阶段不做分析」；$K$ 的实际分析次数少一次。
- 表中数值来自 Jennison & Turnbull (1991b, Table 1)；本讲用模拟抽查了 6 个格子（见复现记录）。

### 交互演示：图 15.3　精确 Pocock 边界与近似边界

下图把 $d_k$ 映射到 $|T_k|$ 的临界值。精确边界（$Z_P$）产生的临界值更大；近似边界（$C_P$）产生的临界值更小，因而实际 Ⅰ 类错误更高。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 15.3　精确 t 临界值 vs 近似临界值</p>
    <p class="viz-sub">Pocock 型双侧检验，$\alpha=0.05$；精确边界 $Z_P(K,m,0.05)$ 与近似边界 $C_P(K,0.05)$。数据取自表 15.1 与表 2.1，临界值由 t 分位数计算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f153-k">分析次数 <span class="math">K</span></label>
        <select id="f153-k">
          <option>2</option><option>3</option><option selected>5</option>
          <option>6</option><option>8</option><option>10</option>
        </select>
      </div>
      <div class="ctl">
        <label for="f153-m">每组人数 <span class="math">m</span></label>
        <select id="f153-m">
          <option selected>3</option><option>5</option><option>10</option>
        </select>
      </div>
    </div>
    <div id="f153"></div>
    <div class="viz-readout" id="f153-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>精确 t 边界</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>近似边界</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f153");
    var kSel = document.getElementById("f153-k");
    var mSel = document.getElementById("f153-m");
    var ro = document.getElementById("f153-readout");
    if (!host || !window.Sequential || !kSel) return;
    var S = window.Sequential;
    var ZP = {
      2: {3: 2.210, 5: 2.198, 10: 2.188},
      3: {3: 2.329, 5: 2.315, 10: 2.303},
      5: {3: 2.457, 5: 2.442, 10: 2.428},
      6: {3: 2.498, 5: 2.482, 10: 2.468},
      8: {3: 2.556, 5: 2.541, 10: 2.527},
      10: {3: 2.598, 5: 2.583, 10: 2.569}
    };
    var CP = {2: 2.178, 3: 2.289, 5: 2.413, 6: 2.453, 8: 2.512, 10: 2.555};
    function draw() {
      var K = +kSel.value, m = +mSel.value;
      var dExact = ZP[K][m], dApprox = CP[K];
      var exact = [], approx = [];
      for (var k = 1; k <= K; k++) {
        var df = m * k - 1;
        exact.push([k, S.qt(S.pnorm(dExact), df)]);
        approx.push([k, S.qt(S.pnorm(dApprox), df)]);
      }
      var all = exact.concat(approx);
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 18, right: 24, bottom: 46, left: 56 },
        xDomain: [0.7, K + 0.3], yDomain: [0, Math.max.apply(null, all.map(function (p) { return p[1]; })) * 1.08],
        xTicks: K, xTickValues: exact.map(function (p) { return p[0]; }),
        xFormat: function (v) { return String(Math.round(v)); },
        xLabel: "分析阶段 k", yLabel: "|T_k| 临界值"
      });
      chart.setScales([1, K], [0, 1]).axes();
      chart.line(exact, { color: "var(--series-1)", width: 2.4 });
      chart.line(approx, { color: "var(--series-2)", width: 2.4, dash: "6 4" });
      exact.forEach(function (p) { chart.dots([p], { color: "var(--series-1)", r: 3.2 }); });
      approx.forEach(function (p) { chart.dots([p], { color: "var(--series-2)", r: 3.2 }); });
      var tail = 1 - S.pnorm(dExact);
      ro.textContent = "K=" + K + ", m=" + m + "：精确 d=" + dExact.toFixed(3) +
        "（单侧尾概率 " + tail.toFixed(4) + "），近似 d=" + dApprox.toFixed(3) +
        "；第 1 期临界值 " + exact[0][1].toFixed(2) + " vs " + approx[0][1].toFixed(2) +
        "，第 " + K + " 期 " + exact[K - 1][1].toFixed(2) + " vs " + approx[K - 1][1].toFixed(2) + "。";
    }
    kSel.addEventListener("change", draw);
    mSel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：两条线都随阶段下降，因为自由度 $mk-1$ 增大，t 分布趋近正态。精确线始终在近似线之上；差距在早期最大（t 尾部最厚），在后期缩小。这个差距就是近似检验「多花掉的 Ⅰ 类错误」的来源。

### 交互演示：图 15.4　常数随 $m$ 收敛到已知方差极限

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 15.4　$Z_P$ 与 $Z_B$ 随每组人数 $m$ 的变化</p>
    <p class="viz-sub">$m=2,3,5,10$ 取自表 15.1，最右端为 $m\to\infty$ 的已知方差极限 $C_P/C_B$。数据为原书表 15.1。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f154-k">分析次数 <span class="math">K</span></label>
        <select id="f154-k">
          <option>3</option><option selected>5</option><option>10</option>
        </select>
      </div>
    </div>
    <div id="f154"></div>
    <div class="viz-readout" id="f154-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Pocock $Z_P$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>OBF $Z_B$</span>
      <span class="item"><span class="swatch" style="background:var(--muted)"></span>极限</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f154");
    var kSel = document.getElementById("f154-k");
    var ro = document.getElementById("f154-readout");
    if (!host || !window.Sequential || !kSel) return;
    var S = window.Sequential;
    var data = {
      3: {zp: [2.344, 2.329, 2.315, 2.303, 2.289], zb: [2.034, 2.027, 2.019, 2.012, 2.004],
          cp: 2.289, cb: 2.004},
      5: {zp: [2.472, 2.457, 2.442, 2.428, 2.413], zb: [2.075, 2.065, 2.056, 2.048, 2.040],
          cp: 2.413, cb: 2.040},
      10: {zp: [2.611, 2.598, 2.583, 2.569, 2.555], zb: [2.109, 2.108, 2.099, 2.093, 2.087],
           cp: 2.555, cb: 2.087}
    };
    function draw() {
      var K = +kSel.value, d = data[K];
      var pos = [1, 2, 3, 4, 5];
      var zp = d.zp.map(function (v, i) { return [pos[i], v]; });
      var zb = d.zb.map(function (v, i) { return [pos[i], v]; });
      var chart = new S.Chart(host, {
        height: 330,
        margin: { top: 18, right: 28, bottom: 46, left: 56 },
        xDomain: [0.7, 5.3], yDomain: [1.95, Math.max(d.zp[0], d.zb[0]) + 0.10],
        xTickValues: pos, xFormat: function (v) {
          return ["2", "3", "5", "10", "∞"][Math.round(v) - 1];
        },
        xLabel: "每组人数 m（最右为极限）", yLabel: "边界常数"
      });
      chart.setScales([1, 5], [1.95, 2.7]).axes();
      chart.line(zp, { color: "var(--series-1)", width: 2.2 });
      chart.line(zb, { color: "var(--series-2)", width: 2.2 });
      chart.hline(d.cp, { color: "var(--muted)", dash: "5 4" });
      chart.hline(d.cb, { color: "var(--muted)", dash: "5 4" });
      zp.forEach(function (p) { chart.dots([p], { color: "var(--series-1)", r: 3 }); });
      zb.forEach(function (p) { chart.dots([p], { color: "var(--series-2)", r: 3 }); });
      ro.textContent = "K=" + K + "：Z_P 从 " + d.zp[0].toFixed(3) + " 降到 " +
        d.cp.toFixed(3) + "；Z_B 从 " + d.zb[0].toFixed(3) + " 降到 " +
        d.cb.toFixed(3) + "。m 增大时两者都趋近已知方差常数。";
    }
    kSel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：$Z_P$ 对 $m$ 更敏感，因为 Pocock 型早期边界本来就低，t 厚尾的影响更明显；$Z_B$ 的早期边界高，t 修正相对小。两条线都单调下降到极限，验证了「方差已知是 $m\to\infty$ 的极限」。

### 15.5.4 书中的例子：$K=5$，$m=3$

取 $\alpha=0.05$，$K=5$，每组 3 人。Pocock 型精确常数

$$
Z_P(5,3,0.05)=2.457.
$$

因为

$$
\Phi(2.457)=0.993,
$$

单侧名义尾概率为 $1-0.993=0.007$，双侧为 $0.014$。第 $k$ 期的临界值是

$$
t_{3k-1,\,0.993}.
$$

逐期计算：

| 阶段 $k$ | 自由度 $3k-1$ | 精确临界值 | 近似临界值（$C_P=2.413$） |
|---:|---:|---:|---:|
| 1 | 2 | 8.36 | 7.86 |
| 2 | 5 | 3.70 | 3.58 |
| 3 | 8 | 3.13 | 3.05 |
| 4 | 11 | 2.92 | 2.85 |
| 5 | 14 | 2.81 | 2.74（书 2.75） |

精确检验的总 Ⅰ 类错误为 $0.05$。近似检验用 $C_P(5,0.05)=2.413$，临界值更小，实际 Ⅰ 类错误为

$$
0.056
$$

（原书 §15.5；本讲 $2\times10^6$ 次模拟得 $0.0561$）。

**教学补充**：0.056 不算离谱，但它是**系统性**的：每组人数越少，t 尾部越厚，近似越保守不足。若 $m=10$，精确与近似的差距会缩小；若 $m\to\infty$，两者重合。这就是表 15.1 最后一列的意义。

### 15.5.5 t 版重复置信区间

用 (15.11) 的 $T_k$，可以构造 $(1-\alpha)$ 水平的重复置信区间：

$$
\left(
\bar X^{(k)}-c_k(\alpha)\sqrt{s_k^2/n_k},
\ \
\bar X^{(k)}+c_k(\alpha)\sqrt{s_k^2/n_k}
\right),
\qquad
c_k(\alpha)=t_{mk-1,\,1-\Phi(d_k)}.
\tag{15.13}
$$

这与第 10 章的 RCI 结构相同，只是把正态分位数换成了 t 分位数。同时覆盖概率由 $\{T_k\}$ 的精确联合分布保证。

**数值例子（教学构造）**：$K=5$，$m=3$，$d=2.457$，观测到

$$
\bar X=(0.40,0.45,0.50,0.52,0.55),\qquad
s^2=(1.20,1.10,1.00,1.00,1.00).
$$

R 计算的区间为：

| 阶段 | $c_k$ | RCI 下限 | RCI 上限 |
|---:|---:|---:|---:|
| 1 | 8.359 | −4.887 | 5.687 |
| 2 | 3.699 | −1.134 | 2.034 |
| 3 | 3.130 | −0.543 | 1.543 |
| 4 | 2.917 | −0.322 | 1.362 |
| 5 | 2.806 | −0.175 | 1.275 |

最终阶段的**朴素** 95% 区间是 $(-0.004,1.104)$，刚好排除 0；而序贯 RCI 是 $(-0.175,1.275)$，包含 0。差别来自 $2.806$ 与 $2.145$ 的临界值差。这不是「序贯区间太宽」，而是「你看了五次，必须为五次看付出代价」。

---

## 15.6 一般参数模型：广义线性模型

### 15.6.1 得分与信息

设 $X_i$ 独立，密度/概率函数为 $f_i(x_i;\boldsymbol\beta)$。定义单个观测的有效得分与 Fisher 信息：

$$
U_i(X_i;\boldsymbol\beta)=\frac{\partial}{\partial\boldsymbol\beta}\log f_i(X_i;\boldsymbol\beta),
\qquad
\mathcal I_i(\boldsymbol\beta)=E\!\left[-\frac{\partial}{\partial\boldsymbol\beta}U_i^T(X_i;\boldsymbol\beta)\right].
$$

第 $k$ 次分析的累积得分与信息是

$$
U(k,\boldsymbol\beta)=\sum_{i=1}^{n_k}U_i(X_i;\boldsymbol\beta),
\qquad
\mathcal I(k,\boldsymbol\beta)=\sum_{i=1}^{n_k}\mathcal I_i(\boldsymbol\beta).
$$

### 15.6.2 固定样本渐近理论回顾

在正则条件下：

$$
E\{U_i(X_i;\boldsymbol\beta)\}=0,
\qquad
\mathcal I_i(\boldsymbol\beta)=\operatorname{Var}\{U_i(X_i;\boldsymbol\beta)\}.
\tag{15.14}
$$

MLE 满足

$$
U(k,\hat{\boldsymbol\beta}^{(k)})=0.
\tag{15.15}
$$

对 $U(k,\boldsymbol\beta)$ 做 Taylor 展开：

$$
n^{-1/2}U^j(k,\boldsymbol\beta)
=n^{-1}\sum_{i=1}^{n_k}\left(-\frac{\partial}{\partial\boldsymbol\beta}U_i^j(X_i;\boldsymbol\beta_{jk}^*)\right)^T
n^{1/2}(\hat{\boldsymbol\beta}^{(k)}-\boldsymbol\beta),
\tag{15.16}
$$

其中 $\beta_{jk}^*$ 位于 $\beta$ 与 $\hat\beta^{(k)}$ 之间。弱大数定律给出

$$
n^{-1}\sum_{i=1}^{n_k}-\frac{\partial}{\partial\boldsymbol\beta}U_i^T(X_i;\boldsymbol\beta)
\xrightarrow{P}\bar{\mathcal I}(k,\boldsymbol\beta),
\tag{15.17}
$$

多元中心极限定理给出

$$
n^{-1/2}U(k,\boldsymbol\beta)\xrightarrow{\mathcal D}N(0,\bar{\mathcal I}(k,\boldsymbol\beta)).
\tag{15.18}
$$

于是

$$
n^{1/2}(\hat{\boldsymbol\beta}^{(k)}-\boldsymbol\beta)
\xrightarrow{\mathcal D}N(0,\bar{\mathcal I}^{-1}(k,\boldsymbol\beta)).
\tag{15.19}
$$

**关键设计条件**：任一单个观测贡献的信息占总信息的比例，必须随 $n$ 增大趋于零。否则中心极限定理不成立（少数观测主导一切），标准渐近理论失效。这就是「不能有超级杠杆点」的数学版本。

### 15.6.3 定理 15.3

**定理 15.3.** 在定理所述正则条件下，

$$
n^{1/2}(\hat{\boldsymbol\beta}^{(k)}-\boldsymbol\beta)
\xrightarrow{\mathcal D}N(0,\bar{\mathcal I}^{-1}(k,\boldsymbol\beta)),
\qquad k=1,\ldots,K,
$$

且对 $k_1\le k_2$，

$$
\operatorname{Cov}_A\!\left(n^{1/2}\hat{\boldsymbol\beta}^{(k_1)},n^{1/2}\hat{\boldsymbol\beta}^{(k_2)}\right)
=\operatorname{Var}_A\!\left(n^{1/2}\hat{\boldsymbol\beta}^{(k_2)}\right).
\tag{15.20}
$$

**证明思路**：得分增量

$$
n^{-1/2}U(1,\boldsymbol\beta),\quad
n^{-1/2}\{U(k,\boldsymbol\beta)-U(k-1,\boldsymbol\beta)\},\ k=2,\ldots,K
$$

依赖互不相同的独立观测，因此相互独立；由 (15.18)，它们渐近独立正态，方差为 $\bar{\mathcal I}(1,\beta)$ 与 $\bar{\mathcal I}(k,\beta)-\bar{\mathcal I}(k-1,\beta)$。所以得分过程具有独立增量。再用 Taylor 展开 (15.16)、相合性与 $\bar{\mathcal I}(k,\beta)$ 的一致连续性，把 $n^{1/2}(\hat\beta^{(k)}-\beta)$ 替换成 $\bar{\mathcal I}^{-1}(k,\beta)n^{-1/2}U(k,\beta)$，即得结论。

### 15.6.4 从渐近分布到成组序贯检验

由 (15.20)，可以像正态情形一样构造检验。对 $H_0:c^T\beta=\gamma$，定义

$$
S_k=\mathcal I_k\,n^{1/2}(c^T\hat{\boldsymbol\beta}^{(k)}-\gamma),
\qquad
\mathcal I_k=\left(c^T\bar{\mathcal I}^{-1}(k,\boldsymbol\beta)c\right)^{-1},
$$

则 $(S_1,\ldots,S_K)$ 渐近多元正态、具有独立增量。在一列**毗邻备择** $\beta^n$ 下，若

$$
n^{1/2}(c^T\beta^n-\gamma)\to\theta,
$$

则

$$
S_k\xrightarrow{\mathcal D}N(\theta\mathcal I_k,\mathcal I_k),
\qquad
Z_k=\frac{S_k}{\sqrt{\mathcal I_k}}\xrightarrow{\mathcal D}N(\theta\sqrt{\mathcal I_k},1),
$$

且

$$
\operatorname{Cov}_A(Z_{k_1},Z_{k_2})=\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}.
$$

这正是典范联合分布 (3.1)。**所以第 2–14 章的边界可以原样使用。**

**有限样本做法**：用相合估计 $\widehat{\operatorname{Var}}(c^T\hat\beta^{(k)})$ 代替 $\mathcal I_k^{-1}$，得到

$$
Z_k=\frac{c^T\hat{\boldsymbol\beta}^{(k)}-\gamma}
{\sqrt{\widehat{\operatorname{Var}}(c^T\hat{\boldsymbol\beta}^{(k)})}},
\tag{15.21}
$$

近似多元正态。记

$$
v_k=\widehat{\operatorname{Var}}\!\left(c^T\hat{\boldsymbol\beta}^{(k)}\right),
$$

则

$$
\widehat{\operatorname{Cov}}(Z_{k_1},Z_{k_2})
=\sqrt{\frac{v_{k_2}}{v_{k_1}}},
\qquad k_1\le k_2.
$$

也可以直接用得分形式

$$
\tilde S_k=\left\{\widehat{\operatorname{Var}}(c^T\hat{\boldsymbol\beta}^{(k)})\right\}^{-1}
(c^T\hat{\boldsymbol\beta}^{(k)}-\gamma),
\tag{15.22}
$$

它近似正态、具有独立增量。

**实践含义**：你只需要软件给出的 MLE 和它的标准误，不需要手动重算 Fisher 信息。这是 §15.6 最重要的可操作结论。

### 15.6.5 哪些情形会失效

| 情形 | 是否满足标准结构 | 原因 |
|---|---|---|
| 正态线性模型 GLS | 是（精确） | 定理 15.1 |
| 正态线性模型 OLS（非 GLS） | 否 | 不满足 $A^TD=I$ 的正交性 |
| GLM 的 MLE | 是（渐近） | 定理 15.3 |
| 分层 $2\times2$ 的 Mantel–Haenszel | 有条件 | 数据累积方式必须特定；否则协方差结构不同 |
| 线性秩统计量 | 否 | Lee & DeMets (1992) |
| 多维 Hodges–Lehmann | 否 | Su & Lachin (1992) |
| 独立性估计方程 | 否 | Wei, Su & Lachin (1990) |
| 生存数据的修正 Wilcoxon | 否（增量可相关） | Slud & Wei (1982) |
| 复发事件的某些稳健得分 | 否 | Cook & Lawless (1996); Jiang (1999) |
| 生存+纵向联合模型的条件得分 | 否 | Burdon, Hampson & Jennison (2022) |

**教学补充**：这张表不是「黑名单」，而是「使用前检查清单」。遇到表中「否」的情形，不能直接套用第 2–14 章的边界；需要重新推导联合分布，或改用不依赖该结构的方法。

---

## 15.7 参考文献与注释

原书 §15.7 按主题梳理了本章理论的扩展与反例。读这一节时，建议按「支持标准结构」与「破坏标准结构」两列做笔记：

**支持标准结构的工作**：

- Jennison & Turnbull (1997a,b)：本章主线的来源；MLE 序列的一般分布理论。
- Tsiatis, Boucher & Kim (1995)：右删失参数生存模型。
- Scharfstein, Tsiatis & Robins (1997)：参数/半参数模型的得分独立增量结构；但把单次分析的渐近正态与有效性作为条件。
- Halperin et al. (1987)、Reboussin et al. (1992)、Wu & Lan (1992)：纵向/随机效应模型。
- Lee & DeMets (1991)、Gange & DeMets (1996)：线性混合效应与 GEE。
- Jennison & Turnbull (1991c)：分层 $2\times2$ 的 Mantel–Haenszel，在特定数据累积方式下满足 (15.1)。

**破坏标准结构的工作**：

- Armitage, Stratton & Worthington (1985)、Geary (1988)：普通 LSE，非 GLS。
- Lee & DeMets (1992)：线性秩统计量。
- Su & Lachin (1992)：多维 Hodges–Lehmann。
- Wei, Su & Lachin (1990)：独立性估计方程。
- Slud & Wei (1982)：修正 Wilcoxon 得分，患者陆续进入时增量相关。
- Lin (1991)：多生存终点线性秩统计量，只有极限权重与生存时间无关时才独立增量。
- Gu & Ying (1993)：Buckley–James 得分，联合分布不同于 (15.2)。
- Cook & Lawless (1996)、Jiang (1999)：复发事件稳健得分。
- Burdon, Hampson & Jennison (2022)：生存+纵向联合模型。

**作者观点**：这些反例并不否定成组序贯方法，而是否定「所有统计量都自动满足典范分布」的懒惰假设。方法的适用性取决于估计量是否建立在极大似然/有效得分之上。

---

## 案例：一个多中心连续结局试验的分布核验

> **教学构造，非原书数据。** 下面的试验规模、观测值与决策均为讲解构造，不对应任何真实试验。

某多中心试验，主要终点是 12 周时相对基线的变化，计划 $K=5$ 次分析，每组每次新增 $m=3$ 人（单样本示意图；两样本情形把 $T_k$ 换成两样本 t 即可）。双侧 $\alpha=0.05$，采用精确 Pocock 型 t 边界。独立审查委员会在五次分析中观察到：

| 阶段 | $n_k$ | $T_k$ | 精确临界值 | 近似临界值 | 决策 |
|---:|---:|---:|---:|---:|---|
| 1 | 3 | 1.20 | 8.36 | 7.86 | 继续 |
| 2 | 6 | 2.10 | 3.70 | 3.58 | 继续 |
| 3 | 9 | 2.40 | 3.13 | 3.05 | 继续 |
| 4 | 12 | 2.55 | 2.92 | 2.85 | 继续 |
| 5 | 15 | 2.60 | 2.81 | 2.74 | 不拒绝 $H_0$ |

这个例子说明三件事：

1. **精确边界与近似边界在后期很接近**（2.81 vs 2.74），但在早期差距大（8.36 vs 7.86）。如果试验可能在早期停止，必须用精确边界。
2. **第 5 期 $T_5=2.60$ 没有越过序贯边界 2.81**，但若用固定样本 t 临界值 2.145，它「已经显著」。这正是五次查看的代价：不能事后改用固定样本临界值来解释序贯数据。
3. **精确边界与近似边界的差距在早期最大**；若试验在第 1 期就有停止可能，用近似边界会明显高估 Ⅰ 类错误。

**同一组数据的区间报告**：在第 5 期，若 $\bar X^{(5)}=0.671$、$s_5^2=1.00$、$n_5=15$，则 $T_5=0.671\sqrt{15}=2.60$。用 (15.13)，

$$
c_5=t_{14,0.993}=2.806,
$$

序贯 RCI 为

$$
0.671\pm2.806\sqrt{1.00/15}=(-0.053,\ 1.396),
$$

包含 0。而同一组数据的朴素固定样本区间为

$$
0.671\pm2.145\sqrt{1.00/15}=(0.117,\ 1.225),
$$

排除 0。两个区间使用同一组 $\bar X$、$s^2$，差别只来自临界值：$2.806$ 对 $2.145$。序贯设计不拒绝 $H_0$，朴素区间却「显著」；这不是矛盾，而是「看了五次」必须付出的宽度代价。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 15.1　协方差等式的方向</div>
<p>设 $\operatorname{Var}(\hat\beta^{(1)})=4$、$\operatorname{Var}(\hat\beta^{(2)})=1$、$\operatorname{Cov}(\hat\beta^{(1)},\hat\beta^{(2)})=1$。这是否符合 (15.1)？若把协方差改成 4，是否符合？说明理由。</p>
<details><summary>展开答案</summary>
<div><p>符合。因为 $k_1=1<k_2=2$，(15.1) 要求 $\operatorname{Cov}=\operatorname{Var}(\hat\beta^{(2)})=1$。若协方差为 4，则它等于早期方差而不是后期方差，不符合 (15.1)；这样的序列不能直接套用典范联合分布。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.2　从方差到信息量</div>
<p>设 $c^T\hat\beta^{(k)}$ 的方差为 $0.25,0.125,0.0625$（$k=1,2,3$），且 $c^T\hat\beta^{(k)}$ 的观测值为 $0.2,0.3,0.35$。取 $\gamma=0$。求 $\mathcal I_k$、$S_k$、$Z_k$，并验证 $\operatorname{Corr}(Z_1,Z_2)=\sqrt{\mathcal I_1/\mathcal I_2}$。</p>
<details><summary>展开答案</summary>
<div><p>$\mathcal I_k=1/\operatorname{Var}$，所以 $\mathcal I=(4,8,16)$。$S_k=\mathcal I_k c^T\hat\beta^{(k)}$：$S=(0.8,2.4,5.6)$。$Z_k=S_k/\sqrt{\mathcal I_k}$：$Z=(0.4,0.849,1.4)$。相关：$\operatorname{Cov}(Z_1,Z_2)=\sqrt{\mathcal I_1/\mathcal I_2}=\sqrt{4/8}=0.707$，与 $\sqrt{\mathcal I_1/\mathcal I_2}$ 一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.3　独立增量</div>
<p>证明：对 $j<k$，$\operatorname{Cov}(S_j,S_k-S_{k-1})=0$。再说明为什么 $Z_j$ 与 $Z_k-Z_{k-1}$ 的协方差一般不为零。</p>
<details><summary>展开答案</summary>
<div><p>$\operatorname{Cov}(S_j,S_k-S_{k-1})=\operatorname{Cov}(S_j,S_k)-\operatorname{Cov}(S_j,S_{k-1})=\mathcal I_j-\mathcal I_j=0$。对 $Z$：$Z_k-Z_{k-1}=S_k/\sqrt{\mathcal I_k}-S_{k-1}/\sqrt{\mathcal I_{k-1}}$，系数随阶段变化，协方差为 $\mathcal I_j/\sqrt{\mathcal I_k}-\mathcal I_j/\sqrt{\mathcal I_{k-1}}$，一般不为零。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.4　定理 15.1 的关键一步</div>
<p>在定理 15.1 的证明中，为什么由 $E(A^TX^{(k_2)})=A^TD^{(k_2)}\beta=\beta$ 对**所有** $\beta$ 成立，可以推出 $A^TD^{(k_2)}=I_p$？</p>
<details><summary>展开答案</summary>
<div><p>把 $\beta$ 取遍 $\mathbb R^p$。若矩阵 $B=A^TD^{(k_2)}-I_p$ 非零，则存在某个 $\beta$ 使 $B\beta\ne0$，与 $B\beta=0$ 对所有 $\beta$ 成立矛盾。所以 $B=0$，即 $A^TD^{(k_2)}=I_p$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.5　可估计性与广义逆</div>
<p>某纵向研究早期只有对照组数据，治疗组尚未入组。此时整个 $\beta$（含治疗效应）不可估计，但「治疗与对照的平均差异」是否可估计？应该怎样处理 $V_k$？</p>
<details><summary>展开答案</summary>
<div><p>如果早期只有对照组，治疗效应没有数据支持，整个 $\beta$ 不可估计；但若模型中的时间趋势等可由对照组估计，且治疗对比在后期可估计，则 $c^T\beta$ 可能在早期仍不可估计。题目说「治疗与对照的平均差异」——在治疗组尚无数据时，这个对比**不可估计**，$Z_k$ 无定义。若早期有部分治疗组数据、只是随机效应不可估计，则 $c^T\beta$ 可估计，$V_k$ 用广义逆，$Z_k$ 仍唯一。关键判断：对比是否有数据支持，而不是软件是否返回了一个数。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.6　t 临界值</div>
<p>$K=5$、$m=3$、$d=2.457$。求第 1 期与第 5 期的 $|T_k|$ 临界值，并解释为什么第 1 期大得多。</p>
<details><summary>展开答案</summary>
<div><p>第 1 期自由度 $3-1=2$，临界值 $t_{2,0.993}=8.36$；第 5 期自由度 $15-1=14$，临界值 $t_{14,0.993}=2.81$。第 1 期只有 3 个观测，方差估计极不稳定，t 分布尾部很厚，所以同样的尾概率对应更大的临界值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.7　T 为什么不是马尔可夫</div>
<p>设 $n_k$ 相同，两个状态分别为 $(c^T\hat\beta^{(k)},s_k^2)=(2.0,1.0)$ 与 $(1.0,0.25)$。它们的 $T_k$ 是否相同？下一阶段的预测分布是否相同？由此说明 $T_k$ 单独为什么不够。</p>
<details><summary>展开答案</summary>
<div><p>$T_k=(c^T\hat\beta-\gamma)\sqrt{n_k/s_k^2}$：第一状态 $T=2.0\sqrt{n_k/1.0}=2\sqrt{n_k}$；第二状态 $T=1.0\sqrt{n_k/0.25}=2\sqrt{n_k}$。两者 $T_k$ 相同。但 $s_k^2$ 不同（1.0 对 0.25），下一期 $s_{k+1}^2$ 的条件分布不同，因而 $T_{k+1}$ 的预测分布不同。$T_k$ 把两个分量压成一个数，丢失了 $s_k^2$ 的信息，所以单独 $T_k$ 不是马尔可夫状态。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.8　条件均值与条件方差</div>
<p>设 $c^TV_kc=1$、$c^TV_{k+1}c=0.5$、$\sigma^2=2$、$c^T\hat\beta^{(k)}=1.2$、$c^T\beta=0$。求 $c^T\hat\beta^{(k+1)}$ 的条件均值与条件方差。</p>
<details><summary>展开答案</summary>
<div><p>条件均值 $=0+(0.5/1)(1.2-0)=0.6$。条件方差 $=2\times0.5-(0.5)^2/1\times2=1-0.5=0.5$。即 $c^T\hat\beta^{(k+1)}\mid\cdot\sim N(0.6,0.5)$。均值向 0 收缩，方差比边际的 $2\times0.5=1$ 小，因为早期信息解释了部分变异。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.9　自由度分解</div>
<p>验证 (15.10b) 右边的自由度之和等于 $n_{k+1}-p$。若新增观测不能估计 $c^T\beta$，(15.10c) 的自由度为什么是 $n_{k+1}-n_k$？</p>
<details><summary>展开答案</summary>
<div><p>(15.10b)：$(n_k-p)+1+(n_{k+1}-n_k-1)=n_{k+1}-p$。(15.10c)：没有「新对比」这一项，所以 $(n_k-p)+(n_{k+1}-n_k)=n_{k+1}-p$；新增的 $n_{k+1}-n_k$ 个观测全部用于估计方差，没有用于估计新对比。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.10　表 15.1 的三个特殊位置</div>
<p>解释：为什么 $K=1$ 时 $Z_P=Z_B=1.960$？为什么 $m=1,K=2$ 也是 1.960？为什么 $m\to\infty$ 时 $Z_P\to C_P$？</p>
<details><summary>展开答案</summary>
<div><p>$K=1$ 是固定样本双侧 t 检验，$d=1.960$ 对应 $t_{m-1,0.025}$，尾概率正好 0.025。$m=1,K=2$ 时第一阶段不做分析，只剩最终一次分析，等价于固定样本。$m\to\infty$ 时 t 分布趋近正态，精确 t 边界趋近已知方差的 Pocock/OBF 常数。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.11　0.05 与 0.056</div>
<p>用一句话解释：为什么近似 Pocock 检验的实际 Ⅰ 类错误是 0.056，而不是 0.05？如果你把每组人数从 3 增到 30，这个差距会变大还是变小？</p>
<details><summary>展开答案</summary>
<div><p>近似检验用正态临界值 $C_P$ 代替精确 t 临界值，忽略了 t 的厚尾；临界值偏小，拒绝得更多，所以实际 Ⅰ 类错误高于 0.05。每组人数增大时 t 趋近正态，差距变小；$m\to\infty$ 时差距消失。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.12　RCI 与朴素区间</div>
<p>$K=5$、$m=3$、$d=2.457$，最终 $\bar X=0.55$、$s^2=1.00$、$n=15$。求朴素 95% 区间与序贯 RCI，并解释为什么后者更宽。</p>
<details><summary>展开答案</summary>
<div><p>朴素：$t_{14,0.975}=2.145$，区间 $0.55\pm2.145\sqrt{1/15}=(-0.004,1.104)$。RCI：$c_5=t_{14,0.993}=2.806$，区间 $0.55\pm2.806\sqrt{1/15}=(-0.175,1.275)$。RCI 更宽，因为要对五次分析同时覆盖，临界值必须从 2.145 提高到 2.806。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.13　GLM 的有限样本</div>
<p>某 logistic 回归在三次分析中给出 $\hat\beta_1=0.20,0.25,0.28$，标准误 $0.18,0.13,0.11$。取 $\gamma=0$，求 $Z_k$ 与近似的 $\operatorname{Corr}(Z_1,Z_2)$。</p>
<details><summary>展开答案</summary>
<div><p>$Z_k=\hat\beta_k/\mathrm{se}_k$：$Z=(1.111,1.923,2.545)$。$\operatorname{Corr}(Z_1,Z_2)\approx\sqrt{\operatorname{Var}_2/\operatorname{Var}_1}=\sqrt{0.13^2/0.18^2}=0.722$。注意这是用标准误比的近似；严格值来自联合分布。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.14　反例判断</div>
<p>下列哪些情形**不能**直接套用典范联合分布？(a) 正态线性模型 GLS；(b) 正态线性模型 OLS；(c) GLM 的 MLE；(d) 线性秩统计量；(e) 分层 $2\times2$ 的 Mantel–Haenszel，数据按特定方式累积。</p>
<details><summary>展开答案</summary>
<div><p>(a) 能，精确；(b) 不能，普通 LSE 不满足正交性；(c) 能，渐近；(d) 不能；(e) 在特定累积方式下能，否则不能。判断标准不是「是不是常用方法」，而是「估计量是否建立在 MLE/有效得分上、协方差结构是否满足 (15.1)」。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 典范联合分布 | canonical joint distribution | (3.1)/(15.3) 的标准相关结构 |
| 标准联合分布 | standard joint distribution | (15.1)，参数向量版本 |
| 信息矩阵 | information matrix | $\mathcal I(k,\beta)$，方差矩阵的逆 |
| Fisher 信息量 | Fisher information | 标量版本 $\mathcal I_k$ |
| 得分统计量 | score statistic | $S_k=\mathcal I_k(c^T\hat\beta-\gamma)$ |
| Wald 统计量 | Wald statistic | $Z_k=(c^T\hat\beta-\gamma)\sqrt{\mathcal I_k}$ |
| 广义最小二乘 | generalized least squares (GLS) | 协方差已知时的有效估计 |
| 普通最小二乘 | ordinary least squares (OLS) | 不利用相关结构，可能破坏标准分布 |
| 极大似然估计 | maximum likelihood estimate (MLE) | 渐近有效估计 |
| 可估计 | estimable | 参数/对比能由数据唯一确定 |
| 广义逆 | generalized inverse | 秩亏设计下的替代逆 |
| 马尔可夫序列 | Markov sequence | 给定当前，未来与过去条件独立 |
| 独立增量 | independent increments | 不重叠增量相互独立 |
| 条件分布 | conditional distribution | 定理 15.2 的核心 |
| 残差方差 | residual variance | $s_k^2$ |
| 自由度 | degrees of freedom | $n_k-p$、$n_{k+1}-n_k-1$ 等 |
| 精确检验 | exact test | 基于 t 的精确联合分布 |
| 近似检验 | approximate test | 用正态临界值代替 t 临界值 |
| 名义显著性水平 | nominal significance level | 每阶段名义尾概率 |
| 实际 Ⅰ 类错误 | actual Type I error | 近似检验的真实错误率 |
| 重复置信区间 | repeated confidence intervals (RCI) | 同时覆盖的区间序列 |
| 渐近正态 | asymptotic normality | 样本量增大时的正态近似 |
| 相合估计 | consistent estimate | 依概率收敛到真值 |
| 正则条件 | regularity conditions | CLT/大数律所需的光滑性等 |
| 毗邻备择 | contiguous alternatives | 随 $n$ 变化的局部备择 |
| 渐近有效 | asymptotically efficient | 达到 Cramér–Rao 下界 |
| 得分增量 | score increment | $U(k)-U(k-1)$ |
| 杠杆点 | leverage point | 单个观测主导信息的情形 |
| 半参数模型 | semi-parametric model | 含无限维滋扰参数 |
| 比例风险模型 | proportional hazards model | Cox 模型 |
| 独立性估计方程 | independence estimating equations | 可能破坏标准结构 |
| 复发事件 | recurrent events | 同一受试者多次事件 |

## 易错点

- **把协方差等式的方向写反。** 是 $\operatorname{Cov}(\hat\beta^{(k_1)},\hat\beta^{(k_2)})=\operatorname{Var}(\hat\beta^{(k_2)})$，后期方差，不是早期。
- **以为 $Z$ 有独立增量。** 独立增量属于 $S$；$Z$ 只是马尔可夫。
- **把 $\mathcal I_k$ 当成样本量。** 它是 Fisher 信息；GLM 中还依赖 $\beta$ 和设计。
- **以为 $T$ 序列是马尔可夫的。** 单独 $T_k$ 不够，必须带上 $s_k^2$。
- **用正态临界值算精确 t 检验。** 精确检验要用 $t_{mk-1,1-\Phi(d_k)}$。
- **忘记 $m=1$ 时第一阶段不做分析。** 否则 $s_1^2$ 无定义。
- **把 $K=1$ 的表值当成「一次期中分析」。** 它就是固定样本。
- **以为 $m\to\infty$ 的表值是另一套设计。** 它只是已知方差极限。
- **在 $H_0$ 下说「$\sigma^2$ 无关」就以为算功效也无关。** 只有原假设下相消；功效必须指定 $\sigma^2$。
- **用近似边界报告精确 Ⅰ 类错误。** 近似检验的实际错误率可能高于名义值。
- **把 RCI 当成固定样本区间。** RCI 的临界值来自联合分布，通常更宽。
- **把渐近正态当成固定备择下的精确分布。** 典范漂移结构是毗邻备择下的极限；固定 $\theta\ne0$ 时 $Z_k\to\infty$。
- **忽略「单个观测信息占比趋于零」。** 超级杠杆点会让 CLT 失效。
- **用 OLS 代替 GLS 还套标准边界。** 协方差结构可能不满足 (15.1)。
- **以为所有稳健方法都失效。** 有些稳健得分仍满足独立增量；要逐例检查。
- **广义逆当普通逆用。** 必须先确认 $c^T\beta$ 可估计。
- **自由度算错。** (15.10b) 是 $(n_k-p)+1+(n_{k+1}-n_k-1)$；(15.10c) 没有「1」。
- **把「条件均值收缩」理解成「估计变准」。** 收缩是给定早期信息的条件期望，不是新的无偏估计。

## 原书与译本问题记录

1. **译本 §15.3（印刷页 286）**：中文写「若 $\stackrel{\leftrightarrow}{X}^{(k)}$ 可由其估计」，英文是「If $\beta$ is estimable from $X^{(k)}$」。箭头是排版/OCR 噪声，应读作「若 $\beta$ 可由 $X^{(k)}$ 估计」。
2. **译本 §15.3 末段（印刷页 288）**：中文「只要 $c^T\beta$ 在每个阶段 $k,c^T\hat\beta^{(k)}$ 都可估计」语序错乱；英文是「As long as $c^T\beta$ is estimable at each stage $k$, $c^T\hat\beta^{(k)}$ and $Z_k$ will be uniquely defined」。应按英文理解。
3. **译本 §15.5（印刷页 290）**：中文夹英文「第 2 阶段的临界值即 $|T_2|$ is $t_{5,0.007}=3.70$」，是翻译残留；应读作「第 2 阶段的临界值为 $t_{5,0.007}=3.70$」。
4. **表 15.1 脚注（印刷页 291）**：中文「$k=1,\ldots,K_\perp$」中的 $\perp$ 是 OCR 噪声，应为 $K$。
5. **§15.5 第 5 期近似临界值（印刷页 290）**：书中写 2.75；按 $d=2.413$、$df=14$ 精确计算为 2.744，四舍五入应为 2.74。差异来自中间舍入，不影响 0.056 的结论。
6. **译本页首（PDF 310）**：标「原书第 310–321 页」是 PDF 物理页；印刷页应为 285–296。教程一律用印刷页。
7. **§15.4 定理 15.2 的表述（印刷页 289）**：书中要求「$\beta$ 可由 $X^{(1)}$ 估计」，这比「每个阶段可估计」更强；随后又说早期 $\beta$ 不可估计的情形也可处理。读者应把定理陈述理解为一个便于证明的充分条件，实际应用按 §15.3 末段的广义逆处理。

## 复现记录

R 脚本：`code/chapter-15.R`，R 4.6.0，base R，实际运行约 7.4 秒。主要输出：

- 表 15.1 抽查（模拟 Ⅰ 类错误，名义 0.05）：$K=2,m=1$ 的 Pocock/OBF 为 0.0498/0.0501；$K=3,m=3$ 为 0.0500/0.0499；$K=5,m=2$ 为 0.0502/0.0507；$K=5,m=3$ 为 0.0499/0.0496；$K=5,m=10$ 为 0.0503/0.0501；$K=10,m=3$ 为 0.0502/0.0495。模拟标准误约 0.0002。
- 例子 $K=5,m=3$：精确 $d=2.457$，临界值 8.36/3.70/3.13/2.92/2.81；近似 $d=2.413$，临界值 7.86/3.58/3.05/2.85/2.74；精确单侧尾概率 0.0070，双侧 0.0140；近似单侧 0.0079，双侧 0.0158。
- 模拟 Ⅰ 类错误：精确边界 0.0501；近似边界 0.0561（书 0.056）。
- RCI：$c=(8.359,3.699,3.130,2.917,2.806)$，区间见正文表；最终朴素区间 $(-0.004,1.104)$，RCI $(-0.175,1.275)$。
- 定理 15.1 数值核对：$n_K=24$、AR(1) $\rho=0.6$、$\sigma^2=4$，所有 $k_1<k_2$ 的 $\max|\operatorname{Cov}-\operatorname{Var}(k_2)|=8.88\times10^{-16}$。
- GLM 模拟：$n_k=100,200,400$，2000 次重复，$Z$ 的均值 $-0.034,-0.009,-0.020$，方差 $0.943,0.995,1.001$，相关矩阵非对角 0.696/0.502/0.712，与目标 $\sqrt{n_{k_1}/n_{k_2}}=0.707$ 接近。

**未做**：第 31.6.2 节的嵌套数值积分；表 15.1 全表复算（只做 6 格模拟抽查）；$\alpha=0.01$ 的表（原书另表）；生存数据反例的数值复现。讲义中凡标「书」的数值均取自原书表 15.1 或正文。

## 复习清单

- [ ] 我能写出 (15.1) 并解释协方差等式的方向。
- [ ] 我能从 (15.1) 推出 (15.2)、(15.3)。
- [ ] 我能证明 $S$ 的增量不相关，并说明正态下即独立。
- [ ] 我能解释 $Z$ 为什么只是马尔可夫。
- [ ] 我能复述定理 15.1 证明的五个步骤。
- [ ] 我能说明为什么 OLS 不满足标准结构。
- [ ] 我能写出 $s_k^2$、$T_k$ 并说明边际 t 分布。
- [ ] 我能解释 $T$ 序列为什么不是马尔可夫。
- [ ] 我能写出定理 15.2 的条件均值和条件方差。
- [ ] 我能核对 (15.10b)、(15.10c) 的自由度。
- [ ] 我能由 $d_k$ 算出 $|T_k|$ 的临界值。
- [ ] 我能解释表 15.1 的 $K=1$、$m=1$、$m\to\infty$ 三列。
- [ ] 我能复算 $K=5,m=3$ 的 8.36/3.70/3.13/2.92/2.81。
- [ ] 我能解释 0.05 与 0.056 的来源。
- [ ] 我能构造 t 版 RCI 并解释它为什么更宽。
- [ ] 我能陈述定理 15.3 的正则条件。
- [ ] 我能解释「单个观测信息占比趋于零」的作用。
- [ ] 我能区分固定备择与毗邻备择。
- [ ] 我能列出至少三类不满足标准结构的统计量。
- [ ] 我能说明 GLM 中只需要 MLE 和标准误。
- [ ] 我能判断一个具体设计是否可以套用第 2–14 章的边界。
- [ ] 我能把本章的「支持/破坏」清单用到一篇实际论文的统计方法上。

> **下一讲**：[第 16 章　二元数据](16-binary-data.html) —— 从连续正态转到二分类终点：小样本精确计算、单个与两个 Bernoulli 概率、优势比、分层 $2\times2$、logistic 回归与 Poisson。
