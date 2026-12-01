# 第 13 章　因果推断的多重填补

## 学习目标

读完这一讲，你应该能够：

1. 说明为什么「潜在结局」框架把因果推断变成一个**缺失数据问题**：每个个体只观测到一个潜在结局，另一个永远缺失。
2. 写出反事实一致性假定，并把它与统计学的「相合性」区分开。
3. 把无未测量混杂假定 (13.1) 翻译成缺失数据语言下的 MAR 条件，并解释这个等价关系为什么是整个第 13 章的支点。
4. 推导 g 公式估计量 (13.2) 与 MI 估计量 (13.3)，并说明两者在 \(K\to\infty\) 时相等的关键（正则链接下拟合值均值 = 观测均值）。
5. 说明为什么在**随机化试验**里填补潜在结局没有精度收益，除非用基线协变量作辅助变量。
6. 用倾向评分完成混杂调整：写出 IPW 估计量 (13.4) 并证明其相合性；复述匹配估计量所瞄准的 ATT。
7. 复述 Qu & Lipkovich (2009)、Seaman & White (2014)、Mitra & Reiter (2016)、Leyrat et al. (2019) 的结论，并解释**为什么填补混杂因素必须包含结局 Y**。
8. 把 \(f(X|Z,Y)\) 分解为 (13.5)，说明它与倾向评分模型的相容性要求，以及为什么实务上退到「按 Z 分层填补」。
9. 实现主要分层 (principal stratification) 的 MI 算法（13.3.2 的步骤 1–3），写出 (13.6) 的加权差，并复述 (13.7)(13.8) 两条跨世界假定。
10. 说明 CACE 的定义、IV 估计量 (13.9) 的分子分母，以及单调性假定为什么让 IV 估计目标等于 CACE。
11. 解释为什么「依从者很少」时标准 IV 极不稳定，以及 Imbens–Rubin (1997) 的参数化替代与 Little–Yau (1998) 的模型 (13.10)(13.11)。
12. 说明 SMC-FCS 为什么适合填补部分观测的依从变量 C，以及「有总是接受者」时为什么标准 SMC 软件失效。

## 先修检查

这一讲建立在三块内容之上：

- **第 2 讲**：Rubin 规则、MAR、自效率、congeniality。13.2.2 的「填补内方差用三明治、Rubin 规则合并」直接引用第 2 讲的框架。
- **第 11 讲**：验证数据、外部信息、Reiter (2008) 的嵌套填补修正。13.2.2 末尾「倾向评分匹配下 Rubin 规则覆盖率偏高，要用 Reiter 修正」是第 11 讲 §11.4 的直接应用。
- **第 6 讲**：SMC-FCS。13.2.3 的相容填补 (13.5) 与 13.4.2 的 CZ 交互填补都要用实质模型相容的方法。

**基础统计补充（约 10 行）**：潜在结局 \(Y^1, Y^0\) 是「如果接受治疗/不接受治疗会得到的结局」。因果效应是个体层面的对比 \(Y^1-Y^0\)，但每个人只有一个能被观测。平均因果效应 \(\mathrm{ATE}=E(Y^1)-E(Y^0)=E(Y^1-Y^0)\)。把「谁被观测到哪一个潜在结局」的指示变量记作 \(Z\)，则「\(Y^1\) 在 \(Z=0\) 的人中缺失」——这正是缺失数据。混杂变量 \(X\) 是同时影响 \(Z\) 与 \(Y\) 的变量。倾向评分 \(\pi(X)=P(Z=1|X)\) 是把多维混杂压成一维的平衡得分。

---

## 13.1 点暴露研究：把因果问题写成缺失问题

### 13.1.1 潜在结局与反事实一致性

对每个个体定义：

- \(Y^1\)：若接受活性治疗（或暴露）会得到的结局；
- \(Y^0\)：若接受对照（或未暴露）会得到的结局；
- \(Z\)：实际接受的治疗/暴露指示（1 = 活性，0 = 对照）。

观测结局 \(Y\) 与潜在结局的联系由**反事实一致性**（counterfactual consistency）给出：

\[
Y=(1-Z)Y^0+ZY^1 .
\]

注意这里的「一致性」是因果推断的术语，意思是「观测到的就是所接受处理下的那个潜在结局」，**不是**统计学里的相合性（consistency of an estimator）。原书特意提醒不要混淆。

由于 \(Y^0\) 与 \(Y^1\) 永远不会被同时观测，对每个个体而言必有一个潜在结局缺失。这就是「因果推断 = 缺失数据问题」的全部内容。表 13.1 给了五行的虚构数据（原书表 13.1）：

| 个体 | \(Z\) | \(Y\) | \(Y^0\) | \(Y^1\) |
|---|---:|---:|---:|---:|
| 1 | 0 | 3.4 | 3.4 | — |
| 2 | 1 | 4.2 | — | 4.2 |
| 3 | 1 | 6.7 | — | 6.7 |
| 4 | 0 | 2.4 | 2.4 | — |
| 5 | 0 | 7.2 | 7.2 | — |

（这不是教学构造，是原书表 13.1 的数值；它是虚构研究的数据。）

**个体层面效应不可识别**：除非假定所有人的 \(Y^1-Y^0\) 都相同（很强的不可检验假定），否则估不出个体效应。现实目标是**总体/边际**因果效应，例如 \(\mathrm{ATE}=E(Y^1)-E(Y^0)\)。

一个容易被忽略的细节：\(\mathrm{ATE}=E(Y^1-Y^0)\) 成立，是因为期望是线性的；但**比值型**效应没有这个性质。边际风险比 \(\frac{E(Y^1)}{E(Y^0)}\) 不是个体比值效应 \(Y^1/Y^0\) 的平均，而且当 \(Y^0=0\) 时后者根本没有定义。

### 13.1.2 随机化试验：填补潜在结局有没有用？

在结局完全观测的随机化试验里，\(Y^0\) 只在 \(Z=0\) 的人中观测、\(Y^1\) 只在 \(Z=1\) 的人中观测，缺失**按设计是 MCAR**。因此完整记录分析（在 \(Z=0\) 组分析 \(Y^0\)、在 \(Z=1\) 组分析 \(Y^1\)）无偏。

从缺失数据视角，我们可以对 \(Y^0\)、\(Y^1\) 的缺失值做 MI。但要点是：

1. **没有辅助变量时，MI 没有精度优势**。这直接来自第 2 讲：MCAR 且无辅助信息时，填补只是把组内均值加噪声，不会缩小方差。
2. **有基线协变量 \(X\) 时**，\(X\) 可以作为辅助变量放进填补模型 \(f(Y^0|X)\)、\(f(Y^1|X)\)，从而减少潜在结局缺失值的不确定性。但 \(X\) 不进入实质模型（若只算两组均值之差）。
3. 随机化试验里「协变量校正提高效能」的文献很丰富（Morris et al., 2022），但原书指出：据作者所知，这支文献**没有**从缺失数据视角看这个问题。这是原书的一个观点性判断，不是定论。

### 13.1.3 观察性研究：无未测量混杂 = MAR

观察性研究中 \(Z\) 不是随机分配的。标准做法是测量混杂变量 \(X\)（同时影响 \(Z\) 与 \(Y\)），然后假定：

\[
Z \perp\!\!\!\perp Y^0 \mid X \quad\text{且}\quad Z \perp\!\!\!\perp Y^1 \mid X .
\tag{13.1}
\]

这就是**无未测量混杂**（no unmeasured confounding），也叫条件可交换性。把 \(Z\) 看成缺失模式指示变量，(13.1) 在缺失数据语言里就是：**\(Y^0\) 在给定 \(X\) 下 MAR，\(Y^1\) 在给定 \(X\) 下 MAR**。这个等价关系是本章所有方法的支点——只要它成立，MI 就是合法的推断工具。

Westreich et al. (2015) 的具体提案：

1. 从 \(f(Y^0|X)\) 多重填补 \(Y^0\) 的缺失值（即 \(Z=1\) 的人）；
2. 从 \(f(Y^1|X)\) 多重填补 \(Y^1\) 的缺失值（即 \(Z=0\) 的人）；
3. 在每份填补数据上做**边际分析**：估 \(E(Y^0)\)、\(E(Y^1)\)，取差（或其他对比）；
4. 合并。

关于方差，Westreich et al. 建议用**自助法**而不是 Rubin 规则，理由是「每个个体同时参与了治疗组与未治疗组的计算」。原书认为 Rubin 规则**很可能也是合理的**（练习 13.1）：在每份填补数据里，\(\overline{Y^0}\) 与 \(\overline{Y^1}\) 因为都用 \(X\) 填补而相关；但只要填补内方差把这种相关性算进去，Rubin 方差就应当无偏。

**教学补充（原书正文未展开）**：这一点值得停下来想。Rubin 规则本身不要求各组分析互斥——它要求的是「每份填补数据内给出一个无偏点估计和其方差，且方差把该份数据内的相关性算进去」。Westreich et al. 的顾虑其实是实现层面的：如果分析者用「两个独立均值之差」的朴素方差公式，那就漏掉了 \(\overline{Y^0}\) 与 \(\overline{Y^1}\) 的协方差。用正确的填补内方差，Rubin 规则没有问题。

### 13.1.4 g 公式与 MI 的等价性（本节最漂亮的推导）

观察性研究里更常见的边际效应估计是 **g 公式**（g-formula / g-computation）：拟合结局模型，对所有个体**模拟**潜在结局，再对模拟数据求平均。

设点暴露、线性结局模型：

\[
Y \mid X, Z=1 \sim N(\beta_0+\beta_1X,\ \sigma^2).
\]

g 公式对 \(E(Y^1)\) 的估计量是（(13.2)）：

\[
\hat\mu_1^{G}=\frac{1}{n}\sum_{i=1}^n\left(\hat\beta_0+\hat\beta_1X_i\right).
\]

MI 路线：对 \(Z=0\) 的人用同一模型填补 \(Y^1\)：

\[
Y_i^{1(k)}=\hat\beta_0+\hat\beta_1X_i+\epsilon_i^{(k)},\qquad
\epsilon_i^{(k)}\sim N(0,\hat\sigma^2),
\]

（这里刻意用 MLE 而不是后验抽样，为了让推导干净；后面再说明改用「适当」MI 会怎样。）在填补数据上算 \(Y^1\) 的样本均值，再对 \(K\) 次填补平均：

\[
\hat\mu_1^{MI}=\frac{1}{nK}\sum_{k=1}^K\sum_{i=1}^n\left[Z_iY_i+(1-Z_i)Y_i^{1(k)}\right].
\]

把内层拆开：

\[
\hat\mu_1^{MI}=\frac{1}{n}\sum_{i=1}^n\left[Z_iY_i+(1-Z_i)(\hat\beta_0+\hat\beta_1X_i)\right]
+\frac{1}{nK}\sum_{k=1}^K\sum_{i=1}^n(1-Z_i)\epsilon_i^{(k)} .
\]

当 \(K\to\infty\)，噪声项趋于 0，所以（(13.3)）：

\[
\hat\mu_1^{MI}\approx\frac{1}{n}\sum_{i=1}^n\left[Z_iY_i+(1-Z_i)(\hat\beta_0+\hat\beta_1X_i)\right].
\]

看起来 (13.2) 与 (13.3) 不一样：g 公式对**所有**个体用预测值，MI 对 \(Z=1\) 的人用**观测值**。但关键恒等式是：**对正则链接的 GLM（含正态线性模型），在拟合模型所用的样本上，拟合值的均值等于结局的样本均值**。模型是对 \(Z=1\) 的人拟合的，所以

\[
\frac{1}{n}\sum_i Z_i(\hat\beta_0+\hat\beta_1X_i)=\frac{1}{n}\sum_i Z_iY_i .
\]

把它代入 (13.2)，两项就完全对上了：g 公式与 MI 估计量在 \(K\to\infty\) 时**完全相同**。

**关于「适当 MI」的补充**：上面的推导用 MLE 生成填补。正规 MI 要用后验抽样。原书给出两点：(i) \(K\) 大、样本大时差异可忽略（von Hippel and Bartlett, 2021）；(ii) 对正态模型，\(\beta_0,\beta_1\) 的后验抽样以 MLE 为中心，\(K\) 大时点估计不变——即使 \(n\) 小也如此。所以实务上可以把两者视为等价。

**这意味着什么？** 既然 g 公式与 MI 在重要情形下等价，选哪个应当由**其他考虑**决定，比如软件可得性。MI 的诱人之处在于：它同时能处理潜在结局的缺失**和**普通变量的常规缺失——这正是第 11 讲「测量误差 + 缺失并存」的同一逻辑。

**原书问题记录（教学补充）**：原书在此处说「对正态模型，\(K\) 大时加入后验抽样对点估计毫无影响，即使 \(n\) 小」。严格地说，点估计的**期望**不变，但单次实现的点估计会随后验抽样波动；\(K\to\infty\) 时平均掉。原书的意思应该是前者，措辞略松。

### 交互演示：g 公式与 MI 的等价

```html
<div class="viz" data-viz id="viz-13-gform">
  <div class="viz-head">
    <p class="viz-title">图 13.1　g 公式与 MI：两条路线，同一个数</p>
    <p class="viz-sub">教学构造。n = 400，X ~ N(0,1)，P(Z=1|X) = expit(θX)，Y = 0.5 + Z + 1.5X + e。拖动混杂强度 θ，比较 g 公式（橙）与 K = 200 次 MI（蓝）的 ATE 估计；虚线是真值 1.0。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v13-theta">混杂强度 θ <output id="v13-theta-out">0.8</output></label>
        <input type="range" id="v13-theta" min="0" max="2" step="0.05" value="0.8">
      </div>
    </div>
    <div id="v13-gform-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v13-gform-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>g 公式</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>MI（K = 200）</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>真值 1.0</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v13-gform-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var th = document.getElementById("v13-theta");
    var ol = document.getElementById("v13-theta-out");
    var read = document.getElementById("v13-gform-readout");
    var base = 0;

    function draw() {
      var theta = +th.value;
      ol.textContent = theta.toFixed(2);
      base = base + 1;
      var st = ((base * 1021) % 997) + 1;
      function rnd() { st = (st * 16807) % 2147483647; return st / 2147483647; }
      function nr() {
        var u = rnd(), v = rnd();
        return Math.sqrt(-2 * Math.log(u + 1e-12)) * Math.cos(2 * Math.PI * v);
      }
      var n = 400, X = [], Z = [], Y = [];
      for (var i = 0; i < n; i++) {
        var x = nr();
        var p = 1 / (1 + Math.exp(-theta * x));
        var z = rnd() < p ? 1 : 0;
        X.push(x); Z.push(z);
        Y.push(0.5 + 1.0 * z + 1.5 * x + nr());
      }
      function fit(sub) {
        var sx = 0, sy = 0, sxx = 0, sxy = 0, m = 0, sse = 0;
        for (var i = 0; i < n; i++) if (sub(Z[i])) {
          m++; sx += X[i]; sy += Y[i]; sxx += X[i] * X[i]; sxy += X[i] * Y[i];
        }
        var xb = sx / m, yb = sy / m;
        var b1 = (sxy - m * xb * yb) / (sxx - m * xb * xb);
        var b0 = yb - b1 * xb;
        var rss = 0;
        for (var i = 0; i < n; i++) if (sub(Z[i])) {
          var r = Y[i] - b0 - b1 * X[i]; rss += r * r;
        }
        return { b0: b0, b1: b1, s: Math.sqrt(rss / (m - 2)) };
      }
      var f1 = fit(function (z) { return z === 1; });
      var f0 = fit(function (z) { return z === 0; });
      var g1 = 0, g0 = 0;
      for (var i = 0; i < n; i++) { g1 += f1.b0 + f1.b1 * X[i]; g0 += f0.b0 + f0.b1 * X[i]; }
      g1 /= n; g0 /= n;
      var g = g1 - g0;
      var K = 200, m1 = 0, m0 = 0;
      for (var k = 0; k < K; k++) {
        var s1 = 0, s0 = 0;
        for (var i = 0; i < n; i++) {
          if (Z[i] === 1) { s1 += Y[i]; s0 += f0.b0 + f0.b1 * X[i] + f0.s * nr(); }
          else { s1 += f1.b0 + f1.b1 * X[i] + f1.s * nr(); s0 += Y[i]; }
        }
        m1 += s1 / n; m0 += s0 / n;
      }
      m1 /= K; m0 /= K;
      var mi = m1 - m0;

      var chart = new P.Chart(host, {
        height: 300,
        margin: { top: 20, right: 28, bottom: 48, left: 66 },
        xDomain: [0, 2], yDomain: [0.4, 2.0],
        xTickValues: [0, 0.5, 1, 1.5, 2], yTickValues: [0.4, 0.8, 1.2, 1.6, 2.0],
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); },
        xLabel: "混杂强度 θ", yLabel: "ATE 估计"
      });
      chart.setScales().axes();
      chart.hline(1.0, { color: "var(--ink-3)", dash: "5 4", label: "真值 1.0" });
      chart.dots([[theta, g]], { color: "var(--series-2)", r: 9 });
      chart.dots([[theta, mi]], { color: "var(--series-1)", r: 5 });
      chart.vline(theta, { color: "var(--line-strong)", dash: "2 4" });

      var s1 = 0, s0 = 0, c1 = 0, c0 = 0;
      for (var i = 0; i < n; i++) {
        if (Z[i] === 1) { s1 += Y[i]; c1++; } else { s0 += Y[i]; c0++; }
      }
      var naive = s1 / c1 - s0 / c0;
      read.innerHTML =
        "θ = <b>" + theta.toFixed(2) + "</b>：g 公式 = <b>" + g.toFixed(3) +
        "</b>，MI = <b>" + mi.toFixed(3) + "</b>，两者差 " + Math.abs(g - mi).toFixed(4) +
        "（K = 200 的蒙特卡洛误差）。天真差 mean(Y|Z=1)−mean(Y|Z=0) = <b>" +
        naive.toFixed(3) + "</b>。" +
        "θ 越大，混杂越强，天真差偏离 1 越远；但两条正确路线始终以真值为中心。" +
        "原因就是正则链接恒等式：治疗组拟合值均值 = 治疗组观测均值，于是 (13.2) 与 (13.3) 在 K 大时重合。";
    }
    th.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 无论 θ 多大，g 公式与 MI 的两个点几乎重合——这是 (13.2) 与 (13.3) 等价性的数值体现。
2. θ = 0 时天真差也无偏（随机化），θ 增大后天真差迅速偏离——这就是混杂。
3. 两个正确估计都有蒙特卡洛波动，但都以真值为中心；θ 更大时 \(Z=1\) 组的样本更偏，波动也会变大。

**手算核对**：取一组很小的数（例如 4 个个体），按上文的拟合公式手算 \(\hat\beta_0,\hat\beta_1\)，再分别算 (13.2)、(13.3)，两式应当只差 \(\epsilon\) 项。

---

## 13.2 倾向评分与多重填补

### 13.2.1 倾向评分复习

要估 ATE，需要 \(E(Y^1)\) 与 \(E(Y^0)\)。天真地，用治疗组的 \(Y\) 均值估 \(E(Y^1)\)：

\[
\hat E(Y^1)=\frac{1}{n_1}\sum_{i:Z_i=1}Y_i .
\]

把它看成完整记录分析（\(Z\) 是观测指示），由第 1 讲，它只有在 \(Z\perp\!\!\!\perp Y^1\) 时才无偏。而无未测量混杂 (13.1) 只给 \(Z\perp\!\!\!\perp Y^1\mid X\)，一般不给出边际独立——所以天真均值有偏。

**倾向评分** \(\pi(X)=P(Z=1|X)\) 把多维混杂压成一维。**逆概率加权（IPW）**估计量（(13.4)）：

\[
\hat E(Y^1)=\frac{\sum_{i=1}^n Z_iY_i/\pi(X_i)}{\sum_{i=1}^n Z_i/\pi(X_i)} .
\]

相合性的证明（原书给出，值得逐行看）：

\[
E\!\left\{\frac{ZY^1}{\pi(X)}\right\}
=E\!\left[E\!\left\{\frac{ZY^1}{\pi(X)}\Big|Y^1,X\right\}\right]
=E\!\left[\frac{Y^1}{\pi(X)}E\{Z\mid Y^1,X\}\right]
=E\!\left[\frac{Y^1}{\pi(X)}P(Z=1\mid X)\right]
=E[Y^1],
\]

第三行用了 (13.1)（即 \(Z\perp\!\!\!\perp Y^1\mid X\)），第四行用了 \(\pi(X)\) 的定义。分母对 1 相合，所以 (13.4) 对 \(E(Y^1)\) 相合。\(E(Y^0)\) 同理，用 \(\frac{(1-Z)Y^0}{1-\pi(X)}\)。

实务中 \(\pi\) 未知，设定参数模型 \(\pi(X,\psi)\)（如 logistic），用 MLE 估 \(\hat\psi\) 代入。考虑 \(\hat\psi\) 不确定性的方差可用三明治法（Lunceford and Davidian, 2004）。一个**反直觉**的事实：若忽略 \(\hat\psi\) 的不确定性，所得推断反而是**保守**的。

**匹配**是另一条路：为每个治疗者找一个倾向评分接近的未治疗者，然后直接比结局：

\[
\frac{1}{\sum_i Z_i}\sum_{i:Z_i=1}\left(Y_i-Y_{i(u)}\right),
\]

其中 \(i(u)\) 是与治疗者 \(i\) 匹配的未治疗者。因为是把未治疗者匹配到治疗者身上，这个估计量瞄准 **ATT**：\(E(Y^1-Y^0\mid Z=1)\)。也有瞄准 ATE 的匹配估计量（Abadie and Imbens, 2016）。还有按倾向评分分层、把倾向评分作为协变量放进回归等做法（Vansteelandt and Daniel, 2014）。

### 13.2.2 混杂因素缺失时怎么填补

实际数据里 \(X\) 常有缺失，\(Z\) 也可能缺失。用 MI 填补 \(X\) 时，**填补模型该包含什么**并不是显然的。这一节是本章实践意义最大的一段，按时间线复述：

**Qu & Lipkovich (2009)**：填补模型以「观测到的混杂 + \(Z\) + \(Y\)」为条件；在每份填补数据内拟合倾向评分、算 IPW、合并。模拟显示在 MCAR/MAR 下无偏。他们还提了一个修正版：把缺失模式指示变量加进倾向评分模型，希望在 MNAR 下减偏——模拟显示能减一些，但总体上仍有实质偏倚。

**Seaman & White (2014)**：证明了 Qu & Lipkovich 方法在 MCAR/MAR、填补模型正确时点估计相合；Rubin 方差在「填补内方差用三明治」时表现良好。但若缺失模式指示变量进了倾向评分模型，而混杂缺失又依赖 \(Y\)，则 **MAR 下也会偏**。

**Mitra & Reiter (2016)**：在「倾向评分匹配」框架下比较两种 MI 做法，两者的填补模型都**只用 \(Z\) 不用 \(Y\)**（理由听起来合理：倾向评分不涉及结局）。「within」在每份填补内匹配再平均；「across」先把每人的倾向评分跨填补平均再匹配。模拟显示两种都可能有偏。

**Leyrat et al. (2019)**：指出偏倚来源是**填补模型漏掉了 \(Y\)**。他们给了一个极端的说明：只有一个连续混杂 \(X\)、几乎所有人都完全随机缺失、样本很大。若只用 \(Z\) 填补，治疗组的 \(X\) 分布对、未治疗组的也对；但把一个填补后 \(X=x_1\) 的治疗者与一个填补后 \(X\approx x_1\) 的未治疗者配对时，两人**真实的** \(X\) 可能完全不同——「等于没在混杂上匹配」。

**核心结论**：填补混杂必须以**观测混杂、\(Z\) 和 \(Y\)** 同时为条件。Leyrat et al. 证明，这样做之后每份填补数据内 (13.1) 成立，即

\[
Z\perp\!\!\!\perp Y^0\mid X_{\mathrm{obs}},X_{\mathrm{miss}}^{(k)}
\quad\text{且}\quad
Z\perp\!\!\!\perp Y^1\mid X_{\mathrm{obs}},X_{\mathrm{miss}}^{(k)} ,
\]

于是填补后做 IPW 给出 \(E(Y^1)\)、\(E(Y^0)\) 的相合估计。他们还证明两种「across」做法（MIps、MIpar）会破坏倾向评分的**平衡性质**（以倾向评分为条件时混杂分布在两组相同），因此**不相合**。

**匹配的特有问题**：倾向评分模型用**全部个体**拟合，但因果效应只用**匹配上的子集**估计。这正是第 11 讲 §11.4 的「实质模型拟合于填补模型所用记录的子集」→ 不相容（uncongeniality）→ Rubin 方差有偏。Ségalas et al. (2023) 证明此时 Rubin 规则的置信区间**覆盖率高于标称**，而 Reiter (2008) 的修正式（第 11 讲）能把覆盖率拉回标称附近。

**本节小结（原书的推荐）**：

1. 填补缺失混杂时以「观测混杂 + \(Z\) + \(Y\)」为条件；
2. 倾向评分模型在**每份填补数据内**拟合，因果效应在每份内用所需方式（加权/分层/匹配）估计；
3. 加权或分层 → 用 Rubin 规则；匹配 → 用 Reiter (2008) 修正。

### 13.2.3 填补模型怎么设定才与倾向评分相容

倾向评分分析里的「实质模型」其实是两个非参数边际模型 \(f(Y^0)\)、\(f(Y^1)\)。要估它们的均值，我们设了参数模型 \(P(Z=1|X)\)，它**不含结局**。所以填补 \(X\) 时，最好从一个与倾向评分模型**不冲突**的模型填补：希望 \(X\) 的模型与倾向评分模型都能被正确设定。为此把 \(f(X|Z,Y)\) 分解为（(13.5)）：

\[
f(X\mid Z,Y)\propto f(X)\,P(Z\mid X)\,f(Y\mid X,Z) .
\]

这暴露了一个尴尬：要与倾向评分模型相容、又要以 \(Y\) 为条件，就**必须**给 \(f(Y|X,Z)\) 设一个模型——而人们选倾向评分方法的原因之一恰恰是**不想**给结局设模型。原书的建议：既然分析阶段不拟合 \(f(Y|X,Z)\)，就在填补阶段把它设得「尽可能灵活」，反正它只用于填补。

**现实限制**：原书写作时，标准 MI 软件**不支持**按 (13.5) 填补 \(X\)。一个合理的替代是：当 \(Z\) 完全观测时，**在 \(Z=0\) 与 \(Z=1\) 两组中分别填补**。这等价于允许 \(f(X|Z,Y)\) 的系数随 \(Z\) 变，是对 (13.5) 的一个灵活近似。

**一个反例（Eiset and Frydenberg, 2022）**：他们用 smcfcs 把倾向评分模型指定为实质模型来填补 PTSD 研究中的缺失协变量。\(Y\) 放进「协变量模型」却从「实质模型」里拿掉了。原书指出：这样做等于（无意地、错误地）指定了 \(Z\perp\!\!\!\perp Y\mid X\)——因为实质模型 \(P(Z|X)\) 不含 \(Y\)，而 smcfcs 的相容性要求实质模型完整刻画变量间关系。填补模型虽然与倾向评分相容，但结果**不应**期望无偏。

**教学补充**：这个反例很好地说明了「相容」的双向性。SMC 的「相容」是**模型之间**的相容，不是「与你的分析意图」的相容。你告诉软件「实质模型是 \(P(Z|X)\)」，软件就按这个模型生成填补；如果真实数据生成过程里 \(Y\) 也依赖 \(X\) 且 \(Z\) 依赖 \(Y|X\)，那填补就会错。所以用 SMC 时必须把**分析要用的全部关系**写进实质模型。

### 交互演示：填补模型漏掉结局会怎样

```html
<div class="viz" data-viz id="viz-13-ps">
  <div class="viz-head">
    <p class="viz-title">图 13.2　填补混杂时漏掉结局：匹配就「配了个寂寞」</p>
    <p class="viz-sub">教学构造。一维混杂 X，治疗组 X ~ N(1,1)，对照组 X ~ N(0,1)；Y = 1.5X + Z + e。X 在 90% 的人中完全随机缺失。拖动「填补模型对 Y 的利用权重」：0 相当于只用 Z，越大越接近用 Z 和 Y 的正确填补。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v13-beta">填补中 Y 的系数 β<sub>Y</sub> <output id="v13-beta-out">0.00</output></label>
        <input type="range" id="v13-beta" min="0" max="1.5" step="0.05" value="0">
      </div>
    </div>
    <div id="v13-ps-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v13-ps-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>一个匹配对（真实 X 坐标）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v13-ps-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var be = document.getElementById("v13-beta");
    var ol = document.getElementById("v13-beta-out");
    var read = document.getElementById("v13-ps-readout");

    var seed = 7717;
    function rnd() { seed = (seed * 16807) % 2147483647; return seed / 2147483647; }
    function nr() {
      var u = rnd(), v = rnd();
      return Math.sqrt(-2 * Math.log(u + 1e-12)) * Math.cos(2 * Math.PI * v);
    }
    // 固定的真实数据：治疗组 X~N(1,1)，对照组 X~N(0,1)
    var X1 = [], X0 = [], E1 = [], E0 = [], I1 = [], I0 = [];
    for (var i = 0; i < 120; i++) {
      X1.push(1 + nr()); X0.push(0 + nr());
      E1.push(nr()); E0.push(nr());      // 结局噪音
      I1.push(nr()); I0.push(nr());      // 填补噪音（与结局独立）
    }

    function draw() {
      var b = +be.value;
      ol.textContent = b.toFixed(2);
      // 「填补」的 X = 真实 X 的一部分 + 误差：β=0 时几乎全是噪声，
      // β 越大，填补值越贴近真实 X。
      var Xh1 = [], Xh0 = [];
      for (var i = 0; i < 120; i++) {
        var w = b / 1.5;
        Xh1.push(w * X1[i] + Math.sqrt(1 - w * w) * (1 + I1[i]));
        Xh0.push(w * X0[i] + Math.sqrt(1 - w * w) * (0 + I0[i]));
      }
      // 最近邻匹配：每个治疗者按 Xh 找最近的对照
      var pairs = [], dsum = 0;
      for (var i = 0; i < 120; i++) {
        var best = 0, bd = 1e9;
        for (var j = 0; j < 120; j++) {
          var d = Math.abs(Xh1[i] - Xh0[j]);
          if (d < bd) { bd = d; best = j; }
        }
        pairs.push([i, best]);
        dsum += Math.abs(X1[i] - X0[best]);
      }
      // 匹配后的估计：Y = 1.5X + Z + e，Z=1 组 Y1 = 1.5X1 + 1 + e
      var est = 0;
      for (var i = 0; i < 120; i++) {
        est += (1.5 * X1[i] + 1 + E1[i]) - (1.5 * X0[pairs[i][1]] + E0[pairs[i][1]]);
      }
      est /= 120;
      var bias = est - 1.0;

      var pts = [];
      for (var i = 0; i < 120; i++) {
        pts.push([X1[pairs[i][0]], X0[pairs[i][1]]]);
      }
      var chart = new P.Chart(host, {
        height: 300,
        margin: { top: 20, right: 28, bottom: 48, left: 66 },
        xDomain: [-3, 4], yDomain: [-3, 4],
        xTickValues: [-2, 0, 2, 4], yTickValues: [-2, 0, 2, 4],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); },
        xLabel: "治疗者 i 的 X", yLabel: "匹配对照 i(u) 的 X"
      });
      chart.setScales().axes();
      // 对角线
      chart.line([[-3, -3], [4, 4]], { color: "var(--ink-3)", width: 1.2, dash: "4 4", opacity: 0.7 });
      for (var i = 0; i < pts.length; i++) {
        chart.dots([pts[i]], { color: "var(--series-2)", r: 2.2 });
      }
      chart.text(chart.m.left + 10, chart.m.top + 10,
                 "对角线 = 完美匹配", { size: 11, color: "var(--ink-3)" });

      read.innerHTML =
        "β<sub>Y</sub> = <b>" + b.toFixed(2) + "</b>：散点离对角线越远，匹配越差。" +
        "120 个匹配对的平均真实 X 差 = <b>" + (dsum / 120).toFixed(3) + "</b>；" +
        "按填补值匹配后的效应估计 = <b>" + est.toFixed(2) + "</b>（真值 1.00，偏 " + bias.toFixed(2) + "）。" +
        "β<sub>Y</sub> = 0（只用 Z）时，填补后的 X 与真实 X 几乎无关，匹配对在真实 X 上完全错位，" +
        "估计严重偏离；β<sub>Y</sub> 增大（填补模型纳入 Y）后散点贴住对角线，偏倚消失。";
    }
    be.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. β\(_Y\) = 0（只用 Z）时，散点随便落在对角线两侧——按填补 X 匹配**不等于**按真实 X 匹配。
2. β\(_Y\) 增大时散点聚集到对角线，匹配真正「配上了」。
3. 图的因果机制是教学构造：β\(_Y\) 用来代表「填补模型用了多少结局信息」，真实场景里没有这个旋钮，但**是否包含 Y** 是你可以选的。

---

## 13.3 主要分层（principal stratification）的 MI 实现

### 13.3.1 问题场景

HIV 试验，随机一年后测 CD4（\(Y\)）。部分患者一年内死亡（\(D=0\)），其 CD4 **没有定义**（不是「缺失」，是「不存在」）。用 ICH E9(R1) 的术语，死亡是「伴随事件」（inter-current event，第 10 讲 §10.2.1）。

朴素做法：只在存活者中比较两组的 CD4。**这没有有效因果解释**——「在对照下存活的人」与「在活性治疗下存活的人」在基线变量上不同，比较的不是同一群人。

主要分层的思路：定义死亡变量的潜在结局 \(D^0,D^1\)（0 = 死，1 = 活），只在**两种治疗下都会存活**的人（\(D^0=D^1=1\)，总是生存者 / always-survivors）中比较 CD4。

- 随机到对照的人观测到 \(D^0\)；随机到活性的人观测到 \(D^1\)。
- 若患者死亡，他肯定不在总是生存者层。
- 若患者存活，还需要知道他在**另一种**治疗下会不会死，才能判断是否属于该层。

所以「估主要层效应」= 「填补未观测的那个 \(D^{1-Z}\)」= 又一个缺失数据问题。主要分层在临床试验中的其他例子（Bornkamp et al., 2021; Lipkovich et al., 2022）：

1. 因死亡造成的缺失/截断（如上）；
2. 不依从：在「无论分配哪种治疗都会依从」的层中比较；
3. 补救治疗：在「两种分配下都不需要补救」的患者中比较。

### 13.3.2 估计算法（Rubin 1998; Mallinckrodt et al. 2019）

估计主要层效应必须作**不可检验假定**。Rubin (1998) 的最早提案是用基线协变量 \(X\) 多重填补缺失的 \(D^{1-Z}\)。算法（原书 13.3.2）：

1. 拟合 logistic 模型
   \[
   \operatorname{logit}P(D=1\mid Z=z,X=x)=\alpha_0+\alpha_1z+\alpha_2^{T}x ,
   \]
   （也可在每个随机化组内分别拟合。）
2. 对 \(k=1,\dots,K\)：
   (a) 从 \(\boldsymbol\alpha\) 的后验抽 \(\boldsymbol\alpha^{*}=(\alpha_0^{*},\alpha_1^{*},\alpha_2^{*})\)；
   (b) 对 \(Z=0\) 的人，从 \(D^{1(k)*}\sim\mathrm{Bern}(\operatorname{expit}(\alpha_0^{*}+\alpha_1^{*}+\alpha_2^{T*}X))\) 填补 \(D^1\)；对 \(Z=1\) 的人，从 \(D^{0(k)*}\sim\mathrm{Bern}(\operatorname{expit}(\alpha_0^{*}+\alpha_2^{T*}X))\) 填补 \(D^0\)；
   (c) 在第 \(k\) 份数据上计算 (13.6)；
3. 用 Rubin 规则合并 \(\hat\beta_k\) 与填补内方差。

(13.6) 是两份加权差的差：

\[
\hat\beta_k=
\frac{\frac{1}{n}\sum_i Y_iZ_iD_i^{0(k)*}D_i^{1}}{\frac{1}{n}\sum_i Z_iD_i^{0(k)*}D_i^{1}}
-\frac{\frac{1}{n}\sum_i Y_i(1-Z_i)D_i^{0}D_i^{1(k)*}}{\frac{1}{n}\sum_i(1-Z_i)D_i^{0}D_i^{1(k)*}} .
\]

第一项的分子分母只在「\(Z=1\) 且（填补后的）\(D^0=1\) 且 \(D^1=1\)」的人中求和——即活性组里的总是生存者；第二项是对照组里的总是生存者。

**充分假定**（Hayden et al., 2005；他们用加权而非填补）：

\[
D^0\perp\!\!\!\perp D^1\mid X
\tag{13.7}
\]

\[
D^0\perp\!\!\!\perp Y^1\mid X,D^1=1
\quad\text{且}\quad
D^1\perp\!\!\!\perp Y^0\mid X,D^0=1 .
\tag{13.8}
\]

(13.7) 说给定基线协变量后，两种治疗下的存活结局独立。这是**跨世界假定**：它规定的是在同一个世界里无法同时观测或实现的潜在结局之间的独立性，**无法用观测数据检验**。若不测任何 \(X\)，(13.7) 退化为 \(D^0\perp\!\!\!\perp D^1\)——几乎肯定不成立（总有无论接受哪种治疗都影响死亡的因素）。所以 \(X\) 要尽量包含所有影响 \(D\) 的变量。

(13.8) 同样是跨世界假定：给定 \(X\)、且在活性治疗下存活的人中，对照下的存活 \(D^0\) 与活性下的结局 \(Y^1\) 独立。想象一个反例：活性治疗很有效，那么在活性下存活的人里，结局差的更可能在对照下死亡——(13.8) 就不成立。所以 \(X\) 也要包含同时影响 \(D\) 与 \(Y\) 的变量。原书提到 Wang et al. (2022) 用 MI 做这类假定的敏感性分析。

### 四类潜在类型（教学补充）

把 \(D^0,D^1\) 的四种组合列出来，可以看清「观测到 \(D=1\)」到底意味着什么：

| \(D^0\) | \(D^1\) | 类型 | 若 \(Z=0\) 观测到 | 若 \(Z=1\) 观测到 |
|---:|---:|---|---|---|
| 1 | 1 | 总是生存者 | \(D^0=1\)，\(D^1\) 需填补 | \(D^1=1\)，\(D^0\) 需填补 |
| 1 | 0 | 只在对照下存活 | \(D^0=1\)，\(D^1\) 需填补 | \(D^1=0\)，据此知道不属于该层 |
| 0 | 1 | 只在活性下存活 | \(D^0=0\)，据此知道不属于该层 | \(D^1=1\)，\(D^0\) 需填补 |
| 0 | 0 | 两种下都死亡 | \(D^0=0\)，识别 | \(D^1=0\)，识别 |

表里最重要的一行是：**观测到 \(D=1\) 不等于属于总是生存者层**。在对照下存活的人可能是「只在对照下存活」型，也可能是总是生存者型；在活性下存活的人同理。只有 \((0,0)\) 型能仅凭观测数据排除，其余三型都需要填补另一个潜在结局。这正是 13.3.2 的算法要解决的问题。

---

## 13.4 工具变量分析的多重填补

### 13.4.1 不依从与 CACE

随机化试验里常有人**不依从**（不接受分配的治疗）。ITT 分析（按分配比较）有效估计的是「分配」的效应，**不是**「实际接受」的效应。一个刻意构造的极端例子：若所有分配到活性的人都不吃活性药、而所有分到对照的人都接受对照，那么 ITT 根本没在估活性药的效应——因为没人吃过。

设 \(Z\) 为随机分配，\(D\) 为实际接受的治疗，\(Y\) 为结局。记 \(D_z\) 为分配设为 \(z\) 时实际接受的治疗，\(Y^{z,d}\) 为分配 \(z\)、实际接受 \(d\) 时的潜在结局。**CACE**（complier/adherer average causal effect）：

\[
\mathrm{CACE}=E(Y^{1,D_1}-Y^{0,D_0}\mid D^0=0,D^1=1)
=E(Y^{1,1}-Y^{0,0}\mid D^0=0,D^1=1) .
\]

即在**无论分配哪种治疗都会依从**的人（依从者，adherers）中，分配活性 vs 对照的效应。它是主要层效应的特例。

朴素做法按实际接受治疗比较：\(E(Y|D=1)-E(Y|D=0)\)。这**有偏**——存在未测量混杂 \(U\)（同时影响 \(D\) 与 \(Y\)）。

IV 方法把随机分配 \(Z\) 当工具。原书图 13.1 的 DAG 编码了关键假定：**排除-限制**（exclusion restriction）——\(Z\) 对 \(Y\) 的效应**完全**经由 \(D\) 中介。用潜在结局写出三条 IV 假定（Hernán and Robins, 2020）：

- **相关性**（relevance）：\(Z\not\perp\!\!\!\perp D\)；
- **排除-限制**：\(Y^{z,d}=Y^{z',d}=Y^d\)；
- **边际可交换性**：\(Z\perp\!\!\!\perp Y^{z,d}\)。

随机化试验里，相关性应当总成立（\(Z=1\) 组吃活性药的人更多）；排除-限制在「分配本身除影响实际用药外无其他效应」时可信；边际可交换性由随机化保证。

**IV 估计目标**（(13.9)）：

\[
\frac{E(Y\mid Z=1)-E(Y\mid Z=0)}{E(D\mid Z=1)-E(D\mid Z=0)} .
\]

在**效应同质性**假定下它等于全人群的平均因果效应，但同质性往往不可信。替代是**单调性**假定 \(D^1\ge D^0\)：没有「违逆者」（defiers，\(D^0=1,D^1=0\)）。若分到对照的人不可能接受活性治疗，单调性自动成立（既无违逆者也无总是接受者）。

**单调性下 IV 估计目标 = CACE** 的直观推导（原书给出，值得记住）：

- 分母 = 依从者比例。总是接受者比例 \(P(D^0=1,D^1=1)=P(D^0=1)\)（单调性），由 \(E(D|Z=0)\) 估计；从不接受者比例 \(P(D^0=0,D^1=0)=P(D^1=0)\)，由 \(1-E(D|Z=1)\) 估计。两者相减得依从者比例 \(E(D|Z=1)-E(D|Z=0)\)。
- 分子 = \(Z\) 对 \(Y\) 的平均效应，是三类人效应的加权平均。总是接受者与从不接受者中 \(Z\) 对 \(D\) 无效应，由排除-限制 \(Z\) 对 \(Y\) 也无效应。所以分子 = 依从者中的效应 × 依从者比例。
- 分子/分母 = 依从者中的效应 = CACE。

### 13.4.2 用 MI 做 IV 分析

标准 IV 估计量就是把 (13.9) 的期望换成样本对应量：

\[
\hat{\mathrm{CACE}}=\frac{\hat E(Y|Z=1)-\hat E(Y|Z=0)}{\hat E(D|Z=1)-\hat E(D|Z=0)} .
\]

在前述假定下对 CACE 相合。

**问题**：Imbens and Rubin (1997) 证明标准 IV 估计量隐式基于两个潜在结局分布密度的估计，且不保证非负。他们提出参数化替代：假定 \(Y\) 正态，在从不接受者、总是接受者、依从者中设不同的均值（依从者在对照与活性下各一个均值）。小模拟里，依从者层只有 10% 时，参数化估计的方差与偏倚都小得多——因为标准 IV 的分母可能接近 0，CACE 估计会爆掉。而 IV 假定其实蕴含「ITT 不可能大」（唯一可能有效应的层是依从者），标准 IV 没有利用这条信息。

**Little & Yau (1998)**：考虑「无违逆者且无总是接受者」的特例（适用于分到对照者不可能拿到活性药的试验）。正态模型三个均值参数：

\[
Y=\beta_0+\beta_CC+\beta_{CZ}CZ+\epsilon ,
\tag{13.10}
\]

其中 \(C=1\) 为依从者、\(C=0\) 为从不接受者。**交互系数 \(\beta_{CZ}\) 就是 CACE**。模型里**没有 \(Z\) 的主效应**——这正是排除-限制的体现。\(C\) 服从 Bernoulli，且**部分观测**：\(Z=1\) 的人可由 \(D\) 判断是依从者还是从不接受者；\(Z=0\) 的人全部 \(D=0\)，无法区分。于是又是一个「\(C\) 部分观测」的缺失数据问题，Imbens–Rubin 与 Little–Yau 用 EM 估。

**扩展协变量**（(13.11)）：

\[
Y=\beta_0+\beta_CC+\beta_{CZ}CZ+\beta_XX+\beta_{CX}CX+\beta_{CZX}CXZ+\epsilon .
\]

此时 \(\beta_{CZ}\) 是「\(X=0\) 的依从者中活性 vs 对照」的效应；成为依从者的概率可用 logistic 回归建模（以 \(X\) 为条件）。

**MI 路线（DiazOrdaz and Carpenter, 2019）**：用 MI 填补部分观测的 \(C\)。难点是保证 \(C\) 的填补与结局模型（(13.10) 或 (13.11)）**相容**，尤其因为有 \(CZ\) 交互项。所以他们用 **SMC-FCS**（第 6 讲）：设 \(f(C|X,Z)=f(C|X)\) 为 logistic，实质模型为 (13.11)（或其省略 \(CX\)、\(CXZ\) 的简化版）。

模拟显示 SMC-FCS 优于两阶段最小二乘 IV（后者可看作简单 IV 比率估计纳入基线协变量的推广）。两阶段最小二乘在二元结局下瞄准依从者中的**风险差**；MI 路线则可以直接估比值比、条件或边际（Daniel et al., 2021）——只要在填补时用 \(X\) 提升效率，拟合结局模型时按需去掉 \(X\)。

**有总是接受者时的困难**：依从类别可取三个值（总是接受者、从不接受者、依从者）。但**依从者无法从观测数据中确定识别**：\(Z=0,D=0\) 可能是从不接受者或依从者；\(Z=1,D=1\) 可能是总是接受者或依从者。所以「部分观测的 \(C\)」只取两个值而非三个，标准 SMC-FCS 软件（R 与 Stata 的 SMC-FCS）**无法正确填补**——因为没有对应依从者类别的观测值可学。

### 交互演示：弱工具变量下的 IV 不稳定性

```html
<div class="viz" data-viz id="viz-13-iv">
  <div class="viz-head">
    <p class="viz-title">图 13.3　依从者比例与 IV 估计的稳定性</p>
    <p class="viz-sub">教学构造。Z 随机分配，D 为实际接受；依从者比例随「不依从概率」变化。每个点是 40 次模拟中一次的 IV 估计，虚线是 CACE 真值 1.0。拖动不依从概率，看估计如何散开。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v13-nonad">不依从概率（每组） <output id="v13-nonad-out">0.15</output></label>
        <input type="range" id="v13-nonad" min="0.02" max="0.48" step="0.01" value="0.15">
      </div>
    </div>
    <div id="v13-iv-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v13-iv-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>一次模拟的 IV 估计</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>真值 1.0</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v13-iv-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var na = document.getElementById("v13-nonad");
    var ol = document.getElementById("v13-nonad-out");
    var read = document.getElementById("v13-iv-readout");

    var seed = 424242;
    function rnd() { seed = (seed * 16807) % 2147483647; return seed / 2147483647; }
    function nr() {
      var u = rnd(), v = rnd();
      return Math.sqrt(-2 * Math.log(u + 1e-12)) * Math.cos(2 * Math.PI * v);
    }

    function draw() {
      var q = +na.value;
      ol.textContent = q.toFixed(2);
      // 依从者比例 = 1 - 2q（每组不依从 q；无总是接受者）
      var comp = 1 - 2 * q;
      var R = 40, n = 400;
      var ests = [];
      for (var r = 0; r < R; r++) {
        var y1 = 0, y0 = 0, d1 = 0, d0 = 0, c1 = 0, c0 = 0;
        for (var i = 0; i < n; i++) {
          var z = rnd() < 0.5 ? 1 : 0;
          var adherer = rnd() > q;
          var d = adherer ? z : 1 - z;
          // CACE = 1, exclusion restriction: Y = 1*D + noise; 加混杂
          var y = 1.0 * d + 1.2 * nr();
          if (z === 1) { y1 += y; d1 += d; c1++; }
          else { y0 += y; d0 += d; c0++; }
        }
        var num = y1 / c1 - y0 / c0;
        var den = d1 / c1 - d0 / c0;
        if (Math.abs(den) > 1e-6) ests.push(num / den);
      }
      var maxAbs = 4;
      var clamp = [];
      var out = 0;
      for (var i = 0; i < ests.length; i++) {
        if (Math.abs(ests[i]) > maxAbs) out++;
        clamp.push(Math.max(-maxAbs, Math.min(maxAbs, ests[i])));
      }
      var mean = 0;
      for (var i = 0; i < clamp.length; i++) mean += clamp[i];
      mean /= clamp.length;
      var sd = 0;
      for (var i = 0; i < clamp.length; i++) sd += (clamp[i] - mean) * (clamp[i] - mean);
      sd = Math.sqrt(sd / clamp.length);

      var chart = new P.Chart(host, {
        height: 300,
        margin: { top: 20, right: 28, bottom: 48, left: 66 },
        xDomain: [0, 41], yDomain: [-4.2, 4.2],
        xTickValues: [1, 10, 20, 30, 40], yTickValues: [-4, -2, 0, 2, 4],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); },
        xLabel: "模拟序号", yLabel: "IV 估计"
      });
      chart.setScales().axes();
      chart.hline(1.0, { color: "var(--ink-3)", dash: "5 4", label: "CACE = 1" });
      for (var i = 0; i < clamp.length; i++) {
        chart.dots([[i + 1, clamp[i]]], { color: "var(--series-1)", r: 4 });
        chart.line([[i + 1, 1.0], [i + 1, clamp[i]]], { color: "var(--series-1)", width: 1.2, opacity: 0.35 });
      }
      read.innerHTML =
        "不依从概率 = <b>" + q.toFixed(2) + "</b>：依从者比例 = 1 − 2×" + q.toFixed(2) +
        " = <b>" + comp.toFixed(2) + "</b>。" +
        "40 次模拟中，|IV| > 4 的极端值 <b>" + out + "</b> 个（图中截断在 ±4）；" +
        "截断后均值 " + mean.toFixed(2) + "、SD " + sd.toFixed(2) + "。" +
        "不依从概率越大，依从者越少、分母越接近 0，IV 估计越不稳定——" +
        "这正是弱工具变量问题，也是 Imbens–Rubin 提出参数化 CACE 的动机。";
    }
    na.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 依从者比例高（不依从概率小）时，竖线密集地围绕 1.0。
2. 依从者比例降到 ~10% 时，分母接近 0，个别估计会飞到 ±4 以外（图中截断）。
3. 均值未必偏，但**方差极大**——标准 IV 的抽样分布尾部很重，这是小依从层下的固有缺陷。

---

## 13.5 讨论：相似与不同

原书 13.5 的收尾论点：

**相似**：许多因果推断问题可写成缺失数据问题。看似不同的假定——MAR 与无未测量混杂/条件可交换性——其实密切相关；从一个领域发展的方法可以应用到另一个领域；13.1 节甚至显示，初看不同的方法（g 公式与 MI）有时**完全相同**。

**不同**（Ding and Li, 2018）：

1. **目标不同**：因果推断比的是两种处理版本下的潜在结局；缺失数据方法关心的是全数据/完整数据分布的某个参数。后者有时有因果解释，但很多研究里没有。
2. **缺失模式的结构不同**：因果推断的缺失模式（表 13.1）简单、高度结构化（每人恰好缺一个潜在结局）；常规缺失可以出现在多个变量上、模式复杂。
3. **联合分布的可估性不同**：因果推断里 \(Y^0,Y^1\) 永不同时观测，谈不上估联合分布；缺失数据问题在 MAR 下一般能估所研究变量的联合分布。

**展望**：把 IV、CACE 等问题视为缺失数据问题并构造 MI 估计，可以打开「既有潜在结局缺失、又有常规缺失」的场景之门——正如第 11 讲同时处理测量误差与缺失那样，用同一套 MI 机器把两类问题一起解决。

---

## 案例：一份因果推断 MI 分析计划

**情境（教学构造，非原书数据）**：一项观察性队列研究评估「他汀使用（\(Z\)）」对「5 年心血管事件（\(Y\)，二元）」的效应。混杂变量 \(X\) 包括年龄、性别、LDL、糖尿病、吸烟；其中 LDL 缺失 18%、吸烟缺失 12%，\(Z\) 完全观测。研究者希望用倾向评分做 IPW。

1. **明确估计目标**：是要 ATE 还是 ATT？本案例取 ATE；同时报告 ATT 作为敏感性分析（第 12 讲权重部分对此有专门讨论）。
2. **写清假定**：(13.1) 无未测量混杂——需要临床论证「测得的 \(X\) 足以控制混杂」。这一步不可跳过；(13.1) 不可检验。
3. **填补策略**：用 MI 填补 \(X\) 的缺失值，填补模型为「观测混杂 + \(Z\) + \(Y\)」。若软件支持 SMC，按 (13.5) 的相容方式；否则因 \(Z\) 完全观测，采用「按 \(Z\) 分层填补」。
4. **倾向评分建模**：在每份填补数据内拟合 \(\operatorname{logit}P(Z=1|X)=\psi_0+\psi^TX\)，检查平衡性（标准化差异 < 0.1）。**不要**把缺失指示变量放进倾向评分模型（除非做敏感性分析，见 Seaman & White 的警告）。
5. **估计**：在每份填补数据内计算 IPW 估计，填补内方差用三明治（Lunceford and Davidian, 2004）；Rubin 规则合并。
6. **\(K\)**：先用 \(K_0=20\) 试点估 FMI，按第 14 讲 §14.6 定最终 \(K\)。因果推断场景 FMI 通常偏高（潜在结局「缺失」+ 常规缺失叠加）。
7. **敏感性分析**：(i) 含 \(Y\) vs 不含 \(Y\) 的填补模型（展示偏倚的方向）；(ii) ATE vs ATT；(iii) 截断极端权重的敏感性；(iv) 匹配 vs IPW（若用匹配，方差改用 Reiter 2008 修正）。
8. **报告**：估计目标、假定、填补模型、倾向评分模型、平衡性诊断、\(K\)、FMI、敏感性分析的完整结果。

---

## R 复算

脚本 `code/chapter-13.R`，全部**实际运行**（R 4.6.0，2026-11-19），下面是与脚本输出逐字一致的摘录。所有数据均为**教学构造，非原书数据**。

### 结果

```
=== 1. G 公式与 MI 的等价性（连续结局、X 完全观测） ===
教学构造：n = 2000，X ~ N(0,1)，P(Z=1|X) = expit(0.7 X)，
Y = 0.5 + 1.0 Z + 1.5 X + e，e ~ N(0,1)。真实 ATE = 1.000。
目标 E(Y^1)：g 公式用接受治疗者的结局模型对所有人预测；
MI 用同一模型对 Z=0 者填补 Y^1，再取全样本均值（K = 500）。

天真差：mean(Y|Z=1) - mean(Y|Z=0) = 1.9481
g 公式：E(Y^1) = 1.4873，E(Y^0) = 0.4495，ATE = 1.0377
MI：    E(Y^1) = 1.4880，E(Y^0) = 0.4491，ATE = 1.0389
MI 与 g 公式的差：0.0012（K = 500 的蒙特卡洛误差）

正则链接恒等式核对：治疗组拟合值的均值 = 治疗组 Y 的均值
  mean(fitted | Z=1) = 1.9590，mean(Y | Z=1) = 1.9590
这正是 (13.2) 与 (13.3) 相等的关键。

=== 2. 倾向评分 + 混杂因素缺失：填补模型漏掉 Y 的后果 ===
教学构造：n = 3000，X ~ N(0,1)，P(Z=1|X) = expit(0.8 X)，
Y = 1.0 Z + 1.5 X + e。真实 ATE = 1.000。X 以 50% 概率完全随机缺失。
R = 300 次重复，K = 10。方法：完整记录回顾（有 X 者）、
完整记录 IPW（仅用观测到 X 的人）、MI-Z（X ~ Z）、MI-ZY（X ~ Z + Y），
后者在每个填补数据集内拟合倾向评分并做 IPW（Hajek 形式）。

方法               均值   偏倚  经验SE  平均SE 覆盖率
完整记录 IPW      1.007    0.007     0.066     0.113    1.000
MI-Z（漏掉 Y）    1.530    0.530     0.056     0.085    0.000
MI-ZY（含 Y）      1.005    0.005     0.055     0.084    0.997

读法：完整记录 IPW 在 MCAR 下无偏但有效率损失；MI-Z 的填补值只保留
了 X|Z 的边际分布，个体层面的 X 被重新随机化，倾向评分无法再平衡真实 X，
偏倚约 0.5（未调整的天真差约 1.9）；MI-ZY 以 (Z,Y) 为条件，填补值携带结局信息，
在每个填补数据集内恢复条件可交换性，偏倚回到 0 附近。
这正是 Leyrat et al. (2019) 与 13.2.2 节结论的模拟版本：
填补混杂因素必须以观测混杂、Z 和 Y 同时为条件。

=== 3. 主要分层：朴素估计与 MI 估计（模拟练习 4） ===
教学构造：n = 800，X ~ N(0,1)；潜在生存 D0 ~ Bern(expit(-1.2+1.8X))，
D1 ~ Bern(expit(1.0+1.8X))，给定 X 独立；Y0 ~ N(1+1.2X,1)，
Y1 ~ N(2+1.2X,1)。真实总是生存者效应 = 1.000。随机分配 Z（各半）。
R = 300 次重复，K = 20。比较：全数据、朴素（D=1 者中按 Z 比较）、
MI（logistic D ~ Z + X，按 (13.6)）、MI-noX（只用 Z）。

方法                 均值   偏倚  经验SE 覆盖率
全数据（不可得）    0.999   -0.001     0.092    0.963
朴素（仅 D=1）     0.506   -0.494     0.156    0.103
MI：D ~ Z + X          1.001    0.001     0.157    0.997
MI：D ~ Z（无 X）    0.506   -0.494     0.162    0.587

读法：朴素比较只用到 D=1 的人，但两种治疗下存活下来的人群在 X 上不同，
偏倚很大；MI 用 X 填补未被观测的 D^{1-Z}，(13.6) 的加权差回到真值附近；
去掉 X 后（仅 D ~ Z），D0 与 D1 的跨世界独立假定退化为无条件独立，
填补模型无法区分不同 X 的个体，偏倚重新出现——与练习 4(g) 一致。

=== 4. 工具变量：ITT、接受治疗者比较与 IV 比率 ===
教学构造：n = 2000，Z 随机分配；依从类型依赖 X：
P(总是接受|X) = expit(-1.5+0.8X)，P(从不接受|X) = expit(-1.2-0.5X)，
其余为依从者。Y = 0.5 + 1.0 D + 1.5 X + e。真实 CACE = 1.000。
R = 1000 次重复；另做一个依从者仅约 11% 的弱工具变量设定。

设定 A：常规依从比例（真实 ITT ≈ 0.55 = 依从者比例，CACE = 1）
方法     均值  经验SD       2.5%      97.5%
ITT         0.547     0.084      0.381      0.718
naive       1.624     0.080      1.479      1.786
IV          0.997     0.145      0.711      1.286
平均依从者比例（分母）：0.549

设定 B：依从者很少（弱工具变量；真实 ITT ≈ 0.11，CACE 仍为 1）
方法     均值  经验SD       2.5%      97.5%
ITT         0.119     0.084     -0.040      0.289
naive       1.813     0.082      1.661      1.968
IV          1.003     0.698     -0.398      2.411
平均依从者比例（分母）：0.114

读法：ITT 估计的是『分配』的效应。设定 A 的依从者比例约 0.55，
CACE = 1 被稀释成 ITT 约 0.55；设定 B 的依从者比例约 0.11，ITT 约 0.11。
按实际接受治疗比较（naive）受未测量混杂影响，偏到 1.6–1.8。
IV 比率 = ITT / 依从者比例，两个设定下均值都回到 1 附近；
但设定 B 的经验 SD 从 0.15 涨到 0.70，2.5%–97.5% 分位宽度从 0.58 涨到 2.81——
弱工具变量（小依从层）下标准 IV 极不稳定：Imbens and Rubin (1997) 正是据此
提出改用参数化 CACE 估计。
```

### 结果解读

**第 1 节**：ATE 估计 1.038，与真值 1.0 的差距在 2000 样本的抽样误差内。g 公式与 MI 差 0.0012，这就是 \(K=500\) 的蒙特卡洛误差，随着 \(K\) 增大按 \(1/\sqrt K\) 缩小。恒等式核对行（1.9590 = 1.9590）是整个等价性推导的数值证明。天真差 1.95 说明混杂很强（\(X\) 同时驱动 \(Z\) 与 \(Y\)）。

**第 2 节**：三种方法的对照是本讲最重要的实践结论。完整记录 IPW 无偏但 SE 大（0.113 vs 0.084），因为丢掉一半样本。MI-Z 偏 0.53——它保留了 \(X\) 的边际分布，却丢掉了 \(X\) 与 \(Y\) 的关联，于是倾向评分无法再平衡真实 \(X\)；覆盖率 0。MI-ZY 偏 0.005，覆盖率 0.997。注意这里的 SE 是「经验 SE 0.055 vs 平均 SE 0.084」——平均 SE 明显大于经验 SE，说明我们的填补内方差（三明治）在这个设定下偏保守（部分原因是 MCAR 下完整数据 IPW 的方差结构，加上 Rub in 的 \(B\) 项）。这提醒：即使点估计对了，方差估计也值得单独核对。

**第 3 节**：全数据（不可得）0.999。朴素 0.506——偏了整整 0.49，因为它比较的是「在对照下存活的人」与「在活性下存活的人」，两群人的 \(X\) 分布不同（活性治疗让更多高 \(X\) 的人活下来）。MI（含 X）1.001，覆盖率 0.997。MI-noX 偏 0.494 且覆盖率 0.587——无 X 时填补模型无法利用 \(X\) 区分个体，(13.7) 退化为不可信的无条件独立。这正是练习 4(g) 的答案。

**第 4 节**：设定 A 的依从者比例 0.55，ITT 0.547 ≈ 0.55 × CACE。naive 偏到 1.62（未测量混杂 \(X\) 双向影响 \(D\) 与 \(Y\)）。IV 均值 0.997。设定 B 依从者 0.11，IV 均值仍 1.003，但 SD 从 0.145 涨到 0.698，分位区间宽度从 0.58 涨到 2.81。这就是弱工具变量的代价：**相合但极不精确**。Imbens–Rubin 的参数化方法正是用「ITT 不能大」这一信息来收缩这个方差。

**环境说明**：本机未安装 `riskRegression`/`prodlim`，`smcfcs` 也未安装。第 2 节的三明治方差、第 3 节的 logistic 后验抽样、第 4 节的 IV 都是**手写实现**（教学实现，不是原书代码）。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 13.1　随机化试验中的 MI（原书练习 1）</div>
<p>设 \(n=100\)，\(Y^0\sim N(\mu_0,\sigma^2)\)，\(Y^1\sim N(\mu_1,\sigma^2)\)，参数自选。随机分配 \(Z\)。<strong>(a)</strong> 由 \(Y=ZY^1+(1-Z)Y^0\) 生成 \(Y\)，计算两组样本均值之差。<strong>(b)</strong> 构造可观测量 \(Y^0,Y^1\)，用只有截距的正态填补模型、已知 \(\sigma^2\)、\(K=1000\) 次填补，估计均值差并与 (a) 比较。<strong>(c)</strong> 证明 \(K\to\infty\) 时 MI 估计依概率收敛于观测样本均值之差。<strong>(d)</strong> 对 \(K=1000\) 次填补用 Rubin 规则（假定两个样本均值独立、\(\sigma^2\) 已知），与 (a) 的方差比较。<strong>(e)</strong> 由 (d) 的结果导出 Rubin 方差与 (a) 方差的关系。</p>
<details><summary>展开答案</summary>
<div><p><strong>(b)</strong> 用已知 \(\sigma^2\)，MI-Z 的估计 = \((1/K)\sum_k[\overline{Y^1}^{(k)}-\overline{Y^0}^{(k)}]\)。由于 \(Y^0\) 只对 \(Z=0\) 的人缺失，\(\overline{Y^1}^{(k)}\) 里 \(Z=1\) 部分是观测值、\(Z=0\) 部分是 \(\hat\mu_1+\epsilon\)；当 \(K\to\infty\) 时噪声平均掉，等于「观测值 + 填补模型均值」的混合，与 (a) 的样本均值差**不同**（除非填补模型均值恰好等于观测均值，而 MCAR 下确实近似如此）。具体地，\(E[\overline{Y^1}^{(k)}]=\frac{n_1}{n}\overline{Y^1}_{\mathrm{obs}}+\frac{n_0}{n}\hat\mu_1\)，而 (a) 的 \(\overline{Y^1}\) 只用 \(n_1\) 个观测。两者在 MCAR 下期望相同，但**不是逐次相等**。</p>
<p><strong>(c)</strong> 由大数定律，\(K\to\infty\) 时填补噪声项 \(\frac{1}{nK}\sum_k\sum_{i:Z_i=0}\epsilon_i^{(k)}\to 0\)。所以 MI 估计 \(\to\frac1n\sum_i[Z_iY_i+(1-Z_i)\hat\mu_1]-\frac1n\sum_i[(1-Z_i)Y_i+Z_i\hat\mu_0]\)。在 MCAR 且网格是「只有截距」时，\(\hat\mu_1=\overline{Y}_{\mathrm{obs}}\)、\(\hat\mu_0=\overline{Y}_{\mathrm{obs}}\)（用各组的观测均值），代入即得 \(\overline{Y}_{Z=1}-\overline{Y}_{Z=0}\)。注意：这里要求填补模型**只用对应组的观测值**——这正是「只有截距」且按组填补的含义。</p>
<p><strong>(d)(e)</strong> 在第 \(k\) 份数据里 \(\hat\theta_k=\hat\mu_1^{(k)}-\hat\mu_0^{(k)}\)，填补内方差 \(W_k=\sigma^2/n_1+\sigma^2/n_0\)（假定独立、\(\sigma^2\) 已知）。\(K\to\infty\) 时 \(B=\operatorname{var}(\hat\theta_k)\to 0\)（噪声平均掉），所以 Rubin 方差 \(T=W+(1+1/K)B\to W\)。(a) 的方差是 \(\sigma^2/n_1+\sigma^2/n_0\)——**两者相同**。这是一个重要的教学点：当 \(\sigma^2\) 已知、填补模型不含未知参数时，\(B\to 0\)，Rubin 方差退化为填补内方差，与完整数据方差一致。若 \(\sigma^2\) 未知（要估），则 \(B>0\)，Rubin 方差会略大于 (a)。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.2　用倾向评分作填补（原书练习 2）</div>
<p><strong>(a)</strong> \(n=10000\)，2000 人治疗（\(Z=1\)）、8000 人对照（\(Z=0\)）；\(X\mid Z\sim N(0.5Z,1)\)，\(Y\mid X,Z\sim N(X+Z,1)\)。<strong>(b)</strong> 解析给出 ATE 与 ATT 的真值。<strong>(c)</strong> 按 \(X\) 匹配估计 ATT，与解析值比较。<strong>(d)</strong> 设 \(X\) 对所有人缺失，但已知 \(X\mid Z\sim N(0.5Z,1)\)，据此单次填补 \(X\) 后按填补值匹配，解释差异。<strong>(e)</strong> 由真实 DGP 导出 \(X\mid Z,Y\)，重新单次填补并匹配。</p>
<details><summary>展开答案</summary>
<div><p><strong>(b)</strong> \(E(Y^1)=E[X+1]=0.5+1=1.5\)（\(E[X|Z=1]=0.5\)）；\(E(Y^0)=E[X|Z=0]=0\)。ATE = 1.5。ATT = \(E(Y^1-Y^0|Z=1)\)。给定 \(Z=1\)：\(Y^1=X+1+e\)，\(Y^0=X+e'\)（同一 \(X\)，不同噪音；\(e,e'\) 独立）。所以 \(E(Y^1-Y^0|Z=1)=1\)。**ATT = 1，ATE = 1.5**——两者不同，因为 \(X\) 与 \(Z\) 相关。</p>
<p><strong>(c)</strong> 按 \(X\) 最近邻匹配（1:1）估 ATT。样本内应接近 1。注意匹配估计量瞄准 ATT，不是 ATE。</p>
<p><strong>(d)</strong> 填补 \(X\mid Z\sim N(0.5Z,1)\)：治疗者填补为 \(0.5+e\)，对照者填补为 \(e\)。按填补值匹配——治疗者在填补空间的分布整体右移 0.5，所以最近邻大多把「高填补对照」配给「低填补治疗」……匹配后的 \(Y\) 差会怎样？由于 \(Y=X+Z+e\)，而 \(X\) 的填补**与真实 \(X\) 无关**（只有边际分布对），匹配对在真实 \(X\) 上完全错位，估计会偏。具体偏多少取决于匹配算法，但方向是**低估**：最近邻在填补空间里配到的对照有更高的真实 \(X\)，因而 \(Y^0\) 更大，差变小。</p>
<p><strong>(e)</strong> 由 \(Y=X+Z+e\)、\(X\mid Z\sim N(0.5Z,1)\)、\(e\sim N(0,1)\)：给定 \(Z,Y\) 时 \(X\mid Z,Y\sim N\left(\frac{1}{2}(0.5Z+Y-Z),\frac12\right)\)——即 \(X\mid Z,Y\sim N\left(\frac{Y-0.5Z}{2},\frac12\right)\)。用这个条件分布填补，匹配就恢复了真实 \(X\) 排序，ATT 回到 1 附近。这正是 13.2.2 的结论：**必须以 \(Y\) 为条件**。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.3　主要分层的填补——理论（原书练习 3）</div>
<p>证明 13.3.2 的 MI 算法在 (13.7)(13.8) 下给出总是生存者主要层效应的相合估计。假定 logistic 填补模型正确，\(n\to\infty\) 时 \(D^{1*}\sim f(D^1|X)\)、\(D^{0*}\sim f(D^0|X)\)。<strong>(a)</strong> 把活性组总是生存者的结局均值写成可估计形式；<strong>(b)</strong> 论证分母的表达式；<strong>(c)(d)(e)</strong> 逐项证明 (13.6) 的分子、分母相合；<strong>(f)</strong> 收尾。</p>
<details><summary>展开答案</summary>
<div><p><strong>(a)</strong> \(E(Y^1\mid D^0=1,D^1=1)\)。由贝叶斯与 (13.7)(13.8)：
\[
E(Y^1\mathbf 1\{D^1=1\}\mid D^0=1,X)=\cdots
\]
（原书 (13.12) 的形式。）关键分解是
\[
E\{Y^1\mathbf 1(D^1=1)\mid D^0=1,X\}
=\frac{E\{Y^1\mathbf 1(D^1=1)\mid X\}\,P(D^0=1\mid X)}{P(D^0=1,D^1=1\mid X)} .
\]
(13.7) 给出 \(P(D^0=1,D^1=1\mid X)=P(D^0=1\mid X)P(D^1=1\mid X)\)；(13.8) 给出 \(E\{Y^1\mathbf 1(D^1=1)\mid D^0=1,X\}=E\{Y^1\mathbf 1(D^1=1)\mid X\}\)。</p>
<p><strong>(b)</strong> 分母 \(P(D^0=1,D^1=1)=E[P(D^0=1|X)P(D^1=1|X)]\)——由 (13.7) 与全期望。</p>
<p><strong>(c)(d)(e)</strong> 在每份填补数据上：\(Z=1\) 且 \(D^{0*}=1,D^1=1\) 的人构成活性组的「填补后总是生存者」；由 \(n\to\infty\) 时 \(D^{0*}\) 从 \(f(D^0|X)\) 抽取，该集合的比例相合于 \(E[Z\,P(D^0=1|X)P(D^1=1|X)]\)，分子相合于 \(E[ZY^1\mathbf 1(D^1=1)P(D^0=1|X)]\)。由 (a) 的分解，商即 \(E(Y^1|D^0=D^1=1)\)。对照侧对称。</p>
<p><strong>(f)</strong> 两份相合估计相减，得 \(E(Y^1-Y^0|D^0=D^1=1)\)；Rubin 规则合并后仍相合。注意：这里的相合性是**在模型正确、假定成立的条件下**；两条跨世界假定不可检验，所以「相合」的说服力有限。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.4　主要分层的填补——模拟（原书练习 4）</div>
<p>\(n=500\)，\(X\sim N(0,1)\)；\(D^0,D^1\) 独立地从 \(\operatorname{Bern}(\operatorname{expit}(\cdot))\) 生成；\(Y^0,Y^1\) 从正态生成。<strong>(a)</strong> 生成数据；<strong>(b)</strong> 用潜在结局算「全数据」估计；<strong>(c)</strong> 随机分配 \(Z\)（各半）构造可观测量；<strong>(d)</strong> 算朴素估计；<strong>(e)</strong> 重复 1000 次并配对 t 检验；(f) 实现 13.3.2 的 MI 算法重复模拟；(g) 把填补模型改为只有截距再比较。</p>
<details><summary>展开答案</summary>
<div><p>本讲 R 脚本第 3 节就是这道题的实现（\(n=800\)、\(R=300\)、\(K=20\)），结果见上文：全数据 0.999、朴素 0.506（偏 −0.49）、MI（D ~ Z + X）1.001（覆盖率 0.997）、MI-noX 0.506（覆盖率 0.587）。</p>
<p><strong>(e)</strong> 配对 t 检验：朴素估计与全数据估计的差显著异于 0（\(p<10^{-15}\)）。</p>
<p><strong>(f)</strong> MI 估计与全数据估计的差在蒙特卡洛误差内为 0。覆盖率 0.997 略高于标称 0.95——因为 \(D\) 是二元、样本中「填补后总是生存者」的人数少，方差估计偏保守。</p>
<p><strong>(g)</strong> 只有截距时，填补概率对所有 \(X\) 相同，等价于「随机重新分配 \(D^{1-Z}\)」。由于真实 \(D^0,D^1\) 都依赖 \(X\)，(13.7) 的无条件版本不成立，填补无法区分个体，偏倚回到朴素水平（0.506 vs 0.506）。这演示了：**如果跨世界假定只在给定 \(X\) 时成立，那么不用 \(X\) 的填补就是错的**。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.5　单调性为什么让 IV 估计目标等于 CACE</div>
<p>用「三类人」的分解重写 (13.9) 的分子与分母，证明在排除-限制与单调性下二者之比等于 CACE。若存在违逆者（defiers），结论会怎样？</p>
<details><summary>展开答案</summary>
<div><p>设三类人比例 \(p_a\)（总是接受者）、\(p_n\)（从不接受者）、\(p_c\)（依从者），\(p_a+p_n+p_c=1\)。分母 \(E(D|Z=1)-E(D|Z=0)=P(D^1=1)-P(D^0=1)\)。由单调性 \(D^1\ge D^0\)，\(P(D^1=1)-P(D^0=1)=P(D^1=1,D^0=0)=p_c\)。分子：由随机化，\(E(Y|Z=1)-E(Y|Z=0)=E(Y^{1,D_1})-E(Y^{0,D_0})\)。按类型分解，总是接受者 \(D_1=D_0=1\)，效应 \(Y^{1,1}-Y^{0,1}=0\)（排除-限制）；从不接受者 \(D_1=D_0=0\)，效应 \(Y^{1,0}-Y^{0,0}=0\)。只有依从者 \(D_1=1,D_0=0\)，效应 \(Y^{1,1}-Y^{0,0}\)。所以分子 \(=p_c\,E(Y^{1,1}-Y^{0,0}\mid \text{依从者})\)。比值 = CACE。</p>
<p><strong>有违逆者时</strong>：多出 \(D^1=0,D^0=1\) 一类，其效应是 \(Y^{1,0}-Y^{0,1}\)，方向与依从者相反（活性分配让他们不吃药、对照分配让他们吃药，符号反了）。分子变成「依从者效应 − 违逆者效应」的加权差，分母变成 \(p_c-p_d\)。比值不再是 CACE，而且可能分母接近 0 甚至为负。所以单调性不是技术性修饰，是识别的关键。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.6　弱工具变量的数量级</div>
<p>设 \(n=2000\)，\(P(Z=1)=0.5\)，依从者比例 \(p_c=0.1\)，\(\operatorname{var}(Y)=1\)，\(Z\) 与噪声独立。估计 (13.9) 的分母的标准误，并由此估计 IV 估计量的大致标准误。若 \(p_c=0.5\) 呢？</p>
<details><summary>展开答案</summary>
<div><p>分母 \(\hat\Delta_D=\overline{D}_{Z=1}-\overline{D}_{Z=0}\)。每组约 1000 人。\(E(D|Z=1)=p_a+p_c\)，\(E(D|Z=0)=p_a\)。组内方差约 \((p_a+p_c)(1-p_a-p_c)\approx 0.5\times0.5=0.25\)（取 \(p_a\approx0.45\)）。\(\mathrm{SD}(\hat\Delta_D)=\sqrt{0.25/1000+0.25/1000}\approx0.022\)。</p>
<p>IV 估计的近似 SE（delta 法）：\(\mathrm{SE}(\hat\beta_{IV})\approx\frac{1}{p_c}\mathrm{SE}(\hat\Delta_Y)\oplus\frac{\Delta_Y}{p_c^2}\mathrm{SE}(\hat\Delta_D)\)。\(\mathrm{SE}(\hat\Delta_Y)\approx\sqrt{1/1000+1/1000}=0.045\)。第一项 \(0.045/0.1=0.45\)；第二项 \(\Delta_Y\approx0.1\)，\((0.1/0.01)\times0.022=0.22\)。合计约 \(\sqrt{0.45^2+0.22^2}\approx0.50\)。这就是我们 R 输出里 SD 0.70 的量级（真实 DGP 的方差略大）。</p>
<p><strong>\(p_c=0.5\)</strong>：第一项 \(0.045/0.5=0.09\)；第二项 \((0.5/0.25)\times0.022=0.044\)。合计约 0.10。与 R 输出的 0.145 同量级。**SE 大约按 \(1/p_c\) 缩放**——依从者从 50% 降到 10%，SE 涨约 5 倍。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.7　(13.5) 的分解与「按 Z 分层填补」</div>
<p>证明 (13.5)：\(f(X|Z,Y)\propto f(X)P(Z|X)f(Y|X,Z)\)。说明为什么「按 \(Z\) 分层填补」是它的一个灵活近似，并指出它在什么情况下**不等价**于 (13.5)。</p>
<details><summary>展开答案</summary>
<div><p>由条件概率的链式法则：\(f(X,Z,Y)=f(X)P(Z|X)f(Y|X,Z)\)。两边除以 \(f(Z,Y)\) 得 \(f(X|Z,Y)=f(X)P(Z|X)f(Y|X,Z)/f(Z,Y)\)，即比例形式。</p>
<p><strong>按 Z 分层填补</strong>：在 \(Z=0\) 组内用 \(f(X|Y,Z=0)\)、在 \(Z=1\) 组内用 \(f(X|Y,Z=1)\) 填补。由 (13.5)，\(f(X|Y,Z=z)\propto f(X)P(Z=z|X)f(Y|X,Z=z)\)。分层填补实际上直接对 \(f(X|Y,Z=z)\) 建模（例如线性回归），不显式经过 \(P(Z|X)\)。两者等价当且仅当分层模型能正确表示 (13.5) 右端的形状。例如，若 \(P(Z|X)\) 是 logistic、\(f(Y|X,Z)\) 是线性正态，则 \(f(X|Y,Z)\) 一般**不是**线性正态——分层线性回归是近似。所以分层填补「灵活但不严格相容」；SMC 才是严格的相容方法。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.8　为什么匹配要用 Reiter (2008) 的修正</div>
<p>解释：为什么倾向评分**匹配**下 Rubin 规则的覆盖率会偏高，而**加权/分层**下不会？用第 11 讲 §11.4 的「不相容」概念回答。</p>
<details><summary>展开答案</summary>
<div><p>加权或分层时，实质模型（IPW 估计）用**全部**个体；填补模型也用全部个体。两者用的是同一批记录，congenial。Rubin 规则的 \(T=W+(1+1/K)B\) 在这种设定下近似无偏。</p>
<p>匹配时，倾向评分模型用全部个体拟合，但因果效应只用**匹配上的子集**估计。填补模型从全部个体学到的信息（例如匹配子集之外的 \(X\)-\(Y\) 关系）被「过度使用」了——估算效应时没有用到这部分信息，但填补时用了。这就是第 11 讲 §11.4 的「实质模型拟合于填补模型所用记录的子集」→ 不相容。结果是 Rubin 方差**低估**了真实不确定性（因为 \(B\) 项没有反映「匹配子集的选择」这一层变异），置信区间覆盖率**高于**标称（区间偏宽？——注意方向：Ségalas et al. 报告覆盖率**高于**标称，说明区间偏宽）。Reiter (2008) 的嵌套修正把「外部/额外一层」的不确定性拆出来，覆盖率回到标称附近。</p>
<p><strong>修正方向</strong>：这里的直觉是——匹配子集的选择本身是一个额外的随机性来源，普通 Rubin 规则把它算进了 \(W\) 还是 \(B\) 需要仔细处理；Reiter 的公式把两层抽样分开。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.9　g 公式与 MI 何时不等价</div>
<p>13.1.4 的等价性依赖于「正则链接」。举两个反例：(i) 结局是二元、用 logit 链接；(ii) 填补模型包含 \(Z\) 与 \(X\) 的交互而 g 公式不含。分别在每个反例里说明哪个估计量更合理。</p>
<details><summary>展开答案</summary>
<div><p><strong>(i) 二元结局 + logit</strong>：logit 是正则链接，所以「拟合值均值 = 观测均值」在**概率尺度**上仍成立——g 公式的 \(\frac1n\sum\hat p_i\) 与 MI 的观测+填补混合均值在 \(K\to\infty\) 时相等。但**风险差**的估计会不同：g 公式直接对 \(\hat p_i\) 求平均再取差；MI 是「观测 \(Y\) + 填补 \(Y\)」的均值差，两者在 \(K\to\infty\) 时也相等（因为都是概率尺度）。真正的差异出现在**比值型**度量（风险比、比值比）：g 公式对 \(\hat p_i\) 做非线性变换，MI 对 \(Y\) 做——两者不再相等。此时要明确估计目标。</p>
<p><strong>(ii) 交互项</strong>：若真实 DGP 有 \(Z\times X\) 交互，而 g 公式的模型漏了它，则 g 公式有模型误设偏倚；MI 若在填补模型里含交互，则填补更准，但分析阶段若仍用简单差，MI 的点估计会「继承」填补模型的灵活性——两者不同。一般来说，**填补模型应当比分析模型更灵活**（ congeniality 的反向：填补模型要包含所有分析可能用到的关系）。所以含交互的 MI 更稳健。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.10　边界与反例：什么时候 MI 因果推断会彻底失效</div>
<p>给出至少两个场景，说明即使 (13.1) 成立，MI 因果推断仍可能给出错误结论。提示：考虑填补模型误设、以及「潜在结局的缺失机制本身依赖潜在结局」。</p>
<details><summary>展开答案</summary>
<div><p><strong>场景 1：填补模型误设</strong>。若 \(f(Y^1|X)\) 的真实形式是强非线性（例如 \(Y^1=\exp(X)+e\)），而填补模型用了线性回归，则 \(Z=0\) 者的 \(Y^1\) 填补有系统偏倚。这个偏倚**不会因为 \(K\) 增大而消失**——它进入 \(B\) 项被当成「填补不确定性」，Rubin 方差反而掩盖了偏倚。诊断：用交叉验证或后验预测检查比较填补模型与观测数据的拟合。</p>
<p><strong>场景 2：潜在结局的缺失依赖潜在结局</strong>。假定额外有一个变量 \(W\)（例如「是否愿意参加随访」），它同时影响 \(Z\) 与 \(Y^1\)，但没被测量。此时 (13.1) 不成立——但**你无法从数据中知道**。这是无未测量混杂假定的根本困难：它是关于**未测量**变量的陈述。诊断：负对照（negative control）结局、E-value 敏感性分析。</p>
<p><strong>场景 3（进阶）</strong>：即使 (13.1) 成立，若 \(Y^0\) 与 \(Y^1\) 的**跨世界相关**被填补模型设为零（默认独立填补），则涉及跨世界对比的估计（例如 \(P(Y^1>Y^0)\)，个体层面的「受益概率」）会错。边际均值差不涉及跨世界相关，所以 ATE 安全；但个体层面的量不安全。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 潜在结局 / 反事实 | potential outcome / counterfactual | \(Y^1,Y^0\)，个体在不同处理下的结局 |
| 反事实一致性 | counterfactual consistency | \(Y=Y^Z\)；注意不是统计学「相合性」 |
| 平均因果效应 | average treatment effect (ATE) | \(E(Y^1-Y^0)\) |
| 治疗者中的平均效应 | average treatment effect in the treated (ATT) | \(E(Y^1-Y^0\mid Z=1)\) |
| 无未测量混杂 | no unmeasured confounding | (13.1)，条件可交换性 |
| 条件可交换性 | conditional exchangeability | 与无未测量混杂同义 |
| 跨世界假定 | cross-world assumption | 涉及无法同时观测的潜在结局的独立性 |
| 倾向评分 | propensity score | \(\pi(X)=P(Z=1\mid X)\) |
| 逆概率加权 | inverse probability weighting (IPW) | (13.4) |
| 平衡性质 | balancing property | 给定倾向评分后混杂分布在两组相同 |
| 匹配 | matching | 按倾向评分配对，瞄准 ATT |
| 不相容 | uncongeniality | 填补模型与实质模型的记录集/假定不一致 |
| g 公式 / g 计算 | g-formula / g-computation | 拟合结局模型后模拟潜在结局 |
| 主要分层 | principal stratification | 按基线后变量定义人群子集 |
| 主要层效应 | principal strata effect | 在层内定义的因果效应 |
| 总是生存者 | always-survivor | \(D^0=D^1=1\) |
| 依从者 | adherer / complier | \(D^0=0,D^1=1\) |
| 总是接受者 | always-taker | \(D^0=D^1=1\)（实际接受层面） |
| 从不接受者 | never-taker | \(D^0=D^1=0\) |
| 违逆者 | defier | \(D^0=1,D^1=0\) |
| 依从者平均因果效应 | complier average causal effect (CACE) | 依从者中的分配效应 |
| 工具变量 | instrumental variable (IV) | 随机分配 \(Z\) |
| 排除-限制 | exclusion restriction | \(Z\) 只经由 \(D\) 影响 \(Y\) |
| 单调性 | monotonicity | \(D^1\ge D^0\)，无违逆者 |
| 意向治疗 | intention to treat (ITT) | 按分配比较 |
| 伴随事件 | inter-current event | ICH E9(R1) 术语，如死亡 |
| 实质模型相容 | substantive model compatible (SMC) | 第 6 讲的填补框架 |
| 全条件设定 | full conditional specification (FCS) | 逐变量条件填补 |
| 两阶段最小二乘 | two-stage least squares | 纳入协变量的 IV 推广 |
| 边际可交换性 | marginal exchangeability | \(Z\perp\!\!\!\perp Y^{z,d}\) |
| 相关性 | relevance | \(Z\not\perp\!\!\!\perp D\) |
| 负对照 | negative control | 不应受处理影响的结局，用于检验混杂 |

## 易错点

1. **把反事实一致性与统计相合性混为一谈**。前者是「观测值 = 所接受处理下的潜在结局」，后者是「估计量随样本增大收敛到真值」。原书特意标注，考试/写作里常被误读。
2. **以为随机化试验里 MI 能提高精度**。没有辅助变量时，MCAR 下 MI 没有精度收益；有基线协变量时才有。
3. **以为 g 公式与 MI 永远等价**。等价性依赖正则链接；比值型度量、模型误设、交互项都会破坏它。
4. **在倾向评分分析里用不含 \(Y\) 的填补模型**。这是 Leyrat et al. (2019) 的核心警告——「倾向评分不涉及结局」听起来合理，但填补时需要 \(Y\) 来恢复个体层面的 \(X\)。
5. **把缺失指示变量放进倾向评分模型**。Qu & Lipkovich 的修正版只在 MNAR 下可能有益；MAR 且缺失依赖 \(Y\) 时有偏（Seaman & White, 2014）。
6. **用 Rubin 规则处理倾向评分匹配的方差**。匹配子集引起不相容，覆盖率偏高；应改用 Reiter (2008) 修正。
7. **在主要分层里把「存活者」当「总是生存者」**。观测到 \(D=1\) 不意味着另一种治疗下也会存活。
8. **以为 (13.7)(13.8) 可以检验**。它们是跨世界假定，只能用敏感性分析评估。
9. **不测 \(X\) 就做主要分层**。(13.7) 退化为 \(D^0\perp\!\!\!\perp D^1\)，几乎肯定不成立。
10. **把 IV 估计当 CACE 的「无假定」估计**。IV 估计目标等于 CACE 需要单调性（无违逆者）；有违逆者时比值不是 CACE。
11. **忽视弱工具变量**。依从者比例 10% 时 IV 的 SE 大约是 50% 时的 5 倍，分位区间宽得无法解释。
12. **以为「总是接受者存在」时 SMC-FCS 也能填补依从类别**。部分观测的 \(C\) 只取两个值，标准软件无法学出依从者类别。
13. **把 smcfcs 的实质模型设成倾向评分却不含 \(Y\)**。这等于宣称 \(Z\perp\!\!\!\perp Y\mid X\)（Eiset–Frydenberg 反例）。
14. **在 OM 与 PS 之间摇摆而不检查平衡**。倾向评分分析必须报告平衡性诊断（标准化差异）。
15. **把 (13.5) 当成「必须用 SMC」**。原书明确说标准软件不支持 (13.5)；按 \(Z\) 分层填补是合理近似。

## 原书问题记录

1. **13.1.2 的「协变量校正文献未从缺失数据视角看」**是作者观点（「据我们所知」），不是文献综述的定论。
2. **13.1.4 的「\(K\) 大时后验抽样对点估计毫无影响」**措辞略松：严格说是不影响点估计的**期望**；单次实现会波动。
3. **13.2.2 对 Westreich et al. 的「Rubin 规则不能用」**，原书用练习 1 反驳；正文没有明确说「Westreich 的建议是错的」，读者容易误以为自助法是必须的。
4. **13.2.2 末尾的「Reiter (2008) 修正使覆盖率更接近标称」**——Ségalas et al. 报告的是**覆盖率高于标称**（区间偏宽），修正后回到标称。方向容易记反。
5. **13.3.1 的 \(D\) 编码**：原文「\(D=0\) 表示死亡」，与常见的 \(D=1\) 表示事件相反。读公式时要小心。
6. **13.3.2 的算法步骤 (b)**：填补 \(D^{1(k)*}\) 时用的是 \(\alpha_0^*+\alpha_1^*+\alpha_2^{*T}X\)（即 \(Z=1\) 的线性预测），填补 \(D^{0(k)*}\) 时用 \(\alpha_0^*+\alpha_2^{*T}X\)。原书排版里两式的下标容易混。
7. **13.4.1 的 IV 假定第三条「\(Z\perp\!\!\!\perp Y^{z,d}\)」**：严格说应是「\(Z\perp\!\!\!\perp Y^{z,d}\)」对所有 \(z,d\)；原书缩写成一个式子，初学者容易只对实际接受的 \(d\) 理解。
8. **13.4.2 的「标准 IV 估计量隐式基于密度估计」**：Imbens–Rubin 的原始论证更细（涉及潜在结局密度的识别），原书的概述省略了识别步骤。
9. **原书图 13.1 的 DAG**：只画了 \(U\to D\)、\(U\to Y\)、\(Z\to D\)、\(D\to Y\)，没有画 \(Z\) 与 \(Y\) 之间的直接箭头——这是排除-限制的图形表达。读者若不知道「缺箭头 = 假定无直接效应」，会以为图画漏了。
10. **13.5 的「缺失模式简单且高度结构化」**：这是相对的说法；纵向研究里潜在结局的缺失模式可以很复杂。

## 复习清单

- [ ] 我能写出反事实一致性假定，并说明它与统计相合性的区别。
- [ ] 我能把 (13.1) 翻译成 MAR 语言，并解释这个等价关系为什么重要。
- [ ] 我能推导 (13.2) 与 (13.3)，并指出两者相等的关键恒等式。
- [ ] 我能解释为什么随机化试验里 MI 没有精度收益（无辅助变量时）。
- [ ] 我能写出 IPW 估计量 (13.4) 并复述其相合性证明的四行。
- [ ] 我知道匹配估计量瞄准 ATT 而非 ATE。
- [ ] 我能复述 Qu & Lipkovich、Seaman & White、Mitra & Reiter、Leyrat et al. 的结论链条。
- [ ] 我能用「极端情形」解释为什么填补混杂必须包含 \(Y\)。
- [ ] 我能写出 (13.5) 的分解，并解释「按 Z 分层填补」何时是合理近似。
- [ ] 我能说明 Eiset–Frydenberg 反例的错误在哪里。
- [ ] 我能实现 13.3.2 的算法并写出 (13.6)。
- [ ] 我能写出 (13.7)(13.8)，并解释为什么它们不可检验。
- [ ] 我能用四类人分解证明单调性下 IV 估计目标 = CACE。
- [ ] 我能解释为什么有违逆者时 IV 比值不是 CACE。
- [ ] 我能说明弱工具变量下 IV 的标准误大约按 \(1/p_c\) 缩放。
- [ ] 我能复述 Imbens–Rubin 参数化 CACE 与 Little–Yau 模型 (13.10)。
- [ ] 我能说出 (13.11) 中 \(\beta_{CZ}\) 的含义（\(X=0\) 的依从者中的效应）。
- [ ] 我能解释 SMC-FCS 为什么适合填补部分观测的 \(C\)。
- [ ] 我能说明「有总是接受者」时标准 SMC 软件为什么失效。
- [ ] 我能说出因果推断与缺失数据的三个主要差别（目标、缺失模式结构、联合分布可估性）。
- [ ] 我能区分「潜在结局缺失」与「常规缺失」，并说明 MI 能同时处理两者的意义。
- [ ] 我能说出至少两个 MI 因果推断失效的场景。

> **下一讲**：[第 14 章　在实践中使用多重填补（含附录 C）](14-using-mi-in-practice.html) —— 把全书的方法收束成一套可执行的工作流程：从数据审查、填补模型设定、\(K\) 的选择、诊断、到报告与敏感性分析。
