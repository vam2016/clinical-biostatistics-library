# 附录　极大似然与全书速查

## 学习目标

读完这一讲，你应该能够：

1. 写出有效得分 $u(\beta)=\dd\log L(\beta)/\dd\beta$，并说明为什么 MLE 满足 $u(\hat\beta)=0$；
2. 区分**期望信息** $-\E[\dd^2\log L/\dd\beta^2]$ 与**观测信息** $i(\beta)=-\dd^2\log L/\dd\beta^2$，并说出各自的用途；
3. 写出 $\var(\hat\beta)\approx i^{-1}(\hat\beta)$ 与 $\se(\hat\beta)=1/\sqrt{i(\hat\beta)}$；
4. 写出 LR、Wald、score 三种检验的统计量，并说明三者在什么意义下渐近等价、小样本下为什么不同；
5. 把一元的结论推广到向量：Hessian 矩阵 $H$、观测信息矩阵 $I=-H$、$\var(\hat{\bm\beta})\approx I^{-1}$；
6. 写出多元 Wald 统计量 $\hat{\bm\beta}'I(\hat{\bm\beta})\hat{\bm\beta}$ 与 score 统计量 $\bm u'(0)I^{-1}(0)\bm u(0)$，并说明为什么 score 检验**不需要拟合全模型**；
7. 用嵌套模型的 LR 检验比较 $p$ 与 $p+q$ 个参数的模型，并说明自由度为什么是 $q$；
8. 解释 Cox 偏似然为什么可以套用同一套理论，以及"信息"在偏似然下意味着什么；
9. 说清附录 B 五套数据各自适合练什么，以及哪些数据本教程**没有**（因而不能假装分析过）；
10. 用本讲末尾的公式总表与术语表快速查到全书任何一个公式或术语。

## 先修检查

- 第 1–16 讲的模型与推断（本讲是它们的统一收口）；
- 微积分：一阶/二阶偏导、链式法则、矩阵求逆；
- 线性代数：对称正定矩阵、特征值、二次型；
- 统计：正态极限、$\chi^2$ 分布、Wald 检验的基本思想；
- 第 17 讲的 R 语法（本讲会引用 `coxph`、`survreg` 的输出结构）。

> **一句话路线图**：A.1 一元 → A.2 向量 → A.3 三种检验 → A.4 模型比较 → B 五套数据 → 公式总表 → 术语总表。

> **本讲在全书的地位**：前面 16 讲各自造了一套工具，但所有工具都建立在**同一块地基**上——极大似然。附录 A 就是这块地基的施工图。读完之后，你应该能把 Cox 的 `coef`、`se`、`-2 log L`、`anova` 的 $p$ 值，以及 Weibull 的 `scale`、`Log(scale)`，全部追溯到 $u(\beta)$ 与 $i(\beta)$ 这两个量上。

---

## A.1 单个未知参数

### A.1.1 似然与对数似然

设 $n$ 个生存时间 $t_1,\dots,t_n$ 的联合密度（或对删失数据的似然）是未知参数 $\beta$ 的函数 $L(\beta)$。**极大似然估计** $\hat\beta$ 是使 $L$ 最大的值。

实际计算几乎总是用对数似然 $\ell(\beta)=\log L(\beta)$，因为：

- 乘积变求和，数值上不会下溢；
- 导数形式更简单；
- 最大值位置不变（$\log$ 单调）。

> **为什么可以只用对数**：$\log$ 是严格单调递增函数，所以 $\arg\max L=\arg\max \ell$。但**最大值的数值不同**——$L(\hat\beta)$ 与 $\ell(\hat\beta)$ 不是一回事。报告似然比时要小心：$2\{\ell(\hat\beta_1)-\ell(\hat\beta_2)\}$ 与 $2\{L(\hat\beta_1)-L(\hat\beta_2)\}$ 完全不同，后者没有意义。

### A.1.2 有效得分

$\ell(\beta)$ 对 $\beta$ 的一阶导数叫**有效得分**（efficient score）：

$$u(\beta)=\frac{\dd \ell(\beta)}{\dd\beta}=\frac{\dd\log L(\beta)}{\dd\beta}.$$

在正则条件下，$\hat\beta$ 满足

$$u(\hat\beta)=0. \tag{A.0}$$

> **"有效"是什么意思**：这个名字来自估计理论——得分函数是"最有效"的估计方程，它在所有正则估计方程中给出渐近方差最小的估计。日常使用中你只需要记住：**得分 = 对数似然的斜率**。斜率为零处就是 MLE。

### A.1.3 期望信息与观测信息

$\hat\beta$ 的渐近方差由

$$\left(-\E\left[\frac{\dd^2\log L(\beta)}{\dd\beta^2}\right]\right)^{-1} \tag{A.1}$$

给出，或等价地由

$$\left(\E\left[\left(\frac{\dd\log L(\beta)}{\dd\beta}\right)^2\right]\right)^{-1}$$

给出。两者在正则条件下相等（因为 $\E[u(\beta)]=0$，所以 $\var(u)=\E[u^2]=-\E[u']$）。

(A.1) 里的期望值叫**信息函数**（information function），因为它是二阶导数的期望，也叫**期望信息**。

当期望难以计算时，把二阶导数在 $\hat\beta$ 处直接取值：

$$\var(\hat\beta)\approx\left.-\frac{\dd^2\log L(\beta)}{\dd\beta^2}\right|_{\hat\beta}. \tag{A.2}$$

二阶导数本身叫 **Hessian**；它的负数叫**观测信息函数**：

$$i(\beta)=-\frac{\dd^2\log L(\beta)}{\dd\beta^2}.$$

于是

$$\var(\hat\beta)\approx\frac{1}{i(\hat\beta)},\qquad \se(\hat\beta)=\frac{1}{\sqrt{i(\hat\beta)}}.$$

> **期望信息 vs 观测信息：什么时候用哪个**
>
> | | 期望信息 | 观测信息 |
> |---|---|---|
> | 定义 | $-\E[\ell''(\beta)]$ | $-\ell''(\hat\beta)$ |
> | 依赖 | 需要对数据分布求期望，通常要先假定模型 | 只依赖手头这份数据的似然 |
> | 用途 | 理论推导、样本量计算、设计 | 实际拟合、软件默认输出 |
> | 优点 | 不随样本波动 | 不需要求期望，总能算 |
> | 缺点 | 模型错了就错 | 小样本下有偏 |
>
> **软件几乎都用观测信息**：`coxph` 的 `se(coef)`、`survreg` 的 `Std. Error` 都来自 $I^{-1}(\hat{\bm\beta})$。这也是为什么换一个 `ties=` 选项，标准误也会跟着变——观测信息变了。

### A.1.4 三种检验

检验 $H_0:\beta=0$：

| 检验 | 统计量 | 直观含义 |
|---|---|---|
| 似然比 (LR) | $-2\log L(0)-(-2\log L(\hat\beta))=2\{\ell(\hat\beta)-\ell(0)\}$ | 最大值与零点的**高度差** |
| Wald | $\hat\beta^2 i(\hat\beta)$ | 用 $\hat\beta$ 处的**曲率**把高度差二次近似 |
| Score | $\{u(0)\}^2/i(0)$ | 零点处的**斜率** |

三者在大样本下都服从 $\chi^2_1$（$H_0$ 下）。Wald 统计量等价于 $\hat\beta/\se(\hat\beta)$，后者渐近标准正态。

> **为什么 score 检验在流行病学里特别有用**：它只需要**在 $H_0$ 下**拟合模型（算 $u(0)$ 与 $i(0)$），不需要拟合全模型。在基因关联研究里，这意味着可以对几百万个 SNP 只拟合"无关联"模型，算一次得分就筛完——这是 GWAS 的计算基础。Cox 模型里，score 检验就是**log-rank 检验**（第 3 讲 3.14 节），这也解释了为什么 log-rank 只需要算零假设下的期望事件数。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 18.1　三种检验看的是同一条曲线的三个部位</p>
    <p class="viz-sub">乳腺癌数据（45 人）的指数模型，协变量为分组。纵轴是<strong>剖面对数似然</strong> $\ell_p(\beta)$——每个 $\beta$ 都把 $\lambda$ 优化掉。拖动 $\beta$：看切线斜率 $u(\beta)$、曲率 $i(\beta)$ 如何变化。勾选"二次近似"看 Wald 检验的几何含义：它用 $\hat\beta$ 处的抛物线代替真实曲线。LR 看<strong>高度差</strong>，Wald 看<strong>抛物线的高度差</strong>，Score 看<strong>零点的斜率</strong>。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ml-beta">当前 $\beta$</label>
        <input type="range" id="ml-beta" min="-0.5" max="2.2" step="0.01" value="0">
        <output id="ml-beta-val">0.00</output>
      </div>
      <div class="ctl">
        <label for="ml-quad">显示</label>
        <select id="ml-quad">
          <option value="both" selected>切线 + 抛物线</option>
          <option value="tan">只要切线</option>
          <option value="quad">只要抛物线</option>
          <option value="none">都不要</option>
        </select>
      </div>
      <div class="ctl">
        <label>&nbsp;</label>
        <button id="ml-reset" class="btn">跳到 MLE</button>
      </div>
    </div>
    <div id="ml-chart"></div>
    <div class="viz-readout" id="ml-read"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ml-chart");
    if (!host) return;
    var sBeta = document.getElementById("ml-beta");
    var out = document.getElementById("ml-beta-val");
    var selQ = document.getElementById("ml-quad");
    var btn = document.getElementById("ml-reset");
    var read = document.getElementById("ml-read");

    var D = (window.SurvData && window.SurvData.breast) ? window.SurvData.breast : null;
    if (!D) { host.innerHTML = "<p class='muted'>数据未加载</p>"; return; }
    var obs = [];
    (D.negative || []).forEach(function (r) { obs.push({ t: r[0], d: r[1], x: 0 }); });
    (D.positive || []).forEach(function (r) { obs.push({ t: r[0], d: r[1], x: 1 }); });

    var Dtot = obs.reduce(function (s, o) { return s + o.d; }, 0);

    /* 剖面对数似然：给定 beta，lambda_hat = D / sum(t_i exp(beta x_i)) */
    function prof(beta) {
      var den = 0;
      obs.forEach(function (o) { den += o.t * Math.exp(beta * o.x); });
      var lam = Dtot / den;
      var ll = 0;
      obs.forEach(function (o) {
        if (o.d === 1) ll += Math.log(lam) + beta * o.x;
      });
      ll -= Dtot;              /* -lam * sum(t exp(beta x)) = -D */
      return { ll: ll, lam: lam };
    }

    /* 数值导数 */
    function d1(b, h) { h = h || 1e-4; return (prof(b + h).ll - prof(b - h).ll) / (2 * h); }
    function d2(b, h) { h = h || 1e-4; return (prof(b + h).ll - 2 * prof(b).ll + prof(b - h).ll) / (h * h); }

    /* 找 MLE：黄金分割 */
    var lo = -2, hi = 4;
    for (var k = 0; k < 80; k++) {
      var m1 = lo + (hi - lo) * 0.382, m2 = lo + (hi - lo) * 0.618;
      if (prof(m1).ll > prof(m2).ll) hi = m2; else lo = m1;
    }
    var bhat = (lo + hi) / 2;
    var llhat = prof(bhat).ll;
    var ihat = -d2(bhat);

    var LR = 2 * (llhat - prof(0).ll);
    var Wald = bhat * bhat * ihat;
    var u0 = d1(0);
    var i0 = -d2(0);
    var Score = u0 * u0 / i0;

    var pts = [];
    for (var b = -0.5; b <= 2.2001; b += 0.02) {
      pts.push([b, prof(b).ll - llhat]);      /* 以最大值为 0 */
    }
    var ymin = Math.min.apply(null, pts.map(function (p) { return p[1]; }));

    function draw() {
      host.innerHTML = "";
      var beta = +sBeta.value;
      out.textContent = beta.toFixed(2);
      var cur = prof(beta).ll - llhat;
      var slope = d1(beta);
      var curv = -d2(beta);
      var se = curv > 0 ? 1 / Math.sqrt(curv) : NaN;

      var c = new window.Surv.Chart(host, {
        height: 300,
        xLabel: "β（log HR，阳性 vs 阴性）",
        yLabel: "剖面 log L − 最大值",
        yDomain: [ymin * 1.05, 0.35],
        xDomain: [-0.5, 2.2],
        yTicks: 5, xTicks: 6,
        yFormat: function (v) { return v.toFixed(1); },
      });
      c.setScales(pts.map(function (p) { return p[0]; }), pts.map(function (p) { return p[1]; }));
      c.axes();
      c.hline(0, { color: "var(--ink-3)", dash: "3 3" });
      c.line(pts, { color: "var(--series-1)", width: 2.4 });

      /* MLE 与 H0 */
      c.vline(bhat, { color: "var(--ink-3)", dash: "5 4", label: "MLE" });
      c.dots([[bhat, 0]], { color: "var(--series-1)", r: 5.5 });
      c.vline(0, { color: "var(--series-2)", dash: "5 4", label: "H₀: β=0" });
      c.dots([[0, prof(0).ll - llhat]], { color: "var(--series-2)", r: 5 });

      var mode = selQ.value;
      if (mode === "tan" || mode === "both") {
        var x1 = beta - 0.5, x2 = beta + 0.5;
        c.line([[x1, cur + slope * (x1 - beta)], [x2, cur + slope * (x2 - beta)]],
               { color: "var(--series-3)", width: 1.8, dash: "6 4" });
        c.dots([[beta, cur]], { color: "var(--series-3)", r: 4.5 });
      }
      if (mode === "quad" || mode === "both") {
        var q = [];
        for (var z = -0.5; z <= 2.2001; z += 0.02) {
          q.push([z, -0.5 * ihat * (z - bhat) * (z - bhat)]);
        }
        c.line(q, { color: "var(--series-2)", width: 1.8, dash: "4 4" });
      }

      var msg = "";
      if (Math.abs(beta - bhat) < 0.02) msg = "此处斜率 = 0，正是 MLE 的定义。";
      else if (slope > 0) msg = "斜率为正：往右走似然还在升高。";
      else msg = "斜率为负：往左走似然更高。";

      read.innerHTML =
        '<div><span class="k">β</span> <b>' + beta.toFixed(3) + '</b>　' +
        '<span class="k">ℓ(β) − ℓ̂</span> <b>' + cur.toFixed(4) + '</b>　' +
        '<span class="k">u(β)</span> <b>' + slope.toFixed(3) + '</b>　' +
        '<span class="k">i(β)</span> <b>' + curv.toFixed(3) + '</b>　' +
        '<span class="k">1/√i</span> <b>' + (isFinite(se) ? se.toFixed(3) : "—") + '</b></div>' +
        '<div class="muted">' + msg + '　（点"跳到 MLE"看 $u=0$。）</div>' +
        '<div style="margin-top:.5rem"><span class="k">MLE β̂</span> <b>' + bhat.toFixed(4) +
        '</b>　<span class="k">i(β̂)</span> <b>' + ihat.toFixed(3) +
        '</b>　<span class="k">se</span> <b>' + (1 / Math.sqrt(ihat)).toFixed(4) + '</b></div>' +
        '<div><span class="k">LR</span> <b>' + LR.toFixed(3) + '</b>　' +
        '<span class="k">Wald</span> <b>' + Wald.toFixed(3) + '</b>　' +
        '<span class="k">Score</span> <b>' + Score.toFixed(3) + '</b>　' +
        '<span class="k">p(LR)</span> <b>' + (1 - window.Surv.pchisq(LR, 1)).toFixed(4) + '</b></div>' +
        '<div class="muted">三个统计量都检验 $H_0:\\beta=0$，渐近等价但小样本下不同：' +
        '本例 LR 4.36、Wald 3.66、Score 3.94。差异来自"用抛物线代替真实曲线"的误差。</div>';
    }

    sBeta.addEventListener("input", draw);
    selQ.addEventListener("change", draw);
    btn.addEventListener("click", function () { sBeta.value = bhat.toFixed(2); draw(); });
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **图 18.1 的验证**：页面内算出的 MLE $\hat\beta=0.9516$、$i(\hat\beta)=4.038$、$\se=0.4976$，与 `survreg(...dist="exponential")` 换算到 PH 尺度后的结果逐位一致；LR = 4.356、Wald = 3.657、Score = 3.942，与 `code/chapter-18.R` 的数值微分结果相同（Score 差 0.001，来自数值导数的步长）。

### A.1.5 三者的几何关系

把 $\ell(\beta)$ 在 $\hat\beta$ 处做二阶 Taylor 展开：

$$\ell(\beta)\approx \ell(\hat\beta)-\tfrac12 i(\hat\beta)(\beta-\hat\beta)^2.$$

在 $\beta=0$ 处取值：

$$\ell(\hat\beta)-\ell(0)\approx \tfrac12 i(\hat\beta)\,\hat\beta^2.$$

两边乘 2，就是 Wald 统计量。**所以 Wald 检验就是"用抛物线代替真实对数似然"的 LR 检验。**

- 曲线越接近抛物线，三者越接近；
- 曲线越不对称（小样本、强效应、参数接近边界），Wald 与 LR 差得越远；
- Score 用的是**零点**的斜率与曲率，与 Wald 用**顶点**的曲率不同——所以两者在曲线不对称时也会分开。

> **实践建议**：样本不大（事件数 < 50）或效应很强时，**优先报告 LR**。Wald 的 $p$ 值在这种情形下往往偏大（保守）或偏小，方向取决于不对称的方向。本讲例子里 Wald 的 $p=0.056$ 而 LR 的 $p=0.037$——一个"不显著"一个"显著"，足以改变结论。

---

## A.2 向量参数

### A.2.1 得分向量与 Hessian

设模型有 $p$ 个参数 $\bm\beta=(\beta_1,\dots,\beta_p)'$。MLE 是同时解 $p$ 个方程

$$\frac{\partial\log L(\bm\beta)}{\partial\beta_j}\bigg|_{\hat{\bm\beta}}=0,\qquad j=1,\dots,p.$$

把这些偏导排成列向量，就是**有效得分向量** $\bm u(\bm\beta)$，满足 $\bm u(\hat{\bm\beta})=\bm 0$。

二阶偏导排成 $p\times p$ 矩阵：

$$H(\bm\beta)=\left[\frac{\partial^2\log L(\bm\beta)}{\partial\beta_j\partial\beta_k}\right]_{j,k},$$

叫 **Hessian 矩阵**。它的负数

$$I(\bm\beta)=-H(\bm\beta)$$

叫**观测信息矩阵**。相应的**期望信息矩阵**的第 $(j,k)$ 元是

$$-\E\left[\frac{\partial^2\log L(\bm\beta)}{\partial\beta_j\partial\beta_k}\right].$$

### A.2.2 方差协方差矩阵

$$\var(\hat{\bm\beta})\approx I^{-1}(\hat{\bm\beta}).$$

$\hat\beta_j$ 的标准误是 $I^{-1}(\hat{\bm\beta})$ 的第 $(j,j)$ 个元素的平方根。

> **为什么不能只看对角元**：$I^{-1}$ 的对角元**不是** $1/I_{jj}$（除非 $I$ 是对角阵）。参数之间的相关会放大方差。第 17 讲里 Weibull 的 $\log\lambda$ 与 $\log\gamma$ 相关系数 $-0.87$，就是因为这个，`survreg` 报告的 $\se(\log\lambda)=0.90$ 远大于"只看对角元"会得到的值。

### A.2.3 多元的三种检验

检验 $H_0:\bm\beta=\bm 0$（全部参数为零）：

| 检验 | 统计量 | 自由度 |
|---|---|---|
| LR | $2\{\log L(\hat{\bm\beta})-\log L(\bm 0)\}$ | $p$ |
| Wald | $\hat{\bm\beta}'I(\hat{\bm\beta})\hat{\bm\beta}$ | $p$ |
| Score | $\bm u'(\bm 0)I^{-1}(\bm 0)\bm u(\bm 0)$ | $p$ |

> **注意 Wald 的形式**：是 $\hat{\bm\beta}'I\hat{\bm\beta}$，不是 $\sum_j\hat\beta_j^2 I_{jj}$。后者忽略了协方差，在参数相关时会给出错误的统计量。软件（`summary.coxph` 的 `z` 列）报的是**单个参数**的 Wald：$(\hat\beta_j/\se_j)^2$，其中 $\se_j$ 来自 $I^{-1}$ 的对角元——这是对的，因为它是"固定其他参数"的检验。

### A.2.4 嵌套模型的比较

设全模型有 $p+q$ 个参数，简约模型有 $p$ 个（即后 $q$ 个为零）。记全模型的估计为 $\hat{\bm\beta}_1$，简约模型为 $\hat{\bm\beta}_2$。检验

$$H_0:\beta_{p+1}=\cdots=\beta_{p+q}=0$$

用

$$2\{\log L(\hat{\bm\beta}_1)-\log L(\hat{\bm\beta}_2)\}\sim\chi^2_q.$$

> **为什么自由度是 $q$ 而不是 $p+q$**：两个模型都估计了前 $p$ 个参数，这部分在差值里抵消了。只有被约束的那 $q$ 个参数贡献自由度。
>
> **R 里怎么用**：`anova(fit_small, fit_big)` 或 `anova(fit_big)`（后者按加入顺序做序贯检验）。第 17 讲 17.4.4 节演示过序贯检验的**顺序依赖**——同一个模型换变量顺序，$p$ 值会变。要报告"调整后"的效应，用 `summary()` 的 Wald 或明确指定比较的模型。

> **LR 只适用于嵌套模型**。比较非嵌套模型（如 Weibull vs 对数正态）不能用 LR，要用 AIC/BIC（第 6 讲）或贝叶斯因子（第 16 讲）。

---

## A.3 偏似然为什么也能用这套理论

Cox 模型的偏似然 $L_p(\bm\beta)$ 不是完整数据的似然——它把基线风险 $h_0(t)$ 消掉了。但**只要把 $L_p$ 当作似然来用**，附录 A 的全部结论仍然成立：

- $\bm u_p(\bm\beta)=\partial\log L_p/\partial\bm\beta$ 是偏似然的有效得分；
- $I_p(\bm\beta)=-\partial^2\log L_p/\partial\bm\beta\partial\bm\beta'$ 是偏似然的观测信息；
- $\var(\hat{\bm\beta})\approx I_p^{-1}(\hat{\bm\beta})$；
- 三种检验用 $L_p$ 代替 $L$。

成立的原因是：在比例风险模型下，$(\hat{\bm\beta},\hat h_0)$ 的联合信息矩阵是**块对角**的——$\bm\beta$ 与 $h_0$ 的交叉信息为零。所以对 $h_0$ 做剖面（profile）不掉信息。这个结论的严格证明见 Cox & Hinkley (1974) 与 Andersen & Gill (1982)。

> **这解释了两件事**：
>
> 1. 为什么 `coxph` 的 `se(coef)` 可以直接从偏似然的 Hessian 算出来；
> 2. 为什么 Cox 的 AIC 只数 $\bm\beta$ 的个数——基线风险被剖面掉了，不算参数（第 17 讲 17.4.3）。
>
> **也解释了一个陷阱**：Cox 的 $-2\log L_p$ 与参数模型的 $-2\log L$ **不在同一个尺度上**。前者不含基线风险的似然贡献，后者含。所以两者的 AIC **不可比**（第 6 讲 6.1.5）。

---

## B.1 慢性活动性肝炎

### 数据

44 例患者随机分入泼尼松龙组与对照组，生存时间（月）见表 B.1。这是一个**历史性的反面教材**：试验因泼尼松龙组死亡更多而提前终止。

```r
pred  <- c(2, 2, 6, 3, 12, 4, 54, 7, 56, 10, 68, 22, 89, 28, 96, 29, 96, 32,
           125, 37, 128, 40)
pstat <- c(1, 1, 1, 1, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1)
ctrl  <- c(131, 41, 140, 54, 141, 61, 143, 63, 145, 71, 146, 127, 148, 140,
           162, 146, 168, 158, 173, 167, 181, 182)
cstat <- c(0, 1, 0, 1, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0)
hep <- data.frame(time = c(pred, ctrl), status = c(pstat, cstat),
                  trt = factor(rep(c("Prednisolone", "Control"), c(22, 22)),
                               levels = c("Control", "Prednisolone")))
```

> **录入注意**：表 B.1 是两列并排印刷的，读的时候要**按列**读，不是按行交叉读。上面的代码把两列分别录成 `pred` 与 `ctrl`，再拼接。如果按行读，44 个数字会错配成 22 对，整个分析就废了。这是从印刷表格录入数据最常见的错误。

### 分析（已运行）

```
n = 44  events = 22

               0  1
Control       14  8
Prednisolone   8 14

                n events median 0.95LCL 0.95UCL
trt=Control      22      8  168.0     146      NA
trt=Prednisolone 22     14   30.5      12      NA

Log-rank:   Chisq = 11.8 on 1 df, p = 0.00059
Peto-Peto:  Chisq = 13.6 on 1 df, p = 0.00023

Cox HR (Pred vs Control): 5.186  (1.837, 14.643)
-2 log L: 146.47 (null), 135.17 (fitted)

Weibull: AFT coef -1.915, scale 1.272
         PH beta 1.506, HR 4.507
         -2 log L 254.36

cox.zph: trt chisq 6.93, df 1, p = 0.0085
```

### 怎么读

1. **泼尼松龙有害**：HR = 5.19，即死亡风险是对照组的 5 倍多。这与现代认识一致——泼尼松龙对慢性活动性肝炎（尤其是自身免疫型之外的类型）可能有害。
2. **log-rank 与 Peto-Peto 都极显著**，但 Peto-Peto 的统计量更大（13.6 vs 11.8），说明**早期事件**的组间差异更明显。
3. **Cox 与 Weibull 的 HR 不同**（5.19 vs 4.51）。这不是错误：Cox 不假定基线形状，Weibull 假定风险单调。两者都在"有害"这个方向上，但数值差 15%。报告时应说明用的是哪个模型。
4. **`cox.zph` 的 $p=0.0085$**：比例风险假定**不成立**。也就是说，"HR = 5.19"这个单一数字并不能概括整个随访期——早期风险比可能更高，后期可能趋于 1。这时应该看分段 HR 或 RMST（第 11 讲）。

> **这个数据最适合练什么**：把"模型选择影响结论"这件事讲清楚。同一份数据，log-rank 说"极显著"，Cox 说"HR 5.2"，Weibull 说"HR 4.5"，`cox.zph` 说"PH 不成立"。四个陈述都对，但它们回答的问题不同。**报告时必须把模型、假定、检验都写出来**，不能只丢一个 $p$ 值。

---

## B.2 膀胱癌复发

### 数据

安慰剂对照试验，患者先经尿道切除浅表膀胱肿瘤，再随机分入安慰剂或噻替哌（thiotepa）。记录随机化时的初始肿瘤数与最大肿瘤直径。书中表 B.2 是**首次复发**的时间（月）。

`survival::bladder` 是同一试验的公开版本，但结构不同：

- 85 位患者（书中 86 位）；
- `bladder` 是**长格式**，每位患者最多 4 条记录（`enum` = 1,2,3,4）；
- 首次复发 = `enum == 1` 的那一行，`stop` 是时间，`event` 是状态。

```r
bl1 <- subset(bladder, enum == 1)
bl1$trt  <- factor(bl1$rx, levels = 1:2, labels = c("placebo", "thiotepa"))
bl1$time <- bl1$stop
```

> **坑**：`bladder1` 是另一个数据集（118 位患者、三种治疗、含 pyridoxine 组），**不是**书中的 B.2。`bladder`（长格式）与 `bladder1` 名字只差一个字符，含义完全不同。用之前先 `?bladder` 看清楚。

### 分析（已运行）

```
patients = 85  first recurrences = 47

           0  1
placebo   18 29
thiotepa  20 18

Cox model:
             coef exp(coef) se(coef)      z     p
trtthiotepa -0.518     0.596    0.316  -1.64 0.101
number       0.236     1.266    0.076   3.10 0.002
size         0.068     1.070    0.101   0.67 0.503

-2 log L: 372.48 (null), 362.82 (fitted)
concordance: 0.631

trt x size 交互: Chisq 2.06 on 1 df, p = 0.151

cox.zph: trt 0.76 (p=0.38), number 0.01 (p=0.92),
         size 0.07 (p=0.79), GLOBAL 0.83 (p=0.84)

Weibull PH: trt -0.612, number 0.254, size 0.059
            scale 1.284
```

### 怎么读

1. **噻替哌降低复发风险但未达显著**：HR = 0.596（0.321, 1.107），$p=0.10$。注意置信区间**跨 1**，但上界 1.107 离 1 不远——这是一个"证据不足"而非"证明无效"的结果。
2. **初始肿瘤数是最强的预后因素**：每多一个初始肿瘤，复发风险增加 27%（HR 1.27，$p=0.002$）。这在临床上合理——肿瘤负荷越大，残留越多。
3. **肿瘤大小不显著**（$p=0.50$）。与"数量比大小更重要"的临床直觉一致。
4. **交互不显著**（$p=0.15$）：没有证据说噻替哌的效应随肿瘤大小变化。
5. **PH 假定成立**：`cox.zph` 的全局 $p=0.84$，三个变量单独也都不显著。这是本章五套数据里 PH 假定最干净的一套。
6. **Weibull 与 Cox 一致**：trt 的 PH 系数 $-0.612$ vs Cox 的 $-0.518$，方向与量级一致。

> **这个数据最适合练什么**：完整的一套"Cox + 诊断 + 参数模型对照"流程。它也是唯一一套 PH 假定成立、可以放心报告单一 HR 的数据。

---

## B.3 黑鸭

### 数据

50 只雌性黑鸭，两个地点，1983 年 11 月至 1984 年 2 月。变量：生存时间（天）、状态（0 = 存活或失踪，1 = 死亡）、年龄组（0 = 当年生，1 = ≥1 岁）、体重（g）、翅长（mm）。

### 本教程的处理

**`survival` 包没有这份数据，书中表 B.3 也未随包提供。** 本教程**不伪造**它。

想练同样的分析，可以用 `survival::rats`：

```r
r <- rats
r$sexf <- factor(r$sex)
coxph(Surv(time, status) ~ rx + sexf + litter, data = r, ties = "breslow")
```

`rats` 是 300 只大鼠的肿瘤发生数据，含 `litter`（窝）、`rx`（处理）、`sex`。分析思路与 B.3 相同：

1. 主效应 Cox；
2. 年龄组与体重/翅长的交互（对应 `rx:sexf`）；
3. 非线性项：用 `pspline()` 或分段项检查体重/翅长的函数形式；
4. 若同一地点/窝的个体相关，加 `frailty()`。

> **诚实标注**：以上是**方法演示**，不是对书中 B.3 的复现。书中 B.3 的任何数字本教程都没有、也不会有。

---

## B.4 骨髓移植

### 数据

白血病患者骨髓移植后，移植物抗宿主病（GVHD）是潜在致死并发症。书中表 B.4 有 43 例患者。

### 本教程的处理

**`survival` 包没有书中那份 `bmt` 数据。** 本教程的 `data/bmt.csv` 是第 8 讲用的另一份 23 例数据（含 `patient/time/status/group/page/dage/precovery/ptime`），**不能**当作 B.4。

可用的替代：`survival::leukemia`（23 例，维持治疗 vs 不维持）：

```r
ml <- coxph(Surv(time, status) ~ x, data = leukemia, ties = "breslow")
```

真实输出（已运行）：`xMaintained` 的系数与标准误见 `code/chapter-18.R`。这份数据太小（23 例），只适合演示语法。

> **B.4 的分析要点**（即使没有数据也值得知道）：
>
> - GVHD 是**时变变量**——它在移植后才发生，不能当作基线协变量（第 8 讲的"不朽时间偏倚"）；
> - 正确做法：把 GVHD 作为 `tmerge` 构造的时变变量，或做 landmark 分析；
> - 若把"是否发生 GVHD"当作基线变量，会**系统性高估** GVHD 的保护效应（因为发生 GVHD 的人必须先活到发生的那一天）。

---

## B.5 慢性肉芽肿病

### 数据

128 例慢性肉芽肿病（CGD）患者，多中心试验，比较干扰素（interferon）与安慰剂，终点是首次严重感染的时间。`survival::cgd0` 是**宽格式**（每人一行），`survival::cgd` 是长格式（复发事件）。

### 分析（已运行）

```
n = 128  first infections = 44  centres = 13

Cox model:
                   coef exp(coef) se(coef)      z      p
treatfinterferon -1.155     0.315    0.343  -3.37 0.00076
age              -0.035     0.965    0.018  -1.92 0.055
sexffemale       -0.494     0.610    0.511  -0.97 0.333
inhautosomal      0.493     1.638    0.404   1.22 0.222
sterno           -1.090     0.336    0.753  -1.45 0.148

-2 log L: 388.23 (null), 370.76 (fitted)

Shared gamma frailty by centre:
  theta (coxph scale) = 5e-09  -> var(z) = 2e+08
  frailty Chisq = 1.6e-05, p = 0.94

Interval-censored version (checks at 90/180/270/360 days):
  (0,90]: 15   (90,180]: 37   (180,270]: 52
  (270,360]: 11   (360,Inf]: 13 (left-censored: 13)
  Weibull AFT coef 0.215 -> PH beta -0.634
  -2 log L 377.29
```

### 怎么读

1. **干扰素大幅降低感染风险**：HR = 0.315（0.161, 0.617），$p<0.001$。这是 CGD 试验的经典结果，也是干扰素被批准用于 CGD 的依据。
2. **年龄的效应边缘**（$p=0.055$）：年龄越大风险越低，但证据不强。
3. **中心间差异无法识别**：`frailty.gamma(center)` 的 $\theta$ 落在数值下界 $5\times10^{-9}$，等价于 $\var(z)\to\infty$。**注意这不是"没有中心差异"，而是"这个数据无法估计中心差异"**——13 个中心、44 个事件，平均每中心 3.4 个事件，信息严重不足。`coxph` 在这种情况下会给出边界值，不能解释为"$\theta=0$"。
4. **区间删失版本**：把精确时间换成"每 90 天检查一次"的区间，Weibull 的 PH 系数从 $-1.155$（Cox）变成 $-0.634$（区间 Weibull）。方向一致，但**幅度小了很多**——因为区间删失损失了信息，且 Weibull 假定与 Cox 不同。这不是"区间删失把效应变小了"，而是"两个模型回答的问题本来就不同"。

> **这个数据最适合练什么**：它是全书唯一一套能同时练 **Cox + 脆弱性 + 区间删失 + 复发事件** 的数据。`cgd`（长格式）还能练 AG 与 PWP（第 13 讲）。

### B.5 的建议练习（书中原题）

1. 选一个合适的模型，检查其充分性；
2. 检验治疗效应是否在中心间一致（`trt:frailty(center)` 或分层）；
3. 把精确时间人为改成 90/180/270/360 天的区间删失，用第 9 讲的方法重做，比较治疗效应；
4. 用 `Centre` 作共享脆弱性，比较参数模型与 Cox 的结论；
5. 算每个中心 180 天内的首次感染数，用第 11 讲的方法估计风险调整的 180 天感染率；
6. 拟合删失时间的 Weibull 模型，构造 IPCW 权重，比较加权与不加权 Cox（第 14、17 讲）。

> **第 6 题在本数据上的特别提醒**：`cgd` 的删失很少（44/128 有事件，其余删失），IPCW 权重会很大。权重的中位数可能接近 1，但最大值可能上百——这时加权 Cox 的有效样本量远小于 128，标准误会很大。报告时必须给出权重的分布，不能只报加权后的 HR。

---

## 全书公式速查

### 第 1–2 讲：基础与非参数

| 编号 | 公式 | 含义 |
|---|---|---|
| — | $S(t)=\P(T>t)=\exp\{-H(t)\}$ | 生存函数与累积风险 |
| — | $h(t)=\lim_{\Delta t\to0}\dfrac{\P(t\le T<t+\Delta t\mid T\ge t)}{\Delta t}$ | 风险函数 |
| — | $H(t)=\int_0^t h(u)\dd u$ | 累积风险 |
| — | $\hat S(t)=\prod_{t_{(j)}\le t}\left(1-\dfrac{d_j}{n_j}\right)$ | Kaplan–Meier |
| (2.4) | $\widehat{\var}\{\hat S(t)\}=\hat S(t)^2\sum_{t_{(j)}\le t}\dfrac{d_j}{n_j(n_j-d_j)}$ | Greenwood |
| — | $U=\sum_j(d_{1j}-e_{1j})$，$e_{1j}=d_j n_{1j}/n_j$ | log-rank 的得分 |
| — | $V=\sum_j\dfrac{n_{1j}n_{2j}d_j(n_j-d_j)}{n_j^2(n_j-1)}$ | log-rank 的方差 |

### 第 3–4 讲：Cox 模型

| 编号 | 公式 | 含义 |
|---|---|---|
| (3.1) | $h(t\mid\bm x)=h_0(t)\exp(\bm\beta'\bm x)$ | Cox 模型 |
| — | $\mathrm{HR}=\exp(\beta_j)$ | 风险比 |
| (3.5) | $L_p(\bm\beta)=\prod_{j}\dfrac{\exp(\bm\beta'\bm s_j)}{\left[\sum_{l\in R_j}\exp(\bm\beta'\bm x_l)\right]^{d_j}}$ | Breslow 偏似然 |
| (3.6) | $\ell_p(\bm\beta)=\sum_j\bm\beta'\bm s_j-d_j\log\left[\sum_{l\in R_j}e^{\bm\beta'\bm x_l}\right]$ | 对数偏似然 |
| (4.16) | $B=\bm S'\widehat{\var}(\hat{\bm\beta})\bm S$，$LD_i=B_{ii}$ | 似然位移 |
| — | $r_{Si}=\hat\beta'(\bm x_i-\bar{\bm x}_R)$ | Schoenfeld 残差 |

### 第 5–6 讲：参数模型

| 编号 | 公式 | 含义 |
|---|---|---|
| — | $h(t)=\lambda\gamma t^{\gamma-1}$，$S(t)=\exp(-\lambda t^\gamma)$ | Weibull |
| — | $\log T=\mu+\bm\alpha'\bm x+\sigma W$ | AFT 参数化 |
| (5.9) | $\beta_j=-\alpha_j/\sigma$ | AFT → PH |
| — | $h(t)=\lambda_j$，$t\in(a_{j-1},a_j]$ | 分段指数 |
| (6.4) | $\log h(t)=\bm\gamma'\bm B(t)$ | Royston–Parmar |

### 第 7 讲：参数模型诊断

| 编号 | 公式 | 含义 |
|---|---|---|
| — | $r_{Ci}=\hat H(t_i)$ | Cox–Snell 残差 |
| — | $r_{Di}=\mathrm{sign}(r_{Mi})\sqrt{-2[r_{Mi}+\delta_i\log(\delta_i-r_{Mi})]}$ | 偏差残差 |
| (7.5) | $r_{Mi}=\delta_i-r_{Ci}$ | 鞅残差 |

### 第 8 讲：时变变量

| 编号 | 公式 | 含义 |
|---|---|---|
| (8.1) | $h(t\mid\bar{\bm x}(t))=h_0(t)\exp\{\bm\beta'\bm x(t)\}$ | 时变 Cox |
| — | $L_p=\prod_j\dfrac{\exp\{\bm\beta'\bm x_j(t_j)\}}{\sum_{l\in R_j}\exp\{\bm\beta'\bm x_l(t_j)\}}$ | 时变偏似然 |

### 第 9 讲：区间删失

| 编号 | 公式 | 含义 |
|---|---|---|
| — | $L=\prod_i\{S(l_i)-S(u_i)\}$ | 区间删失似然 |
| — | $\hat S(t)=\sum_{j:t_j\le t}\hat\theta_j$ | Turnbull 的 NPMLE |
| (9.3) | $\theta_j^{(m+1)}=\dfrac1n\sum_i\dfrac{\alpha_{ij}\theta_j^{(m)}}{\sum_k\alpha_{ik}\theta_k^{(m)}}$ | Turnbull EM |

### 第 10 讲：脆弱性

| 编号 | 公式 | 含义 |
|---|---|---|
| (10.1) | $h(t\mid z)=z\,h_0(t)\exp(\bm\beta'\bm x)$ | 共享脆弱性 |
| (10.2) | $z\sim\Gamma(\theta,\theta)$，$\E(z)=1$，$\var(z)=1/\theta$ | gamma 脆弱性 |
| (10.6) | $S(t\mid z)=\exp\{-zH_0(t)e^{\bm\beta'\bm x}\}$ | 条件生存 |

### 第 11 讲：非比例风险

| 编号 | 公式 | 含义 |
|---|---|---|
| (11.1) | $\mathrm{RMST}(\tau)=\int_0^\tau S(t)\dd t$ | 限制平均生存时间 |
| (11.2) | $\widehat{\mathrm{RMST}}(\tau)=\sum_{j:t_{(j)}<\tau}(t_{(j+1)}-t_{(j)})\hat S(t_{(j)})$ | RMST 的估计 |
| — | $\mathrm{RAFR}=\dfrac{\text{observed events}}{\text{expected events}}$ | 风险调整的失败率 |

### 第 12 讲：竞争风险

| 编号 | 公式 | 含义 |
|---|---|---|
| (12.1) | $h_j(t)=\lim_{\Delta t\to0}\dfrac{\P(t\le T<t+\Delta t,J=j\mid T\ge t)}{\Delta t}$ | 病因特异性风险 |
| (12.4) | $F_j(t)=\int_0^t h_j(u)S(u)\dd u$ | 累积发病率 |
| (12.6) | $\bar h_j(t)=f_j(t)/\{1-F_j(t)\}$ | 亚分布风险 |
| — | $\hat F_j(t)=\sum_{t_{(k)}\le t}\hat S(t_{(k)}^-)\dfrac{d_{jk}}{n_k}$ | Aalen–Johansen |

### 第 13 讲：多重事件

| 编号 | 公式 | 含义 |
|---|---|---|
| (13.2) | $h(t\mid\mathcal F_{t^-})=h_0(t)\exp\{\bm\beta'\bm x(t)\}$ | AG 强度模型 |
| — | $h_{ij}(t)=h_{0j}(t)\exp\{\bm\beta'\bm x_i(t)\}$ | PWP（按事件数分层） |

### 第 14 讲：依赖性删失

| 编号 | 公式 | 含义 |
|---|---|---|
| (14.1) | $h_C(t\mid\bm x,z)=h_{C0}(t)\exp(\bm\gamma'\bm x+\phi z)$ | 删失的脆弱性模型 |
| — | $w_i=1/\hat S_C(t_i\mid\bm x_i)$ | IPCW 权重 |
| — | $C_\theta(u,v)=\P(U\le u,V\le v)$ | Copula |

### 第 15 讲：样本量

| 编号 | 公式 | 含义 |
|---|---|---|
| (15.1) | $d=4(z_{\alpha/2}+z_\beta)^2/\theta_R^2$ | 所需死亡数 |
| (15.2) | $d=4c(\alpha,\beta)/\theta_R^2$ | 用 $c$ 表的写法 |
| (15.9) | $S_N(t)=[S_S(t)]^{\psi}$ | 由生存率求 $\psi$ |
| (15.10) | $n=d/\P(\text{death})$ | 死亡数 → 患者数 |
| (15.11) | $\P(\text{death})=1-\frac1a\{f S(f)+\tfrac{a}{6}[S(f)+4S(f+a/2)+S(f+a)]\}$ | Simpson 三点 |

### 第 16 讲：贝叶斯

| 编号 | 公式 | 含义 |
|---|---|---|
| (16.1) | $\pi(\theta\mid\bm t)=\dfrac{L(\theta)\pi(\theta)}{\int L(\theta)\pi(\theta)\dd\theta}$ | Bayes 定理 |
| (16.5) | $L(\lambda)=\lambda^r\exp(-\lambda S)$ | 指数模型的似然 |
| (16.8) | $\lambda\mid\bm t\sim\Gamma(r,S)$ | 共轭后验 |
| (16.13) | $B_{01}=\dfrac{\P(\bm t\mid M_0)}{\P(\bm t\mid M_1)}$ | 贝叶斯因子 |
| (16.14) | $\mathrm{DIC}=\bar D+D(\bar\theta)-\bar D=2\bar D-D(\bar\theta)$ | DIC |
| (16.16) | $\mathrm{WAIC}=-2\,\mathrm{lppd}+2p_W$ | WAIC |

### 第 17 讲：R

| 任务 | 函数 | 关键参数 |
|---|---|---|
| 生存对象 | `Surv()` | `type="interval2"` / `(start,stop,status)` |
| KM | `survfit()` | — |
| log-rank | `survdiff()` | `rho=0` / `rho=1` |
| Cox | `coxph()` | **`ties="breslow"`** |
| 参数模型 | `survreg()` | `dist=` |
| 分段指数 | `survSplit()` + `glm(poisson)` | `offset(logt)` |
| 时变 | `tmerge()` / `tdc()` | — |
| 时变系数 | `tt()` | `tt=function(x,t,...)` |
| 区间删失 | `Surv(l,u,type="interval2")` | 左端点 0 → `NA` |
| 脆弱性 | `frailty.gamma()` | $\theta=1/\var(z)$ |
| 竞争风险 | `finegray()` + `coxph(weights=)` | `etype=` |
| 累积发病率 | `survfit(Surv(time,factor(cause)))` | `$pstate` |

---

## 术语总表

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程表 18.1　全书术语检索</p>
    <p class="viz-sub">输入英文或中文关键词过滤。共 132 条，覆盖第 1–17 讲出现的核心术语。这张表是<strong>查阅工具</strong>，不是新的教学内容——每个术语的完整解释在对应讲次。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex:1">
        <label for="gloss-q">检索</label>
        <input type="search" id="gloss-q" placeholder="例如：frailty、风险、Turnbull、censoring" style="width:100%">
      </div>
    </div>
    <div id="gloss-count" class="muted" style="margin:.25rem 0 .5rem">加载中…</div>
    <div id="gloss-table" style="max-height:420px;overflow:auto"><p class="muted">术语表需要 JavaScript 才能显示。</p></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var q = document.getElementById("gloss-q");
    var tbl = document.getElementById("gloss-table");
    var cnt = document.getElementById("gloss-count");
    if (!tbl) return;
    var G = [
      ["survival time","生存时间","从起点到事件发生的时间"],
      ["event","事件","研究中关心的终点"],
      ["censoring","删失","未观察到事件发生"],
      ["right censoring","右删失","只知道事件晚于某时刻"],
      ["left censoring","左删失","只知道事件早于某时刻"],
      ["interval censoring","区间删失","只知道事件落在某区间内"],
      ["administrative censoring","行政删失","随访期满导致的删失"],
      ["informative censoring","信息性删失","删失与事件风险相关"],
      ["non-informative censoring","非信息性删失","给定协变量后删失与事件独立"],
      ["dependent censoring","依赖性删失","删失依赖未观测因素"],
      ["hazard function","风险函数","瞬时事件发生率"],
      ["cumulative hazard","累积风险","风险函数的积分"],
      ["survival function","生存函数","$S(t)=P(T>t)$"],
      ["density function","密度函数","$f(t)=-S'(t)$"],
      ["Kaplan-Meier estimator","Kaplan-Meier 估计","乘积极限估计"],
      ["Nelson-Aalen estimator","Nelson-Aalen 估计","累积风险的非参数估计"],
      ["Greenwood formula","Greenwood 公式","KM 方差估计"],
      ["log-rank test","对数秩检验","Cox 模型的 score 检验"],
      ["Peto-Peto test","Peto-Peto 检验","加权 log-rank，早期事件权重高"],
      ["stratified test","分层检验","按层求和"],
      ["risk set","风险集","$t$ 时刻仍在观察中的人"],
      ["tied event times","结（并列时间）","多个事件同一时刻"],
      ["Breslow approximation","Breslow 近似","结处理，SAS 默认"],
      ["Efron approximation","Efron 近似","结处理，R 默认"],
      ["exact partial likelihood","精确偏似然","结处理，小样本用"],
      ["Cox model","Cox 模型","比例风险模型"],
      ["proportional hazards","比例风险","HR 不随时间变化"],
      ["hazard ratio","风险比","$\\exp(\\beta)$"],
      ["baseline hazard","基线风险","$h_0(t)$"],
      ["partial likelihood","偏似然","消掉基线后的似然"],
      ["efficient score","有效得分","对数似然的一阶导"],
      ["observed information","观测信息","负二阶导"],
      ["expected information","期望信息","负二阶导的期望"],
      ["Hessian matrix","Hessian 矩阵","二阶偏导矩阵"],
      ["standard error","标准误","估计量的标准差"],
      ["confidence interval","置信区间",""],
      ["Wald test","Wald 检验","$\\hat\\beta^2 i(\\hat\\beta)$"],
      ["score test","score 检验","$u(0)^2/i(0)$"],
      ["likelihood ratio test","似然比检验","$2\\{\\ell(\\hat\\beta)-\\ell(0)\\}$"],
      ["deviance","偏差","$-2\\log L$"],
      ["AIC","赤池信息准则","$-2\\ell+2q$"],
      ["BIC","贝叶斯信息准则","$-2\\ell+q\\log n$"],
      ["martingale residual","鞅残差","$\\delta_i-\\hat H(t_i)$"],
      ["deviance residual","偏差残差","鞅残差的正态化"],
      ["score residual","得分残差","影响诊断的原料"],
      ["Schoenfeld residual","Schoenfeld 残差","PH 诊断"],
      ["dfbeta","Δβ","单点对系数的影响"],
      ["likelihood displacement","似然位移","$LD_i$"],
      ["influence diagnostics","影响诊断","找主导结论的点"],
      ["concordance","一致性","Harrell's $c$"],
      ["explained variation","解释变异","$R^2$ 系列"],
      ["Royston D","Royston D 统计量","可分离度"],
      ["calibration","校准","预测概率与实际频率的一致性"],
      ["discrimination","区分度","排序能力"],
      ["accelerated failure time","加速失效时间","AFT 模型"],
      ["AFT","加速失效时间模型","$\\log T=\\mu+\\alpha'x+\\sigma W$"],
      ["time ratio","时间比","AFT 的 $\\exp(\\alpha)$"],
      ["scale parameter","尺度参数","$\\sigma$"],
      ["shape parameter","形状参数","$\\gamma$"],
      ["Weibull distribution","Weibull 分布","同时是 PH 与 AFT"],
      ["exponential distribution","指数分布","$\\gamma=1$ 的 Weibull"],
      ["log-normal distribution","对数正态分布",""],
      ["log-logistic distribution","对数逻辑分布","比例优势"],
      ["proportional odds","比例优势","logit 尺度上的线性"],
      ["Gompertz distribution","Gompertz 分布","风险指数增长"],
      ["piecewise exponential","分段指数","每段常数风险"],
      ["restricted cubic spline","受限三次样条",""],
      ["B-spline","B 样条",""],
      ["Royston-Parmar model","Royston-Parmar 模型","灵活参数模型"],
      ["Cox-Snell residual","Cox-Snell 残差","$\\hat H(t_i)$"],
      ["time-dependent variable","时变变量","协变量随时间变"],
      ["time-dependent coefficient","时变系数","$\\beta(t)$"],
      ["counting process","计数过程","$(start,stop,status)$ 格式"],
      ["internal time-dependent variable","内部时变变量","由个体自身过程决定"],
      ["external time-dependent variable","外部时变变量","与个体过程无关"],
      ["immortal time bias","不朽时间偏倚","把未来信息当基线"],
      ["landmark analysis","landmark 分析","固定时点后重新分组"],
      ["joint model","联合模型","纵向 + 生存"],
      ["Turnbull estimator","Turnbull 估计","区间删失 NPMLE"],
      ["NPMLE","非参数极大似然估计",""],
      ["EM algorithm","EM 算法","期望最大化"],
      ["current status data","现况数据","只知事件是否已发生"],
      ["frailty","脆弱性","随机效应"],
      ["shared frailty","共享脆弱性","同组共用一个 $z$"],
      ["individual frailty","个体脆弱性","每人一个 $z$"],
      ["gamma frailty","gamma 脆弱性","$\\var(z)=1/\\theta$"],
      ["log-normal frailty","对数正态脆弱性",""],
      ["intraclass correlation","组内相关","ICC"],
      ["median survival time","中位生存时间","$S(t)=0.5$ 的 $t$"],
      ["restricted mean survival time","限制平均生存时间","RMST"],
      ["RMST","限制平均生存时间","$\\int_0^\\tau S$"],
      ["hazard ratio plot","风险比图",""],
      ["log-cumulative hazard plot","对数累积风险图","检验 PH 的图"],
      ["Kaplan-Meier plot","KM 曲线",""],
      ["number at risk","风险人数","KM 图下方的一行"],
      ["competing risks","竞争风险","多个互斥终点"],
      ["cause-specific hazard","病因特异性风险",""],
      ["cumulative incidence function","累积发病率函数","CIF"],
      ["subdistribution hazard","亚分布风险","Fine-Gray"],
      ["Fine-Gray model","Fine-Gray 模型","亚分布回归"],
      ["Aalen-Johansen estimator","Aalen-Johansen 估计","CIF 的非参数估计"],
      ["recurrent event","复发事件","同一人多次事件"],
      ["Anderson-Gill model","Anderson-Gill 模型","AG，总时间"],
      ["PWP model","PWP 模型","间隔时间 + 分层"],
      ["gap time","间隔时间","距上次事件的时间"],
      ["multi-state model","多状态模型",""],
      ["inverse probability of censoring weighting","逆概率删失加权","IPCW"],
      ["IPCW","逆概率删失加权","$1/\\hat S_C(t)$"],
      ["copula","Copula","联合分布构造"],
      ["sensitivity analysis","敏感性分析","换假定看结论"],
      ["sample size","样本量",""],
      ["power","功效","$1-\\beta$"],
      ["type I error","第一类错误","$\\alpha$"],
      ["accrual period","招募期","$a$"],
      ["follow-up period","随访期","$f$"],
      ["prior distribution","先验分布",""],
      ["posterior distribution","后验分布",""],
      ["conjugate prior","共轭先验",""],
      ["credible interval","可信区间","贝叶斯的区间"],
      ["HPD interval","最高后验密度区间","最短的可信区间"],
      ["Bayes factor","贝叶斯因子","边际似然比"],
      ["DIC","偏差信息准则",""],
      ["WAIC","广泛可用信息准则",""],
      ["MCMC","马尔可夫链蒙特卡洛",""],
      ["Metropolis-Hastings","Metropolis-Hastings 算法",""],
      ["Gibbs sampler","Gibbs 抽样",""],
      ["rejection sampling","拒绝抽样",""],
      ["predictive distribution","预测分布",""],
      ["Lindley paradox","Lindley 悖论","先验越弥散，BF 越偏向简单模型"],
      ["Savage-Dickey ratio","Savage-Dickey 密度比","嵌套模型的 BF"],
      ["reproducible research","可复现研究",""],
      ["session info","会话信息","`sessionInfo()`"]
    ];

    function render() {
      var kw = q.value.trim().toLowerCase();
      var rows = G.filter(function (r) {
        if (!kw) return true;
        return (r[0] + " " + r[1] + " " + r[2]).toLowerCase().indexOf(kw) >= 0;
      });
      var html = '<table style="width:100%;border-collapse:collapse;font-size:.92rem">' +
        '<thead><tr><th style="text-align:left;padding:.35rem .5rem;border-bottom:1px solid var(--line-strong)">English</th>' +
        '<th style="text-align:left;padding:.35rem .5rem;border-bottom:1px solid var(--line-strong)">中文</th>' +
        '<th style="text-align:left;padding:.35rem .5rem;border-bottom:1px solid var(--line-strong)">说明</th></tr></thead><tbody>';
      rows.forEach(function (r) {
        html += '<tr><td style="padding:.3rem .5rem;border-bottom:1px solid var(--line)">' + r[0] +
                '</td><td style="padding:.3rem .5rem;border-bottom:1px solid var(--line)">' + r[1] +
                '</td><td style="padding:.3rem .5rem;border-bottom:1px solid var(--line)" class="muted">' + r[2] + '</td></tr>';
      });
      html += '</tbody></table>';
      tbl.innerHTML = html;
      cnt.textContent = "显示 " + rows.length + " / " + G.length + " 条";
    }
    q.addEventListener("input", render);
    render();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

---

## 练习

<div class="exercise">
<div class="ex-num">练习 18.1　附录 A，A.1 节</div>
<div>
设 $T$ 服从指数分布，$n$ 个观测中有 $r$ 个事件、总观察时间 $S=\sum t_i$。写出 $\ell(\lambda)$、$u(\lambda)$、$i(\lambda)$，并验证 $\hat\lambda=r/S$、$\se(\hat\lambda)=\hat\lambda/\sqrt r$。
</div>
<details><summary>展开答案</summary>
<div>
似然 $L(\lambda)=\lambda^r e^{-\lambda S}$，所以

$$\ell(\lambda)=r\log\lambda-\lambda S,\qquad u(\lambda)=\frac r\lambda-S,\qquad i(\lambda)=\frac{r}{\lambda^2}.$$

令 $u=0$ 得 $\hat\lambda=r/S$。观测信息 $i(\hat\lambda)=r/\hat\lambda^2=rS^2/r^2=S^2/r$，所以

$$\se(\hat\lambda)=\frac{1}{\sqrt{S^2/r}}=\frac{\sqrt r}{S}=\frac{\hat\lambda}{\sqrt r}.$$

这与第 16 讲例 16.2 的 IUD 数据一致：$r=9$、$S=1046$，$\hat\lambda=0.00860$，$\se=0.00860/3=0.00287$。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.2　附录 A，A.1 节</div>
<div>
为什么 $\E[u(\beta)]=0$？用这个恒等式证明期望信息等于得分的方差。
</div>
<details><summary>展开答案</summary>
<div>
$L(\beta)$ 是密度，所以 $\int L(\beta)\dd\bm t=1$。两边对 $\beta$ 求导：

$$\int \frac{\partial L}{\partial\beta}\dd\bm t=0\;\Longrightarrow\;\int \frac{\partial\log L}{\partial\beta}L\dd\bm t=\E[u(\beta)]=0.$$

再求一次导：

$$\int\left(\frac{\partial^2\log L}{\partial\beta^2}+\left(\frac{\partial\log L}{\partial\beta}\right)^2\right)L\dd\bm t=0,$$

即 $\E[\ell''(\beta)]+\E[u(\beta)^2]=0$。所以

$$-\E[\ell''(\beta)]=\E[u(\beta)^2]=\var(u(\beta)),$$

最后一步用了 $\E[u]=0$。这就是 (A.1) 的两个表达式相等的原因。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.3　附录 A，A.1 节</div>
<div>
本讲的乳腺癌例子给出 LR = 4.356、Wald = 3.657、Score = 3.942。三者都检验同一个 $H_0$，为什么数值不同？哪个更可信？
</div>
<details><summary>展开答案</summary>
<div>
三者都是渐近 $\chi^2_1$，但用不同的二次近似：

- **LR** 用真实的对数似然高度差，不做二次近似；
- **Wald** 用 $\hat\beta$ 处的曲率构造抛物线，再用抛物线的高度差；
- **Score** 用 $\beta=0$ 处的斜率与曲率。

差异来自**对数似然曲线不是精确的抛物线**。本例中曲线在 $\hat\beta=0.95$ 附近比在 $0$ 附近更弯，所以 Wald（用 $\hat\beta$ 的曲率）与 Score（用 $0$ 的曲率）给出不同的统计量。

**哪个更可信**：大样本下三者等价；小样本或强效应时，**LR 通常最可靠**，因为它不做二次近似。Wald 在参数接近边界或曲线强不对称时可能严重偏离。本例 $n=45$、事件 26 个，属于小样本，$p$ 值从 0.037（LR）到 0.056（Wald）——足以改变"显著/不显著"的结论。报告时应以 LR 为主，并说明其他两个作为敏感性检查。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.4　附录 A，A.1 节</div>
<div>
为什么 score 检验"不需要拟合全模型"？在 Cox 模型里，这个性质对应哪个熟悉的检验？
</div>
<details><summary>展开答案</summary>
<div>
Score 统计量是

$$\{u(0)\}^2/i(0),$$

只需要在 $\beta=0$ 处算一阶、二阶导数。$\beta=0$ 意味着"协变量无效应"，此时模型完全已知（Cox 里就是所有个体的风险相同），不需要迭代优化。

在 Cox 模型里，$\beta=0$ 下的得分检验就是 **log-rank 检验**：$u(0)=\sum_j(d_{1j}-e_{1j})$，$i(0)=V$，统计量 $U^2/V$。这就是为什么 log-rank 只需要算"期望事件数"，而不需要拟合任何模型。

**实践意义**：全基因组关联研究（GWAS）对几百万个 SNP 做筛选，正是靠 score 检验只拟合零模型。Cox 的 score 检验在 `coxph` 里通过 `init=rep(0,p), iter.max=0` 或 `survdiff` 得到。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.5　附录 A，A.2 节</div>
<div>
一个模型有两个参数，$I(\hat{\bm\beta})=\begin{pmatrix}4&3\\3&9\end{pmatrix}$。求 $\se(\hat\beta_1)$。如果误以为 $\se=1/\sqrt{I_{11}}$，会得到什么？差多少？
</div>
<details><summary>展开答案</summary>
<div>
正确做法：求逆。

$$I^{-1}=\frac{1}{36-9}\begin{pmatrix}9&-3\\-3&4\end{pmatrix}=\frac{1}{27}\begin{pmatrix}9&-3\\-3&4\end{pmatrix}=\begin{pmatrix}0.3333&-0.1111\\-0.1111&0.1481\end{pmatrix}.$$

所以 $\se(\hat\beta_1)=\sqrt{0.3333}=0.5774$。

错误做法：$1/\sqrt{I_{11}}=1/\sqrt4=0.5$。

**差 15.5%**。原因：两个参数正相关（$I_{12}=3>0$），$\beta_2$ 的不确定性会"传染"给 $\beta_1$。忽略协方差会**低估**标准误，从而**高估**显著性。

> **这就是为什么不能手算 `1/sqrt(diag(...))`**：必须用 `solve(vcov(fit))` 或直接读 `summary(fit)$coefficients[, "se(coef)"]`。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.6　附录 A，A.2 节</div>
<div>
比较两个嵌套模型：全模型 5 个参数，$-2\log L=120.4$；简约模型 3 个参数，$-2\log L=126.9$。做 LR 检验，写出统计量、自由度与 $p$ 值。
</div>
<details><summary>展开答案</summary>
<div>
$$\mathrm{LR}=126.9-120.4=6.5,\qquad q=5-3=2.$$

$p=\P(\chi^2_2>6.5)=e^{-6.5/2}=e^{-3.25}=0.0388$（$\chi^2_2$ 的生存函数有闭式 $e^{-x/2}$）。

$p<0.05$，拒绝"后两个参数为零"，全模型更优。

> **注意自由度是 2，不是 5**。两个模型都估计了前 3 个参数，这部分在差值里抵消。只有被约束的 2 个参数贡献自由度。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.7　附录 A，A.3 节</div>
<div>
为什么 Cox 偏似然可以套用附录 A 的整套理论？这个事实对"Cox 的 AIC 与 Weibull 的 AIC 不可比"有什么解释？
</div>
<details><summary>展开答案</summary>
<div>
**为什么可以**：在比例风险模型下，$(\bm\beta,\hat h_0)$ 的联合信息矩阵是**块对角**的——$\bm\beta$ 与 $h_0$ 的交叉信息为零。所以对 $h_0$ 做剖面（profile）不掉 $\bm\beta$ 的信息，偏似然关于 $\bm\beta$ 的曲率就是完整似然的曲率。因此 $u_p$、$I_p$、$I_p^{-1}$ 与完整似然的对应量渐近相同。

**对 AIC 的解释**：AIC 的惩罚项 $2q$ 数的是"需要估计的参数个数"。偏似然里基线风险被剖面掉了，**不算参数**，所以 `extractAIC(coxph_fit)` 只返回 $\bm\beta$ 的个数（本讲第 17 章例子是 2）。而 Weibull 的完全似然里 $\lambda$ 与 $\gamma$ 都要估计，AIC 的 $q$ 包含它们。

更根本的是：$-2\log L_p$ 与 $-2\log L$ **不在同一个尺度上**——前者不含基线风险的似然贡献。所以两者的 AIC 数值不可比。要比较 Cox 与 Weibull，应该用第 6 讲的图方法或第 16 讲的 WAIC（在同一模型类内），而不是直接比 AIC。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.8　附录 B，B.1 节</div>
<div>
B.1 的肝炎数据上，Cox 给 HR = 5.19，Weibull 给 HR = 4.51，`cox.zph` 的 $p=0.0085$。三个结果矛盾吗？应该怎么报告？
</div>
<details><summary>展开答案</summary>
<div>
**不矛盾，但说明单一 HR 不足以概括数据。**

- Cox 的 5.19 是**偏似然**下的加权平均 HR，不假定基线形状；
- Weibull 的 4.51 假定风险单调（$\gamma=1.27>1$，风险随时间上升）；
- `cox.zph` 的 $p=0.0085$ 说明 **HR 随时间变化**，比例风险假定不成立。

三者一致的地方是"泼尼松龙有害、效应很大"；不一致的地方是"到底多大"——而这个"多大"在 PH 不成立时**本来就没有唯一答案**。

**怎么报告**：

1. 先报 KM 曲线与中位生存期（对照组 168 月 vs 治疗组 30.5 月）；
2. 报 log-rank（11.8，$p<0.001$）；
3. 明确说明 PH 检验不成立（$p=0.0085$），因此**不报告单一 HR 作为主要结论**；
4. 改报分段 HR（按随访期切分）或 RMST 差（第 11 讲）；
5. 如果一定要报 HR，注明它是"随访期内的平均"，并同时给出 `cox.zph` 的结果。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.9　附录 B，B.2 节</div>
<div>
B.2 中 `bladder` 与 `bladder1` 有什么区别？如果误用 `bladder1` 做"首次复发"分析，会出什么问题？
</div>
<details><summary>展开答案</summary>
<div>
| | `bladder` | `bladder1` |
|---|---|---|
| 格式 | 长格式，每人最多 4 行 | 长格式，含多种治疗 |
| 患者数 | 85 | 118 |
| 治疗组 | 2（placebo, thiotepa） | 3（placebo, pyridoxine, thiotepa） |
| 行数 | 340 | 294 |
| `enum` | 1–4（复发次序） | 不同含义 |

**误用的后果**：

1. **多了一个治疗组**（pyridoxine），如果按 `rx` 分组会得到三组比较，与书中的两组的结论不可比；
2. **患者数不同**（118 vs 85），事件数不同，所有估计都会变；
3. `bladder1` 的 `status` 取值是 0/1/2/3（0=删失，1=复发，2=死于其他，3=死于膀胱癌），直接当二值用会出错——必须先用 `status <= 1` 或明确定义竞争风险。

**正确做法**：用 `bladder`，取 `enum == 1`，`time = stop`，`event = event`。用之前先 `?bladder` 与 `?bladder1` 读文档。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.10　附录 B，B.5 节</div>
<div>
B.5 的共享脆弱性给出 $\theta=5\times10^{-9}$，`frailty` 的 $p=0.94$。这是否说明"中心间没有差异"？应该怎么解释？
</div>
<details><summary>展开答案</summary>
<div>
**不能这么说。** $\theta$ 落在数值下界，意味着**似然在这个方向上极其平坦**，优化器推到了边界。`coxph` 的参数化是 $\var(z)=1/\theta$，所以 $\theta\to0$ 等价于 $\var(z)\to\infty$——这是"无法识别"，不是"为零"。

**为什么会这样**：13 个中心、44 个事件，平均每中心 3.4 个事件。估计中心间方差需要每个中心有足够的事件，这里的信息严重不足。似然在 $\var(z)$ 从 0 到很大的范围内几乎不变，优化器停在了下界。

**正确解释**：

1. 报告"中心间异质性无法可靠估计（$\hat\theta$ 落在边界，似然平坦）"；
2. **不要**报告 $\hat\theta=5\times10^{-9}$ 这个数字，它没有统计意义；
3. 改做**固定效应**的中心调整（`+ factor(center)`），或直接报告"未调整中心"与"调整中心"两个结果，说明结论是否稳健；
4. 如果一定要估计中心方差，需要更多事件——这是设计问题，不是分析问题。

> **一般原则**：方差成分估计在边界时，**永远不要**把它当作"零"来解释。先看似然剖面，再决定能不能报告。
</div>
</details>
</div>

---

## 英汉术语对照

本讲的术语表已做成可检索的交互表（教程表 18.1，132 条）。这里只列附录 A 特有的几个：

| 英文 | 中文 | 说明 |
|---|---|---|
| efficient score | 有效得分 | $u(\beta)=\dd\ell/\dd\beta$ |
| information function | 信息函数 | $-\E[\ell'']$ |
| expected information | 期望信息 | 二阶导的期望的负数 |
| observed information | 观测信息 | $-\ell''(\hat\beta)$ |
| Hessian matrix | Hessian 矩阵 | 二阶偏导矩阵 |
| profile likelihood | 剖面似然 | 把滋扰参数优化掉 |
| nuisance parameter | 滋扰参数 | 不关心但必须估计的参数 |
| asymptotic variance | 渐近方差 | $I^{-1}$ |
| likelihood ratio statistic | 似然比统计量 | $2\{\ell_1-\ell_0\}$ |
| score statistic | 得分统计量 | $u'I^{-1}u$ |
| Wald statistic | Wald 统计量 | $\hat\beta'I\hat\beta$ |
| nested models | 嵌套模型 | 一个是大模型的子集 |
| block diagonal | 块对角 | Cox 信息矩阵的结构 |

---

## 易错点

1. **把 $L(\hat\beta)$ 与 $\ell(\hat\beta)$ 混用**。似然比是 $2\{\ell_1-\ell_0\}$，不是 $2\{L_1-L_0\}$。后者没有统计意义。

2. **把期望信息与观测信息混用**。软件默认用观测信息；样本量公式用期望信息。两者在模型正确时渐近相等，但小样本下不同。

3. **用 $1/\sqrt{I_{jj}}$ 当标准误**。必须用 $I^{-1}$ 的对角元。参数相关时前者会低估（练习 18.5：0.5 vs 0.577，差 15%）。

4. **Wald 统计量写成 $\sum_j\hat\beta_j^2 I_{jj}$**。正确形式是 $\hat{\bm\beta}'I\hat{\bm\beta}$，含协方差项。

5. **LR 的自由度算成 $p+q$**。应该是 $q$——两个模型共有的 $p$ 个参数在差值里抵消。

6. **用 LR 比较非嵌套模型**。LR 只对嵌套模型有效。非嵌套比较用 AIC/BIC 或贝叶斯因子。

7. **小样本只报 Wald**。曲线不对称时 Wald 可能严重偏离 LR。事件数 < 50 时优先报 LR。

8. **把 Cox 的 AIC 与 Weibull 的 AIC 直接比**。前者基于偏似然、不算基线参数；后者基于完全似然。不可比。

9. **认为"$\theta$ 在边界 = 没有随机效应"**。边界值意味着"无法识别"，不是"为零"。B.5 的 $\theta=5\times10^{-9}$ 是典型例子。

10. **把 score 检验理解成"必须拟合全模型"**。恰恰相反，它只需要零模型。这是它在 GWAS 里大规模使用的原因。

11. **把附录 B 的数据当成"包里有"**。`survival` 包没有黑鸭、没有书中的 bmt、没有书中的 86 例膀胱癌。`bladder`（85 例）与 `bladder1`（118 例）是两个不同的数据集。

12. **按行读印刷表格**。表 B.1 是两列并排，必须按列读。按行读会把 44 个数错配成 22 对。

13. **把 `cgd0` 的 `futime` 当事件时间**。`futime` 是随访总时间，`etime1` 才是首次感染时间（未感染为 `NA`）。用错会得到完全不同的结果。

14. **区间删失时把左端点 0 留在 `Surv()` 里**。必须改成 `NA`（第 17 讲 17.10）。

15. **认为"区间删失只是损失一点精度"**。B.5 里 Cox 的 $-1.155$ 与区间 Weibull 的 $-0.634$ 差近一倍——模型不同、信息不同，不能简单说"损失精度"。

16. **报告 HR 时不说明模型与假定**。B.1 的 Cox 5.19 与 Weibull 4.51 都是"HR"，但回答的问题不同。必须写清模型、ties 处理、PH 检验结果。

---

## 复习验收清单

- [ ] 我能写出 $u(\beta)$、$i(\beta)$、$\se(\hat\beta)$，并说明每个量的含义；
- [ ] 我能区分期望信息与观测信息，并说出各自的使用场景；
- [ ] 我能用 Taylor 展开证明 Wald 是"用抛物线代替真实曲线"的 LR；
- [ ] 我能写出 LR、Wald、Score 三个统计量，并解释它们在几何上分别看曲线的哪个部位；
- [ ] 我能说明为什么 score 检验不需要拟合全模型，并把它与 log-rank 对应起来；
- [ ] 我能写出多元的 $H$、$I=-H$、$\var(\hat{\bm\beta})\approx I^{-1}$；
- [ ] 我能说明为什么 $\se_j$ 必须来自 $I^{-1}$ 的对角元，而不能用 $1/\sqrt{I_{jj}}$；
- [ ] 我能写出多元 Wald 与 score 的二次型形式；
- [ ] 我能做嵌套模型的 LR 检验，并正确确定自由度；
- [ ] 我能解释 Cox 偏似然为什么可以套用附录 A 的理论（块对角）；
- [ ] 我能说明 Cox 的 AIC 与参数模型 AIC 为什么不可比；
- [ ] 我能复述 B.1 的分析结论，并解释 Cox 5.19 与 Weibull 4.51 的差异；
- [ ] 我能说清 `bladder` 与 `bladder1` 的区别，以及误用的后果；
- [ ] 我能解释 B.5 的 $\theta=5\times10^{-9}$ 为什么不能读作"没有中心差异"；
- [ ] 我能说出 B.3、B.4 的数据本教程没有，并且知道替代方案；
- [ ] 我能用术语表查到全书任何一个术语；
- [ ] 我能用公式总表查到全书任何一个公式的编号与含义；
- [ ] 我能识别本讲至少 12 个易错点。

---

> **全书的终点，也是起点**：到这里，18 讲全部完成。你现在应该能独立完成一份生存分析报告：从数据录入、KM 曲线、Cox 模型、诊断、参数模型对照，到竞争风险、复发事件、依赖性删失的敏感性分析，再到贝叶斯与样本量。**但"能读懂"不等于"能独立做"**——真正的掌握来自拿一份自己的数据，把第 17 讲的流程走一遍，并在每一步问自己"这个假定成立吗、换个模型结论会变吗"。

<p class="muted">本讲依据 Collett《Modelling Survival Data in Medical Research》(4th ed.) 附录 A（纸书 pp. 495–498）与附录 B（纸书 pp. 499–506）编写。附录 A 的公式 (A.1)、(A.2) 与三种检验的统计量已与 PDF 原文逐页核对。<code>code/chapter-18.R</code> 已在本机 R 4.6.0 + survival 3.8-6 上实际运行：用数值微分独立复算了 $u(\hat\beta)$、$i(\hat\beta)$、$H$、$I^{-1}$ 与 LR/Wald/Score（LR 4.356、Wald 3.657、Score 3.942，与 `survreg` 的 `anova` 一致）；B.1 的 44 例数据从表 B.1 逐格录入并按列核对（log-rank 11.8、Cox HR 5.186 (1.837, 14.643)、Weibull PH 1.506）；B.2 用 <code>survival::bladder</code> 的 85 例首次复发（HR 0.596 (0.321, 1.107)、number 的 HR 1.266）；B.5 用 <code>survival::cgd0</code> 的 128 例（interferon HR 0.315 (0.161, 0.617)、区间删失 Weibull PH −0.634）。<strong>未能复现</strong>的部分已逐处标注：B.3 黑鸭与 B.4 骨髓移植的数据 <code>survival</code> 包没有、书中也未随包提供，本教程不伪造，只给出结构相似的替代数据集（<code>rats</code>、<code>leukemia</code>）并说明其局限；B.2 的 86 例与 <code>bladder</code> 的 85 例不完全相同，B.5 的 128 例与书中 CGD 数据库的变量编码不同（<code>cgd0</code> 用 0/1/2 编码治疗与性别），分析结论可比但数值不逐位对应。教程图 18.1 的 MLE、信息与三个检验统计量均由页面内的剖面似然实时计算，并与 R 的输出核对。全书公式总表与 132 条术语表是本教程的**教学补充**，不属于原书内容。</p>
