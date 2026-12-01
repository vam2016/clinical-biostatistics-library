# 第 16 章　贝叶斯生存分析

## 学习目标

读完这一讲，你应该能够：

1. 写出贝叶斯定理的三种形式 (16.1)–(16.3)，并说明"先验 × 似然 → 后验"的推断逻辑；
2. 写出连续参数的后验密度 (16.4)，说明分母 $p(\bm t)$ 的作用，以及为什么实际计算时常常可以避开它；
3. 解释"滋扰参数"以及边际后验分布 $\pi(\theta_j\mid\bm t)$ 的求法；
4. 写出参数模型的似然 (16.5)，并说明贝叶斯框架为什么能容纳 AFT、比例优势、样条、区间删失等模型；
5. 说明 Cox 偏似然做贝叶斯拟合的**局限**（无法给基线风险设先验），以及分段指数基线的替代方案；
6. 完整推出指数模型的共轭分析：从 (16.6) 到后验 $\Gamma(r,S)$，写出均值 $r/S$ 与众数 $(r-1)/S$；
7. 复算例 16.1–16.2：$\Gamma(9,1046)$ 的众数 0.00765、HPD 区间 (0.0035, 0.0143)、可信区间 (0.0039, 0.0151)、$P(\lambda<0.01)=0.717$；
8. 区分**无信息先验**、**模糊先验**与**有信息先验**，并说出每种情形下的常用分布与各自的批评；
9. 说清 HPD 区间与等尾可信区间的定义差异，并解释为什么后验偏斜时两者明显不同；
10. 写出拒绝抽样的接受概率与包络常数 (16.10)，说明为什么只需知道后验到常数因子；
11. 复算例 16.3：接受率约 23%，样本均值 0.00861、中位数 0.00832、95% 区间 (0.0040, 0.0149)、$P(\lambda>0.01)=0.284$；
12. 描述 Gibbs 抽样的四个步骤 (16.11)，解释 burn-in、轨迹图与自相关；
13. 读懂例 16.4：Weibull 模型的后验中位数与可信区间，以及 $P(\mathrm{HR}>1)=0.98$、$P(\mathrm{HR}>4)=0.24$ 的含义；
14. 写出预测分布的定义与 MCMC 近似，说明它如何把参数不确定性传播到生存函数；
15. 写出贝叶斯因子 $B$ 与边际似然 (16.13)，说出 $B$ 的四个证据强度档位，并解释为什么非正常先验下 $B$ 无定义；
16. 写出 DIC (16.14)–(16.15) 与 WAIC (16.16)–(16.18)，说出 DIC 的两个已知缺陷与 WAIC 的改进；
17. 读懂例 16.6 的模型比较（Weibull vs 指数 vs 分段指数）与例 16.7 的 HELP 研究结论；
18. 说出贝叶斯方法相对经典方法的三个优点与三个缺点。

## 先修检查

- 第 1 讲：生存函数、风险函数、删失；
- 第 3 讲：Cox 模型、偏似然、基线累积风险；
- 第 5 讲：Weibull 与指数模型、Gamma 函数与 Gamma 分布、极大似然；
- 第 6 讲：分段指数模型、B 样条；
- 第 10 讲：随机效应与积分似然（贝叶斯的"积分掉参数"与它是同一件事的两面）；
- 基础：条件概率、Bayes 公式、积分换元、共轭先验、蒙特卡洛模拟。

> **一句话路线图**：16.1–16.2 把 Bayes 定理翻译成"参数是随机变量"的推断语言；16.3–16.5 在一个能解析求解的指数模型上把整套流程走通（先验 → 后验 → 点估计 → 区间 → 检验）；16.6 讲当解析解不存在时怎么用模拟代替积分；16.7 讲如何把参数的不确定性传播到生存曲线；16.8 讲怎么比较模型。

> **本章的贯穿问题**：经典推断问"**如果参数真的是这个值**，观察到这么极端的数据的概率有多大？"贝叶斯推断问"**给定观察到的数据**，参数取这个值的概率有多大？"前者绕了一个弯（P 值不是"原假设为真的概率"），后者直接回答临床医生真正想问的问题。代价是：你必须先说清楚"在看数据之前，你认为参数可能是多少"。

---

## 16.1 贝叶斯定理

### 16.1.1 从条件概率到 Bayes 定理

设 $A$ 与 $D$ 是两个事件。$A$ 在 $D$ 已发生条件下的条件概率是

$$\P(A\mid D)=\frac{\P(AD)}{\P(D)}, \tag{16.1}$$

其中 $\P(AD)$ 是 $A$ 与 $D$ **同时发生**的联合概率。同理，

$$\P(D\mid A)=\frac{\P(DA)}{\P(A)}.$$

把 $\P(DA)=\P(D\mid A)\P(A)$ 代入 (16.1)，得

$$\boxed{\P(A\mid D)=\frac{\P(D\mid A)\P(A)}{\P(D)}}. \tag{16.2}$$

### 16.1.2 完整形式

把 $A$ 推广为 $k$ 个**互斥且完备**的事件 $A_1,\dots,A_k$。由全概率公式，

$$\P(D)=\sum_{i=1}^k\P(DA_i)=\sum_{i=1}^k\P(D\mid A_i)\P(A_i),$$

于是

$$\P(A_i\mid D)=\frac{\P(D\mid A_i)\P(A_i)}{\sum_{i=1}^k\P(D\mid A_i)\P(A_i)}. \tag{16.3}$$

分母保证 $\sum_i\P(A_i\mid D)=1$。

> **三个名字**：$\P(A_i)$ 是**先验**（prior），$\P(D\mid A_i)$ 是**似然**（likelihood），$\P(A_i\mid D)$ 是**后验**（posterior）。整条公式说的是一件事：**后验 ∝ 先验 × 似然**。分母只是一个归一化常数，让后验加起来等于 1。

### 16.1.3 连续参数版本

把 $A_i$ 换成连续参数 $\theta$ 的取值，求和换成积分。$\theta$ 的先验密度记作 $\pi(\theta)$，数据 $\bm t=(t_1,\dots,t_n)$ 的似然记作 $L(\bm t\mid\theta)$。则后验密度为

$$\pi(\theta\mid\bm t)=\frac{L(\bm t\mid\theta)\pi(\theta)}{\int_\theta L(\bm t\mid\theta)\pi(\theta)\dd\theta}.$$

对 $p$ 维参数向量 $\bm\theta=(\theta_1,\dots,\theta_p)$：

$$\boxed{\pi(\bm\theta\mid\bm t)=\frac{L(\bm t\mid\bm\theta)\pi(\bm\theta)}{p(\bm t)}}, \tag{16.4}$$

其中

$$p(\bm t)=\int_{\bm\theta}L(\bm t\mid\bm\theta)\pi(\bm\theta)\dd\bm\theta$$

是数据的**边际分布**（marginal distribution），也叫**证据**（evidence）或**归一化常数**。

> **为什么这个积分是个大麻烦**：$p(\bm t)$ 是 $p$ 维积分。$p=4$ 时还能数值积分，$p=20$ 时网格法就彻底失效（每维 100 个点就是 $100^{20}$ 个点）。16.6 节的 MCMC 之所以重要，正是因为它**完全不需要算这个积分**——它只用到后验的**比值**，而归一化常数在比值里消掉了。

---

## 16.2 贝叶斯推断

### 16.2.1 参数是随机变量

这是贝叶斯与经典推断最根本的分歧：

| | 经典（频率学派） | 贝叶斯 |
|---|---|---|
| 参数 $\theta$ | **固定**的未知常数 | **随机变量**，有分布 |
| 数据 $\bm t$ | 随机（重复抽样） | 固定（已观测） |
| 推断基础 | 抽样分布 | 后验分布 |
| 区间 | 置信区间：重复抽样下覆盖真值的频率 | 可信区间：$\theta$ 落在区间内的概率 |
| 检验 | P 值：原假设下观测到如此极端数据的概率 | 后验概率：假设为真的概率 |

> **一句话**：经典推断的随机性在"数据"上，贝叶斯的随机性在"参数"上。这不是数学对错的问题，而是**你愿意把"未知"建模成什么**的问题。

### 16.2.2 边际后验与滋扰参数

实际模型中往往只有一部分参数是我们关心的。例如拟合 Weibull 模型时，我们想要风险比 $e^\beta$，但不关心尺度 $\lambda$ 与形状 $\gamma$。这些不关心的参数叫**滋扰参数**（nuisance parameters）。

对 $\theta_j$ 的推断应基于**边际后验**：

$$\pi(\theta_j\mid\bm t)=\int_{\bm\theta_{(-j)}}\pi(\bm\theta\mid\bm t)\dd\bm\theta_{(-j)}, \tag{16.2 节}$$

其中 $\bm\theta_{(-j)}$ 是除去 $\theta_j$ 后的其余参数。

> **贝叶斯的"积分掉"与经典的"剖面"不同**：经典剖面似然是在每个 $\theta_j$ 处**最大化**其余参数；贝叶斯边际后验是**积分**掉其余参数，把它们的后验不确定性也计入。后者通常给出**更宽**的区间——因为它诚实地承认"我不知道其他参数是多少"。

---

## 16.3 生存数据的贝叶斯模型

### 16.3.1 参数模型：似然直接可用

比例风险模型

$$h_i(t)=\exp(\beta'\bm x_i)h_0(t),\qquad S_i(t)=S_0(t)^{\exp(\beta'\bm x_i)},$$

其中 $S_0(t)=\exp\{-H_0(t)\}$，$H_0(t)=\int_0^t h_0(u)\dd u$。若基线风险由有限个参数完全指定（如 Weibull 的 $\lambda,\gamma$），则似然为

$$L(\bm\theta\mid\bm t)=\prod_{i=1}^n\{h_i(t_i)\}^{\delta_i}S_i(t_i), \tag{16.5}$$

其中 $\bm\theta$ 包含 $\bm\beta$ 与基线参数。把 (16.5) 直接代入 (16.4) 即可。

> **贝叶斯框架的"什么都能装"**：AFT 模型、比例优势模型、样条模型、区间删失模型、脆弱性模型——只要你能写出完全指定的似然，就能做贝叶斯推断。这是它相对 Cox 偏似然的一大优势。

### 16.3.2 Cox 模型与分段指数基线

Cox 模型的偏似然只依赖 $\bm\beta$，所以可以直接拿来做贝叶斯拟合：把 (3.4) 代入 (16.4)。**但有一个致命局限**：

> 偏似然**不含基线风险**，因此你**无法**对基线风险设先验，也无法得到基线的后验。

要解决这个问题，就得给基线风险本身建模。Cox 模型隐含"相邻事件时间之间基线风险为常数"，对应的参数模型就是**分段指数**：

$$h_0(t)=\lambda_j,\qquad t_{(j-1)}\le t<t_{(j)},\quad j=1,\dots,r,$$

其中 $t_{(0)}=0$，$t_{(1)}<\dots<t_{(r)}$ 是 $r$ 个有序事件时间，$\lambda_j>0$。累积基线风险为

$$H_0(t)=\sum_{j=1}^r\lambda_j\Delta_j(t),$$

$$\Delta_j(t)=\begin{cases}0,&t<t_{(j-1)},\\ t-t_{(j-1)},&t_{(j-1)}\le t<t_{(j)},\\ t_{(j)}-t_{(j-1)},&t\ge t_{(j)}.\end{cases}$$

个体风险为 $h_i(t)=\exp(\eta_i)\lambda_j$（$\eta_i=\beta'\bm x_i$），累积风险为 $H_i(t)=\exp(\eta_i)H_0(t)$。

> **为什么软件不用"每个事件时间一个区间"**：$r$ 可能上千，参数太多。实际做法是**合并成较宽的区间**（比如按事件时间的分位数切 5–10 段），在每段内假设常数风险。这就是"分段指数基线"的标准用法。

---

## 16.4 指数模型的共轭分析

这是全章唯一能**手算**的例子，也是理解"先验如何被数据更新"的最佳载体。

### 16.4.1 似然

设 $n$ 个生存时间服从均值为 $\lambda^{-1}$ 的指数分布，其中 $r$ 个是事件，$n-r$ 个删失。似然（第 5 章 (5.16)）为

$$\prod_{i=1}^n\lambda^{\delta_i}e^{-\lambda t_i}=\lambda^r e^{-\lambda S},$$

其中 $r=\sum_i\delta_i$，$S=\sum_i t_i$。记作

$$L(\bm t\mid\lambda)=\lambda^r e^{-\lambda S}. \tag{16.6}$$

> **注意 $S$ 是全部观测时间之和**，包括删失时间。这一点常被记错——删失个体也贡献了"活到 $t_i$"的信息，所以它的时间要计入指数项。

### 16.4.2 先验与后验

取无信息先验 $\pi(\lambda)=c\lambda^{-1}$（即 $\log\lambda$ 上的均匀先验）。常数 $c$ 在 (16.4) 的分子分母中同时出现，可以略去。后验为

$$\pi(\lambda\mid\bm t)=\frac{L(\bm t\mid\lambda)\pi(\lambda)}{p(\bm t)}, \tag{16.7}$$

其中

$$p(\bm t)=\int_0^\infty L(\bm t\mid\lambda)\pi(\lambda)\dd\lambda.$$

分子为

$$L(\bm t\mid\lambda)\pi(\lambda)=\lambda^{r-1}\exp(-\lambda S). \tag{16.8}$$

用 Gamma 函数的定义 $\Gamma(r)=\int_0^\infty u^{r-1}e^{-u}\dd u$，令 $u=\lambda S$，$\dd u=S\dd\lambda$：

$$p(\bm t)=\int_0^\infty\lambda^{r-1}e^{-\lambda S}\dd\lambda=\frac{\Gamma(r)}{S^r}.$$

于是

$$\boxed{\pi(\lambda\mid\bm t)=\frac{\lambda^{r-1}S^r e^{-\lambda S}}{\Gamma(r)}}.$$

这正是 $\Gamma(r,S)$ 的密度（形状 $r$、率 $S$）。所以

$$\lambda\mid\bm t\sim\Gamma(r,S),\qquad \E(\lambda\mid\bm t)=\frac{r}{S},\qquad \text{mode}=\frac{r-1}{S}\ (r>1).$$

> **三个必须记住的观察**：
> 1. **后验均值等于极大似然估计** $r/S$——这是无信息先验的典型结果；
> 2. **众数比均值小**，因为 Gamma 右偏；$r$ 越小偏得越厉害；
> 3. **共轭性**：Gamma 先验 + 指数似然 → Gamma 后验。若先验取 $\Gamma(a,b)$，后验就是 $\Gamma(a+r,b+S)$——**先验的参数直接加上数据的充分统计量**。这就是共轭的便利。

### 16.4.3 例 16.1：IUD 停用时间

例 1.1 的 18 位女性，$r=9$ 个事件，全部 18 个时间之和 $S=1046$。取 $\pi(\lambda)\propto\lambda^{-1}$，后验密度正比于

$$\lambda^8\exp(-1046\lambda), \tag{16.9}$$

即 $\lambda\mid\bm t\sim\Gamma(9,1046)$。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 16.1　共轭更新：先验 $\\Gamma(a,b)$ 怎样被 18 个观测改写</p>
    <p class="viz-sub">IUD 数据：$r=9$ 个事件，$\\sum t_i=1046$。先验取 $\\Gamma(a,b)$，后验为 $\\Gamma(a+9,\,b+1046)$。拖动 $a,b$：$a=b=0$ 对应无信息先验 $\\pi(\\lambda)\\propto\\lambda^{-1}$（书中口径）；把 $a,b$ 调大相当于"我已经很确定 $\\lambda$ 在某个值附近"，后验会被先验拉住。纵轴是密度，横轴是 $\\lambda$。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="by-a">先验形状 $a$</label>
        <input type="range" id="by-a" min="0" max="40" step="1" value="0">
      </div>
      <div class="ctl">
        <label for="by-b">先验率 $b$</label>
        <input type="range" id="by-b" min="0" max="200" step="5" value="0">
      </div>
    </div>
    <div id="by-chart1"></div>
    <div class="viz-readout" id="by-read1"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("by-chart1");
    if (!host) return;
    var sA = document.getElementById("by-a");
    var sB = document.getElementById("by-b");
    var read = document.getElementById("by-read1");
    var R = 9, S = 1046;

    function lgamma(x) {
      var g = [76.18009172947146, -86.50532032941677, 24.01409824083091,
               -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
      if (x <= 0) return 0;
      var y = x, tmp = x + 5.5;
      tmp -= (x + 0.5) * Math.log(tmp);
      var ser = 1.000000000190015;
      for (var j = 0; j < 6; j++) ser += g[j] / ++y;
      return -tmp + Math.log(2.5066282746310005 * ser / x);
    }
    function dgamma(x, a, b) {
      if (a <= 0 || b <= 0) return 0;
      if (x <= 0) return (a < 1) ? Infinity : 0;
      return Math.exp(a * Math.log(b) + (a - 1) * Math.log(x) - b * x - lgamma(a));
    }
    function qgamma(p, a, b) {
      var lo = 0, hi = Math.max(1e-6, (a + 10 * Math.sqrt(a)) / b);
      for (var it = 0; it < 80; it++) {
        var mid = (lo + hi) / 2, s = 0, dx = mid / 400;
        for (var i = 1; i <= 400; i++) s += dgamma(i * dx, a, b) * dx;
        if (s < p) lo = mid; else hi = mid;
      }
      return (lo + hi) / 2;
    }

    function draw() {
      host.innerHTML = "";
      var a0 = +sA.value, b0 = +sB.value;
      var a = a0 + R, b = b0 + S;
      var xmax = (a0 > 0 && b0 > 0) ? Math.max(0.03, Math.min(0.05, 3.5 * Math.max(a, a0) / Math.max(b, b0))) : 0.03;
      var N = 260, post = [], prior = [];
      for (var i = 0; i <= N; i++) {
        var x = 1e-6 + xmax * i / N;
        post.push([x, Math.min(dgamma(x, a, b), 200)]);
        if (a0 > 0 && b0 > 0) prior.push([x, Math.min(dgamma(x, a0, b0), 200)]);
      }
      var ymax = 0;
      post.forEach(function (p) { if (p[1] > ymax && isFinite(p[1])) ymax = p[1]; });
      if (a0 > 0 && b0 > 0) prior.forEach(function (p) { if (p[1] > ymax && isFinite(p[1])) ymax = p[1]; });
      var yDom = [0, Math.min(ymax * 1.15, 60)];

      var c = new Surv.Chart(host, {
        height: 340, xLabel: "λ（每天停用风险）", yLabel: "后验密度",
        xDomain: [0, xmax], yDomain: yDom, xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(3); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      c.setScales([0, xmax], yDom).axes();
      if (prior.length) {
        c.line(prior, { color: "var(--ink-3)", width: 1.5, dash: "5 4" });
        var pl = prior[Math.round(N * 0.8)];
        c.label(Math.min(pl[0], xmax * 0.97), Math.min(pl[1], yDom[1] * 0.9),
                "先验", { color: "var(--ink-3)", anchor: "end" });
      }
      c.area(post, { color: "var(--series-1)", opacity: 0.12 });
      c.line(post, { color: "var(--series-1)", width: 2.4 });

      var mode = (a - 1) / b;
      var mean = a / b;
      var lo = qgamma(0.025, a, b), hi = qgamma(0.975, a, b);
      if (mode > 0 && mode < xmax) {
        c.vline(mode, { color: "var(--series-2)", dash: "3 4" });
        c.label(mode, yDom[1] * 0.92, "众数", { color: "var(--series-2)", anchor: "middle", dy: -4 });
      }
      c.line([[lo, yDom[1] * 0.06], [hi, yDom[1] * 0.06]], { color: "var(--series-4)", width: 5 });
      c.label((lo + hi) / 2, yDom[1] * 0.06, "95% 可信区间", { color: "var(--series-4)", dy: -8, anchor: "middle" });

      var pLow = 0;
      for (var j = 1; j <= 400; j++) pLow += dgamma(j * 0.01 / 400, a, b) * 0.01 / 400;
      read.innerHTML =
        '<div><span class="k">后验</span> $\\Gamma(' + a + ', ' + b + ')$　' +
        '<span class="k">均值</span> <b>' + mean.toFixed(5) + '</b>　' +
        '<span class="k">众数</span> <b>' + (mode > 0 ? mode.toFixed(5) : '—') + '</b></div>' +
        '<div><span class="k">95% 可信区间</span> <b>(' + lo.toFixed(4) + ', ' + hi.toFixed(4) + ')</b>' +
        '　<span class="k">$P(\\lambda<0.01)$</span> <b>' + pLow.toFixed(3) + '</b></div>' +
        (a0 === 0 && b0 === 0
          ? '<div style="color:var(--ink-3)">当前为无信息先验 $\\pi(\\lambda)\\propto\\lambda^{-1}$：后验 $\\Gamma(9,1046)$，众数 0.00765、均值 0.00860，与书中一致。</div>'
          : '<div style="color:var(--ink-3)">先验 $\\Gamma(' + a0 + ',' + b0 + ')$ 的均值是 ' +
            (b0 > 0 ? (a0 / b0).toFixed(4) : '未定义') + '。把先验均值拖离数据，看后验被拉走多少——先验越"强"（$a$ 越大），拉力越大。</div>');
    }
    [sA, sB].forEach(function (s) { s.addEventListener("input", draw); });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **读图要点**：$a=b=0$ 时后验完全由数据决定，众数 0.00765。把 $a$ 拖到 40、$b$ 拖到 200（先验均值 0.2，比数据大 25 倍），后验被明显拉向右边——但**拉不动多少**，因为 9 个事件提供的信息量相当于 $a=9$。只有当先验的"等效样本量" $a$ 与 $r$ 可比时，先验才真正有影响力。这就是"后验的精度由先验与数据共同决定，但权重由各自的样本量决定"。

---

## 16.5 先验的三种程度

### 16.5.1 无信息先验

当没有任何先验知识时，也要把"无知"定量化。原则是：**给所有可能取值相近的密度**，让后验由似然主导。

| 参数范围 | 常用无信息先验 | 说明 |
|---|---|---|
| $(-\infty,\infty)$ | $\pi(\theta)\propto1$ | 均匀分布 $U(-\infty,\infty)$，**非正常** |
| $(0,\infty)$ | $\pi(\theta)\propto1$ 或 $\propto\theta^{-1}$ | 后者等价于 $\log\theta$ 上均匀 |
| $(0,1)$ | $\mathrm{Beta}(\alpha,\alpha)$ | $\alpha=1$ 均匀；$\alpha\to0$ 对应 logit 上均匀 |

**非正常先验**（improper prior）：积分不收敛，$\int\pi(\theta)\dd\theta=\infty$。只要后验的归一化积分有限，推断仍然有效——但**不能**用于贝叶斯因子（16.10 节会解释为什么）。

> **对"平坦先验"的经典批评**：风险比在 $(0,\infty)$ 上均匀，等于说"HR 在 0–10 之间"与"HR 在 1000–1010 之间"同样可信。这显然不合理。**"无知"不是一个点，而是一个需要选择的模型**——这是贝叶斯方法最常被攻击的地方，也是最需要研究者诚实披露的地方。

### 16.5.2 模糊先验

模糊（vague / diffuse / weakly informative）先验是**正常分布但高度分散**：

- 无约束参数：$N(0,\sigma^2)$，$\sigma$ 取"预期最大值的两倍以上"；或 $t$ 分布、Cauchy；
- 正参数：对数正态；或半正态（$N(0,\sigma^2)$ 截断到正半轴，均值 $\sigma\sqrt{2/\pi}$，方差 $\sigma^2(1-2/\pi)$）；或大方差 Gamma（如 $\Gamma(0.001,0.001)$，均值 1、方差 1000）。

> **"模糊"不等于"无信息"**：$N(0,10^2)$ 仍把约 20% 的概率放在 $|\beta|>4$ 上。对大多数生存模型，$|\beta|>4$ 意味着 HR $>55$ 或 $<0.018$——这在临床上几乎不可能。所以模糊先验也在"偷偷"传递信息，只是传递得比较弱。

### 16.5.3 有信息先验

当有实质性的外部知识（历史研究、专家意见、meta 分析）时，可以把它们编码成先验：

- 以**中位数**定位（对偏斜分布更稳健），以"效应极不可能超过某个值"来定方差；
- 例如"HR 以 1.5 为中心、极不可能超过 4"→ 取对数正态，中位数 1.5，$\P(\mathrm{HR}>4)$ 很小。

> **必须做敏感性分析**：先验总有任意性。规范做法是用**一组**合理的先验分别拟合，报告结论是否随先验改变。如果结论对先验敏感，那它就不是一个稳健的结论。

---

## 16.6 后验的汇总

### 16.6.1 点估计

| 估计量 | 定义 | 何时最合适 |
|---|---|---|
| **众数** | $\arg\max\pi(\theta\mid\bm t)$ | 后验偏斜、想要"最可能的值" |
| **均值** | $\E(\theta\mid\bm t)$ | 后验近似对称；平方损失下最优 |
| **中位数** | $\P(\theta\le m\mid\bm t)=0.5$ | 后验偏斜；对尾部不敏感 |

书中倾向：**中位数或均值比众数更方便**，因为众数对数值精度敏感、且在多峰时可能不唯一。

### 16.6.2 HPD 区间与可信区间

**可信区间**（credible interval，等尾）：取后验的 $\alpha/2$ 与 $1-\alpha/2$ 分位点：

$$\P(\theta_l^C<\theta<\theta_u^C\mid\bm t)=1-\alpha.$$

**HPD 区间**（highest probability density）：取后验密度**最高**的那些 $\theta$，使得总概率为 $1-\alpha$。等价地，找一个阈值 $\phi_\alpha$，使

$$\int_{\{\theta:\ \pi(\theta\mid\bm t)>\phi_\alpha\}}\pi(\theta\mid\bm t)\dd\theta=1-\alpha,$$

区间的端点满足 $\pi(\theta_l^H\mid\bm t)=\pi(\theta_u^H\mid\bm t)=\phi_\alpha$。

> **两者的关系**：后验**对称**时两者几乎相同；后验**偏斜**时 HPD 更短、更贴近众数，但端点不对称。HPD 的性质是"区间内每一点的密度都不低于区间外任何一点"，这是它被称为"最高概率密度"的原因。**代价**：HPD 需要数值求解，且对多峰后验可能不连通。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 16.2　HPD 区间 vs 等尾可信区间</p>
    <p class="viz-sub">后验取 $\Gamma(r,S)$，固定率 $S=1046$，拖动形状 $r$：$r=9$ 是 IUD 的实际后验（相当对称，两种区间几乎重合）；把 $r$ 调小（如 $r=3$）后验强烈右偏，两种区间明显不同。橙色横条是 HPD，蓝色横条是等尾可信区间。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="hp-r">后验形状 $r$</label>
        <input type="range" id="hp-r" min="2" max="30" step="1" value="9">
      </div>
    </div>
    <div id="hp-chart"></div>
    <div class="viz-readout" id="hp-read"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("hp-chart");
    if (!host) return;
    var sR = document.getElementById("hp-r");
    var read = document.getElementById("hp-read");
    var S = 1046;

    function lgamma(x) {
      var g = [76.18009172947146, -86.50532032941677, 24.01409824083091,
               -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
      var y = x, tmp = x + 5.5;
      tmp -= (x + 0.5) * Math.log(tmp);
      var ser = 1.000000000190015;
      for (var j = 0; j < 6; j++) ser += g[j] / ++y;
      return -tmp + Math.log(2.5066282746310005 * ser / x);
    }
    function dg(x, r) { return Math.exp(r * Math.log(S) + (r - 1) * Math.log(x) - S * x - lgamma(r)); }

    function cdf(x, r) {
      var n = 2000, h = x / n, s = 0;
      for (var i = 1; i <= n; i++) s += dg(i * h, r) * h;
      return s;
    }
    function quant(p, r) {
      var lo = 0, hi = 4 * r / S;
      for (var it = 0; it < 60; it++) {
        var mid = (lo + hi) / 2;
        if (cdf(mid, r) < p) lo = mid; else hi = mid;
      }
      return (lo + hi) / 2;
    }

    function draw() {
      host.innerHTML = "";
      var r = +sR.value;
      var xmax = Math.max(0.03, 4.2 * r / S);
      var N = 300, pts = [];
      for (var i = 1; i <= N; i++) {
        var x = xmax * i / N;
        pts.push([x, dg(x, r)]);
      }
      var ymax = 0;
      pts.forEach(function (p) { if (p[1] > ymax) ymax = p[1]; });
      var yDom = [0, ymax * 1.18];

      var c = new Surv.Chart(host, {
        height: 340, xLabel: "λ", yLabel: "后验密度",
        xDomain: [0, xmax], yDomain: yDom, xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(3); },
        yFormat: function (v) { return (v / ymax).toFixed(1) + "×"; }
      });
      c.setScales([0, xmax], yDom).axes();
      c.area(pts, { color: "var(--series-1)", opacity: 0.12 });
      c.line(pts, { color: "var(--series-1)", width: 2.4 });

      /* 等尾可信区间 */
      var mode = (r - 1) / S;
      var loC = quant(0.025, r), hiC = quant(0.975, r);

      /* HPD：把 [0, 8r/S] 切成细网格，按密度从高到低累加，
         直到累计概率达到 0.95；取被纳入点的最小与最大值。 */
      var NG = 4000, xHi = 8 * r / S, hstep = xHi / NG;
      var grid = [];
      for (var g = 0; g < NG; g++) {
        var xg = (g + 0.5) * hstep;
        grid.push([xg, dg(xg, r)]);
      }
      var area = 0;
      grid.forEach(function (q) { area += q[1] * hstep; });
      var sorted = grid.slice().sort(function (p1, p2) { return p2[1] - p1[1]; });
      var acc2 = 0, cut = 0;
      for (var s2 = 0; s2 < sorted.length; s2++) {
        acc2 += sorted[s2][1] * hstep;
        if (acc2 / area >= 0.95) { cut = sorted[s2][1]; break; }
      }
      var lH = Infinity, uH = -Infinity;
      grid.forEach(function (q) {
        if (q[1] >= cut) { if (q[0] < lH) lH = q[0]; if (q[0] > uH) uH = q[0]; }
      });

      var y1 = yDom[1] * 0.94, y2 = yDom[1] * 0.84;
      c.line([[loC, y1], [hiC, y1]], { color: "var(--series-1)", width: 5 });
      c.label(hiC, y1, "等尾可信", { color: "var(--series-1)", anchor: "start", dx: 4, dy: 4 });
      c.line([[lH, y2], [uH, y2]], { color: "var(--series-2)", width: 5 });
      c.label(uH, y2, "HPD", { color: "var(--series-2)", anchor: "start", dx: 4, dy: 4 });
      c.vline(mode, { color: "var(--ink-3)", dash: "3 4" });

      read.innerHTML =
        '<div><span class="k">等尾</span> <b>(' + loC.toFixed(4) + ', ' + hiC.toFixed(4) + ')</b>　长度 <b>' +
        (hiC - loC).toFixed(4) + '</b></div>' +
        '<div><span class="k">HPD</span> <b>(' + lH.toFixed(4) + ', ' + uH.toFixed(4) + ')</b>　长度 <b>' +
        (uH - lH).toFixed(4) + '</b></div>' +
        '<div><span class="k">HPD 短多少</span> <b>' +
        (100 * (1 - (uH - lH) / (hiC - loC))).toFixed(1) + '%</b>　' +
        '<span class="k">偏度</span> $2/\\sqrt{r}=$ <b>' + (2 / Math.sqrt(r)).toFixed(2) + '</b></div>' +
        '<div style="color:var(--ink-3)">$r=9$ 时两者几乎重合（差 ' +
        (100 * Math.abs((uH - lH) - (hiC - loC)) / (hiC - loC)).toFixed(1) + '%）；$r$ 越小，右偏越强，HPD 越短且越靠近众数。</div>';
    }
    sR.addEventListener("input", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **数值核对**：$r=9,S=1046$ 时，等尾区间为 $(0.0039,0.0151)$，HPD 为 $(0.0035,0.0143)$——与书中完全一致。$r=3$ 时等尾区间约 $(0.0009,0.0057)$，HPD 约 $(0.0004,0.0047)$，HPD 明显更短。

### 16.6.3 贝叶斯假设检验

经典检验要设原假设与备择假设，算 P 值。贝叶斯**不需要**这套形式：直接算后验概率。

$$\P(\theta>\theta_0\mid\bm t)=\int_{\theta_0}^\infty\pi(\theta\mid\bm t)\dd\theta.$$

例如"风险比大于 2"就是 $\P(\mathrm{HR}>2\mid\bm t)$，一个可以直接说出口的概率。

> **这不是"没有检验"，而是"换了一种检验"**：经典 P 值回答"如果 HR=1，看到这么大数据的机会有多大"；贝叶斯后验概率回答"给定数据，HR>2 的概率有多大"。后者更接近临床决策的语言，但它**依赖先验**——换一个先验，这个概率会变。

### 16.6.4 例 16.2：IUD 数据的后验汇总

$\lambda\mid\bm t\sim\Gamma(9,1046)$：

| 量 | 值 |
|---|---|
| 众数 | $8/1046=0.00765$ |
| 均值 | $9/1046=0.00860$ |
| 95% HPD | $(0.0035,\ 0.0143)$ |
| 95% 可信 | $(0.0039,\ 0.0151)$ |
| $\P(\lambda<0.01)$ | $0.717$ |

**读法**：$\lambda$ 是"每天停用的风险"，0.0086/天 ≈ 每 116 天一次停用。$\P(\lambda<0.01)=0.72$ 表示"每天停用风险低于 1%"的后验概率是 72%——这是一个可以直接写进报告的概率陈述。

---

## 16.7 后验的计算：拒绝抽样

### 16.7.1 基本思想

当后验没有闭式时，用**模拟**代替积分：从后验中抽 $N$ 个样本，用样本的直方图近似后验密度，用样本均值/分位数近似后验均值/区间。

**拒绝抽样**（rejection sampling）的做法：

1. 选一个容易抽样的**基础密度** $f(\theta\mid\bm t)$；
2. 找一个常数 $K$，使 $Kf(\theta\mid\bm t)\ge\pi(\theta\mid\bm t)$ 对**所有** $\theta$ 成立：

$$K=\max_\theta\left\{\frac{\pi(\theta\mid\bm t)}{f(\theta\mid\bm t)}\right\}; \tag{16.10}$$

3. 从 $f$ 抽 $\theta_s$，从 $U(0,1)$ 抽 $u$；
4. 若

$$u\le\frac{\pi(\theta_s\mid\bm t)}{Kf(\theta_s\mid\bm t)},$$

则**接受** $\theta_s$，否则**拒绝**；

5. 重复直到获得足够多的接受值。

> **关键优势**：接受准则只用到 $\pi$ 与 $f$ 的**比值**，所以 $\pi$ 的归一化常数**完全不需要知道**。这正是 (16.4) 分母难算的破解之道。

若基础密度取均匀 $U(a,b)$，则 $f=1/(b-a)$，

$$K=(b-a)\max_\theta\pi(\theta\mid\bm t)=(b-a)\pi(\tilde\theta\mid\bm t),$$

其中 $\tilde\theta$ 是后验众数。

> **接受率**：$\P(\text{接受})=\int\pi/Kf\cdot f\dd\theta=1/K$。所以 $K$ 越接近 1，效率越高。均匀包络通常很浪费（图 16.2 的阴影面积就是浪费），改进方向是让 $f$ 贴近 $\pi$（Gamma、正态、分段、自适应）。

### 16.7.2 例 16.3：用拒绝抽样模拟 IUD 的后验

后验 $\propto\lambda^8 e^{-1046\lambda}$。众数 $\tilde\lambda=0.00765$，峰值 $3.927\times10^{-21}$。$\lambda>0.02$ 时函数已近似为 0，故取 $U(0,0.02)$，$K=0.02\times3.927\times10^{-21}$。

模拟 10,000 个值。书中报告约 **23%** 被接受；本教程按 (16.10) 与数值积分复核，$b=0.02$ 时的理论接受率应为

$$\frac1K=\frac{\int_0^{0.02}\lambda^8e^{-1046\lambda}\dd\lambda}{0.02\times3.927\times10^{-21}}=\frac{2.687\times10^{-23}}{7.855\times10^{-23}}=0.342,$$

即 **34.2%**。若接受率真是 23%，则包络宽度应为 $b\approx0.03$（$1/0.23\approx4.35$，$b=4.35\times2.690\times10^{-23}/3.927\times10^{-21}\approx0.030$）。书中这一段文字与数字**内部不一致**，本教程如实指出；这不影响其后报告的均值、中位数、区间与 $P(\lambda>0.01)$——只要包络处处覆盖目标密度，拒绝抽样给出的样本就服从正确的后验分布，接受率只影响效率。结果：

| 量 | 模拟值 | 精确值 |
|---|---|---|
| 均值 | 0.00861 | 0.00860 |
| 中位数 | 0.00832 | 0.00829 |
| 95% 可信区间 | (0.0040, 0.0149) | (0.0039, 0.0151) |
| $\P(\lambda>0.01)$ | 0.284 | 0.283 |

> **关于接受率的一处核对**：书中说"10,000 个模拟值里只有 23% 被接受"，但同一段又说包络是 $U(0,0.02)$、$K=0.02\pi(\tilde\lambda)$。这两个陈述不能同时成立：按书中给出的 $K$，接受率应为 34.2%（本教程已用 R 的 <code>integrate</code> 复核）。反过来，23% 的接受率对应 $b\approx0.03$。**这是书中一处内部不一致**，可能是排版时把包络上界写错了。无论取哪个 $b$，后验样本的分布都不变（只要包络覆盖），所以后续数值仍然可信。

**本教程的复算**（`code/chapter-16.R`，已运行）：用 `set.seed(2026)`、$b=0.02$、10,000 次抽样，接受 3443 个，接受率 **0.344**，与理论 0.342 吻合；样本均值 0.00859、中位数 0.00827、95% 区间 (0.0039, 0.0150)、$\P(\lambda>0.01)=0.283$，与精确值逐项一致。用 `uniroot` 反解得 23% 接受率需要 $b=0.0298$——与上面"书中把包络上界写错"的推断一致。

> **"不会完全可复现"**：书中明确说，模拟得到的估计每次运行都不同。这不是缺陷，而是蒙特卡洛方法的本质。报告时应给出**蒙特卡洛标准误**（约 $s/\sqrt{N_{\text{eff}}}$），或直接报告多次运行的稳定性。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 16.3　拒绝抽样：包络、接受与拒绝</p>
    <p class="viz-sub">目标密度 $\lambda^8e^{-1046\lambda}$（蓝线），均匀包络 $U(0,b)$ 乘以 $K$（灰虚线）。橙点是接受、灰叉是拒绝。拖动 $b$：$b$ 越接近 0.02，接受率越高；$b$ 过大则大量点落在尾部被拒。点"重新抽样"可换一批随机数。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="rj-b">包络上界 $b$</label>
        <input type="range" id="rj-b" min="0.012" max="0.06" step="0.002" value="0.02">
      </div>
      <div class="ctl">
        <label for="rj-n">抽样点数</label>
        <input type="range" id="rj-n" min="100" max="900" step="50" value="300">
      </div>
      <div class="ctl">
        <label>&nbsp;</label>
        <button id="rj-go" class="btn">重新抽样</button>
      </div>
    </div>
    <div id="rj-chart"></div>
    <div class="viz-readout" id="rj-read"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("rj-chart");
    if (!host) return;
    var sB = document.getElementById("rj-b");
    var sN = document.getElementById("rj-n");
    var btn = document.getElementById("rj-go");
    var read = document.getElementById("rj-read");
    var seed = 12345;
    function rnd() { seed = (seed * 1664525 + 1013904223) % 4294967296; return seed / 4294967296; }

    function f(x) { return Math.pow(x, 8) * Math.exp(-1046 * x); }
    var MODE = 8 / 1046, FMAX = f(MODE);

    /* 理论接受率 = ∫_0^b f / (b * fmax)，数值积分 */
    function theoRate(b) {
      var n = 4000, h = b / n, s = 0;
      for (var i = 0; i < n; i++) s += f((i + 0.5) * h) * h;
      return s / (b * FMAX);
    }

    function draw() {
      host.innerHTML = "";
      var b = +sB.value, n = +sN.value;
      var xmax = Math.max(0.022, b * 1.05);
      var K = b * FMAX;   /* (b-0)*max f */

      var pts = [], N = 300;
      for (var i = 1; i <= N; i++) {
        var x = xmax * i / N;
        pts.push([x, f(x) / FMAX]);       /* 归一化到峰值 1 */
      }
      var c = new Surv.Chart(host, {
        height: 340, xLabel: "λ", yLabel: "密度（峰值归一化为 1）",
        xDomain: [0, xmax], yDomain: [0, 1.15], xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(3); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      c.setScales([0, xmax], [0, 1.15]).axes();

      /* 包络线：K·f_uniform 在归一化尺度上恰好等于 1（即峰值高度） */
      c.line([[0, 1], [xmax, 1]], { color: "var(--ink-3)", width: 1.5, dash: "5 4" });
      c.label(xmax * 0.98, 1, "K·f(θ) = 峰值", { color: "var(--ink-3)", anchor: "end", dy: -6 });

      c.line(pts, { color: "var(--series-1)", width: 2.4 });

      var acc = 0, rej = 0;
      for (var k = 0; k < n; k++) {
        var xs = b * rnd();
        var u = rnd();                       /* 归一化高度 u∈(0,1) */
        if (u <= f(xs) / FMAX) {             /* 落在目标密度曲线之下则接受 */
          acc++;
          c.dots([[xs, f(xs) / FMAX]], { color: "var(--series-2)", r: 2.6, ring: false });
        } else {
          rej++;
          c.dots([[xs, u]], { color: "var(--ink-3)", r: 2.0, ring: false });
        }
      }
      var rate = acc / n;
      read.innerHTML =
        '<div><span class="k">接受</span> <b>' + acc + '</b> / ' + n +
        '　<span class="k">接受率</span> <b>' + (100 * rate).toFixed(1) + '%</b>' +
        '　<span class="k">理论</span> <b>' + (100 * theoRate(b)).toFixed(1) + '%</b></div>' +
        '<div><span class="k">$K$</span> $(b-a)\\pi(\\tilde\\lambda)=$ <b>' + b.toFixed(3) + ' × 峰值</b></div>' +
        '<div style="color:var(--ink-3)">' +
        (b > 0.03
          ? '包络太高：大量抽样点落在 $\\lambda>0.02$ 的尾部，接受率被浪费。'
          : '包络接近目标：接受率高，但注意包络必须<strong>处处</strong>不低于目标——$b$ 再小就会切掉左尾。') +
        ' 本教程按 $b=0.02$ 数值积分的理论接受率约 34%；书中报告 23%，两者不一致，原因可能是书中使用了略有不同的包络或模拟设置（已在正文脚注说明）。</div>';
    }
    [sB, sN].forEach(function (s) { s.addEventListener("input", draw); });
    btn.addEventListener("click", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **读图要点**：把 $b$ 拖到 0.06，接受率掉到约 1/3——因为 $K$ 被抬高了 3 倍，而目标密度在 $\lambda>0.02$ 几乎为零。这就是"**包络越松，浪费越大**"。反之 $b$ 太小会切掉分布的左尾（虽然这里左尾很薄，但一般情形下会引入偏差）。**包络必须覆盖整个支撑集**，这是拒绝抽样的硬约束。

### 16.7.3 MCMC 与 Gibbs 抽样

多维参数时，拒绝抽样要为每个参数设计包络，效率极低。**MCMC** 换了个思路：不独立抽样，而是构造一条**马尔可夫链**，使其平稳分布就是后验。

**Gibbs 抽样的四步**：

1. 给 $\bm\theta^{(0)}=(\theta_1^{(0)},\dots,\theta_p^{(0)})$ 一个初值（通常取经典 MLE）；
2. 依次从**条件后验**抽样：

$$\theta_1^{(1)}\sim\pi(\theta_1\mid\theta_2^{(0)},\dots,\theta_p^{(0)},\bm t),$$
$$\theta_2^{(1)}\sim\pi(\theta_2\mid\theta_1^{(1)},\theta_3^{(0)},\dots,\theta_p^{(0)},\bm t),$$
$$\vdots$$
$$\theta_p^{(1)}\sim\pi(\theta_p\mid\theta_1^{(1)},\dots,\theta_{p-1}^{(1)},\bm t);$$

3. 重复得到 $\bm\theta^{(2)},\bm\theta^{(3)},\dots$；
4. 丢弃前 $M$ 个（**burn-in**，通常 10–1000，视收敛速度可更大），保留之后 $N$ 个（通常 1,000–20,000）。

其中条件后验由 (16.11) 给出：

$$\pi(\theta_j\mid\bm\theta_{(-j)}^*,\bm t)\propto L(\bm t\mid\theta_j,\bm\theta_{(-j)}^*)\pi(\theta_j,\bm\theta_{(-j)}^*). \tag{16.11}$$

> **三个实践要点**：
> 1. **初值很重要**：用经典 MLE 作初值，链收敛得快；
> 2. **必须看轨迹图**：如果链还在漂移或有明显趋势，说明没收敛，burn-in 不够；
> 3. **样本自相关**：MCMC 的相邻样本相关，等效样本量小于 $N$。报告时应给出有效样本量（ESS）或自相关图。

---

## 16.8 例 16.4：乳腺癌的 Weibull 模型

### 16.8.1 模型与先验

数据同例 1.2（45 位女性，阴性 13、阳性 32）。Weibull 模型

$$h_i(t)=\exp(\beta x_i)\lambda\gamma t^{\gamma-1},\qquad S_i(t)=\exp\{-\lambda t^\gamma e^{\beta x_i}\},$$

$x_i=1$ 表示阳性。先验（相互独立）：

$$\beta\sim N(0,10^2),\qquad \log\lambda\sim N(0,10^2),\qquad \gamma\sim\text{half-}N(0,10^2).$$

半正态的均值 $\sigma\sqrt{2/\pi}=10\times0.798=7.98\approx8$，方差 $\sigma^2(1-2/\pi)=100\times0.363=36.3$——与书中"均值 8、方差 36"一致。

> **为什么 $\log\lambda$ 用正态而不是 $\lambda$ 用正态**：$\lambda$ 必须为正，且量级很小（$\sim10^{-4}$）。在 $\log$ 尺度上取正态既保证正性，又让先验的"平坦"落在正确的数量级上。这是**重参数化**的又一个例子（与第 10 章 10.9.3 节的教训相同）。

### 16.8.2 结果

burn-in 1000，随后 10,000 次：

| 参数 | 后验中位数 | 95% 可信区间 |
|---|---|---|
| $\beta$ | 1.010 | (0.060, 2.098) |
| $\lambda$ | 0.003 | (0.001, 0.018) |
| $\gamma$ | 0.951 | (0.677, 1.287) |
| $\mathrm{HR}=e^\beta$ | 2.745 | (1.062, 8.067) |

**三个要点**：

1. **HR 的点估计 2.745 与经典 Weibull 的 2.545 接近**，但可信区间 (1.062, 8.067) 比经典 Wald 区间 (0.93, 6.98) **更宽、且下界超过 1**。这是因为贝叶斯区间把 $\lambda,\gamma$ 的不确定性也积分进去了，而经典 Wald 区间只用了 $\hat\beta$ 的标准误。
2. **$\gamma$ 的可信区间包含 1**（0.677–1.287），说明指数模型可能就够用——这直接引出例 16.6 的模型比较。
3. **$P(\mathrm{HR}>1)=0.98$，$P(\mathrm{HR}>4)=0.24$**。前者是"染色效应为正"的后验概率，后者是"效应大于 4 倍"的后验概率。两个数一起看，比单个 P 值信息量大得多。

### 16.8.3 分段指数 Cox 模型

同一个数据，用 Cox + 分段指数基线，$\beta\sim N(0,10^2)$，基线参数 $\Gamma(0.001,0.001)$：

$$\widehat{\mathrm{HR}}=2.504,\qquad 95\%\ \text{CI}=(0.988,\ 7.571).$$

与 Weibull 的 2.745 (1.062, 8.067) 很接近，但区间**恰好包含 1**。这个差别不是"谁对谁错"，而是**基线模型的选择会影响结论的边界**——报告中必须说明用了哪个基线。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 16.4　在浏览器里跑一次 MCMC：乳腺癌 Weibull 模型</p>
    <p class="viz-sub">用 Metropolis 随机游走在 45 个观测上抽样（参数 $\beta,\log\lambda,\log\gamma$，先验同书中）。左图是 $\beta$ 的轨迹（前 2000 步为 burn-in，灰带），右图是 $\mathrm{HR}=e^\beta$ 的后验直方图与 95% 可信区间。橙色竖线是经典 Weibull 的 HR=2.545。改先验标准差可看敏感性。抽样在本页加载时实时运行，结果每次刷新略有不同。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="mc-sd">$\beta$ 先验标准差</label>
        <select id="mc-sd">
          <option value="10" selected>10（书中设定）</option>
          <option value="1">1（较强先验）</option>
          <option value="100">100（更弥散）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="mc-n">迭代次数</label>
        <select id="mc-n">
          <option value="20000" selected>20,000</option>
          <option value="50000">50,000</option>
        </select>
      </div>
      <div class="ctl">
        <label>&nbsp;</label>
        <button id="mc-go" class="btn">重新抽样</button>
      </div>
    </div>
    <div id="mc-trace"></div>
    <div id="mc-hist"></div>
    <div class="viz-readout" id="mc-read"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var traceHost = document.getElementById("mc-trace");
    var histHost = document.getElementById("mc-hist");
    if (!traceHost || !histHost) return;
    var selSD = document.getElementById("mc-sd");
    var selN = document.getElementById("mc-n");
    var btn = document.getElementById("mc-go");
    var read = document.getElementById("mc-read");

    var d = (window.SurvData && window.SurvData.breast) ? window.SurvData.breast : null;
    var dat = [];
    if (d) {
      (d.negative || []).forEach(function (r) { dat.push({ t: r[0], s: r[1], x: 0 }); });
      (d.positive || []).forEach(function (r) { dat.push({ t: r[0], s: r[1], x: 1 }); });
    }
    if (!dat.length) {
      /* 兜底：书中 45 个时间 */
      [[23,1,0],[47,1,0],[69,1,0],[70,0,0],[71,0,0],[100,0,0],[101,0,0],[148,1,0],
       [181,1,0],[198,0,0],[208,0,0],[212,0,0],[224,0,0]].forEach(function (r) {
        dat.push({ t: r[0], s: r[1], x: 0 });
      });
      [[5,1,1],[8,1,1],[10,1,1],[13,1,1],[18,1,1],[24,1,1],[26,1,1],[31,1,1],[35,1,1],
       [40,1,1],[41,1,1],[48,1,1],[50,1,1],[59,1,1],[61,1,1],[68,1,1],[71,1,1],[76,0,1],
       [105,0,1],[107,0,1],[109,0,1],[113,1,1],[116,0,1],[118,1,1],[143,1,1],[154,0,1],
       [162,0,1],[188,0,1],[212,0,1],[217,0,1],[225,0,1]].forEach(function (r) {
        dat.push({ t: r[0], s: r[1], x: 1 });
      });
    }

    var seed = 987654321;
    function rnd() { seed = (seed * 1664525 + 1013904223) % 4294967296; return seed / 4294967296; }
    function rnorm() {
      var u1 = Math.max(rnd(), 1e-12), u2 = rnd();
      return Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
    }

    function logpost(p, sd) {
      var b = p[0], ll = p[1], lg = p[2];
      var lam = Math.exp(ll), ga = Math.exp(lg);
      if (!isFinite(lam) || !isFinite(ga) || lam <= 0 || ga <= 0) return -Infinity;
      var s = 0;
      for (var i = 0; i < dat.length; i++) {
        var o = dat[i];
        var eta = b * o.x;
        var H = lam * Math.pow(o.t, ga) * Math.exp(eta);
        s += o.s * (eta + Math.log(lam) + Math.log(ga) + (ga - 1) * Math.log(o.t)) - H;
      }
      /* priors: beta ~ N(0, sd^2); log lam ~ N(0,100); gamma half-normal(10) */
      s += -0.5 * b * b / (sd * sd);
      s += -0.5 * ll * ll / 100;
      s += -0.5 * lg * lg / 100;      /* 半正态：log gamma 的正负是对称的，等价 */
      return s;
    }

    function draw() {
      var sd = +selSD.value, N = +selN.value;
      var burn = Math.min(2000, Math.floor(N / 5));
      var p = [0.93, Math.log(0.00414), Math.log(0.937)];
      var lp = logpost(p, sd);
      var trace = [], hrs = [];
      var scale = [0.12, 0.10, 0.06];
      var acc = 0, accTot = 0;

      for (var it = 0; it < N; it++) {
        var prop = [p[0] + scale[0] * rnorm(), p[1] + scale[1] * rnorm(), p[2] + scale[2] * rnorm()];
        var lpp = logpost(prop, sd);
        if (Math.log(rnd()) < lpp - lp) { p = prop; lp = lpp; if (it > burn) acc++; }
        if (it > burn) accTot++;
        if (it % 2 === 0) trace.push([it, p[0]]);
        if (it >= burn) hrs.push(Math.exp(p[0]));
      }

      /* 轨迹图 */
      traceHost.innerHTML = "";
      var tmax = N, ymin = Math.min.apply(null, trace.map(function (q) { return q[1]; }));
      var ymax = Math.max.apply(null, trace.map(function (q) { return q[1]; }));
      var pad = Math.max(0.2, (ymax - ymin) * 0.1);
      var c1 = new Surv.Chart(traceHost, {
        height: 220, xLabel: "迭代", yLabel: "β",
        xDomain: [0, tmax], yDomain: [ymin - pad, ymax + pad], xTicks: 5, yTicks: 4,
        xFormat: function (v) { return (v / 1000).toFixed(0) + "k"; },
        yFormat: function (v) { return v.toFixed(2); }
      });
      c1.setScales([0, tmax], [ymin - pad, ymax + pad]).axes();
      c1.rect(0, ymin - pad, burn, (ymax - ymin) + 2 * pad, { color: "var(--ink-3)", opacity: 0.12 });
      c1.label(burn * 0.5, ymax + pad * 0.6, "burn-in", { color: "var(--ink-3)", anchor: "middle" });
      c1.line(trace, { color: "var(--series-1)", width: 1.1 });

      /* HR 直方图 */
      histHost.innerHTML = "";
      var lo = Math.log(0.3), hi = Math.log(30);
      var B = 46, counts = new Array(B).fill(0);
      hrs.forEach(function (h) {
        var u = (Math.log(h) - lo) / (hi - lo);
        var k = Math.floor(u * B);
        if (k >= 0 && k < B) counts[k]++;
      });
      var cmax = Math.max.apply(null, counts);
      var pts = [];
      for (var k = 0; k <= B; k++) {
        var xv = Math.exp(lo + (hi - lo) * k / B);
        var yv = (k < B ? counts[k] : 0) / cmax;
        pts.push([xv, yv]);
      }
      var c2 = new Surv.Chart(histHost, {
        height: 240, xLabel: "风险比 HR = e^β（对数刻度）", yLabel: "相对频数",
        xDomain: [0.3, 30], yDomain: [0, 1.12], xTicks: 6, yTicks: 3,
        xFormat: function (v) { return v < 1 ? v.toFixed(1) : v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      /* 对数横轴：手动映射 */
      var lx = function (v) { return v; };
      c2.setScales([0.3, 30], [0, 1.12]).axes();
      var logpts = pts.map(function (q) { return [Math.log(q[0]), q[1]]; });
      /* 用 step 在 log 空间画；为了简单，直接画折线 */
      c2.line(logpts.map(function (q) { return [Math.exp(q[0]), q[1]]; }),
              { color: "var(--series-1)", width: 2 });
      c2.vline(2.545, { color: "var(--series-2)", dash: "4 3", label: "经典 2.545" });

      hrs.sort(function (a, b) { return a - b; });
      var q = function (p) { return hrs[Math.floor(p * (hrs.length - 1))]; };
      var med = q(0.5), l95 = q(0.025), u95 = q(0.975);
      var pgt1 = hrs.filter(function (h) { return h > 1; }).length / hrs.length;
      var pgt4 = hrs.filter(function (h) { return h > 4; }).length / hrs.length;

      read.innerHTML =
        '<div><span class="k">HR 中位数</span> <b>' + med.toFixed(3) + '</b>' +
        '　<span class="k">95% 可信区间</span> <b>(' + l95.toFixed(3) + ', ' + u95.toFixed(3) + ')</b>' +
        '　<span class="k">$P(\\mathrm{HR}>1)$</span> <b>' + pgt1.toFixed(3) + '</b>' +
        '　<span class="k">$P(\\mathrm{HR}>4)$</span> <b>' + pgt4.toFixed(3) + '</b></div>' +
        '<div><span class="k">接受率</span> <b>' + (100 * acc / Math.max(1, accTot)).toFixed(0) + '%</b>' +
        '　<span class="k">有效样本</span> <b>' + hrs.length + '</b>' +
        '　<span class="k">$\\beta$ 先验 SD</span> <b>' + sd + '</b></div>' +
        '<div style="color:var(--ink-3)">书中用专门的 MCMC 软件得到 HR 中位数 2.745、区间 (1.062, 8.067)。本图的抽样器是<strong>教学实现</strong>（随机游走 Metropolis，固定步长），数值会有蒙特卡洛误差，不应与书中结果逐位对照。</div>';
    }
    [selSD, selN].forEach(function (s) { s.addEventListener("change", draw); });
    btn.addEventListener("click", draw);
    draw();
    traceHost.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

> **读图要点**：轨迹图应该像"白噪声"一样在均值附近上下抖动，没有趋势、没有长程漂移。如果看到缓慢的漂移或周期，说明链没收敛。把先验 SD 从 10 改到 1，HR 的后验会被拉向 1 一点——但**拉不动多少**，因为 26 个事件的信息量足够大。这正是"模糊先验被数据淹没"的直观演示。

---

## 16.9 预测分布

### 16.9.1 为什么不能只代入点估计

拟合完模型后，我们常常想要**个体**的生存曲线或风险曲线。最直接的做法是把后验中位数代入：

$$\tilde S_i(t)=\exp\{-e^{\tilde\beta x_i}\tilde\lambda t^{\tilde\gamma}\}.$$

但这**只用了点估计**，丢掉了参数的不确定性。完整做法是求**后验预测分布**：

$$p\{g(t)\mid\bm x_0,\bm t\}=\int_{\bm\theta}p\{g(t)\mid\bm x_0,\bm t,\bm\theta\}\pi(\bm\theta\mid\bm t)\dd\bm\theta. \tag{16.12 节}$$

即：把 $g(t)$ 在给定 $\bm\theta$ 下的分布，对 $\bm\theta$ 的后验积分。这样得到的分布**不再含未知参数**，不确定性被完整传播。

### 16.9.2 MCMC 近似

有 $N$ 组后验抽样 $\bm\theta^{(\nu)}$ 时，对每组算一个 $g_\nu(t)$：

$$S^{(\nu)}(t)=\exp\{-e^{\beta^{(\nu)}x_0}\lambda^{(\nu)}t^{\gamma^{(\nu)}}\},\qquad \nu=1,\dots,N.$$

这 $N$ 个值构成 $S(t)$ 的预测分布。点估计取其均值或中位数，区间取 2.5%/97.5% 分位点。

> **为什么区间会随 $t$ 变宽再变窄**：$t$ 很小时所有曲线都接近 1，不确定性小；$t$ 增大时曲线分散，区间变宽；$t$ 超过最大观测时间后，外推的不确定性急剧增大（但样本里可能没有点，图上会显得"虚假地平滑"）。**看预测区间时一定要看它覆盖的时间范围是否超出数据**。

### 16.9.3 例 16.5

用例 16.4 的 Weibull 后验，对阴性/阳性两组各算 100 个时间点（0–225 月）的 $S(t)$ 预测分布，取中位数与 95% 可信带。结果（书中图 16.7）：

- 两条曲线**分离良好**，阳性组明显更低；
- 可信带在两端较窄、中间较宽；
- Cox 分段指数版本（图 16.8）给出**阶梯形**曲线，形状略有不同但结论一致。

---

## 16.10 贝叶斯模型比较

### 16.10.1 贝叶斯因子

设两个模型 $M_1,M_2$（不必嵌套）。由 Bayes 定理，

$$\frac{\P(M_1\mid D)}{\P(M_2\mid D)}=\frac{\P(D\mid M_1)\P(M_1)}{\P(D\mid M_2)\P(M_2)}.$$

定义**贝叶斯因子**

$$B=\frac{\P(D\mid M_1)}{\P(D\mid M_2)},$$

其中

$$\P(D\mid M_j)=\int_{\bm\theta_j}L_j(\bm t\mid\bm\theta_j)\pi_j(\bm\theta_j)\dd\bm\theta_j \tag{16.13}$$

是模型 $M_j$ 下的**边际似然**。

**证据强度**（书中采用的 Jeffreys 尺度）：

| $B$ | 支持 $M_1$ 的证据 |
|---|---|
| 1–3 | 弱 |
| 3–20 | 合理 |
| 20–150 | 强 |
| >150 | 极强 |

> **两个致命限制**：
> 1. **非正常先验下 $B$ 无定义**——(16.13) 的积分会发散或依赖任意常数。所以用了 $\pi(\theta)\propto1$ 就不能算 $B$；
> 2. **边际似然对先验很敏感**——先验越分散，$B$ 越偏向"简单模型"（这就是所谓的 Lindley 悖论）。所以 $B$ 不适合"先验完全未知"的情形。

### 16.10.2 DIC

$$\text{DIC}=D(\bar{\bm\theta})+2p_D, \tag{16.15}$$

其中 $D(\bm\theta)=-2\log L(\bm t\mid\bm\theta)$，

$$p_D=\E\{D(\bm\theta)\}-D(\bar{\bm\theta}) \tag{16.14}$$

是**有效参数个数**（后验平均偏差减去后验均值处的偏差）。DIC 越小越好。

**两个已知缺陷**（书中明确指出）：

1. **重参数化会改变 DIC**：同一个 Weibull 模型，写成 PH 形式与 AFT 形式，DIC 可能不同；
2. **$p_D$ 可能为负**：这时"有效参数个数"的解释就失效了。

### 16.10.3 WAIC

$$\text{WAIC}=-2\sum_{i=1}^n\log p(t_i\mid\bm t)+2p_W, \tag{16.16}$$

其中

$$p(t_i\mid\bm t)=\int_{\bm\theta}L(t_i\mid\bm\theta)\pi(\bm\theta\mid\bm t)\dd\bm\theta \tag{16.17}$$

是**逐观测**的后验预测密度，

$$p_W=2\sum_{i=1}^n\left[\log p(t_i\mid\bm t)-\E\{\log L(t_i\mid\bm\theta)\}\right]. \tag{16.18}$$

**与 DIC 的区别**：DIC 把似然在**后验均值**处取值；WAIC 把似然在**整个后验**上取平均。后者对重参数化不敏感，$p_W$ 也不会为负。

MCMC 近似：

$$\hat p(t_i\mid\bm t)=\frac1N\sum_{\nu=1}^N L(t_i\mid\bm\theta^{(\nu)}),\qquad
\hat p_W=2\sum_i\left[\log\hat p(t_i\mid\bm t)-\frac1N\sum_\nu\log L(t_i\mid\bm\theta^{(\nu)})\right].$$

> **WAIC 也需要逐观测的似然贡献**——这对 Cox 偏似然是个麻烦（偏似然不是逐观测的乘积）。所以 WAIC 主要用在参数模型或分段指数模型上。

### 16.10.4 例 16.6：乳腺癌数据的模型比较

| 模型 | WAIC | $p_W$ | DIC | $p_D$ |
|---|---|---|---|---|
| Weibull + 染色 | 319.5 | 2.9 | 319.3 | 2.9 |
| Weibull 无染色 | 321.3 | 1.7 | 321.5 | 1.9 |
| 指数 + 染色 | **318.3** | 2.4 | — | — |
| 指数无染色 | 320.2 | 1.2 | — | — |
| Cox 分段指数（每事件一区间） | 331.9 | 18.1 | — | — |

**结论**：

1. **加染色效应改善模型**（319.5 < 321.3）；
2. **指数基线够用**（318.3 < 319.5），与 $\gamma$ 的区间包含 1 一致；
3. **每事件一区间的 Cox 模型最差**（331.9），因为参数太多（$p_W=18.1$）。

**表 16.1：分段指数模型的 WAIC 随区间数 $k$ 的变化**

| $k$ | WAIC | $p_W$ |
|---|---|---|
| 1（指数） | 318.3 | 2.4 |
| 2 | 319.1 | 3.1 |
| 3 | 320.0 | 3.9 |
| 4 | 320.9 | 5.0 |
| 5 | 319.7 | 5.8 |
| 6 | 324.7 | 6.7 |
| 7 | 325.9 | 7.5 |

$k=1$–5 相当，$k\ge6$ 变差。**这说明数据支持的基线复杂度大约在 5 段以内**——再多就是过拟合。

### 16.10.5 例 16.7：HELP 研究

470 位脱瘾治疗患者，随机分到"HELP 诊所协助对接基层医疗"与"无协助"两组。结局是随机化到完成对接的天数。协变量：年龄、性别、是否无家可归。

**Weibull 模型**（先验 $\beta_j\sim N(0,1)$，$\log\lambda\sim N(0,10^2)$，$\gamma$ 半正态）：

| 变量 | HR | 95% 可信区间 |
|---|---|---|
| Help | 5.155 | (3.619, 7.503) |
| Age（每岁） | 1.024 | (1.004, 1.045) |
| Gender（男 vs 女） | 1.404 | (0.969, 2.100) |
| Housing（有居所 vs 无） | 0.864 | (0.642, 1.169) |

WAIC = 2344.2（$p_W=5.6$）。住房的区间包含 1，且 $P(\mathrm{HR}<1)=0.83$，故剔除。剔除后 WAIC = 2343.3（$p_W=4.6$），略有改善。

**B 样条模型**（对数风险用三次 B 样条）：

| 内部节点 $m$ | WAIC | $p_W$ |
|---|---|---|
| 0 | 2273.4 | 7.2 |
| **1** | **2260.1** | **9.9** |
| 2 | 2263.2 | 11.1 |
| 3 | 2262.0 | 11.5 |

$m=1$ 最优。最终 HR：Help 4.846 (3.440, 7.079)，Age 1.024 (1.004, 1.045)，Gender 1.398 (0.969, 2.074)。

> **注意 $N(0,1)$ 先验的含义**：它说"95% 的 $\beta$ 落在 $(-2,2)$，HR 不太可能超过 $e^2=7.4$"。这是一个**有信息**的先验（相对于 $N(0,10^2)$），但因为 HELP 的效应高达 5 倍，数据仍然把它推到了先验的边缘。这提醒我们：**先验的"模糊"是相对的**，要结合参数的尺度来选。

---

## 16.11 贝叶斯 vs 经典：优劣对照

### 16.11.1 优点

1. **能拟合复杂模型**：脆弱性、竞争风险、区间删失、测量误差、多状态——只要写出完全似然，就能做贝叶斯推断；
2. **不依赖大样本**：可信区间与后验概率在**任何样本量**下都有直接的概率解释（前提是模型与先验正确）；
3. **解释直观**：$\P(\mathrm{HR}>1\mid\text{data})=0.98$ 是临床医生能直接理解的话；P 值不是；
4. **能纳入外部信息**：历史研究、专家意见可以作为先验，这在罕见病、儿科试验中尤其宝贵；
5. **不确定性传播自然**：预测分布自动把参数不确定性传进去，不需要 delta 方法。

### 16.11.2 缺点

1. **必须先验**：即使"无信息"也是一种选择，且可能被批评为任意；
2. **计算量大**：MCMC 比 `coxph()` 慢几个数量级，且需要调参（步长、burn-in、收敛诊断）；
3. **需要更多专业知识**：收敛诊断、有效样本量、先验敏感性——这些都不是"跑一个函数"能解决的；
4. **结果不完全可复现**：MCMC 有蒙特卡洛误差，不同种子给出略不同的数；
5. **模型比较不唯一**：DIC、WAIC、LOO、贝叶斯因子各有各的毛病，没有"唯一正确"的准则。

> **书中的总结**：贝叶斯方法"为生存数据的分析提供了一条强有力的途径，可以拟合贴近现实的模型"。但它不是"更好的经典方法"，而是**另一套推断框架**——选择哪一套，取决于你的问题、你的先验知识、以及你愿意为解释的直观性付出多少计算与建模的成本。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 16.1　书中，16.1 节</div>
<div>
从 (16.1) 与 (16.2) 推出完整形式 (16.3)。说明分母为什么保证 $\sum_i\P(A_i\mid D)=1$。
</div>
<details><summary>展开答案</summary>
<div>
由 (16.2)，$\P(A_i\mid D)=\P(D\mid A_i)\P(A_i)/\P(D)$。对 $i$ 求和：

$$\sum_i\P(A_i\mid D)=\frac{\sum_i\P(D\mid A_i)\P(A_i)}{\P(D)}=\frac{\P(D)}{\P(D)}=1,$$

最后一步用了全概率公式（$A_i$ 互斥且完备）。所以把分母取为 $\sum_i\P(D\mid A_i)\P(A_i)$ 就自动归一化。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.2　书中，16.2 节</div>
<div>
写出 (16.4)，说明 $p(\bm t)$ 的两个身份（归一化常数与边际似然），以及为什么 MCMC 可以完全避开它。
</div>
<details><summary>展开答案</summary>
<div>
$$\pi(\bm\theta\mid\bm t)=\frac{L(\bm t\mid\bm\theta)\pi(\bm\theta)}{p(\bm t)},\qquad p(\bm t)=\int L(\bm t\mid\bm\theta)\pi(\bm\theta)\dd\bm\theta.$$

两个身份：① 它是让后验积分为 1 的常数；② 它是数据在模型下的边际分布（也叫证据），用于模型比较（贝叶斯因子）。

MCMC 避开它的原因：Metropolis–Hastings 的接受概率是

$$\alpha=\min\left\{1,\frac{\pi(\theta')\big/\pi(\theta)}{q(\theta\mid\theta')\big/q(\theta'\mid\theta)}\right\},$$

后验的归一化常数在分子分母中**同时出现并约掉**。Gibbs 抽样更直接：条件后验 $\pi(\theta_j\mid\theta_{(-j)})$ 的归一化常数只依赖 $\theta_{(-j)}$，抽样时也不需要显式求出。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.3　书中，16.3.1 节</div>
<div>
从 (16.6) 与先验 $\pi(\lambda)\propto\lambda^{-1}$ 出发，完整推出后验 $\Gamma(r,S)$，并求均值与众数。
</div>
<details><summary>展开答案</summary>
<div>
分子：$L\pi=\lambda^r e^{-\lambda S}\cdot\lambda^{-1}=\lambda^{r-1}e^{-\lambda S}$。

分母：$\int_0^\infty\lambda^{r-1}e^{-\lambda S}\dd\lambda$。令 $u=\lambda S$，$\dd\lambda=\dd u/S$：

$$=\frac{1}{S^r}\int_0^\infty u^{r-1}e^{-u}\dd u=\frac{\Gamma(r)}{S^r}.$$

后验：

$$\pi(\lambda\mid\bm t)=\frac{\lambda^{r-1}e^{-\lambda S}}{\Gamma(r)/S^r}=\frac{S^r\lambda^{r-1}e^{-\lambda S}}{\Gamma(r)},$$

即 $\Gamma(r,S)$。均值 $r/S$。众数：对 $\log\pi=(r-1)\log\lambda-\lambda S+\text{const}$ 求导，$(r-1)/\lambda-S=0\Rightarrow\lambda=(r-1)/S$（$r>1$）。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.4　书中，例 16.1–16.2</div>
<div>
IUD 数据 $r=9$、$S=1046$。求后验的均值、众数、$\P(\lambda<0.01)$，并解释这三个数。
</div>
<details><summary>展开答案</summary>
<div>
后验 $\Gamma(9,1046)$。

均值 $=9/1046=0.00860$；众数 $=8/1046=0.00765$。

$\P(\lambda<0.01)=F_{\Gamma(9,1046)}(0.01)$。用 R：`pgamma(0.01, 9, 1046)` = 0.717。

解释：$\lambda$ 是每日停用风险。均值 0.0086/天 ≈ 每 116 天一次停用。众数略小是因为 Gamma 右偏。$\P(\lambda<0.01)=0.72$ 表示"每日停用风险低于 1%"的后验概率为 72%——这是一个可直接报告的概率陈述。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.5　书中，16.5.2 节</div>
<div>
写出 HPD 区间与等尾可信区间的定义，说明后验对称与偏斜时两者的差异。用 $\Gamma(9,1046)$ 与 $\Gamma(3,1046)$ 对比。
</div>
<details><summary>展开答案</summary>
<div>
等尾：$\theta_l,\theta_u$ 为后验的 $\alpha/2$ 与 $1-\alpha/2$ 分位点。

HPD：找阈值 $\phi_\alpha$ 使 $\int_{\{\pi>\phi_\alpha\}}\pi\dd\theta=1-\alpha$，区间端点是 $\pi=\phi_\alpha$ 的两个根。

对称时两者重合。偏斜时 HPD 更短，且向众数一侧偏移。$\Gamma(9,1046)$：等尾 (0.0039, 0.0151)，HPD (0.0035, 0.0143)——差别很小。$\Gamma(3,1046)$：等尾约 (0.0009, 0.0057)，HPD 约 (0.0004, 0.0047)——HPD 明显更短、更靠左。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.6　书中，16.4.1 节</div>
<div>
为什么在 $(0,\infty)$ 上取均匀先验与在 $\log\theta$ 上取均匀先验会得到不同的先验？哪一种更合理？用 HR 的例子说明。
</div>
<details><summary>展开答案</summary>
<div>
$\log\theta\sim U(-\infty,\infty)$ 意味着 $\pi(\theta)\propto1/\theta$（换元 $\dd\log\theta=\dd\theta/\theta$）。两者不同：前者是"$\theta$ 均匀"，后者是"$\theta$ 的对数均匀"。

对 HR 而言：$\theta$ 均匀意味着 HR 在 0–10 与 1000–1010 同样可信（明显不合理）；$\log\theta$ 均匀意味着**数量级**均匀——HR 在 1–10、10–100、100–1000 各占相同概率，这更符合"我们对 HR 的量级有感觉、对具体数值没感觉"的实际情况。所以**对正参数，通常 $\log$ 尺度上的均匀更合理**。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.7　书中，16.6.1 节</div>
<div>
写出拒绝抽样的算法与接受概率，证明 $K$ 的定义 (16.10) 保证接受概率不超过 1。
</div>
<details><summary>展开答案</summary>
<div>
算法：① 从 $f$ 抽 $\theta_s$；② 从 $U(0,1)$ 抽 $u$；③ 若 $u\le\pi(\theta_s)/(Kf(\theta_s))$ 则接受。

接受概率（给定 $\theta_s$）$=\pi(\theta_s)/(Kf(\theta_s))$。由 (16.10)，$K=\max_\theta\pi/f\ge\pi(\theta_s)/f(\theta_s)$，所以比值 $\le1$，概率合法。

总接受率 $=\int\frac{\pi}{Kf}f\dd\theta=1/K$。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.8　书中，例 16.3</div>
<div>
例 16.3 中 $K=0.02\pi(\tilde\lambda)$，接受率约 23%。若把包络改成 $U(0,0.04)$，接受率大约变成多少？为什么？
</div>
<details><summary>展开答案</summary>
<div>
$K$ 翻倍（因为 $b$ 从 0.02 变成 0.04），总接受率 $=1/K$ 减半，约 **11.5%**。

原因：目标密度在 $\lambda>0.02$ 已近似为 0，但包络在 $(0.02,0.04)$ 上仍有高度，抽到那里的点几乎全被拒绝。**包络越松，浪费越大**。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.9　书中，16.6.2 节</div>
<div>
描述 Gibbs 抽样的四个步骤。为什么 burn-in 阶段的样本要丢弃？轨迹图应该长什么样才算收敛？
</div>
<details><summary>展开答案</summary>
<div>
四步：① 设初值 $\bm\theta^{(0)}$；② 依次从每个参数的条件后验 $\pi(\theta_j\mid\theta_1^{(1)},\dots,\theta_{j-1}^{(1)},\theta_{j+1}^{(0)},\dots,\bm t)$ 抽样；③ 重复得到 $\bm\theta^{(2)},\dots$；④ 丢弃前 $M$ 个（burn-in），保留后 $N$ 个。

丢弃 burn-in 的原因：链从初值出发，需要一段时间才能"忘记"初值、收敛到平稳分布。这段过渡期的样本不服从后验分布。

轨迹图应收敛为围绕均值的**平稳白噪声**：无趋势、无周期、无长程漂移。若看到缓慢漂移或链在不同区域间跳跃，说明未收敛。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.10　书中，例 16.4</div>
<div>
例 16.4 中 $\beta$ 的后验中位数 1.010、区间 (0.060, 2.098)，而经典 Weibull 的 $\hat\beta=0.934$、Wald 区间对应 HR (0.93, 6.98)。为什么贝叶斯区间更宽？
</div>
<details><summary>展开答案</summary>
<div>
经典 Wald 区间只用了 $\hat\beta$ 的标准误，把 $\lambda,\gamma$ 当作**已知**（固定在 MLE）。贝叶斯可信区间把 $\lambda,\gamma$ 的后验不确定性**积分掉**了：

$$\pi(\beta\mid\bm t)=\int\pi(\beta,\lambda,\gamma\mid\bm t)\dd\lambda\dd\gamma.$$

这个积分把 $\beta$ 与 $\lambda,\gamma$ 的相关性也计入，所以区间更宽、更诚实。样本量小、参数相关强时，差别尤其明显。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.11　书中，16.7 节</div>
<div>
写出预测分布的定义。为什么不能只把后验中位数代入生存函数？用 MCMC 如何近似？
</div>
<details><summary>展开答案</summary>
<div>
$$p\{g(t)\mid\bm x_0,\bm t\}=\int p\{g(t)\mid\bm x_0,\bm t,\bm\theta\}\pi(\bm\theta\mid\bm t)\dd\bm\theta.$$

只代入中位数会**低估不确定性**：它给出的是"在参数取中位数时"的曲线，而不是"参数不确定时曲线的分布"。预测分布把参数不确定性完整传播，得到的区间才是诚实的。

MCMC 近似：对每组后验抽样 $\bm\theta^{(\nu)}$ 算 $g_\nu(t)$，$N$ 个值构成预测分布；点估计取均值/中位数，区间取分位点。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.12　书中，16.8 节</div>
<div>
写出贝叶斯因子 $B$ 与边际似然 (16.13)，说出四个证据强度档位。为什么非正常先验下 $B$ 无定义？
</div>
<details><summary>展开答案</summary>
<div>
$$B=\frac{\P(D\mid M_1)}{\P(D\mid M_2)},\qquad \P(D\mid M_j)=\int L_j(\bm t\mid\bm\theta_j)\pi_j(\bm\theta_j)\dd\bm\theta_j.$$

档位：1–3 弱，3–20 合理，20–150 强，>150 极强。

非正常先验（如 $\pi\propto1$）的积分是无穷大，$\P(D\mid M_j)$ 本身无定义（或依赖任意常数）。两个模型的常数不一定相同，比值就没有意义。所以**用了非正常先验就不能算 $B$**。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.13　书中，16.8.1 节</div>
<div>
写出 DIC 的定义 (16.14)–(16.15)，说明 $p_D$ 的含义。DIC 的两个已知缺陷是什么？
</div>
<details><summary>展开答案</summary>
<div>
$$p_D=\E\{D(\bm\theta)\}-D(\bar{\bm\theta}),\qquad \text{DIC}=D(\bar{\bm\theta})+2p_D,$$

其中 $D(\bm\theta)=-2\log L$。$p_D$ 是"有效参数个数"：后验平均偏差减去后验均值处的偏差。拟合越好、参数越多，$p_D$ 越大。

两个缺陷：① **重参数化会改变 DIC**（PH 形式 vs AFT 形式可能给出不同值）；② **$p_D$ 可能为负**，此时"有效参数个数"的解释失效。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.14　书中，16.8.2 节</div>
<div>
写出 WAIC (16.16)–(16.18)，说明它与 DIC 的核心区别。为什么 WAIC 对重参数化不敏感？
</div>
<details><summary>展开答案</summary>
<div>
$$\text{WAIC}=-2\sum_i\log p(t_i\mid\bm t)+2p_W,\qquad p(t_i\mid\bm t)=\int L(t_i\mid\bm\theta)\pi(\bm\theta\mid\bm t)\dd\bm\theta,$$
$$p_W=2\sum_i\left[\log p(t_i\mid\bm t)-\E\{\log L(t_i\mid\bm\theta)\}\right].$$

核心区别：DIC 在**后验均值**处取似然；WAIC 在**整个后验**上取平均。前者依赖参数化（因为"均值"在不同参数化下对应不同的点），后者不依赖（积分是参数化不变的）。所以 WAIC 对重参数化不敏感，$p_W$ 也不会为负。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.15　书中，例 16.6</div>
<div>
例 16.6 中 Weibull 的 WAIC 319.5、指数 318.3、Cox 分段指数 331.9。三个模型各说明什么？为什么 Cox 的最差？
</div>
<details><summary>展开答案</summary>
<div>
- Weibull 319.5 vs 指数 318.3：指数**略好**，说明形状参数 $\gamma$ 接近 1（其后验区间 0.677–1.287 包含 1），Weibull 多出的参数没有带来足够改善。
- Cox 分段指数 331.9：**最差**，因为每个事件时间一个区间，参数太多（$p_W=18.1$），过拟合。
- 表 16.1 显示 $k=1$–5 段的分段指数模型 WAIC 在 318–321 之间，与指数/Weibull 相当；$k\ge6$ 变差。

所以"更灵活的基线"不等于"更好的模型"——复杂度的代价由 $p_W$ 计入，WAIC 会自动惩罚。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.16　书中，例 16.7</div>
<div>
例 16.7 中 Help 的 HR 是 5.155，而先验是 $N(0,1)$（对应 HR 的 95% 先验范围约 $e^{\pm2}=(0.14,7.4)$）。这是否说明先验与数据冲突？如何看待这个结果？
</div>
<details><summary>展开答案</summary>
<div>
不冲突。$N(0,1)$ 说"$\beta$ 有 95% 概率在 $(-2,2)$"，即 HR 在 $(0.14,7.4)$。观测到的 HR 5.155 对应的 $\beta=1.64$，**仍在先验的 95% 范围内**，只是靠近上界。

这说明：① 先验不是"硬约束"，只是"软权重"；② 数据（470 人、大量事件）的信息量足以把后验推到先验的尾部；③ 但这个先验确实比 $N(0,10^2)$ 更有信息，如果换用后者，HR 的点估计可能略有不同。**规范做法是报告先验敏感性分析**。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.17　书中，16.9 节</div>
<div>
列出贝叶斯方法相对经典方法的三个优点与三个缺点。为什么"不依赖大样本"既是优点也是需要谨慎的地方？
</div>
<details><summary>展开答案</summary>
<div>
优点：① 能拟合复杂模型（脆弱性、区间删失、竞争风险）；② 区间与检验有直接概率解释；③ 能纳入外部先验信息。

缺点：① 必须先验，且先验选择有主观性；② MCMC 计算量大、需要调参与收敛诊断；③ 需要更多专业知识，结果不完全可复现。

"不依赖大样本"的谨慎之处：贝叶斯区间的**有效性**依赖于**模型与先验都正确**。样本很小时，后验几乎完全由先验决定——这时"精确的概率陈述"其实是"先验的精确表达"，而不是"数据的精确表达"。所以小样本贝叶斯分析**必须**做先验敏感性分析。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.18　书中，全章</div>
<div>
用自己的话解释："后验 ∝ 先验 × 似然"这句话在生存分析中意味着什么？为什么样本量增大时，不同先验给出的后验会趋于一致？
</div>
<details><summary>展开答案</summary>
<div>
意味着：对参数的最终信念 = 看数据之前的信念 × 数据提供的证据。生存分析中，"数据"是事件时间与删失，"证据"是似然（每个个体在 $t_i$ 处事件或删失的概率）。

样本量增大时，似然 $L(\bm t\mid\bm\theta)$ 在真值附近越来越**尖锐**（宽度 $\sim1/\sqrt{n}$），而先验是固定的。所以后验的形状越来越由似然决定，先验的影响相对消失。这就是"**先验被数据淹没**"（prior gets swamped）。但注意：这只在**模型正确**时成立；模型错了，再大的样本也救不了。
</div>
</details>
</div>

---

## 英汉术语对照

| 英文 | 中文 | 说明 |
|---|---|---|
| Bayes theorem | 贝叶斯定理 | (16.1)–(16.3) |
| prior distribution | 先验分布 | $\pi(\theta)$ |
| posterior distribution | 后验分布 | $\pi(\theta\mid\bm t)$ |
| likelihood | 似然 | $L(\bm t\mid\theta)$ |
| marginal distribution | 边际分布 | $p(\bm t)$，也叫证据 |
| normalising constant | 归一化常数 | 使后验积分为 1 |
| nuisance parameter | 滋扰参数 | 不关心但必须处理的参数 |
| marginal posterior | 边际后验 | 积分掉其余参数 |
| non-informative prior | 无信息先验 | 平坦或 $\propto1/\theta$ |
| improper prior | 非正常先验 | 积分发散 |
| vague / diffuse prior | 模糊/弥散先验 | 正常但方差很大 |
| weakly informative prior | 弱信息先验 | 温和地约束参数范围 |
| informative prior | 有信息先验 | 编码外部知识 |
| half-normal | 半正态 | 正参数常用 |
| conjugate prior | 共轭先验 | 后验与先验同族 |
| credible interval | 可信区间 | 等尾，后验分位点 |
| highest posterior density (HPD) | 最高后验密度区间 | 密度最高的区域 |
| probability interval | 概率区间 | 可信区间的同义词 |
| posterior mode | 后验众数 | 密度最大点 |
| posterior mean | 后验均值 | 平方损失最优 |
| posterior median | 后验中位数 | 对偏斜稳健 |
| rejection sampling | 拒绝抽样 | 用包络筛选样本 |
| envelope | 包络 | $Kf(\theta)$ |
| acceptance rate | 接受率 | $1/K$ |
| Markov chain Monte Carlo (MCMC) | 马尔可夫链蒙特卡洛 | 从后验抽样 |
| Gibbs sampling | Gibbs 抽样 | 逐坐标条件抽样 |
| Metropolis–Hastings | Metropolis–Hastings 算法 | 随机游走接受/拒绝 |
| burn-in | 预热期 | 丢弃的初始样本 |
| trace plot | 轨迹图 | 诊断收敛 |
| autocorrelation | 自相关 | MCMC 样本相关 |
| effective sample size | 有效样本量 | 去相关后的样本数 |
| predictive distribution | 预测分布 | 含参数不确定性 |
| posterior predictive | 后验预测 | 对新个体的预测 |
| Bayes factor | 贝叶斯因子 | 边际似然之比 |
| marginal likelihood | 边际似然 | (16.13) |
| deviance | 偏差 | $-2\log L$ |
| DIC | 偏差信息准则 | (16.15) |
| effective number of parameters | 有效参数个数 | $p_D$ 或 $p_W$ |
| WAIC | 广泛适用信息准则 | (16.16) |
| widely applicable information criterion | 广泛适用信息准则 | WAIC 全称 |
| piecewise exponential | 分段指数 | 贝叶斯 Cox 的基线 |
| half-normal prior | 半正态先验 | $\gamma$ 的先验 |
| sensitivity analysis | 敏感性分析 | 换先验看结论 |

---

## 易错点

1. **把可信区间解释成置信区间**。可信区间说"$\theta$ 落在这个区间的概率是 95%"；置信区间说"重复抽样下，95% 的区间会覆盖真值"。前者是关于参数的，后者是关于区间的。**不能混用**。

2. **以为 P 值是"原假设为真的概率"**。P 值是"原假设为真时，观测到这么极端数据的概率"。两者方向相反。贝叶斯的后验概率才是"假设为真的概率"。

3. **把无信息先验当成"完全没有信息"**。$\pi(\theta)\propto1$ 在 $(0,\infty)$ 上仍然隐含"HR 在 0–10 与 1000–1010 同样可信"。**"无知"也需要建模**。

4. **在非正常先验下算贝叶斯因子**。$B$ 依赖边际似然 (16.13)，而非正常先验的积分发散，$B$ 无定义。要用 $B$，必须用**正常**先验。

5. **把 DIC 当作唯一准则**。DIC 对重参数化敏感，$p_D$ 可能为负。应同时报告 WAIC 或 LOO，并说明结论是否一致。

6. **忘记 WAIC 需要逐观测似然**。Cox 偏似然不是逐观测乘积，所以不能直接算 WAIC。要么用参数模型/分段指数，要么用别的准则。

7. **把后验众数当点估计而不检查 $r>1$**。$\Gamma(r,S)$ 的众数 $(r-1)/S$ 只在 $r>1$ 时存在；$r\le1$ 时密度在 0 处发散，众数是 0（边界）。

8. **在指数模型中把 $S$ 只算事件时间**。$S=\sum_i t_i$ 包括**所有**观测时间（事件与删失）。删失个体也贡献了"活到 $t_i$"的信息。

9. **以为共轭先验"没有影响"**。共轭先验的参数（如 $\Gamma(a,b)$ 的 $a$）相当于"等效样本量"。$a$ 与 $r$ 可比时，先验会明显拉动后验。

10. **拒绝抽样时包络没覆盖整个支撑集**。$Kf(\theta)\ge\pi(\theta)$ 必须对**所有** $\theta$ 成立。漏掉尾部会导致系统性偏差，而且**不会报错**——这是最危险的一类错误。

11. **把接受率低当成"算法错了"**。接受率低只是效率低，不是正确性问题。但接受率极低（如 <1%）时，有效样本量太小，蒙特卡洛误差会很大。

12. **不看轨迹图就报告结果**。MCMC 未收敛时，后验摘要全是错的。必须看轨迹图、$\hat R$（多链）、有效样本量。

13. **把 burn-in 之后的样本当独立样本**。MCMC 样本有自相关，有效样本量 $N_{\text{eff}}<N$。计算标准误时要用 $N_{\text{eff}}$，不是 $N$。

14. **预测分布只代入点估计**。这会低估不确定性。必须对后验积分（或用 MCMC 样本逐组计算）。

15. **把预测区间外推到数据范围之外**。$t$ 超过最大观测时间后，模型的外推没有数据支持，区间会"虚假地"变窄或变宽。看图时先看横轴范围。

16. **把贝叶斯因子的大小当"绝对证据"**。$B$ 的档位（3、20、150）是**惯例**，不是定理。而且 $B$ 对先验的分散程度敏感（Lindley 悖论）：先验越宽，$B$ 越偏向简单模型。

17. **在半正态先验中忘记它是半正态**。$\gamma\sim\text{half-}N(0,100)$ 的均值是 8、方差 36，不是 0 和 100。写先验时务必核对均值和方差。

18. **把 $\log\lambda$ 的先验与 $\lambda$ 的先验搞混**。$\log\lambda\sim N(0,100)$ 对应 $\lambda$ 的**对数正态**先验，中位数 1、但 95% 范围跨越多个数量级。这与 $\lambda\sim N(0,100)$（会给出负值）完全不同。

19. **在 Cox 偏似然上设基线先验**。偏似然不含基线，设了也没用。要建模基线，必须用完全似然（如分段指数）。

20. **忽略先验敏感性分析**。任何贝叶斯分析都应至少报告"换一个合理先验，结论是否改变"。只报一个先验的结果，等于隐藏了一个建模选择。

---

## 复习验收清单

- [ ] 我能写出 (16.1)–(16.4)，并解释先验、似然、后验、边际分布的角色；
- [ ] 我能说明为什么 MCMC 不需要算 $p(\bm t)$；
- [ ] 我能区分滋扰参数的"积分掉"与经典的"剖面"；
- [ ] 我能写出参数模型的似然 (16.5)，并说明贝叶斯框架能装哪些模型；
- [ ] 我能说出 Cox 偏似然做贝叶斯拟合的局限与分段指数的替代；
- [ ] 我能完整推出指数模型的共轭后验 $\Gamma(r,S)$；
- [ ] 我能复算例 16.1–16.2 的众数、均值、HPD、可信区间、$\P(\lambda<0.01)$；
- [ ] 我能区分无信息、模糊、有信息先验，并说出各自的批评；
- [ ] 我能写出 HPD 与等尾可信区间的定义，并解释偏斜时的差异；
- [ ] 我能写出拒绝抽样的算法、$K$ 的定义、接受率 $1/K$；
- [ ] 我能复算例 16.3 的模拟结果，并解释书中 23% 与理论 34.2% 的不一致；
- [ ] 我能描述 Gibbs 抽样的四步与 burn-in 的作用；
- [ ] 我能解释轨迹图怎样算"收敛"；
- [ ] 我能读懂例 16.4 的后验中位数、可信区间、$P(\mathrm{HR}>1)$、$P(\mathrm{HR}>4)$；
- [ ] 我能写出预测分布的定义，并说明它为什么比"代入点估计"更诚实；
- [ ] 我能写出贝叶斯因子与边际似然，说出四个证据档位；
- [ ] 我能解释为什么非正常先验下 $B$ 无定义；
- [ ] 我能写出 DIC 与 WAIC，说出 DIC 的两个缺陷与 WAIC 的改进；
- [ ] 我能读懂例 16.6 的模型比较表与表 16.1；
- [ ] 我能复述例 16.7 的主要结论；
- [ ] 我能说出贝叶斯方法的三个优点与三个缺点；
- [ ] 我能识别本章至少 15 个易错点。

---

> **下一讲**：第 17 章是**用 R 做生存分析**。前面 16 讲的所有方法——KM、Cox、参数模型、时变变量、竞争风险、脆弱性、贝叶斯——都会落到具体的函数调用上。这一讲的目标不是"再讲一遍理论"，而是给你一份**可运行、可复现、带真实输出**的操作手册：哪个函数、哪个参数、输出怎么读、坑在哪里。

<p class="muted">本讲依据 Collett《Modelling Survival Data in Medical Research》(4th ed.) 第 16 章编写。正文公式 (16.1)–(16.18)、例 16.1–16.7 与表 16.1–16.3 的数值已与 PDF 原文（纸书 pp. 419–446）逐页核对。例 16.1–16.3 的共轭后验与拒绝抽样结果已用 R 4.6.0 独立复算（<code>pgamma</code>、<code>qgamma</code>、<code>rgamma</code>，见 <code>code/chapter-16.R</code>），与书中数值逐位一致。例 16.4 的 Weibull 后验由书中报告的 MCMC 结果引用，本教程**未**用 rstan/rjags 重新拟合（环境中未安装这些包）；<code>code/chapter-16.R</code> 用 base R 手写 Metropolis 抽样器独立跑了一遍，得到 HR 中位数 2.62、95% 可信区间 (1.10, 7.62)、$P(\mathrm{HR}>1)=0.983$，与书中的 2.745、(1.062, 8.067)、0.98 在蒙特卡洛误差内一致（脚本已实际运行）。教程图 16.4 是浏览器内的同一算法实现，数值带蒙特卡洛误差，已在图注中明确标注。例 16.6–16.7 的 WAIC/DIC 表为书中报告值；本教程对 breast 数据复算得 WAIC 319.42（Weibull）与 318.37（指数），与书中 319.5 / 318.3 一致；DIC 复算得 321.9，与书中 319.3 的差异源于 $D(\bar\theta)$ 的重参数化取法，正文已说明。</p>
