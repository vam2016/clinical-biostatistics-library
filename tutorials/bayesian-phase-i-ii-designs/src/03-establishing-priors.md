# 第 3 章　设定先验

> “贝叶斯方法……存在先验分布选择这一严重困难。”
>
> —— Dennis Lindley（原书第 3 章题记）
>
> 第 2 章把 Ⅰ–Ⅱ 期设计写成一个“当前数据 → 后验 → 可接受方案集 → 下一队列决策”的循环。这个循环的起点不是数据，而是**先验**：在第一批 3 名患者的数据到来之前，先验已经决定了模型会怎样解读这 3 个结局。本讲讨论三件事：什么样的先验会让设计“病态”；怎样用有效样本量（ESS）量化先验信息；怎样从医生的专家取值反推出先验超参数。
>
> 本讲依据原书第 3 章（印刷 43–57，PDF 58–72，译本 `chapter06.html`；印刷 58 是章末空白页）。原书这一章只有 Table 3.1 一张表，没有正文图；译本里的 1 个 `<figure>` 是 Table 3.1 的图片版。教程把 Table 3.1 重画为 HTML 表，并另加 3 张教学交互图（图 3.1–3.3），不拷贝原书图片。

## 学习目标

读完这一讲，你应该能够：

1. 解释为什么在早期试验中，实值参数上的“无信息”先验可能在结局概率上并不是无信息的；
2. 区分**实值参数域**与**结局概率域**上的先验，并说明为什么专家取值应当在后者上进行；
3. 写出 logistic 模型 (3.1) 与安全停止规则，说明 $\alpha,\log\beta\sim N(0,100^2)$ 怎样把诱导先验推向 0 和 1；
4. 用“过度弥散”与“过度信息”两个反例说明先验方差的两难，并解释“三只小熊”先验为什么是折中；
5. 定义 beta 先验的 ESS，解释“伪观测”含义，并说明为什么 $\mathrm{Beta}(\tilde a,\tilde b)$ 的 ESS 是 $\tilde a+\tilde b$；
6. 陈述 Morita 等人的 ESS 一般构造：$\epsilon$-信息先验、后验 $q_m$、与目标先验 $p$ 的距离；
7. 用 beta 矩匹配公式 $\widehat{\mathrm{ESS}}_j=\tilde\mu_j(1-\tilde\mu_j)/\tilde\sigma_j^2-1$ 计算近似 ESS，并说明它依赖定义与近似；
8. 说明 ESS 不是先验单独的属性，也不具有可加性；
9. 由两个专家取值解出 logistic 超均值：毒性 $(.25,.75)$ 与疗效 $(.10,.40)$；
10. 说明为什么“专家取值个数 = 参数个数”的维数匹配法在联合试验中会浪费信息；
11. 描述最小二乘算法的四步与伪抽样算法的五步，并说明各自的适用条件与失败模式；
12. 解释超均值（由专家取值确定）与超方差（由 ESS/运行特性校准）的分工；
13. 读懂 Table 3.1 的三种先验在三个情景下的剂量选中比例与提前停止概率，并能判断哪一种先验“不安全”。

## 先修检查

这一讲把第 2 章的贝叶斯循环具体化为“先验怎么定”。下面这些工具会反复出现；哪一项不熟，先补哪一项。

| 概念 | 一句话回顾 | 本讲哪里用到 |
|---|---|---|
| 贝叶斯定理 | $p(\theta\mid\mathcal D)\propto p(\mathcal D\mid\theta)p(\theta)$ | 3.1 的后验与诱导先验 |
| beta–二项共轭 | $\mathrm{Beta}(a,b)$ 先验 + $y/n$ → $\mathrm{Beta}(a+y,b+n-y)$ | 3.2 的 ESS 原型 |
| 后验均值 | $(a+y)/(a+b+n)$，可看作先验均值与样本比例的加权平均 | 3.2、3.3 |
| logit / logistic | $\operatorname{logit}(p)=\log\{p/(1-p)\}$，$\pi=e^\eta/(1+e^\eta)$ | 3.1、3.3 的回归模型 |
| 正态先验与诱导分布 | 若 $\theta$ 正态，非线性函数 $\pi(\theta)$ 的分布通常不是正态 | 3.1 的诱导先验 |
| 蒙特卡洛 | 从先验抽样、对样本做变换，可近似任意诱导分布 | 图 3.1、R 复算 |
| 优化 | 最小二乘、MLE、数值求解方程组 | 3.3 的两种算法 |
| R 基础 | 会写 `rnorm`、`plogis`、`qlogis`、`glm`、`optim`、矩阵求解 | `code/chapter-03.R` |

**补丁（3–5 行）**：若记不清共轭更新，记住“先验 $\mathrm{Beta}(a,b)$ 加上 $y$ 次成功、$n-y$ 次失败 → 后验 $\mathrm{Beta}(a+y,b+n-y)$”；先验的“总和” $a+b$ 增加 $n$，这就是 ESS 的直观来源。若记不清 logit，记住 $\operatorname{logit}(.25)=-1.0986$、$\operatorname{logit}(.75)=1.0986$；这两个数会在 3.3 的方程里出现。

---

## 3.1 病态先验

### 3.1.1 先验该在哪个尺度上设定？

给定一个贝叶斯模型，最省事的先验设定似乎是：把超均值都取 0，把超方差取得非常大，例如对每个 $\theta_j$ 取

$$
\tilde\mu_j=E(\theta_j)=0,\qquad \tilde\sigma_j^2=\operatorname{var}(\theta_j)=100^2,
$$

以此保证先验“无信息”。这种做法在一般贝叶斯数据分析中很常见；但当模型是**早期试验设计的基础**时，它可能产生很糟糕的后果。原因不是抽象的：试验早期只有极少量数据，而第一批 3 名患者的数据往往就要用来给第二个队列选剂量。此时，一个号称“无信息”的先验可能对后验、进而对自适应决策产生不可忽略的影响。

原书引用了 Tsutakawa（1975）、Tsutakawa 与 Lin（1986）、Grieve（1988）的一条建议：对二元结局的贝叶斯回归，**先验应当在结局概率的取值范围内提炼**，而不是在模型线性组件里那些实值参数上设定。理由很直接：$\alpha$ 与 $\beta$ 本质上是统计对象；$\beta=.2$、$2$ 或 $20$ 没有直观的临床含义；而 $\pi_T=.25$ 或 $\pi_T=.75$ 是医生能理解、能讨论、能检查的量。

<div class="box key">
<div class="box-title">本讲的核心区分：参数尺度 vs 概率尺度</div>
<p>“先验方差很大”只说明在 $\theta$ 尺度上不确定，不等于在 $\pi(\theta)$ 尺度上无信息。经过 logistic 变换之后，一个方差很大的正态先验可能把大部分质量推到 $\pi$ 的 0 和 1 两端；一个方差很小的正态先验则可能把 $\pi$ 锁在一个很窄的区间。**判断先验信息量，必须看它在结局概率上的诱导分布，而不是只看 $\theta$ 的超方差。**</p>
</div>

### 3.1.2 过度弥散：CRM 例子

原书用一个 Ⅰ 期 CRM 设计来说明“过度弥散”的问题。设计设定如下：

- 5 个标准化剂量 $x=-2,-1,0,1,2$；
- 目标毒性概率 $\pi_T^*=.30$；
- 最大样本量 $N=45$，队列大小 3；
- 二元毒性指标 $Y_T$；
- logistic 模型

$$
\pi_T(x,\alpha,\beta\mid\tilde\theta)
=\frac{e^{\alpha+\beta x}}{1+e^{\alpha+\beta x}},\tag{3.1}
$$

其中 $\beta>0$ 保证毒性随剂量增加。先验超参数向量为 $\tilde\theta=(\tilde\mu_\alpha,\tilde\mu_\beta,\tilde\sigma_\alpha^2,\tilde\sigma_\beta^2)$。

常规安全规则：若最低剂量与 $\pi_T^*=.30$ 相比毒性过高，则提前终止试验；具体写成

$$
\Pr\{\pi_T(-2,\alpha,\beta\mid\tilde\theta)>.30\mid\mathcal D_n\}>.90. \tag{3.1a}
$$

假定采用所谓“无信息”先验

$$
\alpha,\log(\beta)\sim iid\ N(0,100^2). \tag{3.1b}
$$

这个先验给出的设计有**病态性质**：

- 若真实毒性概率为 $(.25,.30,.35,.40,.45)$，从而剂量 $x=-1$ 最优，则以概率 **.32** 提前停止试验且不选定任何剂量；
- 若真实毒性概率为 $(.30,.35,.40,.45,.50)$，从而剂量 $x=-2$ 最优，则以概率 **.50** 提前停止试验且不选定任何剂量。

原因并不是“先验太大所以后验很宽”这么简单。真正的原因是：$\alpha$ 与 $\log(\beta)$ 的先验均值为 0，超方差为 $100^2$，经过 logistic 变换后，$\pi_T(-2,\alpha,\beta\mid\tilde\theta)$ 的**诱导先验**在 1 附近堆积了过多质量，也在 0 附近堆积了大量质量。用本讲的蒙特卡洛复算（图 3.1 与 `code/chapter-03.R`）可以看到，在 $x=-2$ 处：

| 先验 | $\sigma^2$ | 均值 | 标准差 | $\Pr(\pi<.01)$ | $\Pr(\pi>.99)$ | $\Pr(.10<\pi<.90)$ |
|---|---:|---:|---:|---:|---:|---:|
| 过度信息 | .25 | .139 | .111 | .054 | .000 | .552 |
| 三只小熊 | 9 | .173 | .288 | .485 | .009 | .274 |
| 过度弥散 | 10,000 | .257 | .435 | **.734** | **.248** | **.009** |

“过度弥散”先验只有约 **0.9%** 的质量落在 $(.10,.90)$，约 73% 落在 .01 以下、25% 落在 .99 以上。它在 $\theta$ 尺度上“没有信息”，在 $\pi$ 尺度上却把答案预先写成了“几乎肯定无毒”或“几乎肯定剧毒”。早期数据无法可靠地克服这种两端堆集，于是安全规则要么过早叫停，要么在后验仍偏向 1 时继续给出危险剂量。原书的 .32 与 .50 提前停止概率，正是这种病态行为的表现。

<div class="box">
<div class="box-title">教学补充：为什么两端堆集会导致“过早停止”</div>
<p>安全规则的触发条件是后验 $\Pr\{\pi_T(-2)>.30\mid\mathcal D_n\}>.90$。如果先验在 1 附近有 25% 的质量，那么即使真实毒性只有 .25，前几例数据也可能把后验概率推过 .90；反过来，如果先验在 0 附近有 73% 的质量，后验又可能压低毒性估计。两种极端都会让“是否继续”这个判断变得不稳定。**先验不是把不确定性“均匀摊开”，而是把不确定性错误地分配到了两个极端。**</p>
</div>

### 交互演示：图 3.1　诱导先验在 0 与 1 两端堆集

```html
<div class="viz" data-viz id="viz-03-induced">
  <div class="viz-head">
    <p class="viz-title">图 3.1　“无信息”在 θ 尺度上，不等于在 π 尺度上无信息</p>
    <p class="viz-sub">从三个先验分别抽取 α 与 log(β)，计算 π_T(x)=logistic(α+βx) 的诱导分布。柱高是密度；红色柱是落在 (.01,.99) 之外的部分。数据为教学模拟（20,000 次抽样），用于解释原书 3.1 节的例子。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v31-prior">先验</label><select id="v31-prior">
        <option value="tight">过度信息：σ²=.25，均值 0</option>
        <option value="bears" selected>三只小熊：σ²=9，α~N(-1.51,9), logβ~N(-.44,9)</option>
        <option value="uninf">过度弥散：σ²=10,000，均值 0</option>
      </select></div>
      <div class="ctl"><label for="v31-dose">剂量 x</label><select id="v31-dose">
        <option value="-2" selected>-2（最低剂量）</option>
        <option value="-1">-1</option>
        <option value="0">0</option>
        <option value="1">1</option>
        <option value="2">2（最高剂量）</option>
      </select></div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v31-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v31-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>落在 (.01,.99) 内</span>
      <span class="item"><span class="swatch" style="background:var(--danger)"></span>落在两端</span>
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
  function makeNormal(seed) {
    var rnd = mulberry32(seed), spare = null;
    return function (mu, sd) {
      if (spare !== null) { var z = spare; spare = null; return mu + sd * z; }
      var u = 0, v = 0;
      while (u === 0) u = rnd();
      while (v === 0) v = rnd();
      var r = Math.sqrt(-2 * Math.log(u));
      var z0 = r * Math.cos(2 * Math.PI * v);
      spare = r * Math.sin(2 * Math.PI * v);
      return mu + sd * z0;
    };
  }
  function init() {
    var host = document.getElementById("v31-fig");
    if (!host || !window.Phase12) return;
    var P = window.Phase12;
    var priorSel = document.getElementById("v31-prior");
    var doseSel = document.getElementById("v31-dose");
    var read = document.getElementById("v31-readout");
    var PRESETS = {
      tight: { ma: 0, mb: 0, va: .25, vb: .25, label: "过度信息 σ²=.25，均值 0" },
      bears: { ma: -1.51, mb: -.44, va: 9, vb: 9, label: "三只小熊 σ²=9，α~N(-1.51,9), logβ~N(-.44,9)" },
      uninf: { ma: 0, mb: 0, va: 10000, vb: 10000, label: "过度弥散 σ²=10,000，均值 0" }
    };
    function draw() {
      var kind = priorSel.value, x = +doseSel.value;
      var pres = PRESETS[kind];
      var nrm = makeNormal(20261114 + x * 7 + (kind === "bears" ? 1 : kind === "uninf" ? 2 : 3));
      var M = 20000, ps = new Array(M);
      for (var i = 0; i < M; i++) {
        var a = nrm(pres.ma, Math.sqrt(pres.va));
        var lb = nrm(pres.mb, Math.sqrt(pres.vb));
        ps[i] = 1 / (1 + Math.exp(-(a + Math.exp(lb) * x)));
      }
      var B = 50, bins = new Array(B);
      for (var b = 0; b < B; b++) bins[b] = 0;
      var lo = 0, hi = 0, mid = 0, sum = 0, sum2 = 0;
      for (var j = 0; j < M; j++) {
        var p = ps[j], bi = Math.min(B - 1, Math.floor(p * B));
        bins[bi]++; sum += p; sum2 += p * p;
        if (p < .01) lo++; else if (p > .99) hi++; else if (p > .10 && p < .90) mid++;
      }
      var mean = sum / M, sd = Math.sqrt(Math.max(0, sum2 / M - mean * mean));
      var dens = bins.map(function (c) { return c / (M * (1 / B)); });
      var maxD = Math.max.apply(null, dens);
      var chart = new P.Chart(host, {
        height: 330, margin: { top: 20, right: 22, bottom: 52, left: 62 },
        xDomain: [0, 1], yDomain: [0, Math.max(2.2, maxD * 1.12)],
        xTicks: 5, yTicks: 4,
        xLabel: "π_T(x)（毒性概率）", yLabel: "诱导先验密度",
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0, 1], [0, Math.max(2.2, maxD * 1.12)]).axes();
      for (var k = 0; k < B; k++) {
        var x0 = k / B, w = 1 / B;
        var tail = x0 < .01 || x0 + w > .99;
        chart.rect(x0, 0, w, dens[k], { color: tail ? "var(--danger)" : "var(--series-1)", opacity: tail ? .85 : .78 });
      }
      chart.vline(.01, { color: "var(--line-strong)", dash: "4 4" });
      chart.vline(.99, { color: "var(--line-strong)", dash: "4 4" });
      chart.text(chart.x(.01) + 4, chart.m.top + 12, "0.01", { size: 10, color: "var(--ink-3)" });
      chart.text(chart.x(.99) - 4, chart.m.top + 12, "0.99", { size: 10, color: "var(--ink-3)", anchor: "end" });
      read.innerHTML = "<strong>" + pres.label + "，在 x=" + x + " 处：</strong>" +
        "均值 " + mean.toFixed(3) + "，标准差 " + sd.toFixed(3) +
        "；Pr(π<.01)=" + (lo / M).toFixed(3) + "，Pr(π>.99)=" + (hi / M).toFixed(3) +
        "，Pr(.10<π<.90)=" + (mid / M).toFixed(3) + "。" +
        (kind === "uninf" ? " 中间区间的质量只有约 1%——这还不是“无信息”，而是把答案预先写到了两端。" : "") +
        (kind === "tight" ? " 分布很窄，但如果真实毒性高于先验中心，数据很难把它拉回来；这是“过度信息”的风险。" : "") +
        (kind === "bears" ? " 两端质量明显减少，中间区间保留足够的不确定性；这是后文要校准的折中。" : "");
    }
    [priorSel, doseSel].forEach(function (el) { el.addEventListener("change", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 3.1 的读法与手算：选择“过度弥散”，在 $x=-2$ 处应看到两端柱高、中间几乎为空；选择“三只小熊”，中间区间明显增厚。图上的概率可以对照 `code/chapter-03.R` 第 2 节输出的表格。不同随机种子会给出小的蒙特卡洛波动，但两端的量级不会改变。

### 3.1.3 过度信息：另一个极端

另一个极端是超方差太小，先验信息性过强。若研究者在试验前坚信“新药在所有剂量上都非常安全”，可能构造一个中心在低毒性、方差很小的先验。原书给出这样的例子：

- 专家取值的先验平均毒性概率为 $(.02,.04,.06,.08,.10)$；
- 用伪抽样算法算出超均值 $\tilde\mu_\alpha=-2.90$、$\tilde\mu_\beta=-3.64$；
- 把超方差设为 $\tilde\sigma_\alpha^2=\tilde\sigma_\beta^2=.25$；
- 得到先验 $\alpha\sim N(-2.90,.25)$、$\log(\beta)\sim N(-3.64,.25)$。

安全规则是：若最低剂量的毒性概率上限为 .10，且

$$
\Pr\{\pi_T(-2,\alpha,\beta\mid\tilde\theta)>.10\mid\mathcal D_n\}>.90,
$$

则停止试验。

现在假设首批 3 名患者在该最低剂量上出现 **3/3 毒性**。如果用最简单的 $\mathrm{Beta}(.10,.90)$ 先验（把 $\pi_T(-2)$ 直接当作一个 beta 参数），后验是 $\mathrm{Beta}(3.10,.90)$，于是

$$
\Pr\{\pi_T(-2\mid\tilde\theta=(.10,.90))>.10\mid\mathcal D_3\}=.999,
$$

$$
\Pr\{\pi_T(-2\mid\tilde\theta=(.10,.90))>.20\mid\mathcal D_3\}=.994,
$$

$$
\Pr\{\pi_T(-2\mid\tilde\theta=(.10,.90))>.30\mid\mathcal D_3\}=.98.
$$

这三行说明：在“几乎无信息”的 beta 先验下，3/3 毒性已经足以让后验几乎肯定超过 .10、.20、.30。安全规则会立即停止。

但在上述强信息先验的模型下，原书报告的后验概率却是

$$
\Pr\{\pi_T(-2,\alpha,\beta\mid\tilde\theta)>.10\mid\mathcal D_3\}=.56,
$$

$$
\Pr\{\pi_T(-2,\alpha,\beta\mid\tilde\theta)>.20\mid\mathcal D_3\}=.06,
$$

$$
\Pr\{\pi_T(-2,\alpha,\beta\mid\tilde\theta)>.30\mid\mathcal D_3\}=.00.
$$

也就是说：**观察到了 3/3 毒性，模型却认为该剂量“可以接受”**。这与数据、与常识都严重冲突；由此得到的设计是不安全的。过度信息先验把研究者的错误信念锁得太死，数据无法把它纠正过来。

<div class="box warn">
<div class="box-title">原书数值的可复现性：一处必须说明的差异</div>
<p>按书中写出的先验 $\alpha\sim N(-2.90,.25)$、$\log\beta\sim N(-3.64,.25)$ 做重要性抽样（本讲 `code/chapter-03.R`），我们得到 $\Pr(\pi>.10\mid\mathcal D_3)\approx.43$、$\Pr(\pi>.20)\approx.03$、$\Pr(\pi>.30)\approx.001$，而不是 .56、.06、.00。定性结论完全一样（强先验把 3/3 毒性的后验压得很低），但具体数值无法按文中超参数精确复现；此外，$\log\beta=-3.64$ 与专家给出的“毒性从 .02 升到 .10”在方向上也不一致（$\beta=e^{-3.64}\approx.026$，曲线几乎是平的）。这很可能是原书排版/转写错误。教程保留原书数值用于说明现象，并在“原书问题记录”中标注；不要把 .56/.06/.00 当作可由该先验复算出的结果。</p>
</div>

这个例子与 3.1.2 的例子放在一起，说明先验方差的两难：

- **太大**：诱导先验在 0/1 两端堆集，设计过于频繁地提前停止，或者在本该停止时给出危险剂量；
- **太小**：先验把错误信念锁死，数据无法纠正，设计不安全；
- **“恰到好处”**：既保留足够的不确定性，又不要把质量推到极端。原书借用 Goldilocks 与三只小熊的故事，称之为“三只小熊”先验。

### 3.1.4 三只小熊先验与表 3.1

原书接着给出一个折中的例子。仍用上面的 CRM 设计，专家给出的先验平均毒性概率为

$$
(.05,.10,.20,.30,.45).
$$

应用伪抽样方法，并把超方差校准到 ESS 约为 0.7，得到

$$
\alpha\sim N(-1.51,9),\qquad \log(\beta_T)\sim N(-.44,9).
$$

这个先验的方差 9 既不致于把 $\pi$ 推到两端，也不致于把 $\pi$ 锁死；它介于“过度弥散”的 10,000 与“过度信息”的 .25 之间。表 3.1 比较了三个先验在三个真实情景下的运行特性。

**表 3.1（重画）**：目标 $\pi_T^*=.30$、最大样本量 45、队列大小 3 的 CRM 设计，在三个先验下的剂量选中比例（%）与提前停止概率（%）。先验 $\tilde\sigma^2=\tilde\sigma_\alpha^2=\tilde\sigma_\beta^2$ 分别取 10,000、.25、9。

| 情景 | 先验 $\tilde\sigma^2$ | $x=-2$ | $x=-1$ | $x=0$ | $x=1$ | $x=2$ | 停止 |
|---|---|---:|---:|---:|---:|---:|---:|
| 1：真实 $\pi_T$ | — | .25 | .30 | .35 | .40 | .45 | — |
|  | 10,000 | 29 | 16 | 6 | 4 | 14 | **32** |
|  | .25 | 5 | 2 | 2 | 4 | 87 | **0** |
|  | 9 | 25 | 37 | 20 | 6 | 2 | **11** |
| 2：真实 $\pi_T$ | — | .30 | .35 | .40 | .45 | .50 | — |
|  | 10,000 | 31 | 8 | 3 | 1 | 6 | **50** |
|  | .25 | 12 | 5 | 5 | 6 | 72 | **0** |
|  | 9 | 35 | 27 | 8 | 2 | 1 | **28** |
| 3：真实 $\pi_T$ | — | .45 | .50 | .55 | .60 | .65 | — |
|  | 10,000 | 4 | 0 | 0 | 0 | 0 | **95** |
|  | .25 | 53 | 5 | 5 | 4 | 12 | **21** |
|  | 9 | 11 | 1 | 0 | 0 | 0 | **88** |

> 注：原表按百分比四舍五入，部分行和为 99 或 101（本讲 R 脚本第 8 节逐行核对）；这不是错误。表中“停止”是未选定任何剂量、提前终止试验的比例。

怎么读这张表：

- **情景 1**：真实毒性 $(.25,.30,.35,.40,.45)$，最优剂量是 $x=-1$（毒性 .30，最接近目标）。过度弥散先验有 32% 的概率提前停止，且选中各剂量的比例分散；过度信息先验几乎总是选 $x=0$（87%），因为它的先验中心把剂量 0 视为 .20 左右、接近 .30，数据很难把它移开；三只小熊先验把 37% 选到 $x=-1$、25% 选到 $x=-2$、20% 选到 $x=0$，并保留 11% 的停止概率。
- **情景 2**：真实毒性 $(.30,.35,.40,.45,.50)$，最优剂量是 $x=-2$。过度弥散先验有 50% 提前停止；过度信息先验从不停止（0%），却把 72% 的选择放在 $x=0$（实际 .40，已超过目标），这是**不安全**的；三只小熊先验有 28% 停止，35% 选中 $x=-2$。
- **情景 3**：真实毒性 $(.45,.50,.55,.60,.65)$，**所有剂量都过毒**，正确行为是高概率停止。过度弥散先验有 95% 停止；过度信息先验只有 21% 停止，并把 53% 的选择放在 $x=-2$（实际 .45，远高于目标），这是严重的不安全；三只小熊先验有 88% 停止。

因此，表 3.1 的结论不是“三只小熊在每一个格子里都最好”，而是：**过度弥散会在有可用剂量时错误地停止，过度信息会在所有剂量都危险时错误地继续；设计必须先校准先验信息量，再谈运行特性。** 这也解释了为什么本书把 ESS 放在第 3 章：它是校准先验信息量的量化工具。

---

## 3.2 先验有效样本量

### 3.2.1 beta 先验：ESS = a + b

先看最简单的情形。对二项似然与 $\mathrm{Beta}(\tilde a,\tilde b)$ 先验，后验是

$$
[\pi\mid Y,n]\sim\mathrm{Beta}(\tilde a+Y,\tilde b+n-Y).
$$

先验的“和” $\tilde a+\tilde b$ 在后验中变成 $\tilde a+\tilde b+n$，差值正好是样本量 $n$。因此人们说 $\mathrm{Beta}(\tilde a,\tilde b)$ 的 ESS 是 $\tilde a+\tilde b$：它相当于在开始试验前已经观察了 $\tilde a+\tilde b$ 个“伪观测”，其中 $\tilde a$ 个成功、$\tilde b$ 个失败。

更形式化地，可以把 $\mathrm{Beta}(\tilde a,\tilde b)$ 看成从一个信息量极小的先验 $\mathrm{Beta}(\tilde c,\tilde d)$ 出发、观察了 $\tilde a+\tilde b$ 个观测之后得到的后验。令 $\tilde c+\tilde d=\epsilon$（$\epsilon$ 任意小），则

$$
\mathrm{ESS}=(\text{后验和}-\text{先验和})
=(\tilde a+\tilde b)-(\tilde c+\tilde d)
=\tilde a+\tilde b-\epsilon.
$$

由于 $\epsilon$ 可任意小，ESS 就是 $\tilde a+\tilde b$。

<div class="box">
<div class="box-title">直觉：ESS 是“先验相当于几个患者”</div>
<p>$\mathrm{Beta}(1,1)$ 的 ESS 是 2；$\mathrm{Beta}(10,10)$ 的 ESS 是 20。前者相当于只见过 2 个患者，后者相当于已经见过 20 个患者。若试验只有 3 个患者，$\mathrm{Beta}(10,10)$ 的先验会主导后验；若试验有 45 个患者，同样的先验影响就小得多。**ESS 把“先验有多强”换算成了与样本量同一量纲的数。**</p>
</div>

### 3.2.2 一般构造：Morita 等人的定义

对大多数模型，ESS 不能像 beta 那样直接读出。Morita 等人（2008, 2012）给出了一个一般构造性定义。设 $f(Y\mid\theta)$ 是随机向量 $Y$ 的参数化 pdf/pmf，参数向量 $\theta=(\theta_1,\ldots,\theta_d)$，先验为 $p(\theta\mid\tilde\theta)$。

构造分三步：

1. **$\epsilon$-信息先验**：找一个 $q_0(\theta\mid\tilde\theta_0)$，它与 $p$ 有相同的均值向量与相关结构，但方差适当大。直观上，$q_0$ 是“几乎不包含信息”的版本。
2. **构造后验**：记 $\mathcal Y_m=(Y_1,\ldots,Y_m)$ 为 i.i.d. 样本，$\mathcal X_m=(X_1,\ldots,X_m)$ 为可能的预测子。在 $q_0$ 下计算后验

$$
q_m(\theta\mid\tilde\theta_0,\mathcal Y_m,\mathcal X_m)
\propto q_0(\theta\mid\tilde\theta_0)f_m(\mathcal Y_m\mid\mathcal X_m,\theta).
$$

3. **求 ESS**：ESS 是使 $q_m$ 与目标先验 $p(\theta\mid\tilde\theta)$ 之间距离最小的 $m$ 的内插值。Morita 等人用 $\log p$ 与 $\log q_m$ 的二阶导数矩阵的迹或行列式定义距离；不同定义会给出不同的 ESS。

$\epsilon$-信息先验的构造用一个方差上界 $\bar V_j(\tilde\theta)$。对每个分量 $j$，要求

$$
\tilde\sigma_{p,j}^2<\bar V_j(\tilde\theta),
$$

并满足

$$
\left\{\frac{\bar V_j(\tilde\theta)-\tilde\sigma_{q_0,j}^2}
{\bar V_j(\tilde\theta)-\tilde\sigma_{p,j}^2}\right\}
\frac{\tilde\sigma_{p,j}^2}{\tilde\sigma_{q_0,j}^2}<\epsilon,
\qquad j=1,\ldots,d. \tag{3.2}
$$

若 $\bar V_j=\infty$，上式简化为 $\tilde\sigma_{p,j}^2/\tilde\sigma_{q_0,j}^2<\epsilon$：把 $q_0$ 的方差取得足够大即可。若上界有限（例如 beta 的方差上界为 $\tilde\mu(1-\tilde\mu)$），则要让 $q_0$ 的方差从下方足够接近上界。对 $\mathrm{Beta}(\tilde a,\tilde b)$，方差是

$$
\tilde\sigma_p^2=\frac{\tilde\mu(1-\tilde\mu)}{\tilde a+\tilde b+1},
$$

上界为 $\tilde\mu(1-\tilde\mu)$；$\epsilon$-信息先验可以取 $\mathrm{Beta}(\tilde a/c,\tilde b/c)$，只要 $c>0$ 足够大、使 $1/c<\epsilon$。

一个关键点是：**ESS 不是先验单独的属性**，而是先验 $p(\theta\mid\tilde\theta)$、观测分布 $f(Y\mid\theta)$，以及可能还包括用该模型后验做决策的自适应试验共同决定的属性。在自适应设计里，ESS 的计算会涉及设计的自适应规则所使用的结局分布，因此 ESS 也可能依赖设计。

### 3.2.3 可解析的简单例子

有些模型可以直接写出 ESS：

- **Dirichlet–多项**：$\mathrm{Dir}(\tilde a_1,\ldots,\tilde a_k)$ 对多项似然的参数，$\mathrm{ESS}=\tilde a_1+\cdots+\tilde a_k$；
- **gamma–指数**：对指数分布均值 $\theta$ 取 $\mathrm{Gamma}(\tilde a,\tilde b)$ 先验，$\mathrm{ESS}=\tilde a$；
- **逆 $\chi^2$–正态**：$N(0,\sigma^2)$ 中 $\sigma^2$ 取逆 $\chi^2(\tilde a,\tilde b)$ 先验，$\mathrm{ESS}=\tilde a$。

这些例子说明 ESS 的“伪观测”解释不是 beta 独有的；它是共轭结构下“先验参数与样本量同量纲”的一般现象。

### 3.2.4 近似 ESS：beta 矩匹配

当模型不是共轭时，一个简单近似是：选一个或多个概率 $\pi_1(\theta),\ldots,\pi_k(\theta)$，把每个 $\pi_j$ 的先验均值与方差同 $\mathrm{Beta}(\tilde a,\tilde b)$ 的矩匹配。$\mathrm{Beta}(\tilde a,\tilde b)$ 有

$$
\tilde\mu=\frac{\tilde a}{\tilde a+\tilde b},
\qquad
\tilde\sigma^2=\frac{\tilde\mu(1-\tilde\mu)}{\tilde a+\tilde b+1}.
$$

若 $\pi_j$ 的先验均值为 $\tilde\mu_j$、方差为 $\tilde\sigma_j^2$，解出

$$
\widehat{\mathrm{ESS}}_j
=\frac{\tilde\mu_j(1-\tilde\mu_j)}{\tilde\sigma_j^2}-1.
$$

再用算术平均 $\sum_{j=1}^k\widehat{\mathrm{ESS}}_j/k$ 近似 $p(\theta\mid\tilde\theta)$ 的 ESS。

<div class="box">
<div class="box-title">教学补充：矩匹配的边界</div>
<p>矩匹配只用了均值与方差，丢掉了分布形状；当 $\pi_j$ 的诱导分布明显双峰或两端堆集时，beta 矩匹配会给出误导性的 ESS。它适合作为快速筛查，不适合作为“先验已经校准”的证明。正式计算应当用 Morita 等人的构造，或至少报告所用的是哪一种 ESS 定义。</p>
</div>

### 交互演示：图 3.2　beta 先验、后验与 ESS

```html
<div class="viz" data-viz id="viz-03-ess">
  <div class="viz-head">
    <p class="viz-title">图 3.2　ESS 是“先验相当于几个患者”</p>
    <p class="viz-sub">拖动 a、b、n、y，看 beta 先验与后验的形状。ESS=a+b；后验是 Beta(a+y,b+n−y)。虚线是观察到的比例 y/n，点线是先验均值。数据为教学参数，不对应原书某一页的估计。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v32-a">先验 a <output id="v32-a-out">2.0</output></label><input type="range" id="v32-a" min="0.2" max="10" step="0.1" value="2"></div>
      <div class="ctl"><label for="v32-b">先验 b <output id="v32-b-out">2.0</output></label><input type="range" id="v32-b" min="0.2" max="10" step="0.1" value="2"></div>
      <div class="ctl"><label for="v32-n">样本量 n <output id="v32-n-out">10</output></label><input type="range" id="v32-n" min="5" max="60" step="1" value="10"></div>
      <div class="ctl"><label for="v32-y">成功数 y <output id="v32-y-out">6</output></label><input type="range" id="v32-y" min="0" max="10" step="1" value="6"></div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v32-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v32-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>先验 Beta(a,b)</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>后验 Beta(a+y,b+n−y)</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>y/n 与先验均值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function lgamma(x) {
    var cof = [76.18009172947146, -86.50532032941677, 24.01409824083091,
      -1.231739572450155, .1208650973866179e-2, -.5395239384953e-5];
    var y = x, tmp = x + 5.5;
    tmp -= (x + .5) * Math.log(tmp);
    var ser = 1.000000000190015;
    for (var j = 0; j < 6; j++) ser += cof[j] / ++y;
    return -tmp + Math.log(2.5066282746310005 * ser / x);
  }
  function betaPdf(x, a, b) {
    if (x <= 0 || x >= 1) return 0;
    return Math.exp((a - 1) * Math.log(x) + (b - 1) * Math.log(1 - x) -
      (lgamma(a) + lgamma(b) - lgamma(a + b)));
  }
  function init() {
    var host = document.getElementById("v32-fig");
    if (!host || !window.Phase12) return;
    var P = window.Phase12;
    var aEl = document.getElementById("v32-a"), bEl = document.getElementById("v32-b");
    var nEl = document.getElementById("v32-n"), yEl = document.getElementById("v32-y");
    var aOut = document.getElementById("v32-a-out"), bOut = document.getElementById("v32-b-out");
    var nOut = document.getElementById("v32-n-out"), yOut = document.getElementById("v32-y-out");
    var read = document.getElementById("v32-readout");
    function syncY() {
      var n = +nEl.value;
      yEl.max = n;
      if (+yEl.value > n) yEl.value = n;
      nOut.textContent = n;
      yOut.textContent = yEl.value;
    }
    function draw() {
      syncY();
      var a = +aEl.value, b = +bEl.value, n = +nEl.value, y = +yEl.value;
      aOut.textContent = a.toFixed(1); bOut.textContent = b.toFixed(1);
      var ap = a + y, bp = b + n - y;
      var G = 260, xs = [], prior = [], post = [], maxY = 0;
      for (var i = 0; i <= G; i++) {
        var x = .002 + (i / G) * .996;
        xs.push(x);
        var pv = betaPdf(x, a, b), qv = betaPdf(x, ap, bp);
        prior.push(pv); post.push(qv);
        if (pv > maxY) maxY = pv;
        if (qv > maxY) maxY = qv;
      }
      maxY = Math.min(maxY, 18);
      var chart = new P.Chart(host, {
        height: 330, margin: { top: 20, right: 22, bottom: 52, left: 62 },
        xDomain: [0, 1], yDomain: [0, maxY * 1.08],
        xTicks: 5, yTicks: 4,
        xLabel: "π（成功概率）", yLabel: "密度",
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0, 1], [0, maxY * 1.08]).axes();
      var pv = [], qv = [];
      for (var j = 0; j < xs.length; j++) {
        pv.push([xs[j], Math.min(prior[j], maxY)]);
        qv.push([xs[j], Math.min(post[j], maxY)]);
      }
      chart.line(pv, { color: "var(--series-1)", width: 2.2, dash: "7 4" });
      chart.line(qv, { color: "var(--series-2)", width: 2.4 });
      chart.vline(y / n, { color: "var(--line-strong)", dash: "4 4" });
      chart.vline(a / (a + b), { color: "var(--series-1)", dash: "2 4" });
      chart.text(chart.x(y / n) + 4, chart.m.top + 14, "y/n=" + (y / n).toFixed(2), { size: 10, color: "var(--ink-3)" });
      var priorMean = a / (a + b);
      var postMean = ap / (ap + bp);
      read.innerHTML = "<strong>先验 ESS = a+b = " + (a + b).toFixed(1) +
        "；先验均值 = " + priorMean.toFixed(3) + "。</strong>" +
        " 观察 " + y + "/" + n + " 后，后验均值 = " + postMean.toFixed(3) +
        "（后验 ESS = " + (ap + bp).toFixed(1) + "）。" +
        " 观察比例 y/n=" + (y / n).toFixed(3) + "；先验越强（a+b 越大），后验均值越靠近先验均值而不是 y/n。" +
        " 这就是“先验相当于几个患者”的实际含义。";
    }
    [aEl, bEl, nEl, yEl].forEach(function (el) {
      el.addEventListener("input", draw);
      el.addEventListener("change", draw);
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 3.2 的手算：$a=2,b=2$ 时 ESS=4、先验均值 .5；观察 $6/10$ 后，后验是 $\mathrm{Beta}(8,6)$，均值 $8/14=.571$（图中默认参数是 $a=2,b=2,n=10,y=6$，读数会给出这个值）。若把 $a,b$ 调到 10、10，ESS=20，后验均值会更靠近 .5 而不是 .6。注意：$y/n$ 的线只是观察比例，不是后验均值；后验均值是“先验与数据的加权平均”。

### 3.2.5 logistic 例子与 ESS 的不可加性

原书引用 Morita 等人（2008）第 6 节的一个 logistic 回归例子。剂量 $d_1=100,\ldots,d_6=600$，标准化剂量

$$
x_j=\log(d_j)-\frac16\sum_{r=1}^6\log(d_r),
$$

模型为 $\pi_T(x_j,\alpha_T,\beta_T)=e^{\alpha_T+x_j\beta_T}/\{1+e^{\alpha_T+x_j\beta_T}\}$。假定 $\alpha_T,\beta_T$ 有相互独立的正态先验，并由

$$
E\{\pi_T(x_2,\theta)\}=.25\quad(d=200),\qquad
E\{\pi_T(x_5,\theta)\}=.75\quad(d=500)
$$

解出先验均值，原书报告 $\tilde\mu_{\alpha_T}=-0.1313$、$\tilde\mu_{\beta_T}=2.3890$；取方差 $\tilde\sigma_{\alpha_T}^2=\tilde\sigma_{\beta_T}^2=4$，ESS 为 2.3。

本讲按书中方程用 plug-in 反解（把 $E[\pi]$ 近似为 $\pi(E[\eta])$）：

$$
\tilde\mu_{\alpha_T}=-0.1313,\qquad \tilde\mu_{\beta_T}=2.3980
$$

（$\beta$ 与书中的 2.3890 有 0.009 的差，属于四舍五入/转写量级；$\alpha$ 完全一致）。若改为精确计算 $E[\pi]$（把 $\alpha,\beta$ 的方差 4 积分进去），解是 $\tilde\mu_{\alpha_T}=-1.9154$、$\tilde\mu_{\beta_T}=2.6630$，与 plug-in 值差很多。原因是 logistic 是非线性的：$E[\pi(\theta)]\neq\pi(E[\theta])$。原书在本节写“由 $E\{\pi_T\}=.25$ 解出”，但给出的数值其实是 plug-in 解；这个近似在 3.3 节被明确承认。

ESS 的另一个重要性质是**不可加**：若 $\theta$ 可分成子向量 $(\theta_1,\theta_2)$，边际先验 $p(\theta_1\mid\tilde\theta_1)$ 与 $p(\theta_2\mid\tilde\theta_2)$ 的 ESS 之和不等于联合先验的 ESS。原书例子中，$\alpha_T$ 的边际 ESS=1.4，$\beta_T$ 的边际 ESS=6.3，而联合 ESS=2.3；$1.4+6.3=7.7\neq2.3$。这不是算术错误，而是因为联合先验的信息量不是两个边际信息量的简单相加：参数之间的相关结构、似然如何同时使用两个参数，都会改变“相当于几个观测”的换算。

本讲用 beta 矩匹配复算这个例子，得到逐剂量近似 ESS

$$
1.003,\ 1.433,\ 1.536,\ 1.462,\ 1.341,\ 1.225,
$$

平均约 **1.33**（用 plug-in 超均值）或 **1.50**（用精确 $E[\pi]$ 超均值）；原书报告 2.3。差异来自 ESS 定义：原书用的是 Morita 的完整构造（基于二阶导数矩阵的距离），本讲用的是简单的 beta 矩匹配。**两者不可混用**；引用 ESS 时必须说明口径。这个差异本身是一个教学点：ESS 不是“先验的客观属性”，而是“先验 + 似然 + 定义”的函数。

---

## 3.3 由专家取值计算先验

### 3.3.1 两个专家取值：直接反解超均值

当专家取值的个数与待定超参数的个数相等时，可以直接解方程组。原书先给一个最简单的设定：只有毒性指标 $Y_T$，标准化剂量 $x=1,2,\ldots,6$，logistic 模型

$$
\pi_T(x,\theta_T)=\frac{\exp(\alpha_T+\beta_T x)}{1+\exp(\alpha_T+\beta_T x)},
$$

其中 $\theta_T=(\alpha_T,\beta_T)$。假定 $\alpha_T\sim N(\tilde\mu_{\alpha_T},\tilde\sigma_{\alpha_T}^2)$、$\beta_T\sim N(\tilde\mu_{\beta_T},\tilde\sigma_{\beta_T}^2)$，两者独立；先验超参数有四个，但本步只反解两个超均值，超方差留到后面校准。

剂量 $x$ 处的先验平均毒性概率是

$$
\tilde\mu_{\pi_T}(x)=E\{\pi_T(x,\theta_T)\}
=\int\pi_T(x,\theta_T)p(\theta_T\mid\tilde\theta_T)\,d\theta_T.
$$

注意 $\tilde\mu_{\pi_T}(x)$ 依赖于固定的 $\tilde\theta_T$，不是数据的函数。若专家给出

$$
\mu_{\pi_T}(2)^{(e)}=.25,\qquad \mu_{\pi_T}(5)^{(e)}=.75,
$$

则把 $\pi_T$ 中的 $\alpha_T,\beta_T$ 用先验均值代入，得到两个方程

$$
.25=\tilde\mu_{\pi_T}(2)\simeq
\frac{\exp\{\tilde\mu_{\alpha_T}+2\tilde\mu_{\beta_T}\}}
{1+\exp\{\tilde\mu_{\alpha_T}+2\tilde\mu_{\beta_T}\}},
$$

$$
.75=\tilde\mu_{\pi_T}(5)\simeq
\frac{\exp\{\tilde\mu_{\alpha_T}+5\tilde\mu_{\beta_T}\}}
{1+\exp\{\tilde\mu_{\alpha_T}+5\tilde\mu_{\beta_T}\}}.
$$

取 logit 后是两个线性方程：

$$
\tilde\mu_{\alpha_T}+2\tilde\mu_{\beta_T}=\operatorname{logit}(.25)=-1.0986,
$$

$$
\tilde\mu_{\alpha_T}+5\tilde\mu_{\beta_T}=\operatorname{logit}(.75)=1.0986.
$$

相减得 $3\tilde\mu_{\beta_T}=2.1972$，所以 $\tilde\mu_{\beta_T}=.7324$；再回代得 $\tilde\mu_{\alpha_T}=-2.5634$。本讲 R 脚本给出同样的值：

$$
\tilde\mu_{\alpha_T}=-2.5634,\qquad \tilde\mu_{\beta_T}=0.7324.
$$

**原书 p.50 把 $\tilde\mu_{\alpha_T}$ 印成 $+2.56234$。** 这个符号是错的：若 $\alpha_T=+2.5634$、$\beta_T=.7324$，则在 $x=2$ 处 $\pi_T=\operatorname{logistic}(4.028)=.982$，在 $x=5$ 处约 .998，完全不是 .25 与 .75。正确的 $\alpha_T$ 必须是负的；这个方程组的解是唯一的。该符号问题记入“原书问题记录”。

同样的方法用于疗效。假定 $Y_T$ 与 $Y_E$ 独立，疗效概率也是 logistic：

$$
\pi_E(x,\theta_E)=\frac{\exp(\alpha_E+\beta_E x)}{1+\exp(\alpha_E+\beta_E x)}.
$$

若专家给出的先验平均疗效概率为 $\mu_{\pi_E}(2)^{(e)}=.10$、$\mu_{\pi_E}(5)^{(e)}=.40$，解两个方程得

$$
\tilde\mu_{\alpha_E}=-3.3917,\qquad \tilde\mu_{\beta_E}=0.5972.
$$

验证：$\operatorname{logistic}(-3.3917+2\cdot.5972)=\operatorname{logistic}(-2.1973)=.100$；$\operatorname{logistic}(-3.3917+5\cdot.5972)=\operatorname{logistic}(-.4057)=.400$。

<div class="box">
<div class="box-title">教学补充：plug-in 不是精确的 E[π]</div>
<p>上面的“解”是把 $\tilde\mu_{\alpha_T},\tilde\mu_{\beta_T}$ 代入 $\pi_T$ 后令其等于专家取值；这等价于假设 $E[\pi(\theta)]\approx\pi(E[\theta])$。对 logistic 这种非线性函数，二者一般不相等。严格的 E[π] 要对先验积分；在 3.2.5 的 ESS 例子里，精确解与 plug-in 解差很多（$-.1313$ 对 $-1.9154$）。原书在 3.3 节明确说“这忽略了非线性，但是合理的近似”；读设计文献时要区分“匹配先验均值”与“匹配先验期望概率”这两种口径。</p>
</div>

### 交互演示：图 3.3　由两个专家取值反解超均值

```html
<div class="viz" data-viz id="viz-03-elicit">
  <div class="viz-head">
    <p class="viz-title">图 3.3　两个专家取值决定一条 logistic 曲线</p>
    <p class="viz-sub">在 x=2 与 x=5 给出先验平均概率，解出 α 与 β。曲线是 plug-in 近似 π=logistic(α+βx)；点线标出两个专家取值。默认毒性 (.25,.75) 与疗效 (.10,.40) 来自原书 3.3 节；切换结局可分别查看。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v33-kind">结局</label><select id="v33-kind">
        <option value="tox" selected>毒性（默认 .25, .75）</option>
        <option value="eff">疗效（默认 .10, .40）</option>
      </select></div>
      <div class="ctl"><label for="v33-p2">x=2 的先验概率 <output id="v33-p2-out">.25</output></label><input type="range" id="v33-p2" min="0.01" max="0.85" step="0.01" value="0.25"></div>
      <div class="ctl"><label for="v33-p5">x=5 的先验概率 <output id="v33-p5-out">.75</output></label><input type="range" id="v33-p5" min="0.05" max="0.99" step="0.01" value="0.75"></div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v33-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v33-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>π(x)=logistic(α+βx)</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>专家取值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function logit(p) { return Math.log(p / (1 - p)); }
  function init() {
    var host = document.getElementById("v33-fig");
    if (!host || !window.Phase12) return;
    var P = window.Phase12;
    var kind = document.getElementById("v33-kind");
    var p2El = document.getElementById("v33-p2"), p5El = document.getElementById("v33-p5");
    var p2Out = document.getElementById("v33-p2-out"), p5Out = document.getElementById("v33-p5-out");
    var read = document.getElementById("v33-readout");
    function setDefaults() {
      if (kind.value === "tox") { p2El.value = .25; p5El.value = .75; }
      else { p2El.value = .10; p5El.value = .40; }
    }
    function draw() {
      var p2 = +p2El.value, p5 = +p5El.value;
      p2Out.textContent = p2.toFixed(2); p5Out.textContent = p5.toFixed(2);
      var beta = (logit(p5) - logit(p2)) / 3;
      var alpha = logit(p2) - 2 * beta;
      var chart = new P.Chart(host, {
        height: 330, margin: { top: 20, right: 22, bottom: 52, left: 62 },
        xDomain: [1, 6], yDomain: [0, 1],
        xTicks: 6, yTicks: 5,
        xLabel: "标准化剂量 x", yLabel: "概率 π(x)",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([1, 6], [0, 1]).axes();
      var pts = [];
      for (var x = 1; x <= 6 + 1e-9; x += .02) {
        pts.push([x, 1 / (1 + Math.exp(-(alpha + beta * x)))]);
      }
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      chart.dots([[2, p2], [5, p5]], { color: "var(--accent)", r: 5, ring: true });
      chart.vline(2, { color: "var(--line-strong)", dash: "4 4" });
      chart.vline(5, { color: "var(--line-strong)", dash: "4 4" });
      chart.text(chart.x(2) + 5, chart.m.top + 14, "专家取值", { size: 10, color: "var(--ink-3)" });
      var probs = [];
      for (var xx = 1; xx <= 6; xx++) probs.push((1 / (1 + Math.exp(-(alpha + beta * xx)))).toFixed(3));
      var warn = beta <= 0
        ? "<strong>警告：β≤0。</strong> 两个取值没有随剂量上升；对毒性/疗效通常意味着单调性假设被破坏，不能直接用这个曲线。"
        : "";
      read.innerHTML = "<strong>α = " + alpha.toFixed(4) + "，β = " + beta.toFixed(4) + "。</strong>" +
        " x=1 到 6 的 plug-in 先验概率：" + probs.join("、") + "。" +
        " 曲线在 x=2 与 x=5 处精确经过两个专家取值（这是反解的定义）。" + warn +
        (kind.value === "tox"
          ? " 毒性曲线应随 x 上升；若 β≤0，检查取值是否写反。"
          : " 疗效曲线应随 x 上升；若 β≤0，检查取值是否写反。");
    }
    kind.addEventListener("change", function () { setDefaults(); draw(); });
    [p2El, p5El].forEach(function (el) {
      el.addEventListener("input", draw);
      el.addEventListener("change", draw);
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 3.3 的手算：默认毒性 $p_2=.25,p_5=.75$；$\operatorname{logit}$ 值分别为 $-1.0986,1.0986$，差 2.1972，除以 3 得 $\beta=.7324$；$\alpha=-1.0986-2(.7324)=-2.5634$。切换成效疗效，默认 $p_2=.10,p_5=.40$；$\operatorname{logit}$ 值 $-2.1972,-.4055$，差 1.7918，$\beta=.5973$，$\alpha=-3.3917$。这两个数就是原书 3.3 节的结果（毒性 $\alpha$ 的符号按正确方向）。

### 3.3.2 维数匹配的困难与 CMP

上述“专家取值个数 = 超参数个数”的方法可以推广。给定方案 $\rho$ 下的参数化函数 $\xi_j(\rho,\theta)$ 与专家取值 $\xi_j(\rho,\theta)^{(e)}$，$j=1,\ldots,p$，建立 $p$ 个方程

$$
\xi_j(\rho,\theta)^{(e)}
=\xi_j(\rho,\theta)\big|_{\theta=\tilde\theta},
\qquad j=1,\ldots,p,
$$

再解 $p$ 维超参数向量 $\tilde\theta$。$\xi_j$ 可以是边际概率（如上面的 $\pi_T(2)$、$\pi_T(5)$），也可以是区间概率 $\Pr\{L<\pi_E(\rho,\theta)<U\}$，或事件时间的中位数/分位数 $\Pr(T\le t\mid\rho,\theta)$。这自然引出一个问题：先验方差、甚至协方差，是否也应该由专家取值来定？理论上可以，但原书明确不建议：这样做可能得到病态或信息性过强的先验，不适合作为试验设计的基础。

Bedrick 等人（1996）在广义线性模型背景下给出了另一版本。他们不是只取先验均值，而是先在**可观测结局域**上取完整先验，再通过变换得到实参数域上的先验。具体地，在 $p$ 个协变量位置 $\tilde x_1,\ldots,\tilde x_p$ 上，为 $Y$ 的条件均值 $\tilde\mu_j=E(Y\mid\tilde x_j,\beta)$ 各指定一个先验；$\beta$ 上的先验由变换定理诱导。若 $G$ 是对每个 $\tilde\mu_j$ 施加链接 $g$ 得到的向量，$\tilde X$ 的行是 $\tilde x_j$，则一一变换是

$$
G(\tilde\mu)=\tilde X\beta,
\qquad
\beta=\tilde X^{-1}G(\tilde\mu).
$$

二项情形下，若每个 $\tilde\mu_j\sim\mathrm{Beta}(a_{1,j},a_{2,j})$ 独立，则 $\tilde\mu$ 的先验是 beta 乘积；$\beta$ 的诱导先验是

$$
p(\beta)\propto
\prod_{j=1}^p F(\tilde x_j'\beta)^{a_{1,j}-1}
\left[1-F(\tilde x_j'\beta)\right]^{a_{2,j}-1}
f(\tilde x_j'\beta),
$$

其中 $F=g^{-1}$、$f=F'$。这就是**条件均值先验（conditional means prior, CMP）**：先在医生能理解的均值尺度上取先验，再变换到回归参数。

但维数匹配有一个现实困难。考虑双药联合试验：药物 1 有三个剂量、药物 2 有四个剂量，共 12 个剂量对；模型有 $p=6$ 个参数（毒性、疗效各三个）。若用“专家取值个数 = 参数个数”的方法，就只能在 12 个剂量对中恰好取 3 个给毒性、3 个给疗效——这未必合理。实践中，医生几乎肯定希望在多于 3 个剂量对上表达先验；若取了更多，方程组就超定，不能直接解。一个“简单办法”是丢掉部分专家信息使维数匹配，但这既浪费信息，又引出“该丢哪些”的新问题。下面两个算法就是为了在不丢信息的前提下处理这种超定情形。

### 3.3.3 最小二乘算法

原书给出的最小二乘算法分四步：

1. **确定方案与结局概率**：选一组向量 $x=\{x_1,\ldots,x_m\}$，每个向量是一个联合治疗方案（可含患者特征）；选 $k$ 个对医生有意义的结局概率 $\pi(\theta,x)=(\pi_1(\theta\mid x),\ldots,\pi_k(\theta\mid x))$，要求 $k\ge m$（且 $k\ge\dim\tilde\theta$）。
2. **获取专家取值**：请医生给出 $\pi^{(e)}(x)=(\pi_1^{(e)}(\theta,x),\ldots,\pi_k^{(e)}(\theta,x))$ 的先验期望值。
3. **当成回归问题**：把专家取值 $\pi^{(e)}(x)$ 当作“观测到的结局”，把超参数 $\tilde\theta$ 当作回归参数；每个 $\pi_j$ 的先验条件均值是

$$
m_j(\tilde\theta,x)=E[\pi_j(\theta,x)\mid\tilde\theta].
$$

   用非线性最小二乘最小化加权残差

$$
\sum_{j=1}^k w_j\left\{\pi_j^{(e)}-m_j(\tilde\theta,x_j)\right\}^2.
$$

4. **校准超方差**：用 ESS，必要时辅以模拟得到的设计运行特性，校准 $\tilde\sigma$。

这个算法的关键是把“专家取值多于参数”的超定问题转成了回归问题：只要 $k\ge\dim\tilde\theta$，就可以用最小二乘求解。权重 $w_j$ 可以反映不同取值的可信度或重要性。

但非线性最小二乘有一个常见的实际困难：**数值不稳定**。在参数空间中可能存在大片区域，参数大幅变动而目标函数几乎不变；此时专家取值的微小变动会导致计算出的参数巨大变化，最优算法可能不收敛。补救办法包括加惩罚项、换初始值、约束参数范围，但这些都不是万能的。下一节的伪抽样算法就是为避免这类数值问题而设计的。

### 3.3.4 伪抽样算法

原书的经验是：最小二乘对参数相对较少的小型模型够用；模型变复杂、参数与专家取值变多时，非线性最小二乘问题会迅速变得病态。伪抽样算法提供了一条不依赖数值最优化的替代路径。

它的前提是：专家要给出足够多的先验信息，以确定一个前后一致的**先验情形（prior scenario）**。例如，在剂量探索试验中，每个剂量都应对每个结局的每个级别给出先验概率，并且这些取值要满足模型约束（如剂量越高、毒性越高）。一旦有了这个先验情形，一个概念上吸引人但不切实际的做法是：从模型参数的无信息先验出发，用按先验情形模拟出的超大数据集计算后验均值。问题是，对非平凡模型，这个一步式做法需要极大的观测数才能得到可靠估计，几乎肯定超出 MCMC 的能力。

伪抽样算法把这个大计算拆成许多小问题：每个子问题都是在按同一先验情形模拟的、量大但可管理的子数据集上做一次后验计算。

**算法（原书 3.3.2 节）**：

1. 在 $\theta$ 上假定一个无信息伪先验 $p_0(\theta)$，各分量 $\theta_j\sim N(0,\sigma_0^2)$，$\sigma_0^2$ 很大。
2. 利用专家给出的先验概率 $\pi^{(e)}(x)$，模拟一个容量为 $N$ 的大伪样本，使各治疗方案之间均等平衡。
3. 由伪先验与伪样本计算伪后验，记录伪后验均值。
4. 重复第 2、3 步共 $M$ 次，令 $\theta$ 的先验均值等于这 $M$ 个伪后验均值的平均。
5. 以 ESS 为准则，校准 $(\tilde\sigma_1^2,\ldots,\tilde\sigma_p^2)$，使各参数 $\theta_j$ 的 ESS 落在 0.1 至 1.0 的范围内。

实用取值：$N=100\times[\text{方案数}]$、$M=1000$、伪先验方差 $\sigma_0^2$ 在 100 至 10,000 之间。$\sigma_0^2$ 要大到使伪后验对伪先验不敏感；实践中，超方差往往只需要一到两个不同的数值。第 5 步还可以细化：对若干超方差取值分别模拟试验，确保先验在 ESS 意义下无信息的同时，设计在各种情景下有良好的运行特性。

原书强调伪抽样相对最优化方法的两个优点：

- **自然整合异质专家信息**：医生给出的可以是一组不同时点、不同结局级别的概率（例如 Thall 等人 2013 年表 2 的 39 个累积概率），这些信息很难塞进一个最小二乘目标函数；伪抽样把它们作为一个“先验情形”整体模拟，不同类型的数据的相对重要性由公平抽样隐含处理。
- **避免数值最优化**：不需要求解一个可能病态的非线性最小二乘问题；每个子问题的后验计算可以独立进行。

<div class="box warn">
<div class="box-title">本讲 R 实现的边界</div>
<p>`code/chapter-03.R` 第 6–7 节给了一个**教学版**伪抽样：对每个伪数据集用 `glm` 的 MLE 代替“扩散伪先验下的后验均值”，重复 500 次，取平均；再用 beta 矩匹配校准超方差。它复现了原书三只小熊例子的超均值（$\alpha\approx-1.51$、$\log\beta\approx-.41$ 对原书 $-.44$），但**不是** Morita/Thall 的原算法，也不是任何作者程序的输出。讲义中所有标“教学实现”的数字都应按这个边界阅读。</p>
</div>

### 3.3.5 超均值与超方差的分工

把 3.3 节压缩成一条工作流：

1. **超均值**由专家取值确定：医生给出结局概率（边际概率、区间概率、累积概率、分位数），用直接反解、最小二乘或伪抽样把 $\tilde\mu$ 解出来。
2. **超方差**不由专家直接取，而由 ESS 与模拟运行特性校准：先设定一个目标 ESS（如 0.5–1.0），再调 $\tilde\sigma^2$ 使先验达到这个信息量；必要时对若干 $\tilde\sigma^2$ 模拟设计，检查正确选择率、提前停止率、毒性/疗效暴露。
3. **不要反过来**：先让专家直接给 $\tilde\sigma^2$，再希望由此得到“合适”的 ESS。专家对“方差”没有直观感觉；这样得到的先验很容易过度信息或过度弥散。

这条分工是本章最重要的实践结论。它把先验设定拆成两个可核查的问题：**中心在哪里**（专家取值可回答）与**有多强**（ESS/模拟可回答）。两者混在一起，就无法判断一个病态先验到底是“中心错了”还是“强度错了”。

---

## 案例：从专家取值到三只小熊先验

下面把本章的工具串成一个完整案例。数据与设定来自原书 3.1.4 节；数值是本讲 R 脚本的实跑输出（教学实现），与原书报告值并列。

**第 1 步：确定先验情形。** 5 个标准化剂量 $x=-2,-1,0,1,2$；专家给出先验平均毒性概率

$$
(.05,.10,.20,.30,.45).
$$

这组取值满足单调性：剂量越高，毒性越高。它对应一个“中心在中等毒性、允许一定不确定性”的临床信念。

**第 2 步：用伪抽样求超均值。** 对每个剂量模拟 100 例，共 500 例；重复 500 个伪数据集；每个数据集用 logistic 回归拟合，取系数平均。R 输出：

```text
== 6. 伪抽样算法：教学实现（用 glm 的 MLE 近似扩散先验下的后验均值） ==
M=500 个伪数据集，每个剂量 100 例：
alpha 的伪后验均值平均 = -1.510（原书 -1.51）
log(beta) 的伪后验均值平均 = -0.410（原书 -.44）
注意：本实现用 glm 的 MLE 代替「扩散伪先验 + 大样本后验均值」，
是教学近似，不是 Morita/Thall 原算法，也不冒充作者程序输出。
```

$\alpha=-1.510$ 与原书的 $-1.51$ 几乎完全一致；$\log\beta=-.410$ 与原书的 $-.44$ 相差 0.03，属于教学近似的误差。原书的三只小熊先验正是

$$
\alpha\sim N(-1.51,9),\qquad \log(\beta_T)\sim N(-.44,9).
$$

**第 3 步：校准超方差。** 用 beta 矩匹配计算平均近似 ESS，对不同 $\sigma^2$ 扫描（R 输出）：

```text
== 7. 用平均近似 ESS 校准超方差（三只小熊先验） ==
sigma^2= 3: 平均近似 ESS = 1.590
sigma^2= 5: 平均近似 ESS = 1.037
sigma^2= 7: 平均近似 ESS = 0.797
sigma^2= 9: 平均近似 ESS = 0.664
sigma^2=12: 平均近似 ESS = 0.541
按本讲的 beta 矩匹配，ESS=.7 大致对应 sigma^2 约 7–8；
原书报告 sigma^2=9 时 ESS=.7。两种口径不可混用。
```

本讲的矩匹配在 $\sigma^2=9$ 给出 .664，而原书用 Morita 的完整构造给出 .7。两者相差不大，但足以说明“ESS 是定义依赖的”。若目标是“ESS≈.7”，按本讲口径应把 $\sigma^2$ 调到约 7–8；按原书口径取 9。无论取哪个，关键都是**先定目标 ESS，再调 $\sigma^2$**，而不是凭感觉取一个方差。

**第 4 步：检查诱导先验。** 对 $\alpha\sim N(-1.51,9)$、$\log\beta\sim N(-.44,9)$，图 3.1 的“三只小熊”模式在 $x=-2$ 处给出均值 .173、标准差 .288，$\Pr(\pi<.01)=.485$、$\Pr(\pi>.99)=.009$、$\Pr(.10<\pi<.90)=.274$。与过度弥散的 73%/25%/1% 相比，两端质量大幅减少；与过度信息的窄分布相比，又保留了足够的不确定性。

**第 5 步：读表 3.1。** 在情景 1（最优 $x=-1$）中，三只小熊先验 37% 选 $x=-1$、11% 停止；在情景 2（最优 $x=-2$）中，35% 选 $x=-2$、28% 停止；在情景 3（全部过毒）中，88% 停止。相比之下：

- 过度弥散在情景 1、2 的停止率 32%、50% 过高；
- 过度信息在情景 2 的停止率 0%、在情景 3 只有 21%，且把大量选择放在过毒剂量，**不安全**。

**结论**：三只小熊先验不是“数学上最优”的先验，而是一个**经 ESS 与运行特性校准过的设计输入**。它的中心来自专家取值，它的强度来自 ESS 目标，它的好坏由模拟运行特性判断。三者缺一不可。

**第 6 步：记录不可复现项。** 本章有两类数值不能直接复现：

- 3.1.3 的“过度信息”例子：按书中 $\log\beta=-3.64$ 复算，3/3 毒性后的后验概率约 .43/.03/.001，不是 .56/.06/.00；且 $\log\beta=-3.64$ 与专家取值 (.02,...,.10) 方向不一致。
- 3.2.5 与 3.3 的 ESS：原书 2.3 与 .72 是 Morita 完整构造的结果；本讲 beta 矩匹配给出 1.33/1.50 与 .50。差异是定义差异，不是计算错误。

这两类差异都写进了“原书问题记录”，并在讲义相应位置标注。**不要把“复算不一致”误写成“原书结论错误”**：定性结论（过度信息不安全、过度弥散会过度停止、ESS 需要校准）仍然成立；不能复现的是具体数值。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 3.1　beta 的 ESS 与后验</div>
<p>(a) $\mathrm{Beta}(2,5)$ 的 ESS 是多少？先验均值是多少？(b) 若观察 4 次成功、10 次试验，后验是什么？后验均值是多少？(c) 用“伪观测”语言解释 (a) 与 (b) 的关系。</p>
<details><summary>展开答案</summary>
<div><p>(a) ESS $=2+5=7$，先验均值 $2/7=.286$。(b) 后验 $\mathrm{Beta}(2+4,5+6)=\mathrm{Beta}(6,11)$，均值 $6/17=.353$。(c) 先验相当于 7 个伪观测（2 成功、5 失败）；加上 10 个真实观测（4 成功、6 失败），共 17 个观测、6 个成功，所以后验均值 $6/17$。后验的“总和”从 7 变成 17，差值 10 就是样本量。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.2　“无信息”先验在概率尺度上</div>
<p>设 $\alpha,\log\beta\sim iid\ N(0,100^2)$，模型 $\pi_T(x)=\operatorname{logistic}(\alpha+\beta x)$。不用模拟，说明为什么在 $x=-2$ 处 $\pi_T$ 的诱导先验会在 0 和 1 附近各堆一大块质量；再用本讲 R 输出的数字给出两个尾概率。</p>
<details><summary>展开答案</summary>
<div><p>$\alpha$ 与 $\log\beta$ 的方差都是 $100^2$，所以 $\alpha+\beta x$ 的尺度也很大（$\beta=e^{\log\beta}$ 可能极大或极小）。logistic 函数把绝对值很大的线性预测子压到 0 或 1：线性预测子为正时 $\pi\approx1$，为负时 $\pi\approx0$。$\alpha$ 与 $\beta$ 的对称性使正负两端都获得大量质量。本讲 R 输出：$x=-2$ 处 $\Pr(\pi<.01)=.734$、$\Pr(\pi>.99)=.248$，只有约 .009 的质量在 $(.10,.90)$。这不是“无信息”，而是把概率质量推到了两个极端。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.3　毒性超均值的反解</div>
<p>设 $\pi_T(x)=\operatorname{logistic}(\alpha+\beta x)$，专家给出 $\pi_T(2)=.25$、$\pi_T(5)=.75$。解出 $\alpha,\beta$，并验证曲线在 $x=2,5$ 处的取值。若有人把 $\alpha$ 写成 $+2.5634$，曲线会变成什么样？</p>
<details><summary>展开答案</summary>
<div><p>$\operatorname{logit}(.25)=-1.0986$，$\operatorname{logit}(.75)=1.0986$。方程：$\alpha+2\beta=-1.0986$，$\alpha+5\beta=1.0986$。相减得 $3\beta=2.1972$，$\beta=.7324$；回代 $\alpha=-2.5634$。验证：$\operatorname{logistic}(-2.5634+2(.7324))=.250$；$\operatorname{logistic}(-2.5634+5(.7324))=.750$。若 $\alpha=+2.5634$，则 $x=2$ 处 $\operatorname{logistic}(4.028)=.982$，$x=5$ 处约 .998，曲线远高于专家取值；符号错了，不是“近似误差”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.4　疗效超均值的反解</div>
<p>同样模型，专家给出疗效 $.10$（$x=2$）与 $.40$（$x=5$）。解出 $\alpha_E,\beta_E$，并说明为什么它们与毒性的解不同。</p>
<details><summary>展开答案</summary>
<div><p>$\operatorname{logit}(.10)=-2.1972$，$\operatorname{logit}(.40)=-.4055$；差 $1.7918$，$\beta_E=1.7918/3=.5973$；$\alpha_E=-2.1972-2(.5973)=-3.3917$。与毒性的解（$-2.5634,.7324$）不同，因为专家给出的两个概率不同：疗效在低剂量处更低（.10 对 .25），在高剂量处也更低（.40 对 .75），所以整条曲线向下移、斜率也更小。超均值只是专家取值的函数，不是固定常数。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.5　矩匹配 ESS</div>
<p>某概率 $\pi(\theta)$ 的先验均值为 .30、先验方差为 .05。用 beta 矩匹配公式求近似 ESS。若把方差改为 .02，ESS 变成多少？说明方向。</p>
<details><summary>展开答案</summary>
<div><p>$\widehat{\mathrm{ESS}}=\mu(1-\mu)/\sigma^2-1=.30\cdot.70/.05-1=4.2-1=3.2$。若 $\sigma^2=.02$，则 $.21/.02-1=10.5-1=9.5$。方差越小，先验越强，ESS 越大；这与“ESS 是先验相当于几个观测”的直觉一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.6　ESS 为什么不可加</div>
<p>原书例子中 $\alpha_T$ 的边际 ESS=1.4、$\beta_T$ 的边际 ESS=6.3，联合 ESS=2.3。用一句话解释为什么 $1.4+6.3\neq2.3$，并说明这对“分别给每个参数定 ESS 再相加”的做法意味着什么。</p>
<details><summary>展开答案</summary>
<div><p>因为联合先验的信息量不只是两个边际信息量之和：似然同时使用 $\alpha$ 与 $\beta$，参数之间的相关结构、以及 $\pi(x)$ 对两个参数的联合依赖，都会改变“等价样本量”。边际 ESS 是在只考虑该参数、把其他参数积分掉的意义下定义的；联合 ESS 是在完整联合先验与完整似然下定义的。因此“分别给每个参数定 ESS 再相加”没有理论依据；要么用联合 ESS，要么明确报告每个边际 ESS 的口径。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.7　表 3.1 的安全判断</div>
<p>在情景 3（真实毒性 $(.45,.50,.55,.60,.65)$，所有剂量都过毒）中，哪个先验最不安全？用表中的停止率与剂量选中比例说明。若监管者只看到“情景 3 中该先验的剂量选中率”，会得出什么错误结论？</p>
<details><summary>展开答案</summary>
<div><p>过度信息（$\sigma^2=.25$）最不安全：它只有 21% 停止，却把 53% 的选择放在 $x=-2$（真实毒性 .45），12% 放在 $x=1$（.60），4% 放在 $x=2$（.65）。监管者若只看“选中率”，可能误以为“这个设计总能选出一个剂量，说明它有效”；但在所有剂量都过毒的情景里，正确行为是高概率停止（过度弥散 95%、三只小熊 88%）。**能选出剂量不等于选得安全**；运行特性必须同时看停止率与选中剂量的真实毒性。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.8　最小二乘 vs 伪抽样</div>
<p>什么情况下最小二乘算法会数值不稳定？伪抽样算法为什么能避开这个问题？各用一句话回答，并说明伪抽样的代价。</p>
<details><summary>展开答案</summary>
<div><p>当模型参数较多、专家取值较多、目标函数在参数空间的大片区域几乎不变时，非线性最小二乘可能病态：专家取值的微小变动导致参数巨大变化，算法可能不收敛。伪抽样不做数值最优化，而是把大计算拆成许多“模拟小数据集 + 后验均值”的子问题，因而避开了目标函数的平坦区域。代价是计算量大（$M$ 次后验计算）、需要足够多的专家取值来确定先验情形，且实现比最小二乘复杂。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.9　伪抽样的五步</div>
<p>用自己的话写出伪抽样算法的五步，并解释“为什么要重复 $M$ 次”与“为什么伪先验方差要很大”。</p>
<details><summary>展开答案</summary>
<div><p>五步：(1) 取无信息伪先验 $p_0(\theta)$，各分量 $N(0,\sigma_0^2)$，$\sigma_0^2$ 很大；(2) 按专家先验情形模拟容量 $N$ 的平衡伪样本；(3) 由伪先验与伪样本算伪后验，记录均值；(4) 重复 (2)(3) 共 $M$ 次，取 $M$ 个伪后验均值的平均作为先验均值；(5) 用 ESS 校准超方差。重复 $M$ 次是因为单次伪样本的 posterior mean 仍有抽样变异；平均可降低蒙特卡洛误差。伪先验方差要大，是为了让伪后验由伪样本主导，而不是被伪先验拉走；否则“伪后验均值”会偏向伪先验的中心，算出的超均值就不是专家取值的映射。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.10　为什么在概率尺度上取专家值</div>
<p>一位医生说：“我对 $\alpha$ 没有概念，但我知道最低剂量毒性大约 5%，最高剂量大约 45%。”这句话支持本章的哪条建议？如果研究者坚持让医生直接给 $\alpha$ 与 $\beta$ 的均值和方差，会有什么问题？</p>
<details><summary>展开答案</summary>
<div><p>这句话支持“在结局概率域上取专家值”的建议：医生能对 $\pi_T(x)$ 给出有意义的数字，不能对 $\alpha,\beta$ 给出有意义的数字。若坚持让医生直接给 $\alpha,\beta$ 的均值/方差，问题有三：(1) 这些数字没有临床直观意义，不同医生可能给出差异很大的值；(2) 由 $\alpha,\beta$ 的方差诱导出的 $\pi$ 先验可能在 0/1 两端堆集（过度弥散）或被锁死（过度信息）；(3) 无法检查诱导先验是否符合医生真正相信的剂量–毒性曲线。正确做法是先取 $\pi_T(x)$ 的专家值，再反解 $\alpha,\beta$；方差交给 ESS 校准。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 先验 | prior | $p(\theta\mid\tilde\theta)$；由超参数决定 |
| 超参数 | hyperparameter | 先验的参数，如 $\tilde\mu,\tilde\sigma^2$ |
| 超均值 / 超方差 | hyper-mean / hyper-variance | 先验均值与先验方差 |
| 病态先验 | pathological prior | 诱导先验在 0/1 两端堆集或锁死，导致不良决策 |
| 诱导先验 | induced prior | 由参数先验经非线性变换得到的结局概率先验 |
| 弥散先验 | diffuse prior | 方差很大、号称“无信息”的先验 |
| 信息性过强 | overly informative | 方差太小、数据难以纠正的先验 |
| 有效样本量 | effective sample size (ESS) | 先验相当于多少个观测 |
| $\epsilon$-信息先验 | $\epsilon$-information prior | 与目标先验同均值/相关、方差很大的辅助先验 |
| 伪观测 | pseudo-observation | ESS 的直观解释：先验相当于若干成功/失败 |
| 矩匹配 | moment matching | 用均值与方差匹配 beta 分布求近似 ESS |
| 不可加性 | non-additivity | 边际 ESS 之和 ≠ 联合 ESS |
| 专家取值 | elicited value | 医生给出的先验概率/分位数 |
| 先验情形 | prior scenario | 每个方案、每个结局级别的先验概率集合 |
| 最小二乘 | least squares | 把专家取值当观测、超参数当回归参数 |
| 伪抽样 | pseudo-sampling | 反复模拟伪样本并计算后验均值的先验算法 |
| 条件均值先验 | conditional means prior (CMP) | Bedrick 等人：在协变量点上对均值取先验，再变换到回归参数 |
| 变换定理 | transformation theorem | 由 $\tilde\mu$ 的先验诱导 $\beta$ 的先验 |
| logit / logistic | logit / logistic | $\log\{p/(1-p)\}$ 与 $e^\eta/(1+e^\eta)$ |
| 链接函数 | link function | 把均值与线性预测子联系起来的 $g$ |
| 标准化剂量 | standardized dose | 如中心化对数剂量，改善数值稳定性 |
| 目标毒性概率 | target toxicity probability | $\pi_T^*$，如 .30 |
| 剂量选中比例 | dose selection percentage | 模拟中最终选中某剂量的频率 |
| 提前停止概率 | early stopping probability | 模拟中未选任何剂量就停止的频率 |
| 运行特性 | operating characteristics (OC) | 正确选择率、样本量、停止率、暴露等 |
| 安全性规则 | safety rule | 非模型或后验概率触发的停止规则 |
| 过度弥散 | over-dispersion | 先验方差过大，诱导先验两端堆集 |
| 过度信息 | over-informativeness | 先验方差过小，数据无法纠正 |
| 三只小熊先验 | Three Bears prior | 介于两个极端、经 ESS 校准的先验 |
| 边际先验 | marginal prior | 把其他参数积分掉后的先验 |
| 联合先验 | joint prior | 所有参数的联合分布 |
| 敏感性分析 | sensitivity analysis | 换先验/参数看结论是否稳健 |
| 校准 | calibration | 用 ESS 或模拟调整超方差/设计参数 |
| 先验均值概率 | prior mean probability | $\tilde\mu_{\pi}(x)=E[\pi(x,\theta)]$ |
| plug-in 近似 | plug-in approximation | 用 $\pi(E[\theta])$ 近似 $E[\pi(\theta)]$ |
| 数值不稳定性 | numerical instability | 目标函数平坦导致参数估计剧烈变化 |
| 正则化 | regularization | 加惩罚项稳定最小二乘 |
| 重要性抽样 | importance sampling | 用加权样本来近似后验 |
| 蒙特卡洛误差 | Monte Carlo error | 模拟次数有限带来的估计误差 |

---

## 易错点

1. **把 $\theta$ 尺度的“大方差”当成 $\pi$ 尺度的“无信息”。** 这是本章的头号错误；判断先验信息量必须看诱导先验，必要时画图/模拟。
2. **只看超均值，不看诱导分布。** $\alpha=-2.90$ 并不意味着 $\pi_T$ 低；还要看 $\beta$ 与两者的方差。
3. **认为“方差越大越安全”。** 过度弥散会让诱导先验在 0/1 两端堆集，导致过度停止或危险剂量；表 3.1 的情景 1、2 是证据。
4. **认为“方差越小越精确”。** 过度信息会把错误信念锁死；3/3 毒性后仍说“可以接受”的例子是证据。
5. **把 ESS 当成先验单独的属性。** ESS 依赖似然、模型与设计；同一先验在不同设计里可能有不同的 ESS。
6. **把边际 ESS 相加。** 原书例子里 1.4+6.3≠2.3；联合 ESS 不是边际 ESS 的和。
7. **不说明 ESS 的口径。** Morita 完整构造与 beta 矩匹配可以差很多；引用时必须写清用的是哪一种。
8. **把 plug-in 当成精确 E[π]。** $E[\pi(\theta)]\neq\pi(E[\theta])$；3.2.5 的精确解与 plug-in 解差很多。
9. **在 logit 方程里把符号写反。** 毒性曲线随剂量上升时 $\beta>0$；若解出 $\beta<0$，先检查专家取值是否写反，再检查符号代数。
10. **让专家直接给 $\tilde\sigma^2$。** 方差没有临床直观意义；应先定 ESS/运行特性目标，再校准方差。
11. **在联合试验里硬套“取值个数=参数个数”。** 12 个剂量对、6 个参数时，只取 3 个给毒性、3 个给疗效会浪费信息；应改用最小二乘/伪抽样。
12. **把最小二乘当成永远可用的默认。** 参数多、取值多时它会病态；要有伪抽样或正则化的备选。
13. **把伪抽样当成 MCMC。** 伪抽样是“重复模拟 + 后验均值”，不是一条马尔可夫链；其计算量与收敛诊断不同。
14. **把表 3.1 的行和当成错误。** 百分比四舍五入后行和可能为 99/101；原表如此，不是数据错误。
15. **用 ESS 作为“设计正确”的证明。** ESS 只说明先验强度；设计好不好还要看运行特性（正确选择率、停止率、毒性暴露）。

---

## 原书问题记录

1. **p.50 的 $\tilde\mu_{\alpha_T}=+2.56234$ 符号错误。** 由 $\pi_T(2)=.25$、$\pi_T(5)=.75$ 解出的 $\alpha_T$ 应为 $-2.5634$；若取正号，曲线在 $x=2$ 处为 .982、在 $x=5$ 处约 .998，与专家取值矛盾。本讲按正确符号讲解，并在图 3.3 与练习 3.3 中验证。
2. **p.45 的“过度信息”例子内部不一致。** 原书先验 $\alpha\sim N(-2.90,.25)$、$\log\beta\sim N(-3.64,.25)$ 与专家取值 $(.02,.04,.06,.08,.10)$ 方向不符：$\beta=e^{-3.64}\approx.026$，曲线几乎水平，不会从 .02 升到 .10。按该先验复算 3/3 毒性的后验概率约 .43/.03/.001，不是原书的 .56/.06/.00。定性结论（强先验使设计不安全）成立；具体数值不可按文中超参数复现。可能是 $\log\beta$ 的排版/转写错误（若为 $-.64$，方向才合理）。
3. **p.49 的标准化剂量公式漏了 $1/6$。** 原书印 $x_j=\log(d_j)-\sum_{r=1}^6\log(d_j)$，按字面会得到 $-30$ 量级的“标准化剂量”；应为中心化 $\bar{\log d}=\frac16\sum_r\log(d_r)$、$x_j=\log(d_j)-\bar{\log d}$。本讲按中心化公式复算。
4. **p.49 的 ESS=2.3 与 p.51 的 ESS=.72 不能由 beta 矩匹配复现。** 本讲用书中给出的矩匹配公式得到 1.33/1.50 与 .50；原书很可能用了 Morita 等人的完整构造（二阶导数矩阵距离），但正文没有说明。两个口径不可直接比较；引用时需注明定义。
5. **p.50 的“由 $E\{\pi_T\}=.25$ 解出”与数值口径不一致。** 原书给出的 $\tilde\mu_{\alpha_T}=-.1313$、$\tilde\mu_{\beta_T}=2.3890$ 是 plug-in 解（$\pi(E[\eta])=.25$）；若严格按 $E[\pi(\theta)]=.25$ 积分，解为 $\alpha\approx-1.9154$、$\beta\approx2.6630$。原书 3.3 节明确承认 plug-in 是近似；这里只是提醒读者不要把两句话混读。
6. **p.45 的 $\log(\beta)\sim N(-3.64,.25)$ 与“$\tilde\mu_\beta=-3.64$ of $\beta$”表述混淆。** 若 $\beta$ 本身取对数，$\tilde\mu_\beta$ 应是 $\log\beta$ 的均值；若 $\beta$ 不取对数，负均值又与研究者的“低毒性”信念方向不一致。该段至少有一处记号/符号需要更正。

> 说明：以上问题不影响本章的主线结论（先验要在概率尺度上设定、ESS 要校准、过度弥散与过度信息都危险）；不能复现的是个别数值。教程保留原书数值时，均在上下文标注“原书报告”或“不可按文中超参数精确复现”。

---

## 复习清单

- [ ] 能说出为什么 $\theta$ 尺度的“大方差”可能对应 $\pi$ 尺度的“两端堆集”
- [ ] 能写出 logistic 模型 (3.1) 与安全停止规则 (3.1a)
- [ ] 能解释 $\alpha,\log\beta\sim N(0,100^2)$ 在 $x=-2$ 处的诱导先验为什么有约 73% 质量在 .01 以下、25% 在 .99 以上
- [ ] 能说出过度弥散与过度信息各自会导致什么失败模式
- [ ] 能解释“三只小熊”先验为什么是折中，并说明表 3.1 中三种先验的关键差别
- [ ] 能证明 $\mathrm{Beta}(\tilde a,\tilde b)$ 的 ESS 是 $\tilde a+\tilde b$
- [ ] 能用自己的话描述 Morita 的 ESS 三步构造
- [ ] 能写出 $\epsilon$-信息先验的方差不等式 (3.2) 的直觉
- [ ] 能说出 beta 方差公式与 $q_0=\mathrm{Beta}(\tilde a/c,\tilde b/c)$ 的构造
- [ ] 能列出 Dirichlet、gamma–指数、逆 $\chi^2$–正态三个解析 ESS
- [ ] 能用矩匹配公式计算 $\widehat{\mathrm{ESS}}_j$，并说明它的局限
- [ ] 能解释 ESS 为什么不可加，并能用 1.4+6.3≠2.3 举例
- [ ] 能由 $\pi_T(2)=.25$、$\pi_T(5)=.75$ 解出 $\alpha=-2.5634$、$\beta=.7324$
- [ ] 能由 $\pi_E(2)=.10$、$\pi_E(5)=.40$ 解出 $\alpha=-3.3917$、$\beta=.5972$
- [ ] 能说出 plug-in 与精确 $E[\pi]$ 的区别，并解释为什么原书 3.2.5 的数值是 plug-in
- [ ] 能描述 CMP 的“先在均值尺度取先验、再变换到回归参数”思路
- [ ] 能说明联合试验中“取值个数=参数个数”为什么会浪费专家信息
- [ ] 能写出最小二乘算法的四步与伪抽样算法的五步
- [ ] 能说出最小二乘何时会数值不稳定，伪抽样为什么能避开
- [ ] 能说出伪抽样的实用参数 $N=100\times$方案数、$M=1000$、$\sigma_0^2\in[100,10000]$
- [ ] 能解释超均值与超方差的分工，并能说明为什么不让专家直接给方差
- [ ] 能读表 3.1，判断哪个先验在哪个情景下不安全
- [ ] 能说出本章至少三条“不能复现”的数值及其原因
- [ ] 能用自己的话解释“先验不是越强越好，也不是越弱越好，而是要校准”
- [ ] 能把本章流程压缩成“专家取值 → 超均值 → ESS/模拟 → 超方差 → 运行特性”五步

> **下一讲**：[第 4 章　基于疗效–毒性权衡的设计](04-efficacy-toxicity-tradeoff.html) —— 本章只讲先验怎么定；下一讲把先验放进 EffTox 模型，构造疗效–毒性权衡等值线、可接受性规则与完整的 Ⅰ–Ⅱ 期设计。读第 4 章时，随时回看本章的 3.1.4 与 3.3：EffTox 的先验校准就是本章工具的直接应用。
