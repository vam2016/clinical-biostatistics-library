# 第 13 章　贝叶斯进路

> 前十二章的推断都建立在重复抽样性质上：显著性水平、功效、期望样本量。这一章换一套语言——把 $\theta$ 看成随机变量，用先验与后验说话。换语言之后，**推断**会变得异常简单：可信区间不随看了几次数据而改变。但**设计**没有变简单：停止规则仍然要选，频率派的 Ⅰ 类错误仍然会被多次查看推高。本章的主线就是这两句话的张力，以及作者给出的调和方案——校准贝叶斯。

> 本章对应原书印刷页 259–273（PDF 物理页 284–298，译本 `chapter24.html`）。

## 学习目标

读完这一讲，你应该能够：

1. 写出正态—正态共轭更新 (13.3)，解释后验均值为什么向先验均值收缩，并算出 95% 可信区间 (13.4)。
2. 说清可信区间与置信区间的区别，以及为什么贝叶斯推断满足似然原理、不受停止规则影响。
3. 从规则 (13.5) 的 $\Pr\{\theta>0\mid data\}>1-\epsilon$ 推出 $Z$ 尺度上的上下边界，并解释先验均值不为零时边界为什么不对称。
4. 在非信息先验下把 (13.5) 化为重复显著性检验，复算 $K=5$ 时 Ⅰ 类错误从 $0.025$ 升到 $0.071$。
5. 重算图 13.1：先验 $N(0.5,0.5)$、$\mathcal I_K=8$ 时，$K=1,2,5,20$ 的 Ⅰ 类错误从 $0.033$ 升到 $0.105$。
6. 构造让步先验 (13.6)，验证 $K=4,h=0.249$ 的边界 $2.77,2.40,2.26,2.19$，并说明 $h$ 为什么只在设计时的 $K$ 上校准。
7. 复算表 13.1 的两列 Ⅰ 类错误与所需 $h$，解释“固定 $h$ 不等于固定 Ⅰ 类错误”。
8. 用相对下注比 RBO 解释“抽样至既定结论”，说明为什么 Cornfield 边界在 $Z$ 尺度上随样本量发散。
9. 写出 Berry–Ho 决策问题与 Ventz–Trippa 的约束优化 (13.7)–(13.10)，说明拉格朗日乘子如何等价于在 $\theta=0$ 与 $\theta=\delta$ 放点质量。
10. 说明 Brown–Cohen–Strawderman 完备类定理如何解释“贝叶斯最优设计”与“频率派最优设计”的趋同。
11. 区分 assurance 与 power，说明目标样本量的 pre-posterior 计算。
12. 概括 ICH E9、FDA 与 EMA 对贝叶斯设计的立场：方法可接受，但频率派运行特性仍要交代。

## 先修检查

- **正态模型与信息**（第 3 讲）：$Z_k\sim N(\theta\sqrt{\mathcal I_k},1)$，$\hat\theta_k=Z_k/\sqrt{\mathcal I_k}$，$\operatorname{Var}(\hat\theta_k)=\mathcal I_k^{-1}$。若这条不熟，先回看第 3 讲的典型联合分布。
- **共轭先验**：正态先验配正态似然仍是正态。只需要记住“精度相加、均值按精度加权”。
- **典型联合分布的越界概率**（第 2、3 讲）：给定 $Z$ 尺度边界，如何用独立增量或多元正态算首次越界概率。本章所有 Ⅰ 类错误都是这个计算。
- **错误消耗与重复显著性**（第 8 讲）：非信息先验下的规则 (13.5) 就是重复显著性检验；第 8 讲的 $\alpha^*(t)$ 语言可以直接搬过来。
- **动态规划**（第 12 讲）：终值 $V_K$、继续值 $C_k$、$V_k=\min(S_k,C_k)$。13.3.5 节的贝叶斯决策问题与第 12 章的频率派动态规划是同一套递推，只是终值换成损失。

缺哪一条，先补哪一条；本章不重复推导典型联合分布。

---

## 13.1 贝叶斯范式

### 13.1.1 从先验到后验

设 $\theta$ 是感兴趣的疗效参数。贝叶斯进路把它看成随机变量，试验开始前给定先验分布 $\pi(\theta)$；观察到数据后，用贝叶斯法则更新：

$$
p(\theta\mid data)\propto L(data\mid\theta)\,\pi(\theta). \tag{13.1}
$$

比例常数使后验密度积分为 1。之后所有推断都从后验出发：可信区间、后验概率、后验均值。

在成组序贯的正态模型里，计算格外简单。第 $k$ 次分析时，似然是均值为 $\theta$、方差为 $\mathcal I_k^{-1}$ 的正态密度，在 $\hat\theta_k=Z_k/\sqrt{\mathcal I_k}$ 处取值。取共轭先验 $\theta\sim N(\mu_0,\sigma_0^2)$，后验仍是正态：

$$
\theta\mid data_k \sim N\!\left(
\frac{\hat\theta_k\mathcal I_k+\mu_0\sigma_0^{-2}}{\mathcal I_k+\sigma_0^{-2}},
\ \frac{1}{\mathcal I_k+\sigma_0^{-2}}
\right). \tag{13.3}
$$

把它拆开看，只有三件事：

- **精度相加**：后验精度 $=\mathcal I_k+\sigma_0^{-2}$。数据精度 $\mathcal I_k$ 与先验精度 $\sigma_0^{-2}$ 直接相加。
- **均值按精度加权**：后验均值是 $\hat\theta_k$ 与 $\mu_0$ 的加权平均，权重分别是 $\mathcal I_k$ 与 $\sigma_0^{-2}$。
- **方差只降不升**：后验方差小于似然方差 $\mathcal I_k^{-1}$，也小于先验方差 $\sigma_0^2$。

95% 可信区间为

$$
\left(
\frac{\hat\theta_k\mathcal I_k+\mu_0\sigma_0^{-2}}{\mathcal I_k+\sigma_0^{-2}}
\pm 1.96\frac{1}{\sqrt{\mathcal I_k+\sigma_0^{-2}}}
\right). \tag{13.4}
$$

注意它**以收缩后的后验均值为中心**，不是以 $\hat\theta_k$ 为中心。数据估计 $\hat\theta_k$ 越不精确（$\mathcal I_k$ 小），区间越向先验均值 $\mu_0$ 靠。这就是 shrinkage。

### 13.1.2 收缩、可信区间与非信息极限

把 (13.4) 与固定样本的 Wald 区间 $\hat\theta_k\pm1.96/\sqrt{\mathcal I_k}$ 对比：

| 量 | 固定样本 Wald 区间 | 贝叶斯可信区间 (13.4) |
|---|---|---|
| 中心 | $\hat\theta_k$ | 后验均值，向 $\mu_0$ 收缩 |
| 宽度 | $3.92/\sqrt{\mathcal I_k}$ | $3.92/\sqrt{\mathcal I_k+\sigma_0^{-2}}$ |
| 先验影响 | 无 | 先验精度越大，收缩越强、区间越窄 |
| 重复查看 | 需调整覆盖率 | 后验本身不因看过几次而改变 |

当 $\sigma_0\to\infty$（先验方差趋于无穷，先验越来越“平”），后验化为

$$
\theta\mid data_k \sim N(\hat\theta_k,\mathcal I_k^{-1}),
$$

(13.4) 在数值上退化为未调整的 Wald 区间。极限先验是一个非正常均匀先验（improper uniform prior）：密度在整条实轴上为常数，积分不为 1。它在形式上不合法，但作为极限工具很有用。

这里有一个容易误解的地方：**“非信息”不等于“没有信息”**。均匀先验把先验概率均匀摊到整条实轴，于是 $\theta$ 落在 0 附近一个小区的概率，与落在 $10^{10}$ 附近同样宽的小区的概率相同。这本身是一个很强的断言。作者引 Irony & Singpurwalla (1997) 的讨论提醒读者：非信息先验是一种建模选择，不是“让数据完全说话”的免费通行证。

### 13.1.3 似然原理：停止规则不进入后验

频率派推断以“如果重复做这个试验，会看到什么”为参照，因此停止规则会改变样本空间，从而改变 $P$ 值、置信区间与偏差。贝叶斯后验只通过似然 $L(data\mid\theta)$ 依赖数据；只要似然相同，后验就相同。**停止规则不进入后验。**

这就是似然原理（likelihood principle）在序贯试验中的直接后果：

- 第 $k$ 次分析时算出的可信区间，不因为前面已经看过 $k-1$ 次而需要加宽。
- 最终可信区间不因为试验“提前停止”而失去名义覆盖率——它本来就不是按重复抽样覆盖率定义的。
- 贝叶斯 $P$ 值 $\Pr\{\theta<0\mid data\}$ 也不受监查方案影响。

但这句话只对**推断**成立，不对**运行特性**成立。同一个后验规则，在 $K=1$ 与 $K=20$ 下，误判概率可以差好几倍。监管方关心的恰恰是后者。13.3 节整节都在处理这个落差。

### 交互演示：图 13.1　后验更新与收缩

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 13.1　先验、似然与后验：收缩从哪里来</p>
    <p class="viz-sub">先验固定为 $N(0.5,0.5)$；拖动 $Z$ 与信息量 $\mathcal I$，观察后验均值如何在数据估计与先验均值之间移动。数据为教学构造，计算按 (13.3)–(13.4) 精确执行。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v131-z">观测 $Z$：<output id="v131-z-out">1.0</output></label>
        <input type="range" id="v131-z" min="-2" max="4" step="0.1" value="1">
      </div>
      <div class="ctl">
        <label for="v131-i">信息量 $\mathcal I$：<output id="v131-i-out">2.0</output></label>
        <input type="range" id="v131-i" min="0.5" max="16" step="0.5" value="2">
      </div>
    </div>
    <div id="v131-chart"></div>
    <div class="viz-readout" id="v131-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>先验 $N(0.5,0.5)$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>似然（按高度缩放）</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>后验</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v131-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var zs = document.getElementById("v131-z");
    var is = document.getElementById("v131-i");
    var zo = document.getElementById("v131-z-out");
    var io = document.getElementById("v131-i-out");
    var read = document.getElementById("v131-readout");

    function draw() {
      var Z = +zs.value, I = +is.value;
      var mu0 = 0.5, s02 = 0.5;
      var th = Z / Math.sqrt(I);
      var pm = (th * I + mu0 / s02) / (I + 1 / s02);
      var ps = 1 / Math.sqrt(I + 1 / s02);
      var lo = pm - 1.96 * ps, hi = pm + 1.96 * ps;
      var pgt0 = 1 - S.pnorm((0 - pm) / ps);
      zo.textContent = Z.toFixed(1);
      io.textContent = I.toFixed(1);

      var xs = [], prior = [], lik = [], post = [];
      for (var x = -2.5; x <= 4.5001; x += 0.05) {
        xs.push(x);
        prior.push(S.dnorm((x - mu0) / Math.sqrt(s02)) / Math.sqrt(s02));
        lik.push(S.dnorm((x - th) * Math.sqrt(I)) * Math.sqrt(I));
        post.push(S.dnorm((x - pm) / ps) / ps);
      }
      var maxP = 0, maxL = 0, maxPost = 0;
      for (var i = 0; i < xs.length; i++) {
        maxP = Math.max(maxP, prior[i]);
        maxL = Math.max(maxL, lik[i]);
        maxPost = Math.max(maxPost, post[i]);
      }
      var scale = 0.62 * Math.max(maxP, maxPost) / maxL;
      var likS = lik.map(function (v) { return v * scale; });
      var yMax = Math.max(1.7, maxPost * 1.12, maxP * 1.12);

      host.innerHTML = "";
      var chart = new S.Chart(host, {
        height: 330,
        margin: { top: 18, right: 26, bottom: 50, left: 62 },
        xLabel: "θ",
        yLabel: "密度",
        xDomain: [-2.5, 4.5], yDomain: [0, yMax],
        xTicks: 7, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([-2.5, 4.5], [0, yMax]).axes();
      chart.vline(0, { color: "var(--line-strong)", dash: "3 4" });
      chart.line(xs.map(function (x, i) { return [x, prior[i]]; }),
        { color: "var(--series-3)", width: 1.8, dash: "6 4" });
      chart.line(xs.map(function (x, i) { return [x, likS[i]]; }),
        { color: "var(--series-2)", width: 1.8, dash: "3 4" });
      chart.line(xs.map(function (x, i) { return [x, post[i]]; }),
        { color: "var(--series-1)", width: 2.6 });
      chart.dots([[pm, S.dnorm(0) / ps]], { color: "var(--series-1)", r: 4.5 });
      chart.vline(lo, { color: "var(--series-1)", dash: "2 4" });
      chart.vline(hi, { color: "var(--series-1)", dash: "2 4" });
      chart.label(pm, S.dnorm(0) / ps, "后验均值", { anchor: "middle", dy: -10, color: "var(--series-1)" });

      var shrink = Math.abs(th) > 1e-9 ? (1 - pm / th) * 100 : 0;
      read.innerHTML = "<p><b>数据估计</b> $\\hat\\theta=Z/\\sqrt{\\mathcal I}=" + th.toFixed(3) +
        "$；<b>后验均值</b> " + pm.toFixed(3) + "，<b>后验标准差</b> " + ps.toFixed(3) +
        "。后验均值相对数据估计收缩 <b>" + shrink.toFixed(1) + "%</b>。</p>" +
        "<p>95% 可信区间 $(" + lo.toFixed(3) + ",\\ " + hi.toFixed(3) + ")$；" +
        "$\\Pr\\{\\theta>0\\mid data\\}=" + pgt0.toFixed(3) + "$" +
        (lo > 0 ? "，区间不含 0，可判为阳性。" : (hi < 0 ? "，区间不含 0，可判为阴性。" : "，区间含 0，尚无确定结论。")) +
        "</p>";
    }
    zs.addEventListener("input", draw);
    is.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 把 $\mathcal I$ 从小拉到大会看到两件事同时发生：似然变尖，后验越来越像似然；但只要有先验，后验均值就永远在 $\hat\theta$ 与 $0.5$ 之间。再把 $Z$ 拉到 1 附近、$\mathcal I$ 拉到很小，可信区间会横跨 0——这不是“数据没效果”，而是“数据太少，先验还在起作用”。

---

## 13.2 先验分布的选择

贝叶斯进路最关键、也最受争议的一步，是把先验信念写成分布。作者的态度很明确：**先验是主观的，不存在唯一可辩护的选择**（Herson 1994 的“唯一可辩护先验”几乎按定义不可能）。可行的做法不是寻找“正确先验”，而是让先验选择透明、可争论、可做敏感性分析。

Spiegelhalter, Freedman & Parmar (1994) 的综述把常见先验分成几类。下表按原书叙述整理，并补上每类先验在成组序贯设计中的典型后果。

| 先验类型 | 构造方式 | 典型用途 | 主要风险 |
|---|---|---|---|
| 临床先验（clinical prior） | 从熟悉领域的临床医生处引出，或用历史研究的荟萃分析构造 | 反映真实专家意见 | 被选专家可能过于乐观；发表偏倚使历史荟萃也偏乐观 |
| 怀疑先验（skeptical prior） | 以 0 为中心对称，使 $\Pr\{\theta>\theta_1\}$ 很小（如 5%） | 抑制早期阳性结果导致的过早停止 | 若真实效应较大，会拖长试验 |
| 乐观先验（enthusiastic prior） | 中心设在某个正 $\theta_1$，使 $\Pr\{\theta<0\}$ 很小 | 抑制早期阴性结果导致的过早停止 | 可能夸大证据 |
| 参照/非信息先验（reference / non-informative） | 均匀先验，或 $\sigma_0\to\infty$ 的极限 | 让数据主导，作为客观性基准 | “非信息”本身是强假设； improper |
| 让步先验（handicap / pragmatic Bayes） | 先验方差取 $(h\mathcal I_K)^{-1}$，$h$ 调到 Ⅰ 类错误 $=\alpha$ | 保留贝叶斯推断形式，同时控制频率派错误率 | 校准依赖设计时的 $K$ |
| 谨慎怀疑者（cautious skeptic） | Kass & Greenhouse (1989) 提出，介于怀疑与临床先验之间 | 兼顾稳健与功效 | 构造不唯一 |
| 开放胸襟（open-minded） | George et al. (1994) 提出 | 让数据更容易推翻先验 | 先验过弱，早期结论不稳 |

### 13.2.1 临床先验：从哪里来，为什么会偏

临床先验的正式做法是**引出**（elicitation）：向专家提出可回答的概率问题，再把回答拟合成分布。例如问“你认为新药相对对照的获益超过 0.5 的概率是多少”，反复校准，最后得到先验的中位数与分位数。

问题在于样本选择。参加试验设计的专家往往相信新疗法，给出的先验偏乐观；Gilbert, McPeek & Mosteller (1977) 早就记录了这种系统性乐观。用历史研究做荟萃分析也会受发表偏倚影响：阴性研究不发，阳性研究多发，荟萃出来的效应偏大。

因此，临床先验适合做**主分析**，但不适合做**唯一分析**。至少要配一个怀疑先验做对照。

### 13.2.2 怀疑与乐观：一对制衡

怀疑先验的构造是：以 0 为中心对称，令

$$
\Pr\{\theta>\theta_1\}=0.05,
$$

其中 $\theta_1>0$ 是“有临床意义的最小获益”。这等价于把先验标准差压到很小：如果 $\theta_1$ 相对先验标准差很大，先验就强烈认为疗效不超过 $\theta_1$。

乐观先验反过来：中心放在 $\theta_1>0$，令 $\Pr\{\theta<0\}$ 很小。

把两者同时放进先验集合，作用很直接：

- 早期数据阳性时，怀疑先验会压住“立刻宣布有效”的冲动；
- 早期数据阴性时，乐观先验会压住“立刻宣布无效”的冲动。

这不是为了“平衡好看”，而是让数据监查委员会（DMC）看到：同一个中期结果，在不同先验下意味着什么。13.3.4 节会把这种做法做成表。

### 13.2.3 参照先验与“非信息”的悖论

参照先验（reference prior）追求客观：它不表达任何先验意见，让数据说话。在正态模型里，它就是 $\sigma_0\to\infty$ 的均匀先验。

但“均匀”不是“无信息”。均匀先验给整条实轴相同的密度；这意味着先验认为 $\theta$ 落在 $[0,1]$ 与落在 $[10^{10},10^{10}+1]$ 的概率一样大。这显然是一个很强的信息。作者引 Irony & Singpurwalla (1997) 的讨论，正是提醒读者：非信息先验也有内容，只是内容不在“位置”上，而在“尺度”上。

实际后果是：只要观察到任何数据，$10^{10}$ 附近的后验密度就小到可以忽略；所以均匀先验在数值上通常“看起来无害”。但把它当成“客观”的同义词，是概念上的偷换。

### 13.2.4 让步先验：把频率派性质写进先验

这是本章最实用的构造。设

$$
\theta\sim N(0,\sigma_0^2),\qquad \sigma_0^2=(h\mathcal I_K)^{-1},
$$

其中 $\mathcal I_K$ 是**计划的最大信息量**，$h\ge0$ 称为让步（handicap）。$h$ 不是从专家意见来的，而是从运行特性来的：选 $h$ 使整个贝叶斯程序在 $\theta=0$ 时的 Ⅰ 类错误等于 $\alpha$。

$h$ 的几何意义：先验精度是 $h\mathcal I_K$，即“先验相当于做了 $h$ 倍最大信息量的虚拟试验”。$h$ 越大，先验越强、越怀疑；边界越靠外，Ⅰ 类错误越小。

关键的脆弱点：**$h$ 是对某个固定的 $K$ 校准的**。如果实际做的分析次数多于计划，Ⅰ 类错误会回升。表 13.1 会给出具体数字。

---

## 13.3 停止规则

### 13.3.1 基于后验概率的停止规则

最自然的贝叶斯停止规则是：每次分析看后验概率，若已足够确定就停。

$$
\begin{array}{ll}
k=1,\ldots,K-1: &\\
\quad \Pr\{\theta>0\mid data\}>1-\epsilon & \text{stop; claim } \theta>0\\
\quad \Pr\{\theta<0\mid data\}>1-\epsilon & \text{stop; claim } \theta\le0\\
\quad \text{otherwise} & \text{continue}\\
\text{after } K: &\\
\quad \Pr\{\theta>0\mid data\}>1-\epsilon & \text{stop; claim } \theta>0\\
\quad \text{otherwise} & \text{stop; no claim}
\end{array} \tag{13.5}
$$

$\epsilon$ 的典型值是 0.025，对应 95% 可信区间。规则 (13.5) 的含义就是：**当 95% 可信区间不含 0 时停止**。Mehta & Cain (1984)、Berry (1985)、Freedman & Spiegelhalter (1989) 都提出过类似规则。

#### 从后验概率到 $Z$ 尺度边界

把 (13.3) 代入 $\Pr\{\theta>0\mid data\}>1-\epsilon$。后验均值大于 $z_{1-\epsilon}$ 倍后验标准差：

$$
\frac{\hat\theta_k\mathcal I_k+\mu_0\sigma_0^{-2}}{\mathcal I_k+\sigma_0^{-2}}
>z_{1-\epsilon}\frac{1}{\sqrt{\mathcal I_k+\sigma_0^{-2}}}.
$$

两边乘 $\mathcal I_k+\sigma_0^{-2}$，再用 $\hat\theta_k=Z_k/\sqrt{\mathcal I_k}$，得到

$$
Z_k>z_{1-\epsilon}\sqrt{1+\frac{1}{\mathcal I_k\sigma_0^2}}
-\frac{\mu_0}{\sigma_0^2\sqrt{\mathcal I_k}}. \tag{T13.1}
$$

下边界同理：

$$
Z_k<-z_{1-\epsilon}\sqrt{1+\frac{1}{\mathcal I_k\sigma_0^2}}
-\frac{\mu_0}{\sigma_0^2\sqrt{\mathcal I_k}}. \tag{T13.2}
$$

注意两件事：

1. **边界依赖 $\mathcal I_k$**。信息越少，$\sqrt{1+1/(\mathcal I_k\sigma_0^2)}$ 越大，边界越靠外。早期分析不容易停，这是先验在“拉住”数据。
2. **上下边界不对称**，除非 $\mu_0=0$。先验均值 $0.5$ 把整个后验往上推，所以上边界更容易越过、下边界更难越过。$-\mu_0/(\sigma_0^2\sqrt{\mathcal I_k})$ 这一项对上下边界是同一个方向的平移。

#### 非信息先验：退化为重复显著性检验

令 $\sigma_0\to\infty$，则 $1/(\mathcal I_k\sigma_0^2)\to0$、$\mu_0/\sigma_0^2\to0$，(T13.1)–(T13.2) 化为

$$
Z_k>z_{1-\epsilon}\quad\text{或}\quad Z_k<-z_{1-\epsilon}.
$$

取 $\epsilon=0.025$，就是 $|Z_k|>1.96$：**每看一次都用固定 1.96，不调整**。这正是第 2 章的重复显著性检验。于是：

- $K=1$：Ⅰ 类错误 $=0.025$。
- $K=5$：至少一次 $|Z_k|>1.96$ 的概率升到 $0.071$（单侧判定阳性的概率；双侧总误判约为它的两倍）。
- $K=20$：升到约 $0.124$（表 13.1 的非信息列）。

这就是“贝叶斯推断不受停止规则影响”与“贝叶斯程序的 Ⅰ 类错误受停止规则影响”并存的典型例子。后验本身没有变；变的是“至少有一次后验越过阈值”的概率。

#### 一个带先验的例子：图 13.1

原书换一个先验：$\theta\sim N(0.5,0.5)$，$\mathcal I_K=8$，等间距分析，$\epsilon=0.025$。这个先验相当于“以非信息先验起步，已有等于 0.5 的初始估计，信息量为 $1/\sigma_0^2=2$”。

图 13.2 重算了原书图 13.1：横轴 $\theta$，纵轴 $\Pr\{\text{判定 }\theta>0\mid\theta\}$，四条曲线对应 $K=1,2,5,20$。本次 R 复算的关键数字：

| $K$ | $\Pr\{\text{判定 }\theta>0\mid\theta=0\}$ | $\Pr\{\text{判定 }\theta>0\mid\theta=1\}$ |
|---|---|---|
| 1 | 0.033 | 0.839 |
| 2 | 0.051 | 0.856 |
| 5 | 0.075 | 0.875 |
| 20 | 0.105 | 0.898 |

$K=1$ 的 0.033 可以手算验证：$\mathcal I_1=8$，由 (T13.1)

$$
c_1=1.96\sqrt{1+\frac{1}{8\times0.5}}-\frac{0.5}{0.5\sqrt8}
=1.96\sqrt{1.25}-0.3536=1.837,
$$

而 $1-\Phi(1.837)=0.033$。$K=20$ 的 0.105 与原文一致。

注意这里的 0.105 与表 13.1 非信息列的 0.124 不是同一个数：图 13.1 用先验 $N(0.5,0.5)$，早期上边界被先验均值抬高，Ⅰ 类错误反而比非信息先验小。两个例子不要混。

### 交互演示：图 13.2　重绘图 13.1：判定阳性的概率

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 13.2　规则 (13.5) 下判定 $\theta>0$ 的概率（重绘图 13.1）</p>
    <p class="viz-sub">先验 $N(0.5,0.5)$，$\mathcal I_K=8$，$\epsilon=0.025$，等间距分析。曲线由 (T13.1)–(T13.2) 的边界与典型联合分布精确递推；选中 $K$ 后加粗显示。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v132-k">分析次数 $K$</label>
        <select id="v132-k">
          <option value="1">1</option>
          <option value="2">2</option>
          <option value="5">5</option>
          <option value="20" selected>20</option>
        </select>
      </div>
    </div>
    <div id="v132-chart"></div>
    <div class="viz-readout" id="v132-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>K = 1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>K = 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>K = 5</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>K = 20</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v132-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var sel = document.getElementById("v132-k");
    var read = document.getElementById("v132-readout");
    var colors = { "1": "var(--series-1)", "2": "var(--series-2)", "5": "var(--series-3)", "20": "var(--series-4)" };
    var cache = {};

    function simpson(y, x) {
      var n = x.length;
      if (n % 2 === 0) { y = y.slice(0, n - 1); x = x.slice(0, n - 1); n -= 1; }
      var h = (x[n - 1] - x[0]) / (n - 1), s = y[0] + y[n - 1];
      for (var i = 1; i < n - 1; i++) s += (i % 2 ? 4 : 2) * y[i];
      return s * h / 3;
    }
    function crossUpper(lower, upper, t, drift, n) {
      n = n || 101;
      var K = t.length;
      var w = [];
      for (var q = 0; q < n; q++) w.push(q % 2 === 0 ? 2 : 4);
      w[0] = 1; w[n - 1] = 1;
      var lo = lower[0] * Math.sqrt(t[0]), hi = upper[0] * Math.sqrt(t[0]);
      var x = [], dens = [];
      for (var i = 0; i < n; i++) {
        var v = lo + (hi - lo) * i / (n - 1);
        x.push(v);
        dens.push(S.dnorm((v - drift * t[0]) / Math.sqrt(t[0])) / Math.sqrt(t[0]));
      }
      var ans = 1 - S.pnorm((hi - drift * t[0]) / Math.sqrt(t[0]));
      for (var k = 1; k < K; k++) {
        var dt = t[k] - t[k - 1];
        var lok = lower[k] * Math.sqrt(t[k]), hik = upper[k] * Math.sqrt(t[k]);
        var hx = x[n - 1] - x[0];
        for (var j = 0; j < n; j++) {
          ans += w[j] * (hx / (n - 1) / 3) * dens[j] *
            (1 - S.pnorm((hik - x[j] - drift * dt) / Math.sqrt(dt)));
        }
        var xn = [];
        for (var j2 = 0; j2 < n; j2++) xn.push(lok + (hik - lok) * j2 / (n - 1));
        var nd = [], cst = 1 / Math.sqrt(2 * Math.PI * dt);
        for (var j3 = 0; j3 < n; j3++) {
          var vals = [];
          for (var i2 = 0; i2 < n; i2++) {
            var d = xn[j3] - x[i2] - drift * dt;
            vals.push(dens[i2] * cst * Math.exp(-d * d / (2 * dt)));
          }
          nd.push(simpson(vals, x));
        }
        x = xn; dens = nd;
      }
      return ans;
    }

    function boundaries(K) {
      var IK = 8, mu0 = 0.5, s02 = 0.5, z = S.qnorm(0.975);
      var lower = [], upper = [], t = [];
      for (var k = 1; k <= K; k++) {
        var Ik = k * IK / K;
        upper.push(z * Math.sqrt(1 + 1 / (Ik * s02)) - mu0 / (s02 * Math.sqrt(Ik)));
        lower.push(-z * Math.sqrt(1 + 1 / (Ik * s02)) - mu0 / (s02 * Math.sqrt(Ik)));
        t.push(k / K);
      }
      return { lower: lower, upper: upper, t: t };
    }
    function curve(K) {
      if (cache[K]) return cache[K];
      var b = boundaries(K), pts = [];
      for (var th = -0.5; th <= 1.5001; th += 0.05) {
        pts.push([th, crossUpper(b.lower, b.upper, b.t, th * Math.sqrt(8), 121)]);
      }
      cache[K] = pts;
      return pts;
    }

    function draw() {
      var K = sel.value;
      var all = ["1", "2", "5", "20"];
      var data = {};
      all.forEach(function (k) { data[k] = curve(+k); });
      host.innerHTML = "";
      var chart = new S.Chart(host, {
        height: 330,
        margin: { top: 18, right: 26, bottom: 50, left: 62 },
        xLabel: "θ",
        yLabel: "P(判定 θ > 0)",
        xDomain: [-0.5, 1.5], yDomain: [0, 1],
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([-0.5, 1.5], [0, 1]).axes();
      chart.vline(0, { color: "var(--line-strong)", dash: "3 4" });
      all.forEach(function (k) {
        chart.line(data[k], {
          color: colors[k], width: k === K ? 3 : 1.3,
          opacity: k === K ? 1 : 0.32
        });
      });
      var pts = data[K];
      var p0 = pts[10][1], p1 = pts[30][1];
      chart.dots([[0, p0]], { color: colors[K], r: 5 });
      chart.dots([[1, p1]], { color: colors[K], r: 4 });
      chart.label(0, p0, "θ=0: " + p0.toFixed(3), { anchor: "start", dx: 8, dy: -8, color: colors[K] });
      read.innerHTML = "<p><b>K = " + K + "：</b>$\\Pr\\{\\text{判定 }\\theta>0\\mid\\theta=0\\}=" +
        p0.toFixed(3) + "$，$\\Pr\\{\\text{判定 }\\theta>0\\mid\\theta=1\\}=" + p1.toFixed(3) +
        "$。曲线不必经过 $(0,0.025)$：先验 $N(0.5,0.5)$ 把判定门槛整体推高了。</p>" +
        "<p>把 $K$ 从 1 调到 20，$\\theta=0$ 处的概率从 0.033 升到 0.105；$\\theta=1$ 处只从 0.839 升到 0.898。多看的代价集中在原假设附近，收益却很小。</p>";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 四条曲线在 $\theta$ 较大处几乎重合，在 $\theta=0$ 附近明显分开。这说明多次查看主要放大“无效时的假阳性”，而不是提高“有效时的真阳性”。这也是监管方盯着 Ⅰ 类错误的原因。

### 13.3.2 让步先验与表 13.1

现在把先验均值设为 0，方差取 $\sigma_0^2=(h\mathcal I_K)^{-1}$。代入 (T13.1)–(T13.2)：

$$
Z_k>\Phi^{-1}(1-\alpha)\sqrt{1+(K/k)h},\qquad k=1,\ldots,K, \tag{13.6}
$$

上下对称。$\epsilon$ 取 $\alpha=0.025$，$h$ 选得使整个程序的 Ⅰ 类错误等于 0.025。

$K=4,h=0.249$ 时：

$$
\begin{aligned}
c_1&=1.96\sqrt{1+4(0.249)}=2.769,\\
c_2&=1.96\sqrt{1+2(0.249)}=2.399,\\
c_3&=1.96\sqrt{1+(4/3)(0.249)}=2.262,\\
c_4&=1.96\sqrt{1+0.249}=2.190.
\end{aligned}
$$

与原书给出的 $2.77,2.40,2.26,2.19$ 一致。

作为对照，Wang–Tsiatis 族取 $\Delta=0.35$ 时，边界为 $c_k=C(k/K)^{\Delta-1/2}$，反解 $C$ 使单侧 Ⅰ 类错误为 0.025，得到

$$
2.690,\ 2.424,\ 2.281,\ 2.185,
$$

原书报 $2.69,2.42,2.28,2.18$。两组边界几乎重合；功效曲线与 $E_\theta(\mathcal I_T)$ 也几乎完全一致。作者把这种“频率派与贝叶斯最终产物如此相似”视为积极发现，并把它作为两种哲学调和的证据。

表 13.1 是本章最重要的定量表。它列的是**贝叶斯程序的频率派 Ⅰ 类错误**：

- (a) 非信息先验，等价于 $h=0$，边界恒为 $|Z_k|>1.96$；
- (b) 固定 $h=0.249$ 的让步先验，这个 $h$ 是为 $K=4$ 校准的；
- 最后一列：使 Ⅰ 类错误恰为 0.025 所需的 $h$。

| $K$ | (a) 非信息 | (b) $h=0.249$ | 所需 $h$ |
|---:|---:|---:|---:|
| 1 | 0.025 | 0.014 | 0.000 |
| 2 | 0.042 | 0.019 | 0.163 |
| 3 | 0.054 | 0.023 | 0.217 |
| 4 | 0.063 | 0.025 | 0.249 |
| 5 | 0.071 | 0.027 | 0.271 |
| 10 | 0.097 | 0.032 | 0.334 |
| 20 | 0.124 | 0.037 | 0.382 |
| 50 | 0.160 | 0.043 | 0.429 |
| $\infty$ | 1.000 | 1.000 | — |

本次 R 复算（`code/chapter-13.R`）给出：非信息列 $0.025,0.042,0.054,0.063,0.071,0.097,0.124,0.160$；固定 $h=0.249$ 列 $0.014,0.0195,0.023,0.025,0.027,0.032,0.037,0.043$；所需 $h$ 为 $0,0.163,0.217,0.249,0.271,0.333,0.382,0.428$。前两列在印刷精度内一致（$K=2$ 的 0.0195 正处于 0.019 与 0.020 的舍入边界）；所需 $h$ 在 $K=10,50$ 上分别差 0.001，来自数值积分网格，不影响结论。

三个读法：

1. **非信息先验的 Ⅰ 类错误随 $K$ 单调上升**，$K\to\infty$ 时趋于 1。这就是下一节的“抽样至既定结论”。
2. **固定 $h$ 只能在一个 $K$ 上校准**。$h=0.249$ 在 $K=4$ 给出 0.025；$K=5$ 升到 0.027，$K=10$ 升到 0.032。多做的分析会把校准吃掉。
3. **要维持 0.025，$h$ 必须随 $K$ 增大**：$K=20$ 需要 0.382，$K=50$ 需要 0.429。$h$ 越大，先验越强、越怀疑，边界越靠外。换句话说，分析次数越多，先验必须越“保守”才能压住假阳性。

### 交互演示：图 13.3　表 13.1 的两列 Ⅰ 类错误与所需让步

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 13.3　贝叶斯程序的 Ⅰ 类错误：非信息先验与固定让步先验</p>
    <p class="viz-sub">数据为原书表 13.1（本次 R 复算逐格核对）。蓝线为 $h=0$，橙线为固定 $h=0.249$；虚线为 0.025。选择 $K$ 查看三列数值。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v133-k">分析次数 $K$</label>
        <select id="v133-k">
          <option value="1">1</option>
          <option value="2">2</option>
          <option value="3">3</option>
          <option value="4" selected>4</option>
          <option value="5">5</option>
          <option value="10">10</option>
          <option value="20">20</option>
          <option value="50">50</option>
        </select>
      </div>
    </div>
    <div id="v133-chart"></div>
    <div class="viz-readout" id="v133-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$h=0$（非信息）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>$h=0.249$（固定）</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>0.025</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v133-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var sel = document.getElementById("v133-k");
    var read = document.getElementById("v133-readout");
    var Ks = [1, 2, 3, 4, 5, 10, 20, 50];
    var noninf = [0.0250, 0.0416, 0.0536, 0.0631, 0.0708, 0.0966, 0.1238, 0.1599];
    var handi = [0.014, 0.019, 0.023, 0.025, 0.027, 0.032, 0.037, 0.043];
    var hreq = [0.000, 0.163, 0.217, 0.249, 0.271, 0.334, 0.382, 0.429];

    function draw() {
      var K = +sel.value;
      var idx = Ks.indexOf(K);
      host.innerHTML = "";
      var chart = new S.Chart(host, {
        height: 330,
        margin: { top: 18, right: 26, bottom: 50, left: 62 },
        xLabel: "分析次数 K",
        yLabel: "Ⅰ 类错误",
        xDomain: [0, 52], yDomain: [0, 0.18],
        xTicks: 6, yTicks: 6,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0, 52], [0, 0.18]).axes();
      chart.hline(0.025, { color: "var(--line-strong)", dash: "4 4", label: "0.025" });
      chart.line(Ks.map(function (k, i) { return [k, noninf[i]]; }),
        { color: "var(--series-1)", width: 2.2 });
      chart.line(Ks.map(function (k, i) { return [k, handi[i]]; }),
        { color: "var(--series-3)", width: 2.2 });
      chart.dots(Ks.map(function (k, i) { return [k, noninf[i]]; }),
        { color: "var(--series-1)", r: 4 });
      chart.dots(Ks.map(function (k, i) { return [k, handi[i]]; }),
        { color: "var(--series-3)", r: 4 });
      chart.vline(K, { color: "var(--series-2)", dash: "3 4" });
      chart.dots([[K, noninf[idx]]], { color: "var(--series-2)", r: 6 });
      chart.dots([[K, handi[idx]]], { color: "var(--series-2)", r: 6 });
      read.innerHTML = "<p><b>K = " + K + "：</b>非信息先验的 Ⅰ 类错误 <b>" +
        noninf[idx].toFixed(3) + "</b>；固定 $h=0.249$ 时 <b>" + handi[idx].toFixed(3) +
        "</b>；要把 Ⅰ 类错误压回 0.025，所需 $h=" + hreq[idx].toFixed(3) + "$。</p>" +
        (K === 4 ? "<p>$K=4$ 正是校准点：固定 $h=0.249$ 与所需 $h$ 相同，所以这一行恰好 0.025。</p>" :
          "<p>" + (K < 4 ? "分析次数少于校准点，固定 $h$ 偏保守，Ⅰ 类错误低于 0.025。" :
            "分析次数多于校准点，固定 $h$ 不够保守，Ⅰ 类错误高于 0.025。") + "</p>");
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 绿色曲线在 $K=4$ 与虚线相交，之后一路抬头。这不是“贝叶斯方法失效”，而是“先验的参数是为某个设计校准的，设计变了，校准就不再成立”。协议里写“最多 4 次分析”却实际做了 10 次，等于悄悄改了一个设计参数。

### 交互演示：图 13.4　让步边界与 Pocock、O'Brien–Fleming、Wang–Tsiatis 的比较

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 13.4　(13.6) 的让步边界落在经典边界之间</p>
    <p class="viz-sub">固定单侧 $\alpha=0.025$。拖动 $h$ 观察让步边界整体外移；改变 $K$ 观察它与 Pocock（常数）、O'Brien–Fleming（$C/\sqrt{t}$）及 Wang–Tsiatis（$\Delta=0.35$）的相对位置。$K=4,h=0.249$ 给出原书的 2.77、2.40、2.26、2.19。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v134-k">分析次数 $K$</label>
        <select id="v134-k">
          <option value="2">2</option>
          <option value="3">3</option>
          <option value="4" selected>4</option>
          <option value="5">5</option>
          <option value="6">6</option>
          <option value="8">8</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v134-h">让步 $h$：<output id="v134-h-out">0.249</output></label>
        <input type="range" id="v134-h" min="0" max="0.5" step="0.001" value="0.249">
      </div>
    </div>
    <div id="v134-chart"></div>
    <div class="viz-readout" id="v134-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>让步 (13.6)</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Pocock</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>O'Brien–Fleming</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>Wang–Tsiatis Δ=0.35</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v134-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var sel = document.getElementById("v134-k");
    var hs = document.getElementById("v134-h");
    var ho = document.getElementById("v134-h-out");
    var read = document.getElementById("v134-readout");
    var cache = {};

    function simpson(y, x) {
      var n = x.length;
      if (n % 2 === 0) { y = y.slice(0, n - 1); x = x.slice(0, n - 1); n -= 1; }
      var h = (x[n - 1] - x[0]) / (n - 1), s = y[0] + y[n - 1];
      for (var i = 1; i < n - 1; i++) s += (i % 2 ? 4 : 2) * y[i];
      return s * h / 3;
    }
    function crossUpper(lower, upper, t, drift) {
      var n = 121, K = t.length;
      var w = [];
      for (var q = 0; q < n; q++) w.push(q % 2 === 0 ? 2 : 4);
      w[0] = 1; w[n - 1] = 1;
      var lo = lower[0] * Math.sqrt(t[0]), hi = upper[0] * Math.sqrt(t[0]);
      var x = [], dens = [];
      for (var i = 0; i < n; i++) {
        var v = lo + (hi - lo) * i / (n - 1);
        x.push(v);
        dens.push(S.dnorm(v / Math.sqrt(t[0])) / Math.sqrt(t[0]));
      }
      var ans = 1 - S.pnorm(hi / Math.sqrt(t[0]));
      for (var k = 1; k < K; k++) {
        var dt = t[k] - t[k - 1];
        var lok = lower[k] * Math.sqrt(t[k]), hik = upper[k] * Math.sqrt(t[k]);
        var hx = x[n - 1] - x[0];
        for (var j = 0; j < n; j++) {
          ans += w[j] * (hx / (n - 1) / 3) * dens[j] *
            (1 - S.pnorm((hik - x[j]) / Math.sqrt(dt)));
        }
        var xn = [];
        for (var j2 = 0; j2 < n; j2++) xn.push(lok + (hik - lok) * j2 / (n - 1));
        var nd = [], cst = 1 / Math.sqrt(2 * Math.PI * dt);
        for (var j3 = 0; j3 < n; j3++) {
          var vals = [];
          for (var i2 = 0; i2 < n; i2++) {
            var d = xn[j3] - x[i2];
            vals.push(dens[i2] * cst * Math.exp(-d * d / (2 * dt)));
          }
          nd.push(simpson(vals, x));
        }
        x = xn; dens = nd;
      }
      return ans;
    }
    function solveC(K, family) {
      var t = [], i;
      for (i = 1; i <= K; i++) t.push(i / K);
      var b = function (C) {
        return t.map(function (tt) {
          if (family === "pocock") return C;
          if (family === "obf") return C / Math.sqrt(tt);
          return C * Math.pow(tt, 0.35 - 0.5);
        });
      };
      var lo = 1.0, hi = 8.0;
      for (var it = 0; it < 40; it++) {
        var mid = (lo + hi) / 2, bb = b(mid);
        if (crossUpper(bb.map(function (v) { return -v; }), bb, t, 0) > 0.025) lo = mid; else hi = mid;
      }
      return b((lo + hi) / 2);
    }
    function families(K) {
      if (cache[K]) return cache[K];
      cache[K] = {
        pocock: solveC(K, "pocock"),
        obf: solveC(K, "obf"),
        wt: solveC(K, "wt")
      };
      return cache[K];
    }

    function draw() {
      var K = +sel.value, h = +hs.value;
      ho.textContent = h.toFixed(3);
      var t = [], hand = [], i;
      for (i = 1; i <= K; i++) {
        t.push(i / K);
        hand.push(1.959964 * Math.sqrt(1 + h * K / i));
      }
      var f = families(K);
      var yMax = Math.max.apply(null, hand.concat(f.obf, f.pocock, f.wt)) + 0.3;
      host.innerHTML = "";
      var chart = new S.Chart(host, {
        height: 330,
        margin: { top: 18, right: 26, bottom: 50, left: 62 },
        xLabel: "分析 k",
        yLabel: "临界值 c_k（Z 尺度）",
        xDomain: [1, K], yDomain: [1.6, yMax],
        xTicks: Math.min(K, 6), yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([1, K], [1.6, yMax]).axes();
      chart.line(t.map(function (tt, j) { return [j + 1, hand[j]]; }),
        { color: "var(--series-1)", width: 2.6 });
      chart.dots(t.map(function (tt, j) { return [j + 1, hand[j]]; }),
        { color: "var(--series-1)", r: 4 });
      chart.line(t.map(function (tt, j) { return [j + 1, f.pocock[j]]; }),
        { color: "var(--series-2)", width: 1.8, dash: "6 4" });
      chart.line(t.map(function (tt, j) { return [j + 1, f.obf[j]]; }),
        { color: "var(--series-3)", width: 1.8, dash: "3 4" });
      chart.line(t.map(function (tt, j) { return [j + 1, f.wt[j]]; }),
        { color: "var(--series-4)", width: 1.8, dash: "1 3" });
      var fmt = function (a) { return a.map(function (v) { return v.toFixed(2); }).join(", "); };
      read.innerHTML = "<p><b>K = " + K + "，h = " + h.toFixed(3) + "：</b>让步边界 " +
        fmt(hand) + "。</p><p>Pocock " + fmt(f.pocock) + "；O'Brien–Fleming " +
        fmt(f.obf) + "；Wang–Tsiatis " + fmt(f.wt) + "。</p>" +
        (K === 4 && Math.abs(h - 0.249) < 0.002 ?
          "<p>这正是原书例子：$2.77,2.40,2.26,2.19$，与 $\\Delta=0.35$ 的 $2.69,2.42,2.28,2.18$ 几乎重合。</p>" : "");
    }
    sel.addEventListener("change", draw);
    hs.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 让步边界不是某一族曲线的“近似”，而是被 $h$ 连续调出来的一族。$h$ 小，靠近 Pocock；$h$ 大，靠近 O'Brien–Fleming 甚至更外。作者强调它“与 Wang–Tsiatis 族吻合得极紧”，这不是巧合：两者都在用一条形状参数控制“早期保守、后期放宽”的程度。

### 13.3.3 抽样至既定结论

表 13.1 的非信息列在 $K\to\infty$ 时趋于 1。Cornfield (1966a,b) 给这个现象起名 **sampling to a foregone conclusion**：只要无限看下去，总有一次会越过固定阈值，于是“拒绝 $H_0$”几乎必然发生。

Cornfield 的反省很关键：

> 倘若对拒绝 $H_0$ 的高概率心存顾虑，那必定是因为仍然认定它有某种为真的概率。

也就是说，纯频率派的多重查看问题，在贝叶斯眼里来自一个缺失的成分：**先验在 $\theta=0$ 处没有点质量**。如果 $H_0$ 本来就可能为真，就应该给 $\theta=0$ 一个正概率。

#### 混合先验与 RBO

Cornfield 的构造：给 $\theta=0$ 离散质量 $p$，其余 $1-p$ 按 $N(0,\sigma_0^2)$ 分布。观察到 $Z_k$ 后，$H_0$ 的后验比为

$$
\lambda=\frac{\Pr\{\theta=0\mid data\}}{\Pr\{\theta\ne0\mid data\}}
=\frac{p}{1-p}\,\text{RBO},
$$

其中 RBO（relative betting odds）是后验比与先验比之比：

$$
\text{RBO}=\sqrt{1+\mathcal I_k\sigma_0^2}
\exp\left\{-\frac{Z_k^2}{2\{1+(\mathcal I_k\sigma_0^2)^{-1}\}}\right\}.
$$

RBO 也就是 Bayes 因子（Dickey 1973）。它的作用是**把“看过多少次”从推断里拿掉**：RBO 只依赖当前 $Z_k$ 与 $\mathcal I_k$，不依赖停止规则。

在固定规则 $|Z_k|>1.96$ 下，若在 $\mathcal I_k$ 很大时以 $Z_k\approx1.96$ 停止，则

$$
\lambda\approx\frac{p}{1-p}\,\sigma_0\sqrt{\mathcal I_k}\,e^{-1.96^2/2}.
$$

$\sqrt{\mathcal I_k}$ 随信息量增长，所以 $\lambda$ 最终会大于 1，**偏向 $H_0$**。这意味着：信息量越大，一个“刚好 1.96”的结果越不构成反对 $H_0$ 的证据——因为先验预期，信息量这么大时 $Z$ 应该更大。

Cornfield 由此提出基于 RBO（或 $\lambda$）的平行停止边界。在 $Z$ 尺度上，这些边界随样本量**发散**：既不同于 Pocock 的常数边界，也不同于 O'Brien–Fleming 的 $C/\sqrt{t}$（随样本量变窄）。

#### 为什么没有流行

RBO 设计在理论上优雅，实践中却很少用。原因有三：

1. 把离散质量放在单点 $\theta=0$ 不现实。真实原假设很少是“精确等于 0”，更常见的是“接近 0 的一个小邻域”。Spiegelhalter & Freedman (1988, p. 461) 对此有评论。
2. Lachin (1981) 把离散质量换成零附近小区间上的连续先验，构造复合原假设，部分回应了批评，但设计更复杂。
3. 监管沟通成本高。DMC 更熟悉“后验概率超过 0.975 就停”这种规则 (13.5)，而不是“RBO 超过某个平行边界”。

作者的判断很直接：Cornfield 设计没有被实践采纳，贝叶斯监查建议更多沿 (13.5) 的路线走。

### 交互演示：图 13.5　RBO 与“既定结论”

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 13.5　固定 $Z=1.96$ 时，RBO 随信息量增大而偏向 $H_0$</p>
    <p class="viz-sub">$\sigma_0^2=0.5$，纵轴为 $\log_{10}\text{RBO}$。虚线为 $Z=1.96$；选择信息量 $\mathcal I$，观察同一“显著”结果在不同信息量下的证据强度。计算按 Cornfield 的 RBO 公式。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v135-i">信息量 $\mathcal I$</label>
        <select id="v135-i">
          <option value="2">2</option>
          <option value="8">8</option>
          <option value="32">32</option>
          <option value="128" selected>128</option>
          <option value="512">512</option>
        </select>
      </div>
    </div>
    <div id="v135-chart"></div>
    <div class="viz-readout" id="v135-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$\log_{10}$ RBO</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>$Z=1.96$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v135-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var sel = document.getElementById("v135-i");
    var read = document.getElementById("v135-readout");

    function rbo(Z, I) {
      var s02 = 0.5;
      return Math.sqrt(1 + I * s02) * Math.exp(-Z * Z / (2 * (1 + 1 / (I * s02))));
    }
    function draw() {
      var I = +sel.value;
      host.innerHTML = "";
      var chart = new S.Chart(host, {
        height: 330,
        margin: { top: 18, right: 26, bottom: 50, left: 62 },
        xLabel: "Z",
        yLabel: "log10 RBO",
        xDomain: [-1, 4], yDomain: [-3, 1.5],
        xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([-1, 4], [-3, 1.5]).axes();
      chart.hline(0, { color: "var(--line-strong)", dash: "4 4", label: "RBO = 1" });
      chart.vline(1.96, { color: "var(--series-2)", dash: "3 4", label: "1.96" });
      var pts = [];
      for (var z = -1; z <= 4.0001; z += 0.02) pts.push([z, Math.log10(rbo(z, I))]);
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      var at = rbo(1.96, I);
      chart.dots([[1.96, Math.log10(at)]], { color: "var(--series-2)", r: 5 });
      read.innerHTML = "<p><b>$\\mathcal I=" + I + "$：</b>在 $Z=1.96$ 处，$\\text{RBO}=" +
        at.toFixed(3) + "$，$\\log_{10}\\text{RBO}=" + Math.log10(at).toFixed(3) +
        "$。</p><p>" + (at > 1 ?
          "RBO 大于 1，同样的 1.96 在这个信息量下反而偏向 $H_0$：先验预期信息量这么大时 $Z$ 应该更大。" :
          "RBO 小于 1，数据仍偏向 $H_1$。把信息量继续拉大，曲线会整体上移，最终越过 1。") +
        "</p>";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 固定 $Z=1.96$ 时，$\mathcal I=8$ 的 RBO 约 0.48（偏向 $H_1$），$\mathcal I=128$ 约 1.22（偏向 $H_0$），$\mathcal I=512$ 约 2.37。信息量越大，同样大小的 $Z$ 越不稀奇。RBO 把“稀有性”按先验预测的尺度重新标定，所以不受“看多少次”的直接影响。

### 13.3.4 基于先验族的决策

单一先验总会被人质疑“为什么是这个”。更稳健的做法是同时报告一族先验下的结论。

**Carlin et al. (1993)** 报告了一项弓形虫脑炎预防试验（AIDS 患者）。主要终点的先验从三位 AIDS 临床医师与两位非医师研究者处引出，论文展示后验分布如何从各自先验出发、随试验推进演化。这是“先验不是装饰，而是分析的一部分”的范例。

**Carlin & Sargent (1996)** 提出“后向”贝叶斯：给定已观测数据，反推**哪些先验会导致某个决策**（例如“停止并宣布有效”）。这比“给定先验算后验”更有用：它直接告诉 DMC，“如果你现在想停，你实际上隐含地相信了什么”。当数据与假设先验明显冲突时，这种反推尤其有价值。

**Greenhouse & Wasserman (1995)** 的稳健贝叶斯用先验类

$$
\Gamma_\gamma=\{(1-\gamma)\pi(\theta)+\gamma Q;\ Q\in\mathcal Q\},
$$

其中 $\pi$ 是临床先验，$\mathcal Q$ 是所有可能先验的集合，$0\le\gamma\le1$。对给定目标 $\theta_T$，把 $\Pr\{\theta>\theta_T\mid data\}$ 在 $\Gamma_\gamma$ 上的上下界随 $\gamma$ 画出来。上下界窄，说明结论对先验选择稳健；上下界宽，说明先验选择会改变结论。

**Fayers, Ashby & Parmar (1997)** 建议做一张二维表：行是先验（非信息、怀疑、乐观），列是目标值 $\theta_T$，格子里是后验概率 $\Pr\{\theta>\theta_T\mid data\}$。这张表可以直接拿进 DMC 会议，也可以放进论文。它的好处是把“先验分歧”摆在桌面上，而不是藏在一个神秘的主分析里。

### 13.3.5 贝叶斯决策论停止规则

推断回答“数据支持什么”，决策回答“现在该做什么”。临床试验的存在目的更接近后者。Lindley (1994) 在评论 Spiegelhalter, Freedman & Parmar 时把这一点说得很重：

> 临床试验的存在目的不在于推断，而在于作出决策，忽略其存在的理由是十分严重的。

#### 从“地平线问题”到 Berry–Ho

Anscombe (1963) 的“地平线问题”（horizon problem）是决策论进路的起点：做一项序贯试验，试验结束后把选中的治疗给所有后续患者，目标是让大量未来患者的总结局最优。Chernoff & Petkau (1981) 解了连续时间版本，算出贝叶斯最优程序。

Berry & Ho (1988) 把它搬到成组序贯、两治疗比较、只允许因无效提前停止的场景。决策只有两个：

- $d_1$：不追求药物批准；
- $d_2$：追求药物批准。

损失函数（原书第 291 页）：

$$
L(\theta,d_1)=0\quad\text{for all }\theta,
\qquad
L(\theta,d_2)=
\begin{cases}
-K\theta, & \theta>0,\\
L, & \theta\le0.
\end{cases}
$$

若新药有效（$\theta>0$），批准 $d_2$ 的损失为 $-K\theta$，即收益 $K\theta$；不批准 $d_1$ 的损失为 0。若无效（$\theta\le0$），批准损失常数 $L$，不批准损失 0。试验中每名患者再计成本 1。用后向归纳（动态规划）最小化“抽样成本 + 期望损失”，对先验取平均。

这套损失函数的形状决定了边界的形状：

- $L$ 越大（批准无效药越不可接受），上边界越靠外，批准更难；相对地，无效边界更容易被触发。
- $K$ 越大（有效药的收益越大），上边界越靠内，批准更容易；无效边界越靠外，更难停。
- 每名患者成本越高，越倾向于早停，两侧边界都更靠内。

#### 计算现实

Carlin, Kadane & Gelfand (1998) 指出，通用贝叶斯序贯决策的动态规划会遭遇“积分与最小化交替进行”的状态爆炸。他们的判断是：在一般模型里，动态规划不可行，转而用前向模拟做迭代搜索。

但在一些重要特例里，动态规划仍然可行，且计算量随分析次数**线性**增长——第 12 章引的 Lorden (1976)、Eales & Jennison (1992, 1995)、Chang (1996) 都属于这一类。真正的困难在状态维数：若每阶段的充分统计量是高维的，离散状态下状态集过大，连续状态下数值积分不可行。Brockwell & Kadane (2003) 用网格加前向模拟求近似最优；Müller et al. (2007) 把类似方法推广到更广的问题类。

Lewis, Lipsky & Berry (2007) 用动态规划算了二分类应答、两组试验的贝叶斯最优成组序贯设计，并与 Pocock、O'Brien–Fleming 比较。为了让贝叶斯设计与频率派设计可比，他们把损失函数中的常数选得使错误率达到特定值。作者自己的定位是：

> 所得的试验设计可以视为频率派方法（其隐含但并不明示底层的损失函数）与贝叶斯决策论进路之间的折中。

Pertile, Forster & La Torre (2014) 把决策论用于卫生技术评估：结局是净增量货币收益（NIMB），最优设计在每阶段选择行动，使折现 NIMB 减去研究与投资成本后最大。Chick, Forster & Pertile (2017) 处理“开始治疗到观察到应答有延迟”的情形（第 14 章会讨论对应的成组序贯检验）。Forster et al. (2021) 回顾性应用于 ProFHER 试验（肱骨骨折手术 vs 吊带固定）。作者特别指出：这项工作假定先验准确反映初始信念、效用真实反映收益与成本；示例报告了一些频率派性质，但**没有报告 Ⅰ 类错误**，也没有迹象表明先验与效用是为了凑出特定结果而选的。

### 13.3.6 校准贝叶斯与频率派有效设计的关系

#### 争论

Berry (1987, p. 119)：

> 用贝叶斯方法看数据无须付出任何代价。

Pocock & Hughes (1989)：

> 控制 Ⅰ 类错误，是遏制医学文献中假阳性泛滥的关键手段。

Ryan, Brock, Gates & Slade (2020) 点出混乱的根源：

> 贝叶斯设计是否需要控制 Ⅰ 类错误，多少有些混淆，因为这是一个频率学派的概念。

他们引 Cox & Hinkley (1974, p. 45–46)：

> 若某个参数值可能使一程序在假想的重复中大多数时候得出误导性的结论，我们就不应遵循该程序。

并指出，目前监管方要求在后期试验中证明 Ⅰ 类错误得到控制。

#### 校准贝叶斯

Little (2006) 的“校准贝叶斯”（calibrated Bayes）主张：推断用贝叶斯，运行特性用频率派标准检查。具体做法可以不同：

- **改先验**：Spiegelhalter, Freedman & Parmar (1994) 的让步先验，选 $h$ 使 Ⅰ 类错误可接受。
- **改损失**：Lewis, Lipsky & Berry (2007) 选损失常数使错误率达到目标。
- **改置信水平**：Shi & Yin (2019) 让 (13.5) 中的 $1-\epsilon$ 随阶段 $k$ 变化，使程序匹配第 8 章的某个错误消耗检验。
- **加约束**：Ventz & Trippa (2015) 在贝叶斯决策问题上直接加 Ⅰ、Ⅱ 类错误约束。

#### Ventz–Trippa 的约束优化

设试验有 $K$ 次分析，信息量 $\mathcal I_1,\ldots,\mathcal I_K$，最终决策 $D\in\{d_1,d_2\}$。收益函数由两部分组成：

$$
G(\theta,d_1)=0,\qquad
G(\theta,d_2)=
\begin{cases}
K(\theta), & \theta>0,\\
-L(\theta), & \theta\le0,
\end{cases}
$$

再加上 $B(\theta,D,T)$：在分析 $T$ 达成决策 $D$ 的额外收益（例如早期阳性带来的商业优势），减去截至该点的治疗成本。先验为 $\pi(\theta)$，目标是最大化期望收益

$$
\begin{aligned}
&-\int_{-\infty}^{0}L(\theta)\Pr(D=d_2\mid\theta)\pi(\theta)\,d\theta
+\int_{0}^{\infty}K(\theta)\Pr(D=d_2\mid\theta)\pi(\theta)\,d\theta\\
&\qquad+\int_{-\infty}^{\infty}E\{B(\theta,D,T)\mid\theta\}\pi(\theta)\,d\theta.
\end{aligned} \tag{13.7}
$$

约束是

$$
\Pr\{D=d_2\mid\theta=0\}=\alpha,\qquad
\Pr\{D=d_1\mid\theta=\delta\}=\beta. \tag{13.8}
$$

关键一步：作者在 2.6 节说过，一旦 Ⅰ、Ⅱ 类错误给定，检验的功效在参数空间上就基本确定。因此 (13.8) 几乎等价于两个积分约束

$$
\int_{-\infty}^{0}L(\theta)\Pr(D=d_2\mid\theta)\pi(\theta)\,d\theta=p_1,
\qquad
\int_{0}^{\infty}K(\theta)\Pr(D=d_2\mid\theta)\pi(\theta)\,d\theta=p_2, \tag{13.9}
$$

其中 $p_1,p_2$ 可以用固定样本检验的相应积分算出。

在 (13.9) 下最大化 (13.7)，等价于最大化不含 $L,K$ 的部分

$$
\int_{-\infty}^{\infty}E\{B(\theta,D,T)\mid\theta\}\pi(\theta)\,d\theta, \tag{13.10}
$$

再用拉格朗日乘子把约束乘进去。最终目标是

$$
-\lambda_1\int_{-\infty}^{0}L(\theta)\Pr(D=d_2\mid\theta)\pi(\theta)\,d\theta
+\lambda_2\int_{0}^{\infty}K(\theta)\Pr(D=d_2\mid\theta)\pi(\theta)\,d\theta
+\int_{-\infty}^{\infty}E\{B\}\pi\,d\theta,
$$

其中 $\lambda_1,\lambda_2>0$ 选得使 (13.9) 成立。对比 (13.7) 可见：**约束的作用就是把 $L(\theta)$ 与 $K(\theta)$ 分别乘以 $\lambda_1$ 与 $\lambda_2$**。因此 Ventz–Trippa 的解有一个干净的解释：它是一个**校准的贝叶斯最优设计**。

因为 (13.8) 与 (13.9) 几乎等价，这类设计实际上是在“Ⅰ 类错误 $\le\alpha$、在 $\theta=\delta$ 处功效 $=1-\beta$”的约束下最大化 (13.10)。第 12 章已经在频率派框架下用数值积分加动态规划算过这种设计。于是有两条推论：

1. 第 12 章的计算方法可以直接用来求校准贝叶斯最优设计。
2. 第 12 章里那些“看起来人为”的先验——在 $\theta=0$ 与 $\theta=\delta$ 放点质量——**不是作者的个人信念，而是拉格朗日乘子的产物**。把约束 (13.8) 换成 (13.9)，会得到本质相同的设计。这是一个很漂亮的解释：点质量先验的“不自然”来自约束，而不是来自贝叶斯方法本身。

#### 完备类定理：趋同不是巧合

Brown, Cohen & Strawderman (1980) 的完备类定理说明：给定分析次数与各次分析的信息量，**贝叶斯程序的集合恰好等于可采纳（admissible）频率派程序的集合**。可采纳指不存在另一个程序在 $\Pr\{\text{宣布 }\theta>0\mid\theta\}$ 或收益函数期望上一致更优。

这个集合很大，光靠“可采纳”选不出唯一设计。频率派再加两个输入：Ⅰ 类错误与某个 $\theta$ 处的功效。贝叶斯决策论则用效用函数惩罚假阳性与假阴性。两者形式不同，但**校准之后应当重合**：如果把含 (13.10) 的贝叶斯程序校准到给定 Ⅰ 类错误与功效，得到的设计就应当与优化同一目标的频率派程序一致。

作者把这一点视为“两种哲学之间的调和”。但要读清楚：调和发生在**设计层**，不是在**推断层**。校准后的贝叶斯程序，其推断仍然是后验的；频率派性质是被“调”出来的，不是后验自带的。

---

## 13.4 贝叶斯设计的其他方面

### 13.4.1 目标样本量

Spiegelhalter & Freedman (1986) 反对“教科书式”样本量公式，提出基于预测分布的先验—后验（pre-posterior）分析。

设 $\theta$ 是新治疗带来的改善。试验结束时用可信区间 $(\theta_L,\theta_U)$ 决策：

- $\theta_L>0$：判定新治疗优效；
- $\theta_U<0$：判定新治疗劣效；
- $\theta_L\le0\le\theta_U$：没有确定结论。

给定样本量，在“新治疗确实更优”（$\theta>0$）的条件下，得出推荐结论的条件概率是

$$
\frac{\int_{0}^{\infty}\Pr\{\theta_L>0\mid\theta\}\pi(\theta)\,d\theta}
{\int_{0}^{\infty}\pi(\theta)\,d\theta}. \tag{T13.3}
$$

这就是 **assurance**（保证概率）。类似地可以算“新治疗确实劣效时，正确拒绝它”的条件概率。要求两者都超过某个水平（如 90%），就得到目标样本量。

另一种口径是“试验能得出确定结论”的预测概率：

$$
1-\Pr\{\theta_L\le0\le\theta_U\}
=1-\int_{-\infty}^{\infty}\Pr\{\theta_L<0<\theta_U\mid\theta\}\pi(\theta)\,d\theta. \tag{T13.4}
$$

注意 assurance 与 power 的区别：power 是固定 $\theta=\delta$ 时的条件功效；assurance 是对先验分布积分后的平均功效。先验越乐观，assurance 越高；先验越怀疑，assurance 越低。同一个设计可以有很大的 power，却只有很低的 assurance。

Brown et al. (1987)、Moussa (1989) 进一步发展了这套方法。

Broglio, Connor & Berry (2014) 给出确证性试验的贝叶斯设计：最终样本量随累积数据调整，但最终推断仍是频率派分析。**贝叶斯的是“停止入组”的决策**：当阳性结果的预测概率很高或很低时停止入组。最终分析要等所有“管道”（pipeline）受试者的应答被观察到——这些人在停止入组时已进入试验，但应答尚未观测。作者标题写的是“样本量选择”，实际程序与第 14 章的延迟应答成组序贯检验密切相关。第 14 章会把最优频率派设计作为贝叶斯决策问题的解来求；按 13.3.6 的逻辑，校准后的高效贝叶斯程序与优化频率派设计应当趋同。

### 13.4.2 试验偏离预期进程的情形

贝叶斯分析的后验只依赖先验与观测数据，所以试验没有按原计划推进时，算后验没有困难。频率派不然：$P$ 值相对于样本空间定义，样本空间变了，$P$ 值就变了。第 8 章的错误消耗与第 22 章的组合检验，都是为保持频率派定义性质而设计的机制。

但贝叶斯图景有一个限定：**校准依赖于对分析安排的假设**。用 $h=0.249$ 的让步先验、按 (13.5) 做 4 次等间距分析，Ⅰ 类错误是 0.025；若实际做了 5 次，升到 0.027；做 10 次，升到 0.032。校准不是程序的固有属性，而是“程序 + 设计”的属性。

Kunz et al. (2024) 进一步表明：试验在意外扰动后以依赖数据的方式增大样本量，再按增大后的设计做贝叶斯分析，Ⅰ 类错误可能增大。他们也给出了一个值得认真对待的辩护：

> 或许有人会认为，既然这些贝叶斯决策规则对原研究设计是适用的，那么把它们用于修改后的设计也应当是适用的。举例来说，若贝叶斯决策规则中的损失函数在“识别有效治疗所获的收益”与“批准无效治疗所冒的风险”之间给出了恰当的平衡，那么当数据来自修改后的试验设计时，它同样能给出这种平衡。

这段话的意思是：如果损失函数真的编码了收益与风险，那么设计变了，决策规则仍然应该按同一损失做。问题在于，监管方看的是错误率，不是损失函数；两者在偏离计划后可能不再对应。

### 13.4.3 监管方的立场

ICH E9《临床试验统计原则指南》（FDA, 1998, 1.2 节）：

> 由于临床试验设计与分析的主导进路一直建立在频率学派统计方法之上，本指南在讨论假设检验及/或置信区间时，主要论及频率学派方法的使用。这不应被理解为其他进路并不适用：当采用贝叶斯及其他进路的理由清楚，且由此得出的结论足够稳健时，可以考虑使用贝叶斯等方法。

FDA 的《医疗器械临床试验中贝叶斯统计使用指南》（FDA, 2010）承认医疗器械常有相当分量的先验信息：

> 当关于器械临床使用的可靠先验信息确实存在时，贝叶斯方法可以把这些信息纳入试验的统计分析。在某些情形下，器械的先验信息可以成为缩小关键试验样本量或缩短其周期的理由。

但该指南 4.8 节仍要求评估运行特性，包括错误批准无效或不安全器械的概率（Ⅰ 类错误）与错误否决安全有效器械的概率（Ⅱ 类错误），并明确：

> 在审评提交资料时，FDA 会考虑 Ⅰ 类错误以及试验设计的其他运行特性。我们力求对 Ⅰ 类错误率加以合理控制。

FDA (2019a) 的自适应设计指南 VI B 节说，贝叶斯自适应设计适用的原则与不含贝叶斯特征的自适应设计相同，可以依据频率派或贝叶斯推断程序支持药物效果结论。

EMA (2022) 的复杂临床试验问答（问题 3）指出：贝叶斯结果已在监管申报中经受评价，支持药代/药效参数推断与剂量选择；在某些情形下也可用于疗效与安全性推断，但“取得显著成效或获得成功的先例很少”，且方法学演进快，强烈建议尽早沟通。

作者的结论：**贝叶斯方法可以接受，但预期要具备可接受的频率派运行特性**。不一定要精确校准 Ⅰ 类错误，但这个问题——尤其多重检验带来的影响——不能忽视。

### 13.4.4 更复杂的设计

本章讨论的主要是“新治疗 vs 对照”的Ⅲ 期试验。这类研究要求控制频率派 Ⅰ 类错误时，必须校准贝叶斯设计，至少替换部分先验信念与效用，才能得到可接受的程序。

药物研发的其他阶段没有这么强的约束：

- 早期（Ⅰ 期剂量递增、Ⅱ 期剂量探索）的主要证据来自后续确证性研究，Ⅰ 类错误控制不那么关键；
- 这些阶段的目标明确（找剂量、找人群），决策在不确定下做出，贝叶斯方法自然。

在后文各章，Ⅲ 期自适应试验可能要检验多个假设，并整体控制 FWER（拒绝至少一个真实原假设的概率）。例子包括多终点试验、无缝Ⅱ/Ⅲ期治疗选择、MAMS、富集设计。频率派方法已经能在“加/减治疗组、聚焦亚组”的复杂决策规则下控制 FWER；人们仍可以自由地用贝叶斯方法优化这些规则，并对未知参数分布积分。结果是**混合程序**：用标准、相对简单的频率派机制控制 FWER，用贝叶斯框架优化其余部分。第 28.3 节的自适应富集设计就是一个例子：期中是否把关注范围限制在预设亚组，通过在后验下最大化期望效用来决定。

---

## 13.5 参考文献与注释

1991 年 6 月，伦敦政治经济学院自然与社会科学哲学中心与英国皇家统计学会医学部联合举办“临床试验中的方法学与伦理问题”会议，报告与讨论发表于 *Statistics in Medicine* 1993 年第 12 卷第 15/16 期。Don Berry 为贝叶斯主义辩护（Berry, 1993），John Whitehead 陈述频率派立场（Whitehead, 1993），随后两天激烈辩论。Peter Armitage 在闭幕致辞中说：

> 我们已经听到许多关于贝叶斯与非贝叶斯的论述。我猜想真正由此转变立场的人并不多，但这大概也未尝不是好事，因为即刻的信服往往不如较缓慢、较渐进的观点改变更稳固。

三十多年过去，观念确实变了。贝叶斯方法在统计学与应用领域广泛采用；确证性临床试验是例外，对 Ⅰ 类错误的严格控制仍是全面采纳的障碍。

本章收尾提到的文献可以分几类：

- **专著与综述**：Berry, Carlin, Lee & Müller (2010)、Yin (2012)、Rosner, Laud & Johnson (2021)、Thall (2024)；Zhou & Ji (2024) 的综述附 80 余篇文献，把序贯设计分成频率派导向、主观贝叶斯、校准贝叶斯三种视角——正好对应本章的三条线。
- **贝叶斯与频率派边界的对应**：Emerson, Kittelson & Gillen (2007) 说明如何从贝叶斯模型的后验概率表达频率派成组序贯边界；Stallard et al. (2020) 比较两类设计，指出只要设计参数留有足够灵活度，两族可以是同一的。
- **多终点与多组**：Thall, Simon & Estey (1995) 的单组多终点；Gajewski et al. (2022) 的双终点设计（停止规则聚焦主要终点，同时保证次要终点有足够数据）；Christen et al. (2004)、Orawo & Christen (2009)、Arjas & Gasbarra (2022) 的多治疗组设计（期中剔除治疗组或终止试验）。
- **使用现状**：Lee & Chu (2012) 找到 121 篇医学期刊文章，其中 31 篇前瞻性应用贝叶斯设计与分析，72 篇频率派设计、贝叶斯分析，18 篇用贝叶斯方法重新分析已完成试验。他们的评论是：“两个阵营正在趋同，至少在实际层面如此。”Tidwell et al. (2019) 回顾 M.D. Anderson 的 1020 项肿瘤学试验，283 项带贝叶斯成分。Gsponer et al. (2014) 提供贝叶斯成组序贯设计教程，覆盖药物研发不同阶段与各类终点。
- **案例**：Ryan et al. (2020) 的Ⅲ 期急诊医学试验案例，把历史信息纳入主要治疗效应先验；对 PARAMEDIC2 数据应用新停止规则后，最大样本量 8000 例中可少用 1500 例。Chiaruttini, Lorenzoni & Gregori (2025) 提出医疗器械的混合先验设计（信息先验 + 弱信息先验），以处理先验—数据冲突，自称在统计严格性与临床可解释性之间取得平衡。

---

## 案例：DMC 会议上的三张后验表

> **教学构造，非原书数据。** 下面的试验参数取自原书 13.3.1 节的正态例子（$\mathcal I_K=8$，$K=4$，等间距），但具体的中期数据与三位 DMC 成员的先验是为讲解构造的，不对应任何真实试验。

某Ⅲ 期试验，主要终点是正态近似下的治疗效应 $\theta$。计划 $K=4$ 次等间距分析，最大信息量 $\mathcal I_K=8$。目前做到第 2 次分析，$\mathcal I_2=4$，观测到 $Z_2=1.2$，即 $\hat\theta_2=0.6$。

DMC 会上三位成员给出三种先验：

| 成员 | 先验 | 先验均值 | 先验标准差 |
|---|---|---:|---:|
| A（怀疑） | $N(0,0.25)$ | 0.00 | 0.50 |
| B（临床） | $N(0.3,0.5)$ | 0.30 | 0.71 |
| C（乐观） | $N(0.5,1.0)$ | 0.50 | 1.00 |

用 (13.3) 逐一更新，得到下表（本次 R 实算）：

| 成员 | 后验均值 | 后验标准差 | $\Pr\{\theta>0\mid data\}$ | $\Pr\{\theta>0.5\mid data\}$ | $\Pr\{\theta>1\mid data\}$ |
|---|---:|---:|---:|---:|---:|
| A | 0.300 | 0.354 | 0.802 | 0.286 | 0.024 |
| B | 0.500 | 0.408 | 0.890 | 0.500 | 0.110 |
| C | 0.580 | 0.447 | 0.903 | 0.571 | 0.174 |

三个后验均值分别是 0.30、0.50、0.58；数据估计是 0.60。先验越乐观，后验越靠近 0.60；先验越怀疑，后验被拉得越低。但三者的 $\Pr\{\theta>0\}$ 都在 0.80–0.90 之间，没有一个人会在此刻主张“已经确定有效”。

再看预先写好的让步边界。若采用 $K=4,h=0.249$ 的设计，由 (13.6)：

| 分析 | 上边界 | 下边界 |
|---:|---:|---:|
| 1 | 2.769 | $-2.769$ |
| 2 | 2.399 | $-2.399$ |
| 3 | 2.262 | $-2.262$ |
| 4 | 2.190 | $-2.190$ |

注意这里用的是先验 $N(0,\sigma_0^2)$ 的对称边界，而不是 13.3.1 节例子中 $N(0.5,0.5)$ 的非对称边界。$h=0.249$ 对应 $\sigma_0^2=(0.249\times8)^{-1}=0.502$，与 $N(0,0.5)$ 几乎相同，所以对称边界适用。第 2 次分析的 $Z_2=1.2$ 落在 $(-2.399,2.399)$ 内，继续。

DMC 的三张表说明什么？

1. **后验概率对先验敏感，但方向一致。** 三人都认为“有效”的可能性不小，但都没到停止门槛。
2. **边界是预先固定的。** 不能因为 C 的后验概率 0.903 更接近 0.975 就提前停；方案里的门槛是设计先验（$h=0.249$）下的 $1-\epsilon=0.975$，不是会后任选一个成员的后验。
3. **表的作用是沟通，不是改写规则。** Fayers 表让持不同先验的成员看到分歧在哪里；它不授权会后按最乐观的先验改边界。若真要改，就进入“设计修改”，必须重新校准 Ⅰ 类错误（13.4.2）。

如果试验最终在第 4 次分析得到 $Z_4=1.9$，则 $1.9<2.190$，仍不越界；若 $Z_4=2.3$，越界，宣布阳性。注意这个判断与三位成员的先验无关——边界在方案里已经定死。贝叶斯在这里提供的是**期中沟通语言**，不是**临场改判的许可证**。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 13.1　共轭更新</div>
<p>设 $\theta\sim N(\mu_0,\sigma_0^2)$，$\hat\theta_k\mid\theta\sim N(\theta,\mathcal I_k^{-1})$。推导后验 (13.3) 与可信区间 (13.4)。再证明：当 $\sigma_0\to\infty$ 时，后验化为 $N(\hat\theta_k,\mathcal I_k^{-1})$。</p>
<details><summary>展开答案</summary>
<div><p>后验密度正比于</p>
<p>$$\exp\left[-\frac{(\hat\theta_k-\theta)^2\mathcal I_k}{2}\right]\exp\left[-\frac{(\theta-\mu_0)^2}{2\sigma_0^2}\right].$$</p>
<p>把指数中的 $\theta^2$ 系数相加得后验精度 $\mathcal I_k+\sigma_0^{-2}$；$\theta$ 的一次项给出后验均值 $(\hat\theta_k\mathcal I_k+\mu_0\sigma_0^{-2})/(\mathcal I_k+\sigma_0^{-2})$。配方后即 (13.3)。区间取后验均值 $\pm1.96$ 后验标准差，即 (13.4)。</p>
<p>令 $\sigma_0\to\infty$：$\sigma_0^{-2}\to0$，后验均值 $\to\hat\theta_k$，后验方差 $\to\mathcal I_k^{-1}$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.2　收缩的方向与大小</div>
<p>取 $\mu_0=0.5$、$\sigma_0^2=0.5$、$\mathcal I=2$、$Z=1$。求 $\hat\theta$、后验均值、后验标准差与 95% 可信区间。若把 $\mathcal I$ 提高到 8，后验均值变成多少？收缩比例如何变化？</p>
<details><summary>展开答案</summary>
<div><p>$\hat\theta=1/\sqrt2=0.7071$。后验精度 $2+2=4$，后验均值 $(0.7071\times2+0.5\times2)/4=0.6036$，后验标准差 $1/2=0.5$。95% 区间 $0.6036\pm0.98=(-0.3764,1.5836)$，含 0。</p>
<p>$\mathcal I=8$ 时，后验均值 $(0.7071\times8+1)/10=0.6657$，更靠近 $\hat\theta$。收缩比例从 $(0.7071-0.6036)/0.7071=14.6\%$ 降到 $(0.7071-0.6657)/0.7071=5.9\%$。数据越多，先验越拉不动后验。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.3　从后验概率到 Z 边界</div>
<p>由 $\Pr\{\theta>0\mid data\}>1-\epsilon$ 推出 (T13.1)，并写出下边界 (T13.2)。解释为什么当 $\mu_0\ne0$ 时上下边界不对称，且不对称的方向由 $\mu_0$ 的符号决定。</p>
<details><summary>展开答案</summary>
<div><p>后验均值 $m_k=(\hat\theta_k\mathcal I_k+\mu_0\sigma_0^{-2})/(\mathcal I_k+\sigma_0^{-2})$，后验标准差 $s_k=(\mathcal I_k+\sigma_0^{-2})^{-1/2}$。条件 $m_k>z s_k$ 等价于</p>
<p>$$\hat\theta_k\mathcal I_k+\mu_0\sigma_0^{-2}>z\sqrt{\mathcal I_k+\sigma_0^{-2}}.$$</p>
<p>除以 $\mathcal I_k$、用 $\hat\theta_k=Z_k/\sqrt{\mathcal I_k}$，得 (T13.1)。下边界把 $z$ 换成 $-z$，得 (T13.2)。</p>
<p>两式右端都含 $-\\mu_0/(\sigma_0^2\sqrt{\mathcal I_k})$：这是同一个平移。$\mu_0>0$ 时上边界被推低（更容易宣布阳性），下边界被推得更低（更难宣布阴性），所以上边界相对更松。$\mu_0<0$ 时反过来。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.4　手算 K=1 的 Ⅰ 类错误</div>
<p>取先验 $N(0.5,0.5)$、$\mathcal I_1=8$、$\epsilon=0.025$。用 (T13.1) 算上边界 $c_1$，再算 $\Pr\{Z_1>c_1\mid\theta=0\}$。与图 13.2 的 0.033 对照。</p>
<details><summary>展开答案</summary>
<div><p>$c_1=1.96\sqrt{1+1/(8\times0.5)}-0.5/(0.5\sqrt8)=1.96\sqrt{1.25}-0.3536=2.1909-0.3536=1.8373$。</p>
<p>$\Pr\{Z_1>1.8373\mid\theta=0\}=1-\Phi(1.8373)=0.0331$。与图 13.2 的 0.033 一致。</p>
<p>注意这里没有下边界参与：$K=1$ 时最终分析只问“是否宣布阳性”，不宣布就是“不宣布阳性”，不另算阴性方向的 Ⅰ 类错误。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.5　从边界反解让步</div>
<p>已知 $K=4$、$\alpha=0.025$，边界 $c_1=2.77$。由 (13.6) 的第一个分量反解 $h$，再用这个 $h$ 算 $c_2,c_3,c_4$，与 $2.40,2.26,2.19$ 对照。</p>
<details><summary>展开答案</summary>
<div><p>$c_1=1.96\sqrt{1+4h}=2.77$，所以 $1+4h=(2.77/1.96)^2=1.997$，$h=0.2493$。</p>
<p>$c_2=1.96\sqrt{1+2(0.2493)}=2.399$；$c_3=1.96\sqrt{1+(4/3)(0.2493)}=2.262$；$c_4=1.96\sqrt{1.2493}=2.190$。与原文的 $2.40,2.26,2.19$ 一致（四舍五入）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.6　两个 0.105 不是同一个数</div>
<p>图 13.1 的 $K=20$ Ⅰ 类错误是 0.105，表 13.1 非信息列 $K=20$ 是 0.124。解释差异的来源。若把图 13.1 的先验均值从 0.5 改成 0，$K=20$ 的 Ⅰ 类错误会变成多少？</p>
<details><summary>展开答案</summary>
<div><p>图 13.1 用先验 $N(0.5,0.5)$，先验均值把 (T13.1) 的上边界整体推低约 $0.5/(0.5\sqrt{\mathcal I_k})$。早期 $\mathcal I_k$ 小，这个平移很大，上边界远高于 1.96 的“应有位置”；因此虽然看了 20 次，Ⅰ 类错误只有 0.105。</p>
<p>表 13.1 非信息列对应 $\mu_0=0$、$\sigma_0\to\infty$，边界恒为 1.96，没有任何平移，所以 $K=20$ 的 Ⅰ 类错误是 0.124。把图 13.1 的先验均值改成 0、方差仍为 0.5，$K=20$ 会接近表 13.1 的非信息值 0.124（不完全相同，因为有限先验方差仍使边界略高于 1.96；精确值需按 (T13.1) 重算）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.7　RBO 的交叉点</div>
<p>取 $\sigma_0^2=0.5$，在 $Z=1.96$ 处计算 $\mathcal I=8$、$32$、$128$、$512$ 的 RBO。解释为什么 RBO 随 $\mathcal I$ 增大。粗略估计 RBO 何时越过 1。</p>
<details><summary>展开答案</summary>
<div><p>$\text{RBO}=\sqrt{1+0.5\mathcal I}\exp[-1.96^2/(2(1+2/\mathcal I))]$。</p>
<p>$\mathcal I=8$：0.481；$32$：0.676；$128$：1.217；$512$：2.366。</p>
<p>原因是先验对 $\theta$ 的分布固定，信息量越大，备择假设下 $Z$ 的预测分布越宽（方差 $1+\mathcal I\sigma_0^2$）。在 $Z$ 只有 1.96 时，大信息量意味着“数据比先验预期的弱”，于是相对更支持 $H_0$。交叉点大约在 $\mathcal I\approx80$ 附近（可用二分法求 $\text{RBO}=1$）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.8　拉格朗日乘子就是点质量</div>
<p>说明 (13.9) 约束下的最大化为什么等价于把 $L(\theta)$、$K(\theta)$ 分别乘以 $\lambda_1$、$\lambda_2$。进一步说明：这等价于在原先验上给 $\theta=0$ 与 $\theta=\delta$ 增加点质量。这个解释对“第 12 章的先验看起来人为”这一批评有什么回应？</p>
<details><summary>展开答案</summary>
<div><p>构造拉格朗日函数：原目标 (13.7) 加上 $\lambda_1$ 倍第一个约束、$\lambda_2$ 倍第二个约束。约束是“积分等于 $p_1,p_2$”，乘进去后 $L$ 与 $K$ 的系数变成 $1+\lambda_1$ 与 $1+\lambda_2$（或经重新参数化为 $\lambda_1,\lambda_2$）。所以约束的效果就是重加权两个误判区域。</p>
<p>重加权 $L(\theta)$ 在 $\theta\le0$ 的积分，等价于改变先验在 $\theta=0$ 附近的相对质量；重加权 $K(\theta)$ 在 $\theta>0$ 的积分，等价于改变 $\theta=\delta$ 附近的相对质量。极端情形就是点质量。第 12 章的最优设计在 $\theta=0,\delta/2,\delta$ 放点质量，正是这种对偶变量的离散化。</p>
<p>回应：那些先验不是作者“相信”疗效只取三个值，而是约束优化的数学产物。把 (13.8) 换成 (13.9)，会得到本质相同的设计；先验的“人为”来自约束，不来自贝叶斯范式。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.9　校准的脆弱性</div>
<p>某方案用 $h=0.249$ 的让步先验，计划 $K=4$。实际执行时因故做了 10 次分析。用表 13.1 说明 Ⅰ 类错误变成多少。若要在 $K=10$ 下保持 0.025，$h$ 应取多少？这对方案撰写有什么实际含义？</p>
<details><summary>展开答案</summary>
<div><p>$K=10$ 时固定 $h=0.249$ 的 Ⅰ 类错误是 0.032，比 0.025 高约 28%。要在 $K=10$ 保持 0.025，所需 $h=0.334$（本次复算 0.333）。</p>
<p>实际含义：方案必须把“分析次数”写成设计参数，并在偏离时重新校准；不能把 $h$ 当成程序的固有属性。若预计分析次数可能变动，应在设计阶段就按最大可能次数校准，或改用错误消耗这类对实际查看次数更稳健的机制。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.10　先验敏感性表</div>
<p>在案例的设定下（$\mathcal I_2=4$，$Z_2=1.2$），新增一位成员 D，先验 $N(0.2,0.1)$（均值 0.2，方差 0.1）。求后验均值、后验标准差与 $\Pr\{\theta>0\mid data\}$。与 A、B、C 比较，说明先验方差的作用。</p>
<details><summary>展开答案</summary>
<div><p>$\hat\theta=0.6$，$\mathcal I=4$，先验精度 $1/0.1=10$。后验精度 $4+10=14$，后验均值 $(0.6\times4+0.2\times10)/14=4.4/14=0.3143$，后验标准差 $1/\sqrt{14}=0.2673$。$\Pr\{\theta>0\}=1-\Phi(-0.3143/0.2673)=1-\Phi(-1.176)=0.880$。</p>
<p>D 的先验方差最小（0.1），所以后验被拉得最靠近 0.2，标准差也最小。A 的先验方差 0.25，后验均值 0.300、标准差 0.354；D 的均值略高但更窄。先验方差越小，后验越“自信”，但这份自信来自先验，不是数据。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.11　反例：乐观先验的代价</div>
<p>构造一个场景：真实 $\theta=0$，但先验非常乐观（均值 1、方差很小）。说明为什么早期 $Z$ 略大于 0 就可能触发“宣布有效”，并解释这是先验的错还是规则 (13.5) 的错。若改用怀疑先验，会付出什么代价？</p>
<details><summary>展开答案</summary>
<div><p>先验均值 1、方差很小意味着后验均值被强烈拉向 1。即使 $Z$ 只是略大于 0，后验均值仍可能远离 0，$\Pr\{\theta>0\mid data\}$ 很容易超过 0.975，于是 (13.5) 宣布有效。真实 $\theta=0$ 时这就是假阳性。</p>
<p>错的不是 (13.5) 的逻辑，而是先验与真实不符。规则本身是“后验概率高就停”，先验把“高”制造出来了。这是先验选择的风险，不是贝叶斯更新的数学错误。</p>
<p>改用怀疑先验会压低后验均值，减少这种假阳性；代价是真实有效时后验上升更慢，试验可能拖得更长、功率更低。先验的选择本质上是在假阳性与假阴性之间做权衡，不能只要一边。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.12　监管论证</div>
<p>某申办方想用贝叶斯设计，先验纳入了大量历史数据，因此样本量比常规小 30%。监管方要求说明 Ⅰ 类错误。请用 13.3.6 与 13.4.3 的框架，列出至少四条需要提交的论证，并说明“校准贝叶斯”如何满足这些要求。</p>
<details><summary>展开答案</summary>
<div><p>至少应说明：(1) 先验的来源、可追溯性与与当前试验的可交换性；(2) 先验—数据冲突的敏感性分析（多个先验下的结论）；(3) 设计在 $\theta=0$ 处的 Ⅰ 类错误，按实际最大分析次数校准；(4) 在 $\theta=\delta$ 处的功效/assurance；(5) 若期中修改设计，修改后的运行特性如何保持；(6) 多重性（若有多个终点/人群）如何控制 FWER。</p>
<p>校准贝叶斯通过“先验或损失中的常数”把 Ⅰ 类错误调到 $\alpha$，同时保留下验推断。关键是校准必须在**设计阶段**完成，并写进方案；不能看完数据再调。若实际分析次数或设计偏离计划，需重新校准或改用对查看次数稳健的错误消耗机制。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 先验分布 | prior distribution | 试验开始前对 $\theta$ 的信念 |
| 后验分布 | posterior distribution | 观测数据后更新的分布 |
| 共轭先验 | conjugate prior | 后验与先验同族，正态—正态是典型 |
| 可信区间 | credible interval | 后验概率区间，不依赖重复抽样 |
| 可信集 | credible set | 多维推广 |
| 收缩 | shrinkage | 后验均值向先验均值靠拢 |
| 非信息先验 | non-informative prior | 常指均匀先验；并非真的“无信息” |
| 参照先验 | reference prior | 以客观性为目标构造的先验 |
| 非正常先验 | improper prior | 积分不为 1，常作极限使用 |
| 临床先验 | clinical prior | 从专家意见引出 |
| 怀疑先验 | skeptical prior | 以 0 为中心、压低大效应概率 |
| 乐观先验 | enthusiastic prior | 以正效应为中心 |
| 让步先验 | handicap prior | 方差取 $(h\mathcal I_K)^{-1}$，校准 Ⅰ 类错误 |
| 务实贝叶斯 | pragmatic Bayes | 兼顾贝叶斯推断与频率派运行特性 |
| 校准贝叶斯 | calibrated Bayes | 推断贝叶斯、运行特性按频率派校准 |
| 后验比 | posterior odds | $\Pr(H_0\mid data)/\Pr(H_1\mid data)$ |
| 贝叶斯因子 | Bayes factor | 后验比与先验比之比 |
| 相对下注比 | relative betting odds (RBO) | Cornfield 的 Bayes 因子形式 |
| 抽样至既定结论 | sampling to a foregone conclusion | 无限查看使固定阈值几乎必然被越过 |
| 预测分布 | predictive distribution | 对未来数据的边际分布 |
| 先验—后验分析 | pre-posterior analysis | 在数据产生前对后验决策取平均 |
| 保证概率 | assurance | 对先验积分的平均功效 |
| 损失函数 | loss function | 决策错误的代价 |
| 收益函数 | gain function | 损失的反面 |
| 动态规划/后向归纳 | dynamic programming / backward induction | 从终值向前递推最优决策 |
| 完备类 | complete class | 不能被一致改进的程序集合 |
| 可采纳 | admissible | 不存在一致更优的程序 |
| 数据监查委员会 | data monitoring committee (DMC) | 期中审阅数据与安全性的独立委员会 |
| 族错误率 | family-wise error rate (FWER) | 至少一个真实原假设被拒绝的概率 |
| 无缝设计 | seamless design | Ⅱ/Ⅲ 期合并，期中做治疗选择 |
| 富集设计 | enrichment design | 期中把人群限制到可能获益的亚组 |

---

## 易错点

- **把可信区间当置信区间。** 95% 可信区间是“给定数据，$\theta$ 落在此区间的后验概率 0.95”；95% 置信区间是“重复抽样下，区间覆盖真值的频率 0.95”。前者不依赖停止规则，后者依赖。
- **以为贝叶斯推断完全不受多次查看影响。** 后验不受影响，但“至少一次越过阈值”的概率受影响。表 13.1 就是证据。
- **把非信息先验当成“没有先验”。** 均匀先验在整条实轴上给相同密度，这本身是强信息；它只是不偏袒某个位置。
- **把 $h=0.249$ 当成通用常数。** 它只为 $K=4$ 校准。$K=5$ 是 0.027，$K=10$ 是 0.032。
- **混淆图 13.1 的 0.105 与表 13.1 的 0.124。** 前者用 $N(0.5,0.5)$，后者用非信息先验。先验均值改变了早期上边界。
- **以为 $\mu_0\ne0$ 时上下边界对称。** (T13.1)–(T13.2) 有同一个平移项，上边界被推低、下边界也被推低；谁更松取决于 $\mu_0$ 的符号。
- **把 RBO 当成后验概率。** RBO 是 Bayes 因子；后验比还要乘先验比 $p/(1-p)$。
- **把“抽样至既定结论”当成悖论。** 它说明的是：若先验在 $\theta=0$ 没有质量，无限查看下拒绝 $H_0$ 几乎必然；给 $H_0$ 正先验质量后，这个现象消失。
- **以为 Cornfield 设计被广泛使用。** 原书明确说它没有被实践采纳，主流仍是 (13.5) 型规则。
- **把校准当成“作弊”。** 校准是在设计阶段选先验/损失常数，使运行特性可接受；看完数据再调才是作弊。
- **把 Ventz–Trippa 的 $\lambda_1,\lambda_2$ 当成先验信念。** 它们是对偶变量；点质量先验是约束的数学表示。
- **把 assurance 当 power。** power 固定在 $\theta=\delta$；assurance 对先验积分。先验越乐观，assurance 越高。
- **以为贝叶斯设计可以不管 FWER。** 多终点、多亚组、MAMS 仍需整体控制 FWER；贝叶斯可以优化规则，但不能取消多重性。
- **以为偏离计划后后验仍然“有效”。** 后验计算没问题，但校准依赖设计；分析次数变了，Ⅰ 类错误就变了。
- **把先验 elicitation 当成一次性工作。** 先验应记录来源、做敏感性分析，并在方案中预先写明；不能等数据来了再选一个好看先验。
- **忽略数值积分误差。** 表 13.1 的 $K=50$ 所需 $h$，本次复算 0.428，原书 0.429；差 0.001 来自网格，不是方法错误。

---

## 原书问题记录

1. **表 13.1 脚注 (b) 的 $\alpha$ 写错。** 脚注写“with $h=0.249$ and $\alpha=0.05$”，但 (13.6) 的数值 $2.77,2.40,2.26,2.19$ 只有取 $\alpha=0.025$ 才能得到（$1.96\sqrt{1+4(0.249)}=2.769$）。若取 $\alpha=0.05$，$c_1=1.645\sqrt{1.996}=2.324$，与表不符。正文也明确说 $\epsilon=\alpha=0.025$。应以 0.025 为准。
2. **13.3.1 节对 Ⅰ 类错误的文字解释与定义相反。** 原文说 Ⅰ 类错误可解释为“终止时 95% 可信区间**下限低于零**的条件概率”。但 Ⅰ 类错误是“$\theta=0$ 时宣布 $\theta>0$”，对应的是**下限高于零**（区间整体在 0 右侧）。若按“下限低于零”算，$K=1$ 的非信息先验会给出 0.975，而不是表中的 0.025。应以“下限高于零”理解。
3. **(13.6) 的括号不匹配。** 原文排成 $\sqrt{\{(1+(K/k)h\}}$，左花括号多余、右花括号位置不对。正确形式是 $\sqrt{1+(K/k)h}$。
4. **表 13.1 的正文列举漏了 $K=50$。** 正文说“$K=1,2,3,4,5,10$ 和 $20$，以及 $K\to\infty$”，但表中还有 $K=50$ 一行。数值本身与复算一致。
5. **记号冲突：$K(\theta)$ 与 $K$（分析次数）。** 13.3.4–13.3.5 节用 $K(\theta)$ 表示“正确批准有效药的收益”，同时用 $K$ 表示分析次数。阅读时需按上下文区分；本讲义在解释时用“收益 $K(\theta)$”标注。
6. **13.3.1 节“$\sigma^2=0.5$”漏了下标。** 原文写 prior $\theta\sim N(\mu_0,\sigma_0^2)$，随后说“$\mu_0=0.5$ and $\sigma^2=0.5$”，应为 $\sigma_0^2=0.5$。图 13.1 的 caption 写 $N(0.5,0.71^2)$，$0.71^2=0.5041\approx0.5$，一致。
7. **所需 $h$ 的末位差异。** 本次复算 $K=10$ 为 0.333、$K=50$ 为 0.428，原书 0.334、0.429。差异在数值积分网格，不影响任何结论；表中按原书值列出，复算值在正文注明。

---

## 复习清单

- [ ] 我能不看书写出 (13.3) 与 (13.4)，并解释“精度相加、均值加权”。
- [ ] 我能说清可信区间与置信区间的区别，并举一个停止规则影响后者的例子。
- [ ] 我能从 (13.5) 推出 (T13.1)–(T13.2)，并解释 $\mu_0\ne0$ 时的不对称。
- [ ] 我能手算 $K=1$、先验 $N(0.5,0.5)$、$\mathcal I=8$ 的上边界 1.837 与 Ⅰ 类错误 0.033。
- [ ] 我能解释非信息先验下 (13.5) 为什么退化为 $|Z_k|>1.96$。
- [ ] 我知道 $K=5$ 非信息先验的 Ⅰ 类错误是 0.071，$K=20$ 是 0.124。
- [ ] 我能复算 $K=4,h=0.249$ 的四个边界，并与 Wang–Tsiatis $\Delta=0.35$ 比较。
- [ ] 我能解释固定 $h$ 为什么只在设计 $K$ 上校准，$K=10$ 时 Ⅰ 类错误变成 0.032。
- [ ] 我能说出表 13.1 所需 $h$ 随 $K$ 增大的趋势及其含义。
- [ ] 我能写出 RBO 公式，并解释 $Z=1.96$ 时 $\mathcal I=8$ 与 $\mathcal I=128$ 的 RBO 为什么一个小于 1、一个大于 1。
- [ ] 我能解释 Cornfield 边界在 $Z$ 尺度上为什么发散。
- [ ] 我能描述 Carlin–Sargent 的“后向”贝叶斯与 Greenhouse–Wasserman 的 $\Gamma_\gamma$ 先验类。
- [ ] 我能写出 Berry–Ho 的损失函数，并说明 $L$、$K$ 如何影响边界。
- [ ] 我能解释 Ventz–Trippa 的约束优化，以及拉格朗日乘子为什么等价于点质量先验。
- [ ] 我能陈述 Brown–Cohen–Strawderman 完备类定理，并说明“趋同”发生在设计层而非推断层。
- [ ] 我能区分 assurance 与 power，并写出 (T13.3)–(T13.4)。
- [ ] 我能解释为什么偏离计划会破坏让步先验的校准。
- [ ] 我能列出 ICH E9、FDA 2010、FDA 2019、EMA 2022 对贝叶斯设计的核心要求。
- [ ] 我能在 DMC 场景中读懂三张先验表，并坚持“表是沟通工具，不是改规则许可证”。
- [ ] 我能指出本章至少三处原书排版或表述问题，并说明正确读法。

> **下一讲**：[第 14 章　延迟观测下的成组序贯检验](14-delayed-observations.html) —— 期中分析时，一部分受试者已经入组但终点还没发生。第 13 章的“管道”问题在这里变成核心：如何用已有数据与未观测数据的预测分布构造检验，以及错误消耗如何推广到 pipeline 数据。
