# 第 24 章　基于治疗效应期中估计的样本量重新评估

> **本讲范围**：原书第 24 章，印刷页 453–471（PDF 物理页 478–496），译本 `chapter35.html`。这一章把第 22–23 讲的组合检验真正落到「期中看了非盲数据之后，样本量怎么改」：先讲改样本量的可信度与 Ⅰ 类错误，再讲效率，最后用 Mehta–Pocock 的希望区设计与 Jennison–Turnbull 的收益规则做完整案例。
>
> **三处复算发现**（详见问题记录 113–115；收益函数的单位问题见 116）：
> 1. 书中说希望区设计的最大总样本量 $n_{\max}=844$、「是原值 422 的两倍」；但同页又写 $m_2^*=884-208=676$，表 24.1 的下边界也只在 $n_{\max}=884$ 时成立。884 才是正确的，844 与 422 都是笔误。
> 2. Burman–Sonesson 极端例子中，书中印 $Z^{(1)}=-0.03$；按 $\hat\theta^{(1)}=-0.03$、$n_1=100$、$\sigma^2=0.5$ 计算应为 $Z^{(1)}=-0.3$。只有取 $-0.3$，组合统计量才是书中的 $2.28$。
> 3. 同一例子的双重检验，书中用 $\hat\theta/\sqrt{2/101}$ 得 $-0.035$；在 $\sigma^2=0.5$ 下正确的分母是 $\sqrt{1/101}$，应为 $-0.0498$。结论（不拒绝）不变，但数值口径不一致。

## 学习目标

读完这一讲，你应该能够：

1. 区分「样本量重新估计（re-estimation）」与「样本量重新评估（re-assessment）」，并说明为什么作者偏好后者。
2. 写出两治疗、正态响应、方差已知时的固定样本量公式 (24.1) 与信息量关系。
3. 用初始计划权重构造加权反正态组合检验 (24.2)，并说明为什么无论 $n_2$ 怎么改，零假设下 Ⅰ 类错误都恰好是 $\alpha$。
4. 解释 Burman–Sonesson 的充分统计量批评，并复现其极端例子中「总体估计为负却拒绝」的现象。
5. 定义双重检验，证明它保守控制 Ⅰ 类错误，并说明它的代价。
6. 陈述 Chen–DeMets–Lan 的 50% 规则，写出条件 (24.5)，并说明它为什么只适用于「增加样本量」的两阶段情形。
7. 计算给定期中 $z_1$、第二阶段样本量 $m_2$ 的条件检验效能，并区分「把 $\hat\theta_1$ 当真值」与「对 $\theta$ 积分」两种口径。
8. 完整走一遍书例 24.2.4：不增加与增加 50% 两种情形下的 MLE、Wald $Z$、组合 $Z$ 与判定。
9. 解释为什么以固定条件检验效能为目标的 SSR 规则通常低效，而 GST 的期望样本量更低。
10. 说明 Schmitz 设计类与 GST 类的包含关系，以及「SSR 最多只能带来约 1% 固定样本量的平均节省」这一结论。
11. 描述最优 SSR 设计中未来组规模的形状：为什么它在继续域中部最大、靠近边界最小。
12. 概括 FDA 与 EMA 对非盲 SSR 的立场，以及信息泄露为什么是独立于 Ⅰ 类错误的问题。
13. 写出希望区设计的三个区域、条件检验效能公式与边界 $Z_L,Z_U$，并解释 $n_{\max}$ 与 $m_2^*$ 的关系。
14. 复现表 24.1 的三个边界，并解释为什么希望区设计的 Ⅰ 类错误是保守的。
15. 评价希望区设计的运行特性：功效提升多少、期望样本量代价多大、最大样本量与变异性为何是缺点。
16. 写出 JT 设计的收益函数 (24.7)，说明逐点最大化为什么给出给定功效下最小的 $E_\theta(N)$，并解释 $\hat\theta_1=0.396$ 处的跳变。

## 先修检查

- **组合检验与条件不变性**：第 22–23 讲。你需要知道 $Z^{(1)},Z^{(2)}$ 在 $\theta=0$ 下独立，且固定权重 $w_1^2+w_2^2=1$ 时 $w_1Z^{(1)}+w_2Z^{(2)}\sim N(0,1)$。
- **信息量与固定样本公式**：第 3、5 讲。两治疗、等组、方差 $\sigma^2$ 时，$\theta$ 的信息是每臂 $n/(2\sigma^2)$，总样本 $m$ 时是 $m/(4\sigma^2)$。
- **条件检验效能**：第 11 讲。给定当前 $Z_1=z_1$，若真实效应为 $\theta$，最终拒绝的概率。
- **成组序贯边界与错误消耗**：第 8、12 讲。特别是 $\rho$ 族与 Schmitz 设计。
- **充分统计量、似然原理**：数理统计基础。本章的争论本质上不是「算得对不对」，而是「只依赖充分统计量的推断原则还要不要」。
- **R 的正态积分**：`pnorm`、`uniroot`、Simpson 网格即可；本章不需要 `mvtnorm`。

---

## 24.1 引言：为什么非盲样本量重估最常见

### 24.1.1 四种诱人的自适应

2006 年 7 月《华尔街日报》那篇「FDA 表示愿对中途调整方向的药物试验持开放态度」的文章，列出了自适应设计最吸引人的四件事：

- 把更大比例的患者分配到看起来疗效最好的治疗组；
- 剔除看起来无效的治疗；
- 增补对某种治疗反应最好的那类患者；
- 把药物开发的两个阶段合并成一次试验。

这些分别对应后面的应答自适应、治疗选择、富集设计与无缝 Ⅱ/Ⅲ 期试验。但作者提醒：在确证性自适应设计的早期，真正最常见的动机其实是**非盲样本量重新评估**——期中解盲，看到治疗效应的估计，再决定是否增加样本量。Bauer et al. (2016) 与欧洲、美国监管递交材料的综述都支持这一点（印刷页 453）。

### 24.1.2 固定样本的基准

设两治疗、正态响应、方差 $\sigma^2$ 已知，治疗效应 $\theta=\mu_A-\mu_B$。检验
\[
H_0:\theta\le 0\quad\text{对}\quad H_1:\theta>0
\]
的单侧 Ⅰ 类错误为 $\alpha$，要求在 $\theta=\delta$ 时功效为 $1-\beta$。每臂 $n_f$ 例的平衡设计中，$\theta$ 的信息为
\[
\mathcal I_f=\frac{n_f}{2\sigma^2}.
\]
达到所需信息，等价于每臂样本量
\[
n_f=\frac{2\{\Phi^{-1}(1-\alpha)+\Phi^{-1}(1-\beta)\}^2\sigma^2}{\delta^2}.
\tag{24.1}
\]
总样本量是 $2n_f$。例如 $\alpha=0.025$、功效 0.9、$\sigma^2=100$、$\delta=5$，代入得 $n_f=84.06$，取每臂 84 例；总样本 168 例。这个数字会在 24.2.4 的例子中反复出现。

### 24.1.3 $\delta$ 从哪里来

固定样本公式里最容易被忽略的是 $\delta$。它不是一个纯数学量，而是**设计假设**。常见两种选法：

- 选「最小临床相关效应」：这是监管最愿意接受的保守做法，但往往导致很大的样本量。
- 选「预期效应」：样本量较小，但如果真实效应低于预期，功效不足。

FDA E9 指导文件（1998, §3.5）同时允许这两种思路：可以基于「对患者管理具有临床相关性的最小效应」，也可以基于「新治疗的预期效应，当后者更大时」。Shun et al. (2001) 则更直接地主张为「真实 $\delta$」设计。

自适应设计提供的诱惑是：**先用一个乐观的 $\delta$ 把样本量做小，期中看到效应不错再补样本**。这听起来像免费的午餐，但它把设计假设和期中数据混在了一起。本章余下部分就在处理这个混合的代价。

### 24.1.4 重新估计还是重新评估

作者刻意区分两个词：

- **sample size re-estimation（重新估计）**：暗示把期中估计 $\hat\theta_1$ 代入样本量公式，就能在真实 $\theta$ 处达到某个功效。
- **sample size re-assessment（重新评估）**：只承诺「根据期中信息重新考虑样本量」，不承诺在真实 $\theta$ 处达到固定功效。

为什么后者更准确？因为 $\hat\theta_1$ 的抽样波动很大。第 11 讲已经看到，条件功效对 $\hat\theta_1$ 非常敏感；把 $\hat\theta_1$ 当成真值，再把由此算出的样本量当成「保证功效」，是把估计的不确定性藏起来了。本章后面会看到，这种规则不仅不保证功效，往往还低效。

### 24.1.5 三条争议线

对非盲 SSR 的批评集中在三处：

1. **充分性与似然原理**：组合统计量可能不是 $(n_1+n_2,\hat\theta)$ 的函数；当 $n_2$ 依赖数据时，它不是充分统计量。于是推断可能依赖「没发生的那条路径」，而不是只依赖最终数据。
2. **效率**：以固定条件功效为目标的规则，常被同样功效曲线的 GST 在期望样本量上击败；GST 的最大样本量固定，但平均更省。
3. **完整性与信息泄露**：样本量规则若可从样本量反推出期中估计，就存在非盲信息泄露；这不再只是 Ⅰ 类错误问题，而是试验操作偏倚问题。

---

## 24.2 含样本量重新评估的设计可信吗

### 24.2.1 Burman–Sonesson 的批评

仍设两治疗、正态、方差已知。初始设计每臂 $n_f$，期中在每臂 $n_1$ 例后做分析；剩余每臂样本量 $n_2$ 可以从原计划 $n_f-n_1$ 修改。记
\[
\hat\theta^{(1)}=\bar X_A^{(1)}-\bar X_B^{(1)},\qquad
\hat\theta^{(2)}=\bar X_A^{(2)}-\bar X_B^{(2)}.
\]
阶段统计量
\[
Z^{(1)}=\hat\theta^{(1)}\sqrt{\mathcal I^{(1)}},\quad
Z^{(2)}=\hat\theta^{(2)}\sqrt{\mathcal I^{(2)}},\qquad
\mathcal I^{(1)}=\frac{n_1}{2\sigma^2},\quad
\mathcal I^{(2)}=\frac{n_2}{2\sigma^2}.
\tag{T24.1}
\]
两阶段都完成后，用固定权重的加权反正态检验：
\[
\tilde Z_2=w_1Z^{(1)}+w_2Z^{(2)}\ge \Phi^{-1}(1-\alpha),
\qquad w_1^2+w_2^2=1.
\tag{24.2}
\]
为了让「没有自适应」时回到标准的固定样本检验，权重取
\[
w_1=\sqrt{\frac{n_1}{n_f}},\qquad
w_2=\sqrt{\frac{n_f-n_1}{n_f}}.
\]
这些权重只依赖**初始计划**，不依赖实际 $n_2$。

**为什么 Ⅰ 类错误恰好是 $\alpha$？** 在 $\theta=0$ 下，条件不变性给出 $Z^{(1)}$ 与 $Z^{(2)}$ 独立，且各自 $N(0,1)$。给定 $Z^{(1)}$，$Z^{(2)}$ 仍是 $N(0,1)$，所以
\[
\tilde Z_2\mid Z^{(1)}\sim N(w_1Z^{(1)},w_2^2).
\]
无论 $n_2$ 用什么规则（只要不偷看 $Z^{(2)}$ 本身），这个条件分布不变；于是无条件
\[
\tilde Z_2\sim N(0,w_1^2+w_2^2)=N(0,1).
\]
这就是组合检验的「免费」部分：**样本量可以依赖第一阶段数据，权重不能依赖第二阶段数据**。

**代价在哪里？** 当 $n_2\ne n_f-n_1$ 时，$\tilde Z_2$ 给两阶段观测的权重不同。最终的充分统计量是
\[
\hat\theta=\frac{n_1\hat\theta^{(1)}+n_2\hat\theta^{(2)}}{n_1+n_2},
\]
它对应的固定样本 $Z$ 是
\[
Z_{\rm fix}=\frac{\hat\theta}{\sqrt{2\sigma^2/(n_1+n_2)}}.
\]
而 $\tilde Z_2$ 一般不是 $(n_1+n_2,\hat\theta)$ 的函数。Burman & Sonesson 指出：这样的检验不满足充分性、不变性与条件性原则（Cox & Hinkley, 1974）。这不是说 Ⅰ 类错误错了，而是说**推断原则**被牺牲了。

#### 极端例子：一个观测翻盘

取 $\alpha=0.05$、$\sigma^2=0.5$、$n_f=1000$、$n_1=100$，计划权重
\[
w_1=\sqrt{100/1000}=0.3162,\qquad
w_2=\sqrt{900/1000}=0.9487.
\]
在 $\theta=0.08$ 处，固定 $n_f=1000$ 的功效是 0.812。期中观察到
\[
\hat\theta^{(1)}=-0.03.
\]
于是
\[
Z^{(1)}=-0.03\sqrt{100/(2\times0.5)}=-0.3.
\]
（书中印 $-0.03$，是漏了一个零；见问题记录 114。）

研究者不想再投入，但发现哪怕第二阶段每臂只做 1 例，仍有可能拒绝。给定 $Z^{(1)}=-0.3$，第二阶段 1 例的 $Z^{(2)}$ 在 $\theta=0,0.05,0.08$ 下的条件拒绝概率分别是 0.033、0.037、0.040。他们决定做 $n_2=1$。两个观测给出
\[
\hat\theta^{(2)}=2.5,\qquad Z^{(2)}=2.5.
\]
于是
\[
\tilde Z_2=0.3162\times(-0.3)+0.9487\times2.5=2.2768>1.645,
\]
拒绝 $H_0$。可是把 101 例合并，常规估计是
\[
\hat\theta=\frac{100(-0.03)+1(2.5)}{101}=-0.00495,
\]
是负的。固定样本 Wald 统计量
\[
Z_{\rm fix}=\frac{-0.00495}{\sqrt{2\times0.5/101}}=-0.0498
\]
（书中用 $\sqrt{2/101}$ 得 $-0.035$；在 $\sigma^2=0.5$ 下正确分母是 $\sqrt{1/101}$，见问题记录 115）。无论用哪个，都不拒绝。

**这个例子的教训不是「组合检验错了」**。在 $\alpha=0.05$ 下，它确实控制了 Ⅰ 类错误；它只是把 90% 的权重给了第二阶段的 1 个观测，把 10% 给了第一阶段的 100 个观测。一个极端幸运的第二阶段观测足以翻盘。若把这种规则写进方案、并在看到数据后照做，形式上的 Ⅰ 类错误仍在 0.05，但结论的可信度已经远离「全部证据」。

### 交互演示：图 24.1　组合检验的「一票翻盘」

<script src="assets/ch24-data.js"></script>
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 24.1　Burman–Sonesson 极端例子：组合统计量与充分统计量</p>
    <p class="viz-sub">固定 $\hat\theta^{(1)}=-0.03$、$\hat\theta^{(2)}=2.5$，只改变第二阶段每臂样本量 $n_2$。组合检验用初始权重，Wald 检验用合并估计。教学重绘图，数值由公式计算，非原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f241-n2">第二阶段每臂样本量 $n_2$ <output id="f241-n2-out">1</output></label>
        <input type="range" id="f241-n2" min="1" max="30" step="1" value="1">
      </div>
    </div>
    <div id="f241-fig"></div>
    <div class="viz-readout prose" id="f241-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>组合检验 $\tilde Z_2$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>固定样本 Wald $Z$</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>1.645 临界值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f241-fig");
    if (!host || !window.Sequential || !window.CH24) return;
    var S = window.Sequential;
    var nIn = document.getElementById("f241-n2");
    var nOut = document.getElementById("f241-n2-out");
    var readout = document.getElementById("f241-readout");
    var w1 = Math.sqrt(0.1), w2 = Math.sqrt(0.9), z1 = -0.3, z2unit = 2.5;
    function combo(n2) { return w1 * z1 + w2 * z2unit * Math.sqrt(n2); }
    function naive(n2) {
      var th = (100 * (-0.03) + n2 * 2.5) / (100 + n2);
      return th / Math.sqrt(1 / (100 + n2));
    }
    function draw() {
      var n2 = +nIn.value;
      nOut.textContent = n2.toFixed(0);
      var cpts = [], npts = [];
      for (var n = 1; n <= 30; n++) {
        cpts.push([n, combo(n)]);
        npts.push([n, naive(n)]);
      }
      var chart = new S.Chart(host, {
        height: 330, xLabel: "n₂（每臂）", yLabel: "Z",
        xDomain: [0, 31], yDomain: [-1, 14], xTicks: 6, yTicks: 6,
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([0, 31], [-1, 14]).axes();
      chart.hline(1.645, { color: "var(--line-strong)", dash: "4 4" });
      chart.line(cpts, { color: "var(--series-1)", width: 2.6 });
      chart.line(npts, { color: "var(--series-2)", width: 2.6, dash: "6 4" });
      chart.vline(n2, { color: "var(--ink-3)", dash: "3 4" });
      chart.dots([[n2, combo(n2)]], { color: "var(--series-1)", r: 5 });
      chart.dots([[n2, naive(n2)]], { color: "var(--series-2)", r: 5 });
      var th = (100 * (-0.03) + n2 * 2.5) / (100 + n2);
      readout.innerHTML = "在 $n_2=" + n2 + "$ 处：组合统计量 $\\tilde Z_2=" + combo(n2).toFixed(3) +
        "$，Wald 统计量 $Z=" + naive(n2).toFixed(3) + "$，合并估计 $\\hat\\theta=" + th.toFixed(4) +
        "$。组合检验" + (combo(n2) >= 1.645 ? "拒绝" : "不拒绝") + "，Wald 检验" +
        (naive(n2) >= 1.645 ? "拒绝" : "不拒绝") + "。";
      if (window.renderMathInElement) {
        window.renderMathInElement(readout, { delimiters: [{ left: "$", right: "$", display: false }] });
      }
    }
    nIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>

**读图要点**：
- 在 $n_2=1$ 的竖线处，组合统计量已经越过 1.645，而 Wald 统计量仍在 0 附近。两条曲线的差距不是数值误差，而是权重结构造成的。
- 随着 $n_2$ 增大，Wald 统计量慢慢转正；但组合统计量也随 $\sqrt{n_2}$ 增长，且从更高的起点出发。两条曲线不会简单重合。
- 这张图只演示「一个极端规则」；它没有说所有 SSR 都这样。下一节的 50% 规则，就是给「增加样本量」加一个条件，排除最荒谬的区域。

### 24.2.2 双重检验

Burman & Sonesson 的建议不是禁用自适应，而是加一道闸：**双重检验（dual test）**。它要求 $H_0$ 同时被两个检验拒绝：

1. 预先指定的组合检验 (24.2)；
2. 把最终数据当作固定样本、非自适应设计做的水平 $\alpha$ Wald 检验。

在上面的例子里，组合检验拒绝，但固定样本分析给
\[
Z_{\rm fix}=-0.0498\quad(\text{书中 }-0.035),
\]
所以双重检验**不拒绝**。由于双重检验要求组合检验先拒绝，而组合检验的 Ⅰ 类错误是 $\alpha$，双重检验的 Ⅰ 类错误至多 $\alpha$——它是保守的。

**代价**：双重检验会损失功效，尤其是在真实效应存在、但期中估计偏低导致样本量增加的情形。它也不能修复「组合统计量不是充分统计量」的问题，只是把「最终数据本身也要像固定样本试验那样显著」作为额外要求。监管方后来并没有普遍要求双重检验；FDA 2019 指导文件接受组合检验作为 Ⅰ 类错误的控制机制（24.4 节）。

### 24.2.3 Chen–DeMets–Lan 的 50% 规则

Chen, DeMets & Lan (2004) 给出一个更精细的结果：在**只增加样本量**、且增加发生在条件功效至少 0.5 时，最终直接做固定样本 Wald 检验也不会膨胀 Ⅰ 类错误。

设原计划期中、最终信息为 $\mathcal I_1,\mathcal I_2$，期中估计 $\hat\theta_1$，对应 $Z^{(1)}$。看到 $\hat\theta_1$ 后把最终信息增到 $\mathcal I_2^*>\mathcal I_2$。第二阶段单独的 $Z^{(2)}$ 基于新增数据。组合检验用**原计划权重**
\[
w_1=\sqrt{\mathcal I_1/\mathcal I_2},\qquad
w_2=\sqrt{(\mathcal I_2-\mathcal I_1)/\mathcal I_2},
\]
拒绝当
\[
\sqrt{\mathcal I_1/\mathcal I_2}\,Z^{(1)}
+\sqrt{(\mathcal I_2-\mathcal I_1)/\mathcal I_2}\,Z^{(2)}
\ge \Phi^{-1}(1-\alpha).
\tag{24.3}
\]
注意权重仍用原计划的 $\mathcal I_2$，不是实际达到的 $\mathcal I_2^*$。这正是组合检验控制 Ⅰ 类错误的关键。

固定样本 Wald 检验则把最终数据当成一个固定样本设计，使用 MLE
\[
\hat\theta_{ML}=\frac{Z^{(1)}\sqrt{\mathcal I_1}+Z^{(2)}\sqrt{\mathcal I_2^*-\mathcal I_1}}{\mathcal I_2^*},
\]
拒绝当
\[
\hat\theta_{ML}\sqrt{\mathcal I_2^*}\ge\Phi^{-1}(1-\alpha).
\tag{24.4}
\]
给定 $Z^{(1)}=z_1$、$\hat\theta_1=z_1/\sqrt{\mathcal I_1}$，在 $\theta=\hat\theta_1$ 下、无自适应时的条件功效是
\[
CP_{\hat\theta_1}(z_1,\mathcal I_2)
=\Phi\left(
\frac{z_1\mathcal I_2/\sqrt{\mathcal I_1}
-\Phi^{-1}(1-\alpha)\sqrt{\mathcal I_2}}
{\sqrt{\mathcal I_2-\mathcal I_1}}
\right).
\tag{T24.2}
\]
它至少为 0.5，当且仅当
\[
z_1\ge \Phi^{-1}(1-\alpha)\sqrt{\mathcal I_1/\mathcal I_2}.
\tag{24.5}
\]
Chen–DeMets–Lan 证明：在这个条件下，若 (24.4) 成立，则 (24.3) 也成立。因此**Wald 检验拒绝的事件是组合检验拒绝事件的子集**；Wald 的 Ⅰ 类错误不超过组合检验的 $\alpha$。

**直觉**：50% 规则排除的是「期中结果很差、但硬要增加样本量去赌」的情形。若条件功效已经低于 0.5，增加样本量更像是在追逐噪声；此时固定样本 Wald 检验可能比组合检验更激进。规则把这种区域切掉，剩下的区域里 Wald 更保守。

**适用边界**：
- 只对**增加**样本量成立；减少样本量不在定理覆盖范围内。
- 两阶段、已知方差、正态或近似正态的典范分布；推广到其他模型需要额外论证。
- 条件功效按 $\hat\theta_1$ 计算，不是按真实 $\theta$ 计算；它本身是随机的。
- 50% 规则是充分条件，不是必要条件；满足它不意味着设计高效。

### 交互演示：图 24.2　条件功效与 50% 规则

<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 24.2　条件功效随 $z_1$ 与 $n_2$ 的变化</p>
    <p class="viz-sub">以 24.2.4 的例子为参数：每臂 $n_1=42$、$\sigma^2=100$、$\alpha=0.025$。曲线为 $CP_{\hat\theta_1}(z_1,n_2)$，把期中估计 $\hat\theta_1=z_1\sqrt{2\sigma^2/n_1}$ 当作真值；滑动条改变第二阶段每臂样本量 $n_2$。数据为公式计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f242-m2">第二阶段每臂样本量 $n_2$ <output id="f242-m2-out">42</output></label>
        <input type="range" id="f242-m2" min="42" max="150" step="1" value="42">
      </div>
    </div>
    <div id="f242-fig"></div>
    <div class="viz-readout prose" id="f242-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$CP_{\hat\theta_1}$</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>0.5 / 0.8</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>50% 阈值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f242-fig");
    if (!host || !window.Sequential || !window.CH24) return;
    var S = window.Sequential;
    var mIn = document.getElementById("f242-m2");
    var mOut = document.getElementById("f242-m2-out");
    var readout = document.getElementById("f242-readout");
    var n1 = 42, s2 = 100, za = S.qnorm(0.975), zEx = 1.466424;
    function cp(z1, n2) {
      return S.pnorm(z1 * Math.sqrt(n1 / n2) + z1 * Math.sqrt(n2 / n1) -
        za * Math.sqrt((n1 + n2) / n2));
    }
    function draw() {
      var n2 = +mIn.value;
      mOut.textContent = n2.toFixed(0);
      var pts = [];
      for (var i = 0; i <= 240; i++) {
        var z1 = -1 + 4.5 * i / 240;
        pts.push([z1, cp(z1, n2)]);
      }
      var chart = new S.Chart(host, {
        height: 330, xLabel: "z₁", yLabel: "条件功效",
        xDomain: [-1, 3.5], yDomain: [0, 1], xTicks: 5, yTicks: 5,
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([-1, 3.5], [0, 1]).axes();
      chart.hline(0.5, { color: "var(--line-strong)", dash: "4 4" });
      chart.hline(0.8, { color: "var(--line-strong)", dash: "2 4" });
      chart.line(pts, { color: "var(--series-1)", width: 2.6 });
      var zth = za * Math.sqrt(n1 / (n1 + n2));
      chart.vline(zth, { color: "var(--series-2)", dash: "4 4" });
      chart.vline(1.466, { color: "var(--ink-3)", dash: "3 4" });
      chart.dots([[zEx, cp(zEx, n2)]], { color: "var(--series-1)", r: 5 });
      var cpEx = cp(zEx, n2);
      readout.innerHTML = "在示例 $z_1=1.466$ 处，$CP=" + cpEx.toFixed(4) +
        "$；50% 阈值 $z_1\\ge " + zth.toFixed(4) + "$，示例" +
        (zEx >= zth ? "满足" : "不满足") + "。当前 $n_2=" + n2 +
        "$。曲线整体随 $n_2$ 增大而上移；但注意 $\\hat\\theta_1$ 本身也随 $z_1$ 变，这不是真实功效曲线。";
      if (window.renderMathInElement) {
        window.renderMathInElement(readout, { delimiters: [{ left: "$", right: "$", display: false }] });
      }
    }
    mIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>

**读图要点**：
- 曲线随 $z_1$ 上升，因为 $\hat\theta_1$ 也随 $z_1$ 上升；这不是「固定真实效应下增加样本量」的功效曲线。
- 50% 阈值在 $n_2=42$ 时是 $z_1=1.386$，示例的 1.466 在阈值右侧，所以条件功效 0.564 略高于 0.5。
- 把 $n_2$ 调大，整条曲线上移，50% 阈值左移（条件变松）；这正是「增加样本量提高条件功效，但当前估计的可靠性没有变」的直观图像。

### 24.2.4 完整例子：增加 50% 样本量

取 $\alpha=0.025$、$\sigma^2=100$、$\delta=5$、功效 0.9，得每臂 $n_f=84.06$，取 84；总样本 168。期中在每臂 $n_1=42$ 例后进行，观察到
\[
\hat\theta_1=3.2,\qquad
z_1=\frac{3.2}{\sqrt{2\times100/42}}=1.4664.
\]
在 $\theta=\hat\theta_1=3.2$ 下，按原计划每臂再 42 例，条件功效
\[
CP=\Phi\left(1.4664+3.2\sqrt{\frac{42}{200}}
-1.96\sqrt{2}\right)=\Phi(0.1609)=0.5639.
\tag{T24.3}
\]
（这里 $n_1=n_2=42$ 是每臂；不要和 24.5 节的总样本 $m_1,m_2$ 混用。）

| 情形 | 第二阶段每臂 $n_2$ | $\hat\theta^{(2)}$ | 合并估计 | Wald $Z$ | 组合 $Z$ | 判定 |
|---|---:|---:|---:|---:|---:|---|
| 1：不变 | 42 | 2.7 | 2.950 | 1.912 | 1.912 | 不拒绝 |
| 2：增加 50% | 63 | 2.7 | 2.900 | 2.101 | 2.108 | 拒绝 |

情形 1 没有自适应，组合统计量与 Wald 完全一致。情形 2 中，MLE 是
\[
\hat\theta_{ML}=\frac{42(3.2)+63(2.7)}{105}=2.9,
\]
Wald
\[
Z_{ML}=2.9/\sqrt{2\times100/105}=2.101,
\]
第二阶段单独
\[
Z^{(2)}=2.7/\sqrt{2\times100/63}=1.515,
\]
组合
\[
\tilde Z_2=(1.466+1.515)/\sqrt2=2.108.
\]
两者都拒绝，符合 Chen–DeMets–Lan 的结论。50% 条件的阈值是
\[
1.96\sqrt{42/84}=1.386<1.466,
\]
所以这次增加是允许的。

**但组合检验与 Wald 并非永远同向**。书中指出，当 $\hat\theta^{(2)}=2.35$ 时，组合 $Z=1.970$，Wald $Z=1.949$：组合拒绝，Wald 不拒绝。两种统计量的权重结构不同：组合检验把计划权重固定为各 $1/\sqrt2$，实际样本量增加到 63 后，Wald 把更多权重移给第二阶段；这个窗口里 $z_1>z^{(2)}$，组合给第一阶段的相对权重更大，所以略高。差异只有约 0.02，不能概括为「组合检验更激进」；换一组数据，方向可能相反。若方案预先指定组合检验，这种拒绝是合法的；若事后改选更宽松的那个，Ⅰ 类错误就不再受控。

**这个例子也说明「条件功效 0.564」不等于「真实功效 0.564」**。它只是把 $\hat\theta_1=3.2$ 当成真值后的条件计算；真实 $\theta$ 若低于 3.2，实际功效会更低。第 11 讲已经反复强调过这一点。

---

## 24.3 含样本量重新评估的设计效率

### 24.3.1 低效的例子

SSR 的目标通常是「用尽可能小的样本量达到期望功效」。但一个看起来合理的规则——「把期中估计 $\hat\theta_1$ 代入样本量公式，使条件功效达到 $1-\beta$」——并不保证整体高效。

Jennison & Turnbull (2006c) 把 Shen & Fisher (1999) 形式的 10 阶段自适应设计与 5 次、10 次分析的 GST 比较：两者功效曲线相近，GST 在最大效应处甚至略高，但 GST 的期望样本量低 15%–20%。原因不是组合检验本身，而是**样本量规则**：它在 $\hat\theta_1$ 上追求固定条件功效，而 $\hat\theta_1$ 的波动很大；当 $\hat\theta_1$ 偏低时，规则会大幅增加样本量，哪怕总体证据并不支持这么做。

**关键区别**：
- GST 用「停止边界」决定是否继续；如果期中结果差，直接停，不进入第二阶段。
- 固定条件功效的 SSR 在期中结果差时反而增加样本量，试图把功效「买」回来；这会把资源投到最不确定的区域。
- 组合检验只保证 Ⅰ 类错误，不保证样本量规则的经济性。

### 24.3.2 高效的自适应设计

要谈「最优」，先把设计类说清楚。若在每个分析点都允许因有效性或无效性停止，并且在第 1 到第 $K-1$ 次分析都允许重新评估未来样本量，这就是 $K$ 阶段 **Schmitz (1993) 设计**。如果不允许改变组规模，就得到标准的 $K$ 次分析 GST。因此
\[
\text{GST}_K\;\subset\;\text{SSR 自适应设计}_K.
\]
在给定 Ⅰ/Ⅱ 类错误与最优性准则下，最优的 SSR 设计不可能比最优 GST 差。

那么从 GST 换到 SSR 能多赚多少？第 12 讲表 12.5 的比较给出：在精心选择的 GST 上加入自适应样本量重估，平均样本量大约只减少**固定样本量的 1%**。这不是说 SSR 完全没用，而是说：**大部分收益已经被更简单的 GST 拿到了**。

**最优规则长什么样？** Jennison & Turnbull (2006a) 把问题写成 Bayes 序贯决策：继续试验时，下一组规模在「额外观测的成本」与「条件错误概率的下降」之间平衡，并对 $\theta$ 的后验分布积分。结果是：
- 当前估计 $\hat\theta_k$ 位于继续域**中部**时，未来组规模最大；
- $\hat\theta_k$ 靠近上边界或下边界时，未来组规模最小。

这与「固定条件功效」规则相反。后者在 $\hat\theta_k$ 减小时持续增加样本量；前者承认 $\hat\theta_k$ 的不确定性，不会把估计值当真值，因此组规模变化更温和。

**灵活设计也逃不掉这个上界**：即便 SSR 规则没有预先写死，监查委员会在实际中总归按某个规则行事；把所有可能情形列出来，就得到一条（可能带随机化的）SSR 规则。因此，对给定的最优性准则与最大样本量约束，灵活设计也不可能超过最优 Schmitz 设计。SSR 相对 GST 的收益，本质上就是 Schmitz 设计相对 GST 的有限收益。

---

## 24.4 监管方怎么看

### 24.4.1 FDA：接受组合检验，但担心信息泄露

FDA 2019 年《药物和生物制品临床试验自适应设计指南》（FDA, 2019a, §V.B）明确承认非盲 SSR 的价值：

> 「与成组序贯试验类似，基于期中比较结果进行样本量调整的设计可以在一系列合理效应量下提供充足的检验效能，因此有助于确保当真实治疗效应低于假设值但仍具有临床意义时，试验维持充足的检验效能。」

但它同时警告：若试验结束时仍在常规 0.025 水平做假设检验，Ⅰ 类错误可能「增加一倍以上」（Proschan & Hunsberger, 1995）。因此必须用预先指定的组合检验、条件错误函数等方法控制 Ⅰ 类错误。

FDA 还专门提出**信息泄露**问题：

> 「样本量修改规则通常基于维持试验结束时达到统计显著治疗效应的条件概率……了解适应规则和自适应选取的样本量，可以相当直接地反推出治疗效应的期中估计。因此，应采取额外措施限制知悉这些详细信息的人员范围。」

这句话很重要：即使 Ⅰ 类错误控制得完美，只要样本量能反推出期中估计，试验的完整性仍然受损。解决办法不是统计方法，而是操作层面的盲态与权限管理。

### 24.4.2 EMA：更谨慎，但不禁止

EMA 的《自适应设计思考文件》（CHMP, 2007, §4.2）态度明显更保守：

> 「一般而言，不推荐对正在进行的 Ⅲ 期试验的设计进行更改，尽管在自适应设计中这类更改可在完全控制 Ⅰ 类错误的前提下引入。」

它进一步说：

> 「在正在进行的试验中重新评估样本量这一选项不应被视为周密规划的替代品。特定治疗效应大小的重要性应在试验规划阶段讨论，而不应推迟到期中结果已经可得时再考虑。」

但文件也留了口子：如果能充分论证「所需样本量的不确定性不是早期研究不充分的指标」，基于正在进行的试验结果做 SSR 是可以接受的；前提是 Ⅰ 类错误控制方法预先指定。文件还提醒：如果需要进行不止一次 SSR，说明试验条件可能在波动，监管会提高警惕。

### 24.4.3 监管实践的底线

综合 FDA、EMA 与作者在第 23 章的讨论，可以得到三条底线：

1. **组合检验或条件错误函数预先写进方案**；不能看了数据再选方法。
2. **样本量规则与权重分开**：权重按初始计划固定，样本量可以依赖第一阶段数据，但不能依赖第二阶段尚未观测的数据。
3. **信息泄露要管**：谁可以看到期中估计、谁可以决定样本量，必须有操作规范；统计控制不能替代盲态管理。

监管方并没有普遍要求双重检验或 50% 规则。它们接受组合检验作为 Ⅰ 类错误的控制机制；双重检验与 50% 规则是额外的保守性选择，不是通行门槛。

---

## 24.5 Mehta–Pocock 的希望区设计

### 24.5.1 三个区域

Mehta & Pocock (2011) 把「期中估计」分成三段，只在中间一段增加样本量：

- **不利区（unfavorable）**：条件功效低于下界，按原计划继续到 $n_t$；
- **希望区（promising）**：位于下界与 $1-\beta$ 之间，增加最终样本量，使条件功效达到 $1-\beta$；
- **有利区（favorable）**：条件功效 $\ge1-\beta$，按原计划继续到 $n_t$。

下界有两个版本：Chen–DeMets–Lan 版本用 $0.5$；Mehta–Pocock 在本例采用 Gao–Ware–Mehta 的扩展下界 $0.365$（见下）。这里 $n_t$ 是初始目标总样本量，条件功效按 $\theta=\hat\theta_1$ 计算。在 $0.5$ 版本中，Chen–DeMets–Lan 的结果直接保证增加样本量不膨胀 Ⅰ 类错误；扩展到 $0.365$ 时，保守性来自条件 Ⅰ 类错误随样本量增加而下降（24.5.1 末）。

书中的精神分裂症例子（Mehta & Pocock, 2011, §4.1）：

- 主要终点是阴性症状量表从基线到第 26 周的改善；
- $\sigma=7.5$ 已知；
- 单侧 $\alpha=0.025$，$\delta=2$，功效 0.8；
- 由 (24.1) 得总样本
\[
n_t=\frac{4\sigma^2\{\Phi^{-1}(0.975)+\Phi^{-1}(0.8)\}^2}{\delta^2}
=\frac{4(7.5)^2(1.96+0.84)^2}{4}=442.
\]
每臂 221 例。

期中在总共 $m_1=208$ 例（每臂 104）时进行；原计划第二阶段 $m_{2,0}=n_t-m_1=234$ 例。最终总样本量上限设为
\[
n_{\max}=884=2n_t,
\]
所以第二阶段最多 $m_2^*=884-208=676$ 例。**书中这里印成 $n_{\max}=844$、「原值 422 的两倍」，是两处笔误；$m_2^*=676$ 与表 24.1 都只在 884 下自洽。**（问题记录 113。）

给定 $z_1$ 与第二阶段总样本 $m_2$，最终固定样本检验的条件功效为
\[
CP_{\hat\theta_1}(z_1,m_2)
=\Phi\left(
z_1\sqrt{\frac{m_1}{m_2}}
+\hat\theta_1\sqrt{\frac{m_2}{4\sigma^2}}
-z_\alpha\sqrt{\frac{m_1+m_2}{m_2}}
\right),
\tag{T24.4}
\]
其中 $\hat\theta_1=z_1\sqrt{4\sigma^2/m_1}$。代入后也可写成只含 $z_1,m_2$ 的形式：
\[
CP=\Phi\left(
z_1\left(\sqrt{\frac{m_1}{m_2}}+\sqrt{\frac{m_2}{m_1}}\right)
-z_\alpha\sqrt{\frac{m_1+m_2}{m_2}}
\right).
\tag{T24.5}
\]
注意 $m_1,m_2$ 是**总样本**，所以方差项是 $4\sigma^2/m$，不是 24.2 节的 $2\sigma^2/n$。

**边界**：
- 有利区下界 $Z_U$：令 $CP_{\hat\theta_1}(z_1,m_{2,0})=1-\beta$，得 $Z_U=1.765$；
- 希望区上段：对 $z_1<Z_U$，解 $CP_{\hat\theta_1}(z_1,m_2)=1-\beta$ 得 $m_2(z_1)$，直到 $m_2=m_2^*=676$；
- 希望区下段：$m_2=m_2^*$，继续向下延伸，直到原计划条件功效降到 0.365；
- 下界 $Z_L$：$CP_{\hat\theta_1}(z_1,m_{2,0})=0.365$，得 $Z_L=1.172$。

表 24.1 给出三个刻度：

| 刻度 | 下界（Gao–Ware–Mehta） | 下界（Chen–DeMets–Lan） | 上界 |
|---|---:|---:|---:|
| 条件功效 | 0.365 | 0.5 | 0.8 |
| $z_1$ | 1.172 | 1.345 | 1.765 |
| $\hat\theta_1$ | 1.219 | 1.398 | 1.835 |

**为什么下界可以低到 0.365？** 因为 $n_{\max}=884$ 的上限让「增加样本量」的边际收益递减；Gao, Ware & Mehta (2008) 证明，在这个上限下，把希望区扩展到条件功效 0.365 仍能保守控制 Ⅰ 类错误。0.365 不是随便选的，而是由上限与 Ⅰ 类错误约束共同决定。

**为什么整个设计是保守的？** 在有利区与不利区，最终检验与初始固定样本设计完全相同；在希望区，样本量增加，固定样本检验的**条件** Ⅰ 类错误（在 $\theta=0$ 下）下降。因此总 Ⅰ 类错误不超过初始设计的 0.025。这是「用条件错误率换样本量」的典型构造。

### 交互演示：图 24.3　希望区与 JT 的样本量规则

<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 24.3　希望区设计与 JT 设计的样本量规则</p>
    <p class="viz-sub">横轴为 $\hat\theta_1$，纵轴为最终总样本量 $N=208+m_2$。数据由公式数值计算；JT 的收益函数按「超过管线的新增样本」计成本（见 24.5.2 与问题记录 116）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f243-th">期中估计 $\hat\theta_1$ <output id="f243-th-out">1.60</output></label>
        <input type="range" id="f243-th" min="-0.5" max="3" step="0.01" value="1.6">
      </div>
    </div>
    <div id="f243-fig"></div>
    <div class="viz-readout prose" id="f243-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>希望区设计</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>JT 设计</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>442 / 884</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f243-fig");
    if (!host || !window.Sequential || !window.CH24) return;
    var S = window.Sequential;
    var tIn = document.getElementById("f243-th");
    var tOut = document.getElementById("f243-th-out");
    var readout = document.getElementById("f243-readout");
    var dat = window.CH24.rule;
    function interp(xs, ys, x) {
      if (x <= xs[0]) return ys[0];
      if (x >= xs[xs.length - 1]) return ys[ys.length - 1];
      for (var i = 1; i < xs.length; i++) {
        if (xs[i] >= x) {
          var t = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
          return ys[i - 1] + t * (ys[i] - ys[i - 1]);
        }
      }
      return ys[ys.length - 1];
    }
    function draw() {
      var th = +tIn.value;
      tOut.textContent = th.toFixed(2);
      var nmp = interp(dat.thetaHat, dat.Nmp, th);
      var njt = interp(dat.thetaHat, dat.Njt, th);
      var chart = new S.Chart(host, {
        height: 340, xLabel: "θ̂₁", yLabel: "最终总样本量 N",
        xDomain: [-0.5, 3], yDomain: [400, 900], xTicks: 7, yTicks: 6,
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([-0.5, 3], [400, 900]).axes();
      chart.rect(-0.5, 400, window.CH24.zone.zL * Math.sqrt(225 / 208) - (-0.5), 500,
        { color: "var(--series-2)", opacity: 0.05 });
      chart.rect(window.CH24.zone.zL * Math.sqrt(225 / 208), 400,
        (window.CH24.zone.zU - window.CH24.zone.zL) * Math.sqrt(225 / 208), 500,
        { color: "var(--series-1)", opacity: 0.08 });
      chart.hline(442, { color: "var(--line-strong)", dash: "4 4" });
      chart.hline(884, { color: "var(--line-strong)", dash: "2 4" });
      chart.line(dat.thetaHat.map(function (x, i) { return [x, dat.Nmp[i]]; }),
        { color: "var(--series-1)", width: 2.8 });
      chart.line(dat.thetaHat.map(function (x, i) { return [x, dat.Njt[i]]; }),
        { color: "var(--series-2)", width: 2.8, dash: "6 4" });
      chart.vline(th, { color: "var(--ink-3)", dash: "3 4" });
      chart.dots([[th, nmp]], { color: "var(--series-1)", r: 5 });
      chart.dots([[th, njt]], { color: "var(--series-2)", r: 5 });
      var zone = th < window.CH24.zone.zL * Math.sqrt(225 / 208) ? "不利区" :
        (th < window.CH24.zone.zU * Math.sqrt(225 / 208) ? "希望区" : "有利区");
      readout.innerHTML = "在 $\\hat\\theta_1=" + th.toFixed(2) + "$ 处：希望区设计 $N=" + nmp.toFixed(0) +
        "$，JT 设计 $N=" + njt.toFixed(0) + "$；当前位于" + zone +
        "。希望区设计在 $\\hat\\theta_1\\approx1.22$ 到 $1.84$ 之间增加样本量，JT 一直增加到约 $0.40$，但在更低处回落到 416。";
      if (window.renderMathInElement) {
        window.renderMathInElement(readout, { delimiters: [{ left: "$", right: "$", display: false }] });
      }
    }
    tIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>

**读图要点**：
- 希望区设计在 $\hat\theta_1$ 从约 1.22 到 1.84 的区间内增加样本量；在 1.35 附近，所需 $N$ 已接近 824，接近 884 的上限。再往左，设计宁可回到 442，也不愿把样本量顶到上限去追逐一个很低的估计。
- JT 设计增加样本量的区间更宽，一直延伸到 $\hat\theta_1\approx0.40$；它在低估计处用中等幅度的增加（约 500–580）替代「要么 442、要么 884」的极端选择。
- 两条规则的最大样本量差别很大：希望区设计可到 884，JT 在本例中约 590。**同样的总体功效，不等于同样的样本量分布。**

### 24.5.2 运行特性与 JT 设计

Mehta–Pocock 设计在 $\theta=1.6$ 处把功效从初始设计的 0.611 提高到 0.657；0.8 的功效点从 $\theta=2.0$ 移到约 1.91。代价是期望样本量上升。书图 24.2 的右面板显示，在 $\theta\in[0.8,2.0]$ 这个研究者最关心的区间，希望区设计的 $E_\theta(N)$ 高于固定 $N=442$ 的设计。

Jennison & Turnbull (2015) 给出两个对照：

- **固定 $N=490$**：功效曲线与希望区设计几乎相同；在 $\theta=1.6$ 处功效约 0.656，0.8 功效点在 1.90 左右。设计简单得多。
- **两阶段 GST**：最大样本 514；期中在 208 个应答后；若 $0.12<Z_1<2.54$ 继续，最终 $Z_2\ge2.00$ 拒绝；$\alpha=0.025$，$\theta=1.9$ 时功效 0.8。它不使用期中时已入组但尚未应答的 208 名「管线」患者的数据；若这些患者计入总样本量，GST 在期中停止时的 $N$ 仍按 416 计，继续时按 514 计。尽管有这种「浪费」，GST 在几乎所有 $\theta$ 处的 $E_\theta(N)$ 都低于希望区设计。

**为什么希望区设计的 $E(N)$ 偏高？**
- 样本量规则对 $\hat\theta_1$ 非常敏感：在希望区上段，$\hat\theta_1$ 的小幅下降就能把 $N$ 从 442 推到 884。
- 条件功效把第一阶段数据用了两次：$\hat\theta_1$ 既决定是否进入希望区，又作为真值进入功效计算。Glimm (2012) 说，这只是一个「不稳定的估计」。
- Chen–DeMets–Lan 的保守性有影响，但不是主因；主因是规则形状。
- 样本量的变异性本身也是缺点：你必须为 $N=884$ 的可能性做预算与供应计划，即使它发生的概率不大。

#### JT 设计：把「收益」写成一个可优化的函数

Jennison & Turnbull 保留 $n_t=442$、$m_1=208$，但把第二阶段样本量 $m_2$ 的选择写成一个逐点优化问题。最终检验仍是组合检验
\[
w_1z_1+w_2z_2\ge\Phi^{-1}(0.975),
\qquad
w_1=\sqrt{208/442},\quad w_2=\sqrt{234/442}.
\]
当 $m_2=234$ 时，这退化为固定 442 的检验；当 $m_2\ne234$ 时，它仍保持初始设计的条件 Ⅰ 类错误。与希望区设计不同，这里不要求最终检验是固定样本 Wald，因此避免了 Chen–DeMets–Lan 的保守性。

对关心的效应 $\theta^*=1.6$，定义收益
\[
Gain(z_1,m_2)=CP_{\theta^*}(z_1,m_2)-\gamma\,\frac{m_2-208}{4\sigma^2},
\qquad 208\le m_2\le676.
\tag{24.7'}
\]
其中
\[
CP_{\theta^*}(z_1,m_2)
=\Phi\left(
\frac{w_1z_1+\theta^*w_2\sqrt{m_2/(4\sigma^2)}-z_\alpha}{w_2}
\right).
\tag{T24.6}
\]
**关于收益函数单位的说明**：原书 (24.7) 写 $Gain=CP-\gamma m_2$，$\gamma=0.2449$。若直接把 $m_2$ 以人数代入，$\gamma m_2$ 的量级是 50–160，而 $CP$ 只有 0–1，不可能是书图 24.4 的 0.35–0.75。本讲把成本写成对**超过管线 208 人的新增样本**收费，并以 $4\sigma^2=225$ 名受试者为一个信息单位，于是每单位收费 $\gamma=0.2449$。常数平移不改变最优 $m_2$；若按 $CP-\gamma m_2/(4\sigma^2)$ 计算，曲线整体低 $0.226$，规则完全相同。这是为对齐书图纵轴采用的复现口径，原书未逐字明写；见问题记录 116。

逐点最大化 (24.7') 得到 JT 规则。书中的关键数字：
- $\gamma=0.2449$ 时，$\theta=1.6$ 处功效 0.658，与 Mehta–Pocock 设计匹配；
- 最优 $m_2$ 在 $\hat\theta_1=0.396$ 处不连续：从 $m_2=311$ 跳到最小值 208；
- JT 的最大样本量远小于 884；在本讲复算中约为 590；
- 在所有 $\theta$ 上，JT 的 $E_\theta(N)$ 都低于希望区设计，在 $\theta>1$ 时优势更明显。

**为什么逐点最大化能给出全局最优？** 设 $\tilde m_2(z_1)$ 是任意规则。在 $\theta^*$ 处的无条件功效是
\[
\Pr_{\theta^*}\{\text{拒绝}\}
=\int CP_{\theta^*}(z_1,\tilde m_2(z_1))f_{\theta^*}(z_1)\,dz_1,
\]
而
\[
\Pr_{\theta^*}\{\text{拒绝}\}-\gamma E_{\theta^*}(N-208)
=\int\{CP_{\theta^*}(z_1,\tilde m_2(z_1))-\gamma(\tilde m_2(z_1)-208)\}f_{\theta^*}(z_1)\,dz_1.
\tag{24.8'}
\]
如果对每个 $z_1$ 都选了使花括号最大的 $m_2$，那么整个积分也最大。因此，在所有于 $\theta^*$ 处达到相同功效的规则中，JT 规则使 $E_{\theta^*}(N-208)$ 最小；由于 $E(N-208)=E(N)-208$，这也等价于使 $E_{\theta^*}(N)$ 最小。Pilz, Kieser & Kunzmann (2020) 指出逆命题也成立：这是变分法问题，Euler–Lagrange 方程的解等价于逐点最大化条件目标。

**$\hat\theta_1=0.396$ 的跳变**：在这个点，收益函数在 $m_2=208$ 处的导数为零；当 $\hat\theta_1$ 继续下降时，最大值从 $m_2=311$ 跳到 208。直观上，低于这个估计，继续增加样本量已经不能把条件功效提高到值得付费的水平，不如回到最小值（容纳管线患者）。

### 交互演示：图 24.4　功效与期望样本量

<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 24.4　希望区、固定样本与 JT 的运行特性</p>
    <p class="viz-sub">精确正态积分，不是模拟。固定 442 与固定 490 为水平线；希望区与 JT 的曲线由本讲 R 脚本按各自规则积分得到。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f244-metric">显示指标</label>
        <select id="f244-metric">
          <option value="power">功效</option>
          <option value="en">期望样本量 E(N)</option>
        </select>
      </div>
    </div>
    <div id="f244-fig"></div>
    <div class="viz-readout prose" id="f244-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>固定 442</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>固定 490</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>希望区</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>JT</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f244-fig");
    if (!host || !window.Sequential || !window.CH24) return;
    var S = window.Sequential;
    var sel = document.getElementById("f244-metric");
    var readout = document.getElementById("f244-readout");
    var c = window.CH24.curves;
    function interp(xs, ys, x) {
      if (x <= xs[0]) return ys[0];
      if (x >= xs[xs.length - 1]) return ys[ys.length - 1];
      for (var i = 1; i < xs.length; i++) {
        if (xs[i] >= x) {
          var t = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
          return ys[i - 1] + t * (ys[i] - ys[i - 1]);
        }
      }
      return ys[ys.length - 1];
    }
    function draw() {
      var metric = sel.value;
      var isPower = metric === "power";
      var chart = new S.Chart(host, {
        height: 340, xLabel: "θ", yLabel: isPower ? "功效" : "Eθ(N)",
        xDomain: [-1, 4], yDomain: isPower ? [0, 1] : [400, 520],
        xTicks: 5, yTicks: 5,
        yFormat: function (v) { return isPower ? v.toFixed(1) : v.toFixed(0); }
      });
      chart.setScales([-1, 4], isPower ? [0, 1] : [400, 520]).axes();
      if (isPower) {
        chart.line(c.theta.map(function (x, i) { return [x, c.power442[i]]; }), { color: "var(--series-1)", width: 2.2 });
        chart.line(c.theta.map(function (x, i) { return [x, c.power490[i]]; }), { color: "var(--series-2)", width: 2.2, dash: "6 4" });
        chart.line(c.theta.map(function (x, i) { return [x, c.powerMP[i]]; }), { color: "var(--series-3)", width: 2.6 });
        chart.line(c.theta.map(function (x, i) { return [x, c.powerJT[i]]; }), { color: "var(--series-4)", width: 2.6, dash: "3 4" });
      } else {
        chart.hline(442, { color: "var(--series-1)", dash: "4 4" });
        chart.hline(490, { color: "var(--series-2)", dash: "6 4" });
        chart.line(c.theta.map(function (x, i) { return [x, c.enMP[i]]; }), { color: "var(--series-3)", width: 2.6 });
        chart.line(c.theta.map(function (x, i) { return [x, c.enJT[i]]; }), { color: "var(--series-4)", width: 2.6, dash: "3 4" });
      }
      chart.vline(1.6, { color: "var(--ink-3)", dash: "3 4" });
      chart.vline(1.9, { color: "var(--ink-3)", dash: "3 4" });
      var p16 = isPower ? [c.power442, c.power490, c.powerMP, c.powerJT].map(function (a) { return interp(c.theta, a, 1.6); }) : null;
      var p19 = isPower ? [c.power442, c.power490, c.powerMP, c.powerJT].map(function (a) { return interp(c.theta, a, 1.9); }) : null;
      if (isPower) {
        readout.innerHTML = "在 $\\theta=1.6$：固定 442 为 " + p16[0].toFixed(3) + "，固定 490 为 " + p16[1].toFixed(3) +
          "，希望区为 " + p16[2].toFixed(3) + "，JT 为 " + p16[3].toFixed(3) +
          "。在 $\\theta=1.9$：分别为 " + p19[0].toFixed(3) + "、" + p19[1].toFixed(3) + "、" + p19[2].toFixed(3) + "、" + p19[3].toFixed(3) + "。";
      } else {
        var e16 = [442, 490, interp(c.theta, c.enMP, 1.6), interp(c.theta, c.enJT, 1.6)];
        var e19 = [442, 490, interp(c.theta, c.enMP, 1.9), interp(c.theta, c.enJT, 1.9)];
        readout.innerHTML = "在 $\\theta=1.6$：固定 442 与 490 分别为 442、490，希望区为 " + e16[2].toFixed(0) +
          "，JT 为 " + e16[3].toFixed(0) + "。在 $\\theta=1.9$：希望区为 " + e19[2].toFixed(0) +
          "，JT 为 " + e19[3].toFixed(0) + "。JT 在全部 $\\theta$ 上都低于希望区设计。";
      }
      if (window.renderMathInElement) {
        window.renderMathInElement(readout, { delimiters: [{ left: "$", right: "$", display: false }] });
      }
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>

**读图要点**：
- 功效视图：希望区与 JT 的功效曲线几乎重合；固定 490 也与它们非常接近。为了这一点功效提升，希望区付出了更高的 $E(N)$。
- 切到期望样本量视图：固定 442/490 是水平线；希望区在 $\theta\in[0.8,2.0]$ 明显高于 442，且在最优点附近可超过 490；JT 在所有 $\theta$ 上都低于希望区。
- 两条竖线标出 $\theta=1.6$（设计目标）与 $\theta=1.9$（希望区达到 0.8 功效的位置）。注意 $\theta=1.6$ 处希望区功效 0.657，而固定 490 是 0.656：功效几乎一样，设计复杂度却差很多。

### 交互演示：图 24.5　JT 收益函数为什么是单峰的

<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 24.5　JT 设计的收益函数 $Gain(z_1,m_2)$</p>
    <p class="viz-sub">五条曲线对应五个期中 $z_1$；圆点为该曲线的最优 $m_2$。纵轴按新增信息单位缩放：每 $4\sigma^2=225$ 名新增受试者收费 $\gamma=0.2449$，与图 24.4 的规则一致。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f245-z">期中统计量 $z_1$</label>
        <select id="f245-z">
          <option value="1.15">1.15（θ̂₁≈1.20）</option>
          <option value="1.35">1.35（θ̂₁≈1.40）</option>
          <option value="1.54" selected>1.54（θ̂₁≈1.60）</option>
          <option value="1.73">1.73（θ̂₁≈1.80）</option>
          <option value="1.92">1.92（θ̂₁≈2.00）</option>
        </select>
      </div>
    </div>
    <div id="f245-fig"></div>
    <div class="viz-readout prose" id="f245-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>收益曲线（选中加粗）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>最优 $m_2$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f245-fig");
    if (!host || !window.Sequential || !window.CH24) return;
    var S = window.Sequential;
    var sel = document.getElementById("f245-z");
    var readout = document.getElementById("f245-readout");
    var m1 = 208, nt = 442, s2 = 56.25, za = S.qnorm(0.975);
    var w1 = Math.sqrt(m1 / nt), w2 = Math.sqrt((nt - m1) / nt);
    var gamma = 0.2449 / (4 * s2);
    function cpStar(z1, m2) {
      return S.pnorm((w1 * z1 + 1.6 * Math.sqrt(m2 / (4 * s2)) * w2 - za) / w2);
    }
    function gain(z1, m2) { return cpStar(z1, m2) - gamma * (m2 - 208); }
    function bestM2(z1) {
      var best = -1e9, bm = 208;
      for (var m = 208; m <= 676; m++) {
        var g = gain(z1, m);
        if (g > best) { best = g; bm = m; }
      }
      return { m2: bm, gain: best };
    }
    function interp(xs, ys, x) {
      if (x <= xs[0]) return ys[0];
      if (x >= xs[xs.length - 1]) return ys[ys.length - 1];
      for (var i = 1; i < xs.length; i++) {
        if (xs[i] >= x) {
          var t = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
          return ys[i - 1] + t * (ys[i] - ys[i - 1]);
        }
      }
      return ys[ys.length - 1];
    }
    function draw() {
      var zsel = +sel.value;
      var vals = [1.15, 1.35, 1.54, 1.73, 1.92];
      var colors = ["var(--series-5)", "var(--series-4)", "var(--series-3)", "var(--series-2)", "var(--series-1)"];
      var chart = new S.Chart(host, {
        height: 340, xLabel: "m₂（第二阶段总样本）", yLabel: "Gain",
        xDomain: [200, 700], yDomain: [0.35, 0.8], xTicks: 5, yTicks: 5,
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([200, 700], [0.35, 0.8]).axes();
      for (var k = 0; k < vals.length; k++) {
        var z = vals[k], pts = [];
        for (var m = 208; m <= 676; m += 4) pts.push([m, gain(z, m)]);
        var isCur = Math.abs(z - zsel) < 1e-9;
        chart.line(pts, { color: colors[k], width: isCur ? 3.2 : 1.4, opacity: isCur ? 1 : 0.38 });
        var b = bestM2(z);
        chart.dots([[b.m2, b.gain]], { color: colors[k], r: isCur ? 5.5 : 3.5 });
      }
      var b = bestM2(zsel);
      chart.vline(b.m2, { color: "var(--series-2)", dash: "4 4" });
      var thetaHat = zsel * Math.sqrt(4 * s2 / m1);
      var mpN = interp(window.CH24.rule.thetaHat, window.CH24.rule.Nmp, thetaHat);
      readout.innerHTML = "在 $z_1=" + zsel.toFixed(2) + "$（$\\hat\\theta_1=" + thetaHat.toFixed(3) +
        "$）处：最优 $m_2=" + b.m2 + "$，$N=" + (208 + b.m2) + "$，$Gain=" + b.gain.toFixed(3) +
        "$，$CP_{\\theta^*}= " + cpStar(zsel, b.m2).toFixed(3) + "$。同一 $\\hat\\theta_1$ 下，希望区设计的 $N=" +
        mpN.toFixed(0) + "$。";
      if (window.renderMathInElement) {
        window.renderMathInElement(readout, { delimiters: [{ left: "$", right: "$", display: false }] });
      }
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>

**读图要点**：
- 每条收益曲线都是单峰的：样本量太小，条件功效不够；太大，$\gamma(m_2-208)/(4\sigma^2)$ 的惩罚超过收益。
- 随着 $z_1$ 从 1.92 降到 1.15，最优 $m_2$ 先增大（因为在低估计处需要更多样本才能达到目标）；继续降到 0.4 以下时，最优 $m_2$ 突然回落到 208。这就是图 24.3 中 JT 规则在 $\hat\theta_1\approx0.4$ 的跳变。
- 最优点的 $Gain$ 随 $z_1$ 下降而下降；当 $z_1$ 很低时，增加样本量的收益已经不足以抵消成本，设计选择「不再追」。

#### 延迟应答 GST 与推广

JT 还把第 14 章的延迟应答 GST（DRGST）用在这个例子上：

- 两次分析，第一次在 $n_1=208$ 个应答后；$\alpha=0.025$，$\theta=1.6$ 时功效 0.658；
- 若第一次分析后停止入组，继续等待 208 名管线患者的应答，最终样本 416；
- 若继续入组，再入 102 例，最终样本 518；
- 自适应 DRGST 让第二阶段样本量依赖 $\hat\theta_1$，其功效曲线与 JT 重合，$E(N)$ 几乎相同；非自适应 DRGST 的 $E(N)$ 略高，但在所有 $\theta$ 上与另外两条曲线差距在 2% 以内。

**推广**：JT 的收益函数可以换成对 $\theta$ 的加权积分或先验积分：
\[
\Pr_{\theta^*}\{\text{拒绝}\}
-\gamma\int \pi(\theta)w(\theta)E_\theta(N-208)\,d\theta,
\]
其中 $\pi(\theta)$ 是先验，$w(\theta)$ 表示在每个 $\theta$ 上降低 $E(N)$ 的重要程度。对给定 $z_1$，最优 $m_2$ 仍是逐点最大化一个条件目标；这与 24.3.2 的 Bayes 最优 Schmitz 设计是同一原理，只是 Ⅰ 类错误由组合检验直接控制，优化更简单。

Hsiao, Liu & Mehta (2019) 承认 JT 是「金标准」，并提出「受约束的希望区」：在希望区下端增加样本量时，要求达到一个最低条件功效。作者指出，术语上容易混淆：**任何因期中统计量而增加样本量的区域，都可以叫希望区**；关键不是名字，而是规则是否高效、是否预先指定。

---

## 24.6 讨论：SSR 应该放在什么位置

本章的结论可以压成四句话：

1. **SSR 很常见，但多数时候不是因为它比 GST 更高效，而是因为它允许在期中看到非盲数据后调整。** Edwards et al. (2020) 找到 30 项使用希望区设计的试验报告。
2. **固定条件功效的规则往往低效。** 它把 $\hat\theta_1$ 当真值，在估计低时反而增加样本量；GST 在同样功效下平均更省。
3. **SSR 可以看作「组规模随数据变化的 GST」。** 这种变化能提高效率，但潜在收益很小（约固定样本量的 1%），代价是设计复杂、样本量变异大、信息泄露风险高。
4. **如果确实需要 SSR，应该明确规则并研究运行特性。** 至少画出功效曲线与 $E_\theta(N)$，与固定样本、GST、延迟应答 GST 比较；不要只看 $\theta=0$ 与 $\theta=\delta$ 两点。

**管线患者**是书例的特殊之处：期中时已有 208 名患者入组但尚未应答。常规 GST 在期中停止时不用这些数据，显得浪费；SSR 提供了一种概念上简单的处理方式。但这不是 SSR 的普遍优势——如果管线患者很少，SSR 的复杂度就不一定值得。

**生存终点**要特别小心。Freidlin & Korn (2017) 提醒：若期中时仍在对风险集患者非盲访问短期终点，SSR 可能膨胀 Ⅰ 类错误。Jenkins, Stone & Jennison (2011) 展示了如何用组合检验规避；第 29 章的案例会沿用。Irle & Schäfer (2012) 用条件拒绝概率的扩展处理同一问题；Magirr et al. (2016) 讨论了生存数据自适应分析中「忽略部分事件」的陷阱。

**资金与心理**：GST 需要预先承诺最大样本量，SSR 则「先小起步，再申请更多」。对大型合作组，前者的初始承诺不是问题；对风险投资支持的小公司，后者可能在融资上更可行。FDA 指导文件也承认这一点。但这是运作层面的差异，不是统计效率的差异。

---

## 案例

### 案例 24.1　书例 24.2.4 的三种分析（原书数据）

**背景**：$\alpha=0.025$、$\sigma^2=100$、$\delta=5$、功效 0.9，每臂 $n_f=84$；期中 $n_1=42$，$\hat\theta_1=3.2$。

**问题**：
1. 计算 $z_1$ 与条件功效 $CP_{\hat\theta_1}$。
2. 若不增加样本量，第二阶段 $\hat\theta^{(2)}=2.7$，求合并估计、Wald $Z$、组合 $Z$，并判定。
3. 若第二阶段增加到 63 例，同样计算并判定。
4. 50% 规则是否允许这次增加？
5. 若 $\hat\theta^{(2)}=2.35$，两个检验是否同向？

**解答**：
1. $z_1=3.2/\sqrt{200/42}=1.4664$；$CP=\Phi(1.4664+1.4667-2.7719)=\Phi(0.1609)=0.5639$。
2. 合并估计 2.950；Wald $Z=2.950/\sqrt{200/84}=1.912$；组合 $Z=(1.466+1.237)/\sqrt2=1.912$（无自适应时相同）；$1.912<1.96$，不拒绝。
3. MLE 2.900；Wald $Z=2.900/\sqrt{200/105}=2.101$；第二阶段 $Z^{(2)}=2.7/\sqrt{200/63}=1.515$；组合 $Z=(1.466+1.515)/\sqrt2=2.108$；两者都拒绝。
4. 阈值 $1.96\sqrt{42/84}=1.386<1.466$，满足 50% 规则，可以增加。
5. 组合 $Z=1.970$，Wald $Z=1.949$；组合拒绝、Wald 不拒绝。这个窗口很小，但说明两个检验不是永远同向；方案必须预先指定用哪一个。

### 案例 24.2　希望区边界复核（原书例子）

**背景**：$m_1=208$、$m_{2,0}=234$、$n_t=442$、$n_{\max}=884$、$m_2^*=676$、$\sigma=7.5$、$\alpha=0.025$。

**问题**：
1. 用 (T24.5) 复算表 24.1 的三个 $z_1$ 边界。
2. 若 $\hat\theta_1=1.6$（$z_1=1.54$），希望区规则给多少 $m_2$？总样本多少？
3. 若 $\hat\theta_1=1.2$（$z_1=1.15$），规则给多少？
4. 解释为什么书中 $n_{\max}=844$ 与 $m_2^*=676$ 不能同时成立。

**解答**：
1. 令 $CP$ 分别等于 0.365、0.5、0.8，解 (T24.5)：$z_1=1.1723,1.3445,1.7646$，对应 $\hat\theta_1=1.219,1.398,1.835$，与表 24.1 一致（末位舍入）。
2. $z_1=1.54$ 位于希望区上段，解 $CP=0.8$ 得 $m_2\approx405$，总样本 $N\approx613$。本讲 R 脚本给 613.2。
3. $z_1=1.15<Z_L$，回到原计划 $m_2=234$，$N=442$。
4. 因为 $m_2^*=n_{\max}-m_1$；若 $n_{\max}=844$，$m_2^*=636$，不是 676。书中同页写 $m_2^*=884-208=676$，表 24.1 的下边界也按 884 计算；所以 844 是笔误，正确值是 884（$2\times442$）。

### 案例 24.3　JT 规则为什么在 0.396 跳变（教学复算）

**背景**：用 24.5.2 的 JT 收益函数，$\gamma=0.2449$ 每 $4\sigma^2$ 名受试者。

**问题**：
1. 对 $z_1=1.54$，求最优 $m_2$、$N$、$Gain$。
2. 对 $z_1=0.40$ 与 $0.38$，分别求最优 $m_2$，解释跳变。
3. 同一 $\\hat\\theta_1$ 下，希望区设计与 JT 的 $N$ 差多少？
4. 为什么逐点最大化能保证全局 $E(N)$ 最小？

**解答**：
1. $m_2\approx282$，$N\approx490$，$Gain\approx0.628$，$CP_{\theta^*}\approx0.709$（本讲复算）。
2. $z_1=0.40$（$\hat\theta_1\approx0.416$）：$m_2\approx334$；$z_1=0.38$（$\hat\theta_1\approx0.395$）：$m_2=208$。随着 $z_1$ 降低，收益函数在 $m_2=208$ 处的导数在 0.396 附近由正变负，最大值从内部跳到下界。
3. 在 $\hat\theta_1=1.6$，希望区 $N\approx613$，JT $N\approx490$；在 $\hat\theta_1=1.2$，希望区 442，JT 约 546。两者不是简单的「谁总是更大」。
4. 因为无条件目标 (24.8') 是逐点目标对 $z_1$ 的积分；对每个 $z_1$ 都取最大，积分必最大。反过来，若在某个区间上没有取最大，就可以在这个区间上改成最大，提高积分而不改变其他地方。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 24.1　固定样本公式</div>
<p>两治疗、正态、方差 $\sigma^2=64$，单侧 $\alpha=0.025$，要求在 $\theta=4$ 时功效 0.9。求每臂固定样本量 $n_f$，并写出 $\theta$ 的信息量。</p>
<details><summary>展开答案</summary>
<div><p>$n_f=2(1.96+1.2816)^2(64)/16=2(10.5074)(4)=84.06$，取每臂 85 例（若严格按向上取整；用 84 时功效略低于 0.9）。信息量 $\mathcal I_f=n_f/(2\sigma^2)=85/128=0.664$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.2　组合权重</div>
<p>初始每臂 $n_f=200$，期中每臂 $n_1=80$。写出 $w_1,w_2$，并说明若实际第二阶段每臂 $n_2=200$，组合统计量给两阶段的权重是否仍然相同。</p>
<details><summary>展开答案</summary>
<div><p>$w_1=\sqrt{80/200}=0.6325$，$w_2=\sqrt{120/200}=0.7746$。权重只由初始计划决定，所以即使实际 $n_2=200$，权重仍是这两个值；此时第二阶段实际信息大于计划，但组合统计量不会自动给它更大权重。这正是 Burman–Sonesson 批评的来源。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.3　零分布</div>
<p>证明：在 $\theta=0$ 下，只要 $w_1^2+w_2^2=1$，且 $Z^{(2)}\mid Z^{(1)}\sim N(0,1)$，则 $\tilde Z_2=w_1Z^{(1)}+w_2Z^{(2)}\sim N(0,1)$，与 $n_2$ 的规则无关。</p>
<details><summary>展开答案</summary>
<div><p>给定 $Z^{(1)}=z$，$\tilde Z_2\mid z\sim N(w_1z,w_2^2)$。于是条件矩母函数为 $\exp(w_1zt+\frac12w_2^2t^2)$。对 $Z^{(1)}\sim N(0,1)$ 取期望，得 $\exp(\frac12w_1^2t^2+\frac12w_2^2t^2)=\exp(\frac12t^2)$，即 $N(0,1)$。关键是条件分布不依赖 $n_2$ 规则；若规则偷看 $Z^{(2)}$，独立性破坏，证明失效。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.4　Burman–Sonesson 例子</div>
<p>取 $n_1=100$、$n_2=1$、$\sigma^2=0.5$、$\hat\theta^{(1)}=-0.03$、$\hat\theta^{(2)}=2.5$。计算 $Z^{(1)},Z^{(2)}$、组合 $\tilde Z_2$ 与合并估计 $\hat\theta$。若用 $\alpha=0.05$，组合检验是否拒绝？</p>
<details><summary>展开答案</summary>
<div><p>$Z^{(1)}=-0.03\sqrt{100/1}=-0.3$；$Z^{(2)}=2.5\sqrt{1/1}=2.5$；$\tilde Z_2=0.3162(-0.3)+0.9487(2.5)=2.2768$。合并估计 $=[100(-0.03)+2.5]/101=-0.00495$。临界值 1.645，组合检验拒绝；合并估计为负。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.5　双重检验</div>
<p>在练习题 24.4 中，固定样本 Wald 统计量约为 $-0.0498$。双重检验是否拒绝？证明双重检验的 Ⅰ 类错误不超过 $\alpha$。</p>
<details><summary>展开答案</summary>
<div><p>Wald 不拒绝，所以双重检验不拒绝。证明：双重检验拒绝要求组合检验拒绝；而组合检验在 $\theta=0$ 下 Ⅰ 类错误为 $\alpha$，故 $P_{\theta=0}(\text{双重拒绝})\le P_{\theta=0}(\text{组合拒绝})=\alpha$。双重检验是保守的，代价是功效损失。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.6　50% 规则</div>
<p>两阶段、每臂 $n_1=n_2=50$、$\alpha=0.025$。50% 规则要求 $z_1$ 至少多少？若 $z_1=1.30$，能否按 50% 规则增加样本量？</p>
<details><summary>展开答案</summary>
<div><p>阈值 $z_\alpha\sqrt{n_1/(n_1+n_2)}=1.96\sqrt{50/100}=1.386$。$z_1=1.30<1.386$，条件功效低于 0.5，50% 规则不允许增加。注意这是充分条件；不允许增加不代表增加一定膨胀 Ⅰ 类错误，只是不能引用该定理。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.7　条件功效的计算</div>
<p>在书例中，$n_1=42$、$\hat\theta_1=3.2$、$\sigma^2=100$、$\alpha=0.025$。若第二阶段每臂 $n_2=63$，条件功效是多少？与 $n_2=42$ 比较。</p>
<details><summary>展开答案</summary>
<div><p>用 $CP=\Phi(z_1\sqrt{n_1/n_2}+\hat\theta_1\sqrt{n_2/(2\sigma^2)}-z_\alpha\sqrt{(n_1+n_2)/n_2})$。$z_1=1.4664$。$n_2=63$：$1.4664\sqrt{42/63}=1.197$；$3.2\sqrt{63/200}=1.796$；$1.96\sqrt{105/63}=2.531$；和 0.462，$CP=0.678$。$n_2=42$ 时为 0.564。增加样本量提高条件功效，但提高幅度没有「线性」那么快。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.8　组合与 Wald 的分歧</div>
<p>书例中 $\hat\theta^{(2)}=2.35$ 时，组合 $Z=1.970$、Wald $Z=1.949$。解释两者为什么给出不同数值，并说明这是否意味着组合检验「更好」。</p>
<details><summary>展开答案</summary>
<div><p>组合检验固定用计划权重 $w_1=w_2=1/\sqrt2$；Wald 按实际样本量把更多权重给第二阶段。这个窗口里 $z_1>z^{(2)}$，组合给第一阶段的相对权重更大，所以略高；差异只有约 0.02，且换一组数据方向可能相反。不能因此说组合检验更好：它的拒绝域是预先指定的，事后换用更宽松的检验会破坏 Ⅰ 类错误控制；两者应在方案中预先选定。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.9　效率比较</div>
<p>为什么「在 $\hat\theta_1$ 下追求固定条件功效」的 SSR 规则会低效？用 GST 的停止行为对比说明。</p>
<details><summary>展开答案</summary>
<div><p>当 $\hat\theta_1$ 低时，固定条件功效规则会大幅增加 $n_2$，试图把功效「买」回来；但低估计本身可能意味着真实效应小，增加样本量的边际收益低。GST 在期中结果差时直接因无效停止，避免把资源投到低效应区域。因此同样功效下，GST 的 $E(N)$ 常更低。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.10　Schmitz 类</div>
<p>解释为什么「最优 $K$ 阶段 SSR 设计不差于最优 $K$ 阶段 GST」，并说明这是否意味着 SSR 一定更好。</p>
<details><summary>展开答案</summary>
<div><p>因为 GST 是 SSR 设计的一个特例（不允许改变组规模），最优化的可行域更大，最优值不会更差。但不意味着 SSR 一定更好：最优 SSR 规则可能很复杂，且实际执行时组规模未必精确；在常见规则下，SSR 相对 GST 的增益只有约 1% 固定样本量。简单性、可执行性、信息泄露风险都要计入。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.11　希望区边界</div>
<p>用 (T24.5) 计算 $m_2=234$ 时 $CP=0.5$ 对应的 $z_1$。它与表 24.1 的 1.345 是否一致？</p>
<details><summary>展开答案</summary>
<div><p>$CP=0.5$ 时括号内为 0：$z_1=z_\alpha\sqrt{m_1/(m_1+m_2)}=1.96\sqrt{208/442}=1.3445$。与表 24.1 的 1.345 一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.12　希望区的样本量</div>
<p>在希望区设计中，若 $z_1=1.54$，规则给 $m_2\approx405$。验证这个值是否使 $CP=0.8$；总样本是多少？</p>
<details><summary>展开答案</summary>
<div><p>代入 (T24.5)：$z_1(\sqrt{208/405}+\sqrt{405/208})-1.96\sqrt{613/405}=1.54(0.717+1.395)-1.96(1.230)=3.253-2.411=0.842$，$\Phi(0.842)=0.800$。总样本 $N=208+405=613$。与 R 复算 613.2 一致（舍入）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.13　为什么希望区保守</div>
<p>解释为什么希望区设计在 $\theta=0$ 下的 Ⅰ 类错误不超过 0.025，即使希望区里增加了样本量。</p>
<details><summary>展开答案</summary>
<div><p>在希望区外，最终检验与初始固定样本设计相同；在希望区内，增加样本量使固定样本检验在 $\theta=0$ 下的条件拒绝概率下降（Chen–DeMets–Lan 的条件）。因此对每个 $z_1$，条件 Ⅰ 类错误不超过初始设计；积分后总 Ⅰ 类错误不超过 0.025。注意这是「固定样本 Wald」的论证；若用组合检验，控制方式不同。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.14　JT 收益函数</div>
<p>写出 JT 的 $Gain(z_1,m_2)$，并说明为什么对每个 $z_1$ 最大化它会得到给定功效下最小的 $E_{\theta^*}(N)$。</p>
<details><summary>展开答案</summary>
<div><p>$Gain=CP_{\theta^*}(z_1,m_2)-\gamma(m_2-208)/(4\sigma^2)$。无条件功效减 $\gamma E(N-208)$ 是 $Gain$ 对 $z_1$ 的积分；逐点最大化使被积函数在每个 $z_1$ 最大，因此积分最大。若固定功效，最大化「功效−γE(N−208)」等价于最小化 $E(N)$（只差常数 $\gamma\cdot208$；拉格朗日乘子）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 24.15　信息泄露</div>
<p>为什么即使 Ⅰ 类错误控制完美，非盲 SSR 仍可能损害试验完整性？给出至少两条操作层面的对策。</p>
<details><summary>展开答案</summary>
<div><p>因为样本量规则往往可逆：知道规则与最终样本量，可反推出期中估计，进而影响后续入组、终点评估或分析决策。对策：限制知悉期中估计与样本量规则的人员；由独立统计团队计算并只向决策委员会报告「继续/增加/停止」的区间；预先在 SAP 中固定规则与权重；对样本量执行保持盲态的研究人员保密。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 样本量重新评估 | sample size re-assessment (SSR) | 根据期中信息重新考虑样本量，不承诺在真值处达到固定功效 |
| 样本量重新估计 | sample size re-estimation | 把期中估计代入公式的旧称，容易误导 |
| 非盲样本量重估 | unblinded sample size re-assessment | 期中解盲后修改样本量 |
| 固定样本设计 | fixed sample design | 不设期中修改的基准设计 |
| 条件功效 | conditional power | 给定当前数据与假定真值时最终拒绝的概率 |
| 条件不变性 | conditional invariance | 零假设下阶段统计量独立于历史 |
| 组合检验 | combination test | 用固定权重合并阶段 Z 或 P 值 |
| 加权反正态 | weighted inverse normal | 线性组合阶段 Z，权重平方和为 1 |
| 充分统计量 | sufficient statistic | 包含样本全部参数信息的统计量 |
| 似然原理 | likelihood principle | 推断只应依赖观测数据的似然 |
| 双重检验 | dual test | 组合检验与固定样本 Wald 都必须拒绝 |
| 50% 规则 | 50% rule | 仅在条件功效 ≥0.5 时增加样本量 |
| 条件 Ⅰ 类错误 | conditional Type I error | 给定期中数据时拒绝真零假设的概率 |
| 成组序贯检验 | group sequential test (GST) | 固定组规模、按边界停止 |
| Schmitz 设计 | Schmitz design | 允许组规模依赖数据的多阶段设计 |
| 期望样本量 | expected sample size $E_\theta(N)$ | 设计效率的核心指标 |
| 样本量规则 | sample size rule | 从期中统计量到第二阶段样本量的映射 |
| 希望区 | promising zone | 条件功效位于下界与 1−β 之间、值得增加样本量的区域 |
| 不利区 | unfavorable zone | 条件功效低于下界（0.5 或扩展的 0.365），按原计划继续 |
| 有利区 | favorable zone | 条件功效 ≥1−β，按原计划继续 |
| 管线患者 | pipeline patients | 已入组但尚未观察到终点的患者 |
| 延迟应答 GST | delayed response GST (DRGST) | 允许在期中停止入组后继续等待应答的设计 |
| 收益函数 | gain function | JT 设计中条件功效减样本量成本的函数 |
| 兑换比率 | rate of exchange $\gamma$ | 样本量与条件功效之间的权重 |
| 变分法 | calculus of variations | 求函数最优的数学工具 |
| 受约束的希望区 | constrained promising zone | Hsiao–Liu–Mehta 对 JT 的约束版本 |
| 信息泄露 | information leakage | 样本量或规则反推出期中估计 |
| 运行特性 | operating characteristics | 功效曲线、期望样本量、停止概率等 |

---

## 易错点

1. **把「重新评估」当成「重新估计」。** 期中估计不是真值；用 $\hat\theta_1$ 代入公式得到的样本量，不保证在真实 $\theta$ 处达到目标功效。
2. **用实际 $\mathcal I_2^*$ 计算组合权重。** 权重必须用初始计划的 $\mathcal I_1,\mathcal I_2$；用实际信息会破坏零分布。
3. **把组合统计量当成普通合并 $Z$。** 组合统计量的权重必须用初始计划的 $w_1,w_2$；若改用实际 $n_2$ 重新标准化，或把最终 MLE 的 Wald $Z$ 当成组合 $Z$，零分布就不再是 $N(0,1)$。
4. **以为组合检验不需要预先指定。** 权重、检验统计量、样本量规则都必须在揭盲前写进 SAP；事后选检验会破坏 Ⅰ 类错误。
5. **把条件功效当成真实功效。** 条件功效是在「$\hat\theta_1$ 等于真值」下的计算；真实功效要对 $\theta$ 积分。
6. **在 $n_2$ 减少时套用 50% 规则。** 定理只覆盖增加样本量的情形；减少样本量的性质不同。
7. **把 50% 规则当成必要条件。** 它是充分条件；不满足不代表一定膨胀，只是不能引用该定理。
8. **以为双重检验没有代价。** 它保守，会损失功效；监管也不普遍要求。
9. **把希望区设计当成「免费提高功效」。** 功效提升很小，$E(N)$ 上升，最大样本量与变异性都增加。
10. **把 $n_{\max}=844$ 当真。** 书中 844 与 422 都是笔误；$m_2^*=676$ 与表 24.1 对应 884。
11. **在 24.5 节用每臂方差 $2\sigma^2/n$。** 该节 $m_1,m_2$ 是总样本，方差项是 $4\sigma^2/m$；两套记号不能混。
12. **把 $\hat\theta_1$ 很低时的「增加样本量」当成合理。** 希望区下界与 JT 的跳变都在说：低于某个点，增加样本量不再值得。
13. **忽略管线患者。** 他们已入组但未应答；在期中停止时仍计入总样本量，常规 GST 不使用其数据。
14. **把 $E(N)$ 与最大 $N$ 混为一谈。** 希望区设计平均可能只高一点，但最大可到 884；预算与供应要按最大值准备。
15. **忽略信息泄露。** 样本量规则可反推出期中估计；这不是 Ⅰ 类错误能解决的问题。
16. **在生存终点上直接套正态 SSR。** 若期中可非盲访问短期终点，Ⅰ 类错误可能膨胀；需要组合检验或 DRGST。
17. **把 JT 的 $\gamma$ 直接乘以人数。** 按人数代入会使 $\gamma m_2$ 淹没 $CP$；本讲按 $(m_2-208)/(4\sigma^2)$ 的新增信息单位复现书图 24.4，见问题记录 116。
18. **只看两个点的功效。** 自适应设计的功效曲线可能非单调；至少检查整个区间与 $E_\theta(N)$。

---

## 问题记录

**113. 希望区最大样本量的两处笔误。** 书中写 $n_{\max}=844$、「原值 422 的两倍」，但同页写 $m_2^*=884-208=676$，表 24.1 的下边界也只在 884 下成立。正确值是 $n_{\max}=884=2\times442$，$m_2^*=676$。本讲一律用 884，并在正文标明。

**114. Burman–Sonesson 例子的 $Z^{(1)}$ 漏零。** 书中印 $Z^{(1)}=-0.03$；按 $\hat\theta^{(1)}=-0.03$、$n_1=100$、$\sigma^2=0.5$ 计算，$Z^{(1)}=-0.3$。只有取 $-0.3$，组合统计量才是书中的 $2.28$；取 $-0.03$ 会得到 $2.36$。判定为排版漏零。

**115. 双重检验的 Wald $Z$ 口径不一致。** 书中用 $\hat\theta/\sqrt{2/101}$ 得 $-0.035$；在 $\sigma^2=0.5$ 下，$\hat\theta$ 的方差是 $2\sigma^2/101=1/101$，正确 $Z=-0.0498$。差异来自把 $2\sigma^2$ 当成了 2。结论（不拒绝）不变；本讲同时给出书印值与复算值。

**116. JT 收益函数的样本量单位与纵轴平移。** 书中 (24.7) 写 $Gain=CP-\gamma m_2$、$\gamma=0.2449$。若 $m_2$ 以人数代入，$\gamma m_2$ 为 50–160，而 $CP\in[0,1]$，无法得到书图 24.4 的 0.35–0.75。为避免量纲混淆，本讲把成本写成对超过管线 208 人的新增样本收费，并把 $4\sigma^2=225$ 人折算为一个信息单位：$Gain=CP-\gamma(m_2-208)/(4\sigma^2)$。它与 $CP-\gamma m_2/(4\sigma^2)$ 只差常数 $0.226$，最优 $m_2$ 与 $N$ 完全不变；加入这个常数是为了让纵轴与书图 24.4 对齐。这样复现出单峰收益曲线、$\hat\theta_1\approx0.396$ 的跳变与 JT 的低 $E(N)$。原书未明写缩放与平移，故标为复现口径，不声称是原书公式。

**117. 译本公式与图大量缺失。** `chapter35.html` 的双语块只保留部分行内公式，24.1–24.5 的编号公式与图 24.1–24.5 多为占位符。处理：以 PDF 文本逐段核对，重建 (24.1)–(24.9) 与未编号公式；译本只用于中文措辞与术语。

**118. 表 24.1 的 $Z_L$ 公式与表值相差 0.006。** 用书中 $Z_L$ 公式与 $n_{\max}=884$ 得 1.1657，表 24.1 给 1.172；两者定义略有不同：公式令 $\theta=0$ 下两个样本量规则的条件 Ⅰ 类错误相等，表值对应「条件功效 0.365」。本讲以表 24.1 的 1.172 为边界，公式只作交叉核对，不把 0.006 的差说成舍入。

**119. 作者名拼写。** 书中 24.1 与 24.6 把 Hsiao 写成 Hsaio（Hsaio, Liu & Mehta, 2019），24.5.2 又写 Hsiao。本讲统一用 Hsiao。

**120. 24.2.1 标题拼写。** 英文 PDF 的节标题把 Sonesson 写成 Sonneson；正文与参考文献多为 Sonesson。本讲统一用 Sonesson。

**121. JT 组合权重的分母 422。** 书中同页写目标总样本 $n_t=442$、$m_1=208$、$m_{2,0}=234$，却把权重写成 $w_1=\sqrt{208/422}$、$w_2=\sqrt{234/422}$。因为 $208+234=442$，且 $w_1^2+w_2^2$ 必须为 1，分母应为 442；422 是排版错误。本讲按 442 计算，$w_1=0.6860$、$w_2=0.7276$。

---

## 复现记录

本讲所有数值由 `code/chapter-24.R` 在 **R 4.6.0** 下实际运行（2026-11-05），**仅使用 base R**，不依赖 `mvtnorm` 或其他包；使用 `uniroot()`、Simpson 网格与一维寻优。运行耗时 **0.49 秒**。输出保存在 `/tmp/ch24-r-output2.txt`，曲线写入 `data/ch24-curves.csv` 与 `assets/ch24-data.js`。

| 项目 | 复算值 | 书中值/说明 |
|---|---:|---|
| 固定样本 $n_f$ | 84.0594 | 84 |
| BS 例子 $Z^{(1)}$ | −0.3000 | 书中 −0.03（漏零） |
| BS 组合 $\tilde Z_2$ | 2.2768 | 2.28 |
| BS 合并估计、Wald $Z$ | −0.00495、−0.0498 | 书中 −0.005、−0.035 |
| BS 条件拒绝概率（θ=0/.05/.08） | 0.03334/0.03723/0.03973 | 0.033/0.037/0.040 |
| 示例 $z_1$、CP | 1.4664、0.5639 | 1.466、0.564 |
| 情形 1 Wald/组合 $Z$ | 1.9118/1.9118 | 1.912 |
| 情形 2 Wald/组合 $Z$ | 2.1013/2.1084 | 2.101/2.108 |
| $\hat\theta^{(2)}=2.35$ 的 Wald/组合 | 1.9491/1.9695 | 1.95/1.97 |
| 希望区边界 $Z_L,Z_M,Z_U$ | 1.1723/1.3445/1.7646 | 1.172/1.345/1.765 |
| 上段切换到 $m_2^*$ 的 $z_1$ | 1.3078 | 未给 |
| 希望区功效（θ=1.6） | 0.6572 | 0.657 |
| 希望区功效（θ=1.9） | 0.7962 | 约 0.8（1.91 处） |
| 希望区 $E(N)$（θ=1.6） | 499.4 | 图中约 500 |
| 固定 490 功效（θ=1.6/1.9） | 0.6559/0.8006 | 0.656/0.8 |
| JT 功效（θ=1.6/1.9） | 0.6566/0.7994 | 0.658/0.8 |
| JT $E(N)$（θ=1.6/1.9） | 474.2/464.8 | 低于希望区 |
| JT 最大 $N$（本讲规则） | 590 | 远小于 884 |

**未复现/未核验**：
- 书图 24.1–24.5 的曲线没有逐点数字化；本讲的图用公式重画，形状与关键点一致，但不声称逐像素相同。
- 书中的两阶段 GST（最大 514、期中 208、$0.12<Z_1<2.54$、最终 $Z_2\ge2.00$）只按书中数值引用，没有重算其完整运行特性；本讲图 24.4 只画固定 442/490、希望区与 JT。
- JT 的 $\gamma$ 缩放是复现口径，不是从原书公式逐字推得；见问题记录 116。
- 24.5.2 的 DRGST 数值（416/518、2% 以内）为书中结论转述，未重跑。
- 生存终点、多次 SSR、非正态模型的扩展只在讨论中引用，未做数值复现。

---

## 复习清单

- [ ] 我能写出固定样本量公式 (24.1)，并解释 $\delta$ 的选择为什么是设计假设而不是数学常数。
- [ ] 我能区分「重新估计」与「重新评估」，并说明作者为什么偏好后者。
- [ ] 我能写出组合检验 (24.2)，并解释权重为什么必须用初始计划。
- [ ] 我能证明在 $\theta=0$ 下 $\tilde Z_2\sim N(0,1)$，并指出证明依赖「不偷看第二阶段数据」。
- [ ] 我能解释 Burman–Sonesson 的充分统计量批评，并复现其极端例子的数值。
- [ ] 我能说明双重检验为什么保守，以及它的功效代价。
- [ ] 我能写出 Chen–DeMets–Lan 的 50% 条件 (24.5)，并说明它只适用于增加样本量。
- [ ] 我能从 $z_1,n_1,n_2$ 计算条件功效，并区分每臂与总样本的方差项。
- [ ] 我能完整走书例 24.2.4 的两种情形，解释组合与 Wald 为什么同向或分歧。
- [ ] 我能解释固定条件功效规则为什么低效，以及 GST 为什么平均更省。
- [ ] 我能说明 Schmitz 类与 GST 类的包含关系，以及「约 1%」增益的含义。
- [ ] 我能描述最优 SSR 设计中未来组规模的形状，并解释它与固定条件功效规则的区别。
- [ ] 我能概括 FDA 与 EMA 的立场，以及信息泄露为什么独立于 Ⅰ 类错误。
- [ ] 我能写出希望区设计的三个区域与条件功效公式 (T24.4)/(T24.5)。
- [ ] 我能复现表 24.1 的三个边界，并解释 $n_{\max}=884$ 与 $m_2^*=676$ 的关系。
- [ ] 我能解释希望区设计为什么保守，以及它的 $E(N)$ 为什么偏高。
- [ ] 我能说明希望区设计的最大样本量、变异性与管线患者问题。
- [ ] 我能写出 JT 收益函数，并说明逐点最大化为什么给出全局最优 $E(N)$。
- [ ] 我能解释 JT 规则在 $\hat\theta_1\approx0.396$ 的跳变。
- [ ] 我能比较希望区、固定 490、GST 与 JT 的功效和 $E(N)$。
- [ ] 我能说明 DRGST 的 416/518 两个样本量与「2% 以内」的结论。
- [ ] 我能列出至少三条非盲 SSR 的操作层面风险控制措施。
- [ ] 我能解释为什么生存终点的 SSR 需要额外小心。
- [ ] 我能把本章方法放回第 22–25 讲的组合检验主线中。

> **下一讲**：[第 25 讲　检验多重假设的自适应试验：含组合检验的闭合检验程序](25-adaptive-multiple-hypotheses.html) —— 从单一假设的样本量重估，走向多个假设的闭合检验：组合检验怎样与 Holm、门控、图网络结合，FWER 又如何在自适应下保持。

