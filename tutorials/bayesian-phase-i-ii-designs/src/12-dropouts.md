# 第 12 章　处理退出

## 学习目标
读完这一讲，你应该能够：
1. 解释为什么“毒性评估快、疗效评估慢”会造成疗效数据缺失，并说明这种缺失为什么可能是非可忽略的。
2. 区分三种处理退出的方式：忽略退出、把退出者当作无疗效、对疗效与退出联合建模，并说明各自的偏差方向。
3. 写出毒性模型 (12.1)，说明 $\mu_T$、$\beta_T$ 与剂量尺度的关系。
4. 写出疗效与退出的共享脆弱性比例风险模型 (12.2)–(12.3)，解释 $\lambda,\gamma,\beta_{E,1},\beta_{E,2},\beta_D,\zeta_i,\sigma^2,\alpha$ 与 $r_{\min}$ 的作用。
5. 解释 $I(r_n>r_{\min})$ 为什么让模型成为“一系列条件比例风险模型”，而不是普通 Cox 回归。
6. 写出 $\pi_E(d)=\Pr(t_{E,i}\le\tau\mid d)$ 的 frailty 混合表达式，并说明它为什么不是把 $\zeta=0$ 代入的条件概率。
7. 写出观测时间 $t^o_{E,i},t^o_{D,i}$ 与删失指示 $\epsilon_{E,i},\epsilon_{D,i}$，并列出四种删失组合。
8. 写出单例患者的似然，说明 $\zeta_i$ 被积分掉而不是固定参数。
9. 复述启动规则与模型基算法的三步，写出可接受集 (12.4)–(12.5) 与自适应截点。
10. 从 Table 12.1 读出两个情景的目标剂量、EffTox-drop 与 EffTox 的选中比例差异，并解释“把退出当无疗效”为什么会低估高剂量。
11. 说明 Figure 12.2 的三种疗效风险形状与 Figure 12.3 的敏感性分析结论，知道哪些是原书数值、哪些只能目测。
12. 指出本章至少五个不可复现或记号问题（121–128），并说明它们不影响哪些定性结论。

## 先修检查
- **第 5 章：缺失数据机制。** 需要知道 MCAR、MAR、NI（非可忽略）的区别，以及“把缺失当作失败”属于哪种假设。本讲会把“退出”具体化为“对疗效事件时间的信息性删失”。
- **第 4 章：EffTox。** 需要知道二元疗效/毒性的可接受集、目标剂量与后验门控。本章的对照设计 EffTox 就是第 4 章设计的变体。
- **生存分析基础。** 需要知道风险函数 $h(t)$、生存函数 $S(t)=\exp\{-H(t)\}$、右删失与行政删失。若这些记号不熟，先回顾第 11 章 11.3 节的 $f$、$\bar F$、删失似然四行。
- **第 11 章：事件时间结局。** 本章的疗效模型与第 11 章的事件时间模型是同一路线，但多了一个“退出风险”和一个共享脆弱性 $\zeta_i$。

如果只记得一句话：**退出不是“缺失一个 0/1 疗效”，而是“疗效事件时间被退出的时间右删失”；这个删失时间本身还取决于疗效。** 本讲的全部模型都围绕这句话展开。

---

## 12.0 本章地图

| 节 | 回答的问题 | 关键工具 |
|---|---|---|
| 12.1 | 退出为什么会让疗效缺失变成非可忽略？ | MIC1/MIC2、沙利度胺、plerixafor 案例 |
| 12.2 | 怎样把疗效与退出放在同一个概率模型里？ | (12.1)、共享脆弱性 (12.2)–(12.3)、$\pi_E(d)$、似然 |
| 12.3 | 有了后验，怎样分配下一个队列、怎样选最终剂量？ | 启动规则、(12.4)–(12.5)、模型基算法 |
| 12.4 | 这个设计在模拟中比 EffTox 好吗？好在哪里、代价是什么？ | Table 12.1、Figure 12.1–12.3 |
| 12.5 | 一位患者的似然具体怎么算？ | 手算四类删失组合 |
| 12.6 | 本章哪些数可以复算，哪些不能？ | `code/chapter-12.R` 的实际输出 |

主线：

$$
\text{疗效事件时间 }t_E
\ \perp\!\!\!\perp\ \text{退出时间 }t_D
\ \Longrightarrow\
\text{共享 } \zeta
\ \Longrightarrow\
\pi_E(d)
\ \Longrightarrow\
\mathcal A
\ \Longrightarrow\
\text{下一队列与最终剂量}.
$$

原书的叙述顺序是：先给临床问题（12.1），再给联合模型（12.2），再给算法（12.3），最后给模拟（12.4）。教程保持这个顺序，并在每节后加“教学补充”。

---

## 12.1 退出与疗效缺失

### 12.1.1 问题从哪里来

在肿瘤学的 Ⅰ–Ⅱ 期试验中，毒性往往在给药后不久就能判定，而疗效需要数周甚至数月。例如细胞毒性药物，剂量限制毒性常在第一个周期内出现；肿瘤应答却要等到影像复查。两者时间尺度不同，就会产生一个结构性缺口：**患者可能在疗效判定之前退出研究**。

原书举了三组临床例子：

| 研究 | 人群/治疗 | 退出率 |
|---|---|---|
| MIC1（Cullen et al., 1999） | 局限、不可切除肺癌；化疗+根治性放疗（CT+RT） vs 单纯放疗（RT） | CT+RT 29%；RT 20% |
| MIC2（Cullen et al., 1999） | 广泛期肺癌；化疗+姑息治疗（CT+PC） vs 单纯姑息治疗（PC） | CT+PC 22%；PC 24% |
| Marchetti et al. (2004) | 伴髓样化生的骨髓纤维化；沙利度胺 Ⅱ 期 | 治疗 6 个月后 51% |

这些数字说明：退出不是偶发事件。在疗效需要长期随访的设计里，退出率可以达到 20%–50%，足以改变剂量–疗效曲线的估计。

### 12.1.2 为什么不能简单忽略或简单填 0

设 $Y_E=1$ 表示有效。若退出与疗效无关（MCAR），完整病例分析最多损失效率；但原书明确指出，肿瘤试验中的退出往往是**非可忽略的**：没有出现疗效的患者更容易退出。这时：

- **忽略退出者（完整病例分析）**：只分析完成了疗效评估的人。若无效者更常退出，剩下的样本里有效者比例被高估，$\pi_E(d)$ 被高估。
- **把退出者当作 $Y_E=0$（无疗效）**：这是临床实践中最常见的“保守”做法。它不会高估疗效，但会把“未知”强行变成“失败”，通常低估 $\pi_E(d)$，尤其当退出率在高剂量、高毒性组更高时。
- **联合建模**：把退出看成“疗效事件时间的信息性删失”，用共享脆弱性刻画疗效与退出的关联。这是本章的做法。

用 Table 12.1 的真实概率做一个纯算术示意（不是原书模拟）：情景 1 的目标剂量 $d_4$ 的真实 $\pi_E=.38$。若 30% 的患者退出且退出与疗效独立，把退出者全算失败，观察到的有效率是 $(1-.30)\times.38=.266$；若退出率 50%，只有 $.190$。情景 2 的 $d_3$ 真实 $\pi_E=.43$，同样算法给出 $.301$ 与 $.215$。这只是“独立退出 + 全填 0”的上界式示意；真实试验中无效者更常退出，偏差方向更复杂。

**教学补充：三种方式的偏差方向不是对称的。** 把退出填 0 通常低估疗效，因而让设计偏向低剂量、显得“保守”；忽略退出则可能高估疗效，让设计偏向高剂量、显得“激进”。哪一种更危险取决于毒性–疗效的真值形状。本章的模拟正是要比较这两种错误在剂量选择上的后果。

### 12.1.3 plerixafor 案例：一个具体的 Ⅰ–Ⅱ 期试验

原书的示例是一项 plerixafor 挽救治疗难治/耐药 AML 的 Ⅰ–Ⅱ 期试验：

- 五个 plerixafor 剂量：$0.1,0.3,0.5,0.7,0.9\ \mathrm{mg/kg}$；
- 联合固定剂量 $10\ \mathrm{mcg/kg}$ 的 G-CSF；
- 毒性可在治疗开始后 30 天内任何时间出现；
- 疗效评估持续到 90 天；
- 目标是在 $\pi_T\le\bar\pi_T=.30$ 的约束下找到疗效最高的剂量。

疗效定义是形态学完全缓解（CR）或 CR 伴血细胞计数不完全恢复（CRi）。原书给出的 CR 条件包括：

| 条件 | CR | CRi |
|---|---|---|
| 骨髓涂片原始细胞 | $<5\%$ | 同 CR |
| 骨髓小粒与有核细胞 | 有骨髓小粒，有核细胞 $>200$ | 同 CR |
| Auer 小体 | 无 | 同 CR |
| 持续性髓外病变 | 无 | 同 CR |
| 中性粒细胞绝对计数 | $>1{,}000/\mathrm{mm}^3$ | 可 $<1{,}000/\mathrm{mm}^3$ |
| 血小板计数 | $>100{,}000/\mathrm{mm}^3$ | 可 $<100{,}000/\mathrm{mm}^3$ |

毒性定义包括：归因于白细胞淤滞或肿瘤溶解的 4 级及以上不良事件；归因于白细胞淤滞或肿瘤溶解、经标准支持治疗（静脉输液、吸氧、白细胞分离术等）24 小时内未改善至 $\le$ 2 级的 3 级毒性；或持续性 3 级及以上中性粒细胞减少。

这个案例的关键不是血液学细节，而是**时间结构**：毒性 30 天内可判定，疗效要等到 90 天。患者在 90 天前退出，他的 $Y_E$ 就缺失；而这个退出概率又可能与“是否出现疗效”相关。于是需要一个能同时描述疗效时间与退出时间的模型。

### 12.1.4 本章的策略

本章把疗效从“二元 $Y_E$”改写成“事件时间 $t_E$”：

1. 若 $t_E\le\tau$（$\tau$ 是疗效随访窗，例如 3 个月），则 $Y_E=1$；否则 $Y_E=0$。
2. 患者可能在 $t_E$ 之前退出，退出时间为 $t_D$；此时 $t_E$ 被 $t_D$ 右删失。
3. 用一个共享脆弱性 $\zeta_i$ 让 $t_E$ 与 $t_D$ 相关；$\zeta_i$ 越大，疗效风险越高，退出风险按 $\alpha$ 的方向变化。
4. 在 $t_E$ 与 $t_D$ 的联合模型下计算 $\pi_E(d)=\Pr(t_E\le\tau\mid d)$，再把它用于可接受集与剂量分配。

这条路线与第 11 章的事件时间设计相似，但第 11 章处理的是“疗效时间与毒性时间”的联合，本章处理的是“疗效时间与退出时间”的联合。两者都把“缺失”变成“删失”，这是本系列反复使用的统一手法。

---

## 12.2 概率模型

### 12.2.1 毒性模型 (12.1)

毒性 $Y_T\in\{0,1\}$ 被假定可以快速判定，因此总被观测到。对剂量 $d_1<d_2<\cdots<d_J$，原书用 logistic 模型：

$$
\operatorname{logit}\{\pi_T(d)\}=\mu_T+\beta_T d,
\qquad
\pi_T(d)=\Pr(Y_T=1\mid d),
\tag{12.1}
$$

其中 $\mu_T$ 与 $\beta_T$ 是未知参数。

三个要点：

1. **这是线性剂量效应**，不是第 4 章那样的标准化剂量 $x_j$，也不是二次曲线。因此 $\beta_T$ 的数值依赖 $d$ 的单位；本章 $d$ 用 mg/kg，$0.1$–$0.9$ 的尺度会让 $\beta_T$ 看起来很大。
2. **单调性**：若 $\beta_T>0$，毒性概率随剂量单调上升；模型不能描述“先升后降”的毒性。若真实毒性非单调，这个模型会系统性错配。
3. **没有缺失**：$Y_T$ 总被观测，所以似然里只有 Bernoulli 项，不需要为毒性写删失项。

### 12.2.2 疗效与退出的共享脆弱性模型

设第 $i$ 位患者的疗效时间为 $t_{E,i}$，退出时间为 $t_{D,i}$。给定剂量 $d_{[i]}$，原书假定条件风险函数

$$
h_E(t_{E,i}\mid d_{[i]},\zeta_i)
=\lambda\exp\{\zeta_i I(r_n>r_{\min})+\beta_{E,1}d_{[i]}+\beta_{E,2}d_{[i]}^2\},
\tag{12.2}
$$

$$
h_D(t_{D,i}\mid d_{[i]},\zeta_i)
=\gamma\exp\{(\alpha\zeta_i+\beta_D d_{[i]})I(r_n>r_{\min})\},
\tag{12.3}
$$

其中：

- $\lambda$ 与 $\gamma$ 是基线风险；
- $\beta_{E,1},\beta_{E,2}$ 描述剂量对疗效风险的影响；二次项 $\beta_{E,2}d^2$ 允许单峰或平台形的剂量–疗效曲线（例如生物制品）；
- $\beta_D$ 描述剂量对退出风险的影响；
- $\zeta_i$ 是第 $i$ 位患者的共享脆弱性，$\{\zeta_i\}\sim_{\mathrm{iid}}N(0,\sigma^2)$；
- $\alpha$ 控制疗效时间与退出时间的关联方向：$\alpha>0$ 为正相关，$\alpha<0$ 为负相关，$\alpha=0$ 为独立；
- $r_n$ 是第 $(n+1)$ 位患者到达时已退出的总人数；
- $r_{\min}$ 是预先设定的正截点，原书建议 $r_{\min}=3$ 或 $4$。

**共享脆弱性是什么意思？** 给定 $\zeta_i$，两个事件条件独立；边际上它们相关。$\zeta_i$ 大时：

- 疗效风险按 $\exp\{\zeta_i\}$ 增大，所以疗效来得更早；
- 退出风险按 $\exp\{\alpha\zeta_i\}$ 变化；若 $\alpha<0$，$\zeta_i$ 大反而使退出风险降低。

因此 $\alpha<0$ 表示“疗效来得早的患者更不容易退出”，也就是“无效者更容易退出”的模型版本。原书模拟取 $\alpha=-1$，正是这个方向。

**为什么不是普通 Cox 模型？** 普通 Cox 模型的协变量与风险集在同一时间尺度上固定；这里的 $r_n$ 随 $n$ 变化，指示函数 $I(r_n>r_{\min})$ 会随着试验进行而从 0 变成 1。所以 (12.2)–(12.3) 是一系列**条件**比例风险模型，每个 $n$ 有自己的“是否启用 frailty”的开关。

**$r_{\min}$ 的作用。** 如果退出者太少（少于 $r_{\min}$），一方面忽略退出对设计影响很小，另一方面稀疏数据也估不准退出模型。因此：

- $r_n\le r_{\min}$ 时，两个风险中的 $\zeta_i$ 项都被关掉，$h_E=\lambda\exp\{\beta_{E,1}d+\beta_{E,2}d^2\}$，$h_D=\gamma$；
- $r_n>r_{\min}$ 时，frailty 与 $\alpha$ 才进入模型。

这是一个“先不建模、够了再建模”的阈值策略，不是统计检验。

**条件风险与边际风险要分清。** 给定 $\zeta$ 时，

$$
S_E(t\mid\zeta,d)=\exp\left[-\lambda t\exp\{\zeta I(r_n>r_{\min})+\beta_{E,1}d+\beta_{E,2}d^2\}\right],
$$

$$
S_D(t\mid\zeta,d)=\exp\left[-\gamma t\exp\{(\alpha\zeta+\beta_D d)I(r_n>r_{\min})\}\right].
$$

边际生存函数要把 $\zeta$ 积掉：$S_E(t\mid d)=\int S_E(t\mid\zeta,d)\phi(\zeta;0,\sigma^2)\,d\zeta$。积分之后，边际风险通常**不再**与剂量成比例；条件 PH + frailty 会产生边际非 PH。这一点在第 12.4.4 节的敏感性分析中很重要：原书用 AFT 模型检查“如果 PH 假设错了会怎样”。

### 交互演示：教程图 12-B　三种疗效风险形状

```html
<div class="viz" data-viz id="viz-12-haz">
  <div class="viz-head">
    <p class="viz-title">教程图 12-B（重画 Figure 12.2）　疗效风险的三种形状</p>
    <p class="viz-sub">原书只给三条曲线、没有给函数或参数；本图用教学函数重画形状：递增、递减、伞形。曲线不是原书数值，只用于理解“风险随时间怎样变化”。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:280px">
        <label>风险形状</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-shape="inc">递增</button>
          <button class="btn" data-shape="dec">递减</button>
          <button class="btn" data-shape="um">伞形</button>
        </div>
      </div>
    </div>
    <div id="fig-12-haz" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-12-haz"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>当前疗效风险 $h_E(t)$</span>
      <span class="item"><span class="swatch" style="border-top:1px dashed var(--ink);background:transparent"></span>教学形状，不是原书参数</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-12-haz");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-12-haz");
    var shape = "inc";
    function h(t, s) {
      if (s === "inc") return .03 + .85 * Math.pow(t / 3, 1.7);
      if (s === "dec") return .35 + .80 * Math.exp(-t / .70);
      // umbrella: fast rise to ~.58, then slow decline to ~.32 at t=3
      var rise = .58 * (1 - Math.exp(-t / .18));
      return rise * (1 - .45 * Math.max(0, t - 1) / 2);
    }
    function draw() {
      var pts = [];
      for (var i = 0; i <= 60; i++) { var t = 3 * i / 60; pts.push([t, h(t, shape)]); }
      var chart = new Chart(host, {
        height: 320, xDomain: [0, 3], yDomain: [0, 1.2],
        xTicks: 6, yTicks: 4,
        xLabel: "时间（月）", yLabel: "疗效风险 $h_E(t)$",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); },
        margin: { top: 22, right: 26, bottom: 46, left: 68 }
      }).setScales([0,3],[0,1.2]).axes();
      chart.line(pts, { color: "var(--series-1)", width: 2.6 });
      chart.dots([[0,h(0,shape)],[1,h(1,shape)],[3,h(3,shape)]], { color: "var(--series-1)", r: 3.5 });
      var name = shape === "inc" ? "递增" : shape === "dec" ? "递减" : "伞形";
      out.innerHTML = "<strong>" + name + "风险：</strong>$h_E(0)=" + h(0,shape).toFixed(3) +
        "$，$h_E(1)=" + h(1,shape).toFixed(3) + "$，$h_E(3)=" + h(3,shape).toFixed(3) +
        "$。<br><span class='muted'>本图是教学构造，参数未校准到 Table 12.1 的边际概率；原书 Figure 12.2 的具体函数与参数未报告。三种形状对应原书敏感性分析的递增、递减、伞形，但不能用本图反推原书柱高。</span>";
    }
    var sb = document.querySelectorAll("#viz-12-haz [data-shape]");
    Array.prototype.forEach.call(sb, function (b) {
      b.addEventListener("click", function () {
        shape = b.getAttribute("data-shape");
        Array.prototype.forEach.call(sb, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```


### 12.2.3 疗效概率 $\pi_E(d)$

原书把剂量 $d$ 的疗效定义为随访时间 $\tau$ 内的应答概率：

$$
\pi_E(d)=\Pr(t_{E,i}\le\tau\mid d).
$$

在共享脆弱性模型下，这个概率是 frailty 的混合：

$$
\pi_E(d)
=\int_{-\infty}^{\infty}
\left[1-\exp\left\{-\lambda\tau
\exp\left(\zeta I(r_n>r_{\min})+\beta_{E,1}d+\beta_{E,2}d^2\right)\right\}\right]
\phi(\zeta;0,\sigma^2)\,d\zeta.
$$

这个式子不是原书编号公式，而是把“$\pi_E(d)=\Pr(t_E\le\tau\mid d)$”与 (12.2) 的条件生存函数合起来的直接推论（教学补充）。

- 若 $r_n\le r_{\min}$，$\zeta$ 项被关掉，积分里的被积函数不含 $\zeta$，积分等于 1，$\pi_E(d)=1-\exp\{-\lambda\tau e^{\beta_{E,1}d+\beta_{E,2}d^2}\}$。
- 若 $r_n>r_{\min}$，$\pi_E(d)$ 是“对 frailty 平均后的应答概率”，通常大于把 $\zeta=0$ 代入的条件概率。原因是 $1-e^{-x}$ 对 $x$ 是凹函数，Jensen 不等式给出 $E[1-e^{-X}]\ge 1-e^{-E[X]}$；而 $X=\lambda\tau e^{\zeta+\cdots}$ 的均值大于 $e^{0+\cdots}$。

用教学参数（$\lambda=.05$、$\tau=3$、$\beta_{E,1}=.50$、$\beta_{E,2}=-.20$、$\sigma=.50$）算一个数值例：

| 剂量 $d$ | 混合 $\pi_E(d)$ | 令 $\zeta=0$ 的条件值 | 差 |
|---:|---:|---:|---:|
| 0.1 | .1597 | .1456 | +.0141 |
| 0.3 | .1721 | .1573 | +.0148 |
| 0.5 | .1828 | .1674 | +.0153 |
| 0.7 | .1913 | .1755 | +.0158 |
| 0.9 | .1974 | .1813 | +.0160 |

**这不是原书模拟真值**，而是用 R 脚本第 5 节的参数做的教学示意。它只说明“混合后的 $\pi_E$ 比条件值高”，不说明真实试验中差多少。

### 12.2.4 观测时间与两类删失

第 $i$ 位患者的观测时间是

$$
t^o_{E,i}=\min(t_{E,i},t_{D,i},c_i),
\qquad
t^o_{D,i}=\min(t_{D,i},c_i),
$$

删失指示为

$$
\epsilon_{E,i}=I\big(t_{E,i}\le\min(t_{D,i},c_i)\big),
\qquad
\epsilon_{D,i}=I(t_{D,i}\le c_i),
$$

其中 $c_i$ 是行政删失时间（例如数据截止）。

四种组合：

| $\epsilon_E$ | $\epsilon_D$ | 含义 | 似然因子 |
|---:|---:|---|---|
| 1 | 1 | 疗效与退出都观察到 | 两个密度 |
| 1 | 0 | 疗效观察到；退出被行政删失 | 疗效密度 + 退出生存 |
| 0 | 1 | 疗效被退出删失；退出观察到 | 疗效生存 + 退出密度 |
| 0 | 0 | 两者都被行政删失 | 两个生存 |

**“退出可以删失疗效，反过来不行。”** 若退出发生在疗效之前，$t_E$ 被右删失；若疗效先发生，退出时间 $t_D$ 仍然可以观察到（除非被行政删失）。因此 $t_D$ 不是“被疗效删失”的竞争风险，而是与 $t_E$ 并列的另一个事件时间。这一点容易误解：不要把 $t_E$ 与 $t_D$ 写成“谁先发生谁删失谁”的对称竞争风险；模型是两个风险同时作用，谁先发生不影响另一个事件的观测。

### 12.2.5 单例患者的似然

原书给出的似然为

$$
L(\mathcal D_{[i]}\mid\theta)
=\int f(y_{T,i}\mid\theta)\,
f(t^o_{E,i},t^o_{D,i}\mid\zeta_i,\theta)\,
f(\zeta_i)\,d\zeta_i,
$$

其中

$$
f(y_{T,i}\mid\theta)
=\frac{\exp\{y_{T,i}(\mu_T+\beta_T d_{[i]})\}}
{1+\exp(\mu_T+\beta_T d_{[i]})},
$$

以及

$$
f(t^o_{E,i},t^o_{D,i}\mid\zeta_i,\theta)
=
\big[h_E(t^o_{E,i})\big]^{\epsilon_{E,i}}
\exp\{-h_E(t^o_{E,i})\,t^o_{E,i}\}
\big[h_D(t^o_{D,i})\big]^{\epsilon_{D,i}}
\exp\{-h_D(t^o_{D,i})\,t^o_{D,i}\}.
$$

这里 $h_E,h_D$ 都按 (12.2)–(12.3) 计算，含 $\zeta_i$ 与指示函数。若 $\epsilon=0$，密度因子 $h^0=1$，只剩生存项；若 $\epsilon=1$，就是“密度 × 生存”。

**参数向量。** 原书把

$$
\theta=(\lambda,\gamma,\beta_{E,1},\beta_{E,2},\beta_D,\mu_T,\beta_T,\zeta_i,\sigma^2,\alpha)
$$

列为参数向量。严格说，$\zeta_i$ 是随机效应，已经在似然里被积分掉，不是与 $\lambda,\gamma$ 同级的固定参数。写成参数向量时保留 $\zeta_i$ 只是记号上的方便；实际后验里没有它（问题 121）。

用 R 脚本第 4 节的教学参数（$\lambda=.05$、$\gamma=.10$、$\beta_{E,1}=.50$、$\beta_{E,2}=-.20$、$\beta_D=.30$、$\alpha=-1$、$\sigma=.50$、$d=.50$、$\tau=3$、$c=6$、$r_n=5>r_{\min}=3$、$y_T=1$）算四种组合：

| 组合 | 积分后的 $L$ | 令 $\zeta=0$ 的 $L_0$ | $L/L_0$ |
|---|---:|---:|---:|
| 疗效与退出都观察到 | $1.2892\times10^{-3}$ | $1.3455\times10^{-3}$ | .9582 |
| 疗效观察到、退出被行政删失 | $1.1375\times10^{-2}$ | $9.1796\times10^{-3}$ | 1.2392 |
| 疗效被退出删失、退出观察到 | $1.7871\times10^{-2}$ | $1.8344\times10^{-2}$ | .9742 |
| 两者都被行政删失 | $9.9203\times10^{-2}$ | $1.1076\times10^{-1}$ | .8957 |

**这些数字是教学构造，不是原书模拟。** 它们只说明：积分掉 $\zeta$ 与把 $\zeta$ 固定为 0 的似然不一样；差异随删失组合变化。R 脚本用 $[-4\sigma,4\sigma]$ 截断积分，避免极端 $\zeta$ 造成的数值溢出；这个截断是数值实现，不是模型假设。

### 12.2.6 先验与后验：原书没有给全

本章只给模型与算法，**没有给出先验分布**，也没有给 MCMC 的抽样方案。原书在 12.2 节末尾写“更多细节见 Guo and Yuan (2015)”。因此：

- 读者无法仅凭本章复现 Table 12.1 的模拟；
- 读者也不知道 $\lambda,\gamma,\beta_{E,1},\beta_{E,2},\beta_D,\sigma^2,\alpha$ 的先验是什么；
- 读者更不知道 $\zeta_i$ 的抽样是 Gibbs、Metropolis 还是别的算法。

**教学补充：如果自己实现，需要哪些先验？** 一个可用的教学方案是：

- $\lambda,\gamma$ 取 log-normal 或 Gamma，保证正；
- $\beta_{E,1},\beta_{E,2},\beta_D,\mu_T,\beta_T$ 取 Normal；
- $\sigma$ 取 half-Normal 或 Gamma，$\sigma^2$ 取 inverse-Gamma；
- $\alpha$ 取 Normal 并截断到合理范围（例如 $[-2,2]$）。

这只是**教学补充**，不是原书设定，也不能用来声称复现了 Table 12.1。真正实现时，先验必须与剂量尺度、随访窗 $\tau$、 accrual 速率一起校准；否则后验会被先验主导。

### 交互演示：教程图 12-C　共享脆弱性下的疗效–退出关联

```html
<div class="viz" data-viz id="viz-12-frailty">
  <div class="viz-head">
    <p class="viz-title">教程图 12-C（教学构造）　共享 $\zeta$ 怎样制造关联</p>
    <p class="viz-sub">从 $t_E\sim\mathrm{Exp}(\lambda_e e^{\zeta})$、$t_D\sim\mathrm{Exp}(\gamma_d e^{\alpha\zeta})$ 生成教学样本，$\zeta\sim N(0,\sigma^2)$。拖动 $\alpha$ 与 $\sigma$，看散点相关方向怎样变化。$\alpha>0$ 为正相关、$\alpha<0$ 为负相关；$\sigma=0$ 时没有 frailty，两个时间独立。参数不是原书模拟设定。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="al-12">关联方向 $\alpha$ <output id="al-12-out">-1.0</output></label>
        <input type="range" id="al-12" min="-1.5" max="1.5" step="0.1" value="-1.0">
      </div>
      <div class="ctl">
        <label for="sg-12">frailty 标准差 $\sigma$ <output id="sg-12-out">0.50</output></label>
        <input type="range" id="sg-12" min="0" max="1" step="0.05" value="0.50">
      </div>
    </div>
    <div id="fig-12-frailty" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-12-frailty"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>教学样本（一对 $t_E,t_D$）</span>
      <span class="item"><span class="swatch" style="border-top:1px dashed var(--ink);background:transparent"></span>$t_E=t_D$ 参考线</span>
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
  function norm(rng) {
    var u = Math.max(rng(), 1e-9), v = rng();
    return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
  }
  function corr(a, b) {
    var n = a.length, ma = 0, mb = 0;
    for (var i = 0; i < n; i++) { ma += a[i]; mb += b[i]; }
    ma /= n; mb /= n;
    var sa = 0, sb = 0, sab = 0;
    for (var j = 0; j < n; j++) {
      var da = a[j] - ma, db = b[j] - mb;
      sa += da * da; sb += db * db; sab += da * db;
    }
    return sab / Math.sqrt(sa * sb);
    }
  function init() {
    var host = document.getElementById("fig-12-frailty");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-12-frailty");
    var alIn = document.getElementById("al-12"), alOut = document.getElementById("al-12-out");
    var sgIn = document.getElementById("sg-12"), sgOut = document.getElementById("sg-12-out");
    function draw() {
      var al = +alIn.value, sg = +sgIn.value;
      alOut.value = al.toFixed(1); sgOut.value = sg.toFixed(2);
      var rng = mulberry32(20261115);
      var pts = [], te = [], td = [], before = 0;
      for (var i = 0; i < 700; i++) {
        var z = norm(rng) * sg;
        var u = Math.max(rng(), 1e-9), v = Math.max(rng(), 1e-9);
        var tE = -Math.log(u) / (.70 * Math.exp(z));
        var tD = -Math.log(v) / (.50 * Math.exp(al * z));
        if (tE <= 6 && tD <= 6) {
          pts.push([tE, tD]); te.push(tE); td.push(tD);
          if (tE < tD) before++;
        }
      }
      var r = corr(te, td);
      var chart = new Chart(host, {
        height: 340, xDomain: [0, 6], yDomain: [0, 6],
        xTicks: 6, yTicks: 6,
        xLabel: "疗效时间 $t_E$（月）", yLabel: "退出时间 $t_D$（月）",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); },
        margin: { top: 22, right: 24, bottom: 46, left: 66 }
      }).setScales([0,6],[0,6]).axes();
      chart.line([[0,0],[6,6]], { color: "var(--line-strong)", width: 1, dash: "4 4" });
      chart.dots(pts, { color: "var(--series-1)", r: 2.5, ring: false });
      var name = al > .05 ? "正相关" : al < -.05 ? "负相关" : "近似独立";
      out.innerHTML = "<strong>$\\alpha=" + al.toFixed(1) + "$，$\\sigma=" + sg.toFixed(2) +
        "$：</strong>样本 $r(t_E,t_D)=" + r.toFixed(3) + "$（" + name + "）；$t_E$ 早于 $t_D$ 的比例 " +
        (100*before/pts.length).toFixed(1) + "%。绘图保留 " + pts.length +
        " 对（任一超过 6 月的对已剔除）。<br><span class='muted'>教学构造：$\\lambda_e=.70$、$\\gamma_d=.50$，固定随机数种子；样本相关系数受剔除与随机波动影响。原书用 $\\alpha=-1$，即“疗效早的患者更不容易退出”的方向。本图不是原书 Figure 12.1–12.3 的任何一张。</span>";
    }
    alIn.addEventListener("input", draw); sgIn.addEventListener("input", draw); draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```


---

## 12.3 剂量探索算法

### 12.3.1 启动规则：先用 3+3 式规则收集初步数据

模型基算法在试验一开始不可靠：不知道 $\lambda,\gamma$，不知道 $\beta$ 的方向，也不知道退出的规模。因此原书先用一个**基于规则的启动程序**，等有了一点数据再切到模型。

规则如下。试验从最低剂量 $d_1$ 开始，第一队列 3 例。在当前剂量 $d_j$：

1. **$\ge2/3$ 出现毒性**：切换到模型基剂量探索，从 $d_{j-1}$ 启动。若 $d_j=d_1$（已经在最低剂量），则终止试验。
2. **$1/3$ 出现毒性**：切换到模型基剂量探索，从 $d_j$ 启动。
3. **$0/3$ 出现毒性**：下一剂量为 $d_{j+1}$。若 $d_j=d_J$（已经最高），则切换到模型基剂量探索，从 $d_J$ 启动。
4. **启动期患者必须完整随访**：要等到疗效或退出被判定后，才能使用模型基算法。

**为什么第 4 条重要？** 模型基算法需要 $t^o_{E,i},t^o_{D,i},\epsilon_{E,i},\epsilon_{D,i}$；如果启动期患者的随访还没结束，这些观测还不存在，算法就没有数据可用。对照设计的 EffTox 也有类似的“暂停入组等结局”问题（12.4.3 节）。

**这是 3+3 吗？** 规则形式像 3+3，但有一个关键差别：2/3 毒性时它**不直接降到 $d_{j-1}$ 再做一队列**，而是把后续全部交给模型；0/3 时它继续升一档，直到最高或出现毒性。因此它只是“启动器”，不是完整的 3+3 设计。

### 12.3.2 可接受集 (12.4)–(12.5)

给定最低疗效 $\underline\pi_E$ 与最高毒性 $\bar\pi_T$，可接受剂量集 $\mathcal A$ 是同时满足

$$
\Pr\big(\pi_E(d)>\underline\pi_E\mid\mathcal D_n\big)
>a_E+b_E\frac{n}{N}
\tag{12.4}
$$

与

$$
\Pr\big(\pi_T(d)<\bar\pi_T\mid\mathcal D_n\big)
>a_T+b_T\frac{n}{N}
\tag{12.5}
$$

的剂量集合。

四个调节参数 $a_E,b_E,a_T,b_T$ 是非负的，通过模拟校准。$n$ 是当前已入组患者数，$N$ 是最大样本量。

**自适应截点。** 因为试验早期 $\pi_T(d)$ 与 $\pi_E(d)$ 的后验很不可靠，截点在早期设得很低，让算法敢于探索；随着 $n$ 增大，截点升高，要求越来越强的后验证据。以本章模拟参数 $a_E=a_T=.035$、$b_E=.085$、$b_T=.095$、$N=51$ 代入：

| $n/N$ | 疗效截点 $a_E+b_E n/N$ | 毒性截点 $a_T+b_T n/N$ |
|---:|---:|---:|
| 0 | .0350 | .0350 |
| .25 | .0563 | .0588 |
| .50 | .0775 | .0825 |
| .75 | .0988 | .1063 |
| 1 | .1200 | .1300 |

截点是 $n$ 的线性函数，**不是** $n/N$ 的非线性函数；它在 $n=0$ 时等于 $a$，在 $n=N$ 时等于 $a+b$。注意 $b_T>b_E$，所以毒性门控比疗效门控收紧得更快。

**与第 11 章、第 9 章的关系。** 第 11 章的 (11.4)/(11.5) 是同一形式：$\psi_E>p_E(n)$、$\psi_T>p_T(n)$。本章把 $p(n)$ 明确写成线性截点，并给出调节参数。两章的自适应逻辑相同，只是参数化不同。

**边界约定。** (12.4) 与 (12.5) 都用严格不等号 `$>$`。若后验概率恰好等于截点，该剂量不可接受。实际实现要显式处理这个边界，否则浮点误差会让结果在边界附近抖动。

### 交互演示：教程图 12-E　自适应截点随样本量收紧

```html
<div class="viz" data-viz id="viz-12-cut">
  <div class="viz-head">
    <p class="viz-title">教程图 12-E（重画 (12.4)–(12.5)）　自适应后验截点</p>
    <p class="viz-sub">两条线分别是疗效门控 $a_E+b_E n/N$ 与毒性门控 $a_T+b_T n/N$。拖动 $n/N$，观察截点怎样从 .035 上升到 .120/.130。参数取自原书 12.4 节；公式是原书 (12.4)–(12.5)，不是模拟输出。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="cut-12">当前样本量比例 <span class="mono">n/N</span> <output id="cut-12-out">0.50</output></label>
        <input type="range" id="cut-12" min="0" max="1" step="0.01" value="0.5">
      </div>
    </div>
    <div id="fig-12-cut" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-12-cut"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>疗效截点 $a_E+b_E n/N$</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>毒性截点 $a_T+b_T n/N$</span>
      <span class="item"><span class="swatch" style="background:var(--ink)"></span>当前 $n/N$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-12-cut");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-12-cut");
    var inp = document.getElementById("cut-12"), outp = document.getElementById("cut-12-out");
    var aE = .035, bE = .085, aT = .035, bT = .095;
    function draw() {
      var fr = +inp.value;
      outp.value = fr.toFixed(2);
      var chart = new Chart(host, {
        height: 320, xDomain: [0, 1], yDomain: [0, .16],
        xTicks: 5, yTickValues: [0,.04,.08,.12,.16],
        xLabel: "n/N", yLabel: "后验概率截点",
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(2); },
        margin: { top: 22, right: 26, bottom: 46, left: 68 }
      }).setScales([0,1],[0,.16]).axes();
      chart.line([[0,aE],[1,aE+bE]], { color: "var(--series-1)", width: 2.4 });
      chart.line([[0,aT],[1,aT+bT]], { color: "var(--series-5)", width: 2.4, dash: "6 4" });
      chart.vline(fr, { color: "var(--ink)", dash: "4 4" });
      var ce = aE + bE*fr, ct = aT + bT*fr;
      chart.dots([[fr,ce]], { color: "var(--series-1)", r: 4.5 });
      chart.dots([[fr,ct]], { color: "var(--series-5)", r: 4.5 });
      chart.text(chart.x(fr)+8, chart.y(ce)-11, "疗效 " + ce.toFixed(3), { anchor: "start", size: 9, color: "var(--series-1)" });
      chart.text(chart.x(fr)+8, chart.y(ct)+12, "毒性 " + ct.toFixed(3), { anchor: "start", size: 9, color: "var(--series-5)" });
      out.innerHTML = "<strong>当前 $n/N=" + fr.toFixed(2) + "$：</strong>疗效截点 $a_E+b_E n/N=" +
        ce.toFixed(4) + "$；毒性截点 $a_T+b_T n/N=" + ct.toFixed(4) +
        "$。两者在 $n=0$ 时都是 .035，在 $n=N$ 时分别是 .120 与 .130。<br><span class='muted'>截点越高，后验证据要求越严；毒性门控收紧得更快（$b_T=.095>b_E=.085$）。参数取自原书模拟，但后验概率本身仍取决于模型与先验。</span>";
    }
    inp.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```


### 12.3.3 模型基算法的三步

设 $d_h$ 是当前已试用的最高剂量，$p_c$ 是剂量递增界值。基于前 $k$ 个队列的数据，第 $(k+1)$ 个队列的分配是：

1. **递增检查**：若 $\Pr(\pi_T(d_h)<\bar\pi_T\mid\text{data})>p_c$ 且 $d_h\ne d_J$，则升一档，把第 $(k+1)$ 个队列分配到 $d_{h+1}$。
2. **否则全局选优**：把队列分配到 $\mathcal A$ 中使 $\pi_E(d)$ 最大的剂量。若 $\mathcal A$ 为空，终止试验。
3. **收尾**：达到最大样本量 $N$ 后，在 $\mathcal A$ 中选 $\pi_E(d)$ 估计最大的剂量作为最终推荐剂量。

**为什么先检查“能否升”，而不是直接在 $\mathcal A$ 里选最优？** 因为 $\mathcal A$ 是基于后验的集合，早期后验可能把高剂量误判为可接受；若直接选 $\mathcal A$ 中最优，算法可能一下子跳到高剂量。递增检查多了一道“当前最高剂量的毒性证据够不够”的门槛，是一种保守化。$p_c$ 越大，递增越难。

**与贪心设计的区别。** 第 11 章的设计 2 是全局贪心：每步都选当前后验 $\pi_E$ 最大的可接受剂量。本章的算法在“能升则升”和“否则选最优”之间切换，不是纯贪心；更接近“受控递增 + 全局选优”。这也是它能避免第 11 章设计 2 在中间剂量最优时被端点吸住的原因之一。

**终止规则有两个层次**：$\mathcal A$ 为空时提前终止；达到 $N$ 时正常终止并选最终剂量。原书没有说明“最终剂量”是否要求 $\Pr(\pi_E(d)>\underline\pi_E)$ 仍满足 (12.4)；按字面，它只要求 $d\in\mathcal A$，而 $\mathcal A$ 本身已含 (12.4)。但若是最后一次分配之后 $\mathcal A$ 变空，最终剂量就无法定义——这个边界原书没有讨论（问题 122）。

---

## 12.4 模拟研究

### 12.4.1 设置

本章模拟用 plerixafor 案例的五个剂量 $0.1,0.3,0.5,0.7,0.9$，最大样本量 $N=51$，可接受界值 $\bar\pi_T=.30$、$\underline\pi_E=.25$。疗效随访窗 $\tau=3$ 个月，患者入组服从速率每月 3 例的泊松过程。$\alpha=-1$，使疗效概率低的患者更容易退出。概率截点 $p_c=.5$，$a_T=.035$、$b_T=.095$、$a_E=.035$、$b_E=.085$。

**未报告的关键参数。** 原书只说“模拟”，没有给：

- $\lambda,\gamma$ 的基线风险；
- $\beta_{E,1},\beta_{E,2},\beta_D$ 的真值；
- $\sigma^2$ 与 $\zeta_i$ 的分布细节（只给 $\zeta_i\sim N(0,\sigma^2)$，没给 $\sigma$）；
- 先验；
- 退出率 30%/50% 是怎样由参数生成的；
- $r_{\min}$ 取 3 还是 4；
- 每个情景模拟多少次。

因此 Table 12.1 的数值**不能从本章独立复现**，只能作为报告值转录。这是本章最大的复现缺口（问题 123）。

### 交互演示：教程图 12-A　剂量–反应与目标剂量

```html
<div class="viz" data-viz id="viz-12-dose">
  <div class="viz-head">
    <p class="viz-title">教程图 12-A（重画 Figure 12.1）　两个情景的剂量–反应曲线</p>
    <p class="viz-sub">实线是疗效 $\pi_E(d)$，虚线是毒性 $\pi_T(d)$，圆圈是目标剂量。五个点全部转录自 Table 12.1 的 $(\pi_E,\pi_T)$；原图就是把这些点连成折线。水平虚线标出 $\pi_E=.25$ 与 $\pi_T=.30$ 两条门控。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:240px">
        <label>情景</label>
        <div style="display:flex;gap:6px;margin-top:5px">
          <button class="btn on" data-scen="0">情景 1</button>
          <button class="btn" data-scen="1">情景 2</button>
        </div>
      </div>
    </div>
    <div id="fig-12-dose" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-12-dose"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>疗效 $\pi_E(d)$</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>毒性 $\pi_T(d)$</span>
      <span class="item"><span class="swatch" style="background:var(--ink)"></span>目标剂量</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-12-dose");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-12-dose");
    var PE = [[.21,.26,.32,.38,.46], [.30,.36,.43,.51,.60]];
    var PT = [[.01,.04,.10,.23,.47], [.01,.05,.17,.45,.77]];
    var target = [4,3];
    var scen = 0;
    function draw() {
      var chart = new Chart(host, {
        height: 340, xDomain: [0.5, 5.5], yDomain: [0, .9],
        xTickValues: [1,2,3,4,5], yTicks: 5,
        xLabel: "剂量档（1 = 0.1 … 5 = 0.9 mg/kg）", yLabel: "概率",
        xFormat: function (v) { return String(v); },
        yFormat: function (v) { return v.toFixed(1); },
        margin: { top: 22, right: 26, bottom: 54, left: 66 }
      }).setScales([0.5,5.5],[0,.9]).axes();
      chart.hline(.25, { label: "疗效下限 .25", color: "var(--series-2)", dash: "5 4" });
      chart.hline(.30, { label: "毒性上限 .30", color: "var(--series-5)", dash: "5 4" });
      var pe = PE[scen].map(function (v, i) { return [i+1, v]; });
      var pt = PT[scen].map(function (v, i) { return [i+1, v]; });
      chart.line(pe, { color: "var(--series-1)", width: 2.4 });
      chart.line(pt, { color: "var(--series-5)", width: 2.4, dash: "6 4" });
      chart.dots(pe, { color: "var(--series-1)", r: 4 });
      chart.dots(pt, { color: "var(--series-5)", r: 4 });
      var t = target[scen], p = PE[scen][t-1];
      chart.dots([[t,p]], { color: "var(--ink)", r: 8, ring: false });
      chart.dots([[t,p]], { color: "var(--surface-1)", r: 5, ring: false });
      chart.text(chart.x(t) + 10, chart.y(p) - 12, "目标 d" + t, { anchor: "start", size: 10, color: "var(--ink)" });
      var acc = [];
      for (var j = 0; j < 5; j++) if (PE[scen][j] >= .25 && PT[scen][j] <= .30) acc.push(j+1);
      out.innerHTML = "<strong>情景 " + (scen+1) + "：</strong>可接受剂量为 " + acc.map(function (j) { return "d" + j; }).join("、") +
        "；目标剂量 d" + t + "，其 $\\pi_E=" + PE[scen][t-1].toFixed(2) + "$、$\\pi_T=" + PT[scen][t-1].toFixed(2) +
        "$。$d_1$ 的疗效 " + PE[scen][0].toFixed(2) + (PE[scen][0] < .25 ? " 低于 .25，不可接受；" : " 不低于 .25；") +
        "最高剂量 $d_5$ 的毒性 " + PT[scen][4].toFixed(2) + " 超过 .30，不可接受。<br><span class='muted'>点值转录自 Table 12.1；连线方式按原图 Figure 12.1 的折线，不额外平滑。目标剂量是“可接受剂量中真疗效最高者”，不是“真疗效最高者”。</span>";
    }
    var sb = document.querySelectorAll("#viz-12-dose [data-scen]");
    Array.prototype.forEach.call(sb, function (b) {
      b.addEventListener("click", function () {
        scen = +b.getAttribute("data-scen");
        Array.prototype.forEach.call(sb, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```


### 12.4.2 Table 12.1 的读法

Table 12.1 有四个区块：情景 1/2 各有 30%/50% 两档退出率，每档比较 EffTox-drop 与 EffTox。每格是“选中比例（平均受治患者数）”。

情景 1 的真实概率：

| 剂量 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| $\pi_E$ | .21 | .26 | .32 | .38 | .46 |
| $\pi_T$ | .01 | .04 | .10 | .23 | .47 |

可接受剂量是 $d_2,d_3,d_4$（$d_5$ 的毒性 .47 超过 .30；$d_1$ 的疗效 .21 低于 .25）。其中疗效最高的是 $d_4$，所以目标是 $d_4$。

情景 2：

| 剂量 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| $\pi_E$ | .30 | .36 | .43 | .51 | .60 |
| $\pi_T$ | .01 | .05 | .17 | .45 | .77 |

可接受剂量是 $d_1,d_2,d_3$（$d_4,d_5$ 的毒性都超过 .30）。疗效最高的是 $d_3$，所以目标是 $d_3$。

**注意情景 2 的“目标”不是最高剂量。** $d_4,d_5$ 的疗效更高（.51、.60），但毒性不可接受。这是 Ⅰ–Ⅱ 期设计的核心：目标不是“最有效”，而是“在毒性约束下最有效”。

Table 12.1 全文（照录原书，粗体为目标剂量）：

| 情景 | 设计 | 1 | 2 | 3 | 4 | 5 |
|---|---|---:|---:|---:|---:|---:|
| S1（30% 退出） | EffTox-drop | 1.6 (3.8) | 8.2 (6.4) | 18.0 (10.1) | **61.8 (21.2)** | 7.9 (8.7) |
| S1（30% 退出） | EffTox | 1.6 (3.9) | 11.2 (7.4) | 26.9 (12.1) | **54.7 (18.9)** | 4.0 (8.2) |
| S1（50% 退出） | EffTox-drop | 1.1 (3.7) | 6.9 (6.1) | 20.2 (10.5) | **62.9 (21.7)** | 7.1 (8.5) |
| S1（50% 退出） | EffTox | 3.0 (4.7) | 15.0 (8.6) | 29.2 (12.7) | **44.0 (17.0)** | 5.2 (7.2) |
| S2（30% 退出） | EffTox-drop | 2.1 (4.0) | 10.8 (7.9) | **74.5 (25.5)** | 11.8 (12.2) | 0.1 (1.2) |
| S2（30% 退出） | EffTox | 2.9 (4.2) | 16.4 (9.7) | **74.3 (24.1)** | 5.7 (10.8) | 0.0 (1.9) |
| S2（50% 退出） | EffTox-drop | 2.4 (4.1) | 13.7 (8.8) | **71.7 (24.8)** | 11.6 (11.8) | 0.0 (1.2) |
| S2（50% 退出） | EffTox | 4.7 (5.2) | 27.9 (13.5) | **62.1 (21.5)** | 4.0 (8.6) | 0.0 (1.7) |

三条读数：

1. **情景 1，30% 退出**：EffTox-drop 在 $d_4$ 的选中比例是 61.8%，EffTox 是 54.7%；两者总和接近 100，但 EffTox 把更多质量放在 $d_3$（26.9% 对 18.0%）。原书说 EffTox“过于保守、经常选 $d_3$”。这与“把退出当无疗效”造成的低剂量偏置一致。
2. **情景 1，50% 退出**：差距扩大。EffTox-drop 在 $d_4$ 的选中比例 62.9%，EffTox 只有 44.0%；EffTox 在 $d_1,d_2,d_3$ 的比例都更高。退出率越高，“把退出填 0”的偏置越大。
3. **情景 2，30% 退出**：两者几乎相同（74.5% 对 74.3%）。原书解释：情景 2 的退出主要发生在高毒性剂量，而目标剂量 $d_3$ 的毒性 .17 还不算高，退出较少，所以“填 0”对目标剂量影响不大。退出率 50% 时 EffTox 才明显退步（62.1% 对 71.7%），并更多选 $d_2$（27.9%）。

**行和的算术。** 每行选中比例合计在 96.4–99.4 之间，不是 100；患者数合计在 50.2–50.8 之间，不是 51。原书没有解释差额（可能是四舍五入 + 提前停止 + 未选中任何剂量）。R 脚本第 1 节逐行打印了这些和（问题 124）。

### 交互演示：教程图 12-D　Table 12.1 的选中比例与受治患者数

```html
<div class="viz" data-viz id="viz-12-table">
  <div class="viz-head">
    <p class="viz-title">教程图 12-D（重画 Table 12.1）　两种设计的剂量分配</p>
    <p class="viz-sub">选择情景、退出率与指标，比较 EffTox-drop 与 EffTox 在各剂量档的选中比例或平均受治患者数。数值全部转录自原书 Table 12.1；目标剂量用粗框标出（情景 1 为 $d_4$，情景 2 为 $d_3$）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:240px">
        <label>情景</label>
        <div style="display:flex;gap:6px;margin-top:5px">
          <button class="btn on" data-scen="0">1</button>
          <button class="btn" data-scen="1">2</button>
        </div>
      </div>
      <div class="ctl" style="min-width:240px">
        <label>退出率</label>
        <div style="display:flex;gap:6px;margin-top:5px">
          <button class="btn on" data-drop="0">30%</button>
          <button class="btn" data-drop="1">50%</button>
        </div>
      </div>
      <div class="ctl" style="min-width:280px">
        <label>指标</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-metric="sel">选中比例 %</button>
          <button class="btn" data-metric="pat">平均受治患者数</button>
        </div>
      </div>
    </div>
    <div id="fig-12-table" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-12-table"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>EffTox-drop</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>EffTox</span>
      <span class="item"><span class="swatch" style="background:var(--ink)"></span>目标剂量粗框</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-12-table");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-12-table");
    var SEL = [
      [[ [1.6,8.2,18.0,61.8,7.9], [1.6,11.2,26.9,54.7,4.0] ],
       [ [1.1,6.9,20.2,62.9,7.1], [3.0,15.0,29.2,44.0,5.2] ]],
      [[ [2.1,10.8,74.5,11.8,0.1], [2.9,16.4,74.3,5.7,0.0] ],
       [ [2.4,13.7,71.7,11.6,0.0], [4.7,27.9,62.1,4.0,0.0] ]]
    ];
    var PAT = [
      [[ [3.8,6.4,10.1,21.2,8.7], [3.9,7.4,12.1,18.9,8.2] ],
       [ [3.7,6.1,10.5,21.7,8.5], [4.7,8.6,12.7,17.0,7.2] ]],
      [[ [4.0,7.9,25.5,12.2,1.2], [4.2,9.7,24.1,10.8,1.9] ],
       [ [4.1,8.8,24.8,11.8,1.2], [5.2,13.5,21.5,8.6,1.7] ]]
    ];
    var target = [4,3];
    var scen = 0, drop = 0, metric = "sel";
    function draw() {
      var data = (metric === "sel" ? SEL : PAT)[scen][drop];
      var yMax = metric === "sel" ? 100 : 30;
      var chart = new Chart(host, {
        height: 330, xDomain: [0.5, 5.5], yDomain: [0, yMax],
        xTickValues: [1,2,3,4,5], yTicks: 5,
        xLabel: "剂量档（1 = 0.1 … 5 = 0.9 mg/kg）",
        yLabel: metric === "sel" ? "选中比例 %" : "平均受治患者数",
        xFormat: function (v) { return String(v); },
        yFormat: function (v) { return metric === "sel" ? v.toFixed(0) : v.toFixed(1); },
        margin: { top: 24, right: 24, bottom: 54, left: 70 }
      }).setScales([0.5,5.5],[0,yMax]).axes();
      for (var i = 0; i < 5; i++) {
        var x0 = i + 1;
        chart.rect(x0 - .36, 0, .32, data[0][i], { color: "var(--series-1)", opacity: .82 });
        chart.rect(x0 + .04, 0, .32, data[1][i], { color: "var(--series-2)", opacity: .72 });
        chart.text(chart.x(x0 - .20), chart.y(data[0][i]) - 7, data[0][i].toFixed(metric === "sel" ? 1 : 1),
          { anchor: "middle", size: 8.5, color: "var(--ink)" });
        chart.text(chart.x(x0 + .20), chart.y(data[1][i]) - 7, data[1][i].toFixed(metric === "sel" ? 1 : 1),
          { anchor: "middle", size: 8.5, color: "var(--ink)" });
      }
      var t = target[scen];
      chart.rect(t - .43, 0, .86, yMax * .96, { color: "transparent", opacity: 1, stroke: "var(--ink)", strokeWidth: 2, radius: 2 });
      chart.text(chart.x(t), chart.y(yMax * .96) - 9, "目标 d" + t, { anchor: "middle", size: 10 });
      var v0 = data[0][t-1], v1 = data[1][t-1], diff = v0 - v1;
      out.innerHTML = "<strong>情景 " + (scen+1) + "，退出率 " + (drop ? "50" : "30") + "%，指标 " +
        (metric === "sel" ? "选中比例" : "平均受治患者数") + "：</strong>EffTox-drop 在目标 $d_" + t + "$ 为 " +
        v0.toFixed(1) + (metric === "sel" ? "%" : " 例") + "，EffTox 为 " + v1.toFixed(1) +
        (metric === "sel" ? "%" : " 例") + "，差 " + (diff >= 0 ? "+" : "") + diff.toFixed(1) +
        (metric === "sel" ? " 个百分点" : " 例") + "。<br><span class='muted'>数值转录自 Table 12.1；行和不足 100/51 的原书缺口见正文。粗框是整个目标剂量档的比较框。</span>";
    }
    var sb = document.querySelectorAll("#viz-12-table [data-scen]");
    Array.prototype.forEach.call(sb, function (b) {
      b.addEventListener("click", function () {
        scen = +b.getAttribute("data-scen");
        Array.prototype.forEach.call(sb, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    var db = document.querySelectorAll("#viz-12-table [data-drop]");
    Array.prototype.forEach.call(db, function (b) {
      b.addEventListener("click", function () {
        drop = +b.getAttribute("data-drop");
        Array.prototype.forEach.call(db, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    var mb = document.querySelectorAll("#viz-12-table [data-metric]");
    Array.prototype.forEach.call(mb, function (b) {
      b.addEventListener("click", function () {
        metric = b.getAttribute("data-metric");
        Array.prototype.forEach.call(mb, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```


### 12.4.3 试验持续时间：一个原书强调的运行特性

原书给出四个持续时间读数：

| 情景 | EffTox-drop | EffTox |
|---|---:|---:|
| 情景 1 | 23.1 个月 | 超过 32.7 个月 |
| 情景 2 | 26.7 个月 | 超过 40.2 个月 |

EffTox-drop 更短，原因不是它入组更快，而是它**不需要暂停入组**等疗效评估。EffTox 把 $Y_E$ 当二元结局，患者未退出但疗效未评估完时，必须暂停入组等结果；EffTox-drop 把疗效当事件时间，患者可以在疗效尚未判定时继续入组，用 $t^o_E$ 的删失表示“还没看到”。这是“事件时间建模”相对“二元结局”的一个实际优势。

**教学补充：这不是免费的。** 事件时间模型需要更复杂的似然、更多的先验与 MCMC；它把“等待”换成了“建模”。如果随访窗很短、退出很少，事件时间模型的收益可能抵不过实现与计算成本。原书的比较只覆盖“退出多、随访长”的情形，不能外推到所有 Ⅰ–Ⅱ 期试验。

### 12.4.4 敏感性分析：如果 PH 假设错了

原书用**加速失效时间（AFT）模型 + log-logistic 误差**重新生成疗效时间，考虑三种疗效风险形状：

- 递增（风险随时间上升）；
- 递减（风险随时间下降）；
- 伞形（先升后降，或先降后升，取决于参数化；图中中间形状）。

同时让退出风险随时间递增。疗效、毒性与退出的边际概率与 Table 12.1 中 30% 退出的情景匹配。

Figure 12.2 是三条风险曲线（$t\in[0,3]$ 月）：

- 一条从 1.2 左右快速下降，到 3 个月时约 0.30（递减形状）；
- 一条从 0 上升到 3 个月时约 0.87（递增形状）；
- 一条先快速升到约 0.57，再缓慢下降到约 0.42（伞形）。

Figure 12.3 是两个柱图：

- (a) 目标剂量选中比例：情景 1 三根柱约 52%、60%、57%；情景 2 三根柱约 68%、70%、69%；
- (b) 目标剂量平均受治患者数：情景 1 约 19、21、20；情景 2 约 23、25、24。

原书的结论是：EffTox-drop 对 PH 假设的违背是稳健的，目标剂量选中比例与目标剂量处受治患者数在不同风险形状下相近。**但 Figure 12.3 没有数值表**，柱高只能目测到 ±1–2 个百分点/例（问题 125）。教程用图 12-F 按目测值重画，并在图与读数中标明精度，不当作原书数据。

**为什么“PH 错了还稳健”值得强调？** 因为 (12.2)–(12.3) 是比例风险模型；如果真实疗效风险随时间变化（AFT + log-logistic），条件 PH 就是错设。原书用模拟说明：即便错设，目标剂量的选择与患者分配也没有明显恶化。这个结论是经验性的，依赖具体情景与参数；不能推广成“任何 PH 错设都稳健”。

### 交互演示：教程图 12-F　敏感性分析的目测重画

```html
<div class="viz" data-viz id="viz-12-sens">
  <div class="viz-head">
    <p class="viz-title">教程图 12-F（重画 Figure 12.3）　三种疗效风险形状下的结果</p>
    <p class="viz-sub">切换 (a) 目标剂量选中比例与 (b) 目标剂量平均受治患者数，比较两个情景在递增、递减、伞形三种疗效风险下的柱高。原书 Figure 12.3 没有数值表，柱高按目测读取（±1–2 个百分点/例），不是原书精确值。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:320px">
        <label>指标</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-metric="sel">(a) 选中比例 %</button>
          <button class="btn" data-metric="pat">(b) 平均受治患者数</button>
        </div>
      </div>
    </div>
    <div id="fig-12-sens" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-12-sens"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>情景 1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>情景 2</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>柱高为目测近似</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-12-sens");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-12-sens");
    var SEL = [[52, 60, 57], [68, 70, 69]];
    var PAT = [[19, 21, 20], [23, 25, 24]];
    var SHAPES = ["递增", "递减", "伞形"];
    var metric = "sel";
    function draw() {
      var data = metric === "sel" ? SEL : PAT;
      var yMax = metric === "sel" ? 100 : 30;
      var chart = new Chart(host, {
        height: 330, xDomain: [0.5, 3.5], yDomain: [0, yMax],
        xTickValues: [1, 2, 3], yTicks: 5,
        xLabel: "疗效风险形状",
        yLabel: metric === "sel" ? "选中比例 %" : "平均受治患者数",
        xFormat: function (v) { return SHAPES[v - 1]; },
        yFormat: function (v) { return metric === "sel" ? v.toFixed(0) : v.toFixed(1); },
        margin: { top: 24, right: 24, bottom: 54, left: 70 }
      }).setScales([0.5, 3.5], [0, yMax]).axes();
      for (var k = 0; k < 3; k++) {
        var x0 = k + 1;
        chart.rect(x0 - .34, 0, .30, data[0][k], { color: "var(--series-1)", opacity: .82 });
        chart.rect(x0 + .04, 0, .30, data[1][k], { color: "var(--series-2)", opacity: .72 });
        chart.text(chart.x(x0 - .19), chart.y(data[0][k]) - 7, String(data[0][k]),
          { anchor: "middle", size: 9, color: "var(--ink)" });
        chart.text(chart.x(x0 + .19), chart.y(data[1][k]) - 7, String(data[1][k]),
          { anchor: "middle", size: 9, color: "var(--ink)" });
      }
      var unit = metric === "sel" ? "%" : " 例";
      var diffs = [data[0][1] - data[0][0], data[0][2] - data[0][0], data[1][1] - data[1][0], data[1][2] - data[1][0]];
      var maxAbs = Math.max.apply(null, diffs.map(function (v) { return Math.abs(v); }));
      out.innerHTML = "<strong>" + (metric === "sel" ? "(a) 选中比例" : "(b) 平均受治患者数") + "：</strong>" +
        "情景 1 三根柱为 " + data[0].join(" / ") + unit + "，情景 2 为 " + data[1].join(" / ") + unit +
        "。以递增为基准，其余形状的最大偏离为 " + maxAbs + (metric === "sel" ? " 个百分点" : " 例") +
        "。<br><span class='muted'>柱高按原书 Figure 12.3 目测读取（±1–2 个百分点/例），没有数值表；原书只报告「三种风险形状下选中比例与受治患者数相近」的定性结论。本图不能用于精确比较，也不是模拟输出。</span>";
    }
    var mb = document.querySelectorAll("#viz-12-sens [data-metric]");
    Array.prototype.forEach.call(mb, function (b) {
      b.addEventListener("click", function () {
        metric = b.getAttribute("data-metric");
        Array.prototype.forEach.call(mb, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 12.5 案例：一位患者的似然怎样算

这一节把 12.2.5 的似然落到一位患者身上，用 R 脚本第 4 节的**教学参数**走一遍。参数不是原书设定：

$$
\lambda=.05,\ \gamma=.10,\ \beta_{E,1}=.50,\ \beta_{E,2}=-.20,\ \beta_D=.30,\ \alpha=-1,\ \sigma=.50,\ d=.50,\ \tau=3,\ c=6,\ r_n=5>r_{\min}=3,\ y_T=1.
$$

### 12.5.1 第一步：条件风险

$$
h_E(z)=\lambda\exp\{z+.50\times.50-.20\times.25\}
=.05\exp\{z+.20\},
$$

$$
h_D(z)=\gamma\exp\{(-z+.30\times.50)\}
=.10\exp\{-z+.15\}.
$$

因为 $r_n=5>r_{\min}=3$，指示函数为 1，$\zeta$ 项进入两个风险。若 $r_n\le r_{\min}$，$h_E=.05e^{.20}$、$h_D=.10$ 都是常数，$\zeta$ 不影响似然。

### 12.5.2 第二步：四种删失组合的似然因子

| 组合 | $t^o_E$ | $\epsilon_E$ | $t^o_D$ | $\epsilon_D$ | 似然因子 |
|---|---:|---:|---:|---:|---|
| 都观察到 | 1.0 | 1 | 4.0 | 1 | $f_T\,h_E(z)e^{-h_E(z)\cdot1}\,h_D(z)e^{-h_D(z)\cdot4}$ |
| 疗效观察到、退出被行政删失 | 1.0 | 1 | 6.0 | 0 | $f_T\,h_E(z)e^{-h_E(z)\cdot1}\,e^{-h_D(z)\cdot6}$ |
| 疗效被退出删失、退出观察到 | 4.0 | 0 | 4.0 | 1 | $f_T\,e^{-h_E(z)\cdot4}\,h_D(z)e^{-h_D(z)\cdot4}$ |
| 两者都被行政删失 | 6.0 | 0 | 6.0 | 0 | $f_T\,e^{-h_E(z)\cdot6}\,e^{-h_D(z)\cdot6}$ |

其中 $f_T=\dfrac{e^{y_T(\mu_T+\beta_T d)}}{1+e^{\mu_T+\beta_T d}}$，教学参数下 $\mu_T=-1$、$\beta_T=.50$、$d=.50$、$y_T=1$：

$$
f_T=\frac{e^{-1+.25}}{1+e^{-1+.25}}=\frac{.7772}{1.7772}=.4373.
$$

### 12.5.3 第三步：对 $\zeta$ 积分

把每个因子乘以 $\phi(z;0,.50)$，在 $[-4\sigma,4\sigma]=[-2,2]$ 上积分。R 脚本第 4 节给出：

| 组合 | $L$ | $L(\zeta=0)$ | 比值 |
|---|---:|---:|---:|
| 都观察到 | $1.2892\times10^{-3}$ | $1.3455\times10^{-3}$ | .9582 |
| 疗效观察到、退出被行政删失 | $1.1375\times10^{-2}$ | $9.1796\times10^{-3}$ | 1.2392 |
| 疗效被退出删失、退出观察到 | $1.7871\times10^{-2}$ | $1.8344\times10^{-2}$ | .9742 |
| 两者都被行政删失 | $9.9203\times10^{-2}$ | $1.1076\times10^{-1}$ | .8957 |

**读法。** 比值不是 1，说明“积分 frailty”与“把 frailty 当 0”不是同一模型。比值随删失组合变化：第二行（退出被行政删失）比值为 1.2392，即积分后的似然**更大**；其余三行都更小。没有“积分一定更大或更小”的规律，因为 $\zeta$ 同时改变 $h_E$ 与 $h_D$，且 $\alpha<0$ 让两个方向相反。

### 12.5.4 第四步：这个案例没做什么

- 没有拟合后验；
- 没有从先验抽样；
- 没有模拟一整例试验；
- 没有复现 Table 12.1。

它只演示“一位患者的似然怎样由四类删失组合与 frailty 积分构成”。要看后验，需要 12.2.6 节的先验与 MCMC；要看设计运行特性，需要 12.4 节的完整模拟。两者原书都没有给全参数。

---

## 12.6 R 复算

### 12.6.1 环境与命令

```bash
Rscript code/chapter-12.R > /tmp/ch12-R-output.txt 2>&1
```

本机 R 4.6.0，只用 base R。脚本**不**拟合共享脆弱性模型，**不**跑 MCMC，**不**复现原书模拟。它做四件事：

1. 转录 Table 12.1，检查每行选中比例与患者数的和、目标剂量的选中比例与受治数；
2. 从 Table 12.1 的真实 $(\pi_E,\pi_T)$ 独立推出两个情景的可接受集与目标剂量；
3. 用“退出填 0 + 独立退出”的算术界演示低估方向；
4. 用教学参数算一位患者的四类删失似然与 $\pi_E(d)$ 的 frailty 混合，并打印 (12.4)–(12.5) 的自适应截点。

### 12.6.2 实际输出（原样贴入）

```
R version: R version 4.6.0 (2026-04-24) 

== 1. Table 12.1: selection % and average treated patients ==
Scenario  dropout  design        %Sel by dose 1..5              sum %Sel  sum Pats  target %Sel  target Pats
S1        30 drop  EffTox-drop  1.6 8.2 18.0 61.8 7.9              97.5      50.2        61.8         21.2
S1        30 drop  EffTox       1.6 11.2 26.9 54.7 4.0             98.4      50.5        54.7         18.9
S1        50 drop  EffTox-drop  1.1 6.9 20.2 62.9 7.1              98.2      50.5        62.9         21.7
S1        50 drop  EffTox       3.0 15.0 29.2 44.0 5.2             96.4      50.2        44.0         17.0
S2        30 drop  EffTox-drop  2.1 10.8 74.5 11.8 0.1             99.3      50.8        74.5         25.5
S2        30 drop  EffTox       2.9 16.4 74.3 5.7 0.0              99.3      50.7        74.3         24.1
S2        50 drop  EffTox-drop  2.4 13.7 71.7 11.6 0.0             99.4      50.7        71.7         24.8
S2        50 drop  EffTox       4.7 27.9 62.1 4.0 0.0              98.7      50.5        62.1         21.5
Selection percentages do not sum to 100; the missing part is not explained.
Patient totals are about 50.2-50.8, not 51; the difference is not explained.

== 2. Target doses from true (piE, piT) ==
S1 acceptable doses: 2,3,4 ; target dose: 4 
  piE at acceptable doses: 0.26, 0.32, 0.38 ; piT: 0.04, 0.10, 0.23 
S2 acceptable doses: 1,2,3 ; target dose: 3 
  piE at acceptable doses: 0.30, 0.36, 0.43 ; piT: 0.01, 0.05, 0.17 
Scenario 1 excludes d5 because piT=.47 > .30; scenario 2 excludes d4/d5 for the same reason.

== 3. Naive dropout = no efficacy (teaching bound) ==
If dropouts are counted as failures and dropout is independent of response,
the observed response rate is (1 - dropout rate) * piE, not piE.
S1 d4: true piE=0.38, dropout=30% -> naive rate=0.266 (bias -0.114)
S1 d4: true piE=0.38, dropout=50% -> naive rate=0.190 (bias -0.190)
S2 d3: true piE=0.43, dropout=30% -> naive rate=0.301 (bias -0.129)
S2 d3: true piE=0.43, dropout=50% -> naive rate=0.215 (bias -0.215)
This is a simple bound, not a simulation; dropout in the trial is informative and dose-dependent.

== 4. Shared-frailty likelihood: one-patient teaching example ==
Teaching parameters: lambda=.05, gamma=.10, betaE1=.50, betaE2=-.20, betaD=.30,
alpha=-1, sigma=.50, muT=-1, betaT=.50, d=.50, tau=3, c=6, rn=5 > rmin=3, yT=1.
E observed, D observed       L=1.289201e-03 ; L(zeta=0)=1.345496e-03 ; ratio=0.9582
E observed, D censored       L=1.137542e-02 ; L(zeta=0)=9.179579e-03 ; ratio=1.2392
E censored at D, D observed  L=1.787059e-02 ; L(zeta=0)=1.834368e-02 ; ratio=0.9742
both censored at c           L=9.920259e-02 ; L(zeta=0)=1.107597e-01 ; ratio=0.8957
The frailty is integrated out; it is not an extra fixed parameter.

== 5. piE(d) under the shared-frailty model ==
piE(d)=Pr(tE <= tau | d)=E_zeta[1-exp{-lambda*tau*exp(zeta+betaE1*d+betaE2*d^2)}].
dose  piE (mixture)  piE (zeta=0)  difference
0.1   0.159718       0.145617      +0.014101
0.3   0.172115       0.157319      +0.014797
0.5   0.182754       0.167407      +0.015347
0.7   0.191265       0.175509      +0.015755
0.9   0.197351       0.181321      +0.016030
These values use teaching parameters, not the chapter's unknown simulation truth.

== 6. Adaptive cut-offs (12.4)-(12.5) ==
n/N   efficacy cutoff aE+bE*n/N   toxicity cutoff aT+bT*n/N
0.00  0.0350                     0.0350
0.25  0.0563                     0.0588
0.50  0.0775                     0.0825
0.75  0.0988                     0.1063
1.00  0.1200                     0.1300
The cut-offs start at .035 and rise to .120/.130; acceptability becomes stricter with n.

Done. The chapter's simulation was not reproduced: the priors, baseline
hazards, regression coefficients, sigma, dropout-rate generation, and rmin
are not reported in the chapter. No shared-frailty model was fit; no MCMC was run.
Table 12.1 values were transcribed and checked for arithmetic and target consistency.
```

### 12.6.3 输出里的六个数

1. **Table 12.1 行和**：选中比例 96.4–99.4，患者数 50.2–50.8。原书未解释缺口。
2. **目标剂量**：情景 1 的可接受集是 $d_2,d_3,d_4$，目标是 $d_4$；情景 2 的可接受集是 $d_1,d_2,d_3$，目标是 $d_3$。这与原书正文一致。
3. **“退出填 0”的算术界**：情景 1 $d_4$ 在 30%/50% 退出下变成 .266/.190；情景 2 $d_3$ 变成 .301/.215。这只是独立退出 + 全填 0 的示意，不是模拟。
4. **四类删失似然**：积分 frailty 与令 $\zeta=0$ 的比值分别为 .9582、1.2392、.9742、.8957。说明“积分”与“代入 0”不是同一模型。
5. **$\pi_E(d)$ 的混合**：教学参数下五个剂量的混合值 .1597–.1974 都高于 $\zeta=0$ 的条件值 .1456–.1813，差约 .014–.016。
6. **自适应截点**：$n/N=0$ 时 .035/.035，$n/N=1$ 时 .120/.130。

### 12.6.4 复算没做什么

- 没有复现 Table 12.1 的模拟：原书缺先验、缺基线风险、缺 $\sigma$、缺退出生成机制、缺模拟次数；
- 没有拟合后验或 MCMC；
- 没有用原书的 $\lambda,\gamma$ 等真值参数（原书没给）；
- 没有比较两种设计在模拟中的运行特性。

因此本讲的 R 输出是“转录核对 + 公式示意 + 教学参数计算”，不是“原书模拟复现”。这一点必须明确，不能把教学参数下的数字当成原书结果。

---

## 12.7 小结

本章的主线只有三条：

1. **退出是信息性删失，不是简单的 0/1 缺失。** 把 $Y_E$ 改成 $t_E$，把退出改成 $t_D$，用共享 $\zeta$ 连接两者，这是全章的技术核心。
2. **$\pi_E(d)$ 是 frailty 混合，不是条件概率的代入。** 这一点决定后验与算法的输入；忽视它会把 $\pi_E$ 系统性低估。
3. **“把退出填 0”会低估高剂量的疗效，因而偏保守。** Table 12.1 的两个情景、两档退出率都显示这个方向；退出率越高、目标剂量越高，偏置越大。但这不是“事件时间模型一定更好”：它需要更多参数、更多先验、更多计算，原书只比较了“退出多、随访长”的情形。

与前后章的联系：

| 章 | 关系 |
|---|---|
| 第 4 章 | EffTox 是本章的对照设计；“把退出填 0”是它的变体 |
| 第 5 章 | 缺失机制 MCAR/MAR/NI 的一般框架；本章是“NI + 删失”的具体化 |
| 第 11 章 | 事件时间结局的联合建模（疗效与毒性时间）；本章换成疗效与退出时间 |
| 第 13 章 | 下一个临床案例（动脉内 tPA），同样含时间结构与多结局 |

---

## 练习

<div class="exercise">
<div class="ex-num">练习 12.1　三种处理方式</div>
<p>某 Ⅰ–Ⅱ 期试验的退出率为 40%，退出的患者没有疗效记录。三位统计师分别建议：(A) 只分析完成随访者；(B) 把退出者记为 $Y_E=0$；(C) 用本章的共享脆弱性模型。请分别写出三种方式对 $\pi_E(d)$ 的偏差方向，并说明在什么条件下 (C) 与 (B) 接近。</p>
<details><summary>展开答案</summary>
<div><p>(A) 完整病例分析：若无效者更常退出，剩下样本里有效者比例偏高，$\pi_E$ 被高估；若退出与疗效无关，只是损失效率。(B) 填 0：把未知变失败，$\pi_E$ 被低估，且退出率越高、目标剂量越高，低估越多。(C) 联合建模：在模型正确时近似无偏。当 $\alpha=0$（疗效与退出独立）且模型正确时，(C) 的 $\pi_E$ 等于真实应答概率；此时 (B) 仍低估 $(1-\text{退出率})$ 倍，所以 (C) 与 (B) 不会接近，除非退出率接近 0。只有当“退出者确实全部无效”且退出与剂量无关时，(B) 才接近真实值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.2　$r_{\min}$ 的开关</div>
<p>令 $r_{\min}=3$。试验进行到第 $n$ 位患者时，已退出人数 $r_n=2$。写出此时 $h_E$ 与 $h_D$ 的表达式，并说明 $\zeta_i$ 是否进入似然。若 $r_n$ 升到 4，模型有什么变化？</p>
<details><summary>展开答案</summary>
<div><p>$r_n=2\le3$，指示函数为 0：$h_E=\lambda\exp\{\beta_{E,1}d+\beta_{E,2}d^2\}$，$h_D=\gamma$。两者都不含 $\zeta$，所以 $\zeta_i$ 虽仍在参数向量里，却不影响似然；对 $\zeta$ 的积分因子为 1。$r_n=4>3$ 后，$h_E=\lambda\exp\{\zeta_i+\beta_{E,1}d+\beta_{E,2}d^2\}$，$h_D=\gamma\exp\{(\alpha\zeta_i+\beta_D d)\}$，$\zeta$ 进入似然，必须积分掉。注意：开关一旦打开，之前患者的似然也按当前 $r_n$ 重新计算；这就是“一系列条件模型”的含义。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.3　$\pi_E(d)$ 为什么不是 $\zeta=0$ 的值</div>
<p>用 Jensen 不等式说明：在 $r_n>r_{\min}$ 且 $\sigma>0$ 时，$E_\zeta[1-e^{-X}]\ge 1-e^{-E[X]}$，其中 $X=\lambda\tau e^{\zeta+\beta_{E,1}d+\beta_{E,2}d^2}$。这个不等式对 $\pi_E(d)$ 的方向意味着什么？</p>
<details><summary>展开答案</summary>
<div><p>$g(x)=1-e^{-x}$ 在 $x>0$ 上二阶导 $-e^{-x}<0$，是凹函数，所以 $E[g(X)]\le g(E[X])$，即 $E[1-e^{-X}]\le 1-e^{-E[X]}$。等等——这与正文的“混合值更大”相反。原因是正文比较的不是 $E[X]$ 与 $X(\zeta=0)$，而是 $E[1-e^{-X}]$ 与 $1-e^{-X(\zeta=0)}$：$E[X]=\lambda\tau e^{\beta\cdot d}E[e^\zeta]>X(\zeta=0)$（因为 $E[e^\zeta]=e^{\sigma^2/2}>1$），所以 $1-e^{-E[X]}>1-e^{-X(\zeta=0)}$；再用凹性 $E[g(X)]\le g(E[X])$ 只能给出上界，不能直接比较两个点。正确的比较要用数值积分：R 第 5 节显示混合值比 $\zeta=0$ 值高约 .014–.016（对教学参数）。一般结论：混合值通常高于 $\zeta=0$ 的代入值，但大小依赖 $\sigma$ 与 $\lambda\tau$。这里要小心，不能只凭一个不等式断言方向。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.4　四种删失组合</div>
<p>写出 $(\epsilon_E,\epsilon_D)=(1,0)$ 与 $(0,1)$ 两种情况下的似然因子，并说明每一种对应“谁被谁删失”。</p>
<details><summary>展开答案</summary>
<div><p>$(1,0)$：$t_E$ 被观察到（$t_E\le\min(t_D,c)$），$t_D$ 被行政删失（$t_D>c$）。因子为 $f_T\cdot h_E(t_E)e^{-h_E(t_E)t_E}\cdot e^{-h_D(c)c}$：疗效密度 + 疗效生存之外还要加退出生存（因为退出时间未知，只能写“活过 c”）。$(0,1)$：疗效被退出删失（$t_D<t_E$ 且 $t_D\le c$），退出被观察到。因子为 $f_T\cdot e^{-h_E(t_D)t_D}\cdot h_D(t_D)e^{-h_D(t_D)t_D}$。注意第一项里疗效生存的积分上限是 $t_D$，不是 $c$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.5　Table 12.1 的目标剂量</div>
<p>不看正文，用 Table 12.1 的情景 2 真实概率判断：$d_4$ 的 $\pi_E=.51$ 高于 $d_3$ 的 .43，为什么目标不是 $d_4$？若把毒性上限放宽到 $\bar\pi_T=.50$，目标会变成哪个剂量？</p>
<details><summary>展开答案</summary>
<div><p>因为 $d_4$ 的毒性 .45 超过 $\bar\pi_T=.30$，不可接受；目标是在可接受集中选 $\pi_E$ 最大者，所以是 $d_3$。若上限放宽到 .50，$d_4$（毒性 .45）变成可接受，且 $\pi_E=.51$ 高于 $d_3$ 的 .43，目标变成 $d_4$；$d_5$ 的毒性 .77 仍不可接受。这个练习说明“目标”对毒性上限极敏感。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.6　自适应截点的方向</div>
<p>用 $a_E=.035$、$b_E=.085$、$N=51$ 计算 $n=10$、$n=30$、$n=51$ 时的疗效截点，并说明“截点上升”对设计意味着更保守还是更激进。</p>
<details><summary>展开答案</summary>
<div><p>$n=10$：$.035+.085\times10/51=.0517$；$n=30$：$.035+.085\times30/51=.0850$；$n=51$：$.1200$。截点上升意味着要求更强的后验证据才能把一个剂量判为可接受，所以设计随试验进行变得**更保守**（更不容易接受边缘剂量）。这是有意的：早期后验不可靠，放宽；后期数据多，收紧。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.7　行和缺口</div>
<p>Table 12.1 情景 1 的 EffTox-drop 在 30% 退出下选中比例合计 97.5%，患者数合计 50.2。可能的解释有哪些？不能把它当成什么？</p>
<details><summary>展开答案</summary>
<div><p>可能解释：四舍五入；部分模拟提前终止、没有选中任何剂量；选中了 $\mathcal A$ 之外或未被列出的情况。不能把它当成“2.5% 的患者没有疗效”或“设计有 2.5% 的失败率”——选中比例的分母是模拟次数，不是患者数；患者数合计不足 51 则可能来自提前终止或未满 N。原书没有拆分，不能反推。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.8　为什么 EffTox 更慢</div>
<p>原书说 EffTox-drop 的试验持续时间 23.1/26.7 个月，EffTox 超过 32.7/40.2 个月。请解释这个差异的机制，并说明它是否意味着 EffTox-drop 一定更好。</p>
<details><summary>展开答案</summary>
<div><p>EffTox 把 $Y_E$ 当二元结局；患者未退出但疗效未评估完时，必须暂停入组等结果，因此持续时间被“等待”拉长。EffTox-drop 把 $Y_E$ 当事件时间，疗效未判定时用删失表示，不必暂停入组，所以入组连续、持续时间短。这不意味着它一定更好：事件时间模型需要更多参数与先验、MCMC 更复杂；若退出很少或随访窗短，等待成本小，事件时间模型的优势可能抵不过实现成本。原书的比较只覆盖“退出多、随访长”的情形。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.9　敏感性分析的边界</div>
<p>原书用 AFT + log-logistic 误差检查 PH 错设，结论是“稳健”。这个结论能推广到“任何 PH 错设都稳健”吗？请说出至少两个限制。</p>
<details><summary>展开答案</summary>
<div><p>不能。限制一：只检查了三种风险形状（递增、递减、伞形），且退出风险单调递增；其他形状（例如双峰、周期性）未覆盖。限制二：边际概率与 30% 退出的情景匹配，参数被校准到特定情景；换剂量数、随访窗、退出率，结论未必成立。限制三：Figure 12.3 只有柱图、没有数值表，结论的精度只能目测。因此“对这三类错设稳健”是经验结论，不是定理。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.10　启动规则的边界</div>
<p>启动规则中，若第一队列 3 例在 $d_1$ 全部出现毒性（$\ge2/3$），试验终止。这个规则合理吗？若改为“降到 $d_0$（低于 $d_1$ 的剂量）”会有什么问题？</p>
<details><summary>展开答案</summary>
<div><p>合理：最低剂量都出现 $\ge2/3$ 毒性，说明整个剂量范围可能都不可接受，继续试验没有意义；终止是保守且伦理上可接受的选择。改为 $d_0$ 需要预先定义低于 $d_1$ 的剂量、重新校准先验与模型；若 $d_0$ 不存在或未研究，就是额外假设。原书选择终止，避免在未定义剂量上做外推。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.11　$\alpha$ 的方向</div>
<p>原书取 $\alpha=-1$，并说“使疗效概率低的患者更容易退出”。请用 (12.2)–(12.3) 解释这个方向：$\zeta$ 大时 $h_E$ 与 $h_D$ 各怎样变化？</p>
<details><summary>展开答案</summary>
<div><p>$\zeta$ 大时 $h_E=\lambda e^{\zeta+\cdots}$ 增大，疗效来得更早（疗效概率更高）；$h_D=\gamma e^{\alpha\zeta+\cdots}$ 在 $\alpha=-1$ 时减小，退出风险更低。所以“疗效早/概率高”与“退出风险低”正相关，反过来“疗效概率低”的患者 $\zeta$ 小、$h_E$ 小、$h_D$ 大，更容易退出。$\alpha=0$ 时两者独立；$\alpha>0$ 时方向相反（疗效早的患者退出也快）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.12　先验缺失的后果</div>
<p>本章没有给先验。若你自行实现时把 $\beta_{E,1}$ 的先验设得很窄（例如 $N(0,.01^2)$），而真实剂量效应很强，会发生什么？</p>
<details><summary>展开答案</summary>
<div><p>先验会把 $\beta_{E,1}$ 强拉向 0，后验被先验主导；$\pi_E(d)$ 对剂量的差异被压平，可接受集与目标剂量都会偏向“无剂量效应”的答案。在小样本（$N=51$）下尤其严重。正确做法是用与剂量尺度匹配的弱信息先验，并用模拟校准（先验预测检查）；不能用一个窄先验“稳定”计算。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 退出 | dropout | 患者在疗效判定前离开研究 |
| 信息性删失 | informative censoring | 删失时间与事件时间相关 |
| 非可忽略缺失 | non-ignorable missingness | 缺失机制依赖未观测的结局 |
| 共享脆弱性 | shared frailty | 两个风险函数共享的随机效应 $\zeta_i$ |
| 脆弱性 | frailty | 个体层面的未观测异质性 |
| 比例风险 | proportional hazards (PH) | 风险比不随时间变化 |
| 条件比例风险 | conditional PH | 给定 frailty 的 PH |
| 加速失效时间 | accelerated failure time (AFT) | 时间尺度被协变量加速/减速 |
| log-logistic | log-logistic | AFT 常用的误差分布 |
| 行政删失 | administrative censoring | 数据截止造成的删失 |
| 右删失 | right censoring | 事件在观测结束时尚未发生 |
| 风险函数 | hazard function $h(t)$ | 瞬时事件率 |
| 生存函数 | survival function $S(t)$ | 事件时间超过 $t$ 的概率 |
| 基线风险 | baseline hazard | 协变量为 0 时的风险 |
| 疗效随访窗 | efficacy follow-up window $\tau$ | 判定应答的时间窗 |
| 可接受集 | admissible dose set $\mathcal A$ | 同时满足疗效与毒性门控的剂量集 |
| 目标剂量 | target dose | 可接受集中疗效最高者 |
| 自适应截点 | adaptive cutoff | 随 $n$ 上升的后验概率门槛 |
| 启动规则 | start-up rule | 切到模型基算法前的规则阶段 |
| 剂量递增界值 | dose escalation cutoff $p_c$ | 允许升档的毒性后验门槛 |
| 最大样本量 | maximum sample size $N$ | 试验上限 |
| 队列 | cohort | 同时入组的一组患者 |
| 入组速率 | accrual rate | 单位时间入组人数 |
| 泊松过程 | Poisson process | 本章的入组模型 |
| 选中比例 | selection percentage | 模拟中最终选中某剂量的比例 |
| 平均受治患者数 | average number of patients treated | 分配到某剂量的平均人数 |
| 试验持续时间 | trial duration | 从首例入组到末例随访的时间 |
| 边际概率 | marginal probability | 对 frailty 积分后的概率 |
| 条件概率 | conditional probability | 给定 frailty 的概率 |
| 关闭/收紧 | shutdown/tightening | 可接受集为空时提前终止 |
| CRT | CR | 形态学完全缓解 |
| CRi | CRi | CR 伴血细胞计数不完全恢复 |
| 白细胞淤滞 | leukostasis | 白血病细胞淤滞 |
| 肿瘤溶解 | tumor lysis | 肿瘤细胞快速崩解 |
| 中性粒细胞绝对计数 | absolute neutrophil count | ANC |
| 血小板计数 | platelet count | PLT |
| 骨髓原始细胞 | bone marrow blasts | 骨髓涂片中的原始细胞 |
| Auer 小体 | Auer rods | 急性髓系白血病的细胞学标志 |
| 髓外病变 | extramedullary disease | 骨髓外的白血病浸润 |
| 挽救治疗 | salvage therapy | 失败后的补救治疗 |
| 难治/耐药 | refractory/resistant | 对既往治疗无反应 |

## 易错点

1. **把退出当作“缺失一个 0/1 疗效”。** 退出不是缺失一个格子，而是疗效事件时间被退出时间右删失；删失时间本身还与疗效相关。正确做法：把 $t_E$ 与 $t_D$ 联合建模。
2. **把 $\zeta_i$ 当固定参数。** 它在似然里被积分掉；后验里没有 $\zeta_i$，只有 $\sigma^2$ 与 $\alpha$。把它列进 $\theta$ 只是记号方便。
3. **把 $\pi_E(d)$ 写成 $1-e^{-\lambda\tau e^{\beta d}}$。** 这是 $r_n\le r_{\min}$ 或 $\zeta=0$ 的特例；一般情况下 $\pi_E$ 是 frailty 混合，通常更高。
4. **用 Jensen 不等式直接断言混合方向。** $E[g(X)]\le g(E[X])$ 是凹性，但比较的是 $g(E[X])$ 与 $g(X_0)$，还要看 $E[e^\zeta]=e^{\sigma^2/2}>1$。方向要数值算，不能只凭一个不等式。
5. **把 $t_E$ 与 $t_D$ 当对称竞争风险。** 退出可以删失疗效，反之不行；$t_D$ 永远可观测（除非行政删失），$t_E$ 可能被 $t_D$ 删失。
6. **把 $r_{\min}$ 当统计检验。** 它是工程阈值，不是显著性水平；$r_n>r_{\min}$ 之后模型结构改变，不是“拒绝原假设”。
7. **把 (12.4)/(12.5) 的截点当固定值。** 截点随 $n$ 上升；早期宽松、后期严格。用固定截点会改变设计的运行特性。
8. **把 $(12.4)$ 的不等号写成 $\ge$。** 原书是严格 $>$；边界情形要显式约定，否则浮点抖动。
9. **把 EffTox-drop 的“更短”当成“更少患者”。** 它更短是因为不暂停入组，不是因为入组更慢或患者更少；患者数合计仍在 50 左右。
10. **把 Table 12.1 的选中比例当“患者比例”。** 分母是模拟次数，不是患者数；受治患者数在括号里，两者不能混。
11. **把行和缺口当“无结论比例”。** 缺口含四舍五入、提前终止、未选中等多种原因，原书未拆分。
12. **把“填 0”当无害的保守做法。** 它低估 $\pi_E$、偏向低剂量；在高退出率、高目标剂量时偏置很大（情景 1 的 50% 退出差 18.9 个百分点）。
13. **把敏感性分析的“稳健”推广到所有 PH 错设。** 只检查了三种风险形状与特定情景，结论是经验性的。
14. **把 Figure 12.3 的柱高当原书数值。** 原图没有数值表，柱高只能目测；教程重画值已标注。
15. **把 $\alpha=-1$ 当“退出与疗效负相关”的唯一解释。** $\alpha$ 作用于 $\zeta$，不是直接作用于 $\pi_E$ 与退出率；方向要结合 $\zeta$ 的符号与两个风险一起读。
16. **把二次项 $\beta_{E,2}d^2$ 当“非单调毒性”模型。** 它在疗效风险里，不在毒性模型 (12.1)；毒性模型仍是线性 logit。
17. **把 $d$ 的单位忽略。** $d$ 用 mg/kg 时 $\beta_T$ 的量级与用 mg 时完全不同；先验必须按单位校准。
18. **把启动规则当完整 3+3。** 它只在 2/3 毒性或 0/3 到最高时切换；不是每队列都按 3+3 走。
19. **忘记启动期患者要完整随访。** 随访未完成时没有 $t^o_E,t^o_D$，模型基算法无法使用。
20. **把 $\mathcal A$ 为空当“没有毒性”。** $\mathcal A$ 为空可能是毒性太高、疗效太低或证据不足；终止不等于“安全”。
21. **把“目标剂量选中比例”当“正确率”。** 它是模拟中最终选中目标剂量的比例；目标本身由真值定义，模拟中的选中可能受模型错设影响。
22. **把 EffTox 的“暂停入组”当设计缺陷。** 它是二元结局设计的必然要求；替代方案是事件时间建模（本章）或缺数据填补（第 5 章）。
23. **把 $\lambda,\gamma$ 的基线风险当“已知常数”。** 它们是未知参数，需要先验；原书没给先验，所以不能复现。
24. **把“没有数值表”的图当可复算数据。** Figure 12.2/12.3 只有形状与柱高，不能反推参数或精确值。
25. **把本章的“教学参数”当原书真值。** R 脚本第 4–6 节的 $\lambda=.05$、$\gamma=.10$ 等是教学构造，不是原书模拟设定。

## 原书问题（121–128）

**121. $\zeta_i$ 被列进参数向量。** 12.2 节把 $\theta=(\lambda,\gamma,\beta_{E,1},\beta_{E,2},\beta_D,\mu_T,\beta_T,\zeta_i,\sigma^2,\alpha)$ 当参数向量，但 $\zeta_i$ 是随机效应，在似然里被积分掉。写成参数向量只是记号方便；实际后验不含 $\zeta_i$。读者若按“$\zeta_i$ 是固定参数”理解，会误以为每位患者有一个待估参数。

**122. 最终剂量的边界未讨论。** 12.3 节说达到 $N$ 后在 $\mathcal A$ 中选 $\pi_E$ 估计最大的剂量；若最后一次分配后 $\mathcal A$ 变空，最终剂量无法定义。原书没有说明此时是“不选”还是“选最后一个非空 $\mathcal A$ 的最优”。这是一个实现细节，但会影响模拟中的选中比例分母。

**123. 模拟参数未报告。** 12.4 节只给剂量、$N$、$\bar\pi_T$、$\underline\pi_E$、$\tau$、入组速率、$\alpha$、截点参数；没有给 $\lambda,\gamma,\beta_{E,1},\beta_{E,2},\beta_D,\sigma^2$ 的真值、先验、退出率生成机制、$r_{\min}$、模拟次数。因此 Table 12.1 不能从本章独立复现，只能转录。

**124. Table 12.1 的行和不是 100/51。** 选中比例合计 96.4–99.4，患者数合计 50.2–50.8；原书未解释。可能是四舍五入、提前终止、未选中任何剂量，或模拟中未满 $N$。

**125. Figure 12.3 没有数值表。** 只有柱图，没有逐柱数值；教程重画只能目测（±1–2 个百分点/例），不能用于精确比较。

**126. 图 12.1 的“目标剂量圆圈”与 Table 12.1 的目标一致，但正文没有说明圆圈是“真值目标”还是“模拟中选中最多者”。** 按上下文应为真值目标（$d_4$、$d_3$）；但图中没有图例说明圈的含义，读者可能误读为“选中最多者”。

**127. 12.1 节的 $\bar\pi_T=.30$ 与 12.4 节的 $\bar\pi_T=0.3$ 是同一数，但写法不同；12.1 节用 $\pi_T\le\bar\pi_T$，12.3 节 (12.5) 用 $\pi_T<\bar\pi_T$。** 严格说 $\le$ 与 $<$ 在边界处不同；原书没有统一。教程按 (12.5) 的严格不等式讲解，并在正文标注边界约定。

**128. 启动规则与模型基算法的“剂量”记号 $d_j$ 与可接受集里的 $d$ 没有区分“已试过”与“未试过”。** 12.3 节说 $\mathcal A$ 中的 $\pi_E(d)$ 最大者，但没有限定 $\mathcal A$ 只含已试剂量还是全部剂量；若含未试剂量，后验可能外推。按上下文应为“全部剂量，用模型后验估计”，但原书未明说。

## 复习清单

- [ ] 我能说出 MIC1/MIC2、沙利度胺、plerixafor 三组退出率，并解释它们为什么说明退出不能忽略。
- [ ] 我能写出毒性模型 (12.1)，并说明 $\beta_T$ 依赖剂量单位。
- [ ] 我能写出 (12.2)–(12.3)，解释 $\zeta_i$、$\sigma^2$、$\alpha$ 与 $r_{\min}$ 的作用。
- [ ] 我能解释为什么 (12.2)–(12.3) 是一系列条件 PH 模型，而不是普通 Cox。
- [ ] 我能写出 $\pi_E(d)=\Pr(t_E\le\tau\mid d)$ 的 frailty 混合表达式。
- [ ] 我能说明 $\pi_E(d)$ 在 $r_n\le r_{\min}$ 时退化成 $1-e^{-\lambda\tau e^{\beta d}}$。
- [ ] 我能写出 $t^o_E,t^o_D,\epsilon_E,\epsilon_D$，并列出四种删失组合。
- [ ] 我能说明“退出可以删失疗效，反之不行”。
- [ ] 我能写出单例患者的似然，并解释 $\zeta$ 被积分掉。
- [ ] 我能用教学参数手算四类删失的似然比值（或至少解释比值不为 1）。
- [ ] 我能复述启动规则的四个分支，并说明第 4 条为什么必要。
- [ ] 我能写出可接受集 (12.4)–(12.5) 与自适应截点，并计算 $n=0,N$ 时的值。
- [ ] 我能复述模型基算法的三步，并说明“先升后选”的保守化作用。
- [ ] 我能从 Table 12.1 独立找出两个情景的目标剂量，并说明为什么不是最高剂量。
- [ ] 我能读出情景 1 两档退出率下 EffTox-drop 对 EffTox 的差距（7.1 与 18.9 个百分点）。
- [ ] 我能解释情景 2 为什么在 30% 退出时两者几乎相同。
- [ ] 我能解释“填 0”为什么低估高剂量，以及退出率越高偏置越大。
- [ ] 我能解释 EffTox-drop 的试验持续时间为什么更短，以及这个优势的代价。
- [ ] 我能说出敏感性分析的三种风险形状与“稳健”结论的两个限制。
- [ ] 我能指出本章至少五个不可复现或记号问题（121–128）。
- [ ] 我能说出“积分 frailty”与“令 $\zeta=0$”在似然与 $\pi_E$ 上的差别。
- [ ] 我能说明先验缺失为什么使 Table 12.1 不能复现。
- [ ] 我能区分“选中比例”与“受治患者数”的分母。
- [ ] 我能解释行和缺口不能直接当“无结论比例”。
- [ ] 我能说明 $\alpha=-1$ 时 $\zeta$ 大意味着什么（疗效早、退出风险低）。
- [ ] 我能说出本章与第 4、5、11 章的关系。

> **下一讲**：[第 13 章　动脉内 tPA 的优化](13-intra-arterial-tpa.html) —— 从“退出导致的缺失”转向一个具体的卒中溶栓剂量–时间优化问题：当疗效依赖于给药时间，剂量探索怎样同时考虑时间窗？
