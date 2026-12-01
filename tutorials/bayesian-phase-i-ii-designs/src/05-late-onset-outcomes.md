# 第 5 章　含迟发性结局的设计

## 学习目标

读完这一讲，你应该能够：

1. 用一句话说明“迟发性结局问题”是什么，并解释它为什么既是实施问题、又会改变设计的统计性质。
2. 写出实施难度指数 $\zeta_k=Q_k\alpha$，判断一个结局在给定入组速率下是否构成迟发性结局。
3. 区分情形 1（疗效可实时判定）与情形 2（疗效只在 $Q_E$ 判定），并说明两者在缺失机制与试验执行上的差别。
4. 把迟发性结局重新表述为缺失数据问题，写出 $\mathcal D(Y)$、$\mathcal D_{\mathrm{obs}}(Y)$、$\mathcal D_{\mathrm{mis}}(Y)$ 与扩展数据 $\mathcal D_n$。
5. 写出缺失机制 (5.1)，并证明/说明由迟发性结局诱导的缺失是不可忽略缺失。
6. 写出分段指数边际生存函数、联合条件生存概率 $S_{ab}$ 与 Clayton copula 形式。
7. 对四种删失模式写出 Table 5.1 的似然，并说明为什么 $(1,0)$ 与 $(0,1)$ 的似然是乘积形式。
8. 写出贝叶斯数据增广的填补步骤与后验步骤，以及三种缺失模式的全条件预测概率。
9. 说明 LO-EffTox 的模型、先验、目标等值线与决策规则，并能复算 (5.4) 与最小二乘超参数。
10. 解释 $\bar\delta$ 与 $N_E/N_T$ 两个评价指标，说明“前瞻”法的表面优势为什么以拒绝患者和延长试验为代价。
11. 识别本章的若干内部不一致（入组速率口径、情形 2 的 $\widetilde\lambda$、$\delta$ 无定义），并说明教程如何处理。

## 先修检查

- **Logistic 模型与 odds**：$\operatorname{logit}(p)=\log\{p/(1-p)\}$，$\operatorname{logit}^{-1}$ 是 expit。第 3、4 讲已反复使用。
- **生存分析与删失**：事件时间 $X$、随访时间 $V$、示性变量 $\epsilon=I(X^o=X)$，以及“未发生事件但随访未满”为什么不是事件。若生疏，只需记住：$X^o=V\wedge X$，事件发生则 $X^o=X$，删失则 $X^o=V$。
- **分段指数模型**：风险在每个区间内为常数，生存函数是各段风险乘上停留时间的指数。
- **Copula**：给定两个边际生存函数，用一个相关参数把联合生存函数“粘”起来；Clayton copula 对下尾相关更敏感。
- **贝叶斯数据增广**：把缺失值当作待抽样参数，在“填补”和“后验”两步之间迭代。
- **第 4 章的 EffTox**：边际概率、FGM copula、可接受性门控、权衡等值线、$p_E=p_T$ 的接受/拒绝界值。本章的 LO-EffTox 是它的“缺失数据扩展”，不是另一套全新设计。

---

## 5.0 本章地图：不是新设计，而是给旧设计加一个“缺失数据适配器”

第 4 章的 EffTox 假设：每位患者的 $(Y_E,Y_T)$ 在做下一次剂量决策时已经观测到。现实里常常不是这样：毒性要等 6 周，疗效要等 90 天，而患者每周都在入组。若直接套用原设计，只有两种结局：

- 要么等，违背临床实践；
- 要么不等，把“尚未观测”当成“没有发生”，产生系统性偏倚。

本章的策略可以压成三步：

$$
\boxed{
\text{把迟发性结局写成缺失数据}
\;\to\;
\text{用部分随访填补缺失的 }Y_k
\;\to\;
\text{在完整数据上套用原设计}
}
$$

这条路线有三个重要性质：

1. **通用**：任何依赖结局的自适应设计（Ⅰ期、Ⅱ期、Ⅲ期、自适应随机化）都可以套这个“扩展模块”。
2. **包含原设计为特例**：当没有缺失时，填补步骤自动退化为恒等，设计回到原来的完整数据版本。
3. **基于似然**：填补来自全条件后验，不是 TITE-CRM 那种伪似然加权；对填补模型的误设只影响被填补的数据，且影响会随着随访完成逐渐消失。

本章的 LO-EffTox 示例，就是把第 4 章的 EffTox 加上这个适配器，再与三种常见的“土办法”比较：降一级、前瞻、完整病例。

---

## 5.1 一个常见的实施问题

### 5.1.1 问题从哪里来

序贯自适应设计的决策规则要求：**先前患者的结局必须在新患者被治疗之前足够快地判读**。若做不到，新患者怎么治？

考虑一个具体的量级：结局评价最长 6 周，入组速率每周 1 位。等待前 3 位患者结局的 6 周里，平均又入组 6 位新患者。等？不等？这就是迟发性（late-onset / delayed）结局问题。它贯穿试验始终，不只是“后勤问题”：处理方式会改变设计的偏倚、剂量选择和患者的伦理暴露。

### 5.1.2 四种常见做法，四种失败方式

**做法 1：拒收新患者，方案外治疗。** 如果存在有效替代治疗，这未必比试验治疗差；若没有替代治疗，则根本不可行。它还会把最需要新疗法的患者排除在试验之外，产生选择偏倚。

**做法 2：按最近一次完整数据选出的“最优剂量”治疗所有新患者。** 若最近一次选中的剂量事后被证明过毒，后果严重。原书举了一个 3 人队列的例子：在 $d_j$ 完成递增后，第一个 3 人队列的毒性尚未评价，随后又有两个队列在 $d_j$ 治疗；若第一个队列 3 人全部出现严重迟发毒性，则已有 6 位新患者在过毒剂量上接受了治疗。这不是假想：某些化疗的神经毒性、放疗相关毒性都可能延迟数周。

**做法 3：新队列一律降到最近剂量的下一级。** 这是“安全优先、完全忽略疗效”的极端。若低一级剂量安全但疗效明显更低，新患者就被剥夺了获得更大抗病效应的机会。原书给了具体数字：$d_j$ 的 $(\pi_T,\pi_E)=(.10,.25)$，$d_{j+1}$ 的 $(\pi_T,\pi_E)=(.15,.50)$。多等一个队列，可能就错过疗效从 .25 跳到 .50 的机会；而 .15 的毒性并不比 .10 高到不可接受。

**做法 4：推迟新患者治疗，等结局判读后再用自适应规则。** 这在临床上通常不可行，也会把试验拖长到无法接受。它说明：**统计规则的最优性不能脱离临床实施约束来谈。**

这四种做法共同的错误是：把“未观测”当成了一个确定的结局。做法 2 把它当成“和上次一样好”，做法 3 把它当成“太毒”，做法 4 干脆停止决策。正确的做法是：**承认它是一个缺失值，并用部分随访信息去推断它。**

### 5.1.3 实施难度指数 $\zeta$

记结局 $k=E,T$ 的评价窗口为 $[0,Q_k]$，入组速率为 $\alpha$（单位时间入组人数）。定义

$$
\zeta_k=Q_k\alpha,\qquad \zeta=\max\{\zeta_E,\zeta_T\}. \tag{5.0}
$$

- 若 $\zeta\le 1$，则 $Q_k\le \alpha^{-1}$。$\alpha^{-1}$ 是相邻两位患者的平均到达间隔；当下一位患者到达时，上一位的随访已经做完，结局可用。标准自适应规则没有实施困难。
- 若 $\zeta>1$，当下一位患者到达时，可能有先前患者的结局尚未判读；$\zeta$ 越大，同时“在飞”的患者越多。

**常见误解**：迟发性结局不等于“需要很长时间才能判定的结局”。它取决于 $Q_k$ 与 $\alpha$ 的乘积。

- 入组 1 位/3 个月，结局 3 个月判读：$\zeta=1$，不是迟发性。
- 入组 3 位/月，结局 1 个月判读：$\zeta=3$，是迟发性。

原书的两个量级例子：

| 情形 | $Q$ | $\alpha$ | $\zeta$ | 含义 |
|---|---|---|---|---|
| 慢入组 | 3 个月 | 1 位/3 个月 | 1 | 刚好不构成问题 |
| 快入组 | 1 个月 | 3 位/月 | 3 | 每位新患者到达时约 2 位未判读 |
| 更快 | 1 个月 | 6 位/月 | 6 | 约 5 位未判读 |

### 5.1.4 两个原型案例

**情形 1：急性白血病化疗。** 毒性与疗效都可能在共同的 6 周评价期内任何时刻发生；3 人一队列；入组 1 位/1.5 周。第一队列平均 4.5 周入组完，全部结局到第 10.5 周判读完；第 4.5 到 10.5 周之间还会入组约 4 位新患者。问题：这 4 位怎么治？

注意这里的算术：入组 1 位/1.5 周 = $2/3$ 位/周，$\alpha=0.667$；$Q=6$ 周，所以 $\zeta=6\times0.667=4$（不是 9）。但本章 5.5 节模拟却写 $\alpha=1.5$ 位/周，$\zeta=9$。这两个口径互为本末倒置，后文会专门标注；先记住：**算 $\zeta$ 前必须把 $Q$ 与 $\alpha$ 的单位统一。**

**情形 2：多发性骨髓瘤自体干细胞移植。** 毒性可在前 30 天内任何时刻发生；疗效只在移植后第 90 天评价（尿/血清无 MM 蛋白且骨髓浆细胞 <5%）。若入组 3 位/月，在任一患者的疗效判读前，约已入组 9 位患者；用第 1–3 位（队列 1）的 $Y_E,Y_T$ 为第 4–6 位（队列 2）选剂量，在不推迟治疗的前提下不可能。

情形 2 的 $\zeta$：以周为单位，$\alpha=3/4.3=0.698$ 位/周，$Q_E=12.85$ 周，$\zeta=8.97$。同样，5.5 节写 $\alpha=2.1$ 位/周，$\zeta=27$；这是另一个口径。

### 交互演示：图 5.1　缺失结局与决策时点

```html
<div class="viz" data-viz id="viz-05-missing">
  <div class="viz-head">
    <p class="viz-title">图 5.1（教程重画原书 Figure 5.1）　评估窗口、入组速率与缺失结局</p>
    <p class="viz-sub">每位患者一条水平线，长度为一个评估窗口 $Q$；叉号是结局事件发生的时刻；竖线是当前决策时点 $V$。拖动 $\alpha$、$Q$、$V$，观察哪些患者的结局在决策时仍缺失。数据为教学构造，不是原书受试者数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="acc-05">入组速率 $\alpha$（位/周）：<output id="acc-05-out">1.0</output></label>
        <input type="range" id="acc-05" min="0.5" max="4" step="0.1" value="1">
      </div>
      <div class="ctl">
        <label for="q-05">评估窗口 $Q$（周）：<output id="q-05-out">6.0</output></label>
        <input type="range" id="q-05" min="2" max="8" step="0.5" value="6">
      </div>
      <div class="ctl">
        <label for="v-05">决策时点 $V$（周）：<output id="v-05-out">3.0</output></label>
        <input type="range" id="v-05" min="0.5" max="8" step="0.5" value="3">
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-05-missing" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-05-missing"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>结局已观测</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>结局仍缺失</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>尚未入组</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>事件（×）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-05-missing");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var acc = document.getElementById("acc-05");
    var qEl = document.getElementById("q-05");
    var vEl = document.getElementById("v-05");
    var out = document.getElementById("ro-05-missing");
    // 7 位教学患者；事件时间为入组后的周数，Inf 表示评估期内无事件
    var events = [1.4, Infinity, 2.8, Infinity, 5.1, Infinity, 0.8];

    function draw() {
      var alpha = +acc.value, Q = +qEl.value, V = +vEl.value;
      document.getElementById("acc-05-out").textContent = alpha.toFixed(1);
      document.getElementById("q-05-out").textContent = Q.toFixed(1);
      document.getElementById("v-05-out").textContent = V.toFixed(1);
      var xmax = Math.max(9, V + 1, 6 / alpha + Q);
      var chart = new Chart(host, {
        height: 340,
        xDomain: [0, xmax], yDomain: [0.5, 7.5],
        xTicks: 6, yTicks: 7,
        xLabel: "时间（周）", yLabel: "患者",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      }).setScales([0, xmax], [0.5, 7.5]).axes();

      var enrolled = 0, missing = 0, observed = 0;
      for (var i = 0; i < events.length; i++) {
        var n = i + 1, entry = i / alpha, end = entry + Q;
        var isEnrolled = entry <= V;
        var hasEvent = events[i] <= Q;
        var eventAt = entry + events[i];
        var isObserved = isEnrolled && (eventAt <= V || end <= V);
        var isMissing = isEnrolled && !isObserved;
        if (isEnrolled) enrolled++;
        if (isObserved) observed++;
        if (isMissing) missing++;
        var color = !isEnrolled ? "var(--line-strong)"
                  : isMissing ? "var(--series-2)" : "var(--series-1)";
        chart.line([[entry, n], [end, n]], { color: color, width: 3, opacity: isEnrolled ? 0.95 : 0.45 });
        chart.text(chart.x(entry + 0.03), chart.y(n) - 7,
                   "P" + n, { size: 9, color: "var(--ink-3)" });
        if (hasEvent) {
          chart.text(chart.x(eventAt), chart.y(n) - 9, "×",
                     { anchor: "middle", size: 15, weight: 700, color: "var(--series-3)" });
        }
      }
      chart.vline(V, { color: "var(--ink-2)", width: 1.4, dash: "5 4" });
      chart.text(chart.x(V) - 5, chart.m.top + 12, "决策时点 V",
                 { anchor: "end", size: 11, weight: 600 });
      var zeta = alpha * Q;
      out.innerHTML =
        "<strong>ζ = α·Q = " + zeta.toFixed(1) + "。</strong>" +
        "此刻已入组 " + enrolled + " 位；结局已观测 " + observed + " 位；结局仍缺失 " + missing + " 位。<br>" +
        (zeta <= 1
          ? "ζ≤1：新患者到达时，上一位的评估通常已完成，标准自适应规则可直接套用。"
          : "ζ>1：决策时点有患者在飞；若把缺失当成 0，就会低估毒性/疗效，若直接丢弃则样本有偏。") +
        "<br><span class='muted'>本例固定 7 位患者、事件时刻为教学构造；原书 Figure 5.1 只画了 2 位患者。</span>";
    }
    [acc, qEl, vEl].forEach(function (z) { z.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读这张图**：先把 $\alpha$ 调到 1、$Q=6$、$V=3$。P1 的叉号在 V 之前，已观测；P2、P3、P4 在 V 时已入组但结局未判读，显示为橙色；P5 以后尚未入组。再把 $\alpha$ 调到 3，入组变快，V 时刻“在飞”的患者增多，$\zeta$ 从 6 变成 18。把 $Q$ 调到 2，$\zeta$ 降到 2，几乎所有已入组患者的结局都能在 V 前判读。**结论：迟发性不是结局的固有属性，而是 $Q$ 与 $\alpha$ 的乘积。**

### 5.1.5 本章的边界

本章的方法适用于任何“结局依赖”的序贯设计，不限于 Ⅰ–Ⅱ 期。它不解决“评价窗口本身选得对不对”的问题，也不解决“不同结局的临床重要性如何加权”的问题；那些属于第 4、6 章。它只解决：**当结局尚未观测时，如何在不等待、不拒收、不把缺失当 0 的前提下继续做决策。**

---

## 5.2 将迟发性事件视为缺失数据

### 5.2.1 数据结构

标准完整数据：

$$
\mathcal D(Y)=\{(d_{[1]},Y_{1,E},Y_{1,T}),\ldots,(d_{[n]},Y_{n,E},Y_{n,T})\}.
$$

期中决策时，某些 $Y_{i,k}$ 尚未观测。把已观测部分记为 $\mathcal D_{\mathrm{obs}}(Y)$，缺失部分记为 $\mathcal D_{\mathrm{mis}}(Y)$。策略是：用 $\mathcal D_{\mathrm{obs}}(Y)$ 与部分随访信息填补 $\mathcal D_{\mathrm{mis}}(Y)$，构造一个完整的 $\mathcal D(Y)$，再套用原设计。

记 $X_k$ 为结局 $k$ 的发生时间，$Q=\max\{Q_T,Q_E\}$，$V$ 为随访时间（按设计 $V\le Q$）。两种观测方式：

- **情形 1**：$Y_E$ 可实时观测，$Y_E=I(X_E\le Q_E)$；$Y_T=I(X_T\le Q_T)$。
- **情形 2**：$Y_E$ 只在 $Q_E$ 判读，不存在随机 $X_E$；$Y_T=I(X_T\le Q_T)$。

若疗效按周期复查，$X_E$ 是区间删失的；可把 $X_E$ 放在已知发生区间的中点，或在区间内随机取一个值（平滑处理）。若患者在 $Q_E$ 前死亡，定义 $Y_E=0$，等价于 $X_E=\infty$；毒性侧把 $X_T$ 定义为非致死性毒性或死亡的发生时间。

### 5.2.2 三种缺失机制

记 $M_k=I(Y_k\text{ missing})$，$Y_k=(Y_{k,\mathrm{obs}},Y_{k,\mathrm{mis}})$。缺失机制由 $f(M_k\mid Y_k,\theta)$ 刻画。

- **MCAR（完全随机缺失）**：$f(M_k\mid Y_k,\theta)=f(M_k\mid\theta)$。缺失不依赖任何 $Y_k$ 取值。
- **MAR（随机缺失）**：$f(M_k\mid Y_k,\theta)=f(M_k\mid Y_{k,\mathrm{obs}},\theta)$。缺失只依赖已观测部分。
- **NI / MNAR（不可忽略缺失）**：$f(M_k\mid Y_k,\theta)=f(M_k\mid Y_{k,\mathrm{mis}},\theta)$。缺失依赖未观测值。

在 NI 情形下，必须把缺失机制与结局过程联合建模，否则推断有偏。

### 5.2.3 迟发性结局的缺失机制 (5.1)

设患者在评价区间 $[0,Q_k]$ 内、随访时间 $V$ 处做决策，可观测时间 $X_k^o=V\wedge X_k$。假设 $V$ 与 $X_k$ 独立，则

$$
Y_k=
\begin{cases}
\text{missing}, & X_k>V \text{ 且 } V<Q_k \quad (X_k^o=V),\\
1, & X_k\le V\le Q_k \quad (X_k^o=X_k),\\
0, & X_k>V=Q_k \quad (X_k^o=Q_k).
\end{cases} \tag{5.1}
$$

翻成白话：

- 事件已经发生，且发生在 V 之前 → 观测到 $Y_k=1$；
- 随访已满 $Q_k$，事件仍未发生 → 观测到 $Y_k=0$；
- 事件未发生、随访又没满 → **缺失**。

**定理（原书 p.93）**：在 (5.1) 下，迟发性结局诱导的缺失是**不可忽略**的，且

$$
\Pr(M_k=1\mid Y_k=0)>\Pr(M_k=1\mid Y_k=1),\qquad k=E,T.
$$

证明思路（Liu et al., 2013）：在 $[0,Q_k]$ 内不会发生事件的患者，只要随访未满就一定是缺失；已经发生事件的患者，只要事件发生在 V 之前就已观测。因此“无事件者”的缺失概率更高。图 5.1 中 P2（无毒性）在 V=2 到 6 周之间始终缺失，而 P1（第 1–2 周发生毒性）在 V=2 时已观测。

由 Bayes 法则，上述不等式等价于

$$
\frac{\pi_k}{1-\pi_k}>\frac{\Pr(Y_k=1\mid M_k=1)}{\Pr(Y_k=0\mid M_k=1)}.
$$

也就是说，**一旦知道结局缺失，事件发生的 odds 会下降**。缺失指示变量 $M_k$ 携带了关于未来 $Y_k$ 的信息；这就是为什么“把缺失丢掉、只用完整病例”会有偏——观测样本里事件比例被系统性抬高了。

### 5.2.4 扩展数据与非可识别性

由于 $X_k^o$ 决定 $M_k$，把第 $i$ 位患者的数据从 $(d_{[i]},Y_{i,E},Y_{i,T})$ 扩展为

$$
(d_{[i]},Y_{i,E},Y_{i,T},X_{i,E}^o,X_{i,T}^o),
$$

前 $n$ 位的扩展期中数据记为

$$
\mathcal D_n=\{(d_{[1]},Y_{1,E},Y_{1,T},X_{1,E}^o,X_{1,T}^o),\ldots,(d_{[n]},Y_{n,E},Y_{n,T},X_{n,E}^o,X_{n,T}^o)\}.
$$

填补就基于 $\mathcal D_n$。一般 NI 缺失模型会有**不可识别**问题：观测数据不提供关于缺失机制的信息，参数无法唯一确定。这里不会：缺失机制 (5.1) **已知**，由设计决定。这是该方法能成立的关键。

### 5.2.5 通用三步与相对优势

原书把方法压缩为三步（p.95）：

1. 把迟发性结局表述为缺失数据；
2. 填补缺失值、补全数据集；
3. 在补全数据上套用既有试验设计。

填补可以显式（多重填补），也可以隐式（MCMC 的迭代步骤，即贝叶斯数据增广）。相对 TITE-CRM 的加权法，优势有三：

- **通用**：任何结局依赖设计都能加这个模块，且无缺失时退回原设计；
- **基于似然**：TITE-CRM 用伪似然，未必对应真实数据似然；
- **对填补模型误设稳健**：观测到的应答数据原样保留，误设只影响被填补的数据；随着随访完成，影响会衰减并最终消失。相比之下，把毒性/疗效直接当事件时间、把未观测结局当删失的方法，必须假定特定生存分布，误设的影响会贯穿整个试验。

---

## 5.3 概率模型

### 5.3.1 为什么 $X_k^o$ 有信息

关键恒等式：

$$
\Pr(Y_k=1\mid X_k^o=V<X_k)
=1-\frac{\Pr(Q_k<X_k)}{\Pr(X_k^o=V<X_k)}.
$$

当 $X_k^o$ 从 0 增到 $Q_k$，这个条件概率必须下降：随访越久仍未发生事件，事件越可能根本不发生。这也是 TITE-CRM 加权法的出发点，但本章不走加权，而是走生存模型 + 填补。

### 5.3.2 分段指数边际

对 $[X_k\mid d,Y_k=1]$ 假设分段指数边际：把 $[0,Q_k]$ 分成 $L_k$ 个区间

$$
[0,h_{k,1}),[h_{k,1},h_{k,2}),\ldots,[h_{k,L_k-1},h_{k,L_k}],
$$

在 $[h_{k,l-1},h_{k,l})$ 上风险为 $\lambda_{k,l}$。则

$$
S_k(t\mid Y_k=1,\lambda)=\exp\left\{-\sum_{l=1}^{L_k}w_{k,l}(t)\lambda_{k,l}\right\},\qquad t>0, \tag{5.3a}
$$

其中

$$
w_{k,l}(t)=
\begin{cases}
h_{k,l}-h_{k,l-1}, & t>h_{k,l},\\
t-h_{k,l-1}, & t\in[h_{k,l-1},h_{k,l}),\\
0, & \text{其他}.
\end{cases}
$$

直观：$w_{k,l}(t)$ 是“在区间 $l$ 内已经停留的时间”，风险按停留时间累加。

理论上可以把 $\lambda_{k,l}$ 换成 $\lambda_{k,l}\exp(\gamma_k d)$，允许事件时间随剂量变化（分段指数基线的比例风险模型）。但原书指出：数值研究表明这样做不改进设计，因为几乎没有信息估计 $\gamma_k$。**在小型 Ⅰ–Ⅱ 期试验里，参数越多不等于设计越好；不可估的参数只会增加方差。**

### 5.3.3 联合条件生存与 Clayton copula

填补需要

$$
S(t_E,t_T\mid a,b)=\Pr(X_E>t_E,X_T>t_T\mid Y_E=a,Y_T=b),
$$

对 $(a,b)=(0,1),(1,0),(1,1)$。

假设条件独立：

$$
S_k(t_k\mid Y_E,Y_T)=S_k(t_k\mid Y_k),\qquad k=E,T.
$$

这意味着：

- $S(t_E,t_T\mid1,0)$ 由 $X_E$ 的边际决定；
- $S(t_E,t_T\mid0,1)$ 由 $X_T$ 的边际决定；
- 只有 $S(t_E,t_T\mid1,1)$ 需要 $X_E$ 与 $X_T$ 的联合分布。

用 Clayton copula（$\phi\ge0$）定义联合：

$$
S(t_E,t_T\mid1,1)
=\left\{S_E(t_E\mid Y_E=1)^{-1/\phi}
+S_T(t_T\mid Y_T=1)^{-1/\phi}-1\right\}^{-\phi}
=\left\{\exp\left(\sum_{l=1}^{L_E}\lambda_{E,l}w_{E,l}/\phi\right)
+\exp\left(\sum_{l=1}^{L_T}\lambda_{T,l}w_{T,l}/\phi\right)-1\right\}^{-\phi}. \tag{5.3b}
$$

定义删失示性变量 $\epsilon_k=I(X_k^o=X_k)$，$\lambda=(\lambda_E,\lambda_T)$，$\xi=(\phi+1)/\phi$，$f_k$ 为 $X_k$ 的密度，以及

$$
W(X_E^o,X_T^o)=S_E(X_E^o\mid Y_E=1)^{-1/\phi}
+S_T(X_T^o\mid Y_T=1)^{-1/\phi}-1.
$$

### 5.3.4 似然与 Table 5.1

$\mathcal D$ 的似然取决于 $Y_E,Y_T$ 以及 $X_E,X_T$ 的删失模式。当 $(Y_E,Y_T)=(1,1)$ 时，按 $(\epsilon_E,\epsilon_T)$ 有四种形式：

| $(\epsilon_E,\epsilon_T)$ | $\mathcal L(\mathcal D\mid\lambda,\phi)$ |
|---|---|
| $(0,0)$ | $W(X_E^o,X_T^o)^{-\phi}$ |
| $(0,1)$ | $W(X_E^o,X_T^o)^{-\phi-1}f_T(X_T^o\mid Y_T=1)S_T(X_T^o\mid Y_T=1)^{\xi}$ |
| $(1,0)$ | $W(X_E^o,X_T^o)^{-\phi-1}f_E(X_E^o\mid Y_E=1)S_E(X_E^o\mid Y_E=1)^{\xi}$ |
| $(1,1)$ | $\xi W(X_E^o,X_T^o)^{-\phi-2}\prod_{k=E}^T f_k(X_k^o\mid Y_k=1)\left\{\prod_{k=E}^T S_k(X_k^o\mid Y_k=1)\right\}^{\xi}$ |

**Table 5.1**（原书 p.97；本讲重画为 HTML 表）。

当 $(Y_E,Y_T)=(1,0)$ 或 $(0,1)$ 时，似然为

$$
\mathcal L(\mathcal D\mid\lambda,\phi)
=\left[\{f_E(X_E^o\mid Y_E=1)\}^{\epsilon_E}
\{S_E(X_E^o\mid Y_E=1)\}^{1-\epsilon_E}\right]^{Y_E(1-Y_T)}
\left[\{f_T(X_T^o\mid Y_T=1)\}^{\epsilon_T}
\{S_T(X_T^o\mid Y_T=1)\}^{1-\epsilon_T}\right]^{Y_T(1-Y_E)}.
$$

读法：只有一个事件发生时，联合分布退化为该事件的边际；另一个结局为 0 的个体不贡献事件时间密度，只通过“未发生”进入联合概率（已经由 $Y$ 的取值承担）。

---

## 5.4 延迟结局的填补

### 5.4.1 完整数据似然

令

$$
\pi_{a,b}(d,\theta)=\Pr(Y_E=a,Y_T=b\mid d,\theta),\qquad a,b\in\{0,1\}.
$$

无缺失时，

$$
\mathcal L(\mathcal D_n(Y)\mid\theta)
=\prod_{i=1}^{n}\prod_{a=0}^{1}\prod_{b=0}^{1}
\{\pi_{a,b}(d_{[i]},\theta)\}^{I\{(Y_{i,E},Y_{i,T})=(a,b)\}}. \tag{5.2}
$$

后验 $f(\theta\mid\mathcal D_n(Y))\propto\mathcal L(\mathcal D_n(Y)\mid\theta)f(\theta)$。

有缺失时，贝叶斯数据增广在两步之间迭代：

1. **填补步**：从缺失 $Y_k$ 的全条件分布中抽样；
2. **后验步**：用补全数据计算后验。

填补依赖于所假设的剂量–结局模型；这是它的代价，也是它稳健性的来源（误设只影响缺失部分）。

### 5.4.2 三种缺失模式与 $S_{ab}$

两个二元结局意味着三种模式：

1. $Y_E$ 缺失、$Y_T$ 已观测；
2. $Y_T$ 缺失、$Y_E$ 已观测；
3. $Y_E$ 与 $Y_T$ 都缺失。

定义

$$
S_{ab}=\Pr(X_E>V,X_T>V\mid Y_E=a,Y_T=b),\qquad a,b\in\{0,1\}. \tag{5.3}
$$

由于 $0\le V\le Q_k$ 时 $\Pr(X_k>V\mid Y_k=0)=1$，所以 $S_{00}=1$；并且

$$
S_{10}=\Pr(X_E>V\mid Y_E=1,Y_T=0),\qquad
S_{01}=\Pr(X_T>V\mid Y_E=0,Y_T=1).
$$

只有 $S_{11}$ 需要 $(X_E,X_T)$ 的联合分布（Clayton copula 在这里发挥作用）。

### 5.4.3 全条件预测概率

原书 p.98 给出三种填补分布。

**(a) $Y_E$ 缺失、$Y_T$ 已观测：**

$$
\Pr(Y_E=1\mid\mathcal D)
=\left\{\frac{\pi_{1,1}S_{10}}{\pi_{1,1}S_{10}+\pi_{0,1}}\right\}^{Y_T}
\left\{\frac{\pi_{1,0}S_{10}}{\pi_{1,0}S_{10}+\pi_{0,0}}\right\}^{1-Y_T}.
$$

为什么分母里没有 $S$ 的项？因为 $Y_E=0$ 意味着 $X_E>Q_E\ge V$，所以 $S_{0,b}=1$。$S_{10}$ 是“已知 $Y_E=1$ 时，$X_E$ 超过 V 的概率”；条件独立使它不依赖 $Y_T$。

**(b) $Y_T$ 缺失、$Y_E$ 已观测：**

$$
\Pr(Y_T=1\mid\mathcal D)
=\left\{\frac{\pi_{1,1}S_{01}}{\pi_{1,1}S_{01}+\pi_{1,0}}\right\}^{Y_E}
\left\{\frac{\pi_{0,1}S_{01}}{\pi_{0,1}S_{01}+\pi_{0,0}}\right\}^{1-Y_E}.
$$

**(c) $Y_E$ 与 $Y_T$ 都缺失：**

$$
\Pr(Y_E=y,Y_T=z\mid\mathcal D)
=\frac{\pi_{y,z}S_{yz}}{\sum_{a=0}^{1}\sum_{b=0}^{1}\pi_{a,b}S_{ab}},
\qquad y,z=0,1.
$$

这些量都是**预测概率**：形式为 $\Pr(\text{未来事件}\mid\text{已观测数据})$。它们是数据增广填补步的抽样分布。

### 5.4.4 后验步与情形 2

后验步分两层：

1. 从 $f(\theta\mid\mathcal D(Y))$ 抽 $\theta$；
2. 对每个 $l=1,\ldots,L_k$、$k=E,T$，从 $f(\lambda,\phi\mid\mathcal D,\theta)$ 抽 $\phi$ 与 $\lambda_{k,l}$。

迭代到 Markov 链收敛；后验用自适应拒绝 Metropolis 抽样（ARMS, Gilks et al., 1995）。

情形 2 在分析上简单得多：$Y_E$ 只在 $Q_E$ 判读，不存在随机 $X_E$；在所有 $V<Q_E$，$Y_E$ 是 MCAR。**但执行上更难**：每位患者都必须等满 $Q_E=90$ 天，期间没有任何关于 $Y_E$ 的信息。对 $\pi_E$ 的推断完全依赖已观测的 $Y_E$；$Y_T$ 则可用事件时间 $(X_T^o,\epsilon_T)$ 与 $X_T$ 边际来填补。

**一句话对照**：情形 1 分析复杂、执行相对可行；情形 2 分析简单、执行最难。不要因为“模型简单”就以为“试验好做”。

---

## 5.5 示例：LO-EffTox

### 5.5.1 模型

把第 4 章的 EffTox 套上缺失数据模块，得到 Late-onset EffTox（LO-EffTox）。边际概率取二次型：

$$
\pi_k=\operatorname{logit}^{-1}\{\mu_k+\beta_{k,1}d+\beta_{k,2}d^2\},\qquad k=E,T,
$$

联合概率用 FGM copula。注意这里的 $d$ 是标准化剂量，不是原始 mg/m²。

### 5.5.2 先验

六个回归参数取 iid Cauchy(0, 2.5)，再把六个位置参数从 0 平移到

$$
\widetilde\mu=(\widetilde\mu_{\mu_T},\widetilde\mu_{\beta_{T,1}},\widetilde\mu_{\beta_{T,2}},
\widetilde\mu_{\mu_E},\widetilde\mu_{\beta_{E,1}},\widetilde\mu_{\beta_{E,2}}).
$$

平移量由专家对每个剂量给出的 $\pi_E$、$\pi_T$ 均值反解：

$$
E\{\operatorname{logit}(\widetilde m_{k,d_j})\}
=\widetilde\mu_{\mu_k}+\widetilde\mu_{\beta_{k,1}}d_j+\widetilde\mu_{\beta_{k,2}}d_j^2,
$$

用最小二乘解三个超参数。这与第 3 章、第 4 章的校准逻辑相同：**专家给的是剂量–结局均值，不是回归系数；系数由均值反推。**

对 $\lambda$ 取模糊先验：假设 $[X_k\mid Y_k=1]\sim\mathrm{Unif}(0,Q_k)$，则分段区间中点的风险为

$$
\widetilde\lambda_{k,l}=\frac{L_k}{Q_k(L_k-l+0.5)}. \tag{5.4}
$$

并取

$$
\lambda_{k,l}\sim\mathrm{Gam}(\widetilde\lambda_{k,l}/C,1/C),
$$

于是先验均值为 $\widetilde\lambda_{k,l}$、方差为 $C\widetilde\lambda_{k,l}$。$C$ 是调节参数，原书初步模拟取 $C=2$，认为先验足够模糊且运行特性良好。最后 $\psi\sim N(0,1)$，$\phi\sim\mathrm{Gam}(0.2,0.2)$。

### 5.5.3 剂量、专家均值与超参数

五个标准化剂量：

$$
d=(-0.75,-0.21,0.11,0.34,0.51),
$$

中心 0、标准差约 0.5。专家均值：

$$
\pi_E: (0.15,0.20,0.25,0.30,0.35),\qquad
\pi_T: (0.15,0.20,0.27,0.35,0.45).
$$

最小二乘解（R 复算，见下文）：

$$
(\widetilde\mu_{\mu_E},\widetilde\mu_{\beta_{E,1}},\widetilde\mu_{\beta_{E,2}})
=(-1.2059,0.9620,0.3457),
$$

$$
(\widetilde\mu_{\mu_T},\widetilde\mu_{\beta_{T,1}},\widetilde\mu_{\beta_{T,2}})
=(-1.1525,1.3922,0.8320).
$$

原书印 $(-1.21,.96,.35)$ 与 $(-1.16,1.39,.85)$，四舍五入一致。

### 5.5.4 分段风险先验与一个不一致

取 $L_k=6$。情形 1（$Q_E=Q_T=6$ 周）由 (5.4)：

$$
(\widetilde\lambda_{E,1},\ldots,\widetilde\lambda_{E,6})
=(\widetilde\lambda_{T,1},\ldots,\widetilde\lambda_{T,6})
=(0.182,0.222,0.286,0.400,0.667,2.000).
$$

情形 2 原书印

$$
(\widetilde\lambda_{T,1},\ldots,\widetilde\lambda_{T,6})
=(0.364,0.444,0.571,0.800,1.333,4.000).
$$

但正文写 $Q_T=30$ 天 $=4.3$ 周。把 4.3 代入 (5.4) 得到的是

$$
(0.254,0.310,0.399,0.558,0.930,2.791),
$$

不是表中的数。表中的数恰好是把 $Q_T$ 当作 **3 周** 的结果。这是一个必须标注的内部不一致；本讲照录原表数值，同时给出按 4.3 周复算的版本。**实际实现时应先统一时间单位，再谈先验数值。**

### 5.5.5 目标等值线与决策规则

目标等值线由三个目标点拟合二次曲线：

$$
(\pi_E,\pi_T)=(0.15,0),(0.45,0.20),(1,0.60),
$$

得到

$$
\pi_T=-0.0952+0.6239\pi_E+0.0713\pi_E^2.
$$

可接受性界限：$\underline\pi_E=0.25$，$\overline\pi_T=0.35$；决策界值 $p_E=p_T=0.10$。试验规模：48 位患者，16 个 3 人队列。

### 交互演示：图 5.2　目标等值线与可接受区域

```html
<div class="viz" data-viz id="viz-05-contour">
  <div class="viz-head">
    <p class="viz-title">图 5.2（教程重画原书 Figure 5.2）　目标等值线与等可取线</p>
    <p class="viz-sub">实线是目标等值线 $\pi_T=-.0952+.6239\pi_E+.0713\pi_E^2$；虚线是原书示意性的“等可取”等值线。可接受区域为 $\pi_E\ge.25$ 且 $\pi_T\le.35$。拖动候选点观察它在目标线上方还是下方。$\delta$ 的具体函数原书未给出，本图不伪造 $\delta$ 数值。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ce-05">候选 $\pi_E$：<output id="ce-05-out">0.35</output></label>
        <input type="range" id="ce-05" min="0" max="1" step="0.01" value="0.35">
      </div>
      <div class="ctl">
        <label for="ct-05">候选 $\pi_T$：<output id="ct-05-out">0.10</output></label>
        <input type="range" id="ct-05" min="0" max="1" step="0.01" value="0.10">
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-05-contour" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-05-contour"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>目标等值线</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>等可取线（示意）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>候选剂量</span>
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.18"></span>可接受区域</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-05-contour");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var pe = document.getElementById("ce-05");
    var pt = document.getElementById("ct-05");
    var out = document.getElementById("ro-05-contour");

    function f(e) { return -0.0952 + 0.6239 * e + 0.0713 * e * e; }

    function draw() {
      var e = +pe.value, t = +pt.value;
      document.getElementById("ce-05-out").textContent = e.toFixed(2);
      document.getElementById("ct-05-out").textContent = t.toFixed(2);
      var chart = new Chart(host, {
        height: 360,
        xDomain: [0, 1], yDomain: [0, 1],
        xTicks: 5, yTicks: 5,
        xLabel: "疗效概率 πE", yLabel: "毒性概率 πT",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      }).setScales([0, 1], [0, 1]).axes();

      chart.rect(0.25, 0, 0.75, 0.35, { color: "var(--series-1)", opacity: 0.12 });
      chart.vline(0.25, { color: "var(--line-strong)", dash: "3 3", label: "πE 下限 .25" });
      chart.hline(0.35, { color: "var(--line-strong)", dash: "3 3", label: "πT 上限 .35" });

      // 目标等值线
      var target = [];
      for (var i = 0; i <= 200; i++) {
        var ee = i / 200, tt = f(ee);
        if (tt >= 0 && tt <= 1) target.push([ee, tt]);
      }
      chart.line(target, { color: "var(--series-1)", width: 2.6 });

      // 示意性等可取线：目标线的垂直平移
      [-0.35, -0.18, 0.12, 0.30, 0.48].forEach(function (d) {
        var pts = [];
        for (var i = 0; i <= 200; i++) {
          var ee = i / 200, tt = f(ee) + d;
          if (tt >= 0 && tt <= 1) pts.push([ee, tt]);
        }
        if (pts.length > 1) chart.line(pts, {
          color: "var(--series-3)", width: 1.2, opacity: 0.55, dash: "5 4"
        });
      });

      chart.dots([[e, t]], { color: "var(--series-2)", r: 6 });
      chart.text(chart.x(e) + 8, chart.y(t) + 20,
                 "候选 (" + e.toFixed(2) + "," + t.toFixed(2) + ")",
                 { size: 11, weight: 600 });
      var gap = t - f(e);
      var acceptable = e >= 0.25 && t <= 0.35;
      out.innerHTML =
        "<strong>候选点：πE=" + e.toFixed(2) + "，πT=" + t.toFixed(2) + "。</strong>" +
        "目标线在同一 πE 处给出 πT=" + f(e).toFixed(3) + "；候选点位于目标线" +
        (gap > 0 ? "上方（毒性高于目标，较不可取）" : gap < 0 ? "下方（毒性低于目标，较可取）" : "上") +
        "，垂直差 " + (gap >= 0 ? "+" : "") + gap.toFixed(3) + "。<br>" +
        (acceptable ? "按 πE≥.25 且 πT≤.35，属于可接受区域。" : "按 πE≥.25 且 πT≤.35，不属于可接受区域。") +
        " 原书 Table 5.2 的 δ 值无法由这条曲线逐点复算；本图只讨论相对位置，不冒充 δ。<br>" +
        "<span class='muted'>目标等值线为原书二次拟合；虚线为按原图目测的示意等可取线，非精确复现。</span>";
    }
    [pe, pt].forEach(function (z) { z.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读**：把候选点拖到 $(.05,.03)$，它几乎在目标线上（垂直差 +.09，因为目标线在此处为负，实际目标毒性是 0）；拖到 $(.50,.60)$，它在目标线上方 .36，且 $\pi_T$ 超过 .35，双重不可取。可接受区域只解决“安全/有效门槛”，目标等值线解决“在门槛内谁更优”；两者不能互相替代。

### 5.5.6 三种比较方法

- **One Level Down（降一级）**：若当前最优剂量 $d_j$ 尚未被充分评价（$Y_E$ 或 $Y_T$ 缺失），新患者一律用 $d_{j-1}$。
- **Look Ahead（前瞻）**：对 $\mathcal D_{\mathrm{mis}}(Y)$ 的每一种可能取值 $\widetilde{\mathcal D}_{\mathrm{mis}}(Y)$，用补全数据算 $d^{opt}$。若所有可能补全都给出同一剂量，立即治疗下一位；否则只能等待或拒收。
- **Complete Case（完整病例）**：只用 $Y_E,Y_T$ 都观测到的患者算 $d^{opt}$，忽略缺失者。

这三种方法分别是“保守降级”“枚举未来”“丢弃缺失”。它们都不是缺失数据填补。

### 5.5.7 两个评价指标

记剂量 $d_j$ 的真实可取性为 $\delta_j^{true}$，真实可接受集为 $\mathcal A^{true}$。

**可取性加权选中比例**：

$$
\bar\delta=\frac{\sum_{j=1}^{5}\delta_j^{true}\Pr(\text{select }d_j)I(d_j\in\mathcal A^{true})}
{\sum_{j=1}^{5}\delta_j^{true}I(d_j\in\mathcal A^{true})}.
$$

它衡量剂量选择的可靠性，因而反映对未来患者的潜在获益。

**疗效/毒性暴露比**：

$$
N_E/N_T,
$$

其中 $N_E,N_T$ 分别是试验中经历疗效与毒性的患者人数。它衡量对试验内患者的获益，可视为伦理可取性的一个指数。

**Table 5.2（教程重画原书 Table 5.2）** 每个情景第一行是真值对 $(\pi_E^{true},\pi_T^{true})$，第二行是原书报告的可取性 $\delta$。原表没有给出 $\delta$ 的生成公式；本讲照录数值，不做公式反推。

| 情景 | 剂量 1 | 剂量 2 | 剂量 3 | 剂量 4 | 剂量 5 |
|---|---|---|---|---|---|
| 1 | (.05,.03)<br>.52 | (.10,.05)<br>.53 | (.20,.07)<br>.58 | (.25,.08)<br>.61 | (.35,.10)<br>.67 |
| 2 | (.02,.10)<br>.43 | (.10,.15)<br>.43 | (.40,.20)<br>.59 | (.45,.30)<br>.52 | (.50,.60)<br>.32 |
| 3 | (.18,.20)<br>.44 | (.28,.24)<br>.46 | (.55,.28)<br>.62 | (.74,.31)<br>.76 | (.79,.33)<br>.78 |
| 4 | (.20,.10)<br>.55 | (.50,.19)<br>.69 | (.52,.23)<br>.66 | (.54,.44)<br>.45 | (.56,.54)<br>.38 |

### 交互演示：图 5.3　四个情景的剂量–疗效/毒性曲线

```html
<div class="viz" data-viz id="viz-05-doses">
  <div class="viz-head">
    <p class="viz-title">图 5.3（教程重画原书 Figure 5.3）　真实剂量–疗效与剂量–毒性曲线</p>
    <p class="viz-sub">实线圆点为 $\pi_E^{true}(d)$，虚线三角为 $\pi_T^{true}(d)$；水平虚线是 $\overline\pi_T=.35$ 与 $\underline\pi_E=.25$。数值逐格取自 Table 5.2；δ 为原表报告值。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:320px">
        <label>模拟情景</label>
        <div style="display:flex;gap:8px;margin-top:5px">
          <button class="btn" data-sc-05="1">情景 1</button>
          <button class="btn" data-sc-05="2">情景 2</button>
          <button class="btn" data-sc-05="3">情景 3</button>
          <button class="btn" data-sc-05="4">情景 4</button>
        </div>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-05-doses" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-05-doses"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>疗效 πE（圆点）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>毒性 πT（三角）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>可接受区域</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-05-doses");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-05-doses");
    var scenarios = {
      1: { e: [.05,.10,.20,.25,.35], t: [.03,.05,.07,.08,.10], d: [.52,.53,.58,.61,.67] },
      2: { e: [.02,.10,.40,.45,.50], t: [.10,.15,.20,.30,.60], d: [.43,.43,.59,.52,.32] },
      3: { e: [.18,.28,.55,.74,.79], t: [.20,.24,.28,.31,.33], d: [.44,.46,.62,.76,.78] },
      4: { e: [.20,.50,.52,.54,.56], t: [.10,.19,.23,.44,.54], d: [.55,.69,.66,.45,.38] }
    };
    var cur = 1;

    function draw() {
      var s = scenarios[cur];
      var chart = new Chart(host, {
        height: 340,
        xDomain: [0, 6], yDomain: [0, 1],
        xTicks: 6, yTicks: 5,
        xLabel: "标准化剂量 d", yLabel: "概率",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      }).setScales([0, 6], [0, 1]).axes();

      chart.rect(0.25, 0, 5.7, 0.35, { color: "var(--series-2)", opacity: 0.10 });
      chart.vline(0.25, { color: "var(--line-strong)", dash: "3 3", label: "πE 下限 .25" });
      chart.hline(0.35, { color: "var(--line-strong)", dash: "3 3", label: "πT 上限 .35" });

      var ptsE = [], ptsT = [];
      for (var j = 0; j < 5; j++) {
        ptsE.push([j + 1, s.e[j]]);
        ptsT.push([j + 1, s.t[j]]);
        chart.text(chart.x(j + 1), chart.y(s.t[j]) - 11, "△",
                   { anchor: "middle", size: 12, weight: 700, color: "var(--series-3)" });
      }
      chart.line(ptsE, { color: "var(--series-1)", width: 2.2 });
      chart.dots(ptsE, { color: "var(--series-1)", r: 4 });
      chart.line(ptsT, { color: "var(--series-3)", width: 1.8, dash: "6 4" });
      var acc = [];
      for (var j = 0; j < 5; j++) {
        if (s.e[j] >= .25 && s.t[j] <= .35) acc.push(j + 1);
      }
      out.innerHTML =
        "<strong>情景 " + cur + "：</strong>真值对 " +
        s.e.map(function (v, j) { return "(" + v.toFixed(2) + "," + s.t[j].toFixed(2) + ")"; }).join("，") +
        "；δ = " + s.d.map(function (v) { return v.toFixed(2); }).join("，") + "。<br>" +
        "满足 πE≥.25 且 πT≤.35 的剂量为 " +
        (acc.length ? "d" + acc.join("、d") : "无") +
        "；其中 δ 最大的是 " + (acc.length ? ("d" + acc.reduce(function (best, j) {
          return s.d[j - 1] > s.d[best - 1] ? j : best;
        }, acc[0])) : "—") + "。<br>" +
        "<span class='muted'>Table 5.2 的真值与 δ 为原书报告值；δ 的生成公式原书未给出。</span>";
    }
    var btns = host.parentNode.querySelectorAll("[data-sc-05]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        cur = +b.getAttribute("data-sc-05"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读**：逐个点四个情景。情景 1 的毒性曲线整体在 .10 以下，但疗效也低；可接受集是 d4–d5。情景 2 的 d5 出现“疗效 .50、毒性 .60”的陡升，δ 反而掉到 .32——安全与疗效同时看时，高疗效不能抵消过高毒性。情景 3 的疗效随剂量大幅上升、毒性温和，可接受集覆盖 d2–d5。情景 4 的毒性在 d4 后跳升，可接受集止于 d3。**同一个“最优剂量”必须在可接受集内选，而不是在全体剂量上选。**

### 5.5.8 模拟结果

原书 Figure 5.4（情形 1）与 Figure 5.6（情形 2）把四种方法画在 $(\bar\delta,N_E/N_T)$ 平面上：右上更可取，左下更不可取。文字结论：

- **降一级**：在两个指标上都很差；保守降级牺牲了疗效，也没有换来足够的毒性保护。
- **前瞻**：$\bar\delta$ 与 LO-EffTox 大致相当，$N_E/N_T$ 也接近；但它拒绝大量患者（四个情景中每个都超过 50 位），试验非常长（Figure 5.5）。表面上的“相当”只说明了一部分。
- **完整病例**：LO-EffTox 的 $\bar\delta$ 要么相近、要么大得多，$N_E/N_T$ 相近；完整病例丢弃缺失患者，早期样本被事件偏置。
- **LO-EffTox**：在情形 2 同样通常优于三种替代方法；前瞻的选中比例接近，但代价是更长的试验和更多被拒患者。

### 交互演示：图 5.4　四种方法的 $(\bar\delta,N_E/N_T)$ 散点

```html
<div class="viz" data-viz id="viz-05-sim">
  <div class="viz-head">
    <p class="viz-title">图 5.4（教程重画原书 Figures 5.4 与 5.6）　模拟结果：情形 1 与情形 2</p>
    <p class="viz-sub">横轴为可取性加权选中比例 $\bar\delta$，纵轴为 $N_E/N_T$；右上更可取。切换情形与方法，观察各情景的落点。坐标为按原图目测的教学重画值，非原书数据表。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:230px">
        <label>情形</label>
        <div style="display:flex;gap:8px;margin-top:5px">
          <button class="btn" data-case-05="1">情形 1</button>
          <button class="btn" data-case-05="2">情形 2</button>
        </div>
      </div>
      <div class="ctl" style="min-width:300px">
        <label>显示的方法</label>
        <div style="display:flex;gap:12px;margin-top:5px;flex-wrap:wrap">
          <label><input type="checkbox" id="cb-05-loe" checked> LO-EffTox</label>
          <label><input type="checkbox" id="cb-05-old" checked> 降一级</label>
          <label><input type="checkbox" id="cb-05-look" checked> 前瞻</label>
          <label><input type="checkbox" id="cb-05-cc" checked> 完整病例</label>
        </div>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-05-sim" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-05-sim"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>LO-EffTox（*）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>降一级（▲）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>前瞻（■）</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>完整病例（●）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-05-sim");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-05-sim");
    var case1 = {
      loe:  [[.475,3.10],[.435,1.08],[.257,1.98],[.375,2.03]],
      old:  [[.475,2.45],[.135,1.10],[.245,1.32],[.323,2.28]],
      look: [[.458,3.28],[.455,1.31],[.226,2.00],[.430,2.05]],
      cc:   [[.487,3.03],[.365,1.10],[.252,1.70],[.370,2.07]]
    };
    var case2 = {
      loe:  [[.445,3.22],[.430,1.30],[.245,2.03],[.335,1.70]],
      old:  [[.015,1.90],[.515,0.32],[.190,0.99],[.470,2.27]],
      look: [[.448,3.30],[.440,1.32],[.247,1.98],[.440,2.08]],
      cc:   [[.485,2.62],[.315,0.85],[.245,1.30],[.345,2.03]]
    };
    var marks = { loe: "*", old: "▲", look: "■", cc: "●" };
    var cols = { loe: "var(--series-1)", old: "var(--series-2)", look: "var(--series-3)", cc: "var(--series-4)" };
    var sizes = { loe: 16, old: 12, look: 12, cc: 12 };
    var curCase = 1;
    var cbs = {
      loe: document.getElementById("cb-05-loe"),
      old: document.getElementById("cb-05-old"),
      look: document.getElementById("cb-05-look"),
      cc: document.getElementById("cb-05-cc")
    };

    function draw() {
      var data = curCase === 1 ? case1 : case2;
      var chart = new Chart(host, {
        height: 360,
        xDomain: [0, 0.6], yDomain: [0, 3.5],
        xTicks: 6, yTicks: 7,
        xLabel: "δ̄（可取性加权选中比例）", yLabel: "N_E / N_T",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      }).setScales([0, 0.6], [0, 3.5]).axes();

      var shown = [];
      Object.keys(data).forEach(function (m) {
        if (!cbs[m].checked) return;
        shown.push(m);
        var off = { loe: [10, -5, "start"], old: [-10, -10, "end"],
                    look: [10, 12, "start"], cc: [10, -15, "start"] }[m];
        data[m].forEach(function (p, j) {
          chart.text(chart.x(p[0]), chart.y(p[1]), marks[m],
                     { anchor: "middle", size: sizes[m], weight: 700, color: cols[m] });
          chart.text(chart.x(p[0]) + off[0], chart.y(p[1]) + off[1], String(j + 1),
                     { anchor: off[2], size: 9, color: "var(--ink-3)" });
        });
      });
      var names = { loe: "LO-EffTox（*）", old: "降一级（▲）", look: "前瞻（■）", cc: "完整病例（●）" };
      var msg = "<strong>情形 " + curCase + "：</strong>当前显示 " +
                shown.map(function (m) { return names[m]; }).join("、") +
                "；右上区域更可取。";
      if (shown.indexOf("old") >= 0) {
        msg += " 降一级在情形 2 的剂量选择上尤其差（低 δ̄、低 N_E/N_T）。";
      }
      if (shown.indexOf("look") >= 0) {
        msg += " 前瞻的 δ̄ 与 LO-EffTox 接近，但图上没有显示它拒绝的患者与试验时长——必须同时看 Figure 5.5。";
      }
      if (shown.indexOf("cc") >= 0) {
        msg += " 完整病例丢弃缺失患者，早期估计被事件比例偏置。";
      }
      out.innerHTML = msg +
        "<br><span class='muted'>坐标为按原书 Figure 5.4/5.6 目测的教学重画值，误差约 ±.01；不是原书数据表。</span>";
    }
    Object.keys(cbs).forEach(function (m) { cbs[m].addEventListener("change", draw); });
    var btns = host.parentNode.querySelectorAll("[data-case-05]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        curCase = +b.getAttribute("data-case-05"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读**：先只看情形 1，勾掉前瞻和完整病例，比较 LO-EffTox 与降一级：后者在情景 2、3 明显偏左下。再把前瞻勾回来：它的点确实接近 LO-EffTox，但别忘看下面的工期条——它付出了拒绝患者和更长试验的代价。切到情形 2，降一级在情景 2 落到 $(\bar\delta\approx.02,N_E/N_T\approx.32)$，几乎是“既没选对、也没让患者获益”。

### 交互演示：图 5.5　LO-EffTox 与“前瞻”的试验工期

```html
<div class="viz" data-viz id="viz-05-duration">
  <div class="viz-head">
    <p class="viz-title">图 5.5（教程重画原书 Figure 5.5）　试验持续时间</p>
    <p class="viz-sub">柱高为四个情景下试验从首例入组到末例随访完成的大致周数；LO-EffTox 约 37 周，前瞻约 70–76 周。数值按原图目测，非精确表格数据。</p>
  </div>
  <div class="viz-body">
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-05-duration" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-05-duration"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>LO-EffTox</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>前瞻</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-05-duration");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-05-duration");
    var loe = [37, 37, 37, 38];
    var look = [70, 75, 71, 76];

    var chart = new Chart(host, {
      height: 320,
      xDomain: [0.4, 4.6], yDomain: [0, 85],
      xTicks: 4, yTicks: 5, xTickValues: [1, 2, 3, 4],
      xLabel: "模拟情景", yLabel: "试验工期（周）",
      xFormat: function (v) { return "情景 " + v.toFixed(0); },
      yFormat: function (v) { return v.toFixed(0); }
    }).setScales([0.4, 4.6], [0, 85]).axes();

    for (var i = 0; i < 4; i++) {
      var x0 = i + 1;
      chart.rect(x0 - 0.38, 0, 0.34, loe[i], { color: "var(--series-1)", opacity: 0.9 });
      chart.rect(x0 + 0.04, 0, 0.34, look[i], { color: "var(--series-3)", opacity: 0.85 });
      chart.text(chart.x(x0 - 0.21), chart.y(loe[i]) - 7, String(loe[i]),
                 { anchor: "middle", size: 10, weight: 600 });
      chart.text(chart.x(x0 + 0.21), chart.y(look[i]) - 7, String(look[i]),
                 { anchor: "middle", size: 10, weight: 600 });
    }
    out.innerHTML =
      "<strong>LO-EffTox 约 37–38 周；前瞻约 70–76 周，约为前者的两倍。</strong>" +
      "前瞻在每个情景中还拒绝了 50 位以上患者；它用“不治疗”换取了与 LO-EffTox 相近的选中比例。" +
      "评价一个设计不能只看 δ̄ 与 N_E/N_T，还要看试验时长与被拒患者数。";
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读**：柱高差不是“软件实现效率”的差别，而是方法本身：前瞻在无法确定唯一剂量时拒绝患者，试验自然拖长；LO-EffTox 用填补继续治疗，工期接近“48 人、1.5 人/周、加 6 周随访”的算术值 $48/1.5+6\approx38$ 周。**选中比例相近，不代表伦理与效率相同。**

---

## 案例：三位患者的部分随访如何填补

> 本案例为教学构造，不是原书受试者数据。模型与数值均为便于手算的简化。

设 $Q_E=Q_T=6$ 周，当前 $V=2$ 周。三位患者都已完成毒性随访的一部分，但疗效结局尚未判读：

| 患者 | 剂量 | $Y_T$ | $X_T$ | $Y_E$ | 说明 |
|---|---|---|---|---|---|
| 1 | $d_2$ | 1 | 1.0 周 | missing | 毒性已观测，疗效未判读 |
| 2 | $d_2$ | 0 | 已满 6 周 | missing | 无毒性，疗效未判读 |
| 3 | $d_3$ | missing | 随访 2 周 | missing | 两个结局都缺失 |

用 5.4 的玩具模型：$\pi_E=\pi_T=.40$，FGM $\psi=1$，分段指数 $\lambda=.20$/周，Clayton $\phi=1$。R 复算给出 $S_E(2)=S_T(2)=.6703$，$S_{11}=.5041$，四格 $\pi=(.1866,.2134,.2134,.3866)$。

**患者 1**（$Y_T=1$，$Y_E$ 缺失）：

$$
\Pr(Y_E=1\mid\mathcal D)
=\frac{\pi_{1,1}S_{10}}{\pi_{1,1}S_{10}+\pi_{0,1}}
=\frac{.1866\times.6703}{.1866\times.6703+.2134}
=.3696.
$$

**患者 2**（$Y_T=0$，$Y_E$ 缺失）：

$$
\Pr(Y_E=1\mid\mathcal D)
=\frac{\pi_{1,0}S_{10}}{\pi_{1,0}S_{10}+\pi_{0,0}}
=\frac{.2134\times.6703}{.2134\times.6703+.3866}
=.2701.
$$

**患者 3**（两个都缺失）：用联合条件后验，

$$
\Pr(Y_E=y,Y_T=z\mid\mathcal D)
=\frac{\pi_{y,z}S_{yz}}{\sum\pi_{a,b}S_{ab}},
$$

分母 $=.1866\times.5041+.2134\times.6703+.2134\times.6703+.3866\times1=.7667$，于是

$$
(1,1):.1227,\quad (1,0):.1865,\quad (0,1):.1865,\quad (0,0):.5043.
$$

**解释**：

- 患者 1 与患者 2 的 $Y_E$ 边际都是 .40，但已观测的 $Y_T$ 不同，填补概率变成 .37 与 .27。正相关（$\psi>0$）意味着“有毒性”提高“有疗效”的推断概率；若 $\psi=0$，两者会回到 .40。
- 患者 3 两个都缺失，只能联合抽样；最可能是 $(0,0)$（.50），其次是两个“只有一个事件”的组合。
- 把填补后的完整数据（例如患者 1 补 1、患者 2 补 0、患者 3 补 (0,0)）送进 EffTox 的门控与等值线排序，得到下一队列剂量。**填补不是“猜一个最可能值”就完事；数据增广是每次迭代抽一个值，把不确定性带进后验。**

---

## R 复算

脚本 `code/chapter-05.R`（base R，R 4.6.0）已实际运行，exit 0。以下为原样输出：

```text
============================================================
chapter-05.R  《Bayesian Designs for Phase I-II Clinical Trials》
R 4.6.0；base R；无第三方包
============================================================

== 1. 实施难度指数 zeta_k = Q_k * alpha ==
case1_text alpha=0.667/周  zeta_E=4.00 zeta_T=4.00 zeta=4.00
case1_sim  alpha=1.500/周  zeta_E=9.00 zeta_T=9.00 zeta=9.00
case2_text alpha=0.698/周  zeta_E=8.97 zeta_T=3.00 zeta=8.97
case2_sim  alpha=2.100/周  zeta_E=26.98 zeta_T=9.03 zeta=26.98
注意：正文案例的入组速率与 5.5 模拟取值不一致（互为倒数或相差 3 倍）。
本表同时列出两种口径；讲义以 5.5 的 alpha 复现 Figure 5.5 的约 37 周工期。

== 2. 式 (5.4) 的 lambda 先验均值 ==
Case 1 Q=6  : 0.182 0.222 0.286 0.400 0.667 2.000
Case 2 Q=4.3: 0.254 0.310 0.399 0.558 0.930 2.791
Case 2 Q=3  : 0.364 0.444 0.571 0.800 1.333 4.000
原书 Case 2 印 0.364 0.444 0.571 0.800 1.333 4.000，恰为 Q=3 周的结果；
正文却写 Q_T=30 天(4.3 周)。若按 4.3 周，应为 0.254 0.310 0.399 0.558 0.930 2.791。

== 3. 最小二乘拟合 Cauchy 位置超参数 ==
E: (mu, beta1, beta2) = (-1.2059, 0.9620, 0.3457)
T: (mu, beta1, beta2) = (-1.1525, 1.3922, 0.8320)
原书印 (-1.21, .96, .35) 与 (-1.16, 1.39, .85)，四舍五入一致。

== 4. 目标等值线 pi_T = a + b pi_E + c pi_E^2 ==
a=-0.0952 b=0.6239 c=0.0713（原书 -.0952, .6239, .0713）
三个目标点代回：
  pi_E=0.15: f(pi_E)=-0.0000，目标 pi_T=0.00
  pi_E=0.45: f(pi_E)=0.2000，目标 pi_T=0.20
  pi_E=1.00: f(pi_E)=0.6000，目标 pi_T=0.60

== 5. Table 5.2 的真值、delta 与可接受剂量 ==
S1: 可接受剂量 4,5；其中最大 delta=0.67；全部 delta 范围 0.52–0.67
    pi_T - f(pi_E): +0.094 +0.082 +0.038 +0.015 -0.032
S2: 可接受剂量 3,4；其中最大 delta=0.59；全部 delta 范围 0.32–0.59
    pi_T - f(pi_E): +0.183 +0.182 +0.034 +0.100 +0.365
S3: 可接受剂量 2,3,4,5；其中最大 delta=0.78；全部 delta 范围 0.44–0.78
    pi_T - f(pi_E): +0.181 +0.155 +0.010 -0.096 -0.112
S4: 可接受剂量 2,3；其中最大 delta=0.69；全部 delta 范围 0.38–0.69
    pi_T - f(pi_E): +0.068 -0.045 -0.019 +0.177 +0.263
delta 在表中不随 pi_T-f(pi_E) 单调（如 S4 第 2 剂），故原书的 delta 不能仅由
目标等值线的垂直距离复算；教程只使用表中报告值作定性比较。

== 6. 缺失机制：Pr(M=1|Y=0) > Pr(M=1|Y=1) ==
Q=6, V=2: Pr(M=1|Y=1)=0.667, Pr(M=1|Y=0)=1.000
先验 odds=0.667；Pr(Y=1|M=1)/Pr(Y=0|M=1)=0.444
已知缺失后事件 odds 下降，故缺失指示变量携带关于未来结局的信息。

== 7. 填补玩具例（教学构造，非原书数据） ==
FGM: P11=0.1866 P10=0.2134 P01=0.2134 P00=0.3866 kappa=0.4621
S_E(V)=0.6703 S_T(V)=0.6703 Clayton S_11=0.5041
Y_T=1 时 Pr(Y_E=1|D)=0.3696；Y_T=0 时 Pr(Y_E=1|D)=0.2701
同一缺失的 Y_E，因已观测的 Y_T 不同而得到不同的填补概率；
这正是“缺失机制不可忽略、必须联合建模”的直接后果。

== 8. Table 5.2 与 Figure 5.3 的一致性 ==
S1: Figure 5.3 标注与 Table 5.2 一致
S2: Figure 5.3 标注与 Table 5.2 一致
S3: Figure 5.3 标注与 Table 5.2 一致
S4: Figure 5.3 标注与 Table 5.2 一致
结论：六个图/表的数值转录一致；但 delta 的生成公式原书未给出。

完成：所有输出均由本次 Rscript 运行产生。
```

数值读法：

- **$\zeta$ 的两种口径**：正文案例 1 是 $\alpha=1/1.5=0.667$/周，不是 1.5；若按 1.5 位/周，$\zeta=9$，对应 5.5 的模拟。正文案例 2 是 3 位/月 $=0.698$/周，$\zeta=8.97$；5.5 的 2.1 位/周给出 26.98。两者都保留，但不要在同一个计算里混用。
- **(5.4) 的数值**：情形 1 与 $Q=6$ 完全吻合；情形 2 印值与 $Q=3$ 周吻合，与正文的 4.3 周不吻合。
- **最小二乘**：$(-1.2059,.9620,.3457)$ 与 $(-1.1525,1.3922,.8320)$ 四舍五入后正是原书值，说明二次型 + 最小二乘的校准逻辑可复现。
- **$\delta$ 不可复算**：Table 5.2 的 $\delta$ 不随“候选点到目标线的垂直距离”单调（S4 第 2 剂是反例），原书也没有给出 $\delta(\pi_E,\pi_T)$ 的公式。教程只使用其报告值与排序，不伪造公式。
- **缺失机制**：$V=2$ 时，无事件者的缺失概率是 1，有事件者是 .667；已知缺失后，事件 odds 从 .667 降到 .444，定理成立。
- **填补**：同一缺失的 $Y_E$，在 $Y_T=1$ 时填补 .3696，在 $Y_T=0$ 时填补 .2701；正相关使“有毒性”提高“有疗效”的推断概率。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 5.1　计算实施难度指数</div>
<p>某 Ⅰ–Ⅱ 期试验的毒性评价窗口为 4 周，疗效评价窗口为 8 周；入组速率为每 2 周 3 位患者。求 $\zeta_T,\zeta_E,\zeta$，并判断是否存在实施困难。</p>
<details><summary>展开答案</summary>
<div><p>入组速率 $\alpha=3/2=1.5$ 位/周。$\zeta_T=4\times1.5=6$，$\zeta_E=8\times1.5=12$，$\zeta=12$。远大于 1，存在明显实施困难：新患者到达时，平均有约 11 位患者的某个结局尚未判读。若把 $\alpha$ 误读成“每 2 周 3 位”里的 2，会得到 $\zeta=8$；单位与口径必须先统一。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.2　迟发性不是“评价很久”</div>
<p>判断下列说法：①“需要 6 个月才能判定的结局一定是迟发性结局”；②“只需 2 周就能判定的结局一定不是迟发性结局”。分别给出反例或条件。</p>
<details><summary>展开答案</summary>
<div><p>两句话都不对。迟发性取决于 $Q\alpha$。①若入组 1 位/6 个月，$Q=6$ 个月时 $\zeta=1$，不构成迟发性。②若入组 10 位/周，$Q=2$ 周时 $\zeta=20$，构成迟发性。正确的表述是：**在给定入组速率下，结局判读时间相对于到达间隔是否过长。**</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.3　写出缺失机制 (5.1) 的三种情形</div>
<p>设 $Q_k=6$，$V=2$，事件时间 $X_k=1$、$X_k=3$、$X_k=7$。分别写出 $Y_k$ 与 $X_k^o$，并说明是否缺失。</p>
<details><summary>展开答案</summary>
<div><p>$X=1\le V$：$Y_k=1$，$X_k^o=1$，已观测。$X=3>V$ 且 $V<Q$：$Y_k=$ missing，$X_k^o=2$。$X=7>V=Q$：$Y_k=0$，$X_k^o=6$，已观测。注意第三种是“随访满 6 周仍无事件”，不是缺失；第二种才是缺失。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.4　验证定理的不等式</div>
<p>在练习 5.3 的设定下，设 $X_k\sim\mathrm{Exp}(\lambda)$，$\lambda=.2$，且 $Y_k=I(X_k\le6)$。计算 $\Pr(M_k=1\mid Y_k=0)$ 与 $\Pr(M_k=1\mid Y_k=1)$，并验证定理。</p>
<details><summary>展开答案</summary>
<div><p>$Y_k=0$ 等价于 $X_k>6$；由于 $V=2<6$，必然缺失，故 $\Pr(M=1\mid Y=0)=1$。$Y_k=1$ 时 $X_k\le6$；缺失要求 $X_k>2$，故条件概率 $=\Pr(2<X\le6)/\Pr(X\le6)=(e^{-.4}-e^{-1.2})/(1-e^{-1.2})=(0.6703-0.3012)/0.6988=0.528$。$1>0.528$，定理成立。用 Bayes 法则还可算已知缺失后的 odds 下降。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.5　为什么“完整病例”有偏</div>
<p>用一句话解释：如果只保留 $Y_E,Y_T$ 都观测到的患者，事件比例会向哪个方向偏？为什么？</p>
<details><summary>展开答案</summary>
<div><p>会向“事件更多”的方向偏。无事件患者在 V 之前一定缺失，事件患者只要事件发生在 V 之前就可观测；完整病例里事件者的比例被抬高。用完整病例估 $\pi_E,\pi_T$ 会高估事件概率，进而高估毒性/疗效。方向由 $\Pr(M=1\mid Y=0)>\Pr(M=1\mid Y=1)$ 决定。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.6　写出 Table 5.1 的 $(0,0)$ 与 $(1,1)$ 似然</div>
<p>设 $(Y_E,Y_T)=(1,1)$，$(\epsilon_E,\epsilon_T)=(0,0)$ 与 $(1,1)$。写出两种似然，并说明 $W$ 与 $\xi$ 的作用。</p>
<details><summary>展开答案</summary>
<div><p>$(0,0)$：两个事件都删失在 V，似然只含联合生存 $W^{-\phi}$。$(1,1)$：两个事件都观测到，似然含两个密度 $f_Ef_T$、联合项 $W^{-\phi-2}$ 与 $\{S_ES_T\}^{\xi}$；$\xi=(\phi+1)/\phi$ 来自 Clayton copula 的导数，$W$ 是 copula 的“距离项”。若 $\phi\to0$（接近独立），$\xi\to\infty$，表达式退化需另作极限处理；实际先验 $\phi\sim\mathrm{Gam}(.2,.2)$ 避免恰为 0。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.7　分段指数生存</div>
<p>情形 1 的 $\widetilde\lambda=(0.182,0.222,0.286,0.400,0.667,2.000)$，$Q=6$，区间等长。计算 $S(1)$、$S(3)$、$S(6)$（按分段累加）。</p>
<details><summary>展开答案</summary>
<div><p>每段长 1 周。$S(1)=e^{-.182}=.834$；$S(3)=e^{-(.182+.222+.286)}=e^{-.690}=.502$；$S(6)=e^{-(0.182+0.222+0.286+0.400+0.667+2.000)}=e^{-3.757}=.0234$。注意最后一段风险 2.0 很大，使 6 周内几乎必然发生事件；这是“无事件均匀分布在 0–Q”对应的先验，不是实际生存曲线。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.8　填补概率的方向</div>
<p>案例中患者 1（$Y_T=1$）的 $Y_E$ 填补概率为 .3696，患者 2（$Y_T=0$）为 .2701。若把 FGM 的 $\psi$ 从 1 改成 $-1$，方向会怎样？为什么？</p>
<details><summary>展开答案</summary>
<div><p>$\psi<0$ 使 $\kappa<0$，疗效与毒性负相关。此时“有毒性”会降低“有疗效”的推断概率，$Y_T=1$ 的填补概率应低于 $Y_T=0$。数值上可重算：$\kappa=(e^{-1}-1)/(e^{-1}+1)=-.462$，四格改变，分子分母随之改变。关键：填补概率不仅取决于边际 $\pi_E$，还取决于已观测的另一个结局与相关方向。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.9　先验超参数的校准</div>
<p>用五个剂量 $d=(-.75,-.21,.11,.34,.51)$ 与专家均值 $\pi_T=(.15,.20,.27,.35,.45)$，手算或写 R 拟合 $\operatorname{logit}$ 对 $d,d^2$ 的最小二乘，验证 $(-1.16,1.39,.85)$。</p>
<details><summary>展开答案</summary>
<div><p>令 $y=\operatorname{logit}(\pi_T)$，设计矩阵 $X=[1,d,d^2]$，解 $X^\top X\beta=X^\top y$。R 的 <code>qr.solve</code> 给出 $(-1.1525,1.3922,.8320)$，四舍五入即 $(-1.16,1.39,.83)$；原书印 .85，最后一位差 .02，属于四舍五入/取数差异。校准的是**位置参数**，不是尺度；尺度 2.5 是另一个主观选择。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.10　三种方法的取舍</div>
<p>为什么“前瞻”法在 $\bar\delta$ 与 $N_E/N_T$ 上接近 LO-EffTox，却仍不被推荐？用 Figure 5.5 的数字说明。</p>
<details><summary>展开答案</summary>
<div><p>前瞻只在“所有可能补全都给出同一剂量”时治疗下一位，否则让患者等待或拒收。它因此拒绝了每个情景 50 位以上患者，试验工期约 70–76 周，而 LO-EffTox 约 37–38 周。图上两个指标相近，是因为被拒患者没有进入 $N_E/N_T$ 与选中比例的分母；**把拒绝患者和试验时长放回评价，前瞻的代价就显现了。** 这也是“运行特性必须多指标报告”的典型例子。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 迟发性结局 | late-onset outcome | 相对入组速率而言，结局不能在决策前及时判读 |
| 延迟结局 | delayed outcome | 同义，本章交替使用 |
| 实施难度指数 | logistical difficulty index | $\zeta_k=Q_k\alpha$ |
| 评价窗口 | evaluation window | $[0,Q_k]$，结局判读的最长时间 |
| 入组速率 | accrual rate | $\alpha$，单位时间入组人数 |
| 缺失数据 | missing data | 本讲指尚未观测的 $Y_k$ |
| 完全随机缺失 | missing completely at random (MCAR) | 缺失与 $Y$ 无关 |
| 随机缺失 | missing at random (MAR) | 缺失只依赖已观测部分 |
| 不可忽略缺失 | nonignorable missingness | 缺失依赖未观测值；也称 MNAR |
| 缺失指示变量 | missingship indicator | $M_k=I(Y_k\text{ missing})$ |
| 扩展期中数据 | extended interim data | 含 $X_k^o$ 的 $\mathcal D_n$ |
| 可识别性 | identifiability | 参数能否由观测数据唯一确定 |
| 分段指数模型 | piecewise exponential model | 每段风险常数 |
| 风险 | hazard | $\lambda_{k,l}$ |
| 边际生存函数 | marginal survival function | $S_k(t\mid Y_k=1)$ |
| 联合条件生存概率 | joint conditional survival probability | $S_{ab}$ |
| Clayton copula | Clayton copula | 用 $\phi$ 刻画下尾相关 |
| 删失示性变量 | censoring indicator | $\epsilon_k=I(X_k^o=X_k)$ |
| 似然 | likelihood | 本章按删失模式分四类 |
| 贝叶斯数据增广 | Bayesian data augmentation | 填补步 + 后验步迭代 |
| 全条件分布 | full conditional distribution | 给定其余一切时的条件分布 |
| 预测概率 | predictive probability | $\Pr(\text{未来事件}\mid\text{已观测数据})$ |
| 自适应拒绝 Metropolis 抽样 | adaptive rejection Metropolis sampling (ARMS) | 原书使用的 MCMC 采样器 |
| 完整病例分析 | complete-case analysis | 只用无缺失患者 |
| 降一级规则 | One Level Down rule | 有缺失就退回下一级剂量 |
| 前瞻规则 | Look Ahead rule | 枚举所有可能补全，只有唯一剂量才治疗 |
| 目标等值线 | target contour | $\pi_T=f(\pi_E)$ |
| 可接受性界限 | acceptability limits | $\underline\pi_E$、$\overline\pi_T$ |
| 可取性 | desirability | $\delta(\pi_E,\pi_T)$；本章未给公式 |
| 可取性加权选中比例 | desirability-weighted selection percentage | $\bar\delta$ |
| 疗效/毒性暴露比 | efficacy-toxicity exposure ratio | $N_E/N_T$ |
| 情景 | scenario | 一组真实剂量–结局概率 |
| 平移 Cauchy 先验 | shifted Cauchy prior | 位置平移、尺度 2.5 |
| 模糊先验 | vague prior | 方差大、信息弱 |
| 调节参数 | tuning parameter | $C$，控制 $\lambda$ 先验方差 |

---

## 易错点

1. **把迟发性当成“评价时间长”。** 错在忽略 $\alpha$。正确：看 $\zeta=Q\alpha$ 是否大于 1。
2. **单位混用。** $Q$ 用月、$\alpha$ 用周，$\zeta$ 会差 4 倍。正确：先把 $Q$ 与 $\alpha$ 统一到同一时间单位。
3. **把“未观测”当成 $Y=0$。** 这会把缺失当“无事件”，系统性低估毒性/疗效。正确：按 (5.1) 填 missing，再做填补。
4. **只用完整病例。** 完整病例的事件比例被抬高，早期剂量决策偏保守或偏激进，取决于偏倚方向。正确：用全部已观测 + 部分随访。
5. **认为 NI 缺失一定不可识别。** 本章的缺失机制由设计已知，因此可识别；不要把一般 NI 的困难直接套过来。
6. **把 $S_{00}$ 也当成需要 copula。** $Y_k=0$ 意味着 $X_k>Q_k\ge V$，所以 $S_{00}=1$；只有 $S_{11}$ 需要联合分布。
7. **把 $\phi$ 与第 4 章的 $\psi$ 混为一谈。** 本章的 $\phi$ 是 Clayton copula 参数（$\phi\ge0$），$\psi$ 是 FGM 参数；两者不是同一个相关尺度。
8. **以为“包含原设计为特例”意味着“实现简单”。** 无缺失时确实退回原设计，但有缺失时要实现数据增广、ARMS、分段指数与 copula，工程量远大于原设计。
9. **把 LO-EffTox 的 $\alpha=1.5$ 与正文案例的“1 位/1.5 周”混用。** 前者是 1.5 位/周，后者是 0.667 位/周；$\zeta$ 相差 2.25 倍。
10. **用 Table 5.2 的 $\delta$ 反推公式。** 原书没给 $\delta(\pi_E,\pi_T)$ 的公式；垂直距离与 $\delta$ 不单调，不要自创一个“看起来像”的公式。
11. **把 Figure 5.4/5.6 的散点当成精确数据表。** 原书只给图，没有对应数值表；本讲的重画坐标是目测近似，已明确标注。
12. **忽略 Look Ahead 的拒收患者。** 只看 $\bar\delta$ 与 $N_E/N_T$ 会得出“前瞻与 LO-EffTox 相当”的错误结论；必须同时看工期与被拒人数。

---

## 原书问题记录

1. **§5.5 的入组速率与 §5.1 案例互相矛盾（印刷 p.89–91 对 p.99–100；PDF 104–106 对 114–115）。** §5.1 情形 1 写“1 位/1.5 周”（$\alpha=0.667$/周），§5.5 写“$\alpha=1.5$ 位/周”并算 $\zeta=9$；§5.1 情形 2 写“3 位/月”（$\alpha=0.698$/周），§5.5 写“$\alpha=2.1$ 位/周”并算 $\zeta=27$。两组数分别对应不同的 $\zeta$（4 对 9；8.97 对 26.98）。本讲两套口径都列出，并明确 Figure 5.5 的约 37 周对应 $\alpha=1.5$ 位/周的模拟，而不是 §5.1 的叙述。
2. **情形 2 的 $\widetilde\lambda$ 与 (5.4) 的 $Q_T$ 不一致（印刷 p.100；PDF 115）。** 正文写 $Q_T=30$ 天（4.3 周），但表中 $(0.364,0.444,0.571,0.800,1.333,4.000)$ 恰好是 $Q_T=3$ 周代入 (5.4) 的结果；按 4.3 周应为 $(0.254,0.310,0.399,0.558,0.930,2.791)$。本讲照录原表并给出复算版本，标注不可同时成立。
3. **$\delta(\pi_E,\pi_T)$ 没有定义（§5.5，印刷 p.100–102；PDF 115–117）。** 正文只说“所有 $(\pi_E,\pi_T)$ 具有相同可取性 $\delta$ 的等值线”，Table 5.2 直接给出 $\delta$ 值，但全书没有 $\delta$ 的函数形式。用目标等值线的垂直距离也无法复算（S4 第 2 剂是反例）。本讲只使用表中报告值与排序，不伪造公式。
4. **Figure 5.2 的虚线等可取线无法精确复现（印刷 p.100；PDF 115）。** 原图没有给出虚线的 $\delta$ 水平或生成规则；本讲按“目标线的垂直平移”画示意线，并在图注中说明不是精确复现。
5. **$\zeta_k=Q_k\alpha$ 在 §5.1 未编号（印刷 p.90；PDF 105）。** 本讲为引用方便记作 (5.0)；这不是原书编号，引用时需注明。
6. **情形 2 把 $Y_E$ 称为 MCAR（印刷 p.99；PDF 114）。** 严格说，$Y_E$ 在 $V<Q_E$ 时是“按设计必然缺失”，其缺失与 $Y_E$ 取值无关，所以用 MCAR 描述其“缺失不携带 $Y_E$ 信息”可以接受；但它不是通常随机抽样意义上的 MCAR。本讲保留原书说法并加此说明，避免与 (5.1) 的 NI 机制混淆。
7. **平移 Cauchy 的记号不完整（印刷 p.99；PDF 114）。** 原文“iid Cauchy(0,2.5)”后又说“把六个位置参数从 0 平移到 $\widetilde\mu$”；严格写法应是位置 $\widetilde\mu$、尺度 2.5。教程按“位置平移、尺度 2.5”讲解。
8. **Figure 5.4/5.6 只有图、没有数值表（印刷 p.103–104；PDF 118–119）。** 本讲重画的散点坐标是按原图目测的近似值，误差约 ±.01；不能当作原书数据表引用。
9. **Table 5.2 与 Figure 5.3 的 $\delta$ 标注一致，但 $\delta$ 与 $\pi_E,\pi_T$ 的关系仍不可复算（印刷 p.101–102；PDF 116–117）。** 本讲逐格核对 20 个 $\delta$ 值，确认图表转录一致；问题在定义缺失，不在转录。
10. **§5.5 的 LO-EffTox 没有给出先验 ESS 或校准细节（印刷 p.99–100；PDF 114–115）。** 第 4 章用 ESS 校准 $\widetilde\sigma$，本章改用 Cauchy 尺度 2.5 与 $C=2$；两者如何对应并未说明。本讲按原书设定讲，不把第 4 章的 ESS 结论直接搬过来。

---

## 复习清单

- [ ] 我能用自己的话说明迟发性结局问题，并举出两个临床例子。
- [ ] 我能写出 $\zeta_k=Q_k\alpha$，并解释为什么 $\zeta\le1$ 时没有实施困难。
- [ ] 我能给出“评价时间长但不是迟发性”与“评价时间短但仍是迟发性”各一个例子。
- [ ] 我能区分情形 1 与情形 2，并说明哪个分析更复杂、哪个执行更难。
- [ ] 我能写出 (5.1) 的三种分支，并解释每种分支对应的 $Y_k$ 与 $X_k^o$。
- [ ] 我能说明为什么由迟发性结局诱导的缺失是 NI，并写出定理的不等式。
- [ ] 我能用 Bayes 法则解释“已知缺失后事件 odds 下降”。
- [ ] 我能写出扩展数据 $\mathcal D_n$，并说明为什么它消除了不可识别性。
- [ ] 我能复述通用三步：写成缺失数据 → 填补 → 套用原设计。
- [ ] 我能写出分段指数生存函数与权重 $w_{k,l}(t)$。
- [ ] 我能说明 $S_{00}=1$、$S_{10}$、$S_{01}$ 的含义，以及为什么只有 $S_{11}$ 需要 copula。
- [ ] 我能写出 Clayton copula 的联合生存形式与 $\xi=(\phi+1)/\phi$。
- [ ] 我能对 Table 5.1 的四种删失模式各写一个似然。
- [ ] 我能写出完整数据似然 (5.2) 与三种缺失模式。
- [ ] 我能写出 $Y_E$ 缺失、$Y_T$ 已观测的全条件预测概率，并解释分母为什么没有 $S_{0b}$。
- [ ] 我能说明数据增广的填补步与后验步分别做什么。
- [ ] 我能复算 (5.4) 的 $\widetilde\lambda$，并指出情形 2 的数值与 $Q_T=4.3$ 周不符。
- [ ] 我能用最小二乘从专家均值反解 Cauchy 位置超参数。
- [ ] 我能写出 LO-EffTox 的目标等值线与可接受性界限。
- [ ] 我能解释 $\bar\delta$ 与 $N_E/N_T$ 各衡量什么。
- [ ] 我能说明降一级、前瞻、完整病例各自失败在哪里。
- [ ] 我能解释为什么“前瞻”在图上接近 LO-EffTox，却以拒收患者和长试验为代价。
- [ ] 我能说明填补模型误设为什么只影响缺失部分，且影响会随随访完成而衰减。
- [ ] 我能指出本章至少三处内部不一致，并说明教程如何标注。

> **下一讲**：[第 6 章　基于效用的设计](06-utility-based-designs.html) —— 当疗效与毒性不能简单地用一条等值线交换时，如何把临床偏好写成效用函数，并在序贯决策中最大化它。
