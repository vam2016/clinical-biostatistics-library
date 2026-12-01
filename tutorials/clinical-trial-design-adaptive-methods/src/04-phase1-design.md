# 第 4 章　Ⅰ 期试验设计

> Ⅰ 期试验是全书的第一个“自适应”主战场：样本只有 20–50 人，终点是毒性，决策是“下一个队列去哪个剂量”。这一讲从 MTD/DLT 的定义开始，依次讲 3+3、A+B、加速滴定、有偏硬币、CRM、BMA-CRM、EWOC 与贝叶斯混合设计。重点不是背算法，而是理解每个设计**借不借其他剂量的信息、控制什么风险、在什么假设下会失灵**。

## 学习目标

读完这一讲，你应该能够：

1. 定义 MTD、DLT、目标毒性概率，并说明 MTD 与 RP2D 的区别；
2. 解释起始剂量、剂量间隔与剂量范围对安全性和效率的影响；
3. 复述标准 3+3 的规则，画出决策流程，说明其“无记忆”“无目标”“保守”三个局限；
4. 把 3+3 写成 A+B 设计的特例，并说明 A+B 的参数含义；
5. 说明加速滴定设计（ATD）的两阶段结构、适用场景与风险；
6. 写出有偏硬币剂量探索的转移概率，并解释为什么肿瘤学中目标毒性常小于 0.5；
7. 写出 CRM 的幂模型、似然、后验均值与剂量探索算法；
8. 解释骨架（skeleton）的作用、CRM 的相合性与小样本局限；
9. 写出 BMA-CRM 的模型平均公式，说明它如何增强稳健性；
10. 写出 EWOC 的剂量-毒性模型、过量控制原则与损失函数；
11. 说出贝叶斯混合设计的三个假设、Bayes 因子决策规则与切换逻辑；
12. 比较 3+3、CRM、BMA-CRM、EWOC、混合设计的样本量、风险与适用阶段。

## 先修检查

| 先修 | 在哪补 | 最小要求 |
|---|---|---|
| 二项分布 | 3.1.1 | $y\sim Bin(n,p)$，似然与后验 |
| Beta 后验 | 3.4.4 | Beta-二项共轭 |
| Bayes 因子 | 3.4.7 | 边际似然与后验模型概率 |
| 数值积分/MCMC | 3.5 | 一维后验积分、网格近似 |
| 生存/毒性终点 | 第 2 章 | DLT 是二分类终点 |

如果贝叶斯后验不熟，先回看 3.4.4 的 Beta-二项更新；本章的 CRM 只是把“Beta 先验 + 二项似然”换成了“单参数幂模型 + 数值积分”。

---

## 4.1 最大耐受剂量

### 4.1.1 MTD 与 DLT

Ⅰ 期试验是新药首次进入人体，首要目标是确定后续 Ⅱ 期使用的**推荐剂量**。在肿瘤学中，这个剂量通常是**最大耐受剂量**（maximum tolerated dose, MTD）：

> MTD 是毒性概率最接近研究者预先指定的**目标毒性概率** $\phi_T$ 的剂量。

DLT（dose-limiting toxicity）是药物诱导的、达到某一严重程度以致不能再继续给药的毒性。对细胞毒性抗癌药，常见定义是药物相关的、通常可恢复的 3 级非血液学毒性或 4 级血液学毒性；具体阈值要在方案中写清楚。

**例 4.1**（R7112 白血病试验）：DLT 包括 CTCAE 3.0 的任何药物相关 3 级非血液学毒性，但乏力、食欲减退、脱发除外；恶心、呕吐、腹泻只有在充分支持治疗后仍达 3 级才算；持续不足 6 周的 3–4 级骨髓抑制、白血病持续存在时的 3–4 级骨髓抑制、不伴感染的 3 级中性粒细胞减少性发热等不计为 DLT。这个例子说明：**DLT 不是“所有毒性”，而是一个预先定义的、与剂量决策相关的复合终点**。

**例 4.2**（INNO-406）：目标毒性概率 33%，即在 MTD 治疗的患者中预期至多 1/3 出现 DLT。

### 4.1.2 MTD 定错的两个方向

- **定得过高**：后续试验大量患者暴露于过毒剂量，可能让一个有效药因毒性而终止；
- **定得过低**：可能埋没有效药，因为 Ⅱ 期在亚治疗剂量下看不到疗效。

所以 Ⅰ 期不是“随便找最大剂量”，而是在**疗效随剂量增加**的假设下，找一个获益-风险平衡点。这个假设本身需要证据：如果药物在低剂量就达到平台，MTD 未必是 RP2D。

> **教学补充**：现代肿瘤学越来越区分 MTD 与 **RP2D**（recommended phase II dose）。RP2D 可以低于 MTD，综合疗效、PK/PD、给药便利性与长期毒性；分子靶向药、免疫治疗尤其如此。本书以 MTD 为主线，读者不要把 MTD 自动等同于 RP2D。

## 4.2 起始剂量与剂量间隔

### 4.2.1 起始剂量

Ⅰ 期样本通常 20–50 人，剂量探索本质上是自适应的：患者按顺序入组，常以队列为单位；从最低剂量或医师指定剂量开始；若某剂量 DLT 过多则下降，耐受良好则上升。

起始剂量通常来自临床前毒理：例如啮齿类动物的 $LD_{10}$（10% 动物死亡的剂量）的 1/10，并按体表面积调整。目的是让首个剂量足够低，使 MTD 很可能落在预设剂量范围内。

> **教学补充**：实际起始剂量还取决于物种选择、最敏感物种、毒理终点（死亡 vs 严重毒性）、受体占用/药效学模型。常用规则包括 1/10 的 $LD_{10}$、1/6 的犬类最高非严重毒性剂量（HNSTD），或基于 MABEL（最小预期生物效应水平）的剂量。本书给的是原则，不是唯一公式。

### 4.2.2 剂量间隔

剂量是离散的，MTD 未必恰好等于目标毒性概率。剂量可按修正 Fibonacci 数列设置：相邻剂量递增百分比为 100%、65%、52%、40%、29%、33%、33%……，其后按 33% 递增；也可以固定 33% 递增，或固定增量（如 10 mg）。

图 4.2（原书）给出一条单调剂量-毒性曲线，目标 40%，剂量 10–50 mg、步长 10 mg，20 mg 预期为 MTD。现实中曲线未知，所以需要统计方法。

**两类方法**：

- **基于算法**：3+3、A+B、加速滴定、有偏硬币、上下设计。不显式假定剂量-毒性曲线，只按规则行动。
- **基于模型**：CRM、BMA-CRM、EWOC、混合设计。假定参数模型，跨剂量借力。

图 4.3（原书）说明：即使目标毒性相同，不同真实曲线会给出不同 MTD；模型设错，MTD 就可能错。这是所有基于模型方法的核心风险。

## 4.3 3+3 设计

### 4.3.1 规则

3+3 是最常用的算法设计。患者每 3 人一个队列，当前剂量 $j$：

1. 治疗 3 人，评价 DLT；
2. 若 0/3 DLT，升至 $j+1$；
3. 若 1/3 DLT，在同一剂量再治 3 人：
   - 若 6 人中 0–1 人 DLT，升至 $j+1$；
   - 若 6 人中 2 人 DLT，停止，MTD 定为 $j-1$；
   - 若 6 人中 ≥3 人 DLT，降至 $j-1$（若 $j-1$ 已有 6 人，则 MTD 为 $j-1$）；
4. 若首 3 人中 2–3 人 DLT，降至 $j-1$；若已是最低剂量，试验提前停止，不选 MTD（不确定性试验）。

MTD 的常见定义：最高剂量，且在该剂量治疗 6 人时 DLT 为 0 或 1（<33%）；更激进的版本允许 2/6（=33%）。最大样本量 $J\times6$。

### 4.3.2 运行特性

原书表 4.1 用 5 个剂量、最大 30 人、10,000 次模拟比较四种情形。关键数字：

| 情形 | 真实毒性 | 3+3 选中比例最高的剂量 | 平均患者数 | 平均 DLT |
|---|---|---|---|---|
| 1 | .30 .40 .55 .60 .65 | 剂量 1（44.2%） | 7.9 | 2.8 |
| 2 | .10 .20 .30 .40 .50 | 剂量 2（33.8%） | 13.2 | 3.0 |
| 3 | .02 .06 .10 .20 .30 | 剂量 4（32.2%） | 17.3 | 2.2 |
| 4 | .20 .30 .60 .70 .75 | 剂量 2（42.0%） | 9.7 | 2.9 |

注意：3+3 没有明确的目标毒性概率；它通常把毒性 <33% 的剂量选为 MTD。情形 3 的真实 MTD 是剂量 5（0.30），但 3+3 只有 11.8% 选它，更多选剂量 4（0.20）——**保守**是它的特征，也是缺点。

### 4.3.3 局限

- **无记忆**：升/降只看当前剂量的数据，不借其他剂量；
- **无相合性**：没有目标毒性，样本量增大也不保证收敛到某个定义明确的 MTD；
- **保守**：目标毒性 >33% 时表现差；低剂量区间会浪费患者；
- **规则细节影响大**：6 人 2 个 DLT 时是选当前还是下一低剂量，不同实现结果不同。

### 4.3.4 交互演示：一次 3+3 试验

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.1　一次 3+3 试验的剂量路径（教学模拟）</p>
    <p class="viz-sub">选择真实毒性情形，拖动随机种子，观察剂量如何升降、何时停止、最终选哪个剂量。绿点为该队列无 DLT，红点为有 DLT。教学构造，不用于复现表 4.1 的具体百分比。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v41-sc">真实毒性情形</label>
        <select id="v41-sc">
          <option value="0">情形 1：.30 .40 .55 .60 .65</option>
          <option value="1" selected>情形 2：.10 .20 .30 .40 .50</option>
          <option value="2">情形 3：.02 .06 .10 .20 .30</option>
          <option value="3">情形 4：.20 .30 .60 .70 .75</option>
        </select></div>
      <div class="ctl"><label for="v41-seed">随机种子 <output id="v41-seed-out">3</output></label>
        <input type="range" id="v41-seed" min="1" max="60" step="1" value="3"></div>
    </div>
    <div id="fig41"></div>
    <div class="viz-readout" id="readout41"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig41");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var scenarios = [
      [0.30, 0.40, 0.55, 0.60, 0.65],
      [0.10, 0.20, 0.30, 0.40, 0.50],
      [0.02, 0.06, 0.10, 0.20, 0.30],
      [0.20, 0.30, 0.60, 0.70, 0.75]
    ];
    var scIn = document.getElementById("v41-sc"), seedIn = document.getElementById("v41-seed");
    var seedOut = document.getElementById("v41-seed-out"), out = document.getElementById("readout41");
    function run33(tox, seed) {
      var rng = C.mulberry32(seed * 7919 + 13), J = tox.length;
      var dose = 0, n = 0, dlt = 0, nJ = [], yJ = [], path = [], mtd = null, early = false;
      for (var j = 0; j < J; j++) { nJ.push(0); yJ.push(0); }
      function cohort(d) {
        var arr = [];
        for (var k = 0; k < 3 && n < 30; k++) {
          n++; nJ[d]++;
          var y = rng() < tox[d] ? 1 : 0;
          arr.push(y); if (y) { dlt++; yJ[d]++; }
        }
        path.push({ dose: d, dlt: arr.reduce(function (a, b) { return a + b; }, 0), n: arr.length });
        return arr.reduce(function (a, b) { return a + b; }, 0);
      }
      while (n < 30 && dose >= 0 && dose < J) {
        var c1 = cohort(dose);
        if (c1 === 0) {
          if (dose === J - 1) { mtd = J; break; }
          dose++; continue;
        }
        if (c1 === 1) {
          if (n >= 30) break;
          cohort(dose);
          var tot = yJ[dose];
          if (tot <= 1) {
            if (dose === J - 1) { mtd = J; break; }
            dose++; continue;
          }
          if (tot === 2) {
            if (dose === 0) { early = true; break; }
            mtd = dose; break;
          }
          if (dose === 0) { early = true; break; }
          dose--;
          if (nJ[dose] >= 6) { mtd = dose + 1; break; }
          continue;
        }
        if (dose === 0) { early = true; break; }
        dose--;
        if (nJ[dose] >= 6) { mtd = dose + 1; break; }
      }
      if (mtd === null && n >= 30) {
        for (var j = J - 1; j >= 0; j--) {
          if (nJ[j] >= 3 && yJ[j] / nJ[j] <= 1 / 3) { mtd = j + 1; break; }
        }
      }
      return { path: path, mtd: mtd, n: n, dlt: dlt, early: early, nJ: nJ, yJ: yJ };
    }
    function draw() {
      var tox = scenarios[+scIn.value], seed = +seedIn.value;
      seedOut.textContent = seed;
      var res = run33(tox, seed);
      var chart = new C.Chart(host, {
        height: 300, xLabel: "队列序号", yLabel: "剂量水平",
        xDomain: [0, Math.max(10, res.path.length + 1)], yDomain: [0.5, 5.5],
        yTickValues: [1, 2, 3, 4, 5], yTicks: 5,
        yFormat: function (v) { return "D" + v; }
      });
      chart.setScales([0, Math.max(10, res.path.length + 1)], [0.5, 5.5]).axes();
      var pts = res.path.map(function (p, i) { return [i + 1, p.dose + 1]; });
      chart.line(pts, { color: "var(--ink-3)", width: 1.6, dash: "3 3" });
      res.path.forEach(function (p, i) {
        chart.dots([[i + 1, p.dose + 1]], { color: p.dlt > 0 ? "var(--series-5)" : "var(--series-1)", r: 5 });
      });
      var msg = res.early ? "试验在最低剂量提前停止，未选 MTD。" :
        (res.mtd === null ? "未选出 MTD。" : "选定剂量 " + res.mtd + " 为 MTD。");
      out.innerHTML = msg + " 共 " + res.n + " 例，DLT " + res.dlt + " 例；各剂量入组 " +
        res.nJ.map(function (x, j) { return "D" + (j + 1) + ":" + x; }).join("、") + "。";
    }
    scIn.onchange = seedIn.oninput = draw; draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读**：换情形 1 与情形 3，观察“真实 MTD 在剂量 1”与“真实 MTD 在剂量 5”时路径的差别；再拖动种子，看同一情形下不同试验的路径可以差很多。3+3 的结论高度依赖随机路径，这正是它“无目标、无相合性”的直观表现。

## 4.4 A+B 设计

A+B 设计把 3+3 一般化（Lin and Shih, 2001）：队列大小为 A，必要时再加 B；C、D、E 是决策截点。

1. 当前剂量 $j$，治疗 A 人；
2. 若 DLT < C，升至 $j+1$；
3. 若 DLT 在 C 与 D 之间，同剂量再治 B 人；累计 A+B 人后：
   - 若 DLT > E 且该剂量只治过 A 人，降至 $j-1$；若 $j-1$ 已治过 A+B 人，则 MTD 为 $j-1$；
   - 否则升至 $j+1$；
4. 若 DLT > D（$D\ge C$），降至 $j-1$；若 $j-1$ 已治过 A+B 人，则 MTD 为 $j-1$。

标准 3+3 是 $A=B=3$、$C=D=E=1$ 的特例。实际可改：起始剂量不必最低；步骤（3）（4）可把当前剂量而非 $j-1$ 判为 MTD；可分两阶段，第一阶段每剂量 1–2 人直到轻毒性/DLT。

## 4.5 加速剂量滴定设计

### 4.5.1 两阶段

若起始剂量很低、剂量间隔保守，3+3 要很多患者才能到达 MTD 区域，早期患者可能在亚治疗剂量。加速滴定设计（ATD，Simon et al., 1997）用两阶段解决：

- **加速阶段**：每个剂量 1 人，快速上升，直到首例 DLT（或两名患者出现中度毒性）；
- **递增阶段**：切换到标准 3+3，在触发剂量再治 2 人，此后每剂量 3 人。

ATD 减少低剂量暴露、缩短试验、获得更多患者间变异与累积毒性信息；代价是加速阶段可能让相对更多患者出现 3–4 级毒性。

同一患者可有**个体内剂量递增**：若前一疗程 0–1 级毒性，可升剂量；若 3 级以上，则降剂量。加速阶段在首例 DLT 或两名中度毒性时结束。

### 4.5.2 随机效应毒性模型

ATD 不对单个 MTD 做简单选择，而是对全部毒性数据（含后续疗程）拟合随机效应模型：

$$y_{ik}=\log(d_{ik}+\alpha D_{ik})+\beta_i+\epsilon_{ik},$$

其中 $y_{ik}$ 是未观测的连续毒性潜变量，$d_{ik}$ 是患者 $i$ 第 $k$ 疗程剂量，$D_{ik}$ 是此前累积剂量，$\alpha$ 是累积剂量效应，$\beta_i\sim N(0,\sigma_\beta^2)$ 是患者间随机效应，$\epsilon_{ik}\sim N(0,\sigma_\epsilon^2)$ 是患者内误差。用截点 $c_1<c_2<c_3$ 把 $y_{ik}$ 分成轻微、中度、DLT、不可接受四个等级；用极大似然估计参数，再估计各剂量的中度毒性与 DLT 概率，作为 RP2D 依据。

**例 4.3**（BBR3464）：起始 0.03 mg/m²/天（小鼠等效 MTD 的 1/10），DLT 为短暂中性粒细胞减少与迟发性腹泻；14 例中 5 例在加速阶段、9 例在标准阶段；剂量 0.03、0.06、0.12、0.14、0.17，最终 MTD 0.12 mg/m²/天。

## 4.6 有偏硬币剂量探索

有偏硬币设计（BCD）原本用于两臂试验的均衡分配（第 7 章）；Durham、Flournoy 与 Rosenberger（1997）把它推广到剂量探索。设目标毒性 $\phi_T$：

**当 $\phi_T\le0.5$**：

- 前一名患者出现 DLT → 降一个剂量；
- 无 DLT → 以概率 $\phi_T/(1-\phi_T)$ 升一个剂量，以概率 $(1-2\phi_T)/(1-\phi_T)$ 留在当前剂量。

**当 $\phi_T>0.5$**：

- 有 DLT → 以概率 $(1-\phi_T)/\phi_T$ 降，以概率 $(2\phi_T-1)/\phi_T$ 留；
- 无 DLT → 升一个剂量。

边界处（最低剂量要降、最高剂量要升）留在当前剂量。

肿瘤学目标毒性通常 <0.5。例如 $\phi_T=0.30$：无 DLT 时升剂量概率 0.43、留 0.57；$\phi_T=0.33$：0.50/0.50；$\phi_T=0.20$：0.25/0.75。这个设计是随机游走，长期分配会集中在目标毒性附近，但样本小、方差大，且随机分配在单纯毒性终点中不受欢迎。

**上下设计**：队列大小 $s$，截点 $0\le c_L\le c_U\le s$；若当前剂量 DLT 数 $\ge c_U$ 降，$\le c_L$ 升，否则留。3+3 是 $s=3,c_L=0,c_U=2$ 的特例（但 3+3 还多一个“1/3 时加 3 人”的规则）。

## 4.7 持续重评估法（CRM）

### 4.7.1 模型

CRM 假定毒性随剂量单调，预先给 $J$ 个剂量一个**骨架** $0<p_1<\cdots<p_J<1$，并用单参数幂模型

$$\pi_j(\alpha)=p_j^{\exp(\alpha)},\tag{4.1}$$

其中 $\alpha$ 未知。$\alpha=0$ 时 $\pi_j=p_j$；$\alpha>0$ 时曲线整体上移，$\alpha<0$ 下移。骨架不是先验分布，而是工作模型的一部分；先验放在 $\alpha$ 上，例如 $\alpha\sim N(0,\sigma^2)$。

其他模型：固定截距 logistic

$$\pi_j(\alpha)=\frac{e^{-3+\alpha d_j}}{1+e^{-3+\alpha d_j}},$$

或双曲正切

$$\pi_j(\alpha)=\left\{\frac{\tanh(d_j)+1}{2}\right\}^{\alpha}.$$

### 4.7.2 似然与后验

在剂量 $j$ 治疗 $n_j$ 人、$y_j$ 人 DLT，数据 $D$，似然

$$L(D\mid\alpha)\propto\prod_{j=1}^J\{p_j^{e^\alpha}\}^{y_j}\{1-p_j^{e^\alpha}\}^{n_j-y_j}.$$

后验均值

$$\hat\pi_j=\int p_j^{e^\alpha}\frac{L(D\mid\alpha)f(\alpha)}{\int L(D\mid\alpha)f(\alpha)\,\mathrm{d}\alpha}\,\mathrm{d}\alpha.$$

每个队列后重算所有剂量的 $\hat\pi_j$，选最接近 $\phi_T$ 的 $j^*$；为安全，升降每次只动一个剂量：

$$j^*=\arg\min_j|\hat\pi_j-\phi_T|,$$

若 $j^{\mathrm{curr}}>j^*$ 降一，若 $<j^*$ 升一，否则留。

安全停止：若最低剂量仍过毒，

$$P(\pi_1>\phi_T\mid D)=\int_{-\infty}^{\log\{\log\phi_T/\log p_1\}}f(\alpha\mid D)\,\mathrm{d}\alpha>0.9,\tag{4.3}$$

则终止。阈值 0.9 可按运行特性调整。

若给定的是先验平均毒性 $(\tilde p_1,\ldots,\tilde p_J)$，骨架可由

$$\tilde p_j=E\{p_j^{e^\alpha}\}=\int p_j^{e^\alpha}f(\alpha)\,\mathrm{d}\alpha\tag{4.2}$$

反推；$p_j$ 与 $\tilde p_j$ 一一对应，指定哪个对试验表现影响不大。

### 4.7.3 运行特性与相合性

原书表 4.2 用 5 剂量、目标 30%、骨架 (.1,.2,.3,.4,.5)、$\alpha\sim N(0,1.34^2)$、最大 30 人、10,000 次模拟。关键数字：

| 情形 | 真实毒性 | CRM 选中真实 MTD 的比例 | 3+3 的比例 |
|---|---|---|---|
| 1 | .30 .40 .55 .60 .65 | 70.6%（剂量 1） | 44.2% |
| 2 | .10 .20 .30 .40 .50 | 44.3%（剂量 3） | 28.5%（剂量 3） |
| 3 | .02 .06 .10 .20 .30 | 50.9%（剂量 5） | 11.8%（剂量 5） |
| 4 | .20 .30 .60 .70 .75 | 66.3%（剂量 2） | 42.0%（剂量 2） |

CRM 在四种情形下都优于 3+3，尤其情形 3。但 CRM 对骨架敏感：骨架错，估计会偏，可能选错 MTD。样本量大时 CRM 有相合性（Shen and O'Quigley, 1996），推荐剂量收敛到真实 MTD；典型 Ⅰ 期样本只有 20–50 人，渐近性质的相关性有限。

### 4.7.4 交互演示：一次 CRM 试验

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.2　一次 CRM 试验：骨架、真实曲线与后验均值（教学模拟）</p>
    <p class="viz-sub">选择真实毒性情形与骨架，拖动随机种子。虚线为骨架，灰点为真实毒性，实线为试验结束时的后验均值；横线为目标 30%。教学构造，数值不用于复现表 4.2。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v42-sc">真实毒性情形</label>
        <select id="v42-sc">
          <option value="0">情形 1：.30 .40 .55 .60 .65</option>
          <option value="1" selected>情形 2：.10 .20 .30 .40 .50</option>
          <option value="2">情形 3：.02 .06 .10 .20 .30</option>
          <option value="3">情形 4：.20 .30 .60 .70 .75</option>
        </select></div>
      <div class="ctl"><label for="v42-sk">骨架</label>
        <select id="v42-sk">
          <option value="0">(.10 .20 .30 .40 .50)</option>
          <option value="1">(.05 .10 .20 .35 .50)</option>
          <option value="2">(.20 .30 .40 .50 .60)</option>
        </select></div>
      <div class="ctl"><label for="v42-seed">随机种子 <output id="v42-seed-out">3</output></label>
        <input type="range" id="v42-seed" min="1" max="40" step="1" value="3"></div>
    </div>
    <div id="fig42"></div>
    <div class="viz-readout" id="readout42"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig42");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var scenarios = [
      [0.30, 0.40, 0.55, 0.60, 0.65],
      [0.10, 0.20, 0.30, 0.40, 0.50],
      [0.02, 0.06, 0.10, 0.20, 0.30],
      [0.20, 0.30, 0.60, 0.70, 0.75]
    ];
    var skeletons = [
      [0.10, 0.20, 0.30, 0.40, 0.50],
      [0.05, 0.10, 0.20, 0.35, 0.50],
      [0.20, 0.30, 0.40, 0.50, 0.60]
    ];
    var scIn = document.getElementById("v42-sc"), skIn = document.getElementById("v42-sk"), seedIn = document.getElementById("v42-seed");
    var seedOut = document.getElementById("v42-seed-out"), out = document.getElementById("readout42");
    function crmPost(p, y, n, target) {
      var grid = [], w = [], maxLog = -Infinity;
      for (var a = -4; a <= 4.0001; a += 0.02) {
        var logw = 0;
        for (var j = 0; j < p.length; j++) {
          var pr = Math.pow(p[j], Math.exp(a));
          if (y[j] > 0) logw += y[j] * Math.log(pr);
          if (n[j] - y[j] > 0) logw += (n[j] - y[j]) * Math.log(1 - pr);
        }
        logw += -0.5 * Math.pow(a / 1.34, 2);
        grid.push(a); w.push(logw);
        if (logw > maxLog) maxLog = logw;
      }
      var sum = 0;
      for (var i = 0; i < w.length; i++) { w[i] = Math.exp(w[i] - maxLog); sum += w[i]; }
      var pm = [], prob1 = 0;
      for (var j2 = 0; j2 < p.length; j2++) {
        var s = 0;
        for (var i2 = 0; i2 < grid.length; i2++) s += w[i2] * Math.pow(p[j2], Math.exp(grid[i2]));
        pm.push(s / sum);
      }
      for (var i3 = 0; i3 < grid.length; i3++) if (Math.pow(p[0], Math.exp(grid[i3])) > target) prob1 += w[i3] / sum;
      return { pm: pm, prob1: prob1 };
    }
    function runCRM(trueTox, p, seed) {
      var rng = C.mulberry32(seed * 104729 + 29), J = p.length, target = 0.3;
      var dose = 0, n = 0, dlt = 0, y = [], nn = [], path = [];
      for (var j = 0; j < J; j++) { y.push(0); nn.push(0); }
      while (n < 30) {
        var m = Math.min(3, 30 - n);
        for (var k = 0; k < m; k++) {
          n++; nn[dose]++;
          var yy = rng() < trueTox[dose] ? 1 : 0;
          y[dose] += yy; dlt += yy;
        }
        path.push(dose + 1);
        var post = crmPost(p, y, nn, target);
        if (dose === 0 && post.prob1 > 0.9) break;
        var jstar = 0;
        for (var j2 = 1; j2 < J; j2++) if (Math.abs(post.pm[j2] - target) < Math.abs(post.pm[jstar] - target)) jstar = j2;
        if (jstar > dose) dose = Math.min(dose + 1, J - 1);
        else if (jstar < dose) dose = Math.max(dose - 1, 0);
      }
      var postEnd = crmPost(p, y, nn, target);
      var mtd = 0;
      for (var j3 = 1; j3 < J; j3++) if (Math.abs(postEnd.pm[j3] - target) < Math.abs(postEnd.pm[mtd] - target)) mtd = j3;
      var trueMtd = 0;
      for (var j4 = 1; j4 < J; j4++) if (Math.abs(trueTox[j4] - target) < Math.abs(trueTox[trueMtd] - target)) trueMtd = j4;
      return { mtd: mtd, trueMtd: trueMtd, n: n, dlt: dlt, pm: postEnd.pm, path: path, y: y, nn: nn };
    }
    function draw() {
      var trueTox = scenarios[+scIn.value], p = skeletons[+skIn.value], seed = +seedIn.value;
      seedOut.textContent = seed;
      var res = runCRM(trueTox, p, seed);
      var chart = new C.Chart(host, {
        height: 310, xLabel: "剂量水平", yLabel: "毒性概率",
        xDomain: [0.7, 5.3], yDomain: [0, 0.8],
        xTickValues: [1, 2, 3, 4, 5], yFormat: function (v) { return (100 * v).toFixed(0) + "%"; }
      });
      chart.setScales([0.7, 5.3], [0, 0.8]).axes();
      chart.hline(0.3, { color: "var(--ink-3)", dash: "3 4" });
      var xs = [1, 2, 3, 4, 5];
      chart.line(xs.map(function (x, i) { return [x, p[i]]; }), { color: "var(--series-2)", width: 2, dash: "5 4" });
      chart.line(xs.map(function (x, i) { return [x, res.pm[i]]; }), { color: "var(--series-1)", width: 2.6 });
      chart.dots(xs.map(function (x, i) { return [x, trueTox[i]]; }), { color: "var(--ink-3)", r: 4 });
      chart.vline(res.mtd + 1, { color: "var(--series-1)", dash: "2 4" });
      out.innerHTML = "最终选 D" + (res.mtd + 1) + "（真实最接近 30% 的是 D" + (res.trueMtd + 1) + "）；共 " +
        res.n + " 例，DLT " + res.dlt + " 例。入组路径：" + res.path.join(" → ") +
        "。<br>虚线骨架、实线后验均值、灰点真实毒性；骨架错时，后验曲线会被拉向骨架。";
    }
    scIn.onchange = skIn.onchange = seedIn.oninput = draw; draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读**：固定情形 3，把骨架从 (.1,.2,.3,.4,.5) 换到 (.2,.3,.4,.5,.6)，看后验曲线如何整体上移、MTD 选择如何改变；再换种子，看同一骨架下不同试验的路径差异。结论：CRM 比 3+3 更有效，但它不是“无假设”的；骨架就是它的假设。

## 4.8 贝叶斯模型平均 CRM

### 4.8.1 为什么需要 BMA

CRM 的骨架是主观的；骨架偏离真实曲线，估计会偏，甚至选错 MTD。BMA-CRM 同时使用 $K$ 个骨架 $M_1,\ldots,M_K$，用后验模型概率加权（Yin and Yuan, 2009a）。

模型 $M_k$：

$$\pi_{kj}(\alpha_k)=p_{kj}^{e^{\alpha_k}},$$

似然 $L(D\mid\alpha_k,M_k)$，边际似然

$$L(D\mid M_k)=\int L(D\mid\alpha_k,M_k)f(\alpha_k\mid M_k)\,\mathrm{d}\alpha_k,$$

后验模型概率

$$P(M_k\mid D)=\frac{L(D\mid M_k)P(M_k)}{\sum_iL(D\mid M_i)P(M_i)}.$$

BMA 毒性估计

$$\bar\pi_j=\sum_k\hat\pi_{kj}P(M_k\mid D),$$

其中 $\hat\pi_{kj}$ 是模型 $k$ 下剂量 $j$ 的后验均值。决策用 $\bar\pi_j$，不用单个 $\hat\pi_{kj}$。

BMS-CRM（模型选择）则选后验概率最高的一个模型；BMA 是平均，BMS 是选择。BMA 通常更稳健，BMS 更激进。

### 4.8.2 算法与运行特性

BMA-CRM 的剂量探索与 CRM 相同，只是把 $\hat\pi_j$ 换成 $\bar\pi_j$；安全停止改为

$$\sum_kP(\pi_{k1}>\phi_T\mid M_k,D)P(M_k\mid D)>0.9.$$

原书表 4.3 用 8 剂量、目标 30%、4 个骨架、最大 30 人、10,000 次模拟。关键结论：

- 单个 CRM 可能因骨架错而表现很差（如情形 1 的 CRM 2 只有 30.8% 选对，56.9% 错选毒剂量 D8）；
- BMA-CRM 与 BMS-CRM 通常不如“最好的单骨架 CRM”，但接近它，并明显优于最差骨架；
- 情形 1：BMA 51.5%、BMS 50.5%，而 CRM 1–4 分别为 52.6%、30.8%、59.3%、44.8%；
- 情形 3：BMA 62.0%、BMS 64.9%，单骨架 48.5%–65.6%；
- 后验模型概率随队列累积逐渐分化，通常 4–8 个队列后开始稳定。

### 4.8.3 骨架选择与敏感性

骨架应覆盖合理的剂量-毒性范围，避免冗余。两套骨架若互为幂变换，则等价：

$$p_{ij}=p_{kj}^{\exp(\gamma)}\ \forall j
\iff \frac{\log p_{i1}}{\log p_{k1}}=\cdots=\frac{\log p_{iJ}}{\log p_{kJ}}=e^\gamma.$$

可用对数概率比的变异性度量“相异程度”。实践中常给每个剂量一个区间 $[p_{j,L},p_{j,U}]$，用下界、上界、中点构造三套骨架。

原书敏感性分析：真实毒性 (.1,.2,...,.8)，骨架从 1 套加到 6 套；1 套最差，2–3 套明显改善，3–6 套差别不大。说明**骨架数目不是越多越好，覆盖关键不确定性即可**。

## 4.9 带过量控制的剂量递增（EWOC）

EWOC（Babb, Rogatko, Zacks, 1998）直接控制患者接受过毒剂量的概率。模型

$$P(y_i=1\mid x_i)=F(\beta_0+\beta_1x_i),\qquad \beta_1>0,$$

似然

$$L(\mathbf{y}\mid\beta_0,\beta_1)=\prod_{i=1}^nF(\beta_0+\beta_1x_i)^{y_i}\{1-F(\beta_0+\beta_1x_i)\}^{1-y_i}.\tag{4.4}$$

令 $M$ 为 MTD，$x_0$ 为最低剂量，$\pi_0=F(\beta_0+\beta_1x_0)$，则

$$\phi_T=F(\beta_0+\beta_1M),\qquad \pi_0=F(\beta_0+\beta_1x_0),$$

反解

$$\beta_1=\frac{F^{-1}(\phi_T)-F^{-1}(\pi_0)}{M-x_0},\qquad
\beta_0=F^{-1}(\pi_0)-\beta_1x_0.$$

取 logit 链接，$F(\beta_0+\beta_1x)$ 可写成

$$\frac{\exp[\operatorname{logit}(\pi_0)+\{\operatorname{logit}(\phi_T)-\operatorname{logit}(\pi_0)\}\frac{x-x_0}{M-x_0}]}{1+\exp[\cdots]}.$$

为 $M,\pi_0$ 设先验，得联合后验。记 $G(x\mid\mathbf{y})=P(M\le x\mid\mathbf{y})$，即“给定当前数据，剂量 $x$ 超过 MTD 的概率”。EWOC 选下一个剂量 $x$ 满足

$$G(x\mid\mathbf{y})=\alpha,$$

即过量给药概率恰为预先设定的 $\alpha$（如 0.25）。试验结束选后验期望损失最小的剂量：

$$\int\mathcal{L}_\alpha(x,M)\,\mathrm{d}G(M\mid\mathbf{y}),$$

$$\mathcal{L}_\alpha(x,M)=
\begin{cases}
\alpha(M-x), & x\le M\ (\text{underdose}),\\
(1-\alpha)(x-M), & x>M\ (\text{overdose}).
\end{cases}$$

过量损失是等距离欠量损失的 $(1-\alpha)/\alpha$ 倍；$\alpha=0.25$ 时过量罚 3 倍。

> **教学补充**：EWOC 的 $\alpha$ 是“允许的过量概率”，不是目标毒性概率；它控制的是“剂量超过 MTD”的概率，不是“DLT 概率”。两者别混。

## 4.10 贝叶斯混合设计

### 4.10.1 动机

3+3 是算法设计，不借其他剂量信息，效率低；CRM 是模型设计，借信息但怕模型误设。混合设计（Yuan and Yin, 2011a）先在当前剂量做**贝叶斯假设检验**：若当前剂量的数据已足够判断低于/等于/高于 MTD，就直接行动，不借其他剂量；若不够，再用 CRM 汇总所有剂量。

### 4.10.2 三个假设与 Bayes 因子

当前剂量 $j$ 的毒性概率 $\pi_j$，容许裕度 $\delta$（如 0.03）：

$$H_1:\pi_j<\phi_T-\delta,\qquad
H_2:\phi_T-\delta\le\pi_j\le\phi_T+\delta,\qquad
H_3:\pi_j>\phi_T+\delta.$$

在三个假设下取均匀先验：

$$\pi_j\mid H_1\sim Unif(0,\phi_T-\delta),\quad
\pi_j\mid H_2\sim Unif(\phi_T-\delta,\phi_T+\delta),\quad
\pi_j\mid H_3\sim Unif(\phi_T+\delta,1).\tag{4.5}$$

给定 $n_j,y_j$，边际似然 $P(y_j\mid H_k)$ 是 Beta 积分的差；三个假设先验各 1/3，后验

$$P(H_k\mid y_j)=\frac{1}{BF_{1,k}+BF_{2,k}+BF_{3,k}},\tag{4.6}$$

其中 $BF_{i,k}=P(y_j\mid H_i)/P(y_j\mid H_k)$。

决策（Jeffreys 尺度，$\log_{10}BF>0.5$ 等价于后验 >0.61）：

- $P(H_1\mid y_j)>0.61$：剂量远低于 MTD，升；
- $P(H_3\mid y_j)>0.61$：远高于 MTD，降；
- $P(H_2\mid y_j)>0.61$：在 MTD 邻域，留；
- 都不 >0.61：信息不足，转 CRM，用全部数据算 $P(H_k\mid\mathbf{y})$，再按同样规则决策；若仍无法决定，留在当前剂量。

从均匀先验到 CRM 的 $\alpha$ 先验，需要变量变换；原书给了 $f(\alpha\mid H_k)$ 的表达式，核心是保持“$\pi_j$ 在相应区间均匀”的诱导先验。

### 4.10.3 运行特性

原书表 4.4 报告 CRM 出现“不合理剂量移动”的试验百分比：例如 2/3 DLT 时仍升剂量（情形 1 为 7.4%–12.9%）、0/6 DLT 时降剂量（0.6%、5.1% 等）、3/3 DLT 时留剂量（2.5%–4.6%）。混合设计在模拟中没有出现这类移动，同时 MTD 选择比例高于 CRM，高于 MTD 的患者数几乎减半。

> **作者观点**：混合设计兼顾非参数的安全规则与参数模型的效率。**教学补充**：它的决策阈值 0.61、$\delta=0.03$、队列 3 人等都是设计参数，需按具体试验模拟校准；不能直接套用。

## 4.11 小结

| 设计 | 是否借其他剂量信息 | 目标毒性 | 优点 | 主要风险 |
|---|---|---|---|---|
| 3+3 | 否 | 隐含 <33% | 简单、保守、样本少 | 无相合性、低效、规则细节敏感 |
| A+B | 否 | 可调 | 比 3+3 灵活 | 仍需调参、无模型 |
| ATD | 否 | 间接 | 快速越过低剂量 | 加速阶段毒性风险 |
| BCD | 否 | 明确 | 长期集中在目标附近 | 随机、样本小方差大 |
| CRM | 是 | 明确 | 效率高、可借力 | 骨架误设 |
| BMA-CRM | 是 | 明确 | 对骨架稳健 | 计算复杂、骨架集合设计 |
| EWOC | 是 | 明确 | 直接控制过量概率 | 模型与先验选择 |
| 混合 | 部分 | 明确 | 安全 + 效率 | 参数多、实现复杂 |

**作者观点**：贝叶斯方法在 Ⅰ 期更自然，因为可以灵活纳入先验、历史数据，并用后验决策；但计算与协作成本更高。**领域共识**：3+3 仍是很多机构的默认，CRM/BMA-CRM 在方法学文献中更受推崇，实际采用取决于团队、监管与疾病背景。**教学补充**：无论用哪个设计，都要预先模拟其运行特性（MTD 选择比例、平均 DLT、过高剂量暴露），不能只看理论优雅。

## 案例：为一项 Ⅰ 期试验选设计

某靶向药首次人体试验，计划 6 个剂量，目标毒性 25%，样本 24–30 人。团队在 3+3 与 CRM 之间犹豫。

- **3+3**：简单、伦理委员会熟悉；但目标 25% 时偏保守，可能选低剂量；低剂量区间可能浪费 10–15 人。
- **CRM**：骨架 (.05,.10,.15,.20,.25,.30)，$\alpha\sim N(0,1.34^2)$；效率高，但骨架是猜的；若真实曲线在低剂量陡升，CRM 可能过早升到高剂量。
- **BMA-CRM**：用三套骨架覆盖低、中、高毒性斜率；更稳健，但需要更多模拟与软件。
- **混合设计**：当前剂量数据足够时直接行动，不够时借力；安全规则更直观，但参数多。

**决策建议**（教学补充，不是临床建议）：若团队缺乏模型经验、目标毒性接近 33%，3+3 可接受；若目标毒性明显低于 33%、希望减少低剂量暴露，CRM/BMA-CRM 更合适；若最担心模型误设导致不合理升降，混合设计更稳。无论选哪个，先用 10,000 次模拟比较 MTD 选择比例、平均 DLT、高于 MTD 的患者比例，再定。

## 练习

<div class="exercise">
<div class="ex-num">练习 4.1　3+3 的最大样本量</div>
<p>证明标准 3+3 在 $J$ 个剂量下最多需要 $J\times6$ 名患者。</p>
<details><summary>展开答案</summary>
<div><p>每个剂量最多治疗 6 人：首队列 3 人；若 1/3 DLT，再加 3 人；若 0/3 或 6 人中 0–1 DLT，则升剂量，不再在该剂量加人；若 ≥2/3 或 6 人中 ≥2 DLT，则降剂量，也不再在该剂量加人。因此每个剂量至多 6 人，$J$ 个剂量至多 $6J$。若中途提前停止或最大样本量先到，实际更少。注意：若规则允许降回已治疗过的剂量并继续加人，这个上界需要重新论证；标准 3+3 通常不允许同一剂量超过 6 人。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.2　无降剂的 3+3 递增/终止概率</div>
<p>考虑只能升、不能降的 3+3 变体：3 人 0 DLT 则升；1 DLT 则同剂量再加 3 人，若新增 3 人全 0 则升，否则终止；≥2 DLT 终止。对真实毒性 $\pi$，求“升剂量”和“终止”的概率。</p>
<details><summary>展开答案</summary>
<div><p>升剂量有两种路径：（a）首 3 人 0 DLT，概率 $(1-\pi)^3$；（b）首 3 人恰 1 DLT，且后 3 人 0 DLT，概率 $\binom31\pi(1-\pi)^2\cdot(1-\pi)^3=3\pi(1-\pi)^5$。所以 $P(\text{升})=(1-\pi)^3+3\pi(1-\pi)^5$。终止是其余情况：$1-P(\text{升})$。对 $\pi=.1,.2,.3,.4,.5$，升概率分别为 .729+.177=.906、.512+.197=.709、.343+.151=.494、.216+.093=.309、.125+.047=.172；$\pi$ 越大，升概率越低。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.3　CRM 后验</div>
<p>6 个剂量，骨架 (.1,.2,.3,.4,.5,.6)，数据：剂量 1–6 的 DLT/患者为 0/3、1/6、2/9、1/3、0/0、0/0。先验 $\alpha\sim N(0,2^2)$。写出似然与后验，说明如何用网格或 MCMC 求 $\pi_j$ 的后验均值。</p>
<details><summary>展开答案</summary>
<div><p>似然 $L(\alpha)\propto\prod_j(p_j^{e^\alpha})^{y_j}(1-p_j^{e^\alpha})^{n_j-y_j}$，先验 $f(\alpha)=(2\pi\cdot4)^{-1/2}e^{-\alpha^2/8}$，后验 $\propto L(\alpha)f(\alpha)$。网格法：在 $\alpha\in[-6,6]$ 上取细网格，计算 $\log L+\log f$，减去最大值后取指数并归一化，得到权重 $w_k$；$\hat\pi_j=\sum_kw_kp_j^{e^{\alpha_k}}$。MCMC：用 Metropolis 随机游走从后验抽 $\alpha$，丢弃预热样本，对每个 $\alpha$ 样本算 $p_j^{e^\alpha}$，取平均。两种方法应一致到蒙特卡洛误差；网格法在了一维问题上更简单、更精确。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.4　CRM 的骨架敏感性</div>
<p>为什么 CRM 的骨架不是先验分布？如果骨架整体偏高，会对剂量探索产生什么影响？</p>
<details><summary>展开答案</summary>
<div><p>骨架 $p_j$ 是工作模型 $\pi_j=p_j^{e^\alpha}$ 的固定组成部分，决定曲线的形状与位置；先验放在 $\alpha$ 上，而不是 $p_j$ 上。骨架整体偏高时，模型会高估各剂量毒性，CRM 倾向于降剂量，可能选低于真实 MTD 的剂量，导致治疗不足；反之骨架偏低会高估耐受性，可能选过高剂量，增加毒性。BMA-CRM 用多套骨架平均来降低这种风险。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.5　BMA 权重</div>
<p>两个 CRM 模型 $M_1,M_2$，先验模型概率各 1/2，边际似然分别为 $L_1=0.02$、$L_2=0.08$。求后验模型概率与 BMA 毒性估计（设 $\hat\pi_{1j}=0.2$、$\hat\pi_{2j}=0.4$）。</p>
<details><summary>展开答案</summary>
<div><p>$P(M_1\mid D)=0.02/(0.02+0.08)=0.2$，$P(M_2\mid D)=0.8$。BMA：$\bar\pi_j=0.2\times0.2+0.8\times0.4=0.36$。BMA 向拟合更好的 $M_2$ 靠拢，但不是完全选它；若用 BMS，则直接选 $M_2$，估计 0.4。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.6　EWOC 的过量概率</div>
<p>EWOC 中 $G(x\mid y)=P(M\le x\mid y)=0.25$。这 0.25 是什么概率？若 $\alpha=0.25$，过量损失是欠量损失的几倍？</p>
<details><summary>展开答案</summary>
<div><p>$G(x\mid y)$ 是“给定当前数据，MTD 不超过 $x$”的后验概率，也就是“剂量 $x$ 高于 MTD”的概率，即过量给药概率。$\alpha=0.25$ 表示允许 25% 的过量概率。损失函数中过量损失 $(1-\alpha)(x-M)$ 是等距离欠量损失 $\alpha(M-x)$ 的 $(1-\alpha)/\alpha=0.75/0.25=3$ 倍。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.7　混合设计的 0.61 阈值</div>
<p>三个假设先验各 1/3，若 $\log_{10}BF_{1,2}>0.5$ 且 $\log_{10}BF_{1,3}>0.5$，证明 $P(H_1\mid y)>0.61$。</p>
<details><summary>展开答案</summary>
<div><p>$\log_{10}BF_{1,2}>0.5$ 意味着 $BF_{1,2}>10^{0.5}\approx3.16$；同理 $BF_{1,3}>3.16$。等先验下，后验 $P(H_1\mid y)=BF_{1,1}/(BF_{1,1}+BF_{2,1}+BF_{3,1})$。以 $H_1$ 为参照，$BF_{1,1}=1$，$BF_{2,1}=1/BF_{1,2}<0.316$，$BF_{3,1}<0.316$，所以 $P(H_1\mid y)>1/(1+0.316+0.316)=0.612$。反过来，后验 >0.61 也近似对应两个 BF >0.5（对数刻度）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.8　3+3 的局限</div>
<p>用自己的话解释 3+3 的“无记忆”“无目标”“无相合性”，并各举一个后果。</p>
<details><summary>展开答案</summary>
<div><p>无记忆：升降只看当前剂量，不借其他剂量信息；后果是低剂量区浪费患者，且无法利用剂量-毒性曲线的形状。无目标：没有明确的 $\phi_T$，只有“<33%”的隐含规则；后果是目标 25% 或 40% 时表现不佳。无相合性：样本量增大也不保证收敛到某个定义明确的 MTD；后果是不同试验、不同规则细节可能给出不同推荐剂量，难以复现。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.9　ATD 的代价</div>
<p>加速滴定设计为什么能减少低剂量暴露？它的主要安全代价是什么？</p>
<details><summary>展开答案</summary>
<div><p>ATD 在加速阶段每个剂量只治 1 人，快速上升，直到首例 DLT 或两名中度毒性，因此不必像 3+3 那样在每个低剂量治疗 3–6 人，减少了低剂量暴露与试验时间。代价是加速阶段对毒性的监测更稀疏，可能让相对更多患者在高剂量出现 3–4 级毒性；因此需要严格的 DLT 观察窗、剂量限制与切换规则。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.10　BCD 转移概率</div>
<p>目标毒性 $\phi_T=0.25$，按 BCD（$\phi_T\le0.5$）规则，前一名患者无 DLT 时，升剂量与留剂量的概率各是多少？有 DLT 时呢？</p>
<details><summary>展开答案</summary>
<div><p>无 DLT：升概率 $\phi_T/(1-\phi_T)=0.25/0.75=1/3\approx0.333$，留概率 $(1-2\phi_T)/(1-\phi_T)=(0.5)/0.75=2/3\approx0.667$。有 DLT：降一个剂量（概率 1）。边界处（最低剂量要降、最高剂量要升）留在当前剂量。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.11　DLT 定义</div>
<p>为什么 DLT 定义要把乏力、食欲减退、脱发等排除，或对恶心呕吐加“充分支持治疗后仍达 3 级”的条件？</p>
<details><summary>展开答案</summary>
<div><p>DLT 是用于剂量决策的毒性终点，必须与药物因果相关、可重复判定、且严重到足以限制剂量。乏力、食欲减退、脱发常见、主观、受疾病本身影响，若都算 DLT 会把剂量定得过低；恶心呕吐在充分支持治疗后可控制，若不加条件也会高估毒性。排除/条件化是为了让 DLT 反映“不可接受的、药物相关的毒性”，而不是所有不适。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.12　MTD 与 RP2D</div>
<p>为什么 MTD 不一定等于 RP2D？举两个可能使 RP2D 低于 MTD 的理由。</p>
<details><summary>展开答案</summary>
<div><p>MTD 只优化“可耐受的最大剂量”，不直接考虑疗效、长期毒性、PK/PD 与给药便利性。RP2D 可能低于 MTD，因为：（1）疗效在较低剂量已达平台（如靶向药受体饱和），更高剂量只增加毒性；（2）长期/迟发毒性在 Ⅰ 期短期观察中未显现，RP2D 需要留出安全余量。免疫治疗、靶向治疗的 RP2D 常综合 PK/PD 与生物标志物，而非单纯 MTD。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.13　模型误设的后果</div>
<p>CRM 在 3 人中有 2 人 DLT 时仍可能升剂量，而 3+3 会降。为什么？这说明了什么？</p>
<details><summary>展开答案</summary>
<div><p>CRM 用全部剂量的数据拟合一条单调曲线；若低剂量数据很多、模型认为当前剂量仍远低于 MTD，即使当前 2/3 DLT，后验均值可能仍低于目标，算法就可能升。3+3 只看当前剂量的 2/3，直接降。说明基于模型的设计在模型正确时更高效，但模型误设时可能做出违反直觉的剂量移动；混合设计因此加入“当前剂量信息足够时直接按非参数规则行动”的机制。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.14　设计选择</div>
<p>一项 Ⅰ 期试验目标毒性 20%，团队最担心“把患者送到过高剂量”。在 CRM、EWOC、3+3 中，你会优先考虑哪个？说明理由与仍需检查的运行特性。</p>
<details><summary>展开答案</summary>
<div><p>可优先考虑 EWOC，因为它直接控制“剂量超过 MTD”的后验概率（如 $\alpha=0.25$），与“担心过高剂量”的目标一致；CRM 效率高但不直接控制过量概率；3+3 保守但无明确目标、低效。仍需模拟检查：MTD 选择比例、平均 DLT、高于 MTD 的患者比例、样本量、对先验/模型选择的敏感性。若团队不熟悉模型，3+3 仍是可接受的保守起点，但目标 20% 时可能选低剂量。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 最大耐受剂量 | maximum tolerated dose (MTD) | 毒性概率最接近目标的剂量 |
| 剂量限制性毒性 | dose-limiting toxicity (DLT) | 限制给药的毒性 |
| 目标毒性概率 | target toxicity probability | $\phi_T$ |
| 推荐 Ⅱ 期剂量 | recommended phase II dose (RP2D) | 可与 MTD 不同 |
| 起始剂量 | starting dose | 首次人体剂量 |
| 剂量间隔 | dose spacing | 相邻剂量差 |
| 剂量递增 | dose escalation | 升剂量 |
| 剂量递减 | dose de-escalation | 降剂量 |
| 队列 | cohort | 同时治疗的一组患者 |
| 骨架 | skeleton | CRM 的预设毒性概率 |
| 持续重评估法 | continual reassessment method (CRM) | 单参数模型 |
| 贝叶斯模型平均 | Bayesian model averaging (BMA) | 多骨架加权 |
| 贝叶斯模型选择 | Bayesian model selection (BMS) | 选后验最高模型 |
| 带过量控制的剂量递增 | escalation with overdose control (EWOC) | 控制过量概率 |
| 加速滴定设计 | accelerated titration design (ATD) | 快速升剂量 |
| 有偏硬币设计 | biased coin design (BCD) | 随机游走 |
| 上下设计 | up-and-down design | 队列升降规则 |
| 过量概率 | overdose probability | $P(M\le x\mid y)$ |
| 后验均值 | posterior mean | 贝叶斯估计 |
| 边际似然 | marginal likelihood | 模型证据 |
| 相合性 | consistency | 大样本收敛 |
| 模型误设 | model misspecification | 假设错误 |

## 易错点

- **把 MTD 当 RP2D。** MTD 只解决耐受性；RP2D 还要看疗效、PK/PD、长期毒性。
- **把目标毒性概率当“MTD 的毒性一定等于它”。** 剂量离散，MTD 是“最接近”目标的剂量，实际毒性概率可以偏离。
- **以为 3+3 有明确目标。** 它只有隐含的 <33% 规则；目标 25% 或 40% 时表现不同。
- **忽略 3+3 的规则细节。** 6 人 2 DLT 时选当前还是下一低剂量，不同实现会改变结果。
- **把 CRM 骨架当先验。** 骨架是工作模型的一部分；先验在 $\alpha$ 上。
- **以为 CRM 一定比 3+3 好。** 骨架错时 CRM 可能更差；BMA 只能缓解，不能消除。
- **把 BMA 当“自动正确”。** 骨架集合没覆盖真实曲线，平均也会错；需要敏感性分析。
- **把 EWOC 的 $\alpha$ 当目标毒性。** 它控制“超过 MTD 的概率”，不是 DLT 概率。
- **混合设计的 0.61 当万能阈值。** 它依赖等先验、$\delta$、Jeffreys 尺度；不同设计要校准。
- **忽略迟发毒性。** 本章假设 DLT 在观察窗内出现；迟发毒性见第 8 章。
- **只报告 MTD 选择比例。** 还要报告平均 DLT、高于 MTD 的患者比例、样本量；否则“选得准”可能以更多毒性为代价。

## 原书问题记录

1. **“起始剂量为啮齿类 LD10 的 1/10”**（印刷页 79）：这是一个常见原则，但不是唯一规则；实际还看最敏感物种、HNSTD、MABEL 等。教程在 4.2.1 标注为教学补充。
2. **3+3 的“MTD 为毒性概率低于 33% 的最高剂量”**（印刷页 82–84）：3+3 没有显式目标，33% 只是规则蕴含的经验阈值；不同规则细节（2/6 时选当前还是下一低剂量）会改变运行特性。作者后文也承认其无目标，但前文表述容易被读成“3+3 的目标就是 33%”。
3. **“3+3 最大样本量为 $J\times6$”**（印刷页 84）：在标准规则（每剂量最多 6 人、不降回已满 6 人的剂量）下成立；若实现允许降回并继续加人，上界需重新论证。教程在练习 4.1 给证明条件。
4. **CRM 相合性**（印刷页 95）：Shen–O'Quigley 的相合性需要模型正确、剂量网格固定、样本量趋于无穷等条件；典型 Ⅰ 期样本 20–50 人，渐近性质参考价值有限。作者已提醒，但读者不要把“相合”当小样本保证。
5. **BMA-CRM“只要一个骨架合理就能表现良好”**（印刷页 112）：这是经验性说法，依赖骨架集合覆盖真实曲线、模型先验与样本量；若所有骨架都偏离，BMA 也会错。需要敏感性分析。
6. **EWOC 的 $\alpha$**（印刷页 103–105）：$\alpha$ 是允许的过量概率，不是目标毒性概率；原书文字基本清楚，但初学者容易把两者混为一谈。
7. **混合设计的 0.61 阈值**（印刷页 107–108）：由等先验与 Jeffreys 尺度推出；若先验模型概率不等或 $\delta$ 改变，阈值要重算。作者给了推导，但实际使用时应按设计校准。

## 复现记录

- `code/chapter-04.R` 已用 R 4.6.0（2026-04-24）实际运行；base R，无外部包；耗时见脚本输出。
- 练习 4.2 的升/终止概率用解析公式计算：$\pi=.1,.2,.3,.4,.5$ 时升概率为 .9061、.7086、.4943、.3093、.1719，终止概率为 .0939、.2914、.5057、.6907、.8281。
- 练习 4.3 的 CRM 后验用网格（$\alpha\in[-6,6]$，步长 0.01）与 Metropolis MCMC（50,000 次，预热 10,000，接受率 0.601）两种方法计算。网格法 $\alpha$ 后验均值 0.1985，$\pi_1,\ldots,\pi_6$ 后验均值 0.0716、0.1502、0.2362、0.3288、0.4274、0.5316；MCMC 均值 0.0721、0.1508、0.2368、0.3294、0.4279、0.5321，差异均约 0.0005。
- 3+3 单次试验（情形 2，种子 3）路径为 1→2→3→4，N=18，DLT=3，各剂量人数 3,6,3,6,0。运行特性数字引用原书表 4.1–4.3，不用教学实现冒充原书模拟。
- 具体输出见 `code/chapter-04.R` 的运行记录；本文未把教学模拟数字写成原书表数据。

## 复习清单

- [ ] 我能定义 MTD、DLT、目标毒性概率，并区分 MTD 与 RP2D。
- [ ] 我能说出起始剂量与剂量间隔的常见依据。
- [ ] 我能复述标准 3+3 的完整规则，并画出流程图。
- [ ] 我能证明 3+3 的最大样本量为 $J\times6$（在标准规则下）。
- [ ] 我能说出 3+3 的无记忆、无目标、无相合性及其后果。
- [ ] 我能把 3+3 写成 A+B 设计的特例。
- [ ] 我能说明 ATD 的两阶段、适用场景与安全代价。
- [ ] 我能写出 BCD 的升/降/留概率，并解释目标毒性 <0.5 时的数值。
- [ ] 我能写出 CRM 的幂模型、似然、后验均值与算法。
- [ ] 我能解释骨架的作用、CRM 的相合性与小样本局限。
- [ ] 我能写出 BMA-CRM 的边际似然、后验模型概率与 BMA 估计。
- [ ] 我能说明 BMA 与 BMS 的区别，以及骨架集合的设计原则。
- [ ] 我能写出 EWOC 的模型、过量控制原则与损失函数。
- [ ] 我能说出混合设计的三个假设、0.61 阈值与切换逻辑。
- [ ] 我能比较 3+3、CRM、BMA-CRM、EWOC、混合设计的优缺点。
- [ ] 我能为一项具体 Ⅰ 期试验选择设计，并说明需要模拟的运行特性。
- [ ] 我能解释为什么 DLT 定义要排除某些常见症状。
- [ ] 我能说出迟发毒性为什么是本章假设的边界（第 8 章）。

> **下一讲**：[第 5 章　Ⅱ 期试验设计](05-phase2-design.html) —— 从单臂两阶段到贝叶斯监测、自适应随机化、双变量结局与 Ⅰ/Ⅱ 期无缝设计。
