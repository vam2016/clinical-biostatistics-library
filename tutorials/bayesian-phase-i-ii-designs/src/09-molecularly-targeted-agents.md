# 第 9 章　分子靶向药物的优化

## 学习目标

读完这一讲，你应该能够：

1. 解释为什么分子靶向药物（MTA）的剂量–疗效曲线常常**不是单调递增**，而可能在中间剂量进入平台期，甚至呈伞形；说明这与传统细胞毒药物“剂量越高、疗效越好”的假设冲突在哪里。
2. 准确定义**最优生物剂量 OBD**：疗效最高且毒性可接受的最低剂量；区分 OBD 与 MTD，并说明“平台期上取最低剂量”这一规则为什么重要。
3. 写出单药毒性监测的 Beta–二项模型、后验 (9.1)、后验超限概率 $\psi_j$，以及用 PAVA 保序回归构造可接受集 $\mathcal A$ 的完整逻辑。
4. 写出双侧保序回归的次序约束 (9.3)、枚举众数位置的 $J$ 种拟合、以平方误差和选 $r^*$ 的规则；说明它为什么能处理“先升后降/平台”的疗效曲线。
5. 写出局部线性 logistic 模型、Cauchy 先验与决策概率 $\Pr(\beta>0\mid\mathcal D(j))$；解释为什么只用两个相邻剂量也能判断升降，以及 $p_{E1},p_{E2}$ 的作用。
6. 读懂 Table 9.1 与 Figure 9.1：三种设计在四个情景下的 OBD 选中率、OBD 区域选中率与患者分配，并能指出 3+3 在哪些情景下系统性失败。
7. 写出细胞毒药 + MTA 的毒性模型 (9.4)，说明为什么**不纳入交互项**；能由单药毒性先验反解“有效剂量” $x_{1,j},x_{2,l}$。
8. 写出带平台参数 $\tau$ 的比例风险疗效模型、生存函数与疗效概率 (9.5)，说明 $\tau=L$ 时如何退化为单调模型；能由单药疗效先验反解 $\tilde x_{1,j},\tilde x_{2,l}$。
9. 说明 9.3 节两阶段设计：阶段 I 的“区域”递增与关闭规则、阶段 II 的可接受条件 (9.6)/(9.7)、候选集 $\mathcal Z_n\cup\mathcal B$，以及最终 ODC 的选择。
10. 写出两种 MTA 联合的变点毒性模型 (9.8) 与二次疗效模型 (9.9)；解释变点线、平台概率 $e^\omega/(1+e^\omega)$、$\omega$ 的 $N(0,4)$ 先验。
11. 说明 $g$ 度邻域、$g$ 度可接受集 $\mathcal A_g$、算法步骤与探索规则 (9.11)；解释“探索–利用”困境，以及为什么贪心设计会卡在次优剂量对。
12. 能批判性地读 Table 9.2–9.5：区分原书报告值、表内可复算的算术、需要模型/模拟才能得到的结果，以及表中没有标清的行列与边界约定。

## 先修检查

- **第 2 讲（剂量探索与 3+3/CRM）**：MTD 的定义、3+3 的升/停/降规则、剂量–毒性单调假定。本章会反复把 3+3 作为“传统对照”，并说明它在 MTA 上为何失效。
- **第 5 讲（延迟结局与缺失数据）**：疗效不是立即可观测时，为什么按二元结局处理会造成“入组等待”问题。9.3 节把疗效改成时间–事件结局，是这一问题的直接回应。
- **第 8 讲（药物联合）**：二维剂量对、可接受集、效用、阶段 I/II 的划分。本章把第 8 章的联合设计推到“其中一个或两个药物是非单调 MTA”的情形。
- **回归与推断**：logistic 回归、比例风险模型、指数分布、贝叶斯后验、Cauchy/Gamma/正态先验。若对“后验概率 $\Pr(\beta>0\mid\mathcal D)$”不熟，先复习第 1 讲的后验计算。
- **保序回归**：PAVA 的“相邻违例合并为加权平均”思想。9.2 节会用手算例子复习；不要求事先会写算法。
- **记号**：本章 $x_j$ 通常表示**标准化剂量**（均值 0、标准差 0.5），不是原始 mg 剂量；$(j,l)$ 表示 A 药第 $j$ 个剂量与 B 药第 $l$ 个剂量的组合。凡出现“有效剂量”$x_{1,j},x_{2,l}$ 或 $\tilde x_{1,j},\tilde x_{2,l}$，都是模型内部坐标，不是原始剂量。

若上述某条不熟，先回到对应讲次；本章在用到时会给出必要补充，不另开一章。

---

## 9.0 本章地图：从“找最高剂量”到“找最低的有效平台剂量”

传统细胞毒药物的 Ⅰ 期试验只有一个目标：找 MTD，即毒性不超过上限的最高剂量。其隐含逻辑是“剂量越高，杀肿瘤越多”，因此最高可耐受剂量就是最好的剂量。MTA 打破了这个逻辑：药物作用于特定通路，达到饱和后继续加量不会增加疗效；有些免疫治疗甚至在高剂量下疗效下降。于是试验目标变成 **OBD（optimal biological dose，最优生物剂量）**：在毒性可接受的前提下，疗效最高的**最低**剂量。

本章按“毒性是否需要建模”分成两条路线、三个设计：

| 节 | 药物组合 | 毒性假定 | 疗效终点 | 设计工具 | 目标 | 主要图表 |
|---|---|---|---|---|---|---|
| 9.2（印刷 180–186） | 单一 MTA | 预期毒性很小，只需安全监测 | 二元疗效，单峰/平台 | Beta–二项 + PAVA；双侧保序或局部 logistic | OBD | Table 9.1、Figure 9.1 |
| 9.3（印刷 186–195） | 细胞毒药 A + MTA B | 可能显著，需同时建模 | 时间–事件疗效，MTA 有平台 $\tau$ | 比例风险 + 平台参数；两阶段区域递增 | ODC | Table 9.2/9.3、Figure 9.2 |
| 9.4（印刷 195–202） | 两种 MTA | 可能先升后平台 | 二元疗效，非单调 | 变点毒性 + 二次疗效；$g$ 邻域 + 探索规则 | ODC | Table 9.4/9.5、Figure 9.3 |

三个设计共享同一个决策环：

$$
\text{当前数据 }\mathcal D_n
\;\longrightarrow\;
\text{后验/可接受性}
\;\longrightarrow\;
\text{下一队列剂量}
\;\longrightarrow\;
\text{试验结束选 OBD/ODC}.
$$

但三者的**模型复杂度**与**探索策略**不同。读本章时固定问五个问题：**毒性要不要建模？疗效是二元还是时间–事件？剂量–疗效曲线的平台/众数在哪里？下一队列允许跳多远？模拟报告的运行特性有哪些、没有报告哪些？**

---

## 9.1 靶向药物的特性

### 9.1.1 剂量–疗效曲线的三种非传统形状

MTA 的作用机制决定了 $\pi_E(x)$ 不一定随 $x$ 单调递增。常见三种形状：

1. **平台型**：疗效在某个中间剂量达到饱和，之后基本不变。例如 PTK/ZK（VEGFR 酪氨酸激酶抑制剂）在 1000 mg 达到平台，而 1000 mg 低于 MTD；伊马替尼在 400–600 mg 已达到剂量–反应平台（Druker, 2002），Ⅲ 期随机试验的荟萃分析也未发现 400 mg 与更高剂量的结局差异（Gafter-Gvili et al., 2011）。
2. **伞形**：疗效先升后降，最高点在治疗剂量范围的中段。Postel-Vinay et al. (2008) 分析皇家马斯登医院 135 例 Ⅰ 期单药治疗患者，按剂量占 MTD 的比例分为 A（0–33%）、B（34–65%）、C（>65%）三组，未进展率分别为 21%、50%、31%——最高疗效出现在中位剂量组，而不是最高剂量组。
3. **单调型**：部分 MTA 仍表现为剂量越高疗效越好，或至少在治疗剂量范围内单调。此时传统方法仍可用，但不应未经检验就假定。

**OBD 的定义**：在所有毒性可接受的剂量中，$\pi_E(x)$ 达到最高值的**最低** $x$。这一定义同时处理了平台：若 $x_3,x_4$ 的疗效相同且都最高，OBD 取 $x_3$，因为更低剂量意味着更少毒性、更低成本、更少长期风险。

> **作者观点**（原书 9.1 节）：MTA 的研发目标是调节癌细胞中的特定异常通路，同时尽量不损伤正常组织；因此剂量探索不应再以“最大耐受”为唯一目标。**教学补充**：OBD 的“最低”是定义的一部分，不是事后附加的偏好；在平台期上取高剂量会无谓增加毒性与费用。

### 9.1.2 毒性曲线的三种形状与两种策略

毒性曲线 $\pi_T(x)$ 的形状取决于具体 MTA：

- **几乎平坦/很低**：例如癌症疫苗，3+3 常常找不到 MTD，因为最高可给予剂量受生产或解剖条件限制，而不是受毒性限制（FDA 2011 指南）。
- **单调递增**：像传统细胞毒药物，低剂量到高剂量持续上升。
- **先升后平台**：低剂量段上升，进入治疗剂量范围后大致平坦。9.4 节的变点模型就是为这种形状设计的。

据此原书区分两种情形：

| 情形 | 先验知识 | 是否需要建模 $\pi_T$ | 设计策略 |
|---|---|---|---|
| 情形 1 | 强先验认为治疗剂量范围内毒性很小 | 不需要；只用简单安全监测 | 疗效驱动剂量递增；类似 Ⅱ 期安全监测 |
| 情形 2 | 缺乏安全先验，可能显著毒性 | 需要同时建模 $\pi_T$ 与 $\pi_E$ | Ⅰ–Ⅱ 期联合设计 |

本章 9.2 节处理情形 1；9.3、9.4 节处理情形 2。**关键判断不是“MTA 还是细胞毒”，而是“毒性是否需要对剂量建模”**。如果毒性真的很低，硬套一个复杂毒性模型只会增加假设与计算，未必改善决策。

### 9.1.3 设计目标的三种表述

同一个“最优剂量”在不同设计中会有不同名字：

- **OBD**（9.2）：单药 MTA，疗效最高且安全的最低剂量。
- **ODC**（9.3、9.4）：两药联合的“最优生物剂量组合”，即疗效最高、毒性可耐受的剂量对。
- **MTD**：传统最大耐受剂量，只以毒性为目标，不考虑疗效平台。

三者的关系可以记成一句话：**MTD 找“能给多高”，OBD/ODC 找“给到多低还够好”**。在单调剂量–疗效且毒性随剂量上升的极端情形，OBD 可能恰好等于 MTD；但这不是一般规律，不能把 MTD 当作 OBD 的替身。

---

## 9.2 单一靶向药物

本节假定 MTA 的毒性很低，剂量探索主要由疗效驱动。先给出一条安全监测规则，再给两种找 OBD 的方法：双侧保序回归与局部 logistic 回归。

### 9.2.1 毒性监测：Beta–二项、PAVA 与可接受集

设 $x_1<\cdots<x_J$ 为**标准化剂量**，均值 0、标准差 0.5。设

$$
\pi_{T,j}=\Pr(Y_T=1\mid x_j),
$$

$n_j$ 为分配到 $x_j$ 的期中样本量，$m_j$ 为其中出现毒性的例数，$o_j$ 为出现疗效的例数。

每个剂量水平的毒性独立用 Beta–二项模型刻画：

$$
m_j\sim\mathrm{Binom}(n_j,\pi_{T,j}),\qquad
\pi_{T,j}\sim\mathrm{Beta}(\zeta,\xi),
$$

其中 $\zeta,\xi$ 为超参数。给定 $(n_j,m_j)$，后验为

$$
[\pi_{T,j}\mid n_j,m_j]\sim\mathrm{Beta}(\zeta+m_j,\xi+n_j-m_j).
\tag{9.1}
$$

设 $\overline\pi_T$ 为毒性上限，定义后验超限概率

$$
\psi_j=\Pr(\pi_{T,j}>\overline\pi_T\mid n_j,m_j)
=1-\mathcal B(\overline\pi_T;\zeta+m_j,\xi+n_j-m_j),
$$

其中 $\mathcal B(\cdot;\cdot,\cdot)$ 是 Beta 分布的累积分布函数。$\psi_j$ 越大，说明该剂量越可能超过毒性上限。

**为什么要 PAVA？** 各剂量独立建模会得到一族可能不单调的 $\psi_j$。剂量–毒性在生物学上应随剂量上升，因此用保序回归把 $\psi_1,\ldots,\psi_J$ 投影到单调序列。原书用 PAVA（pool adjacent violators algorithm）：扫描相邻的单调性违例，把违例对替换为加权平均，重复直到没有违例。

原书的手算例子：初始估计

$$
(\psi_1,\ldots,\psi_5)=(0.1,0.3,0.2,0.4,0.3),
$$

权重都为 1。第一对违例是 $(0.3,0.2)$，合并为 0.25，得到 $(0.1,0.25,0.25,0.4,0.3)$；再合并 $(0.4,0.3)$ 为 0.35，最终

$$
(\tilde\psi_1,\ldots,\tilde\psi_5)=(0.1,0.25,0.25,0.35,0.35).
$$

定义**可接受剂量集**

$$
\mathcal A=\{x_j:\tilde\psi_j<p_T,\ j=1,\ldots,J\},
\tag{9.2}
$$

其中 $p_T$ 是预先设定的毒性概率截点。注意这里的 $p_T$ 是“可接受性”的阈值，不是后面 9.3/9.4 阶段 II 的决策截点（虽然符号相同，含义要按上下文区分）。

**起始时所有剂量都应在 $\mathcal A$ 内**。原书通过选择 $\zeta,\xi$ 保证这一点：

$$
\mathcal B(\overline\pi_T;\zeta,\xi)=1-p_T+\delta,
$$

其中 $\delta$ 是一个小正数（例如 0.05）。这条约束只给一个方程，无法唯一确定两个超参数，因此再加一条约束，例如 $\zeta+\xi=1$，解出 $\zeta,\xi$。直观上，这意味着**在没有任何数据时，模型对“该剂量安全”的先验概率略高于 $1-p_T$**，避免试验一开始就把所有剂量判为不可接受。

> **教学补充**：PAVA 的“加权平均”权重原书只在例子中取了等权 1，没有给出实际设计中的通用权重。实际实现可以按样本量 $n_j$、后验方差或预先指定的固定权重加权；不同权重会改变小样本下的估计。本讲的手算演示使用等权，并在交互图里明确标注“等权 PAVA”。这是原书未说明的一处实现细节（见问题 92）。

```html
<div class="viz" data-viz id="viz-09-pava">
  <div class="viz-head">
    <p class="viz-title">教程图 9-A（重画原书 PAVA 手算例）　相邻违例合并</p>
    <p class="viz-sub">五个剂量的初始后验超限概率为 $(0.1,0.3,0.2,0.4,0.3)$，权重都取 1。逐步点击，观察违例对被加权平均替换，直到序列单调。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:340px">
        <label>PAVA 步骤</label>
        <div style="display:flex;gap:8px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-pava="0">初始</button>
          <button class="btn" data-pava="1">第 1 次合并</button>
          <button class="btn" data-pava="2">第 2 次合并</button>
          <button class="btn" data-pava="3">最终</button>
        </div>
      </div>
    </div>
    <div id="fig-09-pava" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-09-pava"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>当前估计</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>被合并的违例对</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-09-pava");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-09-pava");
    var steps = [
      { vals: [0.10, 0.30, 0.20, 0.40, 0.30], pair: [1, 2], label: "初始：第 2、3 个剂量违例" },
      { vals: [0.10, 0.25, 0.25, 0.40, 0.30], pair: [3, 4], label: "第 1 次合并后：第 4、5 个剂量违例" },
      { vals: [0.10, 0.25, 0.25, 0.35, 0.35], pair: null, label: "第 2 次合并后：序列已单调" },
      { vals: [0.10, 0.25, 0.25, 0.35, 0.35], pair: null, label: "最终保序估计" }
    ];
    var step = 0;
    function draw() {
      var d = steps[step];
      var chart = new Chart(host, {
        height: 300, xDomain: [0.4, 5.6], yDomain: [0, 0.46],
        xTickValues: [1,2,3,4,5], yTicks: 5,
        xLabel: "剂量水平", yLabel: "后验超限概率 ψ",
        xFormat: function (v) { return String(v); },
        margin: { top: 16, right: 20, bottom: 44, left: 84 }
      }).setScales([0.4,5.6],[0,0.46]).axes();
      for (var i = 0; i < 5; i++) {
        var x = i + 1, v = d.vals[i];
        var hot = d.pair && (i === d.pair[0] || i === d.pair[1]);
        chart.rect(x - .32, 0, .64, v, {
          color: hot ? "var(--series-2)" : "var(--series-1)",
          opacity: hot ? .85 : .55,
          stroke: hot ? "var(--ink)" : "none",
          strokeWidth: hot ? 2 : 0,
          radius: 2
        });
        chart.text(chart.x(x), chart.y(v) - 10, v.toFixed(2), {
          anchor: "middle", size: 13, weight: 700, color: "var(--ink)"
        });
      }
      var monotone = true;
      for (var j = 1; j < 5; j++) if (d.vals[j] + 1e-9 < d.vals[j-1]) monotone = false;
      out.innerHTML = "<strong>" + d.label + "。</strong>当前序列 " +
        d.vals.map(function (v) { return v.toFixed(2); }).join(" → ") +
        "；单调？<strong>" + (monotone ? "是" : "否") + "</strong>。" +
        (d.pair ? "被合并的是第 " + (d.pair[0] + 1) + " 与第 " + (d.pair[1] + 1) +
          " 个剂量，等权平均为 " + ((d.vals[d.pair[0]] + d.vals[d.pair[1]]) / 2).toFixed(2) + "。" : "") +
        "<br><span class='muted'>本图只演示原书 p.181 的等权 PAVA 手算；不涉及实际试验数据。</span>";
    }
    var btns = document.getElementById("viz-09-pava").querySelectorAll("[data-pava]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        step = +b.getAttribute("data-pava");
        Array.prototype.forEach.call(btns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 9.2.2 双侧保序回归设计

若暂不考虑毒性，单看疗效，最直接的做法是假定一个参数化剂量–疗效模型：

$$
\operatorname{logit}(\pi_{E,j})=\alpha+\beta x_j+\gamma x_j^2,\qquad j=1,\ldots,J.
$$

二次项可以产生单峰（$\gamma<0$）或单调（$\gamma=0$）曲线。但参数模型对误设敏感：如果真实曲线是平台型而模型被迫用抛物线，峰值位置可能被拉偏。原书因此不展开这条路线（详见 Zang et al., 2014），转向更稳健的保序方法。

对单峰/平台曲线，目标是找到 $j^*$ 使

$$
\pi_{E,1}\le\cdots\le\pi_{E,j^*}\ge\cdots\ge\pi_{E,J}.
\tag{9.3}
$$

问题在于：**在找到 $j^*$ 之前，这个次序约束本身是未知的**，不能直接套用标准 PAVA（PAVA 要求事先知道单调方向）。双侧保序回归（Turner and Wollan, 1997）的做法是枚举 $j^*$ 的全部 $J$ 个可能位置：

- 对每个候选 $r=1,\ldots,J$，把数据分成两段；
- 左段 $1,\ldots,r$ 拟合**递增**保序回归；
- 右段 $r+1,\ldots,J$ 拟合**递减**保序回归；
- 两段都用 PAVA，得到该候选下的估计 $\{\tilde\pi_{E,j}^{(r)}\}$；
- 用平方误差和选择最优候选：

$$
r^*=\arg\min_{r\in\{1,\ldots,J\}}
\sum_{j=1}^{J}
\left(\tilde\pi_{E,j}^{(r)}-\frac{o_j}{n_j}\right)^2.
$$

最终估计为 $\{\tilde\pi_{E,j}\}=\{\tilde\pi_{E,j}^{(r^*)}\}$。

**为什么用平方误差和？** 它衡量保序投影与原始观测率的偏离；候选 $r$ 越接近真实众数，投影越能保留原始曲线的升降结构，误差越小。注意这是**拟合优度选择**，不是对 $r$ 的贝叶斯后验；原书没有给 $r$ 先验。

保序设计的完整算法：

1. 首批队列在最低剂量 $x_1$（或医生指定的起始剂量）治疗。
2. 确定可接受集 $\mathcal A$（按 9.2.1 的毒性规则）。
3. 在**已试验过**且属于 $\mathcal A$ 的剂量中，找 $\tilde\pi_{E,j}$ 最大的剂量 $j^*$；并列时取最低剂量。记当前剂量为 $j$，迄今试验过的最高剂量为 $j^h$。
   - (a) 若 $j^*>j$，递增到 $j+1$；
   - (b) 若 $j^*<j$，下调到 $j-1$；
   - (c) 若 $j^*=j=j^h$，且 $j+1\in\mathcal A$，递增到 $j+1$；
   - (d) 否则重复当前剂量 $j$。
4. 达到最大样本量 $N$ 后，在 $\mathcal A$ 内选 $\tilde\pi_{E,j}$ 最高者中的**最低**剂量作为 OBD。

**保序回归的局限**：它无法为**未试验过**的剂量估计 $\pi_{E,j}$，因为这些剂量上没有患者。于是当估计最高的剂量恰好是已试验过的最高剂量（$j^*=j=j^h$）时，无法判断曲线是否还会继续上升。算法第 3(c) 步因此规定：只要下一个更高剂量安全，就继续递增，主动探索曲线。这是“保序 + 强制探索”的混合，不是纯保序。

> **教学补充**：第 3(c) 步是原书设计最容易被忽略的一行。若删掉它，算法会在最高已试剂量处停滞，永远看不到更高剂量是否更好；若无条件递增，又可能越过平台进入毒性区。它用“$j+1\in\mathcal A$”把探索限制在安全侧。

### 9.2.3 局部 logistic 回归设计

第二种方法不问“全局曲线是什么形状”，只问“当前剂量附近的斜率是正还是负”。当曲线单峰或平台时，找 OBD 本质上是找众数；在众数左侧斜率为正，右侧斜率为负。因此可以用**局部梯度**指导升降。

设从当前剂量 $j$ 及其之前 $l-1$ 个剂量收集的局部数据为

$$
\mathcal D(j)=\{(o_{j'},n_{j'}):j'=j-l+1,\ldots,j\},
$$

基于它拟合局部线性 logistic 模型

$$
\operatorname{logit}(\pi_{E,j'})=\alpha+\beta x_{j'},\qquad
j'=j-l+1,\ldots,j,
$$

其中 $2\le l\le j$。原书推荐 $l=2$：模拟显示增大 $l$ 的运行特性相近甚至更差（Zang et al., 2014）。

**只用两个剂量，参数估计可靠吗？** 对剂量探索而言，目标不是精确估计 $\alpha,\beta$，而是判断斜率的**符号**。只要 $\Pr(\beta>0\mid\mathcal D(j))$ 能正确识别局部趋势，升降决策就是合理的。两个相邻剂量、每剂量若干例，足以给出符号信息；精确幅度反而不重要。

先验按 Gelman et al. (2008) 的弱信息默认先验：

$$
\alpha\sim\mathrm{Cauchy}(0,10),\qquad
\beta\sim\mathrm{Cauchy}(0,2.5).
$$

给定 $\mathcal D(j)$，计算

$$
\Pr(\beta>0\mid\mathcal D(j)).
$$

设 $p_{E1}>p_{E2}$ 为预先设定的疗效截点：

- 若 $\Pr(\beta>0\mid\mathcal D(j))>p_{E1}$：曲线当前在上升，递增到 $j+1$（若 $j+1\in\mathcal A$）；
- 若 $\Pr(\beta>0\mid\mathcal D(j))<p_{E2}$：曲线在下降，下调到 $j-1$；
- 否则（$p_{E2}\le\Pr(\beta>0\mid\mathcal D(j))\le p_{E1}$）：重复当前剂量。

$p_{E1}$ 与 $p_{E2}$ 通过模拟校准；通常 $p_{E1}$ 比 $p_{E2}$ 大 10%–20%，形成“不确定就留在原地”的死区，避免在噪声中来回跳动。

局部 logistic 设计的算法：

1. 从最低的 $l$ 个剂量开始，每个剂量治疗一个队列；为更稳妥，也可用 3+3 规则依次分配。
2. 在当前剂量 $j$，依据毒性确定 $\mathcal A$。
3. 用 $\mathcal D(j)$ 计算 $\Pr(\beta>0\mid\mathcal D(j))$，按上面的 $p_{E1},p_{E2}$ 规则升/降/停留。
4. 达到 $N$ 后，对最终数据做**双侧保序回归**，选 $\tilde\pi_{E,j}$ 最高者中的最低剂量为 OBD。

**防振荡规则**：若剂量 $j$ 本身就是曲线最大值，算法可能在 $j$ 与 $j+1$ 之间来回。为避免这一点，在做任何递增之前，只要 $j+1$ 已经治疗过患者，就先检查

$$
\Pr(\beta>0\mid\mathcal D(j+1))<p_{E2}.
$$

若成立，说明 $j+1$ 处已在下降，$j$ 就是最大值点，于是重复当前剂量而不是递增。

```html
<div class="viz" data-viz id="viz-09-local">
  <div class="viz-head">
    <p class="viz-title">教程图 9-B（局部 logistic 决策）　两个剂量的斜率符号</p>
    <p class="viz-sub">当前剂量与前一个剂量各 3 例。拖动两格的疗效例数，观察 $\Pr(\beta&gt;0\mid\mathcal D)$ 如何决定升/降/停留。先验为 $\alpha\sim\mathrm{Cauchy}(0,10)$、$\beta\sim\mathrm{Cauchy}(0,2.5)$；后验用二维网格近似，不是 MCMC。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="o1-09">前一剂量疗效例数 <output id="o1-09-out">0</output>/3</label>
        <input type="range" id="o1-09" min="0" max="3" step="1" value="0">
      </div>
      <div class="ctl">
        <label for="o2-09">当前剂量疗效例数 <output id="o2-09-out">2</output>/3</label>
        <input type="range" id="o2-09" min="0" max="3" step="1" value="2">
      </div>
    </div>
    <div id="fig-09-local" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-09-local"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>观测疗效率</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>局部 logistic 后验均值拟合</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-09-local");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-09-local");
    var s1 = document.getElementById("o1-09");
    var s2 = document.getElementById("o2-09");
    var o1o = document.getElementById("o1-09-out");
    var o2o = document.getElementById("o2-09-out");
    if (!s1 || !s2) return;

    function logCauchy(x, scale) {
      return -Math.log(1 + (x / scale) * (x / scale));
    }
    function logistic(x) { return 1 / (1 + Math.exp(-x)); }
    function posterior(o1, o2) {
      var x1 = -0.5, x2 = 0.5, n = 3;
      var bs = [], as = [], lp = [], mx = -Infinity;
      for (var bi = -24; bi <= 24; bi++) {
        var b = bi * 0.25;
        for (var ai = -16; ai <= 16; ai++) {
          var a = ai * 0.5;
          var p1 = logistic(a + b * x1), p2 = logistic(a + b * x2);
          var ll = o1 * Math.log(p1) + (n - o1) * Math.log(1 - p1) +
                   o2 * Math.log(p2) + (n - o2) * Math.log(1 - p2);
          var lprior = logCauchy(a, 10) + logCauchy(b, 2.5);
          bs.push(b); as.push(a); lp.push(ll + lprior);
          if (ll + lprior > mx) mx = ll + lprior;
        }
      }
      var wsum = 0, bsum = 0, asum = 0, pos = 0;
      for (var i = 0; i < lp.length; i++) {
        var w = Math.exp(lp[i] - mx);
        wsum += w; bsum += w * bs[i]; asum += w * as[i];
        if (bs[i] > 0) pos += w;
      }
      return { p: pos / wsum, b: bsum / wsum, a: asum / wsum };
    }
    function draw() {
      var o1 = +s1.value, o2 = +s2.value;
      o1o.value = o1; o2o.value = o2;
      var post = posterior(o1, o2);
      var chart = new Chart(host, {
        height: 300, xDomain: [-1.15, 1.15], yDomain: [0, 1],
        xTickValues: [-0.5, 0, 0.5], yTicks: 5,
        xLabel: "标准化剂量（前一个 → 当前）", yLabel: "疗效概率",
        margin: { top: 18, right: 20, bottom: 44, left: 74 },
        xFormat: function (v) { return v.toFixed(1); }
      }).setScales([-1.15,1.15],[0,1]).axes();
      var pts = [[-0.5, o1 / 3], [0.5, o2 / 3]];
      chart.dots(pts, { color: "var(--series-1)", r: 7 });
      var line = [];
      for (var x = -1; x <= 1.001; x += 0.05) {
        line.push([x, logistic(post.a + post.b * x)]);
      }
      chart.line(line, { color: "var(--series-2)", width: 2 });
      chart.text(chart.x(-0.5), chart.y(0.94), "前 " + o1 + "/3", { anchor: "middle", size: 11 });
      chart.text(chart.x(0.5), chart.y(0.94), "当前 " + o2 + "/3", { anchor: "middle", size: 11 });
      var decision;
      if (post.p > 0.4) decision = "递增（后验概率 &gt; p<sub>E1</sub>=0.4）";
      else if (post.p < 0.3) decision = "下调（后验概率 &lt; p<sub>E2</sub>=0.3）";
      else decision = "重复当前剂量（落在 0.3–0.4 的死区）";
      out.innerHTML = "<strong>Pr(β&gt;0 | D) = " + post.p.toFixed(3) +
        "，后验均值 β = " + post.b.toFixed(2) + "。</strong>决策：" + decision +
        "。<br><span class='muted'>网格近似仅用于教学；原书用 MCMC/后验抽样。这里的 3 例/剂量与先验设置是教学构造，不是原书数据。</span>";
    }
    s1.addEventListener("input", draw);
    s2.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 9.2.4 运行特性：Table 9.1 与 Figure 9.1

模拟设置（原书 p.185）：

- 5 个剂量，试验从最低剂量开始；
- 毒性上限 $\overline\pi_T=0.3$，安全截点 $p_T=0.8$；
- 最大样本量 $N=30$，队列规模 3；
- 局部 logistic 设计的疗效截点 $p_{E1}=0.4$、$p_{E2}=0.3$，$l=2$；
- 对照设计：先用 3+3 找 MTD，再把剩余患者在 MTD 与 MTD 下一档之间随机分配。

四个情景见表 9.1 的“真实疗效/真实毒性”两行；Figure 9.1 把四条曲线画出来。实心符号是 OBD：

- 情景 1：疗效单峰，剂量 4 最高且毒性可接受，OBD=4；
- 情景 2：疗效在剂量 2 最高（0.8），但 MTD 在剂量 5；OBD=2；
- 情景 3：剂量 4 疗效最高（0.8）但毒性 0.5，OBD=3；
- 情景 4：疗效在剂量 4 进入平台（0.6），OBD=4。

```html
<div class="viz" data-viz id="viz-09-scenarios">
  <div class="viz-head">
    <p class="viz-title">教程图 9-C（重画原书 Figure 9.1）　四个情景的疗效与毒性曲线</p>
    <p class="viz-sub">实线圆点为真实疗效，虚线圆点为真实毒性；虚线水平线为 $\overline\pi_T=0.3$，竖线与空心大圈标出 OBD。数值来自 Table 9.1 的“True Efficacy / True Toxicity”两行，不是模拟输出。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:320px">
        <label>情景</label>
        <div style="display:flex;gap:8px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-sc09="1">情景 1</button>
          <button class="btn" data-sc09="2">情景 2</button>
          <button class="btn" data-sc09="3">情景 3</button>
          <button class="btn" data-sc09="4">情景 4</button>
        </div>
      </div>
    </div>
    <div id="fig-09-scenarios" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-09-scenarios"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>真实疗效</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>真实毒性</span>
      <span class="item">大圈 = OBD</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-09-scenarios");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-09-scenarios");
    var data = {
      1: { eff: [.20,.40,.60,.80,.55], tox: [.08,.12,.20,.30,.40], obd: 4 },
      2: { eff: [.60,.80,.50,.40,.20], tox: [.01,.05,.10,.15,.30], obd: 2 },
      3: { eff: [.20,.40,.60,.80,.55], tox: [.05,.10,.25,.50,.60], obd: 3 },
      4: { eff: [.10,.30,.45,.60,.60], tox: [.01,.03,.05,.10,.20], obd: 4 }
    };
    var sc = 1;
    function draw() {
      var d = data[sc];
      var chart = new Chart(host, {
        height: 330, xDomain: [0.7, 5.3], yDomain: [0, 1],
        xTickValues: [1,2,3,4,5], yTicks: 6,
        xLabel: "剂量水平", yLabel: "概率",
        xFormat: function (v) { return String(v); },
        margin: { top: 16, right: 20, bottom: 44, left: 72 }
      }).setScales([0.7,5.3],[0,1]).axes();
      chart.hline(0.3, { color: "var(--line-strong)", label: "π̄T = 0.3" });
      chart.line(d.eff.map(function (v, i) { return [i + 1, v]; }), { color: "var(--series-1)", width: 2 });
      chart.line(d.tox.map(function (v, i) { return [i + 1, v]; }), { color: "var(--series-2)", width: 2, dash: "6 4" });
      chart.dots(d.eff.map(function (v, i) { return [i + 1, v]; }), { color: "var(--series-1)", r: 4 });
      chart.dots(d.tox.map(function (v, i) { return [i + 1, v]; }), { color: "var(--series-2)", r: 4 });
      chart.vline(d.obd, { color: "var(--ink)", label: "OBD" });
      chart.dots([[d.obd, d.eff[d.obd - 1]]], { color: "var(--series-1)", r: 8 });
      var mx = Math.max.apply(null, d.eff);
      var maxDoses = [];
      for (var q = 0; q < 5; q++) if (Math.abs(d.eff[q] - mx) < 1e-9) maxDoses.push(q + 1);
      var maxTxt = maxDoses.length > 1
        ? "最高疗效在剂量 " + maxDoses.join("、") + " 并列，按最低剂量取 OBD"
        : (maxDoses[0] === d.obd
            ? "最高疗效剂量就是 OBD"
            : "最高疗效剂量是 " + maxDoses[0] + "，但它不是 OBD（毒性超过上限或应按平台取更低剂量）");
      out.innerHTML = "<strong>情景 " + sc + "：OBD = 剂量 " + d.obd + "</strong>；" +
        "疗效 " + d.eff[d.obd - 1].toFixed(2) + "，毒性 " + d.tox[d.obd - 1].toFixed(2) + "。" +
        maxTxt + "。" +
        "<br><span class='muted'>本图只重画原书 Table 9.1 的真实概率行；曲线连线为教程辅助，原书 Figure 9.1 也是连点成线。</span>";
    }
    var btns = document.getElementById("viz-09-scenarios").querySelectorAll("[data-sc09]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        sc = +b.getAttribute("data-sc09");
        Array.prototype.forEach.call(btns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**Table 9.1** 给出三种设计的剂量选中概率与各剂量治疗患者的平均百分比。OBD 选中率用粗体，OBD 区域用底纹。OBD 区域定义为“可接受集中疗效最高的两个剂量”；例如情景 1 的 OBD 区域是剂量 3 与 4。

<div class="table-wrap">
<table class="compact">
<caption>Table 9.1（原书）：3+3、保序与局部回归设计的剂量选中率（%）与患者分配（%）；粗体为 OBD，底纹为 OBD 区域</caption>
<thead>
<tr><th>情景 / 设计</th><th>剂量 1</th><th>剂量 2</th><th>剂量 3</th><th>剂量 4</th><th>剂量 5</th><th>% OBD 区域</th></tr>
</thead>
<tbody>
<tr><td colspan="7" style="background:var(--surface-2)"><strong>情景 1</strong>　OBD = 剂量 4；OBD 区域 = 剂量 3、4</td></tr>
<tr><td>真实疗效</td><td>.20</td><td>.40</td><td>.60</td><td><strong>.80</strong></td><td>.55</td><td>—</td></tr>
<tr><td>真实毒性</td><td>.08</td><td>.12</td><td>.20</td><td><strong>.30</strong></td><td>.40</td><td>—</td></tr>
<tr><td>3+3 选中率</td><td>22.8</td><td>27.4</td><td style="background:var(--surface-2)">27.0</td><td style="background:var(--surface-2)"><strong>21.6</strong></td><td>1.1</td><td>48.6</td></tr>
<tr><td>3+3 患者</td><td>32.4</td><td>26.1</td><td>21.8</td><td>13.8</td><td>5.9</td><td>—</td></tr>
<tr><td>保序选中率</td><td>12.5</td><td>15.8</td><td style="background:var(--surface-2)">23.4</td><td style="background:var(--surface-2)"><strong>45.6</strong></td><td>2.7</td><td>69.0</td></tr>
<tr><td>保序患者</td><td>21.0</td><td>22.0</td><td>21.0</td><td>26.3</td><td>9.7</td><td>—</td></tr>
<tr><td>局部回归选中率</td><td>6.8</td><td>10.0</td><td style="background:var(--surface-2)">24.9</td><td style="background:var(--surface-2)"><strong>54.4</strong></td><td>3.9</td><td>79.3</td></tr>
<tr><td>局部回归患者</td><td>16.7</td><td>19.3</td><td>20.3</td><td>28.0</td><td>15.7</td><td>—</td></tr>
<tr><td colspan="7" style="background:var(--surface-2)"><strong>情景 2</strong>　OBD = 剂量 2；OBD 区域 = 剂量 1、2</td></tr>
<tr><td>真实疗效</td><td>.60</td><td><strong>.80</strong></td><td>.50</td><td>.40</td><td>.20</td><td>—</td></tr>
<tr><td>真实毒性</td><td>.01</td><td><strong>.05</strong></td><td>.10</td><td>.15</td><td>.30</td><td>—</td></tr>
<tr><td>3+3 选中率</td><td style="background:var(--surface-2)">4.3</td><td style="background:var(--surface-2)"><strong>24.4</strong></td><td>25.9</td><td>40.0</td><td>5.4</td><td>28.7</td></tr>
<tr><td>3+3 患者</td><td>14.9</td><td>18.2</td><td>22.4</td><td>27.0</td><td>17.5</td><td>—</td></tr>
<tr><td>保序选中率</td><td style="background:var(--surface-2)">14.0</td><td style="background:var(--surface-2)"><strong>78.6</strong></td><td>5.4</td><td>2.0</td><td>0.0</td><td>92.6</td></tr>
<tr><td>保序患者</td><td>21.8</td><td>58.4</td><td>15.0</td><td>4.1</td><td>0.7</td><td>—</td></tr>
<tr><td>局部回归选中率</td><td style="background:var(--surface-2)">11.4</td><td style="background:var(--surface-2)"><strong>77.0</strong></td><td>9.1</td><td>2.5</td><td>0.0</td><td>88.4</td></tr>
<tr><td>局部回归患者</td><td>14.9</td><td>49.3</td><td>22.4</td><td>9.8</td><td>3.8</td><td>—</td></tr>
<tr><td colspan="7" style="background:var(--surface-2)"><strong>情景 3</strong>　OBD = 剂量 3；OBD 区域 = 剂量 2、3</td></tr>
<tr><td>真实疗效</td><td>.20</td><td>.40</td><td><strong>.60</strong></td><td>.80</td><td>.55</td><td>—</td></tr>
<tr><td>真实毒性</td><td>.05</td><td>.10</td><td><strong>.25</strong></td><td>.50</td><td>.60</td><td>—</td></tr>
<tr><td>3+3 选中率</td><td>18.8</td><td style="background:var(--surface-2)">41.7</td><td style="background:var(--surface-2)"><strong>30.4</strong></td><td>9.0</td><td>0.1</td><td>72.1</td></tr>
<tr><td>3+3 患者</td><td>30.5</td><td>33.9</td><td>25.3</td><td>8.9</td><td>1.4</td><td>—</td></tr>
<tr><td>保序选中率</td><td>12.4</td><td style="background:var(--surface-2)">25.4</td><td style="background:var(--surface-2)"><strong>49.5</strong></td><td>12.1</td><td>0.6</td><td>74.9</td></tr>
<tr><td>保序患者</td><td>20.7</td><td>25.0</td><td>27.7</td><td>19.3</td><td>7.7</td><td>—</td></tr>
<tr><td>局部回归选中率</td><td>5.8</td><td style="background:var(--surface-2)">21.4</td><td style="background:var(--surface-2)"><strong>50.0</strong></td><td>21.7</td><td>1.1</td><td>71.4</td></tr>
<tr><td>局部回归患者</td><td>15.3</td><td>23.3</td><td>29.7</td><td>21.0</td><td>10.7</td><td>—</td></tr>
<tr><td colspan="7" style="background:var(--surface-2)"><strong>情景 4</strong>　OBD = 剂量 4；OBD 区域 = 剂量 4、5</td></tr>
<tr><td>真实疗效</td><td>.10</td><td>.30</td><td>.45</td><td><strong>.60</strong></td><td>.60</td><td>—</td></tr>
<tr><td>真实毒性</td><td>.01</td><td>.03</td><td>.05</td><td><strong>.10</strong></td><td>.20</td><td>—</td></tr>
<tr><td>3+3 选中率</td><td>1.6</td><td>4.8</td><td>21.2</td><td style="background:var(--surface-2)"><strong>42.7</strong></td><td style="background:var(--surface-2)">29.7</td><td>72.4</td></tr>
<tr><td>3+3 患者</td><td>12.0</td><td>13.7</td><td>17.8</td><td>31.1</td><td>25.4</td><td>—</td></tr>
<tr><td>保序选中率</td><td>0.7</td><td>6.7</td><td>14.6</td><td style="background:var(--surface-2)"><strong>45.5</strong></td><td style="background:var(--surface-2)">32.5</td><td>78.0</td></tr>
<tr><td>保序患者</td><td>10.9</td><td>13.3</td><td>18.4</td><td>29.6</td><td>27.7</td><td>—</td></tr>
<tr><td>局部回归选中率</td><td>0.6</td><td>4.9</td><td>20.1</td><td style="background:var(--surface-2)"><strong>40.4</strong></td><td style="background:var(--surface-2)">34.0</td><td>74.4</td></tr>
<tr><td>局部回归患者</td><td>10.5</td><td>11.6</td><td>14.0</td><td>23.5</td><td>40.4</td><td>—</td></tr>
</tbody>
</table>
</div>

**表内算术检查**（R 复算，见后文）：三个设计的选中率之和基本为 100（3+3 情景 1 为 99.9，系四舍五入），患者百分比之和应为 100（个别为 99.9–100.4，也是四舍五入）。OBD 区域列恰好等于对应两个剂量的选中率之和；例如情景 1 的 48.6=27.0+21.6，69.0=23.4+45.6，79.3=24.9+54.4。这说明 OBD 区域列不是独立模拟，而是表内两格相加。

```html
<div class="viz" data-viz id="viz-09-t91">
  <div class="viz-head">
    <p class="viz-title">教程图 9-D（重画原书 Table 9.1）　三种设计的剂量选中率</p>
    <p class="viz-sub">切换情景与设计，柱高为剂量选中率；底纹是原书的 OBD 区域（可接受集中疗效最高的两个剂量），橙柱为 OBD。数值逐格来自 Table 9.1，不是重新模拟。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:300px">
        <label>情景</label>
        <div style="display:flex;gap:8px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-t91sc="1">情景 1</button>
          <button class="btn" data-t91sc="2">情景 2</button>
          <button class="btn" data-t91sc="3">情景 3</button>
          <button class="btn" data-t91sc="4">情景 4</button>
        </div>
      </div>
      <div class="ctl" style="min-width:260px">
        <label>设计</label>
        <div style="display:flex;gap:8px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-t91d="3+3">3+3</button>
          <button class="btn" data-t91d="iso">保序</button>
          <button class="btn" data-t91d="local">局部回归</button>
        </div>
      </div>
    </div>
    <div id="fig-09-t91" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-09-t91"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>选中率</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>OBD</span>
      <span class="item"><span class="swatch" style="background:var(--surface-3)"></span>OBD 区域</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-09-t91");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-09-t91");
    var data = {
      1: { eff: [.20,.40,.60,.80,.55], tox: [.08,.12,.20,.30,.40], obd: 4, region: [3,4],
        designs: {
          "3+3": { sel: [22.8,27.4,27.0,21.6,1.1], pat: [32.4,26.1,21.8,13.8,5.9], rs: 48.6 },
          iso: { sel: [12.5,15.8,23.4,45.6,2.7], pat: [21.0,22.0,21.0,26.3,9.7], rs: 69.0 },
          local: { sel: [6.8,10.0,24.9,54.4,3.9], pat: [16.7,19.3,20.3,28.0,15.7], rs: 79.3 }
        }},
      2: { eff: [.60,.80,.50,.40,.20], tox: [.01,.05,.10,.15,.30], obd: 2, region: [1,2],
        designs: {
          "3+3": { sel: [4.3,24.4,25.9,40.0,5.4], pat: [14.9,18.2,22.4,27.0,17.5], rs: 28.7 },
          iso: { sel: [14.0,78.6,5.4,2.0,0.0], pat: [21.8,58.4,15.0,4.1,0.7], rs: 92.6 },
          local: { sel: [11.4,77.0,9.1,2.5,0.0], pat: [14.9,49.3,22.4,9.8,3.8], rs: 88.4 }
        }},
      3: { eff: [.20,.40,.60,.80,.55], tox: [.05,.10,.25,.50,.60], obd: 3, region: [2,3],
        designs: {
          "3+3": { sel: [18.8,41.7,30.4,9.0,0.1], pat: [30.5,33.9,25.3,8.9,1.4], rs: 72.1 },
          iso: { sel: [12.4,25.4,49.5,12.1,0.6], pat: [20.7,25.0,27.7,19.3,7.7], rs: 74.9 },
          local: { sel: [5.8,21.4,50.0,21.7,1.1], pat: [15.3,23.3,29.7,21.0,10.7], rs: 71.4 }
        }},
      4: { eff: [.10,.30,.45,.60,.60], tox: [.01,.03,.05,.10,.20], obd: 4, region: [4,5],
        designs: {
          "3+3": { sel: [1.6,4.8,21.2,42.7,29.7], pat: [12.0,13.7,17.8,31.1,25.4], rs: 72.4 },
          iso: { sel: [0.7,6.7,14.6,45.5,32.5], pat: [10.9,13.3,18.4,29.6,27.7], rs: 78.0 },
          local: { sel: [0.6,4.9,20.1,40.4,34.0], pat: [10.5,11.6,14.0,23.5,40.4], rs: 74.4 }
        }}
    };
    var sc = 1, dn = "3+3";
    function draw() {
      var d = data[sc], z = d.designs[dn];
      var chart = new Chart(host, {
        height: 330, xDomain: [0.4, 5.6], yDomain: [0, 100],
        xTickValues: [1,2,3,4,5], yTicks: 5,
        xLabel: "剂量水平", yLabel: "选中率（%）",
        xFormat: function (v) { return String(v); },
        margin: { top: 16, right: 20, bottom: 44, left: 76 }
      }).setScales([0.4,5.6],[0,100]).axes();
      for (var i = 0; i < 5; i++) {
        if (d.region.indexOf(i + 1) >= 0) {
          chart.rect(i + 1 - .38, 0, .76, 100, {
            color: "var(--surface-3)", opacity: .55, radius: 3
          });
        }
        chart.rect(i + 1 - .28, 0, .56, z.sel[i], {
          color: i + 1 === d.obd ? "var(--series-2)" : "var(--series-1)",
          opacity: .9, radius: 3
        });
        chart.text(chart.x(i + 1), chart.y(z.sel[i]) - 9, z.sel[i].toFixed(1), {
          anchor: "middle", size: 12, weight: 700, color: "var(--ink)"
        });
      }
      var obdSel = z.sel[d.obd - 1], regionSel = z.sel[d.region[0] - 1] + z.sel[d.region[1] - 1];
      out.innerHTML = "<strong>情景 " + sc + " · " + dn + "</strong>：OBD 选中率 " +
        obdSel.toFixed(1) + "%，OBD 区域选中率 " +
        regionSel.toFixed(1) + "%。" +
        "患者分配：x1 " + z.pat[0].toFixed(1) + "%，x2 " + z.pat[1].toFixed(1) +
        "%，x3 " + z.pat[2].toFixed(1) + "%，x4 " + z.pat[3].toFixed(1) +
        "%，x5 " + z.pat[4].toFixed(1) + "%。" +
        "<br><span class='muted'>柱高只画 Table 9.1 的选中率；OBD 区域底纹按原书定义，不额外模拟。</span>";
    }
    var scBtns = document.getElementById("viz-09-t91").querySelectorAll("[data-t91sc]");
    Array.prototype.forEach.call(scBtns, function (b) {
      b.addEventListener("click", function () {
        sc = +b.getAttribute("data-t91sc");
        Array.prototype.forEach.call(scBtns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    var dBtns = document.getElementById("viz-09-t91").querySelectorAll("[data-t91d]");
    Array.prototype.forEach.call(dBtns, function (b) {
      b.addEventListener("click", function () {
        dn = b.getAttribute("data-t91d");
        Array.prototype.forEach.call(dBtns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**四个情景的读法**（原书 p.186 的叙述，配合 Table 9.1）：

- **情景 1**：3+3 的 OBD 正确选中率只有 21.6%，保序 45.6%，局部回归 54.4%。局部回归的患者分配也最集中在 OBD（28.0%）。但要注意：局部回归把 15.7% 的患者分到剂量 5（毒性 0.4），高于 3+3 的 5.9%——探索更激进，代价是更多患者暴露于高毒剂量。
- **情景 2**：OBD 在剂量 2，而 MTD 在剂量 5。3+3 有 40.0% 的概率错误地选剂量 4 为 OBD，只有 24.4% 选对剂量 2。保序 78.6%、局部回归 77.0% 选对。这是“3+3 只盯毒性、默认疗效随剂量上升”的最直接反例。
- **情景 3**：剂量 4 疗效最高（0.8）但毒性 0.5，OBD 是剂量 3。3+3 的 OBD 选中率 30.4%，保序 49.5%，局部回归 50.0%，约高 20 个百分点。3+3 仍有 9.0% 选中毒性 0.5 的剂量 4；局部回归 21.7% 选剂量 4，说明局部探索也会犯错。
- **情景 4**：疗效在剂量 4 进入平台（0.6，剂量 5 也是 0.6），OBD 取较低剂量 4。三种设计表现接近（42.7%、45.5%、40.4%），OBD 区域选中率 72.4%、78.0%、74.4%。平台期上“选 4 还是 5”本身难分，区域指标比单点 OBD 更有意义。

> **教学补充**：Table 9.1 的“患者（%）”是每个剂量上的平均治疗患者比例，不是“正确分配到 OBD 的比例”。局部回归在情景 1 的 OBD 患者比例最高，但同时在高毒剂量 5 上分配更多；评估设计不能只看 OBD 选中率，还要看安全性暴露。原书没有报告严重毒性发生率，这是读表时的一个空白。

### 9.2.5 小结：单药 MTA 的设计选择

- 若毒性确实很低、只需安全监测：Beta–二项 + PAVA 构造 $\mathcal A$，疗效侧用双侧保序或局部 logistic。
- 若曲线接近单峰且样本量允许：双侧保序更“全局”，但受限于未试验剂量；局部 logistic 更“局部”，探索更激进。
- 两者都不是“证明 OBD”的自动机；它们是在小样本、稀疏数据下把剂量往合理方向推的规则。选中率 50%–80% 已经是不错的运行特性，不应期待 100%。

---

## 9.3 靶向药物与细胞毒性药物的联合

### 9.3.1 伊马替尼 + 紫杉醇：一个“3+3 会选错”的真实案例

Pishvaian et al. (2012) 报道了一项伊马替尼联合紫杉醇的 Ⅰ 期试验，对象是标准治疗失败的晚期实体瘤患者。伊马替尼是 BCR-Abl 酪氨酸激酶抑制剂，用于 CML 等；紫杉醇是传统细胞毒化疗药。试验研究伊马替尼 4 个剂量（300、400、600、800 mg）与紫杉醇 3 个剂量（60、80、100 mg/m²），共 $4\times3=12$ 个组合。

但试验用传统 3+3，只选择性地研究了 6 个组合：

$$
(60,300),\ (60,400),\ (80,400),\ (80,600),\ (100,600),\ (100,800),
$$

其中括号内为（紫杉醇 mg/m²，伊马替尼 mg）。原方案每日口服伊马替尼 + 每周紫杉醇，前两个组合后毒性过多，方案修改为较低强度的间歇给药；修正后实际只用了 5 个组合。评估窗 $T=13$ 周。

这个案例的教训：

1. **12 个组合只看了 6 个**，可能完全错过最优组合；
2. 3+3 只盯毒性，隐含假定疗效随剂量上升，而伊马替尼在 400–600 mg 已进入平台；
3. 3+3 最终会选 (100,800)，但文献表明 600 mg 已足够，800 mg 可能只是增加毒性而不增加疗效。

### 9.3.2 毒性模型与“有效剂量”

考虑 A 药（细胞毒）$J$ 个剂量 $d_{1,1}<\cdots<d_{1,J}$，B 药（MTA）$L$ 个剂量 $d_{2,1}<\cdots<d_{2,L}$。记

$$
\pi_T(d_{1,j},d_{2,l})=\Pr(Y_T=1\mid d_{1,j},d_{2,l}).
$$

毒性模型为

$$
\operatorname{logit}\{\pi_T(d_{1,j},d_{2,l})\}
=\beta_0+\beta_1 x_{1,j}+\beta_2 x_{2,l},
\tag{9.4}
$$

其中 $\beta_0,\beta_1,\beta_2$ 未知，$(x_{1,j},x_{2,l})$ 是由单药毒性先验估计赋予的**有效剂量/标准化剂量**，不是原始 mg。要求 $\beta_1>0,\beta_2>0$，使 $\pi_T$ 随两药剂量递增。

**为什么没有交互项 $\beta_3x_{1,j}x_{2,l}$？** 可靠估计 $\beta_3$ 需要比早期试验大得多的样本量。剂量探索不要求全局拟合整个毒性曲面，只要求在当前剂量附近有可用的局部拟合；模型全局可能错，但局部趋势对升降决策足够。数值研究也表明加入交互项没有改善运行特性（Wang and Ivanova, 2005; Braun and Wang, 2010）。

**有效剂量的构造**：在模型 (9.4) 中令 B 药剂量为 0，得 A 药单药毒性模型

$$
\operatorname{logit}\{\pi_T(d_{1,j},0)\}=\beta_0+\beta_1x_{1,j},
$$

令 A 药为 0，得 B 药单药模型

$$
\operatorname{logit}\{\pi_T(0,d_{2,l})\}=\beta_0+\beta_2x_{2,l}.
$$

于是给定单药毒性先验估计 $\hat\pi_T(d_{1,j},0)$、$\hat\pi_T(0,d_{2,l})$，以及 $\beta_0,\beta_1,\beta_2$ 的先验均值 $\hat\beta_0,\hat\beta_1,\hat\beta_2$，反解得

$$
x_{1,j}=\frac{\operatorname{logit}\{\hat\pi_T(d_{1,j},0)\}-\hat\beta_0}{\hat\beta_1},
\qquad
x_{2,l}=\frac{\operatorname{logit}\{\hat\pi_T(0,d_{2,l})\}-\hat\beta_0}{\hat\beta_2}.
$$

**直觉**：有效剂量把“A 药 300 mg 的单药毒性 20%”翻译成模型坐标中的一个点；联合试验的剂量对因此落在同一张 logit 曲面上，而不是每个组合各有一个自由参数。这样单药历史数据就被借用到联合试验里。

先验设定：$\beta_0\sim N(0,100)$（模糊正态），$\beta_1,\beta_2\stackrel{iid}{\sim}\mathrm{Exp}(1)$（Chevret, 1993）。指数先验保证斜率正，且尾部较厚。

### 9.3.3 疗效的时间–事件模型与平台参数

**延迟疗效问题**：毒性通常很快可观测，疗效可能需要数月。若把疗效当二元结局，新患者入组时，前面患者的疗效可能尚未评价，无法用于自适应分配。第 5 讲的缺失数据方法可以处理；另一种办法是把疗效建成**时间–事件**结局，把随访时间信息也用上。

设 $t_E$ 为至疗效时间。早期试验通常在治疗后随访固定窗口 $T$（如 3 个月）：若 $t_E\le T$ 判为应答，否则非应答；概念上可把未应答者的 $t_E$ 视为 $\infty$。

联合试验的特殊之处：疗效对细胞毒药 A 预期单调递增，对 MTA B 不一定。设 $\lambda_{jl}(t_E)$ 为组合 $(d_{1,j},d_{2,l})$ 的风险函数，用带平台参数 $\tau$ 的比例风险模型：

$$
\lambda_{jl}(t_E)
=
\lambda_0(t_E)\exp\left[
\gamma_1\tilde x_{1,j}
+\gamma_2\{\tilde x_{2,l}I(l<\tau)+\tilde x_{2,\tau}I(l\ge\tau)\}
\right],
$$

其中 $\lambda_0(t_E)$ 为基线风险，$(\tilde x_{1,j},\tilde x_{2,l})$ 是疗效侧的有效剂量；$\gamma_1>0,\gamma_2>0$，使疗效随 A 药剂量单调递增，并在 B 药达到平台前随 B 药递增。

**平台参数 $\tau$** 是 $1,\ldots,L$ 中的整数，表示 B 药疗效不再随剂量增加的剂量水平：

- 当 $l<\tau$：$I(l<\tau)=1,I(l\ge\tau)=0$，协变量效应为 $\gamma_2\tilde x_{2,l}$，随 B 药剂量递增；
- 当 $l\ge\tau$：$I(l<\tau)=0,I(l\ge\tau)=1$，协变量效应固定为 $\gamma_2\tilde x_{2,\tau}$，进入平台；
- 取 $\tau=L$ 时，$l<L$ 的剂量用 $\tilde x_{2,l}$，$l=L$ 用 $\tilde x_{2,L}$（因为 $l\ge\tau$）；两支公式在 $l=L=\tau$ 处都给出 $\gamma_2\tilde x_{2,L}$，整个序列仍随剂量递增，因此模型可容纳单调疗效。

严格说，在 $l=\tau$ 处两支公式都给出 $\gamma_2\tilde x_{2,\tau}$，连续；平台从 $\tau$ 开始。原书用平坦线近似“某剂量后疗效不再显著变化”，并指出早期试验样本量小，检出平台后微小变化的效能很低。

假定指数基线 $\lambda_0(t_E)=\lambda_0$（常数），生存函数为

$$
S_{jl}(t_E)
=
\exp\left[-\lambda_0 t_E
\exp\{\gamma_1\tilde x_{1,j}
+\gamma_2(\tilde x_{2,l}I(l<\tau)+\tilde x_{2,\tau}I(l\ge\tau))\}
\right].
$$

疗效概率为

$$
\pi_E(d_{1,j},d_{2,l})
=\Pr(t_E\le T\mid d_{1,j},d_{2,l})
=1-S_{jl}(T).
\tag{9.5}
$$

**疗效侧有效剂量**：令 $d_{1,j}=0$ 或 $d_{2,l}=0$，并取 $\hat\tau=L$，由 (9.5) 反解：

$$
\tilde x_{1,j}
=
\frac{\log\left[-\log\{1-\hat\pi_E(d_{1,j},0)\}/(\hat\lambda_0T)\right]}{\hat\gamma_1},
\qquad
\tilde x_{2,l}
=
\frac{\log\left[-\log\{1-\hat\pi_E(0,d_{2,l})\}/(\hat\lambda_0T)\right]}{\hat\gamma_2}.
$$

推导：$1-\pi_E=S(T)=\exp[-\lambda_0T e^{\gamma x}]$，取两次对数即得。这里 $\hat\lambda_0,\hat\gamma_1,\hat\gamma_2$ 是先验估计。

先验设定：

- $\lambda_0\sim\mathrm{Exp}(0.01)$（模糊）；
- $\gamma_1,\gamma_2\sim\mathrm{Exp}(0.1)$（模糊，且保证正）；
- $\tau$ 服从多项分布，概率向量 $\varrho=(\varrho_1,\ldots,\varrho_L)$，$\varrho_l$ 是“平台在 B 药第 $l$ 个剂量”的先验概率。

**关于 $\tau$ 的先验**：若有药代/药效数据知道饱和剂量，可用 $\varrho$ 反映各剂量成为平台点的可能性。若没有可靠信息，原书建议用**递增**序列 $\varrho_1<\cdots<\varrho_L$，而不是平坦先验。模拟经验是：平坦先验常因数据稀疏而把剂量选择留在低剂量；递增先验鼓励算法探索 B 药更高剂量、主动学习曲线形状，从而提高 ODC 选中率。原书模拟取

$$
\varrho=(0.14,0.20,0.28,0.39).
$$

> **教学补充**：这四个数之和是 1.01，不是 1.00（见问题 95）。作为多项分布概率，应重新归一化为 $(0.14,0.20,0.28,0.39)/1.01$，或理解为四舍五入后的近似。数值差异很小，但写代码时应显式归一化，避免 `rmultinom` 报错或概率解释不清。

### 9.3.4 两阶段剂量探索

用 $(j,l)$ 简记 $(d_{1,j},d_{2,l})$。设计分两阶段。

#### 阶段 I：区域递增（run-in）

阶段 I 用类似 Huang et al. (2007) 的规则：把 $J\times L$ 剂量组合矩阵沿对角线划分成若干“区域”（Figure 9.2），在各区域之间做 3+3 型递增。目标是收集初步数据，便于阶段 II 拟合模型。

- 从最低区域、即最低组合 $(1,1)$ 开始，首个 3 例队列治疗；
- 若某剂量对在 3 或 6 例中有 $>1$ 例毒性，则该剂量“关闭”，并且所有更高剂量 $(j',l')$（$j'\ge j$ 且 $l'\ge l$）都关闭，在启动阶段不得用于后续患者；
- 关闭的剂量对若后续累积数据显示安全，可以重新开放；
- 跨区域递增类似 3+3：0/3 毒性递增；3/3 毒性关闭；1/3 毒性再治 3 例，若 6 例中 0 或 1 例毒性则递增，否则关闭；
- 递增到更高区域时，若该区域有多个未关闭组合，则**同时**把患者分配到每个组合。

```html
<div class="viz" data-viz id="viz-09-zones">
  <div class="viz-head">
    <p class="viz-title">教程图 9-E（重画原书 Figure 9.2）　阶段 I 的区域划分</p>
    <p class="viz-sub">4×4 剂量对矩阵按反对角线 $j+l=\text{常数}$ 划分为 7 个区域。拖动滑块观察区域顺序与每区包含的组合；这是示意图，不是模拟的患者路径。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:300px">
        <label for="z09">当前区域 <output id="z09-out">1</output>/7</label>
        <input type="range" id="z09" min="1" max="7" step="1" value="1">
      </div>
    </div>
    <div id="fig-09-zones" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-09-zones"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>当前区域</span>
      <span class="item"><span class="swatch" style="background:var(--series-3);opacity:.35"></span>已经过区域</span>
      <span class="item">数字 = 区域号</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-09-zones");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-09-zones");
    var slider = document.getElementById("z09");
    var zout = document.getElementById("z09-out");
    if (!slider) return;
    function zoneOf(j, l) { return j + l - 1; }
    function draw() {
      var z = +slider.value;
      zout.value = z;
      var chart = new Chart(host, {
        height: 360, xDomain: [0.4, 4.6], yDomain: [0.4, 4.6],
        xTickValues: [1,2,3,4], yTickValues: [1,2,3,4],
        xLabel: "A 药剂量水平", yLabel: "B 药剂量水平",
        xFormat: function (v) { return String(v); },
        margin: { top: 16, right: 20, bottom: 50, left: 84 }
      }).setScales([0.4,4.6],[0.4,4.6]).axes();
      var cells = [];
      for (var j = 1; j <= 4; j++) for (var l = 1; l <= 4; l++) {
        var zz = zoneOf(j, l);
        var col = zz === z ? "var(--series-1)" : (zz < z ? "var(--series-3)" : "var(--surface-2)");
        var op = zz === z ? .9 : (zz < z ? .35 : .8);
        chart.rect(j - .42, l - .42, .84, .84, { color: col, opacity: op, radius: 3, stroke: "var(--line)", strokeWidth: 1 });
        chart.text(chart.x(j), chart.y(l), String(zz), {
          anchor: "middle", size: 18, weight: 700,
          color: zz === z ? "var(--ink)" : "var(--ink-2)"
        });
        if (zz === z) cells.push("(" + j + "," + l + ")");
      }
      out.innerHTML = "<strong>区域 " + z + "：</strong>" + cells.join("、") +
        "。区域号按 $j+l-1$ 递增；同一区域内的组合在阶段 I 可同时分配患者。" +
        "到达某个所有剂量都被关闭的区域时，启动阶段停止。" +
        "<br><span class='muted'>本图重画原书 Figure 9.2 的划分逻辑；4×4 只是示例，原书 9.3 节实际矩阵为 3×4。</span>";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (function () { var h = document.getElementById("viz-09-zones"); if (h) (window.__viz = window.__viz || []).push(init); })();
})();
</script>
```

> 注意：上图按 4×4 示例画 7 个区域。9.3 节真实试验是 3×4（A 药 3 档、B 药 4 档），区域划分原则相同，但区域数不是 7。原书 Figure 9.2 用 4×4 说明一般规则；不要把 7 当成 3×4 的区域数。

#### 阶段 II：模型基剂量探索

记 $\overline\pi_T$ 为毒性上限，$\underline\pi_E$ 为疗效下限，$N$ 为总样本量，$n$ 为已治疗患者数。组合 $(j,l)$ **可接受**当且仅当

$$
\Pr(\pi_T(d_{1,j},d_{2,l})<\overline\pi_T)>p_T
\tag{9.6}
$$

且

$$
\Pr(\pi_E(d_{1,j},d_{2,l})>\underline\pi_E)
\ge p_E\,I(n\ge N/2),
\tag{9.7}
$$

其中 $p_T,p_E$ 是概率截点。疗效条件 (9.7) 在**一半患者入组后**才生效，由 $I(n\ge N/2)$ 控制。过早引入疗效条件会把大量可接受剂量误判为不可接受，导致试验提前终止；原因是疗效结局不能立即观测、疗效模型也更复杂，可靠评估需要更多数据。

记 $(j,l)$ 为当前剂量，$\mathcal Z_n$ 为此前已治疗过患者的组合集合，

$$
\mathcal B=\{(j',l'):j'\le j+1,\ l'\le l+1,\ (j',l')\ne(j+1,l+1)\}
$$

为“不比当前剂量对高两个水平”的组合集合。

算法：启动阶段结束后，把下一队列分配到 $\mathcal Z_n\cup\mathcal B$ 中**可接受且估计疗效最高**的组合。若有多个最优（例如 MTA 剂量侧已进入平台），选 MTA 剂量最低者。任何时刻若所有组合都不可接受，终止试验。试验结束时，选可接受组合中估计疗效最高、估计毒性最低者为 ODC。

> **原书符号不一致（问题 90）**：式 (9.6) 写的是 $\Pr(\pi_T<\overline\pi_T)>p_T$（“低于上限”的后验概率大于 $p_T$）；而 9.4 节阶段 I 的 (9.10) 与阶段 II 的安全条件写成 $\Pr(\pi_T>\overline\pi_T\mid\mathcal D)<p_T$（“超过上限”的后验概率小于 $p_T$）。当 $p_T=0.6$ 时，这两者**不等价**：前者要求 $\Pr(\pi_T<\overline\pi_T)>0.6$，后者只要求 $\Pr(\pi_T>\overline\pi_T)<0.6$，即 $\Pr(\pi_T<\overline\pi_T)>0.4$。本讲按上下文分别标注，不把两者当成同一个式子。若统一成“超限概率”写法，(9.6) 应改为 $\Pr(\pi_T>\overline\pi_T)\le 1-p_T$ 或直接用 9.4 节的 `< p_T` 约定。

#### 模拟与案例结果

模拟设置：A 药 3 档、B 药 4 档，共 12 组合；最大样本量 75，队列 3；$\overline\pi_T=0.30$，$\underline\pi_E=0.20$。单药毒性先验：A 药 $(0.2,0.3,0.4)$，B 药 $(0.12,0.2,0.3,0.4)$；单药疗效先验：A 药 $(0.3,0.4,0.5)$，B 药 $(0.3,0.4,0.5,0.59)$。

**Table 9.2** 给出三个情景的真实毒性与疗效。表的结构是：每个情景上半区为毒性（A 药 1–3 列），下半区为疗效；行为 B 药 4、3、2、1（从上到下递减）。粗体为目标 ODC，阴影为 MTA 的疗效平台。

<div class="table-wrap">
<table class="compact">
<caption>Table 9.2（原书）：细胞毒药 A + MTA B 的三个毒性与疗效情景；粗体为 ODC，阴影为 MTA 疗效平台</caption>
<thead>
<tr><th rowspan="2">B 药剂量</th><th colspan="3">A 药毒性概率</th><th colspan="3">A 药疗效概率</th></tr>
<tr><th>A=1</th><th>A=2</th><th>A=3</th><th>A=1</th><th>A=2</th><th>A=3</th></tr>
</thead>
<tbody>
<tr><td colspan="7" style="background:var(--surface-2)"><strong>情景 1</strong>　ODC = (A3,B1)</td></tr>
<tr><td>B=4</td><td>.45</td><td>.50</td><td>.65</td><td style="background:var(--surface-2)">.27</td><td style="background:var(--surface-2)">.42</td><td style="background:var(--surface-2)">.56</td></tr>
<tr><td>B=3</td><td>.30</td><td>.45</td><td>.55</td><td style="background:var(--surface-2)">.26</td><td style="background:var(--surface-2)">.41</td><td style="background:var(--surface-2)">.56</td></tr>
<tr><td>B=2</td><td>.15</td><td>.30</td><td>.45</td><td style="background:var(--surface-2)">.25</td><td style="background:var(--surface-2)">.41</td><td style="background:var(--surface-2)">.55</td></tr>
<tr><td>B=1</td><td>.10</td><td>.15</td><td><strong>.30</strong></td><td style="background:var(--surface-2)">.25</td><td style="background:var(--surface-2)">.40</td><td style="background:var(--surface-2)"><strong>.55</strong></td></tr>
<tr><td colspan="7" style="background:var(--surface-2)"><strong>情景 2</strong>　ODC = (A3,B3)</td></tr>
<tr><td>B=4</td><td>.10</td><td>.15</td><td>.30</td><td style="background:var(--surface-2)">.32</td><td style="background:var(--surface-2)">.46</td><td style="background:var(--surface-2)">.61</td></tr>
<tr><td>B=3</td><td>.08</td><td>.10</td><td><strong>.15</strong></td><td style="background:var(--surface-2)">.30</td><td style="background:var(--surface-2)">.45</td><td style="background:var(--surface-2)"><strong>.60</strong></td></tr>
<tr><td>B=2</td><td>.04</td><td>.05</td><td>.10</td><td>.20</td><td>.30</td><td>.40</td></tr>
<tr><td>B=1</td><td>.01</td><td>.03</td><td>.07</td><td>.05</td><td>.10</td><td>.20</td></tr>
<tr><td colspan="7" style="background:var(--surface-2)"><strong>情景 3</strong>　ODC = (A3,B4)</td></tr>
<tr><td>B=4</td><td>.10</td><td>.15</td><td><strong>.30</strong></td><td>.40</td><td>.55</td><td><strong>.70</strong></td></tr>
<tr><td>B=3</td><td>.07</td><td>.10</td><td>.15</td><td>.25</td><td>.40</td><td>.55</td></tr>
<tr><td>B=2</td><td>.05</td><td>.08</td><td>.10</td><td>.15</td><td>.30</td><td>.40</td></tr>
<tr><td>B=1</td><td>.01</td><td>.05</td><td>.07</td><td>.05</td><td>.10</td><td>.30</td></tr>
</tbody>
</table>
</div>

**Table 9.3** 给出每个情景的 12 个组合的 ODC 选中比例与平均治疗患者数。原表没有行/列标签；按数值与 Table 9.2 的对应关系，行应为 B=4、3、2、1（从上到下），列应为 A=1、2、3。每个 B 行先给选中率，再给患者数。

<div class="table-wrap">
<table class="compact">
<caption>Table 9.3（原书）：各组合的 ODC 选中率（%）与平均治疗患者数；粗体为 ODC</caption>
<thead>
<tr><th rowspan="2">情景</th><th rowspan="2">B 药剂量</th><th colspan="3">选中率（%）</th><th colspan="3">平均患者数</th></tr>
<tr><th>A=1</th><th>A=2</th><th>A=3</th><th>A=1</th><th>A=2</th><th>A=3</th></tr>
</thead>
<tbody>
<tr><td rowspan="4">1</td><td>B=4</td><td>0.4</td><td>0.1</td><td>0.1</td><td>2.0</td><td>0.2</td><td>0.2</td></tr>
<tr><td>B=3</td><td>0.9</td><td>1.0</td><td>0.0</td><td>4.0</td><td>1.3</td><td>1.3</td></tr>
<tr><td>B=2</td><td>0.5</td><td>7.4</td><td>6.0</td><td>3.9</td><td>5.8</td><td>10.3</td></tr>
<tr><td>B=1</td><td>0.1</td><td>7.9</td><td><strong>75.6</strong></td><td>4.0</td><td>6.9</td><td><strong>35.1</strong></td></tr>
<tr><td rowspan="4">2</td><td>B=4</td><td>0.0</td><td>0.8</td><td>32.5</td><td>3.5</td><td>3.3</td><td>16.3</td></tr>
<tr><td>B=3</td><td>0.0</td><td>0.1</td><td><strong>51.3</strong></td><td>3.6</td><td>3.4</td><td><strong>18.1</strong></td></tr>
<tr><td>B=2</td><td>0.0</td><td>0.0</td><td>13.9</td><td>3.4</td><td>3.3</td><td>9.4</td></tr>
<tr><td>B=1</td><td>0.0</td><td>0.0</td><td>1.4</td><td>3.1</td><td>3.2</td><td>4.5</td></tr>
<tr><td rowspan="4">3</td><td>B=4</td><td>0.0</td><td>1.2</td><td><strong>66.4</strong></td><td>3.4</td><td>3.2</td><td><strong>23.1</strong></td></tr>
<tr><td>B=3</td><td>0.0</td><td>0.0</td><td>19.8</td><td>3.5</td><td>3.2</td><td>13.1</td></tr>
<tr><td>B=2</td><td>0.0</td><td>0.0</td><td>9.1</td><td>3.4</td><td>3.4</td><td>7.1</td></tr>
<tr><td>B=1</td><td>0.0</td><td>0.0</td><td>3.5</td><td>3.1</td><td>3.4</td><td>5.1</td></tr>
</tbody>
</table>
</div>

**读 Table 9.2/9.3 的三个要点**：

1. **情景 1**：疗效在 B=1 已进入平台（所有 B 行阴影），ODC=(A3,B1)，选中率 75.6%，平均 35.1 例。毒素在 (A3,B1) 恰为 .30，等于上限；原书按“可接受”处理，说明边界约定是“$\le$”而非严格“<”（见问题 92）。
2. **情景 2**：疗效在 B=3、B=4 进入平台；ODC=(A3,B3)，选中率 51.3%，平均 18.1 例。若只按“$tox\le.30$ 且疗效数值最大”机械搜索，会选 (A3,B4)（疗效 .61、毒性 .30），但按 OBD/ODC 的“平台最低剂量”定义应选 B3。原书粗体在 (A3,B3)，正是这个定义。
3. **情景 3**：疗效随 B 单调上升，ODC=(A3,B4)，选中率 66.4%，平均 23.1 例。这模拟两种细胞毒药物联合的单调情形，说明该方法也能处理传统联合试验。

**回顾性应用**：试验从最低组合 (60,400) 开始，首个 3 例队列 1 例应答、0 例 DLT。方法估计 (100,600) 为 ODC（估计应答率 0.54），建议第二队列升到 (80,400)；那里 3 例中 2 例应答、0 毒性，估计 ODC 仍为 (100,600)、应答率 0.56；第三队列升到 (80,600)，2/3 应答、0 毒性；第四队列升到 (100,600)，2/3 应答、0 毒性，估计 ODC=(100,600)、应答率 0.45。方法随后重复当前剂量，把剩余 6 例放在 (100,600)；3+3 则会升到 (100,800)。最终该方法选 (100,600)，3+3 选 (100,800)。文献支持 600 mg 已进入平台，因此这是“3+3 导致过量”的实例。

```html
<div class="viz" data-viz id="viz-09-t92">
  <div class="viz-head">
    <p class="viz-title">教程图 9-F（重画原书 Table 9.2 + 9.3）　3×4 组合的毒性、疗效与选中率</p>
    <p class="viz-sub">每个格子显示真实毒性 T、真实疗效 E、选中率与平均患者数。粗框为原书 ODC；阴影为 MTA 疗效平台。数值逐格来自 Table 9.2/9.3，不是重新模拟。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:280px">
        <label>情景</label>
        <div style="display:flex;gap:8px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-t92sc="1">情景 1</button>
          <button class="btn" data-t92sc="2">情景 2</button>
          <button class="btn" data-t92sc="3">情景 3</button>
        </div>
      </div>
      <div class="ctl" style="min-width:240px">
        <label>大号数字</label>
        <div style="display:flex;gap:8px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-t92m="sel">选中率</button>
          <button class="btn" data-t92m="pat">患者数</button>
        </div>
      </div>
    </div>
    <div id="fig-09-t92" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-09-t92"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--surface-3)"></span>疗效平台</span>
      <span class="item">粗框 = ODC</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-09-t92");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-09-t92");
    var data = {
      1: { tox: [[.45,.50,.65],[.30,.45,.55],[.15,.30,.45],[.10,.15,.30]],
           eff: [[.27,.42,.56],[.26,.41,.56],[.25,.41,.55],[.25,.40,.55]],
           plateau: [[1,1,1],[1,1,1],[1,1,1],[1,1,1]],
           sel: [[.4,.1,.1],[.9,1.0,.0],[.5,7.4,6.0],[.1,7.9,75.6]],
           pat: [[2.0,.2,.2],[4.0,1.3,1.3],[3.9,5.8,10.3],[4.0,6.9,35.1]],
           target: [3,1] },
      2: { tox: [[.10,.15,.30],[.08,.10,.15],[.04,.05,.10],[.01,.03,.07]],
           eff: [[.32,.46,.61],[.30,.45,.60],[.20,.30,.40],[.05,.10,.20]],
           plateau: [[1,1,1],[1,1,1],[0,0,0],[0,0,0]],
           sel: [[0,.8,32.5],[0,.1,51.3],[0,0,13.9],[0,0,1.4]],
           pat: [[3.5,3.3,16.3],[3.6,3.4,18.1],[3.4,3.3,9.4],[3.1,3.2,4.5]],
           target: [3,3] },
      3: { tox: [[.10,.15,.30],[.07,.10,.15],[.05,.08,.10],[.01,.05,.07]],
           eff: [[.40,.55,.70],[.25,.40,.55],[.15,.30,.40],[.05,.10,.30]],
           plateau: [[0,0,0],[0,0,0],[0,0,0],[0,0,0]],
           sel: [[0,1.2,66.4],[0,0,19.8],[0,0,9.1],[0,0,3.5]],
           pat: [[3.4,3.2,23.1],[3.5,3.2,13.1],[3.4,3.4,7.1],[3.1,3.4,5.1]],
           target: [3,4] }
    };
    var sc = 1, metric = "sel";
    function draw() {
      var d = data[sc];
      var chart = new Chart(host, {
        height: 420, xDomain: [0.5, 3.5], yDomain: [0.5, 4.5],
        xTickValues: [1,2,3], yTickValues: [1,2,3,4],
        xFormat: function (v) { return "A" + v; },
        yFormat: function (v) { return "B" + v; },
        xLabel: "A 药（紫杉醇）剂量", yLabel: "B 药（伊马替尼）剂量",
        margin: { top: 16, right: 20, bottom: 52, left: 92 }
      }).setScales([0.5,3.5],[0.5,4.5]).axes();
      for (var r = 0; r < 4; r++) {
        var b = 4 - r;
        for (var c = 0; c < 3; c++) {
          var j = c + 1, y = b;
          if (d.plateau[r][c]) {
            chart.rect(j - .42, y - .42, .84, .84, { color: "var(--surface-3)", opacity: .8, radius: 3 });
          }
          var isTarget = (j === d.target[0] && b === d.target[1]);
          chart.rect(j - .42, y - .42, .84, .84, {
            color: "transparent", opacity: 1, radius: 3,
            stroke: isTarget ? "var(--ink)" : "var(--line)",
            strokeWidth: isTarget ? 4 : 1
          });
          chart.text(chart.x(j), chart.y(y + .30),
            "T " + d.tox[r][c].toFixed(2) + " / E " + d.eff[r][c].toFixed(2),
            { anchor: "middle", size: 9.5, color: "var(--ink-2)" });
          var big = metric === "sel" ? d.sel[r][c] : d.pat[r][c];
          chart.text(chart.x(j), chart.y(y), (metric === "sel" ? big.toFixed(1) + "%" : big.toFixed(1)),
            { anchor: "middle", size: 15, weight: 700, color: "var(--ink)" });
          var small = metric === "sel" ? d.pat[r][c] : d.sel[r][c];
          chart.text(chart.x(j), chart.y(y - .28),
            (metric === "sel" ? "n " + small.toFixed(1) : "选 " + small.toFixed(1) + "%"),
            { anchor: "middle", size: 10, color: "var(--ink-2)" });
        }
      }
      var selSum = 0, patSum = 0;
      for (var rr = 0; rr < 4; rr++) for (var cc = 0; cc < 3; cc++) { selSum += d.sel[rr][cc]; patSum += d.pat[rr][cc]; }
      var t = d.target, tr = 4 - t[1];
      out.innerHTML = "<strong>情景 " + sc + "</strong>：原书 ODC = (A" + t[0] + ",B" + t[1] +
        ")，选中率 " + d.sel[tr][t[0]-1].toFixed(1) + "%，平均患者 " + d.pat[tr][t[0]-1].toFixed(1) +
        "。选中率合计 " + selSum.toFixed(1) + "%，患者合计 " + patSum.toFixed(1) +
        "（应为 75）。<br>" +
        (sc === 2 ? "<span class='muted'>注意：若只按“tox≤.30 且疗效数值最大”搜索会得到 (A3,B4)（E=.61, T=.30）；原书按“平台最低剂量”定义选 (A3,B3)（E=.60, T=.15）。这不是算术错误，而是 ODC 定义。</span>" :
          "<span class='muted'>本图只重画 Table 9.2/9.3；阴影格是原书疗效平台，粗框是原书 ODC。</span>");
    }
    var scB = document.getElementById("viz-09-t92").querySelectorAll("[data-t92sc]");
    Array.prototype.forEach.call(scB, function (b) {
      b.addEventListener("click", function () {
        sc = +b.getAttribute("data-t92sc");
        Array.prototype.forEach.call(scB, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    var mB = document.getElementById("viz-09-t92").querySelectorAll("[data-t92m]");
    Array.prototype.forEach.call(mB, function (b) {
      b.addEventListener("click", function () {
        metric = b.getAttribute("data-t92m");
        Array.prototype.forEach.call(mB, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **表内算术**：Table 9.3 三个情景的选中率之和均为 100.0；平均患者数之和为 75.0、75.1、75.0（情景 2 的 0.1 是四舍五入）。Table 9.2 的 ODC 边界：情景 1 的 ODC 毒性恰好 .30，情景 3 也是 .30；原书把它们视为可接受。读表时应把“$\overline\pi_T=.30$”理解为“不超过 .30”，否则会把原书粗体 ODC 判成不可接受。

---

## 9.4 联合两种分子靶向药物

### 9.4.1 背景：PI3K/AKT/mTOR 通路

M. D. Anderson 的一项 Ⅰ–Ⅱ 期试验联合两种 MTA 治疗复发淋巴瘤：A 药是 PI3K 激酶抑制剂，B 药是同一通路中 mTOR 激酶的下游抑制剂。联合可更完全地抑制 PI3K/AKT/mTOR 通路，可能取得更好应答。

试验研究 A 药 4 档 × B 药 4 档 = 16 个组合，目标 ODC 的毒性上限 $\overline\pi_T=.40$。医生预期：

- 联合的剂量–疗效曲线对任一药都可能非单调，最高疗效组合中各药的剂量未必是该药的最高剂量；
- 联合毒性可能在低剂量段上升，随后在研究范围内大致平坦。

因此 9.3 节“细胞毒 + MTA”的方法不适用（那里假定疗效对 A 单调、对 B 有平台）。本试验的疗效可快速判定，$(Y_T,Y_E)$ 都是二元。

### 9.4.2 标准化与两个模型

设 A 药 $J$ 档、B 药 $L$ 档。原始剂量对 $(d_{1,j},d_{2,l})$ 标准化为

$$
x_{1,j}=\frac{0.5(d_{1,j}-\bar d_1)}{\operatorname{sd}(d_1)},\qquad
x_{2,l}=\frac{0.5(d_{2,l}-\bar d_2)}{\operatorname{sd}(d_2)},
$$

使 $\{x_{1,j}\}$、$\{x_{2,l}\}$ 的均值为 0、标准差为 0.5。这样模型系数的大小不依赖原始单位。

**毒性变点模型**：

$$
\operatorname{logit}\{\pi_T(x_{1,j},x_{2,l})\}
=
(\beta_0+\beta_1x_{1,j}+\beta_2x_{2,l})
I(\beta_0+\beta_1x_{1,j}+\beta_2x_{2,l}\le\omega)
+\omega I(\beta_0+\beta_1x_{1,j}+\beta_2x_{2,l}>\omega),
\tag{9.8}
$$

其中 $(\beta,\omega)=(\beta_0,\beta_1,\beta_2,\omega)$ 未知，$I(\cdot)$ 为示性函数。要求 $\beta_1>0,\beta_2>0$，使毒性在变点前随两药剂量递增；变点线为

$$
\beta_0+\beta_1x_{1,j}+\beta_2x_{2,l}=\omega,
$$

越过该线后 logit 固定为 $\omega$，毒性概率平台为

$$
\frac{e^\omega}{1+e^\omega}.
$$

**变点模型的优点与顾虑**：

- 它比标准线性 logistic (9.4) 更灵活；当 $\omega\ge\beta_0+\beta_1x_{1,J}+\beta_2x_{2,L}$ 时，变点线在剂量范围之外，模型退化为单调递增的 (9.4)。
- 变点处曲线不光滑。但剂量是离散、稀疏的，变点两侧没有足够数据估计光滑性，因此这不是实际可识别的问题。
- 备选的光滑模型例如 $\pi_T=\omega\operatorname{logit}^{-1}(\beta_0+\beta_1x_{1,j}+\beta_2x_{2,l})$，其运行特性与变点模型相似（Cai et al., 2014b）。原书这句话的写法有歧义：若 $\omega$ 只是乘在概率上，平台值会随 $\omega$ 缩放，而不是“到达 $\omega$ 后固定”；读时应以变点模型 (9.8) 为准（见问题 97）。

**疗效二次模型**：

$$
\operatorname{logit}\{\pi_E(x_{1,j},x_{2,l})\}
=
\gamma_0+\gamma_1x_{1,j}+\gamma_2x_{2,l}
+\gamma_3x_{1,j}^2+\gamma_4x_{2,l}^2,
\tag{9.9}
$$

其中 $\gamma=(\gamma_0,\ldots,\gamma_4)$ 未知。二次项让曲面可以呈伞形（对任一药先升后降）；交互项 $x_{1,j}x_{2,l}$ 同样不纳入，理由与 9.3 节相同。

**先验**：

- 疗效：$\gamma_1,\ldots,\gamma_4\stackrel{iid}{\sim}\mathrm{Cauchy}(0,2.5)$，$\gamma_0\sim\mathrm{Cauchy}(0,10)$（Gelman et al., 2008 的弱信息默认先验）。
- 毒性：$\beta_0\sim\mathrm{Cauchy}(0,10)$；$\beta_1,\beta_2\sim\mathrm{Ga}(0.5,0.5)$（形状 0.5、速率 0.5），保证变点前单调；
- $\omega\sim N(0,4)$：平台毒性概率在 0.2–0.8 时，$\omega$ 约在 $-1.39$ 到 $1.39$；$N(0,4)$ 覆盖这一范围。

**弱信息先验的直观**：$\gamma_0\sim\mathrm{Cauchy}(0,10)$ 意味着平均病例的疗效概率大致在 $10^{-9}$ 到 $1-10^{-9}$，非常弥散；但 Cauchy 的厚尾比正态更允许极端值。正则化又保证剂量变化一档时疗效概率不会从 0.01 猛跳到 0.5，从而稳定估计，同时让数据主导先验。

```html
<div class="viz" data-viz id="viz-09-change">
  <div class="viz-head">
    <p class="viz-title">教程图 9-G（重画原书 Figure 9.3）　变点毒性曲面</p>
    <p class="viz-sub">热图为 $\pi_T$，虚线为变点线 $\beta_0+\beta_1x_1+\beta_2x_2=\omega$；越过线后 logit 固定为 $\omega$，概率平台为 $e^\omega/(1+e^\omega)$。参数可调，图为教学示意，不是原书模拟。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="b0-09">β₀ <output id="b0-09-out">-1.0</output></label>
        <input type="range" id="b0-09" min="-3" max="1" step="0.1" value="-1">
      </div>
      <div class="ctl">
        <label for="b1-09">β₁ <output id="b1-09-out">1.0</output></label>
        <input type="range" id="b1-09" min="0.2" max="2.5" step="0.1" value="1">
      </div>
      <div class="ctl">
        <label for="b2-09">β₂ <output id="b2-09-out">1.0</output></label>
        <input type="range" id="b2-09" min="0.2" max="2.5" step="0.1" value="1">
      </div>
      <div class="ctl">
        <label for="w-09">ω <output id="w-09-out">0.0</output></label>
        <input type="range" id="w-09" min="-1.5" max="1.5" step="0.1" value="0">
      </div>
    </div>
    <div id="fig-09-change" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-09-change"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>毒性概率（浅→深）</span>
      <span class="item">虚线 = 变点线</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-09-change");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-09-change");
    var ids = ["b0-09","b1-09","b2-09","w-09"];
    var outs = ["b0-09-out","b1-09-out","b2-09-out","w-09-out"];
    var inputs = ids.map(function (id) { return document.getElementById(id); });
    if (!inputs[0]) return;

    function logistic(x) { return 1 / (1 + Math.exp(-x)); }
    function draw() {
      var b0 = +inputs[0].value, b1 = +inputs[1].value, b2 = +inputs[2].value, w = +inputs[3].value;
      outs.forEach(function (id, i) { document.getElementById(id).value = (+inputs[i].value).toFixed(1); });
      var chart = new Chart(host, {
        height: 380, xDomain: [-1.2, 1.2], yDomain: [-1.2, 1.2],
        xTickValues: [-1,-0.5,0,0.5,1], yTicks: 5,
        xLabel: "A 药标准化剂量 x₁", yLabel: "B 药标准化剂量 x₂",
        margin: { top: 16, right: 24, bottom: 52, left: 80 }
      }).setScales([-1.2,1.2],[-1.2,1.2]).axes();
      var N = 12, step = 2.4 / N;
      for (var i = 0; i < N; i++) {
        for (var j = 0; j < N; j++) {
          var x1 = -1.2 + (i + .5) * step;
          var x2 = -1.2 + (j + .5) * step;
          var lin = b0 + b1 * x1 + b2 * x2;
          var eta = Math.min(lin, w);
          var p = logistic(eta);
          chart.rect(x1 - step / 2, x2 - step / 2, step, step, {
            color: "color-mix(in srgb, var(--series-2) " + (5 + 140 * p) + "%, var(--surface-1))",
            opacity: 1
          });
        }
      }
      // change line: b0 + b1*x1 + b2*x2 = w -> x2 = (w - b0 - b1*x1)/b2
      var pts = [];
      for (var x = -1.2; x <= 1.201; x += 0.05) {
        var y = (w - b0 - b1 * x) / b2;
        if (y >= -1.2 && y <= 1.2) pts.push([x, y]);
      }
      if (pts.length > 1) chart.line(pts, { color: "var(--ink)", width: 2, dash: "5 4" });
      var plateau = logistic(w);
      chart.text(chart.x(1.02), chart.y(1.02), "平台 " + plateau.toFixed(2), {
        anchor: "end", size: 11, color: "var(--ink)"
      });
      out.innerHTML = "<strong>平台毒性概率 = e<sup>ω</sup>/(1+e<sup>ω</sup>) = " +
        plateau.toFixed(3) + "</strong>；变点线 " + b0.toFixed(1) + " + " +
        b1.toFixed(1) + "x₁ + " + b2.toFixed(1) + "x₂ = " + w.toFixed(1) + "。" +
        "线左上/左下区域仍随剂量上升；越过线后 logit 固定为 ω。" +
        "<br><span class='muted'>热图为 12×12 网格的模型示意；原书 Figure 9.3 是三维线框曲面。参数与网格为教学构造，不是原书数据。</span>";
    }
    inputs.forEach(function (inp) { inp.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 9.4.3 两阶段设计与 $g$ 度邻域

#### 阶段 I：导入期

阶段 I 的目标是探索剂量组合空间、收集初步数据，使阶段 II 能可靠拟合模型。算法类似 Thall et al. (2003) 的两药 Ⅰ 期设计：

- 从最低剂量对 $(1,1)$ 开始，首个队列治疗；
- 沿剂量对矩阵的对角线递增，直到某个剂量对违反安全要求

$$
\Pr(\pi_T(x_{1,j},x_{2,l})>\overline\pi_T\mid\mathcal D)<p_T.
\tag{9.10}
$$

- 若矩阵非方阵（$J>L$），沿 $j=l$ 对角线升到 $(L,L)$，之后固定 B 的剂量 $L$，把 A 从 $(L,L)$ 升到 $(J,L)$。
- 阶段 I 样本少、数据稀疏，因此安全评估不用完整的变点模型，而用简单 Beta–二项：$m_{jl}\sim\mathrm{Binom}(n_{jl},\pi_{T,jl})$，$\pi_{T,jl}\sim\mathrm{Beta}(\zeta,\xi)$，取 $\zeta=0.1,\xi=0.2$，让数据主导后验。于是

$$
\Pr(\pi_T(x_{1,j},x_{2,l})>\overline\pi_T\mid\mathcal D)
=1-\mathcal B(\overline\pi_T\mid\zeta+m_{jl},\xi+n_{jl}-m_{jl}).
$$

- 阶段 I 也收集疗效数据，但不用于决策。
- 若 $(j,l)$ 违反安全（$\Pr(\pi_T>\overline\pi_T\mid\mathcal D)\ge p_T$），或已到达 $(J,L)$，阶段 I 结束。这个保守规则保证违反安全的剂量上最多只多治一个队列，与 3+3 相当。

#### 阶段 II：$g$ 度邻域与探索规则

阶段 II 用完整毒性/疗效模型，并有两个关键特点：

1. **鼓励探索未尝试组合**，避免卡在次优剂量对。由于药物相互作用复杂、剂量–反应非单调，简单模型在试验早期拟合很差，“最优”可能只是局部次优。
2. **$g$ 度邻域限制**升降幅度，避免剂量剧烈跳动。

给定当前组合 $(j,l)$，定义 $g$ 度邻域

$$
\mathcal N_g=\{(j',l'):|j'-j|\le g,\ |l'-l|\le g\},
$$

它包含当前组合。定义 $g$ 度可接受集

$$
\mathcal A_g=\{(j',l')\in\mathcal N_g:
\Pr(\pi_T(x_{1,j'},x_{2,l'})>\overline\pi_T\mid\mathcal D)<p_T\}.
$$

即邻域内满足安全要求的组合。

记 $N$ 为最大样本量，$N_1$ 为阶段 I 患者数，$N_2=N-N_1$ 为阶段 II 可用患者数。阶段 II 算法：

1. 确定 $\mathcal A_{g^*}$，其中 $g^*=\min\{g:\mathcal A_g\ne\emptyset,\ g\ge1\}$；若为空，终止试验。
2. 在 $\mathcal A_{g^*}$ 中找疗效后验均值 $\hat\pi_E(x_{1,j^*},x_{2,l^*})$ 最大的组合 $(j^*,l^*)$，并满足安全约束 $(j^*-j)+(l^*-l)\le1$（两药合计升幅不超过一档）。
3. 若 $(j^*,l^*)$ 从未治疗过患者，或 $\mathcal A_{g^*}$ 中所有剂量都已治疗过患者，则把下一队列分配给 $(j^*,l^*)$。若 $(j^*,l^*)$ 已治疗过且 $\mathcal A_{g^*}$ 中仍有未尝试剂量，则只有当

$$
\hat\pi_E(x_{1,j^*},x_{2,l^*})
>
\left(\frac{N_2-n_2}{N_2}\right)^\alpha
\tag{9.11}
$$

时才分配给 $(j^*,l^*)$；否则把 $(j^*,l^*)$ 从 $\mathcal A_{g^*}$ 剔除，回到步骤 2。
4. 重复 1–3，直到达到 $N_2$ 或提前终止。
5. 结束时，选 $\hat\pi_{E,jl}$ 最大且满足安全要求 $\Pr(\pi_T>\overline\pi_T\mid\mathcal D)<p_T$ 的组合为 ODC。

**规则 (9.11) 的直观**：早期 $n_2$ 小，$((N_2-n_2)/N_2)^\alpha\approx1$，即使某已试组合的估计疗效不错，也很难超过阈值 1，于是算法优先探索未试剂量。后期 $n_2\approx N_2$，阈值趋于 0，规则几乎总成立，算法转向“利用”——把患者集中到估计最优的组合。$\alpha$ 控制从探索到利用的衰减速度，应通过模拟校准。

这是经典的**探索–利用（exploration vs exploitation）**困境：为了高概率识别真 ODC，应把患者均匀分布到各组合以学习整个曲面；为了伦理，应把患者集中在当前最优组合。规则 (9.11) 是两者之间的折中。与 AR 相比，它在早期更强烈地优先探索未试剂量，尤其当未试剂量的疗效估计低时，因此更能克服“剂量黏性”。

**贪心对照**：把 (9.11) 换成 $\hat\pi_E(x_{1,j^*},x_{2,l^*})>0$，即只要可接受就总选估计疗效最高的组合。这个贪心设计会卡在次优剂量对。

```html
<div class="viz" data-viz id="viz-09-rule911">
  <div class="viz-head">
    <p class="viz-title">教程图 9-H（重画规则 9.11）　探索阈值随阶段 II 进度衰减</p>
    <p class="viz-sub">阈值 $\{((N_2-n_2)/N_2)\}^\alpha$：$\alpha$ 越大，衰减越快、越早转向利用。拖动 $\alpha$ 与 $n_2$，观察当前已试组合需要多高的估计疗效才能继续被选中。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="alpha-09">α <output id="alpha-09-out">2.0</output></label>
        <input type="range" id="alpha-09" min="0.5" max="4" step="0.1" value="2">
      </div>
      <div class="ctl">
        <label for="n2-09">阶段 II 已治疗 n₂ <output id="n2-09-out">10</output>/30</label>
        <input type="range" id="n2-09" min="0" max="30" step="1" value="10">
      </div>
    </div>
    <div id="fig-09-rule911" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-09-rule911"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>阈值曲线</span>
      <span class="item">圆点 = 当前 n₂</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-09-rule911");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-09-rule911");
    var aIn = document.getElementById("alpha-09"), nIn = document.getElementById("n2-09");
    var aOut = document.getElementById("alpha-09-out"), nOut = document.getElementById("n2-09-out");
    if (!aIn) return;
    var N2 = 30;
    function draw() {
      var alpha = +aIn.value, n2 = +nIn.value;
      aOut.value = alpha.toFixed(1); nOut.value = n2;
      var pts = [];
      for (var n = 0; n <= N2; n++) pts.push([n, Math.pow((N2 - n) / N2, alpha)]);
      var chart = new Chart(host, {
        height: 310, xDomain: [0, 30], yDomain: [0, 1.05],
        xTickValues: [0,5,10,15,20,25,30], yTicks: 5,
        xLabel: "阶段 II 已治疗患者数 n₂", yLabel: "阈值",
        xFormat: function (v) { return String(v); },
        margin: { top: 16, right: 20, bottom: 44, left: 72 }
      }).setScales([0,30],[0,1.05]).axes();
      chart.line(pts, { color: "var(--series-1)", width: 2 });
      var th = Math.pow((N2 - n2) / N2, alpha);
      chart.vline(n2, { color: "var(--line-strong)" });
      chart.dots([[n2, th]], { color: "var(--series-2)", r: 7 });
      out.innerHTML = "<strong>α = " + alpha.toFixed(1) + "，n₂ = " + n2 +
        "：阈值 = " + th.toFixed(4) + "。</strong>" +
        (th > 0.5 ? "仍以探索为主：已试组合需有很高的估计疗效才会被重复选中。" :
         th > 0.1 ? "探索与利用并重：阈值已明显下降。" :
         "接近利用阶段：只要估计疗效高于很低的阈值，算法就会重复最优组合。") +
        "<br><span class='muted'>曲线按 $N_2=30$ 计算；原书模拟取 $\\alpha=2$。这是规则 9.11 的算术示意，不是模拟结果。</span>";
    }
    aIn.addEventListener("input", draw);
    nIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 9.4.4 模拟结果：Table 9.4 与 Table 9.5

模拟设置：A、B 各 4 档；最大样本量 45，队列 3；$\overline\pi_T=.3$；安全决策截点 $p_T=.6$；$\alpha=2$。

**Table 9.4** 给出两个情景的毒性/疗效。结构：行为 B=4、3、2、1（从上到下），列 A=1–4；左半为毒性，右半为疗效。粗体为目标 ODC，阴影为毒性平台（高剂量处毒性不再上升）。

<div class="table-wrap">
<table class="compact">
<caption>Table 9.4（原书）：两种 MTA 联合的两个毒性与疗效情景；粗体为目标 ODC，阴影为毒性平台</caption>
<thead>
<tr><th rowspan="2">B 药剂量</th><th colspan="4">A 药毒性概率</th><th colspan="4">A 药疗效概率</th></tr>
<tr><th>A=1</th><th>A=2</th><th>A=3</th><th>A=4</th><th>A=1</th><th>A=2</th><th>A=3</th><th>A=4</th></tr>
</thead>
<tbody>
<tr><td colspan="9" style="background:var(--surface-2)"><strong>情景 1</strong>　目标 ODC = (A2,B4)</td></tr>
<tr><td>B=4</td><td>.14</td><td style="background:var(--surface-3)">.25</td><td style="background:var(--surface-3)">.25</td><td style="background:var(--surface-3)">.25</td><td>.42</td><td><strong>.60</strong></td><td>.38</td><td>.32</td></tr>
<tr><td>B=3</td><td>.09</td><td>.15</td><td>.18</td><td style="background:var(--surface-3)">.25</td><td>.19</td><td>.44</td><td>.20</td><td>.18</td></tr>
<tr><td>B=2</td><td>.04</td><td>.08</td><td>.13</td><td>.18</td><td>.12</td><td>.29</td><td>.15</td><td>.10</td></tr>
<tr><td>B=1</td><td>.02</td><td>.04</td><td>.07</td><td>.12</td><td>.05</td><td>.22</td><td>.10</td><td>.08</td></tr>
<tr><td colspan="9" style="background:var(--surface-2)"><strong>情景 2</strong>　目标 ODC = (A3,B1)</td></tr>
<tr><td>B=4</td><td>.23</td><td style="background:var(--surface-3)">.42</td><td style="background:var(--surface-3)">.43</td><td style="background:var(--surface-3)">.44</td><td>.05</td><td>.08</td><td>.15</td><td>.10</td></tr>
<tr><td>B=3</td><td>.15</td><td>.23</td><td style="background:var(--surface-3)">.42</td><td style="background:var(--surface-3)">.43</td><td>.10</td><td>.14</td><td>.24</td><td>.18</td></tr>
<tr><td>B=2</td><td>.10</td><td>.15</td><td>.23</td><td style="background:var(--surface-3)">.42</td><td>.20</td><td>.28</td><td>.37</td><td>.26</td></tr>
<tr><td>B=1</td><td>.05</td><td>.10</td><td><strong>.18</strong></td><td>.25</td><td>.30</td><td>.40</td><td><strong>.60</strong></td><td>.37</td></tr>
</tbody>
</table>
</div>

**Table 9.5** 给出“自适应鼓励探索”（AdptEnc）与贪心设计的剂量对选中率与患者百分比。每个情景每个设计 4 行，行为 B=4、3、2、1；每行 4 个数字对应 A=1–4。粗体为目标 ODC；阴影表示贪心卡住的次优剂量对。

<div class="table-wrap">
<table class="compact">
<caption>Table 9.5（原书）：AdptEnc 与贪心设计的剂量对选中率（%）与患者百分比（%）；粗体为目标 ODC，阴影为贪心陷入的次优点</caption>
<thead>
<tr><th rowspan="2">情景</th><th rowspan="2">设计</th><th colspan="4">选中率（%）</th><th colspan="4">患者百分比（%）</th></tr>
<tr><th>A=1</th><th>A=2</th><th>A=3</th><th>A=4</th><th>A=1</th><th>A=2</th><th>A=3</th><th>A=4</th></tr>
</thead>
<tbody>
<tr><td rowspan="8">1</td><td rowspan="4">AdptEnc</td><td>26.0</td><td><strong>36.2</strong></td><td>12.2</td><td>8.1</td><td>15.3</td><td><strong>17.3</strong></td><td>9.8</td><td>8.7</td></tr>
<tr><td>1.5</td><td>5.0</td><td>1.8</td><td>1.8</td><td>2.4</td><td>6.0</td><td>7.6</td><td>5.3</td></tr>
<tr><td>0.8</td><td>1.6</td><td>0.7</td><td>0.9</td><td>1.3</td><td>7.6</td><td>3.8</td><td>2.7</td></tr>
<tr><td>0.8</td><td>1.5</td><td>0.7</td><td>0.4</td><td>6.9</td><td>1.8</td><td>1.6</td><td>2.0</td></tr>
<tr><td rowspan="4">Greedy</td><td>20.0</td><td>24.1</td><td>6.0</td><td style="background:var(--surface-3)">27.1</td><td>10.0</td><td>10.2</td><td>5.3</td><td style="background:var(--surface-3)">31.3</td></tr>
<tr><td>1.8</td><td>4.5</td><td>1.3</td><td>2.8</td><td>1.3</td><td>2.7</td><td>10.4</td><td>3.6</td></tr>
<tr><td>0.4</td><td>3.9</td><td>0.7</td><td>1.0</td><td>0.9</td><td>10.0</td><td>1.3</td><td>1.8</td></tr>
<tr><td>0.7</td><td>2.5</td><td>0.9</td><td>2.1</td><td>7.6</td><td>1.6</td><td>1.1</td><td>0.9</td></tr>
<tr><td rowspan="8">2</td><td rowspan="4">AdptEnc</td><td>0.8</td><td>0.8</td><td>0.2</td><td>0.4</td><td>1.6</td><td>1.6</td><td>2.5</td><td>4.2</td></tr>
<tr><td>0.4</td><td>0.8</td><td>0.9</td><td>0.2</td><td>2.5</td><td>4.2</td><td>6.9</td><td>2.8</td></tr>
<tr><td>2.2</td><td>1.9</td><td>3.0</td><td>1.8</td><td>5.1</td><td>8.3</td><td>5.1</td><td>2.5</td></tr>
<tr><td>11.6</td><td>15.0</td><td><strong>36.1</strong></td><td>19.4</td><td>13.9</td><td>11.3</td><td><strong>16.4</strong></td><td>11.1</td></tr>
<tr><td rowspan="4">Greedy</td><td>2.0</td><td>0.9</td><td>0.4</td><td>0.4</td><td>1.4</td><td>1.4</td><td>1.6</td><td>5.5</td></tr>
<tr><td>0.6</td><td>0.9</td><td>1.1</td><td>0.5</td><td>1.6</td><td>2.5</td><td>10.3</td><td>1.6</td></tr>
<tr><td>1.9</td><td>3.1</td><td>4.3</td><td>2.2</td><td>2.5</td><td>12.8</td><td>3.7</td><td>2.5</td></tr>
<tr><td style="background:var(--surface-3)">22.1</td><td>7.1</td><td><strong>29.8</strong></td><td>18.9</td><td style="background:var(--surface-3)">26.5</td><td>4.8</td><td><strong>11.4</strong></td><td>10.0</td></tr>
</tbody>
</table>
</div>

**结果解读**：

- **情景 1**：目标 ODC=(A2,B4)。AdptEnc 选中率 36.2%，贪心 24.1%，高 12.1 个百分点；ODC 患者比例 17.3% vs 10.2%，高 7.1 个百分点。贪心常卡在 (A4,B4)（选中 27.1%，患者 31.3%）——那里毒性高、疗效不是最高，但早期估计偶然偏高，贪心就再也离不开。
- **情景 2**：目标 ODC=(A3,B1)。AdptEnc 选中率 36.1%，贪心 29.8%，高 6.3 个百分点；患者比例 16.4% vs 11.4%，高 5.0 个百分点。贪心卡在最低剂量 (A1,B1)（选中 22.1%，患者 26.5%），因为早期低剂量数据把疗效估计推高，之后不再探索。
- 这两个情景说明：**贪心的失败不是“选错一次”，而是“早期错误被后续数据固化”**。规则 (9.11) 通过强制探索未试剂量，给算法纠正早期错误的机会。

```html
<div class="viz" data-viz id="viz-09-t95">
  <div class="viz-head">
    <p class="viz-title">教程图 9-I（重画原书 Table 9.5）　AdptEnc 与贪心的选中率热图</p>
    <p class="viz-sub">切换情景与设计，格子数字为剂量对选中率；粗框为目标 ODC，阴影格为原书标注的“贪心卡住”位置。数值逐格来自 Table 9.5，不是重新模拟。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:280px">
        <label>情景</label>
        <div style="display:flex;gap:8px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-t95sc="1">情景 1</button>
          <button class="btn" data-t95sc="2">情景 2</button>
        </div>
      </div>
      <div class="ctl" style="min-width:260px">
        <label>设计</label>
        <div style="display:flex;gap:8px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-t95d="adpt">AdptEnc</button>
          <button class="btn" data-t95d="greedy">贪心</button>
        </div>
      </div>
    </div>
    <div id="fig-09-t95" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-09-t95"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.2"></span>低选中率</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>高选中率</span>
      <span class="item"><span class="swatch" style="background:var(--surface-3)"></span>贪心陷阱</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-09-t95");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-09-t95");
    var data = {
      1: {
        adpt: { sel: [[26.0,36.2,12.2,8.1],[1.5,5.0,1.8,1.8],[.8,1.6,.7,.9],[.8,1.5,.7,.4]],
                pat: [[15.3,17.3,9.8,8.7],[2.4,6.0,7.6,5.3],[1.3,7.6,3.8,2.7],[6.9,1.8,1.6,2.0]] },
        greedy: { sel: [[20.0,24.1,6.0,27.1],[1.8,4.5,1.3,2.8],[.4,3.9,.7,1.0],[.7,2.5,.9,2.1]],
                  pat: [[10.0,10.2,5.3,31.3],[1.3,2.7,10.4,3.6],[.9,10.0,1.3,1.8],[7.6,1.6,1.1,.9]] },
        target: [2,4], trap: [4,4]
      },
      2: {
        adpt: { sel: [[.8,.8,.2,.4],[.4,.8,.9,.2],[2.2,1.9,3.0,1.8],[11.6,15.0,36.1,19.4]],
                pat: [[1.6,1.6,2.5,4.2],[2.5,4.2,6.9,2.8],[5.1,8.3,5.1,2.5],[13.9,11.3,16.4,11.1]] },
        greedy: { sel: [[2.0,.9,.4,.4],[.6,.9,1.1,.5],[1.9,3.1,4.3,2.2],[22.1,7.1,29.8,18.9]],
                  pat: [[1.4,1.4,1.6,5.5],[1.6,2.5,10.3,1.6],[2.5,12.8,3.7,2.5],[26.5,4.8,11.4,10.0]] },
        target: [3,1], trap: [1,1]
      }
    };
    var sc = 1, dn = "adpt";
    function color(v, maxv) {
      var t = Math.max(0, Math.min(1, v / maxv));
      return "color-mix(in srgb, var(--series-1) " + (7 + 60 * t) + "%, transparent)";
    }
    function draw() {
      var d = data[sc], z = d[dn];
      var maxv = Math.max.apply(null, z.sel.map(function (row) { return Math.max.apply(null, row); }));
      var chart = new Chart(host, {
        height: 400, xDomain: [0.5, 4.5], yDomain: [0.5, 4.5],
        xTickValues: [1,2,3,4], yTickValues: [1,2,3,4],
        xFormat: function (v) { return "A" + v; },
        yFormat: function (v) { return "B" + v; },
        xLabel: "A 药剂量", yLabel: "B 药剂量",
        margin: { top: 16, right: 20, bottom: 52, left: 78 }
      }).setScales([0.5,4.5],[0.5,4.5]).axes();
      for (var r = 0; r < 4; r++) {
        var b = 4 - r;
        for (var c = 0; c < 4; c++) {
          var j = c + 1;
          var isTarget = (j === d.target[0] && b === d.target[1]);
          var isTrap = (dn === "greedy" && j === d.trap[0] && b === d.trap[1]);
          if (isTrap) chart.rect(j - .42, b - .42, .84, .84, { color: "var(--surface-3)", opacity: .9, radius: 3 });
          chart.rect(j - .42, b - .42, .84, .84, {
            color: color(z.sel[r][c], maxv), opacity: 1, radius: 3,
            stroke: isTarget ? "var(--ink)" : "var(--line)",
            strokeWidth: isTarget ? 4 : 1
          });
          if (isTarget) chart.rect(j - .42, b - .42, .84, .84, { color: "transparent", opacity: 0, radius: 3, stroke: "var(--ink)", strokeWidth: 4 });
          chart.text(chart.x(j), chart.y(b + .12), z.sel[r][c].toFixed(1) + "%", {
            anchor: "middle", size: 15, weight: 700, color: "var(--ink)"
          });
          chart.text(chart.x(j), chart.y(b - .18), "n " + z.pat[r][c].toFixed(1), {
            anchor: "middle", size: 10, color: "var(--ink-2)"
          });
        }
      }
      var sum = 0; for (var rr = 0; rr < 4; rr++) for (var cc = 0; cc < 4; cc++) sum += z.sel[rr][cc];
      out.innerHTML = "<strong>情景 " + sc + " · " + (dn === "adpt" ? "AdptEnc" : "贪心") +
        "</strong>：目标 ODC=(A" + d.target[0] + ",B" + d.target[1] + ")，选中率 " +
        z.sel[4 - d.target[1]][d.target[0]-1].toFixed(1) + "%，患者 " +
        z.pat[4 - d.target[1]][d.target[0]-1].toFixed(1) + "%。选中率合计 " +
        sum.toFixed(1) + "%" + (Math.abs(sum - 100) < 0.05 ? "。" : "（<100 表示有早期停止或未选任何组合）。") +
        (dn === "greedy" ? " 阴影格 (A" + d.trap[0] + ",B" + d.trap[1] + ") 是原书标注的贪心陷阱。" : "") +
        "<br><span class='muted'>本图只重画 Table 9.5 的选中率；患者数标在下方，未按颜色区分。</span>";
    }
    var scB = document.getElementById("viz-09-t95").querySelectorAll("[data-t95sc]");
    Array.prototype.forEach.call(scB, function (b) {
      b.addEventListener("click", function () {
        sc = +b.getAttribute("data-t95sc");
        Array.prototype.forEach.call(scB, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    var dB = document.getElementById("viz-09-t95").querySelectorAll("[data-t95d]");
    Array.prototype.forEach.call(dB, function (b) {
      b.addEventListener("click", function () {
        dn = b.getAttribute("data-t95d");
        Array.prototype.forEach.call(dB, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读 Table 9.5 的注意点**：情景 2 的选中率合计只有 95.5%（AdptEnc）与 96.2%（贪心），不是 100。原书没有解释差额；可能来自早期停止/未选任何组合，也可能是四舍五入。不要把“合计不等于 100”当成算术错误，也不要自行补一个 “None” 列。患者百分比合计为 100.0/100.1，说明分配本身是完整的（见问题 98）。

### 9.4.5 小结：探索规则是设计的一部分

9.4 节的方法比 9.3 节更依赖“探索–利用”规则，因为：

- 两个 MTA 的剂量–反应都非单调，简单模型在早期很容易把次优点估成最优点；
- 16 个组合、样本量只有 45，单个组合的数据极少；
- 贪心规则一旦早期选错，就会把后续患者全部集中到错误组合，形成“数据越少→估计越偏→越不探索”的恶性循环。

因此，规则 (9.11) 不是装饰性的调参，而是保证设计能“纠错”的核心机制。$\alpha$ 的选择应通过模拟校准；原书取 $\alpha=2$、$p_T=.6$ 是一个具体情景下的经验值，不应无条件照搬。

---

## 9.5 三种设计的比较与选择

| 维度 | 9.2 单药 MTA | 9.3 细胞毒 + MTA | 9.4 两种 MTA |
|---|---|---|---|
| 目标 | OBD | ODC | ODC |
| 毒性 | 只做安全监测，不建模 | logistic (9.4)，无交互 | 变点模型 (9.8) |
| 疗效 | 二元，单峰/平台 | 时间–事件 + 平台 $\tau$ | 二元，二次 logistic (9.9) |
| 疗效曲线假设 | 单峰或平台 | 对 A 单调、对 B 到 $\tau$ 后平台 | 对两药都可非单调 |
| 阶段 I | 无独立阶段；从最低剂量开始 | 区域递增（Figure 9.2） | 对角导入期 |
| 阶段 II | 双侧保序或局部 logistic | 模型基，候选 $\mathcal Z_n\cup\mathcal B$ | 模型基，$g$ 邻域 + 规则 (9.11) |
| 关键调参 | $p_T$、$p_{E1},p_{E2}$ | $\varrho$（$\tau$ 先验）、$p_T,p_E$ | $\alpha$、$p_T$、$g$ |
| 主要风险 | 未试验剂量无法估计；局部探索过激 | 模型误设；疗效延迟；$\tau$ 先验影响大 | 早期模型差；贪心卡死；探索过度 |

**选择顺序**：

1. 先问“毒性是否真的需要建模”。若强先验认为毒性很低，9.2 的监测规则足够；硬上 9.3/9.4 的复杂模型会引入不必要的假设。
2. 若毒性需要建模，再看“疗效对哪个药单调”。细胞毒 + MTA 用 9.3；两个 MTA 且都可能非单调用 9.4。
3. 最后看“疗效何时可观测”。若延迟明显，9.3 的时间–事件模型比强行二元化更合理；若可快速判定，9.4 的二元模型更简单。

---

## 案例

### 案例 9.1　单药 MTA：平台期上选哪个剂量？

某 MTA 有 5 个剂量，真实疗效 $(0.2,0.4,0.6,0.8,0.55)$，真实毒性 $(0.08,0.12,0.20,0.30,0.40)$，$\overline\pi_T=0.3$。问：

1. 最高疗效剂量是哪个？
2. OBD 是哪个？
3. 若用 3+3 先找 MTD，再在 MTD 与下一档随机，可能出什么问题？

**答**：

1. 最高疗效是剂量 4（0.8）。
2. 剂量 4 的毒性 0.30，恰好在上限；按原书“可接受”约定，OBD=4。若上限严格小于 0.30，则剂量 4 不可接受，OBD 变成剂量 3（疗效 0.6）；这正是边界约定会改变答案的例子。
3. 3+3 会找到 MTD=4（或 5，取决于 6 例规则），然后在 4 与 3 之间随机；它不会去探索剂量 2 或 1，也不会利用“剂量 3/4 是平台”的信息。Table 9.1 情景 1 中 3+3 的 OBD 选中率仅 21.6%，而保序/局部回归为 45.6%/54.4%。

### 案例 9.2　伊马替尼 + 紫杉醇的回顾性应用

试验前 4 个队列的数据：

| 队列 | 组合（紫杉醇, 伊马替尼） | n | 应答 | DLT |
|---|---|---|---|---|
| 1 | (60,400) | 3 | 1 | 0 |
| 2 | (80,400) | 3 | 2 | 0 |
| 3 | (80,600) | 3 | 2 | 0 |
| 4 | (100,600) | 3 | 2 | 0 |

问：

1.  crude 应答率是多少？为什么不能直接用 crude 率当作模型估计？
2. 原书报告的模型估计 0.54、0.56、0.45 说明什么？
3. 为什么最终选 (100,600) 而不是 (100,800)？

**答**：

1. 合计 7/12=0.583。Crude 率忽略剂量、毒性、先验和时间–事件结构，只是描述性汇总；模型估计是后验量，依赖 (9.4)/(9.5) 的模型、先验和随访时间假设。
2. 三个估计随数据更新而变化（0.54→0.56→0.45），说明后验不是简单累加 crude 率；0.45 的下降可能来自模型对平台/毒性的重新分配。原书没有给完整后验，不能从表内数字复算这些值。
3. 文献表明 600 mg 已进入剂量–反应平台；800 mg 只增加毒性而不增加疗效。3+3 只看毒性，会继续升到 (100,800)，造成过量。

### 案例 9.3　两种 MTA：为什么 AdptEnc 比贪心好？

情景 1 的真实 ODC=(A2,B4)，但早期数据可能让 (A4,B4) 的疗效估计偶然偏高。问：

1. 贪心设计会怎么做？
2. 为什么它会卡在 (A4,B4)？
3. 规则 (9.11) 如何避免？

**答**：

1. 贪心只要 (A4,B4) 可接受且估计疗效最高，就把后续患者全部送到那里。
2. 一旦患者集中到 (A4,B4)，该组合的样本量增加、估计被“锁定”；其他组合（包括真 ODC (A2,B4)）得不到数据，估计无法纠正。Table 9.5 显示贪心在 (A4,B4) 的选中率 27.1%、患者 31.3%。
3. 规则 (9.11) 在早期阈值接近 1，已试组合很难满足；算法被迫探索未试组合。随着 $n_2$ 增加，阈值下降，才逐渐转向利用。Table 9.5 中 AdptEnc 的 ODC 选中率 36.2%，比贪心 24.1% 高 12.1 个百分点。

---

## 9.6 R 复算

以下脚本 `code/chapter-09.R` 用 base R（R 4.6.0）实跑，输出原样贴入。脚本只做表内算术、PAVA 手算、有效剂量公式的数值反解、区域/邻域计数与规则 (9.11) 的阈值计算；**没有**模拟自适应试验、**没有**拟合保序/局部 logistic/变点模型、**没有**跑 MCMC。因此下文不声称复现了原书的运行特性或后验估计。

```r
# 见 code/chapter-09.R；运行命令：
# Rscript code/chapter-09.R
```

**运行输出**（原样）：

```text
R version: R version 4.6.0 (2026-04-24) 

== 1. PAVA on the five-value example ==
initial: 0.10 0.30 0.20 0.40 0.30 
PAVA   : 0.10 0.25 0.25 0.35 0.35 
expected book answer: 0.10 0.25 0.25 0.35 0.35

== 2. Table 9.1 arithmetic ==
S1 : true OBD dose 4 ; region doses 3,4 
  3+3      selection sum 99.9; patient sum 100.0; region reported 48.6; region from table 48.6
  isotonic selection sum 100.0; patient sum 100.0; region reported 69.0; region from table 69.0
  local    selection sum 100.0; patient sum 100.0; region reported 79.3; region from table 79.3
S2 : true OBD dose 2 ; region doses 1,2 
  3+3      selection sum 100.0; patient sum 100.0; region reported 28.7; region from table 28.7
  isotonic selection sum 100.0; patient sum 100.0; region reported 92.6; region from table 92.6
  local    selection sum 100.0; patient sum 100.2; region reported 88.4; region from table 88.4
S3 : true OBD dose 3 ; region doses 2,3 
  3+3      selection sum 100.0; patient sum 100.0; region reported 72.1; region from table 72.1
  isotonic selection sum 100.0; patient sum 100.4; region reported 74.9; region from table 74.9
  local    selection sum 100.0; patient sum 100.0; region reported 71.4; region from table 71.4
S4 : true OBD dose 4 ; region doses 4,5 
  3+3      selection sum 100.0; patient sum 100.0; region reported 72.4; region from table 72.4
  isotonic selection sum 100.0; patient sum 99.9; region reported 78.0; region from table 78.0
  local    selection sum 100.0; patient sum 100.0; region reported 74.4; region from table 74.4
Note: selection sums need not equal 100 because some trials stop early;
patient percentages should sum to 100 by construction.

== 3. Table 9.2 ODC checks (tox <= 0.30; ties broken by lowest B) ==
S1: max admissible efficacy 0.55 at (A,B) = (3,1); printed target (3,1)
   toxicity at target 0.30; efficacy 0.55; plateau cells 12
S2: max admissible efficacy 0.61 at (A,B) = (3,4); printed target (3,3)
   toxicity at target 0.15; efficacy 0.60; plateau cells 6
S3: max admissible efficacy 0.70 at (A,B) = (3,4); printed target (3,4)
   toxicity at target 0.30; efficacy 0.70; plateau cells 0

== 4. Table 9.3 arithmetic ==
S1: selection sum 100.0; patient sum 75.0; target (A3,B1) selection 75.6, patients 35.1
S2: selection sum 100.0; patient sum 75.1; target (A3,B3) selection 51.3, patients 18.1
S3: selection sum 100.0; patient sum 75.0; target (A3,B4) selection 66.4, patients 23.1

== 5. Table 9.4 ODC checks ==
S1: max admissible efficacy 0.60 at (A,B) = (2,4); printed target (2,4)
   toxicity at target 0.25; efficacy 0.60; toxicity plateau cells 4
S2: max admissible efficacy 0.60 at (A,B) = (3,1); printed target (3,1)
   toxicity at target 0.18; efficacy 0.60; toxicity plateau cells 6

== 6. Table 9.5 arithmetic and AdptEnc - Greedy ==
S1: AdptEnc selection sum 100.0, patient sum 100.1
    Greedy  selection sum 99.8, patient sum 100.0
    target (A2,B4): selection 36.2 vs 24.1 (difference 12.1); patients 17.3 vs 10.2 (difference 7.1)
    greedy trap (A4,B4): selection 27.1, patients 31.3
S2: AdptEnc selection sum 95.5, patient sum 100.0
    Greedy  selection sum 96.2, patient sum 100.1
    target (A3,B1): selection 36.1 vs 29.8 (difference 6.3); patients 16.4 vs 11.4 (difference 5.0)
    greedy trap (A1,B1): selection 22.1, patients 26.5

== 7. Rule (9.11) threshold, N2 = 30 ==
alpha=0.5:  1.0000 0.9129 0.8165 0.7071 0.5774 0.4082 0.1826 0.0000 
alpha=1.0:  1.0000 0.8333 0.6667 0.5000 0.3333 0.1667 0.0333 0.0000 
alpha=2.0:  1.0000 0.6944 0.4444 0.2500 0.1111 0.0278 0.0011 0.0000 
alpha=4.0:  1.0000 0.4823 0.1975 0.0625 0.0123 0.0008 0.0000 0.0000 
n2 values: 0 5 10 15 20 25 29 30 
At alpha=2 the threshold falls from 1.0000 at n2=0 to 0.0011 at n2=29 (0 at n2=30); exploration pressure decays.

== 8. Effective-dose formulas: numerical inversion check ==
toxicity effective doses A: 0.767 1.441 1.993 
toxicity effective doses B: 0.009 0.767 1.441 1.993 
check logit reconstruction A: -1.386 -0.847 -0.405  vs  -1.386 -0.847 -0.405 
check logit reconstruction B: -1.992 -1.386 -0.847 -0.405  vs  -1.992 -1.386 -0.847 -0.405 
efficacy effective doses A: -1.200 -0.482 0.129 
efficacy effective doses B: -1.200 -0.482 0.129 0.632 
check 1-exp(-lam0*T*exp(g*xt)) A: 0.300 0.400 0.500 
check 1-exp(-lam0*T*exp(g*xt)) B: 0.300 0.400 0.500 0.590 
These prior means and lambda0 are teaching values, not reported by the book.

== 9. Stage I zones: anti-diagonals j + l ==
zone 1 : (1,1)  size 1 
zone 2 : (2,1) (1,2)  size 2 
zone 3 : (3,1) (2,2) (1,3)  size 3 
zone 4 : (4,1) (3,2) (2,3) (1,4)  size 4 
zone 5 : (4,2) (3,3) (2,4)  size 3 
zone 6 : (4,3) (3,4)  size 2 
zone 7 : (4,4)  size 1 

== 10. g-degree neighborhood sizes on a 4 x 4 grid ==
g = 1 
     [,1] [,2] [,3] [,4]
[1,]    4    6    6    4
[2,]    6    9    9    6
[3,]    6    9    9    6
[4,]    4    6    6    4
g = 2 
     [,1] [,2] [,3] [,4]
[1,]    9   12   12    9
[2,]   12   16   16   12
[3,]   12   16   16   12
[4,]    9   12   12    9
g = 3 
     [,1] [,2] [,3] [,4]
[1,]   16   16   16   16
[2,]   16   16   16   16
[3,]   16   16   16   16
[4,]   16   16   16   16

== 11. Retrospective trial: crude observed response rates ==
 cohort     combo n resp dlt     crude
      1  (60,400) 3    1   0 0.3333333
      2  (80,400) 3    2   0 0.6666667
      3  (80,600) 3    2   0 0.6666667
      4 (100,600) 3    2   0 0.6666667
Cumulative crude response rate: 7 / 12 = 0.583 
The book's model-based estimates (0.54, 0.56, 0.45) are posterior quantities;
they are not reproduced here because no model was fitted and no posterior was sampled.

Done. No adaptive trial was simulated; no isotonic/local-logistic design was run;
no change-point model was fitted; no MCMC was run. Table transcriptions are checked
for arithmetic only, and effective-dose numbers are explicitly teaching values.
```

**输出解读**：

1. PAVA 输出与原书 p.181 的五个数完全一致。
2. Table 9.1 的 OBD 区域列确实等于对应两格之和；患者百分比合计约 100（99.9–100.4 的偏差来自四舍五入）。
3. Table 9.2 的情景 1 与情景 3 的 ODC 毒性都恰为 .30；若用严格 `<.30`，会错误地排除原书 ODC。情景 2 的“数值最大”是 (A3,B4)（.61），但原书按平台最低剂量选 (A3,B3)（.60）——这验证了 ODC 定义不是简单的 `max(eff)`。
4. Table 9.3 选中率恰好 100，患者数之和约 75（0.1 为四舍五入）。
5. Table 9.5 情景 1 的 AdptEnc−Greedy 差为 12.1 个百分点（选中率）与 7.1 个百分点（患者），与原文一致；情景 2 为 6.3 与 5.0。
6. 规则 (9.11) 的阈值在 $n_2=30$ 时为 0；$\alpha=2$ 时从 1.0000 平滑降到 0.0011（$n_2=29$）。
7. 有效剂量反解是教学数值：给定 $\hat\beta_0=-2,\hat\beta_1=\hat\beta_2=.8$ 与 $\hat\lambda_0=.05,T=13,\hat\gamma_1=\hat\gamma_2=.5$，反解后代回原公式能精确恢复先验概率。这些参数不是原书报告的，不能当作原书结果。
8. 区域 1–7 的大小为 1,2,3,4,3,2,1；$g=1$ 邻域在角、边、内部的大小为 4、6、9。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 9.1　OBD 的定义</div>
<p>A 药 5 档，真实疗效为 $(0.2,0.4,0.6,0.8,0.55)$，真实毒性为 $(0.08,0.12,0.20,0.30,0.40)$，$\overline\pi_T=0.30$。若把“可接受”定义为 $\pi_T\le 0.30$，OBD 是哪一档？若定义为 $\pi_T<0.30$，OBD 又是哪一档？这说明了什么？</p>
<details><summary>展开答案</summary>
<div><p>按 $\le 0.30$，剂量 4 可接受且疗效最高，OBD=4。按严格 `<0.30`，剂量 4 不可接受；在剩余剂量中疗效最高是剂量 3（0.60），OBD=3。说明 OBD 的答案依赖边界约定；写方案时必须明确“上限”是 $\le$ 还是 `<`，否则同一数据会给出不同目标。原书 Table 9.2 的情景 1/3 把毒性恰为 .30 的 ODC 视为可接受，倾向 $\le$ 约定。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.2　PAVA 手算</div>
<p>对 $(0.1,0.3,0.2,0.4,0.3)$ 做等权 PAVA。写出每一步的违例对、合并值与最终序列。若权重改为 $(1,1,2,1,1)$，最终序列会怎样？只要求说明权重会影响结果，不必给出完整计算。</p>
<details><summary>展开答案</summary>
<div><p>等权：先合并 $(0.3,0.2)$ 为 0.25，得 $(0.1,0.25,0.25,0.4,0.3)$；再合并 $(0.4,0.3)$ 为 0.35，得 $(0.1,0.25,0.25,0.35,0.35)$。若第 3 个剂量权重为 2，第一次合并 $(0.3,0.2)$ 的加权平均为 $(0.3\cdot1+0.2\cdot2)/3=0.2333$，后续合并位置与数值都会改变；PAVA 的“加权平均”不是无关紧要的细节，实际实现必须明确权重。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.3　Beta 后验与超限概率</div>
<p>某剂量 $n=6$，$m=2$，先验 $\mathrm{Beta}(0.5,0.5)$，$\overline\pi_T=0.3$。写出后验参数，并用语言解释 $\psi=\Pr(\pi_T>0.3\mid n,m)$ 的含义。若 $\psi=0.62$、$p_T=0.8$，该剂量是否在 $\mathcal A$ 内？</p>
<details><summary>展开答案</summary>
<div><p>后验为 $\mathrm{Beta}(0.5+2,0.5+6-2)=\mathrm{Beta}(2.5,4.5)$。$\psi$ 是“给定这 6 例数据，该剂量真实毒性概率超过 0.3”的后验概率；它不是观测到的 2/6=0.333 的频率。若 $\psi=0.62<0.8$，按 (9.2) 在 $\mathcal A$ 内。注意 $\psi$ 要先经过 PAVA 保序，不能直接拿单点后验与 $p_T$ 比较。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.4　双侧保序的次序约束</div>
<p>为什么不能直接对疗效率做普通 PAVA？双侧保序枚举 $j^*$ 的 $J$ 个位置时，左段和右段分别施加什么约束？若 $j^*=3$、$J=5$，写出两段的约束。</p>
<details><summary>展开答案</summary>
<div><p>普通 PAVA 要求事先知道单调方向（递增或递减）；MTA 的疗效曲线可能先升后降，方向在 $j^*$ 之前未知，所以不能直接套。双侧保序对每个候选 $r$：左段 $1,\ldots,r$ 施加 $\pi_{E,1}\le\cdots\le\pi_{E,r}$；右段 $r+1,\ldots,J$ 施加 $\pi_{E,r+1}\ge\cdots\ge\pi_{E,J}$。$j^*=3$ 时：$\pi_{E,1}\le\pi_{E,2}\le\pi_{E,3}$ 且 $\pi_{E,4}\ge\pi_{E,5}$（注意右段从 $r+1=4$ 开始递减到 5）。然后用 SSE 选 $r^*$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.5　局部 logistic 的决策</div>
<p>两个相邻剂量各 3 例，前一个 0/3、当前 2/3。用“只看方向”的直觉判断 $\Pr(\beta>0\mid\mathcal D)$ 大概高还是低；若 $p_{E1}=0.4,p_{E2}=0.3$，应升、降还是停留？若当前是 1/3、前一个也是 1/3，决策又是什么？</p>
<details><summary>展开答案</summary>
<div><p>0/3→2/3 明显上升，$\Pr(\beta>0)$ 应较高（交互图默认参数下约 0.8 以上），$>0.4$，应递增（若下一档安全）。1/3→1/3 方向不明，后验概率约在 0.4–0.6 附近，可能落在死区或接近边界；按 $0.3$–$0.4$ 的死区规则，若在区间内则停留。关键不是精确数值，而是符号是否可辨；样本量越小，后验越宽，越容易落入死区。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.6　Table 9.1 的算术</div>
<p>验证情景 1 的三个 OBD 区域值：48.6、69.0、79.3 是否等于对应两格选中率之和？情景 2 的 3+3 设计为什么只有 24.4% 选对 OBD，却有 40.0% 选剂量 4？</p>
<details><summary>展开答案</summary>
<div><p>48.6=27.0+21.6；69.0=23.4+45.6；79.3=24.9+54.4。情景 2 的 OBD 是剂量 2（疗效 0.8），但 3+3 只找 MTD：剂量 5 的毒性 .30 仍可接受，3+3 会沿毒性升到高剂量；剂量 4 的疗效 .40 并非最高，但在 3+3 的随机阶段被选中的概率高。3+3 完全不看疗效，所以它“选对 OBD”只是偶然，不是设计目标。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.7　有效剂量反解</div>
<p>毒性模型 (9.4) 中 $\hat\beta_0=-2$、$\hat\beta_1=0.8$。若 A 药某档单药毒性先验 $\hat\pi_T(d_{1,j},0)=0.2$，求 $x_{1,j}$。若另一档 $\hat\pi_T=0.4$，$x_{1,j}$ 是多少？这两个有效剂量的差说明什么？</p>
<details><summary>展开答案</summary>
<div><p>$\operatorname{logit}(0.2)=\log(0.2/0.8)=-1.386$，$x=( -1.386-(-2))/0.8=0.767$。$\operatorname{logit}(0.4)=-0.405$，$x=(-0.405+2)/0.8=1.993$。差为 1.226 个有效剂量单位。它说明：原始 mg 差多少不重要，重要的是单药毒性先验在 logit 尺度上的差；联合模型用这个差来借用单药信息。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.8　平台参数 $\tau$</div>
<p>写出 $\tau=3$、$L=4$ 时，$l=1,2,3,4$ 的 B 药协变量效应。为什么 $\tau=L$ 能表示单调疗效？$\tau=1$ 表示什么？</p>
<details><summary>展开答案</summary>
<div><p>$l=1,2$：$l<\tau$，效应 $\gamma_2\tilde x_{2,l}$；$l=3,4$：$l\ge\tau$，效应固定为 $\gamma_2\tilde x_{2,3}$。$\tau=L=4$ 时，$l=1,2,3$ 用 $\tilde x_{2,l}$，$l=4$ 用 $\tilde x_{2,4}$，仍随剂量递增，等价于单调模型（平台点取在最高档，实际未提前平台）。$\tau=1$ 表示从最低档起就平台，B 药剂量对疗效没有额外作用；这通常与“MTA 无效”或“剂量范围太低”有关，先验不应轻易取 $\tau=1$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.9　区域与关闭规则</div>
<p>4×4 矩阵中，区域号按 $j+l-1$ 划分。列出区域 3 的全部组合。若组合 $(2,2)$ 被关闭，哪些更高组合必须关闭？若 $(3,1)$ 被关闭呢？</p>
<details><summary>展开答案</summary>
<div><p>区域 3：$(3,1),(2,2),(1,3)$。若 $(2,2)$ 关闭，关闭所有 $j'\ge2$ 且 $l'\ge2$ 的组合：$(2,2),(2,3),(2,4),(3,2),(3,3),(3,4),(4,2),(4,3),(4,4)$。若 $(3,1)$ 关闭，关闭所有 $j'\ge3$ 且 $l'\ge1$ 的组合：$(3,1),(3,2),(3,3),(3,4),(4,1),(4,2),(4,3),(4,4)$。注意关闭是“向上闭包”，不是只关当前格。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.10　规则 (9.11) 的算术与直觉</div>
<p>$N_2=30,\alpha=2$。计算 $n_2=0,10,20,29$ 时的阈值。为什么 $n_2=0$ 时阈值是 1，且这对探索有利？若某已试组合的 $\hat\pi_E=0.5$，在 $n_2=20$ 时能否继续被选中？</p>
<details><summary>展开答案</summary>
<div><p>阈值：$n_2=0$ 为 1.0000；10 为 $(20/30)^2=0.4444$；20 为 $(10/30)^2=0.1111$；29 为 $(1/30)^2=0.0011$。$n_2=0$ 时阈值 1，而 $\hat\pi_E\le1$，严格大于 1 不可能，所以已试组合不会被优先重复，算法被迫探索未试剂量。$n_2=20$ 时阈值 0.1111，$\hat\pi_E=0.5>0.1111$，可以继续被选中；但若 $\mathcal A_{g^*}$ 中还有未试剂量，算法会先按步骤 3 的条件判断，只有满足阈值才分配，否则剔除并换下一个。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.11　贪心陷阱的反例</div>
<p>用自己的话解释：为什么“总选当前估计疗效最高的剂量”在 9.4 节会失败，而在普通的单调剂量–疗效试验中未必失败？</p>
<details><summary>展开答案</summary>
<div><p>普通单调试验中，早期估计即使有噪声，剂量越高疗效越好的结构会把患者往高剂量推，错误通常不会系统性地把患者锁在次优点。9.4 节的曲面非单调、组合多、样本少，早期某个次优组合可能偶然估计最高；贪心把患者全送过去，该组合数据变多、估计被固化，其他组合（包括真 ODC）没有数据来纠正。失败机制是“早期错误 + 数据分配正反馈”，不是单纯“贪心不好”。规则 (9.11) 通过强制探索打断这个正反馈。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.12　边界与反例</div>
<p>“OBD 一定是疗效最高的剂量。”这句话对吗？给出一个反例，并说明在什么特殊条件下它才成立。</p>
<details><summary>展开答案</summary>
<div><p>不对。若疗效最高的剂量毒性超过上限，OBD 是安全剂量中疗效最高者（例如情景 3 的剂量 4 疗效 .8 但毒性 .5，OBD 是剂量 3）。即使所有剂量都安全，若疗效在多个剂量并列最高，OBD 取最低剂量，而不是任意一个最高剂量。只有在“疗效严格单调递增且所有剂量都安全”时，OBD 才等于最高剂量；这时 OBD 与 MTD 可能重合，但这是特例，不是定义。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 分子靶向药物 | molecularly targeted agent (MTA) | 作用于特定异常通路，正常组织损伤较小 |
| 最优生物剂量 | optimal biological dose (OBD) | 疗效最高且安全的最低剂量 |
| 最优生物剂量组合 | optimal biological dose combination (ODC) | 两药联合的 OBD 对应物 |
| 最大耐受剂量 | maximum tolerated dose (MTD) | 只以毒性为目标，不考虑疗效平台 |
| 剂量–疗效曲线 | dose-efficacy curve | $\pi_E(x)$ 随剂量的变化 |
| 剂量–毒性曲线 | dose-toxicity curve | $\pi_T(x)$ 随剂量的变化 |
| 平台 | plateau | 剂量增加而疗效/毒性不再显著变化 |
| 伞形曲线 | umbrella-shaped curve | 先升后降的单峰曲线 |
| 非单调 | non-monotonic | 不满足随剂量一直上升/下降 |
| 标准化剂量 | standardized dose | 均值 0、标准差 0.5 的模型坐标 |
| 有效剂量 | effective dose | 由单药先验反解出的模型坐标 |
| 单药先验 | single-agent prior | 联合前已获得的毒性/疗效信息 |
| Beta–二项模型 | beta-binomial model | 二项似然 + Beta 先验 |
| 后验超限概率 | posterior exceedance probability | $\Pr(\pi_T>\overline\pi_T\mid data)$ |
| 可接受剂量集 | admissible dose set | 满足毒性（及疗效）要求的剂量集合 |
| 保序回归 | isotonic regression | 把估计投影到单调序列 |
| 相邻违例合并算法 | pool adjacent violators algorithm (PAVA) | 保序回归的常用算法 |
| 双侧保序回归 | double-sided isotonic regression | 左右两段分别递增/递减 |
| 单峰 | unimodal | 只有一个最大值 |
| 众数 | mode | 曲线最大值位置 |
| 局部线性 logistic | local linear logistic model | 只用当前及相邻剂量的回归 |
| 斜率符号 | sign of slope | 判断曲线上升/下降的关键 |
| 死区 | dead zone | $p_{E2}$ 到 $p_{E1}$ 之间的停留区 |
| 比例风险模型 | proportional hazards model | 协变量乘在基线风险上 |
| 基线风险 | baseline hazard | $\lambda_0(t)$ |
| 平台参数 | plateau parameter $\tau$ | MTA 疗效不再增加的剂量档 |
| 多项先验 | multinomial prior | $\tau$ 的离散先验 |
| 时间–事件结局 | time-to-event outcome | 用 $t_E$ 而非二元应答 |
| 评估窗 | assessment window | $(0,T]$ 的随访期 |
| 区域递增 | zone escalation | 阶段 I 沿对角线分区升剂量 |
| 关闭 | close | 剂量/更高剂量不再用于启动阶段 |
| 重新开放 | reopen | 累积数据显示安全后恢复 |
| 变点模型 | change-point model | 超过阈值后 logit 固定 |
| 变点线 | change line | $\beta_0+\beta_1x_1+\beta_2x_2=\omega$ |
| 平台毒性概率 | plateau toxicity probability | $e^\omega/(1+e^\omega)$ |
| 二次 logistic 模型 | quadratic logistic model | 含 $x_1^2,x_2^2$ 的疗效模型 |
| 弱信息先验 | weakly informative prior | Cauchy/Gamma 等正则化先验 |
| 导入期 | run-in period | 阶段 I 的探索期 |
| $g$ 度邻域 | $g$-degree neighborhood | 与当前剂量差不超过 $g$ 档 |
| $g$ 度可接受集 | $g$-degree admissible set | 邻域内的安全组合 |
| 探索–利用困境 | exploration vs exploitation | 学习曲面 vs 集中治疗 |
| 贪心设计 | greedy design | 总选当前估计最优的组合 |
| 剂量黏性 | dose stickiness | 算法卡在次优剂量 |
| 运行特性 | operating characteristics | 选中率、患者分配等模拟指标 |
| 选中率 | selection percentage | 试验结束选某剂量/组合的频率 |
| OBD 区域 | OBD region | 可接受集中疗效最高的两个剂量 |
| 早期停止 | early termination | 所有组合不可接受时终止 |
| 四舍五入 | rounding | 表内合计偏离 100 的常见原因 |

---

## 易错点

1. **把 OBD 当成“疗效最高的剂量”**。错在漏掉“安全”和“最低”两个条件。正确：先筛安全，再找疗效最高，再在并列最高中取最低。
2. **把 MTD 当成 OBD**。MTD 只由毒性定义；当疗效在 MTD 之前已平台时，MTD 不是 OBD，甚至可能是有害的过量。
3. **假定 $\pi_E(x)$ 单调**。MTA 的典型特征就是平台/伞形；3+3 的隐含单调假设是它在 9.2 节失败的根本原因。
4. **把 $\psi_j$ 当成观测毒性率 $m_j/n_j$**。$\psi_j$ 是后验超限概率，含先验与样本量；小样本时两者差别很大。
5. **跳过 PAVA 直接用 $\psi_j$ 与 $p_T$ 比较**。原书要求先对 $\psi_1,\ldots,\psi_J$ 做保序回归，再定义 $\mathcal A$；否则相邻剂量的非单调噪声会破坏可接受集的形状。
6. **把双侧保序的 $r^*$ 当成“真实众数的后验概率”**。$r^*$ 是 SSE 最小的候选，不是贝叶斯模型选择；原书没有给 $r$ 先验。
7. **在双侧保序中把右段也写成递增**。右段必须是递减（$\pi_{E,r+1}\ge\cdots\ge\pi_{E,J}$）；左右两段在 $r$ 处形成峰值。
8. **局部 logistic 只看两个剂量就要求精确参数**。目标是斜率符号，不是精确幅度；样本量小、后验宽是正常的代价。
9. **把 $p_{E1},p_{E2}$ 设得太近**。死区太窄会导致剂量在噪声中来回跳动；原书建议 $p_{E1}$ 比 $p_{E2}$ 大 10%–20%。
10. **忘记防振荡规则**。若 $j$ 已是最大值，算法可能在 $j$ 与 $j+1$ 间振荡；递增前检查 $\Pr(\beta>0\mid\mathcal D(j+1))<p_{E2}$。
11. **把 Table 9.1 的“患者（%）”当成“正确分配到 OBD 的比例”**。它是每个剂量的平均患者比例；局部回归可能把更多患者分到高毒剂量。
12. **认为选中率合计必须 100**。早期停止、未选任何剂量、四舍五入都会让合计略低于/高于 100；Table 9.5 情景 2 的 95.5 就是例子。
13. **把 (9.4) 的有效剂量当成原始 mg**。$x_{1,j},x_{2,l}$ 是 logit 坐标；原始剂量通过单药先验映射进来。
14. **在 (9.4) 中加入交互项**。早期试验样本量不足以可靠估计 $\beta_3$；局部拟合不需要全局交互。
15. **把 $\tau$ 的先验取成平坦**。原书经验：平坦先验常导致剂量卡在低档；递增 $\varrho$ 鼓励探索，但四个数之和 1.01，需归一化。
16. **把 (9.6) 与 9.4 节的超限概率条件当成同一个式子**。两者在 $p_T=.6$ 时不等价；本讲按上下文分别说明。
17. **把 ODC 的“平台最低剂量”忽略，直接取 max(eff)**。Table 9.2 情景 2 的 (A3,B4) 疗效 .61 高于 (A3,B3) 的 .60，但后者才是原书 ODC，因为前者在平台内且剂量更高。
18. **把 $g$ 度邻域当成“只能升一档”**。$\mathcal N_g$ 允许在 $|j'-j|\le g$ 且 $|l'-l|\le g$ 内选，但步骤 2 另加 $(j^*-j)+(l^*-l)\le1$ 的合计升幅约束；两者是不同的限制。
19. **把规则 (9.11) 的阈值当成固定 0.5**。它随 $n_2$ 从 1 衰减到 0，$\alpha$ 控制速度；早期阈值接近 1 是为了强制探索。
20. **认为贪心失败是因为“贪心算法不好”**。真正机制是早期错误被患者集中分配固化；在单调、单变量、样本充足的情形，贪心未必失败。
21. **把模拟选中率当成设计保证**。50%–80% 的选中率意味着仍有 20%–50% 选错；模拟是运行特性的近似，不是数学证明。
22. **声称复现了原书 MCMC/模拟**。本讲只做表内算术与公式反解；没有拟合模型、没有跑 MCMC、没有模拟自适应试验。

---

## 原书问题与教程处理

以下编号接续全书问题清单（第 8 章止于 88）。

89. **p.187 Table 9.1 情景 3 局部回归患者行**：剂量 4 的数值印成 `21`，而同表其他患者百分比均保留一位小数；应为 `21.0`。教程按 21.0 使用，R 复算患者合计 100.0；若按 21 也几乎不影响。
90. **p.193 式 (9.6) 与 9.4 节安全条件符号不一致**：式 (9.6) 写 $\Pr(\pi_T<\overline\pi_T)>p_T$，而 9.4 节 (9.10) 与阶段 II 写 $\Pr(\pi_T>\overline\pi_T\mid\mathcal D)<p_T$。当 $p_T=.6$ 时两者不等价（前者要求低于上限的概率 >.6，后者只要求超限概率 <.6）。教程按上下文分别标注，不把它们当成同一条件。
91. **p.195 Table 9.3 缺少行列标签**：原表只列 12 个数字，没有说明行是 B=4,3,2,1、列是 A=1,2,3。教程按 Table 9.2 的数值对应关系补上行列标签；若读者按其他方向读，ODC 位置会错。
92. **p.194 Table 9.2 情景 1/3 的 ODC 毒性恰为 .30**：正文说“毒性概率小于预先设定的上限 $\overline\pi_T$”，但表中 ODC 的毒性等于 .30。教程按“$\le$”约定解释；若按严格 `<`，原书粗体 ODC 会被判为不可接受。方案应明确边界。
93. **p.195 情景 2 的文字与 ODC 位置**：正文说“剂量–疗效曲线在药物 B 的第 2 个剂量水平之后进入平台”，而 ODC 粗体在 (A3,B3)。按“平台最低剂量”定义，B3 是平台起点，文字“after level 2”应理解为“从第 3 档起平台”；读者容易误以为 ODC 是 B2。
94. **p.191 有效剂量公式的文字**：原文说“$\hat\beta_0$ 与 $\hat\beta_1$ 分别是 $\beta_0$ 与 $\beta_1$ 的先验均值”，但 $x_{2,l}$ 的公式还用了 $\hat\beta_2$；应说 $\hat\beta_0,\hat\beta_1,\hat\beta_2$ 都是先验均值。这是符号遗漏，不影响公式本身。
95. **p.191 $\tau$ 的先验 $\varrho=(0.14,0.20,0.28,0.39)$ 之和为 1.01**：作为多项分布概率应归一化；原书未说明是四舍五入还是笔误。教程在代码/解释中显式归一化。
96. **p.196 备选光滑毒性模型写法有歧义**：原书写作 $\pi_T=\omega\operatorname{logit}^{-1}(\cdot)$，若 $\omega$ 只是乘在概率上，平台值会随 $\omega$ 缩放，而不是“达到 $\omega$ 后固定”。教程以变点模型 (9.8) 为准，并注明这句话的歧义。
97. **p.181 PAVA 的实际权重未说明**：例子用等权 1，但正文只说“加权平均”，没有给出实际设计中的权重（样本量、后验方差或固定权重）。教程演示用等权，并明确标注这是原书手算例的设定。
98. **p.202 Table 9.5 情景 2 选中率合计 95.5/96.2**：低于 100，原书未解释。教程不补 “None” 列，也不把差额说成算术错误；可能来自早期停止、未选任何组合或四舍五入。患者百分比合计约 100，说明分配本身完整。
99. **p.193 式 (9.6) 的疗效条件 (9.7) 使用示性函数**：当 $n<N/2$ 时右边为 0，条件自动成立；原书没有明确说明“这会在前半段完全关闭疗效筛选”，读者可能误以为疗效条件从试验一开始就生效。教程在 9.3.4 明确解释。
100. **p.199 步骤 3 的 $(j^*,l^*)$ 未试/已试分支**：文字较长，容易漏掉“若 $\mathcal A_{g^*}$ 中所有剂量都已试过，则直接分配”这一分支。教程在算法步骤中保留完整分支，并说明其作用。

---

## 复习清单

- [ ] 我能用一句话说出 OBD、ODC、MTD 的区别。
- [ ] 我能举出 MTA 疗效平台/伞形的至少两个真实例子（PTK/ZK、伊马替尼、Postel-Vinay 队列）。
- [ ] 我能写出 Beta–二项模型、后验 (9.1) 与 $\psi_j$ 的公式。
- [ ] 我能手算 PAVA 的五值例子，并说明权重未定义的问题。
- [ ] 我能说明可接受集 $\mathcal A$ 的定义与起始全剂量可接受的条件。
- [ ] 我能写出双侧保序的左右段约束 (9.3) 与 SSE 选择 $r^*$。
- [ ] 我能解释为什么保序设计需要第 3(c) 步的强制探索。
- [ ] 我能写出局部 logistic 模型、Cauchy 先验与 $\Pr(\beta>0\mid\mathcal D)$ 的决策规则。
- [ ] 我能说明 $p_{E1},p_{E2}$ 死区与防振荡规则。
- [ ] 我能复述 Table 9.1 四个情景的 OBD 与三种设计的选中率差异。
- [ ] 我能解释 3+3 在情景 2/3 失败的原因。
- [ ] 我能写出毒性模型 (9.4) 并说明为什么没有交互项。
- [ ] 我能由单药毒性先验反解 $x_{1,j},x_{2,l}$。
- [ ] 我能写出带 $\tau$ 的疗效风险模型、生存函数与 (9.5)。
- [ ] 我能说明 $\tau=L$ 与 $\tau=1$ 的含义。
- [ ] 我能写出疗效侧有效剂量公式，并知道它由两次对数推导。
- [ ] 我能说明 $\varrho$ 递增先验的理由和 1.01 的归一化问题。
- [ ] 我能画出/解释阶段 I 的区域划分（Figure 9.2）。
- [ ] 我能写出阶段 II 的可接受条件 (9.6)/(9.7)，并指出符号不一致。
- [ ] 我能说明候选集 $\mathcal Z_n\cup\mathcal B$ 与“MTA 剂量最低”的并列规则。
- [ ] 我能写出变点毒性模型 (9.8)、变点线与平台概率。
- [ ] 我能写出二次疗效模型 (9.9) 与各先验。
- [ ] 我能解释 $g$ 度邻域、$\mathcal A_g$、$g^*$ 的定义。
- [ ] 我能写出规则 (9.11) 并说明 $\alpha$ 的作用。
- [ ] 我能解释贪心设计卡在 (A4,B4)/(A1,B1) 的机制。
- [ ] 我能复述 Table 9.2/9.3 的 ODC 与选中率，并知道情景 2 的“平台最低剂量”细节。
- [ ] 我能复述 Table 9.4/9.5 的 AdptEnc−Greedy 差异（12.1/7.1 与 6.3/5.0）。
- [ ] 我能指出 Table 9.5 情景 2 合计 95.5/96.2 的原因不确定，不自行补列。
- [ ] 我能说明本讲的 R 脚本做了什么、没做什么。
- [ ] 我能说出至少三个“不能从表内数字复算”的量（后验估计、MCMC、模拟运行特性）。

---

> **下一讲**：[第 10 章　两周期剂量优化](10-two-cycle-doses.html) —— 从“一个治疗周期的剂量”走向“两个周期如何分配剂量”，讨论同一患者在不同周期的累积毒性、迟发毒性与动态剂量调整。
