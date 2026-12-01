# 第 25 章　检验多重假设的自适应试验：含组合检验的闭合检验程序

> **本讲范围**：原书第 25 章，印刷页 472–475（PDF 物理页 497–500），译本 `chapter36.html`。这一章只有四页，却是后面四章（无缝 Ⅱ/Ⅲ 期、自适应多臂、富集、个案研究）的**总装车间**：把第 20 讲的闭合检验程序（CTP）与第 22–23 讲的组合检验拼在一起，得到一套既控制族 Ⅰ 类错误、又允许期中改设计的程序。
>
> **两处原文笔误**（详见问题记录 122–123）：
> 1. §25.1 写 $H_j:\theta\le0$，漏了下标 $j$。按上下文应为 $H_j:\theta_j\le0$，$j=1,\ldots,p$。
> 2. §25.2 提前停止的例子写 $H_2:\theta_1\le0$；既然是“两种疗法与对照比较”，第二个原假设应为 $H_2:\theta_2\le0$。
>
> **译本情况**：`chapter36.html` 的双语块保留了文字，但大部分行内公式与表 25.1 的排版不完整；本讲以 PDF 印刷页 472–475 逐段核对，公式按原书重建。原书这一章没有编号公式，本讲为引用方便使用 `(T25.x)` 教学编号，并在首次出现处说明。
>
> **数值说明**：本章原书没有给出可复算的数据集；文中的闭合检验表、提前停止例子与 Lehmacher–Wassmer 轨迹都是**教学构造，非原书数据**。所有数值由 `code/chapter-25.R` 在 R 4.6.0 下实际运行得到。

## 学习目标

读完这一讲，你应该能够：

1. 说明为什么“多个假设 × 多次分析”是两层多重性问题，并写出强控制 FWER 的定义。
2. 列出多臂、无缝 Ⅱ/Ⅲ 期、富集、优效性/非劣效性四类应用，指出每类的元素假设与交集假设。
3. 写出交集假设 $H_J=\bigcap_{j\in J}H_j$，并解释拒绝 $H_J$ 到底意味着什么。
4. 陈述闭合检验程序的两步构造，并用“所有真假设的交集”证明它强控制 FWER。
5. 对 $p=3$ 画出七个交集假设的格结构，写出拒绝 $H_1$、$H_2$、$H_3$ 各自需要的四个门槛。
6. 用固定权重的加权反正态组合检验构造 $H_J$ 的局部检验，并说明为什么权重必须在设计阶段固定。
7. 用 Bonferroni、Simes 与 Dunnett 三种方式得到阶段 $k$ 的交集 P 值，并说明 Simes 的正依赖条件。
8. 定义并计算闭合检验的调整 P 值 $\tilde P_j$，解释为什么取最大值而不是最小值。
9. 在一个 $p=3$、$K=2$ 的完整工作表中，从阶段 P 值走到交集 P 值、组合 P 值、调整 P 值与最终判定。
10. 解释舍弃一个假设后，为什么把 $P_{12}^{(3)}$ 重定义为 $P_2^{(3)}$ 仍然合法，以及这样做与“把 P 值设为 1”的区别。
11. 用反卡方组合检验推导提前停止的临界值 $0.0038$，并判断什么时候拒绝是“不可避免”的。
12. 写出 Lehmacher–Wassmer 的累积统计量 $\tilde Z_{k,J}$ 与边界 $b_k$，说明它怎样在期中拒绝交集假设并触发闭合判定。
13. 识别本章最常见的错误：把交集拒绝当成元素拒绝、看到数据后才选权重、在任意依赖下滥用 Simes、把 $z_\alpha$ 当成期中边界。

## 先修检查

这一讲默认你已经掌握以下内容；不熟悉时先回到对应讲次：

- **FWER、Bonferroni、Simes 与闭合检验**：第 20 讲 §20.2–20.4。特别是定理 20.1 的证明，以及 Simes 需要正相关/TP2 条件的警告。
- **组合检验与条件不变性**：第 22–23 讲。你需要知道在零假设下，各阶段 P 值独立且服从 $U(0,1)$（离散时随机地大于均匀分布），固定权重 $w_k$ 的组合统计量才有已知零分布。
- **加权反正态组合检验**：第 23 讲 (23.3)。权重满足 $w_1^2+\cdots+w_K^2=1$，组合 P 值为 $1-\Phi\{\sum_k w_k\Phi^{-1}(1-P^{(k)})\}$。
- **成组序贯边界**：第 5、8、12 讲。期中的 $b_k$ 不是普通 $z_\alpha$；它要满足整个序贯程序的 Ⅰ 类错误为 $\alpha$。
- **Dunnett 检验**：第 21 讲 §21.4。多臂试验中，多个治疗组对同一对照的比较具有相关性；Dunnett 利用这种相关性，比 Bonferroni 更有力。
- **R 的正态与卡方分布**：`pnorm`、`qnorm`、`qchisq`；本讲还用 `mvtnorm` 计算 $K=4$ 的 Pocock 边界。

**如果只记得一句话**：闭合检验负责“多个假设之间怎么分错误”，组合检验负责“一个假设跨多次分析怎么合并证据”；两者相乘，就得到自适应多重检验的骨架。

---

## 25.1 多重假设与自适应为什么会相遇

### 25.1.1 四个典型场景

原书在 §25.1（印刷页 472）列出四类问题。它们的共同点是：**同一个试验里有多个原假设，而且试验期间允许根据累积数据改变设计**。

| 场景 | 元素假设 | 交集假设的例子 | 常用局部检验 |
|---|---|---|---|
| 多臂试验：$p$ 种疗法与同一对照比较 | $H_j:\theta_j\le0$ | $H_{12}$：疗法 1 与 2 都不优于对照 | Dunnett（利用共同对照的相关性） |
| 无缝 Ⅱ/Ⅲ 期：先选剂量，再确证 | $H_j$：剂量 $j$ 不优于对照 | $H_{J}$：$J$ 中所有剂量都不优于对照 | 组合检验 + 闭合；第 26 讲 |
| 富集试验：整体人群与亚组 | $H_j$：亚组 $j$ 无效应 | $H_{12}$：两个亚组都无效应 | Simes/Bonferroni；第 28 讲 |
| 优效性/非劣效性 | $H_1$：不优效；$H_2$：非劣效不成立 | $H_{12}$：两者都不成立 | 组合检验；Wang et al. (2001) |

在每一种场景里，期中都可能发生“舍弃一个假设”或“增加样本量”：
- 多臂试验中，某个治疗组因无效或已证明优效而被剔除；
- 无缝 Ⅱ/Ⅲ 期中，Ⅱ 期结束后只把一个剂量带入 Ⅲ 期；
- 富集试验中，某个亚组被剔除，剩余亚组增加样本量；
- 优效性/非劣效性试验中，焦点从优效性转向非劣效性，并增加样本量。

**作者观点**：这些调整不是彼此独立的“技巧”，而是同一套闭合检验程序的不同实例。第 26–29 讲会反复使用本章的框架。

### 25.1.2 两层多重性

一个自适应试验同时有两层多重性：

1. **假设层**：$p$ 个元素假设 $H_1,\ldots,H_p$，以及它们的 $2^p-1$ 个交集。
2. **分析层**：每个假设在 $K$ 次分析中要被反复查看。

如果只控制其中一层，另一层会膨胀 Ⅰ 类错误。例如：
- 只对每个 $H_j$ 做 $\alpha$ 水平的成组序贯检验，忽略 $p$ 个假设 → 假设层膨胀；
- 只做 Bonferroni，把每个 $H_j$ 的**每次分析**都按 $\alpha/p$ 做普通检验，却不使用成组序贯边界 → 分析层膨胀；若把 Bonferroni 与正确的 GS 边界结合，分析层可以控制，但通常比“闭合 + 组合”更保守；
- 对每个交集假设分别做 $\alpha$ 水平的成组序贯检验，再用闭合原则组合 → 两层都控制。

本章的程序就是第三种。**关键不是把 $\alpha$ 切成更小的块，而是对每个交集假设都做一个水平 $\alpha$ 的局部检验，然后要求“所有包含 $j$ 的交集都被拒绝”才拒绝 $H_j$。**

> **教学补充**：这看起来很奇怪——每个局部检验都用完整的 $\alpha$，为什么总体还能控制？答案是闭合原则的“全称要求”把错误率压了回去。第 25.2 节的证明会说明：只要有一个真假设被拒绝，所有真假设的交集 $H_T$ 就必须已经被拒绝；而 $H_T$ 的局部检验只有 $\alpha$ 的错误率。

### 25.1.3 记号与目标

设：
- $p$ 个元素假设 $H_j:\theta_j\le0$，$j=1,\ldots,p$；备择为 $\theta_j>0$。
- 试验有 $K$ 次分析；前 $K-1$ 次分析之间允许自适应改变。
- 对每个子集 $J\subseteq\{1,\ldots,p\}$，交集假设
$$
H_J=\bigcap_{j\in J}H_j.
$$
- 对每个 $H_J$ 和每次分析 $k$，有一个阶段 P 值 $P_J^{(k)}$；最终用固定权重 $w_1,\ldots,w_K$ 把各阶段 P 值组合起来。

目标：对所有可能的真实参数配置 $\theta=(\theta_1,\ldots,\theta_p)$，
$$
\Pr_\theta\{\text{拒绝某个真的 }H_j\}\le\alpha.
$$
这就是强控制 FWER。注意“某个”是对所有真假设取并集；不是只控制“全部为真”的弱控制。

> **术语提醒**：原书把 $H_j$ 叫作 simple hypothesis。这里的“simple”是“单个/元素”的意思，不是数理统计中“简单假设 = 点假设”的意思。本讲统一叫**元素假设**（elementary hypothesis），以免混淆。

---

## 25.2 闭合检验：先把“多重”化成“交集”

### 25.2.1 交集假设的含义

对 $J\subseteq\{1,\ldots,p\}$，
$$
H_J=\bigcap_{j\in J}H_j
$$
表示“$J$ 中所有处理都没有效果”。例如：
- $H_{12}=H_1\cap H_2$：疗法 1 和疗法 2 都不优于对照；
- $H_{123}=H_1\cap H_2\cap H_3$：三种疗法都不优于对照；
- $H_{\{j\}}=H_j$：单个元素假设本身。

**拒绝 $H_J$ 的含义**：$J$ 中**至少有一个**处理有效，即至少有一个 $\theta_j>0$。它并不告诉你具体是哪一个。要确定是哪一个，需要闭合原则的“所有包含 $j$ 的交集都被拒绝”。

> **常见误解**：把“拒绝 $H_{123}$”理解成“三个假设都被拒绝”。恰恰相反：$H_{123}$ 是三个都无效应；拒绝它只说明“至少一个有效”。三个都拒绝需要分别检查每个 $H_j$ 的所有超集。

### 25.2.2 闭合检验程序与定理

**构造（两步）**：

1. 对每个交集假设 $H_J$，构造一个水平 $\alpha$ 的检验。只要 $H_J$ 为真，拒绝 $H_J$ 的概率不超过 $\alpha$。
2. 对每个元素假设 $H_j$，当且仅当**所有包含 $j$ 的 $J$** 都满足 $H_J$ 被拒绝时，拒绝 $H_j$。

用公式写：
$$
\text{拒绝 }H_j
\iff
\text{对所有 }J\subseteq\{1,\ldots,p\}\text{ 且 }j\in J,\ H_J\text{ 被拒绝}.
\tag{T25.1}
$$

**定理（Marcus–Peritz–Gabriel, 1976）**：若每个局部检验都是水平 $\alpha$ 的，则上述程序强控制 FWER 于 $\alpha$。

**证明**：固定真实参数 $\theta$，令
$$
T=\{j:H_j\text{ 为真}\}
$$
为所有真假设的下标集合。若程序犯了一个族错误，即拒绝了某个 $j\in T$ 的 $H_j$，那么按 (T25.1)，所有包含 $j$ 的交集假设都被拒绝，特别是 $H_T=\bigcap_{j\in T}H_j$ 被拒绝。但 $H_T$ 本身为真（它是所有真假设的交集）。于是
$$
\Pr_\theta\{\text{族错误}\}
\le \Pr_\theta\{\text{拒绝 }H_T\}
\le \alpha.
$$
证毕。$\square$

这个证明不要求各假设独立，也不要求各交集检验之间有任何单调性。它只要求：**每个局部检验各自控制水平 $\alpha$**。这就是闭合原则的力量，也是它能把“多重性”与“适应性”分开处理的原因。

### 25.2.3 $p=3$ 的四个门槛

当 $p=3$ 时，要拒绝 $H_1$，需要同时拒绝：
$$
H_1,\quad H_{12},\quad H_{13},\quad H_{123}.
$$
要拒绝 $H_2$：
$$
H_2,\quad H_{12},\quad H_{23},\quad H_{123}.
$$
要拒绝 $H_3$：
$$
H_3,\quad H_{13},\quad H_{23},\quad H_{123}.
$$

注意 $H_{123}$ 是三者共同的门槛：如果三个假设的联合检验不显著，那么谁也拒绝不了。反过来，如果 $H_{123}$、$H_{12}$、$H_{13}$ 都被拒绝，那么 $H_1$ 可以被拒绝，即使 $H_2$ 或 $H_3$ 本身没有被拒绝。这正是闭合程序比 Bonferroni 更有力的地方。

原书表 25.1 给出 $K=4$、$p=3$ 的工作表：七行（$H_1,H_2,H_3,H_{12},H_{13},H_{23},H_{123}$）乘以四个阶段的 P 值，再加一列组合 P 值。它的作用不是让你背表，而是提醒：**每个交集在每个分析点都要有一个 P 值**；只算最终一次分析，无法做期中判定。下面先用 $K=2$ 的数值算例把这张表填满，$K=4$ 的 Lehmacher–Wassmer 轨迹见 §25.7。

### 25.2.4 交互图：闭合的格结构

**图 25.1** 把七个交集假设画成一个格（Hasse 图）。勾选“被拒绝”的节点，图会即时告诉你哪些元素假设可以通过闭合门槛。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 25.1　闭合检验的七个交集假设（p = 3）</p>
    <p class="viz-sub">勾选被拒绝的交集假设；元素假设只有在“所有包含它的交集”都被勾选时才被拒绝。图示为逻辑结构，不是原书图；默认状态对应案例 25.1 的教学算例。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls" id="f251-controls">
      <div class="ctl"><label><input type="checkbox" id="f251-h1" checked> $H_1$</label></div>
      <div class="ctl"><label><input type="checkbox" id="f251-h2"> $H_2$</label></div>
      <div class="ctl"><label><input type="checkbox" id="f251-h3"> $H_3$</label></div>
      <div class="ctl"><label><input type="checkbox" id="f251-h12" checked> $H_{12}$</label></div>
      <div class="ctl"><label><input type="checkbox" id="f251-h13" checked> $H_{13}$</label></div>
      <div class="ctl"><label><input type="checkbox" id="f251-h23"> $H_{23}$</label></div>
      <div class="ctl"><label><input type="checkbox" id="f251-h123" checked> $H_{123}$</label></div>
    </div>
    <div id="f251-fig"></div>
    <div class="viz-readout prose" id="f251-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch dot" style="background:var(--series-1)"></span>已拒绝</span>
      <span class="item"><span class="swatch dot" style="background:var(--surface-2);border:1px solid var(--line-strong)"></span>未拒绝</span>
    </div>
  </div>
</div>
<script>
(function () {
  var nodes = [
    { id: "h123", label: "H₁₂₃", x: 0.50, y: 0.90, set: [1, 2, 3] },
    { id: "h12",  label: "H₁₂",  x: 0.24, y: 0.60, set: [1, 2] },
    { id: "h13",  label: "H₁₃",  x: 0.50, y: 0.60, set: [1, 3] },
    { id: "h23",  label: "H₂₃",  x: 0.76, y: 0.60, set: [2, 3] },
    { id: "h1",   label: "H₁",   x: 0.12, y: 0.18, set: [1] },
    { id: "h2",   label: "H₂",   x: 0.50, y: 0.18, set: [2] },
    { id: "h3",   label: "H₃",   x: 0.88, y: 0.18, set: [3] }
  ];
  var byId = {};
  nodes.forEach(function (n) { byId[n.id] = n; });
  var edges = [
    ["h123", "h12"], ["h123", "h13"], ["h123", "h23"],
    ["h12", "h1"], ["h12", "h2"],
    ["h13", "h1"], ["h13", "h3"],
    ["h23", "h2"], ["h23", "h3"]
  ];
  var host = document.getElementById("f251-fig");
  var readout = document.getElementById("f251-readout");

  function checked(id) {
    var el = document.getElementById("f251-" + id);
    return !!(el && el.checked);
  }

  function draw() {
    var chart = new window.Sequential.Chart(host, {
      height: 380,
      xDomain: [0, 1], yDomain: [0, 1],
      xTicks: 0, yTicks: 0,
      xFormat: function () { return ""; },
      yFormat: function () { return ""; },
      margin: { top: 8, right: 8, bottom: 8, left: 8 }
    });
    chart.setScales([0, 1], [0, 1]).axes();

    edges.forEach(function (e) {
      var a = byId[e[0]], b = byId[e[1]];
      chart.line([[a.x, a.y], [b.x, b.y]], {
        color: "var(--line-strong)", width: 2
      });
    });

    nodes.forEach(function (n) {
      var on = checked(n.id);
      chart.dots([[n.x, n.y]], {
        color: on ? "var(--series-1)" : "var(--surface-2)",
        r: 25, ring: false
      });
      chart.label(n.x, n.y, n.label, {
        anchor: "middle", dy: 5,
        color: on ? "#ffffff" : "var(--ink-3)"
      });
    });

    var rejected = nodes.filter(function (n) { return checked(n.id); });
    var names = rejected.map(function (n) { return n.label; });
    var lines = [];
    lines.push("<strong>已拒绝的交集：</strong>" +
      (names.length ? names.join("、") : "无") + "。");

    [1, 2, 3].forEach(function (j) {
      var need = nodes.filter(function (n) { return n.set.indexOf(j) >= 0; });
      var missing = need.filter(function (n) { return !checked(n.id); });
      if (missing.length === 0) {
        lines.push("<strong>H" + j + "：可以拒绝</strong>（所有超集都已拒绝）。");
      } else {
        lines.push("H" + j + "：不能拒绝；还缺 " +
          missing.map(function (n) { return n.label; }).join("、") + "。");
      }
    });
    readout.innerHTML = lines.join("<br>");
  }

  nodes.forEach(function (n) {
    var el = document.getElementById("f251-" + n.id);
    if (el) el.addEventListener("change", draw);
  });
  (window.__viz = window.__viz || []).push(function () {
    if (!host || !window.Sequential) return;
    var panel = host.closest("[data-viz]");
    if (panel) panel.__redraw = draw;
    draw();
  });
})();
</script>
```

**读图要点**：
- 默认勾选 $H_1,H_{12},H_{13},H_{123}$，所以 $H_1$ 可以拒绝；$H_2$ 缺 $H_2,H_{23}$，$H_3$ 缺 $H_3,H_{23}$，都不能拒绝。
- 试试只勾 $H_{123}$：三个元素假设都不能拒绝。$H_{123}$ 是共同门槛，但单独跨过它不够。
- 试试勾 $H_{12},H_{23},H_{123}$ 但不勾 $H_2$：$H_2$ 仍不能拒绝；它自己的局部检验也必须跨过。
- 图里允许出现“逻辑上不闭合”的勾选组合（例如 $H_{12}$ 被拒绝但 $H_1$ 没有）。这正说明闭合程序不要求交集检验之间单调；它只要求每个局部检验各自有效。

---

## 25.3 用自适应组合检验做局部检验

### 25.3.1 元素假设的跨阶段组合

设 $P_j^{(k)}$ 是仅用第 $k$ 阶段数据检验 $H_j$ 的 P 值。若用固定权重 $w_1,\ldots,w_K$（满足 $\sum_k w_k^2=1$）的加权反正态组合检验，则 $H_j$ 的整体 P 值为
$$
C(P_j^{(1)},\ldots,P_j^{(K)})
=1-\Phi\left(\sum_{k=1}^K w_k\,\Phi^{-1}(1-P_j^{(k)})\right).
\tag{T25.2}
$$
令 $Z_j^{(k)}=\Phi^{-1}(1-P_j^{(k)})$，则 $C=1-\Phi(\sum_k w_kZ_j^{(k)})$。在零假设下，若各阶段 P 值独立且服从 $U(0,1)$，则 $\sum_k w_kZ_j^{(k)}\sim N(0,1)$，所以 $C\sim U(0,1)$。这就是组合检验的“零分布账本”。

> **教学编号说明**：原书这一章的公式没有编号。本讲的 (T25.1)–(T25.8) 是为了引用方便；不要把它们当成原书编号。

### 25.3.2 交集假设的阶段 P 值

对给定的 $J$，先在第 $k$ 阶段用**元素 P 值** $P_j^{(k)}$（$j\in J$）构造一个检验 $H_J$ 的 P 值 $P_J^{(k)}$。常用三种：

**(a) Bonferroni**：若 $|J|=m$，
$$
P_J^{(k)}=\min\left(1,\,m\min_{j\in J}P_j^{(k)}\right).
\tag{T25.3}
$$
它对任意依赖结构都稳健，但保守。

**(b) Simes**：把 $J$ 中的 P 值排序为
$$
P_{(1)}^{(k)}\le P_{(2)}^{(k)}\le\cdots\le P_{(m)}^{(k)},
$$
则
$$
P_J^{(k)}=\min_{j=1,\ldots,m}\frac{m\,P_{(j)}^{(k)}}{j}.
\tag{T25.4}
$$
Simes 比 Bonferroni 更有力：在 $j=1$ 处，$mP_{(1)}$ 就是 Bonferroni 统计量，所以 Simes 一定不大于 Bonferroni。例如 $m=3$、$P=(0.02,0.03,0.04)$：
- Bonferroni：$3\times0.02=0.06$；
- Simes：$\min(0.06,\ 3\times0.03/2=0.045,\ 3\times0.04/3=0.04)=0.04$。

**(c) Dunnett**：多臂试验中，多个治疗组对同一对照的比较具有相关性。Dunnett 检验利用这种相关性，直接给出 $H_J$ 的 P 值，通常比 Bonferroni/Simes 更有力。具体计算超出本章；第 21 讲已给出单步 Dunnett 的思想。

> **作者观点 / 领域共识**：Simes 不是无条件有效的。它的水平 $\alpha$ 性质要求 P 值之间具有正依赖（独立、多元正态非负相关、或更一般的 TP2）。若终点之间可能强负相关，应退回 Bonferroni 或 Dunnett。第 20 讲 §20.4.3 已详细讨论；本章的多臂场景通常用 Dunnett，正是为了避免这个假设。

### 25.3.3 跨阶段组合与有效性

对每个 $J$，把 $P_J^{(1)},\ldots,P_J^{(K)}$ 用 (T25.2) 组合：
$$
C_J
=C(P_J^{(1)},\ldots,P_J^{(K)})
=1-\Phi\left(\sum_{k=1}^K w_k\,\Phi^{-1}(1-P_J^{(k)})\right).
\tag{T25.5}
$$
在 $H_J$ 下，若：
1. 各阶段的 $P_J^{(k)}$ 相互独立，且服从 $U(0,1)$（离散时随机地大于均匀分布）；
2. 权重 $w_k$ 在试验开始前固定，不依赖任何阶段数据；

则 $C_J$ 是一个水平 $\alpha$ 的 P 值：$\Pr_{H_J}(C_J\le\alpha)\le\alpha$。因此，把 $C_J$ 当作 $H_J$ 的局部检验，就满足闭合原则的要求。

**条件 1 从哪里来？** 条件不变性：在零假设下，第 $k$ 阶段的数据独立于前 $k-1$ 阶段；只要期中调整只用前 $k-1$ 阶段的数据，$P_J^{(k)}$ 就独立于过去的 P 值。若用第 $k$ 阶段的数据来决定第 $k$ 阶段检验的形式或权重，独立性被破坏，组合检验的零分布不再成立。

**条件 2 为什么重要？** 若看到第一阶段数据后才选 $w_1$，例如“第一阶段 P 值小就把 $w_1$ 调大”，那么 $\sum w_kZ^{(k)}$ 的零分布不再是 $N(0,1)$；Ⅰ 类错误会膨胀。权重必须来自**计划信息量**，不能来自观测到的效应。

### 25.3.4 调整 P 值

对元素假设 $H_j$，定义**调整 P 值**
$$
\tilde P_j
=\max\left\{C_J:\ J\subseteq\{1,\ldots,p\},\ j\in J\right\}.
\tag{T25.6}
$$
为什么取最大值？因为 $H_j$ 被拒绝当且仅当所有包含 $j$ 的 $C_J$ 都 $\le\alpha$；这等价于它们的最大值 $\le\alpha$。所以 $\tilde P_j$ 是“最小的、能使 $H_j$ 被拒绝的 $\alpha$”。

当 $p=3$ 时，
$$
\tilde P_1=\max\{C_1,\ C_{12},\ C_{13},\ C_{123}\},
$$
$$
\tilde P_2=\max\{C_2,\ C_{12},\ C_{23},\ C_{123}\},
$$
$$
\tilde P_3=\max\{C_3,\ C_{13},\ C_{23},\ C_{123}\}.
$$
注意 $\tilde P_j$ 一般大于 $C_j$；它是“闭合校正”后的 P 值，不是元素假设自己的组合 P 值。

### 25.3.5 交互图：权重如何改变组合 P 值

**图 25.2** 固定两个阶段的交集 P 值，画出组合 P 值 $C$ 随 $w_1$ 变化的曲线。它说明：同样的阶段证据，换一个权重，就可能跨过或跨不过 $\alpha$；所以权重必须在设计阶段定好。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 25.2　加权反正态组合 P 值对权重的敏感性</p>
    <p class="viz-sub">两阶段、$w_2=\sqrt{1-w_1^2}$；曲线是 $C(w_1)$，水平线是 $\alpha=0.025$。数据为公式计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f252-p1">$P_J^{(1)}$ <output id="f252-p1-out">0.020</output></label>
        <input type="range" id="f252-p1" min="0.001" max="0.500" step="0.001" value="0.020">
      </div>
      <div class="ctl">
        <label for="f252-p2">$P_J^{(2)}$ <output id="f252-p2-out">0.080</output></label>
        <input type="range" id="f252-p2" min="0.001" max="0.500" step="0.001" value="0.080">
      </div>
      <div class="ctl">
        <label for="f252-w">$w_1$ <output id="f252-w-out">0.600</output></label>
        <input type="range" id="f252-w" min="0.00" max="1.00" step="0.01" value="0.60">
      </div>
    </div>
    <div id="f252-fig"></div>
    <div class="viz-readout prose" id="f252-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>组合 P 值 $C(w_1)$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>$\alpha=0.025$</span>
    </div>
  </div>
</div>
<script>
(function () {
  var p1In = document.getElementById("f252-p1");
  var p2In = document.getElementById("f252-p2");
  var wIn = document.getElementById("f252-w");
  var p1Out = document.getElementById("f252-p1-out");
  var p2Out = document.getElementById("f252-p2-out");
  var wOut = document.getElementById("f252-w-out");
  var host = document.getElementById("f252-fig");
  var readout = document.getElementById("f252-readout");

  var alpha = 0.025;

  function cAt(p1, p2, w1) {
    var w2 = Math.sqrt(Math.max(0, 1 - w1 * w1));
    var z = w1 * window.Sequential.qnorm(1 - p1) +
            w2 * window.Sequential.qnorm(1 - p2);
    return 1 - window.Sequential.pnorm(z);
  }

  function draw() {
    var p1 = parseFloat(p1In.value);
    var p2 = parseFloat(p2In.value);
    var w1 = parseFloat(wIn.value);
    p1Out.textContent = p1.toFixed(3);
    p2Out.textContent = p2.toFixed(3);
    wOut.textContent = w1.toFixed(2);

    var pts = [];
    var maxC = 0;
    for (var i = 0; i <= 200; i++) {
      var x = i / 200;
      var y = cAt(p1, p2, x);
      pts.push([x, y]);
      if (y > maxC) maxC = y;
    }
    var ymax = Math.min(1, Math.max(0.03, alpha * 1.8, maxC * 1.15));
    var chart = new window.Sequential.Chart(host, {
      height: 330,
      xLabel: "w₁", yLabel: "组合 P 值 C",
      xDomain: [0, 1], yDomain: [0, ymax],
      xTicks: 5, yTicks: 4,
      margin: { top: 16, right: 20, bottom: 44, left: 70 }
    });
    chart.setScales([0, 1], [0, ymax]).axes();
    chart.hline(alpha, {
      color: "var(--series-2)", dash: "5 4", label: "α = 0.025"
    });
    chart.line(pts, { color: "var(--series-1)", width: 2.5 });
    chart.vline(w1, { color: "var(--line-strong)", dash: "3 4" });
    var c = cAt(p1, p2, w1);
    chart.dots([[w1, c]], { color: "var(--series-1)", r: 5 });

    var prod = p1 * p2;
    var chiP = prod * (1 - Math.log(prod));
    readout.innerHTML =
      "当前 $w_1=" + w1.toFixed(2) + "$，$w_2=" + Math.sqrt(Math.max(0, 1 - w1 * w1)).toFixed(3) +
      "$；组合 P 值 $C=" + c.toFixed(5) + "$，" +
      (c <= alpha ? "<strong>可以拒绝 $H_J$</strong>" : "不能拒绝 $H_J$") + "。" +
      "同样两个阶段 P 值的反卡方组合 P 值为 " + chiP.toFixed(5) +
      "（反卡方不依赖 $w_1$）。曲线的最低点给出“最有利”的权重，但实际权重不能按数据挑。";
    if (window.renderMathInElement) {
      window.renderMathInElement(readout, {
        delimiters: [{ left: "$", right: "$", display: false }]
      });
    }
  }

  [p1In, p2In, wIn].forEach(function (el) {
    if (el) el.addEventListener("input", draw);
  });
  (window.__viz = window.__viz || []).push(function () {
    if (!host || !window.Sequential) return;
    var panel = host.closest("[data-viz]");
    if (panel) panel.__redraw = draw;
    draw();
  });
})();
</script>
```

**读图要点**：
- 默认 $P_J^{(1)}=0.02$、$P_J^{(2)}=0.08$、$w_1=0.6$，曲线在 $C=0.0092$，低于 $0.025$；换成 $w_1=0.2$，第二阶段的权重更大，$C$ 会升到约 $0.04$，不再拒绝。
- 曲线两端分别回到 $P_J^{(2)}$ 和 $P_J^{(1)}$：权重全给一个阶段时，组合检验退化为该阶段的检验。
- 图中最低点只是数学上的“最优权重”。在真实试验中，看到数据后挑这个点会破坏零分布；权重必须来自计划。
- 反卡方组合 P 值不依赖权重，但也不允许期中自适应地改权重；它和反正态是两条不同的组合路线。

---

## 25.4 一个完整工作表：p = 3，K = 2

下面的数值全部是**教学构造**，用来说明闭合程序的计算顺序；不是原书数据。

### 25.4.1 元素 P 值

设三个元素假设 $H_1,H_2,H_3$，两次分析。仅用各阶段数据得到的元素 P 值为：

| 假设 | 第 1 阶段 $P_j^{(1)}$ | 第 2 阶段 $P_j^{(2)}$ |
|---|---:|---:|
| $H_1$ | 0.010 | 0.040 |
| $H_2$ | 0.200 | 0.300 |
| $H_3$ | 0.030 | 0.500 |

取固定权重 $w_1=0.6$、$w_2=0.8$（$0.6^2+0.8^2=1$），$\alpha=0.025$。

### 25.4.2 交集 P 值与组合 P 值

对每个 $J$，先用 Simes (T25.4) 算阶段 P 值，再用 (T25.5) 组合。以 $H_{12}$ 为例：
- 第 1 阶段：$P_1^{(1)}=0.010$、$P_2^{(1)}=0.200$，排序后
$$
P_{12}^{(1)}=\min(2\times0.010,\ 2\times0.200/2)=0.020.
$$
- 第 2 阶段：$P_1^{(2)}=0.040$、$P_2^{(2)}=0.300$，
$$
P_{12}^{(2)}=\min(2\times0.040,\ 2\times0.300/2)=0.080.
$$
- 组合：
$$
C_{12}=1-\Phi\{0.6\Phi^{-1}(0.98)+0.8\Phi^{-1}(0.92)\}
=1-\Phi(2.356)=0.00923.
$$

全部结果：

| 交集 $J$ | $m=|J|$ | $P_J^{(1)}$ | $P_J^{(2)}$ | $C_J$ | $C_J\le0.025$? |
|---|---:|---:|---:|---:|---|
| $H_1$ | 1 | 0.010 | 0.040 | 0.00258 | 是 |
| $H_2$ | 1 | 0.200 | 0.300 | 0.17761 | 否 |
| $H_3$ | 1 | 0.030 | 0.500 | 0.12956 | 否 |
| $H_{12}$ | 2 | 0.020 | 0.080 | 0.00923 | 是 |
| $H_{13}$ | 2 | 0.020 | 0.080 | 0.00923 | 是 |
| $H_{23}$ | 2 | 0.060 | 0.500 | 0.17545 | 否 |
| $H_{123}$ | 3 | 0.030 | 0.120 | 0.01930 | 是 |

### 25.4.3 调整 P 值与判定

按 (T25.6)：
$$
\tilde P_1=\max(0.00258,\ 0.00923,\ 0.00923,\ 0.01930)=0.01930,
$$
$$
\tilde P_2=\max(0.17761,\ 0.00923,\ 0.17545,\ 0.01930)=0.17761,
$$
$$
\tilde P_3=\max(0.12956,\ 0.00923,\ 0.17545,\ 0.01930)=0.17545.
$$

在 $\alpha=0.025$ 下：
- $H_1$：$\tilde P_1=0.01930\le0.025$，拒绝；
- $H_2$：$\tilde P_2=0.17761>0.025$，不拒绝；
- $H_3$：$\tilde P_3=0.17545>0.025$，不拒绝。

**为什么 $H_1$ 能拒绝，尽管 $H_2,H_3$ 不能？** 因为 $H_1$ 的四个门槛 $H_1,H_{12},H_{13},H_{123}$ 都过了；$H_2$ 被自己的 $H_2$ 和 $H_{23}$ 挡住，$H_3$ 被 $H_3$ 和 $H_{23}$ 挡住。这就是闭合程序的“局部强度”：一个处理可以单独显著，不需要其他处理也显著。

**注意 $H_{123}$ 的门槛作用**：它的 $C_{123}=0.01930$，刚好低于 $0.025$。如果它变成 $0.03$，那么三个调整 P 值都至少是 $0.03$，三个元素假设一个也不能拒绝。联合检验不显著时，闭合程序不允许“挑一个显著的”。

> **检查**：$H_1$ 的调整 P 值 $0.01930$ 大于它自己的 $C_1=0.00258$。这是正常的：调整 P 值要覆盖所有包含 $H_1$ 的交集，不只是 $H_1$ 本身。

---

## 25.5 舍弃一个假设：重定义的艺术

### 25.5.1 什么时候需要重定义

在试验进行中，某个假设可能不再有检验兴趣：
- 多臂试验中，一个治疗组因无效被剔除；
- 富集试验中，一个亚组被剔除，入组限制在剩余亚组；
- 无缝 Ⅱ/Ⅲ 期中，一个剂量没有被选入 Ⅲ 期。

假设 $H_1$ 在第 2 阶段后被放弃。此后的第 3 阶段，不再收集与 $H_1$ 相关的数据；但 $H_{12},H_{13},H_{123}$ 这些包含 $H_1$ 的交集，仍需在闭合程序中用于判断 $H_2,H_3$。怎么办？

### 25.5.2 Bretz 等人的映射

Bretz et al. (2006, p. 628) 的规则：把每个 $H_J$ 的检验，替换为对 $H_{\tilde J}$ 的检验，其中 $\tilde J$ 是 $J$ 中**仍在考虑**的假设下标。用表 25.1 的例子，$H_1$ 在第 2 阶段后放弃，则第 3 阶段令
$$
P_{12}^{(3)}=P_2^{(3)},\qquad
P_{13}^{(3)}=P_3^{(3)},\qquad
P_{123}^{(3)}=P_{23}^{(3)}.
\tag{T25.7}
$$
类似地，如果 $H_2,H_3$ 在第 4 阶段仍受检验，则
$$
P_{12}^{(4)}=P_2^{(4)},\qquad
P_{13}^{(4)}=P_3^{(4)},\qquad
P_{123}^{(4)}=P_{23}^{(4)}.
\tag{T25.8}
$$

### 25.5.3 为什么合法

以 $P_{12}^{(3)}=P_2^{(3)}$ 为例：
- $H_{12}=H_1\cap H_2$ 为真时，$H_2$ 一定为真；
- 因此，任何对 $H_2$ 有效的 P 值，对 $H_{12}$ 也是有效的（可能保守）；
- $P_2^{(3)}$ 只使用第 3 阶段数据，而第 3 阶段数据尚未观测；这个重定义是在看到第 3 阶段数据之前写下的；
- 所以把 $P_2^{(3)}$ 当作 $H_{12}$ 在第 3 阶段的 P 值，不破坏零分布，也不给数据窥探留口子。

同理，$P_{13}^{(3)}=P_3^{(3)}$ 用 $H_3$ 的检验代替 $H_{13}$，$P_{123}^{(3)}=P_{23}^{(3)}$ 用 $H_{23}$ 的检验代替 $H_{123}$。每一次都是“用较小的交集检验代替较大的交集”，因此是保守的、合法的。

> **关键**：重定义必须在看到第 3 阶段数据**之前**写进方案。若看到第 3 阶段数据后再决定“用 $P_2$ 还是 $P_{23}$”，合法性就没了。

### 25.5.4 与“把 P 值设为 1”的区别

一个保守但笨拙的做法是：$H_1$ 放弃后，令所有含 $H_1$ 的未来 P 值为 1。这确实控制 Ⅰ 类错误，但会把 $H_2$ 也锁死：因为 $H_2$ 的闭合门槛包括 $H_{12}$，而 $P_{12}^{(3)}=1$ 使 $C_{12}$ 变大，$H_2$ 可能永远无法拒绝。

Bretz 映射用 $P_2^{(3)}$ 代替 $P_{12}^{(3)}$，保留了“$H_2$ 仍然可以被检验”的信息。这是**保守性与功效之间的正确折中**：不是简单地丢弃，而是把大交集投影到仍在检验的小交集上。

### 25.5.5 丢弃的两种动机

| 丢弃动机 | 典型场景 | 后续处理 |
|---|---|---|
| 无效/无前景 | 多臂试验中某个剂量无效；富集试验中某个亚组无效 | 仍可能需检验剩余假设；用 (T25.7) 的映射重定义未来 P 值 |
| 已证明优效 | 某个治疗组已经越过所有闭合门槛 | 该元素假设已拒绝；若所有含它的交集也已拒绝，未来无需再定义这些交集 |
| 设计选择 | 无缝 Ⅱ/Ⅲ 期只选一个剂量进入 Ⅲ 期 | 未选中的剂量假设被丢弃；闭合程序只保留被选剂量与剩余交集 |

> **作者观点**：Bretz et al. 的映射不是“另起炉灶”，而是闭合原则的自然推论。它之所以重要，是因为自适应试验中“丢弃”几乎不可避免；没有这套映射，CTP 只能停在理论里。

---

## 25.6 提前停止以拒绝假设

### 25.6.1 反卡方组合的提前停止

考虑一个两阶段试验，两种疗法与对照比较，FWER $\alpha=0.025$。原假设
$$
H_1:\theta_1\le0,\qquad H_2:\theta_2\le0.
$$
每个阶段用 Dunnett 检验交集假设 $H_{12}$，用反卡方检验把两个阶段的 P 值合并。对 $K=2$，反卡方组合的临界值为
$$
\exp\left\{-\frac{\chi^2_4(0.975)}{2}\right\}
=\exp\left(-\frac{11.1433}{2}\right)
=0.003804\approx0.0038.
\tag{T25.9}
$$
这里 $\chi^2_4(0.975)$ 是 $\chi^2_4$ 分布的 0.975 分位数；原书用上尾记号写成 $\chi^2_4(0.025)$，两者是同一个数 $11.1433$。于是 $H_1$ 被拒绝，当且仅当
$$
P_1^{(1)}P_1^{(2)}\le0.0038
\quad\text{且}\quad
P_{12}^{(1)}P_{12}^{(2)}\le0.0038.
\tag{T25.10}
$$
为什么是两个乘积？因为要拒绝 $H_1$，闭合原则要求 $H_1$ 与 $H_{12}$ 都被拒绝；每个交集用反卡方组合，各自给出一个乘积条件。

### 25.6.2 什么时候拒绝是“不可避免”的

如果在第 1 阶段就观察到
$$
P_1^{(1)}<0.0038
\quad\text{且}\quad
P_{12}^{(1)}<0.0038,
$$
那么无论第 2 阶段的 $P_1^{(2)}$、$P_{12}^{(2)}$ 取什么值（它们都 $\le1$），两个乘积都 $\le0.0038$，所以 $H_1$ 的拒绝已经注定。此时可以：
- 整体拒绝 $H_1$；
- 把第一种疗法剔除；
- 继续试验，检验第二种疗法。

由于 $P_{12}^{(1)}<0.0038$，$H_{12}$ 无论 $P_{12}^{(2)}$ 怎么定义都已被拒绝；所以与“因无效剔除”不同，这里不需要重新定义 $P_{12}^{(2)}$。

**反例**：若 $P_1^{(1)}=0.002<0.0038$，但 $P_{12}^{(1)}=0.020>0.0038$，则不能说“不可避免”。取 $P_1^{(2)}=P_{12}^{(2)}=1$，两个乘积分别是 $0.002$ 和 $0.020$，第二个不满足。此时 $H_1$ 仍可能被拒绝（如果第 2 阶段 $P_{12}^{(2)}$ 足够小），但不是必然。

### 25.6.3 交互图：反卡方拒绝域

**图 25.3** 在 $-\log_{10}$ 尺度上画出两阶段反卡方拒绝域。坐标越大，P 值越小；拒绝边界是一条直线 $x+y=-\log_{10}(0.0038)$。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 25.3　两阶段反卡方提前停止的拒绝域</p>
    <p class="viz-sub">横轴 $-\log_{10}P^{(1)}$，纵轴 $-\log_{10}P^{(2)}$；右上区域满足 $P^{(1)}P^{(2)}\le0.0038$。数据为公式计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f253-x">$-\log_{10}P^{(1)}$ <output id="f253-x-out">2.00</output></label>
        <input type="range" id="f253-x" min="0" max="4" step="0.01" value="2.00">
      </div>
      <div class="ctl">
        <label for="f253-y">$-\log_{10}P^{(2)}$ <output id="f253-y-out">1.00</output></label>
        <input type="range" id="f253-y" min="0" max="4" step="0.01" value="1.00">
      </div>
    </div>
    <div id="f253-fig"></div>
    <div class="viz-readout prose" id="f253-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>拒绝域 $P^{(1)}P^{(2)}\le0.0038$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>临界线</span>
    </div>
  </div>
</div>
<script>
(function () {
  var xIn = document.getElementById("f253-x");
  var yIn = document.getElementById("f253-y");
  var xOut = document.getElementById("f253-x-out");
  var yOut = document.getElementById("f253-y-out");
  var host = document.getElementById("f253-fig");
  var readout = document.getElementById("f253-readout");

  var c2 = (window.CH25 && window.CH25.c2) ? window.CH25.c2 : 0.003804223;
  var cut = -Math.log10(c2);

  function draw() {
    var x = parseFloat(xIn.value);
    var y = parseFloat(yIn.value);
    xOut.textContent = x.toFixed(2);
    yOut.textContent = y.toFixed(2);

    var chart = new window.Sequential.Chart(host, {
      height: 360,
      xLabel: "−log₁₀ P⁽¹⁾", yLabel: "−log₁₀ P⁽²⁾",
      xDomain: [0, 4], yDomain: [0, 4],
      xTicks: 4, yTicks: 4,
      margin: { top: 16, right: 20, bottom: 44, left: 70 }
    });
    chart.setScales([0, 4], [0, 4]).axes();

    var poly = [[0, cut], [0, 4], [4, 4], [4, 0], [cut, 0]];
    var d = poly.map(function (p, i) {
      return (i ? "L " : "M ") + chart.x(p[0]) + " " + chart.y(p[1]);
    }).join(" ") + " Z";
    chart.path(d, {
      fill: "var(--series-1)", opacity: 0.12, color: "none"
    });
    chart.line([[0, cut], [cut, 0]], {
      color: "var(--series-1)", width: 2.2
    });
    chart.vline(cut, {
      color: "var(--series-2)", dash: "5 4",
      label: "P⁽¹⁾ = 0.0038"
    });
    chart.hline(cut, {
      color: "var(--series-2)", dash: "5 4",
      label: "P⁽²⁾ = 0.0038"
    });
    chart.label(2.75, 3.55, "拒绝区", { color: "var(--series-1)" });

    var p1 = Math.pow(10, -x);
    var p2 = Math.pow(10, -y);
    var prod = p1 * p2;
    chart.dots([[x, y]], { color: "var(--series-1)", r: 5.5 });

    var inevitable = (x >= cut || y >= cut);
    readout.innerHTML =
      "当前 $P^{(1)}=" + p1.toExponential(2) + "$，$P^{(2)}=" + p2.toExponential(2) +
      "$，乘积 $=" + prod.toExponential(2) + "$；" +
      (prod <= c2 ? "<strong>拒绝</strong>" : "不拒绝") + "。" +
      (inevitable ? " 由于一个阶段的 P 值已经小于 0.0038，另一个阶段无论多大都仍在拒绝域内。" :
        " 当前不是“单阶段必然”情形；只有一个阶段本身小于 0.0038 时，才无需看另一个阶段。") +
      " 临界线在 $x+y=" + cut.toFixed(4) + "$。";
    if (window.renderMathInElement) {
      window.renderMathInElement(readout, {
        delimiters: [{ left: "$", right: "$", display: false }]
      });
    }
  }

  [xIn, yIn].forEach(function (el) {
    if (el) el.addEventListener("input", draw);
  });
  (window.__viz = window.__viz || []).push(function () {
    if (!host || !window.Sequential) return;
    var panel = host.closest("[data-viz]");
    if (panel) panel.__redraw = draw;
    draw();
  });
})();
</script>
```

**读图要点**：
- 把 $P^{(1)}$ 调到 $0.002$（$x\approx2.70$），再把 $P^{(2)}$ 调到 $1$（$y=0$），点仍在拒绝域内：这就是“一个阶段足够小，另一个阶段无论多大都拒绝”。
- 把 $P^{(1)}$ 调到 $0.002$、$P^{(2)}$ 调到 $0.5$（$y\approx0.30$），乘积 $0.001$，仍拒绝。
- 把 $P^{(1)}$ 调到 $0.002$、$P^{(2)}$ 调到 $0.9$（$y\approx0.046$），乘积 $0.0018$，仍拒绝；但若 $P^{(1)}$ 只有 $0.003$，$P^{(2)}=0.9$ 的乘积 $0.0027$ 也拒绝；若 $P^{(1)}=0.003$、$P^{(2)}=1$，乘积 $0.003$ 仍拒绝。真正不保证的是 $P^{(1)}$ 本身大于 $0.0038$ 的情形。
- 图中的 $0.0038$ 是四舍五入值；精确临界值是 $0.003804$。若乘积落在 $0.0038$ 与 $0.003804$ 之间，按精确值仍拒绝，按书中的 $0.0038$ 则略保守。

### 25.6.4 为什么反正态不能保证提前拒绝

若用加权反正态组合，$H_1$ 的总体 P 值为
$$
C_1=1-\Phi\left(w_1Z_1^{(1)}+w_2Z_1^{(2)}\right).
$$
即使 $P_1^{(1)}$ 很小，只要第 2 阶段的 $P_1^{(2)}$ 接近 1，$Z_1^{(2)}=\Phi^{-1}(1-P_1^{(2)})$ 就会趋向 $-\infty$，$C_1$ 可以任意接近 1。所以：
- 反卡方：第 1 阶段 P 值小于临界值 ⇒ 乘积必然小于临界值 ⇒ 拒绝注定；
- 反正态：第 1 阶段 P 值再小，也不能排除第 2 阶段“翻盘”。

数值例子：$w_1=w_2=1/\sqrt2$，$P_1^{(1)}=0.002$。
- $P_1^{(2)}=0.001$：$C=0.000012$；
- $P_1^{(2)}=0.5$：$C=0.0209$；
- $P_1^{(2)}=0.8$：$C=0.0749$；
- $P_1^{(2)}=1$：$C=1$。

这不是说反正态不好；它只是没有“单阶段保证”的性质。若要在期中确定地拒绝，反卡方更方便；若要更灵活地合并证据，反正态更常用。第 23 讲已比较过两者的功效与解释。

> **作者观点**：原书在 §25.2 用反卡方做提前停止的例子，是因为乘积形式让“不可避免”一目了然。若用反正态，则要等到最终分析才能确定；这也是 Lehmacher–Wassmer 边界要解决的问题。

---

## 25.7 Lehmacher–Wassmer：期中就能拒绝

### 25.7.1 累积组合统计量

第 23.7.1 节的 Lehmacher–Wassmer（LW）设计，把成组序贯的累积统计量写成固定权重的组合：
$$
\tilde Z_k
=\frac{w_1Z^{(1)}+\cdots+w_kZ^{(k)}}
{\sqrt{w_1^2+\cdots+w_k^2}},
\qquad k=1,\ldots,K.
\tag{T25.11}
$$
其中 $Z^{(k)}$ 由第 $k$ 阶段数据计算；在 $\theta=0$ 下 $Z^{(k)}\sim N(0,1)$，且各阶段独立。若权重满足 $\sum_{k=1}^K w_k^2=1$，则 $\tilde Z_K=\sum_k w_kZ^{(k)}$。

在零假设下，$\tilde Z_k$ 的协方差结构与标准成组序贯统计量相同：
$$
\operatorname{Cov}(\tilde Z_k,\tilde Z_\ell)
=\sqrt{\frac{\sum_{i=1}^k w_i^2}{\sum_{i=1}^\ell w_i^2}},
\qquad k\le\ell.
\tag{T25.12}
$$
因此可以用标准的成组序贯边界 $b_1,\ldots,b_K$：在 $\theta=0$ 下，
$$
\Pr\{\tilde Z_k\ge b_k\text{ 对某个 }k\}\le\alpha.
\tag{T25.13}
$$
下边界设为 $-\infty$，表示不因无效而停止，只允许因有效而提前拒绝。

### 25.7.2 交集假设的 LW 检验

对每个交集 $H_J$，定义
$$
Z_J^{(k)}=\Phi^{-1}(1-P_J^{(k)}),
\qquad
\tilde Z_{k,J}
=\frac{w_1Z_J^{(1)}+\cdots+w_kZ_J^{(k)}}
{\sqrt{w_1^2+\cdots+w_k^2}}.
\tag{T25.14}
$$
在第 $k$ 次分析，若
$$
\tilde Z_{k,J}\ge b_k,
\tag{T25.15}
$$
则拒绝 $H_J$。

注意：$b_k$ 是**成组序贯边界**，不是普通的 $z_\alpha$。若在每个分析都用 $z_\alpha$，多次查看会膨胀 Ⅰ 类错误；$b_k$ 已经把这个膨胀考虑进去。

### 25.7.3 闭合判定与提前停止

若对包含 $j^*$ 的每个 $J$，$H_J$ 都已在第 $k$ 次分析（或之前）被拒绝，则元素假设 $H_{j^*}$ 可以在闭合程序中拒绝，无需再收集与 $H_{j^*}$ 相关的数据。若此时试验继续，也不需要重新定义那些已经被拒绝的交集假设的各阶段统计量——它们已经“过关”，不会再影响后续判定。

这与 25.6 的反卡方提前停止是同一个逻辑，只是把“乘积临界值”换成了“序贯边界 $b_k$”。LW 的优点：
- 可以在期中就拒绝，不必等到最终分析；
- 允许样本量、组数等自适应改变，只要权重固定；
- 与闭合程序无缝衔接。

代价：
- 需要预先指定 $b_k$ 与权重；
- 需要计算每个交集在每个分析点的累积统计量；
- 若交集很多，计算量与方案复杂度上升。

### 25.7.4 交互图：四个分析、七个交集的轨迹

**图 25.4** 用一个教学构造的 $K=4$、$p=3$ 例子，展示 LW 轨迹如何触发闭合判定。边界取 Pocock 型 $b_k\equiv2.3613$（$\alpha=0.025$，$K=4$，由 R 的 `mvtnorm` 积分求得）；原书没有规定必须用 Pocock，任何有效的成组序贯边界都可以。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 25.4　Lehmacher–Wassmer 轨迹与闭合判定（K = 4, p = 3）</p>
    <p class="viz-sub">拖动分析次数 $k$，观察哪些交集已经越过边界 $b=2.3613$，以及哪些元素假设已满足闭合条件。轨迹为教学构造，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f254-k">分析次数 $k$ <output id="f254-k-out">4</output></label>
        <input type="range" id="f254-k" min="1" max="4" step="1" value="4">
      </div>
    </div>
    <div id="f254-fig"></div>
    <div class="viz-readout prose" id="f254-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$H_1$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>$H_{12}$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>$H_{13}$</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>$H_{123}$</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>$H_2,H_3,H_{23}$（虚线）</span>
    </div>
  </div>
</div>
<script src="assets/ch25-data.js"></script>
<script>
(function () {
  var kIn = document.getElementById("f254-k");
  var kOut = document.getElementById("f254-k-out");
  var host = document.getElementById("f254-fig");
  var readout = document.getElementById("f254-readout");

  var fallback = {
    b: 2.361299668,
    lw: {
      sets: ["1", "2", "3", "12", "13", "23", "123"],
      Z: {
        "1": [1.0, 2.8, 1.0, 0.5],
        "2": [0.4, 1.0, 1.8, 1.0],
        "3": [1.0, 1.5, 1.0, 0.8],
        "12": [1.2, 2.0, 1.5, 0.5],
        "13": [1.1, 2.2, 1.2, 0.5],
        "23": [0.8, 1.4, 1.6, 1.0],
        "123": [1.3, 2.1, 1.4, 0.5]
      }
    }
  };
  var D = window.CH25 || fallback;
  var b = D.b;

  function cum(key, k) {
    var z = D.lw.Z[key];
    var num = 0, den2 = 0;
    for (var i = 0; i < k; i++) {
      num += 0.5 * z[i];
      den2 += 0.25;
    }
    return num / Math.sqrt(den2);
  }

  function crossed(key, k) {
    for (var i = 1; i <= k; i++) {
      if (cum(key, i) >= b) return true;
    }
    return false;
  }

  function draw() {
    var k = parseInt(kIn.value, 10);
    kOut.textContent = k;

    var chart = new window.Sequential.Chart(host, {
      height: 370,
      xLabel: "分析次数 k", yLabel: "累积组合统计量 Z̃",
      xDomain: [0.8, 4.2], yDomain: [0, 3.2],
      xTickValues: [1, 2, 3, 4], yTicks: 4,
      margin: { top: 16, right: 20, bottom: 44, left: 70 }
    });
    chart.setScales([0.8, 4.2], [0, 3.2]).axes();
    chart.hline(b, {
      color: "var(--series-2)", dash: "5 4"
    });
    chart.label(1.05, b + 0.09, "b = 2.3613", {
      color: "var(--series-2)"
    });

    var styles = {
      "1": { color: "var(--series-1)", dash: null, width: 2.8 },
      "12": { color: "var(--series-2)", dash: null, width: 2.4 },
      "13": { color: "var(--series-3)", dash: null, width: 2.4 },
      "123": { color: "var(--series-4)", dash: null, width: 2.4 },
      "2": { color: "var(--ink-3)", dash: "5 4", width: 1.6 },
      "3": { color: "var(--ink-3)", dash: "2 4", width: 1.6 },
      "23": { color: "var(--ink-3)", dash: "7 4", width: 1.6 }
    };

    D.lw.sets.forEach(function (key) {
      var pts = [];
      for (var i = 1; i <= k; i++) pts.push([i, cum(key, i)]);
      var st = styles[key] || styles["2"];
      chart.line(pts, {
        color: st.color, width: st.width, dash: st.dash
      });
      chart.dots(pts, { color: st.color, r: 3.6 });
    });

    chart.vline(k, { color: "var(--line-strong)", dash: "3 4" });

    var crossedSets = D.lw.sets.filter(function (key) { return crossed(key, k); });
    var elem = [];
    [1, 2, 3].forEach(function (j) {
      var need = D.lw.sets.filter(function (key) {
        return key.indexOf(String(j)) >= 0;
      });
      if (need.every(function (key) { return crossed(key, k); })) {
        elem.push(j);
      }
    });

    if (k >= 3 && elem.indexOf(1) >= 0) {
      chart.label(3.0, 2.95, "H₁ 可拒绝", { color: "var(--series-1)" });
    }

    readout.innerHTML =
      "第 " + k + " 次分析：已越界的交集为 {" +
      (crossedSets.length ? crossedSets.join(", ") : "无") + "}；" +
      "已满足闭合条件的元素假设为 {" +
      (elem.length ? elem.map(function (j) { return "H" + j; }).join(", ") : "无") + "}。" +
      (k === 2 ? " H₁ 与 H₁₂₃ 已越界，但 H₁₂、H₁₃ 还没有，所以 H₁ 仍不能拒绝——这是闭合程序最容易被忽略的一点。" : "") +
      (k === 3 ? " H₁、H₁₂、H₁₃、H₁₂₃ 全部越界，H₁ 首次可以拒绝。" : "") +
      (k === 4 ? " H₂₃ 也越界了，但 H₂、H₃ 本身仍未越界，所以没有新的元素假设被拒绝。" : "");
  }

  if (kIn) kIn.addEventListener("input", draw);
  (window.__viz = window.__viz || []).push(function () {
    if (!host || !window.Sequential) return;
    var panel = host.closest("[data-viz]");
    if (panel) panel.__redraw = draw;
    draw();
  });
})();
</script>
```

**读图要点**：
- $k=1$：所有轨迹都在边界下方；没有交集被拒绝。
- $k=2$：$H_1$ 与 $H_{123}$ 越界，但 $H_{12},H_{13}$ 没有；$H_1$ 仍不能拒绝。
- $k=3$：$H_1,H_{12},H_{13},H_{123}$ 全部越界，$H_1$ 首次满足闭合条件。
- $k=4$：$H_{23}$ 越界，但 $H_2,H_3$ 本身没有；没有新的元素假设被拒绝。$H_1$ 的拒绝不受影响，因为它在第 3 次分析已经成立。
- 这说明了“提前停止以拒绝”并不意味着“试验整体停止”：可以只停止 $H_1$ 相关的治疗组，继续检验其余假设。

### 25.7.5 与反卡方提前停止的分工

| 需求 | 反卡方 | LW |
|---|---|---|
| 期中确定地拒绝一个交集 | 乘积小于临界值即可（充分条件） | 累积统计量越过 $b_k$ |
| 需要利用期中多次分析 | 不太自然；反卡方通常用于最终合并 | 天然支持 $K$ 次分析 |
| 需要控制分析层 Ⅰ 类错误 | 用反卡方临界值 | 用成组序贯边界 $b_k$ |
| 允许样本量/组数自适应 | 可以，但组合的是 P 值 | 可以，权重固定 |
| 解释难度 | 乘积形式直观 | 需要理解累积统计量与边界 |

> **教学补充**：反卡方也可以用于多阶段，临界值改为 $\exp\{-\chi^2_{2K}(1-\alpha)/2\}$；但它的“单阶段保证”只在 $K=2$ 的乘积形式下最直观。多阶段提前停止通常用 LW 或其他成组序贯组合。

---

## 25.8 设计清单：把程序写进方案

一个可执行的自适应多重检验方案，至少要写清以下六件事：

1. **元素假设与交集检验**：$H_j$ 的定义、方向、$p$ 个假设；每个 $H_J$ 用 Bonferroni、Simes 还是 Dunnett。若用 Simes，要论证正依赖；若不能，退回 Bonferroni 或 Dunnett。
2. **组合检验与权重**：用加权反正态还是反卡方；$w_1,\ldots,w_K$ 的数值及其来源（计划信息量）；权重不得依赖观测数据。
3. **分析与边界**：$K$ 次分析的时间点；每次分析的上下边界；若用 LW，$b_k$ 如何校准到 $\alpha$。
4. **舍弃规则**：哪些假设可能被丢弃、在哪个分析、依据什么；丢弃后未来 P 值如何按 (T25.7)–(T25.8) 映射。
5. **提前停止规则**：有效提前停止的条件；无效提前停止是否存在；停止后剩余假设如何继续。
6. **报告**：每个元素假设的调整 P 值 $\tilde P_j$；每个交集假设的 $C_J$；实际分析次数与停止原因。

**审阅时最常问的五个问题**：
- 阶段 P 值在零假设下独立吗？期中调整是否只用了过去数据？
- 权重是预先固定的吗？有没有“看到第一阶段结果后改权重”的空间？
- Simes 的正依赖条件成立吗？多臂试验是否应该用 Dunnett？
- 丢弃假设后的映射写清楚了吗？是“设为 1”还是“投影到剩余交集”？
- 期中边界是 $b_k$ 还是 $z_\alpha$？如果是后者，多次查看的 Ⅰ 类错误算了吗？

> **作者观点**：本章的处方“简洁而强大”（simple and powerful），接下来的四章会展示它的通用性。**领域共识**：闭合原则是 FWER 控制的一般语言；组合检验是自适应设计的通用积木。**教学补充**：上面的六项清单与五个审阅问题，是把这两句话落到方案里的操作化步骤。

---

## 案例

### 案例 25.1　三个假设、两次分析：谁被拒绝

沿用 §25.4 的教学构造。阶段 P 值：

| 假设 | 第 1 阶段 | 第 2 阶段 |
|---|---:|---:|
| $H_1$ | 0.010 | 0.040 |
| $H_2$ | 0.200 | 0.300 |
| $H_3$ | 0.030 | 0.500 |

权重 $w_1=0.6,w_2=0.8$，$\alpha=0.025$。按 Simes 构造交集 P 值，按加权反正态组合，得到：

| 交集 | $C_J$ | 是否 $\le0.025$ |
|---|---:|---|
| $H_1$ | 0.00258 | 是 |
| $H_2$ | 0.17761 | 否 |
| $H_3$ | 0.12956 | 否 |
| $H_{12}$ | 0.00923 | 是 |
| $H_{13}$ | 0.00923 | 是 |
| $H_{23}$ | 0.17545 | 否 |
| $H_{123}$ | 0.01930 | 是 |

**判定过程**：
- $H_1$ 需要 $H_1,H_{12},H_{13},H_{123}$：四个都 $\le0.025$ → 拒绝 $H_1$。
- $H_2$ 需要 $H_2,H_{12},H_{23},H_{123}$：$H_2$ 与 $H_{23}$ 都大于 $0.025$ → 不拒绝。
- $H_3$ 需要 $H_3,H_{13},H_{23},H_{123}$：$H_3$ 与 $H_{23}$ 都大于 $0.025$ → 不拒绝。

**调整 P 值**：$\tilde P_1=0.01930$、$\tilde P_2=0.17761$、$\tilde P_3=0.17545$。只有 $H_1$ 的调整 P 值小于 $0.025$。

**教训**：$H_1$ 自己的 $C_1=0.00258$ 很小，但它的调整 P 值是 $0.01930$，因为还要经过 $H_{123}$ 这一关。若只报告 $C_1$，会高估证据；闭合程序要求报告 $\tilde P_1$。

### 案例 25.2　提前停止的两种命运

仍设两种疗法与对照，$\alpha=0.025$，$K=2$。第 1 阶段观察到：
$$
P_1^{(1)}=0.002,\qquad P_{12}^{(1)}=0.003.
$$
两者都小于 $0.0038$，所以无论第 2 阶段 P 值如何，$H_1$ 的拒绝已经注定。可以立即：
- 拒绝 $H_1$；
- 剔除第一种疗法；
- 继续试验，检验第二种疗法。

由于 $P_{12}^{(1)}<0.0038$，$H_{12}$ 也已注定被拒绝，不需要再定义 $P_{12}^{(2)}$。

**对照情形**：若 $P_1^{(1)}=0.002$、$P_{12}^{(1)}=0.020$，则 $H_1$ 不保证被拒绝。取第 2 阶段 $P_1^{(2)}=P_{12}^{(2)}=1$，乘积为 $0.002$ 与 $0.020$；后者不满足 $0.0038$，所以不能提前拒绝。

**对照组合检验**：若用加权反正态，$w_1=w_2=1/\sqrt2$，$P_1^{(1)}=0.002$：
- $P_1^{(2)}=0.5$ → $C=0.0209$，仍拒绝；
- $P_1^{(2)}=0.8$ → $C=0.0749$，不拒绝；
- $P_1^{(2)}=1$ → $C=1$，不拒绝。

**教训**：反卡方的“单阶段保证”来自乘积形式；反正态没有这个性质。若方案要求“期中确定地拒绝”，要选对组合方法。

### 案例 25.3　四个分析、三个假设的 LW 轨迹

教学构造：$K=4$、$p=3$，权重 $w_k=0.5$（$4\times0.25=1$），Pocock 边界 $b=2.3613$。各交集的阶段 Z 值见 `assets/ch25-data.js`；累积轨迹：

| 交集 | $k=1$ | $k=2$ | $k=3$ | $k=4$ | 首次越界 |
|---|---:|---:|---:|---:|---:|
| $H_1$ | 1.000 | 2.687 | 2.771 | 2.650 | 2 |
| $H_{12}$ | 1.200 | 2.263 | 2.714 | 2.600 | 3 |
| $H_{13}$ | 1.100 | 2.333 | 2.598 | 2.500 | 3 |
| $H_{123}$ | 1.300 | 2.404 | 2.771 | 2.650 | 2 |
| $H_2$ | 0.400 | 0.990 | 1.848 | 2.100 | 未越界 |
| $H_3$ | 1.000 | 1.768 | 2.021 | 2.150 | 未越界 |
| $H_{23}$ | 0.800 | 1.556 | 2.194 | 2.400 | 4 |

**判定过程**：
- $k=2$：$H_1,H_{123}$ 越界；$H_{12},H_{13}$ 未越界 → $H_1$ 不能拒绝。
- $k=3$：$H_1,H_{12},H_{13},H_{123}$ 全部越界 → $H_1$ 可以拒绝。
- $k=4$：$H_{23}$ 越界，但 $H_2,H_3$ 本身未越界 → $H_2,H_3$ 仍不能拒绝。

**教训**：闭合程序要求“所有包含 $j$ 的交集”都过界，而不是“$H_j$ 自己过界”。$H_1$ 在第 2 次分析已经越界，但直到第 3 次分析才满足闭合条件；这就是闭合的代价，也是它控制 FWER 的来源。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 25.1　闭合逻辑</div>
<p>设 $p=3$。已知 $H_1,H_{12},H_{123}$ 被拒绝，但 $H_{13}$ 没有被拒绝。哪些元素假设可以被拒绝？逐一说明理由。</p>
<details><summary>展开答案</summary>
<div><p>$H_1$ 不能：它需要 $H_1,H_{12},H_{13},H_{123}$，缺 $H_{13}$。$H_2$ 不能：缺 $H_2,H_{23}$。$H_3$ 不能：缺 $H_3,H_{13},H_{23}$。所以一个也不能拒绝。这个例子说明“$H_1$ 自己被拒绝”远远不够；闭合程序看的是所有超集。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.2　Simes 与 Bonferroni</div>
<p>对 $m=3$、$P=(0.02,0.03,0.04)$，分别计算 Bonferroni 与 Simes 的交集 P 值；再对 $P=(0.01,0.04,0.20)$ 计算一次。两次的结论是否相同？</p>
<details><summary>展开答案</summary>
<div><p>第一组：Bonferroni $=3\times0.02=0.06$；Simes $=\min(0.06,\ 3\times0.03/2=0.045,\ 3\times0.04/3=0.04)=0.04$。第二组：Bonferroni $=3\times0.01=0.03$；Simes $=\min(0.03,\ 3\times0.04/2=0.06,\ 3\times0.20/3=0.20)=0.03$。第一组 Simes 更小；第二组两者相同（最小值在 $j=1$ 处取得）。Simes 永远不会大于 Bonferroni，因为 $j=1$ 项就是 Bonferroni 统计量。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.3　加权反正态的组合 P 值</div>
<p>设 $P_J^{(1)}=0.02$、$P_J^{(2)}=0.08$，$w_1=0.6,w_2=0.8$。计算 $Z_J^{(1)}$、$Z_J^{(2)}$ 与 $C_J$。若改为 $w_1=0.8,w_2=0.6$，$C_J$ 是变大还是变小？</p>
<details><summary>展开答案</summary>
<div><p>$Z_J^{(1)}=\Phi^{-1}(0.98)=2.0537$，$Z_J^{(2)}=\Phi^{-1}(0.92)=1.4051$。$0.6\times2.0537+0.8\times1.4051=1.2322+1.1241=2.3563$，$C_J=1-\Phi(2.3563)=0.00923$。若 $w_1=0.8,w_2=0.6$：$0.8\times2.0537+0.6\times1.4051=1.6430+0.8431=2.4861$，$C_J=0.00646$，变小。原因是第一阶段的 P 值更小，给第一阶段更大权重会增强证据。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.4　调整 P 值为什么取最大</div>
<p>在案例 25.1 中，$C_1=0.00258$、$C_{12}=0.00923$、$C_{13}=0.00923$、$C_{123}=0.01930$。为什么 $\tilde P_1$ 等于 $0.01930$ 而不是 $0.00258$？如果取最小值，会发生什么？</p>
<details><summary>展开答案</summary>
<div><p>因为 $H_1$ 被拒绝要求四个交集都 $\le\alpha$；这等价于四个 $C$ 的最大值 $\le\alpha$。所以调整 P 值是最大值 $0.01930$。若取最小值 $0.00258$，就会把“只拒绝 $H_1$”误当成“四个门槛都过了”，在 $C_{123}=0.03$ 时仍会报告 $H_1$ 显著，从而破坏 FWER 控制。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.5　舍弃后的重定义</div>
<p>设 $H_1$ 在第 2 阶段后被放弃。写出第 3 阶段的 $P_{12}^{(3)}$、$P_{13}^{(3)}$、$P_{123}^{(3)}$，并说明为什么 $P_{12}^{(3)}=P_2^{(3)}$ 是合法的、可能保守的。</p>
<details><summary>展开答案</summary>
<div><p>$P_{12}^{(3)}=P_2^{(3)}$、$P_{13}^{(3)}=P_3^{(3)}$、$P_{123}^{(3)}=P_{23}^{(3)}$。以 $H_{12}$ 为例：$H_{12}=H_1\cap H_2$ 为真时 $H_2$ 必真，所以对 $H_2$ 有效的 P 值对 $H_{12}$ 也有效；$P_2^{(3)}$ 只使用第 3 阶段数据，而该数据尚未观测，因此这个替换不构成数据窥探。它可能保守，因为 $H_2$ 为真只是 $H_{12}$ 为真的必要条件，不是充分条件。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.6　反卡方提前停止</div>
<p>$\alpha=0.025$，$K=2$。已知 $P_1^{(1)}=0.002$、$P_{12}^{(1)}=0.003$。能否在第 1 阶段就确定拒绝 $H_1$？若 $P_{12}^{(1)}=0.020$ 呢？给出一个第 2 阶段的反例。</p>
<details><summary>展开答案</summary>
<div><p>能。$0.002<0.0038$、$0.003<0.0038$，而第 2 阶段 P 值都 $\le1$，所以两个乘积都 $\le0.0038$，拒绝注定。若 $P_{12}^{(1)}=0.020>0.0038$，不能确定；取 $P_1^{(2)}=P_{12}^{(2)}=1$，乘积为 $0.002$ 与 $0.020$，第二个不满足，故不能提前拒绝。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.7　临界值的来源</div>
<p>证明 $K=2$ 的反卡方临界值为 $\exp\{-\chi^2_4(0.975)/2\}=0.0038$。若 $\alpha=0.05$，临界值是多少？</p>
<details><summary>展开答案</summary>
<div><p>反卡方统计量为 $-2\log(P^{(1)}P^{(2)})\sim\chi^2_4$。拒绝当 $-2\log(P^{(1)}P^{(2)})\ge\chi^2_4(0.975)$，即 $P^{(1)}P^{(2)}\le\exp\{-\chi^2_4(0.975)/2\}$。$\chi^2_4(0.975)=11.1433$，所以临界值 $=e^{-5.5716}=0.003804$。若 $\alpha=0.05$，$\chi^2_4(0.95)=9.4877$，临界值 $=e^{-4.7439}=0.00867$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.8　反正态为什么不能保证</div>
<p>设 $w_1=w_2=1/\sqrt2$，$P_1^{(1)}=0.001$。分别取 $P_1^{(2)}=0.001,0.5,0.9,1$，计算组合 P 值，并解释为什么不能像反卡方那样“第 1 阶段足够小就保证拒绝”。</p>
<details><summary>展开答案</summary>
<div><p>$Z_1^{(1)}=\Phi^{-1}(0.999)=3.090$。$P_1^{(2)}=0.001$：$Z_1^{(2)}=3.090$，$C=1-\Phi(4.370)=0.000006$；$0.5$：$Z=0$，$C=1-\Phi(2.185)=0.0144$；$0.9$：$Z=-1.282$，$C=1-\Phi(1.279)=0.100$；$1$：$Z\to-\infty$，$C\to1$。原因是反正态的 $Z^{(2)}$ 可以任意负，把第一阶段的强证据抵消掉；反卡方的乘积则以 $P^{(2)}\le1$ 为硬上界，第一阶段的 P 值小于临界值时，乘积必然小于临界值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.9　LW 累积统计量</div>
<p>设 $K=3$，权重 $w=(0.5,0.5,\sqrt{0.5})$，阶段 Z 值 $Z=(1.5,2.0,1.0)$。计算 $\tilde Z_3$。若边界 $b_3=2.30$，是否拒绝？</p>
<details><summary>展开答案</summary>
<div><p>权重平方和 $=0.25+0.25+0.5=1$。$\tilde Z_3=0.5\times1.5+0.5\times2.0+\sqrt{0.5}\times1.0=0.75+1.0+0.7071=2.4571$。$2.4571\ge2.30$，拒绝。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.10　LW 与闭合</div>
<p>在 $p=3$ 的 LW 程序中，第 3 次分析时 $H_1,H_{12},H_{13}$ 越过边界，但 $H_{123}$ 没有。能否拒绝 $H_1$？若 $H_{123}$ 在第 4 次分析越过，而 $H_1,H_{12},H_{13}$ 保持越界，能否在第 4 次分析拒绝 $H_1$？</p>
<details><summary>展开答案</summary>
<div><p>第 3 次不能：$H_1$ 需要四个超集全部越过，缺 $H_{123}$。第 4 次可以：$H_{123}$ 也越界，且其他三个已经越界；一旦某个交集被拒绝，它在后续分析保持拒绝，不需要重新定义。此时 $H_1$ 在第 4 次分析满足闭合条件。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.11　Simes 的边界条件</div>
<p>为什么在强负相关的终点上不能直接使用 Simes？如果手头没有正依赖的证据，应该用什么替代？</p>
<details><summary>展开答案</summary>
<div><p>Simes 的水平 $\alpha$ 性质依赖正依赖（独立、非负相关或 TP2）。强负相关会破坏“第 $j$ 小的 P 值特别小”这一局部事件的结构，使 Simes 可能膨胀。没有正依赖证据时，应使用对任意依赖都稳健的 Bonferroni；在多臂对共同对照的场景，用 Dunnett 利用已知的相关结构。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.12　术语与结构</div>
<p>原书把 $H_j$ 叫作 simple hypothesis。这里的“simple”与数理统计中的“简单假设”是同义词吗？如果不是，为什么不建议沿用这个叫法？</p>
<details><summary>展开答案</summary>
<div><p>不是。数理统计中的简单假设是“参数取一个点”，例如 $\theta=0$；本章的 $H_j:\theta_j\le0$ 是一个复合假设。原书的“simple”是“单个/元素”的意思，与“交集假设”相对。沿用“简单假设”容易与点假设混淆，所以本讲用“元素假设”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.13　为什么所有超集都要检验</div>
<p>用“所有真假设的交集” $H_T$ 证明：只要每个局部检验水平为 $\alpha$，闭合程序就强控制 FWER。证明中哪里用到了“所有包含 $j$ 的集合”？</p>
<details><summary>展开答案</summary>
<div><p>固定真实配置，令 $T$ 为真假设下标。若拒绝了某个 $j\in T$，闭合规则要求所有包含 $j$ 的 $H_J$ 被拒绝，特别取 $J=T$，就得到 $H_T$ 被拒绝。$H_T$ 为真，其局部检验水平 $\alpha$，所以族错误概率 $\le\Pr(\text{拒绝 }H_T)\le\alpha$。关键步骤是“特别取 $J=T$”：$T$ 一定包含 $j$，所以 $H_T$ 是必须被拒绝的超集之一。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 25.14　设计一个两层程序</div>
<p>设两个终点、两次分析，$\alpha=0.025$。写出全部交集假设；若每个交集用 Dunnett/组合检验，至少需要几个局部检验？若 $p=10$、$K=3$，交集数量是多少？这说明实际应用需要什么简化？</p>
<details><summary>展开答案</summary>
<div><p>$p=2$ 时有 $H_1,H_2,H_{12}$ 三个交集；每个交集跨两次分析，需要 3 套组合检验（每套 2 个阶段 P 值）。$p=10$ 时有 $2^{10}-1=1023$ 个交集；$K=3$ 时计算量更大。实际应用要用 Holm/Simes 的闭式简化、图网络的门控结构，或利用多臂/亚组的特定结构，避免枚举所有交集。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 自适应试验 | adaptive trial | 期中可根据累积数据修改设计的确证性试验 |
| 多重假设 | multiple hypotheses | 同一试验中需要检验的多个原假设 |
| 族 Ⅰ 类错误率 | family-wise error rate (FWER) | 至少拒绝一个真原假设的概率 |
| 强控制 | strong control | 对所有真实参数配置都控制 FWER |
| 弱控制 | weak control | 只在全局原假设下控制 FWER |
| 元素假设 | elementary hypothesis | 单个 $H_j$，与交集假设相对 |
| 交集假设 | intersection hypothesis | $H_J=\bigcap_{j\in J}H_j$，表示 $J$ 中全部无效应 |
| 闭合检验程序 | closed testing procedure (CTP) | 对每个交集做水平 $\alpha$ 检验，再要求所有超集都拒绝 |
| 闭合原则 | closure principle | 由 Marcus–Peritz–Gabriel 提出的 FWER 控制框架 |
| 局部检验 | local test | 对某个交集假设 $H_J$ 的检验 |
| 调整 P 值 | adjusted P-value | $\tilde P_j=\max_{J\ni j}C_J$ |
| 子集 / 超集 | subset / superset | $J\subseteq\{1,\ldots,p\}$ 及其包含关系 |
| Simes 检验 | Simes test | 基于有序 P 值的交集检验，需正依赖条件 |
| Bonferroni 检验 | Bonferroni test | 对任意依赖稳健的保守交集检验 |
| Dunnett 检验 | Dunnett test | 多臂对共同对照的检验，利用相关性 |
| 加权反正态组合检验 | weighted inverse normal combination test | $1-\Phi(\sum w_k\Phi^{-1}(1-P^{(k)}))$ |
| 反卡方组合检验 | inverse chi-square combination test | 基于 $-2\sum\log P^{(k)}\sim\chi^2_{2K}$ |
| 阶段 P 值 | stage-wise P-value | 仅用某一阶段数据得到的 P 值 |
| 固定权重 | fixed weights | 设计阶段确定、不随数据改变的 $w_k$ |
| 条件不变性 | conditional invariance | 零假设下当前阶段数据独立于过去 |
| Lehmacher–Wassmer 检验 | Lehmacher–Wassmer test | 用固定权重构造累积组合统计量的 GS 程序 |
| 下边界 | lower boundary | GS 中用于无效停止的边界；本章 LW 设为 $-\infty$ |
| 提前停止 | early stopping | 在最终分析前因有效或无效停止 |
| 舍弃假设 | dropping a hypothesis | 期中不再检验某个 $H_j$，并将其投影到剩余交集 |
| 富集设计 | enrichment design | 期中聚焦亚组并增加其样本量 |
| 无缝 Ⅱ/Ⅲ 期 | seamless Phase II/III | 把剂量选择与确证合并为一个试验 |
| 优效性 / 非劣效性 | superiority / non-inferiority | 两类不同的研究目的与假设 |

---

## 易错点

1. **只拒绝 $H_j$ 本身，不看超集。** 闭合程序要求所有包含 $j$ 的交集都被拒绝；$H_j$ 自己的局部检验只是四道门之一。
2. **把“拒绝 $H_{123}$”当成“三个都拒绝”。** $H_{123}$ 是三个都无效应的交集；拒绝它只说明至少一个有效，不说明是哪一个。
3. **把“拒绝 $H_{12}$”当成“$H_1$ 与 $H_2$ 都有效”。** 同理，$H_{12}$ 是两者都无效；拒绝它只说明至少一个有效。
4. **看到数据后选权重。** 加权反正态的 $w_k$ 必须在设计阶段固定；用第一阶段数据挑权重会破坏零分布。
5. **在任意依赖下用 Simes。** Simes 需要正依赖/TP2；不能论证时退回 Bonferroni 或 Dunnett。
6. **把 $C_J$ 当成 $H_j$ 的调整 P 值。** 调整 P 值是所有包含 $j$ 的 $C_J$ 的最大值；$C_j$ 通常偏小。
7. **调整 P 值取最小值。** 取最小会把“没过的门槛”忽略掉，直接破坏 FWER 控制。
8. **丢弃假设后把未来 P 值设为 1。** 这虽然保守，但会把剩余假设也锁死；应按 (T25.7) 投影到剩余交集。
9. **丢弃后不预先写映射。** 看到未来数据后再决定用 $P_2$ 还是 $P_{23}$，属于数据窥探，合法性消失。
10. **以为反正态也能“第 1 阶段足够小就保证拒绝”。** 第 2 阶段的 $Z$ 可以趋于 $-\infty$，把证据抵消；只有反卡方的乘积形式有单阶段保证。
11. **期中用 $z_\alpha$ 而不是 $b_k$。** 多次查看会膨胀 Ⅰ 类错误；$b_k$ 才是校准过的成组序贯边界。
12. **忘记 $H_{12}$ 对 $H_1$ 的作用。** 提前停止 $H_1$ 需要 $H_1$ 与 $H_{12}$ 都过；只盯 $H_1$ 会误判。
13. **把“提前拒绝 $H_1$”当成“整个试验停止”。** 可以只剔除第一种疗法，继续检验其余假设；这是自适应多重检验的常见操作。
14. **把书中的 $H_2:\theta_1\le0$ 照抄。** 这是笔误，应为 $H_2:\theta_2\le0$；否则两个原假设变成同一个。
15. **忽略 Simes 的 $m$ 与排序。** Simes 的分子是 $mP_{(j)}$，分母是 $j$，不是 $P_{(j)}/j$ 或 $mP_{(j)}/m$。
16. **把“交集数量”当成 $p$。** 实际有 $2^p-1$ 个；$p=10$ 已是 1023 个，必须用结构或闭式简化。

---

## 原书与译本问题记录

**122. §25.1 的元素假设漏下标。** 原书与译本都写 $H_j:\theta\le0$，$j=1,\ldots,p$。按上下文应为 $H_j:\theta_j\le0$；否则所有假设都变成同一个“总体效应 $\theta$”，与 $p$ 个治疗效应 $\theta_1,\ldots,\theta_p$ 矛盾。本讲统一用 $\theta_j$。

**123. §25.2 提前停止例子的 $H_2$ 写错。** 原书（印刷页 475）与译本都写 $H_2:\theta_1\le0$。既然是两种疗法与对照比较，第二个原假设应为 $H_2:\theta_2\le0$。本讲按 $\theta_2$ 讲解；这个笔误不影响后续 $P_{12}$ 的计算，但会影响读者理解。

**124. 译本 `chapter36.html` 的页码标注与公式覆盖。** 译本页首标“原书第 497–500 页”，这是 PDF 物理页，不是印刷页 472–475；双语块中的行内公式与表 25.1 排版也不完整。本讲以 PDF 印刷页 472–475 逐段核对，公式按原书重建；页码引用一律用印刷页。

> 说明：本章原书没有给出可复算的数值数据集，因此没有“书中数字复现失败”类问题。上述三条是文本/排版问题，不是数值争议。

---

## 复现记录

本讲所有数值由 `code/chapter-25.R` 在 **R 4.6.0** 下实际运行（2026-11-05），运行耗时 **0.13 秒**。依赖 **base R + mvtnorm**；`mvtnorm` 只用于 $K=4$ Pocock 边界的多元正态积分，其余计算均为闭式公式。

**实际输出摘要**：
- 闭合算例（Simes + 加权反正态，$w=(0.6,0.8)$）：$C_1=0.002584109$、$C_2=0.177614808$、$C_3=0.129559439$、$C_{12}=0.009228838$、$C_{13}=0.009228838$、$C_{23}=0.175445055$、$C_{123}=0.019298131$；调整 P 值 $0.019298131$、$0.177614808$、$0.175445055$；仅 $H_1$ 拒绝。
- 反卡方临界值：$\chi^2_4(0.975)=11.143287$，$c_2=\exp(-11.143287/2)=0.003804223$，$-\log_{10}c_2=2.419734$。
- 反正态对照：$P_1^{(1)}=0.002$ 时，$P_1^{(2)}=0.001/0.5/0.8/1$ 对应 $C=0.000012/0.020917/0.074926/1.000000$。
- LW：Pocock 边界 $b=2.361299668$（$\alpha$ 校验 $0.025000000$）；轨迹 $H_1=(1.0000,2.6870,2.7713,2.6500)$，$H_{12}=(1.2000,2.2627,2.7135,2.6000)$，$H_{13}=(1.1000,2.3335,2.5981,2.5000)$，$H_{123}=(1.3000,2.4042,2.7713,2.6500)$；$k=2$ 仅 $H_1,H_{123}$ 越界，$k=3$ 时 $H_1$ 首次可拒绝。
- 导出：`data/ch25-closure.csv`、`data/ch25-lw.csv`、`assets/ch25-data.js`。

**未复现/未验证**：
- 原书没有给出数值数据集，本章没有“书中表格逐行复算”可做；闭合算例、提前停止算例与 LW 轨迹均为教学构造。
- 原书未指定 LW 例子的边界形状；本讲用 Pocock 边界只为演示，不代表作者推荐 Pocock。
- Dunnett 检验的具体临界值未在本章复算；第 21 讲已给出其思想，实际应用需用专门软件或多元 $t$ 积分。
- Simes 在任意依赖下的膨胀未做模拟；本讲只引用第 20 讲的条件与结论。
- 自适应丢弃假设的完整 Ⅰ 类错误模拟未做；本讲按 Bretz et al. (2006) 的合法性论证讲解。

---

## 复习清单

- [ ] 我能写出强控制 FWER 的定义，并区分强控制与弱控制。
- [ ] 我能写出 $H_J=\bigcap_{j\in J}H_j$，并解释拒绝 $H_J$ 的含义。
- [ ] 我能复述闭合检验的两步构造。
- [ ] 我能用 $H_T$ 证明闭合程序强控制 FWER。
- [ ] 我能画出 $p=3$ 的七个交集，并写出每个 $H_j$ 的四个门槛。
- [ ] 我能写出加权反正态组合 P 值公式，并说明权重为什么必须固定。
- [ ] 我能用 Bonferroni 与 Simes 计算同一个交集 P 值，并比较大小。
- [ ] 我能说出 Simes 的正依赖条件，以及不能论证时用什么替代。
- [ ] 我能写出调整 P 值 $\tilde P_j$ 的定义，并解释为什么取最大。
- [ ] 我能独立完成案例 25.1 的七行交集表与三个调整 P 值。
- [ ] 我能解释 $H_1$ 为什么能拒绝而 $H_2,H_3$ 不能。
- [ ] 我能写出丢弃 $H_1$ 后第 3 阶段的三个映射。
- [ ] 我能说明 $P_{12}^{(3)}=P_2^{(3)}$ 为什么合法、为什么可能保守。
- [ ] 我能说明“设为 1”与“投影到剩余交集”的功效差异。
- [ ] 我能从 $\chi^2_4(0.975)$ 推出反卡方临界值 $0.0038$。
- [ ] 我能写出 $H_1$ 提前停止的两个乘积条件。
- [ ] 我能判断什么时候拒绝是“不可避免”的，并给出反例。
- [ ] 我能解释反正态为什么没有单阶段保证。
- [ ] 我能写出 LW 的 $\tilde Z_k$ 与 $\tilde Z_{k,J}$。
- [ ] 我能说明 $b_k$ 与 $z_\alpha$ 的区别。
- [ ] 我能读懂图 25.4，并解释 $H_1$ 为什么到第 3 次分析才可拒绝。
- [ ] 我能列出设计一个自适应多重检验方案的六个要素。
- [ ] 我能识别本章至少八条易错点。
- [ ] 我能把本章框架套到一个多臂或富集试验的简单例子上。

> **下一讲**：[第 26 章　治疗选择与检验：无缝 Ⅱ/Ⅲ 期试验](26-seamless-phase-2-3.html) —— 把本章的闭合 + 组合框架用到“先选剂量、再确证”的具体设计；重点是从 Ⅱ 期到 Ⅲ 期的治疗选择、组合检验与效率比较。
