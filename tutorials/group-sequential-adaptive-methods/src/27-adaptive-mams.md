# 第 27 章　自适应多组多阶段 Ⅲ 期试验

> **本讲范围**：原书第 27 章，印刷页 498–515（PDF 物理页 523–540），译本 `chapter38.html`。第 21 讲介绍了多组多阶段（MAMS）试验的固定设计；第 25 讲给出了闭合检验程序（CTP）与组合检验的一般框架；第 26 讲把“选一个治疗”的无缝 Ⅱ/Ⅲ 期设计作为特例。这一讲把三者合起来：**多个治疗、多个阶段、期中既可以减臂也可以加臂，且始终控制 FWER**。
>
> **一句话概括**：MAMS 的灵活性来自“每个交集假设都有一套自己的成组序贯检验”；期末决策不是看单个治疗的 Z，而是看**含该治疗的所有交集里最差的那个累积 Z**。理解这个“最小值”与“边界”的对照，就理解了全章。
>
> **译本情况**：`chapter38.html` 的文字基本完整，但页首把 PDF 物理页 523–540 标成了“原书第 523–540 页”（应为印刷页 498–515）；双语块中的公式、表 27.1–27.9 与多张图排版不完整，关键定义（调整后累积 Z、Dunnett/Simes 交集检验、加入治疗的插补规则）只剩零散符号。本讲以 PDF 印刷页 498–515 逐段核对，公式与表格按原书重建。详见问题记录 130–132。
>
> **数据说明**：表 27.1/27.2 的分阶段 Z/P 值、表 27.3/27.5 的交集 Z 值、表 27.4/27.6/27.8/27.9 的调整后 Z 值都是**原书示例数据**（印刷页 500–509）。本讲的复算、图示与案例 27.4 是**按原书公式计算**或明确标注的**教学构造**。所有数值由 `code/chapter-27.R` 在 R 4.6.0 下实际运行（2026-11-05），运行耗时约 0.11 秒。

## 学习目标

读完这一讲，你应该能够：

1. 说明 MAMS 试验与“多个独立两组试验”、与无缝 Ⅱ/Ⅲ 期设计的关系。
2. 写出 $J$ 个治疗、$K$ 个阶段的交集假设 $H_I$、分阶段 $Z_I^{(k)}$ 与加权反正态累积 $Z_{I,k}$。
3. 解释 Lehmacher–Wassmer 边界 $(a_k,b_k)$ 为什么可以配任意交集检验，以及“非约束性无效边界”是什么意思。
4. 从闭合检验程序推出调整后累积 Z $\tilde Z_{j,k}=\min_{I\ni j}Z_{I,k}$，并说明它为什么不是普通 Z 统计量。
5. 用 $\tilde Z_{j,k}>b_k$ 判定拒绝、用 $\tilde Z_{j,k}<a_k$ 判断无效；解释两者的逻辑差别。
6. 处理已停止治疗的交集：把 $H_I$ 的未来分阶段统计量换成 $H_{I\cap\text{仍在组内}}$ 的统计量。
7. 完整复算示例 1 的 Dunnett 分析：阶段 2 的 $\tilde Z_{4,2}=2.904>b_2=2.863$，治疗 4 提前胜出。
8. 用 Simes 检验重做示例 1，解释为什么治疗 4 要到阶段 3 才被拒绝。
9. 说明加入治疗 3 时，已完成阶段的 $Z$ 如何插补；复算 $\tilde Z_{3,3}=1.934$ 与未调整 $Z_{\{3\},3}=2.645$ 的差别。
10. 区分全局、析取、合取、最优治疗、选择最优治疗五种检验效能定义，并说明各自适用场景。
11. 说出 MAMS 效率比较的主要结论：Dunnett > Simes > Bonferroni；权重影响有限；对照组比例与 Ⅱ 期规模的影响。
12. 解释累积 MAMS 与分阶段 MAMS 的关键区别：充分统计量 vs 组合 P 值；条件 Ⅰ 类错误 vs 预设权重。
13. 复述 Bowden–Glimm 与 Stallard–Kimani 的条件无偏估计思路，以及 MAMS 后置信区间的构造。
14. 说明 MAMS 的置信区间为什么可能与检验“打架”，以及这种不一致的来源。
15. 把平台试验、伞式试验、篮式试验与本章的 MAMS 框架区分开。

## 先修检查

这一讲默认你已经掌握以下内容；不熟悉时先回到对应讲次：

- **多组多阶段设计**：第 21 讲 §21.1–21.4。你需要知道“共同对照 + 多个治疗臂 + 多个阶段”的基本结构，以及 Dunnett 检验的 $0.5$ 相关。
- **闭合检验程序**：第 25 讲 §25.2–25.3。你需要能写出 $H_I=\bigcap_{j\in I}H_j$，并解释“拒绝 $H_j$ 需要所有含 $j$ 的交集都被拒绝”。
- **组合检验**：第 22–23 讲。加权反正态统计量是 $\sum_k w_k\Phi^{-1}(1-P^{(k)})$，权重在设计阶段固定，满足 $\sum w_k^2=1$。
- **成组序贯边界**：第 5 讲 §5.3–5.5 与第 8 讲。Lehmacher–Wassmer 方法把任意组合检验与一组固定的上边界 $b_k$ 配对；非约束性下边界不改变 Ⅰ 类错误。
- **Dunnett 与 Simes**：第 20–21 讲。Dunnett 利用共同对照带来的正相关；Simes 在正依赖下有效，但不利用相关结构。
- **R 的数值积分**：`integrate` 足以算 Dunnett 概率；本章不需要模拟。

**如果只记得一句话**：MAMS 不是“多个治疗各做一次成组序贯检验”；它是在**每个交集假设**上各做一次，再用闭合程序把结果拼起来。灵活性正是这样换来的。

---

## 27.1 从固定 MAMS 到灵活 MAMS

### 27.1.1 为什么需要 MAMS

假设要比较 $J$ 个新治疗与一个共同对照。传统做法是开展 $J$ 个独立的两组 Ⅲ 期试验，每个试验都有自己的对照、自己的方案、自己的监查。这样做有几个问题：

- **重复对照**：每个试验都要单独设对照，样本量与成本都高。
- **无法头对头比较**：不同试验的人群、中心、时间不同，治疗之间的间接比较容易引入偏倚。
- **无法早期减臂**：某个治疗在早期就明显无效时，独立试验仍可能继续入组。
- **无法共享基础设施**：每个试验都要重新启动中心、培训、数据系统。

MAMS 试验把这些问题一起解决：一个共同对照、多个治疗臂、多个期中分析；无效或安全性差的治疗可以提前停止，有效的治疗可以提前宣布，试验结束时还可能同时保留多个有效治疗。

原书把 MAMS 与第 26 章的无缝 Ⅱ/Ⅲ 期设计明确连起来：**无缝 Ⅱ/Ⅲ 期设计是 MAMS 的特例**——$K=2$，阶段 1 之后只保留一个治疗。理解了 MAMS，也就理解了无缝设计的“多治疗版本”；反过来，无缝设计是理解 MAMS 的最简单入口。

> **作者观点**：原书并不认为 MAMS 一定优于“多个两组试验”。它强调的是：MAMS 的**效率优势**来自共享对照、头对头比较与期中减臂；但这些优势能否实现，取决于设计是否把“何时减臂、减哪个、怎么检验”预先写清楚。灵活不等于可以临场随意。

### 27.1.2 记号与假设

设有 $J$ 个试验治疗，$K$ 个阶段。对 $j=1,\ldots,J$，令 $\theta_j$ 表示治疗 $j$ 与对照的疗效差。单侧原假设与备择假设为
$$
H_j:\theta_j\le0
\quad\text{对}\quad
\theta_j>0.
$$
我们要检验全部 $J$ 个元素假设，并把**族错误率**（FWER）控制在 $\alpha$。

对任意非空子集 $I\subseteq\{1,\ldots,J\}$，定义交集假设
$$
H_I=\bigcap_{j\in I}H_j.
$$
一共有 $2^J-1$ 个这样的交集。闭合检验程序要求：要拒绝 $H_j$，必须拒绝所有满足 $I\ni j$ 的 $H_I$。这正是第 25 讲的一般框架，只是这里的“元素”是治疗，而不是终点或亚组。

在每个阶段 $k$，对每个 $H_I$ 计算一个分阶段 P 值
$$
P_I^{(k)},\qquad k=1,\ldots,K,
$$
并把它转成分阶段 Z 值
$$
Z_I^{(k)}=\Phi^{-1}\bigl(1-P_I^{(k)}\bigr).
$$
注意：$Z_I^{(k)}$ 只使用阶段 $k$ 的数据，不是累积数据；它是后面组合的“原料”。

### 27.1.3 跨阶段组合：加权反正态

对每个固定的 $I$，用加权反正态组合规则把各阶段的 $Z_I^{(k)}$ 合起来：
$$
Z_{I,k}
=
\frac{\sum_{i=1}^{k}w_i Z_I^{(i)}}
{\sqrt{\sum_{i=1}^{k}w_i^2}},
\qquad
P_{I,k}=1-\Phi(Z_{I,k}),
$$
其中权重 $w_1,\ldots,w_K$ 在**设计阶段**预先指定，满足
$$
\sum_{i=1}^{K}w_i^2=1.
$$
原书示例使用等权重：$w_i=1/\sqrt K$。等权重不是唯一选择；第 23 讲说过，权重影响效率，但通常不是决定性的。关键是：**权重不能看数据后再改**。

> **常见误解**：如果某个阶段样本量改了，权重要不要跟着改？不要。权重是设计的一部分，必须保持原值；样本量改变只影响该阶段的 $Z_I^{(k)}$，不影响 $w_i$。这与第 22–23 讲的样本量重估逻辑一致。

### 27.1.4 Lehmacher–Wassmer 边界

对每个交集假设 $H_I$，我们都需要一套成组序贯边界。原书采用 Lehmacher–Wassmer (1999) 的构造：给定一组上边界
$$
b_1,\ldots,b_K
$$
和一组下边界
$$
a_1,\ldots,a_K,
$$
把累积 $Z_{I,k}$ 与它们比较。上边界控制 Ⅰ 类错误：
$$
\Pr_{H_I}\bigl\{\exists k: Z_{I,k}\ge b_k\bigr\}\le\alpha.
$$
下边界是**非约束性**的（non-binding）：即使试验越过了 $a_k$ 却继续入组，上边界的 Ⅰ 类错误仍然不超过 $\alpha$。这一点非常重要：它意味着“因无效而停止”是一个**操作决定**，不是推断上的强制要求；申办方或 DMC 可以基于安全性、商业或其他原因继续，而不会破坏 FWER。

原书示例 1 的边界为
$$
(b_1,b_2,b_3,b_4)=(4.049,2.863,2.337,2.024),
$$
$$
(a_1,a_2,a_3,a_4)=(-1.068,0.451,1.353,2.024).
$$
它们来自第 5 讲的幂函数族，取 $\alpha=0.025$、$1-\beta=0.9$、参数 $\Delta=0$，且
$$
b_k=2.024\left(\frac{k}{4}\right)^{-1/2},
\qquad
a_k=3.410\left(\frac{k}{4}\right)^{1/2}
-1.386\left(\frac{k}{4}\right)^{-1/2}.
$$
直接代入会得到 $b_1=4.048$、$a_1=-1.067$，与书中的 $4.049$、$-1.068$ 只差舍入。末次 $a_4=b_4=2.024$：最后一次分析时，“无效”与“有效”的分界重合，这是这类设计的一个特征。

### 27.1.5 调整后累积 Z：闭合程序的核心

在阶段 $k$，要拒绝元素假设 $H_j$，闭合程序要求所有含 $j$ 的交集 $H_I$ 都被拒绝。对每个这样的 $I$，拒绝条件是
$$
Z_{I,k}>b_k.
$$
因此，所有含 $j$ 的交集都拒绝，等价于它们的**最小值**也超过 $b_k$。定义
$$
\boxed{\tilde Z_{j,k}=\min_{I\ni j}Z_{I,k}}
$$
为**调整后累积 Z 值**（adjusted cumulative Z-value）。于是拒绝规则简化为
$$
\tilde Z_{j,k}>b_k.
$$
类似地，定义**调整后累积 P 值**
$$
\tilde P_{j,k}=\max_{I\ni j}P_{I,k}=1-\Phi(\tilde Z_{j,k}).
$$
注意 $\tilde P_{j,k}$ 是“最不利的那个交集”的 P 值，不是普通意义下“对 $H_j$ 的 P 值”。它已经包含了多重性校正与跨阶段组合。

> **为什么是 min，而不是 max？** 因为拒绝 $H_j$ 需要**所有**含 $j$ 的交集都拒绝。每个交集有自己的 Z；只要有一个交集的 Z 不够大，$H_j$ 就不能被拒绝。所以最差的那个交集决定命运。P 值版本则取 max：最差的交集有最大的 P 值。

### 27.1.6 无效停止与已停止治疗

如果 $\tilde Z_{j,k}<a_k$，说明含 $j$ 的某个交集表现很差；在闭合程序下，$H_j$ 最终被拒绝的希望很小。因此可以把治疗 $j$ 从试验中剔除。停止规则写成
$$
\tilde Z_{j,k}<a_k.
$$
再次强调：$a_k$ 是非约束性的。因无效而停止是“理性的操作”，不是“推断上必须”。如果继续，FWER 仍由 $b_k$ 控制。

治疗也可能因**安全性**停止，例如治疗 5 在阶段 1 后因不可接受的毒性被剔除。这种停止不是统计规则，不需要与 $a_k$ 比较；但它会影响后续哪些治疗还在收集数据。

一旦某个治疗被停止，涉及它的交集假设 $H_I$ 在后续阶段可能仍有意义（因为闭合程序要检查所有含 $j$ 的交集）。设 $I$ 包含一些已停止治疗的编号，令 $\tilde I$ 为 $I$ 中**仍在收集数据**的治疗子集。原书采用 Hommel (2001) 与 Bretz et al. (2006) 的规则：
$$
Z_I^{(k)}=Z_{\tilde I}^{(k)},
\qquad
P_I^{(k)}=P_{\tilde I}^{(k)}
\qquad\text{对未来的阶段 }k.
$$
例如，治疗 1 在阶段 1 后停止，治疗 2、3 仍在组内，则
$$
Z_{\{1,2,3\}}^{(2)}=Z_{\{2,3\}}^{(2)},
\qquad
P_{\{1,2,3\}}^{(2)}=P_{\{2,3\}}^{(2)}.
$$
直观上：$H_I$ 蕴含 $H_{\tilde I}$；在 $H_I$ 下，用 $H_{\tilde I}$ 的检验是有效的（可能保守），所以可以用它来代替。这个规则让“已停止治疗”仍然留在交集族里，而无需为它继续收集数据。

### 27.1.7 交互图：调整后 Z 是“最差的那个交集”

<script src="assets/ch27-data.js"></script>

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 27.1　调整后 Z 是含 $j$ 的所有交集里的最小值</p>
    <p class="viz-sub">数据为原书示例 1 的 Dunnett 分析（表 27.3/27.4）。选择治疗与阶段，柱形给出所有含该治疗的交集累积 Z；最左侧（最小值）决定调整后 Z。数据为原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch27-j1">治疗 $j$</label>
        <select id="ch27-j1">
          <option value="1">治疗 1</option>
          <option value="2">治疗 2</option>
          <option value="3">治疗 3</option>
          <option value="4" selected>治疗 4</option>
          <option value="5">治疗 5</option>
        </select>
      </div>
      <div class="ctl">
        <label for="ch27-k1">阶段 $k$</label>
        <select id="ch27-k1">
          <option value="1">阶段 1</option>
          <option value="2" selected>阶段 2</option>
          <option value="3">阶段 3</option>
          <option value="4">阶段 4</option>
        </select>
      </div>
    </div>
    <div id="ch27-fig1"></div>
    <div class="viz-readout" id="ch27-read1"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>最小值 = 调整后 Z</span>
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.55"></span>其他交集</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>上边界 $b_k$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch27-fig1");
    var jSel = document.getElementById("ch27-j1");
    var kSel = document.getElementById("ch27-k1");
    if (!host || !jSel || !kSel || !window.Sequential || !window.CH27) return;
    var D = window.CH27, Chart = window.Sequential.Chart;

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var j = +jSel.value, k = +kSel.value;
      var rows = D.subsets.filter(function (s) {
        var v = s.D[k - 1];
        return s.members.indexOf(j) >= 0 && v !== null && v !== undefined;
      }).map(function (s) {
        return { label: s.label, z: s.D[k - 1] };
      }).sort(function (a, b) { return a.z - b.z; });

      if (!rows.length) {
        host.innerHTML = '<p class="muted" style="padding:12px 0">治疗 ' + j +
          ' 在阶段 ' + k + ' 没有数据（该治疗已停止或尚未加入）。</p>';
        document.getElementById("ch27-read1").textContent =
          "治疗 " + j + " 在阶段 " + k + " 不在试验中，无法计算调整后 Z。";
        return;
      }

      var zs = rows.map(function (r) { return r.z; });
      var xmin = Math.min(-0.3, Math.min.apply(null, zs) - 0.25, D.a[k - 1] - 0.2);
      var xmax = Math.max(Math.max.apply(null, zs) + 0.35, D.b[k - 1] + 0.3);
      var chart = new Chart(host, {
        height: Math.max(300, rows.length * 22 + 70),
        margin: { top: 16, right: 24, bottom: 44, left: 150 },
        xLabel: "累积 Z（越大证据越强）", yLabel: "",
        xDomain: [xmin, xmax], yDomain: [0, rows.length],
        xTicks: 5, yTickValues: [],
        xFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([xmin, xmax], [0, rows.length]).axes();
      chart.vline(0, { color: "var(--line-strong)" });
      chart.vline(D.b[k - 1], {
        color: "var(--series-3)", dash: "4 4"
      });

      rows.forEach(function (r, i) {
        var yy = rows.length - i - 0.7;
        var isMin = Math.abs(r.z - zs[0]) < 1e-9;
        chart.rect(Math.min(r.z, 0), yy, Math.abs(r.z), 0.5, {
          color: isMin ? "var(--series-2)" : "var(--series-1)",
          opacity: isMin ? 1 : 0.55
        });
        chart.label(xmin, yy + 0.25, r.label, { anchor: "end", dx: -6 });
        chart.label(r.z, yy + 0.25, r.z.toFixed(3), {
          anchor: r.z >= 0 ? "start" : "end",
          dx: r.z >= 0 ? 6 : -6
        });
      });

      var minRow = rows[0];
      var status = minRow.z > D.b[k - 1]
        ? "超过 b" + k + "，可以拒绝 H" + j
        : (minRow.z < D.a[k - 1]
          ? "低于 a" + k + "，可考虑因无效停止"
          : "落在两条边界之间，继续");
      document.getElementById("ch27-read1").textContent =
        "治疗 " + j + "，阶段 " + k + "：共有 " + rows.length +
        " 个含 " + j + " 的交集。最小累积 Z = " + minRow.z.toFixed(3) +
        "，来自 " + minRow.label + "；这就是调整后 Z。b" + k + " = " +
        D.b[k - 1].toFixed(3) + "，a" + k + " = " + D.a[k - 1].toFixed(3) +
        "；" + status + "。";
    }
    jSel.addEventListener("change", draw);
    kSel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () {
    if (!window.Sequential || !window.CH27) return;
    init();
  });
})();
</script>
```

**读图提示**：

- 先把治疗 4、阶段 2 留在默认值：最小值是 $2.904$，来自 $\{1,2,3,4\}$，不是单元素 $\{4\}$。这就是“闭合程序要检查所有含 4 的交集”的直接后果。
- 换成治疗 2、阶段 2：最小值 $0.798$，来自 $\{1,2,3\}$。治疗 2 自己的 $Z_{\{2\},2}=1.411$ 看起来不错，但含它的三元素交集把它拉低了。
- 治疗 5 只有阶段 1 有数据；它在阶段 1 的调整后 Z 是 $2.506$。虽然它是五个治疗里表现最好的，但 $2.506<4.049$，所以不能拒绝；随后因毒性被停止。
- 图中的 $b_k$ 是“最终裁判”。调整后 Z 必须超过它，而不是超过 $1.96$。

---

## 27.2 示例 1：五个治疗、四个阶段

### 27.2.1 设计

原书示例 1 比较 $J=5$ 个治疗与一个对照，计划 $K=4$ 个阶段。五个治疗可以是同一药物的五个递增剂量，也可以是五种不同疗法。假设：

- 主要终点服从正态分布，各治疗方差相同；
- 每个阶段内，对照与五个治疗组的样本量相等；
- 因此各治疗与对照的估计之间相关系数为 $0.5$；
- 交集假设用 Dunnett 检验或 Simes 检验；
- 跨阶段用等权重反正态组合；
- 边界为上面给出的 $(a_k,b_k)$。

表 27.1 给出各阶段、各治疗的观测 Z 值；表 27.2 是等价的 P 值。缺失条目表示该治疗已停止。

| 治疗 $j$ | 阶段 1 | 阶段 2 | 阶段 3 | 阶段 4 |
|---|---:|---:|---:|---:|
| 1 | −0.060 | 0.270 | — | — |
| 2 | 1.129 | 0.866 | 1.461 | −0.265 |
| 3 | 0.813 | 1.054 | 2.724 | 1.860 |
| 4 | 2.401 | 2.651 | — | — |
| 5 | 2.998 | — | — | — |

| 治疗 $j$ | 阶段 1 | 阶段 2 | 阶段 3 | 阶段 4 |
|---|---:|---:|---:|---:|
| 1 | 0.5239 | 0.3936 | — | — |
| 2 | 0.1294 | 0.1932 | 0.0720 | 0.6045 |
| 3 | 0.2081 | 0.1459 | 0.0032 | 0.0314 |
| 4 | 0.0082 | 0.0040 | — | — |
| 5 | 0.0014 | — | — | — |

> **表 27.1/27.2 来源**：原书印刷页 500。它们是假设数据，不是真实试验；原书用它们演示计算。

### 27.2.2 阶段 1：Dunnett 交集检验

对每个子集 $I$，Dunnett 检验统计量是
$$
\max_{j\in I}Z_j^{(1)},
$$
P 值是
$$
P_I^{(1)}=P_D(m,0.5,\max_{j\in I}z_j^{(1)}),
$$
其中 $m=|I|$，$P_D$ 是 $m$ 个等相关标准正态（相关 $0.5$）的最大值上尾概率。原书用一维积分计算：
$$
P_D(m,0.5,c)=1-\int_{-\infty}^{\infty}\phi(u)
\Phi\!\left(\frac{c-\sqrt{0.5}\,u}{\sqrt{0.5}}\right)^m du.
$$
例如，$I=\{1,2,3\}$ 时，
$$
\max(-0.060,1.129,0.813)=1.129,
$$
查/算得
$$
P_D(3,0.5,1.129)=0.2721,
$$
所以
$$
Z_{\{1,2,3\}}^{(1)}=\Phi^{-1}(1-0.2721)=0.6066\approx0.607.
$$
这与原书表 27.3 一致。由于是阶段 1，没有跨阶段组合，$Z_{I,1}=Z_I^{(1)}$。

对每个治疗 $j$，取所有含 $j$ 的交集的最小值。结果（表 27.4 第 2 列）为：

| 治疗 $j$ | $\tilde Z_{j,1}$ | 来自哪个交集 | $\tilde P_{j,1}$ |
|---|---:|---|---:|
| 1 | −0.060 | $\{1\}$ | 0.524 |
| 2 | 0.607 | $\{1,2,3\}$ | 0.272 |
| 3 | 0.457 | $\{1,3\}$ | 0.324 |
| 4 | 1.914 | $\{1,2,3,4\}$ | 0.028 |
| 5 | 2.506 | $\{1,2,3,4,5\}$ | 0.006 |

比较 $(a_1,b_1)=(-1.068,4.049)$：

- 治疗 1 表现最差，但 $-0.060>-1.068$，不因无效停止；
- 治疗 5 表现最好，但 $2.506<4.049$，不能拒绝；
- 原书假设治疗 5 因不可接受的毒性（剂量过高）被停止。这是安全性决定，不是统计决定。

> **关键点**：治疗 5 的 $\tilde Z_{5,1}=2.506$ 已经相当大，如果这是“单独一个治疗 vs 对照”的试验，$2.506$ 对应的单侧 P 值约 $0.006$，早就显著了。但在 MAMS 里，它还要与 $b_1=4.049$ 比较——因为研究者同时看了五个治疗，并保留了“以后继续检验”的选项。这个差距就是多重性校正的代价。

### 27.2.3 阶段 2：治疗 4 提前胜出

阶段 2 的分阶段 Z 值见表 27.1 第 3 列。即使治疗 5 已停止，涉及它的交集仍然要计算。按 §27.1.6 的规则，若 $5\in I$，则
$$
Z_I^{(2)}=Z_{I\setminus\{5\}}^{(2)}.
$$
例如，
$$
Z_{\{1,5\}}^{(2)}=Z_{\{1\}}^{(2)}=0.270,
\qquad
Z_{\{1,2,5\}}^{(2)}=Z_{\{1,2\}}^{(2)}=0.514.
$$
然后对每个 $I$ 做等权组合：
$$
Z_{I,2}=\frac{Z_I^{(1)}+Z_I^{(2)}}{\sqrt2}.
$$
例如，
$$
Z_{\{1\},2}=\frac{-0.060+0.270}{\sqrt2}=0.148,
$$
$$
Z_{\{1,2\},2}=\frac{0.799+0.514}{\sqrt2}=0.929.
$$
治疗 4 的调整后 Z 为
$$
\tilde Z_{4,2}
=\min_{I\ni4}Z_{I,2}
=Z_{\{1,2,3,4\},2}
=\frac{1.914+2.193}{\sqrt2}
=2.904.
$$
这里 $Z_{\{1,2,3,4\}}^{(1)}=1.914$，$Z_{\{1,2,3,4\}}^{(2)}=2.193$（表 27.3）。于是
$$
\tilde Z_{4,2}=2.904>2.863=b_2,
$$
可以在阶段 2 拒绝 $H_4:\theta_4\le0$，停止治疗 4 的入组，并宣布它优于对照。

与此同时，治疗 1 的调整后 Z 为
$$
\tilde Z_{1,2}=Z_{\{1\},2}=0.148<0.451=a_2,
$$
可以因无效停止治疗 1。

治疗 2、3 的调整后 Z 都是 $0.798$：
$$
\tilde Z_{2,2}=\tilde Z_{3,2}=Z_{\{1,2,3\},2}=0.798,
$$
落在 $(a_2,b_2)=(0.451,2.863)$ 之间，继续进入阶段 3。

> **为什么治疗 4 的调整后 Z 来自 $\{1,2,3,4\}$，而不是 $\{4\}$？** 因为闭合程序要求所有含 4 的交集都拒绝。$\{4\}$ 的累积 Z 是 $3.572$，看起来更大；但 $\{1,2,3,4\}$ 的累积 Z 只有 $2.904$。只要这个“更差”的交集没超过 $b_2$，$H_4$ 就不能被拒绝。调整后 Z 取最小值，正是为了不让“只挑一个好看的交集”蒙混过关。

### 27.2.4 阶段 3 与阶段 4

阶段 3 只观测治疗 2、3 与对照（治疗 1 已停止，治疗 4 已拒绝）。调整后 Z 为
$$
\tilde Z_{2,3}=1.602,\qquad \tilde Z_{3,3}=2.096.
$$
两者都低于 $b_3=2.337$，试验继续进入阶段 4。

阶段 4 后：
$$
\tilde Z_{3,4}=2.608>2.024=b_4,
$$
拒绝 $H_3$，宣布治疗 3 有效；
$$
\tilde Z_{2,4}=1.255<2.024,
$$
不能拒绝 $H_2$。

表 27.4 汇总了 Dunnett 分析的调整后 Z 与 P：

| 治疗 $j$ | 阶段 1 | 阶段 2 | 阶段 3 | 阶段 4 |
|---|---:|---:|---:|---:|
| 1 | −0.060 | 0.148 | — | — |
| 2 | 0.607 | 0.798 | 1.602 | 1.255 |
| 3 | 0.457 | 0.798 | 2.096 | 2.608 |
| 4 | 1.914 | 2.904 | — | — |
| 5 | 2.506 | — | — | — |

| 治疗 $j$ | 阶段 1 | 阶段 2 | 阶段 3 | 阶段 4 |
|---|---:|---:|---:|---:|
| 1 | 0.524 | 0.441 | — | — |
| 2 | 0.272 | 0.212 | 0.055 | 0.105 |
| 3 | 0.324 | 0.212 | 0.018 | 0.005 |
| 4 | 0.028 | 0.002 | — | — |
| 5 | 0.006 | — | — | — |

> **表 27.4 来源**：原书印刷页 502；调整后 Z 由 `code/chapter-27.R` 逐项复算，四舍五入到 3 位后与书中一致。完整 31 个交集的表见 `data/ch27-dunnett.csv`。

**决策时间线**：

| 阶段 | 治疗 1 | 治疗 2 | 治疗 3 | 治疗 4 | 治疗 5 |
|---|---|---|---|---|---|
| 1 | 继续 | 继续 | 继续 | 继续 | 因毒性停止 |
| 2 | 因无效停止 | 继续 | 继续 | **拒绝 $H_4$** | — |
| 3 | — | 继续 | 继续 | — | — |
| 4 | — | 不拒绝 | **拒绝 $H_3$** | — | — |

### 27.2.5 用 Simes 检验重做

Simes 检验不要求正态与 $0.5$ 相关，只要求各治疗对对照的 P 值之间存在正关联。对子集 $I$，把 $P_j^{(k)}$ 排序为
$$
P_{(1)}^{(k)}\le\cdots\le P_{(m)}^{(k)},
$$
则
$$
P_I^{(k)}=\min_{i=1,\ldots,m}\frac{mP_{(i)}^{(k)}}{i}.
$$
例如，阶段 1 的 $I=\{1,2\}$：
$$
P_{\{1,2\}}^{(1)}
=\min\{2(0.1294),0.5239\}
=0.2588,
$$
对应
$$
Z_{\{1,2\}}^{(1)}=\Phi^{-1}(1-0.2588)=0.647.
$$
再看 $I=\{1,2,3\}$：
$$
P_{\{1,2,3\}}^{(1)}
=\min\{3(0.1294),(3/2)(0.2081),0.5239\}
=0.3121,
$$
对应
$$
Z_{\{1,2,3\}}^{(1)}=\Phi^{-1}(1-0.3121)=0.490.
$$

Simes 分析的阶段 1 调整后 Z 为：

| 治疗 $j$ | $\tilde Z_{j,1}$ | 来自哪个交集 |
|---|---:|---|
| 1 | −0.060 | $\{1\}$ |
| 2 | 0.490 | $\{1,2,3\}$ |
| 3 | 0.212 | $\{1,3\}$ |
| 4 | 1.843 | $\{1,2,3,4\}$ |
| 5 | 2.468 | 全集 |

全部低于 $4.049$（原书此处误印为 $4.409$，见问题记录 130），高于 $-1.068$。治疗 5 同样因安全性停止，试验带治疗 1–4 进入阶段 2。

阶段 2 的调整后 Z 与 Dunnett 略有不同。关键的是治疗 4：
$$
\tilde Z_{4,2}=Z_{\{1,2,3,4\},2}
=\frac{1.843+2.143}{\sqrt2}
=2.818.
$$
而 $b_2=2.863$，所以
$$
2.818<2.863,
$$
**不能**在阶段 2 拒绝 $H_4$。这与 Dunnett 的 $2.904>2.863$ 只差 $0.086$，但决定了治疗 4 是“阶段 2 提前胜出”还是“阶段 3 才胜出”。

由于治疗 4 没有在阶段 2 被拒绝，它继续进入阶段 3，产生额外的
$$
Z_4^{(3)}=1.444,\qquad P_4^{(3)}=0.0744.
$$
阶段 3 的累积 Z 为
$$
Z_{\{4\},3}=\frac{2.401+2.651+1.444}{\sqrt3}=3.750,
$$
而调整后 Z（取含 4 的交集最小值）为
$$
\tilde Z_{4,3}=Z_{\{1,2,3,4\},3}=3.272>2.337=b_3,
$$
于是治疗 4 在阶段 3 被拒绝。

阶段 4 后，Simes 的调整后 Z 为
$$
\tilde Z_{3,4}=2.531>2.024,
\qquad
\tilde Z_{2,4}=1.066<2.024.
$$
所以治疗 3 有效，治疗 2 不显著。

| 治疗 $j$ | 阶段 1 | 阶段 2 | 阶段 3 | 阶段 4 |
|---|---:|---:|---:|---:|
| 1 | −0.060 | 0.148 | — | — |
| 2 | 0.490 | 0.661 | 1.383 | 1.066 |
| 3 | 0.212 | 0.537 | 2.011 | 2.531 |
| 4 | 1.843 | 2.818 | 3.272 | — |
| 5 | 2.468 | — | — | — |

> **表 27.5/27.6 来源**：原书印刷页 505–506；`code/chapter-27.R` 复算的调整后 Z 与书中一致。完整 Simes 交集表见 `data/ch27-simes.csv`。

### 27.2.6 Dunnett 与 Simes 的比较

两种分析得到相同的最终结论：治疗 3 与治疗 4 有效，治疗 2 不显著。但**治疗 4 的拒绝时点不同**：Dunnett 在阶段 2，Simes 在阶段 3。

原因有两层：

1. **Dunnett 利用了共同对照带来的 $0.5$ 相关**，在“多个治疗对同一对照”的场景下更有效；Simes 只用 P 值的排序，不利用相关结构。
2. **Simes 的交集 P 值对“最小 P 值”很敏感**。在 $\{1,2,3,4\}$ 中，治疗 1 的 P 值很大，Simes 仍要按排序做校正；Dunnett 则直接看最大值 $Z$，对“某个治疗特别差”的惩罚方式不同。

原书还引用了 Hampson & Jennison (2015) 的结论：在无缝 Ⅱ/Ⅲ 期设计（MAMS 的两阶段特例）中，Simes 不适合“多个治疗对同一对照”的场景。示例 1 的时点差异就是这一结论的缩影。

> **教学补充**：不要因为“Dunnett 更早拒绝”就无条件选 Dunnett。Dunnett 依赖正态与方差齐性；如果终点是二元、生存或非正态，Simes 或基于置换的检验可能更稳健。原书的选择逻辑是：**先看假设是否成立，再谈效率**。

### 27.2.7 交互图：两种方法下治疗 4 的轨迹

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 27.2　MAMS 全程：调整后 Z 与上下边界</p>
    <p class="viz-sub">示例 1 的 Dunnett 与 Simes 分析。实线为各治疗的调整后累积 Z；虚线为 $b_k$ 与 $a_k$。拖动阶段滑块查看该阶段的判定。数据为原书表 27.4/27.6。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch27-method2">交集检验</label>
        <select id="ch27-method2">
          <option value="dunnett" selected>Dunnett</option>
          <option value="simes">Simes</option>
        </select>
      </div>
      <div class="ctl">
        <label for="ch27-stage2">当前阶段 <output id="ch27-stage2o">2</output></label>
        <input type="range" id="ch27-stage2" min="1" max="4" step="1" value="2">
      </div>
    </div>
    <div id="ch27-fig2"></div>
    <div class="viz-readout" id="ch27-read2"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>治疗 1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>治疗 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>治疗 3</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>治疗 4</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>治疗 5</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch27-fig2");
    var methodSel = document.getElementById("ch27-method2");
    var stage = document.getElementById("ch27-stage2");
    var stageOut = document.getElementById("ch27-stage2o");
    if (!host || !methodSel || !stage || !window.Sequential || !window.CH27) return;
    var D = window.CH27, Chart = window.Sequential.Chart;
    var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)", "var(--series-5)"];

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var k = +stage.value;
      stageOut.textContent = k;
      var method = methodSel.value;
      var paths = method === "simes" ? D.adjS : D.adjD;
      var chart = new Chart(host, {
        height: 390,
        margin: { top: 18, right: 34, bottom: 44, left: 62 },
        xLabel: "阶段", yLabel: "调整后累积 Z",
        xDomain: [0.7, 4.3], yDomain: [-1.8, 4.8],
        xTickValues: [1, 2, 3, 4],
        xFormat: function (v) { return "阶段 " + v; },
        yTicks: 6
      });
      chart.setScales([0.7, 4.3], [-1.8, 4.8]).axes();
      chart.hline(0, { color: "var(--line-strong)" });
      chart.line([[1, D.b[0]], [2, D.b[1]], [3, D.b[2]], [4, D.b[3]]], {
        color: "var(--accent)", dash: "7 4", width: 2
      });
      chart.line([[1, D.a[0]], [2, D.a[1]], [3, D.a[2]], [4, D.a[3]]], {
        color: "var(--ink-3)", dash: "3 4", width: 1.5
      });
      chart.label(4.28, D.b[3], "b", { anchor: "start", dx: 4, color: "var(--accent)" });
      chart.label(4.28, D.a[3], "a", { anchor: "start", dx: 4, color: "var(--ink-3)" });

      paths.forEach(function (p) {
        var col = colors[p.j - 1];
        chart.line(p.pts, { color: col, width: 2.5 });
        chart.dots(p.pts, { color: col, r: 4 });
        var last = p.pts[p.pts.length - 1];
        chart.label(last[0], last[1], "T" + p.j, { dx: 6, dy: -6, color: col });
      });
      chart.vline(k, { color: "var(--line-strong)", dash: "2 4", label: "阶段 " + k });

      var parts = ["阶段 " + k + "：b" + k + " = " + D.b[k - 1].toFixed(3) +
        "，a" + k + " = " + D.a[k - 1].toFixed(3) + "。"];
      for (var j = 1; j <= 5; j++) {
        var p = paths.filter(function (q) { return q.j === j; })[0];
        var pt = p ? p.pts.filter(function (q) { return q[0] === k; })[0] : null;
        if (!pt) {
          parts.push("T" + j + "：已停止/无数据。");
          continue;
        }
        var v = pt[1];
        var s = v > D.b[k - 1] ? "超过 b，拒绝"
          : (v < D.a[k - 1] ? "低于 a，可因无效停止" : "在边界内，继续");
        parts.push("T" + j + " = " + v.toFixed(3) + "（" + s + "）。");
      }
      document.getElementById("ch27-read2").textContent = parts.join(" ");
    }
    methodSel.addEventListener("change", draw);
    stage.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () {
    if (!window.Sequential || !window.CH27) return;
    init();
  });
})();
</script>
```

**读图提示**：

- 默认 Dunnett、阶段 2：治疗 4 在 $b_2=2.863$ 上方一点，治疗 1 在 $a_2=0.451$ 下方；这就是“一胜一停”的瞬间。
- 切到 Simes：治疗 4 的阶段 2 点降到 $2.818$，落在 $b_2$ 下方；它要到阶段 3 的 $3.272$ 才越线。
- 阶段 1 的所有点都低于 $b_1=4.049$；不要被治疗 5 的 $2.506$ 迷惑，它离边界还很远。
- 治疗 1 和治疗 5 的线在停止后不再延伸；这不是“缺失值”，而是“该治疗已不在试验中”。

---

## 27.3 期中加入一个治疗

### 27.3.1 问题与原则

前面的例子都在“减治疗”：因无效、因毒性、因有效而停止。MAMS 也可以**加治疗**：试验进行中，出现了一个新的试验治疗，研究者希望把它加入现有平台。

加治疗比减治疗更难，因为新治疗在已经完成的阶段没有数据。如果直接把它当成“从阶段 1 就存在”来分析，就会凭空制造数据；如果只从加入时开始分析，又会破坏“所有治疗在同一家族中比较”的 FWER 结构。

原书（以及 Hommel 2001、Posch et al. 2005）的原则是：**把试验数据当成“从第一天就计划加入治疗 $J+1$”来分析**。具体做法：

1. 保留加入之前已经算出的各阶段 $Z$ 值与 P 值，不重新计算；
2. 对已经完成的阶段，为涉及新治疗的交集假设**插补** Z 值与 P 值；
3. 从加入后的阶段开始，按“所有治疗都在组内”的完整设计计算；
4. 新治疗的累积统计量只在它有数据的阶段上组合，权重按可用阶段重新归一。

插补规则与“已停止治疗”的规则正好相反：若 $I$ 包含新治疗 $J+1$，在它还没有数据的阶段，令
$$
Z_I^{(k)}=Z_{I\setminus\{J+1\}}^{(k)}.
$$
理由是：$H_I$ 蕴含 $H_{I\setminus\{J+1\}}$；在 $H_I$ 下，用后者做检验是有效的。这个规则让新治疗“看起来”从一开始就在族里，但不会伪造它的疗效数据。

> **关键区别**：减治疗时，用“剩下的治疗”代替交集；加治疗时，也用“剩下的治疗”代替交集。两者形式相同，但含义不同：减治疗是“没有数据了”，加治疗是“还没有数据”。共同点是：交集假设的检验必须保持有效，不能因为某个治疗不在组内就把它从族里删掉。

### 27.3.2 示例 2：治疗 3 在阶段 1 后加入

原书示例 2 的设定：

- 试验最初设计为比较治疗 1、治疗 2 与对照，$K=3$ 个阶段；
- 用 Dunnett 检验交集假设 $H_{\{1,2\}}$；
- 等权重反正态组合；
- 单侧 $\alpha=0.025$，功效 $0.9$，参数 $\Delta=0$；
- 上边界 $(b_1,b_2,b_3)=(3.471,2.454,2.004)$；
- 下边界 $(a_1,a_2,a_3)=(-0.421,1.078,2.004)$。

表 27.7 给出分阶段 Z 值：

| 治疗 $j$ | 阶段 1 | 阶段 2 | 阶段 3 |
|---|---:|---:|---:|
| 1 | −0.098 | −0.685 | — |
| 2 | 0.862 | 0.864 | 2.048 |
| 3 | — | 1.615 | 2.125 |

治疗 3 在阶段 1 结束后加入，所以它没有阶段 1 数据。

**阶段 1**：按原设计，只有治疗 1、2 与对照。Dunnett 交集检验给出
$$
Z_{\{1\}}^{(1)}=-0.098,\qquad
Z_{\{2\}}^{(1)}=0.862,\qquad
Z_{\{1,2\}}^{(1)}=0.510.
$$
加入治疗 3 后，需要 $H_{\{1,3\}}$、$H_{\{2,3\}}$、$H_{\{1,2,3\}}$ 的阶段 1 Z 值。按插补规则：
$$
Z_{\{1,3\}}^{(1)}=Z_{\{1\}}^{(1)}=-0.098,
$$
$$
Z_{\{2,3\}}^{(1)}=Z_{\{2\}}^{(1)}=0.862,
$$
$$
Z_{\{1,2,3\}}^{(1)}=Z_{\{1,2\}}^{(1)}=0.510.
$$
$H_{\{3\}}$ 没有阶段 1 数据，所以 $Z_{\{3\}}^{(1)}$ 不存在。

**阶段 2**：三个治疗都观测。按“从一开始就有三个治疗”的完整设计计算分阶段 Dunnett Z：
$$
Z_{\{1,3\}}^{(2)}=1.322,\qquad
Z_{\{2,3\}}^{(2)}=1.322,\qquad
Z_{\{1,2,3\}}^{(2)}=1.150.
$$
用等权组合：
$$
Z_{\{1,3\},2}=\frac{-0.098+1.322}{\sqrt2}=0.866,
$$
$$
Z_{\{2,3\},2}=\frac{0.862+1.322}{\sqrt2}=1.545,
$$
$$
Z_{\{1,2,3\},2}=\frac{0.510+1.150}{\sqrt2}=1.174.
$$
治疗 3 的累积统计量只用阶段 2 的数据：
$$
Z_{\{3\},2}=Z_{\{3\}}^{(2)}=1.615.
$$
调整后 Z 为
$$
\tilde Z_{1,2}=-0.554,\qquad
\tilde Z_{2,2}=0.723,\qquad
\tilde Z_{3,2}=0.866.
$$
治疗 1 低于 $a_2=1.078$，被剔除；治疗 2、3 继续。

**阶段 3**：治疗 2、3 与对照。分阶段 Z 为
$$
Z_{\{2\}}^{(3)}=2.048,\qquad
Z_{\{3\}}^{(3)}=2.125,
$$
以及
$$
Z_{\{2,3\}}^{(3)}=1.867.
$$
治疗 3 的累积统计量用阶段 2 与阶段 3 组合：
$$
Z_{\{3\},3}
=\frac{Z_{\{3\}}^{(2)}+Z_{\{3\}}^{(3)}}{\sqrt2}
=\frac{1.615+2.125}{\sqrt2}
=2.645.
$$
但调整后 Z 还要看含 3 的其他交集：
$$
Z_{\{1,3\},3}
=\frac{-0.098+1.322+2.125}{\sqrt3}
=1.934,
$$
$$
Z_{\{2,3\},3}
=\frac{0.862+1.322+1.867}{\sqrt3}
=2.339,
$$
$$
Z_{\{1,2,3\},3}
=\frac{0.510+1.150+1.867}{\sqrt3}
=2.036.
$$
因此
$$
\tilde Z_{3,3}
=\min(2.645,1.934,2.339,2.036)
=1.934.
$$
而 $b_3=2.004$，所以
$$
1.934<2.004,
$$
**不能**拒绝 $H_3$。治疗 2 的调整后 Z 为
$$
\tilde Z_{2,3}
=\min(2.179,1.772,2.339,2.036)
=1.772<2.004,
$$
也不能拒绝。

表 27.8 与表 27.9 汇总：

| 交集 $I$ | 阶段 1 $Z_I^{(1)}$ | 阶段 2 $Z_I^{(2)}$ | $Z_{I,2}$ | 阶段 3 $Z_I^{(3)}$ | $Z_{I,3}$ |
|---|---:|---:|---:|---:|---:|
| $\{1\}$ | −0.098 | −0.685 | −0.554 | — | — |
| $\{2\}$ | 0.862 | 0.864 | 1.220 | 2.048 | 2.179 |
| $\{3\}$ | — | 1.615 | 1.615 | 2.125 | 2.645 |
| $\{1,2\}$ | 0.510 | 0.512 | 0.723 | 2.048 | 1.772 |
| $\{1,3\}$ | −0.098 | 1.322 | 0.866 | 2.125 | 1.934 |
| $\{2,3\}$ | 0.862 | 1.322 | 1.545 | 1.867 | 2.339 |
| $\{1,2,3\}$ | 0.510 | 1.150 | 1.174 | 1.867 | 2.036 |

| 治疗 $j$ | 阶段 1 | 阶段 2 | 阶段 3 |
|---|---:|---:|---:|
| 1 | −0.098 | −0.554 | — |
| 2 | 0.510 | 0.723 | 1.772 |
| 3 | — | 0.866 | 1.934 |

| 治疗 $j$ | 阶段 1 | 阶段 2 | 阶段 3 |
|---|---:|---:|---:|
| 1 | 0.539 | 0.710 | — |
| 2 | 0.305 | 0.235 | 0.038 |
| 3 | — | 0.193 | 0.027 |

> **表 27.8/27.9 来源**：原书印刷页 508–509；`code/chapter-27.R` 复算的调整后 Z 与书中一致。

### 27.3.3 加入治疗的代价

如果不看多重性，治疗 3 的未调整累积 Z 是 $2.645$，在单侧 $0.025$ 下对应 P 值约 $0.004$，非常显著。如果治疗 3 是一个独立的两组试验，这个结果足以支持上市申请。

但在 MAMS 中，治疗 3 的调整后 Z 只有 $1.934$，低于 $b_3=2.004$，不能拒绝。差别来自哪里？

来自交集 $H_{\{1,3\}}$。治疗 1 的阶段 1 Z 是 $-0.098$，阶段 2 是 $1.322$，把治疗 3 的 $2.125$ 拉低到累积 $1.934$。闭合程序要求：如果治疗 3 要胜出，那么“治疗 1 或治疗 3 至少有一个有效”这个交集也必须被拒绝。治疗 1 的表现太差，导致这个交集过不了线，从而拖累了治疗 3。

> **作者观点**：原书引用 Posch et al. (2005) 的说法，称这可能是“拒绝新原假设的严重代价”（a serious penalty for the rejection of the new null hypothesis）。加入治疗组能共享对照、共享基础设施，但统计上要付出代价；这个代价不是bug，而是 FWER 保护的必要成本。

### 27.3.4 交互图：2.645 为什么变成 1.934

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 27.3　加入治疗 3：未调整 Z 与调整后 Z 的差距</p>
    <p class="viz-sub">示例 2 阶段 3 的四个含治疗 3 的交集。柱高为累积 Z；虚线为 $b_3=2.004$。未调整的 $Z_{\{3\},3}=2.645$ 过线，但调整后 Z 取最小值 $1.934$，不过线。数据为原书表 27.8/27.9。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch27-sub3">选择交集 $I$</label>
        <select id="ch27-sub3">
          <option value="0" selected>$\{3\}$（未调整）</option>
          <option value="1">$\{1,3\}$</option>
          <option value="2">$\{2,3\}$</option>
          <option value="3">$\{1,2,3\}$</option>
        </select>
      </div>
    </div>
    <div id="ch27-fig3"></div>
    <div class="viz-readout" id="ch27-read3"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>调整后 Z 的来源（最小值）</span>
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.6"></span>其他交集</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>$b_3$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch27-fig3");
    var sel = document.getElementById("ch27-sub3");
    if (!host || !sel || !window.Sequential || !window.CH27) return;
    var D = window.CH27, Chart = window.Sequential.Chart;
    var order = ["{3}", "{1,3}", "{2,3}", "{1,2,3}"];
    var rows = order.map(function (lab) {
      var s = D.ex2subs.filter(function (q) { return q.label === lab; })[0];
      return { label: lab, vals: s ? s.C : [null, null, null] };
    });

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var pick = +sel.value;
      var vals = rows.map(function (r) { return r.vals[2]; });
      var zmin = Math.min.apply(null, vals);
      var chart = new Chart(host, {
        height: 330,
        margin: { top: 18, right: 24, bottom: 44, left: 58 },
        xLabel: "含治疗 3 的交集", yLabel: "",
        xDomain: [0.5, 4.5], yDomain: [0, 3.0],
        xTickValues: [1, 2, 3, 4],
        xFormat: function (v) { return order[v - 1]; },
        yTicks: 6
      });
      chart.setScales([0.5, 4.5], [0, 3.0]).axes();
      chart.hline(D.b3[2], {
        color: "var(--series-4)", dash: "5 4",
        label: "b3 = " + D.b3[2].toFixed(3)
      });
      chart.hline(2.645, {
        color: "var(--series-3)", dash: "2 4",
        label: "未调整 2.645"
      });
      rows.forEach(function (r, i) {
        var v = r.vals[2];
        var isMin = Math.abs(v - zmin) < 1e-9;
        var isPick = i === pick;
        chart.rect(i + 0.2, 0, 0.6, v, {
          color: isMin ? "var(--series-2)" : "var(--series-1)",
          opacity: isPick ? 1 : (isMin ? 0.95 : 0.45)
        });
        chart.label(i + 0.5, v + 0.07, v.toFixed(3), { anchor: "middle" });
      });

      var r = rows[pick], v = r.vals[2];
      var msg = "交集 " + r.label + "：阶段 1→3 的累积 Z = " +
        r.vals.map(function (x) { return x === null ? "—" : x.toFixed(3); }).join(" → ") +
        "；阶段 3 的 Z = " + v.toFixed(3) + "。";
      if (Math.abs(v - zmin) < 1e-9) {
        msg += " 这是四个交集里的最小值，所以调整后 Z3,3 = " + zmin.toFixed(3) +
          "；它低于 b3 = " + D.b3[2].toFixed(3) + "，不能拒绝 H3。";
      } else {
        msg += " 它不是最小值；调整后 Z 由最小的 " + zmin.toFixed(3) + " 决定。";
      }
      document.getElementById("ch27-read3").textContent = msg;
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () {
    if (!window.Sequential || !window.CH27) return;
    init();
  });
})();
</script>
```

**读图提示**：

- 选 $\{3\}$：柱高 $2.645$，超过 $b_3=2.004$，看起来“应该拒绝”。
- 选 $\{1,3\}$：柱高 $1.934$，低于 $b_3$。它是最小值，所以调整后 Z 取它。
- 选 $\{2,3\}$ 或 $\{1,2,3\}$：柱高 $2.339$、$2.036$，都过线；但只要有一个交集不过线，闭合程序就不允许拒绝 $H_3$。
- 这张图是“加入治疗代价”的最直观解释：治疗 3 自己的数据很好，但治疗 1 的坏数据通过交集把它拖下水。

### 27.3.5 平台、伞式与篮式试验

原书在 §27.3 末尾把 MAMS 放到更大的试验设计版图中：

- **平台试验**（platform trial）：一个主方案（master protocol）下同时研究多种治疗，治疗可以随 time 加入或退出；通常有一个共同对照。
- **伞式试验**（umbrella trial）：同一疾病、不同亚组，每个亚组探索不同治疗。
- **篮式试验**（basket trial）：不同疾病、同一生物标志物或通路，用同一治疗检验多个适应证。

这三类设计都涉及“多个治疗/多个亚组 + 期中增减”，因此与 MAMS 的统计问题高度重叠。但它们的 FWER 控制策略并不统一：有的控制 FWER，有的只控制两两比较错误率（PWER），有的在探索性阶段不控制。原书在 §27.7 引用了这场争论，我们在后面再展开。

> **教学补充**：不要把“平台试验”当成“MAMS 的同义词”。MAMS 是一种**统计设计**，平台是一种**试验组织方式**；平台可以用 MAMS 的检验程序，也可以不用。判断一个平台试验是否控制 FWER，要看它的方案与检验程序，而不是看它叫不叫 platform。

---

## 27.4 检验效能、样本量与高效设计

### 27.4.1 五种检验效能定义

在一个有 $J$ 个治疗的 MAMS 试验里，“功效”不是一个数，而是取决于“什么算成功”。原书列出五种定义（Senn & Bretz 2007；Bretz, Koenig et al. 2009）：

| 定义 | 名称 | 概率 | 说明 |
|---|---|---|---|
| A | 全局功效（global power） | $\Pr_\theta\{\exists j:\text{拒绝 }H_j\}$ | 只要有一个拒绝就算成功，**包括假阳性** |
| B | 析取功效（disjunctive power） | $\Pr_\theta\{\exists j:\theta_j>0,\text{拒绝 }H_j\}$ | 至少拒绝一个**真实有效**的治疗 |
| C | 合取功效（conjunctive power） | $\Pr_\theta\{\forall j:\theta_j>0\Rightarrow\text{拒绝 }H_j\}$ | 所有真实有效的治疗都要被拒绝 |
| D | 最优治疗功效 | $\Pr_\theta\{\text{拒绝 }H_{j^*}\}$，$j^*=\arg\max_j\theta_j$ | 只关心最好的那个治疗 |
| E | 选择最优治疗的功效 | $\Pr_\theta\{\text{选中 }j^*\text{ 并拒绝 }H_{j^*}\}$ | 期中先选一个，再看是否拒绝 |

几点解释：

- **A 不是好定义**。它把“拒绝了一个无效治疗”也算成功；在 $J$ 很大、假阳性概率不低时，A 会给出虚高的功效。
- **B 适合“找到一个有效治疗”**。比如有多个剂量，只要有一个剂量有效就值得继续开发。
- **C 适合“所有有效治疗都要被确认”**。比如要同时申请多个剂量或多种适应证，漏掉一个就是失败。
- **D/E 适合“选出最好的治疗”**。D 假设不需要期中选择；E 明确把“选择”这一步算进成功概率。E 通常低于 D，因为选错最优治疗就失败。
- 如果真实有效的治疗只有一个，B、C、D、E 会很接近；如果多个治疗都有效，C 会明显低于 B。

> **作者观点**：Bretz, Koenig et al. (2009) 特别指出，现实中“最好的治疗”不一定只看疗效；安全性、给药便利性、成本都可能影响整体优劣。这时 C（所有有效治疗都确认）可能比 D/E 更合适。功效定义必须与试验目标一致，不能先算一个好看的数字再倒推目标。

### 27.4.2 交互图：五种定义什么时候算成功？

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 27.4　五种检验效能定义：什么算“成功”？</p>
    <p class="viz-sub">教学构造，用于比较定义，不是原书数字。勾选每个治疗是否真实有效（$\theta_j>0$）以及是否拒绝 $H_j$，观察 A–E 五种定义各自是否判定成功。</p>
  </div>
  <div class="viz-body">
    <div style="padding:10px 12px;border-bottom:1px solid var(--line)">
      <table style="width:100%;border-collapse:collapse;font-size:13px">
        <thead>
          <tr><th style="text-align:left;padding:4px 6px">治疗</th><th style="padding:4px 6px">真实有效 $\theta_j>0$</th><th style="padding:4px 6px">拒绝 $H_j$</th></tr>
        </thead>
        <tbody>
          <tr><td style="padding:4px 6px">治疗 1（默认最优）</td><td style="text-align:center"><input type="checkbox" id="ch27-th1" checked></td><td style="text-align:center"><input type="checkbox" id="ch27-rej1"></td></tr>
          <tr><td style="padding:4px 6px">治疗 2</td><td style="text-align:center"><input type="checkbox" id="ch27-th2"></td><td style="text-align:center"><input type="checkbox" id="ch27-rej2" checked></td></tr>
          <tr><td style="padding:4px 6px">治疗 3</td><td style="text-align:center"><input type="checkbox" id="ch27-th3"></td><td style="text-align:center"><input type="checkbox" id="ch27-rej3" checked></td></tr>
        </tbody>
      </table>
    </div>
    <div id="ch27-fig4"></div>
    <div class="viz-readout" id="ch27-read4"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch27-fig4");
    if (!host) return;
    var ids = ["1", "2", "3"];
    var th = ids.map(function (i) { return document.getElementById("ch27-th" + i); });
    var rej = ids.map(function (i) { return document.getElementById("ch27-rej" + i); });
    if (th.some(function (x) { return !x; }) || rej.some(function (x) { return !x; })) return;

    function row(name, formula, pass, note) {
      var color = pass === null ? "var(--ink-2)" : (pass ? "var(--series-1)" : "var(--series-4)");
      var mark = pass === null ? "—" : (pass ? "✓ 成功" : "✗ 失败");
      return '<div style="display:grid;grid-template-columns:44px 1fr 70px;gap:8px;align-items:start;padding:7px 0;border-bottom:1px solid var(--line)">' +
        '<div style="font-weight:700;color:' + color + '">' + name + '</div>' +
        '<div><div>' + formula + '</div><div class="muted" style="font-size:12px">' + note + '</div></div>' +
        '<div style="text-align:right;color:' + color + ';font-weight:600">' + mark + '</div></div>';
    }

    function update() {
      var tru = th.map(function (x) { return x.checked; });
      var rj = rej.map(function (x) { return x.checked; });
      var trueIdx = [];
      for (var i = 0; i < 3; i++) if (tru[i]) trueIdx.push(i);
      var anyRej = rj.some(Boolean);
      var anyTrueRej = trueIdx.some(function (i) { return rj[i]; });
      var allTrueRej = trueIdx.length > 0 && trueIdx.every(function (i) { return rj[i]; });
      var best = trueIdx.length ? trueIdx[0] : null;
      var bestRej = best !== null && rj[best];
      var falsePos = rj.some(function (v, i) { return v && !tru[i]; });

      var html = "";
      html += row("A", "至少拒绝一个 $H_j$（不论真假）", anyRej,
        falsePos ? "本例包含假阳性；A 仍判成功——这正是它不可取的原因。" : "没有假阳性时，A 与 B 接近。");
      html += row("B", "至少拒绝一个真实有效的 $H_j$", trueIdx.length ? anyTrueRej : null,
        trueIdx.length ? "只看真实有效的治疗。" : "没有真实有效的治疗，B 无定义。");
      html += row("C", "所有真实有效的 $H_j$ 都拒绝", trueIdx.length ? allTrueRej : null,
        trueIdx.length ? "漏掉任何一个真实有效治疗都算失败。" : "没有真实有效的治疗，C 无定义。");
      html += row("D", "拒绝最优治疗 $j^*$", best !== null ? bestRej : null,
        best !== null ? "假设最优治疗已知，不考虑选择错误。" : "没有真实有效的治疗，D 无定义。");
      html += row("E", "先选中 $j^*$，再拒绝 $H_{j^*}$", best !== null ? bestRej : null,
        best !== null ? "本例与 D 相同；若有选择错误，E 会更低。" : "没有真实有效的治疗，E 无定义。");
      host.innerHTML = html;

      var parts = [];
      parts.push("真实有效：" + (trueIdx.length ? trueIdx.map(function (i) { return "T" + (i + 1); }).join("、") : "无") + "。");
      parts.push("拒绝：" + (rj.map(function (v, i) { return v ? "T" + (i + 1) : null; }).filter(Boolean).join("、") || "无") + "。");
      if (falsePos) parts.push("存在假阳性，A 会把假阳性算作成功。");
      parts.push("因此 A " + (anyRej ? "成功" : "失败") + "，B " + (trueIdx.length ? (anyTrueRej ? "成功" : "失败") : "无定义") +
        "，C " + (trueIdx.length ? (allTrueRej ? "成功" : "失败") : "无定义") +
        "，D/E " + (best !== null ? (bestRej ? "成功" : "失败") : "无定义") + "。");
      document.getElementById("ch27-read4").textContent = parts.join(" ");
    }
    th.concat(rej).forEach(function (x) { x.addEventListener("change", update); });
    update();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 默认配置：治疗 1 真实有效但未被拒绝；治疗 2、3 无效却被拒绝。A 判成功，B/C/D/E 都失败。A 的“成功”完全来自两个假阳性——这就是原书说 A 不可取的原因。
- 勾选“治疗 1 拒绝”：B、C、D、E 都变成成功。因为治疗 1 是唯一真实有效的治疗，拒绝它就同时满足“至少一个真实有效被拒绝”（B）与“所有真实有效都被拒绝”（C）。
- 再勾选“治疗 2 真实有效”：C 要求治疗 1 与治疗 2 都被拒绝；只拒绝治疗 1 时 C 失败。这展示了“合取”与“析取”的差别。
- 这个图不涉及具体边界或样本量；它只负责把“成功”的定义说清楚。实际设计时，先用这张图选定定义，再用模拟算样本量。

### 27.4.3 达到指定功效

功效要求必须写成两件事：

1. **用哪种定义**（A–E）；
2. **在什么效应配置下**达到多少功效。

例如：“在 $\theta_1=0.5,\theta_2=0.3,\theta_3=0$ 时，析取功效至少 $0.8$。”没有这两项，\"功效 $0.8$\" 没有意义。

对给定的自适应设计形式，通常用**模拟**确定各阶段、各治疗所需样本量。原书提到 Posch et al. (2005) 的例子：三个治疗对对照，二分类终点，一次期中分析，期中要么选一个治疗、要么因无效停止；用模拟给出析取功效与每个治疗单独拒绝的概率。

Wassmer (2011) 建议一个实用的起点：先假设用简单的 Bonferroni 校正，算出所需样本量；再用更精细的程序（如 Dunnett）搜索更小的样本量。因为 Dunnett 通常比 Bonferroni 更有力，Bonferroni 的样本量是一个**保守上界**，可以作为搜索起点。

> **教学补充**：模拟设计时，不要只报告一个功效数字。至少报告：所用的功效定义、效应配置、各治疗被拒绝的概率、最大样本量、平均样本量、以及提前停止的概率。否则读者无法判断这个设计在别的场景下是否稳健。

### 27.4.4 高效设计的结论

原书综合 Bretz, Koenig et al. (2009)、Wassmer (2011)、Magirr, Stallard & Jaki (2014)、Ghosh et al. (2017) 等文献，给出几条结论：

1. **MAMS 比多个独立两组试验更有效率**。共享对照、头对头比较、期中减臂都贡献效率。
2. **交集检验的选择影响功效**：Bonferroni < Simes < Dunnett（在共同对照、正相关场景下）。这与示例 1 的时点差异一致。
3. **组合检验的权重影响有限**。等权重、按样本量加权、其他合理权重之间的差异通常不大；不要为了权重做过度优化。
4. **增加对照组比例可能小幅提高功效**，但可能不利于安全性数据的收集。若目标是发现罕见严重不良事件，新治疗组需要足够大的样本量。
5. **推断性无缝设计中，Ⅱ 期部分的相对规模越大，对最终分析的贡献越大**。Bretz, Koenig et al. (2009) 建议 Ⅱ 期阶段相对于 Ⅲ 期阶段应大于当前惯例。
6. **灵活设计与固定 MAMS 的争论**：Wassmer 认为灵活方法更好；Ghosh et al. (2017) 发现 Magirr–Jaki–Whitehead 型程序在某些场景下优于基于组合 P 值的方法（最极端例子：5 个治疗 + 对照，析取功效 $0.835$ vs $0.750$）。原书的立场是：没有普适最优，必须针对具体场景模拟。

> **作者观点**：原书引用 Bretz, Koenig et al. (2009) 的建议：\"在决定是否采用自适应设计时，重要的是确保最终选定的设计能充分回应研究的主要目标……开展广泛的模拟，对于理解和比较不同设计选项及期中决策策略的运行特性至关重要。\" 这句话可以当作本章的总结：**MAMS 的设计不是选一个公式，而是选一套在关键场景下都合理的决策规则**。

---

## 27.5 累积型 MAMS 设计

### 27.5.1 与分阶段 MAMS 的区别

前面讲的 MAMS 是**分阶段 MAMS**（stage-wise MAMS）：

- 每个阶段计算分阶段 P 值 / Z 值；
- 用组合检验跨阶段合并；
- 交集假设的检验基于这些组合统计量。

Ghosh, Liu & Mehta (2020) 提出**累积 MAMS**（cumulative MAMS）：

- 每个交集假设的检验基于**累积数据**上的最大得分统计量（maximum score statistic）；
- 每个 $H_I$ 的成组序贯检验在一个\"所有治疗都留在试验中\"的初始计划下定义；
- 若治疗被剔除或未来样本量改变，则**更新边界**，以保持条件 Ⅰ 类错误概率；
- 决策基于每个治疗效应的**充分统计量**，而不是组合 P 值。

这个区别听起来技术性很强，但直觉很简单：分阶段 MAMS 把每阶段的数据压缩成一个 P 值，再把这些 P 值组合起来；累积 MAMS 保留充分统计量，用全部累积数据直接做检验。后者利用了更多信息，因此通常更有效，但计算量也大得多。

### 27.5.2 效率收益

Ghosh, Liu & Mehta (2020) 报告了一个三阶段、三治疗对对照的例子：

| 设计 | 最大样本量 | 平均样本量 | 析取功效 |
|---|---:|---:|---:|
| 累积 MAMS | 388 | 343 | 0.647 |
| 分阶段 MAMS | 388 | 343 | 0.592 |
| 分阶段 MAMS（功效匹配） | 448 | 424 | 0.647 |

也就是说，在相同最大/平均样本量下，累积 MAMS 的析取功效高出 $0.055$；如果要把分阶段 MAMS 的功效提到 $0.647$，最大样本量要从 $388$ 增加到 $448$（约 $+15.5\%$），平均样本量从 $343$ 增加到 $424$（约 $+23.6\%$）。

> **数据来源**：原书 §27.5（印刷页 512）引用 Ghosh, Liu & Mehta (2020) 的数字；本讲未重做他们的模拟，只转述并计算百分比。

### 27.5.3 为什么更有效？

Ghosh, Liu & Mehta 给出的解释包括：

- **相关性的处理**：治疗效应估计之间相关；累积方法在检验时保留了这种相关结构，而组合 P 值的方法可能丢失部分信息。
- **条件 Ⅰ 类错误**：治疗被剔除或样本量改变后，累积方法更新边界以保持条件错误率；这比\"事先固定权重、事后不改\"更灵活。
- **充分统计量**：累积方法直接用充分统计量，理论上更接近最优检验。

原书还指出，这种方法可能推广到\"同一治疗在多个重叠亚组中检验\"的场景，因为亚组估计之间也相关。这是一个活跃的研究方向。

> **教学补充**：累积 MAMS 的计算需要多元正态/得分统计量的高维积分，普通 `integrate` 不够；Ghosh et al. (2017) 的拟蒙特卡洛（quasi-Monte Carlo）方法是关键。没有可靠的软件实现时，不要轻易在确证性试验中使用；先用模拟验证边界与 Ⅰ 类错误。

---

## 27.6 MAMS 试验终止时的推断

### 27.6.1 为什么比两阶段更难

第 26 章讨论过无缝 Ⅱ/Ⅲ 期试验（两阶段 MAMS 特例）的点估计与置信区间。那里有一些特殊性质：只有两个阶段、只有一个治疗被选中、条件分布可以用一维积分处理。到了 $K\ge3$ 的 MAMS，这些性质大多消失：

- 治疗可能在不同阶段被剔除；
- 剔除顺序可能依赖数据；
- 最终仍在试验中的治疗，其估计受到\"之前看过哪些治疗、哪些被剔除\"的影响；
- 要构造同时覆盖所有治疗的置信区间，难度更大。

### 27.6.2 条件无偏估计

Bowden & Glimm (2014) 把条件无偏估计的方法推广到 $K>2$ 的 MAMS。条件化的对象是：

- 每次分析后仍留在试验中的治疗集合；
- 同一次分析中被剔除的多个治疗之间的**排序**。

Stallard & Kimani (2018) 为\"试验结束时仍在组内\"的治疗给出**一致最小方差条件无偏估计**（UMVCUE），条件化对象是每次分析后保留的治疗集合。他们的方法要求**剔除规则事先给定**；如果规则太灵活，条件无偏性可能不成立。

原书引用 Stallard & Kimani 的评论：\"在完全灵活的做法下，甚至能否定义偏倚都尚不明确，因为这要对一个未指明的样本空间取期望。\" 这句话点出了灵活设计的根本困难：**你看过的数据越多、决策越自由，事后推断的参照系就越难定义**。

### 27.6.3 同时置信区间

原书给出一个基于第 26.6.3 节、Posch et al. (2005) 方案的构造。设 $J$ 个治疗，效应 $\theta_j$。对每个 $j$ 和每个 $\tilde\theta_j\in\mathbb R$，设立假设
$$
H_j(\tilde\theta_j):\theta_j\le\tilde\theta_j.
$$
对这些假设做 FWER $=\alpha$ 的成组序贯闭合检验。对每个 $j$，求出\"所有含 $H_j(\tilde\theta_j)$ 的交集都被拒绝\"的 $\tilde\theta_j$ 集合；这个集合的补集就是上侧置信区间
$$
(\theta_{L,j},\infty).
$$
于是同时覆盖率满足
$$
\Pr_\theta\{\theta_j\in(\theta_{L,j},\infty)\ \text{对一切 }j\}\ge1-\alpha.
$$

由于关于同一个 $\theta_j$ 的假设是嵌套的，只需考虑形如
$$
H_J(\tilde{\boldsymbol\theta}_J)
=\bigcap_{j\in J}H_j(\tilde\theta_j)
$$
的交集，其中 $J\subseteq\{1,\ldots,J\}$，$\tilde{\boldsymbol\theta}_J$ 是各 $\tilde\theta_j$ 的集合。

对每个交集，构造加权反正态成组序贯检验。在治疗 $j$ 仍在组内的阶段 $k$，定义
$$
z_j^{(k)}(\tilde\theta_j)
=(\hat\theta_{k,j}-\tilde\theta_j)\sqrt{\mathcal I^{(k)}},
$$
其中 $\hat\theta_{k,j}$ 是仅用阶段 $k$ 数据的估计，$\mathcal I^{(k)}$ 是其方差的倒数。假设各治疗与对照样本量相等，则同一 $\mathcal I^{(k)}$ 适用于所有治疗，且两个治疗的 $z$ 值相关系数为 $0.5$。

设阶段 $k$ 仍有 $m_k$ 个治疗在组内。用 Dunnett 检验计算交集 P 值。若 $j\in J_k$，含 $H_j(\tilde\theta_j)$ 的交集的最大阶段 $k$ P 值出现在其他 $\tilde\theta_i$（$i\in J_k,i\ne j$）都很大时：
$$
P_{j,k}(\tilde\theta_j)=P_D\bigl(m_k,0.5,z_j^{(k)}(\tilde\theta_j)\bigr),
\tag{27.1}
$$
对应
$$
Z_{j,k}(\tilde\theta_j)=\Phi^{-1}\bigl(1-P_{j,k}(\tilde\theta_j)\bigr).
$$
调整后累积 Z 为
$$
\tilde Z_{j,k}(\tilde\theta_j)
=
\frac{\sum_{i=1}^{k}w_i Z_{j,i}(\tilde\theta_j)}
{\bigl(\sum_{i=1}^{k}w_i^2\bigr)^{1/2}}.
$$
置信下限 $\theta_{L,j}$ 是使
$$
\tilde Z_{j,k}(\tilde\theta_j)=b_k
$$
的 $\tilde\theta_j$，其中 $k$ 是治疗 $j$ 仍在试验中的最后一个阶段，$b_k$ 是 Lehmacher–Wassmer 边界点。

### 27.6.4 两个缺点

原书明确指出这个方法的两个问题：

1. **检验与区间可能不一致**。用 MAMS 检验 $H_j(0):\theta_j\le0$ 时，可能拒绝 $H_j(0)$，但构造出的区间下界 $\theta_{L,j}<0$。这是因为置信区间对应的假设族更大（包含所有 $\tilde\theta_j$），检验的是更丰富的假设。解决办法是从更大的假设族出发，只有当基于 (27.1) 的检验拒绝 $H_j(0)$ 时，才拒绝 $H_j(0)$。
2. **早期拒绝时下界可能只比 0 大一点**。如果在较早的分析 $k$ 拒绝 $H_j(0)$，而 $\tilde Z_{j,k}(\tilde\theta_j)$ 只是略大于 $b_k$，那么 $\theta_{L,j}$ 也只是略大于 0；当 $\tilde Z_{j,k}=b_k$ 时，$\theta_{L,j}=0$。这与第 9 讲单一治疗成组序贯试验的置信区间形成对比：那里首次分析就拒绝时，下端点最高。MAMS 的灵活性使得\"按可能结果排序\"变得困难，因此很难复制第 9 讲的最优性。

> **教学补充**：如果你在论文里报告 MAMS 的置信区间，一定要说明它对应的是\"同时覆盖所有治疗\"还是\"逐个治疗\"，以及是否与检验决策相容。否则读者可能把\"检验拒绝但区间包含 0\"当成错误，而它其实是假设族不同带来的正常现象。

---

## 27.7 文献与平台试验的争论

### 27.7.1 早期 MAMS 与 STAMPEDE

原书指出，Royston, Parmar & Qian (2003) 较早给出了 MAMS 设计的表述，讨论的是以生存为终点的多组试验，并应用于卵巢癌研究。Sydes, Parmar, James et al. (2009) 报告的 **MRC STAMPEDE** 试验比较前列腺癌的多种治疗，设有 5 个阶段、4 个治疗组，是最早同步使用多臂多阶段的试验之一。

### 27.7.2 平台、伞式、篮式

Parmar, Sydes, Cafferty et al. (2017) 给出定义：

- **伞式方案**（umbrella protocol）：\"旨在纳入患同一种疾病、但被划分为若干亚组的患者，往往在每个亚组中探索不同治疗。\"
- **篮式方案**（basket protocol）：\"纳入患有许多不同疾病的患者，但这些患者被联系在一起，因为有一种治疗针对所有这些患者共有的通路。\"
- **平台试验**（platform trial）：以一个主方案为基础，研究某一疾病的多种治疗；研究人群、关键入组特征、结局指标等预先明确，多种干预可以在其上研究（Lawler, Hochman & Zarychanski 2022）。

原书举了几个例子：BATTLE-2（晚期非小细胞肺癌，四种治疗）、I-SPY 2（乳腺癌，八个亚组）、FOCUS4（晚期/转移性结直肠癌，伞式设计，五个子研究）。

### 27.7.3 FWER 还是 PWER？

更复杂的主方案可能随时间不断加入新治疗、定义新亚组。此时如何控制 Ⅰ 类错误，仍有争论：

- **Bratton, Parmar, Phillips et al. (2016)** 主张控制**两两比较错误率**（pairwise error rate, PWER），即每个治疗对对照的比较的 Ⅰ 类错误。
- **Wason et al. (2016)** 主张在确证性试验中控制 **FWER**。他们承认 Freidlin et al. (2008) 的相反意见（不同治疗臂对应不同治疗时，不必做多重性调整），但认为\"开展一项 MAMS 试验在概念上与依次实施一系列独立试验相当不同\"。
- Wason et al. 还指出，STAMPEDE 没有显式控制 FWER，而是控制 PWER（$0.013$），且不允许因有效性提前停止，因此总体 FWER 很可能也较低；但对于确证性试验，FWER 是更相关的量，因为它给出\"推荐一种无效治疗的最大概率\"。

> **作者观点**：原书没有强行站队，而是把争论呈现出来。对读者的实用建议是：**在方案里写清楚你控制的是 FWER 还是 PWER，并说明为什么这个选择适合本试验的监管与决策场景**。不要用\"MAMS\"这个标签代替对错误率的定义。

---

## 案例

### 案例 27.1　示例 1 的决策复盘

把示例 1 的 Dunnett 分析按阶段拆开：

| 阶段 | 治疗 | 调整后 Z | 边界 | 决定 |
|---|---|---:|---:|---|
| 1 | 1 | −0.060 | $a_1=-1.068$ | 继续 |
| 1 | 2 | 0.607 | — | 继续 |
| 1 | 3 | 0.457 | — | 继续 |
| 1 | 4 | 1.914 | $b_1=4.049$ | 继续 |
| 1 | 5 | 2.506 | — | 因毒性停止 |
| 2 | 1 | 0.148 | $a_2=0.451$ | 因无效停止 |
| 2 | 2 | 0.798 | $(a_2,b_2)$ | 继续 |
| 2 | 3 | 0.798 | $(a_2,b_2)$ | 继续 |
| 2 | 4 | 2.904 | $b_2=2.863$ | **拒绝 $H_4$** |
| 3 | 2 | 1.602 | $b_3=2.337$ | 继续 |
| 3 | 3 | 2.096 | $b_3=2.337$ | 继续 |
| 4 | 2 | 1.255 | $b_4=2.024$ | 不拒绝 |
| 4 | 3 | 2.608 | $b_4=2.024$ | **拒绝 $H_3$** |

这个案例要说明三件事：

1. **边界是分阶段的，不是一条水平线**。$b_1=4.049$ 很严，$b_4=2.024$ 较松；早期看数据要更谨慎。
2. **调整后 Z 可以“低于自己的单元素 Z”**。治疗 4 的 $Z_{\{4\},2}=3.572$，但 $\tilde Z_{4,2}=2.904$；治疗 5 的 $Z_{\{5\},1}=2.998$，但 $\tilde Z_{5,1}=2.506$。
3. **安全性停止与统计停止是两回事**。治疗 5 的停止与 $a_1$ 无关；它是 DMC 基于毒性的决定。

### 案例 27.2　同一数据、两种交集检验：治疗 4 早一期还是晚一期

同一份表 27.1/27.2 的数据：

- Dunnett：$\tilde Z_{4,2}=2.904>b_2=2.863$，阶段 2 拒绝。
- Simes：$\tilde Z_{4,2}=2.818<b_2=2.863$，阶段 2 不拒绝；阶段 3 的 $\tilde Z_{4,3}=3.272>b_3=2.337$，阶段 3 拒绝。

差别只有 $0.086$ 个 Z 单位，但意味着：

- 治疗 4 多入组一个阶段（阶段 3）；
- 多收集治疗 4 的 $Z_4^{(3)}=1.444$；
- 如果阶段 3 的资源有限，这个差别可能影响试验进度与成本。

这个案例说明：**交集检验的选择不是“技术细节”，它会改变试验的运营轨迹**。选择时要同时考虑假设（正态/相关 vs 正依赖）、功效、以及实施成本。

### 案例 27.3　加入治疗 3：$2.645$ 为什么变成 $1.934$

把示例 2 阶段 3 的四个交集拆开：

| 交集 | 累积 Z | 是否过 $b_3=2.004$ |
|---|---:|---|
| $\{3\}$ | 2.645 | 是 |
| $\{1,3\}$ | 1.934 | 否 |
| $\{2,3\}$ | 2.339 | 是 |
| $\{1,2,3\}$ | 2.036 | 是 |

调整后 Z 取最小值 $1.934$，所以 $H_3$ 不能拒绝。问题不在治疗 3，而在治疗 1：治疗 1 的阶段 1 Z 为 $-0.098$，阶段 2 为 $1.322$，把 $\{1,3\}$ 的累积 Z 拉低。

这个案例的教训：

- 加入治疗组时，新治疗要\"继承\"已有治疗的交集历史；
- 如果已有治疗表现很差，新治疗可能被拖累；
- 在决定加入之前，应该模拟\"已有治疗最差/最好\"两种情形下的新治疗功效。

### 案例 27.4　设计一个 MAMS：先选功效定义（教学构造）

假设某申办方要设计一个三治疗、三阶段的 MAMS 试验，终点为无进展生存期。以下不是原书数据，而是教学构造的决策过程：

1. **目标**：如果只是\"找到一个有效剂量\"，用析取功效 B；如果\"所有有效剂量都要申请\"，用合取功效 C；如果\"只开发最优剂量\"，用 D/E。
2. **效应配置**：假设三种剂量在乐观场景下 $\theta=(0.5,0.4,0.2)$，在悲观场景下 $\theta=(0.3,0.2,0.1)$。分别模拟。
3. **减臂规则**：无效停止用 $\tilde Z_{j,k}<a_k$；安全性停止单独定义，不经过 $a_k$。
4. **样本量**：先用 Bonferroni 算一个保守起点，再用 Dunnett 搜索更小样本量；报告最大/平均样本量与提前停止概率。
5. **敏感性**：比较 Dunnett 与 Simes；比较等权重与按样本量权重；比较不同对照分配比例。

这个案例没有\"标准答案\"；它要说明的是：**MAMS 的设计是一个多目标优化问题，不是一个公式代入问题**。原书反复强调模拟，就是因为解析计算很难覆盖所有期中决策路径。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 27.1　组合两个阶段</div>
<p>用表 27.1 验证 $Z_{\{1,2\},2}=0.929$ 与 $Z_{\{1,2,3\},2}=0.798$。写出每一步的分子与分母。</p>
<details><summary>展开答案</summary>
<div><p>$Z_{\{1,2\}}^{(1)}=0.799$，$Z_{\{1,2\}}^{(2)}=0.514$，所以 $Z_{\{1,2\},2}=(0.799+0.514)/\sqrt2=0.929$。$Z_{\{1,2,3\}}^{(1)}=0.607$，$Z_{\{1,2,3\}}^{(2)}=0.522$，所以 $Z_{\{1,2,3\},2}=(0.607+0.522)/\sqrt2=0.798$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 27.2　治疗 4 的调整后 Z</div>
<p>为什么 $\tilde Z_{4,2}=2.904$ 来自 $\{1,2,3,4\}$，而不是 $\{4\}$？如果错误地只用 $\{4\}$，会得到什么结论？</p>
<details><summary>展开答案</summary>
<div><p>闭合程序要求所有含 4 的交集都拒绝。$\{4\}$ 的累积 Z 是 $3.572$，但 $\{1,2,3,4\}$ 的累积 Z 只有 $2.904$；后者更小，所以调整后 Z 取 $2.904$。如果只用 $\{4\}$，会误以为 $3.572$ 远大于 $b_2=2.863$，从而错误地认为证据更强；实际上含其他治疗的交集才是瓶颈。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 27.3　治疗 5 为什么不能拒绝</div>
<p>治疗 5 的阶段 1 Z 是 $2.998$，单侧 P 值约 $0.0014$。为什么它没有在阶段 1 被宣布有效？</p>
<details><summary>展开答案</summary>
<div><p>因为 MAMS 的调整后 Z 是 $2.506$，而阶段 1 的上边界是 $b_1=4.049$。$2.506<4.049$，不能拒绝。单侧 P 值 $0.0014$ 是\"单一治疗 vs 对照\"的朴素 P 值，没有考虑同时检验五个治疗并保留后续检验机会的多重性。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 27.4　Dunnett 交集 P 值</div>
<p>对 $I=\{1,2,3\}$，阶段 1 的最大 Z 是 $1.129$。用 $P_D(3,0.5,1.129)=0.2721$ 验证 $Z_{\{1,2,3\}}^{(1)}=0.607$。</p>
<details><summary>展开答案</summary>
<div><p>$Z=\Phi^{-1}(1-0.2721)=0.6066$，四舍五入为 $0.607$。这里的 $P_D$ 是三个等相关标准正态（相关 $0.5$）的最大值超过 $1.129$ 的概率，不是单个正态的尾概率。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 27.5　Simes 交集 P 值</div>
<p>用 $P_1^{(1)}=0.5239$、$P_2^{(1)}=0.1294$、$P_3^{(1)}=0.2081$ 计算 $P_{\{1,2,3\}}^{(1)}$，并验证 $Z=0.490$。</p>
<details><summary>展开答案</summary>
<div><p>排序：$0.1294,0.2081,0.5239$。Simes 统计量 $=\min(3\times0.1294,\ (3/2)\times0.2081,\ 0.5239)=\min(0.3882,0.31215,0.5239)=0.31215$。$Z=\Phi^{-1}(1-0.31215)=0.4898\approx0.490$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 27.6　Dunnett 与 Simes 的时点差</div>
<p>为什么治疗 4 在 Dunnett 下阶段 2 被拒绝，而在 Simes 下要到阶段 3？差别来自哪个数值？</p>
<details><summary>展开答案</summary>
<div><p>Dunnett 的阶段 2 调整后 Z 是 $2.904$，Simes 是 $2.818$；边界 $b_2=2.863$。Simes 低 $0.086$，刚好落在边界下方。Simes 只用 P 值排序，不利用共同对照的 $0.5$ 相关；Dunnett 利用了相关，因而在\"多治疗对同一对照\"场景下更有效。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 27.7　$4.409$ 还是 $4.049$？</div>
<p>原书 Simes 段落写 $b_1=4.409$，但边界表写 $4.049$。哪个是对的？这个笔误会影响决策吗？</p>
<details><summary>展开答案</summary>
<div><p>$4.049$ 是对的；$4.409$ 是数字转置笔误。阶段 1 所有调整后 Z 都小于 $2.506$，无论边界是 $4.049$ 还是 $4.409$，都不拒绝，所以决策不变。但引用边界时应使用 $4.049$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 27.8　加入治疗时的阶段 1 插补</div>
<p>示例 2 中，治疗 3 在阶段 1 后加入。写出 $Z_{\{1,3\}}^{(1)}$、$Z_{\{2,3\}}^{(1)}$、$Z_{\{1,2,3\}}^{(1)}$，并解释为什么可以这样插补。</p>
<details><summary>展开答案</summary>
<div><p>$Z_{\{1,3\}}^{(1)}=Z_{\{1\}}^{(1)}=-0.098$，$Z_{\{2,3\}}^{(1)}=Z_{\{2\}}^{(1)}=0.862$，$Z_{\{1,2,3\}}^{(1)}=Z_{\{1,2\}}^{(1)}=0.510$。因为 $H_{\{1,3\}}$ 蕴含 $H_{\{1\}}$，在 $H_{\{1,3\}}$ 下用 $H_{\{1\}}$ 的检验是有效的；其余同理。$H_{\{3\}}$ 没有阶段 1 数据，无法检验，所以没有 $Z_{\{3\}}^{(1)}$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 27.9　未调整的 $2.645$</div>
<p>验证 $Z_{\{3\},3}=(1.615+2.125)/\sqrt2=2.645$。为什么它不能直接用来拒绝 $H_3$？</p>
<details><summary>展开答案</summary>
<div><p>治疗 3 只有阶段 2 与阶段 3 的数据，等权组合为 $(1.615+2.125)/\sqrt2=2.645$。但闭合程序要求所有含 3 的交集都拒绝；$\{1,3\}$ 的累积 Z 只有 $1.934$，低于 $b_3=2.004$，所以不能拒绝。$2.645$ 只是单元素交集的 Z，不是调整后 Z。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 27.10　$1.934$ 的来源</div>
<p>计算 $Z_{\{1,3\},3}$，并说明治疗 1 的哪个阶段数据把它拉低。</p>
<details><summary>展开答案</summary>
<div><p>$Z_{\{1,3\},3}=(-0.098+1.322+2.125)/\sqrt3=3.349/1.732=1.934$。治疗 1 的阶段 1 Z 是 $-0.098$，阶段 2 是 $1.322$，都远低于治疗 3 的阶段 3 $2.125$；阶段 1 的负值尤其拖累。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 27.11　五种功效定义</div>
<p>设三个治疗中只有治疗 1 真实有效，但试验拒绝了治疗 1 与治疗 2。分别判断 A–E 是否成功。</p>
<details><summary>展开答案</summary>
<div><p>A：成功（至少一个拒绝）。B：成功（拒绝了一个真实有效的治疗 1）。C：成功（所有真实有效的治疗——只有治疗 1——都被拒绝）。D：成功（最优治疗 1 被拒绝）。E：如果选择正确且拒绝，成功；若选择错误，失败。注意 A 的成功包含了假阳性治疗 2，所以 A 不能区分\"真成功\"与\"假阳性\"。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 27.12　为什么全局功效不可取</div>
<p>举一个例子，说明全局功效 A 会给出误导性的高值。</p>
<details><summary>展开答案</summary>
<div><p>设有 10 个治疗，全部无效；每次检验的假阳性率为 $0.025$，且相互独立。全局功效 A 是\"至少一个拒绝\"的概率，约为 $1-(0.975)^{10}=0.224$。也就是说，即使没有任何治疗有效，A 也有 $22.4\%$ 的\"成功\"概率。A 把假阳性当成功，因此不可取。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 27.13　累积 MAMS 的样本量</div>
<p>累积 MAMS 的最大/平均样本量为 $388/343$，析取功效 $0.647$；分阶段 MAMS 在同样样本量下功效 $0.592$。要把分阶段 MAMS 提到 $0.647$，样本量要增加到多少？计算最大样本量的相对增幅。</p>
<details><summary>展开答案</summary>
<div><p>最大样本量从 $388$ 增至 $448$，增幅 $(448-388)/388=15.46\%$；平均样本量从 $343$ 增至 $424$，增幅 $(424-343)/343=23.62\%$。这说明累积 MAMS 的效率优势可以转化为可观的样本量节省。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 27.14　早期拒绝的置信下限</div>
<p>为什么 MAMS 在早期分析拒绝 $H_j(0)$ 时，置信下限 $\theta_{L,j}$ 可能只比 0 大一点？</p>
<details><summary>展开答案</summary>
<div><p>置信下限由 $\tilde Z_{j,k}(\tilde\theta_j)=b_k$ 定义。如果在较早阶段 $k$ 拒绝，且 $\tilde Z_{j,k}(0)$ 只是略大于 $b_k$，那么使等式成立的 $\tilde\theta_j$ 也只会略大于 0；当 $\tilde Z_{j,k}(0)=b_k$ 时，$\theta_{L,j}=0$。这与第 9 讲单一治疗试验\"首次分析拒绝时下端点最高\"的结论不同，因为 MAMS 的灵活决策空间破坏了简单的结果排序。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 27.15　设计清单</div>
<p>为一个三治疗、三阶段的 MAMS 试验列出方案中必须预先写明的五件事。</p>
<details><summary>展开答案</summary>
<div><p>（1）交集检验方法（Dunnett/Simes/Bonferroni）与相关性假设；（2）组合权重 $w_1,\ldots,w_K$；（3）上边界 $b_k$ 与下边界 $a_k$，以及下边界是否约束；（4）减臂规则（无效、安全性、有效）与加臂规则；（5）功效定义、目标效应配置、样本量与模拟场景。还应写明 DMC 的职责与数据访问规则。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 多组多阶段试验 | multi-arm multi-stage (MAMS) trial | 多个治疗臂 + 多个期中分析 |
| 无缝 Ⅱ/Ⅲ 期设计 | seamless Phase II/III design | MAMS 的两阶段特例 |
| 交集假设 | intersection hypothesis | $H_I=\cap_{j\in I}H_j$ |
| 闭合检验程序 | closed testing procedure (CTP) | 拒绝元素假设需拒绝所有含它的交集 |
| 组合检验 | combination test | 跨阶段合并 P 值/Z 值 |
| 加权反正态 | weighted inverse normal | $\sum w_k\Phi^{-1}(1-P^{(k)})$ |
| Lehmacher–Wassmer 边界 | Lehmacher–Wassmer boundary | 与任意组合检验配对的成组序贯边界 |
| 非约束性无效边界 | non-binding futility boundary | 越过它继续试验不破坏 FWER |
| 调整后累积 Z | adjusted cumulative Z | $\tilde Z_{j,k}=\min_{I\ni j}Z_{I,k}$ |
| 调整后累积 P | adjusted cumulative P | $\tilde P_{j,k}=\max_{I\ni j}P_{I,k}$ |
| 无效停止 | futility stopping | 因疗效不足停止治疗臂 |
| 安全性停止 | safety stopping | 因不良事件停止治疗臂 |
| 已停止治疗 | discontinued treatment | 不再收集数据的治疗 |
| 插补 | imputation | 用子集统计量代替含已停止/新加入治疗的交集 |
| Dunnett 检验 | Dunnett's test | 多治疗对共同对照的参数检验 |
| Simes 检验 | Simes' test | 基于排序 P 值的交集检验 |
| 族错误率 | family-wise error rate (FWER) | 至少一个假阳性的概率 |
| 全局功效 | global power | 至少拒绝一个，包括假阳性 |
| 析取功效 | disjunctive power | 至少拒绝一个真实有效治疗 |
| 合取功效 | conjunctive power | 拒绝所有真实有效治疗 |
| 最优治疗功效 | power for the best treatment | 拒绝真正最优治疗 |
| 选择最优治疗的功效 | power with selection | 选中并拒绝最优治疗 |
| 累积 MAMS | cumulative MAMS | 基于充分统计量与条件错误率的 MAMS |
| 充分统计量 | sufficient statistic | 包含全部样本信息的统计量 |
| 条件 Ⅰ 类错误 | conditional Type I error | 给定前期数据/决策后的错误率 |
| 拟蒙特卡洛 | quasi-Monte Carlo | 高维积分的数值方法 |
| 平台试验 | platform trial | 主方案下多种治疗可增减 |
| 伞式试验 | umbrella trial | 同一疾病的不同亚组 |
| 篮式试验 | basket trial | 不同疾病的同一通路/标志物 |
| 主方案 | master protocol | 平台/伞式/篮式的总体框架 |
| 两两比较错误率 | pairwise error rate (PWER) | 单个治疗对对照的错误率 |
| 条件无偏估计 | conditionally unbiased estimate | 给定选择路径后的无偏估计 |
| UMVCUE | uniform minimum variance conditionally unbiased estimate | 一致最小方差条件无偏估计 |
| 选择偏倚 | selection bias | 因数据驱动选择导致的估计偏差 |
| 治疗臂 | treatment arm | 试验中的一个治疗组 |

---

## 易错点

1. **把 MAMS 当成多个独立两组试验的简单拼接。** MAMS 共享对照、共享闭合程序；多重性校正与交集结构是它的核心。
2. **把调整后 Z 当成普通 Z。** $\tilde Z_{j,k}$ 是含 $j$ 的所有交集累积 Z 的最小值；它的零分布不是 $N(0,1)$。
3. **用 $1.96$ 作为 MAMS 的拒绝界。** 每个阶段有自己的 $b_k$；阶段 1 的 $b_1$ 可能高达 $4.049$。
4. **忘记 $b_k$ 是分阶段的。** 早期更严、末期更松；不能拿最终边界去评判阶段 1。
5. **把无效边界当成约束性的。** $a_k$ 是非约束性的；越过它继续试验不破坏 FWER，但可能浪费资源。
6. **因安全性停止却去和 $a_k$ 比较。** 安全性停止是操作决定，不是统计无效停止。
7. **治疗停止后不再计算含它的交集。** 闭合程序仍需要这些交集；应按 §27.1.6 用剩余治疗子集代替。
8. **加入新治疗时伪造阶段 1 数据。** 只能用插补规则，把含新治疗的交集映射到不含它的子集。
9. **加入治疗后重新归一权重时用错阶段数。** 只对\"有数据的阶段\"重新归一；不要把所有 $K$ 个阶段都算进去。
10. **把未调整 Z 当调整后 Z 报告。** 示例 2 的 $2.645$ vs $1.934$ 就是典型；前者会误导读者。
11. **忽略共同对照的 $0.5$ 相关。** Dunnett 与 Simes 的差异，部分就来自是否利用这个相关。
12. **在负相关或未知依赖下滥用 Simes。** Simes 需要正依赖/TP2 条件；不满足时退回 Bonferroni 或 Dunnett。
13. **用全局功效 A 设计试验。** A 把假阳性算成功，会虚高功效。
14. **功效定义与目标不一致。** 如果目标是\"所有有效治疗都确认\"，却用析取功效 B，样本量会不足。
15. **只报告一个功效数字。** 必须报告效应配置、最大/平均样本量、提前停止概率。
16. **以为权重对效率影响很大。** 原书结论是影响有限；不要把调权重当成主要优化手段。
17. **忽略对照组比例对安全性数据的影响。** 增加对照比例可能小幅提高功效，但会减少新治疗的安全性暴露。
18. **把累积 MAMS 当成\"另一种组合检验\"。** 它基于充分统计量与条件错误率，计算与性质都不同。
19. **报告 MAMS 置信区间时不说明假设族。** 检验拒绝但区间包含 0，可能只是假设族不同，不一定是错误。
20. **在方案里只写\"控制 FWER\"，不写具体定义。** 必须写清是 FWER 还是 PWER、交集检验、边界、减臂/加臂规则与权重。

---

## 原书与译本问题记录

**130. 原书 Simes 段的 $b_1$ 数值笔误。** 印刷页 505 写 \"$b_1=4.409$\"，但同一节的边界表与公式给 $b_1=4.049$。$4.409$ 应是 $4.049$ 的数字转置。阶段 1 所有调整后 Z 都小于 $2.506$，所以无论用哪个值都不改变决策；但引用时应使用 $4.049$。

**131. 译本页首页码与公式/表格缺失。** `chapter38.html` 页首写 \"原书第 523–540 页\"，这是 PDF 物理页；原书印刷页是 498–515。双语块保留了文字，但表 27.1–27.9、Dunnett/Simes 交集公式、调整后 Z 的定义与加入治疗的插补规则排版不完整。本讲以 PDF 印刷页 498–515 逐段核对，公式与表格按原书重建。

**132. 原书 §27.6 的 $p$ 与 $J$ 混用。** 印刷页 513 写 \"where $J$ is a subset of $\{1,\ldots,p\}$\"，但本章的治疗数记作 $J$；按上下文应为 $\{1,\ldots,J\}$。这是记号不一致，不影响方法，但会让读者困惑。本讲统一用 $J$ 表示治疗数。

> 说明：本章的数值复算与上述文本问题无关。表 27.1/27.2 的原书数据、表 27.4/27.6/27.9 的调整后 Z 都由 R 独立复算；差异均在四舍五入范围内。

---

## 复现记录

本讲所有数值由 `code/chapter-27.R` 在 **R 4.6.0** 下实际运行（2026-11-05），运行耗时约 **0.11 秒**。依赖 **base R**；Dunnett 概率用一维积分 `integrate` 实现，调整后 Z 用逐个交集取最小值，无需模拟。

**实际输出摘要**：

- 边界：$b=(4.048,2.862,2.337,2.024)$，$a=(-1.067,0.451,1.353,2.024)$；书中展示为 $b_1=4.049$、$a_1=-1.068$，差异为舍入。
- 示例 1 阶段 1：$P_D(3,1.129)=0.272065$，$Z_{\{1,2,3\}}^{(1)}=0.606580$；调整后 Z 为 $(-0.060,0.607,0.457,1.914,2.506)$。
- 示例 1 Dunnett：表 27.4 的 5×4 调整后 Z 全部复现；阶段 2 的 $Z_{4,2}=2.904$、$Z_{1,2}=0.148$；阶段 4 的 $Z_{3,4}=2.608$、$Z_{2,4}=1.255$。
- 示例 1 Simes：表 27.6 的 5×4 调整后 Z 全部复现；阶段 1 的 $P_{\{1,2\}}=0.258800$、$Z=0.647049$；$P_{\{1,2,3\}}=0.312150$、$Z=0.489765$；阶段 2 的 $Z_{4,2}=2.818$，阶段 3 的 $Z_{4,3}=3.272$。
- 示例 2：表 27.9 的调整后 Z 全部复现；$Z_{\{3\},3}=2.645$，调整后 $Z_{3,3}=1.934$，差 $0.711$。
- 导出：`data/ch27-dunnett.csv`、`data/ch27-simes.csv`、`data/ch27-adjusted.csv`、`data/ch27-ex2.csv`、`data/ch27-boundaries.csv`、`assets/ch27-data.js`。

**未复现/未验证**：

- 原书的 MAMS 模拟（Posch et al. 2005、Bretz et al. 2009、Ghosh et al. 2017）没有原始代码与数据；本讲只转述结论与数字。
- 累积 MAMS 的样本量/功效数字（$388/343/0.647$ 等）来自 Ghosh, Liu & Mehta (2020)，本讲未重做拟蒙特卡洛模拟。
- MAMS 终止后的条件无偏估计与同时置信区间未写代码；本讲只按原书公式解释。
- 真实试验（STAMPEDE、BATTLE-2、I-SPY 2、FOCUS4）未做数据级复算。
- Dunnett 在样本量不等、方差未知、非正态下的计算未实现；本讲的 $0.5$ 相关与已知方差是示例设定。

---

## 复习清单

- [ ] 我能用一句话说明 MAMS 与多个独立两组试验的区别。
- [ ] 我能写出 $H_I$、$Z_I^{(k)}$、$Z_{I,k}$ 的定义。
- [ ] 我能解释加权反正态的权重为什么必须在设计阶段固定。
- [ ] 我能说明 Lehmacher–Wassmer 边界 $(a_k,b_k)$ 的作用。
- [ ] 我能解释\"非约束性无效边界\"的含义。
- [ ] 我能从闭合程序推出 $\tilde Z_{j,k}=\min_{I\ni j}Z_{I,k}$。
- [ ] 我能说明 $\tilde P_{j,k}$ 为什么取 max 而不是 min。
- [ ] 我能复算表 27.4 中治疗 4 阶段 2 的 $2.904$。
- [ ] 我能解释为什么治疗 4 的调整后 Z 不是 $3.572$。
- [ ] 我能复算治疗 1 阶段 2 的 $0.148$，并判断它低于 $a_2$。
- [ ] 我能说明治疗 5 为什么因毒性而不是因 $a_1$ 停止。
- [ ] 我能复算 Simes 的 $P_{\{1,2\}}=0.2588$ 与 $P_{\{1,2,3\}}=0.3121$。
- [ ] 我能解释 Dunnett 与 Simes 下治疗 4 拒绝时点为什么不同。
- [ ] 我能说明 $b_1=4.409$ 是笔误，正确值是 $4.049$。
- [ ] 我能写出加入治疗时对已完成阶段的插补规则。
- [ ] 我能复算示例 2 的 $Z_{\{3\},3}=2.645$ 与 $\tilde Z_{3,3}=1.934$。
- [ ] 我能解释为什么 $2.645$ 不能直接用于拒绝 $H_3$。
- [ ] 我能区分全局、析取、合取、最优治疗、选择最优治疗五种功效。
- [ ] 我能说明全局功效为什么不可取。
- [ ] 我能说出 MAMS 效率比较的三条主要结论。
- [ ] 我能说明累积 MAMS 与分阶段 MAMS 的关键区别。
- [ ] 我能解释 MAMS 置信区间为什么可能与检验不一致。
- [ ] 我能说出平台、伞式、篮式试验的定义与区别。
- [ ] 我能在方案中写清 FWER/PWER、边界、减臂/加臂规则与功效定义。

> **下一讲**：[第 28 章　富集设计：将治疗针对选定的亚人群](28-enrichment-designs.html) —— 从\"多个治疗\"转向\"多个亚组\"：当试验想从全体人群收窄到受益亚组时，CTP 与组合检验如何保证 FWER，又如何在亚组之间分配 $\alpha$。

