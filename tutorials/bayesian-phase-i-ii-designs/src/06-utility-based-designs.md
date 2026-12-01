# 第 6 章　基于效用的设计

## 学习目标

读完这一讲，你应该能够：

1. 说明“基本结局”“效用”“平均效用”分别指什么，以及为什么当结局比二元指标更复杂时，需要把结局映射成一个数值。
2. 用三水平有序结局的例子复算两种效用赋值下的方案排序，并求出排序反转的临界效用值。
3. 在 $2\times2$ 联合结局中说明为什么只需向医生提炼两个效用 $U(0,0)$、$U(1,1)$，并能写出平均效用 (6.1)。
4. 把任意 $2\times2$ 效用函数近似映射为 EffTox 权衡等值线，解释“等值线为直线”的条件 $U(0,0)+U(1,1)=100$，并识别病态效用。
5. 读懂 16 格效用表 6.1 的单调约束与临床含义，说明把毒性二分类会损失什么信息。
6. 复述作者关于“效用主观性”的辩护，同时指出其适用边界：谁的效用、基数性假设、儿科代理与动态偏好。
7. 区分参数平均效用 (6.2)、后验平均效用 (6.3) 与后验预测平均效用 (6.4)，并解释最优方案 $\rho_n^{opt}$ 的含义。
8. 写出毒性规则 (6.5) 与无效性规则 (6.6)，构造可接受方案集 $\mathcal A_n$，说明为什么不能只最大化后验平均效用。
9. 计算设计评价指标 $R_{select}$ 与 $R_{treat}$，解释效用敏感性分析的“试验前模拟”与“试验后重分析”。
10. 写出 DIPG 放疗试验的饱和边际模型 (6.7)–(6.9)、Gaussian copula 联合分布、单调重参数 (6.10) 与 AR 概率 (6.11)。
11. 说明伪抽样先验、ESS 校准、六种模拟情景、AR 的“保险”作用，以及 $J=5$、$N$ 敏感性、$p=9$ 与 $p=31$ 的模型复杂度比较。
12. 识别本章若干内部不一致（Table 6.2 与正文 13.5、AR 范围 72–89 与表 6.5、交叉引用与记号），并说明教程如何处理。

## 先修检查

- **概率模型与条件概率**：$\Pr(A\mid B)=\Pr(A\cap B)/\Pr(B)$。本章的 $\lambda_{k,y,x}$ 是“在已经至少达到 $y-1$ 级的条件下，至少达到 $y$ 级”的条件概率，不是无条件概率。
- **有序结局**：$Y=0,1,\dots,m$ 的累积概率 $\bar\pi_y=\Pr(Y\ge y)$ 与点概率 $\pi_y=\Pr(Y=y)$ 之间的关系。若生疏，先记住 $\pi_y=\bar\pi_y-\bar\pi_{y+1}$（最后一级 $\bar\pi_{m+1}=0$）。
- **Logistic 模型**：$\operatorname{logit}(p)=\log\{p/(1-p)\}$，$\operatorname{logit}^{-1}$ 是 expit；第 3、4 讲已反复使用。
- **贝叶斯后验与后验预测**：$p(\theta\mid\mathcal D_n)\propto\mathcal L(\mathcal D_n\mid\theta)p(\theta)$；后验预测概率 $\pi(y\mid\rho,\mathcal D_n)=\int \pi(y\mid\rho,\theta)p(\theta\mid\mathcal D_n)d\theta$。第 3、4、5 讲已使用。
- **Copula**：给定两个边际分布，用一个相关参数构造联合分布。第 4 讲用 FGM copula；本章用 **Gaussian copula**。两者不是同一个模型，相关参数的含义也不同。
- **EffTox 的可接受性门控**：第 4 讲的“疗效–毒性权衡等值线 + 可接受剂量集”。本章把二元结局推广到有序结局，并用效用取代显式权衡函数 $\phi$；但“先过安全/无效性门控，再在可接受集内选最优”的结构没有变。
- **自适应随机化（AR）**：第 2 讲介绍过“按后验好结局概率分配患者”。本章的 (6.11) 是它在有序结局上的一个具体实现。

---

## 6.0 本章地图：把“疗效–毒性”压成一个数，再在可接受集内做决策

第 4、5 章的 EffTox 用两个边际概率 $(\pi_E,\pi_T)$ 和一个显式权衡函数 $\phi(\pi_E,\pi_T)$ 做决策。第 6 章换了一条路线：

$$
\boxed{
\text{先给每个基本结局 }y\text{ 赋一个效用 }U(y)
\;\to\;
\text{再对结局分布取平均，得到平均效用}
\;\to\;
\text{在可接受方案集内最大化后验平均效用}
}
$$

这条路线有三个直接后果：

1. **不再需要显式权衡等值线**。疗效与毒性的权衡被编码在 $U(y)$ 的数值里；对 $2\times2$ 结局只需问医生两个数，对 $4\times4$ 结局需要问 14 个中间数。
2. **可以处理有序、联合、甚至连续结局**。二元结局只是 $U(0)=0,U(1)=100$ 的特例；三水平、四水平、双变量有序结局都能放进同一个框架。
3. **决策目标变成“患者结局的期望效用”**，而不是“剂量–结局曲线的某个参数”。这也带来新的问题：效用是主观的、平均效用是基数性的、纯最大化可能选出“所有方案都太毒”的荒谬解，所以仍需要可接受性门控。

本章的四个部分可以对应成四个问题：

| 节 | 问题 | 核心工具 |
|---|---|---|
| 6.1 | 怎样把结局变成效用？ | 基本结局、$[0,100]$ 锚定、Table 6.1 |
| 6.2 | 效用是主观的，为什么还能用？ | 医生提炼、共识、与频率学主观选择的类比 |
| 6.3 | 有了效用之后，怎样做序贯决策？ | (6.1)–(6.6)、$R_{select}$、$R_{treat}$、敏感性 |
| 6.4 | 一个真实设计怎样落地？ | DIPG 放疗：有序边际、Gaussian copula、AR、模拟 |

读本章时固定问五个问题：

1. 基本结局 $y$ 是什么？是二元、有序、联合，还是连续？
2. 效用 $U(y)$ 怎样锚定、由谁提炼、满足什么单调约束？
3. 平均效用对哪个分布取平均？参数分布、后验分布，还是后验预测分布？
4. 可接受性标准是什么？只有毒性规则，还是同时有无效性规则？
5. 模拟评估哪些运行特性？$R_{select}$、$R_{treat}$、样本量、停止概率，还是模型复杂度？

---

## 6.1 为结局赋予效用

### 6.1.1 从二元指标到“基本结局”

先回忆最简单的二元情形。若 $Y=1$ 表示“达到至少 50% 的肿瘤缩小”，$Y=0$ 表示未达到，那么 $Y=1$ 显然优于 $Y=0$，概率

$$
\pi(\rho,\theta)=\Pr(Y=1\mid\rho,\theta)
$$

越大，方案 $\rho$ 越好。此时**不需要效用**：结局本身已经是一个“好/坏”指标，概率就是可取度的完整度量。

问题出现在结局比二元指标更复杂的时候。原书给了三个递进的例子：

- **例 1**：$Y$ 是三水平有序变量，0=无缓解、1=部分缓解、2=完全缓解。两个方案的概率向量分别是 $(.30,.20,.50)$ 与 $(.10,.50,.40)$。一个方案完全缓解率更高，另一个部分缓解率高得多、无缓解率更低；谁更好没有显然答案。
- **例 2**：$Y=(Y_E,Y_T)$ 是双变量二元结局，四种基本结局 $(0,0),(0,1),(1,0),(1,1)$。EffTox 用权衡函数处理；效用路线则给四个格子赋数。
- **例 3**：$Y=(Y_E,Y_T)$ 是 $4\times4$ 有序联合结局，疗效评分 0–3、毒性严重度低/中/高/重。16 个格子需要一个完整的效用表。

这三个例子共同说明：**当结局不是单一好/坏指标时，“概率大”不再自动等于“方案好”**。需要把每个基本结局的相对可取度显式写出来，才能把多维概率压成一个可比较的数。

---

### 6.1.2 三水平结局：效用赋值可以反转方案排序

仍用原书例 1。设两个方案的概率向量为

$$
\pi(\rho_1)=(.30,.20,.50),\qquad \pi(\rho_2)=(.10,.50,.40),
$$

分别对应 $Y=0,1,2$。给三个结局赋效用 $U(0),U(1),U(2)$，平均效用为

$$
\overline U(\rho)=\sum_{y=0}^{2}U(y)\pi_y(\rho).
$$

取 $U(0)=0,U(2)=100$，只改变中间结局的效用 $U(1)$：

- 若 $U(1)=60$：

$$
\overline U(\rho_1)=0\times.30+60\times.20+100\times.50=62,
$$
$$
\overline U(\rho_2)=0\times.10+60\times.50+100\times.40=70.
$$

$\rho_2$ 更好。

- 若 $U(1)=20$：

$$
\overline U(\rho_1)=0\times.30+20\times.20+100\times.50=54,
$$
$$
\overline U(\rho_2)=0\times.10+20\times.50+100\times.40=50.
$$

$\rho_1$ 更好。

**排序反转的临界点**可以手算。令两个平均效用相等：

$$
50+.2U(1)=40+.5U(1)
\;\Longrightarrow\;
U(1)=33.33.
$$

当 $U(1)<33.33$，$\rho_1$ 更好；当 $U(1)>33.33$，$\rho_2$ 更好。这不是“数据变了”，而是**价值判断变了**。原书用这个例子说明：效用不是事后装饰，它在设计阶段就决定了哪个方案会被选中。

```html
<div class="viz" data-viz id="viz-06-rank">
  <div class="viz-head">
    <p class="viz-title">图 6.1（教程重画原书 Example 1）　三水平结局的效用与方案排序</p>
    <p class="viz-sub">柱形为两个方案在 $Y=0,1,2$ 上的概率；水平虚线为当前效用赋值下的平均效用。拖动 $U(1)$，观察排序在 $U(1)=33.33$ 处反转。概率取自原书 Example 1；效用赋值是教学演示。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:280px">
        <label for="u1-06">中间结局效用 $U(1)$：<output id="u1-06-out">60</output></label>
        <input type="range" id="u1-06" min="0" max="100" step="0.01" value="60">
      </div>
      <div class="ctl" style="min-width:260px">
        <label>预设</label>
        <div style="display:flex;gap:8px;margin-top:5px">
          <button class="btn" data-u1-06="60">$U(1)=60$</button>
          <button class="btn" data-u1-06="20">$U(1)=20$</button>
          <button class="btn" data-u1-06="33.33">翻转点</button>
        </div>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-06-rank" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-06-rank"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>方案 ρ1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>方案 ρ2</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>平均效用（虚线）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-06-rank");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-06-rank");
    var slider = document.getElementById("u1-06");
    var lab = document.getElementById("u1-06-out");
    var probs = [[.30, .20, .50], [.10, .50, .40]];
    var names = ["无缓解", "部分缓解", "完全缓解"];
    var colors = ["var(--series-1)", "var(--series-2)"];

    function draw() {
      var u1 = +slider.value;
      lab.textContent = u1.toFixed(u1 % 1 ? 2 : 0);
      var U = [0, u1, 100];
      var means = probs.map(function (p) {
        return p[0] * U[0] + p[1] * U[1] + p[2] * U[2];
      });
      var chart = new Chart(host, {
        height: 340,
        xDomain: [0, 3], yDomain: [0, 100],
        xTickValues: [0.5, 1.5, 2.5],
        yTicks: 5,
        xLabel: "基本结局", yLabel: "概率 / 平均效用",
        xFormat: function (v) { return names[Math.round(v - .5)]; },
        yFormat: function (v) { return v.toFixed(0); }
      }).setScales([0, 3], [0, 100]).axes();

      for (var j = 0; j < 2; j++) {
        for (var k = 0; k < 3; k++) {
          var h = probs[j][k] * 100;
          chart.rect(k + .08 + j * .42, 0, .36, h, {
            color: colors[j], opacity: j ? .72 : 1
          });
          if (h > 8) {
            chart.text(chart.x(k + .26 + j * .42), chart.y(h) - 7,
                       probs[j][k].toFixed(2),
                       { anchor: "middle", size: 11, weight: 600 });
          }
        }
      }
      chart.hline(means[0], {
        color: "var(--series-1)", dash: "7 4",
        label: "ρ1 均值 " + means[0].toFixed(1)
      });
      chart.hline(means[1], {
        color: "var(--series-2)", dash: "2 4",
        label: "ρ2 均值 " + means[1].toFixed(1)
      });
      var diff = means[1] - means[0];
      var winner = Math.abs(diff) < .05 ? "两者持平" :
        (diff > 0 ? "ρ2 更好" : "ρ1 更好");
      out.innerHTML =
        "<strong>当前效用：$U=(0," + u1.toFixed(2) + ",100)$</strong>；" +
        "$\\overline U(\\rho_1)=" + means[0].toFixed(2) +
        "$，$\\overline U(\\rho_2)=" + means[1].toFixed(2) + "$。判为 <strong>" +
        winner + "</strong>（差 " + diff.toFixed(2) + "）。<br>" +
        "排序反转的临界值是 $U(1)=33.33$：低于它时 ρ1 的高完全缓解率占优；高于它时 ρ2 的高部分缓解率占优。" +
        "<br><span class='muted'>原书 p.106 报告 $U(1)=60$ 时 62 对 70，$U(1)=20$ 时 54 对 50；本图逐点复算一致。</span>";
    }
    slider.addEventListener("input", draw);
    var btns = host.parentNode.querySelectorAll("[data-u1-06]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        slider.value = b.getAttribute("data-u1-06");
        Array.prototype.forEach.call(btns, function (x) { x.classList.remove("on"); });
        b.classList.add("on");
        draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读**：先点 $U(1)=60$，ρ2 的均值线在 ρ1 上方；再点 $U(1)=20$，两条均值线交换位置。柱形概率完全没变，变的只是“部分缓解值多少”。这就是“效用赋值不是统计估计，而是设计输入”的最直接演示。

---

### 6.1.3 双变量二元结局：只问两个数

现在把结局设为 $Y=(Y_E,Y_T)$，四种基本结局为 $(0,0),(0,1),(1,0),(1,1)$。沿用第 4 讲的约定：$Y_E=1$ 是有效、$Y_T=1$ 是有毒。首先锚定最好与最坏：

$$
U(1,0)=100,\qquad U(0,1)=0.
$$

**最好**是“有效且无毒”，**最坏**是“无效且有毒”。剩下两个格子只需向医生提炼：

$$
U(0,0)=\text{无效但无毒},\qquad U(1,1)=\text{有效但有毒}.
$$

约束只有

$$
0\le U(0,0)\le 100,\qquad 0\le U(1,1)\le 100.
$$

注意：**没有要求 $U(1,1)>U(0,0)$ 或反过来**。一个医生可能认为“有效但有毒”比“无效但无毒”好；另一个医生可能认为“无效但无毒”更好。这个方向本身就是风险–获益判断的一部分。

剂量 $x$ 处的联合概率记为 $\pi(a,b\mid x,\theta)=\Pr(Y_E=a,Y_T=b\mid x,\theta)$。给定 $x$ 与 $\theta$，平均效用为

$$
\overline U(x,\theta)
=\sum_{a=0}^{1}\sum_{b=0}^{1}U(a,b)\,\pi(a,b\mid x,\theta). \tag{6.1}
$$

原书给了一组已知概率：

$$
\pi(0,0\mid x)=.40,\quad \pi(0,1\mid x)=.10,\quad
\pi(1,0\mid x)=.30,\quad \pi(1,1\mid x)=.20.
$$

于是

$$
\begin{aligned}
\overline U(x)
&=U(0,0)\times.40+0\times.10+100\times.30+U(1,1)\times.20\\
&=30+U(0,0)\times.40+U(1,1)\times.20.
\end{aligned}
$$

取 $U(0,0)=40,U(1,1)=70$，得 $\overline U(x)=60$。

**怎样解释这两个数？** 原书用比值与差值：

- $U(1,0)/U(1,1)=100/70=1.43$：对已经有效的患者，避免毒性使效用提高 43%。
- $U(1,0)/U(0,0)=100/40=2.5$：对没有毒性的患者，取得疗效使效用提高 150%。
- $U(1,0)-U(1,1)=30$：在有效的前提下，毒性的代价是 30 分。
- $U(1,0)-U(0,0)=60$：在无毒的前提下，疗效的收益是 60 分。

这些比值/差值没有绝对的“正确值”；它们的作用是让医生把“我为什么觉得这个剂量可以接受”说出来，并让不同医生之间的分歧可见。

---

### 6.1.4 从 $2\times2$ 效用函数到权衡等值线

效用路线与 EffTox 路线不是互斥的。原书给出一个**近似映射**：任给一个 $2\times2$ 效用函数 $\{U(a,b)\}$，都可以在 $(\\pi_E,\\pi_T)$ 平面上画出一族等值线，近似对应 EffTox 的权衡等值线。

构造分三步。

**第一步，假设疗效与毒性独立。** 近似联合概率为

$$
\pi(1,1)^*=\pi_E\pi_T,\quad
\pi(1,0)^*=\pi_E(1-\pi_T),\quad
\pi(0,1)^*=(1-\pi_E)\pi_T,\quad
\pi(0,0)^*=(1-\pi_E)(1-\pi_T).
$$

**第二步，算近似平均效用。** 代入 (6.1) 得

$$
\overline U^*(\pi_E,\pi_T)
=\sum_{a=0}^{1}\sum_{b=0}^{1}U(a,b)\,\pi(a,b)^*.
$$

**第三步，定义等值线。** 对给定的可取度 $\delta$，

$$
\mathcal C_\delta^*
=\{(\pi_E,\pi_T):\overline U^*(\pi_E,\pi_T)=\delta\}.
$$

以 $U(0,1)=0,U(1,0)=100$ 为例，把四项展开：

$$
\overline U^*(\pi_E,\pi_T)
=U(0,0)(1-\pi_E)(1-\pi_T)
+100\,\pi_E(1-\pi_T)
+U(1,1)\pi_E\pi_T.
$$

对给定的 $\pi_E$ 解出 $\pi_T$：

$$
\pi_T
=\frac{U(0,0)(1-\pi_E)+100\pi_E-\delta}
{U(0,0)(1-\pi_E)+\pi_E(100-U(1,1))}. \tag{6.0}
$$

这个闭式解是本教程为画图推出的；原书只给了隐式定义与 Figure 6.1。它让我们能直接验证 Figure 6.1 的四个等值线族。

**等值线什么时候有意义？** 原书强调：只有当 $\pi_E$ 随 $\pi_T$ 增大时，权衡等值线才有意义，形式上 $\partial\pi_E/\partial\pi_T>0$。理由是：如果疗效概率随毒性概率上升，那么“用更多毒性换更多疗效”的权衡才讲得通；若两者反方向变化，等值线会给出病态的区域。原书给出

$$
\frac{\partial\pi_E}{\partial\pi_T}
=\frac{(c+d\pi_E)^2}{bc-ad},
$$

其中 $a=\overline U-U(0,0)$，$b=U(0,0)-U(1,0)$，$c=U(0,1)-U(0,0)$，$d=U(0,0)-U(0,1)-U(1,0)+U(1,1)$。在 $U(0,1)=0,U(1,0)=100$ 下，令 $x=U(0,0)/100,y=U(1,1)/100$，可写成

$$
bc-ad=100\,\overline U(1-x)(1-y)+100(100-\overline U)xy>0.
$$

所以在本章的锚定下，这个近似等值线的斜率符号由 $bc-ad$ 控制；$bc-ad>0$ 时 $\partial\pi_E/\partial\pi_T>0$。

```html
<div class="viz" data-viz id="viz-06-contour">
  <div class="viz-head">
    <p class="viz-title">图 6.2（教程重画原书 Figure 6.1）　四个效用函数的近似权衡等值线</p>
    <p class="viz-sub">固定 $U(0,0)=30$、$U(0,1)=0$、$U(1,0)=100$，只改变 $U(1,1)$。曲线为独立近似下的 $\mathcal C_\delta^*$，$\delta=10,20,\ldots,90$；粗线为 $\delta=50$。四个预设对应原书 Figure 6.1 的四个面板。等值线级别原书未标注，教程取 $\delta=10,\ldots,90$ 作等间距示意。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:280px">
        <label for="u11-06">效用 $U(1,1)$：<output id="u11-06-out">50</output></label>
        <input type="range" id="u11-06" min="10" max="90" step="1" value="50">
      </div>
      <div class="ctl" style="min-width:320px">
        <label>原书四个面板</label>
        <div style="display:flex;gap:8px;margin-top:5px;flex-wrap:wrap">
          <button class="btn" data-u11-06="10">U(1,1)=10</button>
          <button class="btn primary" data-u11-06="50">U(1,1)=50</button>
          <button class="btn" data-u11-06="70">U(1,1)=70</button>
          <button class="btn" data-u11-06="90">U(1,1)=90</button>
        </div>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-06-contour" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-06-contour"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>δ=10…90（细线）</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>δ=50（粗线）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-06-contour");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-06-contour");
    var slider = document.getElementById("u11-06");
    var lab = document.getElementById("u11-06-out");
    var U00 = 30, U01 = 0, U10 = 100;

    function contourT(e, delta, U11) {
      var num = U00 * (1 - e) + U10 * e - delta;
      var den = U00 * (1 - e) + e * (U10 - U11);
      return num / den;
    }

    function draw() {
      var U11 = +slider.value;
      lab.textContent = U11.toFixed(0);
      var chart = new Chart(host, {
        height: 380,
        xDomain: [0, 1], yDomain: [0, 1],
        xTicks: 6, yTicks: 6,
        xLabel: "疗效概率 πE", yLabel: "毒性概率 πT",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      }).setScales([0, 1], [0, 1]).axes();

      for (var delta = 10; delta <= 90; delta += 10) {
        var pts = [], segs = [];
        for (var i = 0; i <= 240; i++) {
          var e = i / 240;
          var t = contourT(e, delta, U11);
          if (t >= 0 && t <= 1) {
            pts.push([e, t]);
          } else {
            if (pts.length > 1) segs.push(pts);
            pts = [];
          }
        }
        if (pts.length > 1) segs.push(pts);
        segs.forEach(function (s) {
          chart.line(s, {
            color: delta === 50 ? "var(--series-1)" : "var(--series-3)",
            width: delta === 50 ? 2.8 : 1.2,
            opacity: delta === 50 ? 1 : 0.55,
            dash: delta === 50 ? "none" : "4 4"
          });
        });
      }

      var costEff = U10 - U11;
      var costNoEff = U00 - U01;
      var linear = Math.abs(U00 + U11 - 100) < 1e-9;
      var bcad = 3500 - 20 * U11;
      var note;
      if (U11 <= 20) {
        note = "<strong>偏病态：</strong>有疗效者再遇毒性，效用下降 " + costEff +
          " 分；疗效在毒性面前几乎不值钱。";
      } else if (U11 >= 85) {
        note = "<strong>几乎不重视避免毒性：</strong>有疗效者再遇毒性只掉 " +
          costEff + " 分；只有把毒性看作无关紧要时才合理。";
      } else if (linear) {
        note = "<strong>等值线为直线：</strong>$U(0,0)+U(1,1)=100$；有疗效与无疗效时，毒性的代价都等于 " +
          costNoEff + " 分。";
      } else {
        note = "<strong>中间区：</strong>有疗效时毒性的代价为 " + costEff +
          " 分，无疗效时为 " + costNoEff + " 分。";
      }
      out.innerHTML =
        "<strong>$U=(30,0,100," + U11 + ")$</strong>；" +
        "$U(1,0)-U(1,1)=" + costEff + "$，$U(0,0)-U(0,1)=" + costNoEff + "$。" +
        note + "<br>" +
        "等值线斜率由 $bc-ad=" + bcad + ">0$ 控制，因此在本参数下 $\\partial\\pi_E/\\partial\\pi_T>0$；" +
        (linear ? "四条直线分别对应 δ=10,…,90。" : "曲线随 δ 增大向左上移动。") +
        "<br><span class='muted'>原书 Figure 6.1 的四个面板对应 U(1,1)=10、50、70、90；本图用连续滑块复现，曲线形状与闭式 (6.0) 逐点一致。δ 的级别是教程设定。</span>";
    }
    slider.addEventListener("input", draw);
    var btns = host.parentNode.querySelectorAll("[data-u11-06]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        slider.value = b.getAttribute("data-u11-06");
        Array.prototype.forEach.call(btns, function (x) { x.classList.remove("primary"); });
        b.classList.add("primary");
        draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读**：把滑块停在 10，曲线比较“弯”，且大 δ 的曲线挤在右下方——这是原书称为病态的效用：有疗效的人再遇毒性，效用掉 90 分，疗效几乎无法补偿毒性。停在 50，曲线向右上展开，是原书认为“在许多情形下合理”的效用。停在 70，所有等值线变成直线：$U(0,0)+U(1,1)=100$，有疗效与无疗效时毒性的代价都是 30 分。停在 90，曲线很陡且挤在左侧：几乎不重视避免毒性，只有把毒性看作无关紧要时才合理。

**一个容易误读的点**：等值线的“δ 越大越靠左上”表示“同样的疗效概率下允许更高的毒性”，也就是对毒性的容忍度更高。这不是“δ 大就一定更好”；δ 是等值线的可取度标签，不同效用函数的 δ 不可直接横向比较。

---

### 6.1.5 从 $2\times2$ 到 16 格：DIPG 放疗的效用表

原书例 3 是 DIPG（弥漫性内生型脑桥胶质瘤）放疗试验。DIPG 是侵袭性极强的儿童脑肿瘤，患者年龄中位数不到一岁，当时没有实质性抗病治疗；放疗的主要动机是**姑息**，不是治愈。试验要在三个剂量 40.00、45.76、53.39 Gy 中选最优。

结局定义：

- **毒性** $Y_T\in\{0,1,2,3\}$，对应低、中、高、重；由乏力、恶心/呕吐、头痛、皮肤炎症或脱屑、失明、脑水肿或坏死等组成，在放疗开始后 42 天内评价。
- **疗效** $Y_E\in\{0,1,2,3\}$，是三项“较基线有任何改善”指标之和：(1) 临床症状、(2) 肿瘤影像学表现、(3) 生活质量。第 42 天评分。
- 因此有 $4\times4=16$ 个基本结局。

**Table 6.1**（原书 p.110；本讲重画为 HTML 表）。行是疗效评分，列是毒性严重度；数值为放射肿瘤科医生给出的共识效用。

| 疗效 $Y_E$ | 毒性：低 | 中 | 高 | 重 |
|---:|---:|---:|---:|---:|
| 0 | 50 | 25 | 10 | 0 |
| 1 | 85 | 50 | 15 | 5 |
| 2 | 92 | 60 | 20 | 7 |
| 3 | 100 | 75 | 25 | 10 |

构造方法沿用同一套锚定：

- 最好结局 $U(3,\text{低})=100$；
- 最坏结局 $U(0,\text{重})=0$；
- 其余 14 个中间值由医生提炼，并满足两个单调约束：
  - 同一行从左到右递减（毒性越重，效用越低）；
  - 同一列从上到下递增（疗效越好，效用越高）。

这张表把“疗效–毒性权衡”量化成了很多具体的等价关系：

- $U(1,\text{中})=U(0,\text{低})=50$：**中等毒性**正好抵消**一项疗效改善**。
- $U(2,\text{中})=60$，$U(2,\text{高})=20$：对已经有两项疗效改善的患者，高毒性把效用压到中等毒性时的 $1/3$。
- $U(0,\text{中})=U(3,\text{高})=25$：**从无疗效到三项疗效全部改善**，正好抵消**毒性从中等到高**。这两个结局被认为同等可取。
- 所有格子都是正数，包括 $U(0,\text{低})=50$。这看似违反直觉：没有疗效为什么还有 50 分？因为这是姑息治疗，**即使没有抗病效应，避免重度毒性本身也有价值**。

**一个重要的设计含义**：效用表不是“把 16 个格子随便填满”。它要满足单调性，否则会出现“毒性更重反而效用更高”的悖论；它还要让医生能解释每一个等价关系。原书说，医生通常很乐意做这件事，因为这张表把他们平时的风险–获益判断显式化了。

---

### 交互演示：图 6.3　16 格效用表与“好结局”集合

```html
<div class="viz" data-viz id="viz-06-g">
  <div class="viz-head">
    <p class="viz-title">图 6.3（教程重画原书 Table 6.1 与 (6.11)）　效用阈值、好结局集合与 AR 概率</p>
    <p class="viz-sub">方格数值为 Table 6.1 的 16 个效用；粗边框表示 $U(y)\ge \underline U$，即“好结局”集合 $G$。边际概率取 Table 6.3，联合分布用 Gaussian copula（$\rho$ 可调）。阈值默认 25，与书中 $G$ 的定义一致。概率与 AR 结果为教程复算，不是 UAROET 输出。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:280px">
        <label for="uth-06">效用下限 $\underline U$：<output id="uth-06-out">25</output></label>
        <input type="range" id="uth-06" min="0" max="100" step="5" value="25">
      </div>
      <div class="ctl" style="min-width:280px">
        <label for="rho-06">Copula 相关参数 $\rho$：<output id="rho-06-out">0.10</output></label>
        <input type="range" id="rho-06" min="0" max="0.5" step="0.05" value="0.10">
      </div>
      <div class="ctl" style="min-width:260px">
        <label>查看剂量</label>
        <div style="display:flex;gap:8px;margin-top:5px">
          <button class="btn primary" data-dose-06="1">剂量 1</button>
          <button class="btn" data-dose-06="2">剂量 2</button>
          <button class="btn" data-dose-06="3">剂量 3</button>
        </div>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-06-g" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-06-g"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>效用越高颜色越深</span>
      <span class="item"><span class="swatch" style="background:transparent;border:2px solid var(--ink)"></span>好结局 $G$（$U\ge\underline U$）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-06-g");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-06-g");
    var uth = document.getElementById("uth-06");
    var rho = document.getElementById("rho-06");
    var uthOut = document.getElementById("uth-06-out");
    var rhoOut = document.getElementById("rho-06-out");
    var U = [
      [50, 25, 10, 0],
      [85, 50, 15, 5],
      [92, 60, 20, 7],
      [100, 75, 25, 10]
    ];
    var toxNames = ["低", "中", "高", "重"];
    var effNames = ["0", "1", "2", "3"];
    var tox = [
      [.65, .20, .12, .03],
      [.55, .25, .15, .05],
      [.40, .30, .23, .07]
    ];
    var eff = [
      [.20, .40, .35, .05],
      [.10, .30, .45, .15],
      [.10, .20, .50, .20]
    ];
    var curDose = 1;

    function normCdf(z) {
      var t = 1 / (1 + 0.2316419 * Math.abs(z));
      var d = 0.3989423 * Math.exp(-z * z / 2);
      var p = d * t * (0.3193815 + t * (-0.3565638 + t * (1.781478 +
              t * (-1.821256 + t * 1.330274))));
      return z > 0 ? 1 - p : p;
    }
    function normInv(p) {
      if (p <= 0) return -8;
      if (p >= 1) return 8;
      var lo = -8, hi = 8;
      for (var i = 0; i < 60; i++) {
        var mid = (lo + hi) / 2;
        if (normCdf(mid) < p) lo = mid; else hi = mid;
      }
      return (lo + hi) / 2;
    }
    function bvnCdf(u, v, r) {
      if (u <= 0 || v <= 0) return 0;
      if (u >= 1) return v;
      if (v >= 1) return u;
      var z1 = normInv(u), z2 = normInv(v);
      var n = 160, lo = -8, h = (z1 - lo) / n, s = 0;
      var den = Math.sqrt(1 - r * r);
      for (var i = 0; i <= n; i++) {
        var z = lo + i * h;
        var w = (i === 0 || i === n) ? 1 : (i % 2 ? 4 : 2);
        s += w * Math.exp(-z * z / 2) * normCdf((z2 - r * z) / den);
      }
      return s * h / (3 * Math.sqrt(2 * Math.PI));
    }
    function joint(pe, pt, r) {
      var Fe = [], Ft = [], FEm = [0], FTm = [0];
      var se = 0, st = 0;
      for (var i = 0; i < 4; i++) {
        se += pe[i]; st += pt[i];
        Fe.push(se); Ft.push(st);
        if (i < 3) { FEm.push(se); FTm.push(st); }
      }
      var J = [];
      for (var ye = 0; ye < 4; ye++) {
        J.push([]);
        for (var yt = 0; yt < 4; yt++) {
          J[ye].push(bvnCdf(Fe[ye], Ft[yt], r) - bvnCdf(Fe[ye], FTm[yt], r) -
                       bvnCdf(FEm[ye], Ft[yt], r) + bvnCdf(FEm[ye], FTm[yt], r));
        }
      }
      return J;
    }

    function draw() {
      var th = +uth.value, r = +rho.value;
      uthOut.textContent = th.toFixed(0);
      rhoOut.textContent = r.toFixed(2);
      var chart = new Chart(host, {
        height: 360,
        xDomain: [-.5, 3.5], yDomain: [-.5, 3.5],
        xTickValues: [0, 1, 2, 3], yTickValues: [0, 1, 2, 3],
        xLabel: "疗效评分 YE", yLabel: "毒性严重度 YT",
        xFormat: function (v) { return effNames[v]; },
        yFormat: function (v) { return toxNames[v]; }
      }).setScales([-.5, 3.5], [-.5, 3.5]).axes();

      for (var ye = 0; ye < 4; ye++) {
        for (var yt = 0; yt < 4; yt++) {
          var val = U[ye][yt];
          var isG = val >= th;
          chart.rect(ye - .42, yt - .42, .84, .84, {
            color: "var(--series-1)",
            opacity: 0.12 + 0.55 * (val / 100),
            stroke: isG ? "var(--ink)" : "none",
            strokeWidth: isG ? 2.4 : 0
          });
          chart.text(chart.x(ye), chart.y(yt), String(val), {
            anchor: "middle", size: 13, weight: 600,
            color: val >= 85 ? "#ffffff" : "var(--ink)"
          });
        }
      }
      var good = [];
      for (var ye = 0; ye < 4; ye++) {
        for (var yt = 0; yt < 4; yt++) if (U[ye][yt] >= th) good.push([ye, yt]);
      }
      var probs = [], norm = [];
      for (var x = 0; x < 3; x++) {
        var J = joint(eff[x], tox[x], r);
        var p = 0;
        good.forEach(function (cell) { p += J[cell[0]][cell[1]]; });
        probs.push(p);
      }
      var sum = probs.reduce(function (a, b) { return a + b; }, 0);
      norm = probs.map(function (p) { return sum > 0 ? p / sum : 0; });
      var rows = "";
      for (var x = 0; x < 3; x++) {
        rows += "<br>剂量 " + (x + 1) + "：$\\Pr(Y\\in G\\mid x=" + (x + 1) +
          ",\\mathcal D_n)=" + probs[x].toFixed(4) + "$，AR 权重 $r=" +
          norm[x].toFixed(4) + "$" + (curDose === x + 1 ? "（当前查看）" : "") + "。";
      }
      out.innerHTML =
        "<strong>阈值 $\\underline U=" + th + "$：好结局集合 $G$ 有 " +
        good.length + " 个格子。</strong>" +
        "剂量 1–3 的好结局概率与 AR 概率如下：" + rows +
        "<br>当前查看剂量 " + curDose + "：好结局概率 " +
        probs[curDose - 1].toFixed(4) + "，AR 权重 " +
        norm[curDose - 1].toFixed(4) + "。" +
        "<br><span class='muted'>Gaussian copula 的边际概率来自 Table 6.3；ρ=.10 时剂量 1–3 的复算效用为 64.59、64.59、57.02，与书中 64.6、64.6、57.0 一致。阈值改变时 G 与 AR 权重随之改变；这不是原书模拟输出。</span>";
    }
    uth.addEventListener("input", draw);
    rho.addEventListener("input", draw);
    var btns = host.parentNode.querySelectorAll("[data-dose-06]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        curDose = +b.getAttribute("data-dose-06");
        Array.prototype.forEach.call(btns, function (x) {
          x.classList.remove("primary");
        });
        b.classList.add("primary");
        draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读**：默认阈值 25 时，$G$ 包括所有“低毒性”格子、所有“中等毒性”格子，以及 $(3,\text{高})$ 一格，共 9 格。把阈值提高到 50，$G$ 缩小，AR 权重更偏向低剂量；把阈值降到 0，$G$ 变成全部 16 格，AR 权重只反映总的“非最坏”概率。$\rho$ 从 0 调到 .5，边际不变，联合概率变化，好结局概率与 AR 权重也随之变化。这演示了“效用阈值 → 好结局集合 → AR 概率”这条链条。

---

### 6.1.6 二分类会损失什么：Table 6.2 的信息坍缩

原书接着做了一个重要的反例：把毒性二分类。定义

$$
Y_T=1 \quad\text{若毒性为高或重},\qquad
Y_T=0 \quad\text{若毒性为低或中}.
$$

这样 16 格被压成 $4\times2$ 格。原书用“合并列的均值”得到 Table 6.2：

| 疗效 | 无毒性（低+中） | 有毒性（高+重） |
|---:|---:|---:|
| 0 | 37.5 | 5 |
| 1 | 67.5 | 10 |
| 2 | 76 | 13.5 |
| 3 | 87.5 | 17.5 |

原书正文接着写：使用 Table 6.2，“$(0,\text{中})$ 会被赋予 37.5，而 $(3,\text{高})$ 会被赋予 13.5”，于是前者“大约比后者可取三倍”。**这里有一个可以逐格核对的不一致**：

- Table 6.1 中 $U(3,\text{高})=25$，$U(3,\text{重})=10$，未加权平均是 $(25+10)/2=17.5$，正是 Table 6.2 第 3 行的“有毒性”列；
- 13.5 是第 2 行的平均：$(20+7)/2=13.5$；
- 所以正文把“第 3 行”误写成了“第 2 行”的数值；按表 6.2，$37.5/17.5=2.14$，不是“大约三倍”。

这不是一个无关紧要的笔误，因为它正是“二分类损失信息”的论据。正确的论据仍然成立，而且更强：

- 原表中 $(0,\text{中})$ 与 $(3,\text{高})$ 都等于 25，被认为是同等可取；
- 二分类后，$(0,\text{中})$ 落到“无毒性”列，$(3,\text{高})$ 落到“有毒性”列，数值变成 37.5 与 17.5，前者约为后者的 2.14 倍；
- 也就是说，二分类**凭空制造了一个原表没有的偏好顺序**。

更极端地，如果忽略疗效、只用二元的 DLT 指标做 Ⅰ 期设计，那么 Table 6.1 左边两列（低+中）的 8 个结局都会被看作“同样好”，尽管它们的效用从 25 到 100 不等。原书用这句话收尾：**当有序变量被二分类，或疗效被忽略时，剂量探索会损失重要信息。**

> **教学补充：二分类的“均值”应当加权。**
> Table 6.2 用的是列对的**未加权算术平均**。如果真的要构造“二分类后的效用”，更自然的定义是
> $$
> U^*(y_E,Y_T=0)=\frac{\sum_{y_T\in\{低,中\}}U(y_E,y_T)\pi(y_T\mid y_E,Y_T\in\{低,中\})}{\sum_{y_T\in\{低,中\}}\pi(y_T\mid y_E,Y_T\in\{低,中\})},
> $$
> 即按条件分布加权。原书没有给这个条件分布，所以只能用未加权平均做“示意”。这也意味着 Table 6.2 不是“二分类设计的真实期望效用”，而是一个说明信息损失的玩具表。教程保留原表数值，但把它标注为**示意性坍缩**。

---

## 6.2 效用的主观性

### 6.2.1 作者的辩护

一个常见的批评是：效用是主观赋的，所以基于效用的推断不可信。原书的回应可以概括为四点：

1. **效用来自医生的临床经验**。医生见过疾病的好结局与坏结局，也见过治疗带来的获益与毒性；他们给出的数值不是凭空拍的，而是把平时的风险–获益判断显式化。
2. **共识通常不难达成**。原书说，在多中心试验中用德尔菲法进行两三轮匿名问卷，通常能得到共识；共识效用取组均值。
3. **主观性不是效用路线独有的**。任何两样本检验都要选Ⅰ类错误、Ⅱ类错误、可检测差异 $\delta$ 和检验统计量；这些数值同样是主观选择，只是常被当作“客观标准”。
4. **患者本人的效用未必更可靠**。大多数 Ⅰ–Ⅱ 期患者没有经历过这些结局，缺乏赋予效用的经验基础；在情绪压力下，他们可能把最好结局赋 100、其余全赋 0。这种“不切实际的乐观”反而会误导治疗选择。

原书还给出一个重要的例外：**二线或更晚期治疗**的患者已经经历过一线治疗的结局（包括毒性），因此可能有合理依据给出 $U(y)$。但这类提炼必须在**设计阶段**完成，不能等患者入组时逐个问，否则设计无法预先模拟。

### 6.2.2 教学补充：三个必须追问的边界

作者的辩护有力，但不能把它读成“效用路线没有额外假设”。读这一节时至少要追问三件事：

**第一，谁的效用？** 原书的 DIPG 试验是儿童脑肿瘤，效用由放射肿瘤科医生提炼，不是患儿（绝大多数不到一岁，无法表达）也不是家长。医生的“姑息”偏好与家长的“哪怕延长几天、也愿意承受毒性”偏好可能不同。效用路线把“谁的价值”这个问题摆到了台面上；这不是缺点，但必须在设计文件里写清楚。若要做 caregiver proxy elicitation，应把家长/照护者的效用作为**敏感性分析**，而不是偷偷替换主分析。

**第二，效用是基数性的吗？** 平均效用 $\sum U(y)\pi(y)$ 要求 $U$ 至少是区间尺度：$U=60$ 与 $U=20$ 的差被认为等于 $U=100$ 与 $U=60$ 的差。仅靠“最好=100、最坏=0”的锚定，并不能保证这个性质。标准 gamble、time trade-off、visual analogue scale 等工具得到的效用尺度也不同。原书没有展开这一点；实务中应把效用表当作“有序偏好 + 可讨论的基数刻度”，并用敏感性分析检验结论对刻度变换的稳健性。

**第三，效用是固定的吗？** 患者在治疗过程中会适应毒性、重新评价生活质量；医生也会随着试验数据改变判断。原书把 $U(y)$ 固定为设计输入，这对模拟是必要的，但对临床解释是一个简化。一个折中是：主分析用共识效用，试验后用多组备选效用重分析（6.3.5 节），并报告结论是否改变。

### 6.2.3 对“频率学也有主观性”的论证要克制

原书用两样本二项检验的例子说：选 $\alpha=.05$、power $=.80$、$\delta=.25$ 本身就是主观的；且 $\Pr(\text{Ⅱ类错误})/\Pr(\text{Ⅰ类错误})=.20/.05=4$，说明“避免Ⅰ类错误远比避免Ⅱ类错误重要”。这个类比的方向是对的：**所有统计方法都含价值判断**。但“误差概率之比为 4”并不能逻辑地推出“Ⅰ类错误更重要”；它只是一个关于后果的相对价值判断，且 depends on the context。我们可以接受“主观选择普遍存在”，但不必接受“因此所有主观选择等价”。效用路线的优势在于它把价值判断**写出来、可审计、可做敏感性分析**；这正是它比“藏在检验界值里的主观性”更透明的地方。

---

## 6.3 基于效用的序贯决策

### 6.3.1 效用提炼

一旦入选标准、治疗方案、结局都确定，就可以提炼效用。原书的经验是：

- **对许多试验，直接问主要研究者（PI）就够了**。把效用的含义解释清楚，请 PI 给出所有 $U(y)$。在 $2\times2$ 到 $4\times4$ 的双变量结局中，这个过程“相当容易且自然”。
- **先写一版，再比较**。把初始数值写下来后，让 PI 比较那些效用相同或相近的结局，往往会促使其修改。例如，$U(1,\text{中})=U(0,\text{低})=50$ 是否真的意味着“一项疗效改善恰好抵消中等毒性”？如果 PI 觉得不对，就调整。
- **科室审阅**。设计模拟后，由 PI 的同事审阅；讨论可能带来轻微修改，但通常对运行特性影响很小或没有影响。
- **多中心用德尔菲法**。第一轮匿名问卷收集 $\{U(y)\}$；后续每一轮附上前一轮的平均值与匿名汇总，让每个人重新考虑；通常两三轮达成共识，共识效用取组均值。
- **患者参与有严格前提**。原书引用 Wong et al. (2012) 在肾细胞癌中对患者做访谈，试图建立“延长 PFS 与多种毒性风险”的权重。这种做法一般适用于**二线或更晚期治疗**：患者已经经历过一线治疗的结局，才有有意义的经验基础。
- **连续结局先分区间**。若 $Y_E$ 或 $Y_T$ 是连续变量，把定义域分成区间，当作离散结局来提炼；第 11、13 章会给出例子。

> **教学补充：提炼协议应当预注册。**
> 效用提炼不是“随便问一句”。至少要预先写清：锚定方式（最好=100、最坏=0）、提问顺序、是否允许并列、如何处理不一致、共识规则（均值/中位数/多数）、参与人角色（医生/患者/照护者）、以及是否做备选效用。原书没有给 DIPG 试验的完整问卷与医生人数，所以 Table 6.1 只能作为“已报告的共识表”，不能当作可重复的提炼实验。教程在第 6.7 节记录了这一点。

---

### 6.3.2 计算平均效用

贝叶斯框架里有两个不同但相关的量，原书都称为“方案 $\rho$ 的平均效用”。

**第一个是参数平均效用。** 给定 $\theta$，对 $Y\mid\rho,\theta$ 的分布取平均：

$$
\overline U(\rho,\theta)
=\sum_y U(y)\,\pi(y\mid\rho,\theta). \tag{6.2}
$$

这个量是 $\theta$ 的函数，未知；它回答“如果参数是 $\theta$，这个方案的平均效用是多少”。

**第二个是后验平均效用。** 对 $\theta$ 的后验取平均：

$$
\begin{aligned}
u(\rho,\mathcal D_n)
&=\operatorname E_\theta\{\overline U(\rho,\theta)\mid\mathcal D_n\}\\
&=\int_\theta \overline U(\rho,\theta)\,p(\theta\mid\mathcal D_n)\,d\theta\\
&=\int_\theta\sum_y U(y)\,\pi(y\mid\rho,\theta)\,p(\theta\mid\mathcal D_n)\,d\theta. \tag{6.3}
\end{aligned}
$$

这个量回答“在目前数据下，这个方案的期望效用是多少”。

**第三个等价形式是后验预测平均效用。** 交换求和与积分次序，定义后验预测概率

$$
\pi(y\mid\rho,\mathcal D_n)
=\int_\theta \pi(y\mid\rho,\theta)\,p(\theta\mid\mathcal D_n)\,d\theta,
$$

则

$$
u(\rho,\mathcal D_n)
=\sum_y U(y)\,\pi(y\mid\rho,\mathcal D_n). \tag{6.4}
$$

这个形式最好解释：**把一名未来患者用 $\rho$ 治疗，他的结局 $Y$ 服从后验预测分布；$u(\rho,\mathcal D_n)$ 就是这个患者结局效用的期望。** 注意不是“当前患者的效用”，也不是“参数的效用”。

若 $Y$ 连续，把 $\pi(y\mid\rho,\theta)$ 换成密度 $f(y\mid\rho,\theta)$，求和换成积分，其余不变。

给定 $\mathcal D_n$，最优方案为

$$
\rho_n^{opt}=\arg\max_{\rho\in\mathcal R} u(\rho,\mathcal D_n).
$$

**一个手算例子，验证 (6.3) 与 (6.4) 相等。** 设只有两个参数值 $\theta_a,\theta_b$，后验各 0.5。$2\times2$ 效用为 $U=(40,0,100,70)$。

- 在 $\theta_a$ 下，联合概率为 $(.40,.10,.30,.20)$，$\overline U(\rho,\theta_a)=60$。
- 在 $\theta_b$ 下，联合概率为 $(.20,.10,.50,.20)$，$\overline U(\rho,\theta_b)=8+0+50+14=72$。
- 后验平均：$u=.5\times60+.5\times72=66$。
- 后验预测概率：$(.30,.10,.40,.20)$；平均效用 $=.30\times40+.10\times0+.40\times100+.20\times70=12+0+40+14=66$。

两者相等，正是 Fubini 交换次序的结果。这个例子也说明：**先平均参数再算效用，与先算每个参数下的效用再平均，结果相同**；但若 $U$ 依赖于 $\theta$（例如效用随耐受性变化），这个等价就不一定成立。本章假设 $U(y)$ 固定。

原书特别提醒：最大化 $u(\rho,\mathcal D_n)$ 与“选择 $\rho$ 以优化 Fisher 信息矩阵的某个后验函数”是**完全不同**的目标。前者是患者结局的期望效用，后者是实验设计的信息量。两者可以相关，但不能混为一谈。

---

### 6.3.3 方案可接受性标准

**为什么不能只最大化 $u(\rho,\mathcal D_n)$？** 因为纯最大化可能选出一个“所有方案都太毒”的解：如果所有剂量都会导致严重毒性，数学上仍然有一个“相对最好”的剂量，但把它给患者是不合伦理的。原书还指出，决策论解可能带有设计时未预料的不良性质；这是很多研究者不愿用正式决策论方法的原因之一。

因此，和 EffTox 一样，要给方案加“门控”。对双变量有序结局，设 $k=E,T$，$y=1,\dots,m_k$，记

$$
\pi_k(y\mid\rho,\theta)=\Pr(Y_k=y\mid\rho,\theta),\qquad
\bar\pi_k(y\mid\rho,\theta)=\Pr(Y_k\ge y\mid\rho,\theta).
$$

**毒性规则。** 医生指定一个“足够高”的毒性水平 $y_T^*$，以及该水平及以上概率的上限 $\pi_T^*$。若

$$
\Pr\{\bar\pi_T(y_T^*\mid\rho,\theta)>\pi_T^*\mid\mathcal D_n\}>p_T, \tag{6.5}
$$

则称方案 $\rho$ **毒性不可接受**。这里 $p_T$ 是一个上侧概率界值；它控制“在多大后验把握下才宣判不可接受”。

**无效性规则。** 医生指定一个“足够好”的疗效水平 $y_E^*$，以及该水平及以上概率的下限 $\pi_E^*$。若

$$
\Pr\{\bar\pi_E(y_E^*\mid\rho,\theta)<\pi_E^*\mid\mathcal D_n\}>p_E, \tag{6.6}
$$

则称方案 $\rho$ **疗效不可接受**。这本质上是一条 Ⅱ 期无效性（futility）规则。

**可接受集。** 定义

$$
\mathcal A_n=\{\rho\in\mathcal R:\text{(6.5) 与 (6.6) 均不成立}\}.
$$

后续患者只被分配到 $\mathcal A_n$ 内的方案。若 $\mathcal A_n=\varnothing$，停止试验，不选任何剂量。

在 $Y_E,Y_T$ 都是二元时，(6.5)–(6.6) 退化为 EffTox 的两条标准。有些试验只用安全性规则 (6.5)，不设最低疗效要求；DIPG 试验就是如此。原书还提到其他基于数据的限制规则（如“不得跳级”），会在具体设计中加入。

> **教学补充：$p_T$ 与 $p_U$ 的方向。**
> DIPG 用 $p_U=.80$，即要求后验概率超过 .80 才判“毒性不可接受”。这是一个**偏保守的停止规则**：它不容易因为早期噪声而过早停止，但也意味着患者会更多暴露在不确定的毒性下。$p_U$ 不是“越接近 1 越安全”；它是在“过早停止”与“过晚停止”之间选一个政策点。原书称其为 conservative，指的是对“误停”保守，不是对患者风险保守。读设计时要把这句话拆开。

---

### 6.3.4 设计评价标准

模拟研究里，给定真实结局概率 $\pi^{true}(y\mid\rho)$，方案 $\rho$ 的真实平均效用是

$$
u^{true}(\rho)=\sum_y U(y)\,\pi^{true}(y\mid\rho).
$$

设最终选中的方案为 $\rho^{select}$，所有方案中真实效用的最大、最小值为 $u_{max},u_{min}$。定义

$$
R_{select}
=100\times
\frac{u^{true}(\rho^{select})-u_{min}}{u_{max}-u_{min}}.
$$

它回答：**最终选中的方案，相对于“最好可能”与“最差可能”，达到了多少？** 取值越大越好；100 表示选中最优，0 表示选中 scenario 下最差。

另一个指标针对试验内患者：

$$
R_{treat}
=100\times
\frac{\frac1N\sum_{i=1}^{N}u^{true}(\rho_{[i]})-u_{min}}
{u_{max}-u_{min}},
$$

其中 $\rho_{[i]}$ 是第 $i$ 位患者接受的方案，$N$ 是实际样本量。它回答：**试验中实际给患者的方案，平均而言有多好？** 同样越大越好。

**手算例子。** 三个剂量的真实效用为 50、60、70；设计最终选中剂量 2（效用 60），则 $R_{select}=100\times(60-50)/(70-50)=50$。若试验给 4 位患者的剂量依次为 1、2、2、3，真实效用为 50、60、60、70，平均 60，则 $R_{treat}=50$。两个指标恰好相同；但它们不必相同：一个设计可能最终选对，却在试验中把很多患者分到次优剂量（$R_{select}$ 高、$R_{treat}$ 低），也可能相反。

原书还建议记录每个方案的患者数、$Y_E$ 与 $Y_T$ 的分布。这些是解释 $R_{select}/R_{treat}$ 的背景，不应只看两个汇总数。

**一个实现上的空白。** 若某次模拟中 $\mathcal A_n$ 为空、没有选中任何剂量，$u^{true}(\rho^{select})$ 没有定义；原书没有说明此时 $R_{select}$ 如何计入。Table 6.5 用括号报告“停止且未选剂量”的百分比，但没有给出 $R_{select}$ 的处理规则。复算时不能假设“没选=最差”或“没选=不计”，否则会得到不同的数。这是第 6.7 节记录的一个可复现性问题。

---

### 6.3.5 效用敏感性分析

效用是主观的；一个设计在给定 $U$ 下表现如何，未必直观。原书区分两类敏感性分析：

**第一类：试验完成后的重分析。** 用共识效用开展试验，但在最终分析时用若干备选效用重复分析。备选效用应反映“与共识相比，更重视某个结局”的观点；每个备选应与共识在若干数值上有**实质差异**。这回答“如果别人有不同价值判断，结论会不会变”。

**第二类：试验开始前的模拟。** 用每个备选效用分别模拟整个试验，比较运行特性。这回答“如果设计从一开始就用另一套效用，选中比例、$R_{select}$、$R_{treat}$ 会怎样”。

在 $2\times2$ 情形，只需改 $U(0,0)$ 与 $U(1,1)$：

- 更重视疗效：提高 $U(1,1)$、降低 $U(0,0)$，例如从 $(40,70)$ 改为 $(30,75)$ 或 $(25,80)$；
- 更重视避免毒性：降低 $U(1,1)$、提高 $U(0,0)$，例如 $(50,60)$；
- 不要用极端值造成病态权衡，例如 $U(1,1)=10$ 或 $U(1,1)=90$（见 6.1.4）。

对 $4\times4$ 的 DIPG 表，则按同样方向调整中间值：更重视疗效就提高高效疗行、降低高毒性列的相对值；更重视安全就反过来。第 14 章的早产儿镇静试验会实际做这两类敏感性分析。

---

### 6.3.6 更精细的效用函数

效用不必只包含患者结局。原书给了一个简单的成本扩展：

$$
U(y,c_1,c_2)
=\sum_{i=1}^{N}U(Y_{[i]})-\lambda(c_1+c_2N).
$$

（这个成本扩展在原书中未编号；上式不是原书 (6.7)。）

其中 $c_1$ 是开展试验的固定成本，$c_2$ 是每位患者的成本，$\lambda$ 量化“患者结局效用”与“经济成本”之间的相对价值。$\lambda=0$ 时只剩患者结局；$\lambda$ 越大，成本越重要。

这个式子有三个需要说清的地方：

1. **左边是聚合效用，不是单个患者的效用。** $\sum_i U(Y_{[i]})$ 把整个试验所有患者的效用相加；这与 (6.1)–(6.4) 的“单个患者期望效用”不是一个层级。
2. **成本可能不该进入患者效用。** 若支付方与患者是不同主体，把成本塞进同一个 $U$ 会把分配问题伪装成技术问题。原书把它作为一个“更精细”的示例，不是说所有设计都该这样做。
3. **$\lambda$ 的标度依赖 $N$ 与 $c_2$。** 不同设计的 $N$ 不同，直接比较 $U(y,c_1,c_2)$ 可能把“样本量差异”误当成“效用差异”。若要比较，必须固定预算、固定 $\lambda$ 的口径，或做双向敏感性分析。

医学研究中效用函数的文献很多；原书点名 Berger (1985)、Anand (1995)、Sox et al. (1988) 作为入口。

---

## 6.4 脑肿瘤放射剂量的优化

### 6.4.1 结局、方向与可接受性

DIPG 试验的结局：

- $Y_T\in\{0,1,2,3\}$，0=低、3=重；**越大越坏**。
- $Y_E\in\{0,1,2,3\}$，0=最差、3=最好；**越大越好**。
- 所以 $m_E=m_T=3$，两个结局的方向相反。读模型时要先把这个方向记住，否则会把“$\bar\pi$ 递增”理解反。

原书写“$m_1=m_2=3$”，这里的 $m_1,m_2$ 指 $m_E,m_T$；教程统一用 $m_E,m_T$。

Table 6.1 的效用满足**可接受性单调性**：

$$
U(y_E,y_T)\ \text{随}\ y_T\ \text{降低或}\ y_E\ \text{提高而增大}.
$$

一个看似反直觉的点：$Y_E=0$ 的结局也有正效用（低毒性时 50 分）。这是因为 DIPG 预后极差、放疗是姑息性的；**即使没有抗病效应，避免重度毒性本身也有价值**。所以“疗效为 0 就一定效用为 0”只适用于治愈性场景，不适用于这里。

### 6.4.2 饱和边际模型

对 $k=E,T$，$y=1,\dots,m_k$，$x=1,\dots,J$，定义**条件继续概率**

$$
\lambda_{k,y,x}
=\Pr(Y_k\ge y\mid Y_k\ge y-1,x,\theta_k).
$$

这是“已经至少达到 $y-1$ 级”的条件下，再达到 $y$ 级的概率。给定单调递增的链接函数 $g$，边际模型假设为

$$
g(\lambda_{k,y,x})=\theta_{k,y,x},\qquad y=1,\dots,m_k,\ k=E,T, \tag{6.7}
$$

所有 $\theta_{k,y,x}$ 取实值。取 logit 链接时，

$$
\lambda_{k,y,x}=\frac{e^{\theta_{k,y,x}}}{1+e^{\theta_{k,y,x}}}.
$$

**为什么叫“饱和”？** 每个剂量 $x$ 对每个结局 $k$ 有 $m_k$ 个参数，$\dim(\theta_k)=Jm_k$，正好等于“指定 $J$ 个边际分布所需的点数”减去约束后的自由参数数。以 DIPG 为例：每个结局 4 个等级、3 个剂量，边际模型对每个结局有 $Jm_k=3\times3=9$ 个自由参数（每个剂量 3 个切点），两个结局共 18 个，再加 copula 的 $\rho$，共 19 个。它没有用“比例优势”之类的降维假设，所以能分别拟合每个剂量的每个切点。

**累积概率与点概率。** 记

$$
\bar\pi_{k,y,x}=\Pr(Y_k\ge y\mid x,\theta_k).
$$

由条件概率的链式法则：

$$
\bar\pi_{k,y,x}
=\prod_{r=1}^{y}\lambda_{k,r,x}
=\prod_{r=1}^{y}g^{-1}(\theta_{k,r,x}),\qquad y=1,\dots,m_k. \tag{6.8}
$$

所以 $\bar\pi_{k,y,x}$ 随 $y$ 递减（因为每乘一个 $\lambda\le1$）。点概率为

$$
\begin{aligned}
\pi_{k,y,x}
&=(1-\lambda_{k,y+1,x})\prod_{r=1}^{y}\lambda_{k,r,x},
&& y=1,\dots,m_k-1,\\
\pi_{k,m_k,x}
&=\prod_{r=1}^{m_k}\lambda_{k,r,x}. \tag{6.9}
\end{aligned}
$$

检验：所有点概率之和为 1。以 DIPG 的 $m_k=3$ 为例，

$$
\begin{aligned}
\pi_{k,0,x}&=1-\lambda_{k,1,x},\\
\pi_{k,1,x}&=\lambda_{k,1,x}-\lambda_{k,1,x}\lambda_{k,2,x},\\
\pi_{k,2,x}&=\lambda_{k,1,x}\lambda_{k,2,x}
-\lambda_{k,1,x}\lambda_{k,2,x}\lambda_{k,3,x},\\
\pi_{k,3,x}&=\lambda_{k,1,x}\lambda_{k,2,x}\lambda_{k,3,x}.
\end{aligned}
$$

四项相加正好为 1。原书 p.120 给出这组展开式。

**每个剂量有多少个双变量概率？** $4\times4$ 有 16 格，和为 1，所以每剂量 15 个自由双变量概率；$J=3$ 共 45 个。与之对应，模型参数 $p=J(m_E+m_T)+1=3(3+3)+1=19$。参数少于双变量概率，是因为模型用边际 + copula 的结构把 45 个概率压成了 19 个参数；这不是“19 个参数拟合 45 个独立概率”，而是“45 个概率被一个低维模型约束”。

---

### 6.4.3 Gaussian copula 与似然

有了两个边际分布，还需要一个联合分布。原书用**双变量 Gaussian copula**：

$$
C_\rho(v_1,v_2)
=\Phi_\rho\{\Phi^{-1}(v_1),\Phi^{-1}(v_2)\},\qquad 0\le v_1,v_2\le1,
$$

其中 $\Phi_\rho$ 是相关系数为 $\rho$ 的二元标准正态 CDF，$\Phi$ 是一元标准正态 CDF。对离散有序结局，一个格子的联合概率是 copula 在四个角上的差：

$$
\pi(y\mid x,\theta)
=\Pr(Y=y\mid x,\theta)
=\sum_{a=1}^{2}\sum_{b=1}^{2}(-1)^{a+b}
C_\rho(u_{1,a},u_{2,b}),
$$

其中

$$
u_{k,1}=\Pr(Y_k\le y_k\mid x,\theta_k),\qquad
u_{k,2}=\Pr(Y_k\le y_k-1\mid x,\theta_k).
$$

这是连续 copula 用在离散边际上的标准“矩形概率”公式：$u_{k,1}$ 是该格子的上端累积概率，$u_{k,2}$ 是下端之前的累积概率；四项交替相加减，得到“落在该格子”的概率。

**一个 $2\times2$ 的检验。** 若 $m_E=m_T=1$，取 $y=(1,1)$，则 $u_{E,1}=F_E(1)=1$、$u_{E,2}=F_E(0)$、$u_{T,1}=1$、$u_{T,2}=F_T(0)$。四项为 $C(1,1)-C(1,F_T(0))-C(F_E(0),1)+C(F_E(0),F_T(0))$。因为 $C(u,1)=u$、$C(1,v)=v$，这等于 $1-F_T(0)-F_E(0)+C(F_E(0),F_T(0))$，正是“两个事件都发生”的联合概率。这说明公式在二元情形退化为熟悉的 copula 矩形。

**似然。** 对 $n$ 位患者，第 $i$ 位接受的剂量 $x_{[i]}$、观察到的结局 $(y_{E,i},y_{T,i})$，似然为

$$
\mathcal L(\mathcal D_n\mid\theta)
=\prod_{i=1}^{n}\prod_{y_E=0}^{m_E}\prod_{y_T=0}^{m_T}
\{\pi(y_E,y_T\mid x_{[i]},\theta)\}^{I(Y_{E,i}=y_E,Y_{T,i}=y_T)}.
$$

这只是一个“每个患者取其所观测格子的概率”的乘积；指示函数把其余格子排除。

**模型维数。** 完整参数向量 $\theta=(\theta_E,\theta_T,\rho)$ 的维数为

$$
p=J(m_E+m_T)+1.
$$

原书列出几个组合：

| $(J,m_E,m_T)$ | $p$ | 双变量概率个数 $J(m_E m_T+m_E+m_T)$ |
|---|---:|---:|
| (3,2,2) | 13 | 24 |
| (3,3,3) | 19 | 45 |
| (4,3,2) | 21 | 44 |
| (4,3,3) | 25 | 60 |
| (5,2,2) | 21 | 40 |
| (5,3,2) | 26 | 55 |
| (5,3,3) | 31 | 75 |

DIPG 是 $(3,3,3)$，$p=19$，45 个双变量概率。

**$\rho$ 的含义。** 边际分布已经固定了每个结局的单独分布；$\rho$ 描述的是“在给定边际之后，两个结局的残余关联”。$\rho>0$ 表示高毒性格与高疗效格比独立时更容易同时出现；$\rho<0$ 相反；$\rho=0$ 退化为独立。DIPG 模拟用 $\rho^{true}=.10$，是一个弱正关联。注意：$\rho$ 不是疗效–毒性之间的因果作用，也不是“剂量效应”；它只是 copula 的关联参数。

---

### 6.4.4 单调重参数化

在原书的一般模型 (6.7) 下，$\theta_{k,y,x}$ 可以取任意实数，因此 $\bar\pi_{k,y,x}$ 不一定随剂量 $x$ 递增。对细胞毒药物和放疗，通常希望“剂量越高，各等级的累积概率越高”；为了强制这一点，原书施加约束

$$
\theta_{k,y,1}\le\theta_{k,y,2}\le\cdots\le\theta_{k,y,J}.
$$

直接在这个约束下拟合模型比较麻烦，于是重参数化为

$$
\theta_{k,y,x}
=\mu_{k,y}+\sum_{z=2}^{x}\gamma_{k,y,z},
\qquad x=2,\dots,J, \tag{6.10}
$$

其中 $\mu_{k,y}\equiv\theta_{k,y,1}$ 取实值，$\gamma_{k,y,z}\ge0$。这样：

- $x=1$：$\theta_{k,y,1}=\mu_{k,y}$；
- $x=2$：$\theta_{k,y,2}=\mu_{k,y}+\gamma_{k,y,2}$；
- $x=3$：$\theta_{k,y,3}=\mu_{k,y}+\gamma_{k,y,2}+\gamma_{k,y,3}$。

因为 $\gamma\ge0$，$\theta$ 随 $x$ 不减；再由 $g$ 单调递增，$\bar\pi$ 随 $x$ 不减。

**“borrows strength between doses”是什么意思？** 任意两个剂量都共享参数：剂量 2 与剂量 3 只差一个 $\gamma_{k,y,3}$；剂量 1 与剂量 3 差 $\gamma_{k,y,2}+\gamma_{k,y,3}$。在小样本下，这种共享让高剂量可以从低剂量的数据“借力”，而不是把每个剂量当成完全独立的 4 个概率去估。代价是模型更强地假设“剂量效应单调”，如果真实关系非单调（例如中间剂量最优），这个参数化可能不合适。DIPG 的效用确实可能出现中间剂量最优，但模型仍允许边际概率随剂量单调而效用非单调（因为效用是非线性的）；这是一个需要区分的点。

原书也讨论了一个替代模型：把 (6.7) 中的 $\lambda_{k,y,x}$ 换成无条件累积概率 $\bar\pi_{k,y,x}$，令 $g(\bar\pi_{k,y,x})=\theta'_{k,y,x}$。但这要求 $\theta'$ 随 $y$ 递增（因为 $\bar\pi$ 随 $y$ 递减，$g$ 递增），于是必须同时施加“剂量方向”和“结局等级方向”两组单调约束，模型可处理性下降。原书因此偏好条件 $\lambda$ 参数化。

---

### 6.4.5 为什么不用比例优势模型

一个自然的简化是比例优势（PO）模型：

$$
g(\bar\pi_{k,y,x})=\alpha_{k,y}+\beta_k x,
\qquad \alpha_{k,1}>\alpha_{k,2}>\alpha_{k,3}.
$$

它假设每个结局 $k$ 的所有等级共享同一个剂量效应 $\beta_k$，只允许截距随等级变化。参数少（5 剂量模拟中的 PO 版本 $p=9$），解释简单。但原书指出：**当中间剂量的效用最高时，PO 模型可能不够灵活**。

原因是：如果 $\bar\pi_{E,y,x}$ 与 $\bar\pi_{T,y,x}$ 都随 $x$ 增大，低剂量可能疗效不足、高剂量可能毒性过高，中间剂量往往效用最高。PO 模型用同一个 $\beta_k$ 描述所有等级，无法让“高剂量的毒性在严重等级上跳得特别快”与“疗效在某个等级上饱和”同时发生。更一般的形式

$$
g(\lambda_{k,y,x})=\alpha_{k,y}+\beta_{k,y}x
$$

（每个等级有自己的剂量斜率）才提供所需灵活性；这正是饱和模型 (6.7) 的思路。

原书承认 19–31 个参数对 30 例左右的试验看起来很多，但给出三点理由：

1. 双变量有序结局的信息量远大于单个二元结局；
2. 目标是最大化后验平均效用，而不是估计每个参数；
3. 只要模型可处理（先验和 MCMC 能跑），$p$ 的数值本身不是决定性的。

这是一个**作者观点**，不是数学定理。第 6.4.13 节的 Table 6.7 正是用模拟检验“少参数是否更好”；结论是“没有模型一致最优，饱和模型在最坏情形更好”。读的时候要把“作者的理由”和“模拟证据”分开。

---

### 6.4.6 安全性门控与自适应随机化

DIPG 试验没有设最低疗效要求，只用毒性规则 (6.5)：

- $y_T^*=3$（重度毒性）；
- $\pi_T^*=.10$；
- 上侧概率界值 $p_U=.80$。

因此剂量 $x$ 被认为“毒性不可接受”，若

$$
\Pr(\bar\pi_{T,3,x}\ge .10\mid\mathcal D_n)>.80.
$$

$\mathcal A_n$ 是所有不满足此条件的剂量。注意这里用的是 $\bar\pi_{T,3,x}=\Pr(Y_T\ge3)=\Pr(Y_T=3)$，因为 3 是最高等级；原书在某些地方省略了上划线，教程统一写成 $\bar\pi$。

**好结局集合。** 为了减少“剂量黏性”（stickiness），DIPG 用了 AR。AR 的概率不是直接由 $u(x,\mathcal D_n)$ 给出，而是由一组“名义上好”的结局 $G$ 给出：

$$
G=\{y:U(y)\ge\underline U\},\qquad \underline U=25.
$$

给定 $G$，剂量 $x$ 的好结局概率为 $\Pr(Y\in G\mid x,\theta)$；其后验均值为

$$
\mu_G(x,\mathcal D_n)
=\operatorname E\{\Pr(Y\in G\mid x,\theta)\mid\mathcal D_n\}.
$$

AR 把患者分配到 $x\in\mathcal A_n$ 的概率为

$$
r(x,\mathcal D_n)
=\frac{\mu_G(x,\mathcal D_n)}
{\sum_{z\in\mathcal A_n}\mu_G(z,\mathcal D_n)}. \tag{6.11}
$$

**AR 与最终选择不是一回事。** AR 用 $\Pr(Y\in G)$ 做“分配权重”，最终选择仍是用后验平均效用 $u(x,\mathcal D_n)$ 选 $x_N^{opt}$。两者可能不同：一个剂量可能有很多“好结局”但效用幅度不高，另一个剂量“好结局”少但一旦好就非常好；前者在 AR 中更受青睐，后者在最终选择中可能胜出。原书没有展开这个差异，但读 (6.11) 时要记住它是**随机化装置**，不是最终目标函数。

原书把 (6.11) 类比为“ε-递减”多臂老虎机：以 $1-\epsilon_n$ 给最优臂，以 $\epsilon_n$ 探索次优臂；也类比 ε-greedy 强化学习。这个类比的直觉是：AR 在“利用当前最好的剂量”与“继续探索其他可接受剂量”之间保留一定随机性，从而避免所有患者都被吸到一个早期看起来好的剂量上。

---

### 6.4.7 先验与伪抽样

DIPG 的先验形式为

$$
\mu_{k,y}\sim N(\tilde\mu_{k,y},\tilde\sigma_{\mu,k,y}^2),\qquad
\gamma_{k,y,x}\sim N_0(\tilde\gamma_{k,y,x},\tilde\sigma_{\gamma,k,y,x}^2),
$$

独立。这里的 $N_0$ 原书没有展开解释；从 $\gamma\ge0$ 的约束看，它应当是“在 0 处截断的正态”（否则普通正态会允许负值，破坏单调性）。教程按截断正态理解，并在第 6.7 节把这个记号列为待澄清项。

**超参数怎么来？** 用第 3 讲的伪抽样算法，基于 Table 6.3 的专家边际概率：

1. 模拟 1000 个伪样本，每个 300 人，三个剂量各 100 人；
2. 对每个伪样本，用很宽的伪先验 $\theta_{k,y,x}\sim N(0,60^2)$ 计算伪后验；
3. 取 1000 个伪后验均值的平均，作为先验均值 $\tilde\mu,\tilde\gamma$；
4. 用 beta 近似校准 $\theta$ 的标准差；令所有 $\tilde\sigma=6$，得到 ESS 0.31–0.70，均值 0.42。

**Table 6.3**（原书 p.122；本讲重画）：

| 剂量 $x$ | BED (Gy) | 毒性低 | 中 | 高 | 重 | 疗效 0 | 1 | 2 | 3 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 40.00 | 0.65 | 0.20 | 0.12 | 0.03 | 0.20 | 0.40 | 0.35 | 0.05 |
| 2 | 45.76 | 0.55 | 0.25 | 0.15 | 0.05 | 0.10 | 0.30 | 0.45 | 0.15 |
| 3 | 53.39 | 0.40 | 0.30 | 0.23 | 0.07 | 0.10 | 0.20 | 0.50 | 0.20 |

每行毒性四格和为 1，疗效四格和为 1；它们是**边际概率**，不是条件 $\lambda$。这一点在第 6.6 节复算中会验证：用这些边际 + Gaussian copula 能精确复现书中的 64.6、64.6、57.0。

ESS 0.42 很小，意味着先验相对数据很弱；它的主要作用是把先验均值锚在专家边际上，而不是强烈收缩后验。先验“偏向低剂量”主要来自 Table 6.3 的均值结构（低剂量毒性低），加上初始队列 3 人在 $x=1$、不得跳级规则，三者共同造成早期样本偏向低剂量。

---

### 6.4.8 试验实施

DIPG 的实施规则：

1. 首个队列 3 人在 $x=1$（40.00 Gy）；
2. 此后每个队列 1 人；
3. 从第 4 位患者起启用 AR；
4. 每入组一位患者，用既往数据更新后验；
5. 若 $\mathcal A_n=\varnothing$，停止，不选剂量；
6. 否则在 $\mathcal A_n$ 内按 (6.11) 随机分配，但**不得跳过未试验剂量**（中间剂量 $x=2$ 不能从 $x=1$ 直接跳到 $x=3$）；
7. 最多治疗 30 人；
8. 试验结束时若 $\mathcal A_n\ne\varnothing$，选 $x_N^{opt}=\arg\max_{x\in\mathcal A_n}u(x,\mathcal D_n)$。

注意“队列规模 1”与“AR 从第 4 人开始”意味着第 4 人之后每位患者都独立随机化；这与传统 3+3 的固定队列不同。不得跳级规则是一条**结构约束**，独立于 AR 概率；它防止在 $x=2$ 完全没有数据时直接用 $x=3$。

---

### 6.4.9 六种模拟情景与 Table 6.4

模拟用六种情景，每种由一组真实边际概率 $\{\pi_{k,y,x}^{true}\}$ 决定。真实边际不依赖拟合模型；copula 用来诱导关联，$\rho^{true}=.10$ 全程固定。真实效用 $u^{true}(x)$ 由真实边际、$\rho^{true}$ 与 Table 6.1 的效用共同决定。

- **情景 1**：基于专家先验均值；$x=1,2$ 的效用都是 64.6，$x=3$ 是 57.0。
- **情景 2**：效用陡峭递增，$x=3$ 最好。
- **情景 3**：效用陡峭递减，$x=1$ 最好。
- **情景 4**：中间剂量 $x=2$ 最好。
- **情景 5**：效用 V 形，$x=2$ 最差，$x=3$ 最好。
- **情景 6**：没有安全可接受的剂量。

**Table 6.4**（原书 p.124；5000 次模拟的平均；本讲重画为长表）：

| 情景 | 剂量 | $u^{true}(x)$ | 选中 % | 平均患者数 |
|---|---:|---:|---:|---:|
| 1 | 1 | 64.6 | 50 | 15.7 |
| 1 | 2 | 64.6 | 32 | 8.5 |
| 1 | 3 | 57.0 | 17 | 5.6 |
| 1 | 未选 | — | 1 | — |
| 2 | 1 | 51.1 | 13 | 11.3 |
| 2 | 2 | 58.6 | 22 | 8.8 |
| 2 | 3 | 63.7 | 61 | 9.5 |
| 2 | 未选 | — | 4 | — |
| 3 | 1 | 65.2 | 63 | 17.2 |
| 3 | 2 | 60.8 | 20 | 7.2 |
| 3 | 3 | 54.6 | 14 | 5.0 |
| 3 | 未选 | — | 4 | — |
| 4 | 1 | 61.7 | 31 | 13.5 |
| 4 | 2 | 66.2 | 51 | 10.4 |
| 4 | 3 | 53.1 | 15 | 5.7 |
| 4 | 未选 | — | 3 | — |
| 5 | 1 | 60.7 | 35 | 14.7 |
| 5 | 2 | 54.3 | 9 | 6.6 |
| 5 | 3 | 65.7 | 54 | 8.4 |
| 5 | 未选 | — | 3 | — |
| 6 | 1 | 37.6 | 6 | 10.3 |
| 6 | 2 | 37.6 | 2 | 2.9 |
| 6 | 3 | 33.4 | 1 | 1.4 |
| 6 | 未选 | — | 91 | — |

读表要点：

- **情景 1–5，选中比例与真实效用排序基本一致。** 情景 5 最能说明算法“不是只会爬坡”：$x=2$ 的效用最低（54.3），选中比例也最低（9%），而 $x=3$ 最高（65.7），选中 54%。
- **样本量分布偏向低剂量。** 所有情景中 $x=1$ 的平均患者数最多。原因有三：初始 3 人在 $x=1$；不得跳级；先验偏向低剂量，早期 AR 偏向低剂量。
- **情景 6，91% 停止且不选剂量，平均治疗 14.6 人。** 真实重度毒性概率为 .25/.28/.30，而安全性规则上限是 .10；设计在 91% 的模拟中正确提前停止。把真实重度毒性改为 .30/.35/.40，停止概率升到 98%，平均样本量降到 11.6 人（正文报告，未列表）。
- **个别行和不是 100。** 情景 3 的 63+20+14+4=101，情景 5 的 35+9+54+3=101；这是逐格四舍五入到整数百分比的结果，不影响定性读法。不要把它当成“漏了一格”。

---

### 交互演示：图 6.4　真实效用、选中比例与受治比例

```html
<div class="viz" data-viz id="viz-06-map">
  <div class="viz-head">
    <p class="viz-title">图 6.4（教程重画原书 Figure 6.2 的可核对部分）　真效用 → 选中比例 → 受治比例</p>
    <p class="viz-sub">横轴为 Table 6.4 的真效用 $u^{true}(x)$，纵轴为选中比例；圆点大小表示该剂量的平均受治患者百分比。切换情景 3、4、5，观察三个量的秩是否一致。原书 Figure 6.2 还画了 Tox/Eff 概率的堆叠条；这些真实边际概率未在书中列表，教程不逐格数字化，只重画表 6.4 可核对的三列。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:300px">
        <label>模拟情景</label>
        <div style="display:flex;gap:8px;margin-top:5px">
          <button class="btn primary" data-sc-06="3">情景 3</button>
          <button class="btn" data-sc-06="4">情景 4</button>
          <button class="btn" data-sc-06="5">情景 5</button>
        </div>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-06-map" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-06-map"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>剂量 1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>剂量 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>剂量 3</span>
      <span class="item">圆点大小 ∝ 平均受治 %</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-06-map");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-06-map");
    var data = {
      3: [{ u: 65.2, sel: 63, pat: 17.2 }, { u: 60.8, sel: 20, pat: 7.2 }, { u: 54.6, sel: 14, pat: 5.0 }],
      4: [{ u: 61.7, sel: 31, pat: 13.5 }, { u: 66.2, sel: 51, pat: 10.4 }, { u: 53.1, sel: 15, pat: 5.7 }],
      5: [{ u: 60.7, sel: 35, pat: 14.7 }, { u: 54.3, sel: 9,  pat: 6.6 }, { u: 65.7, sel: 54, pat: 8.4 }]
    };
    var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)"];
    var cur = 3;

    function draw() {
      var d = data[cur];
      var chart = new Chart(host, {
        height: 360,
        xDomain: [50, 70], yDomain: [0, 70],
        xTicks: 5, yTicks: 7,
        xLabel: "真效用 u_true(x)", yLabel: "选中比例 %",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      }).setScales([50, 70], [0, 70]).axes();

      d.forEach(function (p, j) {
        chart.dots([[p.u, p.sel]], { color: colors[j], r: 5 + 2.2 * p.pat / 10 });
        chart.text(chart.x(p.u) + 10, chart.y(p.sel) - 10,
                   "剂量 " + (j + 1), { size: 11, weight: 600, color: colors[j] });
        chart.text(chart.x(p.u) + 10, chart.y(p.sel) + 7,
                   "u=" + p.u.toFixed(1) + "，选中 " + p.sel + "%",
                   { size: 10, color: "var(--ink-2)" });
      });

      var byU = d.slice().sort(function (a, b) { return b.u - a.u; });
      var byS = d.slice().sort(function (a, b) { return b.sel - a.sel; });
      var sameRank = byU.every(function (p, j) { return p === byS[j]; });
      out.innerHTML =
        "<strong>情景 " + cur + "：</strong>" +
        d.map(function (p, j) {
          return "剂量 " + (j + 1) + " $u=" + p.u.toFixed(1) +
            "$、选中 " + p.sel + "%、受治 " + p.pat.toFixed(1) + "%";
        }).join("；") + "。<br>" +
        "效用排序：" + byU.map(function (p) {
          return "剂量 " + (data[cur].indexOf(p) + 1);
        }).join(" > ") + "；选中排序：" +
        byS.map(function (p) {
          return "剂量 " + (data[cur].indexOf(p) + 1);
        }).join(" > ") + "。" +
        (sameRank ? "<strong>三个情景的秩完全一致。</strong>" :
          "秩不一致，需要检查随机化或样本量。") +
        "<br><span class='muted'>数值取自 Table 6.4；受治百分比为各剂量的平均患者数（除以 30 约成百分比）。情景 5 的 V 形效用最能说明设计没有简单地“随剂量爬坡”：中间剂量效用最低，选中比例也最低。</span>";
    }
    var btns = host.parentNode.querySelectorAll("[data-sc-06]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        cur = +b.getAttribute("data-sc-06");
        Array.prototype.forEach.call(btns, function (x) { x.classList.remove("primary"); });
        b.classList.add("primary");
        draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读**：点三个情景，圆点从左到右应大致按效用增加，选中比例也随之上移；情景 5 的剂量 2 在最左边、最低处，剂量 3 在右上。注意受治比例不是严格按效用排序（情景 5 的剂量 1 受治 14.7%、剂量 3 受治 8.4%），这是因为初始队列和不得跳级规则把早期患者推向低剂量；最终选中与试验内分配是两件事。

---

### 6.4.10 AR 的“保险”作用：Table 6.5

原书还模拟了“不使用 AR”的版本，比较 $R_{select}$ 与 $R_{treat}$。情景 6 不列入，因为所有剂量都太毒，无论是否 AR 都会高概率停止。

**Table 6.5**（原书 p.126；括号内为未选剂量而停止的百分比；本讲重画）：

| 情景 | AR $R_{select}$（停止 %） | AR $R_{treat}$ | 无 AR $R_{select}$（停止 %） | 无 AR $R_{treat}$ |
|---|---:|---:|---:|---:|
| 1 | 81 (1) | 77 | 100 (2) | 100 |
| 2 | 79 (1) | 42 | 12 (5) | 10 |
| 3 | 76 (4) | 65 | 99 (5) | 99 |
| 4 | 72 (1) | 62 | 68 (2) | 67 |
| 5 | 76 (1) | 50 | 54 (3) | 53 |

读表：

- **AR 的 $R_{select}$ 在 72–81 之间**（原书正文说 72–89；Table 6.5 的最大值是 81，见第 6.7 节）。
- **无 AR 的 $R_{select}$ 从 12 到 100，波动大得多。** 情景 2 从 79 掉到 12，情景 5 从 76 掉到 54；$R_{treat}$ 也类似下降。
- **AR 像保险**：它防止设计“卡在次优剂量”上。无 AR 时，早期偶然选对剂量就可能一路到底（情景 1、3 的 100/99），早期选错就可能一路错到底（情景 2 的 12）。
- **保险有价格**：在情景 1、3，无 AR 的 $R_{select}$ 与 $R_{treat}$ 更高，因为“运气好”；AR 的持续随机化会把一些患者分到次优剂量，拉低这两个指标。
- **情景 4**：AR 72 对无 AR 68，AR 略高；这是一个 AR 既提供保险又没明显吃亏的例子。

> **一个不能从表里直接读出的量：** $R_{select}$ 是每次模拟“最终选中剂量”的真实效用平均，不是“选中比例 × 效用”的加权和。Table 6.4 给出的是选中比例，Table 6.5 给出的是 $R_{select}$；两者不能互相推导。尤其“未选剂量”的 1%–5% 如何处理，原书没有说明。复算时不要用 Table 6.4 的比例去凑 Table 6.5 的 $R_{select}$。

---

### 6.4.11 扩展到 $J=5$：Table 6.6

原书把 DIPG 设计扩展到 5 个剂量，$p=31$，最大样本量 $N=40$。新剂量的先验与模型数值这样得到：$x'=1,3,5$ 对应原剂量 $x=1,2,3$，$x'=2,4$ 用插值。**具体插值的是哪些量、在什么尺度上插值，原书没有说明**；因此 Table 6.6 不能独立复现，只能读其定性结论。

**Table 6.6**（原书 p.127；每格为“$u^{true}$ / 选中 % / 平均患者数”）：

| 情景 | 剂量 1 | 剂量 2 | 剂量 3 | 剂量 4 | 剂量 5 | 未选 % |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 64.6 / 44 / 15.4 | 64.6 / 21 / 8.8 | 64.6 / 16 / 6.7 | 60.8 / 10 / 5.1 | 57.0 / 7 / 3.9 | 1 |
| 2 | 51.1 / 10 / 12.0 | 54.9 / 10 / 7.8 | 58.6 / 15 / 7.3 | 61.2 / 24 / 6.8 | 63.7 / 39 / 5.8 | 2 |
| 3 | 65.2 / 58 / 16.9 | 63.0 / 18 / 8.5 | 60.8 / 10 / 6.1 | 57.7 / 7 / 4.5 | 54.6 / 5 / 3.4 | 3 |
| 4 | 61.7 / 27 / 13.9 | 64.0 / 22 / 8.9 | 66.2 / 30 / 7.7 | 59.8 / 15 / 5.4 | 53.1 / 6 / 3.8 | 1 |
| 5 | 60.7 / 36 / 15.3 | 57.5 / 11 / 7.8 | 54.3 / 5 / 5.7 | 60.0 / 13 / 5.8 | 65.7 / 34 / 5.2 | 1 |
| 6 | 37.6 / 4 / 10.5 | 37.7 / 1 / 3.2 | 37.6 / 1 / 1.6 | 35.5 / 0 / 0.8 | 33.4 / 0 / 0.4 | 94 |

定性结论与 $J=3$ 很相似：

- 情景 1–3 的选中比例集中在效用最高的区域；
- 情景 4 的中间剂量 3 最好，选中 30%；
- 情景 5 的 V 形仍然被识别：剂量 3 最低（54.3），选中 5%；剂量 5 最高（65.7），选中 34%；
- 情景 6 停止 94%，平均治疗约 16.5 人（5 个剂量的平均患者数之和）；
- 样本量仍偏向低剂量，$x'=1$ 在每个情景中都受治最多。

个别情景的选中百分比之和为 99 或 101，仍是逐格四舍五入的结果。Table 6.6 不是“5 个剂量一定更好”的证据；它只是说明设计在更多剂量下仍能工作。

---

### 6.4.12 $R_{select}$ 对样本量 $N$ 的敏感性

原书用 Figure 6.3 展示：如果把最大样本量从 30 提高到 60、120、240，$R_{select}$ 会显著提高。原图没有数值表，教程只能从柱高目测近似（标注为“目测近似，不是原表数值”）：

| 情景 | N=30 | N=60 | N=120 | N=240 |
|---|---:|---:|---:|---:|
| 1 | ≈83 | ≈88 | ≈92 | ≈97 |
| 2 | ≈77 | ≈85 | ≈90 | ≈93 |
| 3 | ≈77 | ≈81 | ≈87 | ≈91 |
| 4 | ≈74 | ≈79 | ≈85 | ≈91 |
| 5 | ≈74 | ≈80 | ≈83 | ≈89 |

趋势很清楚：$N$ 越大，$R_{select}$ 越高，且在 30→60 的区间提升最快，之后逐渐饱和。原书的结论是：**如果剂量优化真的重要，且可行，Ⅰ–Ⅱ 期试验应考虑数百例患者**；120–240 在罕见病中往往不现实，但 Figure 6.3 说明可靠性与样本量的关系不是线性的“多一点点”。

---

### 交互演示：图 6.5　AR 对照与 $N$ 敏感性

```html
<div class="viz" data-viz id="viz-06-rs">
  <div class="viz-head">
    <p class="viz-title">图 6.5（教程重画原书 Table 6.5 与 Figure 6.3）　AR 保险与样本量敏感性</p>
    <p class="viz-sub">模式一：五个情景下 AR 与无 AR 的 $R_{select}$ 成对柱。模式二：$R_{select}$ 随最大样本量 $N$ 的变化；柱高为从 Figure 6.3 目测的近似值（$\pm1$ 分），不是原表数值。Table 6.5 的括号内为停止且未选剂量的百分比。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:300px">
        <label>显示模式</label>
        <div style="display:flex;gap:8px;margin-top:5px">
          <button class="btn primary" data-mode-06="ar">AR 对照</button>
          <button class="btn" data-mode-06="n">N 敏感性</button>
        </div>
      </div>
      <div class="ctl" style="min-width:280px">
        <label for="n-06">最大样本量 $N$：<output id="n-06-out">30</output></label>
        <input type="range" id="n-06" min="0" max="3" step="1" value="0">
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="fig-06-rs" class="chart-scroll"></div>
    <div class="viz-readout prose" id="ro-06-rs"></div>
    <div class="viz-legend" id="leg-06-rs"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-06-rs");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-06-rs");
    var legend = document.getElementById("leg-06-rs");
    var nSlider = document.getElementById("n-06");
    var nOut = document.getElementById("n-06-out");
    var mode = "ar";
    var ar = [
      { a: 81, na: 100, stopA: 1, stopNA: 2, rtA: 77, rtNA: 100 },
      { a: 79, na: 12, stopA: 1, stopNA: 5, rtA: 42, rtNA: 10 },
      { a: 76, na: 99, stopA: 4, stopNA: 5, rtA: 65, rtNA: 99 },
      { a: 72, na: 68, stopA: 1, stopNA: 2, rtA: 62, rtNA: 67 },
      { a: 76, na: 54, stopA: 1, stopNA: 3, rtA: 50, rtNA: 53 }
    ];
    var Ns = [30, 60, 120, 240];
    var rsN = [
      [83, 88, 92, 97],
      [77, 85, 90, 93],
      [77, 81, 87, 91],
      [74, 79, 85, 91],
      [74, 80, 83, 89]
    ];

    function drawLegend(items) {
      legend.innerHTML = items.map(function (x) {
        return "<span class='item'><span class='swatch' style='background:" +
          x.c + "'></span>" + x.t + "</span>";
      }).join("");
    }

    function draw() {
      var ni = +nSlider.value;
      nSlider.disabled = (mode === "ar");
      nSlider.parentElement.style.opacity = mode === "ar" ? 0.45 : 1;
      nOut.textContent = Ns[ni];
      if (mode === "ar") {
        drawLegend([
          { c: "var(--series-1)", t: "使用 AR" },
          { c: "var(--series-3)", t: "不使用 AR" }
        ]);
        var chart = new Chart(host, {
          height: 360,
          xDomain: [0.5, 5.5], yDomain: [0, 105],
          xTickValues: [1, 2, 3, 4, 5], yTicks: 5,
          xLabel: "模拟情景", yLabel: "R_select",
          xFormat: function (v) { return "情景 " + v; },
          yFormat: function (v) { return v.toFixed(0); }
        }).setScales([1, 5], [0, 105]).axes();
        ar.forEach(function (d, j) {
          var x = j + 1;
          chart.rect(x - .34, 0, .30, d.a, { color: "var(--series-1)", opacity: .9 });
          chart.rect(x + .04, 0, .30, d.na, { color: "var(--series-3)", opacity: .55 });
          chart.text(chart.x(x - .19), chart.y(d.a) - 6, String(d.a),
                     { anchor: "middle", size: 10, weight: 600 });
          chart.text(chart.x(x + .19), chart.y(d.na) - 6, String(d.na),
                     { anchor: "middle", size: 10, weight: 600 });
        });
        var drops = ar.map(function (d, j) {
          return "情景 " + (j + 1) + "：" + d.a + " → " + d.na;
        }).join("；");
        out.innerHTML =
          "<strong>AR 对照：</strong>AR 的 $R_{select}$ 为 72–81，无 AR 为 12–100。" +
          "逐情景：" + drops + "。<br>" +
          "情景 2 的 79→12 与情景 5 的 76→54 是 AR 保险的典型例子；代价在情景 1、3：无 AR 分别拿到 100、99，AR 只有 81、76。" +
          "<br><span class='muted'>原书正文说 AR 的 $R_{select}$ 在 72–89；但 Table 6.5 的最大值是 81。教程按表值画图，并在第 6.7 节记录这个不一致。$R_{treat}$ 与停止百分比见读数下方的表。</span>";
        out.innerHTML += "<div class='table-wrap' style='margin-top:.6em'><table><thead><tr><th>情景</th><th>AR R<sub>select</sub>（停止%）</th><th>AR R<sub>treat</sub></th><th>无 AR R<sub>select</sub>（停止%）</th><th>无 AR R<sub>treat</sub></th></tr></thead><tbody>" +
          ar.map(function (d, j) {
            return "<tr><td>" + (j + 1) + "</td><td>" + d.a + " (" + d.stopA + ")</td><td>" +
              d.rtA + "</td><td>" + d.na + " (" + d.stopNA + ")</td><td>" + d.rtNA + "</td></tr>";
          }).join("") + "</tbody></table></div>";
      } else {
        drawLegend(Ns.map(function (n, j) {
          return { c: ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"][j],
                   t: "N=" + n };
        }));
        var chart2 = new Chart(host, {
          height: 360,
          xDomain: [0.5, 5.5], yDomain: [0, 105],
          xTickValues: [1, 2, 3, 4, 5], yTicks: 5,
          xLabel: "模拟情景", yLabel: "R_select",
          xFormat: function (v) { return "情景 " + v; },
          yFormat: function (v) { return v.toFixed(0); }
        }).setScales([1, 5], [0, 105]).axes();
        var cols = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];
        rsN.forEach(function (row, j) {
          var x = j + 1;
          row.forEach(function (v, k) {
            chart2.rect(x - .36 + k * .18, 0, .15, v, {
              color: cols[k],
              opacity: k === ni ? 1 : .35
            });
            if (k === ni) {
              chart2.text(chart2.x(x - .285 + k * .18), chart2.y(v) - 7, String(v),
                          { anchor: "middle", size: 11, weight: 700 });
            }
          });
        });
        var vals = rsN.map(function (row) { return row[ni]; });
        var avg = vals.reduce(function (a, b) { return a + b; }, 0) / 5;
        out.innerHTML =
          "<strong>N=" + Ns[ni] + "：</strong>五个情景的 $R_{select}$ 为 " +
          vals.join("、") + "，平均 " + avg.toFixed(1) + "。<br>" +
          (ni === 0 ? "N=30 时情景 1 最高（约 83），情景 4、5 最低（约 74）。" :
           ni === 3 ? "N=240 时所有情景都在约 89–97，最低值比 N=30 的最低值高约 15 分。" :
           "从 N=30 到 N=" + Ns[ni] + "，每个情景都在上升；提升幅度在低 N 段更大。") +
          "<br><span class='muted'>柱高为 Figure 6.3 的目测近似（±1 分），不是原书数值表；原图没有标注具体数值。趋势（随 N 单调上升、逐渐饱和）是原书明确报告的。</span>";
      }
    }
    nSlider.addEventListener("input", draw);
    var btns = host.parentNode.querySelectorAll("[data-mode-06]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        mode = b.getAttribute("data-mode-06");
        Array.prototype.forEach.call(btns, function (x) { x.classList.remove("primary"); });
        b.classList.add("primary");
        draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**怎么读**：先看“AR 对照”。情景 1、3 的无 AR 柱很高（100、99），这是“运气好”；情景 2、5 的无 AR 柱骤降（12、54），这是“卡在次优剂量”。AR 把这四个数拉回到 72–81 的窄带里。再切到“N 敏感性”，拖动 $N$ 从 30 到 240：所有情景的 $R_{select}$ 都上升，低 N 段上升最快。注意两张图的纵轴都是 $R_{select}$，但一张是 AR 对照，一张是样本量；不要混读。

---

### 6.4.13 模型复杂度：$p=9$ 对 $p=31$

最后一个问题是“奥卡姆剃刀”：如果更简单的模型也能让设计表现一样好，为什么要用 31 个参数？原书用 5 剂量试验比较：

- **饱和边际模型**：$p=31$，Table 6.6；
- **比例优势边际模型**：$\operatorname{logit}(\bar\pi_{k,y,x})=\alpha_{k,y}+\beta_k x$，$\alpha_{k,1}>\alpha_{k,2}>\alpha_{k,3}$，参数 $\theta=(\alpha_{1,1},\alpha_{1,2},\alpha_{1,3},\alpha_{2,1},\alpha_{2,2},\alpha_{2,3},\beta_1,\beta_2,\rho)$，$p=9$。

**Table 6.7**（原书 p.127；括号内为停止且未选剂量的百分比；本讲重画）：

| 情景 | PO $R_{select}$（停止 %） | PO $R_{treat}$ | 饱和 $R_{select}$（停止 %） | 饱和 $R_{treat}$ |
|---|---:|---:|---:|---:|
| 1 | 55 (3) | 79 | 87 (1) | 84 |
| 2 | 92 (8) | 55 | 71 (2) | 45 |
| 3 | 67 (8) | 82 | 82 (3) | 72 |
| 4 | 32 (9) | 47 | 74 (1) | 68 |
| 5 | 84 (4) | 66 | 64 (1) | 47 |

读表要非常小心，因为两个指标给出不同的故事：

- **$R_{select}$**：PO 在情景 2、5 更好（92、84 对 71、64），饱和在情景 1、4 更好（87、74 对 55、32），情景 3 饱和更好（82 对 67）。PO 的范围是 [32,92]，饱和是 [64,87]。
- **$R_{treat}$**：PO 在情景 2、3、5 更好（55、82、66 对 45、72、47），饱和在情景 1、4 更好（84、68 对 79、47）。这与 $R_{select}$ 的排序不完全一致。
- **没有模型一致最优。** PO 在“真实关系接近比例优势”的情景中更高效；饱和在“关系复杂、中间剂量最优”的情景中更稳健。原书的结论是：饱和模型在多样化情景中**更一致**，最坏情形（32）远好于 PO 的最坏情形（32？这里 PO 最差 32，饱和最差 64）。注意原书正文说饱和 $R_{select}$ 范围 [64,87]，PO [32,92]，与表一致。
- **停止百分比**：PO 在情景 1、4 的停止比例更高（3%、9%），这可能解释其 $R_{select}$ 更低——它更容易在不确定时停止，而不是选一个次优剂量。$R_{select}$ 的分母/“未选”处理没有说明，所以不能把差异全归因于模型灵活性。

> **教学补充：奥卡姆剃刀不是“参数越少越好”。**
> 在决策问题里，模型的优劣要用**运行特性**衡量，而不是用参数个数或拟合优度。一个 9 参数模型可能在某个真实情景下更高效，但在另一个情景下崩到 32 分；一个 31 参数模型可能在简单情景中略逊，但最坏情形好得多。原书的模拟支持的结论是“饱和模型更稳健”，不是“饱和模型永远更好”。这也回应了 6.4.5 的“$p$ 无关紧要”：$p$ 不是无关，而是**要通过模拟检验**。

---

### 6.4.14 UAROET

原书最后指出：实现这套双变量有序 $(Y_E,Y_T)$ 的基于效用的剂量探索方法的程序叫 **UAROET**，可在 MD Anderson 生物统计软件下载页获取。教程没有安装或调用 UAROET；本讲的所有模拟表数值都是**原书报告值**，不是本教程跑出来的。第 6.6 节只复算了可独立核对的算术与情形 1 的效用/AR 概率。

---

## 6.5 案例：复算情形 1 的效用与 AR 概率

这个案例的目标不是模拟 5000 次试验，而是验证一个**可以独立复算**的中间量：用 Table 6.3 的边际概率与 Gaussian copula，能否得到书中情景 1 的三个真实效用 64.6、64.6、57.0。

### 输入

Table 6.3 给出三个剂量的边际分布：

- 剂量 1（40.00 Gy）：毒性 $(.65,.20,.12,.03)$，疗效 $(.20,.40,.35,.05)$；
- 剂量 2（45.76 Gy）：毒性 $(.55,.25,.15,.05)$，疗效 $(.10,.30,.45,.15)$；
- 剂量 3（53.39 Gy）：毒性 $(.40,.30,.23,.07)$，疗效 $(.10,.20,.50,.20)$。

效用取 Table 6.1。copula 相关参数 $\rho=.10$（与书中模拟的 $\rho^{true}$ 一致）。

### 算法

对每个剂量 $x$：

1. 算累积分布 $F_E(y)=\sum_{r=0}^{y}\pi_E(r)$，$F_T(t)=\sum_{r=0}^{t}\pi_T(r)$；并令 $F_E(-1)=F_T(-1)=0$。
2. 对每个格子 $(y_E,y_T)$，用 Gaussian copula 的矩形概率：
$$
\pi(y_E,y_T)
=C_\rho(F_E(y_E),F_T(y_T))
-C_\rho(F_E(y_E),F_T(y_T-1))
-C_\rho(F_E(y_E-1),F_T(y_T))
+C_\rho(F_E(y_E-1),F_T(y_T-1)).
$$
3. 算 $\sum \pi(y_E,y_T)U(y_E,y_T)$。

### 结果

R 输出（下一节原样粘贴）给出：

| 剂量 | copula 效用 | 独立近似效用 | 好结局概率 $\Pr(Y\in G)$ |
|---:|---:|---:|---:|
| 1 | 64.5909 | 64.8285 | 0.8578 |
| 2 | 64.5881 | 64.7775 | 0.8267 |
| 3 | 57.0233 | 57.2750 | 0.7520 |

- copula 效用与书中 64.6、64.6、57.0 在一位小数上完全一致；这验证了我们对 Table 6.3 口径（边际，不是条件 $\lambda$）的理解。
- 独立近似给出 64.83、64.78、57.28，与 copula 结果差约 0.2–0.25。$\rho=.10$ 很弱，所以关联对均值影响小；但联合概率的尾部（如 $(3,\text{低})$ 与 $(0,\text{重})$）会影响 G 概率与 AR 权重。
- $G=\{U\ge25\}$ 的好结局概率为 .8578、.8267、.7520；归一化后 AR 权重为 .3521、.3393、.3086。剂量 1 的 AR 权重最高，剂量 3 最低。

### 为什么剂量 1 与剂量 2 效用几乎相等，选中比例却是 50% 对 32%？

这是本案例最值得注意的地方：

- 两个剂量的期望效用几乎相同（64.5909 对 64.5881，差 0.003）；
- 但剂量 1 的毒性更低、疗效也更低；$G$ 的定义（$U\ge25$）把“低毒性、低疗效”的格子也算作好结局，因此剂量 1 的 $\Pr(Y\in G)$ 更高（.8578 对 .8267）；
- AR 权重因此偏向剂量 1（.3521 对 .3393）；
- 再加上初始 3 人在剂量 1、不得跳级规则，早期样本进一步偏向剂量 1。

所以 Table 6.4 的 50% 对 32% 不是“效用差 0.003 被放大成 18 个百分点”，而是**效用平局 + AR 好结局权重 + 初始队列/不得跳级**三者共同作用的结果。最终选择 $x_N^{opt}$ 仍按后验平均效用，两个剂量在情景 1 下本来就难分伯仲；选中比例差异主要反映试验过程中的分配机制，不是最终效用的巨大差异。

> **边界声明**：本案例只复算边际→联合→效用→G→AR 权重这条链，不模拟 5000 次试验，不实现后验更新、MCMC、AR 的逐患者分配，也不调用 UAROET。表中 50%/32%/17% 是原书模拟结果，不是本案例输出。

---

## 6.6 R 复算

脚本：`code/chapter-06.R`。运行环境：R 4.6.0（2026-04-24），`mvtnorm` 1.4.1。运行命令：

```bash
Rscript code/chapter-06.R
```

以下是本次运行的原样输出（未删改、未补写）：

```text
R version: R version 4.6.0 (2026-04-24) 
mvtnorm version: 1.4.1 

== 1. Example 1: three-level outcome ==
utility A (0,60,100): rho1 = 62  rho2 = 70 
utility B (0,20,100): rho1 = 54  rho2 = 50 
flip point U(1) = 33.33333 

== 2. Example 2: 2x2 mean utility ==
mean utility = 60 
U(1,0)/U(1,1) = 1.428571  U(1,0)/U(0,0) = 2.5 
differences: U(1,0)-U(1,1) = 30  U(1,0)-U(0,0) = 60 

== 3. Contour algebra: U(0,0)=30, U(0,1)=0, U(1,0)=100 ==
U11=10  t(.4)= 0.1481 t(.5)= 0.2500 t(.6)= 0.3333  2nd diff=-0.01852  bc-ad=3300.0  U10-U11= 90  U00-U01= 30
U11=50  t(.4)= 0.2105 t(.5)= 0.3750 t(.6)= 0.5238  2nd diff=-0.01566  bc-ad=2500.0  U10-U11= 50  U00-U01= 30
U11=70  t(.4)= 0.2667 t(.5)= 0.5000 t(.6)= 0.7333  2nd diff=-0.00000  bc-ad=2100.0  U10-U11= 30  U00-U01= 30
U11=90  t(.4)= 0.3636 t(.5)= 0.7500 t(.6)= 1.2222  2nd diff= 0.08586  bc-ad=1700.0  U10-U11= 10  U00-U01= 30
Straight line when U00+U11 = 100 (here U11 = 70); 2nd diff should be ~0.

== 4. Table 6.1 utilities and Table 6.2 collapse ==
        Toxicity
Efficacy Low Moderate High Severe
       0  50       25   10      0
       1  85       50   15      5
       2  92       60   20      7
       3 100       75   25     10
cells with U >= 25:
  Efficacy Toxicity
0        1        1
1        2        1
2        3        1
3        4        1
0        1        2
1        2        2
2        3        2
3        4        2
3        4        3
Table 6.2, unweighted column-pair averages:
  No Toxicity (Low+Moderate) Toxicity (High+Severe)
0                       37.5                    5.0
1                       67.5                   10.0
2                       76.0                   13.5
3                       87.5                   17.5
U(0,Moderate) = 25  U(3,High) = 25 
dichotomized: (0,Moderate) -> 37.5  (3,High) -> 17.5  ratio = 2.142857 
text p.111 says (3,High) -> 13.5; Table 6.2 row 3 gives 17.5 ; 13.5 is the row-2 average: 13.5 
so the text's 'roughly three times' is actually 37.5/17.5 = 2.14 

== 5. Model dimensions p = J(mE+mT)+1 ==
 J mE mT  p bivariate
 3  2  2 13        24
 3  3  3 19        45
 4  3  2 21        44
 4  3  3 25        60
 5  2  2 21        40
 5  3  2 26        55
 5  3  3 31        75

== 6. DIPG scenario 1: utilities and AR probabilities ==
dose 1: sum= 1.000000000000  copula utility=64.5909  independence=64.8285  good(G)= 0.8578
dose 2: sum= 1.000000000000  copula utility=64.5881  independence=64.7775  good(G)= 0.8267
dose 3: sum= 1.000000000000  copula utility=57.0233  independence=57.2750  good(G)= 0.7520
AR probabilities (G = {U >= 25}): 0.3521 0.3393 0.3086 
raw good-outcome probabilities: 0.8578 0.8267 0.7520 

== 7. Arithmetic checks on simulation tables ==
Table 6.4 selection % row sums:
 S1  S2  S3  S4  S5  S6 
100 100 101 100 101 100 
Table 6.4 mean #patients per scenario (dose sums):
  S1   S2   S3   S4   S5   S6 
29.8 29.6 29.4 29.6 29.7 14.6 
Table 6.5 R_select ranges:
  AR range: 72 81  No-AR range: 12 100 
  text says AR range 72-89; table max = 81 
Table 6.7 R_select ranges:
  PO range: 32 92  saturated range: 64 87 

Done. No simulation of the adaptive trial was performed.
```

### 输出说明了什么

1. **Example 1**：$U=(0,60,100)$ 得 62 对 70，$U=(0,20,100)$ 得 54 对 50；排序反转点 $U(1)=33.33$。与 p.106 一致。
2. **Example 2**：$U(0,0)=40,U(1,1)=70$ 下平均效用 60；比值 1.4286 与 2.5，差值 30 与 60。与 p.107 一致。
3. **等值线代数**：$U(1,1)=70$ 时二阶差分为 0，验证“$U(0,0)+U(1,1)=100$ 时等值线为直线”；四个 $bc-ad$ 都为正，说明 $\partial\pi_E/\partial\pi_T>0$。
4. **Table 6.1/6.2**：Table 6.2 的第 3 行是 17.5，不是正文说的 13.5；37.5/17.5=2.14，不是“大约三倍”。这是本章最明确的一处正文/表格不一致。
5. **模型维数**：$(3,3,3)$ 给 $p=19$、45 个双变量概率；$(5,3,3)$ 给 $p=31$、75 个。与 p.120 一致。
6. **DIPG 情景 1**：copula 效用 64.5909、64.5881、57.0233，与书中 64.6、64.6、57.0 一致；独立近似 64.8285、64.7775、57.2750，差异小。G 概率与 AR 权重可复算。
7. **表格算术**：Table 6.4 的 S3、S5 选中百分比之和为 101（四舍五入）；Table 6.5 的 AR 最大值是 81，不是正文说的 89；Table 6.7 的范围 [32,92] 与 [64,87] 与正文一致。

**没有做的事**：没有模拟 5000 次试验，没有实现 UAROET，没有复算 Table 6.4 的选中比例/样本量、Table 6.5 的 $R_{select}/R_{treat}$、Table 6.6 的 5 剂量结果、Table 6.7 的模型比较。这些数值是原书报告值，教程只做了表内算术核对与情景 1 的中间量复算。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 6.1　三水平结局的排序反转</div>
<p>设 $Y=0,1,2$，两个方案的概率为 $\pi(\rho_1)=(.20,.30,.50)$、$\pi(\rho_2)=(.10,.60,.30)$，效用 $U(0)=0,U(2)=100$，$U(1)=u$。① 写出两个平均效用关于 $u$ 的表达式；② 求排序反转的临界 $u$；③ 在 $u=20$ 与 $u=80$ 时分别判断哪个方案更好。</p>
<details><summary>展开答案</summary>
<div><p>① $\overline U(\rho_1)=.30u+50$，$\overline U(\rho_2)=.60u+30$。② 相等时 $.30u+50=.60u+30$，得 $u=66.67$。③ $u=20$：$\rho_1=56$，$\rho_2=42$，ρ1 更好；$u=80$：$\rho_1=74$，$\rho_2=78$，ρ2 更好。关键点：概率没变，只是中间结局的价值从 20 调到 80，排序就反转。若 $u$ 只在 $[0,100]$ 内取值，临界点必须在区间内才有反转；若临界点落在区间外，则一个方案始终占优（本例不是）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.2　$2\times2$ 平均效用与比值解释</div>
<p>设四种基本结局的概率为 $\pi(0,0)=.35,\pi(0,1)=.15,\pi(1,0)=.25,\pi(1,1)=.25$，效用 $U(0,0)=45,U(0,1)=0,U(1,0)=100,U(1,1)=65$。① 求平均效用；② 求 $U(1,0)/U(1,1)$ 与 $U(1,0)/U(0,0)$，并用一句话解释每个比值；③ 若 $U(1,1)$ 改为 80，平均效用变为多少？</p>
<details><summary>展开答案</summary>
<div><p>① $\overline U=45\times.35+0\times.15+100\times.25+65\times.25=15.75+0+25+16.25=57.0$。② $100/65=1.538$：对已经有效的患者，避免毒性使效用提高约 54%；$100/45=2.222$：对没有毒性的患者，取得疗效使效用提高约 122%。③ 改为 80：$15.75+25+20=60.75$。注意 $U(0,0)$ 与 $U(1,1)$ 没有大小顺序约束；这里 $U(1,1)>U(0,0)$，表示“有效但有毒”优于“无效但无毒”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.3　等值线的直线条件</div>
<p>取 $U(0,0)=30,U(0,1)=0,U(1,0)=100$，用 (6.0) 计算 $U(1,1)=10,50,70,90$ 时 $\delta=50$ 等值线在 $\pi_E=.5$ 处的 $\pi_T$。哪个情形的等值线是直线？为什么？$U(1,1)=10$ 为什么被称为病态？</p>
<details><summary>展开答案</summary>
<div><p>代入 (6.0)：$U(1,1)=10$ 得 $\pi_T=.25$；50 得 .375；70 得 .5；90 得 .75。$U(1,1)=70$ 时 $U(0,0)+U(1,1)=100$，等值线为直线；R 输出的二阶差分为 0。$U(1,1)=10$ 时，$U(1,0)-U(1,1)=90$：有疗效者再遇毒性，效用掉 90 分；而 $U(1,1)-U(0,1)=10$：有毒性时，取得疗效只加 10 分。这意味着疗效几乎无法补偿毒性，原书称之为病态权衡。等值线仍然是正斜率，所以“病态”不是“数学上无定义”，而是“临床价值判断不合理”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.4　Table 6.1 的等价关系</div>
<p>用 Table 6.1 回答：① $U(1,\text{中})=U(0,\text{低})=50$ 在临床上意味着什么？② $U(2,\text{中})=60$ 与 $U(2,\text{高})=20$ 的比值说明什么？③ $U(0,\text{中})=U(3,\text{高})=25$ 说明什么？④ 计算 $U(3,\text{低})-U(0,\text{低})$ 与 $U(2,\text{低})-U(2,\text{重})$。</p>
<details><summary>展开答案</summary>
<div><p>① 一项疗效改善（从 0 到 1）正好抵消中等毒性（从低到中）。② $60/20=3$：对已经有两项疗效改善的患者，高毒性把效用压到中等毒性时的三分之一。③ 从“无疗效”到“三项疗效全部改善”，正好抵消毒性从中等到高；这两个结局同等可取。④ $U(3,\text{低})-U(0,\text{低})=100-50=50$；$U(2,\text{低})-U(2,\text{重})=92-7=85$。后一个数说明：在疗效 2 时，毒性从低到重会掉 85 分，远大于疗效从 0 到 3 在低毒性下的 50 分收益——这正是“高毒性很坏”的量化。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.5　Table 6.2 的信息坍缩与一处不一致</div>
<p>① 用 Table 6.1 计算 $(0,\text{中})$ 与 $(3,\text{高})$ 在二分类后的“未加权均值”。② 原书正文说 $(3,\text{高})$ 的效用是 13.5，这与 Table 6.2 的哪一行混淆了？③ 按 Table 6.2，$37.5/17.5$ 等于多少？正文的“大约三倍”是否准确？④ 为什么未加权平均不是二分类设计的真实期望效用？</p>
<details><summary>展开答案</summary>
<div><p>① $(0,\text{中})$ 落在“无毒性”列：$(50+25)/2=37.5$；$(3,\text{高})$ 落在“有毒性”列：$(25+10)/2=17.5$。② 13.5 是第 2 行的“有毒性”列：$(20+7)/2=13.5$，不是第 3 行。③ $37.5/17.5=2.14$，不是“大约三倍”。④ 未加权平均假设低/中（或高/重）在合并列内等权；真实期望效用应按条件分布 $\pi(y_T\mid y_E,Y_T\in\text{合并组})$ 加权，而原书没有给这个分布。因此 Table 6.2 只能作为“信息损失”的示意，不是二分类设计的实际期望效用。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.6　(6.3) 与 (6.4) 的等价性</div>
<p>设三水平结局，两个参数值 $\theta_a,\theta_b$ 的后验各 0.5。$\theta_a$ 下概率 $(.20,.30,.50)$，$\theta_b$ 下 $(.40,.40,.20)$；效用 $U=(0,50,100)$。分别用 (6.3)（先算每个 $\theta$ 的平均效用再平均）与 (6.4)（先算后验预测概率再算效用）求 $u(\rho,\mathcal D_n)$，并验证相等。</p>
<details><summary>展开答案</summary>
<div><p>(6.3)：$\overline U_a=0\times.2+50\times.3+100\times.5=65$；$\overline U_b=0\times.4+50\times.4+100\times.2=40$；$u=.5\times65+.5\times40=52.5$。(6.4)：后验预测概率 $=.5(.2,.3,.5)+.5(.4,.4,.2)=(.3,.35,.35)$；$u=0\times.3+50\times.35+100\times.35=17.5+35=52.5$。两者相等，因为求和与积分可交换（Fubini）。若 $U$ 依赖 $\theta$，这个等价不自动成立。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.7　可接受性门控</div>
<p>设 $y_T^*=3,\pi_T^*=.10,p_T=.80$；$y_E^*=2,\pi_E^*=.30,p_E=.80$。三个剂量的后验概率为：A：$\Pr(\bar\pi_T(3)>.10\mid\mathcal D)=.85$，$\Pr(\bar\pi_E(2)<.30\mid\mathcal D)=.88$；B：.60 与 .15；C：.90 与 .95。求 $\mathcal A_n$。若 $\mathcal A_n=\varnothing$，试验应怎样？</p>
<details><summary>展开答案</summary>
<div><p>A 同时触发毒性规则（.85>.80）与无效性规则（.88>.80），不可接受；B 两个概率都低于 .80，可接受；C 同时触发两条规则，不可接受。所以 $\mathcal A_n=\{B\}$。若 $\mathcal A_n=\varnothing$，停止试验，不选任何剂量；不能因为“总有一个相对最好的剂量”就继续给患者用药。注意 $p_T,p_E$ 是上侧概率界值，不是毒性/疗效概率本身；.85 是“后验认为毒性超限的概率”，不是“毒性概率”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.8　$R_{select}$ 与 $R_{treat}$</div>
<p>三个剂量的真实效用为 45、60、75。某次模拟最终选中剂量 2；试验中 5 位患者接受的剂量依次为 1、1、2、3、3。① 求 $R_{select}$；② 求 $R_{treat}$；③ 若最终选中剂量 1，$R_{select}$ 与 $R_{treat}$ 分别是多少？这说明了什么？</p>
<details><summary>展开答案</summary>
<div><p>① $R_{select}=100\times(60-45)/(75-45)=50$。② 真实效用序列为 45、45、60、75、75，平均 60；$R_{treat}=100\times(60-45)/30=50$。③ 选中剂量 1：$R_{select}=0$；$R_{treat}$ 仍由实际给药序列决定，仍是 50。说明两个指标衡量不同对象：$R_{select}$ 衡量“最终推荐给未来患者的方案”，$R_{treat}$ 衡量“试验内患者实际接受的治疗”。一个设计可能最终选错，但试验内分配不算太差；也可能相反。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.9　DIPG 的点概率与模型维数</div>
<p>设某剂量某结局的继续概率 $\lambda_1=.8,\lambda_2=.5,\lambda_3=.2$。① 用 (6.9) 求 $\pi_0,\pi_1,\pi_2,\pi_3$，验证和为 1。② DIPG 的 $p=J(m_E+m_T)+1$ 是多少？③ 为什么每剂量有 15 个自由双变量概率，而模型只有 19 个参数？</p>
<details><summary>展开答案</summary>
<div><p>① $\pi_0=1-\lambda_1=.2$；$\pi_1=\lambda_1(1-\lambda_2)=.8\times.5=.4$；$\pi_2=\lambda_1\lambda_2(1-\lambda_3)=.8\times.5\times.8=.32$；$\pi_3=\lambda_1\lambda_2\lambda_3=.8\times.5\times.2=.08$。和为 $1.00$。② $J=3,m_E=m_T=3$：$p=3(3+3)+1=19$。③ 每个剂量 $4\times4$ 有 16 格，和为 1，所以 15 个自由双变量概率；$J=3$ 共 45 个。19 个参数通过“边际模型 + Gaussian copula”约束了这 45 个概率，不是 19 个参数分别拟合 45 个独立概率。参数少于概率数，正是模型的结构假设所在。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.10　AR 权重与模型复杂度</div>
<p>① 三个剂量的好结局概率为 .86、.83、.75，求 AR 权重 $r(x)$。② Table 6.7 中，PO 模型在情景 2、5 的 $R_{select}$ 更高，饱和模型在情景 1、4 更高；这是否说明“参数越少越好”？③ 为什么饱和模型的 $R_{select}$ 范围 [64,87] 比 PO 的 [32,92] 更窄，却不代表它在每个情景都更好？</p>
<details><summary>展开答案</summary>
<div><p>① 和 $=.86+.83+.75=2.44$；权重为 .86/2.44=.3525、.83/2.44=.3402、.75/2.44=.3074。② 不能。PO 在部分情景更高效，但在情景 1、4 明显更差（55、32），最坏情形远低于饱和模型（87、74）。奥卡姆剃刀在决策设计中要用运行特性检验，不是“参数少就一定好”。③ 范围窄说明**跨情景更稳定**，不是“每个情景都最优”。PO 的 92 高于饱和的 87（情景 2），说明简单模型在“真实关系接近比例优势”时可以更高效；但它的 32 也远低于饱和的 64，说明在复杂情景下可能崩。设计选择要在“平均表现”与“最坏情形”之间做权衡，并看 $R_{treat}$ 与停止概率，而不只看 $R_{select}$。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 效用 | utility | 给基本临床结局赋的数值可取度；本章锚定最好=100、最坏=0 |
| 基本结局 | elementary outcome | 不能再分解的单个临床结局，如 $(Y_E,Y_T)=(1,0)$ |
| 有序结局 | ordinal outcome | 取值有顺序但间距不一定相等，如毒性低/中/高/重 |
| 平均效用 | mean utility | 对结局分布取平均，记 $\overline U$ |
| 参数平均效用 | parameter mean utility | 给定 $\theta$ 的平均效用 $\overline U(\rho,\theta)$ |
| 后验平均效用 | posterior mean utility | 对 $\theta$ 后验取平均，$u(\rho,\mathcal D_n)$ |
| 后验预测概率 | posterior predictive probability | $\pi(y\mid\rho,\mathcal D_n)$，未来患者结局的预测概率 |
| 后验预测平均效用 | posterior predictive mean utility | (6.4)，用后验预测概率算出的平均效用 |
| 最优方案 | optimal regime | $\arg\max_\rho u(\rho,\mathcal D_n)$；仍须通过可接受性门控 |
| 可接受方案集 | acceptable regime set | $\mathcal A_n$，不触发毒性/无效性规则的方案集合 |
| 毒性规则 | toxicity rule | (6.5)，后验认为高等级毒性概率超限的概率过大 |
| 无效性规则 | futility rule | (6.6)，后验认为高等级疗效概率过低的概率过大 |
| 上侧概率界值 | upper probability cutoff | $p_T,p_E,p_U$，判定“不可接受”的后验概率阈值 |
| 效用提炼 | utility elicitation | 向医生/患者获取 $U(y)$ 的结构化过程 |
| 共识效用 | consensus utility | 多位医生达成一致的效用，常取组均值 |
| 德尔菲法 | Delphi method | 多轮匿名问卷、反馈前轮均值、逐步收敛的共识方法 |
| 基数效用 | cardinal utility | 差值有意义的效用尺度；平均效用需要它 |
| 风险–获益权衡 | risk–benefit tradeoff | 用毒性增加换取疗效提升的价值判断 |
| 权衡等值线 | trade-off contour | $(\pi_E,\pi_T)$ 平面上效用相等的曲线 |
| 独立近似 | independence approximation | 假设 $Y_E\perp Y_T$ 构造近似等值线 |
| 病态效用 | pathological utility | 使疗效几乎无法补偿毒性的极端效用赋值 |
| 饱和边际模型 | saturated marginal model | 每个剂量每个等级都有自由参数的边际模型 |
| 条件继续概率 | conditional continuation probability | $\lambda_{k,y,x}=\Pr(Y_k\ge y\mid Y_k\ge y-1)$ |
| 累积概率 | cumulative probability | $\bar\pi_{k,y,x}=\Pr(Y_k\ge y)$ |
| 边际概率 | marginal probability | 单个结局的点概率 $\pi_{k,y,x}$ |
| Gaussian copula | Gaussian copula | 用二元正态 CDF 构造的联合分布 |
| logit 链接 | logit link | $g(p)=\log\{p/(1-p)\}$ |
| 单调重参数化 | monotone reparameterization | (6.10)，用非负增量保证 $\theta$ 随剂量不减 |
| 借力 | borrowing strength | 相邻剂量共享参数，用低剂量数据帮助高剂量估计 |
| 比例优势模型 | proportional odds model | 所有等级共享一个剂量斜率的简化有序模型 |
| 伪抽样先验 | pseudo-sampling prior | 从专家边际模拟伪数据、拟合伪后验、平均得到先验 |
| 有效样本量 | effective sample size (ESS) | 先验相当于多少位患者的 information；本章 .31–.70 |
| 自适应随机化 | adaptive randomization (AR) | 按后验“好结局”概率分配患者 |
| 剂量黏性 | stickiness | 设计长期停留在某个剂量、不再探索其他剂量的倾向 |
| 好结局集合 | good outcome set | $G=\{y:U(y)\ge\underline U\}$ |
| 不得跳级规则 | do-not-skip rule | 递增时不能跳过未试验剂量 |
| 运行特性 | operating characteristics (OCs) | 选中比例、$R_{select}$、$R_{treat}$、样本量、停止率等 |
| 选中可靠性 | selection reliability | $R_{select}$，最终选中方案相对最好/最差的百分位 |
| 试验内治疗质量 | treatment quality | $R_{treat}$，试验中实际给药方案的平均真实效用 |
| 效用敏感性分析 | utility sensitivity analysis | 试验前模拟/试验后重分析不同效用 |
| UAROET | UAROET | 实现双变量有序效用剂量探索的外部程序 |

---

## 易错点

1. **把 100/0 当成概率。** $U(3,\text{低})=100$ 是效用锚点，不是“100% 有效”。效用与概率是两套数；平均效用是 $\sum U\pi$，不是“效用乘以概率再加 100”。
2. **以为 $U(1,1)$ 必须大于 $U(0,0)$。** 两者都在 $[0,100]$，方向由医生的风险–获益判断决定；没有强制顺序。
3. **把 (6.2)、(6.3)、(6.4) 混为一谈。** (6.2) 是给定 $\theta$ 的参数平均；(6.3) 是对后验取平均；(6.4) 是用后验预测概率重写 (6.3)。三者数值在 $U$ 不依赖 $\theta$ 时相等，但解释不同。
4. **只最大化后验平均效用。** 纯 argmax 可能选出“所有方案都太毒”的解；必须先过 (6.5)/(6.6) 的门控，在 $\mathcal A_n$ 内选。
5. **把 Table 6.2 的“均值”当成真实二分类期望效用。** 它是未加权列平均；真实值需按条件分布加权。正文还把 $(3,\text{高})$ 误写成 13.5（Table 6.2 是 17.5）。
6. **把选中比例当成 $R_{select}$。** 选中比例是“选中该剂量的试验比例”；$R_{select}$ 是“最终选中剂量的真实效用百分位”。两者不能互相换算。
7. **把 AR 权重当成最终选择规则。** (6.11) 是分配患者的概率；最终 $x_N^{opt}$ 仍按后验平均效用选。一个剂量可以 AR 权重高但最终效用低。
8. **以为效用相等就选中比例相等。** 情景 1 的剂量 1、2 效用几乎相同，但初始队列、不得跳级、G 概率都偏向剂量 1；选中比例 50% 对 32%。
9. **把 $\lambda$ 当成边际概率。** $\lambda_{k,y,x}$ 是条件继续概率；$\pi_{k,y,x}$ 是点概率；$\bar\pi_{k,y,x}$ 是累积概率。三者不能混用。Table 6.3 是边际，不是 $\lambda$。
10. **把 $p=19$ 当成“19 个双变量概率”。** DIPG 每剂量 15 个自由双变量概率，共 45 个；19 是模型参数（18 个边际参数 + $\rho$）。
11. **把 Gaussian copula 与 FGM copula 混同。** 第 4 章用 FGM；本章用 Gaussian。$\rho$ 的含义与取值范围不同；不要拿第 4 章的 FGM 公式来算本章的联合概率。
12. **以为“参数少”一定更好。** Table 6.7 显示 PO（$p=9$）在情景 2、5 更好，但在情景 1、4 差得多；饱和模型跨情景更稳。奥卡姆剃刀要用 OCs 检验。
13. **忽略 $\gamma$ 的截断。** 若 $\gamma\sim N(\tilde\gamma,\tilde\sigma^2)$ 不截断，负值会破坏“$\theta$ 随剂量不减”；原书 $N_0$ 记号应理解为在 0 处截断，但未明说。
14. **把表格的 99/101 当成漏格。** Table 6.4/6.6 的选中百分比逐格四舍五入到整数，个别情景行和为 99 或 101；不是数据缺失。
15. **声称复现了模拟表。** Table 6.4–6.7 是 5000 次（或 5 剂量）模拟的原书报告值；本教程没有实现 UAROET，不能声称“跑出了这些数”。可以复算的是算术关系与情景 1 的中间量。

---

## 6.7 原书问题记录

以下是本讲核对 PDF 印刷页 105–128 与译本 `chapter09.html` 时发现的问题。教程的处理原则：**保留原书数值与结构，在正文中标注不一致；不篡改原表；模拟表只做算术核对，不伪造复现。**

- **p.107 交叉引用**：正文说 EffTox 方法“在第 4、5、6 章以不同版本给出”。第 6 章是效用设计，不是 EffTox；按全书结构，较可能是“第 4、5、7 章”（第 7 章有个体化 EffToxCovs）。教程按实际章节关系讲，不把第 6 章当 EffTox 版本。
- **p.111 与 Table 6.2 的不一致**：正文说二分类后 $(3,\text{高})$ 的效用是 13.5，且 $(0,\text{中})$ 大约是它的三倍；Table 6.2 第 3 行是 17.5，$37.5/17.5=2.14$。13.5 是第 2 行 $(20+7)/2$ 的值。教程以 Table 6.2 为准，并在 6.1.6 节复算指出。
- **Table 6.2 的坍缩方式**：用“合并列的未加权算术平均”，不是按条件分布加权的期望效用；原书未给合并列内的条件分布。教程把它标注为“示意性坍缩”，并给出加权定义作为教学补充。
- **p.112 患者效用经验主张**：正文说患者“很可能把最好结局赋 100、其余全赋 0”，并称这种情绪驱动的行为“不切实际地乐观”。这是作者的经验判断，没有引用数据；在二线/晚期患者中可能有不同表现。教程把它标为“作者观点”，并在 6.2.2 节补充“谁的效用”与代理评估问题。
- **p.113 Ⅰ/Ⅱ类错误比值论证**：正文用 $\Pr(\text{Ⅱ类})/\Pr(\text{Ⅰ类})=.20/.05=4$ 来说明“避免Ⅰ类错误远比避免Ⅱ类错误重要”。误差概率之比本身不构成价值判断；这是一个关于后果的主观选择。教程保留类比的方向（统计方法含主观成分），但不把它当作逻辑结论。
- **p.116 与 p.122 的记号**：$\bar\pi_{E,y^*,\rho}$ 与 $\bar\pi_T(y_T^*\mid\rho,\theta)$ 混用；p.122 正文写 $\Pr(\pi_{T,3,x}\ge.10\mid\mathcal D_n)$，漏了上划线（应为 $\bar\pi_{T,3,x}$）。教程统一写成 $\bar\pi$，并在 6.4.6 节说明。
- **p.119 的 $m_1=m_2=3$**：正文突然用 $m_1,m_2$，而前文定义的是 $m_E,m_T$。教程统一用 $m_E=m_T=3$。
- **p.121 引用**：正文写“McCullagh and Nelder, 1972”。比例优势/GLM 的经典参考是 McCullagh & Nelder (1983/1989)，1972 年不是该书；这很可能是引用年份错误。教程不改变论证，只记录。
- **p.122 的 $N_0$ 记号**：先验中 $\gamma_{k,y,x}\sim N_0(\tilde\gamma,\tilde\sigma^2)$，正文没有解释下标 0。若按普通正态，$\gamma$ 可取负值，违反 (6.10) 的非负约束；教程按“在 0 处截断的正态”理解，并明确标注这一点是待澄清的。
- **p.125 的 AR 范围**：正文说 AR 的 $R_{select}$ 在 72–89 之间，但 Table 6.5 的五个值是 81、79、76、72、76，最大值 81。教程以表为准，在 6.4.10 与 R 输出中记录。
- **p.125 的笔误**：正文说“在情景 1 和 3 中，不使用 AR 的设计取得了更高的 $R_{select}$ 与 $R_{select}$ 值”，第二个应为 $R_{treat}$；同段的“gets lucky”是口语化表述。教程按 $R_{select}$ 与 $R_{treat}$ 分别解释。
- **$R_{select}$ 的“未选剂量”处理**：若某次模拟 $\mathcal A_n=\varnothing$，没有 $\rho^{select}$，$u^{true}(\rho^{select})$ 无定义；原书只报告停止百分比，没有说明 $R_{select}$ 如何计入这些试验。因此 Table 6.5 不能由 Table 6.4 的选中比例直接复算；教程不做这种“凑数”。
- **情景 3–5 的真实边际未报告**：原书只给真实效用与 Figure 6.2 的堆叠条，没有列真实 $\{\pi_{k,y,x}^{true}\}$ 表；Figure 6.2 的 Tox/Eff 条形不能逐格精确数字化。教程只重画 Table 6.4 可核对的三列，不伪造边际分布。
- **Table 6.6 的插值**：5 剂量版本的先验/模型数值由 $x'=1,3,5$ 匹配原 $x=1,2,3$，再插值 $x'=2,4$；正文没有说插值哪些参数、在什么尺度（概率、logit 还是 $\mu/\gamma$）上插值。教程因此只读定性结论，不复现数值。
- **Figure 6.3 无数字表**：原图只给柱高，没有标注具体 $R_{select}$；教程的 N=30/60/120/240 数值是目测近似（±1 分），已明确标注“不是原表数值”。
- **Table 6.1 的共识过程未记录**：原书说“从放射肿瘤科医生处提炼”，但没有给出医生人数、德尔菲轮次、分歧程度、是否匿名。Table 6.1 因此是“已报告的共识表”，不是可重复的提炼实验。教程在 6.3.1 节补充了预注册提炼协议的建议。

---

## 复习清单

- [ ] 我能用一句话说明“基本结局”和“效用”，并解释为什么二元结局不需要效用而三水平结局需要。
- [ ] 我能复算三水平例子的 62/70 与 54/50，并求出排序反转点 $U(1)=33.33$。
- [ ] 我能解释 $2\times2$ 中为什么只提炼 $U(0,0)$ 与 $U(1,1)$，以及两者为什么没有大小顺序约束。
- [ ] 我能写出 (6.1)，并用 $U=(40,0,100,70)$、概率 $(.40,.10,.30,.20)$ 算出 60。
- [ ] 我能解释 $U(1,0)/U(1,1)=1.43$ 与 $U(1,0)/U(0,0)=2.5$ 的临床含义。
- [ ] 我能写出独立近似下的 $\overline U^*(\pi_E,\pi_T)$ 与等值线闭式 (6.0)。
- [ ] 我能说明 $U(0,0)+U(1,1)=100$ 时等值线为直线，并解释 $U(1,1)=10$ 为什么病态。
- [ ] 我能复述 Table 6.1 的三个等价关系：50、60/20、25。
- [ ] 我能说明 Table 6.1 为什么在“无疗效”时仍给正效用（姑息治疗）。
- [ ] 我能复算 Table 6.2 的 37.5 与 17.5，并指出正文 13.5 与“大约三倍”的错误。
- [ ] 我能说明二分类/忽略疗效分别损失了什么信息，以及未加权平均的局限。
- [ ] 我能复述作者对效用主观性的四点辩护，并指出“谁的效用/基数性/动态偏好”三个边界。
- [ ] 我能区分 (6.2) 参数平均、(6.3) 后验平均、(6.4) 后验预测平均，并用两参数例子验证相等。
- [ ] 我能解释为什么不能只最大化 $u(\rho,\mathcal D_n)$，以及 $\mathcal A_n=\varnothing$ 时该做什么。
- [ ] 我能写出毒性规则 (6.5) 与无效性规则 (6.6)，并说明 $p_T,p_E$ 不是毒性/疗效概率。
- [ ] 我能计算 $R_{select}$ 与 $R_{treat}$，并解释它们衡量“未来患者”与“试验内患者”的不同。
- [ ] 我能说明效用敏感性分析的两类做法，以及在 $2\times2$ 中怎样改 $U(0,0),U(1,1)$。
- [ ] 我能写出成本扩展效用，并指出聚合口径、主体不一致、$\lambda$ 标度三个问题。
- [ ] 我能写出 DIPG 的 $\lambda_{k,y,x}$、$\bar\pi_{k,y,x}$、$\pi_{k,y,x}$ 三层关系，并验证点概率和为 1。
- [ ] 我能写出 Gaussian copula 的矩形概率公式，并说明 $\rho$ 是“给定边际后的残余关联”。
- [ ] 我能说明 $p=19$ 与 45 个双变量概率的区别，以及为什么参数少不等于模型简单。
- [ ] 我能写出 (6.10) 并解释“借力”与单调性；能说明 PO 模型为什么可能不够灵活。
- [ ] 我能说明伪抽样的 1000×300 设计、$N(0,60^2)$ 伪先验、$\tilde\sigma=6$ 与 ESS .31–.70 的含义。
- [ ] 我能写出 (6.11)，并说明 AR 权重与最终 $x_N^{opt}$ 不是同一个规则。
- [ ] 我能读 Table 6.4/6.5/6.6/6.7，指出 AR 的保险作用与代价、$N$ 敏感性、PO 与饱和模型的“无一致最优”。
- [ ] 我能列出本章至少五处原书问题（13.5/17.5、72–89、记号、未选剂量、插值/目测），并说明教程如何处理。

---

> **下一讲**：[第 7 章　个体化剂量探索](07-personalized-dose-finding.html) —— 把本章的效用与第 4 章的 EffTox 推广到含协变量的个体化剂量，讨论 PR104 试验、生物标志物与 CPLS 成分。下一讲会回答：当患者的基线特征改变疗效–毒性曲线时，“同一种剂量”还能不能对所有人都最优？




