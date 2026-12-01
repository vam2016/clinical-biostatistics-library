# 第 3 章　统一的表述与一般性计算

> “The reason for this lies in the common form of the joint distribution of the sequence of standardized test statistics.”
>
> 原因在于标准化检验统计量序列的联合分布具有共同的形式。
>
> —— 原书第 3 章开篇（印刷页 46）

第 2 章用正态、方差已知、等组的两治疗比较，建立了 Pocock 与 O'Brien–Fleming 检验。那些计算看起来依赖“正态观测”和“等组”这两个具体设定。本章要说明：真正被用到的只有 $Z_1,\ldots,Z_K$ 的联合分布，而大量完全不同的端点——单总体均值、配对、交叉、协变量调整、纵向斜率、二元、生存——都会产生同一个联合分布。于是，第 2 章的边界、功效与样本量公式可以原样搬过去。

这一讲是全书的地基。读完之后，你应该能拿到一个新终点，判断它能不能接入成组序贯框架；如果不能，缺的是哪一条性质。

## 学习目标

读完这一讲，你应该能够：

1. 复述典范联合分布的三条性质，并解释为什么相关结构只由信息水平之比决定。
2. 区分“未施加停止规则时的边际分布”与“在停止规则下、已进入第 $k$ 次分析时的条件分布”，并说明为什么错误概率的计算以前者为基础。
3. 在 $\hat\theta^{(k)}$、$Z_k$、$S_k$ 三种尺度之间自由换算，写出各自的均值、方差与协方差。
4. 解释 $\{S_k\}$ 的独立增量、Markov 性，以及“三种尺度上的边界是同一个检验”的含义。
5. 对平行两治疗设计（允许不等方差、不等样本量）验证典范联合分布。
6. 对单总体、配对、两周期交叉三种设计写出 $\hat\theta^{(k)}$、$\mathcal I_k$、$Z_k$，并说明各自的“信息单位”。
7. 在正态线性模型中提取 $\beta_1$ 或 $c^T\beta$ 的典范分布，解释 (3.7) 与 (3.8) 的嵌套协方差。
8. 说明协变量调整与相关观测如何进入 $\mathcal I_k$，以及为什么典范形式仍然成立。
9. 对纵向随机斜率模型，用测量时点与方差分量计算 $\mathcal I_k$。
10. 陈述参数 MLE、Cox 偏似然、对数秩、Mantel–Haenszel 与成组序贯 $t$ 检验的渐近典范性、条件与失效情形。
11. 定义继续域、停止域与次密度 $g_k$，推导并实现 Armitage 递推 (3.10)–(3.11)。
12. 用次密度计算阶段概率、功效、期望样本量，并说明 Emerson–Fleming 似然比恒等式 (3.12) 的用途。

## 先修检查

这一讲的理论密度明显高于前两讲。动手前请确认下面几条；缺哪条就补哪条，不必另开一章。

| 先修 | 你需要会什么 | 在哪里出现过 |
|---|---|---|
| 多元正态 | 线性变换后仍正态；协方差矩阵如何传播；$Z_k$ 的联合正态性 | 第 2 章 §2.3；本讲 §3.1 |
| 矩阵代数 | $(D^TD)^{-1}$、分块矩阵、广义最小二乘 $(D^T\Sigma^{-1}D)^{-1}$ | 本讲 §3.3；线性模型教材 |
| 极大似然 | $\hat\theta$ 的方差、Fisher 信息、渐近正态 | 本讲 §3.4；数理统计教材 |
| 成组序贯基础 | $\mathcal I_k$、$Z_k$、Pocock/OBF 边界、首次越界概率 | 第 2 章全章 |
| 布朗运动 | 独立增量、漂移、Markov 性 | 本讲 §3.1.4 给最小补充 |
| R | `solve()`、矩阵乘法、`dnorm()`、`uniroot()`、Simpson 积分 | `code/chapter-03.R` |

> **最小补充：布朗运动与独立增量。** 若 $S(t)$ 是带漂移 $\theta$ 的布朗运动，则在不相交区间上的增量相互独立，且
> \[
> S(t_2)-S(t_1)\sim N\big(\theta(t_2-t_1),\,t_2-t_1\big).
> \]
> 把 $t$ 换成信息水平 $\mathcal I$，就得到本章的得分统计量过程。若你对布朗运动不熟，先把它理解成“连续时间里的独立正态增量过程”；本讲只用到这一条。

---

## 3.1 典范联合分布：一条地基，三种写法

### 3.1.1 三条性质

设一项至多进行 $K$ 次分析的成组序贯研究给出标准化统计量 $Z_1,\ldots,Z_K$。若存在参数 $\theta$ 与信息水平 $\mathcal I_1,\ldots,\mathcal I_K$，使得

\[
\begin{aligned}
\text{(i)}\quad & (Z_1,\ldots,Z_K)\ \text{服从多元正态分布},\\
\text{(ii)}\quad & \mathrm E(Z_k)=\theta\sqrt{\mathcal I_k},\qquad k=1,\ldots,K,\\
\text{(iii)}\quad & \mathrm{Cov}(Z_{k_1},Z_{k_2})=\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}},
\qquad 1\le k_1\le k_2\le K,
\end{aligned}
\tag{3.1}
\]

则称 $\{Z_1,\ldots,Z_K\}$ 对 $\theta$ 具有信息水平 $\{\mathcal I_1,\ldots,\mathcal I_K\}$ 下的**典范联合分布**（canonical joint distribution）。

三条性质里，最容易被低估的是 (iii)。它说：两个分析之间的相关系数只取决于信息水平之比，不取决于样本量、观测分布、分组方式或参数化。只要信息序列相同，无论是正态均值、配对差值、交叉试验还是对数秩统计量，$Z$ 的联合分布都一样。这就是“统一表述”的全部力量。

若信息增量相等，即 $\mathcal I_k=k\mathcal I_1$，则

\[
\mathrm{Corr}(Z_{k_1},Z_{k_2})=\sqrt{k_1/k_2}.
\]

例如 $K=4$ 时，$\mathrm{Corr}(Z_1,Z_4)=1/2$，$\mathrm{Corr}(Z_2,Z_4)=1/\sqrt2$。这个相关结构是成组序贯计算中反复出现的“通用骨架”。

> **作者观点**：原书把 (3.1) 称为“典范”分布，并强调它是**未施加停止规则时**的边际分布。后面所有错误概率、功效与期望样本量，都是在这个边际分布上对继续域积分得到的。作者选择 $Z$ 尺度作为主表述，是因为应用工作最常用它；换成 $\hat\theta$ 或 $S$ 并不改变检验的性质。

### 3.1.2 边际分布与条件分布：为什么停止规则不改变地基

(3.1) 描述的是“如果一直观察到第 $K$ 次分析、中途不停”的联合分布。真正运行成组序贯试验时，若在第 $k$ 次分析越界，后面的 $Z_{k+1},\ldots,Z_K$ 就不会被观测到。于是会产生两个不同的分布：

- **边际分布**：不施加停止规则时，$(Z_1,\ldots,Z_K)$ 的联合分布，即 (3.1)。
- **条件分布**：在“已经继续到第 $k$ 次分析”这一条件下，$Z_k$ 的分布。它等于边际分布限制在继续域 $Z_1\in\mathcal C_1,\ldots,Z_{k-1}\in\mathcal C_{k-1}$ 后，再重新归一化。

错误概率的计算用的是边际分布，而不是条件分布。原因很直接：第 $k$ 次分析真正发生的概率，是“前 $k-1$ 次都没有越界”的概率；这个概率必须从边际分布里算出来。若把每次分析都当成独立的边际检验，就会重复计数，得到膨胀的错误率。

用第 2 章的 Pocock 设计做一个数值例子。取 $K=4$、$\alpha=0.05$、等距信息、常数边界 $c=2.3613$。在 $\theta=0$ 下：

| 阶段 $k$ | 边际名义 $\alpha'$ | 实际在第 $k$ 阶段拒绝的概率 | 在“已继续到 $k$”条件下的拒绝概率 |
|---|---:|---:|---:|
| 1 | 0.01821 | 0.01821 | 0.01821 |
| 2 | 0.01821 | 0.01333 | 0.01358 |
| 3 | 0.01821 | 0.01021 | 0.01054 |
| 4 | 0.01821 | 0.00825 | 0.00861 |
| 合计 | $4\times0.01821=0.07285$ | **0.05000** | — |

边际名义 $\alpha'$ 是每次单独看 $Z_k$ 时的双侧尾部概率；实际阶段拒绝概率则要乘上“前面都没越界”的概率。四阶段相加正好是 $0.05$，而不是 $0.07285$。这就是成组序贯边界必须比 $1.96$ 更严的原因。

> **教学补充**：条件拒绝概率在第 2 阶段略低于边际名义 $\alpha'$，因为“继续到第 2 阶段”这一条件把 $Z_1$ 限制在 $(-c,c)$ 内，而 $Z_2$ 与 $Z_1$ 正相关；这个截断使 $Z_2$ 的尾部略薄。到后面的阶段，条件概率会逐渐接近甚至超过 $\alpha'$（在备择假设下更明显）。不要用“每次都是 $\alpha'$”来理解成组序贯。

### 3.1.3 三种尺度：$\hat\theta^{(k)}$、$Z_k$、$S_k$

同一个检验可以用三种统计量表述。设 $\hat\theta^{(k)}$ 是第 $k$ 次分析时 $\theta$ 的极大似然估计，$\mathcal I_k$ 是其方差之倒数：

\[
Z_k=\hat\theta^{(k)}\sqrt{\mathcal I_k},
\qquad
S_k=Z_k\sqrt{\mathcal I_k}=\hat\theta^{(k)}\mathcal I_k.
\tag{3.2}
\]

三者的联合分布可以并排写出来：

\[
\begin{aligned}
\hat\theta^{(k)}&\sim N\big(\theta,\mathcal I_k^{-1}\big),
&
\mathrm{Cov}\big(\hat\theta^{(k_1)},\hat\theta^{(k_2)}\big)&=\mathcal I_{k_2}^{-1},\\
Z_k&\sim N\big(\theta\sqrt{\mathcal I_k},1\big),
&
\mathrm{Cov}(Z_{k_1},Z_{k_2})&=\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}},\\
S_k&\sim N\big(\theta\mathcal I_k,\mathcal I_k\big),
&
\mathrm{Cov}(S_{k_1},S_{k_2})&=\mathcal I_{k_1},
\end{aligned}
\qquad 1\le k_1\le k_2\le K.
\tag{3.3}
\]

三条性质之间是线性变换的关系，因而等价：

- $\hat\theta^{(k)}$ 是“自然单位”下的估计，回答“治疗效应多大”。
- $Z_k$ 是“标准化单位”下的检验统计量，回答“离零几个标准误”。
- $S_k$ 是“得分单位”下的累积证据，回答“数据一共提供了多少得分”。

三种尺度的边界可以互相换算。若 $Z$ 尺度的上边界为 $c_k$，则

\[
\text{$\hat\theta$ 尺度：}\ \frac{c_k}{\sqrt{\mathcal I_k}},
\qquad
\text{$S$ 尺度：}\ c_k\sqrt{\mathcal I_k}.
\tag{3.4}
\]

这不是三个不同的检验，而是同一个检验的三张“投影图”。

**一个可以手算的例子。** 设 $X_i\sim N(\theta,1)$，第 $k$ 次分析有 $n_k$ 个观测。则

\[
\hat\theta^{(k)}=\bar X^{(k)},\qquad
\mathcal I_k=n_k,\qquad
Z_k=\sqrt{n_k}\,\bar X^{(k)},\qquad
S_k=\sum_{i=1}^{n_k}X_i.
\]

$S_k$ 是样本和；它的增量 $S_k-S_{k-1}$ 只依赖第 $k$ 组新观测，因而与前面的 $S_1,\ldots,S_{k-1}$ 独立。直接计算：

\[
S_k-S_{k-1}\sim N\big(\theta(n_k-n_{k-1}),\,n_k-n_{k-1}\big).
\]

这正是“带漂移的布朗运动在信息时间上的增量”。

> **常见误解**：$S_k$ 不是“第 $k$ 阶段的得分”，而是“到第 $k$ 次分析为止的累积得分”。它的方差是 $\mathcal I_k$，不是 $\mathcal I_k-\mathcal I_{k-1}$。增量 $S_k-S_{k-1}$ 的方差才是 $\Delta_k=\mathcal I_k-\mathcal I_{k-1}$。

### 3.1.4 布朗运动、独立增量与 Markov 性

把信息水平想象成“时间”。令 $S(t)$ 是带漂移 $\theta$ 的布朗运动，在时间 $t=\mathcal I_k$ 处观测，就得到 $S_k$。于是：

- $S_k$ 有独立增量；
- $S_k$ 是 Markov 过程：给定当前值，未来与过去无关；
- $Z_k=S_k/\sqrt{\mathcal I_k}$ 与 $\hat\theta^{(k)}=S_k/\mathcal I_k$ 都是 $S_k$ 的确定性变换，因而也都是 Markov 过程。

Markov 性是 Armitage 递推能够只用一个一维积分向前传播的根本原因：要知道 $Z_k$ 的分布，只需要知道 $Z_{k-1}$ 的分布，不需要保留更早的历史。

> **文献坐标**：Lan & Zucker (1993) 与 Proschan, Lan & Wittes (2006) 系统说明了 $\{\hat\theta^{(k)}\}$、$\{Z_k\}$、$\{S_k\}$ 三个过程的关系，以及它们与布朗运动的联系。原书在第 3 章引用这两项工作，是为了说明“为一个统计量序列导出的检验，可以自由地换成另一个统计量序列来表达”。

### 3.1.5 信息水平必须“可预测”

(3.1) 还有一个容易被忽略的前提：信息序列 $\{\mathcal I_1,\ldots,\mathcal I_K\}$ 是**给定的**。若样本量或事件数有随机性，我们是在实际观测到的 $\mathcal I_k$ 序列条件下使用 (3.1)。因此，$\mathcal I_k$ 的取值不能依赖此前看到的 $Z_1,\ldots,Z_{k-1}$。

用条件期望的语言：$\mathcal I_k$ 必须是 $\mathcal F_{k-1}$-可测的，其中 $\mathcal F_{k-1}$ 是第 $k$ 次分析前已获得的数据。若 $\mathcal I_k$ 依赖 $Z_{k-1}$，则 $Z_k$ 的条件分布会改变，(3.1) 的协方差结构被破坏，基于它的错误率计算不再成立。

三类情形的区别：

| 情形 | $\mathcal I_k$ 是否可预测 | 后果 |
|---|---|---|
| 按计划入组，样本量固定 | 是 | 典范分布成立 |
| 信息监查：按事件数/样本量决定何时分析 | 是（只看入组与随访，不看治疗效应） | 典范分布成立；第 8 章 |
| 根据期中治疗效应重估样本量 | 否 | 需要组合检验/条件错误函数；第 22–24 章 |
| 应答自适应随机化，按结果改分配比 | 否 | 需要专门方法；第 30 章 |

> **作者观点**：原书把“$\mathcal I_k$ 不受 $Z_1,\ldots,Z_{k-1}$ 影响”作为成组序贯计算的前提，并在 §8.5 与第 30 章展开。第 22、23 章的自适应设计正是为了在破坏这一前提时，仍然控制错误概率。

### 交互演示：图 3.1 三种尺度上的边界

下图把同一个 Pocock 检验与同一个 O'Brien–Fleming 检验，分别画在 $Z$、$\hat\theta$、$S$ 三种尺度上。信息水平由“$\delta=0.2$、power $=0.9$”反解；浏览器内用与 R 脚本相同的递推实时计算。

```html
<div class="viz" data-viz id="viz-03-scales">
  <div class="viz-head">
    <p class="viz-title">图 3.1　同一组边界在三种尺度上的样子（教学重绘）</p>
    <p class="viz-sub">$K$ 次等距分析，$\alpha=0.05$（双侧），$\delta=0.2$、power $=0.9$。原书图 3.1 只画 $Z$ 与 $S$ 两个面板；这里补上 $\hat\theta$ 尺度，并允许改变 $K$。数值由本章 R 脚本的同一递推在浏览器内实时计算，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v3-k">分析次数 $K$ <output id="v3-k-out">4</output></label>
        <input type="range" id="v3-k" min="2" max="8" step="1" value="4">
      </div>
      <div class="ctl">
        <label for="v3-scale">纵轴尺度</label>
        <select id="v3-scale">
          <option value="z">Z 尺度：c_k</option>
          <option value="theta">θ 尺度：c_k/√I_k</option>
          <option value="s">S 尺度：c_k√I_k</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v3-chart" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v3-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Pocock</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>O'Brien–Fleming</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>虚线：负边界</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v3-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var kEl = document.getElementById("v3-k");
    var scaleEl = document.getElementById("v3-scale");
    var kOut = document.getElementById("v3-k-out");
    var read = document.getElementById("v3-readout");

    function draw() {
      var K = +kEl.value;
      var scale = scaleEl.value;
      kOut.textContent = K;
      var t = S.equalTimes(K);
      var resP = S.informationForPower(K, 0.05, "Pocock", 0.2, 0.9, 161);
      var resO = S.informationForPower(K, 0.05, "OBF", 0.2, 0.9, 161);
      var series = [
        { name: "Pocock", color: "var(--series-1)", res: resP },
        { name: "O'Brien–Fleming", color: "var(--series-2)", res: resO }
      ];
      series.forEach(function (s) {
        s.Ik = t.map(function (tt) { return s.res.IK * tt; });
        s.val = s.res.bounds.map(function (c, i) {
          if (scale === "z") return c;
          if (scale === "theta") return c / Math.sqrt(s.Ik[i]);
          return c * Math.sqrt(s.Ik[i]);
        });
      });
      var vals = [];
      series.forEach(function (s) { s.val.forEach(function (v) { vals.push(v, -v); }); });
      var yMax = Math.max.apply(null, vals) * 1.08;
      var yMin = Math.min.apply(null, vals) * 1.08;
      var xMax = Math.max(resP.IK, resO.IK) * 1.05;
      var yLabel = scale === "z" ? "临界值 c_k"
        : scale === "theta" ? "临界值 c_k/√I_k"
        : "临界值 c_k√I_k";
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 16, right: 22, bottom: 46, left: 72 },
        xLabel: "信息水平 I_k",
        yLabel: yLabel,
        xDomain: [0, xMax],
        yDomain: [yMin, yMax],
        xTicks: 5,
        yTicks: 5,
        xFormat: function (v) { return String(Math.round(v)); }
      });
      chart.setScales([0, xMax], [yMin, yMax]).axes();
      series.forEach(function (s) {
        var pts = s.Ik.map(function (x, i) { return [x, s.val[i]]; });
        chart.line(pts, { color: s.color, width: 2.2 });
        chart.dots(pts, { color: s.color, r: 3.2 });
        chart.line(pts.map(function (p) { return [p[0], -p[1]]; }),
          { color: s.color, width: 1.3, dash: "5 4", opacity: 0.55 });
      });
      chart.hline(0, { color: "var(--line-strong)", dash: "4 4" });

      var fmt = function (v) {
        var a = Math.abs(v);
        return a >= 10 ? v.toFixed(1) : a >= 1 ? v.toFixed(3) : v.toFixed(4);
      };
      var rows = series.map(function (s) {
        var c1 = s.res.bounds[0], cK = s.res.bounds[K - 1];
        var v1 = s.val[0], vK = s.val[K - 1];
        return "<li><b>" + s.name + "</b>：$\\mathcal I_K$ = " + s.res.IK.toFixed(1) +
          "；首末边界 " + fmt(v1) + " → " + fmt(vK) +
          "；名义双侧 α′ = " + (2 * (1 - S.pnorm(c1))).toFixed(4) +
          " → " + (2 * (1 - S.pnorm(cK))).toFixed(4) + "</li>";
      }).join("");
      read.innerHTML = "<p><b>K = " + K + "</b>，" + (scale === "z" ? "Z" : scale === "theta" ? "θ" : "S") +
        " 尺度。两条实线是正边界，虚线是负边界；横轴始终是信息水平，不是日历时间。</p><ul>" +
        rows + "</ul><p>注意：Pocock 与 OBF 的 $\\mathcal I_K$ 不同，因为两者达到同一功效所需的最大信息量不同；在同一张图上比较时，横轴端点也不同。</p>";
    }
    kEl.addEventListener("input", draw);
    scaleEl.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：

1. $Z$ 尺度上，Pocock 是水平线，OBF 从高到低下降；这是第 2 章已经熟悉的形状。
2. $S$ 尺度上，OBF 变成水平线，Pocock 从低到高上升；因为 $S$ 边界是 $c_k\sqrt{\mathcal I_k}$，OBF 的 $c_k\propto1/\sqrt{t_k}$ 正好抵消 $\sqrt{\mathcal I_k}$。
3. $\hat\theta$ 尺度上，两条边界都随信息增加而收紧；它回答的是“估计值要多大多远才算越界”，最接近临床读者的直觉。
4. 三条曲线是同一个检验；改变纵轴不会改变越界与否，只会改变“边界看起来是什么形状”。

---

## 3.2 四个正态例子：同一条地基的四次出现

### 3.2.1 平行两治疗组：不等方差、不等样本量

这是第 2 章例子的推广。设治疗 A、B 的应答分别为

\[
X_{Ai}\sim N(\mu_A,\sigma_A^2),\qquad
X_{Bi}\sim N(\mu_B,\sigma_B^2),
\]

第 $k$ 次分析时两组的累积观测数为 $n_{Ak}$、$n_{Bk}$。令 $\theta=\mu_A-\mu_B$，自然估计为

\[
\hat\theta^{(k)}=\bar X_A^{(k)}-\bar X_B^{(k)}.
\]

其方差与信息量为

\[
\operatorname{Var}\big(\hat\theta^{(k)}\big)
=\frac{\sigma_A^2}{n_{Ak}}+\frac{\sigma_B^2}{n_{Bk}},
\qquad
\mathcal I_k=\left(\frac{\sigma_A^2}{n_{Ak}}+\frac{\sigma_B^2}{n_{Bk}}\right)^{-1}.
\tag{3.5}
\]

标准化统计量为

\[
Z_k=\big(\bar X_A^{(k)}-\bar X_B^{(k)}\big)\sqrt{\mathcal I_k}.
\tag{3.6}
\]

因为每个 $Z_k$ 都是独立正态变量 $X_{Ai}$、$X_{Bi}$ 的线性组合，$(Z_1,\ldots,Z_K)$ 联合正态，且边际

\[
Z_k\sim N\big(\theta\sqrt{\mathcal I_k},1\big).
\]

剩下只需验证协方差。对 $k_1\le k_2$，

\[
\begin{aligned}
\operatorname{Cov}(Z_{k_1},Z_{k_2})
&=\left(\frac{n_{Ak_1}\sigma_A^2}{n_{Ak_1}n_{Ak_2}}
+\frac{n_{Bk_1}\sigma_B^2}{n_{Bk_1}n_{Bk_2}}\right)
\sqrt{\mathcal I_{k_1}\mathcal I_{k_2}}\\
&=\mathcal I_{k_2}^{-1}\sqrt{\mathcal I_{k_1}\mathcal I_{k_2}}
=\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}.
\end{aligned}
\tag{3.7}
\]

中间那一步的实质是：第 $k_1$ 次分析的估计与第 $k_2$ 次分析的估计的协方差，等于第 $k_2$ 次估计的方差。因为第 $k_2$ 次估计使用了前 $k_1$ 组数据，包含了第 $k_1$ 次估计的全部信息；这是“嵌套”带来的投影性质。第 3.3 节会把这个性质写成一般形式 (3.8)。

**数值例子。** 取

\[
\sigma_A=2,\quad \sigma_B=3,\quad
n_A=(30,60,90,120),\quad n_B=(40,70,100,130).
\]

则

\[
\mathcal I=(2.7907,\ 5.1220,\ 7.4380,\ 9.7500).
\]

注意信息增量并不相等：第一段增加 $2.3313$，最后一段只增加 $2.3120$。因此

\[
\mathrm{Corr}(Z_1,Z_4)=\sqrt{2.7907/9.7500}=0.5350,
\]

而不是等距信息下的 $0.5$。这提醒我们：**相关结构由信息比决定，不由分析次数决定**。等组、等增量只是最常见的特例。

> **教学补充：分配比公式。** 若 $n_{Ak}=r\,n_{Bk}$，总样本量为 $n_k$，则
> \[
> \mathcal I_k=\frac{n_{Bk}}{\sigma_A^2/r+\sigma_B^2}
> =\frac{n_k\,r}{(1+r)(\sigma_A^2+r\sigma_B^2)}.
> \]
> 当 $r=1$、$\sigma_A=\sigma_B=\sigma$ 时，$\mathcal I_k=n_k/(4\sigma^2)$。若你用“每组 $m$ 人”记样本量，则 $\mathcal I_k=m/(2\sigma^2)$；两种写法只差一个总样本量/每组样本量的约定。做设计时先写清楚 $n_k$ 是总数还是每组数，否则会差一倍。

### 3.2.2 单一总体均值

设 $X_i\sim N(\mu,\sigma^2)$ 独立，$\sigma^2$ 已知，检验 $H_0:\mu=\mu_0$。第 $k$ 次分析有 $n_k$ 个观测，则

\[
\hat\mu^{(k)}=\bar X^{(k)},\qquad
\mathcal I_k=\frac{n_k}{\sigma^2},\qquad
Z_k=(\bar X^{(k)}-\mu_0)\sqrt{\mathcal I_k}.
\]

令 $\theta=\mu-\mu_0$，则 $Z_k\sim N(\theta\sqrt{\mathcal I_k},1)$，且对 $k_1\le k_2$，

\[
\operatorname{Cov}(Z_{k_1},Z_{k_2})
=\frac{n_{k_1}\sigma^2}{n_{k_1}n_{k_2}}
\sqrt{\mathcal I_{k_1}\mathcal I_{k_2}}
=\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}.
\]

这个例子的信息量就是“样本量除以方差”。它是后面配对、交叉、纵向模型的原型：那些设计只是把“一个观测”换成“一个差值”“一个配对”“一个受试者的斜率”。

**数值例子。** $\sigma=2$，$n=(25,50,75,100)$，则

\[
\mathcal I=(6.25,\ 12.50,\ 18.75,\ 25.00),
\qquad
\mathrm{Corr}(Z_1,Z_4)=0.5.
\]

### 3.2.3 配对设计

把受试者按预后因素配成对，每对中随机一人接受 A、另一人接受 B。设第 $i$ 对的差值为

\[
D_i=X_{Ai}-X_{Bi}\sim N(\mu_A-\mu_B,\tilde\sigma^2),
\qquad
\tilde\sigma^2=2(1-\rho)\sigma^2,
\tag{3.8}
\]

其中 $\sigma^2$ 是单个观测的方差，$\rho$ 是同一对内两个应答的相关系数。若第 $k$ 次分析有 $n_k$ 对，则

\[
\hat\theta^{(k)}=\frac1{n_k}\sum_{i=1}^{n_k}D_i,
\qquad
\mathcal I_k=\frac{n_k}{\tilde\sigma^2},
\qquad
Z_k=\frac{1}{\sqrt{n_k\tilde\sigma^2}}\sum_{i=1}^{n_k}D_i.
\tag{3.9}
\]

差值 $D_i$ 扮演了 §3.2.2 中 $X_i$ 的角色，所以典范分布立刻成立。

**配对什么时候有用？** 把 $n$ 对（共 $2n$ 人）与 $2n$ 人的平行设计比较。平行设计的信息为

\[
\mathcal I_{\text{parallel}}=\frac{2n}{4\sigma^2}=\frac{n}{2\sigma^2}.
\]

配对设计的信息为

\[
\mathcal I_{\text{paired}}=\frac{n}{2(1-\rho)\sigma^2}.
\]

两者之比为 $1/(1-\rho)$。若 $\rho=0$，配对不赚不亏；若 $\rho>0$，配对放大信息；若 $\rho<0$（少见），配对反而更差。配对的设计代价是筛选配对对象、可能损失无法配对的患者，这些成本不在公式里。

**数值例子。** $\tilde\sigma=1.5$，$n_{\text{pairs}}=(20,40,60,80)$，则

\[
\mathcal I=(8.8889,\ 17.7778,\ 26.6667,\ 35.5556).
\]

### 3.2.4 两周期交叉试验

每名受试者按随机顺序接受 A、B 两种治疗。设

\[
X_i\sim N(\theta+\phi,\sigma^2)\quad\text{（先 A 后 B）},\qquad
Y_i\sim N(\theta-\phi,\sigma^2)\quad\text{（先 B 后 A）},
\]

其中 $\theta$ 是治疗效应，$\phi$ 是周期效应。第 $k$ 次分析有 $n_{Xk}$ 个先 A 的受试者、$n_{Yk}$ 个先 B 的受试者。取

\[
\hat\theta^{(k)}=\frac12\big(\bar X^{(k)}+\bar Y^{(k)}\big).
\tag{3.10}
\]

其方差为

\[
\operatorname{Var}\big(\hat\theta^{(k)}\big)
=\frac{\sigma^2}{4n_{Xk}}+\frac{\sigma^2}{4n_{Yk}},
\]

所以

\[
\mathcal I_k=4\left(\frac{\sigma^2}{n_{Xk}}+\frac{\sigma^2}{n_{Yk}}\right)^{-1},
\qquad
Z_k=\frac12\big(\bar X^{(k)}+\bar Y^{(k)}\big)\sqrt{\mathcal I_k}.
\tag{3.11}
\]

周期效应 $\phi$ 在 $\bar X$ 与 $\bar Y$ 中以 $+\phi$、$-\phi$ 出现，取平均后抵消。只要两个序列的受试者按计划入组，$\hat\theta^{(k)}$ 就是无偏的；$n_{Xk}$ 与 $n_{Yk}$ 不必相等，方差公式已经照顾到不平衡。

**数值例子。** $\sigma=1.2$，$n_X=(20,40,60,80)$，$n_Y=(22,38,58,82)$，则

\[
\mathcal I=(29.1005,\ 54.1311,\ 81.9209,\ 112.4829).
\]

信息增量约为 $25.03,\ 27.79,\ 30.56$，并不相等；$\mathrm{Corr}(Z_1,Z_4)=0.5086$，略高于 $0.5$。

> **条件提醒**：交叉设计假定没有携带效应（carryover）、周期效应与治疗无交互、方差齐性。若这些假定不成立，$\hat\theta^{(k)}$ 的均值或方差会改变，典范分布可能失效。原书在 §3.3.2 用一般线性模型的矩阵形式重新推导这个例子，目的之一就是让读者看到：**公式的简洁来自模型假定，而不是来自数据本身**。

### 3.2.5 四个例子的对照与“五步验算”

| 设计 | 信息单位 | $\hat\theta^{(k)}$ | $\mathcal I_k$ | 关键条件 |
|---|---|---|---|---|
| 平行两治疗 | 一名受试者 | $\bar X_A^{(k)}-\bar X_B^{(k)}$ | $\left(\sigma_A^2/n_{Ak}+\sigma_B^2/n_{Bk}\right)^{-1}$ | 两组独立、方差已知 |
| 单总体 | 一个观测 | $\bar X^{(k)}$ | $n_k/\sigma^2$ | 独立、方差已知 |
| 配对 | 一对受试者 | $\bar D^{(k)}$ | $n_k/\tilde\sigma^2$ | 配对内差值独立、方差已知 |
| 两周期交叉 | 一名受试者（两个周期） | $(\bar X^{(k)}+\bar Y^{(k)})/2$ | $4(\sigma^2/n_{Xk}+\sigma^2/n_{Yk})^{-1}$ | 无携带效应、可加周期效应 |

拿到一个新终点，按下面五步验算：

1. **写估计**：$\hat\theta^{(k)}$ 是什么？它估计的是哪个 $\theta$？
2. **算方差**：$\operatorname{Var}(\hat\theta^{(k)})$ 在“没有提前停止”的边际意义下是多少？
3. **定信息**：$\mathcal I_k=1/\operatorname{Var}(\hat\theta^{(k)})$。
4. **标准化**：$Z_k=\hat\theta^{(k)}\sqrt{\mathcal I_k}$，检查 $Z_k$ 的均值是否为 $\theta\sqrt{\mathcal I_k}$、方差是否为 1。
5. **验协方差**：对 $k_1\le k_2$，检查 $\operatorname{Cov}(Z_{k_1},Z_{k_2})=\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$。通常等价于检查“早期估计与后期估计的协方差等于后期估计的方差”。

这五步就是本章的“接口协议”。第 3.3 节把它推广到线性模型，第 3.4 节把它推广到渐近情形。

---

## 3.3 正态线性模型：把治疗效应从协变量里“剥”出来

### 3.3.1 独立观测：$\hat\beta^{(k)}$ 的联合分布

设观测 $X_i$ 独立、正态，期望线性依赖于参数向量 $\beta=(\beta_1,\ldots,\beta_p)^T$。第 $k$ 次分析时前 $n_k$ 个观测的设计矩阵为 $D^{(k)}$，则

\[
X^{(k)}\sim N\big(D^{(k)}\beta,\ I_{n_k}\sigma^2\big).
\]

若 $\beta$ 在每次分析时都可估，最小二乘估计为

\[
\hat\beta^{(k)}=\big(D^{(k)T}D^{(k)}\big)^{-1}D^{(k)T}X^{(k)},
\qquad
\operatorname{Var}\big(\hat\beta^{(k)}\big)
=\big(D^{(k)T}D^{(k)}\big)^{-1}\sigma^2.
\tag{3.12}
\]

原书在 §15.3 证明：估计序列 $\{\hat\beta^{(1)},\ldots,\hat\beta^{(K)}\}$ 联合正态，且

\[
\mathrm E\big(\hat\beta^{(k)}\big)=\beta,\qquad k=1,\ldots,K,
\tag{3.13}
\]

\[
\operatorname{Cov}\big(\hat\beta^{(k_1)},\hat\beta^{(k_2)}\big)
=\operatorname{Var}\big(\hat\beta^{(k_2)}\big),
\qquad 1\le k_1\le k_2\le K.
\tag{3.14}
\]

(3.14) 是 (3.8) 的矩阵版本。它的直觉是：$\hat\beta^{(k_2)}$ 使用了前 $k_2$ 组数据，是 $\beta$ 的“更充分”的估计；$\hat\beta^{(k_1)}$ 是它的一个线性投影。投影与充分估计的协方差，等于充分估计的方差。

若只关心 $\beta_1$，则

\[
\operatorname{Var}\big(\hat\beta_1^{(k)}\big)
=\big\{\big(D^{(k)T}D^{(k)}\big)^{-1}\big\}_{11}\sigma^2,
\qquad
\mathcal I_k=\big\{\operatorname{Var}(\hat\beta_1^{(k)})\big\}^{-1},
\]

\[
Z_k=\hat\beta_1^{(k)}\sqrt{\mathcal I_k}.
\tag{3.15}
\]

由 (3.13)(3.14) 可推出 $Z_k$ 的均值与协方差，正是 (3.1)。更一般地，若检验 $H_0:c^T\beta=\gamma$，令

\[
\hat\theta^{(k)}=c^T\hat\beta^{(k)}-\gamma,
\qquad
\mathcal I_k=\big\{c^T(D^{(k)T}D^{(k)})^{-1}c\,\sigma^2\big\}^{-1},
\]

则 $Z_k=\hat\theta^{(k)}\sqrt{\mathcal I_k}$ 仍具有典范联合分布。**治疗效应只是参数向量中的一个元素，这个事实不改变任何东西。**

### 3.3.2 两个例子：交叉试验的矩阵形式与协变量调整

#### 交叉试验的矩阵形式

把 §3.2.4 的观测排成向量

\[
X^{(k)}=\big(X_1,\ldots,X_{n_{Xk}},Y_1,\ldots,Y_{n_{Yk}}\big)^T,
\]

设计矩阵的每一行对先 A 的受试者是 $(1,1)$，对先 B 的受试者是 $(1,-1)$，参数向量 $\beta=(\theta,\phi)^T$。于是

\[
D^{(k)T}D^{(k)}
=\begin{pmatrix}
n_{Xk}+n_{Yk} & n_{Xk}-n_{Yk}\\
n_{Xk}-n_{Yk} & n_{Xk}+n_{Yk}
\end{pmatrix}.
\]

经过一点代数，最小二乘估计为

\[
\hat\beta^{(k)}
=\begin{pmatrix}
(\bar X^{(k)}+\bar Y^{(k)})/2\\
(\bar X^{(k)}-\bar Y^{(k)})/2
\end{pmatrix},
\]

且

\[
\hat\theta^{(k)}=\frac12(\bar X^{(k)}+\bar Y^{(k)}),
\qquad
\mathcal I_k=4\left(\frac{\sigma^2}{n_{Xk}}+\frac{\sigma^2}{n_{Yk}}\right)^{-1},
\]

与 §3.2.4 完全一致。这个例子说明：**直接公式与一般线性模型不是两套理论，而是同一个估计的两种写法**。

#### 协变量调整

临床试验常用随机区组、分层随机或最小化来平衡基线变量。分析时把分层变量与其他预后因素放进模型，通常可以提高精度。设第 $i$ 位患者的应答为

\[
X_i\sim N\left(\sum_{j=1}^p d_{ij}\beta_j,\ \sigma^2\right),
\qquad i=1,2,\ldots
\tag{3.16}
\]

其中 $d_{i1}=0$ 表示治疗 A、$d_{i1}=1$ 表示治疗 B，其他列是截距、分层变量、基线协变量。第 $k$ 次分析时

\[
\hat\beta^{(k)}=(D^{(k)T}D^{(k)})^{-1}D^{(k)T}X^{(k)},
\qquad
\mathcal I_k=\big[\{(D^{(k)T}D^{(k)})^{-1}\}_{11}\sigma^2\big]^{-1},
\]

\[
Z_k=\hat\beta_1^{(k)}\sqrt{\mathcal I_k}.
\]

**调整一定提高信息吗？** 不一定。$\mathcal I_k$ 由实际的设计矩阵决定；若治疗分配与某个协变量在样本内偶然相关，治疗效应的方差会膨胀，$\mathcal I_k$ 反而下降。看一个教学模拟：$n=120$，等组，真实 $\sigma=1.5$，基线协变量与治疗独立生成。四次分析各含 $30,60,90,120$ 人。未调整时 $\mathcal I_k=n_k/(4\sigma^2)$；调整后的 $\mathcal I_k$ 与未调整值如下：

| 分析 $k$ | $n_k$ | 未调整 $\mathcal I_k$ | 调整后 $\mathcal I_k$ | 比值 |
|---|---:|---:|---:|---:|
| 1 | 30 | 3.3333 | 3.0246 | 0.9074 |
| 2 | 60 | 6.6667 | 6.6336 | 0.9950 |
| 3 | 90 | 10.0000 | 9.9557 | 0.9956 |
| 4 | 120 | 13.3333 | 13.2547 | 0.9941 |

第一次分析时，治疗与基线在 30 人样本内偶然相关（相关系数约 $-0.30$），信息损失约 9%；到 120 人时只剩约 0.6%。这不是“调整有害”，而是提醒：**调整的收益取决于协变量与残差的关系，以及样本内的实际设计矩阵；不能把“调整”当成无条件增益**。预试验分层、平衡分配、预先指定协变量，都是为了把这种偶然性压下去。

> **教学补充：精确核对 (3.14)。** 对上面的数据，直接构造 $X^{(1)}$ 与 $X^{(2)}$ 的交叉协方差，算得
> \[
> \max\big|\operatorname{Cov}(\hat\beta^{(1)},\hat\beta^{(2)})-\operatorname{Var}(\hat\beta^{(2)})\big|=3.2\times10^{-15},
> \]
> 即机器精度。这个恒等式不是近似，而是嵌套设计的代数结果。

> **作者观点**：原书在 §3.3.2 用“随机分组区组设计”“分层”“最小化”三个词概括治疗分配，并强调分析时应建模分层变量与基线协变量。作者没有说“调整总是更好”；他们说的是：**在正确的模型下，治疗效应仍具有典范分布**。

### 3.3.3 相关观测：GLS 仍然给出典范分布

若观测相关，设

\[
X^{(k)}\sim N\big(D^{(k)}\beta,\ \Sigma^{(k)}\sigma^2\big),
\]

其中 $\Sigma^{(k)}$ 与 $\sigma^2$ 已知。广义最小二乘估计为

\[
\hat\beta^{(k)}
=\big(D^{(k)T}\Sigma^{(k)-1}D^{(k)}\big)^{-1}
D^{(k)T}\Sigma^{(k)-1}X^{(k)},
\]

其方差为

\[
\operatorname{Var}\big(\hat\beta^{(k)}\big)
=\big(D^{(k)T}\Sigma^{(k)-1}D^{(k)}\big)^{-1}\sigma^2.
\]

§15.3 的证明对相关情形同样成立：$\{\hat\beta^{(1)},\ldots,\hat\beta^{(K)}\}$ 仍满足 (3.13)(3.14)。于是，对 $H_0:c^T\beta=\gamma$，取

\[
Z_k=\frac{c^T\hat\beta^{(k)}-\gamma}
{\sqrt{\operatorname{Var}(c^T\hat\beta^{(k)})}},
\qquad
\mathcal I_k=\big\{c^T(D^{(k)T}\Sigma^{(k)-1}D^{(k)})^{-1}c\,\sigma^2\big\}^{-1},
\]

仍得到典范联合分布。

关键变化在 $\mathcal I_k$：它不再简单地等于“样本量除以方差”，而是由相关结构、测量时点与设计矩阵共同决定。**相关观测不会破坏典范形式，只会改变信息量的算法。**

### 3.3.4 纵向研究中的斜率：信息量藏在测量时间里

设对患者 $i$ 在时间 $t_{i1},\ldots,t_{ip}$ 重复测量，模型为

\[
X_{ij}=a_i+b_i t_{ij}+\epsilon_{ij},
\qquad
\epsilon_{ij}\sim N(0,\sigma_e^2),
\]

其中斜率 $b_i$ 因患者而异：

\[
b_i\sim N(\mu_{T(i)},\sigma_b^2),
\]

$T(i)\in\{A,B\}$ 是治疗。于是

\[
X_{ij}=a_i+\big(\mu_{T(i)}+\delta_i\big)t_{ij}+\epsilon_{ij},
\qquad
\delta_i\sim N(0,\sigma_b^2).
\]

边际地，

\[
\mathrm E(X_{ij})=a_i+\mu_{T(i)}t_{ij},
\qquad
\operatorname{Var}(X_{ij})=t_{ij}^2\sigma_b^2+\sigma_e^2,
\]

\[
\operatorname{Cov}(X_{ij},X_{ij'})=t_{ij}t_{ij'}\sigma_b^2
\quad(j\ne j').
\]

把同一患者的重复观测排成一块，就得到相关观测的正态线性模型。治疗效应是

\[
\theta=\mu_A-\mu_B,
\qquad
\hat\theta^{(k)}=d_k^T\hat\beta^{(k)},
\quad
d_k=(1,-1,0,\ldots,0)^T.
\]

信息量为

\[
\mathcal I_k=\big\{\operatorname{Var}(d_k^T\hat\beta^{(k)})\big\}^{-1}.
\tag{3.17}
\]

这个公式可以对具体数据矩阵算出数值，但不容易看出它如何依赖“测量了几次、在什么时间测”。Lan、Reboussin & DeMets (1994) 给出了一个更有洞察力的表达式。对患者 $i$ 的 $p_i(k)$ 次测量，最小二乘斜率 $\hat b_i^{(k)}$ 的方差为

\[
V_i(k)=\sigma_b^2+\frac{\sigma_e^2}{\sum_{j=1}^{p_i(k)}(t_{ij}-\bar t_{i\cdot}(k))^2}.
\tag{3.18}
\]

以 $1/V_i(k)$ 为权重，分别对治疗 A、B 的患者斜率取加权平均，得到 $\hat\mu_A^{(k)}$、$\hat\mu_B^{(k)}$。这两个加权平均正是 $\mu_A$、$\mu_B$ 的极大似然估计，于是

\[
\operatorname{Var}\big(\hat\mu_A^{(k)}\big)
=\left\{\sum_{i:T(i)=A}\frac{1}{V_i(k)}\right\}^{-1},
\qquad
\operatorname{Var}\big(\hat\mu_B^{(k)}\big)
=\left\{\sum_{i:T(i)=B}\frac{1}{V_i(k)}\right\}^{-1},
\]

\[
\mathcal I_k=\big\{\operatorname{Var}(\hat\mu_A^{(k)})
+\operatorname{Var}(\hat\mu_B^{(k)})\big\}^{-1}.
\tag{3.19}
\]

**这个公式告诉我们三件事**：

1. 信息随受试者人数增加，但每个人贡献多少取决于 $V_i(k)$。
2. 测量时点越分散，$\sum(t-\bar t)^2$ 越大，$V_i(k)$ 越小，信息越大。把测量集中在同一时间点附近，几乎不增加斜率信息。
3. 若 $\sigma_b^2$ 相对于 $\sigma_e^2$ 很大，增加测量次数的收益有限，因为个体斜率本身的变异占主导；若 $\sigma_e^2$ 很大，增加测量次数、拉长随访时间更有价值。

**一个小型结构核对。** 取 $\sigma_b=0.8$、$\sigma_e=1.0$，两个分析：$k=1$ 有 2 名受试者（A、B 各一），$k=2$ 增加 1 名 A；每人 3 次测量，时间 $0,1,2$。用 GLS 矩阵算得

\[
\mathcal I_1=0.4386,\qquad
\mathcal I_2=0.5848,\qquad
\mathrm{Corr}(Z_1,Z_2)=0.8660,
\]

且

\[
\operatorname{Cov}\big(\hat\theta^{(1)},\hat\theta^{(2)}\big)
=\operatorname{Var}\big(\hat\theta^{(2)}\big)=1.7100.
\]

这正是 (3.14) 的数值体现。这个例子只有 3 名受试者，信息量很小；它的作用是核对结构，不是给样本量。

> **条件提醒**：上述推导假定 $\sigma_b^2$、$\sigma_e^2$ 已知。实践中它们要在研究期间估计；把估计值代入 $\Sigma^{(k)}$ 会带来额外的不确定性。原书在 §3.3.4 末尾指出：若比值 $\sigma_b^2/\sigma_e^2$ 已知，则模型是“方差已知到一个尺度因子”的情形，可用 §4.6 的方法近似处理；若比值也未知，则需要更谨慎。这个细节在第 4、15 章展开。

---

## 3.4 一般应答分布：近似、半参数与稳健方法

### 3.4.1 参数模型：MLE 的渐近典范性

对分布依赖参数 $\beta$ 的一般参数模型，设 $\hat\beta^{(k)}$ 是第 $k$ 次分析的极大似然估计。Jennison & Turnbull (1997a) 证明：在标准 MLE 正则条件下，

\[
\mathrm E\big(\hat\beta^{(k)}\big)\approx\beta,
\qquad
\operatorname{Cov}\big(\hat\beta^{(k_1)},\hat\beta^{(k_2)}\big)
\approx\operatorname{Var}\big(\hat\beta^{(k_2)}\big),
\qquad 1\le k_1\le k_2\le K,
\tag{3.20}
\]

且 $\hat\beta^{(k)}$ 的方差可由 Fisher 信息矩阵之逆相合估计：

\[
\widehat{\operatorname{Var}}\big(\hat\beta^{(k)}\big)
=\mathcal I^{(k)-1}.
\]

于是，参数模型的成组序贯理论与固定样本 MLE 理论有同样广的适用范围：logistic、probit、Poisson 对数线性模型、带非线性链接的正态模型，都可以接入。

但“渐近”二字有代价。条件不是“样本量大于 30”这么简单，而是：

- 每次分析时，MLE 的渐近正态近似要足够好；
- 参数要在每次分析时可估（设计矩阵不满秩、完全分离等会让 MLE 不存在或不稳定）；
- 信息矩阵要可逆，且估计要稳定；
- 早期分析的样本量不能太小，否则第一次看数据时尾部概率可能严重不准。

原书的建议很具体：**成组序贯分析中，第一组观测要足够大，使渐近近似在第一次分析时就站得住**。这句话比“总共够大”更严格，因为第一次分析往往是最容易出问题的地方。

### 3.4.2 进一步的特殊结果：Cox、对数秩、Mantel–Haenszel、$t$ 检验

| 模型/方法 | 用哪个统计量 | 信息量怎么来 | 精确还是渐近 | 主要条件/风险 |
|---|---|---|---|---|
| 正态、方差已知 | $Z_k$ | $1/\operatorname{Var}(\hat\theta^{(k)})$ | 精确 | 独立、正态、方差已知 |
| 正态、方差未知 | 成组序贯 $t$ | 类似 $Z$，但用 $s_k^2$ 代替 $\sigma^2$ | 近似 | 小样本尾部；§4.6、§15.4 |
| 一般参数 MLE | Wald / 得分 | Fisher 信息矩阵 | 渐近 | 每次分析的正则条件；第一组要够大 |
| Cox 比例风险 | 偏似然 MLE | 观测信息矩阵 | 渐近 | 比例风险；偏似然理论 |
| 对数秩 | 对数秩统计量 | 其方差（得分统计量） | 渐近 | 比例风险；事件数足够 |
| Mantel–Haenszel | MH 比值比估计 | MH 方差 | 渐近 | 多个 $2\times2$ 表、共同比值比、表数随样本增加 |

几条值得单独记住的结论：

- **Cox 模型**：比例风险模型是半参数的，极大似然不可行；但最大偏似然估计的序列近似服从与参数 MLE 相同的典范分布。因此 Cox 模型可以像参数模型一样做成组序贯检验（第 17 章）。
- **对数秩**：在比例风险下，累积数据的对数秩统计量序列近似具有得分统计量的典范联合分布；成组序贯对数秩检验是第 4.5 节的内容。
- **Mantel–Haenszel**：当 $2\times2$ 表的数目随样本量增加时，滋扰参数个数也增加，标准 MLE 理论失效；MH 估计的序列仍近似多元正态，协方差结构仍是 (3.1)。第 16.4 节展开。
- **成组序贯 $t$ 检验**：方差未知时，把已知方差的边界“搬”到 $t$ 统计量上，得到的检验只是近似控制 $\alpha$；近似的好坏取决于每组的样本量与自由度。第 4.6 节给出改造方法，第 15.4 节给出理论。

### 3.4.3 渐近近似的边界：什么时候不能直接套

下面这些情形，典范分布可能只是“名义上成立”，实际尾部概率会偏：

1. **第一次分析样本量很小**：正态近似在尾部最差，而边界恰恰看尾部。
2. **二元数据的稀疏事件**：logistic 回归的 MLE 可能不存在或严重偏倚；Wald 统计量的正态近似很差。
3. **生存数据事件数很少**：对数秩的方差估计不稳定，比例风险也可能不成立。
4. **非比例风险**：对数秩仍可计算，但它对“延迟治疗效应”“ crossing hazards”的把握会下降；检验的性质不再由单一 $\theta$ 概括。
5. **信息量是估计的**：把 $\hat{\mathcal I}_k$ 代入边界，会引入额外随机性；若估计依赖治疗效应，还会破坏可预测性。
6. **模型错设**：协变量调整、链接函数、方差结构选错，$\hat\theta$ 的均值或方差会偏，典范分布不再成立。

> **领域共识**：监管指南通常要求成组序贯设计在方案中预先指定边界、信息水平与主要分析方法；若使用渐近方法，需说明样本量/事件数足以支撑近似。模拟研究是检查尾部概率与操作特征的常用手段。原书在第 31 章给出数值计算与模拟的具体做法。

---

## 3.5 Armitage 迭代积分：把 $K$ 重积分拆成 $K-1$ 个一维积分

### 3.5.1 继续域、停止域与停止时间

对一般的成组序贯程序，设 $\mathcal C_1,\ldots,\mathcal C_K$ 是实直线的子集，表示第 $1$ 至 $K$ 次分析的**继续域**：若已进入阶段 $k$，当 $Z_k\notin\mathcal C_k$ 时停止，否则继续到 $k+1$。最终分析取 $\mathcal C_K=\varnothing$，以保证终止。

$\mathcal C_k$ 的补集是第 $k$ 次分析的**停止域**。若停止时只有“接受 $H_0$”与“拒绝 $H_0$”两种行动，则停止域分成 $\mathcal A_k$（接受）与 $\mathcal B_k$（拒绝），三者构成实直线的一个划分：

\[
\mathcal A_k\cup\mathcal B_k\cup\mathcal C_k=\mathbb R,
\qquad
\mathcal A_k,\mathcal B_k,\mathcal C_k\ \text{互不相交}.
\]

第 2 章的所有双侧检验都有

\[
\mathcal A_k=\varnothing,\quad
\mathcal B_k=(-\infty,-a_k)\cup(a_k,\infty),\quad
\mathcal C_k=(-a_k,a_k),
\qquad k=1,\ldots,K-1,
\]

以及

\[
\mathcal A_K=(-a_K,a_K),\quad
\mathcal B_K=(-\infty,-a_K)\cup(a_K,\infty),\quad
\mathcal C_K=\varnothing.
\]

注意最终分析的“继续域为空”，但“接受域”不是空：若 $Z_K$ 落在 $(-a_K,a_K)$，试验在最终分析接受 $H_0$；若落在两尾，拒绝。这个约定在后文的单侧、无效边界、等效性检验中会换形式，但“三个集合构成划分”的结构不变。

停止时间定义为

\[
T=\min\{k:Z_k\notin\mathcal C_k\}.
\tag{3.21}
\]

### 3.5.2 次密度：为什么它不积分为 1

对 $k=1,\ldots,K$，定义

\[
G_k(z;\theta)=\Pr_\theta\{T\ge k,\ Z_k\le z\},
\qquad
g_k(z;\theta)=\frac{\partial}{\partial z}G_k(z;\theta).
\tag{3.22}
\]

$g_k(z;\theta)$ 称为 $Z_k$ 的**次密度**（sub-density）。它不是普通密度，因为“停止发生在第 $k$ 次分析之前”的那部分概率没有被计入。因此

\[
\int_{-\infty}^{\infty}g_k(z;\theta)\,dz
=\Pr_\theta\{T\ge k\},
\]

一般小于 1。$k=1$ 时它等于 1；越往后，缺失的质量越大。

> **常见误解**：把 $g_k$ 当成“$Z_k$ 的密度”去归一化，或者把 $\int g_k$ 当成 1。次密度的“次”字就是提醒：它只覆盖“还活着”的那部分样本空间。

### 3.5.3 递推公式 (3.10)–(3.11)

Armitage、McPherson & Rowe (1969) 给出：

\[
g_1(z;\theta)=\phi\big(z-\theta\sqrt{\mathcal I_1}\big),
\tag{3.23}
\]

且对 $k=2,\ldots,K$，

\[
g_k(z;\theta)
=\int_{\mathcal C_{k-1}}
g_{k-1}(u;\theta)\,
\frac{\sqrt{\mathcal I_k}}{\sqrt{\Delta_k}}\,
\phi\!\left(
\frac{z\sqrt{\mathcal I_k}-u\sqrt{\mathcal I_{k-1}}-\Delta_k\theta}
{\sqrt{\Delta_k}}
\right)du,
\tag{3.24}
\]

其中 $\Delta_k=\mathcal I_k-\mathcal I_{k-1}$，$\phi$ 是标准正态密度。

**推导要点。** 由 (3.3)，得分统计量有独立增量：

\[
S_k-S_{k-1}=Z_k\sqrt{\mathcal I_k}-Z_{k-1}\sqrt{\mathcal I_{k-1}}
\sim N(\theta\Delta_k,\Delta_k).
\]

给定 $Z_{k-1}=u$，有

\[
Z_k\mid Z_{k-1}=u
\sim N\!\left(
\frac{u\sqrt{\mathcal I_{k-1}}+\theta\Delta_k}{\sqrt{\mathcal I_k}},
\ \frac{\Delta_k}{\mathcal I_k}
\right).
\tag{3.25}
\]

把 $Z_k$ 的密度写成 $z$ 的函数，乘以 $g_{k-1}(u)$，再对 $u\in\mathcal C_{k-1}$ 积分，就得到 (3.24)。因子 $\sqrt{\mathcal I_k/\Delta_k}$ 来自从 $S_k$ 到 $Z_k$ 的变量变换（Jacobian $\sqrt{\mathcal I_k}$）与正态密度中的 $\sqrt{\Delta_k}$ 相除。

**为什么这是“一维积分”？** 因为 $g_{k-1}$ 已经把前 $k-1$ 次分析的全部信息压缩成一个一维函数。每次递推只对 $u$ 做一次一维积分，所以总计算量是 $K-1$ 个一维积分，而不是一个 $K$ 重积分。数值实现时，把 $u$ 的继续域离散成网格，用 Simpson 法则或高斯求积即可；第 31 章讨论网格、尾部和误差控制。

> **条件提醒**：积分区间是 $\mathcal C_{k-1}$，不是整条实直线。若误对全直线积分，得到的就不是“首次越界”的次密度，而是“忽略之前停止”的边际密度，错误率会算错。这是实现 Armitage 递推时最常见的错误。

### 3.5.4 阶段概率、功效与期望样本量

有了 $g_k$，所有操作特征都可以写成积分：

\[
\Pr_\theta\{T=k\}
=\int_{\mathcal A_k\cup\mathcal B_k}g_k(z;\theta)\,dz,
\qquad k=1,\ldots,K.
\tag{3.26}
\]

双侧检验中，接受 $H_0$ 的概率为

\[
\Pr_\theta\{\text{接受 }H_0\}
=\sum_{k=1}^K\int_{\mathcal A_k}g_k(z;\theta)\,dz,
\tag{3.27}
\]

拒绝 $H_0$ 的概率（功效函数）为

\[
\Pr_\theta\{\text{拒绝 }H_0\}
=\sum_{k=1}^K\int_{\mathcal B_k}g_k(z;\theta)\,dz.
\tag{3.28}
\]

期望样本量（以阶段数计）为

\[
\mathrm E_\theta(T)=\sum_{k=1}^K k\,\Pr_\theta\{T=k\}.
\tag{3.29}
\]

若每阶段样本量相同，乘以每阶段样本量就是期望人数；若不等，按各阶段的实际样本量加权。

**数值例子：Pocock $K=4$，$c=2.3613$。** 用 (3.23)–(3.24) 算得：

| 阶段 $k$ | $\Pr\{\text{在第 }k\text{ 阶段拒绝}\mid\theta=0\}$ | 条件拒绝概率 | $\Pr\{\text{在第 }k\text{ 阶段拒绝}\mid d=1.5\}$ | 条件拒绝概率 |
|---|---:|---:|---:|---:|
| 1 | 0.01821 | 0.01821 | 0.05449 | 0.05449 |
| 2 | 0.01333 | 0.01358 | 0.06647 | 0.07030 |
| 3 | 0.01021 | 0.01054 | 0.06925 | 0.07878 |
| 4 | 0.00825 | 0.00861 | 0.06896 | 0.08516 |
| 合计 | **0.05000** | — | **0.25917** | — |
| $\mathrm E(T)$ | **3.9085** | — | **3.6343** | — |

这里 $d=1.5$ 是末次分析的漂移 $\theta\sqrt{\mathcal I_K}$，不是临床效应 $\theta$。在 $\theta=0$ 下，四阶段拒绝概率之和正好是 $0.05$；在 $d=1.5$ 下，功效只有 $0.25917$，因为 $1.5$ 远小于该设计的目标漂移（该设计在 $\delta=0.2$ 时目标漂移约为 $3.53$）。$\mathrm E(T)$ 在 $\theta=0$ 时接近 4（大多数试验走到最后），在 $d=1.5$ 时降到 3.63（有一部分提前拒绝）。

> **读表要点**：条件拒绝概率 = 阶段拒绝概率 / 之前未拒绝的概率。它回答“如果已经走到这一步，这一步拒绝的机会有多大”。在 $\theta=0$ 下它随阶段略降；在 $d=1.5$ 下它随阶段上升。两种 pattern 都说明：**不能把每个阶段的边际 $\alpha'$ 当作条件拒绝概率**。

### 3.5.5 似然比恒等式 (3.12)

Emerson & Fleming (1990) 指出：

\[
g_k(z;\theta)
=g_k(z;0)\,
\exp\!\left(\theta z\sqrt{\mathcal I_k}
-\frac{\theta^2\mathcal I_k}{2}\right),
\qquad k=1,\ldots,K.
\tag{3.30}
\]

这就是原书式 (3.12)。它对 $k=1$ 显然成立（正态密度指数配方）；若对 $k-1$ 成立，代入 (3.24) 并整理指数项，可推出对 $k$ 成立，故由归纳法得证。

**用途**：

- 只需在 $\theta=0$ 处算一次次密度，就能用指数重加权得到任意 $\theta$ 下的次密度与功效；不必对每个 $\theta$ 重新递推。
- 在模拟研究中，若已从 $\theta=0$ 生成样本路径，可用似然比权重估计其他 $\theta$ 下的操作特征（重要性抽样）。
- 它是 Siegmund (1985) 所称“似然比恒等式”的一个例子；第 9 章在停止后推断中还会用到。

**数值核对。** 对 Pocock $K=4$、$c=2.3613$、$\theta=0.3$，在四个阶段的网格上计算两边之差，最大绝对误差分别为

\[
1.1\times10^{-16},\quad
3.9\times10^{-16},\quad
5.6\times10^{-16},\quad
7.2\times10^{-16},
\]

即机器精度。

### 交互演示：图 3.2 次密度与阶段概率

下图画出 Pocock 或 OBF 设计在 $K=4$ 时的四条次密度 $g_1,\ldots,g_4$。拖动末次漂移 $d=\theta\sqrt{\mathcal I_K}$，可以看到：随着 $d$ 增大，早期阶段的曲线向右移动、尾部变厚，后期阶段的曲线因“前面已经停止”而失去质量。

```html
<div class="viz" data-viz id="viz-03-subdens">
  <div class="viz-head">
    <p class="viz-title">图 3.2　次密度 $g_k(z;\theta)$ 与阶段拒绝概率（教学重绘）</p>
    <p class="viz-sub">$K=4$，$\alpha=0.05$（双侧），$\delta=0.2$、power $=0.9$。横轴是 $Z$ 值，纵轴是次密度；每条曲线只画在对应的继续域 $(-c_k,c_k)$ 内。曲线下面积等于 $\Pr(T\ge k)$，不是 1。浏览器内用式 (3.23)–(3.24) 实时递推。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v3-theta">末次漂移 $d=\theta\sqrt{\mathcal I_K}$ <output id="v3-theta-out">3.5</output></label>
        <input type="range" id="v3-theta" min="0" max="4" step="0.1" value="3.5">
      </div>
      <div class="ctl">
        <label for="v3-family">边界族</label>
        <select id="v3-family">
          <option value="Pocock">Pocock（常数边界）</option>
          <option value="OBF">O'Brien–Fleming</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v3-subchart" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v3-subreadout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>阶段 1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>阶段 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>阶段 3</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>阶段 4</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v3-subchart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var thEl = document.getElementById("v3-theta");
    var famEl = document.getElementById("v3-family");
    var thOut = document.getElementById("v3-theta-out");
    var read = document.getElementById("v3-subreadout");

    function draw() {
      var d = +thEl.value;
      var fam = famEl.value;
      thOut.textContent = d.toFixed(1);
      var K = 4;
      var res = S.informationForPower(K, 0.05, fam, 0.2, 0.9, 161);
      var t = S.equalTimes(K);
      var sd = S.subDensities(res.bounds, t, d, 161);
      var p = S.subDensityProbs(sd, res.bounds, t);
      var yMax = 0;
      sd.forEach(function (s) { s.g.forEach(function (v) { if (v > yMax) yMax = v; }); });
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 16, right: 22, bottom: 46, left: 72 },
        xLabel: "Z 值",
        yLabel: "次密度 g_k",
        xDomain: [-5, 5],
        yDomain: [0, yMax * 1.08],
        xTicks: 6,
        yTicks: 5
      });
      chart.setScales([-5, 5], [0, yMax * 1.08]).axes();
      for (var k = 0; k < K; k++) {
        var pts = sd[k].z.map(function (z, i) { return [z, sd[k].g[i]]; });
        chart.line(pts, { color: "var(--series-" + (k + 1) + ")", width: 2.1 });
      }
      chart.hline(0, { color: "var(--line-strong)", dash: "4 4" });
      var theta = d / Math.sqrt(res.IK);
      var rows = p.reject.map(function (r, k) {
        var prev = 1 - p.reject.slice(0, k).reduce(function (a, b) { return a + b; }, 0);
        var cond = k === 0 ? r : (prev > 0 ? r / prev : 0);
        return "<li>阶段 " + (k + 1) + "：拒绝概率 <b>" + r.toFixed(5) +
          "</b>；条件拒绝概率 <b>" + cond.toFixed(5) + "</b></li>";
      }).join("");
      read.innerHTML = "<p><b>" + fam + "，K = 4</b>；末次漂移 $d$ = " + d.toFixed(1) +
        "，对应临床效应 $\\theta=d/\\sqrt{\\mathcal I_K}$ = " + theta.toFixed(4) +
        "；$\\mathcal I_K$ = " + res.IK.toFixed(1) + "。</p><ul>" + rows +
        "</ul><p>总拒绝概率（功效）= <b>" + p.power.toFixed(5) +
        "</b>；$\\mathrm E(T)$ = <b>" + p.en.toFixed(4) +
        "</b>。曲线下面积是 $\\Pr(T\\ge k)$，所以越往后越小；这正是“次密度”的含义。</p>";
    }
    thEl.addEventListener("input", draw);
    famEl.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：

1. 在 $d=0$ 时，四条曲线都以 0 为中心；阶段越靠后，曲线越窄（信息越大），但面积越小（前面已经停止）。
2. 在 $d$ 接近设计目标（约 3.5）时，曲线整体右移；早期阶段的右尾变厚，后期阶段的面积明显缩小。
3. 把 $d$ 调到 0，读出总拒绝概率应接近 0.05；调到 3.5 左右，应接近 0.9。这两个读数是检验递推实现是否正确的“手算级”检查。
4. 改变边界族（Pocock/OBF）会改变每条曲线的截断点与形状；OBF 早期边界更严，所以早期次密度的面积更小。

---

## 3.6 小结：什么时候可以套用本章的结论

拿到一个新终点，按下面的清单逐条检查：

1. **估计量**：$\hat\theta^{(k)}$ 是否估计同一个 $\theta$？它的定义是否只依赖第 $k$ 次分析前的数据？
2. **方差**：$\operatorname{Var}(\hat\theta^{(k)})$ 是否可算？它是在“没有提前停止”的边际意义下定义的吗？
3. **联合正态**：$(\hat\theta^{(1)},\ldots,\hat\theta^{(K)})$ 是否联合正态？精确（正态线性模型）还是渐近（MLE、Cox、对数秩）？
4. **协方差**：是否有 $\operatorname{Cov}(\hat\theta^{(k_1)},\hat\theta^{(k_2)})=\operatorname{Var}(\hat\theta^{(k_2)})$？这通常等价于“嵌套估计”的投影性质。
5. **可预测性**：$\mathcal I_k$ 是否只依赖第 $k$ 次分析前的数据，而不依赖 $Z_1,\ldots,Z_{k-1}$？
6. **尺度**：选 $Z$ 做设计、$S$ 做布朗运动直觉、$\hat\theta$ 做报告；三者用 (3.4) 换算。
7. **计算**：用 (3.23)–(3.24) 递推；检查积分区间是继续域，检查次密度面积不是 1。

如果 1–5 全部成立，第 2 章的 Pocock/OBF 边界、第 4 章的一般应用、第 8 章的错误消耗、第 9–10 章的停止后推断，都可以直接搬过来。若第 3 或第 4 条只是渐近成立，需要检查样本量、事件数与早期分析的稳定性；若第 5 条不成立，则进入自适应设计的领域，需要组合检验或条件错误函数。

---

## 案例：纵向斜率终点的信息量与样本量（教学构造）

> **数据性质**：本案例的方差分量、效应量与测量时点均为教学设定，不是原书数据，也不构成任何临床试验建议。

### 背景

某研究比较两种治疗对患者功能评分变化率的影响。每位患者在 $t=0,1,2$ 年（或 $0,2,4$ 年）重复测量，模型为

\[
X_{ij}=a_i+b_i t_{ij}+\epsilon_{ij},
\qquad
b_i\sim N(\mu_{T(i)},\sigma_b^2),
\qquad
\epsilon_{ij}\sim N(0,\sigma_e^2).
\]

取 $\sigma_b=0.8$、$\sigma_e=1.0$，希望检测的斜率差为 $\delta=0.3$（单位/年），双侧 $\alpha=0.05$，power $=0.9$，$K=3$ 次等距分析，等组分配。

### 问题 1：两种测量时点，信息量差多少？

由 (3.18)，

\[
V_i=\sigma_b^2+\frac{\sigma_e^2}{\sum_j(t_{ij}-\bar t_i)^2}.
\]

对 $t=(0,1,2)$，$\sum(t-\bar t)^2=2$，所以

\[
V_i=0.64+\frac{1}{2}=1.14.
\]

对 $t=(0,2,4)$，$\sum(t-\bar t)^2=8$，所以

\[
V_i=0.64+\frac{1}{8}=0.765.
\]

在等组、每人测量次数相同的设计下，每名受试者贡献的信息为 $1/(4V_i)$：

\[
\mathcal I_{\text{per subject}}(0,1,2)=\frac1{4\times1.14}=0.2193,
\qquad
\mathcal I_{\text{per subject}}(0,2,4)=\frac1{4\times0.765}=0.3268.
\]

后者是前者的 $1.49$ 倍。**把测量时点拉开，比单纯增加测量次数更能提高斜率信息**，因为斜率信息来自时间跨度，而不是重复次数本身。

### 问题 2：固定样本各需要多少人？

固定样本所需信息为

\[
\mathcal I_f=\left(\frac{z_{0.975}+z_{0.9}}{\delta}\right)^2
=\left(\frac{1.9600+1.2816}{0.3}\right)^2
=116.75.
\]

于是

\[
n_f(0,1,2)=\frac{116.75}{0.2193}=532.4,
\qquad
n_f(0,2,4)=\frac{116.75}{0.3268}=357.3.
\]

取整后约 533 人与 358 人。仅改变测量时点，固定样本量减少约 33%。

### 问题 3：成组序贯设计要多少人？

对 $K=3$、$\alpha=0.05$、power $=0.9$，用第 2 章的边界与本章的递推：

| 测量时点 | 设计 | $\mathcal I_K$ | 最大总人数 | 实际功效 | $\mathrm E[N\mid\delta]$ |
|---|---|---:|---:|---:|---:|
| $0,1,2$ | Pocock | 134.33 | 618 | 0.9026 | 385.7 |
| $0,1,2$ | OBF | 118.63 | 546 | 0.9026 | 428.1 |
| $0,2,4$ | Pocock | 134.33 | 414 | 0.9021 | 258.6 |
| $0,2,4$ | OBF | 118.63 | 366 | 0.9023 | 287.1 |

（人数按每阶段等组、向上取整到偶数；实际功效略高于 0.9，是取整的結果。）

### 问题 4：Pocock 最大人数更大，为什么期望人数更小？

在 $\delta=0.3$ 下，Pocock 的常数边界在早期更容易越界，所以更多试验在第二阶段就停止；虽然它的最大人数（618）高于 OBF（546），但期望人数（385.7）反而低于 OBF（428.1）。这是第 2 章“最大样本量 vs 期望样本量”权衡的延续：**Pocock 用更大的最坏情况换取更早的平均停止；OBF 用更小的最坏情况换取更保守的早期停止**。

### 问题 5：如果方差分量未知，会怎样？

(3.18) 中的 $V_i$ 依赖 $\sigma_b^2$、$\sigma_e^2$。实践中要在研究期间估计它们，再把估计值代入 $\Sigma^{(k)}$。这会带来两个后果：

1. $\mathcal I_k$ 本身变成估计量，边界所依据的“信息水平”不再精确；
2. 若方差估计依赖治疗效应（例如用未盲的数据估计），可预测性可能被破坏。

原书建议：若比值 $\sigma_b^2/\sigma_e^2$ 已知，可把问题化为“方差已知到一个尺度因子”的情形，用 §4.6 的近似方法；若比值也未知，则需要更谨慎，必要时用模拟检查操作特征。

### 问题 6：测量时点可以看期中结果再改吗？

不可以直接改。若“第 2 次分析后把后续测量时点拉长”是根据观察到的斜率差决定的，那么 $\mathcal I_2$ 之后的信息水平依赖 $Z_1,Z_2$，(3.1) 的可预测性前提被破坏。此时需要第 22–24 章的自适应设计方法（组合检验、条件错误函数），不能直接套用固定信息序列的边界。

> **本案例的结论**：信息量不是“人数”的同义词。对纵向斜率终点，测量时点、测量次数、个体斜率变异与残差方差共同决定 $\mathcal I_k$；把这些算清楚，才能把成组序贯设计做对。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 3.1　平行设计的协方差</div>
<p>设两治疗组独立，方差分别为 $\sigma_A^2$、$\sigma_B^2$，第 $k$ 次分析的累积样本量为 $n_{Ak}$、$n_{Bk}$。令 $\theta=\mu_A-\mu_B$，$\mathcal I_k=(\sigma_A^2/n_{Ak}+\sigma_B^2/n_{Bk})^{-1}$，$Z_k=(\bar X_A^{(k)}-\bar X_B^{(k)})\sqrt{\mathcal I_k}$。证明对 $k_1\le k_2$，$\operatorname{Cov}(Z_{k_1},Z_{k_2})=\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$。</p>
<details><summary>展开答案</summary>
<div><p>先写协方差：</p>
\[
\operatorname{Cov}(Z_{k_1},Z_{k_2})
=\left(\frac{n_{Ak_1}\sigma_A^2}{n_{Ak_1}n_{Ak_2}}
+\frac{n_{Bk_1}\sigma_B^2}{n_{Bk_1}n_{Bk_2}}\right)
\sqrt{\mathcal I_{k_1}\mathcal I_{k_2}}.
\]
<p>括号内等于</p>
\[
\frac{\sigma_A^2}{n_{Ak_2}}+\frac{\sigma_B^2}{n_{Bk_2}}
=\mathcal I_{k_2}^{-1}.
\]
<p>所以协方差为 $\mathcal I_{k_2}^{-1}\sqrt{\mathcal I_{k_1}\mathcal I_{k_2}}=\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$。关键点是：早期估计与后期估计的协方差等于后期估计的方差，因为后期估计包含了早期数据。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.2　单总体的三种尺度</div>
<p>设 $X_i\sim N(\mu,\sigma^2)$ 独立，$\sigma=2$，第 $k$ 次分析有 $n_k=(20,40,60)$ 个观测，检验 $H_0:\mu=0$。求 $\mathcal I_k$、$\operatorname{Corr}(Z_1,Z_3)$，并把 $Z$ 尺度的边界 $c_3=2.0$ 换算成 $\hat\mu$ 尺度与 $S$ 尺度的边界。</p>
<details><summary>展开答案</summary>
<div><p>$\mathcal I_k=n_k/\sigma^2=n_k/4$，所以 $\mathcal I=(5,10,15)$。$\operatorname{Corr}(Z_1,Z_3)=\sqrt{5/15}=0.5774$。</p>
<p>$\hat\mu$ 尺度：$c_3/\sqrt{\mathcal I_3}=2/\sqrt{15}=0.5164$。$S$ 尺度：$c_3\sqrt{\mathcal I_3}=2\sqrt{15}=7.7460$。</p>
<p>解释：$\hat\mu$ 边界是“均值离 0 多远”，$S$ 边界是“样本和离 0 多远”；两者与 $Z$ 边界描述同一个拒绝域。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.3　配对与平行的比较</div>
<p>设单个观测方差 $\sigma^2=1$，配对内相关系数 $\rho=0.5$。比较 $n$ 对配对设计（共 $2n$ 人）与 $2n$ 人的平行设计（等组）的信息量。配对在什么条件下优于平行？</p>
<details><summary>展开答案</summary>
<div><p>配对差值方差 $\tilde\sigma^2=2(1-\rho)\sigma^2=2(0.5)(1)=1$，所以 $\mathcal I_{\text{paired}}=n/1=n$。</p>
<p>平行设计总人数 $2n$，等组，$\mathcal I_{\text{parallel}}=(2n)/(4\sigma^2)=2n/4=n/2$。配对信息是平行的 $2$ 倍。</p>
<p>一般地，$\mathcal I_{\text{paired}}/\mathcal I_{\text{parallel}}=1/(1-\rho)$。当 $\rho>0$ 时配对更优；$\rho=0$ 时相同；$\rho<0$ 时更差。实际还要考虑配对成本与无法配对的患者。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.4　交叉试验的周期效应</div>
<p>在两周期交叉试验中，$X_i\sim N(\theta+\phi,\sigma^2)$（先 A）、$Y_i\sim N(\theta-\phi,\sigma^2)$（先 B）。证明 $\hat\theta=(\bar X+\bar Y)/2$ 的均值是 $\theta$，方差为 $\sigma^2/(4n_X)+\sigma^2/(4n_Y)$，并说明 $\phi$ 为什么抵消。</p>
<details><summary>展开答案</summary>
<div><p>$\mathrm E(\hat\theta)=\frac12[(\theta+\phi)+(\theta-\phi)]=\theta$。方差为 $\frac14[\sigma^2/n_X+\sigma^2/n_Y]$。</p>
<p>周期效应在 $\bar X$ 中以 $+\phi$ 出现、在 $\bar Y$ 中以 $-\phi$ 出现，取平均后抵消。这个抵消依赖“两个序列的受试者都按计划入组、且模型可加”；若有携带效应或治疗×周期交互，$\phi$ 不再简单抵消。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.5　线性模型的嵌套协方差</div>
<p>设 $X^{(1)}$ 是前 $n_1$ 个独立观测，$X^{(2)}$ 是在其后追加 $n_2-n_1$ 个观测得到的全样本，设计矩阵分别为 $D^{(1)}$、$D^{(2)}$，且 $D^{(1)}$ 是 $D^{(2)}$ 的前 $n_1$ 行。证明 $\operatorname{Cov}(\hat\beta^{(1)},\hat\beta^{(2)})=\operatorname{Var}(\hat\beta^{(2)})$。</p>
<details><summary>展开答案</summary>
<div><p>记 $A_k=(D^{(k)T}D^{(k)})^{-1}$。有 $\hat\beta^{(1)}=A_1D^{(1)T}X^{(1)}$，$\hat\beta^{(2)}=A_2D^{(2)T}X^{(2)}$。由于观测独立，$\operatorname{Cov}(X^{(1)},X^{(2)})=\sigma^2[I_{n_1}\ 0]$，于是</p>
\[
\operatorname{Cov}(\hat\beta^{(1)},\hat\beta^{(2)})
=A_1D^{(1)T}\operatorname{Cov}(X^{(1)},X^{(2)})D^{(2)}A_2
=\sigma^2A_1D^{(1)T}D^{(1)}A_2
=\sigma^2A_2,
\]
<p>最后一步用了 $D^{(1)T}D^{(1)}=A_1^{-1}$。而 $\sigma^2A_2=\operatorname{Var}(\hat\beta^{(2)})$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.6　协变量调整的收益与代价</div>
<p>某试验等组分配，基线协变量在样本内与治疗分配偶然相关。有人说“调整基线一定提高信息量”。这句话对吗？请用 $\mathcal I_k=[\{(D^TD)^{-1}\}_{11}\sigma^2]^{-1}$ 解释。</p>
<details><summary>展开答案</summary>
<div><p>不对。$\mathcal I_k$ 由实际设计矩阵决定。若治疗与基线在样本内相关，$(D^TD)^{-1}_{11}$ 会变大，治疗效应的方差膨胀，$\mathcal I_k$ 下降。调整的潜在收益来自“残差方差 $\sigma^2$ 变小”；但如果协变量与治疗偶然强相关，这个收益可能被方差膨胀抵消，甚至净损失。</p>
<p>正确说法：调整是否提高信息，取决于协变量与残差的关系、样本内的平衡程度、以及模型是否正确。预试验分层、平衡分配、预先指定协变量，都是为了降低这种偶然性。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.7　纵向斜率的信息</div>
<p>在随机斜率模型中，$\sigma_b=0.8$、$\sigma_e=1.0$。比较测量时点 $(0,1,2)$ 与 $(0,2,4)$ 的 $V_i$ 与每名受试者信息 $1/(4V_i)$。若固定样本所需信息为 $116.75$，两种时点各需多少总人数？</p>
<details><summary>展开答案</summary>
<div><p>$(0,1,2)$：$\sum(t-\bar t)^2=2$，$V=0.64+1/2=1.14$，每名受试者信息 $1/(4\times1.14)=0.2193$，$n=116.75/0.2193=532.4$。</p>
<p>$(0,2,4)$：$\sum(t-\bar t)^2=8$，$V=0.64+1/8=0.765$，每名受试者信息 $1/(4\times0.765)=0.3268$，$n=116.75/0.3268=357.3$。</p>
<p>拉开测量时点使所需人数减少约 33%。原因：斜率信息来自时间跨度，$\sum(t-\bar t)^2$ 越大，个体斜率估计越精确。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.8　$K=2$ 的 Armitage 递推</div>
<p>设 $K=2$，边界为 $\pm c$，信息水平 $\mathcal I_1<\mathcal I_2$。写出 $g_1(z;\theta)$ 与 $g_2(z;\theta)$ 的表达式，并说明为什么 $\int g_2(z;\theta)dz=\Pr(T\ge2)=1-\Pr(|Z_1|>c)$。</p>
<details><summary>展开答案</summary>
<div><p>$g_1(z;\theta)=\phi(z-\theta\sqrt{\mathcal I_1})$。</p>
\[
g_2(z;\theta)=\int_{-c}^{c}\phi(u-\theta\sqrt{\mathcal I_1})
\frac{\sqrt{\mathcal I_2}}{\sqrt{\Delta_2}}
\phi\!\left(\frac{z\sqrt{\mathcal I_2}-u\sqrt{\mathcal I_1}-\Delta_2\theta}{\sqrt{\Delta_2}}\right)du.
\]
<p>对 $z$ 积分，内层正态密度积分为 1，剩下 $\int_{-c}^{c}\phi(u-\theta\sqrt{\mathcal I_1})du=\Pr(|Z_1|\le c)=1-\Pr(|Z_1|>c)$。所以 $g_2$ 的面积是“继续到第 2 次分析”的概率，不是 1。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.9　似然比恒等式</div>
<p>对 $K=2$，直接用 $g_2(z;\theta)$ 的表达式验证 $g_2(z;\theta)=g_2(z;0)\exp(\theta z\sqrt{\mathcal I_2}-\theta^2\mathcal I_2/2)$。提示：把两个正态密度的指数项合并，利用 $u$ 的积分在两边相同。</p>
<details><summary>展开答案</summary>
<div><p>把 $g_2(z;\theta)$ 的被积函数写成</p>
\[
\phi(u-\theta\sqrt{\mathcal I_1})
\phi\!\left(\frac{z\sqrt{\mathcal I_2}-u\sqrt{\mathcal I_1}-\Delta_2\theta}{\sqrt{\Delta_2}}\right).
\]
<p>对 $\theta=0$ 的对应项，指数中多出</p>
\[
\theta z\sqrt{\mathcal I_2}-\frac{\theta^2\mathcal I_2}{2}
\]
<p>与 $u$ 无关；因此可以把它提到积分号外。两边的 $u$ 积分完全相同，约去后即得恒等式。一般 $k$ 由归纳法。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.10　可预测性的反例</div>
<p>假设有人在第 1 次分析后，根据 $Z_1$ 的大小决定第 2 次分析的样本量，使得 $\mathcal I_2=\mathcal I_1+cZ_1^2$（$c>0$）。解释为什么 (3.1) 不再成立，以及为什么不能直接用固定信息序列的 Pocock 边界控制 $\alpha$。</p>
<details><summary>展开答案</summary>
<div><p>因为 $\mathcal I_2$ 依赖 $Z_1$，而 $Z_2$ 的均值 $\theta\sqrt{\mathcal I_2}$ 与方差 1 的条件分布会在给定 $Z_1$ 时改变；$(Z_1,Z_2)$ 的联合分布不再是 (3.1) 的多元正态，协方差 $\sqrt{\mathcal I_1/\mathcal I_2}$ 也不再是常数（它随机）。</p>
<p>固定信息序列的边界 $c_1,c_2$ 是在 $\mathcal I_2$ 已知且与 $Z_1$ 独立的条件下推导的；若 $\mathcal I_2$ 随 $Z_1$ 增大，第 2 次分析的拒绝概率会被系统性改变，总 $\alpha$ 可能膨胀或收缩。正确做法是使用组合检验、条件错误函数或第 22–24 章的自适应方法，在设计中显式处理这种依赖。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 典范联合分布 | canonical joint distribution | (3.1) 的三条性质；全书地基 |
| 信息水平 | information level | $\mathcal I_k$，估计量方差之倒数 |
| 信息分数 | information fraction | $t_k=\mathcal I_k/\mathcal I_K$ |
| 边际分布 | marginal distribution | 不施加停止规则时的联合分布 |
| 条件分布 | conditional distribution | 给定已继续到第 $k$ 次分析后的分布 |
| 停止规则 | stopping rule | 由继续域/停止域定义的规则 |
| 继续域 | continuation region | $\mathcal C_k$；$Z_k\in\mathcal C_k$ 则继续 |
| 停止域 | stopping region | $\mathcal C_k$ 的补集 |
| 接受域 | acceptance region | $\mathcal A_k$；停止并接受 $H_0$ |
| 拒绝域 | rejection region | $\mathcal B_k$；停止并拒绝 $H_0$ |
| 停止时间 | stopping time | $T=\min\{k:Z_k\notin\mathcal C_k\}$ |
| 次密度 | sub-density | $g_k$；积分等于 $\Pr(T\ge k)$，不是 1 |
| 得分统计量 | score statistic | $S_k=Z_k\sqrt{\mathcal I_k}$ |
| Wald 统计量 | Wald statistic | 标准化估计 $Z_k$ |
| Fisher 信息量 | Fisher information | 方差之倒数；矩阵情形为信息矩阵 |
| 设计矩阵 | design matrix | $D^{(k)}$；把参数映射到均值 |
| 广义最小二乘 | generalized least squares | GLS；用 $\Sigma^{-1}$ 加权 |
| 随机效应 | random effects | 个体斜率/截距的随机部分 |
| 偏似然 | partial likelihood | Cox 模型的估计基础 |
| 对数秩检验 | log-rank test | 生存数据的两组比较 |
| Mantel–Haenszel 估计 | Mantel–Haenszel estimate | 分层 $2\times2$ 表的合并比值比 |
| 布朗运动 | Brownian motion | 连续时间独立正态增量过程 |
| 独立增量 | independent increments | 不相交区间的增量独立 |
| Markov 过程 | Markov process | 给定现在，未来与过去无关 |
| 可预测 | predictable | $\mathcal I_k$ 只依赖第 $k$ 次分析前的数据 |
| Armitage 迭代积分 | Armitage's iterated integrals | (3.23)–(3.24) 的递推 |
| 似然比恒等式 | likelihood ratio identity | (3.30)；用 $\theta=0$ 的次密度重加权 |

## 易错点

1. **把 (3.1) 当成“停止后的分布”。** 它是未施加停止规则时的边际分布；停止后的条件分布不同。错误概率是在边际分布上对继续域积分。
2. **把 $\operatorname{Cov}(Z_{k_1},Z_{k_2})$ 写成 $\mathcal I_{k_1}/\mathcal I_{k_2}$。** 是平方根，不是比值。
3. **把 $S_k$ 的方差写成 $\Delta_k$。** $S_k$ 的方差是 $\mathcal I_k$；增量 $S_k-S_{k-1}$ 的方差才是 $\Delta_k$。
4. **把 $\mathcal I_k$ 当成样本量。** 信息量是方差之倒数；同样的样本量，不同设计、不同相关结构、不同测量时点会给出不同信息。
5. **用观测到的治疗效应决定 $\mathcal I_k$。** 这会破坏可预测性；固定信息序列的边界不再保证 $\alpha$。
6. **把“调整协变量”当成无条件增益。** 样本内治疗与协变量偶然相关时，$\mathcal I_k$ 可能下降。
7. **配对/交叉设计把“受试者数”当成“信息单位”。** 配对的信息单位是对子，交叉的信息单位是受试者（两个周期），不是单个观测。
8. **忽略交叉设计的携带效应与治疗×周期交互。** 这些假定不成立时，$\hat\theta$ 的均值或方差会变，典范分布可能失效。
9. **把渐近典范分布当成精确分布。** 第一次分析样本量小、事件稀疏、MLE 不稳定时，尾部概率可能偏。
10. **在 Armitage 递推中对整条实直线积分。** 必须只对继续域 $\mathcal C_{k-1}$ 积分；否则算的是边际密度，不是次密度。
11. **把次密度归一化。** $g_k$ 的积分是 $\Pr(T\ge k)$，不是 1；不要除以它的面积。
12. **忘记 (3.24) 中的因子 $\sqrt{\mathcal I_k/\Delta_k}$。** 它来自 $S_k\to Z_k$ 的变量变换；漏掉会让次密度尺度错误。
13. **把 $\hat\theta$ 尺度与 $Z$ 尺度的边界混用。** 换算关系是 $c_k/\sqrt{\mathcal I_k}$ 与 $c_k\sqrt{\mathcal I_k}$；方向不要弄反。
14. **在自适应设计中直接套固定信息序列的边界。** 若 $\mathcal I_k$ 依赖过去的 $Z$，需要组合检验或条件错误函数。

## 原书问题记录

本章未发现原书公式或数值错误。译本 `chapter14.html` 的公式 OCR 有若干乱码，已按英文 PDF 逐式校对，例如：

- 式 (3.2) 中 $\operatorname{Cov}(\hat\theta^{(k_1)},\hat\theta^{(k_2)})$ 的上下标在译本中有缺失；
- 式 (3.5) 的括号在译本中被拆散；
- 式 (3.11) 的积分变量与根号在译本中有断行；
- §3.3.4 中 $\sigma_b^2/\sigma_e^2$ 的比值在译本中出现多余的帽号。

这些是译本排版/OCR 问题，不是原书错误；讲义中的公式以英文 PDF 为准。原书图 3.1 只有 $Z$ 与 $S$ 两个面板，本讲补充了 $\hat\theta$ 面板，属于教学增补，不声称是原图。

## 复习清单

- [ ] 我能不看书画出 (3.1) 的三条性质，并解释每条的作用。
- [ ] 我能用一句话说清“边际分布”与“条件分布”的区别。
- [ ] 我能写出 $\hat\theta^{(k)}$、$Z_k$、$S_k$ 的均值、方差、协方差。
- [ ] 我能把 $Z$ 边界换算成 $\hat\theta$ 边界与 $S$ 边界。
- [ ] 我能解释为什么 $\{S_k\}$ 有独立增量，以及为什么三个过程都是 Markov。
- [ ] 我能用平行设计的协方差公式推出 $\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$。
- [ ] 我能说出配对设计的信息单位与 $\tilde\sigma^2=2(1-\rho)\sigma^2$ 的来源。
- [ ] 我能写出交叉试验的 $\hat\theta$、$\mathcal I_k$，并解释周期效应为什么抵消。
- [ ] 我能写出正态线性模型的 $\hat\beta^{(k)}$、$\operatorname{Var}$、(3.13)(3.14)。
- [ ] 我能解释 (3.14) 的“嵌套/投影”直觉。
- [ ] 我能从 $D^{(k)}$ 提取 $\beta_1$ 或 $c^T\beta$ 的 $\mathcal I_k$。
- [ ] 我能说明协变量调整什么时候提高、什么时候降低 $\mathcal I_k$。
- [ ] 我能写出 GLS 估计与相关观测的 $\mathcal I_k$。
- [ ] 我能用 $V_i(k)$ 公式计算纵向斜率模型的信息量。
- [ ] 我能说出“测量时点拉开”为什么提高斜率信息。
- [ ] 我能列出参数 MLE、Cox、对数秩、MH、$t$ 检验的渐近条件。
- [ ] 我能说出至少三个“渐近近似可能失效”的情形。
- [ ] 我能定义继续域、停止域、停止时间与次密度。
- [ ] 我能写出 $g_1$ 与 $g_k$ 的递推，并解释积分区间为什么是 $\mathcal C_{k-1}$。
- [ ] 我能用次密度算阶段概率、功效与 $\mathrm E(T)$。
- [ ] 我能解释次密度为什么不是普通密度。
- [ ] 我能陈述并证明 $K=2$ 的似然比恒等式。
- [ ] 我能用“五步验算”检查一个新终点能否接入典范框架。
- [ ] 我能解释为什么自适应设计不能直接套固定信息序列的边界。

> **下一讲**：[第 4 章　双侧检验：一般性应用](04-two-sided-applications.html) —— 把本章的典范分布用到不等信息增量、二元数据、对数秩与成组序贯 $t$ 检验；第 4 章的译本不完整，写下一讲前会回英文 PDF 补读印刷页 77–81。
