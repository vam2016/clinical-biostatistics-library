# 第 22 章　从成组序贯设计到自适应设计：灵活的样本量重新评估

> **本讲依据**：原书第 22 章，印刷页 414–424（PDF 物理页 439–449）。译本 `chapter33.html` 页首标的「原书第 439–449 页」是 PDF 物理页，不是印刷页；本讲引用一律用印刷页。
>
> 书中公式 (22.1)–(22.6)、表 22.1–22.2、图 22.1–22.3 按原书转述并独立复算；凡标「教学构造」的模拟、图表与案例，都是讲解需要而构造，不是原书数据。作者观点、领域共识与教学补充在文中分开标注。
>
> 本讲有一个重要的复算发现：书中 §22.3.3 说内部信息自适应设计在 $\theta=0.7\delta$ 处的总体功效为 $0.880$，但按书中自己的样本量规则逐路径积分得到 $0.8279$。$0.880$ 恰好等于把目标条件功效 $0.9$ 当作每个继续路径的实际条件功效再汇总（$0.9\times0.9012+0.0678=0.8789$）。详见 §22.3.4 与「原书与译本问题记录」第 99 条。

## 学习目标

读完这一讲，你应该能够：

1. 说清「基于疗效数据的样本量重评估」与「信息监查」的区别，并各举一个临床试验场景。
2. 用两阶段例子复现信息量依赖 $Z_1$ 时的 Ⅰ 类错误膨胀：$\mathrm{E}(Z_2)=0.0314$，$\Pr\{Z_2>1.96\}=0.0287$。
3. 写出阶段 Z 值 $Z^{(k)}$ 与计划权重 $w_k$ 的定义 (22.1)–(22.2)，并说明为什么 $\sum_{j\le k}w_j^2=I_k/I_K$。
4. 把累积统计量 $Z_k$ 写成阶段 Z 值的加权平均 (22.3)，并用一个三阶段小例子手算验证。
5. 用观测信息量 $I_k^*$ 计算 $Z^{(k)}$，再用固定计划权重构造组合统计量 $\tilde Z_k$ (22.4)。
6. 陈述条件不变性原理，并解释为什么在 $\theta=0$ 下 $\tilde Z_1,\ldots,\tilde Z_K$ 仍有典范联合分布。
7. 按 (a)–(c) 三步设计并实施一个带样本量修改的成组序贯试验。
8. 用耦合论证证明：当 $\theta>0$ 且各阶段信息增量不减少时，增大样本量会提高功效；当 $\theta<0$ 时 Ⅰ 类错误小于 $\alpha$。
9. 写出单治疗组例子 (22.5)–(22.6)，解释 $\gamma>1$ 时后期数据为什么被降权。
10. 复算五次分析、$\rho=3$ 设计的边界与 $I_{\max}=1.049I_f$，并解释分析 2 的继续域 $(-0.415,2.974)$。
11. 计算给定 $Z_2=z_2$ 的条件 Ⅰ 类错误与条件功效，复现表 22.1 与表 22.2 的逐行数值。
12. 比较外部信息自适应与内部信息自适应：$\gamma$ 规则、样本量上限、条件功效与总体功效的差异。
13. 解释书中 $0.880$ 与复算 $0.8279$ 的差异来源，并说明为什么这类汇总错误在自适应设计中特别容易发生。
14. 把条件 Ⅰ 类错误保持与第 23、24、25 章的方法串起来，说清组合检验在自适应设计版图中的位置。

## 先修检查

这一讲默认你已经掌握以下内容；不熟悉时先回到对应讲次：

- **典范联合分布**（第 03 讲）：$Z_k\sim N(\theta\sqrt{I_k},1)$，$\operatorname{Cov}(Z_{k_1},Z_{k_2})=\sqrt{I_{k_1}/I_{k_2}}$。本讲所有推导都建立在这个分布上。
- **成组序贯边界与错误消耗**（第 05、08 讲）：单侧检验、$\rho$ 族消耗函数、binding futility、$I_{\max}$ 的选取。
- **条件功效**（第 11 讲）：给定当前 $Z_k=z_k$，在未来信息量下拒绝 $H_0$ 的概率；本讲把它推广到带无效边界、带样本量修改的情形。
- **信息量**（第 03、18 讲）：$I_k$ 是 Fisher 信息的累积量；两样本均值差、单样本均值、二元与生存终点各有自己的 $I_k$ 表达式。
- **Ⅰ 类错误与条件 Ⅰ 类错误**：前者是对所有可能路径的平均，后者是给定当前数据后的条件概率。本讲的核心之一就是两者在自适应设计中的关系。

如果只记得一句话：**成组序贯的边界之所以有效，是因为 $Z_1,\ldots,Z_K$ 在 $\theta=0$ 下服从一个已知的联合分布；一旦信息量依赖已观察数据，这个分布就变了。** 组合检验的全部技巧，就是构造一个新的统计量序列，把「已知联合分布」这个性质买回来。

---

## 22.1 问题：为什么不能直接改样本量

### 22.1.1 CHW 引例：一个被 FDA 拒绝的样本量增加

Cui、Hung 与 Wang（1999，以下记作 CHW）报告了一个 Ⅲ 期成组序贯试验的案例。试验评价一种新药在冠状动脉旁路移植手术患者中预防心肌梗死（MI）的效果。

- 原计划每组 600 例，目的是在 MI 发生率降低 50% 时给出 $0.95$ 的功效。
- 期中分析时，观察到的降低幅度只有约 25%；如果当前趋势继续，条件功效被认为非常低。
- 申办方认为 25% 的降低仍有临床意义和商业价值，于是向 FDA 提交方案修改，提议增加样本量，以便在真实效应只有 25% 时提高阳性结果的概率。
- FDA 拒绝了请求，担心这会大幅膨胀 Ⅰ 类错误。
- 申办方按原计划继续，最终结果不显著，与期中预期一致。

CHW 的结论是：

> 「解决这一两难处境的天然办法，是实施一种有效的统计推断程序，允许根据试验过程中更新的治疗效应估计灵活地调整样本量。」

**作者观点**：这一段是整章的动机。作者并不是说「FDA 保守」；作者要说明的是一个真实存在的张力：期中数据告诉你效应可能比你原来假设的小，你想加样本量，但经典的成组序贯理论不允許你在看过疗效数据后随意改变未来的信息量。组合检验就是在这个张力上做文章。

**教学补充**：注意这个例子里「加样本量」的依据是**疗效终点本身**，不是方差、事件率、入组速度这些滋扰参数。这一点是本章与第 8、18 章的分水岭。

### 22.1.2 信息监查不是样本量重评估

第 8.6 节和第 18.4 节讨论的「信息监查」（information monitoring）也调整未来的组规模，但调整的依据是**滋扰参数**的更新估计：方差比预期大，就把每组样本量调大；事件率比预期低，就把随访时间拉长。目标信息量 $I_{\max}$ 本身不变——你只是用更多的受试者或更长的时间去达到同一个 $I_{\max}$。

本章的样本量重评估不同：

| | 信息监查 | 样本量重评估 |
|---|---|---|
| 调整依据 | 方差、事件率、入组率等滋扰参数 | 疗效终点的期中估计 $\hat\theta_k$ 或 $Z_k$ |
| 目标信息量 | 不变 | 改变（通常增大） |
| 典型问题 | 「每组的样本量够不够达到计划的 $I_{\max}$？」 | 「观察到的效应比预期小，还要不要继续、要不要加人？」 |
| 对 Ⅰ 类错误的影响 | 只要信息量估计与疗效数据独立，通常可控 | 若直接按 $Z_k$ 改未来信息量，经典边界失效 |

用一句话概括：**信息监查是在「同样的目标」下修正实现方式；样本量重评估是「改变目标」本身。** 后者才是本章的组合检验要解决的问题。

### 22.1.3 Ⅰ 类错误为何膨胀：一个两阶段例子

设 $I_1=1$ 固定，研究者规定：

$$
I_2=\begin{cases}
2, & Z_1\ge 1,\\
3, & Z_1<1.
\end{cases}
$$

也就是说，如果第一阶段结果好，就在信息量 2 处做第二次分析；如果结果差，反而把信息量加到 3 再分析。这个规则看起来有点反常（结果差还加信息），但它正好用来说明问题：**信息量成了 $Z_1$ 的函数**。

在 $\theta=0$ 下，$Z_1\sim N(0,1)$。给定 $Z_1=z_1$ 与 $I_2=m$，有

$$
Z_2\mid Z_1=z_1,I_2=m \sim N\!\left(\frac{z_1}{\sqrt m},\,1-\frac1m\right).
$$

当 $m=2$ 时，$Z_2\mid z_1,I_2=2\sim N(z_1/\sqrt2,1/2)$；当 $m=3$ 时，$Z_2\mid z_1,I_2=3\sim N(z_1/\sqrt3,2/3)$。

对 $Z_1$ 积分：

$$
\mathrm{E}(Z_2)
=\int_{-\infty}^{1}\frac{z}{\sqrt3}\phi(z)\,dz
+\int_{1}^{\infty}\frac{z}{\sqrt2}\phi(z)\,dz
=0.0314.
$$

这里用到了 $\int z\phi(z)dz=-\phi(z)$，所以 $\int_{-\infty}^{1}z\phi(z)dz=-\phi(1)=-0.2420$，$\int_{1}^{\infty}z\phi(z)dz=\phi(1)=0.2420$。

更关键的是尾概率：

$$
\Pr\{Z_2>1.96\}
=\int_{-\infty}^{\infty}
\left[1-\Phi\!\left(\frac{1.96-z/\sqrt m}{\sqrt{1-1/m}}\right)\right]\phi(z)\,dz
=0.0287,
$$

其中 $m=2$ 当 $z\ge1$，$m=3$ 当 $z<1$。如果 $(Z_1,Z_2)$ 服从典范联合分布，这个概率应当恰为 $0.025$；现在是 $0.0287$，相对膨胀 $14.8\%$。

**为什么会这样？** 因为 $Z_2$ 的边际分布是一个**混合分布**：它按 $Z_1$ 的取值，以不同概率来自 $N(z_1/\sqrt2,1/2)$ 和 $N(z_1/\sqrt3,2/3)$。混合分布的尾部比标准正态厚，$1.96$ 这个在标准正态下切掉 $2.5\%$ 尾部的阈值，在混合分布下切掉了 $2.87\%$。

**教学补充**：这个例子里的规则是「结果好就早看，结果差就晚看」，听起来像是在节省样本；但统计学上，它让 $Z_2$ 的分布依赖于 $Z_1$，因此典范分布失效。现实中的规则通常相反（结果差就加样本量），但失效的机制完全相同：**信息量是数据的函数，边际分布就不再是原来那个正态分布。**

<script src="assets/ch22-data.js"></script>

### 交互演示：图 22.1　信息量依赖 $Z_1$ 时的 $Z_2$ 分布

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 22.1　信息量依赖 $Z_1$ 时的 $Z_2$ 分布</p>
    <p class="viz-sub">$I_1=1$；$Z_1\ge1$ 时 $I_2=2$，$Z_1<1$ 时 $I_2=3$。实线是 $Z_2$ 的混合密度，虚线是标准正态。拖动阈值看尾部概率如何偏离 $0.025$。教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f221-t">判定阈值 <output id="f221-to">1.96</output></label>
        <input type="range" id="f221-t" min="1.50" max="2.50" step="0.01" value="1.96">
      </div>
    </div>
    <div id="f221"></div>
    <div class="viz-readout prose" id="f221-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>混合密度（信息量依赖 $Z_1$）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>标准正态</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>阈值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f221");
    var slider = document.getElementById("f221-t");
    var out = document.getElementById("f221-to");
    var ro = document.getElementById("f221-readout");
    if (!host || !window.Sequential || !window.CH22) return;
    var S = window.Sequential;
    var D = window.CH22.inflation;

    function tailMix(t) {
      var lo = -6, hi = 6, n = 2000, h = (hi - lo) / n, sum = 0;
      for (var i = 0; i <= n; i++) {
        var x = lo + i * h;
        var w = (i === 0 || i === n) ? 1 : (i % 2 ? 4 : 2);
        var m = x >= 1 ? 2 : 3;
        sum += w * S.dnorm(x) *
          S.pnorm((x / Math.sqrt(m) - t) / Math.sqrt(1 - 1 / m));
      }
      return sum * h / 3;
    }

    function draw() {
      var t = +slider.value;
      out.textContent = t.toFixed(2);
      var chart = new S.Chart(host, {
        height: 330,
        margin: { top: 22, right: 26, bottom: 48, left: 58 },
        xDomain: [-3, 5], yDomain: [0, 0.46],
        xTickValues: [-3, -2, -1, 0, 1, 2, 3, 4, 5],
        yTickValues: [0, 0.1, 0.2, 0.3, 0.4],
        xLabel: "z", yLabel: "密度",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([-3, 5], [0, 0.46]).axes();

      chart.rect(t, 0, 5 - t, 0.46, { color: "var(--series-3)", opacity: 0.07 });

      var mix = [], nor = [];
      for (var i = 0; i < D.z.length; i++) {
        mix.push([D.z[i], D.density[i]]);
        nor.push([D.z[i], S.dnorm(D.z[i])]);
      }
      chart.line(nor, { color: "var(--series-2)", width: 2, dash: "5 4" });
      chart.line(mix, { color: "var(--series-1)", width: 2.4 });
      chart.vline(t, { color: "var(--series-3)", dash: "4 4" });

      var pn = 1 - S.pnorm(t);
      var pm = tailMix(t);
      ro.innerHTML = "阈值 " + t.toFixed(2) + "：标准正态尾部 " + pn.toFixed(4) +
        "；混合分布尾部 " + pm.toFixed(4) +
        "；绝对差 " + (pm - pn).toFixed(4) +
        "，相对膨胀 " + (100 * (pm / pn - 1)).toFixed(1) + "%。" +
        "在 1.96 处混合尾部为 0.0287，而标称值是 0.025。";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：把阈值从 $1.5$ 拉到 $2.5$，混合尾部始终高于标准正态尾部，但在 $1.96$ 附近差距最明显。原因是混合分布把一部分质量推到了右侧：当 $Z_1\ge1$ 时，$Z_2$ 的条件均值是 $z_1/\sqrt2>0$，这部分质量正好落在尾部。阈值再高，两个尾部都趋近于零，相对膨胀可能更大，但绝对差变小。

### 22.1.4 刚性自适应与柔性自适应

作者把自适应设计分成两类：

- **刚性自适应设计**（rigid adaptive design）：对所有可能的设计更改都事先规定。比如：「如果 $Z_1$ 落在区间 $A$，就把第二阶段样本量乘以 2；如果落在区间 $B$，就保持不变。」规则是 $Z_1$ 的确定函数，所有分支都写在方案里。
- **柔性自适应设计**（flexible adaptive design）：允许未计划或临时性的更改。比如：DSMB 在看到全部数据后，根据外部信息建议加样本量；这个建议不完全由预先写死的算法决定。

刚性设计更容易分析，因为你可以把整个规则写进似然或联合分布；柔性设计更贴近现实，但需要一种「不依赖具体规则」的推断方法。组合检验的魅力就在这里：**只要分析时使用固定的计划权重和阶段 Z 值，无论你按什么规则改样本量，$\theta=0$ 下的联合分布都不变。**

FDA（2019a）《药物与生物制品临床试验适应性设计指南》强烈倾向于前瞻性规划：

> 「前瞻性规划应当预先设定预期的期中分析次数与时点、适应性调整类型、拟采用的统计推断方法，以及支配适应性调整决策的具体算法。」

并且：

> 「前瞻性规划不仅应预先设定将要采用的统计假设检验方法，还应预先设定支配样本量修改的规则。」

但指南也承认，监查委员会的建议偶尔可能基于全部数据而偏离预期算法；这时方案应承认偏离的可能性、列出可能导致偏离的因素，并提出**不依赖于严格遵循该算法**的检验与估计方法。组合检验正是这样一类方法：它不要求你严格执行某个样本量规则，只要求分析时按计划权重构造 $\tilde Z_k$。

**作者观点**：作者在 §22.1 末尾强调，后面各章会把同样的思想推广到剂量选择、治疗选择、亚组聚焦等中期调整。换句话说，本章不是只讲「加样本量」，而是讲一种**在看过数据后改变试验设计、但仍然保持频率学派有效性**的通用框架。

---

## 22.2 组合检验统计量

### 22.2.1 阶段 Z 值与计划权重

设单侧成组序贯试验检验 $H_0:\theta\le0$ 对 $\theta>0$。计划做 $K$ 次分析，信息量为 $I_1,\ldots,I_K$，边界为 $(a_1,b_1),\ldots,(a_K,b_K)$，满足 Ⅰ 类错误 $\alpha$、在 $\theta=\delta$ 处功效 $1-\beta$。

在典范联合分布下，得分统计量

$$
S_k=Z_k\sqrt{I_k},\qquad k=1,\ldots,K
$$

服从独立增量：

$$
S_1\sim N(\theta I_1,I_1),\qquad
S_k-S_{k-1}\sim N\bigl(\theta(I_k-I_{k-1}),\,I_k-I_{k-1}\bigr).
$$

定义**阶段 Z 值**

$$
Z^{(1)}=\frac{S_1}{\sqrt{I_1}}=Z_1,\qquad
Z^{(k)}=\frac{S_k-S_{k-1}}{\sqrt{I_k-I_{k-1}}}
=\frac{Z_k\sqrt{I_k}-Z_{k-1}\sqrt{I_{k-1}}}{\sqrt{I_k-I_{k-1}}},
\quad k=2,\ldots,K.
\tag{22.1}
$$

在 $\theta=0$ 下，$Z^{(1)},\ldots,Z^{(K)}$ 相互独立，均服从 $N(0,1)$。在一般 $\theta$ 下，

$$
Z^{(k)}\sim N\bigl(\theta\sqrt{I_k-I_{k-1}},\,1\bigr).
$$

注意这里的均值是 $\theta\sqrt{\Delta I_k}$，不是 $\theta\Delta I_k$。这个细节在后面的耦合论证里会再次出现；书中印刷的 $\Delta I_k\sqrt\theta$ 是量纲错误，见问题记录第 94 条。

定义**计划权重**

$$
w_1=\sqrt{\frac{I_1}{I_K}},\qquad
w_k=\sqrt{\frac{I_k-I_{k-1}}{I_K}},\quad k=2,\ldots,K.
\tag{22.2}
$$

于是

$$
\sum_{j=1}^{k}w_j^2=\frac{I_k}{I_K},
$$

并且

$$
Z_k=\frac{w_1Z^{(1)}+\cdots+w_kZ^{(k)}}{\sqrt{w_1^2+\cdots+w_k^2}},
\qquad k=1,\ldots,K.
\tag{22.3}
$$

**手算例子**：取 $K=3$，$I_1=2,I_2=4,I_3=6$。则 $\Delta I=(2,2,2)$，$w_1=w_2=w_3=\sqrt{2/6}=0.5774$。若 $Z_1=1.5$，$Z_2=2.0$，则

$$
Z^{(2)}=\frac{2.0\sqrt4-1.5\sqrt2}{\sqrt2}
=\frac{4.0-2.121}{1.414}=1.329.
$$

由 (22.3)，

$$
Z_2=\frac{0.5774\times1.5+0.5774\times1.329}{\sqrt{0.5774^2+0.5774^2}}
=\frac{0.866+0.767}{0.8165}=2.0,
$$

与直接给出的 $Z_2$ 一致。这个例子说明：**阶段 Z 值是把累积 Z 的增量标准化；累积 Z 是阶段 Z 的加权平均。** 两者是同一组信息的两种写法。

### 22.2.2 观测信息量与组合统计量

现在假设试验实际进行时，信息量不一定等于计划值。设观测到的信息量为 $I_1^*,\ldots,I_K^*$。注意 $I_k^*$ 可以依赖此前的数据，可以是未计划的、任意的。

在每次分析 $k$，用观测信息量计算阶段 Z 值：

$$
Z^{(1)}=Z_1,\qquad
Z^{(k)}=\frac{Z_k\sqrt{I_k^*}-Z_{k-1}\sqrt{I_{k-1}^*}}{\sqrt{I_k^*-I_{k-1}^*}}.
\tag{T22.2}
$$

这里的 $Z_k$ 是基于累积数据的普通 Wald 统计量。然后**仍然用计划权重** $w_1,\ldots,w_K$ 构造

$$
\tilde Z_k=\frac{w_1Z^{(1)}+\cdots+w_kZ^{(k)}}{\sqrt{w_1^2+\cdots+w_k^2}},
\qquad k=1,\ldots,K.
\tag{22.4}
$$

关键点：**权重来自计划信息量，不随观测信息量改变。** 观测信息量只影响阶段 Z 值 $Z^{(k)}$ 的计算，不影响 $w_k$。

为什么这样能在 $\theta=0$ 下恢复典范分布？因为当 $\theta=0$ 时，无论 $I_k^*$ 怎么定，$Z^{(k)}$ 都是**标准化增量**：分子 $S_k-S_{k-1}$ 的均值为 0，方差为 $I_k^*-I_{k-1}^*$，除以 $\sqrt{I_k^*-I_{k-1}^*}$ 后恰好是 $N(0,1)$。而且不同阶段的增量相互独立。所以 $Z^{(1)},\ldots,Z^{(K)}$ 在 $\theta=0$ 下始终是独立标准正态，与 $I_k^*$ 的取值无关——只要 $I_k^*$ 是**可预测的**（在分析 $k$ 时已知，且不偷看未来的数据）。

既然 $Z^{(k)}$ 是独立标准正态，而 $w_k$ 是固定常数，那么 (22.4) 就是独立标准正态的固定线性组合再标准化，联合分布自然是典范分布 (3.1)。因此，把标准成组序贯边界 $(a_k,b_k)$ 用在 $\tilde Z_k$ 上，Ⅰ 类错误仍为 $\alpha$。

**教学补充**：这里有一个容易忽略的条件——$I_k^*$ 必须是在分析 $k$ 时**已经确定**的量，不能依赖未来的 $Z_{k+1},\ldots$。如果样本量规则偷看了未来数据，$Z^{(k)}$ 的独立性就被破坏，组合检验也不再有效。实际试验中，样本量修改通常在期中分析后、下一阶段数据收集前决定，满足这个条件。

### 交互演示：图 22.2　朴素累积 Z 与组合统计量

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 22.2　朴素累积 $Z$ 与组合统计量 $\tilde Z$</p>
    <p class="viz-sub">三阶段教学例子：计划信息增量 $(1,1,1)$，阶段 $Z$ 值 $(2.5,1.0,0.5)$。拖动 $\gamma$ 把第 2、3 阶段样本量放大；看朴素累积 $Z$ 与组合 $\tilde Z$ 如何分道扬镳。教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f222-g">样本量倍数 $\gamma$ <output id="f222-go">2.00</output></label>
        <input type="range" id="f222-g" min="1" max="3" step="0.05" value="2">
      </div>
    </div>
    <div id="f222"></div>
    <div class="viz-readout prose" id="f222-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>朴素累积 $Z_k$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>组合 $\tilde Z_k$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>$1.96$ 阈值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f222");
    var slider = document.getElementById("f222-g");
    var out = document.getElementById("f222-go");
    var ro = document.getElementById("f222-readout");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var zstage = [2.5, 1.0, 0.5];
    var w = [Math.sqrt(1 / 3), Math.sqrt(1 / 3), Math.sqrt(1 / 3)];

    function draw() {
      var g = +slider.value;
      out.textContent = g.toFixed(2);
      var dIs = [1, g, g];
      var naive = [], combo = [];
      var Ssum = 0, info = 0, num = 0, den = 0;
      for (var k = 0; k < 3; k++) {
        Ssum += zstage[k] * Math.sqrt(dIs[k]);
        info += dIs[k];
        naive.push(Ssum / Math.sqrt(info));
        num += w[k] * zstage[k];
        den += w[k] * w[k];
        combo.push(num / Math.sqrt(den));
      }
      var chart = new S.Chart(host, {
        height: 320,
        margin: { top: 22, right: 28, bottom: 48, left: 58 },
        xDomain: [0.7, 3.3], yDomain: [0, 3.4],
        xTickValues: [1, 2, 3], yTickValues: [0, 1, 2, 3],
        xLabel: "分析 k", yLabel: "Z 值",
        xFormat: function (v) { return "k=" + v; },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([0.7, 3.3], [0, 3.4]).axes();
      chart.hline(1.96, { color: "var(--series-3)", dash: "5 4" });
      chart.line([[1, naive[0]], [2, naive[1]], [3, naive[2]]],
        { color: "var(--series-1)", width: 2.4 });
      chart.dots([[1, naive[0]], [2, naive[1]], [3, naive[2]]],
        { color: "var(--series-1)", r: 4.5 });
      chart.line([[1, combo[0]], [2, combo[1]], [3, combo[2]]],
        { color: "var(--series-2)", width: 2.4, dash: "6 4" });
      chart.dots([[1, combo[0]], [2, combo[1]], [3, combo[2]]],
        { color: "var(--series-2)", r: 4.5 });
      ro.innerHTML = "观测信息增量 = (1.00, " + g.toFixed(2) + ", " + g.toFixed(2) +
        ")；计划权重 w = (0.577, 0.577, 0.577)。" +
        "朴素 Z<sub>3</sub> = " + naive[2].toFixed(3) +
        "；组合 Z&#771;<sub>3</sub> = " + combo[2].toFixed(3) +
        "；差 = " + (naive[2] - combo[2]).toFixed(3) + "。" +
        "组合统计量不随 γ 改变（阶段 Z 已固定），朴素统计量随 γ 改变；" +
        "γ 越大，后期数据在朴素 Z 中的权重越高，组合 Z 则始终按计划权重降权。";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：在 $\gamma=1$ 时两条线重合；$\gamma>1$ 后，朴素 Z 把第 2、3 阶段的信息增量放大，后期阶段 Z 值（这里分别是 1.0 和 0.5，低于第一阶段的 2.5）被赋予更高权重，所以朴素 Z 下降；组合 Z 始终用计划权重，因而保持不变。这个例子是教学构造，但它精确地展示了 (22.4) 的降权机制：**后期样本量越大，后期数据在组合统计量中的相对权重越小。**

### 22.2.3 三步操作与条件不变性

把上述方法整理成可执行的步骤：

**(a) 设计阶段。** 设定计划信息量 $I_1,\ldots,I_K$，计算成组序贯边界 $(a_1,b_1),\ldots,(a_K,b_K)$，使 Ⅰ 类错误为 $\alpha$、在 $\theta=\delta$ 处功效为 $1-\beta$。按 (22.2) 用计划信息量定义权重 $w_1,\ldots,w_K$。

**(b) 每次分析。** 无论在设计更改之前还是之后，都基于累积数据计算观测信息量 $I_k^*$ 与普通 Z 值 $Z_k$，代入 (T22.2) 得到阶段 Z 值 $Z^{(k)}$。

**(c) 检验。** 按 (22.4) 计算 $\tilde Z_k$，与边界 $a_k,b_k$ 比较；若 $\tilde Z_k\ge b_k$ 拒绝 $H_0$，若 $\tilde Z_k\le a_k$ 接受 $H_0$（binding futility），否则继续。

**条件不变性原理**（conditional invariance principle；Brannath, Koenig & Bauer, 2007, §2.1）：在 $\theta=0$ 下，给定设计更改的历史，$(\tilde Z_1,\ldots,\tilde Z_K)$ 的联合分布与原始计划下的 $(Z_1,\ldots,Z_K)$ 相同。因此，无论试验过程中改了多少次设计，只要每次更改都是可预测的，Ⅰ 类错误都恰为 $\alpha$。

这个性质对 $\theta\ne0$ 不成立。事实上，设计更改的目的通常是增大样本量、提高观测信息量，从而在 $\theta>0$ 时提高功效；这时 $\tilde Z_k$ 的均值会随观测信息量增大，但增大的方式取决于更改规则。下面用耦合论证说明。

### 22.2.4 功效的耦合论证

设 $Z_A^{(1)},\ldots,Z_A^{(K)}$ 是在原计划信息量 $I_1,\ldots,I_K$ 下观测到的阶段 Z 值，$Z_B^{(1)},\ldots,Z_B^{(K)}$ 是在观测信息量 $I_1^*,\ldots,I_K^*$ 下观测到的阶段 Z 值。在 $\theta$ 下，

$$
Z_A^{(k)}\sim N\bigl(\theta\sqrt{\Delta I_k},1\bigr),\qquad
Z_B^{(k)}\sim N\bigl(\theta\sqrt{\Delta I_k^*},1\bigr),
$$

其中 $\Delta I_k=I_k-I_{k-1}$，$\Delta I_k^*=I_k^*-I_{k-1}^*$。

**耦合**：用同一个标准正态变量 $\varepsilon_k$ 生成两个阶段 Z 值：

$$
Z_A^{(k)}=\theta\sqrt{\Delta I_k}+\varepsilon_k,\qquad
Z_B^{(k)}=\theta\sqrt{\Delta I_k^*}+\varepsilon_k.
$$

于是

$$
Z_B^{(k)}-Z_A^{(k)}
=\theta\bigl(\sqrt{\Delta I_k^*}-\sqrt{\Delta I_k}\bigr).
\tag{T22.1}
$$

**书中印刷的 $( \Delta I_k^*-\Delta I_k)\sqrt\theta$ 是量纲错误**：$Z$ 的均值应与 $\sqrt{\Delta I}$ 成正比，而不是与 $\Delta I\sqrt\theta$ 成正比。正确形式是 (T22.1)。结论不变：若 $\theta>0$ 且 $\Delta I_k^*\ge\Delta I_k$，则 $Z_B^{(k)}\ge Z_A^{(k)}$；若 $\theta<0$，则 $Z_B^{(k)}\le Z_A^{(k)}$。

由 (22.3) 构造累积统计量 $\{Z_{k,A}\}$ 与 $\{\tilde Z_{k,B}\}$。因为权重 $w_k>0$，逐阶段 $Z_B^{(k)}\ge Z_A^{(k)}$ 蕴含 $\tilde Z_{k,B}\ge Z_{k,A}$ 对所有 $k$。因此，当 $\theta>0$ 时，若原计划试验在某个 $k$ 拒绝 $H_0$，则增大信息量后的试验也必然在同一阶段或更早拒绝。**功效随信息量增大而提高。**

当 $\theta<0$ 时，$Z_B^{(k)}\le Z_A^{(k)}$，所以 $\tilde Z_{k,B}\le Z_{k,A}$。若修改后的试验拒绝 $H_0$，则原计划试验也拒绝；因此修改后的 Ⅰ 类错误不超过原计划的 $\alpha$。结合 $\theta=0$ 时的精确 $\alpha$，得到：对所有 $\theta\le0$，Ⅰ 类错误都不超过 $\alpha$。

**教学补充**：这个耦合论证只说明「信息量增大不会降低功效」，并没有说「信息量增大一定能把功效提高到某个目标」。实际能提高多少，取决于样本量规则、边界、效应量和上限 $\gamma\le3$。后面的表 22.1/22.2 就是定量回答。

### 22.2.5 单治疗组例子与降权

考虑一个单治疗组研究，$X_i\sim N(\theta,\sigma^2)$，$\sigma^2$ 已知。两次分析：第一次有 $m_1$ 个观测，第二次有 $n_2=m_1+m_2$ 个观测。$\theta$ 的信息量为

$$
I_1=\frac{m_1}{\sigma^2},\qquad I_2=\frac{n_2}{\sigma^2}.
$$

（书中此处把第一次分析的信息量印成 $I_2$，应为 $I_1$；见问题记录第 93 条。）

若检验进入第二阶段，最终 Z 统计量可以写成

$$
Z_2
=\frac{\sum_{i=1}^{n_2}X_i}{\sqrt{n_2}\,\sigma}
=\sqrt{\frac{m_1}{n_2}}\,
\frac{\sum_{i=1}^{m_1}X_i}{\sqrt{m_1}\,\sigma}
+\sqrt{\frac{m_2}{n_2}}\,
\frac{\sum_{i=m_1+1}^{m_1+m_2}X_i}{\sqrt{m_2}\,\sigma}
=w_1Z^{(1)}+w_2Z^{(2)},
\tag{22.5}
$$

其中 $w_1=\sqrt{m_1/n_2}$，$w_2=\sqrt{m_2/n_2}$，$w_1^2+w_2^2=1$。

现在假设在第一次分析时决定把第二阶段样本量从 $m_2$ 改为 $\tilde m_2=\gamma m_2$，并令 $\tilde n_2=m_1+\tilde m_2$。仅基于第二阶段新数据的 Z 值为

$$
\tilde Z^{(2)}
=\frac{\sum_{i=m_1+1}^{m_1+\tilde m_2}X_i}{\sqrt{\tilde m_2}\,\sigma}.
$$

基于 $\theta$ 的充分统计量的**朴素**最终 Z 统计量为

$$
Z_{2,\text{naive}}
=\frac{\sum_{i=1}^{\tilde n_2}X_i}{\sqrt{\tilde n_2}\,\sigma}.
$$

如果 $\tilde m_2$ 是 $Z_1$ 的函数，$Z_{2,\text{naive}}$ 的分布会很复杂，绝不是正态；$(Z_1,Z_{2,\text{naive}})$ 不可能具有典范联合分布。于是定义**组合统计量**

$$
\tilde Z_2
=w_1Z^{(1)}+w_2\tilde Z^{(2)}
=\frac{1}{\sqrt{n_2}\,\sigma}
\left[
\sum_{i=1}^{m_1}X_i
+\frac{1}{\sqrt\gamma}
\sum_{i=m_1+1}^{m_1+\tilde m_2}X_i
\right],
\tag{22.6}
$$

其中 $\gamma=\tilde m_2/m_2$。

**关键观察**：在 (22.6) 中，第二阶段的数据被乘上了 $1/\sqrt\gamma$。当 $\gamma>1$ 时，后期数据被**降权**。这不是数学上的偶然，而是组合检验保持 Ⅰ 类错误所付出的代价：你把后期数据当成「额外信息」加进来，但为了不让「加样本量」这个数据依赖的决定污染检验，你必须按计划权重给它较低的权重。

**数值例子**（教学构造）：设 $m_1=m_2=100$，$\gamma=2$，第一阶段 $Z^{(1)}=2.0$，第二阶段 $\tilde Z^{(2)}=1.0$。则 $w_1=w_2=1/\sqrt2$，

$$
\tilde Z_2=\frac{2.0+1.0}{\sqrt2}=2.121.
$$

而朴素统计量把两阶段合并：

$$
Z_{2,\text{naive}}
=\frac{2.0\sqrt{100}+1.0\sqrt{200}}{\sqrt{300}}
=\frac{20+14.14}{17.32}=1.971.
$$

组合统计量更高，因为第一阶段（$Z=2.0$）被赋予了与第二阶段相同的计划权重，而第二阶段样本量翻倍后，朴素统计量给了它更高的权重。反过来，如果第一阶段 $Z^{(1)}=0.5$、第二阶段 $\tilde Z^{(2)}=2.0$，组合统计量会低于朴素统计量。**降权的方向取决于哪个阶段的结果更好；它不是为了「惩罚」后期数据，而是为了保持计划时的权重结构。**

**作者观点**：作者在 §22.2 末尾指出，$\gamma>1$ 时后期数据被降权，可能引发对最终分析可信度或设计效率的质疑；这些问题留到第 24 章讨论。这里先记住：**Ⅰ 类错误可控，不等于没有代价。** 第 24 章会量化效率损失，并讨论「双重检验」「promising zone」等改进。

---

## 22.3 完整例子：五次分析、$\rho=3$ 的成组序贯设计

### 22.3.1 设计

考虑一项比较两种治疗的成组序贯试验，治疗效应为 $\theta$。计划：

- 五次分析，单侧检验 $H_0:\theta\le0$ 对 $\theta>0$；
- $\alpha=0.025$，在 $\theta=\delta$ 处功效 $1-\beta=0.9$；
- 使用 $\rho$ 族错误消耗检验，$\rho=3$；
- 无效边界是 binding 的；
- 计划信息量等距：$I_k=(k/5)I_{\max}$。

固定样本量检验所需的信息量由 (5.1) 给出：

$$
I_f=\frac{\{\Phi^{-1}(1-\alpha)+\Phi^{-1}(1-\beta)\}^2}{\delta^2}
=\frac{(1.95996+1.28155)^2}{\delta^2}
=\frac{10.5074}{\delta^2}.
$$

要使上下边界在最终分析处会合（$a_5=b_5$），需要

$$
I_{\max}=1.049\,I_f=\frac{11.0223}{\delta^2}.
$$

书中把这个数舍入为 $11.02/\delta^2$。假设这相当于每个治疗组 250 例；五次分析等距，所以每次分析新增约 50 例/组。

用 $\rho=3$ 的消耗函数

$$
\alpha_k^*=\alpha\left(\frac{I_k}{I_{\max}}\right)^3,\qquad
\beta_k^*=\beta\left(\frac{I_k}{I_{\max}}\right)^3,
$$

并令上边界满足 $\Pr_{\theta=0}\{\text{某 }j\le k:Z_j\ge b_j\}=\alpha_k^*$、下边界满足 $\Pr_{\theta=\delta}\{\text{某 }j\le k:Z_j\le a_j\}=\beta_k^*$，递推得到表 T22.1。

**表 T22.1　五次分析、$\rho=3$ 设计的 Z 尺度边界（本讲 R 复算）**

| 分析 $k$ | 信息分数 $I_k/I_{\max}$ | 下边界 $a_k$ | 上边界 $b_k$ |
|---:|---:|---:|---:|
| 1 | 0.2 | −1.6712 | 3.5401 |
| 2 | 0.4 | −0.4148 | 2.9743 |
| 3 | 0.6 | 0.5003 | 2.6045 |
| 4 | 0.8 | 1.2745 | 2.3057 |
| 5 | 1.0 | 2.0115 | 2.0120 |

最后一行 $a_5$ 与 $b_5$ 的 $0.0005$ 差异来自 $I_{\max}=1.049I_f$ 的舍入；精确设计应令 $a_5=b_5$。分析 2 的继续域是

$$
(a_2,b_2)=(-0.4148,\,2.9743),
$$

书中舍入为 $(-0.41,2.97)$。

### 交互演示：图 22.3　设计边界与条件功效

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 22.3　五次分析设计的边界与条件功效</p>
    <p class="viz-sub">$\rho=3$、$\alpha=0.025$、$\beta=0.1$、$I_{\max}=1.049I_f$。阴影是继续域；拖动 $Z_2$ 看它在分析 2 的位置，以及由此决定的条件功效与样本量倍数。边界由本讲 R 复算；教学图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f223-z">分析 2 的 $Z_2$ <output id="f223-zo">1.47</output></label>
        <input type="range" id="f223-z" min="-0.40" max="2.97" step="0.01" value="1.47">
      </div>
    </div>
    <div id="f223"></div>
    <div class="viz-readout prose" id="f223-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>上边界 $b_k$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>下边界 $a_k$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>当前 $Z_2$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f223");
    var slider = document.getElementById("f223-z");
    var out = document.getElementById("f223-zo");
    var ro = document.getElementById("f223-readout");
    if (!host || !window.Sequential || !window.CH22) return;
    var S = window.Sequential;
    var D = window.CH22;
    var I2 = 2 * D.design.Imax / 5;

    function interp(xs, ys, x) {
      if (x <= xs[0]) return ys[0];
      if (x >= xs[xs.length - 1]) return ys[ys.length - 1];
      for (var i = 1; i < xs.length; i++) {
        if (x <= xs[i]) {
          var r = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
          return ys[i - 1] + r * (ys[i] - ys[i - 1]);
        }
      }
      return ys[ys.length - 1];
    }

    function draw() {
      var z = +slider.value;
      out.textContent = z.toFixed(2);
      var chart = new S.Chart(host, {
        height: 350,
        margin: { top: 24, right: 30, bottom: 48, left: 60 },
        xDomain: [0.7, 5.5], yDomain: [-2.3, 4.0],
        xTickValues: [1, 2, 3, 4, 5], yTickValues: [-2, -1, 0, 1, 2, 3, 4],
        xLabel: "分析 k", yLabel: "Z 值",
        xFormat: function (v) { return "k=" + v; },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([0.7, 5.5], [-2.3, 4.0]).axes();

      var up = [], lo = [];
      for (var k = 0; k < 5; k++) {
        up.push([k + 1, D.design.b[k]]);
        lo.push([k + 1, D.design.a[k]]);
      }
      chart.band(up, lo, { color: "var(--series-4)", opacity: 0.10 });
      chart.line(up, { color: "var(--series-1)", width: 2.4 });
      chart.line(lo, { color: "var(--series-2)", width: 2.4 });
      chart.dots(up, { color: "var(--series-1)", r: 4 });
      chart.dots(lo, { color: "var(--series-2)", r: 4 });
      chart.hline(0, { color: "var(--line-strong)", dash: "3 4" });
      chart.vline(2, { color: "var(--ink-3)", dash: "3 4" });
      chart.dots([[2, z]], { color: "var(--series-3)", r: 7 });
      chart.label(2.1, z + 0.16, "Z₂=" + z.toFixed(2),
        { color: "var(--series-3)", anchor: "start" });
      chart.label(5.05, D.design.b[4] + 0.38, "有效", { color: "var(--series-1)" });
      chart.label(5.05, D.design.a[4] - 0.48, "无效", { color: "var(--series-2)" });
      chart.label(3.0, 0.15, "继续", { color: "var(--ink-3)" });

      var th = z / Math.sqrt(I2);
      var cp = interp(D.cond.thetaHat, D.cond.orig07, th);
      var ge = interp(D.gamma.thetaHat, D.gamma.ext, th);
      var gi = interp(D.gamma.thetaHat, D.gamma.int, th);
      ro.innerHTML = "Z<sub>2</sub>=" + z.toFixed(2) +
        "，θ̂<sub>2</sub>/δ=" + th.toFixed(3) +
        "；继续域 (" + D.design.a[1].toFixed(3) + ", " + D.design.b[1].toFixed(3) + ")。" +
        "原设计在 θ=0.7δ 下的条件功效 = " + cp.toFixed(3) + "。" +
        "若按外部信息目标 0.7δ 调整：γ = " + ge.toFixed(2) +
        "，每组最大样本量 " + (100 + 150 * ge).toFixed(0) + "。" +
        "若按内部估计 θ̂<sub>2</sub> 调整：γ = " + gi.toFixed(2) +
        "，每组最大样本量 " + (100 + 150 * gi).toFixed(0) + "。";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：$Z_2$ 越接近上边界，条件 Ⅰ 类错误越大（表 22.1 第 3 列从 $0.0011$ 升到 $0.5707$）；$Z_2$ 越低，条件功效越低，需要的 $\gamma$ 越大。$\gamma$ 的上限 3 意味着：当 $Z_2$ 低于约 $0.84$（即 $\hat\theta_2<0.4\delta$）时，即使把样本量加到三倍，条件功效也达不到 $0.9$。这就是「加样本量不是万能的」。

### 22.3.2 应对外部信息的自适应

假设试验进行到分析 2，观测信息量正好是计划的 $I_1=I_{\max}/5$、$I_2=2I_{\max}/5$，且未越过边界。此时外部环境变化，申办方希望以较高功效检出更小的效应 $\theta=0.7\delta$。

申办方或 DSMB 计算**条件功效函数**

$$
p_2(\theta,z_2)=\Pr\{\text{在分析 3、4 或 5 拒绝 }H_0\mid Z_2=z_2\},
$$

假定未来信息量为 $I_3=3I_{\max}/5$、$I_4=4I_{\max}/5$、$I_5=I_{\max}$。这个计算可以用第 11.5 节的 $p_k(\theta,z_k)$ 方法，只是要加上无效边界：如果未来某个 $Z_j\le a_j$，试验就因无效而停止，不再有机会拒绝。

表 22.1 给出在若干 $\hat\theta_2$ 与对应 $z_2$ 下的结果。第 3 列是条件 Ⅰ 类错误，第 4 列是在 $\theta=0.7\delta$ 下的条件功效（修改前），第 5 列是为达到 $0.9$ 条件功效所需的 $\gamma$，第 6 列是修改后的条件功效。

**表 22.1　外部信息自适应：条件性质（原书表 22.1；数值由本讲 R 复算核对）**

| $\hat\theta_2$ | $z_2$ | 条件 Ⅰ 类错误 | 修改前条件功效（$\theta=0.7\delta$） | $\gamma$ | 修改后条件功效 |
|---:|---:|---:|---:|---:|---:|
| $1.40\delta$ | 2.94 | 0.5707 | 0.9658 | 1.00 | 0.9658 |
| $1.20\delta$ | 2.52 | 0.3856 | 0.9189 | 1.00 | 0.9189 |
| $1.00\delta$ | 2.10 | 0.2329 | 0.8402 | 1.35 | 0.9000 |
| $0.90\delta$ | 1.89 | 0.1743 | 0.7882 | 1.62 | 0.9000 |
| $0.80\delta$ | 1.68 | 0.1272 | 0.7285 | 1.91 | 0.9000 |
| $0.70\delta$ | 1.47 | 0.0907 | 0.6621 | 2.22 | 0.9000 |
| $0.60\delta$ | 1.26 | 0.0630 | 0.5906 | 2.55 | 0.9000 |
| $0.50\delta$ | 1.05 | 0.0426 | 0.5158 | 2.92 | 0.9000 |
| $0.40\delta$ | 0.84 | 0.0279 | 0.4398 | 3.00 | 0.8699 |
| $0.20\delta$ | 0.42 | 0.0109 | 0.2939 | 3.00 | 0.7630 |
| $0.00\delta$ | 0.00 | 0.0036 | 0.1707 | 3.00 | 0.6095 |
| $-0.19\delta$ | −0.40 | 0.0011 | 0.0866 | 3.00 | 0.4337 |

**复算说明**：本讲 R 脚本对每一行重新计算条件 Ⅰ 类错误、修改前条件功效、$\gamma$ 与修改后条件功效。与书中表 22.1 相比，前三列在四位小数内一致；第 4、6 列在最后一位有 $\pm0.0002$ 的差异（例如 $z_2=1.68$ 行，R 给 $0.72842$，书中印 $0.7285$；$z_2=0.00$ 行，R 给 $0.6094$，书中印 $0.6095$）。这些差异来自一维数值积分的网格与舍入，不影响结论。

**例子**：若分析 2 的期中估计为 $\hat\theta_2=0.5\delta$，则 $z_2=1.05$，$\gamma=2.92$。每组每个治疗有 $50\times2.92=146$ 例，每组最大样本量从 250 增到

$$
100+150\times2.92=538.
$$

条件功效从 $0.516$ 升到 $0.9$。

注意 $\gamma$ 的上限是 3：当 $\hat\theta_2$ 低于约 $0.48\delta$ 时，即使把样本量加到三倍，条件功效仍低于 $0.9$。这不是方法的缺陷，而是「在有限样本量下，低效应无法靠加样本量强行挽救」的体现。

### 22.3.3 应对内部信息的自适应

CHW 引例中，改变目标效应量的原因是期中观察到的治疗效应偏低。因此，一个更自然的规则是：**在 $\theta=\hat\theta_2$（期中估计）下达到指定的条件功效 $0.9$**，而不是在外部指定的 $0.7\delta$ 下。

也就是说，选择 $\gamma$ 使得

$$
\Pr_{\theta=\hat\theta_2}\{\text{在分析 3、4 或 5 拒绝 }H_0\mid Z_2=z_2\}=0.9.
$$

若在 $\hat\theta_2$ 下的条件功效已经达到 $0.9$，则 $\gamma=1$；对较低的 $z_2$，$\gamma$ 以 3 为上限。

表 22.2 给出这种设计的性质。第 3 列仍是条件 Ⅰ 类错误（与表 22.1 相同，因为条件 Ⅰ 类错误只依赖 $z_2$，不依赖 $\gamma$ 规则）；第 4、6 列的条件功效改为在 $\theta=\hat\theta_2$ 下计算。

**表 22.2　内部信息自适应：条件性质（原书表 22.2；数值由本讲 R 复算核对）**

| $\hat\theta_2$ | $z_2$ | 条件 Ⅰ 类错误 | 修改前条件功效（$\theta=\hat\theta_2$） | $\gamma$ | 修改后条件功效 |
|---:|---:|---:|---:|---:|---:|
| $1.40\delta$ | 2.94 | 0.5707 | 0.9998 | 1.00 | 0.9998 |
| $1.20\delta$ | 2.52 | 0.3856 | 0.9959 | 1.00 | 0.9959 |
| $1.00\delta$ | 2.10 | 0.2329 | 0.9597 | 1.00 | 0.9597 |
| $0.90\delta$ | 1.89 | 0.1743 | 0.9036 | 1.00 | 0.9036 |
| $0.80\delta$ | 1.68 | 0.1272 | 0.8051 | 1.46 | 0.9000 |
| $0.70\delta$ | 1.47 | 0.0907 | 0.6621 | 2.22 | 0.9000 |
| $0.60\delta$ | 1.26 | 0.0630 | 0.4909 | 3.00 | 0.8605 |
| $0.50\delta$ | 1.05 | 0.0426 | 0.3213 | 3.00 | 0.6762 |
| $0.40\delta$ | 0.84 | 0.0279 | 0.1825 | 3.00 | 0.4328 |
| $0.20\delta$ | 0.42 | 0.0109 | 0.0365 | 3.00 | 0.0770 |
| $0.00\delta$ | 0.00 | 0.0036 | 0.0036 | 3.00 | 0.0036 |
| $-0.19\delta$ | −0.40 | 0.0011 | 0.0002 | 3.00 | 0.0000 |

**例子**：若 $\hat\theta_2=0.8\delta$，则 $\gamma=1.46$，每组每个治疗有 $50\times1.46=73$ 例，每组最大样本量增到

$$
100+150\times1.46=319.
$$

条件功效（在 $\theta=0.8\delta$ 下）从 $0.805$ 升到 $0.9$。

**一个看似意外的现象**：在图 22.4（条件功效曲线）中，当 $\hat\theta_2$ 从 $0.63\delta$ 增到 $0.90\delta$ 时，$\theta=0.7\delta$ 下的条件功效反而下降。原因是：在这个区间里，规则把 $\theta=\hat\theta_2$ 下的条件功效调到 $0.9$；$\hat\theta_2$ 越大，$0.7\delta$ 相对于 $\hat\theta_2$ 就越小，所以同一个 $0.9$ 的目标对应的绝对效应越小，$0.7\delta$ 下的条件功效自然越低。区间之外，$\gamma$ 被卡在 3（$\hat\theta_2<0.63\delta$）或 1（$\hat\theta_2>0.90\delta$），条件功效随 $\hat\theta_2$ 增大而增大。

### 交互演示：图 22.4　条件功效与总体功效

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 22.4　条件功效与总体功效</p>
    <p class="viz-sub">条件视图是分析 2 的条件功效，总体视图是总体功效。实线为原设计，虚线为按 $0.7\delta$ 设计的非自适应设计，点划线为外部/内部自适应。数据由本讲 R 复算；教学图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f224-mode">视图</label>
        <select id="f224-mode">
          <option value="cond">条件功效（给定 $\hat\theta_2$）</option>
          <option value="power">总体功效（对 $\theta$）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="f224-x">横轴 <output id="f224-xo">0.70</output></label>
        <input type="range" id="f224-x" min="-0.19" max="1.40" step="0.01" value="0.70">
      </div>
    </div>
    <div id="f224"></div>
    <div class="viz-readout prose" id="f224-readout"></div>
    <div class="viz-legend" id="f224-legend"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f224");
    var mode = document.getElementById("f224-mode");
    var slider = document.getElementById("f224-x");
    var out = document.getElementById("f224-xo");
    var ro = document.getElementById("f224-readout");
    var legend = document.getElementById("f224-legend");
    if (!host || !window.Sequential || !window.CH22) return;
    var S = window.Sequential;
    var D = window.CH22;

    function interp(xs, ys, x) {
      if (x <= xs[0]) return ys[0];
      if (x >= xs[xs.length - 1]) return ys[ys.length - 1];
      for (var i = 1; i < xs.length; i++) {
        if (x <= xs[i]) {
          var r = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
          return ys[i - 1] + r * (ys[i] - ys[i - 1]);
        }
      }
      return ys[ys.length - 1];
    }

    function draw() {
      var isCond = mode.value === "cond";
      var xs = isCond ? D.cond.thetaHat : D.power.theta;
      var series = isCond
        ? [
            { name: "原设计，θ=δ", ys: D.cond.origDelta, color: "var(--series-1)", dash: null },
            { name: "原设计，θ=0.7δ", ys: D.cond.orig07, color: "var(--series-2)", dash: "6 4" },
            { name: "外部自适应，θ=0.7δ", ys: D.cond.ext07, color: "var(--series-3)", dash: "2 3" },
            { name: "内部自适应，θ=0.7δ", ys: D.cond.int07, color: "var(--series-4)", dash: "8 3 2 3" }
          ]
        : [
            { name: "原设计", ys: D.power.orig, color: "var(--series-1)", dash: null },
            { name: "非自适应（按 0.7δ 设计）", ys: D.power.nonadaptive07, color: "var(--series-2)", dash: "6 4" },
            { name: "外部自适应", ys: D.power.ext, color: "var(--series-3)", dash: "2 3" },
            { name: "内部自适应（重算）", ys: D.power.int, color: "var(--series-4)", dash: "8 3 2 3" }
          ];

      if (isCond) {
        slider.min = "-0.19"; slider.max = "1.40"; slider.value = "0.70";
      } else {
        slider.min = "0"; slider.max = "1.60"; slider.value = "0.70";
      }
      var x = +slider.value;
      out.textContent = x.toFixed(2);

      var chart = new S.Chart(host, {
        height: 360,
        margin: { top: 24, right: 30, bottom: 50, left: 58 },
        xDomain: [isCond ? -0.19 : 0, isCond ? 1.40 : 1.60],
        yDomain: [0, 1.02],
        xTickValues: isCond ? [-0.2, 0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4]
                          : [0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6],
        yTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1.0],
        xLabel: isCond ? "θ̂₂/δ" : "θ/δ",
        yLabel: isCond ? "条件功效" : "总体功效",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales(chart.opts.xDomain, [0, 1.02]).axes();

      var vals = [];
      series.forEach(function (s) {
        var pts = [];
        for (var i = 0; i < xs.length; i++) pts.push([xs[i], s.ys[i]]);
        chart.line(pts, { color: s.color, width: 2.2, dash: s.dash });
        vals.push(interp(xs, s.ys, x));
      });
      chart.vline(x, { color: "var(--ink-3)", dash: "3 4" });
      series.forEach(function (s, j) {
        chart.dots([[x, vals[j]]], { color: s.color, r: 5 });
      });

      legend.innerHTML = series.map(function (s) {
        return "<span class=\"item\"><span class=\"swatch\" style=\"background:" +
          s.color + "\"></span>" + s.name + "</span>";
      }).join("");

      ro.innerHTML = (isCond ? "θ̂₂/δ = " : "θ/δ = ") + x.toFixed(2) +
        "：原设计（θ=δ）" + vals[0].toFixed(3) +
        "；" + (isCond ? "原设计 0.7δ" : "非自适应 0.7δ 设计") + " " + vals[1].toFixed(3) +
        "；外部自适应 " + vals[2].toFixed(3) +
        "；内部自适应 " + vals[3].toFixed(3) + "。" +
        (isCond ? "条件功效是给定 Z₂ 后在未来分析拒绝的概率。" :
          "在 θ=0.7δ 处，外部自适应为 0.842，内部自适应重算为 0.828；书中内部值 0.880 见 §22.3.4。");
    }
    mode.addEventListener("change", draw);
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：条件视图下，四条曲线在 $\hat\theta_2\approx0.7\delta$ 附近相交；$\hat\theta_2$ 很低时，外部与内部自适应都卡在 $\gamma=3$，曲线重合；$\hat\theta_2$ 较高时，外部自适应仍可能加样本量（因为目标固定为 $0.7\delta$），内部自适应则因 $\hat\theta_2$ 已经很大而保持 $\gamma=1$。总体视图下，自适应曲线在 $0.7\delta$ 处明显低于非自适应设计，但在更大的 $\theta$ 处追上；这说明自适应设计用「在低效应处少花样本量」换取了「在高效应处仍有足够功效」。

### 交互演示：图 22.5　样本量倍数 $\gamma$ 的规则

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 22.5　外部与内部规则的 $\gamma$</p>
    <p class="viz-sub">$\gamma$ 是第 3–5 组样本量的放大倍数，上限为 3。外部规则以固定 $\theta=0.7\delta$ 为目标；内部规则以期中估计 $\hat\theta_2$ 为目标。拖动 $\hat\theta_2$ 比较两条规则。数据由本讲 R 复算；教学图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f225-th">$\hat\theta_2/\delta$ <output id="f225-tho">0.80</output></label>
        <input type="range" id="f225-th" min="-0.19" max="1.40" step="0.01" value="0.80">
      </div>
    </div>
    <div id="f225"></div>
    <div class="viz-readout prose" id="f225-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>外部规则（目标 $0.7\delta$）</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>内部规则（目标 $\hat\theta_2$）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>上限 $\gamma=3$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f225");
    var slider = document.getElementById("f225-th");
    var out = document.getElementById("f225-tho");
    var ro = document.getElementById("f225-readout");
    if (!host || !window.Sequential || !window.CH22) return;
    var S = window.Sequential;
    var D = window.CH22;

    function interp(xs, ys, x) {
      if (x <= xs[0]) return ys[0];
      if (x >= xs[xs.length - 1]) return ys[ys.length - 1];
      for (var i = 1; i < xs.length; i++) {
        if (x <= xs[i]) {
          var r = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
          return ys[i - 1] + r * (ys[i] - ys[i - 1]);
        }
      }
      return ys[ys.length - 1];
    }

    function draw() {
      var x = +slider.value;
      out.textContent = x.toFixed(2);
      function gammaExact(x, which) {
        var tx = D.table1.thetaHat;
        var ty = which === "ext" ? D.table1.gamma : D.table2.gamma;
        for (var i = 0; i < tx.length; i++) {
          if (Math.abs(x - tx[i]) < 0.005) return ty[i];
        }
        return interp(D.gamma.thetaHat, which === "ext" ? D.gamma.ext : D.gamma.int, x);
      }
      var ge = gammaExact(x, "ext");
      var gi = gammaExact(x, "int");
      var chart = new S.Chart(host, {
        height: 330,
        margin: { top: 22, right: 28, bottom: 48, left: 58 },
        xDomain: [-0.19, 1.40], yDomain: [0.9, 3.2],
        xTickValues: [-0.2, 0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4],
        yTickValues: [1, 1.5, 2, 2.5, 3],
        xLabel: "θ̂₂/δ", yLabel: "γ",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([-0.19, 1.40], [0.9, 3.2]).axes();
      chart.hline(3, { color: "var(--series-2)", dash: "5 4" });
      var pe = [], pi = [];
      for (var i = 0; i < D.gamma.thetaHat.length; i++) {
        pe.push([D.gamma.thetaHat[i], D.gamma.ext[i]]);
        pi.push([D.gamma.thetaHat[i], D.gamma.int[i]]);
      }
      chart.line(pe, { color: "var(--series-3)", width: 2.4, dash: "2 3" });
      chart.line(pi, { color: "var(--series-4)", width: 2.4, dash: "8 3 2 3" });
      chart.dots([[x, ge]], { color: "var(--series-3)", r: 6 });
      chart.dots([[x, gi]], { color: "var(--series-4)", r: 6 });
      ro.innerHTML = "θ̂<sub>2</sub>/δ = " + x.toFixed(2) +
        "：外部 γ = " + ge.toFixed(2) + "，每组最大样本量 " + (100 + 150 * ge).toFixed(0) +
        "；内部 γ = " + gi.toFixed(2) + "，每组最大样本量 " + (100 + 150 * gi).toFixed(0) + "。" +
        (ge >= 2.999 ? " 外部已触及上限。" : "") +
        (gi >= 2.999 ? " 内部已触及上限。" : "") +
        (Math.abs(ge - gi) < 0.01 ? " 两者相同。" : "");
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：在 $\hat\theta_2$ 较低时，两条规则都触及 $\gamma=3$ 的上限，因而相同；在 $\hat\theta_2\approx0.7\delta$ 附近，外部规则仍然加样本量（目标固定），内部规则也加（目标等于估计），两者接近；在 $\hat\theta_2$ 较高时，外部规则继续为 $0.7\delta$ 加样本量，内部规则则因 $\hat\theta_2$ 已经很大而保持 $\gamma=1$。这解释了为什么外部规则在中间区域比内部规则更「激进」。

### 22.3.4 总体功效与一个复算发现

把条件功效对 $Z_2$ 的继续域分布积分，得到总体功效。图 22.4 的总体视图与书中图 22.2(b)、22.3(b) 对应。关键数值：

| 设计 | 在 $\theta=0.7\delta$ 处的总体功效 | 在 $\theta=\delta$ 处 |
|---|---:|---:|
| 原设计（按 $\delta$ 设计） | 0.6209 | 0.8999 |
| 非自适应设计（一开始按 $0.7\delta$ 设计） | 0.8999 | 0.9960 |
| 外部信息自适应 | 0.8425 | 0.9819 |
| 内部信息自适应（本讲重算） | 0.8279 | 0.9746 |
| 内部信息自适应（书中印） | 0.880 | — |

**外部自适应**：本讲 R 复算 $0.8425$，书中 $0.842$，一致。这个值低于非自适应设计的 $0.9$，因为样本量增加只发生在部分路径，且 $\gamma$ 有上限 3；但它远高于原设计的 $0.621$，说明自适应确实挽回了大部分功效。

**内部自适应**：书中说在 $\theta=0.7\delta$ 处为 $0.880$。本讲按书中自己的规则重算，得到 $0.8279$。差异不是数值误差，而是 $0.05$ 量级。我们做了以下诊断：

- 在 $\theta=0.7\delta$ 下，分析 2 后继续的概率为 $0.9012$，前两次分析拒绝的概率为 $0.0678$。
- 如果对每条继续路径都假设修改后条件功效恰为 $0.9$（即把**目标**当成**实际**），总体功效为

$$
0.9\times0.9012+0.0678=0.8789,
$$

与书中的 $0.880$ 几乎完全一致。

- 但内部规则的目标是 $\theta=\hat\theta_2$ 下的 $0.9$，不是 $\theta=0.7\delta$ 下的 $0.9$。当 $\hat\theta_2>0.7\delta$ 时，$0.7\delta$ 是更小的效应，实际条件功效低于 $0.9$；当 $\hat\theta_2<0.7\delta$ 时，实际条件功效高于 $0.9$。把两者平均，得到 $0.8279$，低于 $0.8789$。

**结论**：书中 $0.880$ 很可能是把「目标条件功效 $0.9$」误当成「每条路径的实际条件功效」汇总得到的。表 22.2 的逐行数值是对的（本讲全部复现），但由这些逐行数值积分得到的总体功效应为 $0.828$，不是 $0.880$。图 22.3(b) 的虚线也因此偏高。这是原书的汇总错误，不是译本问题；见问题记录第 99 条。

**教学补充**：这个错误非常有教育意义。自适应设计的总体功效**不能**用「目标条件功效 × 继续概率 + 早期拒绝概率」来算，因为目标条件功效是在不同 $\hat\theta_2$ 下分别达到的，而总体功效是在**固定真实 $\theta$** 下对所有路径积分。前者是「规则的平均目标」，后者是「规则的实际频率性质」。两者只有在目标效应恰好等于真实效应时才一致。内部规则的目标随数据变化，所以两者不一致。

---

## 22.4 讨论

本章介绍了自适应试验设计的关键方法论，背景是样本量重评估。作者在 §22.4 指出：

- 第 24 章会回到样本量重评估，详细讨论可信度与统计效率；
- 第 23 章会介绍构造自适应设计的其他方法；
- 第 25 章及以后会把组合检验与多重检验结合，应用到无缝 Ⅱ/Ⅲ 期、带治疗选择的多组 Ⅲ 期、自适应多组多阶段、富集试验等场景。

**条件 Ⅰ 类错误的保持**：Proschan & Hunsberger（1995）提出，在设计修改后保持条件 Ⅰ 类错误概率，从而控制总体 Ⅰ 类错误。本章的组合检验也有这个性质：表 22.1 与表 22.2 第 3 列的条件 Ⅰ 类错误在设计修改后保持不变。第 23.5 节会说明：**任何在柔性自适应后仍能控制 Ⅰ 类错误概率的检验程序，都必须保持条件 Ⅰ 类错误概率**；因此 Proschan–Hunsberger 的进路与组合检验方法密切契合。

**作者观点**：作者把组合检验定位为「柔性自适应」的通用推断框架，而不是某一个具体的样本量规则。这一点很重要：组合检验不要求你预先写死 $\gamma(z_2)$ 的函数形式，只要求分析时用计划权重和阶段 Z 值。你可以根据 DSMB 的建议、外部信息、甚至未计划的会议讨论来决定样本量；只要决定是可预测的（在下一阶段数据收集前做出），Ⅰ 类错误就受保护。

**领域共识**：FDA（2019a）指南和欧美监管实践都强调前瞻性规划，但也承认监查委员会可能偏离预设算法。组合检验正好提供了指南所说的「不依赖于严格遵循该算法的检验与估计方法」。在实际申报中，通常仍要求预先说明可能的偏离范围、样本量上限和分析方法；「柔性」不等于「随意」。

**教学补充**：本章只解决了「检验」的问题，没有解决「估计」的问题。试验结束后，如何报告效应量、置信区间、P 值？直接用朴素 Z 反推的 MLE 会有偏，且样本量规则会影响其分布。第 23 章会讨论自适应试验后的 P 值、置信区间与点估计；第 24 章会讨论效率与可信度。读者应把本章看作「有效性」的地基，而不是完整的报告方案。

**本讲小结**：

1. 基于疗效数据的样本量修改会破坏典范联合分布；直接使用经典边界会膨胀 Ⅰ 类错误。
2. 组合检验用**固定的计划权重**和**阶段 Z 值**构造 $\tilde Z_k$，在 $\theta=0$ 下恢复典范分布，从而保持 Ⅰ 类错误。
3. 代价是后期数据被降权；$\gamma$ 越大，降权越明显。
4. 外部信息规则与内部信息规则是两种常见的 $\gamma$ 规则；前者目标固定，后者目标随期中估计变化。
5. 本章设计的总体功效：外部 $0.842$，内部重算 $0.828$（书中 $0.880$ 为汇总错误）。
6. 条件 Ⅰ 类错误的保持是柔性自适应的核心；后续章节把它推广到多重假设、治疗选择与亚组富集。

---

## 案例

### 案例 22.1　两阶段试验的未计划样本量增加（教学构造）

某两阶段单侧试验，$\alpha=0.025$，计划 $I_1=4$、$I_2=9$，采用 OBF 边界 $c_1=2.796$、$c_2=1.977$。第一阶段观测到 $Z_1=1.2$，继续。由于入组顺利，申办方在第二阶段把样本量增加，使实际 $I_2^*=16$。最终基于全部数据的朴素 Z 值为 $1.97$。

**问题**：若直接拿 $1.97$ 与 $1.977$ 比较，结论是不拒绝；这个结论对吗？组合检验会给出什么？

**解**：

先算阶段 Z 值。$S_1=Z_1\sqrt{I_1}=1.2\times2=2.4$，$S_2=1.97\times4=7.88$，所以

$$
Z^{(2)}=\frac{S_2-S_1}{\sqrt{I_2^*-I_1}}
=\frac{7.88-2.4}{\sqrt{16-4}}
=\frac{5.48}{3.464}=1.582.
$$

计划权重为

$$
w_1=\sqrt{\frac{4}{9}}=0.6667,\qquad
w_2=\sqrt{\frac{9-4}{9}}=0.7454.
$$

组合统计量：

$$
\tilde Z_2=0.6667\times1.2+0.7454\times1.582
=0.800+1.179=1.979.
$$

$1.979>1.977$，组合检验拒绝 $H_0$；而朴素 Z $=1.97<1.977$，不拒绝。两者结论相反。

**解释**：朴素 Z 把第二阶段 12 个单位的信息增量全部算进去，给了第二阶段更高的权重；组合检验仍按计划权重 $w_1,w_2$ 加权，第一阶段的 $Z_1=1.2$ 与第二阶段的 $Z^{(2)}=1.582$ 被放在计划时的权重结构里。由于第二阶段结果更好，按计划权重反而让组合统计量略高。更重要的是：**朴素 Z 的分布不是正态，不能直接用 1.977 这个边界**；组合 Z 在 $\theta=0$ 下仍是标准正态，1.977 是有效的。

**注意**：这个例子的数值是教学构造，不是原书数据；但它精确展示了 (22.4) 的算法。

### 案例 22.2　换一个 $\rho$：$\rho=2$ 的五次分析设计（教学构造）

重复 §22.3 的设计，但把消耗函数的指数改为 $\rho=2$。其他参数不变：$\alpha=0.025$、$\beta=0.1$、$K=5$、等距信息量。

**解**：用同一递推程序，找到使 $a_5=b_5$ 的 $I_{\max}$：

$$
I_{\max}=1.1008\,I_f=\frac{11.566}{\delta^2}.
$$

边界为

| $k$ | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| $a_k$ | −1.1311 | −0.0533 | 0.7363 | 1.4028 | 2.0524 |
| $b_k$ | 3.0902 | 2.7141 | 2.4726 | 2.2757 | 2.0524 |

在分析 2 的继续域内取 $z_2=1.5$（对应 $\hat\theta_2=1.5/\sqrt{I_2}$，$I_2=2I_{\max}/5=4.626$，所以 $\hat\theta_2=0.697\delta$）。计算得：

- 条件 Ⅰ 类错误 $0.0918$；
- 在 $\theta=0.7\delta$ 下的条件功效 $0.6678$；
- 为达到 $0.9$ 条件功效，$\gamma=2.18$，每组最大样本量 $100+150\times2.18=427$。

与 $\rho=3$ 的设计相比（同一点条件功效 $0.6719$、条件 Ⅰ 类错误 $0.0953$），$\rho=2$ 的前期边界更低、后期边界更高，条件功效略低，但最大信息量更大（$1.1008I_f$ 对 $1.049I_f$）。这体现了 $\rho$ 的选择在「早期停止机会」与「最大样本量」之间的权衡。

### 案例 22.3　DSMB 的两种建议：外部目标还是内部估计？（教学讨论）

某五次分析试验进行到分析 2，$Z_2=1.68$，$\hat\theta_2=0.8\delta$。DSMB 认为应该增加样本量。申办方有两种规则可选：

- **外部规则**：以 $\theta=0.7\delta$ 为目标，$\gamma=1.91$，每组最大样本量 $100+150\times1.91\approx387$；修改后在 $\theta=0.7\delta$ 下的条件功效为 $0.9$。
- **内部规则**：以 $\theta=\hat\theta_2=0.8\delta$ 为目标，$\gamma=1.46$，每组最大样本量 $319$；修改后在 $\theta=0.8\delta$ 下的条件功效为 $0.9$，但在 $\theta=0.7\delta$ 下只有 $0.836$。

**讨论**：

1. 如果申办方有外部证据支持 $0.7\delta$ 是临床相关的最小效应，外部规则更稳妥：它保证在 $0.7\delta$ 下有 $0.9$ 的条件功效，代价是更多样本。
2. 如果申办方相信期中估计 $0.8\delta$ 更接近真实，内部规则更经济：少 67 例/组，且在 $0.8\delta$ 下达到目标。但如果真实效应其实是 $0.7\delta$，内部规则的条件功效只有 $0.836$，达不到 $0.9$。
3. 两种规则都可以用组合检验分析，Ⅰ 类错误都受保护；区别在功效与样本量的权衡，不在有效性。
4. 监管沟通中，外部规则更容易解释（目标固定、可预先写进方案）；内部规则更「自适应」，但需要说明 $\hat\theta_2$ 的不确定性以及 $\gamma$ 上限的依据。

这个案例没有唯一正确答案；它想说明的是：**组合检验解决了「能不能改」的问题，「该不该改、按什么目标改」仍是设计判断。**

---

## 练习

<div class="exercise">
<div class="ex-num">练习 22.1　两阶段膨胀的积分</div>
<p>设 $I_1=1$，$I_2=2$ 当 $Z_1\ge1$，$I_2=3$ 当 $Z_1<1$。在 $\theta=0$ 下，写出 $Z_2\mid Z_1=z_1,I_2=m$ 的分布，并计算 $\mathrm{E}(Z_2)$ 与 $\Pr\{Z_2>1.96\}$。解释为什么后一个概率不是 $0.025$。</p>
<details><summary>展开答案</summary>
<div><p>条件分布为 $N(z_1/\sqrt m,1-1/m)$。于是</p>
<p>$\mathrm{E}(Z_2)=\int_{-\infty}^{1}(z/\sqrt3)\phi(z)dz+\int_{1}^{\infty}(z/\sqrt2)\phi(z)dz
=-\phi(1)/\sqrt3+\phi(1)/\sqrt2=0.0314$。</p>
<p>尾概率为 $\int [1-\Phi((1.96-z/\sqrt m)/\sqrt{1-1/m})]\phi(z)dz=0.0287$，其中 $m=2$ 当 $z\ge1$，$m=3$ 当 $z<1$。它不是 $0.025$，因为 $Z_2$ 的边际是混合分布，尾部比标准正态厚；$1.96$ 在混合分布下切掉的是 $2.87\%$，不是 $2.5\%$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 22.2　三阶段阶段 Z 值与权重</div>
<p>设 $K=3$，$I=(1,2,4)$，观测到 $Z_1=1.0$、$Z_2=1.5$、$Z_3=2.0$。计算 $Z^{(2)}$、$Z^{(3)}$、权重 $w_1,w_2,w_3$，并用 (22.3) 验证 $Z_3=2.0$。</p>
<details><summary>展开答案</summary>
<div><p>$\Delta I=(1,1,2)$。$Z^{(2)}=(1.5\sqrt2-1.0\sqrt1)/\sqrt1=2.121-1=1.121$；$Z^{(3)}=(2.0\sqrt4-1.5\sqrt2)/\sqrt2=(4-2.121)/1.414=1.329$。</p>
<p>权重：$w_1=\sqrt{1/4}=0.5$，$w_2=\sqrt{1/4}=0.5$，$w_3=\sqrt{2/4}=0.7071$。</p>
<p>由 (22.3)，$Z_3=(0.5\times1.0+0.5\times1.121+0.7071\times1.329)/\sqrt{0.25+0.25+0.5}
=(0.5+0.5605+0.9397)/1=2.0002$，与 $2.0$ 在舍入误差内一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 22.3　权重平方和</div>
<p>证明 $\sum_{j=1}^{k}w_j^2=I_k/I_K$，其中 $w_1=\sqrt{I_1/I_K}$，$w_j=\sqrt{(I_j-I_{j-1})/I_K}$。</p>
<details><summary>展开答案</summary>
<div><p>直接展开：</p>
<p>$\sum_{j=1}^{k}w_j^2=\frac{I_1}{I_K}+\frac{I_2-I_1}{I_K}+\cdots+\frac{I_k-I_{k-1}}{I_K}=\frac{I_k}{I_K}$。中间项全部抵消（望远镜求和）。这个等式说明 (22.3) 的分母恰好是 $\sqrt{I_k/I_K}$，因此 $Z_k$ 是阶段 Z 值的加权平均，权重平方和为 $I_k/I_K$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 22.4　条件不变性</div>
<p>设 $I_k^*$ 是分析 $k$ 时已知的可预测信息量（可以依赖 $Z_1,\ldots,Z_k$，但不能依赖未来的 $Z_{k+1},\ldots$）。证明在 $\theta=0$ 下，由 (T22.2) 与 (22.4) 定义的 $\tilde Z_1,\ldots,\tilde Z_K$ 服从典范联合分布。</p>
<details><summary>展开答案</summary>
<div><p>在 $\theta=0$ 下，$S_k-S_{k-1}$ 的均值为 0、方差为 $I_k^*-I_{k-1}^*$，且不同阶段的增量独立。因此 $Z^{(k)}=(S_k-S_{k-1})/\sqrt{I_k^*-I_{k-1}^*}$ 在给定 $I_k^*$ 时是 $N(0,1)$，并且与过去的阶段 Z 值独立。由于 $I_k^*$ 是可预测的，这个条件分布也是无条件分布；所以 $Z^{(1)},\ldots,Z^{(K)}$ 是独立标准正态。</p>
<p>(22.4) 是独立标准正态的固定线性组合再除以 $\sqrt{\sum w_j^2}$，因此 $\tilde Z_k$ 是标准正态；不同 $\tilde Z_k$ 的协方差为 $\sqrt{I_{k_1}/I_{k_2}}$（因为 $\operatorname{Cov}(\tilde Z_{k_1},\tilde Z_{k_2})=\sum_{j\le k_1}w_j^2/\sqrt{(I_{k_1}/I_K)(I_{k_2}/I_K)}=\sqrt{I_{k_1}/I_{k_2}}$）。这正是典范联合分布。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 22.5　耦合公式的量纲</div>
<p>书中写 $Z_A^{(k)}\sim N(\Delta I_k\sqrt\theta,1)$，并令 $Z_B^{(k)}=Z_A^{(k)}+(\Delta I_k^*-\Delta I_k)\sqrt\theta$。这个写法有什么问题？写出正确形式，并证明当 $\theta>0$ 且 $\Delta I_k^*\ge\Delta I_k$ 时 $Z_B^{(k)}\ge Z_A^{(k)}$。</p>
<details><summary>展开答案</summary>
<div><p>问题在量纲：$Z^{(k)}=(S_k-S_{k-1})/\sqrt{\Delta I_k}$，其均值是 $\theta\Delta I_k/\sqrt{\Delta I_k}=\theta\sqrt{\Delta I_k}$，不是 $\Delta I_k\sqrt\theta$。正确形式为</p>
<p>$Z_A^{(k)}\sim N(\theta\sqrt{\Delta I_k},1)$，$Z_B^{(k)}\sim N(\theta\sqrt{\Delta I_k^*},1)$，耦合为 $Z_B^{(k)}-Z_A^{(k)}=\theta(\sqrt{\Delta I_k^*}-\sqrt{\Delta I_k})$。</p>
<p>当 $\theta>0$ 且 $\Delta I_k^*\ge\Delta I_k$ 时，$\sqrt{\Delta I_k^*}\ge\sqrt{\Delta I_k}$，所以差非负，$Z_B^{(k)}\ge Z_A^{(k)}$。书中结论（功效随信息量增大）仍然成立，但公式应改正。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 22.6　单治疗组的降权</div>
<p>设 $m_1=m_2=100$，$\gamma=2$，$Z^{(1)}=2.0$，$\tilde Z^{(2)}=1.0$。计算组合统计量 $\tilde Z_2$ 与朴素统计量 $Z_{2,\text{naive}}$，并解释差异。</p>
<details><summary>展开答案</summary>
<div><p>$w_1=w_2=1/\sqrt2$，所以 $\tilde Z_2=(2.0+1.0)/\sqrt2=2.121$。</p>
<p>朴素统计量：第一阶段和 $=2.0\sqrt{100}=20$；第二阶段和 $=1.0\sqrt{200}=14.14$；合并 $Z=(20+14.14)/\sqrt{300}=1.971$。</p>
<p>组合统计量更高，因为第一阶段 $Z=2.0$ 高于第二阶段 $1.0$，而组合检验按计划权重给两阶段相同权重；朴素统计量给样本量翻倍的第二阶段更高权重，所以被较低的第二阶段结果拉低。若第二阶段结果更高，方向相反。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 22.7　设计边界</div>
<p>用 $\alpha=0.025$、$\beta=0.1$、$\rho=3$、$K=5$、等距信息量，计算 $I_f$、$I_{\max}$，并说明为什么 $I_{\max}=1.049I_f$。写出分析 2 的继续域。</p>
<details><summary>展开答案</summary>
<div><p>$I_f=(1.95996+1.28155)^2/\delta^2=10.5074/\delta^2$。取 $I_{\max}=1.049I_f=11.0223/\delta^2$ 时，$\rho=3$ 的上下边界在最终分析会合，$a_5\approx b_5\approx2.012$。</p>
<p>边界为 $a=(-1.6712,-0.4148,0.5003,1.2745,2.0115)$，$b=(3.5401,2.9743,2.6045,2.3057,2.0120)$。分析 2 的继续域为 $(-0.4148,2.9743)$，书中舍入为 $(-0.41,2.97)$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 22.8　条件 Ⅰ 类错误</div>
<p>在表 22.1 中，$z_2=2.10$ 时的条件 Ⅰ 类错误为 $0.2329$，而 $z_2=0$ 时为 $0.0036$。解释为什么前者这么大，以及它是否意味着总体 Ⅰ 类错误超过 $0.025$。</p>
<details><summary>展开答案</summary>
<div><p>$z_2=2.10$ 已接近上边界 $b_2=2.974$，即使真实 $\theta=0$，未来分析 3–5 仍很可能越过上边界，所以条件 Ⅰ 类错误高达 $0.2329$。$z_2=0$ 位于继续域中部，未来越界的机会很小，条件 Ⅰ 类错误只有 $0.0036$。</p>
<p>这不意味着总体 Ⅰ 类错误超过 $0.025$：总体 Ⅰ 类错误是对 $Z_2$ 的分布（在 $\theta=0$ 下）积分，条件 Ⅰ 类错误高的那些 $z_2$ 路径只占很小概率。组合检验的构造保证积分后恰为 $0.025$。条件 Ⅰ 类错误是路径特定的，不能直接与总体 $\alpha$ 比较。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 22.9　两种 $\gamma$ 规则</div>
<p>在 $\hat\theta_2=0.8\delta$（$z_2=1.68$）处，外部规则与内部规则分别给出 $\gamma=1.91$ 与 $1.46$。计算两种规则下的每组最大样本量，并说明为什么外部规则更「激进」。</p>
<details><summary>展开答案</summary>
<div><p>每组最大样本量 $=100+150\gamma$。外部：$100+150\times1.91=386.5$，约 $386$ 例/组；内部：$100+150\times1.46=319$ 例/组。</p>
<p>外部规则的目标固定为 $0.7\delta$，而当前估计是 $0.8\delta$；为了让 $0.7\delta$ 下的条件功效达到 $0.9$，需要更多样本。内部规则的目标是 $0.8\delta$，当前估计已经达到 $0.8\delta$，所以只需较少的样本就能在 $0.8\delta$ 下达到 $0.9$。因此外部规则更激进。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 22.10　条件功效的非单调性</div>
<p>在内部规则下，为什么 $\theta=0.7\delta$ 下的条件功效在 $\hat\theta_2$ 从 $0.63\delta$ 增到 $0.90\delta$ 时反而下降？</p>
<details><summary>展开答案</summary>
<div><p>在这个区间里，内部规则把 $\theta=\hat\theta_2$ 下的条件功效调到 $0.9$。$\hat\theta_2$ 越大，$0.7\delta$ 相对于 $\hat\theta_2$ 就越小；同一个 $0.9$ 的目标对应的绝对效应越小，所以 $0.7\delta$ 下的条件功效越低。区间之外，$\gamma$ 被卡在 3（低 $\hat\theta_2$）或 1（高 $\hat\theta_2$），条件功效随 $\hat\theta_2$ 增大而增大。这不是规则出错，而是「目标随数据变化」的自然结果。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 22.11　总体功效的诊断</div>
<p>已知在 $\theta=0.7\delta$ 下，分析 2 后继续的概率为 $0.9012$，前两次分析拒绝的概率为 $0.0678$。若把修改后的条件功效一律当作 $0.9$，总体功效是多少？这个数与书中 $0.880$ 有什么关系？为什么它不是真正的总体功效？</p>
<details><summary>展开答案</summary>
<div><p>$0.9\times0.9012+0.0678=0.8789$，与书中 $0.880$ 几乎一致。</p>
<p>但内部规则的目标是 $\theta=\hat\theta_2$ 下的 $0.9$，不是 $\theta=0.7\delta$ 下的 $0.9$。当 $\hat\theta_2>0.7\delta$ 时，$0.7\delta$ 是更小的效应，实际条件功效低于 $0.9$；当 $\hat\theta_2<0.7\delta$ 时，实际条件功效高于 $0.9$。逐路径积分得到 $0.8279$，不是 $0.8789$。真正的总体功效必须在固定真实 $\theta=0.7\delta$ 下对 $Z_2$ 的分布积分，不能用目标值代替实际值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 22.12　不用组合检验行不行？</div>
<p>有人提议：既然组合检验会降权，不如直接用朴素 Z，然后用模拟校准一个边界，使 Ⅰ 类错误为 $0.025$。这个方案在什么情况下可行？在什么情况下不可行？</p>
<details><summary>展开答案</summary>
<div><p>如果样本量规则完全预先写死、所有分支都在方案中，且边界可以用模拟或精确计算校准，那么这样做是可行的——本质上是一个「刚性自适应设计」，其频率性质可以在设计阶段算清楚。</p>
<p>如果样本量规则是未计划的、临时的、依赖外部信息或 DSMB 判断的，那么你无法在 simulating 时枚举所有可能的规则，也就无法校准边界；此时朴素 Z 的分布未知，Ⅰ 类错误没有保证。组合检验的价值正在于它不依赖具体规则，只要分析时用计划权重，就能保持有效性。所以「用模拟校准」只适用于刚性设计，不能替代柔性自适应的组合检验。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 22.13　信息监查与样本量重评估</div>
<p>各举一个例子说明「信息监查」与「样本量重评估」的区别，并说明哪一个会改变目标信息量。</p>
<details><summary>展开答案</summary>
<div><p>信息监查：方案假设标准差 $\sigma=10$，期中发现 $\sigma=12$，于是把每组样本量从 100 增到 144，以保持计划的信息量 $I_{\max}=n/\sigma^2$ 不变。目标信息量不变。</p>
<p>样本量重评估：方案按 $\delta=0.5$ 设计，期中估计 $\hat\theta=0.3$，申办方把每组样本量加倍，希望在更小的效应下仍有功效。目标信息量增大（从 $I_{\max}$ 增到 $I_{\max}^*$）。</p>
<p>前者依据滋扰参数，后者依据疗效数据；前者通常不破坏典范分布（若方差估计与疗效独立），后者必须用组合检验等方法保护 Ⅰ 类错误。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 22.14　监管语言</div>
<p>FDA（2019a）指南要求前瞻性规划预先设定哪三件事？组合检验如何满足「不依赖于严格遵循算法」的要求？</p>
<details><summary>展开答案</summary>
<div><p>指南要求预先设定：（1）期中分析的次数与时点；（2）适应性调整的类型；（3）统计推断方法与支配调整决策的具体算法。对样本量修改，还要求预先设定支配样本量修改的规则。</p>
<p>组合检验在分析时使用固定的计划权重 $w_k$ 和阶段 Z 值 $Z^{(k)}$，不要求实际执行的样本量规则与预设算法完全一致；只要每次修改是可预测的，$\theta=0$ 下的联合分布就不变。因此它提供了指南所说的「不依赖于严格遵循该算法的检验与估计方法」。当然，方案仍应说明可能的偏离范围、样本量上限和分析方法。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 自适应设计 | adaptive design | 允许在试验过程中根据累积数据修改设计的设计 |
| 样本量重新评估 | sample size re-assessment | 根据期中数据修改未来样本量；本章特指基于疗效数据的修改 |
| 组合检验统计量 | combination test statistic | 用计划权重把阶段 Z 值组合成的累积统计量 $\tilde Z_k$ |
| 阶段 Z 值 | stage-wise Z-value | 由某一阶段新增数据计算的标准化统计量 $Z^{(k)}$ |
| 累积检验统计量 | cumulative test statistic | 到分析 $k$ 为止的累积 Z 值 $Z_k$ 或 $\tilde Z_k$ |
| 计划信息量 | planned information | 设计阶段假定的 $I_1,\ldots,I_K$ |
| 观测信息量 | observed information | 实际累积的 $I_1^*,\ldots,I_K^*$ |
| 权重 | weight | $w_k=\sqrt{(I_k-I_{k-1})/I_K}$，固定在计划值上 |
| 条件不变性原理 | conditional invariance principle | 给定设计更改历史，$\tilde Z$ 在 $\theta=0$ 下仍有典范分布 |
| 独立增量 | independent increments | 得分统计量 $S_k$ 在不同阶段之间的增量独立 |
| 典范联合分布 | canonical joint distribution | $Z_k\sim N(\theta\sqrt{I_k},1)$，协方差 $\sqrt{I_{k_1}/I_{k_2}}$ |
| 条件功效 | conditional power | 给定当前 $Z_k=z_k$，未来拒绝 $H_0$ 的概率 |
| 条件 Ⅰ 类错误 | conditional type I error | 给定当前 $Z_k=z_k$ 且 $\theta=0$ 时，未来拒绝 $H_0$ 的概率 |
| 总体功效 | overall power | 对 $Z_k$ 的分布积分后的总拒绝概率 |
| 无效边界 | futility boundary | 下边界 $a_k$；越过则因无效停止 |
| 约束性的 | binding | 无效边界会被严格执行，影响 Ⅰ 类错误 |
| 错误消耗 | error spending | 按信息分数分配 $\alpha$ 或 $\beta$ 的方法 |
| $\rho$ 族 | rho family | 消耗函数 $\alpha t^\rho$ 的一族 |
| 降权 | downweighting | $\gamma>1$ 时后期数据在组合统计量中的相对权重下降 |
| 外部信息 | external information | 来自试验外部的证据，用于设定目标效应 |
| 内部信息 | internal information | 来自本试验期中估计的信息 |
| 期中估计 | interim estimate | $\hat\theta_k$，通常为 $Z_k/\sqrt{I_k}$ |
| 样本量倍数 | sample size factor $\gamma$ | 第 3–5 组样本量的放大倍数 |
| 朴素统计量 | naive statistic | 直接用全部数据计算的 $Z$，未按计划权重降权 |
| 可信分析 | credible analysis | 让监管者和读者相信分析未因自适应而偏倚的呈现方式 |

---

## 易错点

1. **把信息监查当成样本量重评估。** 信息监查调整样本量以维持目标信息量，依据是方差、事件率等滋扰参数；样本量重评估改变目标信息量，依据是疗效数据。两者的 Ⅰ 类错误风险不同。
2. **以为「只要事先写了规则」就不会膨胀 Ⅰ 类错误。** 刚性设计可以校准，但如果你用经典边界而不重新校准，仍然会膨胀；关键是分析时是否使用了正确的联合分布。
3. **修改后用朴素 Z 与经典边界比较。** 朴素 Z 的分布不是正态，经典边界无效；必须用组合统计量 $\tilde Z_k$。
4. **用观测信息量重新计算权重。** 权重必须来自计划信息量；如果用 $I_k^*$ 重算 $w_k$，$\tilde Z_k$ 在 $\theta=0$ 下不再是标准正态。
5. **忘记 $I_k^*$ 必须是可预测的。** 如果样本量规则偷看了未来数据，阶段 Z 值的独立性被破坏，组合检验失效。
6. **把 $\gamma$ 当成信息量倍数。** $\gamma$ 是样本量倍数；信息增量乘以 $\gamma$，阶段 Z 的均值乘以 $\sqrt\gamma$，不是 $\gamma$。
7. **计算条件功效时漏掉无效边界。** 未来某个 $Z_j\le a_j$ 会让试验停止，不再有机会拒绝；漏掉它会高估条件功效。
8. **为非自适应 $0.7\delta$ 设计做 $\beta$ 消耗时用 $\delta$。** 该设计的功效目标在 $0.7\delta$，$\beta$ 消耗应在 $0.7\delta$ 下计算；用 $\delta$ 会得到不同的边界。
9. **以为条件不变性对 $\theta\ne0$ 也成立。** 它只保证 $\theta=0$ 下的分布；$\theta>0$ 时 $\tilde Z$ 的均值取决于修改规则，不能直接用原设计的功效。
10. **以为修改后 $\tilde Z_k$ 的均值还是 $\theta\sqrt{I_k}$。** 由于降权，均值是 $\theta[I_2+\sqrt\gamma(I_k-I_2)]/\sqrt{I_k}$（以第 2 次分析后修改为例），低于 $\theta\sqrt{I_k}$。
11. **把书中的 $0.880$ 当作内部自适应的总体功效。** 逐行积分得到 $0.8279$；$0.880$ 是把目标 $0.9$ 当成实际条件功效的汇总结果。
12. **混淆条件 Ⅰ 类错误与总体 Ⅰ 类错误。** 条件 Ⅰ 类错误可以很高（如 $z_2$ 接近上界时的 $0.5707$），但积分后仍是 $0.025$。
13. **两阶段例子的尾概率公式写错。** 应该是 $1-\Phi((1.96-z/\sqrt m)/\sqrt{1-1/m})$，不是 $\Phi((z/\sqrt m-1.96)/\cdots)$ 的某个变体；符号错一点，尾概率就会从 $0.0287$ 变成 $0.97$。
14. **以为组合检验能完全恢复非自适应设计的功效。** 外部自适应在 $0.7\delta$ 处只有 $0.842$，低于非自适应设计的 $0.9$；降权和 $\gamma$ 上限都有代价。
15. **忘记 $\gamma$ 的上限。** 上限 3 意味着低效应时条件功效可能达不到 $0.9$；表中 $z_2=0$ 处修改后只有 $0.6095$。
16. **把 $\theta=\hat\theta_2$ 下的条件功效当成 $\theta=0.7\delta$ 下的条件功效。** 内部规则的目标随数据变化；报告时必须说清是在哪个 $\theta$ 下计算。
17. **沿用书中耦合公式的 $\sqrt\theta$。** 正确形式是 $Z_B^{(k)}-Z_A^{(k)}=\theta(\sqrt{\Delta I_k^*}-\sqrt{\Delta I_k})$；量纲错了，结论虽然碰巧不变，但推导不成立。

---

## 原书与译本问题记录

| 编号 | 位置 | 问题 | 本讲处理 |
|---|---|---|---|
| 92 | 译本 `chapter33.html` 页首（PDF 439–449） | 标「原书第 439–449 页」，这是 PDF 物理页；印刷页是 414–424 | 全讲引用印刷页，并说明偏移 +25 |
| 93 | 原书 §22.2 单治疗组例子（印刷页 418） | 「The information for θ is $I_2=m_1/\sigma^2$ at analysis 1」把第一次分析的信息量写成 $I_2$，应为 $I_1$ | 第 22.2.5 节用 $I_1=m_1/\sigma^2$ |
| 94 | 原书 §22.2 耦合论证（印刷页 417） | 写 $Z_A^{(k)}\sim N(\Delta I_k\sqrt\theta,1)$；均值应为 $\theta\sqrt{\Delta I_k}$，量纲才一致 | 第 22.2.4 节用正确形式，并说明书中错误 |
| 95 | 原书 §22.2 耦合公式（印刷页 417） | 写 $Z_B^{(k)}=Z_A^{(k)}+(\Delta I_k^*-\Delta I_k)\sqrt\theta$；应为 $Z_A^{(k)}+\theta(\sqrt{\Delta I_k^*}-\sqrt{\Delta I_k})$ | 第 22.2.4 节用 (T22.1) |
| 96 | 原书 §22.2 $\theta<0$ 的耦合（印刷页 418） | 写 $Z_B^{(k)}=Z_A^{(k)}+\Delta I_k^*\sqrt{\theta'}$；应为 $Z_A^{(k)}+\theta'\sqrt{\Delta I_k^*}$ | 第 22.2.4 节按正确形式讲解 |
| 97 | 原书 §22.2（印刷页 417） | $(\tilde Z_1,\ldots,\tilde{\tilde Z}_K)$ 出现双重波浪号 | 第 22.2.3 节用 $(\tilde Z_1,\ldots,\tilde Z_K)$ |
| 98 | 译本 §22.1（印刷页 415） | 最大信息量水平被排成 $\mathbb{Z}_5$；英文为 $\mathcal I_5$ | 第 22.1.1 节用 $I_5$ |
| 99 | 原书 §22.3.3（印刷页 423） | 称内部信息自适应设计在 $\theta=0.7\delta$ 处的总体功效为 $0.880$；按书中逐行规则积分得 $0.8279$，而 $0.9\times0.9012+0.0678=0.8789$，说明 $0.880$ 把目标条件功效当成了实际条件功效 | 第 22.3.4 节保留书中数值并给出重算与诊断；图 22.4 用重算值 |
| 100 | 译本 §22.2（印刷页 416） | 组合统计量序列被排成 $\{\tilde Z_1,\dot{\widetilde{\dots}},\tilde Z_K\}$，中间是排版噪声 | 第 22.2.2 节用 $\{\tilde Z_1,\ldots,\tilde Z_K\}$ |
| 101 | 译本 §22.1（印刷页 414） | 「本文采用该词的狭义」中的「本文」指代不清；英文为「Here, we use the term...」，应指本章 | 第 22.1 节改写为「本章采用该词的狭义」 |
| 102 | 译本 §22.3.1（印刷页 419） | 边界记号排成 $(a_1,,b_1)$，多一个逗号 | 第 22.3.1 节用 $(a_1,b_1)$ |

---

## 复现记录

本讲所有数值由 `code/chapter-22.R` 在 R 4.6.0 下实际运行，**仅使用 base R**，不依赖 `mvtnorm`；耗时 **296.52 秒**（约 4 分 57 秒）。输出保存在 `/tmp/ch22-r-output.txt`；数据写入 `data/ch22-table1.csv`、`data/ch22-table2.csv`、`data/ch22-conditional-curves.csv`、`data/ch22-power-curves.csv` 与 `assets/ch22-data.js`。

**引例复算**：$\mathrm{E}(Z_2)=0.0314$，$\Pr\{Z_2>1.96\}=0.0287$，与书中一致。

**设计复算**：$I_f=10.5074/\delta^2$，$I_{\max}=11.0223/\delta^2$，$I_{\max}/I_f=1.049$；边界 $a=(-1.6712,-0.4148,0.5003,1.2745,2.0115)$，$b=(3.5401,2.9743,2.6045,2.3057,2.0120)$；分析 2 继续域 $(-0.4148,2.9743)$，与书中 $(-0.41,2.97)$ 一致。

**表 22.1 复算**：12 行的条件 Ⅰ 类错误、修改前条件功效、$\gamma$、修改后条件功效全部复算；条件 Ⅰ 类错误与书中四位一致，条件功效在最后一位有 $\pm0.0002$ 的差异（如 $z_2=1.68$ 行 $0.72842$ vs 书中 $0.7285$；$z_2=0$ 行 $0.6094$ vs 书中 $0.6095$）。这些差异来自数值积分网格与舍入。

**表 22.2 复算**：12 行全部复算；$\gamma$ 的四舍五入与书中一致（$1.46,2.22,3.00$ 等），条件功效在最后一位有 $\pm0.0001$ 的差异（如 $z_2=0.84$ 行 $0.4328$ vs 书中 $0.4327$）。

**总体功效**：原设计在 $\theta=0.7\delta$ 处 $0.6209$、在 $\theta=\delta$ 处 $0.8999$；非自适应 $0.7\delta$ 设计在 $0.7\delta$ 处 $0.8999$；外部自适应在 $0.7\delta$ 处 $0.8425$（书中 $0.842$，一致）；内部自适应重算 $0.8279$（书中 $0.880$，不一致，见问题记录第 99 条）。诊断：在 $\theta=0.7\delta$ 下继续概率 $0.9012$、前两次拒绝概率 $0.0678$，$0.9\times0.9012+0.0678=0.8789$，与书中 $0.880$ 几乎相同。

**未复现项**：

- 书中图 22.4/22.5 的曲线没有逐点数字化比对；本讲用精确数值积分重算，只在关键点（$0.7\delta$、$\delta$、$z_2=1.68$ 等）与书中数值对照。
- 书中 $0.880$ 的内部总体功效无法按书中规则复现；本讲认为它是汇总错误，而不是数值精度问题。
- 书中的 250 例/组、550 例/组上限是示例设定；本讲沿用这些设定，但没有从原始试验数据重建它们。

---

## 复习清单

- [ ] 我能用一句话区分信息监查与样本量重评估。
- [ ] 我能写出两阶段例子的条件分布，并解释 $Z_2$ 的边际为什么是混合分布。
- [ ] 我能复现 $\mathrm{E}(Z_2)=0.0314$ 与 $\Pr\{Z_2>1.96\}=0.0287$。
- [ ] 我能写出 $Z^{(k)}$ 的定义 (22.1) 并说明它在 $\theta=0$ 下是独立标准正态。
- [ ] 我能写出权重 (22.2) 并证明 $\sum_{j\le k}w_j^2=I_k/I_K$。
- [ ] 我能把 $Z_k$ 写成阶段 Z 的加权平均 (22.3)，并手算一个三阶段例子。
- [ ] 我能解释为什么观测信息量改变时权重仍然用计划值。
- [ ] 我能陈述条件不变性原理，并说明它为什么要求 $I_k^*$ 可预测。
- [ ] 我能按 (a)–(c) 三步设计一个带样本量修改的试验。
- [ ] 我能写出正确的耦合公式，并指出书中 $\sqrt\theta$ 的量纲错误。
- [ ] 我能用耦合论证说明 $\theta>0$ 时增大信息量提高功效、$\theta<0$ 时 Ⅰ 类错误不超过 $\alpha$。
- [ ] 我能写出单治疗组的 (22.5)–(22.6)，并解释 $\gamma>1$ 时的降权。
- [ ] 我能复算 $I_f=10.51/\delta^2$、$I_{\max}=1.049I_f$ 与五次分析边界。
- [ ] 我能解释分析 2 的继续域 $(-0.415,2.974)$ 与条件 Ⅰ 类错误的关系。
- [ ] 我能复现表 22.1 的至少三行（$z_2=2.10,1.47,0.84$）。
- [ ] 我能复现表 22.2 的至少三行，并解释内部规则的 $\gamma$ 为什么通常小于外部规则。
- [ ] 我能解释 $\hat\theta_2$ 从 $0.63\delta$ 到 $0.90\delta$ 时条件功效的非单调性。
- [ ] 我能计算外部与内部规则下的每组最大样本量 $100+150\gamma$。
- [ ] 我能说明为什么外部自适应在 $0.7\delta$ 处的总体功效是 $0.842$，低于非自适应设计的 $0.9$。
- [ ] 我能解释书中 $0.880$ 与重算 $0.8279$ 的差异，并说明 $0.8789$ 的诊断含义。
- [ ] 我能说清「目标条件功效」与「实际总体功效」的区别。
- [ ] 我能列出组合检验的三个操作步骤，并说明每一步用什么信息量。
- [ ] 我能把条件 Ⅰ 类错误的保持与第 23.5 章的结论联系起来。
- [ ] 我能说出至少三个后续章节的应用场景：无缝 Ⅱ/Ⅲ 期、治疗选择、MAMS、富集。

> **下一讲**：[第 23 章　自适应组合检验](23-adaptive-combination-tests.html) —— 本章用固定的计划权重把阶段 Z 值组合起来；下一讲把组合检验推广到 P 值组合、条件 Ⅰ 类错误函数、多阶段组合，以及自适应试验后的 P 值、置信区间与点估计。
