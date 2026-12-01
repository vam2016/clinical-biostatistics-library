# 第 19 章　多元终点

> 「多个终点不是把几张单变量表钉在一起。真正的问题是：你愿意为『所有终点一起好』这个结论，付出多少样本量；又是否愿意接受一个在某个终点上变差、却被平均值掩盖的治疗。」
>
> 本章对应原书第 19 章，印刷页 358–373（PDF 物理页 383–398）。引文为教学转述，不是原文直译。书中定理、例子与数值按原书转述；凡标「教学构造」的模拟、图表与案例，都是讲解需要而构造，不是原书数据。

## 学习目标

读完这一讲，你应该能够：

1. 说明多终点试验的三类策略：复合/汇总终点、分别检验加多重性校正、全局统计量，并说出各自的适用条件。
2. 写出 Bonferroni 成组序贯程序：每个终点在 $\alpha/p$ 水平上检验，停止于任一终点首次拒绝。
3. 读懂表 19.1–19.2 的 Pocock 与 O'Brien–Fleming 常数，并能由 $C_B(K,\alpha/p)$ 算出各次分析的临界值 $c_k$。
4. 说明 Bonferroni 为什么在终点高度正相关时保守，以及它忽略了「有几个终点偏离」这一信息。
5. 写出 Hotelling 的 $\chi^2$ 统计量 (19.1) 与 $T^2$ 统计量 (19.2)，并说明已知/未知协方差两种情形。
6. 用 (19.3) 把 $T^2$ 化成 F 统计量，读出表 19.3 的 $F$、P 值与标称显著性水平。
7. 说明 Hotelling 的 omnibus 检验为什么不适合临床试验：它对方向不一致的备择也有功效。
8. 写出 O'Brien 的 GLS 统计量 (19.4)，解释 $J$ 的作用，以及 $J^T\Sigma_k^{-1}$ 出现负分量时的问题。
9. 写出 $J$ 的稳健选择 (19.5)，并说明它为什么能避免负权重。
10. 推导单样本与两样本问题中 GLS 统计量的典范分布：$\theta$、$\mathcal I_k$ 与 $\delta$ 的关系 (19.6)–(19.7)。
11. 写出未知协方差下的 $t$ 版本 (19.8)，说明它的渐近正态性与小维数下的表现。
12. 说明共同主要终点的监管定义、决策区域 (19.9)–(19.10) 与 L 形继续域，并能计算相关性对功效的影响。

## 先修检查

- **典范联合分布**：$Z_k\sim N(\theta\sqrt{\mathcal I_k},1)$、$\operatorname{Corr}(Z_{k_1},Z_{k_2})=\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$。见第 3 讲。
- **成组序贯边界**：Pocock、O'Brien–Fleming 常数与临界值形式 $c_k=C\sqrt{K/k}$。见第 2 讲。
- **多元正态与二次型**：若 $Z\sim N_p(0,\Sigma)$，则 $Z^T\Sigma^{-1}Z\sim\chi^2_p$；Hotelling $T^2$ 与 F 的关系。
- **矩阵求逆与广义最小二乘**：$\Sigma^{-1}$、$(J^T\Sigma^{-1}J)^{-1}$、GLS 估计。
- **多重检验**：族错误率 FWER、Bonferroni 不等式。第 20 讲会系统展开。
- **R 基础**：`solve`、`mvtnorm::pmvnorm`、`pf`、`pt`；不要求手算高维积分。

---

## 19.1 引言：多终点的三类策略

### 19.1.1 复合终点与汇总评分

临床试验的期中分析常常同时看多项结局。Pocock、Geller & Tsiatis (1987) 的慢性呼吸病交叉试验看三项肺功能：呼气峰流速、用力呼气量、用力肺活量；NINDS 卒中试验用四个评定量表；O'Brien (1984) 的糖尿病神经功能研究甚至用了 34 个肌电变量。这些终点可能无序，也可能有重要性次序。

最省事的办法是把多个终点压成一个标量：

- **复合终点**：取首个事件发生时间，如「全因死亡」「无进展生存」「主要不良心血管事件」。
- **有序评分**：把严重程度编码成 0、1、2，例如结核研究中的「无结核/疑似/确诊」。
- **加权指数**：女性健康倡议的激素替代试验把五个二元结局按外部数据赋权 0.5、0.18、0.35、0.15、1.00，合成一个加权组合指数。

一旦压成标量，问题就回到单变量：前几章的 $Z$ 或 $t$ 监查方法都能直接用。代价是**临床含义可能被压掉**：加权指数里的 0.5 与 1.00 凭什么？复合终点里，一个死亡和一个非致死事件同等计数是否合理？当各终点性质差别很大（例如一个疗效、一个安全性），把它们合并甚至可能根本不该做。

### 19.1.2 两类多元程序

不压成标量时，多数方法分两类：

1. **分别检验 + 多重性校正**：对每个终点各跑一个单变量成组序贯检验，用 Bonferroni 或其他程序控制 FWER。优点是每个终点的结果都保留、边界可以不同、终点类型可以不同；缺点是不利用相关性，正相关时保守。
2. **全局统计量**：用一个汇总统计量驱动停止决策，例如 Hotelling 的 $T^2$、O'Brien 的 GLS。优点是能利用相关结构、在多个终点同向偏离时更灵敏；缺点是「全局显著」不告诉你哪个终点有效，且方向不一致时可能给出无临床意义的结论。

本章先讲 Bonferroni，再讲 Hotelling 与 O'Brien，最后讲共同主要终点——它介于两者之间：每个终点都要赢，但不用 Bonferroni 的 $\alpha/p$，而是用多元联合分布精确计算「全部赢」的概率。

---

## 19.2 Bonferroni 程序

### 19.2.1 分别检验与水平分配

设共有 $p$ 个终点，每个终点各有一个成组序贯检验。若每个检验都在水平 $\alpha/p$ 上做，则

$$
\Pr\{\text{至少一个真实原假设被拒绝}\}
\le \sum_{j=1}^{p}\Pr\{\text{第 }j\text{ 个真实原假设被拒绝}\}
\le p\cdot\frac{\alpha}{p}=\alpha.
$$

这就是 Bonferroni 不等式。它不要求终点之间独立，也不要求分布相同；只要每个单变量检验的 Ⅰ 类错误不超过 $\alpha/p$，族层面就受控。停止规则是：**任一终点在任一分析处首次拒绝，就停止并宣布该终点显著**。

临界值仍取 O'Brien–Fleming 形式

$$
c_k=C_B(K,\alpha/p)\sqrt{\frac{K}{k}},\qquad k=1,\ldots,K,
$$

或 Pocock 常数 $c_k=C_P(K,\alpha/p)$。表 19.1 与表 19.2 把第 2 章的常数表扩展到 $\alpha=0.05$、$p=1,\ldots,6,10$。

表 19.1–19.2 的节选（$K=4$，双侧，$\alpha=0.05$；表中两行分别为 OBF 与 Pocock）：

| $p$ | 1 | 2 | 3 | 4 | 5 | 6 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|
| $C_B(4,0.05/p)$ | 2.024 | 2.289 | 2.435 | 2.534 | 2.609 | 2.669 | 2.833 |
| $C_P(4,0.05/p)$ | 2.361 | 2.625 | 2.768 | 2.865 | 2.939 | 2.997 | 3.156 |

注意 $p=1$ 列就是普通单终点 OBF/Pocock 常数；$p$ 增大时常数缓慢上升，因为每个检验的名义水平从 $0.05$ 降到 $0.05/p$。

### 19.2.2 常数与例子

设 $K=4$、$p=3$、族层面双侧 $\alpha=0.05$。每个终点用 OBF，查表得 $C_B(4,0.05/3)=2.435$，于是

$$
c_1=2.435\sqrt{4}=4.870,\quad
c_2=2.435\sqrt{2}=3.444,\quad
c_3=2.435\sqrt{4/3}=2.812,\quad
c_4=2.435.
$$

对应的双侧名义显著性水平为

$$
\alpha_k'=2\{1-\Phi(c_k)\}
=0.000001,\ 0.0006,\ 0.0049,\ 0.0149.
$$

在每次分析，对三个终点各算边际双侧 P 值，只要有一个小于 $\alpha_k'$ 就停止。若不做 Bonferroni 校正、直接用 $C_B(4,0.05)=2.024$，名义水平变成 $0.00005,0.0042,0.0194,0.0430$，每个终点的 Ⅰ 类错误都是 $0.05$，族层面远大于 $0.05$。

R 复算给出 $C_B(4,0.05/3)=2.4347$，$c_k=4.869,3.443,2.811,2.435$，与书一致（末位舍入）。名义水平为 $1.1\times10^{-6},5.75\times10^{-4},4.93\times10^{-3},1.49\times10^{-2}$。

**交互演示：图 19.1　Bonferroni 校正下的停止边界**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 19.1　终点数 $p$ 如何抬高 OBF/Pocock 边界</p>
    <p class="viz-sub">$K=4$ 次分析，族层面双侧 $\alpha=0.05$，每个终点在 $\alpha/p$ 上检验。纵轴为临界值 $c_k$；$p=1$ 是单终点基线。常数取自原书表 19.1–19.2。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f191-p">终点数 $p$</label>
        <select id="f191-p">
          <option value="0">1（无校正）</option>
          <option value="1">2</option>
          <option value="2" selected>3</option>
          <option value="3">4</option>
          <option value="4">5</option>
          <option value="5">6</option>
          <option value="6">10</option>
        </select>
      </div>
      <div class="ctl">
        <label for="f191-t">边界类型</label>
        <select id="f191-t">
          <option value="obf">O'Brien–Fleming</option>
          <option value="pocock">Pocock</option>
        </select>
      </div>
    </div>
    <div id="f191"></div>
    <div class="viz-readout" id="f191-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>所选 $p$</span>
      <span class="item"><span class="swatch" style="background:var(--ink-2)"></span>$p=1$ 基线</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f191");
    var selP = document.getElementById("f191-p");
    var selT = document.getElementById("f191-t");
    var ro = document.getElementById("f191-readout");
    if (!host || !window.Sequential || !selP) return;
    var S = window.Sequential;
    var pvals = [1, 2, 3, 4, 5, 6, 10];
    var obf = [2.024, 2.289, 2.435, 2.534, 2.609, 2.669, 2.833];
    var poc = [2.361, 2.625, 2.768, 2.865, 2.939, 2.997, 3.156];
    function cs(C) { return [1, 2, 3, 4].map(function (k) { return C * Math.sqrt(4 / k); }); }
    var opts = {
      height: 340,
      margin: { top: 22, right: 26, bottom: 48, left: 58 },
      xDomain: [1, 4], yDomain: [1.8, 6.0],
      xTickValues: [1, 2, 3, 4],
      yTickValues: [2, 3, 4, 5, 6],
      xLabel: "分析 k", yLabel: "临界值 c_k",
      xFormat: function (v) { return v.toFixed(0); },
      yFormat: function (v) { return v.toFixed(1); }
    };
    function draw() {
      var idx = +selP.value;
      var arr = selT.value === "obf" ? obf : poc;
      var base = cs(arr[0]);
      var cur = cs(arr[idx]);
      var chart = new S.Chart(host, opts);
      chart.setScales([1, 4], [1.8, 6.0]).axes();
      chart.line([[1, base[0]], [2, base[1]], [3, base[2]], [4, base[3]]],
        { color: "var(--ink-2)", width: 1.6, dash: "5 4" });
      chart.line([[1, cur[0]], [2, cur[1]], [3, cur[2]], [4, cur[3]]],
        { color: "var(--series-1)", width: 2.4 });
      chart.dots([[1, cur[0]], [2, cur[1]], [3, cur[2]], [4, cur[3]]],
        { color: "var(--series-1)", r: 4 });
      ro.innerHTML = "p=" + pvals[idx] + "（" + (selT.value === "obf" ? "OBF" : "Pocock") +
        "）：C=" + arr[idx].toFixed(3) + "，c=( " +
        cur.map(function (v) { return v.toFixed(3); }).join(" / ") + " )。";
    }
    selP.addEventListener("change", draw);
    selT.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：把 $p$ 从 1 拉到 10，OBF 的第一临界值从 4.05 升到 5.67，末次从 2.02 升到 2.83。Pocock 的边界更平，但整体也上移。$p$ 越大，每个终点的「获胜门槛」越高；这不是因为终点本身变了，而是因为你要为「至少一个假阳性」付保费。

### 19.2.3 优缺点

Bonferroni 的优点很实际：

- **简单、稳健**：不要求终点独立、同分布、同类型；
- **保留每个终点的身份**：可以分别报告，边界可以不同，信息量可以不同；
- **易于监管沟通**：每个终点在 $\alpha/p$ 上检验，规则清楚。

缺点同样明显：

1. **没有利用相关性**。若两个终点高度正相关，它们基本上在重复测量同一件事；Bonferroni 仍按两个独立检验收费，因而过度保守。
2. **没有利用「有几个终点显著」**。一个终点勉强显著，和五个终点都显著，Bonferroni 的停止规则只看「有没有一个」。
3. **功效可能很低**。当各终点效应都不大、但方向一致时，Bonferroni 可能一个都检不出，而全局统计量可以把证据合起来。

第 2 点在第 19.3 节的例子中会看得很清楚：Hotelling 的 $T^2$ 把三个终点的中等证据合成显著，而 Bonferroni 连未校正的 OBF 都过不了。

---

## 19.3 成组序贯 Hotelling 检验

### 19.3.1 已知协方差：χ² 统计量

设第 $k$ 次分析得到 $p$ 维汇总统计量

$$
\mathbf Y_k=(Y_{1k},\ldots,Y_{pk})^T,
\qquad k=1,\ldots,K.
$$

检验 $H_0:E(Y_{1k})=\cdots=E(Y_{pk})=0$ 对所有 $k$，备择为一般情形。先假定 $\operatorname{Var}(\mathbf Y_k)$ 完全已知，把每个分量除以标准差，得到标准化向量

$$
\mathbf Z_k=(Z_{1k},\ldots,Z_{pk})^T,
$$

每个分量在 $H_0$ 下方差为 1、均值为 0。令 $\Sigma_k$ 为 $\mathbf Z_k$ 的相关矩阵。若底层数据多元正态，则

$$
Q_k=\mathbf Z_k^T\Sigma_k^{-1}\mathbf Z_k
\tag{19.1}
$$

在 $H_0$ 下服从 $\chi^2_p$。Jennison & Turnbull (1991b, 1997b) 证明序列 $\{Q_k\}$ 是马尔可夫的，并给出联合分布；他们表中的常数可用来构造 $Q_k$ 的边界，使总 Ⅰ 类错误为 $\alpha$。

直观上，(19.1) 把 $p$ 个标准正态分量按相关结构「白化」后取平方和。若各分量独立，$Q_k$ 就是 $\sum_j Z_{jk}^2$；若高度正相关，$\Sigma_k^{-1}$ 会降低有效维度，$Q_k$ 的自由度名义上仍是 $p$，但分布更集中。

### 19.3.2 未知协方差：Hotelling 的 T²

临床试验中 $\operatorname{Var}(\mathbf Y_k)$ 通常未知。对每个终点 $j$，用原始数据算方差估计，构造 Student 化统计量 $t_{jk}$；令

$$
\mathbf t_k=(t_{1k},\ldots,t_{pk})^T,
$$

并用数据估计相关矩阵 $\hat\Sigma_k$。考察量

$$
T_k^2=\mathbf t_k^T\hat\Sigma_k^{-1}\mathbf t_k
\tag{19.2}
$$

是 Hotelling 的 $t$ 平方统计量，边际分布为 Hotelling 的 $\mathcal T_p^2(\nu_k)$，其中 $\nu_k$ 是 $\hat\Sigma_k$ 的自由度：

- 单样本：$\nu_k=n_k-1$；
- 配对比较：$\nu_k=n_k-1$；
- 两治疗组平行、协方差相同：$\nu_k=n_{Ak}+n_{Bk}-2$；
- 两周期交叉、两种顺序协方差相同：同样 $\nu_k=n_{Ak}+n_{Bk}-2$。

相继 $T_k^2$ 的精确联合分布涉及重复 Wishart 变量，非常复杂。实用做法是第 4 章的「显著性水平进路」：把 (19.2) 的观测值与正态理论边界对应的 $\mathcal T_p^2(\nu)$ 百分位比较。利用

$$
\mathcal T_p^2(\nu)=\frac{p\nu}{\nu-p+1}F_{p,\nu-p+1},
\tag{19.3}
$$

可以把 $T_k^2$ 化成

$$
F_k=\frac{\nu_k-p+1}{p\nu_k}T_k^2
\sim F_{p,\nu_k-p+1},
$$

再与第 2 章 OBF/Pocock 的标称显著性水平 $\alpha_k'$ 比较。

### 19.3.3 例子与表 19.3

设 $p=3$、$K=4$，观测到

$$
\mathbf t_1=(2.01,1.92,1.39)^T,\quad
\mathbf t_2=(1.86,2.00,1.55)^T,
$$
$$
\mathbf t_3=(1.89,2.15,1.53)^T,\quad
\mathbf t_4=(1.92,1.93,1.74)^T,
$$

相关矩阵分别为

$$
\hat\Sigma_1=\begin{pmatrix}1&0.20&0.02\\0.20&1&0.03\\0.02&0.03&1\end{pmatrix},\quad
\hat\Sigma_2=\begin{pmatrix}1&0.21&0.03\\0.21&1&0.05\\0.03&0.05&1\end{pmatrix},
$$
$$
\hat\Sigma_3=\begin{pmatrix}1&0.17&0.02\\0.17&1&0.04\\0.02&0.04&1\end{pmatrix},\quad
\hat\Sigma_4=\begin{pmatrix}1&0.12&0.02\\0.12&1&0.03\\0.02&0.03&1\end{pmatrix},
$$

自由度 $\nu=(12,25,35,48)$。由 (19.2) 算得

$$
T_1^2=8.155,\quad T_2^2=8.193,\quad T_3^2=9.045,\quad T_4^2=9.356.
$$

以 $T_1^2$ 为例，$\nu_1=12$，

$$
F_1=\frac{12-3+1}{3\times12}\times8.155=2.265,
$$

P 值为 $\Pr\{F_{3,10}>2.265\}=0.1433$。四次分析的完整工作表如下（表 19.3 的复算）：

| $k$ | $\nu_k$ | $T_k^2$ | $F_k$ | $\Pr\{F_{3,\nu_k-2}>F_k\}$ | 标称水平 $\alpha_k'$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 12 | 8.155 | 2.265 | 0.1433 | 0.00005 |
| 2 | 25 | 8.193 | 2.513 | 0.0837 | 0.0042 |
| 3 | 35 | 9.045 | 2.843 | 0.0527 | 0.0194 |
| 4 | 48 | 9.356 | 2.989 | 0.0406 | 0.0430 |

前三次的 P 值都大于 $\alpha_k'$，继续；第四次 $0.0406<0.0430$，拒绝 $H_0$。注意表中的 $\alpha_1'$ 在书里印作 $0.0001$，而正文按 $2\{1-\Phi(4.048)\}$ 算得 $0.00005$；这是原书表 19.3 的舍入/排版不一致，见问题记录。

**交互演示：图 19.2　Hotelling 检验的 P 值与标称边界**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 19.2　Hotelling $T^2$：观测 P 值与 OBF 标称水平</p>
    <p class="viz-sub">纵轴为 $-\log_{10}$ P 值；观测曲线高于边界曲线时拒绝。数据取自原书表 19.3 的四次分析，边界按未校正 OBF（$C_B(4,0.05)=2.024$）计算。</p>
  </div>
  <div class="viz-body">
    <div id="f192"></div>
    <div class="viz-readout" id="f192-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>观测 $-\log_{10}P$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>边界 $-\log_{10}\alpha_k'$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f192");
    var ro = document.getElementById("f192-readout");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var obs = [0.8438, 1.0773, 1.2782, 1.3915];
    var bnd = [4.2880, 2.3768, 1.7119, 1.3672];
    var chart = new S.Chart(host, {
      height: 340,
      margin: { top: 22, right: 26, bottom: 48, left: 60 },
      xDomain: [1, 4], yDomain: [0, 5.0],
      xTickValues: [1, 2, 3, 4],
      yTickValues: [0, 1, 2, 3, 4, 5],
      xLabel: "分析 k", yLabel: "−log10(P)",
      xFormat: function (v) { return v.toFixed(0); },
      yFormat: function (v) { return v.toFixed(1); }
    });
    chart.setScales([1, 4], [0, 5.0]).axes();
    chart.line(bnd.map(function (v, i) { return [i + 1, v]; }),
      { color: "var(--series-2)", width: 2.2, dash: "6 4" });
    chart.line(obs.map(function (v, i) { return [i + 1, v]; }),
      { color: "var(--series-1)", width: 2.4 });
    chart.dots(obs.map(function (v, i) { return [i + 1, v]; }),
      { color: "var(--series-1)", r: 4 });
    chart.dots(bnd.map(function (v, i) { return [i + 1, v]; }),
      { color: "var(--series-2)", r: 3.5 });
    ro.innerHTML = "观测 P 值 0.1433/0.0837/0.0527/0.0406；边界 0.00005/0.0042/0.0194/0.0430。" +
      "前三次观测线都在边界下方，第四次越过边界，停止并拒绝 H0。";
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：$-\log_{10}$ 尺度把「P 值小」变成「点高」。第 1 次分析边界高得离谱（$5\times10^{-5}$），观测 P 值 0.14 差得很远；第 4 次边界降到 0.043，观测 0.041 刚好越过。这就是 OBF 的「前严后松」：早期要求极强证据，末期接近普通显著性。

### 19.3.4 omnibus 的局限

Hotelling 检验对**任何方向**的偏离都有功效。若 $\mathbf t_3=(1.89,-2.15,1.53)^T$，即第二个终点方向相反，则

$$
T_3^2=12.379,\qquad F=3.891,\qquad \Pr\{F_{3,33}>3.891\}=0.017.
$$

第三次分析就会拒绝 $H_0$。但数据说的是「治疗在两个终点更好、在另一个终点更差」，这不能支持「某个治疗整体更优」的结论。正相关还会让负分量的证据更强——这在数学上正确，在临床解释上却是灾难。

Hotelling 适合工业质量控制：任何分布变化都值得报警。临床试验关心的是**方向一致**的备择：治疗在所有终点上不变差、至少在多数终点上更好。下一节的 O'Brien 检验正是为这个方向设计的。

---

## 19.4 O'Brien 检验的成组序贯版本

### 19.4.1 GLS 统计量

O'Brien (1984) 检验的原假设是多元分布均值为零，备择是**所有分量均值同号**。适当定义反应变量后，这就是「一个治疗在所有结局上优于另一个」的表述。

先假定方差与相关已知，每次分析有标准化向量 $\mathbf Z_k=(Z_{1k},\ldots,Z_{pk})^T$，每个分量在 $H_0$ 下均值 0、方差 1。O'Brien 的广义最小二乘统计量为

$$
\mathcal Z_k=\frac{\mathbf J^T\Sigma_k^{-1}\mathbf Z_k}
{(\mathbf J^T\Sigma_k^{-1}\mathbf J)^{1/2}},
\tag{19.4}
$$

其中 $\Sigma_k$ 是 $\mathbf Z_k$ 的相关矩阵，$\mathbf J$ 的各分量为正，通常表示各终点在标准化尺度上的相对差异（可理解为权重）。常用 $\mathbf J=(1,\ldots,1)^T$，它对「每个终点的标准化改善量相同」的备择最优。此时 $\mathcal Z_k$ 是 $Z_{1k},\ldots,Z_{pk}$ 的线性组合，与其他变量相关程度低的变量会得到更大权重——因为 $\Sigma^{-1}$ 会「去相关」，独立信息更值钱。

### 19.4.2 J 的选择与负权重

$\mathbf J$ 不一定取全 1。若希望检验对别的方向更灵敏，可以换 $\mathbf J$。但 Tang、Geller & Pocock (1993) 指出：对某些 $\mathbf J$，甚至对 $\mathbf J=(1,\ldots,1)^T$，向量 $\mathbf J^T\Sigma_k^{-1}$ 可能出现负分量，导致某些终点的权重为负。此时若 $\mathbf Z_k$ 的均值落在正卦限或负卦限的特定方向，GLS 统计量的期望为 0——在本来该有高功效的备择区域，功效只有 $\alpha$。

为避免这种「方向反转」，他们建议选 $\mathbf J$ 使 $\mathbf J^T\Sigma_k^{-1}$ 没有负分量，并且在正/负卦限上最大化最小功效。非序贯情形下，取

$$
\mathbf J^T=(\phi_1,\ldots,\phi_p)\Sigma,
\tag{19.5}
$$

其中 $\Sigma$ 是标准化统计量的相关矩阵，$\phi_j^2$ 是 $\Sigma^{-1}$ 的第 $j$ 个对角元素。可以验证 $\mathbf J^T\Sigma^{-1}=(\phi_1,\ldots,\phi_p)$，分量全为正。成组序贯中，若 $\Sigma_k$ 不随 $k$ 变，可直接用 $\Sigma=\Sigma_k$；若 $\Sigma_k$ 随 $k$ 变，(19.5) 不能直接套用，需要另行选择并在方案中说明。

### 19.4.3 单样本与两样本的典范分布

#### 单样本

观测独立 $p$ 维正态 $\mathbf X_1,\mathbf X_2,\ldots$，均值 $\boldsymbol\mu$、协方差 $\tilde\Sigma$。检验 $H_0:\boldsymbol\mu=\boldsymbol\mu_0$。到分析 $k$ 有 $n_k$ 个观测，均值 $\bar{\mathbf X}_k$。分量

$$
Z_{jk}=\frac{\bar X_{jk}-\mu_{0j}}{\sqrt{\sigma_j^2/n_k}},
$$

写成向量

$$
\mathbf Z_k=M(\bar{\mathbf X}_k-\boldsymbol\mu_0)\sqrt{n_k},
$$

其中 $M=\operatorname{diag}(1/\sigma_1,\ldots,1/\sigma_p)$。于是

$$
\mathbf Z_k\sim N_p\!\left(M(\boldsymbol\mu-\boldsymbol\mu_0)\sqrt{n_k},\,M\tilde\Sigma M\right).
\tag{19.6}
$$

所以 $\Sigma_k=M\tilde\Sigma M$ 不依赖 $k$。令

$$
\boldsymbol\delta^T=\mathbf J^T M^{-1}=(J_1\sigma_1,\ldots,J_p\sigma_p),
\tag{19.7}
$$

则边际上

$$
\mathcal Z_k\sim N(\theta\sqrt{\mathcal I_k},1),
$$

其中

$$
\theta=\frac{\boldsymbol\delta^T\tilde\Sigma^{-1}(\boldsymbol\mu-\boldsymbol\mu_0)}
{\boldsymbol\delta^T\tilde\Sigma^{-1}\boldsymbol\delta},
\qquad
\mathcal I_k=n_k(\boldsymbol\delta^T\tilde\Sigma^{-1}\boldsymbol\delta).
$$

若 $\boldsymbol\mu-\boldsymbol\mu_0=\lambda\boldsymbol\delta$，则 GLS 统计量可写成

$$
\mathcal Z_k=\frac{\hat\lambda_k}{\sqrt{\operatorname{Var}(\hat\lambda_k)}},
\qquad
\hat\lambda_k=\frac{\boldsymbol\delta^T\tilde\Sigma^{-1}(\bar{\mathbf X}_k-\boldsymbol\mu_0)}
{\boldsymbol\delta^T\tilde\Sigma^{-1}\boldsymbol\delta}.
$$

#### 两样本

平衡设计，每组 $n_k$ 个 $p$ 维正态观测，共同协方差 $\tilde\Sigma$。检验 $H_0:\boldsymbol\mu_A=\boldsymbol\mu_B$，备择是 $\boldsymbol\mu_A-\boldsymbol\mu_B$ 各分量同号。分量

$$
Z_{jk}=\frac{\bar X_{Ajk}-\bar X_{Bjk}}{\sqrt{2\sigma_j^2/n_k}},
$$

向量形式

$$
\mathbf Z_k=M(\bar{\mathbf X}_{Ak}-\bar{\mathbf X}_{Bk})\sqrt{n_k/2},
$$

$$
\mathbf Z_k\sim N_p\!\left(M(\boldsymbol\mu_A-\boldsymbol\mu_B)\sqrt{n_k/2},\,M\tilde\Sigma M\right).
$$

同样 $\Sigma_k=M\tilde\Sigma M$ 不依赖 $k$。用 (19.7) 定义 $\boldsymbol\delta$，则

$$
\mathcal Z_k\sim N(\theta\sqrt{\mathcal I_k},1),
\qquad
\theta=\frac{\boldsymbol\delta^T\tilde\Sigma^{-1}(\boldsymbol\mu_A-\boldsymbol\mu_B)}
{\boldsymbol\delta^T\tilde\Sigma^{-1}\boldsymbol\delta},
\qquad
\mathcal I_k=\frac{n_k}{2}(\boldsymbol\delta^T\tilde\Sigma^{-1}\boldsymbol\delta).
$$

若 $\boldsymbol\mu_A-\boldsymbol\mu_B=\lambda\boldsymbol\delta$，$\mathcal Z_k$ 就是 $\lambda$ 的 GLS 估计的标准化值。序列 $\mathcal Z_1,\ldots,\mathcal Z_K$ 具有典范联合分布 (3.1)，于是第 2–8 章的单侧/双侧成组序贯方法都能直接用。

方向解释：若 $\boldsymbol\mu_A-\boldsymbol\mu_B$ 沿 $\boldsymbol\delta$ 方向，$\theta>0$；反向则 $\theta<0$。因为 $\mathbf J$ 各分量正，治疗 A 在所有终点上优效时 $\theta$ 通常为正；治疗 B 全面优效时 $\theta$ 通常为负。单侧检验适合「证明某个特定治疗全面优效」，双侧检验适合「检出任一方的全面优效」。

### 19.4.4 未知协方差与 t 版本

实践中协方差未知。把 $\mathbf Z_k$ 的分量换成 $t$ 统计量，$\Sigma_k$ 换成估计 $\hat\Sigma_k$，GLS 变为

$$
\mathcal Z_k=\frac{\mathbf J^T\hat\Sigma_k^{-1}\mathbf t_k}
{(\mathbf J^T\hat\Sigma_k^{-1}\mathbf J)^{1/2}}.
\tag{19.8}
$$

两治疗组问题中，$\mathbf t_k$ 的 $p$ 个分量是逐变量两样本 $t$，$\hat\Sigma_k$ 是治疗组内合并相关矩阵。

(19.8) 是 $t$ 统计量的组合，本身不服从 Student $t$，但渐近正态。Pocock、Geller & Tsiatis (1987) 的模拟显示：$p=2$ 或 3 时，即使 $\hat\Sigma_k$ 的自由度低到 10，正态近似也相当好；$p$ 增大后近似变差，需要进一步工作确定临界值。

为补偿 $t$ 分量的额外变异性，可以用自由度为 $\nu_k$ 的 $t$ 分布百分位作为连续临界值，显著性水平仍取自正态理论的 OBF/Pocock——这就是第 4 章的「显著性水平进路」。

### 19.4.5 例子与表 19.4

仍用上一节的数据，取 $\mathbf J=(1,1,1)^T$，边界用双侧 $\alpha=0.05$ 的 OBF。由 (19.8) 算得

| $k$ | $\nu_k$ | $\mathcal Z_k$ | $\Pr\{|t_{\nu_k}|>|\mathcal Z_k|\}$ | $\alpha_k'$ |
|---:|---:|---:|---:|---:|
| 1 | 12 | 2.817 | 0.0155 | 0.00005 |
| 2 | 25 | 2.843 | 0.0088 | 0.0042 |
| 3 | 35 | 2.974 | 0.0053 | 0.0194 |
| 4 | 48 | 3.055 | 0.0037 | 0.0430 |

第三次分析：$0.0053<0.0194$，停止并拒绝 $H_0$，比 Hotelling 早一次。原因正是 O'Brien 对「所有终点同向偏离」最灵敏：三个 $t$ 分量都在 2 左右，GLS 把它们合成 2.97；Hotelling 的 $T^2$ 虽然也显著，但要到第四次才越过边界。

若把第二个分量的符号在每个阶段都改成负的，GLS 变为

$$
\mathcal Z_1=0.889,\quad \mathcal Z_2=0.872,\quad \mathcal Z_3=0.795,\quad \mathcal Z_4=1.020,
$$

始终不显著；而 Hotelling 对同样的修改数据在第三次就拒绝。这个对照说明：**全局统计量的选择，本质上是在选择你愿意检验的备择假设**。

**交互演示：图 19.3　O'Brien GLS 与 Hotelling 的方向敏感性**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 19.3　同向与反向数据的 GLS 路径</p>
    <p class="viz-sub">实线为原始数据的 O'Brien GLS 统计量；虚线为把第二个分量符号取反后的路径；灰色虚线为 OBF 参照边界 $c_k=C_B(4,0.05)\sqrt{4/k}$。实际检验按 $t_{\nu_k}$ 与 $\alpha_k'$，此处用正态尺度展示方向。</p>
  </div>
  <div class="viz-body">
    <div id="f193"></div>
    <div class="viz-readout" id="f193-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>原始数据</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>第二分量取反</span>
      <span class="item"><span class="swatch" style="background:var(--ink-2)"></span>OBF 参照边界</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f193");
    var ro = document.getElementById("f193-readout");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var orig = [2.817, 2.843, 2.974, 3.055];
    var mod = [0.889, 0.872, 0.795, 1.020];
    var bnd = [4.0486, 2.8628, 2.3375, 2.0243];
    var chart = new S.Chart(host, {
      height: 340,
      margin: { top: 22, right: 26, bottom: 48, left: 58 },
      xDomain: [1, 4], yDomain: [0, 4.5],
      xTickValues: [1, 2, 3, 4],
      yTickValues: [0, 1, 2, 3, 4],
      xLabel: "分析 k", yLabel: "GLS 统计量",
      xFormat: function (v) { return v.toFixed(0); },
      yFormat: function (v) { return v.toFixed(1); }
    });
    chart.setScales([1, 4], [0, 4.5]).axes();
    chart.line(bnd.map(function (v, i) { return [i + 1, v]; }),
      { color: "var(--ink-2)", width: 1.8, dash: "5 4" });
    chart.line(orig.map(function (v, i) { return [i + 1, v]; }),
      { color: "var(--series-1)", width: 2.4 });
    chart.line(mod.map(function (v, i) { return [i + 1, v]; }),
      { color: "var(--series-2)", width: 2.4, dash: "6 4" });
    chart.dots(orig.map(function (v, i) { return [i + 1, v]; }),
      { color: "var(--series-1)", r: 4 });
    chart.dots(mod.map(function (v, i) { return [i + 1, v]; }),
      { color: "var(--series-2)", r: 3.5 });
    ro.innerHTML = "原始数据 2.817/2.843/2.974/3.055，第三次越过边界；" +
      "第二分量取反后 0.889/0.872/0.795/1.020，始终不显著。同样的数据换方向，结论相反。";
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：原始路径在第三次升到 2.97，越过 2.34 的参照边界；取反路径一直在 1.0 附近。Hotelling 对取反数据反而更容易拒绝，因为 $T^2$ 只看「偏离零」，不看方向；O'Brien 只看「所有分量同向为正」。两者没有绝对优劣，只有备择假设是否匹配。

### 19.4.6 样本量效率

设计试验时，可能要在「单个选定终点」与「多终点 GLS」之间选。Tang、Gnecco & Geller (1989a) 证明：当存在多个相关终点时，用 GLS 可以显著节省样本量；所需样本量**不大于**相应各单变量检验中最小者。设计阶段相关矩阵通常未知，但可以用这个上界做保守规划：取各单变量检验中最小的最大样本量，仍能获得效率增益。

直观理解：若 $p$ 个终点同向、效应量相同，GLS 的非中心参数约为单个终点的 $\sqrt{p/(1+(p-1)\bar\rho)}$ 倍；$\bar\rho$ 越低，增益越大。极端地，若各终点独立且效应相同，GLS 的非中心参数是单个终点的 $\sqrt p$ 倍；达到同样功效，所需样本量约为单终点的 $1/p$。相关越高，增益越小；完全相关时没有增益。

---

## 19.5 基于其他全局统计量的检验

O'Brien 的 GLS 不是唯一选择。Tang、Geller & Pocock (1993) 还研究了基于 Tang、Gnecco & Geller (1989b) 的近似似然比（ALR）统计量的成组序贯检验。ALR 的分布是 chi-bar-squared（混合卡方），不是渐近正态，前面章节的临界值表不适用；但可以用模拟生成边界。他们给出了 $\alpha=0.05$、两种边界形状（Pocock 式常数显著性、Lan–DeMets 误差消耗）的临界值表。

非参数方向也有工作：O'Brien (1984) 考虑秩和统计量；Wei & Johnson (1985) 用 U 统计量的线性组合合并终点；Su & Lachin (1992) 用汇总秩统计量做成组序贯；Lin (1991) 把秩方法用于多元生存数据。

这些方法的共同点是：**用一个全局统计量换效率，代价是解释变复杂**。选哪种，取决于终点类型、样本量、相关结构，以及监管是否接受「全局显著」作为主要结论。

---

## 19.6 基于边际准则的检验：共同主要终点

### 19.6.1 监管定义

合并终点的一个问题是汇总测量可能没有临床意义。若一个终点是疗效、另一个是安全性，把它们相加尤其荒谬。Kittelson et al. (2016) 用二维获益–风险图表示抗血栓药物的 trade-off：一条原假设曲线在平面上划出获益区域。

当终点性质不同、但每个都必须赢时，FDA (2022) 用**共同主要终点**（co-primary endpoints）这个词。其逻辑是：对某些疾病，两个或多个特征都关键到「必须证明药物对每一个都有治疗效应，才算有效」。偏头痛试验、联合疫苗试验都是例子。FDA 明确拒绝「把每个终点的 $\alpha$ 从 0.05 提高到 0.06 或 0.07」来补偿功效损失；CHMP (2016) 也要求每个主要变量在同一个显著性水平上被拒绝。

共同主要终点与「多个主要终点中至少一个显著」不同：后者需要多重检验程序控制 FWER；前者要求**全部**显著，因此 Ⅰ 类错误自动受控（每个都按 $\alpha$ 检验，全部拒绝的概率在 $H_0$ 下不超过 $\alpha$），但功效会随终点数增加而下降。

### 19.6.2 统一表述与决策区域

设第 $k$ 次分析有标准化 $p$ 维统计量 $\mathbf Z_k$，其分布为多元正态，均值为

$$
(\theta_1\sqrt{\mathcal I_{1k}},\ldots,\theta_p\sqrt{\mathcal I_{pk}}),
$$

相关矩阵 $\Sigma_k$。信息 $\mathcal I_{jk}$ 与 $\Sigma_k$ 已知，未知参数 $\boldsymbol\theta=(\theta_1,\ldots,\theta_p)$ 在 $p$ 维空间 $\Omega$ 中。

更具体地，对第 $j$ 个变量设定不可接受阈值 $\epsilon_j$ 与可接受阈值 $\delta_j$（$\epsilon_j<\delta_j$）：$\theta_j\le\epsilon_j$ 为明确不可接受，$\theta_j\ge\delta_j$ 为明确可接受，中间为不确定。若某终点只要求不劣于标准，则可令 $\delta_j=+\infty$（单侧判据）。这把 $\Omega$ 分成 $3^p$ 个区域，但最终只需两个决策：接受或拒绝新治疗。对疗效试验，适当平移后，可接受区域常写成

$$
\Omega_A=\{\boldsymbol\theta:\theta_j>0\ \text{对所有 }j=1,\ldots,p\}.
\tag{19.9}
$$

令 $\Omega_R=\Omega\setminus\Omega_A$。若 $\boldsymbol\theta\in\Omega_R$，应拒绝新治疗。对给定程序，记 $\pi(\boldsymbol\theta)$ 为在 $\boldsymbol\theta$ 下判定「有利于新治疗」的概率。把 $\boldsymbol\theta\in\Omega_R$ 时接受新治疗视为 Ⅰ 类错误，要求

$$
\sup_{\boldsymbol\theta\in\Omega_R}\pi(\boldsymbol\theta)\le\alpha.
\tag{19.10}
$$

对每个终点 $j$，用一个单侧成组序贯检验，临界值 $a_{jk}<b_{jk}$，统计量 $Z_{j1},\ldots,Z_{jK}$。合并规则：

- 若在某个分析 $k$，**所有** $p$ 个检验都拒绝 $H_{0,j}$（$Z_{jk}\ge b_{jk}$），停止并接受新治疗；
- 若**任何一个**检验接受 $H_{0,j}$（$Z_{jk}\le a_{jk}$），停止并拒绝新治疗；
- 否则继续。

即

$$
A_k=\{\mathbf Z_k:Z_{jk}\ge b_{jk}\ \forall j\},
$$

$$
R_k=\{\mathbf Z_k:Z_{jk}\le a_{jk}\ \text{对某个 }j\},
$$

$$
C_k=\{\mathbf Z_k:Z_{jk}>a_{jk}\ \forall j,\ \text{且 }Z_{jk}<b_{jk}\ \text{对某个 }j\}.
$$

因为每个单变量检验在 $K$ 处 $a_{jK}=b_{jK}$，试验必在 $K$ 处终止。

关键结论：**只要每个单变量检验的 Ⅰ 类错误为 $\alpha$，则无论 $\Sigma_k$ 是什么，(19.10) 都满足**。原因是在 $\Omega_R$ 上，$\pi(\boldsymbol\theta)$ 的上确界出现在某个 $\theta_j=0$、其余分量趋于无穷时；此时总体结论由第 $j$ 个单变量检验决定，而它的 Ⅰ 类错误不超过 $\alpha$。

### 19.6.3 L 形继续域

$p=2$ 时，继续域 $C_k$ 是「L 形」：$Z_1$ 和 $Z_2$ 都不能太低（否则拒绝），但至少有一个还没高到接受。图 19.5 用滑块展示这个几何。

**交互演示：图 19.5　两个共同主要终点的 L 形继续域**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 19.5　共同主要终点的接受、拒绝与继续区域</p>
    <p class="viz-sub">两个标准化终点，边界取 $a_{1k}=a_{2k}=a$、$b_{1k}=b_{2k}=b$ 以简化展示；实际设计可对每个终点用不同边界。绿色为接受（两者都高），红色为拒绝（任一太低），中间为继续。教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f195-a">下边界 $a$ <output id="f195-a-out">-0.5</output></label>
        <input type="range" id="f195-a" min="-1.5" max="1" step="0.1" value="-0.5">
      </div>
      <div class="ctl">
        <label for="f195-b">上边界 $b$ <output id="f195-b-out">2.5</output></label>
        <input type="range" id="f195-b" min="1.5" max="4" step="0.1" value="2.5">
      </div>
    </div>
    <div id="f195"></div>
    <div class="viz-readout" id="f195-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>接受（两者都 ≥ b）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>拒绝（任一 ≤ a）</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>继续（L 形）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f195");
    var aa = document.getElementById("f195-a");
    var bb = document.getElementById("f195-b");
    var ro = document.getElementById("f195-readout");
    if (!host || !window.Sequential || !aa) return;
    var S = window.Sequential;
    var opts = {
      height: 360,
      margin: { top: 22, right: 26, bottom: 48, left: 58 },
      xDomain: [-3, 5], yDomain: [-3, 5],
      xTickValues: [-3, -2, -1, 0, 1, 2, 3, 4, 5],
      yTickValues: [-3, -2, -1, 0, 1, 2, 3, 4, 5],
      xLabel: "Z₁", yLabel: "Z₂",
      xFormat: function (v) { return v.toFixed(0); },
      yFormat: function (v) { return v.toFixed(0); }
    };
    function draw() {
      var a = +aa.value, b = +bb.value;
      if (b <= a + 0.4) b = a + 0.4;
      document.getElementById("f195-a-out").textContent = a.toFixed(1);
      document.getElementById("f195-b-out").textContent = b.toFixed(1);
      var chart = new S.Chart(host, opts);
      chart.setScales([-3, 5], [-3, 5]).axes();
      chart.rect(-3, -3, a + 3, 8, { color: "var(--series-2)", opacity: 0.20 });
      chart.rect(-3, -3, 8, a + 3, { color: "var(--series-2)", opacity: 0.20 });
      chart.rect(b, b, 5 - b, 5 - b, { color: "var(--series-3)", opacity: 0.22 });
      chart.rect(a, a, b - a, 5 - a, { color: "var(--series-1)", opacity: 0.12 });
      chart.rect(a, a, 5 - a, b - a, { color: "var(--series-1)", opacity: 0.12 });
      chart.vline(a, { color: "var(--series-2)", dash: "5 4" });
      chart.hline(a, { color: "var(--series-2)", dash: "5 4" });
      chart.vline(b, { color: "var(--series-3)", dash: "5 4" });
      chart.hline(b, { color: "var(--series-3)", dash: "5 4" });
      var mid = a + (b - a) / 2;
      var ax = b + 0.2 * (5 - b);
      var ay = 5 - 0.2 * (5 - b);
      chart.label(-2.7, 4.3, "拒绝", { color: "var(--series-2)" });
      chart.label(ax, ay, "接受", { color: "var(--series-3)" });
      chart.label(mid, mid, "继续", { color: "var(--series-1)" });
      ro.innerHTML = "a=" + a.toFixed(1) + "，b=" + b.toFixed(1) +
        "：接受需 Z₁≥b 且 Z₂≥b；拒绝为 Z₁≤a 或 Z₂≤a；其余为继续。" +
        "L 形的拐角在 (a,a)，两个臂分别沿 Z₁ 和 Z₂ 延伸。";
    }
    aa.addEventListener("input", draw);
    bb.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：把 $b$ 拉高，绿色接受区缩小，继续区变大；把 $a$ 拉高（更严的无效边界），红色拒绝区扩大。L 形的含义是：只要一个终点已经确定失败，就没必要等另一个；但要宣布成功，必须两个都过线。这个规则不需要 $\alpha/p$，因为「两个都过」在 $H_0$ 下的概率已经被每个 $\alpha$ 的单变量检验控制。

### 19.6.4 相关性与功效

共同主要终点的最大代价是功效。设 $p=2$、单侧 $\alpha=0.025$、每个终点标准化效应相同，且单个终点在功效 $0.9$ 处设计。R 复算给出：

表中「共同主要 $n$ 倍数」是把共同主要功效恢复到 $0.9$ 所需的样本量倍数；Bonferroni 与 GLS 列仅作同一组边际效应下的运行特征对照。

| $\rho$ | 单终点 | 共同主要 | Bonferroni | GLS | 共同主要 $n$ 倍数 |
|---:|---:|---:|---:|---:|---:|
| 0.00 | 0.900 | 0.810 | 0.975 | 0.996 | 1.23 |
| 0.20 | 0.900 | 0.817 | 0.962 | 0.987 | 1.22 |
| 0.50 | 0.900 | 0.832 | 0.938 | 0.963 | 1.19 |
| 0.80 | 0.900 | 0.856 | 0.902 | 0.927 | 1.13 |
| 0.95 | 0.900 | 0.878 | 0.872 | 0.907 | 1.07 |

读法：

- $\rho=0$ 时，共同主要功效是 $0.9^2=0.81$；相关性越高，两个终点越像同一个，功效越接近 $0.9$。
- 要把共同主要功效拉回 $0.9$，样本量需乘 $1.07$–$1.23$；终点越独立，代价越大。
- Bonferroni「至少一个」与共同主要检验的是**不同的假设**：前者只要一个赢，后者要求两个都赢。把两者的功效直接比较没有意义；表中并列只是展示「同一组边际效应下，不同决策规则的运行特征」。
- GLS 功效最高，但它检验的是「整体同向偏离」，不保证每个终点都显著；监管要的是共同主要，不能用 GLS 替代。

**交互演示：图 19.4　相关性如何改变三种规则的功效**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 19.4　共同主要、Bonferroni 与 GLS 的功效</p>
    <p class="viz-sub">$p=2$、单侧 $\alpha=0.025$；效应量取「单个终点功效 0.9」。横轴为两终点相关系数 $\rho$。数据由第 19 讲 R 脚本计算，教学构造，不是原书表格。</p>
  </div>
  <div class="viz-body">
    <div id="f194"></div>
    <div class="viz-readout" id="f194-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>共同主要（两者都显著）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Bonferroni（至少一个）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>GLS</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f194");
    var ro = document.getElementById("f194-readout");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var rho = [0, 0.2, 0.5, 0.8, 0.95];
    var both = [0.810, 0.817, 0.832, 0.856, 0.878];
    var bonf = [0.975, 0.962, 0.938, 0.902, 0.872];
    var gls = [0.996, 0.987, 0.963, 0.927, 0.907];
    var chart = new S.Chart(host, {
      height: 340,
      margin: { top: 22, right: 26, bottom: 48, left: 62 },
      xDomain: [0, 0.95], yDomain: [0.78, 1.0],
      xTickValues: [0, 0.2, 0.5, 0.8, 0.95],
      yTickValues: [0.80, 0.85, 0.90, 0.95, 1.00],
      xLabel: "相关系数 ρ", yLabel: "功效",
      xFormat: function (v) { return v.toFixed(2); },
      yFormat: function (v) { return v.toFixed(2); }
    });
    chart.setScales([0, 0.95], [0.78, 1.0]).axes();
    chart.hline(0.9, { color: "var(--ink-2)", dash: "5 4" });
    function series(vals, color, dash) {
      chart.line(rho.map(function (x, i) { return [x, vals[i]]; }),
        { color: color, width: 2.2, dash: dash || null });
      chart.dots(rho.map(function (x, i) { return [x, vals[i]]; }),
        { color: color, r: 3.6 });
    }
    series(both, "var(--series-1)");
    series(bonf, "var(--series-2)", "6 4");
    series(gls, "var(--series-3)", "2 3");
    ro.innerHTML = "ρ=0：共同主要 0.810、Bonferroni 0.975、GLS 0.996；" +
      "ρ=0.95：0.878、0.872、0.907。共同主要随 ρ 上升而接近 0.9；" +
      "Bonferroni 的「至少一个」在三者中下降最快，因为它把 α 分给两个检验。";
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：共同主要曲线随 $\rho$ 上升，因为两个终点越来越「同义」；Bonferroni 曲线下降，因为每个检验只分到 $\alpha/2$，而相关性不能让它的门槛变松；GLS 始终最高，但它回答的是另一个问题。三根曲线放在一起，是为了让你看到「规则—假设—功效」是绑在一起的，不能只挑最高的那条。

---

## 19.7 文献注记

本章所有方法都以控制族层面 Ⅰ 类错误为目标。Cook & Farewell (1996) 则认为，某些情形下应看边际错误率而非族层面，例如各终点的结果对治疗评价与处方各有独立含义时。Cook (1996) 的「耦合错误消耗」可以控制族层面或边际错误率。Sankoh、D'Agostino & Huque (2003) 讨论决策方式随试验目的变化，包括「多数终点在标称 $\alpha$ 上显著即宣称有效」的情形。Quan、Luo & Capizzi (2005) 处理多终点加多剂量的研究，用到下一章的多重检验程序。

本章集中在（至少近似）多元正态的连续结局。双变量失效时间见 Cook (1994)、Cook & Farewell (1994)；双变量生存数据监查两个风险比的重复联合置信区域见 Williams (1996)；多项结局的成组序贯见 Cook (1994)、Conaway & Petroni (1995)；贝叶斯监查见 Thall、Simon & Estey (1995)、Etzioni & Pepe (1994)、Kavelaars、Mulder & Kaptein (2020)。

另一类问题是：用单变量成组序贯监查主要终点 $\theta_1$，终止后想对相关的次要终点 $\theta_2$ 作推断。这需要 $(Z_{1k},Z_{2k})$ 的联合分布与主要终点边界；Whitehead (1986b) 提出构造此类置信区间的方法，19.6 节的计算方法可以精确计算覆盖率。第 20.10 节会讲主要终点停止后检验次要终点的方法。

---

## 案例：两个共同主要终点的设计委员会

某Ⅲ期试验有两个共同主要终点：主要疗效评分 $Y_1$ 与患者报告的症状评分 $Y_2$。两者标准化后的相关系数预计为 $\rho=0.5$。设计要求每个终点在单侧 $\alpha=0.025$ 上检验，共同主要功效至少 $0.9$。

**第一步：单终点样本量**。设每个终点的标准化效应为 $\delta$，信息量为 $\mathcal I$，则单终点功效为

$$
\Phi(\delta\sqrt{\mathcal I}-1.96).
$$

若单个终点要达到 $0.9$，需要 $\delta\sqrt{\mathcal I}=1.96+1.2816=3.2416$。

**第二步：共同主要功效**。两个终点都显著的概率为

$$
\Pr\{Z_1\ge1.96,\ Z_2\ge1.96\}
=\Pr\{Z_1\ge1.96\}-\Pr\{Z_1\ge1.96,\ Z_2<1.96\}.
$$

在 $\rho=0.5$、均值都为 3.2416 时，R 的 `pmvnorm` 给出 $0.832$。也就是说，按单终点 $0.9$ 设计的样本量，共同主要只有 $0.832$。

**第三步：补偿**。要恢复 $0.9$，需要把标准化效应（或等价地，信息量）提高。数值求根给出 $\delta\sqrt{\mathcal I}=3.54$，样本量倍数

$$
\left(\frac{3.54}{3.24}\right)^2=1.19.
$$

即每组样本量要增加约 $19\%$。若 $\rho=0.95$，倍数降到 $1.07$；若 $\rho=0$，倍数升到 $1.23$。

**第四步：设计决策**。

- 若坚持共同主要（两个都必须赢），按 $1.19$ 倍样本量规划，并在方案中写明 $\rho$ 的假设与敏感性分析。
- 若改成「两个中至少一个赢」，则需要多重检验程序（Bonferroni 或下一章的 Holm），结论的含义也变了：不再是「对两个特征都有效」。
- 若用 GLS，效率最高，但它检验「整体同向偏离」，不能保证两个终点都显著；监管通常不接受它替代共同主要。

**教学要点**：这个案例的数字是教学构造，不是原书试验。它展示三件事：共同主要不是「把两个单终点检验拼起来」；相关性决定功效损失；监管目标决定方法，而不是反过来。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 19.1　Bonferroni 的临界值</div>
<p>设 $K=4$、$p=3$、族层面双侧 $\alpha=0.05$，每个终点用 OBF。查表得 $C_B(4,0.05/3)=2.435$。(a) 写出 $c_1,\ldots,c_4$；(b) 写出对应的双侧名义水平 $\alpha_k'$；(c) 若某个终点在第 2 次分析的边际 P 值为 $0.001$，是否停止？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $c_k=2.435\sqrt{4/k}$，即 $4.870,3.444,2.812,2.435$。</p>
<p>(b) $\alpha_k'=2\{1-\Phi(c_k)\}$，约 $0.000001,0.0006,0.0049,0.0149$。</p>
<p>(c) 第 2 次 $\alpha_2'=0.0006$；$0.001>0.0006$，不停止。（若用未校正的 OBF，$\alpha_2'=0.0042$，则会停止；这正是多重性校正的代价。）</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 19.2　Bonferroni 为什么保守</div>
<p>设两个终点完全正相关（$\rho=1$），每个终点的效应相同。Bonferroni 把 $\alpha$ 分成两份，族层面实际 Ⅰ 类错误是多少？若不做校正，实际 Ⅰ 类错误又是多少？这说明了什么？</p>
<details><summary>展开答案</summary>
<div>
<p>完全正相关时，两个检验统计量相同，事件「至少一个拒绝」等于「第一个拒绝」。每个检验在 $\alpha/2$ 上，所以族层面实际为 $\alpha/2$，比允许的 $\alpha$ 保守一半。不做校正时，每个检验在 $\alpha$ 上，族层面仍为 $\alpha$，并不膨胀。因此在完全相关时，Bonferroni 白白损失了一半错误预算。</p>
<p>这说明 Bonferroni 的保守性来自「按独立检验收费」，而不是来自数据本身；相关性越高，保守越严重。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 19.3　Hotelling 的二次型</div>
<p>设 $p=2$、$\mathbf t=(2,1)^T$、$\hat\Sigma=\begin{pmatrix}1&0.5\\0.5&1\end{pmatrix}$。(a) 计算 $T^2$；(b) 若 $\nu=20$，计算 $F$ 并与 $F_{2,19}$ 比较；(c) 若 $\hat\Sigma$ 改为单位矩阵，$T^2$ 变成多少？解释相关性的影响。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $\hat\Sigma^{-1}=\frac{1}{0.75}\begin{pmatrix}1&-0.5\\-0.5&1\end{pmatrix}$，$T^2=\frac{1}{0.75}(4-2+1)=4$。</p>
<p>(b) $F=\frac{20-2+1}{2\times20}\times4=1.9$；$F_{2,19}$ 的 95% 分位约 3.52，$1.9$ 不显著。</p>
<p>(c) 单位矩阵时 $T^2=4+1=5$。正相关使两个分量提供部分重复的信息，去相关后 $T^2$ 变小；负相关则相反。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 19.4　从 T² 到 F</div>
<p>证明 (19.3) 等价于 $F_k=\frac{\nu_k-p+1}{p\nu_k}T_k^2$。用 $p=3$、$\nu=12$、$T^2=8.155$ 验证 $F=2.265$，并说明为什么用 $F_{3,10}$ 而不是 $F_{3,12}$。</p>
<details><summary>展开答案</summary>
<div>
<p>由 $T^2=\frac{p\nu}{\nu-p+1}F$ 直接移项得 $F=\frac{\nu-p+1}{p\nu}T^2$。代入 $p=3,\nu=12$：系数 $10/36=0.2778$，$8.155\times0.2778=2.265$。</p>
<p>分母自由度是 $\nu-p+1=12-3+1=10$：Hotelling $T^2$ 的 F 近似中，分子是 $p$ 维二次型，分母自由度要扣除估计均值/协方差用掉的 $p-1$ 个维度，所以不是 $\nu$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 19.5　omnibus 的方向问题</div>
<p>设 $p=3$、$\mathbf t=(1.89,-2.15,1.53)^T$、$\hat\Sigma_3$ 如正文。计算 $T_3^2$ 与 P 值，并解释为什么「显著」不等于「某个治疗整体更优」。若改用 O'Brien GLS（$\mathbf J=(1,1,1)^T$），结果会怎样？</p>
<details><summary>展开答案</summary>
<div>
<p>$T_3^2=12.379$，$F=3.891$，$\Pr\{F_{3,33}>3.891\}=0.017$；Hotelling 会在第三次拒绝。但数据是「两个终点一个方向、一个终点反方向」，不能支持任一治疗整体更优。</p>
<p>O'Brien GLS 会把负分量抵消，$\mathcal Z_3$ 远低于 Hotelling 的显著性；若第二个分量在每个阶段都为负，GLS 路径约 $0.889,0.872,0.795,1.020$，始终不显著。两种检验回答不同问题：Hotelling 是「有没有任何偏离」，O'Brien 是「是不是所有终点同向为正」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 19.6　GLS 的权重</div>
<p>设 $p=2$、$\Sigma=\begin{pmatrix}1&\rho\\\rho&1\end{pmatrix}$、$\mathbf J=(1,1)^T$。写出 $\mathcal Z_k$ 的显式表达式，并说明 $\rho=0$、$\rho=0.8$、$\rho\to1$ 时权重如何变化。</p>
<details><summary>展开答案</summary>
<div>
<p>$\Sigma^{-1}=\frac{1}{1-\rho^2}\begin{pmatrix}1&-\rho\\-\rho&1\end{pmatrix}$，$\mathbf J^T\Sigma^{-1}=\frac{1}{1-\rho^2}(1-\rho,1-\rho)$，所以</p>
<p>$\mathcal Z_k=\frac{Z_{1k}+Z_{2k}}{\sqrt{2(1+\rho)}}$。</p>
<p>权重相同；分母随 $\rho$ 增大而增大。$\rho=0$ 时是 $ (Z_1+Z_2)/\sqrt2$；$\rho=0.8$ 时分母 $\sqrt{3.6}=1.897$；$\rho\to1$ 时分母 $\to2$，$\mathcal Z_k\to(Z_1+Z_2)/2$，两个完全重复的测量被平均，不再提供额外信息。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 19.7　负权重</div>
<p>设 $\Sigma=\begin{pmatrix}1&0.9&0.9\\0.9&1&0.9\\0.9&0.9&1\end{pmatrix}$、$\mathbf J=(1,1,1)^T$。计算 $\mathbf J^T\Sigma^{-1}$，说明是否出现负分量；若出现，对检验有什么后果？</p>
<details><summary>展开答案</summary>
<div>
<p>对等相关矩阵，$\Sigma^{-1}$ 的对角为 $a$、非对角为 $b$，其中</p>
<p>$$a=\frac{1+(p-2)\rho}{(1-\rho)(1+(p-1)\rho)},\qquad b=-\frac{\rho}{(1-\rho)(1+(p-1)\rho)}.$$</p>
<p>当 $p=3$ 时 $a=(1+\rho)/\{(1-\rho)(1+2\rho)\}$、$b=-\rho/\{(1-\rho)(1+2\rho)\}$，于是 $a+2b=1/(1+2\rho)$，$\mathbf J^T\Sigma^{-1}=(a+2b)(1,1,1)$，三个分量同号且为正，不会出现负分量。$\rho=0.9$ 时每个分量都是 $1/2.8\approx0.357$。</p>
<p>更一般的非等相关矩阵才可能出现负分量。一旦 $\mathbf J^T\Sigma^{-1}$ 有负分量，某些终点获得负权重；在正卦限的某些方向，GLS 期望为 0，功效降到 $\alpha$。这就是要用 (19.5) 的稳健 $\mathbf J$ 的原因。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 19.8　典范分布</div>
<p>在两样本问题中，设 $p=2$、$\tilde\Sigma=\begin{pmatrix}1&0.5\\0.5&1\end{pmatrix}$、$\boldsymbol\delta=(1,1)^T$、$\mathbf J=(1,1)^T$、$n_k=100$。计算 $\boldsymbol\delta^T\tilde\Sigma^{-1}\boldsymbol\delta$、$\mathcal I_k$，并写出 $\mathcal Z_k$ 的边际分布。</p>
<details><summary>展开答案</summary>
<div>
<p>$\tilde\Sigma^{-1}=\frac{1}{0.75}\begin{pmatrix}1&-0.5\\-0.5&1\end{pmatrix}$，$\boldsymbol\delta^T\tilde\Sigma^{-1}\boldsymbol\delta=\frac{1}{0.75}(1-0.5-0.5+1)=2/0.75=2.667$。</p>
<p>$\mathcal I_k=\frac{100}{2}\times2.667=133.3$。$\mathcal Z_k\sim N(\theta\sqrt{133.3},1)$，其中 $\theta=\boldsymbol\delta^T\tilde\Sigma^{-1}(\mu_A-\mu_B)/(\boldsymbol\delta^T\tilde\Sigma^{-1}\boldsymbol\delta)$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 19.9　共同主要功效</div>
<p>设 $p=2$、单侧 $\alpha=0.025$、两终点独立、每个终点的标准化效应相同。若单个终点的功效为 $0.9$，共同主要功效是多少？若 $\rho=0.8$，用正文表估计共同主要功效与所需样本量倍数。</p>
<details><summary>展开答案</summary>
<div>
<p>独立时共同主要功效为 $0.9^2=0.81$。$\rho=0.8$ 时约 $0.856$；要恢复到 $0.9$，样本量约需乘 $1.13$。相关性越高，两个终点越接近同一个，共同主要的功效损失越小。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 19.10　L 形区域</div>
<p>设 $p=2$、$a=-0.5$、$b=2.5$。对下列观测判断接受、拒绝还是继续：(a) $(3,3)$；(b) $(3,1)$；(c) $(-1,3)$；(d) $(2,2)$；(e) $(4,-2)$。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 两者都 ≥2.5，接受。(b) $Z_1\ge2.5$ 但 $Z_2<2.5$，且都 $>-0.5$，继续。(c) $Z_1\le-0.5$，拒绝。(d) 都 $>-0.5$ 但都 $<2.5$，继续。(e) $Z_2\le-0.5$，拒绝。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 19.11　为什么 (19.10) 自动满足</div>
<p>解释为什么只要每个单变量检验的 Ⅰ 类错误为 $\alpha$，无论相关矩阵如何，共同主要程序都满足 (19.10)。上确界在什么参数配置下取得？</p>
<details><summary>展开答案</summary>
<div>
<p>在 $\Omega_R$ 中，至少有一个 $\theta_j\le0$。若所有 $\theta_j<0$，接受概率显然很小；上确界出现在某个 $\theta_j=0$、其余 $\theta$ 趋于 $+\infty$。此时其余终点几乎必然过线，总体是否接受只取决于第 $j$ 个检验；而第 $j$ 个检验在 $\theta_j=0$ 时的拒绝概率不超过 $\alpha$。因此总接受概率不超过 $\alpha$，与相关矩阵无关。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 19.12　未知协方差</div>
<p>(19.8) 的 $\mathcal Z_k$ 为什么不是 $t$ 分布？在什么条件下可以用 $t_{\nu_k}$ 的百分位做临界值？$p$ 增大时这个近似为什么变差？</p>
<details><summary>展开答案</summary>
<div>
<p>它是多个 $t$ 统计量的线性组合，分母还含 $\hat\Sigma_k^{-1}$，整体不再是单个 $t$ 的尺度混合。渐近上它服从正态；用 $t_{\nu_k}$ 百分位是一种「显著性水平进路」的近似，把每个分量的额外变异性用一个共同自由度吸收。</p>
<p>$p$ 增大时，$\hat\Sigma_k$ 的估计误差累积，线性组合的分布尾部偏离 $t$ 近似，正态近似也变差；Pocock、Geller & Tsiatis 的模拟显示 $p=2,3$ 且 $\nu_k\ge10$ 时较好，$p$ 更大时需要更精确的临界值或模拟。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 19.13　设计选择</div>
<p>某试验有两个终点：一个疗效评分、一个安全性事件。二者性质不同，且监管要求两个都满意。你会选 Bonferroni、Hotelling、O'Brien GLS 还是共同主要？说明理由，并写出方案中必须预先规定的内容。</p>
<details><summary>展开答案</summary>
<div>
<p>选共同主要：两个终点都必须赢，且不能把疗效与安全性合并成一个分数。Bonferroni 检验的是「至少一个」，不满足「两个都赢」；Hotelling 是 omnibus，方向不一致也可能显著；O'Brien GLS 假设所有终点同向为正，把安全性事件编码成「越高越好」后虽可形式使用，但临床解释困难。</p>
<p>方案应预先规定：每个终点的定义与方向、单侧 $\alpha$、共同主要的决策规则、每个终点的边界（可不同）、相关性假设与敏感性分析、样本量倍数、缺失数据与多重性处理、以及若只观察到一个终点显著时的报告方式（不能宣称共同主要成功）。</p>
</div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 多元终点 | multivariate endpoints | 同一试验的多个结局测量 |
| 复合终点 | composite endpoint | 多个事件合并成一个终点 |
| 共同主要终点 | co-primary endpoints | 每个都必须显著才算有效 |
| 族错误率 | family-wise error rate (FWER) | 至少拒绝一个真实原假设的概率 |
| 全局统计量 | global statistic | 汇总多个终点的单一检验统计量 |
| 广义最小二乘 | generalized least squares (GLS) | 用协方差逆加权的线性组合 |
| Hotelling 的 $T^2$ | Hotelling's $T^2$ | 多元均值检验的二次型 |
| 近似似然比 | approximate likelihood ratio (ALR) | chi-bar-squared 分布的全局统计量 |
| 方向一致性 | direction consistency | 所有终点效应同号 |
| 正卦限 | positive orthant | 所有分量均为正的区域 |
| 负权重 | negative weight | GLS 中某终点系数为负，导致方向反转 |
| 接受域 | acceptance region | 判定新治疗可接受的 $Z$ 区域 |
| 拒绝域 | rejection region | 判定新治疗不可接受的 $Z$ 区域 |
| 继续域 | continuation region | 尚不能决策的 $Z$ 区域 |
| L 形区域 | L-shaped region | $p=2$ 共同主要检验的继续域 |
| 显著性水平进路 | significance level approach | 用标称水平而非精确联合分布构造边界 |
| omnibus 检验 | omnibus test | 对任意方向偏离都有功效的检验 |
| 边际准则 | marginal criterion | 逐终点分别设定接受/拒绝标准 |

## 易错点

- **把 Bonferroni 当成「永远正确」**。它控制 FWER，但在正相关时过度保守，且忽略「有几个终点显著」。
- **把 $\alpha/p$ 用到单侧/双侧混淆**。若每个终点用双侧 $\alpha/p$，族层面是双侧；若用单侧，要统一。表 19.1–19.2 是双侧常数。
- **以为 Bonferroni 需要独立性**。不需要；Bonferroni 不等式对任意相关都成立，只是保守。
- **把 Hotelling 的 $T^2$ 当成「方向一致」的检验**。它是 omnibus，方向不一致也可能显著；临床解释要单独看分量。
- **忘记 $T^2$ 的 F 自由度是 $\nu-p+1$**。写成 $F_{p,\nu}$ 会算错 P 值。
- **在样本量小时用 $\chi^2_p$ 临界值替代 $T^2$**。协方差未知时要用 Hotelling/F，而不是已知协方差的 $\chi^2$。
- **把 O'Brien GLS 的 $\mathcal Z_k$ 与分量 $Z_{jk}$ 混为一谈**。前者是加权组合，后者是单个终点。
- **随便取 $\mathbf J$**。某些 $\mathbf J$ 会让 $\mathbf J^T\Sigma^{-1}$ 出现负分量，在正卦限的某些方向功效降到 $\alpha$。
- **以为 GLS 一定比单终点好**。它依赖方向假设与相关结构；方向不一致时可能完全失效。
- **把 (19.8) 当成精确 $t$ 分布**。它是渐近正态；小样本、高维时近似可能很差。
- **把共同主要与「至少一个显著」混同**。前者要求全部显著，后者需要多重性校正；两者检验的假设不同。
- **用 GLS 替代共同主要**。GLS 显著不等于每个终点都显著，监管通常不接受。
- **忘记共同主要的功效损失**。两个独立终点、单终点功效 0.9 时，共同主要只有 0.81；样本量要乘 1.23。
- **把相关性当成「可以忽略」**。相关性越高，共同主要功效越高，Bonferroni 越保守；设计时必须先估计 $\rho$。
- **在 L 形区域中把「继续」当成「有效」**。继续只表示尚未决策，不等于两个终点都过线。
- **忽略安全性终点的方向**。若安全性事件是「越少越好」，编码成「越高越好」时要翻转，否则 GLS 方向会反。
- **事后选择终点或边界**。这会破坏 FWER；终点、方向、边界与多重性程序必须预先规定。

## 原书与译本问题记录

1. **译本页首元信息（PDF 383）**：标「原书第 383–398 页」是 PDF 物理页；印刷页为 358–373。第 19 讲一律用印刷页。
2. **译本 §19.1（印刷页 358）**：「大多数多终点程序可归入两大类型别」中「类型别」是衍字，应为「两大类」。第 19 讲按「两类」表述。
3. **译本 §19.4（印刷页 364）**：中文写「甚至对 $\hat{\mathbf J}=(1,\ldots,1)^T$」，英文为 $\mathbf J=(1,\ldots,1)^T$，多了一个帽。第 19 讲去掉帽。
4. **原书表 19.3 与 §19.3 正文（印刷页 363）**：正文按 $2\{1-\Phi(4.048)\}$ 算得 $\alpha_1'=0.00005$，表 19.3 印作 $0.0001$。两者不一致；第 19 讲表内用精确值 $0.00005$ 并在正文注明原书表值。
5. **原书表 19.3 表头（印刷页 363）**：$\Pr\{F_{3,\nu_k-2}>F\}$ 中的 $F$ 与统计量 $F_k$ 同名，读者可能误以为是分布记号；第 19 讲写作 $F_k$ 并在表头说明。
6. **原书表 19.4 表头（印刷页 367）**：用 $Z_k$ 表示 O'Brien GLS 统计量，与分量 $Z_{jk}$ 冲突；第 19 讲用 $\mathcal Z_k$ 表示 GLS，$Z_{jk}$ 表示分量。
7. **译本 §19.6（印刷页 371）**：公式块中出现未翻译的「and」，且接受/拒绝/继续域的三个公式在译本中缺失（仅剩「and」）；第 19 讲按英文 PDF 补全。
8. **译本 §19.2（印刷页 360）**：把「O'Brien & Fleming」排成「O'Brien & Fleming 检验的显著性水平」时公式与文字混排，$C_B(4,0.05/3)=2.435$ 的取值需回英文 PDF 核对；第 19 讲以 PDF 为准。
9. **原书 §19.2 例子（印刷页 360）**：$c_1=4.870$ 对应 $\alpha_1'=0.000001$，而按 $2\{1-\Phi(4.870)\}$ 精确值为 $1.1\times10^{-6}$；这是舍入，不是错误。第 19 讲复算给出 $1.1\times10^{-6}$。
10. **原书 §19.3 例子（印刷页 363）**：表 19.3 的 $F$ 值由 $T^2$ 乘 $(\nu_k-2)/(3\nu_k)$ 得到，但正文未提醒 $p=3$ 时分母自由度是 $\nu_k-2$；第 19 讲在公式 (19.3) 后明确写出。

## 复现记录

`code/chapter-19.R` 在 R 4.6.0 下实跑（`mvtnorm`，约 1 分钟），输出见 `/tmp/ch19-r-output.txt`。要点：

- Bonferroni 常数（$K=4$，$p=1,\ldots,6,10$ 全部复算）：OBF 为 2.0243/2.2894/2.4347/2.5340/2.6091/2.6693/2.8326，Pocock 为 2.3613/2.6246/2.7678/2.8652/2.9387/2.9974/3.1564。与表 19.1–19.2 的两位/三位小数一致。
- $p=3$ 的 OBF：$C_B=2.4347$，$c_k=4.869/3.443/2.811/2.435$，$\alpha_k'=1.1\times10^{-6}/5.75\times10^{-4}/4.93\times10^{-3}/1.49\times10^{-2}$；书中 $c_k$ 4.870/3.444/2.812/2.435，末位舍入。
- Hotelling 例子：$T^2=8.155/8.193/9.045/9.356$，$F=2.265/2.513/2.843/2.989$，P 值 $0.1433/0.0837/0.0527/0.0406$，与表 19.3 逐格一致（$\alpha_1'$ 用 0.00005）。
- O'Brien GLS：$\mathcal Z_k=2.817/2.843/2.974/3.055$，P 值 $0.0155/0.0088/0.0053/0.0037$，与表 19.4 一致；第三分量取反后 $0.889/0.872/0.795/1.020$，与书一致。
- 修改 $t_3=(1.89,-2.15,1.53)$：$T^2=12.379$、$F=3.891$、P $=0.0174$（书 0.017）。
- 共同主要 vs Bonferroni vs GLS（$p=2$、单侧 .025、单终点功效 .9）：$\rho=0$ 为 .810/.975/.996；$\rho=.5$ 为 .832/.938/.963；$\rho=.95$ 为 .878/.872/.907；恢复 .9 的样本量倍数 1.23/1.19/1.07。
- GLS 零分布模拟（20 万次，$\rho=.3$）：均值 .0040、方差 1.0058、$P(|\mathcal Z|>1.96)=.0509$，与标准正态相符。

**未做**：逐行复现表 19.1–19.2 的全部 $K\times p$ 常数；只复算 $K=4$ 的全部 $p$ 列与书中抽查。表 19.3/19.4 的四行全部复算。共同主要功效表是教学计算，不是原书表格。

## 复习清单

- [ ] 能说出多终点试验的三类策略及其适用条件。
- [ ] 能写出 Bonferroni 成组序贯程序与 FWER 不等式。
- [ ] 能由 $C_B(K,\alpha/p)$ 算出 $c_k$ 与 $\alpha_k'$。
- [ ] 能解释 Bonferroni 在正相关时为什么保守。
- [ ] 能写出 Hotelling 的 $\chi^2$ 与 $T^2$ 统计量，并说明自由度。
- [ ] 能用 (19.3) 把 $T^2$ 化成 F 并计算 P 值。
- [ ] 能说明 omnibus 检验的局限与方向性问题。
- [ ] 能写出 O'Brien GLS 统计量并解释 $\mathbf J$ 的作用。
- [ ] 能说明 $\mathbf J^T\Sigma^{-1}$ 出现负分量的后果与 (19.5) 的修正。
- [ ] 能推导单样本/两样本 GLS 的 $\theta$ 与 $\mathcal I_k$。
- [ ] 能写出未知协方差的 $t$ 版本 (19.8) 及其渐近性质。
- [ ] 能解释 O'Brien 例子为什么比 Hotelling 早一次停止。
- [ ] 能说明共同主要终点的监管定义与决策规则。
- [ ] 能画出 $p=2$ 的 L 形继续域并判断观测归属。
- [ ] 能解释 (19.10) 为什么自动满足。
- [ ] 能计算相关性对共同主要功效的影响。
- [ ] 能说明 GLS 显著不等于共同主要成功。
- [ ] 能设计一个含共同主要终点的方案框架。
- [ ] 能比较 Bonferroni、Hotelling、O'Brien GLS 的假设与解释。
- [ ] 能说明 ALR/非参数全局统计量的适用场景。

> **下一讲**：[第 20 章　多重假设：主要终点与次要终点](20-multiple-hypotheses.html) —— 从单个多元检验走向假设家族：FWER、闭合检验、Holm 的图表示、层级终点与 FDR，看看「先测主要、再测次要」到底该怎么排。
