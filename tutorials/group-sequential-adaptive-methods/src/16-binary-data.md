# 第 16 章　二元数据

> 「二元的结局把成组序贯的所有近似问题都放大：方差依赖均值、分布离散、滋扰参数未知。精确方法不是奢侈品，而是这一类试验的默认语言。」
>
> 本章对应原书第 16 章，印刷页 297–321（PDF 物理页 322–346）。引文为教学转述，不是原文直译。

## 学习目标

读完这一讲，你应该能够：

1. 说清正态近似用于二元数据时的两个具体错误来源，并解释为什么在 $p_A$ 处算功效不能用 $p_0$ 的方差。
2. 把 $Z$ 尺度上的成组序贯边界改写为成功数 $S_k$ 尺度上的整数边界 $(a_k,b_k)$，并说明 $a_K=b_K-1$ 的作用。
3. 写出并实现 $C_k(y,p)$ 的递推，计算精确的I 类错误、功效与平均样本量 ASN。
4. 解释为什么精确I 类错误通常不等于名义 $\alpha$，并说明「先近似、再精确核对、再改设计」的工作流。
5. 用分阶段排序构造终止时的精确 P 值与置信区间，并区分终止置信区间、固定样本置信区间与重复置信区间。
6. 用误差消耗构造伯努利概率 $p$ 的精确重复置信区间，说明离散性造成的保守性及「未消耗错误概率结转」的作用。
7. 把两样本问题写成二维决策域 $\mathcal C_k,\mathcal A_{0k},\mathcal A_{Ak}$，并用二维递推计算精确运行特性。
8. 解释两样本精确检验的规模为何可能出现在 $p_A=p_B$ 的某个「不太可能」的公共值处，并说明滋扰参数造成的保守性。
9. 用非中心超几何分布构造基于比值比的精确条件检验，说明条件化如何消去滋扰参数。
10. 写出 Mantel–Haenszel 估计与 Robins–Breslow–Greenland 方差，说明 $\{Z_k\}$ 在什么条件下近似服从典范联合分布。
11. 把配对病例对照化为 McNemar 问题，再把 McNemar 问题化为单样本二项问题。
12. 用 logistic 回归的 GLM 理论处理协变量调整，并解释为什么它和 Mantel–Haenszel 在本章数据上几乎给出同一答案。
13. 把疫苗效力、安全性相对危险度、环境健康相对危险度统一写成「条件二项」问题，并据此设计事件驱动的监查。
14. 判断什么时候应当放弃「固定时间点比例」而改用生存分析。

## 先修检查

- **二项分布与 Fisher 精确检验**：会算 $\binom{m}{y}p^y(1-p)^{m-y}$，知道超几何分布是「给定总成功数」后的条件分布。若不熟，先回看任何一本初等统计教材的条件分布一节。
- **成组序贯的 $Z$ 尺度**：第 2–5 讲的 Pocock/OBF 边界、第 8 讲的误差消耗、第 9–10 讲的终止后推断与 RCI。本章只是把同一套结构搬到整数尺度上。
- **信息量**：第 4.4 节与第 15.6 节。二元数据的 $\mathcal I_k=n_k/[p(1-p)]$ 依赖 $p$；两样本与 GLM 情形还要用估计量替代。
- **广义线性模型**：第 15.6 节的 MLE 渐近正态、得分与信息。若只想知道结论，记住「logistic 回归的系数向量近似多元正态，协方差为信息阵之逆」即可。

---

## 16.1 单个伯努利概率

### 16.1.1 正态近似为什么会失真

设 $X_1,X_2,\ldots$ 独立同分布，$X_i\sim B(p)$，即 $\Pr(X_i=1)=p$。第 $k$ 次分析时累计 $n_k$ 个观测，成功数

$$
S_k=X_1+\cdots+X_{n_k},\qquad \hat p^{(k)}=\frac{S_k}{n_k}.
$$

检验 $H_0:p=p_0$ 的标准化统计量是

$$
Z_k=\frac{\hat p^{(k)}-p_0}{\sqrt{p_0(1-p_0)/n_k}},
\qquad k=1,\ldots,K.
\tag{16.1}
$$

如果只做一次固定样本分析，这就是教科书里的二项检验的正态近似。放到成组序贯里，它有两个问题。

**问题一：小样本或极端 $p$ 时正态近似不准。** 二项分布是离散的，$n_k$ 小或 $p$ 接近 0/1 时，$Z_k$ 的分布明显偏斜、取值格子稀疏。用连续正态的尾概率去卡离散的边界，实际错误率可能高于也可能低于名义值。

**问题二：功效计算用错了方差。** 在 $H_0$ 下 $\operatorname{Var}(\hat p^{(k)})=p_0(1-p_0)/n_k$；但在备择 $p=p_A$ 下应为 $p_A(1-p_A)/n_k$。设计时若把 $p_0(1-p_0)$ 当成对所有 $p$ 都成立的方差，功效就会被系统性地高估或低估。

原书用第 4.4.1 节的例子说明这一点：$p_0=0.6$，$\alpha=0.05$，要求在 $p=0.6\pm0.2$ 处功效 $0.9$，最多四组、每组 19 个观测，Pocock 常数 $C_P(4,0.05)=2.361$。

- 在 $p_A=0.4$ 处，$p_A(1-p_A)=0.24=p_0(1-p_0)$，正态近似给功效 $0.906$；
- 在 $p_A=0.8$ 处，$p_A(1-p_A)=0.16$，正态近似给功效 $0.939$。

同一个「每组 19 人」的设计，在两侧备择下的真实功效并不相同。精确计算给出 $\pi(0.4)=0.905$、$\pi(0.8)=0.946$，与近似值接近，但I 类错误是 $0.0517$，不是 $0.05$。这说明：**近似可以用作起点，但不能用来宣称错误率。**

**教学补充**：方差稳定变换 $\arcsin\sqrt{\hat p^{(k)}}$ 能把方差近似拉平，但它仍然是近似。二元数据有精确方法，没有理由在能精确计算时还用变换后的近似。

---

### 16.1.2 精确计算：把边界搬到 $S$ 尺度

成功数 $S_k$ 只取整数，所以最自然的做法是直接在 $S$ 尺度上设边界。一般双侧检验写成：

$$
\begin{array}{ll}
\text{第 }k=1,\ldots,K-1\text{ 组之后}\\[2pt]
\quad S_k\le a_k\text{ 或 }S_k\ge b_k & \text{停止，拒绝 }H_0,\\
\quad a_k<S_k<b_k & \text{继续到第 }k+1\text{ 组},\\[4pt]
\text{第 }K\text{ 组之后}\\[2pt]
\quad S_K\le a_K\text{ 或 }S_K\ge b_K & \text{停止，拒绝 }H_0,\\
\quad a_K<S_K<b_K & \text{停止，接受 }H_0.
\end{array}
\tag{16.2}
$$

单侧检验 $H_0:p\le p_0$ 对 $p>p_0$ 把「接受/拒绝」换成：

$$
\begin{array}{ll}
\text{第 }k=1,\ldots,K-1\text{ 组之后}\\[2pt]
\quad S_k\le a_k & \text{停止，接受 }H_0,\\
\quad S_k\ge b_k & \text{停止，拒绝 }H_0,\\
\quad a_k<S_k<b_k & \text{继续到第 }k+1\text{ 组},\\[4pt]
\text{第 }K\text{ 组之后}\\[2pt]
\quad S_K\le a_K & \text{停止，接受 }H_0,\\
\quad S_K\ge b_K & \text{停止，拒绝 }H_0.
\end{array}
\tag{16.3}
$$

为保证最终一定作出判定，单侧情形必须取 $a_K=b_K-1$。双侧情形则要求 $a_K<b_K-1$，中间那段是「接受 $H_0$」的最终接受域。

**关键区别**：$a_k,b_k$ 是**整数**，定义在 $S$ 尺度上；它们不是 $Z$ 尺度上的连续临界值。把 $Z$ 边界换算成 $S$ 边界时，必须做取整，取整方向会改变实际错误率。这就是精确计算存在的第一个理由。

#### 递推

记 $B_m(y,p)=\binom{m}{y}p^y(1-p)^{m-y}$，$0\le y\le m$，其余为 0。定义 $C_k(y,p)$ 为「成功概率为 $p$ 时，进行到第 $k$ 次分析且 $S_k=y$」的概率。第一阶段

$$
C_1(y,p)=B_{m_1}(y,p),\qquad 0\le y\le m_1.
$$

对 $k=2,\ldots,K$，令

$$
E_k(y)=\max(a_{k-1}+1,\ y-m_k),\qquad
F_k(y)=\min(b_{k-1}-1,\ y),
$$

则

$$
C_k(y,p)=\sum_{j=E_k(y)}^{F_k(y)}C_{k-1}(j,p)\,B_{m_k}(y-j,p),
\qquad y=0,\ldots,n_k.
\tag{16.5}
$$

这个递推的读法是：要在第 $k$ 次分析看到累计 $y$ 个成功，上一阶段必须停在继续域 $a_{k-1}<j<b_{k-1}$，本组新增 $y-j$ 个成功。$E_k,F_k$ 只是把「上一阶段在继续域」和「本组新增数在 $0,\ldots,m_k$」两个约束合并。

在第 $k$ 阶段越过下、上边界的概率分别是

$$
r_k^L(p)=\sum_{y=0}^{a_k}C_k(y,p),
\qquad
r_k^U(p)=\sum_{y=b_k}^{n_k}C_k(y,p).
\tag{16.6}
$$

单侧检验的功效函数为

$$
\pi(p)=\sum_{k=1}^{K}r_k^U(p),
\tag{16.7}
$$

双侧检验为

$$
\pi(p)=\sum_{k=1}^{K}\{r_k^U(p)+r_k^L(p)\}
=1-\sum_{y=a_K+1}^{b_K-1}C_K(y,p).
\tag{16.8}
$$

两类检验的I 类错误都是 $\pi(p_0)$。平均样本量（ASN）为

$$
\operatorname{ASN}(p)
=\sum_{k=1}^{K-1}n_k\{r_k^U(p)+r_k^L(p)\}
+n_K\left[1-\sum_{k=1}^{K-1}\{r_k^U(p)+r_k^L(p)\}\right].
\tag{16.9}
$$

最后一项容易漏：第 $K$ 阶段**接受** $H_0$ 也是停止，也要计入 ASN，但它不计入功效。

#### 书中的四阶段例子

把 $|Z_k|\ge2.361$ 换算到 $S$ 尺度，得到

$$
(a_1,b_1)=(6,17),\quad (a_2,b_2)=(15,30),\quad
(a_3,b_3)=(25,43),\quad (a_4,b_4)=(35,56).
$$

用 (16.8)、(16.9) 精确计算：

- $\pi(0.6)=0.0517$（名义 $0.05$，实际略高）；
- $\pi(0.4)=0.905$，$\pi(0.8)=0.946$；
- $\operatorname{ASN}(0.4)=43.97$，$\operatorname{ASN}(0.6)=74.24$，$\operatorname{ASN}(0.8)=42.36$。

注意 $\operatorname{ASN}(0.6)=74.24$ 已经接近最大样本量 $4\times19=76$：在 $H_0$ 下几乎不会提前停止，这是双侧 Pocock 型设计在原点附近的典型行为。

#### Fleming 的两阶段与三阶段方案

Fleming (1982) 给出一组用于II 期临床试验的单侧精确方案，检验 $H_0:p\le p_0$ 对 $p>p_0$，在 $p_A$ 处功效约 $0.9$，单侧I 类约 $0.05$。表 16.1 摘录八个方案。

| 方案 | $(p_0,p_A)$ | $n_K$ | I 类 | 功效 | $(a_1,b_1,m_1)$ | $(a_2,b_2,m_2)$ | $(a_3,b_3,m_3)$ |
|---|---|---:|---:|---:|---|---|---|
| 1（两阶段） | $(0.05,0.2)$ | 40 | 0.052 | 0.922 | $(0,4,20)$ | $(4,5,20)$ | — |
| 2（两阶段） | $(0.1,0.3)$ | 35 | 0.053 | 0.920 | $(2,6,20)$ | $(6,7,15)$ | — |
| 3（两阶段） | $(0.2,0.4)$ | 45 | 0.055 | 0.909 | $(5,10,25)$ | $(13,14,20)$ | — |
| 4（两阶段） | $(0.3,0.5)$ | 50 | 0.048 | 0.894 | $(7,14,25)$ | $(20,21,25)$ | — |
| 5（三阶段） | $(0.05,0.2)$ | 40 | 0.046 | 0.913 | $(-,4,15)$ | $(2,5,15)$ | $(4,5,10)$ |
| 6（三阶段） | $(0.1,0.3)$ | 35 | 0.063 | 0.929 | $(0,5,15)$ | $(3,6,10)$ | $(6,7,10)$ |
| 7（三阶段） | $(0.2,0.4)$ | 45 | 0.057 | 0.907 | $(1,8,15)$ | $(7,11,15)$ | $(13,14,15)$ |
| 8（三阶段） | $(0.3,0.5)$ | 50 | 0.049 | 0.887 | $(5,12,20)$ | $(12,17,15)$ | $(20,21,15)$ |

「$-$」表示第一阶段没有下边界，即不允许提前接受 $H_0$。方案 6 的I 类是 $0.063$，明显高于 $0.05$；这不是算错，而是离散边界下「最接近 $0.05$ 的可实现值」被取到了上方。**精确方法保证的是「按这个整数边界算出来的错误率是准确的」，不是「错误率一定不超过 $\alpha$」**。若必须不超过，需要把边界再收紧，代价是功效下降。

#### 设计工作流

原书推荐的做法是：

1. 用正态近似选一个初始设计（Pocock、OBF、误差消耗等）。
2. 把 $Z$ 边界换算成 $S$ 尺度上的整数边界。
3. 用 (16.5)–(16.9) 精确计算I 类、功效、ASN。
4. 若不满意，调整边界或组规模，再算一遍。

Lin, Wei & DeMets (1991) 给了一条替代路线：仍用 $Z_k$ 与 Pocock/OBF 形式的临界值，但重新选取常数 $C_P,C_B$，使精确规模不超过 $\alpha$。这相当于「保持边界形状，只校准水平」。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 16.1　S 尺度上的继续域与样本路径</p>
    <p class="viz-sub">四阶段、每组 19 人、双侧 Pocock 边界 $(a_k,b_k)$；彩色折线为教学模拟路径。数据为公式计算与模拟，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f161-p">成功概率 <span class="math">p</span> <output id="f161-p-out">0.40</output></label>
        <input type="range" id="f161-p" min="0.05" max="0.95" step="0.01" value="0.40">
      </div>
    </div>
    <div id="f161"></div>
    <div class="viz-readout" id="f161-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>继续域</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>模拟路径</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>$S=n$ 参考线</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f161");
    var slider = document.getElementById("f161-p");
    var out = document.getElementById("f161-p-out");
    var ro = document.getElementById("f161-readout");
    if (!host || !window.Sequential || !slider) return;
    var S = window.Sequential;
    var m = [19, 19, 19, 19], n = [19, 38, 57, 76];
    var a = [6, 15, 25, 35], b = [17, 30, 43, 56];

    function pmf(mk, p) {
      var arr = [], c = Math.pow(1 - p, mk);
      for (var y = 0; y <= mk; y++) {
        arr.push(c);
        c = c * (p / (1 - p)) * (mk - y) / (y + 1);
      }
      return arr;
    }

    function exactPower(p) {
      var tab = pmf(19, p), C = tab.slice(), total = 0;
      var rL = 0, rU = 0, y;
      for (y = 0; y <= a[0]; y++) rL += C[y];
      for (y = b[0]; y <= 19; y++) rU += C[y];
      total += rL + rU;
      for (var k = 1; k < 4; k++) {
        var lo = a[k - 1] + 1, hi = b[k - 1] - 1;
        var cy = new Array(n[k] + 1).fill(0);
        for (y = 0; y <= n[k]; y++) {
          var jlo = Math.max(lo, y - 19), jhi = Math.min(hi, y);
          for (var j = jlo; j <= jhi; j++) {
            if (j >= 0 && j < C.length) cy[y] += C[j] * tab[y - j];
          }
        }
        C = cy; rL = 0; rU = 0;
        for (y = 0; y <= a[k]; y++) rL += C[y];
        for (y = b[k]; y <= n[k]; y++) rU += C[y];
        total += rL + rU;
      }
      return Math.min(1, total);
    }

    function draw() {
      var p = +slider.value;
      out.textContent = p.toFixed(2);
      var chart = new S.Chart(host, {
        height: 380,
        margin: { top: 20, right: 26, bottom: 48, left: 58 },
        xDomain: [0, 80], yDomain: [0, 80],
        xLabel: "累计样本量 n_k", yLabel: "累计成功数 S_k"
      });
      chart.setScales([0, 80], [0, 80]).axes();
      for (var k0 = 0; k0 < 4; k0++) {
        var x0 = k0 ? n[k0 - 1] : 0;
        chart.rect(x0, a[k0], n[k0] - x0, b[k0] - a[k0], {
          color: "var(--series-1)", opacity: 0.09
        });
      }

      var rng = S.mulberry32(20261105 + Math.round(p * 1000));
      var cols = ["var(--series-2)", "var(--series-3)", "var(--series-4)"];
      for (var s = 0; s < 12; s++) {
        var succ = 0, pts = [[0, 0]], stopped = false;
        for (var k2 = 0; k2 < 4 && !stopped; k2++) {
          for (var i = 0; i < 19; i++) if (rng() < p) succ++;
          pts.push([n[k2], succ]);
          if (succ <= a[k2] || succ >= b[k2]) stopped = true;
        }
        var col = cols[s % 3];
        chart.line(pts, { color: col, width: 1.8, opacity: 0.78 });
        chart.dots([pts[pts.length - 1]], { color: col, r: 2.6 });
      }

      var up = [[0, b[0]]], low = [[0, a[0]]];
      for (var k3 = 0; k3 < 4; k3++) {
        up.push([n[k3], b[k3]]);
        low.push([n[k3], a[k3]]);
        if (k3 < 3) { up.push([n[k3], b[k3 + 1]]); low.push([n[k3], a[k3 + 1]]); }
      }
      chart.line(up, { color: "var(--series-1)", width: 2 });
      chart.line(low, { color: "var(--series-1)", width: 2 });
      chart.line([[0, 0], [76, 76]], {
        color: "var(--line-strong)", width: 1, dash: "3 5", opacity: 0.8
      });
      chart.label(n[3] + 1, b[3], "b_k", { dx: 2, dy: -4, color: "var(--series-1)" });
      chart.label(n[3] + 1, a[3], "a_k", { dx: 2, dy: 12, color: "var(--series-1)" });

      for (var r = 0; r < nsim; r++) {
        var sc = 0, stop = false;
        for (var kk = 0; kk < 4 && !stop; kk++) {
          for (var ii = 0; ii < 19; ii++) if (rng() < p) sc++;
          if (sc <= a[kk] || sc >= b[kk]) { stop = true; if (sc <= a[kk] || sc >= b[kk]) rej++; }
        }
      }
      var pi = exactPower(p);
      ro.innerHTML = "p = " + p.toFixed(2) + "：精确拒绝概率 $\\pi(p)=" + pi.toFixed(4) +
        "$；2 000 条模拟路径拒绝率 $" + (rej / nsim).toFixed(4) +
        "$。注意 $p=0.6$ 时曲线几乎贴着最大样本量。";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：继续域是一个**离散的带子**，不是两条光滑曲线之间的连续区域。路径只能落在整数格点上；边界取整的方向直接决定它是「早停」还是「再等一组」。把滑杆拉到 $p=0.6$，会看到大多数路径一路走到第 4 组。

---

### 16.1.3 终止后的精确推断

成组序贯试验停止后，关于 $p$ 的 P 值与置信区间可以仿照第 9.4–9.5 节的正态情形。充分统计量是 $(T,S_T)$，其中 $T\in\{1,\ldots,K\}$ 是停止阶段，$S_T$ 是到停止为止的成功数。

采用第 9.4 节的**分阶段排序 A**：对 $S$ 尺度上的边界 $\{(a_k,b_k)\}$，称 $(k',s')\succ(k,s)$，若以下三条之一成立：

1. $k'=k$ 且 $s'\ge s$；
2. $k'<k$ 且 $s'\ge b_{k'}$；
3. $k'>k$ 且 $s\le a_k$。

第一条是同阶段内按成功数从大到小；第二条是「更早阶段就越过了上边界」；第三条是「更晚阶段才越过下边界」。这套排序把「同样显著」的结果排在一起，是构造精确 P 值的关键。

设观测到 $(k^*,s^*)$。单侧上 P 值为

$$
\Pr_{p=p_0}\{(T,S_T)\succeq(k^*,s^*)\},
$$

单侧下 P 值为

$$
\Pr_{p=p_0}\{(T,S_T)\preceq(k^*,s^*)\}.
$$

双侧 P 值是两者中较小者的两倍。若试验因越过上边界或到达最终分析而停止，则

$$
\Pr_{p=p_0}\{(T,S_T)\succeq(k^*,s^*)\}
=\sum_{k=1}^{k^*-1}r_k^U(p_0)
+\sum_{y=s^*}^{n_{k^*}}C_{k^*}(y,p_0).
$$

置信区间 $(p_L,p_U)$ 由两个方程定义：

$$
\Pr_{p=p_L}\{(T,S_T)\succeq(k^*,s^*)\}=\alpha/2,
\tag{16.10}
$$

$$
\Pr_{p=p_U}\{(T,S_T)\preceq(k^*,s^*)\}=\alpha/2.
\tag{16.11}
$$

计算 $p_L,p_U$ 就是把单侧 P 值的计算在 $p$ 的网格上反复做，再用求根找到满足等式的点。

#### 固定样本区间为什么不能直接用

作为比较，原书列出「假装这批数据来自固定样本检验」的 Clopper–Pearson 区间。记 $n_k$ 为停止时样本量、$S_k$ 为成功数，固定样本区间为

$$
p_{Lf}=\frac{S_k}{S_k+(n_k-S_k+1)F_{2(n_k-S_k+1),\,2S_k}(\alpha/2)},
$$

$$
p_{Uf}=\frac{(S_k+1)F_{2(S_k+1),\,2(n_k-S_k)}(\alpha/2)}
{(n_k-S_k)+(S_k+1)F_{2(S_k+1),\,2(n_k-S_k)}(\alpha/2)},
$$

并约定 $S_k=0$ 时 $p_{Lf}=0$，$S_k=n_k$ 时 $p_{Uf}=1$。这里 $F_{\nu_1,\nu_2}(q)$ 是自由度为 $\nu_1,\nu_2$ 的 $F$ 分布的上 $q$ 分位数。

对 $K\ge2$ 的序贯设计，$(p_{Lf},p_{Uf})$ 的覆盖率**不是** $1-\alpha$。原因是停止规则改变了样本空间：试验在什么阶段停止本身携带信息，固定样本区间没有把这个信息算进去。只有在第一阶段就停止、且采用排序 A 时，固定样本区间才恰好与序贯区间重合。

表 16.2 摘录方案 6 在几个结果下的 90% 区间（原书印刷页 302）：

| $k$ | $n_k$ | $S_k$ | 固定样本 CI | 终止 CI | RCI |
|---:|---:|---:|---|---|---|
| 1 | 15 | 1 | $(0.003,0.279)$ | 不可达 $\ddagger$ | $(0.001,0.342)$ |
| 1 | 15 | 5 | $(0.142,0.577)$ | $(0.142,0.577)$ | $(0.107,0.636)$ |
| 2 | 25 | 6 | $(0.110,0.420)$ | $(0.108,0.412)$ | $(0.092,0.458)$ |
| 3 | 35 | 10 | $(0.164,0.436)$ | $(0.108,0.369)$ | $(0.150,0.458)$ |

我们的 R 复算给出终止 CI：$(0.003,0.279)$、$(0.142,0.577)$、$(0.108,0.412)$、$(0.108,0.369)$，与表中一致；RCI 的复算见 16.1.4。

**注意表 16.2 的一处原书笔误**：第 1 阶段 $S_k=10$ 的固定样本 CI 下界印成 $0.023$，按相邻行与公式应为 $0.423$；终止 CI 印的是 $(0.423,0.858)$，正好说明固定样本列的下界是排版错误。讲义按 $0.423$ 理解，并在问题记录中原样保留。

#### 区间的类型不止一种

原书讨论了三条路线：

- **等尾 Clopper–Pearson 型**：把 $\alpha/2$ 分给两侧。表 16.2–16.3 的终止 CI 与 RCI 都属于这一类。计算直接，但保守。
- **Sterne 型**：对每个 $p_0$，接受域由「在 $p_0$ 下最可能的若干结果」组成，再取逆。Duffy & Santner (1987) 把它推广到多阶段。缺点是区间端点关于 $S_T$ 未必单调、区间可能退化为单点、计算不能完全自动化。
- **Crow–Blyth–Still 修正**：保证置信集是区间，Duffy & Santner 又推广到多阶段；Coe & Tamhane (1993) 给出了方案 6 的数值。区间通常更窄，但不等尾。

Coe & Tamhane 的比较结论是：Jennison–Turnbull 的等尾区间往往更宽、更保守，但更容易计算。若两侧错误的后果很不对称，强行等尾本身就不合适。

---

### 16.1.4 伯努利概率的精确重复置信区间

第 10 章定义：$(1-\alpha)$ 水平的 RCI 序列 $I_1,\ldots,I_K$ 满足

$$
\Pr_p\{p\in I_k\text{ 对所有 }k=1,\ldots,K\}\ge1-\alpha
\quad\text{对一切 }p.
$$

它与是否执行某个特定停止规则无关；这正是 RCI 与终止 CI 的本质区别。

#### 正态近似版

第 $k$ 阶段检验「成功概率为 $p$」的标准化统计量是

$$
Z_k(p)=\frac{\hat p^{(k)}-p}{\sqrt{p(1-p)/n_k}},
$$

RCI 为

$$
I_k=\left(\hat p^{(k)}\pm c_k\sqrt{\frac{\hat p^{(k)}(1-\hat p^{(k)})}{n_k}}\right),
\qquad k=1,\ldots,K,
\tag{16.13}
$$

其中 $c_1,\ldots,c_K$ 是某个双侧错误率为 $\alpha$ 的母检验的临界值。这里有一个漂亮的性质：

$$
\operatorname{Corr}(Z_{k_1}(p),Z_{k_2}(p))=\sqrt{n_{k_1}/n_{k_2}},
\qquad 1\le k_1\le k_2\le K,
$$

**不依赖 $p$**。虽然信息量 $\mathcal I_k=n_k/[p(1-p)]$ 依赖 $p$，但相关系数只由样本量之比决定，所以同一组 $c_k$ 对一切 $p$ 都适用。这是二元数据能用「一套临界值走天下」的原因。

#### 精确版：误差消耗 + 反演

正态近似仍有 16.1.1 节的两个问题。精确 RCI 的做法是：

1. 指定 $\pi_1,\ldots,\pi_K>0$，$\sum\pi_k=\alpha$，表示母检验在各次分析拒绝「假定 $p_0$」的概率。
2. 对每个 $p_0$，构造一个检验 $H_0:p=p_0$ 的双侧精确检验，边界为

$$
a_k(p_0)=\max\{a:\ r_k^L(p_0)\le\pi_k/2\},
\qquad
b_k(p_0)=\min\{b:\ r_k^U(p_0)\le\pi_k/2\}.
$$

3. 反演这一族检验：

$$
I_k=\{p_0:\ a_k(p_0)<S_k<b_k(p_0)\}.
$$

因为 $\sum\pi_k=\alpha$，每个 $p_0$ 的检验双侧错误率至多 $\alpha$，所以

$$
\Pr_{p=p_0}\{a_k(p_0)<S_k<b_k(p_0)\ \forall k\}\ge1-\alpha.
$$

事件「$p_0$ 属于每个 $I_k$」恰好就是「从未拒绝 $p_0$」，于是 RCI 序列的联合覆盖率至少 $1-\alpha$。

**注意**：$I_k$ 只用第 $k$ 阶段的边界 $a_k(p_0),b_k(p_0)$，不是前 $k$ 个区间的交集。联合覆盖率来自「对所有 $k$ 同时不拒绝」这个事件，而不是逐次取交集。这一点在第 10 章的正态 RCI 里也是一样的。

原书用方案 6、$\pi_1=0.0333,\pi_2=0.0334,\pi_3=0.0333$ 计算 90% RCI。我们的复算（$p_0$ 网格步长 $0.001$）给出：

| 结果 | 复算 RCI | 书中 RCI |
|---|---|---|
| $k=1,S=0$ | $(0.001,0.239)$ | $(0.000,0.239)$ |
| $k=1,S=1$ | $(0.002,0.342)$ | $(0.001,0.342)$ |
| $k=1,S=5$ | $(0.107,0.635)$ | $(0.107,0.636)$ |
| $k=2,S=(2,6)$ | $(0.092,0.458)$ | $(0.092,0.458)$ |
| $k=3,S=(2,4,10)$ | $(0.150,0.458)$ | $(0.150,0.458)$ |

下界差 $0.001$ 来自网格分辨率与端点取整，不是方法差异。若要把端点精确到三位小数，Coe & Tamhane 建议在 $p_0=0.0005,0.0015,\ldots,0.9995$ 上判定，并利用对称性只算一半。

#### 保守性从哪来，怎么减

二项分布是离散的，$r_k^L(p_0)$ 与 $r_k^U(p_0)$ 只能跳跃式变化，$a_k(p_0),b_k(p_0)$ 又是整数。实际花掉的错误概率通常小于 $\pi_k$，于是 RCI 比需要的更宽。这就是**保守性**。

一种减小办法是把每个 $\pi_k$ 中「未消耗」的部分结转到后续分析。例如第一阶段定下 $a_1,b_1$ 后，未用完的 $\pi_1/2-r_1^L(p)$ 与 $\pi_1/2-r_1^U(p)$ 可以加到第二阶段的预算里：

$$
a_2(p_0)=\max\{a:\ r_2^L(p_0)\le\pi_2/2+[\pi_1/2-r_1^L(p)]\},
$$

$$
b_2(p_0)=\min\{b:\ r_2^U(p_0)\le\pi_2/2+[\pi_1/2-r_1^U(p)]\}.
$$

依次类推。这样能把实际覆盖率拉回更接近 $1-\alpha$，但计算更复杂，且仍然不能完全消除离散性。

Coe & Tamhane 的原始构造用的是 Blyth–Still 对 Sterne 方法的成组序贯推广，区间不等尾、通常更窄。原书比较后认为两类 RCI 的差异「大概不具重大实际意义」。

---

## 16.2 两个伯努利概率

### 16.2.1 精确运行特性

设治疗组 A、B 的应答分别独立服从 $B(p_A)$、$B(p_B)$。第 $k$ 组在 A、B 上的样本量为 $m_{Ak},m_{Bk}$，累计 $n_{Ak},n_{Bk}$，累计成功数 $S_{Ak},S_{Bk}$。

对每个 $k$，令

$$
\Omega_k=\{0,1,\ldots,n_{Ak}\}\times\{0,1,\ldots,n_{Bk}\},
$$

把它分成三个互斥区域：继续域 $\mathcal C_k$、接受 $H_0$ 域 $\mathcal A_{0k}$、拒绝 $H_0$ 域 $\mathcal A_{Ak}$。检验规则是：

- $(S_{Ak},S_{Bk})\in\mathcal A_{0k}$：停止，接受 $H_0$；
- $(S_{Ak},S_{Bk})\in\mathcal A_{Ak}$：停止，拒绝 $H_0$；
- $(S_{Ak},S_{Bk})\in\mathcal C_k$：继续到第 $k+1$ 阶段。

并要求 $\mathcal C_K=\varnothing$，保证第 $K$ 阶段一定停止。这个框架同时覆盖单侧检验、带内楔形的双侧检验、不带内楔形的双侧检验（此时 $\mathcal A_{0k}=\varnothing$，$k<K$）。

记 $C_k(y_A,y_B;p_A,p_B)$ 为「到达第 $k$ 阶段且 $S_{Ak}=y_A,S_{Bk}=y_B$」的概率。第一阶段是乘积：

$$
C_1(y_A,y_B;p_A,p_B)=B_{m_{A1}}(y_A,p_A)B_{m_{B1}}(y_B,p_B).
$$

对 $k=2,\ldots,K$，

$$
\begin{aligned}
C_k(y_A,y_B;p_A,p_B)
&=\mathop{\sum\sum}_{(i,j)\in\mathcal C_{k-1}}
C_{k-1}(i,j;p_A,p_B)\\
&\qquad\times B_{m_{Ak}}(y_A-i,p_A)\,
B_{m_{Bk}}(y_B-j,p_B).
\end{aligned}
\tag{16.14}
$$

期望总样本量为

$$
\begin{aligned}
&\sum_{k=1}^{K}(n_{Ak}+n_{Bk})\\
&\qquad\times\mathop{\sum\sum}_{(i,j)\notin\mathcal C_k}C_k(i,j;p_A,p_B),
\end{aligned}
\tag{16.15}
$$

功效函数为

$$
\begin{aligned}
\pi(p_A,p_B)
&=\sum_{k=1}^{K}\ \mathop{\sum\sum}_{(i,j)\in\mathcal A_{Ak}}\\
&\qquad C_k(i,j;p_A,p_B).
\end{aligned}
\tag{16.16}
$$

检验的**规模**是 $H_0$ 下I 类错误的上确界：

$$
\sup_{p_A=p_B}\pi(p_A,p_B).
\tag{16.17}
$$

#### O'Brien–Fleming 三阶段例子

原书用 O'Brien & Fleming (1979, 第 5 节) 的三阶段设计：A 组每组 7 人，B 组每组 14 人，总最大样本量 $3\times21=63$。标准化统计量为

$$
Z_k=\left(\hat p_A^{(k)}-\hat p_B^{(k)}\right)\sqrt{\mathcal I_k},
\qquad
\mathcal I_k=\left[(n_{Ak}^{-1}+n_{Bk}^{-1})\tilde p_k(1-\tilde p_k)\right]^{-1},
\tag{16.18}
$$

其中 $\tilde p_k=(S_{Ak}+S_{Bk})/(n_{Ak}+n_{Bk})$ 是合并比例。双侧 OBF 边界为

$$
|Z_k|\ge C_B(3,0.05)\sqrt{3/k}=2.004\sqrt{3/k},
$$

即 $3.471,2.454,2.004$。

用 (16.14)–(16.17) 精确计算：

- 真实规模 $0.0536$，不是正态近似暗示的 $0.05$；
- $(p_A,p_B)=(0.4,0.1)$ 时功效 $0.797$，期望总样本量 $53.30$；
- $(0.1,0.4)$ 时功效 $0.743$，期望总样本量 $56.86$。

两个方向的功效不同，因为合并比例 $\tilde p_k$ 与组大小不平衡（7 vs 14）共同作用；这不是程序错误，而是精确计算才能看见的不对称。

若要把规模压到 $0.05$ 以下，可以把最终临界值从 $2.004$ 提到 $2.036$。这样精确规模变成 $0.0499$，但功效降到 $0.792$ 与 $0.734$。表 16.5 显示，最终接受域只有六个条目改变。

我们的复算还核对了表 16.4 的继续域：

- 第 1 阶段：$S_{A1}=0$ 要求 $S_{B1}\le11$，$S_{A1}=1$ 要求 $\le12$，$S_{A1}=2$ 要求 $\le13$，$S_{A1}=3$ 要求 $\le14$；
- 第 2 阶段：$S_{A2}=0$ 对应 $S_{B2}\le9$，$S_{A2}=1$ 对应 $\le12$，$S_{A2}=8$ 对应 $6$–$25$，$S_{A2}=9$ 对应 $8$–$26$。

这些整数区间正是「二维决策域」的具体形状：它不是一条直线，而是一条随 $S_A$ 移动的带状区域。

#### 规模的精确曲线

精确规模 $0.0536$ 不是发生在 $p=0.5$，而是发生在 $p\approx0.27$ 与 $p\approx0.73$ 两个**对称**点；$p=0.5$ 处只有 $0.0454$。这一点值得停一下：$H_0$ 是复合假设 $p_A=p_B=p$，$p$ 是滋扰参数；检验在每个 $p$ 下的I 类错误不同，规模取上确界。离散性使得某些「不太可能」的 $p$ 恰好凑出最大的越界概率。两个峰关于 $0.5$ 对称，是因为把两组互换并把 $p$ 换成 $1-p$ 后设计不变。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 16.2　两样本精确检验的规模曲线</p>
    <p class="viz-sub">三阶段 7 vs 14、OBF 边界；实线为原始最终临界值 2.004，虚线为修正后的 2.036。曲线为 $\pi(p,p)$，由二维递推精确计算，非模拟。</p>
  </div>
  <div class="viz-body">
    <div id="f162"></div>
    <div class="viz-readout" id="f162-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>原始设计</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>修正设计</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f162");
    var ro = document.getElementById("f162-readout");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var m = [7, 7, 7], mb = [14, 14, 14];
    var nA = [7, 14, 21], nB = [14, 28, 42];
    var zcrit0 = [3.471, 2.454, 2.004];

    function pmf(mk, p) {
      var arr = [], c = Math.pow(1 - p, mk);
      for (var y = 0; y <= mk; y++) {
        arr.push(c);
        c = c * (p / (1 - p)) * (mk - y) / (y + 1);
      }
      return arr;
    }
    function zmat(n1, n2) {
      var Z = [], phatA = [], phatB = [], sbSum = [];
      for (var i = 0; i <= n1; i++) phatA.push(i / n1);
      for (var j = 0; j <= n2; j++) phatB.push(j / n2);
      for (i = 0; i <= n1; i++) {
        var row = [];
        for (j = 0; j <= n2; j++) {
          var pt = (i + j) / (n1 + n2);
          var se = Math.sqrt(pt * (1 - pt) * (1 / n1 + 1 / n2));
          var d = phatA[i] - phatB[j];
          row.push(se > 0 ? d / se : (d === 0 ? 0 : (d > 0 ? 1e9 : -1e9)));
        }
        Z.push(row);
      }
      return Z;
    }
    var Zs = [zmat(7, 14), zmat(14, 28), zmat(21, 42)];

    function sizeAt(p, crit) {
      var pa = pmf(7, p), pb = pmf(14, p);
      var C = [], i, j, di, dj;
      for (i = 0; i <= 7; i++) {
        var row = [];
        for (j = 0; j <= 14; j++) row.push(pa[i] * pb[j]);
        C.push(row);
      }
      var power = 0;
      for (var k = 0; k < 3; k++) {
        var Z = Zs[k];
        for (i = 0; i < C.length; i++) for (j = 0; j < C[0].length; j++) {
          if (Math.abs(Z[i][j]) >= crit[k]) power += C[i][j];
        }
        if (k === 2) break;
        var next = [], n1 = C.length - 1, n2 = C[0].length - 1;
        for (i = 0; i <= n1 + 7; i++) next.push(new Array(n2 + 15).fill(0));
        for (i = 0; i <= n1; i++) for (j = 0; j <= n2; j++) {
          var v = C[i][j];
          if (!v || Math.abs(Z[i][j]) >= crit[k]) continue;
          for (di = 0; di <= 7; di++) {
            if (!pa[di]) continue;
            for (dj = 0; dj <= 14; dj++) {
              next[i + di][j + dj] += v * pa[di] * pb[dj];
            }
          }
        }
        C = next;
      }
      return power;
    }

    function draw() {
      var pts0 = [], pts1 = [], grid = [];
      for (var p = 0.02; p <= 0.981; p += 0.01) {
        grid.push(+p.toFixed(3));
        pts0.push([p, sizeAt(p, zcrit0)]);
        pts1.push([p, sizeAt(p, [3.471, 2.454, 2.036])]);
      }
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 20, right: 24, bottom: 48, left: 58 },
        xDomain: [0, 1], yDomain: [0, 0.08],
        xLabel: "公共成功概率 p", yLabel: "拒绝概率 π(p,p)"
      });
      chart.setScales([0, 1], [0, 0.08]).axes();
      chart.hline(0.05, { color: "var(--line-strong)", dash: "4 4", label: "0.05" });
      chart.line(pts0, { color: "var(--series-1)", width: 2.2 });
      chart.line(pts1, { color: "var(--series-2)", width: 2, dash: "5 4" });
      var mx0 = pts0.reduce(function (a, b) { return b[1] > a[1] ? b : a; });
      var mx1 = pts1.reduce(function (a, b) { return b[1] > a[1] ? b : a; });
      chart.dots([mx0, mx1], { color: "var(--series-1)", r: 4 });
      chart.label(mx0[0], mx0[1], "0.0536", { dx: 6, dy: -6 });
      chart.label(mx1[0], mx1[1], "0.0499", { dx: 6, dy: 10 });
      ro.innerHTML = "原始设计在 $p\\approx0.27$ 与 $p\\approx0.73$ 两个对称点都达到 $0.0536$；" +
        "$p=0.5$ 处只有 $0.0454$。修正设计把两个峰都压到 $0.0499$。" +
        "规模是 $p_A=p_B$ 上的上确界，不是 $p=0.5$ 处的值。";
    }
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：两条曲线都远低于 $0.05$ 的大部分区域，只在中间某处拱起。离散分布下「规模 $=\alpha$」几乎不可能精确成立；设计者只能在「不超过」与「尽量接近」之间选一个整数边界。修正设计把拱顶压到 $0.0499$，代价是整条曲线略低——这就是功效损失。

---

### 16.2.2 终止后的精确推断

把 16.1.3 节的方法推广到两样本。充分统计量 $(S_{Ak},S_{Bk})$ 是二维的，所以每个阶段内还要规定排序准则；原书按 (16.18) 的 $Z_k$ 排序。

记第 $k$ 阶段停止域的上部为 $\mathcal A_k^+$、下部为 $\mathcal A_k^-$：

- 双侧 $H_0:p_A=p_B$：$\mathcal A_k^+=\mathcal A_{Ak}\cap\{Z_k>0\}$，$\mathcal A_k^-=\mathcal A_{Ak}\cap\{Z_k<0\}$；
- 单侧 $H_0:p_A\le p_B$：$\mathcal A_k^+=\mathcal A_{Ak}$，$\mathcal A_k^-=\mathcal A_{0k}$；
- 单侧 $H_0:p_A\ge p_B$：$\mathcal A_k^+=\mathcal A_{0k}$，$\mathcal A_k^-=\mathcal A_{Ak}$。

若观测 $(k^*,z^*)$ 落在上部（或 $k^*=K$），定义

记 $\Omega_{k^*}^+(z^*)=\{(i,j)\in\Omega_{k^*}:Z_{k^*}\ge z^*\}$，则

$$
\begin{aligned}
p_U(p_A,p_B)
&=\Pr_{(p_A,p_B)}\{(T,Z_T)\succeq(k^*,z^*)\}\\
&=\sum_{k=1}^{k^*-1}\ \mathop{\sum\sum}_{(i,j)\in\mathcal A_k^+}C_k(i,j;p_A,p_B)\\
&\quad+\mathop{\sum\sum}_{(i,j)\in\Omega_{k^*}^+(z^*)}C_{k^*}(i,j;p_A,p_B),
\end{aligned}
$$

并令

$$
p_L(p_A,p_B)=1-p_U(p_A,p_B)+\Pr_{(p_A,p_B)}\{(T,Z_T)=(k^*,z^*)\}.
$$

若落在下部，则上下互换。可以证明，对任意 $0<\epsilon<1$，

$$
\Pr\{p_L(\tilde p_A,\tilde p_B)<\epsilon\}\le\epsilon,
\qquad
\Pr\{p_U(\tilde p_A,\tilde p_B)<\epsilon\}\le\epsilon,
$$

所以它们可以作为检验 $H_0:(p_A,p_B)=(\tilde p_A,\tilde p_B)$ 的单侧 P 值，只是因离散性略保守。

由于 $H_0:p_A=p_B$ 下的公共概率未知，定义

$$
P_U=\sup_{p_A=p_B}p_U(p_A,p_B),
\qquad
P_L=\sup_{p_A=p_B}p_L(p_A,p_B).
$$

双侧 P 值是较小者的两倍。置信区间则对差值、比值、比值比分别取相应的上确界：

- 差值 $\delta=p_A-p_B$：$(\delta_L,\delta_U)$ 满足 $\sup_{p_A}p_U(p_A,p_A-\delta_L)=\alpha/2$ 与 $\sup_{p_A}p_L(p_A,p_A-\delta_U)=\alpha/2$；
- 比值 $\rho=p_A/p_B$：把 $p_B=p_A/\rho$ 代入，对 $p_A$ 取上确界；
- 比值比 $\psi$：把 $p_B=p_A/[\psi(1-p_A)+p_A]$ 代入，对 $p_A\in[0,1]$ 取上确界。

这些上确界使区间比「已知公共 $p$」时更宽，但保证了对整个复合原假设的有效性。

---

### 16.2.3 差值的重复置信区间

对 $\delta=p_A-p_B$，$(1-\alpha)$ 水平的 RCI 序列要求

$$
\Pr_{(p_A,p_B)}\{\delta\in I_k\text{ 对所有 }k=1,\ldots,K\}\ge1-\alpha
\tag{16.19}
$$

对一切满足 $p_A-p_B=\delta$ 的 $(p_A,p_B)$ 成立。

正态近似版为

$$
\begin{aligned}
I_k=\Bigg(&\hat p_A^{(k)}-\hat p_B^{(k)}\\
&\pm c_k\sqrt{\frac{\hat p_A^{(k)}(1-\hat p_A^{(k)})}{n_{Ak}}
+\frac{\hat p_B^{(k)}(1-\hat p_B^{(k)})}{n_{Bk}}}\Bigg).
\end{aligned}
$$

$c_k$ 来自某个双侧错误率为 $\alpha$ 的母检验。若信息增量不等且不可预测，用误差消耗定义母检验，信息量估计为

$$
\mathcal I_k=\left(\frac{\hat p_A^{(k)}(1-\hat p_A^{(k)})}{n_{Ak}}
+\frac{\hat p_B^{(k)}(1-\hat p_B^{(k)})}{n_{Bk}}\right)^{-1}.
$$

#### 精确 RCI

精确版要先指定累积错误概率 $0\le\phi_1\le\cdots\le\phi_K=\alpha$（注意这里是**累积**，不是每次分析的增量）。对每一对 $(p_A^*,p_B^*)$，构造检验 $H^*:(p_A,p_B)=(p_A^*,p_B^*)$：

- 若第 $k$ 阶段 $Z_k\notin(a_k(p_A^*,p_B^*),b_k(p_A^*,p_B^*))$，停止并拒绝 $H^*$；
- 若到第 $K$ 阶段仍未拒绝，接受 $H^*$。

边界用 $C_k$ 递推构造；这里采用 Stallard & Todd (2000) 的累积误差处理，而不是第 8 章的逐次 $\pi_k$。定义事件

$$
G_j=\{a_i<Z_i<b_i,\ i=1,\ldots,j-1;\ Z_j\le a_j\},
$$

$$
H_j=\{a_i<Z_i<b_i,\ i=1,\ldots,j-1;\ Z_j\ge b_j\}.
$$

依次取 $a_k(p_A^*,p_B^*)$ 为满足

$$
\Pr_{(p_A^*,p_B^*)}\left\{\bigcup_{j=1}^{k}G_j\right\}\le\phi_k/2
$$

的最大整数，$b_k$ 为满足

$$
\Pr_{(p_A^*,p_B^*)}\left\{\bigcup_{j=1}^{k}H_j\right\}\le\phi_k/2
$$

的最小整数。然后对固定 $\delta$ 取

$$
a_k(\delta)=\inf_{p_A-p_B=\delta}a_k(p_A,p_B),
\qquad
b_k(\delta)=\sup_{p_A-p_B=\delta}b_k(p_A,p_B).
$$

反演得到

$$
I_k=\{\delta:\ a_k(\delta)<Z_k<b_k(\delta)\}.
$$

计算量不小：每个 $\delta$ 都要在 $p_A$ 的网格上重建一组序贯边界。但组数不多、组规模适中时仍可接受。Lin, Wei & DeMets (1991) 给出过类似构造。

---

### 16.2.4 滋扰参数造成的保守性

两样本精确检验的保守性来自：必须在**所有**满足 $H_0$ 的 $(p_A,p_B)$ 下控制错误率。规模 (16.17) 可能出现在某个公共概率 $p$ 上，而这个 $p$ 在临床上并不一定可信。图 16.2 的两个拱顶就是这一现象。

两条改进路线：

1. **限制滋扰参数范围**：如果从前期数据知道 $p$ 大致在 $[0.2,0.6]$，只在这个区间取上确界，规模会更接近 $\alpha$，但结论只在这个范围内有效。
2. **自适应处理**：把每阶段的滋扰参数估计当作真值，用信息监查更新样本量。第 8.6.3 节与第 18 章走这条路；代价是I 类错误的精确控制更复杂，通常要用模拟核对。

---

## 16.3 基于比值比的精确检验

### 16.3.1 条件化如何消去滋扰参数

两样本比较的另一个表述用比值比：

$$
\psi=\frac{p_A(1-p_B)}{p_B(1-p_A)}.
$$

$\psi=1$ 当且仅当 $p_A=p_B$。Jung & Sargent (2014) 用这个表述构造II 期两阶段设计；原书把它推广到一般的 $K$ 阶段误差消耗。

先看单阶段。设 A、B 的成功数分别为 $S_A,S_B$，总成功数 $S=S_A+S_B=s$。给定 $S=s$，$S_A$ 的条件概率质量函数为

$$
\begin{aligned}
h(s_A\mid m_A,m_B,s,\psi)
&=\frac{\binom{m_A}{s_A}\binom{m_B}{s-s_A}\psi^{s_A}}
{\sum_{i=\ell}^{u}\binom{m_A}{i}\binom{m_B}{s-i}\psi^{i}},\\
&\qquad \ell\le s_A\le u,
\end{aligned}
\tag{16.20}
$$

其中 $\ell=\max\{0,s-m_B\}$，$u=\min\{s,m_A\}$。$\psi=1$ 时这是超几何分布；一般 $\psi$ 时称为 Fisher 非中心超几何分布。

**关键**：条件分布只含 $\psi$，不含 $p_A,p_B$ 的其余组合。总成功数 $S$ 是辅助统计量；给定 $S$，I 类错误可以在水平 $\alpha$ 上精确控制，不需要对滋扰参数取上确界。这是条件检验相对 16.2 节无条件检验的最大优势。

Fisher (1935) 的检验：对 $H_0:\psi\le1$ 对 $\psi>1$，若 $S_A\ge c_\alpha$ 则拒绝，其中 $c_\alpha$ 是满足

$$
\Pr(S_A\ge c_\alpha\mid S=s,\psi=1)
=\sum_{s_A=c_\alpha}^{s}h(s_A\mid m_A,m_B,s,1)\le\alpha
\tag{16.21}
$$

的最小整数。

条件功效 $\Pr(S_A\ge c_\alpha\mid S=s,\psi)$ 依赖观测到的 $s$，也依赖 $m_A,m_B$。总体功效要对 $S$ 的分布再求和。

### 16.3.2 多阶段的困难：总成功数是随机的

成组序贯中，每次分析的总成功数 $S_k$ 是随机的，而且依赖未知的 $p_A,p_B$。因此边界不能事先固定为常数，必须依赖已观测的成功数序列。一般形式为

$$
\begin{array}{ll}
\text{第 }k=1,\ldots,K-1\text{ 组之后}\\[2pt]
\quad S_{Ak}\le a_k(S_1,\ldots,S_k) & \text{停止，接受 }H_0,\\
\quad S_{Ak}\ge b_k(S_1,\ldots,S_k) & \text{停止，拒绝 }H_0,\\
\quad a_k<S_{Ak}<b_k & \text{继续},\\[4pt]
\text{第 }K\text{ 组之后}\\[2pt]
\quad S_{AK}<b_K(S_1,\ldots,S_K) & \text{停止，接受 }H_0,\\
\quad S_{AK}\ge b_K(S_1,\ldots,S_K) & \text{停止，拒绝 }H_0.
\end{array}
\tag{16.22}
$$

边界依赖 $S_1,\ldots,S_k$ 的完整序列，这是它与 16.2 节固定边界最本质的区别。计算时以观测到的 $\{m_{A1},m_{B1},s_1,\ldots,m_{AK},m_{BK},s_K\}$ 为条件，第 $k$ 阶段的 $S_{Ak}$ 服从非中心超几何 (16.20)。

记继续域

$$
\mathcal{CR}_k=\{a_k(s_1,\ldots,s_k)+1,\ldots,b_k(s_1,\ldots,s_k)-1\},
$$

并令 $C_k(s_{Ak},\psi)=\Pr\{\text{到达第 }k\text{ 阶段且 }S_{Ak}=s_{Ak}\}$。则

$$
C_1(s_{A1},\psi)=h(s_{A1}\mid m_{A1},m_{B1},s_1,\psi),
$$

$$
C_k(s_{Ak},\psi)=\sum_{j\in\mathcal{CR}_{k-1}}
C_{k-1}(j,\psi)\,h(s_{Ak}-j\mid m_{Ak},m_{Bk},s_k,\psi).
\tag{16.23}
$$

### 16.3.3 误差消耗边界

先考虑无无效边界（或非约束性无效边界）。令 $a_1=\cdots=a_{K-1}=-1$，于是程序只由 $\{b_1,\ldots,b_K\}$ 决定。采用 Slud–Wei 单侧误差消耗：累计I 类错误 $\phi_1\le\cdots\le\phi_K=\alpha$ 事先固定。

第一阶段取 $b_1$ 为满足

$$
\sum_{s_{A1}=b_1}^{m_{A1}}C_1(s_{A1},1)\le\phi_1
\tag{16.24}
$$

的最小整数。第 $k\ge2$ 阶段取 $b_k$ 为满足

$$
\sum_{s_{A1}=b_1}^{m_{A1}}C_1(s_{A1},1)+\cdots+
\sum_{s_{A,k-1}=b_{k-1}}^{m_{A,k-1}}C_{k-1}(s_{A,k-1},1)
+\sum_{s_{Ak}=b_k}^{m_{Ak}}C_k(s_{Ak},1)\le\phi_k
\tag{16.25}
$$

的最小整数。用累积 $\phi_k$ 而不是逐次 $\pi_k$，是 Stallard–Todd 处理离散性的做法：仍略保守，但比「每次分配一点、不结转」轻。

### 16.3.4 功效、信息量与无效边界

设计到指定功效要额外工作：关于 $\psi$ 的信息依赖每阶段的 $S_k$，而 $S_k$ 的分布又依赖未知的 $p_A,p_B$。原书的做法是：

1. 写出第 $k$ 次分析的似然

$$
\prod_{j=1}^{k}h(s_{Aj}\mid m_{Aj},m_{Bj},s_j,\psi).
\tag{16.26}
$$

2. 由第 15.6 节的定理 15.3，$(\hat\psi_1,\ldots,\hat\psi_K)$ 近似多元正态，方差与协方差服从典范联合分布，$\operatorname{Var}(\hat\psi_k)=\mathcal I_k^{-1}$。
3. 用正态近似选一个固定样本设计，乘膨胀因子得到 $\mathcal I_{\max}$，再按观测信息消耗I、II 类错误。
4. 用信息监查选组规模，使最终信息达到目标。
5. 有效性边界与无效边界可以先用正态近似的 $Z_k=\hat\psi_k\sqrt{\mathcal I_k}$ 定义，再用精确递推校准。

非约束性无效边界 $a_1,\ldots,a_{K-1}$ 取满足

$$
\sum_{s_{A1}=0}^{a_1}C_1(s_{A1},\psi^*)+\cdots+
\sum_{s_{A,k-1}=0}^{a_{k-1}}C_{k-1}(s_{A,k-1},\psi^*)
+\sum_{s_{Ak}=0}^{a_k}C_k(s_{Ak},\psi^*)\le\phi_{2,k}
$$

的最小整数，最终令 $a_K=b_K-1$。这里用的是 $\psi=\psi^*$（备择）下的II 类错误消耗 $\phi_{2,k}$。注意上边界 $b_1,\ldots,b_{k-1}$ 出现在继续域 $\mathcal{CR}_{k-1}$ 中，所以计算 $a_k$ 时必须已经把前面的 $b$ 定好。

**作者观点**：条件化是这段推导的核心。它把一个「两参数、带滋扰参数」的问题变成一个「单参数 $\psi$」的问题；代价是边界变成数据依赖的，计算更重，且功效要对 $S$ 的随机分布再积分。

---

## 16.4 比值比与多个 $2\times2$ 列联表

### 16.4.1 常数比值比模型

分层 $2\times2$ 表在**每一层有相同比值比**的假设下，可以用一个参数 $\psi$ 概括。设第 $j$ 层（$j=1,\ldots,J$）A、B 的成功概率为 $p_{Aj},p_{Bj}$，模型为

$$
\frac{p_{Aj}(1-p_{Bj})}{p_{Bj}(1-p_{Aj})}=\psi,
\qquad j=1,\ldots,J.
$$

令 $\theta=\log\psi$，检验 $H_0:\theta=0$ 对 $\theta\ne0$，或 $H_0:\theta\le0$ 对 $\theta>0$。只有一层时，这就退化为 16.2–16.3 节的两样本问题。

### 16.4.2 Mantel–Haenszel 估计与方差

第 $k$ 次分析时，第 $j$ 层 A、B 的样本量为 $n_{Ajk},n_{Bjk}$，成功数为 $S_{Ajk},S_{Bjk}$，$N_{jk}=n_{Ajk}+n_{Bjk}$。Mantel–Haenszel 估计为

$$
\hat\psi^{(k)}
=\frac{\sum_{j=1}^{J}S_{Ajk}(n_{Bjk}-S_{Bjk})/N_{jk}}
{\sum_{j=1}^{J}S_{Bjk}(n_{Ajk}-S_{Ajk})/N_{jk}},
\qquad
\hat\theta^{(k)}=\log\hat\psi^{(k)}.
$$

约定 $N_{jk}=0$ 时 $0/0$ 项取 0。Robins–Breslow–Greenland 方差估计为：令

$$
P_{j,k}=\frac{S_{Ajk}+n_{Bjk}-S_{Bjk}}{N_{jk}},
\qquad
Q_{j,k}=\frac{S_{Bjk}+n_{Ajk}-S_{Ajk}}{N_{jk}},
$$

$$
R_{j,k}=\frac{S_{Ajk}(n_{Bjk}-S_{Bjk})}{N_{jk}},
\qquad
U_{j,k}=\frac{S_{Bjk}(n_{Ajk}-S_{Ajk})}{N_{jk}},
$$

以及 $R_{+,k}=\sum_jR_{j,k}$、$U_{+,k}=\sum_jU_{j,k}$。则

$$
V_k=\frac{\sum_jP_{j,k}R_{j,k}}{2R_{+,k}^2}
+\frac{\sum_j(P_{j,k}U_{j,k}+Q_{j,k}R_{j,k})}{2R_{+,k}U_{+,k}}
+\frac{\sum_jQ_{j,k}U_{j,k}}{2U_{+,k}^2}.
$$

定义

$$
\mathcal I_k=V_k^{-1},
\qquad
Z_k=\hat\theta^{(k)}\sqrt{\mathcal I_k}.
$$

$\mathcal I_k$ **不是**严格意义上的 Fisher 信息量，因为 Mantel–Haenszel 估计不是 100% 有效；它表示「用这种估计方式时的有效信息」。这是第 15 章「估计量决定信息量」的一个具体例子。

### 16.4.3 什么时候可以当成典范联合分布

Jennison & Turnbull (1991c) 证明，在以下任一情形下，$\{Z_1,\ldots,Z_K\}$ 近似服从信息水平 $\{\mathcal I_1,\ldots,\mathcal I_K\}$ 的典范联合分布，$\theta=\log\psi$：

1. 样本量只在**单一层**内增加；
2. 有多层，且每层内两治疗的样本量以相同速率增长；
3. 每次分析都观测到新层，但不向旧层添加新受试者，且不同层可视为来自「超总体」的随机样本。

这三种情形覆盖了大多数实际设计：固定中心数、中心样本量同步增长；或配对研究中层数不断增加。若情形不满足，典范分布只是近似，需要用模拟或精确计算核对。

### 16.4.4 Ille-et-Vilaine 数据

表 16.6 是 Breslow & Day (1980, p. 137) 的六层病例对照数据，第三次分析是原始数据，前两次是「假如按成组序贯开展可能观测到」的假想累计值。原书明确说明前两次是 hypothetical；讲义在引用时保留这一标注。

用 Mantel–Haenszel 复算（R 实跑）：

| $k$ | $\hat\theta_k$ | $\sqrt{V_k}$ | $\hat\psi_k$ | Pocock 90% RCI | OBF 90% RCI |
|---:|---:|---:|---:|---|---|
| 1 | 1.60 | 0.336 | 4.93 | $(2.5,9.6)$ | $(1.8,13.4)$ |
| 2 | 1.58 | 0.227 | 4.85 | $(3.1,7.6)$ | $(3.0,7.8)$ |
| 3 | 1.64 | 0.189 | 5.16 | $(3.5,7.5)$ | $(3.7,7.1)$ |

RCI 的形式是 $\hat\theta_k\pm c_k\sqrt{V_k}$，再取指数。Pocock 用 $c_k=C_P(3,0.1)=1.992$；OBF 用 $c_k=C_B(3,0.1)\sqrt{3/k}=1.710\sqrt{3/k}$。复算与表 16.7 逐格一致。

第一次分析的区间已经不含 1，说明如果真按这个序贯设计做，第一次期中就可能得出「暴露有影响」的结论。这是成组序贯的典型张力：统计上可以早停，但是否应该早停还要看偏倚、随访与临床解释。

### 16.4.5 Leisure World 数据

表 16.8 是另一组配对数据：每个匹配集由 1 名病例和 4 名对照组成，记录病例是否暴露、4 名对照中有几名暴露。第三次分析是 Breslow & Day (1980, p. 174) 的原始数据，前两次同样是假想累计值。

复算：

| $k$ | $\hat\theta_k$ | $\sqrt{V_k}$ | $\hat\psi_k$ | Pocock 90% RCI | OBF 90% RCI |
|---:|---:|---:|---:|---|---|
| 1 | 2.28 | 0.831 | 9.75 | $(1.9,51.0)$ | $(0.8,114.3)$ |
| 2 | 2.07 | 0.538 | 7.90 | $(2.7,23.1)$ | $(2.6,24.4)$ |
| 3 | 2.14 | 0.463 | 8.46 | $(3.4,21.3)$ | $(3.8,18.7)$ |

与表 16.9 基本一致；第一行 $\hat\psi$ 的 $9.74$ 与复算 $9.75$ 是舍入差，Pocock 上界 $51.1$ 与 $51.0$ 也是舍入差。第二次分析的两类 RCI 都已排除 1，因此本可以提前作出支持暴露效应的决定。

**原书问题**：表 16.9 的标题写「比值比 $\psi$ 在**六层**间恒定」，但 Leisure World 的设计是「每个匹配集一层」，层数远多于六，且表中列的是匹配集类型而非六个层。这个「六层」很可能是从表 16.7 复制时未改。讲义按「各匹配集共享同一 $\psi$」理解，并在问题记录中标注。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 16.3　分层比值比的 90% 重复置信区间</p>
    <p class="viz-sub">Pocock 与 OBF 母检验下的 $\psi$ 区间；纵轴为比值比，虚线为 $\psi=1$。数据为原书表 16.6/16.8 的复算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f163-data">数据集</label>
        <select id="f163-data">
          <option value="ille">Ille-et-Vilaine（六层，层内样本量增长）</option>
          <option value="lw">Leisure World（匹配集，层数增长）</option>
        </select>
      </div>
    </div>
    <div id="f163"></div>
    <div class="viz-readout" id="f163-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Pocock</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>OBF</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f163");
    var sel = document.getElementById("f163-data");
    var ro = document.getElementById("f163-readout");
    if (!host || !window.Sequential || !sel) return;
    var S = window.Sequential;
    var D = {
      ille: {
        theta: [1.60, 1.58, 1.64], sv: [0.336, 0.227, 0.189],
        ymax: 15, name: "Ille-et-Vilaine"
      },
      lw: {
        theta: [2.28, 2.07, 2.14], sv: [0.831, 0.538, 0.463],
        ymax: 120, name: "Leisure World"
      }
    };
    function draw() {
      var d = D[sel.value];
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 20, right: 26, bottom: 48, left: 60 },
        xDomain: [0.4, 3.6], yDomain: [0, d.ymax],
        xTickValues: [1, 2, 3], xFormat: function (v) { return "k=" + v; },
        xLabel: "分析", yLabel: "比值比 ψ"
      });
      chart.setScales([0.4, 3.6], [0, d.ymax]).axes();
      chart.hline(1, { color: "var(--line-strong)", dash: "4 4", label: "ψ = 1" });
      for (var k = 0; k < 3; k++) {
        var ckP = 1.992, ckO = 1.710 * Math.sqrt(3 / (k + 1));
        var loP = Math.exp(d.theta[k] - ckP * d.sv[k]);
        var hiP = Math.exp(d.theta[k] + ckP * d.sv[k]);
        var loO = Math.exp(d.theta[k] - ckO * d.sv[k]);
        var hiO = Math.exp(d.theta[k] + ckO * d.sv[k]);
        var xp = k + 1 - 0.10, xo = k + 1 + 0.10;
        chart.line([[xp, loP], [xp, hiP]], { color: "var(--series-1)", width: 2.4 });
        chart.line([[xp - 0.06, loP], [xp + 0.06, loP]], { color: "var(--series-1)", width: 2 });
        chart.line([[xp - 0.06, hiP], [xp + 0.06, hiP]], { color: "var(--series-1)", width: 2 });
        chart.dots([[xp, Math.exp(d.theta[k])]], { color: "var(--series-1)", r: 4 });
        chart.line([[xo, loO], [xo, hiO]], { color: "var(--series-2)", width: 2.4 });
        chart.line([[xo - 0.06, loO], [xo + 0.06, loO]], { color: "var(--series-2)", width: 2 });
        chart.line([[xo - 0.06, hiO], [xo + 0.06, hiO]], { color: "var(--series-2)", width: 2 });
        chart.dots([[xo, Math.exp(d.theta[k])]], { color: "var(--series-2)", r: 4 });
      }
      ro.innerHTML = d.name + "：第 1 次分析的两类区间" +
        (sel.value === "ille" ? "都已排除 1。" : "都还包含 1（Pocock 下界 1.9，OBF 下界 0.8）。") +
        " 到第 2 次分析，" + (sel.value === "ille" ? "区间进一步收窄。" : "两类区间都排除了 1。");
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：区间是**重复**置信区间，不是终止置信区间。它们在每个阶段都可以计算，且联合覆盖率为 90%；即使试验没有在该阶段停止，区间也有意义。OBF 在早期更宽（临界值 $1.710\sqrt{3/k}$ 在 $k=1$ 时约 $2.96$），Pocock 更平；这正是第 2、10 章讨论过的宽度—早停权衡在比值比尺度上的重现。

---

## 16.5 病例对照与配对分析

配对病例对照或队列研究是 16.4 节分层设计的重要特例。若第 $j$ 对在第 $k$ 次分析前已被观测，则第 $j$ 层由两个大小为 1 的样本组成，$n_{Ajk}=n_{Bjk}=1$；否则该层为空。

在公共比值比 $\psi$ 下，Mantel–Haenszel 估计退化为 McNemar (1947) 估计

$$
\hat\psi_k=\frac{d_1(k)}{d_2(k)},
$$

其中 $d_1(k)$ 是第一型不一致对数（$S_{Ajk}=1,S_{Bjk}=0$），$d_2(k)$ 是第二型不一致对数（$S_{Ajk}=0,S_{Bjk}=1$）。

不必套用 16.4 节的方差公式。令 $d(k)=d_1(k)+d_2(k)$ 为不一致对总数。给定 $d(k)$，

$$
d_1(k)\sim B\left(d(k),\ p\right),
\qquad
p=\frac{\psi}{1+\psi}.
$$

于是可以直接用 16.1 节的单样本方法：取 $S_k=d_1(k)$、$n_k=d(k)$。$\psi$ 的 RCI 由 $p$ 的 RCI 作变换

$$
\psi=\frac{p}{1-p}
$$

得到。这是一个非常实用的化简：**配对设计不需要新的序贯理论，只需要把「不一致对」当成伯努利观测。**

---

## 16.6 Logistic 回归：协变量调整

设二元观测 $X_1,X_2,\ldots$ 独立，成功概率由 logit 线性函数给出：

$$
\log\frac{p_i}{1-p_i}=\sum_{j=1}^{r}d_{ij}\beta_j,
\qquad
X_i\sim B(p_i).
$$

通常 $d_{i1}=1$，$\beta_1$ 是截距。数据按成组序贯收集，$\hat{\boldsymbol\beta}^{(k)}$ 是到第 $k$ 次分析为止的 MLE。由第 15.6 节，这是广义线性模型，估计量与检验统计量近似服从标准成组序贯分布。

设 $\mathbf c$ 是给定的 $r$ 维向量，$\mathcal I_k^{-1}$ 是 $\mathbf c^T\hat{\boldsymbol\beta}^{(k)}$ 方差的相合估计。则

$$
Z_k=(\mathbf c^T\hat{\boldsymbol\beta}^{(k)}-\gamma)\sqrt{\mathcal I_k},
\qquad k=1,\ldots,K,
$$

近似服从参数 $\theta=\mathbf c^T\boldsymbol\beta-\gamma$ 的典范联合分布。于是可以检验 $H_0:\mathbf c^T\boldsymbol\beta=\gamma$，或构造 $\mathbf c^T\boldsymbol\beta$ 的 RCI。

回到 Ille-et-Vilaine 数据。把「是否暴露」作为反应变量（暴露为 1），第一个协变量区分病例与对照（病例为 1），后五个是层指示变量，不含交互项。这等价于假设各层比值比恒定，与 16.4 节的模型相同，只是估计方法从 Mantel–Haenszel 换成 MLE。

用 R 的 `glm` 对三次分析的累计数据拟合（实跑）：

| $k$ | $\log\hat\psi_k$ | 标准误 |
|---:|---:|---:|
| 1 | 1.617 | 0.335 |
| 2 | 1.597 | 0.228 |
| 3 | 1.670 | 0.190 |

与表 16.7 的 Mantel–Haenszel 结果（$1.60,1.58,1.64$；标准误 $0.336,0.227,0.189$）几乎完全一致。因此两者的 RCI 也会几乎一致。这不是巧合：在常数比值比模型下，Mantel–Haenszel 是条件/分层 MLE 的高效近似；层数不多、每层样本量适中时，两者数值接近。

**教学补充**：logistic 回归的价值不在「换一个估计量」，而在它可以自然地加入连续协变量、交互项、非线性项。一旦模型不再是「每层一个 $2\times2$ 表」，Mantel–Haenszel 就不再适用，而 GLM 框架仍然成立。第 15.6 节的渐近理论在这里第一次真正派上用场。

---

## 16.7 泊松数据与疫苗试验

### 16.7.1 三个例子，同一个条件二项结构

当 $p_A,p_B$ 都很小、样本量很大时，二项分布可以用泊松分布近似。原书给了三个例子。

**疫苗效力试验。** 受试者随机接种疫苗或安慰剂，比较一定时间内的感染概率 $p_V,p_C$。疫苗效力定义为

$$
V_E=1-\frac{p_V}{p_C},
$$

即接种可避免的病例比例。Pfizer COVID-19 疫苗III 期早期报告：每组约 20 000 人，对照组 162 例，接种组 8 例。若两组等样本量，

$$
\hat V_E=1-\frac{8}{162}=0.9506,
$$

即约 95% 的病例可被避免。检验

$$
H_0:V_E\le V_0
\quad\text{对}\quad
H_A:V_E>V_0.
$$

**疫苗安全性试验。** 监测不良反应，比较 $p_V,p_C$，相对危险度 $R=p_V/p_C$，检验

$$
H_0:R\ge R_0
\quad\text{对}\quad
H_A:R<R_0,
$$

$R_0>1$；若不能拒绝 $H_0$，则认为疫苗不安全。

**环境健康监测。** 暴露社区与对照社区的出生缺陷概率 $p_A,p_B$，相对危险度 $R=p_A/p_B$，同样检验 $H_0:R\ge R_0$ 对 $R<R_0$。

三个问题的共同点：两个概率都很小，正态近似不可靠；事件数可以用泊松分布近似。设两组样本量 $n_A,n_B$，事件数 $S_A,S_B$ 近似泊松，均值 $\lambda_A=n_Ap_A$、$\lambda_B=n_Bp_B$。给定总事件数 $S_A+S_B=m$，

$$
S_A\mid m\sim B(m,\pi),
\qquad
\pi=\frac{\lambda_A}{\lambda_A+\lambda_B}.
$$

平衡设计 $n_A=n_B$ 时，

$$
\pi=\frac{p_A}{p_A+p_B}.
$$

于是：

- 疫苗效力：$p_A=p_V,p_B=p_C$，$\pi=(1-V_E)/(2-V_E)$，$\pi_0=(1-V_0)/(2-V_0)$；
- 安全性：$\pi=R/(R+1)$，$\pi_0=R_0/(R_0+1)$；
- 环境监测：同样 $\pi=R/(R+1)$。

三个问题都化成

$$
H_0:\pi\ge\pi_0
\quad\text{对}\quad
H_A:\pi<\pi_0,
$$

即 16.1 节的单样本二项问题。**这是本章最实用的一句总结：两样本小概率比较，条件化之后就是单样本。**

### 16.7.2 Pfizer 数据的精确区间

用 R 的 `binom.test` 对 $8/170$ 求精确 95% 区间，再变换回 $V_E$（实跑）：

- $\hat V_E=0.9506$；
- $\pi$ 的精确 95% 区间 $(0.0205,0.0906)$；
- 诱导的 $V_E$ 区间 $(0.9004,0.9790)$；
- 单侧精确 $P(V_E\le0)=1.03\times10^{-38}$。

这个区间与 Pfizer 报告的量级一致，但它假设两组等样本量、事件独立、随访完整；实际试验的期中分析还要处理暂停入组、事件判定延迟等问题。区间是教学复算，不是对原试验的重新分析。

### 16.7.3 事件驱动的三阶段设计（教学构造）

把上述条件二项结构用于监查：每当累计事件数达到 $m_1,m_2,m_3$ 时分析一次。原书建议可以直接借用表 16.1 的方案，把 $m_k$ 解释为事件数；但方案 6 的 $p_0=0.1$ 不适用于疫苗效力检验的 $\pi_0=0.5$（$V_0=0$）。因此需要一个按 $\pi_0=0.5$ 校准的精确设计。

**教学构造，非原书数据**：取 $m=(15,10,10)$（共 35 例事件）、三次分析、单侧 $\alpha=0.05$，用累积误差消耗 $\phi=(0.005,0.02,0.05)$ 在 $\pi_0=0.5$ 下求下边界，得到

$$
(a_1,a_2,a_3)=(2,6,12).
$$

规则：累计疫苗组病例数 $S_{Ak}\le a_k$ 时拒绝 $H_0$（疫苗有效）。精确运行特性：

- 真实I 类 $0.0470$（低于 $0.05$，离散性造成保守）；
- $V_E=0.3$ 时功效 $0.263$，平均事件数 $8.32$；
- $V_E=0.5$ 时功效 $0.629$，平均事件数 $18.85$；
- $V_E=0.7$ 时功效 $0.958$，平均事件数 $23.99$；
- $V_E=0.9$ 时功效 $1.000$，平均事件数 $16.55$。

$V_E=0.9$ 时平均事件数反而比 $V_E=0.7$ 少，因为效果太强，早期就停止了。这正是事件驱动设计的卖点：**事件少时早停，事件多时也只等到 35 例。**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 16.4　事件驱动疫苗设计的功效曲线</p>
    <p class="viz-sub">35 例事件、三次分析、下边界 $(2,6,12)$；横轴为真实疫苗效力 $V_E$，纵轴为拒绝 $H_0:V_E\le0$ 的概率。教学构造，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f164-ve">真实疫苗效力 <span class="math">V_E</span> <output id="f164-ve-out">0.50</output></label>
        <input type="range" id="f164-ve" min="0" max="0.95" step="0.01" value="0.50">
      </div>
    </div>
    <div id="f164"></div>
    <div class="viz-readout" id="f164-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f164");
    var slider = document.getElementById("f164-ve");
    var out = document.getElementById("f164-ve-out");
    var ro = document.getElementById("f164-readout");
    if (!host || !window.Sequential || !slider) return;
    var S = window.Sequential;
    var m = [15, 10, 10], a = [2, 6, 12], n = [15, 25, 35];

    function pmf(mk, p) {
      var arr = [], c = Math.pow(1 - p, mk);
      for (var y = 0; y <= mk; y++) {
        arr.push(c);
        c = c * (p / (1 - p)) * (mk - y) / (y + 1);
      }
      return arr;
    }
    function oc(ve) {
      var p = (1 - ve) / (2 - ve);
      var tab = pmf(m[0], p), C = tab.slice();
      var pw = 0, asn = 0, y;
      for (y = 0; y <= a[0]; y++) pw += C[y];
      asn += 15 * pw;
      for (var k = 1; k < 3; k++) {
        var lo = a[k - 1] + 1;
        var tabk = pmf(m[k], p);
        var cy = new Array(n[k] + 1).fill(0);
        for (y = 0; y <= n[k]; y++) {
          var jlo = Math.max(lo, y - m[k]), jhi = Math.min(n[k - 1], y);
          for (var j = jlo; j <= jhi; j++) {
            if (j >= 0 && j < C.length) cy[y] += C[j] * tabk[y - j];
          }
        }
        C = cy;
        var pk = 0;
        for (y = 0; y <= a[k]; y++) pk += C[y];
        pw += pk; asn += n[k] * pk;
      }
      return { p: p, power: pw, asn: asn };
    }

    function draw() {
      var ve = +slider.value;
      out.textContent = ve.toFixed(2);
      var pts = [];
      for (var v = 0; v <= 0.96; v += 0.02) {
        var o = oc(v);
        pts.push([v, o.power]);
      }
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 20, right: 26, bottom: 48, left: 58 },
        xDomain: [0, 1], yDomain: [0, 1],
        xLabel: "真实疫苗效力 V_E", yLabel: "功效"
      });
      chart.setScales([0, 1], [0, 1]).axes();
      chart.hline(0.05, { color: "var(--line-strong)", dash: "4 4", label: "α = 0.05" });
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      var o = oc(ve);
      chart.vline(ve, { color: "var(--series-2)", dash: "4 4" });
      chart.dots([[ve, o.power]], { color: "var(--series-2)", r: 4.5 });
      chart.label(ve, o.power, o.power.toFixed(3), { dx: 6, dy: -6 });
      ro.innerHTML = "$V_E=" + ve.toFixed(2) + "$：$\\pi=" + o.p.toFixed(3) +
        "$，功效 $" + o.power.toFixed(3) + "$，平均事件数 $" + o.asn.toFixed(1) +
        "$。$V_E=0$ 时功效 $0.047$，即精确I 类错误。";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：曲线在 $V_E=0$ 处的高度就是I 类错误 $0.047$，不是 $0$。功效曲线从 $V_E\approx0.15$ 开始明显上升，到 $0.7$ 已接近 $0.96$。把滑杆拉到 $0.9$，平均事件数会下降到约 $16.6$，因为绝大多数路径在第一、二次分析就越过了下边界。

### 16.7.4 事件驱动与日历驱动的区别

「基于事件」的试验在观察到规定数目的事件后做期中分析。操作上，这影响监查委员会会议、数据清理与揭盲的安排。它与生存试验按事件数做期中分析类似（第 4.5 节、第 17 章）。若预计实际事件数会偏离目标，应改用误差消耗设计，把「信息」定义为实际观测到的事件数，而不是日历时间。

---

## 16.8 与生存分析的联系

本章比较的是「固定时间界限内失败或应答的比例」。如果实际失败时间或应答时间可得，通常更合适的是把它当作含删失的生存数据：用 Kaplan–Meier 估计失败/应答概率，按事件数做序贯监查。

原书把这一话题留到第 17.7 节。这里只强调区别：

- **固定时间点比例**：每个人只贡献一个 0/1，信息量 $n/[p(1-p)]$，二项精确计算可用。
- **生存数据**：每个人贡献一个时间与删失指示，信息量约为事件数/4（对数秩），需要 Cox 模型或 KM 估计；二项精确方法不再直接适用。

如果随访完整、时间界限明确，二元方法更简单、更精确；如果随访长度不一、有删失，二元化会浪费信息，甚至引入偏倚。

---

## 案例：Ille-et-Vilaine 的三阶段监查

**背景（原书数据 + 假想期中）**：六层病例对照研究，第三次分析是 Breslow & Day 的原始数据；前两次是原书设定的假想累计值。研究计划做三次分析，用比值比 $\psi$ 概括暴露效应，母检验分别取 Pocock 与 OBF。

**第一次分析**（$k=1$）：

- Mantel–Haenszel：$\hat\theta_1=1.60$，$\sqrt{V_1}=0.336$，$\hat\psi_1=4.93$；
- Pocock 90% RCI $(2.5,9.6)$；OBF $(1.8,13.4)$。

两类区间都不含 1。若按「区间排除 1 就停止」的规则，第一次分析就可以得出暴露效应。但 DMC 还要看：

- 第一次分析只有部分病例与对照，层内样本量小，Mantel–Haenszel 的渐近方差是否可靠？
- 暴露测量是否有时间趋势？早入组者与晚入组者是否可比？
- 若现在停止，后续的剂量—反应与混杂分析是否还有足够数据？

**第二次分析**（$k=2$）：$\hat\theta_2=1.58$，$\sqrt{V_2}=0.227$，$\hat\psi_2=4.85$；Pocock $(3.1,7.6)$，OBF $(3.0,7.8)$。区间进一步收窄，结论更稳。

**第三次分析**（$k=3$）：$\hat\theta_3=1.64$，$\sqrt{V_3}=0.189$，$\hat\psi_3=5.16$；Pocock $(3.5,7.5)$，OBF $(3.7,7.1)$。

**与 logistic 回归的交叉核对**：用同一批累计数据拟合 `exposed ~ case + stratum`，三次的 $\log\hat\psi$ 为 $1.617,1.597,1.670$，标准误 $0.335,0.228,0.190$。与 Mantel–Haenszel 几乎完全一致。这说明在本例的常数比值比模型下，两种估计方式给出同一结论；若模型加入连续协变量或交互项，只有 logistic 回归还能继续。

**教学补充（决策视角）**：这个案例的「正确答案」不是「第一次就停」。RCI 排除 1 只说明「若 $\psi=1$，观测到这么极端结果的概率很小」；它不回答「早停带来的偏倚与信息损失是否值得」。第 9–11 章讨论的停止后推断、条件功效与随机截断，在这里都要一起考虑。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 16.1　方差用错在哪里</div>
<p>四阶段、每组 19 人、$p_0=0.6$、Pocock 边界 $2.361$。分别在 $p_A=0.4$ 与 $p_A=0.8$ 处，用正态近似计算功效时应当用哪个方差？若统一用 $p_0(1-p_0)=0.24$，两侧的功效分别被高估还是低估？精确值是多少？</p>
<details><summary>展开答案</summary>
<div><p>$p_A=0.4$ 时 $p_A(1-p_A)=0.24$，与 $p_0$ 相同，用 $0.24$ 没有偏差；正态近似功效 $0.906$，精确 $0.905$。$p_A=0.8$ 时正确方差是 $0.16$，用 $0.24$ 会把标准误算大、把非中心参数算小，从而<b>低估</b>功效；正确近似给出 $0.939$，精确 $0.946$。结论：方差依赖均值时，「用原假设方差算一切」不是保守，而是方向不定。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.2　把 Z 边界换算成 S 边界</div>
<p>对 $m_k=19$、$n_k=19k$、双侧 Pocock 临界值 $2.361$，验证 $(a_1,b_1)=(6,17)$、$(a_4,b_4)=(35,56)$。提示：$Z_k=(S_k-0.6n_k)/\sqrt{0.24n_k}$，边界取整数时要保证「拒绝」对应 $|Z_k|\ge2.361$。</p>
<details><summary>展开答案</summary>
<div><p>$k=1$：$0.6\times19=11.4$，$\sqrt{0.24\times19}=2.135$，$11.4\pm2.361\times2.135$ 给出 $[6.36,16.44]$。拒绝域是 $S_1\le6$ 或 $S_1\ge17$，所以 $a_1=6,b_1=17$。$k=4$：$0.6\times76=45.6$，$\sqrt{0.24\times76}=4.271$，区间 $[35.52,55.68]$，拒绝域 $S_4\le35$ 或 $\ge56$，即 $(35,56)$。注意取整方向：下界向下取整、上界向上取整，才能保证 $Z$ 尺度上的拒绝域不被缩小。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.3　手算两阶段递推</div>
<p>设 $m_1=m_2=5$，单侧边界 $(a_1,b_1)=(1,4)$、$(a_2,b_2)=(3,4)$，$p=0.5$。计算 $C_2(y,0.5)$、$r_1^U,r_1^L,r_2^U,r_2^L$，并求功效与 ASN。</p>
<details><summary>展开答案</summary>
<div><p>$C_1(y)=B_5(y,0.5)=(1,5,10,10,5,1)/32$。$r_1^L=C_1(0)+C_1(1)=6/32$，$r_1^U=C_1(4)+C_1(5)=6/32$；继续域是 $S_1=2,3$。第二阶段从 $j=2,3$ 出发，$C_2(y)=\sum_{j=2}^{3}C_1(j)B_5(y-j)$。逐点算得 $C_2(0..10)$ 后，$r_2^L=\sum_{y=0}^{3}C_2(y)$、$r_2^U=\sum_{y=4}^{10}C_2(y)$（注意 $a_2=3,b_2=4$，中间没有接受域）。总功效 $=r_1^U+r_2^U$；$\operatorname{ASN}=5(r_1^U+r_1^L)+10(1-r_1^U-r_1^L)$。具体数值可用本讲 R 脚本的 <code>oc_binom</code> 核对。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.4　ASN 的公式为什么有最后一项</div>
<p>说明 (16.9) 中 $n_K[1-\sum_{k<K}(r_k^U+r_k^L)]$ 的含义。若把这一项误写成 $n_K(r_K^U+r_K^L)$，在双侧检验中会漏掉什么？用书中例子（$p=0.6$，ASN $74.24$）说明误差的量级。</p>
<details><summary>展开答案</summary>
<div><p>第 $K$ 阶段无论拒绝还是接受都会停止；$1-\sum_{k<K}(r_k^U+r_k^L)$ 是「走到最终分析」的概率，包括最终拒绝与最终接受。若只写 $n_K(r_K^U+r_K^L)$，会漏掉最终接受 $H_0$ 的那部分样本。书中例子 $p=0.6$ 时最终接受的概率约 $1-0.0517=0.9483$（减去早期拒绝），漏掉它会把 ASN 从 $74.24$ 算成接近 $4$ 的量级，完全失真。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.5　分阶段排序下的 P 值</div>
<p>方案 6 第一次分析 $S_1=5$ 越上界。写出单侧上 P 值的表达式，并用二项尾概率与「朴素固定样本 P 值」比较。为什么两者不同？</p>
<details><summary>展开答案</summary>
<div><p>因为 $k^*=1$，上 P 值就是 $\Pr_{p_0}\{S_1\ge5\}=\sum_{y=5}^{15}B_{15}(y,0.1)$。没有更早阶段，所以就是普通二项尾概率。若结果发生在第 3 阶段，例如 $S_3=10$，则上 P 值要加上前两阶段越上界的概率：$\sum_{k=1}^{2}r_k^U(p_0)+\sum_{y=10}^{35}C_3(y,p_0)$。朴素固定样本 P 值只用 $B_{35}(y,0.1)$ 的尾概率，忽略了「本来可能更早停止」的样本空间，因而在序贯设计下不是均匀分布的 P 值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.6　终止 CI 与固定样本 CI</div>
<p>表 16.2 中 $k=2,S=6$ 的固定样本 CI 是 $(0.110,0.420)$，终止 CI 是 $(0.108,0.412)$。为什么两者不同？哪一个是「在所有可能停止规则下」有效的？</p>
<details><summary>展开答案</summary>
<div><p>固定样本 CI 把 $n_2=25,S_2=6$ 当成一次固定样本二项实验的结果，用 Clopper–Pearson 公式；终止 CI 则用分阶段排序，把「第一次分析 $S_1=2$ 继续、第二次分析 $S_2=6$」这条路径的概率算进去。固定样本 CI 在序贯停止规则下覆盖率不足，不是频率学派意义上有效的区间；终止 CI 才是在该序贯设计下有效的。两者数值接近，是因为该路径的概率较大、序贯效应不剧烈。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.7　RCI 为什么只用当前边界</div>
<p>精确 RCI 定义为 $I_k=\{p_0:a_k(p_0)<S_k<b_k(p_0)\}$，而不是 $I_1\cap\cdots\cap I_k$。解释为什么联合覆盖率仍然成立。</p>
<details><summary>展开答案</summary>
<div><p>联合事件「$p_0\in I_k$ 对所有 $k$」等于「对所有 $k$，$a_k(p_0)<S_k<b_k(p_0)$」，也就是「母检验从未拒绝 $p_0$」。母检验在每个 $p_0$ 下的I 类错误至多 $\alpha$，所以这个联合事件的概率至少 $1-\alpha$。若额外取交集，区间会更窄，但覆盖率证明不再对应母检验的接受域；交集不是定义的一部分。第 10 章的正态 RCI 也是同样的逻辑。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.8　两样本规模为什么在 p≈0.73</div>
<p>图 16.2 中原始设计的最大拒绝概率出现在 $p\approx0.27$ 与 $0.73$ 两个对称点，而不是 $0.5$。用合并比例 $\tilde p$、组大小不平衡（7 vs 14）与「两组互换」的对称性解释这个现象。</p>
<details><summary>展开答案</summary>
<div><p>$Z_k$ 的分母用合并比例 $\tilde p_k$，它更接近大组（B 组，14 人）的比例。当 $p$ 偏离 $0.5$ 时，$\tilde p(1-\tilde p)$ 变小、分母变小，$Z_k$ 更容易越过边界；离散格点的排列又可能在某个 $p$ 处凑出最大的越界概率。7 vs 14 的不平衡使 A 组的抽样波动被放大，把最大点推离 $0.5$。把 A、B 两组互换并把 $p$ 换成 $1-p$ 后设计完全不变，所以两个峰关于 $0.5$ 对称：$p\approx0.27$ 与 $0.73$。这不是程序错误，而是复合原假设下「规模取上确界」的必然结果。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.9　修正最终临界值</div>
<p>把 $Z_3$ 的临界值从 $2.004$ 提到 $2.036$，精确规模从 $0.0536$ 降到 $0.0499$，但 $(0.4,0.1)$ 处功效从 $0.797$ 降到 $0.792$。为什么只有六个接受域条目改变，功效却全面下降？</p>
<details><summary>展开答案</summary>
<div><p>最终接受域是 $|Z_3|<2.036$ 与 $|Z_3|<2.004$ 两个整数格点集合的差集；只有边界附近的六个 $(S_{A3},S_{B3})$ 对发生改变。但这六个格点位于接受/拒绝的临界带，正是功效对边界最敏感的位置；每个格点的概率虽小，乘以「走到最终分析」的路径概率后仍足以让功效下降约 $0.005$。规模下降与功效下降是同一枚硬币的两面。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.10　滋扰参数与保守性</div>
<p>为什么两样本精确检验的规模可能出现在一个「临床上不太可能」的公共 $p$ 上？若把 $p$ 的范围限制在 $[0.2,0.6]$，规模会怎样变化？这种做法的代价是什么？</p>
<details><summary>展开答案</summary>
<div><p>规模是 $\sup_{p_A=p_B}\pi(p_A,p_B)$，上确界遍历整个 $[0,1]$。离散格点在某个 $p$ 处可能恰好让越界概率最大，而这个 $p$ 未必是临床可信值。限制范围后，上确界只在 $[0.2,0.6]$ 上取，规模通常下降、更接近 $\alpha$，功效相应略升。代价是结论只在这个范围内有I 类错误保证；若真实 $p$ 在范围外，错误率可能超过 $\alpha$。监管上通常不接受未经论证的范围限制。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.11　非中心超几何的手算</div>
<p>设 $m_A=m_B=2$，观测到 $s=2$ 个总成功，$S_A=2$。在 $\psi=1$ 与 $\psi=3$ 下分别计算 $h(2\mid2,2,2,\psi)$，并说明条件检验如何消去 $p_A,p_B$。</p>
<details><summary>展开答案</summary>
<div><p>$\ell=0,u=2$。$\psi=1$ 时 $h(2)=1/\binom{4}{2}=1/6$。$\psi=3$ 时分子 $\binom{2}{2}\binom{2}{0}3^2=9$；分母 $i=0$: $1\cdot1\cdot1=1$；$i=1$: $2\cdot2\cdot3=12$；$i=2$: $1\cdot1\cdot9=9$；合计 $22$。所以 $h(2)=9/22\approx0.409$。条件分布只依赖 $\psi$，因为给定总成功数后，$p_A,p_B$ 的公共尺度被消去，剩下的是「成功如何在两组间分配」的比值比。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.12　Mantel–Haenszel 的两层手算</div>
<p>两层数据：第 1 层 $S_A=8,n_A=10,S_B=4,n_B=10$；第 2 层 $S_A=2,n_A=10,S_B=6,n_B=10$。计算 $\hat\psi$ 与 $\hat\theta$，并说明为什么不能把两层直接合并成一个 $2\times2$ 表。</p>
<details><summary>展开答案</summary>
<div><p>第 1 层 $R=8\times6/20=2.4$，$U=4\times2/20=0.4$；第 2 层 $R=2\times4/20=0.4$，$U=6\times8/20=2.4$。合计 $R_+=2.8,U_+=2.8$，$\hat\psi=1$，$\hat\theta=0$。若不分层直接合并：A 组 $10/20$，B 组 $10/20$，粗比值比也是 1。这个例子两层方向相反、恰好抵消；若层内样本量或基线风险不同，粗合并会产生 Simpson 悖论。分层估计的意义就在于先层内比较、再加权合并。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.13　配对化为二项</div>
<p>某配对病例对照研究观察到 $d_1=8$ 对「病例暴露、对照未暴露」，$d_2=2$ 对「病例未暴露、对照暴露」。估计 $\psi$，并在 $\psi=1$ 下计算单侧精确 P 值。</p>
<details><summary>展开答案</summary>
<div><p>$\hat\psi=d_1/d_2=8/2=4$。在 $\psi=1$ 下 $p=1/2$，$d_1\mid d=10\sim B(10,0.5)$。单侧 $P=\Pr(D_1\ge8)=[45+10+1]/1024=56/1024\approx0.0547$。若用双侧，取较小尾的两倍，约 $0.109$。这说明 10 对不一致的样本量还不足以在 $5\%$ 水平上稳健地拒绝；配对设计的信息量取决于不一致对数，而不是总对数。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.14　疫苗设计的边界与功效</div>
<p>对 35 例事件、三次分析、下边界 $(2,6,12)$ 的设计：若真实 $V_E=0.5$，$\pi$ 是多少？为什么第一次分析只要 $S_{A1}\le2$ 就停止？若把第一次边界改成 $1$，I 类错误与功效会怎样变化？</p>
<details><summary>展开答案</summary>
<div><p>$V_E=0.5$ 时 $\pi=(1-0.5)/(2-0.5)=1/3$。第一次分析共 15 例事件，若疫苗组只有 0、1 或 2 例，在 $\pi=0.5$ 下概率约 $0.0037$，是极强信号，所以允许早停。把 $a_1$ 改成 $1$ 会把第一次分析的拒绝域缩小（只允许 0 或 1 例），I 类错误下降、但 $V_E=0.5$ 时的早停概率下降，整体功效略降；由于离散性，实际I 类可能从 $0.047$ 降到约 $0.02$，保守性加重。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 伯努利分布 | Bernoulli distribution | $B(p)$，取值 0/1 |
| 二项概率 | binomial probability | $B_m(y,p)$ |
| 成功数 | number of successes | $S_k$ |
| 累积样本量 | cumulative sample size | $n_k$ |
| 精确检验 | exact test | 直接算离散分布，不用正态近似 |
| 名义显著性水平 | nominal significance level | 设计时声称的 $\alpha$ |
| 实际I 类错误 | actual Type I error | 按整数边界算出的 $\pi(p_0)$ |
| 检验规模 | size of a test | 复合原假设下的最大I 类错误 |
| 功效函数 | power function | $\pi(p)$ 或 $\pi(p_A,p_B)$ |
| 平均样本量 | average sample number (ASN) | 期望停止时的样本量 |
| 继续域 | continuation region | $\mathcal C_k$ |
| 接受域 | acceptance region | $\mathcal A_{0k}$ |
| 拒绝域 | rejection region | $\mathcal A_{Ak}$ |
| 分阶段排序 | stage-wise ordering | 排序 A，用于终止后推断 |
| 终止置信区间 | terminal confidence interval | 停止时构造的 CI |
| 固定样本置信区间 | fixed-sample CI | 忽略序贯设计，覆盖率不足 |
| 重复置信区间 | repeated confidence intervals (RCI) | 联合覆盖 $1-\alpha$ |
| 误差消耗 | error spending | 按 $\pi_k$ 或 $\phi_k$ 分配错误 |
| 累积错误概率 | cumulative error probability | $\phi_k$ |
| 未消耗错误结转 | carry-forward of unspent error | 降低离散保守性 |
| 非中心超几何分布 | noncentral hypergeometric distribution | 条件比值比检验的核心 |
| 辅助统计量 | ancillary statistic | 总成功数 $S$ |
| 条件检验 | conditional test | 给定 $S$ 后检验 $\psi$ |
| 比值比 | odds ratio | $\psi$ |
| 分层 $2\times2$ 表 | stratified two-by-two tables | 每层一个 $2\times2$ 表 |
| Mantel–Haenszel 估计 | Mantel–Haenszel estimator | 分层公共比值比估计 |
| McNemar 估计 | McNemar estimator | 配对情形的 $d_1/d_2$ |
| 不一致对 | discordant pair | 病例与对照暴露状态不同 |
| 滋扰参数 | nuisance parameter | 不检验但影响分布的参数 |
| 事件驱动 | event-based | 按事件数而非日历时间分析 |
| 疫苗效力 | vaccine efficacy | $V_E=1-p_V/p_C$ |
| 相对危险度 | relative risk | $R=p_V/p_C$ |

## 易错点

- **把精确I 类错误当成一定不超过 $\alpha$。** 整数边界只能取离散值，实际错误率可能略高于名义值（方案 6 是 $0.063$）。若必须不超过，需要额外收紧边界。
- **ASN 漏掉最终接受。** (16.9) 的最后一项是「走到第 $K$ 阶段」的全部概率，不只是最终拒绝。
- **把 $Z$ 边界直接四舍五入成 $S$ 边界。** 下界要向下取整、上界要向上取整，否则拒绝域被缩小，错误率与设计不符。
- **用固定样本 CI 报告序贯试验。** 覆盖率不足；应使用终止 CI 或 RCI，并说明是哪一种。
- **把终止 CI 当成 RCI。** 终止 CI 只在停止时有效；RCI 在每个阶段都有联合覆盖保证。
- **以为 RCI 是前几个区间的交集。** 定义只用当前阶段的边界；联合覆盖来自母检验「从未拒绝」。
- **在 $p_A$ 处用 $p_0$ 的方差算功效。** 二元数据的方差依赖均值，用错方差会让功效高估或低估。
- **把两样本精确检验的规模当成 $p=0.5$ 处的值。** 规模是 $p_A=p_B$ 上的上确界，可能出现在别的 $p$。
- **忽略组大小不平衡。** 7 vs 14 时两个方向的功效不同；合并比例 $\tilde p$ 偏向大组。
- **把 Mantel–Haenszel 的 $\mathcal I_k$ 当成 Fisher 信息量。** 它只是「这种估计方式的有效信息」，因为 MH 不是完全有效估计。
- **在层数增长的设计中直接套固定层渐近。** 需要满足 (a)(b)(c) 之一，否则典范分布只是近似。
- **把配对研究的总对数当信息量。** 信息来自不一致对 $d_1+d_2$，一致对不贡献。
- **把条件检验的 $S$ 当成固定。** $S$ 是随机的；多阶段边界依赖 $S_1,\ldots,S_k$，功效要对 $S$ 的分布再积分。
- **在疫苗试验中把 $\pi$ 当成 $V_E$。** 两者是单调变换，但数值不同；$V_E=0$ 对应 $\pi=0.5$，$V_E=1$ 对应 $\pi=0$。
- **把事件驱动的期中分析按日历时间安排。** 事件数未达到就分析，信息量不足；应按实际事件数触发。
- **把二元化当作生存数据的替代。** 有删失时二元化会浪费信息并引入偏倚；应使用生存方法。
- **把 logistic 回归的 RCI 当成与 MH 必然不同。** 在常数比值比模型下两者几乎一致；差异来自估计效率与协变量设定。
- **在样本量很小的层里用渐近方差。** RBG 方差需要层内单元格足够大；小层要用精确条件方法或模拟。

## 原书与译本问题记录

1. **译本页首元信息（PDF 322）**：标「原书第 322–346 页」是 PDF 物理页；印刷页应为 297–321。全书偏移 $+25$ 已记入页码表。
2. **表 16.2 第 1 阶段 $S_k=10$ 的固定样本 CI（印刷页 302）**：下界印成 $0.023$；按公式与相邻行应为 $0.423$。终止 CI 列印的是 $(0.423,0.858)$，可反证固定样本列的下界是排版错误。讲义按 $0.423$ 理解，并保留原样记录。
3. **表 16.9 标题（印刷页 318）**：写「比值比 $\psi$ 在六层间恒定」，但 Leisure World 是「每个匹配集一层」，层数远多于六；「六层」疑从表 16.7 复制未改。讲义按「各匹配集共享同一 $\psi$」理解。
4. **表 16.1 方案 7 的功效（印刷页 300）**：原书印成「0.907)」，多一个右括号；数值本身为 $0.907$。
5. **§16.2.2 中文（印刷页 309）**：把 $(T,Z_T)$ 排成 $(T,\tilde Z_T)$，并在句中夹入英文「or if $k^*=K$」。$\tilde Z_T$ 是 OCR/排版噪声，应读作 $Z_T$；英文残留应读作「或 $k^*=K$」。
6. **§16.4 层索引（印刷页 315）**：英文与中文都写「若第 $k$ 层尚未有观测值且 $N_{jk}=0$」，层索引应为 $j$ 而不是 $k$；这是原书笔误，不影响公式。
7. **§16.1.3 中文（印刷页 301）**：出现「若 $p_{v_f}$ $S_k=n_k$」的乱码，英文为「if $S_k=n_k$」；讲义按英文理解。

## 复现记录

R 脚本 `code/chapter-16.R`，R 4.6.0，base R，实际运行约 $4.8$ 秒。主要输出：

- 四阶段例子：$\pi(0.4)=0.9049$、$\pi(0.6)=0.0517$、$\pi(0.8)=0.9458$；ASN $43.97/74.24/42.36$。
- 表 16.1 八个方案：I 类 $0.0519/0.0527/0.0553/0.0482/0.0460/0.0626/0.0568/0.0493$，功效 $0.9223/0.9204/0.9095/0.8936/0.9128/0.9291/0.9068/0.8868$；与书中三位小数一致。
- 精确 RCI（方案 6）：$k=1,S=0$ 为 $(0.001,0.239)$；$k=1,S=1$ 为 $(0.002,0.342)$；$k=2,S=(2,6)$ 为 $(0.092,0.458)$；$k=3,S=(2,4,10)$ 为 $(0.150,0.458)$。
- 终止 CI：$k=1,S=1$ 为 $(0.003,0.279)$；$k=1,S=5$ 为 $(0.142,0.577)$；$k=2,S=6$ 为 $(0.108,0.412)$；$k=3,S=10$ 为 $(0.108,0.369)$；$k=3,S=4$ 为 $(0.057,0.286)$。与表 16.2–16.3 一致。
- 两样本例子：$Z$ 临界值 $3.471/2.454/2.004$；功效 $0.7970/0.7435$，EN $53.30/56.86$；精确规模 $0.0536$（在 $p=0.730$）；修正最终临界值 $2.036$ 后规模 $0.0499$，功效 $0.792/0.734$。
- 表 16.4 抽查：第 1 阶段 $S_{A1}=0,1,2,3$ 对应 $S_{B1}\le11,12,13,14$；第 2 阶段 $S_{A2}=0,1,8,9$ 对应 $S_{B2}\le9$、$\le12$、$6$–$25$、$8$–$26$。
- Ille-et-Vilaine：$\hat\theta=1.60/1.58/1.64$，$\sqrt V=0.336/0.227/0.189$，$\hat\psi=4.93/4.85/5.16$；Pocock RCI 与 OBF RCI 逐格与表 16.7 一致。Logistic 回归：$1.617/1.597/1.670$，标准误 $0.335/0.228/0.190$。
- Leisure World：$\hat\theta=2.28/2.07/2.14$，$\sqrt V=0.831/0.538/0.463$，$\hat\psi=9.75/7.90/8.46$；与表 16.9 基本一致，舍入差 $\le0.1$。
- 疫苗：$\hat V_E=0.9506$；$\pi$ 的精确 95% CI $(0.0205,0.0906)$；$V_E$ 的诱导 CI $(0.9004,0.9790)$；单侧 $P=1.03\times10^{-38}$。教学构造设计：下边界 $(2,6,12)$，I 类 $0.0470$；$V_E=0.3/0.5/0.7/0.9$ 时功效 $0.263/0.629/0.958/1.000$，平均事件数 $8.32/18.85/23.99/16.55$。

**未做**：表 16.1 全部八个方案的 ASN 与 Fleming 原表逐格核对（只核了I 类与功效）；表 16.2–16.3 全表复算（只抽查十行）；两样本精确 RCI 的完整数值表；条件比值比多阶段边界的完整实现；Leisure World 的精确条件检验。讲义中凡标「书」的数值均取自原书表格或正文。

## 复习清单

- [ ] 能说出正态近似用于二元数据的两个问题，并各举一个数值例子。
- [ ] 能写出双侧与单侧精确检验的决策规则 (16.2)、(16.3)。
- [ ] 能解释为什么 $a_K=b_K-1$，以及双侧情形为什么中间要留接受域。
- [ ] 能独立写出 $C_k(y,p)$ 的递推，并说明 $E_k,F_k$ 的作用。
- [ ] 能由 $r_k^L,r_k^U$ 写出功效与 ASN，并解释 ASN 最后一项。
- [ ] 能手算一个两阶段小例子的 $C_2$、功效与 ASN。
- [ ] 能解释为什么精确I 类错误可能高于名义 $\alpha$。
- [ ] 能描述「先近似、再精确核对、再改设计」的工作流。
- [ ] 能写出分阶段排序 A 的三条规则，并用它构造上 P 值。
- [ ] 能解释终止 CI、固定样本 CI、RCI 三者的区别与适用场景。
- [ ] 能用误差消耗构造 $p$ 的精确 RCI，并说明保守性的来源。
- [ ] 能说明「未消耗错误概率结转」如何减轻保守性。
- [ ] 能写出两样本的 $\mathcal C_k,\mathcal A_{0k},\mathcal A_{Ak}$ 与二维递推。
- [ ] 能解释两样本精确规模为什么在 $p_A=p_B$ 的某个值处达到最大。
- [ ] 能说明修正最终临界值为什么会同时降低规模与功效。
- [ ] 能写出非中心超几何分布，并解释条件化如何消去滋扰参数。
- [ ] 能说明多阶段比值比检验的边界为什么依赖 $S_1,\ldots,S_k$。
- [ ] 能写出 Mantel–Haenszel 估计与 RBG 方差，并说明 $\mathcal I_k$ 的含义。
- [ ] 能列出典范联合分布成立的三个条件 (a)(b)(c)。
- [ ] 能把配对病例对照化为 McNemar，再化为单样本二项。
- [ ] 能写出 logistic 回归的 $Z_k$ 并说明它与 MH 的关系。
- [ ] 能把疫苗效力、安全性、环境监测写成条件二项问题，并做 $\pi$ 变换。
- [ ] 能解释事件驱动与日历驱动设计的区别。
- [ ] 能判断什么时候应改用生存分析而不是二元化。

> **下一讲**：[第 17 章　生存数据](17-survival-data.html) —— 从「固定时间点的 0/1」走向「带删失的事件时间」，对数秩、Cox 模型与风险比的重复置信区间。
