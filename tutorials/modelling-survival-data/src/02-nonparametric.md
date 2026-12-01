# 第 2 章　非参数方法

## 学习目标

读完这一讲，你应该能够：

1. 从一组带删失的生存时间手算 Kaplan-Meier 估计，并解释每一步的风险集为什么在变；
2. 用 Greenwood 公式算标准误，构造 $S(t)$ 的置信区间，并说出为什么直接用 $\hat S \pm 1.96\,\mathrm{se}$ 在两端不合适；
3. 区分寿命表估计、Kaplan-Meier 估计和 Nelson-Aalen 估计，说出各自的适用场景；
4. 手算两组 log-rank 检验的 $U_L$、$V_L$、$W_L$，并解释"期望死亡数"是怎么来的；
5. 说明 log-rank、Wilcoxon、Peto-Peto 三种检验的权重差异，以及各自在什么情况下更合适；
6. 做分层 log-rank 检验和趋势检验，并解释为什么要分层。

## 先修检查

- 第 1 讲的删失、风险集、$S(t)$、$H(t)$；
- 二项分布的方差 $np(1-p)$；
- 卡方分布（自由度为 1 时，$\chi^2 = Z^2$）；
- 超几何分布的均值与方差（下面会重新推导，不记得也没关系）。

---

## 2.1 为什么先学非参数方法

分析一组生存数据的第一步，通常是**概括**：画出生存曲线、算中位数、比较几组。这些工作不需要假设生存时间服从任何特定分布，因此称为**非参数方法**或**无分布方法**（distribution-free methods）。

非参数方法的三个用途：

| 用途 | 具体做法 |
|---|---|
| **描述** | 用 KM 曲线展示整组数据的生存经历 |
| **概括** | 中位数、四分位数、特定时点的生存率 |
| **比较** | log-rank 检验比较两组或多组 |

> **作者的观点**：Collett 把非参数方法放在 Cox 模型之前，是因为它们既是独立的分析工具，也是理解后面模型的基础。KM 曲线是检查模型拟合的参照（第 4、7 章），log-rank 检验与 Cox 模型在比例风险下等价（第 3 章 3.14 节）。

---

## 2.2 生存函数的估计

### 2.2.1 没有删失：经验生存函数

先从最简单的情形开始。假设有 $n$ 个观测，**没有删失**。生存函数 $S(t)=\mathrm{P}(T\geqslant t)$ 的自然估计是

$$
\hat S(t) = \frac{\text{生存时间} \geqslant t \text{ 的人数}}{\text{总人数}} \tag{2.1}
$$

等价地，$\hat S(t) = 1 - \hat F(t)$，其中 $\hat F(t)$ 是经验分布函数。

性质：

- 在第一个死亡时间之前 $\hat S = 1$，在最后一个死亡时间之后 $\hat S = 0$；
- 在两个相邻死亡时间之间保持恒定；
- 图形是**阶梯函数**，在每个观测到的死亡时间处下降。

> **例 2.1（肺转移）**：11 名男性患者的生存时间（月）为
> $$11,\ 13,\ 13,\ 13,\ 13,\ 13,\ 14,\ 14,\ 15,\ 15,\ 17$$
> 由 (2.1)，$S(t)$ 在 11、13、14、15、17 个月处的估计分别为 $1.000$、$0.909$、$0.455$、$0.273$、$0.091$。逐个核对：$S(11)=11/11$，$S(13)=10/11$，$S(14)=5/11$，$S(15)=3/11$，$S(17)=1/11$。
>
> **约定提醒**：这里用的是第 1 讲的定义 $S(t)=\mathrm{P}(T\geqslant t)$，它在跳跃点取**跳跃前**的值（左连续）。而 KM 表（如表 2.2）通常报告**跳跃后**的值，即 $\mathrm{P}(T>t)$。两者只在跳跃点处不同，差一个死亡的比例。阅读任何软件输出时，先确认它用的是哪一种约定——本教程的交互图与 R 的 `survfit` 一致，报告跳跃后的值。

**这个简单方法在存在删失时失效**。原因：在 $t$ 之前被删失的人，其信息无法用于计算 $t$ 时刻的 $S(t)$——你不知道他们是死是活。直接把他们从分母去掉会引入偏倚。

### 2.2.2 寿命表估计（life-table / actuarial）

**思路**：把观察期分成若干区间，在每个区间内用"平均风险人数"处理删失。

设有 $m$ 个区间，第 $j$ 个区间从 $t'_{j-1}$ 到 $t'_j$。记：

- $d_j$：区间内死亡人数
- $c_j$：区间内删失人数
- $n_j$：区间开始时存活（处于风险中）的人数

**精算假设**（actuarial assumption）：删失在区间内**均匀发生**。于是区间内的平均风险人数为

$$
n'_j = n_j - c_j/2 \tag{2.2}
$$

区间内的死亡概率估计为 $d_j/n'_j$，生存概率为 $(n'_j-d_j)/n'_j$。存活过前 $j-1$ 个区间的概率是各区间生存概率的乘积：

$$
S^*(t) = \prod_{i=1}^{j-1}\left(\frac{n'_i-d_i}{n'_i}\right),\quad t'_{j-1}\leqslant t<t'_j \tag{2.3}
$$

**特点**：

- 需要指定区间（通常 5–15 个）；
- 估计的形状**对区间选择敏感**，就像直方图对组距敏感；
- **特别适合只知道区间内死亡数、不知道确切死亡时间的情形**（区间删失数据）；
- 有确切时间时也可以用，但会损失信息。

> **例 2.2（骨髓瘤，表 2.1）**：48 名患者，前 5 年每年一个区间，之后 3 年一个区间。
>
> | 区间 | $d_j$ | $c_j$ | $n_j$ | $n'_j$ | $(n'_j-d_j)/n'_j$ | $S^*(t)$ |
> |---|---|---|---|---|---|---|
> | 0– | 16 | 4 | 48 | 46.0 | 0.6522 | 1.0000 |
> | 12– | 10 | 4 | 28 | 26.0 | 0.6154 | 0.6522 |
> | 24– | 1 | 0 | 14 | 14.0 | 0.9286 | 0.4013 |
> | 36– | 3 | 1 | 13 | 12.5 | 0.7600 | 0.3727 |
> | 48– | 2 | 2 | 9 | 8.0 | 0.7500 | 0.2832 |
> | 60– | 4 | 1 | 5 | 4.5 | 0.1111 | 0.2124 |
>
> 第一行 $S^*=1$（区间开始前），第二行起才开始累积乘积。注意 $n_j$ 的递推：$n_{j+1}=n_j-d_j-c_j$。例如 $28=48-16-4$。

### 2.2.3 Kaplan-Meier 估计（乘积极限估计）

**核心思想**：把区间缩到无穷小，每个区间只包含一个死亡时间。

构造方法：

1. 把 $r$ 个**不同的死亡时间**按升序排列：$t_{(1)}<t_{(2)}<\cdots<t_{(r)}$；
2. 在 $t_{(j)}$ 之前一刻仍存活（包括即将死亡的）人数记为 $n_j$；
3. 在 $t_{(j)}$ 死亡的人数记为 $d_j$；
4. 在 $t_{(j)}$ 处，死亡概率估计为 $d_j/n_j$，生存概率为 $(n_j-d_j)/n_j$；
5. 累积相乘：

$$
\hat S(t) = \prod_{j=1}^{k}\left(\frac{n_j-d_j}{n_j}\right),\quad t_{(k)}\leqslant t<t_{(k+1)} \tag{2.4}
$$

约定：$t<t_{(1)}$ 时 $\hat S=1$，且 $t_{(r+1)}=\infty$。

**关于删失的几个细节**：

- **删失不产生跳跃点**。区间只在死亡时间处开始。
- **死亡与删失同时发生时**，计算 $n_j$ 时把删失者算作"在死亡之后删失"——即删失者**算在** $n_j$ 里。这是约定俗成的处理，因为删失者毕竟活到了该时刻。
- **最大观测是删失时**，$t$ 超过该时刻后 $\hat S$ **无定义**（不是 0）。
- **最大观测是死亡时**，$n_r=d_r$，$\hat S$ 在该时刻后为 0。

**与经验生存函数的关系**：如果没有删失，$n_j-d_j=n_{j+1}$，乘积展开后望远镜式相消：

$$
\hat S(t)=\frac{n_2}{n_1}\times\frac{n_3}{n_2}\times\cdots\times\frac{n_{k+1}}{n_k}=\frac{n_{k+1}}{n_1}
$$

这正是 (2.1) 的经验估计。所以 **KM 估计是经验生存函数在删失情形下的推广**。

**与寿命表估计的关系**：KM 是寿命表估计在区间数趋于无穷、区间宽度趋于零时的极限。因此 KM 也叫**乘积极限**（product-limit）估计。

> **例 2.3（IUD，表 2.2）**：18 名女性，9 个事件。
>
> | 时间区间 | $n_j$ | $d_j$ | $(n_j-d_j)/n_j$ | $\hat S(t)$ |
> |---|---|---|---|---|
> | 0– | 18 | 0 | 1.0000 | 1.0000 |
> | 10– | 18 | 1 | 0.9444 | 0.9444 |
> | 19– | 15 | 1 | 0.9333 | 0.8815 |
> | 30– | 13 | 1 | 0.9231 | 0.8137 |
> | 36– | 12 | 1 | 0.9167 | 0.7459 |
> | 59– | 8 | 1 | 0.8750 | 0.6526 |
> | 75– | 7 | 1 | 0.8571 | 0.5594 |
> | 93– | 6 | 1 | 0.8333 | 0.4662 |
> | 97– | 5 | 1 | 0.8000 | 0.3729 |
> | 107 | 3 | 1 | 0.6667 | 0.2486 |
>
> 检查 $n_j$ 的变化：从 18 到 15（10 周死 1，13 周删失 1，18 周删失 1），再到 13（19 周死 1），再到 12（23 周删失 1）……每一步减少的人数是"死亡 + 删失"。到 107 周时只剩 3 人（97 周死 1 后剩 4，104 周删失 1 后剩 3）。

### 交互演示：Kaplan-Meier 的构造过程

下面的交互图让你逐步查看 KM 估计的每个跳跃点。**建议先自己算一遍 IUD 数据的前几个跳跃，再对照图表。**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 2.1　Kaplan-Meier 估计：逐步构造</p>
    <p class="viz-sub">IUD 数据（18 例，9 个事件）。拖动滑块查看每一步；悬停曲线可读取任意时刻的 $S(t)$。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:220px">
        <label for="km-step">显示到第几个事件 <output id="km-step-out">全部</output></label>
        <input type="range" id="km-step" min="1" max="9" step="1" value="9">
      </div>
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn" id="km-toggle-ci">显示 95% 置信带</button>
        <button class="btn" id="km-toggle-censor">显示删失标记</button>
      </div>
    </div>
    <div id="km-viz"></div>
    <div class="viz-readout" id="km-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("km-viz");
    if (!host) return;
    var stepEl = document.getElementById("km-step");
    var stepOut = document.getElementById("km-step-out");
    var readout = document.getElementById("km-readout");
    var showCI = false, showCensor = true;

    var raw = window.SurvData.iud;
    var times = raw.map(function (r) { return r[0]; });
    var status = raw.map(function (r) { return r[1]; });
    var res = window.Surv.km(times, status);
    var evSteps = res.steps.filter(function (s) { return s.d > 0; });
    stepEl.max = evSteps.length;

    function draw() {
      var k = parseInt(stepEl.value, 10);
      stepOut.textContent = k === evSteps.length ? "全部（" + k + "）" : "第 " + k + " 个";
      var cutoff = evSteps[k - 1].t;
      var steps = res.steps.filter(function (s) { return s.t <= cutoff; });
      var pts = steps.map(function (s) { return [s.t, s.S]; });
      // 延长到最后
      pts.push([res.lastT, steps[steps.length - 1].S]);

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 340, margin: { top: 24, right: 24, bottom: 48, left: 58 },
        xDomain: [0, 115], yDomain: [0, 1.02], xTicks: 7, yTicks: 5,
        xLabel: "时间（周）", yLabel: "S(t)",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); },
      });
      c.setScales([0, 115], [0, 1.02]).axes();

      if (showCI) {
        c.band(
          steps.map(function (s) { return [s.t, s.hi]; }),
          steps.map(function (s) { return [s.t, s.lo]; }),
          { color: "var(--series-1)", opacity: 0.15 }
        );
      }
      c.step(pts, { color: "var(--series-1)", width: 2.2 });
      if (showCensor) {
        var cens = res.steps.filter(function (s) { return s.c > 0 && s.t <= cutoff; });
        c.censor(cens.map(function (s) { return [s.t, s.S]; }), { color: "var(--series-1)" });
      }
      // 当前跳跃点高亮
      var cur = evSteps[k - 1];
      c.dots([[cur.t, cur.S]], { color: "var(--series-2)", r: 5 });
      c.vline(cur.t, { color: "var(--series-2)", dash: "3 3" });

      c.hover(pts, function (p) {
        var st = null;
        for (var i = steps.length - 1; i >= 0; i--) {
          if (steps[i].t <= p[0]) { st = steps[i]; break; }
        }
        if (!st) return null;
        return '<div class="tt-row"><span class="tt-key">时间</span><b>' + p[0] + ' 周</b></div>' +
          '<div class="tt-row"><span class="tt-key">S(t)</span><b>' + st.S.toFixed(4) + '</b></div>' +
          '<div class="tt-row"><span class="tt-key">风险集 n</span><b>' + st.n + '</b></div>' +
          '<div class="tt-row"><span class="tt-key">死亡 d</span><b>' + st.d + '</b></div>' +
          '<div class="tt-row"><span class="tt-key">删失 c</span><b>' + st.c + '</b></div>';
      });

      readout.innerHTML =
        '<span><span class="k">当前事件</span>t = <b>' + cur.t + '</b> 周</span>' +
        '<span><span class="k">风险集</span><b>' + cur.n + '</b></span>' +
        '<span><span class="k">死亡数</span><b>' + cur.d + '</b></span>' +
        '<span><span class="k">条件生存概率</span><b>' + ((cur.n - cur.d) / cur.n).toFixed(4) + '</b></span>' +
        '<span><span class="k">累积 S(t)</span><b>' + cur.S.toFixed(4) + '</b></span>' +
        '<span><span class="k">中位数</span><b>' + (res.median === null ? "未达到" : res.median + " 周") + '</b></span>';
    }

    stepEl.addEventListener("input", draw);
    document.getElementById("km-toggle-ci").addEventListener("click", function () {
      showCI = !showCI; this.classList.toggle("on", showCI); draw();
    });
    document.getElementById("km-toggle-censor").addEventListener("click", function () {
      showCensor = !showCensor; this.classList.toggle("on", showCensor); draw();
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

1. **每次跳跃的高度取决于当时的风险集**。同样是死 1 人，在 $n=18$ 时只降 5.6%，在 $n=3$ 时降 33%。这是 KM 最容易被忽视的特征——**后期的跳跃幅度很大，因为风险集很小**。
2. **删失不产生跳跃，但会让后续的跳跃变大**。13、18、23 周的删失把风险集从 18 降到 13，所以 30 周的跳跃比 10 周的跳跃大。
3. **置信带在后段明显变宽**，因为样本量小。

### 2.2.4 Nelson-Aalen 估计

另一种基于事件时间的生存函数估计：

$$
\tilde S(t)=\prod_{j=1}^{k}\exp(-d_j/n_j) \tag{2.5}
$$

**来源**：由累积风险的 Nelson-Aalen 估计 $\tilde H(t)=\sum d_j/n_j$ 得到，$\tilde S = e^{-\tilde H}$。

**与 KM 的关系**：利用 $e^{-x}\approx 1-x$（当 $x$ 小时），

$$
\exp(-d_j/n_j)\approx 1-\frac{d_j}{n_j}=\frac{n_j-d_j}{n_j}
$$

所以当 $d_j/n_j$ 很小时（即除最长的几个生存时间外），Nelson-Aalen 与 KM 非常接近。

**性质**：

- 由于 $e^{-x}\geqslant 1-x$ 对一切 $x$ 成立，**Nelson-Aalen 估计总是不小于 KM 估计**；
- 小样本下 Nelson-Aalen 的表现有时更好；
- KM 是经验生存函数的推广，有更直观的解释，因此更常用。

> **例 2.4（IUD）**：表 2.3 给出 Nelson-Aalen 估计。与 KM 的最大差异不足 0.04，而标准误本身就有 0.05 左右，所以这点差异没有实际重要性。

---

## 2.3 标准误与置信区间

估计值必须配精度才有意义。生存函数估计的标准误定义为其估计方差的平方根。

### 2.3.1 Greenwood 公式

推导思路（原书 2.2.1 节，首次阅读可跳过细节，但要记住结论）：

1. $\hat S(t)=\prod_{j=1}^k \hat p_j$，其中 $\hat p_j=(n_j-d_j)/n_j$；
2. 取对数：$\log\hat S=\sum\log\hat p_j$；
3. 各区间独立，方差可加：$\mathrm{var}(\log\hat S)=\sum\mathrm{var}(\log\hat p_j)$；
4. $n_j-d_j$ 服从二项分布，$\mathrm{var}(\hat p_j)=p_j(1-p_j)/n_j$；
5. 用 delta 方法（泰勒展开）：$\mathrm{var}(\log\hat p_j)\approx \mathrm{var}(\hat p_j)/\hat p_j^2 = d_j/\{n_j(n_j-d_j)\}$；
6. 再次用 delta 方法从 $\log\hat S$ 回到 $\hat S$：

$$
\mathrm{var}\{\hat S(t)\}\approx [\hat S(t)]^2\sum_{j=1}^{k}\frac{d_j}{n_j(n_j-d_j)} \tag{2.11}
$$

**Greenwood 公式**：

$$
\mathrm{se}\{\hat S(t)\}\approx \hat S(t)\left\{\sum_{j=1}^{k}\frac{d_j}{n_j(n_j-d_j)}\right\}^{1/2} \tag{2.12}
$$

> **没有删失时**，Greenwood 退化为二项分布的标准误 $\hat S(1-\hat S)/n_1$。这是一个有用的检查：如果你的软件在没有删失时给出的标准误不是这个，说明设置有问题。

### 2.3.2 置信区间

**最简单的做法**（对称区间）：

$$
\hat S(t)\pm z_{\alpha/2}\,\mathrm{se}\{\hat S(t)\}
$$

问题：当 $\hat S$ 接近 0 或 1 时，区间可能超出 $[0,1]$。实用处理是把超出的界限截断到 0 或 1。

**更好的做法**：先变换到无界空间，求区间，再反变换。常用两种变换：

| 变换 | 形式 | 特点 |
|---|---|---|
| **log-log** | $\log\{-\log \hat S(t)\}$ | 保证区间在 $[0,1]$ 内；小样本表现好 |
| **logit** | $\log[\hat S/(1-\hat S)]$ | 保证在 $[0,1]$ 内；对称性更好 |

log-log 变换的方差由 delta 方法得到：

$$
\mathrm{var}[\log\{-\log\hat S(t)\}]\approx \frac{1}{\{\log\hat S(t)\}^2}\sum\frac{d_j}{n_j(n_j-d_j)}
$$

置信区间为

$$
\hat S(t)^{\exp[\pm z_{\alpha/2}\,\mathrm{se}\{\log(-\log\hat S(t))\}]}
$$

> **教学补充**：R 的 `survfit` 默认给出 log-log 区间（`conf.type="log-log"`），SAS 的 `PROC LIFETEST` 默认给出 log-log 或 logit 区间。本教程的交互图也使用 log-log 区间。

**Peto 的替代标准误**：

$$
\mathrm{se}\{\hat S(t)\}=\frac{\hat S(t)\sqrt{1-\hat S(t)}}{\sqrt{n_k}}
$$

这是**保守**的（往往偏大），一般不推荐，除非 Greenwood 在极端处明显低估方差。

> **例 2.5（IUD，表 2.4）**：$\hat S(30)=0.8137$，$\mathrm{se}=0.0978$，原书给出的 95% CI 为 $(0.622, 1.000)$。这正是**对称区间** $\hat S\pm1.96\,\mathrm{se}$ 再截断的结果：$0.8137-1.96\times0.0978=0.622$，上界 $1.005$ 被截到 1。在 19 周处 $\hat S=0.8815$，$\mathrm{se}=0.0790$，区间 $(0.727,1.000)$——同样是对称区间。
>
> **与 R 的差别**：R 的 `survfit` 默认用 log-log 变换，在 30 周处给 $(0.643, 1.000)$。两者下界差 0.02，在样本量不大时这种差别很常见。**读表时先确认用的是哪种区间**，不要拿原书表 2.4 的数字去核对 R 的默认输出。
>
> **另一个容易错位的地方**：标准误随事件时间递增，0.0790 属于 19 周而不是 30 周。

### 交互演示：Greenwood 标准误

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 2.2　标准误与置信带</p>
    <p class="viz-sub">切换数据集，观察 Greenwood 标准误如何随风险集缩小而增大。悬停可读取每个事件时刻的 n、d、S、se。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="se-dataset">数据集</label>
        <select id="se-dataset">
          <option value="iud">IUD（18 例）</option>
          <option value="myeloma">骨髓瘤（48 例）</option>
        </select>
      </div>
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn on" data-ci="loglog">log-log 区间</button>
        <button class="btn" data-ci="plain">对称区间</button>
      </div>
    </div>
    <div id="se-viz"></div>
    <div class="viz-readout" id="se-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("se-viz");
    if (!host) return;
    var sel = document.getElementById("se-dataset");
    var readout = document.getElementById("se-readout");
    var ciType = "loglog";
    var cache = {};

    function getData(key) {
      if (cache[key]) return cache[key];
      var times, status, label, xmax;
      if (key === "iud") {
        var raw = window.SurvData.iud;
        times = raw.map(function (r) { return r[0]; });
        status = raw.map(function (r) { return r[1]; });
        label = "时间（周）"; xmax = 115;
      } else {
        var m = window.SurvData.myeloma;
        times = m.map(function (r) { return r.time; });
        status = m.map(function (r) { return r.status; });
        label = "时间（月）"; xmax = 100;
      }
      var res = window.Surv.km(times, status);
      // 对称区间
      var z = 1.96;
      res.steps.forEach(function (s) {
        s.loPlain = Math.max(0, s.S - z * s.se);
        s.hiPlain = Math.min(1, s.S + z * s.se);
      });
      cache[key] = { res: res, label: label, xmax: xmax };
      return cache[key];
    }

    function draw() {
      var d = getData(sel.value);
      var res = d.res;
      var steps = res.steps;
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 350, margin: { top: 24, right: 24, bottom: 48, left: 58 },
        xDomain: [0, d.xmax], yDomain: [0, 1.02], xTicks: 7, yTicks: 5,
        xLabel: d.label, yLabel: "S(t)",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); },
      });
      c.setScales([0, d.xmax], [0, 1.02]).axes();

      var pts = steps.map(function (s) { return [s.t, s.S]; });
      pts.push([res.lastT, steps[steps.length - 1].S]);

      var lo = steps.map(function (s) { return [s.t, ciType === "loglog" ? s.lo : s.loPlain]; });
      var hi = steps.map(function (s) { return [s.t, ciType === "loglog" ? s.hi : s.hiPlain]; });
      c.band(hi, lo, { color: "var(--series-1)", opacity: 0.14 });
      c.step(pts, { color: "var(--series-1)", width: 2.2 });
      c.censor(steps.filter(function (s) { return s.c > 0; }).map(function (s) { return [s.t, s.S]; }));

      c.hover(pts, function (p) {
        var st = null;
        for (var i = steps.length - 1; i >= 0; i--) if (steps[i].t <= p[0]) { st = steps[i]; break; }
        if (!st) return null;
        var loV = ciType === "loglog" ? st.lo : st.loPlain;
        var hiV = ciType === "loglog" ? st.hi : st.hiPlain;
        return '<div class="tt-row"><span class="tt-key">t</span><b>' + p[0] + '</b></div>' +
          '<div class="tt-row"><span class="tt-key">n</span><b>' + st.n + '</b></div>' +
          '<div class="tt-row"><span class="tt-key">S(t)</span><b>' + st.S.toFixed(4) + '</b></div>' +
          '<div class="tt-row"><span class="tt-key">se</span><b>' + st.se.toFixed(4) + '</b></div>' +
          '<div class="tt-row"><span class="tt-key">95% CI</span><b>(' + loV.toFixed(3) + ', ' + hiV.toFixed(3) + ')</b></div>';
      });

      var lastEv = steps.filter(function (s) { return s.d > 0; }).slice(-1)[0];
      readout.innerHTML =
        '<span><span class="k">事件数</span><b>' + res.events + '</b></span>' +
        '<span><span class="k">删失数</span><b>' + res.censored + '</b></span>' +
        '<span><span class="k">中位数</span><b>' + (res.median === null ? "未达到" : res.median) + '</b></span>' +
        '<span><span class="k">最后事件处 se</span><b>' + lastEv.se.toFixed(4) + '</b></span>' +
        '<span><span class="k">最后事件处 n</span><b>' + lastEv.n + '</b></span>';
    }

    sel.addEventListener("change", draw);
    document.querySelectorAll("[data-ci]").forEach(function (b) {
      b.addEventListener("click", function () {
        ciType = b.getAttribute("data-ci");
        document.querySelectorAll("[data-ci]").forEach(function (x) { x.classList.remove("on"); });
        b.classList.add("on");
        draw();
      });
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 2.4 风险函数的估计

### 2.4.1 寿命表法

把时间分成区间，第 $j$ 个区间的风险估计为

$$
h^*(t)=\frac{d_j}{(n'_j-d_j/2)\tau_j}
$$

其中 $\tau_j$ 是区间长度。分母是"区间内的平均存活时间"（风险人数乘以长度，再减去死亡者平均只活了半个区间）。

标准误（Gehan, 1969）：

$$
\mathrm{se}\{h^*(t)\}=\frac{h^*(t)\sqrt{1-[h^*(t)\tau_j/2]^2}}{\sqrt{d_j}}
$$

**例 2.6（骨髓瘤，表 2.5）**：用与表 2.1 相同的区间，风险估计为

| 区间（月） | 0–12 | 12–24 | 24–36 | 36–48 | 48–60 | 60–96 |
|---|---|---|---|---|---|---|
| $h^*(t)$（每月） | 0.0351 | 0.0397 | 0.0062 | 0.0227 | 0.0238 | 0.0444 |

> 风险在前两年大致恒定（0.035、0.040），第三年降到 0.006，然后回升。**但诊断两年后每个区间只有 1、3、2、4 个死亡，解释要非常谨慎**——$h^*$ 的标准误大致与 $1/\sqrt{d_j}$ 成正比，$d_j=1$ 时相对标准误接近 100%。

### 2.4.2 Kaplan-Meier 型估计

$$
\hat h(t)=\frac{d_j}{n_j\tau_j},\quad t_{(j)}\leqslant t<t_{(j+1)} \tag{2.13}
$$

其中 $\tau_j=t_{(j+1)}-t_{(j)}$。注意最后一个死亡时间之后的区间是开放的，**无法估计**该区间的风险。

标准误：

$$
\mathrm{se}\{\hat h(t)\}=\hat h(t)\sqrt{\frac{n_j-d_j}{n_jd_j}}
$$

**问题**：当 $d_j$ 很小时，这个标准误很大，置信区间宽到没有实用价值。而且这样得到的风险函数**非常不规则**。

> **例 2.7（IUD，表 2.6）**：$\hat h$ 在 0.0036 到 0.042 之间波动，看不出清晰趋势。原书说"使用时间越长，停用风险似乎越大，但趋势并不清楚"。

### 2.4.3 核平滑

为了看清趋势，可以对 $\hat h$ 做加权平均：

$$
h^\dagger(t)=b^{-1}\sum_{j=1}^{r}0.75\left\{1-\left(\frac{t-t_{(j)}}{b}\right)^2\right\}\frac{d_j}{n_j}
$$

$b$ 是**带宽**：$b$ 越大，平滑程度越高。函数在 $[b,\,t_{(r)}-b]$ 上有定义。

> **作者的观点**：Collett 对核平滑着墨不多，并明确说"本书主张用建模的方法分析生存数据"。原因是：非参数的风险估计不稳定，而模型（第 3、5 章）能给出更简洁、更可解释的总结。核平滑主要用于探索性分析。

### 2.4.4 累积风险函数的估计

由 $H(t)=-\log S(t)$，直接用 KM 估计代入：

$$
\hat H(t)=-\sum_{j=1}^{k}\log\left(\frac{n_j-d_j}{n_j}\right)
$$

或用 Nelson-Aalen：

$$
\tilde H(t)=\sum_{j=1}^{k}\frac{d_j}{n_j}
$$

**Nelson-Aalen 的优势**：当最大的观测是事件时，KM 在该点后为 0，$\hat H=-\log 0$ 无定义；而 $\tilde H$ 仍可在最迟事件时刻给出估计。

**累积风险函数的斜率 = 风险函数**。这是第 4 章检查比例风险、第 5 章选择参数分布的关键工具。

---

## 2.5 中位数与百分位数

### 2.5.1 定义

生存时间右偏，所以**中位数**比均值更合适。中位生存时间 $t(50)$ 满足 $S\{t(50)\}=0.5$。

由于 KM 是阶梯函数，通常没有恰好等于 0.5 的点。定义：

$$
\hat t(50)=\min\{t_{(j)}\mid \hat S(t_{(j)})<0.5\}
$$

即**估计生存函数首次低于 0.5 的那个观测时间**。

> **例 2.8（IUD）**：$\hat S(93)=0.4662<0.5$，而 $\hat S(75)=0.5594>0.5$，所以中位数是 93 周。

### 2.5.2 其他百分位数

第 $p$ 百分位数 $t(p)$ 满足 $S\{t(p)\}=1-p/100$。例如：

- $t(10)$：$S=0.90$
- $t(25)$：$S=0.75$（下四分位数）
- $t(75)$：$S=0.25$（上四分位数）

估计方法相同：找最小的观测时间使 $\hat S$ 低于目标值。

**当曲线达不到目标时**：如果 $\hat S$ 始终大于 $1-p/100$（例如随访太短，$S$ 从未降到 0.1），则 $t(p)$ **无法估计**。软件通常报告"NA"或"未达到"。这在实践中很常见，**不是错误**，而是数据的信息量不足。

### 2.5.3 中位数的置信区间

中位数的置信区间不能直接用 Greenwood 公式（因为中位数是分位数，不是固定 $t$ 处的 $S$）。常用两种方法：

1. **基于符号检验的方法**：利用二项分布，找到使 $S$ 的置信带跨过 0.5 的时间范围；
2. **Bootstrap**：重抽样，每次算中位数，取 2.5% 和 97.5% 分位数。

R 的 `survfit` 默认给出第一种（Brookmeyer-Crowley）。

---

## 2.6 两组比较

### 2.6.1 假设检验的逻辑

比较两组生存数据，先画两条 KM 曲线做**非正式比较**。但图形差异可能只是偶然波动，需要正式的检验。

假设检验的框架（原书 2.6.1 节详细展开，这里只列要点）：

| 概念 | 含义 |
|---|---|
| **原假设** $H_0$ | 两组生存经历无差异 |
| **检验统计量** | 度量数据偏离 $H_0$ 的程度 |
| **P 值** | 在 $H_0$ 下得到同样或更极端结果的概率 |
| **显著性水平** | 拒绝 $H_0$ 的阈值（常用 0.05） |

**关于 P 值的解读**（原书给出的分级）：

| P 值 | 证据强度 |
|---|---|
| $P>0.1$ | 没有证据拒绝 $H_0$ |
| $0.05<P\leqslant 0.1$ | 轻微证据 |
| $0.01<P\leqslant 0.05$ | 中等证据 |
| $0.001<P\leqslant 0.01$ | 强证据 |
| $P\leqslant 0.001$ | 非常强的证据 |

> **作者的观点**：Collett 明确反对机械地用 0.05 二分。他建议报告**实际 P 值**，并强调统计证据只是决策的一部分——还要考虑效应大小的临床意义。他还指出，与其只报告检验结果，不如给出**效应大小的估计和置信区间**（这是第 3 章之后的内容）。

**单侧 vs 双侧**：医学研究几乎总是用双侧检验。原书明确说"很少能为使用单侧检验找到正当理由"。

### 2.6.2 log-rank 检验

**构造**：在每个死亡时间，比较两组的实际死亡数与"如果两组无差异"的期望死亡数。

设两组为 I 和 II，共有 $r$ 个不同的死亡时间 $t_{(1)}<\cdots<t_{(r)}$。在 $t_{(j)}$：

- $d_{1j}$、$d_{2j}$：两组死亡数；$d_j=d_{1j}+d_{2j}$
- $n_{1j}$、$n_{2j}$：两组风险人数；$n_j=n_{1j}+n_{2j}$

**2×2 表**（表 2.7）：

| 组别 | 死亡 | 存活 | 风险人数 |
|---|---|---|---|
| I | $d_{1j}$ | $n_{1j}-d_{1j}$ | $n_{1j}$ |
| II | $d_{2j}$ | $n_{2j}-d_{2j}$ | $n_{2j}$ |
| 合计 | $d_j$ | $n_j-d_j$ | $n_j$ |

**期望死亡数**：固定边际合计，在"生存与组别独立"下，$d_{1j}$ 服从超几何分布，其均值为

$$
e_{1j}=\frac{n_{1j}d_j}{n_j} \tag{2.19}
$$

直觉：如果两组风险相同，第一组在 $t_{(j)}$ 的死亡比例应该等于其风险人数比例 $n_{1j}/n_j$，乘以总死亡数 $d_j$。

**方差**：

$$
v_{1j}=\frac{n_{1j}n_{2j}d_j(n_j-d_j)}{n_j^2(n_j-1)} \tag{2.21}
$$

**log-rank 统计量**：

$$
U_L=\sum_{j=1}^{r}(d_{1j}-e_{1j}) \tag{2.20}
$$

$$
V_L=\sum_{j=1}^{r}v_{1j} \tag{2.22}
$$

$$
W_L=\frac{U_L^2}{V_L}\sim\chi^2_1 \tag{2.23}
$$

**直觉**：$U_L$ 是"第一组实际死亡总数 − 期望死亡总数"。如果两组相同，$U_L$ 应该在 0 附近；如果第一组死得更多，$U_L$ 为负（或正，取决于哪组是"第一组"）。

> **例 2.12（乳腺癌）**：原书表 2.8 逐行计算。结果：
> $$U_L=5-9.565=-4.565,\quad V_L=5.929,\quad W_L=\frac{(-4.565)^2}{5.929}=3.515$$
> $P=0.061$。
>
> 注意：阴性组（第一组）观察死亡 5 人，期望 9.565 人——**阴性组死得比预期少**，说明阴性染色预后更好。$U_L$ 为负，方向正确。

### 交互演示：log-rank 检验的逐行计算

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 2.3　log-rank 检验：每个死亡时间贡献多少</p>
    <p class="viz-sub">乳腺癌数据（HPA 阴性 13 例 vs 阳性 32 例）。上图为两条 KM 曲线；下图的每根柱是 $d_{1j}-e_{1j}$，即该时刻阴性组实际死亡数减去期望死亡数。</p>
  </div>
  <div class="viz-body">
    <div id="lr-viz"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>HPA 阴性（n=13）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>HPA 阳性（n=32）</span>
      <span class="item"><span class="swatch dash" style="color:var(--ink-3)"></span>删失</span>
    </div>
    <div class="viz-readout" id="lr-readout"></div>
    <div id="lr-table"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("lr-viz");
    if (!host) return;
    var readout = document.getElementById("lr-readout");
    var tableHost = document.getElementById("lr-table");

    var neg = window.SurvData.breast.negative;
    var pos = window.SurvData.breast.positive;
    var times = [], status = [], group = [];
    neg.forEach(function (r) { times.push(r[0]); status.push(r[1]); group.push("neg"); });
    pos.forEach(function (r) { times.push(r[0]); status.push(r[1]); group.push("pos"); });

    var lr = window.Surv.logrank(times, status, group);
    var kmN = window.Surv.km(neg.map(r => r[0]), neg.map(r => r[1]));
    var kmP = window.Surv.km(pos.map(r => r[0]), pos.map(r => r[1]));

    // 两条曲线
    host.innerHTML = "";
    var c = new window.Surv.Chart(host, {
      height: 320, margin: { top: 24, right: 24, bottom: 46, left: 58 },
      xDomain: [0, 280], yDomain: [0, 1.02], xTicks: 6, yTicks: 5,
      xLabel: "时间（月）", yLabel: "S(t)",
      xFormat: function (v) { return v.toFixed(0); },
      yFormat: function (v) { return v.toFixed(2); },
    });
    c.setScales([0, 280], [0, 1.02]).axes();

    function toPts(k) {
      var p = k.steps.map(function (s) { return [s.t, s.S]; });
      p.push([k.lastT, k.steps[k.steps.length - 1].S]);
      return p;
    }
    var pN = toPts(kmN), pP = toPts(kmP);
    c.step(pN, { color: "var(--series-1)", width: 2.2 });
    c.step(pP, { color: "var(--series-2)", width: 2.2 });
    c.censor(kmN.steps.filter(s => s.c > 0).map(s => [s.t, s.S]), { color: "var(--series-1)" });
    c.censor(kmP.steps.filter(s => s.c > 0).map(s => [s.t, s.S]), { color: "var(--series-2)" });
    c.label(272, kmN.steps[kmN.steps.length - 1].S + 0.03, "HPA 阴性", {
      color: "var(--series-1)", anchor: "end",
    });
    c.label(272, kmP.steps[kmP.steps.length - 1].S - 0.08, "HPA 阳性", {
      color: "var(--series-2)", anchor: "end",
    });

    c.hover(pN, function (p) {
      var sn = null, sp = null;
      for (var i = kmN.steps.length - 1; i >= 0; i--) if (kmN.steps[i].t <= p[0]) { sn = kmN.steps[i]; break; }
      for (var j = kmP.steps.length - 1; j >= 0; j--) if (kmP.steps[j].t <= p[0]) { sp = kmP.steps[j]; break; }
      return '<div class="tt-row"><span class="tt-key">t</span><b>' + p[0] + ' 月</b></div>' +
        '<div class="tt-row"><span class="tt-key">阴性 S(t)</span><b>' + (sn ? sn.S.toFixed(3) : "—") + '</b></div>' +
        '<div class="tt-row"><span class="tt-key">阳性 S(t)</span><b>' + (sp ? sp.S.toFixed(3) : "—") + '</b></div>';
    });

    // 贡献图
    var contribHost = document.createElement("div");
    contribHost.style.marginTop = "8px";
    host.appendChild(contribHost);
    var c2 = new window.Surv.Chart(contribHost, {
      height: 170, margin: { top: 26, right: 24, bottom: 40, left: 58 },
      xDomain: [0, 280], yDomain: null, xTicks: 6, yTicks: 3,
      xLabel: "时间（月）", yLabel: "d₁ⱼ−e₁ⱼ",
      xFormat: function (v) { return v.toFixed(0); },
      yFormat: function (v) { return v.toFixed(1); },
    });
    var diffs = lr.rows.map(function (r) { return [r.t, r.d1 - r.e1]; });
    var dv = diffs.map(d => d[1]);
    var ymax = Math.max(0.6, Math.max.apply(null, dv.map(Math.abs)) * 1.2);
    c2.setScales([0, 280], [-ymax, ymax]).axes();
    c2.hline(0, { color: "var(--line-strong)", dash: "none" });
    diffs.forEach(function (d) {
      var col = d[1] < 0 ? "var(--series-1)" : "var(--series-2)";
      var cxp = c2.x(d[0]), cyp = c2.y(d[1]), cy0 = c2.y(0);
      var bar = document.createElementNS("http://www.w3.org/2000/svg", "rect");
      bar.setAttribute("x", cxp - 2.5);
      bar.setAttribute("y", Math.min(cyp, cy0));
      bar.setAttribute("width", 5);
      bar.setAttribute("height", Math.max(1, Math.abs(cyp - cy0)));
      bar.setAttribute("fill", col);
      bar.setAttribute("rx", 1.5);
      c2.plotG.appendChild(bar);
    });

    readout.innerHTML =
      '<span><span class="k">U<sub>L</sub></span><b>' + lr.U.toFixed(3) + '</b></span>' +
      '<span><span class="k">V<sub>L</sub></span><b>' + lr.V.toFixed(3) + '</b></span>' +
      '<span><span class="k">W<sub>L</sub></span><b>' + lr.chi2.toFixed(3) + '</b></span>' +
      '<span><span class="k">P</span><b>' + lr.p.toFixed(4) + '</b></span>' +
      '<span><span class="k">观察死亡（阴性）</span><b>' + lr.obs + '</b></span>' +
      '<span><span class="k">期望死亡（阴性）</span><b>' + lr.exp.toFixed(3) + '</b></span>';

    // 表格（前 12 行 + 汇总）
    var rows = lr.rows.slice(0, 12).map(function (r) {
      return '<tr><td>' + r.t + '</td><td>' + r.n1 + '</td><td>' + r.n2 + '</td><td>' + r.d1 +
        '</td><td>' + r.d2 + '</td><td>' + r.e1.toFixed(3) + '</td><td>' + (r.d1 - r.e1).toFixed(3) +
        '</td><td>' + r.v1.toFixed(4) + '</td></tr>';
    }).join("");
    tableHost.innerHTML =
      '<p style="font-size:.82rem;color:var(--ink-3);margin:1.4em 0 .5em">前 12 个事件时刻的计算（共 ' + lr.rows.length + ' 个）：</p>' +
      '<div class="table-wrap"><table><thead><tr><th>t</th><th>n₁</th><th>n₂</th><th>d₁</th><th>d₂</th><th>e₁</th><th>d₁−e₁</th><th>v₁</th></tr></thead><tbody>' +
      rows + '</tbody></table></div>';

    host.closest("[data-viz]").__redraw = function () { /* 重建整块 */ };
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：

- 上半图的贡献柱大多为**负**（阴性组死亡少于期望），只有少数为正；
- 单个时刻的贡献很小，但累加起来 $U_L=-4.565$；
- 方差 $V_L$ 是各时刻方差之和，反映"如果重复实验，$U_L$ 会波动多大"；
- $W_L=U_L^2/V_L$ 是"信号/噪声"的平方。

### 2.6.3 Wilcoxon 检验

$$
U_W=\sum_{j=1}^{r}n_j(d_{1j}-e_{1j})
$$

$$
V_W=\sum_{j=1}^{r}n_j^2 v_{1j}
$$

$$
W_W=U_W^2/V_W\sim\chi^2_1
$$

**与 log-rank 的差别**：每个差值乘以 $n_j$（当时的总风险人数）。这意味着**早期（风险集大）的差异权重大，晚期（风险集小）的差异权重小**。

**适用场景**：当两组**风险不成比例**、且差异主要体现在早期时，Wilcoxon 更敏感。

> **例 2.13（乳腺癌，Wilcoxon）**：$U_W=-159$，$V_W=6048.136$，$W_W=4.180$，$P=0.041$。比 log-rank 的 $P=0.061$ 略小，达到 5% 显著。

### 2.6.4 Peto-Peto 检验

$$
U_P=\sum_{j=1}^{r}\hat S_{KM}(t_{(j)})(d_{1j}-e_{1j})
$$

$$
V_P=\sum_{j=1}^{r}\hat S_{KM}(t_{(j)})^2 v_{1j}
$$

**权重**：用合并数据的 KM 估计 $\hat S_{KM}(t_{(j)})$ 代替 $n_j$。

**为什么更好**：当两组**删失模式不同**时，$n_j$ 不能准确反映"还剩多少信息"，而 $\hat S_{KM}$ 基于合并数据，更稳健。

> **例 2.14（乳腺癌，Peto-Peto）**：原书在例 2.13 的同一段里给出 $U_P=3.603$，$V_P=3.155$，$W_P=4.115$，$P=0.043$。与 Wilcoxon 几乎相同。

### 2.6.5 三种检验怎么选

| 检验 | 权重 | 最敏感的情形 |
|---|---|---|
| **log-rank** | 等权 | 比例风险（风险比恒定） |
| **Wilcoxon** | $n_j$ | 早期差异、风险不成比例 |
| **Peto-Peto** | $\hat S_{KM}$ | 删失模式不同 |

三种检验的差别**全部在权重上**。把权重对时间画出来，选择依据就一目了然了。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 2.4　三种检验的权重函数</p>
    <p class="viz-sub">乳腺癌数据（合并两组）。纵轴是相对权重，起点归一为 1——只比较形状，不比较绝对大小。悬停可读取每个事件时刻的风险人数与权重。</p>
  </div>
  <div class="viz-body">
    <div id="w-viz"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>log-rank：$w_j=1$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Wilcoxon：$w_j=n_j$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>Peto-Peto：$w_j=\hat S_{KM}(t_j)$</span>
    </div>
    <div class="viz-readout" id="w-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("w-viz");
    if (!host) return;
    var readout = document.getElementById("w-readout");

    var neg = window.SurvData.breast.negative;
    var pos = window.SurvData.breast.positive;
    var times = [], status = [];
    neg.concat(pos).forEach(function (r) { times.push(r[0]); status.push(r[1]); });
    var kmAll = window.Surv.km(times, status);
    var ev = kmAll.steps.filter(function (s) { return s.d > 0; });
    var n0 = kmAll.n, S0 = 1;

    var wLR = ev.map(function (s) { return [s.t, 1]; });
    var wW  = ev.map(function (s) { return [s.t, s.n / n0]; });
    var wP  = ev.map(function (s) { return [s.t, s.S / S0]; });

    host.innerHTML = "";
    var c = new window.Surv.Chart(host, {
      height: 320, margin: { top: 26, right: 26, bottom: 52, left: 62 },
      xDomain: [0, 280], yDomain: [0, 1.04], xTicks: 6, yTicks: 5,
      xLabel: "时间（月）", yLabel: "相对权重",
      xFormat: function (v) { return v.toFixed(0); },
      yFormat: function (v) { return v.toFixed(2); },
    });
    c.setScales([0, 280], [0, 1.04]).axes();

    c.step(wLR, { color: "var(--series-1)", width: 2.2 });
    c.step(wW,  { color: "var(--series-2)", width: 2.2 });
    c.step(wP,  { color: "var(--series-3)", width: 2.2 });

    c.hover(wP, function (p) {
      var k = null;
      for (var i = ev.length - 1; i >= 0; i--) if (ev[i].t <= p[0]) { k = ev[i]; break; }
      if (!k) return null;
      return '<div class="tt-row"><span class="tt-key">t</span><b>' + p[0] + ' 月</b></div>' +
        '<div class="tt-row"><span class="tt-key">风险人数 n</span><b>' + k.n + '</b></div>' +
        '<div class="tt-row"><span class="tt-key">合并 S(t)</span><b>' + k.S.toFixed(3) + '</b></div>' +
        '<div class="tt-row"><span class="tt-key">w 比（Wilcoxon : Peto）</span><b>' + (k.n / n0 / k.S).toFixed(2) + ' : 1</b></div>';
    });

    var last = ev[ev.length - 1];
    host.closest("[data-viz]").__redraw = init;
    readout.innerHTML =
      '<span><span class="k">事件时刻数</span><b>' + ev.length + '</b></span>' +
      '<span><span class="k">末期风险人数</span><b>' + last.n + ' / ' + n0 + '</b></span>' +
      '<span><span class="k">末期合并 S(t)</span><b>' + last.S.toFixed(3) + '</b></span>' +
      '<span><span class="k">末期权重比</span><b>' + (last.n / n0).toFixed(2) + ' : ' + last.S.toFixed(2) + '</b></span>';
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图**：

- **log-rank 的权重是水平的**——它对早、晚期的每一个死亡一视同仁。这正是"比例风险下效能最高"的来源：如果风险比恒定，每个死亡携带的信息量相同。
- **Wilcoxon 的权重跟着风险人数走**，末端可能只剩起点的 1/4。它把大部分"注意力"放在早期。
- **Peto-Peto 的权重跟着合并生存函数走**，形状与 Wilcoxon 相似但不完全相同。它的优势不在权重形状，而在**不依赖各组的删失模式**。

**判断依据**：

1. 若两条 KM 曲线**不交叉**，比例风险可能成立 → 用 log-rank；
2. 若曲线**交叉**，比例风险不成立 → 考虑 Wilcoxon 或 Peto-Peto；
3. 若两组**删失模式差异大** → 优先 Peto-Peto。

**为什么曲线不交叉是比例风险的信号**：若 $h_1(t)=\psi h_2(t)$，则

$$
S_1(t)=\{S_2(t)\}^\psi
$$

由于 $S\in(0,1)$，$S_1>S_2$ 当且仅当 $\psi<1$。所以两条曲线要么一条始终在上，要么始终在下，**不会交叉**。注意：这是**必要非充分条件**——不交叉不保证比例风险成立。

> **作者的观点**：Collett 的结论是——除非有充分理由怀疑比例风险，否则**默认用 log-rank**。理由：它与 Cox 模型在比例风险下等价（第 3 章 3.14 节），而 Cox 模型是后续所有分析的基础。

---

## 2.7 三组或更多组的比较

log-rank 检验可以推广到 $g$ 组。对第 $k$ 组（$k=1,\ldots,g-1$）：

$$
U_{Lk}=\sum_{j=1}^{r}\left(d_{kj}-\frac{n_{kj}d_j}{n_j}\right)
$$

把 $g-1$ 个 $U_{Lk}$ 组成向量 $\mathbf{U}_L$，其协方差矩阵为 $\mathbf{V}_L$，检验统计量

$$
W_L=\mathbf{U}_L^{\mathsf T}\mathbf{V}_L^{-1}\mathbf{U}_L\sim\chi^2_{g-1}
$$

**注意自由度是 $g-1$**，不是 1。这是初学者常犯的错误。

**多组比较后的后续分析**：如果整体检验显著，需要做**两两比较**，并校正多重性（Bonferroni、Holm 等）。原书没有展开，但这是实践中的必要步骤。

---

## 2.8 分层检验

**问题**：如果数据来自多个中心，或需要控制一个分层因素（如性别、疾病分期），直接把所有数据合并做 log-rank 会掩盖层间的差异。

**做法**：在每个层内分别计算 $d_{1j}-e_{1j}$ 和 $v_{1j}$，然后**跨层求和**：

$$
U_L=\sum_{s}\sum_{j}(d^{(s)}_{1j}-e^{(s)}_{1j}),\quad V_L=\sum_{s}\sum_{j}v^{(s)}_{1j}
$$

$$
W_L=U_L^2/V_L\sim\chi^2_1
$$

**关键点**：每个层有自己的风险集和期望死亡数，**不能先合并再算**。

> **例 2.15（黑色素瘤）**：两个治疗组（BCG vs C. parvum）按三个年龄组（21–40、41–60、61+）分层。
>
> 三个年龄组内的 $W_L$ 分别为 0.241、0.445、0.600（原书表 2.10），都不显著，而且彼此接近——说明治疗效应在各年龄组间是一致的，这是做分层合并的前提。
>
> 合并后
> $$W_S=\frac{1.2374^2}{2.2246}=0.688$$
> 仍不显著。作为对照，**不分层**时 $W_L=0.756$。两者几乎相同，原书的结论是：**没有证据表明需要按年龄分层**。
>
> 这个例子说明一个容易被误解的点：分层不是"做了就更严谨"。如果分层因素与治疗无关，分层只会损失少量信息；本例中损失可以忽略，但结论不变。

**为什么分层重要**：这是**混杂控制**的非参数版本。如果分层因素与治疗和预后都相关，不分层会得到有偏的结论。第 3 章的 Cox 模型通过把分层因素作为协变量达到同样目的（或使用 `strata()` 构造分层基线风险）。

---

## 2.9 趋势检验

**问题**：如果分组是有序的（剂量 0、1、2、3 mg；分期 I、II、III、IV），标准的 log-rank 检验把组别当作无序的分类变量，**忽略了顺序信息**，因此检验效能较低。

**做法**：给每组一个得分 $s_k$（如剂量值或组号），构造

$$
U_{\text{trend}}=\sum_{j}\left\{\sum_{k}s_k d_{kj}-d_j\bar s_j\right\}
$$

其中 $\bar s_j=\sum_k n_{kj}s_k/n_j$ 是当时风险集的平均得分。方差为

$$
V_{\text{trend}}=\sum_{j}\frac{d_j(n_j-d_j)}{n_j(n_j-1)}\left\{\sum_k n_{kj}s_k^2-n_j\bar s_j^2\right\}
$$

$$
W_{\text{trend}}=U_{\text{trend}}^2/V_{\text{trend}}\sim\chi^2_1
$$

**自由度仍是 1**，因为趋势检验只有一个方向。

> **例 2.16（黑色素瘤）**：只用 BCG 组的患者，按三个年龄组比较。
>
> 先做普通的 2 自由度 log-rank：$W_L=3.739$，$P=0.154$，不显著。
>
> 再用等间距编码 $w_k=-1,0,1$ 做趋势检验：
> $$U_T=(d_{3\cdot}-e_{3\cdot})-(d_{1\cdot}-e_{1\cdot})=2.5692,\qquad \bar w=-0.5138$$
> $$V_T=2.4849,\qquad W_T=\frac{2.5692^2}{2.4849}=2.656,\qquad P=0.103$$
>
> **注意结论的微妙之处**：2 自由度的整体检验 $P=0.154$，1 自由度的趋势检验 $P=0.103$——趋势检验的 P 值更小，因为把"随年龄单调变化"这个方向信息用上了。但两者都不显著。原书的表述是"just about significant at the 10% level"，即**只有在 10% 水平上才勉强算有信号**，不应过度解读。

**使用条件**：分组必须**有序**，且预期效应是**单调**的。如果效应不是单调的（如 U 形），趋势检验会失效。

---

## 2.10 软件实现

```r
library(survival)

# KM 估计与置信区间
fit <- survfit(Surv(time, status) ~ 1, data = iud)
summary(fit)
plot(fit, conf.int = TRUE, xlab = "周", ylab = "S(t)")

# 中位数与置信区间
summary(fit)$table

# 两组比较
survdiff(Surv(time, status) ~ group, data = breast)

# 分层 log-rank
survdiff(Surv(time, status) ~ treatment + strata(sex), data = melanoma)

# 趋势检验（需要给组别赋数值得分）
survdiff(Surv(time, status) ~ stage_numeric, data = melanoma)
```

> **代码运行说明**：以上代码使用 `survival` 包（R 4.6.0，包版本随 R 发行版）。`survdiff` 的 `rho` 参数控制权重：
>
> | `rho` | 权重 | 对应本讲的检验 | 乳腺癌数据的结果（本教程实测） |
> |---|---|---|---|
> | 0 | 1 | log-rank（2.6.2） | $W=3.515$，$P=0.0608$ |
> | 1 | $[\hat S(t)]^{\rho}$ | Peto-Peto（2.6.4） | $W=4.115$，$P=0.0425$ |
>
> **注意**：`rho=1` 给出的是 **Peto-Peto 对 Gehan-Wilcoxon 的修正**，不是 2.6.3 节那个以 $n_j$ 为权重的 Gehan-Wilcoxon（$W_W=4.180$）。后者 `survdiff` 不直接支持，需要用 `coin` 包的 `logrank_test(..., weight = "n")`，或按 2.6.3 节的公式自己算。两套数字很接近（4.115 vs 4.180），但**不要混为一谈**。
>
> **数据说明**：`iud`、`breast`、`myeloma` 三个数据框对应本教程 `data/` 目录下的 CSV；黑色素瘤数据原书未给出完整原始记录，上面的 `melanoma` 代码只作语法示意，未在本教程中运行。
>
> 完整可复现的脚本在 [`code/chapter-02.R`](code/chapter-02.R)，已实际运行，输出与本节所有数字一致。它额外演示了寿命表的分组计算和 KM 型风险函数估计——后者在最后一行给出 `NA`，因为最后一个死亡时间之后的区间是开放的。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 2.1　手算 KM</div>
<p>用 IUD 数据（18 例：10, 13*, 18*, 19, 23*, 30, 36, 38*, 54*, 56*, 59, 75, 93, 97, 104*, 107, 107*, 107*），手算 $t=30$ 和 $t=59$ 处的 KM 估计。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>t=30：</strong>在此之前的事件是 10（1 个）、19（1 个）。删失是 13、18、23（各 1 个）。</p>
<p>风险集：$n_1=18$（t=10），$n_2=15$（t=19，因为 10 死 1、13 和 18 删失 2），$n_3=13$（t=30，因为 19 死 1、23 删失 1）。</p>
<p>$\hat S(30)=\frac{17}{18}\times\frac{14}{15}\times\frac{12}{13}=0.9444\times0.9333\times0.9231=0.8137$。</p>
<p><strong>t=59：</strong>在 30 之后、59 之前的事件是 36（1 个）。删失是 38、54、56（各 1 个）。</p>
<p>t=36 时 $n=12$，t=59 时 $n=8$（36 死 1、38 删失 1、54 删失 1、56 删失 1）。</p>
<p>$\hat S(59)=0.8137\times\frac{11}{12}\times\frac{7}{8}=0.8137\times0.9167\times0.8750=0.6526$。</p>
<p><strong>检查</strong>：与表 2.2 一致。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.2　Greenwood</div>
<p>继续上题，算 $\hat S(59)$ 的 Greenwood 标准误。</p>
<details><summary>展开答案</summary>
<div>
<p>累加 $\frac{d_j}{n_j(n_j-d_j)}$：</p>
<ul>
<li>t=10：$1/(18\times17)=0.003268$</li>
<li>t=19：$1/(15\times14)=0.004762$</li>
<li>t=30：$1/(13\times12)=0.006410$</li>
<li>t=36：$1/(12\times11)=0.007576$</li>
<li>t=59：$1/(8\times7)=0.017857$</li>
</ul>
<p>总和 $=0.039873$，平方根 $=0.19968$。</p>
<p>$\mathrm{se}=0.6526\times0.19968=0.1303$。</p>
<p><strong>对照</strong>：R 的 `survfit` 给出 $\mathrm{se}=0.1304$（四舍五入差异）。</p>
<p><strong>要点</strong>：后段的风险集小，$1/(n(n-d))$ 急剧增大，所以标准误迅速变大。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.3　log-rank 的手算</div>
<p>乳腺癌数据，第一个死亡时间是 $t=5$（阳性组 1 人死亡）。此时阴性组 13 人、阳性组 32 人全部在风险中。求 $e_{1j}$ 和 $v_{1j}$。</p>
<details><summary>展开答案</summary>
<div>
<p>$n_1=13$，$n_2=32$，$n=45$，$d_1=0$，$d_2=1$，$d=1$。</p>
<p>$e_1=13\times1/45=0.2889$。</p>
<p>$v_1=\frac{13\times32\times1\times(45-1)}{45^2\times44}=\frac{18304}{89100}=0.2054$。</p>
<p>贡献：$d_1-e_1=0-0.2889=-0.2889$。</p>
<p><strong>解释</strong>：阴性组实际 0 人死亡，期望 0.2889 人——阴性组"死得少"，对 $U_L$ 贡献负值。这与原书表 2.8 第一行一致。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.4　三种检验的选择</div>
<p>以下情形分别最适合哪种检验？</p>
<ol>
<li>两条 KM 曲线平行，不交叉，两组删失比例相近。</li>
<li>两条 KM 曲线在 6 个月处交叉，之后治疗组明显更好。</li>
<li>两组删失模式差异很大（一组大量早期删失，另一组随访完整）。</li>
<li>比较四个剂量组（0、1、2、4 mg），预期效应随剂量单调增加。</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1. log-rank。</strong>曲线平行提示比例风险，log-rank 等权，效能最高。</p>
<p><strong>2. Wilcoxon。</strong>曲线交叉违反比例风险；Wilcoxon 加权早期，对早期差异更敏感。但要注意：交叉意味着"哪个治疗更好"依赖时间，单一一句话的结论可能误导，最好报告分时段的效应（第 11 章）。</p>
<p><strong>3. Peto-Peto。</strong>删失模式不同时，$n_j$ 不能准确反映信息量，Peto-Peto 用 $\hat S_{KM}$ 加权更稳健。</p>
<p><strong>4. 趋势检验。</strong>组别有序且效应单调，趋势检验只用 1 个自由度，比 3 自由度的整体 log-rank 效能更高。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.5　中位数的解释</div>
<p>某研究的 KM 曲线在随访结束时 $\hat S=0.42$，从未降到 0.5 以下。以下哪些说法正确？</p>
<ol>
<li>中位生存时间是随访结束时间。</li>
<li>中位生存时间无法估计。</li>
<li>中位生存时间大于随访时间。</li>
<li>可以报告"中位生存时间未达到"。</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>2、3、4 正确。</strong></p>
<p>中位数定义为 $S$ 首次低于 0.5 的时间。如果 $S$ 从未低于 0.5，这个时间不存在于观察范围内，所以无法估计（2）。但我们知道它一定大于随访时间（3），所以报告"未达到"是准确的（4）。</p>
<p>1 错误：把随访结束时间当作中位数会<strong>低估</strong>中位生存时间。</p>
<p><strong>实践建议</strong>：报告时写"中位生存时间未达到（随访中位数 X 个月）"，并给出随访时间的范围或反转 KM 估计。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.6　删失与 KM 的偏倚</div>
<p>如果一组患者中，病情重的人更容易失访，而分析时把失访当作普通删失，KM 曲线会怎样偏？</p>
<details><summary>展开答案</summary>
<div>
<p>会<strong>高估</strong>生存。原因：病情重的人（死亡风险高）提前退出，剩下的是病情轻的人。风险集里"健康者"比例偏高，后续每个死亡时间的事件率被低估，KM 曲线下降得比真实情况慢。</p>
<p>这就是违反独立删失的后果。检验方法：比较失访者的基线特征与继续随访者；做敏感性分析（第 14 章）。</p>
<p><strong>关键</strong>：KM 本身不会"知道"删失是否独立。它只是按公式计算。假设的成立与否需要分析者判断和检验。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.7　寿命表 vs KM</div>
<p>用骨髓瘤数据，比较寿命表估计（表 2.1）和 KM 估计在 $t=12$ 个月处的值。为什么不同？</p>
<details><summary>展开答案</summary>
<div>
<p>寿命表：$S^*(12)=0.6522$，即区间 $[12,24)$ 上的取值（前 1 个区间的生存概率之积）。</p>
<p>KM 在 12 个月处：用 R 的 <code>survfit</code> 得 $\hat S(12)=0.6340$，$\mathrm{se}=0.0710$。</p>
<p><strong>差异原因</strong>：</p>
<ol>
<li>寿命表假设删失在区间内均匀发生，用 $n'_j=n_j-c_j/2$ 近似，把 4 个删失者各算作"活了半个区间"；KM 把每个删失放在其确切时刻，删失越早，对风险集的削减越早。</li>
<li>寿命表把 0–12 个月内的 16 个死亡"压缩"成一个区间概率；KM 逐个事件时刻更新。</li>
</ol>
<p><strong>方向</strong>：这里 $S^*(12)=0.6522 > \hat S(12)=0.6340$，寿命表<strong>高估</strong>了生存。原因是区间内的早期删失被"推迟"到区间中点处理，风险集被高估。这个方向不是必然的，取决于删失的分布。</p>
<p>区间越细，两者越接近；区间数趋于无穷时寿命表就是 KM。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.8　分层</div>
<p>一项多中心研究比较两种治疗。中心 A 有 200 例，中心 B 有 20 例。直接合并做 log-rank 有什么问题？分层分析怎么解决？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>问题</strong>：如果两个中心的患者构成不同（如 B 中心收治的都是重症），合并分析会把"中心效应"混入"治疗效应"（Simpson 悖论）。此外，B 中心样本小，合并后其数据被 A 中心"淹没"。</p>
<p><strong>分层分析</strong>：在每个中心内部分别计算 $d_{1j}-e_{1j}$ 和 $v_{1j}$，跨层求和。这样每个中心只与自己的风险集比较，消除了中心间的构成差异。</p>
<p><strong>注意</strong>：分层分析估计的是"层内共同的"治疗效应，前提是各层的治疗效应方向一致（没有定性交互）。如果各层效应差异很大，应报告分层结果而非合并结果。</p>
<p><strong>与 Cox 的关系</strong>：第 3 章可以用 `coxph(..., strata = center)` 达到同样目的，且能同时调整其他协变量。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.9　综合判断</div>
<p>某研究比较新药与安慰剂，$n=120$，随访 2 年。KM 曲线在 8 个月处交叉，之后新药组明显更好。log-rank $P=0.18$，Wilcoxon $P=0.04$。你如何报告？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>不能只报告 Wilcoxon 的 $P=0.04$ 然后宣布有效。</strong>这属于"挑检验"（test shopping）。</p>
<p>正确的做法：</p>
<ol>
<li><strong>报告两条曲线和交叉现象</strong>，说明比例风险不成立；</li>
<li><strong>同时报告两个 P 值</strong>，解释差异的原因（Wilcoxon 加权早期，而早期新药可能更差）；</li>
<li><strong>不要用单一的"总体效应"概括</strong>，因为效应随时间是变化的；</li>
<li>考虑<strong>分时段分析</strong>或<strong>限制平均生存时间</strong>（第 11 章），这些方法不依赖比例风险；</li>
<li>讨论交叉的临床含义：如果新药早期有风险（如免疫相关不良事件），后期获益，那么"平均效应"可能掩盖了重要的安全性信号。</li>
</ol>
<p><strong>关键教训</strong>：检验方法的选择应该在<strong>看数据之前</strong>基于设计确定，而不是根据哪个 P 值更小来选。</p>
</div>
</details>
</div>

---

## 术语表

| 中文 | English | 说明 |
|---|---|---|
| 非参数方法 | non-parametric methods | 不假设分布形式 |
| 无分布方法 | distribution-free methods | 同义 |
| 经验生存函数 | empirical survivor function | 无删失时的估计 |
| 寿命表估计 | life-table estimate | 分组区间估计 |
| 精算估计 | actuarial estimate | 同义 |
| 精算假设 | actuarial assumption | 删失在区间内均匀 |
| Kaplan-Meier 估计 | Kaplan-Meier estimate | 乘积极限估计 |
| 乘积极限估计 | product-limit estimate | 同义 |
| Nelson-Aalen 估计 | Nelson-Aalen estimate | 基于累积风险 |
| Greenwood 公式 | Greenwood's formula | KM 的标准误 |
| 风险集 | risk set | 时刻 t 仍处风险中的人数 |
| 对数秩检验 | log-rank test | 等权检验 |
| Wilcoxon 检验 | Wilcoxon / Breslow / Gehan-Breslow test | 按风险人数加权 |
| Peto-Peto 检验 | Peto-Peto test | 按合并 KM 加权 |
| 分层检验 | stratified test | 层内比较后合并 |
| 趋势检验 | test for trend | 有序分组的 1 自由度检验 |
| 超几何分布 | hypergeometric distribution | 2×2 表的精确分布 |
| 中位生存时间 | median survival time | $S(t)=0.5$ 的时刻 |
| 百分位数 | percentile | $S(t)=1-p/100$ 的时刻 |
| 带宽 | bandwidth | 核平滑的平滑参数 |

---

## 复习清单

- [ ] 能不看公式，手算 IUD 数据前 5 个事件时刻的 KM 估计。
- [ ] 能解释为什么删失不产生跳跃，但会改变后续跳跃的幅度。
- [ ] 能写出 Greenwood 公式，并说明它为什么在末端变大。
- [ ] 能解释对称置信区间在 $S$ 接近 0 或 1 时的问题，以及 log-log 变换如何解决。
- [ ] 能说明寿命表估计、KM 估计、Nelson-Aalen 估计的异同和适用场景。
- [ ] 能手算一个 2×2 表的 $e_{1j}$ 和 $v_{1j}$。
- [ ] 能解释 log-rank、Wilcoxon、Peto-Peto 的权重差异及选择依据。
- [ ] 能说明为什么曲线不交叉是比例风险的必要非充分条件。
- [ ] 能解释分层检验和趋势检验各自解决什么问题。
- [ ] 知道中位数"未达到"时应该怎么报告。

---

> **下一讲**：[第 3 章　Cox 回归模型](03-cox.html) —— 从"比较两组"到"同时调整多个协变量"。
