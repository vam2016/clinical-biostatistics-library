# 第 3 章　Cox 回归模型

## 学习目标

读完这一讲，你应该能够：

1. 写出 Cox 比例风险模型，说明它为什么**没有常数项**、基线风险 $h_0(t)$ 对应的是哪一类个体，以及"半参数"三个字具体指什么；
2. 把一个因子、一个交互作用、一个"因子 × 变量"混合项翻译成指示变量，数清每一项占几个自由度，并识别过参数化；
3. 从条件概率出发推导偏似然，说明为什么基线风险会被约掉、为什么只有死亡时间的**次序**进入推断；
4. 区分 Breslow、Efron 与 Cox 精确三种结（ties）的处理，知道本书全部结果用的是 Breslow，并能估计近似的好坏；
5. 由 $\hat\beta$ 和 $\mathrm{se}(\hat\beta)$ 构造风险比及其置信区间，解释 Wald 检验在什么情况下不可靠；
6. 用 $-2\log\hat L$ 的差做嵌套模型的似然比检验，用 AIC/BIC 比较非嵌套模型，并按四步策略做变量选择；
7. 说清 lasso 的惩罚似然、为什么要标准化、为什么 lasso 之后通常不给标准误；
8. 用分数多项式检验和建模非线性，知道它比"分组因子"和"高阶多项式"好在哪里；
9. 解释因子各水平之间、含交互作用时各组合之间的风险比，包括非基线水平对比的方差公式；
10. 估计基线风险、基线生存函数与个体生存函数，构造风险校正生存函数，并说明它与 KM 估计的差别从哪里来；
11. 计算并解释 c 统计量、Gönen–Heller $K$、$D$、$R_P^2$、$R_D^2$、$R_W^2$，以及时间依赖 ROC 与 AUC；
12. 证明（在适当的结处理下）比例风险模型的得分检验就是 log-rank 检验。

## 先修检查

- 第 1 讲的删失、风险函数 $h(t)$、累积风险 $H(t)$、$S(t)=\exp\{-H(t)\}$；
- 第 2 讲的风险集、Kaplan-Meier、log-rank 检验的 $U_L$ 与 $V_L$；
- 多元线性回归的矩阵写法、指示变量（哑变量）编码；
- 极大似然：对数似然、得分向量、观测信息矩阵、Wald 检验；
- 卡方分布：自由度等于被检验的参数个数，$\chi^2_1=Z^2$。

---

## 3.1 为什么直接对风险函数建模

第 2 章的方法只回答"这一组人活得怎么样""两组有没有差别"。医学研究几乎总要多问一步：**在同时考虑年龄、性别、分期、治疗之后**，某个变量的效应还有多大？

对生存数据建模有两个目的：

| 目的 | 产出 |
|---|---|
| **解释** | 哪个（些）变量影响风险，效应多大，方向如何 |
| **预测** | 给定协变量，估计个体的风险函数、生存函数、中位生存时间 |

Cox 模型的巧妙之处在于：**这两件事可以分开做**。估计回归系数 $\beta$ 时完全不需要知道基线风险 $h_0(t)$ 的形状；只有在需要预测个体生存曲线时，才回头估计 $h_0(t)$。这是本章 3.3 与 3.10 两节分开的原因。

### 3.1.1 两组比较：比例风险模型

设标准治疗组与新治疗组在时刻 $t$ 的风险分别为 $h_S(t)$ 与 $h_N(t)$。最简单的模型是

$$
h_N(t)=\psi\,h_S(t),\qquad t\geqslant 0 \tag{3.1}
$$

$\psi$ 是常数，称为**相对风险**或**风险比**（hazard ratio, HR）。$\psi<1$ 说明新治疗风险更低；$\psi>1$ 说明新治疗更差。

(3.1) 有两个直接推论：

1. **两条风险曲线形状相同，只差一个倍数**。因此两组生存曲线**不会相交**——这是一条必要但不充分的比例风险判据（第 2 章 2.6.5 节、第 4 章会再讨论）。
2. 取对数后 $\log h_N(t)-\log h_S(t)=\log\psi$ 是常数，即**对数风险差在时间上恒定**。

因为 $\psi>0$，令 $\psi=e^{\beta}$ 很方便：$\beta=\log\psi$ 可取任意实数。若 $X$ 是指示变量（标准治疗 $X=0$，新治疗 $X=1$），第 $i$ 个个体的模型就是

$$
h_i(t)=e^{\beta x_i}h_0(t) \tag{3.2}
$$

这里 $h_0(t)=h_S(t)$，即 $x=0$ 那组人的风险函数。

> **术语提醒**：中文文献里 "hazard ratio" 译作**风险比**，但这里的 "hazard" 是瞬时风险率，不是概率。HR = 2 不表示"死亡概率翻倍"，而是"任一时刻的瞬时死亡强度是对方的 2 倍"。在风险不高、时间不长时，累积死亡概率近似按同样倍数变化；时间一长，$S_1(t)=\{S_0(t)\}^{2}$，差距会远大于 2 倍。这一点在下面的交互图里可以直接看到。

### 3.1.2 一般比例风险模型

把 (3.2) 推广到 $p$ 个解释变量。记第 $i$ 个个体的协变量向量为 $\boldsymbol x_i=(x_{1i},\dots,x_{pi})'$，模型为

$$
h_i(t)=\exp(\beta_1x_{1i}+\beta_2x_{2i}+\cdots+\beta_px_{pi})\,h_0(t) \tag{3.3}
$$

其中 $h_0(t)$ 是**所有解释变量都取零**的个体的风险函数，称为**基线风险函数**（baseline hazard）。线性组合

$$
\eta_i=\beta_1x_{1i}+\cdots+\beta_px_{pi}=\boldsymbol\beta'\boldsymbol x_i
$$

称为模型的**线性组件**，也叫第 $i$ 个个体的**风险评分**（risk score）或**预后指数**（prognostic index）。等价写法是

$$
\log\left\{\frac{h_i(t)}{h_0(t)}\right\}=\beta_1x_{1i}+\cdots+\beta_px_{pi}
$$

即"对数相对风险是协变量的线性函数"。

三个必须记住的性质：

1. **没有常数项**。若硬加一个 $\beta_0$，它会被吸收进基线：$\exp(\beta_0)h_0(t)$ 仍然是某个基线风险函数。模型里再加截距就是过参数化。这也是为什么软件输出的 Cox 模型没有 intercept。
2. **$h_0(t)$ 的形式不作任何假设**。它可以是常数、递增、递减、先升后降，甚至不连续。对生存时间的分布也不作假设——所以 Cox 模型是**半参数模型**（semi-parametric）：线性组件是参数的，基线是非参数的。
3. **$\exp(\beta_j)$ 是"其他变量固定时"的风险比**。因为
   $$
   \frac{h_i(t)}{h_{i'}(t)}=\exp\{\beta_j(x_{ji}-x_{ji'})\}
   $$
   与 $t$ 无关，也与 $h_0(t)$ 无关。这正是"比例风险"的含义，也是 Cox 模型能绕开 $h_0(t)$ 的根本原因。

> **作者的观点**：Collett 强调，$h_0(t)$ 对应"所有协变量为零"的个体，这个个体在现实中往往不存在（年龄 0 岁、Bun 为 0）。所以基线风险的数值本身通常没有临床意义，只有**相对**量才有意义。3.10 节估计出的 $\hat h_0(t)$ 主要是为了构造个体生存曲线，而不是为了报告"基线病人"的风险。

### 交互演示：比例风险的几何

下面的图把 (3.1) 画出来。左图是风险函数，右图是生存函数。拖动 $\beta$，观察两件事：两条风险曲线**始终成比例**；两条生存曲线是**幂关系** $S_1(t)=\{S_0(t)\}^{e^\beta}$，而不是简单相乘。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.1　比例风险模型：风险曲线与生存曲线</p>
    <p class="viz-sub">基线风险取 $h_0(t)=0.02e^{0.02t}$（教学用的假想基线，不是原书数据）。拖动滑块改变 $\beta=\log\psi$。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:260px">
        <label for="ph-beta">$\beta=\log\psi$ <output id="ph-beta-out">0.70</output></label>
        <input type="range" id="ph-beta" min="-1.5" max="1.5" step="0.05" value="0.7">
      </div>
    </div>
    <div style="display:grid;grid-template-columns:1fr 1fr;gap:18px">
      <div id="ph-haz"></div>
      <div id="ph-surv"></div>
    </div>
    <div class="viz-readout" id="ph-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>对照组（$x=0$）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>暴露组（$x=1$）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var hostH = document.getElementById("ph-haz");
    var hostS = document.getElementById("ph-surv");
    if (!hostH) return;
    var slider = document.getElementById("ph-beta");
    var out = document.getElementById("ph-beta-out");
    var readout = document.getElementById("ph-readout");

    // 基线：h0(t) = 0.02 exp(0.02 t)，S0(t) = exp(-(exp(0.02 t) - 1))
    function h0(t) { return 0.02 * Math.exp(0.02 * t); }
    function S0(t) { return Math.exp(-(Math.exp(0.02 * t) - 1)); }

    function draw() {
      var beta = parseFloat(slider.value);
      var psi = Math.exp(beta);
      out.textContent = beta.toFixed(2) + "（HR = " + psi.toFixed(2) + "）";

      var ts = [];
      for (var t = 0; t <= 60.001; t += 1) ts.push(t);

      hostH.innerHTML = "";
      var ch = new window.Surv.Chart(hostH, {
        height: 280, margin: { top: 18, right: 18, bottom: 44, left: 56 },
        xDomain: [0, 60], yDomain: [0, 0.14], xTicks: 6, yTicks: 5,
        xLabel: "时间 t（月）", yLabel: "h(t)",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(3); },
      });
      ch.setScales([0, 60], [0, 0.14]).axes();
      ch.line(ts.map(function (t) { return [t, h0(t)]; }), { color: "var(--series-1)", width: 2.2 });
      ch.line(ts.map(function (t) { return [t, psi * h0(t)]; }), { color: "var(--series-2)", width: 2.2 });
      ch.label(52, h0(52) * psi * 0.55, "×" + psi.toFixed(2), { color: "var(--series-2)", anchor: "end" });

      hostS.innerHTML = "";
      var cs = new window.Surv.Chart(hostS, {
        height: 280, margin: { top: 18, right: 18, bottom: 44, left: 56 },
        xDomain: [0, 60], yDomain: [0, 1.02], xTicks: 6, yTicks: 5,
        xLabel: "时间 t（月）", yLabel: "S(t)",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); },
      });
      cs.setScales([0, 60], [0, 1.02]).axes();
      cs.line(ts.map(function (t) { return [t, S0(t)]; }), { color: "var(--series-1)", width: 2.2 });
      cs.line(ts.map(function (t) { return [t, Math.pow(S0(t), psi)]; }), { color: "var(--series-2)", width: 2.2 });
      cs.hline(0.5, { dash: "3 4" });

      var med0 = null, med1 = null;
      for (var u = 0; u <= 60; u += 0.1) {
        if (med0 === null && S0(u) < 0.5) med0 = u;
        if (med1 === null && Math.pow(S0(u), psi) < 0.5) med1 = u;
      }
      readout.innerHTML =
        '<span><span class="k">风险比</span><b>' + psi.toFixed(3) + '</b></span>' +
        '<span><span class="k">$S_1(40)$</span><b>' + Math.pow(S0(40), psi).toFixed(3) + '</b></span>' +
        '<span><span class="k">$S_0(40)$</span><b>' + S0(40).toFixed(3) + '</b></span>' +
        '<span><span class="k">中位生存（对照 / 暴露）</span><b>' + med0.toFixed(0) + ' / ' + med1.toFixed(0) + ' 月</b></span>';
    }
    slider.addEventListener("input", draw);
    draw();
    hostH.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

1. 左图两条曲线的**比值**始终等于 $e^\beta$。把 $\beta$ 从 0.7 调到 0.0，两条曲线重合；调到 1.0，暴露组风险是对照组的 2.72 倍。
2. 右图两条曲线**从不相交**。$S_1=\{S_0\}^{e^\beta}$ 意味着 HR 越大，生存曲线下降得越"陡"，且差距随时间**扩大**。
3. 中位生存时间之比**不等于** HR 的倒数。HR 是瞬时量，中位数是累积量；只有当基线风险为常数（指数分布）时，两者才有 $m_1/m_0=1/\psi$ 的简单关系。本例基线递增，所以中位数之比小于 $1/\psi$。

> **易错点**：把 HR = 0.5 解释成"生存时间延长一倍"。正确说法是"任一时刻的瞬时死亡风险是对照组的一半"；对应的中位生存时间延长多少，取决于基线风险形状。

---

## 3.2 线性组件：变量、因子、交互作用

风险函数依赖的解释变量分两类：

- **数值变量**（variates）：取值有数值意义，如年龄、血红蛋白、肿瘤大小；
- **因子**（factors）：取有限个**水平**（levels）的分类变量，如性别（2 水平）、年龄组（3 水平）、Gleason 分级（有序多水平）。

### 3.2.1 数值变量

最简单：每个变量一个系数。

$$
h_i(t)=\exp(\beta_1x_{1i}+\beta_2x_{2i})h_0(t)
$$

此时基线风险对应"两个变量都取 0"的个体。如果 0 没有实际意义（比如年龄），可以中心化：用 $(\text{Age}-60)$ 代替 Age，基线就对应 60 岁的人。**中心化不改变 $\beta$ 的估计和标准误，只改变 $h_0(t)$ 的解释**——这一点在 3.10 节估计基线时会用到。

### 3.2.2 因子：$a-1$ 个指示变量

设因子 A 有 $a$ 个水平。若给每个水平一个效应 $\alpha_j$，模型是

$$
h_i(t)=\exp(\alpha_j)h_0(t)\quad\text{（第 }i\text{ 个个体属于水平 }j\text{）}
$$

但 $h_0(t)$ 已经定义为"所有解释变量为零"的个体，而因子不可能同时属于所有水平。于是必须约束一个 $\alpha_j=0$。通常取第一水平为**基线水平**：

$$
\alpha_1=0
$$

这样 $h_0(t)$ 就是 A 处于第一水平者的风险函数。实现方式是定义 $a-1$ 个指示变量 $X_2,\dots,X_a$：

| A 的水平 | $X_2$ | $X_3$ | $\cdots$ | $X_a$ |
|---|---|---|---|---|
| 1（基线） | 0 | 0 | $\cdots$ | 0 |
| 2 | 1 | 0 | $\cdots$ | 0 |
| 3 | 0 | 1 | $\cdots$ | 0 |
| $\vdots$ | $\vdots$ | $\vdots$ | | $\vdots$ |
| $a$ | 0 | 0 | $\cdots$ | 1 |

模型中的项 $\alpha_j$ 被 $\alpha_2x_2+\cdots+\alpha_ax_a$ 替代。因子 A 因此占 **$a-1$ 个自由度**，$\exp(\alpha_j)$ 是水平 $j$ 相对于水平 1 的风险比。

> **必须记住**：$\alpha_j$ 的数值**依赖于基线水平的选择**。换一个基线，所有 $\alpha_j$ 都变，但水平之间的**对比**（$\alpha_j-\alpha_k$）不变。软件输出里因子的第一个水平就是基线，所以建模前要明确因子水平的顺序（R 里用 `factor(x, levels=...)`，SAS 里用 `ref=`）。

### 3.2.3 交互作用

若 A 的效应随 B 的水平而变，称 A 与 B 存在**交互作用**。A（$a$ 水平）与 B（$b$ 水平）的交互项记作 $(\alpha\beta)_{jk}$，它占

$$
(a-1)(b-1)
$$

个自由度。实现方式是把两组指示变量**相乘**：若 $U_j$ 是 A 的指示变量、$V_k$ 是 B 的指示变量，则 $U_jV_k$ 就是交互项的指示变量。当 $j=1$ 或 $k=1$ 时它恒为 0，所以只剩下 $(a-1)(b-1)$ 个非平凡乘积。

例如 A 有 2 水平、B 有 3 水平，交互项只有 $(\alpha\beta)_{22}$ 与 $(\alpha\beta)_{23}$ 两个参数：

$$
(\alpha\beta)_{22}u_2v_2+(\alpha\beta)_{23}u_2v_3
$$

> **层级原则**（hierarchic principle）：交互项只能在相应的主效应都已入模时才解释为"交互作用"。若模型含 $(\alpha\beta)_{jk}$ 却不含 $\alpha_j$，那么 $(\alpha\beta)_{jk}$ 实际表示的是"B 嵌套于 A"的效应；若两个主效应都不含，它表示的是单元格效应。不满足层级性的模型极难解释，3.6 节还会回到这一点。

### 3.2.4 混合项：因子 × 数值变量

如果某个数值变量 $X$ 的系数随因子 A 的水平而变，就需要**混合项** $\alpha_jx$。做法同样是把指示变量乘以 $X$。

关键细节：若沿用"第一水平全零"的编码，则 A 第一水平者的 $x$ 系数为 0——这显然不对。所以**必须同时纳入 $X$ 本身**：

$$
\beta x+\alpha_2'(u_2x)+\alpha_3'(u_3x)
$$

于是三个水平上 $x$ 的系数分别是 $\beta$、$\beta+\alpha_2'$、$\beta+\alpha_3'$。如果漏掉 $\beta x$，第一水平就没有任何关于 $X$ 的信息。

另一种写法是给 A 定义 $a$ 个"一热"指示变量 $Z_1,\dots,Z_a$（属于水平 $j$ 时 $Z_j=1$），直接纳入 $a$ 个乘积 $Z_jX$，系数就是各水平的斜率。但若同时纳入 $X$ 和这 $a$ 个乘积，就有 $a+1$ 个参数而只有 $a$ 个可识别量——**过参数化**。解决办法仍是令其中一个为零，等价于回到前一种编码。

> **教学补充**：R 里写 `x * factor(A)` 会同时给出 `x`、`factor(A)` 和 `x:factor(A)`，正好满足层级原则；写 `x:factor(A)` 只给交互（等价于 $a$ 个斜率、没有公共斜率），也能拟合，但解释不同。看到软件输出时先确认它用的是哪一种。

### 交互演示：编码实验室

下面的表把同一组数据用三种编码拟合，系数完全不同，但**拟合的风险函数完全相同**。切换编码，观察哪些数字变了、哪些没变。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.2　同一模型、三种编码：系数变了，拟合不变</p>
    <p class="viz-sub">肾上腺样瘤数据（36 例，32 个事件），模型只含年龄组因子。三种编码给出相同的 −2logL 与相同的三组风险。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn on" data-code="ref">&lt;60 为基线</button>
        <button class="btn" data-code="ref2">60–70 为基线</button>
        <button class="btn" data-code="sum">和为零编码</button>
      </div>
    </div>
    <div id="code-table"></div>
    <div class="viz-readout" id="code-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("code-table");
    if (!host) return;
    var readout = document.getElementById("code-readout");
    var rows = window.SurvData.hypernephroma;
    var fit = window.Surv.coxFit(rows.map(function (r) {
      return { time: r.time, status: r.status, A2: r.agegp === 2 ? 1 : 0, A3: r.agegp === 3 ? 1 : 0 };
    }), ["A2", "A3"], { ties: "breslow" });
    var b2 = fit.beta[0], b3 = fit.beta[1];
    var v2 = fit.cov[0][0], v3 = fit.cov[1][1], c23 = fit.cov[0][1];
    var se = function (v) { return Math.sqrt(Math.max(v, 0)); };
    var mode = "ref";

    function fmt(x) { return (x >= 0 ? " " : "") + x.toFixed(3); }
    function cell(x) { return "<td style='text-align:right;font-variant-numeric:tabular-nums'>" + fmt(x) + "</td>"; }
    function cellSe(x) { return "<td style='text-align:right;color:var(--ink-3);font-variant-numeric:tabular-nums'>(" + x.toFixed(3) + ")</td>"; }

    function draw() {
      var html = "";
      if (mode === "ref") {
        html = "<div class='table-wrap'><table><thead><tr><th>年龄组</th><th>指示变量</th><th>系数</th><th>se</th><th>相对 &lt;60 的 HR</th></tr></thead><tbody>" +
          "<tr><td>&lt;60</td><td>基线</td>" + cell(0) + cellSe(0) + "<td style='text-align:right'>1.000</td></tr>" +
          "<tr><td>60–70</td><td>A<sub>2</sub></td>" + cell(b2) + cellSe(Math.sqrt(v2)) + "<td style='text-align:right'>" + Math.exp(b2).toFixed(3) + "</td></tr>" +
          "<tr><td>&gt;70</td><td>A<sub>3</sub></td>" + cell(b3) + cellSe(Math.sqrt(v3)) + "<td style='text-align:right'>" + Math.exp(b3).toFixed(3) + "</td></tr>" +
          "</tbody></table></div>";
        readout.innerHTML = "<span><span class='k'>−2logL</span><b>" + (-2 * fit.ll).toFixed(3) + "</b></span>" +
          "<span><span class='k'>60–70 vs &lt;60</span><b>HR = " + Math.exp(b2).toFixed(2) + "</b></span>" +
          "<span><span class='k'>&gt;70 vs &lt;60</span><b>HR = " + Math.exp(b3).toFixed(2) + "</b></span>";
      } else if (mode === "ref2") {
        // 以 60-70 为基线：新系数 = 原系数之差
        var a1 = -b2, a3 = b3 - b2;
        var va1 = v2, va3 = v2 + v3 - 2 * c23, c13 = c23 - v2;
        html = "<div class='table-wrap'><table><thead><tr><th>年龄组</th><th>指示变量</th><th>系数</th><th>se</th><th>相对 60–70 的 HR</th></tr></thead><tbody>" +
          "<tr><td>&lt;60</td><td>B<sub>1</sub></td>" + cell(a1) + cellSe(Math.sqrt(va1)) + "<td style='text-align:right'>" + Math.exp(a1).toFixed(3) + "</td></tr>" +
          "<tr><td>60–70</td><td>基线</td>" + cell(0) + cellSe(0) + "<td style='text-align:right'>1.000</td></tr>" +
          "<tr><td>&gt;70</td><td>B<sub>3</sub></td>" + cell(a3) + cellSe(Math.sqrt(va3)) + "<td style='text-align:right'>" + Math.exp(a3).toFixed(3) + "</td></tr>" +
          "</tbody></table></div>";
        readout.innerHTML = "<span><span class='k'>−2logL（不变）</span><b>" + (-2 * fit.ll).toFixed(3) + "</b></span>" +
          "<span><span class='k'>&gt;70 vs 60–70</span><b>HR = " + Math.exp(a3).toFixed(2) + "</b></span>" +
          "<span><span class='k'>se（对比）</span><b>" + Math.sqrt(va3).toFixed(3) + "</b></span>";
      } else {
        // 和为零编码：alpha1 + alpha2 + alpha3 = 0，且 alpha2-alpha1 = b2、alpha3-alpha1 = b3
        // 解出 alpha1 = -(b2+b3)/3，alpha2 = b2 + alpha1，alpha3 = b3 + alpha1
        var a1 = -(b2 + b3) / 3;
        var a2 = b2 + a1, a3 = b3 + a1;
        var va1 = (v2 + v3 + 2 * c23) / 9;
        var va2 = v2 + va1 - 2 * (v2 + c23) / 3;
        var va3 = v3 + va1 - 2 * (v3 + c23) / 3;
        html = "<div class='table-wrap'><table><thead><tr><th>年龄组</th><th>系数 α（和为零）</th><th>se</th><th>相对 &lt;60 的 HR</th></tr></thead><tbody>" +
          "<tr><td>&lt;60</td>" + cell(a1) + cellSe(Math.sqrt(va1)) + "<td style='text-align:right'>1.000</td></tr>" +
          "<tr><td>60–70</td>" + cell(a2) + cellSe(Math.sqrt(va2)) + "<td style='text-align:right'>" + Math.exp(b2).toFixed(3) + "</td></tr>" +
          "<tr><td>&gt;70</td>" + cell(a3) + cellSe(Math.sqrt(va3)) + "<td style='text-align:right'>" + Math.exp(b3).toFixed(3) + "</td></tr>" +
          "</tbody></table></div>";
        readout.innerHTML = "<span><span class='k'>−2logL（不变）</span><b>" + (-2 * fit.ll).toFixed(3) + "</b></span>" +
          "<span><span class='k'>约束</span><b>α₁+α₂+α₃ = 0（α₂−α₁ = " + (a2 - a1).toFixed(3) + "）</b></span>" +
          "<span><span class='k'>HR 与第一种编码相同</span><b>1.000 / " + Math.exp(b2).toFixed(2) + " / " + Math.exp(b3).toFixed(2) + "</b></span>";
      }
      host.innerHTML = html;
    }
    document.querySelectorAll("[data-code]").forEach(function (btn) {
      btn.addEventListener("click", function () {
        mode = btn.getAttribute("data-code");
        document.querySelectorAll("[data-code]").forEach(function (b) { b.classList.toggle("on", b === btn); });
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

**观察要点**：

1. 三种编码下 $60\text{–}70$ 与 $>70$ 的 HR 都是 1.093 与 4.328（相对 $<60$）——**模型拟合完全一样**，$-2\log\hat L=172.172$ 也完全一样。
2. 变的是系数的**含义**：第一种是"相对 $<60$"，第二种是"相对 $60\text{–}70$"，第三种是"相对总平均"。
3. 第二种编码下 $>70$ vs $60\text{–}70$ 的系数是 $1.465-0.089=1.376$，其标准误**不是** $\sqrt{0.420^2+0.578^2}=0.715$，而要用协方差：
   $$
   \mathrm{se}=\sqrt{0.420^2+0.578^2-2\times0.070}=0.609
   $$
   这就是 3.9.2 节要讲的对比方差公式。忽略协方差会**高估**这个对比的标准误（这里从 0.609 虚增到 0.715），从而低估显著性。

---

## 3.3 偏似然

### 3.3.1 为什么可以只比较"谁先死"

把 $n$ 个观测生存时间排序，得到 $r$ 个**互不相同**的死亡时间

$$
t_{(1)}<t_{(2)}<\cdots<t_{(r)}
$$

$t_{(j)}$ 时刻仍存活且未删失的个体集合记为 $R(t_{(j)})$，称为**风险集**（risk set）。

Cox (1972) 的关键论证是：**相邻死亡时间之间的间隔不提供关于 $\beta$ 的信息**。理由很直接：$h_0(t)$ 的形式完全未指定，所以完全可以让 $h_0(t)$ 在没有死亡发生的区间内取任意小的值——数据无法区分"风险很低"和"风险为零"。因此，间隔的长度与 $\beta$ 无关。

能提供信息的只有：**在 $t_{(j)}$ 发生死亡的那些人当中，为什么偏偏是他死了，而不是风险集里的其他人？** 于是考虑条件概率

$$
\mathrm{P}\big(\text{协变量为 }\boldsymbol x_{(j)}\text{ 的个体死于 }t_{(j)}\ \big|\ \text{在 }t_{(j)}\text{ 恰好有一次死亡}\big)
$$

用条件概率定义展开，分子是该个体在 $t_{(j)}$ 死亡的概率，分母是风险集内所有个体在 $t_{(j)}$ 死亡的概率之和。把区间 $(t_{(j)},t_{(j)}+\delta t)$ 上的死亡概率除以 $\delta t$ 再令 $\delta t\to0$，就得到风险之比：

$$
\frac{h_i(t_{(j)})}{\sum_{l\in R(t_{(j)})}h_l(t_{(j)})}
=\frac{\exp(\boldsymbol\beta'\boldsymbol x_{(j)})\,h_0(t_{(j)})}{\sum_{l\in R(t_{(j)})}\exp(\boldsymbol\beta'\boldsymbol x_l)\,h_0(t_{(j)})}
=\frac{\exp(\boldsymbol\beta'\boldsymbol x_{(j)})}{\sum_{l\in R(t_{(j)})}\exp(\boldsymbol\beta'\boldsymbol x_l)}
$$

**$h_0(t_{(j)})$ 被约掉了。** 这就是 Cox 模型不需要指定基线风险的原因，也是"偏"似然的来源：它只是完整似然的一个因子，丢弃了不携带 $\beta$ 信息的部分。

把 $r$ 个死亡时间上的条件概率相乘：

$$
L(\boldsymbol\beta)=\prod_{j=1}^{r}\frac{\exp(\boldsymbol\beta'\boldsymbol x_{(j)})}{\sum_{l\in R(t_{(j)})}\exp(\boldsymbol\beta'\boldsymbol x_l)} \tag{3.4}
$$

用全部 $n$ 个观测（含删失）写，令 $\delta_i=1$ 表示事件、$0$ 表示删失：

$$
L(\boldsymbol\beta)=\prod_{i=1}^{n}\left\{\frac{\exp(\boldsymbol\beta'\boldsymbol x_i)}{\sum_{l\in R(t_i)}\exp(\boldsymbol\beta'\boldsymbol x_l)}\right\}^{\delta_i} \tag{3.5}
$$

$$
\log L(\boldsymbol\beta)=\sum_{i=1}^{n}\delta_i\left\{\boldsymbol\beta'\boldsymbol x_i-\log\sum_{l\in R(t_i)}\exp(\boldsymbol\beta'\boldsymbol x_l)\right\} \tag{3.6}
$$

三个结构性事实：

1. **删失个体从不出现在分子中，但会出现在它删失时刻之前的风险集里**。所以删失不提供"谁死"的信息，但提供了"谁还在风险中"的信息——这正是 KM 与 Cox 的共同逻辑。
2. **只有死亡时间的次序进入似然**。把最大的生存时间从 100 改成 200，只要次序不变，$\hat\beta$ 不变。Cox 模型对时间尺度是"秩不变"的。
3. **$\hat\beta$ 最大化的是偏似然，不是完整似然**。但标准的极大似然理论（附录 A）可以原样搬过来：得分向量、观测信息矩阵、似然比检验的卡方分布都成立。这不是显然的，Cox (1975) 给出了论证。

> **例（五个个体）**：个体 1–5 的观测时间为 $5,\ 6.5^*,\ 3,\ 8,\ 4^*$（星号表示删失）。三个死亡时间是 $t_{(1)}=3$（个体 3）、$t_{(2)}=5$（个体 1）、$t_{(3)}=8$（个体 4）。风险集分别是
> $$R(t_{(1)})=\{1,2,3,4,5\},\quad R(t_{(2)})=\{1,2,4\},\quad R(t_{(3)})=\{4\}$$
> 记 $\psi(i)=\exp(\boldsymbol\beta'\boldsymbol x_i)$，偏似然为
> $$\frac{\psi(3)}{\psi(1)+\psi(2)+\psi(3)+\psi(4)+\psi(5)}\times\frac{\psi(1)}{\psi(1)+\psi(2)+\psi(4)}\times\frac{\psi(4)}{\psi(4)}$$
> 最后一项恒等于 1——**最后一个风险集里只剩一个人时，这次死亡不提供任何关于 $\beta$ 的信息**。这个例子里真正有信息量的只有前两个死亡时间。样本小的时候，有效信息量可能远小于事件数。

### 交互演示：风险集与偏似然

下图把上例画出来。选一个死亡时间，看风险集是哪几个人；拖动 $\beta$，看偏似然怎样变化。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.3　偏似然的构造：风险集、条件概率与对数似然曲线</p>
    <p class="viz-sub">5 个个体的教学数据（协变量取值为教学假设，不是原书数据）。实心点为死亡，竖线为删失。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:240px">
        <label for="pl-beta">$\beta$ <output id="pl-beta-out">0.00</output></label>
        <input type="range" id="pl-beta" min="-2" max="3" step="0.02" value="0">
      </div>
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn on" data-t="3">$t_{(1)}=3$</button>
        <button class="btn" data-t="5">$t_{(2)}=5$</button>
        <button class="btn" data-t="8">$t_{(3)}=8$</button>
      </div>
    </div>
    <div id="pl-timeline"></div>
    <div id="pl-curve"></div>
    <div class="viz-readout" id="pl-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var hostT = document.getElementById("pl-timeline");
    var hostC = document.getElementById("pl-curve");
    if (!hostT) return;
    var slider = document.getElementById("pl-beta");
    var out = document.getElementById("pl-beta-out");
    var readout = document.getElementById("pl-readout");

    // 个体：时间、状态、协变量（教学假设）
    var ind = [
      { id: 1, t: 5, d: 1, x: 1.0 },
      { id: 2, t: 6.5, d: 0, x: -0.5 },
      { id: 3, t: 3, d: 1, x: 0.5 },
      { id: 4, t: 8, d: 1, x: -1.0 },
      { id: 5, t: 4, d: 0, x: 0.0 },
    ];
    var deaths = [3, 5, 8];
    var curT = 3;

    function riskSet(t) { return ind.filter(function (r) { return r.t >= t; }); }
    function logL(b) {
      var s = 0;
      for (var k = 0; k < deaths.length; k++) {
        var t = deaths[k];
        var R = riskSet(t);
        var num = 0, den = 0;
        for (var i = 0; i < R.length; i++) {
          den += Math.exp(b * R[i].x);
          if (R[i].t === t && R[i].d === 1) num += b * R[i].x;
        }
        s += num - Math.log(den);
      }
      return s;
    }
    function termAt(t, b) {
      var R = riskSet(t);
      var num = 0, den = 0;
      for (var i = 0; i < R.length; i++) {
        den += Math.exp(b * R[i].x);
        if (R[i].t === t && R[i].d === 1) num += Math.exp(b * R[i].x);
      }
      return num / den;
    }

    function draw() {
      var b = parseFloat(slider.value);
      out.textContent = b.toFixed(2);

      // ---- 时间线 ----
      hostT.innerHTML = "";
      var c = new window.Surv.Chart(hostT, {
        height: 260, margin: { top: 20, right: 30, bottom: 44, left: 62 },
        xDomain: [0, 9], yDomain: [0.3, 5.7], xTicks: 6, yTicks: 5,
        xLabel: "时间", yLabel: "个体",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return String(Math.round(6 - v)); },
      });
      c.setScales([0, 9], [0.3, 5.7]).axes();

      // 当前风险集的高亮带
      var R = riskSet(curT);
      c.vline(curT, { color: "var(--series-2)", dash: "4 3" });

      ind.forEach(function (r) {
        var y = 5 - (r.id - 1);
        var inR = R.indexOf(r) >= 0;
        c.line([[0, y], [r.t, y]], {
          color: inR ? "var(--series-2)" : "var(--line-strong)",
          width: inR ? 3 : 1.4,
          opacity: inR ? 1 : 0.55,
        });
        if (r.d === 1) {
          c.dots([[r.t, y]], { color: inR ? "var(--series-2)" : "var(--ink-3)", r: 5 });
        } else {
          c.censor([[r.t, y]], { color: inR ? "var(--series-2)" : "var(--ink-3)", h: 6 });
        }
        c.label(0.15, y, "个体 " + r.id + "（x = " + r.x.toFixed(1) + "）", { anchor: "start", dx: 2, dy: -7 });
      });

      // ---- 似然曲线 ----
      hostC.innerHTML = "";
      var pts = [];
      for (var u = -2; u <= 3.0001; u += 0.02) pts.push([u, logL(u)]);
      var lo = Math.min.apply(null, pts.map(function (p) { return p[1]; }));
      var hi = Math.max.apply(null, pts.map(function (p) { return p[1]; }));
      var pad = (hi - lo) * 0.12 + 0.01;
      var c2 = new window.Surv.Chart(hostC, {
        height: 240, margin: { top: 18, right: 30, bottom: 44, left: 62 },
        xDomain: [-2, 3], yDomain: [lo - pad, hi + pad], xTicks: 6, yTicks: 5,
        xLabel: "β", yLabel: "log L(β)",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); },
      });
      c2.setScales([-2, 3], [lo - pad, hi + pad]).axes();
      c2.line(pts, { color: "var(--series-1)", width: 2.2 });
      var best = pts.reduce(function (a, p) { return p[1] > a[1] ? p : a; }, pts[0]);
      c2.dots([[best[0], best[1]]], { color: "var(--series-2)", r: 5 });
      c2.label(best[0], best[1], "β̂ = " + best[0].toFixed(2), { anchor: "start", dx: 8, dy: -8 });
      c2.vline(b, { color: "var(--series-3)", dash: "3 3" });
      c2.dots([[b, logL(b)]], { color: "var(--series-3)", r: 4.5 });

      // ---- 读数 ----
      var names = R.map(function (r) { return "个体 " + r.id; }).join("、");
      var html = "<span><span class='k'>当前风险集 R(" + curT + ")</span><b>" + names + "</b></span>" +
        "<span><span class='k'>这一项的条件概率</span><b>" + termAt(curT, b).toFixed(4) + "</b></span>" +
        "<span><span class='k'>log L(β)</span><b>" + logL(b).toFixed(3) + "</b></span>" +
        "<span><span class='k'>β̂（偏似然最大）</span><b>" + best[0].toFixed(2) + "</b></span>";
      readout.innerHTML = html;
    }

    document.querySelectorAll("[data-t]").forEach(function (btn) {
      btn.addEventListener("click", function () {
        curT = parseFloat(btn.getAttribute("data-t"));
        document.querySelectorAll("[data-t]").forEach(function (x) { x.classList.toggle("on", x === btn); });
        draw();
      });
    });
    slider.addEventListener("input", draw);
    draw();
    hostT.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

1. 选 $t_{(1)}=3$ 时风险集有 5 人；选 $t_{(2)}=5$ 时只剩 3 人（个体 3 已死、个体 5 在 4 月删失）；选 $t_{(3)}=8$ 时只剩个体 4，条件概率恒为 1，与 $\beta$ 无关。
2. 拖动 $\beta$，对数似然是一条**凹曲线**（Cox 偏似然的对数总是凹的），最大值在 $\hat\beta\approx1.7$。这个例子只有 2 个有效死亡时间，$\hat\beta$ 离 0 很远，说明**小样本下估计很不稳定**。
3. $\beta=0$ 时三项分别是 $1/5$、$1/3$、$1$，乘积 $1/15\approx0.067$——这就是"没有协变量信息"时的似然。

> **教学补充**：Cox 偏对数似然是凹函数，这一点保证了 Newton–Raphson 通常收敛到唯一最大值。但它**不是**严格凹的：若某个 $\beta_j$ 对应的协变量在风险集中单调地"越大越早死"，似然会在 $\beta_j\to\infty$ 处趋于一个上界，估计发散。这就是第 4 章要讲的分离（separation）问题，3.6 节前列腺例子中的过拟合是它的一个表现。

### 3.3.2 结（ties）：Breslow、Efron、精确

Cox 模型假设风险函数连续，因此理论上不会有相同的死亡时间。但时间总被记录到天、月、年，**取整就产生结**。例 1.2、1.3、1.4 都有结。

先处理一个相关问题：若同一时刻既有死亡又有删失，**约定删失发生在所有死亡之后**。于是该时刻的风险集包含这些删失者，似然中的处理没有歧义。

设 $t_{(j)}$ 处有 $d_j$ 个死亡，$D(t_{(j)})$ 是这 $d_j$ 个个体的集合，$\boldsymbol s_j=\sum_{l\in D(t_{(j)})}\boldsymbol x_l$ 是他们的协变量之和。三种处理：

**(1) Breslow (1974)**

$$
L(\boldsymbol\beta)=\prod_{j=1}^{r}\frac{\exp(\boldsymbol\beta'\boldsymbol s_j)}{\left\{\sum_{l\in R(t_{(j)})}\exp(\boldsymbol\beta'\boldsymbol x_l)\right\}^{d_j}} \tag{3.10}
$$

把 $d_j$ 个死亡当成"依次发生但分母不变"，等价于把每个死亡都配一个完整的风险集分母。计算最简单，是多数软件的默认，**本书全部结果都用它**。

**(2) Efron (1977)**

$$
L(\boldsymbol\beta)=\prod_{j=1}^{r}\frac{\exp(\boldsymbol\beta'\boldsymbol s_j)}{\prod_{k=1}^{d_j}\left[\sum_{l\in R(t_{(j)})}e^{\boldsymbol\beta'\boldsymbol x_l}-(k-1)d_j^{-1}\sum_{l\in D(t_{(j)})}e^{\boldsymbol\beta'\boldsymbol x_l}\right]} \tag{3.11}
$$

分母随着"已经死了几个"逐步扣掉已死者的贡献，比 Breslow 更接近精确似然。计算量仍然很小。

**(3) Cox 精确（离散模型）**

$$
L(\boldsymbol\beta)=\prod_{j=1}^{r}\frac{\exp(\boldsymbol\beta'\boldsymbol s_j)}{\sum_{l\in R(t_{(j)};d_j)}\exp(\boldsymbol\beta'\boldsymbol s_l)} \tag{3.12}
$$

分母枚举从风险集中**不放回**抽取 $d_j$ 个个体的所有 $\binom{n_j}{d_j}$ 种组合。它对应一个离散时间模型：

$$
\frac{h_i(t)}{1-h_i(t)}=\exp(\boldsymbol\beta'\boldsymbol x_i)\frac{h_0(t)}{1-h_0(t)}
$$

当时间区间宽度趋于零时，这个离散模型收敛到 (3.3)。所以 (3.12) 不是"近似"，而是在离散模型下的**恰当**似然；当 $d_j=1$ 时三式都退化为 (3.4)。

> **该用哪一个？** 本书用 Breslow，理由是"任一死亡时间上并列数目不太大时它是足够好的近似"，而且它与第 2 章的 log-rank 检验精确对应（3.14 节）。实际数据中若某个时点并列死亡很多（比如按年记录、一年内死亡几十人），Breslow 会**低估** $\beta$ 的绝对值，此时应改用 Efron。精确方法在并列很多时计算量大，现代软件仍可处理，但结果对"离散 vs 连续"的解释不同。**换方法要报告**，不能默认所有软件给的是同一个数。

### 交互演示：三种结处理

乳腺癌数据在 26 个月有**两个**阳性组妇女同时死亡。下图把这一项的三种分母画出来，并给出整份数据的三种拟合结果。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.4　同一处并列死亡，三种似然</p>
    <p class="viz-sub">乳腺癌数据（45 例，26 个事件），$t=26$ 处有 2 个死亡。曲线是这一项对 $\beta$ 的贡献；下方是整份数据的拟合。</p>
  </div>
  <div class="viz-body">
    <div id="tie-chart"></div>
    <div class="viz-readout" id="tie-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Breslow</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Efron</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>精确（离散）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("tie-chart");
    if (!host) return;
    var readout = document.getElementById("tie-readout");
    var D = window.SurvData.breast;
    var rows = D.negative.map(function (r) { return { time: r[0], status: r[1], x: 0 }; })
      .concat(D.positive.map(function (r) { return { time: r[0], status: r[1], x: 1 }; }));

    var fitB = window.Surv.coxFit(rows, ["x"], { ties: "breslow" });
    var fitE = window.Surv.coxFit(rows, ["x"], { ties: "efron" });

    // 精确似然：只有 t=26 处有并列，枚举二元子集
    var t0 = 26;
    var R = rows.filter(function (r) { return r.time >= t0; });
    var n1 = R.filter(function (r) { return r.x === 1; }).length;
    var n0 = R.length - n1;
    var Dset = rows.filter(function (r) { return r.time === t0 && r.status === 1; });
    var sD = Dset.reduce(function (s, r) { return s + r.x; }, 0);

    function exactTerm(b) {
      // C(n1,2) e^{2b} + n1 n0 e^{b} + C(n0,2)
      var den = (n1 * (n1 - 1) / 2) * Math.exp(2 * b) + n1 * n0 * Math.exp(b) + (n0 * (n0 - 1) / 2);
      return Math.exp(b * sD) / den;
    }
    function bresTerm(b) {
      var s0 = R.reduce(function (s, r) { return s + Math.exp(b * r.x); }, 0);
      return Math.exp(b * sD) / Math.pow(s0, 2);
    }
    function efronTerm(b) {
      var s0 = R.reduce(function (s, r) { return s + Math.exp(b * r.x); }, 0);
      var sd = Dset.reduce(function (s, r) { return s + Math.exp(b * r.x); }, 0);
      return Math.exp(b * sD) / (s0 * (s0 - 0.5 * sd));
    }

    // 精确方法的整份数据对数似然
    function exactLL(b) {
      var times = [];
      rows.forEach(function (r) { if (times.indexOf(r.time) < 0) times.push(r.time); });
      times.sort(function (a, c) { return a - c; });
      var ll = 0;
      times.forEach(function (t) {
        var Ds = rows.filter(function (r) { return r.time === t && r.status === 1; });
        if (!Ds.length) return;
        var RR = rows.filter(function (r) { return r.time >= t; });
        var s0 = RR.reduce(function (s, r) { return s + Math.exp(b * r.x); }, 0);
        if (Ds.length === 1) {
          ll += b * Ds[0].x - Math.log(s0);
        } else {
          ll += b * Ds.reduce(function (s, r) { return s + r.x; }, 0);
          // 只支持二元并列
          var a = RR.filter(function (r) { return r.x === 1; }).length;
          var c = RR.length - a;
          ll -= Math.log((a * (a - 1) / 2) * Math.exp(2 * b) + a * c * Math.exp(b) + (c * (c - 1) / 2));
        }
      });
      return ll;
    }
    var bestE = 0, bestLL = -1e9;
    for (var b = 0.5; b <= 1.3; b += 0.0005) {
      var v = exactLL(b);
      if (v > bestLL) { bestLL = v; bestE = b; }
    }

    var pts = [];
    for (var u = 0; u <= 1.8; u += 0.02) pts.push(u);
    // 画对数尺度：三者的绝对量级都约 4e-4，线性轴上分不开
    var series = [
      { f: function (b) { return Math.log(bresTerm(b)); }, color: "var(--series-1)" },
      { f: function (b) { return Math.log(efronTerm(b)); }, color: "var(--series-2)" },
      { f: function (b) { return Math.log(exactTerm(b)); }, color: "var(--series-3)" },
    ];
    var all = [];
    series.forEach(function (s) { pts.forEach(function (u) { all.push(s.f(u)); }); });
    var ylo = Math.min.apply(null, all), yhi = Math.max.apply(null, all);
    var pad = (yhi - ylo) * 0.08;
    ylo -= pad; yhi += pad;

    host.innerHTML = "";
    var c = new window.Surv.Chart(host, {
      height: 300, margin: { top: 20, right: 30, bottom: 46, left: 66 },
      xDomain: [0, 1.8], yDomain: [ylo, yhi], xTicks: 7, yTicks: 5,
      xLabel: "β", yLabel: "log（t = 26 处的似然项）",
      xFormat: function (v) { return v.toFixed(1); },
      yFormat: function (v) { return v.toFixed(2); },
    });
    c.setScales([0, 1.8], [ylo, yhi]).axes();
    series.forEach(function (s) {
      c.line(pts.map(function (u) { return [u, s.f(u)]; }), { color: s.color, width: 2.2 });
    });
    c.vline(0.908, { color: "var(--line-strong)", dash: "3 4" });

    readout.innerHTML =
      "<span><span class='k'>Breslow β̂（−2logL）</span><b>" + fitB.beta[0].toFixed(3) + "（" + (-2 * fitB.ll).toFixed(2) + "）</b></span>" +
      "<span><span class='k'>Efron β̂（−2logL）</span><b>" + fitE.beta[0].toFixed(3) + "（" + (-2 * fitE.ll).toFixed(2) + "）</b></span>" +
      "<span><span class='k'>精确 β̂（−2logL）</span><b>" + bestE.toFixed(3) + "（" + (-2 * bestLL).toFixed(2) + "）</b></span>" +
      "<span><span class='k'>风险集 t=26</span><b>" + R.length + " 人（阳性 " + n1 + "）</b></span>";
    host.closest("[data-viz]").__redraw = function () { init(); };
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

1. 三条曲线在 $\beta$ 较小时几乎重合，$\beta$ 越大分得越开。精确方法的分母包含 $\binom{n_1}{2}e^{2\beta}$ 项，增长最快，所以在大的 $\beta$ 处似然下降最快。
2. $\hat\beta$ 三者几乎相同（0.908 / 0.909 / 0.909），但 $-2\log\hat L$ 相差 1.4 左右。**近似误差主要落在似然值上，而不是估计值上**。这意味着：比较嵌套模型时，若两个模型用同一种结处理，差值仍然可靠；但不要拿不同软件的 $-2\log\hat L$ 绝对值直接比。
3. 这个例子只有 2 个并列死亡、风险集 38 人，Breslow 已经很好。若并列数占风险集的比例很大，差距会显著增大。

### 3.3.3 Newton–Raphson

最大化 (3.6) 通常用 Newton–Raphson。记

$$
\boldsymbol u(\boldsymbol\beta)=\frac{\partial\log L}{\partial\boldsymbol\beta},\qquad
\boldsymbol I(\boldsymbol\beta)=-\frac{\partial^2\log L}{\partial\boldsymbol\beta\,\partial\boldsymbol\beta'}
$$

$\boldsymbol u$ 称为**有效得分向量**（efficient score），$\boldsymbol I$ 称为**观测信息矩阵**。迭代公式

$$
\hat{\boldsymbol\beta}_{s+1}=\hat{\boldsymbol\beta}_s+\boldsymbol I^{-1}(\hat{\boldsymbol\beta}_s)\,\boldsymbol u(\hat{\boldsymbol\beta}_s)
$$

从 $\boldsymbol\beta_0=\mathbf 0$ 开始；当对数似然的改变量或参数改变量足够小时停止。收敛后

$$
\widehat{\mathrm{var}}(\hat{\boldsymbol\beta})\approx\boldsymbol I^{-1}(\hat{\boldsymbol\beta})
$$

对角元素的平方根就是各系数的标准误。

> **为什么从 0 开始？** $\beta=0$ 对应"所有组风险相同"，是一个有意义的参照，而且此时 $\exp(\beta'x)=1$，计算简单。Cox 偏似然是凹的，从 0 出发通常 4–8 步收敛；本书所有例子都在 10 步内收敛。

> **教学补充**：软件还会给出**得分检验**（score test，即 $\boldsymbol u(0)'\boldsymbol I^{-1}(0)\boldsymbol u(0)$）和 **Wald 检验**。三者渐近等价，小样本下可能给出不同的 P 值。3 个参数以下时差异通常不大；参数多、共线性强时，Wald 检验最不可靠（见 3.4 节）。

---

## 3.4 置信区间与 Wald 检验

### 3.4.1 系数的区间与检验

$\beta$ 的 $100(1-\alpha)\%$ 置信区间：

$$
\hat\beta\pm z_{\alpha/2}\,\mathrm{se}(\hat\beta)
$$

检验 $H_0:\beta=0$ 用

$$
Z=\frac{\hat\beta}{\mathrm{se}(\hat\beta)}\ \sim\ N(0,1)\quad\text{或}\quad Z^2\sim\chi^2_1
$$

这就是 **Wald 检验**。软件输出里每个系数后面的 P 值通常就是它。

**关键解释**：$H_0:\beta_j=0$ 是在**模型中其他所有项都存在**的条件下检验的。若 $X_1,X_2,X_3$ 同时在模型里，$\hat\beta_2/\mathrm{se}(\hat\beta_2)$ 检验的是"给定 $X_1$ 与 $X_3$，$X_2$ 是否还有用"。这与"$X_2$ 单独入模是否显著"是不同的问题。

更麻烦的是：$\hat\beta_1,\dots,\hat\beta_p$ **通常不独立**。所以"每个系数的 Wald 检验都不显著"**不能**推出"这个模型里一个变量都不需要"。若 $X_1$ 与 $X_2$ 高度相关，去掉其中一个会使另一个的系数大幅改变——两个都不显著，但去掉任意一个后剩下的那个可能变显著。这正是 3.5 节要用似然比检验比较模型的原因。

### 3.4.2 风险比的标准误

$\hat\psi=e^{\hat\beta}$ 是 $\hat\beta$ 的非线性函数，用 delta 方法：

$$
\mathrm{var}(\hat\psi)\approx \left(e^{\hat\beta}\right)^2\mathrm{var}(\hat\beta)
$$

于是

$$
\mathrm{se}(\hat\psi)=\hat\psi\,\mathrm{se}(\hat\beta) \tag{3.13}
$$

但**不要**用 $\hat\psi\pm z\,\mathrm{se}(\hat\psi)$ 构造区间。原因：$\hat\psi$ 的抽样分布是右偏的（对数正态），$\hat\beta$ 才近似正态。正确做法是

1. 在 $\log$ 尺度上算区间 $\hat\beta\pm z_{\alpha/2}\mathrm{se}(\hat\beta)$；
2. 两端取指数：$\big(e^{\hat\beta-z\,\mathrm{se}},e^{\hat\beta+z\,\mathrm{se}}\big)$。

这样得到的区间不对称（在 HR 尺度上），但覆盖率更准。

> **例 3.1（乳腺癌，续）**：拟合 $h_i(t)=e^{\beta x_i}h_0(t)$，$x=0$ 为染色阴性、$x=1$ 为阳性，Breslow 结处理。得
> $$\hat\beta=0.908,\qquad \mathrm{se}(\hat\beta)=0.501$$
> 风险比 $\hat\psi=e^{0.908}=2.480$，其标准误
> $$\mathrm{se}(\hat\psi)=2.480\times0.501=1.242$$
> $\beta$ 的 95% CI 为 $0.908\pm1.96\times0.501=(-0.074,\ 1.890)$，取指数得 HR 的 95% CI $(0.93,\ 6.62)$。区间勉强包含 1，提示有证据（但不强）表明两组生存不同。
>
> 注意 $\hat\psi$ 的标准误 1.242 相对 2.480 很大，这正是右偏分布的典型表现；用它做 $\pm$ 区间会得到下界 $2.480-1.96\times1.242=-0.95$，出现负的风险比——荒谬。这就是必须在 log 尺度上算区间的原因。

> **例 3.2（骨髓瘤，表 3.4）**：七个变量同时入模：
>
> | 变量 | $\hat\beta$ | $\mathrm{se}$ | Wald $Z$ | $P$ |
> |---|---|---|---|---|
> | 年龄 | $-0.019$ | $0.028$ | $-0.70$ | 0.49 |
> | 性别 | $-0.251$ | $0.402$ | $-0.62$ | 0.53 |
> | Bun | $0.021$ | $0.006$ | $3.51$ | $<0.001$ |
> | Ca | $0.013$ | $0.132$ | $0.10$ | 0.92 |
> | 血红蛋白 | $-0.135$ | $0.069$ | $-1.96$ | 0.050 |
> | Pcells | $-0.002$ | $0.007$ | $-0.24$ | 0.81 |
> | 蛋白 | $-0.640$ | $0.427$ | $-1.50$ | 0.133 |
>
> 只有 Bun 与 Hb 的 95% CI 不含 0。但**不能**由此断言"只有这两个变量有关"：七个估计不独立。去掉 Bun 后，其余六个的估计变成 $-0.009,-0.301,-0.036,-0.140,-0.001,-0.420$，与表 3.4 不同（虽然差别不大）。要确定子集，必须比较多个模型（3.5、3.6 节）。

> **易错点**：把 $P<0.05$ 当作"这个变量重要"，把 $P>0.05$ 当作"这个变量可以删"。Wald 检验是**条件检验**，且对共线性敏感。变量选择的正确工具是似然比检验（嵌套）或 AIC/BIC（非嵌套），不是逐个看 Wald P 值。

---

## 3.5 比较替代模型

建模过程中总要拟合若干个含不同项组合的模型，然后选一个。比较的依据是**拟合优度**，而衡量拟合优度的核心量是极大偏似然。

### 3.5.1 $-2\log\hat L$

把 $\hat{\boldsymbol\beta}$ 代回 (3.4)，得到极大偏似然 $\hat L$。$-2\log\hat L$ 有三个性质：

1. **越小的模型越好**。因为 $\hat L$ 是概率的乘积，$\hat L<1$，所以 $-2\log\hat L>0$。
2. **只能在同一个数据集内比较**。多加一个观测，$\hat L$ 就会变，绝对值没有跨数据集的含义。
3. **本身没有自由度，也不服从卡方分布**。有些书把它叫"偏差"（deviance），这不恰当：真正的偏差度量的是"与完美拟合模型的距离"，而 $-2\log\hat L$ 不是。

> **术语提醒**：$q$ 个参数、$d$ 个死亡的数据集，$-2\log\hat L$ 大约在 $O(d)$ 量级。骨髓瘤数据有 36 个事件，$-2\log\hat L$ 在 200 左右；乳腺癌 26 个事件，在 170 左右。看到 $-2\log\hat L=300$ 而事件只有 20 个，先怀疑数据或软件设置有问题。

### 3.5.2 嵌套模型的似然比检验

设模型 (1) 含 $p$ 个参数，模型 (2) 在它基础上再加 $q$ 个，即 (2) 嵌套 (1)。记两个极大偏似然为 $\hat L(1)$ 与 $\hat L(2)$。检验"额外 $q$ 个系数全为零"的统计量是

$$
-2\log\hat L(1)+2\log\hat L(2)=-2\log\left\{\frac{\hat L(1)}{\hat L(2)}\right\}\ \sim\ \chi^2_q
$$

在原假设下渐近成立，自由度等于**参数个数之差**。若观测值不显著偏大，两个模型一样好，按简约原则选简单的；若显著，说明额外的项确有必要。

> **例 3.3（乳腺癌，表 3.5）**：
>
> | 模型中的变量 | $-2\log\hat L$ |
> |---|---|
> | 无（空模型） | 173.968 |
> | $X$（染色结果） | 170.096 |
>
> 差值 $173.968-170.096=3.872$，自由度 1，$P=0.049$。刚好在 5% 水平显著。
>
> 第 2 章例 2.12 的 log-rank 检验给出 $\chi^2=3.515$（$P=0.061$）。两者相差 0.36，结论一个是"刚好显著"、一个是"差一点"。**这不是矛盾**：3.14 节会证明，当结的处理用精确似然 (3.12) 时两者严格相等；本书用 Breslow，所以有细微差别。从实际观点看，这两个 P 值给出的证据强度几乎一样，纠结于 0.049 与 0.061 的差别没有意义。

### 交互演示：似然比检验

下图把两个模型的 $-2\log\hat L$ 画在同一把尺子上，并给出 $\chi^2_q$ 的尾部面积。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.5　嵌套模型的似然比检验</p>
    <p class="viz-sub">乳腺癌数据：空模型 vs 含染色结果的模型。拖动滑块加入更多的项，观察 $-2\log\hat L$ 的下降与 P 值。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn on" data-model="0">空模型</button>
        <button class="btn" data-model="1">+ 染色结果</button>
      </div>
    </div>
    <div id="lr-chart"></div>
    <div class="viz-readout" id="lr-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("lr-chart");
    if (!host) return;
    var readout = document.getElementById("lr-readout");
    var D = window.SurvData.breast;
    var rows = D.negative.map(function (r) { return { time: r[0], status: r[1], x: 0 }; })
      .concat(D.positive.map(function (r) { return { time: r[0], status: r[1], x: 1 }; }));
    var f0 = window.Surv.coxFit(rows, [], { ties: "breslow" });
    var f1 = window.Surv.coxFit(rows, ["x"], { ties: "breslow" });
    var ll0 = -2 * f0.ll, ll1 = -2 * f1.ll;
    var lr = ll0 - ll1;
    var p = window.Surv.pchisqUpper(lr, 1);
    var mode = 0;

    function draw() {
      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 250, margin: { top: 30, right: 30, bottom: 46, left: 70 },
        xDomain: [165, 176], yDomain: [0, 2], xTicks: 6, yTicks: 2,
        xLabel: "−2 log L̂", yLabel: "",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function () { return ""; },
      });
      c.setScales([165, 176], [0, 2]).axes();
      c.hline(0.7, { color: "var(--series-1)", dash: null });
      c.dots([[ll0, 0.7]], { color: "var(--series-1)", r: 6 });
      c.label(ll0, 0.7, "空模型 " + ll0.toFixed(2), { anchor: "middle", dy: -16 });
      c.hline(1.3, { color: "var(--series-2)", dash: null });
      c.dots([[ll1, 1.3]], { color: "var(--series-2)", r: 6 });
      c.label(ll1, 1.3, "含 X " + ll1.toFixed(2), { anchor: "middle", dy: -16 });
      // 差值标注
      c.line([[ll1, 1.0], [ll0, 1.0]], { color: "var(--series-3)", width: 2 });
      c.label((ll0 + ll1) / 2, 1.0, "Δ = " + lr.toFixed(3), { anchor: "middle", dy: -8, color: "var(--series-3)" });

      readout.innerHTML =
        "<span><span class='k'>$\\Delta(-2\\log\\hat L)$</span><b>" + lr.toFixed(3) + "</b></span>" +
        "<span><span class='k'>自由度</span><b>1</b></span>" +
        "<span><span class='k'>$\\chi^2_1$ 的 P 值</span><b>" + p.toFixed(4) + "</b></span>" +
        "<span><span class='k'>结论（5%）</span><b>" + (p < 0.05 ? "拒绝：X 有必要" : "不拒绝：X 可省") + "</b></span>";
    }
    document.querySelectorAll("[data-model]").forEach(function (b) {
      b.addEventListener("click", function () {
        mode = +b.getAttribute("data-model");
        document.querySelectorAll("[data-model]").forEach(function (x) { x.classList.toggle("on", x === b); });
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

**观察要点**：

1. 两条水平线的间距就是 $\Delta(-2\log\hat L)$。加一个参数，这个量至少不会变大（似然只会升高），所以差值总是非负。
2. 差值与 $\chi^2_1$ 的分位数比较：3.84 对应 5%，6.63 对应 1%。3.872 刚过 3.84，所以 $P$ 略小于 0.05。
3. 若加的是一个**三水平因子**（占 2 个自由度），就要和 $\chi^2_2$ 比，5% 临界值是 5.99。**自由度必须数对**——这是最常见的错误。

---

## 3.6 模型选择的策略

### 3.6.1 两个不同的目标

模型选择的做法取决于研究目的：

| 目的 | 典型场景 | 策略 |
|---|---|---|
| **找出哪些变量有关** | 预后研究、探索性分析 | 所有子集比较，或四步策略 |
| **评估一个首要变量的效应** | 临床试验的治疗效应 | 先选预后变量，再把治疗效应加进去 |

对第二种情形，Collett 给的顺序是：

1. 忽略治疗效应，选出重要的预后变量（所有子集或四步策略）；
2. 把治疗效应加入模型——这样两组因预后变量分布不同而产生的差异不会被归到治疗头上；
3. 若未排除治疗与预后变量的交互作用，先检验交互，再解释治疗效应；
4. 另外拟合只含治疗效应的模型，用于对比"校正前 vs 校正后"的效应大小。

> **例 3.12（前列腺癌）** 就是这个策略的示范。只含 Treat 的模型给出 $\hat\beta=-1.978$，$\mathrm{HR}=e^{-1.978}=0.138$；加入 Size 与 Index 后 $\hat\beta=-1.113$，$\mathrm{HR}=0.329$。**校正后治疗效应从 0.14 变成 0.33**——因为 DES 组病人恰好肿瘤更小、Gleason 更低，不校正就把"预后好"误算成"治疗好"。这就是为什么随机化很重要，也是为什么观察性研究必须做校正。

### 3.6.2 层级原则

**交互项只能在主效应都已入模时解释为交互作用**。不满足层级性的模型不仅难解释，而且在变量选择中会产生奇怪的路径：删掉主效应、保留交互项，等于把交互项重新解释成嵌套效应。

实践中，变量选择程序若不加约束，经常会产出违反层级性的模型。所以**自动程序必须配合人工检查**。

### 3.6.3 所有子集、AIC 与 BIC

候选变量不多时（$p\leqslant 10$，共 $2^p\leqslant 1024$ 个组合），可以拟合所有子集。比较用：

$$
\mathrm{AIC}=-2\log\hat L+2q \tag{3.14}
$$

$$
\mathrm{BIC}=-2\log\hat L+q\log d
$$

其中 $q$ 是模型中 $\beta$ 参数的个数，$d$ 是**未删失观测数**（事件数），不是总样本量。BIC 也叫 Schwarz 贝叶斯准则（SBC）。

两者的区别：

- AIC 的惩罚是每个参数 2，与样本量无关；
- BIC 的惩罚是每个参数 $\log d$，$d>7$ 时比 2 大，所以 BIC 更偏向简单模型；
- 两者都**越小越好**，且都可以比较**非嵌套**模型；
- AIC 的目标是预测，BIC 的目标是识别"真实模型"（在候选集中）。

> **注意 BIC 里的 $d$**：本书用事件数而非样本量。理由是在 Cox 模型中，信息量主要由事件数决定，删失观测对 $\beta$ 的精度贡献很小。用 $n$ 代替 $d$ 会得到不同的 BIC，比较时要在同一数据集内保持一致。

### 3.6.4 自动选择程序及其问题

- **向前选择**：逐个加入使 $-2\log\hat L$ 下降最多的变量，直到下一个变量在预设水平上不显著。
- **向后剔除**：从全模型开始，逐个删掉使 $-2\log\hat L$ 上升最少的变量，直到下一个变量的删除会使上升超过阈值。
- **逐步法**：向前选择 + 每步之后检查已入模变量能否删除。

三个共同缺陷：

1. 只给一个子集，不给"同样好的一组子集"；
2. 结果依赖于用哪种程序、哪个停止规则；
3. 通常不考虑层级原则。

> **作者的立场**：Collett 明确说这些程序"作用有限，绝不应不加批判地使用"。他推荐下面的四步策略。

### 3.6.5 推荐的四步策略

1. **单变量筛选**：每个变量单独入模，与空模型比较 $-2\log\hat L$。
2. **联合拟合显著者**：把第 1 步显著的变量一起放入，逐个考察"删掉它"的影响；删掉后 $-2\log\hat L$ 显著上升的保留。删掉一个后，重新考察其余。
3. **回补**：第 1 步不显著、因而未进入第 2 步的变量，逐个加入第 2 步的模型；能显著降低 $-2\log\hat L$ 的保留。这可能使第 2 步的某些项变得不显著。
4. **终检**：确认模型中没有项可以在不显著增大 $-2\log\hat L$ 的情况下删除，也没有未入模的项能在加入后显著降低它。

**显著性水平**：不要机械套用 5%。Collett 建议用 **15%** 作为纳入/剔除的判据，否则选出的变量太少。第 1 步筛选用 15%–20% 也常见。这是**建模阶段的筛选**，不是最终的假设检验，所以不必控制 I 类错误；最终报告时对保留的变量给出 CI 和 P 值即可。

> **教学补充**：这套策略本质上是"人工的前向–后向混合"，但每一步都看 $-2\log\hat L$ 而不是 Wald P 值，并且强制人工检查层级性。它的优点是可解释、可复现；缺点是仍然有多重比较问题（做了很多次检验），选出的 P 值偏乐观。严谨的做法是：把变量选择过程写进分析计划，或用惩罚回归（lasso，3.7 节）并在独立数据上验证。

> **例 3.5（骨髓瘤，表 3.9）**：完整表格见下。第 1 步：Bun 使 $-2\log\hat L$ 从 215.940 降到 207.453（$\Delta=8.487$，$P=0.004$）；Hb 降到 211.068（$\Delta=4.872$，$P=0.027$）；Protein 降到 213.890（$\Delta=2.050$，$P=0.152$，在 15% 水平"几乎显著"）。暂时保留这三个。
>
> 第 2 步：Bun+Hb+Protein 的 $-2\log\hat L=200.503$。逐个删除：删 Bun 升 9.326，删 Hb 升 3.138，删 Protein 升 2.435。Protein 在 Hb 与 Bun 存在时不再必要（$\Delta=2.435$，$P\approx0.12$），剔除。
>
> 第 3 步：Hb+Bun 的 $-2\log\hat L=202.938$。删 Hb 升 4.515（$P=0.034$），删 Bun 升 8.130（$P=0.004$），都不能删。
>
> 第 4 步：把 Age、Sex、Ca、Pcells 逐个加入 Hb+Bun，$-2\log\hat L$ 的下降都不到 0.5（202.669、202.553、202.937、202.773 对 202.938），都不需要。
>
> **结论：最终模型含 Bun 与 Hb。**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.6　所有子集的 $-2\log\hat L$、AIC 与 BIC</p>
    <p class="viz-sub">骨髓瘤数据（48 例，36 个事件），七个候选变量。切换排序，表末给出当前排在最前模型的系数（se）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn on" data-sort="ll">按 −2logL</button>
        <button class="btn" data-sort="aic">按 AIC</button>
        <button class="btn" data-sort="bic">按 BIC</button>
      </div>
    </div>
    <div id="subsets-table" style="max-height:420px;overflow:auto"></div>
    <div class="viz-readout" id="subsets-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("subsets-table");
    if (!host) return;
    var readout = document.getElementById("subsets-readout");
    var names = ["age", "sex", "bun", "ca", "hb", "pcells", "protein"];
    var label = { age: "年龄", sex: "性别", bun: "Bun", ca: "Ca", hb: "Hb", pcells: "Pcells", protein: "蛋白" };
    var rows = window.SurvData.myeloma;
    var res = [];
    for (var mask = 0; mask < (1 << 7); mask++) {
      var covs = names.filter(function (_, j) { return mask & (1 << j); });
      var f = window.Surv.coxFit(rows, covs, { ties: "breslow" });
      var l2 = -2 * f.ll, q = covs.length;
      res.push({ covs: covs, l2: l2, aic: l2 + 2 * q, bic: l2 + q * Math.log(36), f: f });
    }
    var sortKey = "ll";
    function draw() {
      var arr = res.slice().sort(function (a, b) {
        var k = sortKey === "ll" ? "l2" : sortKey;
        return a[k] - b[k];
      });
      var best = { ll: Infinity, aic: Infinity, bic: Infinity };
      res.forEach(function (r) {
        best.ll = Math.min(best.ll, r.l2);
        best.aic = Math.min(best.aic, r.aic);
        best.bic = Math.min(best.bic, r.bic);
      });
      var html = "<div class='table-wrap'><table style='font-size:.86rem'><thead><tr><th>模型中的变量</th><th style='text-align:right'>−2logL</th><th style='text-align:right'>AIC</th><th style='text-align:right'>BIC</th></tr></thead><tbody>";
      arr.slice(0, 40).forEach(function (r, i) {
        var nm = r.covs.length ? r.covs.map(function (c) { return label[c]; }).join(" + ") : "<i>空模型</i>";
        var cell = function (v, b) {
          var hit = Math.abs(v - b) < 1e-6;
          return "<td style='text-align:right;font-variant-numeric:tabular-nums" +
            (hit ? ";font-weight:700;color:var(--accent)" : "") + "'>" + v.toFixed(3) + "</td>";
        };
        html += "<tr><td>" + nm + "</td>" + cell(r.l2, best.ll) + cell(r.aic, best.aic) + cell(r.bic, best.bic) + "</tr>";
      });
      html += "</tbody></table></div><p class='muted' style='font-size:.78rem;margin:8px 0 0'>显示前 40 行（共 128 个模型）。绿色为各列最小值。</p>";
      host.innerHTML = html;
      var top = arr[0];
      var coefs = top.covs.map(function (c, j) {
        return label[c] + " " + top.f.beta[j].toFixed(3) + " (" + top.f.se[j].toFixed(3) + ")";
      }).join("；");
      readout.innerHTML = "<span><span class='k'>当前最优（" + (sortKey === "ll" ? "−2logL" : sortKey.toUpperCase()) + "）</span><b>" +
        (top.covs.length ? top.covs.map(function (c) { return label[c]; }).join(" + ") : "空模型") + "</b></span>" +
        "<span><span class='k'>系数（se）</span><b>" + (coefs || "—") + "</b></span>";
    }
    document.querySelectorAll("[data-sort]").forEach(function (b) {
      b.addEventListener("click", function () {
        sortKey = b.getAttribute("data-sort");
        document.querySelectorAll("[data-sort]").forEach(function (x) { x.classList.toggle("on", x === b); });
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

**观察要点**：

1. 按 $-2\log\hat L$ 排序，前几名是 Bun+Hb+Protein（200.503）、Hb+Bun（202.938）、Bun+Protein（203.641）……但 AIC 会选 **Hb+Bun**（$-2\log\hat L+4=206.938$），因为三变量模型多一个参数只换来 2.4 的下降，不值 2 分的惩罚。
2. 按 BIC 排序，惩罚是 $\log 36=3.58$ 每个参数，会更强烈地选 **Hb+Bun**（202.938 + 7.17 = 210.11 vs 三变量 200.503 + 10.75 = 211.25）。
3. **AIC 与 BIC 选出的模型不一定是 $-2\log\hat L$ 最小的那个**。这是设计使然：它们用复杂度换拟合优度。
4. 128 个模型里，很多模型的 $-2\log\hat L$ 只差零点几。**"最优"往往是平坦区域里的一个点**，不要过度解读。

> **例 3.6（前列腺癌，表 3.10）**：38 例、6 个事件。四个候选预后变量 Age、Shb、Size、Index 的全部 16 个子集：
>
> | 变量 | $-2\log\hat L$ | AIC | BIC |
> |---|---|---|---|
> | 无 | 36.349 | 36.349 | 36.349 |
> | 年龄 | 36.269 | 38.269 | 38.061 |
> | 血清血红蛋白 | 36.196 | 38.196 | 37.988 |
> | 肿瘤大小 | 29.042 | 31.042 | 30.834 |
> | Gleason 指数 | 29.127 | 31.127 | 30.919 |
> | 年龄 + 血清血红蛋白 | 36.151 | 40.151 | 39.735 |
> | 年龄 + 肿瘤大小 | 28.854 | 32.854 | 32.438 |
> | 年龄 + Gleason 指数 | 28.760 | 32.760 | 32.344 |
> | 血清血红蛋白 + 肿瘤大小 | 29.019 | 33.019 | 32.603 |
> | 血清血红蛋白 + Gleason 指数 | 27.981 | 31.981 | 31.565 |
> | **肿瘤大小 + Gleason 指数** | **23.533** | **27.533** | **27.117** |
> | 年龄 + 血清血红蛋白 + 肿瘤大小 | 28.852 | 34.852 | 34.227 |
> | 年龄 + 血清血红蛋白 + Gleason 指数 | 27.893 | 33.893 | 33.268 |
> | 年龄 + 肿瘤大小 + Gleason 指数 | 23.269 | 29.269 | 28.644 |
> | 血清血红蛋白 + 肿瘤大小 + Gleason 指数 | 23.508 | 29.508 | 28.883 |
> | 全部四个 | 23.231 | 31.231 | 30.398 |
>
> **$-2\log\hat L$ 最小的是四变量模型（23.231），但 AIC 与 BIC 都选 Size+Index（27.533 / 27.117）**。这生动说明了惩罚项的作用：多两个参数只降低 0.3，绝对不值。
>
> 加入治疗效应：Size+Index 模型的 $-2\log\hat L=23.533$，加 Treat 后 22.572（$\Delta=0.961$，$P=0.327$），没有治疗效应。但**先检验交互**：加入 Tsize 得 20.829，加入 Tindex 得 20.792，两个都加得 19.705。这些下降都不显著（自由度 1 或 2），所以治疗效应不依赖于 Size 与 Index，最初"无治疗效应"的解释成立。

### 3.6.6 过拟合：6 个事件撑不起 5 个参数

例 3.6 的最后一段是本章最重要的警示之一。在含 Size、Index、Treat、Tsize 的模型中，Treat 的系数是 $-11.28$，标准误 $18.50$；在含 Size、Index、Treat、Tindex 的模型中，Treat 与 Tindex 的系数是 $-161.52$ 与 $14.66$，标准误 $18476$ 与 $1680$。

这些数字不是"效应很大"，而是**过拟合**（overfitting）的症状：

- 38 个病人里只有 **6 个死亡**。每个死亡时间贡献一个风险集比较，有效信息量约等于事件数。
- 5 个参数（含交互）需要估计，信息量远远不够。
- 结果是：似然在某个方向上几乎平坦，$\hat\beta$ 由极少数观测决定，稍微改动一个数据点，系数就跳到另一个数量级。
- 标准误巨大正是这种不稳定的直接体现——**大标准误不是"估计不精确"，而是"这个参数根本估不出来"**。

> **经验法则**：Cox 模型中每个参数至少需要 **10 个事件**（有些作者建议 10–20）。前列腺数据 6 个事件，最多支持 1 个参数；连 Size+Index 两参数模型都已经很勉强，只是恰好数据支持得住。**事件数（不是样本量）决定了模型能有多复杂。**

---

## 3.7 Lasso

### 3.7.1 惩罚偏似然

变量多、事件少时，所有子集不可行（$2^p$ 爆炸），四步策略也会不稳定。**lasso**（Least Absolute Shrinkage and Selection Operator）是另一条路：在最大化偏似然的同时，约束系数绝对值之和。

$$
L(\boldsymbol\beta)=\prod_{i=1}^{n}\left\{\frac{\exp(\boldsymbol\beta'\boldsymbol x_i)}{\sum_{l\in R(t_i)}\exp(\boldsymbol\beta'\boldsymbol x_l)}\right\}^{\delta_i} \tag{3.15}
$$

在约束 $\sum_j|\beta_j|\leqslant s$ 下最大化。等价地（拉格朗日形式），最大化**惩罚偏似然**

$$
L_\lambda(\boldsymbol\beta)=L(\boldsymbol\beta)-\lambda\sum_{j=1}^{p}|\beta_j| \tag{3.16}
$$

$\lambda\geqslant0$ 称为 **lasso 参数**。$\lambda=0$ 就是普通 Cox；$\lambda$ 越大，惩罚越重，越多系数被压到**恰好为零**。

三个关键性质：

1. **$L_1$ 惩罚产生稀疏解**。$L_2$（岭回归）只会把系数压小，不会压到零；$L_1$ 的等值线是菱形，与似然等高线相切的位置常在坐标轴上，所以某些系数恰好为 0。
2. **被压到零的变量可以视为"被剔除"**。通常是被其他变量解释掉、或本身信息很弱的变量。
3. **收缩带来偏差，但降低方差**。系数向零偏移，估计不再对样本的微小扰动那么敏感。代价是**有偏**，所以 lasso 之后一般不给标准误。

> **为什么不给标准误**：一方面计算困难（惩罚估计的渐近分布非标准），另一方面估计本身有偏，标准误的常规解释失效，而且会低估不确定性。若确实需要标准误，标准做法是**用 lasso 选出变量，再对选中的变量拟合普通 Cox**——但这会失去收缩带来的稳定性，且选变量这一步的不确定性没有被计入。

### 3.7.2 数据准备

**所有协变量必须先标准化**（减均值、除标准差）。原因：$L_1$ 惩罚对每个系数一视同仁，若年龄以"岁"计（系数 $\sim0.02$）、Bun 以"mg/dl"计（系数 $\sim0.02$），而某个变量单位很小、系数很大，惩罚就会不成比例地压制它。标准化后各变量在同一尺度上竞争。

**因子**：先对指示变量标准化，再做 lasso。这有两个后果：

- lasso 可能把某个因子的**部分**水平设为 0，因子不再作为整体进出模型；
- 结果依赖于编码方式。若用"第一水平为基线"的编码，系数度量的是"相对第一水平"的效应，lasso 容易保留"与基线不同"的水平；若因子有序，这种编码不合适。

**前向差分编码**（forward difference）适合有序因子。$m$ 水平因子的 $m-1$ 个指示变量取值为

| A 的水平 | $A_1$ | $A_2$ | $A_3$ |
|---|---|---|---|
| 1 | $3/4$ | $1/2$ | $1/4$ |
| 2 | $-1/4$ | $1/2$ | $1/4$ |
| 3 | $-1/4$ | $-1/2$ | $1/4$ |
| 4 | $-1/4$ | $-1/2$ | $-3/4$ |

（这是 4 水平的例子。）此时 $\alpha_1$ 表示水平 1 与 2 之差，$\alpha_2$ 表示 2 与 3 之差，$\alpha_3$ 表示 3 与 4 之差。被 lasso 设为 0 的系数，对应"相邻水平效应相近"的位置——这比"与基线相同"更有解释力。

一般地，$m$ 水平因子的第 $k$ 个指示变量：前 $k$ 个水平取 $(m-k)/m$，后 $m-k$ 个水平取 $-k/m$。

### 3.7.3 交叉验证选 $\lambda$

$\lambda$ 决定收缩强度，必须选。最常用的是**交叉验证**：

1. 把数据分成 $K$ 折（通常 5 或 10）；
2. 对每一折，用其余 $K-1$ 折拟合 lasso（给定 $\lambda$），在留出折上计算偏对数似然；
3. 把 $K$ 折的偏对数似然加起来，得到 $\log\hat L_{CV}(\lambda)$；
4. 选使 $\log\hat L_{CV}(\lambda)$ 最大的 $\lambda$。

形式上，设 $\hat{\boldsymbol\beta}_{(-i)}(\lambda)$ 是去掉第 $i$ 个个体后、在 $\lambda$ 下估计的参数，则

$$
\log\hat L_{CV}(\lambda)=\sum_{i=1}^{n}\left\{\log L[\hat{\boldsymbol\beta}_{(-i)}(\lambda)]-\log L_{(-i)}[\hat{\boldsymbol\beta}_{(-i)}(\lambda)]\right\} \tag{3.17}
$$

第二项是"用留出数据自己拟合自己"的基准，减去它是为了消除各折难度不同带来的偏移。

> **教学补充**：R 的 `glmnet` 用 `cv.glmnet` 做 10 折 CV，给出 `lambda.min`（CV 误差最小）与 `lambda.1se`（在最小值一个标准误内、最简约的 $\lambda$）。后者更偏向稀疏模型，样本小的时候通常更稳。本书的 $\lambda$ 尺度与 `glmnet` 不同（它是未归一化的惩罚似然），所以**数值不能直接比**，只能比"选出了哪些变量"。

### 交互演示：lasso 轨迹与交叉验证

下图用骨髓瘤数据跑完整的 lasso 路径。左图是系数轨迹，右图是交叉验证偏对数似然。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.7　lasso 轨迹与交叉验证</p>
    <p class="viz-sub">骨髓瘤数据，七个候选变量（已标准化）。左：系数随 $\lambda$ 的变化；右：5 折交叉验证的偏对数似然。虚线为 CV 最优 $\lambda$。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:240px">
        <label for="lasso-lambda">$\lambda$ <output id="lasso-lambda-out">—</output></label>
        <input type="range" id="lasso-lambda" min="0" max="1" step="1" value="0">
      </div>
    </div>
    <div style="display:grid;grid-template-columns:1.25fr 1fr;gap:18px">
      <div id="lasso-path"></div>
      <div id="lasso-cv"></div>
    </div>
    <div class="viz-legend" id="lasso-legend"></div>
    <div class="viz-readout" id="lasso-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var hostP = document.getElementById("lasso-path");
    var hostC = document.getElementById("lasso-cv");
    if (!hostP) return;
    var slider = document.getElementById("lasso-lambda");
    var out = document.getElementById("lasso-lambda-out");
    var readout = document.getElementById("lasso-readout");
    var names = ["age", "sex", "bun", "ca", "hb", "pcells", "protein"];
    var label = { age: "年龄", sex: "性别", bun: "Bun", ca: "Ca", hb: "Hb", pcells: "Pcells", protein: "蛋白" };
    var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)", "var(--series-5)", "var(--series-6)", "var(--ink-3)"];

    var res = window.Surv.lassoPath(window.SurvData.myeloma, names, { nLambda: 24, cv: 5 });
    var lambdas = res.lambdas;
    slider.max = lambdas.length - 1;

    // 找 CV 最大
    var best = 0;
    for (var i = 1; i < res.cv.length; i++) if (res.cv[i] > res.cv[best]) best = i;
    // 默认停在 CV 最优 λ，而不是全零的 λ_max
    slider.value = best;

    // 七个变量必须能对上号：颜色 + 图例
    var legend = document.getElementById("lasso-legend");
    if (legend) {
      legend.innerHTML = names.map(function (nm, j) {
        return '<span class="item"><span class="swatch" style="background:' + colors[j] + '"></span>' + label[nm] + '</span>';
      }).join("");
    }

    function draw() {
      var k = parseInt(slider.value, 10);
      var lam = lambdas[k];
      out.textContent = lam.toFixed(3);

      // ---- 轨迹 ----
      hostP.innerHTML = "";
      var all = [];
      res.path.forEach(function (p) { p.betaOrig.forEach(function (v) { all.push(v); }); });
      var ymin = Math.min.apply(null, all), ymax = Math.max.apply(null, all);
      var pad = (ymax - ymin) * 0.08 + 0.02;
      var cp = new window.Surv.Chart(hostP, {
        height: 320, margin: { top: 20, right: 20, bottom: 48, left: 62 },
        xDomain: [0, res.lambdaMax * 1.02], yDomain: [ymin - pad, ymax + pad], xTicks: 6, yTicks: 5,
        xLabel: "λ", yLabel: "系数（原尺度）",
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(2); },
      });
      cp.setScales([0, res.lambdaMax * 1.02], [ymin - pad, ymax + pad]).axes();
      names.forEach(function (nm, j) {
        var pts = res.path.map(function (p) { return [p.lambda, p.betaOrig[j]]; });
        cp.line(pts, { color: colors[j], width: 2, opacity: 0.9 });
      });
      cp.vline(lam, { color: "var(--ink-3)", dash: "3 3" });

      // ---- CV ----
      hostC.innerHTML = "";
      var cvmin = Math.min.apply(null, res.cv), cvmax = Math.max.apply(null, res.cv);
      var padv = (cvmax - cvmin) * 0.12 + 1e-6;
      var cc = new window.Surv.Chart(hostC, {
        height: 320, margin: { top: 20, right: 20, bottom: 48, left: 66 },
        xDomain: [0, res.lambdaMax * 1.02], yDomain: [cvmin - padv, cvmax + padv], xTicks: 6, yTicks: 4,
        xLabel: "λ", yLabel: "CV 偏对数似然",
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(1); },
      });
      cc.setScales([0, res.lambdaMax * 1.02], [cvmin - padv, cvmax + padv]).axes();
      cc.dots(lambdas.map(function (l, j) { return [l, res.cv[j]]; }), { color: "var(--series-1)", r: 3.2 });
      cc.line(lambdas.map(function (l, j) { return [l, res.cv[j]]; }), { color: "var(--series-1)", width: 1.6 });
      cc.vline(lambdas[best], { color: "var(--series-2)", dash: "4 3" });
      cc.vline(lam, { color: "var(--ink-3)", dash: "3 3" });

      var nz = names.filter(function (nm, j) { return Math.abs(res.path[k].betaOrig[j]) > 1e-8; });
      readout.innerHTML =
        "<span><span class='k'>λ</span><b>" + lam.toFixed(3) + "</b></span>" +
        "<span><span class='k'>非零系数</span><b>" + (nz.length ? nz.map(function (n) { return label[n]; }).join("、") : "无") + "</b></span>" +
        "<span><span class='k'>CV 最优 λ</span><b>" + lambdas[best].toFixed(3) + "（" + names.filter(function (nm, j) { return Math.abs(res.path[best].betaOrig[j]) > 1e-8; }).map(function (n) { return label[n]; }).join("、") + "）</b></span>";
    }
    slider.addEventListener("input", draw);
    draw();
    hostP.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

1. **轨迹是分段线性的**。这是 $L_1$ 惩罚的直接结果：系数沿着直线走向 0，在某个 $\lambda$ 处折一下。不是平滑曲线。
2. 变量**进入（退出）的顺序**由 $\lambda$ 大→小看：最先进来的是 Hb 与 Bun（在 $\lambda\approx0.24$ 附近），然后 Protein（0.17），然后 Ca、Pcells、Age、Sex。这与单变量筛选的结果一致——信息量最大的变量先"值得"被惩罚放过。
3. CV 曲线在 $\lambda\approx0.07$ 处达到最大，选中 **Bun、Hb、Protein** 三个变量，与例 3.5 的四步策略（Bun+Hb）略有不同——lasso 保留了 Protein。原因是 lasso 的收缩使 Protein 的系数变小（$-0.38$ 对普通 Cox 的 $-0.62$），在 CV 尺度上它仍有贡献。
4. **CV 曲线在最大值附近相当平坦**（$\lambda$ 从 0.05 到 0.10 的 CV 值差别很小）。这意味着"最优 $\lambda$"本身很不确定，不应把"选出的变量集合"当成唯一答案。

> **例 3.7（骨髓瘤）**：本书报告 $\lambda=3.90$ 时 CV 偏对数似然最大，选中 Hb、Bun、Protein，系数为 $-0.080$、$0.015$、$-0.330$。用这三个变量做普通 Cox 得到 $-0.110$、$0.020$、$-0.617$——**所有 lasso 系数都比 Cox 系数更接近零**，这就是收缩。本书的 $\lambda$ 尺度与我们的不同（它用的是未归一化的惩罚似然），所以 $\lambda$ 的数值不能直接对应；但**选出的变量集合完全一致**。
>
> 本书还指出：Protein 在普通 Cox 中 $P=0.13$，不显著，但 lasso 建议保留。作者的解释是"为了不遗漏任何信息，或许还是希望把 Protein 纳入模型"。这是一个价值判断，不是统计结论——**lasso 选变量与假设检验回答的是不同问题**：前者是预测导向，后者是推断导向。

> **易错点**：
> - 不标准化直接跑 lasso → 惩罚不公平，结果没有意义。
> - 用 lasso 选完变量后，把普通 Cox 的 P 值当作"校正后的显著性" → 选择过程带来的多重性没有计入，P 值偏小。
> - 把 lasso 系数直接解释为效应大小 → 系数被系统性地压向零，不能当作无偏估计。
> - 在同一个数据集上选 $\lambda$ 又报告性能 → 乐观偏差。需要外部验证或嵌套 CV。

---

## 3.8 非线性

### 3.8.1 为什么需要检验非线性

Cox 模型把每个数值变量作为**线性项**纳入，隐含假设：$X$ 增加 $r$ 个单位，对数风险增加 $r\beta$，**与 $X$ 的起点无关**。这个假设在变量取值范围宽时往往不成立。比如血红蛋白：从 5 升到 6 的效应，与从 15 升到 16 的效应，未必相同。

检验方法有三类：

**(1) 加多项式项**：在模型中加入 $X^2$（或 $X^3$），看 $-2\log\hat L$ 是否显著下降。简单，但低阶多项式往往拟合不好，高阶多项式在两端剧烈摆动。

**(2) 分组因子法**（推荐作为筛查）：把 $X$ 按分位数切成 $m$ 组（通常 4 或 5 组，每组人数相近），定义因子 A，用 $m-1$ 个指示变量拟合。再定义一个"水平得分"变量 $X^*$（第 $j$ 组取 $j$），只拟合 $X^*$。两个模型的 $-2\log\hat L$ 之差

$$
\Delta=-2\log\hat L(\text{线性})-2\log\hat L(\text{因子})
$$

在"无非线性"的零假设下服从 $\chi^2_{m-2}$。自由度是 $m-2$，因为因子模型有 $m-1$ 个参数、线性模型有 1 个，差 $m-2$。

> **为什么是 $m-2$ 而不是 $m-1$？** 因为线性趋势那 1 个自由度已经被"线性模型"用掉了；剩下的是**偏离线性**的部分。这也解释了为什么 $m=2$ 时无法检验非线性——两组只有一个对比，就是线性趋势本身。

**(3) 分数多项式**（3.8.3 节）：更灵活，也更能刻画"极限"和"渐近"行为。

> **例 3.8（骨髓瘤，Hb）**：
> - 在 Bun+Hb 模型中加入 $Hb^2$：$-2\log\hat L$ 从 202.938 降到 202.917，$\Delta=0.021$，自由度 1，$P\approx0.88$。没有非线性证据。
> - 把 Hb 分成四组（$\leqslant7$、$7\text{–}10$、$10\text{–}13$、$>13$），用三个指示变量拟合：$-2\log\hat L=200.417$。相对"只含 Bun"的模型，$\Delta=7.036$，自由度 3，$P=0.071$。
> - 但用"水平得分" $X^*=1,2,3,4$ 拟合：$-2\log\hat L=203.891$。与因子模型的差 $203.891-200.417=3.474$，自由度 2，$P=0.176$。**没有显著偏离线性**。
>
> 三个检验的结论一致：Hb 的线性项足够。注意第二个检验 $P=0.071$ 看起来"接近显著"，但它检验的是"Hb 有没有效应"（含线性趋势），不是"有没有非线性"；真正检验非线性的是第三个。

### 3.8.2 为什么不用分组因子或高阶多项式

**分组因子**的问题：

- 把连续变量变成阶梯函数，临床上不合理——血压从 139 到 141 不会突然跳变；
- 分组界限是人为选的，换一组界限结果就变；
- 分组损失信息，降低功效。

**高阶多项式**的问题：

- 低阶（2、3 次）常常不够灵活；
- 高阶在数据两端剧烈振荡（Runge 现象），而两端恰恰是预测最需要的地方；
- 有极限或渐近线的变量（如某些生化指标趋近于 0 或饱和）根本无法用多项式刻画。

### 3.8.3 分数多项式

**分数多项式**（fractional polynomial, FP）用同一变量的几个**幂**的组合：

$$
\beta_1X^{p_1}+\beta_2X^{p_2}+\cdots+\beta_mX^{p_m}
$$

其中每个 $p_j$ 取自集合

$$
\{-2,\ -1,\ -0.5,\ 0,\ 0.5,\ 1,\ 2,\ 3\}
$$

并约定 $X^0=\log X$（Box–Tidwell 变换）。通常 $m=1$ 或 $2$ 就够。

- $m=1$：8 个模型（8 个幂各一个），选 $-2\log\hat L$ 最小者；
- $m=2$：$\binom{8}{2}=28$ 个模型（要求 $p_1<p_2$，因为幂的顺序不影响模型；$p_1=p_2$ 退化为 $m=1$），同样选最小者。

比较不同阶数（如 $m=2$ 与 $m=1$）时，两个模型**不嵌套**（除非有公共幂），要用 AIC 或 BIC。

> **例 3.9（骨髓瘤，Hb，表 3.13）**：
>
> | $m=1$ 的幂 | $-2\log\hat L$ |
> |---|---|
> | $-2$ | 204.42 |
> | $-1$ | 203.77 |
> | $-0.5$ | 203.48 |
> | $0$（$\log$） | 203.23 |
> | $0.5$ | 203.05 |
> | $1$（线性） | **202.94** |
> | $2$ | 202.94 |
> | $3$ | 203.20 |
>
> $m=1$ 的最优是线性（202.94）或二次（202.94），二者几乎相同，取更简单的线性。
>
> $m=2$ 的 28 个组合中，最小的是 $p_1=-2,p_2=-1$（202.69）与 $p_1=-2,p_2=-0.5$（202.69），但相对线性模型的改善只有 $202.94-202.69=0.25$，自由度增加 1，$P\approx0.62$。**没有必要**。
>
> 结论与例 3.8 一致：Hb 的线性项足够。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.8　分数多项式：28 个 $m=2$ 组合的 −2logL</p>
    <p class="viz-sub">骨髓瘤数据，Hb 的分数多项式（Bun 始终在模型中）。颜色越深表示 −2logL 越小（注意：28 个模型的全距只有 0.45）；只画 $p_1\lt p_2$ 的上三角。</p>
  </div>
  <div class="viz-body">
    <div id="fp-heat"></div>
    <div class="viz-readout" id="fp-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fp-heat");
    if (!host) return;
    var readout = document.getElementById("fp-readout");
    var powers = [-2, -1, -0.5, 0, 0.5, 1, 2, 3];
    var rows = window.SurvData.myeloma;
    var pow = function (x, p) { return p === 0 ? Math.log(x) : Math.pow(x, p); };

    // 计算所有 m=2 组合
    var grid = {};
    var vals = [];
    for (var i = 0; i < powers.length; i++) {
      for (var j = i + 1; j < powers.length; j++) {
        var p1 = powers[i], p2 = powers[j];
        var rr = rows.map(function (r) {
          return { time: r.time, status: r.status, h1: pow(r.hb, p1), h2: pow(r.hb, p2), bun: r.bun };
        });
        var f = window.Surv.coxFit(rr, ["h1", "h2", "bun"], { ties: "breslow" });
        var v = -2 * f.ll;
        grid[p1 + "|" + p2] = v;
        vals.push({ p1: p1, p2: p2, v: v });
      }
    }
    vals.sort(function (a, b) { return a.v - b.v; });
    var lo = vals[0].v, hi = vals[vals.length - 1].v;

    // 用矩形画热图（12 列 × 12 行网格中的 8×8 子集）
    host.innerHTML = "";
    var c = new window.Surv.Chart(host, {
      height: 340, margin: { top: 24, right: 26, bottom: 52, left: 64 },
      xDomain: [-0.5, 7.5], yDomain: [-0.5, 7.5], xTicks: 8, yTicks: 8,
      xLabel: "p₁", yLabel: "p₂",
      xFormat: function (v) { return Math.round(v) >= 0 && Math.round(v) < 8 ? String(powers[Math.round(v)]) : ""; },
      yFormat: function (v) { return Math.round(v) >= 0 && Math.round(v) < 8 ? String(powers[Math.round(v)]) : ""; },
    });
    c.setScales([-0.5, 7.5], [-0.5, 7.5]).axes();
    for (var a = 0; a < 8; a++) {
      for (var b = 0; b < 8; b++) {
        if (b <= a) continue;
        var v2 = grid[powers[a] + "|" + powers[b]];
        var t = (v2 - lo) / (hi - lo);
        c.rect(a - 0.42, b - 0.42, 0.84, 0.84, { color: "var(--series-1)", opacity: 0.1 + 0.85 * (1 - t), radius: 2 });
      }
    }
    var best = vals[0];
    c.label(powers.indexOf(best.p1), powers.indexOf(best.p2) + 0.66, "最小 " + best.v.toFixed(2), { anchor: "middle", color: "var(--ink)" });

    readout.innerHTML =
      "<span><span class='k'>最优组合</span><b>p₁=" + best.p1 + "，p₂=" + best.p2 + "（−2logL=" + best.v.toFixed(2) + "）</b></span>" +
      "<span><span class='k'>线性（p=1）</span><b>202.94</b></span>" +
      "<span><span class='k'>最优 m=2 相对线性</span><b>Δ=" + (202.938 - best.v).toFixed(2) + "，P≈" + window.Surv.pchisqUpper(202.938 - best.v, 1).toFixed(2) + "</b></span>" +
      "<span><span class='k'>28 个模型的全距</span><b>仅 " + (hi - lo).toFixed(2) + "</b></span>";
    host.closest("[data-viz]").__redraw = function () { init(); };
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

1. 热图的最小值在左上角（$p_1=-2$，$p_2=-1$ 或 $-0.5$），但整片区域的 $-2\log\hat L$ 差别不到 0.5。**分数多项式的"最优"常常是一个很平坦的谷底**。
2. 第二行（$p_2=-1$）与第三行（$p_2=-0.5$）颜色相近，说明 $p_2$ 在 $-1$ 与 $-0.5$ 之间不敏感。
3. 与线性模型（$p=1$，$m=1$）相比，所有 $m=2$ 模型的改善都很小。**没有证据说 Hb 需要非线性**。
4. 分数多项式的真正价值不在"找到最优幂"，而在**检验"线性是否足够"**：如果所有 $m=2$ 模型都比线性好不了多少，就可以放心用线性。

> **教学补充**：分数多项式的完整流程（Royston & Sauerbrei）还包括：先做 $m=1$ 选择，再做 $m=2$ 选择，用封闭检验（closed test）比较，最后做"幂的舍入"（如把 $-0.47$ 舍入到 $-0.5$）。本书只介绍了核心思想，没有展开这套流程。实际分析中若要用 FP，建议按 Royston–Sauerbrei 的规范做，并报告幂的选择过程。

> **易错点**：$X^0=\log X$ 要求 $X>0$。若变量有 0 或负值（如某些评分），必须先平移（$X+c$）再取幂，且平移量会影响幂的解释。这一步在软件里不会自动做对，要自己检查。

---

## 3.9 参数估计的解释

Cox 模型的系数是**对数风险比**。这一节把这句话展开成各种情形下的具体算法。

### 3.9.1 数值变量：$r$ 个单位的变化

只含一个连续变量 $X$ 时，

$$
h_i(t)=e^{\beta x_i}h_0(t)
$$

比较 $X=x+1$ 与 $X=x$ 的个体：

$$
\frac{\exp\{\beta(x+1)\}}{\exp(\beta x)}=e^{\beta}
$$

所以 $\hat\beta$ 是"$X$ 增加 1 个单位时对数风险比的估计改变量"，$e^{\hat\beta}$ 是对应的风险比。

**$r$ 个单位**：对数风险比改变 $r\hat\beta$，风险比 $e^{r\hat\beta}$，标准误 $r\,\mathrm{se}(\hat\beta)$。置信区间在 $r\hat\beta$ 尺度上算，再取指数。

关键性质：**风险比不依赖于 $X$ 的起点**。70 岁 vs 65 岁、20 岁 vs 15 岁，HR 相同。这是线性项的必然结果，也是 3.8 节要检验非线性的原因。

> **例（骨髓瘤，Hb）**：$\hat\beta_{Hb}=-0.1336$，$\mathrm{se}=0.0621$。
> - Hb 增加 1 g/dl：$\mathrm{HR}=e^{-0.1336}=0.875$，95% CI $(e^{-0.1336-1.96\times0.0621},e^{-0.1336+1.96\times0.0621})=(0.776,0.986)$。
> - Hb 增加 10 g/dl：$\mathrm{HR}=e^{-1.336}=0.263$，$\mathrm{se}=10\times0.0621=0.621$，CI $(e^{-2.553},e^{-0.119})=(0.078,0.888)$。
> - **注意**：10 个单位的 HR 是 1 个单位 HR 的 10 次方，不是 10 倍。$0.875^{10}=0.263$。
>
> 报告时要说清单位。"Hb 每升高 1 g/dl，死亡风险降低 12.5%"比"Hb 的 HR 是 0.875"更清楚。

### 3.9.2 因子：相对基线的风险比

$m$ 水平因子，第 $j$ 组：

$$
h_j(t)=\exp(\gamma_j)h_0(t),\qquad \gamma_1=0
$$

$\exp(\gamma_j)$ 是第 $j$ 组相对第 1 组的 HR，$\gamma_j$ 是其对数。

**非基线水平之间的对比**：第 $j$ 组相对第 $j'$ 组

$$
\mathrm{HR}=\exp(\gamma_j-\gamma_{j'})
$$

估计为 $\exp(\hat\gamma_j-\hat\gamma_{j'})$，其对数标准误要用**方差–协方差矩阵**：

$$
\mathrm{var}(\hat\gamma_j-\hat\gamma_{j'})
=\mathrm{var}(\hat\gamma_j)+\mathrm{var}(\hat\gamma_{j'})-2\,\mathrm{cov}(\hat\gamma_j,\hat\gamma_{j'}) \tag{3.18}
$$

**不能**简单地相加方差——两个估计通常是正相关的（共享基线组），忽略协方差会**高估**标准误。

> **例 3.10（肾上腺样瘤，仅肾切除术患者）**：表 3.14 给出 $\hat\alpha_2=-0.065$（$\mathrm{se}=0.498$）、$\hat\alpha_3=1.824$（$\mathrm{se}=0.682$）。相对 $<60$ 组：
> - $60\text{–}70$：$\mathrm{HR}=e^{-0.065}=0.94$，CI $(e^{-1.041},e^{0.912})=(0.35,2.49)$。
> - $>70$：$\mathrm{HR}=e^{1.824}=6.20$，CI $(1.63,23.59)$。
>
> 前者的 CI 含 1，后者的不含 1。结论：$>70$ 组风险显著更高，$60\text{–}70$ 组与 $<60$ 组差别不大。

> **例 3.11（续）**：要 $>70$ 相对 $60\text{–}70$ 的 HR。$\hat\alpha_3-\hat\alpha_2=1.824-(-0.065)=1.889$，$\mathrm{HR}=e^{1.889}=6.61$。方差–协方差矩阵为
> $$\begin{pmatrix}0.2484&0.0832\\0.0832&0.4649\end{pmatrix}$$
> 所以
> $$\mathrm{var}(\hat\alpha_3-\hat\alpha_2)=0.4649+0.2484-2(0.0832)=0.5469$$
> $\mathrm{se}=0.740$，对数 HR 的 95% CI 为 $(0.440,3.338)$，HR 的 95% CI 为 $(1.55,28.18)$。
>
> **另一种做法**：把因子水平重新排序，让 $60\text{–}70$ 成为基线，重拟合。此时 $>70$ 的系数直接就是 1.889，标准误直接就是 0.740，不用手算协方差。表 3.15 给出这种重编码的指示变量。

> **和为零编码**（sum-to-zero）：若约束 $\sum_j\alpha_j=0$，则第 1 水平的效应是 $-(\alpha_2+\cdots+\alpha_m)$，第 $j$ 水平相对第 1 水平的 HR 是 $\exp(\alpha_j+\alpha_2+\cdots+\alpha_m)$。例如 $m=4$、$j=3$ 时 HR $=\exp(\alpha_2+2\alpha_3+\alpha_4)$，方差为
> $$\mathrm{var}(\hat\alpha_2)+4\mathrm{var}(\hat\alpha_3)+\mathrm{var}(\hat\alpha_4)+4\mathrm{cov}(\hat\alpha_2,\hat\alpha_3)+4\mathrm{cov}(\hat\alpha_3,\hat\alpha_4)+2\mathrm{cov}(\hat\alpha_2,\hat\alpha_4)$$
> 这种编码让每个系数表示"相对总平均"的效应，在交互作用模型里有时更方便，但**解释复杂**，一般不作为默认。

### 3.9.3 含交互作用或混合项的模型

有交互作用时，某个因子的 HR **依赖于与之交互的变量的取值**。报告时必须说清"在什么条件下"。

> **例 3.12（前列腺癌）**：模型含 Size、Index、Treat，表 3.17：
>
> | 变量 | $\hat\beta$ | $\mathrm{se}$ |
> |---|---|---|
> | 肿瘤大小 | 0.083 | 0.048 |
> | Gleason 指数 | 0.710 | 0.338 |
> | 治疗 | $-1.113$ | 1.203 |
>
> - DES 相对安慰剂（Size、Index 相同）：$\mathrm{HR}=e^{-1.113}=0.329$。这个 HR 不随 Size、Index 的取值而变（因为没有交互项），但它是**校正后**的。
> - 只含 Treat 的模型：$\hat\beta=-1.978$，$\mathrm{HR}=0.138$。**校正前 0.14，校正后 0.33**。DES 组的肿瘤更小、Gleason 更低，不校正就高估了疗效。
> - Size 增加 1 个单位（Index、Treat 固定）：$\mathrm{HR}=e^{0.083}=1.09$。
> - Index 增加 1 个单位：$\mathrm{HR}=e^{0.710}=2.03$。Gleason 每升 1 级，风险翻倍。

> **例 3.13（肾上腺样瘤，含交互）**：模型 (3.17)
> $$h(t)=\exp\{\alpha_j+\nu_k+(\alpha\nu)_{jk}\}h_0(t)$$
> 非零估计为 $\hat\alpha_2=0.005$、$\hat\alpha_3=0.065$、$\hat\nu_2=-1.943$、$\widehat{(\alpha\nu)}_{22}=-0.051$、$\widehat{(\alpha\nu)}_{32}=2.003$。表 3.18 的风险比：
>
> | 年龄组 | 未行肾切除术 | 肾切除术 |
> |---|---|---|
> | $<60$ | 1.000 | 0.143 |
> | $60\text{–}70$ | 1.005 | 0.137 |
> | $>70$ | 1.067 | 1.133 |
>
> 读法：$<60$ 且未手术 = 1.000（参照）；$<60$ 且手术 = $e^{-1.943}=0.143$；$60\text{–}70$ 且手术 = $e^{0.005-1.943-0.051}=0.137$；$>70$ 且手术 = $e^{0.065-1.943+2.003}=1.133$。**交互作用体现在最后一行**：$>70$ 的病人做手术，风险不降反升（1.133 vs 1.067），而年轻病人做手术风险大降。这就是"肾切除术的效应依赖于年龄组"。
>
> 对 $60\text{–}70$ 且手术者相对 $<60$ 且未手术者，对数 HR 是 $\hat\alpha_2+\widehat{(\alpha\nu)}_{22}=0.005-0.051=-0.046$，$\mathrm{HR}=0.955$。方差
> $$\mathrm{var}(\hat\alpha_2)+\mathrm{var}\{\widehat{(\alpha\nu)}_{22}\}+2\mathrm{cov}\{\hat\alpha_2,\widehat{(\alpha\nu)}_{22}\}=0.697+0.942-2(0.695)=0.248$$
> （**注意这里是加 $2\mathrm{cov}$，不是减**：两个系数以"和"的形式出现。）$\mathrm{se}=\sqrt{0.248}=0.498$，对数 HR 的 95% CI 为 $(-0.046\pm1.96\times0.498)=(-1.022,0.930)$，HR 的 CI 为 $(0.36,2.54)$。
>
> **本书原文写"方差为 0.248，于是 95% CI 为 $(-0.532,0.441)$"——这两个数字对不上**：若方差是 0.248（$\mathrm{se}=0.498$），区间应是 $(-1.02,0.93)$；若区间是 $(-0.532,0.441)$（半宽 0.487），则方差应是 $0.487^2/1.96^2=0.062$。我们复算得到方差 0.248、CI $(-1.02,0.93)$、HR CI $(0.36,2.54)$，与书中"HR CI $(0.59,1.55)$"也不一致。**这很可能是原书的一处计算或排版错误**。两种算法（直接用方差–协方差矩阵、重编码后重拟合）我们都做了，结论一致：正确区间应包含 1 且比书中给出的宽。教学时以复算结果为准，但要知道书上印的是什么。

> **通用规则**：含交互或混合项时，报告 HR 必须说明"在什么取值下"。写"治疗 HR = 0.33"不够，要写"在肿瘤大小与 Gleason 指数相同的条件下，DES 相对安慰剂的 HR = 0.33"。若有交互，还要写"在 Index = 8 时…"之类的条件。

---

## 3.10 基线风险与生存函数的估计

到这一步，$\beta$ 已经估好。要预测个体的生存曲线，还需要 $h_0(t)$。

### 3.10.1 Kalbfleisch–Prentice 估计

设 $r$ 个不同的死亡时间 $t_{(1)}<\cdots<t_{(r)}$，$t_{(j)}$ 处有 $d_j$ 个死亡、$n_j$ 个风险个体。Kalbfleisch 与 Prentice (1973) 给出

$$
\hat h_0(t_{(j)})=1-\hat\xi_j \tag{3.19}
$$

其中 $\hat\xi_j$ 是方程

$$
\sum_{l\in D(t_{(j)})}\frac{\exp(\hat{\boldsymbol\beta}'\boldsymbol x_l)}{1-\hat\xi_j^{\exp(\hat{\boldsymbol\beta}'\boldsymbol x_l)}}=\sum_{l\in R(t_{(j)})}\exp(\hat{\boldsymbol\beta}'\boldsymbol x_l) \tag{3.20}
$$

的解。$\hat\xi_j$ 可解释为"个体从 $t_{(j)}$ 存活到 $t_{(j+1)}$ 的概率"的估计。

**无并列时**（$d_j=1$），左端只有一项，可显式解出：

$$
\hat\xi_j=\left(1-\frac{\exp(\hat{\boldsymbol\beta}'\boldsymbol x_{(j)})}{\sum_{l\in R(t_{(j)})}\exp(\hat{\boldsymbol\beta}'\boldsymbol x_l)}\right)^{\exp(-\hat{\boldsymbol\beta}'\boldsymbol x_{(j)})}
$$

**有并列时**，$\hat\xi_j$ 以不同幂次出现在多个分母中，必须迭代求解（二分法即可）。

由 $\hat\xi_j$ 得到三个基线函数：

$$
\hat S_0(t)=\prod_{j=1}^{k}\hat\xi_j,\qquad t_{(k)}\leqslant t<t_{(k+1)} \tag{3.22}
$$

$$
\hat H_0(t)=-\log\hat S_0(t)=-\sum_{j=1}^{k}\log\hat\xi_j \tag{3.23}
$$

$$
\hat h_0(t)=\frac{1-\hat\xi_j}{t_{(j+1)}-t_{(j)}},\qquad t_{(j)}\leqslant t<t_{(j+1)} \tag{3.21}
$$

(3.21) 假定相邻死亡时间之间风险恒定——把"区间内的死亡概率"除以区间长度，得到单位时间的风险。(3.22) 是阶梯函数；$t<t_{(1)}$ 时为 1；$t\geqslant t_{(r)}$ 时为 0，除非有超过 $t_{(r)}$ 的删失时间（此时取 $\hat S_0(t_{(r)})$ 直到最大删失时间）。

### 3.10.2 个体生存函数

有了 $\hat\beta$ 和 $\hat S_0$，个体生存函数是

$$
\hat S_i(t)=\left\{\hat S_0(t)\right\}^{\exp(\hat{\boldsymbol\beta}'\boldsymbol x_i)} \tag{3.26}
$$

累积风险：

$$
\hat H_i(t)=\exp(\hat{\boldsymbol\beta}'\boldsymbol x_i)\hat H_0(t) \tag{3.25}
$$

风险：

$$
\hat h_i(t)=\exp(\hat{\boldsymbol\beta}'\boldsymbol x_i)\hat h_0(t) \tag{3.18}
$$

> **为什么 (3.26) 是幂而不是乘积？** 因为 $S=\exp(-H)$，而 $H_i=\exp(\eta_i)H_0$，所以
> $$S_i=\exp\{-\exp(\eta_i)H_0\}=\{\exp(-H_0)\}^{\exp(\eta_i)}=S_0^{\exp(\eta_i)}$$
> 这就是比例风险在生存函数上的表现。也解释了为什么两条生存曲线不会相交：$S_0(t)$ 从 1 单调降到 0，取不同的正幂次只会改变下降速度，不会改变次序。

### 3.10.3 无协变量时退化为 KM

$d_j$ 个死亡、$n_j$ 个风险个体、无协变量时，(3.20) 变成

$$
\frac{d_j}{1-\hat\xi_j}=n_j\quad\Rightarrow\quad\hat\xi_j=\frac{n_j-d_j}{n_j}
$$

于是

$$
\hat S_0(t)=\prod_{j=1}^{k}\frac{n_j-d_j}{n_j}
$$

**这正是 KM 估计 (2.4)**。所以 (3.26) 是 KM 在多协变量情形的推广。同样，(3.21) 退化为第 2 章的 $d_j/\{n_j(t_{(j+1)}-t_{(j)})\}$。

### 3.10.4 三种近似

(3.20) 需要迭代，实际中常用近似。

**(1) Nelson–Aalen / Breslow 型**：把 $\hat\xi_j^{\exp(\eta_l)}=\exp\{e^{\eta_l}\log\hat\xi_j\}$ 展开取前两项，得

$$
\tilde\xi_j=\exp\left(\frac{-d_j}{\sum_{l\in R(t_{(j)})}e^{\hat{\boldsymbol\beta}'\boldsymbol x_l}}\right) \tag{3.27}
$$

$$
\tilde S_0(t)=\prod_{j=1}^{k}\exp\left(\frac{-d_j}{\sum_{l\in R(t_{(j)})}e^{\hat{\boldsymbol\beta}'\boldsymbol x_l}}\right) \tag{3.28}
$$

$$
\tilde H_0(t)=\sum_{j=1}^{k}\frac{d_j}{\sum_{l\in R(t_{(j)})}e^{\hat{\boldsymbol\beta}'\boldsymbol x_l}} \tag{3.29}
$$

(3.29) 就是**基线累积风险的 Breslow 估计**，也叫 Nelson–Aalen 估计。无协变量时退化为 $\sum d_j/n_j$。

**(2) 再近似一次**：把 (3.27) 的指数再展开，得

$$
\xi_j^*=1-\frac{d_j}{\sum_{l\in R(t_{(j)})}e^{\hat{\boldsymbol\beta}'\boldsymbol x_l}}
$$

$$
h_0^*(t)=\frac{d_j}{(t_{(j+1)}-t_{(j)})\sum_{l\in R(t_{(j)})}e^{\hat{\boldsymbol\beta}'\boldsymbol x_l}} \tag{3.31}
$$

$$
S_0^*(t)=\prod_{j=1}^{k}\left(1-\frac{d_j}{\sum_{l\in R(t_{(j)})}e^{\hat{\boldsymbol\beta}'\boldsymbol x_l}}\right)
$$

**(3) 三者关系**：

- 当 $d_j/n_j$ 很小时，$e^{-x}\approx1-x$，所以 $\tilde S_0\approx S_0^*$；
- 精确的 $\hat S_0$ 与两者在并列少时也非常接近；
- 差别主要在**最后一个事件时间**：精确估计 $\hat S_0(t_{(r)})=0$，而 $\tilde S_0$ 与 $S_0^*$ 不一定为 0。若最后一个观测是删失，三者都停在 $\hat S_0(t_{(r)})$。
- 实践中三者差别很小，通常只作描述性概括，**选哪个影响不大**。软件默认多为 Breslow 型累积风险。

> **教学补充（软件核对）**：R 的 `survfit(coxph(...))` 默认 `stype = 2`，给出的是 Breslow 型基线，$S_0(t)=\exp\{-\tilde H_0(t)\}$（(3.28) 型）；本书表 3.19 用的是 Kalbfleisch–Prentice 估计，对应 `survfit(fit, stype = 1)`。以肾上腺样瘤的最终模型为例，12/36/60 个月的基线生存率：
>
> | 方法 | $\hat S_0(12)$ | $\hat S_0(36)$ | $\hat S_0(60)$ |
> |---|---|---|---|
> | Breslow（R 默认，`stype=2`） | 0.511 | 0.062 | 0.0098 |
> | KP（表 3.19，`stype=1`） | 0.486 | 0.051 | 0.0070 |
>
> 并列死亡越多，两者差得越远。核对数字前先确认软件用的是哪一种。

> **例 3.14（肾上腺样瘤，表 3.19）**：最终模型
> $$\hat h_i(t)=\exp\{0.013A_{2i}+1.342A_{3i}-1.412N_i\}\hat h_0(t)$$
> 其中 $A_2$、$A_3$ 是年龄组指示变量，$N$ 是肾切除术指示变量。基线对应"$<60$ 岁且未手术"。
>
> | 时间 | $\hat h_0(t)$ | $\hat S_0(t)$ | $\hat H_0(t)$ |
> |---|---|---|---|
> | 0 | 0.000 | 1.000 | 0.000 |
> | 5 | 0.050 | 0.950 | 0.051 |
> | 6 | 0.104 | 0.852 | 0.161 |
> | 8 | 0.113 | 0.755 | 0.281 |
> | 9 | 0.237 | 0.576 | 0.552 |
> | 10 | 0.073 | 0.534 | 0.628 |
> | 12 | 0.090 | 0.486 | 0.722 |
> | 14 | 0.108 | 0.433 | 0.836 |
> | 15 | 0.116 | 0.383 | 0.960 |
> | 17 | 0.132 | 0.333 | 1.101 |
> | 18 | 0.285 | 0.238 | 1.436 |
> | 21 | 0.185 | 0.194 | 1.641 |
> | 26 | 0.382 | 0.120 | 2.123 |
> | 35 | 0.232 | 0.092 | 2.387 |
> | 36 | 0.443 | 0.051 | 2.972 |
> | 38 | 0.279 | 0.037 | 3.299 |
> | 48 | 0.299 | 0.026 | 3.655 |
> | 52 | 0.560 | 0.011 | 4.476 |
> | 56 | 0.382 | 0.007 | 4.958 |
> | 68 | 0.421 | 0.004 | 5.504 |
> | 72 | 0.467 | 0.002 | 6.134 |
> | 84 | 0.599 | 0.001 | 7.045 |
> | 108 | 0.805 | 0.000 | 8.692 |
> | 115 | — | 0.000 | — |
>
> 读法：
> - $\hat h_0(t)$ 那一列是**单位时间的风险**（每月的死亡强度），随时间总体上升，但在整个研究期内大致在 0.05–0.8 之间，没有明显的指数增长。
> - $\hat S_0$ 是"$<60$ 岁且未手术"者的生存曲线。中位数是 **12 个月**（$\hat S_0$ 首次 $<0.5$ 的时刻）。
> - $\hat H_0$ 的相邻差与 $\hat h_0\times$ 区间长度接近，这是 (3.21) 的定义使然。
> - 最后一行 $t=115$ 处 $\hat S_0=0$（最后一个观测是死亡），$\hat h_0$ 与 $\hat H_0$ 无定义（区间长度未知）。

### 交互演示：基线风险与个体生存曲线

下图把表 3.19 画出来，并允许你选择年龄组与手术状态，看个体曲线怎样由 $S_0$ 取幂得到。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.9　基线风险、基线生存函数与个体生存曲线</p>
    <p class="viz-sub">肾上腺样瘤数据（36 例，32 个事件）。左：估计的基线风险 $\hat h_0(t)$；右：六种组合的生存曲线，均由 $\hat S_0^{\exp(\eta)}$ 得到。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:200px">
        <label for="hz-scale">风险坐标</label>
        <select id="hz-scale">
          <option value="lin">线性</option>
          <option value="log">对数</option>
        </select>
      </div>
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn on" data-show="all">显示全部</button>
        <button class="btn" data-show="neph">只看手术</button>
        <button class="btn" data-show="non">只看未手术</button>
      </div>
    </div>
    <div style="display:grid;grid-template-columns:1fr 1.35fr;gap:18px">
      <div id="hz-hazard"></div>
      <div id="hz-surv"></div>
    </div>
    <div class="viz-legend" id="hz-legend"></div>
    <div class="viz-readout" id="hz-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var hostH = document.getElementById("hz-hazard");
    var hostS = document.getElementById("hz-surv");
    if (!hostH) return;
    var readout = document.getElementById("hz-readout");
    // 图例：六条曲线只用两种颜色（手术/未手术），靠线型区分年龄组
    var legend = document.getElementById("hz-legend");
    if (legend) {
      legend.innerHTML =
        '<span class="item"><span class="swatch" style="background:var(--series-1)"></span>未手术</span>' +
        '<span class="item"><span class="swatch" style="background:var(--series-2)"></span>手术</span>' +
        '<span class="item">线型：实线 &lt;60　长虚线 60–70　点线 &gt;70</span>';
    }
    var rows = window.SurvData.hypernephroma.map(function (r) {
      return { time: r.time, status: r.status, A2: r.agegp === 2 ? 1 : 0, A3: r.agegp === 3 ? 1 : 0, N: r.neph };
    });
    var fit = window.Surv.coxFit(rows, ["A2", "A3", "N"], { ties: "breslow" });
    var b = fit.beta;
    var scale = "lin", show = "all";

    var groups = [
      { name: "<60，未手术", a2: 0, a3: 0, n: 0, color: "var(--series-1)", dash: null },
      { name: "<60，手术", a2: 0, a3: 0, n: 1, color: "var(--series-2)", dash: null },
      { name: "60–70，未手术", a2: 1, a3: 0, n: 0, color: "var(--series-1)", dash: "5 4" },
      { name: "60–70，手术", a2: 1, a3: 0, n: 1, color: "var(--series-2)", dash: "5 4" },
      { name: ">70，未手术", a2: 0, a3: 1, n: 0, color: "var(--series-1)", dash: "2 3" },
      { name: ">70，手术", a2: 0, a3: 1, n: 1, color: "var(--series-2)", dash: "2 3" },
    ];

    function draw() {
      // ---- 风险 ----
      hostH.innerHTML = "";
      var hp = fit.baseKP.filter(function (r) { return r.h !== null; }).map(function (r) { return [r.t, r.h]; });
      var c1 = new window.Surv.Chart(hostH, {
        height: 300, margin: { top: 18, right: 18, bottom: 46, left: 58 },
        xDomain: [0, 115], yDomain: scale === "log" ? [0.02, 1.2] : [0, 0.95], xTicks: 6, yTicks: 5,
        xLabel: "时间（月）", yLabel: "ĥ₀(t)",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return scale === "log" ? v.toFixed(2) : v.toFixed(2); },
      });
      if (scale === "log") {
        // 对数坐标：手工映射
        var y0 = Math.log(0.02), y1 = Math.log(1.2);
        c1.x = function (v) { return c1.m.left + ((v - 0) / 115) * (c1.W - c1.m.left - c1.m.right); };
        c1.y = function (v) { return c1.H - c1.m.bottom - ((Math.log(v) - y0) / (y1 - y0)) * (c1.H - c1.m.top - c1.m.bottom); };
        c1.x0 = 0; c1.x1 = 115; c1.y0 = 0.02; c1.y1 = 1.2;
        c1.axes();
      } else {
        c1.setScales([0, 115], [0, 0.95]).axes();
      }
      c1.step(hp, { color: "var(--series-1)", width: 2.2 });
      c1.dots(hp, { color: "var(--series-1)", r: 3 });

      // ---- 生存 ----
      hostS.innerHTML = "";
      var c2 = new window.Surv.Chart(hostS, {
        height: 300, margin: { top: 18, right: 18, bottom: 46, left: 58 },
        xDomain: [0, 115], yDomain: [0, 1.02], xTicks: 6, yTicks: 5,
        xLabel: "时间（月）", yLabel: "Ŝ(t)",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); },
      });
      c2.setScales([0, 115], [0, 1.02]).axes();

      var shown = groups.filter(function (g) {
        if (show === "all") return true;
        if (show === "neph") return g.n === 1;
        return g.n === 0;
      });
      shown.forEach(function (g) {
        var eta = b[0] * g.a2 + b[1] * g.a3 + b[2] * g.n;
        var pts = [[0, 1]];
        fit.baseKP.forEach(function (r) {
          pts.push([r.t, Math.pow(r.S, Math.exp(eta))]);
        });
        c2.step(pts, { color: g.color, width: 2, dash: g.dash });
      });
      c2.hline(0.5, { dash: "3 4" });

      // 读数
      var target = [12, 36, 60];
      var html = "";
      target.forEach(function (t) {
        var s0 = 1;
        fit.baseKP.forEach(function (r) { if (r.t <= t) s0 = r.S; });
        html += "<span><span class='k'>$\\hat S_0(" + t + ")$</span><b>" + s0.toFixed(3) + "</b></span>";
      });
      var etaN = b[0] * 0 + b[1] * 0 + b[2] * 1;
      var s0_36 = 1;
      fit.baseKP.forEach(function (r) { if (r.t <= 36) s0_36 = r.S; });
      html += "<span><span class='k'>$<60$ 手术者 $\\hat S(36)$</span><b>" + Math.pow(s0_36, Math.exp(etaN)).toFixed(3) + "</b></span>";
      html += "<span><span class='k'>手术 HR（$<60$）</span><b>" + Math.exp(b[2]).toFixed(3) + "</b></span>";
      readout.innerHTML = html;
    }

    document.getElementById("hz-scale").addEventListener("change", function () {
      scale = this.value; draw();
    });
    document.querySelectorAll("[data-show]").forEach(function (btn) {
      btn.addEventListener("click", function () {
        show = btn.getAttribute("data-show");
        document.querySelectorAll("[data-show]").forEach(function (x) { x.classList.toggle("on", x === btn); });
        draw();
      });
    });
    draw();
    hostH.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

1. 左图的 $\hat h_0(t)$ 是**阶梯函数**，只在事件时间跳变。它不是平滑曲线——这是 (3.21) 的定义，也是非参数估计的必然。把坐标切到对数轴，可以看到这些点大致在一条水平带内波动，说明基线风险在整个随访期内**大致恒定**（本书图 3.4 的结论）。
2. 右图六条曲线**都不相交**。这是比例风险的直接后果：它们都是 $S_0$ 的不同幂次。
3. 手术组（实线）系统性地高于未手术组（虚线）；$>70$ 组（点线）系统性地低于其他两组。
4. 手术的 HR 是 $e^{-1.412}=0.244$，但 $<60$ 手术者相对未手术者的中位生存从 12 个月延长到 **36 个月**——**3 倍**，而不是 $1/0.244=4.1$ 倍。原因同 3.1 节：HR 是瞬时量，中位数是累积量，两者只有在指数分布下才有简单倒数关系。

> **例 3.14（续）**：$<60$ 且手术者的生存函数为 $\{\hat S_0(t)\}^{e^{-1.412}}$，中位生存 **36 个月**（vs 未手术 12 个月）。$>70$ 手术者的生存函数为 $\{\hat S_0(t)\}^{e^{-1.412+1.342}}$，与 $<60$ 未手术者接近——因为 $e^{-0.070}\approx0.93$，几乎抵消。

---

## 3.11 风险校正生存函数

### 3.11.1 平均个体生存曲线

拟合 Cox 模型后，每个人都有自己的 $\hat S_i(t)$。把这些曲线在**每个事件时间**上取平均，得到**风险校正生存函数**（risk-adjusted survivor function）：

$$
\hat S(t)=\frac{1}{n}\sum_{i=1}^{n}\hat S_i(t),\qquad \hat S_i(t)=\{\hat S_0(t)\}^{\exp(\hat{\boldsymbol\beta}'\boldsymbol x_i)} \tag{3.32}
$$

它的用途：与未校正的 KM 估计对比，看"校正协变量"对生存曲线的影响有多大。若两者接近，说明样本中协变量的分布对总体生存经历影响不大；若差别大，说明粗 KM 曲线被协变量构成"污染"了。

> **例 3.15（骨髓瘤）**：最终模型含 Hb 与 Bun，
> $$\hat\eta_i=-0.134\,Hb_i+0.019\,Bun_i$$
> 对 48 名患者逐个算 $\hat S_i(t)$，在每个事件时间取平均。结果与 KM 非常接近：
>
> | 时间 | KM | 风险校正 |
> |---|---|---|
> | 12 月 | 0.634 | 0.610 |
> | 24 月 | 0.376 | 0.360 |
> | 中位数 | 17 月 | 16 月 |
>
> 差别只有 0.02 左右。**原因**：这 48 人的 Hb 与 Bun 分布没有极端偏斜，平均风险评分接近 0，所以平均曲线接近"基线个体"的曲线，而后者又与 KM 接近。若样本中有很多高风险个体，风险校正曲线会明显高于 KM。

### 3.11.2 分组的风险校正曲线

比较两组生存时，若两组的协变量分布不同（观察性研究），粗 KM 曲线会误导。做法有两种。

**方法 A：共同基线 + 组效应**（假定组效应与时间无关）

$$
h_{ij}(t)=\exp(\boldsymbol\beta'\boldsymbol x_{ij}+g_j)h_0(t)
$$

对每组算 $\hat S_{ij}(t)=\{\hat S_0(t)\}^{\exp(\hat\beta'\boldsymbol x_{ij}+\hat g_j)}$，再在组内平均：

$$
\hat S_j(t)=\frac{1}{n_j}\sum_{i=1}^{n_j}\hat S_{ij}(t)
$$

**方法 B：分层基线**（允许组效应随时间变化）

$$
h_{ij}(t)=\exp(\boldsymbol\beta'\boldsymbol x_{ij})h_{0j}(t)
$$

每组有自己的基线风险 $h_{0j}(t)$，$\beta$ 在各组间相同。这就是**分层 Cox 模型**（第 11 章详述）。对每组算 $\hat S_{ij}(t)=\{\hat S_{0j}(t)\}^{\exp(\hat\beta'\boldsymbol x_{ij})}$，再组内平均。

两者的区别：方法 A 假定 HR 恒定，方法 B 不假定。方法 B 更一般，但代价是组间的直接比较只能通过 $\beta$（协变量效应），组效应本身被基线吸收，无法给出一个"组间 HR"。**若要报告组间 HR，用 A；若只想画校正后的曲线，B 更稳健。**

**"平均个体"法的批评**：另一种常见做法是先算每组的协变量均值 $\bar{\boldsymbol x}_j$，再算

$$
\tilde S_j(t)=\{\hat S_{0j}(t)\}^{\exp(\hat{\boldsymbol\beta}'\bar{\boldsymbol x}_j)}
$$

问题：

- 对**分类变量**，均值没有意义。比如糖尿病指示变量均值 0.1，对应"10% 糖尿病"的个体，不存在。
- 即使全是连续变量，均值组合也可能落在数据云之外（比如身高 170、体重 50 的"平均人"可能没有）。
- 平均个体的生存曲线可能与个体曲线的平均**形态不同**（Jensen 不等式：$\{\bar S\}^{\exp(\cdot)}$ 不等于 $\overline{\{S\}^{\exp(\cdot)}}$）。

**正确做法是"先算个体曲线，再平均"**，不是"先平均协变量，再算曲线"。两者的差别在非线性变换下不可忽略。

> **例 3.16（前列腺癌）**：分层 Cox 模型（按治疗分层），协变量 Size 与 Index：
> $$\hat\eta_{ij}=0.0673\,Size_{ij}+0.6532\,Index_{ij}$$
> 在每个事件时间，组内平均个体生存曲线，得到图 3.8 的风险校正曲线。结果：**校正后两组的差异缩小**——DES 相对安慰剂的粗 HR 是 0.14，校正 Size 与 Index 后是 0.33。原因同例 3.12：DES 组病人预后更好，粗曲线把"预后好"算成了"治疗好"。
>
> 注意这里的 0.0673 与 0.6532 是**分层模型**的估计，与例 3.12 的 0.083 与 0.710（不分层）不同。分层模型不估计治疗效应，$\beta$ 只利用层内比较，所以数值会变。这也说明：**同一批数据、不同模型，系数不可混用**。

### 交互演示：风险校正 vs 未校正

下图对比骨髓瘤数据的 KM 曲线与风险校正曲线，并允许你放大 Hb 的效应，观察校正的影响怎样随协变量强度变化。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.10　风险校正生存函数与 Kaplan-Meier</p>
    <p class="viz-sub">骨髓瘤数据。滑块把 $\hat\beta_{Hb}$ 乘以一个倍数（教学用的敏感性实验，不是重新拟合），观察平均个体曲线如何偏离 KM。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:250px">
        <label for="ra-mult">Hb 系数的倍数 <output id="ra-mult-out">1.0</output></label>
        <input type="range" id="ra-mult" min="0" max="3" step="0.1" value="1">
      </div>
    </div>
    <div id="ra-chart"></div>
    <div class="viz-readout" id="ra-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Kaplan-Meier（未校正）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>风险校正（平均个体）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ra-chart");
    if (!host) return;
    var slider = document.getElementById("ra-mult");
    var out = document.getElementById("ra-mult-out");
    var readout = document.getElementById("ra-readout");
    var rows = window.SurvData.myeloma;
    var fit = window.Surv.coxFit(rows, ["hb", "bun"], { ties: "breslow" });
    var bHb = fit.beta[0], bBun = fit.beta[1];
    var kmRes = window.Surv.km(rows.map(function (r) { return r.time; }), rows.map(function (r) { return r.status; }));
    var evT = [];
    rows.forEach(function (r) { if (r.status === 1 && evT.indexOf(r.time) < 0) evT.push(r.time); });
    evT.sort(function (a, b) { return a - b; });

    function draw() {
      var mult = parseFloat(slider.value);
      out.textContent = mult.toFixed(1);
      var b = bHb * mult;
      // 基线 S0 at each event time
      function S0at(t) {
        var s = 1;
        fit.baseKP.forEach(function (r) { if (r.t <= t) s = r.S; });
        return s;
      }
      var adj = evT.map(function (t) {
        var s0 = S0at(t), sum = 0;
        rows.forEach(function (r) {
          var eta = b * r.hb + bBun * r.bun;
          sum += Math.pow(s0, Math.exp(eta));
        });
        return [t, sum / rows.length];
      });
      // 延长到最后
      var last = kmRes.lastT;
      var adjPts = [[0, 1]].concat(adj);
      if (adjPts[adjPts.length - 1][0] < last) adjPts.push([last, adjPts[adjPts.length - 1][1]]);
      var kmPts = [[0, 1]].concat(kmRes.steps.map(function (s) { return [s.t, s.S]; }));
      if (kmPts[kmPts.length - 1][0] < last) kmPts.push([last, kmPts[kmPts.length - 1][1]]);

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 320, margin: { top: 20, right: 24, bottom: 46, left: 58 },
        xDomain: [0, 80], yDomain: [0, 1.02], xTicks: 8, yTicks: 5,
        xLabel: "时间（月）", yLabel: "S(t)",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); },
      });
      c.setScales([0, 80], [0, 1.02]).axes();
      c.step(kmPts.filter(function (p) { return p[0] <= 80; }), { color: "var(--series-1)", width: 2.2 });
      c.step(adjPts.filter(function (p) { return p[0] <= 80; }), { color: "var(--series-2)", width: 2.2 });
      c.hline(0.5, { dash: "3 4" });

      function medAt(pts) {
        for (var i = 0; i < pts.length; i++) if (pts[i][1] < 0.5) return pts[i][0];
        return null;
      }
      function at(pts, t) {
        var v = 1;
        for (var i = 0; i < pts.length; i++) { if (pts[i][0] <= t) v = pts[i][1]; else break; }
        return v;
      }
      readout.innerHTML =
        "<span><span class='k'>当前 $\\beta_{Hb}$</span><b>" + b.toFixed(3) + "</b></span>" +
        "<span><span class='k'>S(24) KM / 校正</span><b>" + at(kmPts, 24).toFixed(3) + " / " + at(adjPts, 24).toFixed(3) + "</b></span>" +
        "<span><span class='k'>中位数 KM / 校正</span><b>" + (medAt(kmPts) || "—") + " / " + (medAt(adjPts) || "—") + " 月</b></span>";
    }
    slider.addEventListener("input", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

1. 倍数 = 1（真实拟合）时，两条曲线几乎重合（12 月 0.610 vs KM 0.634）。这就是例 3.15 的结论。
2. **只有当模型不含任何协变量时**，校正曲线才严格等于 KM（3.10.3 节）。倍数调到 0 只是"把 Hb 的系数置零、但保留原模型的基线"，并不等于重新拟合一个只含 Bun 的模型，所以曲线不会回到 KM（12 月 0.200）——这本身是一个有用的提醒：**改变系数而不重新估计基线，得到的不是任何模型的拟合结果**。
3. 倍数增大，校正曲线**系统性地高于** KM（12 月从 0.610 升到 0.835、0.935）。原因是 Jensen 不等式：$S_0<1$ 时，$s_0^{e^{\eta}}$ 作为 $\eta$ 的函数是凸的，所以
   $$\frac{1}{n}\sum_i S_0^{\exp(\eta_i)}\ \geqslant\ S_0^{\exp(\bar\eta)}$$
   即"个体曲线的平均"高于"平均风险个体的曲线"。风险评分的离散程度越大，这个差距越大。
4. **风险校正曲线不是"调整后的真实曲线"**，而是"这批人的协变量分布下，平均生存经历的模型概括"。它的解释依赖于样本的协变量分布，不能外推到别的人群。

> **易错点**：把风险校正曲线当作"消除混杂后的因果曲线"。它只是**描述性**的平均，不是因果推断。要估计因果效应，需要设计（随机化）或更严格的因果方法（倾向评分、工具变量等），第 11 章的标准化风险比也只是其中一种。

---

## 3.12 一致性、预测能力与解释的变异

一个模型可能"每个系数都显著"，但仍然**预测得很差**。这一节回答另一个问题：这个模型把病人分得开吗？解释了多少变异？

### 3.12.1 一致性：c 统计量

**c 统计量**（Harrell, Lee & Mark, 1996）估计的是：

> 随机取两个病人，**生存时间较短的那个恰好是风险评分较高（预测生存时间较短）的那个**的概率。

计算规则：

1. 考虑所有**可判断**的配对：两人都死亡；或一人死亡、另一人在其死亡时间之后才删失。
2. **不可判断**的配对：两人都删失；或一人的删失发生在另一人死亡之前。
3. 在可判断的配对中，若风险评分高的人确实先死，记为**一致**（concordant）；否则**不一致**（discordant）；评分相等记 **tie**（算半个）。
4. $c=(\text{一致}+\frac12\text{tie})/(\text{一致}+\text{不一致}+\text{tie})$。

性质：

- 取值 0–1；0.5 = 没有区分能力；> 0.7 通常认为"相当好"；
- **受删失模式影响**：删失越多，可判断的配对越少，c 的方差越大，而且删失不是随机的时会有偏。

> **例 3.17（骨髓瘤）**：
>
> | 模型 | c | se |
> |---|---|---|
> | Hb + Bun | 0.67 | 0.053 |
> | 全模型（7 变量） | 0.71 | 0.048 |
>
> 全模型只比选择模型高 0.04。这与 $-2\log\hat L$ 的差别（199.70 vs 202.94）一致：多出的 5 个变量对**区分**能力的贡献很小。注意 c 的标准误约 0.05，0.04 的差别在误差范围内。

### 3.12.2 Gönen–Heller $K$

c 统计量依赖删失模式。**Gönen–Heller $K$** 绕开这个问题：它估计的是

$$
K=\mathrm{P}(T_i>T_j\mid \eta_i\leqslant\eta_j)
$$

即"风险评分较低的人活得更久"的概率，用全部 $n(n-1)/2$ 个配对，不需要判断谁先死：

$$
\hat K=\frac{2}{n(n-1)}\sum_{i<j}\left\{\frac{I\{(\hat\eta_j-\hat\eta_i)<0\}}{1+\exp(\hat\eta_j-\hat\eta_i)}
+\frac{I\{(\hat\eta_i-\hat\eta_j)<0\}}{1+\exp(\hat\eta_i-\hat\eta_j)}\right\}
$$

直观理解：对每一对，用**模型预测的生存概率**（logistic 形式）给这对"谁活得更久"打分，再对所有配对平均。它不需要知道实际谁先死，所以不受删失影响——代价是它衡量的是"模型内部的区分度"，而不是"模型与观测的一致性"。

> **例 3.17（续）**：Hb+Bun 的 $K=0.67$（se 0.041），全模型 $K=0.68$（se 0.040）。与 c 统计量几乎相同——因为这个数据删失很少（12/48），c 统计量的可判断配对接近全部。

### 3.12.3 $D$ 统计量

**Royston–Sauerbrei $D$** 衡量风险评分的**离散程度**，可以理解为"风险评分能够拉开多大差距"。

算法：

1. 把风险评分 $\hat\eta_i$ 排序，得 $\hat\eta_{(1)}<\cdots<\hat\eta_{(n)}$；
2. 给第 $i$ 个次序配一个**正态评分**（normal score）：
   $$
   z_{(i)}=\Phi^{-1}\left\{\frac{i-3/8}{n+1/4}\right\}
   $$
3. 用 $z_{(i)}/\sqrt{8/\pi}$ 作为唯一协变量，拟合 Cox 模型；
4. 该协变量的系数就是 $D$，其标准误由拟合给出。

$\sqrt{8/\pi}$ 是正态评分的标准差，除掉它使 $D$ 与风险评分的标准差同尺度。

解释：$D$ 近似等于"风险评分在个体间的标准差"（在比例风险模型下，$\eta$ 的分布越分散，$D$ 越大）。$D=1$ 意味着风险评分的一个标准差对应 $e^1=2.72$ 倍的风险比。

> **例 3.17（续）**：Hb+Bun 的 $D=1.008$（se 0.351），全模型 $D=1.236$（se 0.346）。$D$ 约是其标准误的 3 倍，说明模型有"一定的"预后区分能力，但不算强。
>
> **复算说明**：我们用 Blom 正态评分 $z_{(i)}=\Phi^{-1}\{(i-3/8)/(n+1/4)\}$ 重算，得到 $D=0.983$（se 0.348）与 $1.205$（se 0.344），与书中 1.008/1.236 相差约 0.03。差异来自正态评分的具体形式（van der Waerden、Hazen、Tukey 等变体给出的 $D$ 在 0.97–1.03 之间）与软件实现细节。**本书数值以书为准，复算值用于说明量级。**

### 3.12.4 解释的变异：三个 $R^2$

线性回归里 $R^2$ 是"模型解释的方差比例"。生存数据没有直接的"方差"，所以有多个推广。

**(1) Kent–O'Quigley $R_P^2$**

$$
R_P^2=\frac{\hat V_P}{\hat V_P+\pi^2/6} \tag{3.36}
$$

其中 $\hat V_P=\hat{\boldsymbol\beta}'\mathbf S\hat{\boldsymbol\beta}$ 是风险评分在个体间的**样本方差**（直接对 $n$ 个 $\hat\eta_i$ 求方差即可）。分母中的 $\pi^2/6\approx1.645$ 是"残差方差"的类比——它来自 Cox 模型下风险评分的渐近方差（第 5 章 5.14 节会解释）。

**(2) Royston–Sauerbrei $R_D^2$**

$$
R_D^2=\frac{D_0^2}{D_0^2+\pi^2/6},\qquad D_0=D/\sqrt{8/\pi} \tag{3.37}
$$

形式与 $R_P^2$ 相同，只是把 $\hat V_P$ 换成 $D_0^2$。$D_0$ 也可以直接由"用未缩放的正态评分拟合 Cox"得到。

**(3) Kent–O'Quigley $R_W^2$**

$$
R_W^2=1-\exp(-\tilde W) \tag{3.38}
$$

其中 $\tilde W$ 是**似然比统计量的期望值**的估计：

$$
\tilde W=2\left[(1-\tilde\omega)\Psi(1)+\log\Gamma(\tilde\omega)+\log\left\{n^{-1}\sum_{i=1}^{n}\exp(-\tilde\omega z_i)\right\}\right]
$$

$z_i=\hat{\boldsymbol\beta}'(\boldsymbol x_i-\bar{\boldsymbol x})$，$\Psi$ 是 digamma 函数，$\tilde\omega$ 是方程

$$
\Psi(1)-\Psi(\omega)+\sum_{i=1}^{n}\frac{\exp(-\omega z_i)}{\sum_{l=1}^{n}\exp(-\omega z_l)}z_i=0
$$

的解，$\Psi(1)=-\lambda$，$\lambda=0.577216$ 是欧拉常数。

这个公式看起来很吓人，但它有清晰的直觉：$R_W^2$ 把"这个模型的似然比统计量，在重复抽样下平均有多大"换算成 0–1 的比例。它不需要拟合第二个模型，只依赖风险评分的分布。

> **例 3.17（续，表 3.20）**：
>
> | 度量 | Hb + Bun | 全模型 |
> |---|---|---|
> | $R_P^2$ | 0.27 | 0.31 |
> | $R_D^2$ | 0.20 | 0.27 |
> | $R_W^2$ | 0.30 | 0.34 |
>
> 三个度量都给出"约 30% 的变异被解释"，彼此接近。这说明它们虽然公式不同，衡量的东西大体一致。**约 70% 的变异未被解释**，提示模型还有改进空间——可能需要测量更多的变量。
>
> **复算说明**：我们复算 $R_P^2=0.273/0.309$、$R_W^2=0.303/0.338$，与书中 0.27/0.31、0.30/0.34 完全一致（四舍五入）。$R_D^2$ 复算为 0.187/0.257，书中为 0.20/0.27，差异来自 $D$ 的差异（见上）。

> **该报告哪一个？** 三个都可以，但要**报告同一个**用于比较不同模型。$R_P^2$ 最容易手算（只要风险评分的方差），$R_W^2$ 性质最好（受删失影响最小），$R_D^2$ 与 $D$ 配套。不要在一个表里混用不同来源的 $R^2$。

### 3.12.5 模型验证

**用拟合模型的数据去评价模型，一定偏乐观**。因为 $\hat\beta$ 已经"看过"这些数据，模型在训练集上的表现系统性地高于在新数据上的表现。

两种验证：

- **外部验证**：用独立数据集（不同地区、不同时间、不同医院）。最理想，但常常没有。
- **内部验证**：把数据随机分成**建模集**与**验证集**。建模集定模型，验证集算 c、$D$、$R^2$。
  - 验证集最多占 50%；小数据集取 20%–40%；
  - 验证集至少要有 **100 个事件**，否则这些度量的标准误太大，没有判断价值。

> **教学补充**：数据拆分浪费数据，而且单次拆分的验证结果方差很大。更好的内部验证是**交叉验证**或**bootstrap 乐观度校正**（Harrell 的方法）：在 bootstrap 样本上拟合、在原样本上评价，重复 200–500 次，用平均乐观度校正表观性能。R 的 `rms::validate()` 实现了这套流程。本书只介绍了数据拆分，因为它是概念上最直接的。

> **易错点**：把表观（apparent）c 统计量当作模型的真实性能报告。论文里写"c = 0.71"而不说明是否经过验证，读者无法判断这个数字乐观了多少。样本小、变量多时，乐观偏差可以大到 0.1 以上。

### 交互演示：一致性、$D$ 与 $R^2$

下图允许你切换模型，实时看四个度量怎样随模型复杂度变化。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.11　预测能力度量随模型复杂度的变化</p>
    <p class="viz-sub">骨髓瘤数据。切换模型，观察 c、$K$、$R_P^2$（都在 0–1 之间）如何变化；$D$ 无上限，数值列在读数里。注意全模型并不比选择模型好多少。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;gap:8px;flex-wrap:wrap">
        <button class="btn" data-m="hb">Hb</button>
        <button class="btn" data-m="bun">Bun</button>
        <button class="btn on" data-m="hbbun">Hb + Bun</button>
        <button class="btn" data-m="bunhbprot">Bun + Hb + 蛋白</button>
        <button class="btn" data-m="full">全模型（7 变量）</button>
      </div>
    </div>
    <div id="perf-chart"></div>
    <div class="viz-readout" id="perf-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("perf-chart");
    if (!host) return;
    var readout = document.getElementById("perf-readout");
    var rows = window.SurvData.myeloma;
    var models = {
      hb: ["hb"],
      bun: ["bun"],
      hbbun: ["hb", "bun"],
      bunhbprot: ["bun", "hb", "protein"],
      full: ["age", "sex", "bun", "ca", "hb", "pcells", "protein"],
    };
    var cache = {};
    function metrics(covs) {
      var key = covs.join(",");
      if (cache[key]) return cache[key];
      var f = window.Surv.coxFit(rows, covs, { ties: "breslow" });
      var eta = rows.map(function (r) {
        return covs.reduce(function (s, c, j) { return s + f.beta[j] * r[c]; }, 0);
      });
      var n = eta.length;
      var mean = eta.reduce(function (a, b) { return a + b; }, 0) / n;
      var V = eta.reduce(function (a, b) { return a + (b - mean) * (b - mean); }, 0) / (n - 1);
      var RP2 = V / (V + Math.PI * Math.PI / 6);
      // D
      var ord = eta.map(function (v, i) { return i; }).sort(function (a, b) { return eta[a] - eta[b]; });
      var z = new Array(n);
      ord.forEach(function (idx, i) {
        z[idx] = window.Surv.qnorm((i + 1 - 3 / 8) / (n + 1 / 4));
      });
      var rows2 = rows.map(function (r, i) { return Object.assign({}, r, { ns: z[i] }); });
      var f2 = window.Surv.coxFit(rows2, ["ns"], { ties: "breslow" });
      var D = f2.beta[0] * Math.sqrt(8 / Math.PI);
      var Dse = f2.se[0] * Math.sqrt(8 / Math.PI);
      var RD2 = f2.beta[0] * f2.beta[0] / (f2.beta[0] * f2.beta[0] + Math.PI * Math.PI / 6);
      var res = { c: f.concordance.c, K: f.gonenHeller, D: D, Dse: Dse, RP2: RP2, RD2: RD2, q: covs.length, l2: -2 * f.ll };
      cache[key] = res;
      return res;
    }
    var cur = "hbbun";

    function draw() {
      var covs = models[cur];
      var m = metrics(covs);
      // c、K 的上限是 1；D 与 R²_P 没有上限。放在同一纵轴上 D 会压扁其余三项，
      // 所以只画共享 [0,1] 尺度的 c、K 与 R²_P，D 在读数里单独给出。
      var keys = ["c", "K", "RP2"];
      var names = { c: "c 统计量", K: "Gönen–Heller K", D: "D 统计量", RP2: "R²_P" };
      var maxv = 1;

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 280, margin: { top: 24, right: 24, bottom: 46, left: 70 },
        xDomain: [0, 3], yDomain: [0, maxv], xTicks: 3, yTicks: 5,
        xLabel: "", yLabel: "取值（0–1）",
        xFormat: function (v) { return Math.round(v) >= 0 && Math.round(v) < 3 ? names[keys[Math.round(v)]] : ""; },
        yFormat: function (v) { return v.toFixed(2); },
      });
      c.setScales([0, 3], [0, maxv]).axes();
      keys.forEach(function (k, j) {
        c.rect(j + 0.2, 0, 0.6, m[k], { color: "var(--series-" + (j + 1) + ")", opacity: 0.85, radius: 3 });
        c.label(j + 0.5, m[k], m[k].toFixed(2), { anchor: "middle", dy: -8 });
      });
      c.hline(0.5, { dash: "3 4", color: "var(--line-strong)" });

      readout.innerHTML =
        "<span><span class='k'>参数个数</span><b>" + m.q + "</b></span>" +
        "<span><span class='k'>−2logL</span><b>" + m.l2.toFixed(3) + "</b></span>" +
        "<span><span class='k'>c</span><b>" + m.c.toFixed(3) + "</b></span>" +
        "<span><span class='k'>K</span><b>" + m.K.toFixed(3) + "</b></span>" +
        "<span><span class='k'>D（se）</span><b>" + m.D.toFixed(3) + "（" + m.Dse.toFixed(3) + "）</b></span>" +
        "<span><span class='k'>$R^2_P$</span><b>" + m.RP2.toFixed(3) + "</b></span>";
    }
    document.querySelectorAll("[data-m]").forEach(function (b) {
      b.addEventListener("click", function () {
        cur = b.getAttribute("data-m");
        document.querySelectorAll("[data-m]").forEach(function (x) { x.classList.toggle("on", x === b); });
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

**观察要点**：

1. 从 Hb 单独（c≈0.63）到 Hb+Bun（0.67），c 明显上升；再加 5 个变量到全模型（0.71），只上升 0.04。**边际收益迅速递减**。
2. $D$ 从单变量的 0.7 左右升到 1.2，与 $R_P^2$ 的上升同步——它们都在衡量"风险评分有多分散"。
3. c 与 $K$ 几乎一样，因为删失少。删失多时两者会分开。
4. 四个度量**方向一致但数值不同**。不要拿 c 的 0.67 与 $R^2$ 的 0.27 直接比大小——它们不是同一个尺度。

---

## 3.13 时间依赖 ROC

c 统计量是**整体**的一致性。但模型的短期预测能力未必等于长期：一个模型可能擅长预测 6 个月内的死亡，却不擅长 2 年。**时间依赖 ROC** 给出每个时点的区分能力。

### 3.13.1 灵敏度与特异度

诊断检验把个体判为"有病"或"无病"，有两类错误：

- **假阴性**：有病者被判为无病；
- **假阳性**：无病者被判为有病。

$$
\text{灵敏度}=\mathrm{P}(\text{判为有病}\mid\text{真有病}),\qquad
\text{特异度}=\mathrm{P}(\text{判为无病}\mid\text{真无病})
$$

$1-\text{特异度}$ 是**假阳性率**。

> **例 3.18（COVID-19 侧流装置）**：8223 人同时做 RT-PCR（金标准）与 LFD。LFD 灵敏度 $339/677=50.1\%$，特异度 $7525/7546=99.7\%$。这个装置"判有病"的能力只有一半，但"判无病"几乎不会错。两个数字必须一起报告，单看一个会误导。

### 3.13.2 生物标志物与 logistic 模型

生物标志物（biomarker）是连续测量的指标，值越高越提示有病。用 logistic 模型：

$$
\mathrm{logit}(p_i)=\log\left(\frac{p_i}{1-p_i}\right)=\beta_0+\beta_1x_i \tag{3.39}
$$

拟合后 $\hat p_i$ 是个体患病的估计概率。取阈值 $c$，$x_i>c$ 判为有病。

> **注意本书式号**：3.13.2 节的 logistic 模型在中文版里编号为 (3.38)，但下一节的条件概率公式也用 (3.39)。为避免混淆，本讲义把 logistic 模型记为 (3.39)，把贝叶斯公式单独标为 (3.40)。**引用时以原书为准，这里只是为了排版清楚。**

### 3.13.3 ROC 曲线与 AUC

把不同阈值下的**灵敏度**对 **$1-$特异度** 作图，就是 ROC 曲线。

- 左上角 $(0,1)$ = 完美区分；
- 对角线 = 没有区分能力（真阳性率 = 假阳性率）；
- 曲线越靠左上，区分能力越强。

**AUC**（曲线下面积）：

- 0.5 = 无区分能力；
- 1.0 = 完美；
- 有直观的概率解释：随机取一个有病者、一个无病者，有病者的标志物值更高的概率。

### 3.13.4 时间依赖 ROC

结局是"事件发生时间"时，状态随时间变。定义**疾病状态**

$$
D(t)=0\ \text{若}\ T<t,\qquad D(t)=1\ \text{若}\ T\geqslant t
$$

（本书的定义：$t$ 时刻仍存活/未发病者 $D(t)=1$。注意这与直觉相反——"disease status"为 1 表示**无病**。读公式时务必对照原文。）

灵敏度与特异度：

$$
\mathrm{sens}(t,c)=\mathrm{P}(X>c\mid D(t)=1),\qquad
\mathrm{spec}(t,c)=\mathrm{P}(X\leqslant c\mid D(t)=0)
$$

用贝叶斯公式

$$
\mathrm{P}(A\mid B)=\frac{\mathrm{P}(B\mid A)\mathrm{P}(A)}{\mathrm{P}(B)} \tag{3.40}
$$

展开：

$$
\mathrm{sens}(t,c)=\frac{\{1-S(t\mid X>c)\}\mathrm{P}(X>c)}{1-S(t)},\qquad
\mathrm{spec}(t,c)=\frac{S(t\mid X\leqslant c)\mathrm{P}(X\leqslant c)}{S(t)}
$$

用 KM 估计 $S(t)$、$S(t\mid X>c)$、$S(t\mid X\leqslant c)$，用样本比例估计 $\mathrm{P}(X\leqslant c)=\hat p_X(c)$：

$$
\widehat{\mathrm{sens}}(t,c)=\frac{\{1-\hat S(t\mid X>c)\}\{1-\hat p_X(c)\}}{1-\hat S(t)} \tag{3.41}
$$

$$
\widehat{\mathrm{spec}}(t,c)=\frac{\hat S(t\mid X\leqslant c)\,\hat p_X(c)}{\hat S(t)} \tag{3.42}
$$

> **本书式号**：中文版把这两式编为 (3.42)、(3.43)。本讲义为与前文一致，编为 (3.41)、(3.42)；下一段的加权 KM 版本对应原书 (3.44)–(3.46)。**引用原书时请核对式号。**

KM 版本的**两个问题**：

1. 估计出的 sens 与 $1-$spec **不一定是 $c$ 的单调函数**（理论上应该是），导致 ROC 曲线出现"回头"的锯齿；
2. $S(t\mid X>c)$ 的 KM 估计假定**删失与 $X$ 独立**。若随访强度依赖于标志物值，这个假定不成立。

**最近邻平滑加权 KM**（替代方法）：

$$
\hat S_\omega(t,c)=n^{-1}\sum_{i=1}^{n}\hat S_\omega(t\mid X=x_i)I(x_i>c)
$$

$$
\hat S_\omega(t\mid X=x_i)=\prod_{s\leqslant t}\left\{1-\frac{\sum_j K_\omega(x_i,x_j)I(t_j=s)\delta_j}{\sum_j K_\omega(x_i,x_j)I(t_j\geqslant s)}\right\} \tag{3.43}
$$

$$
K_\omega(x_i,x_j)=\begin{cases}1&\text{若 }|\hat p_X(x_i)-\hat p_X(x_j)|<\omega\\0&\text{否则}\end{cases}
$$

即：对每个个体，只用"标志物分位数相近"的邻居来估计它的条件生存函数。$\omega$ 是平滑参数，$0<2\omega<1$，且为保证一致性需 $\omega<n^{-1/3}$；常用 **0.05**。

由 $\hat S_\omega$ 得到

$$
\widehat{\mathrm{sens}}(t,c)=\frac{1-\hat p_X(c)-\hat S_\omega(t,c)}{1-\hat S_\omega(t,-\infty)} \tag{3.44}
$$

$$
\widehat{\mathrm{spec}}(t,c)=1-\frac{\hat S_\omega(t,c)}{\hat S_\omega(t,-\infty)} \tag{3.45}
$$

> **例 3.19（骨髓瘤，KM 版）**：风险评分 $\hat\eta_i=-0.1336\,Hb_i+0.0186\,Bun_i$，在 6、12、18、24 月构造 ROC。本书报告的 AUC 为 **0.793、0.730、0.686、0.600**——预测能力随时间**减弱**。
>
> **例 3.20（骨髓瘤，NN 版）**：$\omega=0.05$，AUC 为 **0.753、0.683、0.690、0.609**，略低于 KM 版，结论相同：6 个月时预测最好。
>
> **复算说明**：我们用 KM 公式 (3.41)–(3.42) 复算，得到 AUC 为 **0.761、0.691、0.686、0.605**；用 NN 公式 (3.44)–(3.45) 得到 **0.762、0.696、0.670、0.585**。与书中数值有 0.01–0.04 的差别，且 18/24 月的排序与书中不完全一致。我们做过网格搜索（严格/非严格不等式、$p_X$ 的定义、AUC 的积分方向），没有找到能精确复现书中四个数的组合。**判断：这是软件实现细节的差异**（例如对 $D(t)$ 的定义、对并列的处理、AUC 的数值积分方式），不是公式错误。书中数值以书为准；复算值用于说明"量级与趋势一致"。
>
> **重要的不是小数点后第三位，而是趋势**：AUC 从 6 个月的 0.7–0.8 降到 24 个月的 0.6 左右。风险评分对短期死亡有中等区分能力，对长期死亡接近"抛硬币"。

### 交互演示：时间依赖 ROC

下图让你选择时间点与方法（KM 或 NN），实时计算 ROC 与 AUC。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 3.12　时间依赖 ROC：KM 与最近邻平滑</p>
    <p class="viz-sub">骨髓瘤数据，风险评分 $-0.1336\,Hb+0.0186\,Bun$。切换时间点与方法，观察曲线与 AUC。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:200px">
        <label for="roc-time">时间点（月）</label>
        <select id="roc-time">
          <option value="6">6</option>
          <option value="12">12</option>
          <option value="18">18</option>
          <option value="24">24</option>
        </select>
      </div>
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn on" data-method="km">Kaplan-Meier</button>
        <button class="btn" data-method="nn">最近邻（ω=0.05）</button>
      </div>
    </div>
    <div id="roc-chart"></div>
    <div class="viz-readout" id="roc-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("roc-chart");
    if (!host) return;
    var readout = document.getElementById("roc-readout");
    var sel = document.getElementById("roc-time");
    var rows = window.SurvData.myeloma;
    var fit = window.Surv.coxFit(rows, ["hb", "bun"], { ties: "breslow" });
    var score = rows.map(function (r) { return fit.beta[0] * r.hb + fit.beta[1] * r.bun; });
    var method = "km";
    var cache = {};

    function getROC(t, m) {
      var key = t + "|" + m;
      if (cache[key]) return cache[key];
      var res = m === "km"
        ? window.Surv.tdROC(rows, score, t)
        : window.Surv.tdROCNN(rows, score, t, { omega: 0.05 });
      cache[key] = res;
      return res;
    }

    function draw() {
      var t = parseFloat(sel.value);
      var res = getROC(t, method);
      var pts = res.points;

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 340, margin: { top: 20, right: 24, bottom: 48, left: 58 },
        xDomain: [0, 1], yDomain: [0, 1], xTicks: 6, yTicks: 6,
        xLabel: "1 − 特异度（假阳性率）", yLabel: "灵敏度",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); },
      });
      c.setScales([0, 1], [0, 1]).axes();
      // 对角线
      c.line([[0, 0], [1, 1]], { color: "var(--line-strong)", width: 1.4, dash: "4 4" });
      // ROC
      c.line(pts.map(function (p) { return [p.fpr, p.sens]; }), { color: "var(--series-1)", width: 2.4 });
      c.dots(pts.filter(function (_, i) { return i % 6 === 0; }).map(function (p) { return [p.fpr, p.sens]; }),
        { color: "var(--series-1)", r: 2.6 });

      readout.innerHTML =
        "<span><span class='k'>时间</span><b>" + t + " 月</b></span>" +
        "<span><span class='k'>方法</span><b>" + (method === "km" ? "Kaplan-Meier" : "最近邻 ω=0.05") + "</b></span>" +
        "<span><span class='k'>AUC（复算）</span><b>" + res.auc.toFixed(3) + "</b></span>" +
        "<span><span class='k'>S(t)</span><b>" + res.Sall.toFixed(3) + "</b></span>";
    }
    sel.addEventListener("change", draw);
    document.querySelectorAll("[data-method]").forEach(function (b) {
      b.addEventListener("click", function () {
        method = b.getAttribute("data-method");
        document.querySelectorAll("[data-method]").forEach(function (x) { x.classList.toggle("on", x === b); });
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

**观察要点**：

1. 6 个月的曲线明显向左上凸（AUC 约 0.76），24 个月的曲线贴近对角线（AUC 约 0.60）。
2. KM 版的曲线**不单调**——你会看到小段的"回头"。这是 3.13.4 节提到的第一个问题。
3. 切到 NN 版，曲线变平滑、单调，但 AUC 略有变化（12 月从 0.691 变 0.696，18 月从 0.686 变 0.670）。**平滑不是免费的**：它引入偏差，换取单调性与对删失假设的稳健性。
4. $\omega=0.05$ 意味着每个个体用约 10% 的样本（$2\omega$）作为邻居。$\omega$ 越大越平滑、偏差越大；越小越接近 KM、方差越大。

> **易错点**：
> - 把 AUC 当作"预测准确率"。AUC 0.7 不表示"70% 的病人预测正确"，它是配对比较的概率。
> - 比较不同时间点的 AUC 时，不同时间点的"病例"与"对照"是不同的集合，**AUC 的下降不一定意味着模型变差**——也可能是因为早期死亡更容易被预测（预后差的人很快死亡，风险评分自然分得开）。
> - 用同一批数据既选模型又算 AUC，结果偏乐观。

---

## 3.14 比例风险模型与 log-rank 检验

第 2 章的 log-rank 检验与 Cox 模型不是两套东西。本节证明：**在适当的结处理下，Cox 模型对"治疗效应为零"的得分检验，就是 log-rank 检验。**

### 3.14.1 两组、无并列

设 $X=1$ 表示第 I 组、$X=0$ 表示第 II 组。$t_{(j)}$ 处两组死亡数为 $d_{1j}$、$d_{2j}$，风险人数为 $n_{1j}$、$n_{2j}$，总数 $n_j=n_{1j}+n_{2j}$，$d_j=d_{1j}+d_{2j}$。

无并列时 $d_j=1$，偏似然为

$$
L(\beta)=\prod_{j=1}^{r}\frac{\exp(\beta x_{(j)})}{\sum_{l=1}^{n_j}\exp(\beta x_l)} \tag{3.46}
$$

$x_{(j)}$ 是 $t_{(j)}$ 死亡者的 $X$ 值。分母中 $n_{1j}$ 个个体 $X=1$、$n_{2j}$ 个 $X=0$，所以

$$
\sum_{l=1}^{n_j}e^{\beta x_l}=n_{1j}e^{\beta}+n_{2j}
$$

于是

$$
\log L(\beta)=d_1\beta-\sum_{j=1}^{r}\log\{n_{1j}e^{\beta}+n_{2j}\} \tag{3.47}
$$

其中 $d_1=\sum_j d_{1j}$ 是第 I 组的总死亡数。

得分与信息：

$$
u(\beta)=\frac{\partial\log L}{\partial\beta}=\sum_{j=1}^{r}\left(d_{1j}-\frac{n_{1j}e^{\beta}}{n_{1j}e^{\beta}+n_{2j}}\right)
$$

$$
i(\beta)=-\frac{\partial^2\log L}{\partial\beta^2}=\sum_{j=1}^{r}\frac{n_{1j}n_{2j}e^{\beta}}{(n_{1j}e^{\beta}+n_{2j})^2}
$$

在 $\beta=0$ 处：

$$
u(0)=\sum_{j=1}^{r}\left(d_{1j}-\frac{n_{1j}}{n_{1j}+n_{2j}}\right)=U_L
$$

$$
i(0)=\sum_{j=1}^{r}\frac{n_{1j}n_{2j}}{(n_{1j}+n_{2j})^2}=V_L
$$

**这正是第 2 章式 (2.20) 与 (2.22) 的 $U_L$ 与 $V_L$**。得分检验统计量 $u^2(0)/i(0)=U_L^2/V_L$ 就是 log-rank 检验。

### 3.14.2 有并列时

若用 (3.12) 的**精确**（离散）似然，得分与信息**恰好**等于第 2 章的 $U_L$ 与 $V_L$（含并列的版本）。所以：

> **当结的处理用 Cox 精确似然时，log-rank 检验等价于离散比例风险模型的得分检验。**

用 Breslow 或 Efron 时，两者不再严格相等，但数值通常很接近。例 3.3 的乳腺癌数据：log-rank $\chi^2=3.515$，Cox 似然比 $\chi^2=3.872$；差 0.36。原因就是本书用 Breslow，而 log-rank 对应精确似然。

### 3.14.3 这个等价关系有什么用

1. **理解 log-rank 的模型基础**：log-rank 不是"无假设"的检验，它检验的是"比例风险模型下 $\beta=0$"。若比例风险不成立，log-rank 仍有意义（检验"两组风险函数相同"），但不再对应一个单一的 HR。
2. **Cox 模型是 log-rank 的推广**：log-rank 只能比较两组（或 $k$ 组），Cox 可以同时校正协变量、处理连续变量、给出效应大小。
3. **报告时的选择**：两组、无协变量时，两者结论一致；有协变量时，必须用 Cox（或分层 log-rank）。**不要**在论文里同时报告 log-rank 与 Cox 的 P 值然后挑一个显著的——它们回答的是不同问题（未校正 vs 校正）。

> **教学补充**：三组以上时，Cox 模型用一个 $k-1$ 自由度的似然比检验（或得分检验）对应第 2 章的多组 log-rank。趋势检验对应"把组别当作有序得分变量"的 1 自由度 Cox 检验。分层 log-rank 对应**分层 Cox 模型**（3.11.2 节方法 B）：每层有自己的基线，$\beta$ 在层间相同。

---

## 3.15 延伸阅读

- **Cox (1972)**：原始论文，提出比例风险模型与偏似然。
- **Cox (1975)**：偏似然理论的详细讨论。
- **Kalbfleisch & Prentice (2002)**：生存数据的系统处理，包括结的精确似然与基线估计。
- **Therneau & Grambsch (2000)**：Cox 模型的扩展与诊断，R `survival` 包的理论基础。
- **Hosmer, Lemeshow & May (2008)**：应用导向，模型构建与解释的细节最多。
- **Harrell (2015)**：模型构建的实际问题、预测能力度量、验证方法。
- **Royston & Sauerbrei (2008)**：分数多项式的完整方法（本书只介绍了核心思想）。
- **Volinsky & Raftery (2000)**：BIC 用于生存模型。

> **作者的观点**：Collett 把 lasso 与分数多项式放在这一章，说明他认为"变量选择"与"函数形式选择"是现代 Cox 建模的两个必备工具，而不是可选的进阶内容。但他对自动变量选择程序持强烈的保留态度（3.6.1 节），这一点在阅读时要注意——**工具的存在不等于应该无条件使用**。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 3.1　写出模型</div>
<p>某研究比较两种手术方式（A、B）对生存的影响，同时记录了年龄（连续）、性别（男/女）、肿瘤分期（I/II/III）。请写出一个 Cox 模型，要求：(a) 包含手术方式、年龄、性别、分期的<strong>主效应</strong>；(b) 允许手术方式的效应随年龄变化；(c) 数出模型有多少个 $\beta$ 参数。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 设 $T=1$ 表示手术 B、$T=0$ 表示手术 A；$S=1$ 表示女性、$S=0$ 表示男性；分期用两个指示变量 $G_2$（II 期）、$G_3$（III 期），I 期为基线。模型：</p>
<p>$$h_i(t)=\exp\{\beta_1T_i+\beta_2\text{Age}_i+\beta_3S_i+\beta_4G_{2i}+\beta_5G_{3i}\}h_0(t)$$</p>
<p><strong>(b)</strong> 加入混合项 $T\times\text{Age}$：</p>
<p>$$h_i(t)=\exp\{\beta_1T_i+\beta_2\text{Age}_i+\beta_3S_i+\beta_4G_{2i}+\beta_5G_{3i}+\beta_6(T_i\times\text{Age}_i)\}h_0(t)$$</p>
<p><strong>(c)</strong> 6 个参数。注意分期是 3 水平因子，占 $3-1=2$ 个自由度；性别 1 个；手术 1 个；年龄 1 个；混合项 1 个。合计 $1+1+1+2+1=6$。</p>
<p><strong>解释</strong>：$\beta_6$ 是"手术 B 相对 A 的对数 HR 随年龄每增加 1 岁的变化量"。手术的 HR 在年龄 $a$ 处是 $\exp(\beta_1+\beta_6a)$，随年龄变化。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.2　手算偏似然</div>
<p>四个个体，生存时间与协变量如下（无删失）：</p>
<table><thead><tr><th>个体</th><th>时间</th><th>$x$</th></tr></thead><tbody>
<tr><td>1</td><td>2</td><td>0</td></tr>
<tr><td>2</td><td>4</td><td>1</td></tr>
<tr><td>3</td><td>6</td><td>2</td></tr>
<tr><td>4</td><td>8</td><td>3</td></tr>
</tbody></table>
<p>(a) 写出偏似然 $L(\beta)$；(b) 求 $\hat\beta$；(c) 解释为什么 $\hat\beta$ 是正无穷方向的？这个数据有什么问题？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 死亡时间依次是 2、4、6、8，风险集分别是 $\{1,2,3,4\}$、$\{2,3,4\}$、$\{3,4\}$、$\{4\}$。偏似然：</p>
<p>$$L(\beta)=\frac{e^{0\cdot\beta}}{e^{0}+e^{\beta}+e^{2\beta}+e^{3\beta}}\cdot\frac{e^{\beta}}{e^{\beta}+e^{2\beta}+e^{3\beta}}\cdot\frac{e^{2\beta}}{e^{2\beta}+e^{3\beta}}\cdot\frac{e^{3\beta}}{e^{3\beta}}$$</p>
<p>最后一项 = 1。</p>
<p><strong>(b)</strong> 直接观察：每个风险集里，$x$ 最大的人恰好先死。$\beta\to+\infty$ 时，每个分母都被 $x$ 最大的那个人的 $e^{\beta x}$ 主导，条件概率趋于 1，$L\to1$。所以 $L(\beta)$ 在 $\beta\to\infty$ 处取上确界 1，<strong>没有有限的最大值点</strong>。数值上 $\hat\beta$ 会随迭代增大而不收敛。</p>
<p><strong>(c)</strong> 这叫<strong>分离</strong>（separation）：协变量与生存时间完全单调。数据无法区分"$\beta=5$"和"$\beta=50$"——两者都几乎完美预测次序。实际中若出现，说明样本太小或变量太强，应减少参数、改用惩罚方法（lasso/Firth），或直接报告"无法估计"。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.3　风险比的解释</div>
<p>某 Cox 模型给出 $\hat\beta_{\text{年龄}}=0.035$（se 0.012），$\hat\beta_{\text{治疗}}=-0.45$（se 0.20），模型还含性别与分期。</p>
<p>(a) 年龄增加 10 岁的 HR 及其 95% CI；(b) 治疗组的 HR 及其 95% CI；(c) 能否说"治疗使生存时间延长 1.57 倍"？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $10\hat\beta=0.35$，$\mathrm{HR}=e^{0.35}=1.419$。$\mathrm{se}(10\hat\beta)=10\times0.012=0.12$，CI $=e^{0.35\pm1.96\times0.12}=e^{(0.115,\ 0.585)}=(1.122,\ 1.795)$。</p>
<p><strong>(b)</strong> $\mathrm{HR}=e^{-0.45}=0.638$，CI $=e^{-0.45\pm1.96\times0.20}=e^{(-0.842,\ -0.058)}=(0.431,\ 0.944)$。区间不含 1，治疗显著降低风险。</p>
<p><strong>(c)</strong> <strong>不能。</strong> HR = 0.638 表示"任一时刻的瞬时死亡风险是对照组的 63.8%"，不是"生存时间延长 $1/0.638=1.57$ 倍"。生存时间的延长取决于基线风险形状；只有在指数分布下中位生存之比才等于 $1/\mathrm{HR}$。正确说法："治疗使死亡风险降低 36%（HR 0.64，95% CI 0.43–0.94）"。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.4　嵌套模型比较</div>
<p>模型 A 含 3 个变量，$-2\log\hat L=210.5$；模型 B 在 A 基础上加 2 个变量，$-2\log\hat L=205.1$。数据有 40 个事件、80 个病人。</p>
<p>(a) 做似然比检验；(b) 计算 AIC 与 BIC，判断哪个模型更好；(c) 若两个新变量是一个 3 水平因子的两个指示变量，结论会变吗？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $\Delta=210.5-205.1=5.4$，自由度 $=5-3=2$。$\chi^2_2$ 的 5% 临界值是 5.99，$P\approx0.067$。在 5% 水平不显著。</p>
<p><strong>(b)</strong> A：$\mathrm{AIC}=210.5+2\times3=216.5$；B：$\mathrm{AIC}=205.1+2\times5=215.1$。AIC 选 B（小 1.4）。BIC：A $=210.5+3\log40=210.5+11.07=221.57$；B $=205.1+5\log40=205.1+18.44=223.54$。BIC 选 A（小 2.0）。<strong>两者结论相反</strong>——这正是"预测导向 vs 简约导向"的差别。</p>
<p><strong>(c)</strong> 不会。3 水平因子的两个指示变量本来就占 2 个自由度，与"两个独立变量"的自由度相同。LR 检验只看自由度个数，不看变量是什么。但如果这两个变量<strong>高度相关</strong>（比如是同一因子的不同编码），那就不该同时入模——那是过参数化。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.5　因子对比的方差</div>
<p>某 3 水平因子（A、B、C）的 Cox 模型（A 为基线）给出 $\hat\alpha_B=0.40$、$\hat\alpha_C=0.90$，方差–协方差矩阵为</p>
<p>$$\begin{pmatrix}0.09&0.03\\0.03&0.16\end{pmatrix}$$</p>
<p>(a) 求 B 相对 A、C 相对 A 的 HR 与 95% CI；(b) 求 C 相对 B 的 HR 与 95% CI；(c) 若错误地用 $\sqrt{0.09+0.16}=0.5$ 作为 C−B 的标准误，区间会怎样变化？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> B vs A：$\mathrm{HR}=e^{0.40}=1.492$，$\mathrm{se}=0.3$，CI $=e^{0.40\pm1.96\times0.3}=e^{(-0.188,0.988)}=(0.829,2.686)$。C vs A：$\mathrm{HR}=e^{0.90}=2.460$，$\mathrm{se}=0.4$，CI $=e^{0.90\pm0.784}=(1.123,5.387)$。</p>
<p><strong>(b)</strong> $\hat\alpha_C-\hat\alpha_B=0.50$，$\mathrm{HR}=e^{0.50}=1.649$。方差 $=0.16+0.09-2(0.03)=0.19$，$\mathrm{se}=0.436$。CI $=e^{0.50\pm1.96\times0.436}=e^{(-0.355,1.355)}=(0.701,3.875)$。区间含 1，C 与 B 的差异不显著。</p>
<p><strong>(c)</strong> 用 0.5 会得到更宽的区间 $e^{0.50\pm0.98}=(0.619,4.393)$。<strong>高估标准误 → 区间过宽 → 更容易得出"不显著"的结论</strong>。这里的协方差是正的（0.03），所以正确方差比"方差相加"小。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.6　结的处理</div>
<p>某数据集在 $t=10$ 处有 4 个死亡，风险集有 20 人。请写出这一时点 Breslow、Efron、精确三种似然的贡献（用 $s_j$ 与 $\sum_R e^{\eta_l}$ 表示），并说明哪个给出最大的 $\hat\beta$（假设死亡者的风险评分都较高）。</p>
<details><summary>展开答案</summary>
<div>
<p>设 $S_0=\sum_{l\in R}e^{\eta_l}$，$S_D=\sum_{l\in D}e^{\eta_l}$，$s_j=\sum_{l\in D}\boldsymbol x_l$。</p>
<p><strong>Breslow</strong>：$\dfrac{e^{\beta's_j}}{S_0^4}$。</p>
<p><strong>Efron</strong>：$\dfrac{e^{\beta's_j}}{S_0(S_0-\frac14S_D)(S_0-\frac24S_D)(S_0-\frac34S_D)}$。</p>
<p><strong>精确</strong>：$\dfrac{e^{\beta's_j}}{\sum_{|A|=4,A\subseteq R}e^{\beta's_A}}$，分母是 $\binom{20}{4}=4845$ 项之和。</p>
<p>三个分母的大小：Breslow 把 4 个死亡当成"每次都有完整的 20 人风险集"，分母最大；Efron 逐步扣减，分母居中；精确枚举所有 4 人组合，分母最小（因为排除了"死亡者不在组合中"的情形）。</p>
<p>分母越小，似然对 $\beta$ 越敏感、越"惩罚"与数据不符的 $\beta$。当死亡者风险评分都高时，精确似然在大的 $\beta$ 处相对更大，所以 $\hat\beta_{\text{精确}}>\hat\beta_{\text{Efron}}>\hat\beta_{\text{Breslow}}$（绝对值）。这就是"Breslow 在并列多时低估 $|\beta|$"的机制。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.7　基线生存函数</div>
<p>某 Cox 模型只有一个二值协变量 $X$（0/1），$\hat\beta=0.7$。已知 $\hat S_0(12)=0.60$。</p>
<p>(a) 求 $X=1$ 者在 12 月的生存率；(b) 求两组的累积风险；(c) 若 $\hat S_0$ 是用 Breslow 累积风险 $\tilde H_0$ 得到的，而真实模型是 KP 估计，$X=1$ 的生存率会偏高还是偏低？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $\hat S_1(12)=\{\hat S_0(12)\}^{e^{0.7}}=0.60^{2.0136}=0.359$。</p>
<p><strong>(b)</strong> $H_0=-\log0.60=0.511$；$H_1=e^{0.7}\times0.511=1.029$。校验：$e^{-1.029}=0.357$（与 (a) 的 0.359 差在四舍五入）。</p>
<p><strong>(c)</strong> Breslow 累积风险 $\tilde H_0=\sum d_j/S_0(\beta)$ 是 KP 的<strong>近似</strong>，通常在并列少时略<strong>大</strong>于 KP 的 $-\log\hat S_0$（因为 $-\log\xi\approx d/n$ 的近似方向）。$\tilde H_0$ 偏大 → $\tilde S_0=e^{-\tilde H_0}$ 偏小 → $\tilde S_1=\tilde S_0^{e^\beta}$ 也偏小。所以用 Breslow 近似时，$X=1$ 的生存率会<strong>偏低</strong>（保守）。差别在并列少时可忽略。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.8　c 统计量手算</div>
<p>五个病人，风险评分与生存时间如下（$*$ 表示删失）：</p>
<table><thead><tr><th>病人</th><th>评分</th><th>时间</th><th>状态</th></tr></thead><tbody>
<tr><td>1</td><td>2.1</td><td>10</td><td>死亡</td></tr>
<tr><td>2</td><td>1.5</td><td>15</td><td>死亡</td></tr>
<tr><td>3</td><td>0.8</td><td>20</td><td>死亡</td></tr>
<tr><td>4</td><td>2.5</td><td>12</td><td>删失</td></tr>
<tr><td>5</td><td>0.2</td><td>25</td><td>删失</td></tr>
</tbody></table>
<p>计算 c 统计量。</p>
<details><summary>展开答案</summary>
<div>
<p>列出所有 10 个配对，判断是否可判断、是否一致：</p>
<table><thead><tr><th>配对</th><th>可判断？</th><th>较早事件</th><th>比较</th><th>结果</th></tr></thead><tbody>
<tr><td>1–2</td><td>是（都死亡）</td><td>1（t=10）</td><td>评分 2.1 &gt; 1.5</td><td>一致</td></tr>
<tr><td>1–3</td><td>是</td><td>1</td><td>2.1 &gt; 0.8</td><td>一致</td></tr>
<tr><td>1–4</td><td>否（4 在 12 删失，晚于 1 的 10）</td><td>—</td><td>—</td><td>不纳入</td></tr>
<tr><td>1–5</td><td>是（5 在 25 删失，晚于 10）</td><td>1</td><td>2.1 &gt; 0.2</td><td>一致</td></tr>
<tr><td>2–3</td><td>是</td><td>2</td><td>1.5 &gt; 0.8</td><td>一致</td></tr>
<tr><td>2–4</td><td>否（4 在 12 删失，早于 2 的 15）</td><td>—</td><td>—</td><td>不纳入</td></tr>
<tr><td>2–5</td><td>是</td><td>2</td><td>1.5 &gt; 0.2</td><td>一致</td></tr>
<tr><td>3–4</td><td>否（4 在 12 删失，早于 3 的 20）</td><td>—</td><td>—</td><td>不纳入</td></tr>
<tr><td>3–5</td><td>是</td><td>3</td><td>0.8 &gt; 0.2</td><td>一致</td></tr>
<tr><td>4–5</td><td>否（都删失）</td><td>—</td><td>—</td><td>不纳入</td></tr>
</tbody></table>
<p>可判断配对 6 个，全部一致。$c=6/6=1.000$。</p>
<p><strong>检查</strong>：这个数据里风险评分与生存时间完全反向排序（评分越高死得越早），所以 c = 1。病人 4（评分 2.5）在 12 月删失，无法判断它是否比 2、3 早死，所以相关配对全部排除——这正是"c 受删失影响"的体现。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.9　lasso 的标准化</div>
<p>某数据中年龄的范围是 40–80（标准差 10），体重的范围是 50–100（标准差 12），但年龄的系数约 0.02、体重的系数约 0.05。若不标准化直接做 lasso，会发生什么？</p>
<details><summary>展开答案</summary>
<div>
<p>$L_1$ 惩罚 $\lambda\sum|\beta_j|$ 对每个系数施加<strong>相同的绝对惩罚</strong>。年龄的系数小（0.02），体重的大（0.05），所以在同样的 $\lambda$ 下，年龄的系数会<strong>先</strong>被压到零——不是因为年龄不重要，而是因为它的<strong>尺度</strong>小。</p>
<p>更根本的问题：系数的绝对大小依赖于变量的单位。把年龄从"岁"改成"十年"，系数会变成 0.2，惩罚的相对影响就变了。<strong>lasso 的结果会随单位变化，这在统计上不可接受。</strong></p>
<p>标准化（减均值、除标准差）把所有变量放到同一尺度，使"系数大小"可比，惩罚才公平。标准化后，$\beta_j$ 表示"该变量增加 1 个标准差时对数风险的变化"，这也是可解释的效应量。</p>
<p><strong>注意</strong>：标准化要用<strong>训练集</strong>的均值与标准差，再应用到验证集/新数据；不能用全数据的统计量（会泄漏信息）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.10　综合判断</div>
<p>某研究拟合 Cox 模型，报告如下：</p>
<ul>
<li>模型含 8 个变量，样本 120 人，事件 25 个；</li>
<li>整体 LR 检验 $P=0.003$；</li>
<li>只有 1 个变量的 Wald $P<0.05$；</li>
<li>表观 c = 0.82；</li>
<li>作者结论："该模型预测能力优秀，可用于临床。"</li>
</ul>
<p>请指出至少三个问题。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>问题 1：事件数不足。</strong> 8 个参数、25 个事件，约 3 个事件/参数，远低于 10–20 的经验要求。模型很可能过拟合，系数与标准误不稳定。整体 LR 显著可能主要由 1–2 个强变量驱动。</p>
<p><strong>问题 2：表观 c 未验证。</strong> 0.82 是在拟合数据上算的，乐观偏差可能很大（8 个参数、25 个事件时，偏差可达 0.1 以上）。应做交叉验证或 bootstrap 校正，或至少在独立数据上验证。</p>
<p><strong>问题 3：整体显著与单个不显著并不矛盾，但需要解释。</strong> 8 个变量高度相关时，单个 Wald 检验都不显著而整体 LR 显著是常见的。这说明"变量集合"有信息，但不能指出是哪一个。应做嵌套模型比较或 lasso，而不是逐个看 Wald P 值。</p>
<p><strong>问题 4（附加）："可用于临床"需要的不只是 c。</strong> 临床使用还需要：校准（预测概率与实际是否一致）、决策曲线（净获益）、外部验证、以及在目标人群中的表现。c 只衡量区分度，不衡量校准。</p>
</div>
</details>
</div>

---

## 术语表

| 中文 | English | 说明 |
|---|---|---|
| 比例风险模型 | proportional hazards model | 风险比不随时间变 |
| Cox 回归模型 | Cox regression model | 半参数比例风险模型 |
| 基线风险函数 | baseline hazard function | 所有协变量为零时的 $h_0(t)$ |
| 线性组件 | linear component | $\boldsymbol\beta'\boldsymbol x$ |
| 风险评分 | risk score | 同线性组件 |
| 预后指数 | prognostic index | 同线性组件 |
| 半参数 | semi-parametric | 线性部分参数化、基线非参数 |
| 偏似然 | partial likelihood | 只保留死亡次序信息的似然 |
| 风险集 | risk set | 时刻 $t$ 仍存活未删失者 |
| 结 | ties | 相同的生存时间 |
| Breslow 近似 | Breslow's approximation | 并列处理，本书默认 |
| Efron 近似 | Efron's approximation | 并列处理，更接近精确 |
| 精确似然 | exact likelihood | 枚举所有并列组合 |
| 有效得分 | efficient score | 对数似然的一阶导 |
| 观测信息矩阵 | observed information matrix | 负二阶导矩阵 |
| Newton–Raphson | Newton–Raphson | 迭代求最大值的方法 |
| Wald 检验 | Wald test | $\hat\beta/\mathrm{se}$ 的检验 |
| 似然比检验 | likelihood ratio test | $-2\log\hat L$ 之差 |
| 嵌套模型 | nested models | 一个模型的项是另一个的子集 |
| 赤池信息准则 | AIC | $-2\log\hat L+2q$ |
| 贝叶斯信息准则 | BIC / SBC | $-2\log\hat L+q\log d$ |
| 层级原则 | hierarchic principle | 交互项须配主效应 |
| 过拟合 | overfitting | 模型比数据支持的更复杂 |
| lasso | least absolute shrinkage and selection operator | $L_1$ 惩罚回归 |
| 惩罚似然 | penalised likelihood | 似然减惩罚项 |
| 交叉验证 | cross-validation | 留出部分数据评价模型 |
| 分数多项式 | fractional polynomial | 多个幂次的组合 |
| 前向差分编码 | forward difference coding | 有序因子的相邻对比编码 |
| 和为零编码 | sum-to-zero coding | 主效应之和为零的编码 |
| Kalbfleisch–Prentice 估计 | Kalbfleisch–Prentice estimate | 基线风险的极大似然估计 |
| Breslow 估计 | Breslow estimate | 基线累积风险的近似 |
| Nelson–Aalen 估计 | Nelson–Aalen estimate | 同上的非参数版本 |
| 风险校正生存函数 | risk-adjusted survivor function | 个体曲线的平均 |
| 分层 Cox 模型 | stratified Cox model | 各组不同基线 |
| c 统计量 | c-statistic | 一致性度量 |
| 一致性 | concordance | 预测排序与观测排序的一致程度 |
| Gönen–Heller $K$ | Gönen–Heller measure | 不依赖删失的一致性 |
| $D$ 统计量 | D statistic | 风险评分的区分度 |
| 解释的变异 | explained variation | $R^2$ 型度量 |
| 外部验证 | external validation | 独立数据验证 |
| 内部验证 | internal validation | 数据拆分或重采样验证 |
| 时间依赖 ROC | time-dependent ROC | 每个时点的 ROC |
| 曲线下面积 | AUC | ROC 曲线下面积 |
| 最近邻平滑 | nearest-neighbour smoothing | 加权 KM 的核方法 |

---

## 复习清单

- [ ] 能默写 Cox 模型 (3.3)，并解释为什么没有截距、$h_0(t)$ 对应谁。
- [ ] 能说明"半参数"的具体含义，以及为什么估计 $\beta$ 不需要 $h_0(t)$。
- [ ] 能写出偏似然 (3.4)，并从条件概率推导它。
- [ ] 能画出五个个体的风险集，写出对应的偏似然。
- [ ] 能说出 Breslow、Efron、精确三种结处理的区别，以及各自何时该用。
- [ ] 能手算一个 HR 的 95% CI（log 尺度 + 取指数），并解释为什么不能直接 $\pm$。
- [ ] 能解释 Wald 检验为什么在共线性下不可靠。
- [ ] 能做嵌套模型的 LR 检验，数对自由度。
- [ ] 能算 AIC 与 BIC，并解释两者为什么会选出不同的模型。
- [ ] 能复述四步变量选择策略，并说明 15% 水平的理由。
- [ ] 能识别过拟合的迹象（系数巨大、标准误巨大、事件数少）。
- [ ] 能解释 lasso 为什么产生稀疏解、为什么必须标准化、为什么通常不给标准误。
- [ ] 能用分组因子法与分数多项式检验非线性，并说清自由度。
- [ ] 能解释 $r$ 个单位变化的 HR，以及因子非基线对比的方差公式。
- [ ] 能用 $\hat S_i=\hat S_0^{\exp(\hat\beta'\boldsymbol x_i)}$ 算个体生存曲线。
- [ ] 能说明 KP 估计、Breslow 估计与 KM 的关系。
- [ ] 能解释风险校正生存函数是什么、不是什么。
- [ ] 能算 c 统计量，并说明它受删失影响的原因。
- [ ] 能区分 c、$K$、$D$、$R_P^2$、$R_D^2$、$R_W^2$ 各自衡量什么。
- [ ] 能构造时间依赖 ROC，并解释 KM 版与 NN 版的差别。
- [ ] 能证明 log-rank 是 Cox 得分检验的特例。

---

> **下一讲**：[第 4 章　Cox 模型的检验](04-cox-check.html) —— 模型拟合好了，但它对吗？残差、影响点与比例风险假定。
