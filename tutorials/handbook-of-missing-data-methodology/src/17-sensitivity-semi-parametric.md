# 第 17 章　敏感性分析：半参数视角

## 学习目标

读完这一讲，你应该能够：

1. 说明参数选择模型在敏感性分析中为什么会在不同 $\gamma$ 下拟合程度不同，并解释「数据似乎更支持 $\gamma=0$」为什么可能是假象。
2. 用自己的话定义**非参数识别**，并复述「足以识别目标参数、又不对观测数据施加可检验限制」这一双重原则。
3. 从贝叶斯法则推导式 (17.2)，并验证式 (17.3) 等价于一个两成分正态混合。
4. 写出示例 2 的选择模型与模式混合模型的等价性，推导 $k(X)$ 与 $f(Y|X)$ 的表达式。
5. 解释维数灾难如何迫使分析者在非参数识别之上再施加建模假定，并区分「建模假定被数据否定」与「缺失假定被数据否定」。
6. 描述 IBCSG 试验 VI 的数据结构、非单调缺失模式与四个缺失比例。
7. 说明非单调缺失下 MAR 假定为什么难以参数化，并写出序贯可解释性假定 (17.9)–(17.11) 及其与 MAR 的关系。
8. 写出模型 (17.15) 与 (17.16)，解释 $\gamma$ 的比值比含义，以及 $\gamma=0$ 为什么是一个「分界点」。
9. 写出 $\alpha$、$\beta$、$\delta$ 的三个估计方程，说明 IPW、条件均值填补与增广估计的关系，并验证推荐 $\phi$ 下式 (17.19) 与 (17.20) 恒等。
10. 说明双重稳健性的含义，以及为什么它在敏感性分析中特别可取。
11. 计算不可知区间与 95% 逐点不确定区间（EURO），解释常数 $c$ 为什么在 1.645 与 1.96 之间。
12. 说明向量敏感性参数下如何展示结果，以及比值比敏感性参数的不可合并性问题。

## 先修检查

这一讲建立在以下内容上；不熟悉时先回看对应讲次：

- **第 1 讲**：缺失机制 MCAR/MAR/NMAR，$Y=(Y^o,Y^m)$ 与缺失指示 $R$ 的记号。
- **第 3–4 讲**：选择模型、模式混合模型、共享参数模型三种分解；可忽略性；$f(Y|X)$ 与 $f(Y|R,X)$ 的区别。
- **第 9 讲**：逆概率加权（IPW）与边际模型；估计方程的基本写法。
- **第 16 讲**：敏感性分析的定义、选择模型、不可知区间、局部影响。本讲把第 16 章的似然路线换成半参数路线；两讲互补，不重复。
- **第 14 讲**（如有需要）：双重稳健估计与增广 IPW 的一般形式。

需要的统计背景：logistic 回归、估计方程与 M 估计、影响函数与夹心方差、正态分布与贝叶斯法则。需要的计算背景：能读懂 R 中的 `plogis`、矩阵乘法与 Newton 迭代。若这些不熟，本讲会在用到时给出公式，不要求预先记住。

> **记号提醒**：本章的 $R_t=1$ 表示**观测到**、$R_t=0$ 表示**缺失**；$\operatorname{expit}(x)=e^x/(1+e^x)$，$\operatorname{logit}(p)=\log\{p/(1-p)\}$。原书的 $O_t$ 表示「到时间 $t$ 为止观测到的数据」，$\overline{O}_t$ 表示其历史；本讲沿用，并在容易混淆处写成 $O_{t-1}$ 或「观测历史」。

---

## 17.1 为什么需要半参数的敏感性分析？

统计分析有不同的风格。有人偏好参数方法：方差小、软件现成、结果好解释。有人偏好半参数方法：更担心模型误设带来的偏倚，也更看重置信区间是否诚实反映不确定性。本章站在后一边，但不是因为「半参数一定更好」，而是因为**在不完全数据问题里，参数模型的误设特别难诊断**。

### 17.1.1 不完全数据让「拟合好」变得更不可靠

参数化的缺失数据分析用统计模型去「预测」缺失数据。即使模型对观测数据拟合得很好，也很难诊断它是否充分预测了缺失数据。原因在于：即使 MAR 成立，不同缺失模式之间的观测数据分布也可能很不一样。举例来说，结局缺失时，给定完全观测的协变量，结局的条件分布模型可能很好地拟合了应答者的数据；但如果应答者与无应答者的协变量分布差异很大，这个模型用来预测无应答者的结局就可能很糟。

这种情形下，参数化的缺失数据分析有**向观测数据范围之外外推**的倾向（Tan, 2007; Vansteelandt, Carpenter and Kenward, 2010）。外推会带来偏倚；同样重要的是，标准误和置信陈述会忽略「外推不确定性」，因而过于乐观。

当不完全数据分析成为敏感性分析的一部分时，这些问题会更突出。一方面，敏感性分析要针对不同的缺失数据假定重复分析，工作量增加，分析师可能不再在每一个子分析里重复细致的模型检查。另一方面，要为所考虑的每一种缺失数据假定都设定一个**正确设定的参数选择模型**，几乎是不可能的（Robins, Rotnitzky and Scharfstein, 1999ab; Scharfstein, Rotnitzky and Robins, 1999）。下面的示例说明这一点。

### 17.1.2 示例 1：一个「只在 $\gamma=0$ 处正确」的选择模型

考虑一个研究：收集标量协变量 $X$ 与结局 $Y$，$X$ 完全观测，$Y$ 对某些个体缺失。参数敏感性分析可以建立在如下选择模型上：

$$
Y\mid X\sim N(\beta_0+\beta_1X,\ \sigma^2),\qquad
P(R=0\mid X,Y)=\operatorname{expit}(\alpha_0+\alpha_1X+\gamma Y). \tag{17.1}
$$

这里 $\gamma$ 度量缺失情况的信息性程度。固定 $\gamma$ 时，$\beta_0,\beta_1$ 的极大似然估计可以用直接似然方法得到；敏感性分析对不同的固定 $\gamma$ 重复这套分析。$\gamma$ 就是**敏感性参数**。

假定上述选择模型在 MAR（即 $\gamma=0$）下正确设定。特别地，假定在应答者中，给定 $X$ 时 $Y$ 的条件分布是均值为 $X$、方差为 1 的正态分布。由贝叶斯法则，从

$$
\frac{\operatorname{odds}(R=0\mid X,Y=y_1)}{\operatorname{odds}(R=0\mid X,Y=y_2)}
=\exp\{\gamma(y_1-y_2)\}
$$

可以推出

$$
f(Y\mid R=0,X)=f(Y\mid R=1,X)\exp\left\{\gamma(Y-X)-\gamma^2/2\right\}. \tag{17.2}
$$

再令 $P(R=0\mid X)=\operatorname{expit}(X)$，则边际分布为

$$
f(Y=y\mid X=x)
=f(Y=y\mid R=1,X=x)\left[1-\operatorname{expit}(x)
+\operatorname{expit}(x)\exp\left\{\gamma(y-x)-\gamma^2/2\right\}\right]. \tag{17.3}
$$

图 17.1 展示了 $x=-0.25,0,0.5,1$ 四个面板、每个面板内 $\gamma=-3,-1.5,0,1.5,3$ 五条密度曲线。可以看到：在 $\gamma=0$ 处（依假定）选择模型正确设定；一旦偏离 MAR，$Y$ 给定 $X$ 的边际分布就偏离所设的正态分布，模型严重误设。

> **重要提醒**：$Y$ 给定 $X$ 的条件分布只在 $\gamma=0$ 处与正态分布相符，这**不能**当作 MAR 成立的证据。观测数据永远无法提供关于 MAR 是否成立的证据。我们能从这一分析得出的全部结论只是：所设的正态分布除非在 $\gamma=0$，否则是误设的。例如由式 (17.3) 经代数运算可得，在 $\gamma=1$ 处，条件密度应当是

$$
f(Y=y\mid X=x)=\frac{1}{\sqrt{2\pi}}\exp\left\{-0.5(y-x)^2\right\}
\frac{1+\exp(y-0.5)}{1+\exp(x)}, \tag{17.4}
$$

而式 (17.4) 并不包含在模型 (17.1) 之内。然而，即便这就是真实的数据生成模型且 $\gamma=1$，它仍然会产生同一个「均值为 $X$、方差为 1」的正态**观测数据**分布。

### 17.1.3 这个示例的结论

即使在一个很简单的情形里，也几乎不可能设定一个在敏感性分析所考察的**每一条**缺失数据假定下都正确设定的参数选择模型。显然只有一条缺失假定与真实数据生成分布相符，但在我们不知道是哪一条的情况下，理想的做法是希望模型在每一条缺失假定下都正确设定——例如，希望示例 1 中的模型对每一个 $\gamma$ 都蕴含同一个观测数据分布。

若做不到这一点，那么甚至在看到数据之前，我们就已经基本上注定敏感性分析会报告有偏的结果，和/或会「优先」那些能导致更好拟合的缺失数据假定。示例 1 的参数选择模型只在 $\gamma=0$ 处正确，因为它只在 $\gamma=0$ 处能再现正态的观测数据分布；于是这个取值可能——**误导性地**——显得更受数据支持。

下一节将说明，这一顾虑可以通过半参数敏感性分析加以缓解。

### 教学补充 17.A　从贝叶斯法则到两成分混合

> 这一段是教学补充，不是原书内容；原书把推导压缩成几句话，这里补全中间步骤。

由选择模型 (17.1)，给定 $X,Y$ 时缺失的比值比是

$$
\frac{P(R=0\mid X,Y)}{P(R=1\mid X,Y)}
=\exp(\alpha_0+\alpha_1X+\gamma Y).
$$

贝叶斯法则给出

$$
\frac{f(Y\mid R=0,X)}{f(Y\mid R=1,X)}
=\frac{P(R=0\mid X,Y)}{P(R=1\mid X,Y)}\cdot
\frac{P(R=1\mid X)}{P(R=0\mid X)}.
$$

把 $P(R=0\mid X)=\operatorname{expit}(X)$、$P(R=1\mid X)=1-\operatorname{expit}(X)$ 代入，并利用应答者中 $f(Y\mid R=1,X)=\varphi(y-x)$（$\varphi$ 是标准正态密度），得

$$
f(Y\mid R=0,X)=\varphi(y-x)\exp(\gamma y)\,c(x).
$$

归一化常数 $c(x)$ 由 $\int f=1$ 确定：

$$
c(x)^{-1}=\int\varphi(y-x)e^{\gamma y}\,dy
=e^{\gamma x+\gamma^2/2},
$$

其中用了正态分布的矩母函数。因此 $c(x)=e^{-\gamma x-\gamma^2/2}$，即式 (17.2)。再把 $f(Y\mid X)$ 写成两个缺失模式的加权和：

$$
f(Y\mid X)=(1-p)\varphi(y-x)+p\,\varphi(y-x)\exp\{\gamma(y-x)-\gamma^2/2\},
\quad p=\operatorname{expit}(x).
$$

第二项可以写成 $p\,\varphi(y-x-\gamma)$：它把正态密度整体平移了 $\gamma$。于是

$$
f(Y\mid X)=(1-p)\,N(x,1)+p\,N(x+\gamma,1). \tag{17.A.1}
$$

这是一个**两成分正态混合**：以概率 $1-p$ 抽 $N(x,1)$，以概率 $p$ 抽 $N(x+\gamma,1)$。由此立刻得到

$$
E(Y\mid X=x)=x+p\gamma,\qquad
\operatorname{Var}(Y\mid X=x)=1+p(1-p)\gamma^2.
$$

这两个式子在本讲的 R 复算中被逐点核对过（数值积分与解析值一致到 $10^{-15}$）。它们也说明：只有 $\gamma=0$ 时 $E(Y\mid X)$ 才恰好是线性的；$\gamma\neq0$ 时它等于 $x$ 加上一个 S 形项 $\gamma\operatorname{expit}(x)$。

### 交互演示：图 17.1　同一个选择模型，不同的 $\gamma$：密度怎样变形

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 17.1　式 (17.3) 的密度：$\gamma$ 偏离 0 时正态性被破坏</p>
    <p class="viz-sub">本图按式 (17.3) 重新计算，不是原书图 17.1 的复制。灰线是 $\gamma=-3,-1.5,0,1.5,3$ 五条参照曲线，蓝线是滑杆选中的 $\gamma$；虚线是 $N(x,1)$。数据为解析计算，无随机性。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f171-x">协变量 $x$</label>
        <select id="f171-x">
          <option value="-0.25">x = −0.25</option>
          <option value="0">x = 0</option>
          <option value="0.5">x = 0.5</option>
          <option value="1">x = 1</option>
        </select>
      </div>
      <div class="ctl">
        <label for="f171-g">敏感性参数 $\gamma$ <output id="f171-g-out">0.0</output></label>
        <input type="range" id="f171-g" min="-3" max="3" step="0.1" value="0">
      </div>
      <div class="ctl">
        <label><input type="checkbox" id="f171-norm" checked> 显示 $N(x,1)$ 参照</label>
      </div>
    </div>
    <div id="f171"></div>
    <div class="viz-readout" id="f171-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>滑杆选中的 $\gamma$</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>五条参照曲线</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>$N(x,1)$ 参照</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f171");
    if (!host || !window.MDM) return;
    var xSel = document.getElementById("f171-x");
    var gIn = document.getElementById("f171-g");
    var gOut = document.getElementById("f171-g-out");
    var nChk = document.getElementById("f171-norm");
    var out = document.getElementById("f171-out");
    var REF = [-3, -1.5, 0, 1.5, 3];

    function expit(x) { return 1 / (1 + Math.exp(-x)); }
    function dens(y, x, g) {
      var p = expit(x);
      return (1 - p) * MDM.dnorm(y - x) + p * MDM.dnorm(y - x - g);
    }
    function curve(x, g) {
      var pts = [], n = 241, lo = -8, hi = 10;
      for (var i = 0; i < n; i++) {
        var y = lo + (hi - lo) * i / (n - 1);
        pts.push([y, dens(y, x, g)]);
      }
      return pts;
    }
    function draw() {
      var x = parseFloat(xSel.value), g = parseFloat(gIn.value);
      gOut.textContent = g.toFixed(1);
      host.innerHTML = "";
      var C = new MDM.Chart(host, {
        height: 380, margin: { top: 20, right: 22, bottom: 46, left: 60 },
        xDomain: [-8, 10], yDomain: [0, 0.46],
        xTicks: 7, yTicks: 6,
        xLabel: "y", yLabel: "密度 f(y|x)",
        xFormat: function (v) { return MDM.fmt(v, 0); },
        yFormat: function (v) { return MDM.fmt(v, 2); }
      });
      C.setScales([-8, 10], [0, 0.46]).axes();
      REF.forEach(function (gg) {
        C.line(curve(x, gg), { color: "var(--ink-3)", width: 1.3, opacity: gg === 0 ? 0.9 : 0.6 });
      });
      if (nChk.checked) {
        var pn = [];
        for (var i = 0; i < 241; i++) {
          var y = -8 + 18 * i / 240;
          pn.push([y, MDM.dnorm(y - x)]);
        }
        C.line(pn, { color: "var(--series-2)", width: 1.6, dash: "4 4" });
      }
      C.line(curve(x, g), { color: "var(--series-1)", width: 2.6 });
      var p = expit(x), mean = x + p * g, sd = Math.sqrt(1 + p * (1 - p) * g * g);
      C.vline(mean, { color: "var(--series-1)", dash: "2 3", opacity: 0.55 });
      var maxdiff = 0;
      for (var j = 0; j < 241; j++) {
        var yy = -8 + 18 * j / 240;
        maxdiff = Math.max(maxdiff, Math.abs(dens(yy, x, g) - MDM.dnorm(yy - x)));
      }
      C.text(C.m.left + 8, C.m.top + 10,
        "γ=" + g.toFixed(1) + "　均值=" + MDM.fmt(mean, 2) + "　SD=" + MDM.fmt(sd, 2),
        { size: 12, color: "var(--ink-2)", mono: true });
      out.innerHTML = "当前 $x=" + x + "$，$\\gamma=" + g.toFixed(1) + "$。条件均值 $E(Y|X)=x+p\\gamma=" +
        MDM.fmt(mean, 3) + "$，条件方差 $=1+p(1-p)\\gamma^2=" + MDM.fmt(sd * sd, 3) + "$。" +
        (Math.abs(g) < 1e-9
          ? " $\\gamma=0$ 时曲线与 $N(x,1)$ 完全重合。"
          : " 与 $N(x,1)$ 的最大密度差为 " + MDM.fmt(maxdiff, 3) + "；偏离越大，正态假定越不可信。");
    }
    xSel.addEventListener("change", draw);
    gIn.addEventListener("input", draw);
    nChk.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 17.2 非参数识别

### 17.2.1 选择建模混淆了两类假定

选择建模方法有一种倾向：把**统计建模假定**与**缺失数据假定**混为一谈。示例 1 中的模型在 MAR 下恰好正确设定，偏离 MAR 时就错了；然而我们基本无从判断这是否因为 $\gamma=0$，因为同样可能的情况是 $\gamma=1$、$Y$ 给定 $X$ 的真实分布是式 (17.4) 而非正态。这两个模型给出**完全相同的观测数据分布**，所以单看观测数据无法区分。

要理解敏感性分析的结果，就必须把与不完全数据有关的假定，同纯粹的统计建模假定清楚地区分开。这在**模式混合模型**（pattern-mixture model）一类里最容易做到。以示例 1 的结局缺失问题为例，模式混合做法为 $f(X)$、$f(Y\mid R=1,X)$ 与 $f(Y\mid R=0,X)$ 分别建模：前两项只涉及观测数据，无需依赖缺失假定即可识别；数据完全不含关于 $f(Y\mid R=0,X)$ 的任何信息，所以对它的任何选择都必须纯粹来自缺失数据假定。

本章仍不采用模式混合做法，原因是：即便对这三项都用简约模型，合并后也可能得到关于 $f(Y\mid X)$ 的相当复杂的模型。这不仅使结果难以解释和报告，还可能使有意义的假设难以检验。

### 17.2.2 两阶段过程

为了在选择建模方法内部把两类假定分开，本章采用如下两阶段过程（Robins, Rotnitzky and Scharfstein, 1999）：

- **第一阶段**：划定敏感性分析要考察的**缺失数据假定范围**。
- **第二阶段**：详细说明**统计建模假定**。

第一阶段是困难而微妙的过程，理想上要在「缺失假定足够多」与「不要太多」之间取得平衡。

### 17.2.3 为什么要求非参数识别

所有统计分析都关注某个**目标参数**，它可以看作全数据分布的泛函。例如回归分析关注条件均值 $E(Y\mid X)$，它是 $f(Y,X)$ 的特征。数据不完全时，我们要求施加足够的缺失假定以**识别**目标参数：给定观测数据的真实分布连同那些缺失假定，应当能算出该参数。

读者可能以为，不满足这一要求分析师就算不出目标参数。**这并不完全正确。** 只要假定不足以识别参数，统计估计程序就会从其他来源提取信息——例如后续阶段施加的统计建模假定，或贝叶斯分析中的先验分布。这是不可取的：它使结果对统计模型是否正确十分敏感，而缺失假定不足时，这些模型只能部分得到验证。

以示例 1 为例：我们能否推断 $\gamma=0$，在很大程度上取决于整个研究人群中「$Y$ 给定 $X$ 为正态」这一假定。在有缺失数据的情况下，观测数据所含的信息不足以证实该分布是正态，而专业知识几乎不可能为这一特定选择提供正当理由。换一个模型（如式 17.4），基于观测数据无法与前者区分，却会蕴含完全不同的结论 $\gamma=1$。

结论：缺失数据假定的使用者有必要理解，这些假定是否**足以识别**目标参数。否则结果可能对建模假定或先验的选择非常敏感，而使用者难以确切领会模型的哪些方面在起作用；见 Diggle and Kenward (1994) 及其后的讨论。

同时，我们力求**不施加多于识别所需**的缺失假定。一旦缺失假定严格超出必要，它们就可能对观测数据施加可检验的限制，从而不再是关于缺失数据的**纯粹**假定。这会使分析更受限，还可能使缺失假定变得可部分验证、从而基于观测数据即被推翻。例如 Vansteelandt (2009) 批评某项研究呈现了在某些缺失假定下得到的结果，而那些假定实际上被观测数据强烈拒绝。

**定义（非参数识别）**：若一组缺失数据假定**足以识别**目标参数、又**不对观测数据施加任何可检验的限制**（在不施加其他统计建模假定的前提下），则称这些假定实现了**非参数识别**（Robins, 1997; Rotnitzky, Robins and Scharfstein, 1998; Robins, Rotnitzky and Scharfstein, 1999）。「识别」指标定足以确定参数取值；「非参数」指这些假定不可检验，即不对观测数据分布施加限制。

### 17.2.4 示例 2：一个非参数已识别的选择模型

考虑由下式定义的统计模型：

$$
P(R=0\mid Y,X)=\operatorname{expit}\{h(X)+\gamma Y\}, \tag{17.5}
$$

其中 $h(X)$ 是 $X$ 的未知函数，$\gamma$ 固定且已知。由贝叶斯法则，

$$
\frac{P(R=0\mid Y,X)}{P(R=1\mid Y,X)}
=\exp\{h(X)\}\exp(\gamma Y)
=\frac{f(Y\mid R=0,X)}{f(Y\mid R=1,X)}\cdot\frac{P(R=0\mid X)}{P(R=1\mid X)},
$$

由此

$$
f(Y\mid R=0,X)=f(Y\mid R=1,X)\frac{\exp(\gamma Y)}{k(X)}, \tag{17.6}
$$

其中

$$
k(X)=\frac{P(R=0\mid X)}{P(R=1\mid X)}\cdot\frac{1}{\exp\{h(X)\}}
=E\{\exp(\gamma Y)\mid R=1,X\}; \tag{17.7}
$$

最后一个等式成立是因为 $f(Y\mid R=0,X)$ 必须归一化为 1。于是模型 (17.5) 与式 (17.6) 定义的模式混合模型**等价**。数据不含关于 $f(Y\mid R=0,X)$ 的任何信息，因此对 $\gamma$ 的了解不对观测数据施加可检验的限制：模型 (17.5) 对每个固定的 $\gamma$ 都是非参数模型。

进一步，由于

$$
f(Y\mid X)=f(Y\mid R=1,X)\left[P(R=1\mid X)+P(R=0\mid X)\frac{\exp(\gamma Y)}{k(X)}\right],
$$

且给定 $\gamma$ 时，$f(Y\mid R=1,X)$、$P(R=1\mid X)$ 与 $k(X)=E\{\exp(\gamma Y)\mid R=1,X\}$ 都只刻画观测数据、都能基于观测数据识别，所以对 $\gamma$ 的了解已足以识别 $f(Y\mid X)$。**结论**：模型 (17.5) 为 $f(Y\mid X)$ 定义了一个非参数已识别模型。

> **对照第 16 章**：第 16 章的 BRD 模型族也是「每个 $\delta$ 都拟合同一个观测似然」；本节给出的是它的连续变量版本，而且把「不影响观测数据」这件事写成了可证的等价性，而不只是拟合值的巧合。

### 17.2.5 维数灾难：为什么还要建模

非参数识别的缺失假定在敏感性分析中很有吸引力：每一条这样的假定都与观测数据**完全相容**（因而也**同等**相容），在这个意义上可视为纯粹的缺失假定。然而，为了得到性质良好的结果，通常还必须施加额外的建模假定：

- 变量个数相对样本量可能过大，需要某种形式的建模来应对**维数灾难**；
- 为了结果易于表述，也可能需要一定程度的建模。

**示例 3**：重新考虑示例 2。虽然对每个固定的 $\gamma$，全数据 $(Y,X)$ 的联合分布——从而特别是 $E(Y\mid X)$——都能基于观测数据非参数识别，我们仍施加模型 (17.5) 之外的假定。具体地，把条件均值限制为

$$
E(Y\mid X)=\beta_0+\beta_1X,
$$

其中 $\beta_0,\beta_1$ 是未知标量。这样做是因为最终希望得到 $X$ 与 $Y$ 关系的一个简约描述：可能简化了现实，但抓住了主要信号、易于解释。此外，对 $h(X)$ 施加限制。由式 (17.7)，

$$
h(X)=\log\left\{\frac{P(R=0\mid X)}{P(R=1\mid X)}\cdot\frac{1}{E\{\exp(\gamma Y)\mid R=1,X\}}\right\}. \tag{17.8}
$$

这样做是因为：除非 $X$ 是取值层数很少的离散变量，非参数地估计上式中的 $P(R=1\mid X)$ 与 $E\{\exp(\gamma Y)\mid R=1,X\}$ 可能需要大得不切实际的样本量。具体地，假定

$$
P(R=0\mid Y,X)=\operatorname{expit}(\alpha_0+\alpha_1X+\gamma Y),
$$

其中 $\alpha_0,\alpha_1$ 是未知标量。

由这些限制定义的模型**不再**是非参数已识别的。因为对每个固定的 $\gamma$，$E(Y\mid X)$ 与 $h(X)$ 都能基于观测数据识别，所以线性限制 $E(Y\mid X)=\beta_0+\beta_1X$ 或 $h(X)=\alpha_0+\alpha_1X$ **对某些 $\gamma$ 可能被推翻**。这不应被当作「观测数据不支持那些 $\gamma$」的证据，而应被当作「线性限制在那些 $\gamma$ 上不合情理」的证据。

**具体算一遍**：设观测数据分布如示例 1 所给。由式 (17.8)，

$$
h(X)=X-\log\exp(\gamma X+\gamma^2/2)=(1-\gamma)X-\gamma^2/2,
$$

它对一切 $\gamma$ 都满足 $h(X)=\alpha_0+\alpha_1X$。进一步，如式 (17.3) 的含义所表明的，$Y$ 的条件均值在 $\gamma=0$ 时是 $X$ 的线性函数，其他情况则不是。因此所设模型对观测数据的拟合程度在 $\gamma$ 的取值范围上**并不相同**。

由图 17.2（原书图，本讲不复制，改用下面的交互演示重绘）也可以看出：模型误设的程度相对较轻，通常不至于严重到使拟合线性模型产生重大误导。特别是，用一条线性曲线近似 $Y$ 给定 $X$ 的真实条件均值，在实际报道中可能是可取的。注意，由图 17.1 可见，**参数模型 (17.1) 的误设程度要严重得多**。

### 17.2.6 小结：先要非参数识别，再谈建模

要理解缺失数据假定，重要的是它们在**单独使用时**（不借助进一步建模）能带来非参数识别。尽管非参数识别在最终分析中可能站不住脚，但在施加建模假定之前先要求它，是唯一能保证分析包含足够多「纯粹」缺失假定的做法。

鉴于维数灾难，最终的统计分析通常还会施加额外的建模假定。在敏感性分析中，这既有弊端又不可避免：它意味着对应不同缺失假定的不同模型，对观测数据的拟合程度可能并不相同，甚至其中某些模型几乎注定被误设。本章的补救办法是使用**对观测数据限制足够弱的半参数模型**，使任何程度的模型误设都不构成实际问题。

### 交互演示：图 17.2　偏离线性有多严重：$\gamma$ 与 $E(Y\mid X)$ 的弯曲程度

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 17.2　$E(Y\mid X=x)=x+p\gamma$ 随 $\gamma$ 的弯曲</p>
    <p class="viz-sub">原书图 17.2 只画了五条 $\gamma$ 曲线；这里按式 (17.A.1) 重算，并加一条「线性近似」与一个弯曲度量。灰线为 $\gamma=-3,-1.5,0,1.5,3$，蓝线为滑杆值。解析计算，无随机性。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f172-g">敏感性参数 $\gamma$ <output id="f172-g-out">1.5</output></label>
        <input type="range" id="f172-g" min="-3" max="3" step="0.1" value="1.5">
      </div>
      <div class="ctl">
        <label><input type="checkbox" id="f172-lin"> 显示 $x$ 上的线性最小二乘近似</label>
      </div>
    </div>
    <div id="f172"></div>
    <div class="viz-readout" id="f172-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>当前 $\gamma$ 的 $E(Y|X)$</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>五条参照曲线</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>线性近似</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f172");
    if (!host || !window.MDM) return;
    var gIn = document.getElementById("f172-g");
    var gOut = document.getElementById("f172-g-out");
    var linChk = document.getElementById("f172-lin");
    var out = document.getElementById("f172-out");
    var REF = [-3, -1.5, 0, 1.5, 3];
    var XLO = -3, XHI = 3, N = 241;

    function expit(x) { return 1 / (1 + Math.exp(-x)); }
    function mean(x, g) { return x + expit(x) * g; }
    function curve(g) {
      var pts = [];
      for (var i = 0; i < N; i++) {
        var x = XLO + (XHI - XLO) * i / (N - 1);
        pts.push([x, mean(x, g)]);
      }
      return pts;
    }
    function draw() {
      var g = parseFloat(gIn.value);
      gOut.textContent = g.toFixed(1);
      host.innerHTML = "";
      var C = new MDM.Chart(host, {
        height: 380, margin: { top: 20, right: 22, bottom: 46, left: 60 },
        xDomain: [XLO, XHI], yDomain: [-6, 6],
        xTicks: 7, yTicks: 7,
        xLabel: "x", yLabel: "E(Y|x)",
        xFormat: function (v) { return MDM.fmt(v, 0); },
        yFormat: function (v) { return MDM.fmt(v, 0); }
      });
      C.setScales([XLO, XHI], [-6, 6]).axes();
      REF.forEach(function (gg) {
        C.line(curve(gg), { color: "var(--ink-3)", width: 1.3, opacity: gg === 0 ? 0.9 : 0.6 });
      });
      C.line([[XLO, XLO], [XHI, XHI]], { color: "var(--line)", width: 1, dash: "2 4", opacity: 0.8 });
      C.line(curve(g), { color: "var(--series-1)", width: 2.6 });
      var xs = [], ms = [];
      for (var i = 0; i < N; i++) {
        var x = XLO + (XHI - XLO) * i / (N - 1);
        xs.push(x); ms.push(mean(x, g));
      }
      var xbar = 0, mbar = 0, i2;
      for (i2 = 0; i2 < N; i2++) { xbar += xs[i2]; mbar += ms[i2]; }
      xbar /= N; mbar /= N;
      var sxy = 0, sxx = 0;
      for (i2 = 0; i2 < N; i2++) { sxy += (xs[i2] - xbar) * (ms[i2] - mbar); sxx += (xs[i2] - xbar) * (xs[i2] - xbar); }
      var slope = sxy / sxx, icpt = mbar - slope * xbar, maxdev = 0;
      for (i2 = 0; i2 < N; i2++) maxdev = Math.max(maxdev, Math.abs(ms[i2] - (icpt + slope * xs[i2])));
      if (linChk.checked) {
        C.line([[XLO, icpt + slope * XLO], [XHI, icpt + slope * XHI]],
          { color: "var(--series-2)", width: 1.8, dash: "5 4" });
      }
      var mx = XHI, mm = mean(mx, g);
      C.dots([[mx, mm]], { color: "var(--series-1)", r: 4, ring: true });
      C.text(C.m.left + 8, C.m.top + 10,
        "γ=" + g.toFixed(1) + "　x=3 处 E=" + MDM.fmt(mm, 2),
        { size: 12, color: "var(--ink-2)", mono: true });
      out.innerHTML = "当前 $\\gamma=" + g.toFixed(1) + "$。在 $x\\in[-3,3]$ 上，曲线相对其线性最小二乘近似（斜率 " +
        MDM.fmt(slope, 3) + "）的「最大偏差」是 " + MDM.fmt(maxdev, 3) +
        "。$\\gamma=0$ 时偏差为 0；$|\\gamma|$ 越大、弯曲越明显，但绝对幅度始终远小于 $E(Y|X)-x$ 本身的最大值 " +
        MDM.fmt(Math.abs(g), 2) + "。这就是原书说「误设相对较轻、线性近似也许可以接受」的意思。";
    }
    gIn.addEventListener("input", draw);
    linChk.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 17.3 非单调缺失随访数据的案例研究

### 17.3.1 国际乳腺癌研究组试验 VI

本章的主要应用是国际乳腺癌研究组（IBCSG）试验 VI 数据的一次重新分析（Hürny et al., 1992; Ibrahim et al., 2001）。研究比较 4 种化疗方案下绝经前乳腺癌患者的生活质量（QOL）。方案 A 与 B（C 与 D）包含一段 6（3）个月的化疗；方案 B 与 D 分别在 A 与 C 的基础上增加三个时长 1 个月的化疗时段，各相隔 3 个月。

463 名患者在基线及其后 6 次间隔 3 个月的访视中填写 QOL 问卷。结局是自我报告的**情绪**，取值 0（最好）到 100（最差）。患者偶尔拒绝填写，但仍受邀参加下一次访视。这形成**非单调缺失**模式。原书图 17.3 随机抽取 40 名患者作剖面图；本讲不复制该图，只描述其形态：多数患者在 6 次访视中至少缺一次，且缺失后仍可能回来，所以缺失不是「一旦掉队就再也不回来」的单调结构。

缺失比例（原书报告）：

| 缺失情况 | 患者比例 |
|---|---|
| 至少 1 次访视缺失 | 80.5% |
| 至少 2 次访视缺失 | 63.7% |
| 至少 3 次访视缺失 | 49.2% |
| 所有访视均缺失 | 2.2% |

> **数据可得性说明**：IBCSG 的受试者级数据没有随书发布，原书也没有给出可复现代码。本讲把表 17.1、17.2 的数值按原书转录，并在 R 复算中使用一套**教学构造**的纵向数据来演示同一套估计方程；教学数据的数字不能当作 IBCSG 的真实结果。

### 17.3.2 缺失数据假定：为什么非单调缺失很难参数化

患者情绪低落时更可能不来填问卷，这是合理的推测（Ibrahim et al., 2001）。但程度不确定，所以最终要做敏感性分析，在一个合理范围内变动「缺失对缺失数据的依赖程度」。本节的任务是构造一类**允许依赖程度可变**的缺失假定，同时遵循 17.2 节的原则。下面的示例说明困难所在。

**示例 4**：假设只在 2 个固定时间点采集测量。令 $R_t$ 为时间 $t$（$t=1,2$）的缺失指示：$Y_t$ 观测到则 $R_t=1$，否则 $0$。就全数据 $X,Y_1,Y_2$（$X$ 为标量基线协变量）而言，MAR 假定断言

$$
\begin{aligned}
P(R_1=1,R_2=0\mid X,Y_1,Y_2)&=P(R_1=1,R_2=0\mid X,Y_1),\\
P(R_1=0,R_2=1\mid X,Y_1,Y_2)&=P(R_1=0,R_2=1\mid X,Y_2),\\
P(R_1=0,R_2=0\mid X,Y_1,Y_2)&=P(R_1=0,R_2=0\mid X).
\end{aligned}
$$

由贝叶斯法则，它等价于

$$
\begin{aligned}
f(Y_2\mid R_1=1,R_2=0,X,Y_1)&=f(Y_2\mid X,Y_1),\\
f(Y_1\mid R_1=0,R_2=1,X,Y_2)&=f(Y_1\mid X,Y_2),\\
f(Y_1,Y_2\mid R_1=0,R_2=0,X)&=f(Y_1,Y_2\mid X).
\end{aligned}
$$

下面这组模型试图把对 MAR 的偏离参数化：

$$
\begin{aligned}
\operatorname{logit}P(R_1=1,R_2=0\mid X,Y_1,Y_2)&=h_{10}(X,Y_1)+\gamma_{10}Y_2,\\
\operatorname{logit}P(R_1=0,R_2=1\mid X,Y_1,Y_2)&=h_{01}(X,Y_2)+\gamma_{01}Y_2,\\
\operatorname{logit}P(R_1=0,R_2=0\mid X,Y_1,Y_2)&=h_{00}(X)+\gamma_{001}Y_1+\gamma_{002}Y_2,
\end{aligned}
$$

其中 $h_{10},h_{01},h_{00}$ 是未知函数，$\gamma_{10},\gamma_{01},\gamma_{001},\gamma_{002}$ 固定且已知；MAR 对应 $\gamma_{10}=\gamma_{01}=\gamma_{001}=\gamma_{002}=0$。

**这组模型不给出自洽的设定**：它不能保证对每一组 $(\gamma_{10},\gamma_{01},\gamma_{001},\gamma_{002})$，各缺失模式的概率之和都小于 1。取一个极端的教学例子：令所有 $h\equiv0$、所有 $\gamma=1$、$Y_1=Y_2=0$，则三个模式的概率都是 $\operatorname{expit}(0)=0.5$，三者之和为 1.5，已经超过 1。事实上，对非单调缺失数据，要设定一个服从 MAR、又不施加额外（可检验）限制的缺失概率模型，几乎是不可能的任务（Robins and Gill, 1997）。

另一条路径是考察 MAR 对「受试者在各时间点进入或退出研究」的序贯决策所蕴含的意义：

$$
\begin{aligned}
P(R_1=0\mid X,Y_1,Y_2)&=P(R_1=0,R_2=1\mid X,Y_2)+P(R_1=0,R_2=0\mid X)\\
&=P(R_1=0\mid X,Y_2),\\
P(R_2=0\mid R_1=0,X,Y_1,Y_2)&=\frac{P(R_1=0,R_2=0\mid X)}{P(R_1=0\mid X,Y_2)}
=P(R_2=0\mid R_1=0,X,Y_2),\\
P(R_2=0\mid R_1=1,X,Y_1,Y_2)&=\frac{P(R_1=1,R_2=0\mid X,Y_1)}{P(R_1=1\mid X,Y_2)}.
\end{aligned}
$$

前两个恒等式可以理解为条件独立性限制；最后一个说明 MAR 对「第二次访视时退出」的概率蕴含复杂的限制，无法用条件独立性解释。若再加上**可检验的**附加假定 $P(R_1=0\mid X,Y_2)=P(R_1=0\mid X)$，这些限制简化为

$$
P(R_1=0\mid X,Y_1,Y_2)=P(R_1=0\mid X), \tag{17.9}
$$

$$
P(R_2=0\mid R_1=0,X,Y_1,Y_2)=P(R_2=0\mid R_1=0,X), \tag{17.10}
$$

$$
P(R_2=0\mid R_1=1,X,Y_1,Y_2)=P(R_2=0\mid R_1=1,X,Y_1). \tag{17.11}
$$

**偏离这组限制更强的假定反而更容易参数化。** 例如考虑

$$
\operatorname{logit}P(R_1=1\mid X,Y_1,Y_2)=h_1(X)+\gamma_{11}Y_1+\gamma_{12}Y_2, \tag{17.12}
$$

$$
\operatorname{logit}P(R_2=1\mid R_1=1,X,Y_1,Y_2)=h_{11}(X,Y_1)+\gamma_1Y_2, \tag{17.13}
$$

$$
\operatorname{logit}P(R_2=1\mid R_1=0,X,Y_1,Y_2)=h_{10}(X)+\gamma_{01}Y_1+\gamma_{02}Y_2, \tag{17.14}
$$

其中 $h_1,h_{11},h_{10}$ 是未知函数，$\gamma_{11},\gamma_{12},\gamma_1,\gamma_{01},\gamma_{02}$ 固定且已知；取 $\gamma_{11}=\gamma_{12}=\gamma_1=\gamma_{01}=\gamma_{02}=0$ 就蕴含 (17.9)–(17.11)。这组模型对每一组参数都保证自洽。**缺点**是：它对观测数据施加了可检验的限制，观测数据可能否定某些参数元组。直观理解是：上述模型预先设定了缺失对 $Y_2$ 的依赖，而数据中含有（来自层 $R_1=0,R_2=1$ 的）部分信息足以识别这种依赖。可以证明，式 (17.12)–(17.14) 对给定的参数值**无法给出非参数已识别模型**。此外，它要求设定的敏感性参数比识别实际所需的更多；时间点很多时，这会是一项繁重的任务。

示例 4 说明：**非单调缺失下，最一般形式的 MAR 是一个非常复杂的假定，对它的偏离难以参数化**（Robins and Gill 1997; Vansteelandt, Rotnitzky and Robins, 2007）。

### 17.3.3 替代路线：在每个时间点重复示例 2

为克服上述困难，本章构造另一类缺失假定：它像 MAR 一样蕴含非参数识别，又因为对它的偏离容易参数化而天然适合敏感性分析。

把观测数据结构看作示例 2 的结构在每个时间 $t=1,\dots,T$ 上的重复。令 $R_t$ 为时间 $t$ 的缺失指示（$Y_t$ 观测到为 1，否则 0）；令 $W_t$ 为时间 $t$ 测量的局外协变量，$W_0$ 为完全观测的基线协变量；令

$$
O_t\equiv(R_t,\ R_tW_t',\ R_tY_t)',\qquad
\overline{O}_t\equiv(W_0,\ O_1',\dots,O_t')'
$$

表示时间 $t$ 观测到的数据与直到时间 $t$ 的观测历史。按示例 2 中的对应关系，用 $R_t$ 对应 $R$、$Y_t$ 对应 $Y$、$\overline{O}_{t-1}$ 对应 $X$，得到每个时间 $t$ 的模型

$$
P(R_t=0\mid Y_t,\overline{O}_{t-1})
=\operatorname{expit}\left\{h_t(\overline{O}_{t-1})+\gamma Y_t\right\}, \tag{17.15}
$$

其中 $h_t$ 是 $\overline{O}_{t-1}$ 的未知函数，$\gamma$ 固定且已知。沿示例 2 的论证，这个模型对 $f(Y_t\mid\overline{O}_{t-1})$ 是非参数已识别的：它不对观测数据施加限制，且足以识别 $f(Y_t\mid\overline{O}_{t-1})$，从而对 $W_0$ 的任意子向量 $X$ 识别 $E(Y_t\mid X)$。

**$\gamma=0$ 是参照点**：它编码的假定是，在每个时间 $t$，给定该时间为止的观测历史，不参加该时间计划访视的决定与该时间的生活质量之间没有残余依赖：

$$
P(R_t=1\mid\overline{O}_{t-1},Y_t)=P(R_t=1\mid\overline{O}_{t-1}).
$$

这个假定由 Lin, Scharfstein, and Rosenheck (2003) 提出，后来被 Vansteelandt, Rotnitzky and Robins (2007) 称为**序贯可解释性**（sequential explainability）。

**序贯可解释性不是 MAR 的特例。** 它看起来与 MAR 相似，但并不被 MAR 蕴含，因此基于它的分析必须视为**非随机缺失**分析。原因是：MAR 还对每个时间 $t$ 的缺失与该时间**未来**结局的依赖施加额外限制。

**它合理吗？** 如果个体是否参加一次计划访视，只依据既往访视中已披露、已记录在数据库里的信息，那么序贯可解释性可能是现实的。但在 IBCSG 研究中，它很可能不成立。举例来说，该假定意味着：若某个体今天决定缺席接下来的两次访视、随后再回来，他/她不会基于与反应相关的、不断变化的时依协变量重新审视这一决定。这不太可能，因为缺席某个研究周期的决定常常受到患者在先前缺席周期中演变的健康状况与心理状态的影响（Vansteelandt, Rotnitzky and Robins, 2007）。特别地，不参加一次计划访视的决定很可能不仅取决于以往参加访视时披露的情绪，也取决于临近计划访视时点尚未记录的情绪。因此，本章让 $\gamma$ 在一个合理范围内变动，以允许对序贯可解释性的偏离。

在模型 (17.15) 中，$\gamma$ 的大小可以这样理解：

$$
\exp(\gamma)
=\frac{\operatorname{odds}(R_t=0\mid Y_t=y+1,\overline{O}_{t-1})}
{\operatorname{odds}(R_t=0\mid Y_t=y,\overline{O}_{t-1})} \tag{17.16}
$$

对每个 $y$ 成立。因此 $\exp(\gamma)$ 表达的是：调整既往观测数据后，时间 $t$ 不参加计划访视的**比值比**在多大程度上依赖该时点的情绪。

### 17.3.4 估计：三个估计方程

设

$$
E(Y_t\mid X)=\beta_0+\beta_1X+\beta_2t+\beta_3Xt, \tag{17.17}
$$

其中 $X$ 表示治疗组（暂视为二分类）。主要兴趣在 $\beta_3$，它编码处理效应。本节说明：对模型 (17.15) 中 $\gamma$ 的每个固定取值，如何得到 $\beta$ 的半参数估计（Tsiatis, 2006）。为了一般性，先对更一般的模型给出结果：

$$
E(Y_t\mid X)=g_t(X;\boldsymbol{\beta}),\qquad t=1,\dots,T,
$$

其中 $g_t$ 是已知函数，关于未知有限维参数 $\boldsymbol{\beta}$ 光滑，$X$ 是 $W_0$ 的子向量；读者可以把 $g_t$ 直接取作 $\beta_0+\beta_1X+\beta_2t+\beta_3Xt$。

对每个固定的 $\gamma$，$\boldsymbol{\beta}$ 都是可识别的；但在小到中等样本量下，要得到性质良好的估计量，一般还需要额外的建模假定。本章考虑两种做法。

**做法一：对缺失概率假定参数模型。** 例如

$$
P(R_t=0\mid Y_t,\overline{O}_{t-1})
=\operatorname{expit}(\alpha_0+\alpha_1t+\alpha_2R_{t-1}+\alpha_3R_{t-1}Y_{t-1}+\alpha_4X+\gamma Y_t). \tag{17.18}
$$

更一般地，设

$$
P(R_t=0\mid Y_t,\overline{O}_{t-1})
=\operatorname{expit}\left\{h_t(\overline{O}_{t-1};\boldsymbol{\alpha})
+q_t(Y_t,\overline{O}_{t-1};\boldsymbol{\gamma})\right\},
$$

其中 $h_t$ 是已知函数，关于未知有限维参数 $\boldsymbol{\alpha}$ 光滑，参数化缺失对观测数据的依赖；$q_t$ 是已知函数，满足 $q_t(0,\overline{O}_{t-1};\boldsymbol{\gamma})=0$ 与 $q_t(Y_t,\overline{O}_{t-1};\mathbf{0})=0$，参数化缺失对被缺失结局本身的依赖（例如 $q_t=\gamma Y_t$）；$\boldsymbol{\gamma}$ 固定且已知。

$\boldsymbol{\alpha}$ 的估计量 $\widehat{\boldsymbol{\alpha}}$ 是如下估计方程的解（Vansteelandt, Rotnitzky and Robins, 2007）：

$$
0=\sum_{i=1}^n\sum_{t=1}^T
\left[1-\frac{R_{it}}{1+\exp\{h_t(\overline{O}_{i,t-1};\boldsymbol{\alpha})
+q_t(Y_{it},\overline{O}_{i,t-1};\boldsymbol{\gamma})\}}\right]
\psi_t^h(\overline{O}_{i,t-1}),
$$

其中 $\psi_t^h(\overline{O}_{t-1})$ 是观测历史的（本质上）任意函数，维数与 $\boldsymbol{\alpha}$ 相同。对固定的 $\gamma$，模型 (17.18) 中的 $\boldsymbol{\alpha}=(\alpha_0,\alpha_1,\alpha_2,\alpha_3,\alpha_4)'$ 可由下列方程的解估计：

$$
0=\sum_{i=1}^n\sum_{t=1}^T
(1,\ t,\ R_{i,t-1},\ R_{i,t-1}Y_{i,t-1},\ X_i)'
\left\{1-R_{it}
-R_{it}\exp(\alpha_0+\alpha_1t+\alpha_2R_{i,t-1}+\alpha_3R_{i,t-1}Y_{i,t-1}+\alpha_4X_i+\gamma Y_{it})\right\}.
$$

> **原书排版提示**：原书在正文中把模型 (17.18) 的参数写成 $\boldsymbol{\alpha}=(\alpha_1,\dots,\alpha_5)'$，但模型里实际是 $\alpha_0,\dots,\alpha_4$；这是下标平移的笔误，估计方程中的设计向量是 $(1,t,R_{t-1},R_{t-1}Y_{t-1},X)'$。本讲按 $\alpha_0,\dots,\alpha_4$ 使用。

无论 $\psi_t^h$ 如何选择，所得估计量都对 $\boldsymbol{\alpha}$ 相合。原因：$R_{it}$ 的条件均值等于 $1+\exp\{h_t+q_t\}$ 的倒数，所以上述方程在 $\boldsymbol{\alpha}$ 的总体值处确实均值为零。

给定 $\widehat{\boldsymbol{\alpha}}$，目标参数 $\boldsymbol{\beta}$ 是如下估计方程的解：

$$
\begin{aligned}
0=\sum_{i=1}^n\sum_{t=1}^T\Big[&
\mathbf{d}_t^h(X_i)R_{it}\{Y_{it}-g_t(X_i;\boldsymbol{\beta})\}\\
&\times\left(1+\exp\{h_t(\overline{O}_{i,t-1};\widehat{\boldsymbol{\alpha}})
+q_t(Y_{it},\overline{O}_{i,t-1};\boldsymbol{\gamma})\}\right)\\
&+\left\{1-\frac{R_{it}}{1+\exp\{h_t(\overline{O}_{i,t-1};\widehat{\boldsymbol{\alpha}})
+q_t(Y_{it},\overline{O}_{i,t-1};\boldsymbol{\gamma})\}}\right\}
\phi_t^h(\overline{O}_{i,t-1})\Big], \tag{17.19}
\end{aligned}
$$

其中 $\mathbf{d}_t^h(X)$ 与 $\phi_t^h(\overline{O}_{t-1})$ 是维数与 $\boldsymbol{\beta}$ 相同的任意函数。前两行的项：从结局模型取残差、对应答者计算、再施加逆权重以反映选择性；$\mathbf{d}_t^h(X)$ 的一个显然选择是 $E(Y_t\mid X)$ 模型中的协变量向量，即 $(1,X,t,Xt)'$。第三行加了一个零均值贡献，形式与估计 $\boldsymbol{\alpha}$ 的估计函数相同；它能否提高 $\widehat{\boldsymbol{\beta}}$ 的精密度，取决于 $\phi_t^h$ 的选取。

**做法二：对无应答者的期望结局假定参数模型。** 例如

$$
E(Y_t\mid R_t=0,\overline{O}_{t-1})
=\delta_1+\delta_2t+\delta_3R_{t-1}+\delta_4R_{t-1}Y_{t-1}+\delta_5X.
$$

更一般地，设 $E(Y_t\mid R_t=0,\overline{O}_{t-1})=m_t(\overline{O}_{t-1};\boldsymbol{\delta})$。$\boldsymbol{\delta}$ 的估计方程是

$$
0=\sum_{i=1}^n\sum_{t=1}^T
R_{it}\exp\{q_t(Y_{it},\overline{O}_{i,t-1};\boldsymbol{\gamma})\}
\{Y_{it}-m_t(\overline{O}_{i,t-1};\boldsymbol{\delta})\}
\psi_t^m(\overline{O}_{i,t-1}),
$$

其中 $\psi_t^m$ 是维数与 $\boldsymbol{\delta}$ 相同的任意指标函数。对固定的 $\gamma$，$\boldsymbol{\delta}=(\delta_1,\dots,\delta_5)'$ 可由

$$
0=\sum_{i=1}^n\sum_{t=1}^T
R_{it}\exp(\gamma Y_{it})
(Y_{it}-\delta_1-\delta_2t-\delta_3R_{i,t-1}-\delta_4R_{i,t-1}Y_{i,t-1}-\delta_5X_i)
(1,t,R_{i,t-1},R_{i,t-1}Y_{i,t-1},X_i)'
$$

的解估计。所得估计量对 $\boldsymbol{\beta}$ 相合，与 $\psi_t^m$ 的选取无关。理解方式：如式 (17.2) 一样，$\exp\{q_t(Y_{it},\overline{O}_{i,t-1};\boldsymbol{\gamma})\}$ 起**倾斜函数**的作用，把应答者的结局分布与无应答者的结局分布联系起来。

给定 $\widehat{\boldsymbol{\delta}}$，目标参数 $\boldsymbol{\beta}$ 是如下估计方程的解：

$$
\begin{aligned}
0=\sum_{i=1}^n\sum_{t=1}^T\Big[&
\mathbf{d}_t^m(X_i)\left\{R_{it}Y_{it}+(1-R_{it})m_t(\overline{O}_{i,t-1};\widehat{\boldsymbol{\delta}})
-g_t(X_i;\boldsymbol{\beta})\right\}\\
&+R_{it}\exp\{q_t(Y_{it},\overline{O}_{i,t-1};\boldsymbol{\gamma})\}
\{Y_{it}-m_t(\overline{O}_{i,t-1};\widehat{\boldsymbol{\delta}})\}
\phi_t^m(\overline{O}_{i,t-1})\Big]=0, \tag{17.20}
\end{aligned}
$$

其中 $\mathbf{d}_t^m(X)$ 与 $\phi_t^m(\overline{O}_{t-1})$ 是维数与 $\boldsymbol{\beta}$ 相同的任意函数。第一项含有一种**条件均值填补**：对应答者用观测结局，对无应答者用预测结局；$\mathbf{d}_t^m(X)$ 的显然选择同样是 $(1,X,t,Xt)'$。第二项加了一个零均值贡献，形式与估计 $\boldsymbol{\delta}$ 的估计函数相同。

**两种做法的比较。** 本章认为第二种不太可取。原因：$E(Y_t\mid R_t=0,\overline{O}_{t-1})$ 的模型在每个时间 $t$ 对结局均值施加限制，这些限制与 $E(Y_t\mid X)$ 的目标模型所施加的限制**可能并不相容**。特别地，可能不存在同时满足两个模型的联合分布，此时模型几乎必然被误设。

不过，很容易证明（Vansteelandt, Rotnitzky, and Robins, 2007）：当 $\mathbf{d}_t^h(X)=\mathbf{d}_t^m(X)$ 且

$$
\phi_t^h(\overline{O}_{t-1})=m_t(\overline{O}_{t-1};\widehat{\boldsymbol{\delta}})-g_t(X;\boldsymbol{\beta}),
\qquad
\phi_t^m(\overline{O}_{t-1})=\exp\{h_t(\overline{O}_{t-1};\widehat{\boldsymbol{\alpha}})\}
$$

时，估计方程 (17.19) 与 (17.20) 在数学上**恒等**。

**为什么推荐这些选择？**

- 它们给出精密度相当好的估计量：由式 (17.19) 的形式可以看到，并非只有在时间 $t$ 拥有完整信息的受试者才贡献信息；在时间 $t$ 结局缺失的受试者也贡献其缺失结局的预测值 $m_t(\overline{O}_{t-1};\widehat{\boldsymbol{\delta}})$。
- 它们给出对参数化建模假定依赖较小的估计量：当 $\phi_t^h$ 与 $\phi_t^m$ 取上述选择时，式 (17.19) 与 (17.20) 恒等。因此，只要缺失机制模型在每个时间 $t$ 正确设定，即便结局回归模型误设，估计量仍相合（由式 17.19）；只要结局回归模型正确设定，即便缺失机制模型误设，它也相合（由式 17.20）。这就是**双重稳健**（Robins and Rotnitzky, 2001; Tsiatis, 2006）。结合 17.2.2 节的讨论，这一性质在敏感性分析中尤其可取。

### 教学补充 17.B　式 (17.19) 与 (17.20) 的恒等：把代数写开

> 这是教学补充，原书说「容易证明」，但没有展开。下面把推荐 $\phi$ 下的恒等性一步步写出来，并用本讲的 R 复算逐行核对。

记 $p_{it}=P(R_{it}=1\mid Y_{it},\overline{O}_{i,t-1})$，$w_{it}=1/p_{it}=1+\exp(h_t+q_t)$。推荐选择下，式 (17.19) 的贡献是

$$
\mathbf{d}_t\left\{R_{it}(Y_{it}-g_t)w_{it}+\left(1-R_{it}w_{it}\right)(m_t-g_t)\right\}.
$$

展开：

$$
=R_{it}Y_{it}w_{it}-R_{it}g_tw_{it}+m_t-g_t-R_{it}w_{it}m_t+R_{it}w_{it}g_t
=R_{it}Y_{it}w_{it}+(1-R_{it}w_{it})m_t-g_t.
$$

式 (17.20) 的贡献（取 $\phi_t^m=\exp(h_t)$）是

$$
\mathbf{d}_t\left\{R_{it}Y_{it}+(1-R_{it})m_t-g_t
+R_{it}\exp(q_t)(Y_{it}-m_t)\exp(h_t)\right\}.
$$

利用 $\exp(q_t)\exp(h_t)=w_{it}-1$，第三项变成 $R_{it}(Y_{it}-m_t)(w_{it}-1)$。代入并合并：

$$
=R_{it}Y_{it}+(1-R_{it})m_t-g_t+R_{it}Y_{it}w_{it}-R_{it}Y_{it}-R_{it}m_tw_{it}+R_{it}m_t
=R_{it}Y_{it}w_{it}+(1-R_{it}w_{it})m_t-g_t.
$$

两式完全相同。**注意**：这个恒等不要求任何一个模型正确设定；它是代数恒等，因此可以逐行验证。R 复算中两式的最大差为 $5.68\times10^{-14}$（数值误差），见输出第 3 节。

**双重稳健的直觉**：式 (17.19) 的第一项在缺失机制正确时无偏（因为 $E[R/p]=1$），式 (17.20) 的第一项在结局模型正确时无偏（因为填补用的是正确的条件均值）。推荐 $\phi$ 把两者粘成同一个估计方程，所以只要两个模型有一个正确，估计就相合。

### 17.3.5 带单个标量敏感性参数的敏感性分析

现在把上一节的估计策略用于 IBCSG 试验 VI。全篇关注模型 (17.17)，把 $X$ 换成治疗组的虚拟指示变量。**表 17.1** 给出序贯可解释性假定下的分析结果（相对于治疗、时间、语言、既往出席情况与既往结局的观测信息）：

| 参数 | 估计 | 95% 置信区间 |
|---|---:|---:|
| 治疗 D 的时间效应 | −3.7 | −5.8 到 −1.6 |
| 时间效应 A−D | 1.5 | −1.3 到 4.3 |
| 时间效应 B−D | 2.0 | −0.53 到 4.6 |
| 时间效应 C−D | 1.7 | −1.2 到 4.7 |

表 17.1 显示：治疗 D 下生活质量随时间有显著改善；各治疗之间的差异很小且不显著。

这个分析为敏感性分析提供了一个自然的参照点。一方面，序贯可解释性假定在两类数据生成机制之间构成一个**分界点**：一类是生活质量高时更可能出席，另一类是生活质量差时更可能出席。另一方面，序贯可解释性可通过收集缺失情况的预测变量而变得更可信，从而在某些分析中可以被发展成一个相当合理的假定。

但在此处，序贯可解释性很可能不成立。事实上，即使在治疗与语言相同、既往出席情况与已记录的生活质量结局历史也相同的患者中，生活质量差的那些人不出席的可能性也相当大。

因此，本章开展敏感性分析，允许偏离序贯可解释性。具体地，假定每个时间 $t$ 的缺失情况可由**紧邻时间 $t$ 之前的生活质量结局**来解释，而不论其是否已被记录：

$$
\operatorname{logit}P(R_t=0\mid\overline{O}_{t-1},Y_t)
=h_t(\overline{O}_{t-1})+\gamma(1-R_{t-1})Y_t.
$$

由于紧邻时间 $t$ 之前的结局在 $R_{t-1}=1$ 时已包含于观测历史 $\overline{O}_{t-1}$ 之中，这个模型只在先前结局缺失时才允许对 $Y_t$ 的依赖。依赖的大小 $\gamma$ 未知，在敏感性分析中设定并变动。

具体地，在上述模型下，令

$$
\gamma\in\left[-\frac{1}{\operatorname{SD}(Y)},\ \frac{1}{\operatorname{SD}(Y)}\right],
$$

每次把 $\gamma$ 视为已知，重复分析。这个区间的选择相当于允许：QOL 每增加一个标准差（SD），缺席一次访视的几率至多升高到 $\exp(1)=2.72$ 倍、或缩小到其倒数。结果见原书图 17.4（四面板敏感性图；本讲不复制，改用 R 复算的教学数据画同样的图，见后面的图 17.3）。

**原书的解读**：$\gamma$ 的正值事先被认为更合理，因为它们表达「先前访视中生活质量较差者缺席访视的可能性更大」。在这个方向下，图 17.4 显示：治疗 D 下生活质量随时间的改善可能被高估达约 1 个单位，但尽管存在缺失数据的不确定性，改善具有显著性的证据仍然存在。各治疗之间时间效应的对比对缺失数据**很少敏感**；不论缺失机制如何（在所考虑的那一类之内），关于治疗间效应存在差异的证据始终缺乏。

### 17.3.6 如何汇总敏感性分析的结果

敏感性图很有信息量，但对研究结果的使用者可能过于细致：他们往往难以判断敏感性参数的哪些取值是合理的。当敏感性参数不止一个时，图还可能难以绘制；这又会产生一个不良后果——助长使用过于简单化的缺失机制模型。

本着「汇总数据是统计学家的职责」这一精神，实际报告时更可取的策略或许是：**先收集关于敏感性参数合理取值范围的学科实质知识，再用它汇总敏感性分析的结果**（例如 Scharfstein, Daniels, and Robins, 2003）。

例如，假设 QOL 每增加 1 个 SD 时某次访视缺失的几率最高可增大或减小 2.72 倍，则由图 17.4 可推出：治疗 D 下的时间效应估计介于 **−2.7 与 −4.5** 之间（按绝对值从大到小写；原书原文如此）。这类区间被许多作者考虑过（Horowitz and Manski, 2000; Manski, 1990, 2003; Kenward, Molenberghs, and Goetghebeur, 2001; Molenberghs, Kenward and Goetghebeur, 2001; Robins, 1989, p. 123; Romano and Shaikh, 2008; Vansteelandt et al., 2006）。Kenward, Molenberghs and Goetghebeur (2001)、Molenberghs, Kenward and Goetghebeur (2001) 与 Vansteelandt et al. (2006) 称之为**（估计的）不可知区间**（ignorance interval），Romano and Shaikh (2008) 称之为**识别集**（identified set）。这类区间表达数据不完备所致的不确定性，但**忽略有限样本的不精确性**。

数据不完备与有限样本变异度共同造成的不确定性，可以通过**不确定区间**（uncertainty interval）表达（Imbens and Manski, 2004; Vansteelandt et al., 2006）。正如置信区间表达点估计上的有限样本不确定性，这类区间表达不可知区间上的有限样本不确定性。

给定敏感性参数 $\gamma$ 的集合 $\Gamma$，对参数 $\beta$ 的 **95% 逐点不确定区域**（pointwise uncertainty region）定义为区域 $\mathcal{U}$，它对一切 $\gamma\in\Gamma$ 一致地以至少 95% 的概率覆盖 $\beta$：

$$
\inf_{\gamma\in\Gamma}P\{\beta(\gamma)\in\mathcal{U}\}\ge0.95,
$$

其中 $\beta(\gamma)$ 是敏感性参数取 $\gamma$ 时、按观测数据总体分布算出的 $\beta$ 值。

对**标量**参数 $\beta$，Vansteelandt et al. (2006) 把这类区域估计为

$$
\left[\widehat{\beta}_l-c\times\operatorname{se}(\widehat{\beta}_l),\quad
\widehat{\beta}_u+c\times\operatorname{se}(\widehat{\beta}_u)\right],
$$

其中 $\widehat{\beta}_l$ 是估计的不可知区间的下界（标准误 $\operatorname{se}(\widehat{\beta}_l)$），$\widehat{\beta}_u$ 是上界（标准误 $\operatorname{se}(\widehat{\beta}_u)$）；常数 $c$ 近似于标准正态分布的第 95 个百分位数 **1.645**，并可以更精确地取为下列方程的解：

$$
\min\left\{
\Phi(c)-\Phi\left(-c-\frac{\widehat{\beta}_u-\widehat{\beta}_l}{\operatorname{se}(\widehat{\beta}_u)}\right),
\ \Phi\left(c+\frac{\widehat{\beta}_u-\widehat{\beta}_l}{\operatorname{se}(\widehat{\beta}_l)}\right)-\Phi(-c)
\right\}=0.95, \tag{17.21}
$$

当 $\widehat{\beta}_l$ 与 $\widehat{\beta}_u$ 联合渐近正态、且给出最坏/最好情形估计的 $\gamma$ 值与观测数据分布独立时成立。若这些假定不成立，可采用更精细的自助法（Todem, Fine, and Peng, 2010）或子抽样（Romano and Shaikh, 2008）。

> **关于 $c$ 的常见误解**：$c$ 并不总是 1.645。若不可知区间宽度 $\widehat{\beta}_u-\widehat{\beta}_l\to0$，式 (17.21) 化为 $2\Phi(c)-1=0.95$，解是 $c=1.96$；若不可知区间很宽，$c\to1.645$。所以 $c\in[1.645,1.96]$。本讲的 R 复算会给出一个具体例子：当不可知区间 [−1.759, −0.787] 与标准误约 0.10 时，$c=1.645$；当不可知区间很窄时，$c$ 会接近 1.96。

Romano and Shaikh (2008) 把 $\beta$ 的逐点不确定区间称为**在水平上逐点相合**的置信区间：这些区间只对固定的概率分布有效。他们还发展了**在水平上一致相合**的置信区间，实质上保证存在一个最小样本量，一旦达到该样本量，无论数据生成分布如何都能达到足够覆盖率。

假设「QOL 每增加 1 SD 时某次访视缺失的几率最高可增大或减小 2.72 倍」，**表 17.2** 给出逐点估计不确定区域（Pointwise Estimated Uncertainty RegiOns, **EUROs**）：

| 参数 | 估计 | 95% 置信区间 | 95% 逐点 EURO |
|---|---:|---:|---:|
| 治疗 D 的时间效应 | −3.7 | −5.8 到 −1.6 | −5.7 到 −0.81 |
| 时间效应 A−D | 1.5 | −1.3 到 4.3 | −1.4 到 4.3 |
| 时间效应 B−D | 2.0 | −0.53 到 4.6 | −1.2 到 4.1 |
| 时间效应 C−D | 1.7 | −1.2 到 4.7 | −1.5 到 3.9 |

EURO 并不比「假定序贯可解释性」的 95% 置信区间宽多少。原因有两方面：一是在所考虑的模型下，这些估计对缺失假定并不十分敏感；二是估计的不可知区间宽度部分补偿了抽样变异所造成的不确定性。

所报告的 95% 逐点 EURO 使我们能得出如下结论：尽管存在缺失数据，治疗 D 下生活质量的逐月改善仍相当于生活质量降低 **0.81 至 5.7**，且这一结论至少具有 95% 的概率。这类区间的吸引力在于：它们可以像通常的 95% 置信区间那样使用和解释，尽管它们表达的是额外的缺失数据不确定性。特别地，由治疗 D 下时间效应的 95% 逐点 EURO 不包含 0，可以推出在 5% 显著性水平下治疗 D 的生活质量存在显著改善；该假设检验对应的 Ⅰ 类错误率至多为 5%（Vansteelandt et al., 2006）。

> **不能从表 17.2 反推出全部标准误**：EURO 的端点依赖 $\operatorname{se}(\widehat{\beta}_l)$ 与 $\operatorname{se}(\widehat{\beta}_u)$，而表中只给了点估计与置信区间。因此本讲不假装能逐位复算 EURO；我们复算的是**公式与 $c$ 的求解**，并在教学数据上给出完整的区间。

### 17.3.7 敏感性参数为向量时的分析

当各组适用不同的缺失机制时，治疗效应的估计受不完全数据不确定性的影响很可能最严重。有鉴于此，原书在如下模型下重新分析数据：

$$
\operatorname{logit}P(R_t=0\mid\overline{O}_{t-1},Y_t)
=h_t(\overline{O}_{t-1})+\gamma_1Y_tI(T=D)+\gamma_2Y_tI(T\neq D),
$$

它容许各时点 $t$ 的缺失对前一结局的依赖在组 D 中不同于其他组。敏感性分析让 $\gamma_1,\gamma_2$ 在 $[-1/25,1/25]$ 内独立变动（$1/25$ 与 $1/\operatorname{SD}(Y)$ 的量级一致，说明作者取的 $\operatorname{SD}(Y)\approx25$）。

由于驱动缺失机制的参数不止一个，展示结果更麻烦。原书图 17.5 与图 17.6 的做法是：固定其中一个参数在网格上变动，把另一个参数在其范围内变动所导致的不可知区间与 95% 逐点不确定区间画成带状。这些图再次显示**相当小的敏感性**，并把作者引向与之前相同的结论。

> **教学提醒**：这类图不是「三维曲面」，而是把二维敏感性压成「区间随 $\gamma_1$ 变化」的带状图。读图时要看清：实线是估计的不可知区间，虚线是 95% 逐点不确定区间；$\gamma_2$ 是在其范围内变动而不是固定值。

---

## 17.4 讨论

本章关注的敏感性分析策略以不完全数据的**选择模型**为基础。我们强调了这类分析的两个主要困难。

**第一个困难**：要构造一类选择模型、用以参数化不完全数据信息性的不同程度，可能很困难。本章在非单调缺失随访数据的背景下说明了这一点：偏离默认 MAR 被证明难以参数化（另见 Robins and Gill, 1997）。

**第二个困难**：对应不同信息性程度的不同选择模型，其拟合观测数据的程度可能参差不齐，甚至某些模型可能被观测数据强烈拒绝。这**未必**意味着那些信息性程度不可信；恰恰相反，它可能指向：在那些信息性程度上所假定的参数化建模假定不可信。这提示：依据所选的缺失假定不同，可能需要不同的参数化建模假定。由于在每一种缺失假定下都改用不同的参数模型通常无法完成，本章转而采用不强加较强参数化假定的**半参数程序**。

本章用 IBCSG 试验 VI 的重新分析说明了这套方法。该分析表明：构造一类允许「缺失对缺失数据的依赖程度」可变的缺失假定，可能颇具挑战。但倘若要遵循 17.2.1 节的原则——缺失假定应当只是关于不完全数据的假定，而不是关于观测数据的假定——参数化敏感性分析（见第 16 章）也并无不同。

**相关文献**：半参数敏感性分析方法已经针对以下情形发展起来：

- 缺失协变量（Egleston and Wong, 2009）；
- 固定时间点退出的单调缺失随访数据（Rotnitzky, Robins, and Scharfstein, 1998; Birmingham, Rotnitzky, and Fitzmaurice, 2003）；
- 随机时间点退出的单调缺失随访数据（Scharfstein, Robins, and Rotnitzky, 1999a）；
- 具信息性的结局依赖性随访数据（Buzkova and Lumley, 2009）；
- 受信息性删失影响的事件发生时间数据（Scharfstein et al., 2001; Scharfstein and Robins, 2002）；
- 信息性区间删失的事件发生时间数据（Shardell, Scharfstein, and Bozzette, 2007）；
- 受信息性删失影响的经生活质量调整的失效时间数据（Rotnitzky, Bergesio, and Farall, 2009）；
- 受竞争风险影响的事件发生时间数据（Shardell, Scharfstein, and Bozzette, 2007）。

Rotnitzky et al. (2001) 与 Rotnitzky et al. (2009) 分别把结果推广到结局为连续型或事件时间、且缺失或删失有多种成因的情形。Scharfstein, Daniels, and Robins (2003) 考虑了贝叶斯对应形式。当数据结构和上述文献不同时，「界定一类合适的缺失假定」这一问题必须重新考虑。

### 17.4.1 实际报告建议

在实际报告方面，本章建议：

1. 在某个**参照缺失假定**（例如 MAR 或序贯可解释性）下得到分析结果；
2. 同时披露对应于一组敏感性参数的 **95% 逐点不确定区间**，这组敏感性参数应包含所有被学科专家视为合理的缺失机制；
3. 理想情况下，这组敏感性参数应在**数据收集之前**预先设定；当累积到的缺失机制信息与预设选择矛盾时，可以放宽；
4. 把逐点不确定区间作为结果的汇总来报告。它们的优点是：基本上可以像通常的置信区间那样解释和使用，同时又对研究结果实际存在的不确定性给出更诚实的表达。

### 17.4.2 用先验分布表达对缺失机制的信念

在某些情形下，学科专家可能更愿意以敏感性参数 $\gamma$ 上的**先验分布**来表达先验信念，而不是以「一组被视为合理的取值」来表达。例如，可以把对标量 $\gamma$ 的先验信念表达为以 $1/\{2\operatorname{SD}(Y)\}$ 为中心、标准差为 $1/\{4\operatorname{SD}(Y)\}$ 的正态分布，使大部分概率质量对应于 0 与 $1/\operatorname{SD}(Y)$ 之间的取值。

更一般地，这类先验分布可以从学科专家处**提炼**（elicit）得到，例如使用试验轮盘（trial roulette）（Gore, 1987）；涉及提炼专家知识的详细敏感性分析，见 Scharfstein, Daniels, and Robins (2003) 与 Shardell et al. (2008a)。

给定这样的先验分布 $f(\gamma)$，可以把 95% 不确定区域针对目标参数 $\beta$ 另行定义为满足

$$
\int P\{\beta(\gamma)\in\mathcal{U}\}\,f(\gamma)\,d\gamma\ge95\%
$$

的区域 $\mathcal{U}$；类比贝叶斯术语，它可称为 **95% 后验不确定区域**。如何最好地估计该区域，还有待进一步研究。

### 17.4.3 比值比敏感性参数的不可合并性

尽管有这些进展，在每一次敏感性分析中，给出一组合理的敏感性参数仍然是一项令人却步的任务。尤其因为：用以标记所考虑选择模型的**比值比敏感性参数具有不可合并性**（non-collapsibility）（Greenland, Robins, and Pearl, 1999）。

不可合并性意味着：即便某个已测得的局外协变量与结局无关，在对它进行调整之后，这些敏感性参数的含义与大小仍可能改变。直观上，人们会期望在选择模型中加入局外协变量能**减弱**缺失对不完全结局的依赖；但在选取合理敏感性参数时，一个障碍是：鉴于不可合并性，这种衰减**并无保证**（例如 Scharfstein, Robins, and Rotnitzky, 1999b）。

**部分补救办法**：把解释集中于**标准化后的敏感性参数**。这类参数可以这样得到：在敏感性参数的表达式中，把条件概率 $P(R_t=0\mid Y_t=y,\overline{O}_{t-1})$ 换成标准化概率

$$
\frac{1}{n}\sum_{i=1}^n\operatorname{expit}\left\{h_t(\overline{O}_{i,t-1};\widehat{\boldsymbol{\alpha}})+\gamma y\right\}
$$

（对 $y$ 的一个给定取值）。这样得到的参数不再依赖协变量分布的具体取值，跨研究比较时更稳定。

> **一句话总结本章**：半参数敏感性分析的核心不是「找一个正确的缺失模型」，而是构造一类**同等相容**的缺失假定，让 $\gamma$ 在合理范围内变动，并用不可知区间/逐点不确定区间把「数据本身说不清的那部分不确定性」诚实地摆到台面上。

---

## 教学补充 17.C　教学构造的纵向数据：把式 (17.15)–(17.20) 跑一遍

> 本节是教学补充，不是原书内容。原书用 IBCSG 数据，数据不可得；下面用一套**教学构造**的数据演示同一套估计方程。所有数字来自本讲 `code/chapter-17.R` 的一次实际运行（R 4.6.0），输出见后面的「R 复算」。

### 数据生成

- $N=5000$ 名受试者，$T=6$ 次随访；$X\in\{0,1\}$ 为二分类处理。
- 结局：$Y_t=50+2X-2t+1\cdot Xt+b_i+\varepsilon_{it}$，$b_i\sim N(0,8^2)$，$\varepsilon_{it}\sim N(0,12^2)$。边际均值模型正是 (17.17)，真实 $\boldsymbol{\beta}=(50,2,-2,1)$。
- 缺失机制：

$$
\operatorname{logit}P(R_t=0\mid Y_t,\overline{O}_{t-1})
=\alpha_0+\alpha_1t+\alpha_2R_{t-1}+\alpha_3X+\gamma_{\text{true}}(1-R_{t-1})Y_t,
$$

真实 $\boldsymbol{\alpha}=(-2.0,0.04,0.6,0.2)$，$\gamma_{\text{true}}=0.04$。注意符号：这里 $P(R=0)$ 是**缺失**的概率，所以 $\gamma>0$ 表示「$Y$ 越大（QOL 越差）越容易缺失」，与临床推测一致。
- 生成方式：先独立生成完整的 $Y$，再按上式逐个时间点生成 $R_t$。因为 $R_t$ 依赖 $Y_t$，这是非随机缺失；又因为允许 $R_t=1$ 在 $R_{t-1}=0$ 之后出现，缺失模式是非单调的。

本讲实际运行得到：总缺失率 31.0%；至少缺 1 次 80.4%（原书 80.5%）；至少缺 3 次 31.0%；全缺 1.0%。缺失模式共 64 种，最常见的几种是「全部观测」（19.6%）、「只有最后一次缺失」（6.9%）等。**这些比例是教学构造的巧合，不是 IBCSG 的复现**；我们只是把缺失率调到与原书同一量级，便于对照。

### 估计结果

固定 $\gamma$，用 17.3.4 节的三个估计方程：

| $\gamma$ | IPW $\widehat{\beta}_3$ | 增广 $\widehat{\beta}_3$ | 填补 $\widehat{\beta}_3$ | 治疗 D 的时间效应 $\widehat{\beta}_2+\widehat{\beta}_3$ |
|---:|---:|---:|---:|---:|
| 0.00 | 0.832 | 0.818 | 0.818 | −1.299 |
| 0.02 | 0.888 | 0.887 | 0.887 | −1.146 |
| 0.04（真值） | 0.961 | 0.958 | 0.958 | −0.993 |
| 0.06 | 1.047 | 1.028 | 1.028 | −0.841 |

读法：

- 三种估计在同一个 $\gamma$ 下几乎相同；增广与填补在推荐 $\phi$ 下**逐位相同**（最大差 $5.68\times10^{-14}$），这正是 17.B 的恒等性。
- 在真值 $\gamma=0.04$ 处，时间效应估计为 −0.993，真实值是 −1；处理×时间估计 0.958，真实值 1。两者都很接近。
- 在 $\gamma=0$（序贯可解释性）处，时间效应估计为 −1.299，**高估了改善约 0.3**。这就是「忽略缺失机制的信息性会给出过于乐观的结论」的具体表现。
- 在 $\gamma=0$ 处，$\widehat{\boldsymbol{\alpha}}=(-0.168,0.025,-1.241,0.308)$，与真值 $(-2.0,0.04,0.6,0.2)$ 相差很远。这不是程序错误：$\gamma=0$ 时缺失模型**误设**，$\widehat{\boldsymbol{\alpha}}$ 收敛到「伪真值」。这提醒我们：参考分析本身也依赖 $\gamma$，不能把 $\gamma=0$ 当作「无假定」的默认。

### 敏感性曲线与区间

在 $\gamma\in[-1/\operatorname{SD}(Y),1/\operatorname{SD}(Y)]=[-0.067,0.067]$ 上取 21 个点，得到：

- 不可知区间：$[-1.759,-0.787]$；
- $\gamma=0$ 的参考估计：$-1.299$，95% CI $[-1.468,-1.130]$；
- 由式 (17.21) 解出 $c=1.645$（因为不可知区间远宽于标准误），95% 逐点 EURO：$[-1.939,-0.621]$。

EURO 比参考 CI 更宽，但两者都不含 0，所以「治疗 D 下时间效应为负（改善）」的结论稳健。这与原书 IBCSG 分析的定性结论一致：**对缺失机制的敏感性有限，主结论不变**。

### 自助法核对

按受试者重抽样 $B=100$ 次，在 $\gamma=0.04$ 处比较夹心标准误与自助标准误：

| 参数 | 点估计 | 夹心 SE | 自助 SE |
|---|---:|---:|---:|
| 截距 | 49.578 | 0.316 | 0.280 |
| 处理主效应 | 2.543 | 0.458 | 0.414 |
| 时间 | −1.951 | 0.083 | 0.067 |
| 处理×时间 | 0.958 | 0.122 | 0.107 |

两者同量级，说明方差公式实现正确；夹心略大，是因为它没有把 $\alpha,\delta$ 的估计不确定性传播进去（保守方向）。原书的理论方差会同时考虑 $\widehat{\boldsymbol{\alpha}}$、$\widehat{\boldsymbol{\delta}}$ 与 $\widehat{\boldsymbol{\beta}}$ 的联合影响，本讲的教学实现只做了 $\beta$ 方程的夹心，已如实标注。

### 图 17.3：敏感性曲线与两类区间

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 17.3　敏感性曲线：治疗 D 的时间效应怎样随 $\gamma$ 变化</p>
    <p class="viz-sub">数据为教学构造（$N=5000$，$T=6$，缺失率 31.0%），不是 IBCSG 数据。实线是增广估计，虚线是逐点 95% 置信区间；水平虚线是不可知区间端点，点线是 95% 逐点 EURO 端点。数值由本讲 R 脚本实际运行得到。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f173-g">敏感性参数 $\gamma$ <output id="f173-g-out">0.000</output></label>
        <input type="range" id="f173-g" min="0" max="20" step="1" value="10">
      </div>
      <div class="ctl">
        <label><input type="checkbox" id="f173-ign" checked> 显示不可知区间</label>
      </div>
      <div class="ctl">
        <label><input type="checkbox" id="f173-euro" checked> 显示 95% EURO</label>
      </div>
    </div>
    <div id="f173"></div>
    <div class="viz-readout" id="f173-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>增广估计</span>
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.5"></span>95% CI</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>不可知区间</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>95% EURO</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>$\gamma_{\mathrm{true}}$ / $\gamma=0$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f173");
    if (!host || !window.MDM) return;
    var gIn = document.getElementById("f173-g");
    var gOut = document.getElementById("f173-g-out");
    var ignChk = document.getElementById("f173-ign");
    var euroChk = document.getElementById("f173-euro");
    var out = document.getElementById("f173-out");
    var G = [-0.067, -0.0603, -0.0536, -0.0469, -0.0402, -0.0335, -0.0268, -0.0201,
             -0.0134, -0.0067, 0, 0.0067, 0.0134, 0.0201, 0.0268, 0.0335, 0.0402,
             0.0469, 0.0536, 0.0603, 0.067];
    var B = [-1.7593, -1.7219, -1.6816, -1.6389, -1.5941, -1.5475, -1.4996, -1.4505,
             -1.4006, -1.3501, -1.2991, -1.2479, -1.1965, -1.1452, -1.0939, -1.0427,
             -0.9916, -0.9405, -0.8895, -0.8383, -0.787];
    var SE = [0.1091, 0.1032, 0.0986, 0.0952, 0.0926, 0.0907, 0.0891, 0.088, 0.0872,
              0.0866, 0.0863, 0.0861, 0.0862, 0.0866, 0.0872, 0.0882, 0.0895, 0.0914,
              0.0938, 0.0969, 0.1009];
    var IGN = [-1.7593, -0.787], EURO = [-1.9388, -0.621], GTRUE = 0.04;
    var XLO = -0.067, XHI = 0.067, YLO = -2.05, YHI = -0.50;

    function draw() {
      var idx = parseInt(gIn.value, 10), g = G[idx];
      gOut.textContent = g.toFixed(3);
      host.innerHTML = "";
      var C = new MDM.Chart(host, {
        height: 400, margin: { top: 22, right: 20, bottom: 48, left: 66 },
        xDomain: [XLO, XHI], yDomain: [YLO, YHI],
        xTicks: 7, yTicks: 6,
        xLabel: "敏感性参数 γ", yLabel: "治疗 D 的时间效应",
        xFormat: function (v) { return MDM.fmt(v, 2); },
        yFormat: function (v) { return MDM.fmt(v, 1); }
      });
      C.setScales([XLO, XHI], [YLO, YHI]).axes();
      if (ignChk.checked) {
        C.hline(IGN[0], { color: "var(--series-3)", dash: "4 4" });
        C.hline(IGN[1], { color: "var(--series-3)", dash: "4 4" });
        C.text(C.x(XHI) - 4, C.y(IGN[0]) - 5, "不可知下界 " + MDM.fmt(IGN[0], 3),
          { anchor: "end", size: 10, color: "var(--series-3)" });
        C.text(C.x(XHI) - 4, C.y(IGN[1]) - 5, "不可知上界 " + MDM.fmt(IGN[1], 3),
          { anchor: "end", size: 10, color: "var(--series-3)" });
      }
      if (euroChk.checked) {
        C.hline(EURO[0], { color: "var(--series-5)", dash: "2 3" });
        C.hline(EURO[1], { color: "var(--series-5)", dash: "2 3" });
        C.text(C.m.left + 8, C.y(EURO[0]) - 5, "EURO 下界 " + MDM.fmt(EURO[0], 3),
          { size: 10, color: "var(--series-5)" });
        C.text(C.m.left + 8, C.y(EURO[1]) + 13, "EURO 上界 " + MDM.fmt(EURO[1], 3),
          { size: 10, color: "var(--series-5)" });
      }
      var up = [], lo = [], pts = [];
      for (var i = 0; i < G.length; i++) {
        pts.push([G[i], B[i]]);
        up.push([G[i], B[i] + 1.96 * SE[i]]);
        lo.push([G[i], B[i] - 1.96 * SE[i]]);
      }
      C.line(up, { color: "var(--series-1)", width: 1.1, dash: "4 3", opacity: 0.55 });
      C.line(lo, { color: "var(--series-1)", width: 1.1, dash: "4 3", opacity: 0.55 });
      C.line(pts, { color: "var(--series-1)", width: 2.6 });
      C.vline(0, { color: "var(--series-2)", dash: "3 4" });
      C.vline(GTRUE, { color: "var(--series-2)", dash: "6 3" });
      C.text(C.x(0) + 4, C.m.top + 6, "γ=0 序贯可解释性", { size: 10, color: "var(--series-2)" });
      C.text(C.x(GTRUE) + 4, C.m.top + 22, "γ_true=0.04", { size: 10, color: "var(--series-2)" });
      C.dots([[g, B[idx]]], { color: "var(--series-1)", r: 5.5, ring: true });
      C.text(C.x(g), C.y(B[idx]) - 12, MDM.fmt(B[idx], 3),
        { anchor: "middle", size: 10, color: "var(--ink-2)", mono: true });
      var change = B[idx] - B[10];
      out.innerHTML = "当前 $\\gamma=" + g.toFixed(3) + "$：估计 " + MDM.fmt(B[idx], 3) +
        "，95% CI [" + MDM.fmt(B[idx] - 1.96 * SE[idx], 3) + ", " + MDM.fmt(B[idx] + 1.96 * SE[idx], 3) +
        "]。相对 $\\gamma=0$ 的变化 " + (change >= 0 ? "+" : "") + MDM.fmt(change, 3) +
        "；不可知区间 [" + MDM.fmt(IGN[0], 3) + ", " + MDM.fmt(IGN[1], 3) + "]，95% EURO [" +
        MDM.fmt(EURO[0], 3) + ", " + MDM.fmt(EURO[1], 3) + "]。CI 不含 0，所以在 5% 水平下仍显著。" +
        (Math.abs(g - GTRUE) < 1e-9 ? " 当前是教学数据的真实 $\\gamma$。" : "");
    }
    gIn.addEventListener("input", draw);
    ignChk.addEventListener("change", draw);
    euroChk.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 案例：IBCSG 试验 VI 的敏感性分析

这个案例把本章的方法串起来。原书的分析步骤如下；数据不可得，所以数值按表 17.1/17.2 转录，不假装复算。

**第 1 步：明确目标参数。** 关心治疗 D 下 QOL 随时间的月变化，以及各治疗之间时间效应的对比。模型是 (17.17)，$X$ 为治疗组虚拟变量，$\beta_3$ 为处理×时间交互。

**第 2 步：选参照缺失假定。** 用序贯可解释性（$\gamma=0$）：给定既往观测历史，当前是否出席与当前 QOL 无残余依赖。这个假定是「高 QOL 更可能出席」与「低 QOL 更可能出席」两类机制的分界点。

**第 3 步：构造偏离方向。** 假定当前缺失只通过**紧邻的前一次 QOL** 依赖当前结局，且只在前一次结局缺失时才有这条通道：

$$
\operatorname{logit}P(R_t=0\mid\overline{O}_{t-1},Y_t)
=h_t(\overline{O}_{t-1})+\gamma(1-R_{t-1})Y_t.
$$

$\gamma>0$ 表示前次 QOL 差的人更可能缺席；这是作者认为更合理的方向。

**第 4 步：变动 $\gamma$ 并重复估计。** $\gamma\in[-1/\operatorname{SD}(Y),1/\operatorname{SD}(Y)]$，即每 SD 的 QOL 变化对应缺席比值比最多 2.72 倍。得到图 17.4 的四面板敏感性图。

**第 5 步：汇总。** 在 $\gamma$ 的合理范围内，D 的时间效应从 −3.7 滑到约 −4.5（绝对值变大，改善被「收回」一部分）；但 95% 逐点 EURO $[-5.7,-0.81]$ 仍不含 0。A−D、B−D、C−D 的 EURO 都含 0，说明治疗间差异始终没有证据。

**第 6 步：报告。** 给出参照分析 + 表 17.2 的 EURO，并说明 $\gamma$ 范围的学科依据（每 SD 2.72 倍）。

把原书与我们的教学模拟并排看：

| 维度 | 原书 IBCSG | 本讲教学模拟 |
|---|---|---|
| 数据 | 463 名患者，6 次随访，非单调缺失 | 5000 名受试者，6 次随访，教学构造 |
| 缺失率 | 至少缺 1 次 80.5%，全缺 2.2% | 至少缺 1 次 80.4%，全缺 1.0% |
| 参照 $\gamma=0$ 的 D 时间效应 | −3.7（95% CI −5.8 到 −1.6） | −1.299（95% CI −1.468 到 −1.130） |
| $\gamma$ 范围 | $\pm1/\operatorname{SD}(Y)$，每 SD 2.72 倍 | $\pm0.067$，每 SD 2.72 倍 |
| 不可知区间 | 约 −2.7 到 −4.5（正文） | −1.759 到 −0.787 |
| 95% 逐点 EURO | −5.7 到 −0.81 | −1.939 到 −0.621 |
| 结论 | 改善仍显著；治疗间差异无证据 | 改善仍显著；治疗间差异无证据 |

两者的数值不可比（结局尺度、协变量、缺失机制都不同），但**定性结论一致**：在这个缺失机制类别内，主结论对 $\gamma$ 不很敏感，而 EURO 比普通 CI 更宽、更诚实。

---

## R 复算

本讲脚本 `code/chapter-17.R` 在 R 4.6.0 下实际运行，退出码 0。它做三件事：

1. 数值核对示例 1–3 的式 (17.2)、(17.3)、(17.4)、(17.8)；
2. 在教学构造的纵向数据上实现式 (17.15)–(17.20)，比较 IPW、增广 IPW 与填补；
3. 计算敏感性曲线、不可知区间与 95% 逐点 EURO，并用个体自助法核对标准误。

脚本没有使用任何原书未公开的数据；IBCSG 的数值只出现在上面的表格转录中。

```text
== 1. 示例 1：式 (17.1)-(17.4) 的数值核对 ==
式 (17.3) 在 x=-0.25,0,0.5,1 与 gamma=-3,-1.5,0,1.5,3 下的积分：
  gamma= -3.0  1.00000000 1.00000000 1.00000000 1.00000000 
  gamma= -1.5  1.00000000 1.00000000 1.00000000 1.00000000 
  gamma=  0.0  1.00000000 1.00000000 1.00000000 1.00000000 
  gamma=  1.5  1.00000000 1.00000000 1.00000000 1.00000000 
  gamma=  3.0  1.00000000 1.00000000 1.00000000 1.00000000 
式 (17.3) 的混合形式与直接形式最大差：5.55e-17
式 (17.4) 与式 (17.3) 在 gamma=1 处的最大差：5.55e-17（同一密度，不同写法）
条件均值 E(Y|X=x)：解析值 x + p*gamma，与数值积分对照
  gamma= -3.0  E=-1.367378  x+p*gamma=-1.367378
  gamma= -1.5  E=-0.433689  x+p*gamma=-0.433689
  gamma=  0.0  E=0.500000  x+p*gamma=0.500000
  gamma=  1.5  E=1.433689  x+p*gamma=1.433689
  gamma=  3.0  E=2.367378  x+p*gamma=2.367378
E(Y|X) 偏离线性的程度（对 x 做线性回归的最大偏差）：
  gamma= -3.0  最大偏差 0.2634  （E(Y|X)-X 的最大值 2.8577）
  gamma= -1.5  最大偏差 0.1317  （E(Y|X)-X 的最大值 1.4289）
  gamma=  0.0  最大偏差 0.0000  （E(Y|X)-X 的最大值 0.0000）
  gamma=  1.5  最大偏差 0.1317  （E(Y|X)-X 的最大值 1.4289）
  gamma=  3.0  最大偏差 0.2634  （E(Y|X)-X 的最大值 2.8577）
式 (17.8) 的 h(X) 与 (1-gamma)X - gamma^2/2 的最大差：3.55e-15

== 2. 教学构造的纵向试验：机制、缺失模式与真实参数 ==
N=5000，T=6，总观测 30000，缺失率 31.0%
缺失模式共 64 种；最常见的 5 种：
  111111 : 979 人（19.6%）
  111110 : 346 人（6.9%）
  111100 : 230 人（4.6%）
  111101 : 197 人（3.9%）
  111011 : 193 人（3.9%）
全程观测 979 人（19.6%）；至少缺 1 次 80.4%；至少缺 3 次 31.0%；全缺 51 人（1.0%）
真实参数：beta = (50, 2, -2, 1)；alpha = (-2.0, 0.04, 0.6, 0.2)；gamma_true = 0.04

== 3. 给定 gamma 的估计：IPW vs 增广 IPW vs 填补形式 ==
gamma        IPW b3  增广 b3  填补 b3 时间效应D Newton迭代
0.000        0.8316     0.8183     0.8183    -1.2991      6
0.010        0.8571     0.8520     0.8520    -1.2226      6
0.020        0.8878     0.8870     0.8870    -1.1459      6
0.030        0.9227     0.9226     0.9226    -1.0694      6
0.040        0.9612     0.9582     0.9582    -0.9931      7
0.050        1.0026     0.9934     0.9934    -0.9169      7
0.060        1.0465     1.0283     1.0283    -0.8406      8
推荐的 phi 取值下式 (17.19) 与 (17.20) 的最大差：5.68e-14（应为 0）
增广估计（gamma=0.04）：b = (49.578, 2.543, -1.951, 0.958)
真实 beta = (50, 2, -2, 1)；处理主效应偏差 0.543（SE 0.458），时间×处理 -0.042（SE 0.122）
alpha 估计（gamma=0.04）：(-2.006, 0.039, 0.602, 0.211)，真值 (-2.0, 0.04, 0.6, 0.2)
alpha 估计（gamma=0，模型误设）：(-0.168, 0.025, -1.241, 0.308)
说明：gamma=0 时 alpha 收敛到「伪真值」，可见参考分析本身也依赖 gamma 的取值；
      处理主效应偏差 0.54、自助 SE 0.41，属于有限样本波动；时间×处理偏差 -0.04（SE 0.11）很小。

== 4. 敏感性曲线与区间 ==
SD(Y) = 14.95，故 1/SD(Y) = 0.0669：gamma 每增加 1/SD，缺席几率按 exp(gamma*SD)=exp(1)=2.72 倍变化

gamma    X=1 时间效应 X=0 时间效应 处理×时间 b3
-0.067     -1.759±0.109   -2.476±0.104    0.717±0.151
-0.040     -1.594±0.093   -2.313±0.088    0.719±0.128
-0.013     -1.401±0.087   -2.178±0.082    0.777±0.120
0.013      -1.197±0.086   -2.060±0.081    0.864±0.119
0.040      -0.992±0.090   -1.950±0.083    0.959±0.122
0.067      -0.787±0.101   -1.840±0.089    1.053±0.134

X=1 时间效应的不可知区间（gamma 在 [-0.067, 0.067]）：[-1.759, -0.787]
gamma=0（序贯可解释性）下的估计：-1.299，95% CI [-1.468, -1.130]
EURO 常数 c = 1.645（正态近似下为 1.645）
95% 逐点 EURO：[-1.939, -0.621]
参考（gamma=0）的 95% CI：[-1.468, -1.130]
结论（教学数据）：gamma 在 ±1/SD(Y) 内变动时，X=1 组的时间效应从 -1.76 滑到 -0.79，区间不含 0 —— 改善的证据稳健。

== 5. 个体自助法核对增广估计的标准误 ==
自助 B=100（个体重抽样），失败 0 次
参数                  点估计  夹心 SE  自助 SE
截距                     49.578      0.316      0.280
处理主效应             2.543      0.458      0.414
时间                     -1.951      0.083      0.067
处理×时间              0.958      0.122      0.107
说明：gamma=0.04 时增广估计对处理主效应仍略高于真值，这是本轮固定种子的
      有限样本波动；夹心 SE 与自助 SE 同量级说明方差公式实现正确。

== 6. 写入作图数据 ==
已写入 data/chapter-17-sensitivity.csv： 21 行
FIG gamma: -0.0670, -0.0603, -0.0536, -0.0469, -0.0402, -0.0335, -0.0268, -0.0201, -0.0134, -0.0067, 0.0000, 0.0067, 0.0134, 0.0201, 0.0268, 0.0335, 0.0402, 0.0469, 0.0536, 0.0603, 0.0670
FIG timeD: -1.7593, -1.7219, -1.6816, -1.6389, -1.5941, -1.5475, -1.4996, -1.4505, -1.4006, -1.3501, -1.2991, -1.2479, -1.1965, -1.1452, -1.0939, -1.0427, -0.9916, -0.9405, -0.8895, -0.8383, -0.7870
FIG se:    0.1091, 0.1032, 0.0986, 0.0952, 0.0926, 0.0907, 0.0891, 0.0880, 0.0872, 0.0866, 0.0863, 0.0861, 0.0862, 0.0866, 0.0872, 0.0882, 0.0895, 0.0914, 0.0938, 0.0969, 0.1009
FIG b3:    0.7170, 0.7111, 0.7096, 0.7125, 0.7193, 0.7295, 0.7429, 0.7589, 0.7770, 0.7970, 0.8183, 0.8407, 0.8638, 0.8874, 0.9112, 0.9351, 0.9589, 0.9825, 1.0060, 1.0294, 1.0526
FIG seb3:  0.1509, 0.1427, 0.1364, 0.1315, 0.1277, 0.1249, 0.1228, 0.1212, 0.1200, 0.1192, 0.1187, 0.1185, 0.1186, 0.1190, 0.1196, 0.1206, 0.1221, 0.1241, 0.1267, 0.1301, 0.1344
SCALARS lo=-1.7593 hi=-0.7870 se_l=0.1091 se_u=0.1009 c=1.6449 euro_lo=-1.9388 euro_hi=-0.6210 gmax=0.0670
```

### 结果解读

**第 1 节（式 17.3）**：五个 $\gamma$、四个 $x$ 的数值积分都精确等于 1，说明式 (17.3) 确实是密度。混合形式与直接形式、式 (17.4) 与式 (17.3) 的最大差都在 $10^{-17}$ 量级——它们是同一密度的不同写法，不是近似。$E(Y|X)$ 的数值积分与解析式 $x+p\gamma$ 逐位一致；线性偏差表说明：$\gamma=0$ 时完全线性，$|\gamma|=3$ 时在 $x\in[-3,3]$ 上的最大偏差也只有 0.263，而 $E(Y|X)-x$ 的最大值达 2.86。这就是原书「误设相对较轻」的量化依据。

**第 3 节（估计）**：在真值 $\gamma=0.04$ 处，$\widehat{\boldsymbol{\alpha}}$ 与真值很接近；$\beta$ 的时间×处理项 0.958（真值 1），处理主效应 2.543（真值 2，偏差 0.54，自助 SE 0.41，属于 1.3 倍标准误的有限样本波动）。在 $\gamma=0$ 处，$\widehat{\boldsymbol{\alpha}}$ 跑到伪真值，$\beta_3=0.818$，时间效应 −1.299，高估改善约 0.3。**这一点很重要**：$\gamma=0$ 不是「无假定」，它本身就是一个强假定；参考分析的 $\widehat{\boldsymbol{\alpha}}$ 也会随 $\gamma$ 改变。

**第 4 节（敏感性曲线）**：$\gamma$ 从 −0.067 到 +0.067，治疗 D 的时间效应从 −1.759 滑到 −0.787。负方向对应「QOL 好的人更可能缺席」，正方向对应「QOL 差的人更可能缺席」；正方向是临床上更合理的，它把改善从 −1.30 收回到约 −0.99。不可知区间 [−1.759, −0.787] 不含 0；95% 逐点 EURO [−1.939, −0.621] 也不含 0。所以「改善」这个定性结论对 $\gamma$ 稳健，但改善的**大小**可以从 1.76 变到 0.79，报告时必须把区间一起给出。

**第 5 节（自助法）**：夹心 SE 与自助 SE 同量级，说明 $\beta$ 方程的方差实现正确。注意夹心 SE 略大，因为它没有传播 $\widehat{\boldsymbol{\alpha}}$、$\widehat{\boldsymbol{\delta}}$ 的不确定性；原书的理论方差会同时考虑三者，这一点在本讲是简化，已如实标注。

**关于 $c=1.645$**：本教学数据的不可知区间宽度 $0.972$ 远大于标准误（约 0.10），所以式 (17.21) 的解几乎就是 1.645。若把 $\Gamma$ 缩小到不可知区间很窄的情形，$c$ 会向 1.96 移动；读者可以用练习 17.9 验证。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 17.1　式 (17.2) 的推导</div>
<p>从选择模型 (17.1) 出发，只用贝叶斯法则与「应答者中 $Y\mid X\sim N(X,1)$」，推导式 (17.2)。写清每一步用到的比值比公式，并说明为什么归一化常数是 $c(X)=e^{-\gamma X-\gamma^2/2}$。</p>
<details><summary>展开答案</summary>
<div><p>由 (17.1)，$P(R=0\mid X,Y)/P(R=1\mid X,Y)=e^{\alpha_0+\alpha_1X+\gamma Y}$。贝叶斯法则给出</p>
<p>$$\frac{f(Y\mid R=0,X)}{f(Y\mid R=1,X)}=\frac{P(R=0\mid X,Y)}{P(R=1\mid X,Y)}\cdot\frac{P(R=1\mid X)}{P(R=0\mid X)}=e^{\alpha_0+\alpha_1X+\gamma Y}\cdot\frac{1-\operatorname{expit}(X)}{\operatorname{expit}(X)}.$$</p>
<p>把与 $Y$ 无关的部分记为 $c'(X)$，则 $f(Y\mid R=0,X)=f(Y\mid R=1,X)e^{\gamma Y}c'(X)$。用 $\int f(Y\mid R=0,X)dY=1$ 与 $f(Y\mid R=1,X)=\varphi(y-X)$：</p>
<p>$$1=c'(X)\int\varphi(y-X)e^{\gamma y}dy=c'(X)e^{\gamma X+\gamma^2/2},$$</p>
<p>所以 $c'(X)=e^{-\gamma X-\gamma^2/2}$，即式 (17.2)。关键点：归一化常数来自正态分布的矩母函数 $E[e^{\gamma Y}]=e^{\gamma X+\gamma^2/2}$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.2　式 (17.3) 是两成分混合</div>
<p>证明式 (17.3) 可以写成 $(1-p)N(x,1)+pN(x+\gamma,1)$，其中 $p=\operatorname{expit}(x)$。由此写出 $E(Y\mid X=x)$ 与 $\operatorname{Var}(Y\mid X=x)$，并说明为什么只有 $\gamma=0$ 时 $E(Y\mid X)$ 是线性的。</p>
<details><summary>展开答案</summary>
<div><p>式 (17.3) 中 $f(Y=y\mid R=1,X=x)=\varphi(y-x)$。把它乘进方括号：</p>
<p>$$f(y\mid x)=(1-p)\varphi(y-x)+p\,\varphi(y-x)e^{\gamma(y-x)-\gamma^2/2}.$$</p>
<p>第二项里 $\varphi(y-x)e^{\gamma(y-x)-\gamma^2/2}=\varphi(y-x-\gamma)$（配方：$-(y-x)^2/2+\gamma(y-x)-\gamma^2/2=-(y-x-\gamma)^2/2$）。所以是第一项权重 $1-p$、第二项权重 $p$ 的混合。混合分布的均值是加权平均：$E=(1-p)x+p(x+\gamma)=x+p\gamma$。方差用全方差公式：$\operatorname{Var}=E[\text{组内方差}]+\operatorname{Var}[\text{组均值}]=1+p(1-p)\gamma^2$。$E(Y\mid X)=x+\gamma\operatorname{expit}(x)$ 只在 $\gamma=0$ 时等于 $x$（线性）；否则多出一个 S 形项，对 $x$ 非线性。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.3　非参数识别的两个条件</div>
<p>用自己的话解释「非参数识别」的两个条件。为什么「足以识别目标参数」还不够？为什么「不对观测数据施加可检验限制」也很重要？各举一个反面例子。</p>
<details><summary>展开答案</summary>
<div><p><strong>条件一（足够）</strong>：给定观测数据的真实分布与缺失假定，目标参数能被唯一算出。若不够，估计程序会从建模假定或先验里「借」信息，结果对模型选择极度敏感——示例 1 里能否推断 $\gamma=0$ 取决于「$Y\mid X$ 正态」这一无法验证的假定。</p><p><strong>条件二（不施加可检验限制）</strong>：这些假定只谈缺失部分，不谈观测数据分布。若施加了可检验限制（如式 17.12–17.14），观测数据就可能否定某些参数值，于是「缺失假定」变成了「可被数据检验的模型假定」，敏感性的含义被污染——被拒绝的可能只是参数化形式，而不是那个缺失机制本身。</p><p>反面例子：示例 1 的选择模型在 $\gamma\neq0$ 时对观测数据施加了「非正态」这一可检验限制（它再现不了正态观测分布），所以只在 $\gamma=0$ 处是纯缺失假定；示例 2 的模型 (17.5) 则对每个 $\gamma$ 都与观测数据完全相容。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.4　序贯可解释性不是 MAR</div>
<p>序贯可解释性（$\gamma=0$）与 MAR 看起来很像。说明两者的区别，并构造一个「满足序贯可解释性但不满足 MAR」的简单例子（两个时间点即可）。</p>
<details><summary>展开答案</summary>
<div><p>MAR 说的是：给定**全部观测到的协变量与既往结局**，缺失与当前结局无关——它同时约束了缺失对**未来**结局的依赖。序贯可解释性只约束「在当前时刻、给定既往观测历史，当前缺失与当前结局无关」，它不限制 $R_t$ 与**未来** $Y_{t+1}$ 的关系。</p><p>两时间点例子：设 $Y_2$ 只在 $R_1=1$ 时被观测（单调缺失），并设 $P(R_1=0\mid Y_1,Y_2)=\operatorname{expit}(h(Y_1))$——$R_1$ 只依赖 $Y_1$，与 $Y_2$ 无关，序贯可解释性成立。但若 $P(R_2=0\mid R_1=1,Y_1,Y_2)=\operatorname{expit}(h'(Y_1,Y_2))$ 依赖 $Y_2$，那么在 $R_1=1$ 层里，第二次缺失与 $Y_2$ 相关，MAR（对 $R_2$ 的条件）不成立。所以序贯可解释性允许「第二次缺失看第二次的结局」，这正是它被称为非随机缺失分析的原因。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.5　$\exp(\gamma)$ 的含义</div>
<p>用式 (17.16) 解释 $\gamma=0.04$ 意味着什么。若 $Y$ 的单位是 QOL 分数（0–100），$\gamma=0.04$ 时「$Y$ 增加 10 分」对应缺席的比值比变化多少？把这个量换算成「每增加 1 个 SD（$\operatorname{SD}(Y)=15$）」。与 $1/\operatorname{SD}(Y)$ 的上限比较。</p>
<details><summary>展开答案</summary>
<div><p>式 (17.16)：$\exp(\gamma)$ 是 $Y$ 每增加 1 个单位时，缺席比值比的变化倍数。$\gamma=0.04$ 意味着每多 1 分，缺席 odds 变成 $e^{0.04}\approx1.041$ 倍。</p><p>$Y$ 增加 10 分：$e^{0.04\times10}=e^{0.4}\approx1.49$，即缺席 odds 上升约 49%。每增加 1 SD（15 分）：$e^{0.04\times15}=e^{0.6}\approx1.82$。</p><p>上限 $1/\operatorname{SD}(Y)=1/15=0.067$ 对应每 SD $e^{1}=2.72$ 倍。所以 $\gamma=0.04$ 大约是上限的 60%，属于「中等强度」的信息性缺失。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.6　两个估计方程的恒等</div>
<p>取 $\mathbf{d}_t^h=\mathbf{d}_t^m=(1,X,t,Xt)'$、$\phi_t^h=m_t(\overline{O}_{t-1};\widehat{\boldsymbol{\delta}})-g_t(X;\boldsymbol{\beta})$、$\phi_t^m=\exp\{h_t(\overline{O}_{t-1};\widehat{\boldsymbol{\alpha}})\}$，证明式 (17.19) 与 (17.20) 相同。指出恒等式中哪一步用了 $\exp(q_t)\exp(h_t)=w_{it}-1$。</p>
<details><summary>展开答案</summary>
<div><p>式 (17.19) 的单个观测贡献（记 $g=g_t(X_i;\boldsymbol{\beta})$，$m=m_t(\overline{O}_{i,t-1};\widehat{\boldsymbol{\delta}})$，$w=1+\exp(h+q)$）：</p><p>$$\mathbf{d}\{R(Y-g)w+(1-Rw)(m-g)\}=\mathbf{d}\{RYw+(1-Rw)m-g\}.$$</p><p>展开过程：$RYw-Rgw+m-g-Rwm+Rwg=RYw+(1-Rw)m-g$。</p><p>式 (17.20) 的贡献：$\mathbf{d}\{RY+(1-R)m-g+R\exp(q)(Y-m)\exp(h)\}$。用 $\exp(q)\exp(h)=w-1$：第三项 $=R(Y-m)(w-1)$。于是</p><p>$$RY+(1-R)m-g+R(Y-m)(w-1)=RYw+(1-Rw)m-g.$$</p><p>两式完全相同。恒等不要求任何一个模型正确；它是代数恒等，所以可以在数据上逐位验证（本讲 R 输出的 5.68e-14 就是这个验证）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.7　EURO 常数 $c$ 的两种极限</div>
<p>设不可知区间为 $[\beta_l,\beta_u]$，两端标准误都是 $\operatorname{se}$。说明当 $\beta_u-\beta_l\to0$ 时 $c\to1.96$，当 $\beta_u-\beta_l\gg\operatorname{se}$ 时 $c\to1.645$。用本讲教学数据的数值（宽度 0.972、se 约 0.10）验证 $c=1.645$ 是合理的。</p>
<details><summary>展开答案</summary>
<div><p>式 (17.21) 中两项分别是 $\Phi(c)-\Phi(-c-d/\operatorname{se}_u)$ 与 $\Phi(c+d/\operatorname{se}_l)-\Phi(-c)$，其中 $d=\beta_u-\beta_l$。</p><p><strong>窄区间</strong>：$d\to0$，两项都趋于 $2\Phi(c)-1$，令其等于 0.95 得 $c=1.95996\approx1.96$。直觉：两个端点重合时，EURO 退化为普通 95% CI。</p><p><strong>宽区间</strong>：$d/\operatorname{se}\to\infty$，第一项趋于 $\Phi(c)-0$，第二项趋于 $1-\Phi(-c)=\Phi(c)$，最小值为 $\Phi(c)$；令 $\Phi(c)=0.95$ 得 $c=1.6449$。直觉：两个端点相距很远，不可能同时被「最坏情形」覆盖，只能各取单侧。</p><p>本讲数据 $d=0.972$，$\operatorname{se}\approx0.10$，$d/\operatorname{se}\approx9.7\gg1$，所以 $c=1.645$ 是合理的中间值；脚本用 `uniroot` 解出的 $c=1.6449$ 与它一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.8　不可合并性的实际后果</div>
<p>比值比敏感性参数不可合并。假设你在缺失模型里加入一个与结局无关的局外协变量 $Z$。直觉上这应该让 $\gamma$ 变小（缺失对结局的依赖被 $Z$ 解释了）。说明为什么这个直觉不保证成立，以及标准化敏感性参数怎样缓解问题。</p>
<details><summary>展开答案</summary>
<div><p>不可合并性指：条件比值比在调整前后不一致，即使调整变量与结局无关。加入 $Z$ 后，$P(R=0\mid Y,Z,X)$ 里的 $\gamma$ 度量的是**给定 $Z$** 的比值比；由于 logistic 模型不是可合并的，把 $Z$ 边缘化掉得到的边际比值比不等于原来的 $\gamma$，方向和大小的变化取决于 $Z$ 与 $R$、$Y$ 的联合分布。所以「加协变量必定减弱依赖」没有保证。</p><p>标准化敏感性参数把 $P(R_t=0\mid Y_t=y,\overline{O}_{t-1})$ 换成对样本平均的 $\frac1n\sum_i\operatorname{expit}\{h_t(\overline{O}_{i,t-1};\widehat{\boldsymbol{\alpha}})+\gamma y\}$，即「总体标准化后」的缺失概率。它在不同的协变量集下含义一致，便于跨研究比较和设定合理范围。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.9　$c$ 与 $\Gamma$ 的联动（计算）</div>
<p>把本讲教学数据的 $\Gamma$ 从 $[-0.067,0.067]$ 缩小到 $[-0.01,0.01]$。查 R 输出中 $\gamma=\pm0.0134$ 附近的估计与 SE，估算新的不可知区间与 $c$，并说明 EURO 为什么反而可能更窄。</p>
<details><summary>展开答案</summary>
<div><p>$\gamma=\pm0.0134$ 时估计约 $-1.4006$ 与 $-1.1965$，SE 约 0.087。所以不可知区间宽度约 $0.204$，$\operatorname{se}\approx0.087$，$d/\operatorname{se}\approx2.3$。代入式 (17.21) 数值求解，$c$ 会落在 1.645 与 1.96 之间（约 1.75）。</p><p>新 EURO $\approx[-1.4006-1.75\times0.087,\ -1.1965+1.75\times0.087]\approx[-1.553,-1.044]$，宽度约 0.51，比原来的 [−1.939,−0.621]（宽 1.32）窄得多。原因是：$\Gamma$ 变窄使不可知区间变窄（少了一部分「缺失机制不确定性」），同时 $c$ 向 1.96 靠拢（多了一点「抽样不确定性」）；前者通常主导，所以 EURO 变窄。这说明 EURO 的宽度同时反映两类不确定性，不能只看 $c$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.10　反例：什么时候敏感性分析会误导</div>
<p>构造一个情形，使「敏感性分析显示结论稳健」反而掩盖了真实问题。提示：考虑 $\Gamma$ 选错、$\gamma$ 的含义不可合并、或者参考假定本身就错了。</p>
<details><summary>展开答案</summary>
<p>至少有三条路径：</p><p>（1）**$\Gamma$ 太窄**：若真实机制对应的 $\gamma$ 远在所选范围之外（例如真实 $\gamma=0.3$ 而分析只跑了 $[-0.067,0.067]$），敏感性图当然「稳健」，但稳健的是错误的区间。所以 $\Gamma$ 必须先由学科知识设定，不能由数据「调」到好看为止。</p><p>（2）**$\gamma$ 的含义随协变量集漂移**（不可合并性）：在一个协变量集下「$\gamma$ 很小」不代表在另一个集合下也小；如果参照分析与敏感性分析用了不同的协变量集，比较就失效。</p><p>（3）**参考假定错了但方向一致**：若 $\gamma=0$ 与所有备选 $\gamma$ 都给出同一个方向的结论，而真实机制根本不在这个模型族里（例如缺失依赖未观测的时依混杂），那么「族内稳健」不能外推成「对一切机制稳健」。这正是本章反复强调「$\Gamma$ 要包含所有学科上合理的机制」的原因。</p></details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 半参数 | semi-parametric | 对目标参数设有限维模型，对冗余部分（如 $h_t$、$f(Y\mid R=1,X)$）不作参数假定 |
| 敏感性参数 | sensitivity parameter | 索引一族缺失假定的标量或向量，如本章的 $\gamma$ |
| 非参数识别 | non-parametric identification | 缺失假定足以识别目标参数，且不对观测数据施加可检验限制 |
| 可检验限制 | testable restriction | 能被观测数据否定的模型限制 |
| 维数灾难 | curse of dimensionality | 非参数估计所需样本量随维数指数增长 |
| 模式混合模型 | pattern-mixture model | 按缺失模式分别建模的分解 |
| 选择模型 | selection model | 对缺失机制建模的分解 |
| 序贯可解释性 | sequential explainability | 给定观测历史，当前缺失与当前结局无关；$\gamma=0$ |
| 非单调缺失 | non-monotone missingness | 缺失后仍可能重新观测，缺失模式不呈阶梯状 |
| 逆概率加权 | inverse probability weighting (IPW) | 用 $1/P(R=1\mid\cdot)$ 加权应答者 |
| 增广 IPW | augmented IPW | 在 IPW 方程中加入零均值项以提高精度 |
| 双重稳健 | doubly robust | 两个工作模型有一个正确即相合 |
| 倾斜函数 | tilt function | $\exp\{q_t(Y_t,\cdot;\gamma)\}$，连接应答者与无应答者的结局分布 |
| 估计方程 | estimating equation | 令样本矩为零求解参数的方程 |
| 夹心方差 | sandwich variance | $A^{-1}BA^{-1}$ 形式的稳健方差 |
| 不可知区间 | ignorance interval | 只反映数据不完备、不含抽样不确定性的区间 |
| 逐点不确定区域 | pointwise uncertainty region | 对 $\Gamma$ 内每个 $\gamma$ 一致覆盖的置信区域 |
| 逐点估计不确定区域 | Pointwise Estimated Uncertainty RegiOn (EURO) | 用 $\widehat\beta_l-c\,\mathrm{se}$ 与 $\widehat\beta_u+c\,\mathrm{se}$ 构造的区间 |
| 识别集 | identified set | Romano–Shaikh 对不可知区间的称呼 |
| 不可合并性 | non-collapsibility | 条件比值比在调整前后不一致，即使调整变量与结局无关 |
| 标准化敏感性参数 | standardized sensitivity parameter | 对样本平均后的缺失概率定义的敏感性参数 |
| 试验轮盘 | trial roulette | 提炼专家先验分布的工具 |
| 后验不确定区域 | posterior uncertainty region | 以 $\gamma$ 的先验分布加权的不确定区域 |
| 局外协变量 | extraneous covariate | 与结局无关、但可能影响缺失的协变量 |
| 条件均值填补 | conditional mean imputation | 用 $E(Y\mid R=0,\cdot)$ 的预测值填补 |

## 易错点

- **把 $\gamma=0$ 当作「无假定」**。$\gamma=0$ 是一个具体的缺失假定（序贯可解释性或 MAR），它本身可能错；而且参考分析里的 $\widehat{\boldsymbol{\alpha}}$、$\widehat{\boldsymbol{\delta}}$ 都会随 $\gamma$ 改变。R 输出第 3 节里 $\gamma=0$ 的 $\widehat{\boldsymbol{\alpha}}=(-0.168,0.025,-1.241,0.308)$ 与真值相差很远，就是证据。
- **把「模型拟合更好」当作「缺失假定更可信」**。示例 1 里 $\gamma=0$ 的模型拟合最好，但那只是因为模型只在 $\gamma=0$ 处正确设定，不是因为 MAR 真的成立。观测数据无法检验 MAR。
- **混淆「参数模型被拒绝」与「缺失机制不可信」**。式 (17.12)–(17.14) 被数据拒绝，可能只是线性 logit 形式不对，不是「那个 $\gamma$ 对应的机制不合理」。这就是为什么半参数方法尽量少施加建模假定。
- **把序贯可解释性当成 MAR 的特例**。它不被 MAR 蕴含，基于它的分析必须标为非随机缺失分析。
- **把式 (17.19) 与 (17.20) 当成两个不同的估计量**。在推荐 $\phi$ 下它们恒等；差别只在「从哪个模型出发理解它」，以及在模型误设时哪个视角给出相合性。
- **把 EURO 当成「更宽的置信区间」**。EURO 的宽度是两个来源的和：不可知区间（缺失机制不确定性）加上 $c\times\operatorname{se}$（抽样不确定性）。$\Gamma$ 变窄时 EURO 可能变窄，尽管 $c$ 变大。
- **用 1.645 硬套所有情形**。$c$ 在 1.645 与 1.96 之间；不可知区间很窄时要解式 (17.21)，否则会低估覆盖率。
- **把 $1/\operatorname{SD}(Y)$ 当成唯一合理的 $\gamma$ 范围**。这只是原书为 IBCSG 选的一个示例范围；不同结局、不同量纲要重新换算（$\exp(\gamma\cdot 1\text{ SD})$ 才是可比的比值比）。
- **忽略 $\gamma$ 的符号**。本章 $P(R=0)$ 的模型下，$\gamma>0$ 表示「结局差（QOL 高）→ 更可能缺失」；若把 $R$ 的定义反过来，符号也反过来。R 脚本第一版就因为 $P(R=1)$ 与 $P(R=0)$ 的约定搞混而把缺失率推到 69%。
- **把方差算成 $\operatorname{se}(\beta_2)+\operatorname{se}(\beta_3)$**。组合参数 $\beta_2+\beta_3$ 的方差是 $V_{22}+V_{33}+2V_{23}$，漏掉协方差项会严重错估。本讲 R 脚本第一版就是这样，修正后时间效应的 SE 从 0.23 降到约 0.09。
- **把 $\psi_t^h$ 的选择当成「随便选」**。它对 $\boldsymbol{\alpha}$ 的相合性无所谓，但影响效率；对 $\boldsymbol{\beta}$ 的估计方程，$\phi_t^h$ 的选择直接决定式 (17.19) 与 (17.20) 是否恒等，从而决定双重稳健性。
- **只看点估计不看区间**。$\gamma$ 从 −0.067 到 0.067，时间效应从 −1.76 变到 −0.79；点估计差一倍以上，但两个极端都不含 0。报告要同时给点估计、不可知区间和 EURO。
- **拿教学数据的数字当 IBCSG 的结果**。本讲的 $N=5000$、$T=6$、缺失率 31% 都是教学构造；与 IBCSG 的 463 人、80.5% 缺失不可比。
- **忘记非单调缺失下 MAR 的复杂性**。式 (17.9)–(17.11) 需要额外的可检验假定；最一般的 MAR 对非单调数据几乎是「不可参数化」的。

## 原书问题记录

> 下面按本讲实际核对时发现的顺序记录。有的可能是排版/翻译问题，有的是表述会误导读者；本讲在正文或脚注里都做了提示。

1. **译本页眉用 PDF 物理页**：译本 chapter30.html 顶部写「原书第 404–429 页」，但第 17 章在印刷页是 379–404，PDF 物理页 404–429。本讲正文引用一律用印刷页。全书多数章都有同样的问题，本讲再次确认。
2. **式 (17.18) 的 $\boldsymbol{\alpha}$ 下标平移**：原书正文写 $\boldsymbol{\alpha}=(\alpha_1,\dots,\alpha_5)'$，但模型 (17.18) 写的是 $\alpha_0+\alpha_1t+\alpha_2R_{t-1}+\alpha_3R_{t-1}Y_{t-1}+\alpha_4X$，只有五个参数 $\alpha_0,\dots,\alpha_4$。估计方程的设计向量是 $(1,t,R_{t-1},R_{t-1}Y_{t-1},X)'$，所以正确写法是 $\boldsymbol{\alpha}=(\alpha_0,\dots,\alpha_4)'$。
3. **式 (17.19) 第三行「同形式的零均值贡献」表述含糊**：原书说「与先前用于估计 $\alpha$ 的估计函数形式相同」，但式 (17.19) 里的括号是 $\{1-R_{it}/\pi_{it}\}$ 而估计 $\alpha$ 的方程也是同一形式；差别在于 $\psi$ 与 $\phi$ 的维数分别是 $\dim(\alpha)$ 与 $\dim(\beta)$。本讲补了一句「维数与 $\boldsymbol{\beta}$ 相同」。
4. **英文原文的 responders/non-responders 笔误**：PDF 第 417 页写「which uses the observed outcome for non-responders and a predicted outcome for non-responders」，两个都是 non-responders，显然是笔误；正确含义是「对应答者用观测结局、对无应答者用预测结局」。译本已按正确含义翻译，读者若只读英文原文会被绕住。
5. **表 17.1 的标题是「TABLE 17.1」而正文引用「Table 1」**：原书 17.3.4 节正文写「Table 1 shows the results」，实际表号是 17.1。这是全书常见的表号简写，但会让读者找不到表。
6. **「时间效应 D」的符号方向**：表 17.1 里治疗 D 的时间效应是 −3.7，正文说「生活质量随时间有显著改善」。由于 QOL 是 0（最好）到 100（最差），**负值表示改善**。这一点原书没有在每个表里重复说明，读表时容易把「负」误读为「变差」。本讲在案例部分明确写出。
7. **图 17.4–17.6 的面板数**：原书图 17.4 是四面板，分别对应四个参数（D 的时间效应、A−D、B−D、C−D）；图 17.5 与 17.6 也是四面板，但每个面板对应 $\gamma_1$ 或 $\gamma_2$ 的一个维度。原书图注只说「parameter estimates (solid line) and 95% confidence intervals (dashed lines)」，没有说明每个面板是哪个参数，读者需要从正文和表 17.2 的行名反推。本讲在描述时补了这一点。
8. **17.3.6 节说「EURO 并不比 95% CI 宽多少」，但表 17.2 里 A−D 的 CI 是 [−1.3, 4.3]、EURO 是 [−1.4, 4.3]**：EURO 的下界更宽、上界几乎相同，这可能是 $c\times\operatorname{se}$ 的非对称性；原书没有解释为什么上界不变。本讲不猜测，只如实转录。
9. **17.3.6 节「0.81 至 5.7」的方向**：原文说「reductions in quality-of-life between 0.81 and 5.7」，即「QOL 降低 0.81 到 5.7」。由于 QOL 高是差，改善就是 QOL 降低；表述本身没错，但中文读者容易把「降低 QOL」误读为「变差」。本讲保留原意并加注。
10. **17.3.7 节的 $\gamma\in[-1/25,1/25]$ 与 17.3.5 的 $1/\operatorname{SD}(Y)$ 不一致**：若 $\operatorname{SD}(Y)\approx25$ 则一致，但原书没写 IBCSG 的 $\operatorname{SD}(Y)$ 具体值。本讲在正文里说明「$1/25$ 与 $1/\operatorname{SD}(Y)$ 的量级一致，说明作者取的 $\operatorname{SD}(Y)\approx25$」，这是推断，不是原书的显式陈述。
11. **17.4 节「see Chapter 17」的交叉引用错位**：原书 17.4 节写「this is not different for parametric sensitivity analyses (see Chapter 17)」，但参数化敏感性分析是第 16 章，第 17 章就是本章。这是交叉引用错位（应为 Chapter 16）。译本照译。
12. **17.4 节「Rotnitzky et al. (2009)」引用**：参考文献里 Rotnitzky, Bergesio, and Farall (2009) 是「quality-of-life adjusted failure time data」，但正文说「Rotnitzky et al. (2009) 把结果推广到结局为事件时间、且缺失或删失有多种成因的情形」，这与参考文献的标题不完全吻合。可能是笔误，也可能是另一篇。本讲按原文转录，不强行解释。
13. **Tan (2007) 与 Tan (2008) 的年份不一致**：正文引用「Tan, 2007」，参考文献列的是「Tan, Z. (2008). Understanding OR, PS, and DR. Statistical Science 22, 560–568」。卷号 22 对应 2007 年，年份 2008 与卷号矛盾。本讲保留原书引用形式（Tan, 2007），并在此记录。
14. **Lin, Scharfstein, and Rosenheck (2003) 的卷号**：参考文献写「Journal of the Royal Statistical Society, Series B 66, 791–813」，但 2003 年的 JRSS-B 卷号应是 65；卷号 66 对应 2004 年。可能是出版年份与卷号的错配。本讲按原文引用。
## 复习清单

- [ ] 我能用一句话说出「非参数识别」的两个条件，并各举一个反面例子。
- [ ] 我能从式 (17.1) 推出式 (17.2)，并写出归一化常数的来源。
- [ ] 我能证明式 (17.3) 等于 $(1-p)N(x,1)+pN(x+\gamma,1)$，并写出 $E(Y\mid X)$ 与 $\operatorname{Var}(Y\mid X)$。
- [ ] 我能解释为什么「$\gamma=0$ 时模型拟合最好」不能当作 MAR 成立的证据。
- [ ] 我能写出式 (17.4)，并说明它与式 (17.3) 是同一个密度的不同写法。
- [ ] 我能复述式 (17.5)–(17.7) 的等价性，并说明为什么它对每个 $\gamma$ 都是非参数已识别的。
- [ ] 我能解释示例 3 中「线性限制在 $\gamma\neq0$ 时可能被推翻」是什么意思，以及为什么这不算「数据否定 $\gamma$」。
- [ ] 我能说出 IBCSG 试验 VI 的四个缺失比例，并说明非单调缺失的含义。
- [ ] 我能写出非单调缺失下 MAR 的三个条件独立性表述，并说明为什么把它们参数化会不自洽。
- [ ] 我能写出序贯可解释性的定义，并说明它为什么不是 MAR 的特例。
- [ ] 我能写出模型 (17.15) 与式 (17.16)，并解释 $\exp(\gamma)$ 的比值比含义。
- [ ] 我能写出 $\boldsymbol{\alpha}$ 的估计方程，并说明它为什么对任意 $\psi_t^h$ 都相合。
- [ ] 我能写出式 (17.19) 与 (17.20)，并说明两者在推荐 $\phi$ 下恒等。
- [ ] 我能解释双重稳健性的两个「只要」。
- [ ] 我能区分不可知区间、逐点不确定区域（EURO）与普通置信区间。
- [ ] 我能写出式 (17.21)，并说明 $c$ 在什么极限下取 1.645、什么极限下取 1.96。
- [ ] 我能解释 $\gamma$ 范围为什么用 $1/\operatorname{SD}(Y)$，以及它对应的「每 SD 2.72 倍」。
- [ ] 我能说明向量敏感性参数下「固定一个、变动另一个」的作图策略。
- [ ] 我能解释比值比敏感性参数的不可合并性，以及标准化参数怎样缓解它。
- [ ] 我能在自己的数据上判断：参考假定是什么、$\Gamma$ 由谁设定、EURO 怎样报告。
- [ ] 我知道本章的数值里哪些是原书转录、哪些是本讲 R 复算、哪些是教学构造。

> **下一讲**：[第 18 章　贝叶斯视角：评估对未观测数据假定的敏感性](18-sensitivity-bayesian.html) —— 第 16 章从似然、第 17 章从半参数角度做敏感性分析；下一讲转向贝叶斯视角，用先验分布直接表达对未观测数据的假定，并用后验与先验的对比量化「数据把信念挪动了多少」。
