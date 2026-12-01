# 第 8 章　样本量

> 第 7 章问「同时做很多检验时，怎样控制错误」，第 8 章问「一个试验到底需要多少人才够」。表面上看，这一章是公式表；真正的主线是：**先确定研究目标（相等、非劣效、优效、等效）、研究设计与主要终点，再谈样本量。** 同一个药、同一个终点，换个假设或换个终点定义，样本量可能差一个数量级。
>
> 本章印刷 195–218 / PDF 218–241，译本 `chapter15.html`。原书本章有 **Figure 8.1**（非劣效/优效/等效的关系）和 **Table 8.1**（不同终点与假设下的样本量公式）。本讲重画 Figure 8.1，并另做 2 幅教学图；三幅都标为「重绘/教学构造」，不是原书图片的复制。原书没有随书程序；`code/chapter-08.R` 是教学实现，不是原书代码/SAS 输出。

**建议分三遍读**：第一遍读 8.1–8.2（四种样本量思路、七个输入、四个假设、表 8.1）；第二遍读 8.3–8.6（派生终点、自适应设计、方案修正、多区域试验）；第三遍读 8.7–8.8（当前问题与结语）。表 8.1 的 12 个公式不要死记；先抓住「相等性用 $z_{\alpha/2}$，非劣效/优效用 $z_\alpha$，等效性用 $z_{\beta/2}$」这条线，再按终点类型替换方差与效应量。

**图号提醒**：本讲图 8.1 是原书 Figure 8.1 的重新绘制；图 8.2、图 8.3 是教学构造。表 8.1 按连续型、二分类、事件发生时间拆成三张读表，内容逐格对应原表。

**公式编号说明**：书中未编号的敏感度指数式与本讲重建的 (8.12) 分别标为 **(8.5a)**、**(8.12′)**；两阶段 $\alpha$ 消耗式标为 **(8.30a)**，以免与 8.6 的多区域准则 (8.30) 混淆。这些是本讲编号，不是原书编号。

## 学习目标

学完这一讲，你应该能：

1. 说出样本量确定的四种思路（精密度、效能、再现性、概率陈述）和四个类别（估计、重新估计、论证、调整）；
2. 列出进行样本量计算所需的七类信息；
3. 写出相等性、非劣效性、优效性、等效性的原假设与备择假设，并说清各自的临床含义；
4. 从单样本情形推出式 (8.3)，并解释 $\theta=\varepsilon/\sigma$ 的作用；
5. 复述表 8.1 的 12 个连续型/二分类/事件发生时间公式，说明 $k$、$n_1=kn_2$、总样本量 $N$ 的关系；
6. 回答书中三个问题：双侧改单侧、2:1 分配、依效应量论证样本量；
7. 在对数正态模型下写出绝对差 $X$、相对差 $Y$、应答率 $r_A,r_R$ 的分布与六个假设 (8.4)–(8.9)；
8. 写出并核对 (8.10)–(8.12)，指出印刷式中的下标/符号问题；
9. 写出 (8.13)–(8.22) 的检验、效能与样本量公式，并说明绝对变化与相对变化的差别；
10. 描述多阶段自适应设计的全局假设、停止边界、继续概率与 $\alpha$ 消耗关系 (8.23)–(8.29)；
11. 复算两阶段示例，并解释 $\alpha_2=0.0506$ 与单侧/双侧 $\alpha$ 的关系；
12. 写出目标人群偏移的敏感度指数 $\Delta$，说明方案修正下的样本量调整 (8.5 与 8.7.3)；
13. 写出多区域试验的一致性准则 (8.30)–(8.32)，并复算 $N_J/N=0.224$；
14. 说明样本量的不稳定性（均值/中位数偏倚）以及 90% CI 方法与 TOST 效能的不同；
15. 对一份样本量方案做基本审查：假设、终点、设计、分配比、$\alpha$/power、调整与敏感性分析是否自洽。

## 先修检查

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 假设检验、I/II 类错误 | 第 03 讲 | $\alpha$ 控制 I 类错误，$\beta$ 控制 II 类错误，power $=1-\beta$ |
| 非劣效/等效性 | 第 05 讲 | 非劣效是「不差于边界」，等效是「差异落在 $\pm\delta$ 内」 |
| 两样本 z/t 检验 | 第 03、04 讲 | 均值差的标准误、合并方差、自由度 |
| 生存分析基础 | 第 02、03 讲 | 风险率 $\lambda$、事件发生时间、对数秩检验 |
| 多重性 | 第 07 讲 | 多个宣称需要控制 FWER；样本量按每个宣称分别计算 |
| 对数正态分布 | 基础概率 | 若 $\log W\sim N(\mu,\sigma^2)$，则 $W$ 为对数正态 |
| 正态分位数 | 基础概率 | $z_u$ 是标准正态的上 $u$ 分位数；$z_{.975}=1.96$，$z_{.8}=0.842$ |
| 置信区间 | 第 03 讲 | 双侧 $1-\alpha$ CI 与 $\alpha$ 水平检验对偶 |

**术语约定**：$\alpha$ 为 I 类错误率；$\beta$ 为 II 类错误率；power $=1-\beta$；$k=n_1/n_2$ 为分配比（书中有时用 $\rho$ 表示 $n_R/n_T$）；$N$ 为总样本量。**注意全书 $\rho$ 至少有两种用法**：样本量分配比（8.3）、多区域一致性比例（8.6）。读公式前先看上下文。

## 8.1 引言：样本量不是一个数，而是一组假设的结论

（印刷 195–196 / PDF 218–219）

FDA 要求至少两项充分且良好对照的研究，作为药物有效性/安全性的实质性证据。书中把「实质性证据」拆成三条：对目标人群有代表性；对试验治疗的评价准确可靠；**样本量足够达到预指定显著性水平下的期望效能**。「足够」通常解释为「达到期望效能所需的最小样本量」，不是「越多越好」。

样本量计算有四种思路：

| 思路 | 控制什么 | 典型用途 |
|---|---|---|
| 精密度分析（precision analysis） | 控制 I 类错误率与估计的最大误差 | CI 宽度、估计精度 |
| 效能分析（power analysis） | 控制 II 类错误；在差异真实存在时以期望概率检出 | 大多数确证性试验 |
| 再现性分析（reproducibility analysis） | 同时控制治疗效应（维持效应）与变异性 | 效应/变异都不确定时 |
| 概率陈述（probability statement） | 保证观察到某事件的概率低于（或高于）预设值 | 罕见病、极低发生率、概率监测 |

书中进一步把实际工作分为四类：

1. **样本量估计/确定**：保证所选 $n$ 带来期望效能等益处；
2. **样本量重新估计**：常在期中分析时进行；
3. **样本量论证**：在所选 $n$ 下给出保证度（assurance）；
4. **样本量调整**：方案修正、目标人群偏移后，确保当前 $n$ 仍能达到目标。

这四类不是同义词。**估计**是计划阶段的一次计算；**重新估计**是用期中数据修改计划；**论证**回答「这个 $n$ 有多可靠」；**调整**回答「环境变了，$n$ 要不要改、怎么改」。监管提交中混用这四个词，常导致「样本量已经定了，为什么还在改」的误解。

进行样本量计算需要七类信息：

1. 研究目标（相等、非劣效/等效、优效）；
2. 研究设计（平行、交叉、成组序贯、自适应等）；
3. 主要终点的性质（连续、离散、事件发生时间）；
4. 所寻求的临床有意义差异（非劣效界值、等效/相似性限度）；
5. 显著性水平（1%、5% 等）；
6. 期望效能（80%、90% 等）；
7. 其他：分层、1:1 或 2:1 分配、对数变换等。

**教学评注**：这七项中，第 1、3、4 项决定公式的形状；第 5、6 项只是把分位数换掉；第 7 项决定方差与分配。很多人一上来就问「样本量公式是什么」，却还没确定「要证明什么」。公式选错，通常不是数学错误，而是研究目标没定义清楚。

## 8.2 传统样本量计算：四个假设与表 8.1

（印刷 196–200 / PDF 219–223）

### 8.2.1 四个假设的临床含义

- **相等性（equality）**：证明受试药与对照（常为安慰剂）**存在差异**。原假设是「无差异」，备择是「有差异」。这是最常见的优效性试验框架，但严格说它只证明「不是零」，不证明「优于多少」。
- **非劣效性（non-inferiority）**：证明受试药**不劣于**标准治疗/阳性对照。适用于受试药毒性更低、给药更方便、价格更低等情形。原假设是「受试药比对照差超过 $\delta$」，备择是「没有差超过 $\delta$」。
- **优效性（superiority）**：证明受试药**优于**标准治疗/阳性对照。书中提醒：通常的 superiority 是**统计优效性**，不是临床优效性；除非已有先验知识，监管机构并不偏好这种设计。
- **等效性（equivalence）**：证明受试药与标准治疗（或参比制剂）**达到相同治疗效果**，差异落在 $\pm\delta$ 内。包括生物等效性与治疗等效性；二者的细节不同，后文会再提。

图 8.1 把这些关系画在一条数轴上：以标准治疗均值 $\mu_S$ 为中心，左边界 $\mu_S-\delta$ 是**非劣效边界**，右边界 $\mu_S+\delta$ 是**优效边界**；中间 $\pm\delta$ 是**等效区**。非劣效检验只看左边界，优效性检验只看右边界，等效性同时看两条边界。

### 8.2.2 教学图：三个假设在一条数轴上的关系（原书 Figure 8.1 重绘）

图 8.1 用可拖动的点估计与置信区间重画原书 Figure 8.1。拖动 $\hat d=\hat\mu_T-\hat\mu_S$、CI 半宽 $w$ 与边界 $\delta$，可以看到：同一个 CI 可能同时拒绝非劣效与等效，也可能一个都不拒绝。**这是对原书 Figure 8.1 的重新绘制，不是原书图片的复制。**

```html
<div class="viz" data-viz id="viz-08-hypotheses">
  <div class="viz-head">
    <p class="viz-title">图 8.1　非劣效、等效与优效：一条数轴上的三个结论（原书 Figure 8.1 的重新绘制）</p>
    <p class="viz-sub">横轴为 $\hat d=\hat\mu_T-\hat\mu_S$，虚线为 $-\delta,0,+\delta$；粗线段为 95% 置信区间。非劣效看左边界，优效性看右边界，等效性要求整段 CI 落在 $(-\delta,\delta)$ 内。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v8h-d">点估计 d̂</label>
        <input type="range" id="v8h-d" min="-1.00" max="1.00" step="0.05" value="0.30">
        <span class="ctl-val" id="v8h-d-val">0.30</span>
      </div>
      <div class="ctl">
        <label for="v8h-w">CI 半宽 w</label>
        <input type="range" id="v8h-w" min="0.05" max="0.40" step="0.05" value="0.15">
        <span class="ctl-val" id="v8h-w-val">0.15</span>
      </div>
      <div class="ctl">
        <label for="v8h-del">边界 δ</label>
        <input type="range" id="v8h-del" min="0.20" max="0.80" step="0.05" value="0.50">
        <span class="ctl-val" id="v8h-del-val">0.50</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v8h-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v8h-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v8h-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var dIn = document.getElementById("v8h-d");
    var wIn = document.getElementById("v8h-w");
    var delIn = document.getElementById("v8h-del");
    var dVal = document.getElementById("v8h-d-val");
    var wVal = document.getElementById("v8h-w-val");
    var delVal = document.getElementById("v8h-del-val");
    var read = document.getElementById("v8h-readout");

    function draw() {
      var d = +dIn.value, w = +wIn.value, del = +delIn.value;
      dVal.textContent = d.toFixed(2);
      wVal.textContent = w.toFixed(2);
      delVal.textContent = del.toFixed(2);

      var chart = new P.Chart(host, {
        height: 300,
        margin: { top: 30, right: 26, bottom: 54, left: 54 },
        xDomain: [-1.2, 1.2], yDomain: [0, 1],
        xTicks: 5, yTicks: 2,
        xTickValues: [-1, -0.5, 0, 0.5, 1],
        yTickValues: [0, 1],
        yFormat: function () { return ""; },
        xFormat: function (v) { return v.toFixed(1); },
        xLabel: "μ_T − μ_S（绝对尺度）"
      });
      chart.setScales().axes();

      chart.rect(-1.2, 0.10, 1.2 - del, 0.80, { color: "var(--series-1)", opacity: 0.10 });
      chart.rect(-del, 0.10, 2 * del, 0.80, { color: "var(--series-3)", opacity: 0.12 });
      chart.rect(del, 0.10, 1.2 - del, 0.80, { color: "var(--series-2)", opacity: 0.10 });

      chart.text(chart.x(-(1.2 + del) / 2), chart.y(0.72), "劣效区", { anchor: "middle", size: 12, weight: 700, color: "var(--series-1)" });
      chart.text(chart.x(0), chart.y(0.72), "等效区", { anchor: "middle", size: 12, weight: 700, color: "var(--series-3)" });
      chart.text(chart.x((1.2 + del) / 2), chart.y(0.72), "优效区", { anchor: "middle", size: 12, weight: 700, color: "var(--series-2)" });

      chart.line([[-1.2, 0.30], [1.2, 0.30]], { color: "var(--line-strong)", width: 1.6 });
      [-del, 0, del].forEach(function (x, i) {
        chart.line([[x, 0.20], [x, 0.40]], { color: "var(--line-strong)", width: 1.2, dash: i === 1 ? "" : "4 4" });
        chart.text(chart.x(x), chart.y(0.15), i === 0 ? "−δ" : (i === 1 ? "0" : "+δ"), {
          anchor: "middle", size: 10, color: "var(--ink-2)"
        });
      });

      chart.line([[d - w, 0.30], [d + w, 0.30]], { color: "var(--ink)", width: 3.2 });
      chart.dots([[d - w, 0.30], [d + w, 0.30]], { color: "var(--ink)", r: 4.5, ring: true });
      chart.dots([[d, 0.30]], { color: "var(--series-4)", r: 5.5 });
      chart.text(chart.x(d), chart.y(0.42), "d̂", { anchor: "middle", size: 11, weight: 700, color: "var(--series-4)" });

      var ni = (d - w) > -del;
      var sup = (d - w) > del;
      var eq = (d - w) > -del && (d + w) < del;
      function yes(ok) { return ok ? "<b style='color:var(--series-3)'>拒绝 H₀</b>" : "保留 H₀"; }
      read.innerHTML =
        "<span class='k'>CI</span>[" + (d - w).toFixed(2) + ", " + (d + w).toFixed(2) + "]，δ=" + del.toFixed(2) + "。" +
        "<br><span class='k'>非劣效</span>" + yes(ni) + "（看下界是否 > −δ）；" +
        "<br><span class='k'>优效性</span>" + yes(sup) + "（看下界是否 > +δ）；" +
        "<br><span class='k'>等效性</span>" + yes(eq) + "（看整段 CI 是否落在 (−δ,+δ)）。" +
        "<br><span class='k'>读法</span>优效性拒绝必然导致非劣效拒绝（非劣效是更弱的结论）；" +
        "等效与优效不能同时成立。把 d̂ 拖到 0.7，非劣效与优效同时拒绝，但等效性保留。";
    }

    [dIn, wIn, delIn].forEach(function (el) { el.addEventListener("input", draw); });
    document.getElementById("viz-08-hypotheses").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

### 8.2.3 单样本情形：式 (8.1)–(8.3)

设主要应答为连续型，检验均值与预先指定常数 $\mu_0$ 的差异：

$$
H_0:\ \varepsilon=\mu-\mu_0=0 \quad\text{vs.}\quad H_a:\ \varepsilon\ne 0. \tag{8.1}
$$

$\sigma^2$ 已知时，若

$$
\left|\frac{\bar x-\mu_0}{\sigma/\sqrt n}\right|>z_{\alpha/2},
$$

则在 $\alpha$ 水平拒绝。备择下 $\varepsilon\ne0$ 的效能为

$$
\Phi\!\left(\frac{\sqrt n\,\varepsilon}{\sigma}-z_{\alpha/2}\right)
+\Phi\!\left(-\frac{\sqrt n\,\varepsilon}{\sigma}-z_{\alpha/2}\right). \tag{8.2}
$$

忽略 $\le\alpha/2$ 的小项，效能近似为

$$
\Phi\!\left(\frac{\sqrt n\,|\varepsilon|}{\sigma}-z_{\alpha/2}\right).
$$

令其等于 $1-\beta$，得到

$$
n=\frac{(z_{\alpha/2}+z_\beta)^2\sigma^2}{\varepsilon^2}
=\left[\frac{z_{\alpha/2}+z_\beta}{\theta}\right]^2, \tag{8.3}
$$

其中 $\theta=\varepsilon/\sigma$ 是**经标准差调整的效应量**。$\sigma^2$ 未知时用 $s^2$ 代替，变成单样本 t 检验；上式仍是近似。

**读法**：$n$ 与 $\theta^2$ 成反比。效应量减半，样本量约变成 4 倍；把 $\alpha$ 从 .05 降到 .01、或把 power 从 .8 提到 .9，都会增加 $n$，但幅度远小于效应量减半。样本量对「你想检出多大的差异」最敏感，这也是为什么效应量假设必须有临床依据，不能为了「算出来 n 小」而随意放大 $\varepsilon$。

### 8.2.4 表 8.1：12 个公式的骨架

表 8.1 汇总两个独立治疗组、四种假设、三种终点。原表 $n_1=kn_2$，$n_2$ 是第二组样本量，总样本量为 $(1+k)n_2$。为便于阅读，下面按终点拆成三张表；公式逐格对应原表（PDF 222 / 印刷 199）。

**表 8.1a　连续型终点**

| 假设 | 原假设/备择 | $n_2$ |
|---|---|---|
| 相等性 | $H_0:\varepsilon=0$；$H_a:\varepsilon\ne0$ | $\displaystyle \frac{(z_{\alpha/2}+z_\beta)^2\sigma^2(1+1/k)}{(\mu_2-\mu_1)^2}$ |
| 非劣效性 | $H_0:\varepsilon\le-\delta$；$H_a:\varepsilon>-\delta$ | $\displaystyle \frac{(z_\alpha+z_\beta)^2\sigma^2(1+1/k)}{(\mu_2-\mu_1+\delta)^2}$ |
| 优效性 | $H_0:\varepsilon\le\delta$；$H_a:\varepsilon>\delta$ | $\displaystyle \frac{(z_\alpha+z_\beta)^2\sigma^2(1+1/k)}{(\mu_2-\mu_1-\delta)^2}$ |
| 等效性 | $H_0:|\varepsilon|\ge\delta$；$H_a:|\varepsilon|<\delta$ | $\displaystyle \frac{(z_\alpha+z_{\beta/2})^2\sigma^2(1+1/k)}{(\delta-|\mu_2-\mu_1|)^2}$ |

**表 8.1b　二分类应答**

| 假设 | $n_2$ |
|---|---|
| 相等性 | $\displaystyle \frac{(z_{\alpha/2}+z_\beta)^2}{(p_2-p_1)^2}\left[\frac{p_1(1-p_1)}{k}+p_2(1-p_2)\right]$ |
| 非劣效性 | $\displaystyle \frac{(z_\alpha+z_\beta)^2}{(p_2-p_1+\delta)^2}\left[\frac{p_1(1-p_1)}{k}+p_2(1-p_2)\right]$ |
| 优效性 | $\displaystyle \frac{(z_\alpha+z_\beta)^2}{(p_2-p_1-\delta)^2}\left[\frac{p_1(1-p_1)}{k}+p_2(1-p_2)\right]$ |
| 等效性 | $\displaystyle \frac{(z_\alpha+z_{\beta/2})^2}{(\delta-|p_2-p_1|)^2}\left[\frac{p_1(1-p_1)}{k}+p_2(1-p_2)\right]$ |

**表 8.1c　事件发生时间数据**（$\lambda_j$ 为风险率，$\sigma^2(\lambda_j)$ 为书中记的方差项）

| 假设 | $n_2$ |
|---|---|
| 相等性 | $\displaystyle \frac{(Z_{\alpha/2}+Z_\beta)^2}{(\lambda_2-\lambda_1)^2}\left[\frac{\sigma^2(\lambda_1)}{k}+\sigma^2(\lambda_2)\right]$ |
| 非劣效性 | $\displaystyle \frac{(Z_\alpha+Z_\beta)^2}{(\lambda_2-\lambda_1+\delta)^2}\left[\frac{\sigma^2(\lambda_1)}{k}+\sigma^2(\lambda_2)\right]$ |
| 优效性 | $\displaystyle \frac{(Z_\alpha+Z_\beta)^2}{(\lambda_2-\lambda_1-\delta)^2}\left[\frac{\sigma^2(\lambda_1)}{k}+\sigma^2(\lambda_2)\right]$ |
| 等效性 | $\displaystyle \frac{(Z_\alpha+Z_{\beta/2})^2}{(\delta-|\lambda_2-\lambda_1|)^2}\left[\frac{\sigma^2(\lambda_1)}{k}+\sigma^2(\lambda_2)\right]$ |

注：$\varepsilon$ 是受试药与对照的真实均值差、应答率差或风险率差，分别对应连续、二分类、事件发生时间数据。原表把三列并排；拆表不改变公式。

**三条记忆线**：

1. **分位数**：相等性用双侧 $z_{\alpha/2}$；非劣效/优效用单侧 $z_\alpha$；等效性用 $z_{\beta/2}$（因为等效是两条单侧检验的交集，每侧的效能要求放松到 $\beta/2$）。
2. **分母**：非劣效是「差异 + 边界」，优效性是「差异 − 边界」，等效性是「边界 − |差异|」。分母越小，$n$ 越大；当真实差异接近边界时，优效/等效试验的样本量急剧上升。
3. **方差**：连续型用 $\sigma^2(1+1/k)$；二分类用 $p_1(1-p_1)/k+p_2(1-p_2)$；事件发生时间用 $\sigma^2(\lambda_1)/k+\sigma^2(\lambda_2)$。分配比 $k$ 只通过方差项进入。

> **原书/译本问题（第 92 条）**：译本表 8.1 的连续型非劣效分母写成 $\mu_2-\mu_1+\delta$，**丢了平方**；PDF 222 / 印刷 199 原表是 $(\mu_2-\mu_1+\delta)^2$。用漏平方的式子会把样本量算成原值的数倍。
>
> **原书/译本问题（第 93 条）**：译本表 8.1 的事件发生时间等效性分母写成 $(\delta|\lambda_2-\lambda_1|)^2$，**丢了减号**；PDF 原表是 $(\delta-|\lambda_2-\lambda_1|)^2$。前者在 $\delta=|\lambda_2-\lambda_1|$ 时为零（公式发散），后者才符合「差异落在边界内」的几何含义。
>
> **原书/译本问题（第 94 条）**：译本表 8.1 的表头被 OCR 成 “las for Sample Size Calcu ABLE 8”；式 (8.2) 与求解式还夹带了竖线和逗号。这些是排版/抽取伪影，不是数学内容。引用时应以 PDF 表头 “TABLE 8.1 Formulas for Sample Size Calculation” 为准。

### 8.2.5 书中的三个问题

**问题 1：双侧改单侧，样本量变多少？**

由 (8.3)，双侧用 $z_{\alpha/2}$，单侧用 $z_\alpha$。$\alpha=.05$、power $=.8$ 时，双侧 $n\propto(1.96+0.842)^2=7.85$，单侧 $n\propto(1.645+0.842)^2=6.18$，比值约 $0.788$。也就是说，单侧设计只需双侧设计约 **79%** 的样本量。但单侧检验只能回答一个方向；若真实效应可能反向，单侧设计的结论没有对称的保护。

**问题 2：2:1 分配能减少总样本量吗？**

不能。等方差、等效应时，总样本量

$$
N=(1+k)n_2=(1+k)\cdot\frac{C}{(\text{效应分母})^2}\left(1+\frac1k\right)
=\frac{C'}{(\text{效应分母})^2}\cdot\frac{(k+1)^2}{k}.
$$

$f(k)=(k+1)^2/k$ 在 $k=1$ 取最小值；$k=2$ 时 $f=4.5$，比 $k=1$ 的 $f=4$ 大 12.5%。所以 2:1 分配通常**增加**总样本量。它只有在「需要更多试验组暴露」「减少对照暴露」「提高受试者接受度」等非统计理由下才值得考虑；若方差不同，最优分配比是 $n_1/n_2=\sigma_1/\sigma_2$（不等方差时），也不是拍脑袋的 2:1。

**问题 3：信息很少时，能否按「希望检出的效应量」论证样本量？**

可以，但这是**有条件的论证**，不是保证。样本量公式把 $\varepsilon$ 当作设计假设；若真实效应小于假设，实际效能会低于目标。监管上更稳妥的做法是把「效应量假定的来源」写清楚（历史数据、最小临床重要差异、 pilot 数据），并做敏感性分析：效应量下调 25%、50% 时，$n$ 与 power 如何变化。书中 8.7.1 把「同时控制 $\delta$ 与 $\sigma$」称为再现性分析，正是针对这种不确定性。

### 8.2.6 教学图：分配比与总样本量

图 8.2 把 $f(k)=(k+1)^2/k$ 画出来：四条曲线对应相等、非劣效、优效、等效，纵轴是总样本量。所有曲线在 $k=1$ 取最小；$k=2$ 时统一增加 12.5%。**这是教学构造，不是原书图片；参数是可拖动的，公式取自表 8.1 连续型。**

```html
<div class="viz" data-viz id="viz-08-allocation">
  <div class="viz-head">
    <p class="viz-title">图 8.2　分配比 k 与总样本量：2:1 为什么不会更省人（教学构造）</p>
    <p class="viz-sub">连续型终点，σ=1，α=.05，power 可切换。纵轴为总样本量 $N=(1+k)n_2$；四条曲线对应相等/非劣效/优效/等效。所有曲线在 k=1 最小；k=2 时总样本量增加 12.5%。当 d≤δ 时优效性不可行，d≥δ 时等效性不可行，对应曲线自动隐去。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v8a-d">真实差异 d</label>
        <input type="range" id="v8a-d" min="0.10" max="0.70" step="0.01" value="0.45">
        <span class="ctl-val" id="v8a-d-val">0.45</span>
      </div>
      <div class="ctl">
        <label for="v8a-del">边界 δ</label>
        <input type="range" id="v8a-del" min="0.10" max="0.80" step="0.01" value="0.25">
        <span class="ctl-val" id="v8a-del-val">0.25</span>
      </div>
      <div class="ctl">
        <label for="v8a-k">当前分配比 k</label>
        <input type="range" id="v8a-k" min="0.50" max="3.00" step="0.05" value="2.00">
        <span class="ctl-val" id="v8a-k-val">2.00</span>
      </div>
      <div class="ctl">
        <label for="v8a-p">期望效能</label>
        <select id="v8a-p">
          <option value="0.80" selected>80%</option>
          <option value="0.90">90%</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v8a-fig" class="chart-scroll"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>相等性</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>非劣效</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>优效性</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>等效性</span>
    </div>
    <div class="viz-readout prose" id="v8a-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v8a-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var dIn = document.getElementById("v8a-d");
    var delIn = document.getElementById("v8a-del");
    var kIn = document.getElementById("v8a-k");
    var pIn = document.getElementById("v8a-p");
    var dVal = document.getElementById("v8a-d-val");
    var delVal = document.getElementById("v8a-del-val");
    var kVal = document.getElementById("v8a-k-val");
    var read = document.getElementById("v8a-readout");

    function erf(x) {
      var s = x < 0 ? -1 : 1;
      x = Math.abs(x);
      var t = 1 / (1 + 0.3275911 * x);
      var y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
      return s * y;
    }
    function Phi(z) { return 0.5 * (1 + erf(z / Math.sqrt(2))); }
    function invPhi(p) {
      var lo = -8, hi = 8;
      for (var i = 0; i < 60; i++) {
        var mid = (lo + hi) / 2;
        if (Phi(mid) < p) lo = mid; else hi = mid;
      }
      return (lo + hi) / 2;
    }
    function n2(type, d, del, k, power) {
      var za2 = invPhi(0.975), za = invPhi(0.95);
      var zb = invPhi(power), zb2 = invPhi(1 - (1 - power) / 2);
      var factor = 1 + 1 / k;
      if (type === "eq") return Math.pow(za2 + zb, 2) * factor / (d * d);
      if (type === "ni") return Math.pow(za + zb, 2) * factor / Math.pow(d + del, 2);
      if (type === "sup") return Math.pow(za + zb, 2) * factor / Math.pow(d - del, 2);
      return Math.pow(za + zb2, 2) * factor / Math.pow(del - d, 2);
    }

    function draw() {
      var d = +dIn.value, del = +delIn.value, k = +kIn.value, power = +pIn.value;
      dVal.textContent = d.toFixed(2);
      delVal.textContent = del.toFixed(2);
      kVal.textContent = k.toFixed(2);
      var types = [
        { key: "eq", label: "相等性", color: "var(--series-1)" },
        { key: "ni", label: "非劣效", color: "var(--series-2)" },
        { key: "sup", label: "优效性", color: "var(--series-3)" },
        { key: "equ", label: "等效性", color: "var(--series-4)" }
      ];
      var curves = {};
      var maxN = 0;
      types.forEach(function (t) {
        if (t.key === "sup" && d <= del) return;
        if (t.key === "equ" && d >= del) return;
        var pts = [];
        for (var kk = 0.5; kk <= 3.001; kk += 0.02) {
          var val = (1 + kk) * n2(t.key, d, del, kk, power);
          pts.push([kk, val]);
          if (val > maxN) maxN = val;
        }
        curves[t.key] = pts;
      });
      if (maxN <= 0) maxN = 1;
      var chart = new P.Chart(host, {
        height: 330,
        margin: { top: 26, right: 26, bottom: 58, left: 70 },
        xDomain: [0.5, 3], yDomain: [0, maxN * 1.06],
        xTicks: 6, yTicks: 5,
        xTickValues: [0.5, 1, 1.5, 2, 2.5, 3],
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(0); },
        xLabel: "分配比 k = n₁/n₂", yLabel: "总样本量 N"
      });
      chart.setScales().axes();
      types.forEach(function (t) {
        if (!curves[t.key]) return;
        chart.line(curves[t.key], { color: t.color, width: 2 });
      });
      chart.vline(k, { color: "var(--line-strong)", dash: "4 4" });

      var rows = [];
      types.forEach(function (t) {
        if (!curves[t.key]) {
          rows.push("<br><span class='k'>" + t.label + "</span>不可行（当前 d 与 δ 下假设不成立）");
          return;
        }
        var val = (1 + k) * n2(t.key, d, del, k, power);
        var one = 2 * n2(t.key, d, del, 1, power);
        rows.push("<br><span class='k'>" + t.label + "</span>N(<i>k</i>=" + k.toFixed(2) + ") ≈ <b>" +
          Math.ceil(val) + "</b>；N(1:1) ≈ " + Math.ceil(one) +
          "（相对 1:1：" + ((val / one - 1) * 100).toFixed(1) + "%）");
      });
      read.innerHTML =
        "<span class='k'>参数</span>d=" + d.toFixed(2) + "，δ=" + del.toFixed(2) + "，power=" + (100 * power).toFixed(0) + "%。" +
        rows.join("") +
        "<br><span class='k'>读法</span>把 k 拖到 1：所有曲线同时落到最低点；k=2 时每条曲线都高 12.5%，" +
        "与假设、终点无关。优效性在 d≤δ、等效性在 d≥δ 时不可行，曲线不画出。";
    }
    [dIn, delIn, kIn].forEach(function (el) { el.addEventListener("input", draw); });
    pIn.addEventListener("change", draw);
    document.getElementById("viz-08-allocation").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

### 8.2.7 R 复算：表 8.1 的四个算例

`code/chapter-08.R` 用 σ=1、α=.05、power=.80 复算表 8.1 的连续型公式。四行分别取各自可行的 d/δ：相等性 d=.4；非劣效 d=.4、δ=.3；优效性 d=.4、δ=.3；等效性 d=.2、δ=.3。结果是：相等性每组约 98 人，非劣效约 25 人，优效性约 1237 人，等效性约 1713 人。**这些数字是教学构造，不是原书数据；公式取自表 8.1。**

尤须注意：优效性与等效性在 d 接近 δ 时分母趋零，样本量爆炸。这不是数值不稳定，而是设计本身在问一个很难回答的问题：真实差异只比边界大（或小）一点点时，要区分「刚好超过」与「刚好没超过」需要极大样本。

## 8.3 研究终点的选择：同一个试验，不同终点，不同样本量

（印刷 200–205 / PDF 223–228）

### 8.3.1 临床终点之间的转化

同一个主要终点，可以用三种方式定义：

- **绝对变化**：$W_{2}-W_{1}$；
- **相对变化**：$(W_{2}-W_{1})/W_{1}$，如百分比变化；
- **应答率**：变化超过某个阈值的患者比例。

这三种终点在同一个试验数据上可能给出不同的显著性结论。样本量按绝对变化算，分析却按相对变化做，是常见的不自洽来源。

设治疗前测量 $W_{1ij}\sim\text{lognormal}(\mu_j,\sigma_{1j}^2)$，治疗后 $W_{2ij}=W_{1ij}(1+\Delta_{ij})$，其中百分比变化 $\Delta_{ij}\sim\text{lognormal}(\mu_{\Delta j},\sigma_{\Delta j}^2)$。则

$$
W_{2ij}-W_{1ij}=W_{1ij}\Delta_{ij}\sim\text{lognormal}(\mu_j,\mu_{\Delta j},\sigma_j^2+\sigma_{\Delta j}^2),
$$

$$
\frac{W_{2ij}-W_{1ij}}{W_{1ij}}\sim\text{lognormal}(\mu_{\Delta j},\sigma_{\Delta j}^2).
$$

定义

$$
X_{ij}=\log(W_{2ij}-W_{1ij}),\qquad
Y_{ij}=\log\!\left(\frac{W_{2ij}-W_{1ij}}{W_{1ij}}\right).
$$

则 $X_{ij}$ 与 $Y_{ij}$ 都服从正态分布，均值分别为 $\mu_j+\mu_{\Delta j}$ 与 $\mu_{\Delta j}$，$j=T,R$。

应答率定义为

$$
r_{A_j}=\frac{\#\{x_{ij}>c_1\}}{n_j},\qquad
r_{R_j}=\frac{\#\{y_{ij}>c_2\}}{n_j},
$$

其中 $c_1,c_2$ 是预先指定的绝对/相对阈值。$p_{A_j}=E(r_{A_j})$，$p_{R_j}=E(r_{R_j})$。

由此得到六个非劣效假设：

| 情形 | 终点 | 原假设/备择 |
|---|---|---|
| 1 | 绝对差 | $H_0:(\mu_R-\mu_{\Delta R})-(\mu_T-\mu_{\Delta T})\ge\delta_1$ vs. $H_a:\cdots<\delta_1$ (8.4) |
| 2 | 相对差 | $H_0:\mu_{\Delta R}-\mu_{\Delta T}\ge\delta_2$ vs. $H_a:\cdots<\delta_2$ (8.5) |
| 3 | 绝对应答率差 | $H_0:p_{A_R}-p_{A_T}\ge\delta_3$ vs. $H_a:\cdots<\delta_3$ (8.6) |
| 4 | 绝对应答率的相对变化 | $H_0:(p_{A_R}-p_{A_T})/p_{A_R}\ge\delta_4$ vs. $H_a:\cdots<\delta_4$ (8.7) |
| 5 | 相对应答率差 | $H_0:p_{R_R}-p_{R_T}\ge\delta_5$ vs. $H_a:\cdots<\delta_5$ (8.8) |
| 6 | 相对应答率的相对变化 | $H_0:(p_{R_R}-p_{R_T})/p_{R_R}\ge\delta_6$ vs. $H_a:\cdots<\delta_6$ (8.9) |

> **原书问题（第 95 条）**：式 (8.4) 印的是 $(\mu_R-\mu_{\Delta R})-(\mu_T-\mu_{\Delta T})$，但 $X=\log(W_2-W_1)$ 的均值是 $\mu+\mu_\Delta$，不是 $\mu-\mu_\Delta$。PDF 201 原印如此。按 $X$ 的定义与 (8.10)、(8.12) 的用法，式 (8.4) 应读作 $(\mu_R+\mu_{\Delta R})-(\mu_T+\mu_{\Delta T})\ge\delta_1$。这是符号错误，不是译本误抄；直接照 (8.4) 写代码会把方向弄反。

**教学评注**：六个情形不是「六种都可以」，而是**六个不同的临床宣称**。绝对差与相对差回答不同问题：前者关心「改变多少单位」，后者关心「改变百分之几」；应答率则关心「多少人跨过阈值」。选择哪一个，应由临床意义决定，不能由哪个 p 值更小决定。

### 8.3.2 不同临床策略的比较

对情形 1（绝对差），基于 $X_{ij}$ 的正态性，检验统计量为

$$
\frac{\bar x_{.R}-\bar x_{.T}+\delta_1}
{\sqrt{\left(\frac1{n_T}+\frac1{n_R}\right)\left[(\sigma_T^2+\sigma_{\Delta T}^2)+(\sigma_R^2+\sigma_{\Delta R}^2)\right]}}
>z_\alpha. \tag{8.10}
$$

效能为

$$
\Phi\!\left(
\frac{(\mu_T+\mu_{\Delta T})-(\mu_R+\mu_{\Delta R})+\delta_1}
{\sqrt{(n_T^{-1}+n_2^{-1})\left[(\sigma_T^2+\sigma_{\Delta_R}^2)+(\sigma_R^2+\sigma_{\Delta R}^2)\right]}}
-z_\alpha
\right), \tag{8.11}
$$

所需样本量为 $N=n_T+n_R$，其中

$$
n_T=\frac{(z_\alpha+z_\beta)^2(\sigma_1^2+\sigma_2^2)(1+1/\rho)}
{\left[(\mu_R+\mu_{\Delta R})-(\mu_T+\mu_{\Delta T})-\delta_1\right]^2}, \tag{8.12}
$$

$n_R=\rho n_T$，$z_u$ 为标准正态的 $1-u$ 分位数。

> **原书问题（第 96 条）**：(8.11) 分母印成 $n_T^{-1}+n_2^{-1}$，第二项应为 $n_R^{-1}$；第一个方括号里印成 $\sigma_T^2+\sigma_{\Delta_R}^2$，应为 $\sigma_T^2+\sigma_{\Delta_T}^2$。PDF 202 原印如此。
>
> **原书问题（第 97 条）**：(8.11) 的分子方向与 (8.10) 相反。(8.10) 的统计量是 $\bar x_R-\bar x_T+\delta_1$，效能应是 $\Phi((d+\delta_1)/SE-z_\alpha)$，其中 $d=(\mu_R+\mu_{\Delta R})-(\mu_T+\mu_{\Delta T})$；PDF 的 (8.11) 写成 $(\mu_T+\mu_{\Delta T})-(\mu_R+\mu_{\Delta R})+\delta_1$，等于把 $d$ 换成 $-d$。
>
> **原书问题（第 98 条）**：(8.12) 的 $\sigma_1^2+\sigma_2^2$ 在 8.3 节没有定义；(8.10) 的方差是 $(\sigma_T^2+\sigma_{\Delta T}^2)+(\sigma_R^2+\sigma_{\Delta R}^2)$。另外 (8.12) 分母是 $(d-\delta_1)^2$，而由 (8.10) 推出的应是 $(d+\delta_1)^2$。当 $d=0$ 时两式相同，所以很多算例「碰巧对」；一旦规划假设 $d\ne0$，差异就暴露。R 脚本给出 $d=-0.1$ 时自洽式 $n\approx93$、印刷式 $n\approx23$，相差 4 倍。

**自洽推导（教学重建）**：令 $d=(\mu_R+\mu_{\Delta R})-(\mu_T+\mu_{\Delta T})$，$SE^2=(n_T^{-1}+n_R^{-1})[(\sigma_T^2+\sigma_{\Delta T}^2)+(\sigma_R^2+\sigma_{\Delta R}^2)]$。由 (8.10)，拒绝域是 $(\bar x_R-\bar x_T+\delta_1)/SE>z_\alpha$。在真实差 $d$ 下，效能为

$$
\Phi\!\left(\frac{d+\delta_1}{SE}-z_\alpha\right).
$$

令其等于 $1-\beta$，得 $(d+\delta_1)/SE=z_\alpha+z_\beta$，即

$$
n_T=\frac{(z_\alpha+z_\beta)^2\left[(\sigma_T^2+\sigma_{\Delta T}^2)+(\sigma_R^2+\sigma_{\Delta R}^2)\right](1+1/\rho)}{(d+\delta_1)^2}. \tag{8.12′}
$$

这就是 (8.12) 应有的形式；本讲在例子与练习中使用 (8.12′)，并在引用原式时注明差异。

对情形 2（相对差），$Y_{ij}$ 的均值为 $\mu_{\Delta j}$，检验统计量为

$$
\frac{\bar y_{.T}-\bar y_{.R}+\delta_2}
{\sqrt{\left(\frac1{n_T}+\frac1{n_R}\right)(\sigma_{\Delta T}^2+\sigma_{\Delta R}^2)}}>z_\alpha, \tag{8.13}
$$

效能为

$$
\Phi\!\left(
\frac{\mu_{\Delta T}-\mu_{\Delta R}+\delta_2}
{\sqrt{(n_T^{-1}+n_R^{-1})(\sigma_{\Delta T}^2+\sigma_{\Delta R}^2)}}-z_\alpha
\right), \tag{8.14}
$$

样本量为

$$
n_T=\frac{(z_\alpha+z_\beta)^2(\sigma_{\Delta T}^2+\sigma_{\Delta R}^2)(1+1/\rho)}
{\left[(\mu_R+\mu_{\Delta R})-(\mu_T+\mu_{\Delta T})-\delta_2\right]^2}. \tag{8.15}
$$

对二分类绝对应答率差（情形 3），$r_{A_j}$ 渐近正态，均值 $p_{A_j}$、方差 $p_{A_j}(1-p_{A_j})/n_j$，检验为

$$
\frac{r_{A_T}-r_{A_R}+\delta_3}
{\sqrt{\frac1{n_T}r_{A_T}(1-r_{A_T})+\frac1{n_R}r_{A_R}(1-r_{A_R})}}>z_\alpha, \tag{8.16}
$$

效能近似为

$$
\Phi\!\left(
\frac{p_{A_T}-p_{A_R}+\delta_3}
{\sqrt{n_T^{-1}p_{A_T}(1-p_{A_T})+n_R^{-1}p_{A_R}(1-p_{A_R})}}-z_\alpha
\right), \tag{8.17}
$$

样本量为

$$
n_T=\frac{(z_\alpha+z_\beta)^2\left[p_{A_T}(1-p_{A_T})+p_{A_R}(1-p_{A_R})/\rho\right]}
{(p_{A_R}-p_{A_T}-\delta_3)^2}. \tag{8.18}
$$

对情形 4（绝对应答率的相对变化），把 (8.6) 改写为 $(1-\delta_4)p_{A_R}-p_{A_T}\ge0$，检验与样本量为

$$
\frac{r_{A_T}-(1-\delta_4)r_{A_R}}
{\sqrt{\frac1{n_T}r_{A_T}(1-r_{A_T})+\frac{(1-\delta_4)^2}{n_R}r_{A_R}(1-r_{A_R})}}>z_\alpha, \tag{8.20}
$$

$$
n_T=\frac{(z_\alpha+z_\beta)^2\left[p_{A_T}(1-p_{A_T})+(1-\delta_4)^2p_{A_R}(1-p_{A_R})/\rho\right]}
{\left[p_{A_T}-(1-\delta_4)p_{A_R}\right]^2}. \tag{8.22}
$$

情形 5、6 只需把 $p_{A_j}$ 换成 $p_{R_j}$、$\delta_3/\delta_4$ 换成 $\delta_5/\delta_6$。

**教学评注**：这一串公式看似只是把 $p_A$ 换成 $p_R$，真正的风险在「终点翻译」。绝对差显著，不保证相对差显著；相对差显著，也不保证应答率显著。样本量按哪个终点算，主要分析就必须用哪个终点；否则就是「用 A 的样本量去赌 B 的显著性」。监管上，主要终点必须在方案中预先指定，事后换终点得到的阳性结果不能作为主要分析结果。

## 8.4 多阶段自适应设计

（印刷 205–208 / PDF 228–231）

### 8.4.1 全局假设与 p 值组合

设有 $K$ 次期中分析，最终分析视为第 $K$ 次。每次分析做假设检验，并根据结果采取动作：因疗效/无效/安全提前停止、样本量重估、修改随机化等。全局假设是各次分析原假设的交集：

$$
H_0:H_{01}\cap\cdots\cap H_{0K}.
$$

拒绝任何一个 $H_{0i}$ 都应给出相同的临床含义（例如「药物有效」），所以所有 $H_{0i}$ 必须针对同一终点；否则全局假设无法解释。

第 $i$ 阶段用子样本检验

$$
H_{0i}:\eta_{i1}\ge\eta_{i2}\quad\text{vs.}\quad H_{ai}:\eta_{i1}<\eta_{i2}.
$$

当 $\eta_{i1}=\eta_{i2}$ 时，第 $i$ 阶段子样本的 p 值 $p_i$ 在 $[0,1]$ 上均匀分布（Bauer and Kohne, 1994）。基于此，Chang（2007）考虑 p 值的线性组合：

$$
T_k=\sum_{i=1}^{K}w_{ki}p_i,\qquad i=1,\ldots,K, \tag{8.23}
$$

$w_{ki}>0$，$K$ 是计划分析次数。取 $w_{ki}=1$，得

$$
T_k=\sum_{i=1}^{K}p_i,\qquad i=1,\ldots,K. \tag{8.24}
$$

$T_k$ 越小，证据越强；也可定义为平均 $\bar T_k=\sum_{i=1}^k p_i/k$。

> **原书问题（第 99 条）**：(8.23)/(8.24) 的求和上限印成 $K$。当 $w_{ki}=1$ 时，$T_k$ 与 $k$ 无关，且在第一次期中分析就要用到尚未观测的 $p_{i}$（$i>k$），这在物理上不可能。按上下文，上限应为 $k$。PDF 206 原印如此；译本照抄。

停止规则为

$$
\begin{cases}
\text{因疗效停止}, & T_k\le\alpha_k,\\
\text{因无效停止}, & T_k\ge\beta_k,\\
\text{继续}, & \text{其他},
\end{cases} \tag{8.25}
$$

其中 $T_k,\alpha_k,\beta_k$ 是 $k$ 的单调递增函数，$\alpha_k<\beta_k$（$k=1,\ldots,K-1$），$\alpha_K=\beta_K$。$\alpha_k$ 称疗效边界，$\beta_k$ 称无效边界。

### 8.4.2 继续概率、错误率与校正 p 值

要进入第 $k$ 阶段，试验必须通过前 $k-1$ 阶段。继续概率定义为

$$
\psi_k(t)=P(T_k<t,\alpha_1<T_1<\beta_1,\ldots,\alpha_{k-1}<T_{k-1}<\beta_{k-1})
=\int_{\alpha_1}^{\beta_1}\cdots\int_{\alpha_{k-1}}^{\beta_{k-1}}\int_{-\infty}^{t}
f_{T_1\ldots T_k}(t_1,\ldots,t_k)\,dt_k\cdots dt_1. \tag{8.26}
$$

第 $k$ 阶段的错误率为

$$
\pi_k=\psi_k(\alpha_k). \tag{8.27}
$$

由于一旦宣称疗效就停止，各阶段的 I 类错误互斥，总体 I 类错误为

$$
\alpha=\sum_{k=1}^{K}\pi_k. \tag{8.28}
$$

校正 p 值（第 $k$ 阶段观测到 $T_k=t$）为

$$
p(t;k)=\sum_{i=1}^{k-1}\pi_i+\psi_k(t),\qquad k=1,\ldots,K. \tag{8.29}
$$

**读法**：在较晚阶段拒绝，校正 p 值较大（前面已经花掉一部分 $\alpha$），说明证据较弱；在较早阶段拒绝，校正 p 值较小，说明证据强。这与经典成组序贯设计的 p 值定义一致，与采用哪种 $\alpha$ 消耗函数无关。

### 8.4.3 两阶段示例：$\alpha=\alpha_1+\alpha_2(\beta_1-\alpha_1)$

书中给出一个两阶段无缝自适应设计：第一阶段结束时，

- 若 $T_1\le\alpha_1$，因疗效停止；
- 若 $T_1>\beta_1$，因无效停止；
- 若 $\alpha_1<T_1\le\beta_1$，继续并按 DMC 建议做剂量修改/样本量重估。

对基于单个 p 值的两阶段设计，Chow and Chang（2006）给出

$$
\alpha=\alpha_1+\alpha_2(\beta_1-\alpha_1). \tag{8.30a}
$$

书中取 $\alpha_1=0.005$、$\beta_1=0.40$、$\alpha_2=0.0506$，声称控制总体 $\alpha=0.05$。代入：

$$
0.005+0.0506\times(0.40-0.005)=0.024987\approx0.025.
$$

> **原书问题（第 100 条）**：$0.025$ 是**单侧** 2.5%，对应**双侧** 5%；若把书中的「5%」理解为单侧 5%，则 $\alpha_2$ 应为 $(0.05-0.005)/(0.40-0.005)=0.1139$，而不是 $0.0506$。PDF 208 原印如此，且没有写明单侧/双侧。**读法**：先确认 $\alpha$ 是单侧还是双侧，再核对 $\alpha_2$；不要看到「5%」就默认单侧。
>
> **教学澄清**：这里的 $\alpha_2$ 是第二阶段**子样本 p 值**的边界（在继续条件下以概率 $\alpha_2$ 拒绝），不是累积和 $T_2=p_1+p_2$ 的边界。若把 $\alpha_2$ 当成 $T_2$ 的阈值，算出的总体错误率不是 $\alpha_1+\alpha_2(\beta_1-\alpha_1)$。两种表述不能混用。

### 8.4.4 教学图：$\alpha$ 消耗与停止边界

图 8.3 把 $\alpha(\beta_1)=\alpha_1+\alpha_2(\beta_1-\alpha_1)$ 画成直线：拖动 $\alpha_1,\alpha_2,\beta_1$，看总体 $\alpha$ 如何随无效边界移动。默认值就是书中的 $(\alpha_1,\beta_1,\alpha_2)=(.005,.40,.0506)$，读数为 .025——正好是双侧 5% 的单侧一半。**这是教学构造，不是原书图片。**

```html
<div class="viz" data-viz id="viz-08-alpha">
  <div class="viz-head">
    <p class="viz-title">图 8.3　两阶段设计的 α 消耗：α=α₁+α₂(β₁−α₁)（教学构造）</p>
    <p class="viz-sub">横轴为无效边界 β₁，纵轴为总体 α。默认 α₁=.005、α₂=.0506、β₁=.40，得到 .025（双侧 5% 的单侧一半）。水平线标出单侧 .05 与 .025；拖到 β₁≈.894 才达到单侧 .05。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v8t-a1">α₁</label>
        <input type="range" id="v8t-a1" min="0.001" max="0.020" step="0.001" value="0.005">
        <span class="ctl-val" id="v8t-a1-val">0.005</span>
      </div>
      <div class="ctl">
        <label for="v8t-a2">α₂</label>
        <input type="range" id="v8t-a2" min="0.010" max="0.150" step="0.0001" value="0.0506">
        <span class="ctl-val" id="v8t-a2-val">0.0506</span>
      </div>
      <div class="ctl">
        <label for="v8t-b1">β₁（无效边界）</label>
        <input type="range" id="v8t-b1" min="0.10" max="0.95" step="0.01" value="0.40">
        <span class="ctl-val" id="v8t-b1-val">0.40</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v8t-fig" class="chart-scroll"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch dash" style="background:var(--series-2)"></span>单侧 .05</span>
      <span class="item"><span class="swatch dash" style="background:var(--series-3)"></span>单侧 .025</span>
    </div>
    <div class="viz-readout prose" id="v8t-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v8t-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var a1In = document.getElementById("v8t-a1");
    var a2In = document.getElementById("v8t-a2");
    var b1In = document.getElementById("v8t-b1");
    var a1Val = document.getElementById("v8t-a1-val");
    var a2Val = document.getElementById("v8t-a2-val");
    var b1Val = document.getElementById("v8t-b1-val");
    var read = document.getElementById("v8t-readout");

    function draw() {
      var a1 = +a1In.value, a2 = +a2In.value, b1 = +b1In.value;
      a1Val.textContent = a1.toFixed(3);
      a2Val.textContent = a2.toFixed(4);
      b1Val.textContent = b1.toFixed(2);
      var alpha = a1 + a2 * (b1 - a1);
      var b1For05 = a1 + (0.05 - a1) / a2;
      var b1For025 = a1 + (0.025 - a1) / a2;

      var chart = new P.Chart(host, {
        height: 320,
        margin: { top: 30, right: 30, bottom: 58, left: 66 },
        xDomain: [0.10, 0.95], yDomain: [0, 0.06],
        xTicks: 5, yTicks: 6,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(3); },
        xLabel: "无效边界 β₁", yLabel: "总体 α"
      });
      chart.setScales().axes();
      var pts = [];
      for (var b = 0.10; b <= 0.9501; b += 0.01) {
        pts.push([b, Math.max(0, a1 + a2 * (b - a1))]);
      }
      chart.line(pts, { color: "var(--series-1)", width: 2.2 });
      chart.hline(0.05, { color: "var(--series-2)", dash: "6 4" });
      chart.hline(0.025, { color: "var(--series-3)", dash: "6 4" });
      chart.vline(b1, { color: "var(--line-strong)", dash: "4 4" });
      chart.dots([[b1, alpha]], { color: "var(--ink)", r: 5 });
      if (b1For05 <= 0.95) chart.dots([[b1For05, 0.05]], { color: "var(--series-2)", r: 4, ring: true });
      if (b1For025 <= 0.95) chart.dots([[b1For025, 0.025]], { color: "var(--series-3)", r: 4, ring: true });

      read.innerHTML =
        "<span class='k'>当前</span>α₁=" + a1.toFixed(3) + "，α₂=" + a2.toFixed(4) + "，β₁=" + b1.toFixed(2) +
        " → 总体 α=<b>" + alpha.toFixed(4) + "</b>（约 " + (100 * alpha).toFixed(2) + "%）。" +
        "<br><span class='k'>若要单侧 5%</span>需 β₁≈<b>" + b1For05.toFixed(3) + "</b>" +
        (b1For05 <= 0.95 ? "" : "（>0.95，实际上不可达）") + "；" +
        "<br><span class='k'>若要单侧 2.5%</span>需 β₁≈<b>" + b1For025.toFixed(3) + "</b>。" +
        "<br><span class='k'>读法</span>书中的 .005/.40/.0506 给出 .025，即双侧 5%；若坚持单侧 5%，" +
        "把 α₂ 调到 .114 左右，或把 β₁ 拖到 .89 以上——后者会让无效边界与疗效边界几乎重合，设计失去意义。";
    }
    [a1In, a2In, b1In].forEach(function (el) { el.addEventListener("input", draw); });
    document.getElementById("viz-08-alpha").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

### 8.4.5 R 模拟：两阶段设计的总体错误率

`code/chapter-08.R` 在 $H_0$ 下生成 $p_1,p_2\sim U(0,1)$，按「$p_1\le\alpha_1$ 或（$\alpha_1<p_1\le\beta_1$ 且 $p_2\le\alpha_2$）」拒绝。100 万次模拟得到 0.02477，理论值 0.02499；把 $\alpha_2$ 改为 0.1139 后得到 0.05018。**这是教学模拟，不是原书代码/SAS 输出。**

## 8.5 方案修正下的样本量调整

（印刷 208–211 / PDF 231–234）

实践中，试验启动后出现 3–5 次方案修正并不罕见。修正常改变纳入/排除标准，使目标患者人群发生偏移：原目标人群为 $(\mu,\sigma)$，修正后实际人群为 $(\mu_1,\sigma_1)$，其中 $\mu_1=\mu+\varepsilon$，$\sigma_1=C\sigma$（$C>0$）。效应量的变化用**敏感度指数**刻画：

$$
E_1=\left|\frac{\mu_1}{\sigma_1}\right|
=\left|\frac{\mu+\varepsilon}{C\sigma}\right|
=|\Delta|\left|\frac{\mu}{\sigma}\right|
=|\Delta|E,\qquad
\Delta=\frac{1+\varepsilon/\mu}{C}. \tag{8.5a}
$$

$\Delta$ 度量实际人群相对于原目标人群的效应量变化。$\Delta>1$ 表示效应量被放大，$\Delta<1$ 表示被稀释。若协变量存在且可观测，可用「移动人群均值 + 协变量」模型研究偏移；若协变量不存在/不可观测，则建议对 $\Delta$ 做推断，或用位置/尺度随机的混合分布刻画偏移程度。

书中给出一个基于协变量调整模型的二分类非劣效例子：

$$
H_0:p_{10}-p_{20}\le-\delta\quad\text{vs.}\quad H_1:p_{10}-p_{20}>-\delta,
$$

$p_{10},p_{20}$ 为受试治疗与阳性对照/安慰剂的应答率。设 $n_{\text{Classic}}$ 为原人群样本量，$n_{\text{Actual}}$ 为修正后实际人群样本量，$n_{\text{Actual}}=Rn_{\text{Classic}}$，$R$ 为调整因子。设 $Y_{tij}$ 为第 $t$ 治疗、第 $i$ 次修正后第 $j$ 个受试者的应答，$X_{tij}$ 为相应协变量。二分类应答与协变量的关系用单一 logistic 模型：

$$
p_{ti}=\frac{\exp(\beta_1+\beta_2D_t+\beta_3v_i+\beta_4D_tv_i)}
{1+\exp(\beta_1+\beta_2D_t+\beta_3v_i+\beta_4D_tv_i)},\quad t=1,2,\ i=0,1,\ldots,k.
$$

由此得到两组应答率

$$
p_{1i}=\frac{\exp(\beta_1+\beta_2+(\beta_3+\beta_4)v_i)}
{1+\exp(\beta_1+\beta_2+(\beta_3+\beta_4)v_i)},\qquad
p_{2i}=\frac{\exp(\beta_1+\beta_3v_i)}{1+\exp(\beta_1+\beta_3v_i)}.
$$

联合似然与对数似然把二分类部分与协变量密度 $f_{\bar X_i}(\bar x_{.i})$ 相乘；最大化得到 $\hat\beta$，再算 $\hat p_{10},\hat p_{20}$。样本量为

$$
N_{\text{Classic}}
=\frac{(Z_\alpha+Z_\gamma)^2}{(p_{10}-p_{20}+\delta)^2}
\left[\frac{p_{10}(1-p_{10})}{w}+\frac{p_{20}(1-p_{20})}{1-w}\right],
$$

$$
N_{\text{Actual}}
=\frac{(Z_\alpha+Z_\gamma)^2\tilde V_d}{(p_{10}-p_{20}+\delta)^2},
$$

其中 $w$ 是第一治疗组的患者比例，

$$
\tilde V_d=[g'(\beta)]^T
\left(w\sum_{i=0}^{k}\rho_{1i}\mathbf I^{(1i)}
+(1-w)\sum_{i=0}^{k}\rho_{2i}\mathbf I^{(2i)}\right)^{-1}
g'(\beta),\quad
w=n_{1.}/N,\ \rho_{ti}=n_{ti}/n_{t.},
$$

$$
g'(\beta)=\begin{pmatrix}
p_{10}(1-p_{10})-p_{20}(1-p_{20})\\
p_{10}(1-p_{10})\\
v_0\left(p_{10}(1-p_{10})-p_{20}(1-p_{20})\right)\\
v_0\left(p_{10}(1-p_{10})\right)
\end{pmatrix}.
$$

**读法**：$N_{\text{Actual}}$ 不是把 $N_{\text{Classic}}$ 乘一个拍脑袋的系数，而是把协变量调整后的方差 $\tilde V_d$ 代进去。$R=N_{\text{Actual}}/N_{\text{Classic}}$ 是结果，不是预设。细节见 Chow（2011）。

8.7.3 给出另一种更简洁的调整式：

$$
N_1=\min\left\{N_{\max},\max\left(N_{\min},
\operatorname{sign}(E_0E_1)\left|\frac{E_0}{E_1}\right|^{\alpha}N_0\right)\right\},
$$

其中 $N_0,N_1$ 为偏移前/后的样本量，$N_{\max},N_{\min}$ 为上下限，$\alpha$ 是调节指数（不是 I 类错误率！），$\operatorname{sign}(x)=1$（$x>0$），否则 $-1$。$|\Delta|=|E_0/E_1|$ 是敏感度指数。

> **原书问题（第 102 条）**：这里的 $\alpha$ 与全书用于 I 类错误的 $\alpha$ 同名不同义。PDF 216 只称 “$\alpha$ is a constant”，没有换符号；读公式时必须区分「调节指数 $\alpha$」与「显著性水平 $\alpha$」。若把调节指数当成 .05，样本量几乎不变；若取 2，等价于按效应量平方反比调整。

## 8.6 多区域临床试验

（印刷 211–214 / PDF 234–237）

多区域桥接试验的首要目标，是在所有参与区域显示疗效，同时评价总体结果能否用于每个区域。要 region-specific 结果与总体/其他区域一致，典型做法是证明**不存在治疗–区域交互**。日本 MHLW 的《全球临床试验基本原则》特别关注日本受试者例数：所选样本量应能确立日本组与整组治疗效应的一致性。

一致性准则：

$$
P\left(\frac{D_J}{D_{\text{All}}}>\rho\right)\ge1-\gamma, \tag{8.30}
$$

$D_J,D_{\text{All}}$ 为日本组与整组的治疗效应。Quan et al.（2010）对连续终点（假定 $D_J=D_{NJ}=D_{\text{All}}=D$）给出

$$
N_J\ge
\frac{z_{1-\gamma}^2N}
{(z_{1-\alpha/2}+z_{1-\beta})^2(1-\rho)^2+z_{1-\gamma}^2(2\rho-\rho^2)}. \tag{8.31}
$$

书中例子：$\rho=0.5,\gamma=0.8,\alpha=0.05,\beta=0.9$，得 $N_J/N=0.224$。R 复算确认：按 90% 效能（$\beta=0.1$）代入，比值为 0.2243；把 $\beta=0.9$ 按字面当作 II 类错误代入，会得到 1.096（区域样本量比总数还大，荒谬）。

> **原书问题（第 101 条）**：书中把「$\beta=0.9$」写成 II 类错误，但公式用 $z_{1-\beta}$；要得到 0.224，必须把 0.9 当作**效能**（即 $\beta=0.1$）。PDF 212 原印如此。译本照抄。读多区域公式时，先确认 $\beta$ 是「II 类错误」还是「效能」。

MHLW 建议 $\rho\ge0.5$、$\gamma\ge0.8$。$\rho$ 越大（一致性要求越严），区域样本量占比上升：R 表给出 $\rho=.5,.6,.7,.8$ 时比值 .224、.311、.445、.644。$1-\rho$ 常被当作非劣效界值；$\rho>0.5$ 时日本组样本量会大幅增加。

书中还给出总体样本量的常规式

$$
N=2\sigma^2\left\{\frac{z_{1-\alpha}+z_{1-\beta}}{\delta}\right\}^2,
$$

以及亚洲区域的保证概率准则

$$
P_\delta\left(D_{\text{Asia}}\ge\rho D_{\text{All}}\mid Z>z_{1-\alpha}\right)>1-\gamma. \tag{8.32}
$$

Ko et al.（2010）按 (8.32) 计算：$\beta=0.1,\alpha=0.025,\rho=0.5$ 时，亚洲组约占总体 30% 才能把保证概率维持在 80%。R 脚本用正态条件分布复算：达到 80% 保证概率的最小占比约 22.6%，30% 时约 84.8%。书中的「约 30%」是保守取整，不是精确最小值。

**三条分配规则**（Uesaka, 2009）：(1) 所有区域等量；(2) 最小化总样本量；(3) 最小化特定区域样本量。无论哪条规则，若要保证区域与总体/其他区域一致，总样本量都可能非常大。

**关键假定**：Kawai、Quan、Ko 的方法都假定效应量跨区域一致。若存在种族差异，应改为考虑：(1) $\Delta$ 相同但 $\sigma^2$ 不同；(2) $\Delta$ 不同但 $\sigma^2$ 相同；(3) 两者都不同。样本量方法应基于这些假定重新推导，而不是直接套用均一效应公式。

## 8.7 当前问题

（印刷 214–218 / PDF 237–241）

### 8.7.1 效能计算是唯一途径吗？

不是。样本量公式一般可写成

$$
n=f(\alpha,\beta,\varepsilon,\delta,\sigma,k), \tag{8.33}
$$

其中 $\varepsilon=\mu_T-\mu_R$。典型做法是固定 $\alpha,\varepsilon,\delta,\sigma,k$，选 $n$ 达到 $1-\beta$。但「同时控制所有参数」通常做不到；样本量计算因此分为控制单参数与控制多参数。固定除 $\delta$ 以外的所有参数，得到「为维持临床有意义差异」的样本量；固定除 $\sigma$ 以外的所有参数，得到「为控制参比制剂变异度」的样本量。同时控制 $\delta$ 与 $\sigma$ 称为**再现性分析**。控制的参数越多，所需样本量越大，多数试验不可行。

除效能分析外，还可基于概率陈述（如罕见病/极低发生率的概率监测程序，第 18 章讨论）。

### 8.7.2 样本量的不稳定性

Chow（2011）指出，基于 $\hat\theta=s^2/\hat\delta^2$ 的样本量可能不稳定。$\hat\theta$ 的渐近偏倚为

$$
E(\hat\theta)-\theta=N^{-1}(3\theta^2-\theta)
=3N^{-1}\theta^2\{1+o(1)\}.
$$

中位数 $\eta_{0.5}$（满足 $P(s^2/\hat\delta^2\le\eta_{0.5})=0.5$）的渐近偏倚为

$$
\eta_{0.5}-\theta=-1.5N^{-1}\theta\{1+o(1)\}.
$$

> **原书问题（第 104 条）**：$N^{-1}(3\theta^2-\theta)=3N^{-1}\theta^2\{1+o(1)\}$ 作为恒等式不成立；它只是「首项为 $3N^{-1}\theta^2$」的渐近陈述。严格写法应是 $E(\hat\theta)-\theta=3N^{-1}\theta^2+o(N^{-1}\theta^2)$ 或类似。PDF 215 原印如此。

**读法**：$\theta=\sigma^2/\delta^2$ 是**逆效应量**。效应越小，$\theta$ 越大。均值法的偏倚首项是 $\theta^2$ 阶，中位数法是 $\theta$ 阶；效应小（$\theta$ 大）时，中位数法的偏倚远小于均值法。R 表在 $N=100$ 时给出：$\theta=1$ 时均值偏倚 .03、中位数 -.015；$\theta=10$ 时均值 3.0、中位数 -.15。因此书建议考虑中位数；但中位数的精确值通常未知，可用自助法 + 贝叶斯方法。

### 8.7.3 方案修正的样本量调整

见 8.5 的 8.7.3 公式。要点：$N_1$ 被 $N_{\min},N_{\max}$ 截断；$\operatorname{sign}(E_0E_1)$ 处理效应方向反转；调节指数 $\alpha$ 控制惩罚强度。敏感度指数 $\Delta$ 在第 10 章进一步研究。

### 8.7.4 基于置信区间方法的样本量

第 3 章讨论过区间假设检验与置信区间方法的不同。TOST 是 FDA 推荐的生物等效性官方方法；90% CI 方法在某些条件下与 TOST 操作等价，二者常被混用。基于 90% CI 的样本量，应使构造出的 CI **完全落在**等效界 $[\delta_L,\delta_U]$ 内的概率达到期望值 $p$：

$$
p=P\left\{90\%\ \mathrm{CI}\subset[\delta_L,\delta_U]\right\}.
$$

> **原书问题（第 105 条）**：PDF 216–217 说 90% CI 与 TOST “operationally equivalent under certain conditions”，但没有说明是哪些条件；并且上面这个概率陈述与 TOST 的效能函数**不是同一个函数**。CI 完全落入界内的概率，与「两条单侧检验都拒绝」的概率在正态、等方差、大样本下才近似相等；不能无条件互换。

## R 复算

`code/chapter-08.R` 用 R 4.6.0 实跑，exit 0；下面原样贴入输出。脚本覆盖：单样本式 (8.3)、表 8.1 的连续型公式、分配比 $k$ 的代价、(8.10)–(8.12) 的符号对照、两阶段自适应设计的 $\alpha$ 消耗与模拟、多区域式 (8.31)/(8.32) 的复算、8.7.2 的均值/中位数偏倚。**这是教学实现，不是原书代码/SAS 输出。**

```text
============================================================
第 8 章《样本量》复算 —— 教学实现，不是原书代码/SAS 输出
============================================================

=== 1. 单样本公式 (8.3)：双侧与单侧的差别（教学算例）===
ε=5, σ=10, α=0.05, power=0.80，双侧：n=31.396 -> 32
同参数、单侧 α=0.05：n=24.730 -> 25；单侧/双侧=0.788（约 78.8%）。

=== 2. 表 8.1 连续型公式的四个算例（σ=1, k=1, α=.05, power=.80）===
     type   d delta      n2 N_total n2_ceiling N_ceiling
   相等性 0.4    NA   98.11  196.22         99       198
 非劣效性 0.4   0.3   25.23   50.47         26        52
   优效性 0.4   0.3 1236.51 2473.02       1237      2474
   等效性 0.2   0.3 1712.77 3425.54       1713      3426
读法：非劣效性把δ当作“允许的损失”，所需 n 最小；优效性要证明超过δ，
当真实差 d 只比δ大 0.1 时 n 急剧增大；等效性要整段 CI 落入±δ，通常最贵。
注：表中四行用各自可行的 d/δ 组合，不是同一个试验的四种同时检验。

=== 2b. 分配比 k 与总样本量（相等性，d=.4, σ=1）===
 k n1_over_n2    n2 N_total relative_to_1
 1          1 98.11   196.2         1.000
 2          2 73.58   220.7         1.125
 3          3 65.41   261.6         1.333
 4          4 61.32   306.6         1.563
k=1（1:1）时总样本量最小；k=2（2:1）使总样本量增加 12.5%，k=3 增加 33.3%。
在方差相同的两组之间，任何偏离 1:1 的分配都不会减少总样本量；
2:1 只有在“需要更多试验组暴露/更少对照暴露”等其他理由下才值得考虑。

=== 3. (8.10)–(8.12) 的符号一致性（教学算例）===
取 X=log(W2−W1)，E(X)=μ+μ_Δ；设 d=(μ_R+μ_ΔR)−(μ_T+μ_ΔT)，δ1=.3。
由 (8.10)，检验为 (x̄_R−x̄_T+δ1)/SE>z_α，故效能=Φ((d+δ1)/SE−z_α)，
样本量分母应为 (d+δ1)^2；而印刷的 (8.12) 分母为 (d−δ1)^2。
    d n_coherent n_printed_8.12 ratio
 -0.2     370.95          14.84 25.00
 -0.1      92.74          23.18  4.00
  0.0      41.22          41.22  1.00
  0.1      23.18          92.74  0.25
d=0 时两式相同（平方消掉符号）；d≠0 时差异可达数倍。
规划非劣效试验通常假设 d=0（两组相同），此时符号错误被掩盖；
若假设试验组略差（d=−0.1），自洽式给出 n≈93，印刷式给出 n≈23，
后者会把样本量低估约 4 倍。

=== 4. 两阶段自适应设计的 α 消耗（原书印刷 208 / PDF 231）===
书中取 α1=0.005, β1=0.40, α2=0.0506，公式给出总体 α=0.024987。
若目标是单侧 5%，所需 α2=(0.05−α1)/(β1−α1)=0.1139；
若目标是单侧 2.5%（即双侧 5%），所需 α2=(0.025−α1)/(β1−α1)=0.0506。
因此 α2=0.0506 与“双侧 5%”自洽，与“单侧 5%”不自洽；书中未写明单双侧。
模拟核对：在 H0 下 p1,p2~U(0,1) 独立；p1≤α1 或 (α1<p1≤β1 且 p2≤α2) 即拒绝。
模拟的总体 I 类错误 = 0.02477（理论值 0.02499）。
把 α2 改为 0.1139 后，模拟 = 0.05018（目标 0.05）。

=== 5. 多区域试验式 (8.31)：日本组/亚洲组比例（原书印刷 212、213 / PDF 235、236）===
ρ=.5, γ=.8, α=.05, power=.90：N_J/N=0.2243（书中 0.224）。
同一公式把 β=.9 字面代入（z_{1−β}=z_{.1}=-1.282）：N_J/N=1.0960。
书中“β=0.9”实际表示 90% 效能（β=0.1）；照字面代入会得到 >1 的荒谬比例。
 rho N_J_over_N
 0.5     0.2243
 0.6     0.3112
 0.7     0.4454
 0.8     0.6438
Quan 例（ρ=.5, γ=.2, α=.025 按单侧 z=1.96, power=.90）：N_J/N=0.2243（书中 0.224）。
若把 α=.025 字面当作双侧（z_{.9875}=2.241），同一公式给 N_J/N=0.1949。
γ=.8 时 z_{1−γ}=z_{.2}=−0.842；γ=.2 时 z_{.8}=0.842，二者平方相同，
所以两个数例都落在 0.224——这是正态对称性的巧合，不是常规规律。

=== 6. 式 (8.32) 的保证概率（α=.025, power=.90, ρ=.5, 1−γ=.80）===
亚洲组占比 f=0.20：保证概率=0.7808
亚洲组占比 f=0.25：保证概率=0.8162
亚洲组占比 f=0.30：保证概率=0.8483
亚洲组占比 f=0.35：保证概率=0.8775
使保证概率达到 80% 的最小占比 f=0.2265（约 22.6%）。
Ko et al. (2010) 说“约 30%”；按本推导，30% 对应的保证概率约 84.8%，
22.6% 就已达到 80%。两者方向一致，但书中的 30% 是保守取整，不是精确最小值。

=== 7. 8.7.2 的渐近偏倚（原书印刷 215/216 / PDF 238/239）===
θ=σ²/δ² 是“逆效应量”：效应越小 θ 越大。取 N=100。
 theta mean_bias_leading median_bias abs_ratio
   0.5            0.0075     -0.0075         1
   1.0            0.0300     -0.0150         2
   2.0            0.1200     -0.0300         4
   5.0            0.7500     -0.0750        10
  10.0            3.0000     -0.1500        20
中位数法的偏倚是 θ 的线性项，均值法是 θ² 的二次项；
效应量小（θ 大）时，中位数法的偏倚远小于均值法，故书建议考虑中位数。

=== 复算结束 ===
```

## 8.8 结语

样本量计算不仅是为了「凑够人」，也是为了确保试验能对安全性/有效性给出实质性证据，并在一定保证度下识别其他临床获益的信号。不同试验类型（非劣效/等效、优效、剂量–反应、联合、桥接、疫苗）与不同设计（平行、交叉、整群随机、滴定、富集、成组序贯、盲态审阅、肿瘤、自适应）需要不同程序。样本量应在原假设下导出的检验统计量、在备择假设下评估，按 GSP/GCP 在预指定显著性水平下达到期望效能。

对于复杂创新设计（如多阶段自适应），统计方法可能尚未充分建立，规划阶段可能没有现成公式；此时建议做临床试验模拟。模拟能给出「一个」解决方案，但不是「唯一」解决方案；它只有在预测模型充分确立、假定可验证时才有用。**「如何验证模拟用的预测模型」是研究者与生物统计学家面临的重大挑战。**

## 案例 8.1　一个非劣效试验从计划到修正（教学构造，非原书数据）

> 本案例的全部数字均为**教学构造，非原书数据**；公式取自表 8.1、8.5 与 8.7.3。

某试验比较受试药 T 与标准治疗 R，主要终点为连续评分，假定 $\sigma=10$ 分，非劣效界值 $\delta=3$ 分，真实差 $d=0$（两组相同），单侧 $\alpha=.05$，power $=.90$，1:1 分配。

1. **非劣效样本量**：由表 8.1 连续型非劣效公式，
$$
n_2=\frac{(1.645+1.282)^2\times10^2\times2}{3^2}
=\frac{8.567\times200}{9}=190.4,
$$
取 $n_2=191$，$n_1=191$，总 $N=382$。

2. **若改为相等性检验**（$d=3$，双侧 $\alpha=.05$）：
$$
n_2=\frac{(1.96+1.282)^2\times10^2\times2}{3^2}
=\frac{10.507\times200}{9}=233.5,
$$
每组 234，总 468。相等性比非劣效更贵，因为它用双侧 $z_{\alpha/2}$，且要证明「有差异」而不是「不差于边界」。

3. **若改 2:1 分配**：$k=2$，
$$
n_2=\frac{8.567\times100\times(1+1/2)}{9}=142.8,
$$
$n_2=143$，$n_1=286$，总 $429$。比 1:1 的 382 多 12.3%，与 8.2 的结论一致。

4. **方案修正**：假设纳入标准放宽后，$\mu$ 从 10 变为 10.5（$\varepsilon=0.5$），$\sigma$ 从 10 变为 12（$C=1.2$）。敏感度指数
$$
\Delta=\frac{1+0.5/10}{1.2}=0.875,
$$
效应量被稀释到原来的 87.5%。若按 $|\Delta|^{-2}$ 调整，$N_1=382/0.875^2=499$；若按 8.7.3 的线性指数 $\alpha=1$，$N_1=382/0.875=437$。**调节指数决定惩罚强度，必须在方案中预先说明。**

5. **两阶段自适应**：若在总样本中做一次期中分析，取 $\alpha_1=.005$、$\beta_1=.40$、$\alpha_2=.0506$，并采用双侧 5% 框架（单侧 .025），则总体 $\alpha=.005+.0506\times.395=.025$，自洽。若采用单侧 5%，则 $\alpha_2$ 应改为 .1139；否则总体错误率只有 2.5%，试验过于保守。

**审查要点**：这个案例的五个数字互相依赖。改变分配比、假设或人群偏移，样本量随之改变；任何一处没有写进方案，事后都可能被质疑「为什么改、改得够不够」。

## 练习（10 题，答案折叠）

<details>
<summary>练习 8.1　单样本式 (8.3) 的双侧/单侧</summary>

$\varepsilon=0.5\sigma$，$\alpha=.05$，power $=.80$。分别按双侧与单侧算 $n$，并比较。

**答案**：双侧 $n=(2.8016/0.5)^2=31.40\to32$；单侧 $n=(2.4866/0.5)^2=24.73\to25$。单侧约为双侧的 78.8%。单侧更省人，但只保护一个方向。
</details>

<details>
<summary>练习 8.2　相等性公式与分配比</summary>

连续型相等性，$\sigma=2$，$\mu_2-\mu_1=0.5$，$\alpha=.05$，power $=.90$，$k=2$。求 $n_2$、$n_1$ 与总 $N$。

**答案**：$n_2=(1.96+1.282)^2\times4\times(1+1/2)/0.5^2=10.507\times4\times1.5/0.25=252.2\to253$；$n_1=506$；$N=759$。若改 1:1，$n_2=10.507\times4\times2/0.25=336.2\to337$，总 $N=674$，故 2:1 反而多 12.6%。$(k+1)^2/k$ 与效应量无关；不要把 12.6% 记成 12.5%（四舍五入与取整会造成小差）。
</details>

<details>
<summary>练习 8.3　非劣效公式</summary>

连续型非劣效，$d=0$，$\delta=0.2\sigma$，$\alpha=.05$（单侧），power $=.80$，$k=1$。求每组 $n$。

**答案**：$n_2=(1.645+0.842)^2\sigma^2\times2/(0.2\sigma)^2=6.183\times2/0.04=309.2\to310$。$d=0$ 时，$\delta$ 越小，所需的 $n$ 按 $1/\delta^2$ 增长。
</details>

<details>
<summary>练习 8.4　等效性公式为何用 $z_{\beta/2}$</summary>

连续型等效性，$\delta=.3$，$d=.1$，$\sigma=1$，$\alpha=.05$，power $=.80$，$k=1$。求 $n_2$，并解释 $z_{\beta/2}$ 的来源。

**答案**：$n_2=(1.645+z_{.9})^2\times2/(.3-.1)^2=(1.645+1.282)^2\times2/.04=8.565\times2/.04=428.3\to429$。等效性是两条单侧检验（$d<\delta$ 与 $d>-\delta$）的交集；每条单侧检验的 II 类错误各取 $\beta/2$，合起来才是 $\beta$，故用 $z_{\beta/2}$。
</details>

<details>
<summary>练习 8.5　二分类相等性</summary>

$p_1=.20$，$p_2=.35$，$k=1$，$\alpha=.05$（双侧），power $=.80$。求每组 $n$。

**答案**：$n_2=(1.96+.842)^2/(.15)^2[.20\times.80+.35\times.65]=7.849/.0225\times(.16+.2275)=348.8\times.3875=135.2\to136$。二分类公式用的是各组的 $p(1-p)$，不是单一的合并方差。
</details>

<details>
<summary>练习 8.6　事件发生时间等效性</summary>

表 8.1c 的等效性分母为什么是 $(\delta-|\lambda_2-\lambda_1|)^2$？如果印成 $(\delta|\lambda_2-\lambda_1|)^2$ 会怎样？

**答案**：等效性要求风险率差落在 $\pm\delta$ 内，所以「边界减去实际差」是可用于检验的余量；$\delta=|\lambda_2-\lambda_1|$ 时余量为零，样本量发散。若印成乘积，$\delta=|\lambda_2-\lambda_1|$ 时分母为零也会发散，但其余情形的数值完全不同，且没有「CI 落入边界」的解释。PDF 原式有减号；译本丢了减号（第 93 条）。
</details>

<details>
<summary>练习 8.7　对数正态的 $X$ 与 $Y$</summary>

已知 $W_1\sim\text{lognormal}(\mu,\sigma^2)$，$W_2=W_1(1+\Delta)$，$\Delta\sim\text{lognormal}(\mu_\Delta,\sigma_\Delta^2)$。写出 $X=\log(W_2-W_1)$ 与 $Y=\log((W_2-W_1)/W_1)$ 的均值、方差，并说明 (8.4) 的符号问题。

**答案**：$W_2-W_1=W_1\Delta$，故 $X=\log W_1+\log\Delta$，均值 $\mu+\mu_\Delta$，方差 $\sigma^2+\sigma_\Delta^2$；$Y=\log\Delta$，均值 $\mu_\Delta$，方差 $\sigma_\Delta^2$。因此 (8.4) 写 $(\mu_R-\mu_{\Delta R})-(\mu_T-\mu_{\Delta T})$ 与 $X$ 的均值不符，应改为加号（第 95 条）；否则假设方向与 (8.10) 的统计量不一致。
</details>

<details>
<summary>练习 8.8　两阶段 $\alpha_2$</summary>

$\alpha_1=.01$，$\beta_1=.50$。若目标总错误率为单侧 .05，求 $\alpha_2$；若目标为双侧 5%（单侧 .025），求 $\alpha_2$。

**答案**：单侧 .05：$\alpha_2=(.05-.01)/(.50-.01)=.04/.49=.0816$；单侧 .025：$\alpha_2=(.025-.01)/.49=.0306$。先确认单双侧，再算 $\alpha_2$。
</details>

<details>
<summary>练习 8.9　多区域比例</summary>

$\rho=.6$，$\gamma=.8$，$\alpha=.05$（双侧），power $=.90$。求 $N_J/N$，并解释 $\rho$ 的影响。

**答案**：$z_{1-\gamma}=z_{.2}=-.842$，$z_{1-\alpha/2}=1.96$，$z_{1-\beta}=1.282$。分母 $=(1.96+1.282)^2(.4)^2+(.842)^2(1.2-.36)=10.507\times.16+.708\times.84=1.681+.595=2.276$；分子 $=.708$；比值 $=.311$。$\rho$ 越大，一致性要求越严，区域样本量占比越高（.5→.224，.6→.311，.7→.445，.8→.644）。
</details>

<details>
<summary>练习 8.10　均值/中位数偏倚</summary>

$\theta=4$，$N=64$。分别算均值法与中位数法的渐近偏倚，哪个更小？为什么？

**答案**：均值 $(3\theta^2-\theta)/N=(48-4)/64=.6875$；中位数 $-1.5\theta/N=-6/64=-.09375$。中位数法更小。$\theta=\sigma^2/\delta^2$ 是逆效应量，$\theta=4$ 表示效应较小；均值偏倚是 $\theta^2$ 阶，中位数是 $\theta$ 阶，故后者更稳。
</details>

<details>
<summary>自检 A　四种思路与四个类别</summary>

不看书，说出样本量确定的四种思路与四个类别，并各举一个使用场景。

**答案**：思路：精密度（CI 宽度/最大误差）、效能（差异真实存在时以期望概率检出）、再现性（同时控制效应与变异）、概率陈述（事件概率低于/高于预设值）。类别：估计（计划阶段算 n）、重新估计（期中用数据更新）、论证（在选定 n 下给保证度）、调整（方案修正/人群偏移后改 n）。场景：确证性试验常用效能分析；罕见病可用概率陈述；方案修正后用调整。
</details>

<details>
<summary>自检 B　2:1 分配</summary>

为什么 2:1 分配不会减少总样本量？在什么情况下可能值得用？

**答案**：总样本量 $N=(1+k)n_2$，而 $n_2\propto(1+1/k)$，故 $N\propto(k+1)^2/k$，在 $k=1$ 最小；$k=2$ 增加 12.5%。只有当需要更多试验组暴露、减少对照暴露、提高接受度等非统计理由时，才值得付出样本量代价。若两组方差不同，最优比是 $\sigma_1/\sigma_2$，也不是任意 2:1。
</details>

<details>
<summary>自检 C　90% CI 与 TOST</summary>

「90% CI 完全落在等效界内」的概率，与 TOST 的效能是同一个东西吗？为什么？

**答案**：不是。CI 概率陈述要求整段区间落入 $[\delta_L,\delta_U]$；TOST 效能是两条单侧检验同时拒绝的概率。在正态、等方差、大样本下二者近似相等，但一般不是同一个函数；书中的表述没有说明等价条件（第 105 条）。做样本量时必须明确用的是哪一种概率。
</details>

## 英汉术语

| English | 中文 | 读法 |
|---|---|---|
| sample size determination | 样本量确定 | 计划阶段选 n |
| sample size estimation | 样本量估计 | 保证期望效能等益处 |
| sample size re-estimation | 样本量重新估计 | 期中分析时更新 |
| sample size justification | 样本量论证 | 给出保证度 |
| sample size adjustment | 样本量调整 | 方案修正/人群偏移后 |
| precision analysis | 精密度分析 | 控制估计的最大误差 |
| power analysis | 效能分析 | 控制 II 类错误 |
| reproducibility analysis | 再现性分析 | 同时控制效应与变异 |
| probability statement | 概率陈述 | 事件概率的保证 |
| effect size | 效应量 | $\varepsilon/\sigma$ 或 $\Delta/\sigma$ |
| clinically meaningful difference | 临床有意义差异 | 不是任意小差异 |
| non-inferiority margin | 非劣效界值 | $\delta$ |
| equivalence limit | 等效性限度 | $\pm\delta$ 或 $[\delta_L,\delta_U]$ |
| equality hypothesis | 相等性假设 | 证明有差异 |
| superiority hypothesis | 优效性假设 | 证明优于对照 |
| allocation ratio | 分配比 | $k=n_1/n_2$ 或 $\rho=n_R/n_T$ |
| total sample size | 总样本量 | $N=(1+k)n_2$ |
| adjusted effect size | 调整效应量 | $\theta=\varepsilon/\sigma$ |
| derived endpoint | 派生终点 | 绝对/相对变化、应答率 |
| absolute change | 绝对变化 | $W_2-W_1$ |
| relative change | 相对变化 | $(W_2-W_1)/W_1$ |
| responder rate | 应答率 | 超过阈值的比例 |
| lognormal distribution | 对数正态分布 | 取对数后正态 |
| multi-stage adaptive design | 多阶段自适应设计 | 期中分析 + 设计修改 |
| interim analysis | 期中分析 | 试验中途的分析 |
| efficacy boundary | 疗效边界 | $\alpha_k$ |
| futility boundary | 无效边界 | $\beta_k$ |
| alpha spending | $\alpha$ 消耗 | 各阶段分配总 $\alpha$ |
| proceeding probability | 继续概率 | $\psi_k(t)$ |
| adjusted p-value | 校正 p 值 | $p(t;k)$ |
| protocol amendment | 方案修正 | 改变纳入/排除标准等 |
| sensitivity index | 敏感度指数 | $\Delta$，效应量变化 |
| moving target population | 移动目标人群 | 修正后人群偏移 |
| multi-regional trial | 多区域临床试验 | 区域一致性 |
| consistency criterion | 一致性准则 | $D_J/D_{\text{All}}>\rho$ |
| assurance probability | 保证概率 | 条件于总体显著的把握 |
| TOST | 两单侧检验 | 等效性官方方法 |
| confidence interval approach | 置信区间方法 | 90% CI 落入界内 |
| clinical trial simulation | 临床试验模拟 | 虚拟患者/预测模型 |

## 易错点（20 条）

1. **没定假设就套公式**：相等、非劣效、优效、等效的分位数与分母都不同。
2. **把 $n_2$ 当总样本量**：总样本量是 $(1+k)n_2$；$n_1=kn_2$。
3. **忘记分配比只进方差项**：$k$ 改变的是 $(1+1/k)$，不是效应量。
4. **非劣效/优效用 $z_{\alpha/2}$**：应为单侧 $z_\alpha$。
5. **等效性用 $z_\beta$**：应为 $z_{\beta/2}$。
6. **把 $\delta$ 当真实差异**：$\delta$ 是边界/临床有意义差异，$d$ 是规划假设。
7. **二分类套连续型方差**：应使用 $p(1-p)$ 项。
8. **事件发生时间忽略 $\sigma^2(\lambda)$**：风险率的方差项不能省。
9. **样本量用一个终点、分析用另一个**：主要终点必须在方案中预先指定。
10. **绝对差显著就宣布相对差显著**：终点翻译需要模型与独立证据。
11. **对数正态模型当万能**：$X,Y$ 的正态性是模型假定，不是自动成立。
12. **应答阈值 $c_1,c_2$ 事后挑**：阈值必须预先指定。
13. **照抄 (8.11)/(8.12) 的下标/符号**：$n_2^{-1}$、$\sigma_{\Delta R}^2$、$(d-\delta_1)^2$ 都有问题（第 96–98 条）。
14. **把 (8.23)/(8.24) 的求和到 $K$**：按阶段 $k$ 使用时应为 $k$（第 99 条）。
15. **把 $\alpha_2$ 当累积和阈值**：它是个体 p 值的第二阶段边界。
16. **不区分单侧/双侧 $\alpha$**：$\alpha_2=.0506$ 对应单侧 .025，不是单侧 .05（第 100 条）。
17. **把 $\beta=.9$ 当 II 类错误**：多区域例子中它表示 90% 效能（第 101 条）。
18. **方案修正只做「乘以一个系数」**：应基于效应量/方差模型或 8.7.3 的敏感度指数。
19. **把 90% CI 概率陈述当 TOST 效能**：二者一般不等（第 105 条）。
20. **把模拟当唯一解**：模拟给出「一个」解，预测模型的有效性才是关键。

## 原书问题记录（第 92–106 条）

92. **表 8.1 连续型非劣效分母丢平方**：译本表 8.1 写成 $\mu_2-\mu_1+\delta$；PDF 222 / 印刷 199 原表为 $(\mu_2-\mu_1+\delta)^2$。漏平方会把 $n$ 算成数倍。
93. **表 8.1 事件发生时间等效性分母丢负号**：译本写成 $(\delta|\lambda_2-\lambda_1|)^2$；PDF 原表为 $(\delta-|\lambda_2-\lambda_1|)^2$。
94. **表 8.1 表头/公式 OCR 伪影**：译本出现 “las for Sample Size Calcu ABLE 8”，式 (8.2) 与求解式夹带竖线/逗号；PDF 表头为 “TABLE 8.1 Formulas for Sample Size Calculation”。
95. **式 (8.4) 的 $\mu_\Delta$ 符号**：PDF 201 / 印刷 178 印 $(\mu_R-\mu_{\Delta R})-(\mu_T-\mu_{\Delta T})\ge\delta_1$，但 $X=\log(W_2-W_1)$ 的均值为 $\mu+\mu_\Delta$；与 (8.10)、(8.12) 的用法不一致，应读作加号。
96. **式 (8.11) 下标错误**：PDF 202 分母印 $n_T^{-1}+n_2^{-1}$（应为 $n_R^{-1}$），第一个方括号印 $\sigma_T^2+\sigma_{\Delta_R}^2$（应为 $\sigma_{\Delta_T}^2$）。
97. **式 (8.11) 分子方向与 (8.10) 相反**：PDF 202 印 $(\mu_T+\mu_{\Delta T})-(\mu_R+\mu_{\Delta R})+\delta_1$，而 (8.10) 的统计量为 $\bar x_R-\bar x_T+\delta_1$；效能应为 $(d+\delta_1)/SE$。
98. **式 (8.12) 的 $\sigma_1^2+\sigma_2^2$ 未定义，分母符号不一致**：PDF 203 用 $\sigma_1^2+\sigma_2^2$，8.3 节没有这两个符号；分母印 $(d-\delta_1)^2$，由 (8.10) 应得 $(d+\delta_1)^2$。$d=0$ 时看不出，$d\ne0$ 时差异数倍。
99. **式 (8.23)/(8.24) 求和上限为 $K$**：PDF 206 印 $\sum_{i=1}^{K}$；当 $w_{ki}=1$ 时 $T_k$ 与 $k$ 无关，且用到未观测的 $p_i$（$i>k$）；应为 $\sum_{i=1}^{k}$。
100. **两阶段示例 $\alpha_2$ 与单/双侧不一致**：PDF 208 取 $\alpha_1=.005,\beta_1=.40,\alpha_2=.0506$，公式给出 .025；若文中 5% 指单侧，$\alpha_2$ 应为 .1139。未写明单双侧。
101. **多区域示例 $\beta=.9$ 的记号冲突**：PDF 212 写 $\beta=.9$，但公式用 $z_{1-\beta}$；按字面代入得 $N_J/N=1.096$，按 90% 效能得 0.224。$\beta$ 与 power 混用。
102. **8.7.3 的 $\alpha$ 与 I 类错误 $\alpha$ 同名不同义**：PDF 216 的 $\alpha$ 是样本量调节指数，不是显著性水平；书中未换符号。
103. **8.1 节路线图交叉引用错误**：PDF 219 / 印刷 196 说 TOST 与 CI 的关系在 8.4 节；实际 8.4 是多阶段自适应设计，TOST/CI 在 8.7.4。
104. **8.7.2 的渐近等式过强**：PDF 215 写 $N^{-1}(3\theta^2-\theta)=3N^{-1}\theta^2\{1+o(1)\}$；作为恒等式不成立，只是首项近似。
105. **8.7.4 的「操作等价」未说明条件**：PDF 216–217 说 90% CI 与 TOST 在某些条件下操作等价，但未列出条件；CI 概率陈述与 TOST 效能函数一般不同。
106. **8.3.2 首句与均值公式的小误植**：PDF 202 首句 “under the ith treatment” 应为 “jth treatment”；$\bar x_{.j}=\frac1{n_j}=\sum x_{ij}$ 中的等号应为乘号。属排版级问题。

> 说明：第 92–106 条是本讲核对英文 PDF 后新增的记录；第 73–91 条见第 06、07 讲。第 92、93、95–101 条会影响数值或假设方向，不只是排版；第 94、106 条主要是排版/抽取问题；第 102–105 条是记号与表述问题。

## 复习验收清单（25 项）

- [ ] 能说出样本量确定的四种思路与四个类别；
- [ ] 能列出七类输入信息；
- [ ] 能写四个假设的原假设/备择与临床含义；
- [ ] 能从 (8.1)/(8.2) 推出 (8.3)；
- [ ] 能解释 $\theta=\varepsilon/\sigma$ 与 $n\propto1/\theta^2$；
- [ ] 能复述表 8.1 的三条记忆线（分位数、分母、方差）；
- [ ] 能默写连续型四个公式；
- [ ] 能默写二分类/事件发生时间的方差项；
- [ ] 能回答双侧改单侧约省 21%；
- [ ] 能解释 2:1 分配为何增加 12.5%；
- [ ] 能说明效应量假设必须有事前依据；
- [ ] 能写 $X,Y$ 的分布与六个假设 (8.4)–(8.9)；
- [ ] 能指出 (8.4) 的符号问题；
- [ ] 能写 (8.10)–(8.12) 并指出三处下标/符号问题；
- [ ] 能用 (8.12′) 做数值算例；
- [ ] 能写 (8.13)–(8.22) 的检验/效能/样本量；
- [ ] 能解释多阶段全局假设与 (8.25) 停止规则；
- [ ] 能写 (8.26)–(8.29) 的继续概率/错误率/校正 p；
- [ ] 能复算 $\alpha_1=.005,\beta_1=.40,\alpha_2=.0506\to.025$；
- [ ] 能说明 $\alpha_2$ 与单/双侧的关系；
- [ ] 能写敏感度指数 $\Delta$ 与 8.7.3 的调整式；
- [ ] 能写多区域 (8.30)–(8.32) 并复算 0.224；
- [ ] 能解释 $\beta=.9$ 的记号冲突；
- [ ] 能说明均值/中位数偏倚与 $\theta$ 的关系；
- [ ] 能指出第 92–106 条中的至少 5 条。

## 下一讲

**第 9 章　可重复性研究**（印刷 219–240 / PDF 242–263，译本 `chapter16.html`）。第 8 章回答「需要多少人」，第 9 章回答「同样的研究能不能再做出来、结果能不能被相信」。预习时先回看第 1 章关于实质证据与可重复性的定义，并带着一个问题读：**样本量、显著性水平与可重复性之间是什么关系？**
