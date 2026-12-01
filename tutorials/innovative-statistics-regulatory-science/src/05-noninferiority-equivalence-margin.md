# 第 5 章　非劣效性/等效性界值

> 第 3 章把「检验什么」与「用哪种推断语言」拆开，第 4 章说明「换终点会换掉效应量、方差与界值」。第 5 章接着追问：**非劣效界值 M 到底应该定多大？** 这个 M 不是一个可以随手填的百分比；它同时决定了样本量、检验效能、I 类错误、以及「一个劣质产品被错误接受」的概率。作者在 5.4 节把经典方法、FDA 的 M1/M2、Chow–Shao 的 M3/M4 与两种替代 M5/M6 放在一起；5.5 节再把「申办方想放宽、FDA 想收紧」的冲突量化成四个风险准则（SSR、RED、RR、TERI）。
>
> 本章印刷 123–152 / PDF 146–175，译本 `chapter12.html`；没有随章 Appendix。原书有 19 幅图（Figures 5.1–5.19）与 4 张表（Tables 5.1–5.4）。本讲只重画 **3 幅教学图**，其余以表格转录、公式复算与文字说明为主。原书没有随书数据或程序；`code/chapter-05.R` 是教学实现，不是原书代码/SAS 输出。

**建议分三遍读**：第一遍读 5.1–5.3（非劣效与等效的关系、监管要求、保留率 r）；第二遍读 5.4（五种界值算法与表 5.3/5.4 的算例）；第三遍读 5.5（四个风险准则、5.5.4 的数值示例）。5.5.2 的连续终点公式是本讲数学密度最高的一段；第一次只需抓住「SSR 是样本量比、RED 是效能差、RR 是错误宣称相似的风险、TERI 是 I 类错误膨胀」四句话。

**图号提醒**：本讲的**图 5.1–5.3 是教程重画的教学图**，与原书 Figure 5.1–5.3 不对应。原书 Figure 5.1 是 NI/等效/优效的关系示意，Figure 5.2 是三类假设，Figure 5.3 是 T/C/P/M 的关系；本讲用图 5.1 的「判定尺」重画这三者，用图 5.2/5.3 重画样本量与界值、界值方法的比较。原书其余 16 幅图（5.4–5.19 的 SSR/RED/RR/TERI 曲线）不复制，只引用其结论并注明页码。

## 学习目标

学完这一讲，你应该能：

1. 说出非劣效试验与等效试验的区别，解释「非劣效是单侧等效检验」与闭合检验（closed testing）的含义；
2. 写出非劣效假设 $H_0:C-T>M$ 与 $H_a:C-T<M$，并说明拒绝 H0 后为何可以继续检验优效性而不付多重性代价；
3. 从表 5.1 读出「界值越窄，样本量越大」以及非劣效/等效样本量的差异；
4. 说出 ICH E10 的两条标准（优效于安慰剂的能力、适当保守）与 FDA 2010 草案指南的固定界值法/合成法；
5. 定义保留率 $r=(T-P)/(C-P)$，推导 $M=r(C-P)$，并说明 $r=0.5$ 与 $r=0.2$ 的经验用法；
6. 写出 FDA 的 $M_1=C-P$ 与 $M_2=(1-\delta_0)M_1$，其中 $\delta_0=1-r=(C-T)/(C-P)$；
7. 写出 Chow–Shao 的 $M=\frac{\lambda}{1+\lambda}(C-P)$、$\lambda=r/(1-r)$，以及 $M_3=M_1-(z_{1-\alpha}+z_\beta)SE_{C-T}$、$M_4=rM_3$；
8. 写出替代方法 $M_5=C_U-C_L$ 与 $M_6=rM_1$，其中 $r=1-C_L/C_U$；
9. 复算表 5.3 的均值/SD/min/max，并解释表 5.4 的 8 个界值为什么不能全部由同一套 $r$ 复现；
10. 定义四个风险准则：SSR、RED、RR、TERI，并说出各自的分母与「越大越危险」的方向；
11. 写出连续终点的相似性假设 $H_0:|\epsilon|\ge\delta$、拒绝域、效能与样本量近似 $n_R=(z_\alpha+z_{\beta/2})^2\sigma^2(1+1/\kappa)/(\delta-|\epsilon|)^2$；
12. 写出 $SSR$、$\lambda_M$、$RED^\beta$、$RR^\beta$ 的近似式，并解释 $\lambda\to\infty$ 时的收敛；
13. 读懂 5.5.4 的示例，指出 $n=274$、$n=200$ 的效能声明与 $SSR=9$ 不能由给定参数直接复算，并说明 $\epsilon=-0.5$ 属于 5.5.3 而非 5.5.4；
14. 识别本章的原书问题：表 5.1 等效列的 9% 膨胀、表 5.4 的 M3/M4/M6 算术、保留率 r 的定义混乱、5.5.4 的参数越界。

## 先修检查

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 单侧检验与 $z_\alpha$ | 第 01、03 讲 | 非劣效默认单侧；$\alpha=5\%$ 时 $z_{0.95}=1.645$，单侧 2.5% 时 $z_{0.975}=1.96$ |
| 等效检验 TOST | 第 03 讲 3.4 | 两个单侧检验，各自 5%（合起来对应 90% CI） |
| 非劣效界值 | 第 02 讲 2.4.3、第 04 讲 | H0 把「差到不可接受」放在原假设一侧 |
| 二分类样本量 | 第 02 讲 2.5、第 04 讲 4.4 | $n$ 与 $p(1-p)$ 成正比、与界值平方成反比 |
| 置信区间与假设检验的对偶 | 第 03 讲 3.2–3.3 | 单侧 5% 检验 ↔ 95% 单侧下限；双侧 5% ↔ 90% CI |
| 非中心 t 分布 | 第 03 讲 Appendix | 效能计算用非中心 t；大样本近似为正态 |
| 固定界值法 vs 合成法 | 第 04 讲 4.4.2、本讲 5.4.3 | 固定界值：预先指定 M；合成：把历史对照效应与当前试验合并 |
| 生物类似药 | 第 02 讲 2.2–2.3 | 相似性界值（similarity margin）与等效界值的监管语境 |

**术语约定**：本讲把 **non-inferiority margin** 译「非劣效性界值」，**equivalence limit** 译「等效性限度」，**similarity margin** 译「相似性界值」，**retention ratio** 译「保留率」。原书把 $M$ 同时用作 NI 界值、等效限度与优效界值（5.2.1 假设三者相同）；读公式时要先确认 M 的语境。

## 5.1 引言：为什么需要非劣效试验

（印刷 123–124 / PDF 146–147）

当已有获批且有效的标准治疗（阳性对照 C）时，让患者随机到安慰剂组可能违反伦理。此时常用**阳性对照试验**：不设安慰剂，直接比较新治疗 T 与 C。试验目标不是证明 T 优于 C，而是证明 T **不劣于** C——即 T 相对 C 的效应不低于某个预先指定的非劣效界值 M。

作者列出六类开发非劣效疗法的理由：

1. 毒性更小；
2. 安全性更好；
3. 给药更方便；
4. 费用更低；
5. 生活质量更好；
6. 提供有临床获益的替代选择（仿制药、生物类似药）。

这些理由的共同结构是：**T 可能在疗效上不优于 C，但在其他维度更好**。若监管只接受优效性试验，这类产品永远无法上市；非劣效试验提供了另一条证据路径。

### 5.1.1 非劣效与等效的语言

作者在 5.2.1 给出三者关系（原书 Figure 5.1/5.2）：

- 若 $\mu_T<\mu_S-M$：T 劣效；
- 若 $\mu_S-M\le\mu_T$：T 非劣效；
- 若 $\mu_S-M<\mu_T<\mu_S+M$：T 等效；
- 若 $\mu_T>\mu_S+M$：T 优效。

因此：

- **非劣效**只要求 T 不落在「劣效区」；
- **等效**要求 T 落在两侧都受限的区间内；
- **优效**要求 T 超过上界。

非劣效检验是**单侧等效检验**：它只控制「T 比 C 差超过 M」这一侧的错误。等效检验则需要同时控制两侧，通常用 TOST（第 03 讲）。作者强调：一旦非劣效成立，可以继续检验优效性而不付多重性代价，因为这是一个**闭合检验程序**（closed testing procedure）：非劣效假设是优效假设的子集，先拒绝父假设，再检验子假设，整体 I 类错误仍受控。

**教学评注**：闭合检验的论证依赖「非劣效与优效的假设嵌套」。如果优效性检验使用了不同的终点、不同的分析集或不同的 α，这个论证就不自动成立；读监管文件时要看它是否明确把优效检验放在同一 testing family 内。

### 5.1.2 教学图：三类结论的判定尺

图 5.1 把 5.1.1 的四种关系画成一条数轴：$d=\mu_T-\mu_S$ 向右表示 T 更好；$[-M,M]$ 是等效带，$d<-M$ 是劣效区，$d>M$ 是优效区。拖动 M 与 d，读数会同时给出「等效/非劣效/优效」三个判定。**这是教学图，不是原书图片的复制；原书 Figure 5.1 是文字示意图，本图据 5.2.1 的定义重绘。**

```html
<div class="viz" data-viz id="viz-05-ruler">
  <div class="viz-head">
    <p class="viz-title">图 5.1　非劣效/等效/优效的判定尺（据 5.2.1 重绘）</p>
    <p class="viz-sub">横轴 d=µT−µS，向右表示 T 更好；M 是界值。绿色带 [−M,M] 为等效区，左侧红色为劣效区，右侧蓝色为优效区。拖动 M 与 d 观察三种判定如何重叠。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v5r-m">界值 M</label>
        <input type="range" id="v5r-m" min="0.05" max="0.40" step="0.01" value="0.20">
        <span class="ctl-val" id="v5r-m-val">0.20</span>
      </div>
      <div class="ctl">
        <label for="v5r-d">观测差 d=µT−µS</label>
        <input type="range" id="v5r-d" min="-0.50" max="0.60" step="0.01" value="0.05">
        <span class="ctl-val" id="v5r-d-val">0.05</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v5r-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v5r-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v5r-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var mIn = document.getElementById("v5r-m");
    var dIn = document.getElementById("v5r-d");
    var mVal = document.getElementById("v5r-m-val");
    var dVal = document.getElementById("v5r-d-val");
    var read = document.getElementById("v5r-readout");

    function draw() {
      var M = +mIn.value;
      var d = +dIn.value;
      mVal.textContent = M.toFixed(2);
      dVal.textContent = d.toFixed(2);

      var chart = new P.Chart(host, {
        height: 230,
        margin: { top: 40, right: 26, bottom: 52, left: 56 },
        xDomain: [-0.5, 0.6], yDomain: [0, 1],
        xTicks: 6, xTickValues: [-0.5, -0.25, 0, 0.25, 0.5],
        yTickValues: [], yGrid: false,
        xFormat: function (v) { return (v > 0 ? "+" : "") + v.toFixed(2); },
        yFormat: function () { return ""; },
        xLabel: "d = µT − µS（相对阳性对照 C 的差）"
      });
      chart.setScales().axes();

      chart.rect(-0.5, 0, 0.5 - M, 1, { color: "var(--series-4)", opacity: 0.14 });
      chart.rect(-M, 0, 2 * M, 1, { color: "var(--series-2)", opacity: 0.16 });
      chart.rect(M, 0, 0.6 - M, 1, { color: "var(--series-1)", opacity: 0.13 });

      chart.vline(-M, { color: "var(--series-4)", dash: "5 4" });
      chart.vline(M, { color: "var(--series-1)", dash: "5 4" });

      chart.text(chart.x(-0.5 + (0.5 - M) / 2), chart.y(0.55), "劣效", {
        anchor: "middle", size: 14, weight: 650, color: "var(--ink)"
      });
      chart.text(chart.x(0), chart.y(0.55), "等效", {
        anchor: "middle", size: 14, weight: 650, color: "var(--ink)"
      });
      chart.text(chart.x(M + (0.6 - M) / 2), chart.y(0.55), "优效", {
        anchor: "middle", size: 14, weight: 650, color: "var(--ink)"
      });

      chart.text(chart.x(-M) + 4, chart.y(1) - 8, "C−M", {
        anchor: "start", size: 10.5, color: "var(--series-4)"
      });
      chart.text(chart.x(M) - 4, chart.y(1) - 8, "C+M", {
        anchor: "end", size: 10.5, color: "var(--series-1)"
      });

      chart.line([[d, 0.06], [d, 0.22]], { color: "var(--ink)", width: 2 });
      chart.dots([[d, 0.06]], { color: "var(--ink)", r: 5.5 });
      chart.text(chart.x(d), chart.y(0.88), "d=" + d.toFixed(2), {
        anchor: "middle", size: 10.5, weight: 600, color: "var(--ink)"
      });

      var zone = d < -M ? "劣效区" : (d > M ? "优效区" : "等效区");
      var noninf = d >= -M ? "是" : "否";
      var eq = (d >= -M && d <= M) ? "是" : "否";
      read.innerHTML =
        "<span class='k'>M</span><b>" + M.toFixed(2) + "</b>；" +
        "<span class='k'>d</span><b>" + d.toFixed(2) + "</b>；" +
        "<span class='k'>位置</span><b>" + zone + "</b>。" +
        "非劣效（d≥−M）？<b>" + noninf + "</b>；" +
        "等效（−M≤d≤M）？<b>" + eq + "</b>；" +
        "优效（d>M）？<b>" + (d > M ? "是" : "否") + "</b>。" +
        "<br><span class='k'>读法</span>非劣效只排除左侧的劣效区；它不要求 d 落在等效带内，也不要求 d>M。d 恰好等于 −M 或 M 时按边界处理（本图把边界算入等效带）。";
    }

    mIn.addEventListener("input", draw);
    dIn.addEventListener("input", draw);
    document.getElementById("viz-05-ruler").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

## 5.2 非劣效性、等效性与优效性

（印刷 124–127 / PDF 147–150）

### 5.2.1 三类假设

原书 Figure 5.2 把三类假设画在一起。用 $M$ 表示三者共同的界值，且假设「$\mu_S$ 右侧为改善」：

$$
H_0^{\text{NI}}:\mu_T<\mu_S-M
\quad\text{vs}\quad
H_a^{\text{NI}}:\mu_T>\mu_S-M, \tag{T5.1}
$$

$$
H_0^{\text{EQ}}:|\mu_T-\mu_S|\ge M
\quad\text{vs}\quad
H_a^{\text{EQ}}:|\mu_T-\mu_S|<M, \tag{T5.2}
$$

$$
H_0^{\text{SUP}}:\mu_T\le\mu_S+M
\quad\text{vs}\quad
H_a^{\text{SUP}}:\mu_T>\mu_S+M. \tag{T5.3}
$$

非劣效的 H0 是「T 比 C 差至少 M」；等效的 H0 是「T 与 C 的差至少 M（任一方向）」；优效的 H0 是「T 没有比 C 好出 M」。三者不是同一个检验的三种说法，而是三个嵌套/交叉的假设。

**方向提醒**：如果「$\mu_S$ 左侧为改善」（例如血压、肿瘤大小），所有不等号方向要整体翻转。原书 5.2.1 明确提醒了这一点；读文献时先确认「数值越大越好还是越小越好」。

### 5.2.2 表 5.1：界值对样本量的影响

原书用二分类应答终点说明界值与样本量的关系。**表 5.1**（印刷 126 / PDF 149）转录如下（括号内为总样本量）：

| $\mu_T=\mu_S$ | 界值/等效限度 | 非劣效检验（单侧 5%） | 等效检验（双侧 5%） |
|---|---:|---:|---:|
| 90% | 8% | 174 (348) | 241 (482) |
| 90% | 10% | 112 (224) | 155 (310) |
| 80% | 12% | 138 (276) | 191 (382) |
| 80% | 15% | 88 (176) | 122 (244) |
| 70% | 15% | 116 (232) | 160 (320) |
| 70% | 20% | 65 (130) | 90 (180) |

读法：

- 界值从 8% 放宽到 10%，NI 样本量从 174 降到 112（约 36% 减少）；界值越窄，样本量越大。
- 同一行中，等效检验的样本量总是大于非劣效（例如 8% 行：241 vs 174）。因为等效要控制两侧，临界值从 1.645 增到 1.96。
- 表中 NI 列可用标准单侧公式复算：
$$
n_{\text{组}}=\frac{(z_{0.95}+z_{0.80})^2\,2p(1-p)}{\delta^2}. \tag{T5.4}
$$
代入 $p=0.9,\delta=0.08$：$6.183\times0.18/0.0064=173.9$，与 174 一致。
- 等效列若用标准双侧公式
$$
n_{\text{组}}=\frac{(z_{0.975}+z_{0.80})^2\,2p(1-p)}{\delta^2}, \tag{T5.5}
$$
$p=0.9,\delta=0.08$ 得 220.7，书表却是 241；六行比值都在 1.09–1.10。**书表没有说明这 9%–10% 的膨胀因子**，所以等效列不能由文中给出的公式逐格复算（原书问题第 61 条）。

**关于 FDA 的 2.5%**：5.2.2 末段说 FDA 要求非劣效检验基于「5% 双侧检验的一侧」，然后说「等价于 5% 单侧检验」，又说「应使用 2.5% 的单侧水平」。三句话自相矛盾：5% 双侧检验的一侧是 **2.5% 单侧**，不是 5% 单侧。正确的监管口径是：非劣效单侧 α=2.5%，对应 $z_{0.975}=1.96$；若用 5% 单侧（1.645），样本量会偏小、I 类错误会偏大。这是原书问题第 70 条，也是本章最容易被误读的一段。

### 5.2.3 教学图：界值与样本量

图 5.2 把表 5.1 的连续版本画出来：固定应答率 $p$，拖动界值 δ，比较非劣效（单侧 5%）与等效（双侧 5%）的每组样本量。两条曲线都随 δ 增大而下降；等效曲线始终在上方，因为临界值从 1.645 增到 1.96。**这是教学图，不是原书图片的复制；曲线按式 (T5.4)/(T5.5) 计算。**

```html
<div class="viz" data-viz id="viz-05-nsize">
  <div class="viz-head">
    <p class="viz-title">图 5.2　界值越窄，样本量越大（据表 5.1 重绘）</p>
    <p class="viz-sub">纵轴是每组所需样本量；横轴是界值 δ。p 固定为所选应答率。实线为非劣效（单侧 5%），虚线为等效（双侧 5%）；虚线始终在上方。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v5n-p">共同应答率 p</label>
        <select id="v5n-p">
          <option value="0.90">0.90</option>
          <option value="0.80">0.80</option>
          <option value="0.70">0.70</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v5n-d">界值 δ</label>
        <input type="range" id="v5n-d" min="0.08" max="0.20" step="0.005" value="0.08">
        <span class="ctl-val" id="v5n-d-val">0.08</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v5n-fig" class="chart-scroll"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>非劣效：单侧 5%</span>
      <span class="item"><span class="swatch dash" style="color:var(--series-2);background:none;border-top:2px dashed var(--series-2)"></span>等效：双侧 5%</span>
    </div>
    <div class="viz-readout prose" id="v5n-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v5n-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var pIn = document.getElementById("v5n-p");
    var dIn = document.getElementById("v5n-d");
    var dVal = document.getElementById("v5n-d-val");
    var read = document.getElementById("v5n-readout");
    var Z95 = 1.6448536269514722;
    var Z975 = 1.9599639845400545;
    var Z80 = 0.8416212335729143;

    function nNI(p, d) { return Math.pow(Z95 + Z80, 2) * 2 * p * (1 - p) / (d * d); }
    function nEQ(p, d) { return Math.pow(Z975 + Z80, 2) * 2 * p * (1 - p) / (d * d); }

    function draw() {
      var p = +pIn.value;
      var d = +dIn.value;
      dVal.textContent = d.toFixed(3);
      var xs = [];
      for (var k = 0; k <= 26; k++) xs.push(0.08 + 0.005 * k);

      var chart = new P.Chart(host, {
        height: 320,
        margin: { top: 30, right: 34, bottom: 54, left: 68 },
        xDomain: [0.08, 0.21], yDomain: [0, 560],
        xTicks: 7, yTicks: 6,
        xFormat: function (v) { return (100 * v).toFixed(0) + "%"; },
        yFormat: function (v) { return v.toFixed(0); },
        xLabel: "界值 δ（应答率差的百分点）", yLabel: "每组样本量 n"
      });
      chart.setScales().axes();

      var niPts = xs.map(function (x) { return [x, nNI(p, x)]; });
      var eqPts = xs.map(function (x) { return [x, nEQ(p, x)]; });
      chart.line(niPts, { color: "var(--series-1)", width: 2.4 });
      chart.line(eqPts, { color: "var(--series-2)", width: 2.2, dash: "7 5" });
      chart.vline(d, { color: "var(--line-strong)", dash: "4 4" });
      chart.dots([[d, nNI(p, d)], [d, nEQ(p, d)]], { color: "var(--ink)", r: 4.5 });

      var n1 = nNI(p, d), n2 = nEQ(p, d);
      read.innerHTML =
        "<span class='k'>p</span><b>" + p.toFixed(2) + "</b>；" +
        "<span class='k'>δ</span><b>" + (100 * d).toFixed(1) + "%</b>。" +
        "非劣效每组 <b>" + Math.ceil(n1) + "</b>（总 " + Math.ceil(2 * n1) + "）；" +
        "等效每组 <b>" + Math.ceil(n2) + "</b>（总 " + Math.round(2 * n2) + "）；" +
        "等效/非劣效 <b>" + (n2 / n1).toFixed(2) + "</b>。" +
        "<br><span class='k'>对照</span>表 5.1 的非劣效列可由本曲线复算；等效列比本曲线高约 9%，书未说明原因（原书问题第 61 条）。";
    }

    pIn.addEventListener("change", draw);
    dIn.addEventListener("input", draw);
    document.getElementById("viz-05-nsize").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

**读图提示**：把 δ 从 8% 拖到 4%，样本量大约变四倍；把 p 从 0.9 换到 0.7，$p(1-p)$ 从 .09 变 .21，样本量约变 2.3 倍。两条曲线之间的距离由临界值决定，与 p、δ 无关。

## 5.3 非劣效假设与有临床意义的界值

（印刷 127–130 / PDF 150–153）

### 5.3.1 监管要求：ICH E10 与 FDA 2010

**ICH E10（2000）**要求界值的选择同时基于统计推理与临床判断，并满足两条标准：

- **标准 1**：能够声称 T 非劣效于 C，且优效于安慰剂（即使试验中没有安慰剂）；
- **标准 2**：界值应适当保守，把证据的不确定性考虑在内。

由此得到两个约束：

1. 固定 M（不依赖任何参数的 M）很少能满足标准 1；
2. M 不应大于阳性对照在安慰剂对照试验中**可被稳定预期的最小效应**。

**FDA 2010 草案指南**与 ICH E10 原则相似，但给出更具体的设计/统计细节，并推荐两种基于历史数据的方法：

- **固定界值法**（fixed margin method，也称两个置信区间法）：从历史试验估计 C 相对 P 的效应，预先指定一个小于该效应的 M；
- **合成法**（synthesis method）：把当前 NI 试验中 T 相对 C 的效应，与历史试验中 C 相对 P 的效应荟萃估计合并，推断「如果当前试验有安慰剂，P 的效果会是多少」。

固定界值法的关键是**恒定性假设**（constancy assumption）：历史试验中的 C 效应能否在当前试验中重现。若当前试验的人群、背景治疗、诊断标准、C 的剂量/依从性与历史不同，M1 就不能直接搬用。合成法看似更「数据驱动」，但它把两组不同来源的数据当成同一次随机试验，依赖更强的可交换性假设。

### 5.3.2 假设的方向与 T/C/P/M 关系

设 T、C、P 分别为试验治疗、阳性对照与安慰剂；M 为有临床意义的界值。原书 Figure 5.3(a–c) 画出 T/C/P/M 的关系。若「C 的右侧为改善」，则：

- T 落在 $(C-M,C+M)$：T 与 C 等效；
- T 落在 $C-M$ 左侧（$T<C-M$，即 $C-T>M$）：T 劣效；
- T 落在 $C-M$ 右侧（$C-T<M$）：T 非劣效。

于是非劣效假设可写为

$$
H_0:C-T>M\quad\text{vs}\quad H_a:C-T<M. \tag{5.0}
$$

拒绝 H0 即宣称 $C-T<M$：T 与 C 的差小于临床可接受边界。

若 T 非劣于 C 且优效于 P，则还需

$$
T-C>-M\quad\text{且}\quad T-P>\delta,\qquad M\ge\delta. \tag{T5.6}
$$

这就是 Figure 5.3(b–c) 的信息：非劣效只保证 T 不差于 C 太多；要同时保证 T 优于 P，需要另一个优效性界值 $\delta$，且 $M\ge\delta$。

### 5.3.3 保留率 r

Hung et al. (2003) 定义**保留率**：

$$
r=\frac{T-P}{C-P}. \tag{T5.7}
$$

它表示 T 相对安慰剂的效应占 C 相对安慰剂效应的比例，$0<r<1$。在最不利情形，取 $M=\delta=T-P$，于是

$$
r=\frac{T-P}{C-P}=\frac{M}{C-P}
\quad\Longrightarrow\quad
M=r(C-P). \tag{T5.8}
$$

Jones et al. (1996) 建议 $r=0.5$；$r=0.2$ 则常被当作「没有临床判断或统计推理时」的默认值。**注意**：$r=0.5$ 意味着 M 只保留 C 效应的一半，$r=0.2$ 意味着只保留 20%；数字越小，界值越窄、样本量越大、监管越保守。作者对「不做论证就用 0.2」持批评态度。

## 5.4 非劣效界值的选取方法

（印刷 130–135 / PDF 153–158）

### 5.4.1 经典方法

经典方法按药物性质、目标人群与终点类型给出固定限度。**表 5.2**（印刷 124 / PDF 153）转录：

| 参照药应答率 | 等效性限度 |
|---|---:|
| 50%–80% | ±20% |
| 80%–90% | ±15% |
| 90%–95% | ±10% |
| >95% | ±5% |

例如治愈率终点，若参照药治愈率 >95%，5% 以内的差被视为不重要。这张表是**外部预设**的限度，不随当前试验数据变化；它适合某些外用抗真菌药等不被吸收入血的药物，但不能直接套到所有适应症。

### 5.4.2 FDA 的 M1 与 M2

FDA 2010 草案指南建议考虑两个界值：

$$
M_1=C-P, \tag{5.1}
$$

$$
M_2=(1-\delta_0)M_1=(1-\delta_0)(C-P), \tag{5.2}
$$

其中

$$
\delta_0=1-r=1-\frac{T-P}{C-P}=\frac{C-T}{C-P}.
$$

$M_1$ 是阳性对照相对安慰剂的**全部效应**；$M_2$ 是扣掉「T 相对 C 的差」后剩下的部分。若 T 接近 C（$C-T$ 小），$\delta_0$ 小，$M_2$ 接近 $M_1$，界值更宽；若 T 明显差于 C，$M_2$ 变小，界值更窄。

**关键恒等式**：若用 $r=(T-P)/(C-P)$，则 $M_2=r(C-P)$。这与 5.3.3 的 $M=r(C-P)$ 一致。**不要把 $r$ 与 $\delta_0$ 混用**：$r$ 是保留率，$\delta_0=1-r$ 是损失比例；$M_2=(1-\delta_0)M_1$ 与 $M_2=rM_1$ 是同一个式子。

### 5.4.3 Chow–Shao 的 M3 与 M4

Chow 和 Shao（2006）把非劣效界值写成

$$
M=\frac{\lambda}{1+\lambda}(C-P),\qquad
\lambda=\frac{r}{1-r}. \tag{T5.9}
$$

并考虑 $C-P$ 的抽样变异，提出

$$
M_3=M_1-(z_{1-\alpha}+z_\beta)SE_{C-T}
=C-P-(z_{1-\alpha}+z_\beta)SE_{C-T}, \tag{5.3}
$$

其中 $SE_{C-T}$ 是 $\hat C-\hat T$ 的标准误，且假设

$$
SE_{C-P}\approx SE_{T-P}\approx SE_{C-T}. \tag{T5.10}
$$

类似地，

$$
M_4=rM_3
=r\left\{C-P-(z_{1-\alpha}+z_\beta)SE_{C-T}\right\}
=\left(1-\frac{1}{1+\lambda}\right)M_3. \tag{5.4}
$$

> **原书问题（第 72 条）**：5.4.3 说「若 $0<r\le1$，则 $0<\lambda\le1/2$」。但 $\lambda=r/(1-r)$ 在 $r\to1$ 时趋于无穷；$\lambda\le1/2$ 只在 $r\le1/3$ 时成立。正确的表述是「若 $0<r\le1/3$，则 $0<\lambda\le1/2$」；或者直接删掉这个上界。这个错误会让读者误以为 $r$ 可以接近 1 而 $\lambda$ 仍很小。

### 5.4.4 替代方法 M5 与 M6

设 $C_L,C_U$ 为 C 相对 P 的最小/最大效应。若 T 的效应落在 $(C_L,C_U)$ 内，认为 T 等效于 C 且优效于 P。考虑最不利情形：C 的效应在 $C_U$，T 的效应在 $C_L$，则定义

$$
M_5=\hat C_U-\hat C_L. \tag{5.5}
$$

另外，用观测数据估计 $\delta_0$：

$$
\hat\delta_0=\frac{\bar C-\bar T}{\bar C-\bar P}
=1-\frac{\hat T-\hat P}{\hat C-\hat P}
=1-\frac{\hat C_L}{\hat C_U}.
$$

于是

$$
M_6=rM_1=\left(1-\frac{\hat C_L}{\hat C_U}\right)(\hat C-\hat P). \tag{5.6}
$$

**读法**：M5 是「历史对照效应的全距」，M6 是把「最不利的保留率」乘上 M1。M5 通常比 M6 宽；M6 更保守，但依赖 $C_L/C_U$ 的估计。

### 5.4.5 表 5.3/5.4：算例

**表 5.3**（印刷 133 / PDF 156）汇总 10 项历史研究的 C 治愈率、P 治愈率与差值：

| 阳性对照 | 年份 | N | C 治愈率 | P 治愈率 | C−P |
|---|---|---:|---:|---:|---:|
| C1 | 1984 | 279 | 63.1% | 7.3% | 55.8% |
| | 1985 | 209 | 60.2% | 4.0% | 56.2% |
| C2 | 1986 | 101 | 60.0% | 14.0% | 46.0% |
| C3 | 1986 | 100 | 70.0% | 13.3% | 56.7% |
| | 1986 | 108 | 55.1% | 13.6% | 41.5% |
| | 1986 | 90 | 66.0% | 18.6% | 47.4% |
| | 1988 | 137 | 58.7% | 17.6% | 41.1% |
| C4 | 1982 | 203 | 60.2% | 20.5% | 39.7% |
| | 1986 | 88 | 60.0% | 16.7% | 43.3% |
| | 1988 | 97 | 60.9% | 17.6% | 43.3% |
| 均值 | | | 61.4% | 14.3% | 47.1% |
| SD | | | 4.1% | 5.2% | 6.7% |
| 最小 | | | 55.1% | 4.0% | 39.7% |
| 最大 | | | 70.0% | 20.5% | 56.7% |

由表 5.3：

$$
M_1=C-P=61.4\%-14.3\%=47.1\%.
$$

若取 $r=0.3$（即保留 30% 的 C 效应），

$$
M_2=rM_1=0.3\times47.1\%=14.1\%.
$$

若取 $C_L=39.7\%$、$C_U=56.7\%$，则

$$
M_5=56.7\%-39.7\%=17.0\%,
$$

$$
r=1-\frac{C_L}{C_U}=1-\frac{39.7}{56.7}=0.300,\qquad
M_6=rM_1=0.300\times47.1\%=14.1\%.
$$

**表 5.4**（印刷 134 / PDF 157）转录书中的汇总：

| 方法 | 书中的界值 |
|---|---:|
| 经典方法 | 20.0% |
| Hung 等 $r=0.5$ 建议 | 23.1% |
| FDA 的 M1 | 47.1% |
| FDA 的 M2（$r=0.3$） | 14.1% |
| Chow–Shao 的 M3 | 27.7% |
| Chow–Shao 的 M4 | 21.0% |
| 所提议的 M5 | 17.0% |
| 所提议的 M6 | 15.1% |

**逐项复算与不一致**（R 输出第 4 节）：

- $M_1=47.1\%$：✓。
- $M_2=.3\times47.1=14.1\%$：✓（按 $r=.3$）。但正文写「retention rate 70%（$\delta_0=1-r=0.3$），则 $r=0.3$」：70% 保留率对应 $r=.7$，不是 .3。这是原书问题第 67 条。
- $M_3=47.1-(1.96+0.84)\times6.7=28.3\%$，书印 27.7%：差 0.6 个百分点（第 62 条）。
- $M_4=(1-1/(1+\lambda))M_3$，$\lambda=.3/.7=.4286$，得 $0.3\times27.7=8.3\%$；书印 $0.76\times27.7=21.0\%$。只有把 $r$ 取 .76 才得 21.0；前文却说 $r=.3$（第 63 条）。
- $M_5=17.0\%$：✓。
- $M_6$ 按 $r=1-39.7/56.7=.300$ 得 14.1%；书用 .32 得 15.1%。$39.7/56.7=.700$，不是 .68；.32 不能由这组数得到（第 64 条）。
- Hung $r=.5$：$0.5\times47.1=23.55\%$，书印 23.1%（第 65 条）。
- 表 5.4 八个数排序为 14.1,15.1,17.0,20.0,21.0,23.1,27.7,47.1，中位数 $20.5\%$，书称 21%（第 66 条）。

**教学评注**：这张表的目的不是让读者背八个数，而是让读者看到「同一组历史数据、不同 r/λ 定义与不同保守化方式，会给出 14%–47% 的界值」。书中的算术不一致恰好说明：**界值不是算出来的真值，而是一个带假设的选择**。审阅时要把每个 M 的公式、r 的定义、SE 的来源、是否乘了 $z_\beta$ 都写清楚；否则「21%」与「27.7%」的差别无法解释。

### 5.4.6 教学图：八种界值的比较

图 5.3 把表 5.4 的八个界值画成条形图，并用竖线标出「按公式复算」的值。读者可以一眼看到：M1 最宽（47.1%），M2/M4/M6 最窄（8.5%–14.1%），M3/M5/Hung 在 17%–28% 之间。**这是教学图，不是原书图片的复制；条形值取自表 5.4，复算值来自本讲 R 输出。**

```html
<div class="viz" data-viz id="viz-05-margins">
  <div class="viz-head">
    <p class="viz-title">图 5.3　八种界值方法的比较（据表 5.4 重绘）</p>
    <p class="viz-sub">条形为书中的界值；小圆点为按公式复算的值（仅在与书值明显不同时标注）。M4 的书值 21.0 大致对应 r=.74–.76，与 M2 的 r=.3 不同；M6 的书值 15.1 需要 r=.32，而表 5.3 给出 .30。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v5m-r">保留率 r</label>
        <input type="range" id="v5m-r" min="0.20" max="0.80" step="0.01" value="0.30">
        <span class="ctl-val" id="v5m-r-val">0.30</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v5m-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v5m-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v5m-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var rIn = document.getElementById("v5m-r");
    var rVal = document.getElementById("v5m-r-val");
    var read = document.getElementById("v5m-readout");
    var M1 = 47.1, SD = 6.69;
    var Z975 = 1.9599639845400545;
    var Z80 = 0.8416212335729143;
    var book = [
      { name: "经典", v: 20.0 },
      { name: "Hung", v: 23.1 },
      { name: "M1", v: 47.1 },
      { name: "M2", v: 14.1 },
      { name: "M3", v: 27.7 },
      { name: "M4", v: 21.0 },
      { name: "M5", v: 17.0 },
      { name: "M6", v: 15.1 }
    ];

    function draw() {
      var r = +rIn.value;
      rVal.textContent = r.toFixed(2);
      var M3c = M1 - (Z975 + Z80) * SD;
      var M2c = r * M1;
      var M4c = r * M3c;
      var M6c = r * M1;
      var calc = [null, 0.5 * M1, M1, M2c, M3c, M4c, 17.0, M6c];

      var chart = new P.Chart(host, {
        height: 330,
        margin: { top: 26, right: 20, bottom: 62, left: 60 },
        xDomain: [-0.5, 7.5], yDomain: [0, 52],
        xTicks: 8, xTickValues: [0, 1, 2, 3, 4, 5, 6, 7],
        yTicks: 6,
        xFormat: function (v) { return ""; },
        yFormat: function (v) { return v.toFixed(0) + "%"; },
        yLabel: "界值 %"
      });
      chart.setScales().axes();

      book.forEach(function (b, i) {
        chart.rect(i - 0.32, 0, 0.64, b.v, {
          color: "var(--series-1)", opacity: 0.55, radius: 2
        });
        chart.text(chart.x(i), chart.y(b.v) - 6, b.v.toFixed(1), {
          anchor: "middle", size: 10, color: "var(--ink-2)"
        });
        chart.text(chart.x(i), chart.H - 44, b.name, {
          anchor: "middle", size: 10.5, weight: 600, color: "var(--ink-2)"
        });
        if (calc[i] !== null && Math.abs(calc[i] - b.v) > 0.15) {
          var cx = chart.x(i + 0.24);
          var cy = chart.y(calc[i]);
          chart.dots([[i + 0.24, calc[i]]], { color: "var(--series-3)", r: 4, ring: false });
          chart.text(cx + 2, cy - 10, calc[i].toFixed(1), {
            anchor: "start", size: 9, color: "var(--series-3)"
          });
        }
      });

      read.innerHTML =
        "<span class='k'>当前 r</span><b>" + r.toFixed(2) + "</b>；" +
        "M2=M6=<b>" + (r * M1).toFixed(1) + "%</b>；" +
        "M3=<b>" + M3c.toFixed(1) + "%</b>（书 27.7）；" +
        "M4=<b>" + M4c.toFixed(1) + "%</b>（书 21.0）。" +
        "<br><span class='k'>读法</span>M1 是 C−P 的全部效应；M2/M4/M6 都随 r 线性缩放。书中 M4 用 r=.76，M2 用 r=.3，M6 用 r=.32，三个 r 互不相同；这不是同一套参数下的八种方法，而是同一组历史数据上八次不同的假设选择。";
    }

    rIn.addEventListener("input", draw);
    document.getElementById("viz-05-margins").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

**读图提示**：把 r 从 .30 拖到 .76，M2/M4/M6 都上移；书中的 M4=21.0 只在 r=.76 附近成立，M2=14.1 只在 r=.30 附近成立。这张图不是「八个界值应该相等」，而是「同一数据、不同 r 会产生完全不同的界值」——这正是 5.4.6 要读者记住的敏感性。

### 5.4.7 评述

作者提醒：除经典方法外，上述 M 都是**估计值**，不是固定界值；它们依赖历史数据，因而是随机变量，统计性质未知。界值又直接影响样本量，所以建议做**敏感性分析**：换一组历史研究、换 r、换 $z_\beta$，看结论是否翻转。

## 5.5 界值选择的策略：四个风险准则

（印刷 135–152 / PDF 158–175）

### 5.5.1 从「争论」到「风险量化」

申办方倾向更宽的界值（样本量小、容易成功），FDA 倾向更窄的界值（少接受劣质产品）。Nei et al. (2019) 提出把分歧量化为风险：**假定 FDA 的界值 $\delta_{FDA}$ 是真实界值，评估申办方界值 $\delta_{Sponsor}$ 的风险**。五个步骤：

1. 申办方找出 FDA 认可的历史研究；
2. 用荟萃分析确定相似性界值与样本量；
3. FDA 按临床判断、统计依据与监管可行性提出界值；
4. 在假定 FDA 界值为真的条件下，评估申办方界值的风险；
5. FDA 审阅风险，与申办方沟通，确定最终界值。

本节聚焦第 4 步的四个准则。设 $\epsilon=\mu_B-\mu_R$ 为生物类似药与参比制剂的真实差，$\epsilon>0$ 表示生物类似药更有效；设

$$
0<|\epsilon|<\delta_{FDA}<\delta_{Sponsor}.
$$

记 $\lambda=\delta_{Sponsor}/\delta_{FDA}>1$。

#### 准则 1：样本量比（SSR）

固定效能 $1-\beta$，界值越小，所需样本量越大。定义

$$
SSR=\frac{n_{FDA}}{n_{Sponsor}},\qquad
SSD=n_{FDA}-n_{Sponsor}=(SSR-1)n_{Sponsor}. \tag{T5.11}
$$

SSR>1 表示「按 FDA 界值需要更多样本」；SSD 是使用更宽界值所「损失」的样本量/信息量。可设阈值 $SSR_M$=105%、110%、115%、120%，对应 5%–20% 的信息损失。

#### 准则 2：效能相对差（RED）

固定样本量，界值越大，效能越高（因为拒绝域更宽，II 类错误更小）。定义

$$
RED=Power_{Sponsor}-Power_{FDA}. \tag{T5.12}
$$

RED 是「用更宽界值换来的效能增益」，也是「牺牲准确性换来的收益」。可设阈值 $RED_M$=.05/.10/.15/.20。

#### 准则 3：效能相对比/相对风险（RR）

$$
RR=1-\frac{Power_{FDA}}{Power_{Sponsor}}
=\frac{Power_{Sponsor}-Power_{FDA}}{Power_{Sponsor}}. \tag{T5.13}
$$

RR 的解读：在所有「按申办方界值会被判为相似」的产品中，有 $100\cdot RR\%$ 在 FDA 界值下会被判为不相似。它是**错误宣称相似的风险**。可设阈值 $RR_M$=.15。

#### 准则 4：I 类错误膨胀（TERI）

假定较小界值 $\delta_{FDA}$ 是真实差，但检验用更宽的 $\delta_{Sponsor}$，并以「排除 $\delta_{Sponsor}$」为效能目标设计的样本量；此时拒绝 H0 的概率会大于 5%。定义

$$
TERI=P(\text{reject with }\delta_{Sponsor}\mid |\epsilon|=\delta_{FDA})-\alpha. \tag{T5.14}
$$

界值越宽，TERI 越大。可设阈值（例如允许 50% 的膨胀，即 α 从 5% 到 7.5%）。

### 5.5.2 连续终点的解析式

设相似性界值 $\delta>0$，检验

$$
H_0:|\epsilon|\ge\delta
\quad\text{vs}\quad
H_a:|\epsilon|<\delta. \tag{5.15}
$$

设两组样本 $x_i^B\sim N(\mu_B,\sigma^2)$、$x_i^R\sim N(\mu_R,\sigma^2)$，$n_B=\kappa n_R$。记

$$
\hat\mu_{BR}=\hat\mu_B-\hat\mu_R,\qquad
\hat\sigma_{BR}=\hat\sigma\sqrt{\frac1{n_B}+\frac1{n_R}}, \tag{T5.15}
$$

其中 $\hat\sigma^2$ 是合并方差。拒绝域为

$$
R=\left\{\frac{\hat\mu_{BR}+\delta}{\hat\sigma_{BR}}>t_{\alpha,\nu}\right\}
\bigcap
\left\{\frac{\hat\mu_{BR}-\delta}{\hat\sigma_{BR}}<-t_{\alpha,\nu}\right\},
\qquad \nu=n_B+n_R-2. \tag{5.16}
$$

效能为

$$
Power\approx 1-T_\nu\left(t_\alpha\ \middle|\ \frac{\delta-\epsilon}{\sigma\sqrt{1/n_B+1/n_R}}\right)
-T_\nu\left(t_\alpha\ \middle|\ \frac{\delta+\epsilon}{\sigma\sqrt{1/n_B+1/n_R}}\right), \tag{5.17}
$$

其中 $T_\nu(\cdot\mid\theta)$ 是非中心 t 的 CDF。

大样本下，达到 $1-\beta$ 效能所需样本量的保守近似为

$$
n_R=\frac{(z_\alpha+z_{\beta/2})^2\sigma^2(1+1/\kappa)}
{(\delta-|\epsilon|)^2}. \tag{5.18}
$$

注意这里出现 $z_{\beta/2}$ 而不是 $z_\beta$：因为等价检验是双侧的，β 被分到两侧；80% 效能对应 $z_{0.90}=1.282$，不是 $z_{0.80}=0.842$。

由 (5.18)：

$$
SSR=\frac{n_{FDA}}{n_{Sponsor}}
=\left(\frac{\lambda\delta_{FDA}-|\epsilon|}
{\delta_{FDA}-|\epsilon|}\right)^2, \tag{5.19}
$$

其中 $\lambda=\delta_{Sponsor}/\delta_{FDA}$。给定 SSR 阈值 $SSR_M$，对应的

$$
\lambda_M=\sqrt{SSR_M}+\frac{|\epsilon|}{\delta}\left(1-\sqrt{SSR_M}\right). \tag{5.20}
$$

> **原书问题（第 72 条）**：5.5.2 的 (5.20) 分母写 $\delta$，没有说明是 $\delta_{FDA}$ 还是 $\delta_{Sponsor}$。从上下文看应为 $\delta_{FDA}$；若用 $\delta_{Sponsor}$，$\lambda_M$ 会随 $\lambda$ 变化，公式失去意义。引用时补下标。

**RED 的近似**：固定 $n_R$，用 $\tilde\Phi(\epsilon,\delta,n_R,\sigma,\kappa)=\Phi(z_\alpha-\sqrt{n_R}(\delta+\epsilon)/(\sigma\sqrt{1+1/\kappa}))$，则

$$
RED\approx \tilde\Phi(\epsilon,\delta_{FDA})-\tilde\Phi(\epsilon,\lambda\delta_{FDA})
+\tilde\Phi(-\epsilon,\delta_{FDA})-\tilde\Phi(-\epsilon,\lambda\delta_{FDA}). \tag{5.21}
$$

代入 $n_R^{Sponsor}$（保持 $1-\beta$）后得到 $RED^\beta$；当 $\epsilon>0$ 或 $\epsilon<0$ 时分别可上界，合并为

$$
RED^\beta<2\Phi\left[z_\alpha-\frac{\delta_{FDA}-|\epsilon|}
{\lambda\delta_{FDA}-|\epsilon|}(z_\alpha+z_{\beta/2})\right]-\beta
:=RED^\beta_+. \tag{5.22}
$$

**RR 的近似**：

$$
RR\approx\frac{RED}{1-\Phi(z_\alpha-\sqrt{n_R}(\lambda\delta_{FDA}+\epsilon)/(\sigma\sqrt{1+1/\kappa}))
-\Phi(z_\alpha-\sqrt{n_R}(\lambda\delta_{FDA}-\epsilon)/(\sigma\sqrt{1+1/\kappa}))}. \tag{5.23}
$$

当 $n_R=n_R^{Sponsor}$ 时，$RR^\beta\approx RED^\beta/(1-\beta)$。

**TERI 的近似**：

$$
TERI\approx 1-\alpha-\Phi\left(z_\alpha-\frac{\sqrt{n_R}(\lambda+1)}{\sigma\sqrt{1+1/\kappa}}\delta_{FDA}\right)
-\Phi\left(z_\alpha-\frac{\sqrt{n_R}(\lambda-1)}{\sigma\sqrt{1+1/\kappa}}\delta_{FDA}\right). \tag{5.24}
$$

> **原书问题（第 71 条）**：5.5.2 末的 TERI 渐近式（PDF 166）把 $\Phi$ 印成小写 $\phi$。$\phi$ 通常表示标准正态密度，$\Phi$ 表示 CDF；用 $\phi$ 会使公式量纲与数值都不对。本讲按 $\Phi$ 复写。

### 5.5.3 数值研究

原书 Figure 5.4–5.19 用数值曲线展示四个准则。这里只概括结论（不复制图）：

- **SSR**：$\sqrt{SSR}$ 是 $\lambda$ 的线性函数；$\delta_{FDA}$ 越接近 $|\epsilon|$，斜率越陡，申办方样本量增长越快。安全的做法是把当前 $SSR_{cur}$ 降到 $SSR_{cur}-\Delta$（$\Delta$ 约 0.2–0.3），再反推 $\delta_{new}$。
- **RED**：大 $ES_{FDA}$ 对应更陡的曲线；作者建议大 $ES_{FDA}$ 时把 RED 控制在 (0.20,0.40)，小 $ES_{FDA}$ 时控制在 <0.20。大样本下 RED 收敛到 $\Phi[z_\alpha-N(\Delta_{FDA}+\Delta)]+\Phi[z_\alpha-N(\Delta_{FDA}-\Delta)]$。
- **RR**：$RR$ 是 RED 的正则化版本；$ES_{FDA}$ 越大风险越小，样本量越大风险越低；$\lambda\to\infty$ 时 RR 收敛到 RED。$RR^\beta$ 的形状与 $RED^\beta$ 几乎相同，阈值可取 $RED^\beta$ 阈值除以 $1-\beta$。
- **TERI**：宽界值导致 I 类错误膨胀；在示例参数（$\epsilon=-0.5,\delta_{FDA}=0.7,\sigma=1,\kappa=1,\alpha=.05,\beta=.2$）下，允许约 50% 膨胀（α 到 7.5%）时选 $\lambda=1.15$、$\delta_{Sponsor}=0.805$。
- **风险与样本量**：风险随 $\delta_{Sponsor}$ 远离 $\delta_{FDA}$ 而上升，所需样本量下降；两者近似线性负相关。图 5.13 的示例选 $\lambda=1.075$，风险约 30%，样本量约为 FDA 界值所需的一半。

### 5.5.4 示例：一个合成数据案例

原书 5.5.4 给出：

$$
\hat\mu_B=2.55,\quad \hat\mu_R=2.75,\quad \hat\sigma=1.35,\quad
n_B=140,\quad n_R=200,\quad
\delta_{FDA}=0.25,\quad \delta_{Sponsor}=0.35.
$$

书称：

- 按 FDA 界值、80% 效能，参考组约需 $n_R=274$；
- 实际参考组只有 200，按申办方界值「足够」；
- SSR=9，太大；
- 选择 SSR 3–4，得 $\delta_{Sponsor}=1.15\times0.25=0.2875$；
- RED 在 λ 1.15–1.20 可接受；
- RR 超过 40% 太冒险，取 λ=1.125、$\delta_{Sponsor}=0.281$；
- TERI 允许 α 到 10%，得 λ=1.15、$\delta_{Sponsor}=0.2875$。

**复算与矛盾**（R 输出第 6 节）：

- 按 (5.18)，$\kappa=140/200=0.7$，$\sigma=1.35$，$\delta_{FDA}=0.25$，若样本量计算假定 $\epsilon=0$，则
$$
n_R=\frac{(1.645+1.282)^2\times1.35^2\times(1+1/0.7)}{0.25^2}
\approx 606.5,
$$
不是 274。反解 $n_R=274$ 得 $\delta\approx0.372$。
- 用近似效能式复核「200 按申办方界值足够」：$n_R=200$、$\delta_{FDA}=.25$ 时效能只有 **2.8%**；$\delta_{Sponsor}=.35$ 时 **52.1%**。都不是 80%；$n_R=274$、$\delta_{FDA}=.25$ 也只有 **25.3%**。所以「274 维持 80%」与「200 足够」两个说法在书给的 σ、κ 下都不成立。若要把 $\delta=.25$ 下的 80% 效能做实，按 (5.18) 需约 607 例。
- $SSR=[(\lambda\delta_{FDA}-|\epsilon|)/(\delta_{FDA}-|\epsilon|)]^2$。取 $\lambda=.35/.25=1.4$：若 $|\epsilon|=0$，SSR=1.96；若 $|\epsilon|=.20$，SSR=9.00；若 $|\epsilon|=.50$，SSR=0.36。书称 SSR=9，正对应 $|\epsilon|=.20$，但 5.5.4 从未给出 $\epsilon$（只说样本量计算假定真差为 0，那对应 SSR≈1.96）。
- **$\epsilon=-0.5$ 的来源**：这是 5.5.3 数值研究曲线的固定参数（那里 $\delta_{FDA}=0.7$ 或 1.0），被误读进 5.5.4。5.5.4 自己只给了 $\hat\mu_B=2.55$、$\hat\mu_R=2.75$，观测差是 $-0.20$；若把它当 $\epsilon$ 的估计，$|\epsilon|=.20$ 恰好让 SSR=9 成立——但此时 $|\epsilon|=.20<\delta_{FDA}=.25$，仍可做相似性检验，只是真实差已占界值的 80%，风险极高。书中没有把这个链条写出来。

**教学结论**：5.5.4 的示例数字只能当作「示意」，不能当作可复算的案例。真正做设计时：(i) 先确认 $|\epsilon|<\delta_{FDA}$；(ii) 确认样本量公式用的 $z_{\beta/2}$ 与 κ；(iii) 用观测差反推 $|\epsilon|$ 并核对 SSR。三步都做完，再谈 λ 的折中。

## 5.6 结语

作者在 5.6 回到三条：

1. 非劣效界值的宽度直接决定样本量与效能；界值选择是 NI 试验的设计核心。
2. ICH E10 与 FDA 2010 草案指南都要求「统计推理 + 临床判断 + 适当保守」；固定界值法与合成法各有假设，不能只看公式。
3. 除经典方法外，M 是估计值而非固定值；应做敏感性分析，并与医学/统计审评沟通。

作者还提到 Tsou et al. (2007) 的**混合非劣效检验**：同时使用差值界值与相对风险界值，不需要事先在差异检验与比值检验之间选择，且保持 I 类错误、效能接近两者。本讲不展开，只把它记作「界值不是只有一个尺度」的延伸。

## 教学补充

1. **非劣效不是「没有差异」**：它只排除「差到不可接受」，不证明等效，更不证明优效。把非劣效结论写成「T 与 C 等效」是过度解读。
2. **M 的方向随「好」的定义翻转**：血压、肿瘤大小等「越小越好」的终点，C−T 的不等号方向要整体改写；不要照抄「C−T>M」。
3. **保留率 r 的命名容易误导**：$r=(T-P)/(C-P)$ 是 T 的效应保留比例；在边界 $M=T-P$ 时，$M=r(C-P)$。$r=.2$ 表示只保留 20%，不是「保留 80%」。
4. **M2 与 M1 的关系**：$M_2=(1-\delta_0)M_1$，$\delta_0=1-r$，所以 $M_2=rM_1$。不要把 $\delta_0$ 与 $r$ 相加两次。
5. **FDA 的 2.5%**：非劣效单侧 α=2.5%，不是 5%；用 5% 会把样本量算小。
6. **界值越宽，I 类错误越大**：宽界值让「劣质产品」更容易被判为相似；TERI 就是量化这件事。
7. **示例数字要过「可行域」检查**：先确认 $|\epsilon|<\delta_{FDA}$，再算 SSR/RED；否则公式给出的是无意义的外推。

## R 复算

`code/chapter-05.R` 用 R 4.6.0 实跑，exit 0；下面原样贴入输出。脚本覆盖：表 5.1 的 NI/等效样本量、表 5.2 的限度、表 5.3 的均值/SD/min/max、表 5.4 的 M1–M6 与算术核对、界值-样本量曲线、5.5.4 示例的参数反推。**这是教学实现，不是原书代码/SAS 输出。**

```text
============================================================
第 5 章《非劣效性/等效性界值》复算 —— 教学实现，不是原书代码/SAS 输出
============================================================

============================================================
第 5 章《非劣效性/等效性界值》复算 —— 教学实现，不是原书代码/SAS 输出
============================================================

=== 1. 表 5.1 的样本量复算（原书印刷 126 / PDF 149）===
非劣效：单侧 5%（z0.95=1.645）、80% 效能；
等效：双侧 5%（z0.975=1.96）、80% 效能；每组 n，括号内为总数 2n。
公式：n/组 = (zα+zβ)^2 * 2p(1-p) / δ^2（p_T=p_S=p）。

   p delta ni_book eq_book ni_calc eq_calc eq_ratio
 0.9  0.08     174     241   173.9   220.7     1.09
 0.9  0.10     112     155   111.3   141.3     1.10
 0.8  0.12     138     191   137.4   174.4     1.10
 0.8  0.15      88     122    87.9   111.6     1.09
 0.7  0.15     116     160   115.4   146.5     1.09
 0.7  0.20      65      90    64.9    82.4     1.09
非劣效列复算与书表一致（个位舍入）。
等效列复算值系统性低于书表约 8%–10%；书表未给出这一膨胀因子的来源，
因此表 5.1 的等效列不能由文中给出的标准公式逐格复算。

=== 2. 表 5.2 的等效性限度（原书印刷 124 / PDF 153）===
 reference_rate limit
        50–80%    20
        80–90%    15
        90–95%    10
           >95%     5
这是按参照药应答率的区间给出的固定限度；它是经典方法的一个来源，
不是从当前试验数据估计出来的随机界值。

=== 3. 表 5.3 的汇总统计量（原书印刷 133 / PDF 156）===
C 均值 = 61.4%，SD = 4.11%，min = 55.1%，max = 70.0%
P 均值 = 14.3%，SD = 5.18%，min = 4.0%，max = 20.5%
C-P 均值 = 47.1%，SD = 6.69%，min = 39.7%，max = 56.7%

=== 4. 表 5.4 的界值与算术核对（原书印刷 134 / PDF 157）===
M1 = 47.1%（书 47.1%）
M2 = 0.3*M1 = 14.1%（书 14.1%）
若把 δ0=1-r=0.3 代入 M2=(1-δ0)M1，则得 33.0%；书中实际按 r=0.3 算 M2=r*M1。
M3 = M1-(1.96+0.84)*SD = 28.4%（书 27.7%；按 SD=6.7 应为 28.3%）
M4 = (1-1/(1+lambda))M3（lambda=0.3/0.7）= 8.5%（书 21.0%；书中用 0.76*M3）
M5 = max-min = 17.0%（书 17.0%）
r_hat = 1-min/max = 0.300（书 0.32）；M6 = r_hat*M1 = 14.1%（书 15.1%）
Hung r=0.5：0.5*M1 = 23.6%（书 23.1%）
表 5.4 八个数（20,23.1,47.1,14.1,27.7,21.0,17.0,15.1）的中位数 = 20.50%（书称 21%）

算术核对结论：
- M3 按 47.1-(1.96+0.84)*6.7 得 28.3，书印 27.7；
- M4 按书中 lambda=0.3/0.7 得 8.3，书印 21.0；只有把 r 取 0.76 才得 21.0，
  而前文又说 retention rate 70%（r=0.3），示例中 r 的取值自相矛盾；
- M6 按 r=1-C_L/C_U=0.30 得 14.1，书用 0.32 得 15.1；32% 不能由 39.7/56.7 得到；
- Hung r=0.5 应得 23.55，书印 23.1（可能来自未写出的中间值）。

=== 5. 界值对样本量的影响（p=0.90 的二分类终点）===
δ=0.08：NI n/组=174（总 348），等效 n/组=221（总 441）
δ=0.10：NI n/组=111（总 223），等效 n/组=141（总 283）
δ=0.12：NI n/组=77（总 155），等效 n/组=98（总 196）
δ=0.15：NI n/组=49（总 99），等效 n/组=63（总 126）
δ=0.20：NI n/组=28（总 56），等效 n/组=35（总 71）
界值减半，样本量约变四倍；这就是界值选择为何是设计核心。

=== 6. 5.5.4 风险示例的数值核对（教学反推）===
按式 n_R=(zα+zβ/2)^2 σ^2(1+1/κ)/(δ-|ε|)^2，κ=0.700：
  δ_FDA=0.25、ε=0（样本量计算假定真差为 0）：n_R=606.5（书称约 274）
  δ_sponsor=0.35、ε=0：n_R=309.4
  由 n_R=274 反解 δ（κ=0.700, ε=0）：δ=0.372
  实际 n_R=200、δ_FDA=0.25 的近似效能：2.8%（书称 200 只按申办方界值就“足够”）
  实际 n_R=200、δ_sponsor=0.35 的近似效能：52.1%
  n_R=274、δ_FDA=0.25 的近似效能：25.3%（不是 80%）
SSR=(λδ_FDA-|ε|)^2/(δ_FDA-|ε|)^2，λ=1.400：
  |ε|=0.00：SSR=1.96
  |ε|=0.20：SSR=9.00
  |ε|=0.50：SSR=0.36
  书称 SSR=9；只有 |ε|=0.20 时 SSR=9.00。
  ε=-0.5 是 5.5.3 数值研究的参数（那里 δ_FDA=0.7 或 1.0），不是 5.5.4 的参数；
  5.5.4 根本没有给出 ε，只假定样本量计算时真差为 0。
  因此 5.5.4 的 n=274 与 SSR=9 不能由给定参数直接复算：
  n=274 在 δ=0.25、ε=0 下只有约 25% 效能；SSR=9 需要 |ε|=0.20。
  教程按公式给出这些反推值，不把示例数字当作可复算结果。

=== 复算结束 ===
```

**数值精度说明**：正文手算用 SD≈6.7 得 $M_3=28.3\%$、$M_4=8.3\%$；R 用表 5.3 的精确 SD=6.69 得 28.4%/8.5%。两者只差舍入，不影响「书印 27.7%/21.0% 与公式不一致」的结论。

## 案例 5.1　某治愈率终点的非劣效设计（教学构造，不是原书数据）

**背景**：某抗生素治疗急性感染，阳性对照 C 的历史治愈率约 61.4%，安慰剂约 14.3%。申办方希望做非劣效试验，T 的预期治愈率与 C 相近。FDA 初步建议 M=15%，申办方希望 M=20%。

**步骤 1：算 M1**。$M_1=C-P=47.1\%$。这是「C 相对 P 的全部效应」。

**步骤 2：定保留率**。若取 r=0.3（保留 30% 的 C 效应），$M_2=0.3\times47.1=14.1\%$。若取 r=0.5，$M_2=23.55\%$。r 越小，界值越窄、样本量越大。

**步骤 3：算 M3/M4**。取 $SE_{C-T}=6.7\%$、$z_{0.975}=1.96$、$z_{0.80}=0.84$：

- $M_3=47.1-(1.96+0.84)\times6.7=28.3\%$（书印 27.7%，差 0.6）；
- $M_4=rM_3$：若 r=.3，$M_4=8.3\%$；若用书中的 .76，$M_4=21.0\%$。先确认 r 的定义，再选 M4。

**步骤 4：算 M5/M6**。$M_5=56.7-39.7=17.0\%$；$r=1-39.7/56.7=.30$，$M_6=.30\times47.1=14.1\%$。若用书中的 .32，$M_6=15.1\%$。

**步骤 5：做设计决策**。若监管接受 M=15%，用 $r=.32$ 的 M6 刚好；若按 r=.30，M6=14.1%，更保守。申办方要求 20% 时，需证明 20% 仍在「C 的可稳定预期最小效应」之内，并做敏感性分析。**不能只挑一个最大的 M**；要把 M 与 r、SE、$z_\beta$、样本量一起呈现。

## 练习（10 道，答案折叠）

<details>
<summary>练习 5.1　由表 5.3 算 M1 与 M2</summary>

用表 5.3 的均值计算 M1；取 r=0.3 计算 M2。

**答案**：$M_1=61.4-14.3=47.1\%$；$M_2=0.3\times47.1=14.1\%$。
</details>

<details>
<summary>练习 5.2　复算 M3 并指出差异</summary>

用 $M_1=47.1\%$、$SE=6.7\%$、$z_{0.975}=1.96$、$z_{0.80}=0.84$ 计算 M3，与书中的 27.7% 比较。

**答案**：$M_3=47.1-(1.96+0.84)\times6.7=47.1-18.76=28.34\%$；书印 27.7%，差 0.6 个百分点。若用 $z_\beta=0.85$ 或 SE=6.93 才可能得 27.7%，书中未说明。
</details>

<details>
<summary>练习 5.3　M4 的 r 矛盾</summary>

按 $M_4=(1-1/(1+\lambda))M_3$、$\lambda=r/(1-r)$、$r=.3$ 计算 M4，并解释书中的 21.0% 需要什么 r。

**答案**：$\lambda=.3/.7=.4286$，$1-1/(1+\lambda)=.3$，$M_4=.3\times27.7=8.3\%$。书中的 21.0%=.76×27.7 需要 r=.76；这与前文 r=.3 矛盾。
</details>

<details>
<summary>练习 5.4　M5 与 M6</summary>

用 $C_L=39.7\%$、$C_U=56.7\%$ 计算 M5 与 M6（按 $r=1-C_L/C_U$）。

**答案**：$M_5=56.7-39.7=17.0\%$；$r=1-39.7/56.7=.300$；$M_6=.300\times47.1=14.1\%$。
</details>

<details>
<summary>练习 5.5　表 5.1 的 NI 样本量</summary>

用 $p=.9$、$\delta=.08$、单侧 5%、80% 效能，按 (T5.4) 复算 174。

**答案**：$n=(1.645+.842)^2\times2\times.9\times.1/.08^2=6.183\times.18/.0064=173.9$，取整 174。
</details>

<details>
<summary>练习 5.6　为什么等效需要更多样本</summary>

同一 $p=.9$、$\delta=.08$，为什么等效检验的样本量比 NI 大？用临界值解释。

**答案**：NI 用单侧 5% 的 1.645；等效用双侧 5%，每侧 2.5%，临界值 1.96。$(1.96+.842)^2/(1.645+.842)^2=(2.802/2.487)^2=1.27$，所以等效样本量约多 27%。
</details>

<details>
<summary>练习 5.7　FDA 的 2.5%</summary>

5.2.2 说「5% 双侧的一侧等价于 5% 单侧」，这句话哪里错？正确口径是什么？

**答案**：5% 双侧检验的一侧是 2.5% 单侧，不是 5%。FDA 要求非劣效单侧 α=2.5%（临界值 1.96），不是 1.645；用 1.645 会低估样本量。
</details>

<details>
<summary>练习 5.8　保留率的方向</summary>

若 T 的效应是 C 的 70%，即 $r=.7$，M 应该是多少？若把「retention 70%」误读成 $r=.3$，M 会变成多少？

**答案**：$M=r(C-P)=.7\times47.1=33.0\%$；误读为 r=.3 则 M=14.1%。书中示例写「retention 70%」却用 r=.3，正是这个混淆。
</details>

<details>
<summary>练习 5.9　四个风险准则的方向</summary>

SSR、RED、RR、TERI 各自「越大越危险」还是「越大越安全」？分母是什么？

**答案**：SSR 越大，申办方界值相对 FDA 界值所需样本越多（信息损失越大）；RED 越大，宽界值带来的效能增益越大（准确性损失越大）；RR 越大，错误宣称相似的比例越高；TERI 越大，I 类错误膨胀越大。SSR 分母是 $n_{Sponsor}$，RED 是效能差，RR 分母是 $Power_{Sponsor}$，TERI 是相对 α 的增量。
</details>

<details>
<summary>练习 5.10　SSR=9 的反推</summary>

在 5.5.4 中，$\delta_{FDA}=.25$、$\delta_{Sponsor}=.35$，若 SSR=9，求 $|\epsilon|$；并说明为什么 5.5.4 给出的观测差 $-0.20$ 恰好对应这个值。

**答案**：由 $[(.35-|\epsilon|)/(.25-|\epsilon|)]^2=9$，取正根 $(.35-e)/(.25-e)=3$，解得 $e=.20$。5.5.4 的 $\hat\mu_B-\hat\mu_R=2.55-2.75=-0.20$；把观测差当作 $\epsilon$ 的估计，就得到 $|\epsilon|=.20$。这也说明书中的 SSR=9 是事后按观测差画的，与「样本量计算假定真差为 0」并不一致。
</details>

<details>
<summary>自检 A　非劣效与等效的区别</summary>

为什么非劣效是单侧检验，等效是双侧？用拒绝域与 I 类错误解释。

**答案**：非劣效只关心 T 是否比 C 差超过 M，H0 只在一侧；等效要同时排除「T 太差」与「T 太好」，H0 在两侧，需 TOST 两个单侧检验。非劣效的 α 只控制一侧，等效的 α 分到两侧。
</details>

<details>
<summary>自检 B　为什么 M2 ≤ M1</summary>

从 $M_2=(1-\delta_0)M_1$、$\delta_0=(C-T)/(C-P)$ 出发，说明 M2 不会超过 M1，并解释什么时候 M2 接近 M1。

**答案**：$0\le\delta_0<1$，所以 $M_2\le M_1$；当 T 接近 C（$C-T$ 小）时 $\delta_0$ 小，M2 接近 M1；当 T 明显差于 C 时 M2 变小。
</details>

<details>
<summary>自检 C　宽界值为什么危险</summary>

用 TERI 与 RR 解释：为什么把 M 放宽会增加「错误接受劣质产品」的概率？

**答案**：宽界值让拒绝域更容易覆盖真实差，固定样本量下效能上升，但在真实差等于较严界值时，拒绝 H0 的概率（I 类错误）也上升（TERI）；同时更多「只在宽界值下相似」的产品会被判为相似（RR 上升）。所以宽界值是用准确性换效能。
</details>

## 英汉术语

| English | 中文 | 读法 |
|---|---|---|
| active control | 阳性对照 | 已验证优效于安慰剂的对照 |
| non-inferiority margin | 非劣效性界值 | M；H0 侧的不可接受边界 |
| equivalence limit | 等效性限度 | 两侧边界，常与 M 同值 |
| superiority margin | 优效性界值 | 相对安慰剂或对照的改善边界 |
| retention ratio | 保留率 | $r=(T-P)/(C-P)$ |
| constancy assumption | 恒定性假设 | 历史 C 效应在当前试验可重现 |
| fixed margin method | 固定界值法 | 预先指定 M，两 CI 法 |
| synthesis method | 合成法 | 历史对照效应 + 当前试验合并 |
| M1 | 全部对照效应 | $C-P$ |
| M2 | 扣减后的界值 | $(1-\delta_0)M_1$ |
| M3/M4 | Chow–Shao 界值 | 减去 $z$ 倍 SE |
| M5 | 全距界值 | $C_U-C_L$ |
| M6 | 保留率界值 | $rM_1$ |
| similarity margin | 相似性界值 | 生物类似药的等效边界 |
| biosimilar | 生物类似药 | 与参比制剂高度相似的产品 |
| SSR | 样本量比 | $n_{FDA}/n_{Sponsor}$ |
| SSD | 样本量差 | $(SSR-1)n_{Sponsor}$ |
| RED | 效能相对差 | $Power_{Sponsor}-Power_{FDA}$ |
| RR | 相对风险 | $1-Power_{FDA}/Power_{Sponsor}$ |
| TERI | I 类错误膨胀 | 宽界值下的 α 增量 |
| effect size | 效应量 | $\Delta=-\epsilon/\sigma$ |
| noncentral t | 非中心 t | 效能计算的精确分布 |
| closed testing | 闭合检验 | 先父假设后子假设，控制整体 α |
| one-sided equivalence | 单侧等效 | 非劣效的另一种说法 |
| TOST | 双单侧检验 | 等效检验的标准做法 |
| type I error | I 类错误 | H0 真却拒绝 |
| type II error | II 类错误 | H1 真却未拒绝 |
| power | 效能 | 1−β |
| margin selection | 界值选择 | 本章主题 |
| risk assessment | 风险评估 | 四个准则的量化 |

## 易错点（20 条）

1. **把非劣效等同于等效**：非劣效只排除一侧，不保证另一侧。
2. **把非劣效写成「T 与 C 无差异」**：它只说明差异小于 M。
3. **忘记方向**：血压/肿瘤大小等「越小越好」的终点要翻转不等号。
4. **用 5% 单侧做 NI**：FDA 口径是 2.5% 单侧（1.96）；用 1.645 会低估 n。
5. **把 M1 当成「可接受的最大差」**：M1 是 C 相对 P 的全部效应，通常远大于临床可接受 M。
6. **把 r 与 δ0 混用**：$r$ 是保留率，$\delta_0=1-r$；M2=(1−δ0)M1=rM1。
7. **把「retention 70%」当成 r=.3**：70% 保留率是 r=.7，M=.7(C−P)。
8. **用 r=.2 不解释**：作者明确批评「无临床/统计论证就用 0.2」。
9. **把 M3 当成固定界值**：它含 SE，是估计值，不是常数。
10. **漏掉 $z_\beta$**：M3 的保守化含 $(z_{1-\alpha}+z_\beta)SE$，不是只减 $z_\alpha SE$。
11. **把 M4 的 r 当成 M2 的 r**：书中 21.0% 用了 .76，M2 用 .3；两个 r 不同。
12. **忽略 $SE_{C-P}\approx SE_{T-P}\approx SE_{C-T}$ 假设**：这是 M3/M4 的前提，不成立时公式失效。
13. **把 M5 当成置信区间**：M5 是历史效应的全距，不是当前试验的 CI。
14. **把 M6 的 $C_L/C_U$ 当成常数**：它是估计量，随历史数据变化。
15. **把 SSR 的分母写成 $n_{FDA}$**：SSR=nFDA/nSponsor，>1 表示 FDA 界值需要更多样本。
16. **把 RED 当成效能**：RED 是效能差，不是效能本身。
17. **把 RR 当成相对危险度**：本章 RR 是「错误宣称相似的比例」，不是流行病学的 risk ratio。
18. **把 TERI 当成 α**：TERI 是膨胀量（相对 α 的增量），不是膨胀后的 α。
19. **在 $|\epsilon|\ge\delta$ 时还算相似性效能**：此时 H0 为真，功效讨论无意义。
20. **把 5.5.4 的 274/SSR=9 当作可复算**：274 对应约 25% 效能（非 80%），SSR=9 需要 $|\epsilon|=.20$（非 5.5.3 的 .50）；只能当示意。

## 原书问题记录（第 61–72 条）

61. **表 5.1 等效列的 9%–10% 膨胀**：NI 列可由单侧公式复算；等效列比标准双侧公式高约 9%–10%，书未说明来源（PDF 149 / 印刷 126）。
62. **表 5.4 的 M3 算术**：$47.1-(1.96+.84)\times6.7=28.3$，书印 27.7（PDF 157 / 印刷 134）。
63. **表 5.4 的 M4 与 r 矛盾**：公式用 $r=.3$ 得 8.3%，书印 $0.76\times27.7=21.0$；前文又说 retention 70%/r=.3（PDF 157 / 印刷 134）。
64. **表 5.4 的 M6**：$r=1-39.7/56.7=.30$，$M_6=14.1$；书用 .32 得 15.1（PDF 157 / 印刷 134）。
65. **Hung r=.5 的 23.1%**：$0.5\times47.1=23.55$，书印 23.1（PDF 157 / 印刷 134）。
66. **表 5.4 的中位数**：八个数中位数为 20.5%，书称 21%（PDF 157 / 印刷 134）。
67. **「retention 70%」与 r=.3**：保留率 70% 对应 r=.7，不是 .3；书中把保留率与损失比例混用（PDF 156 / 印刷 133）。
68. **5.5.4 的 ε 与 5.5.3 混淆**：5.5.4 从未给出 $\epsilon=-0.5$；那是 5.5.3 曲线的参数（$\delta_{FDA}=0.7$ 或 1.0）。5.5.4 的观测差是 $-0.20$，对应 SSR=9 的只有 $|\epsilon|=.20$（PDF 172–174 / 印刷 149–151）。
69. **5.5.4 的 n=274**：按 (5.18) 与给定 $\sigma=1.35,\kappa=.7,\delta=.25$ 算得约 606.5；274 在 $\delta=.25$ 下只有约 25% 效能，在 $\delta\approx.372$ 下才是 80%（PDF 172 / 印刷 149）。
70. **5.2.2 的 2.5% 表述**：先说「5% 双侧的一侧等价于 5% 单侧」，又说「应用 2.5% 单侧」；前者错误，后者正确（PDF 150 / 印刷 127）。
71. **TERI 渐近式的 $\phi$**：PDF 166 把 $\Phi$ 印成 $\phi$；$\phi$ 是密度，不是 CDF（PDF 166 / 印刷 143）。
72. **$\lambda\le1/2$ 的条件**：5.4.3 说 $0<r\le1$ 时 $0<\lambda\le1/2$；实际 $\lambda=r/(1-r)$，只在 $r\le1/3$ 时 $\lambda\le1/2$（PDF 154 / 印刷 131）。

> 说明：第 61–72 条是本讲核对英文 PDF 后新增的记录；第 46–60 条见第 04 讲。另有排版层面的 `TABLE 5.` 截断、`RSS` 应为 `SSR`（PDF 173）等，不单列。

## 复习验收清单（26 项）

- [ ] 能说出非劣效/等效/优效三者关系；
- [ ] 能写出 NI 假设并解释闭合检验；
- [ ] 能读出表 5.1 的样本量趋势；
- [ ] 能复算 $p=.9,\delta=.08$ 的 174；
- [ ] 能解释等效列为什么更大；
- [ ] 能指出 5.2.2 的 2.5% 表述矛盾；
- [ ] 能列出 ICH E10 两条标准；
- [ ] 能区分固定界值法与合成法；
- [ ] 能写 $M_1=C-P$ 与 $M_2=(1-\delta_0)M_1$；
- [ ] 能解释 $\delta_0=1-r$；
- [ ] 能写 $M=\lambda/(1+\lambda)(C-P)$；
- [ ] 能复算 M3 并指出 27.7 vs 28.3；
- [ ] 能复算 M4 并指出 21.0 需要 r=.76；
- [ ] 能复算 M5 与 M6；
- [ ] 能列出表 5.4 的八个界值；
- [ ] 能解释表 5.4 的中位数；
- [ ] 能定义 SSR、RED、RR、TERI；
- [ ] 能说出四个准则各自的分母；
- [ ] 能写连续终点的 H0 与拒绝域；
- [ ] 能写 $n_R$ 近似式并解释 $z_{\beta/2}$；
- [ ] 能写 SSR 与 $\lambda_M$；
- [ ] 能解释 $RR^\beta\approx RED^\beta/(1-\beta)$；
- [ ] 能指出 5.5.4 的 274 不是 80% 效能、SSR=9 需要 $|\epsilon|=.20$；
- [ ] 能反推 SSR=9 时的 $|\epsilon|=.20$；
- [ ] 能说出宽界值为什么增加 TERI；
- [ ] 能列举本章至少六条原书问题（61–72）。

## 下一讲

**第 6 章　缺失数据**（印刷 153–178 / PDF 176–201，译本 `chapter13.html`）。第 5 章处理「界值」这一设计参数；第 6 章处理「数据缺失」这一分析现实。预习时先回看第 1 章 1.4.6 的缺失数据争议与第 3 章的 CI 语言，把「缺失机制（MCAR/MAR/MNAR）决定方法，而不是方法决定缺失机制」这句话带进去。
