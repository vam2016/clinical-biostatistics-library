# 第 6 章　Ⅲ 期试验设计

> 对应原书第 6 章，印刷页 159–221（PDF 物理页 172–234，偏移 +13）。本章 63 页，是全书最长的一章；按 6.1–6.9 分成九个学习单元，仍放在同一讲。
> 数字标注：原书例子逐项复算；凡标「教学构造」的表格或情景都不是原书数据。

## 学习目标

读完这一讲，你应该能够：

1. 区分 Ⅲ 期试验的四类假设——任意差异、优效、非劣效、等效——写出原假设与备择假设，并用置信区间判定；
2. 对连续、二分类、生存三种终点，从检验统计量推出样本量公式，说明合并方差与非合并方差、双侧与单侧的差别；
3. 解释非劣效界值 $\delta_N$ 的临床、监管与「推定安慰剂」三种确定方式，以及为什么优效试验失败不能反推非劣效；
4. 由事件数 $D$ 出发计算生存试验的入组人数 $n$，理解招募期 $\tau_a$、随访期 $\tau_f$ 与事件率的关系；
5. 对重复测量或簇数据，用设计效应 $1+(K-1)\rho$ 膨胀样本量，并说明有效样本量的含义；
6. 区分 FWER、Bonferroni、Holm、Hochberg，并解释成组序贯为什么需要专门的停止边界；
7. 写出 Pocock、O'Brien–Fleming、Wang–Tsiatis 三类边界，理解信息分数 $t_k$、$\alpha$ 消耗函数与膨胀因子 $\mathrm{IF}$；
8. 说明无效边界、重复置信区间与条件检验效能/样本量重估各自的用途与代价；
9. 区分 ITT、PP、AT 与工具变量估计量，说明不依从在优效与非劣效试验中造成相反方向的偏倚；
10. 说明 Ⅳ 期试验的定位、罕见不良反应的检出困难与药物撤市教训。

## 先修检查

| 先修 | 在哪补 | 最小要求 |
|---|---|---|
| 假设检验 | 第 2、3 讲 | $\alpha$、$\beta$、power、拒绝域、p 值 |
| 两样本 $Z/t$ 检验 | 3.2 | $\bar Y_1-\bar Y_2$ 的标准误、合并方差 |
| 二项分布与正态近似 | 3.1–3.2 | $\bar p$ 的方差、两比例检验 |
| 生存分析 | 3.3 | Kaplan–Meier、log-rank、风险比 |
| 多重检验 | 3.2 | FWER、Bonferroni、闭合检验 |
| 矩阵与多元正态 | 3.1 | 协方差矩阵、$1^\top R^{-1}1$ |
| 数值积分 | 3.5 | 一维积分与递推，本章的边界计算会用到 |

最低限度要记住三件事：**$\alpha$ 是药无效时误判有效的概率；power 是药达到设定效应时正确判有效的概率；样本量公式永远是「效应量、方差、错误率」三者的交易」**。本章只是把这三件事分别放到连续、二分类、生存和相关数据四种场景里。

---

## 6.1 Ⅲ 期试验：从「看起来有效」到「确证有效」

Ⅲ 期试验是**随机、对照的确证性研究**，直接把试验药与当前标准治疗（或没有标准治疗时的安慰剂）比较。它的样本量通常从数百到数千人，主要终点常是时间到事件（无进展生存 PFS、总生存 OS），随访时间长、成本高。作者在 6.1 节把样本量计算称为 Ⅲ 期设计中**最关键的组成部分**——这是作者观点，但也是监管审评的共识：样本量错了，后面所有推断都建立在错误的信息量上。

### 6.1.1 例 6.1：软组织肉瘤的Ⅲ期试验

原书用一项多中心、双臂随机Ⅲ期试验开场：吉西他滨 + 多西他赛联合方案 vs 吉西他滨单药，治疗晚期或转移性、不可切除的软组织肉瘤。每名患者最多接受 4 个疗程，每疗程 6 周；主要终点是无进展生存（PFS），次要终点是总生存（OS）。

这个例子说明三件事：

- **终点选择**：PFS 比 OS 事件更早发生，能在较短随访内积累足够事件；但 PFS 的判定受影像评估与评估间隔影响，存在信息偏倚风险。
- **设计约束**：双臂、随机、对照，比较的是「联合方案是否优于单药」，属于优效性设计。
- **样本量驱动**：事件数由风险比、$\alpha$、power 决定，入组人数再由事件率与随访时间反推——这正是 6.4 节的主题。

### 6.1.2 四类假设：同一组数据，四种问法

设 $\theta$ 为治疗差异。二分类终点取 $\theta=p_1-p_2$；连续终点取 $\theta=\mu_1-\mu_2$；生存终点常取对数风险比 $\theta=\log(\lambda_1/\lambda_2)$。四类设计问的是四个不同的问题：

| 设计 | 原假设 $H_0$ | 备择假设 $H_1$ | 判定规则（95% CI） |
|---|---|---|---|
| 任意差异 | $\theta=0$ | $\theta\ne 0$ | CI 不含 0 |
| 优效 | $\theta\le 0$ | $\theta>0$ | CI 下界 $>0$ |
| 非劣效 | $\theta\le -\delta_N$ | $\theta>-\delta_N$ | CI 下界 $>-\delta_N$ |
| 等效 | $|\theta|\ge \delta_E$ | $|\theta|<\delta_E$ | CI 完全落在 $(-\delta_E,\delta_E)$ 内 |

其中 $\delta_N>0$ 是非劣效界值，$\delta_E>0$ 是等效界值。原书在 6.1.2 节用 $p_1-p_2$ 的 95% 置信区间画了四张示意图；把它们并排看，会发现一个关键区别：

- **优效与非劣效是单侧问题**：只关心「新治疗不比标准差多少」，不关心「好多少」。
- **等效是双侧问题**：既不能太好也不能太差；统计上它由两个单侧检验（TOST）组成，等价于要求整个 CI 落在等效区间内。
- **任意差异是双侧问题**：只问「有没有差异」，不预设方向。

**教学补充（原假设的方向）**：非劣效与等效的原假设是「不非劣」「不等效」，备择才是我们想证明的结论。因此：

- 拒绝 $H_0$ 才能宣称非劣效/等效；
- 不拒绝 $H_0$ **不等于**证明了两者相同，只说明数据不足以排除「不非劣/不等效」；
- 非劣效界值必须在试验开始前写进方案，事后挑一个界值使结果显著，是无效的事后假设。

下面的交互图把四类判定放在同一根数轴上。拖动点估计、标准误与两个界值，观察结论如何随 CI 的位置变化。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 6.1　四类Ⅲ期假设与 95% 置信区间</p>
    <p class="viz-sub">数轴是治疗差异 $\hat\theta$；横条是 95% CI。绿色带是等效区间 $(-\delta_E,\delta_E)$，虚线是 $-0.05$ 与 $0$。数据为教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="s6-d">点估计 $\hat\theta$ <output id="s6-d-out">0.08</output></label>
        <input type="range" id="s6-d" min="-0.15" max="0.35" step="0.005" value="0.08">
      </div>
      <div class="ctl">
        <label for="s6-se">标准误 SE <output id="s6-se-out">0.040</output></label>
        <input type="range" id="s6-se" min="0.015" max="0.12" step="0.005" value="0.04">
      </div>
      <div class="ctl">
        <label for="s6-dn">非劣效界值 $\delta_N$ <output id="s6-dn-out">0.050</output></label>
        <input type="range" id="s6-dn" min="0" max="0.20" step="0.005" value="0.05">
      </div>
      <div class="ctl">
        <label for="s6-de">等效界值 $\delta_E$ <output id="s6-de-out">0.120</output></label>
        <input type="range" id="s6-de" min="0" max="0.25" step="0.005" value="0.12">
      </div>
    </div>
    <div id="fig61"></div>
    <div class="viz-readout" id="readout61"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>95% CI</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>点估计</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>等效带</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig61");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var d = document.getElementById("s6-d");
    var se = document.getElementById("s6-se");
    var dn = document.getElementById("s6-dn");
    var de = document.getElementById("s6-de");
    var outs = {
      "s6-d": document.getElementById("s6-d-out"),
      "s6-se": document.getElementById("s6-se-out"),
      "s6-dn": document.getElementById("s6-dn-out"),
      "s6-de": document.getElementById("s6-de-out")
    };

    function draw() {
      var dv = +d.value, sev = +se.value, dnv = +dn.value, dev = +de.value;
      var lo = dv - 1.96 * sev, hi = dv + 1.96 * sev;
      outs["s6-d"].textContent = dv.toFixed(3);
      outs["s6-se"].textContent = sev.toFixed(3);
      outs["s6-dn"].textContent = dnv.toFixed(3);
      outs["s6-de"].textContent = dev.toFixed(3);

      var xmin = Math.min(-0.32, -dnv - 0.08, lo - 0.04);
      var xmax = Math.max(0.45, dev + 0.08, hi + 0.04);
      host.innerHTML = "";
      var chart = new C.Chart(host, {
        height: 230,
        xLabel: "治疗差异 θ（试验组 − 对照组）",
        yLabel: "",
        xDomain: [xmin, xmax],
        yDomain: [0, 1],
        xTicks: 7,
        yTicks: 0
      });
      chart.setScales([xmin, xmax], [0, 1]).axes();

      // 等效带
      chart.rect(-dev, 0.28, 2 * dev, 0.30, { color: "var(--series-3)", opacity: 0.13 });
      // 0 与 -delta_N
      chart.vline(0, { color: "var(--line-strong)", dash: "4 4", label: "0" });
      chart.vline(-dnv, { color: "var(--series-2)", dash: "4 4", label: "−δN" });
      chart.vline(-dev, { color: "var(--series-3)", dash: "2 4" });
      chart.vline(dev, { color: "var(--series-3)", dash: "2 4" });
      // CI
      chart.line([[lo, 0.52], [hi, 0.52]], { color: "var(--series-1)", width: 5 });
      chart.dots([[dv, 0.52]], { color: "var(--series-2)", r: 5 });
      chart.label(lo, 0.62, "下界 " + lo.toFixed(3), { anchor: "start", color: "var(--ink-2)" });
      chart.label(hi, 0.62, "上界 " + hi.toFixed(3), { anchor: "end", color: "var(--ink-2)" });

      var anyDiff = (lo > 0 || hi < 0);
      var superior = lo > 0;
      var noninf = lo > -dnv;
      var equiv = lo > -dev && hi < dev;
      document.getElementById("readout61").textContent =
        "95% CI = [" + C.fmt(lo, 3) + ", " + C.fmt(hi, 3) + "]。 " +
        "任意差异显著：" + (anyDiff ? "是" : "否") + "；" +
        "优效：" + (superior ? "是" : "否") + "（下界 " + (lo > 0 ? ">" : "≤") + " 0）；" +
        "非劣效（δ_N=" + dnv.toFixed(3) + "）：" + (noninf ? "是" : "否") +
        "（下界 " + (lo > -dnv ? ">" : "≤") + " −δ_N）；" +
        "等效（δ_E=" + dev.toFixed(3) + "）：" + (equiv ? "是" : "否") +
        "（CI " + (equiv ? "完全落在" : "未完全落在") + "等效区间内）。";
    }

    [d, se, dn, de].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：把 SE 调大，CI 变宽，非劣效与等效都更难成立；把 $\hat\theta$ 调到 0 附近，优效不成立但非劣效可能成立；把 $\delta_N$ 调小，非劣效的门槛变严。注意「任意差异显著」与「优效」不是一回事：前者只说明 CI 不含 0，后者还要求方向为正。

### 6.1.3 优效 vs 非劣效：最容易混淆的一段

原书 6.1.3 节把两者的区别讲得很直接，我把它拆成四条，并标明哪些是作者观点、哪些是领域共识。

**（1）什么时候做非劣效？**

作者观点：只有当试验治疗**不预期优于**阳性对照时，才推荐非劣效设计。理由很实际：如果新药可能更好，应该直接做优效试验；非劣效试验放弃了证明优效的机会，只证明「没有差到不可接受」。此外，非劣效试验不允许使用安慰剂——受试者必须接受已知有效的标准治疗。

**（2）ITT 与 PP 的偏倚方向相反。**

这是全章最值得反复看的一张表：

| 分析人群 | 定义 | 优效试验 | 非劣效试验 |
|---|---|---|---|
| ITT | 所有随机化患者，按最初分配分析 | 偏向无效（保守） | 偏向有效（反保守） |
| PP | 只分析严格依从方案者 | 夸大治疗差异 | 偏离非劣效（保守） |

直觉：不依从让两组治疗**实际接受的干预更接近**。在优效试验中，这会把差异拉向 0，所以 ITT 保守；在非劣效试验中，「更接近」恰好是备择假设的方向，所以 ITT 反而容易宣称非劣效。PP 排除了不依从者，两组差异变大：优效试验中被夸大，非劣效试验中更难宣称非劣效。因此非劣效试验通常**同时报告 ITT 与 PP**，并期望两者结论一致；若不一致，要解释原因，而不是挑一个好看的。

**（3）优效失败不能反推非劣效。**

如果一项优效试验没有拒绝 $H_0$，只能说明「没有足够证据证明优效」，不能说明「非劣效」。因为优效试验事先没有定义 $\delta_N$，事后也没有一个可接受的界值；用同一个数据集事后选界值，等于用数据自己定标准。要宣称非劣效，必须在试验开始前把 $\delta_N$ 写进方案。

**（4）闭合检验：优效可以从非劣效数据中「顺带」得到。**

如果非劣效试验的 95% CI 不仅排除 $-\delta_N$，还排除 0，那么可以直接宣称优效，而不需要为「优效」再做一个多重性调整。这是闭合检验原则（Marcus–Peritz–Gabriel）的一个应用：非劣效的原假设与优效的原假设构成嵌套关系，拒绝了更强的非劣效假设，就同时拒绝了较弱的优效假设。原书引用 Moyé (2003) 说明这一点。反过来不成立：优效显著不自动给出非劣效的界值结论。

## 6.2 连续终点：从两样本 $t$ 检验到样本量

### 6.2.1 两样本 $t$ 检验与非中心 $t$

设第 $k$ 组第 $i$ 名受试者的结局为 $Y_{ik}\sim\mathrm{N}(\mu_k,\sigma^2)$，$k=1,2$，$i=1,\dots,n_k$。治疗差异 $\theta=\mu_1-\mu_2$。检验
\[
H_0:\theta=0\quad \text{versus}\quad H_1:\theta\ne 0
\]
的两样本 $t$ 统计量为
\[
T_n=\frac{\bar Y_1-\bar Y_2}{s_n\sqrt{1/n_1+1/n_2}},
\qquad
s_n^2=\frac{\sum_{k=1}^2\sum_{i=1}^{n_k}(Y_{ik}-\bar Y_k)^2}{n_1+n_2-2}.
\]
在 $H_0$ 下 $T_n\sim t_{\nu}$，$\nu=n_1+n_2-2$；在 $H_1$ 下它服从非中心 $t_{\nu}(c)$，非中心参数
\[
c=\frac{\theta}{\sigma\sqrt{1/n_1+1/n_2}}.
\]
若 $\mathcal{T}(\cdot,c)$ 是非中心 $t$ 的分布函数，则双侧 power 为
\[
1-\beta=1-\mathcal{T}(t_{\nu,\alpha/2},c)+\mathcal{T}(-t_{\nu,\alpha/2},c).\tag{6.2}
\]
这个式子没有闭式解，实际计算用数值迭代（R 的 `power.t.test` 就是做这件事）。

**教学补充（正态近似够不够用）**：当每组 $n\ge 30$ 时，用正态近似算出的样本量与精确非中心 $t$ 的结果通常只差几个百分点；小样本时非中心 $t$ 会要求更多受试者，因为 $s_n$ 本身有抽样误差。下面的公式都先按**方差已知**的正态情形推导，再把结果当作近似；这是原书 6.2 节的处理方式。

### 6.2.2 正态近似与不等分配

若 $\sigma^2$ 已知，检验统计量在 $H_0$ 下为标准正态。设 $Z=(\bar Y_1-\bar Y_2-\theta)/(\sigma\sqrt{1/n_1+1/n_2})$，在 $H_1$ 下 $Z\sim\mathrm{N}(0,1)$，于是
\[
1-\beta=\Pr\left(Z\ge z_{\alpha/2}-\frac{\theta}{\sigma\sqrt{1/n_1+1/n_2}}\ \middle|\ H_1\right)
+\Pr\left(Z\le -z_{\alpha/2}-\frac{\theta}{\sigma\sqrt{1/n_1+1/n_2}}\ \middle|\ H_1\right).
\]
忽略小于 $\alpha/2$ 的第二项，得到
\[
\frac{|\theta|}{\sigma\sqrt{1/n_1+1/n_2}}=z_{\alpha/2}+z_\beta.
\]
等分配 $n_1=n_2=n/2$ 时
\[
n=\frac{4\sigma^2(z_{\alpha/2}+z_\beta)^2}{\theta^2}.\tag{6.3}
\]
若 $n_1=rn_2$，则
\[
n_2=\frac{(1+1/r)\sigma^2(z_{\alpha/2}+z_\beta)^2}{\theta^2},
\qquad n_1=rn_2,\quad n=(1+r)n_2.\tag{6.4}
\]

注意 $r\ne 1$ 时总样本量 $n$ **大于**等分配的值：把同样多的患者按 2:1 分，等于让较少的那一组承担更大的标准误，效率下降。要维持同样的 power，只能增加总人数。

### 6.2.3 例 6.2：连续终点的 168 与 189

设 $\theta=1$，$\sigma^2=4$，双侧 $\alpha=0.05$，power $90\%$。由 (6.3)：
\[
n=\frac{4\times 4\times(1.959964+1.281552)^2}{1^2}=168.1,
\]
即总量 168，每组 84。原书取 168。

若分配比 $2:1$（$r=2$），由 (6.4)：
\[
n_2=\frac{(1+1/2)\times 4\times(1.959964+1.281552)^2}{1}=63.0,
\quad n_1=126.1,
\]
总量 $189.1$。原书说「试验组 126、标准组 63」——这两个数加起来是 **189**，不是 168。这不是笔误，而是维持 90% power 的代价：不等分配使总量增加了约 12.5%。

下面的图复现原书图 6.2 的思想：固定总样本量 $n=168$，改变分配比 $r$，看 power 如何变化。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 6.2　分配比与检验效能（固定总样本量）</p>
    <p class="viz-sub">连续终点，$\sigma=2$，双侧 $\alpha=0.05$；横轴是 $r=n_1/n_2$，纵轴是 power。数据为教学构造，公式同 (6.3)–(6.4)。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="s6-n">总样本量 n <output id="s6-n-out">168</output></label>
        <input type="range" id="s6-n" min="100" max="320" step="2" value="168">
      </div>
      <div class="ctl">
        <label for="s6-theta">标准化效应 $\theta/\sigma$ <output id="s6-theta-out">0.50</output></label>
        <input type="range" id="s6-theta" min="0.30" max="0.75" step="0.01" value="0.50">
      </div>
    </div>
    <div id="fig62"></div>
    <div class="viz-readout" id="readout62"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>power 曲线</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>r=1, 2, 3</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig62");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var nEl = document.getElementById("s6-n");
    var thEl = document.getElementById("s6-theta");
    var nOut = document.getElementById("s6-n-out");
    var thOut = document.getElementById("s6-theta-out");

    function power(n, ratio, thetaOverSigma) {
      // se/sigma = (1+r)/sqrt(n r)
      var z = thetaOverSigma * Math.sqrt(n * ratio) / (1 + ratio);
      return C.pnorm(z - 1.959964) + C.pnorm(-z - 1.959964);
    }

    function draw() {
      var n = +nEl.value;
      var tos = +thEl.value;   // theta / sigma
      nOut.textContent = n;
      thOut.textContent = tos.toFixed(2);
      host.innerHTML = "";
      var chart = new C.Chart(host, {
        height: 300,
        xLabel: "分配比 r = n₁/n₂",
        yLabel: "power",
        xDomain: [0.2, 5],
        yDomain: [0, 1],
        xTicks: 6,
        yTicks: 5
      });
      chart.setScales([0.2, 5], [0, 1]).axes();
      var pts = [];
      for (var i = 0; i <= 160; i++) {
        var r = 0.2 + (5 - 0.2) * i / 160;
        pts.push([r, power(n, r, tos)]);
      }
      chart.line(pts, { color: "var(--series-1)", width: 2.6 });
      chart.hline(0.9, { color: "var(--line-strong)", dash: "3 4", label: "0.90" });
      chart.vline(1, { color: "var(--series-2)", dash: "3 4", label: "r=1" });
      var p1 = power(n, 1, tos), p2 = power(n, 2, tos), p3 = power(n, 3, tos);
      chart.dots([[1, p1], [2, p2], [3, p3]], { color: "var(--series-2)", r: 4.5 });
      document.getElementById("readout62").textContent =
        "n = " + n + "，θ/σ = " + tos.toFixed(2) + "。 " +
        "r=1: power = " + C.fmt(p1, 4) + "；" +
        "r=2: " + C.fmt(p2, 4) + "；" +
        "r=3: " + C.fmt(p3, 4) + "。 " +
        "相对等分配，2:1 损失 " + C.fmt(100 * (p1 - p2), 1) + " 个百分点；" +
        "若要把 2:1 的 power 补回 " + C.fmt(p1, 3) + "，总量需从 " + n +
        " 增到约 " + Math.ceil(n * Math.pow((1 + 2) / (2 * Math.sqrt(2)), 2) * 100) / 100 + "。";
    }

    [nEl, thEl].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：曲线在 $r=1$ 处最高；$r$ 离 1 越远，power 掉得越快。若总样本量固定为 168，2:1 的 power 约 0.86，而等分配约 0.90——损失约 3–4 个百分点。要补回这 3–4 个百分点，总量要从 168 增到约 189。图中读数会随 $n$ 与 $\theta/\sigma$ 变化，但「等分配最有效」的结论不变。

### 6.2.4 优效试验

优效试验是单侧问题：
\[
H_0:\theta\le 0\quad\text{versus}\quad H_1:\theta>0.
\]
把上面的 $z_{\alpha/2}$ 换成 $z_\alpha$，等分配时
\[
n=\frac{4\sigma^2(z_\alpha+z_\beta)^2}{\theta^2}.\tag{6.5}
\]
与双侧 (6.3) 相比，单侧检验在同样 $\alpha$ 下临界值更小，样本量更少；这不是「偷来的」power，而是因为单侧设计放弃了「新药更差」方向的推断。

### 6.2.5 非劣效试验

非劣效试验检验
\[
H_0:\theta\le -\delta_N\quad\text{versus}\quad H_1:\theta>-\delta_N.
\]
拒绝域为
\[
\frac{\bar Y_1-\bar Y_2+\delta_N}{\sigma\sqrt{1/n_1+1/n_2}}\ge z_\alpha.
\]
在 $H_1$ 下令 $Z=(\bar Y_1-\bar Y_2-\theta)/(\sigma\sqrt{1/n_1+1/n_2})$，则 power 为
\[
1-\beta=\Pr\left(Z\ge z_\alpha-\frac{\theta+\delta_N}{\sigma\sqrt{1/n_1+1/n_2}}\ \middle|\ H_1\right),
\]
于是
\[
\frac{\theta+\delta_N}{\sigma\sqrt{1/n_1+1/n_2}}=z_\alpha+z_\beta.
\]
等分配时
\[
n=\frac{4\sigma^2(z_\alpha+z_\beta)^2}{(\theta+\delta_N)^2}.\tag{6.6}
\]
实践中通常取 $\theta=0$（新药与标准治疗真实相同），于是 $n=4\sigma^2(z_\alpha+z_\beta)^2/\delta_N^2$。**界值越小，样本量按平方反比增长**：$\delta_N$ 减半，$n$ 变四倍。

**界值怎么定？** 原书 6.2.3 节列了三条路：

1. **临床判断**：研究者能容忍的最大劣化程度；
2. **监管要求**：根据既往试验与指南确定；
3. **推定安慰剂（putative placebo）**：用历史试验估计阳性对照相对安慰剂的效应，保留其中一定比例。例 6.6 就是这条路径：历史显示阳性对照比安慰剂高 20%，95% CI 下界 16%；取 $\delta_N=0.08$，即保留了下界效应的一半。

**领域共识**：$\delta_N$ 不能大于阳性对照相对安慰剂的最小预期效应，否则「非劣效」可能只是「两者都不如安慰剂」。这也是非劣效试验必须保留阳性对照、不能使用安慰剂的原因。

### 6.2.6 等效试验

等效试验检验
\[
H_0:|\theta|\ge\delta_E\quad\text{versus}\quad H_1:|\theta|<\delta_E.
\]
拒绝域由两个单侧检验组成：
\[
z_\alpha-\frac{\delta_E}{\sigma\sqrt{1/n_1+1/n_2}}
\le \frac{\bar Y_1-\bar Y_2}{\sigma\sqrt{1/n_1+1/n_2}}
\le -z_\alpha+\frac{\delta_E}{\sigma\sqrt{1/n_1+1/n_2}}.
\]
在 $H_1$ 下，power 近似为
\[
1-\beta\approx 2\Phi\left(-z_\alpha+\frac{\delta_E-|\theta|}{\sigma\sqrt{1/n_1+1/n_2}}\right)-1,
\]
由此
\[
\frac{\delta_E-|\theta|}{\sigma\sqrt{1/n_1+1/n_2}}=z_\alpha+z_{\beta/2}.
\]
等分配时
\[
n=\frac{4\sigma^2(z_\alpha+z_{\beta/2})^2}{(\delta_E-|\theta|)^2}.\tag{6.7}
\]
注意 $z_{\beta/2}$ 而不是 $z_\beta$：等效是双侧问题，$\beta$ 被分到两个方向，所以同样的 power 需要更多样本。实践中常取 $\theta=0$，得到 $n=4\sigma^2(z_\alpha+z_{\beta/2})^2/\delta_E^2$。

### 6.2.7 例 6.3：等效性试验的 740

设 $\delta_E=0.2$，$\sigma^2=1$，$\alpha=0.1$，power $85\%$，$\theta=0$。由 (6.7)：
\[
n=\frac{4\times 1\times(1.281552+1.439531)^2}{0.2^2}=740.4,
\]
即总量 740，每组 370。原书取 740。这里的 $\alpha=0.1$ 对应 90% 置信区间，常见于生物等效性试验；若用 95% CI（$\alpha=0.05$），样本量会明显增加。

**小结**：连续终点的四个公式只差三个地方——用 $z_{\alpha/2}$ 还是 $z_\alpha$、分母是 $\theta$ 还是 $\theta+\delta_N$ 或 $\delta_E-|\theta|$、以及等效性用 $z_{\beta/2}$。记住这三处，就不需要背四张表。

## 6.3 二分类终点：比例、合并方差与四个公式

### 6.3.1 相等性检验

设第 $k$ 组应答率 $p_k$，$k=1,2$，$\theta=p_1-p_2$。第 $k$ 组 $n_k$ 例中应答数 $X_k\sim\mathrm{Bin}(n_k,p_k)$，样本比例 $\bar Y_k=X_k/n_k$。检验
\[
H_0:\theta=0\quad\text{versus}\quad H_1:\theta\ne 0
\]
的合并方差（pooled）统计量为
\[
T_n=\frac{\bar Y_1-\bar Y_2}{\sqrt{\bar Y(1-\bar Y)(1/n_1+1/n_2)}},
\qquad
\bar Y=\frac{n_1\bar Y_1+n_2\bar Y_2}{n_1+n_2}.
\]
在原假设下 $\bar Y$ 是共同应答率的一致估计，$T_n$ 渐近标准正态。等价地，用 $\bar p=(n_1p_1+n_2p_2)/(n_1+n_2)$ 代替 $\bar Y$：
\[
T_n\approx\frac{\bar Y_1-\bar Y_2}{\sqrt{\bar p(1-\bar p)(1/n_1+1/n_2)}}.\tag{6.8}
\]
在 $H_1$ 下，
\[
T_n\sim\mathrm{N}\left(\frac{\theta}{\sqrt{\bar p(1-\bar p)(1/n_1+1/n_2)}},
\frac{p_1(1-p_1)/n_1+p_2(1-p_2)/n_2}{\bar p(1-\bar p)(1/n_1+1/n_2)}\right).
\]
令 $Z=(\bar Y_1-\bar Y_2-\theta)/\sqrt{p_1(1-p_1)/n_1+p_2(1-p_2)/n_2}$，在 $H_1$ 下 $Z\sim\mathrm{N}(0,1)$。由 power 条件可解出
\[
|\theta|=z_{\alpha/2}\sqrt{\bar p(1-\bar p)\left(\frac1{n_1}+\frac1{n_2}\right)}
+z_\beta\sqrt{\frac{p_1(1-p_1)}{n_1}+\frac{p_2(1-p_2)}{n_2}}.
\]
等分配 $n_1=n_2=n/2$ 时
\[
n=\frac{2}{\theta^2}\left\{z_{\alpha/2}\sqrt{2\bar p(1-\bar p)}
+z_\beta\sqrt{p_1(1-p_1)+p_2(1-p_2)}\right\}^2.\tag{6.9}
\]
若使用**不合并**方差的 Wald 统计量
\[
T_n=\frac{\bar Y_1-\bar Y_2}{\sqrt{\bar Y_1(1-\bar Y_1)/n_1+\bar Y_2(1-\bar Y_2)/n_2}},\tag{6.10}
\]
则等分配时
\[
n=\frac{2(z_{\alpha/2}+z_\beta)^2}{\theta^2}\{p_1(1-p_1)+p_2(1-p_2)\}.\tag{6.11}
\]
(6.9) 与 (6.11) 的差别在于：前者在**原假设**的方差下检验（score 检验的思路），后者在**备择假设**的方差下算样本量（Wald 检验的思路）。两者都渐近有效，数值略有不同。

### 6.3.2 例 6.4：952 与 946

设 $p_1=0.4$，$p_2=0.3$，$\theta=0.1$，双侧 $\alpha=0.05$，power $90\%$，等分配。由 (6.9)：
\[
n=\frac{2}{0.1^2}\left\{1.959964\sqrt{2\times0.35\times0.65}
+1.281552\sqrt{0.4\times0.6+0.3\times0.7}\right\}^2
=952.0,
\]
每组 476。由 (6.11)：
\[
n=\frac{2(1.959964+1.281552)^2}{0.1^2}(0.24+0.21)=945.7,
\]
每组 473。原书给出 952 与 946，与复算一致（四舍五入）。

**教学补充**：差异只有 6 例（0.6%），实际设计中不必纠结用哪一个；重要的是**事先指定**用哪个检验、哪个方差，并与分析计划一致。若样本量按 pooled 公式算，分析却用 unpooled 检验，power 会有轻微偏差。

### 6.3.3 优效试验

优效试验是单侧问题。把 (6.9) 中的 $z_{\alpha/2}$ 换成 $z_\alpha$：
\[
n=\frac{2}{\theta^2}\left\{z_\alpha\sqrt{2\bar p(1-\bar p)}
+z_\beta\sqrt{p_1(1-p_1)+p_2(1-p_2)}\right\}^2.\tag{6.12}
\]
不等分配时，原书给出
\[
n_2=\frac{1+1/r}{\theta^2}\left\{z_\alpha\sqrt{\bar p(1-\bar p)}
+z_\beta\sqrt{\frac{p_1(1-p_1)/r+p_2(1-p_2)}{1+1/r}}\right\}^2,\tag{6.13}
\]
其中 $\bar p=(rp_1+p_2)/(1+r)$。不合并方差的版本只需把大括号里的两项换成 $(z_\alpha+z_\beta)\sqrt{p_1(1-p_1)/r+p_2(1-p_2)}$，再乘 $(1+1/r)$？不——正确的写法是
\[
n_2=\frac{(z_\alpha+z_\beta)^2}{\theta^2}\left(\frac{p_1(1-p_1)}{r}+p_2(1-p_2)\right).\tag{6.14}
\]
（把 (6.11) 的等分配情形按 $n_1=rn_2$ 重推即可。）

### 6.3.4 例 6.5：162 与 3:1 的 159/53

设标准化疗对前列腺癌的应答率为 $20\%$，试验药预期翻倍到 $40\%$，即 $p_1=0.4$，$p_2=0.2$，$\theta=0.2$。单侧 $\alpha=0.025$，power $80\%$。

等分配时，$\bar p=0.3$：
\[
n=\frac{2}{0.2^2}\left\{1.959964\sqrt{2\times0.3\times0.7}
+0.841621\sqrt{0.24+0.16}\right\}^2=162.4,
\]
总量 162，每组 81。原书取 162。

3:1 分配时，按书中对 $\bar p$ 的定义，$\bar p=(3\times0.4+0.2)/4=0.35$。代入 (6.13)：
\[
n_2=\frac{1+1/3}{0.2^2}\left\{1.959964\sqrt{0.35\times0.65}
+0.841621\sqrt{\frac{0.4\times0.6/3+0.2\times0.8}{1+1/3}}\right\}^2
=55.6,
\]
于是 $n_1=166.9$，总量 222.5。原书说「试验组 159、标准组 53」，总量 212。复算表明：**书中的 159/53 相当于把 $\bar p$ 取成了未加权的 $(0.4+0.2)/2=0.30$**，此时 $n_2=52.5$、$n_1=157.4$，四舍五入后约为 53/159。按书自己给出的加权定义，3:1 应约为 56/167，总量 223。

这是原书例 6.5 的一个数值不一致（详见「原书问题记录」）。差异约 5%，不影响「不等分配增加总样本量」的定性结论，但引用具体数字时要注意口径。

### 6.3.5 非劣效试验

非劣效检验
\[
H_0:\theta\le-\delta_N\quad\text{versus}\quad H_1:\theta>-\delta_N
\]
的拒绝域为
\[
\frac{\bar Y_1-\bar Y_2+\delta_N}{\sqrt{\bar p(1-\bar p)(1/n_1+1/n_2)}}\ge z_\alpha.
\]
把 (6.9) 中的 $\theta$ 换成 $\theta+\delta_N$：
\[
n=\frac{2}{(\theta+\delta_N)^2}\left\{z_\alpha\sqrt{2\bar p(1-\bar p)}
+z_\beta\sqrt{p_1(1-p_1)+p_2(1-p_2)}\right\}^2.\tag{6.15}
\]
通常取 $p_1=p_2$，即 $\theta=0$。此时 $\bar p=p_1=p_2$，公式简化为
\[
n=\frac{2(z_\alpha+z_\beta)^2}{\delta_N^2}\{2p(1-p)\}
=\frac{4p(1-p)(z_\alpha+z_\beta)^2}{\delta_N^2}.\tag{6.16}
\]

### 6.3.6 例 6.6：推定安慰剂与 785

某新药非劣效于标准治疗，但毒性更低、给药更方便。历史研究显示阳性对照相对安慰剂的应答率差为 20%，95% CI 为 $[0.16,0.24]$。取 $\delta_N$ 为下界的一半：
\[
\delta_N=0.16/2=0.08.
\]
单侧 $\alpha=0.025$，power $80\%$，$p_1=p_2=0.2$。由 (6.16)：
\[
n=\frac{4\times0.2\times0.8\times(1.959964+0.841621)^2}{0.08^2}=784.9,
\]
即 785，每组约 393。原书取 785。

**这个例子最有价值的地方不是算术，而是界值的来源**：$\delta_N=0.08$ 不是从当前试验的数据估的，而是从历史试验的阳性对照效应中「保留一半」得到的。若历史证据很弱（CI 下界接近 0），$\delta_N$ 会很小，样本量会急剧膨胀；若保留比例取得太大，非劣效的临床意义又会被稀释。

### 6.3.7 等效试验

等效检验
\[
H_0:|\theta|\ge\delta_E\quad\text{versus}\quad H_1:|\theta|<\delta_E
\]
由两个单侧检验组成。把 (6.9) 中的 $\theta$ 换成 $\delta_E-|\theta|$，$z_\beta$ 换成 $z_{\beta/2}$：
\[
n=\frac{2}{(\delta_E-|\theta|)^2}\left\{z_\alpha\sqrt{2\bar p(1-\bar p)}
+z_{\beta/2}\sqrt{p_1(1-p_1)+p_2(1-p_2)}\right\}^2.\tag{6.17}
\]
实践中取 $\theta=0$。注意原书 6.3.5 节把等效检验写成「单侧假设」$H_0:|\theta|\ge\delta_E$；严格说这是一个**双侧**问题，由两个方向相反的单侧检验组成，所以用 $z_{\beta/2}$，显著性水平也是每个方向 $\alpha$。这是术语上的不严谨，不是公式错误。

### 6.3.8 四种设计的样本量公式总表

| 设计 | 连续终点（等分配，总量 $n$） | 二分类终点（等分配，总量 $n$） |
|---|---|---|
| 相等性（双侧） | $\dfrac{4\sigma^2(z_{\alpha/2}+z_\beta)^2}{\theta^2}$ | $\dfrac{2}{{\theta}^2}\left\{z_{\alpha/2}\sqrt{2\bar p(1-\bar p)}+z_\beta\sqrt{p_1q_1+p_2q_2}\right\}^2$ |
| 优效（单侧） | $\dfrac{4\sigma^2(z_\alpha+z_\beta)^2}{\theta^2}$ | $\dfrac{2}{{\theta}^2}\left\{z_\alpha\sqrt{2\bar p(1-\bar p)}+z_\beta\sqrt{p_1q_1+p_2q_2}\right\}^2$ |
| 非劣效（单侧） | $\dfrac{4\sigma^2(z_\alpha+z_\beta)^2}{(\theta+\delta_N)^2}$ | 同优效，$\theta\to\theta+\delta_N$ |
| 等效（双侧） | $\dfrac{4\sigma^2(z_\alpha+z_{\beta/2})^2}{(\delta_E-|\theta|)^2}$ | 同相等性，$\theta\to\delta_E-|\theta|$，$z_\beta\to z_{\beta/2}$ |

其中 $q_k=1-p_k$。二分类的「相等性」行用 pooled 方差；若用 unpooled，把大括号换成 $(z_{\alpha/2}+z_\beta)\sqrt{p_1q_1+p_2q_2}$，再乘相应系数。

**一个常见错误**：把非劣效的 $\delta_N$ 当成「允许的绝对差」直接加在 $\theta$ 上，却忘了 $\theta$ 可能是负的。公式里的 $\theta+\delta_N$ 必须用带符号的 $\theta$；若新药真实较差（$\theta<0$），有效分母变小，样本量变大。

## 6.4 生存终点：事件数才是样本量的核心

### 6.4.1 对数秩检验

设第 $k$ 组第 $i$ 名受试者的失效时间 $T_{ik}$，删失时间 $C_{ik}$，观测 $X_{ik}=\min(T_{ik},C_{ik})$，删失指示 $\Delta_{ik}=I(T_{ik}\le C_{ik})$。在独立删失下，$S_k(t)=P(T_{ik}>t)$ 用 Kaplan–Meier 估计。风险函数 $\lambda_k(t)=-\mathrm{d}\log S_k(t)/\mathrm{d}t$。

原假设为对所有 $t$ 有 $S_1(t)=S_2(t)$（等价于 $\lambda_1(t)=\lambda_2(t)$），备择为存在某个 $t$ 不等。当备择下风险成比例，
\[
H_1:\lambda_1(t)=\lambda_2(t)e^{\theta}
\quad\Longleftrightarrow\quad
\log\lambda_1(t)-\log\lambda_2(t)=\theta,
\]
对数秩检验的 power 最大。$\theta>0$ 表示第 1 组风险更高、生存更差；$\theta<0$ 表示第 1 组生存更好。

把汇总样本中所有互异失效时间排序，记为 $i=1,\dots,m$。在每个失效时间处构造 $2\times2$ 表：

| | 第 1 组 | 第 2 组 | 合计 |
|---|---|---|---|
| 失效数 | $D_{1i}$ | $D_{2i}$ | $D_i$ |
| 存活数 | $R_{1i}-D_{1i}$ | $R_{2i}-D_{2i}$ | $R_i-D_i$ |
| 风险人数 | $R_{1i}$ | $R_{2i}$ | $R_i$ |

在 $H_0$ 下给定边际计数，$D_{1i}$ 服从超几何分布，均值为 $R_{1i}D_i/R_i$，方差为
\[
\frac{R_{1i}R_{2i}D_i(R_i-D_i)}{R_i^2(R_i-1)}.
\]
对数秩统计量为
\[
T_n=\frac{\sum_{i=1}^m\left(D_{1i}-R_{1i}D_i/R_i\right)}
{\left[\sum_{i=1}^m\dfrac{R_{1i}R_{2i}D_i(R_i-D_i)}{R_i^2(R_i-1)}\right]^{1/2}},\tag{6.18}
\]
在 $H_0$ 下渐近标准正态。

**直觉**：每个失效时刻，如果第 1 组失效比「按风险人数比例应失效」更多，分子就为正；把所有时刻的「超额失效」累加，就是 log-rank 统计量。它比较的是整条生存曲线，而不是某一个时间点。

### 6.4.2 指数模型：事件数公式

假设生存时间服从指数分布 $T\sim\mathrm{Exp}(\lambda)$，则
\[
S(t)=e^{-\lambda t},\quad \lambda(t)=\lambda,\quad
\text{中位生存}=\frac{\log 2}{\lambda},\quad E(T)=\frac1\lambda.
\]
考虑等分配的双臂试验，检验单侧
\[
H_0:\lambda_1=\lambda_2\quad\text{versus}\quad H_1:\lambda_1>\lambda_2.
\]
当事件数相对风险人数较少、两组招募速率相近时，$R_{1i}\approx R_{2i}\approx R_i/2$，对数秩统计量的方差近似为
\[
\sum_{i=1}^m\frac{R_{1i}R_{2i}D_i}{R_i^2}\approx\sum_{i=1}^m\frac{D_i}{4}=\frac D4,
\]
其中 $D=\sum_i D_i$ 是总事件数。在 $H_1:\lambda_1/\lambda_2=e^\theta$（$\theta>0$）下，
\[
T_n\mid H_1\sim\mathrm{N}\left(\frac{\sqrt D\,\theta}{2},1\right).
\]
于是单侧 $\alpha$、power $1-\beta$ 所需的事件数为
\[
D=\frac{4(z_\alpha+z_\beta)^2}{\theta^2}.\tag{6.19}
\]
这就是著名的「事件数公式」：它只依赖 $\theta$、$\alpha$、$\beta$，与入组速度、随访长度、删失率**没有直接关系**。入组人数 $n$ 是第二步的事。

设招募期 $\tau_a$、随访期 $\tau_f$，试验总时长 $\tau_a+\tau_f$。若招募速率 $a(t)$，总入组人数
\[
n=\int_0^{\tau_a}a(t)\,\mathrm{d}t.
\]
只考虑行政删失时，期望事件数
\[
D=\int_0^{\tau_a}a(t)\left[1-\frac12\{S_1(\tau_a+\tau_f-t)+S_2(\tau_a+\tau_f-t)\}\right]\mathrm{d}t.\tag{6.20}
\]
若 $a(t)=a$ 为常数，指数模型下
\[
D=a\left[\tau_a-\frac{e^{\lambda_1\tau_a}-1}{2\lambda_1e^{\lambda_1(\tau_a+\tau_f)}}
-\frac{e^{\lambda_2\tau_a}-1}{2\lambda_2e^{\lambda_2(\tau_a+\tau_f)}}\right].\tag{6.21}
\]
在 $(a,\tau_a,\tau_f)$ 中固定任意两个，可解第三个。

### 6.4.3 例 6.7：脑肿瘤的 380 个事件

标准治疗中位生存 6 个月，新治疗预期延长到 8 个月。指数模型下
\[
\lambda_1=\frac{\log 2}{8}=0.08664,\qquad
\lambda_2=\frac{\log 2}{6}=0.11552,
\]
\[
\theta=\log(\lambda_1/\lambda_2)=\log(0.75)=-0.28768.
\]
单侧 $\alpha=0.025$，power $80\%$：
\[
D=\frac{4(1.959964+0.841621)^2}{0.28768^2}=379.4,
\]
取 380。原书取 380。

接下来固定 $D=380$，看三种招募/随访组合：

| 招募速率 $a$（人/月） | 随访 $\tau_f$（月） | 解出的招募期 $\tau_a$（月） | 入组人数 $n=a\tau_a$ |
|---|---|---|---|
| 25 | 24 | 15.97 | 399（取 400） |
| 20 | 12 | 21.72 | 434（原书取 22 月、440） |
| 20 | 6 | 24.00 | 481（原书取 480） |

第三行是给定 $\tau_a=24$、$\tau_f=6$，反解 $a=20.03$。原书取整为 $a=20$、$n=480$。

**读表要点**：

- 事件数 $D$ 固定为 380，随访越短，需要入组的人越多（399 → 434 → 481）。因为短随访意味着每个人贡献事件的机会更小。
- 若入组人数 $n$ 已经固定，可以延长随访来凑够事件数；但随访延长会增加成本、增加失访、推迟结论。
- 生存试验的样本量对话应该先问「需要多少事件」，再问「需要多少人、招多久」。直接说「我们要招 400 人」而不说事件数，是不完整的。

### 6.4.4 计数过程：非参数版本

不依赖指数分布时，引入计数过程 $N_{ik}(t)=I(X_{ik}\le t,\Delta_{ik}=1)$ 与风险过程 $Y_{ik}(t)=I(X_{ik}\ge t)$，以及鞅
\[
M_{ik}(t)=N_{ik}(t)-\int_0^tY_{ik}(u)\,\mathrm{d}\Lambda_k(u).
\]
记 $N_k=\sum_iN_{ik}$、$Y_k=\sum_iY_{ik}$、$Y=Y_1+Y_2$。$Y_k(t)/n_k$ 的极限记为 $\pi_k(t)=P(X_{ik}\ge t)$，$r=n_1/n_2$，则 $Y(t)/n$ 的极限为
\[
\pi(t)=\frac{r\pi_1(t)}{1+r}+\frac{\pi_2(t)}{1+r}.
\]
对数秩统计量可写成
\[
U_n=\frac1{\sqrt n}\int_0^\infty\left\{\frac{Y_2(t)}{Y(t)}\,\mathrm{d}N_1(t)
-\frac{Y_1(t)}{Y(t)}\,\mathrm{d}N_2(t)\right\}.
\]
在 $H_0:\Lambda_1=\Lambda_2=\Lambda$ 下，其方差估计依概率收敛到
\[
\sigma^2=\frac{r}{(1+r)^2}\int_0^\infty\frac{\pi_1(t)\pi_2(t)}{\pi(t)}\,\mathrm{d}\Lambda(t).\tag{6.22}
\]
若两组删失分布相同 $G_1=G_2=G$，则
\[
\sigma^2=\frac{r}{(1+r)^2}\int_0^\infty S(t)G(t)\,\mathrm{d}\Lambda(t)
=\frac{r}{(1+r)^2}P(\Delta=1).
\]
$r=1$ 时 $\sigma^2=P(\Delta=1)/4$。在局部备择 $H_1:\lambda_1=\lambda_2e^\theta$（$\theta$ 很小）下，$U_n$ 依分布收敛到 $\mathrm{N}(\mu,\sigma^2)$，其中
\[
\mu\approx\frac{\sqrt n\,\theta r}{(1+r)^2}\int_0^\infty\frac{\pi_1(t)\pi_2(t)}{\pi(t)}\,\mathrm{d}\Lambda(t).
\]
由 $z_\alpha+z_\beta=\mu/\sigma$ 可解出
\[
n=\frac{(1+r)^2(z_\alpha+z_\beta)^2}{rP(\Delta=1)\theta^2},
\qquad
D=nP(\Delta=1)=\frac{(1+r)^2(z_\alpha+z_\beta)^2}{r\theta^2}.\tag{6.23}
\]
$r=1$ 时
\[
n=\frac{4(z_\alpha+z_\beta)^2}{P(\Delta=1)\theta^2}.
\]
这与 (6.19) 一致：$D=4(z_\alpha+z_\beta)^2/\theta^2$，$n=D/P(\Delta=1)$。

**教学补充（$P(\Delta=1)$ 从哪来）**：它是由招募、随访、生存分布和删失共同决定的**事件概率**。实践中先用 (6.21) 或软件算出 $D$，再用历史数据估计 $P(\Delta=1)$，两者相除得到 $n$。若中途发现事件率低于预期，要么延长随访，要么增加入组——这正是 6.7 节样本量重估的动机之一。

## 6.5 相关数据：设计效应与有效样本量

### 6.5.1 连续数据的线性模型

纵向研究中，每名患者要重复测量 $K$ 次；眼科研究常以「每名患者双眼」为单位；牙科研究对同一受试者的多颗牙测量。此时同一个体内（或同一簇内）的观测相关，不同个体之间仍独立。忽略相关性会把标准误估小，power 虚高。

设 $Z_i=0$ 为对照、$Z_i=1$ 为试验，$Y_{ik}$ 为第 $i$ 人第 $k$ 次测量，$i=1,\dots,n$，$k=1,\dots,K$。边际线性模型
\[
Y_{ik}=\gamma+\theta Z_i+\epsilon_{ik},
\qquad
\epsilon_i=(\epsilon_{i1},\dots,\epsilon_{iK})^\top\sim\mathrm{N}_K(0,\sigma^2R),
\]
其中 $\sigma^2$ 是边际方差，$R$ 是 $K\times K$ 相关矩阵。检验 $H_0:\theta=0$ vs $H_1:\theta\ne0$，等分配时所需**簇数**为
\[
n=\frac{4(z_{\alpha/2}+z_\beta)^2\sigma^2}{\theta^2(1^\top R^{-1}1)}.\tag{6.24}
\]
若 $R$ 可交换，
\[
R=\begin{pmatrix}
1&\rho&\cdots&\rho\\
\rho&\ddots&&\vdots\\
\vdots&&\ddots&\rho\\
\rho&\cdots&\rho&1
\end{pmatrix},
\]
则 $1^\top R^{-1}1=K/\{1+(K-1)\rho\}$，于是
\[
n=\frac{4(z_{\alpha/2}+z_\beta)^2\sigma^2\{1+(K-1)\rho\}}{\theta^2K}.\tag{6.25}
\]
总观测数为 $nK$。与独立情形的有效样本量 $4(z_{\alpha/2}+z_\beta)^2\sigma^2/\theta^2$ 相比，观测总数被放大了
\[
\mathrm{DE}=1+(K-1)\rho
\]
倍。$\mathrm{DE}$ 就是**设计效应**（design effect）。$\rho=0$ 时 $\mathrm{DE}=1$；$\rho=1$ 时 $\mathrm{DE}=K$，即同一簇内的 $K$ 次测量等价于一次。

### 6.5.2 例 6.8：300 个簇、1800 次观测

设 $K=6$，$\rho=0.2$，$\theta=0.2$，$\sigma=1$，$\alpha=0.05$，power $85\%$。由 (6.25)：
\[
n=\frac{4(1.959964+1.036433)^2\times1\times\{1+5\times0.2\}}{0.2^2\times6}
=299.3,
\]
取 300 个簇，总观测 $300\times6=1800$。若 $\rho=0$，有效样本量为
\[
\frac{4(1.959964+1.036433)^2}{0.2^2}=897.8,
\]
约 900。设计效应 $1+5\times0.2=2$，正好把 900 翻倍到 1800。原书取 300 与 1800，与复算一致。

**直觉**：同一名患者的 6 次测量并不是 6 份独立信息；它们共享同一个人的基线，相关越高，重复测量带来的「新信息」越少。300 个簇 × 6 次 = 1800 次观测，但有效信息只相当于 900 个独立观测。

### 6.5.3 二分类数据的 logistic 模型

设 $Y_{ik}$ 为第 $i$ 人第 $k$ 次测量的二元结局，
\[
\operatorname{logit}(p_{ik})=\gamma+\theta Z_i.
\]
$p_0=e^\gamma/(1+e^\gamma)$，$p_1=e^{\gamma+\theta}/(1+e^{\gamma+\theta})$。检验 $H_0:\theta=0$ 等价于 $H_0:p_0=p_1$。等分配时所需簇数
\[
n=\frac{2(z_{\alpha/2}+z_\beta)^2\{p_0(1-p_0)+p_1(1-p_1)\}}{\theta^2(1^\top R^{-1}1)}.\tag{6.26}
\]
可交换相关下
\[
n=\frac{2(z_{\alpha/2}+z_\beta)^2\{p_0(1-p_0)+p_1(1-p_1)\}\{1+(K-1)\rho\}}{\theta^2K}.\tag{6.27}
\]
注意这里的 $\theta$ 是**对数优势比**，不是风险差。若要从风险差换到对数优势比，先用 $p_0,p_1$ 算出 $\theta=\log\{p_1/(1-p_1)\}-\log\{p_0/(1-p_0)\}$，再代入。

**教学补充（GEE 与混合模型）**：原书用 GEE 框架推导 (6.24)–(6.27)。GEE 的要点是：即使工作相关矩阵 $R$ 设错，稳健方差仍能给出一致的标准误；但样本量公式里的 $R$ 需要尽量接近真实相关结构，否则 power 可能不足。簇随机试验中，$K$ 是每簇人数，$\rho$ 是组内相关系数（ICC），设计效应 $1+(K-1)\rho$ 同样适用。若 ICC 未知，宁可取保守的上界，也不要把 $\rho$ 估小。

## 6.6 成组序贯：在试验中途看数据

固定样本设计只在一个预先算好的样本量上做一次最终分析。它简单、易执行，但不灵活：如果期中数据显示疗效压倒性地好，继续把患者留在较差的一组既不伦理也不经济；如果显示无效，继续入组也是浪费。成组序贯（group sequential）在试验过程中按管理上方便的时间点（每入组一定人数、每观察到一定事件数）做若干次分析，并预先设定停止边界。

**关键约束**：每多看一次数据，就多一次「因随机波动而越界」的机会。如果每次都用 $\alpha=0.05$，总 Ⅰ 类错误率会膨胀。成组序贯的全部数学，都是围绕「如何在多次检验中把总 $\alpha$ 控制在 0.05」展开的。

### 6.6.1 多重检验：FWER、闭合检验与 Bonferroni 家族

设同时检验 $K$ 个假设 $H_{01},\dots,H_{0K}$，参数空间
\[
\Theta=\left\{\theta:\bigcap_{k=1}^K H_{0k}\text{ 为真}\right\}.
\]
族错误率（FWER）控制在 $\alpha$，是指
\[
\sup_{\theta\in\Theta}\Pr(\text{至少拒绝一个 }H_{0k},k=1,\dots,K)\le\alpha.
\]
若每个检验都用 $\alpha=0.05$，FWER 会随 $K$ 膨胀。原书 6.6.1 节给出一张表（印刷页 189）：

| 检验次数 $K$ | 1 | 2 | 5 | 10 |
|---|---|---|---|---|
| 总体 Ⅰ 类错误率（原书） | 0.050 | 0.083 | 0.142 | 0.193 |

这张表容易误读。若 $K$ 次检验**相互独立**，FWER 是 $1-(1-0.05)^K$，即 $K=2$ 为 0.0975、$K=5$ 为 0.226、$K=10$ 为 0.401，远大于表中数字。表中的 0.083 对应的是**等间隔成组序贯**：两次分析的信息分数为 $1/2$ 与 $1$，两个 $Z$ 的相关系数为 $\sqrt{1/2}=0.707$，用第 6.6.6 节的递推复算得到 0.0828；$K=5$ 与 $K=10$ 分别约为 0.140 与 0.189，与书中 0.142/0.193 接近（差异来自数值方法）。所以：**0.083 不是「两次独立检验」的答案，而是「两次相关检验」的答案**。这是本章一个重要的口径问题，详见「原书问题记录」。

控制 FWER 的常用方法：

**（1）Bonferroni**：每个检验用 $\alpha/K$。最简单、最保守；只要 $\alpha_1+\cdots+\alpha_K=\alpha$，不要求均分，也能控制 FWER。

**（2）Holm 逐步下降**：把 $p$ 值从小到大排序 $p_{(1)}\le\cdots\le p_{(K)}$，依次与
\[
\frac{\alpha}{K},\frac{\alpha}{K-1},\dots,\alpha
\]
比较；一旦某个 $p_{(j)}$ 不超过对应的阈值，就拒绝 $H_{0(j)}$ 并继续；第一次不超过时停止，接受该假设及其后所有未检验的假设。Holm 只依赖 Bonferroni 不等式，不要求检验之间独立，因此适用范围很广。

**（3）Hochberg 逐步上升**：从最大的 $p$ 值开始，依次与 $\alpha,\alpha/2,\dots,\alpha/K$ 比较；若 $p_{(K)}<\alpha$，拒绝全部；否则看 $p_{(K-1)}<\alpha/2$，以此类推。Hochberg 通常比 Holm 更有 power，但要求检验统计量满足独立、或多元全正性（MTP2）、或相应的尺度混合条件（Sarkar 1998；Huang and Hsu 2007）。

**为什么 Holm/Hochberg 不能直接用于成组序贯？** 因为它们假设 $K$ 个检验的 $p$ 值可以同时获得、顺序可以重排；而成组序贯的检验是按时间**依次**进行的，第 2 次分析是否存在取决于第 1 次是否停止。时间顺序不能打乱，所以需要专门的 $\alpha$ 消耗方法。

**闭合检验（closed testing）**：若要拒绝 $H_{0k}$，需要所有包含 $H_{0k}$ 的交集假设都能在水平 $\alpha$ 下被拒绝。以三个假设为例，拒绝 $H_{01}$ 需要 $H_{01}$、$H_{01}\cap H_{02}$、$H_{01}\cap H_{03}$、$H_{01}\cap H_{02}\cap H_{03}$ 都能被拒绝。闭合检验是控制 FWER 的一般框架，Bonferroni 与 Holm 都是它的特例；6.1.3 节「非劣效顺带得出优效」也是它的应用。

### 6.6.2 Pocock 设计：恒定边界

Pocock (1977) 提出在试验过程中用**同一个临界常数**重复检验。设 $K$ 次分析，累计样本量 $N_k$，等分配，检验统计量
\[
Z_k=\frac{1}{\sqrt{N_k}\sigma}\sum_{i=1}^{N_k/2}(Y_{1i}-Y_{2i}),\qquad k=1,\dots,K.
\]
Pocock 临界常数 $c_{\mathrm{Po}}(K,\alpha)$ 满足
\[
\Pr\left(|Z_k|\ge c_{\mathrm{Po}}(K,\alpha)\text{ 在某个 }k\mid H_0\right)=\alpha.
\]
判定规则：在第 $k$ 次分析（$k<K$），若 $|Z_k|\ge c_{\mathrm{Po}}$，停止并拒绝 $H_0$；否则继续。最终分析同样与 $c_{\mathrm{Po}}$ 比较。

表 6.1 给出双侧 Pocock 常数（印刷页 192；下表逐格转录）：

| $K$ | $\alpha=0.01$ | $\alpha=0.05$ | $\alpha=0.10$ |
|---|---|---|---|
| 1 | 2.576 | 1.960 | 1.645 |
| 2 | 2.772 | 2.178 | 1.875 |
| 3 | 2.873 | 2.289 | 1.992 |
| 4 | 2.939 | 2.361 | 2.067 |
| 5 | 2.986 | 2.413 | 2.122 |
| 6 | 3.023 | 2.453 | 2.164 |
| 7 | 3.053 | 2.485 | 2.197 |
| 8 | 3.078 | 2.512 | 2.225 |
| 9 | 3.099 | 2.535 | 2.249 |
| 10 | 3.117 | 2.555 | 2.270 |

例如 $K=3$、$\alpha=0.05$ 时 $c_{\mathrm{Po}}=2.289$：三次分析都用 2.289，而不是 1.96。代价是边界比固定设计的 1.96 更严，所以同样 power 需要更多样本（见 6.6.7 的膨胀因子）。

**数值上怎么得到 2.289？** 用 6.6.6 节的递推：令 $b_1=b_2=b_3=c$，求使三次分析累计越界概率等于 0.05 的 $c$。我们复算得 2.291（网格 401），与表中 2.289 差 0.002，来自数值积分。

### 6.6.3 O'Brien–Fleming 设计：早期严、后期松

O'Brien–Fleming (1979) 的想法相反：早期期中分析应该**很难**拒绝，只有疗效极大时才提前停止；随着试验接近尾声，边界逐渐放宽。具体地，第 $k$ 次分析的边界为
\[
c_{\mathrm{OF}}(k,\alpha)=c_{\mathrm{OF}}(K,\alpha)\sqrt{\frac Kk}.
\]
最终分析用 $c_{\mathrm{OF}}(K,\alpha)$，第一次分析用 $c_{\mathrm{OF}}(K,\alpha)\sqrt K$，因此早期边界很宽。

表 6.2 给出最终阶段的 OF 常数（印刷页 193）：

| $K$ | $\alpha=0.01$ | $\alpha=0.05$ | $\alpha=0.10$ |
|---|---|---|---|
| 1 | 2.576 | 1.960 | 1.645 |
| 2 | 2.580 | 1.977 | 1.678 |
| 3 | 2.595 | 2.004 | 1.710 |
| 4 | 2.609 | 2.024 | 1.733 |
| 5 | 2.621 | 2.040 | 1.751 |
| 6 | 2.631 | 2.053 | 1.765 |
| 7 | 2.640 | 2.063 | 1.776 |
| 8 | 2.648 | 2.072 | 1.786 |
| 9 | 2.654 | 2.080 | 1.794 |
| 10 | 2.660 | 2.087 | 1.801 |

例如 $K=5$、$\alpha=0.05$ 时 $c_{\mathrm{OF}}(5,0.05)=2.040$，五次边界为
\[
2.040\sqrt{5/1}=4.562,\quad
2.040\sqrt{5/2}=3.226,\quad
2.040\sqrt{5/3}=2.634,\quad
2.040\sqrt{5/4}=2.281,\quad
2.040.
\]
前四次很难越过，最后一次几乎回到固定设计的 1.96。这正是 OF 设计的典型形状：**把 $\alpha$ 留到最后花**。

### 6.6.4 Wang–Tsiatis 族：用 $\gamma$ 调节形状

Wang and Tsiatis (1987) 提出
\[
c_{\mathrm{WT}}(k,\alpha,\gamma)=c_{\mathrm{WT}}(K,\alpha,\gamma)\left(\frac kK\right)^{\gamma-1/2},
\qquad k=1,\dots,K.
\]
当 $\gamma=1/2$ 时 $(k/K)^0=1$，退化为 Pocock 的恒定边界；当 $\gamma=0$ 时 $(k/K)^{-1/2}=\sqrt{K/k}$，退化为 OF。$\gamma$ 在 0 与 1/2 之间给出介于两者之间的边界。表 6.3 给出 $\alpha=0.05$、不同 $\gamma$ 下的最终临界常数（印刷页 194）：

| $K$ | $\gamma=0.1$ | $\gamma=0.25$ | $\gamma=0.4$ |
|---|---|---|---|
| 1 | 1.960 | 1.960 | 1.960 |
| 2 | 1.994 | 2.038 | 2.111 |
| 3 | 2.026 | 2.083 | 2.186 |
| 4 | 2.050 | 2.113 | 2.233 |
| 5 | 2.068 | 2.136 | 2.267 |
| 6 | 2.083 | 2.154 | 2.292 |
| 7 | 2.094 | 2.168 | 2.313 |
| 8 | 2.104 | 2.180 | 2.329 |
| 9 | 2.113 | 2.190 | 2.343 |
| 10 | 2.120 | 2.199 | 2.355 |

$\gamma$ 越小越接近 OF（早期更严、末期更松）；$\gamma$ 越大越接近 Pocock（边界更平）。下面的交互图把三类边界画在一起。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 6.3　成组序贯停止边界与膨胀因子</p>
    <p class="viz-sub">双侧 $\alpha=0.05$，$K$ 次等间隔分析；纵轴是临界常数，横轴是分析次序。曲线由 6.6.6 节的递推积分实时计算（网格 801），不是查表插值。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="s6-design">设计</label>
        <select id="s6-design">
          <option value="OF" selected>O'Brien–Fleming</option>
          <option value="Pocock">Pocock</option>
          <option value="WT">Wang–Tsiatis</option>
        </select>
      </div>
      <div class="ctl">
        <label for="s6-k">分析次数 K</label>
        <select id="s6-k">
          <option>2</option><option>3</option><option>4</option><option value="5" selected>5</option>
        </select>
      </div>
      <div class="ctl">
        <label for="s6-gamma">WT 的 γ</label>
        <select id="s6-gamma">
          <option value="0.1">0.10</option>
          <option value="0.25" selected>0.25</option>
          <option value="0.4">0.40</option>
        </select>
      </div>
      <div class="ctl">
        <label for="s6-power">目标 power</label>
        <select id="s6-power">
          <option value="0.8">80%</option>
          <option value="0.9" selected>90%</option>
          <option value="0.95">95%</option>
        </select>
      </div>
    </div>
    <div id="fig63"></div>
    <div class="viz-readout" id="readout63"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>停止边界</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>固定设计 1.96</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig63");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var designEl = document.getElementById("s6-design");
    var kEl = document.getElementById("s6-k");
    var gammaEl = document.getElementById("s6-gamma");
    var powerEl = document.getElementById("s6-power");
    var cache = {};

    function compute(key) {
      if (cache[key]) return cache[key];
      var K = +kEl.value;
      var t = [];
      for (var i = 1; i <= K; i++) t.push(i / K);
      var res = C.gsDesign(t, designEl.value, 0.05, +powerEl.value, +gammaEl.value, 801);
      cache[key] = res;
      return res;
    }

    function draw() {
      var K = +kEl.value;
      var t = [];
      for (var i = 1; i <= K; i++) t.push(i / K);
      var key = designEl.value + "|" + K + "|" + gammaEl.value + "|" + powerEl.value;
      var res = compute(key);
      host.innerHTML = "";
      var ymax = Math.max(5.2, Math.ceil(Math.max.apply(null, res.b) + 0.5));
      var chart = new C.Chart(host, {
        height: 320,
        xLabel: "分析次序 k",
        yLabel: "临界常数 c_k",
        xDomain: [0.7, K + 0.3],
        yDomain: [0, ymax],
        xTicks: K,
        yTicks: 6
      });
      chart.setScales([0.7, K + 0.3], [0, ymax]).axes();
      chart.hline(1.959964, { color: "var(--line-strong)", dash: "3 4", label: "1.96" });
      var pts = res.b.map(function (v, i) { return [i + 1, v]; });
      chart.line(pts, { color: "var(--series-1)", width: 2.8 });
      chart.dots(pts, { color: "var(--series-1)", r: 5 });
      for (var j = 0; j < pts.length; j++) {
        chart.label(pts[j][0], pts[j][1], C.fmt(pts[j][1], 2), { anchor: "middle", dy: -10 });
      }
      var designName = designEl.value === "OF" ? "O'Brien–Fleming"
        : designEl.value === "Pocock" ? "Pocock" : "Wang–Tsiatis (γ=" + gammaEl.value + ")";
      document.getElementById("readout63").textContent =
        designName + "，K=" + K + "，power=" + (100 * +powerEl.value).toFixed(0) + "%。 " +
        "边界 = [" + res.b.map(function (v) { return C.fmt(v, 3); }).join(", ") + "]。 " +
        "膨胀因子 IF = " + C.fmt(res.IF, 3) + "；若固定设计需 n=168，则总量约 " +
        Math.ceil(168 * res.IF) + "（表 6.4 的取整值可能差 1–2 例）。";
    }

    [designEl, kEl, gammaEl, powerEl].forEach(function (el) {
      el.addEventListener("change", draw);
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：

- 选 OF：边界从 4–5 开始，逐渐降到 2 附近；早期几乎不可能因优效而停止，末期几乎与固定设计一样容易。
- 选 Pocock：边界是一条水平线，约 2.3–2.4；每次分析的门槛相同。
- 选 WT 并调 $\gamma$：$\gamma$ 越小越像 OF，越大越像 Pocock。
- 同样的 power 下，OF 的 IF 最小（约 1.01–1.03），Pocock 的 IF 最大（约 1.10–1.23）。这解释了为什么 OF 更常用：它在保持 $\alpha$ 的同时，样本量代价最小。

### 6.6.5 信息分数与渐近分布

设按日历时间 $\tau_1,\dots,\tau_K$ 监测试验。$\theta$ 可以是均值差、风险差、风险比、优势比或对数风险比。定义**信息分数**
\[
t_k=\begin{cases}
N_k/N_K, & \text{正态或二分类终点},\\
D_k/D_K, & \text{生存终点},\\
\mathcal{I}_k/\mathcal{I}_K, & \text{一般情形},
\end{cases}
\]
其中 $\mathcal{I}_k=\{\operatorname{Var}(\hat\theta_k)\}^{-1}$ 是 Fisher 信息，$\hat\theta_k$ 是基于截至 $\tau_k$ 数据的 MLE。$t_k$ 从 0 增到 1，是试验的「标准化内部时间」；$t_K=1$ 对应最大信息 $\mathcal{I}_K$。

在 $t_k$ 处，Wald 统计量
\[
Z(t_k)=\frac{\hat\theta_k}{\{\operatorname{Var}(\hat\theta_k)\}^{1/2}}
=\hat\theta_k\sqrt{\mathcal{I}_k},\qquad k=1,\dots,K.
\]
联合分布为多元正态：
\[
Z(t_k)\sim\mathrm{N}(\theta\sqrt{\mathcal{I}_k},1),
\qquad
\operatorname{Cov}\{Z(t_j),Z(t_k)\}=\sqrt{\mathcal{I}_j/\mathcal{I}_k}
=\sqrt{t_j/t_k}\quad(j\le k).
\]
令漂移参数 $\eta=\theta\sqrt{\mathcal{I}_K}$，则
\[
Z(t_k)\sim\mathrm{N}(\eta\sqrt{t_k},1).
\]
再令
\[
W(t_k)=\sqrt{t_k}Z(t_k),
\]
则
\[
W(t_k)\sim\mathrm{N}(\eta t_k,t_k),\qquad
\operatorname{Cov}\{W(t_j),W(t_k)\}=t_j\quad(j\le k).
\]
$W(t_j)$ 与 $W(t_k)-W(t_j)$ 独立——这是**独立增量**性质，也是递推计算停止边界的基础。

**例 6.9（正态终点的协方差）**：设 $Y_{1i}\sim\mathrm{N}(\mu_1,\sigma^2)$，$Y_{2i}\sim\mathrm{N}(\mu_2,\sigma^2)$，$\theta=\mu_1-\mu_2$，等分配。第 $k$ 次分析的估计
\[
\hat\theta_k=\bar Y_1^{(k)}-\bar Y_2^{(k)}
=\frac{2}{N_k}\sum_{i=1}^{N_k/2}(Y_{1i}-Y_{2i}),
\]
\[
Z(t_k)=\frac{\sqrt{N_k}}{2\sigma}(\bar Y_1^{(k)}-\bar Y_2^{(k)}).
\]
对 $j\le k$，
\[
\operatorname{Cov}\{Z(t_j),Z(t_k)\}
=\left(\frac{2}{N_j}\cdot\frac{2}{N_k}\cdot\frac{N_j}{2}\sigma^2
+\frac{2}{N_j}\cdot\frac{2}{N_k}\cdot\frac{N_j}{2}\sigma^2\right)
\sqrt{\mathcal{I}_j\mathcal{I}_k}
=\sqrt{\mathcal{I}_j/\mathcal{I}_k}.
\]
第一项来自两组均值，第二项同理；交叉项因两组独立而为零。这个推导说明：**协方差只由信息分数决定，与具体终点无关**——只要 $Z(t_k)$ 是 MLE 的标准化，渐近多元正态与 $\sqrt{t_j/t_k}$ 的相关结构就成立。

### 6.6.6 停止边界的计算

设边界 $c_1,\dots,c_K$。在首个满足
\[
|Z(t_1)|<c_1,\dots,|Z(t_{k-1})|<c_{k-1},\quad |Z(t_k)|\ge c_k
\]
的时刻停止并拒绝 $H_0$。为控制 $\alpha$，需
\[
\Pr\left\{\bigcap_{k=1}^K(|Z(t_k)|<c_k)\ \middle|\ H_0\right\}=1-\alpha.\tag{6.28}
\]
单凭 (6.28) 不能唯一确定 $c_k$——有 $K$ 个未知数，只有一个方程。$\alpha$ 消耗函数给出额外的 $K-1$ 个约束：预先指定单调递增的 $\alpha(t)$，$\alpha(0)=0$，$\alpha(1)=\alpha$，并要求第 $k$ 次分析后累计花掉的 $\alpha$ 为 $\alpha(t_k)$。

两个常用消耗函数：

**Pocock 型**：
\[
\alpha(t)=\alpha\log\{1+(e-1)t\},\qquad t\in[0,1].
\]
它给出近似恒定的边界；$K=4$ 时复算边界约 2.368、2.368、2.359、2.348，接近 Pocock 的 2.361。

**O'Brien–Fleming 型**：
\[
\alpha(t)=2-2\Phi\left(\frac{z_{\alpha/2}}{\sqrt t}\right).\tag{6.29}
\]
它给出早期极严、末期放宽的边界；$K=4$、$\alpha=0.05$ 时复算边界约 3.920、2.774、2.298、2.040，与 OF 设计的 4.05、2.86、2.34、2.02 接近（差异来自消耗函数是近似）。

> **原书排版问题**：原书印刷页 198 把 OF 消耗函数写成
> \[
> \alpha(t)=4-4\Phi\left(\frac{z_{\alpha/4}}{\sqrt t}\right).
> \]
> 这个式子在 $t=0.25$ 时给出 $\alpha(t)\approx3.9999>1$，不可能是一个累积错误率；它是一个笔误。正确形式是 (6.29)。详见「原书问题记录」。

给定 $\alpha(t)$，递归求解：
\[
\begin{aligned}
\alpha(t_1)&=\Pr(|Z(t_1)|\ge c_1\mid H_0),\\
\alpha(t_2)&=\alpha(t_1)+\Pr(|Z(t_1)|<c_1,\ |Z(t_2)|\ge c_2\mid H_0),\\
&\ \vdots\\
\alpha(t_K)&=\alpha(t_{K-1})+\Pr(|Z(t_1)|<c_1,\dots,|Z(t_{K-1})|<c_{K-1},\ |Z(t_K)|\ge c_K\mid H_0).
\end{aligned}
\]
每个方程只含一个新未知数 $c_k$，因为前面的 $c_1,\dots,c_{k-1}$ 已解出，且 $Z(t_k)$ 在给定前面的条件分布是已知的正态。实际计算用数值积分；本书的 R 脚本与浏览器图都用「子密度递推 + 梯形积分」。

**为什么累计越界概率等于 $\alpha(t_K)$？** 把各次增量相加：
\[
\alpha(t_1)+\{\alpha(t_2)-\alpha(t_1)\}+\cdots+\{\alpha(t_K)-\alpha(t_{K-1})\}=\alpha(t_K)=\alpha.
\]
这就是「$\alpha$ 消耗」的字面含义：每看一次数据，花掉一点 $\alpha$，到试验结束正好花完。

### 6.6.7 样本量与膨胀因子

边界确定后，power 由漂移参数 $\eta$ 决定：
\[
\Pr\left\{\bigcap_{k=1}^K(|Z(t_k)|<c_k)\ \middle|\ H_1\right\}=\beta.\tag{6.30}
\]
解出满足 (6.30) 的 $\eta$，所需最大信息为
\[
\mathcal{I}_K=\left(\frac{\eta}{\theta}\right)^2.
\]
对连续终点，等分配时 $\operatorname{Var}(\hat\theta_K)=4\sigma^2/N_K$，所以
\[
N_K=4\sigma^2\mathcal{I}_K.
\]
对二分类终点，
\[
\operatorname{Var}(\hat\theta_K)=\frac{2\{p_1(1-p_1)+p_2(1-p_2)\}}{N_K},
\qquad
N_K=2\{p_1(1-p_1)+p_2(1-p_2)\}\mathcal{I}_K.
\]
把最大信息写成「固定设计信息 × 膨胀因子」：
\[
\mathcal{I}_K=\left(\frac{z_{\alpha/2}+z_\beta}{\theta}\right)^2\times\mathrm{IF},
\qquad
\mathrm{IF}=\left(\frac{\eta}{z_{\alpha/2}+z_\beta}\right)^2.\tag{6.31}
\]
于是连续终点
\[
N_K=\frac{4\sigma^2(z_{\alpha/2}+z_\beta)^2}{\theta^2}\times\mathrm{IF},
\]
二分类终点
\[
N_K=\frac{2(z_{\alpha/2}+z_\beta)^2}{\theta^2}\{p_1(1-p_1)+p_2(1-p_2)\}\times\mathrm{IF}.
\]
表 6.4 给出常见配置的 IF（印刷页 201；下表逐格转录）：

| 消耗函数 | $K$ | power 80% | power 90% | power 95% |
|---|---|---|---|---|
| Pocock | 2 | 1.11 | 1.10 | 1.09 |
| Pocock | 3 | 1.17 | 1.15 | 1.14 |
| Pocock | 4 | 1.20 | 1.18 | 1.17 |
| Pocock | 5 | 1.23 | 1.21 | 1.19 |
| O'Brien–Fleming | 2 | 1.01 | 1.01 | 1.01 |
| O'Brien–Fleming | 3 | 1.02 | 1.02 | 1.02 |
| O'Brien–Fleming | 4 | 1.02 | 1.02 | 1.02 |
| O'Brien–Fleming | 5 | 1.03 | 1.03 | 1.02 |

我们的递推复算：Pocock $K=3$、90% 为 1.151；OF $K=5$、90% 为 1.026；与表中 1.15、1.03 一致。IF 只乘在**总量**上，不是每组；若先算出每组样本量再乘 IF，会少乘一半。

### 6.6.8 例 6.10：168 的固定设计，怎么变成 194 或 174

连续终点，$\theta=1$，$\sigma^2=4$，双侧 $\alpha=0.05$，$\beta=0.1$。固定设计
\[
n=\frac{4\times4\times(1.959964+1.281552)^2}{1}=168.1,
\]
取 168，每组 84。

**Pocock，$K=3$**：$c_{\mathrm{Po}}=2.289$，IF 取 1.15，
\[
N_{\mathrm{Po}}=168\times1.15=193.2,
\]
取 194。每次分析约 $194/3=64.7$ 人，原书说「每组约 64 人」；严格说应是每批约 65 人（或总量 195）。三次分析都用 2.289 比较，首次越界即停止。

**OF，$K=5$**：$c_{\mathrm{OF}}(5,0.05)=2.040$，IF 取 1.03，
\[
N_{\mathrm{OF}}=168\times1.03=173.0,
\]
取 174。五次边界为 4.562、3.226、2.634、2.281、2.040。每次分析约 $174/5=34.8$ 人，原书说「每组约 36 人」；若真按 36 人 × 5 = 180，IF 应为 $180/168=1.071$，与 1.03 不符。更合理的读法是「每批约 35 人」。这两处都是取整口径的小问题，不影响方法本身。

**为什么 OF 的 IF 更小？** 因为 OF 把大部分 $\alpha$ 留到最终分析，早期几乎不花 $\alpha$；而 Pocock 每次花差不多的 $\alpha$，为了控制总错误率，每次边界都要提高，导致整体信息损失更大。直观上，OF 更「珍惜」早期数据，只在证据极强时才提前停止。

### 6.6.9 无效停止边界

有效性边界控制「无效时误判有效」；无效性（futility）边界控制「有效时因样本量不足而错失」。在 $H_1$ 下越过无效边界的概率是 $\beta$，由此引出 $\beta$ 消耗函数。与 $\alpha$ 消耗平行，递归求解下界 $l_k$ 与上界 $u_k$：
\[
\alpha(t_1)=\Pr\{Z(t_1)\ge u_1\mid H_0\},
\qquad
\beta(t_1)=\Pr\{Z(t_1)\le l_1\mid H_1\},
\]
对 $k=2,\dots,K$，
\[
\alpha(t_k)=\alpha(t_{k-1})+\Pr\{l_1<Z(t_1)<u_1,\dots,l_{k-1}<Z(t_{k-1})<u_{k-1},Z(t_k)\ge u_k\mid H_0\},
\]
\[
\beta(t_k)=\beta(t_{k-1})+\Pr\{l_1<Z(t_1)<u_1,\dots,l_{k-1}<Z(t_{k-1})<u_{k-1},Z(t_k)\le l_k\mid H_1\},
\]
其中 $\alpha(t_K)=\alpha$，$\beta(t_K)=\beta$。还要选一个漂移参数 $\eta$，使 $l_K=u_K$——两条边界在最终分析处相交，试验结束时必须给出明确结论：要么拒绝 $H_0$（优效），要么接受 $H_0$（无效）。

**教学补充（binding vs non-binding）**：如果无效边界是**约束性**的（binding），一旦越过就必须停止，$\beta$ 消耗会影响最终检验的实际 $\alpha$；如果是**非约束性**的（non-binding），越过边界只是建议，最终分析仍可按原 $\alpha$ 进行，实际 $\alpha$ 可能略高于名义值。监管试验通常要求明确写清采用哪一种。原书没有展开这一点，但它是实际设计审评中的常见问题。

### 6.6.10 重复置信区间

成组序贯试验中，每次期中分析都可以给出一个置信区间。设第 $k$ 次分析的 MLE $\hat\theta_k$、信息 $\mathcal{I}_k$、边界 $c_k$。在 $H_0$ 下 $Z(t_k)\sim\mathrm{N}(0,1)$，且
\[
\Pr\left\{\bigcap_{k=1}^K(|Z(t_k)|<c_k)\ \middle|\ H_0\right\}=1-\alpha.
\]
在 $H_1$ 下 $Z(t_k)-\theta\sqrt{\mathcal{I}_k}\sim\mathrm{N}(0,1)$，协方差结构不变。于是第 $k$ 个**重复置信区间**为
\[
\left(\hat\theta_k-\frac{c_k}{\sqrt{\mathcal{I}_k}},\
\hat\theta_k+\frac{c_k}{\sqrt{\mathcal{I}_k}}\right),
\]
并且
\[
\Pr\left(\hat\theta_k-\frac{c_k}{\sqrt{\mathcal{I}_k}}<\theta<
\hat\theta_k+\frac{c_k}{\sqrt{\mathcal{I}_k}},\ \text{对所有 }k=1,\dots,K\right)=1-\alpha.
\]
注意这里的 $1-\alpha$ 是**整条路径同时覆盖**的概率，不是「每次分析各自 95%」。若在每次期中分析都报一个普通的 95% CI，同时覆盖的概率会远低于 95%；重复 CI 用更宽的 $c_k$ 换取了同时覆盖的保证。

## 6.7 自适应设计：期中改样本量，还能控制 $\alpha$ 吗？

### 6.7.1 动机：固定样本的三个不确定性

固定样本设计需要事先知道三个量：效应量 $\theta$、方差 $\sigma^2$、以及事件率/入组速度。它们通常来自 Ⅱ 期或历史数据，而 Ⅱ 期样本小、人群不同、终点不同，估计很不稳。后果有两种：

- 高估 $\theta$ 或低估 $\sigma$：样本量不足，试验做到最后 p 值落在 0.05–0.10 之间，明明有效却不敢下结论；
- 低估 $\theta$ 或高估 $\sigma$：样本量过大，浪费资源，延迟上市。

**作者观点**：成组序贯虽然能提前停止，但它仍然要求事先固定最大样本量或最大分析次数；真正的自适应设计允许根据期中数据**重新估计样本量**，在保持 $\alpha$ 的前提下把试验延长到足够 power。这是 6.7 节的主线。

先看固定设计在真实效应偏离假设时的 power（$n=168$，$\sigma=2$，双侧 $\alpha=0.05$）：

| 真实 $\theta$ | 0.5 | 0.75 | 1.0 | 1.25 |
|---|---|---|---|---|
| power | 0.367 | 0.681 | 0.900 | 0.982 |

若真实效应只有设计值的一半，power 从 90% 掉到 37%。这就是「样本量重估」要解决的问题。

### 6.7.2 Fisher 组合检验：把两个阶段的证据乘起来

两阶段自适应设计把试验分成互不重叠的样本：阶段 1 有 $n_1$ 人，阶段 2 有 $n_2$ 人。两阶段分别检验同一个 $H_0$，得到 $p_1,p_2$。在 $H_0$ 下，若两阶段独立，$p_1,p_2$ 独立且服从 Uniform(0,1)。Fisher 组合统计量
\[
-2(\log p_1+\log p_2)\sim\chi^2_4,
\]
于是拒绝域为
\[
p_1p_2\le c_\alpha\equiv e^{-\chi^2_{4,\alpha}/2}.\tag{6.32}
\]
$\alpha=0.05$ 时 $c_{0.05}=e^{-\chi^2_{4,0.95}/2}=0.0087$。

两阶段的具体流程可以写成：

- 若 $p_1\le\alpha_0$，停止并拒绝 $H_0$；
- 若 $p_1\ge\alpha_1$，停止并接受 $H_0$（无效）；
- 若 $\alpha_0<p_1<\alpha_1$，继续入组 $n_2$ 人（$n_2$ 可以依赖阶段 1 数据）；
- 试验结束后，若 $p_1p_2\le c_\alpha$，拒绝 $H_0$；否则接受。

为保持总 $\alpha$，给定 $\alpha_1$ 时 $\alpha_0$ 由
\[
\alpha_0+\int_{\alpha_0}^{\alpha_1}\frac{c_\alpha}{p_1}\,\mathrm{d}p_1
=\alpha_0+c_\alpha(\log\alpha_1-\log\alpha_0)=\alpha\tag{6.33}
\]
解出。原书表（印刷页 207）给出 $\alpha=0.05$、$c_\alpha=0.0087$ 时：

| $\alpha_1$ | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 |
|---|---|---|---|---|---|---|
| $\alpha_0$ | 0.0426 | 0.0348 | 0.0299 | 0.0263 | 0.0233 | 0.0207 |

**直觉**：$\alpha_0$ 是「早期就能拒绝」的门槛，$\alpha_1$ 是「早期就放弃」的门槛。$\alpha_1$ 越大（越容易因无效而停），$\alpha_0$ 越小（早期拒绝的门槛越严），因为要把更多的 $\alpha$ 留给阶段 2。

**教学补充（Fisher 组合的局限）**：Fisher 组合只用了两个 $p$ 值，丢弃了效应方向与大小；如果阶段 1 的效应方向与阶段 2 相反，乘积仍可能显著。实际设计常用加权组合、逆正态组合或条件误差函数，并预先规定阶段 2 的样本量规则。Fisher 组合的价值在于它提供了一个**最简的可证明 $\alpha$ 控制框架**，而不是最优的功效设计。

### 6.7.3 条件检验效能与样本量重估

Fisher 组合回答了「怎么组合」，但没有回答「阶段 2 招多少人」。Proschan and Hunsberger (1995) 用**条件检验效能**（conditional power, CP）来定 $n_2$。

设连续终点、等分配，阶段 1 的标准化统计量
\[
Z_1=\frac{\sqrt{n_1}(\bar Y_1-\bar Y_2)}{2\sigma}.
\]
阶段 2 再招 $n_2$ 人，样本均值差记为 $\bar X_1-\bar X_2$。最终统计量
\[
Z=\frac{n_1(\bar Y_1-\bar Y_2)+n_2(\bar X_1-\bar X_2)}{2\sigma\sqrt{n_1+n_2}}.
\]
给定 $Z_1=z$ 与真实效应 $\theta$，条件检验效能为
\[
\mathrm{CP}_\theta(n_2,c\mid Z_1=z)
=1-\Phi\left(\frac{\sqrt{n_1+n_2}\,c-\sqrt{n_1}\,z}{\sqrt{n_2}}
-\frac{\sqrt{n_2}\,\theta}{2\sigma}\right),\tag{6.34}
\]
其中 $c$ 是最终检验的临界值。这个式子的推导：最终 $Z$ 在给定 $Z_1$ 下服从正态，均值 $(\sqrt{n_1}z+n_2\theta/(2\sigma))/\sqrt{n_1+n_2}$，方差 $n_2/(n_1+n_2)$。

**直接按 (6.34) 调 $n_2$ 会破坏 $\alpha$**：$c$ 固定、$n_2$ 依赖 $Z_1$，最终检验的实际错误率不再是 $\alpha$。Proschan–Hunsberger 的解法是引入**条件错误函数** $F(z)$：它是 $[0,1]$ 上的增函数，满足
\[
\int F(z)\phi(z)\,\mathrm{d}z=\alpha.
\]
给定 $Z_1=z$，令
\[
\mathrm{CP}_0(n_2,c\mid Z_1=z)=F(z),
\]
即「在 $H_0$ 下，阶段 1 观察到 $z$ 后，最终拒绝的条件概率恰好是 $F(z)$」。由此解出
\[
c(n_2,z)=\frac{\sqrt{n_1}z+\sqrt{n_2}\,z_{F(z)}}{\sqrt{n_1+n_2}}.\tag{6.35}
\]
再令条件 power 达到 $1-\beta$：
\[
\mathrm{CP}_\theta(n_2,c\mid Z_1=z)=1-\Phi\left(z_{F(z)}-\frac{\sqrt{n_2}\theta}{2\sigma}\right)=1-\beta,
\]
得到
\[
n_2=\frac{4\sigma^2(z_{F(z)}+z_\beta)^2}{\theta^2}.\tag{6.36}
\]
若用阶段 1 的 MLE $\hat\theta$ 代替 $\theta$，并用 $Z_1=\sqrt{n_1}\hat\theta/(2\sigma)$，则
\[
n_2=\frac{(z_{F(z)}+z_\beta)^2}{z^2}\,n_1,\tag{6.37}
\]
\[
c(n_2,z)=\frac{z^2+z_{F(z)}(z_{F(z)}+z_\beta)}
{\sqrt{z^2+(z_{F(z)}+z_\beta)^2}}.\tag{6.38}
\]

**关键点**：无论 $n_2$ 怎么选，(6.35) 都保证精确的 $\alpha$ 水平，因为最终临界值 $c(n_2,z)$ 随 $n_2$ 与 $z$ 调整，把条件错误率恰好控制在 $F(z)$。这就是「样本量可以依赖数据，但临界值必须一起调整」的含义。

**一个重要的细节（教学补充）**：如果取 $F(z)\equiv\alpha$（常数），(6.36) 变成 $n_2=4\sigma^2(z_\alpha+z_\beta)^2/\theta^2$，与 $z$ 无关——样本量并没有自适应。要让 $n_2$ 随 $z$ 变化，$F(z)$ 必须随 $z$ 增大，例如采用固定设计条件下的条件错误函数。换句话说，**「用条件 power 重估样本量」不是免费的；你必须先选定一个合法的 $F$，而 $F$ 的选择决定了适应性的强弱与 $\alpha$ 的分配**。

**数值例子**：设 $n_1=84$，$n_2=84$，$\theta=1$，$\sigma=2$，$c=1.96$。若 $Z_1=1.0$：
\[
\mathrm{CP}=1-\Phi\left(\frac{\sqrt{168}\times1.96-\sqrt{84}\times1.0}{\sqrt{84}}-\frac{\sqrt{84}\times1}{4}\right)
=1-\Phi(-0.519)=0.698.
\]
若 $Z_1=1.5$，CP 升到 0.846；若把阶段 2 缩到 $n_2=28$，CP 降到 0.193。这个例子说明：CP 对 $Z_1$ 与 $n_2$ 都很敏感，不能只看「期中 p 值是否显著」。

### 6.7.4 自适应成组序贯

成组序贯与自适应设计可以结合。经典成组序贯要求各阶段样本量不依赖数据；自适应成组序贯允许第 $k$ 阶段的样本量 $n_k$ 依赖前 $k-1$ 阶段的数据。一个常用的构造是：

设第 $k$ 阶段的统计量 $Z_k$ 在 $H_0$ 下独立标准正态（阶段内），累计统计量
\[
T_k=\frac{1}{\sqrt k}\sum_{j=1}^k Z_j.\tag{6.39}
\]
若各阶段样本量相等，$T_k$ 就是经典的累计 $Z$；若样本量不等，只要 $Z_1,\dots,Z_K$ 条件独立且各自标准正态，$T_k$ 仍可用于经典停止边界。把 (6.39) 改写成
\[
T_k=\frac{1}{\sqrt k}\sum_{j=1}^k\Phi^{-1}(1-p_j),
\]
其中 $p_j$ 是第 $j$ 阶段的 $p$ 值。Lehmacher and Wassmer (1999) 证明：只要各阶段统计量条件独立且标准正态，阶段样本量的自适应变化不影响成组序贯检验的 $\alpha$ 控制。Cui、Hung、Wang (1999) 用预设定权重的组合原则；Müller and Schäfer (2001) 把自适应期中分析嵌入经典成组序贯。Tsiatis and Mehta (2003) 则比较后认为，在某些情形下经典成组序贯比两阶段自适应设计更有效。

**直觉**：自适应成组序贯把「样本量重估」与「提前停止」放在同一个框架里：每一阶段结束时，既可以因优效/无效停止，也可以根据累积数据调整下一阶段样本量；只要阶段间保持条件独立，并用合适的组合统计量，总 $\alpha$ 仍受控。

### 6.7.5 自设计：固定组大小、让组数随机

Fisher (1998)、Shen and Fisher (1999)、Yin and Shen (2005a, 2005b) 提出另一条路：**固定每组的样本量 $n_k$，让组的总数 $K$ 在试验中自适应地增加或停止**。这是作者本人参与的方法，属于作者观点，读者应把它与前面的 $\alpha$ 消耗方法对照看。

设第 $k$ 组标准化统计量
\[
S_k=\frac{\sqrt{n_k}(\bar Y_{1k}-\bar Y_{2k})}{2\sigma}
\sim\mathrm{N}\left(\frac{\sqrt{n_k}\theta}{2\sigma},1\right).
\]
试验以 $K$ 组结束时，最终统计量是加权和
\[
T_K=\sum_{k=1}^K w_kS_k,\qquad \sum_{k=1}^K w_k^2=1.
\]
在 $H_0$ 下 $T_K\sim\mathrm{N}(0,1)$，若 $T_K\ge z_\alpha$ 则拒绝。

权重 $w_k$ 由条件样本量 $N_k^*$ 决定。假设已有 $k-1$ 组，把下一组当作最后一组，为达到 power $1-\beta$ 所需的总样本量
\[
N_k^*=\frac{4\sigma^2}{\hat\theta_{k-1}^2}
\left\{\frac{z_\alpha-\sum_{j=1}^{k-1}w_jS_j}
{(1-\sum_{j=1}^{k-1}w_j^2)^{1/2}}+z_\beta\right\}^2.\tag{6.40}
\]
观测到的效应 $\hat\theta_{k-1}$ 越大，$N_k^*$ 越小。第 $k$ 组的权重取
\[
w_k=\left\{\frac{n_k}{N_k^*}\left(1-\sum_{j=1}^{k-1}w_j^2\right)\right\}^{1/2}.\tag{6.41}
\]
决策规则：

- 若 $\sum_{j=1}^k w_j^2<1$：还需要更多数据，若未因无效停止，继续入组下一组；
- 若 $\sum_{j=1}^k w_j^2>1$：第 $k$ 组就是最后一组，权重改为 $(1-\sum_{j=1}^{k-1}w_j^2)^{1/2}$；
- 试验结束时，若 $T_K\ge z_\alpha$，拒绝 $H_0$；否则接受。

**直觉**：权重与条件样本量成反比——如果当前数据提示需要很大的样本量才能达到 power，就给下一组较小的权重，避免让一组数据主导结论；如果当前效应很大、所需样本量很小，就给下一组较大的权重，尽快结束。第一组的权重不能太小，因为自适应调整之前需要足够的数据。

**教学补充（代价）**：自适应设计不是「免费的灵活性」。它需要：
- 期中数据的快速清理与锁库，否则样本量调整滞后；
- 独立统计师/DSMB 的严格操作，避免揭盲；
- 预先写清所有调整规则，否则 $\alpha$ 控制失效；
- 监管沟通，因为样本量重估、无缝Ⅱ/Ⅲ期等设计的接受度因地区而异。

原书在 6.7 节末尾也指出：无论设计多自适应，关键问题始终是**保持 Ⅰ 类错误率**；适应性越强，后勤与信息跟踪越复杂。

## 6.8 因果性与不依从：ITT、PP、AT 与工具变量

### 6.8.1 反事实与平均因果效应

随机化的目的是让两组患者在可观测与不可观测特征上「平均而言相似」，从而把组间差异归因于治疗。设治疗 1 为试验药、治疗 0 为对照，$\tilde Y_1,\tilde Y_0$ 为同一受试者在两种治疗下的**反事实**结局。现实中只能观察到其中一个：
\[
Y_i=\tilde Y_{1i}I(A_i=1)+\tilde Y_{0i}I(A_i=0).
\]
总体平均因果效应
\[
\theta=E(\tilde Y_1)-E(\tilde Y_0).
\]
随机化保证 $A_i$ 与 $(\tilde Y_{1i},\tilde Y_{0i})$ 独立，因此
\[
\theta=E(Y_i\mid A_i=1)-E(Y_i\mid A_i=0),
\]
样本均值差
\[
\hat\theta=\frac{\sum_iY_iI(A_i=1)}{\sum_iI(A_i=1)}
-\frac{\sum_iY_iI(A_i=0)}{\sum_iI(A_i=0)}
\]
是 $\theta$ 的无偏估计。**这是完全依从时的理想情形**。

### 6.8.2 不依从：三种分析人群

现实中总有患者不依从：忘记服药、因副作用停药、换药、退出。分析时有三种主要人群：

| 人群 | 定义 | 优效试验的偏倚 | 非劣效试验的偏倚 |
|---|---|---|---|
| ITT | 所有随机化患者，按最初分配分析 | 偏向无效（保守） | 偏向有效（反保守） |
| PP | 只分析严格依从方案者 | 夸大差异 | 偏离非劣效（保守） |
| AT | 按实际接受的治疗分析 | 可能偏倚，方向不定 | 可能偏倚，方向不定 |

ITT 保持随机化的完整性，是优效试验的主分析；PP 评估「完美依从下的最大获益」，常作为敏感性分析；AT 在观察性研究中常见，但在随机试验中破坏了随机化，一般不单独使用。

**为什么 ITT 在优效试验中保守？** 不依从让两组实际接受的干预更接近，组间差异被稀释。**为什么在非劣效试验中反而不保守？** 因为非劣效的备择假设就是「两组差不多」；不依从让两组更像，恰好推向备择。这就是 6.1.3 节那张表的由来，也是非劣效试验必须同时报告 ITT 与 PP 的原因。

### 6.8.3 工具变量：用随机分配当「工具」

设 $A$ 为随机分配（1=试验，0=对照），$Z$ 为实际接受的治疗（1=试验，0=对照）。$A$ 是一个**工具变量**（IV），因为它满足：

1. **相关性**：$\operatorname{Cov}(A,Z)\ne0$——分配影响实际接受的治疗；
2. **外生性/排除限制**：$\operatorname{Cov}(A,\epsilon)=0$——分配只通过实际治疗影响结局，没有其他路径；
3. **独立性**：$A$ 与反事实 $(\tilde Y_0,\tilde Y_1)$ 独立——随机化的结果；
4. **单调性**（用于 LATE 解释）：没有「违逆者」（分配试验却偏去对照、分配对照却偏去试验）。

把观测结局写成
\[
Y=\mu_0+\theta Z+\epsilon,\qquad
\epsilon=\tilde y_0+(\tilde y_1-\tilde y_0)Z,
\]
其中 $\tilde y_k=\tilde Y_k-\mu_k$，$\theta=\mu_1-\mu_0$。由 $E(\epsilon\mid A)=0$，
\[
E(Y\mid A=1)-E(Y\mid A=0)
=\theta\{E(Z\mid A=1)-E(Z\mid A=0)\},
\]
于是
\[
\hat\theta_{\mathrm{IV}}
=\frac{\hat\theta_{\mathrm{ITT},Y}}{\hat\theta_{\mathrm{ITT},Z}}
=\frac{\bar Y_{A=1}-\bar Y_{A=0}}{\bar Z_{A=1}-\bar Z_{A=0}}.\tag{6.42}
\]
**IV 估计的是「依从者」的平均因果效应（LATE）**，不是全体人群的 ATE。因为从不接受者（never-taker）与总是接受者（always-taker）的实际治疗不受分配影响，IV 只能从「分配改变实际治疗」的依从者身上识别效应。

### 6.8.4 一个数值例子（教学构造）

构造 200 人、1:1 随机、二分类结局与依从情况：

| 随机组 | 实际接受新药 | 实际接受对照 | 合计 |
|---|---|---|---|
| 新药组 | 80 人，48 应答 | 20 人，6 应答 | 100 |
| 对照组 | 10 人，6 应答 | 90 人，27 应答 | 100 |

观察到的应答率：新药组 $54/100=0.54$，对照组 $33/100=0.33$。

- **ITT**：$0.54-0.33=0.21$。
- **PP**：新药组依从者 $48/80=0.60$，对照组依从者 $27/90=0.30$，差 $0.30$。
- **AT**：实际接受新药者 $(48+6)/(80+10)=54/90=0.60$，实际接受对照者 $(6+27)/(20+90)=33/110=0.30$，差 $0.30$。
- **IV**：分配对实际接受新药的影响 $0.80-0.10=0.70$，所以 $0.21/0.70=0.30$。

在这个构造里，PP、AT、IV 都等于 0.30，因为依从者的效应恰好与不依从者的效应相同、且没有混杂。现实中没有这么整齐：若不依从者本身的预后更差，PP/AT 会产生偏倚，而 IV 在排除限制与单调性成立时仍能识别依从者的效应。**不要把 IV 当成「修正一切偏倚」的万能工具**；它的解释是局部的（LATE），且对弱工具很敏感——若 $\bar Z_{A=1}-\bar Z_{A=0}$ 很小，分母接近 0，IV 估计的方差会爆炸。

**教学补充（弱工具）**：实际研究中常报告第一阶段 F 统计量；F 太小（经验上 <10）说明工具很弱，IV 估计不可靠。随机试验中分配对依从性的影响通常很强，但仍要检查依从率；若依从率只有 50%，IV 的方差会是 ITT 的四倍左右。

## 6.9 上市后试验：Ⅳ 期

### 6.9.1 Ⅰ–Ⅲ 期的局限

Ⅰ–Ⅲ 期试验为控制内部效度，通常：

- 入选标准严格，患者群体同质、选择性高；
- 样本量相对目标人群很小；
- 随访时间较短；
- 常用替代终点；
- 与常规临床实践的普适性有限。

Ⅳ 期试验在药物获批后进行，入组人数更多、病情更多样、合并用药更复杂，能提供「真实世界」的有效性与安全性信息。它的发起方可以是监管条件、药企、研究者或独立学术组织。

### 6.9.2 药物撤市：为什么 Ⅳ 期不可省略

罕见不良反应在 Ⅰ–Ⅲ 期中往往观察不到。原书给出一个量级：一种新药在获批前通常已在 3,000–10,000 名患者中试验；若某严重肝损伤或肾衰竭的发生率只有 1/5,000–1/10,000，那么它很可能在批准前的研究中一例都看不到。只有在大规模人群中使用后，才会显现。

原书引用的上市后统计（Strom 2006）：

- 约 50% 的药物因重大安全性顾虑而变更标签；
- 20% 被发布新的黑框警告；
- 3%–4% 最终因严重安全性原因撤市。

这些数字说明：**批准不是终点，而是更大规模安全性监测的起点**。Ⅳ 期试验的设计同样要考虑样本量、对照、终点与簇内相关；若数据按诊所/医生聚类，应使用 6.5 节的设计效应。

**领域共识**：Ⅳ 期研究不能替代 Ⅲ 期，也不能用「真实世界」名义放弃因果推断的基本要求。好的 Ⅳ 期设计仍然需要明确的目标、对照、偏倚控制与预先分析计划；观察性数据可以补足 Ⅲ 期的普适性，但不能自动回答「因果」。

## 案例：从 168 到 194 到 171——同一项Ⅲ期试验的三次设计决定

> 本案例的数据与情景为**教学构造**，不是原书数据；所有计算用本讲的 R 脚本复算，输出见「复现记录」。

某团队计划一项双臂、1:1 随机、连续终点的Ⅲ期优效试验。设计假设：$\theta=1$，$\sigma=2$，双侧 $\alpha=0.05$，power $90\%$。

### 第一步：固定样本

由 (6.3)：
\[
n=\frac{4\times4\times(1.959964+1.281552)^2}{1}=168.1,
\]
取 168，每组 84。这是最省事的设计：一次最终分析，临界值 1.96。

### 第二步：加入成组序贯

DSMB 希望在试验过程中有三次分析机会（$K=3$），并比较 Pocock 与 OF 两种边界。

- **Pocock**：$c=2.290$，IF $=1.151$，$N=168\times1.151=193.3$，取 194。三次分析都用 2.290。
- **OF**：$c_K=2.004$，边界 $3.470,2.454,2.004$，IF $=1.017$，$N=168\times1.017=170.8$，取 171。

OF 的样本量代价只有约 3 例（1.6%），Pocock 的代价约 26 例（15.5%）。团队选择 OF：早期边界很严（3.470），只有在疗效极强时才提前停止；最终边界 2.004，几乎回到固定设计。这符合「不轻易在早期下结论」的保守态度。

### 第三步：期中数据不理想，要不要延长？

假设试验进行到 $t=2/3$（约 114 人）时，$Z_2=1.0$，没有越过 2.454。此时：

- 按原设计继续入组剩余的 57 人，最终 $Z$ 在 $\theta=1$ 下的条件 power 约为 **43.3%**；
- 若真实效应只有 $\theta=0.75$，条件 power 降到 **26.1%**；若 $\theta=0.5$，只有 **13.3%**。

条件 power 对「你假设的 $\theta$」极其敏感。$Z_2=1.0$ 并不算差，但在 2/3 信息处只有 1.0，说明观测到的效应低于设计值。团队面临三个选择：

1. **继续原计划**：总样本 171，若真实 $\theta=1$，最终成功的概率约 43%；若 $\theta=0.75$，约 26%。
2. **延长试验**：把条件 power 提到 80%，需要阶段 2 再招约 114 人，总量约 228（比原计划多 33%）。
3. **因无效停止**：如果团队认为 $\theta<0.75$ 的可能性很大，继续试验的期望价值低，可以停止。

**关键陷阱**：如果团队直接把总量从 171 改到 228，却仍然用原来的最终临界值 1.96（而不是 OF 的 2.004），实际 Ⅰ 类错误率会从 5.00% 升到 **5.45%**。我们按 $t=(1/3,2/3,1)$、边界 $(3.470,2.454,1.96)$ 复算，越界概率为 0.0545。样本量可以改，但**临界值必须一起改**；否则「延长」变成了「偷看数据后放宽标准」。

### 第四步：如果当初选 Pocock？

同样的 $Z_2=1.0$、同样在 $t=2/3$，Pocock 的最终临界值是 2.290（而不是 2.004），条件 power 只有 **28.9%**。这是因为 Pocock 把更多的 $\alpha$ 花在早期，最终边界更严，同样的期中数据在最终分析中更难显著。OF 的「把 $\alpha$ 留到最后」在这里反而给了更高的条件 power。

### 三条教训

1. **成组序贯的样本量膨胀因子很小（OF）或中等（Pocock）**，但边界形状会显著影响期中之后的 conditional power；选设计时不能只看 IF。
2. **条件 power 是「假设 $\theta$ 下的概率」**，不是后验概率，也不是「试验成功的概率」。报告 CP 时必须同时报告假设的 $\theta$。
3. **样本量重估必须与 $\alpha$ 控制一起设计**。直接延长样本量、沿用原临界值，会破坏 Ⅰ 类错误率；正确做法是使用 Fisher 组合、条件错误函数、自适应成组序贯或 $\alpha$ 消耗方法。

## 练习

> 以下练习的答案都给出计算过程；先自己算，再展开对照。数值保留到整数或三位小数。

<div class="exercise">
<div class="ex-num">练习 6.1　优效性二分类样本量</div>
<p>设标准治疗应答率 $p_2=0.30$，试验治疗 $p_1=0.45$，单侧 $\alpha=0.025$，power $80\%$。分别用合并方差与不合并方差公式计算 1:1 分配的总样本量；再用合并方差公式计算 2:1 分配（试验:标准）的 $n_1,n_2$。</p>
<details><summary>展开答案</summary>
<div><p>$\theta=0.15$，$\bar p=0.375$。合并方差：$n=2/0.15^2\{1.96\sqrt{2\times0.375\times0.625}+0.8416\sqrt{0.45\times0.55+0.30\times0.70}\}^2\approx324.7$，取 325（每组 163）。不合并方差：$n=2(1.96+0.8416)^2/0.15^2\times(0.2475+0.21)\approx319.2$，取 320（每组 160）。2:1 时 $\bar p=(2\times0.45+0.30)/3=0.40$，$n_2\approx122.8$，$n_1\approx245.6$，总量约 369。合并与不合并只差约 2%，因为 $p_1,p_2$ 接近、方差差异小。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.2　非劣效性二分类样本量</div>
<p>设 $p_1=p_2=0.30$，非劣效界值 $\delta_N=0.05$，单侧 $\alpha=0.05$，power $90\%$，1:1 分配。求总样本量，并解释为什么它比同样 $p$ 的优效试验大得多。</p>
<details><summary>展开答案</summary>
<div><p>由 (6.16)：$n=4\times0.3\times0.7\times(1.645+1.282)^2/0.05^2=2877.5$，取 2878（每组 1439）。分母是 $\delta_N^2=0.0025$，而 $p(1-p)=0.21$；非劣效的界值只有 5 个百分点，远小于优效试验常见的 10–15 个百分点，所以样本量按平方反比膨胀。若 $\delta_N$ 减半到 0.025，样本量约为 11,510。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.3　等效性连续样本量</div>
<p>设 $\delta_E=0.30$，$\sigma=1$，$\theta=0$，双侧 $\alpha=0.05$，power $90\%$，1:1 分配。求总样本量。若把 $\alpha$ 改为 0.10，样本量变成多少？</p>
<details><summary>展开答案</summary>
<div><p>由 (6.7)：$n=4(1.96+1.645)^2/0.30^2=577.5$，取 578（每组 289）。$\alpha=0.10$ 时 $z_{0.95}=1.645$，$n=4(1.645+1.645)^2/0.09=480.2$，取 481。注意等效性用 $z_{\beta/2}=z_{0.95}=1.645$，不是 $z_{0.90}=1.282$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.4　复算例 6.4 的 952 与 946</div>
<p>用 $p_1=0.4,p_2=0.3,\alpha=0.05,\text{power}=0.9$ 复算合并方差与不合并方差的样本量，解释两者为什么相差 6 例。</p>
<details><summary>展开答案</summary>
<div><p>合并：$n=2/0.01\{1.96\sqrt{0.455}+1.2816\sqrt{0.45}\}^2=952.0$。不合并：$n=2(1.96+1.2816)^2/0.01\times0.45=945.7$。差别来自方差估计的时点：合并公式在 $H_0$ 的 $\bar p=0.35$ 下估方差，不合并公式在 $H_1$ 的 $p_1,p_2$ 下估方差。两者都是渐近有效的；实际试验应预先指定一种，并与分析计划一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.5　生存试验的事件数与入组人数</div>
<p>标准治疗中位生存 10 个月，新治疗预期 13 个月；单侧 $\alpha=0.025$，power $90\%$。假设指数分布、等分配、招募速率 15 人/月、随访 18 个月。求所需事件数 $D$、招募期 $\tau_a$ 与总入组人数 $n$。</p>
<details><summary>展开答案</summary>
<div><p>$\lambda_1=\log2/13=0.05332$，$\lambda_2=\log2/10=0.06931$，$\theta=\log(10/13)=-0.26236$。由 (6.19)：$D=4(1.96+1.282)^2/0.26236^2=610.6$，取 611。用 (6.21) 解 $\tau_a$：$15[\tau_a-\cdots]=611$，得 $\tau_a\approx45.97$ 个月，$n=15\times45.97\approx689.6$，取 690。事件数不算大，但要招 46 个月、690 人；若把随访延长到 24 个月，招募期会缩短。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.6　重复测量的设计效应</div>
<p>设每名患者测量 $K=4$ 次，可交换相关系数 $\rho=0.3$，$\theta=0.25$，$\sigma=1$，双侧 $\alpha=0.05$，power $80\%$。求所需簇数与总观测数；若忽略相关性，需要多少观测？设计效应是多少？</p>
<details><summary>展开答案</summary>
<div><p>由 (6.25)：$n=4(1.96+0.8416)^2\times1\times\{1+3\times0.3\}/(0.25^2\times4)=238.6$，取 239 个簇，总观测 $239\times4=956$。忽略相关：$4(1.96+0.8416)^2/0.0625=502.3$，取 503。设计效应 $1+3\times0.3=1.9$，$503\times1.9\approx956$。相关越高、$K$ 越大，设计效应越大。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.7　多重检验的错误率</div>
<p>设每次检验的 nominal $\alpha=0.05$。分别计算：(a) 两次独立检验的 FWER；(b) 两次等间隔成组序贯分析的 FWER；(c) 三次独立检验的 FWER；(d) 三次等间隔成组序贯的 FWER。解释原书表中「$K=2$ 为 0.083」对应哪一种。</p>
<details><summary>展开答案</summary>
<div><p>(a) $1-0.95^2=0.0975$。(b) 相关系数 $\sqrt{1/2}=0.707$，复算 0.0829。(c) $1-0.95^3=0.1426$。(d) 复算 0.1068。原书的 0.083 对应 (b)，不是 (a)；这也是为什么不能把该表当成「独立检验」的 FWER 表。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.8　Pocock 边界 $K=4$</div>
<p>求 $K=4$、双侧 $\alpha=0.05$ 的 Pocock 临界常数，并与表 6.1 的 2.361 比较。</p>
<details><summary>展开答案</summary>
<div><p>用 6.6.6 的递推，令四次边界相同，解累计越界概率等于 0.05，得 $c\approx2.363$（网格 801）。表 6.1 给 2.361，差 0.002，来自数值积分与取整。四次分析都用 2.363，而不是 1.96。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.9　O'Brien–Fleming 边界 $K=3$</div>
<p>求 $K=3$、双侧 $\alpha=0.05$ 的 OF 最终临界常数与三次边界，并与固定设计的 1.96 比较。</p>
<details><summary>展开答案</summary>
<div><p>由表 6.2，$c_{\mathrm{OF}}(3,0.05)=2.004$（复算 2.004）。三次边界：$2.004\sqrt{3/1}=3.471$，$2.004\sqrt{3/2}=2.455$，$2.004$。前两次远严于 1.96，最后一次略严于 1.96；这就是「早期严、末期松」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.10　$\alpha$ 消耗函数</div>
<p>取 $K=4$、等间隔 $t=(0.25,0.5,0.75,1)$、$\alpha=0.05$。分别用 Pocock 型 $\alpha(t)=0.05\log\{1+(e-1)t\}$ 与 OF 型 $\alpha(t)=2-2\Phi(z_{0.975}/\sqrt t)$ 求停止边界，并与 Pocock/OF 设计的边界比较。</p>
<details><summary>展开答案</summary>
<div><p>Pocock 消耗：边界约 2.368、2.368、2.359、2.348，接近 Pocock 设计的 2.361 常数。OF 消耗：边界约 3.920、2.774、2.298、2.040，接近 OF 设计的 4.048、2.862、2.337、2.024。消耗函数给出的是近似边界；若要与经典 Pocock/OF 完全一致，应直接解常数，而不是用近似消耗函数。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.11　膨胀因子</div>
<p>固定设计需 168 例。分别求 Pocock $K=4$、power $90\%$ 与 OF $K=4$、power $90\%$ 的 IF 与总样本量。</p>
<details><summary>展开答案</summary>
<div><p>Pocock $K=4$：IF $\approx1.179$，$N=168\times1.179=198.1$，取 199（表 6.4 给 1.18）。OF $K=4$：IF $\approx1.023$，$N=168\times1.023=171.9$，取 172（表 6.4 给 1.02）。OF 的代价明显更小。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.12　条件检验效能</div>
<p>设 $n_1=n_2=84$，$\theta=1$，$\sigma=2$，最终临界值 $c=1.96$。求 $Z_1=1.0$ 与 $Z_1=1.5$ 时的条件 power；若把 $n_2$ 缩到 28，$Z_1=1.0$ 时 CP 是多少？</p>
<details><summary>展开答案</summary>
<div><p>由 (6.34)：$Z_1=1.0$ 时 CP $=1-\Phi(-0.519)=0.698$；$Z_1=1.5$ 时 CP $=0.846$；$n_2=28$ 时 CP $=1-\Phi(0.865)=0.194$。CP 随 $Z_1$ 与 $n_2$ 增大而增大，但对假设的 $\theta$ 很敏感。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.13　Fisher 组合</div>
<p>取 $\alpha=0.05$，$c_\alpha=0.0087$。判断下列三组 $p$ 值能否拒绝 $H_0$：(a) $p_1=0.04,p_2=0.10$；(b) $p_1=0.04,p_2=0.30$；(c) $p_1=0.02,p_2=0.40$。并说明 Fisher 组合的一个局限。</p>
<details><summary>展开答案</summary>
<div><p>(a) $0.004<0.0087$，拒绝。(b) $0.012>0.0087$，不拒绝。(c) $0.008<0.0087$，拒绝（临界）。Fisher 组合只看 $p$ 值乘积，不看效应方向与大小；若两阶段效应方向相反，乘积仍可能显著。因此它适合作为 $\alpha$ 控制的框架，不适合单独作为效应估计。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.14　ITT、PP、AT 与 IV</div>
<p>用 6.8.4 节的表：新药组 100 人中 80 人实际用新药（48 应答）、20 人用对照（6 应答）；对照组 100 人中 10 人用新药（6 应答）、90 人用对照（27 应答）。计算 ITT、PP、AT、IV 估计，并解释 IV 的估计目标。</p>
<details><summary>展开答案</summary>
<div><p>ITT $=0.54-0.33=0.21$；PP $=48/80-27/90=0.30$；AT $=54/90-33/110=0.30$；IV $=0.21/(0.80-0.10)=0.30$。IV 估计的是依从者的平均因果效应（LATE），不是全体人群的 ATE；它依赖相关性、排除限制、独立性与单调性。这个构造里 PP/AT 恰好等于 0.30，是因为依从者与不依从者的效应相同；现实中不一定。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.15　Ⅳ 期罕见不良反应</div>
<p>某不良反应发生率试验组 0.3%、对照组 0.1%，双侧 $\alpha=0.05$，power $80\%$，1:1 分配。需要多少患者？这个结果说明什么？</p>
<details><summary>展开答案</summary>
<div><p>$\theta=0.002$，$p_1(1-p_1)+p_2(1-p_2)=0.002991+0.000999=0.00399$。$n=2(1.96+0.8416)^2/0.002^2\times0.00399=15{,}658$，每组约 7,829。要检出 0.2 个百分点的差异，需要近 1.6 万人；这就是为什么罕见不良反应往往只能在Ⅳ期或上市后监测中发现，也是为什么 Ⅲ 期不能以「没观察到」证明安全。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 优效性 | superiority | 备择假设为试验治疗**优于**对照；常用双侧或单侧检验 |
| 非劣效性 | noninferiority | 备择假设为试验治疗不差于对照超过 $\delta_N$；单侧检验 |
| 等效性 | equivalence | 备择假设为两组差异落在 $(-\delta_E,\delta_E)$ 内；双侧问题（TOST） |
| 相等性 / 差异性 | equality / difference | 备择假设为两组存在**任一方向**的差异；双侧检验 |
| 非劣效界值 | noninferiority margin, $\delta_N$ | 临床上可接受的最大劣化程度，需预先指定 |
| 等效界值 | equivalence margin, $\delta_E$ | 临床上可接受的最大差异绝对值 |
| 阳性对照 | active control | 已证明有效的标准治疗；非劣效试验必须使用 |
| 检验效能 | power, $1-\beta$ | 备择假设为真时正确拒绝 $H_0$ 的概率 |
| Ⅰ 类错误 | type I error, $\alpha$ | $H_0$ 为真时错误拒绝的概率 |
| Ⅱ 类错误 | type II error, $\beta$ | $H_1$ 为真时未能拒绝的概率 |
| 效应量 | effect size, $\theta$ | 两组的真实差异；样本量公式的核心输入 |
| 合并方差 | pooled variance | 在 $H_0$ 下用合并比例 $\bar p$ 估方差 |
| 不合并方差 | unpooled variance | 在 $H_1$ 下分别用 $p_1,p_2$ 估方差 |
| 分配比 | allocation ratio, $r=n_1/n_2$ | $r=1$ 为等分配；$r=2$ 为 2:1 |
| 生存终点 | survival endpoint | 时间-事件结局；效能由事件数决定 |
| 风险率 | hazard rate, $\lambda$ | 单位时间发生事件的瞬时风险 |
| 事件数 | number of events, $D$ | 对数秩检验的实际信息量 |
| 招募期 | accrual period, $\tau_a$ | 从首例入组到末例入组的时间 |
| 随访期 | follow-up period, $\tau_f$ | 末例入组后继续观察的时间 |
| 对数秩检验 | log-rank test | 比较两条生存曲线的非参数检验 |
| 比例风险假设 | proportional hazards assumption | 两组风险率之比不随时间变化 |
| 相关数据 | correlated data | 同一簇内观测不独立，如重复测量、中心内患者 |
| 簇 | cluster | 共享未观测因素的观测单位，如医院、家庭 |
| 设计效应 | design effect, DE | 相关数据所需观测数与独立数据所需观测数之比 |
| 簇内相关系数 | intracluster correlation, $\rho$ | 同簇观测的相关系数；可交换结构下为常数 |
| 成组序贯设计 | group sequential design | 在预先计划的多个信息时点做期中检验 |
| 期中分析 | interim analysis | 试验未结束时的分析，需控制多重性 |
| 信息量 | information, $\mathcal I$ | 估计精度的倒数；正态终点为 $n/(4\sigma^2)$ |
| 信息分数 | information fraction, $t_k$ | $t_k=\mathcal I_k/\mathcal I_K$，不是膨胀因子 IF |
| $\alpha$ 消耗函数 | alpha spending function, $\alpha(t)$ | 按信息分数分配累计 Ⅰ 类错误 |
| Pocock 边界 | Pocock boundary | 各次分析用同一临界常数，早期较松 |
| O'Brien–Fleming 边界 | O'Brien–Fleming boundary | 边界随 $1/\sqrt{t_k}$ 下降，早期极严、末期近 1.96 |
| Wang–Tsiatis 边界 | Wang–Tsiatis boundary | 用 $\gamma$ 在 Pocock 与 OF 之间连续插值 |
| 无效停止 | futility stopping | 证据不足时提前终止，控制 $\beta$ 消耗 |
| 重复置信区间 | repeated confidence interval | 每个 look 同时有效的置信区间，随 look 变宽 |
| 膨胀因子 | inflation factor, IF | 成组序贯总量相对固定设计的倍数 |
| 条件检验效能 | conditional power, CP | 给定当前数据、假设 $\theta$，最终拒绝的概率 |
| 自适应设计 | adaptive design | 允许根据累积数据修改样本量、分配比等 |
| 样本量重估 | sample size re-estimation | 期中根据数据调整后续样本量，需保 $\alpha$ |
| 组合检验 | combination test | 把各阶段 $p$ 值组合成总体检验，如 Fisher 组合 |
| 自设计 | self-design | 固定每组大小，由权重决定继续/停止 |
| 意向性治疗 | intent-to-treat, ITT | 按随机分配分析全部患者 |
| 符合方案 | per-protocol, PP | 只分析严格依从者 |
| 按实际治疗 | as-treated, AT | 按实际接受的治疗分组 |
| 工具变量 | instrumental variable, IV | 用随机分配 $A$ 识别实际治疗 $Z$ 的因果效应 |
| 局部平均处理效应 | local average treatment effect, LATE | IV 在依从者子群上的平均效应 |
| Ⅳ 期试验 | Phase IV trial | 上市后研究，评价真实世界有效性与安全性 |
| 上市后监测 | post-marketing surveillance | 批准后持续收集罕见/长期不良事件 |

## 易错点

- **把非劣效性检验做成双侧优效性检验。** 非劣效的原假设是 $p_1\le p_2-\delta_N$，备择是 $p_1>p_2-\delta_N$；用双侧 $z_{0.975}=1.96$ 会把 $\alpha$ 拆成两半，效能不足。正确做法：单侧 $\alpha$（常用 0.025），临界值 $z_{1-\alpha}$。
- **等效性只做单侧检验。** 等效性要同时排除「高于 $+\delta_E$」与「低于 $-\delta_E$」，是双侧问题（TOST）；样本量公式里的效能项用 $z_{1-\beta/2}$，不是 $z_{1-\beta}$。只做单侧会把 Ⅰ 类错误率放大一倍。
- **非劣效界值的符号写反。** $\delta_N>0$ 是允许的劣化上限。若写成 $p_1-p_2<\delta_N$ 并把 $\delta_N$ 取负，就会把「劣」与「优」颠倒。先在数轴上标出 $\delta_N$ 与 0，再写假设。
- **用观察到的 $\hat p$ 去估 $\bar p$。** 样本量公式里的 $\bar p$ 是设计阶段的预期合并率，不是试验结束后的观测值。用观测值反推会让样本量随数据漂移，也会破坏盲态。
- **分配比加权写反。** $n_1=rn_2$ 时 $\bar p=(r p_1+p_2)/(1+r)$，不是 $(p_1+r p_2)/(1+r)$。写反后 3:1 的样本量会差几十例（例 6.5 正是如此）。
- **生存试验只算人数，不算事件数。** 对数秩检验的效能由事件数 $D$ 决定；招募人数只是达到 $D$ 的手段。事件率低时，人数再多也可能等不到足够事件。
- **把 IF 乘在每组样本量上。** IF 是对**总量**的膨胀：$N_{\mathrm{GS}}=N_{\mathrm{fixed}}\times\mathrm{IF}$，再按分配比拆分。先乘每组再相加会重复膨胀。
- **成组序贯每次都用 1.96。** 多次检验会膨胀 FWER；Pocock/OF/WT 的边界都不同于 1.96。即使用 OF，最终边界也约为 2.00–2.04。
- **把 Pocock 常数与 OF 最终常数混为一谈。** Pocock 每个 look 都用同一个 $c$；OF 的边界是 $c_K/\sqrt{t_k}$，第一次是 $c_K\sqrt K$（K=5 时约 4.56），不是 2.04。早期用 2.04 会大幅膨胀 Ⅰ 类错误。
- **期中后延长样本量却沿用原临界值。** 数据依赖的样本量重估会改变最终检验的分布；直接延长并仍用 1.96，实际 Ⅰ 类错误率可升到 5.45%（本讲案例）。正确做法：预先指定组合检验、条件错误函数或 $\alpha$ 消耗。
- **把条件 power 当成后验概率。** CP 是「假设 $\theta=\theta_0$ 时，给定当前数据最终显著的频率概率」，不是「治疗有效的概率」。报告 CP 必须同时报告假设的 $\theta$。
- **多重性只按独立检验算。** 成组序贯的 $Z_k$ 高度相关（$\mathrm{Cov}=\sqrt{t_j/t_k}$）；两次 look 的 FWER 是 0.083，不是独立的 0.0975；三次是 0.107，不是 0.143。
- **设计效应方向搞反。** 正相关使信息减少，方差膨胀 $1+(K-1)\rho$，需要更多簇/观测；只有负相关才可能减少。不要看到「重复测量」就以为一定省样本。
- **ITT 与 PP 混用。** ITT 按随机分配分析，保守但保住随机化；PP 只分析依从者，可能因选择偏倚而夸大效应。非劣效试验中 ITT 反而偏向备择（不保守），所以主分析要 ITT，同时报 PP。
- **用「没观察到」证明安全。** Ⅲ 期样本量只能排除常见不良反应；0.3% 对 0.1% 需要约 1.6 万人（练习 6.15）。罕见不良事件必须靠 Ⅳ 期与上市后监测。

## 原书问题记录

| 位置 | 现象 | 核对与处理 |
|---|---|---|
| 译本表 6.1–6.3 的表题 | 译本 HTML 把「表 6.1」放在 OF 表之前，表题与表体错位 | 回查 PDF 印刷页 205–207：表 6.1 为 Pocock、表 6.2 为 OF、表 6.3 为 WT；本讲按 PDF 顺序引用 |
| 例 6.5 的 3:1 分配 | 书中给 $n_1=159,n_2=53$，总量 212；按加权 $\bar p=(3\times0.4+0.2)/4=0.35$ 应为 $n_2\approx55.6,n_1\approx166.9$，总量约 223 | 书中数值接近「未加权 $\bar p=0.30$」的结果（$n_2\approx52.5$，总量约 210），但仍差约 2 例，无法完全复原；本讲按正确加权公式复算，并把差异记为原书口径问题 |
| 例 6.10 的取整 | 书中写 $168\times1.15=193.2$ 取 194、$168\times1.03=173.0$ 取 174；又说每组约 64/36 人 | 194/3=64.7、174/5=34.8，与「64/36」不完全一致；方法无误，只是取整与「每组」口径不统一 |
| 6.6.1 的 $K=2$ FWER | 书中说两次检验的总体 Ⅰ 类错误率为 0.083 | 0.083 对应**两次等间隔成组序贯**（相关系数 $1/\sqrt2$），不是两次独立检验（0.0975）；读者容易把该表误当成独立检验表 |
| 式 (6.30) 的 OF 消耗函数 | 书中写 $\alpha(t)=4-4\Phi(z_{\alpha/4}/\sqrt t)$ | 该式在 $t=0.25$ 给出约 4，超出 $[0,1]$，不可能；回查 PDF 印刷页 198，正确形式为 $\alpha(t)=2-2\Phi(z_{\alpha/2}/\sqrt t)$。按正确式复算得边界 3.920、2.774、2.298、2.040 |
| 练习 6.5 的消耗函数族 | 书中问「$\gamma$ 取何值可分别生成 Pocock 与 OF 边界」 | 指数族 $(1-e^{-\gamma t})/(1-e^{-\gamma})$ 只在 $\gamma\to\infty$ 时趋近 OF；幂族 $\alpha t^\gamma$ 在 $\gamma=1$ 时是线性消耗，不是 Pocock。两族都只是近似，不能声称某个有限 $\gamma$ 精确生成 Pocock |
| 6.1.3 的术语 | 书中说「有时非劣效性试验也被称作等效性试验」 | 这是宽松用法；两者原假设、备择与单双侧都不同。本讲除引用原文外，一律区分 noninferiority 与 equivalence |
| 表 6.4 的表头 | 译本表 6.4 上方出现「α 消耗函数」字样，但表体是样本量膨胀因子 | 表体与正文 (6.33) 一致，确认是表题/OCR 错位；本讲按「膨胀因子」引用 |

## 复现记录

**环境与方法**

- 机器：macOS Darwin 27.0.0；R 4.6.0 (2026-04-24)。
- 脚本：`code/chapter-06.R`；只使用 base R。`gsDesign` 与 `pwr` 在本机未安装，因此成组序贯的边界、漂移参数与膨胀因子全部由本脚本自写的子密度递推实现；`mvtnorm` 虽已安装，但本脚本没有调用。
- 运行：`Rscript code/chapter-06.R`，开始于 2026-11-06 09:18:48，**运行时间 8.364 秒**（本次运行）。
- 数值方法：样本量用闭式公式；成组序贯在 $[-8,8]$ 上取 801 个网格点，用梯形法积分，边界用 `uniroot` 求解；$\alpha$ 消耗用 801 点网格。网格从 401 加到 801 会使 OF $K=5$ 的最终常数从 2.036 变到 2.041，因此本讲统一报告 801 点的值。

**逐项对照**

| 项目 | 原书/讲义值 | 本次 R 复算 | 结论 |
|---|---|---|---|
| 例 6.2，1:1 | 168.1 | 168.119 | 一致 |
| 例 6.2，2:1 | 189.1 | 189.134 | 一致 |
| 例 6.3，等效性 | 740 | 740.429 | 一致 |
| 例 6.4，合并/不合并 | 952 / 946 | 952.014 / 945.668 | 一致 |
| 例 6.5，1:1 | 162 | 162.448 | 一致 |
| 例 6.5，3:1 | 212 | 222.539 | 书中口径异常，见「原书问题记录」 |
| 例 6.6，非劣效 | 785 | 784.888 | 一致 |
| 例 6.7，事件数 | 380 | 379.352 | 一致（取整） |
| 例 6.7，三种招募情景 | 16/399、21.7/434、24/480 | 15.94/398.5、21.69/433.8、24/480 | 一致 |
| 例 6.8，簇/观测 | 300 / 1800 | 299.28 / 1795.7 | 一致 |
| 表 6.1，Pocock $K=3$ / $K=4$ | 2.289 / 2.361 | 2.290 / 2.363 | 差 0.001–0.002，数值积分误差 |
| 表 6.2，OF $K=5$ | 2.040 | 2.041 | 差 0.001 |
| 表 6.3，WT $\gamma=0.25$ | 2.136 | 2.136 | 一致 |
| 表 6.4，$K=3$ Pocock/OF | 1.15 / 1.02 | 1.151 / 1.017 | 一致 |
| 例 6.10，Pocock/OF 总量 | 194 / 174 | 193.3 / 172.3 | 原书按 1.15/1.03 取整 |
| 例 6.10，OF 边界 | 4.562、3.226、2.634、2.281、2.040 | 4.564、3.227、2.635、2.282、2.041 | 差 ≤0.002 |
| $K=2$ 名义 1.96 的 FWER | 0.083 | 0.0829 | 一致 |
| 案例：CP（$\theta=1/0.75/0.5$） | 43.3% / 26.1% / 13.3% | 0.4331 / 0.2609 / 0.1330 | 一致 |
| 案例：偷看后放宽的 Ⅰ 类错误 | 5.45% | 0.0545 | 一致 |
| 案例：Pocock 的 CP | 28.9% | 0.2890 | 一致 |
| ITT / PP / AT / IV | 0.21 / 0.30 / 0.30 / 0.30 | 0.21 / 0.30 / 0.30 / 0.30 | 一致 |

**关键输出（本次运行，原样摘录）**

```text
R version: R version 4.6.0 (2026-04-24)
Start: 2026-11-06 09:18:48

== 例 6.4：二分类相等性 ==
pooled:    total      n1      n2
         952.014 476.007 476.007
unpooled:  total      n1      n2
         945.668 472.834 472.834
== 例 6.5：优效性 ==
1:1:   total      n1      n2
     162.448  81.224  81.224
3:1:   total      n1      n2
     222.539 166.904  55.635

== 表 6.1：Pocock 常数（双侧 alpha=0.05） ==
K = 2 : 2.178
K = 3 : 2.29
K = 4 : 2.363
K = 5 : 2.413

== 表 6.4：膨胀因子（power=0.90） ==
K=2  Pocock IF=1.102   OF IF=1.008
K=3  Pocock IF=1.151   OF IF=1.017
K=4  Pocock IF=1.179   OF IF=1.023
K=5  Pocock IF=1.208   OF IF=1.026

== 案例：OF K=3，2/3 信息处 Z=1.0 ==
OF K=3: cK = 2.004 , boundaries = 3.47 2.454 2.004 , IF = 1.017 , N = 170.8
CP (theta=1.00): 0.4331
CP (theta=0.75): 0.2609
CP (theta=0.50): 0.133
n2 for 80% CP: 114.43 ; total: 228.4
naive extension, final c=1.96, type I: 0.0545
Pocock K=3, CP at n1=129,n2=64,Z=1: 0.289

Runtime: 8.364 s
```

**未能完全复现的部分**

1. 例 6.5 的 3:1 总数 212：按加权 $\bar p=0.35$ 得 222.5；按未加权 $\bar p=0.30$ 得约 210.1。两者都不等于 212，书中数值可能混用了不同公式或取整口径。本讲保留正确加权结果，并把 212 标为原书口径问题。
2. 表 6.1 的 2.289 与表 6.2 的 2.040：本脚本分别给 2.290 与 2.041，差 0.001；这是梯形积分与网格离散化的误差，不是方法差异。`gsDesign` 未安装，无法用商业级实现交叉核对。
3. 例 6.10 的 194/174：本脚本按精确 IF 给 193.3/172.3；原书用表 6.4 的 1.15/1.03 并向上取整，故为 194/174。两种写法都自洽，但不应把 194/174 当作精确计算值。

## 复习清单

- [ ] 能写出优效性、非劣效性、等效性、相等性四种假设的原假设与备择，并标出单/双侧。
- [ ] 能解释为什么「优效试验失败」不能直接推出「非劣效」。
- [ ] 能默写连续终点 1:1 与 $r:1$ 的样本量公式，并说明每个符号的含义。
- [ ] 能解释合并方差与不合并方差分别在哪个假设下估方差，以及例 6.4 的 6 例差异从何而来。
- [ ] 能默写二分类 pooled 公式，并解释 $\bar p$ 为什么按分配比加权。
- [ ] 能说明非劣效界值如何由「阳性对照 vs 安慰剂」的历史证据确定。
- [ ] 能写出生存试验的事件数公式 (6.19) 与招募期方程 (6.21)，并解释为什么先算 $D$ 再算 $n$。
- [ ] 能写出设计效应 $1+(K-1)\rho$ 与簇数公式，并判断 $\rho$、$K$ 增大时样本量如何变。
- [ ] 能解释成组序贯的 $Z_k$ 为什么相关，相关系数为什么是 $\sqrt{t_j/t_k}$。
- [ ] 能画出 Pocock 与 OF 的边界形状，并说明两者的 $\alpha$ 分配差异。
- [ ] 能由 $c_K$ 与 $t_k$ 写出 OF 的每个边界，并解释为什么第一次边界约为 $c_K\sqrt K$。
- [ ] 能区分信息分数 $t_k$ 与膨胀因子 IF，不把两者混用。
- [ ] 能解释 $\alpha$ 消耗函数如何把总 $\alpha$ 分配到各次 look。
- [ ] 能说明无效停止边界与有效性边界分别控制什么错误。
- [ ] 能解释重复置信区间为什么随 look 变宽。
- [ ] 能默写条件 power 公式，并说明它为什么对假设的 $\theta$ 极其敏感。
- [ ] 能解释 Fisher 组合为什么能在样本量重估后仍控制 $\alpha$。
- [ ] 能区分自适应成组序贯、Fisher 组合与自设计三种样本量调整路径。
- [ ] 能区分 ITT、PP、AT、IV 的估计目标，并说出 IV 的四个假设。
- [ ] 能计算一个简单的设计效应，并解释为什么 Ⅳ 期也要考虑簇内相关。
- [ ] 能用练习 6.15 的数字解释「Ⅲ 期没观察到罕见不良事件」不等于「安全」。

> **下一讲**：[第 7 章　自适应随机化](07-adaptive-randomization.html) —— 从「固定分配比」转向「边入组边调整分配」：简单随机、区组、分层与最小化，偏币与 play-the-winner，最优/双重自适应偏币，以及贝叶斯自适应随机化。
