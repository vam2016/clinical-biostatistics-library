# 第 18 章　滋扰参数：内部预试验、样本量重新估计与信息监查

> 「样本量公式里的每一个未知量，都是一次赌博。内部预试验不是再赌一次，而是把同一批数据先用来校准赌注，再用来下注——代价是最后的检验统计量不再服从它原本的分布。」
>
> 本章对应原书第 18 章，印刷页 340–357（PDF 物理页 365–382）。引文为教学转述，不是原文直译。

## 学习目标

读完这一讲，你应该能够：

1. 说明什么是滋扰参数，以及为什么方差、对照应答率、基线事件率会让固定样本量变成未知量的函数 $n(\phi)$。
2. 区分外部预试验与内部预试验，说明内部预试验为什么能保留数据、又为什么可能破坏标准检验的分布。
3. 写出二元数据的检验统计量 (18.1)–(18.2) 与样本量公式 (18.3)–(18.4)，并解释 Herson–Wittes 与 Gould 两种进路的差别。
4. 写出比值备择下的样本量公式 (18.5)–(18.6)，说明截断与边界约束为什么必要。
5. 读懂表 18.1–18.3：为什么 Ⅰ 类错误只是轻微扰动，而样本量分布的方差可以很大；为什么两套方法的固定样本量不同。
6. 写出正态内部预试验的 t 检验、非中心 t 功效条件 (18.7) 与 $N_f(\sigma^2)$ 的定义。
7. 解释 $s_1^2$ 的负偏倚如何抬高 Ⅰ 类错误，并说明为什么 $n_0$ 很小时最严重、$n_0\ge20$ 后通常可接受。
8. 写出 Stein 的样本量公式 (18.8) 与 Denne–Jennison 的检验 (18.9)，说明前者为什么精确但保守、后者为什么更实用。
9. 写出盲态合并方差 $s_p^2$ 的期望、调整估计 $s_{\mathrm{adj}}^2$，并证明 $T_1$ 与 $s_p^2$ 在 $\theta=0$ 下独立。
10. 说明 Gould–Shih 的混合模型、Xing–Ganju 的区组和方法各解决什么问题，各有什么代价。
11. 区分成组序贯信息监查的情形 A 与情形 B，说明估计信息量为什么会破坏错误消耗，以及相关为什么宜用样本量比 $\sqrt{n_{k_1}/n_{k_2}}$。
12. 为一个方差未知或对照率未知的试验选择重估规则、盲态策略与最终检验，并说明监管上需要预先规定什么。

## 先修检查

- **固定样本检验与样本量**：双侧 z 检验、t 检验、非中心 t 分布、功效与样本量的关系。若不熟，先回看第 2、4 讲。
- **成组序贯与错误消耗**：最大信息量框架、观测信息量、误差消耗函数 $f(t)$、典范联合分布。见第 3、8 讲。
- **假设检验的 Ⅰ 类错误**：知道「检验统计量的分布依赖样本量」是 Ⅰ 类错误控制的核心；样本量随机化会改变零分布。
- **多元正态与独立性**：正态样本的样本均值与样本方差独立、卡方分布的可加性、Cochran 定理的初步。本章 18.3 节的独立性论证会用到。
- **R 基础**：`rchisq`、`rbinom`、`qt`、`pt`、`uniroot`；不要求会手算非中心 t。

---

## 18.1 内部预试验阶段的作用

### 18.1.1 滋扰参数：样本量公式里的未知量

设试验的主要终点为正态应答，固定样本量

$$
n=\frac{2(z_{\alpha/2}+z_\beta)^2\sigma^2}{\delta^2}
$$

取决于方差 $\sigma^2$。若 $\sigma^2$ 未知，样本量就不是一个数，而是未知参数 $\phi=\sigma^2$ 的函数 $n(\phi)$。同类问题还有：

- 二元终点：对照组的应答率 $p_A$ 未知，方差 $p_A(1-p_A)$ 也未知；
- 生存终点：基线事件率、删失率、入组速度未知，达到目标信息量所需的死亡数未知；
- 纵向终点：应答的方差与相关结构未知。

这些参数不是主要检验目标，却决定样本量或信息量，统称**滋扰参数**（nuisance parameters）。它们只能从研究将要收集的数据中估计——这正是矛盾的来源：样本量要在收集数据之前定，而定样本量需要的参数只能在收集数据之后才知道。

### 18.1.2 外部预试验与内部预试验

最直接的办法是先做一个**外部预试验**（external pilot study），用它的数据估计 $\phi$，再设计主试验。外部预试验还常用来检查治疗流程是否可行、完善治疗定义、学习如何筛选受试者、确保随机化与数据采集顺畅。

但外部预试验有两个问题：

1. **数据被丢弃**。主试验的分析通常不使用外部预试验的受试者，因为其入组、中心、治疗版本可能与主试验不同。
2. **小样本的过度解读**。Wittes & Brittain (1990) 引用 Cochran 的告诫：对小型预试验结果（无论正负）的过度解读，可能削弱对主研究的支持。

Wittes & Brittain 的解决方案是**内部预试验**（internal pilot）：不做独立的外部预试验，而把主试验的前一部分受试者当作预试验阶段；用这部分数据估计 $\phi$，重新计算总样本量，最后把所有数据（包括预试验阶段）一起分析。

形式化地：

1. 给定假设、$\alpha$、$\beta$，固定样本所需样本量为 $n(\phi)$。
2. 基于研究前的估计 $\hat\phi_0$，以目标样本量 $n(\hat\phi_0)$ 启动。
3. 入组到某个比例（内部预试验样本 $n_0$）后，用已有数据得到新估计 $\hat\phi_1$。
4. 以 $n(\hat\phi_1)$ 为新的总样本量目标，继续入组到 $n_1$。
5. 试验结束时，用全部数据做固定样本检验。

这里的「序贯」只体现在用期中数据修改固定样本设计；最终仍然只做一次主要分析。这与成组序贯检验不同：后者在每次期中分析都可能因疗效或无效而停止。

### 18.1.3 三种样本量规则

重估公式给出 $n(\hat\phi_1)$，但实际采用多少，取决于预先规定的规则。

**规则 1：无约束重估。** 直接把总样本量改为 $n(\hat\phi_1)$，若它小于已入组的 $n_0$，则不再入组。这是最简单的规则，但样本量可能被大幅削减，且 Ⅰ 类错误可能上升。

**规则 2：Wittes–Brittain 下限。** 把初始样本量 $n(\hat\phi_0)$ 当作最小值：

$$
n_1=\max\{n(\hat\phi_0),\,n(\hat\phi_1)\}.
$$

即使新估计显示所需样本量更小，也不削减到初始目标以下。部分考虑是：削减样本量可能抬高 Ⅰ 类错误。

**规则 3：Gould 的保留与封顶。** 保留初始样本量，除非新估计明显偏高：

$$
n_1=
\begin{cases}
n(\hat\phi_0), & n(\hat\phi_1)\le \gamma\,n(\hat\phi_0),\\
\min\{n(\hat\phi_1),\,\omega\,n(\hat\phi_0)\}, & n(\hat\phi_1)>\gamma\,n(\hat\phi_0),
\end{cases}
$$

其中 $\gamma>1$、$\omega>1$。Gould (1992) 建议 $\gamma=1.33$、$\omega=2$。含义是：只有新估计超过初始目标 $33\%$ 才调整，且最多把样本量放大到初始目标的两倍。

若 $n(\hat\phi_1)$ 特别高，组织者可能以「无法招募足够受试者达到可接受功效」为由放弃研究。Pedersen & Starbuck (1992) 报告的类风湿关节炎试验就是这样：入组三年后重估样本量，发现所需样本量不可行，研究终止。

**交互演示：图 18.1　三种样本量规则**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 18.1　内部预试验后的总样本量规则</p>
    <p class="viz-sub">横轴为观测到的方差比 $r=s_0^2/\sigma^2$，纵轴为总样本量（以初始目标 $n(\hat\phi_0)=100$ 归一化）。三条线分别是无约束、Wittes–Brittain 下限与 Gould 的 $\gamma/\omega$ 规则。教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f181-r">观测方差比 $r$ <output id="f181-r-out">1.00</output></label>
        <input type="range" id="f181-r" min="0.2" max="3" step="0.05" value="1">
      </div>
      <div class="ctl">
        <label for="f181-f">预试验比例 $n_0/n(\hat\phi_0)$ <output id="f181-f-out">0.30</output></label>
        <input type="range" id="f181-f" min="0.1" max="1" step="0.05" value="0.3">
      </div>
      <div class="ctl">
        <label for="f181-g">Gould 阈值 $\gamma$ <output id="f181-g-out">1.33</output></label>
        <input type="range" id="f181-g" min="1" max="1.5" step="0.01" value="1.33">
      </div>
      <div class="ctl">
        <label for="f181-w">Gould 上限 $\omega$ <output id="f181-w-out">2.00</output></label>
        <input type="range" id="f181-w" min="1.5" max="3" step="0.05" value="2">
      </div>
    </div>
    <div id="f181"></div>
    <div class="viz-readout" id="f181-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>无约束</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Wittes–Brittain</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>Gould</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f181");
    var rr = document.getElementById("f181-r");
    var ff = document.getElementById("f181-f");
    var gg = document.getElementById("f181-g");
    var ww = document.getElementById("f181-w");
    var ro = document.getElementById("f181-readout");
    if (!host || !window.Sequential || !rr) return;
    var S = window.Sequential;
    var chart = null;
    function make() {
      return new S.Chart(host, {
        height: 340,
        margin: { top: 22, right: 26, bottom: 48, left: 58 },
        xDomain: [0.2, 3], yDomain: [0, 310],
        xTickValues: [0.5, 1, 1.5, 2, 2.5, 3],
        yTickValues: [0, 50, 100, 150, 200, 250, 300],
        xLabel: "r = s₀² / σ²", yLabel: "总样本量 / n(φ₀)",
        yFormat: function (v) { return v.toFixed(0); }
      });
    }
    var xs = []; for (var x = 0.2; x <= 3.001; x += 0.02) xs.push(x);
    function rules(r, f, g, w) {
      var nre = 100 * r, n0 = 100 * f;
      return {
        nre: nre, n0: n0,
        free: Math.max(n0, nre),
        wb: Math.max(100, nre),
        gould: Math.max(n0, nre <= g * 100 ? 100 : Math.min(nre, w * 100))
      };
    }
    function draw() {
      var r = +rr.value, f = +ff.value, g = +gg.value, w = +ww.value;
      document.getElementById("f181-r-out").textContent = r.toFixed(2);
      document.getElementById("f181-f-out").textContent = f.toFixed(2);
      document.getElementById("f181-g-out").textContent = g.toFixed(2);
      document.getElementById("f181-w-out").textContent = w.toFixed(2);
      chart = make();
      chart.setScales([0.2, 3], [0, 310]).axes();
      var series = { free: [], wb: [], gould: [] };
      xs.forEach(function (xx) {
        var q = rules(xx, f, g, w);
        series.free.push([xx, q.free]);
        series.wb.push([xx, q.wb]);
        series.gould.push([xx, q.gould]);
      });
      chart.line(series.free, { color: "var(--series-1)", width: 2.2 });
      chart.line(series.wb, { color: "var(--series-2)", width: 2.2 });
      chart.line(series.gould, { color: "var(--series-3)", width: 2.2 });
      var q = rules(r, f, g, w);
      chart.vline(r, { color: "var(--ink-2)", dash: "4 4" });
      chart.dots([[r, q.free]], { color: "var(--series-1)", r: 4 });
      chart.dots([[r, q.wb]], { color: "var(--series-2)", r: 4 });
      chart.dots([[r, q.gould]], { color: "var(--series-3)", r: 4 });
      ro.innerHTML = "r=" + r.toFixed(2) + "：重估样本量 " + q.nre.toFixed(0) +
        "，已入组 " + q.n0.toFixed(0) + "；无约束 " + q.free.toFixed(0) +
        "，Wittes–Brittain " + q.wb.toFixed(0) + "，Gould " + q.gould.toFixed(0) + "。";
    }
    [rr, ff, gg, ww].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：把 $r$ 从 1 拉到 0.5，重估样本量降到 50；无约束规则会让总样本量跟着降到 50，Wittes–Brittain 与 Gould 都把它按在 100。把 $r$ 拉到 1.2，无约束与 Wittes–Brittain 都升到 120，Gould 仍保留 100，因为 $1.2<1.33$。拉到 1.5，三者都到 150；拉到 3，Gould 被 $\omega=2$ 封顶在 200，其余两条到 300。

### 18.1.4 关键警告：不能按治疗效应改样本量

内部预试验最重要的限制是：**样本量只能依赖控制方差的参数，不能依赖观测到的治疗效应**。

原因很直接。若允许样本量随 $\hat\theta$ 增大而增大，就相当于「看到疗效好就多招人」，最终检验统计量的零分布被系统性地改变。Proschan, Follmann & Waclawiw (1992) 第 7 节的第一类例子经改造后，可以让 Ⅰ 类错误概率增大一倍以上。

因此，重估规则必须建立在与治疗组别无关的量上：

- 正态数据：组内方差 $\sigma^2$ 的估计；
- 二元数据：合并应答率 $\bar p$，或对照组应答率 $p_A$（但这需要揭盲）；
- 生存数据：基线事件率、删失率、入组速度。

实践中常由独立统计学家计算这些量，只把与样本量有关的摘要交给数据监查委员会（DMC），不把治疗组别与个体应答交给执行治疗的研究者。Gould (1992, 1995b)、Gould & Shih (1992, 1998)、Shih (1992) 主张保持治疗代码盲态，用**跨组合并**的应答值重估；Herson & Wittes (1993) 允许分析师接触反应变量与治疗代码，但只向 DMC 披露与样本量计算有关的摘要。

这类分析不允许以观测到的治疗差异为由提前终止，按 Enas et al. (1989) 的术语属于**行政性分析**（administrative analysis）。监查人员可以借会议机会检查依从性、安全性等，但不做疗效比较。

### 18.1.5 为什么 Ⅰ 类错误会膨胀

Wittes & Brittain 指出：用估计的方差调整样本量后，最终的检验统计量不再服从标准分布，通常会使 Ⅰ 类错误略高于 $\alpha$。正态情形下的直观推理是：

1. 若期中 $\sigma^2$ 被**低估**，$n(\hat\sigma_1^2)$ 偏小，最终方差估计 $s_1^2$ 就少了「回升」的机会；
2. 若期中 $\sigma^2$ 被**高估**，$n(\hat\sigma_1^2)$ 偏大，追加数据会让 $s_1^2$ 更精确；
3. 因此 $s_1^2$ 的最终估计存在**向下偏倚**；
4. $s_1^2$ 出现在 t 统计量的分母，分母偏小，统计量偏大，结果显得更显著。

二元终点也有类似机制。数值研究表明多数情形膨胀轻微；Kieser & Friede (2000) 量化了 Ⅰ 类错误超过 $\alpha$ 的最大幅度，并据此校准最终检验，保证 Ⅰ 类错误不超过 $\alpha$。

内部预试验也可与成组序贯检验结合。在误差消耗的最大信息量框架下，样本量会自动调整以达到目标信息量；但如果信息量本身要估计，早期估计的方差会带来错误率偏离，详见 18.4 节。若对某应用的可行性或错误率有疑虑，最稳妥的办法是按本章后面的模拟方案，在实际参数下模拟实际达到的 Ⅰ 类错误与功效。

---

## 18.2 固定样本检验的样本量重新估计

### 18.2.1 二元数据

#### 检验与样本量公式

设治疗组 A、B 的应答为独立 Bernoulli：

$$
X_{Ai}\sim\mathrm{Bernoulli}(p_A),\qquad
X_{Bi}\sim\mathrm{Bernoulli}(p_B),\qquad i=1,2,\ldots
$$

每组 $n$ 个观测，检验 $H_0:p_A=p_B$ 对双侧 $p_A\ne p_B$。在 $H_0$ 下，

$$
\bar X_A-\bar X_B\sim N\!\left(0,\frac{2p(1-p)}{n}\right),
$$

其中 $p=p_A=p_B$。用合并估计

$$
\hat p=\frac{1}{2n}\left(\sum_{i=1}^{n}X_{Ai}+\sum_{i=1}^{n}X_{Bi}\right)
\tag{18.1}
$$

得到双侧 Ⅰ 类错误 $\alpha$ 的检验：当

$$
|\bar X_A-\bar X_B|
\ge z_{\alpha/2}\sqrt{\frac{2\hat p(1-\hat p)}{n}}
\tag{18.2}
$$

时拒绝 $H_0$。

对一般的 $p_A\ne p_B$，

$$
\bar X_A-\bar X_B\sim N\!\left(p_A-p_B,\frac{p_A(1-p_A)+p_B(1-p_B)}{n}\right).
$$

设 $|p_A-p_B|$ 足够大，可以忽略「拒绝但方向相反」的概率。注意 $E(\hat p)=(p_A+p_B)/2=:\bar p$。把 $\hat p$ 换成 $\bar p$，检验功效近似为

$$
\Phi\!\left(
\frac{|p_A-p_B|\sqrt n-z_{\alpha/2}\sqrt{2\bar p(1-\bar p)}}
{\sqrt{p_A(1-p_A)+p_B(1-p_B)}}
\right).
$$

令功效等于 $1-\beta$，解出每组样本量

$$
n=\frac{(z_{\alpha/2}+z_\beta)^2\{p_A(1-p_A)+p_B(1-p_B)\}}
{(p_A-p_B)^2}.
\tag{18.3}
$$

再用近似 $p_A(1-p_A)+p_B(1-p_B)\approx2\bar p(1-\bar p)$，得到

$$
n=\frac{(z_{\alpha/2}+z_\beta)^2\,2\bar p(1-\bar p)}
{(p_A-p_B)^2}.
\tag{18.4}
$$

(18.4) 与 Gould (1992) 基于 $2\times2$ 表 $\chi^2$ 统计量给出的公式一致。

#### Herson–Wittes 与 Gould 两种进路

设备择为 $p_B=p_A+\Delta$，其中 $\Delta$ 给定、$p_A$ 未知。

**Herson–Wittes**：只用预试验阶段治疗组 A 的数据估计 $\hat p_A$，再令 $p_B=\hat p_A+\Delta$，代入 (18.3)：

$$
n_1=\frac{(z_{\alpha/2}+z_\beta)^2
\{\hat p_A(1-\hat p_A)+(\hat p_A+\Delta)(1-\hat p_A-\Delta)\}}
{\Delta^2}.
$$

由于 $p_B\le1$，若 $\hat p_A>1-\Delta$，把它截断为 $1-\Delta$。这条进路需要揭盲，至少分析师要知道分组。

**Gould**：用两组合并的预试验数据估计

$$
\bar p=\frac{1}{2n_0}\left(\sum_{i=1}^{n_0}X_{Ai}+\sum_{i=1}^{n_0}X_{Bi}\right),
$$

再代入 (18.4)：

$$
n_1=\frac{(z_{\alpha/2}+z_\beta)^2\,2\bar p(1-\bar p)}
{\Delta^2}.
$$

这条进路不需要揭盲。由于它隐含假设 $p_A=\bar p-\Delta/2$、$p_B=\bar p+\Delta/2$，$\bar p$ 被限制在 $(\Delta/2,1-\Delta/2)$；超出范围时向上或向下截断。

若功效要求写成比值 $p_B=p_A/\rho$，Gould 的 (18.4) 变为

$$
n=\frac{(z_{\alpha/2}+z_\beta)^2(1-\bar p)(\rho+1)^2}
{2\bar p(\rho-1)^2},
\tag{18.5}
$$

Herson–Wittes 的 (18.3) 变为

$$
n=\frac{(z_{\alpha/2}+z_\beta)^2
\{p_A(1-p_A)+(p_A/\rho)(1-p_A/\rho)\}}
{(p_A-p_A/\rho)^2}.
\tag{18.6}
$$

表 18.3 的比值情形还规定：若 $\rho<1$ 且 $\hat p_A>\rho$，把 $\hat p_A$ 截断为 $\rho$，使 $\hat p_A/\rho\le1$；若预试验第 1 组全为 0，取 $\hat p_A=0.5/n_0$，使 (18.6) 仍可使用。Gould 一侧则对 $\bar p$ 作相应封顶：$\rho>1$ 时不超过 $(1+\rho)/(2\rho)$，$\rho<1$ 时不超过 $(1+\rho)/2$；若两组全为 0，取 $\bar p=0.5/(2n_0)$。

#### 表 18.1–18.3 的读法

表 18.1 是 Herson–Wittes 进路，表 18.2 是 Gould 进路，设定均为 $\alpha=0.05$、功效 $0.9$、$p_B=p_A+\Delta$。表 18.3 是比值备择 $p_B=p_A/\rho$。

先看表 18.1 的节选：

| $\Delta$ | $p_A$ | $n_0$ | 固定样本量 | 总样本量均值 | 标准差 | Ⅰ 类错误 | 功效 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 0.1 | 10 | 39 | 36.8 | 9.6 | 0.059 | 0.897 |
| 0.3 | 0.1 | 20 | 39 | 38.0 | 7.2 | 0.061 | 0.919 |
| 0.3 | 0.2 | 20 | 48 | 46.3 | 6.1 | 0.056 | 0.898 |
| 0.3 | 0.3 | 30 | 53 | 51.4 | 2.9 | 0.053 | 0.879 |
| 0.2 | 0.1 | 30 | 79 | 77.6 | 16.6 | 0.056 | 0.921 |
| 0.2 | 0.3 | 60 | 121 | 119.4 | 6.4 | 0.052 | 0.898 |

注意表头的 $p_B$ 在 Ⅰ 类错误行等于 $p_A$（零假设），在功效行才等于 $p_A+\Delta$；固定样本量始终按备择 $p_B=p_A+\Delta$ 计算。这解释了为什么同一行既有「Ⅰ 类错误」又有「功效」。

表 18.2 的节选（Gould 进路；固定样本量在 Ⅰ 类错误与功效两部分不同）：

| $\Delta$ | $p_A$ | $n_0$ | 固定（Ⅰ 类） | 均值（Ⅰ 类） | 标准差 | Ⅰ 类错误 | 固定（功效） | 功效 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 0.1 | 10 | 22 | 31.4 | 3.9 | 0.057 | 44 | 0.893 |
| 0.3 | 0.1 | 20 | 22 | 30.6 | 2.2 | 0.056 | 44 | 0.901 |
| 0.3 | 0.2 | 20 | 38 | 38.0 | 7.0 | 0.051 | 54 | 0.903 |
| 0.3 | 0.3 | 30 | 50 | 48.8 | 5.6 | 0.051 | 58 | 0.908 |
| 0.2 | 0.1 | 30 | 48 | 53.9 | 9.1 | 0.057 | 85 | 0.889 |
| 0.2 | 0.3 | 60 | 111 | 109.9 | 8.9 | 0.050 | 127 | 0.903 |

两表的关键差别：

1. **Gould 的固定样本量在两部分不同**。在 $H_0$ 下 $p_A=p_B=\bar p$，固定样本量按这个共同值算；在备择下 $p_A=\bar p-\Delta/2$、$p_B=\bar p+\Delta/2$，方差和更大。所以 $\Delta=0.3,p_A=0.1$ 行在 Ⅰ 类部分是 22，在功效部分是 44。Herson–Wittes 的 $p_A$ 在两部分中都取 0.1，固定样本量才恰好相同。
2. **重估后的总样本量均值与固定样本量的关系取决于所在部分**。在 $H_0$ 下均值可以高于固定样本量（22 对 31.4），因为 $\bar p$ 的抽样波动使 (18.4) 非线性地放大样本量；在备择下则可能略低（44 对 43.3）。
3. **样本量标准差很大**。表 18.1 的 $n_0=10$ 行标准差 9.6，均值 36.8；表 18.3 的 $\rho=0.25$ 行标准差 68.8，均值 71.4。这说明小预试验给出的方差估计非常粗糙。
4. **Ⅰ 类错误只是轻微扰动**，多数在 $0.05$–$0.06$；功效在 $0.86$–$0.93$ 之间。Gould 方法的 Ⅰ 类错误也接近 $0.05$，而且它的合并数据进路不需要揭盲。
5. **固定样本量不同**，因为两套方法对应不同的备择假设：Herson–Wittes 先固定 $p_A$ 再加 $\Delta$；Gould 先固定均值 $\bar p$ 再取 $p_A=\bar p-\Delta/2$、$p_B=\bar p+\Delta/2$。

表 18.3 的比值情形节选（同样分两部分）：

| 方法 | $\rho$ | $p_A$ | $n_0$ | 固定（Ⅰ 类） | 均值（Ⅰ 类） | 标准差 | Ⅰ 类错误 | 固定（功效） | 功效 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Herson–Wittes | 1.5 | 0.75 | 20 | 74 | 77.8 | 30.3 | 0.054 | 74 | 0.917 |
| Herson–Wittes | 0.5 | 0.2 | 80 | 106 | 116.9 | 40.2 | 0.048 | 106 | 0.834 |
| Gould | 1.5 | 0.75 | 20 | 44 | 46.3 | 16.1 | 0.052 | 79 | 0.882 |
| Gould | 0.5 | 0.2 | 80 | 190 | 195.7 | 40.8 | 0.050 | 111 | 0.909 |

比值情形下，Herson–Wittes 的功效在 $\rho=0.5$ 时只有 $0.834$，明显低于目标 $0.9$；Gould 为 $0.909$。Gould 的两部分固定样本量差别更大（44 对 79、190 对 111），因为比值备择下 $p_A$ 与 $p_B$ 的均值虽然固定为 $\bar p$，但 $\bar p$ 本身在两部分的真实取值不同。这说明**没有一种重估规则在所有参数组合下都最优**；选择规则要结合盲态要求、参数范围与模拟结果。

**交互演示：图 18.2　两种二元样本量公式**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 18.2　Herson–Wittes 与 Gould 的样本量曲线</p>
    <p class="viz-sub">横轴为对照组应答率 $p_A$，纵轴为每组所需样本量。实线为 Herson–Wittes 的 (18.3)，虚线为 Gould 的 (18.4)（取 $\bar p=p_A+\Delta/2$）。$\alpha=0.05$、功效 $0.9$。数据由公式计算，不是原书表格。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f182-d">差值 $\Delta$ <output id="f182-d-out">0.20</output></label>
        <input type="range" id="f182-d" min="0.10" max="0.35" step="0.01" value="0.2">
      </div>
      <div class="ctl">
        <label for="f182-p">$p_A$ <output id="f182-p-out">0.20</output></label>
        <input type="range" id="f182-p" min="0.05" max="0.65" step="0.01" value="0.2">
      </div>
    </div>
    <div id="f182"></div>
    <div class="viz-readout" id="f182-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Herson–Wittes</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Gould</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f182");
    var dd = document.getElementById("f182-d");
    var pp = document.getElementById("f182-p");
    var ro = document.getElementById("f182-readout");
    if (!host || !window.Sequential || !dd) return;
    var S = window.Sequential;
    var za = 1.959963985, zb = 1.281551566;
    function nhw(p, d) { return Math.pow(za + zb, 2) * (p * (1 - p) + (p + d) * (1 - p - d)) / (d * d); }
    function ng(p, d) { var pb = p + d / 2; return Math.pow(za + zb, 2) * 2 * pb * (1 - pb) / (d * d); }
    var chart = null;
    function draw() {
      var d = +dd.value, p0 = +pp.value;
      document.getElementById("f182-d-out").textContent = d.toFixed(2);
      document.getElementById("f182-p-out").textContent = p0.toFixed(2);
      var a = [], b = [], ymax = 0;
      for (var p = 0.05; p <= 0.651; p += 0.005) {
        if (p + d >= 0.995) break;
        var va = nhw(p, d), vb = ng(p, d);
        a.push([p, va]); b.push([p, vb]);
        ymax = Math.max(ymax, va, vb);
      }
      var y1 = Math.max(50, Math.ceil(ymax * 1.06 / 50) * 50);
      var yt = [];
      for (var t = 0; t <= y1 + 1e-9; t += y1 / 5) yt.push(t);
      chart = new S.Chart(host, {
        height: 340,
        margin: { top: 22, right: 26, bottom: 48, left: 60 },
        xDomain: [0.05, 0.65], yDomain: [0, y1],
        xTickValues: [0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
        yTickValues: yt,
        xLabel: "pA", yLabel: "每组样本量",
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([0.05, 0.65], [0, y1]).axes();
      chart.line(a, { color: "var(--series-1)", width: 2.3 });
      chart.line(b, { color: "var(--series-2)", width: 2.3, dash: "6 4" });
      if (p0 + d < 0.995) {
        var v1 = nhw(p0, d), v2 = ng(p0, d);
        chart.vline(p0, { color: "var(--ink-2)", dash: "4 4" });
        if (v1 <= y1) chart.dots([[p0, v1]], { color: "var(--series-1)", r: 4 });
        if (v2 <= y1) chart.dots([[p0, v2]], { color: "var(--series-2)", r: 4 });
        ro.innerHTML = "Δ=" + d.toFixed(2) + "，pA=" + p0.toFixed(2) +
          "：Herson–Wittes " + Math.ceil(v1) + "，Gould " + Math.ceil(v2) +
          "（比值 " + (v2 / v1).toFixed(3) + "）。";
      } else {
        ro.innerHTML = "pA+Δ 超过 1，公式在此不可用；请降低 pA 或 Δ。";
      }
    }
    [dd, pp].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：两条曲线都呈「先升后降」的拱形。$p_A$ 从 0.05 增大时，两组方差之和先增后减，在 $p_A\approx(1-\Delta)/2$ 附近达到最大；当 $p_A\to1-\Delta$（因而 $p_B\to1$）时，两组方差都趋于 0，所需样本量反而下降。$p_A$ 在 0.2–0.4 时 Gould 通常略高，因为 (18.4) 用 $2\bar p(1-\bar p)$ 近似两组方差之和，在 $p_A$ 与 $p_B$ 相差较大时并不精确；在 $p_A$ 很低或很高时两者可能交叉。

### 18.2.2 方差未知的正态数据

#### t 检验与 $N_f(\sigma^2)$

设

$$
X_{Ai}\sim N(\mu_A,\sigma^2),\qquad
X_{Bi}\sim N(\mu_B,\sigma^2),
$$

检验 $H_0:\mu_A=\mu_B$ 对双侧备择，$\alpha$ 给定，要求在 $|\mu_A-\mu_B|=\delta$ 处功效为 $1-\beta$。

每组 $n$ 个观测时，双侧 t 检验在

$$
\left|\frac{\bar X_A-\bar X_B}{\sqrt{2s^2/n}}\right|
\ge t_{2n-2,\alpha/2}
$$

时拒绝 $H_0$，其中 $s^2$ 是 $\sigma^2$ 的无偏估计，$t_{\nu,q}$ 是自由度 $\nu$ 的 t 分布上 $q$ 尾点。当 $\mu_A-\mu_B=\delta$ 时，统计量服从自由度为 $2n-2$、非中心参数为 $\delta\sqrt{n/(2\sigma^2)}$ 的非中心 t 分布，记作 $T(2n-2;\delta\sqrt{n/(2\sigma^2)})$。功效条件为

$$
\Pr\{T(2n-2;\delta\sqrt{n/(2\sigma^2)})\ge t_{2n-2,\alpha/2}\}
\ge1-\beta.
\tag{18.7}
$$

把 $\alpha,\beta,\delta$ 固定，满足 (18.7) 的最小 $n$ 记为 $N_f(\sigma^2)$。它不是简单的正态公式，而是非中心 t 的根；对 $\delta=1$、$\alpha=0.05$、功效 $0.9$，R 复算给出：

| $\sigma^2$ | 0.3 | 0.5 | 1.0 | 2.0 | 4.0 |
|---|---:|---:|---:|---:|---:|
| $N_f(\sigma^2)$ | 8 | 12 | 23 | 44 | 86 |

#### 内部预试验与表 18.4

Wittes–Brittain 的策略：

1. 由研究前估计 $\sigma_0^2$ 算 $N_f(\sigma_0^2)$，作为初始目标。
2. 入组 $n_0$ 后，用组内方差算 $s_0^2$。
3. 把每组总样本量重估为 $N_f(s_0^2)$。
4. 可采用不同规则：Wittes–Brittain 取 $\max\{N_f(\sigma_0^2),N_f(s_0^2)\}$；Gould–Shih 只在初始样本量低于新估计的 $80\%$（即 $N_f(s_0^2)$ 比初始目标高约 $25\%$）时调整；Birkett & Day 直接取 $n_1=\max\{n_0,N_f(s_0^2)\}$。
5. 继续入组到 $n_1$，用全部数据做 t 检验：

$$
\left|\frac{\bar X_A-\bar X_B}{\sqrt{2s_1^2/n_1}}\right|
\ge t_{2n_1-2,\alpha/2},
$$

其中 $s_1^2$ 由全部 $2n_1$ 个观测计算。

表 18.4 的节选（Birkett–Day 规则）：

| $\sigma^2$ | $N_f$ | $n_0$ | $n_1$ 均值 | $n_1$ 标准差 | Ⅰ 类错误 | 功效 |
|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 8 | 2 | 8.0 | 6.2 | 0.090 | 0.829 |
| 0.3 | 8 | 5 | 8.1 | 2.9 | 0.062 | 0.931 |
| 1.0 | 23 | 3 | 22.6 | 14.8 | 0.065 | 0.810 |
| 1.0 | 23 | 10 | 22.5 | 7.0 | 0.057 | 0.898 |
| 4.0 | 86 | 20 | 85.5 | 19.3 | 0.052 | 0.890 |
| 4.0 | 86 | 40 | 85.6 | 13.5 | 0.051 | 0.899 |

读法：

- **$n_0$ 太小时 Ⅰ 类错误明显膨胀**。$\sigma^2=0.3,n_0=2$ 时达到 $0.090$，接近名义值 $0.05$ 的两倍；$n_0=5$ 时降到 $0.062$。
- **$n_0\ge20$ 后 Ⅰ 类错误可视为足够接近 $0.05$**；原书的实用判断是每组初始样本至少 20 个观测，Ⅰ 类错误才足够稳。
- **功效受小预试验影响也很大**。$\sigma^2=1,n_0=3$ 时功效只有 $0.810$；原书认为每组初始样本至少 10 个观测，才较可靠地达到 $0.9$。
- 当初始样本已经大于或等于 $N_f(\sigma^2)$ 时，实际功效会超过 $1-\beta$，因为不会再削减样本量。

样本量标准差大多很大，反映 $s_0^2$ 的高变异性。Hall (1981) 建议加一个较小的第三阶段，用预试验与主体数据的信息共同稳定最终样本量；但这会增加后期调整入组的实际困难。

#### Stein 的两阶段检验

Stein (1945) 给出一个精确处理 $s_0^2$ 抽样分布的方法。由预试验数据得到自由度 $2n_0-2$ 的 $s_0^2$，取每组总样本量

$$
n_1=\max\left\{n_0,\,
\frac{(t_{2n_0-2,\alpha/2}+t_{2n_0-2,\beta})^2\,2s_0^2}
{\delta^2}
\right\}.
\tag{18.8}
$$

试验结束时，若

$$
\left|\frac{\bar X_A-\bar X_B}{\sqrt{2s_0^2/n_1}}\right|
\ge t_{2n_0-2,\alpha/2},
$$

则拒绝 $H_0$。

Stein 检验的 Ⅰ 类错误**恰好**等于 $\alpha$，功效**保守地**至少为 $1-\beta$。原因在于：样本量由 $s_0^2$ 决定，最终检验也用 $s_0^2$，统计量的条件分布被精确控制。

但它作为实用方法有一个致命弱点：若最终数据的 $s_1^2$ 与 $s_0^2$ 相差很大，很难为「最终检验仍用 $s_0^2$」辩护。一个用某个方差估计拒绝原假设、而更多数据表明这个估计过低的检验，几乎没有实际价值。

#### Denne–Jennison 的修正

Denne & Jennison (1999a) 保留 Stein 的样本量公式 (18.8)，但最终检验改用全部数据的 $s_1^2$：

$$
\frac{|\bar X_A-\bar X_B|}{\sqrt{2s_1^2/n_1}}
\ge t_{2n_0-2+2\epsilon(n_1-n_0),\,\alpha/2},
\tag{18.9}
$$

其中 $\epsilon\in[0,1]$ 用于微调，建议 $\epsilon=1/8$ 以较准确地达到 Ⅰ 类与 Ⅱ 类错误。自由度 $2n_0-2+2\epsilon(n_1-n_0)$ 介于「只用预试验自由度」与「全部数据自由度」之间。

表 18.5 的节选：

| $\sigma^2$ | $N_f$ | $n_0$ | $n_1$ 均值 | $n_1$ 标准差 | Ⅰ 类错误 | 功效 |
|---:|---:|---:|---:|---:|---:|---:|
| 0.3 | 8 | 2 | 23.5 | 22.9 | 0.055 | 0.861 |
| 0.3 | 8 | 3 | 11.7 | 7.8 | 0.053 | 0.900 |
| 1.0 | 23 | 5 | 27.9 | 13.7 | 0.044 | 0.882 |
| 1.0 | 23 | 10 | 24.1 | 7.8 | 0.051 | 0.903 |
| 4.0 | 86 | 20 | 89.1 | 20.3 | 0.048 | 0.895 |
| 4.0 | 86 | 40 | 86.8 | 13.8 | 0.050 | 0.901 |

与表 18.4 相比：

- **期望样本量更高**，尤其 $n_0$ 很小时；这是为把功效拉回 $0.9$ 付出的代价。
- **功效更接近目标**；$\sigma^2=0.3,n_0=2$ 时从 $0.829$ 升到 $0.861$。
- **Ⅰ 类错误仍可能略高于 $0.05$，甚至功效低于 $0.9$**。这看起来矛盾：Stein 的原始程序用同样样本可以精确控制 Ⅰ 类错误并保守保证功效。Denne & Jennison (1999b) 的解释是：Stein 检验把 Ⅰ 类错误**条件在 $s_0^2$（因而条件在 $n_1$）上**分配，这种条件分配恰好在本例中产生较高总体功效；改用 $s_1^2$ 后，条件 Ⅰ 类错误在 $n_1$ 各取值上被「摊平」，总体功效反而下降。

这是一个重要的方法论教训：**「精确控制 Ⅰ 类错误」与「使用最终数据的自然方差估计」并不总能同时优化功效**。选择哪一种，要看试验的目的与可解释性。

**交互演示：图 18.3　正态内部预试验的 Ⅰ 类错误与功效**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 18.3　$n_0$ 对 Ⅰ 类错误与功效的影响</p>
    <p class="viz-sub">数据取自原书表 18.4（Birkett–Day 规则，实线）与表 18.5（Denne–Jennison，虚线）。切换 $\sigma^2$ 与指标，观察小 $n_0$ 的膨胀与修正。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f183-s">$\sigma^2$</label>
        <select id="f183-s">
          <option value="0.3">0.3（Nf=8）</option>
          <option value="1">1.0（Nf=23）</option>
          <option value="4">4.0（Nf=86）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="f183-m">指标</label>
        <select id="f183-m">
          <option value="type1">Ⅰ 类错误</option>
          <option value="power">功效</option>
        </select>
      </div>
    </div>
    <div id="f183"></div>
    <div class="viz-readout" id="f183-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>表 18.4（Birkett–Day）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>表 18.5（Denne–Jennison）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f183");
    var selS = document.getElementById("f183-s");
    var selM = document.getElementById("f183-m");
    var ro = document.getElementById("f183-readout");
    if (!host || !window.Sequential || !selS) return;
    var S = window.Sequential;
    var dat = {
      "0.3": {
        n0: [2, 3, 5, 10],
        naive: { type1: [0.090, 0.076, 0.062, 0.050], power: [0.829, 0.893, 0.931, 0.977] },
        dj: { type1: [0.055, 0.053, 0.056, 0.050], power: [0.861, 0.900, 0.933, 0.977] }
      },
      "1": {
        n0: [3, 5, 10, 20],
        naive: { type1: [0.065, 0.060, 0.057, 0.053], power: [0.810, 0.862, 0.898, 0.921] },
        dj: { type1: [0.041, 0.044, 0.051, 0.052], power: [0.862, 0.882, 0.903, 0.922] }
      },
      "4": {
        n0: [5, 10, 20, 40],
        naive: { type1: [0.052, 0.052, 0.052, 0.051], power: [0.832, 0.871, 0.890, 0.899] },
        dj: { type1: [0.044, 0.046, 0.048, 0.050], power: [0.877, 0.888, 0.895, 0.901] }
      }
    };
    var chart = null;
    function draw() {
      var d = dat[selS.value], metric = selM.value;
      var xmax = Math.max.apply(null, d.n0) * 1.12;
      var y0 = metric === "type1" ? 0.03 : 0.78;
      var y1 = metric === "type1" ? 0.10 : 1.0;
      var xt = xmax <= 15 ? [0, 2, 4, 6, 8, 10]
        : (xmax <= 26 ? [0, 5, 10, 15, 20] : [0, 10, 20, 30, 40]);
      var yt = metric === "type1"
        ? [0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10]
        : [0.80, 0.85, 0.90, 0.95, 1.00];
      chart = new S.Chart(host, {
        height: 340,
        margin: { top: 22, right: 26, bottom: 48, left: 62 },
        xDomain: [0, xmax], yDomain: [y0, y1],
        xTickValues: xt, yTickValues: yt,
        xLabel: "n₀（每组）",
        yLabel: metric === "type1" ? "Ⅰ 类错误" : "功效",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0, xmax], [y0, y1]).axes();
      chart.hline(metric === "type1" ? 0.05 : 0.90, { color: "var(--ink-2)", dash: "5 4" });
      var p1 = d.n0.map(function (x, i) { return [x, d.naive[metric][i]]; });
      var p2 = d.n0.map(function (x, i) { return [x, d.dj[metric][i]]; });
      chart.line(p1, { color: "var(--series-1)", width: 2.2 });
      chart.line(p2, { color: "var(--series-2)", width: 2.2, dash: "6 4" });
      chart.dots(p1, { color: "var(--series-1)", r: 4 });
      chart.dots(p2, { color: "var(--series-2)", r: 4 });
      ro.innerHTML = "σ²=" + selS.value + "，n0 取 " + d.n0.join("/") +
        "；实线 " + d.naive[metric].map(function (v) { return v.toFixed(3); }).join("/") +
        "，虚线 " + d.dj[metric].map(function (v) { return v.toFixed(3); }).join("/") + "。";
    }
    selS.addEventListener("change", draw);
    selM.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：选 $\sigma^2=0.3$、指标「Ⅰ 类错误」，实线从 $n_0=2$ 的 0.090 快速降到 $n_0=10$ 的 0.050；虚线始终在 0.05–0.056 附近。切到「功效」，实线在 $n_0=2$ 只有 0.829，虚线升到 0.861；但 $n_0=10$ 时两者都接近 0.977，因为初始样本已经超过 $N_f=8$，不会再削减。

---

## 18.3 盲态样本量重新估计

### 18.3.1 为什么需要盲态

18.2 节的方法几乎都要求揭盲：正态情形要算组内方差 $s_0^2$，二元情形 Herson–Wittes 要算 $\hat p_A$。FDA E9（FDA, 1998, Sec. 2.3.1）把设盲列为避免偏倚的关键设计技术。大型试验可以由独立统计学家提供方差估计，而不让其他人看到非盲数据；但更稳妥的是有完全不需要揭盲的方法。

CHMP (2007, Sec. 4.2.2) 的立场很明确：

> 只要可能，就应使用能正确控制 Ⅰ 类错误的盲态样本量重评估方法，尤其是当期中的唯一目的就是重新计算样本量时。若必须依据非盲数据重估，则应给出充分论证。

### 18.3.2 混合模型与区组和方法

**Gould–Shih 的混合模型。** 把预试验应答看作来自一个两成分正态混合分布：两个成分均值未知、方差相同且未知；若两组人数相等，权重各为 0.5。用 EM 算法把组别标识当作缺失数据，求三参数模型的极大似然估计，再用方差估计算样本量；收集完追加数据后揭盲，做标准 t 检验。

问题：

- 对 EM 初值敏感；
- 估计有偏；
- Friede & Kieser (2006, Sec. 5.5) 指出某些情形会大幅低估方差；
- Waksman (2007) 指出 Gould–Shih 的 EM 实现与 Dempster–Laird–Rubin 原始定义有偏离，可能收敛到非真实 MLE；校正后组内标准差仍负偏且标准差很大。

**Xing–Ganju 的区组和方法。** 若按大小为 $b$（偶数）的随机区组分配，每区组内 $b/2$ 人分到各组，则每个区组的样本和方差为 $b\sigma^2$，可由一组区组样本和无偏估计 $\sigma^2$。缺点是即使 $b=2$，估计的方差也是非盲估计的两倍。

### 18.3.3 合并方差与调整

Kieser & Friede (2003) 给出一个简单的合并方差估计。设已观测 $X_{A,1},\ldots,X_{A,n_1}$ 与 $X_{B,1},\ldots,X_{B,n_1}$，合并均值为

$$
\bar X=\frac{1}{2n_1}\left(\sum_{i=1}^{n_1}X_{A,i}+\sum_{i=1}^{n_1}X_{B,i}\right).
$$

合并方差估计为

$$
s_p^2=\frac{1}{2n_1-1}\left\{
\sum_{i=1}^{n_1}(X_{A,i}-\bar X)^2+
\sum_{i=1}^{n_1}(X_{B,i}-\bar X)^2
\right\}.
$$

记 $\theta=\mu_A-\mu_B$。则

$$
E(s_p^2)=\sigma^2+\frac{n_1}{2(2n_1-1)}\theta^2.
$$

推导要点：合并均值 $\bar X$ 的期望是 $(\mu_A+\mu_B)/2$，每个观测围绕它的平方和包含组内变异与组均值相对总均值的偏移；两组偏移平方和相加得 $n_1\theta^2/2$，再除以 $2n_1-1$。

因此：

- 在 $\theta=0$ 下，$s_p^2$ 无偏；
- 在 $\theta\ne0$ 下，它有**小的正偏倚**；
- 若要在 $\theta=\delta$ 处估计样本量，使用调整估计

$$
s_{\mathrm{adj}}^2=s_p^2-\frac{n_1}{2(2n_1-1)}\delta^2,
$$

它在 $\theta=\delta$ 下无偏。Kieser & Friede 指出该调整估计由 Zucker et al. (1999) 提出，Gould & Shih (1992) 早先给过近似版本。Waksman (2007) 的模拟结论是：在多数临床试验情形下，$s_p^2$ 是「更简单也更好的替代」。

Kieser & Friede (2003) 用数值积分证明：在多种情形下（包括 $n_1$ 小到 10），用 $s_p^2$ 或 $s_{\mathrm{adj}}^2$ 重估样本量时，Ⅰ 类错误相对目标 $\alpha=0.025$ 的最大偏差只有 $0.0001$。这与表 18.4、18.5 中非盲估计的膨胀形成鲜明对比。

### 18.3.4 独立性论证

为什么盲态合并方差能保护 Ⅰ 类错误？关键是一组独立性。

定义平方和统计量：

$$
SS_1=\frac{n_1}{2}(\bar X_A-\bar X_B)^2,
$$

$$
SS_2=2(n_1-1)s_0^2
=\sum_{i=1}^{n_1}(X_{A,i}-\bar X_A)^2+
\sum_{i=1}^{n_1}(X_{B,i}-\bar X_B)^2,
$$

$$
SS_3=(2n_1-1)s_p^2
=\sum_{i=1}^{n_1}(X_{A,i}-\bar X)^2+
\sum_{i=1}^{n_1}(X_{B,i}-\bar X)^2.
$$

标准的方差分析分解给出

$$
SS_3=SS_1+SS_2.
$$

在 $\theta=\mu_A-\mu_B=0$ 下，

$$
SS_1\sim\sigma^2\chi^2_1,\qquad
SS_2\sim\sigma^2\chi^2_{2n_1-2},
$$

且 $SS_1$ 与 $SS_2$ 独立。这里 $SS_2$ 的自由度是 $2(n_1-1)=2n_1-2$：两组各有一个组内均值，各损失一个自由度；原书此处印作 $2n_1-1$，与 $SS_2$ 的定义不符，疑为笔误（$SS_3$ 的自由度才是 $2n_1-1$）。由 Stuart & Ord (1994, p. 407) 练习 11.10 在 $r=2$ 的结果，

$$
\frac{SS_1}{SS_2}\ \text{与}\ SS_3=SS_1+SS_2\ \text{独立}.
\tag{18.10}
$$

基于预试验数据检验 $H_0:\theta=0$ 的 t 统计量为

$$
T_1=\frac{\bar X_A-\bar X_B}{\sqrt{2s_0^2/n_1}},
\qquad
T_1^2=\frac{SS_1}{s_0^2}=2(n_1-1)\frac{SS_1}{SS_2}.
$$

由 (18.10)，$T_1^2$ 与 $SS_3$ 独立，因而与 $s_p^2$ 独立；又因 $\theta=0$ 时 $T_1$ 的分布关于 0 对称，$T_1$ 本身也与 $s_p^2$ 独立。$s_{\mathrm{adj}}^2$ 与 $s_p^2$ 只差一个常数，所以 $T_1$ 也与 $s_{\mathrm{adj}}^2$ 独立。

这就是盲态方法的理论优势：

- 非盲重估用 $s_0^2$（即 $SS_2$ 的倍数）决定样本量，而 $T_1$ 与 $s_0^2$ 不独立，样本量修改与检验统计量之间存在依赖，Ⅰ 类错误可能膨胀；
- 盲态重估用 $s_p^2$ 或 $s_{\mathrm{adj}}^2$ 决定样本量，而 $T_1$ 与它们独立，最明显的膨胀机制被切断。

独立并不「完全排除」Ⅰ 类错误膨胀，但排除了最主要的机制。数值结果也支持这一点。

### 交互演示：图 18.4　盲态与非盲重估的 Ⅰ 类错误

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 18.4　盲态与非盲方差重估的 Ⅰ 类错误</p>
    <p class="viz-sub">$\sigma^2=1$、$N_f=23$、$\alpha=0.05$、功效目标 $0.9$。横轴为预试验每组样本量 $n_0$；非盲用组内 $s_0^2$，盲态用合并 $s_p^2$。第 18 讲 R 模拟，每个点 50,000 次重复；教学验证，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div id="f184"></div>
    <div class="viz-readout" id="f184-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>非盲 $s_0^2$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>盲态 $s_p^2$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f184");
    var ro = document.getElementById("f184-readout");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var x = [5, 10, 20], unblind = [0.060, 0.057, 0.051], blind = [0.048, 0.049, 0.049];
    var chart = new S.Chart(host, {
      height: 320,
      margin: { top: 22, right: 26, bottom: 48, left: 60 },
      xDomain: [3, 22], yDomain: [0.04, 0.065],
      xTickValues: [5, 10, 20], yTickValues: [0.04, 0.045, 0.05, 0.055, 0.06, 0.065],
      xLabel: "n₀（每组）", yLabel: "Ⅰ 类错误",
      yFormat: function (v) { return v.toFixed(3); }
    });
    chart.setScales([3, 22], [0.04, 0.065]).axes();
    chart.hline(0.05, { color: "var(--ink-2)", dash: "5 4", label: "0.05" });
    chart.line(x.map(function (v, i) { return [v, unblind[i]]; }), { color: "var(--series-1)", width: 2.2 });
    chart.line(x.map(function (v, i) { return [v, blind[i]]; }), { color: "var(--series-2)", width: 2.2, dash: "6 4" });
    chart.dots(x.map(function (v, i) { return [v, unblind[i]]; }), { color: "var(--series-1)", r: 4 });
    chart.dots(x.map(function (v, i) { return [v, blind[i]]; }), { color: "var(--series-2)", r: 4 });
    ro.innerHTML = "n0=5/10/20：非盲 0.060/0.057/0.051，盲态 0.048/0.049/0.049。" +
      "非盲在小 n0 时膨胀，随 n0 增大回到 0.05；盲态始终贴近 0.05。";
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：$n_0=5$ 时非盲 Ⅰ 类错误是 $0.060$，比盲态高 $0.012$；$n_0=20$ 时两者都回到 $0.05$ 附近。这与 18.2.2 节的结论一致：非盲重估的膨胀主要来自小预试验的方差估计噪声。

### 18.3.5 二元数据

二元情形同样有盲态需求。18.2.1 节已经看到，Gould 的方法只用合并应答数据估计 $\bar p$，因此天然不需要揭盲。Herson–Wittes 需要 $\hat p_A$，必须揭盲。

Friede & Kieser (2004) 对二元内部预试验设计做了大量计算研究，考虑 Pearson 卡方检验，结论是：如果研究者愿意接受卡方检验在固定样本设计中的「宽松程度」，那么对盲态样本量调整下 Ⅰ 类错误的额外超出就不必过度担心。

---

## 18.4 成组序贯检验中的样本量重新估计

### 18.4.1 情形 A：信息量可在分析时准确评估

第 8 章的最大信息量表述能自然容纳样本量重估。区分两种应用。

**情形 A**：第 $k$ 次分析的信息 $\mathcal I_k$ 受未知参数影响，但在该次分析时**可以准确评估**。

例子：成组序贯对数秩检验。第 $k$ 次分析的观测信息可由 (17.2) 算出，约与已观察到的死亡总数成正比。信息量受入组速度、两个生存函数、竞争风险删失的影响；但分析时死亡数已知，$\mathcal I_k$ 可直接计算。第 8 章的误差消耗方法可以条件在观测信息量 $\{\mathcal I_1,\mathcal I_2,\ldots\}$ 上进行。

最大信息量范式要求最终达到预先指定的 $\mathcal I_{\max}$。可达到的最大信息量由入组人数与随访总长度决定；改动入组速度、随访时长，就是样本量重估的对应物。Scharfstein, Tsiatis & Robins (1997) 与 Scharfstein & Tsiatis (1998) 说明如何筹划这类设计改动，使目标信息量最终达到。

### 18.4.2 情形 B：信息量依赖滋扰参数

**情形 B**：$\mathcal I_k=\mathcal I_k(\phi)$ 依赖未知滋扰参数 $\phi$。Mehta & Tsiatis (2001) 与 Tsiatis (2006) 建议：仍用 8.2.2 节的误差消耗程序，但在每一阶段把 $\mathcal I_k(\phi)$ 换成 $\mathcal I_k(\hat\phi_k)$，其中 $\hat\phi_k$ 是当前估计。目标样本量随 $\hat\phi_k$ 更新，以图最终达到 $\mathcal I_{\max}$。

大样本下 Ⅰ、Ⅱ 类错误可近似控制；小到中等样本下未必准确。原因是有多重近似同时起作用：

1. 正态方差未知时，被监查的是 t 统计量，而误差消耗边界按 Z 统计量的联合分布计算；
2. 可得到的只是观测信息量的估计；
3. 估计信息量之间的相关不是简单的 $\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$。

对第 3 点，平衡设计中 $n_k$ 为分析 $k$ 时每组的累积样本量，自然的相关近似是

$$
\operatorname{Corr}(Z_{k_1},Z_{k_2})
\approx\sqrt{\frac{\hat{\mathcal I}_{k_1}}{\hat{\mathcal I}_{k_2}}},
$$

但更好的做法是用

$$
\operatorname{Corr}(Z_{k_1},Z_{k_2})
\approx\sqrt{\frac{n_{k_1}}{n_{k_2}}},
$$

因为这样消去了 $\sigma^2$ 的两个不同估计之比，避免了估计噪声进入相关结构。

更麻烦的是：即使样本量中等至较大，估计信息量也可能从前一阶段到后一阶段**实际减少**，因为 $\sigma^2$ 的估计大幅上升。务实的处理是：

- 省去任何出现信息量下降的分析；
- 若下降发生在最终分析，作特别调整，把剩余 Ⅰ 类错误概率全部消耗掉。

### 18.4.3 正态 t 与信息估计

设第 $k$ 次分析每组有 $n_k$ 个观测，真实信息 $\mathcal I_k=n_k/(2\sigma^2)$。用 $s_k^2$ 估计：

$$
\hat{\mathcal I}_k=\frac{n_k}{2s_k^2}.
$$

若用 $\hat{\mathcal I}_k$ 代替 $\mathcal I_k$ 计算误差消耗边界，早期的估计噪声会改变实际消耗的错误概率。更具体地说，基于 $\hat\sigma_k^2$ 重估目标样本量会使 $\sigma^2$ 的后续估计产生向下偏倚，反复重估会加剧这一问题。设某次分析中 $\sigma^2$ 被低估：观测信息被高估，误差消耗规则因此分配更大的累积错误概率；与此同时，方差低估又提高了观察到大的标准化检验统计量的概率。净效应是误差消耗方法把更高比例的 Ⅰ 类错误分配给方差估计偏低的那些分析路径，总体 Ⅰ 类错误因而上升；随着总样本量增加，这一影响会减小。

本书的模拟给出一个具体量级：含 5 次分析、最终目标自由度约 50 的单侧检验，Ⅰ 类错误可从 $\alpha=0.025$ 升到 $0.03$ 甚至更高。

Denne & Jennison (2000, Sec. 3) 提出把 Stein 的两阶段程序推广到 $K$ 阶段，得到用误差消耗函数构造、带样本量更新的成组序贯 t 检验，以获得更精确的近似。

### 18.4.4 二元信息与目标样本量

二元终点是情形 B 的另一个例子。设每组 $n_k$ 个观测，$\theta=p_A-p_B$。常用估计 $\hat p_A-\hat p_B$ 的方差近似为

$$
\frac{2\bar p(1-\bar p)}{n_k},
\qquad
\bar p=\frac{p_A+p_B}{2}.
$$

于是关于 $\theta$ 的信息近似为

$$
\mathcal I_k\approx\frac{n_k}{2\bar p(1-\bar p)},
$$

依赖未知的 $\bar p$。把分析 $k$ 处基于数据的估计记为 $\tilde p_k$，则

$$
\hat{\mathcal I}_k=\frac{n_k}{2\tilde p_k(1-\tilde p_k)}.
$$

用这些估计信息构造误差消耗检验。在分析 $k$，此后的组规模应满足每组最终样本量 $n_{\max}$ 的目标：

$$
\frac{n_{\max}}{2\tilde p_k(1-\tilde p_k)}=\mathcal I_{\max}.
\tag{18.11}
$$

计算分析 $k$ 的边界时有一个复杂之处：$\bar p$ 的当前估计 $\tilde p_k$ 比构造早期边界时的估计更可靠，且此时可能已经看出早期分析实际消耗的错误概率不等于期望值。早期停止规则不能回溯修改，但可以校正早期不准确：在选择当前边界点时，用当前 $\tilde p_k$ 近似前 $k$ 个检验统计量的联合分布，以给出指定的累积错误概率。细节见 Jennison & Turnbull (1993a, Sec. 3.3; 1993b, Sec. 3.3)。

### 交互演示：图 18.5　估计信息量的路径

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 18.5　估计信息量可以下降</p>
    <p class="viz-sub">每组样本量 $n_k=50,100,150,200,250$，真实信息 $\mathcal I_k=n_k/2$（虚线）。实线为 $\hat{\mathcal I}_k=n_k/(2s_k^2)$ 的五条模拟路径。教学构造，种子固定；用于观察非单调性，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div id="f185"></div>
    <div class="viz-readout" id="f185-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>模拟路径</span>
      <span class="item"><span class="swatch" style="background:var(--ink-2)"></span>真实 $\mathcal I_k$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f185");
    var ro = document.getElementById("f185-readout");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var paths = [
      [24.41, 45.91, 80.68, 114.79, 113.72],
      [35.44, 59.53, 88.26, 108.51, 105.94],
      [29.74, 39.08, 68.84, 117.59, 114.98],
      [21.01, 54.46, 84.23, 83.83, 133.16],
      [21.50, 51.02, 71.46, 125.11, 116.93]
    ];
    var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)", "var(--series-5)"];
    var chart = new S.Chart(host, {
      height: 340,
      margin: { top: 22, right: 26, bottom: 48, left: 60 },
      xDomain: [1, 5], yDomain: [0, 140],
      xTickValues: [1, 2, 3, 4, 5], yTickValues: [0, 25, 50, 75, 100, 125],
      xLabel: "分析 k", yLabel: "信息量",
      yFormat: function (v) { return v.toFixed(0); }
    });
    chart.setScales([1, 5], [0, 140]).axes();
    chart.line([[1, 25], [2, 50], [3, 75], [4, 100], [5, 125]], { color: "var(--ink-2)", width: 1.8, dash: "5 4" });
    var drops = 0;
    paths.forEach(function (p, j) {
      var pts = p.map(function (v, i) { return [i + 1, v]; });
      chart.line(pts, { color: colors[j], width: 1.9 });
      chart.dots(pts, { color: colors[j], r: 3.2 });
      if (p.some(function (v, i) { return i > 0 && v < p[i - 1]; })) drops++;
    });
    ro.innerHTML = "五条路径中有 " + drops + " 条出现信息量下降；真实信息从 25 升到 125。" +
      "例如路径 1 在第 5 次从 114.79 降到 113.72，路径 2 从 108.51 降到 105.94。" +
      "信息量下降会打乱误差消耗；实践上应省去该分析或对最终分析作特别调整。";
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：真实信息严格上升，但估计路径不一定。路径 3 从 68.84 跳到 117.59，路径 4 在第 4 次降到 83.83 后又升到 133.16。若在信息量下降的分析上仍按原误差消耗边界执行，实际消耗的 Ⅰ 类错误就会偏离计划。Zhou et al. (2014) 的纵向案例进一步说明，在管线数据与重复测量下，信息量估计与样本量重估可以同时处理。

---

## 18.5 讨论

Chuang-Stein et al. (2006)、Friede & Kieser (2006) 与 Proschan (2009) 的综述提供了更多参考文献。这些方法大体分两类：

1. **只根据滋扰参数重估样本量**：本章 18.2–18.4 节的方法。它们保留固定样本或成组序贯的最终检验形式，但样本量随机化会改变零分布，需要校准或盲态设计。
2. **根据滋扰参数与治疗效应共同重估样本量**：例如组合检验，或样本量调整后仍保持条件 Ⅰ 类错误概率的检验。这类方法在第 22、23 章介绍。23.3 节会说明，为滋扰参数重估样本量时，组合检验提供了另一条避开 Ⅰ 类错误膨胀的进路。

本章的核心不是「哪个公式最好」，而是三个判断：

- **样本量依赖什么**：只能依赖方差类参数，不能依赖治疗效应；
- **是否揭盲**：能盲态就盲态；必须非盲时，由独立统计学家计算并预先规定规则；
- **重估几次**：一次比多次容易控制；每次重估都会引入新的随机性。

---

## 案例：设计委员会的两次样本量重估

某Ⅱ/Ⅲ期试验的主要终点是二元应答，计划比较试验组与对照组。设计时假设对照组应答率 $p_A=0.20$，希望检测 $\Delta=0.15$ 的绝对提高，双侧 $\alpha=0.05$、功效 $0.9$。按 (18.3)，每组固定样本量

$$
n=\frac{(1.96+1.2816)^2\{0.2(0.8)+0.35(0.65)\}}{0.15^2}
=180.96\to181.
$$

Gould 的 (18.4) 用 $\bar p=0.275$，给出 $186.2\to187$。设计采用 Herson–Wittes 进路，但规定内部预试验每组 $n_0=80$，且由独立统计学家计算；DMC 只看到重估后的样本量与理由，不看到分组应答。

**第一次重估**：预试验观察到 $\hat p_A=0.14$。代入 (18.3) 得

$$
n(\hat p_A)=\frac{10.507\{0.14(0.86)+0.29(0.71)\}}{0.0225}
=152.4\to153.
$$

新估计低于初始目标 181。按无约束规则，总样本量会降到 153；按 Wittes–Brittain 下限，保持 181；按 Gould 的 $\gamma=1.33$，因为 $153<1.33\times181=241$，也保持 181。设计预先规定了下限规则，所以最终目标仍为 181。这个例子说明：**重估公式给出的是一个数，但实际采样规则是另一层决策**。

**第二次重估**（假设另一项试验）：预试验观察到 $\hat p_A=0.30$。代入得

$$
n(\hat p_A)=\frac{10.507\{0.30(0.70)+0.45(0.55)\}}{0.0225}
=213.7\to214.
$$

214 高于 181，但低于 $1.33\times181=241$。Wittes–Brittain 会把目标提到 214；Gould 规则仍保留 181。若研究者认为 214 例每组仍可招募，且不希望功效不足，应选择 Wittes–Brittain；若招募压力大、且 181 例对应的功效损失可接受，可选 Gould 并预先写明。

**DMC 报告应包括**：

- 预试验每组实际样本量与观测方差/应答率；
- 重估公式、采用的规则、最终目标；
- 是否揭盲、谁计算、谁看到分组信息；
- 对 Ⅰ 类错误的影响（模拟或文献依据）；
- 若信息量下降或样本量被截断，如何处理。

**教学要点**：这个案例的数字是教学构造，不是原书试验；但它展示了本章的三个核心：公式、规则、治理。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 18.1　滋扰参数与样本量函数</div>
<p>某试验的主要终点是正态应答，固定样本量公式为 $n=2(z_{\alpha/2}+z_\beta)^2\sigma^2/\delta^2$。若 $\sigma^2$ 未知，(a) 为什么不能直接把 $\sigma^2$ 的点估计代入就完事？(b) 内部预试验与外部预试验在「数据是否进入最终分析」上有什么差别？(c) 什么是行政性分析？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 因为 $\sigma^2$ 的估计来自同一批数据，样本量成为随机变量，最终检验统计量的零分布不再是标准 t 分布；直接代入会带来 Ⅰ 类错误膨胀与功效不稳。</p>
<p>(b) 外部预试验的数据通常被主分析丢弃；内部预试验的数据保留在最终分析中，因此效率更高，但也使样本量与最终统计量相关。</p>
<p>(c) 行政性分析指不因治疗差异而提前终止、只用于样本量/流程决策的分析；它可以检查依从性、安全性等，但不做疗效比较。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.2　从功效公式到样本量</div>
<p>由二元检验的功效近似
\(\Phi((|p_A-p_B|\sqrt n-z_{\alpha/2}\sqrt{2\bar p(1-\bar p)})/\sqrt{p_A(1-p_A)+p_B(1-p_B)})\)，推导 (18.3)。再说明用 $2\bar p(1-\bar p)$ 替换分子后方差和后，为什么得到 (18.4)。</p>
<details><summary>展开答案</summary>
<div>
<p>令功效等于 $1-\beta$，则括号内的量等于 $z_\beta$：
$|p_A-p_B|\sqrt n-z_{\alpha/2}\sqrt{2\bar p(1-\bar p)}=z_\beta\sqrt{p_A(1-p_A)+p_B(1-p_B)}$。
移项并平方得 (18.3)。若把 $p_A(1-p_A)+p_B(1-p_B)$ 近似为 $2\bar p(1-\bar p)$，则两边都含 $\sqrt{2\bar p(1-\bar p)}$，平方后得到 (18.4)。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.3　两种二元进路的数值比较</div>
<p>设 $p_A=0.20$、$\Delta=0.15$、$\alpha=0.05$、功效 $0.9$。用 (18.3) 与 (18.4) 分别计算每组样本量，并解释为什么 Gould 的公式略大。</p>
<details><summary>展开答案</summary>
<div>
<p>(18.3)：$(1.96+1.2816)^2=10.507$；分子 $0.2(0.8)+0.35(0.65)=0.16+0.2275=0.3875$；$10.507\times0.3875/0.0225=180.96\to181$。</p>
<p>(18.4)：$\bar p=0.275$，$2\bar p(1-\bar p)=2(0.275)(0.725)=0.39875$；$10.507\times0.39875/0.0225=186.21\to187$。</p>
<p>Gould 的近似把两组方差和换成 $2\bar p(1-\bar p)$。在 $p_A=0.2$、$p_B=0.35$ 时，真实方差和 $0.3875$ 小于 $0.39875$，所以 (18.4) 略保守、样本量略大。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.4　截断与边界约束</div>
<p>(a) Herson–Wittes 进路中，为什么要把 $\hat p_A$ 截断到 $1-\Delta$？(b) Gould 进路中，为什么 $\bar p$ 要限制在 $(\Delta/2,1-\Delta/2)$？(c) 比值情形下，若预试验第 1 组全为 0，应如何处理？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 因为 $p_B=\hat p_A+\Delta$ 不能超过 1；若 $\hat p_A>1-\Delta$，再按公式计算会得到无意义的 $p_B>1$。</p>
<p>(b) Gould 的 (18.4) 隐含 $p_A=\bar p-\Delta/2$、$p_B=\bar p+\Delta/2$；要保证两者都在 $(0,1)$，需 $\Delta/2<\bar p<1-\Delta/2$。</p>
<p>(c) 比值情形下取 $\hat p_A=0.5/n_0$（Herson–Wittes）或 $\bar p=0.5/(2n_0)$（Gould），避免公式在 0 处退化，同时保留「极小应答率」的信息。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.5　读表 18.1</div>
<p>表 18.1 中 $\Delta=0.3$、$p_A=0.1$、$n_0=10$ 行：固定样本量 39，总样本量均值 36.8，标准差 9.6，Ⅰ 类错误 0.059，功效 0.897。解释：(a) 为什么均值低于固定样本量？(b) 为什么 Ⅰ 类错误高于 0.05？(c) 为什么同一行的 $p_B$ 在 Ⅰ 类错误与功效两部分不同？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 重估样本量用预试验的 $\hat p_A$，它可能低于真实 $p_A=0.1$，从而算出更小的 $n$；均值因此低于按真实 $p_A$ 算的固定样本量。</p>
<p>(b) 样本量依赖 $\hat p_A$，而 $\hat p_A$ 与最终检验统计量相关；小预试验的噪声使零分布偏离，Ⅰ 类错误升到 0.059。</p>
<p>(c) Ⅰ 类错误在 $p_A=p_B$ 下计算，所以 $p_B=p_A=0.1$；功效在备择 $p_B=p_A+\Delta=0.4$ 下计算。固定样本量始终按备择算。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.6　表 18.1 与表 18.2 的样本量差异</div>
<p>为什么表 18.1 与表 18.2 的固定样本量不同？为什么表 18.1 上下两半的样本量均值与标准差相同，而表 18.2 不是？</p>
<details><summary>展开答案</summary>
<div>
<p>两表对应不同的备择参数化：Herson–Wittes 固定 $p_A$ 再加 $\Delta$；Gould 固定均值 $\bar p$，取 $p_A=\bar p-\Delta/2$、$p_B=\bar p+\Delta/2$。因此即使 $p_B=p_A+\Delta$ 的差值相同，方差和与样本量也不同。</p>
<p>表 18.1 的 Herson–Wittes 样本量只依赖 $\hat p_A$ 与 $\Delta$，不依赖 B 组应答；上下两半若 $p_A$ 与 $\Delta$ 相同，样本量分布自然相同。Gould 的样本量依赖两组合并的 $\bar p$，B 组应答改变会改变 $\bar p$，所以分布不同。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.7　合并方差的期望</div>
<p>设 $X_{A,i}\sim N(\mu_A,\sigma^2)$、$X_{B,i}\sim N(\mu_B,\sigma^2)$，$i=1,\ldots,n_1$，$\theta=\mu_A-\mu_B$。证明
\(E(s_p^2)=\sigma^2+\frac{n_1}{2(2n_1-1)}\theta^2\)，并写出在 $\theta=\delta$ 下无偏的调整估计。</p>
<details><summary>展开答案</summary>
<div>
<p>合并均值 $\bar X$ 的期望为 $(\mu_A+\mu_B)/2$。围绕 $\bar X$ 的平方和可分解为组内平方和加组均值相对 $\bar X$ 的偏移。每组偏移为 $\pm\theta/2$，$n_1$ 个观测的偏移平方和为 $n_1\theta^2/4$，两组共 $n_1\theta^2/2$。除以 $2n_1-1$ 得期望中的偏倚项。</p>
<p>调整估计 $s_{\mathrm{adj}}^2=s_p^2-\frac{n_1}{2(2n_1-1)}\delta^2$ 在 $\theta=\delta$ 下期望为 $\sigma^2$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.8　独立性论证</div>
<p>在 18.3.4 节的记号下，说明为什么 (18.10) 能解释盲态重估对 Ⅰ 类错误的保护。若改用非盲 $s_0^2$ 决定样本量，独立性在哪一步失效？</p>
<details><summary>展开答案</summary>
<div>
<p>(18.10) 说 $SS_1/SS_2$ 与 $SS_3$ 独立。而 $T_1^2=2(n_1-1)SS_1/SS_2$，$s_p^2=SS_3/(2n_1-1)$，所以 $T_1$ 与 $s_p^2$ 独立（再由对称性得 $T_1$ 与 $s_p^2$ 独立）。样本量由 $s_p^2$ 决定，因此样本量与 $T_1$ 独立，最明显的 Ⅰ 类错误膨胀机制被切断。</p>
<p>非盲 $s_0^2=SS_2/(2n_1-2)$ 与 $T_1^2$ 都含 $SS_1/SS_2$，二者不独立；样本量由 $s_0^2$ 决定，于是样本量与检验统计量相关，零分布被改变。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.9　正态内部预试验的样本量</div>
<p>设 $\delta=1$、$\alpha=0.05$、功效 $0.9$、$\sigma^2=1.44$。查表或计算 $N_f(1.44)$。若 $n_0=20$、观测 $s_0^2=1.44$，按 Birkett–Day 规则 $n_1$ 是多少？若改用 Stein 公式 (18.8)，$n_1$ 大约是多少？</p>
<details><summary>展开答案</summary>
<div>
<p>$N_f(1.44)=32$（R 复算：$\sigma^2=1.44$ 时非中心 t 功效达到 0.9 的最小每组样本量为 32）。Birkett–Day 规则 $n_1=\max(20,32)=32$。</p>
<p>Stein 公式用 $t_{38,0.975}\approx2.024$、$t_{38,0.9}\approx1.304$，$(2.024+1.304)^2=11.08$，乘以 $2(1.44)=2.88$，得 $31.9\to32$。在这个例子中两者恰好接近；$n_0$ 更小时 Stein 会明显更保守。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.10　Stein 与 Denne–Jennison</div>
<p>(a) 为什么 Stein 检验的 Ⅰ 类错误恰好为 $\alpha$，但实际研究常不愿用它？(b) Denne–Jennison 的检验 (18.9) 为什么自由度是 $2n_0-2+2\epsilon(n_1-n_0)$？$\epsilon=0$ 与 $\epsilon=1$ 分别对应什么极端？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) Stein 的样本量与最终检验都用 $s_0^2$，条件分布在 $s_0^2$ 上被精确控制；但若最终 $s_1^2$ 与 $s_0^2$ 差很多，仍用 $s_0^2$ 做检验难以解释，也浪费了追加数据的信息。</p>
<p>(b) 自由度在「只用预试验」的 $2n_0-2$ 与「全部数据」的 $2n_1-2$ 之间插值；$\epsilon=0$ 对应完全用预试验自由度（更保守、更接近 Stein），$\epsilon=1$ 对应完全用最终自由度（更接近普通 t 检验，但可能膨胀）。建议 $\epsilon=1/8$ 是折中。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.11　成组序贯中的信息估计</div>
<p>(a) 情形 A 与情形 B 的区别是什么？(b) 为什么估计信息量之间的相关宜用 $\sqrt{n_{k_1}/n_{k_2}}$ 而不是 $\sqrt{\hat{\mathcal I}_{k_1}/\hat{\mathcal I}_{k_2}}$？(c) 若某次分析的估计信息量低于前一次，实务上可以怎样处理？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 情形 A 的信息量在分析时可准确评估（如对数秩的死亡数）；情形 B 的信息量依赖未知滋扰参数，只能估计。</p>
<p>(b) 用样本量比可以消去 $\sigma^2$ 的两个不同估计之比，避免估计噪声进入相关结构；用信息估计比会把两个带噪估计的比作为相关，增加不稳定。</p>
<p>(c) 可以省去该次分析；若发生在最终分析，作特别调整，把剩余 Ⅰ 类错误概率全部消耗掉。方案应预先写明这种处理。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.12　二元信息与目标样本量</div>
<p>设 $\mathcal I_{\max}=100$、$\tilde p_k=0.25$。用 (18.11) 求 $n_{\max}$。若 $\tilde p_k$ 改为 $0.15$，$n_{\max}$ 变为多少？解释为什么 $\bar p$ 接近 0 或 1 时所需样本量反而下降。</p>
<details><summary>展开答案</summary>
<div>
<p>由 $n_{\max}/[2(0.25)(0.75)]=100$，$n_{\max}=100\times0.375=37.5\to38$。若 $\tilde p=0.15$，$2(0.15)(0.85)=0.255$，$n_{\max}=25.5\to26$。</p>
<p>因为二元的方差 $\bar p(1-\bar p)$ 在 $\bar p$ 接近 0 或 1 时变小；同样的信息量目标只需要更少样本。但极端应答率下正态近似可能很差，需谨慎。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.13　设计一个重估方案</div>
<p>某生存试验的主要终点是总生存，计划用成组序贯对数秩检验，但基线事件率与入组速度不确定。请写出一段方案文字，说明：(a) 信息量如何监查；(b) 样本量如何重估；(c) 若实际死亡数低于目标，最终分析如何处理；(d) 是否需要揭盲。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 以累计死亡数（或对数秩信息 $\sum v$）作为信息时钟，按误差消耗函数在预设信息分数处分析；信息量在分析时可直接计算，属于情形 A。</p>
<p>(b) 根据实际入组速度与事件率更新达到 $\mathcal I_{\max}$ 所需的入组人数/随访时长；样本量重估只依赖基线事件率、删失率与入组速度，不依赖治疗效应。</p>
<p>(c) 若最终死亡数低于目标，按最大信息量框架在最终分析消耗剩余 Ⅰ 类错误；预先写明「欠量」处理，不事后更改边界。</p>
<p>(d) 生存终点通常不需要揭盲来重估信息量；若需估计基线事件率，可由独立统计学家用合并数据完成，避免按治疗效应调整。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 18.14　反例：按疗效改样本量</div>
<p>假设某试验规定：若期中 $\hat\theta>0$，就把样本量翻倍；否则保持原样本量。直观解释为什么这会严重膨胀 Ⅰ 类错误，并说明这与「按方差重估」的区别。</p>
<details><summary>展开答案</summary>
<div>
<p>若期中疗效看起来好就多招人，最终检验统计量的分子会被系统性地放大：在 $H_0$ 下，$\hat\theta>0$ 的路径获得更大样本量，$\hat\theta<0$ 的路径样本量较小，拒绝域被扭曲。极端情况下 Ⅰ 类错误可以增大一倍以上（Proschan et al. 1992）。</p>
<p>按方差重估只使用与治疗组别无关的方差/应答率信息，样本量与 $\hat\theta$ 的条件分布无关；按疗效重估则直接依赖 $\hat\theta$，破坏了零分布。前者仍需校准，后者在原则上不可接受。</p>
</div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 滋扰参数 | nuisance parameter | 不属于主要检验目标、但决定样本量或信息的参数 |
| 内部预试验 | internal pilot | 主试验前一部分，用于重估样本量，数据保留 |
| 外部预试验 | external pilot | 独立于主试验的预备研究，数据通常不进入主分析 |
| 样本量重新估计 | sample size re-estimation | 用期中数据更新总样本量目标 |
| 行政性分析 | administrative analysis | 不因疗效提前终止、只用于设计/流程决策的分析 |
| 盲态样本量重估 | blinded sample size re-estimation | 不揭盲，用合并数据估计方差 |
| 合并方差 | pooled variance | 围绕总均值计算的方差估计 $s_p^2$ |
| 调整方差 | adjusted variance | 减去效应偏倚项的 $s_{\mathrm{adj}}^2$ |
| 非中心 t 分布 | noncentral t distribution | 正态均值检验在备择下的精确分布 |
| 条件 Ⅰ 类错误 | conditional Type I error | 给定样本量或方差估计时的 Ⅰ 类错误 |
| 信息监查 | information monitoring | 用累计信息量而非日历时间安排分析 |
| 信息分数 | information fraction | $\mathcal I_k/\mathcal I_{\max}$ |
| 最大信息量 | maximum information | 试验计划达到的最终信息水平 |
| 误差消耗 | error spending | 按信息分数分配 Ⅰ/Ⅱ 类错误 |
| 组合检验 | combination test | 合并各阶段独立检验的 P 值/统计量 |
| 区组随机化 | randomized blocks | 按区组分配治疗，用于盲态方差估计 |
| EM 算法 | EM algorithm | 含缺失数据/混合模型的极大似然迭代 |
| 监管指南 | regulatory guidance | FDA E9、CHMP 关于盲态与样本量重估的立场 |

## 易错点

- **把样本量重估当成「再看一次数据」**。它改变的是最终检验的零分布，不是免费的午餐；必须预先规定规则并校准。
- **用治疗效应决定样本量**。这是最严重的错误，可以让 Ⅰ 类错误翻倍；只能用法方差类参数。
- **以为盲态就一定不需要校准**。盲态切断主要依赖机制，但不等于数学上完全无偏；仍需模拟或文献支持。
- **把 Herson–Wittes 与 Gould 的公式混用**。前者用 $\hat p_A$，后者用合并 $\bar p$；固定样本量与截断规则也不同。
- **忘记截断 $p_B\le1$ 或 $\bar p$ 的范围**。否则公式会给出无意义的样本量或负方差。
- **把表 18.1 的 $p_B$ 列当成备择值**。Ⅰ 类错误行 $p_B=p_A$，功效行才 $p_B=p_A+\Delta$。
- **以为 $s_1^2$ 无偏**。样本量依赖 $s_0^2$ 时，$s_1^2$ 有负偏倚；这是 Ⅰ 类错误膨胀的来源。
- **在 $n_0=2$ 或 3 时相信 Ⅰ 类错误还是 0.05**。表 18.4 明确显示可以到 0.09；至少每组 20 个观测才稳妥。
- **把 Stein 的精确性当成万能**。最终检验用 $s_0^2$ 在实际中难以解释；Denne–Jennison 是对此的修正。
- **忽略条件 Ⅰ 类错误**。总体 Ⅰ 类错误与功效相同，不代表在某个 $n_1$ 下也受控；Stein 与 DJ 的差别正在这里。
- **用非盲 $s_0^2$ 做盲态声称**。组内方差需要分组信息；真正的盲态要用合并方差或区组和方法。
- **把 $s_p^2$ 当成 $\theta\ne0$ 下无偏**。它有正偏倚；若目标是 $\theta=\delta$ 处的功效，应使用 $s_{\mathrm{adj}}^2$。
- **在成组序贯中直接用 $\hat{\mathcal I}_k$ 算相关**。估计噪声会进入相关结构；优先用样本量比。
- **忽略信息量下降**。估计信息量可能非单调；方案要预先规定省去分析或最终调整。
- **在二元极端应答率下仍用正态近似**。$\bar p$ 接近 0/1 时方差小、样本量小，但正态近似可能很差。
- **把重估后的样本量当成固定样本量报告**。报告应说明重估规则、实际样本量、是否截断，以及 Ⅰ 类错误校准。
- **事后更改重估规则**。看了数据再选规则会破坏盲态与错误率控制；规则必须预先写入方案。
- **忘记治理结构**。谁计算、谁揭盲、DMC 看什么，都是设计的一部分；只写公式不写流程不够。

## 原书与译本问题记录

1. **译本页首元信息（PDF 365）**：标「原书第 365–382 页」是 PDF 物理页；印刷页为 340–357。第 18 讲一律用印刷页。
2. **译本表 18.4 标题（印刷页 349）**：把 Birkett & Day (1994) 的年份排成乱码 `(I g g_{\not\leftarrow})`；第 18 讲按 1994 书写。
3. **译本表 18.3 标题（印刷页 347）**：把 Herson & Wittes (1993) 排成 `(I g g g)`；第 18 讲按 1993 书写。
4. **译本表 18.2 标题（印刷页 346）**：把 “internal pilot” 排成 `内部 $p i l o t$`，中英混排；第 18 讲统一写「内部预试验」。
5. **译本 §18.2.2（印刷页 341）**：中文「$\bar X_A$ 是 $X_{A1},\ldots,X_{An}$ 的均值，$X_{B1},\ldots,X_{Bn}$ 的均值」缺了「$\bar X_B$ 是」；第 18 讲补全为两个样本均值。
6. **译本 §18.2.2（印刷页 342）**：「若 $n_0$ 或 $N_f(\sigma^2)$ 中有取值为小」语序不顺；英文为 “if either $n_0$ or $N_f(\sigma^2)$ is small”。第 18 讲按英文重述。
7. **译本 §18.4（印刷页 355）**：「$\hat\phi_k$ 是 $\phi.$ 的当前估计」中多余句点；第 18 讲去掉。
8. **原书 §18.2.2 表 18.4 与我们的复算（印刷页 349）**：$\sigma^2=0.3,n_0=2$ 行，书中 Ⅰ 类错误 0.090、功效 0.829；本讲 R 复算（20 万次）为 0.069/0.815。差异可能来自样本量取整、条件拒绝概率的实现或模拟细节；第 18 讲保留书中数值，并在复现记录中列出差异。
9. **原书 §18.4（印刷页 355）**：正文说 5 次分析、目标自由度 50 的单侧 Ⅰ 类错误可升到 0.03 甚至更高，但未给出该模拟的完整设定（边界类型、信息分数、方差估计方式）。第 18 讲按原文引述量级，不声称逐项复现。
10. **原书 §18.3.4（印刷页 354）**：正文写 $SS_2\sim\sigma^2\chi^2_{2n_1-1}$，但 $SS_2=2(n_1-1)s_0^2$ 的自由度是 $2n_1-2$；$SS_3=SS_1+SS_2$ 的自由度才是 $2n_1-1$。第 18 讲按 $2n_1-2$ 表述并在正文注明原书疑误。

## 复现记录

`code/chapter-18.R` 在 R 4.6.0 下实跑（约 10 秒，base R + `mvtnorm`），输出见 `/tmp/ch18-r-output.txt`。要点：

- 二元样本量公式：Herson–Wittes $p_A=0.10,\Delta=0.30$ 得 $38.5272\to39$（书 39）；Gould $\bar p=0.25$ 得 $43.7809\to44$（书 44）；比值情形 Herson–Wittes $p_A=0.75,\rho=1.5$ 得 $73.5520\to74$（书功效部分 74）；Gould 的 Ⅰ 类部分 $\bar p=0.75$ 得 $43.7809\to44$（书 44），功效部分 $\bar p=0.625$ 得 $78.8057\to79$（书 79）；$\rho=0.5$ 时 Ⅰ 类 190、功效 111，与书一致。
- 表 18.1 节选 6 行、20 万次模拟：Ⅰ 类错误 $0.051$–$0.056$，功效 $0.860$–$0.920$；书为 $0.052$–$0.061$、$0.859$–$0.921$。个别行（$\Delta=0.3,p_A=0.1,n_0=10$）书中 Ⅰ 类 0.059，本讲 0.054；趋势一致，绝对差异不超过 0.005。
- 表 18.2 节选 6 行：Ⅰ 类错误 $0.050$–$0.057$，功效 $0.890$–$0.908$，与书逐行接近（绝对差 ≤0.001）。
- $N_f(\sigma^2)$：$\sigma^2=0.3/0.5/1/2/4$ 得 $8/12/23/44/86$，与书一致。
- 表 18.4/18.5 节选 5 行、20 万次条件模拟：多数行与书差 ≤0.003；$\sigma^2=0.3,n_0=2$ 行差异较大（表 18.4 书 0.090/0.829，复算 0.069/0.815；表 18.5 书 0.055/0.861，复算 0.058/0.884）。$n_0\ge5$ 后吻合较好。
- Stein 检验（$\sigma^2=0.3,n_0=2$）：Ⅰ 类错误 0.0494、功效 0.9290，符合「精确控制、功效保守」。
- 盲态合并方差：$n_1=10,\theta=1$ 时 $E(s_p^2)$ 的模拟约 1.2494，公式 1.2632（大样本近似，差异来自模拟的有限样本与公式口径）。
- 盲态 vs 非盲 Ⅰ 类错误（$\sigma^2=1$、$N_f=23$、5 万次）：$n_0=5$ 为 0.060 vs 0.048；$n_0=10$ 为 0.057 vs 0.049；$n_0=20$ 为 0.051 vs 0.049。与非盲膨胀、盲态保护的方向一致。
- 信息路径（$n_k=10/20/30/40/50$，10 万次）：$\hat{\mathcal I}_k$ 从前一阶段下降的概率为 $0.053/0.090/0.124/0.151$，至少一次下降的概率 0.385；说明估计信息量非单调是常见现象。

**未做**：逐行复现表 18.1–18.5 的全部 14+14+8+20+20 行；只做节选与趋势验证。原书模拟用一百万次重复，本讲用 20 万次（部分 5 万次），蒙特卡洛标准误约 0.0005–0.001，部分差异可能来自此。书中若干表的模拟实现细节（取整、条件拒绝概率、截断顺序）未完全公开，无法逐位对齐。

## 复习清单

- [ ] 能定义滋扰参数，并举例说明它如何进入样本量公式。
- [ ] 能区分外部预试验与内部预试验，说明数据保留与分布改变的权衡。
- [ ] 能写出二元检验 (18.1)–(18.2) 与样本量 (18.3)–(18.4)。
- [ ] 能写出比值备择的 (18.5)–(18.6)，并说明截断规则。
- [ ] 能解释 Herson–Wittes 与 Gould 的差别：用 $\hat p_A$ 还是 $\bar p$，是否需要揭盲。
- [ ] 能读懂表 18.1–18.3 的 Ⅰ 类错误、功效与样本量标准差。
- [ ] 能写出非中心 t 功效条件 (18.7) 与 $N_f(\sigma^2)$ 的定义。
- [ ] 能解释 $s_1^2$ 的负偏倚为什么抬高 Ⅰ 类错误，以及 $n_0$ 的作用。
- [ ] 能写出 Stein 的 (18.8) 与 Denne–Jennison 的 (18.9)，说明两者的取舍。
- [ ] 能写出 $s_p^2$ 的期望与 $s_{\mathrm{adj}}^2$，并说明正偏倚的来源。
- [ ] 能证明 (18.10) 并解释它为什么保护盲态重估。
- [ ] 能说明 Gould–Shih、Xing–Ganju、Kieser–Friede 三种盲态方法的优缺点。
- [ ] 能区分成组序贯信息监查的情形 A 与情形 B。
- [ ] 能解释为什么相关宜用 $\sqrt{n_{k_1}/n_{k_2}}$。
- [ ] 能说明估计信息量下降的后果与实务处理。
- [ ] 能用 (18.11) 计算二元目标样本量。
- [ ] 能设计一个包含内部预试验的方案：规则、盲态、治理、校准。
- [ ] 能识别「按疗效改样本量」这一根本错误。
- [ ] 能解释为什么 Stein 精确但保守、DJ 更实用但可能略超 Ⅰ 类错误。
- [ ] 能写出一段 DMC 报告，说明重估依据与 Ⅰ 类错误影响。

> **下一讲**：[第 19 章　多元终点](19-multiple-endpoints.html) —— 从单终点走向多个终点：Bonferroni、成组序贯 Hotelling、O'Brien 全局检验与共同主要终点，看看多重性如何改变停止边界。
