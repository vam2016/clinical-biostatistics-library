# 第 8 章　药物联合试验

## 学习目标

读完这一讲，你应该能够：

1. 解释为什么二维剂量对空间中的 $\pi_E$ 与 $\pi_T$ **不形成全序**：$(2,3)$ 比 $(2,2)$ 毒性大，但 $(2,3)$ 与 $(3,2)$ 之间没有天然的大小关系。
2. 写出 copula 型毒性模型 (8.1)，说明 $\alpha,\beta,\gamma$ 的作用、两个自然边界条件，以及单药时为什么退化为 CRM 型模型。
3. 复述阶段 I 的升/降/停留规则，理解 $c_e,c_d,p_T$ 三个概率截点，以及“可接受剂量集 $\mathcal A$”与“目标剂量对”的区别。
4. 写出阶段 II 的贝叶斯层次疗效模型 (8.2)，并解释为什么按后验均值成比例的 AR 会忽略不确定性。
5. 说明 FRAR 的两个具体缺陷（参照固定、弱组有分配下限），并写出 MRAR 的逐个分配算法与权重公式。
6. 解释 MRAR 定理 8.1.1 的直观含义：渐近地把患者分配给疗效最好的组。
7. 写出疗效缺失指示 $\epsilon$ 与似然 (8.3)，说明为什么严重毒性会让 $Y_E$ 不可评价。
8. 写出 GCR 的条件概率 (8.4)、边际概率公式与等价比值形式；说明它为什么不需要对截距施加次序约束。
9. 写出 AO 链接 (8.5) 与 GAO 模型 (8.6)，理解 $\lambda=1$ 的 logit 特例与 $\gamma$ 的交互作用。
10. 写出 Gaussian copula (8.9)、联合 pdf (8.10)，并说明三水平有序结局的 $F_k$ 如何由 $\xi_k(1),\xi_k(2)$ 得到。
11. 解释 PDS 公式为什么让端点不变、只移动中间剂量；说明 $\lambda<1$ 与 $\lambda>1$ 的方向。
12. 读懂 Table 8.1、8.2、8.5、8.8、8.9：哪些是原书报告值，哪些不能由表内数字复算，哪些是目测重画。

## 先修检查

- **第 4 讲（EffTox）**：边际概率、可接受性、权衡等值线。本章的二元设计把“一个剂量”换成“一个剂量对”，但“安全 + 有效”的决策骨架相同。
- **第 6 讲（效用）**：如何把 $(Y_E,Y_T)$ 映射成效用、后验均值效用、可接受性门控。本章的有序结局设计直接使用这些概念。
- **第 3 讲（先验）**：信息性先验、ESS、矩匹配、最小二乘/伪抽样构造先验均值。本章 Table 8.3/8.4 的先验与效用都来自专家提炼。
- **概率论**：copula、二元正态、probit/logit/cloglog、条件概率与边际概率。若对“copula 只刻画关联、不改变边际”不熟，先复习第 6 讲的 Gaussian copula 小节。
- **记号**：本章 $(j,l)$ 表示 A 药第 $j$ 个剂量与 B 药第 $l$ 个剂量的组合；$(d_{1,j},d_{2,l})$ 是同一对象的展开写法。

若上述某条不熟，先回到对应讲次；本章会在用到时给出必要补充，不另开一章。

---

## 8.0 本章地图：从“一条剂量轴”到“一张剂量对网格”

单药试验的剂量是一个**全序**：$d_1<\cdots<d_J$。只要假定 $\pi_T(d)$ 与 $\pi_E(d)$ 随 $d$ 递增，就可以沿一条轴向上或向下走。两药联合把剂量变成网格 $(d_{1,j},d_{2,l})$：毒性大致随两个坐标都增加，但网格上的点并不都被同一条曲线穿过。例如 $(2,3)$ 比 $(2,2)$ 更毒，可是 $(2,3)$ 与 $(3,2)$ 的毒性、疗效都可能有各自的高低——这就是“**二维偏序**”，也是本章所有困难的来源。

本章有两条技术路线，正好对应两种结局尺度：

| 节 | 结局 | 决策目标 | 主要工具 |
|---|---|---|---|
| 8.1（印刷 149–159） | 二元 $(Y_E,Y_T)$ | 在安全约束下选疗效最高的剂量对 | copula 型毒性模型、阶段 I 规则、层次疗效模型、FRAR/MRAR |
| 8.2（印刷 159–178） | 有序 $Y_E,Y_T$ | 选后验均值效用最高的剂量对 | GCR、GAO、Gaussian copula、PDS、FGM copula |

两条路线都遵循同一个决策环：

$$
\text{当前数据 }\mathcal D_n
\;\to\;
\text{后验概率/效用}
\;\to\;
\text{可接受剂量对 }\mathcal A_n
\;\to\;
\text{下一队列剂量对}
\;\to\;
\text{模拟评估 }R_{\text{select}},R_{\text{treat}}.
$$

读本章时固定问五个问题：**模型怎样处理二维交互？先验从哪里来？可接受性/效用怎么定义？下一队列怎么选？模拟报告了哪些运行特性、哪些没有报告？**

---

## 8.1 双变量二元结局

### 8.1.1 二维剂量对、概率等值线与“可取度”

设 A 药有 $J$ 个剂量 $d_{1,1}<\cdots<d_{1,J}$，B 药有 $L$ 个剂量 $d_{2,1}<\cdots<d_{2,L}$。对剂量对 $d=(d_{1,j},d_{2,l})$，记

$$
\pi_k(d_{1,j},d_{2,l})=\Pr(Y_k=1\mid d_{1,j},d_{2,l}),\qquad k=E,T.
$$

试验目标是找**疗效最高、同时毒性低于上限 $\overline\pi_T$** 的剂量对。问题在于“最高”不一定唯一，“安全”也不一定形成一条单调边界。

**概率等值线**：把 $\pi_k(d_{1,j},d_{2,l})$ 看成矩形剂量域上的一张曲面，集合

$$
\{(d_{1,j},d_{2,l}):\pi_k(d_{1,j},d_{2,l})=p\}
$$

称为结局 $k$ 的概率等值线。同一条毒性等值线上的剂量对毒性相同，但疗效可能不同，因此可取度不同。这就是为什么“只按毒性找 MTD”的 Ⅰ 期方法不能直接搬到联合试验：**在二维空间里，安全边界是一条曲线，而不是一个点。**

考虑 $(2,3)$ 与 $(3,2)$：A 药多一点还是 B 药多一点，毒性与疗效都可能不同；没有天然的大小关系。Wages and Conaway (2014) 后来用二维偏序专门处理这个问题；本章的二元设计则用模型 + 序贯规则绕开全序假设。

### 8.1.2 单药信息与 copula 型毒性模型

多数联合试验要求两药先各自做过单药研究。设 $x_{1,j}$ 为 A 药单药剂量 $d_{1,j}$ 的毒性概率估计，$x_{2,l}$ 为 B 药单药剂量 $d_{2,l}$ 的毒性概率估计。它们可视为标准化剂量或“有效剂量”。联合试验中每药的最大剂量通常不超过单药 MTD，因此 $x_{1,J},x_{2,L}$ 是各自的上界。

联合毒性用 **copula 型回归模型**（Yin and Yuan, 2009a）：

$$
\pi_T(d_{1,j},d_{2,l})
=
1-\left\{(1-x_{1,j}^{\alpha})^{-\gamma}
+(1-x_{2,l}^{\beta})^{-\gamma}-1\right\}^{-1/\gamma},
\tag{8.1}
$$

其中 $\alpha,\beta,\gamma>0$。三个参数的含义：

- $\alpha$ 控制 A 药单药毒性随 $x_{1,j}$ 的弯曲程度；
- $\beta$ 控制 B 药单药毒性随 $x_{2,l}$ 的弯曲程度；
- $\gamma$ 控制两药联合的**交互**：$\gamma$ 越大，联合毒性相对两个边际的“叠加”越强。

模型满足两个自然边界条件：

1. 若两药在该剂量处的毒性概率都为 0，则联合毒性为 0；
2. 若任一药的毒性概率为 1，则联合毒性为 1。

另一个重要性质：**若只测试一种药**（例如 $x_{2,l}=0$），模型退化为 CRM 常用的形式。因此它不是凭空造出来的联合模型，而是把单药 CRM 自然推广到二维。

**似然**：设 $n_{jl}$ 例接受 $(d_{1,j},d_{2,l})$ 治疗，$m_{jl}$ 例出现 DLT，则

$$
L(\alpha,\beta,\gamma\mid\mathcal D)
\propto
\prod_{j=1}^{J}\prod_{l=1}^{L}
\pi_T(d_{1,j},d_{2,l})^{m_{jl}}
\{1-\pi_T(d_{1,j},d_{2,l})\}^{n_{jl}-m_{jl}}.
$$

在黑色素瘤案例中，先验取 $\alpha,\beta\sim\mathrm{Ga}(0.5,0.5)$，$\gamma\sim\mathrm{Ga}(0.1,0.1)$。为什么 $\gamma$ 的先验更分散？因为交互项是最不确定的：单药数据能约束 $\alpha,\beta$，但联合后的协同/拮抗只能靠试验数据学习。

### 8.1.3 阶段 I：沿网格升、降或停留

阶段 I 的目标不是找最优，而是找**安全可接受的一组剂量对**，同时收集疗效数据。设 $c_e$ 与 $c_d$ 是固定的概率截点。

1. 首队列在最低剂量对 $(1,1)$ 治疗。
2. 在当前剂量对 $(j,l)$：

   **(i) 升剂量**：若
   $$
   \Pr(\pi_T(d_{1,j},d_{2,l})<\overline\pi_T\mid\mathcal D)>c_e,
   $$
   则从相邻的
   $$
   \{(j+1,l),(j+1,l-1),(j-1,l+1),(j,l+1)\}
   $$
   中，选毒性概率**高于当前**且最接近 $\overline\pi_T$ 的那一个。若当前是 $(J,L)$，停在原地。

   **(ii) 降剂量**：若
   $$
   \Pr(\pi_T(d_{1,j},d_{2,l})<\overline\pi_T\mid\mathcal D)<c_d,
   $$
   则从
   $$
   \{(j-1,l),(j-1,l+1),(j+1,l-1),(j,l-1)\}
   $$
   中，选毒性概率**低于当前**且最接近 $\overline\pi_T$ 的那一个。若当前是 $(1,1)$，终止试验。

   **(iii) 其余情况**：下一队列留在当前剂量对。
3. 重复到阶段 I 的最大样本量 $N_1$。

注意相邻集合的设计：只允许“一格一格”移动，不能从 $(2,2)$ 直接跳到 $(4,2)$ 或 $(4,3)$。这与单药“不跳过未试剂量”的安全规则同源。

阶段 I 结束时，定义**可接受剂量集**

$$
\mathcal A=\left\{d=(d_{1,j},d_{2,l}):
\Pr(\pi_T(d_{1,j},d_{2,l})<\overline\pi_T\mid\mathcal D)>p_T
\right\},
$$

其中 $p_T$ 是固定的概率截点。$c_e,c_d,p_T$ 都应在模拟中校准，不能凭感觉拍脑袋。

### 8.1.4 阶段 II：层次疗效模型与 FRAR 的缺陷

阶段 II 在 $\mathcal A$ 中同时利用疗效与毒性找最优剂量对。设 $\mathcal A$ 含 $S$ 个剂量对，疗效概率为 $(\pi_{E,1},\dots,\pi_{E,S})$。对第 $s$ 个剂量对，$n_s$ 例中 $o_s$ 例有效。为在多个剂量对之间借用信息，采用贝叶斯层次模型：

$$
\begin{aligned}
o_s\mid\pi_{E,s}&\sim\mathrm{Binom}(n_s,\pi_{E,s}),\\
\pi_{E,s}&\sim\mathrm{Beta}(\zeta,\xi),\\
\zeta&\sim\mathrm{Ga}(0.01,0.01),\\
\xi&\sim\mathrm{Ga}(0.01,0.01).
\end{aligned}
\tag{8.2}
$$

$p_s$ 的后验全条件分布是 $\mathrm{Beta}(\zeta+o_s,\xi+n_s-o_s)$，但 $\zeta,\xi$ 的后验没有闭式解，需要 MCMC/数值积分。

**为什么不能直接按后验均值成比例分配？** 假设第 1、2 组的估计应答率是 $\hat\pi_{E,1}=0.50$、$\hat\pi_{E,2}=0.60$。如果直接按 $0.5:0.6$ 分配，等于把“0.60 更好”当成已经确定；但 0.60 的估计可能来自很少的数据，方差很大。**AR 概率必须同时考虑点估计与不确定性。**

**FRAR（固定参照 AR）**：Huang et al. (2007) 取第 1 组为固定参照，令

$$
R_s=\Pr(\pi_{E,s}>\pi_{E,1}\mid\mathcal D),\quad s>1,
\qquad R_1=0.5,
$$

再按 $R_s/\sum R_{s'}$ 分配。它有两个具体问题：

1. **固定参照不足以区分后面的组**。三组例子：$\pi_{E,1}=0.1,\pi_{E,2}=0.4,\pi_{E,3}=0.6$。$R_2$ 与 $R_3$ 都接近 1，因为两者都远高于组 1；即使数据支持组 3 最好，组 2 与组 3 的分配概率仍然接近。
2. **弱组有分配下限**。$R_1=0.5$ 意味着组 1 至少拿到 $0.5/(0.5+R_2+R_3)$；两支试验中，即使 $\pi_{E,1}=0,\pi_{E,2}=1$，组 1 的下限仍是 $1/3$。而且换一个参照组，整个分配比例都会变。

### 8.1.5 MRAR：移动参照与逐个分配

**MRAR（移动参照 AR）** 的核心是：参照不是固定的某组，而是**当前还未分配概率的各组的平均**；每分配掉一个组，就把该组移出比较集合。算法：

1. 令 $\bar{\mathcal S}$ 为已分配概率的组集合，初始为空；$\mathcal S$ 为未分配的组集合，初始 $\{1,\dots,S\}$。
2. 对 $s\in\mathcal S$，计算当前参照
   $$
   \bar\pi_E=\frac{1}{|\mathcal S|}\sum_{s\in\mathcal S}\pi_{E,s},
   $$
   以及
   $$
   R_s=\Pr(\pi_{E,s}>\bar\pi_E\mid\mathcal D).
   $$
   找出 $R_s$ 最小的组 $s^*$。
3. 给组 $s^*$ 分配
   $$
   \omega_{s^*}=
   \frac{R_{s^*}}{\sum_{s\in\mathcal S}R_s}
   \left(1-\sum_{s'\in\bar{\mathcal S}}\omega_{s'}\right),
   $$
   并把 $s^*$ 从 $\mathcal S$ 移入 $\bar{\mathcal S}$。括号里的因子是“剩余未分配概率”；前面的比例是它在剩余组中的份额。
4. 重复 2–3，直到所有组都拿到 $\omega_s$；下一队列以概率 $\omega_s$ 分入第 $s$ 组。

**定理 8.1.1**：在有 $L$ 个治疗的随机化试验中，MRAR 渐近地以极限概率 1 把患者分配到疗效最好的组。

直观解释：最弱的组 $R_s$ 最小，先拿到最小的份额并被移出；剩下两组再比较时，参照变成两者的平均，强组之间的差异会被放大；如此逐个分配，弱组不会因为“固定参照”而保留人为下限。

```html
<div class="viz" data-viz id="viz-08-mrar">
  <div class="viz-head">
    <p class="viz-title">图 8.1（教程重画原书 Figure 8.1）　MRAR 的逐个分配</p>
    <p class="viz-sub">三组疗效后验用正态近似（均值可调、共同 sd）。先对剩余组求平均参照，再按 $R_s=\Pr(\pi_{E,s}>\bar\pi_E)$ 逐个分配概率。数据为教学构造，不是黑色素瘤试验的个体数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:260px">
        <label for="m1-08">第 1 组后验均值：<output id="m1-08-out">0.20</output></label>
        <input type="range" id="m1-08" min="0.05" max="0.80" step="0.01" value="0.20">
      </div>
      <div class="ctl" style="min-width:260px">
        <label for="m2-08">第 2 组后验均值：<output id="m2-08-out">0.42</output></label>
        <input type="range" id="m2-08" min="0.05" max="0.80" step="0.01" value="0.42">
      </div>
      <div class="ctl" style="min-width:260px">
        <label for="m3-08">第 3 组后验均值：<output id="m3-08-out">0.55</output></label>
        <input type="range" id="m3-08" min="0.05" max="0.80" step="0.01" value="0.55">
      </div>
      <div class="ctl" style="min-width:260px">
        <label for="sd-08">共同后验 sd：<output id="sd-08-out">0.12</output></label>
        <input type="range" id="sd-08" min="0.05" max="0.25" step="0.01" value="0.12">
      </div>
    </div>
    <div id="fig-08-mrar" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-08-mrar"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$R_s$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>MRAR 权重 $\omega_s$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-08-mrar");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-08-mrar");
    var ms = [0.20, 0.42, 0.55], sd = 0.12;

    function erf(x) {
      var t = 1 / (1 + 0.3275911 * Math.abs(x));
      var y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
      return x >= 0 ? y : -y;
    }
    function ncdf(x) { return 0.5 * (1 + erf(x / Math.sqrt(2))); }
    function prGreater(m1, m2, s) { return 1 - ncdf((m2 - m1) / s); }

    function compute() {
      var remaining = [0, 1, 2], w = [0, 0, 0], Rs = [0, 0, 0], detail = [];
      var spent = 0;
      while (remaining.length) {
        var ref = 0;
        for (var i = 0; i < remaining.length; i++) ref += ms[remaining[i]];
        ref /= remaining.length;
        var localR = [], sumR = 0;
        for (var j = 0; j < remaining.length; j++) {
          var r = prGreater(ms[remaining[j]], ref, sd);
          localR.push(r); sumR += r; Rs[remaining[j]] = r;
        }
        var arg = 0;
        for (var k = 1; k < localR.length; k++) if (localR[k] < localR[arg]) arg = k;
        var arm = remaining[arg];
        w[arm] = localR[arg] / sumR * (1 - spent);
        spent += w[arm];
        detail.push({ arm: arm + 1, ref: ref, R: localR[arg], w: w[arm] });
        remaining.splice(arg, 1);
      }
      // FRAR: arm 1 fixed reference, R1=.5
      var Rf = [0.5, 0, 0];
      Rf[1] = prGreater(ms[1], ms[0], sd);
      Rf[2] = prGreater(ms[2], ms[0], sd);
      var wf = [0, 0, 0], sRf = Rf[0] + Rf[1] + Rf[2];
      for (var a = 0; a < 3; a++) wf[a] = Rf[a] / sRf;
      return { Rs: Rs, w: w, wf: wf, detail: detail };
    }

    function draw() {
      var r = compute();
      var chart = new Chart(host, {
        height: 340, xDomain: [0, 6], yDomain: [0, 1],
        xTickValues: [0.5, 1.5, 2.5, 3.5, 4.5, 5.5],
        xFormat: function (v) { return ["R1", "R2", "R3", "w1", "w2", "w3"][Math.round(v - 0.5)] || ""; },
        yTicks: 5, yLabel: "概率 / 权重", xLabel: "MRAR 统计量"
      }).setScales([0, 6], [0, 1]).axes();
      var labels = ["R1", "R2", "R3", "w1", "w2", "w3"];
      var cols = ["var(--series-1)", "var(--series-1)", "var(--series-1)", "var(--series-3)", "var(--series-3)", "var(--series-3)"];
      var vals = [r.Rs[0], r.Rs[1], r.Rs[2], r.w[0], r.w[1], r.w[2]];
      for (var i = 0; i < 6; i++) {
        chart.rect(i + 1 - 0.34, 0, 0.68, vals[i], { color: cols[i], opacity: 0.92, radius: 3 });
        chart.text(chart.x(i + 1), chart.y(vals[i]) - 10, vals[i].toFixed(3), { anchor: "middle", size: 11, color: "var(--ink)" });
      }
      var d = r.detail.map(function (x) {
        return "第 " + x.arm + " 轮：参照 " + x.ref.toFixed(3) + "，$R$=" + x.R.toFixed(3) + "，$\\omega$=" + x.w.toFixed(3);
      }).join("；");
      out.innerHTML = "<strong>当前后验：</strong>均值 " + ms.map(function (x) { return x.toFixed(2); }).join(" / ") +
        "，共同 sd " + sd.toFixed(2) + "。<br><strong>逐个分配：</strong>" + d +
        "。<br><strong>MRAR 权重：</strong>(" + r.w.map(function (x) { return x.toFixed(3); }).join(", ") +
        ")，和为 " + r.w.reduce(function (a, b) { return a + b; }, 0).toFixed(3) +
        "。<br><strong>FRAR 权重（固定以第 1 组为参照）：</strong>(" + r.wf.map(function (x) { return x.toFixed(3); }).join(", ") +
        ")。FRAR 给第 1 组一个下限；MRAR 先移走最弱组，再把剩余概率分给强组。" +
        "<br><span class='muted'>这是正态近似下的教学演示，不是原书的实际后验；原书 Figure 8.1 给出 $w_1=0.04,w_2=0.08,w_3=0.88$ 的示意。</span>";
    }

    var ids = ["m1-08", "m2-08", "m3-08", "sd-08"];
    ids.forEach(function (id) {
      var el = document.getElementById(id);
      if (!el) return;
      el.addEventListener("input", function () {
        ms[0] = +document.getElementById("m1-08").value;
        ms[1] = +document.getElementById("m2-08").value;
        ms[2] = +document.getElementById("m3-08").value;
        sd = +document.getElementById("sd-08").value;
        document.getElementById("m1-08-out").textContent = ms[0].toFixed(2);
        document.getElementById("m2-08-out").textContent = ms[1].toFixed(2);
        document.getElementById("m3-08-out").textContent = ms[2].toFixed(2);
        document.getElementById("sd-08-out").textContent = sd.toFixed(2);
        draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**图 8.1 的读法**：先把三个均值设成相近（例如 0.40、0.42、0.44），你会看到 MRAR 权重几乎平均；把第 1 组调低，MRAR 先把它的份额压到很小，再在两组之间比较。FRAR 的三角标记则始终以第 1 组为参照，弱组不会自动退出比较集合。原书 Figure 8.1 的示例权重是 $w_1=0.04,w_2=0.08,w_3=0.88$，说明三组被逐个“花掉”剩余概率。

### 8.1.6 阶段 II 的关闭规则与收紧可接受性

阶段 II 用 MRAR 分配新队列，同时允许剂量对在试验中被关闭或重新开放。给定数据 $\mathcal D$，若

$$
\Pr(\pi_{T,s}<\overline\pi_T\mid\mathcal D)<p_T
\quad\text{（过毒）}
$$

或

$$
\Pr(\pi_{E,s}>\underline\pi_E\mid\mathcal D)<p_E
\quad\text{（无效）},
$$

则剂量 $s$ 被关闭，不再用于治疗。随着数据累积，之前关闭的剂量若更新后显示安全且有效，可以重新开放。最终在达到 $N_2$ 时，选择疗效后验均值最高的剂量对。

如果疗效是迟发的，可以做成组序贯 AR：每组的结局都到齐后更新一次 AR 概率，组内连续入组，组间暂停。更系统的迟发处理在第 5 讲。

**剂量对太多时**，所有“毒性低于上限”的组合都进入 Ⅱ 期可能不现实。可收紧为

$$
\Pr\{\pi_T(d_{1,j},d_{2,l})\in(\overline\pi_T-\delta,\overline\pi_T)\mid\mathcal D\}>p_T,
$$

即只把**接近上限但低于上限**的组合带入 Ⅱ 期。$\delta$ 是预设裕度。

### 8.1.7 黑色素瘤案例：Table 8.1、Table 8.2 与 Figure 8.2

这是 M. D. Anderson 的一项恶性黑色素瘤试验，联合地西他滨（A 药）与重组干扰素衍生物（B 药）。A 药 3 个剂量，B 药 2 个剂量，共 6 个剂量对。主要终点是部分/完全缓解；毒性定义为任何 3/4 级非血液学毒性、4 级血小板减少，或持续 >2 周/伴感染的 4 级中性粒细胞减少。

设计参数：

- $\overline\pi_T=0.33$，$\underline\pi_E=0.2$；
- 最大样本量 80，阶段 I $N_1=20$，阶段 II $N_2=60$；
- 单药毒性先验 $x_1=(0.05,0.10,0.20)$，$x_2=(0.10,0.20)$；
- $\alpha,\beta\sim\mathrm{Ga}(0.5,0.5)$，$\gamma\sim\mathrm{Ga}(0.1,0.1)$；
- 升/降截点 $c_e=0.8$，$c_d=0.45$；可接受界 $p_T=0.45$，$p_E=0.1$；
- 评估 $Y_E,Y_T$ 最多 2 周；入组每月 2 例，因此不必暂停入组。

**Table 8.1** 给出四种情景的选中率与治疗患者数；目标剂量对用粗体标出。

<table>
<caption>Table 8.1（原书）：各剂量组合的选中概率与治疗患者数；目标剂量对为粗体</caption>
<thead>
<tr><th>情景</th><th>B 药剂量</th><th>真实 $P(T)$（A=1/2/3）</th><th>真实 $P(E)$（A=1/2/3）</th><th>目标</th><th>选中率（%）</th><th>患者数</th></tr>
</thead>
<tbody>
<tr><td rowspan="2">1</td><td>2</td><td>.10 / .15 / .45</td><td>.20 / .40 / .60</td><td>–</td><td>1.0 / 25.2 / 18.3</td><td>8.8 / 17.0 / 15.3</td></tr>
<tr><td>1</td><td>.05 / .15 / <strong>.20</strong></td><td>.10 / .30 / <strong>.50</strong></td><td><strong>(3,1)</strong></td><td>0.0 / 10.7 / <strong>42.8</strong></td><td>8.5 / 11.3 / <strong>18.0</strong></td></tr>
<tr><td rowspan="2">2</td><td>2</td><td>.10 / <strong>.20</strong> / .50</td><td>.20 / <strong>.40</strong> / .55</td><td><strong>(2,2)</strong></td><td>4.0 / <strong>44.5</strong> / 2.8</td><td>11.3 / <strong>21.2</strong> / 8.1</td></tr>
<tr><td>1</td><td>.05 / .15 / .40</td><td>.10 / .30 / .50</td><td>–</td><td>0.3 / 24.0 / 19.2</td><td>9.7 / 15.8 / 11.4</td></tr>
<tr><td rowspan="2">3</td><td>2</td><td>.10 / .15 / <strong>.20</strong></td><td>.20 / .30 / <strong>.50</strong></td><td><strong>(3,2)</strong></td><td>1.7 / 7.0 / <strong>67.1</strong></td><td>8.3 / 10.9 / <strong>31.3</strong></td></tr>
<tr><td>1</td><td>.05 / .10 / .15</td><td>.10 / .20 / .40</td><td>–</td><td>0.0 / 1.9 / 19.8</td><td>8.2 / 7.9 / 11.9</td></tr>
<tr><td rowspan="2">4</td><td>2</td><td>.10 / .40 / .60</td><td>.30 / .50 / .60</td><td>–</td><td>16.3 / 25.4 / 0.2</td><td>16.1 / 15.1 / 3.7</td></tr>
<tr><td>1</td><td>.05 / <strong>.20</strong> / .50</td><td>.20 / <strong>.40</strong> / .55</td><td><strong>(2,1)</strong></td><td>3.9 / <strong>46.2</strong> / 3.1</td><td>14.2 / <strong>22.3</strong> / 5.7</td></tr>
</tbody>
</table>

**表内算术检查**：四个情景的选中率之和为 98.0、94.8、97.5、95.1，患者数之和为 78.9、77.5、78.5、77.1——都不是 100/80。原表没有给 None/方案外比例，也没有列早期停止；这些差额不能由表内数字解释（见问题 76）。

```html
<div class="viz" data-viz id="viz-08-t81">
  <div class="viz-head">
    <p class="viz-title">图 8.2（教程重画原书 Table 8.1）　四情景的剂量对网格</p>
    <p class="viz-sub">每个格子显示真实毒性 $\Pr(T)$、真实疗效 $\Pr(E)$、选中率与患者数；粗框为该情景的目标剂量对。数值逐格来自 Table 8.1，不是重新模拟。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:320px">
        <label>情景</label>
        <div style="display:flex;gap:8px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-t81-08="1">情景 1</button>
          <button class="btn" data-t81-08="2">情景 2</button>
          <button class="btn" data-t81-08="3">情景 3</button>
          <button class="btn" data-t81-08="4">情景 4</button>
        </div>
      </div>
    </div>
    <div id="fig-08-t81" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-08-t81"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.22"></span>选中率低</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>选中率高</span>
      <span class="item">粗框 = 原书目标</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-08-t81");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-08-t81");
    var scenario = 1;
    var data = {
      1: { rows: [
          { b: 2, tox: [.10,.15,.45], eff: [.20,.40,.60], sel: [1.0,25.2,18.3], pat: [8.8,17.0,15.3], target: -1 },
          { b: 1, tox: [.05,.15,.20], eff: [.10,.30,.50], sel: [0.0,10.7,42.8], pat: [8.5,11.3,18.0], target: 2 }
        ]},
      2: { rows: [
          { b: 2, tox: [.10,.20,.50], eff: [.20,.40,.55], sel: [4.0,44.5,2.8], pat: [11.3,21.2,8.1], target: 1 },
          { b: 1, tox: [.05,.15,.40], eff: [.10,.30,.50], sel: [.3,24.0,19.2], pat: [9.7,15.8,11.4], target: -1 }
        ]},
      3: { rows: [
          { b: 2, tox: [.10,.15,.20], eff: [.20,.30,.50], sel: [1.7,7.0,67.1], pat: [8.3,10.9,31.3], target: 2 },
          { b: 1, tox: [.05,.10,.15], eff: [.10,.20,.40], sel: [0,1.9,19.8], pat: [8.2,7.9,11.9], target: -1 }
        ]},
      4: { rows: [
          { b: 2, tox: [.10,.40,.60], eff: [.30,.50,.60], sel: [16.3,25.4,.2], pat: [16.1,15.1,3.7], target: -1 },
          { b: 1, tox: [.05,.20,.50], eff: [.20,.40,.55], sel: [3.9,46.2,3.1], pat: [14.2,22.3,5.7], target: 1 }
        ]}
    };
    function color(v) {
      var t = v / 67.1; t = Math.max(0, Math.min(1, t));
      return "color-mix(in srgb, var(--series-1) " + (8 + 58 * t) + "%, transparent)";
    }
    function draw() {
      var d = data[scenario];
      var chart = new Chart(host, {
        height: 390, xDomain: [.5, 3.5], yDomain: [.5, 2.5],
        xTickValues: [1,2,3], yTickValues: [1,2],
        xFormat: function (v) { return "A" + v; },
        yFormat: function (v) { return "B" + v; },
        xLabel: "A 药剂量", yLabel: "B 药剂量"
      }).setScales([.5,3.5],[.5,2.5]).axes();
      d.rows.forEach(function (row) {
        for (var j = 0; j < 3; j++) {
          var x = j + 1, y = row.b;
          chart.rect(x - .44, y - .44, .88, .88, {
            color: color(row.sel[j]), opacity: .93, radius: 3,
            stroke: row.target === j ? "var(--ink)" : "var(--line)",
            strokeWidth: row.target === j ? 4 : 1
          });
          chart.text(chart.x(x), chart.y(y + .30), "T " + row.tox[j].toFixed(2) + " / E " + row.eff[j].toFixed(2),
            { anchor: "middle", size: 9.5, color: "var(--ink-2)" });
          chart.text(chart.x(x), chart.y(y), "选 " + row.sel[j].toFixed(1) + "%",
            { anchor: "middle", size: 15, weight: 700, color: "var(--ink)" });
          chart.text(chart.x(x), chart.y(y - .28), "n " + row.pat[j].toFixed(1),
            { anchor: "middle", size: 10, color: "var(--ink-2)" });
        }
      });
      var rows = d.rows;
      var selSum = rows.map(function (r) { return r.sel.reduce(function (a,b) { return a+b; },0); }).reduce(function(a,b){return a+b;},0);
      var patSum = rows.map(function (r) { return r.pat.reduce(function (a,b) { return a+b; },0); }).reduce(function(a,b){return a+b;},0);
      var target = "无（原表未标）", targetSel = "-";
      rows.forEach(function (r) {
        if (r.target >= 0) {
          target = "(A" + (r.target + 1) + ",B" + r.b + ")";
          targetSel = r.sel[r.target].toFixed(1) + "%";
        }
      });
      out.innerHTML = "<strong>情景 " + scenario + "：</strong>目标 " + target +
        "，目标选中率 " + targetSel + "；选中率合计 " + selSum.toFixed(1) +
        "%，患者数合计 " + patSum.toFixed(1) + "（应为 80）。" +
        "如果行和不是 100/80，说明原表缺少 None/早期停止列，不能用表内数字补齐。" +
        "<br><span class='muted'>本图只重画 Table 8.1 的数值；颜色深浅按选中率，粗框按原书粗体目标。</span>";
    }
    var btns = host.parentNode.parentNode.parentNode.querySelectorAll("[data-t81-08]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        scenario = +b.getAttribute("data-t81-08");
        Array.prototype.forEach.call(btns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**Table 8.2** 给出阶段 I 结束时各剂量对进入可接受集的百分比，以及可接受集平均规模 $\bar S$。原书用方框标出“真实可接受剂量”。

<table>
<caption>Table 8.2（原书）：阶段 I 各剂量对进入可接受集的百分比与平均规模；粗体为原书方框</caption>
<thead>
<tr><th>情景</th><th>% admissible（B=2：A=1/2/3）</th><th>% admissible（B=1：A=1/2/3）</th><th>$\bar S$</th></tr>
</thead>
<tbody>
<tr><td>1</td><td><strong>97.8</strong> / <strong>95.2</strong> / 67.9</td><td><strong>98.1</strong> / <strong>98.0</strong> / 91.9</td><td>5.4</td></tr>
<tr><td>2</td><td><strong>97.9</strong> / <strong>92.2</strong> / 38.2</td><td><strong>98.8</strong> / <strong>98.2</strong> / 72.6</td><td>4.9</td></tr>
<tr><td>3</td><td><strong>99.6</strong> / <strong>99.0</strong> / 91.8</td><td><strong>99.7</strong> / <strong>99.7</strong> / 98.3</td><td>5.9</td></tr>
<tr><td>4</td><td><strong>93.3</strong> / <strong>75.9</strong> / 14.6</td><td><strong>96.5</strong> / <strong>94.9</strong> / 52.1</td><td>4.2</td></tr>
</tbody>
</table>

**一个内部不一致**：正文说情景 1 的真实可接受剂量数是 5，但图中方框看起来只包住 4 个格子（97.8、95.2、98.1、98.0）；第 5 个到底是 91.9 还是别的格子，图没有画清楚。教程照录数字，并把这一处记为问题 78，不替原书补框。

**Figure 8.2** 展示三个可接受剂量对 $(1,1),(2,1),(1,2)$ 在 60 例 Ⅱ 期患者中的 MRAR 概率轨迹。原图没有给逐点数值表；教程按图目测重画示意轨迹，标注“视觉近似”，并保留原书的定性描述：$(2,1)$ 先降后升，$(1,2)$ 先升后降，$(1,1)$ 持续下降。

```html
<div class="viz" data-viz id="viz-08-ar">
  <div class="viz-head">
    <p class="viz-title">图 8.3（教程重画原书 Figure 8.2）　三个可接受剂量对的 MRAR 轨迹</p>
    <p class="viz-sub">按原图目测的示意轨迹（±0.02–0.05），不是原书逐例数据。纵向虚线为当前患者数；读数给出该点的概率。原书没有给出数值表。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:280px">
        <label for="n-08-ar">当前患者数：<output id="n-08-ar-out">45</output></label>
        <input type="range" id="n-08-ar" min="21" max="80" step="1" value="45">
      </div>
    </div>
    <div id="fig-08-ar" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-08-ar"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>(1,1)</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>(1,2)</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>(2,1)</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-08-ar");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-08-ar");
    var slider = document.getElementById("n-08-ar");
    // Visual anchors read off Figure 8.2 (approximate, not raw trial data)
    var anchor = {
      "(1,1)": [[21,.18],[25,.16],[30,.12],[35,.09],[40,.06],[45,.05],[50,.04],[55,.03],[60,.02],[65,.04],[70,.05],[75,.03],[80,.03]],
      "(1,2)": [[21,.22],[24,.42],[28,.38],[32,.58],[36,.50],[40,.55],[44,.47],[48,.30],[52,.22],[56,.28],[60,.38],[64,.42],[68,.34],[72,.40],[76,.27],[80,.24]],
      "(2,1)": [[21,.62],[24,.38],[28,.50],[30,.34],[34,.40],[38,.40],[42,.62],[46,.68],[48,.75],[52,.68],[56,.55],[60,.58],[64,.55],[68,.70],[72,.68],[76,.65],[80,.71]]
    };
    var series = [
      { name: "(1,1)", color: "var(--series-1)", data: anchor["(1,1)"] },
      { name: "(1,2)", color: "var(--series-2)", data: anchor["(1,2)"] },
      { name: "(2,1)", color: "var(--series-3)", data: anchor["(2,1)"] }
    ];
    function at(data, n) {
      for (var i = 1; i < data.length; i++) {
        if (n <= data[i][0]) {
          var a = data[i - 1], b = data[i];
          var t = (n - a[0]) / (b[0] - a[0]);
          return a[1] + t * (b[1] - a[1]);
        }
      }
      return data[data.length - 1][1];
    }
    function normAt(n) {
      var raw = series.map(function (s) { return at(s.data, n); });
      var sum = raw[0] + raw[1] + raw[2];
      return raw.map(function (v) { return v / sum; });
    }
    function draw() {
      var n = +slider.value;
      var chart = new Chart(host, {
        height: 360, xDomain: [20, 80], yDomain: [0, .82],
        xTicks: 6, yTicks: 5, xLabel: "患者数", yLabel: "随机化概率",
        yFormat: function (v) { return v.toFixed(2); }
      }).setScales([20, 80], [0, .82]).axes();
      var grid = [];
      for (var nn = 21; nn <= 80; nn++) grid.push([nn, normAt(nn)]);
      series.forEach(function (s, i) {
        chart.line(grid.map(function (g) { return [g[0], g[1][i]]; }), { color: s.color, width: 2 });
      });
      chart.vline(n, { color: "var(--ink-3)", dash: "3 3" });
      var vals = normAt(n);
      out.innerHTML = "当前 n=" + n + " 时：（1,1）" + (vals[0] * 100).toFixed(1) + "%；（1,2）" +
        (vals[1] * 100).toFixed(1) + "%；（2,1）" + (vals[2] * 100).toFixed(1) + "%。" +
        "三条曲线在同一 n 下归一化到和为 100%；原图只给定性轨迹，逐点数值无法复算。" +
        "<br><span class='muted'>原书定性结论：$(2,1)$ 先降后升，$(1,2)$ 先升后降，$(1,1)$ 持续下降；试验结束时 $(2,1)$ 被选中，估计有效率为 0.36。</span>";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**实际试验进程**：20 例阶段 I 后，$(1,1),(2,1),(1,2)$ 三个剂量对进入 Ⅱ 期；60 例用 MRAR 分配；最终 $(2,1)$ 被选为最可取，估计有效率为 0.36。阶段 I 约 10 个月，阶段 II 约 30 个月。

### 8.1.8 二元设计的贡献与边界

优点：

- 把“安全”与“有效”放进同一个序贯决策，避免只看毒性；
- 阶段 I 的相邻移动保持了二维探索的可解释性；
- MRAR 同时利用点估计与不确定性，解决了 FRAR 的固定参照问题。

边界：

- 二元 $Y_E$ 把“稳定疾病、部分缓解、完全缓解”压成一个 0/1，信息损失大；
- 6 个剂量对还好，若 $J,L$ 较大，剂量对数量迅速膨胀；
- 阶段 II 只用疗效后验均值选最优，毒性仅通过 $\mathcal A$ 门控，未把毒性程度纳入最终排序；
- 模型 (8.1) 的交互形式仍是假定的，真实联合效应可能更复杂。

下一节的有序结局设计，正是为了避免二元压缩的信息损失。

---

## 8.2 双变量有序结局

### 有序结局与“疗效可能不可评价”

设毒性 $Y_T=\{0,1,\dots,L_T\}$，数值越大越严重；疗效 $Y_E=\{0,1,\dots,L_E\}$，数值越大越可取。联合试验常遇到一个麻烦：**严重毒性可能使疗效无法评价**。例如患者出现重度毒性后停药，无法判断肿瘤是否缓解。

定义

$$
\epsilon=I(Y_E\text{ 获得评价}),\qquad \zeta=\Pr(\epsilon=1).
$$

若 $\epsilon=1$，观察到 $Y=(Y_E,Y_T)$；若 $\epsilon=0$，只观察到 $Y_T$。假设 $\epsilon$ 不影响毒性的边际分布，则

$$
\pi_T(y_T,d,\theta)=\Pr(Y_T=y_T\mid\epsilon,d,\theta).
$$

记 $\delta(y)=I(Y=y)$（当 $\epsilon=1$）与 $\delta_T(y_T)=I(Y_T=y_T)$，似然为

$$
L(Y,Z\mid d,\theta)
=
\left[
\zeta\prod_y\{\pi(y\mid d,\theta)\}^{\delta(y)}
\right]^{\epsilon}
\left[
(1-\zeta)\prod_{y_T}\{\pi_T(y_T,d,\theta)\}^{\delta_T(y_T)}
\right]^{1-\epsilon}.
\tag{8.3}
$$

这个式子的含义：若疗效可评价，用联合分布；若不可评价，只用毒性边际，并乘上 $\epsilon$ 的概率。它把“缺失”显式建模，而不是简单删掉这些患者。

### 8.2.1 广义续比（GCR）模型

对有序结局，最自然的是对**条件概率**建模：

$$
\gamma_k(y,d,\theta_k)=\Pr(Y_k\ge y\mid Y_k\ge y-1,d,\theta_k).
\tag{8.4}
$$

给定链接函数 $g$ 与线性项 $\eta(y,d,\theta_k)$，先定义

$$
\gamma_k(y,d,\theta_k)=g^{-1}\{\eta(y,d,\theta_k)\},
$$

再由条件概率得到边际概率：

$$
\begin{aligned}
\pi_k(0,d,\theta_k)&=1-\gamma_k(1,d,\theta_k),\\
\pi_k(y,d,\theta_k)&=\{1-\gamma_k(y+1,d,\theta_k)\}\prod_{r=1}^{y}\gamma_k(r,d,\theta_k),
\quad y=1,\dots,L_k,\\
\pi_k^{+}(y,d,\theta_k)&=\prod_{r=1}^{y}\gamma_k(r,d,\theta_k),
\quad y=1,\dots,L_k.
\end{aligned}
$$

等价地，GCR 也可由比值形式定义：

$$
\frac{\Pr(Y_k=y\mid d,\theta_k)}{\Pr(Y_k\ge y\mid d,\theta_k)}
=1-\gamma_k(y+1,d,\theta_k),
\quad y=0,\dots,L_k-1.
$$

它推广了 Fienberg (1980)、Cox (1988) 的续比模型。关键优点：**GCR 对条件概率建模，因此不需要对截距 $\alpha_{k,1},\dots,\alpha_{k,L_k}$ 施加次序约束**；这使 MCMC 容易得多。后面 8.2.6 节的 PO 模型正相反：它直接对累积概率建模，必须加 $\alpha_{k,1}>\cdots>\alpha_{k,L_k}$。

### 8.2.2 Aranda–Ordaz 链接与 GCR-GAO 模型

Aranda–Ordaz (1981) 的链接函数用实值线性项 $\eta$ 与参数 $\lambda>0$ 定义概率 $p$：

$$
p=1-(1+\lambda e^{\eta})^{-1/\lambda}.
\tag{8.5}
$$

> **原书排版问题**：PDF 的 (8.5) 印成 $1-(1+\phi e^\eta)^{-1/\lambda}$，但同段文字说“$\lambda=1$ 对应 logit”，说明公式里的 $\phi$ 应为 $\lambda$。教程按 $\lambda$ 写；见问题 87。

性质：

- $\lambda=1$：$p=1-(1+e^\eta)^{-1}=e^\eta/(1+e^\eta)$，即 logit 链接；
- $\lambda\to0$：$p\to1-\exp(-e^\eta)$，即互补 log-log；
- 若 $\eta(d,\alpha)=\alpha_0+\alpha_1\log d$，则 $d=0$ 时 $p=0$（不治疗则结局不可能）；
- 若 $\eta(d,\alpha)=\alpha_0+\alpha_1 d$，则 $d=0$ 时 $p=1-(1+\lambda e^{\alpha_0})^{-1/\lambda}$，允许非零基线毒性（其他固定剂量药物造成）。

**GAO（广义 AO）** 把两药联合效应写进一个概率函数：

$$
\xi\{\eta_1,\eta_2,\lambda,\gamma\}
=
1-\left\{1+\lambda(e^{\eta_1}+e^{\eta_2}+\gamma e^{\eta_1+\eta_2})\right\}^{-1/\lambda}.
\tag{8.6}
$$

$\gamma$ 参数化两药交互：$\gamma>0$ 保证 $p$ 是概率；当 $0>\gamma>-(e^{-\eta_1}+e^{-\eta_2})$ 时允许负交互。注意这里的 $\gamma$ 是**交互参数**，与 8.1 节 copula 模型的 $\gamma$ 不是同一个东西，只是都用了这个字母。

对每个结局 $k=E,T$、每味药 $a=1,2$、每个等级 $y=1,\dots,L_k$，线性项为

$$
\eta_{k}^{(a)}(y,d_a,\alpha_k^{(a)})
=
\alpha_{k,y,0}^{(a)}+\alpha_{k,y,1}^{(a)}d_a.
\tag{8.7}
$$

$\alpha_{k,y,0}^{(a)}$ 是截距，$\alpha_{k,y,1}^{(a)}$ 是剂量斜率。为稳定方差，每个 $d_j$ 按其可能取值的均值中心化。记

$$
\alpha_k^{(a)}=(\alpha_{k,1,0}^{(a)},\alpha_{k,1,1}^{(a)},\alpha_{k,2,0}^{(a)},\alpha_{k,2,1}^{(a)}),
$$

则 $Y_k$ 的边际由 10 维向量

$$
\theta_k=(\alpha_k^{(1)},\alpha_k^{(2)},\lambda_k,\gamma_k)
$$

参数化（4+4+1+1=10）。把线性项并入边际：

$$
\gamma_k(y_k,d,\theta_k)
=
\xi\{\eta_k^{(1)}(y_k,d_1,\alpha_k^{(1)}),
\eta_k^{(2)}(y_k,d_2,\alpha_k^{(2)}),
\lambda_k,\gamma_k\},
$$

简记为 $\xi_k(y_k,d,\theta_k)$。边际概率为

$$
\pi_k(y_k,d,\theta_k)
=
\{1-\xi_k(y_k+1,d,\theta_k)\}
\prod_{r=1}^{y_k}\xi_k(r,d,\theta_k),
\tag{8.8}
$$

且 $\pi_k(0,d,\theta_k)=1-\xi_k(1,d,\theta_k)$。这就是 **GCR-GAO 模型**。

**Gaussian copula** 用来把两个边际合成联合分布：

$$
C_\rho(u,v)=\Phi_\rho\{\Phi^{-1}(u),\Phi^{-1}(v)\},
\qquad 0\le u,v\le1,
\tag{8.9}
$$

其中 $\Phi_\rho$ 是相关系数为 $\rho$ 的二元标准正态 cdf，$\Phi$ 是一元标准正态 cdf。注意原书在这里用 $\rho$ 表示相关，但 Table 8.9 的表头又出现 $R_{\text{select}}$；两者不是同一个量，前者是 copula 相关参数，后者是运行特性。

对三水平有序结局 $Y_k=\{0,1,2\}$，cdf 为

$$
F_k(y_k\mid d,\theta_k)=
\begin{cases}
0,& y_k<0,\\
1-\pi_k(1,d,\theta_k)-\pi_k(2,d,\theta_k),& 0\le y_k<1,\\
1-\pi_k(2,d,\theta_k),& 1\le y_k<2,\\
1,& y_k\ge2.
\end{cases}
$$

利用 $\pi_k(1)+\pi_k(2)=\xi_k(1)$ 与 $\pi_k(2)=\xi_k(1)\xi_k(2)$ 即可算出。联合 pdf 为

$$
\pi(y\mid d,\theta)
=
\sum_{a=1}^{2}\sum_{b=1}^{2}(-1)^{a+b}C_\rho(u_a,v_b),
\tag{8.10}
$$

其中 $u_1=F_1(y_1\mid d,\theta)$、$v_1=F_2(y_2\mid d,\theta)$、$u_2=F_1(y_1-1\mid d,\theta)$、$v_2=F_2(y_2-1\mid d,\theta)$，$u_2,v_2$ 是左极限。展开就是四项：

$$
\begin{aligned}
\pi(y)=&
\Phi_\rho\{\Phi^{-1}(F_1(y_1)),\Phi^{-1}(F_2(y_2))\}\\
&-\Phi_\rho\{\Phi^{-1}(F_1(y_1-1)),\Phi^{-1}(F_2(y_2))\}\\
&-\Phi_\rho\{\Phi^{-1}(F_1(y_1)),\Phi^{-1}(F_2(y_2-1))\}\\
&+\Phi_\rho\{\Phi^{-1}(F_1(y_1-1)),\Phi^{-1}(F_2(y_2-1))\}.
\end{aligned}
$$

模型参数 $\theta=(\theta_1,\theta_2,\rho)$，维数为 $10+10+1=21$。原书说 $\dim(\theta)=21$，与这里一致。若 $y_k$ 中有一个为 0，因为 $F_k(-1)=0$、$\Phi^{-1}(0)=-\infty$，且 $\Phi_\rho(x,y)=0$ 当任一自变量为 $-\infty$，公式会简化。

**为什么三水平够用、四水平以上要更简约？** 三水平时每药每个结局有 2 个条件概率，参数量还可控；四水平时参数迅速增加，且 60 例患者要摊到 $4\times4=16$ 种结局、$9$ 个剂量对，数据非常稀疏。8.2.4 节的 PDS 就是为了解决这个问题。

#### 8.2.2.1 实体瘤试验：先验、效用与安全性

这个实体瘤试验的两个结局都是三水平：

- $Y_T=0$ 无毒性，1 轻/中度毒性，2 重度毒性；
- $Y_E=0$ 疾病进展，1 稳定疾病，2 部分/完全缓解。

标准化剂量：A 药 $\{-1.5,-0.5,0.5,1.5\}$，B 药 $\{-1.0,0,1.0\}$。

**Table 8.3** 是专家提炼的 $\pi_k(1,d)$、$\pi_k(2,d)$ 先验均值；每格按“$\pi_k(1),\pi_k(2)$”排列。

<table>
<caption>Table 8.3（原书）：各剂量对与结局的先验均值 $\mu_{T,1}^{(e)},\mu_{T,2}^{(e)}$；每格为 $\pi_k(1),\pi_k(2)$</caption>
<thead>
<tr><th rowspan="2">$d_2$</th><th rowspan="2">结局</th><th colspan="4">$d_1=1,2,3,4$</th></tr>
<tr><th>1</th><th>2</th><th>3</th><th>4</th></tr>
</thead>
<tbody>
<tr><td rowspan="2">1</td><td>T</td><td>.70, .02</td><td>.70, .03</td><td>.70, .04</td><td>.70, .06</td></tr>
<tr><td>E</td><td>.45, .25</td><td>.45, .25</td><td>.50, .27</td><td>.55, .30</td></tr>
<tr><td rowspan="2">2</td><td>T</td><td>.80, .04</td><td>.80, .05</td><td>.80, .06</td><td>.80, .08</td></tr>
<tr><td>E</td><td>.50, .33</td><td>.50, .33</td><td>.55, .35</td><td>.60, .38</td></tr>
<tr><td rowspan="2">3</td><td>T</td><td>.85, .10</td><td>.85, .11</td><td>.85, .12</td><td>.82, .15</td></tr>
<tr><td>E</td><td>.50, .33</td><td>.50, .33</td><td>.55, .35</td><td>.60, .38</td></tr>
</tbody>
</table>

**读表**：$\pi_T(1)$ 随 $d_2$ 从 1 到 3 上升（.70→.80→.85），基本符合“B 药剂量越大越毒”；但在 $d_2=3$、$d_1=4$ 处 $\pi_T(1)$ 从 .85 降到 .82，出现轻微非单调，可能是专家取值或转录的 rounding（问题 79）。$\pi_E$ 随 $d_1$ 增加，$\pi_E(2)$ 也随 $d_1$ 增加；这是“A 药越高越有效”的先验。

先验构造：用 Thall and Cook (2004) 最小二乘法的推广解 20 个参数（$\theta_1,\theta_2$）的先验均值；先验方差用矩匹配的 Beta 近似 ESS 校准。$\alpha_{k,y,r}^{(a)}$ 与 $\gamma_k$ 取正态，$\lambda_k$ 取对数正态，$\rho\sim\mathrm{Unif}[-1,1]$。取 $\operatorname{var}(\alpha_{k,y,r}^{(a)})=100$、$\operatorname{var}\{\log\lambda_k\}=\operatorname{var}(\gamma_k)=2.25$，得到所有 $\pi_{k,y}(d,\theta)$ 的 ESS 在 $0.81$ 到 $2.86$，平均 $1.45$。这个 ESS 很小，说明先验相对无信息，但不是“平坦先验”。

**Table 8.4** 是专家共识效用（Delphi 法）：

<table>
<caption>Table 8.4（原书）：实体瘤试验的结局效用</caption>
<thead>
<tr><th>毒性 $Y_T$</th><th>$Y_E=0$ 疾病进展</th><th>$Y_E=1$ 稳定疾病</th><th>$Y_E=2$ 肿瘤缓解</th></tr>
</thead>
<tbody>
<tr><td>0 无</td><td>25</td><td>76</td><td>100</td></tr>
<tr><td>1 轻/中</td><td>10</td><td>60</td><td>82</td></tr>
<tr><td>2 重</td><td>2</td><td>40</td><td>52</td></tr>
</tbody>
</table>

这张表有清晰的单调性：在同一毒性水平下，疗效越高效用越高；在同一疗效水平下，毒性越高效用越低。R 复算确认 3 行、3 列都单调。它不是“随意打分”，而是把临床取舍显式化。

**安全规则**：

1. **不跳过未试剂量**。当前 $(d_1,d_2)$ 只能升到 $(d_1+1,d_2)$、$(d_1,d_2+1)$ 或 $(d_1+1,d_2+1)$，且必须在研究矩阵内。例如 $(2,2)$ 后允许 $(3,2),(2,3),(3,3)$，不允许 $(4,2)$ 或 $(4,3)$。降剂量不受限。
2. **停止规则**。设 $\overline\pi_{T,2}$ 为最严重毒性 $Y_T=2$ 的概率上限，$p_{T,U}$ 为固定概率界；若
   $$
   \min_{d}\Pr\{\pi_{T,2}(d,\theta)>\overline\pi_{T,2}\mid\mathcal D_n\}>p_{T,U},
   \tag{8.11}
   $$
   则提前停止。也就是说：**所有剂量对都很有可能超过最严重毒性的上限**时，试验停止。实体瘤试验取 $\overline\pi_{T,2}=.33$、$p_{T,U}=.80$，起始剂量对 $(2,2)$，每队列选使 $u(d\mid data_n)$ 最大的剂量对，且受安全规则约束。

后验用 Gibbs 抽样的 MCMC 计算；积分 $\int\pi(y\mid d,\theta)d\theta$ 用 Braun et al. (2007) 附录的两级算法。收敛性用“MCSE 与四个角点剂量对效用标准差的比 <3%”判定。对每个 $\theta^{(i)}$，先算 $\eta_{k,y}^{(a)}(\theta^{(i)})$，再算 $\xi$、边际、Gaussian copula 联合概率，最后对 $\theta^{(i)}$ 平均。

**模拟**：$N=48$，选择依据是对 $N=36$ 到 60 的预备模拟。每个情景由真概率 $\{\pi_k^{true}(1,d),\pi_k^{true}(2,d)\}$ 与真相关 $\rho^{true}$ 决定，不由设计模型生成。五个情景：

1. 与先验对应；
2. 中间剂量对 $(1,2),(2,2),(3,2)$ 效用最高，$(2,2)$ 最优；
3. 毒性更低、药物交互更强；
4. 毒性与情景 1 相同，但两药对 $\pi_{2,y}^{true}$ 有拮抗；
5. 没有安全剂量对，所有 $d$ 的 $\pi_{1,2}^{true}$ 在 .60–.75。

**Table 8.5** 是情景 1–4 的模拟结果：每个 $d=(d_1,d_2)$ 的真实效用 $u^{true}$ 与选中百分比 `% Sel`，最后一列 $R_{\text{select}}$ 是“正确选中目标”的总概率。

<table>
<caption>Table 8.5（原书）：GCR-GAO 设计的模拟结果；$u^{true}$ 与 % Sel</caption>
<thead>
<tr><th>情景</th><th>$d_2$</th><th>$d_1=1$</th><th>2</th><th>3</th><th>4</th><th>$R_{\text{select}}$</th></tr>
</thead>
<tbody>
<tr><td rowspan="6">1</td><td rowspan="2">3</td><td>\(u\) 57.3</td><td>56.9</td><td>60.4</td><td>64.2</td><td rowspan="6">0.71</td></tr>
<tr><td>% 1</td><td>2</td><td>6</td><td>14</td></tr>
<tr><td rowspan="2">2</td><td>\(u\) 60.5</td><td>60.1</td><td>63.6</td><td>67.4</td></tr>
<tr><td>% 4</td><td>4</td><td>14</td><td>29</td></tr>
<tr><td rowspan="2">1</td><td>\(u\) 54.6</td><td>54.2</td><td>57.8</td><td>61.7</td></tr>
<tr><td>% 1</td><td>0</td><td>2</td><td>22</td></tr>
<tr><td rowspan="6">2</td><td rowspan="2">3</td><td>\(u\) 47.2</td><td>46.2</td><td>44.2</td><td>42.2</td><td rowspan="6">0.81</td></tr>
<tr><td>% 2</td><td>1</td><td>2</td><td>1</td></tr>
<tr><td rowspan="2">2</td><td>\(u\) 54.6</td><td>65.8</td><td>61.8</td><td>43.4</td></tr>
<tr><td>% 8</td><td>44</td><td>34</td><td>1</td></tr>
<tr><td rowspan="2">1</td><td>\(u\) 44.6</td><td>44.9</td><td>45.1</td><td>39.1</td></tr>
<tr><td>% 3</td><td>0</td><td>2</td><td>1</td></tr>
<tr><td rowspan="6">3</td><td rowspan="2">3</td><td>\(u\) 48.6</td><td>53.1</td><td>59.6</td><td>64.9</td><td rowspan="6">0.85</td></tr>
<tr><td>% 1</td><td>2</td><td>9</td><td>23</td></tr>
<tr><td rowspan="2">2</td><td>\(u\) 43.9</td><td>50.8</td><td>55.2</td><td>63.5</td></tr>
<tr><td>% 0</td><td>1</td><td>4</td><td>35</td></tr>
<tr><td rowspan="2">1</td><td>\(u\) 41.4</td><td>48.9</td><td>53.4</td><td>58.8</td></tr>
<tr><td>% 0</td><td>0</td><td>1</td><td>25</td></tr>
<tr><td rowspan="6">4</td><td rowspan="2">3</td><td>\(u\) 61.2</td><td>51.0</td><td>38.0</td><td>26.0</td><td rowspan="6">0.78</td></tr>
<tr><td>% 12</td><td>2</td><td>1</td><td>1</td></tr>
<tr><td rowspan="2">2</td><td>\(u\) 65.4</td><td>53.6</td><td>45.3</td><td>37.3</td></tr>
<tr><td>% 19</td><td>2</td><td>4</td><td>4</td></tr>
<tr><td rowspan="2">1</td><td>\(u\) 73.9</td><td>61.9</td><td>55.2</td><td>44.9</td></tr>
<tr><td>% 44</td><td>0</td><td>1</td><td>9</td></tr>
</tbody>
</table>

**读表要点**：

- 情景 1 中 $u^{true}$ 最大是 67.4（$d=(4,2)$），选中 29%；$R_{\text{select}}=.71$ 不是 29%，说明“正确选中”不是只看单个最大值，而是一组“效用接近最优”的剂量对；但原书没有给这组的定义。
- 情景 2 是“山丘状”曲面：$(2,2)$ 最大 65.8，选中 44%；$(1,2),(3,2)$ 也高，符合“中间剂量对最优”。
- 情景 4 的效用向左列集中：$(1,1)$ 最大 73.9，选中 44%；$R_{\text{select}}=.78$ 表示大部分正确选择落在左列高效用组。
- 四个情景的 `% Sel` 横向求和为 99、99、101、99，不是 100；原表没有列 None，四舍五入与未选剂量都可能造成差额（问题 80）。
- `cor(u,%Sel)` 约为 .87、.94、.81、.65；效用越高，选中越多，但情景 4 的对应关系最弱。

**先验敏感性**：若用“朴素无信息”先验（所有均值 0，$\sigma(\alpha)=\sigma\{\log\lambda\}=\sigma(\gamma)=1000$），$R_{\text{select}}$ 大幅下降：情景 1 从 .81 降到 .51，情景 2 从 .85 降到 .74，情景 3 从 .78 降到 .74，但情景 4 反而从 .78 升到 .89。这个例子说明：**“大方差 = 无信息”是错觉；先验方差过大会让设计在部分情景变差**。先验必须校准，不能只看“看起来没有信息”。

**起始剂量对敏感性**：情景 2 从 $(1,1)$ 起步 $R_{\text{select}}=.66$，从 $(2,2)$ 起步为 .81；情景 4 从 $(1,1)$ 起步 .94，从 $(2,2)$ 起步 .78。起始点存在权衡：没有“对所有情景都最好”的起点。

**软件**：实现该方法的程序叫 U2OET，可从 `https://biostatistics.mdanderson.org` 的 SoftwareDownload 页面获取；本机没有该程序，教程没有运行它。

```html
<div class="viz" data-viz id="viz-08-u85">
  <div class="viz-head">
    <p class="viz-title">图 8.4（教程重画原书 Table 8.5）　实体瘤试验的效用曲面与选中率</p>
    <p class="viz-sub">每个格子显示真实效用 $u^{true}$ 与选中百分比。颜色按效用深浅；黑框为每个情景的最大效用格。数值逐格来自 Table 8.5，不是模拟重跑。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:260px">
        <label>情景</label>
        <div style="display:flex;gap:8px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-u85-08="1">情景 1</button>
          <button class="btn" data-u85-08="2">情景 2</button>
          <button class="btn" data-u85-08="3">情景 3</button>
          <button class="btn" data-u85-08="4">情景 4</button>
        </div>
      </div>
    </div>
    <div id="fig-08-u85" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-08-u85"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.22"></span>低效用</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>高效用</span>
      <span class="item">黑框 = 最大 $u^{true}$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-08-u85");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-08-u85");
    var scenario = 1;
    var u = {
      1: [[57.3,56.9,60.4,64.2],[60.5,60.1,63.6,67.4],[54.6,54.2,57.8,61.7]],
      2: [[47.2,46.2,44.2,42.2],[54.6,65.8,61.8,43.4],[44.6,44.9,45.1,39.1]],
      3: [[48.6,53.1,59.6,64.9],[43.9,50.8,55.2,63.5],[41.4,48.9,53.4,58.8]],
      4: [[61.2,51.0,38.0,26.0],[65.4,53.6,45.3,37.3],[73.9,61.9,55.2,44.9]]
    };
    var sel = {
      1: [[1,2,6,14],[4,4,14,29],[1,0,2,22]],
      2: [[2,1,2,1],[8,44,34,1],[3,0,2,1]],
      3: [[1,2,9,23],[0,1,4,35],[0,0,1,25]],
      4: [[12,2,1,1],[19,2,4,4],[44,0,1,9]]
    };
    var rsel = {1:.71, 2:.81, 3:.85, 4:.78};
    function color(v) {
      var t = (v - 39) / (74 - 39); t = Math.max(0, Math.min(1, t));
      return "color-mix(in srgb, var(--series-1) " + (12 + 55 * t) + "%, transparent)";
    }
    function draw() {
      var chart = new Chart(host, {
        height: 380, xDomain: [.5, 4.5], yDomain: [.5, 3.5],
        margin: { top: 16, right: 20, bottom: 44, left: 82 },
        xTickValues: [1,2,3,4], yTickValues: [1,2,3],
        xFormat: function (v) { return "d1=" + v; },
        yFormat: function (v) { return "d2=" + v; },
        xLabel: "A 药剂量", yLabel: "B 药剂量"
      }).setScales([.5, 4.5], [.5, 3.5]).axes();
      var sc = u[scenario], ss = sel[scenario];
      var maxv = Math.max.apply(null, sc.map(function (r) { return Math.max.apply(null, r); }));
      for (var r = 0; r < 3; r++) {
        for (var c = 0; c < 4; c++) {
          var yv = 3 - r, xv = c + 1;
          chart.rect(xv - .44, yv - .44, .88, .88, { color: color(sc[r][c]), opacity: .9, radius: 3,
            stroke: Math.abs(sc[r][c] - maxv) < 1e-9 ? "var(--ink)" : "var(--line)", strokeWidth: Math.abs(sc[r][c] - maxv) < 1e-9 ? 3 : 1 });
          chart.text(chart.x(xv), chart.y(yv) + 6, sc[r][c].toFixed(1), { anchor: "middle", size: 15, weight: 700, color: "var(--ink)" });
          chart.text(chart.x(xv), chart.y(yv) - 16, "选中 " + ss[r][c] + "%", { anchor: "middle", size: 10, color: "var(--ink-2)" });
        }
      }
      out.innerHTML = "<strong>情景 " + scenario + "：</strong>最大 $u^{true}$=" + maxv.toFixed(1) +
        "（" + (function () {
          for (var r = 0; r < 3; r++) for (var c = 0; c < 4; c++) if (sc[r][c] === maxv) return "d1=" + (c + 1) + ", d2=" + (3 - r);
        })() + "）；$R_{\\text{select}}$=" + rsel[scenario] + "。" +
        "横向 $\\%$Sel 之和为 " + ss.map(function (row) { return row.reduce(function (a, b) { return a + b; }, 0); }).reduce(function (a, b) { return a + b; }, 0) +
        "。$R_{\\text{select}}$ 不是单格选中率，而是原书定义的“正确选中”概率；原书未给出目标格集合。" +
        "<br><span class='muted'>数值逐格来自 Table 8.5；本图只重画，不重新模拟。</span>";
    }
    var btns = host.parentNode.parentNode.parentNode.querySelectorAll("[data-u85-08]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        scenario = +b.getAttribute("data-u85-08");
        Array.prototype.forEach.call(btns, function (x) { x.classList.remove("on"); });
        b.classList.add("on");
        draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**图 8.4 的读法**：切换情景 1–4，看最大效用格与选中率是否对齐；注意情景 4 的最大效用格在左列 $(1,1)$，但选中率并不完全集中——这对应“拮抗效应”造成的不确定性。

---

### 8.2.3 mTOR 抑制剂与化疗联合试验：为什么需要四水平结局

这一节回到原书的实际试验背景。研究性治疗包含三种成分：

- **M**：一种小分子 mTOR 抑制剂，设计上同时抑制 mTORC1 与 mTORC2，并具有抗血管生成作用；
- **卡铂**：按患者年龄、体重、肾功能计算固定剂量，因此不是可变剂量；
- **紫杉醇**：每周给药，本身也是血管生成抑制剂。

M 与紫杉醇的共同抗血管生成作用是联合方案的动因；三种药物还通过互补机制直接作用于肿瘤。试验中真正可变的是两个剂量：

$$
d_M\in\{4,5,6\}\ \text{mg（每日口服）},\qquad
d_P\in\{40,60,80\}\ \text{mg/m}^2\ \text{（每周两次静脉）},
$$

共 $3\times3=9$ 个剂量对 $d=(d_M,d_P)$。

**毒性结局** $Y_T$ 有四个等级：低、中等、高、重度，编号 0、1、2、3。它不是某一种毒性的 grade，而是由 **Table 8.6** 把 19 类单项毒性压缩成一个整体等级；$Y_T$ 取患者经历的任何单项毒性的最高等级。

<table>
<caption>Table 8.6（原书）：由单项毒性定义总体毒性等级；$Y_T$ 取单项 grade 的最大值</caption>
<thead>
<tr><th>单项毒性</th><th>Mild（$Y_T=0$）</th><th>Moderate（1）</th><th>High（2）</th><th>Severe（3）</th></tr>
</thead>
<tbody>
<tr><td>Fatigue 疲乏</td><td>Grade 1</td><td>Grade 2</td><td>Grade 3</td><td>Grade 4</td></tr>
<tr><td>Nausea 恶心</td><td>Grade 1</td><td>Grade 2</td><td>Grade 3</td><td>–</td></tr>
<tr><td>Neuropathy 神经病变</td><td>–</td><td>Grade 1</td><td>Grade 2</td><td>Grade $\ge 3$</td></tr>
<tr><td>Hyperglycemia 高血糖</td><td>Grade 2</td><td>Grade 3</td><td>Grade 4</td><td>–</td></tr>
<tr><td>Rash 皮疹</td><td>Grade 1</td><td>Grade 2</td><td>Grade 3</td><td>Grade 4</td></tr>
<tr><td>Diarrhea 腹泻</td><td>Grade 1</td><td>Grade 2</td><td>Grade 3</td><td>Grade 4</td></tr>
<tr><td>Stomatitis 口腔炎</td><td>Grade 1</td><td>Grade 2</td><td>Grade 3</td><td>Grade 4</td></tr>
<tr><td>Pneumonitis 肺炎</td><td>Grade 1</td><td>Grade 2</td><td>Grade 3</td><td>Grade 4</td></tr>
<tr><td>Febrile neutropenia 发热性中性粒细胞减少</td><td>–</td><td>–</td><td>Grade 3</td><td>Grade 4</td></tr>
<tr><td>Other Non-hematologic 其他非血液学毒性</td><td>Grade 1</td><td>Grade 2</td><td>Grade 3</td><td>Grade 4</td></tr>
<tr><td>Hyperlipidemia 高脂血症</td><td>Grade 1</td><td>Grade 2</td><td>Grade 3</td><td>Grade 4</td></tr>
<tr><td>Anemia 贫血</td><td>Grade 3</td><td>Grade 4</td><td>–</td><td>–</td></tr>
<tr><td>Thrombocytopenia 血小板减少</td><td>Grade 2</td><td>Grade 3</td><td>–</td><td>–</td></tr>
<tr><td>Neutropenia 中性粒细胞减少</td><td>Grade 3</td><td>Grade 4</td><td>–</td><td>–</td></tr>
<tr><td>AST/ALT 肝酶</td><td>Grade 2</td><td>Grade 3</td><td>Grade 4</td><td>–</td></tr>
<tr><td>Blindness 失明</td><td>–</td><td>–</td><td>–</td><td>Grade 4</td></tr>
<tr><td>Myocardial Infarction 心肌梗死</td><td>–</td><td>–</td><td>–</td><td>Grade 4</td></tr>
<tr><td>Stroke 卒中</td><td>–</td><td>–</td><td>–</td><td>Grade 4</td></tr>
<tr><td>Regimen-Related Death 方案相关死亡</td><td>–</td><td>–</td><td>–</td><td>Grade 5</td></tr>
</tbody>
</table>

**读表要点**：这张表不是把“所有 grade 1 都叫 Mild”。例如高血糖的 Mild 是 Grade 2、贫血的 Mild 是 Grade 3；而失明、心梗、卒中只有 Grade 4 才算 Severe。这类“同一 grade 在不同毒性下严重度不同”的映射，正是把多维毒性压成一个有序变量的关键步骤，也带有很强的主观性。另一种做法是 Bekele–Thall 的 **TTB（total toxicity burden）**：请医生给每种毒性每个等级一个数值严重度评分，把所有毒性评分相加得到连续 TTB，再按区间切成有序 $Y_T$。TTB 保留更多信息，但需要额外的专家评分与阈值。

**疗效结局** $Y_E$ 有四个等级：

| $Y_E$ | 定义 | 肿瘤变化 |
|---|---|---|
| 0 | PD（疾病进展） | 增大 >20% |
| 1 | SD1（稳定疾病 1 级） | 增大 0–20% |
| 2 | SD2（稳定疾病 2 级） | 缩小 0–30% |
| 3 | PR/CR（部分/完全缓解） | 缩小 >30% |

$Y_E$ 与 $Y_T$ 都在开始治疗后 42 天内评定。

**为什么不用两个二元变量？** 可以把 $Y_E$ 压成 $\mathrm{I}(\text{SD2 或 PR/CR})$、把 $Y_T$ 压成 $\mathrm{I}(\text{High 或 Severe})$，但这样会丢掉“SD1 与 PR/CR 的差别”“Moderate 与 Severe 的差别”。四水平有序结局保留这些信息，代价是模型复杂。

**为什么不能直接给 144 个 $(d,y)$ 组合各估一个概率？** 9 个剂量对 × 16 个 $(Y_E,Y_T)$ 组合 = 144 个格子；即使 60 例患者均匀分布，每格也只有约 0.4 例。实际分布还高度不平衡。数据根本不足以支持饱和模型。可行的做法是：

1. 对 $[Y_E\mid d]$ 与 $[Y_T\mid d]$ 两个边际分别建模；
2. 用一个 copula 把两个边际关联起来；
3. 用比“每个格子一个参数”更简约的回归结构借用强度。

这正是 8.2.4 节 PDS + FGM copula 的动机。

### 8.2.4 参数化剂量标准化（PDS）

#### 8.2.4.1 普通标准化为什么不够

单药时常用 $x=d-\bar d$ 或 $x=d/\bar d$。问题不是“中心化”本身，而是：**同一条剂量轴上，毒性曲线与疗效曲线的形状可能完全不同。** 某个中间剂量 $d_j$ 的 $\pi_T(d_j)$ 可能接近最低剂量（很安全），而 $\pi_E(d_j)$ 可能接近最高剂量（很有效），于是 $d_j$ 在效用上最优。若模型把 $d_j$ 的毒性、疗效都放在“中间”，就会低估它，导致基于效用的设计选不中。

两药时问题加倍：既有每个药的边际形状，又有两药联合的交互；再加有序结局的多个等级，普通标准化 $x_{a,j}=d_{a,j}/\bar d_a$ 几乎不可能同时适配两个结局的所有水平。

#### 8.2.4.2 PDS 公式

对结局 $k=E,T$、药物 $a=1,2$，参数化标准化剂量定义为

$$
d^{\lambda}_{k,a,j}
=
\frac{d_{a,1}}{\bar d_a}
+
\left(
\frac{d_{a,j}-d_{a,1}}{d_{a,M_a}-d_{a,1}}
\right)^{\lambda_{k,a}}
\left(
\frac{d_{a,M_a}-d_{a,1}}{\bar d_a}
\right),
\qquad \lambda_{k,a}>0.
$$

其中 $\bar d_a=(d_{a,1}+\cdots+d_{a,M_a})/M_a$，$M_a$ 是该药的剂量数。$\lambda=(\lambda_{E,1},\lambda_{E,2},\lambda_{T,1},\lambda_{T,2})$ 是四个正参数——每个“药物 × 结局”组合各一个。

**三条性质**：

1. **端点不变**：$j=1$ 时第二项为 $0^{\lambda}=0$，所以 $d^\lambda_{k,a,1}=d_{a,1}/\bar d_a$；$j=M_a$ 时第二项为 $1^{\lambda}=1$，所以 $d^\lambda_{k,a,M_a}=d_{a,M_a}/\bar d_a$。两端与普通标准化完全相同，不依赖 $\lambda$ 或 $k$。
2. **中间剂量被推上或推下**：$\lambda<1$ 时 $(d_{a,j}-d_{a,1})/(d_{a,M_a}-d_{a,1})$ 的幂大于原值（因为底数 <1），中间剂量向上移动；$\lambda>1$ 时向下移动。因此同一个 $d_j$ 可以在毒性模型里靠近低端、在疗效模型里靠近高端。
3. **$\lambda=1$ 回到普通标准化**：$d^{1}_{k,a,j}=d_{a,j}/\bar d_a$。

最后把 $d^\lambda$ 映射为

$$
x^{\lambda}_{k,a,j}=\log(d^{\lambda}_{k,a,j})
\quad\text{或}\quad
x^{\lambda}_{k,a,j}=d^{\lambda}_{k,a,j}-1,
$$

使协变量围绕 0 而不是 1 变动，改善数值稳定性。用对数时，若两药在 $d^\lambda=1$ 处，$\log 1=0$，$\eta=0$ 给出 $\gamma=1/2$。

> **教学提醒**：PDS 不是“把剂量取对数”这么简单。它是**按结局分别**改变中间剂量的位置；四个 $\lambda$ 由后验学习，因此是数据驱动的形状修正。原书没有给 λ 的先验数值，只说明取对数正态、先验均值由专家概率经伪抽样得到、先验方差校准到 $\overline{ESS}=.09$。

#### 8.2.4.3 GCR-PDS-AO 的线性项与链接

在 PDS 坐标下，每个边际的线性项对两药**可加**：

$$
\eta_k(y_k,x^\lambda_k,\theta_k)
=
\alpha_{k,y_k}
+
\beta_{k,y_k,1}x^\lambda_{k,1,j}
+
\beta_{k,y_k,2}x^\lambda_{k,2,l},
\qquad y_k=1,\dots,L_k,
$$

并要求 $\eta_k(0,x^\lambda_k,\theta_k)=+\infty$、$\eta_k(L_k+1,x^\lambda_k,\theta_k)=-\infty$，以保证 $\gamma_k(0)=1$、$\gamma_k(L_k+1)=0$。每个 $\beta_{k,y_k,a}>0$，保证条件概率随该药剂量递增。

链接函数用 AO：

$$
\gamma_k(y_k,x^\lambda_k,\theta_k)
=
1-\left[1+\phi_k e^{\eta_k(y_k,x^\lambda_k,\theta_k)}\right]^{-1/\phi_k},
$$

其中 $\phi_k>0$。$\phi_k=1$ 是 logit，$\phi_k\to0$ 是 cloglog。记 $\phi=(\phi_E,\phi_T)$。

模型参数为：

- PDS：$\lambda=\{\lambda_{k,a}\}$，4 个；
- 截距：$\alpha=\{\alpha_{k,y}\}$，$k=E,T$、$y=1,2,3$，共 6 个；
- 剂量主效应：$\beta=\{\beta_{k,y,a}\}$，$2\times3\times2=12$ 个；
- 链接：$\phi=(\phi_E,\phi_T)$，2 个；
- copula 关联：$\rho$，1 个。

合计 $4+6+12+2+1=25$ 个参数。若再加传统乘性交互项 $\beta_{k,12}x^\lambda_{k,1,j}x^\lambda_{k,2,l}$（$k=E,T$ 各一个），就是 27 个参数。

#### 8.2.4.4 FGM copula 与联合 pmf

两个边际的 cdf 为

$$
F_k(y_k\mid d,\theta_k)
=
1-\pi_k^{+}(y_k+1,x^\lambda_k,\theta_k),
\qquad y_k=0,\dots,L_k-1.
$$

用 **FGM copula**

$$
C_\rho(u,v)=uv\{1+\rho(1-u)(1-v)\},
\qquad 0\le u,v\le1,\ -1\le\rho\le1,
$$

合并边际。联合 pmf 为

$$
\pi_{E,T}(y_E,y_T\mid d,\theta)
=
\Pr(Y_E=y_E,Y_T=y_T\mid d,\theta)
=
\sum_{a=0}^{1}\sum_{b=0}^{1}(-1)^{a+b}
C_\rho\{F_E(y_E-a),F_T(y_T-b)\}.
$$

展开后，主项是 $p_E(y_E)p_T(y_T)=[F_E(y_E)-F_E(y_E-1)][F_T(y_T)-F_T(y_T-1)]$，其余项是 $\rho$ 对联合概率的修正。不要把 $\rho F_E F_T(1-F_E)(1-F_T)$ 直接当成联合 pmf；它只是 $C_\rho$ 的关联部分，不是二维差分的最终结果。

其中 $F_k(y_k-1)$ 表示左极限。FGM 只用一个 $\rho$ 刻画关联，参数节俭，适合小样本；代价是它只能表示较弱的正/负相关（FGM 的相关系数上界约为 $1/3$）。这是原书为 60 例试验做的务实选择。

#### 8.2.4.5 Figure 8.3：PDS 如何改变概率曲面

原书 Figure 8.3 画的是

$$
\gamma_E(1,d,\theta_E)=\Pr(Y_E\ge1\mid \theta_E,d),
$$

即“至少 SD1”的条件概率，随 $(d_M,d_P)$ 变化。四张图对应四组 $(\lambda_{E,1},\lambda_{E,2})$：

| 面板 | $\lambda_{E,1}$ | $\lambda_{E,2}$ | 形状（原书目测） |
|---|---|---|---|
| 左上 | 1 | 1 | 加法基准，近似平面 |
| 右上 | 0.2 | 0.5 | 中间剂量被推高，曲面在中间隆起/弯曲 |
| 左下 | 8 | 2 | 中间剂量被推低，曲面在另一方向弯曲 |
| 右下 | 8 | 0.5 | 两个方向相反移动，形成鞍形/扭曲 |

原书没有给这四张图的 α、β 数值，也没有给每格的概率读数。教程重画时使用**教学构造**的 α、β，并在图内明确标注；形状只用于建立“PDS 可以产生很不同的曲面”的直觉，不应把读数当成原书数值。

```html
<div class="viz" data-viz id="viz-08-pds">
  <div class="viz-head">
    <p class="viz-title">图 8.5（教程重画原书 Figure 8.3）　PDS 下的 $\gamma_E(1,d)$ 曲面</p>
    <p class="viz-sub">颜色与数字为 $\Pr(Y_E\ge1\mid d)$。横轴为 M 药剂量 4/5/6，纵轴为紫杉醇 40/60/80。$(\lambda_{E,1},\lambda_{E,2})$ 可调；α=0.55、β=(2.2,1.4) 是教学构造，原书未给这些数值。读数只作方向示意。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:230px">
        <label for="lam1-08">$\lambda_{E,1}$：<output id="lam1-08-out">1.0</output></label>
        <input type="range" id="lam1-08" min="0.2" max="8" step="0.1" value="1">
      </div>
      <div class="ctl" style="min-width:230px">
        <label for="lam2-08">$\lambda_{E,2}$：<output id="lam2-08-out">1.0</output></label>
        <input type="range" id="lam2-08" min="0.2" max="8" step="0.1" value="1">
      </div>
      <div class="ctl" style="min-width:300px">
        <label>预设面板</label>
        <div style="display:flex;gap:8px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-pds-08="1,1">1,1</button>
          <button class="btn" data-pds-08="0.2,0.5">0.2,0.5</button>
          <button class="btn" data-pds-08="8,2">8,2</button>
          <button class="btn" data-pds-08="8,0.5">8,0.5</button>
        </div>
      </div>
    </div>
    <div id="fig-08-pds" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-08-pds"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.22"></span>低概率</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>高概率</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-08-pds");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-08-pds");
    var l1 = 1, l2 = 1, alpha = 0.55, b1 = 2.2, b2 = 1.4;
    function dlam(d, d1, dM, dbar, lam) {
      return d1 / dbar + Math.pow((d - d1) / (dM - d1), lam) * ((dM - d1) / dbar);
    }
    function gamma(x1, x2) {
      var eta = alpha + b1 * Math.log(x1) + b2 * Math.log(x2);
      return 1 / (1 + Math.exp(-eta));
    }
    function compute() {
      var m = [4, 5, 6], p = [40, 60, 80], res = [];
      for (var i = 0; i < 3; i++) {
        var row = [];
        for (var j = 0; j < 3; j++) {
          row.push(gamma(dlam(m[i], 4, 6, 5, l1), dlam(p[j], 40, 80, 60, l2)));
        }
        res.push(row);
      }
      return res;
    }
    function color(v) {
      var t = (v - 0.3) / (0.85 - 0.3); t = Math.max(0, Math.min(1, t));
      return "color-mix(in srgb, var(--series-1) " + (10 + 58 * t) + "%, transparent)";
    }
    function draw() {
      var chart = new Chart(host, {
        height: 390, xDomain: [3.5, 6.5], yDomain: [20, 100],
        margin: { top: 16, right: 20, bottom: 44, left: 96 },
        xTickValues: [4,5,6], yTickValues: [40,60,80],
        xFormat: function (v) { return "M=" + v; },
        yFormat: function (v) { return "P=" + v; },
        xLabel: "M 药剂量（mg）", yLabel: "紫杉醇（mg/m²）"
      }).setScales([3.5,6.5],[20,100]).axes();
      var g = compute();
      for (var i = 0; i < 3; i++) {
        for (var j = 0; j < 3; j++) {
          var xv = [4,5,6][j], yv = [40,60,80][i];
          chart.rect(xv - .43, yv - 9.5, .86, 19, { color: color(g[i][j]), opacity: .92, radius: 3,
            stroke: "var(--line)", strokeWidth: 1 });
          chart.text(chart.x(xv), chart.y(yv) + 4, g[i][j].toFixed(3), { anchor: "middle", size: 12, weight: 700, color: "var(--ink)" });
        }
      }
      var mid = g[1][1];
      var vals = g.map(function (r) { return r.slice(); }).reduce(function (a,b) { return a.concat(b); }, []);
      out.innerHTML = "当前 $\\lambda_{E,1}=" + l1.toFixed(1) + ", \\lambda_{E,2}=" + l2.toFixed(1) +
        "$：中间格 $(5,60)$ 的 $\\gamma_E(1)=$" + mid.toFixed(3) +
        "；全图范围 " + Math.min.apply(null, vals).toFixed(3) + "–" + Math.max.apply(null, vals).toFixed(3) + "。" +
        "把 λ 调小，中间剂量被推向高端；调大则被推向低端。端点 $(4,40)$ 与 $(6,80)$ 的 γ 不随 λ 改变，因为 PDS 让端点保持普通标准化。" +
        "<br><span class='muted'>α=0.55、β=(2.2,1.4) 是教程为展示形状而选的教学参数；原书 Figure 8.3 只给四组 λ，没有给 α/β。不要用本图数字反推原书结果。</span>";
    }
    function sync() {
      document.getElementById("lam1-08").value = l1;
      document.getElementById("lam2-08").value = l2;
      document.getElementById("lam1-08-out").textContent = l1.toFixed(1);
      document.getElementById("lam2-08-out").textContent = l2.toFixed(1);
    }
    ["lam1-08","lam2-08"].forEach(function (id) {
      document.getElementById(id).addEventListener("input", function () {
        l1 = +document.getElementById("lam1-08").value;
        l2 = +document.getElementById("lam2-08").value;
        sync(); draw();
      });
    });
    var btns = host.parentNode.parentNode.parentNode.querySelectorAll("[data-pds-08]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        var v = b.getAttribute("data-pds-08").split(",");
        l1 = +v[0]; l2 = +v[1];
        Array.prototype.forEach.call(btns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); sync(); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**图 8.5 的读法**：先把 λ 设为 (1,1)，得到接近平面的基准；再把 λ 设为 (0.2,0.5)，中间剂量在两端之间被推向高点，曲面出现隆起；设为 (8,2) 则中间剂量被压向低点。注意 $X$ 轴是 M 药剂量、$Y$ 轴是紫杉醇剂量，两个 λ 各自控制一个方向。原书 Figure 8.3 的四张面板正是用这种方式展示 PDS 的灵活性。

---

### 8.2.5 mTOR 抑制剂试验设计：判据、AR 与运行特性

试验的判定标准基于 **Table 8.7** 的专家效用。

<table>
<caption>Table 8.7（原书）：专家给定的基本结局效用</caption>
<thead>
<tr><th>毒性</th><th>PD</th><th>SD1</th><th>SD2</th><th>CR/PR</th></tr>
</thead>
<tbody>
<tr><td>Mild</td><td>25</td><td>55</td><td>80</td><td>100</td></tr>
<tr><td>Moderate</td><td>20</td><td>35</td><td>70</td><td>90</td></tr>
<tr><td>High</td><td>10</td><td>25</td><td>50</td><td>70</td></tr>
<tr><td>Severe</td><td>0</td><td>10</td><td>25</td><td>40</td></tr>
</tbody>
</table>

这张表与 Table 8.4 的结构相同：同一毒性下，疾病状态越好效用越高；同一疾病状态下，毒性越重效用越低。R 复算确认 4 行、4 列都单调。

**毒性可接受性**。记 $\pi_T^{+}(2\mid d,\theta)=\Pr(Y_T\ge2\mid d,\theta)$，即高或重度毒性的概率。剂量对 $d$ 若

$$
\Pr\{\pi_T^{+}(2\mid d,\theta)>.45\mid\mathcal D_n\}>.90,
\tag{8.12}
$$

则认为 **不可接受地毒**。直观：当前数据下，$d$ 的高/重度毒性概率很可能超过 .45。

**疗效可接受性**。记 $\pi_E^{+}(2\mid d,\theta)=\Pr(Y_E\ge2\mid d,\theta)$，即达到 SD2 或更好的概率。剂量对 $d$ 若

$$
\Pr\{\pi_E^{+}(2\mid d,\theta)<.40\mid\mathcal D_n\}>.90,
\tag{8.13}
$$

则认为 **不可接受地无效**。可接受剂量集

$$
\mathcal A_n=\{d:\ \text{不同时满足 (8.12) 与 (8.13)}\}.
$$

注意 (8.12) 与 (8.13) 的“方向”相反：毒性用“大于上限”，疗效用“小于下限”；两者都用后验概率 >.90 才判死。这是典型的“高置信度才关闭”规则。

**一般 AR**：下一队列按

$$
r_n(d)=\frac{u(d\mid data_n)}{\sum_{d'\in\mathcal A_n}u(d'\mid data_n)}
$$

分配，其中 $u(d\mid data_n)$ 是 $d$ 的后验均值效用。

**两最优 AR**：mTOR 试验只用经验上最好的两个可接受剂量对。令 $d_n^{opt}$ 为后验均值效用最大的可接受剂量，$d_n^{second}$ 为次大者。下一队列：

$$
r_n=\frac{u(d_n^{opt}\mid data_n)}
{u(d_n^{opt}\mid data_n)+u(d_n^{second}\mid data_n)}
\tag{8.14}
$$

接受 $d_n^{opt}$，以 $1-r_n$ 接受 $d_n^{second}$。原书没有给 (8.14) 编号，这里加 (8.14) 只为教程引用方便；正文按公式引用。这个 AR 变体是在比较“只用最好 3 个、4 个或全部可接受剂量”的模拟表现后选定的。

**实施规则**（$N=60$，队列 3）：

1. 第一队列用 $d=(4,60)$。
2. 第一队列之后，每个队列基于 $\mathcal D_n$ 计算后验判据。
3. 若没有任何 $d$ 可接受，停止试验，不选择任何 $d$。
4. 若只有一个 $d$ 可接受，下一队列用该 $d$。
5. 若有两个或更多可接受 $d$，比较 $d_n^{opt}$ 上已治疗患者数与在其他任一可接受剂量上已治疗的最大患者数：
   - **(a)** 差 $\ge3$：用两最优 AR 在 $d_n^{opt}$ 与 $d_n^{second}$ 之间选择；
   - **(b)** 差 $<3$：下一队列直接用 $d_n^{opt}$。

界值 3 来自初步模拟：让设计先“贪心”地在当前最优上积累信息，直到后验 AR 足够可靠，再开始随机化。这个“先贪心、后随机”的结构，是为了避免在小样本早期把患者随机到明显较差的剂量。

**模拟设置**：12 个情景，每个情景用固定的真边际疗效/毒性概率生成数据，**不由设计模型生成**；真关联用相关系数 0.10 的高斯 copula。每个情景重复 3000 次；所有后验量用带 Gibbs 抽样的 MCMC。Table 8.8 给出其中 5 个情景（1、2、3、5、8）的运行特性。每个格子是“真实效用 +（选中%，治疗患者数）”；灰底为不可接受剂量，方框为最高效用。

<table>
<caption>Table 8.8（原书）：GCR-PDS-AO 模型下 mTOR 试验的运行特性。每格为真效用与（选中%，患者数）；灰底 = 不可接受，方框 = 最高效用</caption>
<thead>
<tr><th>情景</th><th>$d_M$</th><th>$d_P=40$</th><th>$d_P=60$</th><th>$d_P=80$</th></tr>
</thead>
<tbody>
<tr><td rowspan="3">1</td><td>4</td>
<td style="outline:3px solid var(--ink);outline-offset:-2px">56.0<br><span class="muted">(32, 9.4)</span></td>
<td>51.8<br><span class="muted">(25, 14.8)</span></td>
<td style="background:var(--surface-2)">48.3<br><span class="muted">(9, 8.4)</span></td></tr>
<tr><td>5</td><td>51.8<br><span class="muted">(15, 7.4)</span></td>
<td style="background:var(--surface-2)">47.2<br><span class="muted">(7, 6.8)</span></td>
<td style="background:var(--surface-2)">44.7<br><span class="muted">(2, 3.2)</span></td></tr>
<tr><td>6</td><td style="background:var(--surface-2)">48.3<br><span class="muted">(8, 6.0)</span></td>
<td style="background:var(--surface-2)">44.7<br><span class="muted">(2, 2.6)</span></td>
<td style="background:var(--surface-2)">39.4<br><span class="muted">(0, 0.9)</span></td></tr>

<tr><td rowspan="3">2</td><td>4</td>
<td style="background:var(--surface-2)">43.2<br><span class="muted">(8, 3.5)</span></td>
<td style="background:var(--surface-2)">44.4<br><span class="muted">(17, 12.2)</span></td>
<td style="background:var(--surface-2)">37.9<br><span class="muted">(3, 5.3)</span></td></tr>
<tr><td>5</td><td style="outline:3px solid var(--ink);outline-offset:-2px">49.7<br><span class="muted">(28, 8.7)</span></td>
<td>46.8<br><span class="muted">(24, 10.5)</span></td>
<td style="background:var(--surface-2)">38.9<br><span class="muted">(2, 5.2)</span></td></tr>
<tr><td>6</td><td>45.5<br><span class="muted">(10, 6.7)</span></td>
<td style="background:var(--surface-2)">39.7<br><span class="muted">(5, 5.6)</span></td>
<td style="background:var(--surface-2)">33.6<br><span class="muted">(0, 1.7)</span></td></tr>

<tr><td rowspan="3">3</td><td>4</td>
<td style="background:var(--surface-2)">38.8<br><span class="muted">(1, 1.0)</span></td>
<td style="background:var(--surface-2)">37.9<br><span class="muted">(2, 7.9)</span></td>
<td style="background:var(--surface-2)">34.5<br><span class="muted">(1, 3.2)</span></td></tr>
<tr><td>5</td><td>46.7<br><span class="muted">(16, 6.5)</span></td>
<td>45.3<br><span class="muted">(19, 9.0)</span></td>
<td style="background:var(--surface-2)">40.8<br><span class="muted">(6, 7.2)</span></td></tr>
<tr><td>6</td><td style="outline:3px solid var(--ink);outline-offset:-2px">49.7<br><span class="muted">(25, 8.7)</span></td>
<td>47.2<br><span class="muted">(22, 9.8)</span></td>
<td style="background:var(--surface-2)">42.7<br><span class="muted">(5, 5.9)</span></td></tr>

<tr><td rowspan="3">5</td><td>4</td>
<td style="background:var(--surface-2)">30.4<br><span class="muted">(1, 1.5)</span></td>
<td>44.4<br><span class="muted">(16, 12.1)</span></td>
<td>44.2<br><span class="muted">(12, 7.4)</span></td></tr>
<tr><td>5</td><td>44.4<br><span class="muted">(9, 4.7)</span></td>
<td style="outline:3px solid var(--ink);outline-offset:-2px">51.3<br><span class="muted">(36, 12.2)</span></td>
<td>43.0<br><span class="muted">(7, 7.6)</span></td></tr>
<tr><td>6</td><td>44.2<br><span class="muted">(8, 4.6)</span></td>
<td>43.0<br><span class="muted">(7, 6.9)</span></td>
<td>39.1<br><span class="muted">(1, 2.6)</span></td></tr>

<tr><td rowspan="3">8</td><td>4</td>
<td style="background:var(--surface-2)">33.8<br><span class="muted">(1, 0.8)</span></td>
<td>45.4<br><span class="muted">(9, 10.0)</span></td>
<td>48.2<br><span class="muted">(15, 7.6)</span></td></tr>
<tr><td>5</td><td style="background:var(--surface-2)">37.2<br><span class="muted">(2, 2.6)</span></td>
<td>48,9<br><span class="muted">(21, 9.7)</span></td>
<td style="outline:3px solid var(--ink);outline-offset:-2px">53.2<br><span class="muted">(33, 12.6)</span></td></tr>
<tr><td>6</td><td>41.3<br><span class="muted">(3, 2.5)</span></td>
<td style="background:var(--surface-2)">45.9<br><span class="muted">(9, 6.2)</span></td>
<td style="background:var(--surface-2)">45.6<br><span class="muted">(6, 7.9)</span></td></tr>
</tbody>
</table>

**表内检查**：

- 情景 1 的选中率之和为 100，患者数之和 59.5；情景 2 为 97/59.4；情景 3 为 97/59.2；情景 5 为 97/59.6；情景 8 为 99/59.9。原表没有列 None，患者总数也不是 60；这些差额来自早期停止、未选中或四舍五入，原表未解释（问题 82）。
- 情景 8 的 $(d_M,d_P)=(5,60)$ 处印成 **`48,9`**，按上下文与同行数字应为 **48.9**；教程表照录原样，在图 8.6 中按 48.9 处理（问题 81）。
- 灰底不是“效用低”的意思，而是“不可接受”：例如情景 2 的 $(4,60)$ 效用 44.4 仍被灰掉，因为它越过毒性/疗效判据。读表时先看灰底，再看效用。
- 方框只标最高效用，不一定等于最终选中率最高的格子；例如情景 1 的 $(4,40)$ 效用最高 56.0，但选中率 32%，而 $(5,60)$ 选中率只有 25%。这说明“真实最优”与“设计选中”不是同一件事。

```html
<div class="viz" data-viz id="viz-08-mtor">
  <div class="viz-head">
    <p class="viz-title">图 8.6（教程重画原书 Table 8.8）　mTOR 试验的 3×3 效用网格</p>
    <p class="viz-sub">每格显示真效用与（选中%，患者数）。灰底 = 原书标为不可接受；黑框 = 该情景最高效用。数值逐格来自 Table 8.8（情景 8 的 48,9 按 48.9 显示）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:330px">
        <label>情景</label>
        <div style="display:flex;gap:8px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-mtor-08="1">1</button>
          <button class="btn" data-mtor-08="2">2</button>
          <button class="btn" data-mtor-08="3">3</button>
          <button class="btn" data-mtor-08="5">5</button>
          <button class="btn" data-mtor-08="8">8</button>
        </div>
      </div>
    </div>
    <div id="fig-08-mtor" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-08-mtor"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.22"></span>低效用</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>高效用</span>
      <span class="item"><span class="swatch" style="background:var(--surface-2)"></span>不可接受</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-08-mtor");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-08-mtor");
    var scenario = 1;
    var data = {
      1: { u: [[56.0,51.8,48.3],[51.8,47.2,44.7],[48.3,44.7,39.4]],
           s: [[32,25,9],[15,7,2],[8,2,0]], n: [[9.4,14.8,8.4],[7.4,6.8,3.2],[6.0,2.6,0.9]],
           gray: [[0,0,1],[0,1,1],[1,1,1]] },
      2: { u: [[43.2,44.4,37.9],[49.7,46.8,38.9],[45.5,39.7,33.6]],
           s: [[8,17,3],[28,24,2],[10,5,0]], n: [[3.5,12.2,5.3],[8.7,10.5,5.2],[6.7,5.6,1.7]],
           gray: [[1,1,1],[0,0,1],[0,1,1]] },
      3: { u: [[38.8,37.9,34.5],[46.7,45.3,40.8],[49.7,47.2,42.7]],
           s: [[1,2,1],[16,19,6],[25,22,5]], n: [[1.0,7.9,3.2],[6.5,9.0,7.2],[8.7,9.8,5.9]],
           gray: [[1,1,1],[0,0,1],[0,0,1]] },
      5: { u: [[30.4,44.4,44.2],[44.4,51.3,43.0],[44.2,43.0,39.1]],
           s: [[1,16,12],[9,36,7],[8,7,1]], n: [[1.5,12.1,7.4],[4.7,12.2,7.6],[4.6,6.9,2.6]],
           gray: [[1,0,0],[0,0,0],[0,0,0]] },
      8: { u: [[33.8,45.4,48.2],[37.2,48.9,53.2],[41.3,45.9,45.6]],
           s: [[1,9,15],[2,21,33],[3,9,6]], n: [[0.8,10.0,7.6],[2.6,9.7,12.6],[2.5,6.2,7.9]],
           gray: [[1,0,0],[1,0,0],[0,1,1]] }
    };
    function color(v) {
      var t = (v - 30) / (56 - 30); t = Math.max(0, Math.min(1, t));
      return "color-mix(in srgb, var(--series-1) " + (10 + 55 * t) + "%, transparent)";
    }
    function draw() {
      var d = data[scenario];
      var chart = new Chart(host, {
        height: 430, xDomain: [25, 95], yDomain: [3.5, 6.5],
        margin: { top: 16, right: 20, bottom: 44, left: 86 },
        xTickValues: [40,60,80], yTickValues: [4,5,6],
        xFormat: function (v) { return "P=" + v; },
        yFormat: function (v) { return "M=" + v; },
        xLabel: "紫杉醇剂量（mg/m²）", yLabel: "M 药剂量（mg）"
      }).setScales([25,95],[3.5,6.5]).axes();
      var maxv = Math.max.apply(null, d.u.map(function (r) { return Math.max.apply(null, r); }));
      for (var r = 0; r < 3; r++) {
        for (var c = 0; c < 3; c++) {
          var xv = [40,60,80][c], yv = 4 + r;
          var isGray = d.gray[r][c] === 1, isMax = d.u[r][c] === maxv;
          chart.rect(xv - 9, yv - .38, 18, .76, {
            color: isGray ? "var(--surface-2)" : color(d.u[r][c]), opacity: .95, radius: 3,
            stroke: isMax ? "var(--ink)" : "var(--line)", strokeWidth: isMax ? 3 : 1
          });
          chart.text(chart.x(xv), chart.y(yv + .18), d.u[r][c].toFixed(1), {
            anchor: "middle", size: 16, weight: 700, color: isGray ? "var(--muted)" : "var(--ink)"
          });
          chart.text(chart.x(xv), chart.y(yv - .16), "(" + d.s[r][c] + "%, " + d.n[r][c].toFixed(1) + ")", {
            anchor: "middle", size: 9.5, color: isGray ? "var(--muted)" : "var(--ink-2)"
          });
        }
      }
      var allU = d.u.map(function (r) { return r.slice(); }).reduce(function (a,b) { return a.concat(b); }, []);
      var selSum = d.s.map(function (r) { return r.reduce(function (a,b) { return a+b; },0); }).reduce(function(a,b){return a+b;},0);
      var patSum = d.n.map(function (r) { return r.reduce(function (a,b) { return a+b; },0); }).reduce(function(a,b){return a+b;},0);
      var grayCount = d.gray.map(function (r) { return r.reduce(function (a,b) { return a+b; },0); }).reduce(function(a,b){return a+b;},0);
      out.innerHTML = "<strong>情景 " + scenario + "：</strong>最高真效用 " + maxv.toFixed(1) +
        "；选中率合计 " + selSum + "%，患者数合计 " + patSum.toFixed(1) +
        "；不可接受格 " + grayCount + " 个。灰底格即使效用不低，也因越过 (8.12) 或 (8.13) 而不参与选择。" +
        "<br><span class='muted'>原表情景 8 的 (5,60) 印作 48,9；本图按 48.9 显示并保留原表问题记录。</span>";
    }
    var btns = host.parentNode.parentNode.parentNode.querySelectorAll("[data-mtor-08]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        scenario = +b.getAttribute("data-mtor-08");
        Array.prototype.forEach.call(btns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**Table 8.9** 比较 PDS 模型与传统乘性剂量–剂量交互模型在 12 个情景下的运行特性。PDS 侧的 $d^{opt}$ 与 $R_{\text{select}}$ 来自 GCR-PDS-AO；乘性侧令所有 $\lambda_{k,a}=1$，并在每个线性项加入传统交互项。

<table>
<caption>Table 8.9（原书）：备选剂量–结局模型的比较。情景 10 的三个可接受剂量 $d=(6,40),(5,60),(4,80)$ 都有最大真效用 51.4；情景 11、12 无可接受剂量</caption>
<thead>
<tr><th rowspan="2">情景</th><th rowspan="2">$d^{opt}$</th><th colspan="3">参数化标准化剂量</th><th colspan="3">乘性剂量–剂量交互</th></tr>
<tr><th>$R_{\text{select}}$</th><th>$R_{\text{treat}}$</th><th>% None</th><th>$R_{\text{select}}$</th><th>$R_{\text{treat}}$</th><th>% None</th></tr>
</thead>
<tbody>
<tr><td>1</td><td>(4,40)</td><td>76</td><td>65</td><td>2</td><td>83</td><td>69</td><td>1</td></tr>
<tr><td>2</td><td>(5,40)</td><td>77</td><td>63</td><td>2</td><td>67</td><td>60</td><td>3</td></tr>
<tr><td>3</td><td>(6,40)</td><td>77</td><td>62</td><td>3</td><td>80</td><td>62</td><td>4</td></tr>
<tr><td>4</td><td>(4,60)</td><td>80</td><td>69</td><td>2</td><td>69</td><td>65</td><td>2</td></tr>
<tr><td>5</td><td>(5,60)</td><td>77</td><td>69</td><td>1</td><td>65</td><td>63</td><td>1</td></tr>
<tr><td>6</td><td>(6,60)</td><td>78</td><td>67</td><td>7</td><td>69</td><td>64</td><td>6</td></tr>
<tr><td>7</td><td>(4,80)</td><td>78</td><td>70</td><td>2</td><td>84</td><td>73</td><td>2</td></tr>
<tr><td>8</td><td>(5,80)</td><td>78</td><td>70</td><td>1</td><td>68</td><td>68</td><td>1</td></tr>
<tr><td>9</td><td>(6,80)</td><td>78</td><td>67</td><td>2</td><td>87</td><td>68</td><td>2</td></tr>
<tr><td>10</td><td>Three</td><td>89</td><td>85</td><td>0</td><td>92</td><td>86</td><td>0</td></tr>
<tr><td>11</td><td>None</td><td>–</td><td>79</td><td>95</td><td>–</td><td>80</td><td>91</td></tr>
<tr><td>12</td><td>None</td><td>–</td><td>67</td><td>96</td><td>–</td><td>68</td><td>94</td></tr>
</tbody>
</table>

**读表**：

- 在 $d^{opt}$ 是**中间剂量对**的五个情景 {2,4,5,6,8}，PDS 的 $R_{\text{select}}$ 比乘性模型高 9–12 个百分点：$77-67=10$、$80-69=11$、$77-65=12$、$78-69=9$、$78-68=10$。这正是 PDS 的设计目的：给中间剂量更灵活的形状。
- 在 $d^{opt}$ 位于**角点**的四个情景 {1,3,7,9}，乘性模型反而高 3–9 个百分点：$83-76=7$、$80-77=3$、$84-78=6$、$87-78=9$。PDS 不是全面占优，它用角点情景的小损失换中间情景的大收益。
- $R_{\text{treat}}$ 的差异小得多：PDS 侧的 $R_{\text{treat}}$ 在 62–85，乘性侧 60–86。原因是两种设计都会把大量患者放在高效用区域，只是“最终选中”的精度不同。
- 情景 10 有三个并列最优可接受剂量，$R_{\text{select}}$ 89 vs 92；此时“选对其中一个”比“选唯一最优”容易。
- 情景 11/12 没有可接受剂量：$R_{\text{select}}$ 印“–”，$R_{\text{treat}}$ 仍有 79/67 与 80/68。**这些患者是在试验早期、尚未判定“无安全剂量”之前接受治疗的**；$R_{\text{treat}}$ 不是“选了不存在的剂量”，而是“在停止前被治疗的患者比例/效用口径”。原书没有给 $R_{\text{treat}}$ 的精确定义，读表时不要把它当成“选中率”（问题 83）。
- % None 在两模型下都高（95/96 vs 91/94），说明“没有可接受剂量时正确停止”是主要成功标准。

**样本量敏感性**：原书对 $N=30$ 到 300 做了研究。情景 1：

| $N$ | 30 | 60 | 300 |
|---|---|---|---|
| $R_{\text{select}}$ | 67 | 76 | 95 |
| $R_{\text{treat}}$ | 61 | 76 | 78 |

其他有可接受剂量的情景也呈同样趋势。Figure 8.4 画 $N=60,120,240$ 的 $R_{\text{select}}$。

```html
<div class="viz" data-viz id="viz-08-rsens">
  <div class="viz-head">
    <p class="viz-title">图 8.7（教程重画原书 Figure 8.4）　$R_{\text{select}}$ 对样本量 $N$ 的敏感性</p>
    <p class="viz-sub">9 个情景 × N=60/120/240 的分组柱。柱高为按原图目测的近似值（±1–2 个百分点），不是原书数值表；原书正文只给情景 1 的精确 67/76/95（N=30/60/300）。</p>
  </div>
  <div class="viz-body">
    <div id="fig-08-rsens" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-08-rsens"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>N=60</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>N=120</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>N=240</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-08-rsens");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-08-rsens");
    var vals = {
      60:  [76,77,80,78,78,78,81,78,80],
      120: [84,84,87,85,84,85,88,82,87],
      240: [92,91,93,88,89,92,94,87,95]
    };
    var chart = new Chart(host, {
      height: 380, xDomain: [0.3, 9.7], yDomain: [50, 100],
      xTickValues: [1,2,3,4,5,6,7,8,9],
      xFormat: function (v) { return "S" + v; },
      yTicks: 5, xLabel: "情景", yLabel: "$R_{\\text{select}}$（%）"
    }).setScales([0.3,9.7],[50,100]).axes();
    var series = [
      { n: 60, color: "var(--series-1)", dx: -0.27 },
      { n: 120, color: "var(--series-2)", dx: 0 },
      { n: 240, color: "var(--series-3)", dx: 0.27 }
    ];
    series.forEach(function (s) {
      for (var i = 0; i < 9; i++) {
        chart.rect(i + 1 + s.dx - .12, 50, .24, vals[s.n][i] - 50, { color: s.color, opacity: .9, radius: 2 });
      }
    });
    out.innerHTML = "柱高（目测近似）：<br>" +
      "N=60：" + vals[60].join(", ") + "<br>" +
      "N=120：" + vals[120].join(", ") + "<br>" +
      "N=240：" + vals[240].join(", ") + "<br>" +
      "原书精确补充：情景 1 在 N=30/60/300 时 $R_{\\text{select}}$=67/76/95。$N=60$ 在多数情景达不到 80；要到 80 约需 N=90，到 90 约需 N=200–240。<br>" +
      "<span class='muted'>本图只重画趋势，不重新模拟；柱高不能用于逐点复算。</span>";
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图最重要的结论不是“样本量越大越好”**，而是：60 例的 Ⅰ–Ⅱ 联合试验在 9 个剂量对、16 种结局的设定下，$R_{\text{select}}$ 通常只有 76–81；要稳定到 90 需要 200–240 例。原书直言，这在当前肿瘤学 Ⅰ–Ⅱ 期试验中很少可行。因此，若 $d^{opt}$ 对后续 Ⅲ 期至关重要，应该重新考虑样本量，而不是只在模型上做文章。

---

### 8.2.6 备选模型：PO 与混合交互

#### 8.2.6.1 比例优势（PO）模型

GCR 对**条件概率** $\gamma_k(y)$ 建模，因此截距 $\alpha_{k,1},\dots,\alpha_{k,L_k}$ 不需要次序约束。备选的 **PO 模型**直接对无条件累积概率建模：

$$
\pi_k^{+}(y\mid x^\lambda_k,\theta_k)
=
g^{-1}\{\alpha_{k,y}+\beta_{k,y,1}x^\lambda_{k,1,j}+\beta_{k,y,2}x^\lambda_{k,2,l}\},
\qquad y=1,\dots,L_k,
$$

其中 $g$ 为 AO 链接。由于 $\pi_k^{+}(1)\ge\pi_k^{+}(2)\ge\cdots$，必须有

$$
\alpha_{k,1}>\alpha_{k,2}>\cdots>\alpha_{k,L_k}.
$$

这就是 PO 模型（McCullagh, 1980）的推广。它的解释更直接：$x$ 增加时，累积概率通过同一个斜率移动；但 MCMC 必须在**受约束的参数空间**里采样，$L_k=3$ 时每个结局有两组不等式，两个结局共四个约束；数据少时约束会把后验推到边界，计算很不稳定。

**这不是“GCR 更好”的绝对结论**，而是计算与解释的权衡：GCR 牺牲了“累积概率的简单线性解释”，换来无约束的 MCMC。若样本量很大、研究者更看重 PO 的简洁解释，PO 仍然可用。

#### 8.2.6.2 混合交互模型

另一个自然的问题是：在 PDS 模型上再加一个传统乘性交互项，会不会更好？线性项变为

$$
\eta_k(y_k,x^\lambda_k,\theta_k)
=
\alpha_{k,y_k}
+
\beta_{k,y_k,1}x^\lambda_{k,1,j}
+
\beta_{k,y_k,2}x^\lambda_{k,2,l}
+
\beta_{k,12}x^\lambda_{k,1,j}x^\lambda_{k,2,l}.
$$

参数从 25 增至 27（$k=E,T$ 各一个 $\beta_{k,12}$）。这是“PDS + 乘性交互”的混合模型。

模拟结果：与不含交互项的 PDS 模型相比，混合模型在 8 个情景中 $R_{\text{select}}$ 小 1–3 个百分点，在 2 个情景中大 1–3 个百分点，错误提前停止的概率略大。**平均而言更差**。原书的解释是：PDS 已经通过四个 λ 给了中间剂量足够的形状灵活性；再乘一个交互项，等于在 60 例的小样本上多估两个参数，方差增大，反而不如简约模型。

这给出一个一般教训：**模型复杂度不是越高越好，尤其当样本量固定、决策目标是选中概率而不是拟合优度时。** 增加参数可能改善拟合，却降低决策可靠性。

### 8.3 本章总结

#### 8.3.1 二元 vs 有序：两条路线的对照

| 维度 | 8.1 二元设计 | 8.2 有序设计 |
|---|---|---|
| 结局 | $Y_E,Y_T\in\{0,1\}$ | $Y_E,Y_T\in\{0,\dots,L\}$ |
| 毒性模型 | copula 型 (8.1)，3 个参数 | GCR-GAO，每结局 10 个参数；GCR-PDS-AO，25 个 |
| 疗效模型 | 层次 Beta (8.2) | 边际 GCR + copula |
| 剂量对 | 6 个（黑色素瘤） | 9 个（mTOR） |
| 决策 | 安全集 $\mathcal A$ + MRAR | 效用 $u(d)$ + 可接受性 (8.12)/(8.13) + 两最优 AR |
| 样本量 | 80（20 + 60） | 60（20 队列 × 3） |
| 关键运行特性 | 选中率、患者数 | $R_{\text{select}},R_{\text{treat}}$、% None |
| 主要风险 | 二元压缩信息 | 参数多、MCMC 复杂、样本量不足 |

#### 8.3.2 五个可迁移的教训

1. **二维剂量对没有全序**。任何“沿一条线升降”的规则都必须在相邻格上定义，并显式处理 $(j,l)$ 与 $(j',l')$ 的不可比性。
2. **边际 + copula 是小样本联合建模的常用折中**。它把“每个格子的联合概率”压成“两个边际 + 一个关联参数”，代价是关联形式受限（Gaussian 或 FGM）。
3. **效用把多水平结局变成一维排序**，但效用的先验/专家来源必须透明；同一张表在不同临床团队可能不同。
4. **AR 的核心是不确定性，不是点估计**。FRAR 的固定参照会产生弱组下限；MRAR 通过移动参照与逐个分配修正。两最优 AR 则是“只比较最好的两个”，避免把概率摊给明显较差的剂量。
5. **运行特性必须看多个指标**。$R_{\text{select}}$ 高不代表 $R_{\text{treat}}$ 高；% None 高可能是“正确停止”，也可能是“过度保守”。原书的模拟用真概率生成数据，不由设计模型生成，这一点是评估设计而非评估拟合的关键。

#### 8.3.3 本章没有解决的问题

- 两药以上的联合：三药、四药的剂量组合数量爆炸，本章只处理两药。
- 迟发疗效/毒性：本章假设 42 天内可评定；若更长，需要组序贯或延迟校正。
- 患者异质性：本章没有协变量；第 7 章的协变量方法可以接入，但二维网格上的协变量交互会更复杂。
- 最优剂量对的“临床可执行性”：效用最优不一定意味着两药都能在临床上方便地联合给药（例如输液时间、毒性叠加）。
- 模型一致性：原书用模拟验证“N 足够大时 $R_{\text{select}}\to100$”，但没有给出正式的一致性定理；这是经验性验证。

---

## 案例

### 案例 8.1　黑色素瘤联合试验：从 20 例阶段 I 到 60 例 MRAR

**背景**：地西他滨（A，3 剂量）+ 重组干扰素衍生物（B，2 剂量），6 个剂量对；毒性上限 .33，疗效下限 .2；N=80。

**阶段 I（20 例）**：

- 起始 $(1,1)$；
- 按 (i)/(ii)/(iii) 规则在相邻格移动；
- 用 $\Pr(\pi_T<.33\mid\mathcal D)$ 与 $c_e=.8,c_d=.45$ 决定升/降/停；
- 结束时用 $p_T=.45$ 得到 $\mathcal A$。原书报告的可接受集通常包含 4–5 个剂量对（Table 8.2 的方框与正文有 4/5 的分歧）。

**阶段 II（60 例）**：

- 三个剂量对 $(1,1),(2,1),(1,2)$ 进入 MRAR；
- 每例后更新 $\Pr(\pi_{E,s}>\bar\pi_E)$，按移动参照逐个分配；
- $(2,1)$ 的分配概率先降后升，$(1,2)$ 先升后降，$(1,1)$ 持续下降；
- 最终 $(2,1)$ 被选中，估计有效率 .36。

**可以学到的决策点**：

1. 阶段 I 的可接受集不是“一个点”，而是为阶段 II 保留多个候选；这避免了在 20 例时过早锁定。
2. MRAR 不是“按后验均值比例分配”；它用后验概率，因此早期不确定性大时分配更分散，后期数据集中后才向优势组集中。
3. 最终选择的是“最可取”，不是“统计显著最优”；原书没有做正式检验，这是 Ⅰ–Ⅱ 期设计的常态。

### 案例 8.2　mTOR 三药联合：9 个剂量对与 60 例的取舍

**背景**：M（4/5/6 mg）+ 紫杉醇（40/60/80 mg/m²）+ 固定卡铂；$Y_E$ 四水平（PD/SD1/SD2/PR-CR），$Y_T$ 四水平（轻/中/高/重）；N=60，20 队列 × 3，起始 $(4,60)$。

**模型**：GCR-PDS-AO + FGM copula；25 个参数；先验 $\overline{ESS}=.09$。

**判据**：

- 毒性：$\Pr\{\pi_T^{+}(2)>.45\mid\mathcal D\}>.90$ → 不可接受；
- 疗效：$\Pr\{\pi_E^{+}(2)<.40\mid\mathcal D\}>.90$ → 不可接受；
- $\mathcal A_n$ 为同时不满足两者的剂量对。

**分配**：

- 若 $\mathcal A_n$ 空，停止；
- 若只有一个，直接用它；
- 若多个，比较 $d^{opt}$ 与其他剂量的患者数差：$\ge3$ 用两最优 AR，$<3$ 直接贪心用 $d^{opt}$。

**模拟读出的三个事实**：

1. 情景 2 的最优 $(5,40)$ 真效用 49.7，选中 28%；次优 $(5,60)$ 46.8，选中 24%；两最优 AR 把大部分患者放在这两格，避免摊到 $(4,40)$ 的 43.2。
2. 情景 5 的最优 $(5,60)$ 真效用 51.3，选中 36%；$(4,40)$ 只有 30.4 且不可接受，灰掉后不参与分配——**灰底不是按效用排序，而是按安全性/有效性判据**。
3. 60 例的 $R_{\text{select}}$ 多为 76–81，要到 90 需 200–240 例；这是本章最现实的限制。

---

## R 复算

脚本 `code/chapter-08.R` 用 base R 复算本章可独立验证的算术：Table 8.1 的行和与目标、Table 8.2 的转录、Table 8.3 的单调性、Table 8.4/8.7 的效用单调性、Table 8.5 的行和与相关、Table 8.8 的行和、Table 8.9 的差值、MRAR 的数值示例、GCR-GAO 的概率示例、PDS 的端点性质。**没有模拟自适应试验，没有拟合 GCR-GAO/GCR-PDS-AO，没有跑 MCMC**；因此 Table 8.1/8.2/8.5/8.8/8.9 的数值是原书报告值，不是本脚本重跑结果。

以下为 2026-11-14 在 R 4.6.0 下的实际运行输出（exit 0），原样粘贴：

```text
R version: R version 4.6.0 (2026-04-24) 

== 1. Table 8.1 arithmetic and target dose pairs ==

S1: selection sum 98.0, patients sum 78.9
  target (A,B): (3,1); true eff 0.5; selection 42.8; patients 18.0

S2: selection sum 94.8, patients sum 77.5
  target (A,B): (2,2); true eff 0.4; selection 44.5; patients 21.2

S3: selection sum 97.5, patients sum 78.5
  target (A,B): (3,2); true eff 0.5; selection 67.1; patients 31.3

S4: selection sum 95.1, patients sum 77.1
  target (A,B): (2,1); true eff 0.4; selection 46.2; patients 22.3

== 2. Table 8.2 transcription checks ==
S1: six percentages 97.8 98.1 95.2 98.0 67.9 91.9; Sbar 5.4; min 67.9 max 98.1
S2: six percentages 97.9 98.8 92.2 98.2 38.2 72.6; Sbar 4.9; min 38.2 max 98.8
S3: six percentages 99.6 99.7 99.0 99.7 91.8 98.3; Sbar 5.9; min 91.8 max 99.7
S4: six percentages 93.3 96.5 75.9 94.9 14.6 52.1; Sbar 4.2; min 14.6 max 96.5
Scenario 1 text says 5 true admissible doses; the printed box appears to
 enclose four cells (97.8, 95.2, 98.1, 98.0). The transcription is kept;
 the count/box mismatch is recorded as an issue.

== 3. Table 8.3 prior means ==
T rows (d2=1,2,3), pairs (pi1,pi2):
     [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8]
[1,] 0.70 0.02 0.70 0.03 0.70 0.04 0.70 0.06
[2,] 0.80 0.04 0.80 0.05 0.80 0.06 0.80 0.08
[3,] 0.85 0.10 0.85 0.11 0.85 0.12 0.82 0.15
  pi1 range 0.70-0.85; pi2 range 0.02-0.15
  monotone in d1 within each d2 row?  FALSE 
E rows (d2=1,2,3), pairs (pi1,pi2):
     [,1] [,2] [,3] [,4] [,5] [,6] [,7] [,8]
[1,] 0.45 0.25 0.45 0.25 0.50 0.27 0.55 0.30
[2,] 0.50 0.33 0.50 0.33 0.55 0.35 0.60 0.38
[3,] 0.50 0.33 0.50 0.33 0.55 0.35 0.60 0.38
  pi1 range 0.45-0.60; pi2 range 0.25-0.38
  monotone in d1 within each d2 row?  TRUE 

== 4. Table 8.4 and Table 8.7 utilities ==
     YE=0 YE=1 YE=2
YT=0   25   76  100
YT=1   10   60   82
YT=2    2   40   52
  monotone increasing in YE within each YT row?  TRUE 
  monotone decreasing in YT within each YE column?  TRUE 
         PD SD1 SD2 CR/PR
Mild     25  55  80   100
Moderate 20  35  70    90
High     10  25  50    70
Severe    0  10  25    40
  monotone in disease status within each toxicity row?  TRUE 
  monotone decreasing with toxicity within each disease column?  TRUE 

== 5. Table 8.5 arithmetic ==

S1: %Sel sum 99; max u 67.4 at 2 4; Rselect 0.71
  cor(u, %Sel) 0.870
  %Sel sum for u >= max-10: 95

S2: %Sel sum 99; max u 65.8 at 2 2; Rselect 0.81
  cor(u, %Sel) 0.938
  %Sel sum for u >= max-10: 78

S3: %Sel sum 101; max u 64.9 at 1 4; Rselect 0.85
  cor(u, %Sel) 0.812
  %Sel sum for u >= max-10: 96

S4: %Sel sum 99; max u 73.9 at 3 1; Rselect 0.78
  cor(u, %Sel) 0.652
  %Sel sum for u >= max-10: 63

== 6. Table 8.6 toxicity-level mapping ==
  19 toxicity categories; overall YT = max of individual grades.
  Mild=grade1, Moderate=grade2, High=grade3, Severe=grade4/5 mapping;
   anemia/thrombocytopenia/neutropenia use grade 3/4 as Mild/Moderate.

== 7. Table 8.8 arithmetic ==

S1: %Sel sum 100; patients sum 59.5; max u 56.0
  max u cells (row=dM 4,5,6; col=dP 40,60,80): 1 1
  number of gray/unacceptable cells in Table 8.8: see lecture; table arithmetic only.

S2: %Sel sum 97; patients sum 59.4; max u 49.7
  max u cells (row=dM 4,5,6; col=dP 40,60,80): 2 1
  number of gray/unacceptable cells in Table 8.8: see lecture; table arithmetic only.

S3: %Sel sum 97; patients sum 59.2; max u 49.7
  max u cells (row=dM 4,5,6; col=dP 40,60,80): 3 1
  number of gray/unacceptable cells in Table 8.8: see lecture; table arithmetic only.

S5: %Sel sum 97; patients sum 59.6; max u 51.3
  max u cells (row=dM 4,5,6; col=dP 40,60,80): 2 2
  number of gray/unacceptable cells in Table 8.8: see lecture; table arithmetic only.

S8: %Sel sum 99; patients sum 59.9; max u 53.2
  max u cells (row=dM 4,5,6; col=dP 40,60,80): 2 3
  number of gray/unacceptable cells in Table 8.8: see lecture; table arithmetic only.

== 8. Table 8.9 comparisons ==
Sc   dopt     PDS_Rs PDS_Rt  PDS_N   M_Rs   M_Rt    M_N
1    (4,40)       76     65      2     83     69      1
2    (5,40)       77     63      2     67     60      3
3    (6,40)       77     62      3     80     62      4
4    (4,60)       80     69      2     69     65      2
5    (5,60)       77     69      1     65     63      1
6    (6,60)       78     67      7     69     64      6
7    (4,80)       78     70      2     84     73      2
8    (5,80)       78     70      1     68     68      1
9    (6,80)       78     67      2     87     68      2
10   Three        89     85      0     92     86      0
11   None          -     79     95      -     80     91
12   None          -     67     96      -     68     94

Differences PDS - multiplicative, Rselect: -7 10 -3 11 12 9 -6 10 -9 -3 NA NA
Middle-dose scenarios 2,4,5,6,8: PDS is higher by 9 to 12 points.
Corner scenarios 1,3,7,9: PDS is lower by 3 to 9 points.
Rtreat differences are smaller; %None is generally higher under PDS.

== 9. MRAR one-by-one allocation (teaching example) ==
posterior means 0.201 0.419 0.551; sds 0.081 0.119 0.150
  remaining arms 1,2,3; reference 0.390; R 0.010 0.598 0.857; assign arm 1 weight 0.0070
  remaining arms 2,3; reference 0.485; R 0.288 0.671; assign arm 2 weight 0.2981
  remaining arms 3; reference 0.551; R 0.497; assign arm 3 weight 0.6949
MRAR weights: 0.0070 0.2981 0.6949 (sum 1.0000)
FRAR R: 0.5000 0.9346 0.9786; weights 0.2072 0.3873 0.4055
FRAR gives arm 1 a fixed floor; MRAR removes the weakest arm first.

== 10. GCR-GAO ordinal probability example (teaching values) ==
eta1 0.80 eta2 0.60 -> gamma1 0.6900 gamma2 0.6457
marginal: P(Y=0) 0.3100, P(Y=1) 0.2445, P(Y=2) 0.4455, sum 1.0000
Under GCR, pi(0)=1-gamma(1), pi(1)=(1-gamma(2))*gamma(1), pi(2)=gamma(1)*gamma(2).

== 11. PDS formula: endpoints anchored, middle doses shifted ==
lambda  0.2: d^lambda 0.8000 1.1482 1.2000; x=log(d^lambda) -0.2231 0.1382 0.1823
lambda  0.5: d^lambda 0.8000 1.0828 1.2000; x=log(d^lambda) -0.2231 0.0796 0.1823
lambda  1.0: d^lambda 0.8000 1.0000 1.2000; x=log(d^lambda) -0.2231 0.0000 0.1823
lambda  2.0: d^lambda 0.8000 0.9000 1.2000; x=log(d^lambda) -0.2231 -0.1054 0.1823
lambda  8.0: d^lambda 0.8000 0.8016 1.2000; x=log(d^lambda) -0.2231 -0.2212 0.1823
Endpoints 4/5=.8 and 6/5=1.2 are invariant; only the middle dose moves.
lambda<1 shifts the middle dose up; lambda>1 shifts it down.

Done. No adaptive trial was simulated; no GCR-GAO or GCR-PDS-AO model was fitted; no MCMC was run. Figure 8.2/8.4 readings are visual approximations and are labelled as such in the lecture.
```

**复算说明**：

- MRAR 示例使用后验均值 .201/.419/.551、sd .081/.119/.150；这是**教学构造**，不是黑色素瘤试验的后验。输出显示 MRAR 权重 .0070/.2981/.6949，FRAR 权重 .2072/.3873/.4055——FRAR 给第 1 组 .2072 的下限，MRAR 只给 .0070。
- GCR-GAO 示例的 $\eta_1=.80,\eta_2=.60$ 与 λ、γ 取值是**教学构造**；输出 $\gamma_1=.6900,\gamma_2=.6457$，边际 .3100/.2445/.4455。
- PDS 示例用剂量 $4,5,6$、$\bar d=5$；端点在所有 λ 下都是 .8/1.2，只有中间从 1 变为 1.1482（λ=.2）或 .8016（λ=8）。
- 本脚本**没有**验证 Table 8.1/8.2/8.5/8.8/8.9 的生成机制；这些表的运行特性依赖原书的模拟程序（U2OET 或作者内部代码），本机没有该程序，无法重跑。所有表格数值均按原书转录，算术检查只覆盖行和、极值、差值与单调性。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 8.1　MRAR 的逐个分配</div>
<p>三组疗效后验均值分别为 .20、.42、.55，共同 sd=.12（正态近似）。请按 MRAR 算法手算第一轮参照、$R_s$、最小 $R_s$ 的组与权重，并说明为什么第 1 组先被移出。</p>
<details><summary>展开答案</summary>
<div><p>第一轮参照 $=(.20+.42+.55)/3=.39$。$R_1=\Pr(\pi_1>.39)=1-\Phi((.39-.20)/.12)=1-\Phi(1.583)\approx.057$；$R_2=1-\Phi((.39-.42)/.12)=1-\Phi(-.25)\approx.599$；$R_3=1-\Phi((.39-.55)/.12)=1-\Phi(-1.333)\approx.909$。最小是第 1 组，权重 $=.057/(.057+.599+.909)\approx.036$（教程 R 示例用不同 sd，得 .0070；方法相同）。第 1 组被移出后，剩余两组参照变为 (.42+.55)/2=.485，继续逐个分配。第 1 组先被移出，因为它的后验均值低于当前平均参照，$R_1$ 最小——这就是“移动参照”自动识别最弱组。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.2　FRAR 的下限</div>
<p>两支试验，$R_1=.5$（固定参照），$R_2$ 接近其最大值 1 时，第 1 组的分配概率是多少？三支试验、$R_1=.5$、$R_2=R_3=1$ 时呢？这说明 FRAR 的什么缺陷？</p>
<details><summary>展开答案</summary>
<div><p>两支时 $R_2=1$，权重 $=.5/(.5+1)=1/3$；三支时 $R_2=R_3=1$，权重 $=.5/(.5+1+1)=.2$。更一般地，参照组总能拿到 $R_1/(R_1+\sum_{s>1}R_s)$ 的份额，即使它的疗效明显最差。FRAR 的缺陷是：固定参照 + 固定 $R_1=.5$ 给参照组一个人造下限，且换一个参照组会改变整个分配比例；份额大小取决于参照组个数与其他 $R$ 的上界，而不是数据支持它有多差。MRAR 通过把最弱组先移出比较集合，消除了这个人造下限。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.3　阶段 I 的升/降判断</div>
<p>当前剂量对 $(2,2)$，后验 $\Pr(\pi_T<.33\mid\mathcal D)=.86$；$c_e=.8$，$c_d=.45$。按 8.1.3 的规则，下一队列应该做什么？若当前是 $(J,L)$ 且满足升剂量条件呢？</p>
<details><summary>展开答案</summary>
<div><p>$0.86>.8=c_e$，满足升剂量条件。从相邻集合 $\{(3,2),(3,1),(1,2),(2,3)\}$ 中，选毒性概率高于当前且最接近 .33 的那个。若当前是 $(J,L)$（右上角），升剂量条件即使满足也停在原地，因为没有更大的相邻格；规则 (i) 明确说“若当前是 $(J,L)$，停在原地”。这不是“降剂量”，而是边界保护。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.4　Table 8.1 的行和</div>
<p>Table 8.1 情景 1 的选中率之和为 98.0，患者数之和为 78.9。这个差额是否说明表算错了？如果原表要完整报告，应该补哪两列/哪一类信息？</p>
<details><summary>展开答案</summary>
<div><p>不是算错。选中率是 3000 次模拟中“最终选中该剂量对”的比例；剩余 2.0% 可能是“未选中任何剂量对/早期停止/选中了表外状态”。患者数之和 78.9 < 80，剩余 1.1 例可能是早期停止后未治疗、或未纳入统计。原表应补 None/early stopping 的比例与患者数，或说明分母。仅凭表内数字无法区分“未选中”与“选中了未列出的剂量对”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.5　GCR 的边际概率</div>
<p>已知 $\gamma(1)=.69$、$\gamma(2)=.6457$，请算 $\pi(0),\pi(1),\pi(2)$，并验证它们相加为 1。</p>
<details><summary>展开答案</summary>
<div><p>$\pi(0)=1-\gamma(1)=.31$；$\pi(1)=(1-\gamma(2))\gamma(1)=(.3543)(.69)=.2445$；$\pi(2)=\gamma(1)\gamma(2)=.69\times.6457=.4455$。和 $=.31+.2445+.4455=1$。注意 $\pi(2)$ 不是 $1-\gamma(2)$，而是两个条件概率的乘积；这是 GCR 与“直接对累积概率建模”的关键区别。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.6　AO 链接的两个极限</div>
<p>验证 (8.5) 在 $\lambda=1$ 时是 logit，在 $\lambda\to0$ 时是互补 log-log。提示：$(1+\lambda e^\eta)^{-1/\lambda}=\exp\{-\frac1\lambda\log(1+\lambda e^\eta)\}$。</p>
<details><summary>展开答案</summary>
<div><p>$\lambda=1$：$p=1-(1+e^\eta)^{-1}=e^\eta/(1+e^\eta)$，即 logit。$\lambda\to0$：$\log(1+\lambda e^\eta)\approx\lambda e^\eta$，所以 $(1+\lambda e^\eta)^{-1/\lambda}\approx e^{-e^\eta}$，$p\approx1-e^{-e^\eta}$，即 cloglog。$\lambda$ 因此在 logit 与 cloglog 之间连续插值；原书用 AO 链接是为了稳健，而不是固定一种链接。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.7　PDS 端点与中间剂量</div>
<p>对 $d=(4,5,6)$、$\bar d=5$，用 PDS 公式算 $\lambda=.5$ 与 $\lambda=2$ 时中间剂量的 $d^\lambda$ 与 $x=\log d^\lambda$，并说明端点是否变化。</p>
<details><summary>展开答案</summary>
<div><p>端点：$d=4$ 时 $d^\lambda=4/5=.8$，$d=6$ 时 $=6/5=1.2$，与 λ 无关。中间：$d^\lambda=.8+(.5)^\lambda(.4)$。λ=.5 → $1.0828$，$x=\log 1.0828=.0796$；λ=2 → $0.9$，$x=\log .9=-.1054$；λ=.2 → $1.1482$；λ=8 → $0.8016$。所以 λ<1 把中间剂量推向高端（1.1482），λ>1 推向低端（.8016）。端点不变，这正是 PDS 的锚定性质。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.8　Table 8.5 的 $R_{\text{select}}$ 与单格最大值</div>
<p>情景 1 的最大 $u^{true}=67.4$ 在 $(d_1,d_2)=(4,2)$，该格 `%Sel`=29，但 $R_{\text{select}}=.71$。这是否矛盾？请给出至少两种可能的解释。</p>
<details><summary>展开答案</summary>
<div><p>不矛盾。<strong>解释一</strong>：$R_{\text{select}}$ 是“选中一组接近最优的可接受剂量”的概率，不是单格选中率；29% 只是最大格，其他高效用格（如 $d_1=3,d_2=2$ 的 63.6、$d_2=3,d_1=4$ 的 64.2）也可能被算作“正确”。<strong>解释二</strong>：$R_{\text{select}}$ 的分母/口径可能排除了早期停止或不可接受剂量。原书没有给 $R_{\text{select}}$ 的精确定义，所以不能把 .71 与 29% 直接相加或相等。正确做法是：把单格 `%Sel` 与 $R_{\text{select}}$ 视为不同层级的汇总，不强行对齐。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.9　灰底格的含义</div>
<p>Table 8.8 情景 2 的 $(d_M,d_P)=(4,60)$ 真效用 44.4，却与 $(4,40)$、$(4,80)$ 一起被灰掉；$(6,40)$ 的真效用 45.5 反而没有被灰掉。请解释为什么。这个例子说明“不可接受”与“低效用”是什么关系？</p>
<details><summary>展开答案</summary>
<div><p>灰底由 (8.12)/(8.13) 的可接受性判据决定，不由效用高低决定。$(4,60)$ 可能因为高/重度毒性概率过高（(8.12)）或达到 SD2 的概率过低（(8.13)）被判为不可接受；$(6,40)$ 的毒性虽高，但在该情景下可能仍满足判据，所以保留。二者是**两个维度**：效用是“好到什么程度”，可接受性是“是否允许进入选择”。一个高效用剂量若越过安全/有效性红线，仍然不能被选；一个低效用剂量只要可接受，仍可能被分配。读表时先看灰底，再看效用。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.10　PDS 是否全面优于乘性交互？</div>
<p>Table 8.9 显示 PDS 在中间剂量情景高 9–12 个百分点，在角点情景低 3–9 个百分点。请用“偏差–方差”或“模型灵活性–样本量”的语言解释这个模式，并说明原书为什么仍推荐 PDS。</p>
<details><summary>展开答案</summary>
<div><p>PDS 用四个 λ 给中间剂量额外的形状自由度：当最优在中间时，它能更准确地拟合“毒性低、疗效高”的非线性曲面，偏差降低，$R_{\text{select}}$ 提高 9–12。角点情景下，最优剂量在边界，普通标准化已经足够；额外的 λ 增加了方差，反而损失 3–9。原书推荐 PDS 不是因为它全面占优，而是因为**中间剂量情景更难、更常见**，且角点损失较小；这是一种“保险”式权衡。若事先知道最优在角点，乘性模型可能更简约；但设计时通常不知道，所以 PDS 的期望表现更好。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 剂量对 | dose pair | $(d_{1,j},d_{2,l})$ 两药组合 |
| 剂量矩阵 | dose matrix | 所有待研究剂量对的网格 |
| 概率等值线 | probability contour | 同一结局概率的剂量对集合 |
| 二维偏序 | partial order | 不是所有剂量对都可比较 |
| 剂量–剂量交互 | dose–dose interaction | 两药联合的非可加效应 |
| Copula 型毒性模型 | copula-type toxicity model | (8.1) 的联合毒性模型 |
| 边际概率 | marginal probability | 单一结局的概率 |
| 条件概率 | conditional probability | 给定前一等级时的续比概率 |
| 续比 | continuation ratio | $\Pr(Y\ge y\mid Y\ge y-1)$ |
| 广义续比模型 | generalized continuation ratio (GCR) | 对条件概率建模 |
| Aranda–Ordaz 链接 | Aranda–Ordaz link | (8.5) 的链接函数 |
| 广义 Aranda–Ordaz | generalized Aranda–Ordaz (GAO) | (8.6) 的双药推广 |
| 比例优势模型 | proportional odds (PO) | 对累积概率建模，需次序约束 |
| 高斯 Copula | Gaussian copula | (8.9) |
| FGM Copula | Farlie–Gumbel–Morgenstern copula | 单参数、弱关联 |
| 关联参数 | association parameter | $\rho$ |
| 有序结局 | ordinal outcome | 多水平有序变量 |
| 疗效不可评价 | unevaluable efficacy | $\epsilon=0$ 的缺失机制 |
| 可接受剂量集 | admissible set | $\mathcal A_n$ |
| 目标剂量对 | target dose pair | 真实最优/设计想选的剂量对 |
| 安全性上限 | toxicity upper limit | $\overline\pi_T$ |
| 有效性下限 | efficacy lower limit | $\underline\pi_E$ |
| 效用 | utility | 结局的数值可取度 |
| 后验均值效用 | posterior mean utility | $u(d\mid data_n)$ |
| 贝叶斯层次模型 | Bayesian hierarchical model | (8.2) |
| 移动参照 AR | moving-reference AR (MRAR) | 逐个分配 |
| 固定参照 AR | fixed-reference AR (FRAR) | 以第 1 组为参照 |
| 随机化概率 | randomization probability | $r_n(d)$ |
| 粘性 | stickiness | 早期分配过度集中 |
| 剂量标准化 | dose standardization | $d/\bar d$ 等 |
| 参数化剂量标准化 | parametric dose standardization (PDS) | 按结局分别移动中间剂量 |
| 端点锚定 | endpoint anchoring | 端点不随 λ 改变 |
| 线性项 | linear predictor | $\eta$ |
| 链接函数 | link function | $g$ |
| 截距 | intercept | $\alpha$ |
| 剂量斜率 | dose slope | $\beta$ |
| 次序约束 | order constraint | PO 模型的 $\alpha_1>\alpha_2>\cdots$ |
| 伪抽样 | pseudo sampling | 由专家概率构造先验均值 |
| 有效样本量 | effective sample size (ESS) | 先验信息量 |
| MCMC | Markov chain Monte Carlo | 后验抽样 |
| Gibbs 抽样 | Gibbs sampling | MCMC 的一种 |
| 运行特性 | operating characteristics | 模拟评估指标 |
| 选中概率 | $R_{\text{select}}$ | 正确选中目标的概率 |
| 治疗概率 | $R_{\text{treat}}$ | 患者在正确剂量治疗的比例 |
| 未选中比例 | % None | 没有选中任何剂量/停止 |
| 早期停止 | early stopping | 安全性/无效性终止 |
| 总毒性负荷 | total toxicity burden (TTB) | 多毒性加权和 |
| 队列 | cohort | 同时入组的一组患者 |
| 情景 | scenario | 模拟中的真参数设定 |
| 一致性 | consistency | 样本量增大时收敛到真最优 |
| 剂量去升级 | de-escalation | 向低剂量移动 |
| 不跳过规则 | no-skip rule | 不能跳过未试剂量 |

---

## 易错点

1. **把 $(2,3)$ 与 $(3,2)$ 当成有天然大小关系**。它们只在“同一药加量”时才可比；跨对角线没有全序。正确做法是用相邻集合与二维偏序。
2. **用单药 MTD 直接组合**。两药联合的毒性不是两个边际的简单相加；copula/GAO 的交互项就是为此存在。
3. **把 copula 当成“改变边际”的工具**。Copula 只改变关联，边际仍由各自的 GCR/GAO 模型决定；边际错了，copula 救不回来。
4. **把 (8.1) 的 γ 与 GAO 的 γ 当成同一个参数**。前者是 copula 型毒性模型的交互参数，后者是 GAO 的交互参数；两者数值与先验都不同。
5. **按后验均值比例分配**。这忽略不确定性；早期点估计差异可能只是噪声。AR 要用后验概率。
6. **FRAR 的固定参照**。它给参照组一个人造下限，且换参照组会改变整个分配；不能因为“简单”就用。
7. **MRAR 一次性算所有权重**。MRAR 的关键是“分配一个、移出一个、重算参照”；一次性归一化会退回 FRAR 式的固定比较。
8. **把 $R_s$ 当成“该组是最好的”的后验概率**。$R_s=\Pr(\pi_s>\bar\pi)$ 只是“高于当前平均参照”，不是“全局最优”。
9. **认为关闭的剂量永远不能重开**。原书允许数据更新后重新开放；关闭是当前证据下的临时决策。
10. **忽略疗效缺失机制**。严重毒性会让 $\epsilon=0$；直接删掉这些患者会偏倚疗效估计。要用 (8.3) 的似然。
11. **给 GCR 截距加次序约束**。GCR 对条件概率建模，截距本来不需要次序；加了反而画蛇添足，且可能破坏模型。
12. **把 $\pi_k(1)$ 与 $\pi_k^{+}(1)$ 混淆**。前者是“恰好等级 1”，后者是“至少等级 1”；两者差一个 $\pi_k(0)$。
13. **把 PDS 的 λ 当成“交互参数”**。λ 是剂量标准化的形状参数；交互在 GAO 的 γ 或乘性模型的 β12。
14. **PDS 端点也随 λ 变**。公式在 $j=1$ 和 $j=M_a$ 处第二项为 0/1，端点不变；若实现时把端点也代进幂函数，就错了。
15. **把 FGM 的 ρ 当成无限制的相关系数**。FGM 只能覆盖较弱的关联范围（约 ±1/3）；ρ=1 不等于相关系数 1。
16. **把 Table 8.8 的灰底读成“低效用”**。灰底是“不可接受”，与效用高低是两回事；高效用也可能灰。
17. **把 $R_{\text{select}}$ 当成某个单格的 `%Sel`**。$R_{\text{select}}$ 是“正确选中目标集合”的汇总概率，定义原书未完全给出；不能与单格 29% 直接比较。
18. **认为 N=60 的 $R_{\text{select}}\approx80$ 已经够好**。原书明确说 60 例在 9 个剂量对、16 种结局下不够可靠；要到 90 需 200–240 例。
19. **把模拟情景当成设计模型生成的数据**。原书的模拟用固定真概率生成，不由设计模型生成；否则会高估设计性能。
20. **把 PO 模型与 GCR 当成“只是链接不同”**。它们建模的对象不同：PO 对累积概率，GCR 对条件概率；后者无需次序约束，前者需要。

---

## 原书问题记录

以下编号接续第 7 讲的 75 条，从 76 开始。只记录核对中发现的问题，不替原书改动。

76. **Table 8.1 的行和不是 100/80**。四个情景的选中率之和为 98.0、94.8、97.5、95.1；患者数之和为 78.9、77.5、78.5、77.1。原表没有 None/early stopping 列，读者无法知道剩余 2%–5% 与 1–3 例患者去了哪里。
77. **Table 8.1 的“目标”定义依赖可接受集，但表内没有标出可接受性**。目标剂量对是“在可接受剂量中最大化疗效概率”，但表只给真毒性/真疗效与选中率；读者无法从表内验证为什么某个格子是目标。
78. **Table 8.2 情景 1 的“5 个真可接受剂量”与方框只围 4 格冲突**。正文 p.158 说真可接受剂量数为 5，图上框只包住 97.8、95.2、98.1、98.0 四格；第 5 个是 91.9 还是别的格子，图没有说明。教程保留原表数字与方框，不做补画。
79. **Table 8.3 的先验均值轻微非单调**。$d_2=3$ 行的 $\pi_T(1)$ 在 $d_1=4$ 处从 .85 降到 .82；其余行都随 $d_1$ 不降。可能是专家取值或转录的四舍五入，但原书没有说明。
80. **Table 8.5 的 `%Sel` 行和为 99/99/101/99**，不是 100；原表没有 None 列，也没有说明四舍五入。更关键的是 $R_{\text{select}}$ 的定义没有给出：情景 1 最大单格 `%Sel` 为 29，但 $R_{\text{select}}=.71$，读者无法从表内复算 .71。
81. **Table 8.8 情景 8 的 $(5,60)$ 印成 `48,9`**，按上下文应为 48.9。教程表照录 `48,9`，图 8.6 按 48.9 显示，并在此记录。
82. **Table 8.8 的行和同样不是 100/60**。选中率之和 100/97/97/97/99，患者数之和 59.5/59.4/59.2/59.6/59.9；原表没有 None/early stopping 列。患者数少于 60 可能来自早期停止，但原书没有给逐情景解释。
83. **Table 8.9 的 None 情景 $R_{\text{select}}$ 印“–”，但 $R_{\text{treat}}$ 仍有 79/67 与 80/68**。原书没有定义 $R_{\text{treat}}$ 在“没有可接受剂量”时的分母；读者无法知道这些患者是在停止前接受治疗，还是别的口径。教程只按原表转录，不把它解释为“选中了不存在的剂量”。
84. **Figure 8.4 没有数值表**。图中只有 9 个情景 × 3 个 N 的柱高，教程图 8.7 的数值是按图目测的近似值（±1–2），不是原书数据。正文只给情景 1 的精确 67/76/95（N=30/60/300）。
85. **Figure 8.2 没有患者级数据**。原图只给三条 MRAR 轨迹的曲线，没有逐点数值；教程图 8.3 的锚点是目测重画，标注为视觉近似，不能用于复算。
86. **Figure 8.3 只给四组 λ，没有给 α、β 或每格概率**。原图是三维曲面，读者无法从图读出具体数值；教程图 8.5 用教学构造 α=0.55、β=(2.2,1.4) 重画，不能反推原书数值。
87. **式 (8.5) 的符号不一致**。PDF 印成 $1-(1+\phi e^\eta)^{-1/\lambda}$，但同段文字说“$\lambda=1$ 对应 logit”，且 $\lambda$ 是 AO 参数；公式里的 $\phi$ 应为 $\lambda$。教程按 $\lambda$ 写，避免读者把 $\phi$ 与 PO 的链接参数混淆。
88. **Table 8.9 情景 10 的 $d^{opt}$ 写“Three”**，不是单一剂量对；脚注说三个可接受剂量 $(6,40),(5,60),(4,80)$ 都有最大真效用 51.4。这使 $R_{\text{select}}$ 的“正确选中”定义变成“选中三者之一”，与其余情景的“选唯一最优”不同；原书没有明确说明这个口径变化。

---

## 复习清单

- [ ] 能在纸上画出 3×2 剂量网格，并标出 $(2,3)$ 与 $(3,2)$ 的不可比性。
- [ ] 写出 (8.1) 并解释 α、β、γ 各控制什么；说明两个边界条件。
- [ ] 说明为什么单药时 (8.1) 退化为 CRM 型模型。
- [ ] 写出阶段 I 的升/降/停留三条规则，并说出 $c_e,c_d,p_T$ 的作用。
- [ ] 解释“可接受剂量集”与“目标剂量对”的区别。
- [ ] 写出 (8.2) 层次模型，并说出为什么后验没有闭式解。
- [ ] 解释 FRAR 的固定参照为什么会让弱组保留下限。
- [ ] 默写 MRAR 的逐个分配算法（参照、$R_s$、最小 $R_s$、权重、移出）。
- [ ] 说明定理 8.1.1 的直观含义，以及它不保证有限样本最优。
- [ ] 解释阶段 II 的关闭/重开规则，以及收紧可接受性的 $\delta$ 区间。
- [ ] 说出黑色素瘤试验的 N1/N2、剂量数、目标剂量对与最终选中结果。
- [ ] 写出 (8.3) 并解释 $\epsilon,\zeta$ 的含义。
- [ ] 写出 GCR 的条件概率定义与由 $\gamma$ 到 $\pi$ 的公式。
- [ ] 说明 GCR 为什么不需要对截距加次序约束。
- [ ] 写出 AO 链接并验证 λ=1 是 logit、λ→0 是 cloglog。
- [ ] 写出 GAO 的 $\xi$ 与线性项，说明 $\gamma$ 的交互作用。
- [ ] 写出 Gaussian copula (8.9) 与联合 pdf (8.10) 的四项差分。
- [ ] 说出 GCR-GAO 的 21 个参数是怎么数出来的：10+10+1。
- [ ] 解释三水平有序结局的 $F_k$ 如何由 $\xi_k(1),\xi_k(2)$ 得到。
- [ ] 说明实体瘤试验的先验 ESS 范围、效用表与安全规则。
- [ ] 写出 (8.11) 停止规则，并解释 min 的作用。
- [ ] 说出 Table 8.5 中 $R_{\text{select}}$ 与单格 `%Sel` 的口径差异。
- [ ] 写出 PDS 公式，证明端点在任意 λ 下不变。
- [ ] 说明 λ<1 与 λ>1 分别把中间剂量推向哪一端。
- [ ] 说出 GCR-PDS-AO 的 25 个参数构成；加乘性交互后为什么是 27。
- [ ] 写出 FGM copula 并说明它的关联范围限制。
- [ ] 写出 mTOR 试验的 (8.12)/(8.13) 与两最优 AR 公式。
- [ ] 说出 mTOR 试验的五条实施规则，特别是“患者数差 ≥3”的界值。
- [ ] 解释 Table 8.8 的灰底与方框各自代表什么。
- [ ] 说明 Table 8.9 中 PDS 在中间剂量情景占优、角点情景略逊的模式。
- [ ] 说出 N=60 的 $R_{\text{select}}$ 范围与达到 90 所需样本量。
- [ ] 说出 PO 模型与 GCR 的建模对象差异，以及 PO 的次序约束。
- [ ] 说出混合交互模型为什么平均表现更差。
- [ ] 能用自己的话解释“边际 + copula”的折中及其局限。
- [ ] 能指出本章至少三处原书没有解释清楚的定义/数字（对应问题 76–88）。

> **下一讲**：[第 9 讲　疗效为事件发生时间的联合设计](09-survival-endpoint-combination.html) —— 从“42 天内二/有序结局”转向“事件发生时间”，处理迟发疗效、比例风险与联合剂量对。
