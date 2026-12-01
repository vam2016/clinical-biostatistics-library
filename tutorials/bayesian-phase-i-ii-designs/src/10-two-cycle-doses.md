# 第 10 章　两个周期中的剂量优化

> “在不适当的时机做正确的事，便是做错事。” —— Joshua Harris

前面十三讲的设计都默认：治疗方案是一个剂量（或一对剂量），给药后观察一次结局 $Y$。真实的肿瘤治疗几乎从不这样。患者要接受多个周期，医生在每个周期开始时，依据患者此前各周期的剂量、毒性和疗效，决定这一周期给什么剂量、减量、暂停还是停止。这样的一串“观察—行动—观察—行动”决策，就是**动态治疗方案**（dynamic treatment regime, DTR）。本章把 Ⅰ–Ⅱ 期剂量探索推广到两个周期，介绍 Lee et al. (2015) 的 **DTM2**（Decision-Theoretic Method for 2-cycles）。

这一章的核心不是“多一个周期就多一个剂量”，而是：**最优方案是一个函数，不是一个剂量对**。同样是周期 1 给了 3 档，一个患者没有毒性、有疗效，另一个患者有毒性、无疗效，周期 2 的最优动作可能完全不同，甚至可能是“不给药”。把 $(d_1,d_2)$ 当成固定的剂量对来优化，会系统性地错过这种个体内适应。

## 学习目标

读完这一讲，你应该能够：

1. 用自己的话解释 DTR 的“观察—行动”结构，以及它和单周期剂量探索的区别。
2. 说明为什么逐周期“短视”最优不等于两周期“全局”最优，并复算 400 vs (200,200) 的数值例。
3. 写出两周期潜变量 probit 模型的第 1 层、第 2 层先验 (10.1)–(10.3)，以及边际分布 (10.4)。
4. 解释 $\tau^2$ 与 $\rho$ 如何在周期间、周期内诱导毒性与疗效的关联；会算诱导相关系数。
5. 写出给定周期 1 数据后周期 2 结局的条件分布 (10.5)，并说明为什么需要四维正态积分。
6. 定义 $Q_2$、$q_2$、$d_2^{opt}$，解释 $d_2=0$ 的回报为什么等于 $U(0,0)$。
7. 用 Bellman 回推写出 $Q_1$、$q_1$、$d_1^{opt}$，并解释折扣因子 $\lambda$ 的作用。
8. 列出三条可接受性门控：不跳级、毒性后不递增、期望效用不低于不治疗。
9. 实现 $\mathrm{AR}(\epsilon)$ 的 $\epsilon$-最优集合，并说明为什么周期 2 用 $\epsilon_i/2$。
10. 读懂 Table 10.1 的灰框、斜体、可接受集与最优动作，能指出表内的规则含义。
11. 读懂 Table 10.2–10.4，比较 DTM2 与 3+3、ECRM、ETEOR 在八个情景下的运行特性。
12. 说明 DTM2 的适用边界：两个周期、二元结局、单调剂量效应、无协变量、MCMC 计算与“最终推荐一个方案而非一个剂量”。

## 先修检查

这一讲默认你已经掌握：

- **概率与期望**：条件概率、全期望公式、二元变量的期望就是事件概率的加权和。
- **正态分布与 probit**：$\Phi$、$\phi$、分位点，以及“潜变量大于 0”生成二元变量的做法。
- **多元正态**：均值向量、协方差矩阵、边际化；不要求会手算四维积分，但要理解“联合分布由协方差决定”。
- **效用**：第 6–8 章的 $U(y,z)$、可接受性、贝叶斯目标函数。
- **自适应随机化**：第 2 讲的 AR；本章只用到“在接近最优的动作之间随机化”这一层。
- **Bellman 递归**：如果没学过，只需记住一句话：先算最后一步的最优回报，再把它作为前一步的“未来收益”代回去。

如果多元正态只记得一维，补充三行：

$$
[\xi,\eta]\sim \mathrm{MVN}_2\left(\begin{pmatrix}\mu_\xi\\\mu_\eta\end{pmatrix},
\begin{pmatrix}\sigma_\xi^2&\rho\sigma_\xi\sigma_\eta\\ \rho\sigma_\xi\sigma_\eta&\sigma_\eta^2\end{pmatrix}\right),
$$

则 $\xi$ 的边际是 $N(\mu_\xi,\sigma_\xi^2)$，$\eta$ 的边际是 $N(\mu_\eta,\sigma_\eta^2)$，相关系数是 $\rho$。本章的 $\xi,\eta$ 是潜变量，不是观测到的毒性/疗效。

---

## 10.0 本章地图

| 节 | 问题 | 产出 |
|---|---|---|
| 10.1 | 为什么两周期不能逐周期优化？ | DTR、短视 vs 全局、DTM2 的对象 |
| 10.2 | 如何用一个概率模型描述四个相关二元结局？ | 潜变量 probit、层次先验、条件似然 |
| 10.3 | 如何定义并求解最优两周期方案？ | $Q_2/q_2$、Bellman 回推、可接受性、AR |
| 10.4 | 一个具体情景怎样读？ | Table 10.1、患者级决策、与 Table 10.3 的对照 |
| 10.5 | 与现有设计比，DTM2 表现如何？ | 八个情景、五种设计、Table 10.2–10.4 |
| 10.6 | 哪些算术能独立复核？ | R 脚本与真实输出 |

本章的叙述顺序与原书一致：先讲问题（10.1），再建模型（10.2），再定义决策准则（10.3），然后用一个情景把表读懂（10.4），最后用模拟研究比较（10.5）。教程在每节后加“教学补充”，并在最后一节集中列出原书内部不一致之处（问题 101–111）。

---

## 10.1 两周期问题

### 10.1.1 从“一个方案”到“一串决策”

单周期设计把治疗方案记为一个 $\rho$：单药的一个剂量，或两药的一对剂量。给药，观察一次 $Y$，试验结束选一个最优 $\rho$。两周期试验里，患者的方案是一串治疗：

$$
\text{Observe}\rightarrow\text{Act}\rightarrow\text{Observe}\rightarrow\text{Act}\rightarrow\cdots
$$

第一个“Observe”是基线诊断与预后协变量；此后每个周期的“Observe”包括此前所有周期的治疗、毒性、疗效，以及可能更新的协变量。“Act”可以是选一种治疗、选剂量或给药时点、暂停治疗观察毒性是否消退，或因成功、过度毒性、无效而停止。

这就是 DTR，也称多阶段治疗策略（multi-stage treatment strategy）或治疗策略（treatment policy）。它在肿瘤学之外也用于行为障碍、药物成瘾等慢性病；在统计学上它与 Robins 的纵向因果推断、强化学习、SMART 设计同源。本章只处理其中最简单的一个版本：**两个周期、二元毒性、二元疗效、每个周期的动作是一个剂量或不治疗**。

**DTM2 的名字**：Decision-Theoretic Method for 2-cycles。它不是一个“两周期版 3+3”，而是一个基于模型的贝叶斯决策方法：用潜变量 probit 模型描述四个相关二元结局，用效用定义目标函数，用 Bellman 回推求周期 1 与周期 2 的最优动作，并用自适应随机化（AR）减少“卡住”。

### 10.1.2 短视最优为什么不是全局最优

原书用一个极简的数值例说明。为简化，忽略毒性，只问“两个周期内是否至少出现一次应答”。

- 若周期 1 用 $d_1=400$，周期 1 应答概率为 .60；但若未应答，患者身体条件不允许第二个化疗周期。两周期总应答概率就是 .60。
- 若周期 1 用 $d_1=200$，周期 1 应答概率为 .50；若未应答，周期 2 再用 $d_2=200$，应答概率为 .40。两周期总应答概率为

$$
.50+(1-.50)\times .40=.70.
$$

虽然 $d_1=400$ 的**周期 1 应答率更高**（.60 > .50），但 $(200,200)$ 的**两周期总应答率更高**（.70 > .60）。如果只盯着周期 1 的结局做“短视”优化，就会选 400；把周期 2 的未来收益折现回来，才会选 200。

这个例子的一般结论是：**任何 DTR 的优化都不能把每个阶段单独优化后拼起来**。周期 1 的高剂量可能提高当期应答，却破坏周期 2 的机会；周期 1 的低剂量可能当期略差，却保留后续治疗窗口。

```html
<div class="viz" data-viz id="viz-10-myopic">
  <div class="viz-head">
    <p class="viz-title">教程图 10-A（重画原书数值例）　短视最优 vs 全局最优</p>
    <p class="viz-sub">拖动三个概率，比较“高剂量只打一个周期”和“低剂量 + 失败后第二周期”的两周期总应答概率。原书例子是 $p_1^{high}=.60$、$p_1^{low}=.50$、$p_2=.40$；滑块的其他取值是教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="mh-10">高剂量周期 1 应答 $p_1^{high}$ <output id="mh-10-out">0.60</output></label>
        <input type="range" id="mh-10" min="0.3" max="0.9" step="0.01" value="0.60">
      </div>
      <div class="ctl">
        <label for="ml-10">低剂量周期 1 应答 $p_1^{low}$ <output id="ml-10-out">0.50</output></label>
        <input type="range" id="ml-10" min="0.2" max="0.8" step="0.01" value="0.50">
      </div>
      <div class="ctl">
        <label for="m2-10">周期 2 应答 $p_2$ <output id="m2-10-out">0.40</output></label>
        <input type="range" id="m2-10" min="0" max="0.8" step="0.01" value="0.40">
      </div>
    </div>
    <div id="fig-10-myopic" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-10-myopic"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>高剂量单周期</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>低剂量 + 周期 2</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-10-myopic");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-10-myopic");
    var h = document.getElementById("mh-10"), l = document.getElementById("ml-10"), s = document.getElementById("m2-10");
    var ho = document.getElementById("mh-10-out"), lo = document.getElementById("ml-10-out"), so = document.getElementById("m2-10-out");
    function draw() {
      var ph = +h.value, pl = +l.value, p2 = +s.value;
      ho.value = ph.toFixed(2); lo.value = pl.toFixed(2); so.value = p2.toFixed(2);
      var th = ph;
      var tl = pl + (1 - pl) * p2;
      var chart = new Chart(host, {
        height: 300, xDomain: [0.5, 2.5], yDomain: [0, 1.08],
        xTickValues: [1, 2], yTicks: 5,
        xLabel: "策略", yLabel: "两周期总应答概率",
        xFormat: function (v) { return v === 1 ? "高剂量" : "低 + 周期2"; },
        margin: { top: 22, right: 20, bottom: 44, left: 78 }
      }).setScales([0.5, 2.5], [0, 1.08]).axes();
      chart.rect(0.68, 0, 0.64, th, { color: "var(--series-2)", opacity: .65 });
      chart.rect(1.68, 0, 0.64, tl, { color: "var(--series-1)", opacity: .65 });
      chart.text(chart.x(1), chart.y(th + 0.035), th.toFixed(2), { anchor: "middle", size: 12, color: "var(--ink)" });
      chart.text(chart.x(2), chart.y(tl + 0.035), tl.toFixed(2), { anchor: "middle", size: 12, color: "var(--ink)" });
      chart.hline(.60, { label: "原书例子 .60", dash: "6 4" });
      var better = tl > th;
      var threshold = (ph - pl) / (1 - pl);
      var thrTxt = (threshold >= 0 && threshold <= 1)
        ? "只要 $p_2> " + threshold.toFixed(2) + "$，低剂量策略就更好。"
        : (threshold > 1 ? "在当前参数下，无论 $p_2$ 多大，低剂量策略都无法反超。" :
           "低剂量周期 1 已不低于高剂量，低剂量策略恒不差。");
      out.innerHTML = "<strong>高剂量单周期 = " + th.toFixed(2) +
        "；低剂量 + 周期 2 = " + tl.toFixed(2) + "。</strong>" +
        (better ? "全局最优是低剂量两周期策略，优势 " + (tl - th).toFixed(2) + "。" :
                  "当前参数下短视的高剂量仍然更好，但差距只有 " + (th - tl).toFixed(2) + "。") +
        " " + thrTxt + "<br><span class='muted'>若周期 1 失败后不允许第二周期，高剂量策略的总概率就是 $p_1^{high}$；这是“短视”的来源。</span>";
    }
    h.addEventListener("input", draw); l.addEventListener("input", draw); s.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 10.1.3 DTM2 的研究对象

记每个周期可能的动作为

$$
\mathcal R=\{0,1,\ldots,m\},
$$

其中 $d_{i,c}=0$ 表示该周期不治疗患者，$d_{i,c}=j\ge 1$ 表示第 $j$ 个剂量水平。试验结束时的最优对象不是一个剂量对，而是

$$
d^{opt}=\bigl(d_1^{opt},\; d_2^{opt}(d_1^{opt},Y_{i,1},Z_{i,1})\bigr).
$$

$d_1^{opt}$ 从 $\mathcal R$ 选一个元素；$d_2^{opt}$ 是一个**函数**：给定患者的周期 1 剂量、毒性、疗效，输出周期 2 的动作（剂量或 0）。若 $d_1^{opt}=0$，整个研究终止，不给该药。若 $d_1^{opt}\neq 0$，周期 2 的动作还要以当前全部数据 $\mathcal D_{n(t)}$ 为条件，因此 $d_2^{opt}$ 同时依赖患者自己的周期 1 数据和别人的数据。

原书把 $(d_{i,1},Y_{i,1},Z_{i,1})$ 称为**定制变量**（tailoring variables）：周期 2 的治疗据此定制。一个忽略了这些定制变量的方案，很难是最优的。

**教学补充：一个方案有多少种可能？** 若 $m=5$，周期 1 有 6 个动作（0–5）；周期 2 对每个周期 1 剂量和四种 $(Y_1,Z_1)$ 组合各有 6 个动作，因此方案空间远大于 $6\times 6=36$ 个剂量对。Table 10.1 的 $d_2^{opt}$ 列只展示了一个固定 $d_1$ 下的四个分支；真正的方案要把所有 $d_1$ 的分支都定下来。这就是“函数比剂量对宽泛得多”的具体含义。

### 10.1.4 与前面设计的关系

DTM2 可以看作两类方法的混合：

- **基于效用的 Ⅰ–Ⅱ 期设计**：用 $U(y,z)$ 权衡毒性与疗效，用后验期望效用选剂量（第 6–8 章）。
- **两周期 DTR 的优化**：用 Bellman 回推，把周期 2 的最优未来收益折现进周期 1 的决策。

它不是简单地把第 8 章的效用设计跑两遍。两遍各自最优会忽略“周期 1 的毒性会改变周期 2 的可行集”这一跨周期外部性；DTM2 的 $q_1$ 明确把 $q_2(d_2^{opt})$ 放进周期 1 的目标函数。

---

## 10.2 两周期模型

### 10.2.1 符号：患者、周期、四个二元结局

以 $n(t)$ 记至试验时刻 $t$ 已入组并至少接受一个周期的患者数，患者编号 $i=1,\ldots,n(t)$。对患者 $i$、周期 $c=1,2$：

- $d_{i,c}$：周期 $c$ 的剂量或 0；
- $Y_{i,c}\in\{0,1\}$：毒性指示；
- $Z_{i,c}\in\{0,1\}$：疗效指示。

记两周期向量

$$
d_i=(d_{i,1},d_{i,2}),\quad Y_i=(Y_{i,1},Y_{i,2}),\quad Z_i=(Z_{i,1},Z_{i,2}),
$$

以及时刻 $t$ 的全部观测数据

$$
\mathcal D_{n(t)}=\{(Y_i,Z_i,d_i):i=1,\ldots,n(t)\}.
$$

注意：$d_{i,2}$ 本身是周期 1 数据与当前数据的函数，不是事前固定的。记号 $d_i$ 只是把实际执行的动作打包，方便写似然。

### 10.2.2 潜变量 probit 构造

四个观测二元变量是 $(Y_{i,1},Y_{i,2},Z_{i,1},Z_{i,2})$。直接给它们的联合分布建模很困难：四个二元变量有 $2^4-1=15$ 个自由概率，还要随两个周期的剂量变化。原书采用 Ashford–Sowden 的多元 probit 思路：为每个二元变量配一个连续潜变量，观测值由潜变量是否超过 0 决定：

$$
Y_{i,c}=\mathrm I(\xi_{i,c}>0),\qquad Z_{i,c}=\mathrm I(\eta_{i,c}>0).
$$

于是四个潜变量 $\xi_i=(\xi_{i,1},\xi_{i,2})$、$\eta_i=(\eta_{i,1},\eta_{i,2})$ 服从一个四维正态分布；二元变量的联合分布由这个正态分布诱导。连续潜变量之间的协方差负责产生“毒性与疗效相关”“周期间相关”这些结构。

**第 1 层先验（给定患者效应）**：对在周期 $c$ 以剂量 $d_{i,c}=d$ 治疗的患者，

$$
\xi_{i,c}\mid u_i,\bar\xi_{c,d},\sigma_\xi^2\sim N(\bar\xi_{c,d}+u_i,\sigma_\xi^2),
\qquad
\eta_{i,c}\mid v_i,\bar\eta_{c,d},\sigma_\eta^2\sim N(\bar\eta_{c,d}+v_i,\sigma_\eta^2),
\tag{10.1}
$$

且在给定 $(u_i,v_i)$ 时 $\xi_i$ 与 $\eta_i$ 条件独立。这里 $u_i,v_i$ 是患者特异的随机效应：$u_i$ 让同一个患者的两个周期毒性倾向相关，$v_i$ 让两个周期疗效倾向相关。

**第 2 层先验（患者效应）**：对 $i=1,\ldots,n$，

$$
(u_i,v_i)\mid\rho,\tau^2\ \overset{iid}{\sim}\ \mathrm{MVN}_2\left((0,0),
\begin{pmatrix}\tau^2&\rho\tau^2\\ \rho\tau^2&\tau^2\end{pmatrix}\right).
\tag{10.2}
$$

超参数 $-1\le\rho\le1$、$\tau^2>0$ 固定。$\rho$ 控制 $u_i$ 与 $v_i$ 的相关，从而在潜变量均值之间诱导毒性与疗效的关联；$\tau^2$ 控制患者间异质性的大小。

**第 2 层先验（平均剂量效应）**：对每个周期 $c$ 和剂量 $d$，$\bar\xi_{c,d}$ 与 $\bar\eta_{c,d}$ 各自带**次序约束**：

$$
\begin{aligned}
p(\bar\xi_{c,d}\mid\bar\xi_{c,-d})&\propto
\phi(\bar\xi_{c,d}\mid\xi_{c,0},\sigma_{\xi c,0}^2)\,
\mathbf 1(\bar\xi_{c,d-1}<\bar\xi_{c,d}<\bar\xi_{c,d+1}),\\
p(\bar\eta_{c,d}\mid\bar\eta_{c,-d})&\propto
\phi(\bar\eta_{c,d}\mid\eta_{c,0},\sigma_{\eta c,0}^2)\,
\mathbf 1(\bar\eta_{c,d-1}<\bar\eta_{c,d}<\bar\eta_{c,d+1}).
\end{aligned}
\tag{10.3}
$$

次序约束保证 $\xi_{i,c}$ 与 $\eta_{i,c}$ 随剂量随机递增，从而每个周期的毒性概率与疗效概率随剂量增大。若这个假设不适合（例如生物制品可能出现非单调剂量–疗效），应当去掉约束。第 9 章处理 MTA 时正是这么做的。

把 (10.1)–(10.3) 汇总，共有 12 个固定超参数：

$$
\tilde\theta=(\xi_0,\eta_0,\sigma_{\xi0}^2,\sigma_{\eta0}^2,\sigma_\xi^2,\sigma_\eta^2,\tau^2,\rho),
$$

其中 $\xi_0=(\xi_{1,0},\xi_{2,0})$、$\eta_0=(\eta_{1,0},\eta_{2,0})$，方差分量类似。对 $(u_i,v_i)$ 积分后，四个潜变量的联合分布是

$$
[\xi_i,\eta_i\mid d_i,\bar\xi,\bar\eta,\tilde\theta]\ \overset{iid}{\sim}\
\mathrm{MVN}_4(\mu_{d_i},\Sigma_{\xi,\eta}),
\tag{10.4}
$$

均值向量按 $(\xi_1,\xi_2,\eta_1,\eta_2)$ 排列：

$$
\mu_{d_i}=(\bar\xi_{1,d_{i,1}},\bar\xi_{2,d_{i,2}},\bar\eta_{1,d_{i,1}},\bar\eta_{2,d_{i,2}}),
$$

协方差矩阵为

$$
\Sigma_{\xi,\eta}=
\begin{pmatrix}
\sigma_\xi^2+\tau^2&\tau^2&\rho\tau^2&\rho\tau^2\\
\tau^2&\sigma_\xi^2+\tau^2&\rho\tau^2&\rho\tau^2\\
\rho\tau^2&\rho\tau^2&\sigma_\eta^2+\tau^2&\tau^2\\
\rho\tau^2&\rho\tau^2&\tau^2&\sigma_\eta^2+\tau^2
\end{pmatrix}.
$$

读这个矩阵要抓住三件事：

1. 对角元是每个潜变量的边际方差：$\sigma_\xi^2+\tau^2$ 或 $\sigma_\eta^2+\tau^2$。
2. $\mathrm{Cov}(\xi_{i,1},\xi_{i,2})=\tau^2$：同一患者两个周期的毒性倾向通过共享 $u_i$ 相关。
3. $\mathrm{Cov}(\xi_{i,c},\eta_{i,c'})=\rho\tau^2$（任意 $c,c'$）：毒性与疗效的潜变量通过 $(u_i,v_i)$ 的相关而关联。$\rho<0$ 表示毒性越高、疗效越低；$\rho>0$ 表示两者正相关。

**重要区分**：$\rho$ 不是观测到的 $Y$ 与 $Z$ 的相关系数，而是潜变量均值之间的相关系数；经过 probit 阈值化后，观测二元变量的相关会被压缩。本讲后面会算这个诱导相关。

### 10.2.3 边际概率与诱导相关

对单个周期 $c$，边际概率只依赖该周期的均值与边际方差：

$$
\Pr(Y_{i,c}=1\mid d_{i,c}=d)
=1-\Phi\!\left(\frac{0-\bar\xi_{c,d}}{\sqrt{\sigma_\xi^2+\tau^2}}\right)
=\Phi\!\left(\frac{\bar\xi_{c,d}}{\sqrt{\sigma_\xi^2+\tau^2}}\right),
$$

$$
\Pr(Z_{i,c}=1\mid d_{i,c}=d)
=\Phi\!\left(\frac{\bar\eta_{c,d}}{\sqrt{\sigma_\eta^2+\tau^2}}\right).
$$

在模拟中，原书正是用这两个式子反解 $\bar\xi^{true}$ 与 $\bar\eta^{true}$，使模型边际匹配 Table 10.2 中预设的 $(p_T,p_E)$。

同一周期内，$\xi_{i,c}$ 与 $\eta_{i,c}$ 的相关系数是

$$
\operatorname{Corr}(\xi_{i,c},\eta_{i,c})
=\frac{\rho\tau^2}{\sqrt{(\sigma_\xi^2+\tau^2)(\sigma_\eta^2+\tau^2)}}.
$$

当 $\sigma_\xi=\sigma_\eta$ 时，分母就是 $\sigma_\xi^2+\tau^2$。以模拟真值 $\sigma_\xi^2=\sigma_\eta^2=.5^2$、$\tau^2=.3^2$、$\rho=-.2$ 为例：

$$
\operatorname{Corr}(\xi,\eta)=\frac{-.2\times .09}{.25+.09}
=\frac{-.018}{.34}\approx -.0529.
$$

潜变量层面 $\rho=-.2$ 看起来不小，但经过方差分解和 probit 阈值化，观测层面的关联很弱。这不是错误，而是层次模型的常见现象：$\rho$ 是随机效应之间的相关，不是边际结局的相关。

```html
<div class="viz" data-viz id="viz-10-latent">
  <div class="viz-head">
    <p class="viz-title">教程图 10-B（重画潜变量 probit）　阈值 0 与右尾概率</p>
    <p class="viz-sub">曲线是情景 4 周期 1 的潜变量密度：$\xi$ 对应毒性，$\eta$ 对应疗效。拖动剂量，观察均值移动如何改变“潜变量 > 0”的右尾面积。参数 $\sigma_\xi=\sigma_\eta=.5$、$\tau=.3$、$\rho=-.2$ 取自原书模拟；曲线按 Table 10.2 的边际概率反解，是模型示意，不是原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="dose-10">情景 4 的周期 1 剂量 <output id="dose-10-out">3</output></label>
        <input type="range" id="dose-10" min="1" max="5" step="1" value="3">
      </div>
    </div>
    <div id="fig-10-latent" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-10-latent"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>毒性潜变量 ξ</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>疗效潜变量 η</span>
      <span class="item">虚线 = 阈值 0</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-10-latent");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-10-latent");
    var input = document.getElementById("dose-10"), doseOut = document.getElementById("dose-10-out");
    var pT = [.13,.15,.25,.55,.75], pE = [.06,.18,.35,.38,.40];
    var sd = Math.sqrt(.25 + .09);
    function erf(x) {
      var s = x < 0 ? -1 : 1; x = Math.abs(x);
      var t = 1 / (1 + .3275911 * x);
      var y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - .284496736) * t + .254829592) * t * Math.exp(-x * x);
      return s * y;
    }
    function ncdf(x) { return .5 * (1 + erf(x / Math.sqrt(2))); }
    function qnorm(p) {
      var lo = -8, hi = 8, mid;
      for (var i = 0; i < 80; i++) {
        mid = (lo + hi) / 2;
        if (ncdf(mid) < p) lo = mid; else hi = mid;
      }
      return (lo + hi) / 2;
    }
    function npdf(x, mu) {
      var z = (x - mu) / sd;
      return Math.exp(-.5 * z * z) / (sd * Math.sqrt(2 * Math.PI));
    }
    function curve(mu) {
      var pts = [];
      for (var x = -2.4; x <= 2.6001; x += .04) pts.push([x, npdf(x, mu)]);
      return pts;
    }
    function tail(mu) {
      var pts = [];
      for (var x = 0; x <= 2.6001; x += .04) pts.push([x, npdf(x, mu)]);
      if (!pts.length || pts[0][0] !== 0) pts.unshift([0, npdf(0, mu)]);
      return pts;
    }
    function draw() {
      var d = +input.value;
      doseOut.value = String(d);
      var mt = sd * qnorm(pT[d - 1]), me = sd * qnorm(pE[d - 1]);
      var chart = new Chart(host, {
        height: 310, xDomain: [-2.4, 2.6], yDomain: [0, .86],
        xTicks: 5, yTicks: 5,
        xLabel: "潜变量值（阈值 0 右侧为观测结局 1）", yLabel: "密度",
        margin: { top: 22, right: 20, bottom: 46, left: 72 }
      }).setScales([-2.4, 2.6], [0, .86]).axes();
      chart.area(tail(mt), { color: "var(--series-1)", opacity: .18, baseline: 0 });
      chart.area(tail(me), { color: "var(--series-2)", opacity: .16, baseline: 0 });
      chart.line(curve(mt), { color: "var(--series-1)", width: 2.2 });
      chart.line(curve(me), { color: "var(--series-2)", width: 2.2 });
      chart.vline(0, { label: "阈值 0", dash: "4 4" });
      chart.text(chart.x(-2.25), chart.y(.80), "毒性 ξ：右尾 = " + pT[d - 1].toFixed(2),
        { anchor: "start", size: 11, color: "var(--series-1)" });
      chart.text(chart.x(-2.25), chart.y(.73), "疗效 η：右尾 = " + pE[d - 1].toFixed(2),
        { anchor: "start", size: 11, color: "var(--series-2)" });
      out.innerHTML = "<strong>剂量 " + d + "：$\\Pr(Y_1=1)=" + pT[d - 1].toFixed(2) +
        "$，$\\Pr(Z_1=1)=" + pE[d - 1].toFixed(2) + "$。</strong>" +
        " 对应的潜变量均值为 $\\bar\\xi=" + mt.toFixed(3) + "$、$\\bar\\eta=" + me.toFixed(3) +
        "$；边际标准差 $\\sqrt{.25+.09}=.583$。" +
        " 诱导的潜变量相关 $\\Corr(\\xi,\\eta)=" + (-.018 / .34).toFixed(4) +
        "$，在观测二元结局上会更弱。<br><span class='muted'>曲线按正态密度绘制；右尾面积用数值示意，数值与 Table 10.2 的情景 4 边际一致。</span>";
    }
    input.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 10.2.4 联合似然与条件分布

给定 $\theta=(\bar\xi,\bar\eta)$，对 $(u_i,v_i)$ 积分后，一个患者四个观测结局的联合概率是一个四维正态矩形积分。原书用截点向量 $(\gamma_{10},\gamma_{11},\gamma_{12})=(-\infty,0,\infty)$ 表示毒性的二值化，用 $(\gamma_{20},\gamma_{21},\gamma_{22})=(-\infty,0,\infty)$ 表示疗效的二值化。对 $y=(y_1,y_2)$、$z=(z_1,z_2)$，

$$
\begin{aligned}
p(y,z\mid d,\theta)
&=\Pr(Y_1=y_1,Y_2=y_2,Z_1=z_1,Z_2=z_2\mid d,\theta)\\
&=\int_{\gamma_{1,y_1}}^{\gamma_{1,y_1+1}}\int_{\gamma_{1,y_2}}^{\gamma_{1,y_2+1}}
\int_{\gamma_{2,z_1}}^{\gamma_{2,z_1+1}}\int_{\gamma_{2,z_2}}^{\gamma_{2,z_2+1}}
\phi(\xi,\eta\mid\mu_d,\Sigma_{\xi,\eta})\,\dd\eta_2\,\dd\eta_1\,\dd\xi_2\,\dd\xi_1 .
\end{aligned}
\tag{10.5}
$$

这就是观测数据的似然。它没有解析的逐项公式，必须用数值积分或 MCMC 的潜变量增广来算。

给定周期 1 结局 $(Y_1=y_1,Z_1=z_1)$，周期 2 结局的条件分布是

$$
p(y_2,z_2\mid y_1,z_1,d,\theta)
=\frac{p(y,z\mid d,\theta)}{p(y_1,z_1\mid d_1,\theta)},
$$

其中分母是周期 1 的二元边际：

$$
p(y_1,z_1\mid d_1,\theta)
=\int_{\gamma_{1,y_1}}^{\gamma_{1,y_1+1}}\int_{\gamma_{2,z_1}}^{\gamma_{2,z_1+1}}
\phi([\xi_1,\eta_1]\mid \mu^1_{d_1},\Sigma^1_{\xi,\eta})
\,\dd\eta_1\,\dd\xi_1,
\tag{10.6}
$$

（(10.6) 是教程编号，原书未给该式编号。）

均值与协方差取四维矩阵中对应的两维：

$$
\mu^1_{d_1}=\begin{pmatrix}\bar\xi_{1,d_1}\\ \bar\eta_{1,d_1}\end{pmatrix},
\qquad
\Sigma^1_{\xi,\eta}=
\begin{pmatrix}
\sigma_\xi^2+\tau^2&\rho\tau^2\\
\rho\tau^2&\sigma_\eta^2+\tau^2
\end{pmatrix}.
$$

**为什么条件分布重要？** $Q_2$ 需要对周期 2 的 $(Y_2,Z_2)$ 求期望，而这是给定患者周期 1 数据后的条件分布。分母 $p(y_1,z_1\mid d_1,\theta)$ 则用于周期 1 的期望效用与 $q_1$ 中的加权。两者都来自同一个四维正态模型，不能把两个周期当成独立模型拼起来。

### 10.2.5 先验、超参数与计算

12 个固定超参数分三类：

- 均值先验中心与尺度：$\xi_0,\eta_0,\sigma_{\xi0}^2,\sigma_{\eta0}^2$；
- 潜变量噪声：$\sigma_\xi^2,\sigma_\eta^2$；
- 患者异质性与毒–效关联：$\tau^2,\rho$。

原书在模拟中通过 **ESS（有效样本量）校准** 选 $\tilde\theta$：先模拟 1,000 个 $\theta$ 的伪样本，令 $\sigma_{\xi c0}^2=\sigma_{\eta c0}^2=6^2$，计算 $P(Y_c=0\mid d_c)$、$P(Z_c=0\mid d_c)$ 等关注量；然后把 $\sigma_\xi^2=\sigma_\eta^2=2^2$、$\tau^2=1$、$\rho=-.5$，调整 $\tilde\theta$ 使这些量的 ESS 落在 $[0.5,2]$。这套先验用于所有模拟情景。

后验计算依赖 Albert–Chib (1993) 的潜变量模型 MCMC，以及 Chib–Greenberg (1998) 的 Gibbs 扩展。**本讲不实现这套 MCMC**：它需要为每个患者每次迭代抽四个截断正态潜变量，再在次序约束下更新均值效应，计算量远大于前面章节的 Beta–二项或 probit 近似。R 脚本只做表格算术与模型量的解析核对，不声称拟合了 DTM2。

---

## 10.3 判定标准

> **编号说明**：原书只给 (10.1)–(10.5) 编号；(10.6)–(10.24) 是教程为引用方便续编的编号，不是原书编号。正文会同时给出定义名称。

### 10.3.1 效用锚点：先把“好”和“坏”钉住

DTM2 用逐周期效用 $U(y,z)$ 量化一个周期内结局 $(Y_c,Z_c)=(y,z)$ 的可取度。原书固定

$$
U(0,1)=100,\qquad U(1,0)=0,
$$

中间的 $U(0,0)$ 与 $U(1,1)$ 由医生提炼。模拟中用

$$
U(0,0)=35,\qquad U(1,1)=65.
$$

四个数的排序是：

- $U(0,1)=100$：无毒有效，最好；
- $U(1,1)=65$：有毒有效，次之；
- $U(0,0)=35$：无毒无效；
- $U(1,0)=0$：有毒无效，最差。

关键不等式是

$$
U(0,1)>U(1,1)>U(0,0)>U(1,0).
$$

特别是 $U(0,0)>U(1,0)$：**无毒无效必须比有毒无效好**。这样“不给药”的回报 $U(0,0)$ 才能作为可接受性的自然门槛；否则形式化方法可能推荐一个比不治疗还差的剂量。

原书在模拟中还使用 $U(0,0)=35$ 与 $\lambda=.8$。周期 2 的回报按 $\lambda$ 折现；不治疗两个周期的回报应是

$$
U(0,0)+\lambda U(0,0)=35+.8\times35=63.
$$

原书在印刷 p.220 写“$U(0,0)+0.8U(0,0)=66$”，并在 p.214 写 $\lambda=.8$。这是原书的一处算术不一致：按 $U(0,0)=35$、$\lambda=.8$ 应为 63；若要用 66，则 $\lambda=(66-35)/35=.8857$，或 $U(0,0)$ 不是 35。**本讲按形式定义使用 63，并在问题 101 中明确标注。** 这不影响定性的“不治疗基准”论证，但影响对 Table 10.4 中 66.48 的精确解释。

### 10.3.2 周期 2：给定周期 1 数据后的最优动作

给定患者周期 1 数据 $(d_1,Y_1,Z_1)$，周期 2 采取动作 $d_2$ 的**条件平均效用**是

$$
Q_2(d_2,d_1,Y_1,Z_1,\theta)
=\E\{U(Y_2,Z_2)\mid d_2,d_1,Y_1,Z_1,\theta\}
=\sum_{y_2=0}^1\sum_{z_2=0}^1 U(y_2,z_2)\,p(y_2,z_2\mid d_2,d_1,Y_1,Z_1,\theta).
\tag{10.7}
$$

对 $\theta$ 取后验期望，得到周期 2 的**目标函数**：

$$
q_2(d_2,d_1,Y_1,Z_1,\mathcal D_{n(t)})
=\E\{Q_2(d_2,d_1,Y_1,Z_1,\theta)\mid d_2,d_1,Y_1,Z_1,\mathcal D_{n(t)}\}.
\tag{10.8}
$$

给定当前数据，最优周期 2 动作是

$$
d_2^{opt}(d_1,Y_1,Z_1,\mathcal D_{n(t)})
=\arg\max_{d_2}\ q_2(d_2,d_1,Y_1,Z_1,\mathcal D_{n(t)}),
\tag{10.9}
$$

但最大化必须在可接受性规则之内（下一小节）。

若 $d_2=0$，即周期 2 不给药，则

$$
p(Y_2=0,Z_2=0\mid d_2=0,d_1,Y_1,Z_1,\theta)=1,
$$

于是

$$
q_2(d_2=0,d_1,Y_1,Z_1,\mathcal D_{n(t)})=U(0,0)=35.
\tag{10.10}
$$

这个等式是整套方法的支点：**不治疗的回报就是 $U(0,0)$**。因此任何 $q_2(d_2)<U(0,0)$ 的剂量都不如不给药；$d_2=0$ 自动进入候选集，不需要额外建模。

### 10.3.3 周期 1：Bellman 回推与折扣

先算周期 1 的**当期期望效用**：

$$
Q_1(d_1,\theta)=\E\{U(Y_1,Z_1)\mid d_1,\theta\}
=\sum_{y_1=0}^1\sum_{z_1=0}^1 U(y_1,z_1)\,p(y_1,z_1\mid d_1,\theta).
\tag{10.11}
$$

然后假设周期 2 将采取 $d_2^{opt}$，把周期 2 的回报按 $\lambda\in(0,1)$ 折现，得到周期 1 的**总目标函数**：

$$
\begin{aligned}
q_1(d_1,\mathcal D_{n(t)})
&=\E\Bigl\{\E\{U(Y_1,Z_1)+\lambda\,q_2(d_2^{opt}(d_1,Y_1,Z_1,\mathcal D),d_1,Y_1,Z_1,\mathcal D)\mid\theta,d_1\}\mid d_1,\mathcal D\Bigr\}\\
&=\E\{Q_1(d_1,\theta)\mid d_1,\mathcal D_{n(t)}\}\\
&\quad+\lambda\sum_{y_1=0}^1\sum_{z_1=0}^1
q_2\bigl(d_2^{opt}(d_1,y_1,z_1,\mathcal D),d_1,y_1,z_1,\mathcal D\bigr)\,
p(y_1,z_1\mid d_1,\mathcal D_{n(t)}).
\end{aligned}
\tag{10.12}
$$

于是最优周期 1 动作是

$$
d_1^{opt}=\arg\max_{d_1}\ q_1(d_1,\mathcal D_{n(t)}),
\tag{10.13}
$$

同样受可接受性规则约束。

**Bellman 假设**：在推导周期 1 的最优决策时，假定周期 2 会做最优决策。这是动态规划的标准假设，也是 DTM2 与“把两个周期分别优化”的分水岭。若周期 2 不按 $d_2^{opt}$ 执行，$q_1$ 的递推就不成立。

**折扣 $\lambda$ 的作用**：周期 2 的回报发生在未来，且患者可能因毒性、退出、死亡而得不到它；$\lambda<1$ 降低未来回报的权重。原书取 $\lambda=.8$。$\lambda$ 不是“疗效在周期 2 打八折”的生物学效应，而是决策目标的时间偏好/不确定性权重。它的数值会影响 $d_1^{opt}$：$\lambda$ 越小，周期 1 越短视；$\lambda\to1$，周期 2 的收益越重要。

### 10.3.4 可接受性门控：三条规则

DTM2 的搜索空间不是全部 $\mathcal R$，而是每个患者、每个时刻的可接受集。规则有三类：

**规则 1：不跳级。** 设 $d_1^M$ 为周期 1 已试过的最高剂量，$d_2^M$ 为任一周期已试过的最高剂量，则

$$
1\le d_1\le \min(d_1^M+1,m),\qquad
1\le d_2\le \min(d_2^M+1,m).
$$

未尝试过的更高剂量不能跳过。$d=0$ 不受此限，因为它不是剂量水平，而是“不治疗”。

**规则 2：周期 1 出现毒性后，周期 2 不递增。** 形式化方法若没有这条约束，在 $Z_1=1$ 且 $U(1,1)$ 足够大时，可能推荐 $Y_1=1$ 后继续加量；临床上这显然不可接受。原书文字说“不递增”（do not escalate），但 Table 10.1 的最优列只有在把 $d_2=d_1$ 也排除、即要求 $d_2\le d_1-1$ 时才能复现。R 脚本第 5 节验证了这一点：$d_1=2,(Y_1,Z_1)=(1,1)$ 的最优是 $d_2=1$，而不是 $q_2$ 更高的 $d_2=2$。本讲按“严格下降一档”解释表内规则，并在问题 104 标注原书措辞的歧义。

**规则 3：期望效用不低于不治疗。** 对周期 2，

$$
q_2(d_2,d_1,Y_1,Z_1,\mathcal D_{n(t)})<U(0,0)
\ \Longrightarrow\ d_2\ \text{不可接受}.
\tag{10.14}
$$

对周期 1，

$$
q_1(d_1,\mathcal D_{n(t)})<U(0,0)+\lambda U(0,0)
\ \Longrightarrow\ d_1\ \text{不可接受}.
\tag{10.15}
$$

注意周期 1 的门槛是“两个周期都不治疗”的总回报，不是单周期的 $U(0,0)$；这也是为什么原书用 $U(0,0)+\lambda U(0,0)$。按 $\lambda=.8$、$U(0,0)=35$，这个门槛是 63，不是原书写的 66（问题 101）。

把规则 2、3 合起来，周期 2 的可接受集记为

$$
\mathcal A_2(d_1,Y_1,Z_1,\mathcal D_{n(t)})
=\{d_2\in\{1,\ldots,m\}: \text{不违反规则 1、2，且 } q_2(d_2,\cdot)\ge U(0,0)\}.
$$

周期 1 的可接受集记为 $\mathcal A_1(\mathcal D_{n(t)})$。$d_2=0$ 永远可以作为“不治疗”的兜底动作；当 $\mathcal A_2$ 为空时，$d_2^{opt}=0$。

**两个集合的自适应层次不同**：

- $\mathcal A_1$ 只依赖其他患者的数据 $\mathcal D$，因此在患者之间自适应，但在一个患者内部是固定的；
- $\mathcal A_2(d_1,Y_1,Z_1,\mathcal D)$ 还依赖该患者自己的周期 1 剂量与结局，因此在患者之间与患者内部都自适应。

这是 DTM2 的核心：**同一个剂量 $d_2$ 对某些 $(d_1,Y_1,Z_1)$ 可接受，对另一些不可接受**。

### 10.3.5 自适应随机化 AR(ε)

只用 $\arg\max$ 会让试验“卡”在一个看起来最好的剂量上，减少对其他剂量的学习。DTM2 沿用第 2 讲的 AR 思路，但把随机化限制在**接近最优**的动作之间。

设 $\epsilon_i$ 随患者序号 $i$ 递减，记 $\epsilon=(\epsilon_1,\ldots,\epsilon_n)$。周期 1 的 $\epsilon_i$-最优集合定义为

$$
\mathcal R_{i,1}=\left\{d_1\in\mathcal A_{i,1}(\mathcal D_{n(t)}):
\bigl|q_1(d_{1,i}^{opt},\mathcal D)-q_1(d_1,\mathcal D)\bigr|<\epsilon_i
\right\}.
\tag{10.16}
$$

也就是说，只把后验均值效用与最大值差距小于 $\epsilon_i$ 的可接受剂量放进随机化池。

周期 2 用 $\epsilon_i/2$：

$$
\mathcal R_{i,2}=\left\{d_2\in\mathcal A_{i,2}(d_{i,1},Y_{i,1},Z_{i,1},\mathcal D):
\bigl|q_2(d_{i,2}^{opt},\cdot)-q_2(d_2,\cdot)\bigr|<\epsilon_i/2
\right\}.
\tag{10.17}
$$

**为什么周期 2 用一半？** 因为 $q_2$ 只是周期 2 的后验期望效用，而 $q_1$ 是两个周期的总回报；在总回报的尺度上，周期 2 的差距被 $\lambda$ 折现后大约占一半权重。用 $\epsilon_i/2$ 让两个周期的“随机化宽度”在总效用尺度上大致可比。这不是精确的方差分解，而是原书给出的启发式校准。

每个周期内，患者在 $\mathcal R_{i,c}$ 包含的动作之间**公平随机化**。这叫 $\mathrm{AR}(\epsilon)$。$\epsilon_i$ 的具体数值取决于 $U(y,z)$ 的量纲，必须通过前期模拟确定。

原书模拟的取值：

- 前 10 名患者 $\epsilon_i=20$；
- 第 11–20 名 $\epsilon_i=15$；
- 其余 40 名 $\epsilon_i=10$。

$\epsilon_i$ 递减的含义是：早期更多探索，后期更多利用。

```html
<div class="viz" data-viz id="viz-10-ar">
  <div class="viz-head">
    <p class="viz-title">教程图 10-C（用 Table 10.1 的 q1 列）　ε-最优集合</p>
    <p class="viz-sub">五个剂量的 $q_1(d_1,\theta^{true})$ 取自 Table 10.1 情景 4。拖动 $\epsilon$，观察哪些剂量落入 $\epsilon$-最优集合；柱高与最大值的差小于等于 $\epsilon$ 的剂量才允许被随机化。数据是原书表值，随机化逻辑是教学演示。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="eps-10">ε <output id="eps-10-out">10</output></label>
        <input type="range" id="eps-10" min="0" max="20" step="0.5" value="10">
      </div>
    </div>
    <div id="fig-10-ar" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-10-ar"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>在 ε-最优集合内</span>
      <span class="item"><span class="swatch" style="background:var(--series-2);opacity:.45"></span>被排除</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-10-ar");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-10-ar");
    var epsIn = document.getElementById("eps-10"), epsOut = document.getElementById("eps-10-out");
    var q1 = [66.2, 73.4, 80.6, 69.7, 68.2];
    function draw() {
      var eps = +epsIn.value;
      epsOut.value = eps.toFixed(1);
      var best = Math.max.apply(null, q1);
      var inSet = q1.map(function (v) { return best - v <= eps + 1e-9; });
      var chart = new Chart(host, {
        height: 310, xDomain: [0.5, 5.5], yDomain: [62, 84],
        xTickValues: [1,2,3,4,5], yTicks: 5,
        xLabel: "周期 1 剂量 d1", yLabel: "q1(d1, θtrue)",
        xFormat: function (v) { return String(v); },
        margin: { top: 20, right: 20, bottom: 44, left: 74 }
      }).setScales([0.5,5.5], [62,84]).axes();
      chart.hline(best - eps, { label: "max − ε = " + (best - eps).toFixed(1), dash: "6 4" });
      for (var i = 0; i < 5; i++) {
        var x = i + 1, v = q1[i];
        chart.rect(x - .31, 62, .62, v - 62, {
          color: inSet[i] ? "var(--series-1)" : "var(--series-2)",
          opacity: inSet[i] ? .62 : .35
        });
        chart.text(chart.x(x), chart.y(v + .6), v.toFixed(1), { anchor: "middle", size: 11 });
        chart.text(chart.x(x), chart.y(63.4), (best - v).toFixed(1), { anchor: "middle", size: 9, color: "var(--ink-2)" });
      }
      var ids = [];
      for (var j = 0; j < 5; j++) if (inSet[j]) ids.push(j + 1);
      out.innerHTML = "<strong>最大 $q_1=80.6$ 在 $d_1=3$；$\\epsilon=" + eps.toFixed(1) +
        "$ 时集合 $\\mathcal R_{i,1}=\\{" + (ids.length ? ids.join(",") : "空") + "\\}$。</strong>" +
        (ids.length ? "患者在这 " + ids.length + " 个剂量间公平随机化。" : "没有剂量落入集合；按原书逻辑，此时没有可随机化的动作（实践中 $\epsilon$ 不会取 0）。") +
        " 柱顶数字是 $q_1$，柱内底部小字是与最大值的差。周期 2 用 $\\epsilon_i/2$，对应更窄的随机化池。<br><span class='muted'>原书模拟的 $\\epsilon$ 日程：前 10 人 20，第 11–20 人 15，其余 40 人 10。</span>";
    }
    epsIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```


### 10.3.6 试验如何运行

原书模拟的 DTM2 试验参数：

- 最大样本量 $N=60$，队列规模 2；
- 5 个剂量水平；
- 初始队列 2 人在周期 1 用最低剂量；
- 观察初始队列的周期 1 毒性与疗效，计算 $\theta$ 的后验，并为他们的周期 2 选动作；
- 若 $\mathcal R_{i,2}=\{0\}$，该患者不接受周期 2；
- 否则用 $\mathrm{AR}(\epsilon)$ 从 $\mathcal R_{i,2}$ 选动作；
- 观察到周期 2 的 $(Y_{i,2},Z_{i,2})$ 后更新后验；
- 第一个队列的周期 1 结局评价完成之前，第二个队列不入组；
- 此后每个队列在观察到所有先前队列的结局后更新后验，用 $\lambda=.8$ 计算 $q_{i,1}$；
- 若某期中 $\mathcal R_{i,1}=\emptyset$，则 $d_{i,1}=0$，试验终止且不选任何剂量；
- 否则用 $\mathrm{AR}(\epsilon)$ 从 $\mathcal R_{i,1}$ 选周期 1 剂量；观察周期 1 结局后再更新后验，再为周期 2 搜索 $\mathcal R_{i,2}$；
- 重复直到提前停止或达到 $N=60$，最后选出一个**两周期方案** $d^{select}$。

**最终推荐不是“一个最优剂量”**。传统 Ⅰ 期试验结束时说“MTD 是第 3 档”；DTM2 结束时说的是：

> 周期 1 用 $d_1^{select}$；若周期 1 出现毒性/未出现毒性、有/无疗效，周期 2 分别用哪个剂量或不治疗。

这对 Ⅲ 期试验的设计与实施提出了更高要求：Ⅲ 期方案必须写清楚“按周期 1 结局分流的规则”，而不能只写一个固定剂量。

**教学补充：部分数据也可用于决策。** 原书特别指出，新患者的 $d^{select}$ 可以利用近期患者的部分数据：这些患者的 $(Y_{i,1},Z_{i,1})$ 已评价，但 $(Y_{i,2},Z_{i,2})$ 尚未评价。也就是说，周期 2 的更新不必等所有患者的两周期数据齐全；这提高了试验的实际可行性，但也意味着后验使用的数据是“不完整”的，必须按模型正确处理缺失周期。

---

## 10.4 示例：读懂 Table 10.1

### 10.4.1 表的结构

Table 10.1 用模拟情景 4 的**真实参数** $\theta^{true}$，给出每个 $(d_1,Y_1,Z_1)$ 组合下、每个 $d_2$ 的真实期望效用 $Q_2(d_2,d_1,Y_1,Z_1,\theta^{true})$。表有 20 行：5 个 $d_1$ × 4 个 $(Y_1,Z_1)$ 组合。每一行有：

- 该 $d_1$ 的 $q_1(d_1,\theta^{true})$（最左第二列）；
- 5 个 $d_2$ 的 $Q_2$ 值；
- 最右一列 $d_2^{opt}$（NT 表示 $d_2=0$，即周期 2 不治疗）。

两个视觉标记：

- **灰底**：该 $d_2$ 违反“$Y_1=1$ 后不递增”的规则；按表内实现，这等价于 $d_2\ge d_1$ 被禁止，即必须至少降一档。
- **斜体**：该 $d_2$ 的 $Q_2<U(0,0)=35$，因此不可接受。

一个剂量可能同时是灰底和斜体（既违反规则又低于不治疗回报），也可能只是灰底（违反规则但数值上仍高于 35），或只是斜体（规则允许但不值得）。

<div class="table-wrap">
<table class="compact">
<caption>Table 10.1（原书）：模拟情景 4 下 $Q_2(d_2,d_1,Y_1,Z_1,\theta^{true})$ 的真实期望效用；灰底 = 违反“$Y_1=1$ 后不递增”，斜体 = $Q_2<U(0,0)=35$ 不可接受，NT = 周期 2 不治疗</caption>
<thead>
<tr><th rowspan="2">$d_1$</th><th rowspan="2">$q_1(d_1,\theta)$</th><th rowspan="2">$(Y_1,Z_1)$</th><th colspan="5">$d_2$</th><th rowspan="2">$d_2^{opt}$</th></tr>
<tr><th>1</th><th>2</th><th>3</th><th>4</th><th>5</th></tr>
</thead>
<tbody>
<tr><td rowspan="4">1</td><td rowspan="4">66.2</td><td>(0,0)</td><td>37.3</td><td>41.4</td><td>41.9</td><td>38.5</td><td><em>29.7</em></td><td>3</td></tr>
<tr><td>(0,1)</td><td>48.2</td><td>55.1</td><td>56.8</td><td>54.0</td><td>45.0</td><td>3</td></tr>
<tr><td>(1,0)</td><td style="background:var(--surface-2)"><em>30.6</em></td><td style="background:var(--surface-2)"><em>33.6</em></td><td style="background:var(--surface-2)"><em>33.1</em></td><td style="background:var(--surface-2)"><em>29.6</em></td><td style="background:var(--surface-2)"><em>23.3</em></td><td>NT</td></tr>
<tr><td>(1,1)</td><td style="background:var(--surface-2)">41.2</td><td style="background:var(--surface-2)">47.2</td><td style="background:var(--surface-2)">48.0</td><td style="background:var(--surface-2)">44.8</td><td style="background:var(--surface-2)">38.2</td><td>NT</td></tr>

<tr><td rowspan="4">2</td><td rowspan="4">73.4</td><td>(0,0)</td><td>36.5</td><td>40.3</td><td>40.7</td><td>37.3</td><td><em>28.4</em></td><td>3</td></tr>
<tr><td>(0,1)</td><td>45.1</td><td>51.4</td><td>52.9</td><td>50.1</td><td>41.2</td><td>3</td></tr>
<tr><td>(1,0)</td><td><em>30.1</em></td><td style="background:var(--surface-2)"><em>32.9</em></td><td style="background:var(--surface-2)"><em>32.3</em></td><td style="background:var(--surface-2)"><em>28.7</em></td><td style="background:var(--surface-2)"><em>22.3</em></td><td>NT</td></tr>
<tr><td>(1,1)</td><td>38.4</td><td style="background:var(--surface-2)">43.7</td><td style="background:var(--surface-2)">44.3</td><td style="background:var(--surface-2)">41.1</td><td style="background:var(--surface-2)"><em>34.5</em></td><td>1</td></tr>

<tr><td rowspan="4">3</td><td rowspan="4">80.6</td><td>(0,0)</td><td>36.0</td><td>39.5</td><td>39.7</td><td>36.3</td><td><em>27.2</em></td><td>3</td></tr>
<tr><td>(0,1)</td><td>43.3</td><td>49.2</td><td>50.6</td><td>47.7</td><td>38.7</td><td>3</td></tr>
<tr><td>(1,0)</td><td><em>30.3</em></td><td><em>32.8</em></td><td style="background:var(--surface-2)"><em>32.1</em></td><td style="background:var(--surface-2)"><em>28.4</em></td><td style="background:var(--surface-2)"><em>21.5</em></td><td>NT</td></tr>
<tr><td>(1,1)</td><td>37.3</td><td>42.3</td><td style="background:var(--surface-2)">42.8</td><td style="background:var(--surface-2)">39.5</td><td style="background:var(--surface-2)"><em>32.5</em></td><td>2</td></tr>

<tr><td rowspan="4">4</td><td rowspan="4">69.7</td><td>(0,0)</td><td>37.2</td><td>40.9</td><td>41.4</td><td>38.2</td><td><em>28.7</em></td><td>3</td></tr>
<tr><td>(0,1)</td><td>44.4</td><td>50.5</td><td>52.1</td><td>49.5</td><td>40.1</td><td>3</td></tr>
<tr><td>(1,0)</td><td><em>32.1</em></td><td><em>34.9</em></td><td><em>34.4</em></td><td style="background:var(--surface-2)"><em>30.7</em></td><td style="background:var(--surface-2)"><em>22.9</em></td><td>NT</td></tr>
<tr><td>(1,1)</td><td>39.2</td><td>44.3</td><td>45.0</td><td style="background:var(--surface-2)">41.7</td><td style="background:var(--surface-2)"><em>33.9</em></td><td>3</td></tr>

<tr><td rowspan="4">5</td><td rowspan="4">68.2</td><td>(0,0)</td><td>38.1</td><td>42.0</td><td>42.8</td><td>39.8</td><td><em>30.1</em></td><td>3</td></tr>
<tr><td>(0,1)</td><td>45.3</td><td>51.5</td><td>53.5</td><td>51.0</td><td>41.5</td><td>3</td></tr>
<tr><td>(1,0)</td><td><em>33.0</em></td><td>35.9</td><td>35.5</td><td><em>31.9</em></td><td style="background:var(--surface-2)"><em>23.7</em></td><td>2</td></tr>
<tr><td>(1,1)</td><td>40.1</td><td>45.3</td><td>46.2</td><td>43.0</td><td style="background:var(--surface-2)"><em>34.8</em></td><td>3</td></tr>
</tbody>
</table>
</div>

> **读表的第一条规则**：先看 $(Y_1,Z_1)$。同样 $d_1=3$，$(0,0)$ 与 $(1,0)$ 的周期 2 决策完全不同。不要从上往下把同一列 $d_2$ 当成“对所有人都一样”。

### 10.4.2 逐种情形读

**例 1：$d_1=3$，$(Y_1,Z_1)=(0,0)$。** 对应表第三块第一行：

$$
Q_2(d_2,3,0,0,\theta^{true})=(36.0,39.5,39.7,36.3,27.2),\qquad d_2=1,\ldots,5.
$$

因为 $Q_2(5,3,0,0)=27.2<35=U(0,0)$，$d_2=5$ 不可接受（斜体）；其余四个剂量的 $Q_2\ge35$，都可接受：

$$
\mathcal A_2(3,0,0,\theta^{true})=\{1,2,3,4\},
$$

最大的是 $d_2=3$ 的 39.7，所以

$$
d_2^{opt}(3,0,0,\theta^{true})=3.
$$

**例 2：$d_1=3$，$(Y_1,Z_1)=(1,0)$。** 同一块第三行：

$$
Q_2(d_2,3,1,0,\theta^{true})=(30.3,32.8,32.1,28.4,21.5).
$$

五个值全部小于 35，因此没有任何 $d_2\ge1$ 可接受；同时 $d_2=3,4,5$ 还因 $Y_1=1$ 后不递增而被规则禁止。于是 $\mathcal A_2(3,1,0,\theta^{true})=\emptyset$，$d_2^{opt}=0$，即周期 2 不给药。

原书在这里有一处笔误：它先说 $(d_1,Y_1,Z_1)=(3,1,0)$，结论却写成 $\mathcal A_2(3,0,0,\theta^{true})$ 为空集。按上下文应是 $\mathcal A_2(3,1,0,\theta^{true})$。见问题 103。

**例 3：$d_1=5$，$(Y_1,Z_1)=(1,0)$。** 看最后一块第三行：

$$
Q_2(d_2,5,1,0,\theta^{true})=(33.0,35.9,35.5,31.9,23.7).
$$

按严格规则，$Y_1=1$ 后 $d_2\le4$（$d_2=5$ 灰底）。其中 $d_2=1$ 的 33.0 低于 35，不可接受；$d_2=2$ 的 35.9 与 $d_2=3$ 的 35.5 高于 35，可接受；$d_2=4$ 的 31.9 低于 35，不可接受。因此

$$
\mathcal A_2(5,1,0,\theta^{true})=\{2,3\},\qquad d_2^{opt}=2.
$$

这说明：**周期 1 在高剂量出现毒性，不等于周期 2 一定停止**。如果减到较低剂量仍能提供高于不治疗的期望效用，就应该继续治疗。这也是 DTM2 与“毒性后一律停药”的简单规则的区别。

**例 4：$d_1=2$，$(Y_1,Z_1)=(1,1)$。** 表第二块第四行：

$$
Q_2(d_2,2,1,1,\theta^{true})=(38.4,43.7,44.3,41.1,34.5).
$$

按“不递增”的宽松读法，$d_2=2$ 与 $d_1$ 相等，可以被允许；它的 43.7 高于 $d_2=1$ 的 38.4，因此最优应是 2。但原表给出的 $d_2^{opt}=1$。只有把“$Y_1=1$ 后不递增”实现为**严格下降**（$d_2\le d_1-1$），才会得到 1。R 脚本用严格规则复现了全部 20 行的 $d_2^{opt}$，说明表内实现确实是严格下降；但正文措辞只写“不递增”。这是问题 104。

### 10.4.3 交互图：整张 Table 10.1

```html
<div class="viz" data-viz id="viz-10-q2">
  <div class="viz-head">
    <p class="viz-title">教程图 10-D（重画 Table 10.1）　Q2 网格、可接受性与最优 d2</p>
    <p class="viz-sub">每一行是一个 $(Y_1,Z_1)$ 组合，五列是 $d_2=1,\ldots,5$。蓝色深浅表示 $Q_2$ 高于 $U(0,0)=35$ 的程度；粉红 = 低于 35、不可接受；红框 = 违反“$Y_1=1$ 后必须降档”；粗黑框 = 当前行的 $d_2^{opt}$。拖动 $d_1$ 并点选结局行，读数会列出 $\mathcal A_2$ 与决策。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="d1-10">周期 1 剂量 d1 <output id="d1-10-out">3</output></label>
        <input type="range" id="d1-10" min="1" max="5" step="1" value="3">
      </div>
      <div class="ctl" style="min-width:310px">
        <label>选择的周期 1 结局 (Y1,Z1)</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-row="0">(0,0)</button>
          <button class="btn" data-row="1">(0,1)</button>
          <button class="btn" data-row="2">(1,0)</button>
          <button class="btn" data-row="3">(1,1)</button>
        </div>
      </div>
    </div>
    <div id="fig-10-q2" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-10-q2"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>可接受，Q2≥35</span>
      <span class="item"><span class="swatch" style="background:var(--series-5);opacity:.5"></span>Q2&lt;35，不可接受</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>违反降档规则</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-10-q2");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-10-q2");
    var d1In = document.getElementById("d1-10"), d1Out = document.getElementById("d1-10-out");
    var row = 0;
    var q1 = [66.2,73.4,80.6,69.7,68.2];
    var M = {
      1: [[37.3,41.4,41.9,38.5,29.7],[48.2,55.1,56.8,54.0,45.0],[30.6,33.6,33.1,29.6,23.3],[41.2,47.2,48.0,44.8,38.2]],
      2: [[36.5,40.3,40.7,37.3,28.4],[45.1,51.4,52.9,50.1,41.2],[30.1,32.9,32.3,28.7,22.3],[38.4,43.7,44.3,41.1,34.5]],
      3: [[36.0,39.5,39.7,36.3,27.2],[43.3,49.2,50.6,47.7,38.7],[30.3,32.8,32.1,28.4,21.5],[37.3,42.3,42.8,39.5,32.5]],
      4: [[37.2,40.9,41.4,38.2,28.7],[44.4,50.5,52.1,49.5,40.1],[32.1,34.9,34.4,30.7,22.9],[39.2,44.3,45.0,41.7,33.9]],
      5: [[38.1,42.0,42.8,39.8,30.1],[45.3,51.5,53.5,51.0,41.5],[33.0,35.9,35.5,31.9,23.7],[40.1,45.3,46.2,43.0,34.8]]
    };
    var yLab = {"4":"(0,0)","3":"(0,1)","2":"(1,0)","1":"(1,1)"};
    var rowLab = ["(0,0)","(0,1)","(1,0)","(1,1)"];
    function allowed(d1, r) {
      var a = [];
      for (var j = 1; j <= 5; j++) if (!(r >= 2 && j >= d1)) a.push(j);
      return a;
    }
    function optFor(d1, r) {
      var a = allowed(d1, r), best = -1, bestD = 0;
      for (var k = 0; k < a.length; k++) {
        var v = M[d1][r][a[k]-1];
        if (v >= 35 && v > best) { best = v; bestD = a[k]; }
      }
      return { id: bestD, A2: a.filter(function (j) { return M[d1][r][j-1] >= 35; }) };
    }
    function draw() {
      var d1 = +d1In.value; d1Out.value = String(d1);
      var chart = new Chart(host, {
        height: 340, xDomain: [0.5, 5.5], yDomain: [0.5, 4.5],
        xTickValues: [1,2,3,4,5], yTickValues: [1,2,3,4],
        xLabel: "周期 2 剂量 d2", yLabel: "周期 1 (Y1,Z1)",
        xFormat: function (v) { return String(v); },
        yFormat: function (v) { return yLab[String(v)]; },
        margin: { top: 18, right: 20, bottom: 44, left: 78 }
      }).setScales([0.5,5.5],[0.5,4.5]).axes();
      var bandY = 4 - row;
      chart.rect(0.5, bandY - .48, 5, .96, { color: "var(--accent-soft)", opacity: .45 });
      for (var r = 0; r < 4; r++) {
        var yy = 4 - r;
        for (var j = 1; j <= 5; j++) {
          var v = M[d1][r][j-1];
          var forbidden = (r >= 2 && j >= d1);
          var bad = v < 35;
          var col = bad ? "var(--series-5)" : "var(--series-1)";
          var op = bad ? .30 : .08 + .44 * Math.min(1, (v - 35) / 22);
          chart.rect(j - .44, yy - .44, .88, .88, { color: col, opacity: op, stroke: forbidden ? "var(--series-2)" : "var(--line)", strokeWidth: forbidden ? 2 : .5 });
          chart.text(chart.x(j), chart.y(yy), v.toFixed(1), { anchor: "middle", size: 11, color: bad ? "var(--ink)" : "var(--ink)" });
          if (forbidden) chart.text(chart.x(j - .39), chart.y(yy + .33), "禁", { anchor: "start", size: 8, color: "var(--series-2)" });
        }
      }
      var o = optFor(d1, row);
      if (o.id) {
        var oy = 4 - row;
        chart.rect(o.id - .46, oy - .46, .92, .92, { color: "transparent", opacity: 1, stroke: "var(--ink)", strokeWidth: 4, radius: 3 });
      }
      var vec = M[d1][row].map(function (v) { return v.toFixed(1); }).join(", ");
      out.innerHTML = "<strong>$d_1=" + d1 + "$，$(Y_1,Z_1)=" + rowLab[row] + "$：$Q_2=(" + vec + ")$。</strong>" +
        " 规则允许的 $d_2$：{" + (allowed(d1,row).join(",") || "无") + "}；" +
        "可接受集 $\\mathcal A_2=\\{" + (o.A2.join(",") || "空") + "\\}$；" +
        "最优动作 $d_2^{opt}=" + (o.id ? o.id : "\\text{NT}") + "$。" +
        (o.id === 0 ? " 所有 $d_2$ 要么低于 35，要么被毒后降档规则排除，周期 2 不给药。" : "") +
        "<br><span class='muted'>Table 10.1 情景 4 的真实 $Q_2$；$q_1(d_1)=$ " + q1[d1-1].toFixed(1) + "。红框 = $d_2\\ge d_1$ 且 $Y_1=1$，本教程按严格降档解释。</span>";
    }
    d1In.addEventListener("input", draw);
    var buttons = document.querySelectorAll("#viz-10-q2 [data-row]");
    Array.prototype.forEach.call(buttons, function (b) {
      b.addEventListener("click", function () {
        row = +b.getAttribute("data-row");
        Array.prototype.forEach.call(buttons, function (x) { x.classList.remove("on"); });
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

**表读完后要记住三件事**：

1. $d_1$ 相同、结局不同，$d_2^{opt}$ 可以完全不同。这是“方案是函数”的最直接证据。
2. “可接受”不是“数值最大”。$d_2$ 必须同时满足规则与 $Q_2\ge U(0,0)$；两者都过，才谈最大。
3. $d_2=0$ 与 $d_2=\text{NT}$ 是同一个动作：不给周期 2 治疗，回报 $U(0,0)=35$。

### 10.4.4 与 Table 10.3 的冲突

Table 10.3 给出八个情景的“真实最优方案”。对情景 4，它写

$$
d_1^{opt}=3;\quad d_2^{opt}(3,Y_1,Z_1)=3,3,0,0
$$

按 $(Y_1,Z_1)=(0,0),(0,1),(1,0),(1,1)$ 排列。Table 10.1 对 $d_1=3$ 的 $d_2^{opt}$ 列是

$$
3,3,\text{NT},2.
$$

两个表在 $(1,1)$ 分支上不一致：Table 10.1 说 2（$Q_2(2)=42.8>35$），Table 10.3 说 0。两处必有一处是笔误或用了不同的规则/效用计算。R 脚本按 Table 10.1 的严格降档规则复现了 Table 10.1 的全部最优列，因此教程以 Table 10.1 为逐患者示例，以 Table 10.3 为情景级摘要；两者冲突处在问题 107 明确标注，不强行调和。

**教学补充：为什么不用“所有患者的最优 d2 相同”来定义情景最优？** 因为情景最优是一个**方案**：对每个 $(Y_1,Z_1)$ 分支都要定一个动作。Table 10.3 的每一行其实是五个数（$d_1^{opt}$ 加四个分支），不是五个独立患者的最优剂量。把行当成“五个剂量”来读，会误解方法。

---

## 10.5 模拟研究：DTM2 与四个两周期扩展

### 10.5.1 五种设计

模拟比较五种设计：

1. **DTM2**：本章方法，潜变量 probit + Bellman + AR(ε)。
2. **(3+3)a**：传统 3+3 的周期 1 规则；周期 2 用确定性规则：若 $Y_1=1$，$d_2=d_1-1$；若 $Y_1=0$，$d_2=d_1$。
3. **(3+3)b**：另一种 3+3 变体，同样加周期 2 确定性规则。
4. **ECRM**：扩展 CRM。周期 1 用 CRM 模型
   $$
   \Pr(Y_1=1\mid d_1)=p_{d_1}^{\exp(\alpha)},\qquad \alpha\sim N(0,2),
   $$
   骨架 $(p_1,\ldots,p_5)=(.063,.123,.204,.300,.402)$，由 `dfcrm` 的 `getprior` 校准：目标毒性 $.30$、先验 MTD 为第 4 档、无差异区间半宽 .05。每名患者的周期 1 剂量取后验均值毒性概率最接近 .30 者，并施加不跳级规则。周期 2 用与 3+3 相同的确定性规则，另加安全要求：若
   $$
   \Pr\{\Pr(Y_1=1\ \text{或}\ Y_2=1)>p_T\mid\mathcal D,d\}>\psi_T,
   $$
   则不给周期 2，其中 $p_T=.5,\psi_T=.9$，并假定 $Y_1,Y_2$ 独立以简化计算。
5. **ETEOR**：TEOR（Yin et al., 2006）的两周期扩展。若两个周期都极可能出现毒性、或两个周期都不可能出现疗效，则不给周期 2：
   $$
   \Pr\{\Pr(Y_1=1\ \text{或}\ Y_2=1)>p_T\mid\mathcal D,d\}>\psi_T
   $$
   或
   $$
   \Pr\{\Pr(Z_1=0\ \text{且}\ Z_2=0)>p_E\mid\mathcal D,d\}>\psi_E,
   $$
   其中 $p_T=.6,p_E=.8,\psi_T=\psi_E=.9$，并假定两周期独立。先验用 ESS 校准，$\sigma_\phi^2=20,\sigma_\psi^2=5,\sigma_\theta^2=10$；$\bar\pi_T=.35,\underline\pi_E=.5,p^{escl}=.5,p^\star=.25,q^\star=.1$。

**本机没有 `dfcrm`。** R 脚本只能转录骨架并验证“第 4 档最接近 .30”，不能重跑 `getprior`，也不能跑 `crm`。ECRM 与 ETEOR 的模拟结果全部按原书 Table 10.4 转录，属于“未独立复现的原书结果”，不是本教程跑出来的。这一点必须明确，不能把表值说成“我们模拟得到”。

### 10.5.2 八个情景与数据生成

八个情景的真边际概率 $(p_T,p_E)$ 列在 Table 10.2。前七个用 DTM2 的模型生成；情景 8 用一个很不同的 logistic 回归模型生成，但边际概率与情景 5 相同，用来考察稳健性。

真实数据生成参数：

$$
\sigma_\xi^{2,true}=\sigma_\eta^{2,true}=.5^2,\qquad
\tau^{2,true}=.3^2,\qquad
\rho^{true}=-.2.
$$

对情景 1–7，$\bar\xi^{true}$ 与 $\bar\eta^{true}$ 由匹配

$$
\Pr(\xi_c<0)=\Phi\!\left(0\mid\bar\xi^{true}_{d_c},\sigma_\xi^{2,true}+\tau^{2,true}\right),
\qquad
\Pr(\eta_c<0)=\Phi\!\left(0\mid\bar\eta^{true}_{d_c},\sigma_\eta^{2,true}+\tau^{2,true}\right)
$$

反解。这里的写法在原书是 $\Pr(Y_c<0)$，但 $Y_c$ 是 0/1 变量，严格应写 $\Pr(\xi_c<0)$ 或 $\Pr(Y_c=0)$；见问题 110。

情景 8 的 logistic 生成机制（原书 p.216–217）：

$$
\begin{aligned}
\Pr(Y_1=1\mid d_1)&=p_T(d_1),\\
\Pr(Z_1=1\mid d_1,Y_1)&=\operatorname{logit}^{-1}\{\operatorname{logit}(p_E(d_1))-.34(Y_1-.5)\},\\
\Pr(Y_2=1\mid d_1,d_2,Y_1,Z_1)
&=\operatorname{logit}^{-1}\{\operatorname{logit}(p_T(d_1))+.33d_2+.4(Y_1-.5)-.3(Z_1-.5)\},\\
\Pr(Z_2=1\mid d_1,d_2,Y_1,Z_1,Y_2)
&=\operatorname{logit}^{-1}\{\operatorname{logit}(p_E(d_1))+.76d_2-.22(Y_1-.5)+2.4(Z_1-.5)-1.8(Y_2-.5)\}.
\end{aligned}
$$

注意：情景 8 的周期 2 概率依赖 $Y_1,Z_1$（甚至 $Y_2$），而 DTM2 的模型也允许这种依赖；但生成机制本身不是 DTM2 的潜变量 probit，因此这是一个**模型错配**的稳健性检验。

<div class="table-wrap">
<table class="compact">
<caption>Table 10.2（原书）：模拟研究所用各情景下每个周期的真实边际概率 $(p_T,p_E)^{true}$；情景 8 与情景 5 相同</caption>
<thead>
<tr><th>情景</th><th>周期</th><th>剂量 1</th><th>剂量 2</th><th>剂量 3</th><th>剂量 4</th><th>剂量 5</th></tr>
</thead>
<tbody>
<tr><td rowspan="2">1</td><td>1</td><td>(0.10, 0.02)</td><td>(0.15, 0.03)</td><td>(0.30, 0.05)</td><td>(0.45, 0.08)</td><td>(0.55, 0.10)</td></tr>
<tr><td>2</td><td>(0.13, 0.01)</td><td>(0.18, 0.02)</td><td>(0.33, 0.04)</td><td>(0.48, 0.07)</td><td>(0.58, 0.09)</td></tr>
<tr><td rowspan="2">2</td><td>1</td><td>(0.30, 0.50)</td><td>(0.32, 0.60)</td><td>(0.35, 0.70)</td><td>(0.38, 0.80)</td><td>(0.40, 0.90)</td></tr>
<tr><td>2</td><td>(0.33, 0.45)</td><td>(0.35, 0.55)</td><td>(0.38, 0.65)</td><td>(0.41, 0.75)</td><td>(0.43, 0.85)</td></tr>
<tr><td rowspan="2">3</td><td>1</td><td>(0.05, 0.10)</td><td>(0.18, 0.13)</td><td>(0.20, 0.25)</td><td>(0.40, 0.26)</td><td>(0.50, 0.27)</td></tr>
<tr><td>2</td><td>(0.30, 0.20)</td><td>(0.31, 0.35)</td><td>(0.32, 0.45)</td><td>(0.45, 0.65)</td><td>(0.65, 0.70)</td></tr>
<tr><td rowspan="2">4</td><td>1</td><td>(0.13, 0.06)</td><td>(0.15, 0.18)</td><td>(0.25, 0.35)</td><td>(0.55, 0.38)</td><td>(0.75, 0.40)</td></tr>
<tr><td>2</td><td>(0.20, 0.14)</td><td>(0.25, 0.23)</td><td>(0.35, 0.29)</td><td>(0.50, 0.32)</td><td>(0.80, 0.35)</td></tr>
<tr><td rowspan="2">5</td><td>1</td><td>(0.52, 0.01)</td><td>(0.61, 0.15)</td><td>(0.71, 0.20)</td><td>(0.82, 0.25)</td><td>(0.90, 0.30)</td></tr>
<tr><td>2</td><td>(0.53, 0.04)</td><td>(0.55, 0.20)</td><td>(0.62, 0.25)</td><td>(0.85, 0.27)</td><td>(0.95, 0.33)</td></tr>
<tr><td rowspan="2">6</td><td>1</td><td>(0.25, 0.10)</td><td>(0.28, 0.13)</td><td>(0.30, 0.25)</td><td>(0.40, 0.35)</td><td>(0.50, 0.45)</td></tr>
<tr><td>2</td><td>(0.30, 0.20)</td><td>(0.31, 0.35)</td><td>(0.32, 0.45)</td><td>(0.43, 0.65)</td><td>(0.56, 0.70)</td></tr>
<tr><td rowspan="2">7</td><td>1</td><td>(0.25, 0.10)</td><td>(0.28, 0.13)</td><td>(0.30, 0.25)</td><td>(0.40, 0.38)</td><td>(0.65, 0.40)</td></tr>
<tr><td>2</td><td>(0.30, 0.20)</td><td>(0.31, 0.35)</td><td>(0.32, 0.45)</td><td>(0.43, 0.65)</td><td>(0.66, 0.67)</td></tr>
<tr><td>8</td><td colspan="6">与情景 5 相同的边际概率；用 logistic 模型生成，不是 DTM2 模型</td></tr>
</tbody>
</table>
</div>

**读 Table 10.2 的方法**：每个格子是 $(p_T,p_E)$，不是两个独立表。先看同一情景同一周期内 $p_T$ 与 $p_E$ 是否随剂量上升：R 脚本核对了七个情景的两个周期，全部单调。再看跨情景：情景 1 的 $p_E$ 极低（.01–.10），情景 2 的 $p_E$ 极高（.45–.90），情景 5 的 $p_T$ 极高（.52–.95）。这些差异决定了后面各设计的选择与停止行为。


### 10.5.3 评价指标：伦理指标与未来患者指标

对某一次模拟试验中至少接受一个周期的 $n$ 名患者，定义经验平均总效用

$$
\bar U=\frac1n\sum_{i=1}^n\{U(Y_{i,1},Z_{i,1})+U(Y_{i,2},Z_{i,2})\},
\tag{10.18}
$$

其中未接受周期 2 的患者取 $U(Y_{i,2},Z_{i,2})=U(0,0)$。再对 $N=1{,}000$ 次模拟重复取平均：

$$
\bar{\bar U}=N^{-1}\sum_{r=1}^N \bar U^{(r)}.
\tag{10.19}
$$

$\bar{\bar U}$ 可看作**方法在试验内的伦理可取性**：它衡量实际入组患者平均获得的总效用。DTM2 让患者接受的剂量若比不治疗还差，$q$ 的门控会阻止；因此 $\bar{\bar U}$ 不应低于“所有人都不治疗”的基准（按正确算术为 63，按原书写法为 66）。

另一类指标针对**未来患者**。若试验最终选出方案 $d^{select}=(d_1^{select},d_2^{select})$，未来患者在周期 1 用 $d_1^{select}$ 的期望回报是

$$
Q_1^{sel}(d_1^{select})=\E^{true}\{U(Y_1,Z_1)\mid d_1^{select}\},
\tag{10.20}
$$

周期 2 的期望回报要对周期 1 的 $(y_1,z_1)$ 分布加权：

$$
Q_2^{sel}(d_2^{select})
=\sum_{y_1=0}^1\sum_{z_1=0}^1
\E\{U(Y_2,Z_2)\mid d^{select},y_1,z_1,\theta^{true}\}\,
p(y_1,z_1\mid d_1^{select},\theta^{true}),
\tag{10.21}
$$

其中若 $d_2^{select}(y_1,z_1)=0$，则内层期望取 $U(0,0)$。总期望回报为

$$
Q^{sel}(d^{select})=Q_1^{sel}(d_1^{select})+\lambda Q_2^{sel}(d_2^{select}).
\tag{10.22}
$$

$\bar{\bar U}$ 与 $Q^{sel}$ 回答不同问题：

- $\bar{\bar U}$ 是“这次试验里，患者实际得到多少”；
- $Q^{sel}$ 是“如果把这个方案给未来患者，平均能得多少”。

一个设计可能 $\bar{\bar U}$ 高但 $Q^{sel}$ 低（试验中探索多、患者受益，但最终方案选错）；也可能相反。两个都要看。

经验毒性率与疗效率的定义按“患者–周期”加权：

$$
\Pr(\text{Tox})=\frac1n\sum_{i=1}^n
\frac{\mathbf 1(Y_{i,1}=1)+\delta_{i,2}\mathbf 1(Y_{i,2}=1)}{1+\delta_{i,2}},
\tag{10.23}
$$

$$
\Pr(\text{Eff})=\frac1n\sum_{i=1}^n
\frac{\mathbf 1(Z_{i,1}=1)+\delta_{i,2}\mathbf 1(Z_{i,2}=1)}{1+\delta_{i,2}},
\tag{10.24}
$$

其中 $\delta_{i,2}=1$ 表示患者 $i$ 接受了周期 2。未接受周期 2 的患者分母为 1，只用周期 1 的结局。

**完成试验比例**（% completed trials）是未提前停止的试验比例；其余为提前停止。它衡量设计的“可执行性”，不是“成功率”。一个设计完成率高，可能只是因为它不检查疗效、从不停止，例如情景 1 的 3+3 与 CRM。

### 10.5.4 八个情景的最优方案（Table 10.3）

<div class="table-wrap">
<table class="compact">
<caption>Table 10.3（原书）：以模拟真值 $\theta^{true}$ 计算的八个情景最优动作；后四列为给定 $d_1^{opt}$ 后按周期 1 结局 $(y_1,z_1)$ 选择的 $d_2^{opt}$，0 = 不治疗</caption>
<thead>
<tr><th>情景</th><th>$d_1^{opt}$</th><th>$(0,0)$</th><th>$(0,1)$</th><th>$(1,0)$</th><th>$(1,1)$</th></tr>
</thead>
<tbody>
<tr><td>1</td><td>0</td><td>0</td><td>0</td><td>0</td><td>0</td></tr>
<tr><td>2</td><td>5</td><td>5</td><td>5</td><td>4</td><td>4</td></tr>
<tr><td>3</td><td>3</td><td>4</td><td>4</td><td>2</td><td>2</td></tr>
<tr><td>4</td><td>3</td><td>3</td><td>3</td><td>0</td><td>0</td></tr>
<tr><td>5</td><td>0</td><td>0</td><td>0</td><td>0</td><td>0</td></tr>
<tr><td>6</td><td>5</td><td>4</td><td>4</td><td>4</td><td>4</td></tr>
<tr><td>7</td><td>4</td><td>4</td><td>4</td><td>3</td><td>3</td></tr>
<tr><td>8</td><td>5</td><td>5</td><td>3</td><td>4</td><td>4</td></tr>
</tbody>
</table>
</div>

逐行读：

- **情景 1**：$d_1^{opt}=0$，所有分支 0。所有剂量疗效都很低，最优做法是不治疗；DTM2 应提前停止。
- **情景 2**：$d_1=5$ 最优；无毒性时 $d_2=5$，有毒性时 $d_2=4$。疗效极高，值得承担较高毒性。
- **情景 3**：$d_1=3$；$Y_1=0$ 时 $d_2=4$（升一档），$Y_1=1$ 时 $d_2=2$（降一档）；与 $Z_1$ 无关。这是最直观的“个体内适应”：同一 $d_1$，周期 2 因毒性结局分流。
- **情景 4**：$d_1=3$；按 Table 10.3，$Y_1=0$ 时 $d_2=3$，$Y_1=1$ 时 $d_2=0$。与 Table 10.1 的 $(1,1)$ 分支冲突（问题 107）。
- **情景 5**：$d_1^{opt}=0$；最低剂量就太毒，最优是不治疗，DTM2 应提前停止。
- **情景 6**：$d_1=5$；$d_2=4$ 对所有分支。虽然 $d_1=5$ 最优，但周期 2 统一降一档。
- **情景 7**：$d_1=4$；$Y_1=0$ 时 $d_2=4$，$Y_1=1$ 时 $d_2=3$。剂量 4、5 的毒性与疗效都比情景 6 差，因此 $d_1^{opt}$ 从 5 降到 4。
- **情景 8**：$d_1=5$；$(0,0)$ 时 $d_2=5$，$(0,1)$ 时 $d_2=3$，$(1,0)$ 与 $(1,1)$ 时 $d_2=4$。这是唯一一行“无毒性但有效”反而降得更多（5→3）的情景：生成机制与 DTM2 模型不同，最优动作也随之改变。

**注意 0 的含义**：0 不是“剂量 0”，而是“该周期不治疗”。在 Table 10.3 中，$d_1^{opt}=0$ 意味着整个研究不治疗；$d_2^{opt}=0$ 只意味着该患者周期 2 不治疗，周期 1 仍已治疗。

### 10.5.5 模拟结果（Table 10.4）

<div class="table-wrap">
<table class="compact">
<caption>Table 10.4（原书）：DTM2 与 3+3a、3+3b、ECRM、ETEOR 的两周期扩展在八个情景下的模拟结果；$\bar{\bar U}$ 为平均总效用，$Q^{sel}$ 为所选方案给未来患者的期望回报，% completed 为未提前停止的试验比例；NA = 原书未给</caption>
<thead>
<tr><th>情景</th><th>指标</th><th>DTM2</th><th>(3+3)a</th><th>(3+3)b</th><th>ECRM</th><th>ETEOR</th></tr>
</thead>
<tbody>
<tr><td rowspan="5">1</td><td>$\bar{\bar U}$</td><td>66.48</td><td>59.27</td><td>58.81</td><td>56.56</td><td>61.90</td></tr>
<tr><td>$Q^{sel}$</td><td>57.77</td><td>54.36</td><td>52.30</td><td>51.75</td><td>52.43</td></tr>
<tr><td>Pr(Tox)</td><td>0.25</td><td>0.22</td><td>0.23</td><td>0.27</td><td>0.25</td></tr>
<tr><td>Pr(Eff)</td><td>0.07</td><td>0.03</td><td>0.03</td><td>0.05</td><td>0.07</td></tr>
<tr><td>% completed</td><td>2.3</td><td>88.6</td><td>96.5</td><td>99.6</td><td>4.4</td></tr>

<tr><td rowspan="5">2</td><td>$\bar{\bar U}$</td><td>136.35</td><td>124.36</td><td>118.32</td><td>115.86</td><td>122.13</td></tr>
<tr><td>$Q^{sel}$</td><td>135.76</td><td>103.85</td><td>104.48</td><td>102.43</td><td>108.47</td></tr>
<tr><td>Pr(Tox)</td><td>0.39</td><td>0.30</td><td>0.33</td><td>0.36</td><td>0.35</td></tr>
<tr><td>Pr(Eff)</td><td>0.72</td><td>0.58</td><td>0.55</td><td>0.56</td><td>0.60</td></tr>
<tr><td>% completed</td><td>99.4</td><td>39.2</td><td>64.7</td><td>95.6</td><td>78.2</td></tr>

<tr><td rowspan="5">3</td><td>$\bar{\bar U}$</td><td>94.23</td><td>85.95</td><td>85.75</td><td>89.93</td><td>88.04</td></tr>
<tr><td>$Q^{sel}$</td><td>84.39</td><td>77.98</td><td>80.14</td><td>78.43</td><td>78.47</td></tr>
<tr><td>Pr(Tox)</td><td>0.38</td><td>0.27</td><td>0.27</td><td>0.30</td><td>0.26</td></tr>
<tr><td>Pr(Eff)</td><td>0.38</td><td>0.27</td><td>0.27</td><td>0.33</td><td>0.28</td></tr>
<tr><td>% completed</td><td>79.4</td><td>96.6</td><td>99.2</td><td>100.0</td><td>78.50</td></tr>

<tr><td rowspan="5">4</td><td>$\bar{\bar U}$</td><td>75.84</td><td>81.81</td><td>80.12</td><td>85.40</td><td>84.94</td></tr>
<tr><td>$Q^{sel}$</td><td>69.49</td><td>74.92</td><td>75.76</td><td>78.67</td><td>78.87</td></tr>
<tr><td>Pr(Tox)</td><td>0.51</td><td>0.25</td><td>0.26</td><td>0.29</td><td>0.28</td></tr>
<tr><td>Pr(Eff)</td><td>0.29</td><td>0.22</td><td>0.21</td><td>0.29</td><td>0.27</td></tr>
<tr><td>% completed</td><td>96.7</td><td>83.2</td><td>94.7</td><td>99.4</td><td>81.7</td></tr>

<tr><td rowspan="5">5</td><td>$\bar{\bar U}$</td><td>66.65</td><td>52.87</td><td>52.72</td><td>50.41</td><td>NA</td></tr>
<tr><td>$Q^{sel}$</td><td>50.64</td><td>40.66</td><td>40.70</td><td>40.61</td><td>NA</td></tr>
<tr><td>Pr(Tox)</td><td>0.84</td><td>0.43</td><td>0.44</td><td>0.53</td><td>NA</td></tr>
<tr><td>Pr(Eff)</td><td>0.35</td><td>0.08</td><td>0.04</td><td>0.03</td><td>NA</td></tr>
<tr><td>% completed</td><td>0.4</td><td>6.8</td><td>20.0</td><td>9.0</td><td>0.0</td></tr>

<tr><td rowspan="5">6</td><td>$\bar{\bar U}$</td><td>96.43</td><td>82.82</td><td>79.27</td><td>81.50</td><td>86.14</td></tr>
<tr><td>$Q^{sel}$</td><td>92.78</td><td>70.30</td><td>71.28</td><td>71.29</td><td>76.24</td></tr>
<tr><td>Pr(Tox)</td><td>0.45</td><td>0.28</td><td>0.32</td><td>0.32</td><td>0.32</td></tr>
<tr><td>Pr(Eff)</td><td>0.41</td><td>0.24</td><td>0.23</td><td>0.25</td><td>0.29</td></tr>
<tr><td>% completed</td><td>90.9</td><td>51.5</td><td>74.7</td><td>97.6</td><td>58.3</td></tr>

<tr><td rowspan="5">7</td><td>$\bar{\bar U}$</td><td>91.88</td><td>82.66</td><td>79.31</td><td>80.99</td><td>86.32</td></tr>
<tr><td>$Q^{sel}$</td><td>84.91</td><td>70.28</td><td>71.27</td><td>71.16</td><td>76.34</td></tr>
<tr><td>Pr(Tox)</td><td>0.47</td><td>0.28</td><td>0.32</td><td>0.32</td><td>0.32</td></tr>
<tr><td>Pr(Eff)</td><td>0.38</td><td>0.24</td><td>0.22</td><td>0.25</td><td>0.29</td></tr>
<tr><td>% completed</td><td>90.3</td><td>51.4</td><td>73.6</td><td>97.5</td><td>58.7</td></tr>

<tr><td rowspan="5">8</td><td>$\bar{\bar U}$</td><td>95.92</td><td>80.24</td><td>76.09</td><td>79.83</td><td>80.75</td></tr>
<tr><td>$Q^{sel}$</td><td>93.22</td><td>68.23</td><td>69.26</td><td>69.28</td><td>70.73</td></tr>
<tr><td>Pr(Tox)</td><td>0.54</td><td>0.34</td><td>0.36</td><td>0.37</td><td>0.34</td></tr>
<tr><td>Pr(Eff)</td><td>0.45</td><td>0.25</td><td>0.22</td><td>0.27</td><td>0.27</td></tr>
<tr><td>% completed</td><td>84.7</td><td>49.4</td><td>73.2</td><td>97.6</td><td>57.9</td></tr>
</tbody>
</table>
</div>

```html
<div class="viz" data-viz id="viz-10-sim">
  <div class="viz-head">
    <p class="viz-title">教程图 10-E（重画 Table 10.4）　五种设计、八个情景、五个指标</p>
    <p class="viz-sub">选择情景与指标，比较 DTM2 与四个两周期扩展设计。数值全部转录自原书 Table 10.4；本教程没有重跑这些模拟。DTM2 用橙色高亮。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:360px">
        <label>模拟情景</label>
        <div style="display:flex;gap:5px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-scen="0">1</button><button class="btn" data-scen="1">2</button><button class="btn" data-scen="2">3</button><button class="btn" data-scen="3">4</button><button class="btn" data-scen="4">5</button><button class="btn" data-scen="5">6</button><button class="btn" data-scen="6">7</button><button class="btn" data-scen="7">8</button>
        </div>
      </div>
      <div class="ctl" style="min-width:330px">
        <label>指标</label>
        <div style="display:flex;gap:5px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-crit="U">平均效用 U</button><button class="btn" data-crit="Q">Qsel</button><button class="btn" data-crit="T">Pr(Tox)</button><button class="btn" data-crit="E">Pr(Eff)</button><button class="btn" data-crit="C">完成 %</button>
        </div>
      </div>
    </div>
    <div id="fig-10-sim" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-10-sim"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>DTM2</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>3+3a</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>3+3b</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>ECRM</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>ETEOR</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-10-sim");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-10-sim");
    var names = ["DTM2","3+3a","3+3b","ECRM","ETEOR"];
    var colors = ["var(--series-2)","var(--series-1)","var(--series-3)","var(--series-4)","var(--series-5)"];
    var D = [
      {U:[66.48,59.27,58.81,56.56,61.90],Q:[57.77,54.36,52.30,51.75,52.43],T:[.25,.22,.23,.27,.25],E:[.07,.03,.03,.05,.07],C:[2.3,88.6,96.5,99.6,4.4]},
      {U:[136.35,124.36,118.32,115.86,122.13],Q:[135.76,103.85,104.48,102.43,108.47],T:[.39,.30,.33,.36,.35],E:[.72,.58,.55,.56,.60],C:[99.4,39.2,64.7,95.6,78.2]},
      {U:[94.23,85.95,85.75,89.93,88.04],Q:[84.39,77.98,80.14,78.43,78.47],T:[.38,.27,.27,.30,.26],E:[.38,.27,.27,.33,.28],C:[79.4,96.6,99.2,100.0,78.50]},
      {U:[75.84,81.81,80.12,85.40,84.94],Q:[69.49,74.92,75.76,78.67,78.87],T:[.51,.25,.26,.29,.28],E:[.29,.22,.21,.29,.27],C:[96.7,83.2,94.7,99.4,81.7]},
      {U:[66.65,52.87,52.72,50.41,null],Q:[50.64,40.66,40.70,40.61,null],T:[.84,.43,.44,.53,null],E:[.35,.08,.04,.03,null],C:[0.4,6.8,20.0,9.0,0.0]},
      {U:[96.43,82.82,79.27,81.50,86.14],Q:[92.78,70.30,71.28,71.29,76.24],T:[.45,.28,.32,.32,.32],E:[.41,.24,.23,.25,.29],C:[90.9,51.5,74.7,97.6,58.3]},
      {U:[91.88,82.66,79.31,80.99,86.32],Q:[84.91,70.28,71.27,71.16,76.34],T:[.47,.28,.32,.32,.32],E:[.38,.24,.22,.25,.29],C:[90.3,51.4,73.6,97.5,58.7]},
      {U:[95.92,80.24,76.09,79.83,80.75],Q:[93.22,68.23,69.26,69.28,70.73],T:[.54,.34,.36,.37,.34],E:[.45,.25,.22,.27,.27],C:[84.7,49.4,73.2,97.6,57.9]}
    ];
    var scen = 0, crit = "U";
    var critName = {U:"平均总效用 U",Q:"Qsel",T:"Pr(Tox)",E:"Pr(Eff)",C:"完成试验 %"};
    function fmtVal(v) {
      if (v === null) return "NA";
      if (crit === "C") return v.toFixed(1) + "%";
      if (crit === "T" || crit === "E") return v.toFixed(2);
      return v.toFixed(2);
    }
    function fmtGap(v) {
      if (crit === "C") return v.toFixed(1);
      return v.toFixed(2);
    }
    function draw() {
      var vals = D[scen][crit];
      var max = 0;
      for (var i = 0; i < 5; i++) if (vals[i] !== null && vals[i] > max) max = vals[i];
      var yMax = crit === "C" ? 105 : max * 1.14;
      var yMin = 0;
      var chart = new Chart(host, {
        height: 330, xDomain: [0.4, 5.6], yDomain: [yMin, yMax],
        xTickValues: [1,2,3,4,5], yTicks: 5,
        xLabel: "设计", yLabel: critName[crit] + (crit === "C" ? " (%)" : ""),
        xFormat: function (v) { return names[v-1]; },
        yFormat: function (v) { return crit === "C" ? v.toFixed(0) : (crit === "T" || crit === "E" ? v.toFixed(2) : v.toFixed(0)); },
        margin: { top: 22, right: 20, bottom: 48, left: 78 }
      }).setScales([0.4,5.6], [yMin,yMax]).axes();
      for (var j = 0; j < 5; j++) {
        var v = vals[j];
        if (v === null) {
          chart.text(chart.x(j+1), chart.y(yMax * .12), "NA", { anchor: "middle", size: 11, color: "var(--ink-2)" });
        } else {
          chart.rect(j + .68, 0, .64, v, { color: colors[j], opacity: j === 0 ? .82 : .58 });
          chart.text(chart.x(j+1), chart.y(v + yMax * .03), (crit === "C" ? v.toFixed(1) : (crit === "T" || crit === "E" ? v.toFixed(2) : v.toFixed(1))), { anchor: "middle", size: 10, color: "var(--ink)" });
        }
      }
      var best = null, bestI = -1;
      for (var k = 0; k < 5; k++) if (vals[k] !== null) { if (best === null || vals[k] > best) { best = vals[k]; bestI = k; } }
      var rank = 1;
      for (var q = 0; q < 5; q++) if (vals[q] !== null && vals[q] > vals[0]) rank++;
      var dtmTxt = fmtVal(vals[0]);
      var bestTxt = fmtVal(best);
      var gapTxt = vals[0] === null ? "NA" : fmtGap(vals[0] - best);
      out.innerHTML = "<strong>情景 " + (scen+1) + "，指标 " + critName[crit] + "：DTM2 = " +
        dtmTxt + "；排名 " + rank + "/5。</strong> 最佳是 " + names[bestI] + "（" +
        bestTxt + "），DTM2 与最佳的差距 = " + gapTxt +
        "。<br><span class='muted'>全部 1,000 次模拟的结果由原书 Table 10.4 转录；本教程未重跑 DTM2/ECRM/ETEOR 模拟，也未安装 dfcrm。</span>";
    }
    var scenBtns = document.querySelectorAll("#viz-10-sim [data-scen]");
    var critBtns = document.querySelectorAll("#viz-10-sim [data-crit]");
    Array.prototype.forEach.call(scenBtns, function (b) {
      b.addEventListener("click", function () {
        scen = +b.getAttribute("data-scen");
        Array.prototype.forEach.call(scenBtns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    Array.prototype.forEach.call(critBtns, function (b) {
      b.addEventListener("click", function () {
        crit = b.getAttribute("data-crit");
        Array.prototype.forEach.call(critBtns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 10.5.6 结果怎么读

**情景 1：药物基本无效。** Table 10.2 显示剂量 1–3 安全、4–5 太毒，所有剂量疗效都很低。此时给任何剂量都几乎没有获益。

- DTM2 的 $\bar{\bar U}=66.48$；按原书写法接近“不治疗”的 66，按正确算术（63）则高 3.48。差别来自问题 101，但结论不变：DTM2 远高于其他设计（次高 ETEOR 61.90）。
- DTM2 的基于效用的停止规则有 97.7% 的时候正确提前停止；ETEOR 为 95.6%。
- 3+3 与 CRM 分别有 88.6%、96.5%、99.6% 的试验做到结束，因为它们**忽略疗效**。这是在“药物无效”时最危险的错误：试验把患者暴露在无获益的剂量下，只为探索安全性。
- 这不是两周期特有的问题；单周期 Ⅰ–Ⅱ 期与 Ⅰ 期比较时也会看到。但在两周期中，忽略疗效会让患者在两个周期都接受无效治疗，损失更大。

**情景 2：疗效很高，值得承担更高毒性。** $p_E$ 从 .50 升到 .90（周期 1），.45 升到 .85（周期 2）；$p_T$ 只从 .30 升到 .40。

- 最优 $d_1=5$，周期 2 用 4 或 5。
- DTM2 的 $\bar{\bar U}=136.35$，远高于次高 3+3a 的 124.36；$Q^{sel}=135.76$，远高于 ETEOR 的 108.47。
- DTM2 的 Pr(Eff)=.72，其他为 .55–.60；Pr(Tox)=.39，略高。它用更高的毒性换更高的疗效，这正是效用函数允许的权衡。
- 注意 3+3a 的完成率只有 39.2%，ECRM 95.6%；完成率低不一定是坏事：它可能因为毒性/无效提前停止，节省患者。但这里 3+3a 的 $Q^{sel}$ 也低，说明它没有很好地利用高疗效。

**情景 3：个体内适应最明显。** 最优 $d_1=3$；$Y_1=0$ 时 $d_2=4$，$Y_1=1$ 时 $d_2=2$，与 $Z_1$ 无关。

- 3+3a、3+3b、ECRM 常选 $d_1=3$，因为 $d_1=3$ 的毒性概率接近 .30；但它们的确定性规则在 $Y_1=0$ 时把 $d_2$ 固定为 $d_1=3$，而真实最优是 $d_2=4$：它们不能根据 $Z_1$ 在周期 2 升档。原书这里写“它们从不在 $(d_1,Y_1)=(3,0)$ 时选 $d_2=2$”，并说原因是“忽略 $Z_1$、$Y_1=0$ 也不允许递增”；但 Table 10.3 的真实最优是 4，不是 2，句子指认的目标剂量与表不符（问题 111）。DTM2 则可以根据 $Z_1$ 与效用选择 4 或 2。
- DTM2 的 $\bar{\bar U}=94.23$、$Q^{sel}=84.39$、Pr(Eff)=.38，均最高；Pr(Tox)=.38，也最高。它用更高的毒性换更高的疗效。
- 这是“个体内自适应”价值的直接证据：同样的 $d_1$，周期 2 因 $Y_1$ 分流。

**情景 4：DTM2 的“坏情景”。** 这个情景对 DTM2 有挑战，对其他四种设计有利。

- 最优 $d_1=3$ 因为其毒性 .25 最接近 .30。除 $(Y_1,Z_1)=(0,1)$ 外，$d_2^{opt}$ 与 3+3a、3+3b、ECRM 的确定性规则完全相同。按原书说法，这个例外约 5% 的时间发生；但由 Table 10.2 的 $p_T=.25,p_E=.35$ 与诱导相关，$P(0,1)\approx.26$，不是 5%。原书的“5%”没有给出计算依据（问题 108）。
- 因此这些“只看毒性”的方法在情景 4 几乎直接命中真实最优，ECRM 的 $\bar{\bar U}=85.40$、$Q^{sel}=78.67$，高于 DTM2 的 75.84 与 69.49；ETEOR 的 $Q^{sel}=78.87$ 也高于 DTM2。
- DTM2 的 $\bar{\bar U}$ 与 $Q^{sel}$ 较小，是因为它用随机搜索确定最优动作，判定标准比其他方法宽泛得多；它在周期 1 常探索比 $d_1^{opt}$ 更高的剂量（$d_1=5$ 可接受，且给定 $d_1=5$ 时许多 $d_2$ 可接受）。这揭示了“更广泛探索”的代价：当真实最优恰好是简单的剂量–毒性规则时，复杂方法可能因探索而损失效率。
- 这也是 DTM2 并非“在所有情景都最好”的证据。**不要把 Table 10.4 读成“DTM2 全面胜出”。**

**情景 5：最低剂量就太毒。** $p_T$ 从 .52 升到 .90，最低剂量周期 1 就已超过可接受范围。

- 所有方法大多提前停止；DTM2 的完成率 0.4%，ETEOR 0.0%，3+3a 6.8%，3+3b 20.0%，ECRM 9.0%。
- DTM2 的 $\bar{\bar U}=66.65$，接近不治疗基准；Pr(Tox)=.84 看起来高，但这是“少数被治疗的患者”中的经验率，不能与完成率高的设计直接比。分母不同：DTM2 只治疗了很少的患者，且这些患者可能接受了最高毒性剂量。
- ETEOR 在此情景全为 NA；原书没有解释为什么没有结果（问题 109）。不能把 NA 当成 0，也不能说 ETEOR 表现最好。
- $Q^{sel}=50.64$ 低于 $\bar{\bar U}$，说明最终选出的方案给未来患者的期望回报并不高；这是因为试验证据不足以选出一个好的方案，而不是“试验内患者受害”。

**情景 6 与 7：低剂量相同，高剂量不同。** 两情景在剂量 1–3 的真毒性与真疗效完全相同；剂量 4、5 上，情景 7 的毒性更高、疗效更低。

- 因此情景 7 的 $d_1^{opt}=4$，情景 6 的 $d_1^{opt}=5$（Table 10.3）。
- 其他四种设计因为“剂量 3 的 $\pi_T$ 最接近 .3”，表现非常相似；DTM2 的 $\bar{\bar U}$ 与 $Q^{sel}$ 又高出很多（情景 6：96.43/92.78；情景 7：91.88/84.91）。
- 这说明 DTM2 不只是“选毒性最接近 .3 的剂量”，而是把疗效与周期 2 的收益纳入目标。

**情景 8：模型错配下的稳健性。** 数据由 logistic 模型生成，与 DTM2 的潜变量 probit 不同，但边际概率与情景 5 相同。

- DTM2 的 $\bar{\bar U}=95.92$、$Q^{sel}=93.22$，远高于次高 ETEOR 的 80.75/70.73；Pr(Tox)=.54，Pr(Eff)=.45。
- 原书把这种优势归因于两点：DTM2 用两周期效用函数刻画疗效–毒性权衡，并以此作为提前停止依据；其底层剂量–结局概率模型对生成机制有一定稳健性。
- 但“稳健”不等于“正确”。DTM2 的模型仍是潜变量 probit；若真实机制严重偏离（例如强非单调、周期效应、未测协变量），不能保证优势。情景 8 只检验了一种错配。

**总体模式**：DTM2 在 8 个情景中的 7 个取得最高的 $\bar{\bar U}$ 与 $Q^{sel}$；平均比次优设计高 9.38 个效用单位（范围 4.30–15.17）；唯一例外是情景 4，ECRM 在 $\bar{\bar U}$ 上高 9.56、ETEOR 在 $Q^{sel}$ 上高 9.38。DTM2 的 Pr(Tox) 通常高于 3+3 与 CRM，因为它愿意用毒性换疗效；这正是效用函数的设计意图，不是缺陷。但更高的毒性需要临床与监管接受度，不能只看 $\bar{\bar U}$。

### 10.5.7 解释的边界

原书的模拟结论有四个边界：

1. **只有两个周期**。三个及以上周期的 DTR 需要更复杂的 Bellman 递归与状态空间；本章方法不能直接套。
2. **只有二元毒性/疗效**。有序结局、时间–事件结局需要不同的似然与效用；原书在 10.1 提到一般问题可用有序或时间–事件结局，但本章只做二元。
3. **没有基线协变量**。年龄、疾病严重性、体能状态等本应进入状态 $(d_1,Y_1,Z_1)$；原书明确说这是重要扩展。没有协变量时，方案对所有患者相同（除周期 1 结局外），不能做协变量特异定制。
4. **单调剂量效应**。次序约束 (10.3) 假设毒性与疗效随剂量随机递增；对生物制品、免疫治疗、靶向药，这个假设可能不成立（第 9 章正是处理非单调 MTA）。去掉约束会改变后验与最优动作。

另外，DTM2 的计算成本高：每个患者、每次决策都要算四维正态积分或跑 MCMC；$\mathcal A_2$ 对每个 $(d_1,Y_1,Z_1)$ 都要重算。原书用 1,000 次模拟、每次 60 患者、5 剂量，计算量已经不小；真实试验中还要考虑 MCMC 收敛、先验敏感性、方案可执行性。

---

## 案例

### 案例 10.1　一位患者的周期 2 决策

患者 A：周期 1 用 $d_1=3$，观察到 $Y_1=0,Z_1=0$。由 Table 10.1：

$$
Q_2(d_2,3,0,0,\theta^{true})=(36.0,39.5,39.7,36.3,27.2).
$$

- $d_2=5$ 的 27.2 低于 $U(0,0)=35$，不可接受；
- 其余四个剂量可接受，$\mathcal A_2=\{1,2,3,4\}$；
- 最大是 $d_2=3$ 的 39.7，故 $d_2^{opt}=3$。

患者 B：同样 $d_1=3$，但 $Y_1=1,Z_1=0$。同一块第三行：

$$
Q_2(d_2,3,1,0,\theta^{true})=(30.3,32.8,32.1,28.4,21.5).
$$

五个值全部低于 35；$\mathcal A_2=\emptyset$，$d_2^{opt}=0$，周期 2 不给药。

**同一 $d_1$、不同 $Y_1$，周期 2 的决策从“用 3”变成“不治疗”。** 这就是 DTM2 与固定剂量对的分野。注意：患者 B 的 $Z_1=0$ 不是唯一决定因素；若 $Z_1=1$（即 $(3,1,1)$ 行），严格降档规则允许 $d_2=1$ 或 2，$d_2=2$ 的 $Q_2=42.3>35$，最优会变成 2。可见同一 $Y_1=1$ 下，$Z_1$ 仍可能改变周期 2 的决策；Table 10.1 与 Table 10.3 的冲突正在这个分支（问题 107）。

### 案例 10.2　情景 3 的方案为什么“只看毒性”

Table 10.3 情景 3：$d_1^{opt}=3$；$Y_1=0$ 时 $d_2^{opt}=4$；$Y_1=1$ 时 $d_2^{opt}=2$；与 $Z_1$ 无关。为什么疗效结局不影响周期 2 的剂量？

这不是模型忽略了 $Z_1$，而是**在这个具体情景与效用下**，$Z_1$ 的信息不足以改变最优动作。周期 2 的剂量选择主要由 $Y_1$ 驱动：$Y_1=1$ 说明患者对 3 档的毒性耐受差，周期 2 必须降到 2；$Y_1=0$ 说明可以升到 4。$Z_1$ 对周期 2 的增量信息被 $Y_1$ 与剂量–疗效关系覆盖，效用差没有大到改变 $\arg\max$。

对比情景 8：$Z_1$ 改变了周期 2 的最优剂量（$(0,0)\to5$，$(0,1)\to3$）。所以“$Z_1$ 是否影响决策”是情景相关的，不是方法固定的。读 Table 10.3 时不要以为 DTM2 总是忽略疗效。

### 案例 10.3　情景 5 的提前停止

情景 5 的 $p_T$ 在最低剂量就是 .52，远高于通常的可接受上限。Table 10.4：

- DTM2 完成率 0.4%（即 99.6% 提前停止），$\bar{\bar U}=66.65$；
- ETEOR 完成率 0.0%，但所有指标 NA；
- 3+3a 完成 6.8%，$\bar{\bar U}=52.87$；
- 3+3b 完成 20.0%，$\bar{\bar U}=52.72$；
- ECRM 完成 9.0%，$\bar{\bar U}=50.41$。

DTM2 的 $\bar{\bar U}$ 接近不治疗基准，说明它没有让大量患者接受高毒治疗；3+3/CRM 的 $\bar{\bar U}$ 更低，说明它们即使在“最低剂量就太毒”的情景下仍继续治疗，导致患者承受毒性而无获益。完成率低在这里是**好事**：它表示设计识别了“不值得继续”。

但 DTM2 的 Pr(Tox)=.84 看起来很高。这是条件在“被治疗的患者”上的经验率：DTM2 只治疗了极少数患者（完成率 0.4%），这些患者可能接受了探索性的高剂量，因此毒性率高。不能把 .84 与完成率 90% 的设计的 .28 直接比较；分母与患者组成不同。读运行特性表时，永远要同时看 $\bar{\bar U}$、Pr(Tox)、Pr(Eff)、完成率与样本量，不能只挑一个数。

---

## 10.6 R 复算：哪些能算，哪些不能算

`code/chapter-10.R` 用 base R + `mvtnorm` 4.1.1 实跑。它做的是：

1. 效用矩阵与不治疗回报的算术（指出 66 vs 63）；
2. 400 vs (200,200) 的短视/全局比较与阈值；
3. Table 10.2 的七个情景单调性检查；
4. 情景 4 的潜变量均值、边际方差、诱导相关；
5. Table 10.1 的全部 20 行可接受集/$d_2^{opt}$ 审计（严格降档规则）；
6. 用模型边际与诱导相关近似重建 $q_1$ 列，并报告与印刷值的差异；
7. Table 10.3 的八情景方案与规则一致性；
8. Table 10.4 的排名、DTM2 差距、平均优势；
9. AR(ε) 集合与 ε/2 的数值例；
10. ECRM 骨架的转录检查与 `dfcrm` 缺失声明。

它**没有**做：拟合 DTM2 的潜变量 probit、跑 MCMC、模拟 1,000 次试验、复现 ECRM/ETEOR 的模拟。所有 Table 10.4 的模拟值都是原书转录，不是本脚本输出。

运行命令：

```bash
cd "/Users/lerist/work/翻译/claude tutorial/bayesian-phase-i-ii-designs"
Rscript code/chapter-10.R
```

实际输出（R 4.6.0，exit 0，原样贴入）：

```text
R version: R version 4.6.0 (2026-04-24) 
mvtnorm version: 1.4.1 

== 1. Utility scale and no-treatment arithmetic ==
   Z
Y    0   1
  0 35 100
  1  0  65
U(0,0) > U(1,0)? TRUE 
U(0,1) > U(1,1)? TRUE 
With lambda = 0.8, two-cycle no-treatment payoff = 35.0 + 0.8*35.0 = 63.0
The book states 66 at printed p.220; the stated arithmetic gives 63.
If lambda were 0.9, the value would be 66.5 .

== 2. The 400 versus (200,200) example ==
d1=400: total response = 0.60 (one cycle only)
(200,200): total response = 0.50 + (1-0.50)*0.40 = 0.70
Global advantage of (200,200) over 400 = 0.10
(200,200) beats 400 iff p_second > (0.60-0.50)/(1-0.50) = 0.20

== 3. Table 10.2 monotonicity checks ==
S1 : toxicity monotone = TRUE ; efficacy monotone = TRUE 
S2 : toxicity monotone = TRUE ; efficacy monotone = TRUE 
S3 : toxicity monotone = TRUE ; efficacy monotone = TRUE 
S4 : toxicity monotone = TRUE ; efficacy monotone = TRUE 
S5 : toxicity monotone = TRUE ; efficacy monotone = TRUE 
S6 : toxicity monotone = TRUE ; efficacy monotone = TRUE 
S7 : toxicity monotone = TRUE ; efficacy monotone = TRUE 
Scenario 8 uses the same marginals as Scenario 5 by construction.

== 4. Scenario 4 latent-probit quantities ==
sigma_xi = sigma_eta = 0.5, tau = 0.3, rho = -0.2
within-cycle variance = 0.25 + 0.09 = 0.34; sd = 0.5831
Cov(xi,eta) = rho*tau^2 = -0.0180; Corr(xi,eta) = -0.0529
Dose-specific cycle 1 means that match Table 10.2 Scenario 4:
d    pT       pE       xibar    etabar  
1    0.13     0.06     -0.6568  -0.9066 
2    0.15     0.18     -0.6043  -0.5337 
3    0.25     0.35     -0.3933  -0.2247 
4    0.55     0.38     0.0733   -0.1781 
5    0.75     0.40     0.3933   -0.1477 
Check P(Y=1)=Phi(xibar/sd): 0.250 

== 5. Table 10.1: acceptable set and optimal d2 under the strict no-escalation rule ==
Rule used: if Y1=1 then d2 <= d1-1; d2=0 means no cycle 2.
d1   outcome q1       q2 vector              A2       d2opt   
1    (0,0)   66.2     37.3 41.4 41.9 38.5 29.7 1,2,3,4  3       
1    (0,1)   66.2     48.2 55.1 56.8 54.0 45.0 1,2,3,4,5 3       
1    (1,0)   66.2     30.6 33.6 33.1 29.6 23.3 empty    NT      
1    (1,1)   66.2     41.2 47.2 48.0 44.8 38.2 empty    NT      
2    (0,0)   73.4     36.5 40.3 40.7 37.3 28.4 1,2,3,4  3       
2    (0,1)   73.4     45.1 51.4 52.9 50.1 41.2 1,2,3,4,5 3       
2    (1,0)   73.4     30.1 32.9 32.3 28.7 22.3 empty    NT      
2    (1,1)   73.4     38.4 43.7 44.3 41.1 34.5 1        1       
3    (0,0)   80.6     36.0 39.5 39.7 36.3 27.2 1,2,3,4  3       
3    (0,1)   80.6     43.3 49.2 50.6 47.7 38.7 1,2,3,4,5 3       
3    (1,0)   80.6     30.3 32.8 32.1 28.4 21.5 empty    NT      
3    (1,1)   80.6     37.3 42.3 42.8 39.5 32.5 1,2      2       
4    (0,0)   69.7     37.2 40.9 41.4 38.2 28.7 1,2,3,4  3       
4    (0,1)   69.7     44.4 50.5 52.1 49.5 40.1 1,2,3,4,5 3       
4    (1,0)   69.7     32.1 34.9 34.4 30.7 22.9 empty    NT      
4    (1,1)   69.7     39.2 44.3 45.0 41.7 33.9 1,2,3    3       
5    (0,0)   68.2     38.1 42.0 42.8 39.8 30.1 1,2,3,4  3       
5    (0,1)   68.2     45.3 51.5 53.5 51.0 41.5 1,2,3,4,5 3       
5    (1,0)   68.2     33.0 35.9 35.5 31.9 23.7 2,3      2       
5    (1,1)   68.2     40.1 45.3 46.2 43.0 34.8 1,2,3,4  3       

Comparison with the printed dopt2 column:
     [,1] [,2] [,3] [,4]
[1,]    3    3    0    0
[2,]    3    3    0    1
[3,]    3    3    0    2
[4,]    3    3    0    3
[5,]    3    3    2    3
     [,1] [,2] [,3] [,4]
[1,]    3    3    0    0
[2,]    3    3    0    1
[3,]    3    3    0    2
[4,]    3    3    0    3
[5,]    3    3    2    3
All printed optima reproduced by the strict rule: TRUE 
Note: d1=2,(1,1) chooses d2=1 even though q2(2)=43.7 > q2(1)=38.4;
      this is only consistent if d2=d1 is treated as forbidden after Y1=1.

== 6. Approximate q1 = E[U(Y1,Z1)] + lambda E[q2(d2opt)] ==
This uses the model-induced bivariate normal law for (Y1,Z1)
and the rounded q2 values in Table 10.1. It is a check, not a refit.
d1=1: p00=0.817 p01=0.053 p10=0.123 p11=0.007; E[U]=34.35; q1 approx=67.79; printed=66.20; diff=+1.59
d1=2: p00=0.694 p01=0.156 p10=0.126 p11=0.024; E[U]=41.45; q1 approx=74.91; printed=73.40; diff=+1.51
d1=3: p00=0.481 p01=0.269 p10=0.169 p11=0.081; E[U]=49.00; q1 approx=82.64; printed=80.60; diff=+2.04
d1=4: p00=0.271 p01=0.179 p10=0.349 p11=0.201; E[U]=40.45; q1 approx=73.89; printed=69.70; diff=+4.19
d1=5: p00=0.143 p01=0.107 p10=0.457 p11=0.293; E[U]=34.75; q1 approx=68.18; printed=68.20; diff=-0.02
The reconstruction is close for d1=1,2,3,5 but not for d1=4; differences of 0-4.2
mean the table's q1 cannot be reproduced exactly from the stated lambda and rounded q2.

== 7. Table 10.3: optimal two-cycle regimes ==
   d1opt (0,0) (0,1) (1,0) (1,1)
S1     0     0     0     0     0
S2     5     5     5     4     4
S3     3     4     4     2     2
S4     3     3     3     0     0
S5     0     0     0     0     0
S6     5     4     4     4     4
S7     4     4     4     3     3
S8     5     5     3     4     4
Scenarios violating strict decrease after Y1=1: none 
Scenario 4 check against Table 10.1 for d1=3:
  Table 10.1 opt = 3,3,0,2 ; Table 10.3 = 3,3,0,0 
  These disagree in the (1,1) branch: Table 10.1 says 2, Table 10.3 says 0.

== 8. Table 10.4: simulation rankings ==
Scenario  best U (value)             DTM2 U   gap to best  best Q (value)             DTM2 Q   gap
S1       DTM2 (66.48)           66.48    0.00        DTM2 (57.77)           57.77    +0.00
S2       DTM2 (136.35)          136.35   0.00        DTM2 (135.76)          135.76   +0.00
S3       DTM2 (94.23)           94.23    0.00        DTM2 (84.39)           84.39    +0.00
S4       ECRM (85.40)           75.84    -9.56       ETEOR (78.87)          69.49    -9.38
S5       DTM2 (66.65)           66.65    0.00        DTM2 (50.64)           50.64    +0.00
S6       DTM2 (96.43)           96.43    0.00        DTM2 (92.78)           92.78    +0.00
S7       DTM2 (91.88)           91.88    0.00        DTM2 (84.91)           84.91    +0.00
S8       DTM2 (95.92)           95.92    0.00        DTM2 (93.22)           93.22    +0.00
DTM2 best on U in 7 of 8 scenarios.
DTM2 best on Q in 7 of 8 scenarios.
Scenario 4 is the exception: ECRM leads on both U and Q.
Average DTM2 U advantage over best alternative (S1,S2,S3,S5-S8):
  mean = 9.38; range = 4.30 to 15.17
Scenario 1 completion: DTM2 2.3% vs ETEOR 4.4% ; implied early stopping 97.7% vs 95.6%.

== 9. AR(epsilon) on cycle 1 using Table 10.1 q1 values ==
epsilon=20: q1max=80.6, R={1,2,3,4,5}; differences={14.4,7.2,0.0,10.9,12.4}
epsilon=15: q1max=80.6, R={1,2,3,4,5}; differences={14.4,7.2,0.0,10.9,12.4}
epsilon=10: q1max=80.6, R={2,3}; differences={14.4,7.2,0.0,10.9,12.4}
epsilon= 5: q1max=80.6, R={3}; differences={14.4,7.2,0.0,10.9,12.4}
epsilon= 0: q1max=80.6, R={3}; differences={14.4,7.2,0.0,10.9,12.4}
For cycle 2 the book uses epsilon/2. With d1=3 and (Y1,Z1)=(0,0),
epsilon/2=  5.0: R2={1,2,3,4}
epsilon/2=  3.5: R2={2,3,4}
epsilon/2=  1.0: R2={2,3}
AR schedule: epsilon=20 for patients 1-10, 15 for 11-20, 10 for 21-60.

== 10. ECRM skeleton from dfcrm::getprior ==
skeleton: 0.063 0.123 0.204 0.300 0.402 
monotone: TRUE ; closest to target .30: level 4 (value 0.300 )
dfcrm installed? FALSE - the skeleton is transcribed from the book, not recomputed here.

Done. No DTM2 latent-probit model was fit; no MCMC was run; no adaptive trial
was simulated. Table values are transcribed and checked for internal arithmetic
and consistency only. The approximate q1 reconstruction is explicitly labeled.
```

**读输出时注意**：

- 第 5 节用严格降档规则复现了 Table 10.1 的全部 20 个 $d_2^{opt}$；这解释了为什么表内 $d_1=2,(1,1)$ 选 1 而不是 2。原书正文只写“不递增”，措辞不够精确。
- 第 6 节的 $q_1$ 近似**不是**原书表值的精确复现：它只用边际概率、诱导相关和四舍五入后的 $q_2$ 重建，差异 0–4.2。原书表内 $q_1$ 的精确计算使用了未在正文写明的完整后验/折现细节；教程不调参凑数，如实报告差异。
- 第 8 节确认 DTM2 在 7/8 情景最好；情景 4 是例外。不要把“平均优势 9.38”误读成“所有情景都优”。
- 第 10 节的 `dfcrm installed? FALSE` 是本机真实状态；ECRM 骨架是转录，不是 `getprior` 重算。


---

## 练习

<div class="exercise">
<div class="ex-num">练习 10.1　短视 vs 全局</div>
<p>设高剂量周期 1 应答概率 $p_1^{high}=.55$，若失败则不能进行周期 2；低剂量周期 1 应答 $p_1^{low}=.45$，失败后周期 2 应答 $p_2=.35$。分别计算两种策略的两周期总应答概率；$p_2$ 至少多大时低剂量策略更好？</p>
<details><summary>展开答案</summary>
<div><p>高剂量策略：$.55$。低剂量策略：$.45+(1-.45)\times .35=.45+.1925=.6425$。低剂量更好。</p>
<p>条件：$p_1^{low}+(1-p_1^{low})p_2>p_1^{high}$，即 $p_2>(.55-.45)/(1-.45)=.10/.55\approx .1818$。当 $p_2>.1818$ 时低剂量策略更优；本题 .35 满足。关键点是：周期 2 的机会是低剂量策略的“期权价值”，周期 1 的应答率差可以被它弥补。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.2　效用锚点与不治疗回报</div>
<p>设 $U(0,1)=100$、$U(1,0)=0$、$U(0,0)=35$、$U(1,1)=65$，$\lambda=.8$。验证 $U(0,0)>U(1,0)$ 与 $U(0,1)>U(1,1)$；计算两个周期都不治疗的回报。若原书写 66，对应的 $\lambda$ 是多少？</p>
<details><summary>展开答案</summary>
<div><p>$35>0$ 与 $100>65$ 都成立。两个周期都不治疗：$35+.8\times35=63$。若 $35(1+\lambda)=66$，则 $\lambda=31/35\approx .8857$。原书的 66 与它自己写的 $\lambda=.8$ 不一致（问题 101）。这个差异会影响“提前停止的效用门槛”和 Table 10.4 情景 1 中 66.48 的解释，但不改变 $U(0,0)>U(1,0)$ 的伦理排序。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.3　潜变量模型的边际与相关</div>
<p>设 $\sigma_\xi=\sigma_\eta=.5$、$\tau=.3$、$\rho=-.2$。求同一周期内 $\xi$ 与 $\eta$ 的相关系数。若某剂量周期 1 的 $p_T=.25$，对应的 $\bar\xi$ 是多少？验证 $\Pr(Y=1)=\Phi(\bar\xi/\sqrt{\sigma_\xi^2+\tau^2})=.25$。</p>
<details><summary>展开答案</summary>
<div><p>边际方差 $.25+.09=.34$，$\mathrm{Cov}(\xi,\eta)=\rho\tau^2=-.2\times .09=-.018$，相关 $=-.018/.34\approx -.0529$。边际标准差 $\sqrt{.34}=.5831$；$\bar\xi=.5831\times\Phi^{-1}(.25)=.5831\times(-.6745)\approx -.3933$。$\Phi(-.3933/.5831)=\Phi(-.6745)=.25$。注意 $\rho=-.2$ 是随机效应层面的相关，观测层面的相关弱得多。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.4　读 Table 10.1 的两行</div>
<p>(a) $d_1=4,(Y_1,Z_1)=(0,1)$：列出五个 $Q_2$，求 $\mathcal A_2$ 与 $d_2^{opt}$。(b) $d_1=4,(Y_1,Z_1)=(1,0)$：同样求，并说明为什么没有可接受剂量。</p>
<details><summary>展开答案</summary>
<div><p>(a) $Q_2=(44.4,50.5,52.1,49.5,40.1)$；全部 $\ge35$，且 $Y_1=0$ 不触发降档规则，所以 $\mathcal A_2=\{1,2,3,4,5\}$，最大在 $d_2=3$，$d_2^{opt}=3$。</p>
<p>(b) $Q_2=(32.1,34.9,34.4,30.7,22.9)$；全部 $<35$，所以没有 $d_2\ge1$ 可接受。又因 $Y_1=1$，$d_2\le3$，$d_2=4,5$ 还被规则禁止。$\mathcal A_2=\emptyset$，$d_2^{opt}=0$（NT）。这里“全部低于不治疗回报”与“规则禁止”是两件事，同时发生。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.5　门槛的敏感性</div>
<p>在 $d_1=3,(Y_1,Z_1)=(1,0)$ 中，$Q_2(2)=32.8<35$。若真实 $Q_2(2)$ 因参数变化变成 36，其他不变，$\mathcal A_2$ 与 $d_2^{opt}$ 如何变？这说明可接受性判断对什么敏感？</p>
<details><summary>展开答案</summary>
<div><p>原表五个值 $(30.3,32.8,32.1,28.4,21.5)$ 全部低于 35，故 $\mathcal A_2=\emptyset$。若 $Q_2(2)=36$，则 $d_2=2$ 可接受（且严格降档规则允许 $d_2\le2$）；$d_2=1$ 仍 30.3 不可接受，$d_2=3$ 仍 32.1 不可接受且被规则禁止？$d_2=3$ 在严格规则下不允许（$3\ge3$）；$d_2=4,5$ 也不允许。因此 $\mathcal A_2=\{2\}$，$d_2^{opt}=2$。</p>
<p>这说明决策对“是否跨过 $U(0,0)$”非常敏感：32.8 与 36 只差 3.2，却让患者从“不给周期 2”变成“用 2 档”。实际应用中要报告后验不确定性，不能把 35 当成精确无误差的阈值。效用应从临床医生处仔细提炼；$U(0,0)$ 的微小变化会改变很多患者的周期 2 决策。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.6　“不递增”到底是严格还是宽松？</div>
<p>对 $d_1=2,(Y_1,Z_1)=(1,1)$，$Q_2=(38.4,43.7,44.3,41.1,34.5)$。若规则是“$Y_1=1$ 后不得高于 $d_1$”（允许相等），最优 $d_2$ 是几？若规则是“必须至少降一档”（$d_2\le d_1-1$），最优是几？Table 10.1 给的是几？</p>
<details><summary>展开答案</summary>
<div><p>宽松规则允许 $d_2=1,2$，两者都 $\ge35$；$Q_2(2)=43.7>38.4$，故最优 $d_2=2$。严格规则只允许 $d_2=1$，故最优 $d_2=1$。Table 10.1 给的是 1，因此表内实现是严格降档，而正文只写“不递增”（问题 104）。这是一个措辞与实现不一致的例子；实现规则必须在方案中写清楚，不能只写“临床常识”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.7　AR(ε) 集合</div>
<p>用 Table 10.1 的 $q_1=(66.2,73.4,80.6,69.7,68.2)$。求 $\epsilon=12$ 与 $\epsilon=7$ 的 $\mathcal R_{i,1}$。再对 $d_1=3,(Y_1,Z_1)=(0,0)$ 的 $Q_2=(36.0,39.5,39.7,36.3,27.2)$，求 $\epsilon/2=6$ 的 $\mathcal R_{i,2}$。</p>
<details><summary>展开答案</summary>
<div><p>$\epsilon=12$：与最大值 80.6 的差为 $(14.4,7.2,0,10.9,12.4)$；小于等于 12 的是剂量 2、3、4（差 7.2、0、10.9），所以 $\mathcal R_{i,1}=\{2,3,4\}$。$\epsilon=7$：只有剂量 2（7.2 不小于 7？严格 $<7$ 则 7.2 不在；按“$\le$”也不在，因为 7.2>7），剂量 3 差 0，因此 $\mathcal R_{i,1}=\{3\}$。</p>
<p>$\epsilon/2=6$：$Q_2$ 最大值 39.7，差为 $(3.7,.2,0,3.4,12.5)$；小于等于 6 的是剂量 1、2、3、4，$\mathcal R_{i,2}=\{1,2,3,4\}$。注意周期 2 用一半的 ε，集合仍可能很宽，因为 $q_2$ 的尺度与 $q_1$ 不同；这正说明 ε 必须按效用尺度校准。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.8　66 与 63 的后果</div>
<p>原书写“$U(0,0)+.8U(0,0)=66$”。指出正确算术，并说明这个差异会怎样影响：(a) 周期 1 的可接受性门槛；(b) 情景 1 中 DTM2 的 $\bar{\bar U}=66.48$ 与“不治疗”的比较。</p>
<details><summary>展开答案</summary>
<div><p>正确算术：$35+.8\times35=63$。若门槛用 66，周期 1 的剂量必须提供至少 66 的两周期期望效用才可接受；用 63 则门槛更低，更多剂量可接受。情景 1 中 DTM2 的 66.48 与 63 相差 3.48，与 66 只差 .48；原书说“接近 66”，按正确算术应说“比不治疗高 3.48”，仍远高于次优设计 61.90。差异不改变“DTM2 是唯一合理设计之一”的结论，但改变精确解释与门槛。不要把 66 当成 $\lambda=.8$ 的严格结果。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.9　Table 10.4 的例外</div>
<p>DTM2 在多少个情景中取得最高的 $\bar{\bar U}$ 与 $Q^{sel}$？哪个情景例外？在该情景中，$\bar{\bar U}$ 与 $Q^{sel}$ 的最佳设计分别是谁？DTM2 差多少？</p>
<details><summary>展开答案</summary>
<div><p>DTM2 在 8 个情景中的 7 个取得最高 $\bar{\bar U}$ 与 $Q^{sel}$；情景 4 例外。情景 4 的 $\bar{\bar U}$ 最佳是 ECRM（85.40，DTM2 75.84，差 9.56）；$Q^{sel}$ 最佳是 ETEOR（78.87，DTM2 69.49，差 9.38）。原因是情景 4 的真实最优动作恰好接近 3+3/ECRM 的“按毒性选剂量 + 确定性周期 2 规则”，DTM2 的广泛探索反而损失效率。不要把 DTM2 读成全面最优。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.10　三种“平均”不是一回事</div>
<p>解释 $\bar U$、$\bar{\bar U}$、$Q^{sel}$ 的区别。为什么情景 5 中 DTM2 的 $\bar{\bar U}=66.65$ 而 $Q^{sel}=50.64$？为什么不能把 DTM2 的 Pr(Tox)=.84 与完成率 90% 的设计的 Pr(Tox)=.28 直接比较？</p>
<details><summary>展开答案</summary>
<div><p>$\bar U$ 是**一次试验**内 $n$ 名患者的平均总效用；$\bar{\bar U}$ 是 1,000 次试验的 $\bar U$ 平均，衡量试验内患者的伦理可取性；$Q^{sel}$ 是把最终选出的方案给**未来患者**的期望回报，衡量方案的质量。情景 5 中 DTM2 试验内患者大多被及时停止，$\bar{\bar U}$ 接近不治疗；但最终选出的方案证据不足，未来患者用该方案只有 50.64，说明“试验内保护患者”与“选出好方案”是两件事。</p>
<p>Pr(Tox)=.84 是条件在“被治疗患者”上的经验率；DTM2 只治疗了很少患者（完成率 0.4%），这些患者可能接受了探索性高剂量。完成率 90% 的设计治疗了更多、更接近 MTD 的患者，分母与病例组合不同。运行特性必须联合解释，不能只比一个率。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.11　模型假设的边界</div>
<p>DTM2 的次序约束 (10.3) 假设毒性与疗效随剂量随机递增。若用于生物制品或免疫治疗，剂量–疗效可能非单调，会发生什么？应该怎样改？</p>
<details><summary>展开答案</summary>
<div><p>次序约束会把 $\bar\xi_{c,d}$ 与 $\bar\eta_{c,d}$ 的后验限制在单调序列；若真实疗效在中等剂量达到平台或下降，模型会被迫把高剂量也压成单调，可能错过真正的 OBD，并把高剂量疗效估计得过高。对这类场景应去掉 (10.3) 的次序约束，改用第 9 章的平台/变点/二次模型，或在模型中显式允许非单调。去掉约束会增加后验维度与计算量，也可能让低剂量的小样本估计不稳定；需要用先验或分层结构正则化。关键是：**不要为了计算方便而把生物学上不成立的单调性强加给模型**。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.12　设计评审：DTM2 能直接用于Ⅲ期吗？</div>
<p>假设你要把一个 DTM2 试验的结果交给监管与临床团队。列出至少四个必须在方案中写清楚、但原书模拟没有完全回答的问题，并给出改进方向。</p>
<details><summary>展开答案</summary>
<div><p>参考要点：(1) **最终推荐是方案而不是剂量**：必须写清周期 2 的分流规则、如何培训临床执行、如何处理偏离方案；Ⅲ期随机试验要把方案作为治疗策略，而不是固定剂量。 (2) **协变量**：原模型没有年龄、体能状态、疾病严重性；需要扩展状态向量，否则无法做协变量特异定制。 (3) **周期数与结局类型**：只支持两个周期、二元结局；更多周期或时间–事件结局需新的 Bellman 结构与似然。 (4) **先验与 MCMC**：12 个超参数、ESS 校准、MCMC 收敛与敏感性分析必须预先规定；监管通常要求先验敏感性分析与模拟运行特性。 (5) **样本量与安全性**：N=60、5 剂量、队列 2 是模拟设定；真实试验的样本量、停止规则、DLT 窗口、剂量递增上限要与临床约束对齐。 (6) **非单调/生物制品**：若次序约束不成立，需改模型。 (7) **实施与伦理**：$d_2=0$ 的判定、患者知情同意、跨周期数据不完整时的处理都要写清。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 动态治疗方案 | dynamic treatment regime (DTR) | 按患者历史逐周期选择治疗的规则序列 |
| 多阶段治疗策略 | multi-stage treatment strategy | DTR 的别名 |
| 治疗策略 | treatment policy | DTR 的别名 |
| 序贯多次分配随机试验 | sequential multiple assignment randomized trial (SMART) | 在每个阶段重复随机化的试验设计 |
| 定制变量 | tailoring variable | 用于决定后续阶段动作的患者历史，如 $(d_1,Y_1,Z_1)$ |
| 方案 | regime | 从状态到动作的函数，不是单个剂量 |
| 动作 | action | 一个周期内的剂量或不治疗（0） |
| 状态 | state | 做动作前已知的信息，如 $(d_1,Y_1,Z_1)$ |
| 奖励 | reward | 一个周期的效用 $U(Y_c,Z_c)$ |
| Q-learning | Q-learning | 用 Bellman 递归估计动作价值的方法 |
| 贝尔曼方程 | Bellman equation | 动态规划的回推递推 |
| 折扣因子 | discount factor $\lambda$ | 降低未来周期回报的权重 |
| 短视最优 | myopic optimum | 只看当前周期的最优 |
| 全局最优 | global optimum | 把未来周期收益折现回来的最优 |
| 潜变量 | latent variable | 不可观测的连续变量，阈值化后生成二元结局 |
| 多元 probit | multivariate probit | 由多元正态潜变量生成二元向量的模型 |
| 随机效应 | random effect | 患者特异的 $u_i,v_i$ |
| 超先验 | hyperprior | 对先验参数的先验 |
| 次序约束 | order constraint | 强制剂量效应单调的不等式先验 |
| 随机序 | stochastic ordering | 分布随剂量整体右移 |
| 截点 | cutpoint | 把潜变量切成二元观测的阈值，如 0 |
| 条件似然 | conditional likelihood | 给定周期 1 结局后的周期 2 似然 |
| 边际似然 | marginal likelihood | 对潜变量/随机效应积分后的似然 |
| 后验均值 | posterior mean | 贝叶斯目标函数的取值 |
| 可接受集 | acceptable set $\mathcal A_1,\mathcal A_2$ | 满足规则与效用门槛的动作集合 |
| 效用 | utility $U(y,z)$ | 结局 $(y,z)$ 的数值可取度 |
| 支付/回报 | payoff | 一个周期或整个方案的期望效用 |
| 不治疗效用 | no-treatment utility $U(0,0)$ | 周期 2 不给药及可接受性门槛 |
| 门控规则 | gatekeeper rule | 不跳级、毒后不递增、效用不低于不治疗 |
| 自适应随机化 | adaptive randomization (AR) | 在接近最优的动作间随机化 |
| ε-最优 | ε-optimal | 与最优值差距小于 ε 的动作集合 |
| 队列 | cohort | 同时入组的一小组患者 |
| 最终方案 | $d^{select}$ | 试验结束推荐的两周期方案 |
| 决策论两周期方法 | DTM2 | 本章方法 |
| 扩展 CRM | ECRM | 两周期 CRM 扩展 |
| 扩展 TEOR | ETEOR | 两周期 TEOR 扩展 |
| 毒性与疗效比值比 | toxicity–efficacy odds ratio (TEOR) | Yin et al. (2006) 的方法 |
| 骨架 | skeleton | CRM 中先验毒性概率向量 |
| 最大耐受剂量 | maximum tolerated dose (MTD) | 传统 Ⅰ 期目标 |
| 无差异区间 | indifference interval | CRM 骨架校准的目标区间 |
| 先验有效样本量 | effective sample size (ESS) | 先验信息相当于多少样本 |
| 伪样本 | pseudo-sample | 从先验模拟出的参数/数据 |
| 运行特性 | operating characteristics | 选中率、样本量、毒性/疗效暴露、停止率 |
| 经验平均效用 | empirical mean utility $\bar U$ | 一次试验内的平均总效用 |
| 模拟平均效用 | $\bar{\bar U}$ | 多次试验的平均 |
| 未来患者回报 | $Q^{sel}$ | 所选方案给未来患者的期望回报 |
| 经验毒性率 | empirical toxicity rate | 按患者–周期加权的毒性比例 |
| 经验疗效率 | empirical efficacy rate | 按患者–周期加权的疗效比例 |
| 完成率 | completion rate | 未提前停止的试验比例 |
| 稳健性 | robustness | 生成机制偏离模型时的表现 |
| 模型错配 | model misspecification | 生成机制不在模型族内 |
| 模拟真值 | simulation truth $\theta^{true}$ | 模拟使用的真实参数 |
| 吉布斯抽样 | Gibbs sampling | MCMC 的一种 |
| 潜变量增广 | latent-variable augmentation | Albert–Chib 的处理方法 |

---

## 易错点

1. **把 $d_2$ 当成固定剂量**：DTM2 的 $d_2^{opt}$ 是 $(d_1,Y_1,Z_1,\mathcal D)$ 的函数；同一 $d_1$ 的不同患者可以有不同的 $d_2$。
2. **逐周期分别优化再拼接**：短视最优不等于全局最优；周期 1 的高剂量可能破坏周期 2 的机会。
3. **把 $d=0$ 当成“剂量 0”**：0 是“该周期不治疗”，不是最低剂量，也不参与不跳级规则的剂量序列。
4. **把 $q_2$ 当成两周期总回报**：$q_2$ 只是周期 2 的后验期望效用；$q_1$ 才是加权的总回报。
5. **忘记 $\lambda$**：$q_1=Q_1+\lambda\sum q_2 p$，漏掉 $\lambda$ 会把未来收益估高，选出过于激进的周期 1 剂量。
6. **周期 1 的可接受性用 $U(0,0)$ 作门槛**：应为 $U(0,0)+\lambda U(0,0)$（两个周期都不治疗）。
7. **把 Table 10.1 的 $q_1$ 列当成周期 1 单周期效用**：它是两周期总期望效用；单周期 $Q_1$ 的数值小得多（如情景 4 的 $d_1=3$ 约 49）。
8. **认为 $Q_2=35$ 可接受**：原书写“低于 $U(0,0)$ 不可接受”，即 $Q_2<35$ 不可接受，$Q_2=35$ 是可接受的边界；严格实现要明确 `<` 还是 `≤`。
9. **忽略“毒后降档”的严格性**：Table 10.1 的 $d_2=d_1$ 在 $Y_1=1$ 时被排除；正文“不递增”措辞不够精确。
10. **把 $d_2=0$ 从可接受集漏掉**：$d_2=0$ 永远是兜底动作，回报 $U(0,0)$；$\mathcal A_2$ 为空时 $d^{opt}_2=0$。
11. **对每个患者用同一个 $\mathcal A_2$**：$\mathcal A_2$ 依赖该患者的 $(d_1,Y_1,Z_1)$，不是全试验共享的集合。
12. **把全部剂量放进 AR 池**：AR(ε) 只随机化 ε-最优集合内的可接受动作，不是所有剂量。
13. **周期 2 用 $\epsilon_i$ 而不是 $\epsilon_i/2$**：$q_2$ 只是周期 2 的尺度，$q_1$ 是两周期总尺度；原书用一半做启发式校准。
14. **把 $\epsilon$ 当成固定常数**：原书 $\epsilon_i$ 随患者序号递减（20、15、10），早期探索、后期利用。
15. **用完成率衡量“成功”**：完成率高可能只是设计不检查疗效；情景 1 的 3+3/CRM 完成率高但 $\bar{\bar U}$ 低。
16. **把 $Q^{sel}$ 与 $\bar{\bar U}$ 混为一谈**：前者是未来患者，后者是试验内患者；两者可以背离。
17. **认为 DTM2 在所有情景都最优**：情景 4 是例外；平均优势不等于逐情景优势。
18. **用边际概率复算 Table 10.4**：模拟还依赖联合分布、AR、停止规则与 MCMC；仅凭 Table 10.2 的 $(p_T,p_E)$ 不能复现 $\bar{\bar U}$ 或 $Q^{sel}$。
19. **把情景 8 当成 DTM2 模型生成**：它是 logistic 生成机制，专门用于稳健性；不能拿它验证模型拟合。
20. **把单调次序约束当成永远成立**：生物制品、免疫治疗、靶向药可能非单调；应去掉 (10.3) 的约束或改用第 9 章模型。
21. **把 66 当成 $\lambda=.8$ 的精确结果**：$35+.8\times35=63$；66 对应 $\lambda\approx.8857$ 或不同的 $U(0,0)$。
22. **忽略 MCMC 与先验敏感性**：DTM2 的后验是 12 个超参数的层次模型；不做收敛诊断与敏感性分析，不能把模拟结果当成“方法自动可靠”。

---

## 原书问题与教程处理

本讲新发现的原书问题编号 101–111，已同步到 `README.md` 与 `progress.json` 的 `source_issues`。

101. **不治疗回报 66 与算术 63 不一致**（印刷 p.214 的 $\lambda=.8$；p.220 的 66）：$U(0,0)=35$、$\lambda=.8$ 时 $35+.8\times35=63$，不是 66。若 $\lambda=.8857$ 才得 66。教程按形式定义用 63，并指出 66 的来源不明；这影响对 Table 10.4 情景 1 中 66.48 的精确解释。

102. **Table 10.1 的 $q_1$ 列不能由正文给出的 $\lambda$ 与四舍五入的 $Q_2$ 精确复现**（p.213）：用模型边际、诱导相关和表内 $Q_2$ 重建得到 67.79/74.91/82.64/73.89/68.18，印刷值为 66.2/73.4/80.6/69.7/68.2，差异 +1.59/+1.51/+2.04/+4.19/-.02。差异不大但非零；原书未说明 $q_1$ 的精确积分/折现细节。教程如实报告，不调参凑数。

103. **空集写错下标**（p.213）：正文讨论 $(d_1,Y_1,Z_1)=(3,1,0)$，结论却写“$\mathcal A_2(3,0,0,\theta^{true})$ 为空集”。按上下文应为 $\mathcal A_2(3,1,0)$；$(3,0,0)$ 的 $\mathcal A_2$ 是 $\{1,2,3,4\}$，不是空集。

104. **“毒后不递增”的措辞与 Table 10.1 的实现不一致**（p.212 vs p.213）：正文说不允许“递增”（隐含允许 $d_2=d_1$），但表中 $d_1=2,(1,1)$ 的最优是 1 而不是 $Q_2$ 更高的 2；只有严格降档（$d_2\le d_1-1$）才能复现全部 20 行最优列。教程按严格规则解释，并在正文标注。

105. **q2 数值的指认错误**（p.220）：正文说 $(d_1,Y_1,Z_1)=(3,0,1)$ 时 $d_2=2$ 的真实效用为 32.82，但 Table 10.1 的 $(3,(0,1),2)$ 是 49.2；32.8 实际是 $(3,(1,0),2)$。这不是舍入误差，是行列指认错误。

106. **确定性规则的“例外”指认错误**（p.220）：正文说 DTM2 与 3+3/ECRM 的周期 2 规则只在 $(Y_1,Z_1)=(0,1)$ 不同；实际在 $(1,0)$ 分支不同（DTM2 为 NT，确定性规则为 $d_2=2$），而 $(0,1)$ 两者都为 3。该句与 Table 10.1/10.3 不一致。

107. **Table 10.1 与 Table 10.3 在情景 4 的 $(1,1)$ 分支冲突**（p.213 vs p.218）：Table 10.1 对 $d_1=3,(1,1)$ 给 $d_2^{opt}=2$（$Q_2(2)=42.8>35$）；Table 10.3 给 0。两表必有一处笔误或使用了不同的规则/计算。教程以 Table 10.1 作逐患者示例，以 Table 10.3 作情景摘要，并明确标注冲突。

108. **“约 5% 的时间”缺少依据**（p.220）：正文说 $(Y_1,Z_1)=(0,1)$ 例外约 5% 发生。由 Table 10.2 情景 4 的 $p_T=.25,p_E=.35$ 与诱导相关，$P(0,1)\approx.26$，远高于 5%；即使考虑相关性也到不了 5%。原书未说明 5% 的来源；教程不采用该数字做计算。

109. **Table 10.4 情景 5 的 ETEOR 全为 NA 未解释**（p.221）：ETEOR 的 $\bar{\bar U}$、$Q^{sel}$、Pr(Tox)、Pr(Eff) 均为 NA，完成率为 0.0。可能是所有模拟都提前停止、没有可评估的剂量，也可能是程序/先验问题；原书未说明。教程保留 NA，不把它当成 0，也不据此排名。

110. **边际匹配写成 $\Pr(Y_c<0)$**（p.217）：$Y_c$ 是 0/1 变量，“$Y_c<0$”恒为假；应写 $\Pr(\xi_c<0)$ 或 $\Pr(Y_c=0)$。这是记号笔误，不影响模型，但会让读者误以为 $Y_c$ 是连续变量。

111. **3+3/ECRM 的“从不在 $(3,0)$ 选 $d_2=2$”指认错误**（p.220）：正文说这些设计在 $(d_1,Y_1)=(3,0)$ 时从不选 $d_2^{opt}=2$，原因是忽略 $Z_1$、$Y_1=0$ 时也不允许递增。但 Table 10.3 的真实最优是 $d_2=4$，而它们的确定性规则给出 $d_2=3$；句子应说“从不选 4”，不是“从不选 2”。这是继问题 105–106 之后又一处行列/目标指认错误。

这些问题中，101–108 影响数值/规则解释，109–110 影响可复现性与记号。教程在正文相应位置都做了标注；没有为了“看起来一致”而修改原表或原式。

---

## 复习清单

- [ ] 我能说出 DTR 的“观察—行动”结构，以及它与单周期剂量探索的区别。
- [ ] 我能复算 400 vs (200,200) 的 .60/.70，并解释为什么短视最优不等于全局最优。
- [ ] 我能写出 $Y=I(\xi>0)$、$Z=I(\eta>0)$ 的潜变量 probit 构造。
- [ ] 我能写出 (10.1) 的第 1 层先验与 (10.2) 的患者效应先验。
- [ ] 我能写出 (10.3) 的次序约束，并说明何时应去掉。
- [ ] 我能写出 (10.4) 的均值向量与 $4\times4$ 协方差矩阵。
- [ ] 我能解释 $\tau^2$ 与 $\rho$ 各自诱导什么关联。
- [ ] 我能算 $\mathrm{Corr}(\xi,\eta)=\rho\tau^2/(\sigma_\xi^2+\tau^2)$，并说明它为何比 $\rho$ 小。
- [ ] 我能写出 $Q_2$、$q_2$、$d_2^{opt}$ 的定义。
- [ ] 我能解释 $d_2=0$ 时回报为什么是 $U(0,0)$。
- [ ] 我能写出 $Q_1$、$q_1$、$d_1^{opt}$，并说明 $\lambda$ 的作用。
- [ ] 我能列出三条可接受性门控，并区分周期 1 与周期 2 的效用门槛。
- [ ] 我能说明 $\mathcal A_1$ 与 $\mathcal A_2$ 的自适应层次差异。
- [ ] 我能实现 $\epsilon$-最优集合，并解释周期 2 为什么用 $\epsilon_i/2$。
- [ ] 我能复述原书的 $\epsilon$ 日程（20/15/10）与 N=60、队列 2 的试验流程。
- [ ] 我能读懂 Table 10.1 的灰底、斜体、NT 与 $d_2^{opt}$。
- [ ] 我能对 $d_1=3,(0,0)$ 与 $(1,0)$ 分别求 $\mathcal A_2$ 与 $d_2^{opt}$。
- [ ] 我能解释 Table 10.1 与 Table 10.3 在情景 4 的冲突。
- [ ] 我能说出 Table 10.2 的 $(p_T,p_E)$ 如何读，以及情景 8 的生成机制。
- [ ] 我能定义 $\bar U$、$\bar{\bar U}$、$Q^{sel}$，并说明它们回答的不同问题。
- [ ] 我能解释情景 1 中 DTM2 与 3+3/CRM 的差别，以及“忽略疗效”的代价。
- [ ] 我能解释情景 3 的个体内适应与情景 4 的例外。
- [ ] 我能说明 DTM2 的四个模型边界：两周期、二元结局、无协变量、单调剂量效应。
- [ ] 我能指出 66 vs 63、严格降档、q1 不可精确复现等原书问题。
- [ ] 我能写出一段“不要把 DTM2 用于Ⅲ期固定剂量”的评审意见，并给出改进方向。

> **下一讲**：[第 11 章　剂量与给药方案的最优化](11-dose-and-schedule.html) —— 从“两个周期”走向“剂量 + 给药时点/方案”，处理方案依赖效应、三分结局与事件时间结局，并用吉西他滨 + 白消安/美法仑移植方案与 auto-SCT 骨髓瘤试验做案例。
