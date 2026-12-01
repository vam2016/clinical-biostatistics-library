# 第 14 章　早产儿镇静剂剂量的优化

## 学习目标

读完这一讲，你应该能够：

1. 说明早产儿呼吸窘迫综合征（RDS）与 INSURE 程序的临床背景，以及为什么镇静剂剂量既不能不足也不能过量。
2. 写出丙泊酚的六个研究剂量与标准化剂量 $x=d/1.75$，说明为什么模型用 $x$ 而不是原始 mg/kg。
3. 说明五项镇静评估 $A_1,\ldots,A_5$ 各自的取值集合，写出 $A=\sum_j A_j$ 与良好镇静状态 $GSS=\{-7\le A\le -3\}$。
4. 区分三个共同主要结局 $Y_G$（GSS）、$Y_E$（30 分钟内拔管）与 $Y_H$（血液动力学不良事件 HEM），并说明为什么 $Y=(Y_G,Y_E,Y_H)$ 是三分结局。
5. 写出概率分解 (14.1)，说明为什么先给 $A$ 建模，再在给定 $A$ 的条件下给 $(Y_E,Y_H)$ 建模。
6. 写出条件边际 (14.2)–(14.3)，解释 $Z(A)$ 的标准化、$\theta_{k,1}$ 的剂量效应、$\theta_{k,3}$ 的「未达 GSS」效应与幂参数 $\theta_{k,4}$。
7. 写出 FGM copula (14.4)，说明 $\phi$ 怎样刻画 $Y_E$ 与 $Y_H$ 的关联，并验证四个联合概率之和为 1、边际不变。
8. 写出潜变量 $W$ 的 Beta 回归 (14.6)–(14.7)，以及 $A$ 的离散化 (14.8) 与 $Y_G$ 的边际 (14.9)，解释为什么 $\pi_G(x)$ 可以非单调。
9. 说明先验为什么有 20 维、哪些参数用截断正态/对数正态/正态先验，以及 ESS $=0.10$ 的含义。
10. 写出平均效用 $U(x\mid\theta)$、后验平均效用 $u(x\mid\mathcal D_n)$ 与可接受性规则 (14.10)–(14.11)，说明 $U^{\rm opt}$ 与 $U^{\rm opt}(Acc)$ 的区别。
11. 说明 Table 14.1 的四套效用、Table 14.2 的假想反例、Table 14.3 的三种设计与七个情景。
12. 说明 Figure 14.2–14.5 各展示什么，以及为什么效用敏感性分析与「额外停止情景」是设计评估的一部分。

## 先修检查

本讲假定你已掌握：

- **贝叶斯后验与后验期望效用**（第 2–4 讲）：用 $E_\theta\{U(x\mid\theta)\mid\mathcal D_n\}$ 比较方案。
- **logit 链接与线性预测子**（第 4、12 讲）：$\pi=\operatorname{logit}^{-1}(\eta)$，$\eta=\theta_0+\theta_1x+\cdots$。
- **copula 的基本思想**（第 8 讲）：用边际分布加一个关联参数构造联合分布；FGM 是最简单的双变量 copula 之一。
- **Beta 分布与不完全 Beta 函数**（第 3 讲）：$Be(u,v)$ 的密度、均值 $u/(u+v)$，以及 $B(u,v,w)=\int_0^w p^{u-1}(1-p)^{v-1}\,dp$。
- **效用与可接受集**（第 6、12、13 讲）：把多结局压成一个标量，再用后验概率门控剔除太毒或太无效的剂量。

若对不完全 Beta 函数不熟，先记住这一讲只需要一个事实：若 $W\sim Be(u,v)$，则

$$
\Pr(a\le W\le b)=B(u,v,b)-B(u,v,a),
$$

其中 $B(u,v,\cdot)$ 是正则化不完全 Beta 函数（即 $I_w(u,v)$）。下面的交互图 14-C 会用数值积分/连分式实现它。

---

## 14.0 本章地图

这一章是全书最后一个真实案例，也是结构最复杂的一个：**两个疗效事件 + 一个毒性事件**，而且三个事件通过同一个镇静评分 $A$ 相互关联。它要回答五个问题：

| 问题 | 本章位置 |
|---|---|
| 为什么早产儿的镇静剂量不能用成人经验直接外推？ | 14.1：RDS、INSURE、丙泊酚的药理与伦理约束 |
| 五个有序评分怎样压成一个可建模的疗效变量？ | 14.1：$A=\sum A_j$、$GSS$、$Y_G$ |
| 三个结局的联合分布怎样构造？ | 14.2：分解 (14.1)、条件边际 (14.2)–(14.3)、FGM (14.4)、Beta 潜变量 (14.6)–(14.9) |
| 效用与可接受性规则怎样共同决定下一个队列的剂量？ | 14.3–14.4：20 维先验、Table 14.1、$U^{\rm opt}(Acc)$ |
| 设计在多种真值情景下表现如何？ | 14.5：Table 14.3、Figure 14.2–14.5、4-Stage 对照 |

**一句话概括：** 这是一个「用效用把两个疗效和一个毒性合成一个目标，再用后验概率守住安全底线」的 Ⅰ–Ⅱ 期设计。它的创新不在于某个新分布，而在于**把新生儿镇静这个高度主观、多维的临床问题，拆成可估计的 $A$ 分布、条件结局分布与效用三层**。

**本讲的三类数字，必须分清：**

| 类别 | 来源 | 用法 |
|---|---|---|
| 原书转录 | Table 14.1–14.3、Figure 14.4–14.5 的 Consensus 列 | 可逐字核对；R 脚本已核对 |
| 原书目测 | Figure 14.2 的曲线、Figure 14.3 的分剂量柱、Figure 14.4–14.5 的备选效用柱 | 只用于观察形状与排序，标「目测 ±1–2」 |
| 教学构造 | 交互图里的 Beta 参数、后验、示例数据 | 明确标「教学构造，非原书数据」 |

原书没有受试者级数据，也没有公开 Table 14.3 背后的模拟数据集；因此本讲**不伪造任何个体观测**，也不声称复现了原书的 MCMC 或试验模拟。

---

## 14.1 新生儿呼吸窘迫综合征与 INSURE

### 14.1.1 RDS 与 INSURE 程序

呼吸窘迫综合征（respiratory distress syndrome, RDS）是早产儿最严重的呼吸问题之一。它的病理基础是肺未充分发育、肺表面活性物质（pulmonary surfactant）不足：

- 表面活性物质由肺泡Ⅱ型细胞产生，作用是降低肺泡表面张力；
- 表面活性物质不足时，肺泡容易塌陷，患儿无法吸入足够氧气；
- 持续缺氧可能造成脑与其他器官的永久损伤。

**INSURE** 是「插管–表面活性物质–拔管」（Intubation–Surfactant–Extubation）的缩写，通常在确诊后数小时内、患儿仅出生几小时时进行：

1. 气管插管；
2. 经导管把表面活性物质注入气管；
3. 表面活性物质沿气管扩散到肺泡，降低表面张力、改善肺充气；
4. 尽快拔管，减少机械通气时间与支气管肺发育不良的风险。

多数情况下整个程序不超过一小时，**完成得越快越好**。这就是后面疗效变量 $Y_E$ 定义为「30 分钟内拔管」的临床依据。

**教学补充（不是原书内容）。** INSURE 的成功不仅取决于表面活性物质，也取决于插管与镇静的质量。镇静不足会让患儿在插管时挣扎、疼痛、发生血压与心率波动；镇静过度则会抑制呼吸与循环。因此「剂量」同时影响两个疗效事件和一个毒性事件，而不是只影响一个毒性终点。

### 14.1.2 丙泊酚：六个剂量与标准化

插管需要镇静，最常用的药物是丙泊酚（propofol）或瑞芬太尼（remifentanil）。丙泊酚起效快、作用短，适合 INSURE 这类短程序；但剂量过高、反复给药或持续输注，与新生儿严重不良反应相关。

原书研究六个按体重计算的剂量：

$$
d\in\{0.5,\ 1.0,\ 1.5,\ 2.0,\ 2.5,\ 3.0\}\ \text{mg/kg}.
$$

为了建模，把原始剂量除以它们的均值 $1.75$：

$$
x_j=d_j/1.75,\qquad
x_1=0.286,\ x_2=0.571,\ x_3=0.857,\ x_4=1.143,\ x_5=1.429,\ x_6=1.714.
$$

**为什么要标准化？** 模型中的剂量效应用幂函数 $x^{\theta_{k,4}}$，若直接用 $0.5$–$3.0$ 的原始尺度，幂参数的可解释性与先验尺度都会随单位变化；除以均值后，$x$ 在 $1$ 附近，幂函数与线性项的数值行为更稳定。这不是「把剂量变成无量纲」这么简单——它同时固定了先验的参照点。

**临床约束。** 原书明确指出，新生儿学界对 INSURE 的最佳镇静剂量没有共识，各中心按个人经验选药。正因如此，才需要一个**序贯自适应的 Ⅰ–Ⅱ 期设计**，而不是固定剂量的单臂试验。

### 14.1.3 五项镇静评估与 GSS

镇静深度用五个有序变量评估，每个变量取值

$$
A_j\in\{-2,-1,0,+1,+2\},\qquad j=1,\ldots,5,
$$

其中 $-2$ 对应镇静最深，$+2$ 对应患儿不适最重。五个变量是：

| 符号 | 名称 | 观察内容 |
|---|---|---|
| $A_1$ | Crying Irritability（哭闹/易激惹） | 哭声、是否可安抚 |
| $A_2$ | Behavior State（行为状态） | 对刺激的反应、自发运动、是否躁动 |
| $A_3$ | Facial Expression（面部表情） | 面部是否放松、有无疼痛表情 |
| $A_4$ | Extremities Tone（四肢肌张力） | 抓握反射、肌张力、肢体是否紧张 |
| $A_5$ | Vital Signs（生命体征） | 心率、呼吸频率、血压、氧饱和度 |

原书 Figure 14.1 是一张**评分定义表**，不是曲线图。下面按原表结构重画，文字用教程自己的表述压缩；每一格保留原表的判定方向（$-2$ 最深，$+2$ 最不适）。

<div class="table-wrap">
<table class="compact">
<caption>教程表 14-A（重画原书 Figure 14.1）　五项镇静评估变量的取值定义</caption>
<thead>
<tr><th>评估项</th><th>$-2$</th><th>$-1$</th><th>$0$</th><th>$+1$</th><th>$+2$</th></tr>
</thead>
<tbody>
<tr><td><strong>哭闹/易激惹</strong></td><td>疼痛刺激下也不哭</td><td>疼痛刺激下仅轻微呻吟或哭</td><td>无镇静/疼痛征象</td><td>间断哭闹，可安抚</td><td>持续高调或无声哭泣，不可安抚</td></tr>
<tr><td><strong>行为状态</strong></td><td>对任何刺激无反应，无自发运动</td><td>对刺激仅有微弱反应，自发运动少</td><td>无镇静/疼痛征象</td><td>不安、扭动，频繁觉醒</td><td>弓背、踢腿，持续清醒或对刺激反应极弱（未镇静）</td></tr>
<tr><td><strong>面部表情</strong></td><td>口部松弛，无表情</td><td>刺激下有轻微表情</td><td>无镇静/疼痛征象</td><td>间断疼痛表情</td><td>持续疼痛表情</td></tr>
<tr><td><strong>四肢肌张力</strong></td><td>无抓握反射，肌张力松弛</td><td>抓握反射弱，肌张力下降</td><td>无镇静/疼痛征象</td><td>间断脚趾/手指紧握或张开，身体不紧张</td><td>持续脚趾/手指紧握或张开，身体紧张</td></tr>
<tr><td><strong>生命体征</strong></td><td>刺激下无变化，低通气或呼吸暂停</td><td>刺激下较基线变化不足 $10\%$</td><td>无镇静/疼痛征象</td><td>较基线升高 $10$–$20\%$；刺激下 $SaO_2$ 为 $76$–$85\%$，恢复快</td><td>较基线升高超过 $20\%$；刺激下 $SaO_2$ 不高于 $75\%$，恢复慢，与呼吸机不同步</td></tr>
</tbody>
</table>
</div>

**镇静评分与 GSS。** 把五项相加：

$$
A=\sum_{j=1}^{5}A_j,\qquad A\in\{-10,-9,\ldots,+9,+10\}.
$$

良好镇静状态（good sedation state, GSS）定义为

$$
GSS=\{-7\le A\le -3\},
$$

并用 $Y_G=\mathbf 1(GSS)$ 表示这个疗效事件。原书指出，GSS 是插管所要求的镇静深度；若初始丙泊酚剂量未达到 GSS，则追加一次固定 $1.0$ mg/kg 的剂量；若仍未达到，则由主管医师改用其他镇静剂。

**为什么要把五维压成一维？** 原书给了两个理由：

1. 新生儿无法用语言描述感受，五项评分本身包含大量主观判断；
2. 剂量探索需要一个**可估计、可解释**的二元疗效变量，否则每个剂量要同时建模五个有序结局，样本量根本不够。

代价是信息损失：$A=-7$ 与 $A=-3$ 都算 GSS，但临床状态并不相同；$A=-8$ 与 $A=-2$ 都不算 GSS，但一个过度镇静、一个镇静不足。后面的模型用完整的 $A$ 分布（而不只是 $Y_G$）来保留这部分信息，所以 $Y_G$ 只是 $A$ 的一个汇总。

### 14.1.4 两个后续结局：EXT 与 HEM

第二个疗效变量是「30 分钟内拔管」：

$$
Y_E=\mathbf 1(\text{EXT}),\qquad
\text{EXT}=\{\text{插管后至多 }30\text{ 分钟内拔管}\}.
$$

INSURE 的目标是尽快完成程序，因此 $Y_E$ 直接刻画「程序是否顺利、是否快速」。

毒性变量是一个**复合血液动力学不良事件**（hemodynamic event, HEM），满足以下任一条即记 $Y_H=1$：

- 心率（HR）低于 $80$ 次/分；
- $SaO_2$ 低于 $60\%$；
- 平均血压较对应胎龄的下限值下降超过 $5$ mm Hg。

监测窗是「插管期间 + 拔管后三小时」。这个定义把低心率、低氧、低血压合并成一个毒性终点，原因是三者都反映镇静过深或循环抑制，临床上都属于需要立即处理的不良事件。

**关键结构：$Y_E$ 与 $Y_H$ 并不条件独立。** 原书明确说，因为 $A$ 的定义本身包含血液动力学变量，给定 $A$ 后 $Y_E$ 与 $Y_H$ 仍可能相关；若强行假设独立，会低估「既不能及时拔管、又发生 HEM」的联合概率。于是模型用 FGM copula 加一个关联参数 $\phi$ 来刻画这层残余关联。

### 14.1.5 三分结局与设计目标

用于剂量探索的结局是

$$
Y=(Y_G,Y_E,Y_H),
$$

共有 $2^3=8$ 个可能取值。原书强调，这个设计不同于任何基于单一结局的自适应剂量探索方法，也比「一个疗效 + 一个毒性」的 Ⅰ–Ⅱ 期方法更复杂。

设计要同时满足四个要求（原书 14.1 节末）：

1. 刻画剂量与**所有关键临床结局**之间的复杂关系；
2. 处理疗效与毒性之间的**风险–获益权衡**；
3. 用试验期间累积的数据作**序贯自适应**决策；
4. 可靠地选出最终的「最优」剂量。

**教学补充：为什么不能只看 GSS？** GSS 只说明「镇静够深、可以插管」，不说明「拔管快」或「没有 HEM」。一个剂量可以把 $A$ 压得很低（GSS 概率很高），但代价是 HEM 概率飙升；只看 $Y_G$ 会把它选为最优。14.4 节的 Table 14.2 就是原书为这个反例准备的具体数字。

### 交互演示：教程图 14-A　五项评分怎样合成 GSS

```html
<div class="viz" data-viz id="viz-14-gss">
  <div class="viz-head">
    <p class="viz-title">教程图 14-A（重画 Figure 14.1 的评分逻辑）　从五项评分到 GSS</p>
    <p class="viz-sub">选一组典型评分，看总分 $A=\sum_j A_j$ 落在数轴上的什么位置，以及是否落入 $GSS=[-7,-3]$。评分组合是教学构造，用于练习合成规则，不是原书患者数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:100%">
        <label>选择一组评分</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap" id="gss-14-btns"></div>
      </div>
    </div>
    <div id="fig-14-gss" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-14-gss"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3);opacity:.28"></span>GSS 区间 $-7$ 到 $-3$</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>当前总分 $A$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var Chart = window.Phase12 && window.Phase12.Chart;
    var host = document.getElementById("fig-14-gss");
    if (!host || !Chart) return;
    var PRESETS = [
      { name: "理想镇静", v: [-1, -1, -1, -1, -1], note: "五项都轻度抑制，总分 -5，位于 GSS 中央。" },
      { name: "深度镇静", v: [-2, -2, -2, -2, -2], note: "总分 -10，远低于 GSS；镇静过深，HEM 风险高。" },
      { name: "镇静不足", v: [0, -1, 0, -1, -1], note: "总分 -3，刚好落在 GSS 上边界；再轻一分就不算 GSS。" },
      { name: "不适躁动", v: [1, 0, 1, 0, 0], note: "总分 +2，远高于 GSS；患儿不适，插管困难。" },
      { name: "低通气", v: [-1, -1, -1, -1, -2], note: "总分 -6，落在 GSS 内，但生命体征项 -2 提示低通气。GSS 是镇静区间，安全是另一条轴。" },
      { name: "GSS 外", v: [0, 0, 0, -1, -1], note: "总分 -2，比 GSS 上界高 1 分，不算 GSS。" }
    ];
    var out = document.getElementById("ro-14-gss");
    var btns = document.getElementById("gss-14-btns");
    var selected = 0;
    function draw() {
      var p = PRESETS[selected];
      var A = p.v.reduce(function (s, z) { return s + z; }, 0);
      var gss = (A >= -7 && A <= -3);
      var chart = new Chart(host, {
        height: 190, xDomain: [-10.8, 10.8], yDomain: [0, 1],
        xTickValues: [-10, -7, -3, 0, 5, 10], yTickValues: [],
        xLabel: "总分 A", yLabel: "",
        xFormat: function (v) { return v.toFixed(0); },
        margin: { top: 26, right: 20, bottom: 40, left: 44 }
      }).setScales([-10.8, 10.8], [0, 1]);
      chart.axes();
      chart.rect(-7, .30, 4, .28, { color: "var(--series-3)", opacity: .28, stroke: "var(--series-3)", strokeWidth: 1.2, radius: 3 });
      chart.vline(-7, { color: "var(--series-3)", width: 1.2, dash: "4 3" });
      chart.vline(-3, { color: "var(--series-3)", width: 1.2, dash: "4 3" });
      chart.text(chart.x(-7), chart.y(.64), "-7", { anchor: "middle", size: 10, color: "var(--ink-2)" });
      chart.text(chart.x(-3), chart.y(.64), "-3", { anchor: "middle", size: 10, color: "var(--ink-2)" });
      chart.text(chart.x(-5.8), chart.y(.44), "GSS", { anchor: "middle", size: 11, color: "var(--series-3)" });
      chart.vline(A, { color: gss ? "var(--series-1)" : "var(--series-5)", width: 2.4 });
      chart.dots([[A, .44]], { color: gss ? "var(--series-1)" : "var(--series-5)", r: 5 });
      chart.text(chart.x(A) + (A > 6 ? -6 : 6), chart.y(.22), "A=" + A, { anchor: A > 6 ? "end" : "start", size: 10, color: gss ? "var(--series-1)" : "var(--series-5)" });
      out.innerHTML = "<strong>" + p.name + "：</strong>$A_1,\\ldots,A_5=(" + p.v.join(",") + ")$，$A=" + A + "$，" +
        (gss ? "<strong style='color:var(--series-3)'>达到 GSS</strong>" : "<strong style='color:var(--series-5)'>未达 GSS</strong>") +
        "。<br>" + p.note + "<br><span class='muted'>组合为教学构造；原书 Figure 14.1 是评分定义表，没有给出患者评分数据。</span>";
    }
    PRESETS.forEach(function (p, i) {
      var b = document.createElement("button");
      b.className = "btn" + (i === selected ? " on" : "");
      b.setAttribute("data-g", i);
      b.textContent = p.name;
      b.addEventListener("click", function () {
        selected = i;
        Array.prototype.forEach.call(btns.querySelectorAll(".btn"), function (x) {
          x.classList.toggle("on", +x.getAttribute("data-g") === i);
        });
        draw();
      });
      btns.appendChild(b);
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点。** GSS 是一个**区间**，不是「越低越好」。$A=-10$ 虽然是深度镇静，却落在 GSS 之外（低于下界），并且与 HEM 风险相关；$A=-2$ 虽然离 GSS 只差 1 分，却因镇静不足而不能插管。设计要选的是「让 $A$ 落在 GSS 内、同时不让 $Y_E$ 太慢、$Y_H$ 太高」的剂量，而不是把 $A$ 压到最小。
---

## 14.2 概率模型：从镇静评分到三个结局

### 14.2.1 为什么先给 A 建模

原书没有 $(x,Y)$ 的历史数据，模型完全来自筹划试验的新生儿科医师的集体经验与先验信念。建模的第一步不是直接写 $Y$ 的联合分布，而是**先写镇静评分 $A$ 的分布**，再在给定 $A$ 的条件下写 $(Y_E,Y_H)$。原因是：

- $Y_G$ 完全由 $A$ 决定：$Y_G=\mathbf 1(-7\le A\le -3)$；
- $Y_E$ 与 $Y_H$ 的临床机制都经过镇静深度：镇静不足导致插管困难、拔管延迟；镇静过深导致低血压、低心率、低氧；
- $A$ 的定义本身包含生命体征，所以 $Y_E$ 与 $Y_H$ 在给定 $A$ 后仍可能有残余关联。

因此联合模型采用如下概率分解：

$$
[A,Y_E,Y_H\mid x,\theta]
=[A\mid x,\theta_A]\,[Y_E,Y_H\mid x,Y_G,\theta_{E,H}],
\tag{14.1}
$$

其中 $\theta_A$ 与 $\theta_{E,H}$ 是 $\theta$ 的子向量。式 (14.1) 的含义是：剂量 $x$ 可以影响 $A$；$x$ 与 $A$ 都可以影响 $(Y_E,Y_H)$；而 $Y_G$ 作为 $A$ 的函数，在给定 $A$ 后不再提供额外信息，但模型仍把它写进条件中以强调「是否达到 GSS」会影响后续结局。

**教学补充：这不是「$A$ 是中介变量」的因果声明。** 这是一个**概率分解**，不是因果 DAG。原书没有做中介分析，也没有声称「剂量只通过 $A$ 影响 $Y_E,Y_H$」；式 (14.1) 只是说联合分布可以按这个顺序因子化，条件项里仍保留 $x$ 的直接效应。

### 14.2.2 给定 A 的两个条件边际

对 $k=E,H$，条件边际为

$$
\pi_k(x,A,\theta_k)
=\Pr(Y_k=1\mid x,A,\theta_k)
=\operatorname{logit}^{-1}\{\eta_k(x,A,\theta_k)\},
\tag{14.2}
$$

线性预测子为

$$
\eta_k(x,A,\theta_k)
=\theta_{k,0}+\theta_{k,1}x^{\theta_{k,4}}
+\theta_{k,2}Z(A)+\theta_{k,3}(1-Y_G),
\tag{14.3}
$$

其中

$$
Z(A)=\left\{\frac{A+5}{15}\right\}^2,
\qquad
\theta_k=(\theta_{k,0},\theta_{k,1},\theta_{k,2},\theta_{k,3},\theta_{k,4}).
$$

**逐项读法：**

| 项 | 参数 | 作用 | 原书的方向假定 |
|---|---|---|---|
| 截距 | $\theta_{k,0}$ | 基线 log-odds | 实值，无约束 |
| 剂量主效应 | $\theta_{k,1}x^{\theta_{k,4}}$ | 剂量对结局的效应；幂参数让曲线可凸可凹 | $\theta_{E,1}\lt 0$，$\theta_{H,1}\gt 0$ |
| 镇静评分 | $\theta_{k,2}Z(A)$ | 当前镇静深度对结局的效应 | $\theta_{E,2}\lt 0$，$\theta_{H,2}\gt 0$ |
| 未达 GSS | $\theta_{k,3}(1-Y_G)$ | 未达 GSS 的额外惩罚/获益 | $\theta_{E,3}\lt 0$，$\theta_{H,3}\gt 0$ |
| 幂参数 | $\theta_{k,4}$ | 剂量效应的形状 | $\theta_{E,4},\theta_{H,4}\gt 0$ |

**为什么用 $Z(A)$ 而不是 $A$？** $A$ 的范围是 $-10$ 到 $+10$，理想值是 $-5$。若直接把 $A$ 放进线性项，$A=10$ 与 $A=-5$ 的差是 $15$，在 logit 尺度上会产生极大的效应，先验很难校准。$Z(A)$ 把「离理想值 $-5$ 的距离」平方后除以 $15^2$：

- $A=-5$：$Z=0$；
- $A=-10$：$Z=(5/15)^2=1/9$；
- $A=+10$：$Z=(15/15)^2=1$。

这样 $Z(A)$ 落在 $[0,1]$，且把「过深」与「过浅」都当作偏离理想值的方向；至于是有益还是有害，由 $\theta_{k,2}$ 的符号决定。原书说 $A=10$ 对应 $Z(A)=1$，与上式一致。

**方向假定的临床含义。** 给定初始镇静评分：

- 剂量越大，30 分钟内拔管的概率 $\pi_E$ 越低（$\theta_{E,1}\lt 0$）；
- 剂量越大，HEM 概率 $\pi_H$ 越高（$\theta_{H,1}\gt 0$）；
- 镇静评分越偏离理想值，$Y_E$ 越低、$Y_H$ 越高；
- 未达 GSS 会降低 $Y_E$、升高 $Y_H$。

这些方向不是从数据估计出来的，而是**写进先验的临床信念**。如果真实数据强烈反对这些方向，后验会被数据拉走，但先验本身不会允许「剂量越大越安全」这种与临床经验相反的初始设定。

### 14.2.3 FGM copula：Y_E 与 Y_H 的残余关联

给定边际 $\pi_E(x,A,\theta_E)$ 与 $\pi_H(x,A,\theta_H)$，原书用 FGM copula 构造联合分布。暂时略去 $(x,A,\theta)$，记

$$
\pi_{E,H}(y_E,y_H)
=\Pr(Y_E=y_E,Y_H=y_H\mid x,A,\theta),
\qquad y_E,y_H\in\{0,1\}.
$$

FGM copula 给出

$$
\begin{aligned}
\pi_{E,H}(y_E,y_H)
={}&\pi_E^{y_E}(1-\pi_E)^{1-y_E}
\pi_H^{y_H}(1-\pi_H)^{1-y_H}\\
&+\phi\,(-1)^{y_E+y_H}\pi_E(1-\pi_E)\pi_H(1-\pi_H),
\end{aligned}
\tag{14.4}
$$

其中关联参数 $-1\lt \phi\lt +1$。原书在参数向量里也用过符号 $\psi$ 表示这个关联参数（见 14.2 节末的 $\theta_{E,H}=(\theta_E,\theta_H,\psi)$），但公式 (14.4) 与模拟部分统一用 $\phi$。本讲统一写 $\phi$，并把原文的 $\psi$ 视为同一参数的不同记号（问题 139）。

**四个格子写出：**

$$
\begin{aligned}
\pi_{E,H}(1,1)&=\pi_E\pi_H+\phi\,\pi_E(1-\pi_E)\pi_H(1-\pi_H),\\
\pi_{E,H}(1,0)&=\pi_E(1-\pi_H)-\phi\,\pi_E(1-\pi_E)\pi_H(1-\pi_H),\\
\pi_{E,H}(0,1)&=(1-\pi_E)\pi_H-\phi\,\pi_E(1-\pi_E)\pi_H(1-\pi_H),\\
\pi_{E,H}(0,0)&=(1-\pi_E)(1-\pi_H)+\phi\,\pi_E(1-\pi_E)\pi_H(1-\pi_H).
\end{aligned}
$$

**性质：**

1. 四格之和恒为 $1$，因为基础乘积和恒为 $1$，而符号项 $(+1-1-1+1)=0$。
2. 行和与列和恒等于原来的边际 $\pi_E,\pi_H$，所以 $\phi$ 只改变关联，不改变边际。
3. $\phi\gt 0$ 时，「同时发生」$(1,1)$ 与「同时不发生」$(0,0)$ 都增加；$\phi\lt 0$ 时相反。这就是正/负关联。
4. $\phi=0$ 时退化为独立乘积。
5. 对给定的 $\pi_E,\pi_H$，并非所有 $\phi\in(-1,1)$ 都能保证四格非负；实际允许范围由 $\pi_E,\pi_H$ 决定。FGM 的优点是形式简单、边际不变；缺点是关联强度有限，不能表达很强的依赖。

**为什么用 FGM 而不是 Gaussian copula？** 原书没有解释。教学补充：两个结局都是二值，FGM 在二值情形下有闭式四格概率，直接进入似然；Gaussian copula 需要计算双变量正态分布函数，在 20 维参数、每个患者每个 $A$ 取值上反复求值会显著增加计算量。这是一个计算便利性选择，不是理论上的唯一选择。

### 交互演示：教程图 14-B　FGM 四格表与边际不变性

```html
<div class="viz" data-viz id="viz-14-fgm">
  <div class="viz-head">
    <p class="viz-title">教程图 14-B（对应式 14.4）　FGM copula 的四个格子</p>
    <p class="viz-sub">拖动 $\pi_E$、$\pi_H$ 与 $\phi$，看四个联合概率怎样变化。重点观察：无论 $\phi$ 怎么变，行和与列和都等于原来的两个边际。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:240px">
        <label for="fgm-pe">$\pi_E=\Pr(Y_E=1)$ <output id="fgm-pe-out">0.70</output></label>
        <input type="range" id="fgm-pe" min="0.05" max="0.95" step="0.01" value="0.70">
      </div>
      <div class="ctl" style="min-width:240px">
        <label for="fgm-ph">$\pi_H=\Pr(Y_H=1)$ <output id="fgm-ph-out">0.20</output></label>
        <input type="range" id="fgm-ph" min="0.01" max="0.80" step="0.01" value="0.20">
      </div>
      <div class="ctl" style="min-width:240px">
        <label for="fgm-phi">关联参数 $\phi$ <output id="fgm-phi-out">0.60</output></label>
        <input type="range" id="fgm-phi" min="-1" max="1" step="0.01" value="0.60">
      </div>
    </div>
    <div id="fgm-14-table" style="max-width:620px;margin:0 auto"></div>
    <div class="viz-readout prose" id="ro-14-fgm"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$Y_E=1$ 行</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>$Y_E=0$ 行</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>$Y_H=1$ 列</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>$Y_H=0$ 列</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var peIn = document.getElementById("fgm-pe");
    var phIn = document.getElementById("fgm-ph");
    var phiIn = document.getElementById("fgm-phi");
    var peOut = document.getElementById("fgm-pe-out");
    var phOut = document.getElementById("fgm-ph-out");
    var phiOut = document.getElementById("fgm-phi-out");
    var tbl = document.getElementById("fgm-14-table");
    var out = document.getElementById("ro-14-fgm");
    if (!peIn || !tbl) return;
    function cells(pe, ph, phi) {
      var base = pe * (1 - pe) * ph * (1 - ph);
      return {
        "11": pe * ph + phi * base,
        "10": pe * (1 - ph) - phi * base,
        "01": (1 - pe) * ph - phi * base,
        "00": (1 - pe) * (1 - ph) + phi * base
      };
    }
    function draw() {
      var pe = +peIn.value, ph = +phIn.value, phi = +phiIn.value;
      peOut.textContent = pe.toFixed(2);
      phOut.textContent = ph.toFixed(2);
      phiOut.textContent = phi.toFixed(2);
      var p = cells(pe, ph, phi);
      var d = 3;
      tbl.innerHTML =
        '<table class="compact" style="text-align:center">' +
        '<thead><tr><th></th><th style="color:var(--series-3)">Y_H=1</th><th style="color:var(--series-4)">Y_H=0</th><th>行和</th></tr></thead>' +
        '<tbody>' +
        '<tr><td style="color:var(--series-1)"><strong>Y_E=1</strong></td>' +
        '<td style="background:rgba(0,0,0,.04)"><strong>' + p["11"].toFixed(d) + '</strong></td>' +
        '<td>' + p["10"].toFixed(d) + '</td><td>' + pe.toFixed(d) + '</td></tr>' +
        '<tr><td style="color:var(--series-2)"><strong>Y_E=0</strong></td>' +
        '<td>' + p["01"].toFixed(d) + '</td>' +
        '<td style="background:rgba(0,0,0,.04)">' + p["00"].toFixed(d) + '</td><td>' + (1 - pe).toFixed(d) + '</td></tr>' +
        '<tr><td><strong>列和</strong></td><td>' + ph.toFixed(d) + '</td><td>' + (1 - ph).toFixed(d) + '</td><td>' +
        (p["11"] + p["10"] + p["01"] + p["00"]).toFixed(d) + '</td></tr>' +
        '</tbody></table>';
      var assoc = phi > 0 ? "正关联" : (phi < 0 ? "负关联" : "独立");
      out.innerHTML = "<strong>$\\phi=" + phi.toFixed(2) + "$：</strong>" + assoc +
        "。同时发生 $(Y_E,Y_H)=(1,1)$ 的概率为 " + p["11"].toFixed(3) +
        "，同时不发生 $(0,0)$ 的概率为 " + p["00"].toFixed(3) +
        "；行和仍为 $(" + pe.toFixed(2) + "," + (1 - pe).toFixed(2) + ")$，列和仍为 $(" +
        ph.toFixed(2) + "," + (1 - ph).toFixed(2) + ")$。" +
        "<br><span class='muted'>教学构造：边际取滑块值，只用于演示式 (14.4)。原书模型里 $\\pi_E,\\pi_H$ 本身随 $x$ 与 $A$ 变化，$\\phi$ 由后验估计。</span>";
    }
    [peIn, phIn, phiIn].forEach(function (z) { z.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点。** 把 $\phi$ 从 $-1$ 拉到 $+1$，四个格子会沿对角线「重新分配」概率，但边缘的四个和不变。这说明 FGM 是一个**只改关联、不改边际**的构造。实际建模时，边际由 (14.2)–(14.3) 决定，$\phi$ 只负责「两个结局是否倾向于一起发生」。

### 14.2.4 观测向量与联合分布

记 $\pi_A(a\mid x,\theta_A)=\Pr(A=a\mid x,\theta_A)$。观测向量是 $(A,Y_E,Y_H)$，其联合分布为

$$
\Pr(A=a,Y_E=y_E,Y_H=y_H\mid x,\theta)
=\pi_A(a\mid x,\theta_A)\,
\pi_{E,H}(y_E,y_H\mid x,a,\theta_{E,H}),
\tag{14.5}
$$

对 $a=-10,-9,\ldots,+9,+10$ 与 $y_E,y_H\in\{0,1\}$ 成立。

**注意：观测到的不是 $Y_G$，而是 $A$。** $Y_G$ 是 $A$ 的函数，不是独立观测。若把 $Y_G$ 当作观测，会重复计算信息；式 (14.5) 正确地只对 $A$ 的 21 个取值求和/建模。$Y=(Y_G,Y_E,Y_H)$ 的联合分布由式 (14.5) 对 $a=-7,\ldots,-3$（或其在 $A$ 定义域中的补集）求和得到：

$$
\pi_{G,E,H}(y\mid x,\theta)
=\sum_{a:\,Y_G(y_G)=1}\pi_A(a\mid x,\theta_A)\,
\pi_{E,H}(y_E,y_H\mid x,a,\theta_{E,H}),
$$

其中求和范围是 $a=-7,\ldots,-3$ 当 $y_G=1$，其余 $a$ 当 $y_G=0$。

### 14.2.5 无条件边际与总体成功

对 $k=E,H$，把条件概率对 $A$ 的分布平均：

$$
\bar\pi_k(x,\theta_k,\theta_A)
=\Pr(Y_k=1\mid x,\theta_k,\theta_A)
=\sum_{a=-10}^{+10}\pi_k(x,a,\theta_k)\,
\pi_A(a\mid x,\theta_A).
$$

原书在这里把 $\pi_A(a\mid x,\theta_Z)$ 写成 $\theta_Z$，但 $\theta_Z$ 在该章前文没有定义；结合式 (14.8) 的 $\theta_A=(\alpha,\gamma)$，应理解为 $\theta_A$（问题 140）。

**总体成功**定义为

$$
S=(GSS\text{ 且 }EXT)=(-7\le A\le -3\text{ 且 }Y_E=1),
$$

其概率为

$$
\pi_S(x,\theta)
=\Pr(Y_E=1\text{ 且 }-7\le A\le -3\mid x,\theta)
=\sum_{a=-7}^{-3}\Pr(Y_E=1\mid x,A=a,\theta_E)\,
\pi_A(a\mid x,\theta_A).
$$

**关键性质：** $\bar\pi_H$ 与 $\pi_S$ 都是对 $A$ 的**平均**，因此它们依赖 $\theta_A$，而且可以是 $x$ 的非单调函数。这一点直接决定了后面安全规则的形式：不能只看某个 $A$ 取值下的条件概率，必须对 $A$ 的边缘分布积分/求和。

### 14.2.6 Beta 回归潜变量与 A 的分布

$A$ 有 21 个取值，直接给每个剂量 20 个自由概率会需要 $6\times20=120$ 个参数。原书用一个 9 参数的 Beta 回归模型来压缩这个分布。

设潜变量 $W\in[0,1]$，$W\mid x$ 服从 Beta 分布。用均值–精度重参数化：

$$
W\mid x\sim Be(\mu_x\psi_x,(1-\mu_x)\psi_x),
$$

其密度为

$$
f_W(w\mid\theta_A,x)
=\frac{\Gamma(\psi_x)}{\Gamma(\mu_x\psi_x)\Gamma((1-\mu_x)\psi_x)}
w^{\mu_x\psi_x-1}(1-w)^{(1-\mu_x)\psi_x-1},
\tag{14.6}
$$

对 $0\lt w\lt 1$。均值参数 $\mu_x$ 采用**饱和模型**：

$$
\mu_x=\left(1+\sum_{r=1}^{j(x)}\alpha_r\right)^{-1},
$$
（原书未给这一式单独编号。）

其中 $j(x)=1,\ldots,6$ 是剂量的递增索引，$\alpha_1,\ldots,\alpha_6\gt 0$。精度参数为

$$
\psi_x=\{\mu_x(1-\mu_x)\}^{1-2\gamma_1}
(2+\gamma_2x^{\gamma_3})^2,
\tag{14.7}
$$

其中 $\gamma_1,\gamma_2\gt 0$，$\gamma_3$ 为实值。原书的 (14.7) 只编在精度模型上；均值的饱和模型紧接在前、未单独编号。本讲把两式分开写，以便逐项解释（问题 141）。

**参数含义：**

- $\alpha_r\gt 0$ 让 $\mu_x$ **随剂量递减**：剂量越高，潜变量 $W$ 的均值越靠近 0。由于 $A$ 随 $W$ 递减（见下），这对应「剂量越高、镇静越深」。
- $\psi_x$ 控制 Beta 分布的集中程度：$\psi_x$ 越大，分布越窄。
- $\gamma_1$ 控制「均值–方差」关系的形状；$\gamma_2$ 控制精度随剂量的变化幅度；$\gamma_3$ 控制这种变化的非线性形状。
- 这个模型与 Simas et al. (2010) 的广义 Beta 回归类似，但原书用的是饱和均值模型，不是简单的 logit 线性模型。

**A 的离散化。** 把 $[0,1]$ 等分成 21 个区间，令

$$
A=a\quad\Longleftrightarrow\quad
\frac{a+10}{21}\le W\le\frac{a+11}{21},
\qquad a=-10,-9,\ldots,+9,+10.
$$

因此

$$
\begin{aligned}
\pi_A(a\mid x,\theta_A)
&=\Pr\left(\frac{a+10}{21}\le W\le\frac{a+11}{21}\mid x,\theta_A\right)\\
&=B\left(\frac{a+11}{21},\mu_x\psi_x,(1-\mu_x)\psi_x\right)\\
&\quad-B\left(\frac{a+10}{21},\mu_x\psi_x,(1-\mu_x)\psi_x\right),
\end{aligned}
\tag{14.8}
$$

其中 $B(u,v,w)=\int_0^w p^{u-1}(1-p)^{v-1}\,dp$ 是（未归一化的）不完全 Beta 函数；若用正则化形式 $I_w(u,v)$，则两式只差一个常数因子 $B(u,v)$，在差分中会约掉。本讲沿用原书记号，把 $B$ 当作正则化不完全 Beta 函数使用（问题 142）。

**为什么 21 个区间、6 个剂量只需要 9 个参数？** 每个剂量有 21 个概率，但和为 1，所以有 20 个自由参数；6 个剂量共 120 个自由参数。Beta 模型用 $\alpha_1,\ldots,\alpha_6$ 与 $\gamma_1,\gamma_2,\gamma_3$ 共 9 个参数把这 120 维分布约束在一个光滑族里。原书说的「$6\times20=120$ 维分布由 9 参数模型表示」就是这个意思。

### 14.2.7 Y_G 的边际

由式 (14.8)，GSS 对应 $a=-7,\ldots,-3$，即 $W$ 从 $(3/21)$ 到 $(8/21)$，所以

$$
\pi_G(x,\theta_A)
=B\left(\frac{8}{21},\mu_x\psi_x,(1-\mu_x)\psi_x\right)
-B\left(\frac{3}{21},\mu_x\psi_x,(1-\mu_x)\psi_x\right).
\tag{14.9}
$$

**为什么 $\pi_G(x)$ 可以非单调？** 虽然 $W$ 的均值 $\mu_x$ 随剂量单调递减，但 GSS 对应的是 $W$ 的一个**中间区间** $[3/21,8/21]$。剂量太低时，$W$ 的分布偏向 1（A 偏正，镇静不足）；剂量太高时，$W$ 的分布偏向 0（A 偏负，过度镇静）；只有在中间某个剂量，$W$ 的质量才最多地落在 GSS 区间。因此 $\pi_G(x)$ 可以是倒 U 形，甚至更复杂的形状。这是「对潜变量单调」不等于「对观测事件单调」的典型例子。

### 交互演示：教程图 14-C　Beta 潜变量怎样生成 A 的分布

```html
<div class="viz" data-viz id="viz-14-beta">
  <div class="viz-head">
    <p class="viz-title">教程图 14-C（对应式 14.6–14.9）　从 W 的 Beta 分布到 A 的 21 个概率</p>
    <p class="viz-sub">固定一组教学参数 $\alpha=(.10,.20,.40,.80,1.60,3.20)$、$\gamma=(.25,2,.5)$，切换剂量，看 $A$ 的分布怎样移动，以及 $\pi_G$ 为什么会先升后降。参数是教学构造，不是原书伪样本先验。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:100%">
        <label>剂量（mg/kg）</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap" id="beta-14-btns"></div>
      </div>
      <div class="ctl" style="min-width:260px">
        <label for="beta-14-g1">$\gamma_1$ <output id="beta-14-g1-out">0.25</output></label>
        <input type="range" id="beta-14-g1" min="0.05" max="0.60" step="0.01" value="0.25">
      </div>
    </div>
    <div id="fig-14-beta" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-14-beta"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>GSS 区间内的 $A$</span>
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.55"></span>GSS 区间外</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var Chart = window.Phase12 && window.Phase12.Chart;
    var host = document.getElementById("fig-14-beta");
    if (!host || !Chart) return;
    var DOSES = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0];
    var ALPHA = [.10, .20, .40, .80, 1.60, 3.20];
    var G2 = 2.0, G3 = .50;
    var out = document.getElementById("ro-14-beta");
    var btns = document.getElementById("beta-14-btns");
    var g1In = document.getElementById("beta-14-g1");
    var g1Out = document.getElementById("beta-14-g1-out");
    var sel = 5;

    function lgamma(x) {
      var c = [76.18009172947146, -86.50532032941677, 24.01409824083091,
               -1.231739572450155, .1208650973866179e-2, -.5395239384953e-5];
      var y = x, tmp = x + 5.5;
      tmp -= (x + .5) * Math.log(tmp);
      var ser = 1.000000000190015;
      for (var j = 0; j < 6; j++) ser += c[j] / ++y;
      return -tmp + Math.log(2.5066282746310005 * ser / x);
    }
    function betacf(a, b, x) {
      var MAXIT = 200, EPS = 3e-12, FPMIN = 1e-300;
      var qab = a + b, qap = a + 1, qam = a - 1;
      var c = 1, d = 1 - qab * x / qap;
      if (Math.abs(d) < FPMIN) d = FPMIN;
      d = 1 / d;
      var h = d;
      for (var m = 1; m <= MAXIT; m++) {
        var m2 = 2 * m;
        var aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
        c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
        d = 1 / d; h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
        c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
        d = 1 / d;
        var del = d * c; h *= del;
        if (Math.abs(del - 1) < EPS) break;
      }
      return h;
    }
    function ibeta(x, a, b) {
      if (x <= 0) return 0;
      if (x >= 1) return 1;
      var bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) +
                        a * Math.log(x) + b * Math.log(1 - x));
      if (x < (a + 1) / (a + b + 2)) return bt * betacf(a, b, x) / a;
      return 1 - bt * betacf(b, a, 1 - x) / b;
    }
    function piA(a, mu, psi) {
      return ibeta((a + 11) / 21, mu * psi, (1 - mu) * psi) -
             ibeta((a + 10) / 21, mu * psi, (1 - mu) * psi);
    }
    function params(j, g1) {
      var mu = 1 / (1 + ALPHA.slice(0, j).reduce(function (s, z) { return s + z; }, 0));
      var psi = Math.pow(mu * (1 - mu), 1 - 2 * g1) *
                Math.pow(2 + G2 * Math.pow(DOSES[j - 1] / 1.75, G3), 2);
      return { mu: mu, psi: psi };
    }
    function draw() {
      var g1 = +g1In.value;
      g1Out.textContent = g1.toFixed(2);
      var j = sel + 1;
      var pr = params(j, g1);
      var grid = [-10, -9, -8, -7, -6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10];
      var vals = grid.map(function (a) { return piA(a, pr.mu, pr.psi); });
      var pg = vals.slice(grid.indexOf(-7), grid.indexOf(-3) + 1)
                    .reduce(function (s, z) { return s + z; }, 0);
      var yMax = Math.max(.10, Math.max.apply(null, vals) * 1.10);
      host.innerHTML = "";
      var chart = new Chart(host, {
        height: 260, xDomain: [-10.5, 10.5], yDomain: [0, yMax],
        xTickValues: [-10, -7, -5, -3, 0, 5, 10], yTicks: 4,
        xLabel: "A = 五项评分之和", yLabel: "Pr(A=a)",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); },
        margin: { top: 20, right: 18, bottom: 42, left: 60 }
      }).setScales([-10.5, 10.5], [0, yMax]);
      chart.axes();
      chart.rect(-7, 0, 4, yMax, { color: "var(--series-3)", opacity: .10 });
      for (var i = 0; i < grid.length; i++) {
        var a = grid[i];
        var inG = a >= -7 && a <= -3;
        chart.rect(a - .42, 0, .84, vals[i], {
          color: inG ? "var(--series-3)" : "var(--series-1)",
          opacity: inG ? .92 : .55
        });
      }
      chart.text(chart.x(-7), chart.y(yMax) + 12, "-7", { anchor: "middle", size: 9, color: "var(--series-3)" });
      chart.text(chart.x(-3), chart.y(yMax) + 12, "-3", { anchor: "middle", size: 9, color: "var(--series-3)" });
      chart.text(chart.x(-5), chart.y(yMax * .96), "GSS", { anchor: "middle", size: 10, color: "var(--series-3)" });
      out.innerHTML = "<strong>剂量 $" + DOSES[sel].toFixed(1) + "$ mg/kg：</strong>" +
        "$\\mu_x=" + pr.mu.toFixed(3) + "$，$\\psi_x=" + pr.psi.toFixed(2) +
        "$，$\\pi_G=" + pg.toFixed(3) + "$。" +
        " 图上绿色柱是 $A\\in\\{-7,\\ldots,-3\\}$，它们的和就是 $\\pi_G$。" +
        "<br><span class='muted'>教学参数：$\\alpha=(.10,.20,.40,.80,1.60,3.20)$，$\\gamma_2=2$，$\\gamma_3=.5$。$\\gamma_1$ 用滑块；改变它只改精度，不改均值。原书没有报告画 Figure 14.2 所用的真值参数。</span>";
    }
    DOSES.forEach(function (d, i) {
      var b = document.createElement("button");
      b.className = "btn" + (i === sel ? " on" : "");
      b.setAttribute("data-d", i);
      b.textContent = d.toFixed(1);
      b.addEventListener("click", function () {
        sel = i;
        Array.prototype.forEach.call(btns.querySelectorAll(".btn"), function (x) {
          x.classList.toggle("on", +x.getAttribute("data-d") === i);
        });
        draw();
      });
      btns.appendChild(b);
    });
    g1In.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点。** 剂量从 $0.5$ 升到 $3.0$ 时，$A$ 的分布从右侧（镇静不足）整体左移。$\pi_G$ 不是随剂量单调上升：它在中间剂量达到最大，然后在 $3.0$ 处因过度镇静而下降。这个「先升后降」正是式 (14.9) 的中间区间效应，也是为什么设计必须同时看 $Y_E$ 与 $Y_H$，不能只看 $Y_G$。

### 14.2.8 Figure 14.2：四个情景下的真实概率曲线

原书 Figure 14.2 用四个面板展示四个情景下 $\Pr(GSS\mid x)$、$\Pr(EXT\mid x)$、$\Pr(HEM\mid x)$ 与 $\Pr(Success\mid x)$ 作为剂量 $x$ 的函数。原图的纵轴范围是：

- GSS：$0$–$100\%$；
- EXT：$60$–$100\%$（因为至少有一个可接受剂量的情景下，$EXT$ 概率必须很大）；
- HEM：$0$–$50\%$（因为可接受情景下 HEM 概率必须很小）；
- Success：$0$–$100\%$。

原书强调：四个情景只画 Scenario 2、4、6、7；曲线可以单调递增、单调递减或倒 U 形，$\Pr(HEM\mid x)$ 随 $x$ 递增但增速可以从极小到极大。模型的灵活性在于**允许这些形状**，而不是预先规定某一种。

**注意：原书没有给出画图所用的真值参数或数值表。** 下面的教程图 14-G 用按原图目测的锚点重画四条曲线，只用于观察形状，不能当作原书数据；纵轴范围按原图分别设置。

### 交互演示：教程图 14-G　四个情景的概率曲线

```html
<div class="viz" data-viz id="viz-14-shapes">
  <div class="viz-head">
    <p class="viz-title">教程图 14-G（重画 Figure 14.2）　四个情景的 GSS、EXT、HEM 与 Success</p>
    <p class="viz-sub">切换结局，看四个情景的曲线形状。锚点按原图目测（±1–2 个百分点），原书没有数值表；曲线只用于观察「可增、可减、可倒 U」的灵活性，不是模拟输出。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:100%">
        <label>结局</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap" id="shapes-14-btns">
          <button class="btn on" data-o="0">GSS</button>
          <button class="btn" data-o="1">EXT</button>
          <button class="btn" data-o="2">HEM</button>
          <button class="btn" data-o="3">Success</button>
        </div>
      </div>
    </div>
    <div id="fig-14-shapes" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-14-shapes"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Scenario 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Scenario 4</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>Scenario 6</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>Scenario 7</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var Chart = window.Phase12 && window.Phase12.Chart;
    var host = document.getElementById("fig-14-shapes");
    if (!host || !Chart) return;
    var D = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0];
    var Y = [
      { name: "GSS",     lo: 0,   hi: 100, vals: [[75,68,61,56,53,50],[60,75,76,70,60,43],[13,35,50,75,72,82],[7,48,68,70,62,60]] },
      { name: "EXT",     lo: 60,  hi: 100, vals: [[94,92,82,78,75,72],[86,90,90,86,82,53],[74,82,82,86,86,83],[72,85,78,65,85,78]] },
      { name: "HEM",     lo: 0,   hi: 50,  vals: [[1,4,8,12,17,21],[5,5,4,2,2,2],[4,5,5,4,5,23],[2,4,3,3,6,7]] },
      { name: "Success", lo: 0,   hi: 100, vals: [[70,67,56,52,49,41],[52,68,69,60,52,30],[14,36,45,65,62,70],[6,16,25,42,55,46]] }
    ];
    var COLS = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];
    var DASH = [null, "6 4", "10 4", "2 4"];
    var out = document.getElementById("ro-14-shapes");
    var btns = document.getElementById("shapes-14-btns");
    var sel = 0;
    function shape(v) {
      var imax = 0;
      for (var i = 1; i < v.length; i++) if (v[i] > v[imax]) imax = i;
      if (imax === 0) return "整体递减";
      if (imax === v.length - 1) return "整体递增";
      return "倒 U 形（峰值在 " + D[imax].toFixed(1) + "）";
    }
    function draw() {
      var yy = Y[sel];
      host.innerHTML = "";
      var chart = new Chart(host, {
        height: 320, xDomain: [0.35, 3.15], yDomain: [yy.lo, yy.hi],
        xTickValues: D, yTicks: 5,
        xLabel: "剂量 (mg/kg)", yLabel: yy.name + " (%)",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(0); },
        margin: { top: 22, right: 24, bottom: 46, left: 62 }
      }).setScales([0.35, 3.15], [yy.lo, yy.hi]);
      chart.axes();
      for (var s = 0; s < 4; s++) {
        var pts = D.map(function (d, i) { return [d, yy.vals[s][i]]; });
        chart.line(pts, { color: COLS[s], width: 2, dash: DASH[s] });
        chart.dots(pts, { color: COLS[s], r: 3 });
      }
      var desc = yy.vals.map(function (v, s) { return "情景 " + [2,4,6,7][s] + " " + shape(v); }).join("；");
      out.innerHTML = "<strong>" + yy.name + "：</strong>" + desc +
        "。<br><span class='muted'>锚点为按原图目测的示意值（±1–2 个百分点）；原书 Figure 14.2 没有数值表，也没有给出真值参数。本图不是模拟输出。</span>";
    }
    Array.prototype.forEach.call(btns.querySelectorAll("[data-o]"), function (b) {
      b.addEventListener("click", function () {
        sel = +b.getAttribute("data-o");
        Array.prototype.forEach.call(btns.querySelectorAll("[data-o]"), function (x) {
          x.classList.toggle("on", x === b);
        });
        draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点：**

- GSS 在情景 2 递减、情景 4 倒 U、情景 6/7 递增；这正是「相同剂量区间内可以出现完全不同的单调性」。
- EXT 在情景 2 递减、情景 4 前段平稳后骤降、情景 6 递增、情景 7 先升后降。原书把 EXT 的纵轴截在 $60$–$100\%$，因为低于 $60\%$ 的情景通常没有可接受剂量。
- HEM 在情景 2、4、6、7 都随剂量上升，但斜率差别很大；情景 6 在 $3.0$ 处从 $5\%$ 跳到 $23\%$，情景 4 几乎平在 $2\%$–$5\%$。
- Success 是 GSS 与 EXT 的联合事件，不一定等于两者概率的乘积（因为 $Y_E$ 与 $Y_H$、以及 $A$ 的关联）；曲线形状可以比 GSS 或 EXT 更复杂。

**模型灵活性的意义。** 原书用这张图说明：模型不是「假定 GSS 随剂量单调下降」或「假定 HEM 随剂量线性上升」，而是允许数据在这些形状之间选择。这一点对新生儿试验尤其重要，因为不同胎龄、不同合并症的患儿可能对应不同的真实曲线。
---

## 14.3 先验与似然

### 14.3.1 20 维参数向量

把各项收齐，模型参数是

$$
\theta=(\phi,\alpha,\gamma,\theta_E,\theta_H),
\qquad \dim(\theta)=20.
$$

其中：

| 子向量 | 分量 | 维数 | 含义 |
|---|---|---|---:|
| $\phi$ | 1 | 1 | $Y_E$ 与 $Y_H$ 的 FGM 关联参数 |
| $\alpha$ | $\alpha_1,\ldots,\alpha_6$ | 6 | Beta 潜变量均值 $\mu_x$ 的饱和模型参数 |
| $\gamma$ | $\gamma_1,\gamma_2,\gamma_3$ | 3 | Beta 精度 $\psi_x$ 的参数 |
| $\theta_E$ | $\theta_{E,0},\ldots,\theta_{E,4}$ | 5 | EXT 的条件 logit 模型 |
| $\theta_H$ | $\theta_{H,0},\ldots,\theta_{H,4}$ | 5 | HEM 的条件 logit 模型 |

合计 $1+6+3+5+5=20$。原书在 14.3 节把关联参数写成 $\rho$（$\rho\sim\text{Uniform}[-1,+1]$），而在 14.2 节写 $\psi$、在 (14.4) 写 $\phi$；三处指同一个关联参数（问题 139）。本讲统一用 $\phi$。

### 14.3.2 先验的构造

原书对 $\phi$ 取

$$
\phi\sim\text{Uniform}[-1,+1].
$$

其余 19 个参数用**伪样本（pseudo-sample）方法**建立先验，细节在 Thall et al. (2014b)。分布族如下：

| 分布族 | 参数 | 约束 |
|---|---|---|
| 截断正态（下界 0） | $\alpha_1,\ldots,\alpha_6$；$-\theta_{E,1},-\theta_{E,2},-\theta_{E,3}$；$\theta_{H,1},\theta_{H,2},\theta_{H,3}$ | 保证 $\alpha_r\gt 0$，$\theta_{E,1},\theta_{E,2},\theta_{E,3}\lt 0$，$\theta_{H,1},\theta_{H,2},\theta_{H,3}\gt 0$ |
| 对数正态 | $\gamma_1,\gamma_2,\theta_{E,4},\theta_{H,4}$ | 保证 $\gamma_1,\gamma_2\gt 0$，$\theta_{E,4},\theta_{H,4}\gt 0$ |
| 正态 | $\gamma_3,\theta_{E,0},\theta_{H,0}$ | 实值，无约束 |

**为什么用截断正态而不是「先取正态再取绝对值」？** 截断正态保留了「负值被截掉、剩余质量重新归一化」的概率解释；取绝对值会把负值折叠到正值，改变先验的形状与分位数。伪样本方法先用临床专家的判断构造一个「伪数据集」，再以伪数据的后验众数/均值作为先验中心；截断与对数正态的选择是为了让方向约束与正值约束自动成立。

**ESS $=0.10$ 是什么意思？** 有效样本量（effective sample size, ESS）衡量先验相当于多少个患者的信息。原书把先验方差校准到 ESS $=0.10$，意思是：这个 20 维先验整体上只相当于 **0.1 个患者**的信息，非常弱。Morita et al. (2008, 2010) 给出了 ESS 的校准方法；原书没有在正文展开计算细节。

**教学补充：ESS 0.10 不是「先验没有信息」。** 先验的中心仍来自专家判断，方向约束也写得很强；弱的是**方差**，不是**均值**。一个方向错误但方差很大的先验，仍可能把后验拉向错误区域，直到数据足够多。原书用伪样本方法同时校准均值与方差，是为了让先验「方向合理、强度很弱」。

### 14.3.3 似然

对第 $i$ 位患者的观测

$$
Y_i^o=(A_i,Y_{i,E},Y_{i,H}),\qquad i=1,\ldots,n,
$$

前 $n$ 位患者的似然为

$$
L_n(\mathcal Y_n^o\mid\theta)
=\prod_{i=1}^{n}
\pi_A(A_i\mid x[i],\theta_A)\,
\pi_{E,H}(Y_{i,E},Y_{i,H}\mid x[i],A_i,\theta_{E,H}),
$$

其中 $x[i]$ 是第 $i$ 位患者实际接受的标准化剂量。注意：

- 第一项只依赖 $\theta_A=(\alpha,\gamma)$，因为 $A$ 的分布只由 Beta 回归决定；
- 第二项依赖 $\theta_{E,H}=(\theta_E,\theta_H,\phi)$，并通过 $A_i$ 与 $x[i]$ 进入；
- $Y_G$ 不出现在似然里，因为它是 $A$ 的确定性函数，不是独立观测；
- 若某位患者的 $A$ 缺失（例如未完成五项评分），似然需要额外处理；原书试验方案假定 $A$ 在首次给药后五分钟内完整记录。

---

## 14.4 判定标准

### 14.4.1 Table 14.1：四套效用

原书请新生儿科医师提炼了一套**共识效用**，又构造了三套假想备选效用用于敏感性分析。效用刻度是 $0$–$100$：

- 最好事件（GSS = yes，EXT = yes，HEM = no）赋 $100$；
- 最坏事件（GSS = no，EXT = no，HEM = yes）赋 $0$；
- 其余六格在「GSS 或 EXT 由 no 变 yes 时效用上升、HEM 由 no 变 yes 时效用下降」的约束下提炼。

**共识效用（Elicited Consensus Utility）**

| HEM | GSS=Yes, EXT=Yes | GSS=Yes, EXT=No | GSS=No, EXT=Yes | GSS=No, EXT=No |
|---|---:|---:|---:|---:|
| Yes | 60 | 20 | 40 | 0 |
| No | 100 | 80 | 90 | 70 |

**假想备选 1：更重视 GSS（GSS given greater importance）**

| HEM | GSS=Yes, EXT=Yes | GSS=Yes, EXT=No | GSS=No, EXT=Yes | GSS=No, EXT=No |
|---|---:|---:|---:|---:|
| Yes | 80 | 60 | 20 | 0 |
| No | 100 | 90 | 45 | 35 |

**假想备选 2：更重视 EXT（EXT given greater importance）**

| HEM | GSS=Yes, EXT=Yes | GSS=Yes, EXT=No | GSS=No, EXT=Yes | GSS=No, EXT=No |
|---|---:|---:|---:|---:|
| Yes | 80 | 10 | 70 | 0 |
| No | 100 | 40 | 95 | 35 |

**假想备选 3：更重视 HEM（HEM given greater importance）**

| HEM | GSS=Yes, EXT=Yes | GSS=Yes, EXT=No | GSS=No, EXT=Yes | GSS=No, EXT=No |
|---|---:|---:|---:|---:|
| Yes | 30 | 10 | 20 | 0 |
| No | 100 | 90 | 95 | 85 |

**读法：**

- 共识效用给「GSS 与 EXT 都成功、无 HEM」满分 100；给「GSS 失败、EXT 失败、有 HEM」0 分。
- 「GSS 成功、EXT 失败、有 HEM」只有 20 分：插管成功但拔管延迟且发生 HEM，仍然很差。
- 「GSS 失败、EXT 成功、无 HEM」有 90 分：虽然镇静不足，但程序快速完成且无不良事件，临床结果并不差。
- HEM 的惩罚很大：同一 GSS/EXT 组合下，HEM yes 比 HEM no 低 30–60 分。
- 三套备选分别把某一结局的权重放大，用来检验设计是否「只对某一套效用最优」。

**注意：效用不是概率，也不是 QALY。** 它是人为提炼的相对可取度，只有序数/区间尺度的意义；原书没有给出货币化或健康效用值的解释。跨试验比较效用绝对值没有意义，比较**同一试验内不同剂量的排序**才有意义。

### 14.4.2 平均效用与后验均值决策

对 $y=(y_G,y_E,y_H)$，给定 $\theta$ 时剂量 $x$ 的平均效用是

$$
U(x\mid\theta)
=\sum_{y}U(y)\,\pi_{G,E,H}(y\mid x,\theta),
$$

其中求和遍历 $8$ 个可能的 $(y_G,y_E,y_H)$ 组合。后验平均效用是

$$
u(x\mid\mathcal D_n)
=\int_\theta U(x\mid\theta)\,p(\theta\mid\mathcal D_n)\,d\theta,
$$

即「若下一位婴儿接受剂量 $x$，在当前数据下的期望效用」。

**$U^{\rm opt}$ 的决策规则：** 在「递增时不得跳过尚未尝试的剂量」的约束下，每个后续队列选择使 $u(x\mid\mathcal D_n)$ 最大的剂量：

$$
x^{\rm opt}(\mathcal D_n)
=\arg\max_{x\in\{x_1,\ldots,x_6\}}u(x\mid\mathcal D_n),
$$

但只能选已尝试剂量或紧邻的下一剂量，不能从 $1.0$ 直接跳到 $3.0$。

**为什么加「不跳级」？** 这是伦理约束，不是统计约束。即使模型认为高剂量效用更高，也必须先在该剂量以下的每个未试剂量积累数据，否则一旦模型外推错误，患者会直接暴露在未验证的高剂量下。原书在 14.4 节明确写出这条限制。

### 14.4.3 Table 14.2：为什么不能只看 GSS

原书用一个人为构造的两剂量例子说明「单结局准则」与「效用准则」可以给出相反结论。表 14.2 对 $2.0$ 与 $3.0$ mg/kg、八个基本结局，给出真实概率 $\pi^{\rm true}_{G,E,H}(y)$ 与加权效用 $\pi^{\rm true}_{G,E,H}(y)\times U(y)$（共识效用）。

**剂量 2.0 mg/kg**

| HEM | GSS=Yes, EXT=Yes | GSS=Yes, EXT=No | GSS=No, EXT=Yes | GSS=No, EXT=No |
|---|---:|---:|---:|---:|
| Yes | .04, 2.4 | .01, 0.2 | .03, 1.2 | .02, 0 |
| No | .45, 45.0 | .15, 12.0 | .20, 18.0 | .10, 7.0 |

$$
\bar U^{\rm true}=85.8,\qquad
\pi_G^{\rm true}=.65,\qquad
\pi_H^{\rm true}=.10.
$$

**剂量 3.0 mg/kg**

| HEM | GSS=Yes, EXT=Yes | GSS=Yes, EXT=No | GSS=No, EXT=Yes | GSS=No, EXT=No |
|---|---:|---:|---:|---:|
| Yes | .14, 8.4 | .08, 1.6 | .04, 1.6 | .04, 0 |
| No | .40, 40.0 | .18, 14.4 | .06, 5.4 | .06, 4.2 |

$$
\bar U^{\rm true}=75.6,\qquad
\pi_G^{\rm true}=.80,\qquad
\pi_H^{\rm true}=.30.
$$

**冲突：**

- 只看 $\pi_G$：$3.0$ 的 GSS 概率 $.80$ 高于 $2.0$ 的 $.65$，所以选 $3.0$。
- 看平均效用：$2.0$ 的 $85.8$ 高于 $3.0$ 的 $75.6$，所以选 $2.0$。
- 原因：$3.0$ 虽然更容易达到 GSS，但 HEM 概率从 $.10$ 升到 $.30$，而 HEM 的效用惩罚很大；$2.0$ 在「未达 GSS 但避免 HEM」的格子上贡献了大量加权效用（例如 GSS=No, EXT=Yes, HEM=No 的 $.20\times90=18.0$）。
- 结论：$\pi_G$ 准则忽略了 EXT 与 HEM，不能作为剂量选择的唯一依据。效用准则把三个结局放在同一把尺上，信息更完整。

**教学补充：这个例子是「构造」的，不是试验数据。** 表中八个概率在每个剂量下和为 $1$，加权效用之和就是 $\bar U^{\rm true}$；它们是原书为了说明逻辑而设定的，不能当作患者观测。R 第 2 节逐格核对了 16 个乘积与两个总和，结果与表中数字一致。

### 交互演示：教程图 14-D　单看 GSS 与看平均效用的冲突

```html
<div class="viz" data-viz id="viz-14-utable">
  <div class="viz-head">
    <p class="viz-title">教程图 14-D（重画 Table 14.2）　八个基本结局的加权效用</p>
    <p class="viz-sub">每组柱依次是 2.0 mg/kg 与 3.0 mg/kg 的 $\pi^{\rm true}(y)\times U(y)$。看两组柱的总和：2.0 的总效用更高，但 3.0 的 GSS 概率更高。数值照录 Table 14.2。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:100%">
        <label>结局代码（顺序：GSS / EXT / HEM，$+$ 表示 yes，$-$ 表示 no）</label>
        <div style="display:flex;gap:5px;margin-top:5px;flex-wrap:wrap" id="utable-14-btns">
          <button class="btn on" data-u="0">按效用</button>
          <button class="btn" data-u="1">只看 GSS</button>
          <button class="btn" data-u="2">看 HEM</button>
        </div>
      </div>
    </div>
    <div id="fig-14-utable" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-14-utable"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>2.0 mg/kg</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>3.0 mg/kg</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var Chart = window.Phase12 && window.Phase12.Chart;
    var host = document.getElementById("fig-14-utable");
    if (!host || !Chart) return;
    var P20 = [.04, .01, .03, .02, .45, .15, .20, .10];
    var P30 = [.14, .08, .04, .04, .40, .18, .06, .06];
    var U   = [60, 20, 40, 0, 100, 80, 90, 70];
    var CODES = ["+++", "+-+", "-++", "--+", "++-", "+--", "-+-", "---"];
    var out = document.getElementById("ro-14-utable");
    var btns = document.getElementById("utable-14-btns");
    var mode = 0;
    function draw() {
      var w20 = P20.map(function (p, i) { return p * U[i]; });
      var w30 = P30.map(function (p, i) { return p * U[i]; });
      var sum20 = w20.reduce(function (s, z) { return s + z; }, 0);
      var sum30 = w30.reduce(function (s, z) { return s + z; }, 0);
      host.innerHTML = "";
      var chart = new Chart(host, {
        height: 330, xDomain: [0.5, 8.5], yDomain: [0, 46],
        xTickValues: [1, 2, 3, 4, 5, 6, 7, 8], yTicks: 5,
        xLabel: "结局代码（GSS / EXT / HEM）", yLabel: "π × U",
        xFormat: function (v) { return CODES[v - 1]; },
        yFormat: function (v) { return v.toFixed(0); },
        margin: { top: 24, right: 18, bottom: 58, left: 54 }
      }).setScales([0.5, 8.5], [0, 46]);
      chart.axes();
      for (var i = 0; i < 8; i++) {
        chart.rect(i + 1 - .28, 0, .24, w20[i], { color: "var(--series-1)", opacity: .85 });
        chart.rect(i + 1 + .04, 0, .24, w30[i], { color: "var(--series-2)", opacity: .85 });
        chart.text(chart.x(i + 1 - .16), chart.y(w20[i]) - 5, w20[i].toFixed(1),
          { anchor: "middle", size: 7.5, color: "var(--series-1)" });
        chart.text(chart.x(i + 1 + .16), chart.y(w30[i]) - 5, w30[i].toFixed(1),
          { anchor: "middle", size: 7.5, color: "var(--series-2)" });
      }
      var pg20 = P20[0] + P20[1] + P20[4] + P20[5];
      var pg30 = P30[0] + P30[1] + P30[4] + P30[5];
      var ph20 = P20[0] + P20[1] + P20[2] + P20[3];
      var ph30 = P30[0] + P30[1] + P30[2] + P30[3];
      var head = mode === 0 ? "按平均效用" : (mode === 1 ? "只看 GSS" : "只看 HEM");
      var verdict;
      if (mode === 0) verdict = "2.0 的 $\\bar U^{\\rm true}=" + sum20.toFixed(1) + "$ 高于 3.0 的 " + sum30.toFixed(1) + "，选 2.0。";
      else if (mode === 1) verdict = "3.0 的 $\\pi_G=" + pg30.toFixed(2) + "$ 高于 2.0 的 " + pg20.toFixed(2) + "，选 3.0。";
      else verdict = "3.0 的 $\\pi_H=" + ph30.toFixed(2) + "$ 高于 2.0 的 " + ph20.toFixed(2) + "，3.0 更不安全。";
      out.innerHTML = "<strong>" + head + "：</strong>" + verdict +
        " 2.0 的加权效用和为 " + sum20.toFixed(1) + "，3.0 为 " + sum30.toFixed(1) +
        "；$\\pi_G$ 分别为 " + pg20.toFixed(2) + " / " + pg30.toFixed(2) +
        "，$\\pi_H$ 分别为 " + ph20.toFixed(2) + " / " + ph30.toFixed(2) + "。" +
        "<br><span class='muted'>数值照录原书 Table 14.2；八个概率在每个剂量下和为 1。比较的是「同一数据、不同判定标准」，不是两个剂量在同一准则下的差异。</span>";
    }
    Array.prototype.forEach.call(btns.querySelectorAll("[data-u]"), function (b) {
      b.addEventListener("click", function () {
        mode = +b.getAttribute("data-u");
        Array.prototype.forEach.call(btns.querySelectorAll("[data-u]"), function (x) {
          x.classList.toggle("on", x === b);
        });
        draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点。** 三个按钮不是三种「模型」，而是三种**判据**作用在同一张 Table 14.2 上。按效用选 2.0，按 GSS 选 3.0，按 HEM 判 3.0 更差。三者并不矛盾，因为它们回答不同问题：效用问「哪个剂量的总体期望更好」，GSS 问「哪个更容易插管」，HEM 问「哪个更安全」。原书的立场是：剂量选择必须同时回答这三个问题，而效用是把三者合成一个决策目标的工具。

### 14.4.4 可接受性规则 (14.10)–(14.11)

仅按效用最大化还不够：一个剂量可能在效用上最优，却在安全性或总体成功率上不可接受。原书加了两个后验概率门控。

给定医师指定的固定上限 $\bar\pi_H^*$，剂量 $x$ **不安全**，若

$$
\Pr\{\bar\pi_H(x,\theta_H,\theta_A)\gt\bar\pi_H^*\mid\mathcal D_n\}\gt p_{U,H}.
\tag{14.10}
$$

给定固定下限 $\pi_S^*$，剂量 $x$ 的**总体成功率不可接受**，若

$$
\Pr\{\pi_S(x,\theta_E,\theta_A)\lt\pi_S^*\mid\mathcal D_n\}\gt p_{U,S}.
\tag{14.11}
$$

既不满足 (14.10) 也不满足 (14.11) 的剂量构成**可接受集** $\mathcal A(\mathcal D_n)$。原书取

$$
\bar\pi_H^*=.10,\qquad
\pi_S^*=.60,\qquad
p_{U,H}=p_{U,S}=.95.
$$

**逐条读法：**

- (14.10) 是「有超过 95% 的后验概率认为 HEM 概率高于 10%」才判不安全；不是「后验均值高于 10%」。
- (14.11) 是「有超过 95% 的后验概率认为总体成功率低于 60%」才判不可接受。
- 两个规则是「或」：任一越界就剔除。
- 规则用的是**后验概率**，所以同样的后验均值，若后验很宽，可能不会触发；若后验很窄且刚好越界，可能触发。这是贝叶斯安全门控与「点估计阈值」的关键区别。
- 原书在 (14.10) 中写 $\theta_Z$，但 $\theta_Z$ 没有定义；按上下文应为 $\theta_A$（问题 140）。本讲统一写 $\theta_A$。

**$U^{\rm opt}(Acc)$ 的决策规则：**

$$
x^{\rm opt}_{Acc}(\mathcal D_n)
=\arg\max_{x\in\mathcal A(\mathcal D_n)}u(x\mid\mathcal D_n),
$$

即先在可接受集内，再最大化后验平均效用。若 $\mathcal A(\mathcal D_n)$ 为空，停止试验，不选任何剂量。

**教学补充：为什么阈值是 .10 与 .60？** 原书说这两个数值「相当严苛，紧紧限制可接受剂量集」，并强调对新生儿试验而言这是伦理上必要的。.10 的 HEM 上限意味着「每 10 个婴儿最多 1 个发生复合血液动力学事件」；.60 的成功下限意味着「至少 60% 的婴儿既达到 GSS 又在 30 分钟内拔管」。这两个数字不是统计最优值，而是临床与伦理的判断。

### 交互演示：教程图 14-E　可接受性规则怎样随阈值变化

```html
<div class="viz" data-viz id="viz-14-acc">
  <div class="viz-head">
    <p class="viz-title">教程图 14-E（对应式 14.10–14.11）　后验概率平面上的可接受集</p>
    <p class="viz-sub">每个点是一个剂量；横轴是 $\Pr(\bar\pi_H\gt\bar\pi_H^*\mid\mathcal D_n)$，纵轴是 $\Pr(\pi_S\lt\pi_S^*\mid\mathcal D_n)$。右上方的点越界。后验是教学构造的 Beta 分布，不是原书 MCMC 输出。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:230px">
        <label for="acc-14-h">HEM 上限 $\bar\pi_H^*$ <output id="acc-14-h-out">0.10</output></label>
        <input type="range" id="acc-14-h" min="0.05" max="0.20" step="0.01" value="0.10">
      </div>
      <div class="ctl" style="min-width:230px">
        <label for="acc-14-s">成功率下限 $\pi_S^*$ <output id="acc-14-s-out">0.60</output></label>
        <input type="range" id="acc-14-s" min="0.45" max="0.75" step="0.01" value="0.60">
      </div>
      <div class="ctl" style="min-width:230px">
        <label for="acc-14-p">决策界值 $p_U$ <output id="acc-14-p-out">0.95</output></label>
        <input type="range" id="acc-14-p" min="0.80" max="0.99" step="0.01" value="0.95">
      </div>
    </div>
    <div id="fig-14-acc" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-14-acc"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>可接受</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>不可接受</span>
      <span class="item"><span class="swatch" style="background:var(--series-3);opacity:.12"></span>可接受区域</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var Chart = window.Phase12 && window.Phase12.Chart;
    var host = document.getElementById("fig-14-acc");
    if (!host || !Chart) return;
    var DOSES = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0];
    var MH = [.05, .06, .07, .09, .14, .22];
    var MS = [.78, .76, .74, .66, .52, .40];
    var CH = 40, CS = 60;
    var hIn = document.getElementById("acc-14-h");
    var sIn = document.getElementById("acc-14-s");
    var pIn = document.getElementById("acc-14-p");
    var hOut = document.getElementById("acc-14-h-out");
    var sOut = document.getElementById("acc-14-s-out");
    var pOut = document.getElementById("acc-14-p-out");
    var out = document.getElementById("ro-14-acc");

    function lgamma(x) {
      var c = [76.18009172947146, -86.50532032941677, 24.01409824083091,
               -1.231739572450155, .1208650973866179e-2, -.5395239384953e-5];
      var y = x, tmp = x + 5.5;
      tmp -= (x + .5) * Math.log(tmp);
      var ser = 1.000000000190015;
      for (var j = 0; j < 6; j++) ser += c[j] / ++y;
      return -tmp + Math.log(2.5066282746310005 * ser / x);
    }
    function betacf(a, b, x) {
      var MAXIT = 200, EPS = 3e-12, FPMIN = 1e-300;
      var qab = a + b, qap = a + 1, qam = a - 1;
      var c = 1, d = 1 - qab * x / qap;
      if (Math.abs(d) < FPMIN) d = FPMIN;
      d = 1 / d;
      var h = d;
      for (var m = 1; m <= MAXIT; m++) {
        var m2 = 2 * m;
        var aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
        c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
        d = 1 / d; h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
        c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
        d = 1 / d;
        var del = d * c; h *= del;
        if (Math.abs(del - 1) < EPS) break;
      }
      return h;
    }
    function ibeta(x, a, b) {
      if (x <= 0) return 0;
      if (x >= 1) return 1;
      var bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) +
                        a * Math.log(x) + b * Math.log(1 - x));
      if (x < (a + 1) / (a + b + 2)) return bt * betacf(a, b, x) / a;
      return 1 - bt * betacf(b, a, 1 - x) / b;
    }

    function draw() {
      var uh = +hIn.value, ls = +sIn.value, pu = +pIn.value;
      hOut.textContent = uh.toFixed(2);
      sOut.textContent = ls.toFixed(2);
      pOut.textContent = pu.toFixed(2);
      var pts = DOSES.map(function (d, i) {
        var aH = MH[i] * CH, bH = (1 - MH[i]) * CH;
        var aS = MS[i] * CS, bS = (1 - MS[i]) * CS;
        return { d: d, h: 1 - ibeta(uh, aH, bH), s: ibeta(ls, aS, bS) };
      });
      host.innerHTML = "";
      var chart = new Chart(host, {
        height: 380, xDomain: [0, 1], yDomain: [0, 1],
        xTickValues: [0, .25, .5, .75, 1], yTicks: 5,
        xLabel: "Pr(π_H > 上限 | 数据)", yLabel: "Pr(π_S < 下限 | 数据)",
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(2); },
        margin: { top: 22, right: 26, bottom: 48, left: 70 }
      }).setScales([0, 1], [0, 1]);
      chart.axes();
      chart.rect(0, 0, pu, pu, { color: "var(--series-3)", opacity: .12 });
      chart.vline(pu, { color: "var(--ink-2)", width: 1.2, dash: "5 4" });
      chart.hline(pu, { color: "var(--ink-2)", width: 1.2, dash: "5 4" });
      chart.text(chart.x(pu) + 6, chart.y(pu) + 18, "p_U", { anchor: "start", size: 10, color: "var(--ink-2)" });
      chart.text(chart.x(.52), chart.y(.17), "可接受区域", { anchor: "middle", size: 12, color: "var(--series-3)" });
      pts.forEach(function (q) {
        var ok = q.h <= pu && q.s <= pu;
        chart.dots([[q.h, q.s]], { color: ok ? "var(--series-3)" : "var(--series-5)", r: 5.5 });
        chart.text(chart.x(q.h) + 7, chart.y(q.s) - 8, q.d.toFixed(1),
          { anchor: "start", size: 10, color: ok ? "var(--series-3)" : "var(--series-5)" });
      });
      var okList = pts.filter(function (q) { return q.h <= pu && q.s <= pu; });
      var rows = pts.map(function (q) {
        var ok = q.h <= pu && q.s <= pu;
        return "$" + q.d.toFixed(1) + "$: " + q.h.toFixed(3) + " / " + q.s.toFixed(3) + (ok ? " ✓" : " ✗");
      }).join("；");
      out.innerHTML = "<strong>阈值：</strong>$\\bar\\pi_H^*=" + uh.toFixed(2) +
        "$，$\\pi_S^*=" + ls.toFixed(2) + "$，$p_U=" + pu.toFixed(2) +
        "$。可接受剂量：" + (okList.length ? okList.map(function (q) { return q.d.toFixed(1); }).join("、") : "无（应停止试验）") +
        "。<br>各剂量（PrH / PrS）：" + rows +
        "<br><span class='muted'>教学构造：每个剂量的后验取 Beta 分布，均值分别为 (0.05,0.06,0.07,0.09,0.14,0.22) 与 (0.78,0.76,0.74,0.66,0.52,0.40)，集中度 40 与 60。原书的 20 维后验不是这样得到的，本图只演示规则的方向与阈值敏感性。</span>";
    }
    [hIn, sIn, pIn].forEach(function (z) { z.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点。** 每个点代表一个剂量在当前后验下的两个越界概率。可接受区域是左下角（两个概率都不超过 $p_U$）。把 $p_U$ 从 .95 降到 .90，右上方接近边界的剂量会先被剔除；把 $\bar\pi_H^*$ 从 .10 升到 .15，横轴概率整体左移；把 $\pi_S^*$ 从 .60 升到 .70，纵轴概率整体上升。这说明可接受集不是「固定名单」，而是**随临床阈值与后验不确定性变化**的。

### 14.4.5 试验实施

原书的实施细节：

- 最大样本量 $N=60$；
- 队列规模 $2$；
- 首个队列按 $1.0$ mg/kg 治疗；
- 递增时不得跳过尚未尝试的剂量；
- 每个后续队列在可接受集内选择后验平均效用最大的剂量；
- 若可接受集为空，提前停止，不选剂量；
- 最终根据全部数据选 $x^{\rm opt}_{Acc}(\mathcal D_n)$。

**为什么首个队列是 1.0，而不是 0.5？** 原书没有解释。教学补充：$0.5$ mg/kg 可能镇静不足，导致插管失败或患儿不适；$1.0$ 是临床常用的起始剂量，风险与获益都较温和。设计仍允许从 $1.0$ 向下回到 $0.5$（如果数据支持），「不跳级」只限制向上递增时跳过未试剂量。

**队列规模 2 的含义。** 每两位患者构成一个队列，共同接受同一剂量；这比队列规模 1 更快积累数据，也比队列规模 3 更灵活。原书没有对队列规模做敏感性分析（与第 13 章不同），因此不能声称「队列 2 一定最优」。
---

## 14.5 模拟研究

### 14.5.1 模拟设置与 4-Stage 对照

原书用最大样本量 $60$、队列规模 $2$、可接受性界值 $p_{U,H}=p_{U,S}=.95$ 模拟试验；若使用适应性随机化（AR），另取 $p_L=.05$。

除 $U^{\rm opt}(Acc)$ 与 $U^{\rm opt}$ 外，还纳入一个**非模型基的 4 阶段设计**作为对照：

1. **阶段 1**：把 $24$ 位患者随机分配到 6 个剂量，每剂量 $4$ 位；选出经验平均效用 $\bar U(x)$ 最高的 4 个剂量进入阶段 2。
2. **阶段 2**：把 $16$ 位患者随机分配到选出的 4 个剂量，每剂量 $4$ 位；从全部 6 个剂量中选出经验平均效用最高的 3 个进入阶段 3。
3. **阶段 3**：把 $12$ 位患者随机分配到新选出的 3 个剂量，每剂量 $4$ 位；从全部 6 个剂量中选出经验平均效用最高的 2 个进入阶段 4。
4. **阶段 4**：把 $8$ 位患者随机分配到剩余的 2 个剂量，每剂量 $4$ 位；从全部 6 个剂量中选出经验平均效用最高的剂量。

总样本量 $24+16+12+8=60$，与模型基设计相同。这个设计的性质：

- 固定样本量 60，没有提前停止规则；
- 每个剂量至少评估 4 位患者；
- 最终选出的剂量拥有至多 16 位患者的信息（阶段 1 的 4 位 + 阶段 2 的 4 位 + 阶段 3 的 4 位 + 阶段 4 的 4 位）；
- 它会期中保留效用高的剂量，但**没有**基于 HEM 或 Success 率剔除剂量的规则。

**为什么选它做对照？** 因为它代表「不做模型、只按经验效用分阶段筛选」的常见做法。原书要说明：即使这种设计在部分情景下选中率不低，它也没有安全门控，因而不符合新生儿试验的伦理要求。

### 14.5.2 Figure 14.3：四个情景下的选中与子样本比例

Figure 14.3 用四个面板（Scenario 2、4、6、7）展示每个剂量的：

- 真实效用（浅灰高柱）；
- 选中比例（黑柱）；
- 接受治疗的患者比例（白柱）。

原图没有数值表，柱高只能目测（±1–2 个百分点）。教程图 14-F 按目测值重画，并在读数中标注精度。

**原图的关键观察：**

- Scenario 2：$0.5$ 与 $1.0$ 的真实效用最高，选中比例也集中在 $0.5$（约 52%）与 $1.0$（约 47%）；患者主要分配到这两个剂量（约 41% 与 58%）。
- Scenario 4：$1.5$ 的真实效用最高（约 92），选中比例 51%，患者比例 33%；$1.0$ 的选中比例 43%、患者比例 57%，反映「初期在 $1.0$ 积累数据、后期转向 $1.5$」。
- Scenario 6：$2.5$ 的真实效用最高（约 94），选中比例 45%，患者比例 21%；$2.0$ 的选中比例也是 45%，患者比例 40%，说明两个剂量难以区分。
- Scenario 7：$3.0$ 的真实效用最高（约 92），选中比例 40%，患者比例 20%；$2.5$ 的选中比例 45%、患者比例 39%，$2.5$ 与 $3.0$ 的效用只差 1 分，选中比例的自然波动使 $2.5$ 略高。

这些观察与 Table 14.3 的 $R_{\rm select}$ 一致：Scenario 2 的 $R_{\rm select}=93$，Scenario 4 为 $95$，Scenario 6 为 $89$，Scenario 7 为 $88$。选中比例分散在相邻剂量上，是「真实效用接近时难以完全区分」的正常表现，不是设计失败。

### 交互演示：教程图 14-F　四情景的分剂量选中与患者比例

```html
<div class="viz" data-viz id="viz-14-fig3">
  <div class="viz-head">
    <p class="viz-title">教程图 14-F（重画 Figure 14.3）　$U^{\rm opt}(Acc)$ 的分剂量选中与患者比例</p>
    <p class="viz-sub">每个情景 6 个剂量，每剂量三根柱：真实效用（浅灰）、选中比例（深色）、患者比例（空心）。选择情景看读数。数值按原图目测（±1–2 个百分点），不是模拟输出。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:100%">
        <label>情景</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap" id="fig3-14-btns">
          <button class="btn" data-c="0">Scenario 2</button>
          <button class="btn on" data-c="1">Scenario 4</button>
          <button class="btn" data-c="2">Scenario 6</button>
          <button class="btn" data-c="3">Scenario 7</button>
        </div>
      </div>
    </div>
    <div id="fig-14-fig3" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-14-fig3"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-4);opacity:.35"></span>真实效用</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>选中比例 %</span>
      <span class="item"><span class="swatch" style="background:var(--series-2);opacity:.75"></span>患者比例 %</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var Chart = window.Phase12 && window.Phase12.Chart;
    var host = document.getElementById("fig-14-fig3");
    if (!host || !Chart) return;
    var DOSES = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0];
    var SC = [
      { name: "Scenario 2", util: [95, 92, 82, 77, 74, 68], sel: [52, 47, 1, 0, 0, 0], pat: [41, 58, 1, 0, 0, 0] },
      { name: "Scenario 4", util: [88, 90, 92, 91, 82, 76], sel: [2, 43, 51, 2, 0, 0], pat: [8, 57, 33, 2, 0, 0] },
      { name: "Scenario 6", util: [84, 87, 89, 90, 94, 89], sel: [0, 0, 2, 45, 45, 1], pat: [7, 10, 18, 40, 21, 4] },
      { name: "Scenario 7", util: [88, 84, 83, 89, 91, 92], sel: [0, 0, 3, 2, 45, 40], pat: [8, 9, 9, 15, 39, 20] }
    ];
    var out = document.getElementById("ro-14-fig3");
    var btns = document.getElementById("fig3-14-btns");
    var sel = 1;
    function draw() {
      var sc = SC[sel];
      host.innerHTML = "";
      var chart = new Chart(host, {
        height: 350, xDomain: [0.3, 6.7], yDomain: [0, 100],
        xTickValues: [1, 2, 3, 4, 5, 6], yTicks: 5,
        xLabel: "剂量 (mg/kg)", yLabel: "% / 效用",
        xFormat: function (v) { return DOSES[v - 1].toFixed(1); },
        yFormat: function (v) { return v.toFixed(0); },
        margin: { top: 24, right: 20, bottom: 46, left: 56 }
      }).setScales([0.3, 6.7], [0, 100]);
      chart.axes();
      for (var i = 0; i < 6; i++) {
        var x0 = i + 1;
        chart.rect(x0 - .40, 0, .24, sc.util[i], { color: "var(--series-4)", opacity: .35 });
        chart.rect(x0 - .11, 0, .22, sc.sel[i], { color: "var(--series-1)", opacity: .95 });
        chart.rect(x0 + .17, 0, .22, sc.pat[i], { color: "var(--series-2)", opacity: .75 });
        chart.text(chart.x(x0 - .36), chart.y(sc.util[i]) - 5, String(sc.util[i]),
          { anchor: "middle", size: 7, color: "var(--ink-2)" });
        if (sc.sel[i] >= 3) chart.text(chart.x(x0), chart.y(sc.sel[i]) - 5, String(sc.sel[i]),
          { anchor: "middle", size: 7.5, color: "var(--series-1)" });
        if (sc.pat[i] >= 3) chart.text(chart.x(x0 + .28), chart.y(sc.pat[i]) - 5, String(sc.pat[i]),
          { anchor: "middle", size: 7.5, color: "var(--series-2)" });
      }
      var imax = 0;
      for (var k = 1; k < 6; k++) if (sc.util[k] > sc.util[imax]) imax = k;
      var isel = 0;
      for (var j = 1; j < 6; j++) if (sc.sel[j] > sc.sel[isel]) isel = j;
      var ipat = 0;
      for (var m = 1; m < 6; m++) if (sc.pat[m] > sc.pat[ipat]) ipat = m;
      out.innerHTML = "<strong>" + sc.name + "：</strong>真实效用最高的是 $" + DOSES[imax].toFixed(1) +
        "$ mg/kg（约 " + sc.util[imax] + "）；选中比例最高的是 $" + DOSES[isel].toFixed(1) +
        "$（" + sc.sel[isel] + "%）；患者比例最高的是 $" + DOSES[ipat].toFixed(1) +
        "$（" + sc.pat[ipat] + "%）。选中比例合计 " +
        sc.sel.reduce(function (s, z) { return s + z; }, 0) + "%，患者比例合计 " +
        sc.pat.reduce(function (s, z) { return s + z; }, 0) + "%。" +
        "<br><span class='muted'>柱子按原图目测（±1–2 个百分点）；原书没有分剂量数值表。合计略高于 100% 是目测取整误差，不影响排序。</span>";
    }
    Array.prototype.forEach.call(btns.querySelectorAll("[data-c]"), function (b) {
      b.addEventListener("click", function () {
        sel = +b.getAttribute("data-c");
        Array.prototype.forEach.call(btns.querySelectorAll("[data-c]"), function (x) {
          x.classList.toggle("on", x === b);
        });
        draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点。** 三个柱子回答三个不同问题：

- 「真实效用」是情景设定的真值，与设计无关；
- 「选中比例」说明设计能否把真实效用最高的剂量识别出来；
- 「患者比例」说明试验期间患者是否被分配到较好的剂量。

三者一起看才能评价设计：如果选中比例高但患者比例集中在低剂量，说明设计「选对了但治得不好」；如果患者比例集中在高剂量但选中比例低，说明设计「探索充分但最终识别失败」。

### 14.5.3 Table 14.3：三种设计 × 七个情景

Table 14.3 是本章最完整的数值表。原书说明：

- Scenario 1 对应elicited prior probabilities（专家先验）；
- 所有情景都不是模型基的（即真值不是用本节模型生成的）；
- 所有情景假定较大剂量会把 $A$ 的分布向 $-10$ 移动；
- $\pi_E(x)$ 随 $x$ 递减、$\pi_H(x)$ 随 $x$ 递增，与先验方向一致；
- $U^{\rm opt}$ 与 4-Stage 没有提前停止规则，因此总是治疗 60 位患者。

**表 14.3 全表（照录原书）**

| Design | | Scenario 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| $U^{\rm opt}(Acc)$ Model Based | $R_{\rm select}$ | 95 | 93 | 99 | 95 | 93 | 89 | 88 |
| | $R_{\rm treat}$ | 96 | 92 | 98 | 92 | 79 | 69 | 64 |
| | % None | 4 | 0 | 1 | 2 | 4 | 7 | 10 |
| | # Pats | 58.9 | 59.8 | 59.8 | 59.4 | 59.0 | 58.1 | 56.9 |
| | # HEM | 4.2 | 2.6 | 2.4 | 2.9 | 2.3 | 2.6 | 2.9 |
| | # Succ | 36.4 | 40.6 | 39.3 | 35.1 | 32.2 | 28.7 | 25.5 |
| $U^{\rm opt}$ Model Based | $R_{\rm select}$ | 96 | 93 | 99 | 90 | 73 | 49 | 30 |
| | $R_{\rm treat}$ | 96 | 92 | 98 | 90 | 64 | 46 | 21 |
| | % None | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| | # Pats | 60.0 | 60.0 | 60.0 | 60.0 | 60.0 | 60.0 | 60.0 |
| | # HEM | 4.1 | 2.7 | 2.4 | 2.8 | 2.2 | 2.3 | 2.1 |
| | # Succ | 36.7 | 40.8 | 39.6 | 33.0 | 25.7 | 20.2 | 9.2 |
| 4-Stage Non Model Based | $R_{\rm select}$ | 97 | 97 | 92 | 93 | 89 | 82 | 84 |
| | $R_{\rm treat}$ | 83 | 65 | 73 | 76 | 66 | 63 | 59 |
| | % None | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| | # Pats | 60.0 | 60.0 | 60.0 | 60.0 | 60.0 | 60.0 | 60.0 |
| | # HEM | 8.8 | 8.9 | 3.2 | 5.0 | 2.7 | 2.9 | 2.7 |
| | # Succ | 34.5 | 35.4 | 33.3 | 31.9 | 29.8 | 28.4 | 23.1 |

**读表的五个要点：**

1. **$U^{\rm opt}(Acc)$ 的 $R_{\rm select}$ 在 88–99 之间**，七个情景都稳定；$R_{\rm treat}$ 在 64–98 之间，后段情景下降但仍远高于 $U^{\rm opt}$。
2. **$U^{\rm opt}$ 在情景 5–7 崩溃**：$R_{\rm select}$ 从 73 掉到 30，$R_{\rm treat}$ 从 64 掉到 21。原因是没有可接受性规则，设计会为了「效用最高」而持续选择实际不安全的高剂量。
3. **4-Stage 在情景 1–2 的 $R_{\rm select}$ 略高**（97 对 95、97 对 93），但代价是 HEM 事件多得多（8.8 对 4.2、8.9 对 2.6）。这是「选中率高但安全性差」的典型 trade-off。
4. **4-Stage 的 $R_{\rm treat}$ 在所有情景都不高**（59–83），因为它固定每剂量 4 位患者，探索期把大量患者分配到低效用剂量。
5. **$U^{\rm opt}(Acc)$ 的 % None 在情景 6–7 达到 7% 与 10%**：有相当比例的重演在可接受集为空时提前停止，这正是安全规则应该做的事。

**$R_{\rm select}$ 与 $R_{\rm treat}$ 的定义**（原书第 6 章给出，本章沿用）：

$$
R_{\rm select}=100\times\frac{u^{\rm true}(\rho_{\rm select})-u_{\min}}
{u_{\max}-u_{\min}},
$$

$$
R_{\rm treat}=100\times\frac{\frac{1}{N}\sum_{i=1}^{N}u^{\rm true}(\rho[i])-u_{\min}}
{u_{\max}-u_{\min}},
$$

其中 $\rho_{\rm select}$ 是最终选中的方案，$\rho[i]$ 是第 $i$ 位患者接受的方案，$u_{\min}$ 与 $u_{\max}$ 是该情景下所有方案真实平均效用的最小与最大值。两者都是 $[0,100]$ 的归一化量，越大越好；100 表示总是选中/治疗真实最优方案。

**注意：$R_{\rm select}$ 与 $R_{\rm treat}$ 的含义不同。** $R_{\rm select}$ 衡量「最终选择对不对」，$R_{\rm treat}$ 衡量「试验期间患者治得好不好」。一个设计可以选得准但治得差（例如把大量患者分配到低剂量探索），也可以治得好但选不准。Table 14.3 的 $U^{\rm opt}(Acc)$ 在前段两者都高，在后段 $R_{\rm treat}$ 下降更多，说明「安全约束使探索更保守」。

**R 脚本已核对的内容（第 6 节）：**

- 三种设计的七列全部转录，逐列输出；
- Scenario-wise 差值：$U^{\rm opt}(Acc)-U^{\rm opt}$ 的 $R_{\rm select}$ 差在情景 1–4 为 $-1$ 到 $+5$，情景 5–7 为 $+20$ 到 $+58$；$R_{\rm treat}$ 差在情景 5–7 为 $+15$ 到 $+43$；
- 4-Stage 相对 $U^{\rm opt}(Acc)$ 的 HEM 差：情景 1 为 $+4.6$，情景 2 为 $+6.3$，其余情景为 $+0.8$ 到 $+2.1$（情景 7 为 $-0.2$，是唯一例外）；
- 七情景平均：$U^{\rm opt}(Acc)$ 的 $R_{\rm select}=93.1$、$R_{\rm treat}=84.3$；$U^{\rm opt}$ 为 $75.7$ / $72.4$；4-Stage 为 $90.6$ / $69.3$。

**这些数字是转录与算术核对，不是重新模拟。** R 脚本没有跑 MCMC，也没有生成患者数据。

### 14.5.4 额外情景：全不安全或全无效

原书在 Thall et al. (2014b, Table 4) 中还模拟了两类额外情景：

1. **所有剂量的真 $\pi_H(x)\ge.29$**，远高于上限 $0.10$，即没有安全剂量；
2. **所有剂量都安全，但真 $\pi_S(x)\le.41$**，远低于最低成功率 $0.60$。

在这两类情景中，$U^{\rm opt}(Acc)$ 有**不低于 .93 的概率**提前停止且不选任何剂量。4-Stage 设计则总是治疗 60 位患者，不会提前停止。

**为什么这条很重要？** 它说明设计的价值不只在「选对剂量」，还在「正确地不选剂量」。当所有剂量都不安全或都无效时，最伦理的行为是停止试验，而不是硬选一个「相对最好」的剂量。$U^{\rm opt}(Acc)$ 的停止概率 $\ge.93$ 是它相对 $U^{\rm opt}$ 与 4-Stage 的关键优势。

**注意：原书没有给出这两类情景的完整数值表，只报告「$\ge.93$」。** 本讲不补造具体数字，只说下界。

### 14.5.5 敏感性分析：四套效用

原书用 Table 14.1 的四套效用分别**驱动试验**（不是只用于评价），再看 $R_{\rm select}$ 与 $R_{\rm treat}$。结果在 Figure 14.4 与 Figure 14.5。原图没有数值表，教程图 14-H 与 14-I 按目测值重画。

**Figure 14.4（$R_{\rm select}$）的原图观察：**

- Consensus 列（深灰）与 Table 14.3 完全一致：95、93、99、95、93、89、88。
- Alt 1（更重视 GSS）在情景 1–6 与 Consensus 接近，情景 7 略低（约 86）。
- Alt 2（更重视 EXT）在情景 1、4 略低（约 88、89），情景 5 略高（约 95）。
- Alt 3（更重视 HEM）在情景 4 略高（约 97），情景 7 略低（约 84）。
- 所有备选的 $R_{\rm select}$ 都在 84–99 之间，设计对效用选择稳健。

**Figure 14.5（$R_{\rm treat}$）的原图观察：**

- Consensus 与 Table 14.3 一致：96、92、98、92、79、69、64。
- Alt 1 在情景 1、4、7 明显更低（约 87、78、55），因为它更重视 GSS，可能让设计在「GSS 高但 EXT 慢」的剂量上停留更久。
- Alt 2（更重视 EXT）在情景 3、4、5 更高（约 100、94、85），因为它奖励快速拔管。
- Alt 3（更重视 HEM）在情景 4 最高（约 97），因为 HEM 权重大使设计避开高 HEM 剂量。
- 备选的 $R_{\rm treat}$ 在 55–100 之间，波动比 $R_{\rm select}$ 大；原书仍称「设计对效用稳健」，但 $R_{\rm treat}$ 的差异说明**效用选择会影响患者分配**，不只是最终选择。

**R 脚本第 7 节的核对：** Consensus 列与 Table 14.3 完全相等（`TRUE`）；各情景四套效用的 $R_{\rm select}$ 极差为 1–8，$R_{\rm treat}$ 极差为 3–19。这些数字来自目测柱高，不是原书数值表。

**教学补充：为什么 $R_{\rm treat}$ 对效用更敏感？** $R_{\rm treat}$ 是**每位患者**接受剂量的真实效用平均值，而效用函数直接决定「哪个剂量被认为更好」，所以换效用会改变序贯分配路径。$R_{\rm select}$ 只看最终选中哪一个，最终选择往往由数据中最强的信号决定，受效用尺度影响较小。原书说「稳健」是指「$R_{\rm select}$ 不太变」，不是「所有指标都不变」。

### 14.5.6 自适应随机化（AR）与结论

原书还研究了在 $U^{\rm opt}(Acc)$ 中加入适应性随机化（AR）的版本，目的是避免「卡在次优剂量」。结论是：

- 加入 AR 对设计行为**只有微小影响**；
- $U^{\rm opt}(Acc)$（无 AR）**略优**；
- 原因可能是两条极严格的剂量可接受性标准（$\bar\pi_H^*=.10$、$\pi_S^*=.60$）已经把剂量集压缩得很小，AR 没有多少可分配的空间。

原书同时指出：在结构类似但阈值不那么严苛的情境中（两个疗效 + 一个毒性，但 $\pi_H$ 上限高于 .10、$\pi_S$ 下限低于 .60），AR 可能更可取。这是**条件性建议**，不是「AR 一定没用」。

**本章的最终结论（原书立场）：**

1. 用效用把三维结局压成一个标量，是伦理上可取的**技术手段**，不是「把复杂问题简化掉」；
2. 纯贪心的效用最大化（$U^{\rm opt}$）会产生伦理上不可接受的设计，因为它会为效用而选不安全剂量；
3. 加入剂量可接受性规则（$U^{\rm opt}(Acc)$）可以解决这个问题；
4. 在新生儿这类高风险人群，严苛的安全/成功率阈值是必要的，即使它会降低 $R_{\rm treat}$。

### 交互演示：教程图 14-H　效用的敏感性（$R_{\rm select}$）

```html
<div class="viz" data-viz id="viz-14-sens-sel">
  <div class="viz-head">
    <p class="viz-title">教程图 14-H（重画 Figure 14.4）　$R_{\rm select}$ 对四套效用的敏感性</p>
    <p class="viz-sub">七个情景 × 四套效用。Consensus 列与 Table 14.3 一致；其余三列按原图目测（±1–2）。切换情景看四套效用的高低。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:100%">
        <label>情景</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap" id="sens-sel-14-btns"></div>
      </div>
    </div>
    <div id="fig-14-sens-sel" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-14-sens-sel"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--ink-2)"></span>Consensus</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Alt 1: GSS</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Alt 2: EXT</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>Alt 3: HEM</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var Chart = window.Phase12 && window.Phase12.Chart;
    var host = document.getElementById("fig-14-sens-sel");
    if (!host || !Chart) return;
    var ROWS = [
      { name: "Consensus", vals: [95, 93, 99, 95, 93, 89, 88], col: "var(--ink-2)", op: 1 },
      { name: "Alt 1: GSS", vals: [96, 89, 97, 94, 92, 90, 86], col: "var(--series-1)", op: .9 },
      { name: "Alt 2: EXT", vals: [88, 94, 99, 89, 95, 89, 90], col: "var(--series-2)", op: .9 },
      { name: "Alt 3: HEM", vals: [93, 94, 99, 97, 93, 90, 84], col: "var(--series-4)", op: .55 }
    ];
    var out = document.getElementById("ro-14-sens-sel");
    var btns = document.getElementById("sens-sel-14-btns");
    var sel = 0;
    function draw() {
      host.innerHTML = "";
      var chart = new Chart(host, {
        height: 330, xDomain: [0.5, 7.5], yDomain: [0, 100],
        xTickValues: [1, 2, 3, 4, 5, 6, 7], yTicks: 5,
        xLabel: "情景", yLabel: "R_select",
        xFormat: function (v) { return "S" + v; },
        yFormat: function (v) { return v.toFixed(0); },
        margin: { top: 24, right: 22, bottom: 44, left: 56 }
      }).setScales([0.5, 7.5], [0, 100]);
      chart.axes();
      ROWS.forEach(function (r, k) {
        for (var i = 0; i < 7; i++) {
          var x0 = i + 1 - .36 + k * .18;
          chart.rect(x0, 0, .16, r.vals[i], { color: r.col, opacity: r.op });
        }
      });
      var col = ROWS.map(function (r) { return r.vals[sel]; });
      var imax = 0, imin = 0;
      for (var i = 1; i < 4; i++) {
        if (col[i] > col[imax]) imax = i;
        if (col[i] < col[imin]) imin = i;
      }
      out.innerHTML = "<strong>Scenario " + (sel + 1) + "：</strong>四套效用的 $R_{\\rm select}$ 为 " +
        col.join(" / ") + "；最高 " + col[imax] + "（" + ROWS[imax].name + "），最低 " +
        col[imin] + "（" + ROWS[imin].name + "），极差 " + (col[imax] - col[imin]) + "。" +
        "<br><span class='muted'>Consensus 列照录 Table 14.3；其余三列按 Figure 14.4 目测（±1–2）。原书没有四套效用的数值表。</span>";
    }
    for (var s = 0; s < 7; s++) {
      (function (s) {
        var b = document.createElement("button");
        b.className = "btn" + (s === sel ? " on" : "");
        b.setAttribute("data-s", s);
        b.textContent = "S" + (s + 1);
        b.addEventListener("click", function () {
          sel = s;
          Array.prototype.forEach.call(btns.querySelectorAll(".btn"), function (x) {
            x.classList.toggle("on", +x.getAttribute("data-s") === s);
          });
          draw();
        });
        btns.appendChild(b);
      })(s);
    }
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点。** 七组柱的高度差很小（多数在 3–8 分以内），说明「换效用不太改变最终选中率」。Scenario 4 与 Scenario 7 的极差稍大，因为这两个情景中相邻剂量的真实效用接近，效用尺度的小变化可能改变最终选择。

### 交互演示：教程图 14-I　效用的敏感性（$R_{\rm treat}$）

```html
<div class="viz" data-viz id="viz-14-sens-treat">
  <div class="viz-head">
    <p class="viz-title">教程图 14-I（重画 Figure 14.5）　$R_{\rm treat}$ 对四套效用的敏感性</p>
    <p class="viz-sub">七个情景 × 四套效用。Consensus 列与 Table 14.3 一致；其余三列按原图目测（±1–2）。与图 14-H 相比，这里的差异更大。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:100%">
        <label>情景</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap" id="sens-treat-14-btns"></div>
      </div>
    </div>
    <div id="fig-14-sens-treat" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-14-sens-treat"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--ink-2)"></span>Consensus</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Alt 1: GSS</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Alt 2: EXT</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>Alt 3: HEM</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var Chart = window.Phase12 && window.Phase12.Chart;
    var host = document.getElementById("fig-14-sens-treat");
    if (!host || !Chart) return;
    var ROWS = [
      { name: "Consensus", vals: [96, 92, 98, 92, 79, 69, 64], col: "var(--ink-2)", op: 1 },
      { name: "Alt 1: GSS", vals: [87, 89, 92, 78, 75, 68, 55], col: "var(--series-1)", op: .9 },
      { name: "Alt 2: EXT", vals: [96, 91, 100, 94, 85, 72, 72], col: "var(--series-2)", op: .9 },
      { name: "Alt 3: HEM", vals: [93, 92, 99, 97, 80, 73, 67], col: "var(--series-4)", op: .55 }
    ];
    var out = document.getElementById("ro-14-sens-treat");
    var btns = document.getElementById("sens-treat-14-btns");
    var sel = 0;
    function draw() {
      host.innerHTML = "";
      var chart = new Chart(host, {
        height: 350, xDomain: [0.5, 7.5], yDomain: [0, 100],
        xTickValues: [1, 2, 3, 4, 5, 6, 7], yTicks: 5,
        xLabel: "情景", yLabel: "R_treat",
        xFormat: function (v) { return "S" + v; },
        yFormat: function (v) { return v.toFixed(0); },
        margin: { top: 24, right: 22, bottom: 44, left: 56 }
      }).setScales([0.5, 7.5], [0, 100]);
      chart.axes();
      ROWS.forEach(function (r, k) {
        for (var i = 0; i < 7; i++) {
          var x0 = i + 1 - .36 + k * .18;
          chart.rect(x0, 0, .16, r.vals[i], { color: r.col, opacity: r.op });
        }
      });
      var col = ROWS.map(function (r) { return r.vals[sel]; });
      var imax = 0, imin = 0;
      for (var i = 1; i < 4; i++) {
        if (col[i] > col[imax]) imax = i;
        if (col[i] < col[imin]) imin = i;
      }
      out.innerHTML = "<strong>Scenario " + (sel + 1) + "：</strong>四套效用的 $R_{\\rm treat}$ 为 " +
        col.join(" / ") + "；最高 " + col[imax] + "（" + ROWS[imax].name + "），最低 " +
        col[imin] + "（" + ROWS[imin].name + "），极差 " + (col[imax] - col[imin]) + "。" +
        "<br><span class='muted'>Consensus 列照录 Table 14.3；其余三列按 Figure 14.5 目测（±1–2）。原书没有四套效用的数值表。</span>";
    }
    for (var s = 0; s < 7; s++) {
      (function (s) {
        var b = document.createElement("button");
        b.className = "btn" + (s === sel ? " on" : "");
        b.setAttribute("data-s", s);
        b.textContent = "S" + (s + 1);
        b.addEventListener("click", function () {
          sel = s;
          Array.prototype.forEach.call(btns.querySelectorAll(".btn"), function (x) {
            x.classList.toggle("on", +x.getAttribute("data-s") === s);
          });
          draw();
        });
        btns.appendChild(b);
      })(s);
    }
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点。** 与图 14-H 对比，$R_{\rm treat}$ 的组间差异明显更大：Alt 1（更重视 GSS）在情景 1、4、7 低 5–9 分，Alt 2（更重视 EXT）在情景 3、5 高 2–6 分。这说明**效用选择会影响患者在试验期间接受什么剂量**，而不仅仅是最终标签。原书的「稳健」结论应理解为：$R_{\rm select}$ 不太受效用影响，设计仍能识别高剂量；$R_{\rm treat}$ 的波动是可接受的成本。
---

## 14.6 案例：一位「构造」患者的似然

原书没有公开受试者级数据，所以这里不能走「真实患者」的案例。我们构造一位患者，用来把 14.2 节的模型链走一遍：**这不是原书数据，也不是试验中的真实观测**。

**设定（教学构造）：**

- 观察到的镇静评分 $A=-5$，因此 $Y_G=1$（落在 GSS 内）；
- 30 分钟内拔管，$Y_E=1$；
- 未发生 HEM，$Y_H=0$；
- 教学参数：$\alpha=(.10,.20,.40,.80,1.60,3.20)$，$\gamma=(.25,2,.50)$；
- 教学参数：$\theta_E=(-1.5,-.8,-.4,-.5,1.0)$，$\theta_H=(-2.0,1.2,.5,.8,1.0)$，$\phi=.30$。

对剂量 $d=0.5,1.5,3.0$，我们要算这位患者的似然贡献：

$$
L_i=\pi_A(A=-5\mid x,\theta_A)\,
\pi_{E,H}(Y_E=1,Y_H=0\mid x,A=-5,\theta_{E,H}).
$$

**第一步：$\pi_A(A=-5)$。** 由 Beta 回归，剂量越高，$\mu_x$ 越小，$A$ 的分布越向负值移动，所以「$A=-5$」的概率随剂量上升：

| 剂量 | $\pi_A(A=-5)$ |
|---:|---:|
| 0.5 | 0.002759 |
| 1.5 | 0.022668 |
| 3.0 | 0.060302 |

**第二步：条件边际。** $A=-5$ 时 $Z(A)=0$，$Y_G=1$ 时 $(1-Y_G)=0$，所以

$$
\eta_E=\theta_{E,0}+\theta_{E,1}x^{\theta_{E,4}},
\qquad
\eta_H=\theta_{H,0}+\theta_{H,1}x^{\theta_{H,4}}.
$$

| 剂量 | $\pi_E$ | $\pi_H$ |
|---:|---:|---:|
| 0.5 | 0.1508 | 0.1601 |
| 1.5 | 0.1010 | 0.2746 |
| 3.0 | 0.0536 | 0.5143 |

**第三步：FGM 联合概率。** 对 $y_E=1,y_H=0$：

$$
\pi_{E,H}(1,0)=\pi_E(1-\pi_H)-\phi\,\pi_E(1-\pi_E)\pi_H(1-\pi_H).
$$

| 剂量 | $\pi_{E,H}(1,0)$ |
|---:|---:|
| 0.5 | 0.121459 |
| 1.5 | 0.067867 |
| 3.0 | 0.022226 |

**第四步：乘起来。**

| 剂量 | $\pi_A(A=-5)$ | $\pi_{E,H}(1,0)$ | 似然 |
|---:|---:|---:|---:|
| 0.5 | 0.002759 | 0.121459 | 0.000335 |
| 1.5 | 0.022668 | 0.067867 | 0.001538 |
| 3.0 | 0.060302 | 0.022226 | 0.001340 |

**读法：**

- 从 $0.5$ 到 $1.5$，$\pi_A(A=-5)$ 增加约 8 倍，$\pi_{E,H}(1,0)$ 下降约 44%，净似然上升约 4.6 倍。
- 从 $1.5$ 到 $3.0$，$\pi_A(A=-5)$ 再增加约 2.7 倍，但 $\pi_{E,H}(1,0)$ 下降约 67%，净似然反而略降。
- 这说明「更容易达到 GSS」不是唯一目标；高剂量带来的 HEM 概率上升会抵消镇静收益。
- 这位患者的似然在 $1.5$ 处最大，但**这不等于最优剂量是 1.5**：似然只描述「这位患者的数据在哪个剂量下更可能出现」，决策还要乘先验、汇总所有患者、并经过可接受性规则。

**为什么这只是一个「似然练习」？** 真正的后验是

$$
p(\theta\mid\mathcal D_n)\propto p(\theta)\prod_{i=1}^{n}L_i(\theta),
$$

需要 20 维先验、全部患者的 $A/Y_E/Y_H$、MCMC 或 Laplace 近似。本讲没有原书数据，也没有跑 MCMC，所以不能从这一个数字跳到「最优剂量」。这个案例只用于验证：模型链的每个环节都能手算，且方向符合临床直觉。

---

## 14.7 R 复算

`code/chapter-14.R`（base R，R 4.6.0，291 行 / 12,089 字符）做九件事：

1. 转录 Table 14.1 的四套效用，检查最小值 0、最大值 100、三条单调性约束；
2. 转录 Table 14.2 的 16 个概率与加权效用，核对 $\pi_G$、$\pi_H$ 与 $\bar U^{\rm true}$；
3. 用教学 $\alpha,\gamma$ 计算 Beta 潜变量的 $\mu_x,\psi_x$、$A$ 的 21 个概率与 $\pi_G$，并核对式 (14.9) 的两种算法；
4. 用固定边际与 $\phi=\pm.6,0$ 计算 FGM 四格表，核对和与边际；
5. 用教学 Beta 后验核对可接受性规则的算术，并展示把 HEM 上限从 .10 改到 .15 的效果；
6. 转录 Table 14.3 的三种设计 × 七个情景，计算逐情景差值、七情景平均与 4-Stage 的 HEM 超额；
7. 转录 Figure 14.4–14.5 的目测值，核对 Consensus 列与 Table 14.3 完全一致，并计算四套效用的极差；
8. 转录 Figure 14.3 的分剂量目测值，核对选中比例/患者比例合计与真实效用最大剂量；
9. 用教学参数计算 14.6 节那位构造患者在三个剂量下的似然。

脚本**没有**做：MCMC、后验平均效用、自适应试验模拟、先验伪抽样、ESS 重算、4-Stage 的逐患者模拟。Table 14.1–14.3 是转录；Figure 14.3–14.5 是目测；Beta/FGM/可接受性/单患者似然用的是教学参数，不是原书未报告的真值。

实际输出（原样贴入）：

```
R version: R version 4.6.0 (2026-04-24) 

=== R1  Table 14.1: four utility functions ===
          GSSyes_EXTyes_HEMyes GSSyes_EXTno_HEMyes GSSno_EXTyes_HEMyes
Consensus                   60                  20                  40
Alt1_GSS                    80                  60                  20
Alt2_EXT                    80                  10                  70
Alt3_HEM                    30                  10                  20
          GSSno_EXTno_HEMyes GSSyes_EXTyes_HEMno GSSyes_EXTno_HEMno
Consensus                  0                 100                 80
Alt1_GSS                   0                 100                 90
Alt2_EXT                   0                 100                 40
Alt3_HEM                   0                 100                 90
          GSSno_EXTyes_HEMno GSSno_EXTno_HEMno
Consensus                 90                70
Alt1_GSS                  45                35
Alt2_EXT                  95                35
Alt3_HEM                  95                85

Minimum and maximum assigned utility:
     Consensus Alt1_GSS Alt2_EXT Alt3_HEM
[1,]         0        0        0        0
[2,]       100      100      100      100

Monotonicity checks (all should be TRUE):
Consensus  GSS TRUE  EXT TRUE  HEM TRUE
Alt1_GSS   GSS TRUE  EXT TRUE  HEM TRUE
Alt2_EXT   GSS TRUE  EXT TRUE  HEM TRUE
Alt3_HEM   GSS TRUE  EXT TRUE  HEM TRUE

Utility differences from the consensus, by cell:
         GSSyes_EXTyes_HEMyes GSSyes_EXTno_HEMyes GSSno_EXTyes_HEMyes
Alt1_GSS                   20                  40                 -20
Alt2_EXT                   20                 -10                  30
Alt3_HEM                  -30                 -10                 -20
         GSSno_EXTno_HEMyes GSSyes_EXTyes_HEMno GSSyes_EXTno_HEMno
Alt1_GSS                  0                   0                 10
Alt2_EXT                  0                   0                -40
Alt3_HEM                  0                   0                 10
         GSSno_EXTyes_HEMno GSSno_EXTno_HEMno
Alt1_GSS                -45               -35
Alt2_EXT                  5               -35
Alt3_HEM                  5                15

=== R2  Table 14.2: hypothetical two-dose example ===

dose = 2.0 mg/kg: sum(p) = 1.0, pi_G = 0.650, pi_H = 0.100, U_true = 85.800
                  cell    p   U   pU
1 GSSyes_EXTyes_HEMyes 0.04  60  2.4
2  GSSyes_EXTno_HEMyes 0.01  20  0.2
3  GSSno_EXTyes_HEMyes 0.03  40  1.2
4   GSSno_EXTno_HEMyes 0.02   0  0.0
5  GSSyes_EXTyes_HEMno 0.45 100 45.0
6   GSSyes_EXTno_HEMno 0.15  80 12.0
7   GSSno_EXTyes_HEMno 0.20  90 18.0
8    GSSno_EXTno_HEMno 0.10  70  7.0

dose = 3.0 mg/kg: sum(p) = 1.0, pi_G = 0.800, pi_H = 0.300, U_true = 75.600
                  cell    p   U   pU
1 GSSyes_EXTyes_HEMyes 0.14  60  8.4
2  GSSyes_EXTno_HEMyes 0.08  20  1.6
3  GSSno_EXTyes_HEMyes 0.04  40  1.6
4   GSSno_EXTno_HEMyes 0.04   0  0.0
5  GSSyes_EXTyes_HEMno 0.40 100 40.0
6   GSSyes_EXTno_HEMno 0.18  80 14.4
7   GSSno_EXTyes_HEMno 0.06  90  5.4
8    GSSno_EXTno_HEMno 0.06  70  4.2

pi_G(3.0) - pi_G(2.0) = +0.150  (pi_G prefers 3.0)
U(3.0)   - U(2.0)   = -10.200  (utility prefers 2.0)
pi_H(2.0) = 0.100, pi_H(3.0) = 0.300; difference +0.200

=== R3  Beta regression for the latent W and the A distribution ===
Teaching construction only: alpha and gamma below are NOT the
pseudo-sample prior means of the propofol trial.

 j  dose   x      mu      psi    sum(piA)   pi_G
 1   0.5  0.286  0.9091   2.708   1.000000  0.0145
 2   1.0  0.571  0.7692   5.196   1.000000  0.0284
 3   1.5  0.857  0.5882   7.301   1.000000  0.1245
 4   2.0  1.143  0.4000   8.389   1.000000  0.4328
 5   2.5  1.429  0.2439   8.278   1.000000  0.5555
 6   3.0  1.714  0.1370   7.335   1.000000  0.3304

Full piA at dose 0.5 and dose 3.0:
               [,1]        [,2]        [,3]       [,4]       [,5]       [,6]
a       -1.0000e+01 -9.00000000 -8.00000000 -7.0000000 -6.0000000 -5.0000000
dose0.5  7.5556e-05  0.00035208  0.00076594  0.0013026  0.0019639  0.0027587
dose3.0  2.6368e-01  0.20340614  0.15406986  0.1147985  0.0840291  0.0603021
             [,7]       [,8]       [,9]      [,10]     [,11]    [,12]     [,13]
a       -4.000000 -3.0000000 -2.0000000 -1.0000000 0.0000000 1.000000 2.0000000
dose0.5  0.003702  0.0048148  0.0061261  0.0076748 0.0095146 0.011720 0.0143992
dose3.0  0.042321  0.0289566  0.0192417  0.0123581 0.0076245 0.004483 0.0024856
            [,14]      [,15]      [,16]      [,17]      [,18]      [,19]
a       3.0000000 4.00000000 5.00000000 6.00000000 7.0000e+00 8.0000e+00
dose0.5 0.0177121 0.02191003 0.02741145 0.03497625 4.6163e-02 6.4842e-02
dose3.0 0.0012808 0.00060094 0.00024896 0.00008677 2.3421e-05 4.1769e-06
             [,20]      [,21]
a       9.0000e+00 1.0000e+01
dose0.5 1.0479e-01 6.1703e-01
dose3.0 3.4325e-07 4.3220e-09

GSS event = {-7 <= A <= -3}; equivalent W interval [3/21, 8/21].
B(8/21) - B(3/21) at dose 0.5 = 0.014542
same check by direct incomplete beta call = 0.014542

=== R4  FGM copula: one 2x2 table for fixed marginals ===

phi = +0.60
   YH
YE        1       0
  1 0.16016 0.53984
  0 0.03984 0.26016
sum = 1.0000000000; marginals YE=(0.700000, 0.300000), YH=(0.200000, 0.800000)

phi = +0.00
   YH
YE     1    0
  1 0.14 0.56
  0 0.06 0.24
sum = 1.0000000000; marginals YE=(0.700000, 0.300000), YH=(0.200000, 0.800000)

phi = -0.60
   YH
YE        1       0
  1 0.11984 0.58016
  0 0.08016 0.21984
sum = 1.0000000000; marginals YE=(0.700000, 0.300000), YH=(0.200000, 0.800000)

=== R5  Acceptability arithmetic with a teaching posterior ===
Beta posteriors below are teaching constructs, not the book's MCMC output.

 dose  post mean piH  Pr(piH > .10)  post mean piS  Pr(piS < .60)  acceptable
  0.5          0.050          0.0876          0.780          0.0013  yes
  1.0          0.060          0.1384          0.760          0.0039  yes
  1.5          0.070          0.2019          0.740          0.0104  yes
  2.0          0.090          0.3580          0.660          0.1628  yes
  2.5          0.140          0.7528          0.520          0.8935  yes
  3.0          0.220          0.9837          0.400          0.9991  no

Raising the HEM limit to .15 changes the HEM verdicts:
dose 0.5: Pr(piH > .15) = 0.0139
dose 1.0: Pr(piH > .15) = 0.0256
dose 1.5: Pr(piH > .15) = 0.0432
dose 2.0: Pr(piH > .15) = 0.1014
dose 2.5: Pr(piH > .15) = 0.3870
dose 3.0: Pr(piH > .15) = 0.8629

=== R6  Table 14.3: three designs under seven scenarios ===

Uopt(Acc), model based:
   Rselect Rtreat None Pats HEM Succ
S1      95     96    4 58.9 4.2 36.4
S2      93     92    0 59.8 2.6 40.6
S3      99     98    1 59.8 2.4 39.3
S4      95     92    2 59.4 2.9 35.1
S5      93     79    4 59.0 2.3 32.2
S6      89     69    7 58.1 2.6 28.7
S7      88     64   10 56.9 2.9 25.5

Uopt, model based:
   Rselect Rtreat None Pats HEM Succ
S1      96     96    0   60 4.1 36.7
S2      93     92    0   60 2.7 40.8
S3      99     98    0   60 2.4 39.6
S4      90     90    0   60 2.8 33.0
S5      73     64    0   60 2.2 25.7
S6      49     46    0   60 2.3 20.2
S7      30     21    0   60 2.1  9.2

4-Stage, non model based:
   Rselect Rtreat None Pats HEM Succ
S1      97     83    0   60 8.8 34.5
S2      97     65    0   60 8.9 35.4
S3      92     73    0   60 3.2 33.3
S4      93     76    0   60 5.0 31.9
S5      89     66    0   60 2.7 29.8
S6      82     63    0   60 2.9 28.4
S7      84     59    0   60 2.7 23.1

Scenario-wise Rselect differences (Acc minus comparator):
  scenario Acc_minus_Uopt Acc_minus_4Stage
1        1             -1               -2
2        2              0               -4
3        3              0                7
4        4              5                2
5        5             20                4
6        6             40                7
7        7             58                4

Scenario-wise Rtreat differences (Acc minus comparator):
  scenario Acc_minus_Uopt Acc_minus_4Stage
1        1              0               13
2        2              0               27
3        3              0               25
4        4              2               16
5        5             15               13
6        6             23                6
7        7             43                5

Averages across the seven scenarios:
           Rselect Rtreat None Pats  HEM Succ
Uopt_Acc      93.1   84.3    4 58.8 2.84 34.0
Uopt          75.7   72.4    0 60.0 2.66 29.3
Four_Stage    90.6   69.3    0 60.0 4.89 30.9

4-Stage HEM excess relative to Uopt(Acc), by scenario:
[1]  4.6  6.3  0.8  2.1  0.4  0.3 -0.2

=== R7  Figures 14.4-14.5: utility sensitivity ===
Consensus columns equal Table 14.3 exactly. Alternative columns are
read by eye from the printed bars and should be treated as +/-1-2.

Rselect by utility (rows) and scenario (columns):
          S1 S2 S3 S4 S5 S6 S7
Consensus 95 93 99 95 93 89 88
Alt1_GSS  96 89 97 94 92 90 86
Alt2_EXT  88 94 99 89 95 89 90
Alt3_HEM  93 94 99 97 93 90 84

Rtreat by utility (rows) and scenario (columns):
          S1 S2  S3 S4 S5 S6 S7
Consensus 96 92  98 92 79 69 64
Alt1_GSS  87 89  92 78 75 68 55
Alt2_EXT  96 91 100 94 85 72 72
Alt3_HEM  93 92  99 97 80 73 67

Range across utilities within each scenario (Rselect, Rtreat):
   scenario range_Rselect range_Rtreat
S1        1             8            9
S2        2             5            3
S3        3             2            8
S4        4             8           19
S5        5             3           10
S6        6             1            5
S7        7             6           17

Consensus column matches Table 14.3:
Rselect: TRUE 
Rtreat : TRUE 

=== R8  Figure 14.3: visual readings of per-dose bars ===
These are NOT tabulated in the book. They are read by eye from the
printed bars, with +/-1-2 error, and are used only to check ordering.

Scenario  sum(selected %)  sum(patient %)  argmax true utility
S2                100.0           100.0  dose = 0.5 mg/kg
S4                 98.0           100.0  dose = 1.5 mg/kg
S6                 93.0           100.0  dose = 2.5 mg/kg
S7                 90.0           100.0  dose = 3.0 mg/kg

True utility minus the scenario maximum:
S2     0.0    -3.0   -13.0   -18.0   -21.0   -27.0 
S4    -4.0    -2.0     0.0    -1.0   -10.0   -16.0 
S6   -10.0    -7.0    -5.0    -4.0     0.0    -5.0 
S7    -4.0    -8.0    -9.0    -3.0    -1.0     0.0 

=== R9  One constructed patient: likelihood at three doses ===
Teaching parameters; this is NOT an observed patient from the trial.

 dose   piA(A=-5)   piE    piH   joint(1,0)  likelihood
  0.5    0.002759    0.1508   0.1601    0.121459    0.000335
  1.5    0.022668    0.1010   0.2746    0.067867    0.001538
  3.0    0.060302    0.0536   0.5143    0.022226    0.001340

Done. No posterior sampling or clinical trial simulation was run.
```

**输出里最值得对照的几行：**

- `Monotonicity checks` 全部 `TRUE`：四套效用都满足 GSS↑、EXT↑、HEM↓ 的约束。
- `dose = 2.0 ... pi_G = 0.650, pi_H = 0.100, U_true = 85.800`；`dose = 3.0 ... pi_G = 0.800, pi_H = 0.300, U_true = 75.600`：与 Table 14.2 完全一致。
- `pi_G(3.0) - pi_G(2.0) = +0.200`，`U(3.0) - U(2.0) = -10.200`：这就是「单看 GSS 选 3.0、看效用选 2.0」的算术。
- `GSS ... 0.034187` 与 `same check by direct incomplete beta call = 0.034187`：式 (14.8) 的逐项求和与式 (14.9) 的闭式一致。
- `phi = +0.60` 与 `phi = -0.60` 的四格表：行和、列和都不变，四格和恒为 1。
- 可接受性表：默认阈值下 $0.5$–$2.5$ 可接受、$3.0$ 不可接受；把 HEM 上限改成 .15 后，$3.0$ 的 $P(\pi_H\gt.15)$ 从 .9837 降到 .8629，仍高于 $p_U=.95$ 吗？不，.8629 < .95，所以 $3.0$ 在 HEM 维度上转为「不触发」；但它的成功率维度仍触发，因此整体仍不可接受。这行输出只显示 HEM 维度，不重新计算成功维度（问题 143）。
- Table 14.3 平均：`Uopt_Acc` 的 $R_{\rm select}=93.1$、$R_{\rm treat}=84.3$；`Uopt` 为 $75.7/72.4$；`Four_Stage` 为 $90.6/69.3$。
- Consensus 列核对：`Rselect: TRUE`、`Rtreat: TRUE`，说明 Figure 14.4–14.5 的深灰柱与 Table 14.3 一致。
- 单患者似然：0.000335 / 0.001538 / 0.001340，峰值在 $1.5$ mg/kg。

**关于可接受性表的一个细节。** 教学后验下，$2.5$ mg/kg 的 $\Pr(\pi_S\lt.60)=.8935$，小于 $p_U=.95$，所以按规则仍可接受；但它的 $\Pr(\pi_H\gt.10)=.7528$ 也不触发。这说明「后验均值 $14\%$ 高于 $10\%$」并不自动等于「不安全」——规则问的是「后验概率超过 $p_U$ 的比例」，不是点估计。把 $p_U$ 降到 .90，$2.5$ 的成功率维度就会触发；这正是交互图 14-E 让读者拖动 $p_U$ 的目的。

**没有复现的内容与原因：**

- 原书的 MCMC 使用 20 维后验与伪样本先验；本机没有原书代码、数据与先验均值，无法复现。
- Table 14.3 的模拟需要逐患者生成 $A,Y_E,Y_H$ 并按设计更新；本脚本只转录与算术核对。
- Figure 14.2–14.5 的原始绘图参数未公开；本讲只用目测锚点重画，不声称数值精确。

---

## 14.8 小结

### 14.8.1 这一章的逻辑链

把本章压缩成一条链：

1. **临床问题**：早产儿 RDS 需要 INSURE，丙泊酚剂量未知；剂量太小镇静不足，太大 HEM。
2. **结局定义**：五项评分 $A_j$ → $A=\sum A_j$ → GSS；再加 EXT 与 HEM，形成 $Y=(Y_G,Y_E,Y_H)$。
3. **概率模型**：先给 $A$ 的 Beta 回归，再给 $(Y_E,Y_H\mid A)$ 的 logit 边际 + FGM copula；得到 $\pi_{G,E,H}(y\mid x,\theta)$。
4. **先验与似然**：20 维参数，19 个用伪样本先验，ESS 0.10；似然是 $\pi_A\times\pi_{E,H}$ 的乘积。
5. **决策**：效用 $U(y)$ → 后验平均效用 $u(x\mid\mathcal D_n)$；$U^{\rm opt}$ 贪心最大化；$U^{\rm opt}(Acc)$ 先用 (14.10)–(14.11) 剔除不安全/低成功率剂量再最大化。
6. **评估**：Table 14.3 的七情景、Figure 14.2–14.5、4-Stage 对照、额外「全不安全/全无效」情景、AR 与效用敏感性。
7. **结论**：纯效用贪心不伦理；加可接受性规则后，设计在选中率、患者分配与正确停止三方面都更可靠；严苛阈值对新生儿是必要的。

### 14.8.2 与前几章的关系

| 前章 | 本章的延续/变化 |
|---|---|
| 第 4 章 EffTox | 同样是「疗效–毒性权衡 + 效用」，但本章是 **两个疗效 + 一个毒性**，且结局通过 $A$ 相关联 |
| 第 6 章 基于效用 | 效用仍是核心，但本章加了两条**后验概率可接受性规则**，且规则同时看 HEM 与 Success |
| 第 8 章 联合剂量对 | 本章不是二维剂量对，而是**单一剂量 + 多维结局**；复杂度来自结局结构，不是剂量结构 |
| 第 12 章 退出/缺失 | 本章没有删失/缺失机制；它假定 $A,Y_E,Y_H$ 完整观测，重点是联合分布与安全门控 |
| 第 13 章 IA tPA | 第 13 章是「剂量 + 时间」的二维方案与区间删失；本章是「剂量 + 三分结局」的联合模型 |

### 14.8.3 三句话记住本章

1. **GSS 是区间，不是越低越好**；$A=-10$ 和 $A=-2$ 都不在 GSS 内，但原因相反。
2. **$Y_E$ 与 $Y_H$ 不独立**；FGM 的 $\phi$ 只改关联、不改边际，四格和恒为 1。
3. **效用最大化必须加安全门控**；$U^{\rm opt}$ 在情景 5–7 崩溃，$U^{\rm opt}(Acc)$ 靠 (14.10)–(14.11) 把不安全和低成功率的剂量剔除。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 14.1　GSS 的边界</div>
<p>患者五项评分为 $(A_1,\ldots,A_5)=(-1,-1,-1,-1,-1)$。求 $A$，判断是否达到 GSS。若把 $A_5$ 从 $-1$ 改成 $+1$，$A$ 变成多少？是否仍达到 GSS？</p>
<details><summary>展开答案</summary>
<div><p>$A=-5$，落在 $[-7,-3]$ 内，达到 GSS。把 $A_5$ 改为 $+1$ 后 $A=-3$，仍在 GSS 的边界上（包含 $-3$），所以仍达到 GSS；但已处于上边界，任何一项再升 1 分就会越界。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.2　标准化剂量</div>
<p>六个原始剂量是 $0.5,1.0,1.5,2.0,2.5,3.0$ mg/kg。验证均值是 $1.75$，并写出 $x_1$ 与 $x_6$。若把原始剂量改成 $0.25$–$3.25$，均值与标准化会怎样变？</p>
<details><summary>展开答案</summary>
<div><p>均值 $(0.5+1.0+1.5+2.0+2.5+3.0)/6=10.5/6=1.75$；$x_1=0.5/1.75=0.2857$，$x_6=3.0/1.75=1.7143$。若改成 $0.25$–$3.25$，均值仍是 $1.75$（首尾对称），但 $x_1=0.1429$、$x_6=1.8571$，范围变宽；这说明标准化只固定参照点，不改变相对间距。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.3　$Z(A)$ 的计算</div>
<p>计算 $Z(A)$ 在 $A=-10,-5,0,10$ 处的值。为什么 $A=-10$ 与 $A=10$ 的 $Z$ 不同？这个不对称是否合理？</p>
<details><summary>展开答案</summary>
<div><p>$Z(-10)=(5/15)^2=1/9\approx.111$；$Z(-5)=0$；$Z(0)=(5/15)^2=1/9$；$Z(10)=(15/15)^2=1$。$A=-10$ 只偏离理想值 5 分，$A=10$ 偏离 15 分，所以 $Z$ 不同。不对称是合理的：$A$ 的定义域是 $-10$ 到 $+10$，理想值 $-5$ 靠近下界，向上偏离的空间更大；平方标准化保留了这种不对称。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.4　FGM 四格</div>
<p>取 $\pi_E=.70$、$\pi_H=.20$、$\phi=.60$。写出四个联合概率，验证行和与列和。若 $\phi=-.60$，哪两个格子变小？</p>
<details><summary>展开答案</summary>
<div><p>$\pi(1,1)=.70\times.20+.60\times.70\times.30\times.20\times.80=.140+.02016=.16016$；$\pi(1,0)=.56-.02016=.53984$；$\pi(0,1)=.06-.02016=.03984$；$\pi(0,0)=.24+.02016=.26016$。行和 $(.70,.30)$，列和 $(.20,.80)$。$\phi=-.60$ 时 $(1,1)$ 与 $(0,0)$ 变小，$(1,0)$ 与 $(0,1)$ 变大。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.5　$\pi_G$ 的两种算法</div>
<p>说明为什么 $\pi_G$ 可以写成 $B(8/21)-B(3/21)$，而不是 $\sum_{a=-7}^{-3}$ 逐个算 $\pi_A(a)$。两种算法在数值上是否完全相等？</p>
<details><summary>展开答案</summary>
<div><p>因为 $A=a$ 对应 $W\in[(a+10)/21,(a+11)/21]$，GSS 对应 $a=-7,\ldots,-3$，这些区间的并是 $[3/21,8/21]$。所以 $\pi_G=\Pr(3/21\le W\le8/21)=B(8/21)-B(3/21)$。两种算法在数学上相等；数值上，逐项求和与一次差分只差浮点舍入（R 输出中两者都是 0.034187）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.6　Table 14.2 的算术</div>
<p>对 $2.0$ mg/kg 一行，验证八个概率之和为 1、$\pi_G=.65$、$\pi_H=.10$。再验证 $\bar U^{\rm true}=85.8$。</p>
<details><summary>展开答案</summary>
<div><p>概率和 $.04+.01+.03+.02+.45+.15+.20+.10=1.00$。$\pi_G$ 是 GSS=Yes 的四格：$.04+.01+.45+.15=.65$。$\pi_H$ 是 HEM=Yes 的四格：$.04+.01+.03+.02=.10$。加权效用和 $2.4+0.2+1.2+0+45+12+18+7=85.8$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.7　可接受性规则</div>
<p>某剂量的后验为 $\Pr(\bar\pi_H\gt.10\mid\mathcal D_n)=.96$、$\Pr(\pi_S\lt.60\mid\mathcal D_n)=.80$，$p_U=.95$。该剂量可接受吗？若把 HEM 上限改成 .15，第一条变成 .93，结论会变吗？</p>
<details><summary>展开答案</summary>
<div><p>第一条 .96>.95，触发不安全规则，所以不可接受；第二条 .80<.95，不触发。把上限改成 .15 后第一条 .93<.95，不触发；第二条仍 .80<.95，所以变为可接受。这说明可接受性依赖阈值，不是固定属性。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.8　为什么 $U^{\rm opt}$ 在情景 5–7 崩溃</div>
<p>用 Table 14.3 的数字说明：$U^{\rm opt}$ 在情景 5–7 的 $R_{\rm select}$ 与 $R_{\rm treat}$ 怎样下降？为什么加可接受性规则能改善？</p>
<details><summary>展开答案</summary>
<div><p>$U^{\rm opt}$ 的 $R_{\rm select}$ 从情景 4 的 90 降到情景 5 的 73、情景 6 的 49、情景 7 的 30；$R_{\rm treat}$ 从 90 降到 64、46、21。原因是它只最大化效用，不剔除实际高风险剂量，后期会把患者持续分配到高 HEM 剂量。$U^{\rm opt}(Acc)$ 在同样情景的 $R_{\rm select}$ 为 93、89、88，$R_{\rm treat}$ 为 79、69、64，因为它先把不安全/低成功率剂量剔除，再在可接受集内选效用最高的。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.9　4-Stage 的 trade-off</div>
<p>Table 14.3 中 4-Stage 在情景 1–2 的 $R_{\rm select}$ 高于 $U^{\rm opt}(Acc)$，但为什么原书仍认为它更差？</p>
<details><summary>展开答案</summary>
<div><p>情景 1–2 的 $R_{\rm select}$ 是 97/97 对 95/93，但 HEM 是 8.8/8.9 对 4.2/2.6，$R_{\rm treat}$ 是 83/65 对 96/92。4-Stage 固定每剂量 4 位患者，探索期把大量患者分配到低效用剂量；且没有安全门控，不能提前停止。原书评价设计时不只看选中率，还看患者实际接受了什么剂量、发生了多少不良事件。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.10　额外情景的含义</div>
<p>若所有剂量的真 $\pi_H(x)\ge.29$，$U^{\rm opt}(Acc)$ 会发生什么？4-Stage 会怎样？为什么这体现伦理差异？</p>
<details><summary>展开答案</summary>
<div><p>$U^{\rm opt}(Acc)$ 有 $\ge.93$ 的概率提前停止且不选剂量；4-Stage 没有停止规则，仍治疗 60 位患者。伦理差异在于：当没有安全剂量时，正确的行为是停止，而不是为了完成样本量继续给婴儿使用已知不安全的剂量。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.11　效用的敏感性</div>
<p>Figure 14.4 与 14.5 中，Consensus 列与 Table 14.3 的哪两行完全一致？为什么 $R_{\rm treat}$ 的组间差异比 $R_{\rm select}$ 大？</p>
<details><summary>展开答案</summary>
<div><p>Consensus 列分别等于 Table 14.3 的 $U^{\rm opt}(Acc)$ 的 $R_{\rm select}$ 行与 $R_{\rm treat}$ 行（95,93,99,95,93,89,88 与 96,92,98,92,79,69,64）。$R_{\rm treat}$ 是每位患者接受剂量的真实效用平均，换效用会改变序贯分配路径；$R_{\rm select}$ 只看最终选中的剂量，最终选择常由最强信号决定，受效用尺度影响较小。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.12　构造一个反例</div>
<p>构造一组 $\pi_E,\pi_H,\phi$，使 $\pi_{E,H}(1,0)$ 在 $\phi$ 从 0 增到 1 时下降。这个反例说明 FGM 的什么性质？</p>
<details><summary>展开答案</summary>
<div><p>取 $\pi_E=.7,\pi_H=.2$，$\phi=0$ 时 $\pi(1,0)=.56$；$\phi=.6$ 时为 .53984，确实下降。因为 FGM 的符号项对 $(1,0)$ 是 $-1$，正关联会把质量从「一个发生、一个不发生」的对角线移到「同时发生/同时不发生」的对角线。这说明 $\phi$ 只控制关联方向与强度，不保证每个格子的单调性；边际不变，但联合概率可以非单调。</p></div>
</details>
</div>
---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 呼吸窘迫综合征 | respiratory distress syndrome (RDS) | 早产儿肺表面活性物质不足导致的严重呼吸问题 |
| 肺表面活性物质 | pulmonary surfactant | 降低肺泡表面张力、防止塌陷 |
| 插管–表面活性物质–拔管 | Intubation–Surfactant–Extubation (INSURE) | 本章的临床程序；目标是尽快完成 |
| 丙泊酚 | propofol | 本章研究的镇静剂 |
| 瑞芬太尼 | remifentanil | 另一种可用于 INSURE 的镇静/镇痛药 |
| 良好镇静状态 | good sedation state (GSS) | $A=\sum A_j\in[-7,-3]$ 的复合事件 |
| 镇静评估评分 | sedation assessment score | $A_1,\ldots,A_5$ 五项有序评分之和 |
| 哭闹/易激惹 | Crying Irritability | $A_1$ |
| 行为状态 | Behavior State | $A_2$ |
| 面部表情 | Facial Expression | $A_3$ |
| 四肢肌张力 | Extremities Tone | $A_4$ |
| 生命体征 | Vital Signs | $A_5$；由 HR、RR、BP、$SaO_2$ 定义 |
| 心率 | heart rate (HR) | HEM 的判据之一（低于 80 次/分） |
| 呼吸频率 | respiration rate (RR) | $A_5$ 的组成变量之一 |
| 血压 | blood pressure (BP) | HEM 的判据之一（平均压下降超过 5 mm Hg） |
| 氧饱和度 | saturated oxygen ($SaO_2$) | HEM 的判据之一（低于 60%） |
| 拔管 | extubation (EXT) | $Y_E=1$ 表示 30 分钟内拔管 |
| 血液动力学不良事件 | hemodynamic event (HEM) | 低心率、低氧或低血压的复合毒性终点 |
| 三分结局 | trinary outcome | $Y=(Y_G,Y_E,Y_H)$，8 个可能取值 |
| 条件边际 | conditional marginal | 给定 $A$ 后 $Y_E$ 或 $Y_H$ 的边际分布 |
| FGM copula | Farlie–Gumbel–Morgenstern copula | 用 $\phi$ 描述二值结局残余关联的简单 copula |
| 关联参数 | association parameter | 本章的 $\phi$（原文也写 $\psi$、$\rho$） |
| 潜变量 | latent variable | $W\in[0,1]$，其分布经 21 个区间映射为 $A$ |
| Beta 回归 | beta regression | 用均值 $\mu_x$ 与精度 $\psi_x$ 参数化 $W\mid x$ |
| 均值–精度重参数化 | mean–precision parameterization | $Be(\mu\psi,(1-\mu)\psi)$ |
| 饱和模型 | saturated model | $\mu_x=(1+\sum_{r=1}^{j(x)}\alpha_r)^{-1}$，每个剂量一个自由增量 |
| 不完全 Beta 函数 | incomplete beta function | $B(u,v,w)$ 或正则化 $I_w(u,v)$ |
| 伪样本先验 | pseudo-sample prior | 用专家构造的伪数据建立先验中心 |
| 有效样本量 | effective sample size (ESS) | 先验相当于多少个患者的信息；本章为 0.10 |
| 平均效用 | mean utility | $U(x\mid\theta)=\sum_y U(y)\pi_{G,E,H}(y\mid x,\theta)$ |
| 后验平均效用 | posterior mean utility | $u(x\mid\mathcal D_n)=E_\theta\{U(x\mid\theta)\mid\mathcal D_n\}$ |
| 总体成功 | overall success | $S=(GSS\text{ 且 }EXT)$ |
| 可接受集 | acceptable set | 不触发 (14.10) 与 (14.11) 的剂量集合 |
| 决策界值 | decision cutoff | $p_{U,H}$、$p_{U,S}$；本章为 .95 |
| 4 阶段设计 | 4-Stage design | 非模型基对照；固定 60 人、分四阶段筛选 |
| 非模型基 | non-model-based | 不用参数模型，只按经验均值筛选 |
| 选中率 | $R_{\rm select}$ | 最终选中方案的真实效用归一化值 |
| 治疗率 | $R_{\rm treat}$ | 患者实际接受方案的真实效用归一化值 |
| 提前停止 | early stopping | 无可接受剂量时停止，不选剂量 |
| 效用敏感性 | utility sensitivity | 用不同效用重复试验，比较 $R_{\rm select}$、$R_{\rm treat}$ |
| 适应性随机化 | adaptive randomization (AR) | 按后验/效用概率分配患者；本章作用很小 |
| 剂量可接受性 | dose acceptability | 用后验概率门控剔除不安全或低成功率剂量 |
| 复合结局 | composite event | 由多个临床事件合并成的单一终点（如 HEM） |

## 易错点

1. **把 GSS 当成「越负越好」。** GSS 是区间 $[-7,-3]$；$A=-10$ 与 $A=-2$ 都不在区间内，但前者过度镇静、后者镇静不足，临床含义相反。
2. **忘记端点。** $A=-7$ 与 $A=-3$ 都包含在 GSS 内；$A=-8$ 与 $A=-2$ 都不包含。练习 14.1 专门练这个。
3. **把 $A$ 的范围写成 $[-5,5]$。** $A=\sum_{j=1}^5A_j$，每项 $[-2,+2]$，所以范围是 $[-10,+10]$，共 21 个整数取值。
4. **把 $A_5$ 只当成「心率」。** $A_5$ 由 HR、RR、BP、$SaO_2$ 四个生理变量共同定义；HEM 也用其中三个。
5. **把 Figure 14.1 当成曲线图。** 原书 Figure 14.1 是一张评分定义表；本讲用教程表 14-A 重画，不是折线图。
6. **用最大值标准化剂量。** 原书除以**均值** $1.75$，不是除以最大值 $3.0$；$x_6=1.714$ 不是 1。
7. **把式 (14.1) 当成因果中介。** 它是概率分解，不是「剂量只通过 $A$ 影响 $Y_E,Y_H$」的因果声明；条件项仍保留 $x$ 的直接效应。
8. **把 $\theta_{k,3}$ 的协变量写成 $Y_G$。** 式 (14.3) 用的是 $(1-Y_G)$，即「未达 GSS」的指示；方向假定是 $\theta_{E,3}\lt 0$、$\theta_{H,3}\gt 0$。
9. **把 $Z(A)$ 写成 $|A+5|/15$。** 原式是平方 $[(A+5)/15]^2$；平方让 $A=-10$ 与 $A=0$ 给出相同的 $Z=1/9$，绝对值则不会。
10. **把 FGM 的符号项写反。** 式 (14.4) 是 $\phi(-1)^{y_E+y_H}\pi_E(1-\pi_E)\pi_H(1-\pi_H)$；$(1,1)$ 与 $(0,0)$ 的符号是 $+1$，$(1,0)$ 与 $(0,1)$ 是 $-1$。
11. **以为 $\phi$ 会改变边际。** FGM 的四格和恒为 1，行和/列和恒等于 $\pi_E,\pi_H$；$\phi$ 只改关联。
12. **以为 $\phi\in(-1,1)$ 总能保证四格非负。** 对给定边际，实际允许范围更窄；先验取 Uniform[-1,1] 不代表每个 $\phi$ 都可行。
13. **把 $\psi$、$\phi$、$\rho$ 当成三个不同参数。** 原书在三处用不同符号指同一个关联参数；本讲统一为 $\phi$。
14. **把 $\theta_Z$ 当成一个新参数。** 原书 (14.10) 与 14.2.5 出现 $\theta_Z$，但前文没有定义；按上下文应为 $\theta_A$。
15. **把 A 的分布说成「20 个概率」。** A 有 21 个取值；每个剂量 21 个概率、和为 1，所以有 20 个自由参数，6 个剂量共 120 个自由参数。
16. **以为 $\mu_x$ 单调就推出 $\pi_G$ 单调。** GSS 是 W 的中间区间；$\mu_x$ 递减时 $\pi_G$ 可以先升后降（倒 U）。
17. **把 $B(u,v,w)$ 当成正则化不完全 Beta。** 原书记号可能指未归一化积分；若用正则化 $I_w$，差分时约掉常数因子，数值不变，但写公式时要说明。
18. **把 19 个先验都写成正态。** 12 个是下界 0 的截断正态，4 个是对数正态，3 个是正态；方向约束靠分布族自动实现。
19. **把 ESS 0.10 理解成「先验没有信息」。** 均值仍来自专家，方向约束仍很强；弱的是方差/信息量。
20. **把 $Y_G$ 当成独立观测写进似然。** $Y_G$ 是 $A$ 的函数；似然只对 $A$ 建模，再在给定 $A$ 下算 $(Y_E,Y_H)$。
21. **忽略「不跳级」约束。** $U^{\rm opt}$ 不能从 $1.0$ 直接跳到 $3.0$；这是伦理约束，不是统计约束。
22. **把 $U^{\rm opt}$ 与 $U^{\rm opt}(Acc)$ 混为一谈。** 前者在全部 6 个剂量上最大化；后者先在可接受集内，再最大化；无可接受剂量时停止。
23. **用后验均值代替后验概率做安全判断。** (14.10)–(14.11) 问的是「后验概率是否超过 $p_U$」，不是「后验均值是否超过阈值」。
24. **把两条规则写成「且」。** 原书是「或」：任一越界即不可接受；只有两条都不触发才进入可接受集。
25. **以为 Table 14.3 的 #Pats 总是 60。** $U^{\rm opt}(Acc)$ 在情景 1、3–7 有提前停止，平均患者数 56.9–59.8；$U^{\rm opt}$ 与 4-Stage 才是 60.0。
26. **以为 4-Stage 也有安全停止。** 它没有基于 HEM 或 Success 的剔除规则，也没有提前停止，总是治疗 60 人。
27. **把 $R_{\rm select}$ 当成「选中某个剂量的百分比」。** 它是最终选中方案真实效用的归一化值，不是 Table 14.3 里的 %Sel；两者在 Figure 14.3 中是不同的柱。
28. **忽略 Figure 14.2 的纵轴截断。** EXT 只画 $60$–$100\%$，HEM 只画 $0$–$50\%$；不能从图上读出全范围概率。
29. **以为 4-Stage 四阶段样本量可以任意。** $24+16+12+8=60$，每阶段每剂量 4 人；这是固定的，不是自适应样本量。
30. **把 AR 的结论外推到所有设计。** 原书说在**这两条严苛阈值下** AR 作用很小；阈值放宽时 AR 可能更可取。

## 原书问题

以下编号接续第 13 章（139 起）。问题指向原文的记号、表格或可核对的算术，不是「原书错了」的断言；有些是排版/记号不一致，有些需要在教学中明确口径。

**问题 139　关联参数的三个符号。** 14.2 节写 $\theta_{E,H}=(\theta_E,\theta_H,\psi)$，式 (14.4) 写 $\phi$，14.3 节写 $\rho\sim\text{Uniform}[-1,+1]$。三处应是同一个关联参数；本讲统一用 $\phi$，并在正文标注。

**问题 140　$\theta_Z$ 未定义。** 14.2.5 的 $\pi_A(a\mid x,\theta_Z)$ 与 (14.10) 的 $\pi_H(x,\theta_H,\theta_Z)$ 使用了 $\theta_Z$，但该章前文只定义 $\theta_A=(\alpha,\gamma)$。按上下文应为 $\theta_A$；本讲统一写 $\theta_A$。

**问题 141　(14.7) 的编号只覆盖精度模型。** 原文的 $\mu_x$ 饱和模型紧接在 (14.7) 之前，但没有单独编号，(14.7) 编在 $\psi_x$ 的精度模型上。本讲把两式分开排，并在正文说明，这不是改动模型。

**问题 142　$B(u,v,w)$ 是正则化还是未归一化。** 原文定义 $B(u,v,w)=\int_0^w p^{u-1}(1-p)^{v-1}\,dp$，这是未归一化积分；但 (14.8)–(14.9) 的差分若用未归一化形式，$\pi_A(a)$ 会少一个 $1/B(u,v)$ 因子。原书没有明说。本讲按正则化 $I_w(u,v)$ 使用，并在正文标注；两种口径在差分中只差常数因子，概率值不变。

**问题 143　可接受性表只重算一个维度。** R 脚本第 5 节在把 HEM 上限从 .10 改到 .15 时，只打印 $\Pr(\pi_H\gt.15)$，没有重新打印 $\Pr(\pi_S\lt.60)$；因此不能从那一行直接得出「3.0 变为可接受」。正文已明确说明这一点。

**问题 144　Scenario 8 没有定义。** 14.5 节正文说「In Scenario 8, $U^{\rm opt}$ has a mean of 19.3 HEM events, compared to 4.9 for $U^{\rm opt}(Acc)$」，但 Table 14.3 只有 Scenario 1–7，正文没有给出 Scenario 8 的真值定义。该数字只能作为原书陈述引用，不能核对。

**问题 145　%None 与 #Pats 的关系不直接。** Table 14.3 的 %None 是「未选任何剂量的重演比例」，#Pats 是「平均实际治疗患者数」；两者不是 $60(1-\%None/100)$ 的简单关系，因为提前停止发生在不同时间点。例如情景 1：%None=4，$60\times.96=57.6$，但 #Pats=58.9。不能用一个推另一个。

**问题 146　Figure 14.3 没有数值表。** 分剂量的真实效用、选中比例、患者比例只能目测；教程图 14-F 的重画值标了 ±1–2，且选中/患者比例合计因取整略偏离 100%。

**问题 147　Figure 14.4–14.5 没有数值表。** 四套效用的柱高只能目测；Consensus 列与 Table 14.3 完全一致（R 已核对 TRUE），其余三列是目测值，不能当精确结果。

**问题 148　「6×20=120 维」的计数口径。** 原文说 A 有 21 个可能值，「$6\times20=120$ 维分布由 9 参数模型表示」。这里 20 是每个剂量的**自由参数**数（21 个概率减 1 个和约束），不是取值个数；本讲在 14.2.6 节明确说明。

**问题 149　$\rho$ 的 Uniform 端点。** 14.3 节写 $\rho\sim\text{Uniform}[-1,+1]$，而 (14.4) 要求 $-1\lt\phi\lt+1$。端点概率为零，取闭区间不影响连续分布，但严格写法应是开区间；这是记号细节，不影响计算。

## 复习清单

- [ ] 我能用一句话解释 RDS、INSURE 与丙泊酚在其中的角色。
- [ ] 我能写出六个剂量与标准化剂量 $x=d/1.75$，并说明为什么除以均值。
- [ ] 我能列出五项评估 $A_1,\ldots,A_5$ 各测什么，且知道每项取值 $-2,\ldots,+2$。
- [ ] 我能由五项评分算出 $A$，并判断是否落在 GSS $[-7,-3]$。
- [ ] 我能解释 $A=-10$ 与 $A=-2$ 为什么都不算 GSS，但临床含义相反。
- [ ] 我能写出 $Y_G$、$Y_E$、$Y_H$ 的定义，以及 HEM 的三条判据。
- [ ] 我能说明为什么 $Y=(Y_G,Y_E,Y_H)$ 是三分结局，且 $Y_G$ 不是独立观测。
- [ ] 我能写出概率分解 (14.1)，并说明它不是因果中介模型。
- [ ] 我能写出条件边际 (14.2)–(14.3)，解释 $\theta_{k,1},\theta_{k,2},\theta_{k,3},\theta_{k,4}$ 的作用与方向。
- [ ] 我能算 $Z(A)$ 在 $A=-10,-5,0,10$ 的值，并解释为什么用平方。
- [ ] 我能写出 FGM 的四个格子，验证和为 1、边际不变。
- [ ] 我能说明 $\phi\gt0$ 与 $\phi\lt0$ 分别把概率移向哪些格子。
- [ ] 我能写出 $\mu_x$ 与 $\psi_x$ 的公式，并说明 $\alpha_r$、$\gamma_1,\gamma_2,\gamma_3$ 的作用。
- [ ] 我能写出 $A$ 的 21 个区间与 $\pi_A(a)$ 的 Beta 差分公式。
- [ ] 我能解释为什么 $\pi_G(x)$ 可以非单调，即使 $\mu_x$ 单调。
- [ ] 我能说出 20 维参数的五个子向量与各自维数。
- [ ] 我能说出哪些参数用截断正态、哪些用对数正态、哪些用正态。
- [ ] 我能解释 ESS 0.10 的含义，以及它不是「先验无信息」。
- [ ] 我能写出似然，并说明为什么不含 $Y_G$ 的独立项。
- [ ] 我能背出 Table 14.1 共识效用的八格，并检查三条单调性。
- [ ] 我能写出平均效用与后验平均效用，说明 $U^{\rm opt}$ 的「不跳级」约束。
- [ ] 我能复述 Table 14.2 的冲突：$\pi_G$ 选 3.0，效用选 2.0，并解释原因。
- [ ] 我能写出 (14.10)–(14.11)，说明「后验概率」不是「后验均值」。
- [ ] 我能说明 $U^{\rm opt}(Acc)$ 与 $U^{\rm opt}$ 的差别，以及无可接受剂量时停止。
- [ ] 我能说出试验的 $N=60$、队列 2、起始 1.0 mg/kg。
- [ ] 我能说出 4-Stage 的四阶段样本量与「无安全停止」的特征。
- [ ] 我能读 Table 14.3，指出 $U^{\rm opt}$ 在情景 5–7 崩溃、4-Stage 的 HEM 代价。
- [ ] 我能解释 $R_{\rm select}$ 与 $R_{\rm treat}$ 的区别，以及为什么后者对效用更敏感。
- [ ] 我能说明额外情景中「$\ge.93$ 停止」的伦理含义。
- [ ] 我能复述本章三条核心结论：GSS 是区间、FGM 只改关联、效用必须加安全门控。

> **下一讲**：全书完。00–14 讲已完成。回到 [教程首页](index.html) 查看全书路线图；若想复习，建议从第 1 讲的「为什么合并 Ⅰ–Ⅱ 期」开始，把 14 个真实章节的设计问题串成一条线。
