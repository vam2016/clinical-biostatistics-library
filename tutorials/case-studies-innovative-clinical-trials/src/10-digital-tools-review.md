# 第 10 章　释放临床试验中数字工具的力量：基于实施经验的数字测量考量系统综述

> 数字工具进入临床试验，远不只是「把纸质问卷换成手机 App」。一个设备能不能作为终点、采集的数据能不能和 EDC 对上、患者漏填究竟算不算伴随事件、不同国家能不能用 eConsent——这些问题在方案设计阶段没写清，到了执行阶段就会变成时间表、预算和数据质量的连锁反应。
>
> Junjing Lin、Jianchang Lin、Andy Chi 在这一章把「数字测量」拆成三层：**测量与终点**（表征、误差、唯一性）、**运营与监管**（设备纳入、本地法规、集成流程、数据流、物流）、**设计与统计**（估计目标、伴随事件、测量类型、去中心化、替代终点、黑箱数据）。原书是一篇基于实施经验的系统综述，不是 meta 分析；图 10.3–10.6 都是假想示例，没有数值结果。
>
> 作者：Junjing Lin、Jianchang Lin、Andy Chi（印刷 173–190；引言 173–174、10.1 174–177、10.2 177–181、10.3 181–185、10.4 185–186、参考文献 186–190）。
>
> **读法提醒**：这一章的价值在「清单」和「判断顺序」，不在记数字。监管日期与地区限制（如 2021 年 FDA 草案指南、中国 TeleVisit 的 CallKit 限制）都具有时效性；写方案或申报前必须查最新官方文件。本讲把作者观点、书中示例与本讲教学补充分开标注。

## 学习目标

学完这一讲，你应该能：

1. 区分**测量（measurement）**、**终点（endpoint）**与**数字终点（digital endpoint）**；
2. 说出测量理论的三个支柱——表征（representation）、误差（error）、唯一性（uniqueness）；
3. 区分准确性、精密度与分辨率，并解释「准确但不精密」「精密但不准确」各是什么意思；
4. 说出效度的三个方面（内容、效标、构想）与信度的三种表现（内部一致性、重测、评定者间）；
5. 区分重复性（repeatability）与再现性（reproducibility），并说明为什么二者对数字设备尤其重要；
6. 解释「fit-for-purpose」不是「设备有监管批准」的同义词；
7. 说出设备纳入决策的两大维度——附加价值与执行可行性——以及启动活动为什么会改变可行性判断；
8. 列出至少四项本地/监管考量（标准治疗差异、eConsent、地区功能限制、IRB/EC 熟悉度）；
9. 复述集成时间表的关键数字：应用审批 2–3 周前于首批发货、翻译 12–14 周、UAT 数月、需求文档先于 UAT；
10. 比较「规划期数据流」与「执行期数据流」，说出 EDC 集成失败时的回退与监测要求；
11. 说出设备物流与设计的关键点：入组前/后配置、备份设备、商业级 vs 医疗级、电池续航、患者体验；
12. 写出估计目标的四个成分，并判断数字工具相关的缺失/不依从是否属于伴随事件；
13. 区分数字生物标志物与 eCOA，说出 COA 的四种报告来源与两条监管路径；
14. 说出替代终点的三类，以及数字测量在加速批准中的潜在位置；
15. 说出黑箱/预处理数据、体动记录仪、AI/ML 与数据共享带来的统计挑战；
16. 说出数字健康的三项伦理原则（尊重人格、行善、公正）与知情同意难点。

## 先修检查

| 概念 | 一句话回顾 | 本讲用在哪里 |
|---|---|---|
| 测量 | 把数字与物理量/现象关联起来的过程 | 10.1 的起点 |
| 临床终点 | 反映患者感受、功能或生存的指标 | 数字测量能否成为终点 |
| 数字终点 | 由数字测量导出、并有明确使用背景的终点 | 10.1–10.3 |
| 准确性 | 测量结果与真值的接近程度 | 误差术语 |
| 精密度 | 重复测量结果之间的一致程度 | 误差术语 |
| 分辨率 | 设备能显示的最小单位 | 与精密度区分 |
| 效度 | 测量是否测到了它声称要测的东西 | 内容/效标/构想效度 |
| 信度 | 测量结果的一致性 | 内部一致性/重测/评定者间 |
| 重复性 | 相同条件下重复测量的接近程度 | 设备/流程稳定性 |
| 再现性 | 改变条件后测量结果的接近程度 | 多中心/多设备可比性 |
| 估计目标 | 人群、终点、伴随事件处理、汇总指标 | 10.3.1 |
| 伴随事件 | 治疗开始后、影响终点观察或解释的事件 | 数字不依从/缺失 |
| 数字生物标志物 | 客观测量的生理/病理特征 | 10.3.2 |
| eCOA | 电子临床结局评估 | PRO/ObsRO/ClinRO/PerfO |
| COU | 使用背景 | 监管资格认定 |
| DDT | 药物开发工具 | 资格认定/ISTAND |
| 替代终点 | 预测临床获益但不直接测量获益的终点 | 加速批准 |
| 去中心化试验 | 尽量减少现场访视的试验模式 | 10.3.2 |
| 混合采集 | 设备与纸质等不同方式混用 | 可比性/敏感性分析 |
| EDC | 电子数据采集系统 | 数据流 |
| UAT | 用户验收测试 | 集成时间表 |
| IRB/EC | 机构审查委员会/伦理委员会 | 本地监管 |
| MAR / MNAR | 随机缺失 / 非随机缺失 | 缺失机制教学补充 |
| delta 调整 | 对缺失值加一个偏移做敏感性分析 | MNAR 的探测 |

## 10.1　数字测量与终点

### 10.1.1　测量、表征与临床意义

原书先给测量下定义：**测量是把数字与物理量、现象关联起来的过程**（印刷 174）。测量可以只靠人的感官，也可以借助仪器和系统；数字测量系统还会做计算处理，把信号转换成数字。测量性能受两类因素影响：

- **内在因素**：分辨率、精密度、漂移（drift）、滞后（hysteresis）等系统特性；
- **外在因素**：噪声、干扰、人为差错等会遮蔽或改变信号的因素。

测量理论的三个支柱是**表征、误差、唯一性**。放到临床试验里：

**表征（representation）** 问的是：这个数字测量能不能代表有临床意义的终点？原书强调，终点要反映患者「感觉如何、功能如何、生存如何」，并且要符合研究目标与监管层级。主要终点通常应是有公认标准、有早期研究或文献支持的、经过验证的可靠测量；**新型数字测量，或用新设备采集的常规测量，未必适合在关键性试验中直接做主要终点**。它更常见的起点是探索性终点、次要终点或支持性证据。

一个实用的层级：

| 层级 | 例子 | 数字测量的常见角色 |
|---|---|---|
| 主要终点 | 总生存、确认的 ORR、 validated PRO | 需要最强验证与监管认同；新数字测量通常不直接上 |
| 关键次要终点 | 症状改善、功能评分 | 已有一定验证，需预设 COU 与分析 |
| 探索性终点 | 步数、睡眠、连续活动监测 | 探索信号、生成假设；验证要求较低但也不能随意 |
| 辅助/监测 | 心率、依从性、设备状态 | 运营/安全监测，不一定进入疗效估计 |

> **不要把「测得到」当成「可以当终点」。** 设备能输出一个数，只说明它是测量；要成为终点，还要回答「这个数对应患者的感受/功能/生存吗」「变化多少算有意义」「在什么人群、什么使用背景下成立」。

### 10.1.2　误差：准确、精密、有效、可靠、可重复、可再现

原书用一整节厘清这些常被混用的词（印刷 175–176）。先把最容易被混淆的三组分开：

| 术语 | 定义 | 关键问题 | 与谁不同 |
|---|---|---|---|
| 准确性（accuracy） | 测量结果与真值（参考值/金标准）的接近程度 | 离靶心有多远？ | 与精密度不同；准确性是定性概念 |
| 精密度（precision） | 重复测量结果之间的一致程度，与真值无关 | 点聚得紧不紧？ | 与分辨率不同 |
| 分辨率（resolution） | 设备能显示的最小测量单位 | 最小能分辨多少？ | 分辨率高不等于精密度高 |
| 效度（validity） | 测量是否测到了它声称测的东西 | 测的是不是我们想要的？ | 与信度不同 |
| 信度（reliability） | 测量过程的一致程度 | 重复起来稳不稳？ | 稳定不等于有效 |
| 重复性（repeatability） | 相同条件（程序、观察者、仪器、地点、时间）下重复测量的接近程度 | 同条件稳不稳？ | 与再现性不同 |
| 再现性（reproducibility） | 改变条件（原理、方法、观察者、仪器、参考标准、地点、时间）后测量结果的接近程度 | 换条件还稳不稳？ | 多中心/多设备的关键 |

**效度的三个方面**：

- **内容效度（content validity）**：所期望的概念是否被测量覆盖；常含主观判断。
- **效标效度（criterion validity）**：测量能否反映实际表现、预测未来表现、区分有/无某特征；以实证为基础。
- **构想效度（construct validity）**：测量捕捉的概念基础是否成立；通常在没有现成金标准时使用。

**信度的三种表现**：

- **内部一致性信度**：同一量表内部条目之间的一致性；
- **重测信度**：同一对象、同一条件、隔一段时间重复测量的稳定性；
- **评定者间信度**：不同评定者对同一对象评分的一致性。

> **最容易考的区分**：一台设备可以**很精密但不准确**（点聚得很紧，但整体偏离靶心），也可以**平均很准但不精密**（点围着靶心散开）。效度回答「测的是不是对的东西」，信度回答「测得稳不稳」；一个量表可以很稳定地测错东西。分辨率只是「能显示到多细」，不代表测量误差小。

```html
<div class="viz" data-viz id="viz-10-accuracy">
  <div class="viz-head">
    <p class="viz-title">图 10.1（本讲）　准确与精密不是一回事</p>
    <p class="viz-sub">对应原书图 10.1（印刷 176）的概念。拖动「系统偏差」和「随机波动」，看 24 个测量点相对靶心的位置；右栏给出偏差、波动、平均径向误差与判定。数值为教学示意，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v10-bias">系统偏差 bias：<span id="v10-bias-val">0.60</span></label>
        <input id="v10-bias" type="range" min="-1" max="1" step="0.01" value="0.60">
      </div>
      <div class="ctl">
        <label for="v10-spread">随机波动 spread：<span id="v10-spread-val">0.15</span></label>
        <input id="v10-spread" type="range" min="0" max="1" step="0.01" value="0.15">
      </div>
    </div>
    <svg id="v10-target-svg" viewBox="0 0 800 370" style="width:100%;height:auto;display:block"></svg>
    <div class="viz-readout prose" id="v10-acc-readout"></div>
  </div>
</div>
<script>
(function () {
  var NS = "http://www.w3.org/2000/svg";
  function el(tag, attrs, parent) {
    var e = document.createElementNS(NS, tag);
    attrs = attrs || {};
    for (var k in attrs) {
      if (k === "text") e.textContent = attrs[k];
      else e.setAttribute(k, attrs[k]);
    }
    if (parent) parent.appendChild(e);
    return e;
  }
  function hash(n) {
    var x = Math.sin(n * 127.1 + 311.7) * 43758.5453;
    return x - Math.floor(x);
  }
  var Z = [];
  for (var i = 0; i < 24; i++) {
    var u1 = Math.max(1e-6, hash(i + 1));
    var u2 = hash(i + 37);
    var r = Math.sqrt(-2 * Math.log(u1));
    Z.push([r * Math.cos(2 * Math.PI * u2), r * Math.sin(2 * Math.PI * u2)]);
  }
  function init() {
    var host = document.getElementById("viz-10-accuracy");
    if (!host) return;
    var svg = document.getElementById("v10-target-svg");
    var biasIn = document.getElementById("v10-bias");
    var spreadIn = document.getElementById("v10-spread");
    var biasVal = document.getElementById("v10-bias-val");
    var spreadVal = document.getElementById("v10-spread-val");
    var read = document.getElementById("v10-acc-readout");
    function draw() {
      var bias = +biasIn.value, spread = +spreadIn.value;
      biasVal.textContent = bias.toFixed(2);
      spreadVal.textContent = spread.toFixed(2);
      svg.innerHTML = "";
      var g = el("g", {}, svg);
      var cx = 235, cy = 185, R = 132;
      // 靶环
      [R, R * 0.67, R * 0.33].forEach(function (r, idx) {
        el("circle", { cx: cx, cy: cy, r: r, fill: idx === 0 ? "var(--surface-2)" : "none",
                       stroke: "var(--line-strong)", "stroke-width": idx === 0 ? 1.4 : 1 }, g);
      });
      el("line", { x1: cx - R, y1: cy, x2: cx + R, y2: cy, stroke: "var(--line)", "stroke-width": 1 }, g);
      el("line", { x1: cx, y1: cy - R, x2: cx, y2: cy + R, stroke: "var(--line)", "stroke-width": 1 }, g);
      el("circle", { cx: cx, cy: cy, r: 3, fill: "var(--ink-3)" }, g);
      el("text", { x: cx, y: cy + R + 22, "text-anchor": "middle", "font-size": 11,
                   fill: "var(--ink-3)", text: "靶心 = 真值/参考值" }, g);
      // 24 个测量点
      var sx = 0, sy = 0, err = 0;
      for (var i = 0; i < Z.length; i++) {
        var dx = bias + spread * Z[i][0];
        var dy = spread * Z[i][1];
        sx += dx; sy += dy;
        err += Math.sqrt(dx * dx + dy * dy);
        var px = cx + dx * 105, py = cy + dy * 105;
        el("circle", { cx: px, cy: py, r: 4.2, fill: "var(--series-1)", opacity: 0.85 }, g);
      }
      var meanErr = err / Z.length;
      var sdX = 0, sdY = 0;
      for (var j = 0; j < Z.length; j++) {
        var ex = (bias + spread * Z[j][0]) - bias;
        var ey = spread * Z[j][1];
        sdX += ex * ex; sdY += ey * ey;
      }
      sdX = Math.sqrt(sdX / Z.length); sdY = Math.sqrt(sdY / Z.length);
      var acc = Math.abs(bias) <= 0.15;
      var prec = spread <= 0.25;
      var cls = acc && prec ? "准确且精密" :
                (!acc && prec) ? "精密，但有系统偏差（不准确）" :
                (acc && !prec) ? "平均接近靶心，但分散（不精密）" :
                "既不准确也不精密";
      // 右栏文字
      var tx = 470;
      el("text", { x: tx, y: 76, "font-size": 14, fill: "var(--ink-2)", text: "系统偏差 bias" }, g);
      el("text", { x: tx, y: 102, "font-size": 22, "font-weight": 650,
                   fill: "var(--ink-1)", "font-family": "ui-monospace, Menlo, monospace",
                   text: (bias >= 0 ? "+" : "") + bias.toFixed(2) }, g);
      el("text", { x: tx, y: 146, "font-size": 14, fill: "var(--ink-2)", text: "随机波动 spread" }, g);
      el("text", { x: tx, y: 172, "font-size": 22, "font-weight": 650,
                   fill: "var(--ink-1)", "font-family": "ui-monospace, Menlo, monospace",
                   text: spread.toFixed(2) }, g);
      el("text", { x: tx, y: 216, "font-size": 14, fill: "var(--ink-2)", text: "平均径向误差（教学量化）" }, g);
      el("text", { x: tx, y: 242, "font-size": 20, "font-weight": 650,
                   fill: "var(--ink-1)", "font-family": "ui-monospace, Menlo, monospace",
                   text: meanErr.toFixed(2) }, g);
      el("text", { x: tx, y: 292, "font-size": 16, "font-weight": 650,
                   fill: "var(--series-1)", text: cls }, g);
      el("text", { x: tx, y: 322, "font-size": 12, fill: "var(--ink-3)",
                   text: "判定阈值 0.15 / 0.25 为教学设定" }, g);
      read.innerHTML = "<b>读法。</b> 当前设定是 <b>bias=" + bias.toFixed(2) +
        "、spread=" + spread.toFixed(2) + "</b>；24 个点的平均径向误差约 <b>" +
        meanErr.toFixed(2) + "</b>，水平方向标准差约 <b>" + sdX.toFixed(2) +
        "</b>、垂直方向约 <b>" + sdY.toFixed(2) + "</b>。结论：<b>" + cls +
        "</b>。把 bias 拖到 0、spread 拖到 0.15，是「准确且精密」；把 bias 拖到 0.6、spread 保持 0.15，是「精密但不准确」；把 bias 拖回 0、spread 拉到 0.7，是「平均接近靶心但不精密」。<br><b>注意：</b>准确性在原书里是定性概念，这里的「平均径向误差」只是教学量化；分辨率不在本图控制范围内——设备能显示 0.01 不等于误差只有 0.01。";
      if (window.Cases && window.Cases.typeset) window.Cases.typeset(host);
    }
    [biasIn, spreadIn].forEach(function (s) { s.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 10.1 读法**：先把 bias 拖到 0.6、spread 拖到 0.15，点聚在靶心右上方——「精密但不准确」；再把 bias 拖回 0、spread 拉到 0.7，点围着靶心散开——「平均准确但不精密」。原书图 10.1 用四个靶心表达同样的四象限；本讲把它做成可调参数，是为了让你看到「准确」与「精密」可以独立变化。

原书图 10.2（印刷 176）用三个重叠的椭圆表示 **validity/accuracy**、**reliability/precision** 与 **reproducibility** 的关系：三者有重叠，但 fit-for-purpose 需要同时满足。本讲不重绘该图，读法是：

- 效度/准确性：测的是不是对的东西、离真值近不近；
- 信度/精密度：重复起来稳不稳、点聚不聚；
- 再现性：换设备、换中心、换操作者、换时间后还稳不稳。

**fit-for-purpose** 的最低要求：对预定使用背景（COU）而言，**准确/有效、精密/可靠、可再现**，并有严格的验证过程。一个设备「有 FDA 批准」只说明它在某个用途上被审查过，不等于它对你这项研究的终点、人群、佩戴方式、分析流程都 fit-for-purpose。

### 10.1.3　唯一性：估计目标与采集方式

**唯一性（uniqueness）** 问的是：在所关注的对象上，所选的表征是不是唯一可行的？在临床研究里，这直接指向**估计目标（estimand）**——推断的目标（印刷 176）。同一个治疗效应可以用生存获益、所关注的不良事件、生活质量等不同方式量化；选择哪一种，会改变研究设计、数据采集和分析。

原书举了一个很具体的例子：PRO-CTCAE 的条目汇总，用**配发设备版**和**纸质版**采集，可能影响同一问卷在患者内或患者间的可比性或等价性。如果研究通常不推荐混合采集，但执行中又难免出现偏离，就需要评估被「污染」数据的可比性，并做敏感性分析。这个例子说明：**测量方式的改变不是中性的技术细节，它可能改变估计目标的解释**。

> **把 10.1 压成一句话**：数字测量要能成为终点，必须同时回答「代表什么（representation）」「误差多大（error）」「是不是唯一的可行表征（uniqueness）」。三个问题任何一个答不清，后面的运营和统计都只是在放大一个未定义的目标。

## 10.2　运营与监管考量

### 10.2.1　设备纳入：价值与可行性

供应商遴选之后，通常有一堆数字工具可选。原书说，影响纳入决策的两大因素是**附加价值**与**执行可行性**（印刷 177）。

**价值**取决于研究目标与科学问题：

- 这种新测量相对于「不测量」或「传统测量」提供了什么附加价值？
- 能否对照基准或既有终点做验证？
- 作为关键终点还是探索性终点，需要什么层次的证据？

**可行性**则是多维的，而且会随阶段变化：

- 规划期可能看「现有技术能力 + 患者接受度」；
- 执行期一旦变「现实」，预算、集成多个工具的时间表、患者维护多个设备的负担、数据集成限制会成为主导；
- 项目的战略优先级与研究层面支持也是动态的。

原书图 10.3（印刷 177）用两个 2×2 的「价值—可行性」平面表示这种变化：左侧是研究启动前的预期，右侧是执行中的实际。下面的交互图把它做成可操作的组合：拖动可行性门槛，切换「启动前/执行中」，看哪些设备落在低可行区域。

```html
<div class="viz" data-viz id="viz-10-portfolio">
  <div class="viz-head">
    <p class="viz-title">图 10.2（本讲）　设备纳入的价值–可行性组合</p>
    <p class="viz-sub">对应原书图 10.3（印刷 177）的假想示例。横轴为执行可行性，纵轴为附加价值；切换启动前/执行中，看哪些设备因预算、时间表、患者负担、数据集成而移到低可行区。坐标为本讲教学假想，不是原书数值。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v10-phase">阶段</label>
        <select id="v10-phase">
          <option value="before">研究启动前（预期）</option>
          <option value="after">研究执行中（现实）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v10-thr">可行性门槛：<span id="v10-thr-val">4.0</span></label>
        <input id="v10-thr" type="range" min="0" max="10" step="0.5" value="4">
      </div>
    </div>
    <div id="v10-port" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v10-port-readout"></div>
  </div>
</div>
<script>
(function () {
  var DATA = {
    before: [
      { name: "eDiary", v: 8, f: 7 },
      { name: "可穿戴活动", v: 7, f: 8 },
      { name: "ECG 贴片", v: 9, f: 5 },
      { name: "eConsent", v: 6, f: 6 },
      { name: "TeleVisit", v: 7, f: 5 },
      { name: "现场影像", v: 9, f: 3 }
    ],
    after: [
      { name: "eDiary", v: 8, f: 5 },
      { name: "可穿戴活动", v: 7, f: 4 },
      { name: "ECG 贴片", v: 9, f: 3 },
      { name: "eConsent", v: 6, f: 4 },
      { name: "TeleVisit", v: 7, f: 2 },
      { name: "现场影像", v: 9, f: 3 }
    ]
  };
  function init() {
    var host = document.getElementById("viz-10-portfolio");
    var canvas = document.getElementById("v10-port");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var phaseSel = document.getElementById("v10-phase");
    var thr = document.getElementById("v10-thr");
    var thrVal = document.getElementById("v10-thr-val");
    var read = document.getElementById("v10-port-readout");
    function draw() {
      var phase = phaseSel.value;
      var list = DATA[phase];
      var t = +thr.value;
      thrVal.textContent = t.toFixed(1);
      var chart = new C.Chart(canvas, {
        height: 340,
        margin: { top: 20, right: 22, bottom: 52, left: 60 },
        xDomain: [0, 10], yDomain: [0, 10],
        xTickValues: [0, 2, 4, 6, 8, 10],
        yTickValues: [0, 2, 4, 6, 8, 10],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); },
        xLabel: "执行可行性 →",
        yLabel: "附加价值 →"
      }).setScales([], []).axes();
      chart.vline(5, { color: "var(--line-strong)", dash: "4 4" });
      chart.hline(5, { color: "var(--line-strong)", dash: "4 4" });
      chart.text(chart.x(9.7), chart.y(9.5), "高价值 / 高可行", { anchor: "end", size: 10, color: "var(--ink-3)" });
      chart.text(chart.x(0.3), chart.y(9.5), "高价值 / 低可行", { size: 10, color: "var(--ink-3)" });
      chart.text(chart.x(9.7), chart.y(0.6), "低价值 / 高可行", { anchor: "end", size: 10, color: "var(--ink-3)" });
      chart.text(chart.x(0.3), chart.y(0.6), "低价值 / 低可行", { size: 10, color: "var(--ink-3)" });
      list.forEach(function (d, i) {
        var keep = (d.v >= 8.5) || (d.v >= 6 && d.f >= t);
        var color = keep ? "var(--series-1)" : "var(--line-strong)";
        chart.dots([[d.f, d.v]], { color: color, r: 6 });
        chart.text(chart.x(d.f) + 9, chart.y(d.v) + (i % 2 ? 12 : -10),
                   d.name + " (" + d.f + ", " + d.v + ")",
                   { size: 10, color: keep ? "var(--ink-1)" : "var(--ink-3)" });
      });
      var kept = list.filter(function (d) { return (d.v >= 8.5) || (d.v >= 6 && d.f >= t); });
      var drop = list.filter(function (d) { return !((d.v >= 8.5) || (d.v >= 6 && d.f >= t)); });
      read.innerHTML = "<b>" + (phase === "before" ? "启动前" : "执行中") +
        "，可行性门槛 = " + t.toFixed(1) + "。</b> 教学规则：价值≥8.5 的高价值工具保留；否则价值≥6 且可行性≥门槛。当前保留：<b>" +
        (kept.length ? kept.map(function (d) { return d.name; }).join("、") : "无") +
        "</b>；需重新评估：<b>" + (drop.length ? drop.map(function (d) { return d.name; }).join("、") : "无") +
        "</b>。从启动前到执行中，eDiary、可穿戴、ECG、eConsent、TeleVisit 的可行性都下调（预算、时间表、患者负担、数据集成）；TeleVisit 在执行中跌破门槛。原书的原则不是「可行性低就一刀切」：<b>高价值工具可以容忍更高的成本与时间表，低价值工具只保留最省事者</b>；这里的阈值只是教学演示。";
    }
    phaseSel.addEventListener("change", draw);
    thr.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 10.2 读法**：先切到「启动前」，多数工具落在高可行区；再切到「执行中」，看 TeleVisit 和 ECG 贴片向左移动。把门槛从 4 拉到 6，观察哪些工具被标灰。注意这不是原书图 10.3 的精确坐标：原书只给假想示例的方向，本讲给的是教学坐标，用来练习「价值高可以容忍低可行、价值低只要最省事」的判断。

### 10.2.2　本地标准与监管考量

全球试验的运营能力，很大程度上取决于**适应本地标准与法规的敏捷性**（印刷 178）：

- **标准治疗差异**：同一个不良事件的处理在不同地区可能不同，影响数字工具、知情同意、培训材料、eDiary 规格；
- **eConsent**：某些国家对数字工具有限制，电子知情同意未必可行；
- **地区功能限制**：原书举例，截至写作时，使用 iPhone 的 TeleVisit 因 Apple 原生 CallKit 功能限制无法在中国实际交付；如果中国是关键入组中心，要准备入组后备方案或替代知情同意程序，方案语言要足够灵活；
- **IRB/EC 熟悉度**：审阅者不熟悉数字方案时，审批可能因额外问题而延长；
- **本地专家与供应商覆盖**：让本地专家参与审阅，要求供应商提供在所有目标国家经过审查、范围与可行性都清楚的方案；
- **监管格局**：预先规划、持续跟踪，不要等执行阶段才发现某国不能用。

> **时效性提醒**：CallKit/TeleVisit 是一个地区与时间相关的例子，不能当永久事实；监管指南也在更新。写方案前查最新官方文件，并把「本地是否可用」作为可验证假设写进运营计划。

### 10.2.3　集成过程

#### 时间表

原书列出了一些具体的运营时间（印刷 178–179）：

| 环节 | 原书信息 | 对时间表的影响 |
|---|---|---|
| 数字内容翻译 | 12–14 周，复杂度增加时更长 | 多语言站点启动的前置关键路径 |
| 应用审批 | 首次发往研究中心前 2–3 周获批 | 未批则不能发货/预配置 |
| 需求文档 | 必须在 UAT 之前完成 | UAT 的前置 |
| 用户验收测试（UAT） | 数月或更久 | 常被低估；测试者可能沮丧 |
| IRB/EC 审查 | 对数字方案不熟悉时延长 | 额外问题、补充材料 |
| 方案/数字策略变更 | 牵涉设备规格时，所有受影响环节延迟 | 变更管理成本高 |

> **时间表不是把各环节相加**。翻译、需求文档、UAT、应用审批之间有依赖，也有可并行的部分。R 脚本按「翻译 12–14 周 + 需求文档 4–8 周（教学假设）+ UAT 3–6 个月（教学假设）+ 应用审批 2–3 周」算了一个教学关键路径：顺序约 7–12 个月，部分并行约 6–9 个月。**UAT 3–6 个月与需求文档 4–8 周不是原书数字**，只是把「数月」具体化，方便做计划；真正排期要用供应商与本地团队的估算。

#### 数据流与数据标准

原书用图 10.4/10.5（印刷 179）对比了规划期与执行期的数据流：

| 阶段 | 想象/计划 | 现实/执行 |
|---|---|---|
| 设备到数据 | 多个设备自动上传到集中存储 | 设备设计、研究实施、患者依从性、数据管理现状造成阻碍 |
| 集成 | 自动映射到 EDC，实时监测分析 | eDiary 与 EDC 集成可能因依从性、监测缺口、技术挑战失败 |
| 监测 | 实时、自动 | 可能需要人工核查、清理、回退 |
| 虚拟化 | 远程/被动采集 | 数据保护规则、缺少 EDC 中介、监测盲区 |

原书提醒：在去中心化试验中，远程/被动采集可以从「经由中介」到「完全虚拟」，患者与中心人员的介入可能极少，通常由 EDC 支持的监测与核查可能被省掉；某些地区严格的数据保护规则又增加远程监测的复杂度。因此要**事先明确数据标准目标、虚拟化程度与关键数据流向**，特别是当数据要用于 IND/NDA/BLA 等申报时。

一个实用的数据流清单：

1. 设备原始数据 → 厂商平台 → 申办方数据湖/EDC 的每一步由谁负责？
2. 数据格式、时间戳、单位、设备固件/算法版本是否固定？
3. 映射规则、去重、稽查轨迹、修改记录是否可审计？
4. EDC 集成失败时的回退：手动导入、纸质 backup、中心直接录入？
5. 远程监测的覆盖范围、频率、异常处理与数据保护？
6. 关键终点数据是否依赖「完全虚拟」路径？若是，监测盲区如何补？

#### 设备物流与设计

原书列了几条容易在方案阶段被忽略的物流/设计问题（印刷 180–181）：

- **入组前 vs 入组后配置**：如果设备在入组前就参与研究活动，对数量、事先测试、中心培训的要求更高；
- **应用审批与预配置**：应用通常要在首批发货前 2–3 周获批，以便发货前预配置和测试；
- **备份与供应链**：频繁采集关键数据时，设备故障的容忍度低；要准备备份设备、库存、替代采集方式；例如勒索软件攻击导致系统瘫痪时，可能需要提前交付备份；
- **商业级 vs 医疗级**：同一品牌设备的电池寿命等功能，日常使用与临床研究可能差别很大；
- **电池例子**：智能手表只有 11 小时续航，却要采集日间活动与睡眠；若设计缺陷未在执行前发现，患者会因说明与功能不一致而困惑，文件仓促修订，更新来不及，最终可能既没采到日间活动也没采到睡眠；
- **患者体验**：手腕纤细的患者可能因表盘/表带过大而无法在某些活动中佩戴；问卷开发者要意识到自己的感知局限，向测试者征询措辞的周全性/含糊性；
- **UAT**：脚本要用户友好、少技术术语；理想测试者兼具患者与中心经验；会议可线下启动，设每日沟通节点。

> **电池算术**：11 小时对 24 小时佩戴 = 45.8% 覆盖，缺 13 小时/天；对 16 小时清醒佩戴 = 68.8%，缺 5 小时/天。这些缺失很可能不是随机的（夜间、活动期、充电时），会直接影响睡眠/活动终点的可比性。设备选型时要把「续航 vs 佩戴要求 vs 缺失机制」一起看。

## 10.3　设计与统计学考量

### 10.3.1　研究目标与估计目标

ICH E9(R1) 的估计目标框架在欧盟 2020-07-30 生效、加拿大卫生部 2020-07-21 采纳（印刷 181）。估计目标包括四个成分：

1. **人群（population）**：目标患者群体；
2. **终点（endpoint）**：测量的变量；
3. **伴随事件的处理（intercurrent event strategy）**：治疗开始后、影响终点观察或解释的事件怎么处理；
4. **群体层面汇总（population-level summary）**：如均值差、风险比、生存概率差。

**伴随事件**是治疗开始后发生、要么阻碍观察到终点定义事件、要么影响终点解释的事件。数字工具/去中心化试验会带来额外的伴随事件复杂度：

| 情形 | 是否可能是伴随事件 | 理由 |
|---|---|---|
| 患者病情过重，无法登录 eDiary | 可能是 | 与终点相关，缺失不是随机的 |
| 设备电池耗尽 | 通常不是 | 技术/运营问题，与终点无关（但若电池耗尽与活动水平相关，需具体分析） |
| 设备提供国不支持某种语言 | 通常不是 | 运营/本地化问题 |
| 患者误解完成时限、设备提醒未设置 | 通常不是（但可能影响依从性） | 可通过培训/提醒改善 |
| 评估顺序与其他研究程序调换 | 需具体判断 | 可能影响终点解释 |
| 系统故障后改用纸质并持续使用 | 可能是 | 采集方式改变，影响可比性 |

关键判断：**缺失的原因决定它是不是伴随事件**。如果依从性用「缺失程度」衡量，先要问缺失是「病情重」（与终点相关）还是「电池/语言」（与终点无关）。前者可能需要伴随事件策略或敏感性分析；后者更像运营问题，应通过设备/流程解决。

对无法预见的问题，原书建议：事先规划额外数据采集、回退安排、基于风险的数据监测；对无法预见并有针对性采集的问题，做敏感性分析。

### 10.3.2　数字测量类型与设计考量

原书把大多数数字测量分为两类（印刷 182）：

| 类型 | 定义 | 例子 | 监管/使用 |
|---|---|---|---|
| 数字生物标志物（digital biomarker） | 客观测量的生理/病理/解剖特征或治疗反应指标 | 活动监测、心率、步态、影像算法 | 按 BEST 用途分类：诊断、监测、药效学/反应、预测、预后、安全性、易感性/风险 |
| eCOA | 患者症状、整体精神状态、疾病对功能影响的电子测量 | ePRO、ObsRO、ClinRO、PerfO | 按报告来源分类；需验证量表与采集方式 |

COA 的四种来源：

- **PRO**：患者自己报告；
- **ObsRO**：观察者（如照护者）报告；
- **ClinRO**：临床医生报告；
- **PerfO**：患者完成某项任务的表现（如步行测试）。

**监管路径**（印刷 182–183）：

1. **资格认定程序**：生物标志物/COA 资格认定、DDT 资格认定；一旦在某个 COU 下认定，可在任何药物开发项目中公开使用，通常纳入 IND/NDA/BLA 无需 FDA 重新确认适用性；
2. **药品审批过程**：未资格认定的 DDT 仍可基于科学论证与监管协议用于申报；但需要早期沟通，尤其是关键但未认定的工具；
3. **ISTAND 试点**（2021-02）：促进现有 DDT 资格认定范围之外的新型工具，包括远程/去中心化试验和数字健康技术。

> **不要把「数字」当成「新类别」**。数字生物标志物仍是生物标志物，eCOA 仍是 COA；监管路径、验证要求、COU 逻辑没有因为「数字」而消失。设备只是采集方式，终点仍然是终点。

**测量类型 vs 去中心化程度**（印刷 183–184）：

- 皮肤科应答生物标志物：可能用足够分辨率的笔记本电脑摄像头，支持关键评估，研究可更去中心化；
- 需要 CT/MRI 的影像评估：应在现场或具备设备的本地诊所完成，研究最多是混合设计；
- 单次 12 导联 ECG：已有 FDA 放行的患者用 App 或便携设备；若成本可控，不必仅为 ECG 让患者到现场。

原书图 10.6（印刷 184）用「去中心化程度 × 患者/中心参与程度」的矩阵展示数据采集模式。下面的交互矩阵是教学重绘：点击单元格看例子与注意事项。

```html
<div class="viz" data-viz id="viz-10-matrix">
  <div class="viz-head">
    <p class="viz-title">图 10.3（本讲）　去中心化程度 × 参与方式</p>
    <p class="viz-sub">对应原书图 10.6（印刷 184）的概念矩阵。纵轴是去中心化程度（传统/混合/完全去中心化），横轴是患者/中心参与方式（被动到现场）。点击单元格查看教学示例；原书只给图标示例，本讲的文字说明为教学补充。</p>
  </div>
  <div class="viz-body">
    <div id="v10-matrix-grid" style="display:grid;grid-template-columns:92px repeat(5,minmax(104px,1fr));gap:6px;overflow-x:auto;min-width:640px"></div>
    <div class="viz-readout prose" id="v10-matrix-readout"></div>
  </div>
</div>
<script>
(function () {
  var ROWS = [
    { key: "trad", label: "传统" },
    { key: "hybrid", label: "混合" },
    { key: "full", label: "完全去中心化" }
  ];
  var COLS = [
    { key: "passive", label: "被动" },
    { key: "semi", label: "半被动" },
    { key: "tele", label: "远程访视" },
    { key: "local", label: "本地/居家" },
    { key: "site", label: "现场" }
  ];
  var CELLS = {
    "trad|passive": "植入式/可穿戴被动监测，但仍以现场随访为主；适合作为辅助或探索性测量。",
    "trad|semi": "eDiary/ePRO 在家填写，现场访视仍是主要节点；要评估设备与纸质版的可比性。",
    "trad|tele": "远程视频问诊，但影像、采血等关键程序仍需现场；属于混合模式。",
    "trad|local": "本地诊所或上门护理完成采样，研究中心负责协调与监查。",
    "trad|site": "CT/MRI、实验室、现场评估；数字工具只做辅助记录。",
    "hybrid|passive": "可穿戴设备远程采集，关键影像/评估在现场；数据流要能合并两类来源。",
    "hybrid|semi": "eDiary + 定期现场访视；混合采集方式需要预先评估可比性与敏感性。",
    "hybrid|tele": "远程访视 + 本地检查；要准备本地应急与设备/样本物流。",
    "hybrid|local": "居家护理/本地诊所 + 远程监查；数据标准与责任边界要写清。",
    "hybrid|site": "以现场为主，部分远程随访；最常见的混合设计。",
    "full|passive": "智能手表/贴片全程被动采集；电池、佩戴、参照系、数据聚合是关键。",
    "full|semi": "eCOA/eDiary 远程填写；提醒、依从性、语言与设备可用性是关键。",
    "full|tele": "全程远程访视；需本地应急、药物配送、远程监测与数据保护。",
    "full|local": "本地/居家医疗支持；适合行动不便或偏远人群。",
    "full|site": "完全去中心化通常不需要现场；若必须现场，说明这是混合设计而非完全去中心化。"
  };
  function init() {
    var host = document.getElementById("v10-matrix-grid");
    if (!host) return;
    var read = document.getElementById("v10-matrix-readout");
    host.innerHTML = "";
    var corner = document.createElement("div");
    corner.textContent = "去中心化 \\ 参与";
    corner.style.cssText = "font-size:.72rem;color:var(--ink-3);display:flex;align-items:center;padding:4px";
    host.appendChild(corner);
    COLS.forEach(function (c) {
      var h = document.createElement("div");
      h.textContent = c.label;
      h.style.cssText = "font-size:.75rem;font-weight:650;text-align:center;padding:6px;background:var(--surface-2);border-radius:8px";
      host.appendChild(h);
    });
    ROWS.forEach(function (r) {
      var rh = document.createElement("div");
      rh.textContent = r.label;
      rh.style.cssText = "font-size:.75rem;font-weight:650;display:flex;align-items:center;padding:4px";
      host.appendChild(rh);
      COLS.forEach(function (c) {
        var b = document.createElement("button");
        b.type = "button";
        b.textContent = CELLS[r.key + "|" + c.key];
        b.style.cssText = "border:1px solid var(--line);background:var(--surface-2);border-radius:8px;padding:7px;font-size:.68rem;line-height:1.35;text-align:left;cursor:pointer;color:var(--ink-2);min-height:58px";
        b.addEventListener("click", function () {
          host.querySelectorAll("button").forEach(function (x) {
            x.style.borderColor = "var(--line)";
            x.style.boxShadow = "none";
          });
          b.style.borderColor = "var(--accent)";
          b.style.boxShadow = "0 0 0 2px color-mix(in srgb, var(--accent) 18%, transparent)";
          read.innerHTML = "<b>" + r.label + " × " + c.label + "。</b> " + CELLS[r.key + "|" + c.key] +
            " <span class='muted'>（教学示例，不是原书逐格文字；原书图 10.6 用图标表示模式组合。）</span>";
        });
        host.appendChild(b);
      });
    });
    read.innerHTML = "<b>先选一个单元格。</b> 纵轴越往下越去中心化，横轴越往右越依赖患者/中心主动参与或现场资源。读矩阵时问三件事：<b>数据从哪来、患者要做什么、现场还缺什么</b>。完全去中心化不是「所有格子都能被动采集」；影像、采血、体格检查仍可能需要本地/现场支持。";
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 10.3 读法**：从左上到右下，患者/中心参与程度增加；从上到下，去中心化程度增加。完全去中心化 × 被动（智能手表）看起来最「省事」，但电池、佩戴、参照系、聚合都会变成统计问题；完全去中心化 × 现场通常不成立，若出现就说明是混合设计。原书图 10.6 用的是图标，本讲用文字矩阵，目的是练习「数据来源—患者动作—现场资源」三问。

**替代终点**（印刷 184–185）：

| 类型 | 证据要求 | 监管含义 |
|---|---|---|
| 已验证替代终点（validated surrogate） | 随机试验数据 + 明确的流行病学/病理生理/治疗机制 | 可支持常规批准 |
| 合理可能替代终点（reasonably likely surrogate） | 强科学依据，但数据不足以证明已验证 | 更可能支持加速批准 |
| 候选替代终点（candidate surrogate） | 还在研究，证据不足 | 通常用于探索/研究 |

数字测量中，**应答生物标志物与预测生物标志物的数字化版本**最有潜力作为合理可能替代终点，用于高度未满足需求的疾病领域；但「有潜力」不等于「已验证」。替代终点的统计评价与报告仍是活跃研究话题。

### 10.3.3　统计学考量

数字测量常来自「黑箱」或经计算机算法预处理（印刷 184–185）。这带来几类统计问题：

1. **数据生成机制不透明**：设备如何采样、滤波、聚合、校准？算法版本是多少？不同固件/不同平台是否可比？
2. **参照系与聚合**：体动记录仪采集三维时间序列，每台设备有自己的参照系，可在不同时间分辨率上聚合；跨患者比较需要统一佩戴方式、聚合规则、坐标系。
3. **设备选项**：Bring-Your-Own Device（患者自带）vs 统一配发设备；前者方便但引入设备异质性，后者一致但物流成本高。
4. **终点定义**：以体动数据为例，如何把某个时间区间标为「活动」？如何把患者分类为「活动」？输入原始加速度计数据还是步数等汇总？跨患者异质性怎么处理？结论在个体层面还是人群层面？现有方法未必有直接答案。
5. **分析方法要改**：传统试验的分析方法可能不适用于高维、纵向、异质、缺失的数字数据；需要新方法、验证与敏感性分析。
6. **AI/ML**：当研究问题偏预测而非解释时，AI/ML 作用增强；原书引用 Benjamens et al. (2020) 回顾 2016–2020 年获 FDA 批准的 29 项 AI/ML 医疗技术，覆盖放射/肿瘤（乳腺、肝、肺癌诊断）与神经（睡眠、卒中、颅内出血分诊、脑 MRI 判读）等。预测性能不等于可解释性或因果效应。
7. **数据共享与平台**：云计算、语义网/Linked Open Data、区块链等可提高数据共享与整合效率，但也带来隐私、治理、互操作与验证问题。

### 10.3.4　教学补充：缺失机制与估计目标

原书没有给出数字工具缺失的数值模拟；本讲补一个**明确标注的教学模拟**，把 10.3.1 的判断落到数量上。设定：

- 两个治疗组，每组 200 人；连续终点 $Y$，对照均值 0、治疗均值 −0.3（越低越好），真实获益 = 对照−治疗 = 0.30；
- 场景 A（设备相关）：缺失概率 20%，与 $Y$ 无关（MCAR）；
- 场景 B（健康相关）：缺失概率 $p=\operatorname{logit}^{-1}(-1.4+1.2Y)$，$Y$ 越高（越差）越容易漏填（MNAR）；
- 比较：完整病例（complete case）、20 次多重插补（MI，假设 MAR）、delta 调整（对缺失值加 0.5 或 1.0）。

R 脚本 500 次重复的结果（教学模拟，不是原书数据）：

| 场景 | 缺失率（对照/治疗） | 真实获益 | 完整病例 | MI | delta 0.5 | delta 1.0 |
|---|---|---:|---:|---:|---:|---:|
| A 设备相关 | 19.7% / 19.9% | 0.300 | 0.296 | 0.296 | 0.296 | 0.295 |
| B 健康相关 | 25.2% / 19.8% | 0.303 | 0.253 | 0.254 | 0.280 | 0.307 |

读法：

- 设备相关、与终点无关的缺失：完整病例近似无偏，主要损失是精度；这类缺失更像运营问题，不应轻易当成伴随事件。
- 健康相关、与终点相关的缺失：完整病例低估获益约 0.05（约 17%）；常规 MI 假设 MAR，不能修复 MNAR，结果仍约 0.254；delta 调整从 0.280 到 0.307，给出敏感性范围。
- 因此「缺失原因」不是伦理/运营的附属问题，它直接决定估计目标能否成立、主分析是否可信。

**混合采集方式的代数**：若纸质版对评分加 0.20，对照 10% 用纸质、治疗 40% 用纸质，则朴素混合估计约 0.240，而真实获益 0.300，偏倚 −0.060。两组纸质比例相同，偏倚相消但方差增大；比例不同则直接偏倚治疗效应。原书的建议是混合方式通常不推荐；若不可避免，评估可比性并做敏感性分析。

## 10.4　讨论

原书讨论（印刷 185–186）强调：数字健康技术会越来越普遍；要成功设计与实施，必须策略性安排运营、紧跟全球监管；随着数据与经验积累，会有更多证据支持数字终点的监管使用。

**伦理考量**（印刷 185–186）：《贝尔蒙报告》的三项原则——

- **尊重人格（respect for persons）**：知情同意，患者有权选择什么发生/不发生；
- **行善（beneficence）**：最大化益处、最小化伤害；
- **公正（justice）**：公平分配负担与获益。

数字测量让知情同意更复杂：哪些内容算充分且可理解（数据隐私协议清单、多个设备的功能说明）？哪些决定算自愿（黑箱 AI 辅助设备的被动数据采集、临床数据聚合与疾病管理）？这些都需要在方案与伦理审查中明确。

原书举的数字健康项目例子：

- Alzheimer’s Drug Discovery Foundation 2018 年 7 月启动 Diagnostics Accelerator，加速阿尔茨海默病及相关痴呆的生物标志物开发；
- 2019 年肺癌治疗重点研究资助项目支持 Rendle 与 Takvorian 评估 AI 聊天机器人对口服靶向治疗依从性的影响；
- Brigham and Women’s Hospital 开发 imPROvE 乳腺癌照护患者报告结局系统；
- Memorial Sloan-Kettering 开发 MyMSK Recovery Tracker；
- Northwestern University 2020 年 8 月获 NIMH 资助推进数字心理健康研究。

这些例子说明：数字工具的价值不只在「远程」，还在**更频繁、更真实世界、更以患者为中心的数据**；但每一个新用途都要重新回答测量、运营、统计与伦理问题。

## 章节回顾

| 问题 | 本章的框架 | 关键判断 |
|---|---|---|
| 数字设备测到一个数，能不能当终点？ | 表征/误差/唯一性 | 临床意义、验证、COU；新测量通常先做探索/次要 |
| 设备很准，为什么还不能用？ | 准确性 vs 精密度 vs 分辨率 vs 效度/信度 | 准 ≠ 稳 ≠ 有效；fit-for-purpose 要三者兼备 |
| 设备选型看什么？ | 附加价值 × 执行可行性 | 启动后可行性会变；高价值可容忍低可行，低价值只要最省事 |
| 全球试验为什么会被本地法规卡住？ | 本地标准、eConsent、地区功能限制、IRB/EC | 预规划、备份方案、本地专家、供应商覆盖 |
| 为什么数据不能自动进 EDC？ | 规划期 vs 执行期数据流 | 设备/依从性/监测/技术限制；回退与人工核查 |
| 患者漏填算不算伴随事件？ | 估计目标 + 缺失原因 | 与终点相关（病情重）可能是；电池/语言通常不是 |
| 数字生物标志物和 eCOA 怎么管？ | BEST、COA 来源、资格认定/审批/ISTAND | 数字不改变监管逻辑；COU 是关键 |
| 去中心化能到什么程度？ | 测量类型 × 参与方式 | 影像/采血/体检仍可能需要本地/现场；完全去中心化不是全能 |
| 体动数据怎么分析？ | 黑箱、参照系、聚合、异质性 | 原始 vs 汇总、个体 vs 人群；现有方法未必够 |
| 伦理上最容易被忽略什么？ | 尊重人格/行善/公正 | 知情同意的充分性、自愿性、隐私与数据治理 |

## 项目复核清单

1. **终点层级是否匹配？** 数字测量是主要、关键次要、探索还是监测？新测量有没有足够的临床意义与验证证据？
2. **fit-for-purpose 证据是否齐全？** 准确性/效度、精密度/信度、再现性、COU、设备版本、算法版本、佩戴/采集规范。
3. **设备纳入是否有价值–可行性记录？** 价值论证、可行性评估、启动后变化、备份方案、成本/时间表。
4. **本地监管是否逐国核对？** eConsent、TeleVisit、数据出境、设备进口、IRB/EC 要求、语言/文化适配。
5. **时间表是否含隐藏关键路径？** 翻译 12–14 周、应用审批 2–3 周前于发货、需求文档先于 UAT、UAT 数月、IRB/EC 额外问题。
6. **数据流是否有回退？** 设备→平台→EDC 每一步责任、格式、映射、稽查轨迹；集成失败时手动/纸质/中心录入方案。
7. **设备物流与设计是否过患者体验？** 入组前/后配置、备份、商业级 vs 医疗级、电池、佩戴、UAT 脚本与测试者。
8. **估计目标是否写明伴随事件策略？** 数字不依从/缺失/混合采集/系统故障如何处理；敏感性分析是否预设。
9. **测量类型与监管路径是否匹配？** 数字生物标志物 vs eCOA；资格认定/审批/ISTAND；COU；替代终点类别。
10. **统计分析与黑箱是否可审计？** 原始 vs 汇总、参照系、聚合、设备异质性、算法版本、AI/ML 验证、数据共享治理。
11. **伦理与知情同意是否覆盖数字特殊性？** 隐私协议、被动采集、AI 辅助、数据聚合、弱势人群。
12. **决策规则是否预先写清？** 什么证据水平支持关键终点？混合采集偏倚多大可接受？缺失/不依从如何处理？

## 练习

<div class="exercise">
<div class="ex-num">练习 10.1　测量、终点与数字终点</div>
<p>用自己的话区分 measurement、endpoint 与 digital endpoint，并各举一个临床试验例子。为什么「设备能测到步数」不等于「步数可以当主要终点」？</p>
<details><summary>展开答案</summary>
<div>
<p>Measurement 是把数字与物理量/现象关联的过程（如设备记录步数）；endpoint 是用于回答研究问题的临床终点（如 6 分钟步行距离变化、症状改善、生存）；digital endpoint 是由数字测量导出、在明确 COU 下定义的终点（如“连续 7 天平均步数相对基线的变化”）。设备能测到步数只说明测量可行；要当主要终点，还要有临床意义、验证证据、监管认同与明确 COU。新数字测量通常先做探索/次要终点。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.2　表征、误差、唯一性</div>
<p>测量理论的三个支柱是什么？各用一句话解释，并说明哪一个最直接对应「估计目标」。</p>
<details><summary>展开答案</summary>
<div>
<p>表征（representation）：所选测量能否代表有临床意义的终点；误差（error）：测量结果与真值/重复测量之间的不确定性；唯一性（uniqueness）：在所关注对象上，所选表征是否唯一可行。唯一性最直接对应 estimand——推断的目标；同一个治疗效应可以用不同方式量化，选择哪一种会改变估计目标。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.3　准确、精密、分辨率</div>
<p>判断下列情形：①点聚得很紧但整体偏离靶心；②点围着靶心散开但平均位置接近靶心；③设备能显示 0.01 但重复测量差 0.5。分别对应准确/精密/分辨率的什么组合？</p>
<details><summary>展开答案</summary>
<div>
<p>①精密但不准确（系统偏差）；②平均准确但不精密（随机波动大）；③分辨率高（能显示 0.01）但精密度差（重复测量差 0.5）。分辨率只是显示/区分的最小单位，不代表误差小；准确性与精密度可以独立变化。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.4　效度与信度</div>
<p>列出效度的三个方面与信度的三种表现。一个量表「每次测都很稳定，但测的不是我们想要的」——它高信度还是高效度？重复性与再现性有什么区别？</p>
<details><summary>展开答案</summary>
<div>
<p>效度：内容效度、效标效度、构想效度；信度：内部一致性、重测信度、评定者间信度。稳定但测错东西 = 高信度、低效度。重复性是相同条件（程序、观察者、仪器、地点、时间）下重复测量的接近程度；再现性是改变条件（原理、方法、观察者、仪器、参考标准、地点、时间）后结果的接近程度。多中心/多设备场景更依赖再现性。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.5　设备纳入的价值–可行性</div>
<p>某设备价值很高（关键终点）但可行性中等；另一个设备价值低（探索性）但可行性很高。按原书原则，应该怎样取舍？为什么「启动前的可行性」不等于「执行中的可行性」？</p>
<details><summary>展开答案</summary>
<div>
<p>高价值工具可以容忍更高的成本与时间表，优先保留并投入资源解决可行性；低价值工具只保留最省事、能采集所需数据点且部署最快的。启动前可行性常按技术能力与患者接受度判断；执行中预算、集成时间表、患者多设备负担、数据集成限制会成为主导，可行性判断会变化。因此要预留调整与回退，不要把启动前的评分当成最终结论。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.6　集成时间表算术</div>
<p>书中给出：翻译 12–14 周、应用审批首批发货前 2–3 周、UAT 数月。若把 UAT 具体化为 3–6 个月、需求文档 4–8 周，顺序执行的关键路径大约多长？哪些环节可以并行？</p>
<details><summary>展开答案</summary>
<div>
<p>翻译 12–14 周 = 2.8–3.2 个月；需求文档 4–8 周 = 0.9–1.8 个月；UAT 3–6 个月；应用审批 0.5–0.7 个月。顺序相加约 7.1–11.8 个月；若需求文档与翻译并行、应用审批在 UAT 末段完成，约 5.8–9.2 个月（数值来自本讲 R 脚本，UAT/需求文档为教学假设）。翻译、需求文档、UAT、审批之间有依赖；应用审批必须在首批发货前完成，不能只看总时长。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.7　数据流的规划 vs 执行</div>
<p>规划期通常想象数据怎样流动？执行期常见哪些阻碍？如果 EDC 集成失败，应该有哪些回退与监测安排？</p>
<details><summary>展开答案</summary>
<div>
<p>规划期想象：多设备自动上传到集中存储，实时监测/分析，按需映射到 EDC。执行期阻碍：设备设计限制、研究实施、患者依从性、数据管理现状、eDiary-EDC 集成失败、数据保护规则、去中心化下缺少中介监测。回退：手动导入、纸质 backup、中心直接录入、替代采集方式；同时要有数据监测、核查、清理流程，明确格式/映射/稽查轨迹/责任边界，关键终点数据不能依赖单一虚拟路径。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.8　伴随事件与缺失原因</div>
<p>判断以下是否可能是伴随事件，并说明理由：①患者病情过重无法登录 eDiary；②设备电池耗尽；③设备不支持当地语言；④系统故障后改用纸质并持续使用；⑤患者把评估顺序与其他程序调换。</p>
<details><summary>展开答案</summary>
<div>
<p>①可能是：与终点相关，缺失非随机；②通常不是：技术/运营问题，与终点无关（但若电池耗尽与活动水平相关需具体分析）；③通常不是：本地化/运营问题；④可能是：采集方式改变，影响同一患者/不同患者间的可比性；⑤需具体判断：可能影响终点解释，取决于评估顺序是否改变测量含义。判断核心是「缺失/偏离的原因是否与终点相关」，而不是「是否发生了偏离」。相应的处理：伴随事件策略、额外采集、回退、风险监测、敏感性分析。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.9　数字生物标志物、eCOA 与监管路径</div>
<p>数字生物标志物与 eCOA 的区别是什么？COA 的四种报告来源是什么？两条主要监管路径与 ISTAND 各解决什么问题？</p>
<details><summary>展开答案</summary>
<div>
<p>数字生物标志物是客观测量的生理/病理/解剖特征或治疗反应指标（活动、心率、影像算法等）；eCOA 是患者症状、整体精神状态、疾病对功能影响的电子测量。COA 来源：PRO（患者）、ObsRO（观察者/照护者）、ClinRO（临床医生）、PerfO（患者完成任务的表现）。监管路径：①资格认定程序（生物标志物/COA/DDT；在 COU 下公开可用，通常纳入 IND/NDA/BLA 无需重新确认）；②药品审批过程（未认定 DDT 可基于科学论证与监管协议使用，需早期沟通）；ISTAND 试点促进现有资格认定范围之外的新型 DDT（远程/去中心化、数字健康技术）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.10　去中心化矩阵与混合采集偏倚</div>
<p>为什么「完全去中心化 × 现场」通常不成立？若纸质版对评分加 0.20，对照 10% 用纸质、治疗 40% 用纸质，朴素混合估计相对真实获益 0.300 的偏倚是多少？两组比例相同会怎样？</p>
<details><summary>展开答案</summary>
<div>
<p>完全去中心化意味着尽量不依赖现场；若仍必须现场（CT/MRI、采血、体检），实际是混合设计，不是完全去中心化。混合采集偏倚：0.20×(0.10−0.40)=−0.06；朴素估计约 0.240，低估获益 0.06。两组纸质比例相同，偏倚相消，但混合方式会增加方差并可能影响可比性；仍需评估与敏感性分析。原书建议混合方式通常不推荐。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| digital health | 数字健康 | 用数字技术改善健康/研究 |
| digital measurement | 数字测量 | 用数字设备/系统采集的测量 |
| digital endpoint | 数字终点 | 由数字测量导出、有 COU 的终点 |
| representation | 表征 | 测量能否代表临床终点 |
| measurement error | 测量误差 | 结果与真值/重复测量之间的不确定性 |
| accuracy | 准确性 | 与真值的接近程度 |
| precision | 精密度 | 重复测量结果的一致性 |
| resolution | 分辨率 | 设备能显示的最小单位 |
| validity | 效度 | 是否测到声称要测的东西 |
| content validity | 内容效度 | 概念覆盖是否充分 |
| criterion validity | 效标效度 | 能否反映/预测实际表现 |
| construct validity | 构想效度 | 概念基础是否成立 |
| reliability | 信度 | 测量结果的一致性 |
| internal consistency | 内部一致性 | 量表条目间的一致性 |
| test-retest reliability | 重测信度 | 隔时间重复测量的稳定性 |
| interrater reliability | 评定者间信度 | 不同评定者的一致性 |
| repeatability | 重复性 | 相同条件下重复测量的接近程度 |
| reproducibility | 再现性 | 改变条件后结果的接近程度 |
| fit-for-purpose | 适用目的 | 对预定 COU 足够准确/可靠/可再现 |
| digital biomarker | 数字生物标志物 | 客观测量的生理/病理特征 |
| electronic clinical outcome assessment (eCOA) | 电子临床结局评估 | COA 的电子形式 |
| patient-reported outcome (PRO) | 患者报告结局 | 患者自己报告 |
| observer-reported outcome (ObsRO) | 观察者报告结局 | 照护者/观察者报告 |
| clinician-reported outcome (ClinRO) | 临床医生报告结局 | 医生报告 |
| performance outcome (PerfO) | 性能结局 | 患者完成任务的表现 |
| context of use (COU) | 使用背景 | 监管资格认定的适用范围 |
| drug development tool (DDT) | 药物开发工具 | 支持开发与审评的方法/材料/测量 |
| qualification program | 资格认定程序 | 对 DDT/生物标志物/COA 的正式认定 |
| ISTAND | 新药创新科学与技术方法试点 | 促进新型 DDT |
| surrogate endpoint | 替代终点 | 预测临床获益的间接终点 |
| validated surrogate endpoint | 已验证替代终点 | 有随机试验证据支持 |
| reasonably likely surrogate endpoint | 合理可能替代终点 | 强科学依据但证据不足 |
| candidate surrogate endpoint | 候选替代终点 | 仍在研究 |
| decentralized clinical trial | 去中心化临床试验 | 减少现场访视 |
| hybrid trial | 混合试验 | 现场+远程结合 |
| electronic data capture (EDC) | 电子数据采集 | 临床数据系统 |
| user acceptance testing (UAT) | 用户验收测试 | 上线前验证可用性 |
| intercurrent event | 伴随事件 | 治疗开始后影响终点观察/解释的事件 |
| estimand | 估计目标 | 人群/终点/伴随事件/汇总 |
| missing completely at random (MCAR) | 完全随机缺失 | 缺失与任何变量无关 |
| missing at random (MAR) | 随机缺失 | 给定观测变量后缺失与未观测值无关 |
| missing not at random (MNAR) | 非随机缺失 | 缺失依赖未观测值 |
| multiple imputation (MI) | 多重插补 | 用模型填补缺失并合并 |
| delta adjustment | delta 调整 | 对缺失值加偏移做敏感性分析 |
| mixed modality | 混合采集方式 | 设备/纸质等方式混用 |
| algorithm version | 算法版本 | 黑箱数据可追溯性的关键 |
| Bring-Your-Own Device (BYOD) | 自带设备 | 患者使用自己的设备 |
| data provenance | 数据溯源 | 数据来源/处理链可审计 |
| Belmont Report | 贝尔蒙报告 | 尊重人格/行善/公正 |

## 易错点

1. **把测量当终点**。设备能输出数字，不等于这个数字能回答研究问题、能当主要终点。
2. **把准确与精密混为一谈**。点聚得紧但偏离靶心是精密不准确；围着靶心散开是平均准确但不精密。
3. **把分辨率当精密度**。能显示 0.01 只说明显示单位细，不代表重复测量误差小。
4. **把信度当效度**。稳定地测错东西 = 高信度、低效度。
5. **把重复性当再现性**。同条件稳不等于换中心/换设备/换操作者后还稳。
6. **以为「有 FDA 批准」就 fit-for-purpose**。批准对应某个用途；你的终点、人群、佩戴方式、分析流程可能不同。
7. **把新数字测量直接上主要终点**。没有临床意义与验证证据，通常应先做探索/次要/辅助。
8. **以为设备数据会自动进 EDC**。规划期的想象与执行期的设备/依从性/监测/技术限制差距很大。
9. **没有回退方案**。EDC 集成失败、设备故障、系统攻击时，关键数据可能断流。
10. **低估时间表**。翻译 12–14 周、应用审批 2–3 周前于发货、UAT 数月、需求文档先于 UAT；这些不是「几周就能搞定」。
11. **忽略本地法规**。eConsent、TeleVisit、设备进口、数据出境、IRB/EC 熟悉度都可能卡住启动。
12. **把设备相关缺失当伴随事件，或反之**。电池/语言通常不是；病情重无法登录可能是；判断核心是缺失原因与终点的关系。
13. **完整病例/MI 能修复一切缺失**。MNAR 下常规 MI 仍偏；需要 delta 调整/敏感性分析/伴随事件策略。
14. **混合采集直接合并**。设备与纸质/不同设备之间可能有偏移；两组比例不同会直接偏倚治疗效应。
15. **把数字生物标志物当已验证替代终点**。「有潜力做合理可能替代终点」≠「已验证」。
16. **黑箱算法不复核**。设备固件、算法版本、参照系、聚合规则变化会让数据不可比。
17. **把 AI/ML 预测当因果/解释**。预测性能好不等于能解释治疗效应。
18. **忽略伦理与知情同意**。隐私协议、被动采集、AI 辅助、数据聚合都影响「充分且自愿」的同意。

## 原书问题记录

1. **引言交叉引用与章内小节不一致**（印刷 174）：引言说第 2 节讲测量/终点、第 3 节运营/监管、第 4 节设计/统计、第 5 节补充评述，但本章小节是 10.1–10.4；沿用论文式编号造成错位。本讲按 10.1–10.4 定位（source_issues #29）。
2. **章题译本与英文不完全一致**（印刷 173）：英文标题是 “... A Systematic Review of Digital Measurement Considerations **from Implementation Experience**”，译本标题写「基于实施经验的数字测量考量系统综述」，chapters.json/目录曾简写成「数字测量考量系统综述」。第 10 讲按完整标题，并同步更新目录（#30）。
3. **译本英文块的拼写/术语错误**（印刷 182）：`observerreported outcome` 应为 `observer-reported outcome`；`Life Sciences Lined Open Data` 应为 `Life Sciences Linked Open Data`。属转录/OCR 问题，不影响中文理解；本讲按正确术语（#31）。
4. **监管与地区限制有时效性**（印刷 177–178、184）：2020–2021 年的 FDA/EMA 指南、ISTAND、CallKit/TeleVisit 中国限制都是作者写作时点的信息；书出版于 2024，今天可能已变化。本讲把它们标为「书中时间线/地区示例」，采用前必须查最新官方文件（#32）。
5. **「系统综述」没有 PRISMA/检索策略**（印刷 173–174）：本章标题称 systematic review，但正文没有检索数据库、纳入排除标准、PRISMA 流程图或定量合成；它更像基于实施经验的叙述性综述。本讲按「实施经验综述」使用，不把它当 meta 分析（#33）。
6. **图 10.3–10.6 都是假想示例**（印刷 177–184）：原书明确说 hypothetical example，没有坐标/数值；本讲图 10.2/10.3 的重绘坐标与矩阵文字是教学补充，不冒充原书数据（记录为表述问题，不单列编号）。

## 复习清单

- [ ] 能区分测量、终点、数字终点
- [ ] 能说出表征/误差/唯一性
- [ ] 能区分准确性、精密度、分辨率
- [ ] 能说出效度三方面与信度三表现
- [ ] 能区分重复性与再现性
- [ ] 能解释 fit-for-purpose 与监管批准的区别
- [ ] 能说出设备纳入的价值/可行性两维度与启动后变化
- [ ] 能列出至少四项本地/监管考量
- [ ] 能复述应用审批 2–3 周、翻译 12–14 周、UAT 数月、需求文档先于 UAT
- [ ] 能比较规划期/执行期数据流与回退
- [ ] 能说出设备物流/设计的关键点（备份、商业级 vs 医疗级、电池、患者体验）
- [ ] 能写出估计目标四成分并判断伴随事件
- [ ] 能区分数字生物标志物与 eCOA、COA 四来源
- [ ] 能说出两条监管路径与 ISTAND
- [ ] 能说出替代终点三类与数字测量的潜在位置
- [ ] 能说出黑箱/体动/AI/数据共享的统计挑战
- [ ] 能说出贝尔蒙三原则与知情同意难点
- [ ] 能说出下一讲主题

## 下一讲

第 11 章 **临床开发中替代终点的使用**（印刷 191–204，PDF 202–215；译本 `chapter19.html`）。第 10 章把数字测量放回运营与监管；第 11 章接着问：**一个替代终点凭什么可以替代临床终点？** 验证框架、监管接受条件、多重比较与案例。两章的共同点是「新测量/新终点进入确证性开发前，先要有一套可审计的验证与使用背景」。

> **读法建议**：先读 10.1 的三个支柱与误差术语，用图 10.1 把「准确 vs 精密」拖到四个象限；再读 10.2 的设备纳入与数据流，用图 10.2 看启动前后可行性怎样移动；最后读 10.3 的估计目标与测量类型，用图 10.3 的矩阵检查「数据从哪来、患者要做什么、现场还缺什么」。**这一章最重要的不是记住某个设备能不能用，而是养成「终点—运营—统计—伦理」四问的顺序。**
