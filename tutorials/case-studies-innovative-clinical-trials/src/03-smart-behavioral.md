# 第 3 章　让慢性病管理的行为干预试验做到 SMART

> 前两章的自适应，调整的是**治疗组**或**纳入标准**；这一章调整的是**干预序列本身**：先给什么、谁算应答、无应答者下一步换什么。SMART（sequential multiple assignment randomized trial，序贯多次赋值随机试验）用两次或多次随机化，把「临床医生根据应答逐步调整治疗」这件事变成可估计、可检验的试验。
>
> 作者：Sylvie D. Lambert、Lydia Ould Brahim、Erica E.M. Moodie（印刷 28–44）。本章不是方法学推导，而是两项行为干预预试验 SMART 的**经验教训**；它的价值在于把设计选择放回行为科学、测量工具与临床流程里。

## 学习目标

学完这一讲，你应该能：

1. 说出固定 RCT 在慢性病行为干预中的三个局限，以及适应性干预为什么更适合；
2. 说出适应性干预的四个构成要素：决策点、定制变量、干预选项、决策规则；
3. 区分基线、近端、远端定制变量，并说出各自的用途与风险；
4. 画出典型的两阶段 SMART：第一次随机化、决策点评估、应答者/无应答者、第二次随机化；
5. 说出 SMART 相对 RCT 的优势与代价，包括样本量、ITT 分析、退出与缺失；
6. 复述 CVD SMART 与 Coping-Together SMART 的对象、样本量、阶段 1 干预、决策点与应答规则；
7. 说出「早期应答 vs 延迟应答」为什么要分开考虑，以及决策点设得太早的后果；
8. 解释霍桑效应、测量误差与测试效应如何制造假阳性应答者；
9. 说出个体层面测量为什么要求更高的内部一致性（0.90 vs 0.70）；
10. 说出干预强度、时机、形式、提供者变化对退出与依从性的影响；
11. 说出决策规则为什么要简单，以及配对 SMART 的规则复杂在哪里；
12. 说出本章对未来 SMART 的五项创新建议。

## 先修检查

| 概念 | 一句话回顾 | 本讲用在哪里 |
|---|---|---|
| 适应性干预 / 动态治疗方案 | 根据个体应答随时间调整的序贯干预 | 本章的核心对象 |
| 决策点 | 考虑调整干预的时点 | SMART 的第二次随机化发生在这里 |
| 定制变量 | 判断是否需要调整的变量 | 应答者/无应答者的分类依据 |
| 应答/无应答 | 按预设规则对干预是否起效的分类 | 决定是否进入阶段 2 |
| 随机化 | 用随机分配避免混杂 | 阶段 1 与阶段 2 都随机 |
| 意向治疗 ITT | 按随机分配分析，不按实际接受治疗 | SMART 中退出者的阶段 2 归属问题 |
| 内部一致性 | 量表在同一构念上的测量稳定性 | 个体层面应答判定要求更高 |
| 效应量 / 检验效能 | 标准化效应与正确拒绝的概率 | 预试验样本量为何不足以确证 |

## 3.1　为什么固定 RCT 不够

行为干预通常结合心理教育与行为改变技术（目标设定、行动计划），帮助患者把新行为融入日常生活（印刷 28）。标准 RCT 的做法是：一组接受某个**固定**干预，另一组对照，全程不变，无论个体是否获益（印刷 28）。

但慢性病管理不是一成不变的。作者举了糖尿病的例子：临床医生可能先建议居家体力活动；几个月后，一些患者体力活动提高（应答者），另一些没有（无应答者）；无应答者可能需要更多时间，或者需要完全不同的干预（印刷 28–29）。**固定的「一刀切」干预，无法回答「下一步该换什么」。**

### 3.1.1　适应性干预的四个要素

作者把适应性干预拆成四个要素（印刷 29）：

1. **关键决策点**：什么时候考虑调整？至少一个，可基于时间（如干预开始后若干周）或临床标志（如缓解）。
2. **定制变量**：依据什么判断要不要调整？作者分三类：
   - **基线变量**：首个决策点之前的信息（人口学、临床特征）；
   - **近端变量**：位于干预的因果通路上，反映假定作用机制（如应对、认知评价）；
   - **远端变量**：关键临床结局的早期测量（如症状改善）。
3. **干预选项**：在每个决策点可以维持或改变什么？要考虑形式、强度、先后顺序与时机。
4. **决策规则**：把前三者连起来——何时、依据什么、如何调整。

**定制变量的选择决定适应性干预的成败。** 近端变量能告诉你「机制是否按预期工作」，但可能有天花板效应（如自我效能）或与结局相关性不稳定（如依从性）；远端变量更接近临床结局，但可能受自然波动与测量误差影响。作者建议**三角验证**（triangulate）：同时使用近端与远端变量（印刷 34–35）。

## 3.2　SMART 的基本结构

SMART 的做法（印刷 30）：

1. 所有参与者随机分配到阶段 1 的干预选项；
2. 在第一个决策点评估定制变量，分为应答者/无应答者；
3. 基于分类，把部分或全部参与者**再次随机分配**到阶段 2 的干预选项；
4. 随访并比较不同的**干预策略**（而不只是单个干预）。

图 3.2（原书）展示了一个含两个阶段的典型 SMART。它的关键不是「两次随机」这个形式，而是**第二次随机化只发生在需要决策的人身上**：应答者通常继续/降级，无应答者被随机到「继续」或「升级」。这样既能估计「先给 A 再给 B」的策略效果，也能比较阶段 1 的干预。

### 3.2.1　SMART 的优势与代价

作者列的优势（印刷 30–31，表 3.1）：

- **样本异质性是被刻意追求的**：确保应答有变异性，结论可能更具可推广性；标准 RCT 常选同质人群，限制外推；
- **能评估复杂行为干预的每个成分**，并检测成分间的协同效应；多个 RCT 只能分别回答单个成分；
- **样本量通常小于依次独立开展多个 RCT**；
- **无应答者有下一步选项**，可能降低退出、提高依从；应答者可获得负担更轻的维持/降级干预；
- **盲法之外**：SMART 中受试者通常会在某个时点接受主动干预，知情同意书会说明，可能提高参与度。

代价与复杂性（印刷 31）：

- 数据分析复杂；
- 相对标准 RCT 可能需要更大样本，取决于主要分析目标；若在同一人群比较阶段 1 干预，效能所需样本与传统 RCT 相同；但 SMART 常在更异质人群开展，样本量更大；
- **退出与缺失**：受试者在决策点前退出时，「拟定的」阶段 2 干预无从知晓，ITT 分析尚无共识；一个著名 SMART 用多重填补处理（Shortreed et al. 2014）；
- 需要更多资源开发、实施与维持干预。

## 3.3　两项预试验 SMART

作者用两项预试验说明设计选择（印刷 31–34）：

| 项目 | CVD SMART | Coping-Together SMART |
|---|---|---|
| 对象 | 确诊心血管疾病、基线压力中度（DASS 压力分量表 ≥16）的成人 | 癌症患者及其照护者二元组，至少一方 DT ≥5 |
| 样本 | 59 人 | 48 对二元组 |
| 阶段 1 | 自主导向 My Health Checkup（30）vs 加非专业电话指导（29） | 自主导向 Coping-Together（25）vs 加非专业电话指导（23） |
| 决策点 | 随机化后 6 周 | 随机化后 6 周 |
| 定制变量 | 6 周 DASS 压力评分 | 6 周 DT 痛苦评分 |
| 应答规则 | T1→T2 下降 ≥50%，或 T2 DASS <16 | 双方下降 ≥1；或一方下降 ≥1 且另一方无显著上升 |
| 阶段 2 | 无应答者：继续阶段 1 vs 升级为 MI | 无应答者：继续 vs 升级（CT 组升到非专业指导；指导组升到 MI） |
| 主要终点 | 压力或生活质量 | 焦虑与生活质量 |

**CVD SMART 的应答规则**有一个容易忽略的「或」：只要 T2 的 DASS 低于 16，不论基线多少，都算应答。这意味着一个基线 20、只下降 5 分（25%）的人，也会因为跨过绝对阈值被算作应答。规则简单、临床可操作，但会把「相对改善」与「绝对达标」混在一起。

**Coping-Together 的规则**更复杂：它要考虑两个人和「显著上升」的幅度。作者后来建议，对更大规模 SMART 可简化为「双方 DT 均低于 5」（印刷 38）。

## 3.4　经验教训：按四个要素归类

### 3.4.1　决策点：不要只测早期应答

两项预试验都把决策点设在干预结束后 **6 周**（T2），以匹配干预结束时间（印刷 34）。作者事后认为这个时点**可能太早**：

- 有些应答是**延迟**的，6 周时还没显现；
- 可以测量两次：干预结束时（早期应答）先随机化应答者；无应答者再等 **2–3 周**复评，捕捉延迟应答；
- Sherwood et al.（2022）的减重 SMART 在 3 次或 7 次治疗（共 20 次）后评估应答，任一评估时点的无应答者都可获得下一干预选项；他们还建议，早期应答者也需要复评，确保改善维持。

**教学提示**：决策点不是「越早越好」。早，能尽早调整、减少无效干预；晚，能减少误判、捕捉延迟应答。选择取决于干预机制、应答时间窗与临床流程。

### 3.4.2　定制变量：选择与测量

**选择**：利用干预的作用机制。两项预试验用的都是**远端结局**（症状是否充分减轻）；作者建议未来可加入**近端结局**（机制是否按预期工作）。例如 Coping-Together 基于 Lazarus–Folkman 压力与应对框架，应对与认知评价的变化就是近端候选变量。但近端变量有天花板效应（自我效能）或相关性不稳定（依从性），所以要三角验证。

**测量**有五条教训（印刷 34–36）：

1. **警惕霍桑效应与测量误差造成的假阳性应答者**。CVD SMART 中，部分在筛查（T0）报告中度压力的人，到基线（T1）已低于应答阈值，到 T2 仍低于阈值。这可能只是自然波动，也可能是筛查期间的关注/获得干预的许诺带来的霍桑效应。把 DASS 切点从 16 提高到 18 也没解决。
2. **个体层面测量误差不会相互抵消**。RCT 用大样本估计组均值，随机测量误差在样本层面抵消；SMART 在决策点对**个体**判定应答，误差不会抵消，且会通过阶段 2 的分配产生级联效应。即使随机化使各组的假阳性比例大致相当，错误分配阶段 2 干预的影响也不会均匀分布。
3. **个体层面测量要求更高内部一致性**：0.90 而非组层面的 0.70（Hays et al. 2021）。
4. **尽量减少测试效应**。CVD SMART 在很短时间内施测 DASS 四次（T0 筛查、T1 基线、T2 决策点、T3 干预后）；反复测试本身可能改善评分。Coping-Together 用不同工具分别测定制变量与主要结局，并用近端变量缓解测试效应。
5. **选择能模拟临床实践的评定量表**。量表要短、易解释、成本低；Coping-Together 用 DT（肿瘤学最广泛的痛苦筛查工具，完成 <2 分钟，临床解读更快），切点用最常用的 5。若研究用的量表在真实临床不可行，适应性干预的疗效会因实施方式改变而受损。

**施测方式**（印刷 36）：CVD SMART 用电话评定，研究助理可当场完成阶段 2 随机化并告知受试者；Coping-Together 起初也打算电话，但二元组双方不一定同时可用，助理不得不推迟随机化。受试者建议在线填写，后来阶段 2 评定转到线上，预试验显示更可行、更可接受，分配可在数天内完成。

### 3.4.3　干预选项：强度不是唯一维度

作者原计划只把**强度**作为随时间变化的成分（非专业指导 → MI），没有考虑其他成分。但 Coping-Together 中，即便是最低限度的非专业指导，对某些二元组也**过强**，导致最低指导组比自主组退出更多、应答者更少（印刷 36）。CVD SMART 没出现这个问题，可能是因为浏览网站本身需要大量支持。

建议（印刷 36–37）：

- 调整**时机**和/或**形式**，而不只是强度；
- 在阶段 1 设**主动监测/观察等待**（watchful waiting）组，而不是所有组都接受主动干预；这也有助于识别霍桑效应造成的假性应答者（图 3.3）；
- **干预强度变化意味着提供者变化**：从非专业指导升级到 MI 会更换提供者，参与者报告满意度较低，归因于治疗关系断裂；Day et al.（2013）报告更换提供者的无应答者退出率 **41.7%**。Coping-Together 用阶段 1 与阶段 2 提供者的交接会议缓解。
- **参与持续时间翻倍**：阶段 1 干预 6 周，但 SMART 参与持续 **12 周**；升级者要学新成分，继续者要维持依从。CVD SMART 的最高退出率出现在「阶段 2 被重新随机到自主组」的无应答者；未来要在阶段 2 开始时向应答者与无应答者提供继续自主干预的信息。

### 3.4.4　决策规则：保持简单

CVD SMART 的规则简单；Coping-Together 的规则复杂，因为它同时考虑两个人和 DT 上升幅度（印刷 38）。作者建议大规模 SMART 简化为「双方 DT 均低于 5」。**复杂规则在真实临床中会被迫简化，简化后的规则若与试验规则不同，适应性干预的疗效可能受损。** 这是「研究规则」与「实施规则」的一致性問題。

## 3.5　讨论：预试验比传统 RCT 的预试验更关键

作者认为，鉴于 SMART 的方法学要点、固有复杂性与当前证据水平，**预试验相对于传统 RCT 之前的预试验可能更为关键**；适应性行为干预仍属新生事物，最好通过预试验发现和管理挑战（印刷 38）。

从 CVD SMART 到 Coping-Together SMART 的关键改变：

- 评估主要健康结局与定制变量的**时点与测量工具**；
- 阶段 1 与阶段 2 干预提供者之间的**交接环节**。

Coping-Together 之后、完整规模 SMART 之前要考虑：

- 更近端的定制变量或三角验证；
- 阶段 1 纳入**主动监测组**；
- 为自主组的应答者设**明确的维持计划**。

未来创新（印刷 38–39）：

1. 定制变量三角验证；
2. 阶段 1 按**早期或延迟应答**进行随机化；
3. 配对 SMART 中考虑患者与照护者是否使用**同一个定制变量**（他们可能从干预中获益不同）；
4. 处理配对中的**溢出/干扰效应**（一方的参与影响另一方结局）；
5. 纳入**基于偏好的成分**（如询问是否希望升级、提供备选维持方案）。作者引用 STAR\*D SMART 的偏好设计。

## 教学补充：SMART 的估计目标与样本量

SMART 可以回答两类主要问题（印刷 30）：

- **阶段 1 干预的主效应**：在决策点或最终测量时，对两个阶段取平均，比较初始干预；
- **两种干预策略的差异**：例如「先自主导向，无应答再升级 MI」vs「先自主+指导，无应答再升级 MI」。

这两类目标的样本量不同。若只比较阶段 1 干预、且人群相同，SMART 所需样本量与标准 RCT 相同；但 SMART 常在更异质人群开展，且要估计策略间的差异，样本量往往更大。作者强调：SMART 检出适应性干预间差异的样本量，通常仍小于**依次独立开展多个 RCT** 的总样本量（印刷 31）。

**教学算术**（`code/chapter-03.R` 实跑）：连续结局、两臂等分配、双侧 $\alpha=0.05$、80% 效能，每臂样本量

$$
n=\frac{2(z_{1-\alpha/2}+z_{1-\beta})^2}{d^2},
$$

其中 $d$ 是标准化效应量。$d=0.5$ 时约 **63 人/臂**（两臂 126，含 10% 脱落约 140）。CVD SMART 阶段 1 每臂只有 29–30 人，**远低于确证 0.5 SD 效应所需的样本量**；它的目标是可行性、可接受性与临床意义的初步估计，不是确证疗效。这个对比能防止把预试验的「应答率」当成疗效证据。

### 3.4 的一个关键区别：应答者不是「随机化后的子样本」那么简单

SMART 的第二次随机化只发生在无应答者（或部分应答者）中，因此阶段 2 的比较是在**应答状态这个 post-randomization 变量**定义的子群里进行的。若直接把「阶段 2 继续 vs 升级」当作普通 RCT 比较，可能引入选择偏倚：无应答者本身是阶段 1 干预失败的子群。正确的估计需要把阶段 2 的随机化放回整个策略中，用逆概率加权或 g-computation 等方法估计策略效应。本章没有展开估计量，但读结果时要问：**这个比较是在整个人群，还是在应答者/无应答者子群？**

## 图 3.1　两阶段 SMART 的流程图

```html
<div class="viz" data-viz id="viz-03-flow">
  <div class="viz-head">
    <p class="viz-title">图 3.1　两阶段 SMART：应答率如何改变阶段 2 的随机化人数</p>
    <p class="viz-sub">教学构造：N 名受试者按 1:1 进入阶段 1；决策点按应答率 p 分为应答者/无应答者；无应答者再按 1:1 随机到「继续」或「升级」。数字随控件变化，不是两项预试验的实际应答结果。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v3-n">总样本 N</label>
        <input id="v3-n" type="range" min="40" max="200" step="1" value="59">
        <span class="ctl-val" id="v3-n-val">59</span>
      </div>
      <div class="ctl">
        <label for="v3-p">决策点应答率 p</label>
        <input id="v3-p" type="range" min="0.20" max="0.80" step="0.05" value="0.40">
        <span class="ctl-val" id="v3-p-val">40%</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v3-flow" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v3-flow-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>应答者：继续/维持</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>无应答者：阶段 2 随机</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v3-flow");
    if (!host || !window.Cases) return;
    var C = window.Cases;
    var nIn = document.getElementById("v3-n");
    var pIn = document.getElementById("v3-p");
    var nVal = document.getElementById("v3-n-val");
    var pVal = document.getElementById("v3-p-val");
    var read = document.getElementById("v3-flow-readout");

    function box(chart, x, y, w, h, title, sub, color, textColor) {
      chart.rect(x, y, w, h, { color: color, opacity: 0.18, stroke: color, strokeWidth: 1.2, radius: 4 });
      chart.text(chart.x(x + w / 2), chart.y(y + h * 0.64), title,
        { anchor: "middle", size: 10.5, weight: 700, color: textColor });
      chart.text(chart.x(x + w / 2), chart.y(y + h * 0.30), sub,
        { anchor: "middle", size: 9.5, color: "var(--ink-3)" });
    }

    function draw() {
      var N = +nIn.value, p = +pIn.value;
      nVal.textContent = N;
      pVal.textContent = (p * 100).toFixed(0) + "%";
      var nA = Math.ceil(N / 2), nB = N - nA;
      var rA = Math.round(nA * p), rB = Math.round(nB * p);
      var nrA = nA - rA, nrB = nB - rB;
      var contA = Math.ceil(nrA / 2), upA = nrA - contA;
      var contB = Math.ceil(nrB / 2), upB = nrB - contB;

      var chart = new C.Chart(host, {
        height: 430, margin: { top: 8, right: 8, bottom: 8, left: 8 },
        xDomain: [0, 6], yDomain: [0, 3], xTickValues: [], yTickValues: [], yGrid: false
      });
      chart.setScales([0, 6], [0, 3]);
      chart.plotG = C.el("g", {}, chart.svg);

      // 阶段 1
      box(chart, 0.15, 2.05, 1.45, 0.55, "阶段 1：自主导向", "n = " + nA, "var(--series-1)", "var(--ink)");
      box(chart, 3.35, 2.05, 1.45, 0.55, "阶段 1：自主+指导", "n = " + nB, "var(--series-2)", "var(--ink)");
      chart.text(chart.x(0.875), chart.y(2.78), "第一次随机化", { anchor: "middle", size: 10, color: "var(--ink-3)" });
      chart.text(chart.x(4.075), chart.y(2.78), "第一次随机化", { anchor: "middle", size: 10, color: "var(--ink-3)" });

      // 应答/无应答
      box(chart, 0.05, 1.10, 0.85, 0.50, "应答者", rA + " 人", "var(--series-1)", "var(--ink)");
      box(chart, 1.05, 1.10, 0.95, 0.50, "无应答者", nrA + " 人", "var(--series-2)", "var(--ink)");
      box(chart, 3.25, 1.10, 0.85, 0.50, "应答者", rB + " 人", "var(--series-1)", "var(--ink)");
      box(chart, 4.25, 1.10, 0.95, 0.50, "无应答者", nrB + " 人", "var(--series-2)", "var(--ink)");

      // 箭头
      chart.line([[0.875, 2.05], [0.475, 1.60]], { color: "var(--line-strong)", width: 1.2 });
      chart.line([[0.875, 2.05], [1.525, 1.60]], { color: "var(--line-strong)", width: 1.2 });
      chart.line([[4.075, 2.05], [3.675, 1.60]], { color: "var(--line-strong)", width: 1.2 });
      chart.line([[4.075, 2.05], [4.725, 1.60]], { color: "var(--line-strong)", width: 1.2 });
      chart.line([[1.525, 1.10], [1.10, 0.72]], { color: "var(--line-strong)", width: 1.2 });
      chart.line([[1.525, 1.10], [2.05, 0.72]], { color: "var(--line-strong)", width: 1.2 });
      chart.line([[4.725, 1.10], [4.30, 0.72]], { color: "var(--line-strong)", width: 1.2 });
      chart.line([[4.725, 1.10], [5.25, 0.72]], { color: "var(--line-strong)", width: 1.2 });

      // 阶段 2
      box(chart, 0.80, 0.30, 0.70, 0.42, "继续", contA + " 人", "var(--series-1)", "var(--ink)");
      box(chart, 1.65, 0.30, 0.70, 0.42, "升级 MI", upA + " 人", "var(--series-2)", "var(--ink)");
      box(chart, 4.00, 0.30, 0.70, 0.42, "继续", contB + " 人", "var(--series-1)", "var(--ink)");
      box(chart, 4.85, 0.30, 0.70, 0.42, "升级 MI", upB + " 人", "var(--series-2)", "var(--ink)");
      chart.text(chart.x(1.575), chart.y(0.14), "阶段 2 再随机", { anchor: "middle", size: 9.5, color: "var(--ink-3)" });
      chart.text(chart.x(4.775), chart.y(0.14), "阶段 2 再随机", { anchor: "middle", size: 9.5, color: "var(--ink-3)" });

      read.innerHTML =
        "N=<b>" + N + "</b>，应答率 p=<b>" + (p * 100).toFixed(0) + "%</b>：阶段 1 两臂 " + nA + "/" + nB +
        " 人；应答者 " + (rA + rB) + " 人；无应答者 <b>" + (nrA + nrB) + "</b> 人。" +
        "阶段 2 再随机 " + (nrA + nrB) + " 人（A 臂 " + nrA + " → 继续 " + contA + "/升级 " + upA +
        "；B 臂 " + nrB + " → 继续 " + contB + "/升级 " + upB + "）。<br>" +
        "注意：这是教学构造的流程图，不是两项预试验的实际应答结果；真实 SMART 还要处理退出、缺失与阶段 2 的 ITT 归属。";
    }

    nIn.addEventListener("input", draw);
    pIn.addEventListener("input", draw);
    document.getElementById("viz-03-flow").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

## 图 3.2　应答判定的散点图：假阳性从哪里来

```html
<div class="viz" data-viz id="viz-03-respond">
  <div class="viz-head">
    <p class="viz-title">图 3.2　DASS 应答规则：T2 &lt; 16 或下降 ≥50%</p>
    <p class="viz-sub">教学构造：180 名受试者的 T1 ~ N(20, 6)，T2 = T1 − 真实效应 + 噪声 × N(0,1)；蓝点是按规则判定的应答者，橙点是非应答者。两条参考线是 T2=16 与 T2=0.5×T1。真实效应为 0 时，仍有相当比例被误判为应答者。非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v3-effect">真实干预效应（DASS 分）</label>
        <input id="v3-effect" type="range" min="0" max="10" step="0.5" value="0">
        <span class="ctl-val" id="v3-effect-val">0</span>
      </div>
      <div class="ctl">
        <label for="v3-noise">自然波动/测量误差 SD</label>
        <input id="v3-noise" type="range" min="1" max="10" step="0.5" value="4">
        <span class="ctl-val" id="v3-noise-val">4.0</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v3-respond" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v3-respond-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>判为应答者</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>判为非应答者</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v3-respond");
    if (!host || !window.Cases) return;
    var C = window.Cases;
    var effIn = document.getElementById("v3-effect");
    var noiseIn = document.getElementById("v3-noise");
    var effVal = document.getElementById("v3-effect-val");
    var noiseVal = document.getElementById("v3-noise-val");
    var read = document.getElementById("v3-respond-readout");

    function rng(seed) {
      var s = seed;
      return function () {
        s = (s * 1103515245 + 12345) % 2147483648;
        return s / 2147483648;
      };
    }
    var rand = rng(20261108);
    var z1 = [], z2 = [];
    for (var i = 0; i < 180; i++) {
      var u1 = rand(), u2 = rand();
      z1.push(Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2));
      u1 = rand(); u2 = rand();
      z2.push(Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2));
    }

    function draw() {
      var effect = +effIn.value, noise = +noiseIn.value;
      effVal.textContent = effect.toFixed(0);
      noiseVal.textContent = noise.toFixed(1);
      var chart = new C.Chart(host, {
        height: 400,
        margin: { top: 24, right: 24, bottom: 54, left: 66 },
        xDomain: [0, 40], yDomain: [0, 40],
        xTickValues: [0, 10, 20, 30, 40], yTicks: 5,
        xLabel: "T1 基线 DASS 压力评分", yLabel: "T2 6 周 DASS 压力评分",
        xFormat: function (v) { return v; }, yFormat: function (v) { return v; }
      });
      chart.setScales().axes();

      // 参考线：T2=16 与 T2=0.5*T1
      chart.hline(16, { color: "var(--series-4)", dash: "5 4", label: "T2=16" });
      chart.line([[0, 0], [40, 20]], { color: "var(--series-3)", width: 1.6, dash: "5 4" });
      chart.text(chart.x(31), chart.y(17.4), "T2=0.5×T1", { size: 10, color: "var(--series-3)" });

      var respPts = [], nonPts = [], resp = 0, only16 = 0, only50 = 0, both = 0;
      for (var i = 0; i < 180; i++) {
        var t1 = 20 + 6 * z1[i];
        var t2 = t1 - effect + noise * z2[i];
        // 限制在绘图范围，避免点跑出图外太多
        t1 = Math.max(2, Math.min(38, t1));
        t2 = Math.max(1, Math.min(39, t2));
        var d50 = (t1 - t2) / t1 >= 0.50;
        var b16 = t2 < 16;
        var isResp = d50 || b16;
        if (isResp) {
          respPts.push([t1, t2]); resp++;
          if (d50 && b16) both++; else if (b16) only16++; else only50++;
        } else {
          nonPts.push([t1, t2]);
        }
      }
      chart.dots(nonPts, { color: "var(--series-2)", r: 3, opacity: 0.75 });
      chart.dots(respPts, { color: "var(--series-1)", r: 3, opacity: 0.9 });

      read.innerHTML =
        "真实效应 <b>" + effect.toFixed(0) + "</b> 分，噪声 SD <b>" + noise.toFixed(1) + "</b>：" +
        "180 人中 <b>" + resp + "</b> 人判为应答（<b>" + (100 * resp / 180).toFixed(1) + "%</b>）；" +
        "其中仅因 T2&lt;16：" + only16 + " 人；仅因下降≥50%：" + only50 + " 人；两者都满足：" + both + " 人。<br>" +
        (effect === 0 ? "真实效应为 0 时，这些「应答者」全部来自自然波动/测量误差——这就是个体层面判定的假阳性风险。" : "真实效应大于 0 时，规则同时捕捉真实改善与噪声；效应越小，假阳性占比越高。") +
        "<br>CVD SMART 的真实规则还使用 T1→T2 下降≥50% 或 T2&lt;16；本图是教学模拟，不还原其实际受试者数据。";
    }

    effIn.addEventListener("input", draw);
    noiseIn.addEventListener("input", draw);
    document.getElementById("viz-03-respond").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

## 案例精读：CVD SMART 的一次应答判定

把 CVD SMART 的流程走一遍（印刷 31–34）：

1. **筛查 T0**：DASS 压力 ≥16 的 CVD 患者进入研究；共 59 人。
2. **基线 T1**：随机化前测 DASS；阶段 1 随机到自主导向（30）或自主+非专业电话指导（29）。
3. **决策点 T2（6 周）**：再测 DASS。若 T1→T2 下降 ≥50%，**或** T2 <16，判为应答者；否则为无应答者。
4. **阶段 2**：无应答者被重新随机到「继续阶段 1」或「升级为 MI」；应答者继续阶段 1 6 周（或按方案维持）。
5. **随访**：主要看压力或生活质量；分析要区分「阶段 1 干预效应」与「不同策略」的效应。

作者事后发现的问题：

- **决策点可能太早**：延迟应答者被误判为无应答，进入不必要的升级；
- **假阳性应答者**：T0 到 T1 的自然波动/霍桑效应让一些人「看起来已经好了」，T2 仍低于阈值，被算作应答；
- **测试效应**：DASS 在短时间内测四次，反复测试本身可能改善评分；
- **阶段 2 自主组的退出**：无应答者被重新随机到自主组后，缺乏支持，退出率最高。

**如果让你改这个设计，先改哪一处？** 教程的建议不是「加一个更复杂的模型」，而是：把决策点后移或加一次延迟复评；用近端+远端变量三角验证；在阶段 2 给自主组明确的维持计划。这三项都直接针对「误判」与「退出」，而不是统计方法本身。

## 教学补充：SMART 与 RCT 的样本量、估计目标

| 维度 | 标准 RCT | SMART |
|---|---|---|
| 随机化次数 | 1 次 | ≥2 次（阶段 1 + 阶段 2） |
| 人群 | 常同质 | 刻意异质，确保应答变异 |
| 回答的问题 | 固定干预 vs 对照 | 阶段 1 干预、策略序列、成分协同 |
| 无应答者 | 继续固定干预或无选择 | 可再随机到升级/继续 |
| 样本量 | 按单一比较计算 | 按主要目标；可能更大，但常小于多个独立 RCT 总和 |
| 分析 | 标准 ITT | 需处理动态策略、退出、阶段 2 归属 |
| 实施复杂度 | 较低 | 较高（多次随机、提供者交接、数据系统） |

**不要把 SMART 当成「两次随机化的 RCT」。** 它的估计目标是**策略**（例如「先 A，无应答再 B」），不是单个干预的平均效应。阶段 2 的比较只在无应答者子群进行，直接把结果当成整体人群的比较会引入选择偏倚。

## 练习

<div class="exercise">
<div class="ex-num">练习 3.1　四个要素</div>
<p>用 CVD SMART 填出适应性干预的四个要素：决策点、定制变量、干预选项、决策规则。并说明哪个是近端变量、哪个是远端变量。</p>
<details><summary>展开答案</summary>
<div>
<p>决策点：随机化后 6 周（T2）。定制变量：6 周 DASS 压力评分（远端结局，因为它是症状/临床结局的早期测量；不是机制变量）。干预选项：阶段 1 自主导向 vs 自主+非专业电话指导；阶段 2 无应答者继续阶段 1 vs 升级为 MI。决策规则：T1→T2 下降 ≥50%，或 T2 DASS &lt;16 → 应答者继续；否则无应答者进入阶段 2 随机化。近端变量可以是「是否学习并运用至少一种压力管理策略」；远端变量是 DASS 压力评分。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.2　SMART 的两次随机化</div>
<p>为什么第二次随机化只发生在无应答者（或部分应答者）中？如果所有人在决策点都重新随机，会失去什么？</p>
<details><summary>展开答案</summary>
<div>
<p>因为第二次随机化要回答的是「对无应答者，下一步继续还是升级更好」；只对需要决策的人随机，既符合临床逻辑，又避免让已经应答的人接受不必要的升级。若所有人在决策点都重新随机，会失去「应答者维持/降级」的临床路径，也可能让已获益者被随机到更强或更弱的干预，增加负担与伦理问题；同时，阶段 2 的比较不再以应答状态定义，策略估计的目标会改变。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.3　DASS 应答规则</div>
<p>T1=20、T2=15；T1=30、T2=16；T1=18、T2=10；T1=15、T2=14。按 CVD SMART 规则，哪些是应答者？为什么规则里的「或」会让解释变复杂？</p>
<details><summary>展开答案</summary>
<div>
<p>T1=20、T2=15：下降 25%，但 T2&lt;16 → 应答。T1=30、T2=16：下降 46.7%，且 T2 不低于 16 → 非应答。T1=18、T2=10：下降 44.4%，但 T2&lt;16 → 应答。T1=15、T2=14：下降 6.7%，但 T2&lt;16 → 应答。规则把「相对下降≥50%」与「绝对达标 T2&lt;16」合并；同一个「应答」标签下可能是大幅改善，也可能只是跨过绝对阈值。报告时应分开两类，否则会高估干预对高基线患者的相对效应。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.4　Coping-Together 二元组规则</div>
<p>一对二元组：患者 T0=8→T2=9，照护者 T0=4→T2=6。按规则这是应答者吗？如果患者 T0=8→T2=9，照护者 T0=6→T2=5 呢？</p>
<details><summary>展开答案</summary>
<div>
<p>第一对：患者上升 1 分（T0=8≥5，上升 1 即显著上升）；照护者上升 2 分（T0=4&lt;5，上升 2 即显著上升）。双方都没有下降≥1，且都有显著上升 → <b>非应答</b>。第二对：患者上升 1 分（显著上升），照护者下降 1 分；规则要求「一方下降≥1 且另一方无显著上升」，患者有显著上升 → <b>非应答</b>。注意「没有显著上升」不是「没有上升」；阈值取决于基线是否 &lt;5。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.5　决策点太早</div>
<p>为什么 6 周的决策点可能太早？如果延迟应答者被误判为无应答，会发生什么？作者建议怎样改？</p>
<details><summary>展开答案</summary>
<div>
<p>行为干预的应答可能需要更长时间；6 周时还没显现的改善会被判为无应答，导致不必要的升级、增加负担与退出，也高估「升级」策略的效果。作者建议把决策点后移，或测量两次：干预结束时先评早期应答，无应答者再等 2–3 周复评延迟应答；Sherwood et al. 在 3 次或 7 次治疗（共 20 次）后评估，任一时点的无应答者都可进入下一干预。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.6　假阳性应答</div>
<p>为什么在 SMART 中个体层面的测量误差不会像 RCT 那样「抵消」？霍桑效应和测试效应各举一个本章例子。</p>
<details><summary>展开答案</summary>
<div>
<p>RCT 用大样本估计组均值，随机测量误差在样本层面相互抵消；SMART 在决策点对每个个体判定应答，误差不会抵消，而且错误分类会决定阶段 2 干预，产生级联效应。霍桑效应：CVD SMART 中，筛查时的关注或获得干预的许诺使部分人在 T1 时压力已低于阈值，被误判为应答。测试效应：DASS 在 T0/T1/T2/T3 短时间测四次，反复测试本身可能改善评分，到 T3 的改善可能部分来自测量反应性。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.7　内部一致性 0.90 vs 0.70</div>
<p>为什么个体层面应答判定要求内部一致性 0.90，而组层面 0.70 就够？这个要求对量表选择有什么实际影响？</p>
<details><summary>展开答案</summary>
<div>
<p>组层面比较关心均值，误差在样本中抵消；个体层面判定关心单个人的分数是否跨过阈值，测量误差直接改变分类。内部一致性越低，个体分数的可信区间越宽，假阳性/假阴性应答越多。实际影响：需要选择更可靠、更长或更精确的量表，但这又可能与「临床可行、填写负担小」冲突；作者因此建议三角验证、选择适合个体测量的工具，并用近端变量辅助。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.8　干预提供者变化</div>
<p>为什么从非专业指导升级到 MI 会增加退出？Day et al. 的 41.7% 说明什么？Coping-Together 怎么应对？</p>
<details><summary>展开答案</summary>
<div>
<p>升级意味着更换干预提供者，患者与原来提供者的治疗关系断裂，满意度下降；Day et al. 报告更换提供者的无应答者退出率 41.7%，说明关系断裂是实际的留存风险。Coping-Together 在阶段 1 与阶段 2 提供者之间安排交接会议，促进过渡。设计升级路径时，要把「谁提供」当作干预的一部分，而不只是「强度」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.9　样本量</div>
<p>CVD SMART 阶段 1 每臂 29–30 人。若要在 0.5 SD 效应、双侧 alpha=0.05、80% 效能下比较两臂，需要多少人/臂？这说明预试验能回答什么、不能回答什么？</p>
<details><summary>展开答案</summary>
<div>
<p>约 63 人/臂（两臂 126；含 10% 脱落约 140）。CVD SMART 每臂 29–30 人，远低于确证 0.5 SD 效应所需；它能回答可行性、可接受性、流程与应答规则的初步表现，不能回答确证性疗效。把预试验的应答率差异当成疗效证据，会高估精度、低估不确定性。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.10　未来 SMART 的创新</div>
<p>列出作者提出的至少四项未来创新，并说明每项解决什么问题。</p>
<details><summary>展开答案</summary>
<div>
<p>（1）定制变量三角验证：近端+远端，减少单一变量的天花板/测量误差；（2）阶段 1 按早期或延迟应答随机化：捕捉延迟应答，减少误判；（3）配对 SMART 考虑患者与照护者是否用同一个定制变量：两者可能获益不同，需个体化；（4）处理配对中的溢出/干扰效应：一方的参与影响另一方结局，需要新的统计方法；（5）纳入基于偏好的成分：偏好影响依从、退出与满意度，可提高入组与留存。任答四项即可。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| SMART | 序贯多次赋值随机试验 | 多次随机化、按应答调整干预的试验 |
| adaptive intervention | 适应性干预 | 根据应答随时间调整的序贯干预 |
| dynamic treatment regime | 动态治疗方案 | 把「若…则…」规则形式化的治疗策略 |
| decision point | 决策点 | 考虑调整干预的时点 |
| tailoring variable | 定制变量 | 判断是否调整的依据 |
| baseline variable | 基线变量 | 首个决策点前的信息 |
| proximal variable | 近端变量 | 位于干预因果通路上的机制变量 |
| distal variable | 远端变量 | 关键临床结局的早期测量 |
| decision rule | 决策规则 | 何时、依据什么、如何调整 |
| responder / nonresponder | 应答者/无应答者 | 按预设规则分类 |
| stage 1 / stage 2 | 阶段 1/阶段 2 | SMART 的两次随机化阶段 |
| re-randomization | 再次随机化 | 决策点后对无应答者重新分配 |
| stepped care | 阶梯式照护 | 低强度先行，无应答者升级 |
| watchful waiting | 观察等待 | 主动监测，不立即给主动干预 |
| motivational interviewing (MI) | 动机访谈 | 专业人员主导的强化咨询 |
| Hawthorne effect | 霍桑效应 | 被关注/被许诺本身改变行为或评分 |
| testing effect | 测试效应 | 反复测量本身改变评分 |
| ceiling effect | 天花板效应 | 量表在高分端无法区分改善 |
| internal consistency | 内部一致性 | 量表题目测量的稳定性 |
| ITT | 意向治疗 | 按随机分配分析 |
| spillover / interference | 溢出/干扰效应 | 一人的干预影响另一人结局 |
| dyad | 二元组 | 患者-照护者配对 |
| DASS | 抑郁-焦虑-压力量表 | CVD SMART 的定制变量工具 |
| DT | 痛苦温度计 | Coping-Together 的定制变量工具 |

## 易错点

1. **把 SMART 当成「两次随机化的 RCT」**。它的目标是策略，阶段 2 比较在无应答者子群，直接当整体比较会引入选择偏倚。
2. **把决策点设得越早越好**。太早会误判延迟应答，导致不必要升级；作者建议后移或加延迟复评。
3. **把「应答」当成单一维度**。DASS 规则的「或」把相对下降与绝对达标混在一起；报告要分开。
4. **忽略个体层面测量误差**。RCT 的误差抵消逻辑不适用于 N=1 的应答判定；需要更高内部一致性（0.90）。
5. **把霍桑效应当成真实改善**。筛查关注、获得干预的许诺都可能让评分下降。
6. **忽略测试效应**。同一量表短时间反复测，评分改善可能来自测量反应性，不是干预。
7. **只调整强度，不考虑时机/形式**。Coping-Together 的最低指导对某些二元组仍过强；观察等待可能是更好的阶段 1 选项。
8. **忽略提供者变化**。升级换人会造成关系断裂与退出；要安排交接。
9. **把阶段 2 自主组当成「低强度=低负担」**。无应答者被随机到自主组后缺乏支持，退出率最高；需要维持计划。
10. **决策规则在研究中很复杂，到临床被简化**。简化后的规则若与试验规则不同，疗效可能受损；规则要一开始就简单、可实施。
11. **把预试验的应答率当疗效证据**。CVD SMART 每臂 29–30 人，远低于确证 0.5 SD 所需 63 人/臂。
12. **忽略配对 SMART 的溢出效应**。一方参与程度影响另一方结局，普通分析会低估/高估策略效应。

## 原书问题记录

1. **译本目录标题未译**：第 3 章在译本目录/索引页仍是英文原题，正文标题为「让慢性病管理的行为干预试验做到 SMART：使用序贯多次赋值随机试验（SMART）的经验教训」。本讲用正文中文标题（source_issues #4）。
2. **译本页码元信息**：本章文件头标「原书第 39–55 页」，是 PDF 物理页；印刷页是 **28–44**（减 11）。
3. **术语拼写**：译本正文有「MIBG+Bul/Mel」一类拼写问题仅见于第 2 章；本章未见同类错误。本章表格与正文的「DASS」「DT」「MI」缩写已在表注中给出。
4. **两项预试验的结果数据**：本章报告的是样本量、设计与经验教训，未给出完整的应答率/结局表；本讲的流程图与散点图均为**教学构造**，不冒充原书结果。

## 复习清单

- [ ] 能说出固定 RCT 在行为干预中的三个局限
- [ ] 能说出适应性干预的四个要素
- [ ] 能区分基线/近端/远端定制变量
- [ ] 能画出两阶段 SMART 的流程
- [ ] 能解释第二次随机化只发生在无应答者中的理由
- [ ] 能说出 SMART 相对 RCT 的四项优势
- [ ] 能说出 SMART 的样本量、ITT、退出与缺失代价
- [ ] 能复述 CVD SMART 的 N、两臂、决策点、应答规则
- [ ] 能复述 Coping-Together SMART 的 N、二元组、应答规则
- [ ] 能说出早期应答 vs 延迟应答的处理
- [ ] 能解释霍桑效应、测量误差、测试效应
- [ ] 能说出 0.90 vs 0.70 内部一致性的理由
- [ ] 能说出选择临床可行量表的三条标准
- [ ] 能说出电话 vs 在线施测的取舍
- [ ] 能说出强度、时机、形式、提供者变化的影响
- [ ] 能说出 41.7% 退出率的来源与应对
- [ ] 能说出参与时长翻倍的含义
- [ ] 能说出决策规则为什么要简单
- [ ] 能说出配对 SMART 的溢出效应与偏好设计
- [ ] 能说出预试验与确证试验的样本量差距
- [ ] 能说出三项未来 SMART 创新
- [ ] 能说出本章与第 2 章在「自适应对象」上的区别
- [ ] 能说出下一讲的主题

## 下一讲

第 4 章 **TULIP 2 主要终点的适应性调整**（印刷 45–55）。SMART 在**个体层面**根据应答调整干预；TULIP 2 则在**试验层面**把既往研究信息借入确证性试验，并在贝叶斯-频率派混合框架下调整主要终点。两者都涉及「用早期信息改变后续决策」，但一个改的是治疗序列，另一个改的是证据权重与终点定义。下一讲会把「借信息」的监管代价讲清楚。

> **读法建议**：读完本讲，先用图 3.1 把 N 设为 59、p 设为 40%，看看阶段 2 只有多少无应答者被再随机——这就是预试验「样本量小、每条路径更小」的直观含义。再读 3.4.2 的测量误差部分，理解为什么个体层面的应答判定比组层面比较更脆弱。
