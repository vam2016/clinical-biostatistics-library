# 第 5 章　临床试验中的门控程序

> 原书：第 5 章，Alex Dmitrienko、Ajit C. Tamhane，印刷页 165–191（PDF 179–205）。
> 定位：第 4 章处理「并列的多个终点」；本章处理「有先后、有父子结构的多族假设」。门控程序把 $\alpha$ 在族与族之间传递：主要分析通过之后，次要分析才获得检验资格；传递多少、怎么传递，决定了 FWER 与功效。
> 读法：5.2 的三个决策树是骨架，先看懂「谁能检验谁」；5.3 串联门控最简单，常退化为固定序列；5.4 并联门控是本章技术核心，错误率函数、可分性与截断 Holm 是三个关键词；5.5 树结构门控把前两者统一到 $R^S/R^P$ 与闭合权重算法。5.6 只讲软件，可最后读。

## 学习目标

读完这一讲，你应该能够：

1. 用自己的话区分串联、并联、树结构三类门控，并画出各自的决策树。
2. 写出三类门控的「通过条件」：串联用 $\max_j\tilde p_{ij}\le\alpha$，并联用 $\min_j\tilde p_{ij}\le\alpha$，树结构用 $R^S_{ij}$ 全拒绝且 $R^P_{ij}$ 至少一个拒绝。
3. 解释为什么「每个族内控制 FWER」不足以保证总 FWER，并用一个反例算出膨胀后的概率。
4. 计算单分支串联门控的校正 p 值，复算阿尔茨海默试验表 5.2。
5. 计算多分支 Bonferroni 串联门控的校正 p 值，复算 2 型糖尿病试验表 5.3。
6. 写出错误率函数 $e(I)$ 的定义、单调化 $e^*(I)$ 与可分性条件。
7. 写出截断 Holm 的临界值 $c_i$ 与错误率函数，解释 $\gamma=0$ 与 $\gamma=1$ 两个端点。
8. 实现多阶段并联门控算法 $\alpha_i=\alpha_{i-1}-e_{i-1}(A_{i-1})$，并推导 Bonferroni 与截断 Holm 的 $\alpha_i$。
9. 复算 EPHESUS 例子表 5.5，解释截断比例 $\gamma$ 如何在主要与次要终点之间做权衡。
10. 写出树结构门控的可检验条件，说明串联与并联如何成为它的特例。
11. 复述 Bonferroni 树结构门控的闭合框架与权重分配算法，复算表 5.6。
12. 为一个具体的多族试验选择门控程序，并写出选择理由、FWER 控制方式与样本量/功效代价。

## 先修检查

- **FWER 与闭检验**：第 2 讲的 FWER 定义、闭检验原则、固定序列、Holm/Hochberg。本章的并联门控直接建立在闭检验上；串联门控是固定序列的推广。
- **多终点**：第 4 讲的至少一个、全局、全或无、优效-非劣效四类目标。门控程序处理的不是「同一族的多个终点」，而是「多个族之间的先后关系」。
- **p 值与校正 p 值**：知道原始 p 值与校正 p 值的区别；本章大量使用 $\tilde p_{ij}$ 表示相对于全部 $m$ 个族的校正 p 值。
- **R 基础**：会写循环、矩阵、`expand.grid()`；本章 R 脚本用 64 个子集枚举复算树结构门控。

缺先修时，先补这五行：

$$H_I=\bigcap_{i\in I}H_i,\qquad \text{闭检验：在 }H_I\text{ 被拒绝的前提下才拒绝 }H_i.$$

$$\text{Bonferroni：}p_{(i)}\le\frac{\alpha}{n}\quad\Longrightarrow\quad\text{拒绝 }H_{(i)}.$$

$$\text{Holm：从 }p_{(1)}\text{ 开始，逐个与 }\frac{\alpha}{n-i+1}\text{ 比较，一旦不显著即停}.$$

$$\text{固定序列：按预设顺序在 }\alpha\text{ 下检验，前一个不显著就停}.$$

$$\text{校正 p 值：}\tilde p_i=\min\{\alpha':\text{在水平 }\alpha'\text{ 下拒绝 }H_i\}.$$

---

## 5.1 引言

临床试验的目标通常不是并列的，而是分层的：主要目标决定试验成败、支持监管声明、写进药品标签；次要目标（次要终点、亚组分析）起支持作用，为处方医生、患者、支付方提供附加信息。主要目标与次要目标构成一个**层次结构**，而不是一堆可以互换的假设。

对主要与次要分析这一族假阳性率，有两种态度：

- **途径 1：不保护。** 监管机构并不总是要求严格控制假阳性率。次要分析数量少，或次要分析与主要分析高度相关时，可以不调整。
- **途径 2：控制 FWER。** 把主要与次要分析放在同一个族里，控制至少一个假阳性的概率。这一途径正变得越来越重要：监管机构用它来界定注册试验中「虚假疗效声明」的可接受统计风险。

本章的门控方法属于途径 2。它让申办方能够：

- 对多个**有序**分析控制虚假结论的风险；
- 按层次结构从主要分析开始，序贯地考察次要分析。

这与监管观点一致：次要/支持性目标的发现，只有在主要目标达成时才有意义（O'Neill, 1997）。换句话说，如果主要终点没通过，次要终点的「显著」不能单独支撑一个标签声明；门控程序把这句话变成了可操作的统计规则。

一个常被忽略的细节：本章的门控程序针对**单个试验**。注册申报包通常包含两项确证性试验，每项试验可以独立应用门控；要论证次要发现写入标签，申办方需要用一致性论证，证明两项试验中经多重性调整的主要与次要分析结论相似。监管指南目前没有给出「跨多项试验合并次要发现」的规则。这一点在方案设计阶段就要写清，不能等两项试验做完再拼。

本章路线：

- 5.2 用三个临床试验引出串联、并联、树结构三类门控；
- 5.3 串联门控：全部通过才能进入下一族，常退化为固定序列；
- 5.4 并联门控：至少一个通过就能进入下一族，需要错误率函数与截断检验；
- 5.5 树结构门控：门控定义在假设层面，允许「同一族里有的假设可检验、有的不可检验」；
- 5.6 软件实现。

---

## 5.2 引例

构造门控程序的第一步，是把分析分成两个或两个以上的**族**（family），例如主要终点族 $F_1$ 与次要终点族 $F_2$。除最后一个族外，每个族都是一道门控：要进入下一族，必须先通过它。

### 5.2.1 含串联门控的临床试验

考虑一项 2 型糖尿病试验，三个治疗组：

- A 组：一种胰岛素治疗的新剂型；
- B 组：标准剂型；
- A+B 组：两种剂型的联合。

设 $\delta_1$ 是 A 与 B 的真实治疗差，$\delta_2$ 是 A+B 与 B 的真实治疗差。三个假设：

$$H_1:\delta_1\le-\gamma_1\quad\text{对}\quad K_1:\delta_1>-\gamma_1,$$

$$H_2:\delta_1\le0\quad\text{对}\quad K_2:\delta_1>0,$$

$$H_3:\delta_2\le-\gamma_2\quad\text{对}\quad K_3:\delta_2>-\gamma_2,$$

其中 $\gamma_1,\gamma_2>0$ 是非劣效界值。$H_1$ 是 A 对 B 的非劣效性，$H_2$ 是 A 对 B 的优效性，$H_3$ 是 A+B 对 B 的非劣效性。

**情形 1**：只比较 A 与 B，先非劣效、再优效。两个检验按固定顺序进行：$H_1$ 在 $\alpha$ 下检验，显著后才检验 $H_2$，也在 $\alpha$ 下。虽然做了两个检验，却不需要多重性调整——这是第 2 章固定序列程序的特殊情况。

**情形 2**：先检验 $H_1$，显著后同时检验 $H_2$ 与 $H_3$。这时不能再让三个检验都在 $\alpha$ 下进行。反例：设 $\delta_1=0$（新剂型与标准剂型相当），$\delta_2\le-\gamma_2$（联合剂型劣于标准剂型），而非劣效界值 $\gamma_1$ 很宽。于是 $H_1$ 几乎必然被拒绝，门控几乎必然通过；问题退化为在 $\alpha$ 下同时检验 $H_2$ 与 $H_3$。若两个检验独立，至少一个假阳性的概率是

$$1-(1-\alpha)^2=1-0.95^2=0.0975>0.05.$$

这就是「每个检验都在 $\alpha$ 下」的代价。情形 1 之所以安全，是因为它只在前一个显著后才做后一个，且后一个的结论不改变前一个的 $\alpha$；情形 2 的 $H_2$ 与 $H_3$ 是并列的，必须分摊 $\alpha$。

串联门控常见于有序终点：一个主要终点加若干关键次要终点，每个终点一个族，前一个族是后一个族的门控。类风湿关节炎的阿达木单抗试验按症状应答、疾病进展、身体功能排序；肿瘤试验常按总生存、无进展生存、肿瘤应答率、治疗失效时间、应答持续时间排序。这些顺序必须有临床依据，不能看完数据再排。

### 5.2.2 含并联门控的临床试验

考虑一项绝经后妇女的骨质疏松/乳腺癌试验，两个主要终点：

- 终点 1：椎骨骨折发生率；
- 终点 2：乳腺癌发生率；
- 终点 3（重要次要终点）：非椎骨骨折发生率。

原假设 $H_i:\delta_i\le0$ 对优效性 $K_i:\delta_i>0$，$i=1,2,3$。$F_1=\{H_1,H_2\}$ 是主要终点族，$F_2=\{H_3\}$ 是次要终点族。每个主要终点各支持一项独立的监管声明；只要至少一个主要终点有获益，试验就算阳性。因此 $F_1$ 是**并联门控**：至少拒绝一个假设，才能进入 $F_2$。

朴素做法：$F_1$ 内用 Bonferroni，$H_1,H_2$ 各在 $\alpha/2$ 下检验；只要有一个显著，$H_3$ 就在 $\alpha$ 下检验。这看似合理，实际会膨胀。设 $\delta_1$ 很大、$\delta_2=0$、$\delta_3=0$。$H_1$ 几乎必然显著，门控几乎必然通过；问题退化为 $H_2$ 在 $\alpha/2$、$H_3$ 在 $\alpha$ 下检验。若两者独立，

$$1-(1-\alpha/2)(1-\alpha)=1-0.975\times0.95=0.07375>0.05.$$

每个族内部都控制了 FWER，合起来却失控。原因：$F_1$ 的「未使用」$\alpha$ 没有以正确的方式传给 $F_2$；$H_1$ 的极大效应把门控变成了「必然通过」，而 $H_2$ 与 $H_3$ 仍各自消耗自己的 $\alpha$。

并联门控的典型场景：多个主要终点各自支持独立声明；多个剂量与对照比较，较高剂量的剂量-对照假设放在 $F_1$，作为其余剂量假设的门控。5.4 节给出控制 FWER 的一般程序。

### 5.2.3 含树结构门控的临床试验

树结构门控用于分析之间有明显逻辑关系的试验，比串联、并联更复杂。把 5.2.1 的联合治疗例子扩展为六个检验、四个阶段：

- 阶段 1：A 对 B 的非劣效性 $H_1$；
- 阶段 2：A 对 B 的优效性 $H_2$，以及 A+B 对 B 的非劣效性 $H_3$；
- 阶段 3：A+B 对 B 的优效性 $H_4$，以及 A+B 对 A 的非劣效性 $H_5$；
- 阶段 4：A+B 对 A 的优效性 $H_6$。

图 5.3（原书）给出决策树。关键逻辑：$H_4$ 当且仅当 $H_3$ 显著时才检验，$H_2$ 的结果被忽略；$H_6$ 依赖 $H_5$。这不是「整族通过」，也不是「族内至少一个通过」，而是**假设层面**的依赖。树结构门控就是为这类问题设计的；5.5 节给出形式化定义与权重算法。

```html
<div class="viz" data-viz id="viz-05-gate">
  <div class="viz-head">
    <p class="viz-title">图 5.1　串联门控与并联门控的通过条件</p>
    <p class="viz-sub">左边是串联：$F_1$ 中所有假设都拒绝，才检验 $F_2$。右边是并联：$F_1$ 中至少一个拒绝，就检验 $F_2$。拖动滑块改变 $F_1$ 的拒绝数，观察下游族何时获得检验资格。教学构造，用于对比 5.2.1 与 5.2.2 的决策树。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v5-rej">$F_1$ 中拒绝的假设数 <output id="v5-rej-out">2</output></label>
        <input type="range" id="v5-rej" min="0" max="2" step="1" value="2">
      </div>
    </div>
    <div class="viz-pair">
      <div>
        <p class="viz-panel-title">串联门控：全部拒绝才通过</p>
        <svg id="v5-serial" viewBox="0 0 340 250" role="img" aria-label="串联门控决策树">
          <rect x="70" y="24" width="200" height="58" rx="10" fill="none" stroke="currentColor" stroke-width="1.5"></rect>
          <text x="170" y="49" text-anchor="middle" font-size="15" fill="currentColor">F1：H11, H12</text>
          <text x="170" y="69" text-anchor="middle" font-size="12" fill="currentColor" opacity="0.7">主要终点族</text>
          <line x1="170" y1="82" x2="170" y2="150" stroke="currentColor" stroke-width="1.5"></line>
          <polygon points="170,158 164,146 176,146" fill="currentColor"></polygon>
          <text x="184" y="118" font-size="12" fill="currentColor">全部拒绝</text>
          <rect id="v5-serial-f2" x="70" y="166" width="200" height="58" rx="10" fill="none" stroke="currentColor" stroke-width="1.5"></rect>
          <text x="170" y="191" text-anchor="middle" font-size="15" fill="currentColor">F2：H3</text>
          <text id="v5-serial-status" x="170" y="211" text-anchor="middle" font-size="12" fill="currentColor">可检验</text>
        </svg>
      </div>
      <div>
        <p class="viz-panel-title">并联门控：至少一个拒绝即通过</p>
        <svg id="v5-parallel" viewBox="0 0 340 250" role="img" aria-label="并联门控决策树">
          <rect x="70" y="24" width="200" height="58" rx="10" fill="none" stroke="currentColor" stroke-width="1.5"></rect>
          <text x="170" y="49" text-anchor="middle" font-size="15" fill="currentColor">F1：H11, H12</text>
          <text x="170" y="69" text-anchor="middle" font-size="12" fill="currentColor" opacity="0.7">主要终点族</text>
          <line x1="170" y1="82" x2="170" y2="150" stroke="currentColor" stroke-width="1.5"></line>
          <polygon points="170,158 164,146 176,146" fill="currentColor"></polygon>
          <text x="184" y="118" font-size="12" fill="currentColor">至少一个拒绝</text>
          <rect id="v5-parallel-f2" x="70" y="166" width="200" height="58" rx="10" fill="none" stroke="currentColor" stroke-width="1.5"></rect>
          <text x="170" y="191" text-anchor="middle" font-size="15" fill="currentColor">F2：H3</text>
          <text id="v5-parallel-status" x="170" y="211" text-anchor="middle" font-size="12" fill="currentColor">可检验</text>
        </svg>
      </div>
    </div>
    <div class="viz-readout prose" id="v5-gate-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>下游族可检验</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>下游族被阻断</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var slider = document.getElementById("v5-rej");
    var out = document.getElementById("v5-rej-out");
    var read = document.getElementById("v5-gate-readout");
    if (!slider || !read) return;
    var sf2 = document.getElementById("v5-serial-f2");
    var pf2 = document.getElementById("v5-parallel-f2");
    var ss = document.getElementById("v5-serial-status");
    var ps = document.getElementById("v5-parallel-status");

    function draw() {
      var k = +slider.value;
      out.textContent = k;
      var serialPass = k === 2;
      var parallelPass = k >= 1;
      sf2.setAttribute("stroke", serialPass ? "var(--accent)" : "var(--line-strong)");
      sf2.setAttribute("fill", serialPass ? "var(--accent-soft)" : "none");
      sf2.setAttribute("stroke-dasharray", serialPass ? "none" : "5 5");
      pf2.setAttribute("stroke", parallelPass ? "var(--accent)" : "var(--line-strong)");
      pf2.setAttribute("fill", parallelPass ? "var(--accent-soft)" : "none");
      pf2.setAttribute("stroke-dasharray", parallelPass ? "none" : "5 5");
      ss.textContent = serialPass ? "可检验" : "被阻断";
      ps.textContent = parallelPass ? "可检验" : "被阻断";
      var msg = "当前 $F_1$ 拒绝 " + k + " 个假设。";
      msg += "串联门控：" + (serialPass ? "<b>通过</b>，$F_2$ 可检验。" : "<b>不通过</b>，$F_2$ 被阻断。");
      msg += "并联门控：" + (parallelPass ? "<b>通过</b>，$F_2$ 可检验。" : "<b>不通过</b>，$F_2$ 被阻断。");
      if (k === 1) {
        msg += "<br><b>分岔点：</b>只拒绝一个假设时，串联不通过、并联通过。这就是 5.2.1 与 5.2.2 的核心差别。";
      }
      read.innerHTML = msg;
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 5.3 串联门控程序

### 5.3.1 一般串联门控框架

把分析按层次分成 $m$ 个族 $F_1,\ldots,F_m$。$F_i$ 中有 $n_i$ 个假设 $H_{i1},\ldots,H_{in_i}$，权重 $w_{i1},\ldots,w_{in_i}$（非负、和为 1），原始 p 值 $p_{i1},\ldots,p_{in_i}$，校正 p 值 $\tilde p_{i1},\ldots,\tilde p_{in_i}$。注意：校正 p 值是相对于全部 $m$ 个族定义的，不是只在族内校正。

**串联门控**：$F_i$ 中的所有假设都必须被拒绝，才能检验 $F_{i+1}$。用校正 p 值写，通过条件是

$$\max_{j=1,\ldots,n_i}\tilde p_{ij}\le\alpha,\qquad i=1,\ldots,m-1.$$

如果某个族里有一个假设没通过，整个下游都被阻断；不是「扣掉一点 $\alpha$ 继续」，而是「停止」。

串联门控与固定序列的关系：如果每个族只有一个假设，条件变成 $\tilde p_i\le\alpha$ 逐个通过，这正是固定序列。串联门控是固定序列从「单个假设」到「一组假设」的推广；在最简单的单分支形式下，族内用 IU 检验（每个假设都在 $\alpha$ 下检验，全部显著才通过），不需要族内多重性调整，因为族与族之间是「全有或全无」的门。多分支版本会用 Bonferroni 在分支间分摊 $\alpha$，见 5.3.3。

常见场景：终点可按重要性从高到低排序。阿达木单抗试验按症状应答、疾病进展、身体功能排序；肿瘤试验按总生存、无进展生存、肿瘤应答率、治疗失效时间、应答持续时间排序。顺序必须有临床依据，并在揭盲前写进方案。

### 5.3.2 单分支串联门控

单分支指多个分析构成一条假设序列。在每个 $F_i$（$i=1,\ldots,m-1$）内，用交并（IU）检验：

- 若 $p_{ij}\le\alpha$ 对所有 $j=1,\ldots,n_i$ 成立，拒绝 $F_i$ 中全部假设；
- 否则保留 $F_i$ 中全部假设。

最后一个族 $F_m$ 可以用任何控制 FWER 的多重检验（Bonferroni、Holm、Hochberg 等）。

记 $p_i^*=\max_{j=1,\ldots,n_i}p_{ij}$ 为 $F_i$ 中的最大 p 值，$p'_{mj}$ 为最后族所用检验给 $H_{mj}$ 的校正 p 值。则

$$\tilde p_{ij}=\begin{cases}
\max(p_1^*,\ldots,p_i^*), & i=1,\ldots,m-1,\\[4pt]
\max(p'_{mj},\,p_1^*,\ldots,p_{m-1}^*), & i=m.
\end{cases}$$

为什么是最大值？要在水平 $\alpha$ 下拒绝 $H_{ij}$，必须同时满足两件事：前面每个族都通过（每个 $p_k^*\le\alpha$），且 $H_{ij}$ 在最后族里显著（$p'_{mj}\le\alpha$）。满足这些条件的最小 $\alpha$ 就是这些 p 值的最大值。这个公式是 Westfall–Young 校正 p 值定义在本程序上的直接结果。

**阿尔茨海默试验**（表 5.2）。四个终点：主要终点 P1（ADAS-Cog）、P2（CIBIC），次要终点 S1（生化）、S2（影像）。$F_1=\{P1,P2\}$ 是串联门控，$F_2=\{S1,S2\}$ 用 Holm。双侧原始 p 值：

| 族 | 终点 | 原始 p | 校正 p |
|---|---|---|---|
| $F_1$ | P1 | 0.023 | 0.023* |
| $F_1$ | P2 | 0.018 | 0.023* |
| $F_2$ | S1 | 0.014 | 0.028* |
| $F_2$ | S2 | 0.106 | 0.106 |

计算：$p_1^*=\max(0.023,0.018)=0.023$，所以两个主要终点的校正 p 都是 0.023，均显著，门控通过。$F_2$ 的 Holm：排序后 S1 0.014、S2 0.106；S1 的 Holm 校正 p 为 $2\times0.014=0.028$，S2 为 $\max(0.028,0.106)=0.106$。再与门控的 0.023 取最大：S1 $\max(0.028,0.023)=0.028$，S2 $\max(0.106,0.023)=0.106$。结论：两个主要终点与 S1 显著，S2 不显著；申办方可以论证把 P1、P2、S1 写入标签。

注意：表 5.2 的 S1 校正 p 是 0.028，不是 0.014；这是 Holm 的两倍，不是门控造成的。门控只把下限抬到 0.023，S1 的 0.028 本来就高于它。

### 5.3.3 多分支串联门控

多分支出现在剂量探索试验：每个剂量与对照的比较是一个分支，分支内多个终点按顺序检验。设 $m$ 个族、每族 $n$ 个假设（$n_1=\cdots=n_m=n$），第 $j$ 个分支包含 $H_{1j},\ldots,H_{mj}$。基于 Bonferroni 的程序：

- 先以 $\alpha/n$ 检验 $H_{1j}$；
- 若拒绝，再以 $\alpha/n$ 检验 $H_{2j}$；
- 一般地，$H_{ij}$ 被拒绝，当且仅当

$$p_{kj}\le\frac{\alpha}{n}\quad\text{对一切 }k=1,\ldots,i.$$

直观：$n$ 个分支平分 $\alpha$，每个分支内部是固定序列，所以每个检验都用 $\alpha/n$。分支之间是 Bonferroni，分支内部是串联。

校正 p 值有一个简单的闭式（教学推导，原书用直接计算算法）：

$$\tilde p_{ij}=n\max_{k=1,\ldots,i}p_{kj}.$$

因为要在水平 $\alpha$ 下拒绝 $H_{ij}$，需要 $p_{kj}\le\alpha/n$ 对所有 $k\le i$ 成立，即 $\alpha\ge n\max_{k\le i}p_{kj}$。这个式子与表 5.3 逐格吻合。

**2 型糖尿病试验**（表 5.3）。三个剂量 L、M、H 对安慰剂 P，三个有序终点 E1（HbA1c）、E2（空腹血糖）、E3（HDL）。三个分支：H-P、M-P、L-P。双侧 $\alpha=0.05$，每族 3 个假设，所以每个检验的水平是 $0.05/3=0.0167$。

| 族 | 终点 | 比较 | 原始 p | 校正 p |
|---|---|---|---|---|
| $F_1$ | E1 | L vs P | 0.0176 | 0.0528 |
| $F_1$ | E1 | M vs P | 0.0108 | 0.0324* |
| $F_1$ | E1 | H vs P | 0.0052 | 0.0156* |
| $F_2$ | E2 | L vs P | 0.0128 | 0.0528 |
| $F_2$ | E2 | M vs P | 0.0259 | 0.0777 |
| $F_2$ | E2 | H vs P | 0.0093 | 0.0279* |
| $F_3$ | E3 | L vs P | 0.0511 | 0.1533 |
| $F_3$ | E3 | M vs P | 0.0058 | 0.0777 |
| $F_3$ | E3 | H vs P | 0.0099 | 0.0297* |

读表：

- E1：M 与 H 显著（校正 p 0.0324、0.0156），L 不显著（0.0528）。L 分支在第一步就被剔除。
- E2：只对 E1 显著的剂量 M、H 检验。M 的 E2 校正 p 0.0777，不显著，M 分支停止；H 的 E2 校正 p 0.0279，显著，继续。
- E3：只对 E1、E2 都显著的 H 检验。H 的 E3 校正 p 0.0297，显著。

结论：H 在三个终点上都优于安慰剂；M 只在 E1 上优于安慰剂；L 没有终点显著。这正是「分支内固定序列 + 分支间 Bonferroni」想要的结果：标签可以写 H 的三个终点，但不能写 M 的 E2/E3。

### 5.3.4 其他串联门控程序

- 分支长度可以不等：一项治疗与多个对照比较时，不同分支的族数可能不同。算法要按分支分别处理，不能硬套 $n_1=\cdots=n_m$。
- 分支内可以用 Hochberg、Dunnett 等检验，而不只是 Bonferroni；Quan、Luo and Capizzi (2005) 讨论了基于 Hochberg 的版本，Dmitrienko et al. (2006a) 讨论了基于 Dunnett 的版本。
- 单分支串联门控的优点是简单、无需族内调整；多分支版本用 Bonferroni 连接分支，仍有分支间调整。缺点是顺序必须正确，靠前终点功效不足会产生「多米诺效应」，把后面真正有用的终点一起拖死。第 4 章固定序列的优缺点在这里同样适用。

---

## 5.4 并联门控程序

### 5.4.1 一般并联门控框架

**并联门控**：$F_i$ 中至少有一个假设被拒绝，才能检验 $F_{i+1}$。用校正 p 值写，通过条件是

$$\min_{j=1,\ldots,n_i}\tilde p_{ij}\le\alpha,\qquad i=1,\ldots,m-1.$$

与串联的「全部拒绝」相对，并联只要求「至少一个」。这更符合多个主要终点各自支持独立声明的场景：一个终点成功，试验就算阳性，次要终点随之获得检验资格。

但「至少一个」也意味着 $\alpha$ 的传递更复杂。5.2.2 的朴素做法在族内用 Bonferroni、族间直接把 $\alpha$ 给下一族，会膨胀到 0.07375（独立时）。原因不是族内没控制，而是族间没有正确计算「上一族用掉了多少 $\alpha$、还剩多少」。这正是错误率函数要解决的问题。

早期的并联门控用闭检验完全枚举所有交集假设，检验 $n$ 个假设需要 $2^n$ 量级的步骤，缺乏透明性。后续研究表明一大类并联门控有逐步形式，可以用多阶段算法实现；本节讲 Dmitrienko、Tamhane and Wiens (2008) 的多阶段框架。

### 5.4.2 多阶段并联门控

#### 错误率函数

考虑一个族里的 $n$ 个原假设 $H_1,\ldots,H_n$。对下标集 $I\subseteq N=\{1,\ldots,n\}$，多重检验的**错误率函数**定义为：在 $H_I=\bigcap_{i\in I}H_i$ 下，检验 $H_i$（$i\in I$）时至少犯一个 Ⅰ 类错误的最大概率：

$$e(I)=\sup_{H_I}P\left(\bigcup_{i\in I}\{\text{拒绝 }H_i\}\mid H_I\right).$$

性质：

- $e(\varnothing)=0$，$e(N)=\alpha$；
- 单调性：$I\subseteq J\Rightarrow e(I)\le e(J)$。若原函数不单调，用
  $$e^*(I)=\max_{I'\subseteq I}e(I')$$
  强制单调；
- **可分性**：若对所有真子集 $I\subset N$ 都有 $e(I)<\alpha$，称检验可分。Bonferroni 可分，因为 $e(I)=\alpha|I|/n<\alpha$（$|I|<n$）。

可分性是并联门控的关键：只有可分检验，才能在「上一族还有假设被保留」时，把严格小于 $\alpha$ 的份额传给下一族；如果 $e(I)$ 对某个真子集也等于 $\alpha$，上一族没全通过时下一族就拿不到任何剩余，门控退化为「全或无」。

#### 截断 Holm 与截断 Hochberg

大多数常用检验（Holm、Hochberg 等）不可分。构造可分检验的办法，是把它们的临界值与 Bonferroni 的临界值取凸组合，得到**截断检验**。设有序 p 值 $p_{(1)}\le\cdots\le p_{(n)}$，截断 Holm 的临界值为

$$c_i=\left[\frac{\gamma}{n-i+1}+\frac{1-\gamma}{n}\right]\alpha,\qquad i=1,\ldots,n,\quad 0\le\gamma<1.$$

- $\gamma=0$：$c_i=\alpha/n$，退化为 Bonferroni；
- $\gamma=1$：$c_i=\alpha/(n-i+1)$，退化为 Holm；
- $0<\gamma<1$：介于两者之间，一致强于 Bonferroni、弱于 Holm。

截断 Holm 是逐步下降：从 $H_{(1)}$ 开始，若 $p_{(1)}\le c_1$ 则拒绝并继续；一般地，若 $p_{(j)}\le c_j$ 对所有 $j\le i$ 成立，拒绝 $H_{(i)}$，否则保留 $H_{(i)},\ldots,H_{(n)}$。它的错误率函数是

$$e(I)=\left[\gamma+(1-\gamma)\frac{|I|}{n}\right]\alpha,\qquad |I|>0.$$

截断 Hochberg 用同一组 $c_i$，但做成逐步上升；$\gamma=0$ 退化为 Bonferroni，$\gamma=1$ 退化为 Hochberg。它的 $e(I)$ 公式在附录：$e(I)=1-P(a_1,\ldots,a_k)$，$k=|I|$，$P$ 由均匀顺序统计量 $U_{(1)}<\cdots<U_{(k)}$ 的递推公式计算（Sen, 1999）；两个假设时与截断 Holm 相同。本教程不展开这个递推，因为第 5 章的例子只用截断 Holm；需要实现截断 Hochberg 时，按附录公式或调用现成实现。

#### 多阶段算法

设 $F_1,\ldots,F_m$ 是 $m$ 个族，$F_i$（$i<m$）是并联门控。$A_i$ 是 $F_i$ 中被保留假设的下标集，$e_i(I)$ 是 $F_i$ 所用检验的错误率函数。

- $F_1$：用任何控制 FWER 的**可分**检验，在 $\alpha_1=\alpha$ 下检验；
- $F_i$（$i=2,\ldots,m-1$）：用任何控制 FWER 的可分检验，在
  $$\alpha_i=\alpha_{i-1}-e_{i-1}(A_{i-1})$$
  下检验；
- $F_m$：用任何在 $F_m$ 内控制 FWER 的检验，在
  $$\alpha_m=\alpha_{m-1}-e_{m-1}(A_{m-1})$$
  下检验。

两个重要性质：

- **并联门控条件**：若 $F_{i-1}$ 中所有假设都被保留，则 $A_{i-1}=N_{i-1}$，$e_{i-1}(A_{i-1})=\alpha_{i-1}$，于是 $\alpha_i=0$，$F_i$ 什么也不能拒绝。这正是「至少一个通过才能进入下一族」。
- **独立性条件**：逐步形式使 $F_i$ 的拒绝决定与 $F_{i+1},\ldots,F_m$ 的决定独立。这与监管要求「主要分析独立于次要分析」一致；若放弃这个条件，可以提高第一族的功效，但程序更复杂。

#### $\alpha$ 如何传递

若 $F_i$（$i<m$）用 Bonferroni，$r_{i-1}$ 是 $F_{i-1}$ 中拒绝的假设数，则

$$\alpha_i=\frac{r_{i-1}}{n_{i-1}}\alpha_{i-1}.$$

也就是说，$F_i$ 拿到的份额，是前面各族「拒绝比例」的乘积。只有全部拒绝，才把全部 $\alpha$ 传下去。

若用截断 Holm，截断比例为 $\gamma_{i-1}$，则

$$\alpha_i=\begin{cases}
(1-\gamma_{i-1})\dfrac{r_{i-1}}{n_{i-1}}\alpha_{i-1}, & r_{i-1}<n_{i-1},\\[8pt]
\alpha_{i-1}, & r_{i-1}=n_{i-1}.
\end{cases}$$

若还有假设被保留（$r<n$），只有 $(1-\gamma)r/n$ 的份额传下去；若全部拒绝，全部 $\alpha$ 传下去。$\gamma$ 越接近 1，截断检验越接近 Holm、族内功效越高，但「没全通过」时传给下一族的份额越小。这就是 5.4.3 要看的权衡。

#### 校正 p 值的直接计算

多阶段门控的校正 p 值可以用直接计算算法：在 $[0,1]$ 上取 $K$ 个水平网格，对每个水平跑一遍程序，记录每个假设第一次被拒绝的水平。$H_{ij}$ 的校正 p 值是最小的 $k$（$1\le k\le K$）使得 $H_{ij}$ 在总体水平 $k\alpha/K$ 下被拒绝。$K=100{,}000$ 可给出 4 位小数；每轮只需 $O(n)$ 次运算。

特殊情形有递归公式（Guilbaud, 2007）。本教程不展开递归推导：它依赖「被保留假设数」的分段讨论，写错一个下标就会让整张表偏移。R 脚本统一用直接计算算法，按定义在水平网格上找每个假设第一次被拒绝的位置；需要递归实现时，回查原书 5.4.2 节或 Guilbaud (2007)。

### 5.4.3 心血管临床试验示例

EPHESUS 试验（Pitt et al., 2003）评估依普利酮对重度心力衰竭患者发病率与死亡率的影响。两个族：

- $F_1$：全因死亡率（P1）、心血管死亡率加心血管住院（P2）；
- $F_2$：心血管死亡率（S1）、全因死亡率加全因住院（S2）。

$F_1$ 是并联门控，$\alpha=0.05$，族内等权。表 5.4 给两组双侧 p 值（仅作说明）：

| 族 | 假设 | 终点 | 情形 1 | 情形 2 |
|---|---|---|---|---|
| $F_1$ | $H_{11}$ | P1 | 0.0121 | 0.0121 |
| $F_1$ | $H_{12}$ | P2 | 0.0337 | 0.0872 |
| $F_2$ | $H_{21}$ | S1 | 0.0084 | 0.0084 |
| $F_2$ | $H_{22}$ | S2 | 0.0160 | 0.0160 |

$F_1$ 用截断 Holm（$n=2$），$F_2$ 用普通 Holm。取 $\gamma=0.25$，$\alpha_1=0.05$：

$$c_1=\left[\frac{0.25}{2}+\frac{0.75}{2}\right]0.05=0.025,$$

$$c_2=\left[\frac{0.25}{1}+\frac{0.75}{2}\right]0.05=0.03125.$$

$p_{11}=0.0121<0.025$，拒绝 $H_{11}$；$p_{12}=0.0337>0.03125$，保留 $H_{12}$。所以 $A_1=\{H_{12}\}$，$|A_1|=1$，

$$e_1(A_1)=\left[0.25+0.75\times\frac12\right]0.05=0.03125,$$

$$\alpha_2=0.05-0.03125=0.01875.$$

$F_2$ 的 Holm：$p_{21}=0.0084\le0.01875/2=0.009375$，$p_{22}=0.0160\le0.01875$，两个都拒绝。于是四个终点中，P1、S1、S2 显著，P2 不显著。

表 5.5 给出 $\gamma=0,0.25,0.5,0.75$ 的校正 p 值（情形 1/2）。关键模式：

- P1 的校正 p 恒为 0.0242，因为 $c_1=\alpha/2$ 不依赖 $\gamma$；
- P2 的校正 p 随 $\gamma$ 下降：0.0674→0.0539→0.0449→0.0385。$\gamma$ 越大，第二主要终点的临界值越高；
- 情形 1 的 S1/S2 校正 p 先升后降：0.0336→0.0448→0.0449→0.0385。原因：$\gamma$ 从 0 到 0.25，P2 仍不显著，传给 $F_2$ 的份额从 $0.5\alpha$ 降到 $0.375\alpha$，S1/S2 变差；$\gamma$ 到 0.5 时 P2 显著，两个主要终点都通过，全部 $\alpha$ 传给 $F_2$，S1/S2 又变好；$\gamma=0.75$ 时 P2 的校正 p 降到 0.0385，仍显著，S1/S2 与 P2 同为 0.0385。
- 情形 2 只有 P1 显著，P2 始终不显著，传给 $F_2$ 的份额是 $(1-\gamma)\alpha/2$，随 $\gamma$ 递减；所以 S1/S2 校正 p 随 $\gamma$ 稳步上升：0.0336→0.0448→0.0672→0.0997。$\gamma=0.5$ 时 S1/S2 已经不显著（0.0672>0.05）。

这个例子说明：**截断参数不是「越大越好」或「越小越好」**。主要终点效应一致大时，$\gamma$ 接近 1 可以让第二主要终点也显著，并把全部 $\alpha$ 传给次要族；主要终点效应参差时，$\gamma$ 大反而让没通过的主要终点卡住份额，次要终点吃亏。实际选择 $\gamma$ 应在揭盲前用模拟，在合理的效应量假设下最大化一个明确的功效函数（拒绝全部不真假设的概率，或至少拒绝一个的概率）。

```html
<div class="viz" data-viz id="viz-05-gamma">
  <div class="viz-head">
    <p class="viz-title">图 5.2　截断比例 $\gamma$ 如何改变显著性水平</p>
    <p class="viz-sub">两条细线是 $F_1$ 中 P1、P2 的临界值：P1 恒为 $\alpha/2=0.025$，P2 为 $(1+\gamma)\alpha/2$。粗线是传给 $F_2$ 的 $\alpha_2$：情形 1 在 P2 变显著时跳到 0.05；情形 2 始终只有 P1 显著，$\alpha_2$ 随 $\gamma$ 下降。数据取自表 5.4/5.5，教学重绘（原书图 5.8，印刷页 185）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v5-scenario">情形</label>
        <select id="v5-scenario">
          <option value="1">情形 1：P1、P2 效应都大</option>
          <option value="2">情形 2：只有 P1 效应大</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v5-gamma">截断比例 $\gamma$ <output id="v5-gamma-out">0.25</output></label>
        <input type="range" id="v5-gamma" min="0" max="1" step="0.01" value="0.25">
      </div>
    </div>
    <div id="v5-gamma-chart"></div>
    <div class="viz-readout prose" id="v5-gamma-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>P1 临界值</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>P2 临界值</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>传给 F2 的 α2</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v5-gamma-chart");
    if (!host || !window.MTest) return;
    var T = window.MTest;
    var scEl = document.getElementById("v5-scenario");
    var gEl = document.getElementById("v5-gamma");
    var gOut = document.getElementById("v5-gamma-out");
    var read = document.getElementById("v5-gamma-readout");
    var alpha = 0.05;
    var p11 = 0.0121, p12a = 0.0337, p12b = 0.0872;
    var p21 = 0.0084, p22 = 0.0160;

    function alpha2(g, p12) {
      var c2 = (1 + g) * alpha / 2;
      return p12 <= c2 ? alpha : alpha - c2;
    }

    function draw() {
      var sc = scEl.value === "2" ? 2 : 1;
      var p12 = sc === 1 ? p12a : p12b;
      var g = +gEl.value;
      gOut.textContent = g.toFixed(2);

      var chart = new T.Chart(host, {
        height: 360,
        margin: { top: 24, right: 26, bottom: 52, left: 64 },
        xLabel: "截断比例 γ",
        yLabel: "显著性水平",
        xDomain: [0, 1],
        yDomain: [0, 0.055],
        xTickValues: [0, 0.25, 0.5, 0.75, 1],
        yTickValues: [0, 0.025, 0.05],
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(3); }
      });
      chart.setScales([0, 1], [0, 0.055]).axes();

      chart.line([[0, alpha / 2], [1, alpha / 2]], { color: "var(--series-3)", width: 2, dash: "6 4" });
      chart.line([[0, alpha / 2], [1, alpha]], { color: "var(--series-2)", width: 2, dash: "6 4" });

      var jump = 2 * p12 / alpha - 1;
      var pts;
      if (sc === 1 && jump > 0 && jump < 1) {
        pts = [[0, alpha / 2], [jump, alpha / 2 * (1 - jump)], [jump, alpha], [1, alpha]];
      } else {
        pts = [[0, alpha / 2], [1, 0]];
      }
      chart.line(pts, { color: "var(--accent)", width: 3 });
      if (sc === 1 && jump > 0 && jump < 1) {
        chart.vline(jump, { color: "var(--accent)", dash: "3 4", opacity: 0.6 });
        chart.label(jump, 0.052, "精确跳点 " + jump.toFixed(3), { anchor: "start", dx: 6, dy: 0, color: "var(--accent)" });
      }

      var c2 = (1 + g) * alpha / 2;
      var a2 = alpha2(g, p12);
      chart.vline(g, { color: "var(--ink)", dash: "2 4", opacity: 0.5 });
      chart.dots([[g, alpha / 2], [g, c2], [g, a2]], { color: "var(--ink)", r: 4 });

      var p2sig = p12 <= c2;
      var s1 = p21 <= a2 / 2;
      var s2 = p22 <= a2;
      var msg = "情形 " + sc + "，$\\gamma=" + g.toFixed(2) + "$：P1 临界值 $0.0250$；P2 临界值 $(1+\\gamma)\\alpha/2=" + c2.toFixed(4) + "$。";
      msg += "P2 原始 p 值 $=" + p12.toFixed(4) + "$，所以 P2 " + (p2sig ? "<b>显著</b>" : "<b>不显著</b>") + "。";
      msg += "传给 $F_2$ 的 $\\alpha_2=" + a2.toFixed(5) + "$。";
      msg += "在 $F_2$ 的 Holm 检验下，S1 " + (s1 ? "<b>显著</b>" : "<b>不显著</b>") +
        "（$p_{21}=0.0084$ 对 $\\alpha_2/2=" + (a2 / 2).toFixed(5) + "$），S2 " + (s2 ? "<b>显著</b>" : "<b>不显著</b>") +
        "（$p_{22}=0.0160$ 对 $\\alpha_2=" + a2.toFixed(5) + "$）。";
      if (sc === 1) {
        msg += "<br>情形 1 的跳点：P2 变显著时 $\\alpha_2$ 从 $0.025(1-\\gamma)$ 跳到 $0.05$。用 $p_{12}=0.0337$ 解 $(1+\\gamma)0.025=0.0337$，得 $\\gamma=0.348$。原书文字写「在 $\\gamma=0.3$ 处跳跃」，与这个精确值不一致，见「原书问题记录」。";
      } else {
        msg += "<br>情形 2 中 P2 永远不会显著（$0.0872>0.05$），所以 $\\alpha_2$ 一直按 $0.025(1-\\gamma)$ 下降；$\\gamma$ 越大，次要终点越吃亏。";
      }
      read.innerHTML = msg;
    }
    scEl.addEventListener("change", draw);
    gEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 5.5 树结构门控程序

### 5.5.1 一般树结构门控框架

串联门控在**族**的层面定义：整个 $F_i$ 通过，才进入 $F_{i+1}$。并联门控也在族的层面定义：$F_i$ 至少一个通过，就进入 $F_{i+1}$。树结构门控把门控下沉到**假设**层面：同一个族里，$H_{i1}$ 可能可检验，$H_{i2}$ 可能不可检验。

对 $F_i$ 中的假设 $H_{ij}$（$i=2,\ldots,m$），定义两个集合：

- $R_{ij}^S$：**串联拒绝集**，来自 $F_1,\ldots,F_{i-1}$；
- $R_{ij}^P$：**并联拒绝集**，也来自 $F_1,\ldots,F_{i-1}$。

两个集合至少一个非空，且不妨设不相交。$H_{ij}$ 可检验，当且仅当

$$\text{（1）}R_{ij}^S\text{ 中所有假设都被拒绝；}\qquad\text{（2）}R_{ij}^P\text{ 中至少一个假设被拒绝。}$$

- 若 $R_{ij}^S=F_{i-1}$ 且 $R_{ij}^P=\varnothing$，就是串联门控：上一族全拒绝；
- 若 $R_{ij}^S=\varnothing$ 且 $R_{ij}^P=F_{i-1}$，就是并联门控：上一族至少一个拒绝；
- 若两个集合都非空，就是「串联 + 并联」的混合：上一族某个子集全拒绝，另一个子集至少一个拒绝。

例：两族问题，$F_1=\{H_{11},H_{12},H_{13}\}$，$F_2=\{H_{21}\}$。若

$$R_{21}^S=\{H_{11}\},\qquad R_{21}^P=\{H_{12},H_{13}\},$$

则 $H_{21}$ 可检验，当且仅当 $H_{11}$ 被拒绝，且 $H_{12},H_{13}$ 中至少一个被拒绝。这就是图 5.9（原书）的结构：实线表示串联连接，虚线表示并联连接。

#### 基于闭合原则的 Bonferroni 树门控

Dmitrienko、Wiens、Tamhane and Wang (2007) 用闭检验构造树门控：

1. 对 $m$ 个族的全部假设，列出所有非空交集假设 $H$；
2. 对每个 $H$，用一个加权 Bonferroni 检验：
   $$p_H=\min_{i,j}\frac{p_{ij}}{v_{ij}(H)},$$
   其中 $v_{ij}(H)$ 是 $H$ 下 $H_{ij}$ 的权重；若 $v_{ij}(H)=0$，令 $p_{ij}/v_{ij}(H)=1$；
3. $H_{ij}$ 的校正 p 值，是所有包含 $H_{ij}$ 的交集假设的 $p_H$ 的最大值。

权重 $v_{ij}(H)$ 不是随便给的，要满足树结构的逻辑限制。附录算法：

- 定义 $\delta_{ij}(H)=1$ 若 $H$ 包含 $H_{ij}$，否则 0；
- 定义 $\xi_{ij}(H)=0$ 若 $H$ 包含 $R_{ij}^S$ 中至少一个假设，或包含 $R_{ij}^P$ 中全部假设；否则 $\xi_{ij}(H)=1$。直观：如果串联集没全通过，或并联集一个都没通过，这个假设在 $H$ 下不应分到权重；
- 族 $F_1$：$v_{1j}(H)=v_1^*(H)w_{1j}\delta_{1j}(H)$，$v_1^*=1$；剩余权重
  $$v_2^*(H)=v_1^*(H)\left(1-\sum_{j=1}^{n_1}w_{1j}\delta_{1j}(H)\right);$$
- 族 $F_k$（$k=2,\ldots,m-1$）：
  $$v_{kj}(H)=v_k^*(H)w_{kj}\delta_{kj}(H)\xi_{kj}(H),$$
  $$v_{k+1}^*(H)=v_k^*(H)\left(1-\sum_{j=1}^{n_k}w_{kj}\delta_{kj}(H)\right);$$
- 族 $F_m$：
  $$v_{mj}(H)=\frac{v_m^*(H)w_{mj}\delta_{mj}(H)\xi_{mj}(H)}{\sum_{l=1}^{n_m}w_{ml}\delta_{ml}(H)\xi_{ml}(H)}.$$

算法假定 $0/0=0$。这个权重分配保证：如果 $H$ 不包含某个假设，或该假设的门控条件不满足，它分不到权重；剩余权重按族顺序往上传。

**一个重要的修正。** Dmitrienko、Tamhane、Liu and Wiens (2008) 指出，Dmitrienko、Wiens、Tamhane and Wang (2007) 的早期权重算法可能违背树门控性质：即使 $R_{ij}^S$ 中有假设被保留，或 $R_{ij}^P$ 中全部被保留，下游某个假设仍可能被拒绝。原因是权重在闭包的不同交集之间不一定单调。修正办法是加一条**单调性条件**，并采用满足该条件的权重分配算法（Dmitrienko、Tamhane and Liu, 2008；Kordzakhia et al., 2008）。上面给出的附录算法就是满足单调性条件的版本；本教程的 R 脚本按它实现，表 5.6 与书一致。

更一般地，Dmitrienko、Tamhane and Liu (2008) 把树门控推广到「跨族组合不同检验」的框架，Bonferroni 树门控只是特例；也可以构造基于 Hochberg 或 Dunnett 的树门控。这些程序更强大，但实现与验证成本更高。

### 5.5.2 联合治疗临床试验示例

回到 5.2.3 的六假设、四族例子。为与本节记号一致：

- $F_1=\{H_{11}\}$：A 对 B 的非劣效性；
- $F_2=\{H_{21},H_{22}\}$：A 对 B 的优效性、A+B 对 B 的非劣效性；
- $F_3=\{H_{31},H_{32}\}$：A+B 对 B 的优效性、A+B 对 A 的非劣效性；
- $F_4=\{H_{41}\}$：A+B 对 A 的优效性。

按图 5.3 的决策树，串联拒绝集为：

$$R_{21}^S=R_{22}^S=\{H_{11}\},\qquad R_{31}^S=R_{32}^S=\{H_{22}\},\qquad R_{41}^S=\{H_{32}\},$$

并联拒绝集全为空。也就是说：$H_{21},H_{22}$ 依赖 $H_{11}$；$H_{31},H_{32}$ 依赖 $H_{22}$（不是 $H_{21}$）；$H_{41}$ 依赖 $H_{32}$。

用 Bonferroni 树门控在双侧 0.05 下计算，得表 5.6：

| 族 | 假设 | 原始 p | 校正 p |
|---|---|---|---|
| $F_1$ | $H_{11}$ | 0.011 | 0.011* |
| $F_2$ | $H_{21}$ | 0.023 | 0.046* |
| $F_2$ | $H_{22}$ | 0.006 | 0.012* |
| $F_3$ | $H_{31}$ | 0.018 | 0.046* |
| $F_3$ | $H_{32}$ | 0.042 | 0.084 |
| $F_4$ | $H_{41}$ | 0.088 | 0.088 |

路径：

- $H_{11}$ 校正 p 0.011，拒绝；$H_{21},H_{22}$ 变得可检验。
- $H_{21}$ 0.046、$H_{22}$ 0.012，都拒绝；因为 $H_{22}$ 在 $F_3$ 的串联拒绝集里，$H_{31},H_{32}$ 可检验。
- $H_{31}$ 0.046，拒绝；$H_{32}$ 0.084，不拒绝。$H_{41}$ 依赖 $H_{32}$，所以**未经检验即被保留**。
- 表里 $H_{41}$ 的校正 p 是 0.088，这是闭包算法对所有包含 $H_{41}$ 的交集假设算出的最大值；它可以报告，但不能解释为「$H_{41}$ 被检验了」。树门控的性质是：$H_{32}$ 没通过，$H_{41}$ 不可检验；校正 p 只是形式上的闭包结果。

这个例子说明树门控与串联/并联的差别：$H_{31}$ 只依赖 $H_{22}$，不依赖 $H_{21}$；如果强行用并联门控（$F_2$ 至少一个通过就放行 $F_3$），$H_{21}$ 显著而 $H_{22}$ 不显著时，$H_{31}$ 会被错误地放行。树门控按假设层面的逻辑逐一判断，避免这种错误。

```html
<div class="viz" data-viz id="viz-05-tree">
  <div class="viz-head">
    <p class="viz-title">图 5.3　树结构门控的可检验路径</p>
    <p class="viz-sub">六个假设、四个族；实线是串联依赖。$H_{21},H_{22}$ 依赖 $H_{11}$；$H_{31},H_{32}$ 依赖 $H_{22}$；$H_{41}$ 依赖 $H_{32}$。切换 $H_{22}$ 与 $H_{32}$ 的结论，观察下游哪些假设获得检验资格。数值取自表 5.6，教学重绘（原书图 5.3，印刷页 171）；窄屏可横向滑动查看完整决策树。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v5-h22">$H_{22}$ 的结论</label>
        <select id="v5-h22">
          <option value="yes">显著（表 5.6）</option>
          <option value="no">不显著</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v5-h32">$H_{32}$ 的结论</label>
        <select id="v5-h32">
          <option value="no">不显著（表 5.6）</option>
          <option value="yes">显著</option>
        </select>
      </div>
    </div>
    <div style="overflow-x:auto">
    <svg id="v5-tree-svg" viewBox="0 0 760 330" role="img" aria-label="树结构门控决策树" style="width:100%;min-width:620px;height:auto">
      <line x1="150" y1="162" x2="200" y2="72" stroke="currentColor" stroke-width="1.4" opacity="0.55"></line>
      <line x1="150" y1="162" x2="200" y2="232" stroke="currentColor" stroke-width="1.4" opacity="0.55"></line>
      <line x1="320" y1="232" x2="380" y2="72" stroke="currentColor" stroke-width="1.4" opacity="0.55"></line>
      <line x1="320" y1="232" x2="380" y2="232" stroke="currentColor" stroke-width="1.4" opacity="0.55"></line>
      <line x1="500" y1="232" x2="560" y2="232" stroke="currentColor" stroke-width="1.4" opacity="0.55"></line>

      <g id="v5-node-h11">
        <rect x="40" y="130" width="110" height="64" rx="10" fill="none" stroke="currentColor" stroke-width="1.6"></rect>
        <text x="95" y="154" text-anchor="middle" font-size="14" fill="currentColor">H11</text>
        <text x="95" y="174" text-anchor="middle" font-size="11" fill="currentColor">p=.011, adj=.011</text>
      </g>
      <g id="v5-node-h21">
        <rect x="200" y="40" width="120" height="64" rx="10" fill="none" stroke="currentColor" stroke-width="1.6"></rect>
        <text x="260" y="64" text-anchor="middle" font-size="14" fill="currentColor">H21</text>
        <text x="260" y="84" text-anchor="middle" font-size="11" fill="currentColor">p=.023, adj=.046</text>
      </g>
      <g id="v5-node-h22">
        <rect x="200" y="200" width="120" height="64" rx="10" fill="none" stroke="currentColor" stroke-width="1.6"></rect>
        <text x="260" y="224" text-anchor="middle" font-size="14" fill="currentColor">H22</text>
        <text x="260" y="244" text-anchor="middle" font-size="11" fill="currentColor">p=.006, adj=.012</text>
      </g>
      <g id="v5-node-h31">
        <rect x="380" y="40" width="120" height="64" rx="10" fill="none" stroke="currentColor" stroke-width="1.6"></rect>
        <text x="440" y="64" text-anchor="middle" font-size="14" fill="currentColor">H31</text>
        <text x="440" y="84" text-anchor="middle" font-size="11" fill="currentColor">p=.018, adj=.046</text>
      </g>
      <g id="v5-node-h32">
        <rect x="380" y="200" width="120" height="64" rx="10" fill="none" stroke="currentColor" stroke-width="1.6"></rect>
        <text x="440" y="224" text-anchor="middle" font-size="14" fill="currentColor">H32</text>
        <text x="440" y="244" text-anchor="middle" font-size="11" fill="currentColor">p=.042, adj=.084</text>
      </g>
      <g id="v5-node-h41">
        <rect x="560" y="200" width="120" height="64" rx="10" fill="none" stroke="currentColor" stroke-width="1.6"></rect>
        <text x="620" y="224" text-anchor="middle" font-size="14" fill="currentColor">H41</text>
        <text x="620" y="244" text-anchor="middle" font-size="11" fill="currentColor">p=.088, adj=.088</text>
      </g>

      <text x="40" y="300" font-size="12" fill="currentColor" opacity="0.7">F1：H11</text>
      <text x="200" y="300" font-size="12" fill="currentColor" opacity="0.7">F2：H21, H22</text>
      <text x="380" y="300" font-size="12" fill="currentColor" opacity="0.7">F3：H31, H32</text>
      <text x="560" y="300" font-size="12" fill="currentColor" opacity="0.7">F4：H41</text>
    </svg>
    </div>
    <div class="viz-readout prose" id="v5-tree-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>拒绝</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>可检验但不显著</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>被阻断/未检验</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var s22 = document.getElementById("v5-h22");
    var s32 = document.getElementById("v5-h32");
    var read = document.getElementById("v5-tree-readout");
    if (!s22 || !s32 || !read) return;

    function paint(id, state) {
      var g = document.getElementById(id);
      if (!g) return;
      var rect = g.querySelector("rect");
      var texts = g.querySelectorAll("text");
      var color = state === "reject" ? "var(--accent)" :
                  state === "retain" ? "var(--series-2)" : "var(--line-strong)";
      rect.setAttribute("stroke", color);
      rect.setAttribute("fill", state === "reject" ? "var(--accent-soft)" : "none");
      rect.setAttribute("stroke-dasharray", state === "blocked" ? "5 5" : "none");
      rect.setAttribute("opacity", state === "blocked" ? "0.55" : "1");
      for (var i = 0; i < texts.length; i++) texts[i].setAttribute("opacity", state === "blocked" ? "0.45" : "1");
    }

    function draw() {
      var h22 = s22.value === "yes";
      var h32 = s32.value === "yes";
      paint("v5-node-h11", "reject");
      paint("v5-node-h21", "reject");
      paint("v5-node-h22", h22 ? "reject" : "retain");
      paint("v5-node-h31", h22 ? "reject" : "blocked");
      paint("v5-node-h32", h22 ? (h32 ? "reject" : "retain") : "blocked");
      paint("v5-node-h41", (h22 && h32) ? "retain" : "blocked");

      var msg = "H11 校正 p=.011，拒绝 → H21、H22 可检验。";
      msg += "H21 校正 p=.046，拒绝。";
      msg += h22 ? "H22 校正 p=.012，拒绝 → H31、H32 可检验。" : "H22 不显著 → H31、H32 被阻断。";
      if (h22) {
        msg += "H31 校正 p=.046，拒绝。";
        msg += h32 ? "H32 显著 → H41 可检验；但 H41 的校正 p=.088，仍不显著。" : "H32 校正 p=.084，不显著 → H41 被阻断。";
      }
      if (h22 && h32) {
        msg += "<br><b>注意：</b>H41 获得检验资格，但校正 p=.088 > .05，结论仍是保留。可检验不等于显著。";
      }
      if (!h22) {
        msg += "<br><b>树门控的关键：</b>H21 显著并不能放行 H31，因为 H31 依赖的是 H22，不是 H21。并联门控会在这里犯错。";
      }
      read.innerHTML = msg;
    }
    s22.addEventListener("change", draw);
    s32.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 5.6 软件实现

原书用 SAS 程序（可从 `http://www.multxpert.com` 下载）：

- **程序 5.1**：实现 5.4.2 的直接计算算法，计算 2 型糖尿病三分支串联门控的校正 p 值（表 5.3）。
- **程序 5.2**：计算心血管试验两阶段并联门控的校正 p 值（截断 Holm + 常规 Holm，表 5.5）。
- **程序 5.3**：计算联合治疗试验的 Bonferroni 树门控校正 p 值（表 5.6）。

这三支程序都围绕直接计算算法：在 $\alpha$ 网格上反复运行门控流程，记录每个假设第一次被拒绝的水平。原书说 $K=100{,}000$ 可达到 4 位小数；本教程的 R 脚本用同样的思路，只是把循环写成 R 函数。

本教程的 R 脚本 `code/chapter-05.R` 是**教学补充**，不是 SAS 程序的翻译。它复算了：

- 表 5.2 的单分支串联校正 p；
- 表 5.3 的三分支串联校正 p（闭式 $n\max_{k\le i}p_{kj}$）；
- 表 5.5 的两阶段并联校正 p（直接算法，$K=100{,}000$，$\gamma=0,0.25,0.5,0.75$，两个情形）；
- 表 5.6 的 Bonferroni 树门控校正 p（64 个交集假设 + 权重算法）；
- 图 5.8 的临界值与精确跳点 $\gamma=0.348$。

没有复算的部分：原书 SAS 程序的输出格式、SAS 宏的实现细节、以及未在正文给出完整数据的模拟。表 5.2–5.6 的所有数字都与原书逐格一致；图 5.8 的跳点与原书文字有差异，见「原书问题记录」。

---

## 案例：同一组数据，三种门控

（教学补充）原书没有单独的案例节，5.2–5.5 的例子本身就是案例。这里把联合治疗试验的同一组 p 值分别放进串联、并联、树结构三种门控，观察结论差在哪里。原始 p 值取自表 5.6：

| 假设 | 含义 | 原始 p |
|---|---|---|
| $H_{11}$ | A 对 B 非劣效 | 0.011 |
| $H_{21}$ | A 对 B 优效 | 0.023 |
| $H_{22}$ | A+B 对 B 非劣效 | 0.006 |
| $H_{31}$ | A+B 对 B 优效 | 0.018 |
| $H_{32}$ | A+B 对 A 非劣效 | 0.042 |
| $H_{41}$ | A+B 对 A 优效 | 0.088 |

### 实际数据：拒绝集相同，可检验性不同

三种策略在双侧 0.05 下的结论：

| 策略 | $H_{11}$ | $H_{21}$ | $H_{22}$ | $H_{31}$ | $H_{32}$ | $H_{41}$ |
|---|---|---|---|---|---|---|
| 串联（族级全通过） | 拒绝 | 拒绝 | 拒绝 | 拒绝 | 保留 | 未检验 |
| 并联（族级至少一个） | 拒绝 | 拒绝 | 拒绝 | 拒绝 | 保留 | 检验，不显著 |
| 树结构 | 拒绝 | 拒绝 | 拒绝 | 拒绝 | 保留 | 未检验 |

三者的拒绝集完全一样：$H_{11},H_{21},H_{22},H_{31}$ 被拒绝，$H_{32},H_{41}$ 未被拒绝。差别在 $H_{41}$：

- 串联门控要求 $F_3$ 的两个假设都拒绝才放行 $F_4$；$H_{32}$ 没拒绝，所以 $F_4$ 被阻断，$H_{41}$ 未经检验。
- 并联门控只要求 $F_3$ 至少一个拒绝；$H_{31}$ 拒绝了，所以 $H_{41}$ 获得检验资格。它的原始 p 是 0.088，仍不显著。
- 树结构要求 $H_{41}$ 的串联拒绝集 $\{H_{32}\}$ 全拒绝；$H_{32}$ 没拒绝，所以 $H_{41}$ 被阻断。

在这个数据下，并联门控多检验了一个 $H_{41}$，但没有多拒绝任何假设。所以只看「拒绝/不拒绝」，三种策略没有差别；差别在推断的合法性：并联门控允许在 $H_{32}$ 未通过时检验 $H_{41}$，这违背了「A+B 对 A 的优效性只在 A+B 对 A 的非劣效性成立后才检验」的逻辑限制。

### 改变一个 p 值：并联门控会多拒绝

把 $H_{22}$ 的原始 p 值从 0.006 改成 0.20（其余不变），构造一个「A+B 对 B 的非劣效性不成立」的情形。这是**教学构造**，不是原书数据。三种策略的结论：

| 策略 | $H_{11}$ | $H_{21}$ | $H_{22}$ | $H_{31}$ | $H_{32}$ | $H_{41}$ |
|---|---|---|---|---|---|---|
| 串联 | 拒绝 | 拒绝 | 保留 | 未检验 | 未检验 | 未检验 |
| 并联 | 拒绝 | 拒绝 | 保留 | 拒绝 | 保留 | 检验，不显著 |
| 树结构 | 拒绝 | 拒绝 | 保留 | 未检验 | 未检验 | 未检验 |

串联门控：$F_2$ 没有全通过（$H_{22}$ 保留），$F_3$ 被阻断，$H_{31}$ 根本不检验。

并联门控：$F_2$ 至少有一个拒绝（$H_{21}$），$F_3$ 获得检验资格；$H_{31}$ 的原始 p 0.018 在 Bonferroni 的 $\alpha/2=0.025$ 下显著，于是被拒绝；$H_{32}$ 不显著；$F_4$ 又因为 $H_{31}$ 拒绝而获得资格，$H_{41}$ 检验但不显著。

树结构：$H_{31},H_{32}$ 的串联拒绝集都含 $H_{22}$，$H_{22}$ 保留，所以两个都不可检验；$H_{41}$ 更不可检验。

这个构造说明：**并联门控的「至少一个」条件在逻辑限制下可能放行不该放行的假设**。并联门控本身没有错——它控制的 FWER 仍然有效——但它回答的是另一个问题：只要上一族有一个成功，就允许检验下一族。若临床逻辑要求「A+B 必须先证明对 B 非劣效，才能谈对 B 优效」，并联门控的推断就不符合这个逻辑。树结构把每条依赖关系写进 $R^S_{ij}$，在保持 FWER 控制的同时恢复了逻辑限制。

选择哪一种，不是统计效率问题，而是**试验的推断策略问题**：先写清假设之间的逻辑依赖，再选能表达这些依赖的门控；不要先选程序，再解释它能检验什么。

## 代码复现

`code/chapter-05.R` 用 base R 复算表 5.2、5.3、5.5、5.6 与图 5.8 的关键数字。运行环境：R 4.6.0，未加载任何第三方包。运行方式：

```bash
cd "/Users/lerist/work/翻译/claude tutorial/multiple-testing-pharma"
Rscript code/chapter-05.R
```

本次运行的真实输出（原样粘贴）：

```text
R 4.6.0 

== 1. Table 5.2: single-branch serial gatekeeping ==
 family endpoint   raw adjusted
     F1       P1 0.023    0.023
     F1       P2 0.018    0.023
     F2       S1 0.014    0.028
     F2       S2 0.106    0.106

== 2. Table 5.3: three-branch serial gatekeeping ==
 family endpoint comparison    raw adjusted
     F1       E1     L vs P 0.0176   0.0528
     F1       E1     M vs P 0.0108   0.0324
     F1       E1     H vs P 0.0052   0.0156
     F2       E2     L vs P 0.0128   0.0528
     F2       E2     M vs P 0.0259   0.0777
     F2       E2     H vs P 0.0093   0.0279
     F3       E3     L vs P 0.0511   0.1533
     F3       E3     M vs P 0.0058   0.0777
     F3       E3     H vs P 0.0099   0.0297

== 3. Table 5.5: two-stage parallel gatekeeping ==
gamma = 0.00
  Scenario 1:  0.0242 0.0674 0.0336 0.0336 
  Scenario 2:  0.0242 0.1744 0.0336 0.0336 
gamma = 0.25
  Scenario 1:  0.0242 0.0539 0.0448 0.0448 
  Scenario 2:  0.0242 0.1395 0.0448 0.0448 
gamma = 0.50
  Scenario 1:  0.0242 0.0449 0.0449 0.0449 
  Scenario 2:  0.0242 0.1163 0.0672 0.0672 
gamma = 0.75
  Scenario 1:  0.0242 0.0385 0.0385 0.0385 
  Scenario 2:  0.0242 0.0997 0.0997 0.0997 

== 4. Table 5.6: Bonferroni tree gatekeeping ==
 hypothesis   raw adjusted
        H11 0.011    0.011
        H21 0.023    0.046
        H22 0.006    0.012
        H31 0.018    0.046
        H32 0.042    0.084
        H41 0.088    0.088

== 5. Figure 5.8: significance levels vs gamma ==
P1 critical level:         0.0250 
P2 critical at gamma=0:    0.0250 
P2 critical at gamma=1:    0.0500 
exact jump (P2 significant): gamma = 0.3480 
gamma = 0.00: c2 = 0.0250, alpha2 = 0.0250
gamma = 0.25: c2 = 0.0312, alpha2 = 0.0188
gamma = 0.30: c2 = 0.0325, alpha2 = 0.0175
gamma = 0.35: c2 = 0.0338, alpha2 = 0.0500
gamma = 0.50: c2 = 0.0375, alpha2 = 0.0500
gamma = 0.75: c2 = 0.0438, alpha2 = 0.0500

== 6. Naive parallel strategy: FWER under independence ==
1 - (1 - alpha/2)(1 - alpha) = 0.0738
```

逐表对照：

| 输出段 | 原书位置 | 结果 |
|---|---|---|
| 1 | 表 5.2，印刷页 170 | 四行逐格一致 |
| 2 | 表 5.3，印刷页 172 | 九行逐格一致 |
| 3 | 表 5.5，印刷页 183–184 | 16 行（4 个 $\gamma$ × 2 情形 × 4 个终点）逐格一致 |
| 4 | 表 5.6，印刷页 189 | 六行逐格一致 |
| 5 | 图 5.8，印刷页 185 | 临界值一致；跳点 0.348 与原文「0.3」不同，见问题记录 |
| 6 | 5.2.2 节反例，印刷页 167 | $1-(1-0.025)(1-0.05)=0.07375$，输出 0.0738 |

实现细节：

- 表 5.2 的 $F_1$ 用 IU 检验，$F_2$ 用 Holm；$p_1^*=\max(0.023,0.018)=0.023$，S1 的 Holm 校正 p 为 $2\times0.014=0.028$，再与门控下限 0.023 取最大。
- 表 5.3 用闭式 $\tilde p_{ij}=n\max_{k\le i}p_{kj}$，$n=3$。例如 L 分支 E2：$3\times\max(0.0176,0.0128)=0.0528$；E3：$3\times\max(0.0176,0.0128,0.0511)=0.1533$。
- 表 5.5 用直接计算算法：对 $\alpha$ 网格（$K=100{,}000$，上限 0.2）逐个运行两阶段流程，记录每个假设第一次被拒绝的水平；再用单调化保证校正 p 不降。$F_1$ 的截断 Holm 临界值为 $c_1=\alpha/2$、$c_2=(1+\gamma)\alpha/2$；$F_2$ 用普通 Holm。
- 表 5.6 枚举 64 个非空交集假设，按附录权重算法计算每个交集的加权 Bonferroni p，再对包含该假设的交集取最大。权重算法用修正后的单调版本。
- 图 5.8 的跳点由 $p_{12}\le(1+\gamma)\alpha/2$ 解出：$\gamma\ge2p_{12}/\alpha-1=2(0.0337)/0.05-1=0.348$。

未复现：SAS 程序 5.1–5.3 的代码与输出、原书未给出完整数据的模拟、以及 $\gamma$ 的最优值模拟。表 5.2–5.6 的数字全部复算一致；图 5.8 的跳点差异是原书舍入，不是算法差异。

## 练习

<div class="exercise">
<div class="ex-num">练习 5.1　串联与并联的门控条件</div>
<p>三个族：$F_1=\{H_{11},H_{12}\}$，$F_2=\{H_{21},H_{22}\}$，$F_3=\{H_{31}\}$。双侧 $\alpha=0.05$。假设 $F_1$ 的两个假设都被拒绝，$F_2$ 中 $H_{21}$ 被拒绝、$H_{22}$ 被保留，$H_{31}$ 的原始 p 值为 0.03。</p>
<p>(a) 串联门控下，$F_3$ 是否可检验？$H_{31}$ 是否被拒绝？<br>
(b) 并联门控下，$F_3$ 是否可检验？$H_{31}$ 是否被拒绝？<br>
(c) 如果 $H_{31}$ 的原始 p 值是 0.06，结论怎样变化？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 串联要求 $F_2$ 的所有假设都被拒绝；$H_{22}$ 被保留，所以 $F_3$ 不可检验。$H_{31}$ 未经检验，不能称为「不拒绝」，只能称为「不可检验/未检验」。</p>
<p>(b) 并联只要求 $F_2$ 至少一个假设被拒绝；$H_{21}$ 被拒绝，所以 $F_3$ 可检验。$H_{31}$ 的 p=0.03&lt;0.05，被拒绝。</p>
<p>(c) 串联下仍不可检验；并联下可检验，但 p=0.06&gt;0.05，不拒绝。注意「可检验」与「显著」是两件事：并联让 $H_{31}$ 获得检验资格，不等于它一定显著。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.2　单分支串联的校正 p 值</div>
<p>阿尔茨海默试验的变体（教学构造）：$F_1=\{P1,P2\}$ 用 IU 检验，$F_2=\{S1,S2\}$ 用 Holm。原始 p 值：P1 0.031，P2 0.012，S1 0.009，S2 0.040。双侧 $\alpha=0.05$。</p>
<p>(a) 计算四个校正 p 值。<br>
(b) 哪些终点显著？<br>
(c) 解释为什么 S1 的校正 p 值不是 $2\times0.009=0.018$。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $F_1$ 的 IU：两个都 ≤0.05，通过；$p_1^*=\max(0.031,0.012)=0.031$，所以 P1、P2 的校正 p 都是 0.031。</p>
<p>$F_2$ 的 Holm：排序 S1 0.009、S2 0.040；S1 的 Holm 校正 p 为 $2\times0.009=0.018$，S2 为 $\max(0.018,0.040)=0.040$。再与门控下限 0.031 取最大：S1 为 $\max(0.018,0.031)=0.031$，S2 为 $\max(0.040,0.031)=0.040$。</p>
<p>(b) 四个校正 p 都 ≤0.05：P1、P2、S1、S2 全部显著。</p>
<p>(c) Holm 的 0.018 只反映 $F_2$ 内部的多重性；串联门控还要求 $F_1$ 通过，而 $F_1$ 的交集 p 值是 0.031。要在 0.05 下拒绝 S1，必须同时满足「$F_1$ 通过」和「S1 在 $F_2$ 内显著」，所以校正 p 取两者最大，抬到 0.031。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.3　多分支 Bonferroni 串联</div>
<p>2 型糖尿病试验的三个分支（L、M、H）与三个有序终点（E1、E2、E3），$n=3$，双侧 $\alpha=0.05$。原始 p 值：</p>
<table>
<thead><tr><th>分支</th><th>E1</th><th>E2</th><th>E3</th></tr></thead>
<tbody>
<tr><td>L</td><td>0.0176</td><td>0.0128</td><td>0.0511</td></tr>
<tr><td>M</td><td>0.0108</td><td>0.0259</td><td>0.0058</td></tr>
<tr><td>H</td><td>0.0052</td><td>0.0093</td><td>0.0099</td></tr>
</tbody>
</table>
<p>(a) 写出校正 p 值的闭式，并计算 L 分支的三个校正 p 值。<br>
(b) 哪些剂量-终点组合在 0.05 下显著？<br>
(c) 为什么 M 分支的 E3 原始 p 值只有 0.0058，校正后却是 0.0777？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $\tilde p_{ij}=3\max_{k\le i}p_{kj}$。L 分支：E1 $=3\times0.0176=0.0528$；E2 $=3\times\max(0.0176,0.0128)=0.0528$；E3 $=3\times\max(0.0176,0.0128,0.0511)=0.1533$。</p>
<p>(b) L 分支三个都不显著（0.0528、0.0528、0.1533 都 &gt;0.05）。M 分支只有 E1 显著（0.0324），E2、E3 不显著（0.0777）。H 分支三个都显著（0.0156、0.0279、0.0297）。</p>
<p>(c) 分支内是固定序列：E3 只有在 E1、E2 都拒绝后才检验。M 的 E2 原始 p=0.0259，大于 $\alpha/3=0.0167$，没有拒绝，序列在 E2 停止；E3 的 0.0058 再小也不检验。校正 p 用 $\max$ 把 E2 的 0.0259 传下来，$3\times0.0259=0.0777$。这正是固定序列的代价：前面的终点卡住，后面的终点再显著也无效。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.4　朴素并联的 FWER</div>
<p>两个族各含一个假设，真实情况是两个原假设都为真。研究者对每个假设都用 $\alpha=0.05$ 检验，不做任何调整。</p>
<p>(a) 若两个检验独立，求至少拒绝一个的 FWER。<br>
(b) 若两个检验完全正相关，求 FWER。<br>
(c) 原书 5.2.2 节的反例为什么得到 0.0975？它对应哪种相关结构？</p>
<details><summary>展开答案</summary>
<p>(a) $1-(1-0.05)^2=0.0975$。</p>
<p>(b) 完全正相关时两个检验同时拒绝或同时不拒绝，FWER 仍为 0.05。</p>
<p>(c) 反例把两个主要终点当作独立（或近似独立），每个都用 $\alpha=0.05$，于是 FWER 膨胀到 0.0975。若两个终点高度相关，膨胀会小一些，但不能靠「相关」来保证控制；相关结构未知时，必须用 Bonferroni、Holm 或门控程序。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.5　截断 Holm 的临界值</div>
<p>$n=4$，双侧 $\alpha=0.05$，截断参数 $\gamma=0.4$。截断 Holm 的临界值为</p>
<p>$$c_i=\left[\frac{\gamma}{n-i+1}+\frac{1-\gamma}{n}\right]\alpha,\qquad i=1,\ldots,n.$$</p>
<p>(a) 计算 $c_1,\ldots,c_4$。<br>
(b) 验证 $\gamma=0$ 时退化为 Bonferroni，$\gamma=1$ 时退化为 Holm。<br>
(c) $\gamma$ 从 0 增到 1 时，$c_1$ 变不变？$c_4$ 变不变？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $c_1=[0.4/4+0.6/4]\times0.05=0.0125$；$c_2=[0.4/3+0.6/4]\times0.05=0.01417$；$c_3=[0.4/2+0.6/4]\times0.05=0.0175$；$c_4=[0.4/1+0.6/4]\times0.05=0.0275$。</p>
<p>(b) $\gamma=0$：$c_i=0.05/4=0.0125$，即 Bonferroni。$\gamma=1$：$c_i=0.05/(5-i)$，即 0.0125、0.01667、0.025、0.05，即 Holm。</p>
<p>(c) $c_1$ 恒为 $0.05/4=0.0125$，不随 $\gamma$ 变；$c_4$ 从 0.0125 增到 0.05。$\gamma$ 越大，越靠后的临界值越宽松，越接近 Holm；$\gamma$ 越小，越接近 Bonferroni。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.6　错误率函数</div>
<p>$n=4$，$\alpha=0.05$，$\gamma=0.4$，截断 Holm 的错误率函数为</p>
<p>$$e(I)=\left[\gamma+(1-\gamma)\frac{|I|}{n}\right]\alpha,\qquad |I|>0.$$</p>
<p>(a) 计算 $|I|=0,1,2,3,4$ 时的 $e(I)$。<br>
(b) 验证 $e(\varnothing)=0$、$e(N)=\alpha$。<br>
(c) 为什么要求 $e(I)\lt\alpha$ 对一切真子集 $I\subset N$ 成立？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $e(\varnothing)=0$；$e(|I|=1)=[0.4+0.6/4]\times0.05=0.0275$；$|I|=2$：$[0.4+0.3]\times0.05=0.035$；$|I|=3$：$[0.4+0.45]\times0.05=0.0425$；$|I|=4$：$[0.4+0.6]\times0.05=0.05$。</p>
<p>(b) 空集没有假设，错误率为 0；全集 $N$ 是全局原假设，控制水平就是 $\alpha$。</p>
<p>(c) 可分性条件：任何真子集对应的错误率都严格小于 $\alpha$，这样上一阶段保留一些假设时，下一阶段才能严格多出可分配的 $\alpha$，程序才有「传递」的余地。若某个真子集的 $e(I)=\alpha$，该阶段就用完了全部 $\alpha$，下游只能分到 0，门控退化为串联。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.7　两阶段并联的 $\alpha$ 传递</div>
<p>EPHESUS 例子，$\gamma=0.25$，$\alpha=0.05$。$F_1=\{P1,P2\}$ 用截断 Holm，$F_2=\{S1,S2\}$ 用普通 Holm。原始 p 值：$p_{11}=0.0121$，$p_{12}=0.0337$，$p_{21}=0.0084$，$p_{22}=0.0160$。</p>
<p>(a) 计算 $c_1,c_2$，判断 $F_1$ 的两个假设。<br>
(b) 计算 $e(A_1)$ 与 $\alpha_2$，判断 $F_2$ 的两个假设。<br>
(c) 若把 $p_{12}$ 改成 0.030、$p_{22}$ 改成 0.030，结论怎样变化？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $c_1=0.05/2=0.025$，$c_2=(1+0.25)\times0.05/2=0.03125$。$p_{11}=0.0121\lt0.025$，拒绝 P1；$p_{12}=0.0337\gt0.03125$，保留 P2。$A_1=\{P2\}$。</p>
<p>(b) $e(A_1)=[0.25+0.75\times1/2]\times0.05=0.03125$；$\alpha_2=0.05-0.03125=0.01875$。$F_2$ 的 Holm：$p_{21}=0.0084\le0.01875/2=0.009375$，拒绝 S1；$p_{22}=0.0160\le0.01875$，拒绝 S2。两个次要终点都显著。</p>
<p>(c) $p_{12}=0.030\lt0.03125$，P2 也显著，$F_1$ 两个都拒绝。此时全部 $\alpha$ 传给 $F_2$，$\alpha_2=0.05$。$F_2$ 的 Holm：$p_{21}=0.0084\le0.025$，拒绝 S1；$p_{22}=0.030\le0.05$，拒绝 S2。S2 从「不显著」变成「显著」，说明 $F_1$ 的全通过会把 $\alpha_2$ 从 0.01875 抬到 0.05。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.8　树结构的可检验条件</div>
<p>$F_1=\{H_{11},H_{12},H_{13}\}$，$F_2=\{H_{21},H_{22}\}$。拒绝集：</p>
<p>$$R_{21}^S=\{H_{11}\},\quad R_{21}^P=\{H_{12},H_{13}\},\quad R_{22}^S=\{H_{11},H_{12}\},\quad R_{22}^P=\varnothing.$$</p>
<p>(a) 若 $H_{11},H_{12}$ 被拒绝，$H_{13}$ 被保留，$H_{21},H_{22}$ 哪些可检验？<br>
(b) 若 $H_{11},H_{13}$ 被拒绝，$H_{12}$ 被保留，$H_{21},H_{22}$ 哪些可检验？<br>
(c) 若 $H_{11}$ 被保留，$H_{12},H_{13}$ 被拒绝，$H_{21}$ 可检验吗？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $H_{21}$：$R_{21}^S$ 的 $H_{11}$ 已拒绝，$R_{21}^P$ 中 $H_{12}$ 已拒绝（至少一个），可检验。$H_{22}$：$R_{22}^S$ 的 $H_{11},H_{12}$ 都已拒绝，$R_{22}^P$ 为空，可检验。</p>
<p>(b) $H_{21}$：$H_{11}$ 已拒绝；$R_{21}^P$ 中 $H_{13}$ 已拒绝，至少一个，可检验。$H_{22}$：$R_{22}^S$ 要求 $H_{12}$ 也拒绝，但 $H_{12}$ 被保留，不可检验。</p>
<p>(c) 不可检验。$R_{21}^S=\{H_{11}\}$ 要求 $H_{11}$ 拒绝；$H_{11}$ 被保留，串联条件失败。即使 $H_{12},H_{13}$ 都拒绝，也不能补上 $H_{11}$ 的失败——串联集要求「全部」，不是「至少一个」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.9　不可检验假设的校正 p 值</div>
<p>表 5.6 中 $H_{41}$ 的校正 p 值是 0.088，但正文说 $H_{41}$ 未经检验即被保留。两者矛盾吗？应该怎样报告 $H_{41}$ 的结论？</p>
<details><summary>展开答案</summary>
<div>
<p>不矛盾。0.088 是闭检验对包含 $H_{41}$ 的所有交集假设算出的最大 p 值，是一个形式上的校正 p 值；它回答「如果 $H_{41}$ 在闭检验框架下被检验，它的 p 值是多少」。但树门控的可检验性是另一件事：$H_{41}$ 的串联拒绝集是 $\{H_{32}\}$，$H_{32}$ 没有被拒绝，所以 $H_{41}$ 不可检验。</p>
<p>报告时应写「$H_{41}$ 因 $H_{32}$ 未拒绝而未经检验」，可以附上校正 p=0.088 作为闭包计算的参考，但不能写成「$H_{41}$ 被检验，p=0.088，不显著」，更不能把 0.088 当作一个具有功效性质的检验 p 值。若 $H_{32}$ 被拒绝，$H_{41}$ 才获得检验资格；那时它的校正 p 仍可能大于 0.05，结论仍是保留，但推断地位不同。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.10　「主终点显著就能控制 FWER」的反例</div>
<p>某团队的理由：先检验主要终点，只有主要终点显著才检验两个次要终点；既然门控已经通过，两个次要终点各用 $\alpha=0.05$ 检验即可，FWER 由主要终点控制。假设主要终点真实有效（不是原假设），两个次要终点的原假设都为真，且两个次要检验独立。</p>
<p>(a) 计算这个策略在次要终点族上的 FWER。<br>
(b) 若主要终点也真实无效，且各检验独立，全局 FWER 是多少？<br>
(c) 正确的做法是什么？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 两个次要检验各用 0.05，独立：$1-(1-0.05)^2=0.0975$。主要终点显著只决定「是否开始检验」，不替次要检验分担 $\alpha$；一旦开始，两个 0.05 检验的联合错误率就是 0.0975。</p>
<p>(b) 主要终点本身也可能犯错：若它无效，$P(\text{主要终点显著})=0.05$，这已经是全局 FWER 的一部分；在独立假设下，全局错误率为 $0.05+0.95\times0.0975=0.1426$（把主要终点的错误算进去）。若只问「至少」，0.05 是下界，但那只是主要终点自己的错误率，不能说明次要族的问题。</p>
<p>(c) 在次要族内做多重性调整（Holm、Hochberg、Bonferroni），或用并联门控程序按错误率函数传递 $\alpha$。门控只控制「能不能进入下一族」，不控制「进入后族内的多重性」；两者要分别处理。</p>
</div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 门控程序 | gatekeeping procedure | 按层次顺序分配 $\alpha$ 的多重检验程序 |
| 串联门控 | serial gatekeeping | 上一族全部拒绝才放行下一族 |
| 并联门控 | parallel gatekeeping | 上一族至少一个拒绝就放行下一族 |
| 树结构门控 | tree gatekeeping | 在假设层面定义串联/并联依赖 |
| 族 | family | 同一层级的一组假设 |
| 分支 | branch | 串联门控中一条纵向的假设序列 |
| 门控/关卡 | gatekeeper | 控制下游能否检验的假设或族 |
| 通过门控 | pass the gate | 满足门控条件，下游可检验 |
| 可检验 | testable | 门控条件满足，允许实施检验 |
| 被阻断 | blocked | 门控条件不满足，不能检验 |
| 族错误率 | familywise error rate (FWER) | 至少一个真原假设被拒绝的概率 |
| 错误率函数 | error rate function | $e(I)$，假设集 $I$ 上的最大拒绝概率 |
| 单调化 | monotonicity | 用 $e^*(I)=\max_{I'\subseteq I}e(I')$ 修正 |
| 可分性 | separability | 真子集的 $e(I)\lt\alpha$，保证 $\alpha$ 可传递 |
| 截断 Holm | truncated Holm | 在 Bonferroni 与 Holm 之间插值的程序 |
| 截断参数 | truncation parameter | $\gamma$，控制插值位置 |
| $\alpha$ 传递 | alpha propagation | 上一阶段剩余 $\alpha$ 传给下一阶段 |
| 直接计算算法 | direct-calculation algorithm | 在 $\alpha$ 网格上搜索首次拒绝水平 |
| 闭包 | closure | 对所有交集假设逐一检验 |
| 交集假设 | intersection hypothesis | 若干原假设的交 |
| 权重 | weight | 加权 Bonferroni 中分给各假设的份额 |
| 逻辑限制 | logical restriction | 假设之间的临床/科学依赖 |
| 固定序列 | fixed sequence | 按预定顺序逐个检验，前一个不拒绝就停止 |
| 交集-并集检验 | intersection-union (IU) test | 所有分量都显著才拒绝交集 |
| 名义水平 | nominal level | 未校正的检验水平 |
| 保守 | conservative | 实际 FWER 低于名义水平 |
| 功效 | power | 正确拒绝不真原假设的概率 |

## 易错点

1. **「每个族内控制了 FWER」不等于「全局 FWER 受控」。** 族内程序只处理该族的多重性；族与族之间的门控若不做 $\alpha$ 传递/截断，误差会累积。5.2.2 的反例就是两个族各用 0.05，全局膨胀到 0.0975。

2. **串联门控的「全拒绝」是族级条件，不是「至少一个」。** $F_i$ 中有一个假设被保留，$F_{i+1}$ 就不可检验。把串联当成「上一个族有显著结果就继续」是把它误当并联。

3. **并联门控的「至少一个」也不等于「随便一个显著就能检验所有下游」。** 它只放行下一族；下一族内部仍要按自己的程序做多重性调整，且 $\alpha$ 要按错误率函数传递，不是直接把 0.05 搬过去。

4. **有逻辑依赖时用并联门控会放行不该检验的假设。** 5.5.2 的 $H_{31}$ 依赖 $H_{22}$，不依赖 $H_{21}$；并联只看「$F_2$ 至少一个拒绝」，会在 $H_{21}$ 显著而 $H_{22}$ 不显著时错误放行 $H_{31}$。这时要用树结构。

5. **把不可检验假设的校正 p 值当成检验结果。** 闭包会对所有交集假设算 p，包括那些因门控失败而不可检验的假设。表 5.6 的 $H_{41}$ 校正 p=0.088 是形式计算；正确结论是「因 $H_{32}$ 未拒绝而未经检验」。

6. **以为 $\gamma$ 越大越保守。** 截断 Holm 中 $\gamma=0$ 是 Bonferroni（最保守），$\gamma=1$ 是 Holm（较宽松）。$\gamma$ 增大通常提高主要终点内部的功效，但在两阶段并联中会改变传给次要族的份额；不是单调的「更保守/更宽松」，要看具体结构。

7. **忘记 $\gamma=0$ 与 $\gamma=1$ 的端点。** $\gamma=0$：$c_i=\alpha/n$，Bonferroni；$\gamma=1$：$c_i=\alpha/(n-i+1)$，Holm。写程序时先把两个端点跑通，再跑中间值。

8. **把直接计算算法的网格结果当成精确值。** $K=100{,}000$ 只保证到小数点后若干位；报告校正 p 时要按网格精度舍入，不要说「精确等于」。需要更高精度时增大 $K$ 或用解析/递归实现。

9. **忽略 Bonferroni 树门控的单调性条件。** 早期权重算法可能违背树门控性质：门控失败的下游假设仍被拒绝。必须用满足单调性条件的修正算法（Dmitrienko、Tamhane and Liu, 2008；Kordzakhia et al., 2008），不能照抄附录的第一版算法就上线。

10. **把 FWER 控制当成临床逻辑的替代品。** FWER 只保证「至少一个假阳性」的概率受控，不保证检验顺序符合临床意义。先写清假设之间的逻辑依赖，再选门控；程序正确但逻辑错，结论仍然不可用。

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---|---|---|---|
| 1 | 5.4.3 节，图 5.8，印刷页 185 | 正文说次要终点总体显著性水平在 $\gamma=0.3$ 处跳跃；按 $p_{12}=0.0337$、$\alpha=0.05$、$c_2=(1+\gamma)\alpha/2$ 精确求解，跳点在 $\gamma=2p_{12}/\alpha-1=0.348$。$\gamma=0.30$ 时 $c_2=0.0325\lt0.0337$，P2 仍不显著；$\gamma=0.35$ 时 $c_2=0.0338\gt0.0337$，才跳。 | 数值/舍入不一致；讲义与图 5.2 用精确值 0.348，并保留原文「0.3」作为对照。R 输出第 5 段可复现。 |

## 复习清单

- [ ] 我能用一句话区分串联、并联、树结构门控，并各画一个决策树。
- [ ] 我能写出串联的通过条件 $\max_j\tilde p_{ij}\le\alpha$ 与并联的 $\min_j\tilde p_{ij}\le\alpha$。
- [ ] 我能写出树结构的两个拒绝集 $R_{ij}^S$、$R_{ij}^P$ 与可检验条件。
- [ ] 我能解释为什么「族内 FWER 控制」不保证全局 FWER，并复述 0.0975 的反例。
- [ ] 我能复算表 5.2 的四个校正 p 值，并解释 S1 为什么是 0.028 而不是 0.014。
- [ ] 我能复算表 5.3 的九行，并解释 L 分支为什么在 E1 就停止。
- [ ] 我能写出多分支串联的闭式 $\tilde p_{ij}=n\max_{k\le i}p_{kj}$。
- [ ] 我能写出错误率函数 $e(I)$ 的定义、单调化 $e^*(I)$ 与可分性条件。
- [ ] 我能写出截断 Holm 的临界值 $c_i$，并验证 $\gamma=0$ 是 Bonferroni、$\gamma=1$ 是 Holm。
- [ ] 我能推导两阶段并联的 $\alpha_2=\alpha-e(A_1)$，并复算 EPHESUS 的 0.01875。
- [ ] 我能解释为什么 $\gamma$ 的选择依赖效应量结构，不能用「越大越好」或「越小越好」。
- [ ] 我能复算表 5.5 在 $\gamma=0,0.25,0.5,0.75$ 下的 16 个校正 p 值。
- [ ] 我能解释表 5.5 情形 1 中 S1/S2 校正 p 先升后降的原因。
- [ ] 我能写出 Bonferroni 树门控的闭包框架与权重算法，并说明 $\delta_{ij}(H)$、$\xi_{ij}(H)$ 的作用。
- [ ] 我能解释为什么早期 Bonferroni 树门控需要单调性修正。
- [ ] 我能复算表 5.6 的六行，并说明 $H_{41}$ 为什么未经检验。
- [ ] 我能解释 $H_{41}$ 的校正 p=0.088 与「不可检验」并不矛盾。
- [ ] 我能构造一个并联门控放行不该检验假设的例子。
- [ ] 我能为一个具体的多族试验选择门控程序，并写出理由、FWER 控制方式与代价。
- [ ] 我知道本章 SAS 程序 5.1–5.3 未在本地运行，R 脚本是教学补充而非 SAS 翻译。
- [ ] 我能说出图 5.8 的跳点在 0.348 而不是 0.3 的原因。
- [ ] 我能解释为什么直接计算算法的结果依赖网格精度。
- [ ] 我能区分「可检验」「显著」「被保留」三种状态。
- [ ] 我能把本章的门控思想与第 4 讲的固定序列、fallback、闭检验联系起来。

> **下一讲**：[第 6 章　自适应设计与确证性假设检验](06-adaptive-designs.html) —— 当试验中途允许修改设计时，多重性、偏倚与 FWER 会怎样纠缠；组合检验、条件错误率与自适应闭检验如何把「看数据再决定」变成可控制的过程。
