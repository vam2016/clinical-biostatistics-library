# 第 4 章　TULIP 2 主要终点的适应性调整

> 这一章的关键词是 **assurance（保证度）**：不是「假定效应为 θ 时有多大概率达到显著」，而是「把 θ 本身的不确定性积分掉之后，试验成功的平均概率」。TULIP 2 在完全盲态、没有任何试验内期中数据的情况下，用 MUSE 与 TULIP 1 的外部信息重新选择了主要终点与人群。它因此成为一个**不需要为改动调整 alpha 的「前瞻性外部信息自适应」**案例；但「数据驱动地挑最好的终点」仍会让申办方高估成功概率，所以作者又做了偏倚敏感性分析。
>
> 作者：Fredrik Öhrn、Anna Berglind、Micki Hultquist（印刷 45–55）。

## 学习目标

学完这一讲，你应该能：

1. 说出 power 与 assurance 的区别，并写出 assurance 的积分定义；
2. 解释先验均值、先验不确定性如何改变保证度；
3. 说出 TULIP 1、TULIP 2、MUSE 三项研究的设计与主要终点；
4. 说出 SRI-4 与 BICLA 的构造差异，以及为什么 SLE 试验常用复合应答终点；
5. 说出 OCS 减量在 MUSE 与 TULIP 中的不同策略（复合 vs 治疗政策）；
6. 说出 TULIP 1 失败后，为什么可以用 MUSE + TULIP 1 的信息重设计 TULIP 2，而不破坏 TULIP 2 的完整性；
7. 列出七种重新设计方案（终点 × 人群），并说出最终推荐；
8. 解释 bootstrap 如何为每个设计估计保证度，以及权重 w 的作用；
9. 解释为什么 BICLA 在任意权重下都优于 SRI-4，以及为什么「BICLA+OCS 略高」仍不推荐；
10. 解释加权保证度如何支持全人群而非仅 IFN-high 亚组；
11. 说出数据驱动选择终点/人群的偏倚来源与作者的敏感性分析；
12. 说出「单试验 vs 两项阳性试验」的 alpha 关系，以及 TULIP 2 的 p 值位置；
13. 说出为什么本案例的改动不需要 alpha 调整，而试验内自适应通常需要；
14. 说出完全贝叶斯借用为什么未被采用，以及监管沟通建议。

## 先修检查

| 概念 | 一句话回顾 | 本讲用在哪里 |
|---|---|---|
| 单侧/双侧 alpha | 单侧 0.025 ≈ 双侧 0.05；确证性试验常用单侧 2.5% | TULIP 的检验水平 |
| Power | 固定真实效应 θ 时正确拒绝的概率 | 与 assurance 对比 |
| 先验分布 | 对 θ 不确定性的分布 | assurance 的积分对象 |
| 复合应答终点 | 多个临床维度组合成的二分类应答 | SRI-4、BICLA |
| 伴随事件 / intercurrent event | 影响测量或解释的事件（救援治疗、停药、减量失败） | OCS 减量与复合策略 |
| Bootstrap | 有放回重抽样，估计分布或标准误 | 从 MUSE/TULIP1 患者数据构造先验 |
| 多重检验 / FWER | 多个假设下控制族错误率 | TULIP2 独立性与 Holm |
| 组合检验 | 把不同阶段的 p 值组合起来的检验 | 把两项 TULIP 视作自适应设计 |
| 亚组与全人群 | 亚组效应更大不代表亚组策略更优 | 加权保证度 |

## 4.1　从 power 到 assurance

传统频率学派设计：选定一个固定的效应量 $\theta_\delta$，在单侧 $\alpha=0.025$ 下计算 power；确证性研究通常要求 80% 或 90%（印刷 45）。但真实效应 $\theta$ 未知，把它当成一个固定点会忽略不确定性。**Assurance** 把 $\theta$ 的先验分布 $\pi(\theta)$ 引入：

$$
A=\int \operatorname{Power}(\theta)\,\pi(\theta)\,\mathrm{d}\theta.
$$

Power 是「假定 θ 为真」的条件概率；assurance 是「在 θ 的先验不确定性下」的平均成功概率。先验可以来自同类化合物历史数据、专家 elicitation，或两者结合（印刷 45）。

**教学要点**：assurance 不是一个比 power 更「高级」的指标；它把设计假设的脆弱性显式化。若先验集中在设计假设 θ=1 附近，assurance 接近 power；若先验悲观或分散，assurance 明显低于 power。图 4.1 会展示这一点。

## 4.2　疾病与终点背景：为什么 SLE 难做

Anifrolumab 是全人源单克隆抗体，阻断 Ⅰ 型干扰素受体；2021 年获 FDA 批准治疗中重度 SLE（印刷 45）。SLE 是高度异质的自身免疫病，几乎可累及所有器官，因此常用**复合二分类应答终点**来跨器官系统评价疾病活动度（印刷 46）。

两个被监管接受的复合终点：

- **SRI-k**（常取 k=4）：基于 SLEDAI 的应答；要求某个症状**完全缓解**才计改善，部分改善/恶化对评分没有影响；对某些器官系统赋更高权重。
- **BICLA**：基于 BILAG 的复合评估；能捕捉**部分改善**，对所有器官系统**等权**；要求所有基线活动度为中重度的 BILAG 器官系统均获得改善。

两者的差异不是「哪个更科学」，而是**哪个对部分改善更敏感、哪个对器官加权更明显**。这为后文「同一试验里 BICLA 与 SRI-4 效应不同」埋下伏笔。

## 4.3　三项研究与 TULIP 2 的困境

TULIP 1 与 TULIP 2 是**孪生 Ⅲ 期**研究，差异主要在地理区域，以及 TULIP 1 多一个低剂量组（印刷 46）。两项都在 Ⅱ 期 MUSE 阳性后启动；设计时假定需要**两项阳性研究**才能获批，但最终决定会基于全部证据与获益-风险。

| 研究 | 期别 | Anifrolumab 300 mg | 安慰剂 | 主要终点 |
|---|---|---|---|---|
| MUSE | Ⅱ | 102 | 99 | SRI-4 + OCS 减量 |
| TULIP 1 | Ⅲ | 180 | 184 | SRI-4 |
| TULIP 2 | Ⅲ | 182 | 180 | SRI-4（后改用 BICLA） |

SRI-4 被设为 TULIP 主要终点，依据是监管先例（belimumab Ⅲ 期）与 MUSE 的 SRI-4 结果；BICLA 在三项研究中都是**预先设定的疗效终点**（印刷 46）。

### 4.3.1　OCS 与伴随事件

OCS（口服糖皮质激素）能降低疾病活动度，但有严重副作用；SLE 治疗目标之一是减少高剂量 OCS，因此把 OCS 减量纳入设计（印刷 46–47）。三项研究设计于 ICH E9(R1) 定稿之前，当时还没有「伴随事件」这个术语；但实际存在三类伴随事件：

1. 使用受限药物/挽救治疗；
2. 停用研究产品；
3. OCS 减量未成功。

前两类在全部三项研究中采用**复合策略**（视为无应答）；OCS 减量在 MUSE 主要分析中采用复合策略（纳入应答者定义），而 TULIP 设计选择**治疗政策**（treatment policy），即主要终点不要求 OCS 减量成功（印刷 47）。TULIP 2 又重新探索「SRI-4/BICLA + OCS 减量」的复合终点——这是后文七种设计中的四种。

### 4.3.2　TULIP 1 失败与重设计窗口

TULIP 1 未达到主要目标：第 52 周 SRI-4 的疾病活动度降低未达统计学显著；但 BICLA 与器官特异性终点提示有临床意义的应答（印刷 47）。于是申办方决定用 MUSE 与 TULIP 1 的**全部可得信息**优化 TULIP 2 的重设计。

关键条件是（印刷 47）：

- TULIP 2 仍**完全盲态**；
- 未做过任何**期中分析**；
- 未报告任何结果；
- 所有患者已完成 52 周随访；
- 因此没有试验实施层面的干扰影响主要结局。

这些条件保证**没有使用任何 TULIP 2 试验内数据**来支持改动。TULIP 2 因此可以被独立分析，改动不需要 alpha 调整。这是本案例与「试验内自适应」最根本的区别。

## 4.4　七种重新设计方案

重设计的两个维度是**终点**与**人群**（印刷 47）：

- 终点：SRI-4、BICLA、SRI-4+OCS 减量、BICLA+OCS 减量；
- 人群：全部人群、IFN-high 亚组（基线高干扰素基因标签，机制相关，TULIP 1 已预设检验）。

七种备选加现行设计，共八种组合（表 4.2）：

| 编号 | 终点 | 人群 |
|---|---|---|
| 现行 | SRI-4 | 全部 |
| 1 | SRI-4 | IFN-high |
| 2 | BICLA | 全部 |
| 3 | BICLA | IFN-high |
| 4 | SRI-4+OCS | 全部 |
| 5 | SRI-4+OCS | IFN-high |
| 6 | BICLA+OCS | 全部 |
| 7 | BICLA+OCS | IFN-high |

作者把它称为「操作性无缝的自适应设计」：基于**外部信息**调整终点/人群，而不是基于 TULIP 2 的内部数据（印刷 48）。同时强调：定量方法只是决策支持，不是替临床与监管判断写一条数学规则；试验完整性始终优先。

## 4.5　如何比较这些设计：bootstrap + 权重 w

### 4.5.1　先看看两个终点在历史研究中的差异

作者在 MUSE 与 TULIP 1 中，分别对 300 mg 组与安慰剂组的**患者水平数据**做有放回抽样，在每个 bootstrap 样本中计算 BICLA 与 SRI-4 的安慰剂校正治疗效应之差（印刷 48）。结果：

- MUSE 中两个终点的效应差异很小；
- TULIP 1 中差异相当大；
- 大量探索性建模未找到明显原因。

这个事实是后面「BICLA 保证度更高」的直接来源：历史数据里 BICLA 相对 SRI-4 的表现更好，尤其在 TULIP 1。

### 4.5.2　权重 w

设 $w\in[0,1]$ 为赋予 TULIP 1 的相对权重：

- $w=1$：只用 TULIP 1；
- $w=0$：只用 MUSE；
- 因 TULIP 1 样本更多，按样本量导出的权重约 $w=364/(364+201)=0.644$。

作者在图中展示**完整权重范围**，并用虚线标出按样本量导出的权重（印刷 48）。为什么展示完整范围？因为如果某个设计在任意 w 下都更好，项目团队与监管各方更容易达成共识；这比只挑一个权重更有说服力。

### 4.5.3　Bootstrap 保证度

对每个设计（终点 × 人群）：

1. 从 MUSE 与 TULIP 1 的各组患者中有放回抽取 n 个患者（n 为该组原样本量）；
2. 在 10,000 个 bootstrap 样本中，计算 anifrolumab vs 安慰剂的治疗差异；
3. 按权重 w 合并两项研究的治疗效应分布；
4. 对 TULIP 2 给定的每组样本量，计算每个 bootstrap 样本下的 power；
5. assurance = 这些 power 的平均值（印刷 48–49）。

作者还做了 Beta 分布先验的敏感性分析，结果与 bootstrap 几乎完全一致（印刷 49）。

### 4.5.4　结果

原书 Figure 4.2 的定性结论（印刷 49–50）：

- **BICLA 在任意 w、全人群或 IFN-high 中，保证度都高于 SRI-4**；
- 原因：MUSE 中两终点差异小，TULIP 1 中差异大；
- **BICLA+OCS 减量**会使保证度**略有提高**；
- 但 BICLA+OCS 的监管先例较少，这点提升不足以支持它替代单用 BICLA；
- 终点推荐不依赖权重；**人群选择则不那么显然**。

### 4.5.5　人群：加权保证度

作者用**加权保证度**比较人群（印刷 50）：全人群成功可以让全部患者获益；IFN-high 亚组成功只让该亚组获益，因此亚组保证度要按亚组患者比例折减。用公式表达（教学简化）：

$$
A_{\text{weighted}}(\text{亚组})=p_{\text{IFN-high}}\times A_{\text{IFN-high}},
\qquad
A_{\text{weighted}}(\text{全人群})=A_{\text{全人群}}.
$$

即使 IFN-high 的保证度更高，乘以亚组比例后也往往低于全人群；原书 Figure 4.4 显示全人群的加权保证度更高（印刷 50）。此外，团队倾向于沿用 TULIP 1 的主要分析人群，让所有已入组患者进入主要分析。最终推荐：**全人群 BICLA**。

作者还提醒：IFN-high 的效应确实更明显，但 IFN-low 在 TULIP 1/MUSE 中也显示获益，后来在 TULIP 2 得到证实（印刷 50–51）。

## 4.6　数据驱动选择的偏倚与敏感性分析

TULIP 2 本身是独立研究；适当的多重检验程序控制研究内 FWER；改动依据不来自 TULIP 2、也不进入最终分析，因此不会造成估计偏倚（印刷 51）。但**主要终点与人群是数据驱动地挑出来的**，申办方仍可能高估成功概率。为此作者做了偏倚敏感性分析（印刷 51）：

1. 从先前数据估计八个终点/人群组合的相关矩阵；
2. 在「所有真实治疗效应相同」的情形下模拟；
3. 比较「取最大值选出的组合」的平均治疗效应与「保持原设计」的平均效应；
4. 把差值从推荐设计（全人群 BICLA）的保证度中减去；
5. 比较调整后 BICLA vs 未调整 SRI-4。

结果：调整后 BICLA 的保证度仍明显高于 SRI-4 的未调整保证度；调整幅度没有更大，因为候选设计的治疗效应**高度相关**（印刷 52）。作者也承认这个方法可能**高估**偏倚，因为实际决策还会考虑临床与监管因素；它只是有益的敏感性展示，不是精确校正。

## 4.7　TULIP 2 的结果与「单试验 vs 两项试验」

TULIP 2 结果发表于 Morand et al. (2020)：全人群中 BICLA 相对安慰剂取得阳性差异；BICLA 在各研究间一致，SRI-4 变异更大；两项 TULIP 的 SRI-4 合并效应低于 MUSE——Ⅱ 期到 Ⅲ 期效应缩水并不罕见（印刷 52）。TULIP 2 的阳性读出，加上 TULIP 1/MUSE 的 BICLA 支持信息，构成多区域获批的证据主体。

### 4.7.1　两项阳性试验 vs 一项更严的试验

作者引 Senn (2008)：要求**一项**试验达到双侧 $p<2\times0.025^2=0.00125$，通常比要求**两项独立**试验各在双侧 0.05 下显著更有效率（印刷 52–53）。两项试验策略的回顾性评估都是**事后**的；本案例的改设计是**前瞻性**的，且 TULIP 2 独立评价——这是它的优势。

### 4.7.2　TULIP 2 的 p 值位置

原书报告（印刷 53）：

- 合并 TULIP 数据的 BICLA 双侧标称 $p<0.001$，满足 $<2\times0.025^2=0.00125$；
- TULIP 2 单独的 BICLA 双侧标称 $p=0.001$，也满足 $<0.00125$；
- 因此 BICLA 的疗效已在一项独立试验中得到证实。

把两项 TULIP 视作一项自适应设计（印刷 53）：在 TULIP 1 后选择终点（第 1 阶段 p 值需多重性调整），TULIP 2 使用所选终点的标称 p 值；可用加权反正态组合检验（Lehmacher & Wassmer 1999）。回顾性应用时，组合检验 p 值以很大裕度显著。FDA 的 CID 试点也强调过「基于期中数据自适应选择终点」的类似方法，允许第 52 周采用优化后的主要终点（FDA 2022）。

### 4.7.3　Holm 的细节

若把合并试验设为双主要假设，用经典非加权 Holm：

- 第一步每个终点按双侧 $2\times0.025^2/2=0.025^2=0.000625$ 检验；
- 原书说 BICLA 的双侧标称 p 值低于 $0.025^2$（数据在档）。

**注意**：TULIP 2 单独的 p=0.001 **不**低于 0.000625；低于 0.000625 的是合并数据的 BICLA p 值（报告为 <0.001，实际值在档）。不要把这两个阈值混在一起。

## 4.8　为什么没有用完全贝叶斯借用

作者明确说本案例**未考虑**完全贝叶斯分析（在治疗效应尺度上借用先前试验信息）；若要做，建议在 TULIP 2 读出前与监管机构讨论并商定借用幅度；这种正式纳入先前数据的方法很有吸引力，但**会对 I 类错误产生影响**（印刷 53）。这为第 12、14 章的动态借用埋下伏笔。

## 4.9　试验完整性：改动可以前瞻，但不能偷看

作者最后强调（印刷 53–54）：

- 设计决策可以在试验前或试验中作出；试验完整性与患者考量始终关键；
- TULIP 2 没有使用任何本试验数据支持改动，因此基于 MUSE/TULIP1 的推荐可在 TULIP2 中独立验证；
- 没有非盲疗效期中分析，所有患者进入主要分析；
- 基于外部信息调整通常是因为新数据难以忽视；改动可能提高成功机会，但决策过程引入的偏倚难以精确建模；
- 对确证性试验的独立分析更直接；**当改动依据外部信息时不需要 alpha 调整**；
- 基于试验内部信息的自适应设计效率更高，但期中数据估计不确定；外部信息可以提供更多数据；
- 单试验规则有提高效能的潜力；一项有先前证据支持的 Ⅲ 期试验，或带双主要终点的多重检验程序，是稳健选择；中途改终点时，组合检验或 CID 试点方法是合理路径。

## 图 4.1　Assurance：把先验不确定性积分掉

```html
<div class="viz" data-viz id="viz-04-assurance">
  <div class="viz-head">
    <p class="viz-title">图 4.1　Power 与 assurance：先验让「成功概率」不再是单点</p>
    <p class="viz-sub">教学模型：设计效应 θ=1 时单侧 alpha=0.025、power=80%；power(θ)=Φ(θ/se−z_α)，se=1/(z_α+z_β)。先验 θ~N(m,s)；assurance 是对 power 按先验密度积分。曲线为 power，虚线为先验密度（缩放）。不是 TULIP 2 的 bootstrap 结果。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v4-m">先验均值 m（设计效应=1）</label>
        <input id="v4-m" type="range" min="0.50" max="1.50" step="0.05" value="1.00">
        <span class="ctl-val" id="v4-m-val">1.00</span>
      </div>
      <div class="ctl">
        <label for="v4-s">先验 SD s</label>
        <input id="v4-s" type="range" min="0" max="0.60" step="0.05" value="0.30">
        <span class="ctl-val" id="v4-s-val">0.30</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v4-assurance" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v4-assurance-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Power(θ)</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>先验密度（缩放）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-04-assurance");
    var canvas = document.getElementById("v4-assurance");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var mIn = document.getElementById("v4-m");
    var sIn = document.getElementById("v4-s");
    var mVal = document.getElementById("v4-m-val");
    var sVal = document.getElementById("v4-s-val");
    var read = document.getElementById("v4-assurance-readout");

    var ZA = 1.959964, ZB = 0.841621;
    var SE = 1 / (ZA + ZB);

    function normCdf(z) {
      var t = 1 / (1 + 0.2316419 * Math.abs(z));
      var d = 0.3989423 * Math.exp(-z * z / 2);
      var p = d * t * (0.3193815 + t * (-0.3565638 + t * (1.781478 + t * (-1.821256 + t * 1.330274))));
      return z > 0 ? 1 - p : p;
    }
    function power(th) { return normCdf(th / SE - ZA); }
    function prior(th, m, s) {
      if (s <= 0) return 0;
      return Math.exp(-0.5 * Math.pow((th - m) / s, 2)) / (s * Math.sqrt(2 * Math.PI));
    }
    function assurance(m, s) {
      if (s <= 0) return power(m);
      var sum = 0, step = 0.005;
      for (var th = -1.5; th <= 3.5; th += step) sum += power(th) * prior(th, m, s) * step;
      return sum;
    }

    function draw() {
      var m = +mIn.value, s = +sIn.value;
      mVal.textContent = m.toFixed(2);
      sVal.textContent = s.toFixed(2);
      var A = assurance(m, s);
      var chart = new C.Chart(canvas, {
        height: 360,
        margin: { top: 24, right: 24, bottom: 54, left: 66 },
        xDomain: [0, 2.4], yDomain: [0, 1.05],
        xTickValues: [0, 0.5, 1.0, 1.5, 2.0],
        yTicks: 5, xLabel: "真实效应 θ（设计效应 = 1）", yLabel: "概率",
        yFormat: function (v) { return (v * 100).toFixed(0) + "%"; },
        xFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales().axes();

      var pts = [];
      for (var th = 0; th <= 2.4; th += 0.01) pts.push([th, power(th)]);
      chart.line(pts, { color: "var(--series-1)", width: 2.2 });

      // 先验密度缩放：峰值 0.30
      var maxP = prior(m, m, s || 0.01);
      var pts2 = [];
      for (var th2 = 0; th2 <= 2.4; th2 += 0.01) {
        var d = s > 0 ? prior(th2, m, s) / maxP * 0.30 : (Math.abs(th2 - m) < 0.03 ? 0.30 : 0);
        pts2.push([th2, d]);
      }
      chart.line(pts2, { color: "var(--series-2)", width: 1.8, dash: "5 4" });
      chart.vline(m, { color: "var(--accent)", dash: "3 3" });
      chart.dots([[m, power(m)]], { color: "var(--accent)", r: 5 });

      read.innerHTML =
        "先验 m=<b>" + m.toFixed(2) + "</b>，s=<b>" + s.toFixed(2) + "</b>；" +
        "设计 θ=1 时 power=<b>80.0%</b>；assurance=<b>" + (A * 100).toFixed(1) + "%</b>。" +
        "先验均值对应的 power 为 <b>" + (power(m) * 100).toFixed(1) + "%</b>。" +
        "<br>" + (A < 0.8 ? "assurance 低于 80%：先验的不确定性/悲观把成功概率拉低。" : A > 0.8 ? "assurance 高于 80%：先验比设计假设更乐观。" : "assurance 恰好等于 80%：先验集中在设计假设。") +
        "<br>教学模型：正态先验 + 正态近似 power；原书用 bootstrap 从 MUSE/TULIP1 构造治疗效应分布。";
    }

    mIn.addEventListener("input", draw);
    sIn.addEventListener("input", draw);
    document.getElementById("viz-04-assurance").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

## 图 4.2　七种设计的终点 × 人群组合

```html
<div class="viz" data-viz id="viz-04-designs">
  <div class="viz-head">
    <p class="viz-title">图 4.2　TULIP 2 的八种终点/人群组合</p>
    <p class="viz-sub">点击下拉框切换设计；图会高亮对应组合，并给出原书的定性结论。这里的「推荐」是原书基于 assurance、监管先例、加权保证度与团队偏好得出的，不是本教程的决策规则。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v4-design">设计方案</label>
        <select id="v4-design">
          <option value="0">现行：SRI-4 / 全部</option>
          <option value="1">1：SRI-4 / IFN-high</option>
          <option value="2">2：BICLA / 全部（推荐）</option>
          <option value="3">3：BICLA / IFN-high</option>
          <option value="4">4：SRI-4+OCS / 全部</option>
          <option value="5">5：SRI-4+OCS / IFN-high</option>
          <option value="6">6：BICLA+OCS / 全部</option>
          <option value="7">7：BICLA+OCS / IFN-high</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v4-designs" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v4-designs-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-04-designs");
    var canvas = document.getElementById("v4-designs");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var sel = document.getElementById("v4-design");
    var read = document.getElementById("v4-designs-readout");

    var BOXES = [
      { id: "0", x: 0, y: 1, title: "现行", sub: "SRI-4 · 全部" },
      { id: "1", x: 1, y: 1, title: "1", sub: "SRI-4 · IFN-high" },
      { id: "2", x: 2, y: 1, title: "2 ★", sub: "BICLA · 全部" },
      { id: "3", x: 3, y: 1, title: "3", sub: "BICLA · IFN-high" },
      { id: "4", x: 0, y: 0, title: "4", sub: "SRI-4+OCS · 全部" },
      { id: "5", x: 1, y: 0, title: "5", sub: "SRI-4+OCS · IFN-high" },
      { id: "6", x: 2, y: 0, title: "6", sub: "BICLA+OCS · 全部" },
      { id: "7", x: 3, y: 0, title: "7", sub: "BICLA+OCS · IFN-high" }
    ];

    var TEXT = {
      "0": "现行设计：SRI-4 / 全部。TULIP 1 的 SRI-4 主要终点未达标；这是重设计的基线。",
      "1": "SRI-4 / IFN-high：机制相关亚组，效应可能更大，但人群窄；加权保证度要乘以亚组比例，通常不如全人群。",
      "2": "BICLA / 全部：原书推荐。BICLA 在任意权重 w 下保证度高于 SRI-4；全人群让所有患者获益；TULIP 2 最终在此设计上取得阳性 BICLA 结果。",
      "3": "BICLA / IFN-high：亚组效应更大，但只覆盖部分患者；原书 Figure 4.3/4.4 不支持仅选亚组。",
      "4": "SRI-4+OCS / 全部：把 OCS 减量纳入应答定义；保证度可能变化，但 SRI-4 本身在 TULIP 1 表现不佳。",
      "5": "SRI-4+OCS / IFN-high：同时缩小终点与人群，先例与人群覆盖都受限。",
      "6": "BICLA+OCS / 全部：保证度比单用 BICLA 略高，但 BICLA+OCS 的监管先例少；这点提升不足以支持替代单用 BICLA。",
      "7": "BICLA+OCS / IFN-high：终点和人群都更窄，先例更少。"
    };

    function draw() {
      var key = sel.value;
      var chart = new C.Chart(canvas, {
        height: 300, margin: { top: 18, right: 18, bottom: 18, left: 18 },
        xDomain: [0, 4], yDomain: [0, 2], yGrid: false, xTickValues: [], yTickValues: []
      });
      chart.setScales([0, 4], [0, 2]);
      chart.plotG = C.el("g", {}, chart.svg);

      for (var i = 0; i < BOXES.length; i++) {
        var b = BOXES[i], on = b.id === key;
        chart.rect(b.x + 0.04, b.y + 0.12, 0.92, 0.76, {
          color: on ? "var(--accent-soft)" : "var(--surface-2)",
          stroke: on ? "var(--accent)" : "var(--line)",
          strokeWidth: on ? 2 : 1, radius: 6
        });
        chart.text(chart.x(b.x + 0.5), chart.y(b.y + 0.58), b.title, {
          anchor: "middle", size: 13, weight: on ? 700 : 600,
          color: on ? "var(--accent)" : "var(--ink-2)"
        });
        chart.text(chart.x(b.x + 0.5), chart.y(b.y + 0.30), b.sub, {
          anchor: "middle", size: 9.5, color: on ? "var(--accent)" : "var(--ink-3)"
        });
      }
      read.innerHTML = TEXT[key];
    }

    sel.addEventListener("change", draw);
    document.getElementById("viz-04-designs").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

## 案例复盘：TULIP 2 的决策链

把整章压成一条决策链：

1. **TULIP 1 失败**（SRI-4 主要终点未达标），但 BICLA 与器官特异性终点提示获益；
2. **确认 TULIP 2 盲态、无期中、随访完成** → 可以用外部信息重设计，不碰试验内数据；
3. **列出七种终点/人群组合**；
4. **用 MUSE + TULIP 1 的患者级 bootstrap 构造治疗效应分布**；
5. **用 assurance 比较设计**，权重 w 从 0 到 1 全范围展示；BICLA 在任意 w 下优于 SRI-4；
6. **加 OCS 减量略升 assurance，但先例少** → 不选；
7. **加权保证度支持全人群** → 选 BICLA / 全部；
8. **做数据驱动选择的偏倚敏感性分析** → BICLA 仍优于 SRI-4；
9. **TULIP 2 独立分析，无需 alpha 调整**；最终 BICLA 阳性；
10. **回顾性把两项 TULIP 视作自适应设计**，p 值以很大裕度满足更严阈值。

**关键区分**：TULIP 2 的改动是**前瞻性外部信息自适应**；它没有使用 TULIP 2 的内部数据，所以独立分析不需要 alpha 调整。若改动基于 TULIP 2 的期中数据，就必须用组合检验/alpha 调整——那是另一类设计（第 5、6 章）。

## 教学补充：assurance 与 power 的三个常见误解

1. **「assurance 就是 power」**：错。Power 是固定 θ 的条件概率；assurance 对 θ 的先验积分。先验越分散，两者差得越多。
2. **「assurance 越高，试验越容易成功」**：不完全。Assurance 依赖先验；换一个先验，同一设计的 assurance 会变。它衡量的是「在你对 θ 的信念下」的成功概率，不是客观保证。
3. **「数据驱动选设计后 assurance 仍然可信」**：不一定。选设计本身引入偏倚；TULIP 2 用敏感性分析量化，但作者承认可能高估偏倚。**数据驱动选择的 assurance 需要打折扣。**

### Alpha 算术的补充

作者引 Senn 的结论：要求**一项**试验达到双侧 $p<2\times0.025^2=0.00125$，通常比要求**两项独立**试验各在双侧 0.05 下显著更有效率。这里 0.00125 是作者给出的等价阈值，我们按原书引用，不再另做推导。关键是分清三个数：

- **0.00125**：两项试验等价的单试验双侧阈值；
- **0.000625**：Holm 第一步每个终点的阈值；
- **0.001**：TULIP 2 单独的 BICLA 双侧标称 p 值。

TULIP 2 的 0.001 低于 0.00125，但不低于 0.000625；低于 0.000625 的是合并数据的 BICLA p 值（报告 <0.001，实际值在档）。

## 练习

<div class="exercise">
<div class="ex-num">练习 4.1　Power 与 assurance</div>
<p>某设计在 θ=1 时 power=80%。若先验为 θ~N(1,0.3)，assurance 大致是多少？为什么不是 80%？若先验为 θ~N(0.8,0)，assurance 是多少？</p>
<details><summary>展开答案</summary>
<div>
<p>θ~N(1,0.3) 时 assurance 约 <b>74.0%</b>（`code/chapter-04.R` 实跑），低于 80%，因为 power 曲线在 θ=1 附近不是常数，先验的分散把一部分概率放到低 power 区域。θ~N(0.8,0) 时 assurance=power(0.8)≈<b>61.1%</b>，因为先验退化成一个点，assurance 退化为该点的 power。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.2　SRI-4 与 BICLA</div>
<p>从「部分改善」和「器官加权」两个维度，比较 SRI-4 与 BICLA。为什么 SLE 试验需要复合终点？</p>
<details><summary>展开答案</summary>
<div>
<p>SRI-4 基于 SLEDAI：某个症状要完全缓解才计改善，部分改善/恶化对评分无影响；对某些器官系统赋更高权重。BICLA 基于 BILAG：能捕捉部分改善，对所有器官系统等权；要求所有基线中重度 BILAG 器官系统均改善。SLE 可累及多个器官，单一器官指标无法概括疾病活动度，复合终点能跨器官系统评价；两类终点的差异决定它们在同一试验中可能给出不同结果。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.3　OCS 的伴随事件策略</div>
<p>MUSE 与 TULIP 对 OCS 减量分别采用什么策略？TULIP 2 又探索了什么？为什么这个策略选择会影响终点定义？</p>
<details><summary>展开答案</summary>
<div>
<p>MUSE 主要分析采用<b>复合策略</b>：OCS 减量成功是应答者定义的一部分（SRI-4+OCS 减量）。TULIP 采用<b>治疗政策</b>：主要终点不要求 OCS 减量成功，即使减量失败也按治疗政策处理。TULIP 2 重新探索复合终点（SRI-4/BICLA+OCS 减量）。策略选择改变「应答者」的定义，从而改变终点与效应估计；复合策略把减量失败视为无应答，治疗政策则不因减量失败而判无应答。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.4　为什么可以重设计 TULIP 2</div>
<p>TULIP 2 重设计时，哪四个条件保证没有使用试验内数据？如果没有这些条件，会怎样？</p>
<details><summary>展开答案</summary>
<div>
<p>（1）TULIP 2 仍完全盲态；（2）未做过任何期中分析；（3）未报告任何结果；（4）所有患者已完成 52 周随访，无实施层面干扰影响主要结局。若没有这些条件，使用 TULIP 2 内部数据挑选终点/人群会引入偏倚，独立分析不再成立，通常需要 alpha 调整与组合检验；试验完整性也会受质疑。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.5　七种设计</div>
<p>列出终点（SRI-4、BICLA、SRI-4+OCS、BICLA+OCS）与人群（全部、IFN-high）的八种组合；原书推荐哪一种？为什么不是 BICLA+OCS？</p>
<details><summary>展开答案</summary>
<div>
<p>共 8 种：SRI-4/全部（现行）、SRI-4/IFN、BICLA/全部、BICLA/IFN、SRI-4+OCS/全部、SRI-4+OCS/IFN、BICLA+OCS/全部、BICLA+OCS/IFN。推荐 <b>BICLA/全部</b>。BICLA+OCS 的保证度略高，但 BICLA+OCS 的监管先例少，这点提升不足以支持替代单用 BICLA；作者选择更稳的 BICLA。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.6　权重 w</div>
<p>w 的定义是什么？w=1、w=0 分别代表什么？按样本量导出的 w 是多少？为什么作者要展示完整权重范围？</p>
<details><summary>展开答案</summary>
<div>
<p>w 是赋予 TULIP 1 的相对权重：w=1 只用 TULIP 1，w=0 只用 MUSE。按样本量 w=364/(364+201)=<b>0.644</b>。展示完整范围是为了看「某个设计是否在任意权重下都更好」；若一致更优，项目团队与监管各方更容易达成共识，而不是只在某一个权重下取胜。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.7　Bootstrap 保证度</div>
<p>用三句话描述 bootstrap 保证度的计算步骤。为什么 Beta 先验的敏感性分析重要？</p>
<details><summary>展开答案</summary>
<div>
<p>（1）从 MUSE 与 TULIP 1 的各组患者中有放回抽取 n 个，重复 10,000 次，计算每次的治疗差异；（2）按权重 w 合并两项研究的治疗效应分布，对 TULIP 2 的样本量计算每个样本的 power；（3）assurance = 10,000 个 power 的平均。Beta 先验敏感性分析用参数分布替代患者级 bootstrap，结果几乎一致，说明保证度结论对先验构造方式不敏感。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.8　加权保证度与人群</div>
<p>IFN-high 亚组的保证度高于全人群，为什么仍可能选择全人群？用「乘以可获益人群比例」解释。</p>
<details><summary>展开答案</summary>
<div>
<p>若只检验 IFN-high 并成功，只有该亚组患者获益；亚组策略的加权保证度 = 亚组保证度 × 亚组患者比例。全人群成功则全部患者获益。即使亚组保证度更高，乘以比例后也可能低于全人群。原书 Figure 4.4 显示全人群加权保证度更高，且团队希望沿用 TULIP 1 的主要分析人群，让所有已入组患者进入分析。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.9　数据驱动选择的偏倚</div>
<p>为什么 TULIP 2 独立分析不需要 alpha 调整，但仍要做偏倚敏感性分析？两者分别处理什么问题？</p>
<details><summary>展开答案</summary>
<div>
<p>不需要 alpha 调整，是因为改动只用了外部信息（MUSE/TULIP1），TULIP2 自身独立、没有用其内部数据，研究内 FWER 由适当的多重检验控制。偏倚敏感性分析处理的是另一类问题：终点/人群是数据驱动地挑出来的，申办方可能高估成功概率；作者用相关矩阵模拟、在真实效应相同时比较所选组合与保持原设计的平均效应，把差值从保证度中减去。一个处理「检验有效性」，一个处理「估计/成功概率的乐观偏倚」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.10　单试验 vs 两项试验</div>
<p>两项独立试验各双侧 0.05，等价于单试验双侧 p 小于多少？TULIP 2 单独的 p=0.001 是否满足？是否满足 Holm 第一步的 0.000625？</p>
<details><summary>展开答案</summary>
<div>
<p>等价于双侧 $2\times0.025^2=0.00125$。TULIP 2 单独 p=0.001 <b>满足</b> 0.00125；但 <b>不满足</b> Holm 第一步的 $0.025^2=0.000625$。原书说「低于 0.025^2（数据在档）」指的是合并数据的 BICLA p 值（报告 <0.001，实际值在档），不是 TULIP 2 单独的 0.001。不要把两个阈值混在一起。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| assurance | 保证度 | 对先验不确定性积分后的平均成功概率 |
| power | 检验效能 | 固定真实效应下的成功概率 |
| prior distribution | 先验分布 | 对治疗效应的不确定性 |
| elicitation | 专家获取 | 从专家判断构造先验 |
| systemic lupus erythematosus (SLE) | 系统性红斑狼疮 | 高度异质的自身免疫病 |
| SRI-4 | SLE 应答指数 4 | 基于 SLEDAI 的复合应答终点 |
| BICLA | 基于 BILAG 的狼疮复合评估 | 捕捉部分改善、等器官权重的复合终点 |
| SLEDAI | SLE 疾病活动指数 | SRI 的基础量表 |
| BILAG | 英国狼疮评估组指数 | BICLA 的基础量表 |
| OCS | 口服糖皮质激素 | SLE 标准治疗，需减量 |
| intercurrent event | 伴随事件 | 影响测量/解释的事件 |
| composite strategy | 复合策略 | 把伴随事件纳入应答定义 |
| treatment policy | 治疗政策 | 不因伴随事件改变治疗效应定义 |
| bootstrap | 自助法 | 有放回重抽样估计分布 |
| IFN-high | 高干扰素基因标签 | 机制相关亚组 |
| weighted assurance | 加权保证度 | 按可获益人群比例折减 |
| familywise error rate (FWER) | 族错误率 | 多个假设下至少一次错误的概率 |
| Holm procedure | Holm 程序 | 逐步多重检验 |
| combination test | 组合检验 | 合并不同阶段 p 值 |
| inverse normal method | 反正态法 | 一种组合检验权重方法 |
| data-driven selection | 数据驱动选择 | 用数据挑终点/人群，可能引入偏倚 |
| sensitivity analysis | 敏感性分析 | 检查结论对假设的稳健性 |
| twin studies | 孪生研究 | TULIP 1 与 TULIP 2 |
| CID pilot | 复杂创新设计试点 | FDA 推动创新设计的试点 |

## 易错点

1. **把 assurance 当 power**。Power 是固定 θ；assurance 对先验积分。先验分散时 assurance 低于 power。
2. **以为 assurance 越高越好**。它依赖先验；换先验会变，不能当成客观保证。
3. **把 SRI-4 与 BICLA 当成可互换**。两者对部分改善与器官加权不同，同一试验可能给出不同结果。
4. **混淆 OCS 的复合策略与治疗政策**。MUSE 复合、TULIP 治疗政策、TULIP2 再探索复合；策略改变应答者定义。
5. **以为 TULIP 2 用了试验内数据**。它完全盲态、无期中、随访完成；只用外部信息，所以独立分析不需 alpha 调整。
6. **把「数据驱动选择」当成无偏**。选择本身引入乐观偏倚；作者做敏感性分析，且承认可能高估偏倚。
7. **把 BICLA+OCS 的略高 assurance 当成推荐理由**。监管先例少，提升不足以替代单用 BICLA。
8. **把亚组保证度直接比较**。亚组策略要乘以亚组比例；加权保证度可能不如全人群。
9. **把 0.00125 与 0.000625 混用**。前者是两项试验等价的单试验阈值；后者是 Holm 第一步每终点阈值。
10. **以为「不需要 alpha 调整」适用于所有自适应**。只适用于基于外部信息、独立分析的改动；试验内自适应通常需要组合检验/alpha 调整。
11. **忽略试验完整性**。即使外部信息可用，也要确保盲态、无期中、无结果泄露；否则独立分析不成立。
12. **把完全贝叶斯借用当成免费效率**。它会改变 I 类错误，需事前与监管沟通。

## 原书问题记录

1. **译本目录标题未译**：第 4 章在译本目录/索引页仍是英文原题，正文标题为「TULIP 2 主要终点的适应性调整」。本讲用正文中文标题（source_issues #4）。
2. **译本页码元信息**：本章文件头标「原书第 56–66 页」，是 PDF 物理页；印刷页是 **45–55**（减 11）。
3. **Table 4.1 的“TULIP 2 主要终点”**：表中写「SRI-4（改用 BICLA）」，是重设计后的最终终点；不要把 TULIP 2 的初始设计与最终设计混为一谈。
4. **Figure 4.2–4.5 的具体数值**：原书图给出保证度曲线，但正文没有逐一列出数值；本讲只复述定性结论，图 4.1 与图 4.2 是教学重绘，不冒充原图。
5. **TULIP 2 的 p 值与 Holm 阈值**：原书说 BICLA 的双侧标称 p 值低于 $0.025^2$（数据在档），但 TULIP 2 单独报告的是 p=0.001；本讲明确区分合并数据与单独试验，避免把 0.001 说成低于 0.000625。
6. **Figure 4.1 的图注写错研究**：原书英文 PDF 与中译本图注都写「separately for MUSE (white) and TULIP 2 (dark)」，但正文与 bootstrap 实际用的是 **TULIP 1**；图注应为 TULIP 1。这是原书错误，不是译本问题；本讲按正文用 TULIP 1（source_issues #10）。

## 复习清单

- [ ] 能写出 assurance 的积分定义
- [ ] 能解释 assurance 与 power 的差别
- [ ] 能说出先验均值/不确定性对 assurance 的影响
- [ ] 能说出 MUSE、TULIP 1、TULIP 2 的样本量与主要终点
- [ ] 能比较 SRI-4 与 BICLA 的构造
- [ ] 能说出 OCS 在 MUSE/TULIP 的不同策略
- [ ] 能说出 TULIP 1 失败后的重设计窗口与四个完整性条件
- [ ] 能列出七种终点/人群组合
- [ ] 能解释 bootstrap 保证度的步骤
- [ ] 能解释权重 w 与样本量权重 0.644
- [ ] 能说出 BICLA 为何在任意 w 下优于 SRI-4
- [ ] 能说出 BICLA+OCS 略高但不推荐的理由
- [ ] 能解释加权保证度与全人群选择
- [ ] 能说出数据驱动选择的偏倚与敏感性分析
- [ ] 能说出 TULIP 2 的 BICLA 结果
- [ ] 能说出单试验 0.00125 与 Holm 0.000625 的区别
- [ ] 能解释为什么本案例不需要 alpha 调整
- [ ] 能说出完全贝叶斯借用未被采用的原因
- [ ] 能说出试验完整性的四个条件
- [ ] 能说出两条监管沟通教训
- [ ] 能说出本讲与第 5、6 章「试验内自适应」的区别
- [ ] 能说出下一讲的主题

## 下一讲

第 5 章 **非盲样本量重新估计：一项案例研究**（印刷 56–67）。TULIP 2 用**外部**信息改终点，不需要 alpha 调整；第 5 章的 SSR 用**试验内**期中数据改样本量，必须用组合检验、信息分数与条件效能守住 I 类错误。下一讲会把「看了期中数据后改样本量」这件事的有效性条件讲清楚。

> **读法建议**：先把图 4.1 的先验 SD 从 0 拉到 0.5，观察 assurance 从 80% 降到约 69%；再读 4.7.2 的 0.00125 与 0.000625。前者说明「先验不确定性会吃掉成功概率」，后者说明「两项试验的 alpha 账不能只算一半」。
