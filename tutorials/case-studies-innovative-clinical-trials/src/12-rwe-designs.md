# 第 12 章　利用真实世界证据的先进临床试验设计

> 真实世界证据（RWE）最常见的用法，是「单臂试验 + 一个合成对照」；但当一个适应证有多条治疗线、多个对照方案时，只比一个对照不够。本章给出两类进阶设计：**平台 RWE 设计**把同一试验治疗同时与多个标准治疗/合成对照比较；**混合 RWE 设计**把随机试验的同期对照与历史/RWD 对照「有条件地」合并，以在超罕见病中提高效能。前者以 DLBCL 的 RE-MIND2 为例，后者以条件性借用、中间结局辅助借用和罕见血液病案例为例。
>
> 作者：Qing Li、Yingying Liu、Debarshi Dey（印刷 205–220；引言 205–206、12.1 206–209、12.2 209–218、12.3 218、参考文献 218–220）。
>
> **读法提醒**：RWE 设计的核心不是「把外部数据加进来」，而是**先证明可比性，再决定借不借、借多少、怎么借**。倾向评分只能平衡已观测协变量；结局可比性检查也只能排除部分未测量混杂。任何「借用后 p 值变小」都必须放回 Ⅰ 类错误、数据质量和监管可接受性里读。书中的 FDA 指南日期与案例数字都具有时效性/情境性，采用前查官方最新文件。

## 学习目标

学完这一讲，你应该能：

1. 说出 RCT 作为金标准的理由，以及它在罕见病、资源受限、多药比较中的局限；
2. 说出 FDA RWE 相关指南的时间线（2018 框架、2021 草案、2022 数据标准/ECT 草案），并标注其时效性；
3. 说出外部对照试验（ECT）的四种类型：历史对照、自然史对照、外部同期对照、合成对照；
4. 写出倾向评分的 logistic 模型，并说出匹配、分层、IPTW 三种用法；
5. 复述平台 RWE 设计的六步流程与多重性调整；
6. 复述 DLBCL 案例的队列、9 个协变量、3454/961/282/235、81→76、76/75/74 配对；
7. 说出 DLBCL 案例的 OS/ORR/CR/DOR/PFS 结果，以及「ORR difference」重复出现的文本错误；
8. 说出条件性借用的四步：构造 HC 候选、协变量平衡、结局可比性、合并 CA=HC+CC；
9. 解释为什么匹配只用基线协变量、为什么要在揭盲前完成；
10. 解释条件性借用的 Ⅰ 类错误/借用率/效能随 CC 均值偏离 HCP 的变化；
11. 说出中间结局辅助借用的动机、匹配对象与 ASD 准则；
12. 解释为什么中间结局辅助借用只有在中间结局与主要终点高相关时才可控 Ⅰ 类错误；
13. 复述罕见血液病案例的 90 例、2:1、115 事件、100 例 HCP、借 30 例；
14. 复述无借用 HR 0.655（p=0.065）、条件性借用 0.629（p=0.0148）、中间结局借用 0.6141（p=0.0104）；
15. 说出 90 例与 115 事件的不一致/歧义，以及 68% CI 的非标准选择；
16. 能对一项 RWE 借用设计提出至少八项复核问题（可比性、盲法、Ⅰ 类错误、数据质量、监管）。

## 先修检查

| 概念 | 一句话回顾 | 本讲用在哪里 |
|---|---|---|
| RCT | 随机化降低未测量混杂，评价因果效应的金标准 | 引言 |
| RWD / RWE | 真实世界数据/由其分析得到的证据 | 全章 |
| 外部对照试验（ECT） | 用试验外数据作对照的设计 | 引言 |
| 合成对照 | 由 RWD 构造的对照 | 平台 RWE、混合 RWE |
| 倾向评分 | 给定协变量下接受治疗的概率 | 平台 RWE、混合 RWE |
| 匹配 / 分层 / IPTW | 用倾向评分平衡协变量的三种方法 | 12.1 |
| ASD | 绝对标准化差异，衡量协变量平衡 | 12.1–12.2 |
| 混杂 | 同时影响治疗与结局的变量 | 全章 |
| 未测量混杂 | 未观测/未纳入模型的混杂 | 借用设计的核心风险 |
| 历史对照池（HCP） | 可用于构造历史对照的既往数据 | 12.2 |
| 条件性借用 | 先检验可比性，再决定是否合并历史对照 | 12.2.1 |
| 中间结局 | 治疗后较早测量、与主要终点相关的结局 | 12.2.2 |
| Ⅰ 类错误 | 原假设为真时错误拒绝 | 12.2 |
| 借用率 | 实际借用历史数据的概率/比例 | 12.2.1 |
| 检验效能 | 正确拒绝错误原假设的概率 | 12.2 |
| 索引日期 | 开始某治疗的时点，生存终点起算 | 12.1 |
| 事件数 | 生存分析所需的事件数量 | 12.2.3 |
| HR | 风险比 | 12.1–12.2 |
| 68% CI | 约 ±1 SE 的区间 | 12.2.3（非标准选择） |
| 监管指南 | FDA/EMA/NMPA 等发布的 RWE/ECT 文件 | 引言、12.3 |

## 引言：为什么需要 RWE 设计

随机临床试验（RCT）长期被视为评价治疗有效性与安全性的**金标准**，因为随机化降低了未测量混杂带来的偏倚（Meldrum 2000）。但 RCT 也有现实局限（印刷 205）：

- 入组大量受试者耗时长、花费高，资源有限的申办方难以承受；
- 对某些罕见且危及生命的疾病，随机化（尤其安慰剂对照）有时不符合伦理；
- 多种候选药物同时开发时，不可能把所有药物都与其他药物逐一做 RCT。

因此，监管机构、临床医生与统计学家都在评估替代方法。书里列出的 FDA 文件时间线（印刷 205–206）：

| 时间 | 文件 | 与本讲的关系 |
|---|---|---|
| 2018-12 | FDA RWE 项目战略框架 | RWE 监管使用的总体框架 |
| 2018 | EHR 数据用于临床研究指南 | RWD 来源之一 |
| 2021-12 | RWD/RWE 支持监管决策的考虑因素（草案） | RWE 证据标准 |
| 2021 | EHR/理赔数据、登记库指南 | 不同 RWD 类型 |
| 2022 | 含 RWD 提交的数据标准（最终） | 数据标准/文件 |
| 2022-02 | 外部对照试验（ECT）设计与实施考虑（草案） | 历史/自然史/外部同期/合成对照 |

> **时效性提醒**：以上是作者写作时点（书出版 2024）的监管时间线；FDA 指南可能更新，其他地区（NMPA 2020、欧盟、日本）也有各自文件。写方案或申报前必须查最新官方一手资料，不能把书里的日期当现行法规。

**ECT 的四种类型**（书里引用的 2022 草案）：

1. **历史对照**：用既往试验/数据作对照；
2. **自然史对照**：用疾病自然史数据作对照；
3. **外部同期对照**：用当前时期外部数据作对照；
4. **合成对照**：由多个数据源/模型构造的对照。

指南建议申办方结合**科学与监管情境、数据质量与可获得性、潜在偏倚与局限**评估 ECT 适用性；设计建议包括对照数据来源选择与特征刻画、入选标准、终点与评估、统计方法、减少偏倚与数据质量措施；监管考虑包括批准前与 FDA 沟通、ECT 能否提供实质性证据、对标签与上市后要求的影响。

书里还提到其他综述：Bolislis et al. (2020) 分析 27 个 RWD 用于监管批准的案例；Yang and Yu (2021) 综述 RWE 在药物开发全流程的使用；Li et al. (2021) 总结外部组的使用；Li et al. (2020) 讨论倾向评分在 RWE 临床开发中的实践。

本章两部分：

- **Part I**：平台 RWE 设计（DLBCL 案例）；
- **Part II**：混合 RWE 设计（条件性借用、中间结局辅助借用、罕见血液病案例）。

## 12.1　平台 RWE 研究设计：DLBCL 案例

### 12.1.1　方法：一个试验治疗，多个合成对照

RWE 文献常只把一个试验药物与一个合成对照比较（Bolislis et al. 2020; Li et al. 2021）。但在肿瘤等快速发展领域，同一适应证往往有多个新药可用；研究者、临床医生与支付方需要比较多个方案的**相对有效性**。**平台 RWE 设计**（图 12.1，印刷 206）可以把一个感兴趣的试验方案与多个标准治疗、安慰剂、阳性对照或其他治疗比较。

数据来源：

- 治疗组：可能来自单组临床试验；
- 对照组：历史试验、EHR、理赔数据等不同 RWD 来源。

为应对不同组之间的异质性，必须尽量统一：

- 入选/排除标准；
- 基线特征；
- 治疗给药方式；
- **索引日期（index date）**定义；
- 结局测量方式。

然后应用倾向评分等统计建模降低缺乏随机化带来的混杂；在混杂降低后比较治疗效应。

**倾向评分记号**（印刷 207）：

- $i$：数据集中的第 $i$ 个受试者；
- $Z_i$：治疗分配，治疗组 $Z_i=1$，合成对照 $j$ 组 $Z_i=0$；
- $X_i$：观察到的基线协变量；
- $Y_i$：结局；$Y_i(1)$ 为治疗组潜在结局，$Y_i(j)$ 为对照 $j$ 潜在结局。

倾向评分通常用 logistic 回归估计：以 $Z_i$ 为因变量、$X_i$ 为自变量，对每个合成对照 $j$ 拟合，预测概率

\[
e(X_i)=\Pr(Z_i=1\mid X_i)=\frac{1}{1+e^{-X_i\beta}}
\tag{12.1}
\]

即每个受试者的估计倾向评分。

**平台 RWE 六步流程**（印刷 207）：

1. 用已识别的预后变量拟合 logistic 回归，估计倾向评分；
2. 对治疗组与所选合成对照做倾向评分匹配、分层或 IPTW；
3. 用倾向评分分布与绝对标准化差异（ASD）检查基线协变量平衡；
4. 用现有倾向评分方法估计治疗组 vs 所选合成对照的治疗效应；
5. 对所有感兴趣的合成对照重复上述过程；
6. 根据需要做多重性调整（多个对照 = 多个比较）。

> **关键顺序**：先定义人群、索引日期、终点与协变量，再拟合 PS、匹配、查平衡，最后才看结局。匹配过程不能使用结局；否则会把治疗效应「匹配掉」。

### 12.1.2　DLBCL 案例：RE-MIND2 平台设计

**疾病背景**（印刷 207–208）：

- 淋巴瘤分非霍奇金与霍奇金；DLBCL 是最常见的非霍奇金淋巴瘤（Li et al. 2018）。
- R-CHOP（利妥昔单抗、环磷酰胺、多柔比星、长春新碱、泼尼松）一线化疗后，约 30% 患者复发/难治（R/R）（Sarkozy et al. 2019; Crump et al. 2017）。
- R/R DLBCL 可选：来那度胺单药（L）、tafasitamab + 来那度胺（TL）、苯达莫司汀 + 利妥昔单抗（BR）、利妥昔单抗 + 吉西他滨 + 奥沙利铂（R-GemOx）等（NCCN 2021）。
- FDA 于 2020 年 7 月基于 L-MIND 加速批准 tafasitamab，用于不适合 ASCT 的 R/R DLBCL（FDA 2020）。
- RE-MIND（NCT04150328）只提供 TL vs L 的间接比较（Zinzani et al. 2021）；RE-MIND2（NCT04697160）是回顾性观察性队列，构造常规治疗的历史对照，与 L-MIND 的 TL 比较；主要分析 2022 年报告（Nowakowski et al. 2022）。

**数据与设计**（印刷 208）：

- 2010–2020 年，欧洲、北美、亚太的学术医院、公立医院、私立诊所；
- 收集 R/R DLBCL 的全身治疗信息：BR、R-GemOx、R2、Pola-BR、CAR-T 等；
- 电子数据采集：Medidata RAVE eCRF、Cardinal Health 电子调查工具；
- 为贴近 L-MIND 人群，沿用 RE-MIND2 的入选/排除标准（人群、治疗线数、疾病史）；
- 记录重要个体基线特征（表 12.1）。

**队列与协变量**（印刷 208–209）：

- 截至发表有数据的治疗队列：①汇总全身治疗；②BR；③R-GemOx。
- 每个队列构建倾向评分匹配集；9 个关键基线协变量：
  1. 年龄；
  2. Ann Arbor 分期；
  3. 对末线治疗难治；
  4. 既往治疗线数；
  5. 原发难治史；
  6. 既往 ASCT；
  7. LDH 升高；
  8. 中性粒细胞减少；
  9. 贫血。
- 以 9 个协变量的 logistic 回归估计 PS，最近邻匹配；计算 ASD 评估平衡。

**匹配流程与数字**（图 12.2，印刷 209）：

| 队列 | 入组 | 符合匹配 | PPS 配对 |
|---|---:|---:|---:|
| TL（治疗组） | 81 | 76 | 76 |
| 合成对照 1：全身治疗 | 3454 | 961 | 76 |
| 合成对照 2：BR | 3454 | 282 | 75 |
| 合成对照 3：R-GemOx | 3454 | 235 | 74 |

> **读法**：3454 是 RE-MIND2 的入组池；每个合成对照队列都从同一入组池按各自入选/匹配标准筛选，所以图 12.2 中三个对照的「入组」都写 3454。TL 从 81 例降到 76 例符合条件，再匹配出 76 对；三个对照分别匹配 76、75、74 对。ASD 全部 <0.2：全身治疗 0–0.08，BR/R-GemOx 0–0.19。

**终点**（印刷 209–210）：

- 主要：**OS**，从索引日期（开始某治疗）到任何原因死亡；
- 次要：ORR、CR、DOR、EFS、PFS、TTNT、因 AE 中止治疗；
- 本章只展示主要终点与部分次要终点（表 12.2）；完整定义/敏感性分析见 Nowakowski et al. (2022)。

**结果**（表 12.2，印刷 211；文字印刷 210）：

| 对照 | 中位 OS（月，TL vs 对照） | OS HR（95% CI） | p 值 | ORR 差异 | CR 差异 |
|---|---|---:|---:|---:|---:|
| 全身治疗 | 34.1 vs 11.6 | 0.553（0.358–0.855） | 0.0068 | 18.42% | 17.11% |
| BR | 31.6 vs 9.9 | 0.418（0.272–0.644） | <0.0001 | 12.00% | 10.67% |
| R-GemOx | 31.6 vs 11.0 | 0.467（0.305–0.714） | 0.0003 | 22.91% | 16.22% |

TL 的中位 OS 分别为 34.1、31.6、31.6 个月（对应三个匹配子集）；DOR 26.1 个月，三个对照 6.6/9.2/9.5 个月；PFS 也比较显著。TL 的 ORR 为 67.1%/66.7%/68.9%，对照 48.7%/54.7%/45.9%；CR 为 38.2%/38.7%/39.2%，对照 21.1%/28.0%/23.0%。

> **文本陷阱二**：印刷 210 的英文段落把 TL 写成「PL cohort」（「while in the PL cohort the median OS was 34.1, 31.6, and 31.6 months」）。这个 PL 应为 **TL**；本章按 TL 记录（#46）。同时注意 TL 的中位 OS 有三个值（每个匹配子集各自计算），不是一个 34.1。

> **文本陷阱**：印刷 210 的英文段落先写「ORR difference between TL and ... are 18.42%, 12.00%, 22.91%」，紧接着又写「ORR difference ... 17.11%, 10.67%, 16.22%」。第二组其实是 **CR 差异**（表 12.2 的 CR 行），不是 ORR。第 12 讲按表 12.2 修正；这是原书/译本的文本错误（问题 #39）。

**平台 RWE 的价值与限制**：

- 价值：一个治疗组同时与多个对照比较，回答「相对哪个方案更优」，对支付方/临床决策更有用；
- 限制：每个对照都要独立匹配和比较，多重性上升；不同 RWD 来源的索引日期、终点定义、缺失、治疗线数可能不可比；PS 只平衡已观测协变量；匹配后样本量/事件数可能很小（本案例 74–76 对）。

```html
<div class="viz" data-viz id="viz-12-platform">
  <div class="viz-head">
    <p class="viz-title">图 12.1（本讲）　平台 RWE 的多重合成对照与 DLBCL 匹配流程</p>
    <p class="viz-sub">对应原书图 12.2（印刷 209）与表 12.2（印刷 211）。切换合成对照队列，看入组、符合匹配、PPS 配对与主要结果。数字为原书转录；匹配流程为教学重排，不是原图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v12-cohort">合成对照队列</label>
        <select id="v12-cohort">
          <option value="systemic">全身治疗（systemic therapies）</option>
          <option value="br">BR（苯达莫司汀 + 利妥昔单抗）</option>
          <option value="gemox">R-GemOx</option>
        </select>
      </div>
    </div>
    <div id="v12-flow" style="display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:10px"></div>
    <div class="viz-readout prose" id="v12-platform-readout"></div>
  </div>
</div>
<script>
(function () {
  var D = {
    systemic: { label: "全身治疗", eligible: 961, matched: 76,
                hr: "0.553", ci: "0.358–0.855", p: "0.0068",
                orr: "18.42%", cr: "17.11%" },
    br:       { label: "BR", eligible: 282, matched: 75,
                hr: "0.418", ci: "0.272–0.644", p: "<0.0001",
                orr: "12.00%", cr: "10.67%" },
    gemox:    { label: "R-GemOx", eligible: 235, matched: 74,
                hr: "0.467", ci: "0.305–0.714", p: "0.0003",
                orr: "22.91%", cr: "16.22%" }
  };
  function card(title, value, sub, accent) {
    return '<div style="border:1px solid var(--line);background:var(--surface-2);border-radius:12px;padding:12px 14px;min-height:86px">' +
      '<div style="font-size:.72rem;color:var(--ink-3);letter-spacing:.02em">' + title + '</div>' +
      '<div style="font-size:1.35rem;font-weight:700;color:' + (accent ? "var(--series-1)" : "var(--ink-1)") + ';margin:6px 0 3px">' + value + '</div>' +
      '<div style="font-size:.72rem;color:var(--ink-2);line-height:1.35">' + sub + '</div></div>';
  }
  function init() {
    var host = document.getElementById("viz-12-platform");
    if (!host) return;
    var sel = document.getElementById("v12-cohort");
    var flow = document.getElementById("v12-flow");
    var read = document.getElementById("v12-platform-readout");
    function draw() {
      var d = D[sel.value];
      flow.innerHTML =
        card("入组（RE-MIND2 池）", "3454", "TL 治疗组：81 例", false) +
        card("符合匹配", d.eligible, "TL 同标准后：76 例", false) +
        card("PPS 配对", d.matched + " 对", "TL 76 例；最近邻匹配", true);
      read.innerHTML = "<b>" + d.label + "。</b> 入组池 3454；符合匹配 <b>" + d.eligible +
        "</b> 例；PPS 配对 <b>" + d.matched + "</b> 对（TL 76 例）。" +
        " OS HR=<b>" + d.hr + "</b>（95% CI " + d.ci + "），p=" + d.p +
        "；ORR 差异 " + d.orr + "，CR 差异 " + d.cr + "。" +
        " <br><b>读法：</b>每个合成对照都从同一 3454 入组池按各自标准筛选；TL 81→76 例后匹配。ASD 全部 &lt;0.2（全身治疗 0–0.08，BR/R-GemOx 0–0.19），说明匹配后基线协变量平衡良好。三个对照的比较是三个独立比较多，需按需做多重性调整；p 值不能直接当作「三个都显著」的总体证据。";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 12.1 读法**：切换三个队列，配对数是 76/75/74；OS HR 从 0.418（BR）到 0.553（全身治疗）。注意「3454 入组」在三个对照中都出现，因为它们是同一入组池的不同筛选；不是三个独立 3454 例。三个对照的 p 值都未经多重性调整；平台设计的「多对照」意味着 α 需要分配/调整。

## 12.2　混合 RWE 研究设计

### 12.2.1　为什么需要混合设计

对某些严重超罕见疾病，当一种有效药物已经上市后，开发新剂量/新疗法时把受试者随机到安慰剂可能**不符合伦理**；唯一选择是「新试验治疗 vs 已获批方案的阳性对照」。但超罕见病人群太小，几乎不可能招募足够患者证明优效性。如果已获批方案的关键试验数据可用，历史数据池可以作为增强同期对照的自然选项，但**合并前必须评估历史与当前数据的可比性**，以最小化偏倚（印刷 209）。

书里列出的方法：

- **test-then-pool**（Viele et al. 2014）：仅当在显著性水平 α 下不能拒绝「历史与当前相等」的原假设时，才合并历史数据；它借全部信息，但不是动态折扣。
- **幂先验（power prior）**：贝叶斯动态借用，历史与当前异质时对历史信息打折。
- **倾向评分 + 幂先验**（Wang et al. 2019）：先用 PS 对历史对照池分层，再在每个 PS 层应用幂先验做贝叶斯推断。
- **倾向评分匹配**：从历史对照池选与当前试验基线更相似者，构造历史对照；优点是（Lu 2021）：
  1. 非参数平衡协变量分布，较稳健；
  2. 类似随机化设计，随机化推断可应用于匹配数据，对临床医生/患者易解释；
  3. 匹配过程不涉及结局，较客观。
- Liu et al. (2022) 提出两种基于 PS 匹配的混合 RWE 设计，平衡关键已观测基线协变量，确保历史/同期对照的结局可比，从而对未测量混杂提供保护。

> **注意**：PS 匹配只能平衡**已观测**协变量；「对未测量混杂提供保护」主要来自结局可比性检查（conditional borrowing）或中间结局匹配，不是 PS 本身魔法。

### 12.2.2　第一种混合设计：条件性借用（conditional borrowing）

**动机**（印刷 212）：即使历史数据来自同一申办方、同一入选/排除标准、大多同一批研究者，使用历史数据仍可能引入不可预测的混杂。条件性借用通过「先检查、再借用」来控制未测量混杂。

**设定**：当前试验把研究人群（RP）随机分为治疗组（TA）与同期对照（CC）。

**四步**（图 12.3，印刷 213）：

1. **构造历史对照候选（HC）**：用 PS 方法，按关键基线协变量把历史对照池（HCP）与当前试验数据（RP=TA+CC）匹配。
2. **协变量平衡**：用均值绝对标准化差异（ASD）和/或标准差对数比，评估 HC 候选 vs RP。
3. **结局可比性**：若协变量平衡，按预先设定的**结局接近性准则**检查 HC 候选 vs CC。
4. **合并/不合并**：若两项都通过，合并 HC+CC 为增强对照 CA，正式检验 TA vs CA；否则不借用。

**结局接近性准则**（印刷 213）：

- 连续结局：HC 均值与 CC 均值之差，以均值的标准误为单位；
- 二分类：比例的置信区间；
- 生存：中位生存时间的置信区间。

**完整性要求**：

- 匹配只用基线协变量；
- 结局接近性准则在匹配前由所有利益相关方商定；
- 对大样本同期试验，若 TA/CC 随机化已平衡，也可在 HCP 与 CC 之间匹配；
- 但用整个 RP 做匹配的优点是**可在揭盲前完成**：HC 候选在治疗组揭示、结局分配到 TA/CC 之前就确定。

**模拟性质**（图 12.4，印刷 214）：

- CC 均值 = HCP 均值时，Ⅰ 类错误控制在 α，借用率最大，效能提高；
- CC 均值偏离 HCP 时，Ⅰ 类错误开始上升；膨胀**有界**，幅度取决于结局接近性准则的严格程度；
- 双侧检验在 CC 均值高于或低于 HCP 时都可能膨胀；单侧检验可避免「CC 低于 HCP」侧的膨胀；
- 借用率在 CC=HCP 时最大，随差异增大逐渐降到 0；
- 结论：当前对照分布与历史相同时，条件性借用提高效能而不膨胀 Ⅰ 类错误；它能检测整体分布偏移并自动调整借用概率。

> **重要限制**：图 12.4 的「有界」是在特定模拟设定/准则下的经验性质，不是无条件数学保证；实际设计要预先定义准则、做模拟、控制 Ⅰ 类错误。图 12.4 的曲线是原书模拟，不能直接套到你的数据。

```html
<div class="viz" data-viz id="viz-12-conditional">
  <div class="viz-head">
    <p class="viz-title">图 12.2（本讲）　条件性借用：差异、严格程度与借用概率</p>
    <p class="viz-sub">对应原书图 12.3/12.4（印刷 213–214）的决策逻辑。拖动 CC 与 HCP 的差异 d（以 SE 为单位）、选择准则严格程度，看「借不借」与借用概率。曲线为教学近似，不是原书模拟数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v12-d">CC 与 HCP 差异 d（SE）：<span id="v12-d-val">0.50</span></label>
        <input id="v12-d" type="range" min="0" max="6" step="0.01" value="0.5">
      </div>
      <div class="ctl">
        <label for="v12-margin">结局接近性门槛（SE）：<span id="v12-margin-val">1.00</span></label>
        <input id="v12-margin" type="range" min="0" max="3" step="0.05" value="1">
      </div>
      <div class="ctl">
        <label for="v12-strict">准则严格程度</label>
        <select id="v12-strict">
          <option value="loose">宽松（loose）</option>
          <option value="moderate" selected>中等（moderate）</option>
          <option value="strict">严格（strict）</option>
        </select>
      </div>
    </div>
    <div id="v12-cond" class="chart-scroll"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>严格 0.8 SE（选中为实线）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>中等 1.4 SE</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>宽松 2.2 SE</span>
    </div>
    <div class="viz-readout prose" id="v12-cond-readout"></div>
  </div>
</div>
<script>
(function () {
  var WIDTH = { loose: 2.2, moderate: 1.4, strict: 0.8 };
  function init() {
    var host = document.getElementById("viz-12-conditional");
    var canvas = document.getElementById("v12-cond");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var dIn = document.getElementById("v12-d");
    var mIn = document.getElementById("v12-margin");
    var sIn = document.getElementById("v12-strict");
    var dVal = document.getElementById("v12-d-val");
    var mVal = document.getElementById("v12-margin-val");
    var read = document.getElementById("v12-cond-readout");
    function borrowRate(d, w) { return Math.exp(-Math.pow(d / w, 2)); }
    function draw() {
      var d = +dIn.value, margin = +mIn.value, strict = sIn.value;
      dVal.textContent = d.toFixed(2);
      mVal.textContent = margin.toFixed(2);
      var chart = new C.Chart(canvas, {
        height: 330,
        margin: { top: 20, right: 22, bottom: 52, left: 62 },
        xDomain: [0, 6], yDomain: [0, 1],
        xTickValues: [0, 1, 2, 3, 4, 5, 6],
        yTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); },
        xLabel: "CC 与 HCP 均值差异（SE）→",
        yLabel: "借用概率（教学近似）→"
      }).setScales([], []).axes();
      ["loose", "moderate", "strict"].forEach(function (key) {
        var pts = [];
        for (var x = 0; x <= 6.001; x += 0.1) pts.push([x, borrowRate(x, WIDTH[key])]);
        chart.line(pts, {
          color: key === "loose" ? "var(--series-3)" : key === "moderate" ? "var(--series-2)" : "var(--series-1)",
          width: key === strict ? 2.8 : 1.6,
          dash: key === strict ? "none" : "4 4",
          opacity: key === strict ? 1 : 0.8
        });
      });
      chart.vline(d, { color: "var(--series-3)", dash: "4 4" });
      chart.dots([[d, borrowRate(d, WIDTH[strict])]], { color: "var(--series-3)", r: 5 });
      var rate = borrowRate(d, WIDTH[strict]);
      var borrow = d <= margin;
      read.innerHTML = "<b>d=" + d.toFixed(2) + " SE，门槛=" + margin.toFixed(2) +
        " SE，准则=" + strict + "。</b> " + (borrow ? "<b>可借用</b>：差异在门槛内，HC 候选可并入 CC，CA=HC+CC。" :
        "<b>不借用</b>：差异超出预设门槛，历史数据不并入，保留 CC。") +
        " 教学借用概率≈<b>" + rate.toFixed(3) + "</b>（严格/中等/宽松的宽度分别为 0.8/1.4/2.2 SE）。" +
        " <br><b>Ⅰ 类错误：</b>d=0 时原则上控制在 α；d 增大时开始膨胀，膨胀有界但取决于准则严格程度；双侧检验在两个方向都可能膨胀，单侧检验可避免 CC 低于 HCP 侧。<b>借用概率下降不是「保护 α」的证明</b>；实际设计要用预设准则和模拟验证。曲线为教学近似，不是原书图 12.4 的模拟值。";
    }
    [dIn, mIn].forEach(function (s) { s.addEventListener("input", draw); });
    sIn.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 12.2 读法**：d=0 时三条曲线都在 1（借用概率最大），d 增大时严格准则下降最快。把门槛拖到 0.5，d=0.8 就不借；拖到 1.5，d=1.2 仍可借。注意「借不借」是决策阈值，不是曲线本身；原书用结局接近性准则（均值差/CI），我们的门槛滑杆是教学简化。Ⅰ 类错误的膨胀不是「借得越多越安全」，而是与差异/准则/检验侧向共同相关。

### 12.2.3　第二种混合设计：中间结局辅助借用

**动机**（印刷 214–215）：条件性借用只有在**最终揭盲后**才能判定能否借用；但有些情形需要在主要终点最终分析之前就决定。**中间结局辅助借用**在主要终点尚未可得时控制未测量偏倚。

**做法**：

- 把一个或多个**中间结局**纳入 PS 匹配过程；中间结局可以是：
  - 较早时间点评估的主要终点；
  - 能更早反映治疗效应、与主要终点有中等/高度相关的生物标志物/替代终点。
- 利用与临床获益相关的中间结局的早期变化，通过匹配主动控制未测量混杂。
- 因为中间结局是**治疗后**测量的，匹配只在历史对照池 vs 同期对照之间进行；**治疗组数据不得让执行匹配者接触**。
- 合并两个对照前，检查中间结局匹配后的平衡 + 其他基线协变量；预先设定可接受平衡准则（可与基线相同或更严格）。
- 图 12.5（印刷 215）展示流程：HCP 与 CC 按基线+中间结局匹配 → HC；基线平衡 + 中间结局平衡 → CA=HC+CC；TA vs CA。

**模拟性质**（图 12.6，印刷 216）：

- 基线 ASD 阈值 0.25 用于良好平衡（Stuart 2010）；中间结局 ASD 0.1 用于更严格平衡（Austin 2009; Mamdani et al. 2005; Normand et al. 2001）。
- 只有当中间结局与主要终点**相关性高**时，Ⅰ 类错误才处于合理控制；高相关曲线形状与条件性借用相似。
- 相关性低（如 0.2）时，Ⅰ 类错误可大幅膨胀（图 12.6 显示在 CC 偏离时可达很高）。
- 好的中间结局能提供历史/同期对照相似性的信息，帮助更知情决策。

> **关键**：中间结局辅助借用不是「随便找个早期终点匹配一下」。它要求中间结局与主要终点高相关、测量可靠、匹配后平衡；否则匹配掉了基线差异，却引入治疗后差异，Ⅰ 类错误反而更糟。

```html
<div class="viz" data-viz id="viz-12-intermediate">
  <div class="viz-head">
    <p class="viz-title">图 12.3（本讲）　中间结局相关性与 Ⅰ 类错误（教学近似）</p>
    <p class="viz-sub">对应原书图 12.6（印刷 216）的定性结论：中间结局与主要终点相关性越高，Ⅰ 类错误越接近条件性借用；相关性低则会大幅膨胀。曲线为教学近似，不是原书模拟数据；拖动差异 d、切换相关性看风险。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v12-corr">中间结局相关性</label>
        <select id="v12-corr">
          <option value="0.2">0.2（低）</option>
          <option value="0.5">0.5（中）</option>
          <option value="0.8" selected>0.8（高）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v12-id">CC 与 HCP 差异 d（SE）：<span id="v12-id-val">2.00</span></label>
        <input id="v12-id" type="range" min="0" max="6" step="0.01" value="2">
      </div>
    </div>
    <div id="v12-inter" class="chart-scroll"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>相关性 0.8（高，选中为实线）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>相关性 0.5（中）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>相关性 0.2（低）</span>
    </div>
    <div class="viz-readout prose" id="v12-inter-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-12-intermediate");
    var canvas = document.getElementById("v12-inter");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var corrSel = document.getElementById("v12-corr");
    var dIn = document.getElementById("v12-id");
    var dVal = document.getElementById("v12-id-val");
    var read = document.getElementById("v12-inter-readout");
    var K = { "0.2": 0.50, "0.5": 0.20, "0.8": 0.04 };
    var COL = { "0.2": "var(--series-3)", "0.5": "var(--series-2)", "0.8": "var(--series-1)" };
    function typeI(d, corr) {
      return 0.05 + K[corr] * (1 - Math.exp(-Math.pow(d / 1.8, 2)));
    }
    function draw() {
      var corr = corrSel.value, d = +dIn.value;
      dVal.textContent = d.toFixed(2);
      var chart = new C.Chart(canvas, {
        height: 330,
        margin: { top: 20, right: 22, bottom: 52, left: 62 },
        xDomain: [0, 6], yDomain: [0, 0.7],
        xTickValues: [0, 1, 2, 3, 4, 5, 6],
        yTickValues: [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); },
        xLabel: "CC 与 HCP 均值差异（SE）→",
        yLabel: "Ⅰ 类错误（教学近似）→"
      }).setScales([], []).axes();
      ["0.2", "0.5", "0.8"].forEach(function (c) {
        var pts = [];
        for (var x = 0; x <= 6.001; x += 0.1) pts.push([x, typeI(x, c)]);
        chart.line(pts, {
          color: COL[c],
          width: c === corr ? 2.8 : 1.6,
          dash: c === corr ? "none" : "4 4",
          opacity: c === corr ? 1 : 0.8
        });
      });
      chart.vline(d, { color: "var(--series-3)", dash: "4 4" });
      chart.dots([[d, typeI(d, corr)]], { color: "var(--series-3)", r: 5 });
      var ti = typeI(d, corr);
      read.innerHTML = "<b>相关性=" + corr + "，d=" + d.toFixed(2) + " SE：</b> 教学 Ⅰ 类错误≈<b>" +
        ti.toFixed(3) + "</b>。高相关（0.8）曲线在 d=0 附近接近 0.05，偏离时仅温和上升，形状与条件性借用相似；中相关（0.5）上升更快；低相关（0.2）在 d≈2–3 SE 时可升到 0.3–0.4 以上。" +
        " <br><b>读法：</b>这不是精确的 Ⅰ 类错误计算，而是把原书图 12.6 的定性结论做成可拖动的教学曲线。它说明：<b>中间结局辅助借用的安全性依赖相关性</b>；如果相关性不高，匹配后仍可能把未测量混杂带进来，Ⅰ 类错误失控。真实设计必须用预设的 ASD 准则（本案例基线 0.25、中间结局 0.1）和模拟验证。";
    }
    corrSel.addEventListener("change", draw);
    dIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 12.3 读法**：把相关性切到 0.2，d=2 时曲线已升到约 0.3；切到 0.8，d=2 仍在 0.05–0.08。原书图 12.6 的模拟曲线显示低相关时 Ⅰ 类错误可升到很高（视觉上 0.5 以上）；我们的曲线是教学近似，量级不精确，但结论方向一致：**相关性不高，就不要用中间结局辅助借用**。

### 12.2.4　罕见血液病案例

**背景**（印刷 215–218）：一项罕见血液病的随机研究，设计上可能从 RWD 借用：

- 主要终点 **PFS**，次要 **ORR**；
- 人群有限、招募慢，预计 2:1 随机（试验治疗 vs SOC）；
- 预计 90 例患者；
- 要在 α=0.05 下达到 80% 效能，假设 PFS 指数分布，需 **115 个事件**检测 HR 0.6；
- 研究团队从合适 RWD 来源找到 100 例接受 SOC 的患者（可比入选/排除、既往治疗、疾病类型、终点可得性），希望借 **30 例**历史数据增强对照、提高效能。

> **数字检查**：90 例患者不可能产生 115 个 PFS 事件（PFS 通常每人最多一个事件）。书里没有解释「90 例」是当前试验总数、每组、还是期中入组数；若 90 是总数，115 事件只能来自「当前+历史」的合并分析或另有未说明的样本量。第 12 讲保留原文并标注歧义（问题 #41）。

**条件性借用实施**：

- 用中位 PFS 做结局可比性检查；
- 文献综述确定重要基线协变量，做 PS 匹配；
- 匹配后用 ASD 0.25 检查所有变量平衡；
- 为历史对照的中位 PFS 构造 **68% CI**；
- 若同期对照中位 PFS 落在 68% CI 内，则借用可行。

**中间结局辅助借用实施**：

- 用 **ORR** 作为中间结局（与 PFS 高相关，常用于肿瘤加速批准）；
- 基线 ASD 0.25；ORR 的 ASD 0.1；
- 图 12.7 展示当前研究 90 例 vs 历史对照池 100 例的 KM 曲线；图 12.8 展示借用后的 KM 曲线。

**结果**（印刷 217–218）：

| 设计 | HR | p 值 | 备注 |
|---|---:|---:|---|
| 不借用（当前研究） | 0.655 | 0.065 | 效能不足，未达显著 |
| 条件性借用 | 0.629 | 0.0148 | 中位 PFS 满足可比性；匹配 HC 通过协变量平衡；CA=HC+CC |
| 中间结局辅助借用 | 0.6141 | 0.0104 | 基线 ASD 0.25、ORR ASD <0.1；PFS 可比性也通过（算法不要求） |

> **读法**：借用 30 例历史对照后，HR 从 0.655 降到 0.629/0.6141，p 从 0.065 降到 0.0148/0.0104。**这不是「治疗效果变强了」**；是增强对照增加了信息/事件，使同一效应更容易达到显著。借用是否合法，取决于可比性、Ⅰ 类错误、数据质量和监管接受，不取决于 p 值变小。案例是「underpowered study + 相似 RWD 子集」的示范，不是「借用总能成功」的证明。

> **68% CI 的问题**：书里用 68% CI（约 ±1 SE）判断中位 PFS 可比性，这不是常规的 95% CI；它更宽松，可能更容易通过可比性检查。为什么选 68%、是否预先指定、与 Ⅰ 类错误如何联动，书中没有解释。第 12 讲标注为非标准选择（问题 #42）。

## 12.3　小结

书里的总结（印刷 218）：

- 平台 RWE 与混合 RWE 都超越「单臂 vs 一个合成对照」的传统 RWE 设计；
- 方法学在药物开发/评价中相对易实施，但应用面临技术与操作挑战；
- **数据质量**要求更高：多臂、试验+RWD 混合，需要系统化收集/清洗平台，保证所有组数据质量一致；
- **盲法**：混合对照试验要求当前试验随机化，匹配过程必须制定全面盲法方案，保护研究完整性；
- **跨职能协作**：RWD 平台、临床运营、统计师、数据科学家、临床医生、监管机构；可靠的方案与 SAP。

> **一句话**：RWE 设计的「先进」不在于模型多复杂，而在于**把可比性、盲法、数据质量、Ⅰ 类错误、监管沟通**同时前置。少一项，借用就可能变成偏倚放大器。

## 章节回顾

| 问题 | 平台 RWE | 条件性借用 | 中间结局辅助借用 |
|---|---|---|---|
| 目的 | 一个治疗 vs 多个对照 | 历史对照增强 CC | 在主要终点前决定借用 |
| 数据 | 单臂试验 + 多 RWD 对照 | HCP + 随机试验 CC | HCP + CC，中间结局匹配 |
| 关键方法 | PS 匹配/分层/IPTW；多对照 | PS 基线匹配 + 结局可比性 | PS 基线+中间结局匹配；ASD 更严 |
| 何时决定 | 分析时 | 揭盲后（或揭盲前构造 HC） | 主要终点最终分析前 |
| 主要风险 | 异质性、多重性、索引日期 | 未测量混杂、Ⅰ 类错误膨胀 | 中间结局相关性不足、治疗后匹配偏倚 |
| 案例 | DLBCL RE-MIND2 | 罕见血液病 HR 0.629 | 罕见血液病 HR 0.6141 |

## 项目复核清单

1. **RWD 来源是否适合？** 数据质量、覆盖、索引日期、治疗线数、终点定义、缺失；是否满足 ECT 适用性。
2. **人群是否对齐？** 入选/排除、基线、治疗给药、索引日期、结局测量；不同数据源是否有系统性差异。
3. **PS 模型是否预设？** 协变量选择（临床相关、预后）、模型形式、匹配/分层/IPTW、平衡阈值（ASD 0.1/0.2/0.25）。
4. **匹配是否只用基线？** 是否在揭盲前完成？治疗组数据是否对匹配者遮蔽？中间结局是否只在对照间匹配？
5. **结局可比性准则是否预设？** 连续/二分类/生存对应的均值差、比例 CI、中位生存 CI；68% CI 是否合理？
6. **Ⅰ 类错误是否模拟？** CC 偏离 HCP 时膨胀；准则严格程度；单侧/双侧；多重对照。
7. **借用率/效能是否符合预期？** 借用太多 → 偏倚；借用太少 → 无增益；预设最小/最大借用。
8. **中间结局是否高相关？** 相关性量化、测量误差、治疗后偏倚；ASD 是否更严（如 0.1）。
9. **多重性是否控制？** 平台多对照；亚组/终点；α 分配。
10. **数据质量/盲法是否落实？** 系统化收集/清洗、源数据核查、盲法方案、审计轨迹。
11. **监管沟通是否足够？** ECT/RWE 指南、批准前沟通、确证性证据、标签/上市后要求。
12. **失败/撤回策略？** 借用后仍不显著、确证性失败、监管不接受时的退出。

## 练习

<div class="exercise">
<div class="ex-num">练习 12.1　RCT 的局限与 ECT 类型</div>
<p>RCT 为什么是金标准？它在哪些场景下受限？外部对照试验（ECT）的四种类型是什么？</p>
<details><summary>展开答案</summary>
<div>
<p>RCT 通过随机化降低未测量混杂，是评价因果效应的金标准。局限：大样本耗时/昂贵；罕见且危及生命疾病中随机化（尤其安慰剂）可能不伦理；多候选药无法逐一比较。ECT 类型：历史对照、自然史对照、外部同期对照、合成对照。ECT 适用性要看科学/监管情境、数据质量与可获得性、潜在偏倚。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.2　倾向评分与平台 RWE 流程</div>
<p>写出倾向评分的 logistic 模型。平台 RWE 的六步流程是什么？为什么多个合成对照需要多重性调整？</p>
<details><summary>展开答案</summary>
<div>
<p>e(X_i)=Pr(Z_i=1|X_i)=1/(1+e^{-X_iβ})，以治疗分配 Z_i 为因变量、基线 X_i 为自变量。六步：①拟合 PS；②对治疗组与所选对照做匹配/分层/IPTW；③用 PS 分布/ASD 查平衡；④估计治疗效应；⑤对所有对照重复；⑥按需多重性调整。多个对照 = 多个比较，不调整会膨胀总体 Ⅰ 类错误。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.3　DLBCL 匹配流程</div>
<p>DLBCL 案例中 3454、961、282、235、81→76、76/75/74 各是什么？为什么三个对照的「入组」都写 3454？</p>
<details><summary>展开答案</summary>
<div>
<p>3454 是 RE-MIND2 入组池；961/282/235 是全身治疗/BR/R-GemOx 三个合成对照队列符合匹配的人数；TL 治疗组 81 例经相同标准降到 76 例；最近邻 PS 匹配后分别得到 76、75、74 对。三个对照都从同一 3454 入组池按各自标准筛选，所以「入组」重复写 3454，不是三个独立 3454 例。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.4　DLBCL 结果与文本错误</div>
<p>写出 TL vs 全身治疗/BR/R-GemOx 的 OS HR、95% CI、p 值。ORR 差异与 CR 差异分别是多少？原书文本哪里把 CR 写成了 ORR？</p>
<details><summary>展开答案</summary>
<div>
<p>全身治疗 HR 0.553（0.358–0.855），p=0.0068；BR HR 0.418（0.272–0.644），p&lt;0.0001；R-GemOx HR 0.467（0.305–0.714），p=0.0003。ORR 差异 18.42%/12.00%/22.91%；CR 差异 17.11%/10.67%/16.22%。印刷 210 的英文段落第二次写「ORR difference」但数值是 CR 差异，表 12.2 可核对；这是文本错误（#39）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.5　条件性借用的四步</div>
<p>条件性借用有哪四步？为什么匹配只用基线协变量？为什么用整个 RP 做匹配可以在揭盲前完成？</p>
<details><summary>展开答案</summary>
<div>
<p>①用 PS 按基线把 HCP 与当前试验数据/RP 匹配，构造 HC 候选；②用 ASD/标准差对数比检查 HC vs RP 协变量平衡；③若平衡，按预设结局接近性准则检查 HC vs CC；④两项通过则 CA=HC+CC，检验 TA vs CA；否则不借。匹配只用基线是为了避免用结局/治疗后信息匹配，保护研究完整性。用 RP 做匹配时，HC 候选可在治疗分配揭盲前确定，避免根据治疗组/结局选择历史对照。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.6　条件性借用的 type I / 借用率</div>
<p>CC 均值等于 HCP 均值时，type I、借用率、效能如何？CC 偏离时呢？双侧/单侧检验有何差异？</p>
<details><summary>展开答案</summary>
<div>
<p>CC=HCP 时，type I 控制在 α，借用率最大，效能提高（等价分布下借历史信息）。CC 偏离时，type I 开始上升，膨胀有界、幅度取决于结局接近性准则严格程度；借用率从最大逐渐降到 0。双侧检验在 CC 高于或低于 HCP 时都可能膨胀；单侧检验可避免 CC 低于 HCP 侧的膨胀。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.7　中间结局辅助借用</div>
<p>为什么中间结局辅助借用只能在对照之间匹配？为什么治疗组数据要对匹配者遮蔽？ASD 0.1 与 0.25 分别用在哪里？</p>
<details><summary>展开答案</summary>
<div>
<p>中间结局是治疗后测量的；若用治疗组数据参与匹配，会把治疗效应匹配掉/泄露，破坏随机化与完整性。因此只在 HCP 与 CC 之间匹配，治疗组数据不暴露给执行匹配者。案例中基线协变量 ASD 0.25 为良好平衡，中间结局（ORR）ASD 0.1 为更严格平衡；中间结局匹配后平衡要求更严，以降低治疗后差异。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.8　相关性与 Ⅰ 类错误</div>
<p>为什么中间结局与主要终点相关性低时，Ⅰ 类错误会膨胀？高相关时曲线为什么接近条件性借用？</p>
<details><summary>展开答案</summary>
<div>
<p>中间结局匹配本意是用与主要终点高相关的早期信息控制未测量混杂；相关性低时，匹配掉的只是与主要终点无关的噪声/部分差异，未测量混杂仍在，且匹配后选择可能引入偏差，导致 CC 偏离时 Ⅰ 类错误大幅膨胀。高相关时，中间结局能较好反映主要终点风险，匹配后两类对照更可比，曲线形状接近条件性借用。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.9　罕见血液病案例</div>
<p>案例的 90 例、2:1、115 事件、100 例 HCP、借 30 例各是什么？三种设计的 HR/p 值？90 例与 115 事件有什么问题？</p>
<details><summary>展开答案</summary>
<div>
<p>研究预计 90 例、2:1 随机（试验治疗 vs SOC）；α=0.05、80% 效能、指数 PFS、HR 0.6 需 115 事件；RWD 中找到 100 例 SOC，希望借 30 例增强对照。结果：不借用 HR 0.655（p=0.065）；条件性借用 HR 0.629（p=0.0148）；中间结局辅助借用 HR 0.6141（p=0.0104）。90 例患者不可能产生 115 个 PFS 事件（每人通常最多一个事件）；书未解释 90 是总数/每组/期中数，115 可能含历史对照或另有样本量；这是歧义/不一致（#41）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.10　设计复核</div>
<p>团队想用条件性借用，你会要求哪些预设材料？至少六项，并说明失控后果。</p>
<details><summary>展开答案</summary>
<div>
<p>①RWD 来源/质量/索引日期/终点定义（失控 → 不可比）；②PS 协变量与模型（失控 → 残余混杂）；③匹配/平衡阈值与揭盲前流程（失控 → 选择偏倚）；④结局接近性准则（均值差/CI/68% CI 理由；失控 → 借用偏倚）；⑤Ⅰ 类错误/借用率/效能模拟（失控 → α 膨胀或效能不足）；⑥多重性/多对照方案（失控 → 总体 α 失控）；⑦中间结局相关性/ASD（若用第二种设计；失控 → Ⅰ 类错误膨胀）；⑧盲法/数据质量/监管沟通/失败退出（失控 → 研究完整性/接受度）。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| real-world data (RWD) | 真实世界数据 | EHR、理赔、登记库等常规数据 |
| real-world evidence (RWE) | 真实世界证据 | 由 RWD 分析得到的证据 |
| randomized controlled trial (RCT) | 随机对照试验 | 随机化降低混杂的金标准 |
| externally controlled trial (ECT) | 外部对照试验 | 用外部数据作对照 |
| historical control | 历史对照 | 既往试验/数据作对照 |
| natural history control | 自然史对照 | 疾病自然史数据作对照 |
| external concurrent control | 外部同期对照 | 当前时期外部数据作对照 |
| synthetic control | 合成对照 | 由多数据源/模型构造对照 |
| platform RWE design | 平台 RWE 设计 | 一个治疗 vs 多个合成对照 |
| hybrid RWE design | 混合 RWE 设计 | 随机试验 + 历史/RWD 对照 |
| propensity score | 倾向评分 | 给定协变量接受治疗的概率 |
| propensity score matching | 倾向评分匹配 | 按 PS 找相似受试者 |
| stratification | 分层 | 按 PS 分层比较 |
| inverse probability of treatment weighting (IPTW) | 治疗逆概率加权 | 用 1/PS 加权 |
| absolute standardized difference (ASD) | 绝对标准化差异 | 协变量平衡指标 |
| index date | 索引日期 | 生存终点起算时点 |
| confounding | 混杂 | 同时影响治疗与结局 |
| unmeasured confounding | 未测量混杂 | 未观测/未建模的混杂 |
| historical control pool (HCP) | 历史对照池 | 可用于借用的历史数据 |
| conditional borrowing | 条件性借用 | 先检查可比性再合并 |
| augmented control arm (CA) | 增强对照组 | HC+CC |
| concurrent control (CC) | 同期对照 | 当前随机试验对照 |
| treatment arm (TA) | 治疗组 | 当前试验治疗组 |
| randomized population (RP) | 随机化人群 | TA+CC |
| intermediate outcome | 中间结局 | 治疗后较早测量、与主要终点相关 |
| intermediate outcome-assisted borrowing | 中间结局辅助借用 | 用中间结局匹配后借用 |
| outcome comparability | 结局可比性 | 历史/同期对照结局接近程度 |
| closeness criterion | 接近性准则 | 预设的结局可比阈值 |
| borrowing rate | 借用率 | 实际借用历史数据的概率 |
| type I error | Ⅰ 类错误 | 原假设为真时错误拒绝 |
| power | 检验效能 | 正确拒绝错误原假设的概率 |
| test-then-pool | 先检验后合并 | 不拒绝相等才合并 |
| power prior | 幂先验 | 对历史信息动态折扣的贝叶斯先验 |
| Kaplan-Meier curve | KM 曲线 | 生存概率随时间曲线 |
| hazard ratio (HR) | 风险比 | 生存分析效应量 |
| confidence interval (CI) | 置信区间 | 参数估计的不确定性范围 |
| 68% CI | 68% 置信区间 | 约 ±1 SE；本案例用于中位 PFS 可比性 |
| event | 事件 | 生存分析的进展/死亡等 |
| multiple comparison | 多重比较 | 多个对照/终点/亚组 |
| data quality | 数据质量 | 完整性、准确性、一致性 |
| blinding | 盲法 | 防止匹配/分析受治疗分配影响 |
| source data verification | 源数据核查 | 核对数据与源文件 |
| external validity | 外部有效性 | 结果能否外推到目标人群 |

## 易错点

1. **把 RWE 当「免费的大样本 RCT」**。RWD 没有随机化，PS 只平衡已观测协变量。
2. **匹配时用了结局/治疗后变量**。会匹配掉治疗效应或引入偏倚；条件性借用只用基线，中间结局只在对照间匹配。
3. **以为结局可比性检查能证明无未测量混杂**。它只能排除部分差异，不是数学证明。
4. **多个合成对照不做多重性调整**。平台 RWE 的「多对照」= 多个比较，总体 α 会膨胀。
5. **忽略索引日期/终点定义/治疗线数对齐**。不同 RWD 来源的「起点」不同，HR 不可比。
6. **把借用后 p 值变小当疗效变强**。借用增加信息/事件，不改变生物学效应；合法性取决于可比性与 Ⅰ 类错误。
7. **忽略条件性借用的 Ⅰ 类错误膨胀**。CC 偏离 HCP 时会膨胀，准则越松越严重；双侧/单侧不同。
8. **把借用率曲线当 α 保证**。借用率下降不等于 Ⅰ 类错误受控；要模拟/预设准则。
9. **中间结局相关性低仍强行借用**。低相关时 Ⅰ 类错误可大幅膨胀。
10. **中间结局匹配不遮蔽治疗组数据**。会泄露治疗效应/破坏完整性。
11. **ASD 阈值随意选**。0.1/0.2/0.25 要有预设理由；中间结局应更严。
12. **忽略 90 例 vs 115 事件**。事件数不能超过风险人群；引用案例时要检查可行性/口径。
13. **把 68% CI 当 95% CI**。68% 更宽松，容易通过可比性；非标准选择要有理由。
14. **忽略数据质量/盲法**。多源数据清洗、源数据核查、盲法方案缺一不可。
15. **忽略监管时效性**。2018–2022 指南可能已更新；申报前查最新官方文件。
16. **把平台 RWE「quasi-random」当真正随机化**。图 12.1 的分组环节需看原文定义；RWE 平台通常不是随机对照。
17. **忽略外部有效性**。历史/RWD 人群可能与你目标人群不同；匹配不能修复不可比。

## 原书问题记录

1. **DLBCL 结果段落把 CR 差异写成 ORR 差异**（印刷 210）：英文先列 ORR 差异 18.42%/12.00%/22.91%，紧接着又写「ORR difference」17.11%/10.67%/16.22%；表 12.2 显示后者是 CR 差异。第 12 讲按表 12.2 修正（#39）。
2. **正文「Figure 1」与图号不一致**（印刷 206）：12.1 节说「as shown in Figure 1」，实际图是 Figure 12.1；属交叉引用小错误，第 12 讲按图 12.1（#40）。
3. **罕见血液病案例 90 例 vs 115 事件**（印刷 215–217）：预计 90 例、2:1 随机，却需 115 个 PFS 事件；PFS 通常每人最多一个事件，90 例不可能产生 115 事件。书未解释 90 是总数/每组/期中数，115 是否含历史对照/另有样本量；第 12 讲保留并标注（#41）。
4. **68% CI 用于中位 PFS 可比性**（印刷 216–217）：书用 68% CI（约 ±1 SE）判断历史/同期对照中位 PFS 接近性；不是常规 95% CI，书中未给选择理由/预设依据。第 12 讲标为非标准选择（#42）。
5. **中间结局相关性只有定性描述**（印刷 216–218）：案例称 ORR 与 PFS「高度相关」，但未给相关系数/验证数据；图 12.6 的模拟说明相关性低会膨胀 Ⅰ 类错误。第 12 讲把「高相关」当假设并标注（#43）。
6. **监管日期与指南有时效性**（印刷 205–206、218）：2018 框架、2021 草案、2022 数据标准/ECT 草案都是书写作时点信息；今天可能更新。第 12 讲统一标为「书中时间线」，采用前查最新官方文件（#44）。
7. **图 12.1 的「Quasi-random」未在正文定义**（印刷 206）：平台 RWE 图中有 Quasi-random 环节，但正文没有解释其含义/是否真正随机；读者可能误以为平台 RWE 是随机对照。第 12 讲按「平台/合成对照」描述，不把它当随机化证据（#45）。
8. **DLBCL 结果段落把 TL 写成 PL**（印刷 210）：英文写「while in the PL cohort the median OS was 34.1, 31.6, and 31.6 months」；PL 应为 **TL**。第 12 讲按 TL 记录，并保留 TL 三个匹配子集各自的 34.1/31.6/31.6 个月（#46）。

## 复习清单

- [ ] 能说出 RCT 的局限与 ECT 四类型
- [ ] 能写出 PS 的 logistic 模型
- [ ] 能复述平台 RWE 六步流程
- [ ] 能复述 DLBCL 的 3454/961/282/235、81→76、76/75/74
- [ ] 能说出 DLBCL 的 OS HR/CI/p 与 ORR/CR 差异
- [ ] 能指出「ORR difference」重复的文本错误
- [ ] 能说出条件性借用四步
- [ ] 能解释为什么只用基线匹配、为什么揭盲前完成
- [ ] 能解释 type I/借用率/效能随 CC 偏离的变化
- [ ] 能说出中间结局辅助借用的匹配对象/ASD
- [ ] 能解释相关性低时 Ⅰ 类错误膨胀
- [ ] 能复述罕见血液病案例的 90/2:1/115/100/30
- [ ] 能复述三种设计 HR/p 值
- [ ] 能说出 90 vs 115 的问题
- [ ] 能说出 68% CI 的非标准性
- [ ] 能列出至少八项复核问题

## 下一讲

第 13 章 **统计安全性监测案例研究**（印刷 221–236，PDF 232–247；译本 `chapter21.html`）。第 12 章讨论「外部信息能不能借」；第 13 章转向试验进行中的**安全性信号监测**：不良事件的汇总、贝叶斯/频率学派监测、因果与信号判断、案例。两章共同点是「先定义风险与可比性，再决定行动」。

> **读法建议**：先读引言与 ECT 类型，明确 RWE 不是 RCT 替代；再读 12.1 的 PS 流程与 DLBCL 案例，练「人群/索引日期/终点/协变量」对齐；最后读 12.2 的条件性借用与中间结局辅助借用，把「匹配只用什么、何时决定、type I 怎么变」三问套到每个设计。**这一章最重要的不是记住某个 HR，而是养成「先可比、再借用；先预设、再分析；先控制错误率、再谈 p 值」的判断顺序。**
