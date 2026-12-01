# 第 5 章　非盲样本量重新估计：一项案例研究

> 这一讲的主角不是「样本量怎么算」，而是「看了非盲期中数据后改样本量，为什么还能守住检验有效性」。案例是一项已完成的 Ⅲ 期试验：最大 348 例、两个剂量对对照、连续型主要终点、4 周双盲期；期中按条件检验效能（conditional power, CP）决定停止、维持 234 例、加到 291 例或 348 例。最终高剂量单侧 p=0.041，未达到 0.025；而不顾自适应的总体 p 是 0.027。两个数都没有「错」，差别来自**两阶段权重**与**阶段间异质性**——这正是本讲最值得带走的一课。
>
> 作者：Silke Jörgens、Vladimir Dragalin（印刷 56–67）。

## 学习目标

学完这一讲，你应该能：

1. 说出非盲 SSR 与盲态 SSR 的区别，以及为什么非盲需要 alpha 控制；
2. 写出条件检验效能的定义与标准正态近似公式；
3. 说出本案例的三组样本量（234、291、348）与 86/78 例每组的来源；
4. 复述表 5.1 的 SSR 决策规则，并解释为什么它不是单调的；
5. 说出反正态 p 值组合检验的权重如何设定、为什么权重必须预先设定；
6. 解释「表中的权重 0.5/0.41/0.34」为什么在组合公式里要开平方（信息分数）；
7. 说出 Wang (2010) 的比例增加条件与强 FWER 控制逻辑；
8. 说出本案例的多重性结构：高剂量 0.025、低剂量 0.02125、改良固定序列；
9. 说出期中结果：高剂量 CP 约 0.59%、低剂量 19%，IDMC 建议 234 例；
10. 解释为什么最终仍随机化了 346 例，以及超额入组的伦理与操作代价；
11. 解释高剂量 p=0.041 与总体 p=0.027 的差异，为什么不说明自适应设计有缺陷；
12. 说出权重选择对高剂量 p 值的影响，以及 291 例为什么是折中；
13. 说出反正态方法允许样本量下调，而盲态 SSR 通常只允许上调；
14. 说出离散化重算、连续重算、反推效应与成组序贯比较的取舍；
15. 说出表 5.1 的对称无效规则与层级检验之间的矛盾；
16. 说出四种条件检验效能取法（计划效应、期中估计、先验+期中、贝叶斯预测效能）的优缺点；
17. 说出操作层面「数据截止到 IWRS 更新」的时间对齐为什么关键。

## 先修检查

| 概念 | 一句话回顾 | 本讲用在哪里 |
|---|---|---|
| 单侧 alpha | 确证性试验常用单侧 0.025；本案例低剂量用 0.02125 | 最终检验与 CP |
| Power / 样本量 | 固定效应与方差下达到目标功效所需人数 | 86/arm、78/arm |
| 条件检验效能 | 给定期中结果、假定期中效应为真的最终功效 | SSR 的核心 |
| 信息分数 | $t=I_1/I_2$，期中信息占最终信息的比例 | 权重与 CP |
| 反正态组合 | 把各阶段 p 值转成 Z 后加权合并 | 两阶段最终检验 |
| 多重性 | 两个剂量+关键次要终点的确证性检验链 | 0.025/0.02125 |
| FWER | 族错误率，至少一个假阳性 | 强控制 |
| MMRM | 混合效应重复测量模型 | 主要终点分析 |
| IDMC | 独立数据监查委员会 | 期中建议 |
| IWRS | 交互式网络应答系统 | 样本量上限变更 |
| 盲态/非盲 SSR | 是否使用非盲治疗效应估计 | 方法与 alpha 控制 |

## 5.1　研究设计：4 周双盲期与连续型终点

这是一项随机、双盲、阳性对照、多中心 Ⅲ 期研究，预设最大样本量 348 名成年男女受试者；主要目的是评价**两个试验剂量**相对对照的疗效，主要终点是从第 1 天随机化前到 4 周双盲治疗期结束时某一连续型结局的变化（印刷 57）。

研究分三部分（印刷 57）：

1. 4 周筛选期；
2. 4 周双盲治疗期；
3. 最长 24 周随访，或转入长期延展研究（LTE）。

本讲只考虑 4 周双盲治疗期；随访期不进入主要终点。

### 5.1.1　MMRM 模型

主要终点用混合效应重复测量模型（MMRM）分析（印刷 57）：

- 基线调整；
- 患者水平随机截距；
- 固定效应：治疗分配、地区、合并用药类型、研究日；
- 研究日 × 治疗分配交互；
- 第 2、8、15、22、28 天的基线后变化作为重复测量。

MMRM 的要点不是公式本身，而是它决定了「信息」以什么形式进入期中与最终分析：每个患者的多次测量共同估计治疗效应，SE 不是简单的两组均值差。

## 5.2　多重性：高剂量先走，低剂量拿 0.02125

多重性来自两处（印刷 58）：

1. 两个试验剂量相对对照的检验；
2. 纳入确证性检验通道的关键次要终点。

两个剂量之间采用**改良固定序列**：

- 高剂量先以完整单侧 $\alpha=0.025$ 检验；
- 若高剂量阳性，低剂量主要终点分配单侧 $\alpha=0.02125$；
- 若高剂量不阳性，低剂量的检验不再具有确证性含义。

0.02125 与 0.025 的差额（0.00375）通常理解为留给关键次要终点的确证性检验链；书中没有展开这条链的细节，但读者要记住：**低剂量不是完整 0.025**。这直接影响最终解释：高剂量 p=0.041 失败后，低剂量 p=0.016 再小也不能拿来做确证性结论（印刷 62）。

## 5.3　样本量：86 → 116 → 348，以及乐观的 78 → 234

### 5.3.1　主假设

根据 Ⅱ 期结果，每组 86 例可在单侧 $\alpha=0.0125$ 下提供 90% 功效（印刷 58）。按 25% 脱落率调整：

$$
86/(1-0.25)=114.67\ \text{例/组}.
$$

方案取 **116 例/组**，三组共 **348 例**。116 比 114.67 多一点点，留出的脱落余量约 25.9%；书中没有解释为什么取 116 而不是 115，读者只需按方案数复算。

### 5.3.2　乐观情景

基于其他既往研究，若真实效应更大，只需 **78 例/组**，三组共 **234 例**（印刷 58）。这是 SSR 的「最小」目标样本量，也是期中时点的基准。

### 5.3.3　为什么需要 SSR

预期效应与方差建立在诸多假定上，可能与真实情况不同。方案因此设置一次期中分析，目的有两个（印刷 58）：

- 因**无效性**停止；
- **重新估计**样本量。

**因有效性提前停止不是选项**。这意味着期中不会因为「效果太好」而提前结束；只会在「效果太差」或「样本量需要调整」时行动。

### 5.3.4　模拟

作者强调，这类设计必须做模拟（印刷 58）：

- 证明 I 类错误仍受控制；
- 评估运行特性是否可接受；
- 在无治疗效应时，无效停止概率应高；
- 在真实效应有价值时，无效停止概率应低；
- 无效停止选项会影响总体功效；
- 通过模拟选择期中时点：既要信息足够，又不能招募太靠前以致无法改样本量。

## 5.4　SSR 设计：目标 78/组，期中在 120 例后

### 5.4.1　期中时点

SSR 程序的目标样本量为每组 78 例（234 例总计）。期中安排在**该目标样本量 50% 的受试者获得完整主要终点信息时**，即首批 **120 例**（40/组）随机化后 4 周（印刷 58）。实际执行时是随机化 **121 例**后 4 周（印刷 60）。120 与 121 的差异来自执行时点，不影响设计逻辑。

### 5.4.2　两阶段设计

采用**反正态 p 值组合**的自适应两阶段设计，两阶段权重预先设定为相等（Lehmacher & Wassmer 1999）（印刷 58）。期中 SSR 基于**非盲**治疗效应估计，效应按基线到第 28 天的变化衡量。

条件检验效能的定义（印刷 56）：

> 在期中结果条件下，假定观察到的期中治疗效应就是试验余下阶段的真实效应，最终分析达到显著的概率。

### 5.4.3　离散化重算

SSR 不是连续地算一个数，而是离散成几个允许值（印刷 58–59）：

- 234：乐观效应所需；
- 348：最小预期效应所需；
- 291：中间样本量。

表 5.1 给出完整决策规则。行是「情形」，列是低剂量比较（CP2）与高剂量比较（CP1）的条件检验效能，最后一列是重新估计的总样本量。

| 情形 | CP2：低剂量 vs 对照 | CP1：高剂量 vs 对照 | 重新估计总样本量 |
|---|---|---|---|
| 1 | CP2 < 10 | CP1 < 10 | 停止研究 |
| 2a | 10 ≤ CP2 ≤ 30 | CP1 < 10 | 234 |
| 2b | CP2 < 10 | 10 ≤ CP1 ≤ 30 | 234 |
| 2c | 10 ≤ CP2 ≤ 30 | 10 ≤ CP1 ≤ 30 | 234 |
| 3a | 30 < CP2 < 50 | CP1 ≤ 30 | 348 |
| 3b | CP2 ≤ 30 | 30 < CP1 < 50 | 348 |
| 3c | 30 < CP2 < 50 | 30 < CP1 < 50 | 348 |
| 4a | 50 ≤ CP2 < 80 | CP1 ≤ 30 | 291 |
| 4b | CP2 ≤ 30 | 50 ≤ CP1 < 80 | 291 |
| 4c | 50 ≤ CP2 < 80 | 50 ≤ CP1 < 80 | 291 |
| 5a | CP2 ≥ 80 | CP1 ≤ 30 | 234 |
| 5b | CP2 ≤ 30 | CP1 ≥ 80 | 234 |
| 5c | CP2 ≥ 80 | CP1 ≥ 80 | 234 |
| 6a | CP2 ≥ 50 | 30 < CP1 < 50 | 348 |
| 6b | 30 < CP2 < 50 | CP1 ≥ 50 | 348 |
| 7a | CP2 ≥ 80 | 50 ≤ CP1 < 80 | 291 |
| 7b | 50 ≤ CP2 < 80 | CP1 ≥ 80 | 291 |

一般逻辑（印刷 59）：

- 两个剂量 CP 都很低，或至少一个很高 → 推荐较小 234（预期无效或预期成功）；
- CP 居中 → 取 291 或 348。

**注意表的非单调性**：高剂量 CP 很低、低剂量 CP 40% 时，表给 348（情形 3a），而不是「一个低一个中 → 加一点」；高剂量 CP 90%、低剂量 CP 40% 时也给 348（情形 6a/6b）。这是因为决策表按两个比较的联合模式设计，不是一条简单阈值线。读表时按行匹配，不要凭直觉插值。

### 5.4.4　统计有效性

Wang (2010) 证明：若**各治疗组按相同比例增加样本量**，最终分析所用组合检验统计量的常规（无条件）分布，与未作自适应调整的固定设计相同；主要与次要终点都成立（印刷 59）。因此，本研究的串联门控程序所依赖的分布假定得到满足，总体 I 类错误率的强控制不受影响。

**关键条件**：按相同比例增加。若只给某个剂量加人、其他组不动，组合检验的分布假定就不再成立；这属于设计执行偏差，不是方法本身的问题。

## 5.5　操作层面：不让任何人知道样本量改了

作者按 FDA (2019) 适应性设计指南建立操作流程（印刷 59–60）：

1. 方案中**只写最大样本量 348**，不写「可能降到 234 或 291」；
2. 制定严格的**期中统计分析计划（SAP）** 与 **IDMC 章程**，写明 SSR 算法与执行方式；
3. 聘请**独立外部统计师**执行期中分析，按期中 SAP 向 IDMC 提建议；
4. 任何样本量变更由外部统计师直接通报 **IWRS 供应商**，确保入组人数正确；
5. 申办方研究团队与试验机构人员**不知道**具体调整；
6. 期中数据截止到 IDMC 建议之间**不暂停招募**，以免研究者从「暂停」推测期中时点；
7. 在达到调整后样本量之前，不向申办方与机构通报新样本量；
8. 伦理上允许筛选期或已预约筛选的患者继续参加（若满足全部入组条件）。

### 5.5.1　超额入组（overrun）

不暂停招募有代价（印刷 60）：

- 期中数据截止时 121 例；
- 到 IDMC 建议通报 IWRS 期间，又随机化约 **60 例**；
- 最终随机化 **346 例**，尽管 IDMC 建议上限是 **234 例**；
- 346 比 234 多 **112 例**（约 +48%）。

如果期中是因为无效性而停止，这 60 例左右的超额入组会非常可观。作者把这一点明确列为操作性风险：**盲态保护与超额入组是一对权衡**，方案阶段就要想清楚。

### 5.5.2　最终计数的一个小矛盾

表 5.3 的分组计数是 114 + 115 + 113 = **342 例**，正文却说最终随机化 **346 例**，相差 4 例（印刷 60–62）。书中没有解释这 4 例的去向（可能是随机化后未进入表 5.3 的分析集）。本讲保留两个数，不擅自补齐；引用时写「346  randomized；表 5.3 分组合计 342」。

## 5.6　期中结果：高剂量几乎无分离，低剂量 CP 19%

表 5.2 是期中结果（印刷 60）：

| 指标 | 低剂量 | 高剂量 | 对照 |
|---|---|---|---|
| 入组受试者数 | 42 | 37 | 42 |
| 有第 28 天数据 | 39 | 31 | 37 |
| 均值（SD） | −20.7 (15.86) | −18.6 (12.58) | −16.6 (15.46) |
| 单侧 p 值 | 0.115 | 0.436 | — |
| LS 均值之差（SE） | −3.7 (3.07) | −0.52 (3.23) | — |
| 差值 95% CI | (−9.77; 2.37) | (−6.93; 5.88) | — |
| 条件检验效能 | 0.1900 | 0.0059 | — |

读法：

- 高剂量与对照几乎重合：LS 差 0.52 分，SE 3.23，单侧 p=0.436；CP 只有 **0.0059**（比例，约 **0.59%**）。
- 低剂量略好：LS 差 −3.7，SE 3.07，单侧 p=0.115；CP=**0.19**（19%）。
- 两个 CP 都低于 30%，且高剂量低于 10% → 表 5.1 的情形 **2a**（低剂量 10–30、高剂量 <10）→ **234 例**。
- IDMC 据此建议继续，最终样本量上限 234 例（印刷 60）。

### 5.6.1　CP 的百分号问题

表 5.2 的条件检验效能行写 **0.1900** 与 **0.0059**，是比例；正文说「高剂量组……仅 0.0059%」（印刷 60）。若按字面把 0.0059 当百分数，就是 0.000059，与表中的 0.0059（0.59%）相差 100 倍。本讲按**表中比例**读，即高剂量 CP≈0.59%、低剂量 CP=19%；并在问题记录中注明正文的百分号写法与表格不一致。

### 5.6.2　CP 公式与复算边界

标准两阶段正态近似下，若期中 Z 为 $z_1$、期中信息分数为 $t$、最终单侧显著性水平为 $\alpha$，且假定期中效应为真：

$$
\mathrm{CP}=1-\Phi\!\left(\frac{z_\alpha-z_1/\sqrt{t}}{\sqrt{1-t}}\right).
$$

用本案例的 $z_1=0.52/3.23=0.161$、$t=121/234=0.517$、$\alpha=0.025$，得到高剂量 CP≈**0.62%**，与表中 0.0059（0.59%）量级一致；低剂量 $z_1=3.7/3.07=1.205$ 会得到约 **34%**，而原书报告 **19%**。原书没有给出 CP 公式，也没有披露其方差/信息分数/检验分布的细节；因此本讲**只把正态近似用于解释机制，不复算原书的 19%**。这个差异本身提醒读者：CP 不是「把两个均值一除」就能复现的，它依赖模型的 SE 与信息分数定义。

## 5.7　最终分析：高剂量 p=0.041，低剂量不能再确证

最终分析按计划对两个阶段分别做 MMRM，再按反正态组合检验合并（印刷 61）。各阶段结果存在差异：第 2 阶段对照组的改善较小，使两个试验组的治疗组间差值更大；作者给出的原因包括（印刷 62）：

- 研究推进中加入了有经验的机构；
- 对各机构追加培训；
- 开放标签延展研究可供参加。

表 5.3 是完整数据集结果（印刷 62）：

| 指标 | 低剂量 | 高剂量 | 对照 |
|---|---|---|---|
| 入组患者数 | 114 | 115 | 113 |
| 有第 28 天数据 | 108 | 102 | 107 |
| 均值（SD） | −19.1 (15.10) | −19.2 (13.20) | −15.2 (14.68) |
| 单侧 p 值 | 0.016 | 0.041 | — |
| LS 均值之差 | −4.0 | −2.9 | — |
| 差值 95% CI | (−9.26; 1.33) | (−8.33; 2.55) | — |

按预先设定的检验顺序，高剂量先测：

- 高剂量单侧 p=**0.041** > 0.025 → **未优效于对照**；
- 因此低剂量与对照的比较**不能再以确证性方式**进行；低剂量 p=0.016 只是描述性结果（印刷 62）。

### 5.7.1　总体 p 与自适应 p 的差异

作者又算了「不顾自适应特性」的总体 p（印刷 62–63）：

- 高剂量：总体单侧 p=**0.027**，恰好略低于 0.025；自适应 p=**0.041**；
- 低剂量：总体单侧 p=**0.013**，自适应 p=**0.016**，两者接近。

高剂量的差异不是方法缺陷，而是**预设权重**与**阶段间异质性**的直接结果。第 1 阶段高剂量与对照几乎无分离；预设权重却把 50% 给了第 1 阶段，于是最终组合被第 1 阶段的「坏消息」拖住。低剂量两阶段较一致，权重影响就小。

### 5.7.2　一句话解释

**同一个试验，加权方式不同，p 值可以从 0.025 到 0.041。** 这不是「哪个 p 值是真的」的问题，而是「在预先设定的组合规则下，哪个 p 值是有效的」的问题。自适应设计的有效性来自**预先设定的权重与组合规则**，不是来自事后挑一个好看的 p。

## 5.8　两阶段权重：0.5、0.41、0.34

表 5.4 给出不同最大样本量假设下的阶段 1 权重与最终 p 值（印刷 63）：

| 按总样本量确定 | 阶段 1 权重 | 高剂量最终 p | 低剂量最终 p |
|---|---|---|---|
| 234 | 120/234 = 0.50 | 0.0411 | 0.0158 |
| 291 | 120/291 = 0.41 | 0.0309 | 0.0146 |
| 348 | 120/348 = 0.34 | 0.0250 | 0.0141 |

读法：

- 权重越小（越偏向第 2 阶段），高剂量 p 越接近总体 p=0.027 与固定设计的边界；
- 低剂量在三种权重下都显著（0.014–0.016），因为两阶段结果较一致；
- 预先设定的 0.50 来自**最小样本量 234** 的一半（120/234），但实际最大样本量是 348，期中 121 例只占最终 346 例的 **35%**；于是 0.50 给第 1 阶段的权重过大，结果偏保守（印刷 63–64）。

### 5.8.1　「权重」其实是信息分数

表 5.4 把 120/234=0.50 称为「阶段 1 权重」。在反正态组合中，若把 0.50 直接当线性权重，会得到错误的方差；正确的写法是：

$$
Z_{\text{comb}}=\sqrt{t_1}\,Z_1+\sqrt{1-t_1}\,Z_2,
\qquad t_1=\frac{I_1}{I_2},
$$

其中 $t_1$ 是第 1 阶段信息分数。表 5.4 的 0.50/0.41/0.34 是 $t_1$，组合时乘的是 $\sqrt{t_1}$ 与 $\sqrt{1-t_1}$。用这个公式和表 5.4 的 0.50 行反解阶段 2 的 Z，再代回 0.41、0.34 两行，可以逐位复现表中的 p 值（见 `code/chapter-05.R` 第 4 节）。这是一个**术语提醒**，不是原书错误：书中把信息分数简称为 weight，读者要知道它在公式里的位置。

### 5.8.2　为什么 291 是折中

作者建议：更合适的目标样本量可能是 **291 例**，允许向下减到 234、向上加到 348（印刷 63）。理由：

- 291 的权重 0.41 更接近实际阶段比例，限制与「理论最优权重」的偏离；
- 与 234 规划相比，291 是更现实的假设；期中观察到更低或更高效应时，允许**双向**校正；
- 反正态方法允许样本量下调；盲态 SSR 的模拟通常只在允许上调时控制 I 类错误，因此监管过去对下调有保留（印刷 64）；
- 但无论哪种，开展前都应先获得药监部门反馈。

### 5.8.3　「不要按最大样本量假设权重」的教训

如果试验大概率会加到 348，却按 234 设定 0.50 的权重，就会重复本案例的保守结果。反过来，按 348 设 0.34 又隐含「一定会加到最大」的假设。**权重选择不是纯统计问题，它是对试验最可能规模的判断**；作者用 291 作为中间锚点，是为了不让任何一个极端假设主导。

## 5.9　灵活性与离散化：连续重算、反推效应与成组序贯

反正态方法允许在确定后续样本量时完全灵活（印刷 64–65）：

- 可以是离散集合（本案例 234/291/348）；
- 也可以连续重算，允许一切中间值；
- 最小与最大总样本量不是统计方法强加，而是设计阶段有意选择，并可能经模拟微调。

两种做法的取舍（印刷 65）：

1. **连续重算**最能逼近目标 CP，但它仍是近似：方法假定第 2 阶段的真实效应等于第 1 阶段观察到的效应；这会制造「重算样本量的虚假精确性」。
2. **离散化**可以部分缓解「由重算样本量反推观察效应」的顾虑；当可能取值很少时，还可以用模拟把本设计与**成组序贯设计**比较：同样的最大样本量，在自适应设计各可能重算结果对应的时点允许因有效性提前停止。本案例的成组序贯版本最大 348 例，在 234 与 291 例后各做一次期中（印刷 65）。

## 5.10　表 5.1 的两处可再思考

### 5.10.1　对称无效规则 vs 层级检验

表 5.1 对两个剂量**对称**处理：只有两个 CP 都低于 10% 才建议无效（印刷 65）。但检验层级是「高剂量先、低剂量后」：

- 高剂量不成功，低剂量不可能成功；
- 高剂量成功，低剂量才可能进入确证性检验。

因此更合理的无效规则可能是**只看高剂量**：

- 高剂量 CP 足够高 → 可以不增加样本量，并放弃低剂量（若低剂量 CP 低）；
- 高剂量 CP 低但仍高于无效边界 → 即使低剂量 CP 很高，停在最小样本量也没有前景。

这正是对「希望区（promising zone）」方法的常见批评：设计存在一个 CP 较低但样本量不增加的区间；消除这个区间、改为「要么无效停止，要么 CP 低但高于边界就加样本量」，可以显著提高效率（Jennison & Turnbull 2015；Glimm 2012）（印刷 65）。

### 5.10.2　CP 的四种取法

定义 CP 时，代入的「真实效应」可以有不同的取法（印刷 65–66）：

| 取法 | 做法 | 优点 | 风险 |
|---|---|---|---|
| 计划效应 | 用方案假定的效应 | 简单；不被期中数据带偏 | 忽略期中新信息；只能补第 1 阶段偏离 |
| 最小临床相关效应 | 用 MCID | 目标有临床意义 | 真实效应远好于 MCID 时样本量可能加得过大 |
| 期中效应估计 | 用观察到的期中效应 | 最常见；本案例采用 | 「双重使用」期中数据；CP 行为可能反常；需谨慎定最小/最大样本量 |
| 先验+期中后验均值 | 用先验更新后的后验均值 | 平衡先验与当前信息 | 先验选择有争议 |
| 贝叶斯预测效能 | CP 对后验分布积分 | 纳入不确定性，通常更稳健 | 可能给出远大于 CP 的样本量；有时加样本量预测效能也不升；有误用风险（Dallow & Fina 2011） |

作者强调：反正态组合检验**不是自动程序**；有效性依赖预先定义的重新计算规则。给 IDMC 提供不同重算方法的结果、以及计划样本量下不同效应取法的 CP，可能很有价值；IDMC 培训要充分，确保建议符合研究团队意图（印刷 66）。

## 5.11　操作性对齐：统计、数据截止与 IWRS

作者最后把「统计设计」放回操作现场（印刷 66）：

- 自适应设计与操作执行必须对齐，且可能相当复杂；
- 模拟不仅能定时点，还要考虑**数据截止的预计时间**与**从截止到 IWRS 完成更改所需的时间**；
- 若这些环节不对齐，最坏情况下试验的成功结局都会受危害。

本案例的具体时间线：

1. 121 例随机化后 4 周 → 期中数据截止；
2. 独立统计师分析 → IDMC 建议 234；
3. 通报 IWRS → 入组上限改为 234；
4. 期间继续招募约 60 例；
5. 最终 346 例（表 5.3 分析集 342 例）。

**教训**：不要只算「期中在多少例时做」，还要算「从截止到系统改完要多久、期间会多入组多少人」。如果无效停止的概率不低，overrun 的伦理与成本必须提前写入方案讨论。

## 图 5.1　条件检验效能：z、信息分数与 alpha 如何共同决定 CP

```html
<div class="viz" data-viz id="viz-05-cp">
  <div class="viz-head">
    <p class="viz-title">图 5.1　条件检验效能随期中 Z 与信息分数变化</p>
    <p class="viz-sub">教学正态近似：CP=1−Φ((z_α−z₁/√t)/√(1−t))。假定期中观察到的效应就是余下阶段的真实效应。原书没有给出 CP 公式；本图用于理解机制，不是表 5.2 的复算。虚线为表 5.1 的 10%/30%/50%/80% 参考线。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v5-z">期中 Z（z₁）</label>
        <input id="v5-z" type="range" min="0" max="3" step="0.05" value="1.20">
        <span class="ctl-val" id="v5-z-val">1.20</span>
      </div>
      <div class="ctl">
        <label for="v5-t">信息分数 t</label>
        <input id="v5-t" type="range" min="0.20" max="0.80" step="0.01" value="0.52">
        <span class="ctl-val" id="v5-t-val">0.52</span>
      </div>
      <div class="ctl">
        <label for="v5-a">单侧 alpha</label>
        <select id="v5-a">
          <option value="0.025" selected>0.025</option>
          <option value="0.0125">0.0125</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v5-cp" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v5-cp-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>CP(z₁)</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>当前 z₁</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>10/30/50/80% 参考线</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-05-cp");
    var canvas = document.getElementById("v5-cp");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var zIn = document.getElementById("v5-z");
    var tIn = document.getElementById("v5-t");
    var aSel = document.getElementById("v5-a");
    var zVal = document.getElementById("v5-z-val");
    var tVal = document.getElementById("v5-t-val");
    var read = document.getElementById("v5-cp-readout");

    function normCdf(z) {
      var t = 1 / (1 + 0.2316419 * Math.abs(z));
      var d = 0.3989423 * Math.exp(-z * z / 2);
      var p = d * t * (0.3193815 + t * (-0.3565638 + t * (1.781478 + t * (-1.821256 + t * 1.330274))));
      return z > 0 ? 1 - p : p;
    }
    function cp(z1, t, alpha) {
      var za = -normInv(alpha);
      return 1 - normCdf((za - z1 / Math.sqrt(t)) / Math.sqrt(1 - t));
    }
    function normInv(p) {
      // 二分法求标准正态分位数；仅用于 alpha 的两个固定值也可，但写成通用更稳
      var lo = -8, hi = 8;
      for (var i = 0; i < 80; i++) {
        var mid = (lo + hi) / 2;
        if (normCdf(mid) < p) lo = mid; else hi = mid;
      }
      return (lo + hi) / 2;
    }

    function draw() {
      var z1 = +zIn.value, t = +tIn.value, alpha = +aSel.value;
      zVal.textContent = z1.toFixed(2);
      tVal.textContent = t.toFixed(2);
      var current = cp(z1, t, alpha);

      var chart = new C.Chart(canvas, {
        height: 360,
        margin: { top: 22, right: 70, bottom: 54, left: 66 },
        xDomain: [0, 3], yDomain: [0, 1.02],
        xTickValues: [0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0],
        yTicks: 5, xLabel: "期中 Z（z₁）", yLabel: "条件检验效能",
        yFormat: function (v) { return (v * 100).toFixed(0) + "%"; },
        xFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales().axes();

      [0.10, 0.30, 0.50, 0.80].forEach(function (lv) {
        chart.hline(lv, { color: "var(--line-strong)", dash: "2 4", label: (lv * 100) + "%" });
      });

      var pts = [];
      for (var z = 0; z <= 3.001; z += 0.02) pts.push([z, cp(z, t, alpha)]);
      chart.line(pts, { color: "var(--series-1)", width: 2.2 });
      chart.vline(z1, { color: "var(--accent)", dash: "3 3" });
      chart.dots([[z1, current]], { color: "var(--accent)", r: 5 });

      var zone;
      if (current < 0.10) zone = "低于 10%：表 5.1 的无效/最小样本候选区";
      else if (current < 0.30) zone = "10–30%：表 5.1 的 234 候选区（需看另一比较）";
      else if (current < 0.50) zone = "30–50%：表 5.1 的 348 候选区（需看另一比较）";
      else if (current < 0.80) zone = "50–80%：表 5.1 的 291 候选区（需看另一比较）";
      else zone = "≥80%：表 5.1 的高 CP 区（可能是 234、291 或 348）";

      read.innerHTML =
        "z₁=<b>" + z1.toFixed(2) + "</b>，t=<b>" + t.toFixed(2) + "</b>，单侧 alpha=<b>" + alpha + "</b>；" +
        "CP=<b>" + (current * 100).toFixed(1) + "%</b>。<br>" + zone + "。" +
        "把 t 调大，CP 曲线整体上移（期中信息更多）；把 alpha 调小，曲线下移（最终门槛更严）。" +
        "<br>注意：本图假设期中效应为真；原书低剂量报告 19%，本图在 z₁=1.20、t=0.52、alpha=0.025 下给约 34%，说明原书 CP 还依赖未披露的实现细节。";
    }

    zIn.addEventListener("input", draw);
    tIn.addEventListener("input", draw);
    aSel.addEventListener("change", draw);
    document.getElementById("viz-05-cp").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

## 图 5.2　表 5.1 的决策地图：两个 CP 决定样本量

```html
<div class="viz" data-viz id="viz-05-decision">
  <div class="viz-head">
    <p class="viz-title">图 5.2　SSR 决策地图（表 5.1 的离散规则）</p>
    <p class="viz-sub">横轴=高剂量比较 CP1，纵轴=低剂量比较 CP2。每个格子按区间中点着色，标出该情形推荐的样本量。拖动滑块查看实际期中（CP1≈0.59、CP2=19）落在哪一格。这不是连续阈值线，边界与包含关系按原表。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v5-cp1">高剂量 CP1（%）</label>
        <input id="v5-cp1" type="range" min="0" max="100" step="0.1" value="0.6">
        <span class="ctl-val" id="v5-cp1-val">0.6</span>
      </div>
      <div class="ctl">
        <label for="v5-cp2">低剂量 CP2（%）</label>
        <input id="v5-cp2" type="range" min="0" max="100" step="0.1" value="19">
        <span class="ctl-val" id="v5-cp2-val">19.0</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v5-decision" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v5-decision-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--danger)"></span>停止</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>234</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>291</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>348</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-05-decision");
    var canvas = document.getElementById("v5-decision");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var c1In = document.getElementById("v5-cp1");
    var c2In = document.getElementById("v5-cp2");
    var c1Val = document.getElementById("v5-cp1-val");
    var c2Val = document.getElementById("v5-cp2-val");
    var read = document.getElementById("v5-decision-readout");

    function decide(cp1, cp2) {
      if (cp1 < 10 && cp2 < 10) return "停止研究";
      if (cp1 <= 30 && cp2 <= 30) return 234;
      if (cp1 >= 80 && cp2 <= 30) return 234;
      if (cp2 >= 80 && cp1 <= 30) return 234;
      if (cp1 >= 80 && cp2 >= 80) return 234;
      if (cp1 >= 50 && cp1 < 80 && cp2 <= 30) return 291;
      if (cp2 >= 50 && cp2 < 80 && cp1 <= 30) return 291;
      if (cp1 >= 50 && cp1 < 80 && cp2 >= 50 && cp2 < 80) return 291;
      if (cp1 >= 80 && cp2 >= 50 && cp2 < 80) return 291;
      if (cp2 >= 80 && cp1 >= 50 && cp1 < 80) return 291;
      return 348;
    }
    function colorFor(d) {
      if (d === "停止研究") return "var(--danger)";
      if (d === 234) return "var(--series-3)";
      if (d === 291) return "var(--series-4)";
      return "var(--series-1)";
    }
    function labelFor(d) { return d === "停止研究" ? "停" : String(d); }
    function scenario(cp1, cp2) {
      if (cp1 < 10 && cp2 < 10) return "1";
      if (cp2 >= 10 && cp2 <= 30 && cp1 < 10) return "2a";
      if (cp2 < 10 && cp1 >= 10 && cp1 <= 30) return "2b";
      if (cp1 >= 10 && cp1 <= 30 && cp2 >= 10 && cp2 <= 30) return "2c";
      if (cp2 > 30 && cp2 < 50 && cp1 <= 30) return "3a";
      if (cp1 > 30 && cp1 < 50 && cp2 <= 30) return "3b";
      if (cp1 > 30 && cp1 < 50 && cp2 > 30 && cp2 < 50) return "3c";
      if (cp2 >= 50 && cp2 < 80 && cp1 <= 30) return "4a";
      if (cp1 >= 50 && cp1 < 80 && cp2 <= 30) return "4b";
      if (cp1 >= 50 && cp1 < 80 && cp2 >= 50 && cp2 < 80) return "4c";
      if (cp2 >= 80 && cp1 <= 30) return "5a";
      if (cp1 >= 80 && cp2 <= 30) return "5b";
      if (cp1 >= 80 && cp2 >= 80) return "5c";
      if (cp2 >= 50 && cp1 > 30 && cp1 < 50) return "6a";
      if (cp1 >= 50 && cp2 > 30 && cp2 < 50) return "6b";
      if (cp2 >= 80 && cp1 >= 50 && cp1 < 80) return "7a";
      if (cp1 >= 80 && cp2 >= 50 && cp2 < 80) return "7b";
      return "边界组合";
    }

    var B = [0, 10, 30, 50, 80, 100];

    function draw() {
      var cp1 = +c1In.value, cp2 = +c2In.value;
      c1Val.textContent = cp1.toFixed(1);
      c2Val.textContent = cp2.toFixed(1);
      var d = decide(cp1, cp2);

      var chart = new C.Chart(canvas, {
        height: 380,
        margin: { top: 18, right: 24, bottom: 56, left: 72 },
        xDomain: [0, 100], yDomain: [0, 100],
        xTickValues: B, yTickValues: B, yGrid: false,
        xLabel: "高剂量 CP1（%）", yLabel: "低剂量 CP2（%）",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales().axes();

      for (var i = 0; i < 5; i++) {
        for (var j = 0; j < 5; j++) {
          var x0 = B[i], x1 = B[i + 1], y0 = B[j], y1 = B[j + 1];
          var mid1 = (x0 + x1) / 2, mid2 = (y0 + y1) / 2;
          var dd = decide(mid1, mid2);
          chart.rect(x0, y0, x1 - x0, y1 - y0, {
            color: colorFor(dd), opacity: 0.22,
            stroke: "var(--line)", strokeWidth: 0.6
          });
          chart.text(chart.x(mid1), chart.y(mid2), labelFor(dd), {
            anchor: "middle", size: 10, weight: 700,
            color: colorFor(dd)
          });
        }
      }

      chart.vline(cp1, { color: "var(--accent)", dash: "3 3" });
      chart.hline(cp2, { color: "var(--accent)", dash: "3 3" });
      chart.dots([[cp1, cp2]], { color: "var(--accent)", r: 6 });

      var sc = scenario(cp1, cp2);
      var desc;
      if (sc === "1") desc = "两个 CP 都 <10% → 停止研究";
      else if (sc === "2a") desc = "低剂量 10–30、高剂量 <10 → 234";
      else if (sc === "2b") desc = "高剂量 10–30、低剂量 <10 → 234";
      else if (sc === "2c") desc = "两个 CP 都在 10–30 → 234";
      else if (sc === "3a") desc = "低剂量 30–50、高剂量 ≤30 → 348";
      else if (sc === "3b") desc = "高剂量 30–50、低剂量 ≤30 → 348";
      else if (sc === "3c") desc = "两个 CP 都在 30–50 → 348";
      else if (sc === "4a") desc = "低剂量 50–80、高剂量 ≤30 → 291";
      else if (sc === "4b") desc = "高剂量 50–80、低剂量 ≤30 → 291";
      else if (sc === "4c") desc = "两个 CP 都在 50–80 → 291";
      else if (sc === "5a") desc = "低剂量 ≥80、高剂量 ≤30 → 234";
      else if (sc === "5b") desc = "高剂量 ≥80、低剂量 ≤30 → 234";
      else if (sc === "5c") desc = "两个 CP 都 ≥80 → 234";
      else if (sc === "6a") desc = "低剂量 ≥50、高剂量 30–50 → 348";
      else if (sc === "6b") desc = "高剂量 ≥50、低剂量 30–50 → 348";
      else if (sc === "7a") desc = "低剂量 ≥80、高剂量 50–80 → 291";
      else if (sc === "7b") desc = "高剂量 ≥80、低剂量 50–80 → 291";
      else desc = "边界值组合；请按表 5.1 的包含/不包含规则逐行核对";

      read.innerHTML =
        "CP1=<b>" + cp1.toFixed(1) + "%</b>，CP2=<b>" + cp2.toFixed(1) + "%</b>；推荐总样本量=<b>" + d + "</b>。" +
        "<br>情形 <b>" + sc + "</b>：" + desc + "。" +
        "<br>实际期中 CP1≈0.59%、CP2=19%：落在低剂量 10–30、高剂量 <10 的格子 → <b>234</b>。";
    }

    c1In.addEventListener("input", draw);
    c2In.addEventListener("input", draw);
    document.getElementById("viz-05-decision").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

## 图 5.3　权重选择如何改变高剂量 p 值

```html
<div class="viz" data-viz id="viz-05-weights">
  <div class="viz-head">
    <p class="viz-title">图 5.3　三种阶段权重下的最终 p 值（表 5.4）</p>
    <p class="viz-sub">横轴是第 1 阶段信息分数 t₁（原书称权重），纵轴是单侧 p 值。高剂量在 t₁=0.50 时 p=0.0411（不显著），t₁=0.34 时 p=0.0250（边界）；低剂量三种权重下都显著。虚线是单侧 0.025 显著性界。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v5-dose">剂量组</label>
        <select id="v5-dose">
          <option value="high">高剂量</option>
          <option value="low">低剂量</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v5-weights" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v5-weights-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>高剂量</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>低剂量</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>0.025 界</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-05-weights");
    var canvas = document.getElementById("v5-weights");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var sel = document.getElementById("v5-dose");
    var read = document.getElementById("v5-weights-readout");

    var T = [0.34, 0.41, 0.50];
    var HIGH = [0.0250, 0.0309, 0.0411];
    var LOW = [0.0141, 0.0146, 0.0158];

    function draw() {
      var which = sel.value;
      var pts = T.map(function (t, i) { return [t, which === "high" ? HIGH[i] : LOW[i]]; });

      var chart = new C.Chart(canvas, {
        height: 330,
        margin: { top: 24, right: 34, bottom: 54, left: 70 },
        xDomain: [0.32, 0.52], yDomain: [0, 0.05],
        xTickValues: T, yTickValues: [0, 0.01, 0.02, 0.03, 0.04, 0.05],
        xLabel: "第 1 阶段信息分数 t₁（书称权重）", yLabel: "单侧 p",
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return (v * 100).toFixed(1) + "%"; }
      });
      chart.setScales().axes();

      chart.hline(0.025, { color: "var(--line-strong)", dash: "3 3", label: "0.025" });
      var other = which === "high" ? LOW : HIGH;
      chart.line(T.map(function (t, i) { return [t, other[i]]; }), {
        color: which === "high" ? "var(--series-3)" : "var(--series-2)",
        width: 1.4, dash: "5 4", opacity: 0.55
      });
      chart.line(pts, {
        color: which === "high" ? "var(--series-2)" : "var(--series-3)", width: 2.4
      });
      chart.dots(pts, { color: which === "high" ? "var(--series-2)" : "var(--series-3)", r: 5.5 });

      var valueText = which === "high"
        ? "t₁=0.50：p=0.0411（不显著）；0.41：0.0309；0.34：0.0250（边界）。未调整总体 p=0.027。"
        : "t₁=0.50：p=0.0158；0.41：0.0146；0.34：0.0141；三种权重下都 <0.025。未调整总体 p=0.013。";
      var conclusion = which === "high"
        ? "高剂量 p 对权重非常敏感：第 1 阶段占比从 50% 降到 34%，p 从 0.041 降到 0.025。原因是第 1 阶段高剂量与对照几乎无分离，权重越大，坏消息拖得越重。"
        : "低剂量两阶段结果较一致，权重影响很小；这反过来说明高剂量的巨大差异来自阶段间异质性，而不是组合公式本身。";

      read.innerHTML = valueText + "<br>" + conclusion;
    }

    sel.addEventListener("change", draw);
    document.getElementById("viz-05-weights").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

## 案例复盘：从 121 例到 346 例

把整章压成一条时间线：

1. **设计**：86/arm、单侧 0.0125、90% power、25% 脱落 → 116/arm、348；乐观情景 78/arm、234。
2. **期中设计**：目标 234 的 50%、首批 120 例后 4 周；两阶段反正态组合、等权；非盲 SSR；离散为 234/291/348。
3. **执行**：实际 121 例后 4 周；独立统计师分析；IDMC 建议 234；期间不停招募，又入约 60 例。
4. **期中结果**：高剂量 CP≈0.59%、低剂量 19% → 表 5.1 情形 2a → 234。
5. **最终**：随机化 346 例（表 5.3 分析集 342）；高剂量 p=0.041，不显著；低剂量 p=0.016，不能确证。
6. **权重复盘**：若 t₁=0.41，高剂量 p=0.0309；若 0.34，p=0.0250；总体 p=0.027。权重选择直接改变结论边界。
7. **教训**：权重应按现实阶段规模设定（291 折中）；操作上要算 overrun；无效规则应与层级检验一致；CP 取法要预先说清；与监管事前沟通。

**最刺眼的一组对照**：自适应 p=0.041 vs 总体 p=0.027。前者有效但保守，后者不是预设的检验；不能因为 0.027 更小就改用总体 p。**预先设定的规则，比事后更小的 p 值更重要。**

## 教学补充：反正态组合的公式与直觉

两阶段独立 Z：

$$
Z_1\sim N(\theta\sqrt{I_1},1),\qquad
Z_2\sim N(\theta\sqrt{I_2-I_1},1).
$$

固定权重 $w_1,w_2$（$w_1^2+w_2^2=1$）：

$$
Z_{\text{comb}}=w_1Z_1+w_2Z_2\sim N(\theta\sqrt{I_2},1)
$$

在 null 下标准正态。若 $w_1=\sqrt{t_1}$、$w_2=\sqrt{1-t_1}$，组合统计量在 null 下方差为 1；若直接把 $t_1$ 当权重，方差会变成 $t_1^2+(1-t_1)^2<1$，p 值会被算小。**这就是为什么表 5.4 的 0.50 在公式里要开平方。**

用 p 值表达：

$$
Z_i=\Phi^{-1}(1-p_i),\qquad
p_{\text{comb}}=1-\Phi\!\left(\sqrt{t_1}\,Z_1+\sqrt{1-t_1}\,Z_2\right).
$$

注意方向：p 值越小，Z 越大；单侧检验要把「疗效方向」统一，否则符号会反。

## 练习

<div class="exercise">
<div class="ex-num">练习 5.1　样本量算术</div>
<p>每组 86 例、25% 脱落，为什么方案取 116 例/组而不是 115？总样本量是多少？乐观情景 78 例/组对应多少总样本？</p>
<details><summary>展开答案</summary>
<div>
<p>86/(1−0.25)=114.67；取 116 例/组留出略高于 25% 的脱落余量，三组共 <b>348</b>。乐观情景 78×3=<b>234</b>。234 是 SSR 的最小目标，也是期中时点的基准。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.2　条件检验效能的定义</div>
<p>用一句话写出 CP 的定义；在标准两阶段正态近似下，写出 CP 关于 z₁、t、alpha 的公式。</p>
<details><summary>展开答案</summary>
<div>
<p>CP 是「给定期中结果、假定期中观察到的治疗效应就是余下阶段的真实效应」时，最终分析达到显著的概率。公式：<b>CP=1−Φ((z_α−z₁/√t)/√(1−t))</b>，其中 t=I₁/I₂。t 越大、z₁ 越大、alpha 越松，CP 越高。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.3　读表 5.1</div>
<p>CP1=0.59、CP2=19 对应哪一行？推荐多少例？CP1=5、CP2=40 又对应哪一行？为什么表不是单调的？</p>
<details><summary>展开答案</summary>
<div>
<p>CP1=0.59（高剂量 <10）、CP2=19（低剂量 10–30）→ 情形 <b>2a</b> → <b>234</b>。CP1=5、CP2=40（30–50）→ 情形 <b>3a</b>（30&lt;CP2&lt;50、CP1≤30）→ <b>348</b>。表按两个比较的联合模式设计，不是「CP 越低样本量越小」的单调规则；高剂量很低但低剂量中等时，表仍可能建议加到 348，这是为了保留低剂量的机会。读表要按行匹配，不要凭直觉插值。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.4　反正态权重</div>
<p>表 5.4 的「阶段 1 权重」0.50 在组合公式里是直接乘，还是要开平方？如果直接乘会发生什么？</p>
<details><summary>展开答案</summary>
<div>
<p>它是第 1 阶段<b>信息分数</b> t₁，组合时乘 <b>√t₁ 与 √(1−t₁)</b>。若直接乘 0.50，组合统计量在 null 下的方差变成 0.50²+0.50²=0.50，不是 1，p 值会被算小、alpha 失控。用 √t 才能保持标准正态。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.5　Wang (2010) 的条件</div>
<p>为什么「各治疗组按相同比例增加样本量」是强 FWER 控制的关键？如果只给高剂量组加人，会怎样？</p>
<details><summary>展开答案</summary>
<div>
<p>按相同比例增加时，组合检验统计量的常规无条件分布与固定设计相同，串联门控程序的分布假定成立，强 FWER 不受影响。若只给一个组加人，各比较的信息比例改变，组合统计量的分布假定不再成立，预设的权重/检验程序可能失去有效性；这属于执行偏差，需在方案与 IDMC 章程中明确禁止。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.6　超额入组</div>
<p>期中截止 121 例，到 IDMC 建议通报 IWRS 期间又入约 60 例；最终 346 例，而 SSR 上限 234。超额多少？为什么方案选择不暂停招募？</p>
<details><summary>展开答案</summary>
<div>
<p>121+60≈181；346−234=<b>112</b> 例超额（约 +48%）。不暂停招募是为了不让研究者从「暂停」推测期中时点，保护盲态与操作完整性；代价是若期中因无效停止，overrun 会很大。这个权衡必须在方案阶段讲清。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.7　最终解释</div>
<p>高剂量 p=0.041、低剂量 p=0.016，为什么低剂量不能做确证性结论？总体 p=0.027 比自适应 p=0.041 小，能否改用 0.027？</p>
<details><summary>展开答案</summary>
<div>
<p>检验顺序是高剂量先、低剂量后；高剂量未达到 0.025，低剂量的检验不再具有确证性含义，0.016 只是描述性。总体 p=0.027 是不顾自适应特性的事后计算，不是预先设定的检验；不能因为更小就改用。自适应 p=0.041 才是预设组合规则下的有效结果。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.8　权重选择</div>
<p>为什么作者说 291 是更合适的折中？按 234 设 0.50 权重有什么问题？按 348 设 0.34 又隐含什么假设？</p>
<details><summary>展开答案</summary>
<div>
<p>291 的 t₁=0.41 更接近实际阶段比例，限制与理论最优权重的偏离；它允许向下到 234、向上到 348，是双向校正。按 234 设 0.50 假设期中占最终一半，但实际最大 348 时只占 34%，导致高剂量结果偏保守（p=0.041）。按 348 设 0.34 则隐含「一定会加到最大」的假设。权重选择是对试验最可能规模的判断。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.9　CP 的四种取法</div>
<p>比较「计划效应」「期中效应估计」「先验+期中后验均值」「贝叶斯预测效能」四种 CP 取法，各说一个优点和一个风险。</p>
<details><summary>展开答案</summary>
<div>
<p><b>计划效应</b>：简单、不被期中数据带偏；但忽略新信息，只能补第 1 阶段偏离。<b>期中估计</b>：最常见、利用当前数据；但「双重使用」期中数据，CP 可能反常，需谨慎定上下限。<b>先验+期中后验均值</b>：平衡先验与当前信息；但先验选择有争议。<b>贝叶斯预测效能</b>：对后验积分，纳入不确定性、通常更稳健；但可能给出远大于 CP 的样本量，且有时加样本量预测效能不升，有误用风险。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.10　多重性与操作</div>
<p>高剂量和低剂量的单侧 alpha 分别是多少？0.02125 与 0.025 的差额留给什么？为什么「数据截止到 IWRS 更新」的时间必须在模拟中考虑？</p>
<details><summary>展开答案</summary>
<div>
<p>高剂量 <b>0.025</b>；低剂量 <b>0.02125</b>；差额 0.00375 留给关键次要终点的确证性检验链。模拟不仅要算数据截止时间，还要算从截止到 IWRS 完成上限更改的时间；若不对齐，可能在等待期间超额入组，或在需要停止时来不及停，最坏情况下危害试验的成功结局。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| unblinded sample size reestimation (SSR) | 非盲样本量重新估计 | 用非盲期中效应估计调整样本量 |
| blinded SSR | 盲态样本量重新估计 | 只用合并/总体信息，不看治疗组 |
| conditional power (CP) | 条件检验效能 | 给定期中结果、假定期中效应为真的最终功效 |
| promising zone | 希望区 | CP 较低但样本量不增加的区间 |
| inverse normal combination test | 反正态组合检验 | 把阶段 p 值转 Z 后加权合并 |
| information fraction | 信息分数 | 期中信息占最终信息的比例 |
| stage-wise p-value | 阶段 p 值 | 每个阶段单独检验的 p |
| adaptive design | 自适应设计 | 依据期中数据修改设计要素 |
| futility | 无效性 | 继续试验不太可能成功 |
| overrun | 超额入组 | 期中后、决策前继续入组的人 |
| IWRS | 交互式网络应答系统 | 控制随机化与入组上限 |
| IDMC | 独立数据监查委员会 | 审阅期中数据并提建议 |
| MMRM | 混合效应重复测量模型 | 连续型重复测量终点分析 |
| fixed sequence | 固定序列 | 预先排好顺序的多重检验 |
| gatekeeping | 门控 | 前一个检验通过才进入下一个 |
| familywise error rate (FWER) | 族错误率 | 至少一个假阳性的概率 |
| median unbiased estimate | 中位无偏估计 | 自适应设计下校正后的效应估计 |
| Bayesian predictive power | 贝叶斯预测效能 | CP 对后验分布的平均 |
| minimal clinically relevant effect | 最小临床相关效应 | 有临床意义的最小效应 |
| operational bias | 操作性偏倚 | 因知道期中信息而改变行为 |
| data cut-off | 数据截止 | 期中分析锁定的数据时点 |
| discrete recalculation | 离散化重算 | 只允许几个预设样本量 |
| group sequential design | 成组序贯设计 | 预设若干期中与最终检验 |

## 易错点

1. **把非盲 SSR 当成「看了数据随便改样本量」**。有效性依赖预先设定的组合规则与权重；不能事后改规则。
2. **把表 5.4 的 0.50 直接当线性权重**。它是信息分数，组合时要开平方。
3. **以为 CP 越高越要加样本量**。表 5.1 中 CP 很高反而可能回到 234（预期成功）；决策是离散规则。
4. **把表 5.1 当单调阈值线**。高剂量很低、低剂量 40% 时表给 348；必须按行匹配。
5. **把最终 346 与表 5.3 的 342 混为一谈**。正文 346 randomized；表 5.3 分组合计 342，差 4 例未解释。
6. **把高剂量 p=0.041 与总体 p=0.027 混用**。0.027 不是预设检验；不能因为更小就改用。
7. **以为低剂量 p=0.016 可以确证**。高剂量失败后，低剂量不再有确证性含义。
8. **把「权重可以下调样本量」当成无代价**。反正态方法允许下调，但监管过去对下调有保留；要事前沟通。
9. **忽略 Wang (2010) 的「相同比例」条件**。只给一个组加人会破坏分布假定。
10. **忽略 overrun**。不停招募保护盲态，但无效停止时超额入组很可观。
11. **把 CP 的 0.0059 读成 0.0059%**。表中是比例 0.59%；正文百分号写法与表格不一致。
12. **以为反正态组合是自动程序**。它需要预先定义的重新计算规则与 IDMC 培训。
13. **把连续重算当成更精确**。它仍假定期中效应为真，会制造虚假精确性。
14. **把贝叶斯预测效能当成总是更好**。它可能给出过大样本量，且有时加人也不升。

## 原书问题记录

1. **译本页码元信息**：本章文件头标「原书第 67–78 页」，是 PDF 物理页；印刷页是 **56–67**（减 11）。
2. **表 5.2 与正文的百分号**：表中条件检验效能为 0.1900 与 0.0059（比例），正文写「高剂量组……仅 0.0059%」（印刷 60）。若按字面读，0.0059%=0.000059，与表中 0.0059（0.59%）差 100 倍。本讲按表中比例读，并在此记录（source_issues #11）。
3. **346 vs 342**：正文说最终随机化 346 例，表 5.3 分组计数 114+115+113=342（印刷 60–62）。书中未解释 4 例去向；本讲两个数都保留（source_issues #12）。
4. **「权重」术语**：表 5.4 把信息分数 t₁ 称为 weight；在反正态组合中实际乘 √t₁。这不是数值错误，但读者容易误用；本讲在 5.8.1 明确说明（source_issues #13，术语提醒）。
5. **CP 不可复算**：原书未给 CP 公式；用表 5.2 的 LS 差与 SE 做标准正态近似，高剂量约 0.6%（与 0.0059 量级一致），低剂量约 34%（与原书 19% 不同）。本讲只把公式用于机制解释，不声称复算原书 CP（source_issues #14，可复现性说明）。

## 复习清单

- [ ] 能说出非盲 SSR 与盲态 SSR 的区别
- [ ] 能写出 CP 的定义与正态近似公式
- [ ] 能说出 86/116/348 与 78/234 的来源
- [ ] 能说出期中在 120 例（实际 121）后 4 周
- [ ] 能复述表 5.1 的主要情形
- [ ] 能解释表 5.1 为什么非单调
- [ ] 能说出反正态组合的权重与 √t 的关系
- [ ] 能说出 Wang (2010) 的比例增加条件
- [ ] 能说出高剂量 0.025、低剂量 0.02125 的多重性结构
- [ ] 能说出期中高剂量 CP≈0.59%、低剂量 19%
- [ ] 能说出 IDMC 建议 234、最终 346 的原因
- [ ] 能解释高剂量 p=0.041 与总体 p=0.027 的差异
- [ ] 能说出 0.50/0.41/0.34 三种权重对应的 p 值
- [ ] 能解释 291 为什么是折中
- [ ] 能说出反正态允许下调、盲态 SSR 通常只上调
- [ ] 能说出离散化与连续重算的取舍
- [ ] 能说出表 5.1 对称无效规则与层级检验的矛盾
- [ ] 能说出四种 CP 取法的优缺点
- [ ] 能说出 overrun 的伦理与操作代价
- [ ] 能说出数据截止到 IWRS 更新的对齐问题
- [ ] 能说出 346 vs 342 的计数矛盾
- [ ] 能说出 CP 百分号问题
- [ ] 能说出下一讲的主题

## 下一讲

第 6 章 **确证性 Ⅲ 期试验的样本量重新估计：两种试验治疗与对照**（印刷 68–94，含 6.5 附录印刷 87–92）。第 5 章是两个剂量对**一个**对照，用两阶段组合检验；第 6 章把问题推到**两个试验治疗 + 一个对照**的多臂多比较场景，涉及 Kowalewski–Koch 方法、模拟评估与附录推导。下一讲会在同一讲内分 6.1–6.4 与 6.5 附录两个单元。

> **读法建议**：先读图 5.2 的决策地图，把两个滑块拉到实际期中值（CP1≈0.6、CP2=19），确认落在 234；再读图 5.3，把剂量切到高剂量，看权重从 0.50 变到 0.34 时 p 如何从 0.041 走到 0.025。最后回到 5.7.1：**0.041 与 0.027 的差别不是谁对谁错，而是「预设规则」与「事后总体」的差别。**
