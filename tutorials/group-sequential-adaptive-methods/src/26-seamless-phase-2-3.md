# 第 26 章　治疗选择与检验：无缝 Ⅱ/Ⅲ 期试验

> **本讲范围**：原书第 26 章，印刷页 476–497（PDF 物理页 501–522），译本 `chapter37.html`。第 25 讲把闭合检验程序（CTP）与组合检验拼成了“自适应多重检验”的总骨架；这一讲是它的第一个完整应用：Ⅱ 期在 $p$ 个治疗中选一个，Ⅲ 期只比较这个被选中的治疗与对照，最后把两阶段数据合起来做确证。
>
> **一句话概括**：无缝设计把“选药”与“确证”装进同一个试验，省掉了空白期、提高了效率；代价是**选择本身会带来偏倚**，必须用闭合检验程序把“选中的治疗”放回 $p$ 个假设的家族中重新校准。
>
> **译本情况**：`chapter37.html` 的文字基本完整，但页首把 PDF 物理页 501–522 标成了“原书第 501–522 页”（应为印刷页 476–497）；双语块中的公式与表 26.1 排版不完整，多个关键公式（$P_J^{(2)}=P_{i^*}^{(2)}$、Bonferroni/Simes/Dunnett 的交集 P 值、(26.4)–(26.9)）只剩零散符号。本讲以 PDF 印刷页逐段核对，公式按原书重建。详见问题记录 125–129。
>
> **数据说明**：表 26.1 的 Phase II/III P 值与 Z 值是**原书数据**（取自 Jennison & Turnbull, 2007 的教学示例）。本讲其余数值——TSE 的 $C_2$、置信区间下界、非最大选择算例、选择偏倚的直观概率——都是按原书公式**复算**或明确标注的**教学构造**。所有数值由 `code/chapter-26.R` 在 R 4.6.0 下实际运行（2026-11-05），运行耗时约 0.22 秒。

## 学习目标

读完这一讲，你应该能够：

1. 区分**操作性无缝**与**推断性无缝** Ⅱ/Ⅲ 期设计，说明前者省了什么、后者又多省了什么。
2. 解释为什么“Ⅱ 期选最大、Ⅲ 期用同一数据检验”会让朴素 $Z$ 检验的 Ⅰ 类错误膨胀；用 $p=4$、相关系数 $0.5$ 的例子算出膨胀后的概率。
3. 把无缝设计写成第 25 章的特例：$p$ 个假设、$K=2$ 个阶段、只保留含 $i^*$ 的交集。
4. 写出阶段 1 的 Bonferroni、Simes、Dunnett 交集 P 值，并说明共同对照为什么带来 $0.5$ 的正相关。
5. 解释为什么阶段 2 对所有含 $i^*$ 的交集都用同一个 $P_{i^*}^{(2)}$。
6. 证明“只需把 $\max_{J\ni i^*}P_J^{(1)}$ 带到最终检验”这一简化，并说明它对 Simes 为什么不等于“取全集”。
7. 完整复算表 26.1：Simes 最大值 $0.075$ 来自 $J=\{1,3,4\}$，Dunnett 最大值 $0.092$ 来自全集；四种组合检验都拒绝，而单用 Ⅲ 期数据不拒绝。
8. 写出 TSE 设计的 $T_{i^*}$、$C_1$、$C_2$，解释 $C_2=0.449$ 与“有效边界 $2.200$”的关系。
9. 说明 TSE 为什么是一个闭合检验程序，以及“选中非最大治疗”时它为什么保守。
10. 复述 Jennison–Turnbull (2007) 与 Hampson–Jennison (2015) 的效率排序，并解释 Simes 为什么可能拖累无缝设计。
11. 说出短期终点设计中“选择终点 ≠ 最终终点”带来的联合建模问题，以及 Todd–Stallard、Stallard、Friede 三种进路的区别。
12. 解释所选治疗效应 $\theta_{i^*}$ 的 MLE 为什么有偏，UMVCUE、偏倚校正与收缩估计各自牺牲了什么。
13. 从检验反演构造与检验相容的上侧置信区间，复算 $\theta_L=0.036$，并与朴素下界 $0.083$ 比较。
14. 说明“选中的不是Ⅱ期最大”时，为什么“只检验”的分析可能拒绝、而“同时给置信区间”的分析反而不拒绝。
15. 区分单治疗 Go/NoGo 设计、2-in-1 设计与真正的推断性无缝设计。

## 先修检查

这一讲默认你已经掌握以下内容；不熟悉时先回到对应讲次：

- **闭合检验程序与调整 P 值**：第 25 讲 §25.2–25.3。你需要能写出 $H_J=\bigcap_{j\in J}H_j$，并解释“拒绝 $H_{i^*}$ 需要所有含 $i^*$ 的交集都被拒绝”。
- **组合检验**：第 22–23 讲。反卡方用 $-2\sum_k\log P^{(k)}\sim\chi^2_{2K}$；加权反正态用 $\sum_k w_k\Phi^{-1}(1-P^{(k)})$，权重满足 $\sum w_k^2=1$ 且在设计阶段固定。
- **Dunnett 检验**：第 21 讲 §21.4。多个治疗对同一对照的比较之间的相关系数为 $0.5$（等样本量、方差已知时）；Dunnett 利用这个相关性，比 Bonferroni 更有力。
- **成组序贯的推断**：第 9 讲与第 23 讲 §23.8。点估计、P 值、置信区间在“看过数据后”需要校正；本章把这个问题推到“还看过 $p$ 个治疗、选了一个”的层面。
- **正态分布与条件概率**：会算 $\Phi^{-1}$、多元正态的尾概率；理解“给定对照均值后，各治疗组的估计条件独立”。
- **R 的数值积分**：`integrate`、`uniroot`；本章用一维积分算 Dunnett 概率与 TSE 临界值，不依赖模拟。

**如果只记得一句话**：无缝设计不是“把两个试验接在一起”那么简单；它把**选择**这个动作放进了推断，因此必须用闭合程序把选择放回假设家族中校准。

---

## 26.1 两种“无缝”：操作性的与推断性的

### 26.1.1 传统 Ⅱ 期→Ⅲ 期的痛点

传统流程是：Ⅱ 期结束后，研究者根据结果规划 Ⅲ 期；Ⅲ 期方案要重新报批、重新启动中心、重新入组。两个试验之间有一段“空白期”（gap），期间：
- 患者入组中断，中心热情下降；
- Ⅱ 期阳性结果的公布可能帮助 Ⅲ 期入组，也可能因竞争而拖慢；
- Ⅲ 期的剂量、人群、终点、样本量都要重新论证。

原书 §26.1（印刷页 476）把改进分成两层：

| 设计 | 方案与监查 | 最终假设检验用什么数据 | 主要收益 | 主要代价 |
|---|---|---|---|---|
| 传统 Ⅱ 期 + Ⅲ 期 | 两个方案、两个试验 | 仅 Ⅲ 期 | 简单、监管熟悉 | 空白期、重复启动 |
| **操作性无缝** | 一个总体方案、一个 DMC | 仅 Ⅲ 期 | 缩短空白期、统一监查 | 仍需分别分析两阶段 |
| **推断性无缝（ASD）** | 一个总体方案、一个 DMC | Ⅱ 期 + Ⅲ 期合并 | 效率更高、可用 Ⅱ 期数据救回功效 | 选择偏倚、预先规划极重、DMC 防火墙 |

**操作性无缝**（operationally seamless）已经能解决很多后勤问题：一份方案同时覆盖 Ⅱ/Ⅲ 期，一个 DMC 监查全程，中心不必重新启动。但它的最终检验仍然只用 Ⅲ 期数据——也就是说，Ⅱ 期的信息只用于“决策”，不进入“确证”。

**推断性无缝**（inferentially seamless）更进一步：最终检验把 Ⅱ 期与 Ⅲ 期的数据合起来。原书引用 Maca et al. (2006) 的说法，称之为“推断性无缝”设计；这类设计也叫**自适应无缝设计**（adaptive seamless design, ASD）。

> **作者观点**：原书明确把 ASD 当作“单一临床试验”对待。一旦观测到试验数据，独立数据监查委员会（DMC）与申办方之间就必须有一道“防火墙”。这不是形式主义：如果申办方能看到期中数据，又知道“选哪个治疗”的规则，就可能在规则边缘施加影响，破坏试验的确证性。

### 26.1.2 DMC 防火墙与预先规划

ASD 的 DMC 要在期中做三类决定：
1. 是否进入 Ⅲ 期；
2. 结合疗效与安全性，选择哪个治疗进入 Ⅲ 期；
3. 用估计的治疗效应、应答率与方差，确定 Ⅲ 期的样本量。

问题在于：DMC 不能向申办方“问清楚”指导文件里的歧义，也不能和申办方讨论“意外结果怎么办”。因此，指导必须**足够详尽**，而且 DMC 应在启动会上、**尚未看到任何试验数据之前**，把各种可能情形讨论透。

原书还指出了一个现实困难：DMC 成员不是申办方的 stakeholder，却要承担“决定 Ⅲ 期走向”的责任；这些决定对申办方后果严重，DMC 可能不愿意拍板。尽管如此，ASD 已有实际开展：Geiger et al. (2012) 报告了 2 型糖尿病试验，Palermos et al. (2022) 综述了肺癌领域的无缝 Ⅱ/Ⅲ 期试验。

> **教学补充**：把 ASD 想成“带着降落伞跳伞”。方案是伞包，DMC 章程是开伞流程；你不能等跳出机舱才研究怎么开伞。所有“如果 Ⅱ 期结果显示 X，就做 Y”的规则，都必须在揭盲前写好；否则期中决策就会变成数据窥探。

### 26.1.3 统计问题：选择让“最大”不再是标准正态

先做一个最小的思想实验。假设 $p=4$ 个治疗在 Ⅱ 期与同一对照比较，真实效应全为 $0$。每个治疗的阶段 1 统计量 $Z_1,\ldots,Z_4$ 因共用对照而相关，相关系数 $0.5$。我们选 $\max Z_i$，然后用这个最大值做普通单侧检验 $Z\ge1.96$。

如果四个 $Z_i$ 独立，$\Pr\{\max Z_i\ge1.96\}=1-\Phi(1.96)^4=0.0963$；如果相关系数是 $0.5$，这个概率是 $0.0779$。都远大于名义的 $0.025$。

> **本讲复算**：$0.0779$ 由 `code/chapter-26.R` 的一维积分算出；它不是原书数字，而是用来解释“为什么需要校正”的教学数字。

这就是**选择偏倚**（selection bias）的最简单形式：我们不是在检验一个事先指定的 $Z$，而是在检验“四个里最大的那个”。最大值的零分布不是 $N(0,1)$，而是“四个相关正态的最大值”的分布。第 25 章的闭合检验程序，正是为了在“选了一个”之后仍然能控制 FWER。

### 26.1.4 本讲路线

- **26.2**：把 ASD 写成 CTP + 组合检验；这是全章的主干。
- **26.3**：TSE 设计——一个更早、更简单的两阶段程序，可以看成 CTP 的特例。
- **26.4**：效率比较：TSE、加权反正态 + Simes、反卡方 + Simes、仅 Ⅲ 期，谁更好？
- **26.5**：Ⅱ 期用短期终点、Ⅲ 期用长期终点时怎么办？
- **26.6**：试验结束后的点估计与置信区间——这是本章最技术、也最容易被忽略的部分。
- **26.7**：只有一个试验治疗时的 Go/NoGo 设计与 2-in-1 设计。
- **26.8**：实践建议与设计清单。

---

## 26.2 用闭合检验程序与组合检验做无缝设计

### 26.2.1 记号与 FWER

设Ⅱ 期有 $p$ 个试验治疗与一个共同对照。对 $i=1,\ldots,p$，
$$
\theta_i=\mu_i-\mu_0,\qquad H_i:\theta_i\le0,
$$
其中 $\theta_i>0$ 表示治疗 $i$ 优于对照。Ⅱ 期结束时观测到 $\hat\theta_{1,1},\ldots,\hat\theta_{1,p}$，选定 $i^*$ 进入 Ⅲ 期。通常 $i^*$ 是 $\hat\theta_{1,i}$ 最大的治疗，但原书允许根据安全性或其他考虑选其他治疗；程序仍然有效。

Ⅲ 期只比较 $i^*$ 与对照，得到 $\hat\theta_{2,i^*}$。最终要检验
$$
H_{i^*}:\theta_{i^*}\le0
$$
在单侧水平 $\alpha$ 下，并控制
$$
\Pr_\theta\{\text{在两阶段程序中拒绝某个真的 }H_i\}\le\alpha
$$
对所有 $\theta=(\theta_1,\ldots,\theta_p)$ 成立。注意这里说的是“某个真的 $H_i$”，不是“$H_{i^*}$ 为真时拒绝它”；因为 $i^*$ 是随机的，FWER 的定义必须覆盖“选中的恰好是一个真原假设”的所有情形。

> **关键区别**：在固定单假设试验中，FWER 就是 Ⅰ 类错误率；在这里，$i^*$ 是数据决定的随机下标，所以“选中的治疗无效却被宣布有效”是一个**家族层面**的错误事件。第 25 章的 CTP 正是为这种事件设计的。

### 26.2.2 把 ASD 装进第 25 章的框架

把Ⅱ 期看作阶段 $1$、Ⅲ 期看作阶段 $2$，这就是 $K=2$ 的自适应多重检验：
- 阶段 1 有 $p$ 个元素假设 $H_1,\ldots,H_p$，以及所有交集 $H_J=\bigcap_{j\in J}H_j$；
- 阶段 1 结束后，只保留 $H_{i^*}$，其余假设被“丢弃”（第 25 讲 §25.5）；
- 阶段 2 只对 $H_{i^*}$ 收集新数据。

按第 25 讲的“丢弃”框架，保留下来的假设只有 $H_{i^*}$，因此需要检验的交集假设是
$$
H_J=\bigcap_{j\in J}H_j,\qquad J\subseteq\{1,\ldots,p\},\quad i^*\in J.
$$
注意 $J$ 必须包含 $i^*$；不含 $i^*$ 的交集在丢弃后不再相关。

对每个这样的 $J$：

1. 用阶段 1 数据构造交集 P 值 $P_J^{(1)}$；
2. 阶段 2 没有其他治疗的信息，所以直接令 $P_J^{(2)}=P_{i^*}^{(2)}$，其中 $P_{i^*}^{(2)}$ 是Ⅲ 期数据对 $H_{i^*}$ 的 P 值；
3. 用组合检验把 $P_J^{(1)}$ 与 $P_J^{(2)}$ 合成 $C_J$；
4. 闭合程序：**只有当所有含 $i^*$ 的 $J$ 都在水平 $\alpha$ 下拒绝 $H_J$ 时，才拒绝 $H_{i^*}$**。

> **为什么可以对所有 $J$ 用同一个 $P_{i^*}^{(2)}$？** 因为Ⅲ 期只观测了 $i^*$ 与对照；在 $H_J$（它蕴含 $H_{i^*}$）下，$P_{i^*}^{(2)}$ 是有效的阶段 2 P 值。对不同的 $J$，阶段 2 的数据和检验统计量完全相同，所以 P 值也相同。

### 26.2.3 阶段 1 的交集检验：Bonferroni、Simes、Dunnett

设 $H_J$ 是 $m=|J|$ 个元素假设的交集，把这 $m$ 个假设的 P 值排序为
$$
P_{(1)}^{(1)}\le P_{(2)}^{(1)}\le\cdots\le P_{(m)}^{(1)}.
$$

**Bonferroni**：
$$
P_J^{(1)}=mP_{(1)}^{(1)}.
$$
它对任意依赖都有效，但保守。

**Simes**：
$$
P_J^{(1)}=\min_{i=1,\ldots,m}\frac{mP_{(i)}^{(1)}}{i}.
$$
Simes 在**正依赖**下有效。这里各个治疗都与同一对照比较，$\hat\theta_{1,i}$ 之间存在正相关（等样本量时相关系数 $0.5$），所以原书说可以使用 Simes。严格地说，Simes 需要“正依赖/TP2”一类条件；共同对照的正态模型满足这个条件。不能论证正依赖时，应退回 Bonferroni 或 Dunnett。

**Dunnett**：
$$
P_J^{(1)}=\Pr\left\{\max_{i\in J}Z_i^{(1)}\ge\max_{i\in J}z_i^{(1)}\right\},
$$
其中 $z_i^{(1)}$ 是观测值，概率在 $\theta_i=0$（$i\in J$）下计算。等样本量、方差已知时，
$$
(Z_i^{(1)})_{i\in J}\sim N(0,\Sigma),\qquad \Sigma_{ii}=1,\quad \Sigma_{ii'}=0.5\ (i\ne i').
$$
记这个上尾概率为
$$
P_D(m,0.5,c)=\Pr\left\{\max_{1\le j\le m}Z_j\ge c\right\},
\qquad Z\sim N(0,\Sigma),\ \operatorname{Corr}(Z_j,Z_{j'})=0.5.
$$
它可以用一维积分计算：
$$
P_D(m,0.5,c)=1-\int_{-\infty}^{\infty}\phi(u)\,
\Phi\left(\frac{c-\sqrt{0.5}\,u}{\sqrt{0.5}}\right)^m du.
$$
这个积分是本章所有 Dunnett 计算的引擎；`code/chapter-26.R` 用 `integrate` 实现，精度到 $10^{-10}$。

> **教学补充**：为什么相关系数是 $0.5$？设每个治疗组与对照各 $n$ 人，方差 $\sigma^2$。$\hat\theta_i=\bar X_i-\bar X_0$，所以
> $$
> \operatorname{Var}(\hat\theta_i)=\frac{2\sigma^2}{n},\qquad
> \operatorname{Cov}(\hat\theta_i,\hat\theta_{i'})=\operatorname{Var}(\bar X_0)=\frac{\sigma^2}{n},
> $$
> 相关系数 $=(\sigma^2/n)/(2\sigma^2/n)=0.5$。样本量不等时相关系数不是 $0.5$，但 Dunnett 的思想不变，只是积分里的相关矩阵要换。

### 26.2.4 关键简化：只需带一个“校正后的阶段 1 P 值”

对固定的 $J$，组合检验（反卡方或加权反正态）的合并 P 值随 $P_J^{(1)}$ 单调递增：$P_J^{(1)}$ 越大，证据越弱，合并 P 值越大。因此，在所有这些 $J$ 中，**最大的合并 P 值**来自**最大的 $P_J^{(1)}$**。闭合程序要求所有 $J$ 都拒绝，等价于要求这个最大的合并 P 值 $\le\alpha$。

定义**阶段 1 校正后 P 值**（adjusted stage 1 P-value）：
$$
P_{\max}^{(1)}=\max_{J\ni i^*}P_J^{(1)}.
$$
最终检验只需要把 $P_{\max}^{(1)}$ 与 $P_{i^*}^{(2)}$ 组合起来。这是一个巨大的简化：不管 $p$ 有多大，Ⅱ 期数据进入最终检验时只通过一个数。

> **但要注意**：这个简化依赖于“只有一个治疗进入 Ⅲ 期”。如果有多个治疗被带入 Ⅲ 期，阶段 2 的交集 P 值不再都等于同一个 $P_{i^*}^{(2)}$，就不能只用一个 $P_{\max}^{(1)}$；§26.6.3 会给出多治疗情形的公式。

**怎么求 $P_{\max}^{(1)}$？** 不能无脑取“全集”：
- **Dunnett**：$P_D(m,0.5,\max z)$ 对 $J$ 单调不减——增加一个假设，要么最大值不变、维数增加，要么最大值增加；两种情况下上尾概率都增加。所以最大值在全集 $J=\{1,\ldots,p\}$。
- **Simes**：不单调。增加一个 P 值很小的假设，可能让 Simes 统计量变小（证据更强），所以最大值可能在一个**真子集**上。
- **Bonferroni**：也不单调。增加一个 P 值极小的假设，可能让 $mP_{(1)}$ 变小。

因此，用 Simes 或 Bonferroni 时必须枚举所有含 $i^*$ 的子集（或使用等价的算法）；用 Dunnett 时只需算全集。表 26.1 的例子会展示这个差别。

### 26.2.5 交互图：哪个子集最难拒绝？

<script src="assets/ch26-data.js"></script>

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 26.1　阶段 1 的交集 P 值：哪个子集最难拒绝？</p>
    <p class="viz-sub">数据为原书表 26.1 的 Phase II 结果（$i^*=4$，原书数据）。勾选进入 $J$ 的治疗，比较 Bonferroni、Simes 与 Dunnett；柱形图给出所有含 4 的子集，虚线为 $\alpha=0.025$。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label>交集 $J$（必须含治疗 4）</label>
        <div id="ch26-j" style="display:flex;flex-wrap:wrap;gap:6px 0;margin-top:6px"></div>
      </div>
      <div class="ctl">
        <label for="ch26-method">局部检验</label>
        <select id="ch26-method">
          <option value="simes">Simes</option>
          <option value="dunnett">Dunnett</option>
          <option value="bonf">Bonferroni</option>
        </select>
      </div>
    </div>
    <div id="ch26-fig1"></div>
    <div class="viz-readout" id="ch26-read1"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>最大值</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>当前 $J$</span>
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.45"></span>其他子集</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch26-fig1");
    var chips = document.getElementById("ch26-j");
    var methodSel = document.getElementById("ch26-method");
    if (!host || !chips || !methodSel || !window.Sequential || !window.CH26) return;
    var D = window.CH26, Chart = window.Sequential.Chart, pnorm = window.Sequential.pnorm;
    var state = { J: [1, 2, 3, 4], method: "simes" };
    var boxes = {};

    [1, 2, 3].forEach(function (j) {
      var lab = document.createElement("label");
      lab.style.cssText = "display:inline-flex;align-items:center;gap:4px;margin-right:14px;font-size:13px";
      var cb = document.createElement("input");
      cb.type = "checkbox"; cb.checked = true; cb.value = String(j);
      cb.addEventListener("change", function () {
        state.J = [1, 2, 3].filter(function (k) { return boxes[k].checked; })
          .concat([4]).sort(function (a, b) { return a - b; });
        draw();
      });
      boxes[j] = cb;
      lab.appendChild(cb);
      lab.appendChild(document.createTextNode("治疗 " + j));
      chips.appendChild(lab);
    });
    var lab4 = document.createElement("label");
    lab4.style.cssText = "display:inline-flex;align-items:center;gap:4px;font-size:13px;opacity:.7";
    var cb4 = document.createElement("input");
    cb4.type = "checkbox"; cb4.checked = true; cb4.disabled = true;
    lab4.appendChild(cb4);
    lab4.appendChild(document.createTextNode("治疗 4（已选）"));
    chips.appendChild(lab4);
    methodSel.addEventListener("change", function () {
      state.method = methodSel.value;
      draw();
    });

    function pdEq(k, c) {
      if (k === 1) return 1 - pnorm(c);
      var rho = 0.5, s = Math.sqrt(1 - rho);
      var n = 400, a = -8, b = 8, h = (b - a) / n, sum = 0;
      for (var i = 0; i <= n; i++) {
        var u = a + i * h;
        var w = (i === 0 || i === n) ? 1 : (i % 2 ? 4 : 2);
        sum += w * Math.exp(-0.5 * u * u) / Math.sqrt(2 * Math.PI) *
          Math.pow(pnorm((c - Math.sqrt(rho) * u) / s), k);
      }
      return 1 - sum * h / 3;
    }

    function simes(ps) {
      var s = ps.slice().sort(function (a, b) { return a - b; });
      var m = s.length, best = 1;
      for (var i = 0; i < m; i++) {
        best = Math.min(best, m * s[i] / (i + 1));
      }
      return best;
    }

    function values(J) {
      var ps = J.map(function (j) { return D.p[j - 1]; });
      var zs = J.map(function (j) { return D.z[j - 1]; });
      return {
        bonf: J.length * Math.min.apply(null, ps),
        simes: simes(ps),
        dunnett: pdEq(J.length, Math.max.apply(null, zs))
      };
    }

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var cur = values(state.J);
      var method = state.method;
      var allVals = D.subsets.map(function (s) { return s[method]; });
      var maxVal = Math.max.apply(null, allVals);
      var chart = new Chart(host, {
        height: 300,
        margin: { top: 16, right: 20, bottom: 44, left: 78 },
        xLabel: "含治疗 4 的子集（省略花括号与逗号）",
        yLabel: "交集 P 值",
        xDomain: [-0.5, 7.5], yDomain: [0, 0.13],
        xTickValues: D.subsets.map(function (_, i) { return i; }),
        xFormat: function (v) {
          var s = D.subsets[Math.round(v)];
          return s ? s.label.replace(/[{},]/g, "") : "";
        },
        yTicks: 6,
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0, 7], [0, 0.13]).axes();
      chart.hline(0.025);
      D.subsets.forEach(function (s, i) {
        var v = s[method];
        var isMax = Math.abs(v - maxVal) < 1e-12;
        var isCur = s.J.join(",") === state.J.join(",");
        var color = isMax ? "var(--series-2)" : (isCur ? "var(--accent)" : "var(--series-1)");
        chart.rect(i - 0.33, 0, 0.66, v, { color: color, opacity: isCur ? 0.95 : 0.45 });
        chart.label(i, v + 0.004, v.toFixed(3), { anchor: "middle", color: "var(--ink-2)" });
      });
      var maxS = D.subsets.reduce(function (a, b) { return a[method] >= b[method] ? a : b; });
      document.getElementById("ch26-read1").innerHTML =
        "当前 J={" + state.J.join(",") + "}（m=" + state.J.length + "）：" +
        "Bonferroni " + cur.bonf.toFixed(3) + "；Simes " + cur.simes.toFixed(3) +
        "；Dunnett " + cur.dunnett.toFixed(3) + "。<br>" +
        "方法 " + (method === "simes" ? "Simes" : method === "dunnett" ? "Dunnett" : "Bonferroni") +
        " 下最大值 " + maxS[method].toFixed(3) +
        "，出现在 J={" + maxS.J.join(",") + "}。";
    }
    draw();
  }
  (window.__viz = window.__viz || []).push(function () {
    if (!window.Sequential || !window.CH26) return;
    init();
  });
})();
</script>
```

**读图提示**：
- 先把方法切到 Simes，观察最大值出现在 $\{1,3,4\}$，而不是全集；再把治疗 2 勾掉/勾上，看 Simes 值怎么变。
- 切到 Dunnett，最大值移到全集 $\{1,2,3,4\}$；这是因为增加比较数会抬高临界值。
- 切到 Bonferroni，比较它与 Simes 的差距；Bonferroni 通常更保守，但在某些子集上也可能被一个极小的 P 值拉低。

### 26.2.6 表 26.1：一个完整的算例

原书表 26.1（印刷页 479）给出Ⅱ 期与 Ⅲ 期的汇总：

| | 对照 | 治疗 1 | 治疗 2 | 治疗 3 | 治疗 4 |
|---|---:|---:|---:|---:|---:|
| **Ⅱ 期** $n$ | 100 | 100 | 100 | 100 | 100 |
| $P_j^{(1)}$ | — | 0.20 | 0.04 | 0.05 | 0.03 |
| $Z_j^{(1)}$ | — | 0.84 | 1.75 | 1.64 | 1.88 |
| **Ⅲ 期** $n$ | 500 | — | — | — | 500 |
| $P_j^{(2)}$ | — | — | — | — | 0.04 |
| $Z_j^{(2)}$ | — | — | — | — | 1.75 |

$Z_j^{(k)}=\Phi^{-1}(1-P_j^{(k)})$。Ⅱ 期每组 100 人，Ⅲ 期治疗 4 与对照各 500 人；$\alpha=0.025$（单侧）。

**阶段 1 的交集 P 值**：含 $i^*=4$ 的子集有 8 个。表 26.2 给出三种局部检验的结果（Bonferroni、Simes、Dunnett）。

| $J$ | $m$ | Bonferroni | Simes | Dunnett |
|---|---:|---:|---:|---:|
| $\{4\}$ | 1 | 0.030 | 0.030 | 0.030 |
| $\{1,4\}$ | 2 | 0.060 | 0.060 | 0.054 |
| $\{2,4\}$ | 2 | 0.060 | 0.040 | 0.054 |
| $\{3,4\}$ | 2 | 0.060 | 0.050 | 0.054 |
| $\{1,2,4\}$ | 3 | 0.090 | 0.060 | 0.074 |
| $\{1,3,4\}$ | 3 | 0.090 | **0.075** | 0.074 |
| $\{2,3,4\}$ | 3 | 0.090 | 0.050 | 0.074 |
| $\{1,2,3,4\}$ | 4 | 0.120 | 0.067 | **0.092** |

> **表 26.2 来源**：P/Z 值取自原书表 26.1；Bonferroni/Simes/Dunnett 的数值由 `code/chapter-26.R` 复算。Dunnett 用 $P_D(m,0.5,\max z)$ 的一维积分，Simes 用 $\min mP_{(i)}/i$。

三个关键观察：

**观察 1：Simes 的最大值在 $\{1,3,4\}$，不是全集。** 计算：
$$
\{1,3,4\}:\quad \min\left(\frac{3(0.03)}{1},\frac{3(0.05)}{2},\frac{3(0.20)}{3}\right)
=\min(0.09,0.075,0.20)=0.075.
$$
全集 $\{1,2,3,4\}$ 的 Simes 值是 $0.067$，更小；因为加入治疗 2（$P=0.04$）让交集更容易被拒绝。Simes 的“最大值”因此必须枚举子集。

**观察 2：Dunnett 的最大值在全集，等于 $0.092$。** 因为 $Z_4=1.88$ 是最大 Z，增加比较数只会抬高“最大值超过 $1.88$”的概率。原书用 R 包 `DunnettTest` 算得 $0.092$；本讲的一维积分得 $0.091811$，四舍五入一致。

**观察 3：Bonferroni 的最大值也在全集（本例）**，等于 $0.120$。它比 Simes/Dunnett 保守；原因是 Bonferroni 只用最小的 P 值乘以 $m$，没有利用“最大值”的联合分布。

**组合阶段**：把 $P_{\max}^{(1)}$ 与 $P_4^{(2)}=0.04$ 组合。权重按两阶段样本量的平方根：
$$
w_1=\sqrt{\frac{100}{600}}=0.4082,\qquad
w_2=\sqrt{\frac{500}{600}}=0.9129,\qquad
w_1^2+w_2^2=1.
$$

| 阶段 1 方法 | $P_{\max}^{(1)}$ | 反卡方统计量 | 反卡方 P 值 | 加权反正态 $Z$ | 加权反正态 P 值 |
|---|---:|---:|---:|---:|---:|
| Simes | 0.075 | 11.618 | 0.0204 | 2.186 | 0.0144 |
| Dunnett | 0.092 | 11.214 | 0.0243 | 2.141 | 0.0161 |

反卡方：$-2\log(P_{\max}^{(1)}\times0.04)$，与 $\chi^2_4$ 比较。加权反正态：$0.4082\,\Phi^{-1}(1-P_{\max}^{(1)})+0.9129\,\Phi^{-1}(0.96)$，与 $1.96$ 比较。

**结论**：四种组合都在 $\alpha=0.025$ 下拒绝 $H_4$。但**单用 Ⅲ 期数据不拒绝**，因为 $P_4^{(2)}=0.04>0.025$。这正是无缝设计的价值：Ⅱ 期的信息把“边缘不显著”的 Ⅲ 期结果推过了线。

> **作者观点**：原书强调，这个例子中不同选择得出相同结论，但**一般情形未必**。选择哪种交集检验、哪种组合检验，会影响效率；§26.4 会给出模拟比较。

### 26.2.7 交互图：组合检验的拒绝边界

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 26.2　反卡方与加权反正态的拒绝边界</p>
    <p class="viz-sub">横轴为阶段 1 校正后 P 值，纵轴为阶段 2 P 值；曲线下方为拒绝域。默认点是表 26.1 的两种分析（Simes 0.075 与 Dunnett 0.092，阶段 2 均为 0.04）。数据为原书表 26.1，曲线由公式计算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch26-p1">阶段 1 P 值 <output id="ch26-p1o">0.075</output></label>
        <input type="range" id="ch26-p1" min="0.01" max="0.2" step="0.001" value="0.075">
      </div>
      <div class="ctl">
        <label for="ch26-p2">阶段 2 P 值 <output id="ch26-p2o">0.040</output></label>
        <input type="range" id="ch26-p2" min="0.005" max="0.1" step="0.001" value="0.04">
      </div>
      <div class="ctl">
        <label for="ch26-w1">权重 $w_1$ <output id="ch26-w1o">0.408</output></label>
        <input type="range" id="ch26-w1" min="0.2" max="0.8" step="0.0001" value="0.4082">
      </div>
    </div>
    <div id="ch26-fig2"></div>
    <div class="viz-readout" id="ch26-read2"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>反卡方（等权）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>加权反正态</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>表 26.1 的两个点</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch26-fig2");
    var s1 = document.getElementById("ch26-p1");
    var s2 = document.getElementById("ch26-p2");
    var sw = document.getElementById("ch26-w1");
    if (!host || !s1 || !s2 || !sw || !window.Sequential || !window.CH26) return;
    var D = window.CH26, Chart = window.Sequential.Chart;
    var pnorm = window.Sequential.pnorm, qnorm = window.Sequential.qnorm;

    function chiSurv4(x) { return Math.exp(-x / 2) * (1 + x / 2); }

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var p1 = +s1.value, p2 = +s2.value, w1 = +sw.value, w2 = Math.sqrt(1 - w1 * w1);
      document.getElementById("ch26-p1o").textContent = p1.toFixed(3);
      document.getElementById("ch26-p2o").textContent = p2.toFixed(3);
      document.getElementById("ch26-w1o").textContent = w1.toFixed(4);

      var chart = new Chart(host, {
        height: 300,
        margin: { top: 16, right: 20, bottom: 44, left: 78 },
        xLabel: "阶段 1 校正后 P 值",
        yLabel: "阶段 2 P 值",
        xDomain: [0, 0.2], yDomain: [0, 0.1],
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(3); }
      });
      chart.setScales([0, 0.2], [0, 0.1]).axes();
      chart.hline(0.025, { label: "仅 III 期：0.025" });

      var invchi = D.curves.p1.map(function (x, i) {
        return [x, Math.min(0.15, D.curves.p2Invchi[i])];
      }).filter(function (p) { return p[1] <= 0.1; });
      var invnorm = D.curves.p1.map(function (x) {
        return [x, 1 - pnorm((qnorm(0.975) - w1 * qnorm(1 - x)) / w2)];
      }).filter(function (p) { return p[1] >= 0 && p[1] <= 0.1; });

      chart.line(invchi, { color: "var(--series-1)", width: 2.5 });
      chart.line(invnorm, { color: "var(--series-2)", width: 2.5 });
      chart.dots([[0.075, 0.04], [0.092, 0.04]], { color: "var(--series-3)", r: 5 });
      chart.label(0.075, 0.04, "Simes 0.075", { dx: -8, dy: -12, anchor: "end", color: "var(--series-3)" });
      chart.label(0.092, 0.04, "Dunnett 0.092", { dx: 8, dy: 14, color: "var(--series-3)" });

      var stat = -2 * Math.log(p1 * p2);
      var pchi = chiSurv4(stat);
      var Z = w1 * qnorm(1 - p1) + w2 * qnorm(1 - p2);
      var pinv = 1 - pnorm(Z);
      document.getElementById("ch26-read2").innerHTML =
        "反卡方：统计量 " + stat.toFixed(3) + "，P=" + pchi.toFixed(4) + "；" +
        "加权反正态：Z=" + Z.toFixed(3) + "，P=" + pinv.toFixed(4) + "。<br>" +
        "在 α=0.025 下：" +
        (pchi <= 0.025 ? "反卡方拒绝" : "反卡方不拒绝") + "；" +
        (pinv <= 0.025 ? "反正态拒绝" : "反正态不拒绝") + "。";
    }
    [s1, s2, sw].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(function () {
    if (!window.Sequential || !window.CH26) return;
    init();
  });
})();
</script>
```

**读图提示**：
- 默认 Simes 点 $(0.075,0.04)$ 在两条曲线下方，两种方法都拒绝；Dunnett 点 $(0.092,0.04)$ 更靠右，反卡方几乎压线（$P=0.0243$），反正态仍有余量（$0.0161$）。
- 把 $w_1$ 调大（更重视 Ⅱ 期），反正态曲线会怎么移动？在 $P_{\max}^{(1)}$ 较小时，更大的 $w_1$ 通常让拒绝更容易；但当 $P_{\max}^{(1)}$ 较大时，过大的 $w_1$ 也可能拖累。
- 把阶段 2 P 值调到 $0.025$ 以下，反卡方和反正态都更容易拒绝；这说明“仅 Ⅲ 期显著”时，无缝设计至少不会更差（但多重性校正仍可能让它更保守）。

---

## 26.3 TSE 设计：更早的两阶段方案

### 26.3.1 设计

Thall, Simon & Ellenberg (1988)（下文简称 TSE）提出一个更早的两阶段设计。Jennison & Turnbull (2007) 把它用在正态应答的例子上。设定：
- Ⅱ 期：对照与 $p$ 个试验治疗各 $n_1$ 人，得到 $\hat\theta_{1,i}=\hat\mu_{1,i}-\hat\mu_{1,0}$；
- 若表现最好的治疗的 $\hat\theta_{1,i^*}$ 足够大，进入 Ⅲ 期；
- Ⅲ 期：只对 $i^*$ 与对照各取 $n_2$ 人，得到 $\hat\theta_{2,i^*}$。

给定常数 $C_1,C_2$：

$$
\begin{cases}
\hat\theta_{1,i^*}<C_1: & \text{停止，接受全局零假设 }H_0:\theta_1\le0,\ldots,\theta_p\le0;\\[2pt]
\hat\theta_{1,i^*}\ge C_1: & \text{选定 }i^*,\ \text{进入 Ⅲ 期}.
\end{cases}
$$

Ⅲ 期结束后，构造**合并估计**
$$
T_{i^*}=\frac{n_1\hat\theta_{1,i^*}+n_2\hat\theta_{2,i^*}}{n_1+n_2},
\tag{26.1}
$$
并规定：
$$
\begin{cases}
T_{i^*}<C_2: & \text{接受 }H_0:\theta_{i^*}\le0;\\
T_{i^*}\ge C_2: & \text{拒绝 }H_0,\ \text{结论 }\theta_{i^*}>0.
\end{cases}
$$

> **注意**：$T_{i^*}$ 是两阶段数据的简单合并均值，不是“先算两个 Z 再加权”的反正态统计量。它的方差在零假设下是
> $$
> \operatorname{Var}(T_{i^*})=\frac{2\sigma^2}{n_1+n_2},
> $$
> 所以“有效边界”可以写成 $C_2/\sqrt{2\sigma^2/(n_1+n_2)}$。
>
> **“接受”是操作性的。** 原文说 $T_{i^*}<C_2$ 时“接受 $H_0$”，意思是**不拒绝**，不是逻辑上证明了 $\theta_{i^*}\le0$。$H_0$ 是复合假设，试验只能控制“错误拒绝”的概率，不能把“不拒绝”变成“接受为真”。报告时应写“未发现显著优效”，而不是“证明无效”。

### 26.3.2 Ⅰ 类错误、功效与最不利配置

TSE 把“治疗 $i^*$ 被选中”定义为：Ⅱ 期选它，且最终拒绝 $H_{i^*}$。Ⅰ 类错误率是
$$
\max_{\theta_1\le0,\ldots,\theta_p\le0}\Pr_\theta\{\text{任一试验治疗被选中}\},
$$
TSE 指出最大值在 $\theta_1=\cdots=\theta_p=0$ 处取得。

功效的定义更细：设定 $0<\delta_1<\delta_2$，$\delta_1$ 是“边缘效应”，$\delta_2$ 是“临床显著效应”；若 $\theta_i\ge\delta_2$，称治疗 $i$ “可接受”。功效是
$$
\Pr_\theta\{\text{一个可接受的治疗被选中}\}.
$$
要求：对所有“至少有一个可接受治疗、且没有 $\theta_i$ 落在 $(\delta_1,\delta_2)$ 内”的 $\theta$，功效至少 $1-\beta$。TSE 证明最小功效出现在**最不利配置**
$$
\theta^*=(\delta_1,\ldots,\delta_1,\delta_2),
$$
即只有一个治疗达到 $\delta_2$，其余都在 $\delta_1$。这个配置是 TSE 设计样本量与临界值的校准点。

原书图 26.1（印刷页 481）画的就是这个配置：一个“可接受”治疗，其余在边缘。图形本身是概念示意，没有数值；本讲不复制，只复述其含义。

### 26.3.3 TSE 是一个闭合检验程序

TSE 原始论文没有讨论 FWER；Jennison & Turnbull (2006d) 证明它控制 FWER $\alpha$，并把它写成闭合检验程序。证明思路：
1. 在全局零假设 $\theta=(0,\ldots,0)$ 下，Ⅰ 类错误率正好是 $\alpha$（由 $C_2$ 的校准）。
2. 把某些 $\theta_i$ 降到 $0$ 以下，会降低“被选中”的概率；
3. 把另一些 $\theta_i$ 升到 $0$ 以上，会减少“真原假设”的个数，从而降低 FWER。

因此最大值在全局零假设处，FWER $\le\alpha$。

如果选中的总是 $\hat\theta_{1,i}$ 最大的治疗，TSE 程序**恰好**就是某个 CTP；如果选中的不是最大（例如因安全性选了第二名），TSE 仍然控制 FWER，但会保守。原书指出，Jennison–Turnbull 的 CTP 表述可能给出更低的 $T_{i^*}$ 临界值，从而在保护 FWER 的同时提高拒绝概率。

> **教学补充**：TSE 的“保守”来自它没有利用“选中非最大”这一事件的信息。CTP 通过交集假设的局部检验，能把“为什么选它”纳入校准；这就是为什么同一份数据下，CTP 的边界可能略低。

### 26.3.4 表 26.1 的 TSE 计算

设 $\sigma^2=12.5$，$n_1=100$，$n_2=500$，取 $C_1=0$。$C_2$ 由
$$
\Pr_\theta\{\hat\theta_{1,i^*}>0,\ T_{i^*}>C_2\}=0.025
\qquad(\theta=(0,0,0,0))
\tag{26.2}
$$
确定。计算时先对对照均值 $\hat\mu_0$ 条件化；给定 $\hat\mu_0$ 后，$\hat\theta_{1,i}=\hat\mu_{1,i}-\hat\mu_0$ 条件独立。一维积分给出
$$
C_2=0.449135\ldots\approx0.449.
$$

观测数据：
$$
\hat\theta_{1,4}=Z_4^{(1)}\sqrt{\frac{2\sigma^2}{n_1}}
=1.88\times0.5=0.940,
$$
$$
\hat\theta_{2,4}=Z_4^{(2)}\sqrt{\frac{2\sigma^2}{n_2}}
=1.75\times0.2236=0.391.
$$
于是
$$
T_4=\frac{100(0.940)+500(0.391)}{600}=0.483>0.449,
$$
拒绝 $H_4$。

把 $T_4$ 标准化：
$$
\frac{T_4}{\sqrt{2\sigma^2/600}}=\frac{0.483}{0.2041}=2.366,
$$
而有效边界
$$
\frac{C_2}{\sqrt{2\sigma^2/600}}=\frac{0.449}{0.2041}=2.200.
$$
也就是说，选择偏倚把门槛从 $1.960$ 抬到了 $2.200$——多付了约 $0.24$ 个 $Z$ 单位的“选择税”。观测的 $2.366$ 仍然过线，所以拒绝。

> **原书数字**：$C_2=0.449$、$T=0.483$、合并 $Z=2.365$、有效边界 $2.200$。本讲复算为 $C_2=0.449135$、$T=0.482954$、$Z=2.365981$、边界 $2.200303$；差异来自四舍五入。

### 26.3.5 交互图：TSE、CTP 与“仅 Ⅲ 期”各需要多大的 Ⅲ 期 Z？

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 26.3　给定 Ⅱ 期 Z，Ⅲ 期还需要多大？</p>
    <p class="viz-sub">曲线为拒绝所需的阶段 2 Z 下限；设计为 $n_1=100$、$n_2=500$、$\sigma^2=12.5$、$p=4$、$\alpha=0.025$。TSE 用 $C_2=0.449$；CTP 用加权反正态 + Dunnett；仅 Ⅲ 期为 $1.960$。数据为原书表 26.1 的设计参数，曲线由公式计算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch26-z1">观察到的阶段 1 $Z_4$ <output id="ch26-z1o">1.88</output></label>
        <input type="range" id="ch26-z1" min="0.2" max="3" step="0.01" value="1.88">
      </div>
      <div class="ctl">
        <label for="ch26-z2">观察到的阶段 2 $Z_4$ <output id="ch26-z2o">1.75</output></label>
        <input type="range" id="ch26-z2" min="0" max="3" step="0.01" value="1.75">
      </div>
    </div>
    <div id="ch26-fig3"></div>
    <div class="viz-readout" id="ch26-read3"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>TSE</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>CTP：加权反正态 + Dunnett</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>仅 Ⅲ 期（$Z\ge1.96$）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch26-fig3");
    var s1 = document.getElementById("ch26-z1");
    var s2 = document.getElementById("ch26-z2");
    if (!host || !s1 || !s2 || !window.Sequential || !window.CH26) return;
    var D = window.CH26, Chart = window.Sequential.Chart;

    function interp(xs, ys, x) {
      if (x <= xs[0]) return ys[0];
      if (x >= xs[xs.length - 1]) return ys[ys.length - 1];
      for (var i = 1; i < xs.length; i++) {
        if (x <= xs[i]) {
          var t = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
          return ys[i - 1] + t * (ys[i] - ys[i - 1]);
        }
      }
      return ys[ys.length - 1];
    }

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var z1 = +s1.value, z2 = +s2.value;
      document.getElementById("ch26-z1o").textContent = z1.toFixed(2);
      document.getElementById("ch26-z2o").textContent = z2.toFixed(2);

      var chart = new Chart(host, {
        height: 320,
        margin: { top: 16, right: 20, bottom: 44, left: 78 },
        xLabel: "阶段 1 的 Z₄",
        yLabel: "拒绝所需的阶段 2 Z₄",
        xDomain: [0, 3], yDomain: [0, 3.2],
        xTicks: 6, yTicks: 6,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([0, 3], [0, 3.2]).axes();

      var tse = D.curves.z1.map(function (x, i) { return [x, D.curves.z2Tse[i]]; });
      var ctp = D.curves.z1.map(function (x, i) { return [x, D.curves.z2Ctp[i]]; });
      var naive = [[0, 1.96], [3, 1.96]];
      chart.line(tse, { color: "var(--series-1)", width: 2.5 });
      chart.line(ctp, { color: "var(--series-2)", width: 2.5 });
      chart.line(naive, { color: "var(--series-3)", width: 2, dash: "5 4" });
      chart.vline(z1, { label: "Z₁=" + z1.toFixed(2) });
      chart.hline(z2, { label: "Z₂=" + z2.toFixed(2) });
      chart.dots([[1.88, 1.75]], { color: "var(--ink-3)", r: 4 });

      var reqT = interp(D.curves.z1, D.curves.z2Tse, z1);
      var reqC = interp(D.curves.z1, D.curves.z2Ctp, z1);
      document.getElementById("ch26-read3").innerHTML =
        "在 Z₁=" + z1.toFixed(2) + " 处：TSE 需要 Z₂≥" + reqT.toFixed(3) +
        "；CTP 需要 Z₂≥" + reqC.toFixed(3) + "；仅 Ⅲ 期需要 Z₂≥1.960。<br>" +
        "当前 Z₂=" + z2.toFixed(2) + "：" +
        (z2 >= reqT ? "TSE 拒绝" : "TSE 不拒绝") + "；" +
        (z2 >= reqC ? "CTP 拒绝" : "CTP 不拒绝") + "；" +
        (z2 >= 1.96 ? "仅 Ⅲ 期拒绝" : "仅 Ⅲ 期不拒绝") + "。";
    }
    [s1, s2].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(function () {
    if (!window.Sequential || !window.CH26) return;
    init();
  });
})();
</script>
```

**读图提示**：
- 把 $Z_1$ 拉到 $1.88$，三者的门槛分别约为 $1.57$（TSE）、$1.55$（CTP）、$1.96$（仅 Ⅲ 期）；观测 $Z_2=1.75$ 过前两条、不过最后一条。
- 在 $Z_1$ 较低时，CTP 的门槛可能高于 TSE；在 $Z_1$ 较高时反过来。两条曲线交叉，说明“哪个更优”取决于 Ⅱ 期证据的强度；这正是 §26.4 要用模拟比较的原因。
- 把 $Z_2$ 拉到 $1.96$ 以上，三者都拒绝；但仅 Ⅲ 期拒绝时，无缝设计也必须过自己的门槛，不能“白拿”Ⅱ 期数据。

### 26.3.6 其他两阶段与多阶段设计

原书 §26.3.2–26.3.3（印刷页 482–484）还列出几条相邻路线，它们与 TSE/CTP 共享“先选后证”的结构，但适应方式不同：

1. **Schaid, Wieand & Therneau (1990)**：生存终点；所有估计效应足够高的治疗都进入第二阶段；最终分析用 Bonferroni 控制 FWER。与 TSE 只选一个治疗不同，它允许**多个**治疗进入第二阶段。
2. **Stallard & Todd (2003)**：多阶段程序；第一阶段比较 $p$ 个治疗与对照，若最高估计超过阈值，相关治疗进入第二阶段；第二阶段有成组序贯停止规则，边界向上调整以计入第一阶段的选择偏倚。TSE 是“只有两个阶段”的特例。
3. **Stallard & Friede (2008)**：在多个阶段中逐步剔除治疗；若每个阶段纳入的治疗数预先指定，FWER 受控；模拟显示按观测数据剔除时通常保守。
4. **Koenig et al. (2008)**：用条件拒绝概率（第 23 讲 §23.6）+ Dunnett 交集检验；允许**多于一个**治疗进入第二阶段，且选择规则与第二阶段样本量不必预先完全指定。

这些设计的共同点是：**选择/剔除的动作必须被纳入 FWER 的校准**。区别在于：
- TSE 与 Stallard–Todd 用“合并估计 + 校正边界”；
- Schaid 用 Bonferroni；
- Koenig 用条件拒绝概率，允许更灵活的期中决策；
- Stallard–Friede 用多阶段剔除，适合治疗组很多、需要逐步精简的场景。

> **教学补充**：如果试验只需要“选一个治疗、不再改设计”，TSE 最简单；如果需要“选一个治疗、再改样本量/终点”，用 CTP + 加权反正态 + Dunnett；如果需要“多个治疗同时进入后期、边看边剔”，考虑 Stallard–Friede 或 Koenig。不要把不同结构的临界值混用。

## 26.4 效率比较：哪种组合最有力？

### 26.4.1 Jennison–Turnbull (2007) 的模拟

原书 §26.4（印刷页 483–485）报告了 Jennison & Turnbull (2007) 的模拟研究。设定：
- 4 个试验治疗 + 1 个对照；
- Ⅱ 期与 Ⅲ 期的样本量 $n_1,n_2$ 固定；
- 所有设计的 FWER 都是 $\alpha$；
- 真实效应向量取 $\theta=(0,0,0,\delta)$，即只有治疗 4 有效；
- 比较四种设计：

| 编号 | 设计 | 最终检验用什么 |
|---|---|---|
| (i) | TSE | 合并估计 $T_{i^*}$ |
| (ii) | CTP + 加权反正态 + Simes | Ⅱ 期 + Ⅲ 期 |
| (iii) | CTP + 反卡方 + Simes | Ⅱ 期 + Ⅲ 期 |
| (iv) | “传统”检验 | 仅 Ⅲ 期 |

**模拟结论**（作者报告，不是本讲复算）：
1. **(i) TSE 功效最高**；
2. **(ii) 加权反正态 + Simes 与 (iv) 仅 Ⅲ 期几乎一样**；
3. **(iii) 反卡方 + Simes 最低**；
4. 差异不小：在某些比较中，较差的设计需要把总样本量增加约 **5%** 才能追上较好设计的功效。

这个结果有点反直觉：无缝设计用了更多数据，怎么会不如“只用 Ⅲ 期”？原书的解释是：**Simes 的阶段 1 校正把Ⅱ 期数据压得太狠**，加上组合检验的权重，最终到手的增益被抵消了。这提醒我们：**不是“用了 Ⅱ 期数据”就一定更有效；怎么用、怎么校正，才是关键。**

### 26.4.2 Hampson–Jennison (2015)：Dunnett 救场

Hampson & Jennison (2015) 在同一例子上又加了两种方法：
- CTP + 加权反正态 + **Dunnett**；
- CTP + 反卡方 + **Dunnett**。

在多种 $\theta$ 配置下，他们发现：
- **加权反正态 + Dunnett 的 CTP 与 TSE 功效非常接近**；
- 对同一种组合检验，**Dunnett 的交集检验比 Simes 功效更高**；差异随 $\theta$ 的形式变化；
- 最高功效由两类方法取得：**TSE**，或 **加权反正态 + Dunnett 的 CTP**。

**为什么 Dunnett 比 Simes 好？** 原书给了一个深刻的解释。考虑备择假设
$$
\theta=(\gamma,\gamma,\gamma,1)\delta,\qquad \gamma<1.
$$
Hampson–Jennison 推导了在给定最终数据下，对“全局零假设 vs 这类备择”的最优检验。结果是：
- 当 $\gamma<0.5$ 时，最优规则对 $\hat\theta_{1,1},\hat\theta_{1,2},\hat\theta_{1,3},\hat\theta_{1,4}$ 做线性组合，且对三个较小的估计值配**负权重**；
- 当 $\gamma=0.5$ 时，三个较小值的权重为 $0$，TSE 在此最优。

负权重从哪来？因为四个治疗共用同一个对照。$\hat\theta_{1,i}$ 与 $\hat\theta_{1,i^*}$ 正相关：如果其他治疗看起来也不错，可能是因为**对照组的应答偏低**，而不是因为 $i^*$ 特别有效。因此，其他治疗的高的估计值，反而**削弱**了“$i^*$ 真的优于对照”的证据。

Simes 的做法恰恰相反：它把其他治疗的高估计值当作支持 $i^*$ 的证据（因为交集 $H_J$ 被更强的证据拒绝）。在 $\gamma<0.5$ 的配置下，这与最优规则的方向相反，所以 Simes 的表现较差。Dunnett 直接校准“最大 $Z$”的联合分布，不会把“别的治疗也高”误读成“$i^*$ 更好”。

> **教学补充**：这不是说 Simes 一无是处。Simes 在正依赖下有效，计算简单，某些配置下也不差；但在“共同对照 + 选择最大”的无缝设计里，它的方向可能与最优规则相反。原书的建议是：**没有自适应需求时用 TSE；需要期中改设计时用加权反正态 + Dunnett 的 CTP。**

### 26.4.3 Ⅱ 期数据的“面值”

Hampson–Jennison 还量化了Ⅱ 期数据的价值：他们计算“仅用 Ⅲ 期数据要达到同样功效，还需要多少 Ⅲ 期观测”。结论是：
> “……在很多情形下，治疗 $i^*$ 的阶段 1 数据，其价值大约只相当于阶段 2 观测值面值的 **50% 到 70%**。”

这个数字很有用：它告诉你，Ⅱ 期数据不是“白送”的；经过多重性校正和选择偏倚，它的有效信息量打了折。设计时不能把Ⅱ 期样本量简单地按 $1:1$ 折算成Ⅲ 期样本量。

### 26.4.4 两阶段样本量怎么分？

Hampson–Jennison 还讨论了固定总样本量如何在两阶段之间分配。结论是：**最优分配取决于未知的 $\theta$**，没有一种分配在所有情形下都接近理想。研究者的做法应该是：
1. 列出试验最可能出现的几种 $\theta$ 配置；
2. 对每种配置计算功效/期望样本量；
3. 选一个在这些配置上**平均表现最好**的分配，而不是赌某一个配置。

这与 §26.5 的短期终点问题、以及第 24 讲的样本量重估问题，是同一个决策逻辑：**设计不是找“普遍最优”，而是找“在你最关心的情形上不差”**。

### 26.4.5 效率排序的小结

| 设计 | 相对功效 | 适用场景 | 主要代价 |
|---|---|---|---|
| TSE | 最高（或接近最高） | 不需要期中改样本量/设计 | Ⅱ 期后设计固定；非最大选择时保守 |
| CTP + 加权反正态 + Dunnett | 与 TSE 接近 | 需要期中改样本量、终点、亚组 | 计算复杂；需预先固定权重 |
| CTP + 加权反正态 + Simes | 与仅 Ⅲ 期接近 | 想用 Simes 的简单性 | 可能把Ⅱ 期增益抵消 |
| CTP + 反卡方 + Simes | 最低 | 不推荐用于此场景 | 等权组合不适合 $n_2\gg n_1$ |
| 仅 Ⅲ 期 | 基准 | 操作性无缝、监管最熟悉 | 浪费Ⅱ 期信息；可能样本量不足 |

> **作者观点**：原书没有说“ASD 一定优于传统设计”。它说的是：**设计得好的 ASD（TSE 或加权反正态 + Dunnett）可以接近 TSE 的效率；设计得不好的 ASD（反卡方 + Simes）可能还不如传统设计。** 这就是为什么 §26.8 反复强调模拟与预先规划。

---

## 26.5 Ⅱ 期用短期终点：选择终点 ≠ 最终终点

### 26.5.1 问题

很多Ⅱ 期试验用**短期终点**（如 8 周功能量表改善、肿瘤应答），而Ⅲ 期用**长期终点**（如 2 年功能、总生存、无进展生存）。这类设计仍然可以做无缝，但统计上多了一层：**选择基于短期终点，确证基于长期终点**。

如果短期与长期终点相关，那么“选哪个治疗”这件事本身就携带了长期终点的信息；忽略这种相关，FWER 或功效都会出问题。原书 §26.5（印刷页 485–486）综述了三种进路。

### 26.5.2 Todd–Stallard (2005)

Todd & Stallard (2005) 扩展了 Stallard & Todd (2003)：
- Ⅱ 期后基于**短期终点**选择治疗；
- Ⅲ 期把患者随机分配到所选治疗与对照；
- **所有患者**的长期终点都被观测，包括那些接受了Ⅱ 期后被剔除的治疗的患者；
- Ⅲ 期使用成组序贯停止规则；
- 用短期与长期终点的**联合模型**，确保 FWER 在 $\alpha$ 下，并把“Ⅱ 期选最佳”的影响算进去。

关键点：即使某个治疗在Ⅱ 期后被剔除，继续治疗并观测其长期终点仍然有价值——它为联合模型提供了信息，也让“选择”这件事的可变性可以被建模。

### 26.5.3 Stallard (2010)

Stallard (2010) 提出一个类似设计，但选择依据是：
- **全部**Ⅱ 期受试者的短期终点；
- **部分**受试者的长期终点。

同样用联合模型保护 FWER。区别在于：选择时已经有一部分长期数据，信息更直接，但长期数据的缺失机制更复杂。

### 26.5.4 Friede et al. (2011)

Friede et al. (2011) 考虑一种更现实的情形：选定治疗后，**除所选治疗与对照的Ⅱ 期患者外，继续治疗其余Ⅱ 期患者不可行**。他们提出：
- 用闭合检验程序，把组合检验用于Ⅱ 期与Ⅲ 期队列的**长期终点**数据；
- 因为长期终点只对所选治疗与对照的Ⅱ 期受试者可得，Ⅱ 期的交集检验用 **Dunnett**；
- 计算Ⅲ 期的成组序贯边界时，**不需要**Ⅱ/Ⅲ 期数据的联合模型；
- 但设计选择（样本量、边界）用假定模型产生的**模拟**来评估。

Chataway et al. (2011) 描述的多发性硬化症治疗试验就采用了这类设计。

### 26.5.5 Kunz et al. (2015)：选哪种取决于效应大小

Kunz et al. (2015) 比较 Stallard (2010) 与 Friede et al. (2011)：
- 最优方法取决于**短期终点与长期终点上的治疗效应**；
- 若短期终点的效应**小于**长期终点的效应，那么在选治疗时拥有一些长期终点数据**特别有帮助**；
- 若短期效应更大或两者接近，短期终点可能已经够用。

但两个终点上的效应大小都是不确定的。因此，§26.4 末尾 Hampson–Jennison 的那句话在这里同样适用：**列出最可能的情形，选平均表现最好的设计。**

> **教学补充**：这类设计的核心不是“用哪个终点”，而是“**选择统计量与最终检验统计量的联合分布**”。只要你能写出联合模型（或通过 CTP 绕开它），FWER 就能控制；写不出，就别假装短期终点是长期终点的完美替身。

---

## 26.6 无缝试验之后的统计推断

### 26.6.1 点估计：赢家的诅咒

试验结束后，要报告的是**所选治疗**的效应 $\theta_{i^*}$。注意 $i^*$ 是随机下标，所以 $\theta_{i^*}$ 不是一个固定参数；估计量 $\hat\theta_{i^*}$ 的偏倚定义为
$$
\operatorname{Bias}=\mathbb E_\theta(\hat\theta_{i^*}-\theta_{i^*}).
$$
这个期望同时对“数据”和“选择”取。

**为什么 MLE 有偏？** 因为选择偏向“看起来好”的治疗。若真实效应都是 $0$，被选中的那个的估计值往往偏高——这就是**赢家的诅咒**（winner's curse）。原书引用 Shen (2001)：在二分类成功率差的情形，$p_{i^*}$ 的 MLE 偏倚可能相当显著；为防范高估，Shen 建议对合理的参数值计算**最大可能偏倚**，再从 MLE 中减去。这与 Whitehead (1986a) 在成组序贯后估计治疗效应的方法相似。

**主要估计量**：

| 方法 | 代表文献 | 思路 | 优点 | 代价 |
|---|---|---|---|---|
| 偏倚校正 | Shen (2001); Stallard & Todd (2005) | 估计最大/条件偏倚，从 MLE 减去 | 简单、可解释 | 可能过度校正 |
| UMVCUE | Cohen & Sackrowitz (1989); Bowden & Glimm (2008); Bretz, Koenig et al. (2009); Robertson et al. (2016a) | 在给定选择顺序 $Q$ 下求条件无偏、Rao–Blackwell 化 | 条件无偏 | MSE 可能较高；依赖正态/已知方差 |
| 条件矩 | Luo, Wu & Xiong (2010) | 二分类，条件矩估计 | 偏倚小、MSE 低于 Rao–Blackwell 化 | 依赖模型 |
| 收缩估计 | Carreras & Brannath (2013); Bowden, Brannath & Glimm (2014) | 经验贝叶斯/收缩 | MSE 更小 | 有偏；需要先验/调参 |
| 自助法 | Pickard & Chang (2014) | Bootstrap 偏倚调整 | 适用多种分布 | 计算量大；依赖重抽样方案 |
| 事件时间 | Brückner, Titman & Jaki (2017); Khan et al. (2023) | 比例风险下的对数风险比 | 覆盖生存终点 | 近似 UMVCUE；模型依赖 |

**Cohen–Sackrowitz 的 UMVCUE 直觉**：设第一阶段估计排序为 $\hat\mu_{(1)}>\cdots>\hat\mu_{(p)}$，$Q=(q_1,\ldots,q_p)$ 是产生这些估计的治疗下标。若已知 $Q$，则“被选中的是 $q_1$”这件事不再随机；用第二阶段数据对 $\mu_{q_1}$ 做估计是无偏的。Rao–Blackwell 化就是把“给定 $Q$ 的无偏估计”对 $Q$ 的条件分布平均，得到一致最小方差条件无偏估计（UMVCUE）。

> **教学补充**：UMVCUE 的“无偏”是**条件无偏**，不是无条件无偏；它依赖“给定选择顺序”的条件。实际报告中，条件无偏是否比 MSE 更重要，取决于你想回答的问题：确证性试验通常更在意“不要系统性高估”，所以 Khan et al. (2023) 推荐 UMVCUE 或类似的偏倚校正估计；但如果决策更在意预测误差，收缩估计可能更合适。

Kimani, Todd & Stallard (2013) 进一步考虑“试验可能因无效而提前停止”的情形：他们导出**以试验继续进入第二阶段为条件**的 UMVCUE，并用 Whitehead (1986a) 的方法构造另一个偏倚校正估计——从 MLE 中减去“给定进入第二阶段”的条件偏倚估计。这个细节很重要：如果分析条件在“试验没有因无效停止”上，估计量的性质会变；报告时要说明条件化的事件。

### 26.6.2 置信区间：三种思路

原书 §26.6.2（印刷页 487–488）综述了三类方法：

1. **Stallard & Todd (2005) 的同时置信区间**：为 $\theta_1,\ldots,\theta_p$ 构造一个精确的 $(1-\alpha)$ 置信区域。他们指定样本空间的一种排序（按终止分析、所选治疗最终统计量），对每个 $\theta_0$ 定义检验 $\theta=\theta_0$ 的 P 值，证明其在零下服从 $U(0,1)$；P 值落在 $(\alpha/2,1-\alpha/2)$ 的 $\theta_0$ 集合就是精确区域。问题：按定义，这个区域**总是无界的**。
2. **Posch et al. (2005)**：把 CTP 反演成置信区域；对 $\tilde\theta$ 定义 $H(\tilde\theta):\cap_i\theta_i\le\tilde\theta_i$，接受区域即置信区域。它与原多重检验程序相容，但取“最小矩形”后可能和部分检验决策不相容。
3. **Magirr et al. (2013)**：给出与 CTP 结果**保证相容**的置信区域；第 28 讲 §28.6.2 会在富集设计里进一步讨论。Bebu et al. (2013) 用条件似然；Kimani et al. (2014) 比较了多种方法。

**所选治疗的置信区间**更棘手。Stallard & Todd (2005) 提出两种做法：
- 把非所选治疗的效应固定为第一次分析时的估计值 → 区间**非常保守**；
- 把非所选治疗的效应设为 $0$ → 覆盖率在某些情形**低于**名义水平，且两端错误概率不等，下端点高于真值的概率可能明显大于 $\alpha/2$。

这就是为什么 §26.6.3 要专门构造一个**与检验相容**的上侧区间。

### 26.6.3 与检验相容的上侧置信区间

#### 构造

我们希望得到 $\theta_{i^*}$ 的 $(1-\alpha)$ 上侧区间 $(\theta_{L,i^*},\infty)$，定义性质是
$$
\Pr_\theta\{\theta_{i^*}\in(\theta_{L,i^*},\infty)\}\ge1-\alpha
\quad\text{对所有 }\theta,
\tag{26.3}
$$
其中 $\theta$ 固定，$i^*$ 与 $\theta_{L,i^*}$ 都是随机变量。

利用“置信区间 ↔ 假设检验族”的等价性。对每个 $i$ 与 $\tilde\theta_i\in\mathbb R$，定义
$$
H_i(\tilde\theta_i):\theta_i\le\tilde\theta_i,
\qquad i=1,\ldots,p.
\tag{26.4}
$$
对这族假设做 FWER $=\alpha$ 的闭合检验。若 $i^*$ 是Ⅱ 期选中的治疗，定义 $(\theta_{L,i^*},\infty)$ 为所有使 $H_{i^*}(\tilde\theta_{i^*})$ 在 CTP 中被**接受**的 $\tilde\theta_{i^*}$。若 $\theta_{i^*}\notin(\theta_{L,i^*},\infty)$，则 $H_{i^*}(\theta_{i^*})$ 必在 CTP 中被拒绝；这是一次家族层面错误，概率至多 $\alpha$。所以 (26.3) 成立。

#### 计算

设Ⅱ 期每个治疗与对照各 $n_1$ 人，Ⅲ 期所选治疗与对照各 $n_2$ 人，$\sigma^2$ 已知：
$$
\hat\theta_{1,j}\sim N\left(\theta_j,\frac{1}{\mathcal I^{(1)}}\right),\quad
\mathcal I^{(1)}=\frac{n_1}{2\sigma^2},
$$
$$
\hat\theta_{2,i^*}\sim N\left(\theta_{i^*},\frac{1}{\mathcal I^{(2)}}\right),\quad
\mathcal I^{(2)}=\frac{n_2}{2\sigma^2}.
$$
对每个 $j$ 与 $\tilde\theta_j$，定义
$$
Z_j^{(1)}(\tilde\theta_j)=(\hat\theta_{1,j}-\tilde\theta_j)\sqrt{\mathcal I^{(1)}}.
$$
在 $\theta_j=\tilde\theta_j$（$j\in J$）下，这些 $Z_j^{(1)}$ 是均值为 $0$、方差为 $1$、相关系数为 $0.5$ 的多元正态。于是交集假设
$$
H_J(\tilde\theta_J)=\bigcap_{j\in J}H_j(\tilde\theta_j)
$$
的 Dunnett P 值是
$$
P_D(k,0.5,\max_{j\in J}z_j^{(1)}(\tilde\theta_j)),
\qquad k=|J|.
$$

Ⅲ 期的 P 值只依赖于 $i^*$：
$$
z_{i^*}^{(2)}(\tilde\theta_{i^*})=(\hat\theta_{2,i^*}-\tilde\theta_{i^*})\sqrt{\mathcal I^{(2)}},
\qquad
P_{i^*}^{(2)}(\tilde\theta_{i^*})=1-\Phi\{z_{i^*}^{(2)}(\tilde\theta_{i^*})\}.
\tag{26.5}
$$

现在关键的一步：在所有含 $i^*$ 的交集假设中，最大的阶段 1 P 值出现在 $J=\{1,\ldots,p\}$，且对其他 $j\ne i^*$ 取**很大的** $\tilde\theta_j$（使 $z_j^{(1)}$ 很小，最大值由 $i^*$ 决定）。此时
$$
P_{\max}^{(1)}(\tilde\theta_{i^*})=P_D(p,0.5,z_{i^*}^{(1)}(\tilde\theta_{i^*})).
\tag{26.6}
$$
用加权反正态组合（权重 $w_1,w_2$ 预先固定），拒绝 $H_{i^*}(\tilde\theta_{i^*})$ 的条件是
$$
w_1\Phi^{-1}\{1-P_D(p,0.5,z_{i^*}^{(1)}(\tilde\theta_{i^*}))\}
+w_2\,z_{i^*}^{(2)}(\tilde\theta_{i^*})
\ge\Phi^{-1}(1-\alpha).
\tag{26.7}
$$
$(\theta_{L,i^*},\infty)$ 就是使 (26.7) 成立的所有 $\tilde\theta_{i^*}$ 的集合。

> **为什么用 Dunnett 而不是 Simes？** 因为 Dunnett 保证了 (26.6) 的“最大值在全集、且只通过 $z_{i^*}^{(1)}$ 依赖Ⅱ 期数据”。这正是检验与置信区间相容的来源。Bonferroni 或 Šidák 也有类似性质；Simes 没有。原书因此推荐 Dunnett + 加权反正态。

#### 表 26.1 的例子

设 $\sigma^2=12.5$，$n_1=100$，$n_2=500$，所以 $\mathcal I^{(1)}=4.0$，$\mathcal I^{(2)}=20.0$。Ⅱ 期估计：
$$
\hat\theta_{1,1}=0.421,\quad
\hat\theta_{1,2}=0.875,\quad
\hat\theta_{1,3}=0.822,\quad
\hat\theta_{1,4}=0.940,
$$
标准差都是 $0.5$；Ⅲ 期 $\hat\theta_{2,4}=0.391$，标准差 $0.224$。取 $i^*=4$，$\alpha=0.025$。

把
$$
z_4^{(1)}(\tilde\theta_4)=\frac{0.940-\tilde\theta_4}{0.5},
\qquad
z_4^{(2)}(\tilde\theta_4)=\frac{0.391-\tilde\theta_4}{0.224}
$$
代入 (26.7)，数值求根得到最大可行 $\tilde\theta_4=0.036$。所以
$$
(\theta_{L,4},\infty)=(0.036,\infty).
$$

**与朴素区间比较**：把Ⅱ/Ⅲ 期数据直接合并，MLE 是
$$
\hat\theta_{i^*}=\frac{1}{6}(0.940)+\frac{5}{6}(0.391)=0.483,
$$
方差
$$
\left(\frac16\right)^2(0.5)^2+\left(\frac56\right)^2(0.224)^2=0.0417.
$$
忽略选择过程，朴素上侧 $(1-\alpha)$ 区间的下端点是
$$
0.483-1.96\sqrt{0.0417}=0.083.
$$
**选择校正把下界从 $0.083$ 拉低到 $0.036$**——这就是“赢得选择”的代价：你不能再按“我一开始就只试验治疗 4”来算置信区间。

**中位无偏估计**：把 $\alpha$ 设为 $0.5$，上侧区间的下端点是
$$
\theta_{M,i^*}=0.427,
$$
满足 $\Pr_\theta\{\theta_{M,i^*}\le\theta_{i^*}\}\ge0.5$。它比 MLE $0.483$ 低，正是为了纠正选择带来的高估。

#### 交互图：选择校正让下界降多少？

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 26.4　选择校正后的置信下界 vs 朴素下界</p>
    <p class="viz-sub">固定Ⅱ 期数据（$\hat\theta_{1,4}=0.940$ 等）与 $\sigma^2=12.5$，横轴为Ⅲ 期估计 $\hat\theta_{2,4}$。蓝线为 (26.7) 的相容下界，橙线为忽略选择的朴素下界，绿虚线为合并 MLE。数据为原书表 26.1 的设计参数，曲线由公式计算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch26-th2">Ⅲ 期估计 $\hat\theta_{2,4}$ <output id="ch26-th2o">0.391</output></label>
        <input type="range" id="ch26-th2" min="0" max="1" step="0.000001" value="0.391465">
      </div>
    </div>
    <div id="ch26-fig4"></div>
    <div class="viz-readout" id="ch26-read4"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>选择校正下界</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>朴素下界</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>合并 MLE</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch26-fig4");
    var slider = document.getElementById("ch26-th2");
    if (!host || !slider || !window.Sequential || !window.CH26) return;
    var D = window.CH26, Chart = window.Sequential.Chart;

    function interp(xs, ys, x) {
      if (x <= xs[0]) return ys[0];
      if (x >= xs[xs.length - 1]) return ys[ys.length - 1];
      for (var i = 1; i < xs.length; i++) {
        if (x <= xs[i]) {
          var t = (x - xs[i - 1]) / (xs[i] - xs[i - 1]);
          return ys[i - 1] + t * (ys[i] - ys[i - 1]);
        }
      }
      return ys[ys.length - 1];
    }

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var th2 = +slider.value;
      document.getElementById("ch26-th2o").textContent = th2.toFixed(3);

      var chart = new Chart(host, {
        height: 320,
        margin: { top: 16, right: 20, bottom: 44, left: 78 },
        xLabel: "Ⅲ 期估计 θ₂,₄",
        yLabel: "置信下界 / 点估计",
        xDomain: [0, 1], yDomain: [-0.35, 1.0],
        xTicks: 5, yTicks: 6,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0, 1], [-0.35, 1.0]).axes();
      chart.hline(0, { label: "0" });

      var adjusted = D.curves.theta2.map(function (x, i) { return [x, D.curves.ci[i]]; });
      var naive = D.curves.theta2.map(function (x, i) { return [x, D.curves.naiveCI[i]]; });
      var mle = D.curves.theta2.map(function (x, i) { return [x, D.curves.mle[i]]; });
      chart.line(adjusted, { color: "var(--series-1)", width: 2.5 });
      chart.line(naive, { color: "var(--series-2)", width: 2.5 });
      chart.line(mle, { color: "var(--series-3)", width: 2, dash: "6 4" });
      chart.vline(0.391465, { label: "表 26.1" });
      chart.dots([[0.391465, 0.036]], { color: "var(--series-1)", r: 5 });
      chart.dots([[0.391465, 0.083]], { color: "var(--series-2)", r: 5 });

      var a = interp(D.curves.theta2, D.curves.ci, th2);
      var n = interp(D.curves.theta2, D.curves.naiveCI, th2);
      var m = interp(D.curves.theta2, D.curves.mle, th2);
      document.getElementById("ch26-read4").innerHTML =
        "当前Ⅲ 期估计 " + th2.toFixed(3) + "：选择校正下界 " + a.toFixed(3) +
        "，朴素下界 " + n.toFixed(3) + "，合并 MLE " + m.toFixed(3) + "。<br>" +
        "选择校正使下界降低 " + (n - a).toFixed(3) + "；下界 " +
        (a > 0 ? "高于 0，与检验拒绝一致。" : "不高于 0，与检验不拒绝一致。");
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () {
    if (!window.Sequential || !window.CH26) return;
    init();
  });
})();
</script>
```

**读图提示**：
- 默认 $\hat\theta_{2,4}=0.391$：校正下界 $0.036$，朴素下界 $0.083$，差 $0.047$。
- 把 $\hat\theta_{2,4}$ 拉大，Ⅲ 期信息占主导，两条线逐渐靠近；选择校正的“罚分”变小。
- 把 $\hat\theta_{2,4}$ 拉小，校正下界先跌破 $0$，但朴素下界可能还在 $0$ 以上——这就是“忽略选择会过度乐观”的直观表现。
- 绿虚线是合并 MLE，它总在两条下界之上；不要用它代替置信下界。

### 26.6.4 多个治疗进入 Ⅲ 期

如果不止一个治疗进入 Ⅲ 期（例如 $i_1$ 与 $i_2$），阶段 2 的交集 P 值不再都等于同一个 $P_{i^*}^{(2)}$。设
$$
z_{i_1}^{(2)}(\tilde\theta_{i_1})=(\hat\theta_{2,i_1}-\tilde\theta_{i_1})\sqrt{\mathcal I^{(2)}},
\qquad
z_{i_2}^{(2)}(\tilde\theta_{i_2})=(\hat\theta_{2,i_2}-\tilde\theta_{i_2})\sqrt{\mathcal I^{(2)}}.
$$
对每个交集假设施加 Dunnett 检验。涉及 $H_{i_1}(\tilde\theta_{i_1})$ 的交集假设，其最大阶段 2 P 值出现在 $H_{i_1}(\tilde\theta_{i_1})\cap H_{i_2}(\tilde\theta_{i_2})$、且 $\tilde\theta_{i_2}$ 很大时，等于
$$
P_D(2,0.5,z_{i_1}^{(2)}(\tilde\theta_{i_1})).
$$
于是拒绝条件变成
$$
w_1\Phi^{-1}\{1-P_D(p,0.5,z_{i_1}^{(1)}(\tilde\theta_{i_1}))\}
+w_2\Phi^{-1}\{1-P_D(2,0.5,z_{i_1}^{(2)}(\tilde\theta_{i_1}))\}
\ge\Phi^{-1}(1-\alpha),
\tag{26.8}
$$
$(\theta_{L,i_1},\infty)$ 由使 (26.8) 成立的 $\tilde\theta_{i_1}$ 组成；对 $i_2$ 同理：
$$
w_1\Phi^{-1}\{1-P_D(p,0.5,z_{i_2}^{(1)}(\tilde\theta_{i_2}))\}
+w_2\Phi^{-1}\{1-P_D(2,0.5,z_{i_2}^{(2)}(\tilde\theta_{i_2}))\}
\ge\Phi^{-1}(1-\alpha).
\tag{26.9}
$$

### 26.6.5 选中的不是Ⅱ 期最大：一个容易被忽略的不相容

前面的例子假设 $i^*$ 是Ⅱ 期估计最大的治疗。若因安全性选了**第二名** $i^*$，而第一名 $j^*$ 被剔除，会发生什么？

**只检验、不提供置信区间**的分析：CTP 只作用于 $H_i(0):\theta_i\le0$，$i=1,\ldots,p$。包含 $H_{i^*}(0)$ 的交集假设的最大阶段 1 P 值是
$$
\max\left\{P_D(p,0.5,\hat\theta_{1,j^*}\sqrt{\mathcal I^{(1)}}),\;
P_D(p-1,0.5,\hat\theta_{1,i^*}\sqrt{\mathcal I^{(1)}})\right\}.
$$
**同时提供置信区间**的分析：按 (26.6)，最大值是
$$
P_D(p,0.5,\hat\theta_{1,i^*}\sqrt{\mathcal I^{(1)}}).
$$
因为 $\hat\theta_{1,j^*}>\hat\theta_{1,i^*}$，第一项小于 $P_D(p,0.5,\hat\theta_{1,i^*}\sqrt{\mathcal I^{(1)}})$；又因为 $P_D(p-1,\cdot)<P_D(p,\cdot)$，第二项也小于它。所以**只检验的分析阶段 1 P 值更小**，更容易拒绝。可能出现：
- 只检验的分析拒绝 $H_{i^*}(0)$；
- 同时给置信区间的分析不拒绝。

这不是矛盾，而是“置信区间与检验相容”的代价：为了让区间在“选中非最大”时仍然有效，必须把 $\hat\theta_{1,i^*}$ 放回完整的 $p$ 个比较中校准；只检验的分析则可以利用“$j^*$ 更大”这一事实，得到更小的 P 值。原书明确指出这一点，并提醒：**报告置信区间时，检验结论可能比不报告时更保守。**

> **教学构造**：取 $p=4$，$z_{1}=2.30$（最高，但被安全性剔除），$z_{2}=1.90$（选中），$z_3=1.20$，$z_4=0.80$，Ⅲ 期 $z_2^{(2)}=1.52$。复算得：
> - 只检验：$P_{\max}^{(1)}=\max\{P_D(4,2.30),P_D(3,1.90)\}=0.0713$，组合 $P=0.0235$，拒绝；
> - 给置信区间：$P_{\max}^{(1)}=P_D(4,1.90)=0.0883$，组合 $P=0.0262$，不拒绝。
>
> 两个分析的阶段 2 数据完全相同，结论却相反。这个例子是**教学构造，不是原书数据**；它说明“是否同时报告置信区间”会改变检验结论，必须在方案中预先规定分析口径。

### 26.6.6 双侧区间

上面的方法是单侧上界。若要双侧 $(1-2\alpha)$ 区间，可以对下界再做一族假设
$$
H_i(\tilde\theta_i):\theta_i\ge\tilde\theta_i,
\qquad i=1,\ldots,p,
$$
用同样的 CTP、Dunnett 交集检验与加权反正态组合，得到下界 $\theta_{U,i^*}$；于是 $(\theta_{L,i^*},\theta_{U,i^*})$ 是 $(1-2\alpha)$ 双侧区间。注意自由度：单侧 $\alpha=0.025$ 对应双侧 $95\%$，不是 $97.5\%$。

---

## 26.7 只有一个试验治疗：Go/NoGo 与 2-in-1

### 26.7.1 Go/NoGo 设计

本章前面的方法都涉及“在多个治疗中选一个”。但如果只有一个试验治疗与安慰剂比较，能不能做无缝？可以。原书 §26.7（印刷页 494–495）引用 Lai, Lavori & Shih (2012b) 的观点：肿瘤学中，带内部对照的随机化Ⅱ 期研究很少；Ⅲ 期成功率低，Ⅱ 期数据不足以决定是否启动/如何设计Ⅲ 期；把Ⅱ 期作为Ⅲ 期的**内部预试验**（internal pilot），可能是唯一可行的路径。

Lai–Lavori–Shih 的设计：
- Ⅱ 期受试者提供**短期终点**（如肿瘤应答），用于 Go/NoGo；
- 若继续，这些患者进入Ⅲ 期，同时新入组患者；
- 最终结论基于全部受试者的**长期终点**（总生存、无进展生存）；
- 用短期二元终点与生存终点的**半参数联合模型**；
- 用 Lai & Shih (2004) 的成组序贯广义似然比检验监查：第一次期中用二元终点，若继续，其余分析改用生存终点。

Inoue, Thall & Berry (2002) 给出贝叶斯进路（指数生存）；Teng et al. (2018) 用比例风险模型与三个成功概率准则：
$$
\mathrm{PoS}_{Go}=\Pr\{\text{Ⅱ 期后 Go}\mid\lambda=HR_{\mathrm{eff}}\},
$$
$$
\mathrm{PoS}_{Suc}=\Pr\{\text{Ⅱ 期后 Go 且 Ⅲ 期成功}\mid\lambda=HR_{\mathrm{eff}}\},
$$
$$
\mathrm{PoS}_{NoGo}=\Pr\{\text{Ⅱ 期后 NoGo}\mid\lambda=HR_{\mathrm{ineff}}\}.
$$
他们优化Ⅱ/Ⅲ 期样本量以满足这些准则；Teng et al. (2020) 进一步用第 24 章的样本量重估方法确定Ⅲ 期样本量。

### 26.7.2 2-in-1 设计不是同一种东西

原书特别提醒：不要把上述无缝设计与 Chen et al. (2018)、Chen, Li & Deng (2020) 的 **2-in-1 设计**混淆。2-in-1 在Ⅱ 期期中评估一个中间终点，然后三选一：
1. **无效**：放弃研究；
2. **结果不明确**：Ⅱ 期按计划继续到结束；若最终结果支持，再计划**新的**Ⅲ 期；
3. **Ⅱ 期期中结果有前景**：无缝扩展为Ⅲ 期，在不改变入选标准、随机化、治疗方案的前提下增加样本量，最终分析合并所有受试者数据。

扩展规则预先指定；假设检验的定义要控制**Ⅱ 期版本或Ⅲ 期版本**中总体 Ⅰ 类错误。它与“推断性无缝”的区别在于：2-in-1 的“扩展”是一个**可选项**，而 ASD 是从一开始就把两阶段写进同一个推断框架。

> **教学补充**：判断一个设计是不是“推断性无缝”，看三点：
> 1. 最终检验是否合并两阶段数据？
> 2. 选择/扩展规则是否预先指定？
> 3. FWER 是否在“选择”这个随机事件下控制？
>
> 三条都“是”，才是本章意义上的 ASD；只满足 1、2 而不控制 3，是“看起来无缝，实际上没有”。

### 26.7.3 短期终点的实际操作

Go/NoGo 设计最常见的坑是**终点切换**：Ⅱ 期用应答率，Ⅲ 期用生存期，两者相关但不相同。你需要：
- 预先指定联合模型或至少说明相关性假设；
- 在模拟中评估“短期终点效应 ≠ 长期终点效应”时的功效/FWER；
- 不要在Ⅱ 期看到长期数据后临时改变选择规则。

---

## 26.8 实践建议：把 ASD 写进方案

原书 §26.8（印刷页 495–497）以 Bretz, Koenig et al. (2009) 的建议收尾。把它压缩成可执行的清单：

### 26.8.1 方案层面

1. **预先明确假设**：$H_i$、交集假设、主要终点、选择规则、组合检验、权重、边界，都要在揭盲前写死。
2. **把适应限制在最少**：潜在适应的数目越少越好；确证性阶段不接受“探索性、以生成假设为目的”的适应。
3. **模拟运行特性**：不要只算一个点；对最可能的几种 $\theta$、短期/长期终点配置、脱落率做模拟，报告 FWER、功效、期望样本量、最大样本量。
4. **预先规定阶段 1 设计与跨阶段合并方式**：包括样本量、选择规则、组合权重、Dunnett/Simes 的选择。
5. **写明提前停止规则**：因成功提前停止的规则必须明确；治疗选择/剂量剔除的规则只要统计方法正确，性质不影响 Ⅰ 类错误，但也要写清楚。

### 26.8.2 DMC 与申办方

6. **防火墙**：DMC 看非盲数据，申办方不看；DMC 章程要写明决策规则、偏离规则的条件、记录方式。
7. **申办方参与最小化**：只让尽可能少的申办方代表在调整点介入，只获取最少的相关信息；参与必须有明确理由，并与试验运营保持距离。
8. **偏离要记录**：DMC 有权在必要时偏离预设规则，但必须记录理由；事后不能把偏离包装成“预设”。

### 26.8.3 分析层面

9. **检验与区间同源**：如果报告置信区间，必须用与检验相容的方法（Dunnett + 加权反正态）；不要用朴素 MLE 区间。
10. **选中的不是最大时，预先规定口径**：只检验，还是同时给置信区间？两者可能得出不同结论；方案要写明。
11. **报告调整后的 P 值**：不要只报“组合显著”，要报 $P_{\max}^{(1)}$、组合统计量、最终 P 值，以及所用的交集检验。
12. **敏感性分析**：对权重、Simes/Dunnett、$\sigma^2$ 假设、短期/长期相关性做敏感性分析；如果结论随方法变，要在讨论中说明。

> **作者观点**：原书引用 Thall (2008) 的结论：“在许多情形下，设计恰当的 2–3 期试验比常规方法更高效地利用资源，并提供远为可靠的推断。”但它同时引用 Cuffe et al. (2014) 的谨慎：在Ⅱ 期开始前就确定Ⅲ 期的计划与研究设计，会给药物开发引入额外风险；只有当临床环境与开发计划允许时（例如重新考虑剂量选择），无缝关键性研究才是有吸引力的选项。

## 案例

### 案例 26.1　表 26.1：四种组合都拒绝，但原因不同

**数据**（原书表 26.1）：Ⅱ 期对照与 4 个治疗各 100 人，$P^{(1)}=(0.20,0.04,0.05,0.03)$；Ⅲ 期治疗 4 与对照各 500 人，$P_4^{(2)}=0.04$；$\alpha=0.025$。

**第 1 步：阶段 1 交集 P 值。** 含 $i^*=4$ 的子集有 8 个。按 Simes：
- $\{4\}$：$0.03$；
- $\{1,4\}$：$\min(0.06,0.20)=0.06$；
- $\{2,4\}$：$\min(0.06,0.04)=0.04$；
- $\{3,4\}$：$\min(0.06,0.05)=0.05$；
- $\{1,2,4\}$：$\min(0.09,0.06,0.20)=0.06$；
- $\{1,3,4\}$：$\min(0.09,0.075,0.20)=0.075$；
- $\{2,3,4\}$：$\min(0.09,0.06,0.05)=0.05$；
- $\{1,2,3,4\}$：$\min(0.12,0.08,0.067,0.20)=0.067$。

最大值 $0.075$ 在 $\{1,3,4\}$。注意它不是全集：加入治疗 2（$P=0.04$）让 Simes 值降到 $0.067$。

按 Dunnett：$Z_4=1.88$ 是最大 Z；全集的上尾概率是 $P_D(4,0.5,1.88)=0.0918$。子集越小，比较数越少，P 值越小；所以最大值在全集，$0.092$。

**第 2 步：组合。** 权重 $w_1=0.4082$、$w_2=0.9129$。
- Simes + 反卡方：$-2\log(0.075\times0.04)=11.618$，$\chi^2_4$ 上尾 $0.0204$；
- Dunnett + 反卡方：$-2\log(0.092\times0.04)=11.214$，上尾 $0.0243$；
- Simes + 反正态：$0.4082\Phi^{-1}(0.925)+0.9129\Phi^{-1}(0.96)=2.186$，上尾 $0.0144$；
- Dunnett + 反正态：$0.4082\Phi^{-1}(0.908)+0.9129\Phi^{-1}(0.96)=2.141$，上尾 $0.0161$。

**第 3 步：判定。** 四个组合 P 值都 $\le0.025$，拒绝 $H_4$。但单用 Ⅲ 期：$P_4^{(2)}=0.04>0.025$，不拒绝。**Ⅱ 期数据是决定性的。**

**第 4 步：解释。** 这个例子同时说明三件事：
1. Simes 的最大值不一定在全集，必须枚举子集；
2. Dunnett 的最大值在全集，因为比较数增加会抬高临界值；
3. 反卡方与反正态的结论可以不同（这里都拒绝，但反卡方在 Dunnett 下几乎压线 $0.0243$）。实际报告时应预先指定一种方法，不要事后挑一个更显著的。

---

### 案例 26.2　TSE：选择税是 0.24 个 Z 单位

**设计**：$p=4$，$n_1=100$，$n_2=500$，$\sigma^2=12.5$，$C_1=0$，$\alpha=0.025$。

**第 1 步：定 $C_2$。** 在全局零假设下，要求
$$
\Pr\{\hat\theta_{1,i^*}>0,\ T_{i^*}>C_2\}=0.025.
$$
对对照均值条件化后做一维积分，得 $C_2=0.449$。直观上，$C_2$ 比“不选择”的临界值更高，因为 $T_{i^*}$ 用的是“四个里最大”的那个治疗。

**第 2 步：算观测值。**
$$
\hat\theta_{1,4}=1.88\times\sqrt{2(12.5)/100}=1.88\times0.5=0.940,
$$
$$
\hat\theta_{2,4}=1.75\times\sqrt{2(12.5)/500}=1.75\times0.2236=0.391,
$$
$$
T_4=\frac{100(0.940)+500(0.391)}{600}=0.483.
$$
$0.483>0.449$，拒绝 $H_4$。

**第 3 步：换算成 Z。** 合并估计的标准误是 $\sqrt{2(12.5)/600}=0.2041$，所以
$$
Z_{\text{pooled}}=0.483/0.2041=2.366,\qquad
Z_{\text{boundary}}=0.449/0.2041=2.200.
$$
如果忽略选择，用 $1.96$ 就够了；TSE 要求 $2.200$，多出 $0.24$。观测的 $2.366$ 过线，所以拒绝。

**第 4 步：与 CTP 比较。** 表 26.1 的 CTP（Dunnett + 加权反正态）给出的阶段 2 Z 门槛约为 $1.55$（图 26.3 在 $Z_1=1.88$ 处），略低于 TSE 的 $1.57$。这是因为 CTP 利用了“选择的是最大值”这一信息，而 TSE 的 $C_2$ 是对所有选择情形统一校准的。两者在本例都拒绝，但 CTP 的边界更低，符合原书“CTP 可能更有效”的说法。

---

### 案例 26.3　置信区间：0.036 与 0.083 的差别

**问题**：在表 26.1 的数据下，求 $\theta_4$ 的 $97.5\%$ 上侧置信区间 $(\theta_{L,4},\infty)$。

**第 1 步：写出 $Z$。**
$$
z_4^{(1)}(\tilde\theta_4)=\frac{0.940-\tilde\theta_4}{0.5},\qquad
z_4^{(2)}(\tilde\theta_4)=\frac{0.391-\tilde\theta_4}{0.224}.
$$
**第 2 步：写出拒绝条件 (26.7)。**
$$
0.4082\,\Phi^{-1}\{1-P_D(4,0.5,z_4^{(1)}(\tilde\theta_4))\}
+0.9129\,z_4^{(2)}(\tilde\theta_4)\ge1.96.
$$
**第 3 步：数值求根。** 随 $\tilde\theta_4$ 增大，两个 $z$ 都减小，左边单调递减；解出最大可行值 $\tilde\theta_4=0.036$。所以 $(\theta_{L,4},\infty)=(0.036,\infty)$。

**第 4 步：朴素区间。** 合并 MLE $=0.483$，方差 $0.0417$，朴素下界
$$
0.483-1.96\sqrt{0.0417}=0.083.
$$
**第 5 步：解释。** 选择校正把下界从 $0.083$ 拉到 $0.036$。为什么？因为朴素区间假设“治疗 4 是事先指定的”，而实际上它是从 4 个里选出来的；选择让 MLE 偏高，也让方差被低估。校正后的区间更宽、下界更低，但覆盖率才是名义的 $97.5\%$。

**第 6 步：中位无偏。** 把 $\alpha$ 改为 $0.5$，同一条 (26.7) 给出 $\theta_M=0.427$。它是“中位无偏”的：真实 $\theta_4$ 低于它的概率不超过 $0.5$。它比 MLE $0.483$ 低，正是选择偏倚的方向。

---

### 案例 26.4　选中的不是最大：检验与区间“打架”

> **本案例是教学构造，不是原书数据。** 目的：展示 §26.6.5 的不相容现象。

**设定**：$p=4$，$n_1=100$，$n_2=500$，$\sigma^2=12.5$，$\alpha=0.025$。Ⅱ 期 Z：
$$
z_1=2.30,\quad z_2=1.90,\quad z_3=1.20,\quad z_4=0.80.
$$
治疗 1 的估计最高，但因安全性被剔除；治疗 2 进入 Ⅲ 期。Ⅲ 期 $z_2^{(2)}=1.52$。

**只检验的分析**（CTP 只作用于 $H_i(0)$）：
$$
P_{\max}^{(1)}=\max\{P_D(4,2.30),P_D(3,1.90)\}
=\max(0.0358,0.0713)=0.0713.
$$
组合：
$$
0.4082\Phi^{-1}(1-0.0713)+0.9129(1.52)=1.986,
$$
$P=0.0235<0.025$，拒绝 $H_2(0)$。

**同时给置信区间的分析**（按 (26.6)）：
$$
P_{\max}^{(1)}=P_D(4,1.90)=0.0883.
$$
组合：
$$
0.4082\Phi^{-1}(1-0.0883)+0.9129(1.52)=1.939,
$$
$P=0.0262>0.025$，不拒绝。

**为什么？** 只检验的分析可以利用“治疗 1 的 $Z=2.30$ 比治疗 2 的 $1.90$ 大”这一事实：它把 $P_D(4,2.30)$ 放进最大值，得到一个更小的阶段 1 P 值。给区间的分析必须对 $\theta_2$ 的所有 $\tilde\theta_2$ 值构造检验，不能把“治疗 1 更大”当作支持 $\theta_2>0$ 的证据；因此它用 $P_D(4,1.90)$，更保守。

**实践含义**：如果方案规定“同时报告置信区间”，那么检验结论应以给区间的分析为准；不能因为只检验的分析更显著，就改报只检验的结论。这不是统计技巧，而是**分析口径的预先注册**问题。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 26.1　两种无缝</div>
<p>操作性无缝与推断性无缝各解决了什么问题？各付出什么代价？如果一个试验只在Ⅱ 期后选治疗、最终检验仍只用Ⅲ 期数据，它属于哪一种？</p>
<details><summary>展开答案</summary>
<div><p>操作性无缝解决后勤问题：一份方案、一个 DMC、缩短空白期、避免重新启动中心；最终检验仍只用Ⅲ 期数据，所以不涉及选择偏倚的推断问题。推断性无缝进一步把Ⅱ 期数据合入最终检验，效率更高，但必须用 CTP/组合检验控制选择带来的 FWER，且需要极详尽的预先规划与 DMC 防火墙。只选治疗但最终只用Ⅲ 期数据，属于操作性无缝，不是推断性无缝。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 26.2　选择偏倚有多大</div>
<p>$p=4$，四个 $Z$ 的相关系数为 $0.5$。在全局零假设下，$\Pr\{\max Z_i\ge1.96\}$ 是多少？若四个独立呢？这对“选最大后直接用 $1.96$ 检验”意味着什么？</p>
<details><summary>展开答案</summary>
<div><p>等相关时，一维积分得 $0.0779$；独立时 $1-\Phi(1.96)^4=0.0963$。都远大于名义的 $0.025$。所以“选最大后直接用 $1.96$”会严重膨胀 Ⅰ 类错误；必须用 Dunnett/CTP 或 TSE 的校正边界。相关时膨胀小于独立，是因为共同对照让四个 $Z$ 同向变动，最大值不那么容易“冒尖”，但 $0.0779$ 仍然是名义值的 3 倍多。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 26.3　Simes 的子集</div>
<p>用表 26.1 的Ⅱ 期 P 值，计算 $J=\{1,3,4\}$、$J=\{2,3,4\}$、$J=\{1,2,3,4\}$ 的 Simes 值。最大值在哪个子集？为什么不是全集？</p>
<details><summary>展开答案</summary>
<div><p>$\{1,3,4\}$：排序 $0.03,0.05,0.20$，$\min(0.09,0.075,0.20)=0.075$。$\{2,3,4\}$：排序 $0.03,0.04,0.05$，$\min(0.09,0.06,0.05)=0.05$。全集：排序 $0.03,0.04,0.05,0.20$，$\min(0.12,0.08,0.067,0.20)=0.067$。最大值在 $\{1,3,4\}$。因为 Simes 对“某个 P 值很小”很敏感；加入治疗 2（$P=0.04$）让交集更容易被拒绝，Simes 值反而下降。所以 Simes 的最大值必须枚举子集，不能默认取全集。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 26.4　Bonferroni 与 Dunnett</div>
<p>在全集 $\{1,2,3,4\}$ 上，Bonferroni 与 Dunnett 的值分别是多少？为什么 Dunnett 更小？Dunnett 更小是否意味着它一定控制 FWER？</p>
<details><summary>展开答案</summary>
<div><p>Bonferroni $=4\times0.03=0.12$；Dunnett $=P_D(4,0.5,1.88)=0.0918$。Dunnett 利用了“四个 $Z$ 相关、最大值分布”的信息，而 Bonferroni 只用最小 P 值乘以 $m$，所以 Dunnett 更小（更有力）。Dunnett 在等样本量、方差已知、相关系数 $0.5$ 的正态模型下精确控制 FWER；如果相关结构或分布假设不成立，需要改用别的方法或做敏感性分析。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 26.5　为什么阶段 2 的 P 值都一样</div>
<p>为什么对所有含 $i^*$ 的交集 $H_J$，都可以用同一个 $P_{i^*}^{(2)}$？这是否意味着不同的 $H_J$ 在阶段 2 有相同的备择？</p>
<details><summary>展开答案</summary>
<div><p>因为Ⅲ 期只收集了 $i^*$ 与对照的数据；对任何含 $i^*$ 的 $H_J$，$H_J\subseteq H_{i^*}$，所以在 $H_J$ 下用 $P_{i^*}^{(2)}$ 是有效的。阶段 2 的检验统计量对所有这些 $J$ 完全相同，因此 P 值相同。这不意味着备择相同：$H_J$ 允许 $J$ 中其他治疗有效，而 $H_{i^*}$ 只关心 $i^*$；只是在阶段 2，其他治疗没有新数据，无法区分这些备择。CTP 的阶段 1 部分负责区分它们。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 26.6　反卡方的临界阶段 2 P 值</div>
<p>取 $P_{\max}^{(1)}=0.075$，$\alpha=0.025$，$K=2$。反卡方检验拒绝时，阶段 2 P 值最大可以是多少？若阶段 2 P 值为 $0.05$，还拒绝吗？</p>
<details><summary>展开答案</summary>
<div><p>反卡方拒绝条件：$-2\log(0.075\times p_2)\ge\chi^2_4(0.975)=11.143$。解得 $p_2\le\exp(-11.143/2)/0.075=0.003804/0.075=0.0507$。所以阶段 2 P 值最多约 $0.0507$。若 $p_2=0.05$，统计量 $-2\log(0.00375)=11.172$，$P=0.0247<0.025$，仍然拒绝（刚好过线）。这说明反卡方在 $P_{\max}^{(1)}=0.075$ 时对阶段 2 的要求比“仅 Ⅲ 期 $0.025$”宽，但也宽不了太多。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 26.7　权重的影响</div>
<p>表 26.1 中 $w_1=0.4082$、$w_2=0.9129$。若改用 $w_1=0.5$、$w_2=\sqrt{0.75}=0.866$，Simes + 反正态的 $Z$ 和 P 值是多少？为什么变化不大？</p>
<details><summary>展开答案</summary>
<div><p>$Z=0.5\Phi^{-1}(0.925)+0.866\Phi^{-1}(0.96)=0.5(1.4395)+0.866(1.7507)=0.7198+1.5161=2.2359$，$P=0.0127$。原权重下 $Z=2.1858$，$P=0.0144$。变化不大，因为两个阶段的 $Z$ 分量都不小，且权重从 $(0.408,0.913)$ 变到 $(0.5,0.866)$ 只是把少量权重从Ⅲ 期移到Ⅱ 期；若Ⅱ 期 P 值很大，增大 $w_1$ 反而可能降低 $Z$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 26.8　TSE 的门槛</div>
<p>表 26.1 数据下，$C_2=0.449$。验证 $T_4=0.483$、合并 $Z=2.366$、有效边界 $2.200$。为什么有效边界不是 $1.96$？</p>
<details><summary>展开答案</summary>
<div><p>$T_4=(100\times0.940+500\times0.391)/600=0.483$。标准误 $\sqrt{2(12.5)/600}=0.2041$，所以 $Z=0.483/0.2041=2.366$，边界 $0.449/0.2041=2.200$。不是 $1.96$，因为 $T_4$ 用的是“四个治疗中最大的那个”的阶段 1 估计；$C_2$ 已按“选择最大值”的零分布校准，比固定单治疗的临界值高。高出的 $0.24$ 就是选择税。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 26.9　TSE 为什么控制 FWER</div>
<p>用两三句话说明 TSE 的 FWER 证明思路。为什么“选中非最大”时 TSE 仍然有效但保守？</p>
<details><summary>展开答案</summary>
<div><p>证明思路：在全局零假设 $\theta=(0,\ldots,0)$ 下，$C_2$ 校准到 Ⅰ 类错误 $=\alpha$；把某些 $\theta_i$ 降到 $0$ 以下会降低“被选中”的概率；把另一些升到 $0$ 以上会减少真原假设的个数，从而降低 FWER。所以最大值在全局零假设处，FWER $\le\alpha$。选中非最大时，TSE 仍用同一个 $C_2$（按“选最大”校准），没有利用“选中的不是最大”这一信息，所以实际错误率低于 $\alpha$，是保守的；CTP 可以通过交集检验利用这一信息，给出更低的临界值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 26.10　效率排序</div>
<p>把 TSE、加权反正态 + Simes、反卡方 + Simes、仅Ⅲ 期四种设计按功效从高到低排序。为什么“加权反正态 + Simes”可能和“仅Ⅲ 期”差不多？</p>
<details><summary>展开答案</summary>
<div><p>Jennison–Turnbull (2007) 的模拟排序：TSE 最高；加权反正态 + Simes 与仅Ⅲ 期几乎相同；反卡方 + Simes 最低。原因：Simes 的阶段 1 校正把Ⅱ 期数据压得很狠，加上组合权重后，Ⅱ 期带来的增益被多重性校正抵消；反卡方又对两阶段等权，在 $n_2\gg n_1$ 时不适合，所以更差。Hampson–Jennison (2015) 后来发现，把 Simes 换成 Dunnett，加权反正态的效率可以接近 TSE。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 26.11　负权重与 Simes</div>
<p>Hampson–Jennison 发现，当 $\theta=(\gamma,\gamma,\gamma,1)\delta$ 且 $\gamma<0.5$ 时，最优规则对三个较小的Ⅱ 期估计配负权重。用共同对照解释这个现象，并说明为什么 Simes 的方向相反。</p>
<details><summary>展开答案</summary>
<div><p>四个治疗共用对照，$\hat\theta_{1,i}$ 之间正相关。如果其他三个治疗的估计也高，可能是因为对照组的应答偏低，而不是 $i^*$ 特别有效；因此它们的高值反而削弱了“$i^*$ 优于对照”的证据，最优规则给负权重。Simes 把“其他治疗也显著”当作交集 $H_J$ 被更强拒绝的证据，从而更倾向于拒绝 $H_{i^*}$；这与最优规则的方向相反，所以在 $\gamma<0.5$ 的配置下 Simes 表现较差。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 26.12　置信下界随Ⅲ 期数据变化</div>
<p>在表 26.1 的设计下，固定Ⅱ 期数据，把 $\hat\theta_{2,4}$ 从 $0.391$ 增到 $0.5$。用 (26.7) 定性判断 $\theta_L$ 会升还是降；复算给出数值。</p>
<details><summary>展开答案</summary>
<div><p>$\hat\theta_{2,4}$ 增大时，对固定的 $\tilde\theta_4$，$z_4^{(2)}$ 增大，(26.7) 左边增大，所以可行域向更大的 $\tilde\theta_4$ 扩展，$\theta_L$ 上升。复算：$\hat\theta_{2,4}=0.391$ 时 $\theta_L=0.036$；$0.5$ 时 $\theta_L=0.125$。Ⅲ 期数据越强，选择校正的“罚分”越小，下界越接近朴素区间。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 26.13　非最大选择的两个分析</div>
<p>用案例 26.4 的数字，验证“只检验”的组合 $P=0.0235$、“给区间”的组合 $P=0.0262$。为什么两个分析的阶段 1 P 值不同？</p>
<details><summary>展开答案</summary>
<div><p>只检验：$P_{\max}^{(1)}=\max\{P_D(4,2.30),P_D(3,1.90)\}=\max(0.0358,0.0713)=0.0713$；$Z=0.4082\Phi^{-1}(0.9287)+0.9129(1.52)=1.986$，$P=0.0235$。给区间：$P_{\max}^{(1)}=P_D(4,1.90)=0.0883$；$Z=0.4082\Phi^{-1}(0.9117)+0.9129(1.52)=1.939$，$P=0.0262$。只检验的分析把“治疗 1 的 $Z=2.30>1.90$”放进最大值，得到更小的阶段 1 P 值；给区间的分析必须对 $\theta_2$ 的所有 $\tilde\theta_2$ 构造检验，不能用“治疗 1 更大”来支持 $\theta_2>0$，所以更保守。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 26.14　短期终点设计</div>
<p>Todd–Stallard (2005)、Stallard (2010)、Friede et al. (2011) 三者在“长期终点数据在哪些患者身上可得”上有什么区别？哪一个不需要Ⅱ/Ⅲ 期联合模型来计算Ⅲ 期边界？</p>
<details><summary>展开答案</summary>
<div><p>Todd–Stallard：所有患者的长期终点都观测，包括Ⅱ 期后被剔除的治疗；用联合模型。Stallard (2010)：选择基于全部Ⅱ 期患者的短期终点和部分患者的长期终点；仍用联合模型。Friede et al.：选定治疗后，只有所选治疗与对照的Ⅱ 期患者继续被观测长期终点；Ⅱ 期交集检验用 Dunnett；计算Ⅲ 期成组序贯边界不需要Ⅱ/Ⅲ 期联合模型，但设计选择用模拟。三者都需要认真处理“选择基于短期、确证基于长期”的相关性，只是方式不同。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 26.15　Go/NoGo 与 2-in-1</div>
<p>判断下列三种说法属于哪一种设计：(a) Ⅱ 期用应答率决定是否继续，最终用总生存分析全部患者；(b) Ⅱ 期期中结果有前景时，把试验扩展为Ⅲ 期，增加样本量但不改变方案；(c) Ⅱ 期后选一个剂量，最终检验只用Ⅲ 期数据。分别说明理由。</p>
<details><summary>展开答案</summary>
<div><p>(a) 单治疗 Go/NoGo 无缝设计：短期终点做决策，长期终点做最终分析，需要联合模型或等效的 FWER 控制。(b) 2-in-1 设计：扩展是可选项，规则预先指定，要控制Ⅱ 期版本或Ⅲ 期版本的总体 Ⅰ 类错误；它不等于从一开始就把两阶段写进同一推断框架的 ASD。(c) 操作性无缝：有选择和统一方案，但最终检验不合并Ⅱ 期数据，所以不涉及选择偏倚的推断校正。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 无缝 Ⅱ/Ⅲ 期试验 | seamless Phase II/III trial | 把Ⅱ 期选择与Ⅲ 期确证合并为一个试验 |
| 操作性无缝 | operationally seamless | 统一方案/监查，但最终检验只用Ⅲ 期数据 |
| 推断性无缝 | inferentially seamless | 最终检验合并Ⅱ/Ⅲ 期数据 |
| 自适应无缝设计 | adaptive seamless design (ASD) | 含治疗选择的自适应确证设计 |
| 治疗选择 | treatment selection | Ⅱ 期结束时选一个治疗进入Ⅲ 期 |
| 选择偏倚 | selection bias | 因“选最大”导致的估计/检验偏倚 |
| 赢家的诅咒 | winner's curse | 被选中的估计值系统性偏高 |
| 族 Ⅰ 类错误率 | family-wise error rate (FWER) | 至少拒绝一个真原假设的概率 |
| 闭合检验程序 | closed testing procedure (CTP) | 对所有交集做水平 $\alpha$ 检验，再要求超集全拒绝 |
| 交集假设 | intersection hypothesis | $H_J=\bigcap_{j\in J}H_j$ |
| 元素假设 | elementary hypothesis | 单个 $H_i$ |
| 阶段 1 校正后 P 值 | adjusted stage 1 P-value | $P_{\max}^{(1)}=\max_{J\ni i^*}P_J^{(1)}$ |
| 组合检验 | combination test | 把两阶段 P 值合成一个检验 |
| 反卡方组合 | inverse chi-square combination | $-2\sum\log P^{(k)}\sim\chi^2_{2K}$ |
| 加权反正态组合 | weighted inverse normal combination | $\sum w_k\Phi^{-1}(1-P^{(k)})$ |
| 固定权重 | fixed weights | 设计阶段确定，不随数据改变 |
| Dunnett 检验 | Dunnett test | 多治疗对共同对照的最大 Z 检验 |
| Simes 检验 | Simes test | 基于有序 P 值的交集检验 |
| Bonferroni 检验 | Bonferroni test | 对任意依赖稳健的保守检验 |
| 最不利配置 | least favorable configuration | TSE 功效最小点 $(\delta_1,\ldots,\delta_1,\delta_2)$ |
| 合并估计 | pooled estimate | $T_{i^*}=(n_1\hat\theta_{1,i^*}+n_2\hat\theta_{2,i^*})/(n_1+n_2)$ |
| 有效边界 | effective boundary | $C_2/\sqrt{2\sigma^2/(n_1+n_2)}$ |
| 短期终点 | short-term endpoint | Ⅱ 期用于选择的终点 |
| 长期终点 | long-term endpoint | Ⅲ 期用于确证的终点 |
| 联合模型 | joint model | 同时建模短期与长期终点 |
| 条件无偏 | conditionally unbiased | 给定选择顺序 $Q$ 下无偏 |
| UMVCUE | uniformly minimum variance conditionally unbiased estimator | 一致最小方差条件无偏估计 |
| 收缩估计 | shrinkage estimator | 用经验贝叶斯/惩罚压缩估计 |
| 中位无偏估计 | median-unbiased estimate | $\Pr(\theta_M\le\theta)\ge0.5$ |
| 置信区间反演 | confidence interval inversion | 用假设检验族的接受域构造区间 |
| 相容置信区间 | compatible confidence interval | 与 CTP 的检验决策一致 |
| Go/NoGo 设计 | Go/NoGo design | 单治疗、短期终点决策、长期终点确证 |
| 2-in-1 设计 | 2-in-1 design | Ⅱ 期可无缝扩展为Ⅲ 期的可选项设计 |
| 防火墙 | firewall | DMC 与申办方之间的数据隔离 |
| 数据监查委员会 | data monitoring committee (DMC) | 期中看非盲数据并做决策的独立委员会 |

---

## 易错点

1. **把“操作性无缝”当成“推断性无缝”。** 前者只用Ⅲ 期数据做最终检验，不涉及选择偏倚校正；后者才需要 CTP/组合检验。
2. **选最大后直接用 $1.96$。** 最大值的零分布不是 $N(0,1)$；$p=4$、相关 $0.5$ 时，$\Pr(\max Z\ge1.96)\approx0.078$。
3. **以为“用了Ⅱ 期数据”一定更有效。** 反卡方 + Simes 可能不如仅Ⅲ 期；关键是怎么校正、怎么加权。
4. **Simes 的最大值默认取全集。** Simes 不单调；表 26.1 的最大值在 $\{1,3,4\}$，不在全集。
5. **Dunnett 的最大值也去枚举子集。** Dunnett 对 $J$ 单调，最大值在全集；枚举是浪费，但不会错。
6. **Bonferroni 的最大值默认取全集。** Bonferroni 也不单调；加一个极小的 P 值可能让 $mP_{(1)}$ 下降。
7. **对不同的 $J$ 用不同的阶段 2 P 值。** Ⅲ 期只有 $i^*$ 的数据，所有含 $i^*$ 的 $J$ 都用同一个 $P_{i^*}^{(2)}$。
8. **把 $P_{\max}^{(1)}$ 当成“调整后的元素 P 值”。** 它是阶段 1 的交集 P 值最大值，还要与阶段 2 组合后才成为最终 P 值。
9. **忘记权重必须在设计阶段固定。** 看到Ⅱ 期数据后调 $w_1$ 会破坏零分布；样本量改变时权重也不变。
10. **把反卡方的 $\chi^2_{2K}$ 写成 $\chi^2_K$。** $K=2$ 时自由度是 $4$，不是 $2$。
11. **把 TSE 的 $T_{i^*}$ 当成普通合并均值。** 它的临界值 $C_2$ 是按“选择最大值”校准的；有效边界 $2.200$，不是 $1.96$。
12. **以为 TSE 只适用于正态。** TSE 原始论文是二分类，正态是近似/特例；实际应用要检查分布假设。
13. **把“停止并接受全局零假设”当成“证明了所有治疗都无效”。** 这是操作性的“不拒绝”，不是逻辑上的接受；全局零假设是复合假设。
14. **忽略“选中非最大”的保守性。** TSE 仍控制 FWER，但可能很保守；CTP 可以利用选择信息给出更低的边界。
15. **用朴素 MLE 区间报告所选治疗。** 它忽略选择，覆盖率不足；表 26.1 中下界 $0.083$ vs 校正后 $0.036$。
16. **以为 UMVCUE 一定最好。** 它条件无偏，但 MSE 可能高；收缩估计 MSE 更小但有偏。按目的选。
17. **把短期终点当长期终点的完美替身。** 选择终点与最终终点的相关性必须建模；否则 FWER/功效都可能出错。
18. **把 2-in-1 当成 ASD。** 2-in-1 的扩展是可选项，推断框架不同；判断标准是“最终是否合并两阶段数据 + 选择规则是否预先指定 + FWER 是否控制”。
19. **报告时只挑显著的分析口径。** 只检验与给区间可能得出不同结论；必须在方案中预先规定。
20. **忘记 DMC 防火墙。** 申办方看期中非盲数据会破坏试验的确证性；DMC 章程要写清参与规则与记录。

---

## 原书与译本问题记录

**125. 译本页首页码标注错误。** `chapter37.html` 页首写“原书第 501–522 页”，这是 PDF 物理页；原书印刷页是 476–497。本讲页码引用一律用印刷页，PDF 物理页仅在需要对照时注明。

**126. 译本公式与表 26.1 排版不完整。** `chapter37.html` 的双语块保留了文字，但以下内容缺失或只剩零散符号：
- 阶段 2 的关键等式 $P_J^{(2)}=P_{i^*}^{(2)}$；
- Bonferroni、Simes、Dunnett 的交集 P 值公式；
- 表 26.1 的 P/Z 值与列标题；
- (26.4)–(26.9) 的大部分公式。

本讲以 PDF 印刷页 477–494 逐段核对，公式按原书重建；表 26.1 的数值按 PDF 印刷页 479 录入。这是译本排版问题，不是原书内容缺失。

**127. 译本 TSE 段落的条件显示被压平。** 译本把“若 $\hat\theta_{1,i^*}<C_1$ 停止；若 $\ge C_1$ 进入Ⅲ 期”的 if/else 显示压成一行，并出现“阶段 $2^{9}$”这样的脚注标记残留；§26.3.1 的“$H_0:\theta_{i^*}\le0$ if $T_{i^*}$”也缺了条件结构。本讲按 PDF 印刷页 480–482 重写为分段公式。

**128. 原书朴素置信区间的下界用了 $0.482$，但 MLE 是 $0.483$。** 印刷页 491 写
$$
0.482-\Phi^{-1}(1-\alpha)\sqrt{0.0417}=0.083.
$$
按 $0.482$ 算是 $0.0818$，四舍五入应为 $0.082$；按 $0.483$ 算才是 $0.0829\approx0.083$。这是原书的舍入/笔误，本讲统一用 $0.483$，并在案例 26.3 中说明。

**129. 原书 (26.6) 缺右括号。** 印刷页 490 的 (26.6) 写作
$$
P_D(p,0.5,z_{i^*}^{(1)}(\tilde\theta_{i^*})).
$$
PDF 抽取文本显示为 `PD(p, 0.5, z(1) i∗(˜θi∗).`，缺少一个右括号；这是排版/抽取问题，不影响公式含义。本讲补全为 $P_D(p,0.5,z_{i^*}^{(1)}(\tilde\theta_{i^*}))$。

> 说明：本章的数值复算与上述文本问题无关。表 26.1 的原书数值、TSE 的 $C_2$、置信区间下界都由 R 独立复算；差异均在四舍五入范围内。

---

## 复现记录

本讲所有数值由 `code/chapter-26.R` 在 **R 4.6.0** 下实际运行（2026-11-05），运行耗时约 **0.22 秒**。依赖 **base R**；Dunnett 概率用一维积分 `integrate` 实现，TSE 临界值用 `uniroot` 求根，置信区间下界用 `uniroot` 解 (26.7)。`mvtnorm` 在本机可用，但最终脚本未加载；早期交叉核对用过 `mvtnorm::pmvnorm`，结果与一维积分一致到 $10^{-6}$。

**实际输出摘要**：
- 表 26.2：Simes 最大值 $0.075000000$ 在 $J=\{1,3,4\}$；Dunnett 最大值 $0.091811054$ 在全集；Bonferroni 最大值 $0.120000000$ 在全集。
- 组合：Simes + 反卡方 $11.618286$（$P=0.020427$）；Dunnett + 反卡方 $11.213797$（$P=0.024263$）；Simes + 反正态 $Z=2.185837$（$P=0.014414$）；Dunnett + 反正态 $Z=2.140992$（$P=0.016137$）。
- TSE：$C_2=0.449135012$（校验概率 $0.025000000$）；$\hat\theta_{1,4}=0.940397$，$\hat\theta_{2,4}=0.391465$，$T_4=0.482954$；合并 $Z=2.365981$，有效边界 $2.200303$。
- 置信区间：$\theta_L=0.036155$；中位无偏 $0.426893$；MLE $0.482954$；朴素下界 $0.082878$；选择校正的“罚分” $0.046723$。
- 非最大选择（教学构造）：$P_D(4,2.30)=0.035811$，$P_D(4,1.90)=0.088282$，$P_D(3,1.90)=0.071331$；只检验组合 $P=0.023515$，给区间组合 $P=0.026234$；阶段 2 Z 门槛分别为 $1.491439$ 与 $1.542665$。
- 选择偏倚：$p=4$、相关 $0.5$ 时 $\Pr(\max Z\ge1.96)=0.077920$；独立时 $0.096304$。
- 导出：`data/ch26-subsets.csv`、`data/ch26-combination.csv`、`data/ch26-ci.csv`、`assets/ch26-data.js`。

**未复现/未验证**：
- Jennison–Turnbull (2007) 的模拟比较（TSE、加权反正态 + Simes、反卡方 + Simes、仅Ⅲ 期的功效排序）没有原始数据与代码，本讲只转述作者报告的定性结论与“约 5% 样本量”这一量级。
- Hampson–Jennison (2015) 的“50%–70% 面值”、负权重最优规则、样本量分配计算，本讲只转述结论，未重做他们的数值优化。
- Cohen–Sackrowitz 的 UMVCUE、Bowden–Glimm/Bretz/Robertson 的扩展、Carreras–Brannath 的收缩估计，本讲只做方法综述，未实现具体估计量。
- 真实试验（Geiger et al. 2012 的 2 型糖尿病试验、Chataway et al. 2011 的多发性硬化症试验、Palermos et al. 2022 的肺癌综述）未做数据级复算。
- 2-in-1 设计的操作特性（三种分支的概率、样本量、Type I）未做模拟；本讲只按原书定义说明。
- Dunnett 在样本量不等、方差未知、非正态下的计算未实现；本讲的 $0.5$ 相关与已知方差是表 26.1 的教学设定。

---

## 复习清单

- [ ] 我能区分操作性无缝与推断性无缝，并各举一个例子。
- [ ] 我能解释为什么 ASD 需要 DMC 防火墙，以及防火墙失效的后果。
- [ ] 我能算出 $p=4$、相关 $0.5$ 时 $\Pr(\max Z\ge1.96)\approx0.078$，并说明它为什么大于 $0.025$。
- [ ] 我能把 ASD 写成 $p$ 个假设、$K=2$ 个阶段的 CTP，并写出 $H_J$ 与 $P_J^{(2)}$。
- [ ] 我能写出 Bonferroni、Simes、Dunnett 的阶段 1 交集 P 值公式。
- [ ] 我能解释共同对照为什么带来 $0.5$ 的相关系数。
- [ ] 我能证明“只需把 $\max_{J\ni i^*}P_J^{(1)}$ 带到最终检验”。
- [ ] 我能说明为什么 Simes 的最大值不一定在全集，而 Dunnett 的一定在全集。
- [ ] 我能独立复算表 26.1 的 8 个 Simes 值与 8 个 Dunnett 值。
- [ ] 我能复算四种组合的统计量与 P 值，并解释为什么单用Ⅲ 期不显著。
- [ ] 我能写出 TSE 的 $T_{i^*}$、$C_1$、$C_2$，并解释 $C_2=0.449$ 的来源。
- [ ] 我能把 $T_4$ 换算成合并 $Z=2.366$，并解释有效边界 $2.200$ 与 $1.96$ 的差。
- [ ] 我能说明 TSE 为什么是 CTP，以及“选中非最大”为什么保守。
- [ ] 我能复述四种设计的效率排序，并解释 Simes 为什么可能拖累无缝设计。
- [ ] 我能用共同对照解释 Hampson–Jennison 的负权重现象。
- [ ] 我能说出短期终点设计的三种进路，以及各自是否需要联合模型。
- [ ] 我能解释所选治疗 MLE 的偏倚来源，以及 UMVCUE/收缩估计的取舍。
- [ ] 我能从 (26.7) 解出 $\theta_L=0.036$，并与朴素下界 $0.083$ 比较。
- [ ] 我能解释中位无偏估计 $\theta_M=0.427$ 的含义。
- [ ] 我能说明为什么“只检验”与“给区间”在非最大选择时可能得出不同结论。
- [ ] 我能写出多个治疗进入Ⅲ 期时的 (26.8)/(26.9)。
- [ ] 我能区分 Go/NoGo、2-in-1 与推断性无缝。
- [ ] 我能列出 ASD 方案设计的至少八条实践建议。
- [ ] 我能识别本章至少十条易错点，并说明正确做法。

> **下一讲**：[第 27 章　自适应多组多阶段 Ⅲ 期试验](27-adaptive-mams.html) —— 本章只允许“选一个治疗”进入Ⅲ 期；下一讲允许**多个治疗、多个阶段、期中加臂/减臂**，把“选择”推广成“动态的治疗组集合”。


