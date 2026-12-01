# 第 10 章　生存数据下的自适应设计

> 第 6–9 章把「期中改样本量、仍控制 I 类错误」这件事在**正态应答**的框架里讲完了。生存终点把这套方法推到极限：信息量是**事件数**而不是患者数，事件数在期中是随机的；同一个患者可能在期中之前入组、期中之后才发生事件，因而同时给两个阶段提供信息；更麻烦的是，期中还能看到基线、安全性、替代终点等大量信息，而其中一些信息与未来的生存时间相关，拿来做自适应会**破坏 I 类错误控制**。
>
> 本章的主线是：**把生存数据切成「按随访时间」的独立增量**，用第 6 章的组合检验把各阶段的 p 值拼起来；同时明确哪些期中信息可以用于调整，哪些绝对不能用；最后给出风险比的估计与重复置信区间。全章只有四个小节，但每一节都对应一个实践中的坑。
>
> **页码说明**：据 EPUB 目录，第 10 章起于印刷页 313；下一章（第 11 章）起于印刷页 327。目录未给章末页，未用 PDF 复核；本书只有 EPUB，不做「PDF 页 = 印刷页 + 23」的换算。
>
> **阅读建议**：10.1.1 的 (10.1)–(10.3) 是全章的技术核心，务必分清「观测事件数 $d_k$」与「计划事件数 $\rho_k$」；10.1.2 的左截断是另一种构造 $p_2$ 的方式，读不懂公式时先看「三类患者」的划分；10.2 几乎没有公式，但它是监管讨论中最常被问到的部分；10.3 与 10.4 把第 7 章的条件功效、第 4 章的 RCI 平移到风险比尺度。

## 学习目标

学完这一讲，你应该能：

1. 说明生存试验中「信息 = 事件数」与正态试验「信息 = 样本量」的差别，以及它对期中分析的影响；
2. 解释为什么期中前后的事件数据不是来自独立队列，以及这会破坏朴素 log-rank 检验的 I 类错误；
3. 写出单侧对数秩统计量 $\mathrm{LR}_k$ 与增量统计量 (10.1)，并说明 $Z_k$ 为什么近似独立标准正态；
4. 写出反正态组合统计量 (10.2) 与固定权重 (10.3)，证明 $d_k=\rho_k$ 时 $\tilde Z_k=\mathrm{LR}_k$；
5. 说明权重为什么必须由**计划**事件数确定，而不能由观测事件数确定；
6. 复算示例中 $d_1=41$、$\mathrm{LR}_1=-1.865$ 的 $p_1=0.0311$ 与 $\hat\omega=0.558$；
7. 写出左截断进路下第一阶段与第二阶段的 $(y_{i,1},\delta_{i,1})$、$(y_{i,2},\delta_{i,2})$ 与风险区间；
8. 把两阶段试验的患者分成三类，说明每一类对两个阶段的数据贡献；
9. 说明 Bauer–Posch 的信息限制：哪些期中信息可以用，哪些不能用，最坏情形膨胀能到多少；
10. 解释「按患者拆分」与「按随访时间拆分」的区别、代价与适用场景；
11. 写出条件检验效能的定义，并用 (10.4) 计算下一阶段所需事件数；
12. 区分「下一阶段 CP」与「整体 CP」，说明为什么后者通常需要更少的事件；
13. 写出风险比的未调整估计 (10.5)、期望关系 (10.6) 与重复置信区间 (10.7)；
14. 复算示例第二阶段 $\tilde Z_2=-2.514$、RCI $(0.342;0.987)$ 与重复 p $0.022$；
15. 说明为什么三阶段以上设计的最终 p 值/CI/中位无偏估计只在「未改样本量」时有效。

## 先修检查

本章默认你已经掌握第 5.3 节的生存设计与第 6 章的组合检验。下面几项不熟，读起来会卡。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 风险比与对数风险比 | 第 5 章 5.3 节 | $\omega=\lambda_1(x)/\lambda_2(x)$，$\theta=\ln\omega$；比例风险假定下不随时间变 |
| 对数秩检验 | 第 5 章 5.3 节 | 比较两组的事件发生顺序；单侧检验的统计量近似标准正态 |
| 事件驱动设计 | 第 5 章 5.3 节 | 先定所需事件数 $d_f$，再由生存分布推算患者数与日历时间 |
| 成组序贯生存试验 | 第 5 章 5.3 节 | 在累计事件数达到 $d_k$ 时做期中分析；信息分数 $d_k/d_f$ |
| 组合检验 | 第 6 章 6.2 节 | 期中 $p_1\le\alpha_1$，或 $\alpha_1<p_1<\alpha_0$ 且 $C(p_1,p_2)\le c$ 时拒绝 |
| 反正态组合 | 第 6 章 6.2 节 | $\tilde Z_k=(\sum w^2)^{-1/2}\sum w z$；$z_k=\Phi^{-1}(1-p_k)$ |
| 条件检验效能 | 第 7 章 7.1 节 | 给定期中结果，按假定效应继续试验最终拒绝的概率 |
| 样本量重估 | 第 7 章 7.3 节 | 用 CP 反解所需信息；$\omega_a$ 可用估计值或预先指定的最小相关效应 |
| 重复置信区间 | 第 4 章 4.1.2 节 | 每次期中都能计算、覆盖概率不依赖停止规则的区间 |
| 分阶段排序 | 第 9 章 9.1 节 | 早期拒绝比晚期拒绝更极端；用于最终 p 值与精确 CI |
| 中位无偏估计 | 第 9 章 9.3 节 | 使分阶段排序下侧尾概率等于 0.5 的参数值 |
| 删失与风险集 | 第 5 章 5.3 节 | 删失时间只说明「至少活到那时」；风险集是仍在随访且未发生事件的人 |

## 10.0　为什么生存数据把问题放大

先看一个具体的期中场景。某肿瘤试验计划入组 600 例、观察 120 个事件；第一次期中在累计 40 个事件时进行。截至期中：

- 有些患者已经发生事件，事件时间完全观测；
- 有些患者已入组但尚未发生事件，只知道他们**至少存活到期中**；
- 有些患者尚未入组。

如果此时根据期中数据把目标事件数从 120 改成 160，那么：

1. **期中后继续随访的同一批患者**会为第二阶段提供额外的事件信息。期中前的事件数据与期中后的事件数据不是两个独立队列，不能直接套用「两阶段独立 p 值」的公式。
2. **事件数是随机的**。计划「40 个事件时分析」，实际可能 41 个、38 个；组合检验的权重必须事先固定，不能看到实际事件数再调。
3. **期中能看到的信息远多于生存状态**：基线特征、肿瘤标志物、短期应答、安全性事件。这些信息可能与未来生存相关；用它们决定样本量，会让第二阶段的 p 值失去独立性，I 类错误可能膨胀。
4. **报告量不同**：正态试验报告均值差与 t 区间；生存试验报告风险比、其置信区间与中位无偏估计，且要在组合检验框架下重新定义。

本章按「检验 → 信息限制 → 样本量 → 估计」的顺序处理这四件事。

| 小节 | 问题 | 工具 |
|---|---|---|
| 10.1 | 怎样构造各阶段 p 值，使它们近似独立？ | 独立增量 / 左截断；反正态组合 |
| 10.2 | 期中哪些信息可以用来做调整？ | Bauer–Posch 限制；分层、回归、多状态模型 |
| 10.3 | 期中怎样重估事件数？ | 条件检验效能；(10.4)；多元正态积分 |
| 10.4 | 怎样估计与报告风险比？ | (10.5) 点估计；(10.7) 重复置信区间；第 9 章最终量 |

## 10.1　对数秩检验 p 值的组合

### 10.1.1　利用独立增量

设两组分别接受治疗 1 与治疗 2，生存时间服从比例风险模型，风险比 $\omega=\lambda_1(x)/\lambda_2(x)$、对数风险比 $\theta=\ln\omega$ 不随时间变化。本章统一按「**负值有益**」的方向讲：原假设 $H_0:\omega\ge1$（等价 $\theta\ge0$），备择 $H_1:\omega<1$。这与原书正文的 $H_0:\theta\le0$ 对 $H_1:\theta>0$ 只是方向相反；公式的绝对值不变，但 p 值与拒绝方向要跟着翻。**读原书示例时先把方向钉住，否则 $p=0.0311$ 会被误算成 $0.9689$。**

设截至第 $k$ 阶段结束观测到 $d_k$ 个事件，事件时间排序为 $x_{1k}<\cdots<x_{d_k k}$（假定无并列）。令 $\mathbb 1_{1ik}=1$ 表示 $x_{ik}$ 处的事件发生在治疗组 1，$N_{jik}$ 为组 $j$ 中截至阶段 $k$ 已入组、且在 $x_{ik}$ 处仍在风险集中的患者数。单侧对数秩统计量为

\[
\mathrm{LR}_k=
\frac{\sum_{i=1}^{d_k}\left(\mathbb 1_{1ik}-\dfrac{N_{1ik}}{N_{1ik}+N_{2ik}}\right)}
{\sqrt{\sum_{i=1}^{d_k}\dfrac{N_{1ik}N_{2ik}}{(N_{1ik}+N_{2ik})^2}}},
\qquad k=1,\ldots,K .
\tag{10.0}
\]

在 $H_0$ 下 $\mathrm{LR}_k$ 近似标准正态。关键是**增量**：定义

\[
Z_k=\frac{\sqrt{d_k}\,\mathrm{LR}_k-\sqrt{d_{k-1}}\,\mathrm{LR}_{k-1}}
{\sqrt{d_k-d_{k-1}}},
\qquad \mathrm{LR}_0=d_0=0,
\tag{10.1}
\]

则在分配比恒定的条件下，$Z_1,\ldots,Z_K$ 近似相互独立、近似标准正态。直觉是：$\sqrt{d_k}\mathrm{LR}_k$ 是累计的「得分」；相邻两次相减得到区间 $(d_{k-1},d_k]$ 内新增事件贡献的得分；除以 $\sqrt{d_k-d_{k-1}}$ 标准化。这与第 1 章成组序贯的正态增量完全同构，只是把样本量换成了事件数。

有了独立增量，就可以套用第 6 章的反正态组合。分阶段 p 值取 $p_k=1-\Phi(Z_k)$（若按原书「正值有益」的方向；本讲示例按负值有益，改用 $p_k=\Phi(Z_k)$）。组合统计量为

\[
\tilde Z_k=
\left(\sum_{\tilde k=1}^{k}w_{\tilde k}^2\right)^{-1/2}
\sum_{\tilde k=1}^{k}w_{\tilde k}
\frac{\sqrt{d_{\tilde k}}\,\mathrm{LR}_{\tilde k}
-\sqrt{d_{\tilde k-1}}\,\mathrm{LR}_{\tilde k-1}}
{\sqrt{d_{\tilde k}-d_{\tilde k-1}}} .
\tag{10.2}
\]

权重由**计划**的累计事件数 $\rho_k$ 事先固定：

\[
w_1=\sqrt{\rho_1},\qquad
w_k=\sqrt{\rho_k-\rho_{k-1}},\quad k=2,\ldots,K .
\tag{10.3}
\]

这里有一个必须掌握的设计理由。若实际观测事件数恰好等于计划值 $d_k=\rho_k$，则

\[
\tilde Z_k=
\frac{1}{\sqrt{\rho_k}}
\sum_{\tilde k=1}^{k}
\sqrt{\rho_{\tilde k}-\rho_{\tilde k-1}}\,
\frac{\sqrt{\rho_{\tilde k}}\,\mathrm{LR}_{\tilde k}
-\sqrt{\rho_{\tilde k-1}}\,\mathrm{LR}_{\tilde k-1}}
{\sqrt{\rho_{\tilde k}-\rho_{\tilde k-1}}}
=\mathrm{LR}_k .
\]

也就是说，**事件数按计划走时，组合检验退化为普通 log-rank**；事件数偏离计划时，组合统计量用固定权重把各阶段增量重新加权，从而保持水平。这正是 (10.3) 要固定权重、而不能用观测 $d_k$ 现场算权重的原因：后者会让检验统计量依赖期中数据，破坏组合检验的水平。

> **教学补充（与成组序贯的关系）**：若各阶段计划事件数等距，$\rho_k=k\rho_1$，则 $w_k\equiv\sqrt{\rho_1}$、$W_k=\sqrt{k\rho_1}$，$\tilde Z_k$ 就是 $k$ 个独立增量的等权平均。此时组合检验与第 2 章的等规模成组序贯设计一一对应；边界可取 OF、Pocock 或任意 $\alpha$ 消耗边界。第 10.4 节的示例正是这种情形：计划 40/80/120 事件，$w_1=w_2=w_3=1/\sqrt3$。

### 10.1.2　在第二阶段施加左截断

上一小节的 $p_2$ 由「累计 log-rank 的增量」构造。Jahn-Eimermacher 与 Ingel (2009) 给出另一种构造：**直接只用第二阶段观测到的事件**算 $p_2$，办法是对期中前入组、期中后仍在随访的患者施加**左截断**与**右删失**。思想可追溯到 Keiding 等 (1987)：把探索性研究中的患者复用到后续确证性研究时，只要正确设置风险区间，经验似然可以因式分解，两段数据独立。

设患者 $i$ 的入组日历时间为 $R_i$，从入组到事件的时间为 $X_i$，从入组到删失的时间为 $C_i$，三者独立；观测值为 $r_i,x_i,c_i$。两次期中/最终分析时点为 $t_1<t_2$。

**第一阶段数据**（只纳入 $r_i<t_1$ 的患者）：

\[
y_{i,1}=\min\{x_i,c_i,t_1-r_i\},\qquad
\delta_{i,1}=\mathbb 1_{\{x_i\le\min\{c_i,\,t_1-r_i\}\}} ,
\]

风险区间为 $(0;\,y_{i,1}]$。含义是：第一阶段在 $t_1$ 处「截断」，患者若到 $t_1$ 仍未发生事件，就在随访时间 $t_1-r_i$ 处右删失。风险集里只算 $t_1$ 之前的时间。

**第二阶段数据**（只纳入 $r_i+\min\{x_i,c_i\}>t_1$ 的患者，即期中之后仍有事件风险的人）：

\[
y_{i,2}=\min\{x_i,c_i,t_2-r_i\},\qquad
\delta_{i,2}=\mathbb 1_{\{x_i\le\min\{c_i,\,t_2-r_i\}\}} ,
\]

风险区间为 $(t_1-r_i;\,y_{i,2}]$。含义是：患者在 $t_1-r_i$ 之前的时间已经贡献给第一阶段，第二阶段只从期中之后开始「重新进入风险集」；若事件发生在期中之前，则 $y_{i,2}\le t_1-r_i$，风险区间为空，不进入第二阶段。

> **记号提醒**：$y_{i,2}$ 与 $y_{i,1}$ 都是从**入组**起算的随访时间，不是从期中起算。左截断点是 $t_1-r_i$，右端是 $y_{i,2}$。软件里用计数过程格式写成 `start = t1 - r_i`、`stop = y_i2`、`event = δ_i2`；R 的 `Surv(start, stop, event)` 与 SAS 的 `(start, stop]` 语法都直接支持。

两阶段试验的患者因此分为三类：

| 组 | 入组时间 | 事件/删失时间 | 第一阶段数据 | 第二阶段数据 |
|---|---|---|---|---|
| 1 | $r_i<t_1$ | 在 $t_1$ 前事件或删失 | 完整观测，$y_{i,1}=x_i$ 或 $c_i$ | 无 |
| 2 | $r_i\ge t_1$ | 任意 | 无 | 从入组起完整观测，无左截断 |
| 3 | $r_i<t_1$ | 在 $t_1$ 后事件或删失 | 在 $t_1$ 处右删失，$y_{i,1}=t_1-r_i$，$\delta_{i,1}=0$ | 左截断于 $t_1-r_i$，之后的事件/删失计入 |

第三组是全部麻烦的来源：他们在第一阶段只贡献「活到期中」这一条删失信息，在第二阶段又贡献期中之后的信息。Keiding 等 (1987) 通过对经验似然作因式分解证明：按上述方式定义的两阶段数据是独立的；因此两阶段的 log-rank 检验与 p 值也独立。**注意，这个独立性不是「患者互不重叠」带来的，而是「风险区间不重叠」带来的。**

两种构造 $p_2$ 的方式对照：

| 维度 | 独立增量 (10.1) | 左截断 (10.1.2) |
|---|---|---|
| 第二阶段用了谁 | 全部累计信息，减去第一阶段的加权贡献 | 只用期中之后的风险区间 |
| 第一阶段数据 | 期中前右删失 | 期中前右删失（相同） |
| 第二阶段风险区间 | 从入组起累计 | 从 $t_1-r_i$ 起，左截断 |
| 独立性来源 | 增量正交 + 大样本近似 | 经验似然因式分解（精确） |
| 软件实现 | 需要两次 log-rank 与增量公式 | 计数过程 `start, stop` 直接拟合 |
| 常见场景 | 组合检验的标准做法；rpact 默认 | 需要「只用第二阶段事件」时；复杂入组/删失 |

> **教学提醒**：左截断进路看起来更「干净」，但它对入组过程与删失机制的假定更强；实际试验中两种进路给出的 $p_2$ 通常接近，但不会完全相同。无论用哪一种，**第一阶段的 $p_1$ 都只能基于期中前的数据**，不能把期中后才发生的事件偷偷算进第一阶段。

## 10.2　对用于适应性调整的信息施加限制

10.1 解决了「怎样把生存数据切成独立的两段」。但自适应设计还有第二个问题：**期中看到的哪些信息可以用来决定「第二阶段怎么做」？** 在正态试验里，答案很宽：样本均值、方差、基线都可以；在生存试验里，答案窄得多。

Bauer 与 Posch (2004) 指出：对生存设计，期中分析时**只有两类信息可以用于后续规划**：

1. 所有期中患者的**删失生存时间**（含事件时间），以及
2. 由这些数据算出的**第一阶段 log-rank 统计量**。

**仍在风险集中、尚未发生事件且未被删失的患者的其他信息**——基线特征、次要终点、替代终点、安全性指标——都不能用来做调整。原因在于：这些信息可能与第二阶段的生存时间相关。如果相关，期中就能「预测」哪些患者即将发生事件；据此调整样本量或边界，等于用未来信息做决策，条件错误率不再受控。Bauer 与 Posch 的最坏情形例子（替代终点与生存完全相关）显示，I 类错误可以膨胀到标称水平的**两倍**。实际中不太可能这么极端，但方向是明确的：**不要碰这类信息**。

如果确实想用生存数据以外的信息，必须让第二阶段的 p 值**以该信息为条件**：

- 信息是分类变量：按它**分层**，在每层内做检验再合并（Brannath 等 2009b；Brückner 等 2018）；
- 信息是连续变量：用**回归模型**，但水平控制依赖模型设定正确；
- 多个事件终点（总生存、无进展生存）：用**多状态模型 + 鞅论**，要求事件时间具有马尔可夫性，检验「转移强度相同」的原假设（Schmidt 等 2018；Danzer 等 2022, 2023）；
- Feld 等 (2021)：允许拒绝域与样本量重算规则基于期中的 log-rank 统计量，以及期中之前某个时点的累积风险率之差。

另一条思路是**按患者拆分**（patient-wise splitting，Jenkins 等 2011）：

- 第一阶段的 $p_1$ 用期中前入组患者的**全部随访数据**；
- 第二阶段的 $p_2$ 只用期中后入组患者的数据。

这保证了两个 p 值来自互不重叠的患者队列，独立性一目了然。但代价有两条，而且都不轻：

1. **$p_1$ 在期中时算不出来**。要等期中前入组的患者全部随访完成（可能到试验结束），因此不能用于期中早期决策，只能用于最终的组合检验。
2. **第一阶段患者的随访时间必须保持预先设定**。若调整导致试验延长，这些患者多出来的随访信息必须被忽略。从伦理与推断角度都不利。

Jörgens 等 (2019) 用「数据三向拆分」解决了第一个问题，可以做期中检验；第二个问题仍未解决。

与之相对的是**按随访时间拆分**（follow-up-wise splitting），也就是 10.1.1 的独立增量进路：第一阶段的 $p_1$ 来自期中患者的右删失数据，第二阶段的 $p_2$ 来自增量统计量。Magirr 等 (2014a, 2016) 证明：若想用期中时任一疗效/安全性终点的数据做调整，对临界边界作**最坏情形调整**可以保证 I 类错误，但会损失功效。

其他相关情形：

- **超量**（overrunning）：恰在期中前入组的患者，其数据来不及用于期中决策；这些「延迟应答」在经典成组序贯中由 Hampson 与 Jennison (2013) 讨论（见第 3.5 节）。
- 有些方法要求对生存时间与短期次要终点的**联合分布**建模（Di Scala 与 Glimm 2011；Stallard 2010），模型错了水平就不保。

> **一句话总结 10.2**：在生存试验里，「用什么信息做调整」不是统计口味问题，而是水平控制问题。安全做法是只用删失生存时间与 log-rank 统计量；想多用信息，就得付建模或分层的代价。

## 10.3　样本量重新评估规则

生存试验的样本量计算通常分两步：

1. 由目标功效与假定风险比确定所需**事件数** $d_f$；
2. 由生存分布、入组速度、随访计划推算达到 $d_f$ 所需的**患者数**与**日历时间**。

期中重估既可以直接改事件数目标，也可以改患者数/随访时间。两者最终都落到「还需要多少事件」。最自然的依据是**条件检验效能**（CP），而不是整体功效：给定截至目前的生存数据，按某个假定风险比 $\omega_a$ 继续，最终在后续阶段拒绝 $H_0$ 的概率。

若只剩一个阶段，或只关心**下一阶段**的 CP，所需额外事件数有闭式解。对反正态组合 (10.2)，给定分配比 $r$，

\[
d_k-d_{k-1}=
\frac{(1+r)^2}{r}\,
\frac{\left(\Phi^{-1}(\mathrm{cp})+
\left(\Big(\sum_{\tilde k=1}^{k}w_{\tilde k}^2\Big)^{1/2}u_k
-\sum_{\tilde k=1}^{k-1}w_{\tilde k}z_{\tilde k}\right)\Big/w_k\right)^2}
{\big(\ln\omega_a\big)^2},
\tag{10.4}
\]

其中 $u_k$ 是第 $k$ 阶段的临界值，$z_{\tilde k}$ 由 (10.1) 给出，$\omega_a$ 是假定的风险比。这就是 Schoenfeld (1981) 样本量公式在期中重估中的版本。

> **符号陷阱**：(10.4) 默认 $z$ 以「有益方向为正」。原书正文用 $H_1:\theta>0$，所以 $z$ 为正；本讲示例用 $H_1:\omega<1$，观测到的 $\mathrm{LR}$ 为负，必须取 $z=|\mathrm{LR}|$ 或把 $\ln\omega_a$ 的符号一起翻，否则会得到荒谬的事件数。复算脚本里显式用 `abs(z1)`，并在注释中说明。

对 $r=1$（等分配），$(1+r)^2/r=4$，公式化为

\[
d_k-d_{k-1}=
4\,\frac{\left(\Phi^{-1}(\mathrm{cp})+
\big(W_k u_k-\sum_{\tilde k<k}w_{\tilde k}z_{\tilde k}\big)/w_k\right)^2}
{(\ln\omega_a)^2}.
\]

若关心的是**所有后续阶段**的整体 CP，则不能用一元正态闭式，而要用多元正态积分：在给定事件数与假定 $\omega_a$ 下，计算「第二阶段或第三阶段……至少有一次越过边界」的概率；对目标 CP 反解事件数时用线性搜索。一个常用的捷径是把 (10.4) 里的 $u_k$ 换成最后一个阶段的临界值 $u_K$；多数情形下这给出所需事件数的一个**下界**（即偏乐观的近似）。

用 10.4 节示例的数据算一张表（$z_1=-1.865$、$w=1/\sqrt3$、$u_2=2.4544$、$r=1$）：

| 假定 $\omega_a$ | 下一阶段 CP=0.80 所需额外事件 | 下一阶段 CP=0.90 | 整体 CP=0.80 所需额外事件 |
|---|---:|---:|---:|
| 0.70 | 188.4 | 262.2 | 117.5 |
| 0.60 | 91.8 | 127.8 | 57.3 |
| 0.50 | 49.9 | 69.4 | 31.1 |
| 0.40 | 28.5 | 39.7 | — |

读法有三条：

1. **$\omega_a$ 越接近 1，所需事件数爆炸**。这不是公式的毛病，而是「要在很小的效应下达到 80% 功效」本身就需要极大信息量。
2. **(10.4) 只回答「下一阶段」**。整体 CP 允许在第二阶段或第三阶段拒绝，多一次机会，所以所需事件数明显更少（0.70 时 117.5 对 188.4）。
3. 期中重估的常见做法是对 $\omega_a$ 取两个值：观测估计 $\hat\omega$（全数据）与预先指定的**最小相关风险比**；再对一系列 $\omega_a$ 画 CP 曲线，看结论是否稳健。案例 10.1 正是这样做的。

## 10.4　风险比的估计

### 10.4.1　未调整估计与期望关系

在第 $k$ 阶段，给定 $\mathrm{LR}_k$、事件数 $d_k$ 与分配比 $r_k$（治疗组 1 与组 2 的随机化比例），风险比的未调整估计为

\[
\hat\omega=
\exp\left(
\frac{\mathrm{LR}_k}{\sqrt{d_k}}\,
\frac{1+r_k}{\sqrt{r_k}}
\right).
\tag{10.5}
\]

它来自

\[
\mathrm E(\mathrm{LR}_k)=
\sqrt{d_k}\,\frac{\sqrt{r_k}}{1+r_k}\,\ln\omega .
\tag{10.6}
\]

把 (10.6) 反解并把 $\ln\omega$ 换成 $\mathrm{LR}_k/\sqrt{d_k}\cdot(1+r_k)/\sqrt{r_k}$，就得到 (10.5)。这个估计在**风险比接近 1**、且两组**风险集人数大致相等**时比较合理；风险比很小时，指数变换会放大偏差。

### 10.4.2　重复置信区间

考虑一个**不因 $H_0$ 提前停止**的自适应成组序贯设计。给定双侧水平 $\alpha$（或单侧 $\alpha/2$）下的临界值 $u_1,\ldots,u_K$，风险比 $\omega$ 的近似双侧 $(1-\alpha)100\%$ 重复置信区间为

\[
\exp\left(
\frac{\sum_{\tilde k=1}^{k}w_{\tilde k}z_{\tilde k}}{h}
\pm
\frac{u_k\Big(\sum_{\tilde k=1}^{k}w_{\tilde k}^2\Big)^{1/2}}{h}
\right),
\tag{10.7}
\]

其中 $z_{\tilde k}$ 由 (10.1) 给出，

\[
h=\sum_{\tilde k=1}^{k}
\frac{w_{\tilde k}}{\sqrt{d_{\tilde k}-d_{\tilde k-1}}}
\left(
d_{\tilde k}\frac{\sqrt{r_{\tilde k}}}{1+r_{\tilde k}}
-d_{\tilde k-1}\frac{\sqrt{r_{\tilde k-1}}}{1+r_{\tilde k-1}}
\right),
\qquad d_0=r_0=0 .
\]

(10.7) 的推导与第 4 章的 RCI 相同：找使 $\tilde z_k-\mathrm E(\tilde Z_k)\le u_k$ 的 $\omega$ 值。由于 $\mathrm E(\tilde Z_k)\propto\ln\omega$，解出来就是 $\ln\omega$ 的一个对称区间，再指数变换回 $\omega$。

几条性质：

- 区间只依赖观测到的 $\mathrm{LR}_{\tilde k}$、$d_{\tilde k}$、$r_{\tilde k}$，不依赖停止规则，所以每次期中都能报；
- 它**偏保守**：同时覆盖多个分析时点，覆盖率通常高于名义水平；
- $r_k$ 可以随阶段变化，因此区间能反映「风险集人数不恒定」；
- 对数区间的**中点**可以作为 $\ln\omega$ 的一个点估计（见第 9.3 节），但它不是中位无偏估计；
- Wassmer (2006) 的模拟显示，指数生存下 (10.7) 的覆盖率令人满意；Ligges (2012) 进一步考察了删失、并列与不同生存分布。

> **无效边界警告**：(10.7) 的前提是「没有因 $H_0$ 提前停止」。若设计含**约束性无效边界**（binding futility），实际停止规则改变了样本空间，RCI 的水平需要重新校准；非约束性无效边界则不影响 (10.7) 的有效性，但实际执行中若真的停了，区间不再有意义。

### 10.4.3　最终 p 值、CI 与中位无偏估计

若试验在第二阶段就拒绝了 $H_0$，且**没有做样本量改动**，可以按第 9 章的分阶段排序给出最终 p 值、最终 CI 与中位无偏估计。三阶段以上设计要特别小心：这些量只在「观测信息接近计划信息、且未改样本量」时有效；一旦改了样本量，分阶段排序的样本空间变了，第 9 章的公式不再直接适用。

原书示例正是这种「观测信息接近计划」的情形：计划 40/80/120 事件，实际第一阶段 41 个、第二阶段累计 86 个。因此：

- 用组合检验算出的 $\tilde Z_2$ 与普通 log-rank 很接近（因 $d_k\approx\rho_k$）；
- 但重复 p 值与 RCI 仍按组合检验算，和常规检验的对应结果略有差异；
- 检验结果与相关量和基于 $\alpha$ 消耗函数的设计**相同或非常接近**。

### 10.4.4　案例 10.1：三阶段 OF 生存试验的完整链条

**设计**：三阶段 OF，单侧 $\alpha=0.025$，最多 120 个事件，期中在等距信息分数处（40、80 事件）。计划事件数 $\rho=(40,80,120)$，固定权重

\[
w_1=w_2=w_3=\frac{\sqrt{40}}{\sqrt{120}}=\frac1{\sqrt3}.
\]

由 OF 形状 $u_k=c\sqrt{3/k}$ 与水平条件 $1-F(u_1,u_2,u_3)=0.025$ 解得

\[
c=2.0040,\qquad
(u_1,u_2,u_3)=(3.4711,\;2.4544,\;2.0040).
\]

**第一次期中**：观测到 41 个事件，$\mathrm{LR}_1=-1.865$。按负值有益的方向，分阶段 p 值为

\[
p_1=\Phi(-1.865)=0.0311 .
\]

未调整风险比估计 (10.5)：

\[
\hat\omega=\exp\left(\frac{-1.865}{\sqrt{41}}\times2\right)=0.5585 .
\]

95% RCI 由 (10.7)：

\[
h_1=\frac{w_1\sqrt{41}}{2}=1.8484,\qquad
\mathrm{RCI}_1=\exp\left(\frac{w_1z_1}{h_1}\pm\frac{u_1W_1}{h_1}\right)
=(0.1889;\;1.6515).
\]

区间包含 1，与「不拒绝、继续第二阶段」一致。重复 p 值（反解 OF 族使 $u_1(\alpha')=1.865$）为 $0.1758$。**注意它不是 $0.0311$**：分阶段 p 衡量「这个早期结果在整个样本空间有多极端」，重复 p 衡量「保持 OF 形状，要把第一阶段边界降到 1.865 需要多大的整体 $\alpha$」。两者口径不同，不能混用。

**条件检验效能**：按 $\hat\omega=0.5585$ 与预定的后续 40+40 事件（$d=(41,81,121)$），

\[
\mathrm{CP}(\hat\omega)=0.9340,
\]

即最终阶段拒绝的概率高于 93%，不需要增加计划信息。作为对照：$\mathrm{CP}(0.6)=0.8827$、$\mathrm{CP}(0.7)=0.6942$、$\mathrm{CP}(1)=0.1469$。最后一行说明 CP 不是「功效」：即使在 $H_0$ 下，已经观察到 $-1.865$ 的期中结果后，后续仍有约 15% 的机会最终越过边界。

**第二次期中**：累计 86 个事件，$\mathrm{LR}_2=-2.510$。由 (10.1) 与 (10.2)：

\[
z_2=\frac{\sqrt{86}(-2.510)-\sqrt{41}(-1.865)}{\sqrt{45}}=-1.6897,
\]

\[
\tilde Z_2=\frac{w_1z_1+w_2z_2}{W_2}
=\frac{-1.865-1.6897}{\sqrt2}
=-2.5136 .
\]

$|-2.5136|>u_2=2.4544$，在第二阶段拒绝 $H_0$。95% RCI 为

\[
(0.3424;\;0.9873),
\]

不含 1，与拒绝一致；重复 p 值为 $0.0222<0.025$。

**最终量**（分阶段排序，且未改样本量）：单侧 p $=0.00609$，95% CI $(0.3811;0.8884)$，中位无偏估计 $0.5817$。这些数不是原书正文印出的，而是本讲按第 9 章公式的复算；原书只说明 rpact 会提供它们，并提醒三阶段以上需「未改样本量」才有效。

**与 $\alpha$ 消耗设计的对照**：按实际信息分数 $41/120$、$86/120$ 做 OF $\alpha$ 消耗，得到边界 $(3.3531,2.3212,2.0289)$；阶段 1 不拒绝（$1.865<3.3531$），阶段 2 拒绝（$2.510>2.3212$）。结论与组合检验相同，边界数值非常接近。

**汇总表**：

| 量 | 原书正文/示例 | 本讲复算 | 说明 |
|---|---:|---:|---|
| 阶段 1 p 值 | 0.0311 | 0.031091 | $\Phi(-1.865)$ |
| 估计风险比 $\hat\omega$ | 0.558 | 0.558485 | (10.5)，$r=1$ |
| 条件效能 $\mathrm{CP}(\hat\omega)$ | 高于 93% | 0.9340 | $d=(41,81,121)$ |
| 阶段 2 增量 $z_2$ | 未印 | $-1.6897$ | (10.1) |
| 组合统计量 $\tilde Z_2$ | 未印 | $-2.5136$ | (10.2) |
| 阶段 2 边界 | 未印 | $-2.4544$ | OF 三阶段设计 |
| 阶段 1 RCI | 未印（称与决策一致） | $(0.1889;1.6515)$ | (10.7) |
| 阶段 2 RCI | 未印（称与决策一致） | $(0.3424;0.9873)$ | (10.7) |
| 阶段 1 重复 p | 未印 | 0.1758 | 反解 OF 边界 |
| 阶段 2 重复 p | 未印 | 0.0222 | 反解 OF 边界 |
| 最终 p 值 | 未印 | 0.00609 | 分阶段排序 |
| 最终 95% CI | 未印 | $(0.381;0.888)$ | 分阶段排序 |
| 中位无偏估计 | 未印 | 0.582 | 分阶段排序 |

> **为什么最终 CI 的上限 0.888 比阶段 2 RCI 的 0.987 更窄？** 两者不是同一把尺子。RCI 要同时覆盖所有可能的中期查看，偏保守；最终 CI 只在「第二阶段拒绝、且不改变样本量」的样本空间里按分阶段排序反演，信息利用更充分。报告时要写清用的是哪一种区间。

## 交互演示

下面三张图都可以拖动/切换。图 10.1 是 10.1.2 的随访拆分（教学构造数据）；图 10.2 是 10.3 的条件检验效能（原书 rpact 条件效能图的教学重绘）；图 10.3 是 10.4 的 RCI 与最终量（按 (10.7) 与第 9 章公式在浏览器内实时复算）。

<div class="viz" data-viz id="viz-10-timeline">
  <div class="viz-head">
    <p class="viz-title">教程图 10.1　按随访时间拆分：三类患者与左截断</p>
    <p class="viz-sub">14 名教学构造患者的入组时间、事件/删失时间与期中时点 $t_1$。拖动 $t_1$ 观察患者在三类之间的移动；跨期患者的第一阶段在 $t_1-r_i$ 处右删失，第二阶段从 $t_1-r_i$ 起左截断。教学构造，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v10t-t1">期中时点 t₁（月）</label><input type="range" id="v10t-t1" min="6" max="16" step="0.5" value="10"><output id="v10t-t1v">10.0</output></div>
    </div>
    <div id="v10-timeline" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v10t-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>第一阶段随访（在 t₁ 右删失）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>第二阶段随访（在 t₁ − rᵢ 左截断）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>事件</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>删失</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v10-timeline");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var t1El = document.getElementById("v10t-t1");
    var t1Out = document.getElementById("v10t-t1v");
    var read = document.getElementById("v10t-readout");
    var R = [0, 0.8, 1.6, 2.4, 3.2, 4.0, 4.8, 5.6, 6.4, 7.2, 8.0, 9.0, 11.0, 12.5];
    var X = [7.5, 4.2, 14.0, 5.0, 11.5, 3.2, 18.0, 8.6, 5.4, 13.0, 6.8, 15.5, 9.0, 6.0];
    var C = [Infinity, Infinity, 10.0, Infinity, Infinity, Infinity, 12.0, Infinity,
             Infinity, 9.0, Infinity, Infinity, Infinity, 4.0];
    var T2 = 24;
    function draw() {
      var t1 = parseFloat(t1El.value);
      t1Out.textContent = t1.toFixed(1);
      host.innerHTML = "";
      var ch = new G.Chart(host, {
        height: 380,
        margin: { top: 18, right: 26, bottom: 46, left: 92 },
        xLabel: "日历时间（月）", yLabel: "",
        xDomain: [0, 24.5], yDomain: [0, 14.8],
        xTicks: 6, yTickValues: [], yGrid: false,
        xFormat: function (v) { return v.toFixed(0); }
      });
      ch.setScales([0, 24.5], [0, 14.8]).axes();
      var n1 = 0, n2 = 0, n3 = 0;
      for (var i = 0; i < R.length; i++) {
        var yy = 14 - i;
        var obs = Math.min(X[i], C[i], T2 - R[i]);
        var ev = X[i] <= C[i] && X[i] <= T2 - R[i];
        var end = R[i] + obs;
        var grp;
        if (R[i] < t1) grp = end < t1 ? 1 : 3; else grp = 2;
        if (grp === 1) n1++; else if (grp === 2) n2++; else n3++;
        ch.text(86, ch.y(yy), "P" + (i + 1), { anchor: "end", size: 11 });
        // stage 1 segment
        if (R[i] < t1) {
          var e1 = Math.min(end, t1);
          ch.line([[R[i], yy], [e1, yy]], { color: "var(--series-1)", width: 4, opacity: 0.85 });
        }
        // stage 2 segment
        if (end > t1) {
          var s2 = Math.max(R[i], t1);
          ch.line([[s2, yy], [end, yy]], { color: "var(--series-2)", width: 4, opacity: 0.85 });
        }
        // interim censoring tick for crossers
        if (R[i] < t1 && end >= t1) {
          ch.line([[t1, yy - 0.22], [t1, yy + 0.22]], { color: "var(--ink-3)", width: 1.5 });
        }
        // endpoint
        if (ev) {
          ch.dots([[end, yy]], { color: "var(--series-3)", r: 4.2 });
        } else {
          ch.line([[end, yy - 0.28], [end, yy + 0.28]], { color: "var(--ink-3)", width: 2 });
        }
      }
      ch.vline(t1, { color: "var(--ink-3)", label: "t₁ = " + t1.toFixed(1) });
      // subject 8: r=5.6, x=8.6
      var r = 5.6, x = 8.6, obs8 = 8.6, end8 = r + obs8;
      var msg;
      if (r >= t1) {
        var y2a = Math.min(obs8, T2 - r);
        msg = "患者 P8（r=5.6，事件 x=8.6）在 t₁=" + t1.toFixed(1) +
          " 时尚未入组：只进入第二阶段；y₂=" + y2a.toFixed(1) + "，δ₂=1，风险区间 (0; " + y2a.toFixed(1) + "]。" +
          " 三类计数：第一类 " + n1 + "、第二类 " + n2 + "、第三类 " + n3 + "。";
      } else if (end8 < t1) {
        msg = "患者 P8（r=5.6，事件 x=8.6）的事件发生在 t₁=" + t1.toFixed(1) +
          " 之前：只进入第一阶段；y₁=8.6，δ₁=1，风险区间 (0; 8.6]。" +
          " 三类计数：第一类 " + n1 + "、第二类 " + n2 + "、第三类 " + n3 + "。";
      } else {
        var y1 = t1 - r;
        msg = "患者 P8（r=5.6，事件 x=8.6）跨越期中：第一阶段 y₁=" + y1.toFixed(1) +
          "、δ₁=0，风险区间 (0; " + y1.toFixed(1) + "]；第二阶段 y₂=8.6、δ₂=1，风险区间 (" +
          y1.toFixed(1) + "; 8.6]。同一患者、两个不重叠的风险区间。" +
          " 三类计数：第一类 " + n1 + "、第二类 " + n2 + "、第三类 " + n3 + "。";
      }
      read.textContent = msg;
    }
    t1El.addEventListener("input", draw);
    draw();
    host.__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>

<div class="viz" data-viz id="viz-10-cp">
  <div class="viz-head">
    <p class="viz-title">教程图 10.2　条件检验效能：整体 CP 与「下一阶段」CP</p>
    <p class="viz-sub">案例 10.1 的阶段 1 数据（$\mathrm{LR}_1=-1.865$、$d_1=41$）与 OF 边界 $(3.471,2.454,2.004)$。拖动「额外事件数」与「读取点 $\omega_a$」，曲线在浏览器内按独立增量与多元正态重算。原书 rpact 条件效能图的教学重绘，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v10c-n">额外事件数（阶段 2+3）</label><input type="range" id="v10c-n" min="20" max="240" step="10" value="80"><output id="v10c-nv">80</output></div>
      <div class="ctl"><label for="v10c-om">读取点 ωₐ</label><input type="range" id="v10c-om" min="0.40" max="0.95" step="0.0005" value="0.5585"><output id="v10c-omv">0.559</output></div>
    </div>
    <div id="v10-cp" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v10c-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>整体 CP（阶段 2 或 3 拒绝）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>仅下一阶段 CP</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>读取点</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v10-cp");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var nEl = document.getElementById("v10c-n");
    var omEl = document.getElementById("v10c-om");
    var nOut = document.getElementById("v10c-nv");
    var omOut = document.getElementById("v10c-omv");
    var read = document.getElementById("v10c-readout");
    var U1 = 3.471091, U2 = 2.454432, U3 = 2.004036, Z1 = -1.865, D1 = 41;
    function cpParts(om, N) {
      var d2 = D1 + N / 2, d3 = D1 + N;
      var mu2 = Math.sqrt(d2 - D1) / 2 * Math.log(om);
      var mu3 = Math.sqrt(d3 - d2) / 2 * Math.log(om);
      var a2 = -U2 * Math.SQRT2 - Z1;
      var a3 = -U3 * Math.sqrt(3) - Z1;
      var p2 = G.pnorm(a2 - mu2);
      var n = 120, lo = a2, hi = a2 + 8, h = (hi - lo) / n, s = 0;
      for (var i = 0; i <= n; i++) {
        var x = lo + i * h;
        var w = (i === 0 || i === n) ? 1 : (i % 2 ? 4 : 2);
        s += w * G.dnorm(x - mu2) * G.pnorm(a3 - x - mu3);
      }
      var p3 = s * h / 3;
      return { overall: p2 + p3, next: p2 };
    }
    function requiredN(om, target) {
      var lo = 1, hi = 400, m, i;
      for (i = 0; i < 50; i++) {
        m = (lo + hi) / 2;
        if (cpParts(om, m).overall < target) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function draw() {
      var N = parseFloat(nEl.value), omRead = parseFloat(omEl.value);
      nOut.textContent = N.toFixed(0);
      omOut.textContent = omRead.toFixed(3);
      host.innerHTML = "";
      var ch = new G.Chart(host, {
        height: 360,
        margin: { top: 18, right: 24, bottom: 46, left: 56 },
        xLabel: "假定的风险比 ωₐ", yLabel: "条件检验效能 CP",
        xDomain: [0.35, 1.0], yDomain: [0, 1],
        xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      ch.setScales([0.35, 1.0], [0, 1]).axes();
      var c1 = [], c2 = [], x;
      for (x = 0.35; x <= 1.0001; x += 0.01) {
        var p = cpParts(x, N);
        c1.push([x, p.overall]);
        c2.push([x, p.next]);
      }
      ch.line(c1, { color: "var(--series-1)", width: 2.4 });
      ch.line(c2, { color: "var(--series-2)", width: 2.4, dash: "5 4" });
      ch.vline(0.558485, { color: "var(--ink-3)", label: "ω̂ = 0.558" });
      ch.hline(0.8, { color: "var(--line-strong)", dash: "3 4", label: "0.80" });
      var pr = cpParts(omRead, N);
      ch.dots([[omRead, pr.overall]], { color: "var(--series-3)", r: 5 });
      var req = requiredN(omRead, 0.8);
      read.textContent = "额外 " + N + " 事件（d = 41/" + (D1 + N / 2) + "/" + (D1 + N) +
        "）：在 ωₐ=" + omRead.toFixed(3) + " 处，整体 CP=" + pr.overall.toFixed(3) +
        "，下一阶段 CP=" + pr.next.toFixed(3) + "；整体 CP 达到 0.80 约需 " + req.toFixed(0) +
        " 个额外事件。按 ω̂=0.558 与计划 80 个额外事件，整体 CP=" +
        cpParts(0.558485, 80).overall.toFixed(3) + "（书中「高于 93%」）。";
    }
    nEl.addEventListener("input", draw);
    omEl.addEventListener("input", draw);
    draw();
    host.__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>

<div class="viz" data-viz id="viz-10-rci">
  <div class="viz-head">
    <p class="viz-title">教程图 10.3　风险比的 RCI 与最终区间</p>
    <p class="viz-sub">案例 10.1：阶段 1 固定（$\mathrm{LR}_1=-1.865$、$d_1=41$），拖动阶段 2 的 $\mathrm{LR}_2$，按 (10.7) 重算 95% RCI；最终 CI 按第 9 章分阶段排序在浏览器内求解（仅默认「未改样本量」前提下有效）。教学复算，非原书 rpact 输出。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v10r-lr2">阶段 2 累计 LR₂</label><input type="range" id="v10r-lr2" min="-3.20" max="-1.20" step="0.005" value="-2.510"><output id="v10r-lr2v">-2.510</output></div>
    </div>
    <div id="v10-rci" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v10r-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>阶段 1 RCI</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>阶段 2 RCI</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>最终 CI</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v10-rci");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var lrEl = document.getElementById("v10r-lr2");
    var lrOut = document.getElementById("v10r-lr2v");
    var read = document.getElementById("v10r-readout");
    var U1 = 3.471091, U2 = 2.454432, U3 = 2.004036;
    var Z1 = -1.865, D1 = 41, D2 = 86, W1 = 1 / Math.sqrt(3), W2 = Math.sqrt(2 / 3);
    // 阶段 2 重复 p 的插值表（R 复算，|Z~2| -> p，0.05 步长）
    var GX = [1.00,1.05,1.10,1.15,1.20,1.25,1.30,1.35,1.40,1.45,1.50,1.55,1.60,1.65,1.70,1.75,1.80,1.85,1.90,1.95,2.00,2.05,2.10,2.15,2.20,2.25,2.30,2.35,2.40,2.45,2.50,2.55,2.60,2.65,2.70,2.75,2.80,2.85,2.90,2.95,3.00,3.05,3.10,3.15,3.20,3.25,3.30,3.35,3.40,3.45,3.50];
    var GP = [0.26917,0.25271,0.23693,0.22182,0.20740,0.19365,0.18057,0.16816,0.15639,0.14526,0.13474,0.12483,0.11549,0.10672,0.09848,0.09077,0.08355,0.07680,0.07051,0.06465,0.05920,0.05414,0.04944,0.04509,0.04107,0.03736,0.03393,0.03078,0.02788,0.02522,0.02279,0.02056,0.01852,0.01666,0.01497,0.01343,0.01203,0.01076,0.00961,0.00857,0.00764,0.00679,0.00603,0.00535,0.00474,0.00419,0.00370,0.00327,0.00288,0.00253,0.00222];
    function repP(x) {
      if (x <= GX[0]) return GP[0];
      if (x >= GX[GX.length - 1]) return GP[GP.length - 1];
      for (var i = 1; i < GX.length; i++) {
        if (x <= GX[i]) {
          var t = (x - GX[i - 1]) / (GX[i] - GX[i - 1]);
          return GP[i - 1] + t * (GP[i] - GP[i - 1]);
        }
      }
      return GP[GP.length - 1];
    }
    function bvn(a, b, rho, ma, mb) {
      return G.bvnRect(-Infinity, a, -Infinity, b, rho, ma, mb);
    }
    function tails(theta, zt) {
      var m1 = Math.sqrt(D1) / 2 * theta;
      var m2 = (Math.sqrt(D1) / 2 + Math.sqrt(D2 - D1) / 2) * theta / Math.SQRT2;
      var rho = 1 / Math.SQRT2;
      var lo = G.pnorm(-U1 - m1) + (bvn(U1, zt, rho, m1, m2) - bvn(-U1, zt, rho, m1, m2));
      var up = (1 - G.pnorm(U1 - m1)) +
        ((G.pnorm(U1 - m1) - G.pnorm(-U1 - m1)) -
         (bvn(U1, zt, rho, m1, m2) - bvn(-U1, zt, rho, m1, m2)));
      return { lower: lo, upper: up };
    }
    function bisect(f, target, lo, hi) {
      var m, i;
      for (i = 0; i < 60; i++) {
        m = (lo + hi) / 2;
        if (f(m) < target) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function bisectDec(f, target, lo, hi) {
      var m, i;
      for (i = 0; i < 60; i++) {
        m = (lo + hi) / 2;
        if (f(m) > target) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function draw() {
      var LR2 = parseFloat(lrEl.value);
      lrOut.textContent = LR2.toFixed(3);
      var z2 = (Math.sqrt(D2) * LR2 - Math.sqrt(D1) * Z1) / Math.sqrt(D2 - D1);
      var zt = (W1 * Z1 + W1 * z2) / W2;
      var h2 = W1 * Math.sqrt(D1) / 2 + W1 * Math.sqrt(D2 - D1) / 2;
      var mid = Math.exp((W1 * Z1 + W1 * z2) / h2);
      var hw = U2 * W2 / h2;
      var rci2 = [mid * Math.exp(-hw), mid * Math.exp(hw)];
      var rej = zt <= -U2;
      var pRep = repP(Math.abs(zt));
      var thetaL = bisect(function (t) { return tails(t, zt).upper; }, 0.025, -2.5, 1.0);
      var thetaU = bisectDec(function (t) { return tails(t, zt).lower; }, 0.025, -2.5, 1.0);
      var thetaM = bisectDec(function (t) { return tails(t, zt).lower; }, 0.5, -2.5, 1.5);
      var pFin = tails(0, zt).lower;
      var ciFin = [Math.exp(thetaL), Math.exp(thetaU)];
      var mue = Math.exp(thetaM);
      var rci1 = [0.1888676, 1.651448];
      var x0 = Math.log(0.15), x1 = Math.log(1.9);
      host.innerHTML = "";
      var ch = new G.Chart(host, {
        height: 320,
        margin: { top: 24, right: 26, bottom: 46, left: 100 },
        xLabel: "风险比 ω（对数刻度）", yLabel: "",
        xDomain: [x0, x1], yDomain: [-0.6, 2.6],
        xTickValues: [Math.log(0.2), Math.log(0.3), Math.log(0.5),
                      Math.log(0.7), Math.log(1.0), Math.log(1.5)],
        yTickValues: [0, 1, 2], yGrid: false,
        xFormat: function (v) { return Math.exp(v).toFixed(2); },
        yFormat: function (v) { return ["最终 CI", "阶段 2 RCI", "阶段 1 RCI"][v] || ""; }
      });
      ch.setScales([x0, x1], [-0.6, 2.6]).axes();
      function bar(y, ci, color) {
        ch.line([[Math.log(ci[0]), y], [Math.log(ci[1]), y]], { color: color, width: 7 });
        ch.dots([[Math.log(ci[0]), y], [Math.log(ci[1]), y]], { color: color, r: 4 });
      }
      bar(2, rci1, "var(--series-1)");
      bar(1, rci2, "var(--series-2)");
      bar(0, ciFin, "var(--series-3)");
      ch.vline(0, { color: "var(--ink-3)", label: "ω = 1" });
      read.textContent = "阶段 2：z₂=" + z2.toFixed(3) + "，Z̃₂=" + zt.toFixed(3) +
        "（边界 -2.454）；" + (rej ? "拒绝 H₀" : "不拒绝 H₀") +
        "；RCI=(" + rci2[0].toFixed(3) + "; " + rci2[1].toFixed(3) + ")；重复 p=" + pRep.toFixed(4) +
        "。最终量（未改样本量）：p=" + pFin.toFixed(4) +
        "，95% CI=(" + ciFin[0].toFixed(3) + "; " + ciFin[1].toFixed(3) +
        ")，中位无偏=" + mue.toFixed(3) + "。";
    }
    lrEl.addEventListener("input", draw);
    draw();
    host.__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>

## 复算记录

脚本 `code/chapter-10.R` 用 R 4.6.0 + mvtnorm 1.4.1 实跑，exit 0，约 0.15 秒。以下为原样输出：

```text
=====================================================================
 chapter-10.R  第 10 章 生存数据下的自适应设计  复算脚本
 教学实现，不是原书代码
=====================================================================

== 0. 环境 ==
R version 4.6.0 (2026-04-24) 
mvtnorm 1.4.1 ；rpact 未安装，10.4 的示例按公式重算

== 1. 设计常数（三阶段 OF，单侧 0.025，计划 40/80/120 事件）==
  c_OF = 2.004036；u = (3.471091, 2.454432, 2.004036)
  水平核验 1 - F(u) = 0.02500000（应 0.025）
  即书中示例的 OF 边界 (3.471, 2.454, 2.004)；按 u_k = c*sqrt(3/k) 形状，c=2.0040。

== 2. (10.1)–(10.3)：计划事件数下的恒等关系 ==
  固定权重 w = (0.577350, 0.577350, 0.577350)；累计 W = (0.577350, 0.816497, 1.000000)
  取 z = (-1.20, -0.85, -0.60)：LR = (-1.200000, -1.449569, -1.529978)
  Z~                = (-1.200000, -1.449569, -1.529978)
  max |Z~ - LR| = 4.44e-16（按 (10.2)/(10.3) 应恒为 0）

== 3. 第一阶段（41 事件，LR1 = -1.865，p1 = 0.0311）==
  分阶段 p1 = Phi(-1.865) = 0.031091（书中 0.0311）
  (10.5) 未调整估计 omega_hat = exp(2*LR1/sqrt(d1)) = 0.558485（书中 0.558）
  (10.6) 核验：E(LR1) = sqrt(d1)/2*ln(omega_hat) = -1.865000（= LR1）
  (10.7) h1 = 1.848423
  95% RCI（阶段 1）= (0.1889; 1.6515)；含 1：TRUE
  重复 p（阶段 1，解 u1(alpha)=1.865）= 0.175839
  判读：重复 p 远大于分阶段 p1；两者回答不同问题（第 4 章 4.1.2）。

== 4. 第二阶段（累计 86 事件，LR2 = -2.510）==
  (10.1) 增量 z2 = (sqrt(86)*(-2.510) - sqrt(41)*(-1.865))/sqrt(45) = -1.689715
  (10.2) 组合统计量 Z~2 = -2.513563；边界 -u2 = -2.454432
  拒绝 H0（omega>=1）：TRUE
  (10.7) h2 = 3.784914；95% RCI（阶段 2）= (0.3424; 0.9873)
  RCI 不含 1：TRUE（与阶段 2 拒绝一致）
  重复 p（阶段 2，解 u2(alpha)=2.5136）= 0.022163

== 5. 条件检验效能（CP）==
  CP(omega_a = 0.5585) = 0.9340（书中「高于 93%」）
  CP(omega_a = 0.6000) = 0.8827
  CP(omega_a = 0.7000) = 0.6942
  CP(omega_a = 0.8000) = 0.4684（H0 附近也不为 0，注意 CP 的条件性质）
  CP(omega_a = 1)      = 0.1469

== 6. (10.4) 下一阶段达到 CP 所需额外事件（r=1）==
  表中为阶段 2 单独达到 CP 所需额外事件（不是整体 CP）：
   omega_a   cp=0.80   cp=0.90
   0.70        188.4     262.2
   0.60         91.8     127.8
   0.50         49.9      69.4
   0.40         28.5      39.7
  回代核对：omega_a=0.6、额外 91.8 事件 -> 下一阶段 CP = 0.800000（目标 0.8）
  整体 CP（阶段 2 或 3）达到 0.80 所需额外事件：
    omega_a=0.70 -> 117.5 事件（远少于「只算下一阶段」）
    omega_a=0.60 -> 57.3 事件（远少于「只算下一阶段」）
    omega_a=0.50 -> 31.1 事件（远少于「只算下一阶段」）
  读法：多一个后续阶段就多一次拒绝机会，(10.4) 只回答「下一阶段」；
  整体 CP 要用多元正态积分或对事件数线性搜索。

== 7. 阶段 2 拒绝后的最终量（分阶段排序；仅适用于无样本量改动）==
  最终单侧 p（分阶段排序）= 0.006089
  95% CI（分阶段排序）= (0.3811; 0.8884)
  中位无偏估计 = 0.5817
  注意：三阶段以上这些量只在未做样本量改动时有效（书中原话）。

== 8. 与 alpha 消耗设计的对照（实际信息分数 41/120, 86/120）==
  alpha* 消耗 = (0.000400, 0.010301, 0.025000)
  alpha 消耗边界 c = (3.3531, 2.3212, 2.0289)
  决策：阶段 1 不拒绝（1.865 < 3.353），阶段 2 拒绝（2.510 > 2.321）
  与组合检验的 (3.471, 2.454, 2.004) 非常接近，结论相同。

== 9. 案例 10.1 教学汇总 ==
  设计：3 阶段 OF，单侧 0.025，计划 40/80/120 事件，w=1/sqrt(3)
  阶段 1：41 事件，LR=-1.865，p=0.0311，RCI=(0.189; 1.651)，重复 p=0.1758
  阶段 2：86 事件，LR=-2.510，增量 z=-1.6897，Z~=-2.5136 < -2.4544 -> 拒绝
          RCI=(0.342; 0.987)，重复 p=0.0222
  最终量：p=0.00609，95% CI=(0.381; 0.888)，中位无偏=0.582
  估计风险比 omega_hat=0.558；CP(omega_hat)=0.934
  未做样本量改动，因此第 9 章的最终量可用；这与书中说明一致。

== 10. 软件说明 ==
  原书 10.4 的 rpact 输出是截图，正文只给出 LR、事件数与估计值。
  本脚本不调用 rpact；上面所有数都由 (10.1)–(10.7) 与分阶段排序重算。
  因此重复 p、最终 CI 等与 rpact 输出可能在末位不同（算法细节与四舍五入）。

完成。
```

> **复算口径说明**：原书 10.1–10.4 没有给出 RCI、重复 p、最终 p/CI/MUE 的具体数值，只给截图与文字结论。上表的这些量是本讲按书中公式独立重算的，**不是 rpact 的输出转录**。若本机有 rpact，用 `getDesignGroupSequential(kMax=3, typeOfDesign="asOF", alpha=0.025, sided=1, informationRates=c(1/3,2/3,1))` 与 `getAnalysisResults(..., nEvents=c(41,86), directionUpper=FALSE)` 可逐项对照；本机未安装，故未运行。

## 练习

<div class="exercise">
<p><strong>练习 10.1</strong>　计划事件数 $\rho=(40,80,120)$，写出 (10.3) 的固定权重并说明为什么第三阶段权重也是 $1/\sqrt3$。</p>
<details><summary>展开答案</summary>
<p>$w_1=\sqrt{40}/\sqrt{120}=1/\sqrt3$，$w_2=\sqrt{40}/\sqrt{120}=1/\sqrt3$，$w_3=\sqrt{40}/\sqrt{120}=1/\sqrt3$。因为 (10.3) 定义的是 $w_k=\sqrt{\rho_k-\rho_{k-1}}/\sqrt{\rho_K}$ 的等价形式（整体乘同一常数不改变 $\tilde Z_k$），等距计划下每段增量相同，故权重相同。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 10.2</strong>　$d_1=41$、$\mathrm{LR}_1=-1.865$，$d_2=86$、$\mathrm{LR}_2=-2.510$。计算 $z_2$ 与 $\tilde Z_2$，并判断在 OF 边界 $(3.471,2.454,2.004)$ 下第二阶段是否拒绝。</p>
<details><summary>展开答案</summary>
<p>$z_2=(\sqrt{86}(-2.510)-\sqrt{41}(-1.865))/\sqrt{45}=-1.6897$；$\tilde Z_2=(-1.865-1.6897)/\sqrt2=-2.5136$。$|-2.5136|>2.4544$，拒绝 $H_0$。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 10.3</strong>　证明：若每个阶段的实际事件数等于计划值，$d_k=\rho_k$，则 $\tilde Z_k=\mathrm{LR}_k$。</p>
<details><summary>展开答案</summary>
<p>把 $w_{\tilde k}=\sqrt{\rho_{\tilde k}-\rho_{\tilde k-1}}$ 代入 (10.2)，分子为 $\sum \sqrt{\rho_{\tilde k}-\rho_{\tilde k-1}}\cdot(\sqrt{\rho_{\tilde k}}\mathrm{LR}_{\tilde k}-\sqrt{\rho_{\tilde k-1}}\mathrm{LR}_{\tilde k-1})/\sqrt{\rho_{\tilde k}-\rho_{\tilde k-1}}=\sum(\sqrt{\rho_{\tilde k}}\mathrm{LR}_{\tilde k}-\sqrt{\rho_{\tilde k-1}}\mathrm{LR}_{\tilde k-1})=\sqrt{\rho_k}\mathrm{LR}_k$（望远镜求和）。分母为 $(\sum(\rho_{\tilde k}-\rho_{\tilde k-1}))^{1/2}=\sqrt{\rho_k}$，故 $\tilde Z_k=\mathrm{LR}_k$。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 10.4</strong>　由 $\mathrm{LR}_1=-1.865$、$d_1=41$、$r=1$ 计算 $\hat\omega$，并用 (10.6) 验证。</p>
<details><summary>展开答案</summary>
<p>$\hat\omega=\exp((-1.865/\sqrt{41})\times2)=0.5585$。验证：$\mathrm E(\mathrm{LR}_1)=\sqrt{41}\times(1/2)\times\ln(0.5585)=-1.865$，与观测一致（这是 (10.5) 的定义使然）。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 10.5</strong>　计算阶段 1 的 95% RCI，并解释它与「不拒绝」的关系。</p>
<details><summary>展开答案</summary>
<p>$h_1=w_1\sqrt{41}/2=1.8484$，$\mathrm{RCI}=\exp(-0.5825\pm3.4711\times0.57735/1.8484)=(0.1889;1.6515)$。区间包含 1，说明以 95% 重复置信水平不能排除「无效应」，与阶段 1 不拒绝一致。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 10.6</strong>　阶段 1 的分阶段 p 是 $0.0311$，重复 p 是 $0.1758$。解释两者为什么不同。</p>
<details><summary>展开答案</summary>
<p>分阶段 p 是 $\Phi(-1.865)$，衡量「在 $H_0$ 下观测到至少这么极端的第一阶段结果」的概率；重复 p 是反解同一个 OF 族，使第一阶段边界恰好等于 1.865 所需的整体 $\alpha$。OF 第一阶段边界很高（3.471），要把边界降到 1.865，整体 $\alpha$ 必须提高到约 0.176。两者回答不同问题：前者是样本空间尾概率，后者是监查口径的「现在能拒绝的最小 $\alpha$」。在边界附近两者差异最大。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 10.7</strong>　按 $\omega_a=0.6$、$d=(41,81,121)$ 计算整体 CP，并说明它为什么小于 $\omega_a=0.5585$ 时的 0.934。</p>
<details><summary>展开答案</summary>
<p>$\mathrm{CP}(0.6)=0.8827$。$\omega_a$ 越接近 1，后续增量的漂移越小，越过下边界的概率越低；0.6 比 0.5585 更接近 1，故 CP 更低。计算用独立增量：$\mu_2=\mu_3=\sqrt{40}/2\ln0.6$，对 $Z_2,Z_3$ 的独立正态积分。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 10.8</strong>　用 (10.4) 计算 $\omega_a=0.6$、下一阶段 CP=0.80 所需额外事件；再解释为什么整体 CP=0.80 只需约 57 个额外事件。</p>
<details><summary>展开答案</summary>
<p>(10.4)：$4(0.8416+(2.004-1.077)/0.57735)^2/(\ln0.6)^2=91.8$。整体 CP 允许在阶段 2 或阶段 3 拒绝，多一次机会，所以同样 80% 目标所需事件更少（线性搜索得 57.3）。注意 (10.4) 只回答「下一阶段」，不能拿它当整体 CP 的样本量公式。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 10.9</strong>　为什么在生存试验中不能用「期中时的肿瘤缩小率」来决定是否增加样本量？请用 Bauer–Posch 的论证回答。</p>
<details><summary>展开答案</summary>
<p>肿瘤缩小率与未来生存时间相关。若用期中缩小率决定样本量，等于用与第二阶段生存时间相关的信息做调整；仍在风险集中的患者的事件发生变得可预测，第二阶段 p 值不再条件独立，I 类错误可能膨胀（最坏情形可达标称水平的两倍）。安全做法是只用删失生存时间与第一阶段 log-rank 统计量；若必须用缩小率，需按它分层或建立条件模型，使第二阶段 p 值以该信息为条件。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 10.10</strong>　患者 $r_i=5.6$、$x_i=8.6$、$c_i=\infty$，期中 $t_1=10$、最终 $t_2=24$。写出两阶段的 $(y,\delta)$ 与风险区间，并写成计数过程的 `start, stop`。</p>
<details><summary>展开答案</summary>
<p>第一阶段：$y_{i,1}=\min(8.6,\infty,10-5.6)=4.4$，$\delta_{i,1}=0$（事件在期中后），风险区间 $(0;4.4]$。第二阶段：$y_{i,2}=\min(8.6,\infty,24-5.6)=8.6$，$\delta_{i,2}=1$，风险区间 $(4.4;8.6]$。计数过程：第一行 `start=0, stop=4.4, event=0`；第二行 `start=4.4, stop=8.6, event=1`。</p>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 备注 |
|---|---|---|
| adaptive survival trial | 自适应生存试验 | 事件驱动的期中修改 |
| log-rank test | 对数秩检验 | 单侧统计量近似标准正态 |
| independent increments | 独立增量 | (10.1) 的核心 |
| left truncation | 左截断 | 第二阶段风险区间从 $t_1-r_i$ 开始 |
| right censoring | 右删失 | 期中时点截断第一阶段 |
| risk interval | 风险区间 | 计数过程 `(start, stop]` |
| risk set | 风险集 | 仍在随访且未发生事件者 |
| allocation ratio | 分配比 | $r$，治疗组 1 对组 2 |
| event-driven design | 事件驱动设计 | 信息量由事件数决定 |
| information fraction | 信息分数 | $d_k/d_f$ 或 $\rho_k/\rho_K$ |
| conditional power (CP) | 条件检验效能 | 给定期中结果的最终拒绝概率 |
| sample size reassessment | 样本量重新评估 | 期中调整事件数/患者数 |
| hazard ratio (HR) | 风险比 | $\omega=\lambda_1/\lambda_2$ |
| log hazard ratio | 对数风险比 | $\theta=\ln\omega$ |
| repeated confidence interval (RCI) | 重复置信区间 | 每次期中可报，偏保守 |
| stage-wise ordering | 分阶段排序 | 最终 p 值与精确 CI 的基础 |
| median unbiased estimate | 中位无偏估计 | 分阶段排序下尾概率 0.5 |
| patient-wise splitting | 按患者拆分 | 两阶段用互不重叠的队列 |
| follow-up-wise splitting | 按随访时间拆分 | 同一患者的两段风险区间 |
| overrunning | 超量 | 期中前入组、数据来不及用 |
| delayed response | 延迟应答 | 效应/事件延迟出现 |
| stratification | 分层 | 用分类信息构造条件 p 值 |
| multi-state model | 多状态模型 | 多个事件终点的联合分析 |
| martingale theory | 鞅论 | 多状态模型下的推断工具 |
| proportional hazards | 比例风险 | $\omega$ 不随时间变 |
| unadjusted estimate | 未调整估计 | (10.5) |
| midpoint estimate | 中点估计 | 对数区间的中点 |
| binding futility | 约束性无效边界 | 停止规则影响水平 |
| non-binding futility | 非约束性无效边界 | 停止不改变水平 |

## 易错点

1. **方向搞反**：原书正文写 $H_1:\theta>0$，示例却检验 $\omega<1$。$p=0.0311=\Phi(-1.865)$，不是 $1-\Phi(-1.865)$。所有公式的符号要跟着方向翻。
2. **把分阶段 p 当重复 p**：示例的 0.0311 是分阶段 p；重复 p 是 0.1758。报告时要写清口径。
3. **把信息当患者数**：生存试验的信息是事件数；样本量大不等于信息量大。
4. **用观测事件数算权重**：权重必须由计划 $\rho_k$ 固定 (10.3)，否则组合检验水平不保。
5. **以为同一患者只属于一个阶段**：第三类患者同时为两个阶段提供信息，但风险区间不重叠。
6. **第一阶段用了期中后的随访**：第一阶段必须在 $t_1$ 处右删失，不能提前用未来信息。
7. **第二阶段忘记左截断**：风险区间从 $t_1-r_i$ 起，不是从 0 起；否则第二阶段的风险集被高估。
8. **按患者拆分后还指望期中能算 $p_1$**：$p_1$ 要等第一期患者随访完成，通常到试验结束。
9. **按患者拆分后延长随访还使用新增信息**：为保水平，第一阶段患者的随访时间必须保持预先设定，新增信息要忽略。
10. **用基线/安全性/替代终点做调整**：Bauer–Posch 明确禁止；最坏情形 I 类错误可到 $2\alpha$。
11. **以为分层/回归没有代价**：分层要求信息是分类变量；回归的水平控制依赖模型正确。
12. **把 (10.4) 当整体 CP 公式**：(10.4) 只给「下一阶段」；整体 CP 需要多元正态积分或线性搜索。
13. **忽略 (10.4) 的符号约定**：$z$ 要以有益方向为正；负值有益时取绝对值。
14. **把 $u_K$ 捷径当精确解**：用 $u_K$ 代替 $u_k$ 通常给出所需事件数的下界（偏乐观）。
15. **RCI 与最终 CI 混用**：RCI 保守、随时可报；最终 CI 只在遵守停止规则且未改样本量时有效。
16. **把 RCI 中点当中位无偏估计**：中点只是对数区间的几何中心，不是分阶段排序的中位无偏。
17. **对含约束性无效边界的设计直接套 (10.7)**：停止规则改变了样本空间，RCI 水平需重新校准。
18. **把本讲的复算数当 rpact 输出**：本机未装 rpact；所有未印在书上的数都是教学复算。

## 原书问题记录

1. **第 10 章没有表格，示例输出全是截图。** rpact 的分析结果以图片给出，正文只摘录 $\mathrm{LR}$、事件数、$\hat\omega$ 与「CP 高于 93%」；RCI、重复 p、最终 p/CI/MUE 的具体数值没有印出。本讲的这些数是按公式独立重算的，不能声称是原书数值。
2. **方向约定在正文与示例之间翻转。** 10.1 开头写 $H_0:\theta\le0$ 对 $H_1:\theta>0$，10.4 示例却检验 $H_0:\omega\ge1$ 对 $H_1:\omega<1$，并给 $p=0.0311$。若机械套 $p=1-\Phi(Z)$ 会得到 0.9689。教程统一按「负值有益」讲，并在公式处标注。
3. **「80 additional events」的口径不完全明确。** 正文说「假定直至最终阶段还将观测到总共 80 个额外事件」，后文又说第二、第三阶段「各含 40 个事件」。按 $d=(41,81,121)$ 复算 CP=0.9340；按 $d=(41,80,120)$ 为 0.9318；两者都支持「高于 93%」，不影响结论，但数值口径应写清。
4. **三阶段以上最终量的有效性条件容易被忽略。** 书中明确说最终 p/CI/中位无偏「只在未做样本量改动时有效」，但示例恰好未改样本量，读者容易把结论当成普遍成立。
5. **Bauer–Posch 的「两倍」没有给出推导或算例。** 正文只引用结论；本讲保留「最坏情形可达 $2\alpha$」并注明这是最坏情形，不是实际试验的典型膨胀。
6. **「按患者拆分」的两个代价写得分散。** 第一个代价（$p_1$ 不可得）与第二个代价（随访时间固定）分别在两段；本讲合并成两条并说明后果。
7. **RCI 的「无因 $H_0$ 提前停止」前提藏在公式前一句。** 若设计含约束性无效边界，(10.7) 不能直接套；书中此处未展开。
8. **示例的 $r_k$ 没有明说。** 从 $\hat\omega=0.558$ 与 (10.5) 反推，示例用的是 $r=1$（等分配）；书中未在正文显式写 $r=1$，只在公式中保留 $r_k$。
9. **「风险集人数不恒定」与 $r_k$ 的关系。** (10.7) 的 $r_k$ 是阶段 $k$ 的分配比，能反映风险集变化；但书中没有给出估计 $r_k$ 的具体建议。

## 复习清单

- [ ] 能说出生存试验中「信息 = 事件数」的三个后果；
- [ ] 能写出 $\mathrm{LR}_k$ 与增量 $Z_k$ (10.1)，并解释独立性；
- [ ] 能写出组合统计量 (10.2) 与权重 (10.3)；
- [ ] 能证明 $d_k=\rho_k$ 时 $\tilde Z_k=\mathrm{LR}_k$；
- [ ] 能解释为什么权重必须用计划事件数；
- [ ] 能复算 $p_1=0.0311$、$\hat\omega=0.5585$；
- [ ] 能写出左截断进路的 $y_{i,1},\delta_{i,1}$、$y_{i,2},\delta_{i,2}$ 与风险区间；
- [ ] 能画出三类患者的划分，并说明第三类为什么同时贡献两个阶段；
- [ ] 能用计数过程 `start, stop` 表示第二阶段数据；
- [ ] 能说出 Bauer–Posch 允许与禁止的期中信息；
- [ ] 能解释最坏情形 $2\alpha$ 膨胀的机制；
- [ ] 能比较按患者拆分与按随访时间拆分的代价；
- [ ] 能写出 CP 的定义与 (10.4)；
- [ ] 能区分下一阶段 CP 与整体 CP，并解释事件数差异；
- [ ] 能写出 (10.5)、(10.6) 与 (10.7)；
- [ ] 能复算阶段 1/2 的 RCI 与重复 p；
- [ ] 能解释 RCI 与最终 CI 的区别；
- [ ] 能说出最终 p/CI/MUE 的有效性条件；
- [ ] 能把这套方法放回「组合检验 + 成组序贯」的全书主线；
- [ ] 能指出本章未覆盖的内容（多臂、富集、剂量探索）在第 11–12 章的位置。

## 下一讲预告

第 11 章进入第三部分：**自适应设计中的多重检验**。单一假设的框架到此结束；下一讲要处理同时检验多个假设（多个终点、多个亚组、多个治疗臂）时，怎样用**闭合检验原则**把 I 类错误从「每个假设」控制到「族」的水平，以及自适应设计中的组合检验怎样与闭合检验衔接。第 10 章的生存示例会在第 12 章的案例研究中再次出现。

## 自测

<div class="exercise">
<p><strong>自测 1</strong>　用自己的话解释：为什么生存试验的期中数据不能按患者简单切成两个独立队列？</p>
<details><summary>展开答案</summary>
<p>因为期中前入组、期中后仍随访的患者同时为两个阶段提供信息：第一阶段只知道他们活到期中（右删失），第二阶段又观测他们期中之后的事件。两段数据来自同一批患者，不独立。正确做法是按随访时间切分风险区间（第一阶段在 $t_1$ 右删失，第二阶段从 $t_1-r_i$ 左截断），使两段的风险区间不重叠，从而由经验似然因式分解得到独立。</p>
</details>
</div>

<div class="exercise">
<p><strong>自测 2</strong>　案例 10.1 在第二阶段拒绝。若把第二阶段边界误用为 2.004（第三阶段边界），结论会怎样？这说明了什么？</p>
<details><summary>展开答案</summary>
<p>$\tilde Z_2=-2.5136<-2.004$，仍会拒绝，但这是错误的比较：第二阶段应使用 $u_2=2.4544$。若观测值落在 $(-2.4544,-2.004)$ 之间（例如 $-2.2$），用错边界会误判为拒绝。说明组合检验的边界必须按阶段取，不能拿最终边界代替期中边界；也说明为什么 $\alpha$ 消耗/OF 边界要在设计阶段固定。</p>
</details>
</div>

<div class="exercise">
<p><strong>自测 3</strong>　有人说：「既然 $\hat\omega=0.558$，CP 又高于 93%，那就不需要增加事件数。」这句话缺了什么前提？</p>
<details><summary>展开答案</summary>
<p>缺两个前提：第一，CP 是按 $\omega_a=\hat\omega$ 算的；若真实效应更接近 1（例如 $\omega_a=0.7$），CP 只有 0.694，可能需要增加事件。第二，CP 假定后续 40+40 事件按计划发生、且没有样本量改动；若入组或事件累积慢于计划，实际信息不足，CP 会下降。因此「不需要增加」应写成「在假定 $\omega_a=\hat\omega$ 且后续事件按计划累积时，CP 高于 93%，无需增加计划信息」。</p>
</details>
</div>
