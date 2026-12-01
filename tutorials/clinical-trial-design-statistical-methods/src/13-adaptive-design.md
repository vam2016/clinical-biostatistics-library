# 第 13 章　适应性试验设计

> **一句话地图**：第 12 章把「多次看数据」用固定边界管住了，但边界一旦校准就**不许中途改设计**——想按期中结果加大样本量、换终点、加剂量臂，都会破坏信息累积路径。本章是全书收束：用 **Fisher 组合检验**把「按数据改」也纳入 $\alpha$ 可控的框架，再用**条件效能**决定怎么改，最后看**适应性成组序贯**与**自行设计试验**如何把改设计的自由度开到最大。9 页，是最短的方法章，但它回答的是「前面十二章的规则能不能松绑」这个总问题。先修：第 12 讲成组序贯、第 1 讲 p 值、第 2 讲预测概率、第 10 讲预测概率监控。

## 学习目标

读完这一讲，你应该能够：

1. 说明适应性设计与第 12 章固定边界的根本差别：改的是「设计」而非只看「结论」；
2. 推导 $-2\sum_{k=1}^K\ln p_k\sim\chi^2_{2K}$，并解释为什么它在 $H_0$ 下成立；
3. 说明「各阶段 p 值在 $H_0$ 下条件均匀且独立」为何让期中改设计仍保 $\alpha$；
4. 手算 $p_1=0.04,p_2=0.03$ 的 Fisher 统计量并与 $\chi^2_4$ 临界值比较；
5. 推导给定期中 $Z(t_1)$ 与漂移 $\theta$ 的条件效能公式；
6. 用条件效能解出「达到目标把握度所需的信息膨胀倍数」；
7. 区分条件效能（点假设）与预测概率（后验平均），说明各自的过度自信风险；
8. 说明样本量重估为什么在普通合并 z 检验下会膨胀 $\alpha$、在组合检验下不会；
9. 说清自行设计试验的权重递归与「权重可预测」这一正当性条件；
10. 用模拟比较「朴素合并检验」与「Fisher 组合检验」在适应性加样本下的 $\alpha$；
11. 复现本讲的 Fisher 统计量、条件效能与 $\alpha$ 保持模拟。

## 先修检查

| 概念 | 在哪补 | 一句话回顾 |
|---|---|---|
| p 值与均匀分布 | 第 1 讲 1.6.3 | $H_0$ 下连续 p 值 $\sim\mathrm{Unif}(0,1)$ |
| 成组序贯 / 信息分数 | 第 12 讲 12.1 | $Z(t)=B(t)/\sqrt t$，多次看会膨胀 $\alpha$ |
| 条件功效 / 预测概率 | 第 10 讲 10.4 | CP 用点假设，PP 把后验积分掉 |
| 后验与先验 | 第 2 讲 2.2 | 预测概率来自后验预测分布 |
| 样本量与信息 | 第 11 讲 11.4–11.6 | $\mathcal I\propto n$ 或事件数 $D$ |

> **先修补课（约 12 行）**：把试验按预先声明切成 $K$ 个**互不重叠**的阶段，每阶段只用**本阶段新收的数据**算一个 p 值 $p_k$。关键事实：在 $H_0$ 下，给定前 $k-1$ 阶段的全部数据 $\mathcal F_{k-1}$，$p_k$ 仍服从 $\mathrm{Unif}(0,1)$，且与 $\mathcal F_{k-1}$ 独立——因为第 $k$ 阶段的数据是新的、与过去独立。于是**无论你根据 $\mathcal F_{k-1}$ 怎样决定第 $k$ 阶段的样本量、权重、甚至终点定义**（只要决定只依赖过去、且本阶段的检验在该决定下是合法的），$p_k$ 的条件分布都不变。把 $p_1,\dots,p_K$ 用一个预先固定的函数 $C$ 组合起来，整体 $\alpha$ 就由 $C$ 决定，与「改了什么」无关。这就是本章的全部机关。第 12 章是「固定 $K$、固定边界、不许改」；本章是「允许改，但每阶段各自出 p 值，最后组合」。

---

## 13.1 设计目的

> **阅读层级**：主线必读。原书印刷页 314–315（PDF 328–329）。

**临床问题**：三期试验按第 11 章定下 $n$，做完一半发现效应比预期小、方差比预期大、或亚组信号意外出现。固定设计只有两条路：硬着头皮做完（可能功效不足、白做），或改方案（可能破坏 $\alpha$）。适应性设计要第三条路：**按预先写好的规则，用期中数据改后续设计，同时把整体 $\alpha$ 钉死。**

**原书的出发点（印刷页 314–315）**：固定设计的样本量高度依赖事先估计的疗效差异 $\theta$ 与方差 $\sigma^2$，这些估计来自经验或二期数据，可能偏离真实值。高估 $\theta$ 或低估 $\sigma^2$ 会导致样本量不足、功效过低；低估 $\theta$ 或高估 $\sigma^2$ 则浪费资源。最典型的两难是：最终 $p$ 值落在 0.05 与 0.10 之间——有疗效证据，却不足以拒绝 $H_0$。此时若继续加人直到显著，整体 $\alpha$ 会膨胀；若放弃重做，又浪费已投入的资源。原书由此提出：设计应能**根据当前数据决定是否继续入组，同时控制整体 $\alpha$**。

**成组序贯的局限（印刷页 315）**：第 12 章的成组序贯可以在三种情况下提前停——① 某组疗效远超预期；② 试验药未达预期疗效；③ 出现严重不良反应。但它仍要求预先设定最大样本量或最多组数，**不允许在中期因样本量低估而调整最大样本量**。适应性设计要突破的正是这一条。

允许改的东西（**教学补充**归纳）：样本量/信息量、阶段权重、分配比例、剂量臂的取舍、终点或人群定义的细化。**不允许改的**：组合函数 $C$、显著性水平 $\alpha$、以及「决定只能依赖过去数据」这条元规则。

> **领域共识 / 作者观点**：适应性不是「想怎么改就怎么改」，而是把「改」写进方案的一个**函数**：$\text{design}_{k}=g(\mathcal F_{k-1})$，$g$ 冻结、可审计、可模拟。第 6 章的适应性随机化、第 10 章的预测概率监控、第 12 章的贝叶斯序贯，都是这个思想在不同决策对象上的投影；本章给的是保 $\alpha$ 的**通用骨架**。

## 13.2 Fisher 组合检验

> **阅读层级**：主线必读（结论与手算）；推导选读（分布推导）。原书印刷页 315–317（PDF 329–331）。

### 13.2.1 统计量与分布

设 $K$ 个阶段给出 $p_1,\dots,p_K$。Fisher 组合统计量

$$
\boxed{\;X=-2\sum_{k=1}^K\ln p_k\;}
$$

> **教学补充推导（原书未展开）**：若 $U\sim\mathrm{Unif}(0,1)$，则 $-\ln U\sim\mathrm{Exp}(1)=\tfrac12\chi^2_2$，故 $-2\ln U\sim\chi^2_2$（自由度为 2 的卡方）。$K$ 个独立 p 值相加得 $X\sim\chi^2_{2K}$。$\chi^2_{2K}$ 的**上尾概率有初等闭式**（$K$ 为整数时是 Erlang 分布）：
> $$
> \Pr(\chi^2_{2K}>x)=e^{-x/2}\sum_{j=0}^{K-1}\frac{(x/2)^j}{j!}.
> $$
> 这让我们在**不联网、不装包**的离线页面里也能精确算组合 p 值（图 13.1 与 `code/chapter-13.R` 都用这个式子；R 里另用 `pchisq` 核对）。$K=1$ 时就是单次检验的双侧 p 值等价物。
>
> **手算例子（教学构造，非原书数据）**：$p_1=0.04,p_2=0.03,K=2$。
> $X=-2[\ln(0.04)+\ln(0.03)]=-2(-3.2189-3.5066)=13.451$。
> $\chi^2_4$ 的 95% 临界值为 9.488（由上式二分求根），$13.451>9.488$ → 拒绝 $H_0$；
> 组合 p 值 $=e^{-6.7255}(1+6.7255)\approx0.0093$。

### 13.2.2 两阶段设计：早停、继续与 $\alpha_0$ 的确定

原书（Bauer 和 Köhne, 1994）把试验切成两段：转折点前 $n_1$ 人、转折点后 $n_2$ 人，$n_2$ 可以依赖第一阶段的数据。两段各自检验同一个原假设，得到 $p_1,p_2$；在 $H_0$ 下两段数据独立，故 $p_1,p_2$ 独立且都服从 $\mathrm{Unif}(0,1)$。Fisher 组合准则为

$$
p_1p_2\le c_\alpha=\exp\!\left(-\chi^2_{4,\alpha}/2\right). \tag{13.1}
$$

$\alpha=0.05$ 时 $c_{0.05}=\exp(-\chi^2_{4,0.05}/2)=0.0087$。注意这里的 $\chi^2_{4,0.05}=9.488$ 是自由度 4 的卡方上 5% 分位数；$c_\alpha$ 是**乘积**阈值，不是 $p$ 值阈值本身。

两阶段设计还要设两个**阶段 1 的决策边界**：$0<\alpha_0<\alpha_1<1$。$\alpha_0$ 是有效性早停界，$\alpha_1$ 是无效性早停界。流程是：

1. 若 $p_1\le\alpha_0$：停止并拒绝 $H_0$（疗效足够强，不必再收）；
2. 若 $p_1\ge\alpha_1$：停止并接受 $H_0$（疗效太弱，继续也没希望）；
3. 若 $\alpha_0<p_1<\alpha_1$：进入第二阶段，入组 $n_2$ 人（$n_2$ 可依赖第一阶段数据）；
4. 试验结束后，用全部数据算 $p_2$；若 $p_1p_2\le c_\alpha$，拒绝 $H_0$，否则接受。

**$\alpha_0$ 怎么定？** 给定 $\alpha_1$，为使整体第一类错误率恰为 $\alpha$，需满足

$$
\alpha_0+\int_{\alpha_0}^{\alpha_1}\frac{c_\alpha}{p_1}\,dp_1
=\alpha_0+c_\alpha(\log\alpha_1-\log\alpha_0)=\alpha. \tag{13.2}
$$

原书表 13.1（印刷页 316）给 $\alpha=0.05$ 时：$\alpha_1=0.1,0.2,0.3,0.4,0.5,0.6$ 对应 $\alpha_0=0.0426,0.0348,0.0299,0.0263,0.0233,0.0207$。**读法**：$\alpha_1$ 越大（越容易因无效而停），$\alpha_0$ 越小（有效性早停界越严），因为「更容易停」本身已经消耗了一部分错误率预算。

> **手算例子（教学构造）**：$\alpha=0.05$、$\alpha_1=0.2$，查表 $\alpha_0=0.0348$。若期中 $p_1=0.02\le0.0348$，直接停、拒绝 $H_0$；若 $p_1=0.5\ge0.2$，停、接受 $H_0$；若 $p_1=0.1\in(0.0348,0.2)$，进入第二阶段。若第二阶段得 $p_2=0.05$，则 $p_1p_2=0.005<0.0087$，拒绝；若 $p_2=0.2$，则 $0.02>0.0087$，不拒绝。**注意**：乘积阈值 0.0087 比单次 0.05 严得多，这是「两次独立检验、整体仍 0.05」的代价。

### 13.2.3 为什么期中改设计仍保 $\alpha$

**核心论证（教学补充）**：设第 $k$ 阶段的设计决定 $d_k=g_k(\mathcal F_{k-1})$ 只依赖过去。在 $H_0$ 下：

$$
p_k\mid \mathcal F_{k-1},d_k \sim \mathrm{Unif}(0,1),\qquad p_k\ \bot\!\!\!\bot\ \mathcal F_{k-1}.
$$

因此 $(p_1,\dots,p_K)$ 的联合分布仍是 $K$ 个独立均匀，**与设计决定 $d_k$ 无关**（$d_k$ 是过去的函数，而 $p_k$ 与过去独立）。于是 $\Pr_{H_0}(C(p_1,\dots,p_K)\le\alpha)=\alpha$ 对任意 $g_k$ 成立。

> **教学补充 / 边界**：这要求三件事，少一件就失效——
> ① **阶段数据互不重叠**：每阶段的 p 值只用该阶段新数据算；把第 1 阶段数据再倒进第 2 阶段的合并 z 检验，p 值不再独立，$\alpha$ 会膨胀（图 13.3）。
> ② **决定可预测**：$d_k$ 只能是 $\mathcal F_{k-1}$ 的函数，不能偷看本阶段数据再回头改本阶段规则。
> ③ **组合函数 $C$ 与 $\alpha$ 冻结**：事后换组合方法（看哪个显著用哪个）等于多重比较。
> **加权 Fisher 的额外小心**：若用 $\sum w_k(-2\ln p_k)$ 且权重 $w_k$ 由数据决定，即使 $w_k$ 只依赖过去，**固定的 $\chi^2$ 临界值也不再自动成立**；须按「给定已实现权重的条件分布」求临界值（可用上面的 Erlang 闭式做加权和，或用条件误差递归）。这是 13.5 自行设计试验的技术要点，也是本讲最容易被误用的一条。**待核**：原书 13.5 的权重递归具体形式回 PDF 印刷页 320–322 核对。

> **拓展选读**：除 Fisher 外还有**逆正态组合**（Stouffer / Lehmacher–Wassmer）$C=\sum_k w_k\Phi^{-1}(1-p_k)/\sqrt{\sum w_k^2}$，在**权重预先固定**时 $C\sim\mathrm{N}(0,1)$；权重若自适应，同样需要条件误差论证。第 12 章 12.1.5 的 $\alpha$ 消耗函数与这里的条件误差是同一思想在两种结构下的写法。

## 13.3 条件效能

> **阅读层级**：主线必读。原书印刷页 317–319（PDF 331–333）。

**问题**：期中看到 $Z(t_1)$，要不要加大后续样本量？先问「按现在的趋势，照原计划做完还能不能阳性」。

> **教学补充推导（原书未展开）**：沿用第 12 章 12.1.4 的 Brownian 表示，把总信息（以原计划 $\mathcal I_K$ 为单位）记为 $m$，$B(m)=\theta m+W(m)$，$\theta$ 是信息尺度上的漂移（设计 alternative 常取 $\theta=z_{1-\alpha/2}+z_{1-\beta}$）。拒绝规则为最终 $Z=B(m)/\sqrt m>c$。给定已观察 $B(t_1)=b_1=\sqrt{t_1}\,Z(t_1)$，Brownian 独立增量给
> $$
> B(m)=b_1+\theta(m-t_1)+\sqrt{m-t_1}\,\varepsilon,\quad \varepsilon\sim\mathrm{N}(0,1),
> $$
> 故把信息膨胀到 $m\ge t_1$ 倍时的**条件效能**
> $$
> \mathrm{CP}(m,\theta)=1-\Phi\!\left(\frac{c\sqrt m-b_1-\theta(m-t_1)}{\sqrt{m-t_1}}\right).
> $$
> $m=1$ 就是「照原计划做完」的条件效能；解 $\mathrm{CP}(m,\theta)\ge 1-\beta_{\text{target}}$ 的最小 $m$ 就是**样本量重估**的答案（图 13.2）。$m\to t_1^+$ 时分母 $\to0$，CP 退化为「当前是否已越界」的 0/1。

**原书的两阶段写法（印刷页 317–319）**。设第一阶段 $n_1$ 人（每组 $n_1/2$），统计量

$$
Z_1=\frac{\sqrt{n_1}(\bar Y_1-\bar Y_2)}{2\sigma}.
$$

第二阶段计划 $n_2$ 人，样本均值为 $\bar X_1,\bar X_2$。最终检验统计量为

$$
\frac{n_1(\bar Y_1-\bar Y_2)+n_2(\bar X_1-\bar X_2)}{2\sigma\sqrt{n_1+n_2}}.
$$

给定 $Z_1$ 与真值 $\theta$，条件效能是

$$
\mathrm{CP}_\theta(n_2,c\mid Z_1)
=1-\Phi\!\left(\frac{\sqrt{n_1+n_2}\,c-\sqrt{n_1}Z_1}{\sqrt{n_2}}-\frac{\sqrt{n_2}\,\theta}{2\sigma}\right).
$$

要控制整体 $\alpha$，原书引入**条件错误率函数** $F(z)$：它在 $[0,1]$ 上单调递增，满足 $\int F(z)\varphi(z)dz=\alpha$，并令 $\mathrm{CP}_{\theta=0}(n_2,c\mid Z_1)=F(Z_1)$。由此解出检验阈值

$$
c(n_2,Z_1)=\frac{\sqrt{n_1}Z_1+\sqrt{n_2}\,z_{F(Z_1)}}{\sqrt{n_1+n_2}},
$$

其中 $z_{F}$ 是标准正态的 $1-F$ 分位数。要达到条件效能 $1-\beta$，第二阶段样本量为

$$
n_2=\frac{4\sigma^2\big(z_{F(Z_1)}+z_\beta\big)^2}{\theta^2}.
$$

若用第一阶段的 MLE $\hat\theta=\bar Y_1-\bar Y_2=2\sigma Z_1/\sqrt{n_1}$ 代替 $\theta$，则

$$
n_2=\frac{(z_{F(Z_1)}+z_\beta)^2}{Z_1^2}\,n_1,
\qquad
c(n_2,Z_1)=\frac{Z_1^2+z_{F(Z_1)}(z_{F(Z_1)}+z_\beta)}
{\sqrt{Z_1^2+(z_{F(Z_1)}+z_\beta)^2}}.
$$

> **数值核对（`code/chapter-13.R` 第 5 节）**：$n_1=100$、$Z_1=2.0$、$\hat\theta=0.4$、$z_F=1.96$、$z_\beta=0.8416$。代入得 $n_2=196.22$、$c=2.7572$；再把 $n_2,c,\theta=0.4$ 代回 CP 公式，得 $\mathrm{CP}=0.800$，与目标一致。**读法**：$Z_1$ 越大（期中趋势越强），所需 $n_2$ 越小；分母 $Z_1^2$ 让样本量对期中效应非常敏感，这也是「用 $\hat\theta$ 算 CP 会过度自信」的代数来源。

**两个必须区分的口径**（承第 10 讲 10.4）：

| 量 | 固定什么 | 回答的问题 | 风险 |
|---|---|---|---|
| 条件效能 $\mathrm{CP}(\theta)$ | 真值 = 指定 $\theta$（常取设计 alternative 或 $\hat\theta$） | 「若真值恰是 $\theta$，做完能阳性吗」 | 点假设过度自信 |
| 预测概率 PP | 对 $\theta$ 的后验取平均 | 「把不确定性算进去，最终成功概率」 | 依赖先验与可比性 |

> **教学补充 / 边界**：用 $\hat\theta$（当前观察趋势）算 CP 叫「current trend」条件效能，在期中趋势偶然偏好时会系统性高估成功机会，导致**加样不足**；用设计 alternative $\theta_1$ 算叫「under $H_1$」，更保守也更常用于样本量重估。两者结论可以差很远，方案须**预先声明用哪个**。另外，CP 低不等于该停——还要看安全性、可行性与最大样本量上限；CP 只是决策输入，不是停止规则本身。

## 13.4 适应性成组序贯

> **阅读层级**：主线必读。原书印刷页 319–320（PDF 333–334）。

**原书的统计结构（印刷页 319–320）**。把病人按入组顺序分成 $K$ 组，每组样本量 $n_1,\dots,n_K$，累计 $N_k=\sum_{j=1}^k n_j$，每组两臂等分配 $n_k/2$。第 $k$ 组的统计量为

$$
Z_k=\frac{\sqrt{n_k}(\bar Y_{1k}-\bar Y_{2k})}{2\sigma}\sim\mathrm N(0,1),
$$

且 $Z_1,\dots,Z_K$ 相互独立。基于前 $k$ 组累积数据的统计量为

$$
T_k=\frac{1}{\sqrt{N_k}}\sum_{j=1}^k\sqrt{n_j}\,Z_j\sim\mathrm N(0,1).
$$

若每组人数相等 $n_1=\cdots=n_K=N_K/K$，则

$$
T_k=\frac{1}{\sqrt k}\sum_{j=1}^k Z_j. \tag{13.2}
$$

**关键点**：适应性设计允许 $n_k$ 依赖前 $k-1$ 组的全部数据，但只要 $Z_k$ 仍由**第 $k$ 组的新数据**独立算出，$Z_1,\dots,Z_K$ 的独立性就不变，$T_k$ 仍服从 $\mathrm N(0,1)$。于是可以把 $T_k$ 与第 12 章校准好的成组序贯临界常量比较，$\alpha$ 仍受控。**边界**：如果 $n_k$ 的决定偷看了第 $k$ 组的数据，$Z_k$ 的分布就变了，$T_k$ 不再标准正态——这是「可预测」条件的代数版本。

把第 12 章的成组序贯与 13.2/13.3 拼起来：

1. **期中分析**按预先时点做，算 $Z(t_k)$ 与本阶段 p 值 $p_k$；
2. **决策**：用条件效能（13.3）或预测概率（第 10 章 10.4）决定是否加大剩余信息 $m$、是否因无效停、是否保留/剔除某臂；
3. **最终分析**：用预先冻结的组合函数 $C(p_1,\dots,p_K)$ 保 $\alpha$，而不是把两阶段数据倒在一起做一次普通 z 检验。

> **教学补充 / 边界**：这条「组合检验」路线与第 12 章 12.5 的「按实际信息重算 $\alpha$ 消耗」是两条并列的路——前者从构造上保 $\alpha$，后者靠重新校准保 $\alpha$。**盲态 vs 非盲态样本量重估**：只看合并方差（不揭盲）的重估对 $\alpha$ 影响极小，常可用普通最终检验；看组间效应（非盲态）的重估必须用组合检验或条件误差法，否则 $\alpha$ 会膨胀（图 13.3 给教学模拟）。**领域共识**：非盲态适应性加样本若仍用朴素合并 z 检验，$\alpha$  inflate 通常不大但非零，确证性试验不可忽略。**作者观点**（承前言）：按错误率承诺选工具，不因「改动看起来很小」就跳过论证。

## 13.5 自行设计试验

> **阅读层级**：主线必读（结论与正当性）；推导选读（权重递归）。原书印刷页 320–322（PDF 334–336）。

**思想**：把「设计」本身也交给数据——每阶段结束后，按累积证据**重新决定下一阶段的样本量与权重**，试验像在「自己设计自己」。

**原书构造（印刷页 320–322）**。各组样本量 $n_1,\dots,n_K$ **预先固定**，但总组数 $K$ 不预先设定；总样本量 $\sum_{k=1}^K n_k$ 随累积数据调整。第 $k$ 组两臂等分配 $n_k/2$，组内均值差服从

$$
\bar Y_{1k}-\bar Y_{2k}\sim\mathrm N\!\left(\theta,\frac{4\sigma^2}{n_k}\right),
$$

标准化得

$$
S_k=\frac{\sqrt{n_k}(\bar Y_{1k}-\bar Y_{2k})}{2\sigma}
\sim\mathrm N\!\left(\frac{\sqrt{n_k}\,\theta}{2\sigma},1\right).
$$

最终统计量是各组的**加权和**

$$
T_K=\sum_{k=1}^K w_kS_k,\qquad \sum_{k=1}^K w_k^2=1.
$$

在 $H_0$ 下 $T_K\sim\mathrm N(0,1)$；若 $T_K\ge z_\alpha$，拒绝 $H_0$。**权重怎么定？** 原书用「把下一组当作最后一组」的条件效能思路：

1. 已录入 $k-1$ 组，设下一组 $k$ 为最后一组，为达到条件效能 $1-\beta$ 所需的样本量为

$$
N_k^*=\frac{4\sigma^2}{\hat\theta_{k-1}^2}
\left[\frac{z_\alpha-\sum_{j=1}^{k-1}w_jS_j}{\sqrt{1-\sum_{j=1}^{k-1}w_j^2}}+z_\beta\right]^2,
$$

其中 $\hat\theta_{k-1}$ 是前 $k-1$ 组的 MLE。**$\hat\theta$ 越大，$N_k^*$ 越小**——疗效越明显，需要的样本越少。

2. 实际仍只录入固定的 $n_k$，把「样本量差」转成权重：

$$
w_k=\left[\frac{n_k}{N_k^*}\left(1-\sum_{j=1}^{k-1}w_j^2\right)\right]^{1/2}.
$$

$N_k^*$ 越大，$w_k$ 越小（这一组的证据相对「不够格」，权重降低）。

3. 若 $\sum_{j=1}^k w_j^2<1$ 且未因无效而停，继续录入第 $k+1$ 组；若 $\sum_{j=1}^k w_j^2\ge1$，则第 $k$ 组为最后一组 $K$，并重设 $w_K=(1-\sum_{j=1}^{K-1}w_j^2)^{1/2}$，使权重平方和恰为 1。

> **一条教学路径（`code/chapter-13.R` 第 7 节）**：$n_k=100$、$\hat\theta=0.4$、$\sigma=1$、单边 $\alpha=0.025$、功效 0.8，教学设定 $S_1=2.0,S_2=1.6$。第 1 组：$N_1^*=196.22$、$w_1=0.7139$，$\sum w^2=0.5096<1$，继续；第 2 组：$N_2^*=64.13$、原始 $w_2=0.8744$，$\sum w^2=1.274>1$，故第 2 组为最后一组，重设 $w_2=0.7003$。最终 $T_K=0.7139\times2.0+0.7003\times1.6=2.548>1.96$，拒绝 $H_0$。**读法**：第 2 组观测到的 $S_2$ 也不小，但它的 $N_2^*$ 很小（因为第 1 组已积累较多证据），原始权重会给它过大话语权；重设权重把总权重压回 1，保证 $T_K$ 的零分布仍是标准正态。

> **教学补充：条件误差视角**。一个可审计的等价写法是**条件误差递归**。记第 $k$ 阶段结束时「剩余可用的条件第一类错误」为 $\alpha_k$（$\alpha_0=\alpha$）。每阶段把 $\alpha_k$ 的一部分花在本阶段、其余留给未来：
> $$
> \alpha_{k}=\alpha_{k-1}\ \text{在 }H_0\text{ 下的条件期望守恒},\qquad
> w_{k+1}=g\big(\mathrm{CP}_k,\ \alpha_k\big),\quad
> X=\sum_{k=1}^K w_k\big(-2\ln p_k\big).
> $$
> 只要 $w_k=g_k(\mathcal F_{k-1})$（**权重可预测**）且最终临界值按「给定已实现权重序列」的条件分布求得，整体 $\alpha$ 就守恒——因为条件于 $\mathcal F_{k-1}$ 时 $-2\ln p_k\sim\chi^2_2$ 且独立于 $w_k$。$g$ 常取「CP 低则给后续阶段更大权重」，等价于把资源投向还能翻盘的阶段。
> **边界**：若权重偷看了**本阶段**的 $p_k$（例如 $p_k$ 小就临时调大 $w_k$），$w_k$ 与 $p_k$ 相关，条件均匀性论证断裂，$\alpha$ 失控。这是「自行设计」与「事后挑规则」的分界线。**与原书的关系**：原书的自行设计用加权 $z$ 和 $T_K=\sum w_kS_k$（$w_k$ 由 $N_k^*$ 决定），本段的条件误差递归是另一条等价思路；两者都要求权重只依赖过去。原书公式已在上面逐式给出，不再标「待核」。

## 13.6 小结：全书收束

> **阅读层级**：主线必读。原书印刷页 322（PDF 336）。

**教学补充**：把十三章串成一条线——

| 层 | 章 | 回答的问题 |
|---|---|---|
| 统计底座 | 1–4 | 分布、贝叶斯、GLM、生存：所有方法的语言 |
| 试验语言 | 5 | 分期、方案、盲法、随机化、样本量 |
| 分配与剂量 | 6–9 | 谁进哪组、给多少剂量、延迟毒性、联合用药 |
| 疗效筛选 | 10–11 | 二期停止规则、三期确证性样本量 |
| 错误率承诺 | 12–13 | 多次看数据、中途改设计，$\alpha$ 怎么保住 |

**三句带走的结论**：① 反复看数据会膨胀 $\alpha$（第 12 章）；② 把各阶段 p 值分开算再组合，可以把「改设计」也纳入 $\alpha$ 可控（第 13 章）；③ 一切自适应都必须**预先写规则、冻结组合函数、事后可审计、事前做模拟**——这是从第 6 章到第 13 章反复出现的同一条戒律。

---

## 交互演示：图 13.1　Fisher 组合统计量与 $\chi^2_{2K}$ 临界值

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 13.1　$X=-2\sum\ln p_k$ 与组合 p 值</p>
    <p class="viz-sub">调两个阶段的 p 值，看统计量是否越过 $\chi^2_4$ 临界线。卡方上尾用 Erlang 闭式在浏览器内精确计算。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c13-p1">阶段1 p1 <output id="c13-p1-out">0.04</output></label>
        <input type="range" id="c13-p1" min="0.001" max="1" step="0.001" value="0.04">
      </div>
      <div class="ctl">
        <label for="c13-p2">阶段2 p2 <output id="c13-p2-out">0.03</output></label>
        <input type="range" id="c13-p2" min="0.001" max="1" step="0.001" value="0.03">
      </div>
      <div class="ctl">
        <label for="c13-K1">阶段数 K <output id="c13-K1-out">2</output></label>
        <input type="range" id="c13-K1" min="1" max="6" step="1" value="2">
      </div>
      <div class="ctl">
        <label for="c13-a1">整体 alpha <output id="c13-a1-out">0.05</output></label>
        <input type="range" id="c13-a1" min="0.01" max="0.10" step="0.01" value="0.05">
      </div>
    </div>
    <div id="c13-fig1"></div>
    <div class="viz-readout" id="c13-readout1"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>chi2(2K) 密度（示意）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>临界值</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>当前统计量</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c13-fig1");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var p1In = document.getElementById("c13-p1"), p2In = document.getElementById("c13-p2"),
        KIn = document.getElementById("c13-K1"), aIn = document.getElementById("c13-a1"),
        out = document.getElementById("c13-readout1");
    // chi2_{2K} 上尾：e^{-x/2} sum_{j=0}^{K-1} (x/2)^j/j!
    function sf(x, K) {
      var u = x / 2, s = 0, term = 1;
      for (var j = 0; j < K; j++) {
        if (j > 0) term = term * u / j;
        s += term;
      }
      return Math.min(1, Math.max(0, Math.exp(-u) * s));
    }
    function density(x, K) {
      var u = x / 2;
      return Math.exp(-u) * Math.pow(u, K - 1) / (2 * gammaInt(K));
    }
    function gammaInt(K) { var g = 1; for (var i = 2; i < K; i++) g *= i; return g; } // (K-1)!
    function crit(K, alpha) {
      var lo = 0, hi = 200;
      for (var it = 0; it < 80; it++) { var mid = (lo + hi) / 2; if (sf(mid, K) > alpha) lo = mid; else hi = mid; }
      return (lo + hi) / 2;
    }
    function draw() {
      var p1 = +p1In.value, p2 = +p2In.value, K = +KIn.value, al = +aIn.value;
      document.getElementById("c13-p1-out").textContent = C.fmt(p1, 3);
      document.getElementById("c13-p2-out").textContent = C.fmt(p2, 3);
      document.getElementById("c13-K1-out").textContent = K;
      document.getElementById("c13-a1-out").textContent = C.fmt(al, 2);
      // K>2 时补 K-2 个「中性」阶段 p=1（教学演示，不改变前两阶段之和）
      var X = -2 * (Math.log(p1) + Math.log(p2));
      var c = crit(K, al), pv = sf(X, K);
      var xmax = Math.max(c * 1.8, X * 1.15, 6);
      var pts = [];
      for (var j = 0; j <= 200; j++) { var x = 0.01 + (xmax - 0.01) * j / 200; pts.push([x, density(x, K)]); }
      var ymax = 0;
      for (j = 0; j < pts.length; j++) if (pts[j][1] > ymax) ymax = pts[j][1];
      var chart = new C.Chart(host, { height: 290, xDomain: [0, xmax], yDomain: [0, ymax * 1.15],
        xLabel: "X = -2 sum ln p_k", yLabel: "密度", xTicks: 6, yTicks: 4,
        xFormat: function (v) { return C.fmt(v, 1); }, yFormat: function (v) { return C.fmt(v, 3); } });
      chart.setScales([0, xmax], [0, ymax * 1.15]).axes();
      chart.line(pts, { color: "var(--series-1)", width: 2.2 });
      chart.area(pts.filter(function (q) { return q[0] >= c; }), { color: "var(--series-2)", opacity: 0.2 });
      chart.vline(c, { color: "var(--series-2)", width: 2, label: "临界值" });
      if (X <= xmax) chart.vline(X, { color: "var(--accent)", width: 2.4, label: "X" });
      out.innerHTML = "<p><strong>$p_1=" + C.fmt(p1, 3) + ",\\ p_2=" + C.fmt(p2, 3) + ",\\ K=" + K + ",\\ \\alpha=" + C.fmt(al, 2) + "$</strong>（$K>2$ 时其余阶段取 $p=1$，仅作密度示意）。</p>" +
        "<p>$X=-2(\\ln p_1+\\ln p_2)=" + C.fmt(X, 3) + "$；$\\chi^2_{2K}$ 临界值 $= " + C.fmt(c, 3) + "$；组合 p 值 $=" + C.fmt(pv, 5) + "$ → <strong>" + (pv < al ? "拒绝 H0" : "不拒绝 H0") + "</strong>。</p>" +
        "<p>默认例 $p_1=0.04,p_2=0.03$ 给 $X\\approx13.451>9.488$，组合 p 值约 0.0093：单个 p 值都只算「边缘」，两段一致指向有效时组合证据更强。把一个 p 拉到 0.9，看证据怎样被稀释；把 $K$ 拉大，临界值右移（要更多阶段的证据才够）。上尾用 $e^{-x/2}\\sum_{j=0}^{K-1}(x/2)^j/j!$ 精确算，无需查表。</p>";
    }
    p1In.oninput = p2In.oninput = KIn.oninput = aIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $p_1=0.04,p_2=0.03$，先猜 $X$ 是否大于 9.488。(2) 把 $p_2$ 拉到 0.9，看组合 p 值是否还小于 0.05。(3) 把 $K$ 拉到 6，看临界值右移多少、并想清楚「多阶段」为什么要求更多证据。

**最后解释**：Fisher 组合把「每阶段各自的证据」累加，而它的零分布只依赖「p 值独立均匀」这一条，与阶段里做了什么设计决定无关。

## 交互演示：图 13.2　条件效能与样本量重估

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 13.2　给定期中 $Z(t_1)$，要加多少信息才够把握度</p>
    <p class="viz-sub">调期中趋势、真值假设与目标把握度，看 $\mathrm{CP}(m,\theta)$ 曲线与所需信息膨胀倍数。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c13-z1">期中 Z(t1) <output id="c13-z1-out">0.80</output></label>
        <input type="range" id="c13-z1" min="-1" max="3" step="0.05" value="0.8">
      </div>
      <div class="ctl">
        <label for="c13-t1">信息分数 t1 <output id="c13-t1-out">0.50</output></label>
        <input type="range" id="c13-t1" min="0.1" max="0.9" step="0.05" value="0.5">
      </div>
      <div class="ctl">
        <label for="c13-th">漂移 theta <output id="c13-th-out">2.80</output></label>
        <input type="range" id="c13-th" min="0" max="5" step="0.1" value="2.8">
      </div>
      <div class="ctl">
        <label for="c13-cp">目标把握度 <output id="c13-cp-out">0.80</output></label>
        <input type="range" id="c13-cp" min="0.5" max="0.95" step="0.01" value="0.8">
      </div>
    </div>
    <div id="c13-fig2"></div>
    <div class="viz-readout" id="c13-readout2"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c13-fig2");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var zIn = document.getElementById("c13-z1"), tIn = document.getElementById("c13-t1"),
        thIn = document.getElementById("c13-th"), cpIn = document.getElementById("c13-cp"),
        out = document.getElementById("c13-readout2");
    function draw() {
      var Z1 = +zIn.value, t1 = +tIn.value, th = +thIn.value, target = +cpIn.value, c = 1.96;
      document.getElementById("c13-z1-out").textContent = C.fmt(Z1, 2);
      document.getElementById("c13-t1-out").textContent = C.fmt(t1, 2);
      document.getElementById("c13-th-out").textContent = C.fmt(th, 1);
      document.getElementById("c13-cp-out").textContent = C.fmt(target, 2);
      var b1 = Math.sqrt(t1) * Z1;
      function cp(m) {
        if (m <= t1 + 1e-6) return (b1 / Math.sqrt(m) > c) ? 1 : 0;
        return 1 - C.pnorm((c * Math.sqrt(m) - b1 - th * (m - t1)) / Math.sqrt(m - t1));
      }
      var pts = [], mNeed = null;
      for (var j = 0; j <= 200; j++) {
        var m = t1 + (4 - t1) * j / 200;
        pts.push([m, cp(m)]);
        if (mNeed === null && cp(m) >= target) mNeed = m;
      }
      var chart = new C.Chart(host, { height: 290, xDomain: [t1, 4], yDomain: [0, 1],
        xLabel: "总信息倍数 m（原计划=1）", yLabel: "条件效能 CP", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 2); }, yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([t1, 4], [0, 1]).axes();
      chart.hline(target, { color: "var(--series-2)", dash: "3 3", label: "目标" });
      chart.vline(1, { color: "var(--ink-3)", dash: "3 3", label: "原计划" });
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      if (mNeed !== null) chart.vline(mNeed, { color: "var(--accent)", dash: "3 3", label: "所需 m" });
      out.innerHTML = "<p><strong>$Z(t_1)=" + C.fmt(Z1, 2) + ",\\ t_1=" + C.fmt(t1, 2) + ",\\ \\theta=" + C.fmt(th, 1) + "$</strong>：$b_1=\\sqrt{t_1}Z_1=" + C.fmt(b1, 3) + "$，$\\mathrm{CP}(m=1,\\theta)=" + C.fmt(cp(1), 3) + "$。</p>" +
        "<p>达到目标 " + C.fmt(target, 2) + " 需要 $m\\approx" + (mNeed === null ? ">4（本图范围内达不到）" : C.fmt(mNeed, 2)) + "$，即把总信息放大到原计划的 " + (mNeed === null ? "超过 4" : C.fmt(mNeed, 2)) + " 倍。</p>" +
        "<p>$\\mathrm{CP}(m,\\theta)=1-\\Phi\\!\\left(\\frac{c\\sqrt m-b_1-\\theta(m-t_1)}{\\sqrt{m-t_1}}\\right)$。把 $\\theta$ 拉到 0（按 $H_0$ 算，等价于 futility 视角）：CP 大幅下降、所需 $m$ 可能根本不存在；把 $\\theta$ 拉到 5（过度乐观）：CP 虚高、加样不足。这就是 13.3 要求<strong>预先声明用哪个 $\\theta$</strong> 的原因。把 $Z_1$ 拉到 2.5，看即使不加样 CP 也已很高。</p>";
    }
    zIn.oninput = tIn.oninput = thIn.oninput = cpIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $Z_1=0.8,\theta=2.8,m=1$，先猜 CP 是否低于 0.8。(2) 把 $\theta$ 拉到 0，看所需 $m$ 是否消失（曲线是否还上得去）。(3) 把 $Z_1$ 拉到 2.5，看原计划是否已够。

**最后解释**：条件效能是「加多少样」的定量依据，但它的答案完全取决于你固定了哪个真值；点假设的过度自信由预测概率（第 10 章 10.4）补。

## 交互演示：图 13.3　适应性加样本：谁保住了 $\alpha$

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 13.3　$H_0$ 下两种最终分析的第一类错误率</p>
    <p class="viz-sub">期中按预设规则「CP 低就加样」，比较「把两阶段数据合并做一次 z 检验」与「Fisher 组合两阶段 p 值」。数据为教学构造的浏览器内模拟，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c13-n1">阶段1每臂人数 <output id="c13-n1-out">100</output></label>
        <input type="range" id="c13-n1" min="30" max="200" step="10" value="100">
      </div>
      <div class="ctl">
        <label for="c13-mul">加样倍数 <output id="c13-mul-out">2.0</output></label>
        <input type="range" id="c13-mul" min="1" max="4" step="0.25" value="2">
      </div>
      <div class="ctl">
        <label for="c13-thr">触发加样的 CP 阈值 <output id="c13-thr-out">0.60</output></label>
        <input type="range" id="c13-thr" min="0.1" max="0.95" step="0.05" value="0.6">
      </div>
    </div>
    <div id="c13-fig3"></div>
    <div class="viz-readout" id="c13-readout3"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c13-fig3");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var nIn = document.getElementById("c13-n1"), mIn = document.getElementById("c13-mul"),
        thIn = document.getElementById("c13-thr"), out = document.getElementById("c13-readout3");
    function chi2sf4(x) { var u = x / 2; return Math.exp(-u) * (1 + u); }
    function draw() {
      var n1 = +nIn.value, mult = +mIn.value, thr = +thIn.value;
      document.getElementById("c13-n1-out").textContent = n1;
      document.getElementById("c13-mul-out").textContent = C.fmt(mult, 2);
      document.getElementById("c13-thr-out").textContent = C.fmt(thr, 2);
      var R = 3000, rng = C.mulberry32(13100 + n1 + Math.round(mult * 10)),
          rejNaive = 0, rejFisher = 0, nAdd = 0;
      // H0 真：两阶段均值差都是 0，方差 1，每臂 n 人
      for (var r = 0; r < R; r++) {
        // 阶段1：两组各 n1 人，差的 z 值（方差 2/n1）
        var s1 = 0;
        for (var i = 0; i < n1; i++) s1 += C.rnorm(rng) - C.rnorm(rng);
        var z1 = s1 / Math.sqrt(2 * n1);
        var p1 = 2 * (1 - C.pnorm(Math.abs(z1)));
        // 用「设计 alternative」口径的 CP 决定是否加样（教学简化：z1 小则 CP 低）
        var cpSimple = C.pnorm(z1 / 2 + 0.5); // 单调递增代理，冻结在规则里
        var n2 = cpSimple < thr ? Math.round(n1 * (mult - 1)) : n1;
        if (n2 > n1) nAdd++;
        // 阶段2：只用新数据
        var s2 = 0;
        for (i = 0; i < n2; i++) s2 += C.rnorm(rng) - C.rnorm(rng);
        var z2 = s2 / Math.sqrt(2 * n2);
        var p2 = 2 * (1 - C.pnorm(Math.abs(z2)));
        // 朴素合并：把两阶段当一组数据做一次 z 检验
        var zPool = (s1 + s2) / Math.sqrt(2 * (n1 + n2));
        if (Math.abs(zPool) > 1.96) rejNaive++;
        // Fisher 组合：只用两阶段各自的 p 值
        var X = -2 * (Math.log(Math.max(1e-12, p1)) + Math.log(Math.max(1e-12, p2)));
        if (chi2sf4(X) < 0.05) rejFisher++;
      }
      var aN = rejNaive / R, aF = rejFisher / R;
      var chart = new C.Chart(host, { height: 260, xDomain: [-0.5, 2.5], yDomain: [0, 0.12],
        xLabel: "", yLabel: "模拟第一类错误率", xTicks: 3, yTicks: 4,
        xFormat: function (v) { return ["目标 0.05", "朴素合并", "Fisher 组合"][Math.round(v)] || ""; },
        yFormat: function (v) { return C.fmt(v, 3); } });
      chart.setScales([-0.5, 2.5], [0, 0.12]).axes();
      chart.hline(0.05, { color: "var(--ink-3)", dash: "3 3", label: "0.05" });
      chart.rect(0.7, 0, 0.6, aN, { color: "var(--series-2)", opacity: 0.8 });
      chart.rect(1.7, 0, 0.6, aF, { color: "var(--series-3)", opacity: 0.8 });
      chart.label(1, aN + 0.006, C.fmt(aN, 3));
      chart.label(2, aF + 0.006, C.fmt(aF, 3));
      out.innerHTML = "<p><strong>$H_0$ 真，$n_1=$" + n1 + "，加样倍数 " + C.fmt(mult, 2) + "，CP 阈值 " + C.fmt(thr, 2) + "$</strong>，" + R + " 次教学模拟；触发加样 " + nAdd + " 次（" + C.fmt(nAdd / R, 2) + "）。</p>" +
        "<p>朴素合并 z 检验的 $\\alpha\\approx" + C.fmt(aN, 3) + "$；Fisher 组合检验的 $\\alpha\\approx" + C.fmt(aF, 3) + "$；目标 0.05。</p>" +
        "<p>组合检验的两根柱子应稳定贴着 0.05（差别是 Monte Carlo 误差），因为每阶段 p 值在 $H_0$ 下条件均匀、与「是否加样」的决定独立；朴素合并把两阶段数据倒在一起再用 1.96，等于多做了一次未校正的检验，$\\alpha$ 会漂。把加样倍数拉大、阈值拉高，看朴素合并的漂移是否更明显。<strong>注意这是教学近似模拟</strong>：CP 用了单调代理而非 13.3 的精确公式，正式结论见 `code/chapter-13.R` 第 3 节。</p>";
    }
    nIn.oninput = mIn.oninput = thIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认参数下，先猜哪根柱子更接近 0.05。(2) 把加样倍数拉到 4，看朴素合并的 $\alpha$ 是否漂移更多。(3) 把 CP 阈值拉到 0.95（几乎总加样），看两根柱子的差。

**最后解释**：保 $\alpha$ 的不是「加样」本身，而是「每阶段各自出 p 值 + 预先冻结的组合函数」；这正是 13.2 的条件均匀性论证。

## 案例

**教学构造，非原书数据**：某三期试验，第 11 章固定设计给每臂 $n=200$、双侧 $\alpha=0.05$、设计 alternative $\theta_1=2.80$（信息尺度）。方案允许一次期中分析（$t_1=0.5$），预先声明：

- **组合函数**：Fisher $X=-2(\ln p_1+\ln p_2)$，$\alpha=0.05$，临界值 9.488；
- **加样规则**：若按 $\theta_1$ 算的 $\mathrm{CP}(m=1,\theta_1)<0.80$，把剩余信息放大到满足 $\mathrm{CP}=0.80$ 的最小 $m$（上限 2 倍）；
- **最终分析**：只用阶段 1 与阶段 2 各**自新收数据**的 p 值组合，禁止合并 z 检验。

一次实施路径：期中 $Z(t_1)=0.80$（$b_1=\sqrt{0.5}\cdot0.8=0.566$），阶段 1 p 值 $p_1=2[1-\Phi(0.8)]=0.424$。按 13.3 公式 $\mathrm{CP}(m=1,\theta_1)=1-\Phi\big((1.96-0.566-2.8\cdot0.5)/\sqrt{0.5}\big)=1-\Phi(0.035/0.707)\approx0.480$ —— 低于 0.80，触发加样（图 13.2）。解 $\mathrm{CP}(m,2.80)=0.80$，得 $m\approx1.9$（脚本第 2 节给精确值），即把阶段 2 的信息从 0.5 扩到 1.4，总信息约 1.9 倍。若阶段 2 得到 $p_2=0.03$，则 $X=-2(\ln0.424+\ln0.03)=7.526<9.488$，组合后**仍不拒绝**；若 $p_2=0.01$，则 $X=9.724>9.488$，拒绝。手算核对：$p_1=0.04,p_2=0.03$ 的标准例给 $X=13.451$，组合 p 值约 0.0093（13.2.1）。

**判断与边界**：加样提高了在 $H_1$ 下达到功效的机会，但因为最终用组合检验，$\alpha$ 仍锁定在 0.05；若研究者图省事把两阶段数据合并做一次 z 检验，规则就白写了（图 13.3）。另外，若加样决定偷看了阶段 2 的数据、或事后把 Fisher 换成逆正态组合，$\alpha$ 同样失守。本例是一次路径与手算，不是性能结论；正式方案须把「$\theta$ 用哪个口径、$m$ 上限、无效性边界、组合函数、模拟出的 $\alpha$/功效」全部冻结并附模拟报告。

## 原书例题精讲

> 以下例题对应原书 13.2–13.5 的公式与表格。原书没有编号例题，这里按主题重编；数值来自原书表格的标注印刷页，用 R 复算的标注 `code/chapter-13.R` 节号。

<div class="box">
<div class="ex-num">例题 13.1　两阶段设计的三个决策区</div>
<p>$\alpha=0.05$、$\alpha_1=0.2$，查原书表 13.1 得 $\alpha_0=0.0348$。分别判断 $p_1=0.02$、$p_1=0.10$、$p_1=0.50$ 的走向。</p>
<details><summary>展开答案</summary>
<div><p>$p_1=0.02\le0.0348$：停、拒绝 $H_0$（有效性早停）。$p_1=0.10\in(0.0348,0.2)$：进入第二阶段，继续入组。$p_1=0.50\ge0.2$：停、接受 $H_0$（无效性早停）。**读法**：$\alpha_0$ 与 $\alpha_1$ 把第一阶段结果分成「强有效 / 不确定 / 太弱」三区；$p_1$ 落在中间区才允许改样本量。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 13.2　乘积阈值与 Fisher 统计量的等价</div>
<p>$p_1=0.04,p_2=0.03$。用乘积准则 $p_1p_2\le c_{0.05}=0.0087$ 判断，并用 Fisher 统计量核对。</p>
<details><summary>展开答案</summary>
<div><p>乘积 $0.04\times0.03=0.0012<0.0087$，拒绝 $H_0$。Fisher 统计量 $X=-2(\ln0.04+\ln0.03)=13.451>\chi^2_{4,0.05}=9.488$，同样拒绝。两者等价：$p_1p_2\le e^{-\chi^2_4/2}\iff -2(\ln p_1+\ln p_2)\ge\chi^2_4$。**注意**：$c_{0.05}=0.0087$ 是乘积阈值，不是单个 $p$ 值的 0.05；不要把它和「$p_1<0.05$ 且 $p_2<0.05$」混为一谈（后者整体 $\alpha$ 约 0.0025，过保守）。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 13.3　条件错误率与第二阶段样本量</div>
<p>$n_1=100$、$Z_1=2.0$、$\hat\theta=0.4$、$\sigma=1$、$z_F=1.96$、$z_\beta=0.8416$。求 $n_2$、$c$，并核对 $\mathrm{CP}=0.80$。</p>
<details><summary>展开答案</summary>
<div><p>$n_2=((1.96+0.8416)/2)^2\times100=196.22$；$c=[2^2+1.96(1.96+0.8416)]/\sqrt{2^2+(1.96+0.8416)^2}=2.7572$。代回 CP 公式：$\mathrm{CP}=1-\Phi\big((\sqrt{296.22}\times2.7572-10\times2)/\sqrt{196.22}-\sqrt{196.22}\times0.4/2\big)=1-\Phi(-0.8416)=0.80$（`code/chapter-13.R` 第 5 节）。**读法**：$Z_1=2.0$ 给出 $\hat\theta=0.4$，恰好等于设计真值，所以按 $\hat\theta$ 算的 $n_2$ 正好达到 0.80；若 $\hat\theta$ 被高估，$n_2$ 会偏小、实际 CP 不足。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 13.4　适应性成组序贯的 $T_k$</div>
<p>五组等样本量，组内 $Z=(1.2,1.8,2.2,2.6,3.0)$。算 $T_3,T_5$，并与 OF 末期界值 2.04 比较。</p>
<details><summary>展开答案</summary>
<div><p>$T_k=(1/\sqrt k)\sum_{j=1}^kZ_j$。$T_3=(1.2+1.8+2.2)/\sqrt3=5.2/1.732=3.00$；$T_5=10.8/\sqrt5=10.8/2.236=4.83$。$T_3=3.00>2.04$，$T_5=4.83>2.04$，都拒绝 $H_0$。**注意**：这里每组 $Z_j$ 用的是**组内新数据**，不是累计数据；若把累计 $Z$ 再代进 (13.2)，会重复计算、夸大证据。**读法**：$T_k$ 的构造让「每组样本量可依赖过去」不影响零分布，只要 $Z_j$ 独立标准正态。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 13.5　自行设计试验的权重递归</div>
<p>$n_k=100$、$\hat\theta=0.4$、$\sigma=1$、单边 $\alpha=0.025$、功效 0.8，教学设定 $S_1=2.0,S_2=1.6$。算 $N_1^*,w_1,N_2^*,w_2$ 与最终 $T_K$。</p>
<details><summary>展开答案</summary>
<div><p>第 1 组：$N_1^*=4/0.16\times(1.96+0.8416)^2=196.22$，$w_1=\sqrt{100/196.22}=0.7139$，$\sum w^2=0.5096<1$，继续。第 2 组：$z_\alpha-\sum w_jS_j=1.96-0.7139\times2=0.5322$，分母 $\sqrt{0.4904}=0.7003$，括号内 $0.5322/0.7003+0.8416=1.6016$，$N_2^*=25\times1.6016^2=64.13$；原始 $w_2=\sqrt{100/64.13\times0.4904}=0.8744$，$\sum w^2=1.274>1$，故第 2 组为最后一组，重设 $w_2=\sqrt{0.4904}=0.7003$。$T_K=0.7139\times2.0+0.7003\times1.6=2.548>1.96$，拒绝 $H_0$（`code/chapter-13.R` 第 7 节）。**读法**：$N_2^*$ 小说明第 2 组「本不需要这么多」，但实际仍收 100 人，故权重被压低；重设后权重平方和恰为 1，$T_K$ 零分布不变。</p></div>
</details>
</div>

<div class="box">
<div class="ex-num">例题 13.6　表 13.1 的单调性</div>
<p>查表 13.1：$\alpha_1$ 从 0.1 增到 0.6 时，$\alpha_0$ 从 0.0426 降到 0.0207。解释为什么 $\alpha_1$ 越大、$\alpha_0$ 越小。</p>
<details><summary>展开答案</summary>
<div><p>$\alpha_1$ 是无效性早停界：$\alpha_1$ 越大，第一阶段「因无效而停」的机会越多。停在无效侧本身也消耗整体错误率预算（虽然它不拒绝 $H_0$，但它改变了后续检验的机会结构），为把总 $\alpha$ 固定在 0.05，有效性早停界 $\alpha_0$ 必须更严。由方程 (13.2) $\alpha_0+c_\alpha(\log\alpha_1-\log\alpha_0)=\alpha$ 也可看出：$\alpha_1$ 增大，$\log\alpha_1$ 增大，为保持等式，$\alpha_0$ 必须减小。**边界**：$\alpha_1$ 不能任意大；若 $\alpha_1$ 接近 1，$\alpha_0$ 会小到几乎不可能早停有效，设计失去「早停获益」的意义。</p></div>
</details>
</div>

## 练习

<div class="exercise">
<div class="ex-num">练习 13.1　定义：适应性改的是什么</div>
<p>第 12 章固定边界与第 13 章适应性设计的根本差别是什么？列出两类「可以改」与「不能改」。</p>
<details><summary>展开答案</summary>
<div><p>第 12 章允许多次看数据并依边界早停，但 $K$、信息路径、边界、样本量全程冻结；第 13 章允许**按期中数据改后续设计**（样本量/信息、阶段权重、分配、臂的取舍、终点细化）。可以改：上述后续设计元素。不能改：组合函数 $C$、整体 $\alpha$、以及「决定只能依赖过去数据」这条元规则。改设计后最终分析必须用组合检验或条件误差法，不能把数据倒在一起做一次普通检验。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.2　推导：Fisher 统计量的分布</div>
<p>证明 $U\sim\mathrm{Unif}(0,1)$ 时 $-2\ln U\sim\chi^2_2$，并推出 $X=-2\sum_{k=1}^K\ln p_k\sim\chi^2_{2K}$。</p>
<details><summary>展开答案</summary>
<div><p>$\Pr(-2\ln U\le x)=\Pr(U\ge e^{-x/2})=1-e^{-x/2}$，即 $\mathrm{Exp}(1/2)$ 的分布函数，密度 $\tfrac12e^{-x/2}$，正是 $\chi^2_2$。$K$ 个独立 $\chi^2_2$ 相加（可加性）得 $\chi^2_{2K}$。上尾闭式 $\Pr(\chi^2_{2K}>x)=e^{-x/2}\sum_{j=0}^{K-1}(x/2)^j/j!$ 由 Erlang 分布得，图 13.1 与脚本第 1 节用它精确算 p 值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.3　数值/代码：手算标准例</div>
<p>$p_1=0.04,p_2=0.03$，算 $X$、$\chi^2_4$ 的 95% 临界值与组合 p 值，给结论。</p>
<details><summary>展开答案</summary>
<div><p>$X=-2(\ln0.04+\ln0.03)=13.451$；$\chi^2_4$ 上尾 $=e^{-x/2}(1+x/2)$，令其 $=0.05$ 解得临界值 $9.488$；组合 p 值 $=e^{-6.7255}(1+6.7255)=0.0093$。$13.451>9.488$ → 拒绝 $H_0$。R：<code>X &lt;- -2*sum(log(c(.04,.03))); c(X=X, crit=qchisq(.95,4), p=pchisq(X,4,lower.tail=FALSE))</code>，见 `code/chapter-13.R` 第 1 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.4　推导：条件均匀性与 $\alpha$ 保持</div>
<p>写出 $p_k\mid\mathcal F_{k-1},d_k$ 的分布，并论证「$d_k=g_k(\mathcal F_{k-1})$ 任意」时整体 $\alpha$ 不变。</p>
<details><summary>展开答案</summary>
<div><p>在 $H_0$ 下 $p_k\mid\mathcal F_{k-1},d_k\sim\mathrm{Unif}(0,1)$ 且 $p_k\bot\mathcal F_{k-1}$：第 $k$ 阶段是新数据，与过去独立；$d_k$ 只是过去的函数，故不影响本阶段 p 值的条件分布。由归纳/迭代期望，$(p_1,\dots,p_K)$ 联合分布仍是独立均匀，与所有 $d_k$ 无关；于是 $\Pr_{H_0}(C(p_1,\dots,p_K)\le\alpha)=\alpha$ 由冻结的 $C$ 决定。核心是「阶段数据互不重叠 + 决定可预测 + $C$ 冻结」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.5　推导：条件效能公式</div>
<p>由 $B(m)=\theta m+W(m)$、$B(t_1)=b_1$，推导 $\mathrm{CP}(m,\theta)=1-\Phi\!\big(\frac{c\sqrt m-b_1-\theta(m-t_1)}{\sqrt{m-t_1}}\big)$。</p>
<details><summary>展开答案</summary>
<div><p>Brownian 独立增量：$B(m)=B(t_1)+\theta(m-t_1)+[W(m)-W(t_1)]$，其中 $W(m)-W(t_1)\sim\mathrm{N}(0,m-t_1)$ 独立于 $\mathcal F_{t_1}$。拒绝条件 $B(m)/\sqrt m>c\iff B(m)>c\sqrt m$。故 $\mathrm{CP}=1-\Phi\big(\frac{c\sqrt m-b_1-\theta(m-t_1)}{\sqrt{m-t_1}}\big)$。$m=1$ 为原计划；解 $\mathrm{CP}\ge1-\beta$ 的最小 $m$ 即样本量重估（图 13.2、脚本第 2 节）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.6　数值/代码：样本量重估</div>
<p>$c=1.96,t_1=0.5,Z_1=0.8,\theta=2.8$，算 $\mathrm{CP}(m=1,\theta)$ 与达到 0.80 所需 $m$。</p>
<details><summary>展开答案</summary>
<div><p>$b_1=\sqrt{0.5}\cdot0.8=0.566$；$\mathrm{CP}(1)=1-\Phi\big((1.96-0.566-1.4)/0.707\big)=1-\Phi(-0.0085)\approx0.503$（讲义案例按 $0.035/0.707$ 给约 0.480，差异来自四舍五入，精确值以脚本为准）。求 $\mathrm{CP}(m,2.8)=0.80$ 的最小 $m$ 约 1.9。R 见 `code/chapter-13.R` 第 2 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.7　反例与边界：权重偷看本阶段 p 值</div>
<p>某「自行设计」规则写「若 $p_k<0.05$ 就把 $w_k$ 调成 3，否则 0.5」，再用固定 $\chi^2$ 临界值判组合统计量。会怎样？</p>
<details><summary>展开答案</summary>
<div><p>$w_k$ 与 $p_k$ 由同一批数据决定，二者相关，$p_k\mid\mathcal F_{k-1},w_k$ 不再均匀，13.2/13.5 的条件均匀性论证断裂；$X=\sum w_k(-2\ln p_k)$ 的零分布被人为放大，$\alpha$ 远超标称。补救：① 权重只做 $\mathcal F_{k-1}$ 的函数（可预测）；② 或按「给定已实现权重序列」的条件分布重算临界值；③ 或用条件误差递归 $\alpha_k$ 守恒。**事后挑规则/权重**与「事后挑看数据的时点」（第 12 章）是同一类错误。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.8　反例与边界：把两阶段数据倒在一起</div>
<p>方案写了 Fisher 组合，最终分析却把阶段 1 数据也计入阶段 2 的 z 检验再取 p 值组合。会怎样？</p>
<details><summary>展开答案</summary>
<div><p>$p_2$ 与 $p_1$ 不再独立（共享阶段 1 数据），$(p_1,p_2)$ 的联合分布不再是独立均匀，Fisher 统计量的 $\chi^2_4$ 零分布失效，$\alpha$ 会漂（图 13.3 的「朴素合并」柱）。必须**每阶段只用本阶段新数据**算 p 值；若要利用全部数据的效率，用第 12 章的固定边界/$\alpha$ 消耗路线，而不是混合两套。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.9　方法对比：条件效能 vs 预测概率</div>
<p>两者各固定什么、各回答什么？为什么方案要预先声明用哪个 $\theta$？</p>
<details><summary>展开答案</summary>
<div><p>条件效能固定真值 $\theta$（设计 alternative、$H_0$ 或当前 $\hat\theta$），回答「若真值恰是 $\theta$，做完能否阳性」；预测概率对 $\theta$ 的后验取平均，回答「把不确定性算进去，最终成功概率」。用 $\hat\theta$（current trend）会因期中噪声过度自信、加样不足；用 $\theta_1$（under $H_1$）较保守。两者可差很远，故 $\theta$ 口径必须写进方案，不能看结果再挑（承第 10 章 10.4）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.10　数值/代码：$\alpha$ 保持模拟</div>
<p>说明 `code/chapter-13.R` 第 3 节与图 13.3 在验证什么，以及为什么组合检验的柱子贴着 0.05 而朴素合并会漂。</p>
<details><summary>展开答案</summary>
<div><p>验证：在 $H_0$ 下按预设规则「CP 低就加样」重复模拟，统计两种最终分析的拒绝频率。组合检验里每阶段 p 值条件均匀且与加样决定独立，故 $\alpha$ 由冻结的 Fisher 临界值锁定在 0.05（剩下是 Monte Carlo 误差）；朴素合并把两阶段数据当一次检验用 1.96，等于多做一次未校正的看数据，$\alpha$ 漂移。脚本第 3 节用基础 R、固定种子 20261213，报两种频率与加样触发率；这是教学近似模拟，不冒充原书或论文的正式结论。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.11　设计判断：盲态与非盲态重估</div>
<p>① 中期只按合并方差重估样本量（不揭盲）；② 按组间效应趋势重估。各需要组合检验吗？</p>
<details><summary>展开答案</summary>
<div><p>① 盲态重估只看 nuisance 参数（方差），不利用组间差异，对 $\alpha$ 影响极小，通常可用预先写好的公式直接改 $n$ 并用普通最终检验（仍须写入方案、报敏感性）。② 非盲态重估用了组间效应，属于「看数据改设计」，必须用组合检验或条件误差法保 $\alpha$（13.4、图 13.3）。分界线不是「改了多少」，而是「决定有没有用到与假设检验相关的信息」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.12　数值：验证表 13.1 的一格</div>
<p>$\alpha=0.05$、$\alpha_1=0.4$。用方程 (13.2) 验证 $\alpha_0=0.0263$。</p>
<details><summary>展开答案</summary>
<div><p>$c_{0.05}=0.008705$。代入 $\alpha_0=0.0263$：$0.0263+0.008705\times(\ln0.4-\ln0.0263)=0.0263+0.008705\times2.721=0.0263+0.02369=0.0500$。**读法**：表 13.1 的每一格都由 (13.2) 解出；手算时注意 $\log$ 是自然对数，不是常用对数。`code/chapter-13.R` 第 4 节用 `uniroot` 复算六格，结果与书值一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.13　推导：乘积准则与 Fisher 统计量等价</div>
<p>证明 $p_1p_2\le c_\alpha=\exp(-\chi^2_{4,\alpha}/2)$ 等价于 $-2(\ln p_1+\ln p_2)\ge\chi^2_{4,\alpha}$。</p>
<details><summary>展开答案</summary>
<div><p>两边取对数：$\ln(p_1p_2)\le-\chi^2_{4,\alpha}/2$，即 $-2(\ln p_1+\ln p_2)\ge\chi^2_{4,\alpha}$。左边正是 Fisher 统计量 $X$，故乘积准则与「$X$ 超过自由度 4 的卡方临界值」完全等价。**边界**：等价只在 $K=2$ 时成立；$K>2$ 时 Fisher 统计量是 $-2\sum\ln p_k$，没有简单的「乘积 ≤ 常数」形式（乘积阈值会依赖 $K$）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.14　数值：条件效能与样本量</div>
<p>$n_1=100$、$Z_1=1.5$、$\hat\theta=0.3$、$\sigma=1$、$z_F=1.96$、$z_\beta=0.8416$。求 $n_2$ 与 $c$，并判断 $\mathrm{CP}$ 是否达到 0.80。</p>
<details><summary>展开答案</summary>
<div><p>$n_2=((1.96+0.8416)/1.5)^2\times100=(1.8677)^2\times100=348.8$；$c=[1.5^2+1.96(2.8016)]/\sqrt{1.5^2+(2.8016)^2}=(2.25+5.491)/\sqrt{2.25+7.849}=7.741/3.178=2.436$。按公式构造，CP 应恰为 0.80（因为 $n_2$ 就是按 $\hat\theta$ 反解的）；数值核对：$\mathrm{CP}=1-\Phi(z_F-\sqrt{n_2}\hat\theta/(2\sigma))=1-\Phi(1.96-18.68\times0.3/2)=1-\Phi(-0.842)=0.80$。**读法**：$Z_1$ 从 2.0 降到 1.5，所需 $n_2$ 从 196 增到 349，约 1.78 倍——$n_2\propto1/Z_1^2$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.15　推导：$\hat\theta$ 代入后的 $n_2$ 公式</div>
<p>由 $n_2=4\sigma^2(z_F+z_\beta)^2/\theta^2$ 与 $\hat\theta=2\sigma Z_1/\sqrt{n_1}$，推出 $n_2=((z_F+z_\beta)/Z_1)^2n_1$。</p>
<details><summary>展开答案</summary>
<div><p>把 $\theta=\hat\theta=2\sigma Z_1/\sqrt{n_1}$ 代入：$n_2=4\sigma^2(z_F+z_\beta)^2/(4\sigma^2Z_1^2/n_1)=((z_F+z_\beta)^2/Z_1^2)n_1$。**要点**：这个式子把「样本量重估」变成 $Z_1$ 的简单函数；$Z_1$ 很小（期中趋势弱）时 $n_2$ 爆炸，所以实际方案必须设 $n_2$ 上限，否则一次偶然的低 $Z_1$ 会把试验拖成无底洞。**边界**：用 $\hat\theta$ 等于用同一批数据既估效应又定样本量，虽然组合检验保 $\alpha$，但功效可能因 $\hat\theta$ 的向上偏差而虚高；正式方案常用设计 alternative 或 shrunken estimate。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.16　数值：$T_k$ 与成组序贯界值</div>
<p>四组等样本量，$Z=(0.5,1.0,1.5,2.0)$。算 $T_2,T_4$，与 Pocock 常数 2.361（$K=4$，双侧 $\alpha=0.05$）比较。</p>
<details><summary>展开答案</summary>
<div><p>$T_2=(0.5+1.0)/\sqrt2=1.5/1.414=1.061$；$T_4=(0.5+1.0+1.5+2.0)/2=5.0/2=2.500$。$T_2=1.061<2.361$，继续；$T_4=2.500>2.361$，拒绝 $H_0$。**注意**：$T_k$ 的分母是 $\sqrt k$（等样本量），不是 $\sqrt N_k$ 的原始人数；把 $Z_j$ 当成累计 $Z$ 再算会重复计入早期数据，得到虚高的 $T_k$。**读法**：$Z_j$ 是每组新数据的标准化组内差，$T_k$ 才是累计证据。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.17　反例：把「总组数不固定」当成「可以无限入组」</div>
<p>自行设计试验不预设 $K$，是否意味着可以一直入组直到显著？</p>
<details><summary>展开答案</summary>
<div><p>不是。原书明确指出 $K$ 是**有界的随机变量**，理论上不会趋于无穷；权重递归 $\sum w_j^2\ge1$ 会强制某组成为最后一组，且实际方案还要设操作上限（预算、伦理、时间）。若真的无限入组直到 $T_K\ge z_\alpha$，就是在做无穷次检验，$\alpha$ 必然失控，且违背「预先规则」原则。**正确理解**：「不预设 $K$」是把「何时停」交给数据与权重规则，不是取消停止规则；规则本身仍须冻结、可审计、有上限。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.18　方法对比：适应性成组序贯 vs 自行设计</div>
<p>两者都允许中期改设计，核心差别是什么？各适合什么场景？</p>
<details><summary>展开答案</summary>
<div><p>适应性成组序贯（13.4）预设最大组数 $K$ 与各组样本量，允许 $n_k$ 依赖前 $k-1$ 组数据，但停止与最终检验仍按成组序贯边界/组合函数；自行设计（13.5）预设各组样本量 $n_k$，但总组数 $K$ 不预设，由权重递归 $\sum w_j^2$ 决定何时收尾。前者适合「最多看几次、每次多少人」可事先规划的试验；后者适合「不知道需要几组、想让数据决定总样本」的场景，但实现与监控更复杂。**共同底线**：决定只依赖过去、权重可预测、组合/加权统计量的零分布事先可算、整体 $\alpha$ 与功效须模拟验证。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 适应性试验设计 | adaptive design | 按期中数据改后续设计 |
| 组合检验 | combination test | 合并各阶段 p 值保 $\alpha$ |
| Fisher 组合检验 | Fisher's combination test | $-2\sum\ln p_k\sim\chi^2_{2K}$ |
| 阶段 p 值 | stage-wise p-value | 只用本阶段新数据 |
| 条件均匀分布 | conditional uniformity | $p_k\mid\mathcal F_{k-1}\sim U(0,1)$ |
| 可预测决定 | predictable decision rule | $d_k=g_k(\mathcal F_{k-1})$ |
| 独立增量 | independent increments | Brownian 结构基础 |
| 逆正态组合 | inverse-normal combination | Stouffer / Lehmacher–Wassmer |
| 卡方分布 | chi-square distribution | $\chi^2_{2K}$ |
| Erlang 上尾 | Erlang survival function | 偶自由度卡方闭式 |
| 条件效能 | conditional power | $\mathrm{CP}(m,\theta)$ |
| 预测概率 | predictive probability | 后验平均的成功概率 |
| 样本量重估 | sample size re-estimation | 按 CP/PP 调整剩余信息 |
| 信息膨胀倍数 | information inflation factor | $m$ |
| 盲态重估 | blinded re-estimation | 只看 nuisance 参数 |
| 非盲态重估 | unblinded re-estimation | 用到组间效应 |
| 适应性成组序贯 | adaptive group sequential | 序贯 + 改设计 |
| 条件误差 | conditional error | $\alpha_k$ 递归守恒 |
| 自行设计试验 | self-designing trial | 权重与样本量由数据递归决定 |
| 阶段权重 | stage weight | $w_k$，须可预测 |
| 预先冻结 | pre-specified / frozen | 组合函数与 $\alpha$ 不可事后改 |
| 可审计 | auditable | 规则写进方案、事后可复算 |
| 事前模拟 | pre-trial simulation | 报 $\alpha$ 与功效 |
| 选择性偏倚 | selection bias | 事后挑规则的结果 |
| 两阶段设计 | two-stage design | 转折点前后各检验一次 |
| 转折点 | change point | 第一阶段与第二阶段的分界 |
| 有效性早停界 | efficacy stopping boundary | $\alpha_0$，$p_1\le\alpha_0$ 即停 |
| 无效性早停界 | futility stopping boundary | $\alpha_1$，$p_1\ge\alpha_1$ 即停 |
| 条件错误率函数 | conditional error function | $F(z)$，$\int F\varphi=\alpha$ |
| 乘积阈值 | product threshold | $c_\alpha=\exp(-\chi^2_{4,\alpha}/2)$ |
| 阶段样本量 | stage sample size | $n_k$，可依赖过去数据 |
| 条件效能曲线 | conditional power curve | $\mathrm{CP}(m,\theta)$ 对 $m$ 的曲线 |
| 当前趋势 | current trend | 用 $\hat\theta$ 算 CP 的口径 |
| 设计备择 | design alternative | 方案预设的 $\theta_1$ |
| 盲态 | blinded | 只看合并方差等 nuisance 参数 |
| 非盲态 | unblinded | 用到组间效应 |
| 样本量上限 | cap on sample size | 防止 $n_2$ 因 $Z_1$ 小而无界膨胀 |
| 加权 z 和 | weighted z-sum | $T_K=\sum w_kS_k$ |
| 权重递归 | weight recursion | 由 $N_k^*$ 反推 $w_k$ |
| 总组数 | number of stages | 自行设计中为有界随机变量 |
| 有界随机变量 | bounded random variable | $K$ 不会趋于无穷 |
| 可预测权重 | predictable weight | $w_k$ 只依赖 $\mathcal F_{k-1}$ |
| 操作特性 | operating characteristics | $\alpha$、功效、期望样本量等 |
| 模拟研究 | simulation study | 验证自适应设计性能 |
| 无缝二期/三期 | seamless phase II/III | 两期数据联合建模决策 |
| 组合 p 值 | combined p-value | 由 $C(p_1,\dots,p_K)$ 算出的整体 p 值 |
| 收缩估计 | shrunken estimate | 抑制 $\hat\theta$ 的向上偏差 |

## 易错点

1. **以为「适应性」= 想怎么改就怎么改**：改的规则 $g$ 必须冻结、可审计（13.1）。
2. **把两阶段数据倒在一起再组合 p 值**：p 值不再独立，$\chi^2$ 零分布失效（练习 13.8）。
3. **决定偷看本阶段数据**：$d_k$ 必须是 $\mathcal F_{k-1}$ 的函数（13.2.2）。
4. **事后换组合函数或 $\alpha$**：等于多重比较（第 12 章同戒）。
5. **加权 Fisher 用固定 $\chi^2$ 临界值**：数据依赖权重下不再自动成立，须按已实现权重求条件分布（13.5）。
6. **权重与本阶段 $p_k$ 联动**：条件均匀性断裂、$\alpha$ 失控（练习 13.7）。
7. **把条件效能当预测概率**：CP 固定点假设、可过度自信（练习 13.9）。
8. **用 $\hat\theta$ 算 CP 却不声明**：current trend 会系统性加样不足。
9. **CP 低就自动停**：CP 只是决策输入，还要看安全性、可行性与 $m$ 上限。
10. **非盲态加样仍用普通合并 z 检验**：$\alpha$ 会漂（图 13.3）。
11. **以为「漂移很小」就可以不论证**：确证性试验的 $\alpha$ 是承诺，不是近似（13.4）。
12. **把「盲态/非盲态」当成改动大小之分**：分界是决定有没有用到组间效应（练习 13.11）。
13. **把 $K$ 个「中性阶段」$p=1$ 当真实阶段**：图 13.1 里仅作密度示意，不改变统计量。
14. **编造原书 13.5 权重递归与临界值**：标「待核」，回 PDF 印刷页 320–322 核对。
15. **沿用上一本英文书的组合检验设定/数据**：本书 13.x 独立，按中文原著核对。
16. **拿 PDF 物理页当印刷页**：引用一律物理页减 14。
17. **把 $\alpha_1$ 当整体 $\alpha$**：$\alpha_1$ 是无效性早停界，不是整体显著性水平；整体 $\alpha$ 由 (13.2) 同时约束 $\alpha_0,\alpha_1$。
18. **把 $c_\alpha$ 当单次 $p$ 阈值**：$c_{0.05}=0.0087$ 是两阶段 $p_1p_2$ 的乘积阈值，不是「$p<0.0087$」的单次检验。
19. **用累计 $Z$ 代 $T_k$**：$T_k=(1/\sqrt k)\sum Z_j$ 里的 $Z_j$ 是每组**新数据**的组内统计量；把累计 $Z$ 再求和会重复计入早期数据。
20. **不设 $n_2$ 上限**：$n_2\propto1/Z_1^2$，$Z_1$ 偶然偏小会把样本量炸到不可行；方案必须预设 cap 与放弃规则。
21. **把「总组数不固定」当「无限入组」**：$K$ 有界，权重递归会强制收尾；无限入组等于无穷次检验（练习 13.17）。
22. **把条件效能当成功保证**：CP 是「若真值恰为 $\theta$」的条件概率，不是试验成功概率；用 $\hat\theta$ 算会过度自信（13.3）。

## 原书问题记录

| 位置 | 现象 | 处理 |
|---|---|---|
| 13.6 小结（印刷页 322） | 整理 HTML 出现两个「13.6 小结」标题 | 判定为整理重复；本讲只保留一个，标「待核」 |
| 13.2 Fisher 组合公式 / 13.3 条件效能公式 | OCR 把个别括号、求和下标识别变形（如 (13.2) 的绝对值） | 已按标准形式重写；关键式用 R 数值核对（`code/chapter-13.R` 第 5 节），标「教学补充」 |
| 表 13.1（印刷页 316） | 文本层可读，六格 $\alpha_0$ 已逐项核对 | `code/chapter-13.R` 第 4 节用 `uniroot` 复算：0.0426/0.0348/0.0299/0.0263/0.0233/0.0207，与书值一致 |
| 13.5 自行设计试验的权重递归（印刷页 320–322） | 文本层可读，但公式密集、部分上下标易拼接 | 已按原书逐式引用（$S_k$、$T_K$、$N_k^*$、$w_k$、$\sum w_j^2$ 规则）；R 第 7 节给一条教学路径核对权重 |
| 表 13.2/13.3（章内模拟结果） | 文本层缺表，正文只给结论性文字 | 不编造数值；本讲只引「适应性设计平均样本量更少/更稳健」等方向性结论，精确数字标「待核」 |

> 说明：以上「待核」项在对应精读时回 PDF 核实；核实前不当作定论。

## 复现记录

- 环境：R 4.6.0（以集成者实际运行为准）。
- 脚本：`code/chapter-13.R`，固定种子 `20261213`；只用 R 基础包。
- 复算内容：① Fisher 统计量 $X$、`qchisq(0.95,4)` 临界值与 `pchisq` 组合 p 值，并用 Erlang 闭式核对（图 13.1、练习 13.3）；② 条件效能 $\mathrm{CP}(m,\theta)$ 与达到 0.80 的最小 $m$（图 13.2、练习 13.5/13.6）；③ $H_0$ 下「预设加样规则」的模拟：朴素合并 z 检验 vs Fisher 组合检验的第一类错误率与加样触发率（图 13.3、练习 13.10）；④ 两阶段设计 $c_{0.05}$ 与表 13.1 的 $\alpha_0$ 六格（13.2、例题 13.1/13.6）；⑤ 原书 13.3 的 $n_2,c$ 公式与 $\mathrm{CP}=0.80$ 核对（例题 13.3、练习 13.14）；⑥ 适应性成组序贯 $T_k$ 的矩与相关性（13.4、练习 13.16）；⑦ 自行设计试验的权重递归教学路径（13.5、例题 13.5）。
- 实际运行（2026-11-07，命令 `/usr/bin/time -p Rscript code/chapter-13.R`）：

```text
R: R version 4.6.0 (2026-04-24) 

[1] Fisher 组合检验
p1=0.04 p2=0.03 -> X =13.4509
chi2_4 临界值(qchisq) =9.4877 组合 p 值(pchisq) =0.009271 Erlang 闭式 =0.009271
结论: 拒绝 H0 
Erlang 闭式在 x=crit 处 = 0.05 （应 = alpha）
  K=1 临界值 chi2_2 = 5.991
  K=2 临界值 chi2_4 = 9.488
  K=3 临界值 chi2_6 = 12.592
  K=4 临界值 chi2_8 = 15.507
  K=5 临界值 chi2_10 = 18.307
  K=6 临界值 chi2_12 = 21.026

[2] 条件效能（Z1=0.8, t1=0.5, theta=2.8）
  CP(m=1, theta) = 0.5032 
  CP(m=1, theta=0) = 0.0243   CP(m=1, theta=5) = 0.9411 
  达到 CP=0.80 的最小 m = 1.4207  -> CP = 0.8 
  案例：p1=2(1-Phi(0.8)) = 0.4237 
  p1=0.424, p2=0.03 -> X =8.729 (临界 9.488) -> 不拒绝

[3] H0 下模拟（目标 alpha=0.05, R=20000）
  n1=100 mult=2 thr=0.6: 朴素合并=0.0523 Fisher=0.0508 加样触发率=0
  n1=100 mult=4 thr=0.6: 朴素合并=0.0478 Fisher=0.0504 加样触发率=0.304
  n1=100 mult=2 thr=0.95: 朴素合并=0.0493 Fisher=0.0491 加样触发率=0
  说明：Fisher 柱应贴 0.05（剩余为 Monte Carlo 误差）；朴素合并把两阶段
        数据倒在一起用 1.96，等于多做一次未校正检验，alpha 会漂。
        这是教学近似模拟（CP 用单调代理），不冒充原书或论文正式结论。

[4] Fisher 两阶段设计：c_0.05 与 alpha0(alpha1)
  c_0.05 = exp(-chi2_4,0.95/2) = 0.008705 （书值 0.0087）
  alpha1=0.1 -> alpha0=0.0426
  alpha1=0.2 -> alpha0=0.0348
  alpha1=0.3 -> alpha0=0.0299
  alpha1=0.4 -> alpha0=0.0263
  alpha1=0.5 -> alpha0=0.0233
  alpha1=0.6 -> alpha0=0.0207

[5] 原书 13.3：n2、c 与条件效能
  n1=100, Z1=2.0, theta=0.4, zF=1.96, zbeta=0.8416
  n2 = 196.22  c = 2.7572  CP(theta=0.4) = 0.8 （应 = 0.80）

[6] 适应性成组序贯：T_k=(1/sqrt(k)) sum Z_j 的矩
  E[T_1]= -0.001  SD[T_1]= 1.002  E[T_5]= 0.001  SD[T_5]= 1.002 
  Corr(T_2,T_5)= 0.634 （理论 sqrt(2/5)= 0.632 ）

[7] 自行设计试验：一条教学路径（n_k=100, theta_hat=0.4, alpha=0.025 单边, power=0.8）
  k=1: N_k*=196.22 w_k=0.7139 sum w^2=0.5096
  k=2: N_k*=64.13 w_k=0.8744 sum w^2=1.2743
  -> sum w^2 达到 1，第 2 组为最后一组，重设 w_2=0.7003
  最终权重 w=0.7139, 0.7003；T_K=2.5482；z_0.975=1.96

完成。
real 0.85
user 0.81
sys 0.02
```

- 未执行：无。本脚本退出码 0；上方 `real` 行为实际耗时。

## 复习清单

- [ ] 我能说出适应性与固定序贯的根本差别。
- [ ] 我能列出「可以改」与「不能改」的设计元素。
- [ ] 我能推导 $-2\ln U\sim\chi^2_2$ 与 $X\sim\chi^2_{2K}$。
- [ ] 我能写出 $\chi^2_{2K}$ 上尾的 Erlang 闭式。
- [ ] 我能手算 $p_1=0.04,p_2=0.03$ 的组合结论。
- [ ] 我能写出 $p_k\mid\mathcal F_{k-1},d_k$ 的条件分布。
- [ ] 我能论证「任意可预测改设计」仍保 $\alpha$。
- [ ] 我知道三件必要前提（不重叠 / 可预测 / $C$ 冻结）。
- [ ] 我知道加权 Fisher 的固定临界值为什么不自动成立。
- [ ] 我能推导条件效能 $\mathrm{CP}(m,\theta)$。
- [ ] 我能用 CP 解出所需信息膨胀倍数。
- [ ] 我能区分条件效能与预测概率、说出 $\theta$ 口径为何要预先声明。
- [ ] 我知道朴素合并 z 检验在加样下会漂 $\alpha$。
- [ ] 我能区分盲态与非盲态样本量重估。
- [ ] 我能说清自行设计试验的「权重可预测」条件。
- [ ] 我知道条件误差递归 $\alpha_k$ 守恒的作用。
- [ ] 我能复现 `code/chapter-13.R` 的 Fisher / CP / $\alpha$ 数值。
- [ ] 我能把 `pagemark p.N` 换算成印刷页（减 14）。
- [ ] 我知道本章哪些内容是「教学补充」而非原书正文。
- [ ] 我能用一张表把全书 13 章串成一条线。
- [ ] 我能写出两阶段设计的 $\alpha_0,\alpha_1$ 决策区与方程 (13.2)。
- [ ] 我能查表 13.1 判断 $p_1$ 该停有效、继续还是停无效。
- [ ] 我能证明乘积准则 $p_1p_2\le c_\alpha$ 与 Fisher 统计量等价。
- [ ] 我知道 $c_{0.05}=0.0087$ 是乘积阈值、不是单次 $p$ 阈值。
- [ ] 我能写出条件错误率函数 $F(z)$ 与阈值 $c(n_2,Z_1)$。
- [ ] 我能用 $\theta$ 与 $\hat\theta$ 两种口径写 $n_2$ 公式。
- [ ] 我能写出 $Z_k$、$T_k$ 及等样本量下的 (13.2)。
- [ ] 我知道「$n_k$ 可依赖过去」为什么不破坏 $T_k$ 的零分布。
- [ ] 我能写出自行设计试验的 $S_k$ 与 $T_K=\sum w_kS_k$。
- [ ] 我能写出 $N_k^*$ 与 $w_k$ 的递归公式。
- [ ] 我知道 $\sum w_j^2\ge1$ 时如何重设最后一组权重。
- [ ] 我知道自行设计的总组数 $K$ 有界、不是无限入组。
- [ ] 我能比较适应性成组序贯与自行设计的适用场景。

## 延伸阅读

- Bauer, P. & Köhne, K. (1994). Evaluation of experiments with adaptive interim analyses. *Biometrics*, 50(4), 1029–1041. —— Fisher 组合两阶段设计的原始文献。
- Proschan, M. A. & Hunsberger, S. A. (1995). Designed extension of studies based on conditional power. *Biometrics*, 51(4), 1315–1324. —— 条件效能与样本量重估。
- Fisher, L. D. (1998). Self-designing clinical trials. *Statistics in Medicine*, 17(14), 1551–1562. —— 自行设计试验的原始文献。
- Shen, Y. & Fisher, L. (1999). Statistical inference for self-designing clinical trials with a one-sided hypothesis. *Biometrics*, 55(1), 190–197. —— 权重递归与单边检验的理论。
- Yin, G. & Shen, Y. (2005). Adaptive design and estimation in randomized clinical trials with correlated observations. *Biometrics*, 61(2), 362–369. —— 相关观测下的适应性设计。
- Cui, L., Hung, H. M. J. & Wang, S. J. (1999). Modification of sample size in group sequential clinical trials. *Biometrics*, 55(3), 853–857. —— CHW 组合检验与样本量重估。
- Lehmacher, W. & Wassmer, G. (1999). Adaptive sample size calculations in group sequential trials. *Biometrics*, 55(4), 1286–1290. —— 逆正态组合与适应性成组序贯。
- Müller, H.-H. & Schäfer, H. (2001). Adaptive group sequential designs for clinical trials: combining the advantages of adaptive and of classical group sequential approaches. *Biometrics*, 57(3), 886–891. —— 条件误差与适应性序贯的统一框架。
- Tsiatis, A. A. & Mehta, C. (2003). On the inefficiency of the adaptive design for monitoring clinical trials. *Biometrika*, 90(2), 367–378. —— 适应性设计与成组序贯的效率比较。
- Jennison, C. & Turnbull, B. W. (2000). *Group Sequential Methods with Applications to Clinical Trials*. Chapman & Hall/CRC. —— 第 12–13 章共同的序贯理论底座。
- Wassmer, G. (1998). A comparison of two methods for adaptive interim analyses in clinical trials. *Biometrics*, 54(2), 696–705. —— 早期适应性期中分析方法的比较。

> **下一讲**：全书完。回到[教程首页](index.html)。
