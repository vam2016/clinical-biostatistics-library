# 第 6 章　适应性随机化方法

> **一句话地图**：第 5 章 5.2.6 留下一个尾巴——随机分配概率若能随累积结果改变（让更多病人分到当前看来较好的疗法），既是伦理上的诱惑，也会给后续检验与偏倚控制带来麻烦。本章从简单/区组/分层/协变量自适应一路推到偏币、优者首选、最优分配、双重自适应、贝叶斯与疗效-毒性权衡，最后比较固定与适应性。属于第二部分设计与方法，先修：第 2 章后验、第 3 章 GLM、第 5 章试验语言。31 页，同一讲内分四个学习单元。

## 学习目标

读完这一讲，你应该能够：

1. 解释随机化的三个目的（控选择偏倚、平衡混杂、给检验奠基），并说出适应性随机化牺牲了什么；
2. 区分简单、区组、分层、协变量自适应四种固定/平衡随机化，各解决什么问题；
3. 写出偏币设计与 urn 模型的分配概率，说明它如何纠正组间不平衡；
4. 区分「优者首选」（play-the-winner）的非随机与随机版本，说明其分配概率如何随响应更新；
5. 推导 Neyman 最优分配 $n_1/n_2=\sigma_1/\sigma_2$ 及其在二分类/连续/生存终点的推广；
6. 写出贝叶斯适应性随机化的后验分配概率，说明固定参照与移动参照的差别；
7. 解释双重自适应偏币设计为何同时盯住「不平衡」与「目标分配比例」；
8. 说明疗效-毒性权衡（生存模型 + Probit 模型 + 疗效-毒性比 $p_{E,k}/p_{T,k}$）如何构造分配概率；
9. 说出适应性随机化对 I 类错误率、偏倚、检验功效的三个潜在影响及补救；
10. 判断一个具体试验该用固定还是适应性随机化，并说明代价；
11. 复现本讲的偏币 / 优者首选 / Neyman 分配模拟；
12. 区分 Neyman、伦理最优与 RPW 三种「最优」，并用 Yuan–Yin 公式说明两臂适应性收益通常仅约 1%–3%。

## 先修检查

| 概念 | 在哪补 | 一句话回顾 |
|---|---|---|
| 随机化与选择偏倚 | 第 5 讲 5.2.6 | 随机分配切断研究者主观分组 |
| 后验分布 / Beta-Binomial | 第 2 讲 2.2.2 | 数据把先验伪计数加成后验计数 |
| GLM / Probit | 第 3 讲 3.2、3.5 | 二分类毒性用联接函数建模 |
| 生存模型 | 第 4 讲 4.4 | Cox / 指数模型给疗效时间终点 |
| 假设检验与 $\alpha$ | 第 1 讲 1.6.3 | 多次「看数据」会膨胀错误率 |

> **先修补课（约 12 行）**：固定随机化里，每名病人分到试验组的概率 $\pi$ 是常数（常取 $1/2$），与已累积的结果无关。适应性随机化让 $\pi$ 成为**历史数据**的函数 $\pi(\mathcal D_{i-1})$。这一步带来一对张力：**伦理收益**（更多病人接受当前较好的疗法）与**统计代价**（分配不再独立同分布、组间样本量可能失衡、时间趋势会伪装成疗效、常规检验的标准误公式失效）。判断任何一种适应性设计，都问三件事：它用哪部分历史信息？分配概率是否有下界（不能让某组概率归零）？最终分析用什么方法保住 $\alpha$ 与功效？第 12、13 章会系统回答第三问，本章先把前两问和「为什么值得冒险」讲透。

---

## 单元一　经典随机化（6.1–6.5）

> **阅读层级**：主线必读。原书印刷页 110–140（PDF 124–154）。

### 6.1 简介与 6.2 简单随机化分组

**临床问题**：双臂试验，$n$ 名病人依次入组，怎么分？

**先看随机化的三个目的**（第 5 章 5.2.6 已见，这里作为本章的坐标）：

1. **控选择偏倚**：分配不由研究者主观决定，避免「把轻病人分给新药」。
2. **平衡混杂**：已知与未知的预后因素在期望上两组可比；分层/区组/协变量自适应是加强这一点的工具。
3. **给推断奠基**：分配机制已知，才能算置换分布、标准误与 $\alpha$。

本章的分界线是：**分配概率是否依赖已观测的疗效**。6.1–6.5 只看人数或基线协变量，不依赖疗效，所以常规检验的 $\alpha$ 结构不变；6.6 起分配依赖响应，统计性质才真正变复杂。

**简单随机化**：每名病人独立以 $\pi=1/2$ 分到试验组（掷均质硬币，第 5 章 5.2.6 已见）。优点是**分配不可预测**、实现最简单、给置换检验奠基。缺点是**偶然不平衡**：$n=20$ 时组人数差 $|N_1-N_2|$ 的标准差为 $\sqrt{n}=4.47$，出现 14:6 并不罕见；小样本下重要预后因子也可能碰巧集中在某一组。

> **教学补充推导**：令 $S_n=\sum_{i=1}^n(2I_i-1)$ 为组人数差，$\E S_n=0,\var(S_n)=n$。由 CLT（第 1 章 1.5），$S_n/\sqrt n\approx\mathrm{N}(0,1)$，故 $P(|S_n|>0.1n)$ 随 $n$ 增大而变小——但小 $n$ 时相对不平衡 $S_n/n$ 可达 $\pm0.2$ 以上。这是区组/偏币要修的靶子。

**边界**：若入组期长、病人基线随时间漂移（如后期招募更健康），简单随机化会把「时间趋势」混进组间比较——这是所有非平衡设计的共同隐患。

### 6.3 排列区块随机化分组（区组随机化）

把病人按时间分成大小 $2m$ 的区组，每区内强制 $m$ 人试验、$m$ 人对照，区内顺序随机排列。**解决的问题**：任何时刻组人数差不超过 $m$，避免长期失衡。**代价**：若区组大小固定且盲法被破，最后几名分配可预测（选择偏倚回潮）。补救：随机改变区组大小、对研究者隐藏区组长度。

### 6.4 分层随机化分组

先按关键预后因子分层（如中心、疾病分期、生物标志物），每层内做区组随机化。**解决的问题**：保证这些**已知**重要因子在两组均衡。**代价**：层数随因子数指数增长，稀疏层出现大量不完整区组；且只能平衡「列进来的」因子，未知混杂仍靠随机化本身。

### 6.5 基于协变量的适应性随机化分组

用已入组病人的协变量分布，动态计算新病人分到哪组能**最小化组间协变量不平衡**。典型如最小化法（minimization）：定义不平衡度量 $B=\sum_j w_j|n_{1j}-n_{0j}|$，把新病人分到使 $B$ 更小的组（带一点随机成分）。**边界**：度量里的权重 $w_j$、连续协变量如何离散化都要预先定；若不带随机成分，分配可预测，选择偏倚风险上升。这是从「固定」走向「自适应」的过渡形态。

对每个因子 $i$，双臂取 $g_i=|n_{i1}-n_{i2}|$，其中 $n_{ik}$ 是**新病人所属的第 $i$ 个因子类别**在组 $k$ 的人数；多臂取 $g_i=\max_{j,k}|n_{ij}-n_{ik}|$；整体不平衡为 $G=\sum_i w_i g_i$（式 6.1）。新病人到来时分别算「分到 A 后的 $G$」与「分到 B 后的 $G$」，$G$ 更小的组获得 $p_{(1)}$，另一组 $p_{(2)}=1-p_{(1)}$；若两者相同则 $1:1$。多臂按 $G$ 从小到大排 $p_{(1)}>p_{(2)}>\cdots>p_{(K)}$。

**原书表 6.1 的完整算例**（印刷页 116–117）：前 40 名病人在性别、种族、癌症分期上的分布如下。

| 因子 | 分类 | 治疗组 A | 治疗组 B | 绝对差 $g_i$ |
|---|---|---:|---:|---:|
| 性别 | 男性 | 10 | 8 | 2 |
|  | 女性 | 9 | 13 | 4 |
| 种族 | 白人 | 11 | 12 | 1 |
|  | 黑人 | 8 | 9 | 1 |
| 癌症分期 | I 期 | 7 | 6 | 1 |
|  | II 期 | 9 | 12 | 3 |
|  | III 期 | 3 | 3 | 0 |

第 41 名病人为**男性、黑人、II 期**。按「新病人所属类别」取三个因子的差值：

- 若分到 A：男性 $11$ vs $8$（差 3）、黑人 $9$ vs $9$（差 0）、II 期 $10$ vs $12$（差 2），故 $G_A=3+0+2=5$；
- 若分到 B：男性 $10$ vs $9$（差 1）、黑人 $8$ vs $10$（差 2）、II 期 $9$ vs $13$（差 4），故 $G_B=1+2+4=7$。

$G_A<G_B$，所以分到 A 的概率取 $p_{(1)}=0.75$，分到 B 的概率 $p_{(2)}=0.25$。**教学补充核对**：分配前的相关差值为 $2+1+3=6$，分到 A 后降到 5，分到 B 后升到 7——这正是「让新病人去补最缺的那一格」。

**三个实现要点**：

1. **权重**：若癌症分期比性别/种族更重要，取 $w_{\text{分期}}>w_{\text{性别}}$；权重必须在揭盲前定好。
2. **随机成分**：若两组 $G$ 相同，用 $1:1$；若差很大，仍保留 $p_{(2)}>0$（如 0.25），避免分配完全可预测。
3. **推断**：原书提醒，对协变量自适应试验直接用独立样本 $t$ 检验往往**偏保守**；Shao、Yu 和 Zhong (2010) 建议联合协变量与结局建模，并用 Bootstrap 双样本 $t$ 检验（印刷页 117）。

> **教学补充**：四种方法的分工——简单给不可预测性，区组给「人数平衡」，分层给「已知因子平衡」，协变量自适应给「按累积分布动态平衡」。它们都**不看疗效结果**，所以不改变检验的错误率结构；从 6.6 起，分配概率开始依赖**响应结果**，统计性质才真正变复杂。

## 单元二　偏币、优者首选与最优分配（6.6–6.9）

> **阅读层级**：主线必读（6.6、6.7、6.9）；推导选读（Neyman 分配推导）。

### 6.6 偏币设计（biased coin）

**动机**：既想纠正不平衡，又不想让分配完全可预测。设当前组人数差 $D_i=N_1(i)-N_0(i)$，取

$$
P(I_{i+1}=1)=\begin{cases}p>\tfrac12,&D_i<0\ (\text{试验组人少，补试验组}),\\ \tfrac12,&D_i=0,\\ 1-p,&D_i>0.\end{cases}
$$

**Efron 偏币**常用 $p=2/3$。$D_i$ 是一个在 0 附近游走的 Markov 链，$p$ 越大纠正越强、可预测性也越高；$p=1$ 退化为确定性区组、$p=1/2$ 退化为简单随机化。

> **教学补充**：偏币是「带回复力的随机游走」，与 6.3 的区别是它不强制区内人数相等，而是 probabilistically 把差值拉回 0，保留更多不可预测性。**边界**：它只用人数、不用疗效，仍不改变 $\alpha$；但若入组有时间趋势，强行拉平人数会让两组的可比性依赖于「趋势是否对称」。

**绝对差还是相对差？** 原书（印刷页 117–118）指出，$n_1=100,n_2=95$ 与 $n_1=10,n_2=5$ 的绝对差都是 5，但不均衡程度完全不同。Wei (1978) 用相对差 $\Delta/n$（$\Delta=n_1-n_2$，$n=n_1+n_2$）定义分配概率：

$$
p=g\!\left(\frac{\Delta}{n}\right)=\frac12\left(1-\frac{\Delta}{n}\right),
$$

即组 1 人越多，下一人分到组 1 的概率越低；$\Delta/n=0$ 时 $p=1/2$。但相对差也有盲点：$3:2$ 与 $12:8$ 的相对差都是 $1/5$，前者已接近均衡、后者仍明显失衡。Antognini 和 Giovagnoli (2004) 提出**可调整的适应性偏币**：

$$
g_\gamma(\Delta)=
\begin{cases}
\dfrac{|\Delta|^\gamma}{|\Delta|^\gamma+1}, & \Delta\le-1,\\[6pt]
\dfrac12, & \Delta=0,\\[6pt]
\dfrac{1}{|\Delta|^\gamma+1}, & \Delta\ge1,
\end{cases}
$$

$\gamma\ge0$ 控制「拉回均衡」的力度：$\gamma$ 越大，$\Delta$ 偏离 0 时回复力越强；$\gamma=0$ 时退化为 $1/2$（简单随机）。**教学补充小例子**：$\Delta=3,\gamma=1$ 时，组 1 分配概率 $=1/(3+1)=0.25$；$\Delta=3,\gamma=2$ 时 $=1/(9+1)=0.10$，回复力更强。$\gamma$ 必须预先设定，不能看完数据再调。

### 6.7 优者首选原则（play-the-winner）

**动机**（伦理）：若某疗法当前看起来更好，让下一个病人更可能分到它。原书把这一想法分成「非随机化」与「随机化」两档（印刷页 118–119）。

#### 6.7.1 非随机化版本（Zelen 规则）

第一名病人以 $1/2$ 概率随机分到 A 或 B。此后：

- 若当前病人被分到 A 且**有效**，下一人继续用 A；若 A **无效**，下一人改用 B。
- 若当前病人被分到 B 且**有效**，下一人继续用 B；若 B **无效**，下一人改用 A。

也就是说，新病人的分组完全由「上一位病人的分组 + 结果」决定，直到出现一次无效才换边。**教学构造小例子**（非原书表 6.2）：若前五位的结果依次为 A:S、A:S、A:F、B:S、B:F，则六位病人的分配为 A、A、A、B、B、A —— 前三人连用 A，第三人的失败把第四人推向 B，第五人的失败又把第六人推回 A。

**优点**：在「优效组持续成功」的场景下，接受优效疗法的比例可以非常高，伦理收益最大。
**代价**（作者观点，6.7.1）：分配**完全可预测**，研究者一旦知道上一位的结果就能预判下一位的分组，选择偏倚（把轻病人留给当前组）无法用盲法完全排除；而且分配不具随机性，常规的随机化检验失去基础。因此 Zelen 规则在确证性试验中基本不用，只作为理解 RPW 的起点。

#### 6.7.2 随机化版本（RPW，Wei–Durham 瓦罐模型）

为了恢复随机性，Wei 和 Durham (1978) 用瓦罐（urn）把「成功 → 更可能再分到该组」变成概率规则。设罐中初始有 $n$ 个 A 球、$n$ 个 B 球，每来一位病人：

1. 从罐中**有放回**抽 1 球；抽到 A 则分到疗法 A，抽到 B 则分到疗法 B。
2. 等该病人的疗效结果观测到后更新罐子：
   - 若分到 A 且**有效**：放入 $\alpha$ 个 A 球、$\beta$ 个 B 球（$\alpha\ge\beta\ge0$）；
   - 若分到 A 且**无效**：放入 $\alpha$ 个 B 球、$\beta$ 个 A 球；
   - 若分到 B，按对称规则更新（B 有效加 $\alpha$ 个 B、$\beta$ 个 A；B 无效加 $\alpha$ 个 A、$\beta$ 个 B）。

于是「A 有效」后，下一人抽到 A 的概率为

$$
\Pr(\text{下一球为 A}\mid A\text{ 有效})=\frac{n+\alpha}{2n+\alpha+\beta}\ge\frac12,
$$

而「A 无效」后为

$$
\Pr(\text{下一球为 A}\mid A\text{ 无效})=\frac{n+\beta}{2n+\alpha+\beta}\le\frac12.
$$

**三个特例**（原书 6.7.2，印刷页 119）：

- $\alpha=\beta$：分子分母相同，概率恒为 $1/2$，退化为简单随机化；
- $\alpha=1,\beta=0$ 且每次决策前把罐子清空（$n=0$）：成功就加 1 个同色球、失败就加 1 个异色球，下一人几乎确定地跟随「上一次成功的那一边」，这就是非随机化的 Zelen 规则；
- $\alpha>\beta>0$：既保留随机性，又把概率往当前表现好的一边推。

**延迟响应**：新病人入组时，上一位病人的结果可能还没出现。原书建议**立即从当前罐中抽球**决定分组；等结果出来后，再按上述规则补球。罐子因此始终反映「截至当前已观测到的全部响应」，未观测的结果暂不影响分配。

> **教学补充推导（原书未展开）**：在 $\beta=0$ 的经典强化规则下，可以推出长期分配比。设长期有比例 $\pi$ 的病人分到 A。每位病人最终只给「成功的那一边」加 $\alpha$ 个球：A 病人成功（概率 $p_A$）给 A 加球，A 病人失败（概率 $1-p_A$）给 B 加球；B 病人成功（$p_B$）给 B 加球，B 病人失败（$1-p_B$）给 A 加球。稳态时，加到 A 的球的比例应等于 $\pi$：
> $$
> \pi=\frac{\pi p_A+(1-\pi)(1-p_B)}{\pi p_A+(1-\pi)(1-p_B)+\pi(1-p_A)+(1-\pi)p_B}.
> $$
> 分母恒为 1，故 $\pi=\pi p_A+(1-\pi)(1-p_B)$，整理得
> $$
> \frac{\pi}{1-\pi}=\frac{1-p_B}{1-p_A}.
> $$
> 这正是原书所说的极限分配比：**失败概率越低的组，最终分到的人越多**。若 $p_A=0.6,p_B=0.3$，则 $n_A/n_B\to0.7/0.4=1.75$，A 组约占 $63.6\%$。$\alpha>\beta$ 时极限会同时依赖 $\alpha,\beta$，但方向不变。

**代价**：组间样本量 $n_A/n_B$ 是随机的，可能很偏；分配概率依赖**响应**，常规两样本检验的标准误不再自动成立，需用置换检验、按设计加权或模拟校准（第 12、13 章）。RPW 的伦理收益是用**统计效率与可解释性**换来的。

### 6.8 劣者淘汰原则（drop-the-loser）

与优者首选对偶：不是「奖励成功」，而是「淘汰失败」。原书的瓦罐规则（印刷页 120）如下。

罐中有 $n_A$ 个 A 球、$n_B$ 个 B 球、$n_O$ 个 O 球。O 球是「缓冲球」，用来防止 A、B 球被耗尽。每来一位病人：

1. 随机抽 1 球。
2. 抽到 A：该病人用疗法 A。若**有效**，把 A 球放回（罐子组成不变）；若**无效**，**不放回**（劣者淘汰，A 球少一个）。
3. 抽到 B：对称处理。
4. 抽到 O：暂不分组，把 O 球放回，同时放入 1 个 A 球和 1 个 B 球，再重新抽，直到抽到 A 或 B 为止。

**直觉**：某组失败越多，它的球越少，下一人抽到它的概率越低；O 球则保证两组都不会被彻底耗尽，并在「两边都差」时把两组各补一个，维持继续比较的可能。

**与原书结论**：劣者淘汰与优者首选的长期分配比都趋向

$$
\frac{n_A}{n_B}\to\frac{1-p_B}{1-p_A},
$$

但劣者淘汰的分配比例在试验进程中**波动更小**，因此统计效能更高（Ivanova, 2003; Zhang 等, 2007）。直观上，RPW 是「成功就大幅奖励」，容易把罐子推向一边；drop-the-loser 是「失败才缓慢扣球」，比例更平滑。

**边界**：O 球数量必须预先设定；若设得太少，某一组可能过早归零，后期疗效反转时无法挽回；若设得太多，抽到 O 的频率高，分组被拖延、试验变慢。延迟响应时同样需要「先抽球、后补球」，否则会低估当前组的失败率。

### 6.9 最优适应性随机化分配（Neyman 分配）

**问题**：给定两组响应方差 $\sigma_1^2,\sigma_2^2$，怎样分配 $n=n_1+n_2$ 才能让 $\bar Y_1-\bar Y_2$ 的方差最小？答案依赖**目标函数**：精度、伦理、功效会给出不同的「最优」。原书 6.9 按数据类型分三类讨论（印刷页 120–126）。

记 $r=n_1/n_2$，则 $n_1=nr/(1+r)$、$n_2=n/(1+r)$。所有推导的共同起点是

$$
\var(\hat\mu_1-\hat\mu_2)=\frac{\sigma_1^2}{n_1}+\frac{\sigma_2^2}{n_2}
=\frac{\sigma_1^2}{n}\left(1+\frac1r\right)+\frac{\sigma_2^2}{n}(1+r).
$$

> **教学补充推导（原书未展开）**：在 $n_1+n_2=n$ 固定时，用拉格朗日乘子最小化上式：$-\sigma_1^2/n_1^2+\lambda=0$、$-\sigma_2^2/n_2^2+\lambda=0$，故 $n_1/n_2=\sigma_1/\sigma_2$。即**方差大的组多分人**。这就是 Neyman 分配。

#### 6.9.1 两分类型数据

设两组反应率为 $p_1,p_2$，$\sigma_k^2=p_k(1-p_k)$。

**（a）Neyman 分配（精度最优）**：

$$
r_{\mathrm{Neyman}}=\frac{\sqrt{p_1(1-p_1)}}{\sqrt{p_2(1-p_2)}}.
$$

它在总样本量固定时使 $\widehat p_1-\widehat p_2$ 的方差最小，等价于在方差固定时使总样本量最小。

**反例（原书，印刷页 121）**：$p_1=0.5,p_2=0.6$ 时，
$$
r_{\mathrm{Neyman}}=\frac{\sqrt{0.5\times0.5}}{\sqrt{0.6\times0.4}}=\frac{0.5}{0.4899}=1.0206.
$$
疗法 1 明明更差，却因为 $p_1+p_2>1$、$p(1-p)$ 在 $p>0.5$ 后下降，被分到略多的人。**原因**：Neyman 只看方差，不看「谁更好」；当 $p_1+p_2>1$ 时，优效组的方差反而更小，于是「精度」要求少分给它。**补救**：一旦发现目标比例把更多人分给较差组，立即改用 $1:1$（原书建议），或设分配比例上下界。

**（b）伦理最优（最小化无疗效人数）**：Rosenberger 等 (2001) 在固定检验方差 $V$ 的前提下，最小化

$$
n_1(1-p_1)+n_2(1-p_2)
=\frac{nr}{1+r}(1-p_1)+\frac{n}{1+r}(1-p_2),
$$

其中 $n$ 由 $V$ 反解。对 $r$ 求导得

$$
r_{\mathrm{opt}}=\frac{\sqrt{p_1}}{\sqrt{p_2}}.
$$

**数值感受**（教学补充）：$p_1=0.6,p_2=0.4$ 时 $r_{\mathrm{opt}}=\sqrt{1.5}=1.2247$，分配到组 1 的概率为 $r/(1+r)=0.5505$；$p_1=0.7,p_2=0.2$ 时 $r_{\mathrm{opt}}=\sqrt{3.5}=1.8708$，概率为 $0.6516$。即使疗效差三倍，伦理最优也只把约 $65\%$ 的病人分给优效组——**不是**「几乎全分给优效组」。这一点常被误解。

#### 6.9.2 连续型数据

设 $Y_k\sim\mathrm N(\mu_k,\sigma_k^2)$。

- **Neyman（精度最优）**：$r_{\mathrm{Neyman}}=\sigma_1/\sigma_2$。
- **结局越小越好**（如降血压）：在固定方差下最小化总期望 $n_1\mu_1+n_2\mu_2$，得
  $$
  r_{\mathrm{opt}}=\frac{\sigma_1\sqrt{\mu_2}}{\sigma_2\sqrt{\mu_1}}.
  $$
  **反例（原书，印刷页 123）**：$\mu_1=0.1,\mu_2=0.2,\sigma_1=1,\sigma_2=2$ 时，
  $$
  r_{\mathrm{opt}}=\frac{1\times\sqrt{0.2}}{2\times\sqrt{0.1}}=0.7071,
  $$
  即按 $0.707:1$ 分给疗法 1 与疗法 2。疗法 1 的均值更低（更好），却分到更少的人。原书建议此时立即改用 $1:1$，保证优效组至少分到一半。
- **结局越大越好**（如增强肺活量）：在固定方差下最小化 $\frac{n_1}{\mu_1}+\frac{n_2}{\mu_2}$，得
  $$
  r_{\mathrm{opt}}=\frac{\sigma_1\sqrt{\mu_1}}{\sigma_2\sqrt{\mu_2}}.
  $$
- **Probit 阈值准则**（Biswas–Mandal, 2004）：设 $c$ 为「反应大于 $c$ 即欠佳」的阈值，最小化 $n_1\Phi\!\left(\frac{\mu_1-c}{\sigma_1}\right)+n_2\Phi\!\left(\frac{\mu_2-c}{\sigma_2}\right)$，得
  $$
  r_{\mathrm{opt}}=\frac{\sigma_1\sqrt{\Phi[(\mu_2-c)/\sigma_2]}}{\sigma_2\sqrt{\Phi[(\mu_1-c)/\sigma_1]}}.
  $$
  它把「多少人会越过临床阈值」而不是「均值差多少」作为优化对象。

#### 6.9.3 生存时间型数据

设第 $k$ 组生存时间服从指数分布，风险率 $\lambda_k$，删失指示 $\Delta_i$，$\delta_k=\E(\Delta_{ki})$ 为事件观测概率。指数模型下 $\widehat\lambda_k=D_k/T_k^{+}$，且

$$
\var(\widehat\lambda_1-\widehat\lambda_2)
=\frac{\lambda_1^2}{n_1\delta_1}+\frac{\lambda_2^2}{n_2\delta_2}.
$$

- **按风险率的 Neyman 分配**：
  $$
  r_{\mathrm{Neyman}}=\frac{\lambda_1\sqrt{\delta_2}}{\lambda_2\sqrt{\delta_1}}.
  $$
- **最小化总风险率** $n_1\lambda_1+n_2\lambda_2$（固定方差）：
  $$
  r_{\mathrm{opt}}=\frac{\sqrt{\lambda_1\delta_2}}{\sqrt{\lambda_2\delta_1}}. \tag{6.7}
  $$
- **按期望生存时间 $\theta_k=1/\lambda_k$ 的 Neyman 分配**：
  $$
  r_{\mathrm{Neyman}}=\frac{\theta_1\sqrt{\delta_2}}{\theta_2\sqrt{\delta_1}}.
  $$
- **最小化总风险率、但用 $\theta$ 表达**（Zhang–Rosenberger, 2007）：
  $$
  r_{\mathrm{opt}}=\frac{\sqrt{\theta_1^3\delta_2}}{\sqrt{\theta_2^3\delta_1}}. \tag{6.9}
  $$
- **最小化到时间 $c$ 的死亡总数**：
  $$
  r_{\mathrm{opt}}=\frac{\lambda_1\sqrt{\delta_2[1-e^{-\lambda_2 c}]}}{\lambda_2\sqrt{\delta_1[1-e^{-\lambda_1 c}]}}. \tag{6.10}
  $$
- **正向事件**（越早发生越好，如完全缓解）：最小化到 $c$ 仍未发生事件的人数 $n_1S_1(c)+n_2S_2(c)$，得
  $$
  r_{\mathrm{opt}}=\frac{\lambda_1\sqrt{\delta_2e^{-\lambda_1 c}}}{\lambda_2\sqrt{\delta_1e^{-\lambda_2 c}}}.
  $$

**同一个模型、不同参数化会给出相反方向的分配**（原书，印刷页 125）：式 (6.7) 基于风险率 $\lambda$，会把更多人分给**表现较差**（风险率高）的组；式 (6.9) 基于期望生存时间 $\theta=1/\lambda$，会把更多人分给**表现较好**（生存时间长）的组。原书明确认为后者更合理。这不是数学矛盾，而是「固定方差 + 最小化总事件数」这一目标在参数变换下并非不变——设计时必须先写清目标函数，再谈「最优」。

#### 6.9.4 三个「最优」不可混

| 目标 | 最优分配 | 直觉 |
|---|---|---|
| 估计精度 / 检验功效（固定 $n$） | Neyman $n_k\propto\sigma_k$ | 方差大的组多分人 |
| 伦理：最少无疗效人数（固定方差） | $r_{\mathrm{opt}}=\sqrt{p_1/p_2}$ | 优效组多分，但幅度有限 |
| 伦理：RPW 极限 | $n_1/n_2\to(1-p_2)/(1-p_1)$ | 失败概率低的组多分 |

三者不同，甚至冲突。**常见误用**：把「Neyman 分配」当成「伦理最优」，或把「1:1 功效最高」当成普适结论。正确的说法是：**方差相等时 $1:1$ 使固定 $n$ 的检验功效最大；方差不等时 Neyman 才是固定 $n$ 的功效最优**。但 Neyman 可能把更多人分给较差组（6.9.1 反例），所以实际设计常在精度、伦理、可执行性之间取折中，并设上下界。

**边界**：$\sigma_k$、$p_k$、$\lambda_k$ 都未知，只能边估边分，于是进入「估计 + 分配」的双重自适应（6.10）；早期估计噪声大，须设 burn-in 与分配比例上下界，否则前几例就能把比例甩到极端。

## 单元三　双重自适应、贝叶斯与疗效-毒性（6.10–6.12）

> **阅读层级**：主线必读（6.10、6.11 结论）；推导选读（6.12 的生存/Probit 模型）。

### 6.10 双重适应性的偏币设计

同时盯两个目标：① 组间不平衡不能太大（偏币的回复力）；② 分配比例要逼近一个由数据决定的**目标比例** $\rho$（如 Neyman 比例、或「最少无疗效人数」的伦理比例）。Eisele (1994) 的双重自适应偏币把分配函数写成当前比例 $x=n_1/(n_1+n_2)$ 与目标 $\rho$ 的函数：

$$
g(x,\rho)=
\begin{cases}
\dfrac{\rho(\rho/x)^\gamma}{\rho(\rho/x)^\gamma+(1-\rho)\left(\dfrac{1-\rho}{1-x}\right)^\gamma}, & 0<x<1,\\[10pt]
1-x, & x=0\text{ 或 }1,
\end{cases}
$$

其中 $\gamma>0$ 控制随机性。**读法**：$x<\rho$ 时，$(\rho/x)^\gamma>1$，分子被放大，$g$ 把下一人往组 1 拉；$x>\rho$ 时，组 2 的项被放大，$g$ 把比例拉回。$x=\rho$ 时 $g=\rho$，不再纠偏。

**教学补充小例子**：$\rho=0.7,\gamma=1$。
- $x=0.5$ 时，
  $$
  g=\frac{0.7\times(0.7/0.5)}{0.7\times(0.7/0.5)+0.3\times(0.3/0.5)}
  =\frac{0.98}{0.98+0.18}=0.845;
  $$
- $x=0.3$ 时，
  $$
  g=\frac{0.7\times(0.7/0.3)}{0.7\times(0.7/0.3)+0.3\times(0.3/0.7)}
  =\frac{1.633}{1.633+0.129}=0.927;
  $$
- $x=0.7$ 时 $g=0.7$；$x=0.9$ 时 $g$ 降到约 $0.34$，把比例往回拉。

**「双重」在哪**：目标 $\rho$ 本身由累积数据估计（如 $\widehat\rho=\sqrt{\widehat p_1}/(\sqrt{\widehat p_1}+\sqrt{\widehat p_2})$），所以分配同时追随「当前不平衡」与「移动的目标」。**边界**：$\widehat\rho$ 的估计误差会传导到分配；早期 $n$ 小，$\widehat p_k$ 噪声大，可能把 $\rho$ 估到 0 或 1，必须设 burn-in（前若干例 $1:1$）、上下界与 $\gamma$ 的保守取值。$\gamma\to0$ 时 $g\to\rho$，完全按目标分、无随机性；$\gamma$ 大时更激进地纠偏，但可预测性也更高。

### 6.11 贝叶斯适应性随机化分配

频率学派与贝叶斯学派都可以用 $\widehat p_k/(\widehat p_1+\widehat p_2)$ 作为分配概率，区别在于 $\widehat p_k$ 是 MLE 还是后验均值。原书指出（印刷页 127）：只用点估计会丢掉**不确定性**——试验早期 $p_1,p_2$ 的后验分布很扁、重叠很多，即使 $\widehat p_1=0.6,\widehat p_2=0.5$，也不该急于把病人大量分给组 1；后期数据多了，同样的点估计才代表「差异已经可信」。贝叶斯框架把这一点直接写进分配概率。

#### 6.11.0 从后验概率到分配概率

定义疗法 1 优于疗法 2 的后验概率

$$
\lambda=\Pr(p_1>p_2\mid D). \tag{6.12}
$$

再把 $\lambda$ 经指数变换成分配概率：

$$
\pi(\lambda,\gamma)=\frac{\lambda^\gamma}{\lambda^\gamma+(1-\lambda)^\gamma}. \tag{6.13}
$$

性质（原书，印刷页 128）：

- $\gamma=0$：$\pi=1/2$，回到均等随机；
- $\gamma=1$：$\pi=\lambda$；
- $\lambda=1/2$：无论 $\gamma$ 多大，$\pi=1/2$；
- $\lambda>1/2$ 且 $\gamma>1$：$\pi>\lambda$，比后验概率更激进；
- $\gamma\to\infty$：$\pi\to1$（当前较优组几乎全分）。

**让 $\gamma$ 随样本量增长**（Thall–Wathen, 2007）：

$$
\gamma_n=\frac{n}{2N},
$$

$N$ 为计划总样本量。试验开始时 $n$ 小，$\gamma_n\approx0$，$\pi\approx1/2$，自动实现「早期均等」；$n$ 增大后 $\gamma_n$ 上升，后验差异逐渐主导分配；试验结束时 $\gamma_n=0.5$。这比手工设 burn-in 更平滑，但仍建议设分配概率上下界。

**Thompson 抽样**（Thompson, 1933）：从两组后验各抽一个样本 $\tilde p_1,\tilde p_2$，若 $\tilde p_1>\tilde p_2$ 就把下一人分给组 1，否则分给组 2。若两个后验独立，则
$$
\Pr(\tilde p_1>\tilde p_2\mid D)=\Pr(p_1>p_2\mid D)=\lambda,
$$
所以 Thompson 抽样在**期望**上等价于 $\gamma=1$ 的贝叶斯分配，只是用一次随机抽样代替解析概率，天然保留随机性。

> **教学补充**：这是第 2 章 Beta-Binomial 后验的直接应用。二分类响应下取 Beta 先验，后验仍是 Beta；每来一位病人，把该组后验的 $\alpha$ 或 $\beta$ 加 1，再算 $\lambda$。第 7 章 BOIN/CRM、第 10 章贝叶斯二期都用同一套后验更新，只是决策对象从「分配」换成「剂量/停止」。

#### 6.11.1 固定参照的适应性随机化

多臂试验中，令 $p_k$ 为疗法 $k$ 的反应率，$k=1,\dots,K$。选一个固定参照 $p_0$（$0<p_0<1$），定义

$$
\lambda_k=\Pr(p_k>p_0\mid D),
$$

再归一化：

$$
\pi_k(\gamma)=\frac{\lambda_k^\gamma}{\sum_{j=1}^K\lambda_j^\gamma}. \tag{6.14}
$$

**参照可以选某一组**：若令组 1 为参照，则 $\lambda_1=0.5$，其余 $\lambda_k=\Pr(p_k>p_1\mid D)$（式 6.15）。**缺陷**（原书，印刷页 129–130）：

- 若 $p_1$ 远低于其他组，则 $\lambda_2,\dots,\lambda_K$ 都接近 1，组 2 与组 3 之间**无法区分**；而 $\lambda_1=0.5$ 又保证差组至少有 $1/(K+1)$ 的分配概率。三臂极端例：$\lambda_1=0.5,\lambda_2=\lambda_3=1$，则 $\pi_1=0.5/(0.5+1+1)=0.2$；两臂极端例（$p_1=0,p_2=1$）则 $\pi_1=1/3$。
- 若把「当前最优组」$p_{\max}$ 作参照，其他组都可能 $\Pr(p_k>p_{\max}\mid D)\approx0$，同样难以在它们之间排序。

**一句话**：固定参照对「参照组选谁」非常敏感，参照一旦落在极端位置，分配概率就失去分辨力。

#### 6.11.2 移动参照的适应性随机化

移动参照不固定某一组，而是每一步在「尚未分配概率的组」中动态选参照。设 $\mathcal S$ 为比较子集（尚未分配概率的组），$\mathcal S^c$ 为已分配的组。算法（原书，印刷页 130–131）：

1. 初始 $\mathcal S=\{1,\dots,K\}$，$\mathcal S^c=\varnothing$。
2. 计算 $\mathcal S$ 内各组平均反应率的后验分布
   $$
   \bar p=\frac{\sum_{k\in\mathcal S}p_k}{|\mathcal S|}.
   $$
3. 对每个 $k\in\mathcal S$ 计算 $\lambda_k=\Pr(p_k>\bar p\mid D)$，找出 $\lambda_k$ 最小的组 $\ell$。
4. 给组 $\ell$ 分配
   $$
   \pi_\ell=\frac{\lambda_\ell}{\sum_{k\in\mathcal S}\lambda_k}
   \left(1-\sum_{j\in\mathcal S^c}\pi_j\right),
   $$
   然后把 $\ell$ 从 $\mathcal S$ 移到 $\mathcal S^c$。
5. 重复 2–4，直到所有组都分到概率。

**为什么这样能放大差异**：先把「最不像优于平均」的组挑出来，给它一个较小的概率并移出比较集；余下的组在更正面的参照下继续比较，差异被逐步放大。原书图 6.4 的三臂例子中，组 1 先得到 $\pi_1=0.04$ 并被移出，剩下两组再分余下的 $0.96$。

**原书表 6.3 的模拟证据**（印刷页 132）：三臂、$n=100$、每组无信息 Beta 先验、1000 次模拟，表中为平均每组人数。固定参照以组 1 为参照。

| 实例 | $p_1$ | $p_2$ | $p_3$ | 固定 AR 组 1 | 组 2 | 组 3 | 移动 AR 组 1 | 组 2 | 组 3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.1 | 0.2 | 0.3 | 27.7 | 31.8 | 40.6 | 12.5 | 29.0 | 58.5 |
| 2 | 0.2 | 0.1 | 0.3 | 40.5 | 17.2 | 42.4 | 27.3 | 13.0 | 59.7 |
| 3 | 0.3 | 0.1 | 0.2 | 61.1 | 13.7 | 25.2 | 58.4 | 13.1 | 28.5 |
| 4 | 0.1 | 0.3 | 0.6 | 23.3 | 33.8 | 42.9 | 5.5 | 13.3 | 81.3 |
| 5 | 0.3 | 0.6 | 0.1 | 34.4 | 54.6 | 11.0 | 13.9 | 80.5 | 5.5 |
| 6 | 0.6 | 0.3 | 0.1 | 82.2 | 12.5 | 5.3 | 81.8 | 12.8 | 5.3 |
| 7 | 0.01 | 0.4 | 0.6 | 21.0 | 38.7 | 40.3 | 3.7 | 20.6 | 75.7 |
| 8 | 0.01 | 0.01 | 0.5 | 25.8 | 25.1 | 49.1 | 5.3 | 5.3 | 89.4 |

**怎么读这张表**：

- 实例 1–3 是同一组反应率 $\{0.1,0.2,0.3\}$ 的三种编号。移动参照下，最优组（0.3）分别得到 58.5、59.7、58.4——**几乎与编号无关**；固定参照下同一最优组得 40.6、42.4、61.1，**随编号大幅变化**，因为参照始终是组 1。
- 实例 4–6 是 $\{0.1,0.3,0.6\}$ 的排列。固定参照下最优组得 42.9、54.6、82.2，差 39 人；移动参照下稳定在 81 左右（81.3、80.5、81.8）。
- 实例 7：无疗效组（0.01）在固定参照下仍占 21.0 人（21%），移动参照下只有 3.7 人（约 4%）。
- 实例 8：两个无疗效组在固定参照下各占约 25%，移动参照下各约 5%，最优组得到 89.4 人。

**本教程的独立核对**（教学构造，非原书数据）：用 `code/chapter-06.R` 第 11 节自写模拟（200 次、每组 Beta(1,1) 先验、$n=100$、每步 100 次后验抽样），$p=(0.1,0.3,0.6)$ 时固定参照得 **22.9 / 34.7 / 42.5**，移动参照得 **7.4 / 13.5 / 79.1**；与原书 1000 次模拟的 23.3 / 33.8 / 42.9 与 5.5 / 13.3 / 81.3 方向一致。差异来自模拟次数与后验抽样近似，**不是原书数值的复刻**。

**结论**（作者观点）：移动参照能更快把差异反映到分配概率上（原书图 6.5：实例 1 约 20 人后曲线分开，固定参照 40 人仍难分辨），且不受治疗组编号影响。**代价**：算法更复杂、计算量更大；$\bar p$ 的定义与移除顺序会影响小样本行为；仍需先验、上下界与模拟校准。

**边界**：贝叶斯分配的后验依赖先验。强先验（尤其把先验中心放在某一组）会人为制造「优效」；无信息先验在早期仍可能因偶然响应让 $\lambda$ 接近 0 或 1。必须预先设定先验、$\gamma$（或 $\gamma_n$）、上下界与 burn-in，并在方案中冻结；否则「适应性」会变成「事后改规则」。

### 6.12 权衡疗效与毒性的适应性随机化分配

**临床问题**：疗效好但毒性也高的药，不能只看响应率分配。更麻烦的是，疗效（如病情恶化时间）往往**不能立即观测**，而毒性可以。原书 6.12 的处理是：把疗效建成生存时间模型（未观测到的事件作为删失），把毒性建成 Probit 模型，再用同一名病人的随机效应 $b_i$ 把两个结局关联起来（印刷页 133–136）。

#### 6.12.1 疗效数据的生存模型

令 $T_i$ 为病情恶化时间，$C_i$ 为新病人随机分组的时间（即第 $i$ 位病人的删失时间），观测 $X_i=\min(T_i,C_i)$、$\Delta_i=I(T_i\le C_i)$。$Z_i=0$ 为标准疗法，$Z_i=1$ 为试验疗法。Cox 模型带随机效应：

$$
\lambda(t\mid Z_i,b_i)=\lambda_0(t)\exp(\beta Z_i+b_i),\qquad b_i\sim\mathrm N(0,\sigma^2).
$$

若基准生存时间服从 Weibull，$\lambda_0(t)=\alpha\eta t^{\alpha-1}$，条件生存函数为

$$
S(t\mid Z_i,b_i)=\exp\left[-\eta t^\alpha\exp(\beta Z_i+b_i)\right]. \tag{6.16}
$$

给定随机效应 $\mathbf b=(b_1,\dots,b_n)^\top$，疗效数据的条件似然为

$$
L(\alpha,\eta,\beta\mid\mathbf b,D_E)
\propto\prod_{i=1}^n
\left[\alpha\eta x_i^{\alpha-1}e^{\beta Z_i+b_i}\right]^{\Delta_i}
\exp\left[-\eta x_i^\alpha e^{\beta Z_i+b_i}\right].
$$

**为什么加随机效应**：同一个病人的疗效与毒性可能共享未观测的体质/依从性，$b_i$ 让两个结局正相关；若忽略，会把「毒性高的人本来疗效也差」误当成治疗效应。$\sigma$ 的大小由数据估计。

#### 6.12.2 毒性数据的 Probit 模型

毒性通常可在短期内观测，记为 $Y_i=1$（出现毒性）或 $0$。引入潜变量

$$
U_i\sim\mathrm N(\gamma Z_i+b_i,1),\qquad
Y_i=\begin{cases}1,&U_i\ge0,\\0,&U_i<0,\end{cases}
$$

等价于

$$
\Pr(Y_i=1\mid Z_i,b_i)=\Phi(\gamma Z_i+b_i).
$$

对 $b_i$ 积分得第 $k$ 组的边际毒性概率

$$
p_{T,k}=\Pr(Y_i=1\mid Z_i=k)
=\int\Phi(\gamma k+b_i)f_{\mathrm N}(b_i;0,\sigma^2)\,db_i.
$$

条件似然为

$$
L(\gamma\mid\mathbf b,D_T)
\propto\prod_{i=1}^n
\left[\Phi(\gamma Z_i+b_i)\right]^{y_i}
\left[1-\Phi(\gamma Z_i+b_i)\right]^{1-y_i}.
$$

注意 $p_{T,k}$ 是**边际**概率（对 $b_i$ 积分后），不是 $\Phi(\gamma k)$；把随机效应忽略会低估或高估毒性。

#### 6.12.3 疗效与毒性的权衡

只比较时间 $\tau$ 的生存概率会丢掉整条曲线。原书图 6.6 的例子：试验疗法曲线下降更快（病情恶化更慢），但两组在 $\tau=1.5$ 时生存概率相同——若只看 $\tau$，会误判两者一样。为此定义

$$
p_{E,k}=\frac{1}{\tau}S_k(\tau)\int_0^\tau S_k(t)\,dt,
$$

其中 $S_k(t)=\int S(t\mid Z=k,b)f_{\mathrm N}(b;0,\sigma^2)db$ 是边际生存函数。**读法**：$\frac1\tau\int_0^\tau S_k(t)dt$ 是 $[0,\tau]$ 内的平均生存概率（限制平均生存时间除以 $\tau$），再乘 $S_k(\tau)$ 强调「到 $\tau$ 仍存活」；两项都大才算疗效好。$\tau$ 必须临床预先规定；若曲线交叉，排序可能依赖 $\tau$。

定义疗效-毒性比

$$
\lambda_k=\frac{p_{E,k}}{p_{T,k}},
$$

分配概率

$$
\pi_k=\frac{\lambda_k}{\sum_{j=0}^{1}\lambda_j}.
$$

**教学构造小例子**：设 $p_{E,1}=0.6,p_{E,0}=0.4$，$p_{T,1}=0.1,p_{T,0}=0.3$。则 $\lambda_1=6,\lambda_0=1.333$，$\pi_1=6/(6+1.333)=0.818$——试验疗法疗效好、毒性低，应多分。若两组毒性相同（都 0.2），则 $\lambda_1=3,\lambda_0=2$，$\pi_1=0.6$，分配明显收敛；若试验疗法毒性升到 0.5，则 $\lambda_1=1.2$、$\lambda_0=1.333$，$\pi_1=0.474$，反而少于一半——**毒性能把分配方向翻过来**。

> **教学补充 / 边界**：$p_{T,k}=0$ 时 $\lambda_k$ 发散，$p_{E,k}=0$ 时 $\lambda_k=0$；实际实现要给分母加地板（如 $p_{T,k}\ge0.01$）或对 $\lambda_k$ 设上下界。随机效应把疗效与毒性关联，但**相关性结构是模型假设**，可用 Copula（第 1 章 1.4）或第 9 章二元模型做敏感性分析。$\tau$、先验、上下界、burn-in 都要在方案中冻结；本章的疗效-毒性分配是第 9 章联合用药「二维决策」的预演。

## 单元四　固定与适应性随机化分配的比较（6.13–6.14）

> **阅读层级**：主线必读（6.13 的结论与 6.14 的取舍）；推导选读（Yuan–Yin 公式）。

### 6.13 固定与适应性随机化分配的比较

**为什么固定随机化仍是主流**（原书，印刷页 136–137）：

1. 均等分配在**方差相等**时使固定总样本量的检验功效最大；适应性分配通常牺牲功效换伦理。
2. 试验开始前，各疗法优劣未知；用先验或早期数据「押注」可能押错。
3. 适应性分配在操作上更复杂：需要实时数据、快速响应、动态更新随机表，多中心试验尤其难执行。

**适应性试验的分析难点**（原书，印刷页 137）：

1. **基线不均衡**，尤其是随时间变化的预后因素：分配随累积结果漂移，晚期入组者可能系统性地进入某一组。
2. 常规检验的零分布被打破，需要**新的中期/最终分析方法**（置换、按设计加权、组合检验；第 12、13 章）。
3. **延迟效应**：疗效或毒性不能立即观测时，适应性分配难以实施；把未观测结果当失败会引入偏倚。

#### 6.13.1 Korn–Freidlin (2011)：两臂试验中优势很小

Korn 和 Freidlin 模拟了两臂、二分类、可立即观测响应的情形，比较：

1. 固定 $K:1$：试验组分配概率 $K/(1+K)$，对照组 $1/(1+K)$；
2. 6.11 的贝叶斯适应性分配。

评价指标：达到同样功效所需的**平均人数**与**无疗效人数比例**。结论（作者转述）：

- 适应性随机化相对固定随机化的优势**微乎其微**；
- 若研究者**相信**试验疗法更有效，直接用 $2:1$ 或 $3:1$ 的固定分配，比「边看边调」更简单、更稳；
- Berry (2011) 补充：适应性的优势主要体现在**多臂**试验（多个候选、需要筛选），简单两臂中优势有限。

**直觉**：两臂时，固定 $2:1$ 已经把 $2/3$ 的病人分给试验组，且分配可预测性低、分析标准；适应性分配的额外收益被「估计噪声 + 功效损失 + 实施成本」抵消。

#### 6.13.2 Yuan–Yin (2011c)：伦理收益的理论上限

Yuan 和 Yin 在**最小化无疗效人数**的目标下，比较固定 $K:1$ 与适应性分配（$r=\sqrt{p_1}/\sqrt{p_2}$，Rosenberger 等 2001）。设 $p_1$ 为试验疗法反应率，$p_2$ 为标准疗法，单侧检验 $H_0:p_1=p_2$ vs $H_1:p_1>p_2$，$\alpha=0.1$、功效 $90\%$。

适应性试验中无疗效人数的**最小期望值**为

$$
\min(n_{\mathrm{AR}})=
\frac{(z_\alpha+z_\beta)^2
\left[\sqrt{p_1}(1-p_1)+\sqrt{p_2}(1-p_2)\right]^2}
{(p_1-p_2)^2},
$$

其中 $z_\alpha$ 为标准正态的 $1-\alpha$ 分位数。与 $K:1$ 固定分配相比，**最多**能减少的无疗效人数比例为

$$
\max\left(\frac{n_{\mathrm{FR}}-n_{\mathrm{AR}}}{n_{\mathrm{FR}}}\right)
=1-
\frac{K\left[\sqrt{p_1}(1-p_1)+\sqrt{p_2}(1-p_2)\right]^2}
{\left[p_1(1-p_1)+Kp_2(1-p_2)\right]
\left[K(1-p_1)+1-p_2\right]}.
$$

**数值核对**（教学补充，用上式手算；R 见 `code/chapter-06.R` 第 7 节）：

- $p_1=0.6,p_2=0.4,K=1$：
  $$
  \text{减少比例}=1-\frac{(0.7746\times0.4+0.6325\times0.6)^2}
  {(0.24+0.24)(0.4+0.6)}
  =1-\frac{0.4751}{0.48}=1.02\%.
  $$
- $p_1=0.8,p_2=0.4,K=1$（试验疗法有效率是标准疗法两倍）：
  $$
  1-\frac{(0.8944\times0.2+0.6325\times0.6)^2}
  {(0.16+0.24)(0.2+0.6)}
  =1-\frac{0.3118}{0.32}=2.56\%.
  $$
- $K=2$（固定 $2:1$）时，同一 $p$ 下公式给出约 $5.72\%$，$K=3$ 约 $17.51\%$——**减少比例随 $K$ 增大而上升**。这并不表示「固定 $2:1/3:1$ 更差」；公式比较的是**同一方差/功效**下的非响应人数，不等分配会增加总样本量，因而固定 $K:1$ 的非响应人数更多。Korn–Freidlin 的模拟与实际设计建议（若相信试验组更好，用 $2:1$ 或 $3:1$）是从**总样本量、功效、可执行性**综合判断，与这里的单指标不同，不能混为一谈。原书图 6.7 的 $1\%$–$3\%$ 是 $K=1$（均等随机）与常见疗效差异下的结果。

**原书图 6.7 的结论**（印刷页 138）：把标准疗法反应率固定在 $0.1$ 到 $0.6$，让试验疗法反应率从 $p_2$ 升到 $2p_2$：

- 当 $p_1$ 最多比 $p_2$ 高 $50\%$ 时，适应性分配减少的无疗效人数**仅约 $1\%$**；
- 当 $p_1=2p_2$ 时，减少比例**仅约 $3\%$**；
- 曲线随 $p_1$ 递增，但增幅有限。

**这意味着什么**：两臂试验中，适应性随机化的伦理收益有**理论上限**，而且这个上限在常见疗效差异下很小。若主要动机是「让更多病人用上可能更好的药」，固定 $2:1$ 或 $3:1$ 往往更直接；若动机是「在多个候选臂中筛选」，6.11.2 的移动参照才显出优势（6.13.1 的 Berry 观点）。

#### 6.13.3 固定 vs 适应性的取舍表

| 维度 | 固定随机化（$1:1$） | 适应性随机化 |
|---|---|---|
| 分配可预测性 | 低（简单/区组隐藏后） | 偏低到中，取决于规则 |
| 组间平衡 | 人数近平衡，因子靠分层 | 人数可能失衡，因子靠协变量自适应 |
| 伦理（较多病人用优效疗法） | 约一半 | 可高于一半，但两臂收益常仅 1%–3% |
| 检验 $\alpha$ / 功效 | 标准方法直接成立 | 需校正/置换/按设计分析 |
| 时间趋势偏倚 | 较小 | 较大（分配随结果漂移） |
| 实现与监管接受度 | 高 | 需预先模拟、写清规则 |

**领域共识**：适应性随机化在**多臂筛选、样本量较大、疗效差异明显、且以伦理收益为首要目标**时收益最大；在小样本、差异微小、或监管要求严格可审计的确证性三期里，固定 $1:1$ + 分层通常更稳。**作者观点**（承前言）：不偏倚任何学派，按试验阶段与决策目标选工具——探索性二期、一期剂量探索更适合自适应，确证性三期更重错误率承诺（第 11、12 章）。

**三个必须回答的统计问题**：① 最终用什么检验保住 $\alpha$（置换检验、按设计加权、或第 12/13 章的组合检验）；② 时间趋势怎么排除（同期对照、把入组时间作协变量）；③ 分配概率下限、burn-in、$\gamma$ 等调参是否**预先模拟**过并在方案里冻结。

### 6.14 小结：常见病与罕见病的不同取舍

原书 6.14（印刷页 139）把「固定还是自适应」落到一个更根本的层面：**试验内受益 vs 试验外目标人群受益**。

- **常见病**（目标人群大）：尽早、准确地检测出优劣，让**未来所有病人**尽快用上更好的疗法，比在试验内多救几位病人更重要 → 倾向均等随机化 + 尽早读出结果。
- **罕见病**（目标人群小）：未来病人少，试验内多让一位病人用上可能更好的疗法，权重更高 → 倾向适应性随机化。
- **提前终止会削弱适应性收益**：若试验允许在疗效超预期时提前停止，那么「边看边分」的额外收益被缩短的试验期抵消；此时均等随机 + 成组序贯（第 12 章）可能更有效。
- **不要只看试验内**：原书提醒，设计阶段要同时考虑「药物获批后可能获益的目标人群规模」（Bather, 1981, 1985; Berry–Eick, 1995）。只优化试验内分配，可能让整个目标人群晚获益。

### 6.15 设计决策清单（教学补充）

面对一个具体试验，按顺序回答：

1. **阶段**：一期剂量探索、探索性二期、确证性三期？前者可自适应，后者优先保护错误率。
2. **疾病规模**：常见病还是罕见病？目标人群大 → 均等随机 + 快速读出；罕见 → 伦理权重上升。
3. **臂数**：两臂还是多臂？两臂的适应性收益通常只有 1%–3%（6.13.2）；多臂可用移动参照（6.11.2）。
4. **终点延迟**：响应能否立即观测？不能 → 考虑生存模型/疗效-毒性联合模型（6.12），或干脆用固定分配。
5. **首要目标**：精度（Neyman）、最少无疗效人数（Rosenberger）、还是试验内伦理（RPW）？写下来，因为三者会给出不同比例。
6. **分配规则**：偏币、RPW、drop-the-loser、双重自适应、贝叶斯固定/移动参照？规则越复杂，方案与实施成本越高。
7. **调参**：先验、$\gamma$（或 $\gamma_n$）、burn-in、上下界、O 球数量、$\tau$。全部预先设定，并用模拟展示 $\alpha$、功效、最大失衡、平均分配比例。
8. **分析**：最终检验如何保住 $\alpha$？置换、按设计加权、组合检验，还是贝叶斯决策？中期分析与最终分析是否一致？
9. **时间趋势**：如何保证同期对照？是否把入组时间/中心作协变量？是否做敏感性分析？
10. **可执行性**：多中心能否实时更新随机表？数据延迟多久？盲法/分配隐藏是否仍成立？

---

## 交互演示：图 6.1　简单随机 vs 区组 vs 偏币：组间不平衡轨迹

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 6.1　三种随机化的组人数差 $D_i=N_1-N_0$</p>
    <p class="viz-sub">同一随机种子下模拟 60 名病人入组，看 $D_i$ 的游走。数据为教学构造（浏览器内实时模拟），不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c6-n">入组人数 <output id="c6-n-out">60</output></label>
        <input type="range" id="c6-n" min="20" max="150" step="10" value="60">
      </div>
      <div class="ctl">
        <label for="c6-p">偏币强度 p <output id="c6-p-out">0.67</output></label>
        <input type="range" id="c6-p" min="0.5" max="0.95" step="0.01" value="0.67">
      </div>
      <div class="ctl">
        <label for="c6-seed">批次 <output id="c6-seed-out">1</output></label>
        <input type="range" id="c6-seed" min="1" max="8" step="1" value="1">
      </div>
    </div>
    <div id="c6-fig1"></div>
    <div class="viz-readout" id="c6-readout1"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>简单随机</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>区组(4)</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>偏币</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c6-fig1");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var nIn = document.getElementById("c6-n"), pIn = document.getElementById("c6-p"),
        sIn = document.getElementById("c6-seed"), out = document.getElementById("c6-readout1");
    function draw() {
      var n = +nIn.value, p = +pIn.value, seed = 6100 + (+sIn.value);
      document.getElementById("c6-n-out").textContent = n;
      document.getElementById("c6-p-out").textContent = C.fmt(p, 2);
      document.getElementById("c6-seed-out").textContent = sIn.value;
      var rng = C.mulberry32(seed);
      var simple = [], block = [], coin = [], D1 = 0, D2 = 0, D3 = 0, pool = [];
      for (var i = 1; i <= n; i++) {
        // 简单
        D1 += rng() < 0.5 ? 1 : -1;
        simple.push([i, D1]);
        // 区组大小 4：区内 2/2 随机排列
        if (pool.length === 0) { pool = [1, 1, -1, -1]; for (var k = 3; k > 0; k--) { var j = Math.floor(rng() * (k + 1)); var tmp = pool[k]; pool[k] = pool[j]; pool[j] = tmp; } }
        D2 += pool.pop(); block.push([i, D2]);
        // 偏币
        var pr = D3 < 0 ? p : (D3 > 0 ? 1 - p : 0.5);
        D3 += rng() < pr ? 1 : -1; coin.push([i, D3]);
      }
      var m = Math.max(1, Math.abs(D1), Math.abs(D2), Math.abs(D3)) * 1.15;
      var chart = new C.Chart(host, { height: 300, xDomain: [0, n], yDomain: [-m, m],
        xLabel: "入组序号 i", yLabel: "D = N1-N0", xTicks: 6, yTicks: 6,
        xFormat: function (v) { return String(Math.round(v)); }, yFormat: function (v) { return String(Math.round(v)); } });
      chart.setScales([0, n], [-m, m]).axes();
      chart.hline(0, { color: "var(--ink-3)", dash: "3 3" });
      chart.line(simple, { color: "var(--series-1)", width: 1.6, opacity: 0.85 });
      chart.line(block, { color: "var(--series-2)", width: 1.6, opacity: 0.85 });
      chart.line(coin, { color: "var(--series-3)", width: 2.2 });
      out.innerHTML = "<p><strong>最终不平衡 $D_n$：简单 " + D1 + "，区组 " + D2 + "，偏币 " + D3 + "</strong>（种子 " + seed + "，$p=" + C.fmt(p, 2) + "$）。</p>" +
        "<p>简单随机的 $D_i$ 是标准差 $\\sqrt n$ 的随机游走，可长期偏离 0；区组每 4 人回到 0；偏币靠「人少则多分」的回复力把差压在 0 附近。把 $p$ 拉到 0.95，偏币几乎变成确定性区组、可预测性上升；拉回 0.5，它就退化成简单随机。</p>";
    }
    nIn.oninput = pIn.oninput = sIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $n=60$，先猜简单随机的 $|D_n|$ 大概多大（提示：$\sqrt{60}\approx7.7$），再看读数。(2) 把偏币 $p$ 拉到 0.95，预测 $D_n$ 与可预测性怎么变。(3) 换批次，看简单随机的轨迹变化是否比偏币大。

**最后解释**：区组与偏币都用「回复力」压住人数失衡，但代价是分配可预测性；简单随机最不可预测却可能失衡。这一对张力是 6.2–6.6 的主线。

## 交互演示：图 6.2　优者首选（RPW）的分配比例如何被响应拉动

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 6.2　随机化优者首选：分配比例随响应漂移</p>
    <p class="viz-sub">调两组真实响应率，看 urn 过程里试验组分配比例与「接受较好疗法人数」的轨迹。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c6-p1">试验组真实响应率 p1 <output id="c6-p1-out">0.60</output></label>
        <input type="range" id="c6-p1" min="0.1" max="0.9" step="0.05" value="0.6">
      </div>
      <div class="ctl">
        <label for="c6-p0">对照组真实响应率 p0 <output id="c6-p0-out">0.30</output></label>
        <input type="range" id="c6-p0" min="0.1" max="0.9" step="0.05" value="0.3">
      </div>
      <div class="ctl">
        <label for="c6-seed2">批次 <output id="c6-seed2-out">1</output></label>
        <input type="range" id="c6-seed2" min="1" max="8" step="1" value="1">
      </div>
    </div>
    <div id="c6-fig2"></div>
    <div class="viz-readout" id="c6-readout2"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c6-fig2");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var a1 = document.getElementById("c6-p1"), a0 = document.getElementById("c6-p0"),
        sIn = document.getElementById("c6-seed2"), out = document.getElementById("c6-readout2");
    function draw() {
      var p1 = +a1.value, p0 = +a0.value, seed = 6200 + (+sIn.value), n = 200;
      document.getElementById("c6-p1-out").textContent = C.fmt(p1, 2);
      document.getElementById("c6-p0-out").textContent = C.fmt(p0, 2);
      document.getElementById("c6-seed2-out").textContent = sIn.value;
      var rng = C.mulberry32(seed), b1 = 1, b0 = 1, n1 = 0, n0 = 0, succ = 0, pts = [];
      for (var i = 1; i <= n; i++) {
        var pr = b1 / (b1 + b0);
        var arm = rng() < pr ? 1 : 0;
        var resp = arm === 1 ? (rng() < p1) : (rng() < p0);
        if (arm === 1) { n1++; if (resp) { b1 += 1; succ++; } else b0 += 1; }
        else { n0++; if (resp) { b0 += 1; succ++; } else b1 += 1; }
        pts.push([i, n1 / i]);
      }
      var chart = new C.Chart(host, { height: 300, xDomain: [0, n], yDomain: [0, 1],
        xLabel: "入组序号 i", yLabel: "试验组分配比例", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return String(Math.round(v)); }, yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([0, n], [0, 1]).axes();
      chart.hline(0.5, { color: "var(--ink-3)", dash: "3 3", label: "1:1" });
      chart.line(pts, { color: "var(--series-1)", width: 2.2 });
      var better = p1 >= p0 ? n1 : n0;
      out.innerHTML = "<p><strong>$p_1=" + C.fmt(p1, 2) + ",\\ p_0=" + C.fmt(p0, 2) + "$</strong>：最终分配 $n_1=" + n1 + ",\\ n_0=" + n0 + "$，试验组比例 " + C.fmt(n1 / n, 3) + "。</p>" +
        "<p>接受「当前较优疗法」（响应率较高组）的病人 " + better + "/" + n + " = " + C.fmt(better / n, 3) + "；总响应 " + succ + " 例。若固定 $1:1$，接受较优疗法约 " + C.fmt(100, 1) + " 人。</p>" +
        "<p>把 $p_1$ 与 $p_0$ 拉到相等：曲线应回到 0.5 附近（无伦理收益，仍有失衡风险）。差异越大，比例漂移越明显——但组间样本量失衡也越严重，最终检验须用按设计校正的方法。</p>";
    }
    a1.oninput = a0.oninput = sIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $p_1=0.6,p_0=0.3$，先猜试验组最终比例会高于还是低于 0.5。(2) 把两组拉到相等，预测曲线。(3) 把差距拉到 0.9 vs 0.1，看比例是否逼近 1、失衡多严重。

**最后解释**：RPW 把伦理收益（更多人用优效药）与统计代价（组间失衡、标准误需校正）绑在一起。它不改变「是否值得」的判断，只把它量化。

## 交互演示：图 6.3　Neyman 最优分配随方差比变化

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 6.3　Neyman 分配 $n_1/n_2=\sigma_1/\sigma_2$ 与精度</p>
    <p class="viz-sub">调两组标准差，看最优分配比例与 $\var(\bar Y_1-\bar Y_2)$ 相对 $1:1$ 缩小多少。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c6-s1">试验组标准差 sigma1 <output id="c6-s1-out">10</output></label>
        <input type="range" id="c6-s1" min="2" max="30" step="1" value="10">
      </div>
      <div class="ctl">
        <label for="c6-s2">对照组标准差 sigma2 <output id="c6-s2-out">10</output></label>
        <input type="range" id="c6-s2" min="2" max="30" step="1" value="10">
      </div>
      <div class="ctl">
        <label for="c6-nt">总样本量 n <output id="c6-nt-out">200</output></label>
        <input type="range" id="c6-nt" min="50" max="500" step="50" value="200">
      </div>
    </div>
    <div id="c6-fig3"></div>
    <div class="viz-readout" id="c6-readout3"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c6-fig3");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var s1 = document.getElementById("c6-s1"), s2 = document.getElementById("c6-s2"),
        ntIn = document.getElementById("c6-nt"), out = document.getElementById("c6-readout3");
    function draw() {
      var a = +s1.value, b = +s2.value, n = +ntIn.value;
      document.getElementById("c6-s1-out").textContent = a;
      document.getElementById("c6-s2-out").textContent = b;
      document.getElementById("c6-nt-out").textContent = n;
      var f1 = a / (a + b), n1 = n * f1, n2 = n - n1;
      var vNeyman = a * a / n1 + b * b / n2;
      var vEqual = a * a / (n / 2) + b * b / (n / 2);
      var pts = [];
      for (var j = 0; j <= 100; j++) {
        var f = 0.05 + 0.9 * j / 100;
        pts.push([f, a * a / (n * f) + b * b / (n * (1 - f))]);
      }
      var ymin = vNeyman * 0.95, ymax = Math.min(pts[0][1], pts[100][1], vNeyman * 3);
      var chart = new C.Chart(host, { height: 300, xDomain: [0.05, 0.95], yDomain: [ymin, ymax],
        xLabel: "分到试验组比例 f", yLabel: "Var(均值差)", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 2); }, yFormat: function (v) { return C.fmt(v, 3); } });
      chart.setScales([0.05, 0.95], [ymin, ymax]).axes();
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      chart.vline(f1, { color: "var(--series-2)", dash: "3 3", label: "Neyman" });
      chart.vline(0.5, { color: "var(--ink-3)", dash: "3 3", label: "1:1" });
      out.innerHTML = "<p><strong>$\\sigma_1=" + a + ",\\ \\sigma_2=" + b + ",\\ n=" + n + "$</strong></p>" +
        "<p>Neyman 比例 $f^*=\\sigma_1/(\\sigma_1+\\sigma_2)=" + C.fmt(f1, 3) + "$（$n_1=" + Math.round(n1) + ",n_2=" + Math.round(n2) + "$）；$\\mathrm{Var}_{\\text{Neyman}}=" + C.fmt(vNeyman, 4) + "$，$1:1$ 时 $\\mathrm{Var}=" + C.fmt(vEqual, 4) + "$，缩小 " + C.fmt(100 * (1 - vNeyman / vEqual), 1) + "%。</p>" +
        "<p>把 $\\sigma_1$ 拉到 30、$\\sigma_2$ 留 10：方差大的组应多分人；本例标准差比 3:1，方差缩小约 20%。注意 Neyman 优化的是<strong>估计精度</strong>，且假设 $\\sigma_k$ 已知；实际要用估计值，收益更小，还可能把更多人分给较差组，需与伦理方向一起检查。</p>";
    }
    s1.oninput = s2.oninput = ntIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认两标准差相等，先猜 Neyman 比例（应为 0.5）。(2) 把 $\sigma_1$ 拉到 30，看最优点往哪移、精度缩小多少。(3) 想清楚：为什么精度收益不大时，实际三期仍常用 $1:1$。

**最后解释**：Neyman 分配是「优化什么就得到什么」的范例——它最小化了均值差方差，但没有优化功效（对给定总 $n$，$1:1$ 常已近最优），也没有优化伦理比例（那会推向全分给优效组）。三个目标不可混用。

## 交互演示：图 6.4　贝叶斯适应性分配：激进程度 $\gamma$ 的后果

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 6.4　后验概率 → 分配概率，$\gamma$ 决定激进程度</p>
    <p class="viz-sub">两组真实响应率与累积数据给定，看 $\gamma$ 如何把 $P(p_1>p_0|data)$ 映成分配概率与失衡。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c6-g">激进程度 gamma <output id="c6-g-out">1.0</output></label>
        <input type="range" id="c6-g" min="0" max="5" step="0.25" value="1">
      </div>
      <div class="ctl">
        <label for="c6-x1">试验组响应/20 <output id="c6-x1-out">13</output></label>
        <input type="range" id="c6-x1" min="0" max="20" step="1" value="13">
      </div>
      <div class="ctl">
        <label for="c6-x0">对照组响应/20 <output id="c6-x0-out">8</output></label>
        <input type="range" id="c6-x0" min="0" max="20" step="1" value="8">
      </div>
    </div>
    <div id="c6-fig4"></div>
    <div class="viz-readout" id="c6-readout4"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c6-fig4");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var gIn = document.getElementById("c6-g"), x1In = document.getElementById("c6-x1"),
        x0In = document.getElementById("c6-x0"), out = document.getElementById("c6-readout4");
    // 用正态近似估 P(p1>p0|data)（Beta 后验近似），避免仿真
    function probBetter(x1, x0, n) {
      var a1 = 1 + x1, b1 = 1 + n - x1, a0 = 1 + x0, b0 = 1 + n - x0;
      var s1 = a1 + b1, s0 = a0 + b0;
      var m1 = a1 / s1, v1 = a1 * b1 / (s1 * s1 * (s1 + 1));
      var m0 = a0 / s0, v0 = a0 * b0 / (s0 * s0 * (s0 + 1));
      return C.pnorm((m1 - m0) / Math.sqrt(v1 + v0));
    }
    function draw() {
      var g = +gIn.value, x1 = +x1In.value, x0 = +x0In.value, n = 20;
      document.getElementById("c6-g-out").textContent = C.fmt(g, 2);
      document.getElementById("c6-x1-out").textContent = x1;
      document.getElementById("c6-x0-out").textContent = x0;
      var q = probBetter(x1, x0, n);
      var pi = g === 0 ? 0.5 : Math.pow(q, g) / (Math.pow(q, g) + Math.pow(1 - q, g));
      var piFloor = Math.max(0.2, Math.min(0.8, pi));
      var pts = [];
      for (var j = 0; j <= 100; j++) {
        var gg = 5 * j / 100;
        var pp = gg === 0 ? 0.5 : Math.pow(q, gg) / (Math.pow(q, gg) + Math.pow(1 - q, gg));
        pts.push([gg, pp]);
      }
      var chart = new C.Chart(host, { height: 280, xDomain: [0, 5], yDomain: [0, 1],
        xLabel: "gamma", yLabel: "分到试验组概率 pi", xTicks: 6, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 1); }, yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([0, 5], [0, 1]).axes();
      chart.hline(0.5, { color: "var(--ink-3)", dash: "3 3" });
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      chart.dots([[g, pi]], { color: "var(--series-2)", r: 6 });
      chart.hline(0.2, { color: "var(--series-2)", dash: "2 3", label: "下限" });
      chart.hline(0.8, { color: "var(--series-2)", dash: "2 3", label: "上限" });
      out.innerHTML = "<p><strong>试验 " + x1 + "/20，对照 " + x0 + "/20</strong>：后验 $P(p_1>p_0\\mid y)\\approx" + C.fmt(q, 3) + "$。</p>" +
        "<p>$\\gamma=" + C.fmt(g, 2) + "$ 时原始 $\\pi=" + C.fmt(pi, 3) + "$，加 $[0.2,0.8]$ 下限后为 " + C.fmt(piFloor, 3) + "。</p>" +
        "<p>$\\gamma\\to0$ 回到 $1:1$；$\\gamma$ 大时 $\\pi$ 迅速逼近 0 或 1，某组可能被「饿死」。把试验组响应拉到 19/20、对照 1/20 并把 $\\gamma$ 拉到 5：原始 $\\pi$ 几乎为 1——这就是必须设分配上下界与 burn-in 的原因。</p>";
    }
    gIn.oninput = x1In.oninput = x0In.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 13/20 vs 8/20，先猜 $P(p_1>p_0)$ 与 $\gamma=1$ 时的 $\pi$。(2) 把 $\gamma$ 拉到 5，预测 $\pi$ 逼近哪端、为什么危险。(3) 把两组响应拉平，看曲线是否回到 0.5。

**最后解释**：贝叶斯适应性分配是第 2 章后验的直接产品；$\gamma$、上下界、burn-in 三件套防止「早期偶然领先 → 分配塌缩 → 不可逆失衡」。第 7、10 章的剂量/停止决策用的是同一套后验，只是把「分配概率」换成「升/停/降」。

## 案例

**教学构造，非原书数据**：某探索性二期双臂试验，$n=200$，预期试验组响应率 $p_1=0.6$、对照 $p_0=0.3$，主要目标含「让更多病人接受较优疗法」的伦理考量。用全章工具比较三种设计：

1. **固定 $1:1$**（6.2）：各 100 人，接受较优疗法 100 人；$\mathrm{se}(\hat p_1-\hat p_0)=\sqrt{0.6\cdot0.4/100+0.3\cdot0.7/100}=0.067$。标准两比例检验直接成立。
2. **贝叶斯适应性**（6.11，$\gamma=1$，上下界 $[0.2,0.8]$，burn-in 20）：模拟中期后试验组比例可能升到约 0.7，接受较优疗法约 140 人，伦理收益明显；但 $n_1:n_0\approx140:60$，$\mathrm{se}$ 变为 $\sqrt{0.24/140+0.21/60}=0.072$，略大且**标准检验的 $\alpha$ 需按设计校正**（置换/加权/bootstrap）。
3. **Neyman 分配**（6.9.1）：二分类 $\sigma_k=\sqrt{p_k(1-p_k)}$，$\sigma_1=0.49,\sigma_2=0.458$，比例约 0.517，几乎还是 $1:1$，精度收益 <1%——说明本例「最优分配」几乎不偏离均等。
4. **判断与边界**（6.13）：这是**探索性二期**、差异大、伦理权重高 → 适应性有理由；但必须在方案里冻结 $\gamma$、上下界、burn-in、最终分析方法，并预先模拟 $\alpha$ 与功效。若为确证性三期、差异小、监管要求严格可审计 → 固定 $1:1$ + 分层更稳。时间趋势（后期病人更健康）是适应性设计的最大隐患，须同期对照 + 把入组时间作协变量。

**案例 6.2　三臂罕见病试验：固定参照 vs 移动参照（原书表 6.3 的模拟场景，非真实病人）**

某三臂、$n=100$ 的探索性试验，真实反应率 $p=(0.1,0.3,0.6)$，疾病罕见，伦理上希望更多病人进入较优组。原书表 6.3 的 1000 次模拟给出：

| 分配机制 | 组 1（$p=0.1$） | 组 2（$p=0.3$） | 组 3（$p=0.6$） |
|---|---:|---:|---:|
| 固定参照（以组 1 为参照） | 23.3 | 33.8 | 42.9 |
| 移动参照 | 5.5 | 13.3 | 81.3 |

**读法**：

1. 固定参照把组 1 当作参照，即使组 1 最差，仍分到 23.3 人（23%）；最优组只得到 42.9 人。原因是 $\lambda_1=0.5$、另外两组 $\lambda_k\approx1$，组 1 有 $1/(K+1)=1/4$ 的分配下限。
2. 移动参照先把最差的组 1 识别出来（$\lambda_1$ 最小），只给 5.5 人（约 6%），然后把剩余概率在组 2、组 3 之间重新比较，最优组得到 81.3 人。
3. 若把反应率换成 $p=(0.3,0.6,0.1)$（只是编号轮换），固定参照给最优组 54.6 人、给最差组 11.0 人；移动参照给最优组 80.5 人、给最差组 5.5 人。**移动参照几乎不受编号影响，固定参照则随编号大幅波动**——这是 6.11.2 的核心卖点。

**边界**：

- 移动参照把 81% 分给最优组，剩下两组各只有 5–13 人，**组间两两比较的信息很少**。如果试验目标不只是「选出最优」，还要估计各组的效应或做非劣效比较，就必须设**最低分配比例**（如每组至少 10%–15%），否则次要比较没有把握。
- 这是**探索性**场景；确证性试验若用同样规则，必须预先模拟并控制 $\alpha$，且监管接受度低。
- 罕见病的目标人群小，试验内伦理权重高，移动参照有吸引力；但若终点延迟、试验期长，时间趋势与分配漂移会让「最优组」的估计混杂，须同期对照 + 时间协变量。

## 原书例题精讲

**例 6.1（最小化法，原书表 6.1，印刷页 116–117）**

前 40 人分布见表 6.1。第 41 人为男性、黑人、II 期：

| 分配 | 性别差 | 种族差 | 分期差 | $G$ |
|---|---:|---:|---:|---:|
| 分到 A | 3 | 0 | 2 | 5 |
| 分到 B | 1 | 2 | 4 | 7 |

$G_A=5<G_B=7$，故 $p(A)=0.75$、$p(B)=0.25$。**精讲**：最小化法不是「让总数相等」，而是「让新病人去补当前最缺的协变量格子」。若三因子等权，$G$ 直接相加；若临床认为分期更重要（$w_{\text{分期}}=2$），则 $G_A=3+0+4=7$、$G_B=1+2+8=11$，仍选 A。**注意**：$p_{(1)}$ 不必是 1；保留 $p_{(2)}=0.25$ 是为了随机性与可预测性的折中。

**例 6.2（Neyman 与伦理最优的「反向」，原书 6.9.1，印刷页 121）**

设 $p_1=0.5,p_2=0.6$。

- Neyman：
  $$
  r_{\mathrm{Neyman}}=\frac{\sqrt{0.5\times0.5}}{\sqrt{0.6\times0.4}}=1.0206,
  $$
  即组 1 分到 $1.0206/(1+1.0206)=0.505$，**较差的组反而略多**。
- 伦理最优：
  $$
  r_{\mathrm{opt}}=\frac{\sqrt{0.5}}{\sqrt{0.6}}=0.9129,
  $$
  组 1 分到 $0.477$，仍然少于一半。

**精讲**：两个「最优」都没把更多病人给较好的组，因为 $p_1+p_2>1$ 时，较好组的 $p(1-p)$ 更小、方差更小，精度目标要求少分给它。原书的补救是：一旦目标比例把更多人分给较差组，立即改用 $1:1$，保证优效组至少一半。这说明「最优分配」必须与「伦理方向」一起检查，不能盲算公式。

**例 6.3（双重自适应偏币，原书 6.10，印刷页 126–127）**

目标 $\rho=0.7$、$\gamma=1$：

- 当前 $x=0.5$：
  $$
  g=\frac{0.7(0.7/0.5)}{0.7(0.7/0.5)+0.3(0.3/0.5)}=\frac{0.98}{0.98+0.18}=0.845;
  $$
- 当前 $x=0.3$：
  $$
  g=\frac{0.7(0.7/0.3)}{0.7(0.7/0.3)+0.3(0.3/0.7)}=\frac{1.633}{1.633+0.129}=0.927;
  $$
- 当前 $x=0.7$：$g=0.7$，不再纠偏。

**精讲**：$x$ 离 $\rho$ 越远，$g$ 越接近 1，回复力越强；$\gamma$ 越大，这种拉力越陡。实际使用时 $\rho$ 由 $\widehat p_1,\widehat p_2$ 估计，所以是「目标在动 + 比例在追」的双重自适应；早期必须 burn-in，否则 $\widehat\rho$ 的噪声会把分配甩到极端。

**例 6.4（Yuan–Yin 的伦理收益上限，原书 6.13.2，印刷页 137–138）**

设 $p_1=0.6,p_2=0.4$，固定 $1:1$（$K=1$），$\alpha=0.1$、功效 $90\%$。代入

$$
\max\left(\frac{n_{\mathrm{FR}}-n_{\mathrm{AR}}}{n_{\mathrm{FR}}}\right)
=1-\frac{(0.7746\times0.4+0.6325\times0.6)^2}{(0.24+0.24)(0.4+0.6)}
=1-\frac{0.4751}{0.48}=1.02\%.
$$

**精讲**：即使试验疗法响应率比标准疗法高 20 个百分点（相对高 50%），两臂适应性分配最多只减少约 1% 的无疗效人数。若 $p_1=0.8,p_2=0.4$（翻倍），也只约 2.56%，接近原书图 6.7 的「约 3%」。这就是 6.13 的核心：**两臂试验中，适应性的伦理收益有理论上限，别把它当成万能药**。

## 练习

<div class="exercise">
<div class="ex-num">练习 6.1　归类：四种经典随机化各修什么</div>
<p>简单、区组、分层、协变量自适应各解决什么问题？哪些不看疗效结果？</p>
<details><summary>展开答案</summary>
<div><p>简单：不可预测性、给检验奠基；区组：人数平衡；分层：已知预后因子均衡；协变量自适应：按累积协变量分布动态平衡。四者都**不看疗效结果**（只看人数/基线），因此不改变检验的 $\alpha$ 结构。从 6.6 起分配依赖响应，统计性质才变复杂。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.2　推导：Neyman 分配</div>
<p>最小化 $\sigma_1^2/n_1+\sigma_2^2/n_2$（$n_1+n_2=n$），推导 $n_1/n_2=\sigma_1/\sigma_2$，并给二分类情形。</p>
<details><summary>展开答案</summary>
<div><p>拉格朗日 $L=\sigma_1^2/n_1+\sigma_2^2/n_2+\lambda(n_1+n_2-n)$，$\partial L/\partial n_k=-\sigma_k^2/n_k^2+\lambda=0\Rightarrow n_k\propto\sigma_k$，故 $n_1/n_2=\sigma_1/\sigma_2$。二分类 $\sigma_k=\sqrt{p_k(1-p_k)}$，故 $n_1/n_2=\sqrt{p_1(1-p_1)/[p_0(1-p_0)]}$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.3　推导：偏币设计的回复力</div>
<p>设 $D_i=N_1-N_0$，偏币 $P(I_{i+1}=1)=p$（$D_i<0$）、$1-p$（$D_i>0$）。求 $D_i>0$ 时下一步 $\E(D_{i+1}-D_i\mid D_i)$，说明 $p>1/2$ 为何有回复力。</p>
<details><summary>展开答案</summary>
<div><p>$D_i>0$ 时，$\E(\text{增量})=(1)\cdot(1-p)+(-1)\cdot p=1-2p<0$（当 $p>1/2$），故期望上把差拉回 0；$D_i<0$ 时对称地 $>0$。$D_i=0$ 时无偏。这就是「带回复力的随机游走」；$p=1$ 时确定性回到 0（可预测），$p=1/2$ 时无回复力（简单随机）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.4　反例与边界：分配概率塌缩</div>
<p>贝叶斯适应性分配未设下限，前 10 人试验组偶然 8 响应、对照 1 响应，$\gamma=5$。会发生什么？给两种补救。</p>
<details><summary>展开答案</summary>
<div><p>后验 $P(p_1>p_0)$ 接近 1，$\pi=\pi(q)^\gamma/(\dots)$ 几乎为 1，对照组被「饿死」；若后期疗效反转或时间趋势存在，不可逆失衡 + 组间不可比 + 检验失效。补救：① 设分配概率下限 $[0.2,0.8]$（图 6.4）；② 设 burn-in 期先固定 $1:1$；③ 减小 $\gamma$；④ 最终分析用按设计校正/置换检验。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.5　反例与边界：时间趋势</div>
<p>适应性试验入组 12 个月，后期招募的病人普遍更健康。分配概率随累积响应上升。会伪装出什么？怎么处理？</p>
<details><summary>展开答案</summary>
<div><p>时间趋势与「分配向试验组倾斜」耦合：后期更健康的人更多进了试验组，会把「病人变健康」伪装成「药有效」，且常规检验不校正。处理：保持同期对照（每个时点两组都有分配，靠上下界）、把入组时间/中心作协变量或分层、做以时间调整的分析、预先模拟含趋势场景的 $\alpha$。这是 6.13 三问之一。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.6　数值/代码：简单随机不平衡</div>
<p>$n=60$ 简单随机化，求 $|D_n|$ 的标准差；写 R 模拟 10000 次核对均值与 95% 分位数。</p>
<details><summary>展开答案</summary>
<div><p>$D_n$ 方差 $n=60$，标准差 $\sqrt{60}=7.75$。R：<code>D&lt;-replicate(10000,sum(sample(c(1,-1),60,replace=TRUE))); c(sd=sd(D), q95=quantile(abs(D),.95))</code>，sd 约 7.75、$|D|$ 的 95% 分位数约 15。见 `code/chapter-06.R` 第 1 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.7　数值/代码：Neyman 精度收益</div>
<p>$\sigma_1=30,\sigma_2=10,n=200$，算 Neyman 比例、$\mathrm{Var}_{\text{Neyman}}$、$1:1$ 方差与缩小百分比。</p>
<details><summary>展开答案</summary>
<div><p>$f^*=30/40=0.75$，$n_1=150,n_2=50$；$\mathrm{Var}=900/150+100/50=8$；$1:1$ 为 $900/100+100/100=10$；缩小 20%。R 见 `code/chapter-06.R` 第 3 节。注意这是**方差**缩小 20%，不是样本量缩小 20%；且 Neyman 假设 $\sigma_k$ 已知，实际要用估计值，收益会更小，还要权衡伦理方向与可执行性。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.8　方法对比：三个「最优」不可混</div>
<p>估计精度、检验功效、伦理比例三者各自的最优分配是什么？为什么不能同时达到？</p>
<details><summary>展开答案</summary>
<div><p>精度最优 = Neyman $n_k\propto\sigma_k$，它在固定总 $n$ 时也使检验功效最大；方差相等时 $1:1$ 才是特例，方差不等时盲目 $1:1$ 并非功效最优。伦理最优有两档：Rosenberger 的 $r_{\mathrm{opt}}=\sqrt{p_1/p_2}$（固定方差下最少无疗效人数），或 RPW 的极限比 $(1-p_2)/(1-p_1)$（试验内受益最大）。三者目标函数不同，甚至冲突：Neyman 可能把更多人分给较差组（$p_1+p_2>1$ 时），RPW 会让对照样本趋零、方差与功效崩。方案须先声明**首要目标**，再选比例并设上下界（6.9.4）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.9　设计判断：固定还是适应性</div>
<p>① 探索性二期、$p_1=0.6$ vs $p_0=0.3$、伦理权重高；② 确证性三期、预期 HR=0.9、监管严格。各选哪种？</p>
<details><summary>展开答案</summary>
<div><p>① 适应性（贝叶斯/RPW）有理由：探索性二期、差异较大、样本适中，伦理收益存在；但不要夸大——两臂的 Yuan–Yin 上限在常见差异下只有约 $1\%$–$3\%$（6.13.2），且须冻结 $\gamma$/上下界/burn-in/最终分析并预模拟。若主要动机是「让更多病人用新药」，固定 $2:1$ 可能更简单。② 固定 $1:1$+分层：差异小、需严格可审计的 $\alpha$ 与功效、适应性收益有限而时间趋势/失衡风险大；若要中期看数据，用第 12 章成组序贯而非改分配。承 6.13 与作者「按阶段选工具」立场。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.10　概念：疗效-毒性权衡的 $\tau$ 与先验</div>
<p>6.12 用 $\lambda_k=p_{E,k}/p_{T,k}$ 权衡疗效与毒性，其中 $p_{E,k}=(1/\tau)S_k(\tau)\int_0^\tau S_k(t)dt$。$\tau$、先验与随机效应结构各应由谁、在什么时候定？为什么不能统计师事后调？</p>
<details><summary>展开答案</summary>
<div><p>$\tau$ 是**临床**时间参照（到哪个时间点评估获益），须由临床专家在方案里预先规定；先验与随机效应 $b_i\sim\mathrm N(0,\sigma^2)$ 的结构属于统计模型假设，须在 SAP 中写清并做敏感性分析。三者都不能看完数据再调：换 $\tau$ 可能改变 $p_{E,k}$ 的排序，换先验会改变后验与分配，事后调等于事后改规则，破坏 $\alpha$ 与结论可信度。疗效与毒性常相关，随机效应是其中一种建模方式，也可用 Copula（第 1 章 1.4）或第 9 章二元模型做敏感性分析。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.11　推导：Rosenberger 伦理最优比例</div>
<p>固定 $\var(\hat p_1-\hat p_2)=V$，最小化无疗效人数 $N=n_1(1-p_1)+n_2(1-p_2)$。令 $r=n_1/n_2$，$A=p_1(1-p_1)$，$B=p_2(1-p_2)$，推导 $r_{\mathrm{opt}}=\sqrt{p_1/p_2}$。</p>
<details><summary>展开答案</summary>
<div><p>由 $V=A/n_1+B/n_2$ 与 $n_1=nr/(1+r)$、$n_2=n/(1+r)$，解得</p>
<p>$$n=\frac{1}{V}\left[A\left(1+\frac1r\right)+B(1+r)\right]=\frac{1+r}{V}\left(\frac{A}{r}+B\right).$$</p>
<p>于是</p>
<p>$$N=\frac{n}{1+r}\left[r(1-p_1)+(1-p_2)\right]=\frac{1}{V}\left(\frac{A}{r}+B\right)\left[r(1-p_1)+(1-p_2)\right].$$</p>
<p>对 $r$ 求导并令其为零：</p>
<p>$$\frac{dN}{dr}\propto -\frac{A(1-p_2)}{r^2}+B(1-p_1)=0
\Rightarrow r^2=\frac{A(1-p_2)}{B(1-p_1)}
=\frac{p_1(1-p_1)(1-p_2)}{p_2(1-p_2)(1-p_1)}=\frac{p_1}{p_2}.$$</p>
<p>故 $r_{\mathrm{opt}}=\sqrt{p_1/p_2}$。注意它是在**固定方差**下最少无疗效人数，不是固定总 $n$；与 Neyman 的比例不同。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.12　推导：RPW 的极限分配比</div>
<p>取 $\beta=0$ 的 RPW：每位病人给「成功的那一边」加 $\alpha$ 个同色球。设长期分到 A 的比例为 $\pi$，两组成功率 $p_A,p_B$。证明 $\pi/(1-\pi)=(1-p_B)/(1-p_A)$。</p>
<details><summary>展开答案</summary>
<div><p>稳态时，加到 A 的球的比例等于 $\pi$。A 病人成功（概率 $p_A$）给 A 加球，A 失败（$1-p_A$）给 B 加球；B 病人成功（$p_B$）给 B 加球，B 失败（$1-p_B$）给 A 加球。故</p>
<p>$$\pi=\pi p_A+(1-\pi)(1-p_B).$$</p>
<p>整理：$\pi(1-p_A)=(1-\pi)(1-p_B)$，即 $\pi/(1-\pi)=(1-p_B)/(1-p_A)$。直观：哪组失败概率低，哪组最终人多。若 $p_A=0.6,p_B=0.3$，比为 $0.7/0.4=1.75$，A 约占 $63.6\%$。$\alpha>\beta$ 时极限还依赖 $\alpha,\beta$，但方向不变。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.13　反例与边界：连续型「最优」把病人分给较差组</div>
<p>连续结局越小越好，$\mu_1=0.1,\mu_2=0.2,\sigma_1=1,\sigma_2=2$。算 $r_{\mathrm{opt}}$，说明问题与补救。若结局越大越好，比例方向如何变？</p>
<details><summary>展开答案</summary>
<div><p>越小越好：$r_{\mathrm{opt}}=\sigma_1\sqrt{\mu_2}/(\sigma_2\sqrt{\mu_1})=1\times\sqrt{0.2}/(2\times\sqrt{0.1})=0.707$，即疗法 1（均值 0.1，更好）只分到 $0.707/(1.707)=41.4\%$，更差的疗法 2 反而多分。原因仍是「固定方差 + 最小化总期望」在样本量随比例变化时的非单调性。补救：一旦目标比例把更多人分给较差组，改用 $1:1$（原书建议），或设上下界。</p>
<p>越大越好：$r_{\mathrm{opt}}=\sigma_1\sqrt{\mu_1}/(\sigma_2\sqrt{\mu_2})=0.3162/0.8944=0.354$，此时疗法 1（均值 0.1，较差）分得更少，方向正确。**同一个公式换目标，方向可能翻转**。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.14　数值/代码：双重自适应分配函数</div>
<p>$\rho=0.7$，当前 $x=0.3$。分别取 $\gamma=1$ 与 $\gamma=2$，算 $g(x,\rho)$；解释 $\gamma$ 的作用。</p>
<details><summary>展开答案</summary>
<div><p>$\gamma=1$：</p>
<p>$$g=\frac{0.7(0.7/0.3)}{0.7(0.7/0.3)+0.3(0.3/0.7)}=\frac{1.633}{1.633+0.129}=0.927.$$</p>
<p>$\gamma=2$：</p>
<p>$$g=\frac{0.7(0.7/0.3)^2}{0.7(0.7/0.3)^2+0.3(0.3/0.7)^2}=\frac{3.811}{3.811+0.055}=0.986.$$</p>
<p>$\gamma$ 越大，当前比例离目标越远时拉力越强，分配越接近确定性；$\gamma=0$ 时 $g=\rho$，完全按目标分、完全不看当前比例。R 见 `code/chapter-06.R` 第 6 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.15　数值/代码：Yuan–Yin 的减少比例</div>
<p>$p_1=0.6,p_2=0.4$。用 6.13.2 的公式算 $K=1$ 与 $K=2$ 时适应性分配最多减少的无疗效人数百分比，并解释为什么 $K=2$ 反而更大。</p>
<details><summary>展开答案</summary>
<div><p>先算 $A=p_1(1-p_1)=0.24$，$B=p_2(1-p_2)=0.24$，$\sqrt{p_1}(1-p_1)=0.7746\times0.4=0.3098$，$\sqrt{p_2}(1-p_2)=0.6325\times0.6=0.3795$，分子平方 $(0.3098+0.3795)^2=0.4751$。</p>
<p>$K=1$：$n_{\mathrm{FR}}\propto(0.4+0.6)(0.24+0.24)=0.48$，减少 $1-0.4751/0.48=1.02\%$。</p>
<p>$K=2$：$n_{\mathrm{FR}}\propto(1/2)(2\times0.4+0.6)(0.24+2\times0.24)=0.5\times1.4\times0.72=0.504$，减少 $1-0.4751/0.504=5.72\%$。</p>
<p>**为什么 $K=2$ 反而更大**：$K=2$ 把 $2/3$ 分给试验组，但总样本量也增加（不等分配损失效率）；在「固定方差/功效」的比较基准下，固定 $2:1$ 的非响应人数反而更多，适应性可改进的空间更大。公式比较的是**同一方差/功效**下的非响应人数，不是「固定总人数」。因此不能把「$K$ 越大」直接等同于「固定分配越好」或「适应性收益越小」；原书图 6.7 的 1%–3% 是对 $K=1$（均等随机）与常见疗效差异而言。Korn–Freidlin 建议的 $2:1/3:1$ 是从总样本量、功效与可执行性综合判断，基准不同。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.16　设计判断：三臂罕见病是否用移动参照</div>
<p>三臂、$n=100$、$p=(0.1,0.3,0.6)$、罕见病。表 6.3 显示移动参照分到 $5.5/13.3/81.3$。采用前至少检查哪四件事？</p>
<details><summary>展开答案</summary>
<div><p>① **最低分配比例**：后两组只有 5–13 人，若还要做组间两两比较或估计效应，必须设地板（如每组至少 10%–15%），否则次要分析没有把握。② **终点延迟**：疗效不能立即观测时，移动参照的后验更新会滞后；需生存模型/删失处理（6.12）或改用固定分配。③ **错误率与先验**：探索性可宽松，确证性必须预先模拟 $\alpha$、写清先验与停止规则；移动参照的移除顺序也会影响小样本行为。④ **时间趋势与可执行性**：100 例跨较长入组期，分配漂移可能与预后趋势混杂；多中心能否实时更新随机表也要确认。若这些都能接受，移动参照比固定参照更不受编号影响、给最优组更多病人；否则固定 $1:1$ 或固定 $2:1$ 更稳。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 简单随机化 | simple randomization | 每人固定概率 $1/2$，不可预测 |
| 区组/分层随机化 | permuted block / stratified randomization | 区内平衡人数；按预后因子分层后区组化 |
| 协变量自适应随机化 | covariate-adaptive randomization | 按累积协变量不平衡动态分配 |
| 最小化法 | minimization | 最小化加权组间协变量差 |
| 偏币设计（含 Efron） | biased coin design (Efron) | 向人少的一组倾斜，常用 $p=2/3$ |
| 随机游走 | random walk | 组人数差的随机过程 |
| 优者首选 | play-the-winner | 成功则更可能继续用该组 |
| 随机化优者首选 | randomized play-the-winner (RPW) | Wei–Durham urn 模型 |
| 瓮模型 | urn model | 抽球决定分组，按响应加球 |
| 劣者淘汰 | drop-the-loser | 表现差的组降权或剔除 |
| Neyman 分配 | Neyman allocation | $n_1/n_2=\sigma_1/\sigma_2$，最小化均值差方差 |
| 最优分配 | optimal allocation | 按某目标函数最优的比例 |
| 双重自适应 | doubly adaptive biased coin | 同时纠偏 + 逼近数据驱动的目标比例 |
| 贝叶斯适应性随机化 | Bayesian adaptive randomization | 按后验概率分配 |
| 固定/移动参照 | fixed / moving reference | 与固定历史对照比；与试验内部对照后验比 |
| 疗效-毒性权衡 | efficacy-toxicity trade-off | 用 $p_{E,k}/p_{T,k}$ 综合两类结局 |
| Probit 模型 | probit model | 毒性概率 $\Phi(\alpha+\beta d)$ |
| 边际生存函数 | marginal survival function | 对随机效应积分后的 $S_k(t)$ |
| 疗效指标 | efficacy index | $p_{E,k}=(1/\tau)S_k(\tau)\int_0^\tau S_k(t)dt$ |
| 分配概率下限 | allocation probability bound | 防某组概率归零 |
| burn-in | burn-in | 初期固定 $1:1$ 再开始自适应 |
| 时间趋势 | time trend | 入组期病人特征漂移造成的偏倚 |
| 置换检验 | permutation test | 按实际设计重算零分布以保 $\alpha$ |
| 选择偏倚 | selection bias | 分配可预测时重新出现 |
| 分配隐藏 | allocation concealment | 入组前不让研究者知道下一例分组 |
| 随机区组长度 | random block size | 防止最后几例被预测 |
| 动态随机化 | dynamic randomization | 随累积数据调整分配的总称 |
| Taves 最小化法 | Taves minimization | 按协变量不平衡逐例分配 |
| Pocock–Simon 法 | Pocock–Simon method | 最小化法的经典实现 |
| 相对差偏币 | relative-difference biased coin | Wei (1978)，用 $\Delta/n$ 纠偏 |
| 可调整偏币 | adjustable biased coin | Antognini–Giovagnoli，$\gamma$ 控回复力 |
| Zelen 优者首选 | Zelen's play-the-winner | 确定性规则，分配可预测 |
| 延迟响应 | delayed response | 入组时上例结果未观测 |
| O 球 | O ball | 劣者淘汰中的缓冲球，防两组耗尽 |
| 目标分配比例 | target allocation ratio | 双重自适应要逼近的 $\rho$ |
| 伦理最优分配 | ethical optimal allocation | Rosenberger，最少无疗效人数 |
| 统计功效 | statistical power | 正确拒绝 $H_0$ 的概率 |
| 估计精度 | estimation precision | 估计量方差的大小 |
| 移动参照算法 | moving reference algorithm | 逐组剔除、重分剩余概率 |
| Thompson 抽样 | Thompson sampling | 从后验抽样决定分配 |
| 后验分布 | posterior distribution | 数据更新后的参数分布 |
| Beta-Binomial 模型 | Beta-Binomial model | 二分类响应的共轭更新 |
| 先验敏感性 | prior sensitivity | 换先验后结论是否改变 |
| 模拟研究 | simulation study | 用大量虚拟试验评估设计性质 |
| 固定 $K:1$ 分配 | fixed $K:1$ allocation | 试验组 $K/(K+1)$、对照 $1/(K+1)$ |
| 广义 Pólya 瓮 | generalized Pólya urn | RPW 等 urn 的理论框架 |
| 正向事件 | positive event | 越早发生越有利（如完全缓解） |
| 负向事件 | negative event | 越早发生越不利（如死亡、复发） |
| 疗效-毒性比 | efficacy-toxicity ratio | $\lambda_k=p_{E,k}/p_{T,k}$ |
| 限制平均生存时间 | restricted mean survival time | $\int_0^\tau S(t)dt$，用于 $p_{E,k}$ |

## 易错点

1. **把「适应性」当成免费伦理升级**：它必然带来失衡、时间趋势与 $\alpha$ 校正问题（6.13 三问）。
2. **把 Neyman 最优当「通用最优」**：它只优化估计精度，不等于功效最优、更不等于伦理最优（练习 6.8）。
3. **不设分配概率下限 / burn-in**：早期偶然领先让某组被饿死、不可逆（练习 6.4，图 6.4）。
4. **忽略时间趋势**：后期更健康者被更多分到试验组，把趋势伪装成疗效（练习 6.5）。
5. **以为区组随机化没有可预测性**：固定区组大小且盲法破时，最后几名可预测；应随机区组长度。
6. **分层过多**：层数指数增长、稀疏层不完整区组，反损平衡。
7. **把「看协变量」与「看疗效」混为一谈**：6.2–6.5 不看响应，不改变 $\alpha$ 结构；6.6 起才变。
8. **$\gamma$、$\lambda$、上下界事后调**：等于事后改规则（第 12、13 章同戒）。
9. **适应性设计仍用常规两样本 t 检验**：分配依赖响应，标准误与零分布需按设计校正/置换。
10. **把 RPW 的「接受较优疗法人数」当疗效证据**：它是分配结果，不是因果效应估计。
11. **生存终点按人数而非事件数配 Neyman 比例**：第 4 章 4.3 已说明精度由事件数定。
12. **疗效与毒性独立相加**：两者常相关，宜 Copula/二元模型（第 9 章）。
13. **确证性三期盲目上适应性**：差异小、监管严时固定 $1:1$+分层更稳。
14. **照抄 OCR 公式**：原书 6.9 方差比公式可能缺括号；关键公式回 PDF 核对。
15. **沿用上一本英文书的 urn 规则/数据**：本书 6.x 的规则与符号独立，按原书中文整理核对。
16. **把固定参照的 $1/(K+1)$ 下限当伦理保护**：它是「参照组 $\lambda=0.5$」的副产物，不是设计者主动设的保护；参照选错时它反而让差组长期占资源（6.11.1）。
17. **只看 $\tau$ 时刻的生存概率**：两条曲线可能在 $\tau$ 相交或相等，但曲线下面积完全不同（原书图 6.6）；6.12 的 $p_{E,k}$ 同时用 $S(\tau)$ 与 AUC，就是为了避免这一点。
18. **把 $p_{E,k}/p_{T,k}$ 当固定指标、$\tau$ 事后挑**：$\tau$ 是临床预定的时间参照，换 $\tau$ 可能改变排序；必须方案冻结并做敏感性分析。
19. **把 RPW/drop-the-loser 的极限比当有限样本保证**：$(1-p_B)/(1-p_A)$ 是长期极限；$n=40$ 时波动很大，可能严重失衡（图 6.2）。
20. **忽略 $\alpha=\beta$ 的退化**：此时 RPW 恒为 $1/2$，根本没有「优者首选」；参数必须满足 $\alpha>\beta$ 才有适应性。
21. **把「固定 $K:1$ 更好」当普遍结论**：Korn–Freidlin 说的是两臂、常见差异下适应性优势小；Yuan–Yin 的减少比例对 $K$ 不单调（练习 6.15），多臂筛选又是另一回事。
22. **把 $1:1$ 说成「方差不等的功效最优」**：方差相等时 $1:1$ 才使固定 $n$ 的功效最大；方差不等时 Neyman 才是。$1:1$ 的真正优势是简单、稳健、伦理中性。

## 原书问题记录

| 位置 | 现象 | 处理 |
|---|---|---|
| 6.1 简介（印刷页 110） | HTML 出现两个 6.1 简介标题 | 判定为整理重复；本讲只保留一个，标「待核」 |
| 6.14 小结（印刷页 138–139） | 出现两个 6.14 小结标题 | 同上，标「待核」 |
| 6.7 urn 规则 / 6.9 方差公式 | OCR 可能把分段/根号识别变形、漏括号 | 待核：回 PDF 印刷页 118–126 核对；本讲按标准 RPW 与 Neyman 形式重写并注明 |
| 章内表格（表 6.1、6.3） | 表 6.1 的计数与表 6.3 的模拟均值在文本层可提取；图 6.5–6.7 为位图，坐标不可靠 | 表 6.1、6.3 按文本层整理并标印刷页（116、132）；图 6.5–6.7 只作定性引用，不编造坐标 |

> 说明：以上「待核」项在对应精读时回 PDF 核实；核实前不当作定论。

## 复现记录

- 环境：R 4.6.0（2026-04-24），只用基础包；固定种子 `20261206`。
- 脚本：`code/chapter-06.R`。
- 复算内容：① 简单随机 D_n 的标准差与模拟分位数（图 6.1、练习 6.6）；② 偏币与区组的最终不平衡（图 6.1）；③ RPW urn 的分配比例、200 次平均比例与接受较优疗法人数（图 6.2）；④ Neyman 比例与精度收益（图 6.3、练习 6.7）；⑤ 贝叶斯分配的 gamma 映射（图 6.4）；⑥ 表 6.1 的 G_A/G_B 与加权敏感性；⑦ RPW 罐子概率与极限比；⑧ 二分类/连续/生存的最优分配；⑨ 双重自适应 g(x,rho)；⑩ Yuan–Yin 最大减少比例（练习 6.15）；⑪ 固定参照 vs 移动参照的 200 次自写模拟（表 6.3 的定性核对，非原书 1000 次复刻）。
- 实际运行（2026-11-07，命令 `/usr/bin/time -p Rscript code/chapter-06.R`）：

```text
R: R version 4.6.0 (2026-04-24) 

[1] 简单随机化 D_n = N1-N0，n=60
理论 sd = sqrt(60) = 7.746  模拟 sd = 7.814 
|D| 的 95% 分位数 = 16 

[2] 单次轨迹最终不平衡（同一批随机流，示意）
简单 = -8  区组(4) = 0  偏币(p=0.67) = 2 
偏币回复力 D>0 时 E(增量) = 1-2p = -0.34 
偏币 p=0.95 时 E(增量) = -0.9 （更贴 0，但更可预测）

[3] RPW urn，n=200
p1=0.6,p0=0.3 : n1 116  n0 84  prop 0.58  succ 83 
p1=p0=0.3     : n1 121  n0 79  prop 0.605  succ 79 
p1=0.9,p0=0.1 : n1 166  n0 34  prop 0.83  succ 153 
200 次重复的平均 prop：p1=0.6,p0=0.3 -> 0.63 ；p1=p0=0.3 -> 0.498 
（两率相等时平均比例应近 0.5；单次 n=200 波动可很大）

[4] Neyman 分配
sigma=10,10: f*=0.5 n1=100 varN=2 var(1:1)=2 缩小=0%
sigma=30,10: f*=0.75 n1=150 varN=8 var(1:1)=10 缩小=20%
二分类 p1=0.6,p0=0.3 的 Neyman 比例 = 0.5167 （几乎 1:1）

[5] 贝叶斯适应性分配（Beta 后验正态近似）
试验13/20, 对照8/20: P(p1>p0)=0.9435 pi(g=1)=0.9435 pi(g=5)=1 加[0.2,0.8]下界(g=5)=0.8
试验19/20, 对照1/20: P(p1>p0)=1 pi(g=1)=1 pi(g=5)=1 加[0.2,0.8]下界(g=5)=0.8
试验10/20, 对照10/20: P(p1>p0)=0.5 pi(g=1)=0.5 pi(g=5)=0.5 加[0.2,0.8]下界(g=5)=0.5

[6] 最小化法：第 41 人（男性、黑人、II 期）
分配前 G = 6 
分到 A：3 + 0 + 2 = 5 
分到 B：1 + 2 + 4 = 7 
p(A)=0.75, p(B)=0.25；若分期权重 w=2，则 G_A=7 G_B=11

[7] RPW 罐子概率：n=1, alpha=2, beta=1
成功后的 P(A) = 0.6  失败后的 P(A) = 0.4 
beta=0 时极限比 (1-pB)/(1-pA)：pA=0.6,pB=0.3 -> 1.75 （A 组约占 63.64 %）

[8] 最优分配比例
二分类 Neyman p1=0.5,p2=0.6: r= 1.0206  组1占比= 0.5051 
伦理最优 p1=0.6,p2=0.4: r= 1.2247  组1占比= 0.5505 
伦理最优 p1=0.7,p2=0.2: r= 1.8708  组1占比= 0.6517 
连续型 越小越好 mu1=0.1,mu2=0.2,sd=1,2: r= 0.7071 
连续型 越大越好 同参数: r= 0.3536 
生存式(6.7) r= 0.6124  式(6.9) r= 2.4495  式(6.10,c=1) r= 0.5976 

[9] 双重自适应 rho=0.7
x=0.3 gamma=1:0.927 gamma=2:0.9857
x=0.5 gamma=1:0.8448 gamma=2:0.927
x=0.7 gamma=1:0.7 gamma=2:0.7
x=0.9 gamma=1:0.3769 gamma=2:0.1356

[10] Yuan-Yin 最大减少比例
p1=0.6,p2=0.4,K=1: 1.01%   p1=0.8,p2=0.4: 2.57%
p1=0.6,p2=0.4,K=2: 5.72%   p1=0.8,p2=0.4: 2.57%
p1=0.6,p2=0.4,K=3: 17.51%   p1=0.8,p2=0.4: 11.43%

[11] 三臂 n=100, p=(0.1,0.3,0.6)，200 次自写模拟（非原书表 6.3）
固定参照（组1为参照）: 22.9 34.7 42.5 
移动参照            : 7.4 13.5 79.1 

完成。
real 1.84
user 1.79
sys 0.03
```

- 说明：第 11 节是本教程自写模拟，用于核对表 6.3 的**方向**（固定参照给最优组约 42.5 人、移动参照约 79.1 人），不是对原书 1000 次模拟的逐格复刻；原书表 6.3 数值按文本层整理并标印刷页 132。
- 未执行：无。脚本退出码 0；上方 `real` 行为实际耗时。

## 复习清单

- [ ] 我能说出随机化的三个目的，与适应性牺牲了什么。
- [ ] 我能区分简单/区组/分层/协变量自适应各修的问题。
- [ ] 我知道前四种不看疗效，不改变 $\alpha$ 结构。
- [ ] 我能写出偏币分配概率并解释回复力。
- [ ] 我能区分优者首选的非随机与随机版本。
- [ ] 我能推导 Neyman 分配并给二分类/连续/生存三种推广。
- [ ] 我知道「精度/功效/伦理」三个最优不可混。
- [ ] 我能写出贝叶斯适应性分配的后验概率映射。
- [ ] 我能说明固定参照与移动参照的差别。
- [ ] 我知道 $\gamma$、上下界、burn-in 三件套防什么。
- [ ] 我能解释双重自适应同时盯哪两个目标。
- [ ] 我能说出疗效-毒性权衡里 $\lambda$ 该由谁、何时定。
- [ ] 我能列出适应性对 $\alpha$、偏倚、功效的三个影响及补救。
- [ ] 我能用时间趋势的反例说明为什么要同期对照。
- [ ] 我能为探索性二期/确证性三期各选固定或适应性并说代价。
- [ ] 我能复现 `code/chapter-06.R` 的不平衡、RPW、Neyman 数值。
- [ ] 我能把 `pagemark p.N` 换算成印刷页（减 14）。
- [ ] 我知道本章哪些内容是「教学补充」而非原书正文。
- [ ] 我能用表 6.1 算 $G_A=5$、$G_B=7$，并说明为什么 $p(A)=0.75$。
- [ ] 我能写出 RPW 罐子更新后的两个概率 $(n+\alpha)/(2n+\alpha+\beta)$ 与 $(n+\beta)/(2n+\alpha+\beta)$。
- [ ] 我能解释 $\alpha=\beta$ 与 $\alpha=1,\beta=0,n=0$ 两个极端。
- [ ] 我能推导 $\beta=0$ 时 RPW 的极限比 $(1-p_B)/(1-p_A)$。
- [ ] 我能说出 drop-the-loser 中 O 球的两个作用。
- [ ] 我能用 $p_1=0.5,p_2=0.6$ 说明 Neyman 会把更多人分给较差组。
- [ ] 我能写出连续型「越小越好」「越大越好」两个 $r_{\mathrm{opt}}$ 并说明方向翻转。
- [ ] 我能写出生存型式 (6.7) 与 (6.9)，并解释为什么参数化会改变分配方向。
- [ ] 我能写出 $g(x,\rho)$ 并算 $x=0.3,\rho=0.7,\gamma=1$ 时的 0.927。
- [ ] 我能解释 $\gamma_n=n/(2N)$ 如何让早期自动趋向 $1:1$。
- [ ] 我能从表 6.3 说出移动参照「不受编号影响」与「最优组约 81 人」两个结论。
- [ ] 我能写出 $p_{E,k}=(1/\tau)S_k(\tau)\int_0^\tau S_k(t)dt$，并说明为什么不能只看 $S(\tau)$。
- [ ] 我能复述 Korn–Freidlin 与 Yuan–Yin 的「两臂优势仅约 1%–3%」。
- [ ] 我能按 6.15 的十条清单为一个具体试验选分配机制。

## 延伸阅读

- **Rosenberger & Lachin (2002), _Randomization in Clinical Trials: Theory and Practice_**：urn 模型与适应性随机化的标准参考，适合补齐本章的极限理论。
- **Hu & Rosenberger (2006), _The Theory of Response-Adaptive Randomization in Clinical Trials_**：双重自适应、广义 Pólya 瓮的渐近性质；本章 6.10 的进阶。
- **Korn & Freidlin (2011)**：两臂试验中固定 vs 适应性的模拟比较，是 6.13.1「优势微乎其微」的来源。
- **Berry (2011)**：对 Korn–Freidlin 的评论，强调多臂试验中适应性更有价值。
- **Yuan & Yin (2011c)**：本章 6.13.2 的无疗效人数上限公式与图 6.7 的来源。
- **Thall & Wathen (2007)**：$\gamma_n=n/(2N)$ 与「适应性是均等随机和专家偏好之间的折中」的观点。
- **Wei (1978); Wei & Durham (1978)**：相对差偏币与随机优者首选的原始论文。
- **Zelen (1969)**：非随机化优者首选；**Eisele (1994)**：双重自适应偏币。
- **Zhang & Rosenberger (2007)**：指数/Weibull 生存模型下的最优分配，式 (6.7)–(6.9) 的来源。
- **Biswas & Mandal (2004)**：基于 Probit 阈值的最优分配。
- **Shao, Yu & Zhong (2010)**：协变量自适应试验的联合建模与 Bootstrap 推断，回应 6.5 末尾的「t 检验偏保守」。
- 原书 6.14 的参考文献（印刷页 139–140）按主题分为：urn 模型、贝叶斯 Bandit、生存终点、疗效-毒性联合模型；可按需要选读。

> **下一讲**：[第 7 章　一期临床试验设计的统计方法](07-phase1-dose-finding.html) —— 适应性分配解决「谁进哪组」，一期则要解决「给多少剂量」：从 3+3 规则到 CRM、BOIN/ROI，把第 2 章的后验真正用到病人身上。
