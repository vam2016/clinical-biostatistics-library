# 第 6 章　确证性 Ⅲ 期试验的样本量重新估计：两种试验治疗与对照

> 第 5 章是「两个剂量对**一个**对照」，用两阶段 p 值组合；这一章把问题推到更接近真实开发场景的位置：**两个试验治疗（常见是高剂量与低剂量）对同一个对照，最多两个终点**。难点不在「怎么加样本量」，而在「加谁、按什么规则加、加完之后多重性怎么算」。作者 Kowalewski 与 Koch 把 Mehta–Pocock 的希望区方法扩展成四种确证性范式，并用苏沃雷生（suvorexant）项目的历史数据做 10,000 次模拟。
>
> 作者：Elaine K. Kowalewski、Gary G. Koch（印刷 68–94；附录 6.5 印刷 87–92）。

## 学习目标

学完这一讲，你应该能：

1. 说出苏沃雷生项目的两项 Ⅲ 期试验、两个剂量与两个主要睡眠终点；
2. 解释「低剂量可能疗效稍逊、但耐受性更好」为什么值得用 SSR 保功效；
3. 写出两阶段 SSR 的样本量公式 (1)、(2)，以及 CP 公式 (3)；
4. 说出方法 1（信息分数加权）与方法 2（混合/实际信息分数）的权重差异；
5. 说出四种确证性范式：单一主要终点、共同主要终点、双主要终点、主要+关键次要终点；
6. 说出每种范式的「成功」定义与多重性程序（Hochberg、PA 并联门控）；
7. 复述表 6.2 的 3×3 决策规则，并解释「高于/区间内/低于」；
8. 说出共同主要终点的规则 1 与规则 2 的差别；
9. 说出双主要终点为什么 CP 用单侧 0.00625，而最终检验用 0.0125/0.00625；
10. 说出主要+关键次要终点的串行/并联门控逻辑；
11. 说出模拟设定：N=600、1:1:1、r=0.5、N+=0.5N、δ=0.7/0.85；
12. 说出 Ⅰ 类错误模拟的抽样误差范围，以及表 6.6 的例外；
13. 说出方法 1/方法 2 与固定试验的功效对比，以及规则 1/规则 2 的差异；
14. 说出平均样本量增加与功效增益的交换关系；
15. 说出附录 6.5 的 d1、f、g、b 与 p 值构造；
16. 说出苏沃雷生效应量、SD 45/55、WASO 反号与 rho=0 的来源；
17. 说出本章方法的适用边界与监管沟通要点。

## 先修检查

| 概念 | 一句话回顾 | 本讲用在哪里 |
|---|---|---|
| 条件检验效能 | 给定期中结果、假定期中效应为真的最终功效 | 是否增加样本量 |
| 希望区 | CP 太低或太高都不加，只有中间区间加 | 核心决策 |
| 两阶段组合 | 期中前后 p 值/Z 值加权合并 | 方法 1/2 |
| 信息分数 | 期中信息占最终信息的比例 | 权重 r、N+ |
| Hochberg | 多假设的逐步下降检验 | 单一/共同主要终点 |
| 并联门控 | 一个通道成功后把 alpha 结转给另一通道 | 双主要/主要+次要 |
| 共同主要终点 | 一个剂量必须两个终点都成功 | 规则 1/2 |
| 双主要终点 | 任一剂量任一终点成功即可 | PA 门控 |
| 关键次要终点 | 主要成功后才有确证性 | 串行门控 |
| 标准化效应 | 效应除以标准差 | Δ、f |
| 多元正态 | 多终点/多剂量的联合分布 | 模拟与附录 |
| 协方差/相关 | 终点间、剂量间的关联 | rho、Sigma |

## 6.1　苏沃雷生项目：低剂量为什么需要救

苏沃雷生是食欲素受体拮抗剂，用于失眠（印刷 70）。开发项目包含两项 Ⅲ 期试验（Sun et al., 2018）：

- 随机、双盲、安慰剂对照、平行组、3 个月；
- 人群：18–64 岁非老年与 ≥65 岁老年失眠患者；
- 两个剂量：40/30 mg（非老年/老年）与 20/15 mg；
- 主要关注 40/30 mg；
- 2 周单盲安慰剂导入，随后 3 个月三臂治疗；
- 电子睡眠日记（e-diary）主观指标；约 75% 患者做整夜多导睡眠图（PSG）；
- 试验 1 随机化比 3:2:3（高剂量:低剂量:安慰剂）；试验 2 的 Q 队列 1:1:1、PQ 队列 2:1:2。

### 6.1.1　终点

主要疗效终点是 40/30 mg 组在**第 1 个月与第 3 个月**、睡眠维持与睡眠起始的**主观与客观**指标相对基线的变化（印刷 70）：

- 睡眠维持：主观总睡眠时间 sTST（分钟）；客观 WASO（持续睡眠起始后的觉醒时间）；
- 睡眠起始：主观 sTSO（分钟）；客观 LPS（持续睡眠起始潜伏期）；
- 多重性：第 1 个月先于第 3 个月；
- 40/30 mg 的次要终点：第 1 周主观、第 1 夜客观；
- 20/15 mg 的终点：试验 1 为次要、试验 2 为探索性。

### 6.1.2　监管结果与功效缺口

FDA 于 2014 年 8 月批准苏沃雷生的较低剂量 5、10、15、20 mg，尽管两项 Ⅲ 期都没有在强控制 I 类错误和/或充分功效下正式评价 20/15 mg 对睡眠起始与睡眠维持的疗效（印刷 70）。20/15 mg 的样本量小于 40/30 mg（试验 1：254 vs 383；试验 2：239 vs 387）。作者引 Herring et al. (2016)：每项试验对 40/30 mg 所有主要睡眠维持终点约有 91% 功效，对睡眠起始终点约 62% 功效；低剂量因样本量更小，功效更低。

**这就是本章的动机**：低剂量可能疗效稍逊但耐受性更好，若试验只按高剂量设计，低剂量往往没有足够功效；希望区 SSR 可以在期中发现低剂量「有希望但不够强」时，给低剂量与安慰剂加样本量，而不必给高剂量加。

### 6.1.3　为什么用苏沃雷生数据

作者用已发表的试验 1/试验 2 结果估计未来试验的效应量与协方差结构（印刷 71）。本章只考虑 sTST 与 WASO 两个睡眠维持指标，把 40/30 mg 称为高剂量、20/15 mg 称为低剂量。附录 6.5.3 详述效应估计；这些值用于 6.3 的模拟。

## 6.2　方法：两阶段、两个剂量、最多两个终点

### 6.2.1　记号

设（印刷 71）：

- $h=1,2$：期中之前、期中之后两个时期；
- $i=1,2$：终点，1=sTST，2=WASO；
- $j=0,1,2$：治疗组，0=安慰剂，1=低剂量，2=高剂量；
- $r$：期中信息分数（按最初计划样本量所占比例）；
- $N$：最初计划总样本量；
- $n_{ij}=s_i t_j N$：第 i 个终点、第 j 组最初计划样本量；
- $t_j$：第 j 组样本量比例；本案例三组等分，$t=(1/3,1/3,1/3)$；
- $s_i$：第 i 个终点样本量比例；sTST 全部患者 $s_1=1$，WASO 约 75% 患者 $s_2=0.75$；
- $N_+$：总潜在样本量增加。

### 6.2.2　样本量公式

若第 j 个剂量（以及安慰剂）决定增加，则第 2 期该组样本量为（式 (1)）：

$$
n_{2ij+}=(1-r)n_{ij}+u_j s_i t_j N_+ = n_{2ij}+u_j s_i t_j N_+,
$$

总样本量为（式 (2)）：

$$
n_{*ij+}=n_{1ij}+n_{2ij+}=n_{ij}+u_j s_i t_j N_+.
$$

其中 $u_j=1$ 表示第 j 个剂量增加，$u_j=0$ 表示不增加。**关键**：只要某个剂量增加，**安慰剂组也跟着增加**；不是只加试验组。

### 6.2.3　条件检验效能

对第 i 个终点、第 j 个治疗比较（低剂量 vs 安慰剂 j=1，高剂量 vs 安慰剂 j=2），期中条件检验效能为（附录式 (3)）：

$$
\mathrm{CP}_{Iij}
=\Phi\!\left\{
\left(\sqrt{\frac{r}{1-r}}+\sqrt{\frac{1-r}{r}}\right) f_{Iij}
-\frac{Z_{1-\alpha}}{\sqrt{1-r}}
\right\},
$$

其中 $f_{Iij}$ 是期中标准化治疗差值：

$$
f_{Iij}=\frac{d_{1ij}}{\sigma_i\sqrt{1/n_{1i0}+1/n_{1ij}}},\qquad
d_{1ij}=\bar Y_{1ij}-\bar Y_{1i0}.
$$

直观：$f$ 越大、$r$ 越大、alpha 越松，CP 越高；$r$ 太大时 $\sqrt{(1-r)/r}$ 项变小，但 $1/\sqrt{1-r}$ 变大，二者共同决定曲线。

### 6.2.4　两种加权方法

期中之后，用两阶段治疗差值加权得到检验统计量。作者比较两种方法（印刷 72–73）：

**方法 1：信息分数加权（Cui et al., 1999）**

$$
w_1=w_2=r.
$$

不论是否增加样本量，两个剂量都用同一个 $r$。

**方法 2：混合方法（按实际增加情况取权重）**

- 若两个剂量都不增加：$w_1=w_2=r$；
- 若只高剂量增加（$u_1=0,u_2=1$）：$w_1=r,\ w_2=\dfrac{rN}{N+N_+}$；
- 若只低剂量增加（$u_1=1,u_2=0$）：$w_1=\dfrac{rN}{N+N_+},\ w_2=r$；
- 若两个都增加：$w_1=w_2=\dfrac{rN}{N+N_+}$。

式 (7) 给出简化：

$$
\frac{n_{1ij}}{n_{1ij}+n_{2ij+}}
=\frac{rN}{N+u_jN_+}.
$$

**读法**：方法 2 让「没有增加」的剂量保持第 1 期权重 $r$；让「增加了」的剂量把第 1 期权重稀释到 $rN/(N+N_+)$。方法 1 则始终 0.5/0.5，不随增加调整。两者都有效；模拟显示功效相近，方法 1 在「两个剂量都拒绝」时略高（印刷 91）。

### 6.2.5　检验统计量与 p 值

对第 i 个终点、第 j 个剂量，令（附录式 (8)、(9)）：

$$
g_{ij}=w_jd_{1ij}+(1-w_j)d_{2ij}^{*},\qquad
b_{ij}=\frac{g_{ij}}{\sqrt{v_{g_{ij}}}},\qquad
p_{ij}=1-\Phi(b_{ij}).
$$

其中 $d_{2ij}^{*}$ 是第 2 期的治疗差值，$v_{g_{ij}}=w_j^2v_{1ij}+(1-w_j)^2v_{2ij}$。在原假设下，$b_{ij}$ 近似标准正态；模拟可评估其分布。

## 6.3　模拟：四种确证性范式

### 6.3.1　模拟设定

表 6.1 的设定（印刷 84）：

| 参数 | 取值 |
|---|---|
| 随机化比例 $t$ | (1/3, 1/3, 1/3) |
| 总样本量 $N$ | 600 |
| 信息分数 $r$ | 0.5 |
| 总样本量增加 $N_+$ | 0.5N = 300 |
| 高剂量 sTST 标准化效应 $\tilde\Delta_{12}$ | 1/3、2/5 |
| 高剂量 WASO 标准化效应 $\tilde\Delta_{22}$ | 1/2 |
| 低剂量效应占高剂量比例 $\delta$ | 0.7、0.85 |

所有模拟用单侧 $\alpha=0.025$ 作为总 I 类错误；10,000 次重复；希望区为 **0.30–0.80**（印刷 84–85）。固定试验作为对照：无论期中结果如何，第 2 期都不增加，但用信息分数加权合并两期。

**样本量算术**：N=600、三组等分 → 200/组；r=0.5 → 期中 100/组；不增加时第 2 期 100/组；增加 N+=300 → 每组 +100，最终 300/组、总 900。

### 6.3.2　单一主要终点

只有一个终点 sTST、两个剂量。定义（印刷 85）：

$$
u_j=I(0.30\le \mathrm{CP}_{I1j}\le 0.80),\qquad
u_0=\max(u_1,u_2).
$$

若至少一个剂量的 CP 落在希望区，则对该剂量与安慰剂增加样本量。CP 用单侧 $\alpha=0.0125$ 计算；最终两个剂量的 p 值用 Hochberg（1988）在单侧 0.025 下强控制 I 类错误（图 6.1）。

**Hochberg 的直觉**：两个剂量中较大的 p 值若小于 0.025，则两个都拒绝；否则用 0.0125 检验较小的 p 值。它比固定序列更宽松，但仍在 0.025 下控制 FWER。

### 6.3.3　共同主要终点

两个终点 sTST 与 WASO，**一个剂量要整体成功，必须两个终点都拒绝**（印刷 85–86）。有两条增加规则：

**规则 1**：两个终点各自 CP 落在希望区，或一个终点高于 0.80、另一个落在希望区，则对该剂量增加。形式化：

$$
q_{ij}=I(0.30\le \mathrm{CP}_{Iij}\le0.80),\quad
r_{ij}=I(\mathrm{CP}_{Iij}>0.80),
$$

$$
u_j=(q_{1j}\cap q_{2j})\cup(r_{1j}\cap q_{2j})\cup(r_{2j}\cap q_{1j}),\qquad
u_0=\max(u_1,u_2).
$$

**规则 2**：两个终点 CP 的**乘积**落在希望区：

$$
u_j=I(0.30\le \mathrm{CP}_{I1j}\mathrm{CP}_{I2j}\le0.80).
$$

最终多重性用 Hochberg（图 6.2），在每个剂量内对两个终点、以及两个剂量之间控制单侧 0.025。

### 6.3.4　双主要终点

两个终点都是「主要」，但**只要任一剂量在任一终点成功，试验即成功**；不要求两个终点都成功（印刷 86–87）。这更接近「至少一个获益信号」的开发目标。

CP 用单侧 **$\alpha=0.00625$** 计算（图 6.3 的 PA 门控中最严的水平）。增加规则：

$$
q_{ij}=I(0.30\le \mathrm{CP}_{Iij}\le0.80),\quad
r_{ij}=I(\mathrm{CP}_{Iij}<0.30),
$$

$$
u_j=(q_{1j}\cap q_{2j})\cup(q_{1j}\cap r_{2j})\cup(r_{1j}\cap q_{2j}),\qquad
u_0=\max(u_1,u_2).
$$

即：两个都落在希望区，或一个在希望区、另一个低于 0.30，才增加。**高于 0.80 不增加**（已经足够好），两个都低于 0.30 也不增加（无望）。

最终用 Sun et al. (2018) 的 **PA（parallel gatekeeping，并联门控）**：

- 每个剂量、两个终点在单侧 0.0125 下用 Hochberg；
- 若某剂量两个终点 p 都 <0.0125，则单侧 0.0125 结转给另一剂量；
- 若某剂量一个终点 p<0.00625、另一个 p>0.0125，可就该终点判成功，但 0.0125 不能结转。

### 6.3.5　主要终点 + 关键次要终点

主要终点 sTST，关键次要终点 WASO；**主要终点成功是次要终点确证的前提**（印刷 87–88）。增加规则：

$$
q_{ij}=I(0.30\le \mathrm{CP}_{Iij}\le0.80),\quad
r_{ij}=I(\mathrm{CP}_{Iij}>0.80),
$$

$$
u_j=q_{1j}\cup(r_{1j}\cap q_{2j}),\qquad
u_0=\max(u_1,u_2).
$$

即：主要终点在希望区，或主要终点高于 0.80 且次要终点在希望区，则增加。

最终门控（图 6.4）：

- 每剂量主要终点 sTST 在单侧 0.0125 下检验；
- 若 p<0.0125，该剂量 WASO 在单侧 0.0125 下检验；
- 若 WASO p<0.0125，单侧 0.0125 结转给另一剂量。

### 6.3.6　表 6.2：3×3 决策表

把「高于 0.80」「区间内 0.30–0.80」「低于 0.30」两两组合，得到表 6.2（印刷 85 图/表）：

| sTST \ WASO | 高于 | 区间内 | 低于 |
|---|---|---|---|
| 高于 | 否 / 可能 / 否 / 否 | 是 / 很可能 / 否 / 是 | 否 / 否 / 否 / 否 |
| 区间内 | 是 / 很可能 / 否 / 是 | 是 / 可能 / 是 / 是 | 否 / 否 / 是 / 是 |
| 低于 | 否 / 否 / 否 / 否 | 否 / 否 / 是 / 否 | 否 / 否 / 否 / 否 |

每格四个值依次是：**共同主要规则 1 / 共同主要规则 2 / 双主要 / 主要+关键次要**。读法：

- 共同主要规则 1：只要一个「区间内」即可（除两个都低于/一个低于一个高于等无效组合）；
- 共同主要规则 2：看乘积是否落在 0.30–0.80，所以写「可能/很可能」；
- 双主要：只有「区间内 + 区间内」或「区间内 + 低于」才增加；「高于 + 区间内」反而不增加（因为至少一个终点已足够好？注意：双主要的目标是任一终点成功，若一个已高于 0.8，另一个在区间内，试验已有很大机会成功，故不增加）；
- 主要+关键次要：主要终点在区间内就增加；主要终点高于 0.8 时，只有次要终点在区间内才增加。

**注意**：这张表是按「终点 × 终点」的 CP 状态定义的，不是按「剂量 × 剂量」；每个剂量单独判断，然后 $u_0=\max(u_1,u_2)$，只要一个剂量需要增加，该剂量与安慰剂就增加。

### 6.3.7　I 类错误结果

表 6.3–6.6 报告四种范式的 I 类错误。作者给出模拟抽样误差界（印刷 89）：

$$
0.025\pm2\sqrt{\frac{0.025\times0.975}{10000}}
=(0.022,0.028).
$$

结果（印刷 89–91）：

- 单一终点、共同主要、双主要：所有方法在合理范围内控制 I 类错误；
- 主要+关键次要：总体控制，但有一个例外——**sTST 高剂量是唯一非原假设终点**时，所有方法出现轻微 I 类错误膨胀；
- 作者如实报告这个例外，没有把它包装成「完全控制」。

### 6.3.8　功效结果

表 6.7–6.10 的核心结论（印刷 91–93）：

1. **方法 1 与方法 2 功效相近**，且都高于固定试验；
2. **规则 1 的功率略高于规则 2**，幅度相近；
3. 给定高剂量效应，**δ 越大（低剂量相对疗效越好），功效越高**；
4. 代价是平均样本量增加：N=600 的固定试验，自适应设计平均约 626–717，取决于范式与场景。

几个具体数字（表 6.7–6.10 选定行）：

| 范式/场景 | 方法 1 | 方法 2 | 固定 | 平均 N |
|---|---|---|---|---|
| 单一终点：Δ11=.233, Δ12=.333 | .683 | .676 | .622 | 691 |
| 单一终点：仅高剂量 .333 | .896 | .895 | .859 | 658 |
| 共同主要：δ=.70，至少一剂量两终点 | .917 | .917 | .879 | 705 |
| 双主要：同终点两剂量，0/0/.35/.50 | .767 | .770 | .701 | 676 |
| 主要+次要：至少一剂量主要终点 | .895 | .895 | .860 | 665 |

**读法**：自适应设计不是「免费」提高功效；它用平均样本量增加（约 10–17%）换 3–8 个百分点的功效，并在低剂量有希望时把资源集中到低剂量。这个交换是否值得，取决于低剂量获批的战略价值。

## 6.4　讨论与结论

作者强调（印刷 93–97）：

- 方法适用于**两种试验方案**，不一定是两个剂量；也可以是同一总剂量的两种给药安排；
- 不假定高剂量一定优于低剂量；方法对称，哪边有希望就帮哪边；
- 期中分别计算两个剂量的 CP，判断有利/希望/不利区；
- 单一终点：至少一个 CP 在希望区 → 增加该剂量与安慰剂；两个都在希望区 → 所有组增加；
- 两个终点：按共同主要/双主要/主要+次要选择规则；
- 方法 1 与方法 2 都控制 I 类错误；方法 1 在「两个剂量都拒绝」时略高；
- 逆方差加权在模拟中与方法 1/2 相近，未报告；
- 苏沃雷生已发表结果使标准化效应量可估计；方法可推广到「一个终点测量比例低于另一个」的设计；
- 最重要的是：**低剂量可能疗效稍逊但安全性更好时，SSR 能让低剂量获得足够功效，从而支持监管批准**；高剂量真实效应小于预期时也同样适用。

### 6.4.1　适用边界

- 这是**希望区方法**，不是任意改样本量；增加幅度 $N_+$ 预先设定；
- CP 假设期中效应为真；期中估计波动大时，CP 不稳定；
- 期中必须非盲，但操作上要保护盲态与完整性（第 5 章的教训同样适用）；
- 多重性程序必须与终点关系匹配；不能把共同主要当双主要，或把关键次要当主要；
- 监管沟通应在试验前进行，尤其是「低剂量加样本量」这种非常规设计。

## 单元 6.5　附录：技术细节

> 这一单元对应印刷 87–92（PDF 98–105）。正文 6.1–6.4 已给出方法直觉；附录回答「公式从哪来、模拟怎么做、效应与相关怎么估」。读附录时抓住三条线：**对比向量 d → 标准化 f → CP → 加权 g → 检验 b**。

### 6.5.1　方法的技术细节

**样本均值与对比向量**（印刷 98）：

设 $\bar Y_{1ij}$ 为第 1 期、终点 i、治疗组 j 的样本均值。根据大样本正态近似：

$$
\bar Y_{1ij}\sim N\left(\mu_{ij},\frac{\sigma_i^2}{n_{1ij}}\right).
$$

令 $\bar Y_1=(\bar Y_{110},\bar Y_{111},\bar Y_{112},\bar Y_{120},\bar Y_{121},\bar Y_{122})'$，对比矩阵

$$
B=\begin{pmatrix}
-1&1&0&0&0&0\\
-1&0&1&0&0&0\\
0&0&0&-1&1&0\\
0&0&0&-1&0&1
\end{pmatrix},
$$

则 $d_1=B\bar Y_1=(d_{111},d_{112},d_{121},d_{122})'$，其中

$$
E[d_{1ij}]=\mu_{ij}-\mu_{i0},\qquad
\mathrm{Var}(d_{1ij})=\sigma_i^2\left(\frac{1}{n_{1i0}}+\frac{1}{n_{1ij}}\right).
$$

**标准化与 CP**（印刷 98–99）：

$$
f_{Iij}=\frac{d_{1ij}}{\sigma_i\sqrt{1/n_{1i0}+1/n_{1ij}}},
$$

代入式 (3) 即得 CP。式 (3) 中的系数可化简为 $1/\sqrt{r(1-r)}$，所以 CP 随 $f$ 增大而增大；$r=0.5$ 时系数为 2。

**协方差结构**（印刷 99–100）：

- $\mathrm{Var}(d_1)$ 是 4×4 矩阵，对角是各组差值方差，非对角包含：
  - 同一终点、两个剂量共享安慰剂造成的正协方差；
  - 两个终点之间的相关 $\rho$（同一患者测了两个终点）。
- 第 2 期 $d_2^*$ 的协方差结构类似，但样本量是 $n_{2ij+}$；
- 两期患者独立，所以 $\mathrm{Cov}(d_1,d_2^*)=0$；
- 合并协方差 $\widetilde{\mathrm{Var}}(d^*)$ 是分块对角（式 (6)）。

**加权与检验**（印刷 100–101）：

$$
g_{ij}=w_jd_{1ij}+(1-w_j)d_{2ij}^{*},
$$

$$
b_{ij}=\frac{g_{ij}}{\sqrt{v_{g_{ij}}}},\qquad
p_{ij}=1-\Phi(b_{ij}),
$$

$$
v_{g_{ij}}=w_j^2v_{1ij}+(1-w_j)^2v_{2ij}.
$$

其中 $w_j$ 由方法 1 或方法 2 给出；式 (7) 给出 $n_{1ij}/(n_{1ij}+n_{2ij+})=rN/(N+u_jN_+)$。

**为什么方法 2 的权重随增加变化**：若某剂量增加了样本量，第 1 期只占最终信息的一部分；让 $w_j$ 等于第 1 期实际信息分数，组合统计量在固定设计意义下更有效。方法 1 固定 $r$ 则忽略增加，简单但可能不是最优。

### 6.5.2　模拟的技术细节

模拟流程（印刷 101–102）：

1. 对每个设定组合，生成 10,000 个试验；
2. 第 1 期标准化治疗差值 $\tilde d_1=D_a^{-1}d_1$ 从四元正态抽取，均值 $\tilde\Delta$，协方差 $\Sigma_1$；
3. 用式 (3) 计算每个终点、每个剂量的 CP；alpha 取该范式多重性程序中最严的水平（单一/共同主要/主要+次要 0.0125；双主要 0.00625）；
4. 希望区 0.30–0.80；决定 $u_j$；
5. 第 2 期标准化差值 $\tilde d_2^*$ 从四元正态抽取，均值 $\tilde\Delta$，协方差 $\Sigma_2$（样本量按增加后的 $n_{2ij+}$）；
6. 按方法 1/2 加权，构造 $g_{ij},b_{ij},p_{ij}$；
7. 按各范式的多重性程序判断成功；重复 10,000 次，算 I 类错误/功效/平均样本量。

**简化假设**：附录 6.5.3/6.5.4 估计的跨终点相关绝对值 <0.10，因此模拟中设 $\rho=0$；同终点低/高剂量相关约 0.44，保留在协方差中。$D_a$ 是对角线上 $(\sigma_1,\sigma_1,\sigma_2,\sigma_2)$ 的对角矩阵。

### 6.5.3　治疗效应估计

作者从 Herring et al. (2016) 表 2/3 与 Sun et al. (2018) 表 A1 汇总效应（印刷 102–103）：

- 高剂量 WASO 相对安慰剂变化：约 **−27**；sTST：约 **22**；
- 低剂量约为高剂量的 **85%**：WASO $0.85\times(-27)=-22.95$；sTST $0.85\times22=18.7$；
- 之后把 WASO 反号，使其为正（27 / 22.95），便于解释「越大越好」。

**标准差估计**（表 6.12，印刷 103）：

- 用 Herring et al. 补充材料表 S1 的 95% CI，长度除以 $2\times1.96$ 得 SE；
- 再按 $\sqrt{n}\times SE$ 得 SD；
- 各试验/剂量/终点的 SD 约 42–55；
- 最终取 **WASO SD=45、sTST SD=55** 作为所有剂量的合理值。

标准化效应（印刷 104）：

$$
\tilde\Delta_{\text{sTST,HD}}=22/55=0.40,\quad
\tilde\Delta_{\text{sTST,LD}}=18.7/55=0.34,
$$

$$
\tilde\Delta_{\text{WASO,HD}}=27/45=0.60,\quad
\tilde\Delta_{\text{WASO,LD}}=22.95/45=0.51.
$$

表 6.1 用 1/3、2/5、1/2 等略做变化，以覆盖不确定性。

**分布**（式 (12)–(14)，印刷 93–94）：

式 (12) 先给出原始单位的四元均值向量与协方差结构：

$$
(\text{sTST LD},\text{sTST HD},\text{WASO LD},\text{WASO HD})'
\sim N\big((18.7,22.0,23.0,27.0)',\ \Sigma_{12}\big),
$$

其中 $\Sigma_{12}$ 的对角块含 sTST 方差 $55^2$、WASO 方差 $45^2$（按各组样本量缩放），非对角块含：
同一终点低/高剂量共享安慰剂的协方差、以及同一患者 sTST 与 WASO 的相关 $\rho$。

用 $D_{\tilde a}^{-1}$（对角元 $1/55,1/55,1/45,1/45$）标准化，得式 (13)；再把 $\rho=0$ 代入，得式 (14)：

$$
(\text{sTST LD},\text{sTST HD},\text{WASO LD},\text{WASO HD})'
\sim N\left(
(0.34,0.40,0.51,0.60)',\ 
\begin{bmatrix}S&0\\ 0&S/s_2\end{bmatrix}
\right),
$$

其中

$$
S=\begin{pmatrix}
1/n_1+1/n_0 & 1/n_0\\
1/n_0 & 1/n_2+1/n_0
\end{pmatrix},\qquad s_2=0.75.
$$

$n_0,n_1,n_2$ 分别是安慰剂、低剂量、高剂量的样本量；$s_2$ 是 WASO 的样本量比例。$\rho$ 是同一患者 sTST 与 WASO 的相关；由于估计值绝对值 <0.10，式 (14) 取 $\rho=0$，跨终点块消失。

### 6.5.4　相关系数的推导

Sun et al. (2018) 表 A2 给出 sTST LD、sTST HD、WASO LD、WASO HD 的协方差矩阵（式 (15)，印刷 105）：

$$
\Sigma=\begin{pmatrix}
10.44&4.09&-0.97&-0.38\\
4.09&8.12&-0.38&-0.75\\
-0.97&-0.38&10.37&3.83\\
-0.38&-0.75&3.83&7.59
\end{pmatrix}.
$$

用标准差向量 $a^*=(\sqrt{10.44},\sqrt{8.12},\sqrt{10.37},\sqrt{7.59})'$ 标准化，得相关矩阵（式 (16)）：

$$
D_{a^*}^{-1}\Sigma D_{a^*}^{-1}=
\begin{pmatrix}
1.00&0.44&-0.09&-0.04\\
0.44&1.00&-0.04&-0.10\\
-0.09&-0.04&1.00&0.43\\
-0.04&-0.10&0.43&1.00
\end{pmatrix}.
$$

读法：

- 同终点低/高剂量相关：sTST **0.44**，WASO **0.43**（中等）；
- 跨终点相关绝对值 **<0.10**（弱），因此设 $\rho=0$；
- 这个简化让四元正态协方差矩阵变成块结构，模拟更稳定。

## 图 6.1　希望区：CP 太低或太高都不加

```html
<div class="viz" data-viz id="viz-06-zones">
  <div class="viz-head">
    <p class="viz-title">图 6.1　希望区决策：CP 落在哪一段？</p>
    <p class="viz-sub">本案例希望区为 0.30–0.80。CP 低于 0.30 视为不利（不增加），高于 0.80 视为有利（不增加），只有 0.30–0.80 才按预设幅度 N+=0.5N 增加样本量。滑块改变 CP，标记显示当前位置。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v6-cp">条件检验效能 CP（%）</label>
        <input id="v6-cp" type="range" min="0" max="100" step="1" value="55">
        <span class="ctl-val" id="v6-cp-val">55</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v6-zones" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v6-zones-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--danger)"></span>不利</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>希望区</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>有利</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-06-zones");
    var canvas = document.getElementById("v6-zones");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var cpIn = document.getElementById("v6-cp");
    var cpVal = document.getElementById("v6-cp-val");
    var read = document.getElementById("v6-zones-readout");

    function draw() {
      var cp = +cpIn.value;
      cpVal.textContent = cp;
      var chart = new C.Chart(canvas, {
        height: 240,
        margin: { top: 30, right: 26, bottom: 46, left: 26 },
        xDomain: [0, 100], yDomain: [0, 1], yGrid: false,
        xTickValues: [0, 30, 80, 100], yTickValues: [],
        xLabel: "条件检验效能 CP（%）", yLabel: "",
        xFormat: function (v) { return v.toFixed(0) + "%"; }
      });
      chart.setScales().axes();

      var zones = [
        { x0: 0, x1: 30, color: "var(--danger)", label: "不利：不增加" },
        { x0: 30, x1: 80, color: "var(--series-4)", label: "希望区：增加 N+" },
        { x0: 80, x1: 100, color: "var(--series-3)", label: "有利：不增加" }
      ];
      zones.forEach(function (z) {
        chart.rect(z.x0, 0.25, z.x1 - z.x0, 0.50, {
          color: z.color, opacity: 0.26, stroke: "var(--line)", strokeWidth: 0.8
        });
        chart.text(chart.x((z.x0 + z.x1) / 2), chart.y(0.72), z.label, {
          anchor: "middle", size: 10.5, weight: 700, color: z.color
        });
      });
      chart.vline(cp, { color: "var(--accent)", dash: "3 3" });
      chart.dots([[cp, 0.50]], { color: "var(--accent)", r: 7 });

      var decision;
      if (cp < 30) decision = "CP<30%：不利区，维持计划样本量，不增加。";
      else if (cp <= 80) decision = "30%≤CP≤80%：希望区，按预设幅度增加 N+=0.5N=300（三组各 +100）。";
      else decision = "CP>80%：有利区，维持计划样本量，不增加。";
      read.innerHTML = "CP=<b>" + cp + "%</b>。" + decision +
        "<br>注意：这是单终点、两个剂量的决策；两个终点时还要按表 6.2 的规则组合两个 CP。";
    }
    cpIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

## 图 6.2　四种范式的 3×3 决策地图

```html
<div class="viz" data-viz id="viz-06-rules">
  <div class="viz-head">
    <p class="viz-title">图 6.2　两个终点的增加样本量规则（表 6.2）</p>
    <p class="viz-sub">横轴 sTST 的 CP，纵轴 WASO 的 CP；绿色=增加，灰色=不增加。格子按区间中点着色；滑块读数按实际 CP 计算。共同主要规则 2 用两个 CP 的乘积（0.30–0.80），边界附近可能与格子颜色不同。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v6-design">范式</label>
        <select id="v6-design">
          <option value="co1">共同主要 · 规则 1</option>
          <option value="co2">共同主要 · 规则 2</option>
          <option value="dual">双主要终点</option>
          <option value="prim">主要 + 关键次要</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v6-cp1">sTST CP（%）</label>
        <input id="v6-cp1" type="range" min="0" max="100" step="1" value="55">
        <span class="ctl-val" id="v6-cp1-val">55</span>
      </div>
      <div class="ctl">
        <label for="v6-cp2">WASO CP（%）</label>
        <input id="v6-cp2" type="range" min="0" max="100" step="1" value="55">
        <span class="ctl-val" id="v6-cp2-val">55</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v6-rules" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v6-rules-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>增加</span>
      <span class="item"><span class="swatch" style="background:var(--surface-3)"></span>不增加</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-06-rules");
    var canvas = document.getElementById("v6-rules");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var sel = document.getElementById("v6-design");
    var c1In = document.getElementById("v6-cp1");
    var c2In = document.getElementById("v6-cp2");
    var c1Val = document.getElementById("v6-cp1-val");
    var c2Val = document.getElementById("v6-cp2-val");
    var read = document.getElementById("v6-rules-readout");

    function zone(cp) { return cp < 30 ? "below" : cp <= 80 ? "in" : "above"; }
    function increase(design, cp1, cp2) {
      var z1 = zone(cp1), z2 = zone(cp2);
      if (design === "co1") {
        return (z1 === "in" && z2 === "in") ||
               (z1 === "above" && z2 === "in") ||
               (z1 === "in" && z2 === "above");
      }
      if (design === "co2") {
        var prod = (cp1 / 100) * (cp2 / 100);
        return prod >= 0.30 && prod <= 0.80;
      }
      if (design === "dual") {
        return (z1 === "in" && z2 === "in") ||
               (z1 === "in" && z2 === "below") ||
               (z1 === "below" && z2 === "in");
      }
      // primary + key secondary
      return z1 === "in" || (z1 === "above" && z2 === "in");
    }
    var B = [0, 30, 80, 100];

    function draw() {
      var design = sel.value, cp1 = +c1In.value, cp2 = +c2In.value;
      c1Val.textContent = cp1;
      c2Val.textContent = cp2;
      var inc = increase(design, cp1, cp2);

      var chart = new C.Chart(canvas, {
        height: 380, margin: { top: 18, right: 24, bottom: 56, left: 72 },
        xDomain: [0, 100], yDomain: [0, 100],
        xTickValues: B, yTickValues: B, yGrid: false,
        xLabel: "sTST CP（%）", yLabel: "WASO CP（%）",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales().axes();

      for (var i = 0; i < 3; i++) {
        for (var j = 0; j < 3; j++) {
          var x0 = B[i], x1 = B[i + 1], y0 = B[j], y1 = B[j + 1];
          var mid1 = (x0 + x1) / 2, mid2 = (y0 + y1) / 2;
          var yes = increase(design, mid1, mid2);
          chart.rect(x0, y0, x1 - x0, y1 - y0, {
            color: yes ? "var(--series-3)" : "var(--surface-3)",
            opacity: yes ? 0.26 : 0.20,
            stroke: "var(--line)", strokeWidth: 0.6
          });
          chart.text(chart.x(mid1), chart.y(mid2), yes ? "增" : "不增", {
            anchor: "middle", size: 11, weight: 700,
            color: yes ? "var(--series-3)" : "var(--ink-3)"
          });
        }
      }

      chart.vline(cp1, { color: "var(--accent)", dash: "3 3" });
      chart.hline(cp2, { color: "var(--accent)", dash: "3 3" });
      chart.dots([[cp1, cp2]], { color: "var(--accent)", r: 6 });

      var name = { co1: "共同主要 · 规则 1", co2: "共同主要 · 规则 2", dual: "双主要终点", prim: "主要 + 关键次要" }[design];
      var detail;
      if (design === "co1") detail = "规则 1：两个都区间内，或一个高于 0.80、另一个区间内 → 增加。";
      else if (design === "co2") detail = "规则 2：两个 CP 的乘积落在 0.30–0.80 → 增加；乘积 >0.80 或 <0.30 → 不增加。";
      else if (design === "dual") detail = "双主要：区间内+区间内，或区间内+低于 → 增加；高于+区间内不增加（另一个终点已足够好）。";
      else detail = "主要+次要：主要终点区间内 → 增加；主要终点高于 0.80 时，只有次要终点区间内才增加。";

      read.innerHTML =
        "范式=<b>" + name + "</b>；sTST CP=<b>" + cp1 + "%</b>，" +
        "WASO CP=<b>" + cp2 + "%</b>；两个 CP 乘积=<b>" + ((cp1/100)*(cp2/100)).toFixed(3) + "</b>；" +
        "决策=<b>" + (inc ? "增加该剂量与安慰剂" : "不增加") + "</b>。<br>" + detail;
    }

    sel.addEventListener("change", draw);
    c1In.addEventListener("input", draw);
    c2In.addEventListener("input", draw);
    document.getElementById("viz-06-rules").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

## 图 6.3　四种范式的功效对比

```html
<div class="viz" data-viz id="viz-06-power">
  <div class="viz-head">
    <p class="viz-title">图 6.3　方法 1、方法 2 与固定试验的功效</p>
    <p class="viz-sub">数据转录自表 6.7–6.10 的选定行；共同主要取规则 1 的数值（正文报告规则 1 略高于规则 2）。平均样本量见读数。方法 1 与方法 2 功效相近，且都高于固定试验。切换范式与场景查看不同组合。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v6-pdesign">范式</label>
        <select id="v6-pdesign">
          <option value="single">单一主要终点</option>
          <option value="co">共同主要终点</option>
          <option value="dual">双主要终点</option>
          <option value="prim">主要 + 关键次要</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v6-scenario">场景</label>
        <select id="v6-scenario"></select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v6-power" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v6-power-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>方法 1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>方法 2</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>固定试验</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-06-power");
    var canvas = document.getElementById("v6-power");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var dSel = document.getElementById("v6-pdesign");
    var sSel = document.getElementById("v6-scenario");
    var read = document.getElementById("v6-power-readout");

    var DATA = {
      single: [
        { label: "Δ11=.233, Δ12=.333（两剂量均非空）", p: [0.6830, 0.6762, 0.6222], n: 691.15 },
        { label: "Δ11=.280, Δ12=.400", p: [0.8382, 0.8342, 0.7961], n: 675.78 },
        { label: "仅高剂量 Δ12=.333", p: [0.8956, 0.8953, 0.8590], n: 657.91 }
      ],
      co: [
        { label: "δ=.70：.233/.333/.350/.500（至少一剂量两终点）", p: [0.9171, 0.9171, 0.8793], n: 704.64 },
        { label: "δ=.70：.280/.400/.350/.500", p: [0.9762, 0.9759, 0.9595], n: 699.45 },
        { label: "δ=0：.000/.400/.000/.500", p: [0.9604, 0.9605, 0.9426], n: 644.83 }
      ],
      dual: [
        { label: "同终点两剂量：0/0/.350/.500", p: [0.7672, 0.7700, 0.7007], n: 675.51 },
        { label: ".233/.333/0/0", p: [0.4746, 0.4781, 0.4021], n: 697.20 },
        { label: ".233/.333/.350/.500", p: [0.9259, 0.9287, 0.8893], n: 661.21 }
      ],
      prim: [
        { label: "主要终点至少一剂量：0/.333/0/0", p: [0.8946, 0.8948, 0.8600], n: 664.70 },
        { label: ".233/.333/0/0", p: [0.9245, 0.9245, 0.8896], n: 702.96 },
        { label: ".233/.333/.350/.500", p: [0.9261, 0.9257, 0.8896], n: 716.96 }
      ]
    };

    function fillScenarios() {
      var arr = DATA[dSel.value];
      sSel.innerHTML = "";
      arr.forEach(function (s, i) {
        var o = document.createElement("option");
        o.value = i; o.textContent = s.label;
        sSel.appendChild(o);
      });
      draw();
    }

    function draw() {
      var arr = DATA[dSel.value];
      var s = arr[+sSel.value] || arr[0];
      var vals = s.p;

      var chart = new C.Chart(canvas, {
        height: 340, margin: { top: 28, right: 28, bottom: 58, left: 66 },
        xDomain: [0, 3], yDomain: [0, 1], xTickValues: [], yTicks: 5,
        yFormat: function (v) { return (v * 100).toFixed(0) + "%"; },
        yLabel: "功效（拒绝概率）", xLabel: ""
      });
      chart.setScales().axes();

      var colors = ["var(--series-1)", "var(--series-2)", "var(--line-strong)"];
      var names = ["方法 1", "方法 2", "固定"];
      for (var i = 0; i < 3; i++) {
        chart.rect(i + 0.16, 0, 0.68, vals[i], {
          color: colors[i], opacity: 0.70, stroke: colors[i], strokeWidth: 1
        });
        chart.text(chart.x(i + 0.5), chart.y(vals[i]) - 8, (vals[i] * 100).toFixed(1) + "%", {
          anchor: "middle", size: 11, weight: 700, color: colors[i]
        });
        chart.text(chart.x(i + 0.5), chart.H - chart.m.bottom + 20, names[i], {
          anchor: "middle", size: 11, color: "var(--ink-2)"
        });
      }

      var gain = vals[0] - vals[2];
      read.innerHTML =
        "场景：<b>" + s.label + "</b><br>" +
        "方法 1=<b>" + (vals[0]*100).toFixed(1) + "%</b>；方法 2=<b>" + (vals[1]*100).toFixed(1) + "%</b>；" +
        "固定=<b>" + (vals[2]*100).toFixed(1) + "%</b>。方法 1 相对固定增益 <b>" + (gain*100).toFixed(1) + " 个百分点</b>。" +
        "平均样本量 <b>" + s.n.toFixed(0) + "</b>（计划 600；增加 " + ((s.n-600)/600*100).toFixed(0) + "%）。";
    }

    dSel.addEventListener("change", fillScenarios);
    sSel.addEventListener("change", draw);
    fillScenarios();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

## 案例复盘：苏沃雷生的 SSR 逻辑

把整章压成一条决策链：

1. **问题**：高剂量 40/30 mg 是主要关注，低剂量 20/15 mg 可能疗效稍逊但耐受性更好；两项 Ⅲ 期对低剂量的功效不足。
2. **方法**：期中非盲估计两个剂量在两个终点上的 CP；若落在希望区 0.30–0.80，则按 N+=0.5N 增加该剂量与安慰剂。
3. **范式**：单一终点用 Hochberg；共同主要用规则 1/2 + Hochberg；双主要用 PA 门控；主要+次要用串行/并联门控。
4. **模拟**：N=600、1:1:1、r=0.5、N+=300、10,000 次；δ=0.7/0.85；效应与 SD 来自苏沃雷生历史数据。
5. **结果**：方法 1/2 控制 I 类错误；功效比固定高 3–8 个百分点；平均样本量增加约 10–17%；规则 1 略优于规则 2；δ 越大功效越高。
6. **边界**：CP 假定期中效应为真；增加幅度固定；多重性程序必须与终点关系匹配；监管沟通要提前。

**一句话**：这是「用一点平均样本量，换取低剂量不被功效不足误杀」的设计。它的价值不在数学技巧，而在**把开发决策（高剂量 vs 低剂量）写进了统计规则**。

## 教学补充：共同主要 vs 双主要 vs 主要+次要

| 范式 | 成功定义 | 多重性 | 增加规则核心 |
|---|---|---|---|
| 单一主要 | 一个终点在两个剂量中的至少一个成功 | Hochberg 两剂量 | 任一剂量 CP 在希望区即加 |
| 共同主要 | 一个剂量必须两个终点都成功 | Hochberg 两终点/两剂量 | 规则 1：一个区间内即可；规则 2：乘积在区间内 |
| 双主要 | 任一剂量任一终点成功 | PA 并联门控 | 区间内+区间内，或区间内+低于 |
| 主要+次要 | 主要成功后，同剂量次要成功 | 串行/并联门控 | 主要区间内，或主要高于+次要区间内 |

**易混点**：

- **共同主要**要求「两个终点都赢」，所以两个 CP 都低时绝不加；一个高于、一个区间内时，规则 1 会加（因为另一个还有希望）。
- **双主要**只要「一个终点赢」，所以一个高于、一个区间内时反而不加（已经有一个足够好）；一个区间内、一个低于时加（把低于的那个救回来）。
- **主要+次要**是「主要先赢，次要才有资格」，所以主要低于时绝不加；主要高于、次要区间内时加。

## 练习

<div class="exercise">
<div class="ex-num">练习 6.1　设计算术</div>
<p>N=600、三组等分、r=0.5、N+=0.5N。期中每组多少？不增加时第 2 期每组多少？增加后总样本多少？</p>
<details><summary>展开答案</summary>
<div>
<p>每组 200；期中 r=0.5 → 100/组；不增加时第 2 期 100/组；N+=300 → 每组 +100，最终 300/组、总 <b>900</b>。安慰剂也随剂量组一起增加。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.2　CP 公式</div>
<p>写出附录式 (3) 的 CP 公式，并说明 f、r、alpha 的作用方向。</p>
<details><summary>展开答案</summary>
<div>
<p><b>CP=Φ{(√(r/(1−r))+√((1−r)/r)) f − Z_{1−α}/√(1−r)}</b>。f 越大 CP 越高；r 越大通常 CP 越高（期中信息更多）；alpha 越小 Z_{1−α} 越大，CP 越低。系数可化简为 1/√(r(1−r))。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.3　方法 1 vs 方法 2</div>
<p>两个剂量都增加时，方法 1 与方法 2 的权重分别是多少？为什么方法 2 要改权重？</p>
<details><summary>展开答案</summary>
<div>
<p>方法 1：w1=w2=r=0.5。方法 2：两个都增加时 w1=w2=rN/(N+N+)=0.5×600/900=<b>0.333</b>。方法 2 让权重等于第 1 期实际信息分数；增加后第 1 期只占最终信息 1/3，若仍用 0.5 会高估第 1 期贡献，效率较低。方法 1 简单、固定，模拟中与方法 2 功效相近。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.4　四种范式</div>
<p>用一句话分别说出共同主要、双主要、主要+关键次要的成功定义。</p>
<details><summary>展开答案</summary>
<div>
<p><b>共同主要</b>：一个剂量必须两个终点都拒绝才算成功。<b>双主要</b>：任一剂量在任一终点成功，试验即成功（两个终点都按主要处理，alpha 均分）。<b>主要+关键次要</b>：主要终点成功是次要终点确证的前提；同一剂量主要成功后，次要才检验。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.5　表 6.2 读法</div>
<p>sTST 高于 0.80、WASO 区间内：四种范式分别是否增加？sTST 区间内、WASO 低于呢？</p>
<details><summary>展开答案</summary>
<div>
<p>sTST 高于 / WASO 区间内：共同主要规则 1 <b>是</b>；规则 2 <b>很可能</b>（看乘积）；双主要 <b>否</b>（一个已足够好）；主要+次要 <b>是</b>（主要高于，次要区间内）。<br>sTST 区间内 / WASO 低于：共同主要规则 1 <b>否</b>；规则 2 <b>否</b>；双主要 <b>是</b>（把低于的终点救回来）；主要+次要 <b>是</b>（主要区间内，次要不必看）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.6　规则 1 vs 规则 2</div>
<p>共同主要终点的规则 1 与规则 2 分别用什么信息决定增加？为什么规则 2 写「可能/很可能」？</p>
<details><summary>展开答案</summary>
<div>
<p>规则 1 用两个终点各自的 CP 状态：两个都区间内，或一个高于 0.80、另一个区间内。规则 2 用两个 CP 的<b>乘积</b>：乘积在 0.30–0.80 才增加。表 6.2 的「可能/很可能」是因为乘积是否落在区间取决于具体 CP 值，不能只靠「高于/区间内」的粗分类确定；规则 1 的功率略高于规则 2。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.7　双主要的 alpha</div>
<p>双主要终点为什么 CP 用单侧 0.00625，而最终检验用 0.0125/0.00625？</p>
<details><summary>展开答案</summary>
<div>
<p>双主要用 PA 并联门控：每个剂量两个终点在 0.0125 下 Hochberg；若一个终点 p&lt;0.00625、另一个 p&gt;0.0125，可就该终点判成功但不结转。CP 计算取该程序中最严的水平 0.00625，以保守估计期中功效；最终检验仍按 0.0125/0.00625 的门控规则。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.8　I 类错误</div>
<p>10,000 次模拟、真实单侧 0.025 的 2×SE 范围是多少？表 6.3 首行的三个值是否在范围内？表 6.6 的例外是什么？</p>
<details><summary>展开答案</summary>
<div>
<p>2×SE=2√(0.025×0.975/10000)=<b>0.0031</b>，范围约 (0.0219, 0.0281)。表 6.3 首行 0.0230、0.0227、0.0215 均在范围内。表 6.6 的例外：sTST 高剂量是唯一非原假设终点时，所有方法出现轻微 I 类错误膨胀；作者如实报告。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.9　功效与样本量</p>
<p>单一终点首行：方法 1 比固定试验高多少个百分点？平均样本量增加多少百分比？这个交换说明什么？</p>
<details><summary>展开答案</summary>
<div>
<p>方法 1 .6830 vs 固定 .6222，增益 <b>6.08 个百分点</b>；平均 N 691.15 vs 600，增加 <b>15.2%</b>。说明自适应设计不是免费提高功效：它用约 15% 的平均样本量换取约 6 个百分点的功效，并在低剂量有希望时把资源集中到低剂量。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.10　附录的相关结构</div>
<p>附录式 (16) 中同终点低/高剂量相关约多少？跨终点相关约多少？为什么设 rho=0？</p>
<details><summary>展开答案</summary>
<div>
<p>同终点 LD-HD 相关：sTST <b>0.44</b>、WASO <b>0.43</b>；跨终点相关绝对值 <b>&lt;0.10</b>。因为跨终点相关很弱，设 rho=0 可简化四元正态协方差矩阵，同时保留同终点剂量间的中等相关；模拟更稳定，且与估计值差距很小。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| sample size reestimation (SSR) | 样本量重新估计 | 期中后调整样本量 |
| promising zone | 希望区 | CP 中间区间才增加 |
| conditional power (CP) | 条件检验效能 | 给定期中结果的最终功效 |
| information fraction | 信息分数 | 期中信息占最终比例 |
| information fraction weighting | 信息分数加权 | 方法 1：固定 r |
| mixture method | 混合方法 | 方法 2：按实际增加取权重 |
| co-primary endpoints | 共同主要终点 | 一个剂量必须两个都成功 |
| dual primary endpoints | 双主要终点 | 任一剂量任一终点成功 |
| key secondary endpoint | 关键次要终点 | 主要成功后才检验 |
| Hochberg procedure | Hochberg 程序 | 多假设逐步下降检验 |
| parallel gatekeeping (PA) | 并联门控 | 一个通道成功后结转 alpha |
| serial gatekeeping | 串行门控 | 前一假设成功才进入下一 |
| standardized treatment difference | 标准化治疗差值 | 差值除以 SE/SD |
| contrast matrix | 对比矩阵 | 从均值构造差值 |
| covariance matrix | 协方差矩阵 | 多终点/多剂量联合分布 |
| correlation | 相关 | 终点间/剂量间关联 |
| simulation | 模拟 | 10,000 次重复评估运行特性 |
| Type I error | Ⅰ 类错误 | 假阳性 |
| power | 功效 | 正确拒绝概率 |
| average sample size | 平均样本量 | 自适应设计的期望 N |
| fixed trial | 固定试验 | 不增加样本量的对照 |
| PA gatekeeping | PA 门控 | Sun et al. 的并联门控 |
| MMRM | 混合效应重复测量模型 | 连续终点分析（本案例背景） |

## 易错点

1. **把共同主要当双主要**。共同主要要求一个剂量两个终点都成功；双主要只要任一终点任一剂量成功。
2. **把关键次要当主要**。关键次要必须在主要成功后才有确证性；不能单独拿它的 p 值说事。
3. **双主要 CP 用 0.025**。双主要的 CP 用最严的 0.00625；最终检验用 0.0125/0.00625 的 PA 门控。
4. **方法 2 权重直接取 0.5**。增加后 w=rN/(N+N+)=0.333；不增加才 0.5。
5. **只加试验组、不加安慰剂**。只要某剂量增加，安慰剂组也增加；否则比较的信息比例失衡。
6. **把表 6.2 的「高于/低于」当成剂量**。它是每个剂量内两个终点的 CP 状态。
7. **规则 1 与规则 2 混用**。规则 1 看两个 CP 状态；规则 2 看乘积。
8. **双主要「高于+区间内」增加**。表 6.2 明确是「否」：一个终点已足够好，不需要再救。
9. **把平均样本量当成固定 900**。平均 N 约 626–717；N+=300 是上限，不是每次都加满。
10. **把 I 类错误 0.025 当成精确值**。模拟有抽样误差，范围约 0.022–0.028；个别场景有轻微膨胀（表 6.6）。
11. **把 WASO 的负号直接代入**。附录把 WASO 反号成正；标准化效应用 27/45，不是 −27/45。
12. **把跨终点相关设成 0.44**。0.44/0.43 是同终点 LD-HD 相关；跨终点相关 <0.10，才设 rho=0。
13. **把方法 1 当唯一正确**。方法 1/2 都是有效选择；方法 1 在两个剂量都拒绝时略高。
14. **忽略低剂量战略**。本章的核心是让低剂量获得足够功效；如果只关心高剂量，设计逻辑就变了。

## 原书问题记录

1. **译本页码元信息**：本章文件头标「原书第 79–105 页」，是 PDF 物理页；印刷页是 **68–94**（减 11）。
2. **表 6.2 的「可能/很可能」**：不是二元答案，取决于两个 CP 的乘积；本讲在图 6.2 与正文中明确说明。
3. **表 6.6 的 I 类错误例外**：作者如实报告 sTST 高剂量为唯一非原假设时所有方法轻微膨胀；这不是译本错误，而是原书结果，读者不应把「所有方法都控制」当成绝对。
4. **表 6.11 的「Average Estimate」列与行标签交叉**：按行取两次试验的算术平均，LD 两行为 (19.6+26.3)/2=22.95，HD 两行为 (16.3+20.9)/2=18.60；但表中 Average Estimate 列把 18.60 写在 LD 行、22.95 写在 HD 行。正文又说高剂量 22、低剂量 18.7，与 Average Estimate 列一致、与行标签的算术平均相反。读表时以正文的 22/18.7 与 85% 比例为准，不按 Trial-Dose 行标签反推效应量（source_issues #15）。
5. **附录 6.5 的公式编号**：译本把 (3) 及若干矩阵公式保留为 LaTeX；本讲按 PDF 公式 (3)、(7)、(8)、(9) 重述，矩阵细节只做结构说明，不逐项抄录。

## 复习清单

- [ ] 能说出苏沃雷生两项 Ⅲ 期、两个剂量、sTST/WASO
- [ ] 能解释低剂量为什么需要 SSR
- [ ] 能写出式 (1)、(2) 的样本量公式
- [ ] 能写出式 (3) 的 CP 公式
- [ ] 能说出方法 1/方法 2 的权重
- [ ] 能说出四种范式及成功定义
- [ ] 能说出单一终点的 Hochberg 逻辑
- [ ] 能说出共同主要规则 1/2
- [ ] 能读出表 6.2 的 3×3 决策
- [ ] 能说出双主要 PA 门控的 0.0125/0.00625
- [ ] 能说出主要+次要的串行/并联门控
- [ ] 能说出 N=600、r=0.5、N+=300 的算术
- [ ] 能说出 δ=0.7/0.85 的含义
- [ ] 能说出模拟 I 类错误范围 0.022–0.028
- [ ] 能说出表 6.6 的例外
- [ ] 能说出方法 1/2 与固定试验的功效差
- [ ] 能说出平均样本量增加约 10–17%
- [ ] 能说出附录 d1/f/g/b/p 的构造
- [ ] 能说出效应 22/−27、85%、SD 45/55
- [ ] 能说出 WASO 反号与 rho=0
- [ ] 能说出同终点相关 0.44/0.43、跨终点 <0.10
- [ ] 能说出适用边界与监管沟通
- [ ] 能说出下一讲的主题

## 下一讲

第 7 章 **COVID-19 中的层级复合终点：DARE-19 试验**（印刷 95–148，含附录 A 印刷 116–144）。同一讲分三个单元：7.1 层级复合终点与获胜优势（印刷 96–107）、7.2 DARE-19 试验（108–115）、附录 A 获胜优势的理论与实现（116–144）。第 6 章用「两个剂量 × 两个终点」的 SSR；第 7 章把终点做成**层级复合**，用「获胜优势」把不同临床事件的优先级写进一个统计量，并用共享随访期与成对比较处理 COVID-19 的异质性。

> **读法建议**：先把图 6.1 的滑块拉到 55（第 6 章低剂量 sTST 在 δ=0.70、基准效应 1/3 时 CP≈55%），确认「希望区加」；再拉到 19，确认「不利区不加」。然后读图 6.2，把 sTST=55、WASO=90 切到「共同主要规则 1」：sTST 区间内、WASO 高于 → 加；切到「双主要」→ 不加。最后读图 6.3：自适应设计的功效增益不是免费的，它用平均样本量换低剂量的机会。
