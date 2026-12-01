# 第 9 章　联合用药的剂量探寻方法

> **一句话地图**：第 7、8 章的剂量轴是一条线（$d_1<d_2<\cdots$）；一旦两个药联用，剂量变成 $J\times K$ 的**矩阵**，而矩阵里大部分格子之间**无法比较大小**——$(A_2,B_1)$ 与 $(A_1,B_2)$ 谁毒性更高？单调性只给偏序。本章把第 1 章的 Copula、第 7 章的 BOIN/CRM、第 2 章的分层后验搬到二维：分级亚组降维、Clayton Copula 建联合毒性、列联表设计、双药 BOIN/ROI、抽样聚集 CRM、一二期无缝。35 页，同一讲内分四个学习单元。先修：第 1 讲 1.4 Copula、第 7 讲 BOIN/CRM、第 2 讲分层与后验。

## 学习目标

读完这一讲，你应该能够：

1. 解释联合用药剂量探寻为什么比单药难，并用「偏序」说明矩阵不可全排序；
2. 写出二维剂量矩阵的偏序关系与「可比较链 / 不可比较对」；
3. 说明分级亚组（graded subgroup）如何把二维降成一维、代价是什么；
4. 写出 Clayton Copula 的联合毒性概率 $C(u,v)$ 并解释相关参数 $\theta$；
5. 说明列联表设计与 Copula 模型的关系（9.7）；
6. 写出双药 BOIN/ROI 的局部升/留/降决策，并说它与单药 BOIN 的差别；
7. 解释抽样聚集 CRM（sampling-aggregation CRM）如何用矩阵补全处理稀疏格子；
8. 说明一二期无缝设计在联合用药里的转换逻辑与偏倚风险；
9. 判断给定矩阵规模与样本量时该用降维亚组、Copula 模型还是非参列联表；
10. 复现本讲的 Clayton 联合概率、偏序链枚举与双药决策模拟。

## 先修检查

| 概念 | 在哪补 | 一句话回顾 |
|---|---|---|
| Copula / Clayton | 第 1 讲 1.4 | 把边缘分布粘成联合分布，相关参数控尾部依赖 |
| 单调性与 MTD | 第 7 讲 7.1–7.4 | 单药靠 $\pi_1\le\cdots\le\pi_K$ 借力 |
| BOIN 三区 / CRM 骨架 | 第 7 讲 7.4、7.7 | 区间表 / 后验驱动升留降 |
| Beta-Binomial / 分层 | 第 2 讲 2.2.2、2.9 | 稀疏格子里借其他格子的信息 |
| 偏序 / 网格 | 本讲 9.2 补 | 矩阵只能部分比较 |

> **先修补课（约 12 行）**：设药 A 有 $J$ 个剂量 $a_1<\cdots<a_J$、药 B 有 $K$ 个剂量 $b_1<\cdots<b_K$，组合 $(j,k)$ 的真实毒性率 $\pi_{jk}$。**单调性**只保证「两个坐标都不减时毒性不降」：若 $j\le j'$ 且 $k\le k'$，则 $\pi_{jk}\le\pi_{j'k'}$。但若 $j<j'$ 而 $k>k'$（一个升、一个降），两个格子**不可比较**——这是偏序（partial order），不是全序。单药 CRM 靠「全序 + 一条骨架曲线」把信息从已试剂量借到未试剂量；二维下骨架必须是一整个**单调曲面**，而多数格子之间没有约束可借。于是本章所有方法都在回答同一个问题：**在只能部分比较的矩阵里，怎样用有限病人找到 $\arg\min_{j,k}|\pi_{jk}-\phi|$ 的 MTD 组合（常不止一个）**。

---

## 单元一　目的、难点与降维（9.1–9.4）

> **阅读层级**：主线必读。原书印刷页 179–186（PDF 193–200）。

### 9.1 设计目的 与 9.2 难点

**临床问题**：靶向药 + 免疫药联用常比单药有效，但联合毒性可能超加（synergistic）。一期要找的是**可耐受的剂量组合**，而非两个药各自的 MTD 简单相乘——$(A_{\text{MTD}},B_{\text{MTD}})$ 常常过毒。

**两药相互作用的三个经典刻画**（原书 9.1，印刷页 179–180）：

- **Loewe 可加模型**：设 $D_A,D_B$ 为两药单独使用达到同一效应所需的剂量，$d_A,d_B$ 为联用时的剂量，定义互动参数
$$
\frac{d_A}{D_A}+\frac{d_B}{D_B}=\tau.
$$
$\tau=1$：可加（联用剂量正好等于单药等效剂量）；$\tau<1$：协同（用更少的总剂量达到同样效应）；$\tau>1$：拮抗。令 $\rho=D_A/D_B$ 为药 B 相对药 A 的效力，则上式可写成 $d_A+\rho d_B=\tau D_A$，三个方向的含义更直观。
- **Plackett–Hewlett 模型**：用互动参数 $\alpha$ 统一刻画：$0<\alpha<1$ 协同、$\alpha=1$ 可加、$\alpha>1$ 拮抗。它把「独立、可加、协同」放在同一把尺子上，便于回归建模。
- **Wang–Ivanova 模型**（9.3）：用单药毒性率 $p_j,q_k$ 直接建联合毒性
$$
\log(1-\pi_{jk})=\alpha\log(1-p_j)+\beta\log(1-q_k)+\gamma\log(1-p_j)\log(1-q_k).
\tag{9.2}
$$
$\gamma=0$ 时 $\pi_{jk}=1-(1-p_j)^\alpha(1-q_k)^\beta$，即两药独立作用的并概率；$\gamma\ne0$ 刻画交互。与 9.5 的 Clayton 模型相比，它参数更少、解释更直接，但对「毒性时间/剂量曲面」的刻画更粗。

> **教学补充 / 边界**：这三套模型回答的是不同问题——Loewe 和 Plackett–Hewlett 刻画**药效/毒性效应**的可加性，Wang–Ivanova 与 Clayton 直接刻画**联合 DLT 概率**。不要把「协同」与「联合毒性更高」画等号：在固定边缘下，正相关可能降低「至少一种 DLT」的并概率（见 9.5 图 9.2 的说明）。

三个叠加的难点（**教学补充**归纳）：
1. **维度灾难**：$3\times4=12$ 个格子，单药 24–30 人分摊到每格不足 3 人；
2. **偏序**：不可比较格子之间没有单调约束可借力（9.2 核心）；
3. **MTD 不唯一**：等值线 $\pi_{jk}=\phi$ 穿过矩阵可能给出一条「MTD 前沿」，方案须预先声明选哪一个（如疗效最高、或总剂量最低）。

> **教学补充推导（原书未展开）**：数一数有多少对格子**能比较**。无序对总数 $\binom{JK}{2}$。若两格 $(j,k)$ 与 $(j',k')$ 可比较，必有 $j\le j'$ 且 $k\le k'$（把较大者记作后者），这样的有序对共有 $\binom{J+1}{2}\binom{K+1}{2}$ 个（$j\le j'$ 的取法 $\binom{J+1}2$，$k\le k'$ 的取法 $\binom{K+1}2$），其中 $JK$ 个是「同一格与自己比」，扣除后
> $$
> N_{\text{cmp}}=\binom{J+1}{2}\binom{K+1}{2}-JK,\qquad
> N_{\text{inc}}=\binom{JK}{2}-N_{\text{cmp}}.
> $$
> $3\times4$：$N_{\text{cmp}}=6\cdot10-12=48$，总对数 $\binom{12}{2}=66$，故**不可比较 18 对**（如 $(2,1)$ 与 $(1,3)$）；$4\times4$ 时 $N_{\text{cmp}}=10\cdot10-16=84$，总对数 120，不可比较 36 对——矩阵越大，不可比较的比例越高。所以「沿一条线升级」的单药直觉在二维必然失效。等价的分解式与 R 双重循环枚举见练习 9.7 与 `code/chapter-09.R` 第 2 节。

### 9.3 方法简介 与 9.4 分级亚组

**9.3 三条路线**（原书 9.3，印刷页 181–183）：

1. **独立并行亚组**：把药 B 固定在每个剂量档，在每个亚组内单独找药 A 的 MTD。每个亚组内仍是单药单调问题，可直接用第 7 章的 3+3/CRM。缺点是**不共享亚组间的毒性次序信息**，效率低，可能让较多病人落在过毒或无效剂量。最后可以每个亚组报一个 MTD，也可以从所有亚组 MTD 中再选一个最接近 $\phi$ 的。
2. **固定子集/射线**：只在矩阵中选一条毒性单调递增的一维曲线（如固定 $j+k$ 或固定剂量比），在曲线上用单药方法。缺点是子集太小，可能错过真正的最佳组合。
3. **直接建联合模型**：Logistic 回归
$$
\operatorname{logit}\pi_{jk}=\beta_0+\beta_1 d_{A_j}+\beta_2 d_{B_k}+\beta_3 d_{A_j}d_{B_k},
$$
交互项 $\beta_3$ 刻画超加/拮抗；Thall 等 (2003) 用六参数模型；Wang–Ivanova 用 (9.2) 的 log 线性形式。参数越多，小样本越估不准——这是 9.5 用 Copula 降参数、9.6 用列联表整合稀疏格子的动机。

**9.4 分级亚组**（原书 9.4，印刷页 183–186）：把药 B 的 $K$ 个剂量按每 3 档一个**区块**分组：$\{B_1,B_2,B_3\},\{B_4,B_5,B_6\},\dots$（最后一组可少于 3 档）。区块内：

- 低剂量亚组：$A_{(1\to J)}B_1$（或 $B_4$）；
- 中剂量亚组：$A_{(1\to J)}B_2$（或 $B_5$）；
- 高剂量亚组：$A_{(1\to J)}B_3$（或 $B_6$）。

**算法**（以第一区块为例）：
1. 先做中剂量亚组 $A_{(1\to J)}B_2$，设其 MTD 为 $(A_{j_2^*},B_2)$；
2. 由单调性：$B_1$ 档的 MTD 不会低于 $(A_{j_2^*},B_2)$，故低剂量亚组缩为 $A_{(j_2^*\to J)}B_1$；$B_3$ 档的 MTD 不会高于 $(A_{j_2^*},B_2)$，故高剂量亚组缩为 $A_{(1\to j_2^*)}B_3$；
3. 若中剂量亚组所有剂量都过毒、MTD 不存在，则只做低剂量亚组 $A_{(1\to J)}B_1$。

**原书例子**（图 9.4，印刷页 184–185）：药 A 6 档、药 B 3 档。先做 $A_{(1\to6)}B_2$，若 MTD 为 $(A_3,B_2)$，则低剂量亚组缩为 $A_{(3\to6)}B_1$、高剂量亚组缩为 $A_{(1\to3)}B_3$——把「低 B 档配低 A 档」「高 B 档配高 A 档」这些明显无效或过毒的区域提前删掉，减少病人暴露。

**优点**：每个亚组内仍是单药问题，可用 3+3 或 CRM，操作简单、监管易懂；利用已得 MTD 动态缩减后续亚组的探寻空间，省样本、省时间。**代价**：区块内「低/中/高」的次序假设必须成立；若两药毒性谱完全不同，缩减方向可能错。原书建议每个剂量档固定 3 或 6 名病人，最后从所有亚组 MTD 中选 $\hat\pi$ 最接近 $\phi$ 的组合。

> **作者观点 / 领域共识**：分级亚组是「用部分次序换样本量」的工程化方案，不是统计最优；方案里要写明分级依据，并用 9.5/9.9 的模型法做敏感性对照。

## 单元二　Copula 模型与列联表（9.5–9.7）

> **阅读层级**：主线必读（9.5.1 结论、9.7 关系）；推导选读（Copula 公式推导）。原书印刷页 186–197（PDF 200–211）。

### 9.5 Copula 模型

**9.5.1 Clayton Copula**（原书 9.5.1，印刷页 186–188）

先由单药试验得到两药各自的毒性概率曲线：药 A 第 $j$ 档的 DLT 率 $p_j$（$0<p_1<\cdots<p_J<1$），药 B 第 $k$ 档 $q_k$（$0<q_1<\cdots<q_K<1$）。联用试验的最高档不应超过单药 MTD，故通常取 $p_J,q_K$ 为单药 MTD 的毒性率。像 CRM 一样引入指数参数 $\alpha,\beta>0$，把单药曲线写成 $p_j^\alpha$、$q_k^\beta$。Clayton (1978) 的联合毒性概率（**至少一种药致 DLT**）为

$$
\pi_{jk}=1-\left\{(1-p_j^\alpha)^{-\gamma}+(1-q_k^\beta)^{-\gamma}-1\right\}^{-1/\gamma},\qquad \gamma>0.
\tag{9.3}
$$

**三个直观性质**（原书列出）：
1. 若 $p_j^\alpha=0$ 且 $q_k^\beta=0$，则 $\pi_{jk}=0$；
2. 若任一药的毒性概率趋于 1，则 $\pi_{jk}\to1$；
3. 若一药的毒性概率为 0，则 $\pi_{jk}$ 退化为另一药的毒性概率：$p_j^\alpha=0$ 时 $\pi_{jk}=q_k^\beta$，反之亦然。

**$\gamma$ 的方向**（教学补充，考试最易错）：令 $A=1-p_j^\alpha$、$B=1-q_k^\beta$。

- $\gamma\to0$：$\{(A^{-\gamma}+B^{-\gamma}-1)\}^{-1/\gamma}\to AB$，故 $\pi\to1-AB=p+q-pq$——两药**独立**时「至少一个 DLT」的并概率；
- $\gamma\to\infty$：括号由较小的 $A$ 或 $B$ 主导，$\pi\to\max(p,q)$——两药毒性**完全正相关**（同一批病人同时出现两种毒性）；
- 对固定的边缘 $p,q$，$\gamma$ 越大，**并概率 $\pi$ 越小**，而**交集概率 $p+q-\pi$ 越大**。这不是「$\gamma$ 越大毒性越强」，而是「两种毒性越倾向于落在同一批病人身上」。临床解读取决于终点：关心「任何 DLT」时 $\gamma$ 大反而降低并概率；关心「重叠毒性」时 $\gamma$ 大才加重。

> **教学补充推导（原书未展开）**：验证 $\gamma\to0$。$A^{-\gamma}=e^{-\gamma\ln A}\approx1-\gamma\ln A$，故括号 $\approx1-\gamma\ln(AB)$，$(1-\gamma\ln AB)^{-1/\gamma}\to e^{\ln AB}=AB$。验证 $\gamma\to\infty$：设 $A<B$，则 $A^{-\gamma}\gg B^{-\gamma}$，括号 $\approx A^{-\gamma}$，$-1/\gamma$ 次方给 $A$，故 $\pi\to1-A=\max(p,q)$（因 $A<B\iff p>q$）。**数值**：$p=q=0.2$ 时独立并概率 $0.36$；$\gamma=2$ 时 $\pi=0.314$；$\gamma=50$ 时 $\pi\approx0.20$；交集概率从 $0.04$ 升到 $0.086$ 再到 $0.20$。

> **重要提醒（与常见误用）**：不要把 $p,q$ 当成「联合分布函数的边缘 $u,v$」再写 $C_\theta(u,v)$。原书 (9.3) 用的是**生存 Copula** 形式：$(1-p^\alpha)$ 与 $(1-q^\beta)$ 是「不出现该药 DLT」的生存概率，$\pi$ 是它们的补——并概率。若误把 $pq$（交集、独立）当联合毒性，会把 0.04 当成真实值，而原书模型在 $\gamma\to0$ 时给的是 $0.36$；两者相差一个数量级，方向也相反。

**先验**（原书 9.5.1 末）：单药信息多，$p_j,q_k$ 较准，故给 $\alpha,\beta$ 较集中的先验，如 $\alpha\sim\mathrm{Ga}(2,2)$、$\beta\sim\mathrm{Ga}(2,2)$；药物相关性了解少，给 $\gamma$ 扁平先验，如 $\gamma\sim\mathrm{Ga}(0.1,0.1)$，三者独立。似然为各格二项
$$
L(\alpha,\beta,\gamma\mid D)\propto\prod_{j=1}^J\prod_{k=1}^K \pi_{jk}^{y_{jk}}(1-\pi_{jk})^{n_{jk}-y_{jk}}.
\tag{9.4}
$$
后验 $f(\alpha,\beta,\gamma\mid D)\propto L\,f(\alpha,\beta,\gamma)$，每格 $\hat\pi_{jk}$ 取后验均值。

**9.5.2 多药联合**（原书 9.5.2，印刷页 188）：三种药 A/B/C 时，剂量空间 $J\times K\times L$，Clayton 形式推广为
$$
\pi_{jkl}=1-\left\{(1-p_j^\alpha)^{-\gamma}+(1-q_k^\beta)^{-\gamma}+(1-v_l^\eta)^{-\gamma}-2\right\}^{-1/\gamma}.
\tag{9.5}
$$
$\gamma$ 仍刻画药物间的关联；维数越高，格子越稀疏，先验与模拟越重要。

**9.5.3 剂量探寻算法**（原书 9.5.3，印刷页 189–190）：

**预备阶段**（数据太少，先积累）：
1. 药 A 固定在最低档，逐步升药 B，直到出现第一例 DLT；
2. 药 B 固定在最低档，逐步升药 A，直到出现另一例 DLT。

用预备阶段的数据估一遍 Copula 后验，然后从「$\hat\pi_{jk}$ 最接近 $\phi$」的组合启动正式阶段。正式阶段每 3 人一组，当前组合 $(A_j,B_k)$，下一组只能在**邻域**内选；**禁止两药同时沿对角线升两级**。设升/降概率阈值 $c_e,c_d$，且 $c_e+c_d>1$（原书模拟取 $c_e=0.8,c_d=0.45$）：

1. 若 $\Pr(\pi_{jk}<\phi\mid D)>c_e$：升到邻域中 $\hat\pi$ 高于当前、且最接近 $\phi$ 的组合；若已在 $(A_J,B_K)$，维持；
2. 若 $\Pr(\pi_{jk}>\phi\mid D)>c_d$：降到邻域中 $\hat\pi$ 低于当前、且最接近 $\phi$ 的组合；若已在 $(A_1,B_1)$，提前终止、不推荐 MTD；
3. 否则维持；
4. 样本量用尽后，选 $\hat\pi_{jk}$ 最接近 $\phi$ 的组合为 MTD。

**9.5.4 试验模拟**（原书 9.5.4，印刷页 190–191）：$5\times4$ 矩阵，$\phi=0.40$，最大样本 60，3 人一组；单药 MTD 毒性率 $p_5=0.40$、$q_4=0.30$，边缘取
$$
(p_1,\dots,p_5)=(0.08,0.16,0.24,0.32,0.40),\qquad
(q_1,\dots,q_4)=(0.075,0.150,0.225,0.300);
$$
$c_e=0.8,c_d=0.45$，4 个实例（MTD 组合数分别为 2、3、4、4），每例 2000 次。结果：每个实例所有 MTD 组合的择取比例之和约 **50%**，远高于其余 20 个组合——说明 Copula 设计能把数据借到全矩阵；单药情形下模型退化为 CRM。**表 9.1 的逐格数字为位图，本讲只引文本层可核的「总和约 50%」**。

### 9.6 列联表设计 与 9.7 与 Copula 的关系

**9.6.1 二元变量下的列联表**（原书 9.6.1，印刷页 191–193）：对每个格子 $(A_j,B_k)$，定义两个指示变量：$X_{jk}=1$ 表示观察到来自药 A 的 DLT，$Y_{jk}=1$ 表示来自药 B 的 DLT。于是有 $2\times2$ 列联表

| | $Y=0$ | $Y=1$ |
|---|---|---|
| $X=0$ | $\pi_{jk(00)}$ | $\pi_{jk(01)}$ |
| $X=1$ | $\pi_{jk(10)}$ | $\pi_{jk(11)}$ |

其中 $\pi_{jk(xy)}=\Pr(X_{jk}=x,Y_{jk}=y)$。Gumbel 模型（Murtaugh 和 Fisher, 1990）给出
$$
\pi_{jk(xy)}=(p_j^\alpha)^x(1-p_j^\alpha)^{1-x}(q_k^\beta)^y(1-q_k^\beta)^{1-y}
+(-1)^{x+y}p_j^\alpha(1-p_j^\alpha)q_k^\beta(1-q_k^\beta)\frac{e^\gamma-1}{e^\gamma+1}.
\tag{9.6}
$$
$\gamma=0$ 时退化为两药独立（联合概率等于边缘乘积）；$\gamma\ne0$ 刻画关联。若四种结果都能区分，用多项分布似然
$$
L\propto\prod_{j,k}\pi_{jk(11)}^{y_{jk(11)}}\pi_{jk(10)}^{y_{jk(10)}}\pi_{jk(01)}^{y_{jk(01)}}\pi_{jk(00)}^{y_{jk(00)}}.
\tag{9.7}
$$

**9.6.2 列联表设计**（原书 9.6.2，印刷页 193–194）：实际中很多 DLT 是两药**共有**的（恶心、疲劳、呕吐），无法判断来自 A、B 还是两者共同作用。此时把三个「出现毒性」的格子合并：
$$
\Pr(\text{任何 DLT})=1-\pi_{jk(00)},\qquad \Pr(\text{无 DLT})=\pi_{jk(00)}.
$$
多项似然 (9.7) 不再可用，改为二项似然
$$
L\propto\prod_{j,k}\big[1-\pi_{jk(00)}\big]^{y_{jk}}\pi_{jk(00)}^{n_{jk}-y_{jk}},
\tag{9.8}
$$
其中 $y_{jk}$ 是出现任何 DLT 的人数。剂量探寻算法与 9.5.3 完全相同，只把 $\pi_{jk}$ 换成 $1-\pi_{jk(00)}$。

**9.6.3 试验模拟**（原书 9.6.3，印刷页 194–195）：两药各 4 档的 $4\times4$ 矩阵，$\phi=30\%$，最大样本 60，3 人一组，A/B 四档毒性率相同，4 个实例，每例 2000 次。结果：真实 MTD 组合的择取比例均高于其他组合。**表 9.2 逐格数字为位图，本讲只引方向性结论**。

**9.7 与 Copula 的关系**（原书 9.7，印刷页 195–198）：列联表不是「另一种模型」，而是更一般的框架——任何二元相关模型都能放进 $2\times2$ 表。把 Clayton Copula 的边缘设为 $F(x)=1-(1-p^\alpha)^x$、$G(y)=1-(1-q^\beta)^y$，联合累积分布取 Clayton，则合并三个毒性格子后
$$
1-\pi_{(00)}=1-\left\{(1-p^\alpha)^{-\gamma}+(1-q^\beta)^{-\gamma}-1\right\}^{-1/\gamma},
$$
恰好就是 (9.3) 的联合并概率，也就是 Yin 和 Yuan (2009b) 的 Clayton 模型。**结论**：9.5 的 Copula 模型可以看作 9.6 列联表在特定相关结构下的特例；列联表更灵活（可换 Gumbel、Frank、Joe 等），Copula 参数更少、外推更稳。两者都要面对稀疏格子，区别在「用哪种相关结构借信息」。

## 单元三　双药 BOIN/ROI 与抽样聚集 CRM（9.8–9.9）

> **阅读层级**：主线必读（9.8 决策、9.9 结论）；推导选读（矩阵补全）。原书印刷页 197–208（PDF 211–222）。

### 9.8 双药 BOIN / ROI（9.8.1–9.8.2）

**9.8.1 双药 BOIN**（原书 9.8.1，印刷页 197–199）：二维矩阵中一个格子的邻域有 8 个格子；沿横轴、纵轴、对角线的毒性单调，斜对角线不可比较。对当前格 $(j,k)$，仍用单药 BOIN 的三假设
$$
H_0:p_{jk}=\phi,\qquad H_1:p_{jk}=\phi_1<\phi,\qquad H_2:p_{jk}=\phi_2>\phi,
$$
$\phi_1=0.6\phi,\phi_2=1.4\phi$，$\Delta_L,\Delta_U$ 由第 7 章 (7.8) 给出。**提升集合** $\mathcal A_E$ 只含「升一种药一档、另一种不动」的邻格：
$$
\mathcal A_E=\{(j+1,k),(j,k+1)\},
$$
**降低集合** $\mathcal A_D=\{(j-1,k),(j,k-1)\}$。不允许对角线双升——那是不可比较方向。

决策规则：
1. 若 $\hat p_{jk}=y_{jk}/n_{jk}\le\Delta_L$：升到 $\mathcal A_E$ 中**后验区间概率** $\Pr\{p_{j'k'}\in(\Delta_L,\Delta_U)\mid y_{j'k'}\}$ 最大的邻格；
2. 若 $\hat p_{jk}\ge\Delta_U$：降到 $\mathcal A_D$ 中该后验区间概率最大的邻格；
3. 若 $\Delta_L<\hat p_{jk}<\Delta_U$：维持；
4. 两个邻格后验区间概率相等时，以 $1/2$ 随机选；$\mathcal A_E$ 或 $\mathcal A_D$ 为空时维持。

**结束分析**：对样本数据做**双变量保序回归（2D PAVA）**，使 $\tilde p_{jk}$ 沿每一行、每一列单调；在测试过的格子 $\mathcal N=\{(j,k):n_{jk}>0\}$ 中选
$$
(j^*,k^*)=\arg\min_{(j,k)\in\mathcal N}|\tilde p_{jk}-\phi|.
$$
**安全规则**：试验过程中剔除 $\Pr(p_{jk}>\phi\mid y_{jk})\ge\lambda$ 的过毒格；若 $(1,1)$ 已满足该式，提前终止。大样本下 BOIN 收敛到最优区间内的一个组合；若区间内没有格子，则在跨区间的两个组合间摆动。

**9.8.2 双药 ROI**（原书 9.8.2，印刷页 199–201）：把三假设换成复合假设
$$
H_0:p_{jk}=\phi,\qquad H_1:p_{jk}<\phi,\qquad H_2:p_{jk}>\phi,
$$
$H_1,H_2$ 下 $p_{jk}$ 取均匀先验。由后验概率最小化错误决策得到与单药 ROI 相同的 $m_L(n),m_U(n)$：
1. $y_{jk}\le m_L(n_{jk})$：升到 $\mathcal A_E$ 中 $\Pr(H_0\mid y_{j'k'})$ 最大的邻格；
2. $y_{jk}\ge m_U(n_{jk})$：降到 $\mathcal A_D$ 中 $\Pr(H_0\mid y_{j'k'})$ 最大的邻格；
3. 否则维持。

**未试邻格**：若 $n_{j'k'}=0$，令 $\Pr(H_0\mid y_{j'k'})=1$，保证新格子有机会被尝试。边界 $(1,1)$ 已过毒或 $(J,K)$ 仍过低时维持。结束同样用 2D PAVA，选 $\tilde p_{jk}$ 最接近 $\phi$ 的组合。三药联用时，$\mathcal A_E$ 只允许「升一种药、另外两种不动」，$\mathcal A_D$ 同理；规则与两药完全平行。

> **与单药 BOIN 的差别**：单药只有「升/降」两个方向；双药每次要在两个升邻居、两个降邻居中按后验区间概率选一个，因此**邻居优先序/评分规则**必须在方案中写死。双药 BOIN/ROI 不建参数模型，只依赖局部三区与保序回归，稳健但无法外推未试区域。

### 9.9 抽样聚集 CRM（9.9.1–9.9.4）

**问题**：$J\times K$ 矩阵里多数格子只有 0–3 人，直接估 $\pi_{jk}$ 方差爆炸。Bagging CRM（Lin 和 Yin, 2016b）把二维偏序通过**动态排序**降成一维，再用 CRM；用 Bootstrap 抽样平均降低排序的不稳定性。

**9.9.1 动态排序**（原书 9.9.1，印刷页 201–203）：

1. **初始排序** $\mathcal O_0$：只需满足偏序，如按 $j+k$ 从小到大，同层任意打破平局。
2. **后验均值**：设 $p_{jk}\sim\mathrm{Beta}(a,b)$，则
$$
\bar p_{jk}=\frac{y_{jk}+a}{n_{jk}+a+b}.
$$
3. **2D PAVA**：对 $\{\bar p_{jk}\}$ 做二维保序回归，得到满足「沿行、沿列不减」的 $\{\tilde p_{jk}\}$（Bril 等, 1984）。
4. **扰动破平**：对相等的 $\tilde p_{jk}$ 加微小扰动
$$
\tilde p_{jk}^{\dagger}=\tilde p_{jk}+\varepsilon\, r_{jk},
$$
其中 $r_{jk}$ 是上一轮排序中的次序，$\varepsilon>0$ 很小；再令 $\mathcal O=\operatorname{Order}(\{\tilde p_{jk}^{\dagger}\})$。这样排序会随数据平滑更新，不会因大量并列而卡住。

**例**（原书 9.9.1 的教学例，印刷页 206–207）：$2\times3$ 矩阵，15 名病人，部分格子为空；Beta(0.05,0.05) 先验；PAVA 后若干格子的 $\tilde p$ 相等，用扰动按上一轮次序打破，得到新的 $\mathcal O$。**原书该例的逐格数值为位图，本讲不编造；方法步骤按原文文字重建**。

5. **一维 CRM**：在排序 $\mathcal O$ 下，第 $l$ 个位置的组合记为 $\mathcal O(l)$，设骨架 $s_1<\cdots<s_{JK}$，
$$
p_{\mathcal O(l)}(\alpha)=s_l^{\exp(\alpha)},
$$
似然
$$
L(\alpha\mid D,\mathcal O)=\prod_l p_{\mathcal O(l)}(\alpha)^{y_{\mathcal O(l)}}[1-p_{\mathcal O(l)}(\alpha)]^{n_{\mathcal O(l)}-y_{\mathcal O(l)}}.
$$
后验 $\pi(\alpha\mid D,\mathcal O)\propto L(\alpha\mid D,\mathcal O)f(\alpha)$；后验均值 $\hat p_{jk}=\E[p_{r_{jk}}(\alpha)\mid D,\mathcal O]$，并算 $\Pr(p_{jk}>\phi\mid D,\mathcal O)$。

**9.9.2 抽样聚集**（原书 9.9.2，印刷页 203–204）：从观测数据 $D$ 有放回抽 $B$ 个同容量样本；每个样本用上述动态排序得 $\mathcal O_b$，去重后剩 $B^{\dagger}$ 个不同排序。按 BMA 权重
$$
P(\mathcal O_b\mid D)=\frac{P(\mathcal O_b)L(\alpha\mid D,\mathcal O_b)}{\sum_{b'}P(\mathcal O_{b'})L(\alpha\mid D,\mathcal O_{b'})}
$$
把各排序下的毒性估计平均：
$$
\hat p_{jk}^{\text{Bagging}}=\sum_{b=1}^{B^{\dagger}}P(\mathcal O_b\mid D)\,\hat p_{jk}^{(b)},\qquad
\Pr(p_{jk}>\phi\mid D)=\sum_b P(\mathcal O_b\mid D)\Pr(p_{jk}^{(b)}>\phi\mid\mathcal O_b,D).
$$

**9.9.3 剂量探寻算法**（原书 9.9.3，印刷页 204–205）：

- **预备阶段**：从 $(A_1,B_1)$ 起，沿对角线逐步升组合，直到第一例 DLT；随后进入 Bagging CRM。
- **邻域**：$\mathcal A_E$ 含「升一种药」与「对角线双升」的邻格；$\mathcal A_D$ 同理含双降。这与 9.8 的 BOIN 不同——Bagging CRM 允许对角线移动，因为它有全局排序兜底。
- **规则**（$c_e=0.7,c_d=0.5$，$c_e+c_d>1$）：
  1. 若 $\Pr(p_{jk}^{\text{Bagging}}>\phi\mid D)>c_d$：降到 $\mathcal A_D$ 中 $\hat p$ 低于当前、最接近 $\phi$ 的格；
  2. 若 $\Pr(p_{jk}^{\text{Bagging}}<\phi\mid D)>c_e$：升到 $\mathcal A_E$ 中 $\hat p$ 高于当前、最接近 $\phi$ 的格；
  3. 否则维持。
- 优先把病人分到**尚未试过**的格子；若最低格 $(1,1)$ 仍过毒，提前终止。
- 结束时选
$$
(j^*,k^*)=\arg\max_{(j,k)\in\mathcal N}\Pr\big(|p_{jk}-\phi|<\epsilon\mid D\big),
$$
$\epsilon$ 为预设小正数，$\mathcal N$ 为所有试过的格子。

**9.9.4 试验模拟**（原书 9.9.4，印刷页 205–208）：$4\times4$ 与 $3\times5$ 矩阵，$p_{jk}\sim\mathrm{Beta}(0.05,0.05)$，$B=50$，$c_e=0.7,c_d=0.5$，$\phi=30\%$，$N=60$，3 人一组，4 个实例；对照 POCRM、Clayton Copula、Logistic 回归、2d-BOIN。指标：正确选择率、分配到 MTD 的病人比例、出现毒性的病人比例、Accuracy Index（AI，$w_{jk}$ 为选为 MTD 的比例）。结果：Bagging-50 与 Bagging-0 的正确选择率比其他方法高 **5–20 个百分点**，分配到 MTD 的比例最高，AI 也更高，毒性比例大致相同；Bagging-50 比 Bagging-0 更稳定。

## 单元四　一二期无缝与收束（9.10–9.11）

> **阅读层级**：主线必读。原书印刷页 208–213（PDF 222–227）。

**9.10 一期二期无缝**（原书 9.10，印刷页 208–210）：一期用 9.5 的 Copula 找出**所有**满足毒性条件的 MTD 组合，二期不另起试验，直接把 $m$ 个候选组合平行推进，用适应性随机化比较疗效。

**一期**（$n_1$ 人）：
1. 第一组从 $(A_1,B_1)$ 开始；
2. 当前 $(j,k)$，若 $\Pr(\pi_{jk}<\phi_T\mid D)>c_e$：升到邻域中 $\hat\pi$ 高于当前、最接近 $\phi_T$ 的组合；若已在 $(J,K)$ 维持；
3. 若 $\Pr(\pi_{jk}<\phi_T\mid D)<c_d$：降到邻域中 $\hat\pi$ 低于当前、最接近 $\phi_T$ 的组合；若已在 $(1,1)$ 提前终止；
4. 否则维持；
5. 一期结束时，所有满足 $\Pr(\pi_{jk}<\phi_T\mid D)>c_a$ 的组合进入候选集。

**二期**（$n_2$ 人）：对 $m$ 个候选组合用 6.11.2 的移动参照适应性随机化。设第 $i$ 组毒性率 $\pi_i$、有效率 $\theta_i$，采用分层 Beta 先验
$$
\theta_i\mid\xi\sim\mathrm{Beta}(\xi,\xi),\qquad \xi=0.01,
$$
即近似无信息。每组独立监测：
- **安全性停止**：$\Pr(\pi_i<\phi_T\mid D)<c_a$；
- **无效性停止**：$\Pr(\theta_i>\phi_E\mid D)<c_f$；
满足任一即停止该组入组。样本量用尽后，选有效率后验最高的组合为最优剂量。

**模拟**（原书 9.10.2，印刷页 209–210）：总样本 80（一期 20、二期 60），$\phi_T=0.33$、$\phi_E=0.2$，$c_e=0.8,c_d=0.45,c_a=0.45,c_f=0.1$；4 个实例、每例 1000 次。结果：真实候选组合被纳入候选集的比例均 **超过 90%**，候选集平均大小接近真实值；最佳组合的择取比例在各实例中最高，实例 2 为 67.1%，实例 4 有两个等效最佳组合、两者都较高。

**与独立一二期的差别**：无缝设计省去重复启动与伦理审批时间，且二期直接利用一期的毒性后验；代价是两期人群/时间可能不同、候选集选择带来选择性偏倚、$\alpha$ 需预先控制（第 12、13 章）。方案必须写明候选集规则、停止界限与最终选择准则，不能事后挑。

**9.11 小结（教学补充表）**：

| 方法 | 如何处理偏序 | 借力来源 | 主要代价 |
|---|---|---|---|
| 分级亚组 9.4 | 强行降成一维 | 等级内假设相近 | 降维假设错则 MTD 错 |
| Clayton Copula 9.5 | 建联合分布 | 边缘 + 相关参数 | 相关结构/尾部选错 |
| 列联表 9.6 | 行/列 + 交互参数 | 保序 + 先验 | 参数多、稀疏 |
| 双药 BOIN/ROI 9.8 | 局部四向决策 | 无（模型辅助） | 邻居优先序需预设 |
| 抽样聚集 CRM 9.9 | 矩阵补全 | 单调曲面 + 分层 | 抹平交互尖峰 |

> **领域共识**：没有一种方法在所有矩阵规模/样本量下都赢；选法看三件事——矩阵多大、有无「等效总强度」的药理依据、是否怀疑强交互。**作者观点**（承前言）：按试验约束选工具，不偏倚学派。

---

## 交互演示：图 9.1　二维剂量矩阵的偏序结构

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 9.1　$J\times K$ 剂量矩阵：可比较与不可比较</p>
    <p class="viz-sub">点一个格子，看哪些格子比它「更大」（毒性必然不低）、哪些无法比较。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c9-j">药 A 剂量行 j <output id="c9-j-out">2</output></label>
        <input type="range" id="c9-j" min="1" max="4" step="1" value="2">
      </div>
      <div class="ctl">
        <label for="c9-k">药 B 剂量列 k <output id="c9-k-out">2</output></label>
        <input type="range" id="c9-k" min="1" max="4" step="1" value="2">
      </div>
    </div>
    <div id="c9-fig1"></div>
    <div class="viz-readout" id="c9-readout1"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>选定</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>可比较（更大）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>可比较（更小）</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>不可比较</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c9-fig1");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var jIn = document.getElementById("c9-j"), kIn = document.getElementById("c9-k"),
        out = document.getElementById("c9-readout1");
    function draw() {
      var j = +jIn.value, k = +kIn.value, J = 4, K = 4;
      document.getElementById("c9-j-out").textContent = j;
      document.getElementById("c9-k-out").textContent = k;
      var chart = new C.Chart(host, { height: 330, xDomain: [0, K], yDomain: [0, J],
        xLabel: "药 B 剂量 k", yLabel: "药 A 剂量 j", xTicks: 4, yTicks: 4,
        xFormat: function (v) { return String(Math.round(v)); }, yFormat: function (v) { return String(Math.round(v)); } });
      chart.setScales([0, K], [0, J]).axes();
      var nBig = 0, nSmall = 0, nInc = 0;
      for (var a = 1; a <= J; a++) for (var b = 1; b <= K; b++) {
        var col = "var(--ink-3)", op = 0.16;
        if (a === j && b === k) { col = "var(--series-2)"; op = 0.9; }
        else if (a >= j && b >= k) { col = "var(--series-1)"; op = 0.75; nBig++; }
        else if (a <= j && b <= k) { col = "var(--series-3)"; op = 0.6; nSmall++; }
        else { nInc++; }
        chart.rect(b - 1, a - 1, 1, 1, { color: col, opacity: op, radius: 4 });
        chart.label(b - 0.5, a - 0.5, "(" + a + "," + b + ")", { color: "#fff", anchor: "middle" });
      }
      out.innerHTML = "<p><strong>选定组合 $(" + j + "," + k + ")$</strong>：可比较且「更大」" + nBig + " 格，「更小」" + nSmall + " 格，<strong>不可比较 " + nInc + " 格</strong>（共 " + (J * K - 1) + " 个其他格子）。</p>" +
        "<p>单调性只约束「两个坐标都不减」的方向；像 $(" + Math.min(J, j + 1) + "," + Math.max(1, k - 1) + ")$ 这类一升一降的格子，与选定格之间没有大小关系，单药 CRM 的「沿一条线升级」在这里失效。把滑块移到角落 $(1,1)$ 或 $(4,4)$，看不可比较格子数如何变化。</p>";
    }
    jIn.oninput = kIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $(2,2)$，先猜不可比较格子有多少。(2) 移到 $(1,1)$，猜不可比较格子是变多还是变少。(3) 移到 $(4,4)$，验证「最小/最大元」的性质。

**最后解释**：偏序是本章所有方法要绕开的第一障碍；分级亚组用假设抹平它，Copula/列联表用模型刻画它，双药 BOIN 用局部规则避开它。

## 交互演示：图 9.2　Clayton 联合毒性（并概率）

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 9.2　$C_\gamma(p,q)$：$\gamma$ 越大，并概率越小、交集越大</p>
    <p class="viz-sub">调两药边缘 DLT 率与关联参数 $\gamma$，看联合毒性（至少一种 DLT）相对独立并概率 $p+q-pq$ 的变化。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c9-u">药 A 边缘 p <output id="c9-u-out">0.20</output></label>
        <input type="range" id="c9-u" min="0.02" max="0.60" step="0.01" value="0.2">
      </div>
      <div class="ctl">
        <label for="c9-v">药 B 边缘 q <output id="c9-v-out">0.20</output></label>
        <input type="range" id="c9-v" min="0.02" max="0.60" step="0.01" value="0.2">
      </div>
      <div class="ctl">
        <label for="c9-th">关联参数 gamma <output id="c9-th-out">2.00</output></label>
        <input type="range" id="c9-th" min="0.01" max="20" step="0.01" value="2">
      </div>
    </div>
    <div id="c9-fig2"></div>
    <div class="viz-readout" id="c9-readout2"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>联合并概率 $\pi$</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>独立并概率 $p+q-pq$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>交集概率 $p+q-\pi$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c9-fig2");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var uIn = document.getElementById("c9-u"), vIn = document.getElementById("c9-v"),
        thIn = document.getElementById("c9-th"), out = document.getElementById("c9-readout2");
    function union(p, q, g) {
      var A = 1 - p, B = 1 - q;
      if (g < 1e-6) return p + q - p * q;
      return 1 - Math.pow(Math.pow(A, -g) + Math.pow(B, -g) - 1, -1 / g);
    }
    function draw() {
      var p = +uIn.value, q = +vIn.value, g = +thIn.value;
      document.getElementById("c9-u-out").textContent = C.fmt(p, 2);
      document.getElementById("c9-v-out").textContent = C.fmt(q, 2);
      document.getElementById("c9-th-out").textContent = C.fmt(g, 2);
      var pi = union(p, q, g), ind = p + q - p * q, inter = p + q - pi;
      var pts = [];
      for (var i = 0; i <= 120; i++) {
        var t = 0.01 + 19.99 * i / 120;
        pts.push([t, union(p, q, t)]);
      }
      var chart = new C.Chart(host, { height: 290, xDomain: [0, 20], yDomain: [0, 1],
        xLabel: "关联参数 gamma", yLabel: "概率", xTicks: 5, yTicks: 5,
        xFormat: function (x) { return C.fmt(x, 1); }, yFormat: function (y) { return C.fmt(y, 2); } });
      chart.setScales([0, 20], [0, 1]).axes();
      chart.hline(ind, { color: "var(--ink-3)", dash: "3 3", label: "独立并概率" });
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      chart.dots([[g, pi]], { color: "var(--series-1)", r: 6 });
      chart.dots([[g, ind]], { color: "var(--ink-3)", r: 4 });
      out.innerHTML = "<p><strong>$p=" + C.fmt(p, 2) + ",\\ q=" + C.fmt(q, 2) + ",\\ \\gamma=" + C.fmt(g, 2) + "$</strong></p>" +
        "<p>联合并概率 $\\pi=" + C.fmt(pi, 4) + "$；独立并概率 $p+q-pq=" + C.fmt(ind, 4) + "$；交集 $p+q-\\pi=" + C.fmt(inter, 4) + "$。</p>" +
        "<p>固定边缘时，$\\gamma$ 越大，两种毒性越集中在同一批病人身上：<strong>交集上升、并概率下降</strong>，最终趋近 $\\max(p,q)=" + C.fmt(Math.max(p, q), 2) + "$。$\\gamma\\to0$ 时回到独立并概率。不要把「并概率下降」误读成「毒性减弱」——重叠毒性其实更严重。</p>";
    }
    uIn.oninput = vIn.oninput = thIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $p=q=0.2,\gamma=2$，先猜 $\pi$ 比独立并概率 $0.36$ 大还是小。(2) 把 $\gamma$ 拉到 0.01，看是否回到 $0.36$。(3) 把 $\gamma$ 拉到 20，看 $\pi$ 是否逼近 $0.2$，同时读交集。

**最后解释**：原书 (9.3) 的 $\pi$ 是「至少一种 DLT」的**并概率**；$\gamma$ 控制两种毒性的重叠程度，不是简单地「放大毒性」。方向搞反是本章最常见的错误。

## 交互演示：图 9.3　双药 BOIN 的一条决策路径

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 9.3　双药 BOIN：在偏序矩阵里四向移动</p>
    <p class="viz-sub">调真实毒性曲面与观察 DLT 数，看决策沿哪些**可比较**邻居走。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c9-int">交互强度 <output id="c9-int-out">0.00</output></label>
        <input type="range" id="c9-int" min="0" max="0.25" step="0.01" value="0">
      </div>
      <div class="ctl">
        <label for="c9-y">当前格 DLT/6 <output id="c9-y-out">2</output></label>
        <input type="range" id="c9-y" min="0" max="6" step="1" value="2">
      </div>
      <div class="ctl">
        <label for="c9-seed">批次 <output id="c9-seed-out">1</output></label>
        <input type="range" id="c9-seed" min="1" max="6" step="1" value="1">
      </div>
    </div>
    <div id="c9-fig3"></div>
    <div class="viz-readout" id="c9-readout3"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c9-fig3");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var iIn = document.getElementById("c9-int"), yIn = document.getElementById("c9-y"),
        sIn = document.getElementById("c9-seed"), out = document.getElementById("c9-readout3");
    var J = 4, K = 4, phi = 0.3, le = 0.24, ld = 0.36;
    function truePi(inter) {
      var p = [];
      for (var a = 1; a <= J; a++) { p[a] = []; for (var b = 1; b <= K; b++)
        p[a][b] = Math.min(0.95, 0.05 + 0.07 * (a - 1) + 0.06 * (b - 1) + inter * (a - 1) * (b - 1)); }
      return p;
    }
    function draw() {
      var inter = +iIn.value, y0 = +yIn.value, seed = 9000 + (+sIn.value);
      document.getElementById("c9-int-out").textContent = C.fmt(inter, 2);
      document.getElementById("c9-y-out").textContent = y0;
      document.getElementById("c9-seed-out").textContent = sIn.value;
      var p = truePi(inter), rng = C.mulberry32(seed);
      // 从 (1,1) 起，每格 3 人，按 BOIN 三区；升优先 (j+1,k) 再 (j,k+1)
      var j = 1, k = 1, cnt = {}, path = [[1, 1]];
      cnt["1,1"] = { n: 6, y: y0 };
      for (var step = 0; step < 12; step++) {
        var key = j + "," + k, c = cnt[key];
        var ph = c.y / c.n;
        if (ph >= ld) {
          if (j > 1 && k > 1) { if (rng() < 0.5) j--; else k--; }
          else if (j > 1) j--; else if (k > 1) k--;
        } else if (ph <= le) {
          if (j < J) j++; else if (k < K) k++;
        }
        var kk = j + "," + k;
        if (!cnt[kk]) cnt[kk] = { n: 0, y: 0 };
        var yy = 0;
        for (var i = 0; i < 3; i++) if (rng() < p[j][k]) yy++;
        cnt[kk].n += 3; cnt[kk].y += yy;
        path.push([j, k]);
      }
      var chart = new C.Chart(host, { height: 320, xDomain: [0, K], yDomain: [0, J],
        xLabel: "药 B 剂量 k", yLabel: "药 A 剂量 j", xTicks: 4, yTicks: 4,
        xFormat: function (v) { return String(Math.round(v)); }, yFormat: function (v) { return String(Math.round(v)); } });
      chart.setScales([0, K], [0, J]).axes();
      for (var a = 1; a <= J; a++) for (var b = 1; b <= K; b++) {
        var near = Math.abs(p[a][b] - phi) < 0.08;
        chart.rect(b - 1, a - 1, 1, 1, { color: near ? "var(--series-3)" : (p[a][b] > phi + 0.15 ? "var(--series-2)" : "var(--series-1)"), opacity: near ? 0.7 : 0.22, radius: 4 });
        chart.label(b - 0.5, a - 0.5, C.fmt(p[a][b], 2), { color: "#fff", anchor: "middle" });
      }
      chart.line(path.map(function (q) { return [q[1] - 0.5, q[0] - 0.5]; }), { color: "var(--accent)", width: 2.4 });
      // MTD 前沿（真实）
      var best = [1, 1];
      for (a = 1; a <= J; a++) for (b = 1; b <= K; b++)
        if (Math.abs(p[a][b] - phi) < Math.abs(p[best[0]][best[1]] - phi)) best = [a, b];
      out.innerHTML = "<p><strong>交互强度 " + C.fmt(inter, 2) + "，起点 6 人中 " + y0 + " 例 DLT</strong>；绿格为真实 $\\pi\\approx\\phi$ 的 MTD 前沿，真最优 $(" + best[0] + "," + best[1] + ")$，路径终点 $(" + j + "," + k + ")$。</p>" +
        "<p>注意路径只在<strong>可比较</strong>的相邻格间移动（升 A / 升 B / 双降），从不跳到一升一降的不可比较格。把交互强度拉到 0.25：高-高格的毒性出现尖峰，单调曲面/平滑补全容易把它抹掉，路径可能误入过毒格——这就是 9.9 抽样聚集 CRM 必须模拟「交互尖峰」的原因。</p>";
    }
    iIn.oninput = yIn.oninput = sIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认无交互，先猜路径会不会走到右上角。(2) 把起始 DLT 拉到 6，看路径是否一直降、困在左下。(3) 把交互拉到 0.25，看 MTD 前沿是否移动、路径是否还跟得上。

**最后解释**：双药 BOIN 用「局部可比较邻居」绕开偏序；但强交互会破坏单调曲面假设，须靠 9.9 的补全与模拟兜底。

## 案例

**教学构造，非原书数据**：$3\times4$ 联合矩阵（药 A 3 档、药 B 4 档），$\phi=0.3$，总样本 36 人（平均每格 3 人，极稀疏）。真实毒性曲面 $\pi_{jk}=0.05+0.07(j-1)+0.06(k-1)+0.04(j-1)(k-1)$（含交互）。

1. **分级亚组（9.4）**：按 $s=j+k$ 分 5 级，级内假设相近。($(1,3)$ 的 $\pi=0.17$、$(3,1)$ 的 $\pi=0.19$ 确实接近（$s=4$ 时差 0.02），本例假设勉强成立；但若两药毒性谱不同，同 $s$ 可差 0.2 以上，MTD 会报错。
2. **Clayton Copula（9.5）**：取单药边缘 $p_j,q_k$ 与 $\gamma=2$，用 (9.3) 给全 12 格算 $\hat\pi$，把稀疏格子借边缘与相关参数「补」出来。若把独立**交集** $pq$ 当成联合毒性，会既错算并概率又低估重叠；若把独立**并概率** $p+q-pq$ 当成真实值，会高估「至少一种 DLT」。方向取决于终点，不能把两个单药 MTD 直接相乘（图 9.2）。
3. **双药 BOIN（9.8）**：从 $(1,1)$ 起，每格 6 人按 $\lambda_e=0.24,\lambda_d=0.36$ 三区决策，只在可比较邻居间移动（图 9.3）。实现最简单，但需要预设「先升 A 再升 B」的优先序。
4. **抽样聚集 CRM（9.9）**：用单调曲面 + 分层先验补全未试格，按「最接近 $\phi$」挑下一格。$3\times4$ 且含交互时，须在模拟里放「尖峰」场景检验平滑是否抹掉高-高格的超毒。
5. **无缝（9.10）**：若一期给出 MTD 前沿 $\{(2,2),(1,4)\}$，二期直接随机分到候选组合 vs 对照；须用组合检验/预先规则保 $\alpha$（第 12、13 章），并说明一期与二期人群是否可比。

**判断与边界**：本例样本量小、有交互、无「等效总强度」药理依据 → 分级亚组风险最大，Copula/列联表 + 9.9 补全更合适；但所有结论都须在多条真实曲面下重复模拟（承 8.4），报「MTD 前沿命中率 + 过毒暴露 + 平均样本量」。本例只是一次路径，不是性能结论。

## 原书例题精讲

**例 9.1（Loewe 互动参数，原书 9.1，印刷页 179–180）**

药 A 单药达效剂量 $D_A=100$ mg，药 B $D_B=200$ mg；联用 $d_A=40$、$d_B=80$。则
$$
\tau=\frac{40}{100}+\frac{80}{200}=0.4+0.4=0.8<1,
$$
为协同：只用 0.8 倍的单药等效剂量就达到同样效应。若 $\rho=D_A/D_B=0.5$，则 $d_A+\rho d_B=40+0.5\times80=80=0.8D_A$，与 $\tau=0.8$ 一致。**精讲**：$\tau<1$ 协同、$=1$ 可加、$>1$ 拮抗；这套尺子刻画的是**效应**，不是联合 DLT 概率。

**例 9.2（Clayton 并概率，原书 9.5.1，印刷页 186–188）**

$p=q=0.2$，$\gamma=2$：
$$
\pi=1-\{(0.8)^{-2}+(0.8)^{-2}-1\}^{-1/2}
=1-(2.125)^{-1/2}=1-0.686=0.314.
$$
独立并概率 $0.2+0.2-0.04=0.36$；交集 $0.2+0.2-0.314=0.086$（独立交集 $0.04$）。**精讲**：$\gamma>0$ 使并概率下降、交集上升；不要把它读成「毒性变弱」。

**例 9.3（Wang–Ivanova 独立特例，原书 9.3，印刷页 182–183）**

$\gamma=0$ 时 (9.2) 给出
$$
\pi_{jk}=1-(1-p_j)^\alpha(1-q_k)^\beta.
$$
取 $p=q=0.2,\alpha=\beta=1$，得 $\pi=1-0.8\times0.8=0.36$，与 Clayton $\gamma\to0$ 的独立并概率一致。**精讲**：两个模型在「无交互」时应对齐；若代码在 $\gamma=0$ 时给出 $0.04$，说明把交集当成了并概率。

**例 9.4（分级亚组缩减，原书 9.4，印刷页 184–185）**

$6\times3$ 矩阵。先做中剂量亚组 $A_{(1\to6)}B_2$，若 MTD 为 $(A_3,B_2)$：
- $B_1$ 档的 MTD 不会低于 $A_3$，故低剂量亚组缩为 $A_{(3\to6)}B_1$；
- $B_3$ 档的 MTD 不会高于 $A_3$，故高剂量亚组缩为 $A_{(1\to3)}B_3$。

**精讲**：缩减的依据是「B 固定时 A 的毒性单调」；它只删掉明显无效/过毒的区域，不保证剩下的区域一定含真 MTD。

**例 9.5（双药 BOIN 一步，原书 9.8.1，印刷页 197–199）**

当前 $(2,2)$ 累积 $2/6=0.333$，$\Delta_L=0.2365,\Delta_U=0.3585$，落于区间内→**维持**。若改为 $1/6=0.167\le\Delta_L$→升，在 $\mathcal A_E=\{(3,2),(2,3)\}$ 中选后验区间概率 $\Pr(p\in(\Delta_L,\Delta_U)\mid y)$ 更大的一个；不能跳到 $(1,4)$，因为 $j$ 降、$k$ 升，是不可比较方向。**精讲**：双药 BOIN 的「升」有两个候选，必须用后验区间概率或预先优先序选一个。

**例 9.6（Bagging 的 BMA 权重，原书 9.9.2，印刷页 203–204）**

若 $B=50$ 个 Bootstrap 样本给出 $B^{\dagger}=3$ 种不同排序，权重分别为 $0.6,0.3,0.1$，则
$$
\hat p_{jk}^{\text{Bagging}}=0.6\hat p_{jk}^{(1)}+0.3\hat p_{jk}^{(2)}+0.1\hat p_{jk}^{(3)}.
$$
**精讲**：若某个排序的权重趋近 1，Bagging 退化为单个排序下的 CRM；权重分散时，平均降低排序选择的不稳定性。

## 练习

<div class="exercise">
<div class="ex-num">练习 9.1　概念：为什么二维剂量是偏序</div>
<p>写出二维剂量矩阵的单调性约束，并举例一对不可比较的格子。</p>
<details><summary>展开答案</summary>
<div><p>约束：若 $j\le j'$ 且 $k\le k'$，则 $\pi_{jk}\le\pi_{j'k'}$。例：$(2,1)$ 与 $(1,3)$——$j$ 升、$k$ 降，两个坐标不同向不减，单调性不提供任何大小关系，故不可比较。单药是全序（任意两剂量可比），二维只是偏序，这是全部方法难度的根源（图 9.1）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.2　推导：Clayton 并概率的两个极限</div>
<p>对原书 (9.3)，令 $A=1-p^\alpha$、$B=1-q^\beta$。证明 $\gamma\to0$ 时 $\pi\to p+q-pq$，$\gamma\to\infty$ 时 $\pi\to\max(p,q)$。</p>
<details><summary>展开答案</summary>
<div><p>$\gamma\to0$：$A^{-\gamma}=e^{-\gamma\ln A}\approx1-\gamma\ln A$，括号 $\approx1-\gamma\ln(AB)$，$(1-\gamma\ln AB)^{-1/\gamma}\to e^{\ln AB}=AB$，故 $\pi\to1-AB=1-(1-p)(1-q)=p+q-pq$（独立并概率）。$\gamma\to\infty$：设 $A<B$（即 $p>q$），$A^{-\gamma}$ 主导括号，括号 $\approx A^{-\gamma}$，$-1/\gamma$ 次方给 $A$，$\pi\to1-A=p=\max(p,q)$。R 数值验证见 `code/chapter-09.R` 第 1 节（$\gamma=0.01$ 与 $50$）。**注意**：极限是并概率，不是 $pq$（交集）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.3　数值/代码：并概率与交集</div>
<p>$p=q=0.2$，$\gamma=2$，算联合并概率 $\pi$、独立并概率 $p+q-pq$、交集 $p+q-\pi$，并与独立交集 $pq$ 比较。</p>
<details><summary>展开答案</summary>
<div><p>$\pi=1-\{(0.8)^{-2}+(0.8)^{-2}-1\}^{-1/2}=1-(2.125)^{-1/2}=1-0.686=0.314$。独立并概率 $0.2+0.2-0.04=0.36$；交集 $0.2+0.2-0.314=0.086$，是独立交集 $0.04$ 的 $2.15$ 倍。**方向**：$\gamma>0$ 使并概率从 $0.36$ 降到 $0.314$，但交集从 $0.04$ 升到 $0.086$——两种毒性更重叠。若把 $pq=0.04$ 当联合毒性，会既低估交集又错算并概率。R 见 `code/chapter-09.R` 第 1 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.4　推导：分级亚组的降维假设</div>
<p>9.4 把 $s=j+k$ 同级格子视为毒性相近。写出这个假设成立的数学条件，并给一个反例。</p>
<details><summary>展开答案</summary>
<div><p>成立条件：$\pi_{jk}$ 可写成 $g(j+k)$（或两药剂量可换算成等效总强度 $\alpha a_j+\beta b_k$ 且 $\alpha\approx\beta$）。反例：$\pi_{jk}=0.05+0.20(j-1)+0.01(k-1)$（药 A 主导），则 $(3,1)=0.45$ 与 $(1,3)=0.07$ 同属 $s=4$ 却差 0.38，分级亚组会把它们混成一个亚组，MTD 严重报错。降维是「用假设换样本量」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.5　反例与边界：交互尖峰</div>
<p>真实曲面在 $(3,4)$ 突然有超加毒性 0.8，其余格子平滑单调。9.9 的矩阵补全会怎样？两种补救。</p>
<details><summary>展开答案</summary>
<div><p>补全靠「单调曲面 + 平滑/低秩 + 分层收缩」，会把局部尖峰向邻格平均掉，低估 $(3,4)$ 的毒性 → 决策可能把病人送到该过毒组合。补救：① 列联表里显式加交互项 $(\beta\gamma)_{jk}$（9.6）并给尖峰留自由度；② 模拟里必须放「交互尖峰」场景，若命中率/过毒暴露恶化则改用不平滑的双药 BOIN（9.8）或加「不得跳级/相邻先试」安全规则；③ 对高-高格设独立先验不过度收缩。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.6　反例与边界：MTD 不唯一</div>
<p>$\phi=0.3$ 的等值线穿过矩阵给出多个组合。方案没预先声明选哪个，会有什么问题？</p>
<details><summary>展开答案</summary>
<div><p>不同 MTD 组合的疗效、总剂量、后续二期可比性都不同；若由数据/研究者事后挑，等于事后改规则，破坏 $\alpha$ 与结论可审计性（第 12、13 章同戒），且不同中心可能选不同组合导致异质。方案须**预先**声明选择准则（疗效最高 / 总强度最低 / 沿固定优先序第一个命中），并把它写进无缝转换逻辑（9.10）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.7　数值/代码：偏序可比较对枚举</div>
<p>$3\times4$ 矩阵共 12 格、无序对 66 对，写 R 枚举「可比较对」与「不可比较对」各多少。</p>
<details><summary>展开答案</summary>
<div><p>可比较有序对（含自身）$=\binom{J+1}{2}\binom{K+1}{2}=6\cdot10=60$，扣掉 $JK=12$ 个自身对得 $N_{\text{cmp}}=48$；等价分解 $\binom J2\binom{K+1}2+\binom{J+1}2\binom K2-\binom J2\binom K2=3\cdot10+6\cdot6-3\cdot6=48$。不可比较 $=66-48=18$。R 双重循环枚举见 `code/chapter-09.R` 第 2 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.8　方法对比：Copula vs 列联表</div>
<p>9.5 与 9.6 各怎样刻画联合毒性？9.7 说它们「有关系」，这个关系是什么？</p>
<details><summary>展开答案</summary>
<div><p>Copula 是构造式：先给边缘 $u_j,v_k$，再用 $C_\theta$ 粘成联合（参数少、外推稳、依赖尾部结构假设）；列联表是描述式：直接在每格设 $\operatorname{logit}\pi_{jk}=\alpha+\beta_j+\gamma_k+(\beta\gamma)_{jk}$ + 单调约束（更灵活、参数多、稀疏需正则）。9.7 的关系：当交互项与 $\theta$ 满足对应时，两者可互相表示——Copula 的相关结构可等价写成某种行/列交互约束；区别在于参数化与先验放法，不在能否表示联合分布。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.9　数值/代码：双药 BOIN 一步决策</div>
<p>当前 $(2,2)$ 累积 2/6 DLT，$\lambda_e=0.24,\lambda_d=0.36$，可比较邻居优先序「先升 A 再升 B」。给下一步，并说明为何不能跳到 $(1,4)$。</p>
<details><summary>展开答案</summary>
<div><p>2/6=0.333 落在 $(0.24,0.36)$ → **留在本格**继续收数据（若按图 9.3 的 3 人批次实现，则按累积率重复判定）。若变 1/9=0.111 ≤ 0.24 → 升，按优先序到 $(3,2)$。$(1,4)$ 与 $(2,2)$ 一升一降（$j$ 降、$k$ 升），是**不可比较**格子，单调性不保证其毒性更低或更高，且从未试过；单药 BOIN 的「升」没有对应物，必须加「不得跳级/相邻先试」安全规则（第 7 讲 7.6）。R 见 `code/chapter-09.R` 第 3 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.10　设计判断：选哪种方法</div>
<p>① $2\times2$、有等效总强度药理依据、样本 20；② $4\times4$、怀疑强交互、样本 48。各选哪种？</p>
<details><summary>展开答案</summary>
<div><p>① 分级亚组（9.4）或简单列联表：矩阵小、降维假设有依据，一维 CRM/BOIN 足够，省样本且易审计。② Copula/列联表 + 9.9 抽样聚集 CRM，且模拟必须含交互尖峰；或不依赖平滑的双药 BOIN（9.8）+ 严格相邻先试。分级亚组在 ① 合理、在 ② 风险最大（降维假设无依据且交互强）。承 9.11 表与领域共识：没有通用赢家，看矩阵规模、药理依据、交互怀疑程度。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.11　推导/数值：Loewe 的 τ 与 ρ</div>
<p>$D_A=120,D_B=240$，联用 $d_A=30,d_B=120$。算 $\tau$ 与 $\rho$，判断协同/可加/拮抗。</p>
<details><summary>展开答案</summary>
<div><p>$\tau=30/120+120/240=0.25+0.5=0.75<1$，协同。$\rho=D_A/D_B=0.5$，$d_A+\rho d_B=30+60=90=0.75D_A$，与 $\tau=0.75$ 一致。若 $\tau=1$ 则可加，$\tau>1$ 拮抗。**注意**：这是效应尺度；不能直接把它当成 DLT 概率的交互项。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.12　数值：Clayton 的并概率与交集</div>
<p>$p=0.1,q=0.4,\gamma=50$。算并概率 $\pi$、独立并概率 $p+q-pq$、交集 $p+q-\pi$，并解释 $\gamma\to\infty$ 的极限。</p>
<details><summary>展开答案</summary>
<div><p>$\pi=1-\{(0.9)^{-50}+(0.6)^{-50}-1\}^{-1/50}$。$(0.6)^{-50}$ 远大于 $(0.9)^{-50}$，括号由 $(0.6)^{-50}$ 主导，$\pi\approx1-0.6=0.4=\max(p,q)$。独立并概率 $0.1+0.4-0.04=0.46$；交集 $0.1+0.4-0.4=0.1=p$，即药 A 的 DLT 全部与药 B 重叠（完全正相关）。**精讲**：$\gamma$ 大时并概率降到 $\max(p,q)$，交集升到 $\min(p,q)$，不是「并概率升到 1」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.13　推导：Wang–Ivanova 与 Clayton 在无交互时一致</div>
<p>证明 (9.2) 在 $\gamma=0$ 时等于独立并概率 $1-(1-p)^\alpha(1-q)^\beta$，并说明它与 Clayton $\gamma\to0$ 的极限相同。</p>
<details><summary>展开答案</summary>
<div><p>由 (9.2) 的 log 形式：$\log(1-\pi)=\alpha\log(1-p)+\beta\log(1-q)+\gamma\log(1-p)\log(1-q)$。$\gamma=0$ 时取指数得 $1-\pi=(1-p)^\alpha(1-q)^\beta$，故 $\pi=1-(1-p)^\alpha(1-q)^\beta$。Clayton (9.3) 在 $\gamma\to0$ 时 $\pi\to1-(1-p^\alpha)(1-q^\beta)$（取 $\alpha=\beta=1$ 即上式）。**结论**：两个模型在「无交互」时必须给出同一个独立并概率；若实现结果不同，先检查是不是把并概率写成了交集 $pq$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.14　算法：分级亚组的缩减</div>
<p>$4\times3$ 矩阵，先做 $A_{(1\to4)}B_2$，MTD 为 $(A_2,B_2)$。写出低、高剂量亚组的缩减区间；若中剂量亚组所有剂量都过毒，下一步做什么？</p>
<details><summary>展开答案</summary>
<div><p>$B_1$ 档 MTD 不低于 $A_2$，故低剂量亚组缩为 $A_{(2\to4)}B_1$；$B_3$ 档 MTD 不高于 $A_2$，故高剂量亚组缩为 $A_{(1\to2)}B_3$。若中剂量亚组所有剂量都过毒、MTD 不存在，则只做低剂量亚组 $A_{(1\to4)}B_1$，不再做高剂量亚组。**精讲**：缩减方向完全由「固定 B 时 A 单调」决定，与 B 档之间的毒性次序假设无关。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.15　数值/决策：双药 BOIN 选邻居</div>
<p>当前 $(2,2)$ 为 $1/6$ DLT，$\Delta_L=0.2365$。$\mathcal A_E=\{(3,2),(2,3)\}$，两格后验区间概率分别为 $0.62$ 与 $0.55$。下一步去哪？若当前为 $(4,4)$ 且 $3/6$ DLT，下一步去哪？</p>
<details><summary>展开答案</summary>
<div><p>$1/6=0.167\le\Delta_L$→升；在 $\mathcal A_E$ 中选后验区间概率更大的 $(3,2)$（0.62>0.55）。若当前 $(4,4)$ 且 $3/6=0.5\ge\Delta_U=0.3585$→降，$\mathcal A_D=\{(3,4),(4,3)\}$ 中选后验区间概率更大的一个；若两者相等，以 $1/2$ 随机。**注意**：不能一次跳两级，也不能走到 $(3,5)$ 这种越界格。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.16　概念：Bagging 的权重与去重</div>
<p>为什么 Bagging 要删除重复排序？若 $B=50$ 但只有 1 种排序，Bagging 退化成什么？</p>
<details><summary>展开答案</summary>
<div><p>不同 Bootstrap 样本可能给出完全相同的毒性排序；重复排序若各算一个模型，会人为放大该排序的权重（相当于重复投票）。去重后按 BMA 权重 $P(\mathcal O_b\mid D)$ 加权，每个不同排序只算一次，权重由边际似然决定。若只有 1 种排序，$B^{\dagger}=1$、权重为 1，Bagging 退化为该排序下的单药 CRM。**边界**：B 太小则排序多样性不足，B 太大则计算贵；原书取 B=50。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 9.17　设计判断：无缝二期的候选集</div>
<p>一期结束时候选集有 4 个 MTD 组合，二期只有 60 人。为什么不能只选「毒性最接近 φ」的一个直接做二期？无缝设计怎样处理？</p>
<details><summary>展开答案</summary>
<div><p>多个组合的毒性可能都在 $\phi$ 附近，但疗效可能差异很大；只按毒性选一个，会把疗效最好的组合提前淘汰，且一期样本小、毒性估计不确定。无缝设计把 4 个候选**平行**推进二期，用移动参照适应性随机化把更多病人分到当前疗效更好的组，并设安全性/无效性停止界限；最终按有效率后验选最优。代价是多重比较与候选集选择偏倚，需预先规定 $c_a,c_f$ 与最终选择准则（第 12、13 章）。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 联合用药 | drug combination | 两药及以上同时使用 |
| 剂量矩阵 | dose matrix / dose grid | $J\times K$ 组合 |
| 偏序 | partial order | 仅部分格子可比较大小 |
| 全序 | total order | 单药剂量的线性排序 |
| 可比较对 | comparable pair | 两坐标同向不减 |
| 不可比较对 | incomparable pair | 一升一降 |
| MTD 前沿 | MTD contour / frontier | $\pi_{jk}\approx\phi$ 的多个组合 |
| 分级亚组 | graded subgroup | 按等级 $s=j+k$ 降维 |
| 等效总强度 | equivalent total intensity | 降维的药理依据 |
| Copula 函数 | copula | 边缘→联合的粘合函数 |
| Clayton Copula | Clayton copula | 下尾依赖，$C=(u^{-\theta}+v^{-\theta}-1)^{-1/\theta}$ |
| 下尾依赖 | lower tail dependence | 低剂量同时致毒的倾向 |
| 边缘 DLT 率 | marginal toxicity rate | $u_j,v_k$ |
| 联合毒性概率 | joint toxicity probability | $\pi_{jk}=C(u_j,v_k)$ |
| 超加毒性 | synergistic toxicity | 交互项 $>0$ |
| 列联表设计 | contingency table design | 行/列效应 + 交互 |
| 交互项 | interaction term | $(\beta\gamma)_{jk}$ |
| 保序约束 | isotonic constraint | 行列单调 |
| 双药 BOIN | two-dimensional BOIN | 四向区间决策 |
| 双药 ROI | two-dimensional ROI | 稳健版 |
| 邻居优先序 | neighbor priority | 升 A / 升 B 的顺序 |
| 抽样聚集 CRM | sampling-aggregation CRM | 抽样 + 矩阵补全 |
| 矩阵补全 | matrix completion | 未试格子的估计 |
| 分层先验 | hierarchical prior | 稀疏格子向邻格收缩 |
| 一二期无缝 | seamless phase I/II | 不另起二期 |
| 组合检验 | combination test | 无缝设计保 $\alpha$ 的工具 |
| 并集毒性 | union toxicity | $\pi_{jk}=\Pr(\text{A 或 B 致毒})$ |
| 交集毒性 | intersection toxicity | $p_j^\alpha+q_k^\beta-\pi_{jk}$ |
| 独立并概率 | independent union probability | $p+q-pq$，$\gamma=0$ 的极限 |
| 关联参数 | association parameter | Clayton 的 $\gamma$，越大联合越强 |
| 邻近剂量组合 | neighboring combination | 单坐标 $\pm1$ 的格子 |
| 对角升级 | diagonal escalation | 两药同时升一级，通常禁止 |
| 保序回归 | isotonic regression | 使估计沿每一维单调 |
| PAVA | pool adjacent violators algorithm | 二维保序的常用算法 |
| 后验区间概率 | posterior interval probability | $\Pr(p_{j'k'}\in(\Delta_L,\Delta_U)\mid y)$ |
| 复合假设 | composite hypothesis | ROI 的 $H_1,H_2$ |
| 移动参照适应性随机化 | moving-reference adaptive randomization | 按当前疗效后验分配 |
| 候选剂量组合集 | candidate dose combination set | 一期保留给二期的组合 |
| 安全性停止 | safety stopping | 毒性后验越界即停 |
| 无效性停止 | futility stopping | 疗效后验过低即停 |
| 动态排序 | dynamic ordering | 用后验均值重排毒性次序 |
| 自助再抽样 | bootstrap resampling | 有放回抽样 |
| 贝叶斯模型平均 | Bayesian model averaging | 按后验模型概率加权 |
| 边际似然 | marginal likelihood | 排序模型的证据 |
| 部分排序 CRM | partial ordering CRM | POCRM，预设若干排序 |
| 正确择取比例 | correct selection percentage | 选中真实 MTD 的模拟频率 |
| 准确度指数 | accuracy index | 分配与选择的综合指标 |


## 易错点

1. **把二维矩阵当全序**：$(2,1)$ 与 $(1,3)$ 不可比较，沿一条线升级的直觉失效（练习 9.1）。
2. **把两个单药 MTD 直接联用**：忽略 Copula 依赖会低估联合毒性数倍（练习 9.3）。
3. **把 (9.3) 的并概率与 $pq$ 交集混淆**：$\gamma\to0$ 时并概率是 $p+q-pq$，不是 $pq$；$\gamma$ 越大并概率越小、交集越大（图 9.2）。
4. **Clayton 用于上尾依赖场景**：Clayton 只刻画下尾；高剂量才叠加应选 Gumbel/Joe。
5. **分级亚组不写药理依据**：同 $s$ 格子可能差 0.3 以上（练习 9.4）。
6. **平滑补全抹掉交互尖峰**：高-高格突然超毒会被平均掉（练习 9.5）。
7. **MTD 前沿不预先声明选择准则**：事后挑 = 改规则（练习 9.6）。
8. **双药 BOIN 跳到不可比较邻居**：一升一降的格子既无单调保证又常未试过（练习 9.9）。
9. **不给双药「升」设优先序**：多个可比较邻居会让实施不一致。
10. **列联表参数过多又不正则化**：稀疏格子方差爆炸，须保序 + 分层先验。
11. **$\theta$ 小样本点估直接信**：早期数据少、$\theta$ 极不稳，须给先验/敏感性分析。
12. **无缝二期忽略人群/时间差异与 $\alpha$**：须组合检验或预先规则（第 12、13 章）。
13. **把一次决策路径当性能结论**：案例与图 9.3 只示意，结论来自重复模拟。
14. **编造原书 9.5.3/9.8 的算法步骤与边界常数**：标「待核」，回 PDF 核对。
15. **沿用上一本英文书的双药 BOIN 数据/设定**：本书 9.x 独立，按中文原著核对。
16. **拿 PDF 物理页当印刷页**：引用一律物理页减 14。
17. **把「升到最接近 $\phi$ 的邻格」写成「升到任意后验最优格」**：9.5.3 的升/降都限制在当前格邻域，且要求毒性高于/低于当前格；跨出邻域会破坏单调与安全约束。
18. **把单药 $\lambda_e=0.24,\lambda_d=0.36$ 当作原书 9.8 的常数**：原书的 $\Delta_L,\Delta_U$ 由 $(7.8)$ 和 $\phi_1,\phi_2$ 算出；0.24/0.36 是本讲为演示取的教学值，$\phi=0.3$ 时的对应值须重算（练习 9.9）。
19. **ROI 把未观测邻格的后验概率当 0**：原书规定 $n_{j'k'}=0$ 时 $\Pr(H_0\mid y_{j'k'})=1$，否则新格永远得不到病人，试验会卡在已试格。
20. **Bagging 抽样后不去重排序**：重复排序会被重复计权，等于给同一模型投多票；须先合并相同排序再按 BMA 权重加权（练习 9.16）。
21. **无缝二期把一期候选集的事后最优当确证结论**：候选集由一期数据选出，二期同一数据再选会抬高假阳性；须预先规定候选集、停止界限与最终选择规则，必要时用组合检验控制 $\alpha$。
22. **三药 Copula 公式照抄两药的「$-1$」**：$m$ 种药物的并概率括号内是「各因子之和减 $(m-1)$」，三药为 $-2$；写成 $-1$ 会让 $p=q=v=0$ 时并概率不为 0。


## 原书问题记录

| 位置 | 现象 | 处理 |
|---|---|---|
| 9.11 小结（印刷页 213） | 整理 HTML 出现两个「9.11 小结」标题 | 已核：正文只有一个 9.11 小结，重复来自整理时的标题拼接；本讲只保留一个 |
| 9.5.3 算法（印刷页 190–191） | 文本层有完整四步算法与 $c_e=0.8,c_d=0.45$ | 已按文本层重写；原书另有「升/降至毒性高于/低于当前且最接近 $\phi$ 的邻格」的约束，已写入正文 |
| 9.5.4 模拟（印刷页 191–193） | 设定（$5\times4$、$\phi=0.4$、$N=60$、三人一组、2000 次）在文本层；表 9.1 逐格数字为位图 | 设定按文本层引用；表中只引「各实例 MTD 组合择取比例之和约 50%」，不编造逐格数字 |
| 9.8 双药 BOIN/ROI（印刷页 197–201） | 文本层给出三假设、$\mathcal A_E/\mathcal A_D$、并列时 $1/2$ 随机、空集维持、二维 PAVA、安全性阈值 $\lambda$、ROI 未试格 $\Pr(H_0)=1$ | 已按文本层重写；原书未在正文给 $\phi_1,\phi_2$ 的具体数值，本讲图 9.3 用 $\phi=0.3$ 下的教学边界并明确标注 |
| 9.9 抽样聚集（印刷页 201–208） | 文本层有动态排序、BMA 权重、$B=50$、$c_e=0.7,c_d=0.5$、$\phi=0.3$、$N=60$ 与四个比较方法 | 已按文本层重写；表 9.4 的逐格结果仍为位图，本讲只引文本层可核的结论（Bagging 优于对照） |
| 章内剂量-毒性表 / 模拟表 | 表 9.1、9.2、9.3、9.4 的逐格数字为位图 | 不编造；本讲用可手算教学例与浏览器实时模拟替代，均标「教学构造」 |

> 说明：正文公式、算法步骤与模拟设定均已按整理文本层核对；仍无法从文本层读取的逐格表格数字保持「不引用」，不用估计值冒充原书结果。

## 复现记录

- 环境：R 4.6.0（2026-04-24），macOS，`/usr/bin/time -p` 计时。
- 脚本：`code/chapter-09.R`，固定种子 `20261209`；只用 R 基础包。
- 复算内容：① 原书 (9.3) 的 Clayton 并概率在两个极限、以及 $\gamma$ 对并概率/交集的方向（图 9.2、练习 9.2/9.3）；② Wang–Ivanova 模型在 $\gamma=0$ 时的独立并概率（9.3 节）；③ $3\times4$、$4\times4$、$2\times2$ 矩阵的可比较/不可比较对枚举（图 9.1、练习 9.7）；④ 分级亚组 $s=j+k$ 的级内差（练习 9.4）；⑤ 双药 BOIN 三区、含交互曲面的 MTD 前沿与单条决策路径（图 9.3、练习 9.9）。
- 实际运行（2026-11-07，命令 `/usr/bin/time -p Rscript code/chapter-09.R`）：

```text
R: R version 4.6.0 (2026-04-24) 

[1] Clayton 联合并概率（p=q=0.2）
  gamma=0.01: pi=0.359682  独立并=0.36  交集=0.040318
  gamma=2: pi=0.314006  独立并=0.36  交集=0.085994
  gamma=50: pi=0.211014  独立并=0.36  交集=0.188986
  gamma=50, p=0.1,q=0.4 -> pi=0.4（趋近 max(p,q)=0.4）
  方向：gamma 越大，并概率越小、交集越大。

[1b] Wang-Ivanova gamma=0: pi = 1-(1-p)^a(1-q)^b
  p=q=0.2, a=b=1: pi=0.36（与 Clayton gamma->0 一致）

[2] 剂量矩阵偏序对
  J,K= 3 , 4 : 总= 66  可比较= 48  不可比较= 18  公式= 48 
  J,K= 4 , 4 : 总= 120  可比较= 84  不可比较= 36  公式= 84 
  J,K= 2 , 2 : 总= 6  可比较= 5  不可比较= 1  公式= 5 

[3] 分级亚组 s=j+k 的级内差
  可加曲面 (3,1)= 0.19  (1,3)= 0.17  级内差= 0.02 
  反例曲面 (3,1)= 0.45  (1,3)= 0.07  级内差= 0.38 

[4] 双药 BOIN 三区（教学边界 0.24/0.36）
  1/6 =0.167 -> 升
  2/6 =0.333 -> 留
  3/6 =0.5 -> 降
  交互=0.00 前沿格数= 8  最大毒性= 0.44 
  交互=0.25 前沿格数= 2  最大毒性= 0.95 （尖峰，平滑补全易抹掉）

[5] 单条决策路径终点
  交互=0: 终点 (4,2)
  交互=0.25: 终点 (4,2)

完成。
real 0.10
user 0.08
sys 0.01
```

- 未执行：无。本脚本退出码 0；上方 `real` 行是实际耗时。
- 说明：第 1 节的 (9.3) 取 $\alpha=\beta=1$，只演示 $\gamma$ 的作用；原书 9.5.4 的 2000 次模拟与表 9.1 逐格数字为位图，本讲只引文本层可核的「各实例 MTD 组合择取比例之和约 50%」。双药 BOIN 一节用单药 $\lambda_e=0.24,\lambda_d=0.36$ 作教学边界；原书 9.8 的 $\phi_1,\phi_2$ 与邻格评分规则未给逐格表，实施时应按原书/论文核对。

## 复习清单

- [ ] 我能说出二维剂量为什么是偏序而非全序。
- [ ] 我能举出一对不可比较的格子。
- [ ] 我知道可比较对数的枚举方法。
- [ ] 我能说明分级亚组降维的好处与代价。
- [ ] 我知道降维假设成立的数学条件与反例。
- [ ] 我能写出 Clayton Copula 并解释 $\theta$。
- [ ] 我能推导 $\theta\to0$ 与 $\theta\to\infty$ 两个极限。
- [ ] 我知道 (9.3) 的并概率在 $\gamma\to0$ 时为 $p+q-pq$、$\gamma\to\infty$ 时为 $\max(p,q)$。
- [ ] 我知道 $\gamma$ 越大并概率越小、交集越大，不能把「并概率下降」误读成毒性减弱。
- [ ] 我知道 Clayton 只刻画下尾依赖。
- [ ] 我能对比 Copula 与列联表的参数化。
- [ ] 我能说明 9.7 里两者的「关系」指什么。
- [ ] 我能写出双药 BOIN 的四向决策与邻居优先序。
- [ ] 我知道为什么不能跳到不可比较邻居。
- [ ] 我能解释抽样聚集 CRM 的两步交替与矩阵补全。
- [ ] 我知道交互尖峰会怎样破坏平滑补全。
- [ ] 我能说出 MTD 前沿必须预先声明选择准则。
- [ ] 我能列举无缝二期的转换逻辑与三类偏倚。
- [ ] 我能为 $2\times2$ / $4\times4$ 两种场景各选方法。
- [ ] 我能复现 `code/chapter-09.R` 的 Copula / 偏序 / 决策数值。
- [ ] 我能把 `pagemark p.N` 换算成印刷页（减 14）。
- [ ] 我能写出三药 Clayton 并概率公式，并解释括号内为何减 2。
- [ ] 我能说出 Loewe $\tau$ 与 Plackett–Hewlett $\alpha$ 的方向（$<1$ 协同、$=1$ 可加、$>1$ 拮抗）。
- [ ] 我能写出 Wang–Ivanova 的 log-linear 模型，并证明 $\gamma=0$ 时退化为独立并。
- [ ] 我能说明分级亚组的缩减方向由「固定 B 时 A 单调」决定。
- [ ] 我能各举一个数值区分并概率与交集。
- [ ] 我能写出 Gumbel $2\times2$ 列联表的四个格子概率。
- [ ] 我能说明 DLT 来源不可区分时列联表设计为何退化为二项似然。
- [ ] 我能复述 9.8 的三个假设，并说明 $\Delta_L,\Delta_U$ 来自 $(7.8)$ 而非拍脑袋。
- [ ] 我能解释 ROI 对未观测邻格给 $\Pr(H_0)=1$ 的理由。
- [ ] 我能说明 Bagging 的两步：有放回抽样得排序，再按 BMA 权重加权。
- [ ] 我能说出无缝设计里 $c_a,c_f$ 与最终选择准则各自控制什么。
- [ ] 我能说出原书 9.5.4 与 9.9.4 的关键模拟设定（$\phi$、$N$、每组人数、重复次数）。
- [ ] 我知道本章哪些内容是「教学补充」而非原书正文。

## 延伸阅读

- Lin, R. & Yin, G. (2016a). Robust optimal interval design for dose finding in drug-combination trials. *Annals of Applied Statistics*, 10(4), 2155–2177. —— 9.8.2 的 ROI 原文，含 $m_L,m_U$ 的推导与大样本性质。
- Lin, R. & Yin, G. (2016b). Bootstrap aggregating continual reassessment method for dose finding in drug-combination trials. *Annals of Applied Statistics*, 10(4), 2178–2199. —— 9.9 的 Bagging CRM 原文。
- Lin, R. & Yin, G. (2017b). Bayesian optimal interval design for dose finding in drug-combination trials. *Statistical Methods in Medical Research*, 26(5), 2155–2167. —— 双药 BOIN 的原始定义与 $\mathcal A_E,\mathcal A_D$。
- Yin, G. & Yuan, Y. (2009b). Bayesian dose finding in oncology for drug combinations by copula regression. *Journal of the Royal Statistical Society: Series C*, 58(2), 211–224. —— 9.5 的 Clayton Copula 回归；9.7 指出它与列联表设计的关系。
- Wages, N. A., Conaway, M. R. & O'Quigley, J. (2011). Dose-finding design for multi-drug combinations. *Clinical Trials*, 8(4), 380–389. —— POCRM，把二维空间按若干预设排序降为一维。
- Riviere, M.-K., Yuan, Y., Dubois, F. & Zohar, S. (2014). A Bayesian dose finding design for oncology clinical trials of combinational biological agents. *Journal of the Royal Statistical Society: Series C*, 63(1), 159–173. —— 四参数 Logistic 联合毒性模型。
- Loewe, S. (1953). The problem of synergism and antagonism of combined drugs. *Arzneimittel-Forschung*, 3, 285–290. —— $\tau$ 型协同判据的原始文献。
- Plackett, R. L. & Hewlett, P. S. (1967). A comparison of two approaches to the construction of models for quantal responses to mixtures of drugs. *Biometrics*, 23(1), 27–44. —— $\alpha$ 型协同判据。
- Bliss, C. I. (1939). The toxicity of poisons applied jointly. *Annals of Applied Biology*, 26(3), 585–615. —— 独立作用模型，$\gamma=0$ 的对照。
- Wang, K. & Ivanova, A. (2006). Two-dimensional dose finding in discrete dose space. *Biometrics*, 61(1), 217–222. —— log-linear 联合模型，9.3 的 $\gamma=0$ 特例。
- Breiman, L. (1996). Bagging predictors. *Machine Learning*, 24(2), 123–140. —— Bagging 的方法学来源（原书 9.9.1 引用）。

> **下一讲**：[第 10 章　二期临床试验设计的统计方法](10-phase2-design.html) —— 剂量找完了，该问「这药到底有没有效」：Simon 两阶段、后验概率与预测概率停止规则，把第 2 章的后验变成「继续还是停」的决策。
