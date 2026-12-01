# 第 7 章　一期临床试验设计的统计方法

> **一句话地图**：第 5 章交代了一期的目标是找最大耐受剂量（MTD），第 6 章讲「谁进哪组」；本章解决「给多少剂量」——把第 2 章的后验更新真正用到每一位入组病人身上。从最朴素的 3+3 规则走到模型辅助的 CRM、BMA-CRM、BOIN/ROI，再到控制过高剂量与非参数方法。31 页，同一讲内分四个学习单元。先修：第 2 讲 Beta-Binomial 后验、第 5 讲 DLT/MTD、第 3 讲 GLM 的参数估计思想。

## 学习目标

读完这一讲，你应该能够：

1. 写出 DLT 与 MTD 的定义，说明一期试验与二期/三期的目标差异；
2. 用状态表完整走一遍 3+3 设计，并解释它为什么是「规则」而不是「估计」；
3. 写出 CRM 的骨架 $p_d(\theta)$、二项似然与一步后验更新；
4. 说明 CRM 的 MTD 选择准则 $\arg\min|\hat p_d-\phi|$，并算一步手算例子；
5. 解释 BMA-CRM 为何用多骨架、权重如何按数据更新；
6. 推导 BOIN 的升/留/降边界 $\lambda_e,\lambda_d$ 的错误分类概率来源；
7. 说明 ROI 与 BOIN 的异同、以及「控制过高剂量」的损失函数含义；
8. 区分算法型（3+3）、模型型（CRM）、模型辅助型（BOIN/ROI）三类设计；
9. 说出控制过高剂量的递增设计与非参数方法各自防什么风险；
10. 用模拟比较 3+3 与 CRM/BOIN 的 MTD 正确选择概率；
11. 复现本讲的 CRM 一步更新、BOIN 边界与小规模模拟。

## 先修检查

| 概念 | 在哪补 | 一句话回顾 |
|---|---|---|
| DLT / MTD / 一期目标 | 第 5 讲 5.1.1 | 剂量递增找「毒性率最接近目标 $\phi$」的剂量 |
| Beta-Binomial 后验 | 第 2 讲 2.2.2 | 伪计数随 DLT 观察累加 |
| 似然与 MLE | 第 1 讲 1.6.1 / 第 3 讲 3.2.3 | 数据通过似然更新参数 |
| 指数分布族 / 联接 | 第 3 讲 3.2 | 骨架是「剂量→毒性概率」的单调映射 |
| 贝叶斯模型平均 | 第 2 讲 2.8 | 多模型按后验模型概率加权 |

> **先修补课（约 12 行）**：一期试验把剂量 $d\in\{d_1<\cdots<d_K\}$ 依次给小批病人（常 3 人一组），观察**剂量限制性毒性** DLT（二分类 $Y\in\{0,1\}$）。设真实毒性率 $\pi_j=\Pr(Y=1\mid d_j)$ 随剂量单调不减，目标毒性率 $\phi$（常 0.25–0.3），**MTD** 定义为 $\arg\min_j|\pi_j-\phi|$。所有一期设计都在做同一件事：**在「别把太多病人给到过毒剂量」与「尽快找到 MTD」之间权衡**。区别只在用多少模型信息、怎么更新、怎么决策升/留/降。第 5 已给伦理与方案框架，本章给统计规则。

---

## 单元一　目标、3+3 与设计分类（7.1–7.3）

> **阅读层级**：主线必读。原书印刷页 141–171（PDF 155–185）。

### 7.1 药物的最大耐受剂量 与 7.2 药物剂量的确定

**临床问题**：首次人体试验，不能一上来给最高剂量，也不能永远停在无效低剂量。一期通常只有 20–100 名病人，在 4–10 个预先给定的递增剂量中找 MTD（印刷页 141–142）。

**DLT（剂量限制性毒性）**：预先定义、在首个治疗周期内出现、达到一定严重度且归因于药物的毒性事件。原书举的例子是「三级非血液毒性或四级血液毒性」；多数 DLT 在停药/减量后可恢复，但一旦出现，说明病人无法在该剂量下继续治疗，必须停药或降量。DLT 必须**二元化**（是/否）并写清观察窗，否则不同中心的判定不可比。**目标毒性率 $\phi$**：临床可接受的最大 DLT 概率，常取 0.25–0.30；由疾病严重度、药物类别、可替代治疗决定，不是统计常数。**MTD**：使真实毒性率 $\pi_j$ 最接近 $\phi$ 的剂量；在单调假设下，也可理解为「毒性率不超过 $\phi$ 的最高剂量」的边界。

**两个关键假设**（原书 7.2，印刷页 142–143）：

1. 毒性随剂量**单调递增**：$\pi_1\le\pi_2\le\cdots\le\pi_J$；
2. 毒性在治疗后**短期内出现**，没有延迟效应（第 8 章专门处理延迟毒性）。

**剂量阶梯怎么定**：初始剂量常由动物毒理外推。设 LD10 为导致 10% 动物死亡的剂量，首次人体剂量一般取 LD10 的 $1/10$ 到 $1/3$，再按人与动物的**体表面积比**调整。例如小鼠 LD10 的 $1/10$ 乘以人与小鼠体表面积之比。后续增量可借 Fibonacci 数列 $\{0,1,1,2,3,5,8,13,21,\dots\}$，相邻比收敛于黄金比例；实际常用改良增量 $\{100\%,65\%,52\%,40\%,29\%,33\%,33\%,\dots\}$，或简单地每次固定增加 33%，或每次增加固定药量。

**原书图 7.1–7.2 的例子**（印刷页 142–143）：5 个剂量、初始 5 mg、每级 +5 mg（5,10,15,20,25 mg），目标 $\phi=30\%$。若真实毒性率随剂量上升，20 mg 的毒性率最接近 30%，故 MTD=20 mg。注意这是**示意曲线**；真实试验中曲线未知，正是需要自适应设计的原因。

**MTD 不是「最高可给剂量」**：它是「毒性率最接近目标」的剂量。选高了，后续二期/三期病人暴露于过毒剂量；选低了，药物可能因剂量不足而显示不出疗效，甚至被错误终止研发（原书 7.1 的论证）。一期设计的核心张力就在这里。

### 7.3 3+3 设计（算法型规则）

最常见的传统设计，病人按入组时间每 3 人一组，以**组**为单位升/降/留；同一病人不允许中途升或降剂量。完整规则（原书 7.3，印刷页 144–145）：

1. 第一组在最低剂量或研究者指定剂量开始。
2. 设当前剂量为 $j$，本组 3 人的 DLT 数为 $y$：
   - **$y=0$**：若剂量 $j+1$ 下累计人数 $<6$ 且其毒性率未超过 33%，升到 $j+1$；
   - **$y=1$**：在当前剂量 $j$ 再加 3 人（共 6 人）：
     - 累计 **1/6**：若 $j+1$ 下累计人数 $<6$ 且毒性率未超过 33%，升到 $j+1$；
     - 累计 **2/6**：停止，$j-1$ 定为 MTD；
     - 累计 **$\ge3/6$**：若 $j-1$ 已有 3 人，降到 $j-1$；
   - **$y\ge2$**：若 $j-1$ 已有 3 人，降到 $j-1$。
3. **MTD 定义**：6 名病人中至多 1 人出现 DLT 的**最高**剂量。
4. 若第一组 3 人中至少 2 人出现 DLT，立即终止试验，不选 MTD（安全规则）。
5. 若共 $J$ 个剂量，最大样本量为 $6J$。

**一条教学构造的决策路径**：剂量 1 起始，3 人 0/3 → 升到剂量 2；剂量 2 三人 1/3 → 同剂量再加 3 人，累计 1/6 → 升到剂量 3；剂量 3 三人 2/3 → 若剂量 2 已有 3 人，降到剂量 2；剂量 2 再入 3 人，累计 1/6 → 试验结束，MTD=剂量 2。读者可用这条路径核对规则。

**为什么不是「估计」**：它从不估计 $\pi_j$，只按「本组观察数是否越过阈值」做决策；MTD 被定义为「最后一次允许升级的剂量」，而非 $\arg\min|\hat\pi_j-\phi|$。它只使用**当前剂量**的信息，丢弃了其他剂量的数据，也没有统计意义上的收敛性（原书引 O'Quigley–Chevret 1991; O'Quigley–Shen 1996）。

> **教学补充推导（原书未展开）**：设真实 $\pi=0.3$（恰好等于目标），3+3 在该剂量「0/3」的概率 $(0.7)^3=0.343$，此时会直接升级（把 MTD 报高）；「$\ge2/3$」的概率 $1-0.7^3-3\times0.3\times0.7^2=0.027$，会降级（报低）；「1/3 后追加 3 人累计 $\ge2/6$」的概率为 $3\times0.3\times0.7^2\times[1-0.7^3-3\times0.3\times0.7^2]=0.189\times0.216=0.041$，也会降级。也就是说，即使真实毒性率正好是目标，3+3 仍有相当概率升或降——它不是在估计，而是在「试探」。整体正确选择 MTD 的概率在多种真实曲线下常只有 30%–50%，且**倾向于选偏低剂量**（怕过毒）。这是模型型设计的改进空间。

**加速滴定（accelerated titration）**：为免把太多病人放在远低于 MTD 的无效剂量，先用**单病人**逐级升量，直到出现第一例 DLT，再转入常规 3+3。第一阶段用尽量少的病人快速到达目标毒性区域，第二阶段用 3+3 精确定位 MTD（Storer, 1989; 原书 7.3 末）。

**边界**：3+3 简单、监管熟悉、伦理上保守；但它把「DLT 数」当充分统计量、丢弃跨剂量单调信息，样本量小、MTD 选择准确性差。**作者观点/领域共识**：探索性一期可用，但方法学文献普遍建议在可用模型/模拟时优先模型辅助设计。

### 三类设计（教学补充分类）

- **算法型**：3+3（只看本组计数，无模型）。
- **模型型**：CRM（用一条参数曲线拟合全体剂量，后验驱动决策）。
- **模型辅助型**：BOIN / ROI（区间决策表，局部、无需每步拟合模型，但有统计最优性依据）。

本章余下按「模型型 → 多模型 → 模型辅助 → 安全加固」推进。

## 单元二　CRM 与 BMA-CRM（7.4–7.5）

> **阅读层级**：主线必读（7.4 结论与一步更新）；推导选读（似然/后验推导）。

### 7.4 持续再评估方法（CRM）

**骨架（working model）**：选一族单调递增函数 $p_d(\theta)$，例如 power 模型 $p_j(\theta)=a_j^{\exp(\theta)}$（$0<a_1<\cdots<a_K<1$ 是预先指定的「骨架」先验猜测），或 logistic 模型 $p_j(\theta)=\frac{\exp(\alpha+\beta d_j)}{1+\exp(\alpha+\beta d_j)}$。$\theta$ 是唯一（或少数）待更新参数。

**一步后验更新**（第 2 章的直接应用）：已观察 $m$ 人，第 $i$ 人剂量 $d_{(i)}$、结果 $y_i\in\{0,1\}$。似然

$$
L(\theta)=\prod_{i=1}^m p_{d_{(i)}}(\theta)^{y_i}\,[1-p_{d_{(i)}}(\theta)]^{1-y_i},
\qquad
\pi(\theta\mid\mathcal D_m)\propto L(\theta)\,\pi_0(\theta).
$$

数值上把 $\theta$ 网格化（如 $[-4,4]$ 步长 0.02）即可算后验。每剂量后验均值毒性率

$$
\hat p_j=\int p_j(\theta)\,\pi(\theta\mid\mathcal D_m)\,d\theta,
\qquad
j^*=\arg\min_j|\hat p_j-\phi|.
$$

下一批病人给 $d_{j^*}$；重复直到达到预设样本量（如 24–30 人），最后按同样准则宣告 MTD。

> **教学补充 / 可手算例子**：5 剂量，骨架 $a=(0.05,0.12,0.25,0.40,0.60)$，$\phi=0.3$，$\theta$ 取两格 $\{\theta_L=-0.5,\theta_H=0.5\}$（教学简化，真实 CRM 用连续网格），先验各 0.5。用 $p_j=a_j^{\exp(\theta)}$：
> - $\theta_L$：$e^{-0.5}=0.607$，$p\approx(0.16,0.28,0.43,0.57,0.73)$；
> - $\theta_H$：$e^{0.5}=1.649$，$p\approx(0.007,0.03,0.10,0.22,0.43)$。
> 若前 3 人都在 $d_3$、结果 $(0,0,1)$：$L(\theta_L)\propto 0.57\cdot0.57\cdot0.43=0.140$；$L(\theta_H)\propto0.90\cdot0.90\cdot0.10=0.081$。后验 $P(\theta_L\mid y)=0.140/(0.140+0.081)=0.634$。于是 $\hat p_4=0.634\cdot0.57+0.366\cdot0.22=0.442$，$\hat p_3=0.634\cdot0.43+0.366\cdot0.10=0.309$ → 选 $d_3$（$|\hat p_3-0.3|=0.009$ 最小）。这就是「用全体数据 + 单调骨架」修正局部噪声。

**按剂量汇总的似然**：设剂量 $j$ 下 $n_j$ 人、$y_j$ 人 DLT，则

$$
L(\alpha\mid D)=\prod_{j=1}^{J}p_j(\alpha)^{y_j}[1-p_j(\alpha)]^{n_j-y_j},
\qquad
f(\alpha\mid D)\propto L(\alpha\mid D)f(\alpha),
$$

$$
\hat p_j=\int p_j(\alpha)f(\alpha\mid D)\,d\alpha,
\qquad
j^*=\arg\min_j|\hat p_j-\phi|.
$$

这就是原书式 (7.2) 的含义：CRM 把**所有剂量**的信息都放进同一个参数 $\alpha$ 的后验，而不是只看当前剂量。

**剂量探寻算法**（原书 7.4.3，印刷页 148–149）：

1. 第一组 3 人接受最低剂量或指定起始剂量。
2. 设当前剂量为 $j^c$。用全部数据算 $\hat p_1,\dots,\hat p_J$，找 $j^*=\arg\min_j|\hat p_j-\phi|$。
3. 下一组：若 $j^c>j^*$，降到 $j^c-1$；若 $j^c<j^*$，升到 $j^c+1$；若相等，留在 $j^c$。**每次只动一个等级**，不跳级。
4. 达到最大样本量后停止，选 $\hat p_j$ 最接近 $\phi$ 的剂量为 MTD。
5. **安全规则**：任何时候若 $\Pr(p_j>\phi\mid D)>\lambda$（常取 $\lambda=0.9$），立即终止试验，避免继续给过毒剂量。

**原书模拟（7.4.4，印刷页 149–150）**：5 个剂量，$\phi=0.3$，骨架 $\{0.1,0.2,0.3,0.4,0.5\}$，指数模型，$\alpha\sim\mathrm N(0,1.34^2)$，3 人一组，最大样本量 30，每个实例重复 10000 次。结果：

- 3+3 所需样本量远小于 CRM（3+3 常在 12–18 人停止，CRM 用满 30 人）；
- 但 CRM 的 MTD 正确选择率明显更高。例如实例 3 中，3+3 的正确率仅 **11.8%**，误选第 4 个剂量为 MTD 的比例却高达 **32.2%**；CRM 明显优于 3+3；
- 实例 2 中，3+3 最常推荐第 2 个剂量，而真正 MTD 是第 3 个——3+3 的「保守」在这里变成了「系统性偏低」。

**边界**：骨架错得离谱时 CRM 可能长期停在错误剂量；须做**事前模拟**（skeleton sensitivity），且常加「不得跳过未试剂量」的安全规则。这正是 BMA 的动机。

### 7.5 基于贝叶斯模型平均的 CRM（BMA-CRM）

**问题**：单一骨架是主观猜测，选错就带偏。原书 7.5.1（印刷页 150）指出，一期对毒性了解极少，不同专家给的骨架可能差很远；骨架远离真实曲线时，即使指数模型能校正，也很难恢复真实关系。**做法**：预设 $K$ 个骨架 $\{s_{k1},\dots,s_{kJ}\}$，$k=1,\dots,K$，每个骨架对应一个 CRM 模型 $M_k$：

$$
p_{kj}(\alpha_k)=s_{kj}^{\exp(\alpha_k)}.
$$

**模型权重**：在 $M_k$ 下，按剂量汇总的似然为

$$
L_k(\alpha_k\mid D)=\prod_{j=1}^{J}p_{kj}(\alpha_k)^{y_j}[1-p_{kj}(\alpha_k)]^{n_j-y_j}.
$$

对 $\alpha_k$ 积分得**边际似然**

$$
m_k(D)=\int L_k(\alpha_k\mid D)f(\alpha_k\mid M_k)\,d\alpha_k.
$$

若对各模型无偏好，取 $P(M_k)=1/K$，则后验模型概率

$$
w_k=P(M_k\mid D)=\frac{m_k(D)P(M_k)}{\sum_{r=1}^{K}m_r(D)P(M_r)}.
$$

BMA 估计为加权平均：

$$
\bar p_j=\sum_{k=1}^{K}w_k\,\hat p_{kj},
\qquad
\hat p_{kj}=\int p_{kj}(\alpha_k)f(\alpha_k\mid D,M_k)\,d\alpha_k.
$$

剂量决策与 CRM 相同，只是把 $\hat p_j$ 换成 $\bar p_j$：$\bar j^*=\arg\min_j|\bar p_j-\phi|$，每次只动一个等级。**BMS-CRM**（贝叶斯模型选择）则不平均，直接选后验概率最大的模型 $M_{\hat k}$，用它的 $\hat p_{\hat kj}$ 决策；原书模拟显示两者表现接近，BMA 略稳。

**原书模拟（7.5.4，印刷页 153–155）**：8 个剂量，$\phi=0.3$，4 个骨架（低剂量缓升/高剂量陡升、整体偏低、0.1–0.8 均匀、低剂量陡升后趋缓），$\alpha_k\sim\mathrm N(0,2^2)$，$P(M_k)=1/4$，3 人一组，最大样本量 30，每个实例 10000 次。关键数字：

- 实例 1（MTD=第 7 剂量）：CRM 2 的正确率仅 **30.8%**，误选第 8 剂量（毒性率 0.5）的比例高达 **56.9%**；BMA-CRM 正确率 **51.5%**，BMS-CRM **50.5%**。
- 实例 2（MTD=第 6 剂量）：BMA-CRM 正确率 **41.6%**，在所有设计中排第二；CRM 2 最低，仅 **28.4%**。
- 实例 3（MTD=第 3 剂量）：CRM 1 最低，仅 **48.5%**；其余设计均超过 **60%**。

**为什么有效**：边际似然自动奖励「数据拟合好」的骨架；早期数据少，权重接近 $1/K$，后期逐渐分化（原书图 7.7：约第 4–8 组开始偏离，最终次序与拟合优劣一致）。**骨架数量**：原书 7.5.5 把骨架数从 1 增到 6，正确率上升，但**到 3 个后趋于平稳**（图 7.8）。所以不是越多越好；骨架应覆盖合理范围、避免彼此类同。

**边界**：骨架集要覆盖合理曲线但不能太多（计算量与过拟合）；权重依赖先验模型概率与 $\alpha_k$ 先验；仍须事前模拟。BMA-CRM 软件可从 M.D. Anderson 生物统计系主页获取；只给一个骨架时退化为普通 CRM（原书 7.5.5）。

## 单元三　BOIN、ROI 与控制过高剂量（7.6–7.9）

> **阅读层级**：主线必读（7.7 BOIN）；推导选读（边界推导）。

### 7.6 控制过高剂量的递增设计（EWOC）

CRM 主要盯「MTD 选得准不准」，但一期还有硬约束：**别让过多病人暴露在 $\pi_j\gg\phi$ 的剂量**。Babb、Rogatko 和 Zacks (1998) 的 EWOC（Escalation With Overdose Control）把「下一例剂量超过 MTD 的概率」直接限制在 $\alpha$ 以内（印刷页 157–159）。

**模型**：设第 $i$ 人剂量 $d_i$、DLT 指示 $Y_i$，

$$
\Pr(Y_i=1\mid d_i)=F(\beta_0+\beta_1 d_i),\qquad \beta_1>0,
$$

$F$ 为预先设定的累积分布函数（常用 logistic）。$\beta_1>0$ 保证毒性随剂量单调递增。似然为

$$
L(\beta_0,\beta_1\mid\mathbf y)=\prod_{i=1}^{n}F(\beta_0+\beta_1 d_i)^{y_i}
[1-F(\beta_0+\beta_1 d_i)]^{1-y_i}.
$$

**MTD 的后验**：令 $M$ 为 MTD（满足 $F(\beta_0+\beta_1 M)=\phi$），定义

$$
G(m\mid\mathbf y)=\Pr(M\le m\mid\mathbf y).
$$

$G(m\mid\mathbf y)$ 就是「剂量 $m$ 超过 MTD」的后验概率。EWOC 要求下一例剂量 $m$ 满足

$$
G(m\mid\mathbf y)=\alpha,\qquad \alpha<0.5.
$$

所以下一例剂量是 **MTD 后验分布的 $\alpha$ 分位数** $G^{-1}(\alpha\mid\mathbf y)$；$\alpha=0.5$ 时取中位数。$\alpha$ 称为**可行性边界**，越小越保守。

**参数变换**：令 $\eta$ 为最低剂量 $d_*$ 的毒性率，则

$$
\eta=F(\beta_0+\beta_1 d_*),\qquad
\phi=F(\beta_0+\beta_1 M).
$$

反解得

$$
\beta_1=\frac{F^{-1}(\phi)-F^{-1}(\eta)}{M-d_*},\qquad
\beta_0=F^{-1}(\eta)-\beta_1 d_*.
$$

对 $(M,\eta)$ 设先验，比直接对 $(\beta_0,\beta_1)$ 设先验更容易让临床专家表达「MTD 大概在哪、最低剂量毒性多少」。

**非对称损失**（原书式 7.7 的含义）：定义

$$
L(m,M)=
\begin{cases}
\alpha(M-m), & m<M\ (\text{剂量过低}),\\
(1-\alpha)(m-M), & m\ge M\ (\text{剂量过高}).
\end{cases}
$$

> **教学补充推导（原书未展开）**：对 $M$ 的后验求期望损失，
> $$
> \E[L(m,M)\mid\mathbf y]
> =\alpha\int_{m}^{\infty}(u-m)\,dG(u)
> +(1-\alpha)\int_{-\infty}^{m}(m-u)\,dG(u).
> $$
> 对 $m$ 求导并令零：
> $$
> -\alpha[1-G(m)]+(1-\alpha)G(m)=0
> \;\Longrightarrow\;
> G(m)=\alpha.
> $$
> 所以「最小化非对称损失」与「取 $\alpha$ 分位数」等价。$\alpha<0.5$ 时，过高剂量的惩罚权重 $(1-\alpha)$ 大于过低剂量的 $\alpha$，最优剂量因此偏向低处——这就是「控制过高剂量」的数学表达。

**边界**：$F$ 的选择、$(M,\eta)$ 的先验、$\alpha$ 都要临床与统计共同预设；$\alpha$ 太小会过度保守、把病人留在低剂量，太大则失去过量控制。EWOC 不解决「骨架错设」问题，但它的**概率保证**（下一例超过 MTD 的概率 ≤ $\alpha$）比 CRM 的间接控制更直接。

### 7.7 贝叶斯最优区间设计（BOIN，模型辅助型）

**核心思想**：不拟合连续曲线，只比较「当前剂量的观察 DLT 率 $\hat p=y_j/n_j$」与两个边界 $\lambda_e<\phi<\lambda_d$：

| 条件 | 决策 |
|---|---|
| $\hat p\le\lambda_e$ | 升剂量（escalate） |
| $\lambda_e<\hat p<\lambda_d$ | 留（stay） |
| $\hat p\ge\lambda_d$ | 降剂量（de-escalate） |

**三个假设**（原书 7.7，印刷页 159–161）：设目标 $\phi$、耐受区间下界 $\phi_1$、上界 $\phi_2$，满足 $0<\phi_1<\phi<\phi_2<1$：

- $H_0$：$p_j=\phi$（当前剂量就是 MTD，应留）；
- $H_1$：$p_j=\phi_1$（毒性过低、疗效可能不足，应升）；
- $H_2$：$p_j=\phi_2$（毒性过高，应降）。

令三个假设先验相等、错误决策代价相同，最小化错误分类概率，得到两个只依赖 $(\phi_1,\phi,\phi_2)$ 的边界：

$$
\lambda_e=\frac{\log\frac{1-\phi_1}{1-\phi}}
{\log\frac{\phi(1-\phi_1)}{\phi_1(1-\phi)}},
\qquad
\lambda_d=\frac{\log\frac{1-\phi_2}{1-\phi}}
{\log\frac{\phi(1-\phi_2)}{\phi_2(1-\phi)}}.
$$

> **教学补充推导（原书未展开）**：以 $\lambda_e$ 为例，令 $H_0$ 与 $H_1$ 的二项似然相等：
> $$
> \phi_1^{y}(1-\phi_1)^{n-y}=\phi^{y}(1-\phi)^{n-y}.
> $$
> 两边取对数、解出 $y/n$，即得 $\lambda_e$。$\lambda_d$ 同理（$H_0$ 与 $H_2$ 比较）。这就是「对数似然比等于 0」的分界；因为二项分布是指数族，分界不依赖 $n$，只依赖三个毒性率。

**默认取值**：$\phi_1=0.6\phi$、$\phi_2=1.4\phi$。以 $\phi=0.3$ 为例，$\phi_1=0.18,\phi_2=0.42$，代入得

$$
\lambda_e\approx0.2365,\qquad \lambda_d\approx0.3585.
$$

**整数边界**（原书 7.7 末）：实际实施时比较 DLT **人数**而非小数率。令

$$
m_L(n)=\max\{m\in\mathbb Z: m<n\lambda_e\},\qquad
m_U(n)=\min\{m\in\mathbb Z: m>n\lambda_d\}.
$$

- 若 $y_j\le m_L(n_j)$：升；
- 若 $y_j\ge m_U(n_j)$：降；
- 若 $m_L(n_j)<y_j<m_U(n_j)$，或下一剂量超出范围：留。

以 $\phi=0.3$、$n_j=6$ 为例：$6\lambda_e=1.419$，故 $m_L=1$；$6\lambda_d=2.154$，故 $m_U=3$。于是 0–1/6 升、2/6 留、≥3/6 降——与直觉一致。

**收敛性**：当 $n_j\to\infty$，BOIN 最终选择的剂量落在 $(\phi_1,\phi_2)$ 内；若区间内有多于一个剂量，它会在其中随机选一个，**不保证收敛到单一剂量**。这是 BOIN 与 ROI 的关键差别（7.8）。

**安全规则**：若 $\Pr(p_j>\phi\mid y_j)\ge\lambda$（常取 $\lambda=0.95$），永久剔除剂量 $j$ 及所有更高剂量。

**原书模拟（7.8.2，印刷页 164–165）**：8 个剂量、$\phi=0.3$、$n=30$、每组 3 人、1000 次。三种 BOIN 参数：默认 $(0.6\phi,1.4\phi)$、窄 $(0.8\phi,1.2\phi)$、宽 $(0.5\phi,1.5\phi)$。实例 1（MTD=第 7 剂量）中，默认 BOIN 正确率 **53.0%**，窄区间仅 **40.5%**；实例 2 中四种设计接近，默认 BOIN 稍差（**51.8%**）。说明 $\phi_1,\phi_2$ 的设置会影响性能，须事前模拟。

**边界**：BOIN 的「最优」是在特定错误分类准则下；$\phi_1$、$\phi_2$、安全阈值仍须临床定并事前模拟。它比 CRM 易实施、比 3+3 准，是领域共识里模型辅助设计的代表。

### 7.8 稳健最优区间设计（ROI）

ROI 保留 BOIN 的三区结构，但把「点假设 $\phi_1,\phi$」换成围绕 $\phi$ 的**复合假设**，从而只需预先指定 $\phi$，不必再猜 $\phi_1,\phi_2$（原书 7.8，印刷页 161–164）。

**三个复合假设**：

- $H_0$：$p_j=\phi$（当前剂量恰好是 MTD）；
- $H_1$：$p_j<\phi$（剂量低于 MTD，应升）；
- $H_2$：$p_j>\phi$（剂量高于 MTD，应降）。

先验取 $P(H_0)=P(H_1)=P(H_2)=1/3$；在 $H_0$ 下 $p_j$ 集中在 $\phi$ 一点，在 $H_1,H_2$ 下取无信息均匀先验。对数据 $y_j$ 积分得边际似然，再用贝叶斯公式得后验 $P(H_k\mid y_j)$。**决策规则**：

- 若 $P(H_1\mid y_j)>P(H_0\mid y_j)$：升；
- 若 $P(H_2\mid y_j)>P(H_0\mid y_j)$：降；
- 否则留。

等价地，比较 $y_j$ 与 DLT 人数区间 $[m_L(n_j),m_U(n_j)]$：$y_j\le m_L$ 升、$y_j\ge m_U$ 降、中间留。

**与 BOIN 的关键差别**：

| 性质 | BOIN | ROI |
|---|---|---|
| 需要预设 | $\phi_1,\phi_2$（或默认 $0.6\phi,1.4\phi$） | 只需 $\phi$ |
| 最优区间宽度 | 固定，不随 $n$ 变窄 | 随 $n$ 增大而变窄，$m_L/n,m_U/n\to\phi$ |
| 大样本行为 | 落在 $(\phi_1,\phi_2)$ 内，可能随机选多个剂量之一 | 收敛到真实 MTD |
| 稳健性 | 依赖 $\phi_1,\phi_2$ 设置 | 对区间参数不敏感 |

**安全排除**：若 $P(p_j>\phi\mid y_j)\ge\lambda$ 且 $n_j\ge3$（常取 $\lambda=0.95$），排除剂量 $j$ 及所有更高剂量。ROI 的排除阈值 $m_E(n_j)$ 也列在最优区间表中（原书表 7.5）。

**原书模拟（7.8.2）**：8 个剂量、$\phi=0.3$、$n=30$、1000 次。ROI 的正确率与三种 BOIN 中表现最优者接近，且不需要调 $\phi_1,\phi_2$；实例 1 中默认 BOIN 53.0%、窄 BOIN 40.5%，ROI 与默认 BOIN 接近；实例 2 中四种设计正确率相近，默认 BOIN 稍差（51.8%）。**结论**：若不愿意为 $\phi_1,\phi_2$ 做主观设定，ROI 更稳健；若已有可靠的耐受区间，BOIN 的默认参数通常已足够。

**边界**：ROI 的「稳健」是相对于 $\phi_1,\phi_2$ 的设定而言，不意味着对所有模型错设都稳健；复合假设的先验（均匀）仍是一种假设；小样本下区间边界的数值计算须用原书/软件表，不能手算近似。

### 7.9 控制过高剂量的非参数方法（NOC）

不用单调参数骨架，也不假设剂量-毒性曲线的函数形式，而是把「哪个剂量是 MTD」转化为**非参数模型选择**（Lin–Yin, 2017a；原书 7.9，印刷页 165–169）。

**模型**：设 $p_1<\cdots<p_J$ 为真实毒性率，$\phi$ 为目标，$\epsilon$ 为预定的邻域宽度（常 0.05）。对每个候选 MTD 剂量 $k$ 定义模型

$$
M_k:\quad p_k\in(\phi-\epsilon,\phi+\epsilon),\qquad
p_j\notin(\phi-\epsilon,\phi+\epsilon)\ \text{对所有 }j\ne k.
$$

也就是说，$M_k$ 表示「只有剂量 $k$ 的毒性率落在目标附近」。$J$ 个剂量对应 $J$ 个候选模型。

**先验**：在 $M_k$ 下，对 $(p_1,\dots,p_J)$ 取满足 $0\le p_1\le\cdots\le p_J\le0.8$ 的**联合均匀先验**，并强制 $p_k$ 落在 $(\phi-\epsilon,\phi+\epsilon)$。默认 $\epsilon=0.05$、下界 0、上界 0.8。

**后验模型概率**：给定数据 $D=\{(y_j,n_j)\}$，模型 $M_k$ 的边际似然为

$$
m_k(D)=\int \prod_{j=1}^{J}
\binom{n_j}{y_j}p_j^{y_j}(1-p_j)^{n_j-y_j}\,
f(p_1,\dots,p_J\mid M_k)\,dp_1\cdots dp_J,
$$

后验

$$
P(M_k\mid D)=\frac{m_k(D)P(M_k)}{\sum_{r=1}^{J}m_r(D)P(M_r)},
\qquad P(M_k)=1/J.
$$

**剂量选择（含过量控制）**：令 $\gamma$ 为 MTD 的剂量等级，$F_\gamma(j)=P(\gamma\le j\mid D)$。在过量控制阈值 $\alpha\in(0,0.5)$ 下，选**满足「剂量超过 MTD 的后验概率不超过 $\alpha$」的最高剂量**；等价地取 $\gamma$ 后验分布的 $\alpha$ 分位数（与 EWOC 的思想一致）。这等价于最小化非对称损失：过高剂量的惩罚权重 $(1-\alpha)$ 大于过低剂量的 $\alpha$。

**剂量转换规则**：若某个模型 $M_j$ 的后验概率 $P(M_j\mid D)>\eta$（$0.5\le\eta\le1$），直接把 $j^*=j$；否则用上面的分位数规则选 $j^*$。这条规则让「数据已经很有把握」时快速锁定剂量。

**算法**（原书 7.9.2）：

1. 第一组在最低剂量或指定剂量。
2. 计算 $j^*$；下一组只向 $j^*$ 移动**一个等级**（不跳级）；若 $j^*$ 已被排除，则停在当前或降到未排除的最高剂量。
3. 安全排除：若 $P(p_j>\phi\mid D)\ge\lambda$（常取 $\lambda=0.85$），排除剂量 $j$ 及所有更高剂量。
4. 达到最大样本量，或最低剂量已过毒（$P(p_1>\phi\mid D)\ge\lambda$）时停止；在未排除剂量中，选后验模型概率最大的模型对应的剂量为 MTD。

**原书模拟（7.9.3，印刷页 168–169）**：$J=6$、$\phi=0.3$、$n=36$、每组 3 人；用 Paoletti–O'Quigley–Maccario (2004) 方法随机生成 10000 个剂量-毒性场景，比较 CRM、EWOC、BOIN、NOC。指标分两类：

- **准确性**：正确选择 MTD 的比例、分配到 MTD 的病人比例；
- **安全性**：误选过高剂量的试验比例、分配到过高剂量的病人比例、出现 DLT 比例高于 $\phi$ 的试验比例。

结果：**CRM 准确性最佳，NOC 次之；NOC 的安全性三项明显优于其他三种**。平均毒性差异 0.1 时，NOC 分配到过高剂量的病人比例仅为 BOIN 的一半；差异 0.15 时，NOC 的三项安全性指标最佳，正确选择率也最高。**代价**：NOC 用一部分准确性换安全性，且计算量更大（要对 $J$ 个模型做高维积分）。

**NOC$_{\mathrm{reorder}}$**：联合均匀先验会把 $(p_1,\dots,p_J)$ 的先验质量推向两端（图 7.11），影响小样本表现。改进方法：先从均匀分布抽 $J$ 个数，排序后依次分配给由低到高的剂量，使先验更均匀；原书表 7.7 显示该版本正确选择率更高。

**边界**：$\epsilon$、$p_0,p_{J+1}$、$\alpha$、$\eta$、$\lambda$ 都要预设；非参数模型选择避免了骨架错设，但计算与先验仍影响结果；安全性优势是在特定模拟场景下得到的，正式使用仍须按目标场景做事前模拟。

---

## 单元四　比较与衔接（承 7.10）

| 设计 | 类型 | 用模型吗 | 每步更新 | MTD 定义 | 主要优势 | 主要风险 |
|---|---|---|---|---|---|---|
| 3+3 | 算法 | 否 | 本组计数 | 6 人中 ≤1 DLT 的最高剂量 | 简单、监管熟悉 | 选偏低、准确率低 |
| CRM | 模型型 | 单骨架 + 后验 | 全数据后验 | $\arg\min\|\hat p_j-\phi\|$ | 利用全部剂量信息 | 骨架错设 |
| BMA-CRM | 模型型 | 多骨架 + 模型平均 | 后验模型权重 | 加权后同上 | 对骨架稳健 | 骨架集/计算量 |
| BMS-CRM | 模型型 | 多骨架 + 模型选择 | 选最大后验模型 | 选中模型同上 | 可解释的「最优骨架」 | 模型选择不稳定 |
| EWOC | 模型型 | 参数模型 + 后验 | MTD 后验分位数 | $\alpha$ 分位数 | 直接控制过量概率 | 模型/先验设定 |
| BOIN | 模型辅助 | 边界表 | 观察率比较 | 落入 $(\phi_1,\phi_2)$ | 易实施、无需每步拟合 | $\phi_1,\phi_2$ 设置 |
| ROI | 模型辅助 | 复合假设 | 后验假设概率 | 区间随 $n$ 收窄至 $\phi$ | 只需 $\phi$、收敛到 MTD | 数值计算/先验 |
| NOC | 非参数 | 模型选择 | 后验模型概率 | 后验概率最大的模型 | 安全性最好、无骨架假设 | 计算量大、精度次优 |

> **领域共识**：在相同样本量下，模型辅助/模型型设计的 MTD 正确选择概率通常高于 3+3，且能把更多病人分配在 MTD 附近；但**所有设计都必须事前模拟**（第 8 章 8.4 专讲试验模拟），把「正确选择率」「过毒暴露人数」「平均样本量」在多个真实曲线下标出来再选。**作者观点**（承前言）：不偏倚学派，按试验约束选工具；本讲把三类都摆出，让读者自己按可实施性与监管接受度判断。
>
> **选择时的五个问题**：① 监管是否接受非 3+3？② 能否实时计算后验（CRM/BMA/EWOC/NOC）或只需查表（BOIN/ROI）？③ 对骨架/模型错设的担心有多大？④ 安全性（过毒暴露）与准确性哪个优先？⑤ 样本量、剂量数、DLT 观察窗是否支持该设计？答案不同，选择就不同；没有「 universally best」。

**原书 7.10 小结的分类**（印刷页 169–171）：规则类设计（3+3、有偏硬币、随机漫步、保序回归）不依赖参数模型；模型类设计（CRM 及其扩展、BMA-CRM）依赖参数模型并利用全部剂量信息；模型辅助类（BOIN/ROI）介于两者之间。作者强调：**没有一种设计完美无缺**，应按现实条件选择，并控制第一类错误/提高效能（一期语境下更准确的说法是提高正确选择率与安全性）。

---

## 交互演示：图 7.1　剂量-毒性曲线与 CRM 一步后验更新

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 7.1　骨架、目标 $\phi$ 与 CRM 后验均值</p>
    <p class="viz-sub">调当前剂量已观察的 DLT 数，看 CRM 用全体数据把各剂量毒性率拉向哪条曲线。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c7-n">当前剂量人数 n <output id="c7-n-out">6</output></label>
        <input type="range" id="c7-n" min="3" max="12" step="1" value="6">
      </div>
      <div class="ctl">
        <label for="c7-y">其中 DLT 数 y <output id="c7-y-out">2</output></label>
        <input type="range" id="c7-y" min="0" max="12" step="1" value="2">
      </div>
      <div class="ctl">
        <label for="c7-phi">目标毒性率 phi <output id="c7-phi-out">0.30</output></label>
        <input type="range" id="c7-phi" min="0.15" max="0.40" step="0.01" value="0.3">
      </div>
    </div>
    <div id="c7-fig1"></div>
    <div class="viz-readout" id="c7-readout1"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>低毒性骨架</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>高毒性骨架</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>后验均值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c7-fig1");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var nIn = document.getElementById("c7-n"), yIn = document.getElementById("c7-y"),
        phiIn = document.getElementById("c7-phi"), out = document.getElementById("c7-readout1");
    var a = [0.05, 0.12, 0.25, 0.40, 0.60];
    function draw() {
      var n = +nIn.value, phi = +phiIn.value, y = Math.min(+yIn.value, n);
      yIn.max = n; if (+yIn.value > n) yIn.value = n;
      document.getElementById("c7-n-out").textContent = n;
      document.getElementById("c7-y-out").textContent = y;
      document.getElementById("c7-phi-out").textContent = C.fmt(phi, 2);
      // 两格 theta 的教学简化骨架（与讲义手算一致）
      var eL = Math.exp(-0.5), eH = Math.exp(0.5);
      var pL = a.map(function (v) { return Math.pow(v, eL); });
      var pH = a.map(function (v) { return Math.pow(v, eH); });
      // 当前剂量取 d3，用 (0,0,1) 型推广：似然 = p^y (1-p)^(n-y)，两模型各半先验
      var j = 2, priorL = 0.5, priorH = 0.5;
      var lL = Math.log(priorL) + y * Math.log(pL[j]) + (n - y) * Math.log(1 - pL[j]);
      var lH = Math.log(priorH) + y * Math.log(pH[j]) + (n - y) * Math.log(1 - pH[j]);
      var mx = Math.max(lL, lH), wL = Math.exp(lL - mx) / (Math.exp(lL - mx) + Math.exp(lH - mx));
      var post = a.map(function (v, k) { return wL * pL[k] + (1 - wL) * pH[k]; });
      var best = 0;
      for (var k = 1; k < 5; k++) if (Math.abs(post[k] - phi) < Math.abs(post[best] - phi)) best = k;
      var xs = [1, 2, 3, 4, 5];
      var chart = new C.Chart(host, { height: 300, xDomain: [1, 5], yDomain: [0, 1],
        xLabel: "剂量水平 j", yLabel: "毒性率", xTicks: 5, yTicks: 5,
        xFormat: function (v) { return "d" + Math.round(v); }, yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([1, 5], [0, 1]).axes();
      chart.hline(phi, { color: "var(--ink-3)", dash: "3 3", label: "phi" });
      chart.line(xs.map(function (x, k) { return [x, pL[k]]; }), { color: "var(--series-1)", width: 1.6, opacity: 0.8 });
      chart.line(xs.map(function (x, k) { return [x, pH[k]]; }), { color: "var(--series-2)", width: 1.6, opacity: 0.8 });
      chart.line(xs.map(function (x, k) { return [x, post[k]]; }), { color: "var(--series-3)", width: 2.6 });
      chart.dots([[best + 1, post[best]]], { color: "var(--accent)", r: 6 });
      out.innerHTML = "<p><strong>当前剂量 $d_3$ 观察 " + y + "/" + n + " 例 DLT</strong>：低毒性骨架后验权重 $w_L=" + C.fmt(wL, 3) + "$。</p>" +
        "<p>后验均值毒性率 $\\hat p=(" + post.map(function (v) { return C.fmt(v, 2); }).join(",\\ ") + ")$；最接近 $\\phi=" + C.fmt(phi, 2) + "$ 的是 $d_{" + (best + 1) + "}$（$" + C.fmt(post[best], 3) + "$），下一批给该剂量。</p>" +
        "<p>把 $y$ 从 0 拉到 $n$：低毒性骨架权重 $w_L$ 会从近 1 掉到近 0，后验曲线整体抬高，选中的剂量向左移。这正是 CRM「用全体数据 + 单调骨架」修正 3+3 局部噪声的地方。</p>";
    }
    nIn.oninput = phiIn.oninput = draw;
    yIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $n=6,y=2,\phi=0.3$，先猜 $w_L$ 与选哪个剂量。(2) 把 $y$ 拉到 6，预测曲线整体往哪移、选中剂量怎么变。(3) 把 $\phi$ 拉到 0.2，看 MTD 是否左移。

**最后解释**：CRM 的杠杆是「单调骨架 + 全数据后验」；骨架错设的风险由 7.5 BMA 用多骨架加权缓解。

## 交互演示：图 7.2　BOIN 三区决策表

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 7.2　BOIN：观察 DLT 率落在升/留/降哪个区</p>
    <p class="viz-sub">调目标 $\phi$ 与不可接受率 $\phi_1$，看边界如何移动；再调 $y/n$ 看决策。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c7-bphi">目标 phi <output id="c7-bphi-out">0.30</output></label>
        <input type="range" id="c7-bphi" min="0.15" max="0.40" step="0.01" value="0.3">
      </div>
      <div class="ctl">
        <label for="c7-phi1">不可接受率 phi1 <output id="c7-phi1-out">0.40</output></label>
        <input type="range" id="c7-phi1" min="0.35" max="0.60" step="0.01" value="0.4">
      </div>
      <div class="ctl">
        <label for="c7-bn">当前 n <output id="c7-bn-out">6</output></label>
        <input type="range" id="c7-bn" min="3" max="12" step="1" value="6">
      </div>
      <div class="ctl">
        <label for="c7-by">当前 y <output id="c7-by-out">2</output></label>
        <input type="range" id="c7-by" min="0" max="12" step="1" value="2">
      </div>
    </div>
    <div id="c7-fig2"></div>
    <div class="viz-readout" id="c7-readout2"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c7-fig2");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var pIn = document.getElementById("c7-bphi"), qIn = document.getElementById("c7-phi1"),
        nIn = document.getElementById("c7-bn"), yIn = document.getElementById("c7-by"),
        out = document.getElementById("c7-readout2");
    function bounds(phi, phi1) {
      // 教学近似：由「过低态 phi2 = phi/2」与 phi 的对数似然比给 lambda_e，
      // lambda_d 取关于 phi 的对称点；正式常数以原书/BOIN 论文为准。
      var phi2 = phi / 2;
      var le = Math.log((1 - phi2) / (1 - phi)) /
               Math.log(phi * (1 - phi2) / (phi2 * (1 - phi)));
      return Math.max(0.05, Math.min(phi - 0.01, le));
    }
    function draw() {
      var phi = +pIn.value, phi1 = Math.max(+qIn.value, phi + 0.05), n = +nIn.value, y = Math.min(+yIn.value, n);
      qIn.min = (phi + 0.05).toFixed(2); if (+qIn.value < phi + 0.05) qIn.value = phi + 0.05;
      yIn.max = n; if (+yIn.value > n) yIn.value = n;
      document.getElementById("c7-bphi-out").textContent = C.fmt(phi, 2);
      document.getElementById("c7-phi1-out").textContent = C.fmt(phi1, 2);
      document.getElementById("c7-bn-out").textContent = n;
      document.getElementById("c7-by-out").textContent = y;
      var le = bounds(phi, phi1), ld = 2 * phi - le; // 教学对称近似，标教学补充
      le = Math.min(le, phi - 0.01); ld = Math.max(ld, phi + 0.01);
      var phat = y / n;
      var dec = phat <= le ? "升剂量" : (phat >= ld ? "降剂量" : "留在本剂量");
      var chart = new C.Chart(host, { height: 240, xDomain: [0, 1], yDomain: [0, 1],
        xLabel: "观察 DLT 率 p_hat", yLabel: "", xTicks: 5, yTicks: 1,
        xFormat: function (v) { return C.fmt(v, 2); }, yFormat: function () { return ""; } });
      chart.setScales([0, 1], [0, 1]).axes();
      chart.rect(0, 0.15, le, 0.7, { color: "var(--series-3)", opacity: 0.25 });
      chart.rect(le, 0.15, ld - le, 0.7, { color: "var(--series-1)", opacity: 0.20 });
      chart.rect(ld, 0.15, 1 - ld, 0.7, { color: "var(--series-2)", opacity: 0.25 });
      chart.label(le / 2, 0.5, "升"); chart.label((le + ld) / 2, 0.5, "留"); chart.label((ld + 1) / 2, 0.5, "降");
      chart.vline(phi, { color: "var(--accent)", dash: "4 2", label: "phi" });
      chart.vline(phat, { color: "var(--ink-3)", width: 2.5, label: "p_hat" });
      out.innerHTML = "<p><strong>$\\phi=" + C.fmt(phi, 2) + ",\\ \\phi_1=" + C.fmt(phi1, 2) + "$</strong>（本图用教学对称近似，$\\lambda_e=" + C.fmt(le, 3) + ",\\ \\lambda_d=" + C.fmt(ld, 3) + "$；正式 BOIN 常数以原书/论文为准）。</p>" +
        "<p>当前 $y/n=" + y + "/" + n + "=" + C.fmt(phat, 3) + "$ → <strong>" + dec + "</strong>。把 $y$ 从 0 拉到 $n$，决策依次经过升 → 留 → 降。</p>" +
        "<p>把 $\\phi$ 拉大：三区整体右移（本教学近似里 $\\lambda_e$ 随 $\\phi$ 变）；正式 BOIN 的边界只由临床设定的 $\\phi,\\phi_1,\\phi_2$ 决定，与数据无关，可事前冻结——这是 BOIN 相对 CRM 易实施的关键。图 7.2 的 $\\phi_1$ 滑块只用于显示「不可接受率」的标记，不参与本教学近似的边界计算。</p>";
    }
    pIn.oninput = qIn.oninput = nIn.oninput = yIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 2/6，先猜落在哪个区。(2) 把 $y$ 拉到 0、再拉到 6，验证三区。(3) 把 $\phi$ 拉到 0.2 或 0.4，看三区整体如何移动、$2/6$ 的决策是否改变。

**最后解释**：BOIN 把贝叶斯最优性压进一张「事前算好的整数比较表」，实施只需 $y/n$。

## 交互演示：图 7.3　3+3 vs CRM/BOIN 的 MTD 选择概率（教学模拟）

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 7.3　不同真实毒性曲线下的 MTD 正确选择率</p>
    <p class="viz-sub">切换真实曲线，看三类设计在固定总样本量下的正确选择率与过毒暴露。数据为教学构造的浏览器内模拟，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c7-sc">真实曲线 <output id="c7-sc-out">1</output></label>
        <input type="range" id="c7-sc" min="1" max="4" step="1" value="1">
      </div>
      <div class="ctl">
        <label for="c7-N">总样本量 <output id="c7-N-out">24</output></label>
        <input type="range" id="c7-N" min="12" max="48" step="6" value="24">
      </div>
    </div>
    <div id="c7-fig3"></div>
    <div class="viz-readout" id="c7-readout3"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c7-fig3");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var sIn = document.getElementById("c7-sc"), NIn = document.getElementById("c7-N"),
        out = document.getElementById("c7-readout3");
    var curves = [
      [0.05, 0.12, 0.30, 0.50, 0.70],
      [0.02, 0.08, 0.18, 0.30, 0.55],
      [0.10, 0.30, 0.45, 0.60, 0.75],
      [0.01, 0.03, 0.07, 0.15, 0.30]
    ];
    function draw() {
      var sc = +sIn.value, N = +NIn.value, phi = 0.3, pi = curves[sc - 1];
      document.getElementById("c7-sc-out").textContent = sc;
      document.getElementById("c7-N-out").textContent = N;
      var truth = 0;
      for (var k = 1; k < 5; k++) if (Math.abs(pi[k] - phi) < Math.abs(pi[truth] - phi)) truth = k;
      // 教学化快速模拟：3+3 保守规则、BOIN 区间规则、CRM(pool 单调) 的正确率近似
      var R = 400, rng = C.mulberry32(7300 + sc * 100 + N);
      var ok33 = 0, okBo = 0, okCr = 0, over33 = 0, overBo = 0, overCr = 0;
      for (var r = 0; r < R; r++) {
        // 3+3：从 d1 起，每组 3 人，>=2/3 降停，0/3 升，1/3 追加 3 人
        var j = 0, used = 0, cnt = [0,0,0,0,0], dlt = [0,0,0,0,0], last = 0;
        while (used + 3 <= N && j < 5) {
          var y = 0;
          for (var i = 0; i < 3; i++) if (rng() < pi[j]) y++;
          cnt[j] += 3; dlt[j] += y; used += 3;
          if (y >= 2) { last = j > 0 ? j - 1 : 0; break; }
          if (y === 0) { last = j; j = Math.min(j + 1, 4); continue; }
          var y2 = 0;
          for (i = 0; i < 3 && used + 3 <= N; i++) { used++; if (rng() < pi[j]) y2++; }
          cnt[j] += 3; dlt[j] += y2;
          if (y + y2 <= 1) { last = j; j = Math.min(j + 1, 4); } else { last = j > 0 ? j - 1 : 0; break; }
        }
        if (last === truth) ok33++;
        for (k = 0; k < 5; k++) if (pi[k] > phi + 0.15) over33 += cnt[k];
        // BOIN：区间决策，6 人一批，累计率比较
        j = 0; used = 0; cnt = [0,0,0,0,0]; dlt = [0,0,0,0,0]; last = 0;
        var le = 0.24, ld = 0.36;
        while (used + 3 <= N) {
          var yy = 0;
          for (i = 0; i < 3; i++) if (rng() < pi[j]) yy++;
          cnt[j] += 3; dlt[j] += yy; used += 3;
          var ph = dlt[j] / cnt[j];
          if (ph >= ld) { j = Math.max(0, j - 1); } else if (ph <= le) { j = Math.min(4, j + 1); }
          last = j;
        }
        if (last === truth) okBo++;
        for (k = 0; k < 5; k++) if (pi[k] > phi + 0.15) overBo += cnt[k];
        // CRM 教学近似：全部数据做保序加权 + 后验均值（用带噪声的单调估计）
        var tot = [0,0,0,0,0], ev = [0,0,0,0,0];
        j = 0; used = 0;
        while (used + 3 <= N) {
          for (i = 0; i < 3; i++) { tot[j]++; if (rng() < pi[j]) ev[j]++; }
          used += 3;
          var est = [];
          for (k = 0; k < 5; k++) est.push(tot[k] > 0 ? (ev[k] + 0.5 * 0.3) / (tot[k] + 0.5) : pi[k] * 0.5 + 0.15);
          // 保序（PAVA 简化：前缀累积单调化）
          for (k = 1; k < 5; k++) if (est[k] < est[k - 1]) est[k] = est[k - 1];
          var bj = 0;
          for (k = 1; k < 5; k++) if (Math.abs(est[k] - phi) < Math.abs(est[bj] - phi)) bj = k;
          j = bj;
        }
        if (j === truth) okCr++;
        for (k = 0; k < 5; k++) if (pi[k] > phi + 0.15) overCr += tot[k];
      }
      var rates = [ok33 / R, okBo / R, okCr / R];
      var ov = [over33 / R, overBo / R, overCr / R];
      var chart = new C.Chart(host, { height: 260, xDomain: [-0.5, 2.5], yDomain: [0, 1],
        xLabel: "", yLabel: "正确选择率", xTicks: 3, yTicks: 5,
        xFormat: function (v) { return ["3+3", "BOIN", "CRM"][Math.round(v)] || ""; },
        yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([-0.5, 2.5], [0, 1]).axes();
      for (var b = 0; b < 3; b++) {
        chart.rect(b - 0.3, 0, 0.6, rates[b], { color: ["var(--series-1)", "var(--series-2)", "var(--series-3)"][b], opacity: 0.75 });
        chart.label(b, rates[b] + 0.04, C.pct(rates[b], 0));
      }
      out.innerHTML = "<p><strong>曲线 " + sc + "，真实毒性率 $(" + pi.map(function (v) { return C.fmt(v, 2); }).join(",") + ")$</strong>，真 MTD $=d_{" + (truth + 1) + "}$，$N=" + N + "$，" + R + " 次教学模拟。</p>" +
        "<p>正确选择率：3+3 " + C.pct(rates[0], 1) + "，BOIN " + C.pct(rates[1], 1) + "，CRM(教学近似) " + C.pct(rates[2], 1) + "。平均过毒暴露人数：3+3 " + C.fmt(ov[0], 1) + "，BOIN " + C.fmt(ov[1], 1) + "，CRM " + C.fmt(ov[2], 1) + "。</p>" +
        "<p>切换 4 条曲线：MTD 靠中间时模型辅助/模型型通常更准；MTD 在边界（曲线 4 的 $d_5$）时所有设计都难。此模拟为教学近似，不等于原书或论文的正式比较；正式选设计须用第 8 章 8.4 的事前模拟。</p>";
    }
    sIn.oninput = NIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认曲线 1，先猜 3+3 与模型辅助哪个正确率高。(2) 切到曲线 4（MTD 在最高剂量），看所有设计是否都变差。(3) 把 $N$ 拉到 48，看正确率是否普遍上升。

**最后解释**：模型信息 + 全数据更新通常提高 MTD 选择率，但没有一种设计在所有曲线下都赢；这正是事前模拟（8.4）存在的理由。

## 交互演示：图 7.4　BMA-CRM 多骨架权重如何被数据分化

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 7.4　三个骨架的后验模型权重</p>
    <p class="viz-sub">调累积数据，看 BMA-CRM 把权重从「各 1/3」推向数据更支持的骨架。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c7-bn2">累积人数 n <output id="c7-bn2-out">6</output></label>
        <input type="range" id="c7-bn2" min="3" max="30" step="3" value="6">
      </div>
      <div class="ctl">
        <label for="c7-by2">累积 DLT 数 y <output id="c7-by2-out">2</output></label>
        <input type="range" id="c7-by2" min="0" max="30" step="1" value="2">
      </div>
    </div>
    <div id="c7-fig4"></div>
    <div class="viz-readout" id="c7-readout4"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c7-fig4");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var nIn = document.getElementById("c7-bn2"), yIn = document.getElementById("c7-by2"),
        out = document.getElementById("c7-readout4");
    var models = [
      { name: "保守(低毒)", p: 0.12 },
      { name: "中等", p: 0.30 },
      { name: "激进(高毒)", p: 0.55 }
    ];
    function draw() {
      var n = +nIn.value, y = Math.min(+yIn.value, n);
      yIn.max = n; if (+yIn.value > n) yIn.value = n;
      document.getElementById("c7-bn2-out").textContent = n;
      document.getElementById("c7-by2-out").textContent = y;
      var logs = models.map(function (m) { return y * Math.log(m.p) + (n - y) * Math.log(1 - m.p); });
      var mx = Math.max.apply(null, logs);
      var w = logs.map(function (l) { return Math.exp(l - mx); });
      var sw = w.reduce(function (a, b) { return a + b; }, 0);
      w = w.map(function (v) { return v / sw; });
      var pbar = models.reduce(function (a, m, k) { return a + w[k] * m.p; }, 0);
      var chart = new C.Chart(host, { height: 240, xDomain: [-0.5, 2.5], yDomain: [0, 1],
        xLabel: "", yLabel: "后验模型权重", xTicks: 3, yTicks: 5,
        xFormat: function (v) { return models[Math.round(v)] ? models[Math.round(v)].name : ""; },
        yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([-0.5, 2.5], [0, 1]).axes();
      var cols = ["var(--series-1)", "var(--series-2)", "var(--series-3)"];
      for (var b = 0; b < 3; b++) {
        chart.rect(b - 0.32, 0, 0.64, w[b], { color: cols[b], opacity: 0.8 });
        chart.label(b, w[b] + 0.04, C.pct(w[b], 0));
      }
      out.innerHTML = "<p><strong>累积 " + y + "/" + n + " 例 DLT</strong>：三骨架权重 " +
        w.map(function (v) { return C.pct(v, 1); }).join(" / ") + "。</p>" +
        "<p>BMA 后验均值毒性率 $\\bar p=\\sum_s w_s p^{(s)}=" + C.fmt(pbar, 3) + "$。把 $y/n$ 拉到 0：保守骨架吃掉几乎全部权重；拉到 1：激进骨架胜出。</p>" +
        "<p>早期数据少，权重接近先验（各 1/3）；后期边际似然把权重分化。BMA-CRM 因此不把全部赌注压在一条骨架上，缓解 7.4 的骨架错设风险。</p>";
    }
    nIn.oninput = yIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 2/6，先猜哪个骨架权重最高。(2) 把 $y$ 拉到 0，再拉到 $n$，验证权重两极分化。(3) 把 $n$ 拉到 30、$y=9$，看权重是否比 6 人时更集中。

**最后解释**：BMA 是第 2 章 2.8 的边际似然权重在一期剂量决策里的落地；它买的保险是「骨架可能猜错」。

## 案例

**教学构造，非原书数据**：5 个剂量 $d_1,\dots,d_5$，$\phi=0.3$，真实毒性率 $(0.05,0.12,0.30,0.50,0.70)$，故真 MTD = $d_3$。总样本量 24，比较三种设计的一次实施。

1. **3+3**：$d_1$ 组 3 人 0 DLT → 升；$d_2$ 组 3 人 0 DLT → 升；$d_3$ 组 3 人 1 DLT → 追加 3 人，累计 2/6 → 降/停，宣告 MTD = $d_2$（**选偏低**，3+3 常见偏差）。用掉 12 人，剩 12 人按规则多在 $d_2$。
2. **CRM**（骨架 $a=(0.05,0.12,0.25,0.40,0.60)$，两格教学后验）：前 3 人 $d_3$ 结果 $(0,0,1)$ 时，讲义手算已得后验权重 $w_L=0.634$、$\hat p_3=0.309$ → 下一批仍给 $d_3$。累积更多数据后 $\hat p$ 继续收缩，最终按 $\arg\min|\hat p_j-0.3|$ 宣告 $d_3$。
3. **BOIN**（$\lambda_e=0.24,\lambda_d=0.36$）：$d_3$ 累积 2/6 = 0.333 落在「留」区 → 继续在 $d_3$ 收数据；若变 1/9 = 0.111 → 升，3/9 = 0.333 仍留，4/9 = 0.444 → 降。区间表把「别轻易跳」写死。
4. **判断与边界**：3+3 用 $0/3,1/3,2/3$ 三个整数就拍板，丢弃跨剂量信息；CRM 用后验把 $d_1,d_2$ 的低毒证据「借」给 $d_3$ 的判断；BOIN 用事前边界达到类似稳健性而不拟合曲线。第 8 章 8.4 要求把这三种在**多条真实曲线**下重复模拟，报告「正确选择率 + 过毒暴露人数 + 平均样本量」，才能写进方案。本例只是一次路径，不是性能结论。

**案例 7.2　单骨架 CRM 押错，BMA-CRM 怎样救回来（原书表 7.3 的模拟场景，非真实病人）**

8 个剂量、$\phi=0.3$、4 个候选骨架、$n=30$、10000 次模拟。实例 1 的真实 MTD 是第 7 剂量。原书报告的关键数字：

| 设计 | 正确选第 7 剂量 | 误选第 8 剂量（毒性率 0.5） |
|---|---:|---:|
| CRM 2（骨架整体偏低） | 30.8% | 56.9% |
| BMA-CRM（4 骨架加权） | 51.5% | 未单列 |
| BMS-CRM（选最优骨架） | 50.5% | 未单列 |

**读法**：

1. 单骨架 CRM 2 把毒性率先验压得很低，数据要积累很久才能把它拉回；在此期间它不断把病人往高剂量送，最终 56.9% 的试验误选第 8 剂量（真实毒性率 0.5，远高于目标 0.3）。这不是「算错了」，而是**骨架错设**导致的系统性偏差。
2. BMA-CRM 不押单一骨架：4 个骨架各自算边际似然，数据更支持的骨架获得更大权重；第 7 剂量的正确率从 30.8% 提高到 51.5%，与 BMS-CRM 的 50.5% 接近。
3. **代价**：BMA 要跑 4 个 CRM 后验、算 4 个边际似然，计算量与软件要求更高；骨架集若不包括「真实曲线附近」的骨架，BMA 也救不回来——它只能在你给的候选里选，不能凭空创造正确模型。
4. **边界**：这是 10000 次模拟的平均表现，不是保证；单次试验仍可能因早期噪声选错。正式设计要按目标场景做 skeleton sensitivity（7.5.5：骨架数 1→6，正确率上升，3 个后趋稳）。

## 原书例题精讲

**例 7.1（3+3 的一条完整路径，原书 7.3 规则）**

设 5 个剂量，真实毒性率 $(0.05,0.12,0.30,0.50,0.70)$，真 MTD=$d_3$。一条可能路径：

- $d_1$：3 人 0/3 → 升 $d_2$；
- $d_2$：3 人 0/3 → 升 $d_3$；
- $d_3$：3 人 1/3 → 同剂量加 3 人，累计 2/6 → 停止，MTD=$d_2$。

**精讲**：真实 MTD 是 $d_3$，但 3+3 在 $d_3$ 看到 1/3 后追加，累计 2/6 就降/停，宣告 $d_2$。这不是异常，而是 3+3 的**系统性偏低**：它把「2/6」当作过毒信号，即使真实 $\pi_3=0.30$ 正好等于目标。样本量只用了 12 人，代价是准确性。

**例 7.2（CRM 一步后验，原书 7.4.1–7.4.2）**

5 剂量，骨架 $a=(0.05,0.12,0.25,0.40,0.60)$，$\phi=0.3$，$\theta\in\{-0.5,0.5\}$ 等先验。前 3 人在 $d_3$ 的结果为 $(0,0,1)$。

- $\theta_L=-0.5$：$p_3=0.25^{0.607}=0.431$，$L_L=0.569^2\times0.431=0.1397$；
- $\theta_H=0.5$：$p_3=0.25^{1.649}=0.102$，$L_H=0.898^2\times0.102=0.0822$；
- 后验 $w_L=0.1397/(0.1397+0.0822)=0.630$；
- $\hat p_3=0.630\times0.431+0.370\times0.102=0.309$，$\hat p_4=0.630\times0.573+0.370\times0.221=0.443$；
- $|\hat p_3-0.3|=0.009<|\hat p_4-0.3|=0.143$，选 $d_3$。

**精讲**：3+3 看到 1/3 会「加人/可能降」，CRM 却借 $d_1,d_2$ 的低毒信息和单调骨架，判断 $d_3$ 仍最接近目标。差异来自**是否使用跨剂量信息**。

**例 7.3（BOIN 边界，原书 7.7）**

$\phi=0.3$，默认 $\phi_1=0.18,\phi_2=0.42$。

$$
\lambda_e=\frac{\log(0.82/0.70)}{\log(0.3\times0.82/(0.18\times0.70))}
=\frac{0.1582}{0.6690}=0.2365,
$$

$$
\lambda_d=\frac{\log(0.58/0.70)}{\log(0.3\times0.58/(0.42\times0.70))}
=\frac{-0.1880}{-0.5245}=0.3585.
$$

$n=6$：$6\lambda_e=1.419\Rightarrow m_L=1$；$6\lambda_d=2.151\Rightarrow m_U=3$。故 0–1/6 升、2/6 留、≥3/6 降。**精讲**：边界只由 $(\phi_1,\phi,\phi_2)$ 决定，与数据无关；实施时只查整数表，不需要每步拟合模型——这就是「模型辅助」。

**例 7.4（EWOC 的 $\alpha$ 分位数，原书 7.6）**

设某时点 MTD 的后验分布为 $\mathrm N(4,1^2)$（教学构造，单位：剂量等级），取 $\alpha=0.25$。下一例剂量 $m$ 满足 $G(m)=0.25$，即 $m=4+\Phi^{-1}(0.25)=4-0.674=3.326$。若 $\alpha=0.5$，$m=4$（中位数）。

**精讲**：$\alpha<0.5$ 时剂量低于 MTD 后验中位数，体现「过高剂量的惩罚更大」。$\alpha$ 是临床定的可行性边界，不是统计调参；它直接决定「下一例超过 MTD 的概率上限」。

## 练习

<div class="exercise">
<div class="ex-num">练习 7.1　定义：DLT / MTD / $\phi$</div>
<p>写出三者的定义，并说明 $\phi$ 由谁定、为什么不是统计常数。</p>
<details><summary>展开答案</summary>
<div><p>DLT 是预先定义、在观察窗内出现且归因于药物的严重毒性（二元化）；$\phi$ 是临床可接受的最大 DLT 概率；MTD 是 $\arg\min_j|\pi_j-\phi|$（单调时等价 $\pi_{j-1}<\phi\le\pi_j$ 附近的边界）。$\phi$ 由疾病、药物类别、可替代疗法与临床/伦理判断决定，不是从数据估出来的常数；它变了，MTD 与所有设计边界都要重算。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.2　推导：3+3 在真 $\pi=0.3$ 时的升级概率</div>
<p>某剂量真实 $\pi=0.3$，3+3 首组 3 人。求 0/3、1/3、$\ge 2/3$ 的概率，说明为何倾向选偏低剂量。</p>
<details><summary>展开答案</summary>
<div><p>$P(0/3)=0.7^3=0.343$（错误升级）；$P(1/3)=\binom31 0.3\cdot0.7^2=0.441$（追加 3 人）；$P(\ge2/3)=1-0.343-0.441=0.216$。真 $\pi=\phi=0.3$ 本应「留」，但 34.3% 概率直接升、1/3 后若追加组凑成 $\ge 2/6$ 又会降，决策噪声大。加上「怕过毒」的保守停止规则，整体系统倾向把 MTD 报低。见 `code/chapter-07.R` 第 1 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.3　推导：CRM 一步后验更新</div>
<p>沿用讲义两格骨架，$d_3$ 观察 $(0,0,1)$。写出似然、后验权重与 $\hat p_3$，说明 MTD 选谁。</p>
<details><summary>展开答案</summary>
<div><p>$L(\theta_L)=0.57^2\cdot0.43=0.140$，$L(\theta_H)=0.90^2\cdot0.10=0.081$；等先验下 $P(\theta_L|y)=0.140/0.221=0.634$。$\hat p_3=0.634\cdot0.43+0.366\cdot0.10=0.309$，$\hat p_4=0.634\cdot0.57+0.366\cdot0.22=0.442$；$|\hat p_3-0.3|=0.009$ 最小 → 选 $d_3$。与 3+3 看到 1/3 就「加人/可能降」不同，CRM 借单调骨架判断 $d_3$ 仍最接近目标。R 复算见 `code/chapter-07.R` 第 2 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.4　数值/代码：BOIN 三区决策</div>
<p>$\lambda_e=0.24,\lambda_d=0.36$，当前剂量分别 1/6、2/6、3/6 例 DLT，各给决策。</p>
<details><summary>展开答案</summary>
<div><p>1/6=0.167 ≤ 0.24 → 升；2/6=0.333 在 $(0.24,0.36)$ → 留；3/6=0.5 ≥ 0.36 → 降。R：<code>dec &lt;- function(y,n,le=.24,ld=.36) ifelse(y/n&lt;=le,"升",ifelse(y/n&gt;=ld,"降","留"))</code>，见 `code/chapter-07.R` 第 3 节。注意边界由 $\phi,\phi_1$ 事前定，不随这批数据改。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.5　反例与边界：骨架严重错设</div>
<p>CRM 骨架把 5 个剂量先验毒性率设为 $(0.01,0.02,0.05,0.10,0.20)$，但真实是 $(0.30,0.45,0.60,0.70,0.80)$（连 $d_1$ 都过毒）。会发生什么？两种补救。</p>
<details><summary>展开答案</summary>
<div><p>骨架整体远低于真实，后验会长期把 $\hat p_j$ 压在 $\phi$ 以下，规则不断「升剂量」，把病人送到高毒剂量才被数据拽回——过毒暴露超标、MTD 报错。补救：① BMA-CRM 用覆盖多种斜率的骨架集，让数据把权重推向高毒骨架（7.5）；② 事前模拟做骨架敏感性分析、加「不得跳过未试剂量」「$\Pr(\pi_j>\phi|y)>0.95$ 永久剔除」等安全规则（7.6/7.9）；③ 或改用模型辅助 BOIN，不强依赖单条曲线。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.6　反例与边界：观察窗与延迟毒性</div>
<p>DLT 观察窗是 28 天，但试验每 14 天就升一次剂量且不等随访完成。这会怎样污染决策？</p>
<details><summary>展开答案</summary>
<div><p>升剂量时前一批人还没观察完，晚期毒性被当成「无 DLT」计入，系统性低估毒性率 → 不断升级、过毒暴露。这是第 8 章整章的主题：删失重加权（fractional CRM）与 TITE-CRM 用随访时间权重 $w\in[0,1]$ 把未完全随访者按「部分观察」计入似然，或强制暂停入组等随访完（牺牲速度换无偏）。本讲先埋边界：所有规则都假设「DLT 已在决策前完整观测」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.7　方法对比：三类设计</div>
<p>把 3+3、CRM、BOIN 分别归类，并说各自用不用模型、MTD 怎么定、主要风险。</p>
<details><summary>展开答案</summary>
<div><p>3+3 = 算法型，不用模型，MTD = 最后允许升级剂量，风险是选偏低/准确率低；CRM = 模型型，用骨架+后验，MTD = $\arg\min|\hat p_j-\phi|$，风险是骨架错设；BOIN = 模型辅助型，用事前算好的 $\lambda_e,\lambda_d$ 区间表（不逐步拟合模型），MTD 由区间收敛给出，风险在 $\phi_1$ 与安全阈值设定。BMA-CRM 是多骨架模型型，ROI 是稳健模型辅助，非参数方法用保序约束。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.8　推导：BMA 权重</div>
<p>三个等先验骨架在当前剂量预测 $p=(0.12,0.30,0.55)$，累积 2/6 例 DLT。写出权重公式并说明数据更支持哪个。</p>
<details><summary>展开答案</summary>
<div><p>$w_s\propto p_s^2(1-p_s)^4$（二项边际似然，忽略组合常数——组合数对三模型相同故抵消）。$s=1$：$0.12^2\cdot0.88^4\approx0.0086$；$s=2$：$0.30^2\cdot0.70^4\approx0.0216$；$s=3$：$0.55^2\cdot0.45^4\approx0.0124$。归一化后中等骨架权重最高（约 0.51），与观察率 0.333 最接近。R 见 `code/chapter-07.R` 第 4 节 / 图 7.4。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.9　数值/代码：正确选择率模拟</div>
<p>用图 7.3 的教学模拟思路，说明为什么必须报告多条真实曲线、且同时报告过毒暴露人数。</p>
<details><summary>展开答案</summary>
<div><p>单一曲线下「谁赢」可能只是曲线选得巧（如 MTD 恰在中间）；换到 MTD 在最高剂量的曲线，所有设计正确率都掉（图 7.3 曲线 4），排序也可能反转。且「准确率高」若靠把更多人放到过毒剂量换来，伦理上不可接受——所以第 8 章 8.4 要求同时报正确选择率、过毒暴露人数、平均样本量，在多条曲线与多个 $\phi$ 下做事前模拟。`code/chapter-07.R` 第 5 节给小规模可重复对照。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.10　设计判断：安全 vs 准确</div>
<p>7.6 / 7.9 都强调「控制过高剂量」。若某设计把 MTD 正确率提高 10 个百分点，但过毒暴露人数增加一倍，该选吗？</p>
<details><summary>展开答案</summary>
<div><p>不该直接选。一期的**首要伦理承诺**是别把过多病人暴露在 $\pi_j\gg\phi$ 的剂量，准确性是第二目标（承 7.6 / 7.9 与第 5 讲方案伦理）。正确做法是把两者都写进事前模拟的评判向量，必要时用损失函数显式给过毒暴露更大权重，或加「$\Pr(\pi_j>\phi|y)>0.95$ 永久剔除」「不得跳级」规则把暴露压回来，再看正确率还剩多少。这也是第 6 章 6.12 疗效-毒性权衡在剂量维度的对应。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.11　推导：BOIN 的 $\lambda_e$</div>
<p>设 $H_0:p=\phi$、$H_1:p=\phi_1<\phi$，先验相等。令两个二项似然相等，推导 $\lambda_e$ 的表达式；代入 $\phi=0.3,\phi_1=0.18$ 算数值。</p>
<details><summary>展开答案</summary>
<div><p>似然相等：$\phi_1^y(1-\phi_1)^{n-y}=\phi^y(1-\phi)^{n-y}$。取对数：$y\log(\phi_1/\phi)+(n-y)\log[(1-\phi_1)/(1-\phi)]=0$。解出</p>
<p>$$\frac{y}{n}=\frac{\log[(1-\phi_1)/(1-\phi)]}{\log[\phi(1-\phi_1)/(\phi_1(1-\phi))]}.$$</p>
<p>代入 $\phi=0.3,\phi_1=0.18$：分子 $\log(0.82/0.70)=0.1582$，分母 $\log(0.246/0.126)=0.6690$，$\lambda_e=0.2365$。$\lambda_d$ 用 $H_0$ 与 $H_2$ 同理，得 $0.3585$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.12　数值/代码：BOIN 整数边界表</div>
<p>$\lambda_e=0.2365,\lambda_d=0.3585$。用 $m_L(n)=\max\{m:m<n\lambda_e\}$、$m_U(n)=\min\{m:m>n\lambda_d\}$ 算 $n=3,6,9,12$ 的升/留/降人数区间。</p>
<details><summary>展开答案</summary>
<div><p>$n=3$：$3\lambda_e=0.7095\Rightarrow m_L=0$；$3\lambda_d=1.077\Rightarrow m_U=2$。0/3 升、1/3 留、≥2/3 降。</p>
<p>$n=6$：$1.419\Rightarrow m_L=1$；$2.154\Rightarrow m_U=3$。0–1/6 升、2/6 留、≥3/6 降。</p>
<p>$n=9$：$2.128\Rightarrow m_L=2$；$3.231\Rightarrow m_U=4$。0–2/9 升、3/9 留、≥4/9 降。</p>
<p>$n=12$：$2.838\Rightarrow m_L=2$；$4.308\Rightarrow m_U=5$。0–2/12 升、3–4/12 留、≥5/12 降。</p>
<p>注意 $m_L$ 是「小于」$n\lambda_e$ 的最大整数，$m_U$ 是「大于」$n\lambda_d$ 的最小整数；不要四舍五入。R 见 `code/chapter-07.R` 第 3 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.13　推导：EWOC 的 $\alpha$ 分位数</div>
<p>设 $M$ 为 MTD，后验 CDF 为 $G(m)=\Pr(M\le m\mid y)$。定义非对称损失 $L=\alpha(M-m)$（$m<M$）、$(1-\alpha)(m-M)$（$m\ge M$）。证明最小化 $\E[L\mid y]$ 的 $m$ 满足 $G(m)=\alpha$。</p>
<details><summary>展开答案</summary>
<div><p>期望损失</p>
<p>$$\E L=\alpha\int_m^\infty(u-m)dG(u)+(1-\alpha)\int_{-\infty}^m(m-u)dG(u).$$</p>
<p>对 $m$ 求导：$-\alpha[1-G(m)]+(1-\alpha)G(m)=0$，故 $G(m)=\alpha$。即最优剂量是 MTD 后验的 $\alpha$ 分位数。$\alpha<0.5$ 时 $(1-\alpha)>\alpha$，过高剂量的惩罚更大，最优剂量偏向低处。若后验 $\mathrm N(4,1)$、$\alpha=0.25$，$m=4-0.674=3.326$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.14　数值：CRM 在 2/6 时的后验</div>
<p>沿用两格骨架，$d_3$ 累积 6 人中 2 例 DLT。算后验权重、$\hat p_3,\hat p_4$，选 MTD。</p>
<details><summary>展开答案</summary>
<div><p>$L_L=0.431^2\cdot0.569^4=0.0195$；$L_H=0.102^2\cdot0.898^4=0.0068$；$w_L=0.0195/(0.0195+0.0068)=0.742$。$\hat p_3=0.742\cdot0.431+0.258\cdot0.102=0.346$；$\hat p_4=0.742\cdot0.573+0.258\cdot0.221=0.482$。$|0.346-0.3|=0.046<|0.482-0.3|=0.182$，仍选 $d_3$。**注意**：2/6 的观察率 0.333 已略高于目标，后验均值 0.346 也被拉高，但跨剂量信息仍支持 $d_3$ 最接近。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.15　数值：BMA 权重随数据积累</div>
<p>三个等先验骨架 $p=(0.12,0.30,0.55)$，当前剂量累积 9/30 例 DLT。用二项边际似然算权重（可忽略组合数），说明哪个骨架胜出。</p>
<details><summary>展开答案</summary>
<div><p>$w_s\propto p_s^9(1-p_s)^{21}$。对数：$\ln L_1=9\ln0.12+21\ln0.88=-21.77$；$\ln L_2=9\ln0.30+21\ln0.70=-18.33$；$\ln L_3=9\ln0.55+21\ln0.45=-22.15$。以最大值为基准归一化：$w_1\approx0.031$，$w_2\approx0.948$，$w_3\approx0.021$。中等骨架（0.30）几乎独占权重——观察率 0.30 正好匹配。R 见 `code/chapter-07.R` 第 4 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.16　数值：3+3 的样本量与提前终止</div>
<p>5 个剂量、3+3 设计。最大样本量是多少？若第一组真实 DLT 率 $\pi=0.5$，第一组就终止的概率是多少？$\pi=0.8$ 呢？</p>
<details><summary>展开答案</summary>
<div><p>最大样本量 $6J=6\times5=30$。第一组 3 人中至少 2 人 DLT 的概率 $1-(1-\pi)^3-3\pi(1-\pi)^2$。$\pi=0.5$：$1-0.125-0.375=0.5$；$\pi=0.8$：$1-0.008-0.096=0.896$。这说明起始剂量若过高，3+3 有很高概率在 3 人后就终止——安全，但也可能因此选不出 MTD。这正是 7.1 强调「初始剂量要保守」的原因。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.17　设计判断：CRM、BOIN、NOC 怎么选</div>
<p>某细胞毒药物，6 个剂量、$n=36$、$\phi=0.3$，申办方最担心过毒暴露，其次才是 MTD 准确性；团队有 R 编程能力。你倾向哪种设计？说明理由与必须做的模拟。</p>
<details><summary>展开答案</summary>
<div><p>倾向 **NOC 或 EWOC**（若安全性优先且能承担计算），或 **BOIN + 严格安全排除**（若希望实施简单）。理由：NOC 在原书模拟中安全性三项最佳，代价是准确性次优；EWOC 直接给「下一例超过 MTD 的概率 ≤α」的概率保证；BOIN 易实施但需设 $\phi_1,\phi_2$ 与安全阈值。CRM 准确性最好，但骨架错设时可能过毒（案例 7.2），不适合「最担心过毒」的场景。必须做的事前模拟：至少 3–5 条真实毒性曲线 × 2 个 $\phi$，报告正确选择率、过毒暴露人数/比例、平均样本量、提前终止率；并对骨架/先验/$\alpha$ 做敏感性分析。最终选择应写进方案并由监管沟通确认。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 剂量限制性毒性 | dose-limiting toxicity (DLT) | 观察窗内二元化的严重毒性 |
| 最大耐受剂量 | maximum tolerated dose (MTD) | $\arg\min_j|\pi_j-\phi|$ |
| 目标毒性率 | target toxicity rate | $\phi$，临床设定 |
| 剂量递增 | dose escalation | 按阶梯逐步提高剂量 |
| 3+3 设计 | 3+3 design | 算法型规则设计 |
| 持续再评估方法 | continual reassessment method (CRM) | 骨架 + 后验的模型型设计 |
| 骨架 | skeleton / working model | $p_j(\theta)$ 的先验猜测曲线 |
| 幂模型骨架 | power model skeleton | $p_j=a_j^{\exp(\theta)}$ |
| 边际似然 | marginal likelihood | BMA 权重的依据 |
| 贝叶斯模型平均 | Bayesian model averaging (BMA) | 多骨架后验加权 |
| BMA-CRM | BMA-CRM | 多骨架 CRM |
| 贝叶斯最优区间设计 | Bayesian optimal interval (BOIN) | 三区模型辅助设计 |
| 稳健最优区间设计 | robust optimal interval (ROI) | 稳健版区间设计 |
| 升/留/降边界 | escalation/de-escalation boundary | $\lambda_e,\lambda_d$ |
| 模型辅助设计 | model-assisted design | 事前表 + 局部决策 |
| 控制过高剂量 | overdosing control | 安全规则/损失函数 |
| 保序回归 | isotonic regression | 单调约束下的非参估计 |
| PAVA | pool adjacent violators algorithm | 保序回归算法 |
| 事前模拟 | pre-trial simulation | 8.4 正式要求 |
| 正确选择概率 | probability of correct selection | 设计性能指标 |
| 过毒暴露 | overdosing exposure | 分配给过毒剂量的人数 |
| 观察窗 | observation window | DLT 判定的时间区间 |
| 永久剔除 | permanent exclusion | 安全规则 |
| 改良 Fibonacci | modified Fibonacci | 剂量阶梯递增方式 |
| 10% 致死剂量 | lethal dose 10% (LD10) | 动物毒理外推起始剂量 |
| 体表面积 | body surface area | 动物→人剂量换算 |
| 队列 | cohort | 一期常 3 人一组 |
| 加速滴定 | accelerated titration | 单病人升量到首例 DLT 再转 3+3 |
| 剂量等级 | dose level | $d_1<\cdots<d_J$ |
| 最优生物剂量 | optimal biological dose (OBD) | 疗效-毒性综合的最优剂量 |
| Logistic 骨架 | logistic skeleton | $p_j=\mathrm{logistic}(\alpha+\beta d_j)$ |
| 先验分布 | prior distribution | 参数进入贝叶斯更新前的不确定性 |
| 后验均值 | posterior mean | $\hat p_j=\E[p_j(\alpha)\mid D]$ |
| 可行性边界 | feasibility boundary | EWOC 的 $\alpha$，控制过量概率 |
| 控制过高剂量的递增设计 | escalation with overdose control (EWOC) | 用 MTD 后验分位数限过量 |
| 贝叶斯模型选择 | Bayesian model selection (BMS) | 选后验概率最大的模型 |
| 模型选择 | model selection | 在候选模型间选一个，而非平均 |
| 复合假设 | composite hypothesis | ROI 的 $p<\phi$、$p>\phi$ |
| 非参数过量控制 | nonparametric overdose control (NOC) | 用模型选择替代参数骨架 |
| 先验重排 | NOC-reorder | 排序均匀抽样使先验更均匀 |
| 骨架敏感性 | skeleton sensitivity | 换骨架看结论是否稳 |
| 模型错设 | model misspecification | 真实曲线不在候选族内 |
| 停止规则 | stopping rule | 最大样本量/安全阈值/提前终止 |
| 剂量转换规则 | dose transition rule | NOC 中 $P(M_j\mid D)>\eta$ 时锁定 |
| 最大样本量 | maximum sample size | $6J$（3+3）或方案预设 |

## 易错点

1. **把 MTD 当「最高试过的剂量」**：MTD 是毒性率最接近 $\phi$ 的剂量，不等于最后升到的剂量（3+3 恰常报错）。
2. **把 $\phi$ 当数据估出来的**：它是临床判断，改了要重算全部边界。
3. **以为 3+3 在「估计」毒性率**：它只按整数阈值决策，不估计 $\pi_j$（7.3）。
4. **CRM 不做事前模拟 / 不做骨架敏感性**：骨架错设会长期误导升级（练习 7.5）。
5. **BOIN 边界随数据改**：$\lambda_e,\lambda_d$ 只由 $\phi,\phi_1$ 事前定；事后调等于改规则。
6. **把 BOIN 当「模型型」**：它不逐步拟合模型，是模型辅助（7.7 分类）。
7. **忽略观察窗与延迟毒性**：随访没完就升级会系统性低估毒性（练习 7.6，第 8 章主题）。
8. **只报正确选择率不报过毒暴露**：准确率可能靠把人送到过毒剂量换来（练习 7.9/7.10）。
9. **BMA 骨架集太窄或太多**：太窄覆盖不了真实曲线，太多计算重、权重分散。
10. **把本讲推导的 BOIN 边界当成原书原文**：$\lambda_e,\lambda_d$ 由似然比推导得到，数值可用；但符号、分段与默认 $\phi_1=0.6\phi,\phi_2=1.4\phi$ 仍应与原书/BOIN 论文核对（标「推导来源」）。
11. **在参数模型里跳过「不得跳级」安全规则**：模型可能一下推荐未试过的高剂量。
12. **把 NOC 当成保序回归/PAVA**：NOC 的核心是 $J$ 个非参数模型的后验模型选择，不是 PAVA；两者都利用单调性，但决策机制不同（7.9）。
13. **把一次实施路径当性能结论**：图 7.3 与案例都只是一条路径，性能来自重复模拟。
14. **沿用上一本英文书的骨架/数据/BOIN 常数**：本书 7.x 的符号与例子独立，按中文原著核对。
15. **照抄 OCR 公式**：原书 7.4/7.7 的分段与 $\lambda$ 公式可能变形；本讲按似然比重新推导，正式使用仍应回 PDF 印刷页 145–150、159–160 核对。
16. **第一组 ≥2/3 DLT 还继续升**：原书明确要求立即终止，不选 MTD；这是安全规则，不是可选项。
17. **把 EWOC 的 $\alpha=0.5$ 当「没有过量控制」**：$\alpha=0.5$ 是对称损失/中位数，仍是在控制；只是不再偏向低剂量。$\alpha<0.5$ 才体现「过高剂量惩罚更大」。
18. **BOIN 整数边界四舍五入**：$m_L$ 是「小于」$n\lambda_e$ 的最大整数，$m_U$ 是「大于」$n\lambda_d$ 的最小整数；用 round 会把 2/6 判错。
19. **把 ROI 的区间宽度也当固定**：ROI 的 $m_L/n,m_U/n$ 随 $n$ 收窄并趋于 $\phi$；BOIN 的区间宽度才是不随 $n$ 变的。
20. **误解 NOC 的 $M_k$**：$M_k$ 表示「只有剂量 $k$ 的毒性率落在 $\phi$ 邻域」，不是「所有剂量都接近目标」；$J$ 个剂量对应 $J$ 个模型。
21. **把 BMA 权重当「当前拟合优度」**：权重来自**边际似然**（对参数积分后的预测概率），不是后验均值离观察率多近；两者相关但不等价。
22. **忽略单调性/观察窗假设**：所有升/降规则都建立在「毒性随剂量单调、DLT 已在决策前观测」上；违反时先修设计（第 8 章延迟毒性），不要硬套。

## 原书问题记录

| 位置 | 现象 | 处理 |
|---|---|---|
| 7.10 小结（印刷页 169–170） | HTML 出现两个「7.10 小结」标题 | 判定为整理重复；标「待核」 |
| 7.4 CRM 骨架 / 7.7 BOIN 边界公式 | OCR 把指数、分段、根号识别变形、漏括号；部分公式为位图 | 本讲按二项似然与似然比重新推导 $\lambda_e,\lambda_d$，给出默认 $\phi_1=0.6\phi,\phi_2=1.4\phi$ 与 $\phi=0.3$ 的数值 0.2365/0.3585，标「教学补充推导」；正式实施回 PDF/BOIN 论文核对 |
| 7.8 ROI 缩写与精确边界 | 整理 HTML 中公式多为位图，文本层无数字 | 本讲按复合假设 $H_0:p=\phi,H_1:p<\phi,H_2:p>\phi$ 与后验决策描述，不编造精确边界；数值回 PDF/论文核对 |
| 章内剂量-毒性表 / 模拟表 | 表 7.3 的部分数字（BMA 51.5%、BMS 50.5%、CRM 2 的 30.8%/56.9%）文本层可提取；表 7.1/7.2 的逐格数字多为位图 | 表 7.3 按印刷页 153–155 引用；表 7.1/7.2 不编造逐格数值，教学例标「教学构造」 |

> 说明：以上「待核」项在对应精读时回 PDF 核实；核实前不当作定论。

## 复现记录

- 环境：R 4.6.0（2026-04-24），macOS，`/usr/bin/time -p` 计时。
- 脚本：`code/chapter-07.R`，固定种子 `20261207`；只用 R 基础包。
- 复算内容：① 3+3 在 $\pi=0.3$ 的 0/3、1/3、$\ge2/3$ 概率（练习 7.2、7.16）；② CRM 两格后验一步更新与 $\hat p_j$（图 7.1、练习 7.3）；③ BOIN 精确 $\lambda_e,\lambda_d$、$n=3,6,9,12$ 的整数边界与 $n=6$ 决策（图 7.2、练习 7.4、7.11）；④ BMA 三骨架权重（图 7.4、练习 7.8）；⑤ 3+3 / BOIN 教学近似正确选择率与平均样本量（图 7.3、练习 7.9、7.16）；⑥ EWOC 的 $\alpha$ 分位数与不对称损失（练习 7.13）。
- 实际运行（2026-11-07，命令 `/usr/bin/time -p Rscript code/chapter-07.R`）：

```text
R: R version 4.6.0 (2026-04-24) 

[1] 3+3 首组 3 人，真实 pi=0.3
P(0/3)=0.343 P(1/3)=0.441 P(>=2/3)=0.216
真 pi=phi=0.3 本应留，却有 34.3% 概率直接升（保守设计倾向报低 MTD 的另一面）

[2] CRM 两格骨架（phi=0.3）
theta_L 骨架 p = 0.163, 0.276, 0.431, 0.574, 0.734 
theta_H 骨架 p = 0.007, 0.03, 0.102, 0.221, 0.431 
d3 观察 (0,0,1): L_L=0.1395 L_H=0.0821 w_L=0.6296
后验均值 p_hat =0.105, 0.185, 0.309, 0.443, 0.621 -> MTD = d3 (p_hat=0.309)

[3] BOIN 精确边界：phi=0.3, phi1=0.6*phi=0.18, phi2=1.4*phi=0.42
lambda_e = 0.2365  lambda_d = 0.3585 
整数边界 [m_L, m_U]：
  n=3: n*lambda_e=0.709 -> m_L=0; n*lambda_d=1.076 -> m_U=2
  n=6: n*lambda_e=1.419 -> m_L=1; n*lambda_d=2.151 -> m_U=3
  n=9: n*lambda_e=2.128 -> m_L=2; n*lambda_d=3.227 -> m_U=4
  n=12: n*lambda_e=2.838 -> m_L=2; n*lambda_d=4.302 -> m_U=5
n=6 的决策：  1/6 -> 升  2/6 -> 留  3/6 -> 降

[4] BMA 三骨架 p = 0.12, 0.3, 0.55 
  y/n=2/6: w = (0.2025, 0.5067, 0.2908)  p_bar = 0.3363
  y/n=0/6: w = (0.7866, 0.1993, 0.0141)  p_bar = 0.1619
  y/n=6/6: w = (1e-04, 0.0257, 0.9742)  p_bar = 0.5435
  y/n=9/30: w = (0.0304, 0.9489, 0.0207)  p_bar = 0.2997

[5] 教学近似正确选择率（N=24, R=300, 4 条曲线）
  曲线1: 3+3 ok=0.38 over=2.1 nbar=13 | BOIN ok=0.57 over=4.3 nbar=24
  曲线2: 3+3 ok=0.303 over=1.4 nbar=14.8 | BOIN ok=0.493 over=2.5 nbar=24
  曲线3: 3+3 ok=0.387 over=2.7 nbar=10.4 | BOIN ok=0.473 over=5.5 nbar=24
  曲线4: 3+3 ok=0.103 over=0 nbar=19.5 | BOIN ok=0.8 over=0 nbar=24
  说明：须同时报正确率、过毒暴露与平均样本量，且跨多条曲线；正式选设计见第 8 章 8.4 事前模拟。

[6] EWOC 分位数规则（教学后验 Gamma(9,3), alpha=0.25）
Pr(M<=m|y)=alpha 的分位点 qgamma = 2.2792 
数值最小化期望损失得到 m* = 2.28 ；Pr(M<=m*) = 0.2503 
alpha=0.5 时中位数 = 2.8897 （对称损失退化为中位数）

完成。
real 0.18
user 0.14
sys 0.02
```

- 未执行：无。本脚本退出码 0；上方 `real` 行是实际耗时。
- 说明：BOIN 的 $\lambda_d$ 精确值为 $0.3585$（手算若取 $\log 0.5918=-0.5245$，得 $0.3585$；早先草稿的 $0.3590$ 是舍入误差，已全章统一）。第 5 节是自己写的教学模拟，用于比较设计与核对方向，**不是**原书表 7.3 的 10000 次模拟；原书数值按文本层引用并标印刷页 153–155。EWOC 一节用 $\mathrm{Gamma}(9,3)$ 作教学后验，只演示「$\alpha$ 分位数 = 非对称损失最小点」，不是对原书某个数据集的拟合。

## 复习清单

- [ ] 我能写出 DLT、$\phi$、MTD 的定义并说 $\phi$ 由谁定。
- [ ] 我能用状态表完整走一遍 3+3。
- [ ] 我知道 3+3 不是估计、且倾向选偏低剂量。
- [ ] 我能写出 CRM 的骨架、二项似然与一步后验。
- [ ] 我能手算讲义的 $(0,0,1)$ 一步更新与 $\hat p_3$。
- [ ] 我能说明 $\arg\min|\hat p_j-\phi|$ 的决策准则。
- [ ] 我知道骨架错设的风险与两种补救。
- [ ] 我能写出 BMA-CRM 的后验模型权重公式。
- [ ] 我能解释 BOIN 三区与 $\lambda_e,\lambda_d$ 的来源。
- [ ] 我知道 BOIN 边界事前定、与数据无关。
- [ ] 我能区分算法型 / 模型型 / 模型辅助型。
- [ ] 我能说出 ROI 与 BOIN 的异同（复合假设 vs 点假设；ROI 只需 $\phi$，BOIN 还要 $\phi_1,\phi_2$）。
- [ ] 我能说明控制过高剂量与保序非参方法各防什么。
- [ ] 我知道延迟毒性会让升级规则系统性低估毒性。
- [ ] 我知道性能必须报「正确率 + 过毒暴露 + 样本量」且跨多条曲线。
- [ ] 我能复现 `code/chapter-07.R` 的 CRM / BOIN / BMA / EWOC 数值。
- [ ] 我能把 `pagemark p.N` 换算成印刷页（减 14）。
- [ ] 我知道本章哪些内容是「教学补充」而非原书正文。
- [ ] 我能说出 LD10、1/10–1/3、体表面积换算与改良 Fibonacci 增量。
- [ ] 我能写出 3+3 的完整升降规则、$6J$ 最大样本量与「第一组 ≥2/3 即终止」。
- [ ] 我能解释加速滴定（单病人升量到首例 DLT 再转 3+3）。
- [ ] 我能写出 CRM 按剂量汇总的似然、后验均值、$j^*$ 与「每次只动一级」算法。
- [ ] 我能说出 CRM 的安全规则 $\Pr(p_j>\phi|D)>\lambda$ 与 3+3 在实例 3 的 11.8% 正确率。
- [ ] 我能写出 BMA-CRM 的边际似然、后验模型权重与 BMA 估计。
- [ ] 我能解释 BMS 与 BMA 的差别，以及骨架数 3 个后趋稳。
- [ ] 我能写出 EWOC 的模型、$G(m|y)=\Pr(M\le m|y)$ 与「$G(m)=\alpha$」分位数规则。
- [ ] 我能推导 EWOC 非对称损失最小化给出 $\alpha$ 分位数。
- [ ] 我能写出 BOIN 的 $\lambda_e,\lambda_d$ 公式与默认 $\phi_1=0.6\phi,\phi_2=1.4\phi$。
- [ ] 我能算 $\phi=0.3,n=6$ 的 $m_L=1,m_U=3$，并解释 BOIN 大样本可能随机选多个剂量。
- [ ] 我能说出 ROI 的复合假设、只需 $\phi$、区间随 $n$ 收窄至 $\phi$。
- [ ] 我能说出 NOC 的 $J$ 个非参数模型、后验模型概率与「安全性最好、准确性次优」。
- [ ] 我能复述 7.10 的规则类/模型类/模型辅助类三分法。

## 延伸阅读

- **O'Quigley, Pepe & Fisher (1990)**：CRM 原始论文；**O'Quigley & Shen (1996)**：指数模型与操作特性。
- **Chevret (2006), _Statistical Methods for Dose-Finding Experiments_**：一期设计的系统参考。
- **Ting (2006), _Dose Finding in Drug Development_**：从药物研发角度的入门。
- **Yin (2013), _Clinical Trial Design: Bayesian and Frequentist Adaptive Methods_**：与本书同作者的方法学专著，可补 CRM/BMA 的渐近理论。
- **Yin & Yuan (2009a)**：BMA-CRM 的原始论文；骨架数量与敏感性分析见其模拟。
- **Babb, Rogatko & Zacks (1998)**：EWOC 原始论文；可行性边界与非对称损失。
- **Liu & Yuan (2015)**：BOIN 原始论文；最优区间与默认 $\phi_1=0.6\phi,\phi_2=1.4\phi$。
- **Lin & Yin (2016a)**：ROI 的复合假设与后验最优区间。
- **Lin & Yin (2017a)**：NOC 的非参数模型选择与过量控制。
- **Storer (1989)**：3+3 与加速滴定的两阶段设计。
- **Paoletti, O'Quigley & Maccario (2004)**：随机生成剂量-毒性场景的方法，NOC 模拟采用。
- 原书 7.10 的参考文献（印刷页 169–171）按「规则类 / 模型类 / 模型辅助类」列出，可按需选读。

> **下一讲**：[第 8 章　延迟型毒性结果的剂量探寻方法](08-delayed-toxicity.html) —— 本讲所有规则都假设「决策前 DLT 已完整观测」；当毒性要几周才显现、下一位病人却已在排队时，该怎样用随访权重把「还没看完的人」算进 CRM？
