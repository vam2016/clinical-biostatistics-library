# 第 8 章　延迟型毒性结果的剂量探寻方法

> **一句话地图**：第 7 章所有设计（3+3、CRM、BOIN）都偷偷假设「给下一批病人定剂量之前，上一批人的 DLT 已经看完」。可真实的细胞治疗、放疗、免疫治疗里，毒性可能要 6–12 周才显现，而下一位病人下周就要入组。本章专门处理这个「决策追不上观察」的裂缝：删失重加权 → 分数化 CRM → 时间跟进型 CRM（TITE-CRM）→ 试验模拟。原书只有 7 页，但它是把第 7 章落地到真实试验的必经一步，不因篇幅短而压缩。先修：第 7 讲 CRM、第 4 讲删失、第 2 讲后验。

## 学习目标

读完这一讲，你应该能够：

1. 说清「延迟毒性」为什么会同时造成**信息缺失**与**入组暂停**两难；
2. 用 $\lambda\tau$ 估算决策时的悬置人数，并判断暂停入组的时间代价；
3. 区分行政性删失与信息性删失，说明加权方法依赖哪一个；
4. 推导删失者的条件 DLT 概率 $q_i$ 与 KM 形式 $\hat q_i$；
5. 写出分数化数据 $y_i$（1 / 0 / $\hat q_i$）与 $\hat p_j=\frac1{n_j}\sum y_i$；
6. 写出 fCRM 的指数模型、分数幂似然与启动阶段；
7. 写出 TITE-CRM 的权重 $w_i=u_i/\tau$ 与加权二项似然；
8. 说清 fCRM 的 $q$ 与 TITE 的 $w$ 为什么方向相反、不能互换；
9. 手算 A/B/C 三人例在 fCRM 与 TITE 下的 $w_L$ 与 $\hat p_3$；
10. 说出「把未完访者当 0」的偏倚方向与后果；
11. 列出 8.4 模拟必须扫的场景与指标，并解释原书实例 1 的 +10 个百分点；
12. 根据窗长、入组速率与实现能力在 fCRM、TITE、暂停之间做设计判断。

## 先修检查

| 概念 | 在哪补 | 一句话回顾 |
|---|---|---|
| CRM 骨架与后验 | 第 7 讲 7.4 | $L(\theta)=\prod p_j(\theta)^{y_i}[1-p_j(\theta)]^{1-y_i}$ |
| 二项似然与 Beta 后验 | 第 2 讲 2.2.2 | 伪计数随 DLT 累加 |
| 右删失 | 第 4 讲 4.1 | 事件尚未发生，但已贡献部分观察时间 |
| 目标毒性率 $\phi$ / DLT 窗 | 第 7 讲 7.1 | 观察窗内二元化的严重毒性 |
| 事前模拟 | 第 7 讲 7.10 | 正确选择率 + 过毒暴露 + 样本量 |

> **先修补课（约 12 行）**：设 DLT 观察窗长度 $T$（如 28 天）。病人 $i$ 在剂量 $d_{(i)}$ 入组，到决策时刻已随访 $u_i\in[0,T]$。若 $u_i=T$ 且已发生 DLT，$y_i=1$；若 $u_i=T$ 且无 DLT，$y_i=0$；若 $u_i<T$ 且尚未发生 DLT，**结果未知**——既不能算 0（会低估毒性），也不能算 1。第 7 章的二项似然只接受 0/1，于是必须改造。核心工具是引入权重 $w_i=u_i/T\in[0,1]$（或其推广），把「部分观察」以**期望**的方式塞进似然。这与第 4 章右删失的哲学一致：删失者贡献「到删失为止未发生事件」的信息，只是这里把它折算成 0 与 1 之间的分值。**代价**：权重是模型假设，假设错了会有偏；收益是不必暂停入组。

---

## 8.1 延迟效应与数据缺失

> **阅读层级**：主线必读。原书印刷页 172–173（PDF 186–187）。

**临床问题**：CAR-T 的细胞因子释放综合征、免疫检查点抑制剂的迟发肝炎、放疗的晚期纤维化，常在给药后数周才达峰。若每 2 周就升一次剂量，前一批人的观察窗还没关，决策却要做。

三种朴素处理，各带一个坑：

| 处理 | 做法 | 后果 |
|---|---|---|
| 暂停入组 | 每批等满 $T$ 再定下一批 | 无偏，但试验时间成倍拉长、费用高、病人被拒之门外 |
| 当作无 DLT | 未随访完者记 $y=0$ | **系统性低估毒性** → 规则不断升级 → 过毒暴露（练习 8.5） |
| 只用完访者 | 丢弃未完访者的信息 | 浪费数据、样本量缩水，且完访者可能不具代表性 |

> **教学补充 / 领域共识**：延迟毒性不是「缺失数据」那么简单——它是**行政性删失**（administrative censoring），删失机制由入组日历决定、与病人预后无关，因此在「给定已观察历史」的条件下可视为非信息性删失。这一点是使用加权似然的正当性基础；若因「病人感觉不适而提前退出」造成删失，则与毒性相关，属于信息性删失，本章方法会失效。

**两难的量化**：设入组速率 $\lambda$ 人/周、窗长 $T$ 周，则任意决策时刻平均有 $\lambda T$ 人尚未完访。$T=8$ 周、$\lambda=1$ 人/周时，稳态下有约 8 人「悬着」——在总样本 24–30 的一期试验里，这是三分之一的信息。**教学构造，非原书数据**：这个量级说明「暂停」的代价不可忽略，也说明「当作 0」的偏倚不可忽略。

## 8.2 分数化 CRM

> **阅读层级**：主线必读（8.2.2）；推导选读（8.2.1 的 $q_i$ 与 KM 估计）。原书印刷页 173–175（PDF 187–189）。

### 8.2.1 删失数据的重新加权

设第 $i$ 名病人的 DLT 发生时间为 $S_i$，观察窗为 $[0,\tau]$；到「给下一组病人定剂量」的时刻，该病人已随访 $u_i\le\tau$。记剂量 $j$ 的全窗 DLT 概率为
$$
\pi_j=\Pr(S_i\le\tau\mid d_i=j),
$$
并记**条件于「最终会发生 DLT」**的毒性时间分布为 $F(t)=\Pr(S_i\le t\mid S_i\le\tau)$，于是 $F(\tau)=1$。若病人在 $u_i<\tau$ 时仍未出现 DLT，则他属于「删失」；但他**最终会判为 DLT** 的条件概率不是 0，也不是 1，而是

$$
q_i=\Pr(S_i\le\tau\mid S_i>u_i)
=\frac{\pi_j\,[1-F(u_i)]}{1-\pi_j F(u_i)}.
\tag{8.1}
$$

**推导**：在「随访到 $u_i$ 仍无 DLT」的条件下，有两种互斥可能——① 该病人本来就不会在窗内发生 DLT，概率 $1-\pi_j$；② 会在 $(u_i,\tau]$ 发生，概率 $\pi_j[1-F(u_i)]$。两者之和 $1-\pi_jF(u_i)$ 是「到 $u_i$ 仍无 DLT」的总概率；其中只有第②部分最终判为 DLT，故条件概率为上式。**两个端点**：$u_i=0$ 时 $q_i=\pi_j$（新病人只有先验信息）；$u_i=\tau$ 时 $q_i=0$（已完整随访、确实无 DLT）。$q_i$ 随 $u_i$ 单调下降，形状由 $F$ 与 $\pi_j$ 共同决定。

> **等价写法（Kaplan–Meier 形式）**：令 $S(t)=\Pr(S>t)$ 为**未条件化**的毒性时间生存函数，则 $S(\tau)=1-\pi_j$，且
> $$
> q_i=\frac{S(u_i)-S(\tau)}{S(u_i)}.
> $$
> 这与 (8.1) 完全等价：把 $S(u)=1-\pi F(u)$、$S(\tau)=1-\pi$ 代入即可。实际计算时用 KM 估计 $\hat S(t)$ 替换 $S(t)$，得
> $$
> \hat q_i=\frac{\hat S(u_i)-\hat S(\tau)}{\hat S(u_i)}.
> \tag{8.2}
> $$
> KM 的风险集包含所有已入组病人，DLT 为事件，随访到 $\tau$ 仍无 DLT 者在 $\tau$ 处删失。这样 $q_i$ 同时利用了「事件发生时间」和「随访时长」，而不是只数 0/1。

**分数化数据**：把每名病人的反应记成
$$
y_i=\begin{cases}
1, & \text{已观察到 DLT},\\
0, & \text{完整随访到 }\tau\text{ 且无 DLT},\\
\hat q_i, & \text{随访 }u_i<\tau\text{、尚无 DLT（删失）}.
\end{cases}
\tag{8.3}
$$
于是剂量 $j$ 的毒性概率估计就是**分数化比例**
$$
\hat p_j=\frac{1}{n_j}\sum_{i:d_i=j} y_i.
\tag{8.4}
$$
若所有 $y_i$ 都是 0/1，(8.4) 就是普通二项比例；若有人删失，就把他按 $\hat q_i$ 个「期望事件」计入分子、仍按 1 个人计入分母。**注意**：$\hat q_i$ 是**事件概率**，不是「已观察到的安全比例」；它从 $\pi_j$ 出发、随随访时间下降，与 TITE-CRM 的「暴露权重」方向相反（见 8.3）。

**可手算例子**（教学构造）：$\pi_j=0.3$，$u_i=0.5\tau$。若毒性在窗内均匀发生，$F(u)=u/\tau=0.5$，
$$
q_i=\frac{0.3\times0.5}{1-0.3\times0.5}=\frac{0.15}{0.85}=0.1765.
$$
若毒性强烈迟发，取 $F(u)=(u/\tau)^4=0.0625$，则
$$
q_i=\frac{0.3\times0.9375}{1-0.3\times0.0625}=\frac{0.28125}{0.98125}=0.2866.
$$
迟发使 $q_i$ 更接近 $\pi_j$：随访过半仍没看到事件，并不能说明他安全，因为危险期还没到。这正是 fCRM 相对「线性权重」的 information gain。

> **教学补充 / 作者观点**：原书引用 Efron (1967) 与 Portnoy (2003) 指出，KM 重加权继承了非参数最大似然估计的相合性与有效性。直观上，它把「删失者还携带多少事件信息」交给数据中的事件时间分布去回答，而不是人为假定一个线性比例。代价是：KM 需要**独立删失**（行政性删失满足），且早期事件少时 $\hat S$ 方差大。

### 8.2.2 分数化 CRM（fractional CRM）

把 (8.4) 的分数化计数推广到 CRM 骨架。设 $s_1<\cdots<s_J$ 为预先给定的骨架，剂量 $j$ 的毒性率为
$$
p_j(\alpha)=s_j^{\exp(\alpha)},\qquad j=1,\dots,J,
\tag{8.5}
$$
其中 $\alpha\in\mathbb R$ 是未知参数（第 7 讲 7.4 的指数模型）。用 (8.3) 的分数化 $y_i$ 构造**分数幂似然**
$$
L(\alpha)=\prod_{i=1}^n p_{j(i)}(\alpha)^{y_i}\,[1-p_{j(i)}(\alpha)]^{1-y_i}.
\tag{8.6}
$$
当 $y_i\in\{0,1\}$ 时它就是普通二项似然；当 $y_i=\hat q_i\in(0,1)$ 时，该病人贡献 $p^{\hat q_i}(1-p)^{1-\hat q_i}$——一个「按事件概率打折」的似然因子。后验为 $\pi(\alpha\mid\mathcal D)\propto L(\alpha)\pi_0(\alpha)$，再取 $\hat p_j=\int p_j(\alpha)\pi(\alpha\mid\mathcal D)\,d\alpha$，按 $\arg\min_j|\hat p_j-\phi|$ 选剂量。

**启动阶段**：原书明确要求，试验最开始要**完整随访**每名病人，直到出现第一例 DLT，才正式启动 fCRM。原因很实际：KM 在零事件时无法估计 $S(t)$，$\hat q_i$ 没有定义；先积累至少一个事件，分数化才有依据。启动阶段通常按 3+3 或固定升级走，第一例 DLT 出现后再切换到 fCRM。

**算法**（与 7.4 的 CRM 相同，只把 $y_i$ 换成 (8.3)）：
1. 当前剂量 $j$，入组 3 人，随访到决策时刻；
2. 用全部病人重算 KM $\hat S$ 与 $\hat q_i$；
3. 最大化 (8.6) 得 $\hat\alpha$，算 $\hat p_1,\dots,\hat p_J$；
4. 选 $\hat p_j$ 最接近 $\phi$ 的剂量；**不跳级**（一次最多升/降一级）；
5. 若 $\Pr(p_j>\phi\mid\mathcal D)>\lambda$，降一级（安全规则）；
6. 重复，直到样本量用完；最终 MTD 为 $\hat p_j$ 最接近 $\phi$ 的剂量。

**可手算例子（修正后的三人例）**：$d_3$ 的两格骨架为 $p_L=0.43,p_H=0.10$，$\phi=0.3$，$\pi_3=0.3$，毒性均匀发生（$a=1$）。三名 $d_3$ 病人：
- A：完访且 DLT → $y_A=1$；
- B：完访无 DLT → $y_B=0$；
- C：随访 $0.5\tau$ 无 DLT → $y_C=\hat q=0.1765$。

fCRM 的 log 似然（用骨架精确值 $p_L=0.431,p_H=0.101$）：
$$
\ell_L=\ln0.431+\ln0.569+0.1765\ln0.431+0.8235\ln0.569=-2.019,
$$
$$
\ell_H=\ln0.101+\ln0.899+0.1765\ln0.101+0.8235\ln0.899=-2.885.
$$
差 $0.866$，等先验下 $w_L=1/(1+e^{-0.866})=0.704$。若改用 **TITE-CRM** 的线性权重（C 记 $w=0.5,y=0$），则 $\ell_L=-1.688,\ell_H=-2.447$，$w_L=0.681$；若把 C **当作完全无 DLT**，$w_L=0.630$。三种处理对同一名「随访一半、尚无事件」的病人给出了不同的后验权重——**方法差异全在「这半个人算多少事件」**。

> **边界**：$\hat q_i$ 依赖 KM 与独立删失；若病人因「感觉不适」提前退出（信息性删失），$\hat S$ 会有偏，fCRM 也跟着偏。若毒性时间分布 $F$ 与真实不符，KM 会从数据中估计它，比人为指定线性权重稳健；但事件很少时估计噪声大，需先验平滑或启动阶段。

## 8.3 时间跟进型 CRM（TITE-CRM）

> **阅读层级**：主线必读（8.3 结论）；推导选读（加权二项似然）。原书印刷页 175–177（PDF 189–191）。

### 8.3.1 加权二项似然

TITE-CRM（Cheung 和 Chappell, 2000）走一条更简单的路：不估计 $q_i$，而是把「尚未发生 DLT」的病人按随访比例**降权**，并暂时当作无 DLT。权重定义为
$$
w_i=\begin{cases}
1, & \text{已观察到 DLT},\\
u_i/\tau, & \text{随访 }u_i\le\tau\text{、尚无 DLT},
\end{cases}
\qquad
y_i=\begin{cases}
1, & \text{已观察到 DLT},\\
0, & \text{尚未观察到 DLT}.
\end{cases}
\tag{8.7}
$$
加权二项似然为
$$
L(\alpha)=\prod_{i=1}^n p_{j(i)}(\alpha)^{y_i}\,[1-p_{j(i)}(\alpha)]^{w_i-y_i}.
\tag{8.8}
$$
已观察到 DLT 者贡献 $p$；随访一半尚无 DLT 者贡献 $(1-p)^{0.5}$——相当于「半个无事件」；随访满 $\tau$ 无 DLT 者 $w=1$，贡献完整的 $(1-p)$。**注意**：删失者在 (8.8) 中被当作 $y=0$，只是权重小于 1；这与 fCRM 的 $p^{q}(1-p)^{1-q}$ 是两种不同的填补。

**可手算例子**：同上 A/B/C，C 的 $w=0.5,y=0$：
$$
\ell_L=\ln0.431+\ln0.569+0.5\ln0.569=-1.688,\quad
\ell_H=\ln0.101+\ln0.899+0.5\ln0.899=-2.447,
$$
$w_L=0.681$。与 fCRM 的 $0.704$ 相差 $0.023$——单步不大，但多批累积会改变升降方向。

**权重还能怎么选**：$w=u/\tau$ 是均匀权重；也可以取 $w=(u/\tau)^\gamma$、阶跃权重（$u<c\tau$ 时 $w=0$），甚至让权重依赖 $\alpha$。原书的态度很谨慎：实际中很难判断哪种权重更优；均匀权重简单，但在所有剂量上用同一模式，没有利用剂量信息；fCRM 的 KM 权重更严谨，继承了非参数估计的相合性与有效性。

### 8.3.2 fCRM 与 TITE-CRM 的分工

| 维度 | fCRM（分数化 CRM） | TITE-CRM |
|---|---|---|
| 删失者记什么 | 分数事件 $y_i=\hat q_i\in(0,1)$ | 无事件，但权重 $w_i=u_i/\tau$ |
| 似然因子 | $p^{\hat q_i}(1-p)^{1-\hat q_i}$ | $(1-p)^{u_i/\tau}$ |
| 权重来源 | KM 估计的毒性时间分布 | 人为指定的随访比例 |
| 关键假设 | 独立删失；KM 可估 | 权重形式正确；删失≈无 DLT 打折 |
| 优点 | 利用事件时间，理论性质好 | 简单、无需 KM、易实施 |
| 缺点 | 早期事件少时 $\hat q$ 噪声大；需启动阶段 | 忽略剂量与时间分布；迟发毒性下仍可能低估 |
| 原书模拟 | 实例 1 正确率高约 10 个百分点 | 实例 1 常选第 5 剂量而非第 6 |

> **作者观点**：原书把 fCRM 放在 8.2、TITE-CRM 放在 8.3，并在 8.3.1 末尾明确比较：fCRM 的权重基于 KM，理论上更严谨；TITE 的均匀权重更简单，但「未能纳入剂量等级的信息」。两者没有绝对优劣，选择取决于试验的时间分布、入组速度与实施能力。

## 8.4 试验模拟

> **阅读层级**：主线必读。原书印刷页 177–178（PDF 191–192）。

**原书模拟设定**：3 人一组，第一组用最低剂量，最大样本量 36；入组间隔 $a=1$（月），观察窗 $\tau=3$（月）；$\phi=30\%$；6 个剂量的 CRM 骨架 $(s_1,\dots,s_6)=(0.1,0.2,0.3,0.4,0.5,0.6)$；毒性事件时间由 Weibull 分布生成，并校准到 $\tau=3$ 时的发生率等于真实毒性概率；4 个实例，每个重复 10000 次。

**关键结果**：实例 1 的真实 MTD 是第 6 剂量，但 TITE-CRM 最常选第 5 剂量；fCRM 的 MTD 正确选择率比 TITE-CRM 高约 **10 个百分点**。其余三个实例两者非常接近。这个结果说明：当 MTD 位于剂量范围高端、且毒性时间分布不利时，fCRM 的 KM 重加权能纠正 TITE 均匀权重的系统性低估；但并非所有场景都如此，故必须多场景模拟。

**一次合格的模拟至少要扫**：
1. 多条真实剂量-毒性曲线（MTD 在低位/中位/高位）；
2. 多种毒性发生时间分布（均匀 / 早期集中 / 迟发集中）；
3. 多种入组速率 $\lambda$ 与窗长 $\tau$（决定 $\lambda\tau$ 与悬置比例）；
4. 多种权重/分数化方案（fCRM、TITE 线性、阶跃、把删失当 0 的反面参照）；
5. 报告指标：MTD 正确选择率、**过毒暴露人数**、平均试验时长、平均样本量、决策时悬置人数。

> **领域共识 / 作者观点**：模拟不是给设计「背书」，而是找它在哪个场景会崩。特别要把「删失当 0」作为反面参照放进去——若某方案正确率虚高但过毒暴露也高，说明它只是更激进，不是更准。

## 8.5 小结（及与第 9 章的衔接）

**教学补充**：一句话串起全章——
$$
\text{决策时信息不全}\ \Longrightarrow\
\begin{cases}
\hat q_i=\dfrac{\hat S(u_i)-\hat S(\tau)}{\hat S(u_i)} & \text{fCRM}\\[2mm]
w_i=u_i/\tau & \text{TITE-CRM}
\end{cases}
\ \Longrightarrow\ \text{不暂停入组的 CRM}.
$$

三个必须记住的边界：① 权重/分数都是**假设**，不是数据；② 把未完访者当 0 一定低估毒性；③ 加速入组的收益必须与偏倚、过毒暴露一起在模拟里称重。第 9 章把「一个剂量」扩展成「两个药联用的剂量矩阵」，偏序与联合毒性会让「信息不全」的问题再升一维。

---

## 交互演示：图 8.1　TITE 权重 vs fCRM 分数事件

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 8.1　同一个删失者：TITE 记 $w=u/\tau$，fCRM 记 $q(u)$</p>
    <p class="viz-sub">调「迟发程度」与「真实 DLT 率」看两条曲线如何反向。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c8-late">迟发程度 a <output id="c8-late-out">1.0</output></label>
        <input type="range" id="c8-late" min="0.4" max="4" step="0.1" value="1">
      </div>
      <div class="ctl">
        <label for="c8-u">已随访比例 u/τ <output id="c8-u-out">0.50</output></label>
        <input type="range" id="c8-u" min="0" max="1" step="0.02" value="0.5">
      </div>
      <div class="ctl">
        <label for="c8-pi">真实 DLT 率 π <output id="c8-pi-out">0.30</output></label>
        <input type="range" id="c8-pi" min="0.1" max="0.6" step="0.01" value="0.3">
      </div>
    </div>
    <div id="c8-fig1"></div>
    <div class="viz-readout" id="c8-readout1"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>TITE 权重 $w=u/\tau$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>fCRM 分数事件 $q(u)$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c8-fig1");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var aIn = document.getElementById("c8-late"), uIn = document.getElementById("c8-u"),
        pIn = document.getElementById("c8-pi"), out = document.getElementById("c8-readout1");
    function qfun(t, a, pi) {
      var F = Math.pow(t, a);
      return pi * (1 - F) / (1 - pi * F);
    }
    function draw() {
      var a = +aIn.value, u = +uIn.value, pi = +pIn.value;
      document.getElementById("c8-late-out").textContent = C.fmt(a, 1);
      document.getElementById("c8-u-out").textContent = C.fmt(u, 2);
      document.getElementById("c8-pi-out").textContent = C.fmt(pi, 2);
      var tite = [], fq = [];
      for (var j = 0; j <= 100; j++) {
        var t = j / 100;
        tite.push([t, t]); fq.push([t, qfun(t, a, pi)]);
      }
      var wT = u, qU = qfun(u, a, pi);
      var chart = new C.Chart(host, { height: 290, xDomain: [0, 1], yDomain: [0, 1],
        xLabel: "已随访比例 u/τ", yLabel: "权重 / 分数事件", xTicks: 5, yTicks: 5,
        xFormat: function (v) { return C.fmt(v, 2); }, yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([0, 1], [0, 1]).axes();
      chart.line(tite, { color: "var(--series-1)", width: 2.2 });
      chart.line(fq, { color: "var(--series-2)", width: 2.4 });
      chart.vline(u, { color: "var(--ink-3)", dash: "3 3" });
      chart.dots([[u, wT]], { color: "var(--series-1)", r: 5 });
      chart.dots([[u, qU]], { color: "var(--series-2)", r: 5 });
      out.innerHTML = "<p><strong>$a=" + C.fmt(a, 1) + ",\\ u/\\tau=" + C.fmt(u, 2) + ",\\ \\pi=" + C.fmt(pi, 2) + "$</strong>（教学时间分布 $F(t)=t^a$）。</p>" +
        "<p>TITE 权重 $w=" + C.fmt(wT, 3) + "$；fCRM 分数事件 $q=" + C.fmt(qU, 3) + "$。两者相差 " + C.fmt(qU - wT, 3) + "。</p>" +
        "<p><strong>方向相反</strong>：$u=0$ 时 TITE 记 0、fCRM 记 $\\pi=" + C.fmt(pi, 2) + "$（新病人仍有先验事件概率）；$u=\\tau$ 时 TITE 记 1、fCRM 记 0（已完整随访、确实无事件）。$a$ 越大（越迟发），中段 $q(u)$ 越接近 $\\pi$——「随访过半还没事」并不能证明安全。</p>";
    }
    aIn.oninput = uIn.oninput = pIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $a=1,\pi=0.3$，先猜 $u/\tau=0.5$ 时 $q$ 是大于还是小于 $w=0.5$。(2) 把 $a$ 拉到 4，看 $q(0.5)$ 是否升到接近 $0.3$。(3) 把 $u$ 拉到 0，比较两条曲线的起点——TITE 的 0 与 fCRM 的 $\pi$ 正好代表两种哲学。

**最后解释**：TITE 权重衡量「已经观察了多少暴露」，fCRM 分数衡量「这名删失者最终判为 DLT 的期望概率」。两者都落在 $[0,1]$，但含义相反，不能互换。

## 交互演示：图 8.2　四种处理下的 CRM 后验

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 8.2　暂停 / fCRM / TITE / 当作无 DLT 的 $d_3$ 后验</p>
    <p class="viz-sub">调「未完访人数」「随访比例」「目标毒性率」，看四条曲线如何分开。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c8-m">未完访人数 m <output id="c8-m-out">6</output></label>
        <input type="range" id="c8-m" min="0" max="12" step="1" value="6">
      </div>
      <div class="ctl">
        <label for="c8-w">其随访比例 u/τ <output id="c8-w-out">0.30</output></label>
        <input type="range" id="c8-w" min="0" max="1" step="0.05" value="0.3">
      </div>
      <div class="ctl">
        <label for="c8-phi">目标 phi <output id="c8-phi-out">0.30</output></label>
        <input type="range" id="c8-phi" min="0.15" max="0.40" step="0.01" value="0.3">
      </div>
    </div>
    <div id="c8-fig2"></div>
    <div class="viz-readout" id="c8-readout2"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>暂停入组</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>fCRM（q 分数）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>TITE（u/τ 权重）</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>当作无 DLT</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c8-fig2");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var mIn = document.getElementById("c8-m"), wIn = document.getElementById("c8-w"),
        phiIn = document.getElementById("c8-phi"), out = document.getElementById("c8-readout2");
    var a = [0.05, 0.12, 0.25, 0.40, 0.60];
    function qfun(t, pi) { return pi * (1 - t) / (1 - pi * t); } // a=1 均匀发生
    function draw() {
      var m = +mIn.value, u = +wIn.value, phi = +phiIn.value;
      document.getElementById("c8-m-out").textContent = m;
      document.getElementById("c8-w-out").textContent = C.fmt(u, 2);
      document.getElementById("c8-phi-out").textContent = C.fmt(phi, 2);
      var eL = Math.exp(-0.5), eH = Math.exp(0.5);
      var pL = a.map(function (v) { return Math.pow(v, eL); });
      var pH = a.map(function (v) { return Math.pow(v, eH); });
      var j = 2;
      function postWeights(ev, noev) {
        var llL = Math.log(pL[j]) + Math.log(1 - pL[j]);
        var llH = Math.log(pH[j]) + Math.log(1 - pH[j]);
        llL += ev * Math.log(pL[j]) + noev * Math.log(1 - pL[j]);
        llH += ev * Math.log(pH[j]) + noev * Math.log(1 - pH[j]);
        var wL = 1 / (1 + Math.exp(llH - llL));
        return a.map(function (v, k) { return wL * pL[k] + (1 - wL) * pH[k]; });
      }
      var q = qfun(u, phi);
      var pause = postWeights(0, 0);
      var fcr = postWeights(m * q, m * (1 - q));
      var tite = postWeights(0, m * u);
      var naive = postWeights(0, m);
      function best(p) { var b = 0; for (var k = 1; k < 5; k++) if (Math.abs(p[k] - phi) < Math.abs(p[b] - phi)) b = k; return b; }
      var xs = [1, 2, 3, 4, 5];
      var chart = new C.Chart(host, { height: 300, xDomain: [1, 5], yDomain: [0, 1],
        xLabel: "剂量水平 j", yLabel: "后验毒性率", xTicks: 5, yTicks: 5,
        xFormat: function (v) { return "d" + Math.round(v); }, yFormat: function (v) { return C.fmt(v, 2); } });
      chart.setScales([1, 5], [0, 1]).axes();
      chart.hline(phi, { color: "var(--ink-3)", dash: "3 3", label: "phi" });
      chart.line(xs.map(function (x, k) { return [x, pause[k]]; }), { color: "var(--series-1)", width: 1.8, dash: "4 3" });
      chart.line(xs.map(function (x, k) { return [x, fcr[k]]; }), { color: "var(--series-2)", width: 2.4 });
      chart.line(xs.map(function (x, k) { return [x, tite[k]]; }), { color: "var(--series-3)", width: 2.2 });
      chart.line(xs.map(function (x, k) { return [x, naive[k]]; }), { color: "var(--series-4)", width: 2.2 });
      out.innerHTML = "<p><strong>$m=" + m + "$ 个未完访者，$u/\\tau=" + C.fmt(u, 2) + "$，$\\phi=" + C.fmt(phi, 2) + "$</strong>（$d_3$ 固定：1 例 DLT + 1 例无 DLT；$q(u)=" + C.fmt(q, 3) + "$）。</p>" +
        "<p>$\\hat p_3$：暂停 " + C.fmt(pause[2], 3) + "，fCRM " + C.fmt(fcr[2], 3) + "，TITE " + C.fmt(tite[2], 3) + "，当作无DLT " + C.fmt(naive[2], 3) + "。选中剂量：$d_{" + (best(pause) + 1) + "}$ / $d_{" + (best(fcr) + 1) + "}$ / $d_{" + (best(tite) + 1) + "}$ / $d_{" + (best(naive) + 1) + "}$。</p>" +
        "<p>从保守到激进：暂停（不计悬置者）→ fCRM（按 $q$ 折分）→ TITE（按 $u/\\tau$ 降权）→ 当作 0（全额算安全）。$q(u)$ 随 $u$ 下降，所以 fCRM 比 TITE 更保守；把 $m$ 拉大、$u/\\tau$ 拉小，四条曲线分得越开。</p>";
    }
    mIn.oninput = wIn.oninput = phiIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $m=6,u/\tau=0.3$，先猜四条线里哪条最保守、哪条最激进。(2) 把 $u/\tau$ 拉到 1，看 fCRM 与暂停是否重合（$q=0$，删失者不再贡献事件）。(3) 把 $u/\tau$ 拉到 0，看 fCRM 是否接近「当作 0」（$q=\phi$，新病人按先验事件率计入）。

**最后解释**：四种处理不是「谁更准」的口号，而是四种不同的缺失信息填补；偏倚方向由填补假设决定，必须用 8.4 的模拟量化。

## 交互演示：图 8.3　连续入组 vs 暂停入组：速度与偏倚

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 8.3　入组速率 $\lambda$、窗长 $T$ 与「悬置人数」</p>
    <p class="viz-sub">看暂停入组要付多少时间代价，以及连续入组下多少人在决策时尚未完访。数据为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c8-lam">入组速率 lambda（人/周） <output id="c8-lam-out">1.0</output></label>
        <input type="range" id="c8-lam" min="0.25" max="4" step="0.25" value="1">
      </div>
      <div class="ctl">
        <label for="c8-T">观察窗 T（周） <output id="c8-T-out">8</output></label>
        <input type="range" id="c8-T" min="2" max="16" step="1" value="8">
      </div>
      <div class="ctl">
        <label for="c8-n">总样本量 <output id="c8-n-out">24</output></label>
        <input type="range" id="c8-n" min="12" max="60" step="6" value="24">
      </div>
    </div>
    <div id="c8-fig3"></div>
    <div class="viz-readout" id="c8-readout3"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c8-fig3");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var lIn = document.getElementById("c8-lam"), tIn = document.getElementById("c8-T"),
        nIn = document.getElementById("c8-n"), out = document.getElementById("c8-readout3");
    function draw() {
      var lam = +lIn.value, T = +tIn.value, n = +nIn.value;
      document.getElementById("c8-lam-out").textContent = C.fmt(lam, 2);
      document.getElementById("c8-T-out").textContent = T;
      document.getElementById("c8-n-out").textContent = n;
      // 每批 3 人：暂停入组需等 T 周；连续入组按 3/lam 周一
      var batches = Math.ceil(n / 3);
      var tPause = batches * T;
      var tCont = batches * (3 / lam) + T;
      var pending = Math.max(0, lam * T - 3);
      var chart = new C.Chart(host, { height: 250, xDomain: [0, 4.25], yDomain: [0, 1],
        xLabel: "", yLabel: "相对试验时长", xTicks: 4, yTicks: 4,
        xFormat: function (v) { return ["暂停", "连续", "悬置人"][Math.round(v) - 1] || ""; },
        yFormat: function (v) { return C.fmt(v, 2); } });
      var mx = Math.max(tPause, tCont, 1);
      chart.setScales([0, 4.25], [0, 1]).axes();
      chart.rect(0.7, 0, 0.6, tPause / mx, { color: "var(--series-1)", opacity: 0.8 });
      chart.rect(1.7, 0, 0.6, tCont / mx, { color: "var(--series-2)", opacity: 0.8 });
      chart.rect(2.7, 0, 0.6, Math.min(1, pending / n), { color: "var(--series-3)", opacity: 0.8 });
      chart.label(1, tPause / mx + 0.05, C.fmt(tPause, 0) + " 周");
      chart.label(2, tCont / mx + 0.05, C.fmt(tCont, 0) + " 周");
      chart.label(3, Math.min(1, pending / n) + 0.05, C.fmt(pending, 1) + " 人");
      out.innerHTML = "<p><strong>$\\lambda=" + C.fmt(lam, 2) + "$ 人/周，$T=" + T + " 周，$n=" + n + "$（每批 3 人，共 " + batches + " 批）</strong>。</p>" +
        "<p>暂停入组：每批等满 $T$，总时长 $\\approx" + C.fmt(tPause, 0) + "$ 周；连续入组：按 $3/\\lambda$ 周一推进 $\\approx" + C.fmt(tCont, 0) + "$ 周，快 " + C.fmt(tPause / tCont, 2) + " 倍，但稳态有约 " + C.fmt(pending, 1) + " 人在决策时尚未完访（占总量 " + C.fmt(100 * pending / n, 1) + "%）。</p>" +
        "<p>把 $\\lambda$ 拉到 4、$T$ 拉到 16：暂停时长不变而连续入组更快，但悬置人数 $\\lambda T$ 暴涨到 " + C.fmt(4 * 16 - 3, 0) + " 人——超过总样本量时，几乎所有人都在「信息不全」状态下被决策。这正是必须用 TITE-CRM 且必须模拟入组速率的场景。</p>";
    }
    lIn.oninput = tIn.oninput = nIn.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**先预测，再操作**：(1) 默认 $\lambda=1,T=8$，先猜暂停 vs 连续的时长比。(2) 把 $\lambda$ 拉到 4，看悬置人数是否超过 $n$。(3) 把 $T$ 拉到 16，猜暂停时长怎么变、连续时长怎么变。

**最后解释**：加速入组的收益（时间）与代价（信息不全的人数）由 $\lambda T$ 一个量控制；8.4 的模拟必须扫这个量，而不是只换毒性曲线。

## 案例

**教学构造，非原书数据**：某 CAR-T 一期试验，DLT 观察窗 $T=8$ 周，入组约为每 3 周一批、每批 3 人，6 个剂量，$\phi=0.3$。用第 7 讲两格 CRM 骨架的 $d_3$：$p_L=0.431,\ p_H=0.101$（约 $0.43/0.10$）；真实 MTD 为 $d_4$。

**中期数据**：$d_3$ 已有 2 人完访——1 例 DLT、1 例无 DLT；另有 $m=6$ 人仍在随访，均已观察 $u/T=0.5$ 且尚无 DLT。假设毒性在窗内均匀发生（$a=1$），由 (8.1)
$$
q=\frac{0.3\times0.5}{1-0.3\times0.5}=0.1765.
$$

四种处理下 $d_3$ 的后验均值与选中剂量（R 输出见复现记录）：

| 处理 | $d_3$ 的 $\hat p_3$ | 选中剂量 | 含义 |
|---|---:|---|---|
| 暂停入组 | 0.342 | $d_3$ | 不计 6 名悬置者，等他们完访 |
| fCRM（$q$ 分数） | 0.288 | $d_3$ | 每人按 0.1765 个「期望事件」计入 |
| TITE-CRM（$u/\tau$ 权重） | 0.235 | $d_4$ | 每人按 0.5 个「无事件」降权 |
| 当作无 DLT | 0.150 | $d_4$ | 6 人全算安全 |

**后果**：若 $d_4$ 的真实毒性率是 0.5（高于 $\phi$），TITE 与「当作 0」都会把下一批病人送到 $d_4$；fCRM 与暂停则留在 $d_3$。这不是说 fCRM 永远更保守——如果真实毒性强烈迟发（$a=4$），$q(0.5)=0.2866$，fCRM 的 $\hat p_3$ 升到 **0.372**（高于暂停的 0.342），因为它预期这些悬置者中约 29% 最终会判 DLT；而 TITE 的权重仍是 0.5，$\hat p_3$ 不变。**fCRM 的分数会随毒性时间分布调整，TITE 的权重不会**——这是两者最本质的差别。

**与第 7 讲安全规则联用**：若规定 $\Pr(p_3>\phi\mid\mathcal D)>0.95$ 时强制降级，则暂停与 fCRM 都不会触发（$\hat p_3$ 远低于 0.3 的上侧概率阈值），TITE 与 naive 也不会触发——但它们已经主动升到 $d_4$。安全规则只能拦住「留在过毒剂量」，拦不住「主动升上去」。

**原书的模拟证据**（8.4，印刷页 177–178）：在实例 1 中真实 MTD 为 $d_6$，TITE-CRM 最常选 $d_5$，fCRM 的正确选择率比 TITE 高约 10 个百分点；其余三个实例两者接近。**边界**：这是原书 10000 次模拟的特定场景，不能外推成「fCRM 永远优于 TITE」；选择仍取决于毒性时间分布、入组速度与实施能力，必须事前模拟。

## 原书例题精讲

**例 8.1（删失者的条件 DLT 概率，原书 8.2.1，印刷页 173–174）**

$\pi=0.3$，$u=0.5\tau$。若毒性均匀发生，$F(u)=0.5$，由 (8.1)
$$
q=\frac{0.3(1-0.5)}{1-0.3\times0.5}=\frac{0.15}{0.85}=0.1765.
$$
若毒性强烈迟发，$F(u)=(0.5)^4=0.0625$，
$$
q=\frac{0.3(1-0.0625)}{1-0.3\times0.0625}=0.2866.
$$
**精讲**：$q$ 是「这名删失者最终判 DLT」的条件概率，$u=0$ 时等于 $\pi$、$u=\tau$ 时等于 0。它衡量的是**风险**，不是**已观察到的安全**；迟发使 $q$ 更接近 $\pi$。

**例 8.2（fCRM 的一步分数幂似然，原书 8.2.2，印刷页 174–175）**

$d_3$ 的 $p_L=0.431,p_H=0.101$；A 有 DLT（$y=1$），B 完访无 DLT（$y=0$），C 随访一半无 DLT（$y=\hat q=0.1765$）。由 (8.6)
$$
\ell_L=\ln0.431+\ln0.569+0.1765\ln0.431+0.8235\ln0.569=-2.019,
$$
$$
\ell_H=\ln0.101+\ln0.899+0.1765\ln0.101+0.8235\ln0.899=-2.885.
$$
差 $0.866$，等先验下 $w_L=1/(1+e^{-0.866})=0.704$，$\hat p_3=0.704\times0.431+0.296\times0.101=0.334$。**精讲**：C 贡献 $p^{0.1765}(1-p)^{0.8235}$——既不是完整事件，也不是完整无事件。

**例 8.3（TITE-CRM 的一步加权二项似然，原书 8.3.1，印刷页 175–176）**

同一组 A/B/C，但 C 记 $w=0.5,y=0$。由 (8.8)
$$
\ell_L=\ln0.431+\ln0.569+0.5\ln0.569=-1.688,\qquad
\ell_H=\ln0.101+\ln0.899+0.5\ln0.899=-2.447.
$$
差 $0.759$，$w_L=0.681$，$\hat p_3=0.681\times0.431+0.319\times0.101=0.326$。**精讲**：fCRM 把 C 记成 0.1765 个事件，TITE 把 C 记成 0 个事件、0.5 个暴露；前者更保守（$w_L$ 更高、$\hat p_3$ 更高）。若把 C 当完全无 DLT（$w=1,y=0$），$w_L=0.630$、$\hat p_3=0.309$——最激进。

**例 8.4（原书实例 1 的模拟结论，原书 8.4，印刷页 177–178）**

原书设定：6 剂量、骨架 $(0.1,\dots,0.6)$、$\phi=0.3$、$N=36$、3 人一组、$\tau=3$、入组间隔 1、Weibull 毒性时间、10000 次重复。实例 1 的真实 MTD 是 $d_6$；TITE-CRM 最常选 $d_5$，fCRM 的 MTD 正确选择率比 TITE 高约 **10 个百分点**。**精讲**：TITE 的均匀权重在迟发场景下系统性地少算事件，fCRM 的 KM 分数把「随访时间」换成「期望事件数」，因而在 MTD 位于高端时更准；但其余三个实例两者接近，说明优势依赖场景，不能无条件外推。

## 练习

<div class="exercise">
<div class="ex-num">练习 8.1　概念：为什么延迟毒性不是普通缺失</div>
<p>说出行政性删失与「因不适提前退出」的区别，以及本章方法依赖的前提。</p>
<details><summary>展开答案</summary>
<div><p>行政性删失由入组日历决定、与病人预后无关，在给定已观察历史下可视为非信息性删失，所以用 $w=u/T$ 折算不会引入选择偏倚；因不适退出的删失与毒性相关（信息性），未完访者其实更可能发生 DLT，把它按「尚未发生」加权会继续低估毒性，本章方法失效，须改用联合建模或敏感性分析。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.2　推导：TITE 线性权重在均匀发生下无偏</div>
<p>设 DLT 时刻 $S\sim\mathrm{Unif}(0,T)$、发生即可观察，病人随访 $u<T$ 且尚无 DLT。证明用 $w=u/T$ 时「计入事件数 / 有效暴露」仍等于真实 $\pi$。</p>
<details><summary>展开答案</summary>
<div><p>该病人以概率 $\pi u/T$ 已在 $(0,u]$ 发病（被看到，记 $\tilde y=1$），以概率 $\pi(1-u/T)$ 会在 $(u,T]$ 发病（此刻未见，记 $\tilde y=0$），以概率 $1-\pi$ 永不发病。故 $\E[\tilde y]=\pi w$、有效暴露 $w=u/T$，加权 MLE $\hat p=\sum\tilde y_i/\sum w_i$ 满足 $\E[\hat p]\approx\pi$（8.2.1 教学推导）。若 $S$ 集中在窗后半段，$\Pr(S\le u)\ll \pi w$，线性权重把「还没到危险期」误算成「已安全 $w$ 个窗」，权重偏高 → 低估毒性。精确无偏须用条件期望 $q_i=\pi[1-F(u)]/[1-\pi F(u)]$ 作分数填补。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.3　推导：fCRM 与 TITE-CRM 的似然形式</div>
<p>写出 fCRM 的分数幂似然与 TITE-CRM 的加权二项似然；同一个「随访一半、尚无 DLT」的病人，在两种似然里各贡献什么因子？</p>
<details><summary>展开答案</summary>
<div><p>fCRM：$L(\alpha)=\prod_i p_{j(i)}^{y_i}(1-p_{j(i)})^{1-y_i}$，删失者 $y_i=\hat q_i=\dfrac{\hat S(u_i)-\hat S(\tau)}{\hat S(u_i)}$，贡献 $p^{\hat q_i}(1-p)^{1-\hat q_i}$。TITE-CRM：$L(\alpha)=\prod_i p_{j(i)}^{y_i}(1-p_{j(i)})^{w_i-y_i}$，删失者 $y_i=0$、$w_i=u_i/\tau$，贡献 $(1-p)^{u_i/\tau}$。以 $p=0.3,u/\tau=0.5,\hat q=0.1765$ 为例：fCRM 因子 $0.3^{0.1765}0.7^{0.8235}\approx0.735$，TITE 因子 $0.7^{0.5}\approx0.837$——fCRM 把删失者看得「更像事件」，因此更保守。两者的差别不在指数形式，而在**删失者记事件还是记暴露**。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.4　数值/代码：fCRM、TITE、暂停、naive 的一步后验</div>
<p>沿用 A（完访 DLT）、B（完访无 DLT）、C（$u/\tau=0.5$、尚无 DLT），$p_L=0.431,p_H=0.101$，$\phi=0.3$，$q_C=0.1765$。分别按 fCRM、TITE（$w=0.5$）、暂停、当作无 DLT 算 $w_L$ 与 $\hat p_3$，并排序。</p>
<details><summary>展开答案</summary>
<div><p>fCRM：$\ell_L=-2.019,\ell_H=-2.885$，差 $0.866$，$w_L=0.704$，$\hat p_3=0.334$。TITE：$\ell_L=-1.688,\ell_H=-2.447$，差 $0.759$，$w_L=0.681$，$\hat p_3=0.326$。暂停（C 不计）：$\ell_L=-1.405,\ell_H=-2.393$，$w_L=0.729$，$\hat p_3=0.342$。naive（C 当无 DLT）：$w_L=0.630$，$\hat p_3=0.309$。$\hat p_3$ 从高到低：暂停 0.342 > fCRM 0.334 > TITE 0.326 > naive 0.309。R 见 `code/chapter-08.R` 第 2 节。**注意**：fCRM 比 TITE 更保守，因为 $q_C=0.1765$ 个事件比「0 事件 + 0.5 暴露」给毒性的证据更强。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.5　反例与边界：把未完访者当 0</div>
<p>某试验 $\lambda T=8$、总样本 24，每次决策约 5 人悬置且全记 $y=0$。说明偏倚方向、对 MTD 与过毒暴露的影响，并给两种补救。</p>
<details><summary>展开答案</summary>
<div><p>方向：系统性**低估**各剂量毒性率 → 区间/后验判断「比实际安全」→ 规则倾向**升剂量** → MTD 报偏高、更多病人被分配到 $\pi_j\gg\phi$ 的剂量，过毒暴露上升（图 8.2）。补救：① 用 $w=u/T$ 的分数化/TITE-CRM 把悬置者按部分观察计入；② 暂停入组等完访（无偏但慢）；③ 加保守下限（$u<cT$ 时 $w=0$，且不计入「无事件」）。绝不能只靠「最后分析时再补」——升剂量的决策已经造成伤害。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.6　反例与边界：迟发毒性 + TITE 线性权重</div>
<p>真实毒性 80% 发生在窗后 1/4，仍用 TITE 的 $w=u/\tau$。偏倚方向如何？fCRM 的 $q$ 会怎样变化？给两种补救。</p>
<details><summary>展开答案</summary>
<div><p>取 $F(u)=(u/\tau)^4$、$\pi=0.3$、$u/\tau=0.5$：真实 $F(0.5)=0.0625$，fCRM 的 $q=0.2866$，而 TITE 仍给 $w=0.5$。TITE 把「还没到危险期」的人当成「已过半个窗且安全」，系统性低估毒性、倾向升级。fCRM 用 KM 估计 $F$，$q$ 会自动升到接近 $\pi$，因此更保守。补救：① 用 fCRM 的 KM 分数；② 阶跃/保守权重（$u<c\tau$ 时 $w=0$ 或设下限）；③ 对 $\hat F$ 做先验平滑/启动阶段，防早期噪声。图 8.1 的 $a=4$ 展示了 $q$ 与 $w$ 的反向。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.7　数值/代码：$\lambda T$ 与悬置人数</div>
<p>$\lambda=2$ 人/周、$T=8$ 周、每批 3 人、总样本 24，算稳态悬置人数与暂停/连续入组的时长比。</p>
<details><summary>展开答案</summary>
<div><p>$\lambda T=16$，扣掉当前批 3 人约 13 人悬置（占 24 人的一半以上，图 8.3 量级）。8 批：暂停 $=8\times8=64$ 周；连续 $=8\times(3/2)+8=20$ 周，快约 3.2 倍，但一半以上病人处于信息不全状态。R 见 `code/chapter-08.R` 第 4 节。结论：速率越快，越必须做 8.4 的模拟且越需要 fCRM 的 KM 分数或更保守的权重。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.8　方法对比：四种处理</div>
<p>暂停入组 / fCRM / TITE-CRM / 当作无 DLT，各在「偏倚、试验时长、信息利用」上如何排序？</p>
<details><summary>展开答案</summary>
<div><p>偏倚：暂停与 fCRM（KM 正确时）近似无偏；TITE 在均匀发生下近似无偏、迟发时低估；当作 0 系统性低估。时长：fCRM/TITE/naive 连续入组远快于暂停。信息利用：fCRM 用事件时间与随访时长（KM 分数）> TITE 用随访比例 > 暂停（丢弃悬置者）> naive（用了但用错）。排序不是全序：fCRM 的统计性质最好但实现最复杂；TITE 简单但在迟发场景有偏；暂停无偏但最慢。选择取决于场景与实施能力。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.9　设计判断：8.4 模拟必须扫什么</div>
<p>列出至少 5 类模拟场景与 5 个报告指标，并说明为什么要把「当作 0」放进对照。</p>
<details><summary>展开答案</summary>
<div><p>场景：多条剂量-毒性曲线（MTD 低/中/高）、多种毒性发生时间分布（均匀/早期/迟发）、多种入组速率 $\lambda$、多种窗长 $T$、多种权重方案（含自适应 $\hat F$ 平滑）、不同先验/骨架。指标：MTD 正确选择率、过毒暴露人数、平均试验时长、平均样本量、决策时悬置人数、$\alpha$ 类错误（若接二期无缝）。把「当作 0」放进对照是为了识别「正确率虚高其实只是更激进、过毒暴露同时上升」的假改进（8.4 作者观点/领域共识）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.10　概念：fCRM 的 $q_i$ 与第 4 章 KM 的联系</div>
<p>fCRM 的 $\hat q_i$ 与 KM 估计里「风险集」处理删失有何相似与不同？为什么原书说它继承了非参数估计的性质？</p>
<details><summary>展开答案</summary>
<div><p>相似：都把「尚未观察到事件但已贡献随访时间」的个体计入，不丢弃也不当已发生。不同：KM 在时间轴上逐点更新风险集与生存概率；fCRM 把 KM 在 $u_i$ 与 $\tau$ 两点的生存概率之差折算成一个分数事件 $q_i$，再塞进 CRM 的分数幂似然。因为 $\hat S$ 是非参数最大似然估计（相合、有效），由它导出的 $\hat q_i$ 继承了这些大样本性质；代价是需要独立删失，且早期事件少时 $\hat S$ 方差大，故 fCRM 要等第一例 DLT 才启动。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.11　推导：$q_i$ 的两种写法等价</div>
<p>证明 $q_i=\dfrac{\pi_j[1-F(u_i)]}{1-\pi_jF(u_i)}$ 与 $q_i=\dfrac{S(u_i)-S(\tau)}{S(u_i)}$ 等价，其中 $S(t)=\Pr(S>t)$、$F(\tau)=1$。</p>
<details><summary>展开答案</summary>
<div><p>由全概率：$S(t)=1-\Pr(S\le t)=1-\pi_jF(t)$（$t\le\tau$），故 $S(u)=1-\pi F(u)$、$S(\tau)=1-\pi$。代入：
$$
\frac{S(u)-S(\tau)}{S(u)}
=\frac{[1-\pi F(u)]-(1-\pi)}{1-\pi F(u)}
=\frac{\pi[1-F(u)]}{1-\pi F(u)}=q_i.
$$
两种写法的解释不同：前者是「在未见 DLT 的条件下，最终判 DLT 的条件概率」；后者是「KM 生存曲线在 $u$ 与 $\tau$ 两点之间的下降比例」。KM 估计把 $S$ 换成 $\hat S$，就得到可计算的 $\hat q_i$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.12　数值/代码：同一个删失者，两种因子</div>
<p>$\pi=0.3$，毒性均匀发生。取 $u/\tau=0.25,0.5,0.75$，算 fCRM 的 $q$ 与 TITE 的 $w$，并比较 $p=0.3$ 时两种似然因子的大小。</p>
<details><summary>展开答案</summary>
<div><p>$q(u)=\dfrac{0.3(1-u/\tau)}{1-0.3u/\tau}$：$u/\tau=0.25$ 时 $q=0.2432$；$0.5$ 时 $0.1765$；$0.75$ 时 $0.0968$。TITE 的 $w$ 分别为 $0.25,0.5,0.75$。以 $u/\tau=0.5$ 为例：fCRM 因子 $0.3^{0.1765}0.7^{0.8235}=0.735$；TITE 因子 $0.7^{0.5}=0.837$。fCRM 因子更小（更「像事件」），因此对毒性的证据更强、设计更保守。$u/\tau$ 越小时两者差距越大：$0.25$ 时 fCRM $0.3^{0.2432}0.7^{0.7568}=0.584$，TITE $0.7^{0.25}=0.915$。R 见 `code/chapter-08.R` 第 1 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.13　概念：fCRM 为什么需要启动阶段</div>
<p>若试验一开始就用 fCRM，第一例 DLT 出现前会发生什么？原书为什么要求「完整随访到第一例 DLT」再启动？</p>
<details><summary>展开答案</summary>
<div><p>没有事件时 KM 的 $\hat S(t)=1$，于是 $\hat q_i=(1-1)/1=0$：所有删失者都被当成「不会发生 DLT」，fCRM 退化为「把删失当 0」的 naive 规则，会快速升级、造成过毒暴露。原书要求在启动阶段完整随访每名病人，直到出现第一例 DLT，才用 KM 估计 $\hat S$ 与 $\hat q$；这样至少有一个事件，$\hat S(\tau)<1$，分数化才有信息。启动阶段通常用 3+3 或固定升级，第一例 DLT 后再切换。**边界**：若第一例 DLT 很晚才出现，启动阶段会拖长试验——这是 fCRM 的固有成本。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.14　推导：$\hat p_j$ 的无偏性</div>
<p>设 $y_i$ 按 (8.3) 定义（DLT 记 1、完访无 DLT 记 0、删失记 $q_i$）。证明 $\E[y_i]=\pi_j$，从而 $\hat p_j=\frac1{n_j}\sum y_i$ 无偏。</p>
<details><summary>展开答案</summary>
<div><p>三种互斥情形：① 在 $u_i$ 前观察到 DLT，概率 $\pi_jF(u_i)$，$y=1$；② 随访到 $u_i$ 无 DLT（删失），概率 $1-\pi_jF(u_i)$，$y=q_i$；③ 完整随访到 $\tau$ 无 DLT，概率 $1-\pi_j$，$y=0$。（②③的分界取决于 $u_i=\tau$ 与否，但不影响期望。）于是
$$
\E[y_i]=\pi_jF(u_i)\cdot1+[1-\pi_jF(u_i)]\cdot\frac{\pi_j[1-F(u_i)]}{1-\pi_jF(u_i)}+0
=\pi_jF(u_i)+\pi_j[1-F(u_i)]=\pi_j.
$$
故 $\E[\hat p_j]=\pi_j$。**注意**：这依赖 $q_i$ 用真实 $F$；实际用 $\hat q_i$ 时是无偏性近似，且 KM 需独立删失。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.15　数值：Weibull 毒性时间校准</div>
<p>设毒性时间（条件于最终 DLT）服从 Weibull $F(t)=1-\exp[-(t/\lambda)^k]$，$k=2$，$\tau=3$，要求 $F(\tau)=\pi=0.3$。求 $\lambda$，并算 $u=1.5$ 时的 $q$（$\pi=0.3$）。</p>
<details><summary>展开答案</summary>
<div><p>由 $F(\tau)=1-\exp[-(\tau/\lambda)^2]=0.3$，得 $(\tau/\lambda)^2=-\ln0.7=0.3567$，$\lambda=\tau/\sqrt{0.3567}=3/0.5972=5.023$。于是 $F(1.5)=1-\exp[-(1.5/5.023)^2]=1-\exp(-0.0892)=0.0853$。由 (8.1)：
$$
q=\frac{0.3(1-0.0853)}{1-0.3\times0.0853}=\frac{0.2744}{0.9744}=0.2816.
$$
即随访一半时，删失者仍有约 28% 的最终 DLT 概率，远高于均匀发生假设下的 17.65%。这就是「迟发」对 $q$ 的放大。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.16　设计判断：fCRM、TITE 还是暂停</div>
<p>某免疫治疗一期：$T=12$ 周，入组约 4 人/周，6 个剂量，预期 MTD 在 $d_5$，毒性可能迟发。团队没有能力实现 KM 重加权，但能实现简单加权。你会怎么选？写出理由与必须做的模拟。</p>
<details><summary>展开答案</summary>
<div><p>入组 $4$ 人/周、$T=12$ 周意味着稳态约 $48$ 人悬置，远超一期总样本（30–40），暂停入组会使试验拖到数年，不可行。若团队能实现 KM，优先 fCRM：迟发场景下 $q$ 会自动接近 $\pi$，比 TITE 的固定 $u/\tau$ 更稳；但需启动阶段、独立删失与 $\hat S$ 平滑。若只能实现简单加权，选 TITE-CRM，并在方案中明确「均匀权重在迟发时低估毒性」的局限，加安全规则与保守下限（如 $u<0.5\tau$ 时 $w$ 封顶）。无论选哪个，必须模拟：多条真实曲线（MTD 在 $d_4/d_5/d_6$）、多种毒性时间分布（均匀/早期/迟发）、多种入组速率、fCRM vs TITE vs naive 对照；报告正确选择率、过毒暴露、试验时长、悬置人数。若模拟显示 TITE 在迟发场景过毒暴露显著上升，则即使实现困难也应升级到 fCRM 或加暂停规则。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.17　反例与边界：只看实例 1 够不够</div>
<p>原书 8.4 的实例 1 中 fCRM 比 TITE 高约 10 个百分点。能否据此断言 fCRM 全面更优？还缺哪些证据？</p>
<details><summary>展开答案</summary>
<div><p>不能。实例 1 只是「MTD 在最高剂量 $d_6$、特定 Weibull 时间分布、特定入组速率」的一个场景；原书明确说其余三个实例两者非常接近。要断言全面更优，至少要扫：① 多条剂量-毒性曲线（MTD 低/中/高）；② 多种毒性时间分布（均匀/早期/迟发）；③ 多种入组速率与窗长（$\lambda\tau$ 从小到很大）；④ 两种设计的权重假设错设（KM 用错分布、TITE 权重形式错）；⑤ 报告正确选择率、过毒暴露、平均样本量、试验时长、悬置人数。若 fCRM 在某场景正确率高但过毒暴露也高，说明它只是更激进，不是更优。**结论**：原书结果说明「fCRM 在实例 1 更准」，不说明「fCRM 全面优于 TITE」。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 延迟型毒性 | delayed toxicity | 给药后数周才显现的 DLT |
| 观察窗 | observation / assessment window | $T$，DLT 判定期 |
| 行政性删失 | administrative censoring | 由入组日历决定，非信息性 |
| 信息性删失 | informative censoring | 与预后/毒性相关的删失 |
| 删失重加权 | censoring reweighting | 用 $w=u/T$ 折算部分观察 |
| 分数化 CRM | fractional CRM | 分数幂似然的 CRM |
| 时间跟进型 CRM | TITE-CRM | time-to-event CRM |
| 加权二项似然 | weighted binomial likelihood | TITE-CRM 的似然形式 |
| 随访权重 | follow-up weight | $w_i\in[0,1]$ |
| 线性权重 | linear weight | TITE 的 $w=u/\tau$ |
| 分数事件权重 | fractional event weight | fCRM 的 $q_i$ |
| 毒性发生时间分布 | time-to-toxicity distribution | $F(t)$ |
| 有效暴露 | effective exposure | 加权后的样本量 |
| 有效事件数 | effective event count | 加权后的 DLT 计数 |
| 入组速率 | accrual rate | $\lambda$ 人/周 |
| 悬置人数 | pending patients | 决策时尚未完访者 |
| 暂停入组 | suspended accrual | 等完访再决策 |
| 连续入组 | continuous accrual | 不等完访即推进 |
| 事前模拟 | pre-trial simulation | 8.4 的硬约束 |
| 正确选择率 | probability of correct selection | 设计性能指标 |
| 过毒暴露 | overdosing exposure | 分配到过毒剂量的人数 |
| 均匀发生假设 | uniform occurrence assumption | 线性权重无偏的条件 |
| 敏感性分析 | sensitivity analysis | 换 $F(t)$/权重看结论是否稳 |
|  burn-in | burn-in | 早期固定规则、不自适应 |
| 经验分布 | empirical distribution | $\hat F$ 的来源 |

| 毒性发生时间 | toxicity time | $S_i$，从给药到 DLT 的时间 |
| 条件 DLT 概率 | conditional DLT probability | $q_i$，删失者最终判 DLT 的概率 |
| Kaplan–Meier 估计量 | Kaplan–Meier estimator | $\hat S(t)$，非参数生存估计 |
| 风险集 | risk set | KM 每个事件时刻的风险人数 |
| 分数事件数 | fractional event count | $y_i\in[0,1]$，fCRM 的核心 |
| 分数幂似然 | fractional-power likelihood | $p^{y}(1-p)^{1-y}$ |
| 启动阶段 | start-up / run-in phase | 第一例 DLT 前的完整随访 |
| 独立删失 | independent censoring | KM 与 fCRM 的前提 |
| Weibull 分布 | Weibull distribution | 毒性时间的常用参数模型 |
| 形状参数 | shape parameter | $k$，控制风险随时间升降 |
| 尺度参数 | scale parameter | $\lambda$，控制时间尺度 |
| 均匀权重 | uniform weight | TITE 的 $w=u/\tau$ |
| 阶跃权重 | step weight | $u<c\tau$ 时 $w=0$ |
| 安全规则 | safety rule | $\Pr(p_j>\phi\mid\mathcal D)>\lambda$ 时降级 |
| 启动规则 | start-up rule | 3+3 或固定升级到首例 DLT |
| 剂量-毒性曲线 | dose-toxicity curve | 模拟场景的核心维度 |
| 试验时长 | trial duration | 暂停与连续入组的关键代价 |
| 情景模拟 | scenario simulation | 多曲线、多时间分布、多速率 |

## 易错点

1. **把未完访者当无 DLT**：系统性低估毒性、倾向升级、过毒暴露（练习 8.5，全章第一戒）。
2. **把 $w_i=0$ 的新病人算成「安全」**：他贡献 0 信息，不是 0 事件（图 8.1 的起点）。
3. **以为 TITE 线性权重永远无偏**：只在毒性窗内均匀发生时成立；迟发时仍低估（练习 8.6）。
4. **把 fCRM 的 $q_i$ 当作「安全权重」**：$q_i$ 是**事件概率**，随随访时间下降；$w_i$ 是**暴露比例**，随随访时间上升。两者方向相反，不能互换（图 8.1）。
5. **把 fCRM 与 TITE 的似然混为一谈**：fCRM 删失者贡献 $p^{q}(1-p)^{1-q}$，TITE 贡献 $(1-p)^{u/\tau}$；形式相似，填补假设不同（练习 8.3、8.12）。
6. **fCRM 不做启动阶段**：零事件时 $\hat S=1$、$\hat q=0$，fCRM 退化成 naive，快速升级（练习 8.13）。
7. **自适应/ KM 权重早期直接用少数事件估 $\hat F$**：方差极大，须先验平滑/下限/启动阶段。
8. **只看正确选择率不看试验时长与过毒暴露**：连续入组可能只是更激进（8.4、练习 8.17）。
9. **模拟只换毒性曲线不换入组速率与 $F(t)$**：$\lambda\tau$ 与迟发程度才是本章的独有维度。
10. **把行政性删失与信息性删失混为一谈**：后者会让 KM 与 fCRM 继续有偏（练习 8.1）。
11. **以为「最后分析再补完访数据」能补救**：升剂量决策已经把病人送到过毒剂量，不可逆。
12. **权重 $w_i>1$ 或 $<0$**：必须夹在 $[0,1]$，否则似然被放大成伪重复计数。
13. **把本讲单条路径当性能结论**：案例只示意量级，结论来自重复模拟。
14. **照抄 OCR 公式 / 编造原书 $F(t)$ 与权重常数**：原书具体函数形式多为位图，本讲按原文文字与标准文献重建，并标「教学补充」。
15. **沿用上一本英文书的 TITE 权重/数据**：本书 8.x 独立，按中文原著核对。
16. **忽略第 9 章的叠加**：联合用药时疗效与毒性两个终点各需自己的权重。
17. **拿 PDF 物理页当印刷页**：本讲引用一律印刷页（物理页减 14）。
18. **以为 KM 必须按剂量分层**：原书用全试验的 KM 估计 $\hat S$；若各剂量毒性时间分布差异很大，汇总 KM 会有偏，需在模拟中检查。
19. **把 $q_i$ 的 plug-in 估计当已知**：$\hat q_i$ 本身有抽样误差，直接塞进似然会低估不确定性；正式分析可用 bootstrap 或贝叶斯联合建模。
20. **TITE 权重事前不定、边做边改**：权重是设计的一部分，必须在方案中冻结；事后改权重等于改规则。
21. **模拟不报悬置人数与决策时点**：只报最终正确率会掩盖「多少人在信息不全时被决策」。
22. **把原书实例 1 的 +10 个百分点当普遍结论**：其余三个实例两者接近；优势依赖 MTD 位置与毒性时间分布（练习 8.17）。

## 原书问题记录

| 位置 | 现象 | 处理 |
|---|---|---|
| 8.5 小结（印刷页 178） | 整理 HTML 出现两个「8.5 小结」标题 | 判定为整理重复；本讲只保留一个，标「待核」 |
| 8.2.1 删失重加权 / 8.3.1 加权二项似然 | 公式多为位图或 OCR 变形，文本层无 $F(t)$ 的精确表达式与权重常数 | 已按原文文字与标准文献重建：fCRM 用 $q_i=\Pr(S\le\tau\mid S>u_i)$ 与 KM 估计；TITE 用 $w_i=u_i/\tau$。公式标「教学补充推导」，不冒充原书逐字公式 |
| 8.2.1 的 $q_i$ 与 8.3.1 的 $w_i$ | 原书文字明确：fCRM 用 KM 重加权、删失者按 $(0,1)$ 分数计入毒性总数；TITE 把删失者当作无 DLT 但权重 $u_i/\tau$ | 两套方法不要混用；本讲 8.2 与 8.3 分别叙述，并在 8.3.2 列表对比 |
| 8.2.2 分数化 CRM 的似然写法 | 原书说 $y_i$ 由 (8.2) 给出、似然为分数幂形式；具体公式为位图 | 本讲采用 $L=\prod p^{y_i}(1-p)^{1-y_i}$，$y_i$ 可为 $\hat q_i$；与原文文字一致 |
| 8.4 试验模拟的表与图 | 图 8.3 为位图，文本层只给出实例 1 的方向性结论（TITE 选 $d_5$、fCRM 高约 10 个百分点），无完整逐格数字 | 不编造完整表；只引用文本层可核的数字，其余标「待核」 |
| 章内「分数化」与 TITE 的术语对应 | 整理文本两处措辞略有出入 | 按 8.2 / 8.3 两节分别叙述，不强行合并 |

> 说明：以上「待核」项在对应精读时回 PDF 核实；核实前不当作定论。

## 复现记录

- 环境：R 4.6.0（2026-04-24），macOS，`/usr/bin/time -p` 计时。
- 脚本：`code/chapter-08.R`，固定种子 `20261208`；只用 R 基础包。
- 复算内容：① $q(u)$ 与 TITE 权重 $w=u/\tau$ 的数值对照（图 8.1、练习 8.2、8.6、8.12）；② A/B/C 三人例在暂停 / fCRM / TITE / naive 四种处理下的 $w_L$ 与 $\hat p_3$（图 8.2、练习 8.4）；③ KM 重加权小例子：$\hat S(u)$、$\hat S(\tau)$ 与 $\hat q_i$（8.2.1 公式 8.2、练习 8.11）；④ $\lambda\tau$ 悬置人数与暂停/连续入组时长（图 8.3、练习 8.7）；⑤ $m$ 个悬置者的四种后验与选中剂量（图 8.2 的数值版）。
- 实际运行（2026-11-07，命令 `/usr/bin/time -p Rscript code/chapter-08.R`）：

```text
R: R version 4.6.0 (2026-04-24) 

[1] 删失者的 q(u) 与 TITE 权重 w=u/T（pi=0.3）
  u/T    w_TITE   q(a=1)   q(a=4)
  0.00   0.000    0.3000   0.3000
  0.25   0.250    0.2432   0.2992
  0.50   0.500    0.1765   0.2866
  0.75   0.750    0.0968   0.2266
  1.00   1.000    0.0000   0.0000
  方向：w 随 u 上升 0->1；q 随 u 下降 pi->0。两者都落在 [0,1]，含义相反。

[2] 三人例：A 有 DLT、B 完访无 DLT、C 随访一半无 DLT（q_C=0.1765）
  处理      ell_L     ell_H     w_L      p3
  pause    -1.4053   -2.3929  0.7286   0.3419
  fCRM     -2.0186   -2.8846  0.7039   0.3337
  TITE     -1.6876   -2.4465  0.6811   0.3262
  naive    -1.9698   -2.5001  0.6296   0.3092
  从保守到激进：暂停 -> fCRM -> TITE -> 当作无 DLT；p3 依次降低。

[3] KM 重加权小例子（12 人，8 例删失）
  S_hat(u=0.5T) = 0.8333  S_hat(T) = 0.6667 
  u/T=0.25: q_hat =0.2727
  u/T=0.5: q_hat =0.2
  u/T=0.75: q_hat =0.1111
  （若当前没有任何事件，S_hat(t)=1，q_hat=0——这正是 fCRM 需要启动阶段的原因。）

[4] 入组速率与悬置人数（n=24, batch=3）
  lambda=1, T=8: 暂停=64 周, 连续=32 周, 快2 倍, 悬置=5 人
  lambda=2, T=8: 暂停=64 周, 连续=20 周, 快3.2 倍, 悬置=13 人
  lambda=4, T=16: 暂停=128 周, 连续=22 周, 快5.82 倍, 悬置=61 人

[5] m 个悬置者（u/T=0.5）的 d3 后验与选中剂量
  m   暂停       fCRM      TITE      当作无DLT
   0  0.3419(d3)  0.3419(d3)  0.3419(d3)  0.3419(d3)
   3  0.3419(d3)  0.3163(d3)  0.2912(d3)  0.2353(d4)
   6  0.3419(d3)  0.2877(d3)  0.2353(d4)  0.1503(d4)
  12  0.3419(d3)  0.2284(d4)  0.1503(d4)  0.1053(d4)

完成。
real 0.10
user 0.07
sys 0.01
```

- 未执行：无。本脚本退出码 0；上方 `real` 行是实际耗时。
- 说明：第 2、5 节的 fCRM 用 $q_C=0.1765$（均匀发生、$\pi=0.3$、$u/\tau=0.5$）作为分数事件；TITE 用 $w=0.5,y=0$；naive 把删失当 $y=0,w=1$；暂停不计悬置者。第 3 节的 KM 数据是教学构造（12 人、4 例 DLT、8 例删失），只演示公式 (8.2) 的计算，不是原书数据。原书 8.4 的 10000 次模拟结果只按文本层引用（实例 1：TITE 常选 $d_5$，fCRM 正确率高约 10 个百分点），未逐格复刻。

## 复习清单

- [ ] 我能说出延迟毒性造成的「信息缺失 + 入组暂停」两难。
- [ ] 我能用 $\lambda\tau$ 估算稳态悬置人数。
- [ ] 我知道行政性删失与信息性删失的区别，以及 KM/fCRM 依赖哪一个。
- [ ] 我能写出 $q_i=\Pr(S\le\tau\mid S>u_i)$ 并推导 (8.1)。
- [ ] 我知道 $q_i$ 的两个端点：$u=0$ 时 $q=\pi$，$u=\tau$ 时 $q=0$。
- [ ] 我能写出 KM 形式 $\hat q_i=[\hat S(u_i)-\hat S(\tau)]/\hat S(u_i)$。
- [ ] 我能写出分数化数据 $y_i$ 的三分支定义（1 / 0 / $\hat q_i$）。
- [ ] 我能写出 $\hat p_j=\frac1{n_j}\sum y_i$ 并说明它为什么无偏。
- [ ] 我能写出 fCRM 的指数模型与分数幂似然。
- [ ] 我知道 fCRM 为什么需要「第一例 DLT」启动阶段。
- [ ] 我能写出 TITE-CRM 的权重 $w_i=1$（DLT）或 $u_i/\tau$（无 DLT）。
- [ ] 我能写出 TITE 的加权二项似然，并说明删失者被当作 $y=0$。
- [ ] 我能说清 fCRM 的 $q$ 与 TITE 的 $w$ 方向相反、不能互换。
- [ ] 我能手算 A/B/C 三人例的 fCRM 后验（$w_L\approx0.704$）。
- [ ] 我能手算同一例的 TITE 后验（$w_L\approx0.681$）并比较。
- [ ] 我知道把未完访者当 0 的偏倚方向永远一致：低估毒性、倾向升级。
- [ ] 我能说明「最后再补数据」为什么救不了升级决策。
- [ ] 我能列出 8.4 模拟必须扫的 5 类场景与 5 个指标。
- [ ] 我知道原书实例 1 的结论：TITE 常选 $d_5$，fCRM 高约 10 个百分点。
- [ ] 我知道不能把实例 1 的 +10 点外推成「fCRM 全面更优」。
- [ ] 我能说出 $q_i$ 与第 4 章 KM 风险集的相似与不同。
- [ ] 我知道权重/分数必须夹在 $[0,1]$。
- [ ] 我知道 TITE 权重必须事前冻结，不能边做边改。
- [ ] 我知道 $\hat q_i$ 是 plug-in，未计入其抽样不确定性。
- [ ] 我知道汇总 KM 假设各剂量毒性时间分布相同；若不同会有偏。
- [ ] 我能用 Weibull 分布校准 $F(\tau)=\pi$ 并算 $q(u)$。
- [ ] 我能比较暂停/连续入组的试验时长与信息代价。
- [ ] 我能写出安全规则 $\Pr(p_j>\phi\mid\mathcal D)>\lambda$ 并说明它拦不住主动升级。
- [ ] 我能根据窗长、入组速率、实现能力在 fCRM/TITE/暂停之间做选择。
- [ ] 我能复现 `code/chapter-08.R` 的 $q$、四人例与 KM 数值。
- [ ] 我能把 `pagemark p.N` 换算成印刷页（减 14）。
- [ ] 我知道本章哪些内容是「教学补充」而非原书正文。

## 延伸阅读

- **Yin, Zheng & Xu (2012, 2013)**：fCRM 的原始论文；KM 重加权与分数化数据的来源。
- **Cheung & Chappell (2000)**：TITE-CRM 原始论文；加权二项似然与 $w=u/\tau$。
- **Braun (2006)**：把 TITE-CRM 扩展到早发/迟发混合毒性。
- **Mauguen, Le Deley & Zohar (2011)**：EWOC 中的 TITE 加权。
- **Bekele et al. (2008)**：预测性风险方法监测延迟毒性。
- **Yuan & Yin (2011d)**：EM 算法的剂量探寻设计。
- **Efron (1967); Portnoy (2003)**：删失重加权的理论性质。
- **Kaplan & Meier (1958)**：KM 估计原始论文；本讲 $\hat S$ 的基础。
- 原书 8.5 小结（印刷页 178）按「分数化 / TITE / EM / 预测风险」列出文献，可按需选读。

> **下一讲**：[第 9 章　联合用药的剂量探寻方法](09-drug-combination.html) —— 一个剂量变成两个药的剂量矩阵，剂量之间不再能全排序；第 1 章的 Copula 与第 7 章的 BOIN 要一起上场。
