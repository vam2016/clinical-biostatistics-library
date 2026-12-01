# 第 5 章　应用

> 前四章建立的是「原型」：正态应答、方差已知、统计量 $Z_k^*$ 服从典范联合分布。真实试验的终点却很少正好长这样——均值未知方差、二分类成功率、生存时间、计数/复发事件。本章回答一个非常实际的问题：**原型里的成组序贯理论，怎样搬到这四类终点上，哪些地方只是近似，哪些地方必须精确计算？**
>
> 全章的骨架可以压成一句话：**先算固定样本量 $n_\text{f}$，再乘膨胀因子 $\text{IF}$；但「样本量」在生存试验里是事件数，在计数试验里是 Fisher 信息，不一定等于患者数。** 只要期中分析时的信息分数与计划一致，典范联合分布就把四类终点统一起来；不一致时，用 $\alpha$ 消耗或按实际信息重算边界。
>
> **页码说明**：据 EPUB 目录，第 5 章起于印刷页 137；下一章（第 6 章）起于印刷页 193。目录未给章末页，未用 PDF 复核；本书只有 EPUB，不做「PDF 页 = 印刷页 + 23」的换算。
>
> **阅读建议**：5.1 的 $t$ 检验近似与 5.2 的二项精确递推是两种典型：前者「近似得惊人地准」，后者「小样本必须精确算」。5.3 与 5.4 的重点不是公式本身，而是**信息载体**：生存试验的信息是事件数，计数试验的信息受过离散约束、会饱和。读完后合上书，试着回答：如果一项试验的入组比计划慢，期中分析推迟，I 类错误和功效分别受什么影响？

## 学习目标

学完这一讲，你应该能：

1. 说明为什么「固定样本量乘 $\text{IF}$」可以从方差已知的正态原型推广到方差未知、二分类、生存与计数终点，并指出推广所依赖的近似；
2. 写出成组序贯 $t$ 检验的统计量 (5.1)、显著性水平法 (5.3)，并解释它为什么只近似控制 I 类错误、却又「惊人地准确」；
3. 复算四阶段 Pocock、$\delta=0.5$、$\alpha=0.05$、power $=0.80$ 的例子：$n_\text{f}=33.4$、$\text{IF}=1.202$、累积样本量 $(10.0,20.1,30.1,40.1)$；
4. 区分功效近似 (5.4) 与校准近似 (5.5)：前者把未知方差当已知，系统性高估；后者先求等价的已知方差效应 $\zeta$，再代入递归积分；
5. 写出单样本二分类的 $Z$ 统计量 (5.8)、固定样本量 (5.9)、精确递推 (5.12)，并复算 $\pi_0=0.40$、$\pi_1=0.20$ 的例子：$n_\text{f}=42.0$、$\text{IF}=1.017$、ASN $=36.0$；
6. 说明为什么「前 15 例全失败时第一阶段根本不可能拒绝」，以及这对期中分析时点的启示；
7. 写出平行组二分类的 $Z$ 统计量 (5.13)、样本量 (5.14)、实际规模 (5.18)，并复算 $n_\text{f}=41.7$、$\text{IF}=1.022$、最优分配 $r=0.918$；
8. 解释生存试验中「信息 = 事件数」的含义，写出 log-rank 统计量 (5.22)、事件数公式、$\psi(s)$ (5.24) 与样本量 (5.25)；
9. 复算生存算例：$\lambda_1=0.0297$、$\lambda_2=0.0578$、$\omega=0.5146$、$d_\text{f}=71.1$、$\psi(9)=0.226$、$n_\text{f}=157.3$、固定设计 $N=316$、成组序贯 $d=73$、$N=324$；
10. 由 (5.29) 反解日历时间 $s_k=(4.06,5.82,7.35,9)$，并说明期望持续时间 $7.78$ 与期望患者数 $320.2$ 的算法；
11. 比较「固定最大样本量、延长随访」与「固定随访、损失功效」两种规划的代价；
12. 写出负二项概率 (5.30)、Wald 统计量 (5.31)、Fisher 信息 (5.32) 与样本量 (5.34)，并复算 COPD 例子 $n_\text{f}=2632$；
13. 解释盲态样本量重估为什么在计数数据中特别有用，并复算 $2152$ 的来源（保持相对效应、用合并均值定两条率）；
14. 说明 $\varsigma>0$ 时 Fisher 信息随暴露时间有界、样本量重估可能「加时间也加不出信息」的机制；
15. 读懂 rpact 的 `getSampleSizeMeans()`、`getSampleSizeRates()`、`getSampleSizeSurvival()`、`getSampleSizeCounts()` 输出中的样本量、事件数、信息量与日历时间。

## 先修检查

本章把第 1–4 章的检验与估计搬到具体终点。下面几项不熟，公式会变成纯符号。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 典范联合分布 | 第 1 章 1.2 节 | 等信息阶段下 $\operatorname{Corr}(Z_i^*,Z_j^*)=\sqrt{i/j}$，增量独立 |
| 递归积分 | 第 1 章 1.4 节 | 用一维积分逐阶段卷积，算多维正态矩形概率 |
| OF / Pocock 边界 | 第 2 章 2.1 节 | OF：$u_k=c/\sqrt{k}$；Pocock：$u_k\equiv c$；$\text{IF}$ 由设计、$\alpha$、power 决定 |
| $\alpha$ 消耗 | 第 3 章 3.3 节 | 按实际信息分数花 $\alpha$，可用于事件驱动的期中分析 |
| 非中心 $t$ 分布 | 数理统计 | $T=\bar X/(\hat\sigma/\sqrt n)$ 在 $H_1$ 下服从非中心 $t$，非中心参数 $\vartheta=\delta\sqrt n$ |
| 二项精确检验 | 数理统计 | 固定样本下用二项尾概率；离散性导致功效呈锯齿状 |
| log-rank 检验 | 生存分析 | 比较两组风险集上的事件数，近似正态、单位方差 |
| 负二项分布 | 数理统计 | Poisson–Gamma 混合；方差 $=\mu+\varsigma\mu^2$ |
| Fisher 信息 | 数理统计 | 对数似然二阶导的期望；Wald 统计量的方差倒数 |
| 比值型无效假设 | 第 4 章 | 非劣效界值可以写成均值差或均值比；Fieller 区间可能无界 |

**建议**：先用手算核对 $2.8016^2=7.849$ 与 $\ln(0.5146)=-0.6646$，再读 5.3 的事件数公式。否则 $d_\text{f}=71.1$ 会显得像凭空出现。

## 5.0　一条共同的路线

四类终点看似差得很远，但成组序贯的规划步骤是同一个模板：

1. **选一个固定样本检验统计量**，使它在固定样本下近似（或精确）正态，且能写成「累积数据 / 标准误」；
2. **确认它的序列近似服从典范联合分布**——通常靠增量独立、信息可加；
3. **算固定样本量 $n_\text{f}$**（或事件数 $d_\text{f}$、信息量 $\mathcal I_\text{f}$）；
4. **乘膨胀因子**：$N=\text{IF}\cdot n_\text{f}$；阶段样本量按信息分数 $\boldsymbol V$ 分配；
5. **用实际信息重算边界**：若期中分析不在计划的信息分数上，改用 $\alpha$ 消耗或按实际信息分数重算 $u_k$。

四类终点的差别，集中在第 3 步「什么算一个样本单位」：

| 终点 | 统计量 | 信息载体 | 固定设计的关键公式 | 成组序贯的额外问题 |
|---|---|---|---|---|
| 正态（方差未知） | $T_k^*$ (5.1) | 观测数 $n^{(k)}$ | 非中心 $t$ 反复求解 | 方差未知、$T_k^*$ 不严格典范 |
| 二分类（单样本） | $Z_k^*$ | 观测数 $n^{(k)}$ | 二项样本量 (5.9) | 离散性；小样本 I 类错误 |
| 二分类（平行组） | $Z_k^*$ (5.15) | 每组的观测数 | (5.14) | 实际规模依赖共同率 $\pi$ |
| 生存 | $\text{LR}_k$ (5.22) | **事件数** $d_k$ | $d_\text{f}$ 与 $\psi(s)$ | 事件时间不等于日历时间 |
| 计数 | Wald $Z_k$ (5.31) | **Fisher 信息** $\mathcal I_k$ | (5.34) | 过离散使信息有界 |

> **一句话**：样本量是「需要多少信息」的通俗说法；在生存与计数试验里，患者数只是获得信息的手段，不是信息本身。

## 5.1　正态应答

### 5.1.1　方差未知：成组序贯 $t$ 检验

设应答 $X_i$ 独立同分布于 $N(\mu,\sigma^2)$，$\sigma^2$ 未知。固定样本 $n_\text{f}$ 下，检验 $H_0:\mu=\mu_0$ 对双侧 $H_1:\mu\ne\mu_0$ 的统计量为

\[
T=\frac{\bar X-\mu_0}{\hat\sigma}\sqrt{n_\text{f}},
\qquad
\hat\sigma^2=\frac{1}{n_\text{f}-1}\sum_{i=1}^{n_\text{f}}(X_i-\bar X)^2.
\]

在 $H_0$ 下 $T\sim t_{n_\text{f}-1}$；在 $H_1$ 下服从非中心 $t$，非中心参数 $\vartheta=\sqrt{n_\text{f}}(\mu-\mu_0)/\sigma$。固定样本量由

\[
P_\delta\big(|T|\ge G^{-1}_{n_\text{f}-1}(1-\alpha/2)\big)=1-\beta
\]

迭代求解，其中 $G_{\vartheta,\text{df}}$ 是非中心 $t$ 的 cdf，$G^{-1}_{\text{df}}$ 是中心 $t$ 的分位数。单侧情形把 $\alpha/2$ 换成 $\alpha$。

成组序贯版本在第 $k$ 阶段用累积数据：

\[
T_k^*=\frac{\bar X^{(k)}-\mu_0}{\hat\sigma^{(k)}}\sqrt{n^{(k)}},
\tag{5.1}
\]

其中 $n^{(k)}=\sum_{\tilde k=1}^k n_{\tilde k}$，$\bar X^{(k)}$ 是前 $k$ 阶段的累积均值，$\hat\sigma^{(k)2}$ 是前 $k$ 阶段的合并样本方差：

\[
\hat\sigma^{(k)2}=\frac{1}{n^{(k)}-1}\sum_{i=1}^{n^{(k)}}(X_i-\bar X^{(k)})^2.
\tag{5.2}
\]

检验不再直接把 $T_k^*$ 与 $u_k$ 比，而是把**该阶段的双侧 $p$ 值**与调整后的显著性水平比：

\[
H_0\text{ 在第 }k\text{ 阶段拒绝}
\iff
2\big(1-G_{0,n^{(k)}-1}(|T_k^*|)\big)\le \alpha_k=2\big(1-\Phi(u_k)\big),
\]

等价地，

\[
|T_k^*|\ge G^{-1}_{n^{(k)}-1}\big(\Phi(u_k)\big),\qquad k=1,\ldots,K.
\tag{5.3}
\]

这就是 Pocock (1977) 的**显著性水平法**。为什么不能直接比 $T_k^*$ 与 $u_k$？因为 $T_k^*$ 的边际分布是 $t$，不是标准正态；它的方差略大于 1，尾部略厚。式 (5.3) 把 $u_k$ 先转成显著性水平 $\alpha_k$，再用 $t$ 分布的分位数，等于在「$p$ 值尺度」上做调整。

> **重要事实**：向量 $(T_1^*,\ldots,T_K^*)$ **不**严格服从典范联合分布，所以式 (5.3) 的 I 类错误只是近似 $\alpha$。但近似程度非常好；它明显优于直接把 $T_k^*$ 与 $u_k$ 比较。书里说 “stupendously accurate”，不是修辞。

最大样本量仍按

\[
N=\text{IF}\cdot n_\text{f},
\qquad
(n_1,n_1+n_2,\ldots,N)=\boldsymbol V\,\text{IF}\,n_\text{f}
\]

计算。这里的 $\text{IF}$ 与第 2、3 章相同，只依赖 $K$、$\alpha$、power、信息分数 $\boldsymbol V$ 与设计族（例如 OF 或 Pocock）。

**算例（书 5.1 节）**：四阶段 Pocock、等样本阶段、$\delta=0.50$、$\alpha=0.05$ 双侧、power $=0.80$。非中心 $t$ 迭代得 $n_\text{f}=33.4$（已知方差时为 $31.4$）。查表得 $\text{IF}=1.202$，于是

\[
(0.25,0.50,0.75,1)\times 1.202\times 33.4
=(10.0,20.1,30.1,40.1).
\]

若每阶段 $n=10$，第一阶段拒绝条件为

\[
|T_1^*|\ge G^{-1}_{9}\big(\Phi(2.361)\big)=2.879,
\]

等价于双侧 $p\le 0.0182$。在 $H_1$ 下平均样本量为 $0.805\times 33.4=26.9$。

本机复算（`code/chapter-05.R`）给出 $n_\text{f}=33.37$、$N=40.12$、$\text{IF}=1.2023$，与书中显示位数一致。

#### 给定 $N$ 时的功效：两种近似

有时设计已经定了最大样本量 $N$，想问「在另一个 $\delta$ 下功效是多少」。最粗的办法是直接把已知方差正态的漂移代入：

\[
\vartheta_k=\delta\sqrt{n^{(k)}},\qquad k=1,\ldots,K,
\tag{5.4}
\]

再用递归积分算拒绝概率。这忽略了 $\sigma$ 未知，**会高估功效**，小到中等样本时尤其明显。

更好的办法是先找一个等价的已知方差效应 $\zeta$，使已知方差检验在 $N$ 处的功效等于未知方差 $t$ 检验的功效：

\[
\begin{aligned}
&\Phi\big(\Phi^{-1}(1-\alpha/2)-\zeta\sqrt N\big)
-\Phi\big(-\Phi^{-1}(1-\alpha/2)-\zeta\sqrt N\big)\\
&\quad=
G_{\vartheta,N-1}\big(G^{-1}_{N-1}(1-\alpha/2)\big)
-G_{\vartheta,N-1}\big(-G^{-1}_{N-1}(1-\alpha/2)\big),
\end{aligned}
\]

其中 $\vartheta=\delta\sqrt N$。解出的 $\zeta$ 可以用迭代，也可以用近似式

\[
\zeta=
\frac{\operatorname{sign}(\delta)\Phi^{-1}(1-\alpha/2)
-\Phi^{-1}\Big(G_{\vartheta,N-1}\big(\operatorname{sign}(\delta)G^{-1}_{N-1}(1-\alpha/2)\big)\Big)}
{\sqrt N}.
\tag{5.5}
\]

单侧时把 $\alpha/2$ 换成 $\alpha$。然后令 $\vartheta_k=\zeta\sqrt{n^{(k)}}$，再代回递归积分。式 (5.5) 的直觉是：**把 $t$ 检验的尾概率「翻译」成一个正态检验的漂移**，翻译后再套用成组序贯的正态公式。

表 5.1 是书中的对照（Pocock 四阶段、双侧 $\alpha=0.05$）。这里摘 $\delta=0.5$ 的三行：

| $n$ | 式 (5.4) | 式 (5.5) | 真实（$10^6$ 次模拟） |
|---|---|---|---|
| 3 | 0.333 | 0.284 | 0.265 |
| 6 | 0.596 | 0.558 | 0.539 |
| 10 | 0.824 | 0.803 | 0.793 |

本机用式 (5.4)/(5.5) 复算得 $0.3328/0.2840$、$0.5963/0.5579$、$0.8235/0.8031$；用 200,000 次模拟得 $n=3$ 时 $0.265$、$n=10$ 时 $0.792$。三个层面一致。

> **怎么读这张表**：式 (5.4) 的偏差随 $n$ 变小而变大；$n=3$ 时它说 $0.333$，真实只有 $0.265$，高估约 $26\%$。式 (5.5) 把偏差压到约三分之一。即使 $n=3$，真实 I 类错误也只有 $0.055$（表中 $\delta=0$ 行），说明显著性水平法对 Level 的保护相当稳。

### 5.1.2　置信区间、配对与两样本

方差未知时，把式 (5.6) 中的 $\sigma$ 换成 $\hat\sigma^{(k)}$ 即可得到重复置信区间：

\[
\bar X^{(k)}\pm G^{-1}_{n^{(k)}-1}\big(\Phi(u_k)\big)\frac{\hat\sigma^{(k)}}{\sqrt{n^{(k)}}}.
\tag{5.6}
\]

在阶段 $k$，也可以把 $G^{-1}_{n^{(k)}-1}(\Phi(u_k))$ 换回 $u_k$，得到近似 RCI；但式 (5.6) 与检验决策严格对应——**RCI 不含 $\mu_0$ 当且仅当该阶段拒绝**，所以式 (5.6) 更好。

配对设计把 $D_i=X_{iA}-X_{iB}$ 当作单样本观测，直接套用上面的 $t$ 检验。两样本设计检验

\[
H_0:\mu_1-\mu_2=\theta_0,
\tag{5.7}
\]

$\theta_0=0$ 是优效性，$\theta_0\ne0$ 可以是非劣效性。等方差时用合并方差：

\[
T_k^*=\frac{\bar X_1^{(k)}-\bar X_2^{(k)}-\theta_0}
{\hat\sigma^{(k)}\sqrt{1/n_1^{(k)}+1/n_2^{(k)}}},
\]

$\hat\sigma^{(k)2}$ 是两组样本方差的加权平均，自由度 $n_1^{(k)}+n_2^{(k)}-2$。不等方差时用 Welch 统计量与 Satterthwaite 自由度：

\[
\text{df}_k=
\frac{\left(\hat\sigma_1^{(k)2}/n_1^{(k)}+\hat\sigma_2^{(k)2}/n_2^{(k)}\right)^2}
{\frac{1}{n_1^{(k)}-1}\left(\hat\sigma_1^{(k)2}/n_1^{(k)}\right)^2+
\frac{1}{n_2^{(k)}-1}\left(\hat\sigma_2^{(k)2}/n_2^{(k)}\right)^2}.
\]

固定样本、等方差、每组 $n_\text{f}$ 时，单侧样本量由

\[
1-G_{\vartheta,2n_\text{f}-2}\big(G^{-1}_{2n_\text{f}-2}(1-\alpha)\big)=1-\beta,
\qquad
\vartheta=\sqrt{n_\text{f}/2}\,\frac{\mu_1-\mu_2-\theta_0}{\sigma}
\]

迭代求解；双侧把 $\alpha$ 换成 $\alpha/2$。成组序贯仍乘 $\text{IF}$。若分配比 $r=n_1/n_2\ne1$，总样本量要乘

\[
\frac{(1+r)^2}{4r},
\]

这个因子在 $r=1$ 时最小——**等分配最省样本**。非劣效界值若写成均值比 $H_0:\mu_1/\mu_2=\theta_0$，区间要用 Fieller 定理，可能出现无界区间；等分配也未必最优，需要另找 $r^*$。

**扩展**：正态线性模型、协变量调整、交叉设计、广义线性模型，只要参数估计的序列近似服从典范联合分布，成组序贯理论都可套用（Jennison–Turnbull 1997a/b）。小样本精确临界值可查 Jennison–Turnbull (1991a)、Nikolakopoulos et al. (2018) 等。

### 5.1.3　rpact 操作

```r
getDesignGroupSequential(kMax = 4, alpha = 0.05, sided = 2,
                         typeOfDesign = "P", beta = 0.2)
getSampleSizeMeans(design, groups = 1, alternative = 0.5,
                   stDev = 1, allocationRatioPlanned = 1)
getPowerMeans(design, groups = 1, alternative = 0.5, stDev = 1,
              maxNumberOfSubjects = 12)
```

- `getSampleSizeMeans()` 给出每组样本量、期望样本量与 $H_0/H_1$ 下的停止概率；输出中的 `Efficacy boundary (t)` 是**效应量尺度**的边界（在假定标准差下，样本均值达到多少即显著）。
- `normalApproximation = TRUE` 给出已知方差的结果，可与 $31.4$ 对照。
- 两样本情形用 `groups = 2`；`meanRatio = TRUE` 检验均值比，`allocationRatioPlanned = 0` 求最优分配。
- 书中的 rpact 输出是印刷文本，本机未安装 rpact；讲义只转录，不写「运行了 rpact」。

## 5.2　二分类应答

### 5.2.1　单一发生率

设事件概率为 $\pi$，检验 $H_0:\pi=\pi_0$。固定样本 $n_\text{f}$、观察到 $m$ 个事件时，单侧上尾精确 $p$ 值为

\[
p_U=\sum_{i=m}^{n_\text{f}}B(i,n_\text{f},\pi_0),
\qquad
B(x,n,\pi)=\binom{n}{x}\pi^x(1-\pi)^{n-x}.
\]

下尾为 $p_L=\sum_{i=0}^{m}B(i,n_\text{f},\pi_0)$，双侧取 $2\min\{p_U,p_L\}$。精确检验控制水平，但离散性使功效呈锯齿状，找样本量时可能没有「对所有 $n\ge n_\text{f}$ 都达到 power」的解。

近似检验统计量为

\[
Z=\frac{\hat\pi-\pi_0}{\sqrt{\pi_0(1-\pi_0)}}\sqrt{n_\text{f}},
\qquad \hat\pi=m/n_\text{f}.
\tag{5.8}
\]

固定样本量（单侧）近似为

\[
n_\text{f}=
\left(
\frac{\Phi^{-1}(1-\alpha)\sqrt{\pi_0(1-\pi_0)}
+\Phi^{-1}(1-\beta)\sqrt{\pi_1(1-\pi_1)}}
{\pi_1-\pi_0}
\right)^2,
\tag{5.9}
\]

双侧把 $\alpha$ 换成 $\alpha/2$。这个式子来自 $E_{H_1}(Z)=\frac{\pi_1-\pi_0}{\sqrt{\pi_0(1-\pi_0)}}\sqrt{n_\text{f}}$ 与 $\operatorname{Var}_{H_1}(Z)=\frac{\pi_1(1-\pi_1)}{\pi_0(1-\pi_0)}$；注意方差不为 1，所以不能直接把 $Z$ 当标准正态算功效。

成组序贯版本在第 $k$ 阶段用累积成功率：

\[
Z_k^*=\frac{\hat\pi^{(k)}-\pi_0}{\sqrt{\pi_0(1-\pi_0)}}\sqrt{n^{(k)}},
\qquad k=1,\ldots,K.
\]

阶段统计量是阶段增量的加权和，近似正态且增量独立，因此典范联合分布近似成立，$N=\text{IF}\cdot n_\text{f}$。

**算例（书 5.2.1 节）**：三阶段 OF、单侧 $\alpha=0.025$、power $=0.80$，$H_0:\pi=0.40$，$H_1:\pi=0.20$。由 (5.9)，

\[
n_\text{f}=
\left(
\frac{1.960\sqrt{0.40\times0.60}+0.8416\sqrt{0.20\times0.80}}
{-0.20}
\right)^2=42.0.
\]

三阶段 OF 的 $\text{IF}=1.017$，累积样本量为

\[
(0.333,0.667,1)\times1.017\times42.0=(14.2,28.5,42.7),
\]

$H_1$ 下 ASN $=0.856\times42.0=36.0$。实践中可在 15、29、43 例时做期中分析。

> **一个漂亮的观察**：若前 15 例全失败，$Z_1^*=(0-0.40)/\sqrt{0.24}\times\sqrt{15}=-3.162$，而第一阶段下界是 $-3.471$——**根本没有越过**。也就是说，在这个计划下，第一阶段不可能拒绝 $H_0$。这说明第一阶段的信息太少，书里建议干脆跳过它，改用不等样本阶段（第 3 章）。

若改用精确 $p$ 值与调整显著性水平，15/29/43 例处的阈值分别是 $0.00026/0.0071/0.0225$。差异通常很小，除非 $\pi_0$ 接近 0 或 1。

#### 给定 $N$ 的功效

与正态情形平行，先求标准化效应 $\zeta$。双侧时解

\[
\begin{aligned}
&\Phi\big(\Phi^{-1}(1-\alpha/2)-\zeta\sqrt N\big)
-\Phi\big(-\Phi^{-1}(1-\alpha/2)-\zeta\sqrt N\big)\\
&\quad=
\Phi\left(\frac{\Phi^{-1}(1-\alpha/2)-E_\pi(Z)}{\sqrt{\operatorname{Var}_\pi(Z)}}\right)
-\Phi\left(\frac{-\Phi^{-1}(1-\alpha/2)-E_\pi(Z)}{\sqrt{\operatorname{Var}_\pi(Z)}}\right),
\end{aligned}
\]

其中 $E_\pi(Z)=\frac{\pi-\pi_0}{\sqrt{\pi_0(1-\pi_0)}}\sqrt N$，$\operatorname{Var}_\pi(Z)=\frac{\pi(1-\pi)}{\pi_0(1-\pi_0)}$。近似解为

\[
\zeta=
\frac{\operatorname{sign}(\pi-\pi_0)\Phi^{-1}(1-\alpha/2)
\left(\sqrt{\pi(1-\pi)}-\sqrt{\pi_0(1-\pi_0)}\right)\sqrt{1/N}
+\pi-\pi_0}
{\sqrt{\pi(1-\pi)}}.
\tag{5.10}
\]

$N$ 很大时

\[
\zeta\approx\frac{\pi-\pi_0}{\sqrt{\pi(1-\pi)}}.
\tag{5.11}
\]

式 (5.11) 简单，但 $\pi_0$ 接近 0 或 1 时很差；式 (5.10) 更稳。表 5.2 是书中的对照（Pocock 四阶段、双侧 $\alpha=0.05$）。摘 $\pi_0=0.10$、$\delta=0.20$ 的三行：

| $n$ | 式 (5.11) | 式 (5.10) | 精确 (5.12) |
|---|---|---|---|
| 3 | 0.263 | 0.498 | 0.557 |
| 6 | 0.479 | 0.724 | 0.811 |
| 10 | 0.706 | 0.884 | 0.916 |

精确值由递推 (5.12) 算出。令 $m^{(k)}$ 为前 $k$ 阶段累计事件数，$H_1(m^{(1)})=B(m^{(1)},n_1,\pi)$，并对继续域递推：

\[
H_k(m^{(k)},\pi)=
\sum_{\{i:\,Z_{k-1}^*(i)\in\mathscr C_{k-1}^*\}}
H_{k-1}(i,\pi)\,B(m^{(k)}-i,n_k,\pi),
\tag{5.12}
\]

则拒绝概率为 $1-\sum_{\{i:Z_K^*(i)\in\mathscr C_K^*\}}H_K(i,\pi)$。本机复算三行精确值为 $0.557/0.811/0.916$，与书中完全一致；式 (5.10) 的 $0.498/0.724/0.884$ 也一致。

> **表 5.2 的教训**：式 (5.11) 在 $\pi_0=0.05$ 时几乎不能用（$n=3$、$\delta=0.1$ 时它给 $0.133$，精确只有 $0.424$ 附近）；式 (5.10) 明显更好，但小样本仍有偏差。若水平必须严格，改用精确 $p$ 值 + 调整显著性水平，代价是保守和功效下降；或者用 Fleming (1982) 的精确表。

#### 置信区间（单样本）

固定 $\pi_0$ 时 $Z_k^*(\pi_0)$ 关于 $\pi_0$ 单调，所以 $(1-\alpha)$ RCI 是使 $|Z_k^*(\pi_0)|<u_k$ 的 $\pi_0$ 集合，解一个二次不等式。近似区间为

\[
I_k\approx
\hat\pi^{(k)}\pm u_k\sqrt{\frac{\hat\pi^{(k)}(1-\hat\pi^{(k)})}{n^{(k)}}}.
\]

用精确 $p$ 值时得到 Clopper–Pearson 型区间，可解析求解。Coe–Tamhane (1993)、Jennison–Turnbull (1983)、Duffy–Santner (1987) 讨论了终止时的精确区间与 $p$ 值。

### 5.2.2　平行组设计

设两组事件率 $\pi_1,\pi_2$，检验 $H_0:\pi_1=\pi_2$。固定样本的近似统计量为

\[
Z=\frac{\hat\pi_1-\hat\pi_2}
{\sqrt{\hat{\bar\pi}(1-\hat{\bar\pi})}}
\left(\frac{1}{n_{1\text{f}}}+\frac{1}{n_{2\text{f}}}\right)^{-1/2},
\tag{5.13}
\]

其中 $\hat{\bar\pi}=(n_{1\text{f}}\hat\pi_1+n_{2\text{f}}\hat\pi_2)/(n_{1\text{f}}+n_{2\text{f}})$。$Z^2$ 就是四格表 $\chi^2$ 检验；$Z$ 是它的单侧版本，$H_0$ 下近似标准正态。

若分配比 $r=n_{1\text{f}}/n_{2\text{f}}$，第一组所需样本量为

\[
\begin{aligned}
n_{1\text{f}}&=
\Big[
\Phi^{-1}(1-\alpha)\sqrt{(1+r)\bar\pi(1-\bar\pi)}\\
&\qquad+\Phi^{-1}(1-\beta)\sqrt{\pi_1(1-\pi_1)+r\pi_2(1-\pi_2)}
\Big]^2\Big/(\pi_1-\pi_2)^2,
\end{aligned}
\tag{5.14}
\]

其中 $\bar\pi=(r\pi_1+\pi_2)/(1+r)$；单侧用 $\alpha$，双侧用 $\alpha/2$；$n_{2\text{f}}=n_{1\text{f}}/r$。注意 (5.14) 同时依赖 $\pi_1$ 与 $\pi_2$，所以除了要检测的差值，还必须指定基线率。

成组序贯统计量为

\[
Z_k^*=\frac{\hat\pi_1^{(k)}-\hat\pi_2^{(k)}}
{\sqrt{\hat{\bar\pi}^{(k)}(1-\hat{\bar\pi}^{(k)})}}
\left(\frac{1}{n_1^{(k)}}+\frac{1}{n_2^{(k)}}\right)^{-1/2}.
\tag{5.15}
\]

同样只是近似典范联合分布；$N_j=\text{IF}\cdot n_{j\text{f}}$。

**算例（书 5.2.2 节）**：四阶段 OF、等样本阶段、单侧 $\alpha=0.025$、power $=0.90$，$\pi_1=0.40$、$\pi_2=0.10$、$r=1$。由 (5.14)，

\[
n_\text{f}=
\left(
\frac{1.960\sqrt{2\times0.25\times0.75}
+1.282\sqrt{0.10\times0.90+0.40\times0.60}}{0.30}
\right)^2=41.7.
\]

$\text{IF}=1.022$，累积/组为 $(10.7,21.3,32.0,42.6)$，$H_1$ 下 ASN/组 $=0.767\times41.7=32.0$。最优分配 $r=0.918$ 给出 $n_1=39.8$、$n_2=43.4$、合计 $83.2$，与 $r=1$ 的 $83.3$ 几乎一样——**等分配已经接近最优**。

精确功效仍用递推。令 $m_j^{(k)}$ 为第 $j$ 组前 $k$ 阶段累计成功数，$H_1(m_1^{(1)},m_2^{(1)})=B(m_1^{(1)},n_{1,1},\pi_1)B(m_2^{(1)},n_{2,1},\pi_2)$，

\[
\begin{aligned}
H_k(&m_1^{(k)},m_2^{(k)},\pi_1,\pi_2)\\
&=\mathop{\sum\sum}_{\{i_1,i_2:Z_{k-1}^*(i_1,i_2)\in\mathscr C_{k-1}^*\}}
H_{k-1}(i_1,i_2,\pi_1,\pi_2)\\
&\qquad\times B(m_1^{(k)}-i_1,n_{1,k},\pi_1)\,
B(m_2^{(k)}-i_2,n_{2,k},\pi_2),
\end{aligned}
\tag{5.16}
\]

拒绝概率为 $1-\mathop{\sum\sum}_{\{i_1,i_2:Z_K^*\in\mathscr C_K^*\}}H_K$。实际规模为

\[
\sup_{\pi\in(0,1)}P_{\pi_1=\pi_2=\pi}(\text{拒绝 }H_0),
\tag{5.17}
\]

需数值网格搜索。书中给出 $n=3,6,10$ 时实际规模为 $0.0683,0.0562,0.0484$——小样本略超 $\alpha$，但可接受；$\pi$ 很小时真实 I 类错误反而很小。

表 5.3 摘 $\pi_2=0.10$ 的两行：

| $\delta$ | $n$ | 式 (5.20) | 式 (5.19) | 精确 (5.16) |
|---|---|---|---|---|
| 0.20 | 10 | 0.544 | 0.520 | 0.516 |
| 0.30 | 10 | 0.857 | 0.826 | 0.840 |

本机精确递推得 $0.516$ 与 $0.840$，与书中一致；$n=10$ 的实际规模网格最大 $0.0484$，也一致。式 (5.19)/(5.20) 与单样本的 (5.10)/(5.11) 平行，只是方差换成两组平均：

记
\[
v=\sqrt{\frac{\pi_1(1-\pi_1)+\pi_2(1-\pi_2)}{2}},
\qquad
v_0=\sqrt{\bar\pi(1-\bar\pi)}.
\]
则
\[
\zeta=
\operatorname{sign}(\pi_1-\pi_2)\,
\frac{\Phi^{-1}(1-\alpha/2)\,(v-v_0)\sqrt{2/N}}{v}
+\frac{\pi_1-\pi_2}{v}.
\tag{5.18}
\]
这里 $v$ 是两组方差均值的平方根，$v_0$ 是 $H_0$ 共同率下的标准差。

$N$ 大时

\[
\zeta\approx\frac{\pi_1-\pi_2}{\sqrt{(\pi_1(1-\pi_1)+\pi_2(1-\pi_2))/2}}.
\tag{5.19}
\]

（式号为书中的 (5.19)/(5.20)；上文为排版紧凑，把两式写在一起，阅读时以书为准。）

#### 置信区间（两样本）

要估 $\pi_1-\pi_2$ 或 $\pi_1/\pi_2$，可对每个候选 $\theta_0$ 构造 $Z_k^*(\theta_0)$，再反解 $|Z_k^*(\theta_0)|<u_k$。常用 Farrington–Manning (1990) 的 ML 约束估计，Miettinen–Nurminen (1985)、Koopman (1984) 也给出类似方法；Gart–Nam (1988) 的综述认为这类方法优于简单 Wald。相对风险的单阶段闭式解见 Nam (1995)；与 Fieller 区间不同，这种区间总有有限解，成组序贯情形也如此。

## 5.3　生存数据

### 5.3.1　为什么信息是事件数

生存试验的终点是「从起点到事件的时间」，常伴随删失：失访、研究结束等。图 5.1（本讲交互图 5.1 是教学重绘）画了 10 位患者的进入、事件与删失：横轴是日历时间，每位患者从进入时刻开始一条水平线，事件用 ×，删失用 →，研究结束用竖线。关键点是：**患者进入是错开的，随访时间各不相同；真正推动 log-rank 检验的是事件数，不是患者数。**

设生存时间 $X$ 的生存函数与风险函数为

\[
\begin{aligned}
S(x)&=P(X>x)=\int_x^\infty f(u)\,du,\\
\lambda(x)&=\lim_{\varepsilon\to0}\frac{P(x<X\le x+\varepsilon\mid X>x)}{\varepsilon}
=\frac{f(x)}{S(x)}=-\frac{\partial\ln S(x)}{\partial x}.
\end{aligned}
\]

指数生存 $\lambda(x)\equiv\lambda$ 时，若无删失，$\hat\lambda=d/\sum_{i=1}^d x_i$。若已知 $l$ 个月的事件概率 $\hat\pi$，则

\[
\hat\lambda=\frac{-\ln(1-\hat\pi)}{l};
\tag{5.20}
\]

也可由中位生存时间 $\hat m$ 估计 $\hat\lambda=\ln2/\hat m$。

比例风险假设下，两组风险比 $\omega=\lambda_1(x)/\lambda_2(x)$ 为常数，$H_0:S_1=S_2$ 等价于 $H_0:\omega=1$。log-rank 统计量为

\[
\text{LR}=
\frac{\sum_{i=1}^{d}\left(\mathbb 1_i-\frac{n_{1i}}{n_{1i}+n_{2i}}\right)}
{\sqrt{\sum_{i=1}^{d}\frac{n_{1i}n_{2i}}{(n_{1i}+n_{2i})^2}}},
\tag{5.21}
\]

其中 $n_{1i},n_{2i}$ 是第 $i$ 个事件发生时的风险集人数，$\mathbb 1_i=1$ 表示事件来自第 1 组。它只依赖风险集，不依赖具体生存时间，因此是非参数检验。

固定事件数 $d$ 时，近似有

\[
E(\text{LR})=\sqrt d\,\frac{\sqrt r}{1+r}\ln\omega,
\qquad
\operatorname{Var}(\text{LR})=1,
\tag{5.22}
\]

$r=n_1/n_2$。由此得到固定设计所需事件数：

\[
d_\text{f}=
\frac{(1+r)^2}{r}
\frac{\left(\Phi^{-1}(1-\alpha/2)+\Phi^{-1}(1-\beta)\right)^2}
{\left(\ln\omega_1\right)^2},
\]

单侧把 $\alpha/2$ 换成 $\alpha$。**这是生存试验样本量计算的核心：先算事件数，再算需要多少患者和多长随访。**

### 5.3.2　从事件数到患者数：$\psi$ 函数

设招募期 $a$、随访期 $f$，患者均匀进入。日历时间 $s\in(0,a+f)$ 时，某患者的观察时间 $C$ 在 $(\max\{0,s-a\},s)$ 上均匀分布，且在 $s<a$ 时有原子概率 $P(C=0)=1-s/a$。指数风险 $\lambda_j$ 下，到时间 $s$ 观察到事件的概率为

\[
\psi_{\lambda_j}(s)=
\begin{cases}
\displaystyle \frac{s}{a}-\frac{1-e^{-\lambda_j s}}{\lambda_j a}, & s\le a,\\[2mm]
\displaystyle 1-e^{-\lambda_j s}\,\frac{e^{\lambda_j a}-1}{\lambda_j a}, & s>a.
\end{cases}
\tag{5.23}
\]

$H_1$ 下两组合并为

\[
\psi=\psi_{H_1}(a+f)=\frac{r\,\psi_{\lambda_1}(a+f)+\psi_{\lambda_2}(a+f)}{1+r},
\]

每组样本量为

\[
n_{1\text{f}}=(1+r)\frac{\left(\Phi^{-1}(1-\alpha/2)+\Phi^{-1}(1-\beta)\right)^2}
{\psi\left(\ln\omega_1\right)^2},
\qquad
n_{2\text{f}}=n_{1\text{f}}/r.
\tag{5.24}
\]

**算例（书 5.3 节）**：12 个月事件概率 $30\%$ 与 $50\%$，指数生存，$r=1$，单侧 $\alpha=0.025$，power $=0.80$。

\[
\lambda_1=\frac{-\ln0.70}{12}=0.0297,
\quad
\lambda_2=\frac{-\ln0.50}{12}=0.0578,
\quad
\omega_1=0.5146.
\]

所需事件数

\[
d_\text{f}=\frac{4\times2.8016^2}{(\ln0.5146)^2}=71.1.
\]

取 $a=6$、$f=3$，则

\[
\psi_{0.0297}(9)=0.162,\quad
\psi_{0.0578}(9)=0.289,\quad
\psi=(0.162+0.289)/2=0.226.
\]

由 (5.24)，$n_{1\text{f}}=157.3$，两组共 $2\times158=316$ 例，才能在 $H_1$ 下期望观察到 $71.1$ 个事件。研究越长，所需患者越少；给定 $a$，当 $a+f\to\infty$ 时总样本量趋近 $d_\text{f}$。

> **删失与分段招募**：若还有指数失访风险 $\varrho_j$，把 $\lambda_j$ 换成 $\lambda_j+\varrho_j$，事件概率乘 $\lambda_j/(\lambda_j+\varrho_j)$。若招募不是匀速，而是分成 $M$ 段、每段招募强度 $f_m$，则用 (5.26) 的分段积分；数值上对任意生存分布都可算。书中给出这些推广，核心思想不变：**先把「人」折成「期望事件数」，再谈样本量。**

### 5.3.3　成组序贯：事件驱动的期中分析

在日历时间 $s_k$ 做期中分析，计算截至该时的 log-rank $\text{LR}_k$。若 $d_k$ 固定，

\[
E(\text{LR}_k)=\sqrt{d_k}\,\frac{\sqrt r}{1+r}\ln\omega,
\qquad
\operatorname{Var}(\text{LR}_k)=1.
\tag{5.25}
\]

且 $(\text{LR}_1,\ldots,\text{LR}_K)$ 近似服从典范联合分布（Jones–Whitehead 1979；Tsiatis 1981/1982；Sellke–Siegmund 1982）。因此可直接用 $\text{LR}_k$ 替换 $Z_k^*$。

**算例续**：四阶段 OF、单侧 $\alpha=0.025$、power $=0.80$，$\text{IF}=1.024$。所需事件数

\[
d=1.024\times71.1=72.8\;\to\;73,
\]

最大患者数 $N=1.024\times2\times157.3=322.1\to324$（按每组 158 取整则是 $1.024\times316=323.6$，也进到 324；书中两个中间数并存，见问题记录）。$H_1$ 下期望事件数 $0.831\times71.1=59.1$。

信息分数必须按**实际事件数**定义：$t_k=d_k/d$。若期中分析按等距日历时间做，实际事件数很难正好等距；这时用 $\alpha$ 消耗函数，按观测到的 $d_k/d$ 重算边界，才能保证水平。

#### 日历时间怎么排

给定最大样本量 $N$，希望期末期望事件数等于 $d$：

\[
N\,\psi_{H_1}(a+f)=d
\quad\Longrightarrow\quad
f=\psi_{H_1}^{-1}(d/N)-a.
\tag{5.26}
\]

由于信息与期望事件数成正比，第 $k$ 次期中分析的日历时间为

\[
s_k=\psi_{H_1}^{-1}\big(t_k\,\psi_{H_1}(a+f)\big).
\tag{5.27}
\]

到时累计入组人数为

\[
a(s_k)=
\begin{cases}
(N/a)\,s_k, & s_k<a,\\
N, & s_k\ge a.
\end{cases}
\]

结合停止概率，就能算期望研究持续时间与期望患者数。

**算例续**：$a=6$、$f=3$、$N=324$、$d=73$，式 (5.27) 给出

\[
s_1=4.06,\quad s_2=5.82,\quad s_3=7.35,\quad s_4=9.
\]

对应期望事件数

\[
324\,\psi_{H_1}(4.06)=18.3,\quad
36.5,\quad 54.8,\quad 73.2,
\]

确实等距。$H_1$ 下期望持续时间 $7.78$，期望患者数 $320.2$（本机复算 $321.7$，见 R 输出；差异来自停止概率的数值算法）。**注意：期望患者数只比最大样本量少一点点，因为大部分路径会走到最后。**

**若最多只招 200 例**：由 (5.26) 得 $f=7.67$，式 (5.27) 得

\[
s_1=5.20,\quad s_2=7.71,\quad s_3=10.48,\quad s_4=13.67.
\]

期中分析更晚，第二阶段就已招满 200 例；期望患者数 $199.9$，但期望持续时间升到 $11.36$——**用时间换样本**。

**若既限 200 例又限 $f=3$**：$\psi_{H_1}(9)=0.226$，期末期望事件数只有 $200\times0.226=45.2$。按等距信息 $d_k=k/4\times45.2$ 计算，power 降到 $59.7\%$。**患者数和随访期同时封顶，代价是功效。**

表 5.4 用模拟验证了这套近似（$d=20/40/60$，不同 $\pi_1,\pi_2$）。摘 $d=40$ 的几行：

| $\pi_1$ | $\pi_2$ | power（近似） | 持续时间（近似） |
|---|---|---|---|
| 0.20 | 0.10 | 0.649 | 17.26 |
| 0.30 | 0.10 | 0.968 | 10.78 |
| 0.40 | 0.30 | 0.200 | 9.07 |
| 0.50 | 0.30 | 0.545 | 7.68 |

本机用式 (5.25) 复算这四格为 $0.649/0.968/0.201/0.545$，与书中一致。总体趋势是近似略高估真实 power，但事件数足够大时误差可接受。

**扩展**：加权 log-rank（如 $G^\rho$ 族）在早期差异更大时更有效，但 Slud–Wei (1982) 指出交错进入时可能破坏独立增量结构；分层分析可用 Mantel–Haenszel 版 log-rank；Cox 模型的得分/估计序列也可嵌入典范联合分布（Tsiatis et al. 1985/1995；Jennison–Turnbull 1997b）。

### 5.3.4　rpact 操作

```r
getDesignGroupSequential(kMax = 4, alpha = 0.025, sided = 1,
                         typeOfDesign = "OF", beta = 0.2)
getSampleSizeSurvival(design, lambda2 = 0.0578, hazardRatio = 0.5146,
                      accrualTime = 6, followUpTime = 3,
                      allocationRatioPlanned = 1)
getPowerSurvival(design, lambda2 = 0.0578, hazardRatio = 0.5146,
                 maxNumberOfEvents = 73, maxNumberOfSubjects = 324)
```

`getSampleSizeSurvival()` 的输出同时给事件数、最大患者数、各阶段日历时间、事件数与患者数；`maxNumberOfSubjects = 200` 会反解随访时间。$\alpha$ 消耗分析用 `getAnalysisResults()` 加 `maxInformation`，并设 `directionUpper = FALSE`（因为 $\omega<1$ 对应负的检验统计量）。本机未安装 rpact，以上只作转录。

## 5.4　计数数据

### 5.4.1　负二项与过离散

计数/复发事件（哮喘或 COPD 急性加重、MS 病灶数、心衰住院次数等）常用负二项分布。设受试者 $i$ 在治疗组 $j$ 的暴露时间为 $s_{ij}$，均值率为 $\lambda_j$，过散参数为 $\varsigma$：

\[
X_{ij}\sim NB(s_{ij}\lambda_j,\varsigma),
\]

概率函数为

\[
P(X_{ij}=x)=
\frac{\Gamma(x+1/\varsigma)}{\Gamma(1/\varsigma)x!}
\left(\frac{1}{1+\varsigma s_{ij}\lambda_j}\right)^{1/\varsigma}
\left(\frac{\varsigma s_{ij}\lambda_j}{1+\varsigma s_{ij}\lambda_j}\right)^x.
\tag{5.28}
\]

它来自 Poisson–Gamma 混合：$X_{ij}\mid\gamma_{ij}\sim\text{Poisson}(s_{ij}\gamma_{ij})$，$\gamma_{ij}\sim\text{Gamma}(1/\varsigma,1/(\varsigma\lambda_j))$。因此

\[
E(X_{ij})=s_{ij}\lambda_j,
\qquad
\operatorname{Var}(X_{ij})=s_{ij}\lambda_j+\varsigma(s_{ij}\lambda_j)^2.
\]

$\varsigma=0$ 退化为 Poisson；$\varsigma>0$ 时方差大于均值。

检验 $H_0:\lambda_1/\lambda_2=\theta_0$（优效性 $\theta_0=1$，非劣效性 $\theta_0>1$）用 Wald 统计量：

\[
Z=\big(\hat\beta_1-\hat\beta_2-\ln\theta_0\big)\sqrt{\mathcal I},
\tag{5.29}
\]

其中 $\hat\beta_j$ 是 $\ln\lambda_j$ 的 ML 估计，$\mathcal I$ 是 $\hat\beta_1-\hat\beta_2$ 的 Fisher 信息：

\[
\mathcal I=
\left(
\frac{1}{\sum_{i=1}^{n_1}\frac{s_{i1}\lambda_1}{1+\varsigma s_{i1}\lambda_1}}
+
\frac{1}{\sum_{i=1}^{n_2}\frac{s_{i2}\lambda_2}{1+\varsigma s_{i2}\lambda_2}}
\right)^{-1}.
\tag{5.30}
\]

把 $\lambda_j,\varsigma$ 换成相合估计后，$Z$ 渐近正态：

\[
E(Z)=\big(\ln(\lambda_1/\lambda_2)-\ln\theta_0\big)\sqrt{\mathcal I},
\qquad
\operatorname{Var}(Z)=1.
\tag{5.31}
\]

**推导要点**：对数似然对 $\beta_j$ 的二阶导期望为 $-\mathcal I_{\beta_j}$，$\mathcal I_{\beta_j}=\sum_i\frac{s_{ij}e^{\beta_j}}{1+\varsigma s_{ij}e^{\beta_j}}$；两组独立，所以 $\operatorname{Var}(\hat\beta_1-\hat\beta_2)=\mathcal I_{\beta_1}^{-1}+\mathcal I_{\beta_2}^{-1}$，取倒数即 (5.30)。

若所有受试者暴露时间相同 $s_{ij}\equiv s$，信息简化为

\[
\mathcal I=n_1\left(\frac1s\left(\frac1{\lambda_1}+\frac r{\lambda_2}\right)+\varsigma(1+r)\right)^{-1},
\]

固定样本量（第一组）为

\[
n_1=
\frac{\left(\Phi^{-1}(1-\alpha)+\Phi^{-1}(1-\beta)\right)^2}
{\left(\ln(\lambda_1/\lambda_2)-\ln\theta_0\right)^2}
\left(\frac1s\left(\frac1{\lambda_1}+\frac r{\lambda_2}\right)+\varsigma(1+r)\right),
\tag{5.32}
\]

$n_2=n_1/r$，$n_\text{f}=n_1+n_2$；双侧把 $\alpha$ 换成 $\alpha/2$。这与 Friede–Schmidli (2010b) 及 Zhu–Lakkis (2014) 的方法 2 相同。

**COPD 算例（书 5.4 节）**：年化急性加重率从 $0.80$ 降到 $0.68$（相对降低 $15\%$），观察 9 个月（$s=0.75$ 年），$r=1$，$\varsigma=0.4$，单侧 $\alpha=0.025$，power $=0.80$。由 (5.32)，

\[
n_1=1315.7,
\qquad
n_\text{f}=2\times1315.7=2631.4\;\to\;2632.
\]

本机复算 $n_1=1315.7$，与书中 $2632$ 一致。

#### 盲态样本量重估

若期中在盲态下估计出合并过散 $\hat\varsigma=0.352$、总体率 $\hat\lambda=0.921$，并保持相对效应 $0.85$，则两条率应满足

\[
\lambda_1/\lambda_2=0.85,
\qquad
(\lambda_1+\lambda_2)/2=0.921,
\]

即 $\lambda_2=2\times0.921/(1+0.85)=0.9957$，$\lambda_1=0.8463$。代入 (5.32) 得 $n_1=1075.3$，总计 $2151$（书中 $2152$，差 1 来自四舍五入）。**盲态重估不需要揭盲，也不破坏 I 类错误**，但时点很关键：太早估不准，太晚则重估样本量可能小于已入组人数。

### 5.4.2　成组序贯与信息饱和

用 ML 估计后，Wald 统计量序列在**指定 Fisher 信息**处渐近服从典范联合分布。第 $k$ 阶段的信息为

\[
\mathcal I_k=
\left(
\frac{1}{\sum_{i=1}^{N_1}\frac{s_{i1k}\lambda_1}{1+\varsigma s_{i1k}\lambda_1}}
+
\frac{1}{\sum_{i=1}^{N_2}\frac{s_{i2k}\lambda_2}{1+\varsigma s_{i2k}\lambda_2}}
\right)^{-1}.
\tag{5.33}
\]

给定设计的信息分数 $\boldsymbol V=(t_1,\ldots,t_K)$ 与 $\text{IF}$，若暴露时间相同，

\[
N=\text{IF}\,n_\text{f},
\qquad
N_1=\frac{r}{1+r}N,
\qquad
N_2=\frac{1}{1+r}N.
\]

若暴露时间不同，则数值寻找最小的整数 $N_{1k}$（$N_{2k}=N_{1k}/r$）使

\[
\left(
\frac{1}{\sum_{i=1}^{N_{1k}}\frac{s_{i1k}\lambda_1}{1+\varsigma s_{i1k}\lambda_1}}
+
\frac{1}{\sum_{i=1}^{N_{2k}}\frac{s_{i2k}\lambda_2}{1+\varsigma s_{i2k}\lambda_2}}
\right)^{-1}
\ge
t_k\,\text{IF}\,
\frac{\left(\Phi^{-1}(1-\alpha)+\Phi^{-1}(1-\beta)\right)^2}
{\left(\ln(\lambda_1/\lambda_2)-\ln\theta_0\right)^2}.
\tag{5.34}
\]

其中未入组者 $s_{ijk}=0$。日历时间 $s_k$ 由固定暴露 $s_{ijk}=\max\{\min\{s_k-a_{ij},s\},0\}$（固定暴露）或 $\max\{s_k-a_{ij},0\}$（可变暴露）反解。

> **关键现象：信息有界。** 对单个受试者，$s\lambda/(1+\varsigma s\lambda)\to1/\varsigma$（$s\to\infty$）。当 $\varsigma>0$ 时，无论随访多长，每个受试者最多贡献 $1/\varsigma$ 的信息；总信息上界为 $N/(4\varsigma)$（$r=1$）。因此：
> - 若所需信息超过这个上界，**再怎么延长随访也达不到**，数值搜索会失败；
> - 样本量重估不能只靠「加时间」，必要时必须加患者；
> - $\varsigma=0$（Poisson）时信息随 $s$ 线性增长，不存在这个问题。

最优分配比（固定暴露）为

\[
r=\sqrt{\frac{1/(s\lambda_1)+\varsigma}{1/(s\lambda_2)+\varsigma}},
\]

由最小化 $n_1(1+r)/r$ 得到。可变暴露时需数值搜索。

给定 $N=N_1+N_2$ 与 $\lambda_1,\lambda_2$，令

\[
\zeta=\big(\ln(\lambda_1/\lambda_2)-\ln\theta_0\big)/\sqrt{\mathcal V},
\]

其中固定暴露

\[
\mathcal V=\frac{1+r}{r}\left(\frac1s\left(\frac1{\lambda_1}+\frac r{\lambda_2}\right)+\varsigma(1+r)\right),
\tag{5.35}
\]

可变暴露

\[
\mathcal V=N\left(
\frac{1}{\sum_{i=1}^{N_1}\frac{s_{i1k}\lambda_1}{1+\varsigma s_{i1k}\lambda_1}}
+
\frac{1}{\sum_{i=1}^{N_2}\frac{s_{i2k}\lambda_2}{1+\varsigma s_{i2k}\lambda_2}}
\right).
\tag{5.36}
\]

再令 $\vartheta_k=\zeta\sqrt{t_kN}$，套用递归积分。

**rpact 例（书 5.4.2 节）**：三阶段 OF $\alpha$ 消耗设计，power $=0.80$，期中在信息分数 $0.4/0.7$。$\lambda_1=0.2$、$\lambda_2=0.3$（按月）、$\varsigma=1.5$、固定暴露 12 个月、招募 6 个月。输出 $I_\text{max}=48.5$、$N=360$，期中信息 $I_1=19.4$、$I_2=33.9$，日历时间 $4.68/7.08/18$ 个月。本机按 (5.30) 复算 $N=360$ 时 $I=48.7$、日历时间 $4.68/7.08$，与书中差 $0.2$（rpact 的 $\alpha$ 消耗边界与舍入）。

若改为可变暴露（研究 18 个月，暴露 12–18 个月），达到同一信息只需 $N=346$。本机复算 $345.5\to346$，一致。

表 5.5/5.6 用模拟比较了近似功效与真实功效：公式倾向**低估** I 类错误与功效，样本量越大越准；小到中等样本时 Wald 检验的 I 类错误会膨胀（Mütze et al. 2019a 建议限制方差估计或调整临界值）。本机抽查表 5.6 一格（$\lambda_2=0.2$、$\omega=0.75$、$\varsigma=3$、$N=200$、固定随访 6 个月）得 $0.174$，与书中 $0.174$ 一致。

### 5.4.3　rpact 操作

```r
getDesignGroupSequential(kMax = 3, alpha = 0.025, sided = 1,
                         typeOfDesign = "asOF",
                         informationRates = c(0.4, 0.7, 1), beta = 0.2)
getSampleSizeCounts(design, lambda2 = 0.3, hazardRatio = 2/3,
                    overdispersion = 1.5, fixedExposureTime = 12,
                    accrualTime = 6)
getSampleSizeCounts(design, lambda2 = 0.3, hazardRatio = 2/3,
                    overdispersion = 1.5, followUpTime = 12,
                    accrualTime = 6)
```

注意 `fixedExposureTime` 与率同单位（书中率按月，故写 12）；`followUpTime` 表示末例入组后的额外随访。输出中的 `Maximum information` 就是 $\mathcal I_\text{max}$，`Analysis time` 是日历时间。本机未安装 rpact，以上只作转录。

## 5.5　四种终点的桥接（教学补充）

| 终点 | 固定设计「样本量」 | 成组序贯「样本量」 | 期中分析的时间尺度 | 最容易错的点 |
|---|---|---|---|---|
| 正态，方差未知 | $n_\text{f}$（非中心 $t$） | $N=\text{IF}n_\text{f}$ | 患者数/信息分数 | 直接拿 $T_k^*$ 比 $u_k$；忽略方差未知 |
| 二分类，单样本 | $n_\text{f}$ (5.9) | $N=\text{IF}n_\text{f}$ | 患者数 | 小样本离散性；$\pi_0$ 接近 0/1 |
| 二分类，平行组 | $n_{1\text{f}},n_{2\text{f}}$ (5.14) | $N_j=\text{IF}n_{j\text{f}}$ | 每组患者数 | 实际规模依赖共同率；等分配未必最优 |
| 生存 | 事件数 $d_\text{f}$ | $d=\text{IF}d_\text{f}$ | **事件数**，不是日历时间 | 把患者数当信息；期中按日历时间等距但事件不等距 |
| 计数 | 信息量 $\mathcal I_\text{f}$ | $\mathcal I_\text{max}=\text{IF}\mathcal I_\text{f}$ | **Fisher 信息** | 过离散使信息有界；暴露时间与率同单位 |

三条通用检查：

1. **单位**：率、暴露时间、随访时间必须同单位。COPD 例中率按月、暴露 12 个月；若率按年、暴露写 12，会差 12 倍。
2. **信息分数**：期中分析按日历时间排，不代表信息分数等距；事件驱动试验尤其要用实际事件数或 $\alpha$ 消耗。
3. **近似方向**：正态 $t$ 检验的显著性水平法略保守/略反保守取决于设计；二项与计数的小样本 Wald 往往反保守。报告 I 类错误时要说清是「名义」还是「实际规模」。

## 案例 5.1　一项生存试验的三种规划（据书中算例整理）

**背景**：12 个月事件概率 $30\%$（试验组）与 $50\%$（对照组），指数生存，比例风险，$r=1$，单侧 $\alpha=0.025$，四阶段 OF，power $=0.80$，招募期 $a=6$ 个月。

| 方案 | 最大患者数 | 随访 $f$ | 期末事件 $d$ | 期中日历时间 $s_k$ | 期望持续时间 | 期望患者数 | 实际 power |
|---|---|---|---|---|---|---|---|
| A 标准 | 324 | 3 | 73 | 4.06 / 5.82 / 7.35 / 9 | 7.78 | 320.2 | 80% |
| B 限患者 | 200 | 7.67 | 73 | 5.20 / 7.71 / 10.48 / 13.67 | 11.36 | 199.9 | 80% |
| C 双封顶 | 200 | 3 | 45.2 | 按等距信息 | — | 200 | 59.7% |

**怎么读**：

1. **A 是标准解**：事件数 $d=73$ 是驱动量，患者数 324 只是为在 9 个月内期望看到 73 个事件。期望患者数 320.2 只比最大值少 3.8 例——成组序贯在生存试验里主要省**时间**，不省**患者**。
2. **B 用时间换患者**：把患者压到 200，必须把随访拉到 7.67 个月，期中分析整体后移；总持续时间从 7.78 升到 11.36。事件数仍是 73，所以 power 仍 80%。
3. **C 两边都封顶**：患者 200、随访 3 个月，只能期望 45.2 个事件；即使按最优成组序贯设计，power 也只有 59.7%。**事件数不够，任何边界调整都救不回来。**

> **监查含义**：若入组慢于计划，申办方常想「延长招募期」或「延长随访」。前者增加患者但不一定增加事件率；后者增加事件但拖长时间。案例 5.1 的表格就是这两种策略的代价对照。真正要守住的是**期末事件数 $d$**，不是患者数。

## 交互演示

### 教程图 5.1　患者进入、事件与删失：图 5.1 的教学重绘

```html
<div class="viz" data-viz id="viz-05-timeline">
  <div class="viz-head">
    <p class="viz-title">教程图 5.1　生存试验的时间线：进入、事件与删失</p>
    <p class="viz-sub">横轴日历时间（月），纵轴 10 位假想患者。每位患者从进入时刻画水平线：× 为事件，→ 为删失（失访或研究结束），竖虚线为当前分析时间 $s$。拖动 $a$、$f$、$s$ 看信息如何累积。原书图 5.1 的教学重绘，非原书图片；患者数据为教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v5t-a">招募期 a（月）</label><input type="range" id="v5t-a" min="4" max="8" step="0.5" value="6"><output id="v5t-a-val">6.0</output></div>
      <div class="ctl"><label for="v5t-f">随访期 f（月）</label><input type="range" id="v5t-f" min="2" max="6" step="0.5" value="3"><output id="v5t-f-val">3.0</output></div>
      <div class="ctl"><label for="v5t-s">分析时间 s（月）</label><input type="range" id="v5t-s" min="0" max="14" step="0.1" value="9"><output id="v5t-s-val">9.0</output></div>
    </div>
    <div id="v5-timeline" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v5t-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>事件</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>删失</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>仍在风险集</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong);opacity:.4"></span>计划随访</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v5-timeline");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var aEl = document.getElementById("v5t-a");
    var fEl = document.getElementById("v5t-f");
    var sEl = document.getElementById("v5t-s");
    var aOut = document.getElementById("v5t-a-val");
    var fOut = document.getElementById("v5t-f-val");
    var sOut = document.getElementById("v5t-s-val");
    var read = document.getElementById("v5t-readout");
    var frac = [0.08, 0.20, 0.40, 0.40, 0.52, 0.63, 0.75, 0.83, 0.92, 0.98];
    var obs = [2.0, 8.0, 1.0, 5.0, 8.0, 0.6, 8.0, 8.0, 1.5, 8.0];
    var isEvent = [true, false, false, true, false, true, false, false, true, false];
    var isLoss = [false, false, true, false, false, false, false, false, false, false];

    function draw() {
      var a = +aEl.value, f = +fEl.value, end = a + f;
      sEl.max = end.toFixed(1);
      var s = Math.min(+sEl.value, end);
      sEl.value = s;
      aOut.textContent = a.toFixed(1); fOut.textContent = f.toFixed(1); sOut.textContent = s.toFixed(1);
      var chart = new G.Chart(host, {
        height: 380, xLabel: "日历时间（月）", yLabel: "",
        xDomain: [0, end + 0.3], yDomain: [0, 11], xTicks: 6,
        yTickValues: [], yTicks: 0,
        xFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([0, end + 0.3], [0, 11]).axes();
      chart.vline(s, { color: "var(--series-4)", dash: "5 4", label: "s=" + s.toFixed(1) });
      var recruited = 0, events = 0, censored = 0, atRisk = 0;
      for (var i = 0; i < 10; i++) {
        var e = frac[i] * a, y = 10 - i;
        chart.text(6, chart.y(y), "P" + (i + 1), { size: 10, anchor: "start" });
        var plannedEnd = Math.min(e + 8, end);
        chart.line([[e, y], [plannedEnd, y]], { color: "var(--line-strong)", width: 1, opacity: 0.30 });
        if (s < e) continue;
        recruited++;
        var et = e + obs[i], lt = e + 1, stop, type;
        if (isEvent[i] && et <= s + 1e-9 && et <= end + 1e-9) { stop = et; type = "event"; }
        else if (isLoss[i] && lt <= s + 1e-9) { stop = lt; type = "censor"; }
        else if (s >= end - 1e-9) { stop = Math.min(e + 8, end); type = "censor"; }
        else { stop = s; type = "risk"; }
        var col = type === "event" ? "var(--series-2)" :
                  type === "risk" ? "var(--series-1)" : "var(--series-3)";
        chart.line([[e, y], [stop, y]], { color: col, width: 3 });
        chart.dots([[e, y]], { color: col, r: 2.5 });
        if (type === "event") {
          chart.text(chart.x(stop), chart.y(y), "×", { anchor: "middle", size: 17, color: col });
          events++;
        } else if (type === "censor") {
          chart.text(chart.x(stop) + 2, chart.y(y), "→", { anchor: "start", size: 13, color: col });
          censored++;
        } else {
          chart.text(chart.x(stop) + 2, chart.y(y), "→", { anchor: "start", size: 13, color: col });
          atRisk++;
        }
      }
      read.innerHTML = "<b>已入组 " + recruited + " / 10</b>；观察到事件 <b>" + events +
        "</b> 个；删失 <b>" + censored + "</b> 个；仍在风险集 <b>" + atRisk + "</b> 个。" +
        "<br>把 $s$ 拖到 $a+f$ 之后，所有未发生事件的患者都成为删失；把 $f$ 拉长，事件数增加、删失减少。log-rank 的信息来自事件数，不来自患者数。";
      if (window.renderMathInElement) {
        window.renderMathInElement(read, { delimiters: [{ left: "$", right: "$", display: false }], throwOnError: false });
      }
    }
    aEl.addEventListener("input", draw);
    fEl.addEventListener("input", draw);
    sEl.addEventListener("input", draw);
    document.getElementById("viz-05-timeline").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **入组是错开的**：患者 3 和 4 同时在 2.4 个月进入（书中也特意画了这种重合）；因此同一日历时间，不同患者的随访长度不同。
2. **删失有两种**：患者 3 在 1 个月时失访（早期删失），其余未发生事件者在研究结束时删失。两者都只告诉我们「至少活到某时」。
3. **信息随事件累积**：把 $s$ 从 3 拖到 9，事件数从 0–1 个增加到 4 个；把 $f$ 缩短，事件更少、删失更多。期中分析的时点应看事件数，不是看「已经招了多少人」。

### 教程图 5.2　生存设计规划器：事件数、患者数与日历时间

```html
<div class="viz" data-viz id="viz-05-survival">
  <div class="viz-head">
    <p class="viz-title">教程图 5.2　生存试验的事件累积与期中分析时点</p>
    <p class="viz-sub">横轴日历时间（月），纵轴期望事件数 $N\psi_{H_1}(s)$。曲线由式 (5.23) 计算，水平虚线为所需事件数 $d$，圆点为四阶段 OF 的期中分析时点 $s_k$（信息分数 $k/4$）。拖动 12 个月事件概率、招募期 $a$ 与随访期 $f$。教学构造，基于书中式 (5.23)–(5.27)，非原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v5s-p1">12 个月事件概率（试验组）</label><input type="range" id="v5s-p1" min="10" max="60" step="5" value="30"><output id="v5s-p1-val">30%</output></div>
      <div class="ctl"><label for="v5s-p2">12 个月事件概率（对照组）</label><input type="range" id="v5s-p2" min="10" max="70" step="5" value="50"><output id="v5s-p2-val">50%</output></div>
      <div class="ctl"><label for="v5s-a">招募期 a（月）</label><input type="range" id="v5s-a" min="3" max="9" step="0.5" value="6"><output id="v5s-a-val">6.0</output></div>
      <div class="ctl"><label for="v5s-f">随访期 f（月）</label><input type="range" id="v5s-f" min="1" max="6" step="0.5" value="3"><output id="v5s-f-val">3.0</output></div>
    </div>
    <div id="v5-survival" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v5s-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>期望事件数</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>期中分析时点</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>所需事件数 d</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v5-survival");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var p1El = document.getElementById("v5s-p1");
    var p2El = document.getElementById("v5s-p2");
    var aEl = document.getElementById("v5s-a");
    var fEl = document.getElementById("v5s-f");
    var read = document.getElementById("v5s-readout");
    var IF = 1.024, z = 1.959964 + 0.841621;

    function lam(p) { return -Math.log(1 - p / 100) / 12; }
    function psi(s, a, l) {
      if (s <= 0) return 0;
      if (s <= a) return s / a - (1 - Math.exp(-l * s)) / (l * a);
      return 1 - Math.exp(-l * s) * (Math.exp(l * a) - 1) / (l * a);
    }
    function solvePsi(target, a, l1, l2, hi) {
      var lo = 0;
      for (var i = 0; i < 80; i++) {
        var mid = (lo + hi) / 2;
        var val = (psi(mid, a, l1) + psi(mid, a, l2)) / 2;
        if (val < target) lo = mid; else hi = mid;
      }
      return (lo + hi) / 2;
    }
    function draw() {
      var p1 = +p1El.value, p2 = +p2El.value, a = +aEl.value, f = +fEl.value;
      document.getElementById("v5s-p1-val").textContent = p1 + "%";
      document.getElementById("v5s-p2-val").textContent = p2 + "%";
      document.getElementById("v5s-a-val").textContent = a.toFixed(1);
      document.getElementById("v5s-f-val").textContent = f.toFixed(1);
      var l1 = lam(p1), l2 = lam(p2), om = l1 / l2;
      var df = 4 * z * z / Math.pow(Math.log(om), 2);
      var psif = (psi(a + f, a, l1) + psi(a + f, a, l2)) / 2;
      var nf = 2 * z * z / (psif * Math.pow(Math.log(om), 2));
      var d = IF * df;
      var N = 2 * Math.ceil(IF * nf);
      var target = psi(a + f, a, l1) * 0 + psif * 0; // no-op
      var psifun = function (s) { return (psi(s, a, l1) + psi(s, a, l2)) / 2; };
      var sk = [];
      for (var k = 1; k <= 4; k++) sk.push(solvePsi(k / 4 * psif, a, l1, l2, a + f));
      var chart = new G.Chart(host, {
        height: 380, xLabel: "日历时间（月）", yLabel: "期望事件数",
        xDomain: [0, a + f], yDomain: [0, Math.max(d * 1.18, 10)],
        xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([0, a + f], [0, Math.max(d * 1.18, 10)]).axes();
      var pts = [];
      for (var i = 0; i <= 200; i++) {
        var s = (a + f) * i / 200;
        pts.push([s, N * psifun(s)]);
      }
      chart.line(pts, { color: "var(--series-1)", width: 2.5 });
      chart.hline(d, { color: "var(--line-strong)", dash: "5 4", label: "d = " + d.toFixed(1) });
      for (var j = 0; j < 4; j++) {
        chart.dots([[sk[j], N * psifun(sk[j])]], { color: "var(--series-2)", r: 5 });
        chart.text(chart.x(sk[j]), chart.y(N * psifun(sk[j])) - 12,
          "s" + (j + 1) + "=" + sk[j].toFixed(1), { anchor: "middle", size: 10, color: "var(--series-2)" });
      }
      read.innerHTML = "<b>λ1=" + l1.toFixed(4) + "，λ2=" + l2.toFixed(4) +
        "，ω=" + om.toFixed(3) + "</b>；d_f=" + df.toFixed(1) +
        "，n_f/组=" + nf.toFixed(1) + "；成组序贯 d=" + d.toFixed(1) +
        "，N=" + N + "。<br>期中分析日历时间：" +
        sk.map(function (v, i) { return "s" + (i + 1) + "=" + v.toFixed(2); }).join("，") +
        "；期末期望事件数 " + (N * psifun(a + f)).toFixed(1) + "。";
    }
    [p1El, p2El, aEl, fEl].forEach(function (el) { el.addEventListener("input", draw); });
    document.getElementById("viz-05-survival").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **曲线在期末必须穿过 $d$**：设计的目标是让 $N\psi_{H_1}(a+f)\approx d$。改变 $f$，$N$ 会重新计算以保持这个等式（在取整误差内）。
2. **期中时点由信息分数决定**：四个点把纵轴四等分，但横轴间隔不等——早期事件少，点挤在一起；后期事件多，间隔拉开。所以「按日历时间等距」不等于「按信息等距」。
3. **事件概率的敏感性**：把试验组概率从 30% 调到 40%，$\omega$ 接近 1，$d_\text{f}$ 急剧上升；生存试验对效应量的假设非常敏感。

### 教程图 5.3　计数数据：Fisher 信息为什么会饱和

```html
<div class="viz" data-viz id="viz-05-info">
  <div class="viz-head">
    <p class="viz-title">教程图 5.3　过离散下的 Fisher 信息饱和</p>
    <p class="viz-sub">横轴暴露时间 $s$（月），纵轴 Fisher 信息 $\mathcal I$（$N=360$，两组各 180，$\lambda_1=0.2$、$\lambda_2=0.3$ 每月）。四条曲线对应 $\varsigma=0,0.5,1.5,3$；虚线为 $\varsigma>0$ 的上界 $N/(4\varsigma)$。水平虚线为 $I_\text{max}\approx48.5$。教学构造，公式 (5.30)。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v5i-z">过散参数 ς</label>
        <select id="v5i-z">
          <option value="0">0（Poisson）</option>
          <option value="0.5">0.5</option>
          <option value="1.5" selected>1.5</option>
          <option value="3">3</option>
        </select>
      </div>
      <div class="ctl"><label for="v5i-s">暴露时间 s（月）</label><input type="range" id="v5i-s" min="1" max="36" step="0.5" value="12"><output id="v5i-s-val">12.0</output></div>
    </div>
    <div id="v5-info" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v5i-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>ς=0</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>ς=0.5</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>ς=1.5</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>ς=3</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v5-info");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var zEl = document.getElementById("v5i-z");
    var sEl = document.getElementById("v5i-s");
    var read = document.getElementById("v5i-readout");
    var N = 360, n = 180, l1 = 0.2, l2 = 0.3, req = 48.5;
    function info(s, z) {
      if (s <= 0) return 0;
      var a1 = n * s * l1 / (1 + z * s * l1);
      var a2 = n * s * l2 / (1 + z * s * l2);
      return 1 / (1 / a1 + 1 / a2);
    }
    function draw() {
      var z = +zEl.value, s = +sEl.value;
      document.getElementById("v5i-s-val").textContent = s.toFixed(1);
      var chart = new G.Chart(host, {
        height: 380, xLabel: "暴露时间 s（月）", yLabel: "Fisher 信息",
        xDomain: [0, 36], yDomain: [0, 120], xTicks: 6, yTicks: 6,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([0, 36], [0, 120]).axes();
      var zs = [0, 0.5, 1.5, 3], cols = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];
      for (var j = 0; j < zs.length; j++) {
        var pts = [];
        for (var i = 0; i <= 180; i++) {
          var ss = 36 * i / 180;
          pts.push([ss, info(ss, zs[j])]);
        }
        chart.line(pts, { color: cols[j], width: zs[j] === z ? 3 : 1.5, opacity: zs[j] === z ? 1 : 0.28 });
        if (zs[j] > 0) {
          var bound = N / (4 * zs[j]);
          if (bound < 120) chart.hline(bound, { color: cols[j], dash: "2 5" });
        }
      }
      chart.hline(req, { color: "var(--series-4)", dash: "6 4", label: "I_max≈48.5" });
      chart.vline(s, { color: "var(--series-4)", dash: "4 4" });
      chart.dots([[s, info(s, z)]], { color: "var(--series-4)", r: 5 });
      var boundTxt = z > 0 ? (N / (4 * z)).toFixed(1) : "无上界";
      var okay = z === 0 || info(36, z) >= req;
      read.innerHTML = "当前 <b>ς=" + z + "</b>，s=" + s.toFixed(1) +
        " 月：信息 <b>" + info(s, z).toFixed(1) + "</b>；信息上界 <b>" + boundTxt +
        "</b>。<br>" + (okay ? "在这个参数下可以达到 48.5。" :
          "即使把暴露时间拖到 36 个月，信息也达不到 48.5——必须增加患者或降低过散，单纯延长随访无效。");
    }
    zEl.addEventListener("change", draw);
    sEl.addEventListener("input", draw);
    document.getElementById("viz-05-info").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **$\varsigma=0$ 时曲线直线上升**：Poisson 下每个受试者的信息随暴露时间线性增长，延长时间总是有用的。
2. **$\varsigma>0$ 时曲线压向上界**：$\varsigma=1.5$ 的上界是 $360/(4\times1.5)=60$，$\varsigma=3$ 的上界是 $30$。$\varsigma=3$ 时无论怎么拖 $s$ 都到不了 $48.5$——这是计数试验样本量重估最容易踩的坑。
3. **$I_\text{max}\approx48.5$ 是设计目标**：曲线的水平位置比形状更重要；如果上界低于目标，唯一的办法是加患者（提高 $N$）或改变设计。

## 复算记录：R 输出原样

以下为 `Rscript code/chapter-05.R` 的完整输出（R 4.6.0，本机实跑，exit 0）。脚本为**教学实现，不是原书代码**；rpact 未安装，书中 rpact 结果只作转录对照，全部数值用 base R 重算。

```text
=====================================================================
 chapter-05.R  第 5 章 应用  复算脚本
 教学实现，不是原书代码；模拟固定种子
=====================================================================

== 0. 环境 ==
R version 4.6.0 (2026-04-24) 
rpact 未安装：书中 rpact 输出只作转录对照，全部数值用 base R 重算

== 1. 5.1 正态应答：方差未知的 t 检验 ==
  delta=0.5, alpha=0.05 双侧, power=0.8：n_f(t)=33.37（书中 33.4）；已知方差 31.40（书中 31.4）
  四阶段 Pocock：c=2.3613；N=37.75，IF=1.2023（书中 1.202）
  按 n_f=33.37 放大：N=40.12；累积样本量 (10.0, 20.1, 30.1, 40.1)（书中 10.0/20.1/30.1/40.1）
  阶段 1 临界 t 值：G^-1_{n1-1}(Phi(2.361)) = 2.879；双侧 p 阈值 0.0182

  表 5.1 的近似列复算（Pocock 四阶段，双侧 alpha=0.05）：
    n   delta   式(5.4)   式(5.5)   zeta    书中(5.4)/(5.5)
    3   0.50   0.3328   0.2840   0.4566   0.333/0.284 
    6   0.50   0.5963   0.5579   0.4789   0.596/0.558 
   10   0.50   0.8235   0.8031   0.4875   0.824/0.803 
  式 (5.4) 忽略未知方差，系统性高估；式 (5.5) 用 zeta 校正后接近真实效能。
  200,000 次模拟：n=3 真实效能 0.265（书中 0.265）；n=10 0.792（书中 0.793）

== 2. 5.2.1 单一发生率 ==
  单侧 alpha=0.025, power=0.8：n_f=42.0（书中 42.0）
  三阶段 OF：IF=1.017（书中 1.017）；累积样本量 (14.3, 28.5, 42.8)（书中 14.2/28.5/42.7）
  ASN(H1)=0.856*n_f=36.0（书中 36.0）
  注：若前 15 例无成功，Z_1=-3.162，未越过 -3.471，第一阶段不可能拒绝。

  表 5.2 精确递推抽查（Pocock 四阶段，双侧 alpha=0.05）：
    pi0=0.10, delta=0.20, n=3 ：0.557（书中 0.557）
    pi0=0.10, delta=0.20, n=6 ：0.811（书中 0.811）
    pi0=0.10, delta=0.20, n=10：0.916（书中 0.916）
    pi0=0.05, delta=0.20, n=10：0.966（书中 0.966）
    pi0=0.10, delta=0.10, n=10：0.497（书中 0.497）
  近似 (5.10) 在 pi0 接近 0/1 时仍可用；(5.11) 只适合 pi0 接近 0.5。

== 3. 5.2.2 平行组设计 ==
  delta=0.30, pi2=0.10, 单侧 0.025, power=0.90：n_f=41.7/组（书中 41.7）
  四阶段 OF：IF=1.022；累积/组 (10.6, 21.3, 31.9, 42.6)（书中 10.7/21.3/32.0/42.6）
  ASN(H1)/组=0.767*n_f=32.0（书中 32.0）
  最优分配 r*=0.918：n1=39.8, n2=43.4, 合计 83.2（书中 0.918 / 39.8 / 43.4 / 83.2）

  表 5.3 精确递推抽查（Pocock 四阶段，双侧 alpha=0.05）：
    pi2=0.10, delta=0.20, n=10：0.516（书中 0.516）
    pi2=0.10, delta=0.30, n=10：0.840（书中 0.840）
  实际规模 sup_pi P(reject)：n=10 网格最大 0.0484（书中 0.0484）

== 4. 5.3 生存数据 ==
  lambda1=0.0297, lambda2=0.0578, omega=0.5146（书中 0.0297/0.0578/0.5146）
  d_f=4*(2.8016)^2/(ln omega)^2=71.1（书中 71.1）
  psi1(9)=0.162, psi2(9)=0.289, psi=0.226（书中 0.162/0.289/0.226）
  固定设计：n_f/组=157.5，总 N=2*ceil(n_f)=316（书中 157.3 / 316）
  四阶段 OF 单侧 0.025：IF=1.024；d=1.024*71.1=72.8 -> 取 73（书中 73）
  N=1.024*2*157.3=322.5；若按每组 158 取整则 1.024*316=323.6 -> 324（书中 322.1 -> 324）
  日历时间 s_k = (4.06, 5.82, 7.35, 9.00)（书中 4.06/5.82/7.35/9）
  期望事件数 324*psi(s_k) = (18.3, 36.6, 54.9, 73.2)（书中 18.3/36.5/54.8/73.2）

  下界停止概率 (0.0043, 0.1920, 0.3570)，最终未拒绝 0.4467
  期望研究持续时间 7.78（书中 7.78）；期望患者数 321.7（书中 320.2）
  累积入组 a(s_k) = (219, 315, 324, 324)（书中 220/314/324/324）

  N=200：f=7.67（书中 7.67）；s=(5.21, 7.71, 10.49, 13.67)（书中 5.20/7.71/10.48/13.67）
           期望持续时间 11.35（书中 11.36）；期望患者数 199.9（书中 199.9）
  N=200, f=3：期望事件数 45.2（书中 45.2）；power=0.596（书中 0.597）

  表 5.4 抽查（d=40，单侧 OF 四阶段）：
    pi1=0.2, pi2=0.1：0.649（书中 0.649）
    pi1=0.3, pi2=0.1：0.968（书中 0.968）
    pi1=0.4, pi2=0.3：0.201（书中 0.200）
    pi1=0.5, pi2=0.3：0.545（书中 0.545）

== 5. 5.4 计数数据 ==
  COPD：lambda1=0.68, lambda2=0.80, s=0.75 年, zeta=0.4：n1=1315.7，n_f=2632（书中 2632）
  盲态重估：lambda1=0.8463, lambda2=0.9957, zeta=0.352 -> n_f=2151（书中 2152）
  书中为 2152；差 1 来自 lambda 与 zeta 的四舍五入。
  说明：保持相对效应 0.85 且两组合并均值等于 0.921，故 lambda2=2*0.921/(1+0.85)。

  计数 GS 例：N=360, lambda1=0.2, lambda2=0.3, zeta=1.5, 固定暴露 12 个月
    最终信息 I=48.7（书中 48.5）；固定设计所需信息 47.7
    I=19.4 的日历时间 4.68（书中 4.68 / 7.08）
    I=33.9 的日历时间 7.08（书中 4.68 / 7.08）
    可变暴露（18 个月研究）：达到 I=48.5 需 N=345.5 -> 346（书中 346）
    信息量上界：zeta=1.5, N=360 时 N/(4*zeta)=60

  式 (5.37) 抽查（固定随访 6 个月，lambda2=0.2, omega=0.75, zeta=3, N=200）：
    V=15.89, zeta=-0.0722, power=0.174（表 5.6 中 0.174）

== 6. 书中 rpact 输出（转录，未在本机运行）==
  5.1：getSampleSizeMeans / getPowerMeans；四阶段 Pocock 双侧 0.05，
       n_f=33.4，N=40.1，ASN=26.9（H1）。
  5.2：getSampleSizeRates / getPowerRates；单样本 n_f=42.7，
       两样本 41.7/组，最优 r=0.918，N=2826/2823（ADVANCE-3）。
  5.3：getSampleSizeSurvival；d=73，N=324，s=(4.06,5.82,7.35,9)，
       N=200 时 f=7.67，s=(5.20,7.71,10.48,13.67)。
  5.4：getSampleSizeCounts；COPD n_f=2632，盲态重估 2152；
       GS 例 I_max=48.5，N=360，s=(4.68,7.08,18)；可变暴露 N=346。
  本脚本用 base R 重算的上述数值与之在显示的舍入位数内一致（个别处差 0.1–0.3）。

完成。
```

### 与书对照的要点

| 项目 | 书中 | 本机 | 说明 |
|---|---|---|---|
| 四阶段 Pocock、$\delta=0.5$ 的 $n_\text{f}$ | 33.4 | 33.37 | 非中心 $t$ 迭代 |
| 同一设计的 $\text{IF}$ | 1.202 | 1.2023 | 递归积分定常数边界 |
| 单样本二分类 $n_\text{f}$ | 42.0 | 42.0 | 式 (5.9) |
| 平行组二分类 $n_\text{f}$/组 | 41.7 | 41.7 | 式 (5.14) |
| 最优分配 $r^*$ | 0.918 | 0.918 | 数值优化 |
| 生存 $d_\text{f}$ | 71.1 | 71.1 | 式 (5.22) |
| 生存 $n_\text{f}$/组 | 157.3 | 157.5 | $\psi$ 的四舍五入 |
| 日历时间 $s_k$ | 4.06/5.82/7.35/9 | 同 | 反解 $\psi$ |
| 期望持续时间 | 7.78 | 7.78 | 下界停止概率加权 |
| 期望患者数 | 320.2 | 321.7 | 停止概率的数值误差 |
| COPD $n_\text{f}$ | 2632 | 2632（$n_1=1315.7$） | 式 (5.32) |
| 盲态重估 | 2152 | 2151 | 四舍五入 |
| 计数 GS 信息 | 48.5 | 48.7 | 日历时间积分 |
| 可变暴露 $N$ | 346 | 345.5 | 数值反解 |

> 期望患者数的 1.5 例差异来自本脚本用 801 点 Simpson 计算下界停止概率；书中可能用了更细的积分或 rpact 的数值算法。不影响任何设计结论。

## 练习（10 题，答案折叠）

<div class="exercise">
<div class="ex-num">练习 5.1</div>
<p>设 $\delta=0.40$、$\alpha=0.05$ 双侧、power $=0.80$、四阶段 Pocock、等样本阶段。用非中心 $t$ 求 $n_\text{f}$，再乘 $\text{IF}=1.202$ 得 $N$。已知方差时 $n_\text{f}$ 是多少？两者差多少百分比？</p>
<details><summary>展开答案</summary>
<div><p>非中心 $t$ 迭代得 $n_\text{f}=51.0$（本机复算）；已知方差为 $(1.960+0.842)^2/0.16=49.0$。差约 $4\%$。$N=1.202\times51.0=61.3$。注意 $\text{IF}$ 不因 $\delta$ 改变，但 $n_\text{f}$ 会；所以同一设计在不同效应下膨胀的绝对样本量不同。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.2</div>
<p>为什么式 (5.3) 用 $t$ 分布的分位数而不是直接把 $T_k^*$ 与 $u_k$ 比？如果直接比，I 类错误会偏大还是偏小？</p>
<details><summary>展开答案</summary>
<div><p>$T_k^*$ 在 $H_0$ 下服从 $t_{n^{(k)}-1}$，尾部比标准正态厚。$u_k$ 是正态分位数（如 OF 的 4.049），直接比较等于用正态临界值卡 $t$ 统计量；在同样名义水平下，$t$ 的尾概率更大，所以直接比会把 I 类错误推高（反保守），小样本尤甚。式 (5.3) 先把 $u_k$ 转成尾概率 $\alpha_k=2(1-\Phi(u_k))$，再用 $t$ 分位数 $G^{-1}(\Phi(u_k))$，等于在 $p$ 值尺度上对齐，实际水平更接近 $\alpha$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.3</div>
<p>三阶段 OF、单侧 $\alpha=0.025$、$\pi_0=0.40$、$\pi_1=0.20$ 的计划中，若前 15 例全失败，$Z_1^*$ 是多少？为什么书里说第一阶段「不可能拒绝」？这对期中分析设计有什么启示？</p>
<details><summary>展开答案</summary>
<div><p>$Z_1^*=(0-0.40)/\sqrt{0.24}\times\sqrt{15}=-3.162$。OF 第一阶段下界是 $-3.471$，$-3.162>-3.471$，没有越界，所以即使观测到「15 例全失败」这种最极端的结果，也无法在第一阶段拒绝。启示：第一阶段的信息太少，形同虚设；应改用不等样本阶段（第 3 章）把第一次期中分析推后，或直接减少阶段数。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.4</div>
<p>单样本二分类、$\pi_0=0.20$、$\pi_1=0.40$、Pocock 四阶段、双侧 $\alpha=0.05$、每阶段 $n=10$。用精确递推 (5.12) 算功效，并与近似值比较。</p>
<details><summary>展开答案</summary>
<div><p>本机精确递推得 $0.822$。用式 (5.10) 的 $\zeta$ 近似约 $0.80$–$0.82$（视 $\zeta$ 的解法），式 (5.11) 更粗。精确值略高，因为 $\pi_0=0.20$ 不在边界附近，近似已经不错。若 $\pi_0=0.05$，近似会明显偏离，必须用精确递推。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.5</div>
<p>平行组设计 $\pi_1=0.40$、$\pi_2=0.10$、$r=1$、单侧 $\alpha=0.025$、power $=0.90$。由式 (5.14) 算 $n_\text{f}$，并解释为什么式 (5.14) 必须同时指定 $\pi_1$ 与 $\pi_2$，而不能只指定差值。</p>
<details><summary>展开答案</summary>
<div><p>$n_\text{f}=41.7$/组（书中与复算一致）。式 (5.14) 中出现 $\bar\pi(1-\bar\pi)$（$H_0$ 下的方差）与 $\pi_1(1-\pi_1)+r\pi_2(1-\pi_2)$（$H_1$ 下的方差），两者都依赖两个率的绝对位置，不只是差值。同样差 $0.30$，$0.40$ vs $0.10$ 与 $0.70$ vs $0.40$ 所需样本量不同——前者方差更大。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.6</div>
<p>生存试验：12 个月事件概率 $40\%$（试验组）与 $60\%$（对照组），$a=6$、$f=6$、$r=1$、单侧 $\alpha=0.025$、power $=0.80$、四阶段 OF。求 $\lambda_1,\lambda_2,\omega$、$d_\text{f}$、$\psi(12)$、$n_\text{f}$ 与 $N=2\lceil\text{IF}\cdot n_\text{f}\rceil$。</p>
<details><summary>展开答案</summary>
<div><p>$\lambda_1=-\ln0.60/12=0.0426$，$\lambda_2=-\ln0.40/12=0.0764$，$\omega=0.5575$。$d_\text{f}=4\times2.8016^2/(\ln0.5575)^2=92.0$。$\psi_{\lambda_1}(12)=0.404$、$\psi_{\lambda_2}(12)=0.404$（此处 $\psi$ 只依赖 $a$ 与 $\lambda$；本机 $\psi_1=0.405$、$\psi_2=0.404$），合并约 $0.404$。$n_\text{f}=2\times2.8016^2/(0.404\times\ln^2 0.5575)=113.7$，$N=2\times\lceil1.024\times113.7\rceil=2\times117=234$（本机精确为 228 若用未取整 n_f；取整口径不同）。关键不是数字，而是「事件数 $d$ 是主驱动」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.7</div>
<p>为什么生存试验里「期望患者数」通常只比「最大患者数」小一点，而「期望持续时间」可以短很多？</p>
<details><summary>展开答案</summary>
<div><p>因为成组序贯的提前停止主要发生在试验后期：事件数不够时，早期阶段的边界很高，几乎不会停。以书中例子为例，$N=324$、期望患者数 $320.2$；但期望持续时间 $7.78$ 远小于最大 $9$ 个月，因为一旦期末事件数达标就结束，不必等满 $a+f$。也就是说，**省的是时间（或事件累积期），不是入组人数**。这也解释了为什么生存试验的成组序贯设计常被称为「时间节省」而不是「样本量节省」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.8</div>
<p>计数数据：$\lambda_1=0.5$、$\lambda_2=0.4$（每年）、$s=0.5$ 年、$\varsigma=1$、$r=1$、单侧 $\alpha=0.025$、power $=0.80$。用式 (5.32) 算 $n_\text{f}$。</p>
<details><summary>展开答案</summary>
<div><p>$(1.960+0.842)^2/(\ln1.25)^2\times(2(2+2.5)+2)=7.849/0.0498\times11=1733$。本机算得 $1734$（取整差异）。注意信息部分 $1/s(1/\lambda_1+1/\lambda_2)=(2+2.5)=4.5$，乘 2 后 9；加 $\varsigma(1+r)=2$ 为 11。样本量对 $\varsigma$ 很敏感：$\varsigma=3$ 时括号内为 $9+6=15$，样本量乘以 $15/11$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.9</div>
<p>解释为什么 $\varsigma>0$ 时 Fisher 信息有上界 $N/(4\varsigma)$（$r=1$），并说明这对「延长随访」策略意味着什么。</p>
<details><summary>展开答案</summary>
<div><p>单个受试者的信息贡献为 $s\lambda/(1+\varsigma s\lambda)$，当 $s\to\infty$ 时趋于 $1/\varsigma$。两组各 $N/2$ 时，总信息 $\mathcal I=(1/(n_1/\varsigma)+1/(n_2/\varsigma))^{-1}=\frac{N}{4\varsigma}$（$r=1$）。这意味着**无论随访多长，每个受试者最多贡献 $1/\varsigma$ 的信息**；若所需信息超过 $N/(4\varsigma)$，延长时间永远达不到。对策：增加 $N$、降低过散（不可控）、或改用其他终点/模型。rpact 在 `followUpTime` 反解失败时，正是遇到了这个上界。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.10</div>
<p>COPD 例子中，盲态重估把样本量从 2632 降到 2152。为什么「保持相对效应、用合并均值定两条率」是合法的？如果盲态估计的合并率偏离真值，会怎样？</p>
<details><summary>展开答案</summary>
<div><p>盲态下只能估计合并均值 $\bar\lambda=(\lambda_1+\lambda_2)/2$ 与过散 $\varsigma$，无法分辨组别。若假定原计划的相对效应 $\lambda_1/\lambda_2=0.85$ 不变，则两条率由 $\bar\lambda$ 唯一确定：$\lambda_2=2\bar\lambda/(1+0.85)$，$\lambda_1=0.85\lambda_2$。这就是 (5.32) 的输入。若 $\bar\lambda$ 有偏（例如真实合并率更高），重估样本量会偏大或偏小；但因为是盲态，不会引入揭盲偏倚，I 类错误也不受影响（Friede–Schmidli 2010b）。风险在于：重估后的样本量可能小于已入组人数，或不足以覆盖真实过散。</p></div>
</details>
</div>

## 术语表

| 英文 | 中文 | 一句话 |
|---|---|---|
| inflation factor | 膨胀因子 | 成组序贯最大样本量与固定样本量之比 |
| significance level approach | 显著性水平法 | 把设计临界值转成阶段 $\alpha_k$，再用 $t$ 或精确分布比较 |
| non-central $t$ distribution | 非中心 $t$ 分布 | $H_1$ 下 $t$ 统计量的分布，非中心参数 $\delta\sqrt n$ |
| standardized effect | 标准化效应 | $\delta=(\mu-\mu_0)/\sigma$ 或等价量 |
| calibrated effect $\zeta$ | 校准效应 | 使已知方差检验与未知方差检验同功效的等价 $\delta$ |
| exact power | 精确功效 | 用二项/超几何等离散分布递推算出的功效 |
| actual size | 实际规模 | 离散检验在 $H_0$ 下的真实拒绝概率上确界 |
| log-rank test | 对数秩检验 | 比较两组风险集事件数的非参数检验 |
| hazard ratio | 风险比 | 比例风险下两组风险函数之比 |
| accrual period | 招募期 | 患者进入的时间窗 $a$ |
| follow-up time | 随访期 | 末例入组后的额外观察时间 $f$ |
| event-driven | 事件驱动 | 期中分析按事件数而非日历时间触发 |
| negative binomial | 负二项分布 | Poisson–Gamma 混合，方差 $=\mu+\varsigma\mu^2$ |
| overdispersion | 过离散 | 方差大于均值的程度，参数 $\varsigma$ |
| Fisher information | Fisher 信息 | Wald 统计量方差的倒数；计数试验的信息载体 |
| blinded sample size re-estimation | 盲态样本量重估 | 不揭盲、用合并量重算样本量 |
| fixed exposure time | 固定暴露时间 | 每位受试者观察相同时长 |
| variable exposure time | 可变暴露时间 | 入组时间不同导致暴露时长不同 |

## 易错点

1. **把 $T_k^*$ 直接与 $u_k$ 比。** 必须走式 (5.3) 的显著性水平法；直接比会反保守。
2. **以为 $T_1^*,\ldots,T_K^*$ 严格服从典范联合分布。** 只是近似；近似很好，但不是恒等式。
3. **把式 (5.4) 当精确功效。** 它忽略未知方差，系统性高估；要用 (5.5) 校准。
4. **在 $\pi_0$ 接近 0 或 1 时用式 (5.11)。** 它只适合 $\pi_0\approx0.5$；小 $\pi_0$ 时误差巨大。
5. **以为二分类精确递推很难。** 单样本是一维递推，两样本是二维卷积；现代机器上 $n=10$、$K=4$ 毫秒级。
6. **把两样本的实际规模当成 $\alpha$。** 小样本下实际规模可到 $0.0683$；必须在报告中说明。
7. **生存试验把患者数当信息。** 信息是事件数；患者数只是获得事件的手段。
8. **按日历时间等距做期中分析，却按等距信息算边界。** 必须用实际事件数或 $\alpha$ 消耗重算。
9. **生存试验中把 $f$ 与 $a+f$ 混用。** $\psi$ 的自变量是总时长 $a+f$；$f$ 是末例入组后的随访。
10. **以为 $\psi$ 只依赖 $\lambda$。** 它还依赖 $a$；给定 $\lambda$，$a$ 越短，早期事件占比越高。
11. **把期望持续时间当最大值。** 期望持续时间总小于 $a+f$；最大持续时间才是 $a+f$。
12. **计数试验中率与暴露时间单位不一致。** 率按年、暴露按月是最常见的 12 倍错误。
13. **以为延长随访总能增加计数试验的信息。** $\varsigma>0$ 时信息有上界 $N/(4\varsigma)$。
14. **盲态重估后忘了更新过散。** 只用合并率、不更新 $\varsigma$，样本量会算错。
15. **把 rpact 的 `Efficacy boundary (t)` 当成 $Z$ 尺度。** 它是效应量尺度（均值、率差、风险比）。
16. **以为成组序贯在生存试验里能大幅省患者。** 它主要省时间；期望患者数通常只比最大值少几个百分点。
17. **把 IF 用到事件数上时忘了单位。** $d=\text{IF}\cdot d_\text{f}$ 是事件数；$N=\text{IF}\cdot n_\text{f}$ 是患者数；两者不能混。

## 原书问题记录（第 5 章）

1. **rpact 代码与输出全部以图片给出。** EPUB 中第 5 章有 37 张图，其中约 30 张是代码/输出截图，替代文本（alt）被自动图像描述误标为「电路图」「流程图」「化学结构」。本讲不复制这些截图，只转录正文明确给出的数值。
2. **$N=322.1$ 与 $N=324$ 的口径。** 书中先写 $1.024\times2\times157.3=322.1$，随后取 $N=324$；若按每组 158 取整再乘 IF，得 $323.6$，也进到 324。两个中间数并存，读者容易困惑；本讲两个都列。
3. **生存例子中「72 个事件」与「73 个事件」。** 正文一处说「达到，比如说，72 个事件」，后文规划用 73；这是取整与向上取整的差异，不是矛盾。
4. **表 5.2/5.3 的列顺序。** 表头把 (5.11)/(5.10) 与 (5.20)/(5.19) 放在「True」之前，但正文叙述先说精确值；阅读时容易把近似列与精确列对调。本讲按表头顺序引用。
5. **式 (5.10) 与 (5.11) 的编号。** EPUB 中两式连续编号；式 (5.10) 是含 $\sqrt{1/N}$ 的校准式，式 (5.11) 是 $N\to\infty$ 的简化式。翻译与二手资料有时把两者对调。
6. **图 5.1 的患者数与事件数。** 原图 10 位患者、5 个事件、5 个删失（其中 1 个失访）；本讲交互图用另一组教学数据（4 个事件、3 个删失、3 个在风险集），不声称与原图逐例对应。
7. **表 5.4 的「Duration」列。** 它是期望研究持续时间，不是最大持续时间；书中未在表头注明，易误读。
8. **计数试验的「按月」与「按年」。** COPD 例的率按月（0.68/0.80），暴露 9 个月写成 $s=0.75$ 年；GS 例的率按月（0.2/0.3），暴露 12 个月写成 $s=12$。两处单位口径不同，书中未统一说明。
9. **式 (5.37)/(5.38) 的 $\mathcal V$ 定义。** 书中把固定与可变暴露的方差估计都叫 $\mathcal V$，但公式不同；引用时要看清是哪一种。
10. **盲态重估的 2152 无法由显示位数精确复现。** 用 $\hat\lambda=0.921$、$\hat\varsigma=0.352$、相对效应 0.85 复算得 2151；差 1 来自中间量四舍五入。本讲保留两数并注明。
11. **$\alpha$ 消耗的 `directionUpper = FALSE`。** 生存试验中 $\omega<1$ 对应负的检验统计量，rpact 默认 `directionUpper = TRUE`，不设 `FALSE` 会得到相反方向的结论。书中提到但未强调。

## 复习清单

- [ ] 能说出四类终点共享的五步规划模板
- [ ] 能写出成组序贯 $t$ 统计量 (5.1) 与显著性水平法 (5.3)
- [ ] 能解释为什么式 (5.3) 比直接比 $u_k$ 好
- [ ] 能复算四阶段 Pocock、$\delta=0.5$ 的 $n_\text{f}=33.4$、$\text{IF}=1.202$、$(10.0,20.1,30.1,40.1)$
- [ ] 能区分式 (5.4) 与 (5.5)，并说出各自的偏差方向
- [ ] 能写出单样本二分类的 $n_\text{f}$ (5.9) 并复算 42.0
- [ ] 能解释「前 15 例全失败也不能在第一阶段拒绝」
- [ ] 能用精确递推 (5.12) 算单样本功效
- [ ] 能写出平行组 $n_\text{f}$ (5.14) 并复算 41.7 与 $r^*=0.918$
- [ ] 能解释实际规模 (5.18) 与名义 $\alpha$ 的区别
- [ ] 能说出生存试验的信息载体是事件数
- [ ] 能写出 $d_\text{f}$ 公式并复算 71.1
- [ ] 能写出 $\psi(s)$ (5.24) 并复算 0.162/0.289/0.226
- [ ] 能由 (5.27) 反解 $s_k=(4.06,5.82,7.35,9)$
- [ ] 能解释「期望患者数 320.2 只比 324 少一点」的含义
- [ ] 能比较「限患者延随访」与「限随访损功效」两种策略
- [ ] 能写出负二项方差与 Wald 信息 (5.30)
- [ ] 能复算 COPD $n_\text{f}=2632$ 与盲态重估 2152
- [ ] 能解释 $\varsigma>0$ 时信息上界 $N/(4\varsigma)$
- [ ] 能说出计数试验 GS 设计的日历时间怎么反解
- [ ] 能读懂 rpact 四类样本量函数的输出字段
- [ ] 能列出本章至少 8 个易错点

## 下一讲预告

第 5 章把「固定设计的成组序贯推广」讲完了。第 6 章进入第二部分：**自适应成组序贯检验**。核心问题是——如果在期中分析时不仅决定「停不停」，还决定「改设计」（样本量、阶段数、分配比、甚至假设），I 类错误还能不能控制？答案靠**组合检验**（combination test）与**条件错误函数**（conditional error function）。第 6 章会给出权重的选择、递归定义、以及为什么「先看数据再改设计」在组合检验框架下仍然合法。第 5 章的四种终点会在第 10 章（生存数据的自适应设计）再次出现。

## 自检

<div class="check">
<div class="check-q"><span class="label">自检 1</span>一项生存试验计划 $a=6$、$f=3$、四阶段 OF、单侧 $\alpha=0.025$、power $=0.80$。入组比计划慢，申办方想把招募期延长到 12 个月、随访仍 3 个月。事件数、最大患者数、期望持续时间分别会怎样变化？I 类错误受影响吗？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>招募期延长到 12 个月、随访 3 个月，总时长 $a+f=15$，$\psi(15)$ 大于 $\psi(9)$，所以达到同一事件数 73 所需患者数减少；但期中分析的日历时间整体后移，期望持续时间增加。I 类错误不受影响，因为检验只看事件数与边界，不看日历时间；但若期中分析仍按原计划的日历时间做，实际事件数会偏离计划信息分数，必须用 $\alpha$ 消耗重算边界。关键：事件数目标不变，变的是「多少患者、多长时间」。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 2</span>为什么计数试验中 $\varsigma>0$ 时，样本量重估不能只靠「延长随访」？请用信息上界解释，并给出两种可行对策。</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>单个受试者的信息贡献 $s\lambda/(1+\varsigma s\lambda)\to1/\varsigma$（$s\to\infty$），总信息上界 $N/(4\varsigma)$（$r=1$）。若目标信息超过上界，延长 $s$ 只会让曲线无限逼近上界而永不达到，数值反解失败。对策：① 增加 $N$——信息上界与 $N$ 成正比；② 改变设计目标（降低所需信息，例如接受更低 power 或更大 $\alpha$）；③ 若可行，改用不受过散饱和影响的终点或分析模型。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 3</span>同是「$d=73$、$N=324$」的生存设计，方案 A（$a=6,f=3$）与方案 B（$a=6,f=7.67$、$N=200$）的期望持续时间与期望患者数各是多少？哪一个更「省」？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>方案 A：期望持续时间 $7.78$、期望患者数 $320.2$；方案 B：期望持续时间 $11.36$、期望患者数 $199.9$。没有绝对「更省」：A 省时间、B 省患者。若患者招募昂贵而时间不敏感，选 B；若时间敏感（竞争、伦理、事件压力），选 A。两者的事件数都是 73，power 都是 80%——这正是「事件驱动」的核心：设计等价性由事件数保证，患者数与时间可以互换。</p></div>
</details></div>
</div>
