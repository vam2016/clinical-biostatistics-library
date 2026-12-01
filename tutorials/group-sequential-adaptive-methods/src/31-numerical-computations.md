# 第 31 章　成组序贯检验与自适应检验的数值计算

> **原书**：Christopher Jennison & Bruce W. Turnbull, *Group Sequential and Adaptive Methods for Clinical Trials*, 2nd ed., Chapman & Hall/CRC, 2026，第 31 章，印刷页 **563–577**（PDF 物理页 588–602）。
> **译本**：`books/Group Sequential and Adaptive Methods for Clinical Trials/中文译本/chapter42.html`。译本文字到印刷页 575 为止，页首把 PDF 物理页 588–599 标成「原书第 588–599 页」（应为印刷页 563–574）；§31.6.2–§31.6.3（印刷页 576–577）缺失，且大量公式只剩「以及」「其中」等占位。本讲以英文 PDF 印刷页 563–577 逐段核对，公式按原书重建。详见问题记录 150–151。
> **数据说明**：本章原书没有数据表，只有算法与公式。表 31.1–31.7 与图 31.1–31.6 的数值均由 `code/chapter-31.R` 在 R 4.6.0 下实际运行（2026-11-05，约 0.55 秒）生成；Pocock 与 OBF 的经典边界值引自第 2 章，并用本讲算法复算。所有数值都是**教学复算**，不是原书数据。

## 学习目标

读完这一讲，你应该能够：

1. 说明为什么连续型反应的成组序贯计算从「多重求和」变成「多重积分」，以及为什么精确计算在最优设计中不可替代。
2. 写出典范联合分布 (31.1)、条件密度 (31.4) 与尾概率 (31.2)–(31.3)，并解释 $f_k$ 为什么只依赖 $z_{k-1}$。
3. 从 $g_k$ 的递推推出 $h_k$ 的递推 (31.7)–(31.9)，说明它把 $K$ 重积分的计算量压到关于 $K$ 线性。
4. 构造原书的非等距 Simpson 网格 (31.10)：三分之二点落在均值三个标准差内，三分之一放在尾部。
5. 解释 $r=16$（约 189 个点）为什么能给出 $10^{-6}$ 量级的精度，以及什么时候必须增大 $r$。
6. 用 $\psi_k,\xi_k$ 计算给定检验的 Ⅰ 类错误 (31.11)、功效 (31.12) 与终止时期望信息量。
7. 用一维搜索求 Wang–Tsiatis 常数 $C_{WT}(K,\alpha,\Delta)$，并复算 Pocock 与 OBF 的特例。
8. 说明单侧幂函数族为什么需要二维搜索，而双侧 WT 族可以拆成两个一维问题。
9. 顺序构造错误消耗边界 (31.14)，并用 $d e/dc=-f_k$ 加速 Newton 搜索。
10. 区分 binding 与 non-binding 无效边界的实施：前者联立求 $a_k,b_k$，后者先算 $b_k$ 再算 $a_k$。
11. 用二分法在 $\mathcal I_{\max}$ 上设计单侧消耗检验，并解释 $a_K<b_K$ 与 $a_K>b_K$ 两种失败模式。
12. 计算停止后的阶段式 P 值与置信区间，并用 (31.15) 求 MLE 的偏倚与偏差校正估计。
13. 用似然比恒等式 (31.13) 在同一组格点上重加权，解释为什么它几乎不增加成本。
14. 描述最优成组序贯设计的动态规划递推，以及 $\beta^{(k)}$、$\gamma^{(k)}$ 与边界方程的关系。
15. 把算法推广到 $t$ 统计量、二元终点与 MAMS，并判断数值积分与 Monte Carlo 的取舍。

## 先修检查

这一讲默认你已经掌握：

- **第 3 讲**：典范联合分布 (3.1)、独立增量、信息量 $\mathcal I_k$、得分统计量 $S_k=Z_k\sqrt{\mathcal I_k}$。
- **第 5 讲**：单侧成组序贯检验、幂函数族边界、$\tilde C_1,\tilde C_2,\tilde R$ 的定义；本章只讨论如何**数值地**求这些常数。
- **第 8 讲**：错误消耗函数 $f(t),g(t)$、累计 Ⅰ/Ⅱ 类错误、binding 与 non-binding 无效边界。
- **第 9 讲**：停止后的 MLE 偏倚、阶段式排序、P 值与置信区间 (9.14)。
- **第 12 讲**：贝叶斯序贯决策、动态规划、最优边界。
- **第 15 讲**：未知方差下的 $t$ 统计量与 Markov 结构；§31.6.2 直接引用其条件分布。
- **第 21 讲**：MAMS 的交集假设与 Dunnett 边界；§31.6.3 只讨论计算量。

若对「条件密度」「Markov 性」「数值积分」三者之一没有把握，先回第 3 讲 §3.3 与第 15 讲 §15.1；本章的递推全部建立在它们上面。

---

<script src="assets/ch31-data.js"></script>

## 31.1 引言

序贯检验的数值计算比序贯检验本身还要早。Dodge & Romig (1929) 的两阶段验收抽样、哥伦比亚大学研究组（Freeman et al., 1948）的多阶段方案、以及后来的军用标准 MIL-STD-105E，都是先有可计算的操作特性，才有可执行的抽样方案。二元数据的计算是有限和：第 16 章用精确递推逐项累加。连续型响应则不同：每个阶段的观测是连续的，求和变成积分，多重求和变成多重积分。Armitage & Schneiderman (1958)、Schneiderman (1961)、Dunnett (1961)、Roseberry & Gehan (1964) 先算了两阶段与三阶段的正态设计；Armitage, McPherson & Rowe (1969) 把重复显著性检验算到 200 次分析，这在当时是相当重的计算。

成组序贯设计在 1970 年代进入临床试验：Schultz et al. (1973) 用于二分类的药物筛选，McPherson (1974) 与 Pocock (1977) 用于连续型终点。Pocock 的计算与 Armitage (1975) 的连续监查重复显著性检验本质相同，只是把「每次分析」从一个人为的时点变成一组患者。此后，错误消耗边界、终止后的 P 值与置信区间、以及各种最优设计，都把「算得准」变成设计的一部分：边界搜索、样本量搜索、动态规划，外层都是优化，内层都是概率计算；内层差 $10^{-4}$，外层的最优解就可能偏。

> **作者观点**：原书把本章放在最后，不是因为它不重要，而是因为它是一个「工具箱」：前面各章的公式，最终都要落成有限个格点上的加权和。作者在 §31.1 明确说，对于第 26–28 章那种更复杂的自适应设计，通行做法是用闭合检验与组合检验**保守地**控制 Ⅰ 类错误，再用模拟评估功效；精确数值积分主要服务于成组序贯与错误消耗这条主线。

本章的设定是：观测服从方差已知的正态分布，$Z_1,\ldots,Z_K$ 在给定信息序列 $\mathcal I_1,\ldots,\mathcal I_K$ 下服从典范联合分布 (3.1)。这个设定不是限制，而是**基准**：§31.6 会说明，只要统计量序列对某个参数构成 Markov 过程、且条件分布可处理，同一套积分递推就能搬过去；$t$ 检验、二元终点、MAMS 都是这样做的。

> **教学补充：记号陷阱。** Jennison (1994) 用样本和（也就是得分统计量 $Z_k\sqrt{\mathcal I_k}$）的密度来写递推；本章用的是 $Z_k$ 的密度与条件密度。两套记号里的 $f_k,g_k,h_k$ 含义不同。原书自己在 §31.1 提醒「若同时研读这两种做法，需要细心区分」。本讲一律用 $Z$ 尺度：$f_k(z_{k-1},z_k;\theta)$ 是**条件密度**，$g_k(z_k;\theta)$ 是**次密度**，$h_k(i_k;\theta)$ 是**加权后的离散质量**。读 Jennison (1994) 时不要把三者直接对应。

---

## 31.2 基本计算

### 31.2.1 典范分布、条件密度与尾概率

设最多 $K$ 次分析，信息量为 $\mathcal I_1<\cdots<\mathcal I_K$，增量 $\Delta_k=\mathcal I_k-\mathcal I_{k-1}$（$k\ge2$）。典范联合分布 (3.1) 等价于

$$
Z_1\sim N(\theta\sqrt{\mathcal I_1},1),
\qquad
Z_k\sqrt{\mathcal I_k}-Z_{k-1}\sqrt{\mathcal I_{k-1}}\sim N(\theta\Delta_k,\Delta_k)
\tag{31.1}
$$

且后者与 $Z_1,\ldots,Z_{k-1}$ 独立。把 (31.1) 除以 $\sqrt{\Delta_k}$ 并整理，就得到条件密度

$$
f_k(z_{k-1},z_k;\theta)
=
\frac{\sqrt{\mathcal I_k}}{\sqrt{\Delta_k}}
\phi\!\left(
\frac{z_k\sqrt{\mathcal I_k}-z_{k-1}\sqrt{\mathcal I_{k-1}}-\theta\Delta_k}
{\sqrt{\Delta_k}}
\right),
\qquad k=2,\ldots,K,
\tag{31.4}
$$

其中 $\phi$ 是标准正态密度。$f_1(z_1;\theta)=\phi(z_1-\theta\sqrt{\mathcal I_1})$。注意 $f_k$ 只通过 $z_{k-1}$ 依赖过去——这是独立增量给出的 Markov 性，也是递推能成立的根本原因。

设继续域为 $(a_k,b_k)$。定义两个基本量：

$$
\psi_k(a_1,b_1,\ldots,a_k,b_k;\theta)
=
\Pr_\theta\{a_1<Z_1<b_1,\ldots,a_{k-1}<Z_{k-1}<b_{k-1},\,Z_k>b_k\},
\tag{31.2}
$$

$$
\xi_k(a_1,b_1,\ldots,a_k,b_k;\theta)
=
\Pr_\theta\{a_1<Z_1<b_1,\ldots,a_{k-1}<Z_{k-1}<b_{k-1},\,Z_k<a_k\}.
\tag{31.3}
$$

$\psi_k$ 是「第一次越界发生在第 $k$ 次、且越上界」的概率；$\xi_k$ 是越下界的对应量。两者都要求前 $k-1$ 次都在继续域内，所以它们是**首次越界**概率，不是「第 $k$ 次时超过边界」的边际概率。这个区别在计算 Ⅰ 类错误时最容易被忽略：把边际尾概率直接相加，会重复计算已经停止的路径。

把 (31.4) 代入 $\psi_k$ 的积分，最内层对 $z_k$ 的积分可以解析完成：

$$
\psi_k
=
\int_{a_1}^{b_1}\cdots\int_{a_{k-1}}^{b_{k-1}}
f_1(z_1;\theta)\cdots f_{k-1}(z_{k-2},z_{k-1};\theta)\,
e_{k-1}(z_{k-1},b_k;\theta)\,
dz_{k-1}\cdots dz_1,
\tag{31.5}
$$

其中

$$
e_{k-1}(z_{k-1},b_k;\theta)
=
\Phi\!\left(
\frac{z_{k-1}\sqrt{\mathcal I_{k-1}}+\theta\Delta_k-b_k\sqrt{\mathcal I_k}}
{\sqrt{\Delta_k}}
\right).
\tag{31.6}
$$

这里用了条件分布：给定 $Z_{k-1}=z_{k-1}$，$Z_k\sqrt{\mathcal I_k}\sim N(z_{k-1}\sqrt{\mathcal I_{k-1}}+\theta\Delta_k,\Delta_k)$，所以 $Z_k>b_k$ 的条件概率就是 (31.6)。同理，$\xi_k$ 把 $e_{k-1}(z_{k-1},b_k;\theta)$ 换成

$$
e'_{k-1}(z_{k-1},a_k;\theta)
=
1-\Phi\!\left(
\frac{z_{k-1}\sqrt{\mathcal I_{k-1}}+\theta\Delta_k-a_k\sqrt{\mathcal I_k}}
{\sqrt{\Delta_k}}
\right).
$$

> **教学补充：为什么先积 $z_k$。** 如果直接做 $k$ 重积分，最内层是 $z_k$，它的积分上限是 $\infty$、下限是 $b_k$，被积函数是正态密度；这个积分有闭式 $\Phi(\cdot)$。把这一层解析掉，剩下的 $k-1$ 重积分只涉及继续域，数值网格可以重复使用。原书把这叫「利用被积函数的特殊结构」，本质上是**动态规划**：每一步只保留「到当前阶段仍在继续」的亚密度。

### 31.2.2 次密度与 $h_k$ 递推

定义 $Z_1,\ldots,Z_k$ 的次密度 $g_k(z_k;\theta)$：它只在第 $1,\ldots,k-1$ 次都未停止的路径上有质量，因此 $\int g_k<1$（$k>1$）。形式上

$$
g_1(z_1;\theta)=f_1(z_1;\theta),
\qquad
g_k(z_k;\theta)
=
\int_{a_{k-1}}^{b_{k-1}}
g_{k-1}(z_{k-1};\theta)\,
f_k(z_{k-1},z_k;\theta)\,dz_{k-1}.
$$

于是

$$
\psi_k
=
\int_{b_k}^{\infty}g_k(z_k;\theta)\,dz_k
=
\int_{a_{k-1}}^{b_{k-1}}
g_{k-1}(z_{k-1};\theta)\,
e_{k-1}(z_{k-1},b_k;\theta)\,dz_{k-1},
$$

这正是 (31.5) 的最后一层。数值上，把每个积分换成加权和：

$$
\int_u^l q(z)\,dz\approx\sum_{i=1}^{m}w(i)\,q(z(i)).
$$

原书在 (31.7) 把 (31.5) 写成 $(k-1)$ 重和，然后定义

$$
h_1(i_1;\theta)=w_1(i_1)f_1(z_1(i_1);\theta),
$$

$$
h_k(i_k;\theta)
=
\sum_{i_{k-1}=1}^{m_{k-1}}
h_{k-1}(i_{k-1};\theta)\,
w_k(i_k)\,
f_k(z_{k-1}(i_{k-1}),z_k(i_k);\theta),
\qquad k=2,\ldots,K.
\tag{31.7}
$$

逐层求和后，

$$
\psi_k
\approx
\sum_{i_{k-1}=1}^{m_{k-1}}
h_{k-1}(i_{k-1};\theta)\,
e_{k-1}(z_{k-1}(i_{k-1}),b_k;\theta).
\tag{31.8}
$$

更一般地，对任意函数 $q(z_k)$，

$$
\int_{a_1}^{b_1}\cdots\int_{a_k}^{b_k}
f_1\cdots f_k\,q(z_k)\,dz_k\cdots dz_1
=
\int_{a_k}^{b_k}g_k(z_k;\theta)q(z_k)\,dz_k
\approx
\sum_{i_k=1}^{m_k}h_k(i_k;\theta)q(z_k(i_k)).
\tag{31.9}
$$

(31.9) 是本章的「万能公式」：P 值、置信区间、偏倚、似然比重加权，都是选一个合适的 $q$，然后在同一组 $h_k$ 上求和。

计算量是递推的关键。$h_2,\ldots,h_K$ 需要

$$
m_1m_2+m_2m_3+\cdots+m_{K-1}m_K
$$

次乘加；若每个 $m_k\approx m$，就是 $O(Km^2)$。而一般的 $K$ 重积分若在每个维度取 $m$ 个点，计算量是 $m^K$，随 $K$ 指数增长。原书说「把总计算量保持在关于 $K$ 的线性水平」，指的就是这个差别：不是积分本身变简单了，而是**每一层只保留一个一维网格上的质量**，历史被压缩进 $h_{k-1}$。

> **教学补充：$h_k$ 不是概率。** $h_k(i_k;\theta)$ 已经乘过权重 $w_k(i_k)$，它的量纲是「密度 × 长度」，求和后才近似概率。不要把 $h_k$ 当成 $g_k$ 的离散值；$g_k(z_k(i_k))\approx h_k(i_k)/w_k(i_k)$。第 31.2.4 节的图 31.2 画的是 $g_k$，不是 $h_k$。

### 31.2.3 网格与权重

剩下的问题是：在每个继续域 $(a_j,b_j)$ 上，如何选 $z_j(i_j)$ 与 $w_j(i_j)$。原书的方案是**非等距 Simpson 法则**：先把格点铺在整条实轴上，再按区间裁剪。

对均值为 $\mu_j=\theta\sqrt{\mathcal I_j}$ 的正态密度，定义 $6r-1$ 个奇数号格点：

$$
x_i=
\begin{cases}
\mu_j+\{-3-4\log(r/i)\}, & i=1,\ldots,r-1,\\[2pt]
\mu_j+\{-3+3(i-r)/(2r)\}, & i=r,\ldots,5r,\\[2pt]
\mu_j+\{3+4\log(r/(6r-i))\}, & i=5r+1,\ldots,6r-1.
\end{cases}
\tag{31.10a}
$$

中间段 $i=r,\ldots,5r$ 覆盖 $[\mu_j-3,\mu_j+3]$，共 $4r+1$ 个点，占总数 $6r-1$ 的三分之二；左右尾各 $r-1$ 个点，按 $\log$ 间距向外扩展。取 $r=16$ 时，$6r-1=95$ 个奇数号点，偶数号点取相邻奇数号点的中点，总数 $m_j=12r-3=189$。

Simpson 权重为

$$
w_j(i_j)=
\begin{cases}
\frac16\{z_j(3)-z_j(1)\}, & i_j=1,\\[2pt]
\frac16\{z_j(i_j+2)-z_j(i_j-2)\}, & i_j=3,5,\ldots,m_j-2,\\[2pt]
\frac46\{z_j(i_j+1)-z_j(i_j-1)\}, & i_j=2,4,\ldots,m_j-1,\\[2pt]
\frac16\{z_j(m_j)-z_j(m_j-2)\}, & i_j=m_j.
\end{cases}
\tag{31.10}
$$

这套权重看起来奇怪，其实只是把相邻两个 Simpson 面板的贡献合并到共享的奇数号点上：奇数号点是面板端点，权重是左右面板长度之和的 $1/6$；偶数号点是面板中点，权重是 $4/6$ 倍的面板长度。

若积分区间是有限的 $(a_j,b_j)$，先取上面的 $x_i$，删去小于 $a_j$ 或大于 $b_j$ 的点；若 $a_j$ 落在 $x_1$ 右侧，就把小于 $a_j$ 的最大 $x_i$ 替换为 $a_j$，并丢弃它下方的点；右端同理。这样裁剪后，奇数号点可能少于 $6r-1$，总数 $m_j\le12r-3$，偶数号点仍取中点，权重仍按 (31.10)。

> **教学补充：为什么是 $O(m^{-4})$。** 复合 Simpson 法则对光滑函数的误差是 $O(h^4)$；这里 $h$ 是局部格距，$m$ 是格点数，所以误差 $O(m^{-4})$。原书说 $r$ 减半大约损失一位小数，正是这个四阶收敛的经验表现。尾部用对数间距而不是等距，是为了让被积函数在尾部仍然「光滑可分辨」：正态密度在尾部下降极快，等距网格会把大量点浪费在几乎为零的区域，而对数网格把点铺在密度仍有变化的尺度上。

### 31.2.4 精度、失效情形与次密度图

原书报告：取 $r=16$（每层至多 189 个点），概率计算与真值相差不超过 $10^{-6}$；$r$ 减半大约损失一位小数。若某个信息增量很小，即

$$
\frac{\mathcal I_j-\mathcal I_{j-1}}{\mathcal I_j}<0.01,
$$

条件密度 (31.4) 的方差 $\Delta_j$ 很小，$Z_j$ 与 $Z_{j-1}$ 几乎重合，网格在 $\sqrt{\Delta_j}$ 尺度上可能不够细；原书建议增大 $r$。这不是理论上的保守，而是实际会遇到的情形：信息监查试验在早期可能只增加很少的事件数。

表 31.1 用本讲的实现验证了收敛速度。注意 $\sum w$ 不是 1——权重近似的是 Lebesgue 测度，不是概率；要检查的是 $\int\phi$。

| $r$ | 格点数 $m=12r-3$ | $\sum w_j$ | $\int\phi(z)\,dz$（应为 1） |
|---:|---:|---:|---:|
| 4 | 45 | 17.0904 | 1.00009551 |
| 8 | 93 | 22.6355 | 1.00000583 |
| 16 | 189 | 28.1807 | 1.00000036 |
| 32 | 381 | 33.7259 | 1.00000002 |

*表 31.1　网格精度：权重之和随 $r$ 增大（覆盖更宽的尾部），但正态密度的积分迅速逼近 1。*

用 Pocock $K=5$、$c=2.4132$、$\mathcal I_{\max}=1.207\mathcal I_f$ 检查运行特性：

| $r$ | Ⅰ 类错误 | 功效（$\theta=1$） |
|---:|---:|---:|
| 8 | 0.04999711 | 0.90009820 |
| 16 | 0.04999701 | 0.90009539 |
| 32 | 0.04999700 | 0.90009520 |

$r=8$ 与 $r=32$ 的差已经在 $10^{-7}$ 量级；这说明对常规设计，$r=16$ 足够。若信息增量比小于 0.01，或 $K$ 很大（原书说可到 200），才需要更大的 $r$。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 31.1　非等距 Simpson 网格：点铺在哪里，权重有多大</p>
    <p class="viz-sub">拖动 $r$，看三分之二的点如何落在 $\pm3$ 个标准差内、三分之一如何铺在尾部；读数是格点数与 $\int\phi$。教学计算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch31-r1">参数 <em>r</em> <output id="ch31-r1-out">16</output></label>
        <input type="range" id="ch31-r1" min="4" max="32" step="4" value="16">
      </div>
    </div>
    <div id="ch31-fig1"></div>
    <div class="viz-readout" id="ch31-read1"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>中间段（$|z-\mu|\le3$）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>尾部（对数间距）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>标准正态密度</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch31-fig1");
    var rIn = document.getElementById("ch31-r1");
    var rOut = document.getElementById("ch31-r1-out");
    if (!host || !rIn || !window.Sequential) return;
    var phi = function (x) { return Math.exp(-x * x / 2) / Math.sqrt(2 * Math.PI); };
    function grid(r) {
      var xs = [];
      for (var i = 1; i <= 6 * r - 1; i++) {
        var x;
        if (i <= r - 1) x = -3 - 4 * Math.log(r / i);
        else if (i <= 5 * r) x = -3 + 3 * (i - r) / (2 * r);
        else x = 3 + 4 * Math.log(r / (6 * r - i));
        xs.push(x);
      }
      var m = 2 * xs.length - 1, z = [], w = [];
      for (var j = 0; j < m; j++) z.push(0);
      for (var j2 = 0; j2 < xs.length; j2++) z[2 * j2] = xs[j2];
      for (var j3 = 1; j3 < m; j3 += 2) z[j3] = (xs[(j3 - 1) / 2] + xs[(j3 + 1) / 2]) / 2;
      for (var j4 = 0; j4 < m; j4++) w.push(0);
      w[0] = (z[2] - z[0]) / 6; w[m - 1] = (z[m - 1] - z[m - 3]) / 6;
      for (var j5 = 2; j5 <= m - 3; j5 += 2) w[j5] = (z[j5 + 2] - z[j5 - 2]) / 6;
      for (var j6 = 1; j6 <= m - 2; j6 += 2) w[j6] = 4 * (z[j6 + 1] - z[j6 - 1]) / 6;
      return { z: z, w: w, m: m };
    }
    function draw() {
      var r = +rIn.value; rOut.textContent = r;
      var g = grid(r), curve = [], mid = [], tail = [], sumw = 0, integ = 0, in3 = 0;
      for (var x = -6; x <= 6.001; x += 0.05) curve.push([x, phi(x)]);
      for (var i = 0; i < g.m; i++) {
        var z = g.z[i], y = phi(z);
        sumw += g.w[i]; integ += g.w[i] * y;
        if (Math.abs(z) <= 3) { in3++; mid.push([z, y]); } else tail.push([z, y]);
      }
      var chart = new Sequential.Chart(host, {
        height: 320, xLabel: "z", yLabel: "密度",
        xDomain: [-6, 6], yDomain: [0, 0.45],
        xTicks: 7, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([-6, 6], [0, 0.45]).axes();
      chart.line(curve, { color: "var(--series-3)", width: 2 });
      for (var a = 0; a < mid.length; a++) chart.dots([mid[a]], { color: "var(--series-1)", r: 2.2, ring: false });
      for (var b = 0; b < tail.length; b++) chart.dots([tail[b]], { color: "var(--series-2)", r: 2.2, ring: false });
      chart.hline(0, { color: "var(--line-strong)", dash: "2 4" });
      document.getElementById("ch31-read1").innerHTML =
        "<strong>r = " + r + "</strong>：$m=12r-3=$ <strong>" + g.m + "</strong> 个格点，" +
        "其中 $|z|\\le3$ 内有 <strong>" + in3 + "</strong> 个（" + (100 * in3 / g.m).toFixed(1) + "%）。" +
        "$\\sum w_j=$ " + sumw.toFixed(3) + "，$\\int\\phi\\,dz\\approx$ <strong>" + integ.toFixed(8) + "</strong>。" +
        " 格点范围 $[" + g.z[0].toFixed(1) + ", " + g.z[g.m - 1].toFixed(1) + "]$。";
    }
    rIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 中间段的点几乎等距，尾部点迅速变稀；这正是原书「三分之二在 $\pm3$ 内、三分之一在尾部」的实现。
- $r$ 增大时，尾部向外扩展，$\sum w$ 变大，但 $\int\phi$ 更快逼近 1；这说明**多出来的点主要花在尾部**。
- 若把 $r$ 调到 4，$\int\phi$ 只到 $10^{-4}$ 量级；这也是为什么原书推荐 $r=16$，而不是更小的值。

图 31.2 把次密度 $g_k$ 画出来。它展示的是「到第 $k$ 次分析仍在继续」的路径的分布。默认 $\theta=1$：随着 $k$ 增大，质量被停止边界不断削掉，曲线整体变矮；Pocock 早期削得多，OBF 早期几乎不削、后期削得狠。把 $\theta$ 拖回 0，Pocock 只花约 $5\%$ 的 Ⅰ 类错误，五条曲线几乎重合——这不是画错，而是「原假设下很少早停」的直接表现。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 31.2　次密度 $g_k$ 的演化：停止边界如何削掉质量</p>
    <p class="viz-sub">选择设计与 $\theta$，看 $k=1,\ldots,5$ 的 $g_k(z)$；曲线下面积是「到第 $k$ 次仍在继续」的概率。教学计算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch31-design2">设计</label>
        <select id="ch31-design2">
          <option value="pocock">Pocock（常数边界）</option>
          <option value="obf">OBF（$1/\sqrt{t}$ 边界）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="ch31-th2">$\theta$ <output id="ch31-th2-out">1.0</output></label>
        <input type="range" id="ch31-th2" min="0" max="2" step="0.5" value="1">
      </div>
    </div>
    <div id="ch31-fig2"></div>
    <div class="viz-readout" id="ch31-read2"></div>
    <div class="viz-legend" id="ch31-legend2"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch31-fig2");
    var desSel = document.getElementById("ch31-design2");
    var thIn = document.getElementById("ch31-th2");
    var thOut = document.getElementById("ch31-th2-out");
    if (!host || !desSel || !window.Sequential || !window.CH31) return;
    var D = window.CH31;
    var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)", "var(--series-5)"];
    function draw() {
      var des = desSel.value, th = +thIn.value;
      var ti = D.subdens.theta.indexOf(th);
      if (ti < 0) ti = 0;
      thOut.textContent = th.toFixed(1);
      var stages = D.subdens[des][ti];
      var ymax = 0.05;
      for (var k = 0; k < stages.length; k++) for (var i = 0; i < stages[k].g.length; i++) ymax = Math.max(ymax, stages[k].g[i]);
      var chart = new Sequential.Chart(host, {
        height: 320, xLabel: "z", yLabel: "次密度 g_k(z)",
        xDomain: [-4.5, 8], yDomain: [0, Math.min(0.45, ymax * 1.1)],
        xTicks: 7, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([-4.5, 8], [0, Math.min(0.45, ymax * 1.1)]).axes();
      var legend = "";
      for (var k2 = 0; k2 < stages.length; k2++) {
        var pts = [];
        for (var j = 0; j < stages[k2].z.length; j++) pts.push([stages[k2].z[j], stages[k2].g[j]]);
        chart.line(pts, { color: colors[k2], width: 2 });
        legend += '<span class="item"><span class="swatch" style="background:' + colors[k2] + '"></span>k = ' + (k2 + 1) + '</span>';
      }
      document.getElementById("ch31-legend2").innerHTML = legend;
      var oc = D.oc[des];
      var idx = 0, best = 1e9;
      for (var q = 0; q < D.oc.theta.length; q++) {
        var d = Math.abs(D.oc.theta[q] - th);
        if (d < best) { best = d; idx = q; }
      }
      var psi = oc.psi[idx], xi = oc.xi[idx];
      var msg = "<strong>" + (des === "pocock" ? "Pocock" : "OBF") + "，θ = " + th.toFixed(1) + "</strong>：";
      for (var k3 = 0; k3 < psi.length; k3++) {
        msg += "第 " + (k3 + 1) + " 次 $\\psi=" + psi[k3].toFixed(4) + "$" + (k3 < psi.length - 1 ? "，" : "");
      }
      msg += "。越下界合计 $" + xi.reduce(function (a, b) { return a + b; }, 0).toFixed(4) + "$。";
      document.getElementById("ch31-read2").innerHTML = msg;
    }
    desSel.addEventListener("change", draw);
    thIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- $g_1$ 就是 $N(\theta\sqrt{\mathcal I_1},1)$ 的密度；它下面全是对应第一阶段的质量。
- $g_2$ 的面积小于 1，差额是第一阶段越界的概率；以此类推。曲线变矮不是「密度被归一化」，而是质量真的被停止边界拿走了。
- Pocock 在 $\theta=0$ 时第一阶段的 $\psi_1=0.0079$，OBF 只有 $0.000003$；OBF 把 Ⅰ 类错误几乎全留到最后两次分析，Pocock 则更均匀地花在前面。这解释了两者期望样本量的差异。

---

## 31.3 错误概率与样本量分布

### 31.3.1 给定检验的性质

有了 $\psi_k$ 与 $\xi_k$，停止时间的分布就完全确定。对双侧检验 $H_0:\theta=0$，$K$ 次分析、信息量 $\mathcal I_1,\ldots,\mathcal I_K$、临界值 $(a_k,b_k)$，

$$
\Pr_{\theta=0}\{\text{拒绝 }H_0\}
=
\sum_{k=1}^{K}\{\psi_k(a_1,b_1,\ldots,a_k,b_k;0)+\xi_k(a_1,b_1,\ldots,a_k,b_k;0)\}.
\tag{31.11}
$$

若 $\delta>0$ 足够大，下边界越界可以忽略，则 $\theta=\delta$ 处的功效为

$$
\sum_{k=1}^{K}\psi_k(a_1,b_1,\ldots,a_k,b_k;\delta).
\tag{31.12}
$$

$\theta=-\delta$ 处把 $\psi_k$ 换成 $\xi_k$、$\delta$ 换成 $-\delta$。终止时的期望信息量为

$$
\sum_{k=1}^{K-1}\{\psi_k+\xi_k\}\mathcal I_k
+
\left[1-\sum_{k=1}^{K-1}\{\psi_k+\xi_k\}\right]\mathcal I_K,
$$

其中 $\psi_k,\xi_k$ 都在给定的 $\theta$ 下取值。最后一项把「到第 $K-1$ 次仍未停止」的所有路径都算作在 $\mathcal I_K$ 终止——第 $K$ 次是最终分析，必须停止。

单侧检验 $H_0:\theta=0$ 对 $\theta>0$ 的 Ⅰ 类错误与功效分别是 $\sum_k\psi_k(0)$ 与 $\sum_k\psi_k(\delta)$；期望信息量的表达式不变。

表 31.2 用本讲实现复算两个标准设计。Pocock 用 $c=2.4132$、$\mathcal I_{\max}=1.207\mathcal I_f$；OBF 用经典边界 $(4.5617,3.2258,2.6340,2.2807,2.0401)$、$\mathcal I_{\max}=1.026\mathcal I_f$。

| 设计 | 边界 | Ⅰ 类错误 | 功效（$\theta=1$） | $E(\mathcal I_T\mid\theta=0)$ | $E(\mathcal I_T\mid\theta=1)$ |
|---|---|---:|---:|---:|---:|
| Pocock | $2.4132$（常数） | 0.049997 | 0.900095 | 12.3686 | 7.1978 |
| OBF | $4.5617,3.2258,2.6340,2.2807,2.0401$ | 0.050000 | 0.899863 | 10.7035 | 7.8809 |

*表 31.2　两个标准设计的运行特性（$\mathcal I_f=10.5074$，$\mathcal I_{\max}$ 分别取 $1.207\mathcal I_f$ 与 $1.026\mathcal I_f$）。*

Pocock 的 $\psi_k(0)$ 为 $0.007907,0.005856,0.004509,0.003655,0.003072$，分布比较均匀；OBF 为 $0.000003,0.000627,0.003819,0.008347,0.012205$，几乎全部集中在后两次。这就是「Pocock 早停多、OBF 早停少」的数值证据：Pocock 在 $\theta=1$ 下的 $E(\mathcal I_T)=7.20$，低于 OBF 的 $7.88$，但它的最大信息量 $12.68$ 高于 OBF 的 $10.78$。**早停省下的样本量，是用更大的最大样本量换来的。**

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 31.3　首次越界概率 $\psi_k$ 与 $\xi_k$ 按阶段的分布</p>
    <p class="viz-sub">选择设计与 $\theta$，柱形是第 $k$ 次分析首次越上界（$\psi_k$）或下界（$\xi_k$）的概率。教学计算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch31-design3">设计</label>
        <select id="ch31-design3">
          <option value="pocock">Pocock</option>
          <option value="obf">OBF</option>
        </select>
      </div>
      <div class="ctl">
        <label for="ch31-th3">$\theta$ <output id="ch31-th3-out">0.0</output></label>
        <input type="range" id="ch31-th3" min="-0.5" max="2" step="0.1" value="0">
      </div>
    </div>
    <div id="ch31-fig3"></div>
    <div class="viz-readout" id="ch31-read3"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$\psi_k$：越上界</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>$\xi_k$：越下界</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch31-fig3");
    var desSel = document.getElementById("ch31-design3");
    var thIn = document.getElementById("ch31-th3");
    var thOut = document.getElementById("ch31-th3-out");
    if (!host || !desSel || !window.Sequential || !window.CH31) return;
    var D = window.CH31;
    function draw() {
      var des = desSel.value, th = +thIn.value;
      thOut.textContent = th.toFixed(1);
      var idx = 0, best = 1e9;
      for (var q = 0; q < D.oc.theta.length; q++) {
        var dd = Math.abs(D.oc.theta[q] - th);
        if (dd < best) { best = dd; idx = q; }
      }
      var psi = D.oc[des].psi[idx], xi = D.oc[des].xi[idx];
      var ymax = 0.05;
      for (var i = 0; i < psi.length; i++) ymax = Math.max(ymax, psi[i], xi[i]);
      ymax = Math.ceil(ymax * 20) / 20;
      var chart = new Sequential.Chart(host, {
        height: 320, xLabel: "分析 k", yLabel: "首次越界概率",
        xDomain: [0.5, 5.5], yDomain: [0, ymax],
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0.5, 5.5], [0, ymax]).axes();
      for (var k = 0; k < psi.length; k++) {
        chart.rect(k + 0.55, 0, 0.34, psi[k], { color: "var(--series-1)", opacity: 0.9, radius: 2 });
        chart.rect(k + 1.05, 0, 0.34, xi[k], { color: "var(--series-2)", opacity: 0.9, radius: 2 });
      }
      var sumPsi = psi.reduce(function (a, b) { return a + b; }, 0);
      var sumXi = xi.reduce(function (a, b) { return a + b; }, 0);
      var label = th === 0 ? "（θ=0，总和即 Ⅰ 类错误）" : "（θ≠0，总和是越界概率，不是 Ⅰ 类错误）";
      document.getElementById("ch31-read3").innerHTML =
        "<strong>" + (des === "pocock" ? "Pocock" : "OBF") + "，θ = " + th.toFixed(1) + "</strong> " + label +
        "：$\\sum\\psi_k=$ <strong>" + sumPsi.toFixed(4) + "</strong>，$\\sum\\xi_k=$ <strong>" +
        sumXi.toFixed(4) + "</strong>。" +
        (th === 0 ? " Ⅰ 类错误 $\\approx$ " + (sumPsi + sumXi).toFixed(4) + "。" : "");
    }
    desSel.addEventListener("change", draw);
    thIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- $\theta=0$ 时两根柱子的总和是 Ⅰ 类错误；$\theta>0$ 时下界柱子几乎消失，上界柱子升高，总和是功效（加上少量下界越界）。
- Pocock 的柱子在五个阶段都比较平均；OBF 的前两根几乎看不见，后两根突然升高。这不是画图误差，而是边界形状的直接结果。
- 把 $\theta$ 拖到负值，上下互换；这检查的是算法对 $\theta$ 的对称性。

### 31.3.2 设计具有指定错误概率的检验

31.3.1 节的计算是「给定边界求性质」。设计是反问题：给定 $\alpha,\beta$，求边界与样本量。原书用 Wang–Tsiatis 双侧族做例子：

$$
a_k=-c(k/K)^{\Delta-1/2},
\qquad
b_k=c(k/K)^{\Delta-1/2},
\qquad k=1,\ldots,K.
$$

$\Delta=0$ 是 OBF 型（$c/\sqrt{k/K}$），$\Delta=1/2$ 是 Pocock 型（常数 $c$）。对固定的 $K,\alpha,\Delta$，Ⅰ 类错误随 $c$ 增大而减小：$c$ 越大，每条样本路径都更晚才越界，所以拒绝概率单调下降。于是可以用一维搜索求 $C_{WT}(K,\alpha,\Delta)$，使 $\sum_k\{\psi_k+\xi_k\}= \alpha$。

样本量则是第二个一维搜索。设信息量等距 $\mathcal I_k=(k/K)\mathcal I_{\max}$，在 $\theta=\pm\delta$ 处功效为 $1-\beta$。$\mathcal I_{\max}$ 通过 $Z_k$ 的均值 $\theta\sqrt{\mathcal I_k}$ 影响功效；$\mathcal I_{\max}$ 越大，均值越远离 0，功效单调上升。因此先固定 $c=C_{WT}$，再对 $\mathcal I_{\max}$ 做一维搜索，使 (31.12) 等于 $1-\beta$。最后

$$
R_{WT}(K,\alpha,\beta,\Delta)=\frac{\mathcal I_{\max}}{\mathcal I_f},
$$

其中 $\mathcal I_f$ 是固定样本设计所需的信息量 (4.5)。

表 31.3 是本讲用上述搜索复算的 $C_{WT}$。它与第 2 章表中的值一致到四位小数：$K=5$ 时 $\Delta=0$ 给出 $2.0401$（OBF），$\Delta=0.5$ 给出 $2.4132$（Pocock）。

| $K$ | $\Delta=0$（OBF 型） | $\Delta=0.25$ | $\Delta=0.5$（Pocock 型） |
|---:|---:|---:|---:|
| 2 | 1.9774 | 2.0382 | 2.1783 |
| 3 | 2.0041 | 2.0828 | 2.2895 |
| 5 | 2.0401 | 2.1360 | 2.4132 |
| 10 | 2.0865 | 2.1987 | 2.5550 |

*表 31.3　Wang–Tsiatis 常数 $C_{WT}(K,\alpha=0.05,\Delta)$ 的一维搜索复算。*

> **作者观点**：原书特别指出，双侧 WT 族之所以能拆成两个一维搜索，是因为「Ⅰ 类错误只依赖 $c$，功效只依赖 $\mathcal I_{\max}$」——两者分离。单侧幂函数族没有这个运气：下边界 $a_k$ 与上边界 $b_k$ 同时影响 Ⅰ 类与 Ⅱ 类错误，必须做二维搜索。原书建议最小化

$$
\big(\text{Ⅰ 类}-\alpha\big)^2+\big(\text{功效}-(1-\beta)\big)^2,
$$

当平方和足够接近 0 时接受解。这不是「更笨的方法」，而是问题本身没有解耦。

> **教学补充：搜索的嵌套顺序很重要。** 对 WT 族，先搜 $c$（只算 Ⅰ 类，$\theta=0$），再搜 $\mathcal I_{\max}$（只算功效，$\theta=\delta$），每次都是一维、单调、可 bracketing。对单侧幂函数族，若先固定 $\mathcal I_{\max}$ 再搜 $C_1,C_2$，得到的常数会依赖你选的 $\mathcal I_{\max}$；必须把 $\mathcal I_{\max}$ 作为第三个未知量一起解，或者用 $R$ 的参数化把三者绑在一起。第 5 讲表 5.2 的 $C_1,C_2,R$ 就是这样联合求出的。

---

## 31.4 由错误消耗函数定义的检验

### 31.4.1 实施

错误消耗检验的边界不是预先固定的，而是随观测到的信息量逐次计算。双侧检验 $H_0:\theta=0$ 的边界为 $\pm c_1,\pm c_2,\ldots$；在第 $k$ 次分析时，$c_1,\ldots,c_{k-1}$ 已知，求 $c_k$ 使

$$
\int_{c_k}^{\infty}g_k(z;0)\,dz=\pi_k/2
\quad\Longleftrightarrow\quad
\psi_k(-c_1,c_1,\ldots,-c_k,c_k;0)=\pi_k/2,
$$

其中 $\pi_k$ 是分配给第 $k$ 次分析的**双侧** Ⅰ 类错误。用 (31.8) 写成离散形式：

$$
\sum_{i_{k-1}=1}^{m_{k-1}}
h_{k-1}(i_{k-1};0)\,
e_{k-1}(z_{k-1}(i_{k-1}),c_k;0)
=
\pi_k/2.
\tag{31.14}
$$

左边的 $h_{k-1}$ 已经在之前的分析中算好；它对 $c_k$ 是常数。左边随 $c_k$ 增大而减小，所以一维求根很稳。更快的做法是利用

$$
\frac{d}{dc_k}e_{k-1}(z_{k-1}(i_{k-1}),c_k;0)
=
-f_k(z_{k-1}(i_{k-1}),c_k;0),
$$

在 Newton–Raphson 中直接给斜率。原书说这「能显著加快搜索」，因为每次迭代只多算一个密度，不用重新做整层求和。

单侧检验有两个消耗函数：$H_0$ 下的 Ⅰ 类与 $\theta=\delta$ 下的 Ⅱ 类。对 binding 无效边界，$a_k,b_k$ 由

$$
\int_{b_k}^{\infty}g_k(z;0)\,dz=\pi_{1,k},
\qquad
\int_{-\infty}^{a_k}g_k(z;\delta)\,dz=\pi_{2,k}
$$

联立求出；离散形式是

$$
\sum_i h_{k-1}(i;0)\,e_{k-1}(z_{k-1}(i),b_k;0)=\pi_{1,k},
$$

$$
\sum_i h_{k-1}(i;\delta)\,\{1-e_{k-1}(z_{k-1}(i),a_k;\delta)\}=\pi_{2,k}.
$$

这两式共用同一组格点，但 $h_{k-1}$ 要在 $\theta=0$ 与 $\theta=\delta$ 下各算一次；求 $b_k$ 与 $a_k$ 仍是两个一维根搜索，不是二维。

non-binding 无效边界更麻烦：Ⅰ 类与 Ⅱ 类错误是在**不同的下边界版本**下计算的。原书给了一个很实用的两步法：

1. 算 $b_k$ 时假设没有无效边界，把 $a_1,\ldots,a_{k-1}$ 全部换成 $-\infty$；
2. 算 $a_k$ 时保留此前的无效边界 $a_1,\ldots,a_{k-1}$。

这样每一步仍是一维搜索，但必须严格按顺序：先 efficacy，后 futility。反过来做，$b_k$ 会依赖一个尚未确定的 $a_k$，整个递推就乱了。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 31.4　错误消耗边界：等距信息与不等距信息</p>
    <p class="viz-sub">选择信息场景与设计，比较「按实际信息消耗」的边界与「经典固定边界」。纵轴是 $c_k$，横轴是信息分数 $t=\mathcal I_k/\mathcal I_{\max}$。教学计算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch31-scen4">信息场景</label>
        <select id="ch31-scen4">
          <option value="equal">等距：0.2, 0.4, 0.6, 0.8, 1.0</option>
          <option value="unequal">不等距：0.4, 0.55, 0.7, 0.85, 1.0</option>
        </select>
      </div>
      <div class="ctl">
        <label for="ch31-design4">消耗设计</label>
        <select id="ch31-design4">
          <option value="obf">OBF 型消耗</option>
          <option value="pocock">Pocock 型消耗</option>
        </select>
      </div>
    </div>
    <div id="ch31-fig4"></div>
    <div class="viz-readout" id="ch31-read4"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>消耗边界（按实际 $t$）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>经典 OBF 边界（按名义 $t$）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch31-fig4");
    var scenSel = document.getElementById("ch31-scen4");
    var desSel = document.getElementById("ch31-design4");
    if (!host || !scenSel || !window.Sequential || !window.CH31) return;
    var D = window.CH31;
    function draw() {
      var scen = D.spend[scenSel.value], des = desSel.value;
      var b = scen[des].b, tt = scen.t;
      var classic = scen.classic_obf.b, tnom = [0.2, 0.4, 0.6, 0.8, 1.0];
      var pts = [], ptsC = [];
      for (var i = 0; i < tt.length; i++) { pts.push([tt[i], b[i]]); ptsC.push([tnom[i], classic[i]]); }
      var chart = new Sequential.Chart(host, {
        height: 320, xLabel: "信息分数 t", yLabel: "边界 c_k",
        xDomain: [0, 1.05], yDomain: [1.9, 4.8],
        xTicks: 5, yTicks: 6,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([0, 1.05], [1.9, 4.8]).axes();
      chart.line(pts, { color: "var(--series-1)", width: 2.2 });
      chart.line(ptsC, { color: "var(--series-2)", width: 2, dash: "6 4" });
      chart.dots(pts, { color: "var(--series-1)", r: 4 });
      chart.dots(ptsC, { color: "var(--series-2)", r: 3.5 });
      var cum = scen[des].cum[scen[des].cum.length - 1];
      var cumC = scen.classic_obf.cum[scen.classic_obf.cum.length - 1];
      document.getElementById("ch31-read4").innerHTML =
        "<strong>" + (scenSel.value === "equal" ? "等距" : "不等距") + "，" +
        (des === "obf" ? "OBF 型" : "Pocock 型") + "消耗</strong>：最终累计 Ⅰ 类错误 " +
        "<strong>" + cum.toFixed(6) + "</strong>；把经典 OBF 边界直接用于同一信息序列，最终为 " +
        "<strong>" + cumC.toFixed(6) + "</strong>。" +
        (scenSel.value === "unequal" && des === "obf" ? " 不等距时经典边界少花了约 " + (100 * (0.05 - cumC) / 0.05).toFixed(1) + "% 的 Ⅰ 类错误。" : "");
    }
    scenSel.addEventListener("change", draw);
    desSel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 等距场景下，OBF 消耗边界（实线）与经典 OBF 边界（虚线）很接近，但不完全重合：消耗函数是 OBF 边界的连续近似，不是同一条曲线。
- 不等距场景下，实线的第一个点落在 $t=0.4$，因为第一次分析实际拿到了 40% 的信息；经典 OBF 的第一个点仍在 $t=0.2$。把经典边界硬套到 $t=0.4$，第一个边界 $4.56$ 太高，整体只花了 $0.0475$ 的 Ⅰ 类错误——保守，但不是设计想要的 0.05。
- Pocock 消耗边界在等距场景下接近常数，但不是严格常数；这也是「消耗函数近似 Pocock 边界」而不是「精确复现」的体现。

表 31.4 给出具体数值。

| 场景 | 设计 | $c_1$ | $c_2$ | $c_3$ | $c_4$ | $c_5$ | 实际 Ⅰ 类 |
|---|---|---:|---:|---:|---:|---:|---:|
| 等距 | OBF 消耗 | 4.3826 | 3.0997 | 2.5534 | 2.2539 | 2.0635 | 0.049999 |
| 等距 | Pocock 消耗 | 2.4380 | 2.4268 | 2.4102 | 2.3966 | 2.3860 | 0.050000 |
| 不等距 | OBF 消耗 | 3.0990 | 2.6730 | 2.4063 | 2.2232 | 2.0891 | 0.049998 |
| 不等距 | Pocock 消耗 | 2.2239 | 2.4011 | 2.4159 | 2.4143 | 2.4093 | 0.050000 |
| 不等距 | 经典 OBF 硬套 | 4.5617 | 3.2258 | 2.6340 | 2.2807 | 2.0401 | 0.047506 |

*表 31.4　错误消耗边界与经典边界的比较。*

> **教学补充：为什么不等距时 OBF 消耗的第一个边界反而更低？** 第一次分析在 $t=0.4$ 而不是 $0.2$，累计消耗函数 $\alpha^*(0.4)$ 比 $\alpha^*(0.2)$ 大，所以允许更低的边界。这不是「更宽松」，而是「信息来得晚，必须多花一点错误概率才追得上」。消耗函数的整个意义就是把「花多少」与「什么时候花」分开：时间由实际信息决定，额度由函数决定。

### 31.4.2 设计

双侧消耗检验的设计与 WT 族类似：在等距信息假设下，$\mathcal I_k=(k/K)\mathcal I_{\max}$，错误分配 $\pi_k$ 与临界值序列不随 $\mathcal I_{\max}$ 改变；改变 $\mathcal I_{\max}$ 只改变 $Z_k$ 的均值，从而单调地改变功效。因此对 $\mathcal I_{\max}$ 做一维搜索，使 $\theta=\pm\delta$ 处功效为 $1-\beta$。

单侧消耗检验不能这样拆。原书给了一个很漂亮的二分法：

- 若 $\mathcal I_{\max}$ 太低，累计 Ⅰ 类与 Ⅱ 类错误无法同时达到，计算以 $a_K<b_K$ 收场；
- 若 $\mathcal I_{\max}$ 太高，边界会相交，以 $a_K>b_K$ 或在更早的分析处 $a_k>b_k$ 收场；
- 目标值是 $a_K=b_K$，即最后一次分析的两个边界恰好相遇。

于是只需判断每个候选 $\mathcal I_{\max}$ 落在哪一侧，然后二分。这个判据不需要计算功效，只需要看边界是否相交；比「算功效再调参」稳健得多。

> **作者观点**：原书把单侧消耗设计的二分法归功于「边界在 $a_K=b_K$ 处恰好用完全部错误预算」这一事实。它不是近似：如果 $a_K<b_K$，最后一次分析仍有继续域，说明 Ⅰ 类或 Ⅱ 类错误没有花完；如果 $a_K>b_K$，边界交叉，继续域为空，说明预算超支。两种情形都不合法，唯一的合法终点是相等。

---
## 31.5 成组序贯检验之后的分析

### 31.5.1 点估计

第 9 讲说过，停止后的 MLE \(\hat\theta=Z_T/\sqrt{\mathcal I_T}\) 是有偏的：早期停止的路径往往对应「运气特别好」的 \(Z\)，所以 \(\hat\theta\) 系统性偏高。偏倚为 \(E_\theta(\hat\theta)-\theta\)，其中

$$
E_\theta(\hat\theta)
=
\sum_{k=1}^{K}
\left[
\int_{-\infty}^{a_k}g_k(z_k;\theta)\frac{z_k}{\sqrt{\mathcal I_k}}\,dz_k
+
\int_{b_k}^{\infty}g_k(z_k;\theta)\frac{z_k}{\sqrt{\mathcal I_k}}\,dz_k
\right].
$$

典型的下界积分可以写成

$$
\int_{a_{k-1}}^{b_{k-1}}\int_{-\infty}^{a_k}
g_{k-1}(z_{k-1};\theta)f_k(z_{k-1},z_k;\theta)
\frac{z_k}{\sqrt{\mathcal I_k}}\,dz_k\,dz_{k-1}.
$$

利用 (31.4) 与正态分布的性质（原书引 Todd, Whitehead & Facey, 1996, p. 455），内层积分等于

$$
\int_{a_{k-1}}^{b_{k-1}}
g_{k-1}(z_{k-1};\theta)\,
r_{k-1}(z_{k-1},a_k;\theta)\,dz_{k-1},
\tag{31.15}
$$

其中

$$
r_{k-1}(z,a;\theta)
=
-\frac{\sqrt{\Delta_k}}{\mathcal I_k}
\phi\!\left(
\frac{a\sqrt{\mathcal I_k}-z\sqrt{\mathcal I_{k-1}}-\theta\Delta_k}
{\sqrt{\Delta_k}}
\right)
+
\frac{z\sqrt{\mathcal I_{k-1}}+\theta\Delta_k}{\mathcal I_k}
\Phi\!\left(
\frac{a\sqrt{\mathcal I_k}-z\sqrt{\mathcal I_{k-1}}-\theta\Delta_k}
{\sqrt{\Delta_k}}
\right).
$$

上界积分把 \(a_k\) 换成 \(b_k\)，并把 \(\Phi\) 换成 \(1-\Phi\)、\(\phi\) 前的符号取正：

$$
r^+_{k-1}(z,b;\theta)
=
\frac{\sqrt{\Delta_k}}{\mathcal I_k}
\phi\!\left(
\frac{b\sqrt{\mathcal I_k}-z\sqrt{\mathcal I_{k-1}}-\theta\Delta_k}
{\sqrt{\Delta_k}}
\right)
+
\frac{z\sqrt{\mathcal I_{k-1}}+\theta\Delta_k}{\mathcal I_k}
\left[
1-\Phi\!\left(
\frac{b\sqrt{\mathcal I_k}-z\sqrt{\mathcal I_{k-1}}-\theta\Delta_k}
{\sqrt{\Delta_k}}
\right)
\right].
$$

数值上，(31.15) 用 (31.9) 写成 \(\sum_i h_{k-1}(i;\theta)r_{k-1}(z_{k-1}(i),a_k;\theta)\)。注意最后阶段 \(K\) 还要加上「到第 \(K\) 次仍未越界」的那部分 \(g_K\) 的质量；否则会漏掉最终分析内继续域里的路径。这是实现中最常见的漏项之一（本讲开发时就踩过：漏掉后偏差从 \(0.0903\) 掉到 \(0.0637\)）。

表 31.5 是 OBF 设计、第 3 次分析、\(z^*=2.8\) 的例子。

| 量 | 值 |
|---|---:|
| 阶段式上侧 P 值 | 0.002851 |
| MLE \(\hat\theta=z^*/\sqrt{\mathcal I_3}\) | 1.1009 |
| MLE 处的偏倚 \(E_\theta(\hat\theta)-\theta\) | 0.0984 |
| 偏差校正估计 \(\hat\theta_{bc}\)（解 \(\theta=\hat\theta-\text{bias}(\theta)\)） | 1.0059 |
| 95% 阶段式置信区间 | (0.3201, 1.8677) |

*表 31.5　OBF 设计停止后的推断（\(\mathcal I_{\max}=1.026\mathcal I_f\)，\(k^*=3\)，\(z^*=2.8\)）。*

MLE \(1.1009\) 比偏差校正值 \(1.0059\) 高约 \(0.095\)；这不是小数。早期停止的试验若只报 MLE，会把效应量说得过好。偏差校正估计解一个不动点方程：先猜 \(\theta\)，算该 \(\theta\) 下的偏倚，再用 \(\hat\theta-\text{bias}(\theta)\) 更新，直到收敛。由于偏倚函数单调、光滑，通常几次迭代就稳定。

### 31.5.2 P 值

设检验在第 \(k^*\) 次分析越过上边界，观测值 \(Z_{k^*}=z^*\)。基于阶段式排序的单侧上 P 值为

$$
P
=
\sum_{j=1}^{k^*-1}
\psi_j(a_1,b_1,\ldots,a_j,b_j;0)
+
\psi_{k^*}(a_1,b_1,\ldots,a_{k^*-1},b_{k^*-1},a_{k^*},z^*;0).
$$

第一项是「在第 \(k^*\) 次之前已经越上界」的概率；第二项把第 \(k^*\) 次的上边界换成观测值 \(z^*\)，计算「若真实边界是 \(z^*\)，本来会越界」的概率。两项相加，才是「结果至少和观测一样极端」的阶段式概率。

下侧 P 值把 \(\psi\) 换成 \(\xi\)，并把 \(z^*\) 作为下边界；双侧 P 值是两者中较小者的两倍。其他三种排序（第 9 讲 §9.4）也只需把「更极端的结果集」写成至多 \(K\) 个半无穷区间的并，再对 \(\psi_j\) 或 \(\xi_j\) 求和；计算框架不变。

### 31.5.3 置信区间

置信区间由 (9.14) 反演：求 \(\theta_L,\theta_U\)，使观测结果在相应排序下分别达到 \(\alpha/2\) 的尾部概率。具体到阶段式排序，\(\theta_L\) 解「上侧 P 值 \(=\alpha/2\)」，\(\theta_U\) 解「下侧 P 值 \(=\alpha/2\)」。每次试一个 \(\theta\)，计算量与算一个 P 值相同；求根要试十几个 \(\theta\)，所以总成本是 P 值的十几倍。

这正是似然比恒等式 (31.13) 的用武之地：

$$
g_k(z_k;\theta_2)=g_k(z_k;\theta_1)\,
l(z_k,\mathcal I_k;\theta_2,\theta_1),
$$

其中

$$
l(z,\mathcal I;\theta_2,\theta_1)
=
\exp\!\left\{
(\theta_2-\theta_1)z\sqrt{\mathcal I}
-\frac{\theta_2^2-\theta_1^2}{2}\mathcal I
\right\}.
$$

先在 \(\theta_1\) 下算一次 \(h_1,\ldots,h_{K-1}\)，然后在同一组格点上乘以 \(l\)，就得到 \(\theta_2\) 下的概率。几乎不增加成本，因为 \(l\) 是逐点乘法，不需要重做递推。表 31.6 是本讲的数值检查：在 \(\theta_1=0,0.5,1\) 处算好 \(h\)，再重加权到 \(\theta_2\in[-1,2]\)，与直接重算的最大差在 \(10^{-6}\) 量级。

| 基准 \(\theta_1\) | \(\max_{\theta_2}\lvert P_{\text{直接}}(\theta_2)-P_{\text{重加权}}(\theta_2)\rvert\) | 最大差处的 \(\theta_2\) |
|---:|---:|---:|
| 0.0 | \(2.72\times10^{-6}\) | 1.7 |
| 0.5 | \(1.69\times10^{-6}\) | 1.9 |
| 1.0 | \(7.02\times10^{-7}\) | 1.5 |

*表 31.6　似然比重加权与直接计算的差异（OBF 设计，功效曲线）。*

差异来自两处：一是重加权与直接计算用的格点不同（直接计算把格点中心放在 \(\theta_2\sqrt{\mathcal I_j}\)，重加权仍用 \(\theta_1\) 的格点）；二是 Simpson 法则的离散误差。原书提醒：如果 \(\theta_2\) 离 \(\theta_1\) 很远，共享格点在 \(\theta_2\) 的含义下可能不够密，精度会下降；这时要么增大 \(r\)，要么在 \(\theta_2\) 下重新造格点。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 31.5　似然比重加权：一次递推，多处求值</p>
    <p class="viz-sub">选择基准 $\theta_1$，曲线是重加权与直接计算之差的绝对值（乘 $10^6$）。差异应在 $10^{-6}$ 量级。教学计算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch31-th1">基准 $\theta_1$</label>
        <select id="ch31-th1">
          <option value="rw0">0.0</option>
          <option value="rw05">0.5</option>
          <option value="rw1">1.0</option>
        </select>
      </div>
    </div>
    <div id="ch31-fig5"></div>
    <div class="viz-readout" id="ch31-read5"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch31-fig5");
    var sel = document.getElementById("ch31-th1");
    if (!host || !sel || !window.Sequential || !window.CH31) return;
    var R = window.CH31.reweight;
    function draw() {
      var key = sel.value, pts = [], mx = 0, at = 0;
      for (var i = 0; i < R.theta.length; i++) {
        var e = Math.abs(R.direct[i] - R[key][i]) * 1e6;
        pts.push([R.theta[i], e]);
        if (e > mx) { mx = e; at = R.theta[i]; }
      }
      var ymax = Math.max(1, Math.ceil(mx * 1.2));
      var chart = new Sequential.Chart(host, {
        height: 300, xLabel: "θ₂", yLabel: "|直接 − 重加权| × 10⁶",
        xDomain: [-1, 2], yDomain: [0, ymax],
        xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([-1, 2], [0, ymax]).axes();
      chart.line(pts, { color: "var(--series-1)", width: 2.2 });
      chart.dots([[at, mx]], { color: "var(--series-2)", r: 4.5 });
      chart.label(at, mx, "max " + mx.toFixed(2), { color: "var(--series-2)", dx: 6, dy: -6 });
      document.getElementById("ch31-read5").innerHTML =
        "基准 $\\theta_1=$ <strong>" + (key === "rw0" ? "0.0" : key === "rw05" ? "0.5" : "1.0") +
        "</strong>：最大差 <strong>" + mx.toFixed(2) + "×10⁻⁶</strong>，出现在 $\\theta_2=$ <strong>" +
        at.toFixed(1) + "</strong>。直接计算与重加权的曲线在整个区间内重合到 $10^{-6}$ 量级。";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 曲线不是「误差随 $\theta_2$ 增大而增大」的单调线；最大值出现在中间某个 $\theta_2$，因为两端概率接近 0 或 1，绝对误差自然小。
- 三条基准的误差都在 $10^{-6}$ 量级；这正是原书说「重加权几乎不增加成本」的数值依据。
- 若把格点数 $r$ 调小，误差会增大；这不是重加权本身的错，而是 Simpson 法则在共享格点上的离散误差。

---

## 31.6 数值计算的进一步应用

### 31.6.1 最优检验的计算

第 12 讲把最优成组序贯设计写成贝叶斯序贯决策问题。这里补上动态规划的数值细节。

考虑单侧检验 \(H_0:\theta\le0\) 对 \(H_A:\theta>0\)，要求 \(\Pr_{\theta=0}\{\text{拒绝}\}=\alpha\)、\(\Pr_{\theta=\delta}\{\text{拒绝}\}=1-\beta\)。固定 \(K\) 与 \(\mathcal I_1,\ldots,\mathcal I_K\)，假设 \(Z\) 服从典范分布。目标是找使 \(E_{\theta=\delta/2}(\mathcal I_T)\) 最小的设计。

先构造一个辅助贝叶斯问题：\(\theta\) 取三点先验

$$
\pi(0)=\pi(\delta/2)=\pi(\delta)=1/3,
$$

决策 \(D_0:\theta\le0\) 或 \(D_1:\theta>0\)，损失

$$
L(D_1,0)=d_1,\qquad L(D_0,\delta)=d_2,\qquad \text{其余 }L(D,\theta)=0.
$$

抽样成本为每单位信息 \(c(\theta)\)，其中 \(c(0)=c(\delta)=0\)、\(c(\delta/2)=1\)，所以总成本是 \(c(\theta)\mathcal I_T\)。贝叶斯问题最小化

$$
\pi(0)\Pr_{\theta=0}\{D_1\}d_1
+
\pi(\delta)\Pr_{\theta=\delta}\{D_0\}d_2
+
\pi(\delta/2)E_{\theta=\delta/2}(\mathcal I_T).
\tag{31.16}
$$

解出这个贝叶斯问题后，再调 \(d_1,d_2\)，使所得检验满足

$$
\Pr_{\theta=0}\{D_1\}=\alpha,
\qquad
\Pr_{\theta=\delta}\{D_0\}=\beta.
\tag{31.17}
$$

原书说，满足 (31.17) 的解就是原问题的最优成组序贯检验。这是拉格朗日对偶的序贯版本：\(d_1,d_2\) 是约束的「价格」，调价格使约束恰好绑定。

动态规划从最后一次分析往回推。设 \(\pi^{(k)}(\theta\mid z_k)\) 是给定 \(Z_k=z_k\) 的后验。在第 \(k\) 次分析停止并决策的最小期望损失是

$$
\gamma^{(k)}(z_k)
=
\min\{\pi^{(k)}(0\mid z_k)d_1,\ \pi^{(k)}(\delta\mid z_k)d_2\}.
$$

当 \(\pi^{(k)}(0\mid z_k)d_1\le\pi^{(k)}(\delta\mid z_k)d_2\) 时选 \(D_1\)，否则选 \(D_0\)。

设 \(\beta^{(k)}(z_k)\) 是在第 \(k\) 次分析继续抽样、之后最优行动所带来的期望额外损失（不包括已经发生的 \(\mathcal I_k\) 的成本）。对 \(k=1,\ldots,K-2\)，

$$
\beta^{(k)}(z_k)
=
(\mathcal I_{k+1}-\mathcal I_k)\pi^{(k)}(\delta/2\mid z_k)
+
\int
\min\{\beta^{(k+1)}(z_{k+1}),\gamma^{(k+1)}(z_{k+1})\}
\,dF^{(k+1)}(z_{k+1}\mid z_k),
$$

而对 \(k=K-1\)，

$$
\beta^{(K-1)}(z_{K-1})
=
(\mathcal I_K-\mathcal I_{K-1})\pi^{(K-1)}(\delta/2\mid z_{K-1})
+
\int \gamma^{(K)}(z_K)\,dF^{(K)}(z_K\mid z_{K-1}).
$$

比较「停止」与「继续」，边界由

$$
\beta^{(k)}(b_k)=\gamma^{(k)}(b_k)=\pi^{(k)}(0\mid z_k)d_1,
$$

$$
\beta^{(k)}(a_k)=\gamma^{(k)}(a_k)=\pi^{(k)}(\delta\mid z_k)d_2
$$

确定：\(z_k\ge b_k\) 停止选 \(D_1\)，\(z_k\le a_k\) 停止选 \(D_0\)，中间继续。递推从 \(k=K-1\) 开始，先在 \(z_k\) 的网格上算 \(\beta^{(k)}\)（网格必须包含 \(a_k,b_k\)），再用数值积分算 \(\beta^{(k-1)}\)；积分规则与 31.2 节相同。原书说这套「数值积分 + 动态规划」在 Schmitz 设计、延迟应答的 pipeline 设计、非 binding 无效边界的最优设计中都给出了精确而高效的计算。

> **教学补充：为什么先解贝叶斯问题？** 直接在有约束的序贯决策空间里优化很难：约束是全局的（Ⅰ 类、Ⅱ 类错误），决策是逐阶段的。贝叶斯化把全局约束变成损失函数里的价格，动态规划只需处理「后验 + 继续成本」这个局部问题；调价格是外层的一维/二维搜索。代价是必须证明「调价格能扫到约束边界」，原书用 (31.17) 的可行性论证补上了这一步。

### 31.6.2 其他响应分布

已知方差正态只是基准。更一般地，只要统计量序列 \(T_1,\ldots,T_K\) 对参数构成 Markov 过程、且条件分布 \(T_{k+1}\mid T_k\) 可处理，越界概率就有与 (31.5) 相同的形式：

$$
\int_{a_1}^{b_1}\cdots\int_{a_{k-1}}^{b_{k-1}}\int_{b_k}^{\infty}
f_1(t_1)f_2(t_1,t_2)\cdots f_k(t_{k-1},t_k)\,
dt_k\cdots dt_1.
$$

把每个一维积分换成加权和，递推结构完全不变。原书举了三个例子。

**成组序贯 \(t\) 检验。** 在正态线性模型里检验 \(\theta=c^T\beta=0\)，第 \(k\) 次分析的估计与方差尺度满足

$$
\hat\theta^{(k)}\sim N(\theta,\Gamma_k\sigma^2),
\qquad
s_k^2\sim\sigma^2\chi^2_{\nu_k}/\nu_k.
$$

令

$$
T_{1k}=\frac{\hat\theta^{(k)}}{\sigma},
\qquad
T_{2k}=\frac{\nu_k s_k^2}{\sigma^2},
$$

则 \(\{(T_{1k},T_{2k})\}\) 是 Markov 的，且在 \(H_0:\theta=0\) 下

$$
T_{1,k+1}\mid T_{1k},T_{2k}
\sim
N\!\left(
\frac{\Gamma_{k+1}}{\Gamma_k}T_{1k},
\ \Gamma_{k+1}-\frac{\Gamma_{k+1}^2}{\Gamma_k}
\right),
$$

$$
T_{2,k+1}\mid T_{1,k+1},T_{1k},T_{2k}
\sim
T_{2k}
+
\frac{(T_{1,k+1}-T_{1k})^2}{\Gamma_k-\Gamma_{k+1}}
+
\chi^2_{\nu_{k+1}-\nu_k-1}.
$$

自由度那一项要求 \(\nu_{k+1}-\nu_k-1>0\)。如果每次分析只增加一个自由度，这一项就是 \(\chi^2_0\)，退化成一个点；原书提醒「\(\nu_{k+1}-\nu_k-1\) 很小时要小心，尤其是它为奇数时，\(\chi^2\) 密度在 0 处的 \((\nu_{k+1}-\nu_k-2)/2\) 阶导数无穷」。实际实现时要么保证每次增加至少两个自由度，要么对 \(\chi^2\) 的边界做特殊处理。

**二元终点。** 每对观测 \((Y_{1i},Y_{2i})\) 服从二元正态，\(\mathrm{Corr}(Y_{1i},Y_{2i})=\rho\)。若一个终点是疗效、一个是安全性，假设可以写成 \(H_0:\theta_1\le0\) 或 \(\theta_2\le0\) 对 \(H_A:\theta_1>0\) 且 \(\theta_2>0\)。统计量对仍然是 Markov 的，越界概率用同样的迭代积分算。

**高维代价。** 若响应是 \(d\) 维，每个一维积分取 \(m\) 个点，计算量是 \(m^{2d}\) 量级（每个维度通常有均值与方差两个状态），而 Simpson 法则的误差仍是 \(m^{-4}\)。\(d\) 大时，\(m^{2d}\) 增长太快，Monte Carlo 的「每次运算的收敛速度」反而更好；这就是原书说「高维时 Monte Carlo 更合适」的意思。

> **教学补充：\(m^{2d}\) 的「2」从哪里来。** 如果只跟踪 \(d\) 个已知方差的均值，状态是 \(d\) 维，计算量应是 \(m^d\)。原书的 \(m^{2d}\) 对应每个终点另有一个方差/尺度参数（\(t\) 检验情形），所以状态是 \(2d\) 维。读 §31.6.3 的 MAMS 时也要注意同一件事：若只跟踪 \(J\) 个均值，\(m^J\) 就够；原书写 \(m^{2J}\)，是把每个治疗的均值与方差都算进状态。这个差异在问题记录 148 中单列。

### 31.6.3 MAMS 的计算

在 \(J\) 个治疗对 1 个对照的试验中，设 \(\hat\theta_j^{(k)}\) 是第 \(k\) 次分析时治疗 \(j\) 的效应估计。向量 \((\hat\theta_1^{(k)},\ldots,\hat\theta_J^{(k)})\) 是 Markov 的；要算 Ⅰ 类错误或功效，就得让这个向量逐阶段穿过边界。每个一维积分取 \(m\) 个点，计算量是 \(m^{2J}\)（同样按「均值 + 方差」的状态计）；原书说 \(J=3\) 就已经「令人生畏」。

Magirr, Jaki & Whitehead (2012) 的 MAMS 程序利用了一个条件独立结构：给定对照臂的数据，各治疗臂的估计序列相互独立。于是可以先对对照臂的均值序列做 \(K\) 重积分（\(m^K\)），再对每个治疗单独做条件计算；总计算量降到 \(m^{K+2}\) 量级。对 \(K=2\) 或 \(3\)、\(J=4\) 的设计，这已经可以承受。

Ghosh et al. (2017) 进一步用拟 Monte Carlo（quasi-Monte Carlo）代替数值积分，计算量对阶段数与比较数都是线性的；他们报告 5 个治疗对 1 个对照、5 次分析的计算完全可行。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 31.6　计算量随维数/治疗数的增长（$m=100$）</p>
    <p class="viz-sub">纵轴是 $\log_{10}$ 运算次数；实线是 $m^{2J}$，点线是 Magirr 条件化后的 $m^{K+2}$（$K=3$）。教学计算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch31-m6">每维格点数 $m$ <output id="ch31-m6-out">100</output></label>
        <input type="range" id="ch31-m6" min="50" max="500" step="50" value="100">
      </div>
    </div>
    <div id="ch31-fig6"></div>
    <div class="viz-readout" id="ch31-read6"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$m^{2J}$（数值积分）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>$m^{K+2}$（Magirr 条件化，$K=3$）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch31-fig6");
    var mIn = document.getElementById("ch31-m6");
    var mOut = document.getElementById("ch31-m6-out");
    if (!host || !mIn || !window.Sequential) return;
    function draw() {
      var m = +mIn.value; mOut.textContent = m;
      var pts = [], ptsM = [];
      for (var J = 1; J <= 6; J++) {
        pts.push([J, 2 * J * Math.log10(m)]);
        ptsM.push([J, 5 * Math.log10(m)]);
      }
      var chart = new Sequential.Chart(host, {
        height: 300, xLabel: "治疗数 J", yLabel: "log₁₀ 运算次数",
        xDomain: [1, 6], yDomain: [0, 26],
        xTicks: 6, yTicks: 6,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([1, 6], [0, 26]).axes();
      chart.line(pts, { color: "var(--series-1)", width: 2.2 });
      chart.line(ptsM, { color: "var(--series-2)", width: 2, dash: "6 4" });
      chart.dots(pts, { color: "var(--series-1)", r: 3.5 });
      document.getElementById("ch31-read6").innerHTML =
        "$m=" + m + "$：$J=3$ 时 $m^{2J}=10^{" + (6 * Math.log10(m)).toFixed(1) + "}$，" +
        "$J=5$ 时为 $10^{" + (10 * Math.log10(m)).toFixed(1) + "}$。" +
        "Magirr 的 $m^{K+2}$（$K=3$）是 $10^{" + (5 * Math.log10(m)).toFixed(1) +
        "}$，与 $J$ 无关；这就是条件化的收益。";
    }
    mIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 实线随 $J$ 线性上升的是 $\log_{10}$ 运算次数，实际运算次数是**指数**增长：$J$ 每加 1，乘 $m^2$。
- 虚线是 Magirr 条件化后的量级，只随 $K$ 变，不随 $J$ 变；$J$ 越大，两条线的差距越大。
- 把 $m$ 从 100 调到 500，所有线整体上移；这说明「加密网格」与「增加治疗数」都是昂贵的，但前者只付一次，后者是指数。

| 场景 | 运算量级 | $m=100$ 时的 $\log_{10}$ |
|---|---|---:|
| 一维数值积分 | $m$ | 2 |
| $J$ 个均值 + 方差（数值积分） | $m^{2J}$ | $4J$ |
| $J=3$ | $m^{6}$ | 12 |
| $J=5$ | $m^{10}$ | 20 |
| MAMS，Magirr 条件化（$K=3$） | $m^{K+2}=m^5$ | 10 |
| MAMS，拟 Monte Carlo | 关于 $J,K$ 线性 | — |

*表 31.7　计算量量级（$m=100$）。*

> **作者观点**：原书没有说「数值积分一定优于 Monte Carlo」。它的判断是分场景的：低维、需要 $10^{-6}$ 精度、要做外层优化时，Simpson 递推更合适；高维、只需几位有效数字、或设计本身只能用模拟评估时，Monte Carlo 更合适。第 26–28 章的自适应设计大多属于后者。

---
## 案例

### 案例 31.1　用一维搜索复现 Pocock 与 OBF 常数

**问题.** 取 \(K=5\)、\(\alpha=0.05\)（双侧）、等距信息，用 WT 族边界

$$
a_k=-c(k/K)^{\Delta-1/2},\qquad b_k=c(k/K)^{\Delta-1/2}
$$

搜索使 Ⅰ 类错误等于 \(0.05\) 的 \(c\)。分别取 \(\Delta=0\) 与 \(\Delta=0.5\)。

**做法.** 对每个候选 \(c\)，用 `calc()` 算 \(\sum_k\{\psi_k+\xi_k\}\)；这是 \(c\) 的单调函数，用 `uniroot` 在 \([1.5,4.5]\) 上求根。信息量取 \((1:5)/5\times10.5074\)——具体值不影响 \(c\)，因为 WT 边界只依赖 \(k/K\)，而 \(Z_k\) 的分布在 \(H_0\) 下与 \(\mathcal I_k\) 无关。

**结果.** \(\Delta=0\) 得 \(c=2.0401\)；\(\Delta=0.5\) 得 \(c=2.4132\)。代回计算，Ⅰ 类错误分别为 \(0.050000\) 与 \(0.049997\)。这两个值与第 2 章表的 OBF/Pocock 常数一致到四位小数。

**读法.** \(\Delta=0\) 的边界是 \(c/\sqrt{k/K}\)，第一次分析最严（\(4.56\)），最后一次最松（\(2.04\)）；\(\Delta=0.5\) 的边界是常数 \(2.413\)，五次分析一样严。前者的 Ⅰ 类错误几乎全花在最后，后者花得均匀。常数不是「拍脑袋」来的，而是「让总错误率恰好等于 \(\alpha\)」的那个 \(c\)。

### 案例 31.2　信息不等距时的错误消耗

**问题.** 计划 \(K=5\)、\(\mathcal I_{\max}=1.026\mathcal I_f=10.780\)，但实际信息分数是 \(0.40,0.55,0.70,0.85,1.00\)，而不是等距的 \(0.20,0.40,0.60,0.80,1.00\)。若仍用经典 OBF 边界 \((4.5617,3.2258,2.6340,2.2807,2.0401)\)，Ⅰ 类错误是多少？改用 OBF 消耗函数呢？

**做法.** 用实际 \(\mathcal I_k\) 与经典边界直接算 `calc()`；再用 `spend_bounds()` 按累计消耗函数

$$
\alpha^*(t)=2-2\Phi\!\left(\frac{z_{\alpha/2}}{\sqrt t}\right)
$$

逐次求边界。

**结果.** 经典边界给出 Ⅰ 类错误 \(0.047506\)；消耗边界为 \((3.0990,2.6730,2.4063,2.2232,2.0891)\)，Ⅰ 类错误 \(0.049998\)。前者少花了约 \(5\%\) 的 Ⅰ 类错误（相对 \(0.05\)），是保守的；后者恰好 \(0.05\)。

**读法.** 第一次分析实际拿到 40% 的信息，经典 OBF 的第一个边界 \(4.56\) 是按 20% 信息设计的；在 40% 信息处，同样的 \(4.56\) 更严，所以整体少花钱。消耗函数把「时间」与「额度」分开：先看实际 \(t=0.4\)，再按 \(\alpha^*(0.4)\) 分配，边界自然降到 \(3.10\)。这不是「偷跑」，而是「按实际信息花钱」。

### 案例 31.3　停止在第 3 次分析之后

**问题.** OBF 设计（\(\mathcal I_{\max}=1.026\mathcal I_f\)），第 3 次分析越过上界，\(z^*=2.8\)。求阶段式上侧 P 值、MLE、偏差校正估计与 95% 置信区间。

**做法.** 用 `pval_upper()` 算

$$
P=\psi_1+\psi_2+\psi_3(a_1,b_1,a_2,b_2,a_3,z^*;0).
$$

前两项是 \(0.000003+0.000627=0.000630\)；第三项把上边界换成 \(2.8\)，得 \(0.002221\)；合计 \(0.002851\)。MLE \(=2.8/\sqrt{6.468}=1.1009\)。偏倚用 (31.15) 算得 \(0.0984\)；解 \(\theta=1.1009-\text{bias}(\theta)\) 得 \(\hat\theta_{bc}=1.0059\)。置信区间用 `ci_stagewise()` 得 \((0.3201,1.8677)\)。

**读法.** 朴素 P 值 \(1-\Phi(2.8)=0.00256\) 比阶段式 P 值小，因为阶段式排序把「之前已经越界」的路径也算进「至少一样极端」；这是成组序贯 P 值通常比朴素 P 值大的原因。MLE 比偏差校正值高 \(0.095\)；若只报 MLE，会高估效应约 \(9\%\)。置信区间不包含 0，与 P 值 \(<0.025\) 一致（单侧）。

### 案例 31.4　\(t\) 检验与 MAMS 的计算量

**问题.** 某试验有 \(J=4\) 个治疗、\(K=3\) 次分析，每个一维积分取 \(m=100\) 个点。用「跟踪均值 + 方差」的数值积分，运算量是多少？用 Magirr 的条件化呢？

**做法.** 数值积分 \(m^{2J}=100^8=10^{16}\)；Magirr \(m^{K+2}=100^5=10^{10}\)。前者是 \(10^{16}\)，后者是 \(10^{10}\)，差 \(10^6\) 倍。若每个运算 1 纳秒，前者约 \(10^7\) 秒（约 4 个月），后者约 10 秒。

**读法.** 这不是「实现技巧」，而是**利用条件独立**：给定对照臂，各治疗臂的序列独立，所以不必把 \(J\) 个治疗联合积分；先积对照臂（\(m^K\)），再对每个治疗做条件计算（每治疗 \(m^2\)），总量 \(m^{K+2}\)。原书说 Ghosh et al. 的拟 Monte Carlo 把计算量降到对 \(J,K\) 线性；这三档方法的分界，就是「你能利用多少结构」。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 31.1　条件密度与尾概率</div>
<p>(a) 从 (31.1) 推出条件密度 (31.4)，并验证它对 $z_k$ 在整条实轴上的积分等于 1。(b) 推出 $e_{k-1}(z_{k-1},b_k;\theta)$ 与 $e'_{k-1}(z_{k-1},a_k;\theta)$。</p>
<details><summary>展开答案</summary>
<div><p>(a) 由 (31.1)，给定 $Z_{k-1}=z_{k-1}$，$Z_k\sqrt{\mathcal I_k}\sim N(z_{k-1}\sqrt{\mathcal I_{k-1}}+\theta\Delta_k,\Delta_k)$。对 $Z_k$ 的密度做变量替换 $u=z_k\sqrt{\mathcal I_k}$，得 $f_k=\sqrt{\mathcal I_k/\Delta_k}\,\phi((z_k\sqrt{\mathcal I_k}-z_{k-1}\sqrt{\mathcal I_{k-1}}-\theta\Delta_k)/\sqrt{\Delta_k})$。对 $z_k$ 积分：令 $u=(z_k\sqrt{\mathcal I_k}-m)/\sqrt{\Delta_k}$，$dz_k=\sqrt{\Delta_k/\mathcal I_k}du$，积分等于 $\int\phi(u)du=1$。</p>
<p>(b) $Z_k>b_k$ 等价于 $u>(b_k\sqrt{\mathcal I_k}-m)/\sqrt{\Delta_k}$，所以 $e=\Phi((m-b_k\sqrt{\mathcal I_k})/\sqrt{\Delta_k})$，其中 $m=z_{k-1}\sqrt{\mathcal I_{k-1}}+\theta\Delta_k$。$Z_k<a_k$ 的概率是 $\Phi((a_k\sqrt{\mathcal I_k}-m)/\sqrt{\Delta_k})$，所以 $e'=1-\Phi((m-a_k\sqrt{\mathcal I_k})/\sqrt{\Delta_k})$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 31.2　为什么 $\psi_k=\int g_{k-1}e$</div>
<p>从 (31.5) 出发，证明 $\psi_k=\int_{a_{k-1}}^{b_{k-1}}g_{k-1}(z_{k-1};\theta)e_{k-1}(z_{k-1},b_k;\theta)dz_{k-1}$。说明这里为什么不需要再对 $z_1,\ldots,z_{k-2}$ 积分。</p>
<details><summary>展开答案</summary>
<div><p>把 (31.5) 的最内层对 $z_k$ 积分解析完成，得到 $e_{k-1}$；剩下的 $k-1$ 重积分正好是 $g_{k-1}(z_{k-1};\theta)$ 的定义（对 $z_1,\ldots,z_{k-2}$ 的积分已经包含在 $g_{k-1}$ 里）。所以 $\psi_k=\int g_{k-1}e$。$g_{k-1}$ 已经是「到第 $k-1$ 次仍在继续」的亚密度，历史信息被压缩进它；再做一次一维积分即可。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 31.3　计算量</div>
<p>设 $K=20$，每层 $m=189$。比较 $h_k$ 递推的运算量 $m_1m_2+\cdots+m_{K-1}m_K$ 与「每维都取 $m$ 个点的 $K$ 重积分」$m^K$ 的量级。后者是前者的多少倍（用 $10$ 的幂表示）？</p>
<details><summary>展开答案</summary>
<div><p>递推约 $19\times189^2\approx6.8\times10^5$。$189^{20}\approx10^{45.5}$（因为 $\log_{10}189\approx2.276$，乘 20 得 45.5）。比值约 $10^{39.4}$。这就是「关于 $K$ 线性」与「关于 $K$ 指数」的差别：$K=20$ 时已经差了近 40 个数量级。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 31.4　网格点数与权重</div>
<p>(a) 验证 $r=16$ 时奇数号格点数为 $6r-1=95$，总格点数 $m=12r-3=189$，其中中心段 $[\mu-3,\mu+3]$ 内有 $4r+1=65$ 个奇数号点。中心段占多少比例？(b) 解释为什么 $\sum_j w_j$ 不等于 1，而 $\sum_j w_j\phi(z_j)$ 接近 1。</p>
<details><summary>展开答案</summary>
<div><p>(a) 中心段 $4r+1=65$，总奇数号点 $6r-1=95$，比例 $65/95=68.4\%$，约三分之二。(b) 权重近似的是 Lebesgue 测度 $\int dz$，不是概率测度；$\sum w_j$ 近似的是积分区间的总长度，随 $r$ 增大而增大（尾部铺得更远）。$\sum w_j\phi(z_j)$ 近似 $\int\phi(z)dz=1$，这才是概率归一化。若把 $\sum w_j$ 当成 1 来检查，会误以为网格错了。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 31.5　$K=2$ 的 Ⅰ 类错误</div>
<p>设 $K=2$，边界 $(a_1,b_1),(a_2,b_2)$。写出双侧 Ⅰ 类错误 $\Pr_0\{\text{拒绝}\}$ 的四个项，并说明为什么不能写成 $2\{1-\Phi(b_1)\}+2\{1-\Phi(b_2)\}$。</p>
<details><summary>展开答案</summary>
<div><p>$\Pr_0\{\text{拒绝}\}=\psi_1+\xi_1+\psi_2+\xi_2$，其中 $\psi_1=1-\Phi(b_1)$、$\xi_1=\Phi(a_1)$、$\psi_2=\int_{a_1}^{b_1}\phi(z)\Phi((z\sqrt{\mathcal I_1}-b_2\sqrt{\mathcal I_2})/\sqrt{\Delta_2})dz$、$\xi_2=\int_{a_1}^{b_1}\phi(z)(1-\Phi((z\sqrt{\mathcal I_1}-a_2\sqrt{\mathcal I_2})/\sqrt{\Delta_2}))dz$。不能把边际尾概率相加，因为第 2 次分析的边际尾概率包含了「第 1 次已经越界」的路径；这些路径在第 1 次就停止了，不应该再被算一次。$\psi_2,\xi_2$ 的积分限 $a_1<z<b_1$ 正是把已停止的路径排除掉。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 31.6　$C_{WT}$ 的单调性</div>
<p>证明：固定 $K,\Delta$，WT 双侧检验的 Ⅰ 类错误随 $c$ 增大而减小。由此说明为什么可以用一维二分搜索求 $C_{WT}$。</p>
<details><summary>展开答案</summary>
<div><p>对每条样本路径 $Z_1,\ldots,Z_K$，若 $c_1<c_2$，则 $c_1$ 下的边界在每个阶段都更窄（$|Z_k|\ge c_1 t_k^{\Delta-1/2}$ 比 $|Z_k|\ge c_2 t_k^{\Delta-1/2}$ 更容易发生）。因此 $\{\text{在 }c_1\text{ 下拒绝}\}\supseteq\{\text{在 }c_2\text{ 下拒绝}\}$，概率单调不增。严格单调来自边界连续、路径分布连续。于是 $\alpha(c)$ 单调，二分法可求 $\alpha(c)=\alpha$ 的根。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 31.7　$\mathcal I_{\max}$ 的单调性</div>
<p>固定边界形状（WT 的 $c$ 与 $\Delta$）与 $K$，证明功效随 $\mathcal I_{\max}$ 增大而增大。为什么这允许把样本量搜索与边界搜索分开？</p>
<details><summary>展开答案</summary>
<div><p>$\mathcal I_k=(k/K)\mathcal I_{\max}$，所以 $Z_k$ 的均值 $\theta\sqrt{\mathcal I_k}$ 随 $\mathcal I_{\max}$ 增大而增大；在 $\theta>0$ 时，整条路径向上漂移，越上界的概率单调增加（耦合：用同一组标准正态增量，增大均值只会让每条路径的 $Z_k$ 更大）。因此功效单调。边界搜索只依赖 $H_0$ 下的分布（与 $\mathcal I_{\max}$ 无关，因为 $Z_k$ 在 $H_0$ 下始终是标准正态），样本量搜索只依赖 $\theta=\delta$ 下的功效；两者可以分开。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 31.8　消耗边界的求根</div>
<p>写出用 (31.14) 求 $c_k$ 的步骤。证明左边随 $c_k$ 增大而减小，并写出 Newton 迭代所需的导数。</p>
<details><summary>展开答案</summary>
<div><p>步骤：已有 $c_1,\ldots,c_{k-1}$，算 $h_{k-1}(i;0)$ 与格点 $z_{k-1}(i)$；定义 $F(c)=\sum_i h_{k-1}(i)e_{k-1}(z_{k-1}(i),c;0)-\pi_k/2$；用 `uniroot` 或 Newton 求 $F(c)=0$。$e_{k-1}=\Phi((z\sqrt{\mathcal I_{k-1}}-c\sqrt{\mathcal I_k})/\sqrt{\Delta_k})$，对 $c$ 求导得 $-\sqrt{\mathcal I_k/\Delta_k}\phi(\cdot)=-f_k(z_{k-1},c;0)<0$，所以 $F$ 严格递减。Newton 迭代 $c\leftarrow c-F(c)/F'(c)$，其中 $F'(c)=-\sum_i h_{k-1}(i)f_k(z_{k-1}(i),c;0)$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 31.9　binding 与 non-binding 的顺序</div>
<p>说明 non-binding 无效边界的「两步法」：为什么算 $b_k$ 时要把 $a_1,\ldots,a_{k-1}$ 换成 $-\infty$，算 $a_k$ 时又要保留它们？如果反过来先算 $a_k$ 再算 $b_k$，会出什么问题？</p>
<details><summary>展开答案</summary>
<div><p>non-binding 的定义是：即使无效边界不存在，疗效边界的 Ⅰ 类错误仍被控制。所以算 $b_k$ 时必须在「没有无效边界」的版本下算，即把此前的 $a$ 全部设为 $-\infty$；否则 $b_k$ 会依赖无效边界，变成 binding 设计。算 $a_k$ 时，无效边界是实际执行的，必须保留此前的 $a$；否则 $a_k$ 会按「从未停过」的路径算，偏松或偏紧。反过来先算 $a_k$：$a_k$ 需要知道 $b_k$ 才能算 Ⅱ 类错误（因为 Ⅱ 类错误是在 $\theta=\delta$ 下、未越疗效边界的路径上定义的），而 $b_k$ 又需要 $a_k$ 来决定路径是否继续；循环依赖，无法顺序求解。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 31.10　单侧设计的二分</div>
<p>解释单侧消耗设计里 $a_K<b_K$ 与 $a_K>b_K$ 分别意味着什么。为什么目标 $a_K=b_K$ 是「恰好花完预算」？</p>
<details><summary>展开答案</summary>
<div><p>$a_K<b_K$：最后一次分析仍有非空继续域，说明 Ⅰ 类或 Ⅱ 类错误没有花完（预算有剩余），设计偏保守。$a_K>b_K$：边界交叉，继续域为空，说明预算超支（要求的错误概率无法同时达到）。$a_K=b_K$：最后一次分析恰好没有继续域，所有剩余路径都在最后一次作出决策，累计 Ⅰ 类与 Ⅱ 类错误恰好等于目标；这是唯一合法的边界。由于两种失败模式随 $\mathcal I_{\max}$ 单调切换，二分可找到交点。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 31.11　阶段式 P 值与朴素 P 值</div>
<p>设 $K=2$，在第 1 次分析越上界，$z^*=2.5$。写出阶段式 P 值，并与朴素 $1-\Phi(2.5)$ 比较。哪个更大？为什么？</p>
<details><summary>展开答案</summary>
<div><p>阶段式 $P=\psi_1(a_1,b_1;0)+\psi_2(a_1,b_1,a_2,z^*;0)$。第一项是 $1-\Phi(b_1)$，第二项是「第 1 次在继续域、第 2 次超过 $z^*$」的概率。朴素 $1-\Phi(2.5)=0.0062$。阶段式 P 值通常更大，因为它把「第 1 次就已经越界」的路径也算作「至少一样极端」；这些路径在朴素边际概率里没有单独计入，但在阶段式排序下确实比「第 2 次刚好 2.5」更极端。若 $z^*$ 远大于边界，两项都小，差异也小。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 31.12　置信区间的两个根</div>
<p>为什么 $\theta_L$ 解「上侧 P 值 $=\alpha/2$」，$\theta_U$ 解「下侧 P 值 $=\alpha/2$」？如果把两个尾搞反，得到的区间会怎样？</p>
<details><summary>展开答案</summary>
<div><p>$\theta_L$ 是使观测到的上侧结果「刚好不再显著」的参数值：在 $\theta$ 很小时，观测到的 $z^*$ 显得很大，上侧 P 值小；随着 $\theta$ 增大，上侧 P 值增大，达到 $\alpha/2$ 时就是下界。$\theta_U$ 对称：在 $\theta$ 很大时，观测到的 $z^*$ 显得很小，下侧 P 值小；随着 $\theta$ 减小，下侧 P 值增大，达到 $\alpha/2$ 时就是上界。搞反会把「上侧尾」与「下侧尾」对调，得到的两个根通常不满足 $\theta_L<\theta_U$，或者区间覆盖错误的参数区域。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 31.13　似然比重加权</div>
<p>证明 (31.13)：$g_k(z_k;\theta_2)=g_k(z_k;\theta_1)l(z_k,\mathcal I_k;\theta_2,\theta_1)$，其中 $l$ 如正文所示。说明为什么 $\theta_2$ 离 $\theta_1$ 很远时，共享格点的精度会下降。</p>
<details><summary>展开答案</summary>
<div><p>对 $k$ 归纳。$k=1$：$f_1(z;\theta_2)/f_1(z;\theta_1)=\exp\{(\theta_2-\theta_1)z\sqrt{\mathcal I_1}-(\theta_2^2-\theta_1^2)\mathcal I_1/2\}=l$。若 $g_{k-1}(\theta_2)=g_{k-1}(\theta_1)l_{k-1}$，则 $g_k(\theta_2)=\int g_{k-1}(\theta_2)f_k(\theta_2)=\int g_{k-1}(\theta_1)l_{k-1}f_k(\theta_2)$；而 $l_{k-1}f_k(\theta_2)=l_k f_k(\theta_1)$（把两个正态密度的指数合并），所以 $g_k(\theta_2)=l_k\int g_{k-1}(\theta_1)f_k(\theta_1)=l_k g_k(\theta_1)$。精度下降是因为格点按 $\theta_1$ 的均值布置；$\theta_2$ 的均值偏移后，同样的格点在 $\theta_2$ 下可能落在密度很低的区域，Simpson 的误差变大。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 31.14　动态规划的边界方程</div>
<p>写出 $\beta^{(K-1)}(z)$ 的表达式，并解释为什么边界由 $\beta^{(k)}(b_k)=\gamma^{(k)}(b_k)=\pi^{(k)}(0\mid z_k)d_1$ 确定。</p>
<details><summary>展开答案</summary>
<div><p>$\beta^{(K-1)}(z)=(\mathcal I_K-\mathcal I_{K-1})\pi^{(K-1)}(\delta/2\mid z)+\int\gamma^{(K)}(z_K)dF^{(K)}(z_K\mid z)$。在 $z=b_k$ 处，「继续」的期望损失 $\beta^{(k)}$ 与「停止并选 $D_1$」的损失 $\gamma^{(k)}=\pi^{(k)}(0\mid z)d_1$ 相等；$z>b_k$ 时停止更便宜（$\beta>\gamma$），$z<b_k$ 时继续更便宜。所以 $b_k$ 是继续与停止的无差异点。$a_k$ 同理，对应 $D_0$ 的损失 $\pi^{(k)}(\delta\mid z)d_2$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 31.15　$t$ 检验与 MAMS 的代价</div>
<p>(a) 验证 $T_{2,k+1}$ 条件分布中的自由度相加：$T_{2k}\sim\chi^2_{\nu_k}$，加上一个 $\chi^2_1$（平方项）与 $\chi^2_{\nu_{k+1}-\nu_k-1}$，总数是多少？(b) $J=4$、$K=3$、$m=100$，比较 $m^{2J}$ 与 $m^{K+2}$ 的量级，并说明 Magirr 条件化利用了什么独立性。</p>
<details><summary>展开答案</summary>
<div><p>(a) $\nu_k+1+(\nu_{k+1}-\nu_k-1)=\nu_{k+1}$，正好是 $T_{2,k+1}$ 的自由度。(b) $m^{2J}=100^8=10^{16}$；$m^{K+2}=100^5=10^{10}$；差 $10^6$。Magirr 利用「给定对照臂数据，各治疗臂的估计序列相互独立」：先对对照臂做 $K$ 重积分（$m^K$），再对每个治疗单独做条件计算（每治疗 $m^2$），总量 $m^{K+2}$，与 $J$ 无关。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 典范联合分布 | canonical joint distribution | $Z_k\sim N(\theta\sqrt{\mathcal I_k},1)$，增量独立 |
| 信息量 | information level | $\mathcal I_k$；$Z_k$ 的方差为 1，均值为 $\theta\sqrt{\mathcal I_k}$ |
| 信息增量 | information increment | $\Delta_k=\mathcal I_k-\mathcal I_{k-1}$ |
| 条件密度 | conditional density | $f_k(z_{k-1},z_k;\theta)$ |
| 次密度 | sub-density | $g_k$；积分小于 1，因早期停止 |
| 继续域 | continuation region | $(a_k,b_k)$ |
| 首次越界概率 | first-crossing probability | $\psi_k$（上界）与 $\xi_k$（下界） |
| 数值积分 | numerical integration / quadrature | 用加权和近似积分 |
| 求积法则 | quadrature rule | 格点与权重的集合 |
| Simpson 法则 | Simpson's rule | 二阶多项式插值的复合积分 |
| 格点 | grid point | $z_j(i_j)$ |
| 权重 | weight | $w_j(i_j)$ |
| 非等距网格 | non-equidistant grid | 中间密、尾部疏 |
| 误差消耗函数 | error spending function | $f(t)$ 或 $\alpha^*(t)$ |
| 累计错误 | cumulative error | 到某次分析为止花掉的 Ⅰ/Ⅱ 类错误 |
| 约束性无效边界 | binding futility boundary | 越过即停止，且影响 Ⅰ 类错误 |
| 非约束性无效边界 | non-binding futility boundary | 即使移除也不影响 Ⅰ 类错误控制 |
| 疗效边界 | efficacy boundary | $b_k$ |
| 无效边界 | futility boundary | $a_k$ |
| 阶段式排序 | stage-wise ordering | 先按停止阶段、再按 $Z$ 排序 |
| P 值 | P-value | 在指定排序下，至少与观测一样极端的概率 |
| 重复置信区间 | repeated confidence interval | 第 10 讲的 RCI；本章指停止后的阶段式 CI |
| 最大似然估计 | maximum likelihood estimate (MLE) | $\hat\theta=Z_T/\sqrt{\mathcal I_T}$ |
| 偏倚 | bias | $E_\theta(\hat\theta)-\theta$ |
| 偏差校正估计 | bias-adjusted estimator | 解 $\theta=\hat\theta-\text{bias}(\theta)$ |
| 似然比 | likelihood ratio | $l(z,\mathcal I;\theta_2,\theta_1)$ |
| 动态规划 | dynamic programming | 从后往前递推最优决策 |
| 后验分布 | posterior distribution | $\pi^{(k)}(\theta\mid z_k)$ |
| 边界方程 | boundary equation | $\beta^{(k)}(b_k)=\gamma^{(k)}(b_k)$ |
| 成组序贯 $t$ 检验 | group sequential t-test | 状态为 $(T_1,T_2)$ 的 Markov 链 |
| 多组多阶段试验 | multi-arm multi-stage (MAMS) trial | $J$ 个治疗对 1 个对照 |
| 拟 Monte Carlo | quasi-Monte Carlo | 低差异序列代替随机抽样 |

---

## 易错点

- **把 $\psi_k$ 当成边际尾概率。** $\psi_k$ 要求前 $k-1$ 次都在继续域内；直接用 $1-\Phi(b_k-\theta\sqrt{\mathcal I_k})$ 会把已停止的路径重复计算。
- **把 $\xi_k$ 的符号搞反。** $\xi_k$ 是越下界（$Z_k<a_k$），不是「没有越上界」。
- **在 $h_1$ 上再乘尾概率。** 首阶段的 $\psi_1$ 是 $1-\Phi(b_1-\theta\sqrt{\mathcal I_1})$，不是 $\sum_i h_1(i)\times\Pr\{Z_1>b_1\}$；$h_1$ 已经被继续域截断。这个错误会让首阶段概率少算约 \(4\%\)（本讲开发时实际遇到）。
- **网格中心放在 0。** 网格必须围绕 $\theta\sqrt{\mathcal I_j}$，不是 0；否则 $\theta$ 远离 0 时尾部覆盖不足。
- **只看 $\sum w_j$ 判断精度。** 权重近似 Lebesgue 测度，$\sum w_j$ 随 $r$ 增大；要检查 $\sum w_j\phi(z_j)$。
- **$r$ 太小又遇到小信息增量。** 若 $(\mathcal I_j-\mathcal I_{j-1})/\mathcal I_j<0.01$，条件密度很窄，需增大 $r$。
- **把 \(h_k\) 当成概率。** $h_k$ 已乘权重，求和才是概率；$g_k\approx h_k/w_k$。
- **忘记最后阶段的继续域。** 算 $E(\hat\theta)$ 时，第 \(K\) 次要加上 $g_K$ 在 $(a_K,b_K)$ 内的质量；否则偏差被低估（本讲开发时从 0.0903 掉到 0.0637）。
- **把消耗边界当成经典边界。** OBF 消耗边界在等距时是 $(4.38,3.10,2.55,2.25,2.06)$，不是经典 $(4.56,3.23,2.63,2.28,2.04)$；两者都控制 $\alpha$，但不是同一条曲线。
- **不等距时硬套经典边界。** 本讲例子中 Ⅰ 类错误只有 \(0.0475\)，保守但不是设计目标。
- **双侧消耗的 $\pi_k/2$ 漏掉。** $\pi_k$ 是双侧错误，单侧尾概率是 $\pi_k/2$；漏掉会多花一倍。
- **non-binding 先算 $a_k$。** 必须先算 $b_k$（假设无无效边界），再算 $a_k$；反过来会循环依赖。
- **单侧设计二分方向搞反。** $\mathcal I_{\max}$ 太低 → $a_K<b_K$；太高 → $a_K>b_K$；目标是 $a_K=b_K$。
- **P 值用边界而不是观测值。** 阶段式 P 值的最后一项要把上边界换成 $z^*$；用 $b_{k^*}$ 会得到「刚好越界」的 P 值，不是观测的 P 值。
- **CI 的两个尾搞反。** $\theta_L$ 解上侧 P，$\theta_U$ 解下侧 P；反了会得到倒置区间。
- **重加权时重新造格点。** 重加权的意义就是共用 $\theta_1$ 的格点；每个 $\theta_2$ 重新造格点就失去了省计算的意义。
- **重加权外推太远。** $\theta_2$ 离 $\theta_1$ 很远时，共享格点在 $\theta_2$ 下不够密；需增大 $r$ 或重新造格点。
- **DP 边界方程用先验而不是后验。** $\gamma^{(k)}$ 与 $\beta^{(k)}$ 都基于后验 $\pi^{(k)}(\theta\mid z_k)$，不是先验。
- **$t$ 检验自由度为零。** 若 $\nu_{k+1}-\nu_k-1=0$，条件 $\chi^2$ 退化；需保证每次增加至少两个自由度。
- **MAMS 直接做 $J$ 维联合积分。** 计算量 $m^{2J}$ 在 $J=3$ 就很大；应利用条件独立做 $m^{K+2}$ 或拟 Monte Carlo。

---

## 原书问题记录

| 编号 | 位置 | 问题 | 本讲处理 |
|---:|---|---|---|
| 147 | 原书 §31.2（印刷页 565） | 写「approximate the integral of a function $q(z)$ from $u$ to $l$」，但积分号是 $\int_u^l$；按上下文应是「从 $l$ 到 $u$」（下限 $l$、上限 $u$），或把「from $u$ to $l$」改成「from $l$ to $u$」 | 第 31 讲统一写 $\int_u^l q(z)dz$，并在正文按「下限 $u$、上限 $l$」解释；不把文字顺序当作数学顺序 |
| 148 | 原书 §31.6.3（印刷页 577） | 说跟踪的是 $J$ 维向量 $(\hat\theta_1^{(k)},\ldots,\hat\theta_J^{(k)})$，但计算量写成 $m^{2J}$；若状态只有 $J$ 个均值，应为 $m^J$。$m^{2J}$ 对应每个治疗另带方差/尺度参数的 $2J$ 维状态 | 第 31 讲在 §31.6.2–§31.6.3 明确区分：已知方差只跟踪均值时是 $m^J$，$t$ 检验的 $(T_1,T_2)$ 状态才是 $m^{2J}$；引用原书 $m^{2J}$ 时说明其状态口径 |
| 149 | 原书 §31.6.2（印刷页 576） | $T_{2,k+1}$ 的条件分布含 $\chi^2_{\nu_{k+1}-\nu_k-1}$，但没有说明 $\nu_{k+1}-\nu_k-1>0$；若每次分析只增加一个自由度，这一项退化为 $\chi^2_0$，条件分布不成立 | 第 31 讲补上「需 $\nu_{k+1}-\nu_k\ge2$」的条件，并说明奇数自由度时 $\chi^2$ 密度在 0 处的奇异性 |
| 150 | 译本 `chapter42.html`（印刷页 563–574） | 页首把 PDF 物理页 588–599 标成「原书第 588–599 页」；§31.2–§31.6 的大量公式只剩「以及」「其中」等占位，条件密度、$h_k$ 递推、消耗边界、P 值/CI 公式均缺失 | 第 31 讲以英文 PDF 印刷页 563–577 逐段核对，公式按原书重建；译本只用于中文措辞与术语 |
| 151 | 译本 `chapter42.html`（印刷页 575–577） | 译本到印刷页 575 为止，缺 §31.6.2 其他响应分布、§31.6.3 MAMS 计算与本章收尾（印刷页 576–577） | 第 31 讲回英文 PDF 印刷页 576–577（PDF 601–602）补读，§31.6.2–§31.6.3 按英文写入 |

正文中的印刷错误、公式排版问题与译本缺口从第 1 讲开始逐条记录，不替原书修正。

---

## 复现记录

- **脚本**：`code/chapter-31.R`；R 4.6.0；2026-11-05 实际运行，约 **0.55 秒**；依赖 base R 与 `jsonlite`（导出 JSON）。
- **环境**：macOS Darwin 27.0.0；R 4.6.0。未使用商业成组序贯软件（East、ADDPLAN、SAS SEQDESIGN）；本章算法为自写实现。
- **网格**：$r=4/8/16/32$ 的 $m=45/93/189/381$；$\int\phi$ 为 $1.00009551/1.00000583/1.00000036/1.00000002$。
- **Pocock**：$c=2.4132$、$\mathcal I_{\max}=1.207\mathcal I_f=12.6824$；Ⅰ 类 $0.049997$、功效 $0.900095$、$E(\mathcal I_T\mid0)=12.3686$、$E(\mathcal I_T\mid1)=7.1978$；$\psi_k(0)=0.007907,0.005856,0.004509,0.003655,0.003072$。
- **OBF**：边界 $(4.5617,3.2258,2.6340,2.2807,2.0401)$、$\mathcal I_{\max}=1.026\mathcal I_f=10.7806$；Ⅰ 类 $0.050000$、功效 $0.899863$、$E(\mathcal I_T\mid0)=10.7035$、$E(\mathcal I_T\mid1)=7.8809$；$\psi_k(0)=0.000003,0.000627,0.003819,0.008347,0.012205$。
- **收敛性**：Pocock $r=8/16/32$ 的 Ⅰ 类 $0.04999711/0.04999701/0.04999700$，功效 $0.90009820/0.90009539/0.90009520$。
- **WT 常数**：$K=2,3,5,10$ 与 $\Delta=0,0.25,0.5$ 的 12 个值见表 31.3；与第 2 章表一致到四位小数。
- **消耗边界**：等距 OBF $(4.3826,3.0997,2.5534,2.2539,2.0635)$，Ⅰ 类 $0.049999$；等距 Pocock $(2.4380,2.4268,2.4102,2.3966,2.3860)$，Ⅰ 类 $0.050000$；不等距 OBF $(3.0990,2.6730,2.4063,2.2232,2.0891)$，Ⅰ 类 $0.049998$；不等距 Pocock $(2.2239,2.4011,2.4159,2.4143,2.4093)$，Ⅰ 类 $0.050000$；经典 OBF 硬套不等距 Ⅰ 类 $0.047506$。
- **停止后推断**：$k^*=3,z^*=2.8$ 时，阶段式上侧 P $=0.002851$；MLE $=1.1009$；bias(MLE) $=0.0984$；偏差校正 $=1.0059$；95% CI $(0.3201,1.8677)$。
- **重加权**：$\theta_1=0/0.5/1$ 时最大差 $2.72\times10^{-6}/1.69\times10^{-6}/7.02\times10^{-7}$。
- **开发期交叉核对**：用 50 万次模拟（种子 20261105）核对 Pocock 设计 $\theta=1$ 的功效为 $0.9007$，与数值积分 $0.9001$ 一致；该模拟未写入正式脚本。
- **未复现**：原书没有给出本章的数值表，无法逐格对照；Pocock/OBF 经典边界引自第 2 章，本讲只复算其 Ⅰ 类与功效，不声称复现第 2 章全部表。动态规划最优设计（§31.6.1）只实现算法描述，未重跑 Eales–Jennison/Barber–Jennison 的完整设计。$t$ 检验与 MAMS 的条件分布只做公式核对，未做全数值实现。
- **导出**：`data/ch31-wt.csv`、`data/ch31-boundaries.csv`、`data/ch31-reweight.csv`；`assets/ch31-data.js`。

---

## 复习清单

- [ ] 我能写出典范分布 (31.1) 与条件密度 (31.4)，并解释 $f_k$ 为什么只依赖 $z_{k-1}$。
- [ ] 我能区分 $\psi_k$、$\xi_k$ 与边际尾概率，并说明为什么不能把边际尾概率直接相加。
- [ ] 我能从 (31.5) 推出 $e_{k-1}$ 与 $e'_{k-1}$。
- [ ] 我能写出 $g_k$ 与 $h_k$ 的递推，并说明计算量为什么是 $O(Km^2)$。
- [ ] 我能构造 $r=16$ 的网格，说出中心段与尾部各有多少点。
- [ ] 我能写出 Simpson 权重 (31.10)，并解释为什么 $\sum w_j\ne1$。
- [ ] 我能说明 $r=16$ 的精度量级，以及什么时候需要增大 $r$。
- [ ] 我能用 $\psi_k,\xi_k$ 写出双侧 Ⅰ 类 (31.11)、功效 (31.12) 与期望信息量。
- [ ] 我能解释 Pocock 与 OBF 的 $\psi_k$ 分布差异，以及它对期望样本量的影响。
- [ ] 我能用一维搜索求 $C_{WT}$，并说明 Ⅰ 类错误为什么随 $c$ 单调下降。
- [ ] 我能说明为什么 $\mathcal I_{\max}$ 搜索可以与边界搜索分开。
- [ ] 我能写出双侧消耗边界的求根方程 (31.14) 与 Newton 导数。
- [ ] 我能区分 binding 与 non-binding 无效边界的实施顺序。
- [ ] 我能解释单侧消耗设计为什么用 $a_K=b_K$ 二分。
- [ ] 我能写出 MLE 偏倚的积分 (31.15)，并说明最后阶段为什么要加继续域。
- [ ] 我能写出阶段式 P 值，并解释它与朴素 P 值的差别。
- [ ] 我能用两个尾的 P 值反演置信区间。
- [ ] 我能证明似然比恒等式 (31.13)，并说明重加权的精度限制。
- [ ] 我能写出动态规划的 $\beta^{(k)}$ 递推与边界方程。
- [ ] 我能说明 $t$ 检验的 $(T_1,T_2)$ 状态与条件分布，以及自由度条件。
- [ ] 我能解释 $m^{2d}$ 与 $m^d$ 的区别，以及 $t$ 检验为什么是 $2d$ 维。
- [ ] 我能说明 MAMS 的 $m^{2J}$、Magirr 的 $m^{K+2}$ 与拟 Monte Carlo 的线性计算量。
- [ ] 我能复述「不等距信息下经典边界保守」的数值证据。
- [ ] 我能解释为什么偏差校正估计要解不动点方程。
- [ ] 我能把本章算法与第 3、8、9、12、15、21 讲的公式对应起来。

> **课程回顾**：这是全书最后一章。第 1–30 讲的边界、消耗、停止后推断与自适应设计，最终都落在本章的「网格 + 递推 + 求根」上。若你只记住一件事，记住这个：**成组序贯的计算不是把 $K$ 重积分硬算，而是把历史压缩进一个一维的次密度 $g_k$，逐层向前推。** 回到[目录](index.html)可以按三条学习路径复习。
