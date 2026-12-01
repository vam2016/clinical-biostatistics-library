# 第 14 章　延迟观测下的成组序贯检验

> 期中分析说“有效，停止入组”。可是还有 16 名患者已经吃了四周药，血样还没回来。把他们的数据扔掉，等于浪费已经付出的信息；把他们的数据直接塞进最终分析，又可能把当初支持有效的证据稀释掉。这一章的作者说：别在事后补救，设计时就把他们算进去。

> 本章对应原书印刷页 274–284（PDF 物理页 299–309，译本 `chapter25.html`）。

## 学习目标

读完这一讲，你应该能够：

1. 定义“管线”（pipeline）受试者，说明固定随访、数据清理与事件裁定为什么都会产生管线数据。
2. 写出 $K$ 阶段延迟应答成组序贯检验（DRGST）的停止规则 (14.1)，并写出 $K=2$ 的特例 (14.2)。
3. 区分期中分析的信息量 $\mathcal I_k$ 与决策分析的信息量 $\tilde{\mathcal I}_k$，说明为什么同一个设计里有“两套时间轴”。
4. 证明典型联合分布对每条可能的样本路径序列成立，但**不以“在某个分析点停止”为条件**；并用它写出 Ⅰ 类错误与功效的积分。
5. 解释三个临界值 $a_k,b_k,c_k$ 只有两个约束、因而有一个自由度；比较方法 1、2、3 的取舍。
6. 写出累积错误消耗约束 (T14.3)–(T14.5)，说明为什么 $c_k$ 常被固定为 $\Phi^{-1}(1-\alpha)$。
7. 由入组速度、随访延迟与分析时点算出 $\mathcal I_k,\tilde{\mathcal I}_k$，复算高胆固醇血症试验的 $3.5,5.5,6.75,8.75,12.0$。
8. 复现 $\rho=1.219$ 下的边界 $(-0.380,2.362)$、$(0.682,2.222)$、$c_3=2.049$，并用模拟验证 Ⅰ 类错误约 $0.025$、功效约 $0.9$。
9. 解释为什么延迟应答设计的期望样本量节省只有即时应答设计的约一半，并读懂图 14.4–14.5。
10. 说明短期终点如何通过相关系数 $\tau$ 提高期中信息量，以及为什么 $|\tau|$ 大、测量早、覆盖比例高时最有效。
11. 区分“延迟应答”与“延迟疗效”、“管线数据”与“超额入组”，并说清 P 值、置信区间与非约束性无效边界在本章的处理。

## 先修检查

- **典型联合分布**（第 3 讲）：$Z_k\sim N(\theta\sqrt{\mathcal I_k},1)$，$\operatorname{Cov}(Z_j,Z_k)=\sqrt{\mathcal I_j/\mathcal I_k}$（$j\le k$）。本章的每一个概率都是在这个分布下对样本路径积分。
- **错误消耗**（第 8 讲）：$f(t)$ 与 $g(t)$ 如何把 Ⅰ、Ⅱ 类错误分摊到各次分析；$t=\mathcal I_k/\mathcal I_{\max}$ 的含义。
- **条件正态**：若 $(Z,\tilde Z)$ 联合正态、相关系数 $\rho$，则 $\tilde Z\mid Z=z$ 的均值是 $\mu_{\tilde Z}+\rho(\sigma_{\tilde Z}/\sigma_Z)(z-\mu_Z)$，方差是 $(1-\rho^2)\sigma_{\tilde Z}^2$。本章反复用它。
- **布朗运动与信息时间**（第 2、3 讲）：$B(t)=Z_k\sqrt{t_k}$，$t_k=\mathcal I_k/\mathcal I_{\max}$；独立增量。
- **期望样本量与模拟**（第 2、12 讲）：$E_\theta(N)$、对 $\theta$ 的先验平均、用 Monte Carlo 检查积分。

缺哪一条，先补哪一条；本章不重复典型联合分布的推导。

---

## 14.1 管线问题

### 14.1.1 什么叫“在管线里”

设主要终点在治疗开始后 $\Delta T$ 才被测量。期中分析发生在日历时间 $T_k$。此时有两类受试者：

- **已观测**：入组时间不晚于 $T_k-\Delta T$，终点已经拿到。
- **在管线里**：入组时间在 $T_k-\Delta T$ 与 $T_k$ 之间，已经接受治疗，但终点还没到。

若入组速度是每周 $r$ 人，管线人数约为 $m=r\Delta T$。原书的例子是 $r=4$/周、$\Delta T=4$ 周，所以每次期中分析都有 $m=16$ 名管线受试者。

管线数据不只出现在“固定随访四周”的设计里。至少有三类来源：

| 来源 | 机制 | 期中分析时的状态 |
|---|---|---|
| 固定随访 | 主要终点在治疗后第 4 周测量 | 已入组、未满 4 周 |
| 数据清理 | 病例报告表已收， Query 未关闭 | 已测量、未锁定 |
| 事件裁定 | 终点需外部裁定委员会判定 | 事件已发生、未裁定 |

在以事件发生时间为终点的研究中，右删失几乎不可避免；若在期中分析提前停止，通常会同时停止随访。但管线数据仍可能存在：数据锁定后到分析前又发生了事件，或者有潜在事件等待裁定。监管方可能期望最终分析纳入这些数据。此时还要注意两件事：管线中的**事件数**不确定，纳入之后最终信息量也不确定。

### 14.1.2 两个诱惑：扔掉，或者硬塞

面对管线数据，最自然的两种做法都不好。

**做法一：扔掉。** 只分析期中分析时已经观测到的数据，把管线受试者当作不存在。这保住了 Ⅰ 类错误，但浪费了已经入组、已经治疗的患者所携带的信息。尤其在延迟较长、管线比例较高时，浪费很大。

**做法二：硬塞。** 期中分析按 $Z_k$ 停止，然后把管线数据加到最终分析里，用同一个临界值（例如 $1.96$）重新判断。问题是：这个“最终判断”是**第二次看数据**，而停止规则当初只对 $Z_k$ 校准过。多看一次， Ⅰ 类错误就会上升；而且上升的幅度取决于管线数据与 $Z_k$ 的相关性。

原书回顾了几种早期补救方法：

- **Whitehead (1992) 的删除法**：计算最终边界时忽略“试验停止的那次分析”，并假定最终分析时管线数据已观测。Sooriyarachchi et al. (2003) 发现它对 Ⅰ 类错误偏保守；管线数据不多时，功效反而低于“完全忽略额外数据”的成组序贯检验；管线数据较多时，功效确有提高，但幅度很小。
- **Hall & Ding (2008)**：把最终数据分成“停止决策之前”与“之后”两部分，再用 Bauer & Köhne (1994) 的组合检验合并。管线人数适中时，它的功效损失比删除法更大。

这些方法的共同点是：停止规则在制定时**没有考虑**管线受试者会提供额外数据；等数据出现了，再想办法补救。Hampson & Jennison (2013) 的做法相反：在设计时就预料到管线受试者的存在，把“停止入组”和“是否拒绝 $H_0$”拆成两个不同的决策点。

### 14.1.3 为什么“证据变弱”不一定是坏事

假设期中分析 1 的 $Z_1=2.4$，已经越过功效边界，试验停止入组。管线数据回来之后，$\tilde Z_1$ 可能只有 $1.9$，低于 $1.96$。看上去，“额外数据削弱了证据”。但在典型联合分布下，这是**回归到均值**，不是治疗无效。

取 $\mathcal I_1=3.5$、$\tilde{\mathcal I}_1=5.5$，相关系数

$$
\rho=\sqrt{\mathcal I_1/\tilde{\mathcal I}_1}=\sqrt{3.5/5.5}=0.798.
$$

在 $\theta=0$ 下，给定 $Z_1=2.4$，

$$
\tilde Z_1\mid Z_1=2.4\ \sim\ N(0.798\times 2.4,\ 1-0.798^2)
=N(1.915,\ 0.603^2).
$$

于是

$$
\Pr(\tilde Z_1<1.96\mid Z_1=2.4)=\Phi\!\left(\frac{1.96-1.915}{0.603}\right)=\Phi(0.075)\approx 0.53.
$$

也就是说，**在真实疗效为零时**，一个刚好越过功效边界的期中结果，有大约一半的概率在管线数据回来后“失去显著性”。这不是管线数据在“反对”治疗，而是 $Z_1=2.4$ 本身是一个被选择出来的极端值；$\tilde Z_1$ 多包含了 16 个人的信息，自然向真实值回退。设计要做的，不是把管线数据扔掉来保住显著性，而是事先规定：$\tilde Z_1$ 要多大，才足以在决策分析中拒绝 $H_0$。

> **作者观点：** 管线数据应当被纳入设计，而不是事后补救。停止边界决定“何时停止入组”，决策边界决定“看到管线数据后是否拒绝”。两者分开，才能既利用信息又控制错误率。

> **教学补充：** 上面的 $0.53$ 是“给定 $Z_1=2.4$”的条件概率，不是设计的 Ⅰ 类错误。设计的 Ⅰ 类错误要对所有可能停止的 $Z_1$ 积分，并且只计算“停止且最终拒绝”的路径。14.2 节给出这个积分。

---

## 14.2 延迟应答成组序贯检验

### 14.2.1 两套信息量：期中与决策

在 $K$ 阶段试验中，期中分析 $k=1,\ldots,K-1$ 处有估计 $\hat\theta^{(k)}$ 与信息量 $\mathcal I_k$。若入组在期中分析 $k$ 停止，试验并不立刻结束：还要等管线受试者的终点回来，做**决策分析** $k$。此时 $\theta$ 的估计记作 $\tilde\theta^{(k)}$，信息量记作 $\tilde{\mathcal I}_k$。

若一直不停，到达最终分析 $K$，假定所有入组患者的终点都已获得，最终估计为 $\tilde\theta^{(K)}$，信息量为 $\tilde{\mathcal I}_K$。

定义

$$
Z_k=\hat\theta^{(k)}\sqrt{\mathcal I_k},\quad k=1,\ldots,K-1,
\qquad
\tilde Z_k=\tilde\theta^{(k)}\sqrt{\tilde{\mathcal I}_k},\quad k=1,\ldots,K.
$$

注意两套信息量的关系：$\mathcal I_k$ 是期中分析时**已观测终点**的信息量，$\tilde{\mathcal I}_k$ 是决策分析时**已观测终点加管线终点**的信息量。因为管线受试者已经入组，$\tilde{\mathcal I}_k>\mathcal I_k$；但 $\tilde{\mathcal I}_k$ 不是“再入组”带来的，而是“等出来”的。

> **译本提示：** 译本在 14.2 节有一处把 $\tilde{\mathcal I}_k$ 写成了 $\tilde{\mathcal Z}_k$。英文原书是 information level $\tilde I_k$；下标 $k$ 的信息量不带上标波浪号，带波浪号的是估计 $\tilde\theta^{(k)}$ 与统计量 $\tilde Z_k$。读的时候以英文为准。

### 14.2.2 停止规则 (14.1)

对单侧检验 $H_0:\theta\le0$ 对 $\theta>0$，$K\ge3$ 时的规则是：

<table>
<caption>规则 (14.1)：$K$ 阶段单侧延迟应答成组序贯检验</caption>
<thead><tr><th>时点</th><th>条件</th><th>行动</th></tr></thead>
<tbody>
<tr><td rowspan="2">期中分析 $k=1,\ldots,K-2$</td><td>$Z_k\le a_k$ 或 $Z_k\ge b_k$</td><td>停止入组，进入决策分析 $k$</td></tr>
<tr><td>否则</td><td>继续入组，进入期中分析 $k+1$</td></tr>
<tr><td rowspan="2">期中分析 $K-1$</td><td>$Z_{K-1}\le a_{K-1}$ 或 $Z_{K-1}\ge b_{K-1}$</td><td>停止入组，进入决策分析 $K-1$</td></tr>
<tr><td>否则</td><td>继续入组，进入决策分析 $K$</td></tr>
<tr><td rowspan="2">决策分析 $k=1,\ldots,K$</td><td>$\tilde Z_k\ge c_k$</td><td>拒绝 $H_0$</td></tr>
<tr><td>$\tilde Z_k<c_k$</td><td>接受 $H_0$</td></tr>
</tbody>
</table>

这里有三个关键点。

1. **停止边界 $(a_k,b_k)$ 作用在 $Z_k$ 上**，决定的是“还要不要继续入组”。它不管管线数据，因为期中分析时管线终点还没观测到。
2. **决策边界 $c_k$ 作用在 $\tilde Z_k$ 上**，决定的是“拒绝还是接受”。它才是最终推断。
3. **同一个 $k$ 有两次“看”**：期中看 $Z_k$ 决定停不停，决策看 $\tilde Z_k$ 决定收不收。两次看的是高度相关的统计量， Ⅰ 类错误必须按两次看联合计算。

当 $K=2$ 时，只有一个期中分析，规则简化为 (14.2)：

<table>
<caption>规则 (14.2)：$K=2$ 的特例</caption>
<thead><tr><th>时点</th><th>条件</th><th>行动</th></tr></thead>
<tbody>
<tr><td rowspan="2">分析 1</td><td>$Z_1\le a_1$ 或 $Z_1\ge b_1$</td><td>停止入组，进入决策分析 1</td></tr>
<tr><td>否则</td><td>继续入组，进入决策分析 2</td></tr>
<tr><td rowspan="2">决策分析 $k=1$ 或 $2$</td><td>$\tilde Z_k\ge c_k$</td><td>拒绝 $H_0$</td></tr>
<tr><td>$\tilde Z_k<c_k$</td><td>接受 $H_0$</td></tr>
</tbody>
</table>

作者明确假定：**入组一旦停止，就不能重新启动**。对大型多中心试验，这是现实的：参研机构在试验看似结束后往往会退出，再把他们重新动员起来入组更多患者并不容易。若允许重启，设计可以更复杂，Schüürhuis、Konietschke & Kunz (2024) 给出了方法；本章不展开。

### 14.2.3 典型联合分布按“列”成立

随着研究推进，估计 $\tilde\theta^{(k)}$（$k=1,\ldots,K$）中至多只有一个会被观测并分析。可能的样本路径是：

$$
\{\hat\theta^{(1)},\ldots,\hat\theta^{(k)},\tilde\theta^{(k)}\},\ k=1,\ldots,K-1,
\qquad
\{\hat\theta^{(1)},\ldots,\hat\theta^{(K-1)},\tilde\theta^{(K)}\}.
$$

一般理论说：**每一条这样的序列**都服从典型联合分布。例如在路径“停在 $k$”上，

$$
\operatorname{Cov}(\hat\theta^{(j)},\tilde\theta^{(k)})=\operatorname{Var}(\tilde\theta^{(k)})=\tilde{\mathcal I}_k^{-1},
\quad j\le k,
$$

等价地，

$$
\operatorname{Cov}(Z_j,\tilde Z_k)=\sqrt{\mathcal I_j/\tilde{\mathcal I}_k},
\quad j\le k.
$$

特别地，给定 $Z_k=z$，

$$
\tilde Z_k\mid Z_k=z\ \sim\ N\!\left(
\theta\sqrt{\tilde{\mathcal I}_k}
+\sqrt{\frac{\mathcal I_k}{\tilde{\mathcal I}_k}}\,(z-\theta\sqrt{\mathcal I_k}),
\ 1-\frac{\mathcal I_k}{\tilde{\mathcal I}_k}
\right). \tag{T14.1}
$$

这句话有一个极容易被误读的限定：**具有典型形式的是每条序列的无条件分布，不是“在某个分析点停止”的条件分布。**

为什么？因为“停在 $k$”这个事件本身是对 $Z_1,\ldots,Z_k$ 的选择。给定“停在 $k$”，$Z_k$ 的分布不再是以 $\theta\sqrt{\mathcal I_k}$ 为中心的正态，而是被截断在停止区域里的分布。若你用条件分布去算 Ⅰ 类错误，会得到一个既不是设计名义值、也不是实际运营特性的数。正确的做法是：在**无条件**的联合分布下，对“继续到 $k-1$、在 $k$ 停止、在决策分析拒绝”的样本路径积分。

> **教学补充：** 可以把每条路径想成布朗运动的一条轨道。轨道在 $t_k$ 处是否越界，决定了它走哪一列；但轨道本身的增量分布在越界之前和之后都是同一套布朗运动增量。条件化会把“越界”这个信息塞进分布，等于把选择效应重复计算了一次。

### 14.2.4 Ⅰ 类错误与功效的积分

在 $\theta=0$ 下，拒绝 $H_0$ 的概率是

$$
\begin{aligned}
\alpha={}&\sum_{k=1}^{K-1}P_0\bigl\{a_1<Z_1<b_1,\ldots,a_{k-1}<Z_{k-1}<b_{k-1},\\
&\qquad (Z_k<a_k\ \text{或}\ Z_k>b_k),\ \tilde Z_k\ge c_k\bigr\}\\
&+P_0\bigl\{a_1<Z_1<b_1,\ldots,a_{K-1}<Z_{K-1}<b_{K-1},\\
&\qquad \tilde Z_K\ge c_K\bigr\}.
\end{aligned} \tag{T14.2}
$$

把 $P_0$ 换成 $P_\delta$，把“$\tilde Z_k\ge c_k$”换成“$\tilde Z_k<c_k$”，就得到 $\theta=\delta$ 下的 Ⅱ 类错误（接受 $H_0$ 的概率）。功效是 $1-$ Ⅱ 类错误。

这个积分看起来复杂，实际计算可以按阶段递推：

1. 在 $t_1=\mathcal I_1/\mathcal I_{\max}$ 处，用 $Z_1$ 的密度在停止区域 $(a_1,b_1)$ 之外积分，乘上给定 $Z_1$ 时 $\tilde Z_1\ge c_1$ 的条件概率，得到第 1 阶段拒绝的概率。
2. 在 $(a_1,b_1)$ 内保留“继续”的子密度，传播到 $t_2$；重复。
3. 最后一段从 $t_{K-1}$ 传播到 $u_K=\tilde{\mathcal I}_K/\mathcal I_{\max}$，用 $c_K$ 判断。

第 14.3 节的错误消耗设计，就是把 (T14.2) 的每一项指定成 $f$ 与 $g$ 的增量，然后反解边界。

### 14.2.5 最优设计与错误消耗

在规划阶段，$\mathcal I_k$ 与 $\tilde{\mathcal I}_k$ 可以由预期入组速度与期中分析时点推算出来。给定这些信息量与临界值，就能算 Ⅰ 类错误与功效；反过来，原则上总能找到一组分析时点与临界值，使 $\theta=0$ 处 Ⅰ 类错误为 $\alpha$、$\theta=\delta$ 处功效为 $1-\beta$。

Hampson & Jennison 进一步说明了：给定信息量
$\{\mathcal I_1,\tilde{\mathcal I}_1,\ldots,\mathcal I_{K-1},\tilde{\mathcal I}_{K-1},\tilde{\mathcal I}_K\}$，如何选择临界值
$\{a_1,b_1,c_1,\ldots,a_{K-1},b_{K-1},c_{K-1},c_K\}$，使期望样本量最小，或使“期望样本量与作出决策所需时间”的某个组合最小。期望可以在某个 $\theta$ 下取，也可以对 $\theta$ 的分布平均。

这类最优设计有一个隐含性质：它们**最充分地利用**了管线受试者的数据，使这些数据能带来的期望样本量减少或功效提升达到最大。但最优设计计算量大、对模型假定敏感；作为更实用的替代，Hampson & Jennison 提出了错误消耗设计，能达到最优设计的大部分效率。下一节讲的就是这套设计。

### 交互演示：图 14.1　管线时间线

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 14.1　入组、观测与管线：延迟如何变成 16 个人</p>
    <p class="viz-sub">按原书例子的算术重绘：最大样本量 96，入组速度 $r$ 人/周，随访延迟 $\Delta T$ 周。拖动 $r$、$\Delta T$ 与 $K$，看第一次期中分析时“已入组”与“已观测”之间裂开多大的口子。数据为教学构造，算术按 $T_{\max}=96/r$、$m=r\Delta T$ 精确执行。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v141-rate">入组速度 $r$：<output id="v141-rate-out">4</output> 人/周</label>
        <input type="range" id="v141-rate" min="2" max="8" step="1" value="4">
      </div>
      <div class="ctl">
        <label for="v141-delay">随访延迟 $\Delta T$：<output id="v141-delay-out">4</output> 周</label>
        <input type="range" id="v141-delay" min="2" max="8" step="1" value="4">
      </div>
      <div class="ctl">
        <label for="v141-k">分析次数 $K$</label>
        <select id="v141-k">
          <option value="2">2</option>
          <option value="3" selected>3</option>
          <option value="4">4</option>
          <option value="5">5</option>
        </select>
      </div>
    </div>
    <div id="v141-chart"></div>
    <div class="viz-readout" id="v141-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>已入组</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>已观测终点</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>期中分析</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v141-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var rate = document.getElementById("v141-rate");
    var delay = document.getElementById("v141-delay");
    var ksel = document.getElementById("v141-k");
    var read = document.getElementById("v141-readout");
    var chart = null;

    function draw() {
      var r = +rate.value, d = +delay.value, K = +ksel.value;
      document.getElementById("v141-rate-out").textContent = r;
      document.getElementById("v141-delay-out").textContent = d;
      var nMax = 96, tMax = nMax / r, m = r * d;
      var tEnd = tMax + d + 1;
      var interims = [], decisions = [];
      for (var k = 1; k < K; k++) {
        var tk = d + k * (tMax - d) / K;
        tk = Math.ceil(tk * 2) / 2;
        interims.push(tk);
        decisions.push(tk + d);
      }
      decisions.push(tMax + d);

      var rec = [], obs = [];
      for (var t = 0; t <= tEnd; t += 0.25) {
        rec.push([t, Math.min(nMax, r * t)]);
        obs.push([t, Math.min(nMax, r * Math.max(0, t - d))]);
      }

      host.innerHTML = "";
      chart = new S.Chart(host, {
        height: 320, xLabel: "日历时间（周）", yLabel: "受试者人数",
        xDomain: [0, tEnd], yDomain: [0, 105], xTicks: 7, yTicks: 5,
        xFormat: function (v) { return S.fmt(v, 0); },
        yFormat: function (v) { return S.fmt(v, 0); }
      });
      chart.setScales([0, tEnd], [0, 105]).axes();
      chart.line(rec, { color: "var(--series-1)", width: 2.4 });
      chart.line(obs, { color: "var(--series-2)", width: 2.4, dash: "6 4" });

      var recPts = [], obsPts = [];
      for (var i = 0; i < interims.length; i++) {
        var tk = interims[i];
        var nr = Math.min(nMax, r * tk);
        var no = Math.min(nMax, r * Math.max(0, tk - d));
        recPts.push([tk, nr]);
        obsPts.push([tk, no]);
        chart.vline(tk, { color: "var(--series-3)", dash: "2 4" });
        chart.label(tk, 101, "T" + (i + 1), { anchor: "middle", color: "var(--series-3)" });
      }
      chart.dots(recPts, { color: "var(--series-1)", r: 4 });
      chart.dots(obsPts, { color: "var(--series-2)", r: 4 });
      chart.label(interims[0], Math.min(nMax, r * interims[0]) + 5,
                  "已入组 " + Math.round(Math.min(nMax, r * interims[0])),
                  { anchor: "middle", color: "var(--series-1)" });
      chart.label(interims[0], Math.min(nMax, r * Math.max(0, interims[0] - d)) - 7,
                  "已观测 " + Math.round(Math.min(nMax, r * Math.max(0, interims[0] - d))),
                  { anchor: "middle", color: "var(--series-2)" });

      var n1 = Math.min(nMax, r * Math.max(0, interims[0] - d));
      var nr1 = Math.min(nMax, r * interims[0]);
      read.innerHTML = "Tmax = " + tMax.toFixed(1) + " 周；全部终点在 " +
        (tMax + d).toFixed(1) + " 周可得。管线人数 m = rΔT = " + m +
        "（占最大样本量 " + (100 * m / nMax).toFixed(1) + "%）。第一次期中分析：" +
        "已入组 " + Math.round(nr1) + " 人，已观测 " + Math.round(n1) +
        " 人，管线 " + Math.round(nr1 - n1) + " 人。";
    }
    rate.addEventListener("input", draw);
    delay.addEventListener("input", draw);
    ksel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 把延迟从 4 周拉到 8 周，虚线（已观测）整体右移，第一次期中分析处的竖直裂口从 16 人变成 32 人。把入组速度从 4 拉到 8，$T_{\max}$ 从 24 周缩到 12 周，裂口仍然是 $r\Delta T=32$ 人——管线人数只由“速度 × 延迟”决定，与总样本量无关。

### 交互演示：图 14.2　三阶段 DRGST 的边界

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 14.2　停止边界与决策边界：同一张图上的两套时间轴</p>
    <p class="viz-sub">原书高胆固醇血症试验的 $K=3$ 设计。实心圆是停止边界 $(a_k,b_k)$，作用在期中信息量 $\mathcal I_k$ 上；叉号是决策边界 $c_k$，作用在决策信息量 $\tilde{\mathcal I}_k$ 上。数据为原书表 14.1 的边界值，几何为教学重绘。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label><input type="checkbox" id="v142-lines" checked> 显示决策分析竖线</label>
      </div>
      <div class="ctl">
        <label><input type="checkbox" id="v142-labels" checked> 显示信息量标签</label>
      </div>
    </div>
    <div id="v142-chart"></div>
    <div class="viz-readout" id="v142-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>停止边界 $(a_k,b_k)$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>决策边界 $c_k$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v142-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var showLines = document.getElementById("v142-lines");
    var showLabels = document.getElementById("v142-labels");
    var read = document.getElementById("v142-readout");

    var I = [3.5, 6.75], J = [5.5, 8.75, 12.0];
    var a = [-0.380, 0.682], b = [2.362, 2.222], c = [1.96, 1.96, 2.049];

    function cross(chart, x, y, color) {
      var d = 0.13;
      chart.line([[x - d, y - d], [x + d, y + d]], { color: color, width: 2 });
      chart.line([[x - d, y + d], [x + d, y - d]], { color: color, width: 2 });
    }

    function draw() {
      host.innerHTML = "";
      var chart = new S.Chart(host, {
        height: 340, xLabel: "信息量 $\\mathcal I_k$ 或 $\\tilde{\\mathcal I}_k$",
        yLabel: "$Z_k$ 或 $\\tilde Z_k$",
        xDomain: [0, 13], yDomain: [-1, 3], xTicks: 7, yTicks: 5,
        xFormat: function (v) { return S.fmt(v, 0); },
        yFormat: function (v) { return S.fmt(v, 0); }
      });
      chart.setScales([0, 13], [-1, 3]).axes();
      if (showLines.checked) {
        for (var k = 0; k < J.length; k++) chart.vline(J[k], { color: "var(--line-strong)", dash: "3 5" });
      }
      for (var k2 = 0; k2 < I.length; k2++) {
        chart.line([[I[k2], a[k2]], [I[k2], b[k2]]], { color: "var(--series-1)", width: 2 });
        chart.dots([[I[k2], a[k2]], [I[k2], b[k2]]], { color: "var(--series-1)", r: 5 });
      }
      for (var k3 = 0; k3 < J.length; k3++) cross(chart, J[k3], c[k3], "var(--series-2)");
      if (showLabels.checked) {
        chart.label(I[0], -0.80, "n₁=28", { anchor: "middle", color: "var(--ink-2)" });
        chart.label(I[1], -0.80, "n₂=54", { anchor: "middle", color: "var(--ink-2)" });
        chart.label(J[0], -0.95, "ñ₁=44", { anchor: "middle", color: "var(--ink-2)" });
        chart.label(J[1], -0.95, "ñ₂=70", { anchor: "middle", color: "var(--ink-2)" });
        chart.label(J[2], -0.95, "ñ₃=96", { anchor: "middle", color: "var(--ink-2)" });
        chart.label(I[0], b[0] + 0.12, "b₁=2.362", { anchor: "middle", color: "var(--series-1)" });
        chart.label(I[0] + 0.55, a[0] - 0.05, "a₁=-0.380", { anchor: "start", color: "var(--series-1)" });
        chart.label(I[1], b[1] + 0.12, "b₂=2.222", { anchor: "middle", color: "var(--series-1)" });
        chart.label(I[1], a[1] - 0.18, "a₂=0.682", { anchor: "middle", color: "var(--series-1)" });
        chart.label(J[0], c[0] + 0.18, "c₁=1.96", { anchor: "middle", color: "var(--series-2)" });
        chart.label(J[1], c[1] + 0.18, "c₂=1.96", { anchor: "middle", color: "var(--series-2)" });
        chart.label(J[2], c[2] + 0.18, "c₃=2.049", { anchor: "middle", color: "var(--series-2)" });
      }
      read.innerHTML = "设计：Ⅰ 类错误 0.025，功效约 0.900。停止边界：I1=3.5，" +
        "a1=-0.380，b1=2.362；I2=6.75，a2=0.682，b2=2.222。" +
        "决策边界：c1=c2=1.96，c3=2.049。注意 c1,c2 画在 Ĩ1=5.5、Ĩ2=8.75 的竖线上，" +
        "而不是 I_k 的竖线上。";
    }
    showLines.addEventListener("change", draw);
    showLabels.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 图里有两种竖线位置。实心圆所在的竖线是期中分析的信息量 $\mathcal I_1=3.5$、$\mathcal I_2=6.75$；叉号所在的虚线是决策分析的信息量 $\tilde{\mathcal I}_1=5.5$、$\tilde{\mathcal I}_2=8.75$、$\tilde{\mathcal I}_3=12.0$。把这两套位置混在一起，就会误以为 $c_k$ 是在 $\mathcal I_k$ 上判断的——这是本章最常见的读图错误。

---

## 14.3 错误消耗延迟应答成组序贯检验

### 14.3.1 最大信息量与两个消耗函数

错误消耗检验把 Ⅰ、Ⅱ 类错误看成“已观测信息量”的函数，边走边花，从而适应不可预知的信息量。延迟应答版本沿用同一框架，但要在两个信息量之间做选择。

在“最大信息量”表述中，先指定目标信息量 $\mathcal I_{\max}$。若没有提前停止，入组会一直持续到受试者人数足以产生 $\mathcal I_{\max}$ 为止；因此入组在第一个预期满足 $\tilde{\mathcal I}_k\ge\mathcal I_{\max}$ 的期中分析 $k$ 停止。$\mathcal I_{\max}$ 取多大才能满足功效要求，要等设计算完再回头搜索。

定义 Ⅰ 类与 Ⅱ 类错误消耗函数 $f(t)$ 与 $g(t)$，与第 8 讲的即时应答单侧检验相同：

$$
f(0)=g(0)=0,\qquad f(t)=\alpha,\ g(t)=\beta\ \text{当 }t\ge1,
$$

且两者非降。这里 $t=\mathcal I_k/\mathcal I_{\max}$。

关键选择是：**用 $\mathcal I_k$ 还是 $\tilde{\mathcal I}_k$ 作为消耗函数的自变量？** 原书用的是 $\mathcal I_k$。理由有两条：

1. 管线受试者相对其人数而言，对功效的贡献往往有限；把 $\tilde{\mathcal I}_k$ 全部算进去，会高估期中分析实际可用的信息。
2. $\mathcal I_k$ 是期中分析时**已经观测到**的信息，也是决定“要不要继续入组”时真正掌握的信息；用它做消耗，逻辑上更一致。

在期中分析 $k$，$\mathcal I_1,\ldots,\mathcal I_k$ 已知；管线人数此时也应已知，所以 $\tilde{\mathcal I}_k$ 可以按已知处理。Hampson & Jennison 构造设计，使：

- 在 $\theta=0$ 下，到第 $k$ 次分析为止拒绝 $H_0$ 的累积概率为 $f(\mathcal I_k/\mathcal I_{\max})$；
- 在 $\theta=\delta$ 下，到第 $k$ 次分析为止接受 $H_0$ 的累积概率为 $g(\mathcal I_k/\mathcal I_{\max})$。

### 14.3.2 三个常数、两个约束、一个自由度

在 $\tilde{\mathcal I}_k<\mathcal I_{\max}$ 的期中分析 $k$，需要指定三个常数：

- $a_k,b_k$：停止入组的边界，规则是 $Z_k\le a_k$ 或 $Z_k\ge b_k$；
- $c_k$：决策分析的边界，规则是 $\tilde Z_k\ge c_k$ 拒绝。

要满足的累积约束只有两个（Ⅰ 类与 Ⅱ 类各一个），未知数有三个，所以**留下一个自由度**。三种方法就是三种“把自由度用掉”的方式。

| 方法 | $a_k,b_k$ 怎么选 | $c_k$ 怎么选 | 结果 |
|---|---|---|---|
| 方法 1 | 忽略管线数据，使累积 Ⅰ、Ⅱ 类错误分别达到 $f,g$ | 保持 Ⅰ 类错误不变 | Ⅱ 类错误低于 $g$，功效略高 |
| 方法 2 | $b_k$ 按忽略管线数据的 Ⅰ 类错误选 | $a_k,c_k$ 一起选，使考虑管线后 Ⅰ、Ⅱ 类错误正好为 $f,g$ | 三个约束恰好用满 |
| 方法 3 | 令 $c_k=\Phi^{-1}(1-\alpha)$，再解 $a_k,b_k$ | 固定为 $1.96$ | 最终 $Z$ 至少达到常规 5% 显著性 |

方法 1 的逻辑是“先按没有管线数据设计，再用管线数据赚一点功效”。方法 2 的逻辑是“把管线数据算进去，正好花完两类错误”。方法 3 的逻辑最保守：决策分析的临界值不能低于常规单次检验的 $1.96$，否则会出现“最终 $Z=1.93$，但设计说显著”的尴尬。

作者对 $c_k<\Phi^{-1}(1-\alpha)$ 的担忧值得展开。假设 $c_k=1.90$，最终 $\tilde Z_k=1.93$。设计会说“拒绝 $H_0$”，因为 $1.93>1.90$；但任何一个看单次 5% 检验的人都会说“$1.93$ 不到 $1.96$，证据不够”。这不是数学错误——设计的 Ⅰ 类错误确实控制在 $0.025$——而是**沟通**问题：一个在期中看过多次、又用管线数据补过的试验，最终用一个比 $1.96$ 还低的门槛宣布阳性，很难让审评者和读者信服。方法 3 把 $c_k$ 钉在 $1.96$，牺牲一点功效，换取解释上的干净。

> **作者观点：** 在讨论最优延迟应答设计时，Hampson & Jennison 建议把 $c_k$ 提高到 $\Phi^{-1}(1-\alpha)$，以避免“最终 $Z$ 在 $(c_k,1.96)$ 之间却宣称显著”的问题。方法 3 就是这一建议的产物。

### 14.3.3 方法 3 的累积约束

沿方法 3，对 $k=1,\ldots,K-1$：

$$
c_k=\Phi^{-1}(1-\alpha),
$$

且 $a_k,b_k$ 满足

$$
\begin{aligned}
&P_{\theta=0}\{a_1<Z_1<b_1,\ldots,a_{k-1}<Z_{k-1}<b_{k-1},\,
(Z_k<a_k\ \text{或}\ Z_k>b_k),\ \tilde Z_k\ge c_k\}\\
&\qquad = f(\mathcal I_k/\mathcal I_{\max})-f(\mathcal I_{k-1}/\mathcal I_{\max}),
\end{aligned} \tag{T14.3}
$$

$$
\begin{aligned}
&P_{\theta=\delta}\{a_1<Z_1<b_1,\ldots,a_{k-1}<Z_{k-1}<b_{k-1},\,
(Z_k<a_k\ \text{或}\ Z_k>b_k),\ \tilde Z_k<c_k\}\\
&\qquad = g(\mathcal I_k/\mathcal I_{\max})-g(\mathcal I_{k-1}/\mathcal I_{\max}).
\end{aligned} \tag{T14.4}
$$

在最终分析 $K$，只需要一个临界值 $c_K$，它满足

$$
P_{\theta=0}\{a_1<Z_1<b_1,\ldots,a_{K-1}<Z_{K-1}<b_{K-1},\ \tilde Z_K\ge c_K\}
=\alpha-f(\mathcal I_{K-1}/\mathcal I_{\max}). \tag{T14.5}
$$

注意 (T14.3)–(T14.4) 里的“或”两侧都算停止：下边界 $a_k$ 是无效性停止，上边界 $b_k$ 是有效性停止；但到了决策分析，无论当初从哪一侧停止，判断都用同一个 $c_k$。这就是为什么管线数据既可能“救回”一个无效性停止，也可能“推翻”一个有效性停止。

最终分析只有一个 $c_K$，它被用来把 Ⅰ 类错误固定在 $\alpha$；$\theta=\delta$ 下的实际功效会随观测信息量偏离目标 $1-\beta$。这不是设计错误，而是“最大信息量”框架的固有取舍：最终分析没有第二个约束可用来同时钉住 Ⅱ 类错误。

Lan、Lachin & Bautista (2003) 此前提出过另一种做法：先按 Ⅰ 类错误 $\alpha$ 做一个标准的成组序贯错误消耗检验；如果它拒绝 $H_0$，再在纳入管线数据的最终分析中施加 $c_k=\Phi^{-1}(1-\alpha)$。这样得到的是对 $H_0$ 的**保守**检验，但至少能说“最终分析考虑了全部可得数据”。方法 3 可以看作这一思路的系统化版本。

### 14.3.4 样本量与信息量安排

选定实现方法与 $f,g$ 之后，就可以求达到目标功效所需的样本量。给定最大样本量 $n_{\max}$，还要指定期中分析的进度。若预期在 $K-1$ 次期中分析中每次各有 $m$ 名管线受试者，可以在观测到

$$
\frac{n_{\max}-m}{K},\ \ldots,\ \frac{(n_{\max}-m)(K-1)}{K}
$$

个应答之后做期中分析。以 $\mathcal I_{\max}$ 表示来自 $n_{\max}$ 次观测的信息，则预期的信息量为

$$
\mathcal I_k=\frac{n_{\max}-m}{n_{\max}}\frac{k}{K}\,\mathcal I_{\max},
\quad k=1,\ldots,K-1, \tag{14.3}
$$

$$
\tilde{\mathcal I}_k=\left[\frac{n_{\max}-m}{n_{\max}}\frac{k}{K}+\frac{m}{n_{\max}}\right]\mathcal I_{\max},
\quad k=1,\ldots,K-1, \tag{14.4}
$$

$$
\tilde{\mathcal I}_K=\mathcal I_{\max}. \tag{14.5}
$$

在这些信息量下解出 $a_1,\ldots,a_{K-1},b_1,\ldots,b_{K-1},c_1,\ldots,c_K$，再算 $\theta=\delta$ 下的实际功效；然后对 $n_{\max}$ 做数值搜索，使实际功效等于 $1-\beta$。

实践中观测到的信息量会偏离假定格局，但与第 8 章的错误消耗设计一样：只要入组达到目标 $n_{\max}$，且相应信息接近计算中假定的 $\mathcal I_{\max}$，功效就应接近 $1-\beta$。

### 14.3.5 P 值、置信区间与非约束性无效边界

Hampson & Jennison (2013, 第 4.2 节) 说明了如何在 DRGST 终止时计算 P 值或置信区间。第 9.6 节的中位无偏估计在这里仍然适用：当 $\alpha=0.5$ 时，治疗效应的中位无偏估计是 $\theta$ 的 $(1-\alpha)$ 水平置信区间中唯一的那一点。

方法 3 的构造不能直接推广到**非约束性无效边界**（non-binding futility boundary）。在非约束性设计中，如果试验继续到最终分析，期中无效性边界不被视为已经“花掉”的 Ⅰ 类错误；这会让最终分析的临界值与约束条件都变。Baayen、Blanche、Jennison & Ozenne (2025) 处理了这一情形，给出了带非约束性无效停止规则的试验设计，并讨论了试验之后如何构造置信区间与中位无偏估计。

> **监管提示：** 非约束性无效边界在监管沟通中很常见（“无效就停，但停了也不算正式检验”）。如果你用的是方法 3，协议里必须写清楚无效边界是约束性的还是非约束性的；两者的最终临界值不同，不能混用。

### 案例：高胆固醇血症试验

#### 设计与算术

这是一项安慰剂对照的高胆固醇血症治疗试验。主要终点是治疗四周后血清总胆固醇的下降幅度，假定服从方差 $\sigma^2=2$ 的正态分布；治疗效应 $\theta$ 是新疗法与对照的平均应答之差。检验

$$
H_0:\theta\le0\quad\text{对}\quad \theta>0,
$$

$\alpha=0.025$，在 $\theta=1$ 处功效 $1-\beta=0.9$。

固定样本量（两臂等分配，每臂 $2\sigma^2(z_{1-\alpha}+z_{1-\beta})^2/\delta^2$，总样本量为每臂的两倍）：

$$
n_f=\frac{4\sigma^2(z_{1-\alpha}+z_{1-\beta})^2}{\delta^2}
=\frac{4\times2\times(1.9600+1.2816)^2}{1^2}
=84.06,
$$

向上取偶数得 $n_f=86$，即每组 43 人。

成组序贯设计取最大样本量 $n_{\max}=96$（每组 48 人），以补偿提前停止带来的功效损失。随访延迟 $\Delta T=4$ 周；若数据准备还有额外延迟，把它加到 $\Delta T$ 上即可。入组速度 $r=4$ 人/周，所以

$$
T_{\max}=\frac{96}{4}=24\ \text{周},
$$

全部终点在 $24+4=28$ 周可得。管线人数

$$
m=r\Delta T=4\times4=16,
\qquad
\frac{m}{n_{\max}}=\frac{16}{96}=\frac16.
$$

对 $K=3$，期中分析时点按 (14.6) 在 $[\Delta T,T_{\max}]$ 内等距安排：

$$
T_k=\Delta T+\frac{k(T_{\max}-\Delta T)}{K},
\quad k=1,\ldots,K-1. \tag{14.6}
$$

理论值是 $T_1=10.67$、$T_2=17.33$；为了让各次分析的已入组与已观测人数都取整数，作者把它们调整为 $T_1=11$、$T_2=17.5$。对应的决策分析在 $15$、$21.5$ 周，最终分析在 $28$ 周。

<table>
<caption>表 14.1　高胆固醇血症试验的分析时点与观测数（原书例）</caption>
<thead><tr><th>分析</th><th>日历时间（周）</th><th>已入组</th><th>已观测终点</th><th>信息量</th></tr></thead>
<tbody>
<tr><td>期中 1</td><td>11</td><td>44</td><td>28</td><td>$\mathcal I_1=3.5$</td></tr>
<tr><td>决策 1</td><td>15</td><td>44</td><td>44</td><td>$\tilde{\mathcal I}_1=5.5$</td></tr>
<tr><td>期中 2</td><td>17.5</td><td>70</td><td>54</td><td>$\mathcal I_2=6.75$</td></tr>
<tr><td>决策 2</td><td>21.5</td><td>70</td><td>70</td><td>$\tilde{\mathcal I}_2=8.75$</td></tr>
<tr><td>决策 3</td><td>28</td><td>96</td><td>96</td><td>$\tilde{\mathcal I}_3=12.0$</td></tr>
</tbody>
</table>

信息量按 $n/(4\sigma^2)=n/8$ 计算：$28/8=3.5$，$44/8=5.5$，$54/8=6.75$，$70/8=8.75$，$96/8=12.0$。

注意表中“已入组”与“已观测终点”的区别。停在期中 1 时，已有 44 人入组，但只有 28 人终点到手；另外 16 人就是管线。**期望样本量里的 $N$ 是入组人数 44，不是观测人数 28。** 这一点在下面的运行特性里算效率时会反复用到。

#### $\rho$ 与边界

采用 Rho 族错误消耗函数

$$
f(t)=\min\{\alpha t^\rho,\alpha\},\qquad
g(t)=\min\{\beta t^\rho,\beta\}.
$$

取 $\rho=1.219$，使 $\theta=\delta=1$ 下 Ⅱ 类错误为 $0.1$。此时

$$
t_1=\frac{3.5}{12}=0.2917,\quad t_2=\frac{6.75}{12}=0.5625,
$$

消耗值为

| 量 | $t_1=0.2917$ | $t_2=0.5625$ | 增量 |
|---|---:|---:|---:|
| $f(t)$ | 0.005567 | 0.012398 | 0.006830 |
| $g(t)$ | 0.022269 | 0.049591 | 0.027322 |

边界为

$$
\begin{aligned}
(a_1,b_1)&=(-0.380,\,2.362),\quad c_1=1.96,\\
(a_2,b_2)&=(0.682,\,2.222),\quad c_2=1.96,\quad c_3=2.049.
\end{aligned}
$$

图 14.2 画出了这个设计。它与图 14.1 的“通用边界”形状一致：第一个期中分析的无效性边界很靠下（$-0.380$），有效性边界较高（$2.362$）；第二个期中分析的无效性边界抬到 $0.682$，有效性边界略降到 $2.222$；最终决策边界 $2.049$ 略高于 $1.96$，以补偿前面看过两次。

**独立重算。** 用本书的 R 脚本（`code/chapter-14.R`，网格 $n=4001$，嵌套求根）得到

$$
(\hat a_1,\hat b_1)=(-0.379,\,2.358),\quad
(\hat a_2,\hat b_2)=(0.690,\,2.223),\quad \hat c_3=2.045.
$$

与书中的三位小数边界相差不超过 $0.019$（$a_1$ 最敏感），属于数值积分与边界取整的差异，不是设计错误。

#### 运行特性

用 $2\times10^6$ 条模拟路径检查：

| 设计 | Ⅰ 类错误 | 功效（$\theta=1$） |
|---|---:|---:|
| 书中边界 | 0.0251 | 0.9001 |
| 重算边界 | 0.0252 | 0.9002 |

两者都与名义值 $0.025$ 与 $0.9$ 吻合。模拟的随机误差约 $0.0002$，所以这个一致性不是“凑”出来的。

期望样本量按 $N=44,70,96$（停在决策分析 1、2、3 时的入组人数）计算，并对 $\theta\sim N(0.5,0.5^2)$ 平均：

$$
\overline{E_\theta(N)}=\int \pi(\theta)E_\theta(N)\,d\theta. \tag{T14.6}
$$

重算得

$$
\overline{E_\theta(N)}\approx70.6,
\qquad
100\times\frac{\overline{E_\theta(N)}}{n_f}\approx82.0\%.
$$

原书报告 $83.83\%$。两者相差约 $1.8$ 个百分点，主要来自分析时点取整、信息量取整与数值积分精度；定性结论不变：延迟应答设计确实能把期望样本量压到固定样本设计之下，但节省幅度只有即时应答设计的约一半。

用书中数字算“节省比例”：

$$
\frac{100-83.83}{100-70.1}=0.541,
$$

即延迟设计保留了即时应答设计约 $54\%$ 的样本量节省——正好落在作者所说的“三分之一到三分之二之间”。

为什么管线数据会削弱节省？因为管线受试者虽然已经入组，但他们的终点要等 $\Delta T$ 才回来；在这段时间里，试验不能根据他们的信息停止。等到信息回来，试验可能已经多入组了一批人。管线越多、延迟越长，这种“信息迟到”的损失越大。图 14.4 把这一规律画成“管线人数—效率”曲线。

### 交互演示：图 14.3　错误消耗函数与 $\rho$

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 14.3　Rho 族消耗函数：$\rho$ 控制“早花”还是“晚花”</p>
    <p class="viz-sub">纵轴是已消耗的比例：$f(t)/\alpha=g(t)/\beta=t^\rho$。$\rho$ 越大，前期花得越少、后期花得越多；$\rho=1$ 是线性消耗。两条竖线是原书例子的 $t_1=0.2917$ 与 $t_2=0.5625$。曲线按公式精确计算，数据为教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v143-rho">$\rho$：<output id="v143-rho-out">1.219</output></label>
        <input type="range" id="v143-rho" min="0.6" max="2.0" step="0.001" value="1.219">
      </div>
    </div>
    <div id="v143-chart"></div>
    <div class="viz-readout" id="v143-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$t^\rho$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>分析时点</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v143-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var rho = document.getElementById("v143-rho");
    var read = document.getElementById("v143-readout");
    var t1 = 3.5 / 12, t2 = 6.75 / 12;
    var alpha = 0.025, beta = 0.10;

    function draw() {
      var r = +rho.value;
      document.getElementById("v143-rho-out").textContent = r.toFixed(3);
      var pts = [];
      for (var i = 0; i <= 200; i++) {
        var t = i / 200;
        pts.push([t, Math.pow(t, r)]);
      }
      host.innerHTML = "";
      var chart = new S.Chart(host, {
        height: 320, xLabel: "$t=\\mathcal I_k/\\mathcal I_{\\max}$",
        yLabel: "已消耗比例", xDomain: [0, 1], yDomain: [0, 1.02],
        xTicks: 6, yTicks: 5,
        xFormat: function (v) { return S.fmt(v, 1); },
        yFormat: function (v) { return S.fmt(v, 2); }
      });
      chart.setScales([0, 1], [0, 1.02]).axes();
      chart.line(pts, { color: "var(--series-1)", width: 2.6 });
      chart.vline(t1, { color: "var(--series-3)", dash: "4 4", label: "t₁" });
      chart.vline(t2, { color: "var(--series-3)", dash: "4 4", label: "t₂" });
      var p1 = Math.pow(t1, r), p2 = Math.pow(t2, r);
      chart.dots([[t1, p1], [t2, p2]], { color: "var(--series-2)", r: 5 });
      var f1 = alpha * p1, f2 = alpha * p2;
      var g1 = beta * p1, g2 = beta * p2;
      read.innerHTML = "ρ = " + r.toFixed(3) + "：t1^ρ = " + p1.toFixed(4) +
        "，t2^ρ = " + p2.toFixed(4) + "。<br>" +
        "Ⅰ 类：f(t1) = " + f1.toFixed(5) + "，f(t2) = " + f2.toFixed(5) +
        "，增量 " + (f2 - f1).toFixed(5) + "。<br>" +
        "Ⅱ 类：g(t1) = " + g1.toFixed(5) + "，g(t2) = " + g2.toFixed(5) +
        "，增量 " + (g2 - g1).toFixed(5) + "。";
    }
    rho.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 把 $\rho$ 从 $1.219$ 拉小到 $0.8$，曲线整体上凸，前期消耗比例变大——边界会更早、更积极地停；把 $\rho$ 拉大到 $1.8$，曲线下凹，前期几乎不花，边界更保守。原书选 $1.219$ 不是“拍脑袋”：它是在 $K=3$、$m=16$、$\theta=1$ 的目标下，让最终 Ⅱ 类错误正好落在 $0.1$ 的那个值。换个设计，$\rho$ 要重算。

### 交互演示：图 14.4　管线人数与效率损失

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 14.4　管线越多，延迟应答设计越接近固定样本设计</p>
    <p class="viz-sub">纵轴是 $100\times\overline{E_\theta(N)}/n_f$，$n_f=86$；横轴是每次期中分析时的管线人数 $m$。三条曲线对应 $K=2,3,5$。曲线按原书图 14.5 的关键点做单调插值，是教学重构，不是逐点重算；原书 $K=3,m=16$ 的锚点是 $83.83$，即时应答是 $70.1$。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v144-m">管线人数 $m$：<output id="v144-m-out">16</output></label>
        <input type="range" id="v144-m" min="0" max="50" step="1" value="16">
      </div>
    </div>
    <div id="v144-chart"></div>
    <div class="viz-readout" id="v144-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>K = 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>K = 3</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>K = 5</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v144-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var slider = document.getElementById("v144-m");
    var read = document.getElementById("v144-readout");

    var anchors = {
      "2": [[0, 77], [16, 87], [30, 94], [50, 99]],
      "3": [[0, 70.1], [16, 83.83], [30, 93.5], [50, 99]],
      "5": [[0, 65], [16, 80], [30, 91], [50, 98.5]]
    };
    function interp(a, x) {
      for (var i = 0; i < a.length - 1; i++) {
        if (x >= a[i][0] && x <= a[i + 1][0]) {
          var f = (x - a[i][0]) / (a[i + 1][0] - a[i][0]);
          return a[i][1] + f * (a[i + 1][1] - a[i][1]);
        }
      }
      return a[a.length - 1][1];
    }
    function draw() {
      var m = +slider.value;
      document.getElementById("v144-m-out").textContent = m;
      var series = [];
      for (var key in anchors) {
        var pts = [];
        for (var x = 0; x <= 50; x += 0.5) pts.push([x, interp(anchors[key], x)]);
        series.push(pts);
      }
      host.innerHTML = "";
      var chart = new S.Chart(host, {
        height: 330, xLabel: "每次期中分析的管线人数 $m$",
        yLabel: "$100\\times\\overline{E_\\theta(N)}/n_f$",
        xDomain: [0, 50], yDomain: [60, 101], xTicks: 6, yTicks: 5,
        xFormat: function (v) { return S.fmt(v, 0); },
        yFormat: function (v) { return S.fmt(v, 0); }
      });
      chart.setScales([0, 50], [60, 101]).axes();
      chart.line(series[0], { color: "var(--series-1)", width: 2, dash: "5 4" });
      chart.line(series[1], { color: "var(--series-2)", width: 2.6 });
      chart.line(series[2], { color: "var(--series-3)", width: 2, dash: "2 4" });
      chart.vline(m, { color: "var(--line-strong)", dash: "3 4" });
      var v2 = interp(anchors["2"], m), v3 = interp(anchors["3"], m), v5 = interp(anchors["5"], m);
      chart.dots([[m, v2], [m, v3], [m, v5]],
        { color: "var(--series-2)", r: 4 });
      read.innerHTML = "m=" + m + "：K=2 约 " + v2.toFixed(1) + "%，K=3 约 " +
        v3.toFixed(1) + "%，K=5 约 " + v5.toFixed(1) + "%。" +
        "m=16 时 K=3 的锚点是 83.83%，即时应答是 70.1%；" +
        "延迟设计保留的节省比例为 (" + (100 - 83.83).toFixed(2) + ")/(" +
        (100 - 70.1).toFixed(2) + ") = " + ((100 - 83.83) / (100 - 70.1)).toFixed(3) + "。";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 三条曲线在 $m=0$ 处分开，$K=5$ 最低（分析次数越多，越早停，期望样本量越小）；在 $m=50$ 处几乎汇合到 $99\%$——管线占了一半样本，延迟设计几乎退化成固定样本设计。$K=3$ 的曲线在 $m=16$ 处经过 $83.83$，这就是原书例子的位置。


---

## 14.4 利用短期终点的信息

### 14.4.1 联合正态模型

管线受试者的主要终点还没到，但**短期终点**可能已经到了。例如主要终点是四周胆固醇下降，短期终点是一周时的炎症标志物；或者主要终点是 12 个月生存，短期终点是 3 个月肿瘤缩小。Hampson & Jennison (2013, 第 5 节) 提出：把短期终点纳入模型，用它来“补”管线受试者对主要终点的信息。

记 $(Y_{T,i},X_{T,i})$ 为治疗 $T$（$T=A,B$）下受试者 $i$ 的成对终点，其中 $Y$ 是短期终点，$X$ 是主要终点。假设

$$
\begin{pmatrix}Y_{T,i}\\X_{T,i}\end{pmatrix}
\sim N\!\left(
\begin{pmatrix}\mu_{T,1}\\\mu_{T,2}\end{pmatrix},
\begin{pmatrix}\sigma_1^2&\tau\sigma_1\sigma_2\\
\tau\sigma_1\sigma_2&\sigma_2^2\end{pmatrix}
\right). \tag{T14.7}
$$

若 $\sigma_1^2,\sigma_2^2,\tau$ 已知，参数向量是

$$
\boldsymbol\beta=(\mu_{A,1},\mu_{B,1},\mu_{A,2},\mu_{B,2}),
$$

感兴趣的疗效是

$$
\theta=\mu_{A,2}-\mu_{B,2}.
$$

在期中分析 $k$，用极大似然估计得到 $\hat{\boldsymbol\beta}^{(k)}$ 及其方差矩阵，进而得到 $\hat\theta^{(k)}$ 与

$$
\mathcal I_k=\frac{1}{\operatorname{Var}(\hat\theta^{(k)})}.
$$

> **原书笔误：** 英文原文写的是 “$\mathcal I_k=\operatorname{Var}(\hat\theta^{(k)})$”，量纲不对。信息量是方差的倒数；若照字面读，信息量会随样本量增大而增大，这与定义相反。以 $\mathcal I_k=1/\operatorname{Var}(\hat\theta^{(k)})$ 为准。

若入组在分析 $k$ 停止，试验继续到决策分析 $k$。此时主要终点对所有受试者都已获得，$\tilde\theta^{(k)}$ 与 $\tilde{\mathcal I}_k$ **只依赖主要终点**；短期终点不再进入决策分析。于是可以按通常方式，由序列 $\{\hat\theta^{(1)},\hat\theta^{(2)},\ldots\}$、$\{\mathcal I_1,\mathcal I_2,\ldots\}$ 以及相关决策分析处的 $\tilde\theta^{(k)},\tilde{\mathcal I}_k$ 构造 DRGST。

### 14.4.2 信息增益从哪里来

在分析 $k$ 纳入短期数据，会增加关于主要终点的信息 $\mathcal I_k$。作者说，这**完全归因于两个终点之间的相关 $\tau$**，不依赖于治疗 A 上 $\mu_{A,1}$ 与 $\mu_{A,2}$、治疗 B 上 $\mu_{B,1}$ 与 $\mu_{B,2}$ 之间的任何关联。换句话说，短期终点之所以有用，是因为它能解释主要终点的部分变异，而不是因为它与主要终点有相同的“治疗效应”。

这个说法需要一点限定。若四个均值都自由，且短期终点只在主要终点缺失的管线受试者身上观测到，那么仅凭 $Y$ 的边际分布并不能提供关于 $\theta=\mu_{A,2}-\mu_{B,2}$ 的信息——$Y$ 的均值只涉及 $\mu_{A,1},\mu_{B,1}$。要让它对 $\theta$ 有用，必须有一个**工作模型**把两个终点连起来，例如假定短期终点的治疗效应与主要终点的治疗效应成比例，或者用条件分布 $X\mid Y$ 去补缺失的主要终点。Hampson & Jennison 的联合模型与信息监查程序，本质上是在做后者：用相关结构把管线受试者的 $Y$ 转换成对 $X$ 的预测，并把预测的不确定性计入。

> **教学补充：** 下面的增益公式是一个**简化的工作模型**，不是原书联合 MLE 的精确公式。它假设：在测了短期终点的管线受试者中，短期终点对主要终点的信息贡献相当于把该部分受试者的有效信息乘以 $1/(1-\tau^2)$；若只有比例 $q$ 的管线受试者测了短期终点，则近似为下式。

$$
\frac{\mathcal I_k^{\text{含 }Y}}{\mathcal I_k^{\text{仅 }X}}
\approx 1+\frac{q\tau^2}{1-\tau^2}. \tag{T14.8}
$$

> **教学补充（续）：** 这个式子只用来说明“为什么 $|\tau|$ 大、$q$ 大时更有效”，不要把它当成原书的精确设计公式。

由 (T14.8) 可见：

- $\tau=0$ 时增益为 1：短期终点与主要终点无关，测了也白测。
- $|\tau|$ 越大，$1/(1-\tau^2)$ 越大；$\tau=0.9$ 时 $1/(1-0.81)=5.26$，信息量可翻五倍。
- $q$ 越大，增益越接近全量；$q=0$ 时增益为 1。
- 增益**不依赖** $\mu_{A,1},\mu_{B,1}$ 的具体值，也不要求两个终点的治疗效应相同；它只要求相关结构已知（或可估）。

作者进一步指出：当 $|\tau|$ 较大、短期终点在试验早期就测量、因而对很大一部分管线受试者已知时，这种方法最有效。他们还考虑了 $\sigma_1^2,\sigma_2^2,\tau$ 未知的情形，定义了**信息监查**程序：随着 $\sigma_2^2$ 的估计越来越准，重新估计样本量；模拟研究表明，这一方法对相关参数 $\tau$ 的不确定性是稳健的。

### 14.4.3 未知方差与信息监查

实际试验中 $\sigma_2^2$ 很少已知。若直接用已知方差的公式，样本量可能不足或过多。Hampson & Jennison 的做法是：

1. 在期中分析时用已观测的主要终点估计 $\sigma_2^2$；
2. 用更新后的方差重算信息量 $\mathcal I_k$ 与目标 $\mathcal I_{\max}$；
3. 必要时做样本量重新估计，使最终信息量接近目标；
4. 用错误消耗函数吸收信息量的偏差。

这与第 8 章的信息监查是同一套思想，只是多了一个短期终点的相关参数 $\tau$。模拟研究显示，即使 $\tau$ 的估计有误差，只要信息监查到位， Ⅰ 类错误与功效的偏差都在可接受范围内。

### 14.4.4 纵向数据

Kittelson、Sharples & Emerson (2005) 描述了含纵向数据的临床试验分析方法：关键反应变量可能被重复测量多次。他们基于各时间点平均反应之差的加权组合，提出若干“总体治疗效应”的定义；在假定的多元正态模型下，总体治疗效应的极大似然估计服从第 3 节的典型联合分布。

他们并未考虑把试验停止后获得的管线数据并入最终分析；但把本章的方法推广到“多次重复测量、总体治疗效应为治疗差异的线性组合”的情形，并不困难。核心仍然是：只要估计量序列满足典型联合分布，停止边界与决策边界就可以按同一套递推计算。

### 交互演示：图 14.5　短期终点的信息增益

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 14.5　相关越强、覆盖越广，短期终点越值钱</p>
    <p class="viz-sub">按教学工作模型 (T14.8) 画出的信息增益 $1+q\tau^2/(1-\tau^2)$。拖动 $q$ 与 $\tau$，看增益如何变化。曲线是教学构造，不是原书联合模型的精确数值；原书的结论是定性的：$|\tau|$ 大、测量早、覆盖比例高时最有效。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v145-q">管线受试者中测了短期终点的比例 $q$：<output id="v145-q-out">0.50</output></label>
        <input type="range" id="v145-q" min="0" max="1" step="0.01" value="0.5">
      </div>
      <div class="ctl">
        <label for="v145-tau">相关系数 $\tau$：<output id="v145-tau-out">0.70</output></label>
        <input type="range" id="v145-tau" min="0" max="0.9" step="0.01" value="0.7">
      </div>
    </div>
    <div id="v145-chart"></div>
    <div class="viz-readout" id="v145-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$q=0.25$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>$q=0.50$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>$q=0.75$</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>$q=1.00$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v145-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var qs = document.getElementById("v145-q");
    var ts = document.getElementById("v145-tau");
    var read = document.getElementById("v145-readout");
    var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];
    var qvals = [0.25, 0.5, 0.75, 1.0];

    function gain(q, tau) { return 1 + q * tau * tau / (1 - tau * tau); }

    function draw() {
      var q = +qs.value, tau = +ts.value;
      document.getElementById("v145-q-out").textContent = q.toFixed(2);
      document.getElementById("v145-tau-out").textContent = tau.toFixed(2);
      host.innerHTML = "";
      var chart = new S.Chart(host, {
        height: 330, xLabel: "相关系数 $\\tau$", yLabel: "信息增益倍数",
        xDomain: [0, 0.9], yDomain: [1, 5.5], xTicks: 5, yTicks: 5,
        xFormat: function (v) { return S.fmt(v, 1); },
        yFormat: function (v) { return S.fmt(v, 1); }
      });
      chart.setScales([0, 0.9], [1, 5.5]).axes();
      for (var j = 0; j < qvals.length; j++) {
        var pts = [];
        for (var i = 0; i <= 180; i++) {
          var t = i / 200;
          pts.push([t, gain(qvals[j], t)]);
        }
        chart.line(pts, { color: colors[j], width: j === 1 ? 2.6 : 1.8 });
      }
      chart.vline(tau, { color: "var(--line-strong)", dash: "3 4" });
      var g = gain(q, tau);
      chart.dots([[tau, Math.min(5.4, g)]], { color: "var(--series-2)", r: 6 });
      read.innerHTML = "q = " + q.toFixed(2) + "，τ = " + tau.toFixed(2) +
        "：增益约 " + g.toFixed(3) + " 倍。也就是说，这部分管线受试者对主要终点的等效信息量约为原来的 " +
        g.toFixed(2) + " 倍；若 τ = 0，增益为 1，短期终点不提供额外信息。";
    }
    qs.addEventListener("input", draw);
    ts.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 四条曲线在 $\tau=0$ 处都从 1 出发；$\tau$ 越接近 1，曲线越陡。$q=1$、$\tau=0.9$ 时增益约 $5.26$ 倍，$q=0.25$ 时只有约 $2.07$ 倍。这不是“多测一个终点就多五倍信息”的魔法——它要求相关结构已知，且短期终点确实按模型与主要终点共同变化。若相关是假的，增益也会是假的。

---

## 14.5 参考文献与注释

**Anderson (1964)** 指出，序贯程序的最终分析必须顾及延迟应答。他描述了使用序贯概率比检验决定何时停止抽样时如何处理，但评论说：对延迟应答问题以及最优停止规则的确定，更一般的做法是可取的。Hampson & Jennison (2013) 沿用了 Anderson 描述的一般框架，推导最优停止准则与规则，并提出灵活的错误消耗设计，几乎达到最优设计的全部效率。

**Tsiatis & Davidian (2022)** 考虑更一般的情形：每名受试者的结局在治疗开始后一段时间才可知，但这段滞后期因人而异；由于右删失，每次期中分析时部分受试者只有不完全信息。他们用半参数理论证明总体治疗效应的估计量服从典型联合分布，并据此构造成组序贯检验。有了这个联合分布，构造纳入全部研究对象完整数据的 DRGST 并不困难。

**Schüürhuis、Konietschke & Kunz (2024)** 处理“停止后重新开启入组”的情形。本章假定停止后不能重启；若允许重启，设计可以更精细，他们给出了可用的方法。实际试验中是否允许重启，要在协议里写清楚，因为它改变样本空间与错误率计算。

**术语说明。** 本章用“延迟应答”（delayed response）指“治疗开始后一段时间才测量的终点”。在其他场合，这个词被用来描述“经过某种延迟之后才出现的组间治疗差异”：例如以总死亡率为主要终点的研究，治疗组与对照组的生存曲线起初可能很接近，几个月后才开始分离（见 Ghosh et al., 2022）。后者不是本章的管线问题，而是**延迟疗效**（delayed treatment effect），两者的设计含义不同。

本章所说的“管线数据”（pipeline data），有时被称为“超额入组数据”（overrun data）。但“overrun”也用于指“在最大信息量错误消耗设计中，使观测信息超过目标 $\mathcal I_{\max}$ 的那些观察”。作者建议用“pipeline data”，因为它看来不含歧义。临床试验术语的全面讨论见 Asikanius et al. (2025)。

---

## 案例：DMC 面对管线数据

> **教学构造，非原书数据。** 试验规模沿用 §14.3 的设计参数，但下面的 $Z$ 值与决策结果是构造的，不对应任何真实试验；边界与决策规则按本章方法设定，数值仅用于演示判断逻辑。

某三项期中分析的试验，主要终点在治疗后 4 周测量，入组速度 4 人/周，最大样本量 96，管线 16 人，信息量水平与 §14.3 的高胆固醇血症试验相同。设计采用方法 3，$\alpha=0.025$，目标功效 $0.9$，边界为

$$
\begin{aligned}
(a_1,b_1)&=(-0.380,\,2.362),\quad c_1=1.96,\\
(a_2,b_2)&=(0.682,\,2.222),\quad c_2=1.96,\quad c_3=2.049.
\end{aligned}
$$

DMC 在第二次期中分析看到 $Z_2=2.34$，越过 $b_2=2.222$，按规则停止入组，进入决策分析 2。管线数据回来后，$\tilde Z_2=1.91$，低于 $c_2=1.96$。DMC 面临三个选择：

| 选择 | 统计后果 | 评价 |
|---|---|---|
| 按规则接受 $H_0$ | Ⅰ 类错误保持 $0.025$ | 正确；$1.91$ 是包含管线数据的最终证据 |
| 忽略管线数据，按 $Z_2=2.34$ 拒绝 | Ⅰ 类错误高于名义值 | 错误；等于在决策分析又看了一次却没调整 |
| 重新开启入组，再攒数据 | 样本空间改变，原设计失效 | 不可取；除非协议预先允许 |

这个案例的关键不是“$1.91$ 是否可惜”，而是：**$Z_2=2.34$ 是一个被选择出来的极端值**。在 $\theta=0$ 下，给定 $Z_2=2.34$，$\tilde Z_2$ 的条件均值约为

$$
\sqrt{\mathcal I_2/\tilde{\mathcal I}_2}\times2.34
=\sqrt{6.75/8.75}\times2.34
=0.878\times2.34=2.055,
$$

条件标准差约 $\sqrt{1-0.878^2}=0.478$。所以 $\tilde Z_2$ 落到 $1.96$ 以下并不罕见：

$$
\Pr(\tilde Z_2<1.96\mid Z_2=2.34)=\Phi\!\left(\frac{1.96-2.055}{0.478}\right)=\Phi(-0.20)\approx0.42.
$$

换句话说，**即使真实疗效足以让 $Z_2$ 越过 $2.222$，也有大约四成的概率在管线数据回来后落到 $1.96$ 以下**。这不是“治疗无效”，而是“期中结果太极端，回归到均值”。设计用 $c_2=1.96$ 而不是 $b_2=2.222$ 来判断最终证据，正是为了处理这种回归。

反过来，若 DMC 在期中 1 看到 $Z_1=-0.40$，低于 $a_1=-0.380$，按规则停止入组（无效性停止），但决策分析 1 的 $\tilde Z_1=2.05$，高于 $c_1=1.96$，则按规则**拒绝 $H_0$**。这看起来“反直觉”：期中都无效了，怎么最后又有效？原因是管线数据提供了新的信息，而决策边界 $c_1$ 本来就是为“停止后仍可能拒绝”设计的。方法 3 把 $c_1$ 固定在 $1.96$，正是为了让这种“ rescue ”仍然受到 Ⅰ 类错误的约束。

> **讨论：** 如果你在 DMC 会议上听到“期中都停了，怎么还能阳性”，正确的回答不是“这不可能”，而是“请看协议里的决策边界 $c_k$ 与管线数据的处理规则”。如果协议没有预先写清楚，事后无论怎么解释都缺乏说服力。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 14.1　管线算术</div>
<p>某试验最大样本量 $n_{\max}=100$，入组速度 $r=5$ 人/周，主要终点在治疗后 $\Delta T=6$ 周测量。取 $K=3$。</p>
<p>(a) 求 $T_{\max}$、管线人数 $m$、$m/n_{\max}$。<br>
(b) 按 (14.6) 求两个期中分析时点（不必取整），并求对应的决策分析时点。<br>
(c) 若在第一个期中分析停止入组，已入组多少人？已观测多少人？</p>
<details><summary>展开答案</summary>
<div><p>(a) $T_{\max}=100/5=20$ 周；$m=5\times6=30$；$m/n_{\max}=0.30$。</p>
<p>(b) $T_1=6+(20-6)/3=10.67$ 周，$T_2=6+2(20-6)/3=15.33$ 周；决策分析在 $16.67$ 与 $21.33$ 周，最终在 $26$ 周。</p>
<p>(c) 已入组 $5\times10.67\approx53$ 人；已观测 $5\times(10.67-6)\approx23$ 人；管线约 $30$ 人。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.2　固定样本量</div>
<p>设 $\sigma^2=3$，$\delta=1.2$，单侧 $\alpha=0.025$，目标功效 $0.9$。求每组与总的固定样本量，并向上取偶数。</p>
<details><summary>展开答案</summary>
<div><p>每组
$$
n_{\text{arm}}=\frac{2\sigma^2(z_{1-\alpha}+z_{1-\beta})^2}{\delta^2}
=\frac{2\times3\times(1.9600+1.2816)^2}{1.2^2}
=\frac{6\times10.5074}{1.44}=43.78.
$$
向上取整为 44 人/组，总样本量 88。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.3　从观测数到信息量</div>
<p>某两臂等分配试验，$\sigma^2=2$。期中分析时已观测 64 个主要终点，管线中还有 12 人。求 $\mathcal I_k$ 与 $\tilde{\mathcal I}_k$，以及相关系数 $\sqrt{\mathcal I_k/\tilde{\mathcal I}_k}$。</p>
<details><summary>展开答案</summary>
<div><p>$\mathcal I_k=64/(4\times2)=8$；$\tilde{\mathcal I}_k=(64+12)/8=9.5$。相关系数
$\sqrt{8/9.5}=0.918$。管线只增加 1.5 个单位的信息，但因为相关高，决策分析对期中结果很敏感。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.4　$K=2$ 的规则</div>
<p>写出 $K=2$ 的 DRGST 规则，并解释：为什么在期中 1 因 $Z_1\le a_1$ 停止入组后，决策分析仍可能拒绝 $H_0$？</p>
<details><summary>展开答案</summary>
<div><p>规则见 (14.2)：分析 1 若 $Z_1\le a_1$ 或 $Z_1\ge b_1$，停止入组并进入决策分析 1；否则继续到决策分析 2。决策分析 $k=1,2$ 若 $\tilde Z_k\ge c_k$ 拒绝，否则接受。</p>
<p>因为决策分析用的是 $\tilde Z_1$，它包含管线数据，与 $Z_1$ 相关但不相等。$Z_1$ 低只说明“已观测部分”低；管线数据可能把 $\tilde Z_1$ 推过 $c_1$。规则允许这种“无效性停止后仍拒绝”，但 $c_1$ 是按 Ⅰ 类错误校准的，所以不会失控。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.5　条件分布</div>
<p>设 $\mathcal I_k=4$，$\tilde{\mathcal I}_k=9$，$\theta=0$。求 $\tilde Z_k\mid Z_k=2.0$ 的均值与标准差；并求 $\Pr(\tilde Z_k<1.96\mid Z_k=2.0)$。</p>
<details><summary>展开答案</summary>
<div><p>相关系数 $\rho=\sqrt{4/9}=2/3$。条件均值 $=\rho\times2.0=1.333$；条件标准差 $=\sqrt{1-4/9}=\sqrt{5}/3=0.745$。
$$
\Pr(\tilde Z_k<1.96)=\Phi\!\left(\frac{1.96-1.333}{0.745}\right)=\Phi(0.842)\approx0.80.
$$
也就是说，即使期中 $Z=2.0$，在 $\theta=0$ 下仍有约 80% 的概率在决策分析落到 $1.96$ 以下。这个例子说明“期中显著、最终不显著”在零假设下很常见。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.6　Ⅰ 类错误的积分</div>
<p>写出 $K=3$ 时 Ⅰ 类错误的表达式 (T14.2)，并说明：为什么不能把“停在期中 1”当作条件，直接用 $\tilde Z_1$ 的边际正态分布算概率？</p>
<details><summary>展开答案</summary>
<div><p>(T14.2) 对 $k=1,2$ 的“继续到 $k-1$、在 $k$ 停止、决策拒绝”路径求和，再加上“继续到 2、最终拒绝”。</p>
<p>“停在期中 1”是对 $Z_1$ 的选择事件；给定这个事件，$Z_1$ 的分布是被截断的，$\tilde Z_1$ 的分布也随之改变。若用 $\tilde Z_1$ 的无条件边际正态，会忽略“只有 $Z_1$ 越界才进入决策分析 1”这一选择，算出的概率既不是 Ⅰ 类错误，也不是条件功效。正确做法是在无条件联合分布下对停止区域积分。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.7　方法 1 与方法 2</div>
<p>比较方法 1 与方法 2：哪一个的 $c_k$ 通常更低？哪一个的 Ⅱ 类错误通常更接近目标？为什么？</p>
<details><summary>展开答案</summary>
<div><p>方法 1 先用忽略管线数据的边界把 Ⅰ、Ⅱ 类错误花到 $f,g$，再用 $c_k$ 把 Ⅰ 类错误“守住”，所以 Ⅱ 类错误会低于 $g$，功效略高；$c_k$ 通常更低（更容易拒绝）。方法 2 用 $b_k$ 守住 Ⅰ 类，再用 $a_k,c_k$ 同时把 Ⅰ、Ⅱ 类错误调到 $f,g$，所以 Ⅱ 类错误更接近目标，$c_k$ 通常更高。代价是方法 2 的无效性边界 $a_k$ 可能更保守，早期停止更少。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.8　$c_k<1.96$ 的尴尬</div>
<p>设某设计 $c_1=1.90$，最终 $\tilde Z_1=1.93$。设计说“拒绝”，单次 5% 检验说“不拒绝”。这算设计错误吗？如果你在审评会上，会问哪些问题？</p>
<details><summary>展开答案</summary>
<div><p>不算数学错误：设计的 Ⅰ 类错误是按 $(a_1,b_1,c_1)$ 整体校准的，$1.93>1.90$ 确实在拒绝域内。但它是一个沟通与解释问题：最终统计量低于常规 5% 门槛，却宣称阳性，读者难以信服。</p>
<p>审评会应问：(1) $c_1=1.90$ 是否在协议中预先规定？(2) 设计的 Ⅰ 类错误如何计算，是否计入管线数据与多次查看？(3) 最终 P 值/置信区间是否按序贯设计调整？(4) 若把 $c_1$ 提高到 $1.96$，功效损失多少？方法 3 正是为了避免这种尴尬。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.9　消耗增量</div>
<p>设 $\alpha=0.025$，$\rho=1.2$，$t_1=0.3$，$t_2=0.6$。求 $f(t_1)$、$f(t_2)$ 与第二阶段增量。</p>
<details><summary>展开答案</summary>
<div><p>$f(t_1)=0.025\times0.3^{1.2}=0.025\times0.2356=0.00589$；$f(t_2)=0.025\times0.6^{1.2}=0.025\times0.5421=0.01355$；增量 $=0.00766$。注意 $f$ 在 $t=1$ 处才达到 $0.025$，所以前两个阶段只花掉约一半。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.10　期望样本量</div>
<p>设停在决策分析 1、2、3 的概率分别为 $p_1=0.30$、$p_2=0.40$，对应入组人数 $44,70,96$。求 $E(N)$，并与固定样本 $n_f=86$ 比较。若把 $N$ 误当成观测人数 $28,54,96$，结果差多少？</p>
<details><summary>展开答案</summary>
<div><p>$E(N)=44\times0.30+70\times0.40+96\times0.30=13.2+28+28.8=70.0$，是固定样本的 $81.4\%$。若误用 $28,54,96$：$28\times0.3+54\times0.4+96\times0.3=8.4+21.6+28.8=58.8$，低估约 $11.2$ 人。原因是停在期中 1 时已有 44 人入组，管线中的 16 人也是“已入组”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.11　短期终点的增益</div>
<p>设 $q=0.5$，$\tau=0.8$。按 (T14.8) 求信息增益倍数。若管线部分原本贡献 2 个单位信息，增益后是多少？</p>
<details><summary>展开答案</summary>
<div><p>$1+0.5\times0.8^2/(1-0.8^2)=1+0.5\times0.64/0.36=1+0.889=1.889$。管线部分从 2 个单位变为约 $3.78$ 个单位，增加约 $1.78$ 个单位。注意这是教学工作模型；原书联合 MLE 的数值会不同，但“$|\tau|$ 大、$q$ 大时增益大”的定性结论一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.12　批判性阅读</div>
<p>某申办方在 DRGST 停止后，把管线数据并入最终分析，报告“最终 $Z=1.88$，但按期中 $Z=2.40$ 仍宣称有效”。作为统计审评员，你会问哪些问题？请至少列出五个。</p>
<details><summary>展开答案</summary>
<div><p>参考问题：(1) 协议是否预先规定了决策边界 $c_k$ 与管线数据的处理方式？(2) 最终分析用的是 $\tilde Z_k$ 还是 $Z_k$？(3) Ⅰ 类错误是否按“停止 + 决策”两次看联合计算？(4) 管线人数与信息量是否按协议估计，实际偏差多大？(5) 最终 P 值/置信区间是否按序贯设计调整？(6) 是否因为最终不显著而改了分析计划？(7) 管线数据是否完整，缺失/裁定延迟如何处理？(8) 若按方法 3，$c_k$ 是否不低于 $1.96$？</p></div>
</details>
</div>


---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 管线数据 | pipeline data | 已入组、已治疗，但主要终点尚未观测的数据 |
| 管线受试者 | pipeline subject | 处于管线中的受试者 |
| 延迟应答 | delayed response | 治疗开始后一段时间才测量的终点 |
| 延迟疗效 | delayed treatment effect | 治疗开始后一段时间才出现的组间差异，与延迟应答不同 |
| 延迟应答成组序贯检验 | delayed response group sequential test (DRGST) | 本章的核心设计 |
| 期中分析 | interim analysis | 决定是否继续入组 |
| 决策分析 | decision analysis | 看到管线数据后决定拒绝/接受 |
| 停止边界 | stopping boundary | $a_k,b_k$，作用在 $Z_k$ 上 |
| 决策边界 | decision boundary | $c_k$，作用在 $\tilde Z_k$ 上 |
| 信息量 | information level | $\mathcal I_k$ 或 $\tilde{\mathcal I}_k$；方差倒数 |
| 期中信息量 | interim information | $\mathcal I_k$，已观测终点的信息 |
| 决策信息量 | decision information | $\tilde{\mathcal I}_k$，含管线终点的信息 |
| 典型联合分布 | canonical joint distribution | 第 3 讲的联合正态结构 |
| 样本路径 | sample path | 一条可能的估计量序列 |
| 无条件分布 | unconditional distribution | 未以“停止”为条件的分布 |
| 条件分布 | conditional distribution | 给定停止事件后的分布；不能直接用于 Ⅰ 类错误 |
| 错误消耗函数 | error spending function | $f(t),g(t)$ |
| 最大信息量 | maximum information | $\mathcal I_{\max}$ |
| 方法 1/2/3 | Method 1/2/3 | 处理三个常数一个自由度的三种方式 |
| 非约束性无效边界 | non-binding futility boundary | 继续到最终时不“花掉” Ⅰ 类错误的无效边界 |
| 约束性无效边界 | binding futility boundary | 停止即视为已检验的无效边界 |
| 超额入组 | overrun | 有时指管线数据，有时指超过 $\mathcal I_{\max}$ 的观察；本章建议避免歧义 |
| 短期终点 | short-term endpoint | 较早可测的辅助终点 |
| 主要终点 | primary endpoint | 感兴趣的长程终点 |
| 替代终点 | surrogate endpoint | 用于代替主要终点的终点；本章的短期终点不必是正式替代终点 |
| 双变量正态 | bivariate normal | $(Y,X)$ 的联合分布 |
| 相关系数 | correlation coefficient | $\tau$ |
| 信息监查 | information monitoring | 用更新后的方差/相关信息重算信息量 |
| 样本量重新估计 | sample size re-estimation | 根据期中信息调整样本量 |
| 中位无偏估计 | median unbiased estimate | 序贯试验后的点估计 |
| 期望样本量 | expected sample size | $E_\theta(N)$ |
| 平均期望样本量 | average expected sample size | 对 $\theta$ 的先验平均 |
| 入组速度 | recruitment rate | $r$ |
| 随访延迟 | follow-up lag | $\Delta T$ |
| 事件裁定 | event adjudication | 终点事件的外部判定 |

## 易错点

- **把 $n_k$ 当成停止时的入组人数。** $n_k$ 是已观测终点数；停止入组时已入组 $n_k+m=\tilde n_k$。期望样本量用后者。停在期中 1 时 $N=44$，不是 $28$。
- **把 $\tilde{\mathcal I}_k$ 当成“再入组”带来的信息。** 管线受试者已经入组；$\tilde{\mathcal I}_k$ 是“等出来”的信息，不是“多招人”的信息。
- **在 $\mathcal I_k$ 的位置画 $c_k$。** $c_k$ 作用在 $\tilde Z_k$ 上，横坐标是 $\tilde{\mathcal I}_k$。图 14.2 的两套竖线不能混。
- **用条件分布算 Ⅰ 类错误。** “停在 $k$”是对 $Z_k$ 的选择；给定停止，分布被截断。必须在无条件联合分布下对停止区域积分。
- **以为“期中显著、最终不显著”说明治疗无效。** 这是回归到均值；在 $\theta=0$ 下很常见。设计用 $c_k$ 而不是 $b_k$ 判断最终证据。
- **以为管线数据是免费信息。** 它迟到、与期中数据相关、对功效的边际贡献随管线人数递减；管线越多，设计越接近固定样本。
- **把 $c_k$ 设得低于 $1.96$ 却不解释。** 数学上可以，沟通上很难；方法 3 固定 $c_k=1.96$ 就是为了避免“最终 $Z=1.93$ 却宣称显著”。
- **忘记最终 $c_K$ 只控制 Ⅰ 类错误。** $\theta=\delta$ 下的功效可能偏离 $1-\beta$；$\rho$ 要按实际设计搜索，不能照搬 $1.219$。
- **把 $\rho=1.219$ 当成通用常数。** 它依赖 $K$、信息量、管线人数、目标功效；换设计要重算。
- **把“延迟应答”与“延迟疗效”混为一谈。** 前者是测量延迟，后者是治疗效应随时间出现；设计含义不同。
- **把“管线数据”与“超额入组”混为一谈。** overrun 也指超过 $\mathcal I_{\max}$ 的观察；写协议时要用无歧义的词。
- **忽略事件裁定延迟。** 事件已发生但未裁定，也是管线数据；事件数与最终信息量都不确定。
- **在非约束性无效边界上套用方法 3。** 方法 3 的约束假设无效边界是约束性的；非约束性要另算（Baayen et al., 2025）。
- **用短期终点却不说明相关结构。** 增益来自 $\tau$ 与工作模型；若相关是假的，增益也是假的。
- **把 $I_k=\operatorname{Var}(\hat\theta)$ 照字面用。** 信息量是方差的倒数；原书此处有笔误。
- **停止后重新开启入组。** 本章假定不允许；若允许，样本空间与错误率都要重新设计。

## 复现说明

本讲的数值由 `code/chapter-14.R` 实际运行得到（R 4.6.0，base R，无外部包；运行约 24 秒）。脚本做四件事：

1. 按 $n/(4\sigma^2)$ 算信息量；
2. 用嵌套 `uniroot` 解方法 3 的边界（网格 $n=4001$）；
3. 用 $2\times10^6$ 条模拟路径检查 Ⅰ 类错误、功效与期望样本量（随机种子 `20261105`）；
4. 打印短期终点的教学工作模型增益表。

关键输出（本次运行）：

```
Fixed sample: per arm = 42.03; total = 84.06 -> 86
I1 = 3.50, I~1 = 5.50, I2 = 6.75, I~2 = 8.75, I~3 = 12.00
f(t1) = 0.005567, f(t2) = 0.012398, f(t2)-f(t1) = 0.006830
g(t1) = 0.022269, g(t2) = 0.049591, g(t2)-g(t1) = 0.027322
a1 = -0.3792, b1 = 2.3580
a2 = 0.6901, b2 = 2.2230, c3 = 2.0451
Type I = 0.0252; power = 0.9002
Book boundaries: Type I = 0.0251; power = 0.9001
Average E(N) = 70.55; 100 * Average E(N) / n_f = 82.04 (book 83.83)
```

差异说明：

- 边界与书中三位小数相差不超过 $0.019$；$a_1$ 对数值积分最敏感。
- 平均期望样本量重算 $82.04\%$，书中 $83.83\%$；差约 $1.8$ 个百分点。可能来源：分析时点取整、信息量取整、对 $\theta$ 的积分网格，以及书中效率曲线可能使用与 90% 功效例子略有不同的设计。定性结论（延迟设计保留约一半的节省）不受影响。
- 短期终点增益表是教学工作模型 (T14.8)，不是原书联合 MLE 的复现；原书没有给出可直接复算的增益表。

## 原书与译本问题

1. **§14.4 信息量定义。** 英文原文写 “$\mathcal I_k=\operatorname{Var}(\hat\theta^{(k)})$”，应为 $\mathcal I_k=1/\operatorname{Var}(\hat\theta^{(k)})$。否则信息量会随样本量增大而增大，与定义相反。译本照译。
2. **即时应答设计的“power 0.8”。** §14.3 末尾与图 14.5 标题都写即时应答设计“power 0.8 when $\theta=1$”，但同一试验的固定样本 $n_f=86$ 对应 90% 功效，延迟设计的目标也是 90%。这很可能是笔误（应为 0.9），或者效率曲线用的是另一套 80% 功效的设计。无论哪种，比较的定性结论不变；引用时要把这一点说清楚。
3. **译本把 $\tilde{\mathcal I}_k$ 写成 $\tilde{\mathcal Z}_k$。** 见 14.2 节；英文原书是 information level $\tilde I_k$。这是译本/OCR 问题，不是原书。
4. **理想化信息量与调整后信息量不完全一致。** (14.3)–(14.5) 给出 $m=16$、$K=3$ 时 $\mathcal I_1=3.333$、$\tilde{\mathcal I}_1=5.333$；书中例子为让两组人数相等，把时点调整为 11 与 17.5 周，得到 $3.5$ 与 $5.5$。正文说两者“等价”，实际有约 $0.17$ 的差异；这是取整带来的，不是错误，但读者容易对不上。
5. **边界三位小数与独立重算的差异。** $(a_1,b_1)$ 书中 $(-0.380,2.362)$，重算 $(-0.379,2.358)$；$(a_2,b_2)$ 书中 $(0.682,2.222)$，重算 $(0.690,2.223)$；$c_3$ 书中 $2.049$，重算 $2.045$。属于数值积分/取整差异，不影响设计。
6. **平均期望样本量的差异。** 书中 $83.83\%$，重算 $82.04\%$。若书中效率曲线使用 80% 功效的设计（如图 14.5 标题所说），这个差异就说得通；若使用 90% 设计，则差异来自取整与积分。建议在引用时注明“数值随设计目标与取整方式变化”。

## 复习清单

- [ ] 我能用自己的话定义 pipeline，并列出至少三种产生管线数据的机制。
- [ ] 我能写出 $K$ 阶段 DRGST 的规则 (14.1) 与 $K=2$ 的特例 (14.2)。
- [ ] 我能区分 $\mathcal I_k$ 与 $\tilde{\mathcal I}_k$，并说明为什么停止边界用前者、决策边界用后者。
- [ ] 我能写出 $\operatorname{Cov}(Z_j,\tilde Z_k)=\sqrt{\mathcal I_j/\tilde{\mathcal I}_k}$，并推出条件分布 (T14.1)。
- [ ] 我能解释“典型联合分布按列成立、但不以停止为条件”这句话。
- [ ] 我能写出 Ⅰ 类错误的积分 (T14.2)，并说明每一项对应哪条路径。
- [ ] 我能解释三个常数、两个约束、一个自由度的来历。
- [ ] 我能比较方法 1、2、3 的取舍，并说明方法 3 为什么把 $c_k$ 固定为 $1.96$。
- [ ] 我能写出累积约束 (T14.3)–(T14.5)，并说明最终 $c_K$ 只控制 Ⅰ 类错误。
- [ ] 我能由入组速度、延迟、分析时点算出 $\mathcal I_k,\tilde{\mathcal I}_k$。
- [ ] 我能复算高胆固醇血症试验的 $n_f=86$、$T_{\max}=24$、$m=16$、$3.5/5.5/6.75/8.75/12.0$。
- [ ] 我能解释为什么停在期中 1 时 $N=44$ 而不是 $28$。
- [ ] 我能复述 $\rho=1.219$ 下的边界，并说明 $c_3=2.049$ 为什么略高于 $1.96$。
- [ ] 我能用模拟或递推验证 Ⅰ 类错误约 $0.025$、功效约 $0.9$。
- [ ] 我能解释延迟设计为什么只保留即时应答设计约一半的样本量节省。
- [ ] 我能读懂图 14.4 的三条曲线，并说明 $m=50$ 时为什么接近固定样本。
- [ ] 我能写出双变量正态模型 (T14.7)，并说明 $\theta=\mu_{A,2}-\mu_{B,2}$。
- [ ] 我能解释短期终点的增益为什么随 $|\tau|$ 与 $q$ 增大，并说明 (T14.8) 是教学工作模型。
- [ ] 我能说明未知方差下的信息监查与样本量重新估计。
- [ ] 我能区分“延迟应答”与“延迟疗效”、“管线数据”与“超额入组”。
- [ ] 我能说出非约束性无效边界为什么不能直接套用方法 3。
- [ ] 我能在 DMC 场景中判断“期中有效、决策不显著”时该按规则接受还是拒绝，并说明理由。

> **下一讲**：[第 15 章　成组序贯分布的一般理论](15-distribution-theory.html) —— 这一章一直在用“典型联合分布”，但它是从哪来的？第 15 章把正态线性模型、未知方差的 $t$ 统计量、广义线性模型与渐近理论统一起来，说明为什么这套方法不只适用于“正态、已知方差”的教科书情形。
