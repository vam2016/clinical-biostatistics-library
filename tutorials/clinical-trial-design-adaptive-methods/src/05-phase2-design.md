# 第 5 章　Ⅱ 期试验设计

> Ⅱ 期试验回答一个很具体的问题：**这个药看起来有效吗，值不值得花大钱做 Ⅲ 期？** 本章把这个问题拆成四种语言：频率学派的两阶段假设检验（Gehan、Simon）、贝叶斯后验概率监测（Thall–Simon）、贝叶斯预测概率监测（Lee–Liu、BARPP），以及把毒性、疗效甚至发生时间一起建模的Ⅰ/Ⅱ期无缝设计。读这一讲时请始终分清三件事——**你在控制什么错误率、你在对什么未来数据取平均、你的比较基准是历史率还是随机对照**。

## 学习目标

读完这一讲，你应该能够：

1. 说明Ⅱ期在Ⅰ–Ⅲ期链条中的位置，区分Ⅱa/Ⅱb、单组/随机化Ⅱ期，并复述 RECIST 的 CR/PR/PD/SD 定义；
2. 写出 Gehan 两阶段“零应答即停止”的 $n_1$ 公式，并用例 5.1 复算总样本量 25；
3. 写出 Simon 两阶段设计的拒绝域、Ⅰ/Ⅱ类错误约束与 $E(N\mid H_0)$，解释最优设计与极小极大设计的区别；
4. 用 Beta-二项共轭推导 $\Pr(p_E>p_S+\delta\mid y)$，并据此构造后验概率停止边界 $L_n,U_n$；
5. 推导 Beta-二项预测分布与预测概率（PP），解释为什么 PP 依赖未来样本量 $N$ 而后验概率不依赖；
6. 区分后验概率监测与预测概率监测各自回答的问题，并说明二者在随机化Ⅱ期中的组合方式；
7. 写出两样本 $Z$ 统计量与“试验结束时拒绝 $H_0$”的预测概率，理解频率学派与完全贝叶斯两条路径的差别；
8. 解释 BARPP 的 $\lambda\mapsto\pi(\lambda,\gamma)$ 自适应随机化、$\gamma=0.5$、$0.1$–$0.9$ 限制与校准流程；
9. 用 Dirichlet-多项式模型处理毒性/疗效双变量二分类结局，写出边际 Beta、停止边界与联合模型的分工；
10. 写出二维/三维毒性–疗效比值比 $\omega_j$ 与 $\Omega_j$，说明“越小越理想”的几何含义；
11. 写出Ⅰ/Ⅱ期无缝设计的风险比、治愈率模型、Clayton copula 与 AUSC 准则，解释删失数据为什么既提供信息又带来风险；
12. 识别本章方法在样本量、先验敏感性、操作特性校准与可解释性上的限制。

## 先修检查

| 先修 | 在哪补 | 最小要求 |
|---|---|---|
| 二项分布与似然 | 3.1 | $Y\sim Bin(n,p)$，$P(y\mid p)$ |
| Beta-二项共轭 | 3.4.4 | $p\sim Beta(a,b)$，$y\mid p\sim Bin(n,p)$，后验 $Beta(a+y,b+n-y)$ |
| 假设检验 | 3.2 | Ⅰ/Ⅱ类错误、功效、拒绝域、边界值计算 |
| 正态近似 | 3.2 | 两比例 $Z$ 检验、合并方差 |
| Ⅰ期剂量探索 | 第 4 讲 | MTD、DLT、3+3、CRM 的“下一个剂量”逻辑 |
| 数值积分/枚举 | 3.5 | 一维积分、有限和、期望样本量 |

如果 Beta-二项不熟，先回看 3.4.4：本章所有贝叶斯计算都是“先验 Beta + 二项似然 → 后验 Beta”，再在这个后验上做积分或预测。如果假设检验不熟，先记住一句话：**α 是“药无效时误判有效”的概率，power 是“药达到 $p_1$ 时正确判有效”的概率**；本章的 Simon 设计就是把这两条约束写成两个等式。

---

## 5.0 Ⅱ 期在药物开发中的位置

Ⅱ 期试验在Ⅰ期初步确认安全性与耐受性之后进行，主要评价**治疗效应**以及推荐剂量下的作用程度。它的样本量通常在 30–200 人之间，远大于Ⅰ期，又远小于Ⅲ期。若新药在开发中失败，最常见的就是在Ⅱ期发现“没有预期那么有效”或“毒性太强”——这是**作者观点**，也是肿瘤药物开发的经验总结，不是一条统计定律。

Ⅱ 期常进一步分为：

- **Ⅱa 期**：评价药物是否具有值得进一步研究的抗疾病活性，常用于没有现成标准治疗可比的情形；
- **Ⅱb 期**：更接近Ⅲ期，评价有效性，并要求与至少一种标准治疗比较。

**教学补充**：Ⅱa/Ⅱb 的边界在不同机构、不同疾病领域并不统一，有的方案根本不用这两个词。考试或方案写作时，应以方案定义为准，不要把“Ⅱa = 单组、Ⅱb = 随机”当成硬规则。

肿瘤Ⅱ期的短期终点常是**二分类的临床应答**。以靶病灶最长径之和相对于基线的变化来定义：

- **完全缓解（complete response, CR）**：所有靶病灶均不可再检出；
- **部分缓解（partial response, PR）**：靶病灶缩小至少 30%；
- **疾病进展（progressive disease, PD）**：出现一个或多个新病灶，或靶病灶增大至少 20%；
- **疾病稳定（stable disease, SD）**：缩小不足以判 PR，增大也不足以判 PD。

这些阈值来自 RECIST 一类标准；**领域共识**是：Ⅱ期终点必须能在治疗后较短时间内测量，否则试验周期会被随访拖长，失去“快速筛选”的意义。作者在印刷页 116 特别强调这一点。

单组Ⅱ期把新疗法的应答率与**标准应答率或历史数据**比较。它便宜、快，但比较基准不是同期随机对照，患者群体、评估标准、支持治疗都可能随时间变化。随机化Ⅱ期把患者分到试验药与标准治疗（或不同剂量），能消除一部分偏倚，代价是样本量更大、实施更复杂。第 7 章会专门讲随机化；本章 5.5–5.6 先讲随机化Ⅱ期中的预测监测与自适应随机化。

本章的地图：

| 节 | 问题 | 工具 | 比较基准 |
|---|---|---|---|
| 5.1 Gehan | 有没有“一丝”活性？ | 零应答停止 | 固定最低应答率 |
| 5.2 Simon | 在 α/β 约束下，两阶段怎么设计？ | 精确二项枚举 | $p_0$ vs $p_1$ |
| 5.3 后验监测 | 当前数据下，新药优于标准的概率多大？ | Beta 后验 | 历史标准率 $p_S$ |
| 5.4 预测监测 | 照这样做到 $N$，最终会得出什么结论？ | Beta-二项预测 | 历史标准率 $p_S$ |
| 5.5 随机化预测 | 两臂试验要不要提前停？ | 两样本 $Z$ + 预测 | 同期对照 |
| 5.6 BARPP | 能不能让更多患者进更优臂？ | 自适应随机化 + PP | 同期对照 |
| 5.7 双变量 | 毒性和疗效一起看，何时停？ | Dirichlet-多项式 | 历史毒性与有效率 |
| 5.8 Ⅰ/Ⅱ期 | 剂量探索能否同时看疗效？ | 比值比等值线 | 剂量–风险–获益 |
| 5.9 TTE Ⅰ/Ⅱ期 | 发生时间的信息怎么用？ | Weibull/治愈/copula | 剂量–时间曲线 |

---

## 5.1 Gehan 两阶段设计

### 5.1.1 直觉与规则

两阶段设计的直觉是：**不要等到试验结束才发现药没用**。如果在第一阶段就看不到任何应答，继续给患者用这个药既不伦理，也浪费资源。Gehan（1961）的规则极简：

- 第一阶段治疗 14 例；
- 若 14 例中**无一例**应答，停止，判定无前景；
- 若至少 1 例应答，进入第二阶段，再入组更多患者。

为什么是 14？设最低有临床意义的应答率是 $p=0.2$。若真实 $p\ge 0.2$，那么 $n_1$ 例全部无应答的概率至多为 $0.8^{n_1}$。令

\[
\Pr(Y=0\mid p=0.2)=0.8^{n_1}=0.05,
\]

解得 $n_1=\log(0.05)/\log(0.8)=13.43$，向上取整为 14。也就是说，如果药至少有 20% 的应答率，14 例中至少看到 1 例应答的概率约为 $1-0.8^{14}=0.956$。

更一般地，若最低可接受应答率为 $p$，第一阶段样本量为

\[
n_1=\frac{\log(0.05)}{\log(1-p)}.
\]

印刷页 118 给出这个公式。注意它对 $p$ 的依赖是非线性的：$p$ 越小，需要的 $n_1$ 越大。

### 5.1.2 例 5.1：第二阶段要补多少人

设 $p=0.2$ 是最低临床关注水平，希望应答率估计的标准误为 0.1。第一阶段 $n_1=14$，若观察到 $y_1=5$ 例应答，则

\[
\hat p_1=\frac{5}{14}=0.3571,\qquad
\widehat{\mathrm{SE}}=\sqrt{\frac{\hat p_1(1-\hat p_1)}{14}}=0.1281.
\]

为保守起见，取 75% 置信区间的上界

\[
\hat p=\hat p_1+1.15\times \widehat{\mathrm{SE}}
=0.3571+1.15\times0.1281=0.5044.
\]

这里 1.15 是标准正态的 $87.5\%$ 分位数 $z_{0.875}=1.1503$，对应**双侧 75% 中心区间**的上界；印刷页 119 说“75% 置信区间的上界”，指的是这个中心区间。

再令

\[
\sqrt{\frac{\hat p(1-\hat p)}{n}}=0.1,
\]

解得

\[
n=\frac{0.5044\times0.4956}{0.01}=24.998\approx 25.
\]

所以第二阶段还需 $n_2=25-14=11$ 例，总样本量 25。这个数字是**为了估计精度**，不是为了控制 $\alpha$ 或 power；Gehan 设计本身没有正式的Ⅰ/Ⅱ类错误约束。

> **教学补充**：Gehan 的“14 例”只保证“若 $p\ge0.2$，至少有 95% 机会看到一例应答”。它不保证：
> 1. 若 $p<0.2$，试验一定停（低应答率下仍可能看到一例而继续）；
> 2. 最终应答率估计有指定的精度（第二阶段的 $n_2$ 是另外算的）；
> 3. Ⅰ类错误或功效达到某个目标。
>
> 因此不要把 Gehan 设计当成“α=0.05 的检验”。它是一个**无效性筛查规则**，适合早期、资源有限、只想快速排除“完全没戏”的药物。

### 5.1.3 什么时候不该用 Gehan

- 药物起效慢，14 例的随访窗口内看不到应答：会错误停止；
- 应答率很低但仍有临床价值（例如 5% 的难治性疾病）：14 例几乎必然零应答，设计没有区分力；
- 需要估计应答率或做剂量–反应：Gehan 不提供这些；
- 历史标准率不确定：单组比较本身有偏倚。

---

## 5.2 Simon 最优与极小极大两阶段设计

### 5.2.1 假设与拒绝域

Simon（1989）把两阶段试验放进假设检验框架。设试验药应答率为 $p$，临床不感兴趣的率为 $p_0$，期望达到的率为 $p_1>p_0$：

\[
H_0:p\le p_0 \quad \text{versus}\quad H_1:p\ge p_1.
\]

第一阶段入组 $n_1$ 例，观察到 $Y_1=y_1$ 例应答：

- 若 $y_1\le r_1$，停止，接受 $H_0$，判定无前景；
- 若 $y_1>r_1$，进入第二阶段，再入组 $n_2$ 例，观察到 $Y_2=y_2$；
- 试验结束时，若 $y_1+y_2\le r$，接受 $H_0$；否则拒绝 $H_0$，判定有前景。

拒绝域是

\[
\{y_1>r_1\}\cap\{y_1+y_2>r\}.
\]

极端情形 $y_1>r$ 时，第一阶段结束即可判定有前景，不需要第二阶段；这个情形已经包含在拒绝域里，因为 $y_1+y_2\ge y_1>r$。

在 $p=p_0$ 处控制Ⅰ类错误，在 $p=p_1$ 处控制Ⅱ类错误：

\[
\Pr\{(Y_1>r_1)\cap(Y_1+Y_2>r)\mid p=p_0\}=\alpha,
\]
\[
\Pr\{(Y_1>r_1)\cap(Y_1+Y_2>r)\mid p=p_1\}=1-\beta.
\]

由 $Y_1\perp Y_2$ 且 $Y_k\sim Bin(n_k,p)$，拒绝概率为

\[
\begin{aligned}
&\Pr\{(y_1>r_1)\cap(y_1+y_2>r)\mid p\}\\
&\quad =\sum_{y_1=r_1+1}^{n_1}\sum_{y_2=r-y_1+1}^{n_2}
\binom{n_1}{y_1}p^{y_1}(1-p)^{n_1-y_1}
\binom{n_2}{y_2}p^{y_2}(1-p)^{n_2-y_2}.
\end{aligned}
\]

这就是原书式 (5.1) 下方的求和。实际计算时，内层用二项尾概率 $1-F_{Bin(n_2,p)}(r-y_1)$ 即可。

> **教学补充**：为什么只在 $p_0$ 和 $p_1$ 两个点算？因为二项分布的拒绝概率随 $p$ 单调递增（单调似然比性质），所以 $\sup_{p\le p_0}\Pr(\text{拒绝}\mid p)=\Pr(\text{拒绝}\mid p_0)$；同理，$p\ge p_1$ 时功效在 $p_1$ 处最小。把边界值算住，就控制了整个区域。这个单调性在 Simon 设计里成立，但不是所有自适应设计都成立；遇到非单调设计，必须做全参数空间的搜索或模拟。

### 5.2.2 两个最优性准则

满足 α/β 约束的 $(n_1,n_2,r_1,r)$ 有很多组。Simon 用两个附加准则选一组：

- **最优设计（optimal）**：最小化 $E(N\mid H_0)$，即药物无效时的期望样本量；
- **极小极大设计（minimax）**：最小化最大样本量 $n=n_1+n_2$。

在 $H_0$ 下，只有第一阶段应答数落在 $r_1+1,\ldots,r$ 之间才会进入第二阶段，因此

\[
E(N\mid H_0)=n_1+n_2\Pr(r_1+1\le Y_1\le r\mid p=p_0).
\]

**注意**：极小极大设计不是“最小化期望样本量”，而是“先把最坏情况的 $n$ 压到最小”；在最大 $n$ 相同的设计之间，通常再用 $E(N\mid H_0)$ 打破平局。原书表 5.1 的极小极大设计就是在这个意义下选的。

### 5.2.3 表 5.1 的四个设计

原书表 5.1（印刷页 121）给出两组设计参数下的最优/极小极大设计。下表用精确二项计算复算，α、power、$E(N\mid H_0)$ 与书中数字一致（四舍五入）：

| 参数 $(\alpha,\beta,p_0,p_1)$ | 设计 | $n_1$ | $r_1$ | $n_2$ | $n$ | $r$ | 实际 $\alpha$ | 实际 power | $E(N\mid H_0)$ | 提前停止概率 |
|---|---|---|---|---|---|---|---|---|---|---|
| $(0.05,0.1,0.1,0.3)$ | 最优 | 18 | 2 | 17 | 35 | 6 | 0.0474 | 0.9016 | 22.51 | 0.734 |
| $(0.05,0.1,0.1,0.3)$ | 极小极大 | 22 | 2 | 11 | 33 | 6 | 0.0409 | 0.9018 | 26.13 | 0.620 |
| $(0.10,0.1,0.2,0.4)$ | 最优 | 17 | 3 | 20 | 37 | 10 | 0.0948 | 0.9033 | 26.02 | 0.549 |
| $(0.10,0.1,0.2,0.4)$ | 极小极大 | 19 | 3 | 17 | 36 | 10 | 0.0861 | 0.9024 | 28.26 | 0.455 |

读法：以第一行最优设计为例，若前 18 例中应答不超过 2 例，停止；否则再入组 17 例；若 35 例中总应答不超过 6 例，判无前景，否则判有前景。实际 α 是 0.0474，略低于名义 0.05；power 是 0.9016，略高于 0.90。这种“略保守”是离散二项设计的常态——你不可能刚好卡在 0.05。

**例 5.2**（印刷页 121）就是逐字解读这个设计。作者还提醒：样本量上限若设得太小（比如小于 35），枚举可能找不到同时满足 α/β 的设计；实际搜索要把上限放宽，再按准则选。

### 5.2.4 交互演示：设计参数如何改变运行特性

下面的图把四个设计参数变成可拖动的量。先选一个预设，再改 $n_1,r_1,n_2,r$，观察曲线在 $p_0$ 和 $p_1$ 处的高度，以及期望样本量。曲线是**拒绝 $H_0$ 的概率**，不是 power 曲线以外的什么东西；在 $p_0$ 处它是 α，在 $p_1$ 处它是 power。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.1　Simon 两阶段设计的运行特性</p>
    <p class="viz-sub">选择预设或拖动参数；曲线为拒绝 $H_0$ 的概率。数据为按式 (5.1) 的精确二项计算，非原书模拟。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="s5-preset">设计预设</label>
        <select id="s5-preset">
          <option value="opt1">最优：p0=0.10, p1=0.30</option>
          <option value="min1">极小极大：p0=0.10, p1=0.30</option>
          <option value="opt2">最优：p0=0.20, p1=0.40</option>
          <option value="min2">极小极大：p0=0.20, p1=0.40</option>
          <option value="custom">自定义</option>
        </select>
      </div>
      <div class="ctl">
        <label for="s5-n1">阶段 1 样本量 $n_1$ <output id="s5-n1-out">18</output></label>
        <input type="range" id="s5-n1" min="5" max="30" step="1" value="18">
      </div>
      <div class="ctl">
        <label for="s5-r1">阶段 1 停止界 $r_1$ <output id="s5-r1-out">2</output></label>
        <input type="range" id="s5-r1" min="0" max="15" step="1" value="2">
      </div>
      <div class="ctl">
        <label for="s5-n2">阶段 2 样本量 $n_2$ <output id="s5-n2-out">17</output></label>
        <input type="range" id="s5-n2" min="0" max="30" step="1" value="17">
      </div>
      <div class="ctl">
        <label for="s5-r">总停止界 $r$ <output id="s5-r-out">6</output></label>
        <input type="range" id="s5-r" min="0" max="40" step="1" value="6">
      </div>
    </div>
    <div id="fig51"></div>
    <div class="viz-readout" id="readout51"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>拒绝 $H_0$ 的概率</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>$p_0$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>$p_1$</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>设计约束</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig51");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var preset = document.getElementById("s5-preset");
    var keys = ["s5-n1", "s5-r1", "s5-n2", "s5-r"];
    var els = {};
    keys.forEach(function (k) { els[k] = document.getElementById(k); });
    var outs = {};
    keys.forEach(function (k) { outs[k] = document.getElementById(k + "-out"); });

    var designs = {
      opt1: { p0: 0.10, p1: 0.30, alpha: 0.05, beta: 0.10, n1: 18, r1: 2, n2: 17, r: 6 },
      min1: { p0: 0.10, p1: 0.30, alpha: 0.05, beta: 0.10, n1: 22, r1: 2, n2: 11, r: 6 },
      opt2: { p0: 0.20, p1: 0.40, alpha: 0.10, beta: 0.10, n1: 17, r1: 3, n2: 20, r: 10 },
      min2: { p0: 0.20, p1: 0.40, alpha: 0.10, beta: 0.10, n1: 19, r1: 3, n2: 17, r: 10 }
    };
    var current = designs.opt1;

    function val(id) { return parseInt(document.getElementById(id).value, 10); }
    function rejProb(n1, n2, r1, r, p) {
      var s = 0;
      for (var y1 = r1 + 1; y1 <= n1; y1++) {
        var need = r - y1;
        var tail = need < 0 ? 1 : (need >= n2 ? 0 : 1 - C.pbinom(need, n2, p));
        s += C.dbinom(y1, n1, p) * tail;
      }
      return s;
    }
    function expN(n1, n2, r1, r, p) {
      return n1 + n2 * (C.pbinom(r, n1, p) - C.pbinom(r1, n1, p));
    }
    function syncInputs(d) {
      els["s5-n1"].value = d.n1; els["s5-r1"].value = d.r1;
      els["s5-n2"].value = d.n2; els["s5-r"].value = d.r;
    }
    function readInputs() {
      var n1 = val("s5-n1"), r1 = val("s5-r1");
      var n2 = val("s5-n2"), r = val("s5-r");
      if (r1 > n1) { r1 = n1; els["s5-r1"].value = r1; }
      if (r > n1 + n2) { r = n1 + n2; els["s5-r"].value = r; }
      if (r < r1) { r = r1; els["s5-r"].value = r; }
      els["s5-r1"].max = n1;
      return { n1: n1, r1: r1, n2: n2, r: r };
    }
    function render() {
      var d = readInputs();
      keys.forEach(function (k) {
        var id = k.replace("s5-", "");
        var v = d[id === "n1" ? "n1" : id === "r1" ? "r1" : id === "n2" ? "n2" : "r"];
        outs[k].textContent = v;
      });
      var sc = current;
      var a0 = rejProb(d.n1, d.n2, d.r1, d.r, sc.p0);
      var a1 = rejProb(d.n1, d.n2, d.r1, d.r, sc.p1);

      host.innerHTML = "";
      var chart = new C.Chart(host, {
        height: 300,
        xLabel: "真实应答率 p",
        yLabel: "拒绝 H0 的概率",
        xDomain: [0, 0.8],
        yDomain: [0, 1],
        xTicks: 8,
        yTicks: 5
      });
      chart.setScales([0, 0.8], [0, 1]).axes();
      var pts = [];
      for (var i = 0; i <= 160; i++) {
        var p = i / 200;
        pts.push([p, rejProb(d.n1, d.n2, d.r1, d.r, p)]);
      }
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      chart.vline(sc.p0, { color: "var(--series-2)", dash: "3 4", label: "p0" });
      chart.vline(sc.p1, { color: "var(--series-3)", dash: "3 4", label: "p1" });
      chart.hline(sc.alpha, { color: "var(--line-strong)", dash: "2 4" });
      chart.hline(1 - sc.beta, { color: "var(--line-strong)", dash: "2 4" });
      chart.dots([[sc.p0, a0], [sc.p1, a1]], { color: "var(--series-1)", r: 4 });

      document.getElementById("readout51").textContent =
        "实际 α = " + C.fmt(a0, 4) + "（目标 ≤ " + sc.alpha.toFixed(2) + "）；" +
        "power = " + C.fmt(a1, 4) + "（目标 ≥ " + (1 - sc.beta).toFixed(2) + "）。" +
        "E[N|p0] = " + C.fmt(expN(d.n1, d.n2, d.r1, d.r, sc.p0), 2) +
        "；E[N|p1] = " + C.fmt(expN(d.n1, d.n2, d.r1, d.r, sc.p1), 2) +
        "；最大 N = " + (d.n1 + d.n2) +
        "；p0 下第一阶段即停止的概率 = " + C.fmt(C.pbinom(d.r1, d.n1, sc.p0), 3) + "。";
    }

    preset.addEventListener("change", function () {
      if (preset.value !== "custom") {
        current = designs[preset.value];
        syncInputs(current);
      }
      render();
    });
    keys.forEach(function (k) {
      els[k].addEventListener("input", function () {
        preset.value = "custom";
        render();
      });
    });
    render();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 5.2.5 设计选择中的现实问题

- **最优 vs 极小极大**：最优设计在药无效时更省患者，但最大样本量更大；极小极大把最坏情况压小，代价是无效时多入组。若药物很可能无效、且你更在意总暴露，选最优；若样本量上限是硬约束（预算、时间），选极小极大。
- **离散性**：实际 α 往往低于名义值，power 往往高于目标；报告时要写实际值，不要只写“α=0.05, power=90%”。
- **搜索上限**：枚举必须在足够大的 $(n_1,n_2)$ 范围内进行；上限太小会漏掉可行设计。
- **多组/多终点**：Simon 设计只控制单组、单终点；若同时看多个终点或后来做子组分析，α 不再受控。

---

## 5.3 用后验概率监测Ⅱ期试验

### 5.3.1 Beta 先验与后验

从这一节起转向贝叶斯。设试验药应答率 $p_E$，标准治疗应答率 $p_S$，分别取

\[
p_E\sim Beta(\alpha_E,\beta_E),\qquad p_S\sim Beta(\alpha_S,\beta_S).
\]

若历史数据是 40 例中 8 例应答，可以把 $p_S$ 的先验均值放在 $8/40=0.2$，但**扩大方差**以折减历史数据。例如 $p_S\sim Beta(4,16)$ 的均值是 0.2，等价样本量是 $4+16=20$，相当于把 40 例历史数据折半。试验药的信息少，先验应更模糊；$p_E\sim Beta(0.4,1.6)$ 的均值 0.2，等价样本量只有 2，表示“几乎不知道”。

**教学补充**：等价样本量（prior sample size）是 $\alpha+\beta$。它不是“先验里有几个患者”的字面意思，而是一个便于沟通的标度：$Beta(4,16)$ 对后验的影响大约相当于 20 个虚拟患者。历史数据折减多少，取决于你对历史可比性的信心；这是一个**主观但可审计**的选择，应在方案中写清楚。

### 5.3.2 后验概率

在 $n$ 例中观察到 $y$ 例应答，$Y\mid p_E\sim Bin(n,p_E)$。由共轭性，

\[
p_E\mid y\sim Beta(\alpha_E+y,\beta_E+n-y).
\]

我们关心

\[
\Pr(p_E>p_S+\delta\mid y)
=\int_0^{1-\delta}\{1-F(p+\delta;\alpha_E+y,\beta_E+n-y)\}f(p;\alpha_S,\beta_S)\,dp,
\]

其中 $f(\cdot;\alpha,\beta)$ 是 Beta 密度，$F(\cdot;\alpha,\beta)$ 是 Beta 累积分布函数，$\delta$ 是新药相对标准药的最小可接受增量。这个积分就是“在给定当前数据后，新药真实应答率比标准药高出至少 $\delta$ 的后验概率”。

### 5.3.3 停止边界

设上、下切点 $\theta_U\in[0.95,0.99]$、$\theta_L\in[0.01,0.05]$。对每个 $n$：

- $U_n$：满足 $\Pr(p_E>p_S\mid y)\ge\theta_U$ 的最小整数 $y$；
- $L_n$：满足 $\Pr(p_E>p_S+\delta\mid y)\le\theta_L$ 的最大整数 $y$。

决策规则：

- 若 $y\ge U_n$，停止并宣布有前景；
- 若 $y\le L_n$，停止并宣布无前景；
- 若 $L_n<y<U_n$ 且 $n<N$，继续治疗下一例；
- 若到 $N$ 仍未越过任何边界，试验**结论未定**（inconclusive）。

**注意**：单组Ⅱ期中，研究者很少真的因为 $y\ge U_n$ 而停止——让更多患者从“好药”获益是更常见的考虑。因此实际方案常常只实施无效性停止，把 $\theta_U$ 设为 1（永不因优效停止）。这时“没有因无效停止”不等于“已证明有效”，到 $N$ 仍可能结论未定。

### 5.3.4 例 5.3：两个后验监测设计

**设计 1**：$p_S\sim Beta(15,35)$，$p_E\sim Beta(0.6,1.4)$，$N=40$，$\theta_L=0.05$，$\delta=0$。逐例监测，得到的无效性边界为

| $n$ | 6 | 13 | 18 | 24 | 29 | 35 | 40 |
|---|---|---|---|---|---|---|---|
| $L_n$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 |

读法：若前 6 例中 0 例应答，停止；若前 13 例中不超过 1 例应答，停止；……；若到 40 例仍不超过 6 例应答，判无前景。用 R 的数值积分复算，这些边界完全一致。

**设计 2**：$p_S\sim Beta(10,40)$，$p_E\sim Beta(0.4,1.6)$，$N=30$，$\theta_L=0.05$，$\delta=0$。书中给出

| $n$ | 7 | 19 | 29 | 30 |
|---|---|---|---|---|
| $L_n$ | 0 | 1 | 2 | 3 |

前三个边界可以复算；第四个有一个**值得注意的不一致**。按同一规则，$n=30,y=3$ 时

\[
\Pr(p_E>p_S\mid 3/30)=0.1116>0.05,
\]

所以 $L_{30}$ 应为 2，而不是 3。$n=30,y=2$ 时后验概率为 0.0439，才满足 $\le0.05$。书中的 3 相当于把最终分析切点放宽到约 $\theta_L=0.12$，或者把“最终分析”与“逐例停止边界”混在了一起。这个细节不影响前三个边界，但会影响“30 例 3 例应答即判无前景”的实际操作特性。详见“原书问题记录”。

### 5.3.5 后验监测的局限

- **先验敏感**：$p_S$ 的历史折减、$p_E$ 的模糊程度都会改变边界；方案必须预指定，不能看了数据再调。
- **不是频率学派错误率**：$\theta_L=0.05$ 不是Ⅰ类错误 0.05；它只是后验概率切点。若监管要求Ⅰ类错误，必须另外校准或做模拟。
- **多重监测**：逐例看后验概率并反复决策，会改变停止概率；边界不是固定样本的置信区间。
- **单组比较**：$p_S$ 是历史率，患者群体变化会带来偏倚；随机化Ⅱ期更稳健。

---

## 5.4 用预测概率监测Ⅱ期试验

### 5.4.1 从后验到后验预测

后验概率回答“当前数据下参数大于阈值的概率”；预测概率回答“如果照这样做到 $N$，最终会拒绝 $H_0$ 的概率”。后者需要把**未来数据**的随机性积分掉。

设当前已治疗 $n$ 例，观察到 $y$ 例应答，$p_E\sim Beta(\alpha_E,\beta_E)$，后验为 $Beta(\alpha_E+y,\beta_E+n-y)$。未来还有 $N-n$ 例，令 $X$ 为其中应答数。则

\[
X\mid y\sim \text{Beta-Bin}(N-n,\ \alpha_E+y,\ \beta_E+n-y),
\]

其概率质量函数为

\[
P(x\mid y)=\binom{N-n}{x}
\frac{B(\alpha_E+y+x,\ \beta_E+N-y-x)}
{B(\alpha_E+y,\ \beta_E+n-y)}.
\]

推导：把二项似然与 Beta 后验相乘，再对 $p$ 积分；Beta 函数把积分吃掉。若到试验结束观察到 $X=x$，则最终后验为

\[
p_E\mid (y,x)\sim Beta(\alpha_E+y+x,\ \beta_E+N-y-x).
\]

### 5.4.2 预测概率的定义

给定当前数据 $y$，若最终数据 $X=x$ 会使

\[
\Pr(p_E>p_S\mid y,x)\ge\theta_T,
\]

则判定试验药有前景。由于 $X$ 未观测，预测概率定义为

\[
\mathrm{PP}=\sum_{x=0}^{N-n}P(x\mid y)\,
I\{\Pr(p_E>p_S\mid y,x)\ge\theta_T\}.
\]

这就是原书式 (5.2)。$\theta_T$ 通常取 0.85–0.95。决策规则：

- 若 $\mathrm{PP}>\theta_U$，停止并宣布有前景；
- 若 $\mathrm{PP}<\theta_L$，停止并宣布无前景；
- 否则继续到 $N$。

### 5.4.3 为什么 PP 依赖 $N$

把式 (5.2) 中的示性函数去掉，得到

\[
\sum_{x=0}^{N-n}P(x\mid y)\Pr(p_E>p_S\mid y,x)
=\Pr(p_E>p_S\mid y),
\]

也就是当前后验概率，**不依赖 $N$**。但 PP 保留示性函数，它模拟的是“到 $N$ 时会不会越过决策阈值”，因此未来样本量 $N-n$ 会改变答案。

原书印刷页 126 的例子很直观：已治疗 22 例，只观察到 1 例应答。

- 若 $N=25$，只剩 3 例，几乎可以确定这药无效，PP 很低；
- 若 $N=50$，还有 28 例，未来仍可能翻盘，PP 不会那么低。

**教学补充**：PP 不是“后验概率的另一种算法”，而是一个**关于未来决策的概率**。它把“当前信息”和“未来还能收集多少信息”放在同一个尺度上。这也是它适合做期中监测的原因：如果继续入组也不可能改变结论，就应该停。

### 5.4.4 PP 的计算与校准

PP 的计算是一个有限和：$x$ 从 0 到 $N-n$，每个 $x$ 算一次最终后验概率。若 $N-n$ 很大，可以用 Beta-二项分布的递推或数值积分加速；本章的交互图用枚举，足够展示原理。

$\theta_U,\theta_L$ 不是拍脑袋定的，而是通过模拟校准：设定一系列 $(p_E,p_S)$ 场景，模拟成千上万次试验，计算Ⅰ类错误（$p_E=p_S$ 时判有前景的比例）和 power（$p_E>p_S$ 时判有前景的比例），选一组满足设计要求的切点。原书 5.6.3 节展示了这个校准过程。

---

## 5.5 随机化Ⅱ期中的预测监测

### 5.5.1 两臂设置

单组Ⅱ期的比较基准是历史率，容易有偏。随机化Ⅱ期把患者分到两臂，同期比较。设 $p_k$ 为第 $k$ 臂应答率，$k=1,2$，先验 $p_k\sim Beta(\alpha_k,\beta_k)$。已治疗 $n_k$ 例，观察到 $y_k$ 例应答，后验为

\[
p_k\mid y_k\sim Beta(\alpha_k+y_k,\ \beta_k+n_k-y_k).
\]

未来第 $k$ 臂还有 $N_k-n_k$ 例，未来应答数 $X_k$ 服从 Beta-二项分布：

\[
P(x_k\mid y_k)=\binom{N_k-n_k}{x_k}
\frac{B(\alpha_k+y_k+x_k,\ \beta_k+N_k-y_k-x_k)}
{B(\alpha_k+y_k,\ \beta_k+n_k-y_k)}.
\]

### 5.5.2 频率学派路径

检验

\[
H_0:p_1=p_2\quad\text{versus}\quad H_1:p_1\ne p_2.
\]

用合并方差的两样本 $Z$ 统计量：

\[
Z=\frac{\hat p_1-\hat p_2}
{\sqrt{\hat p(1-\hat p)\left(\frac{1}{N_1}+\frac{1}{N_2}\right)}},
\qquad
\hat p_k=\frac{y_k+x_k}{N_k},\quad
\hat p=\frac{y_1+x_1+y_2+x_2}{N_1+N_2}.
\]

若 $|Z|\ge z_{\alpha/2}$，拒绝 $H_0$。给定当前数据，试验结束时拒绝 $H_0$ 的预测概率是

\[
\sum_{x_1=0}^{N_1-n_1}\sum_{x_2=0}^{N_2-n_2}
P(x_1\mid y_1)P(x_2\mid y_2)\,I(|Z|\ge z_{\alpha/2}).
\]

这条路径把**贝叶斯预测分布**与**频率学派检验**拼在一起：未来数据用后验预测生成，决策用 $Z$ 检验。它回答的是“照这样做到 $N$，常规检验会不会显著”。

### 5.5.3 完全贝叶斯路径

给定当前与未来数据，计算

\[
\Pr(p_1>p_2\mid y_1,y_2,x_1,x_2)
=\int_0^1\int_{p_2}^1 f(p_2\mid y_2,x_2)f(p_1\mid y_1,x_1)\,dp_1\,dp_2,
\]

其中 $f(p_k\mid y_k,x_k)$ 是 $Beta(\alpha_k+y_k+x_k,\ \beta_k+N_k-y_k-x_k)$ 的密度。若该概率 $\ge\theta_T$，判定治疗 1 优于治疗 2。对未来 $(x_1,x_2)$ 取平均，得到

\[
\sum_{x_1,x_2}P(x_1\mid y_1)P(x_2\mid y_2)\,
I\{\Pr(p_1>p_2\mid y_1,y_2,x_1,x_2)\ge\theta_T\}.
\]

这就是原书式 (5.5) 下方的预测概率。

### 5.5.4 表 5.2 的读数

原书表 5.2（印刷页 129）比较两种路径。下表摘录几行，并给出本次复算值（先验 $Beta(0.2,0.8)$，$\theta_T=0.95$，双侧 $\alpha=0.05$）：

| $N$ | 组 1 | 组 2 | 频率学派：支持组 1 | 贝叶斯：支持组 1 | 频率学派：支持组 2 | 贝叶斯：支持组 2 |
|---|---|---|---|---|---|---|
| 40 | 5/10 | 2/10 | 0.5062 | 0.6702 | <0.0001 | <0.0001 |
| 60 | 5/10 | 2/10 | 0.6266 | 0.7225 | 0.0005 | 0.0013 |
| 80 | 5/10 | 2/10 | 0.6915 | 0.7567 | 0.0020 | 0.0037 |
| 100 | 5/10 | 2/10 | 0.7291 | 0.7815 | 0.0040 | 0.0065 |
| 100 | 10/20 | 4/20 | 0.8415 | 0.8999 | <0.0001 | <0.0001 |
| 100 | 10/20 | 9/20 | 0.1157 | 0.1573 | 0.0211 | 0.0328 |

贝叶斯列与书中数字逐位一致；频率学派列在部分行有 0.001–0.02 的差异（例如 100 例、5/10 vs 2/10，书中 0.7291，复算 0.7331）。差异可能来自检验的具体实现（是否连续性校正、是否用精确二项检验）或模拟误差；书中的 $Z$ 公式是合并方差、无连续性校正，按此复算得到 0.7331。**这不影响定性结论**：随着 $N$ 增大，支持组 1 的预测概率上升；两臂差异大时，贝叶斯预测概率通常高于频率学派。

**注意**：支持组 1 与支持组 2 的预测概率之和不必等于 1。因为未来可能“无法判定任何一组更优”（试验结束时 $|Z|$ 不显著，或后验概率不到 $\theta_T$），这部分概率被留在“不确定”里。原书印刷页 129 明确提醒了这一点。

### 5.5.5 一处公式不一致

原书在印刷页 127 说“若 $|Z|\ge z_{\alpha/2}$ 拒绝”，但紧接着的预测概率公式写成 $I(|Z|\ge z_\alpha)$。按上下文，应为 $z_{\alpha/2}$；否则双侧检验的实际水平会变成 $2\alpha$。这是排版/记号不一致，不是方法本身的选择。详见“原书问题记录”。

---

## 5.6 预测概率 + 自适应随机化：BARPP

### 5.6.1 自适应随机化

随机化Ⅱ期可以固定 1:1 分配，也可以让分配概率随数据变化。基于应答的自适应随机化（response-adaptive randomization, AR）希望**把更多患者分到看起来更好的臂**。设

\[
\lambda=\Pr(p_1>p_2\mid y_1,y_2).
\]

下一例分到臂 1 的概率取

\[
\pi(\lambda,\gamma)=\frac{\lambda^\gamma}{\lambda^\gamma+(1-\lambda)^\gamma},
\]

其中 $\gamma$ 是调节参数，常取 0.5（Thall and Wathen, 2007）。$\gamma=0.5$ 时，$\pi$ 是 $\lambda$ 的“压缩”版本：$\lambda=0.8$ 对应 $\pi=0.667$，不会一下子把患者全推给臂 1。为防止极端不平衡，$\pi$ 常被限制在 $[0.1,0.9]$；在 AR 启动前通常有一段**均衡随机化的前期**（prephase），以稳定早期估计。

**教学补充**：AR 的伦理吸引力是“更多患者接受更优治疗”，但它不是免费的：
- 两臂样本量不平衡会降低比较效率，同等 power 需要更大总样本量；
- 如果应答评估有滞后，AR 会让人群构成随时间变化，引入新的混杂；
- 早期数据少，$\lambda$ 波动大，若不设 prephase 和 cap，可能把患者错误地集中到某一臂。

### 5.6.2 带 AR 的预测概率

在 AR 下，每臂最终样本量 $N_k$ 不再固定。若未提前停止，剩余总人数 $m=N_1+N_2-n_1-n_2$ 已知；设 $Z$ 为分到臂 1 的人数，$Z\sim Bin(m,\pi)$。则 PP 需要对 $Z$ 再边际化：

\[
\mathrm{PP}=\sum_{z=0}^{m}\sum_{x_1=0}^{z}\sum_{x_2=0}^{m-z}
\binom{m}{z}\pi^z(1-\pi)^{m-z}
P(x_1\mid y_1,z)P(x_2\mid y_2,z)\,
I\{\Pr(|p_1-p_2|>\delta\mid y_1,x_1,y_2,x_2)\ge\theta_T\}.
\]

这个三重和计算量很大。原书给出一个近似：用**期望未来样本量**代替枚举 $Z$，即令 $N_1-n_1=m\pi$、$N_2-n_2=m(1-\pi)$，再套用固定样本量的式 (5.6)。表 5.4 显示两种算法的Ⅰ类错误与 power 很接近，所以近似可用。

### 5.6.3 校准

BARPP 需要校准四个参数 $(\delta,\theta_T,\theta_L,\theta_U)$，使试验具备期望的频率学派性质（Ⅰ类错误 ≤10%、power ≥80%）。原书采用两阶段校准：

1. 固定 $\theta_L=0,\theta_U=1$（不提前停），探索 $\delta$ 与 $\theta_T$。设定 $H_0:p_1=p_2=0.4$，$H_1:p_1=0.4,p_2=0.2$，$N=160$，前 40 例均衡随机化，每种配置模拟 10,000 次。选 $\delta=0.05,\theta_T=0.85$。
2. 固定 $\delta=0.05,\theta_T=0.85$，再校准 $\theta_L,\theta_U$。每 10 例监测一次，选 $\theta_L=0.05,\theta_U=0.99$。

**注意**：校准得到的Ⅰ类错误/power 是**该模拟场景**下的操作特性，不是对所有 $p_1,p_2$ 的保证。原书图 5.1 显示，BARPP 与成组序贯（GS）的拒绝率曲线都呈 V 形，最低点在 $p_1=p_2$；在 $p_1=0.1$ 或 0.2 时 GS 的Ⅰ类错误与 power 都更高，在 $p_1=0.3$ 或 0.4 时两条曲线几乎重合。AR 的代价体现在图 5.2：差异大时 BARPP 把更多患者分到优臂，但两臂不平衡导致 power 损失，总样本量反而大于 GS。

### 5.6.4 交互演示：后验概率与预测概率的差别

下面的图复现原书 5.6.5 节的两个情形。横轴是**每组再入组的人数** $m$（总未来人数 $2m$），纵轴是 PP；水平虚线是当前后验概率。先看情形 1：当前差异大（11/25 vs 5/25），后验概率约 0.920，但 PP 随未来样本量增加而下降，最后在 0.82 左右趋平——因为未来样本越多，当前差异被“稀释”的机会越大。再看情形 2：当前差异小（10/25 vs 9/25），后验概率约 0.706，PP 起初接近 0，随着未来样本增加而上升——如果趋势延续，更多数据可能把细微差异变成“真实”差异。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.2　后验概率与预测概率：未来样本量为什么重要</p>
    <p class="viz-sub">数据取自原书 5.6.5 节（印刷页 135–136）；先验取 Beta(2,2)，可复现书中 0.920 与 0.706 的后验概率。曲线为按式 (5.6) 的精确枚举，非原书模拟。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="s5-scenario">情形</label>
        <select id="s5-scenario">
          <option value="1">情形 1：11/25 vs 5/25</option>
          <option value="2">情形 2：10/25 vs 9/25</option>
        </select>
      </div>
      <div class="ctl">
        <label for="s5-m">每组再入组 $m$ <output id="s5-m-out">20</output></label>
        <input type="range" id="s5-m" min="0" max="40" step="1" value="20">
      </div>
      <div class="ctl">
        <label for="s5-delta">等效界 $\delta$ <output id="s5-delta-out">0.05</output></label>
        <input type="range" id="s5-delta" min="0" max="0.15" step="0.01" value="0.05">
      </div>
    </div>
    <div id="fig52"></div>
    <div class="viz-readout" id="readout52"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>预测概率 PP</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>当前后验概率</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig52");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var sel = document.getElementById("s5-scenario");
    var mEl = document.getElementById("s5-m");
    var dEl = document.getElementById("s5-delta");
    var mOut = document.getElementById("s5-m-out");
    var dOut = document.getElementById("s5-delta-out");
    var data = {
      "1": { y1: 11, n1: 25, y2: 5, n2: 25 },
      "2": { y1: 10, n1: 25, y2: 9, n2: 25 }
    };
    var thetaT = 0.85;
    var cacheKey = "";
    var cacheCurve = [];

    function ppAt(d, m, delta) {
      var a1 = 2 + d.y1, b1 = 2 + d.n1 - d.y1;
      var a2 = 2 + d.y2, b2 = 2 + d.n2 - d.y2;
      var pm1 = [], pm2 = [];
      for (var x = 0; x <= m; x++) {
        pm1[x] = C.betaBinomPmf(x, m, a1, b1);
        pm2[x] = C.betaBinomPmf(x, m, a2, b2);
      }
      var pp = 0;
      for (var x1 = 0; x1 <= m; x1++) {
        for (var x2 = 0; x2 <= m; x2++) {
          var q = C.betaDiffProb(a1 + x1, b1 + m - x1, a2 + x2, b2 + m - x2, delta) +
                  C.betaDiffProb(a2 + x2, b2 + m - x2, a1 + x1, b1 + m - x1, delta);
          if (q >= thetaT) pp += pm1[x1] * pm2[x2];
        }
      }
      return pp;
    }
    function posterior(d, delta) {
      var a1 = 2 + d.y1, b1 = 2 + d.n1 - d.y1;
      var a2 = 2 + d.y2, b2 = 2 + d.n2 - d.y2;
      return C.betaDiffProb(a1, b1, a2, b2, delta) +
             C.betaDiffProb(a2, b2, a1, b1, delta);
    }
    function getCurve(d, delta) {
      var key = sel.value + "|" + delta.toFixed(2);
      if (key !== cacheKey) {
        cacheKey = key;
        cacheCurve = [];
        for (var m = 0; m <= 40; m++) {
          cacheCurve.push([m, ppAt(d, m, delta)]);
        }
      }
      return cacheCurve;
    }
    function render() {
      var d = data[sel.value];
      var m = parseInt(mEl.value, 10);
      var delta = parseFloat(dEl.value);
      mOut.textContent = m;
      dOut.textContent = delta.toFixed(2);
      var curve = getCurve(d, delta);
      var post = posterior(d, delta);
      var pp = ppAt(d, m, delta);

      host.innerHTML = "";
      var chart = new C.Chart(host, {
        height: 300,
        xLabel: "每组再入组人数 m（总未来 2m）",
        yLabel: "概率",
        xDomain: [0, 40],
        yDomain: [0, 1],
        xTicks: 8,
        yTicks: 5
      });
      chart.setScales([0, 40], [0, 1]).axes();
      chart.line(curve, { color: "var(--series-1)", width: 2.4 });
      chart.hline(post, { color: "var(--series-2)", dash: "5 4", label: "后验 " + C.fmt(post, 3) });
      chart.vline(m, { color: "var(--line-strong)", dash: "2 4" });
      chart.dots([[m, pp]], { color: "var(--series-1)", r: 4.5 });
      document.getElementById("readout52").textContent =
        "当前后验概率 = " + C.fmt(post, 3) + "（不随 m 变化）；" +
        "PP(m=" + m + ") = " + C.fmt(pp, 3) + "；" +
        "总未来人数 = " + (2 * m) + "；决策阈值 θ_T = " + thetaT.toFixed(2) + "。" +
        (sel.value === "1"
          ? " 情形 1：差异大，未来样本越多，PP 越容易被稀释。"
          : " 情形 2：差异小，未来样本越多，PP 越可能把细微差异放大。");
    }
    sel.addEventListener("change", function () { cacheKey = ""; render(); });
    mEl.addEventListener("input", render);
    dEl.addEventListener("input", function () { cacheKey = ""; render(); });
    render();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 5.7 同时考虑毒性与疗效的Ⅱ期设计

### 5.7.1 为什么要把两个终点放在一起

Ⅱ期主要看疗效，但毒性数据也在同一批患者身上收集。Ⅰ期的毒性信息样本小、随访短，未必足够；如果Ⅱ期只看疗效，可能把一个“有效但太毒”的药推进到Ⅲ期。把毒性与疗效联合建模，可以在两个二元终点之间借用信息，做出更完整的风险–获益判断。

Thall、Simon 和 Estey（1995）用 Dirichlet-多项式模型处理这类多变量离散结局。设每位患者可能经历 $K$ 个互斥事件之一，概率 $p_1,\ldots,p_K$，$\sum_k p_k=1$。已治疗 $n$ 例，第 $k$ 个事件有 $y_k$ 例，$\sum_k y_k=n$。取 Dirichlet 先验

\[
\mathbf p\sim Dir(\alpha_1,\ldots,\alpha_K),
\]

则后验为

\[
\mathbf p\mid \mathbf y\sim Dir(\alpha_1+y_1,\ldots,\alpha_K+y_K).
\]

在毒性与疗效的双变量情形，$K=4$：

| | 有毒性 $p_T$ | 无毒性 $1-p_T$ |
|---|---|---|
| 有效 $p_E$ | $p_{(T,E)}$ | $p_{(T^c,E)}$ |
| 无效 $1-p_E$ | $p_{(T,E^c)}$ | $p_{(T^c,E^c)}$ |

边际概率为

\[
p_E=p_{(T,E)}+p_{(T^c,E)},\qquad
p_T=p_{(T,E)}+p_{(T,E^c)}.
\]

若联合先验为

\[
(p_{(T,E)},p_{(T,E^c)},p_{(T^c,E)},p_{(T^c,E^c)})
\sim Dir(\alpha_{(T,E)},\alpha_{(T,E^c)},\alpha_{(T^c,E)},\alpha_{(T^c,E^c)}),
\]

则边际分布为 Beta：

\[
p_T\sim Beta(\alpha_{(T,E)}+\alpha_{(T,E^c)},\ \alpha_{(T^c,E)}+\alpha_{(T^c,E^c)}),
\]
\[
p_E\sim Beta(\alpha_{(T,E)}+\alpha_{(T^c,E)},\ \alpha_{(T,E^c)}+\alpha_{(T^c,E^c)}).
\]

这就是原书式 (5.7)。**关键**：边际 Beta 不等于两个独立的 Beta；Dirichlet 先验让 $p_T$ 与 $p_E$ 负相关（一个事件概率高，另一个就被压低）。停止边界可以只用边际 Beta 计算，因为边界是逐坐标的；但“试验因越过某条边界而停止”的概率必须用联合 Dirichlet 模型，因为毒性停止与疗效停止会竞争。

**教学补充**：Dirichlet 的浓度参数 $\alpha_0=\sum_k\alpha_k$ 控制先验强度；各分量的相对大小控制先验均值。若取 $\alpha_k=1$，先验在单纯形上均匀，但边际 Beta(2,2) 并不是“无信息”的同义词。先验的具体选择会改变边界的数值，方案中应写明并做敏感性分析。

### 5.7.2 停止边界

设标准治疗的毒性率 $\eta_T$、有效率 $\eta_E$，取

\[
\eta_T\sim Beta(\xi_T,\zeta_T),\qquad
\eta_E\sim Beta(\xi_E,\zeta_E).
\]

试验药的边际先验写为 $p_T\sim Beta(\alpha_T,\beta_T)$、$p_E\sim Beta(\alpha_E,\beta_E)$。设 $\delta_E\ge0$ 为可接受的最小疗效增量，$\delta_T\ge0$ 为可容忍的最大毒性增量。对每个 $n$，定义：

- $U_n$：满足 $\Pr(p_E>\eta_E\mid y_E)\ge\theta_U$ 的最小整数 $y_E$；
- $L_n$：满足 $\Pr(p_E>\eta_E+\delta_E\mid y_E)\le\theta_L$ 的最大整数 $y_E$；
- $T_n$：满足 $\Pr(p_T>\eta_T+\delta_T\mid y_T)\ge\theta_T$ 的最小整数 $y_T$。

其中

\[
\Pr(p_E>\eta_E+\delta_E\mid y_E)
=\int_0^{1-\delta_E}\{1-F(p+\delta_E;\alpha_E+y_E,\beta_E+n-y_E)\}
f(p;\xi_E,\zeta_E)\,dp,
\]

毒性概率同理。决策规则：

- $y_E\ge U_n$：停止，宣布有前景；
- $y_E\le L_n$：停止，宣布无前景；
- $y_T\ge T_n$：因毒性过度停止；
- 否则继续。

这三条规则的分工很清楚：前两条针对疗效，第三条针对安全性。计算边界时，毒性与疗效的相依性不影响边际后验；但计算“因任一边界而停止”的总概率时，必须用 Dirichlet 联合模型把两个终点放在一起。

### 5.7.3 例 5.4：N=30 的双终点监测

先验：

\[
\eta_E\sim Beta(3,7),\quad p_E\sim Beta(0.6,1.4),\quad
\eta_T\sim Beta(2,8),\quad p_T\sim Beta(0.4,1.6).
\]

$\theta_L=0.05$，$\theta_T=0.95$，$\delta_E=\delta_T=0$，$N=30$，队列 1，$\theta_U=1$（不做优效停止）。复算得到的疗效无效性边界：

| $n$ | 8 | 20 | 30 |
|---|---|---|---|
| $L_n$ | 0 | 1 | 2 |

毒性边界（书中列出的监测点）：

| $n$ | 3 | 5 | 7 | 8 | 10 | 12 | 14 | 15 | 17 | 19 | 21 | 23 | 24 | 26 | 28 | 30 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $T_n$ | 3 | 4 | 5 | 5 | 6 | 7 | 8 | 8 | 9 | 10 | 11 | 12 | 12 | 13 | 14 | 15 |

读法：若前 8 例无应答，停；若 30 例中不超过 2 例应答，判无前景；若前 3 例中 3 例毒性，或前 5 例中 4 例毒性，……，或 30 例中 15 例毒性，因安全性停。用 R 逐例复算，表中每个监测点的 $T_n$ 都一致；若**每一例**都监测，还会多出 $n=4,T=4$、$n=6,T=5$ 等边界点，书中表格是一个稀疏的监测网格，不是完整的逐例序列。

表 5.5 用六个情形展示运行特性。下表照录原书（印刷页 140）：

| 情形 | $p_{(T,E)}$ | $p_{(T,E^c)}$ | $p_{(T^c,E)}$ | $p_{(T^c,E^c)}$ | 平均患者数 | 平均有效 | 平均毒性 |
|---|---|---|---|---|---|---|---|
| 1 | 0.05 | 0.05 | 0.45 | 0.45 | 29.9 | 14.9 | 3.0 |
| 2 | 0.04 | 0.16 | 0.16 | 0.64 | 25.6 | 5.1 | 5.1 |
| 3 | 0.36 | 0.24 | 0.24 | 0.16 | 9.9 | 5.9 | 5.9 |
| 4 | 0.20 | 0.10 | 0.30 | 0.40 | 27.3 | 13.6 | 8.2 |
| 5 | 0.10 | 0.30 | 0.20 | 0.40 | 21.6 | 6.5 | 8.6 |
| 6 | 0.50 | 0.30 | 0.10 | 0.10 | 4.8 | 2.9 | 3.8 |

前三个情形假设毒性与疗效独立，后三个允许相关。情形 1 的边际有效率约 0.5、毒性率约 0.1，平均入组接近 30；情形 3 和 6 的毒性率高达 0.6 和 0.8，平均只入组约 10 和 5 例就因毒性停止。**这就是双终点监测的价值**：如果只看疗效，情形 3 的应答数看起来不错（5.9 例有效），但大量患者暴露于高毒性，试验应该早停。

---

## 5.8 双变量二分类数据的Ⅰ/Ⅱ期设计

### 5.8.1 动机

传统上Ⅰ期找 MTD，Ⅱ期在 MTD 上评估疗效，两个试验分开做。问题是：Ⅰ期的 MTD 可能不准（样本小、只看毒性），而Ⅱ期在错误的剂量上评估疗效，可能把一个有效药判死。更根本的是，药物开发的目标不是“找最大耐受剂量”，而是“找疗效最高且毒性可耐受的剂量”。如果有效性与毒性都随剂量变化，就应该在同一个试验里联合评估。

无缝Ⅰ/Ⅱ期设计的三个目标（印刷页 141，**作者观点**）：

1. 消除Ⅰ期与Ⅱ期之间的“空白”，加快开发；
2. 在控制毒性的同时最大化疗效，改进剂量探索；
3. 合并两期患者，扩大样本量，使毒性与疗效的估计更准。

**例 5.5** 是 RAD001 联合多西他赛治疗转移性乳腺癌的Ⅰ/Ⅱ期试验。RAD001 有三个预设剂量，多西他赛固定剂量；DLT 包括 4 级血液学毒性、3/4 级非血液学毒性等；疗效按肿瘤缓解评估。这个例子说明：无缝设计不是“把两个方案钉在一起”，而是**用一个方案、一套剂量–毒性–疗效模型**同时回答两个问题。

### 5.8.2 似然与先验

设剂量 $j=1,\ldots,J$ 的毒性概率 $p_j$、疗效概率 $q_j$。毒性满足单调序

\[
p_1<\cdots<p_J,
\]

疗效不设单调约束，因为疗效可能随剂量增加而进入平台甚至下降。原书图 5.4 展示三种疗效形态：递增、伞形、递减；毒性始终单调递增。

对第 $i$ 个在剂量 $j$ 治疗的患者，记二元毒性 $X_{ij}$、二元疗效 $Y_{ij}$。用**全局交叉比**（global cross ratio, Dale 1986）刻画二者的关联：

\[
\gamma_j=\frac{\pi_{j(00)}\pi_{j(11)}}{\pi_{j(01)}\pi_{j(10)}},
\]

其中 $\pi_{j(xy)}=\Pr(X_{ij}=x,Y_{ij}=y)$。给定边际 $p_j,q_j$ 与 $\gamma_j$，联合概率为

\[
\pi_{j(11)}=
\begin{cases}
\dfrac{a_j-\sqrt{a_j^2+b_j}}{2(\gamma_j-1)}, & \gamma_j\ne1,\\[6pt]
p_jq_j, & \gamma_j=1,
\end{cases}
\]
\[
\pi_{j(10)}=p_j-\pi_{j(11)},\quad
\pi_{j(01)}=q_j-\pi_{j(11)},\quad
\pi_{j(00)}=1-p_j-q_j+\pi_{j(11)},
\]

其中

\[
a_j=1+(p_j+q_j)(\gamma_j-1),\qquad
b_j=-4\gamma_j(\gamma_j-1)p_jq_j.
\]

这就是原书式 (5.8)。$\gamma_j>1$ 表示正相关（毒性大时疗效也大），$\gamma_j<1$ 表示负相关，$\gamma_j=1$ 表示独立。二次方程有两个根，必须选满足

\[
\max(0,p_j+q_j-1)\le\pi_{j(11)}\le\min(p_j,q_j)
\]

的那个；式中的减号根在通常参数范围内给出这个解。

**教学补充**：交叉比不是相关系数，它的取值范围是 $(0,\infty)$，$1$ 表示独立。它和 $2\times2$ 表的 odds ratio 是同一个东西；用它的好处是可以在给定边际概率后，用一维参数刻画联合分布。

### 5.8.3 单调毒性的参数化

直接把先验放在 $(p_1,\ldots,p_J)$ 上很难满足 $p_1<\cdots<p_J$。原书用**优势增量**变换：

\[
\xi_1=\log\frac{p_1}{1-p_1},\qquad
\xi_j=\log\left(\frac{p_j}{1-p_j}-\frac{p_{j-1}}{1-p_{j-1}}\right),\quad j\ge2.
\]

于是

\[
\frac{p_j}{1-p_j}=e^{\xi_1}+\cdots+e^{\xi_j},
\qquad
p_j=\frac{e^{\xi_1}+\cdots+e^{\xi_j}}{1+e^{\xi_1}+\cdots+e^{\xi_j}}.
\]

这个参数化自动满足 $p_1<\cdots<p_J$，因为每一步的优势增量 $e^{\xi_j}>0$。对 $\xi$ 取均值为 0、方差很大的正态先验，就得到一种“在约束空间中弥散”的先验。原书取五个剂量、方差 100；图 5.5 显示先验在 $(0,1)$ 中段很平，但毒性概率因单调约束而整体右移。

疗效不设单调约束，用普通的 logit 增量：

\[
\zeta_1=\log\frac{q_1}{1-q_1},\qquad
\zeta_j=\log\frac{q_j}{1-q_j}-\log\frac{q_{j-1}}{1-q_{j-1}},
\]
\[
q_j=\frac{e^{\zeta_1+\cdots+\zeta_j}}{1+e^{\zeta_1+\cdots+\zeta_j}}.
\]

注意毒性与疗效的变换不同：毒性用**优势的增量**，疗效用**logit 的增量**。前者保证单调，后者不保证；两者都只是参数化，不改变模型本身。

### 5.8.4 二维与三维毒性–疗效比值比

在二维概率平面 $(q_j,p_j)$ 上，理想点是右下角 $(1,0)$：疗效 1、毒性 0。过剂量点 $A=(q_j,p_j)$ 作水平线与垂直线，把单位正方形分成四个矩形。定义

\[
\omega_j=\frac{p_j/(1-p_j)}{q_j/(1-q_j)}
=\frac{p_j(1-q_j)}{q_j(1-p_j)}.
\]

它恰好是**右下矩形面积与左上矩形面积之比**。$\omega_j$ 越小，剂量越接近 $(1,0)$，越理想。图 5.6 的等值线是所有 $\omega_j$ 相同的点的轨迹，是一条双曲线。

二维 OR 只看边际概率，忽略了毒性与疗效的相关性。把第三个坐标 $\Pr(E\mid T^c)$ 加进来，得到三维空间中的点 $(q_j,\pi_{j(E\mid T^c)},p_j)$，理想点是 $(1,1,0)$。过该点作三个平面，把单位立方体分成八块；左下立方体与右上立方体的体积之比为

\[
\Omega_j=
\frac{p_j(1-q_j)(1-\pi_{j(E\mid T^c)})}
{(1-p_j)q_j\pi_{j(E\mid T^c)}}
=\omega_j\frac{\pi_{j(00)}}{\pi_{j(01)}}.
\]

$\Omega_j$ 越小越理想。它比 $\omega_j$ 多了一个因子 $\pi_{j(00)}/\pi_{j(01)}$：在同样的边际疗效与毒性下，如果“无毒性且有效”相对“有毒性且有效”更大，$\Omega_j$ 更小，剂量更优。这就是把相关性纳入权衡的方式。

### 5.8.5 剂量探索算法

设 $\phi_T$ 为最大可耐受毒性率，$\phi_E$ 为最低可接受有效率，$\theta_T,\theta_E$ 为概率切点。定义容许集

\[
S=\left\{j:\ \Pr(p_j<\phi_T\mid D)>\theta_T,\ 
\Pr(q_j>\phi_E\mid D)>\theta_E\right\}.
\]

算法（印刷页 147）：

1. 第一队列在最低剂量；
2. 令 $j^{\text{high}}$ 为迄今试过的最高剂量，$\theta_T^*>\theta_T$ 为递增切点。若
   \[
   \Pr(p_{j^{\text{high}}}<\phi_T\mid D)>\theta_T^*,
   \]
   则下一队列升到最低的未试剂量；
3. 否则，从 $S$ 中按 $\omega_j$ 或 $\Omega_j$ 选最理想的剂量；
4. 到最大样本量，推荐 $S$ 中比值比最小的剂量。

**不能跳过错过的剂量**：这是患者安全约束。若式 (5.9) 不成立且 $S$ 为空，试验以“无法得出结论”终止，而不是硬选一个剂量。

**教学补充**：这个算法是“模型辅助”的：早期靠递增规则探索，后期靠模型在容许集内选最优。$\theta_T^*>\theta_T$ 的意思是“升剂量要比留在当前剂量更严格”，避免仅凭一点数据就冒进。

### 5.8.6 数值比较

原书比较四种准则：二维 OR（2d-OR）、三维 OR（3d-OR）、$\pi_{j(01)}$（无毒性且有效）最大、以及 Thall–Cook 的 $\delta_j$ 等值线准则。模拟设定：5 个剂量，最大样本量 60，队列 3，$\phi_T=\phi_E=0.3$，$\theta_T=0.25,\theta_E=0.1,\theta_T^*=0.5$，MCMC 用非信息先验，1000 次模拟。

结论（印刷页 148，**作者观点**）：

- 情形 1（毒性随剂量明显上升、疗效变化不大）：四种设计选剂量 1 的比例都超过 50%，多数患者也在剂量 1；
- 情形 2（毒性可忽略、疗效随剂量大幅上升）：3d-OR 优于 2d-OR，$\pi_{j(01)}$ 最好；
- 情形 3（疗效伞形、剂量 4/5 过毒）：所有设计选剂量 3 的比例最高，$\delta_j$ 准则略显激进（选剂量 4 超过 30%）；
- 情形 4：2d-OR 最好。

这说明**没有一种准则在所有情形下最优**；选择准则要结合疾病、剂量–反应形态与安全边际。

---

## 5.9 基于毒性与疗效发生时间的Ⅰ/Ⅱ期设计

### 5.9.1 二分类终点丢了什么

二分类终点只看“事件是否发生”，不看“多快发生”。但临床上：

- 毒性除了发生率，**发生时间**也重要；延迟发生可以改善生活质量；
- 疗效除了有效率，**起效速度**也重要；白血病患者若不能尽快达到缓解，死亡风险更高（Estey, Shen, and Thall, 2000）；
- 如果入组速度快于结局评估，新患者可能因前一位患者的结果未出而等待；把未观察到的结局当缺失丢弃，会低估毒性、高估或低估疗效。

把毒性与疗效都建模为**事件发生时间**（time-to-event, TTE），未观察到的事件按删失处理，仍然对似然有贡献。这是 Yuan and Yin（2009）的思路。

### 5.9.2 双变量 TTE 模型

设 $t_T,t_E$ 为从初次治疗到毒性、疗效事件的时间。毒性的风险函数取比例风险：

\[
\lambda_T(t_T\mid Z)=\lambda_{0T}(t_T)\exp(\beta_T Z),
\]

其中 $Z$ 是剂量。若基线为 Weibull，$\lambda_{0T}(t)=\alpha_T\eta_T t^{\alpha_T-1}$，则

\[
S_T(t_T\mid Z)=\exp\{-\eta_T t_T^{\alpha_T}\exp(\beta_T Z)\}.
\]

疗效用**混合治愈率模型**：一部分患者永远不会应答（耐药），比例 $1-\pi$；易感者的生存函数为 $S_E(t_E\mid Z)$。总体生存函数为

\[
S_{E,\mathrm{pop}}(t_E\mid Z)=1-\pi+\pi S_E(t_E\mid Z),
\]
\[
S_E(t_E\mid Z)=\exp\{-\eta_E t_E^{\alpha_E}\exp(\beta_E Z)\}.
\]

用 Clayton copula 连接两个边际生存函数：

\[
S(t_T,t_E\mid Z)=\{S_T(t_T\mid Z)^{-\gamma}+S_E(t_E\mid Z)^{-\gamma}-1\}^{-1/\gamma},
\]

$\gamma>0$ 刻画关联；$\gamma\to\infty$ 相关性趋于 1，$\gamma\to0$ 趋于独立。注意这里的 $S_E$ 是易感者的生存函数，不是总体 $S_{E,\mathrm{pop}}$；治愈比例 $1-\pi$ 在联合模型中通过混合分布处理。

设受试者 $i$ 的毒性时间为 $t_{iT}$，实际随访时间为 $u_i$。观察到 $(y_{iT},\Delta_{iT})$：若毒性已发生，$y_{iT}=t_{iT},\Delta_{iT}=1$；若删失，$y_{iT}=u_i,\Delta_{iT}=0$。疗效同理。似然为

\[
\begin{aligned}
L(D\mid \theta)
=\prod_{i=1}^n\Bigg\{&
\left[\pi\frac{\partial^2 S(y_{iT},y_{iE}\mid Z_i)}{\partial y_{iT}\partial y_{iE}}\right]^{\Delta_{iT}\Delta_{iE}}
\left[-\pi\frac{\partial S(y_{iT},y_{iE}\mid Z_i)}{\partial y_{iE}}\right]^{(1-\Delta_{iT})\Delta_{iE}}\\
&\times\left[-(1-\pi)\frac{\partial S_T(y_{iT}\mid Z_i)}{\partial y_{iT}}
-\pi\frac{\partial S(y_{iT},y_{iE}\mid Z_i)}{\partial y_{iT}}\right]^{\Delta_{iT}(1-\Delta_{iE})}\\
&\times\left[(1-\pi)S_T(y_{iT}\mid Z_i)+\pi S(y_{iT},y_{iE}\mid Z_i)\right]^{(1-\Delta_{iT})(1-\Delta_{iE})}
\Bigg\}.
\end{aligned}
\]

四项分别对应：

1. 毒性与疗效都观察到：联合密度，只有易感者贡献；
2. 毒性删失、疗效观察到：对毒性边际化，只有易感者能有疗效事件；
3. 毒性观察到、疗效删失：对疗效边际化； cured 患者只贡献毒性密度，易感者贡献联合密度对疗效的偏导；
4. 两者都删失：cured 患者贡献 $S_T$，易感者贡献联合生存。

**教学补充**：第 3、4 项的两部分来自“治愈”结构。若把 $1-\pi$ 误加到毒性上（以为 cured 患者不会发生毒性），似然就错了；cured 只针对疗效，不针对毒性。毒性通常没有“不易感”人群。

### 5.9.3 生存曲线下方面积（AUSC）

毒性/疗效通常在固定窗口 $[0,\tau]$ 内评估。定义毒性生存曲线下面积

\[
A_T=\int_0^\tau S_T(t\mid Z)\,dt,
\]

疗效生存曲线下面积

\[
A_E=\int_0^\tau S_{E,\mathrm{pop}}(t\mid Z)\,dt.
\]

在 Weibull/治愈模型下，闭式解为

\[
\frac{A_T}{A_E}=
\frac{
\alpha_T^{-1}(\eta_T e^{\beta_T Z})^{-1/\alpha_T}
\Gamma(\alpha_T^{-1},\eta_T\tau^{\alpha_T}e^{\beta_T Z})
}{
(1-\pi)\tau+\pi\alpha_E^{-1}(\eta_E e^{\beta_E Z})^{-1/\alpha_E}
\Gamma(\alpha_E^{-1},\eta_E\tau^{\alpha_E}e^{\beta_E Z})
},
\]

其中 $\Gamma(a,b)=\int_0^b x^{a-1}e^{-x}dx$ 是**下不完全 Gamma 函数**。当 $\pi=1,\tau\to\infty$ 时，$A_T/A_E$ 是毒性与疗效平均生存时间之比。

**方向**：$A_T$ 大（毒性晚发）、$A_E$ 小（疗效早现），比值大，剂量更理想。所以算法选**最大**的 $A_T/A_E$。这与二维 OR“越小越好”的方向相反，别记混。

### 5.9.4 交互演示：时间如何改变面积比

下面的图固定 $\eta_T=0.05,\eta_E=0.1$，用 Weibull 形状参数控制“早发/晚发”，用治愈比例 $\pi$ 控制疗效平台。拖动参数，观察两条生存曲线、阴影面积与 $A_T/A_E$。先预测：把 $\alpha_E$ 调大（疗效更早发生）时，$A_E$ 会变大还是变小？比值会变大还是变小？

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.3　毒性/疗效生存曲线与 AUSC 比值</p>
    <p class="viz-sub">$S_T(t)=\exp(-\eta_T t^{\alpha_T})$，$S_{E,\mathrm{pop}}(t)=1-\pi+\pi\exp(-\eta_E t^{\alpha_E})$；固定 $\eta_T=0.05,\eta_E=0.1$。阴影为 $[0,\tau]$ 内面积。教学构造，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="s5-aT">毒性形状 $\alpha_T$ <output id="s5-aT-out">2.0</output></label>
        <input type="range" id="s5-aT" min="0.5" max="3" step="0.1" value="2">
      </div>
      <div class="ctl">
        <label for="s5-aE">疗效形状 $\alpha_E$ <output id="s5-aE-out">1.5</output></label>
        <input type="range" id="s5-aE" min="0.5" max="3" step="0.1" value="1.5">
      </div>
      <div class="ctl">
        <label for="s5-pi">治愈比例 $\pi$ <output id="s5-pi-out">0.70</output></label>
        <input type="range" id="s5-pi" min="0.2" max="1" step="0.05" value="0.7">
      </div>
      <div class="ctl">
        <label for="s5-tau">评估窗口 $\tau$ <output id="s5-tau-out">10</output></label>
        <input type="range" id="s5-tau" min="4" max="15" step="1" value="10">
      </div>
    </div>
    <div id="fig53"></div>
    <div class="viz-readout" id="readout53"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>毒性生存 $S_T$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>疗效生存 $S_{E,\mathrm{pop}}$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig53");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var els = {
      aT: document.getElementById("s5-aT"),
      aE: document.getElementById("s5-aE"),
      pi: document.getElementById("s5-pi"),
      tau: document.getElementById("s5-tau")
    };
    var outs = {
      aT: document.getElementById("s5-aT-out"),
      aE: document.getElementById("s5-aE-out"),
      pi: document.getElementById("s5-pi-out"),
      tau: document.getElementById("s5-tau-out")
    };
    var etaT = 0.05, etaE = 0.1;

    function sT(t, aT) { return Math.exp(-etaT * Math.pow(t, aT)); }
    function sE(t, aE, pi) { return (1 - pi) + pi * Math.exp(-etaE * Math.pow(t, aE)); }
    function area(f, tau, N) {
      var h = tau / N, s = 0;
      for (var i = 0; i < N; i++) {
        s += (f(i * h) + f((i + 1) * h)) * h / 2;
      }
      return s;
    }
    function render() {
      var aT = parseFloat(els.aT.value);
      var aE = parseFloat(els.aE.value);
      var pi = parseFloat(els.pi.value);
      var tau = parseFloat(els.tau.value);
      outs.aT.textContent = aT.toFixed(1);
      outs.aE.textContent = aE.toFixed(1);
      outs.pi.textContent = pi.toFixed(2);
      outs.tau.textContent = tau.toFixed(0);

      var tox = [], eff = [], N = 160;
      for (var i = 0; i <= N; i++) {
        var t = tau * i / N;
        tox.push([t, sT(t, aT)]);
        eff.push([t, sE(t, aE, pi)]);
      }
      var AT = area(function (t) { return sT(t, aT); }, tau, 400);
      var AE = area(function (t) { return sE(t, aE, pi); }, tau, 400);
      var ratio = AT / AE;

      host.innerHTML = "";
      var chart = new C.Chart(host, {
        height: 300,
        xLabel: "时间 t（月）",
        yLabel: "生存概率",
        xDomain: [0, tau],
        yDomain: [0, 1],
        xTicks: 7,
        yTicks: 5
      });
      chart.setScales([0, tau], [0, 1]).axes();
      chart.area(tox, { color: "var(--series-1)", opacity: 0.10 });
      chart.area(eff, { color: "var(--series-2)", opacity: 0.10 });
      chart.line(tox, { color: "var(--series-1)", width: 2.4 });
      chart.line(eff, { color: "var(--series-2)", width: 2.4 });
      chart.vline(tau, { color: "var(--line-strong)", dash: "3 4" });
      chart.label(tau, 0.97, "τ", { anchor: "end", dx: -6, dy: 4 });

      document.getElementById("readout53").textContent =
        "A_T = " + C.fmt(AT, 3) + "；A_E = " + C.fmt(AE, 3) +
        "；A_T/A_E = " + C.fmt(ratio, 3) + "。" +
        "τ 时毒性率 = " + C.fmt(1 - sT(tau, aT), 3) +
        "，有效率 = " + C.fmt(1 - sE(tau, aE, pi), 3) + "。" +
        "比值越大越理想：毒性晚发、疗效早现。";
    }
    Object.keys(els).forEach(function (k) { els[k].addEventListener("input", render); });
    render();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 5.9.5 剂量探索算法

开始正式 TTE 模型前，先做一个**预阶段**（prephase），因为早期数据太少，模型不稳定。预阶段从最低剂量、队列 3 开始；当前剂量 $j$：

1. 若无患者毒性，升到 $j+1$；若 $j=J$，在 $J$ 转入贝叶斯 TTE 程序；
2. 若 1 名患者毒性，在 $j$ 转入 TTE 程序；
3. 若 2 名及以上毒性，在 $j-1$ 转入 TTE 程序；若 $j=1$，终止。

预阶段的原则是“先保证安全，再交给模型”。正式 TTE 程序（印刷页 155）：

1. 设 $j^{\text{high}}$ 为已试最高剂量。若
   \[
   \Pr\{1-S_T(\tau\mid Z=d_{j^{\text{high}}})<\phi_T\mid D\}>\theta_T^*,
   \]
   升到 $j^{\text{high}}+1$；若已在 $J$，下一队列仍在 $J$；
2. 否则，构造容许集
   \[
   S=\left\{j:\ 
   \Pr\{1-S_T(\tau\mid Z=d_j)<\phi_T\mid D\}>\theta_T,\ 
   \Pr\{1-S_{E,\mathrm{pop}}(\tau\mid Z=d_j)>\phi_E\mid D\}>\theta_E
   \right\};
   \]
   在 $S$ 中选 $A_T/A_E$ 最大的剂量；若 $S$ 为空，终止且不选剂量；
3. 到最大样本量，推荐 $S$ 中 $A_T/A_E$ 最大的剂量。

**与二分类设计的关键差别**：TTE 设计把未观察到的毒性当作删失，而不是缺失，因此不必等所有患者完成随访就能决策，试验周期更短。但这也意味着早期毒性可能被低估，剂量递增可能更激进；预阶段、$\theta_T^*$ 与容许集就是用来控制这个风险的。

---

## 5.10 小结

本章从频率学派的两阶段设计走到贝叶斯监测，再到Ⅰ/Ⅱ期无缝设计。可以把它们放在一条“信息使用强度”的谱上：

- **Gehan**：只用“有没有一例应答”，几乎不建模；
- **Simon**：用完整二项似然，控制 α/β，但仍假设应答率在试验期间不变；
- **后验监测**：借用历史标准率，逐例更新 Beta 后验；
- **预测监测**：再把未来样本量纳入决策；
- **BARPP**：在监测之上加自适应随机化，把患者分配到更优臂；
- **双变量/Ⅰ/Ⅱ期**：同时建模毒性与疗效，甚至建模发生时间；
- **TTE Ⅰ/Ⅱ期**：用删失数据、治愈比例与 copula，把“多快发生”变成剂量决策的一部分。

每往右走一步，信息利用更充分，假设也更多、校准更复杂、可解释性更依赖模型。**没有免费的午餐**：选择设计时，要问的不是“哪个方法最新”，而是“我的样本量、终点、随访窗口、历史数据质量和监管要求，能支持到哪一步”。

---

## 案例：一个 35 例的单组Ⅱ期试验

> **教学构造，非原书数据。** 下面的试验路径、应答数和后验计算都是为了把本章方法串起来而构造的，不是原书案例。

### 设计与数据

采用例 5.2 的 Simon 最优设计：$p_0=0.1,p_1=0.3,\alpha=0.05,\beta=0.1$，$(n_1,r_1,n_2,r)=(18,2,17,6)$。

试验实际入组：

- 第一阶段 18 例，4 例应答（$4>2$，进入第二阶段）；
- 第二阶段 17 例，3 例应答；
- 总计 35 例，7 例应答（$7>6$，拒绝 $H_0$，判有前景）。

这条路径在 $p=0.1$ 下的概率是

\[
\binom{18}{4}0.1^4 0.9^{14}\times
\binom{17}{3}0.1^3 0.9^{14}=0.01089;
\]

在 $p=0.3$ 下是 0.02093。单看这条路径，它在“好药”下并不比“坏药”下高很多——因为路径指定了具体应答数，概率都很小。真正有区分力的是**拒绝域的总概率**：$p=0.1$ 时 α=0.0474，$p=0.3$ 时 power=0.9016。

### 频率学派结论

35 例中 7 例应答，超过 $r=6$，拒绝 $H_0$，结论“有前景”。点估计 $\hat p=7/35=0.20$，95% 置信区间（Wilson）约为 $[0.10,0.36]$。注意：**拒绝 $H_0$ 不等于疗效很大**；它只说明在 α=0.05、power=90% 的设计下，数据足以越过 $p_0=0.1$ 的门槛。7/35 的点估计只有 0.20，离 $p_1=0.3$ 还有距离。

### 贝叶斯监测结论

换一个视角：取 $p_S\sim Beta(15,35)$、$p_E\sim Beta(0.6,1.4)$、$N=40$、$\theta_L=0.05$、$\delta=0$（例 5.3 的设计 1）。在 $n=35,y=7$ 时，

\[
\Pr(p_E>p_S\mid 7/35)=0.1508.
\]

$L_{35}=5$，$7>5$，所以不因无效停止；但后验概率只有 0.15，远未达到“有前景”的把握。若再入组 5 例、最终仍为 7/40，则

\[
\Pr(p_E>p_S\mid 7/40)=0.0863,\qquad L_{40}=6,
\]

$7>6$，按规则仍不停止，但到 $N$ 未越过上界，结论是**未定**（inconclusive）。若最终 6/40，则后验概率 0.0475，刚好 $\le0.05$，判无前景。

### 两种结论怎么放在一起

- Simon 设计问的是“在 $p_0=0.1$ 的零假设下，7/35 是否足够罕见？”答案是不够罕见到拒绝，实际 α=0.0474，所以判有前景；
- 贝叶斯监测问的是“在当前先验和数据下，新药优于历史的概率多大？”答案是 0.15，远不如“有前景”那么强。

两者不矛盾：**Simon 的“有前景”是一个通过门槛的筛选结论，不是“疗效很大”的证明；贝叶斯后验概率低，说明这个门槛刚刚被跨过，证据并不强。** 如果要在两者之间选择，取决于你下一步要做什么：若只是决定是否进入更大规模的随机化Ⅱ期，Simon 的筛选逻辑够用；若要对疗效做更强的推断，需要更大的样本或更强的先验信息。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 5.1　Simon 设计的实际 α 与 power</div>
<p>对设计 $(n_1=5,n_2=6,r_1=1,r=3)$，在 $H_0:p=0.2$ 与 $H_1:p=0.4$ 下计算拒绝概率。再对 $(n_1=25,n_2=25,r_1=8,r=21)$ 重复计算。把结果与 $\alpha=0.1$、power $80\%$ 比较，解释这两个设计是否可用。</p>
<details><summary>展开答案</summary>
<div>
<p>拒绝域为 $y_1>r_1$ 且 $y_1+y_2>r$。精确二项计算：</p>
<ul>
<li>$(5,6,1,3)$：$\Pr(\text{拒绝}\mid p=0.2)=0.1151$，$\Pr(\text{拒绝}\mid p=0.4)=0.5717$。</li>
<li>$(25,25,8,21)$：$\Pr(\text{拒绝}\mid p=0.2)=9.55\times10^{-5}$，$\Pr(\text{拒绝}\mid p=0.4)=0.3171$。</li>
</ul>
<p>第一个设计的实际 α 略高于 0.1，power 只有 57%，远低于 80%，在 $p_1=0.4$ 下严重欠功效；第二个设计 α 极小、power 只有 32%，同样不满足 80%。两个设计都不能直接用于 $\alpha=0.1$、power 80% 的要求。第一个“看起来接近”只是 α 接近，power 差得很远；第二个过于保守，把大量真有效药漏掉。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.2　Gehan 的 $n_1$</div>
<p>对最低可接受应答率 $p=0.15,0.25,0.30$，分别计算 Gehan 第一阶段样本量 $n_1=\log(0.05)/\log(1-p)$，并说明取整方向。若 $p=0.2$，$n_1=14$ 是否刚好使 $\Pr(Y=0\mid p=0.2)\le0.05$？</p>
<details><summary>展开答案</summary>
<div>
<p>$p=0.15$：$n_1=18.43\to19$；$p=0.25$：$10.32\to11$；$p=0.30$：$8.40\to9$。必须向上取整，因为样本量是整数，向下取整会使零应答概率超过 0.05。</p>
<p>$p=0.2$ 时 $n_1=13.43\to14$，$0.8^{14}=0.04398\le0.05$，确实满足；若取 13，$0.8^{13}=0.05498>0.05$，不满足。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.3　Beta-二项预测分布</div>
<p>设 $p\sim Beta(2,2)$，已观察 $n=10$ 例中 $y=3$ 例应答。未来 $m=5$ 例中恰有 $x=2$ 例应答的后验预测概率是多少？并写出一般公式。</p>
<details><summary>展开答案</summary>
<div>
<p>后验为 $Beta(2+3,2+10-3)=Beta(5,9)$。预测概率为</p>
<p>\[
P(X=2\mid y)=\binom{5}{2}\frac{B(5+2,9+5-2)}{B(5,9)}
=\binom{5}{2}\frac{B(7,12)}{B(5,9)}=0.2889.
\]</p>
<p>一般地，$X\mid y\sim\text{Beta-Bin}(m,\alpha+y,\beta+n-y)$，其 PMF 为 $\binom{m}{x}B(\alpha+y+x,\beta+m-y-x)/B(\alpha+y,\beta+n-y)$。后验均值为 $5/14=0.3571$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.4　后验停止边界</div>
<p>例 5.3 设计 1：$p_S\sim Beta(15,35)$，$p_E\sim Beta(0.6,1.4)$，$N=40$，$\theta_L=0.05$，$\delta=0$。验证 $n=6,13,18$ 时的 $L_n$ 分别为 0,1,2。</p>
<details><summary>展开答案</summary>
<div>
<p>对每个 $n$，计算 $y=0,1,\ldots$ 的后验概率 $\Pr(p_E>p_S\mid y)$，取满足 $\le0.05$ 的最大 $y$：</p>
<ul>
<li>$n=6$：$y=0$ 时后验为 $Beta(0.6,7.4)$ 对 $Beta(15,35)$，概率约 0.0395≤0.05；$y=1$ 时已大于 0.05，所以 $L_6=0$。</li>
<li>$n=13$：$y=1$ 时概率约 0.047，$y=2$ 时大于 0.05，所以 $L_{13}=1$。</li>
<li>$n=18$：$y=2$ 时概率约 0.049，$y=3$ 时大于 0.05，所以 $L_{18}=2$。</li>
</ul>
<p>这与书中表一致。注意这些概率是数值积分的结果，边界对先验和 $\theta_L$ 很敏感。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.5　书中的一个边界不一致</div>
<p>例 5.3 设计 2：$p_S\sim Beta(10,40)$，$p_E\sim Beta(0.4,1.6)$，$N=30$，$\theta_L=0.05$，$\delta=0$。书中表给出 $L_{30}=3$。计算 $\Pr(p_E>p_S\mid 3/30)$ 与 $\Pr(p_E>p_S\mid 2/30)$，判断按同一规则 $L_{30}$ 应该是多少，并解释可能的来源。</p>
<details><summary>展开答案</summary>
<div>
<p>$3/30$ 时后验为 $Beta(3.4,28.6)$，$\Pr(p_E>p_S)=0.1116>0.05$；$2/30$ 时为 $Beta(2.4,28.6)$，概率 0.0439≤0.05。因此按“最大 $y$ 使后验概率≤0.05”的规则，$L_{30}=2$，不是 3。</p>
<p>书中的 3 相当于把最终分析切点放宽到约 $\theta_L=0.12$。可能的原因：作者把“逐例无效性边界”和“最终分析判无前景的切点”混用了；也可能是排版错误。实际使用时，若坚持 $\theta_L=0.05$，30 例 3 例应答不应判无前景；若想保留书中的操作规则，应在方案中明确写“最终分析切点为 3/30”，并重新校准其Ⅰ类错误。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.6　PP 与后验概率</div>
<p>对 5.6.5 节情形 1（11/25 vs 5/25）和情形 2（10/25 vs 9/25），取 $Beta(2,2)$ 先验、$\delta=0.05$、$\theta_T=0.85$。写出 $m=0,5,20,40$ 时的 PP，并与后验概率比较。解释两条曲线的方向为什么相反。</p>
<details><summary>展开答案</summary>
<div>
<p>后验概率（不随 $m$ 变）：情形 1 为 0.920，情形 2 为 0.706。</p>
<p>PP（每组再入组 $m$ 例）：</p>
<table>
<tr><th>$m$</th><th>0</th><th>5</th><th>20</th><th>40</th></tr>
<tr><td>情形 1</td><td>1.000</td><td>0.862</td><td>0.834</td><td>0.817</td></tr>
<tr><td>情形 2</td><td>0.000</td><td>0.002</td><td>0.131</td><td>0.209</td></tr>
</table>
<p>情形 1 当前差异大，后验已超过 0.85；但未来样本越多，当前差异被新数据“稀释”的机会越大，所以 PP 下降后趋平。情形 2 当前差异小，后验不到 0.85；未来样本越多，若趋势延续，最终越过 0.85 的机会越大，所以 PP 上升。PP 依赖未来样本量，后验概率不依赖。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.7　两臂预测概率</div>
<p>两组各计划 20 例，已各治疗 10 例，组 1 有 5 例应答，组 2 有 2 例应答。取 $Beta(0.2,0.8)$ 先验、双侧 $\alpha=0.05$、贝叶斯 $\theta_T=0.95$。用枚举计算频率学派与贝叶斯的“支持组 1”预测概率，并与表 5.2 比较。</p>
<details><summary>展开答案</summary>
<div>
<p>未来每组 10 例，$X_k\sim\text{Beta-Bin}(10,0.2+y_k,0.8+10-y_k)$。对每个 $(x_1,x_2)$ 计算 $Z$ 检验或最终后验概率，再加权求和：</p>
<ul>
<li>频率学派：0.5062；</li>
<li>贝叶斯：0.6702。</li>
</ul>
<p>与表 5.2 第一行一致。贝叶斯更高，因为先验 $Beta(0.2,0.8)$ 偏向低应答率，而组 1 的 5/10 在该先验下提供了更强的“相对优效”证据；频率学派 $Z$ 检验在样本量小、事件数少时更保守。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.8　BARPP 的随机化概率</div>
<p>取 $\gamma=0.5$，分别计算 $\lambda=0.8,0.95,0.99$ 时的 $\pi(\lambda,\gamma)$。若随机化概率被限制在 $[0.1,0.9]$，哪些值会被截断？</p>
<details><summary>展开答案</summary>
<div>
<p>$\pi=\sqrt{\lambda}/(\sqrt{\lambda}+\sqrt{1-\lambda})$：</p>
<ul>
<li>$\lambda=0.8$：$\pi=0.6667$；</li>
<li>$\lambda=0.95$：$\pi=0.8134$；</li>
<li>$\lambda=0.99$：$\pi=0.9087$，被上限截断为 0.9。</li>
</ul>
<p>$\gamma=0.5$ 把概率“压缩”向 0.5，避免极端分配；上限 0.9 进一步保证另一臂至少有一定样本量。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.9　Dirichlet 边际与相关</div>
<p>联合先验取 $Dir(1,1,1,1)$，观测到 $(y_{(T,E)},y_{(T,E^c)},y_{(T^c,E)},y_{(T^c,E^c)})=(2,3,4,5)$。求 $p_T,p_E$ 的边际后验、均值与相关系数。它们独立吗？</p>
<details><summary>展开答案</summary>
<div>
<p>后验参数为 $(3,4,5,6)$，总和 18。边际：</p>
<p>\[
p_T\sim Beta(3+4,5+6)=Beta(7,11),\quad E[p_T]=7/18=0.3889;
\]
\[
p_E\sim Beta(3+5,4+6)=Beta(8,10),\quad E[p_E]=8/18=0.4444.
\]</p>
<p>Dirichlet 的协方差为 $\mathrm{Cov}(p_i,p_j)=-\alpha_i\alpha_j/[\alpha_0^2(\alpha_0+1)]$。这里 $\mathrm{Cov}(p_T,p_E)=-7\times8/[18^2\times19]=-0.00910$，相关系数约 $-0.714$。它们不独立，而是明显负相关：一个事件概率高，另一个被压低。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.10　二维与三维比值比</div>
<p>某剂量 $p=0.3,q=0.5$。求二维 $\omega$。若 $\pi_{(00)}=0.35,\pi_{(01)}=0.15$，求三维 $\Omega$。解释两个值的含义，并说明哪个剂量更理想。</p>
<details><summary>展开答案</summary>
<div>
<p>\[
\omega=\frac{0.3/0.7}{0.5/0.5}=\frac{0.4286}{1}=0.4286.
\]</p>
<p>\[
\Omega=\omega\frac{\pi_{(00)}}{\pi_{(01)}}=0.4286\times\frac{0.35}{0.15}=1.000.
\]</p>
<p>$\omega$ 越小越接近 $(1,0)$；$\Omega$ 进一步惩罚“有毒性且有效”相对“无毒性且有效”的比例。若另一个剂量的 $\omega$ 相同但 $\pi_{(00)}/\pi_{(01)}$ 更小，则它的 $\Omega$ 更小、更理想。单看 $\omega$ 会忽略相关性。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.11　AUSC 的计算与方向</div>
<p>取 $\alpha_T=2,\eta_T=0.05,\alpha_E=1.5,\eta_E=0.1,\pi=0.7,\tau=10$。用数值积分计算 $A_T,A_E,A_T/A_E$。若把 $\eta_T,\eta_E$ 同时加倍，比值会变大还是变小？解释。</p>
<details><summary>展开答案</summary>
<div>
<p>\[
A_T=\int_0^{10}e^{-0.05t^2}dt=3.957,\qquad
A_E=\int_0^{10}(0.3+0.7e^{-0.1t^{1.5}})dt=5.876,
\]
\[
A_T/A_E=0.673.
\]</p>
<p>若两个 $\eta$ 都加倍，事件都更早发生：$A_T$ 与 $A_E$ 都变小，但 $A_T$ 对 $\eta_T$ 的敏感度更高，比值降到约 0.578。比值变小意味着更不理想——毒性更早、疗效也更早，但毒性的提前更伤。方向要记牢：**AUSC 比值越大越理想**（毒性晚发、疗效早现）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.12　TTE 似然的四项</div>
<p>某患者在 6 个月观察到毒性，疗效在 12 个月时仍未观察到（删失）。写出该患者对似然的贡献，并解释其中的治愈比例 $1-\pi$ 出现在哪里、为什么。</p>
<details><summary>展开答案</summary>
<div>
<p>$\Delta_T=1,\Delta_E=0$，对应第三项：</p>
<p>\[
-(1-\pi)\frac{\partial S_T(y_T\mid Z)}{\partial y_T}
-\pi\frac{\partial S(y_T,y_E\mid Z)}{\partial y_T}.
\]</p>
<p>第一项是“治愈/不易感”患者：他们不会有效应事件，但可能发生毒性，所以只贡献毒性密度。第二项是易感患者：他们可能有效应事件，但疗效被删失，所以对联合生存函数关于 $y_T$ 求偏导，把 $y_E$ 边际化。$1-\pi$ 只乘在毒性边际上，不乘在联合项上；治愈只针对疗效，不针对毒性。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.13　设计批评：3+3 的患者能否直接并入 Simon</div>
<p>某方案先用 3+3 找到 MTD，再把 3+3 的 18 例患者与随后 Simon 第一阶段 18 例合并，声称“总样本量 36，α=0.05”。这个做法有什么问题？</p>
<details><summary>展开答案</summary>
<div>
<p>至少四个问题：</p>
<ol>
<li><strong>人群不同</strong>：3+3 患者分布在多个剂量，Simon 假设所有患者在同一应答率 $p$ 下；把不同剂量的患者混在一起，$p$ 不是同一个参数。</li>
<li><strong>选择偏倚</strong>：3+3 的剂量分配依赖毒性，能进入 MTD 扩展队列的患者是“耐受到 MTD”的子群，应答率不能代表全体。</li>
<li><strong>α 不守恒</strong>：Simon 的 α 是按固定的 $n_1,n_2$ 和预先规定的拒绝域算的；合并数据后拒绝域变了，α 不再是 0.05。</li>
<li><strong>信息借用不正式</strong>：若要用Ⅰ期数据，应该用Ⅰ/Ⅱ期联合模型（如 5.8 节）显式建模剂量–毒性–疗效，而不是把两批患者当同质样本拼接。</li>
</ol>
<p>正确做法：要么分开设计、分开分析；要么用无缝Ⅰ/Ⅱ期设计，并在方案中预先规定借用的模型与校准。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.14　校准与验证</div>
<p>为什么 BARPP 的 $\theta_L,\theta_U$ 要用模拟校准，而不能直接用 $\theta_L=0.05,\theta_U=0.95$？如果同一批模拟数据既用来选参数又用来报告 operating characteristics，会有什么问题？</p>
<details><summary>展开答案</summary>
<div>
<p>$\theta_L,\theta_U$ 是预测概率的切点，不是Ⅰ类错误/功效本身。PP 的分布取决于 $N$、先验、AR 规则、监测频率和真实 $p_1,p_2$；固定切点 0.05/0.95 不能保证Ⅰ类错误≤10%、power≥80%。必须在一个网格上模拟，找出满足约束的 $(\theta_L,\theta_U)$。</p>
<p>若用同一批模拟既选参数又报告 operating characteristics，会过拟合：选出的参数恰好在这批随机数下表现好，换一批数据就未必。正确做法是分开训练/验证，或至少用独立种子重复模拟，并报告参数选择的不确定性。</p>
</div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| Ⅱa/Ⅱb 期 | phase IIa / IIb | Ⅱa 看活性，Ⅱb 更接近Ⅲ期、要求对照 |
| 完全缓解 | complete response (CR) | 靶病灶不可检出 |
| 部分缓解 | partial response (PR) | 靶病灶缩小 ≥30% |
| 疾病进展 | progressive disease (PD) | 新病灶或靶病灶增大 ≥20% |
| 疾病稳定 | stable disease (SD) | 不足以 PR，也不足以 PD |
| 无效性分析 | futility analysis | 期中判断“继续下去也没用” |
| 两阶段设计 | two-stage design | 第一阶段后决定是否继续 |
| 最优设计 | optimal design | 最小化 $E(N\mid H_0)$ |
| 极小极大设计 | minimax design | 最小化最大样本量 |
| 期望样本量 | expected sample size | $E(N)$，常分 $H_0/H_1$ 报告 |
| 后验概率 | posterior probability | 给定数据后参数满足条件的概率 |
| 可信区间 | credible interval | 贝叶斯区间，不是置信区间 |
| 后验预测分布 | posterior predictive distribution | 对未来数据的分布 |
| 预测概率 | predictive probability (PP) | 未来试验得到某结论的概率 |
| Beta-二项分布 | beta-binomial distribution | Beta 先验 + 二项似然的预测分布 |
| 自适应随机化 | adaptive randomization (AR) | 分配概率随数据变化 |
| BARPP | Bayesian adaptive randomization + predictive probability | 5.6 节的组合设计 |
| Dirichlet-多项式 | Dirichlet-multinomial | 多类别二元/多变量结局的共轭模型 |
| 双变量二元结局 | bivariate binary outcome | 毒性与疗效各为 0/1 |
| 全局交叉比 | global cross ratio | $2\times2$ 表的关联参数 |
| 容许集 | admissible set | 满足毒性与疗效约束的剂量集合 |
| 无缝Ⅰ/Ⅱ期 | seamless phase I/II | 一个方案联合剂量探索与疗效评估 |
| 事件发生时间 | time-to-event (TTE) | 生存/毒性/缓解时间 |
| 删失 | censoring | 事件未观察到，但仍贡献似然 |
| 治愈率模型 | cure rate model | 含不易感比例的生存模型 |
| Copula | copula | 连接边际生存函数的联合模型 |
| 生存曲线下面积 | area under the survival curve (AUSC) | 同时反映发生率与发生时间 |
| 操作特性 | operating characteristics | α、power、期望样本量等 |
| Ⅰ类错误 | type I error | 药无效时误判有效 |
| 功效 | power | 药达到 $p_1$ 时正确判有效 |

---

## 易错点

1. **把后验概率切点当成Ⅰ类错误。** $\theta_L=0.05$ 不是 α=0.05；它是“后验概率≤0.05 就停”的规则。要控制频率学派错误率，必须模拟校准。
2. **把 PP 当成后验概率。** PP 是对未来数据取平均后的“最终决策概率”，依赖 $N$；后验概率只依赖当前数据。
3. **把 Simon 的“最优”当成全局最优。** 它只在满足 α/β 约束的设计中最小化 $E(N\mid H_0)$；换一个准则（如 minimax）就是另一个设计。
4. **把 minimax 当成最小化期望样本量。** minimax 先压最大 $N$，再在平局中看 $E(N\mid H_0)$。
5. **α 算在 $p_1$、power 算在 $p_0$。** 正好反了：α 在 $p_0$，power 在 $p_1$。
6. **漏掉 $y_1>r$ 的早期优效停止。** 拒绝域包含它；若代码只算 $y_1\le r$ 的部分，会低估 power。
7. **把 Gehan 当成有 α/β 控制的检验。** 它只控制“零应答即停”的概率，不控制 power，也不保证估计精度。
8. **在 $\delta>0$ 时仍用 $\Pr(p_E>p_S)$ 定义 $U_n$。** 应与 $L_n$ 一致，用 $\Pr(p_E>p_S+\delta)$；书中 $U_n$ 的定义在 $\delta=0$ 时无差别，但 $\delta>0$ 时要小心。
9. **把 Dirichlet 的边际 Beta 当成独立先验。** 边际 Beta 只用于逐坐标边界；联合停止概率必须用 Dirichlet 的相关结构。
10. **把二维 OR 当成风险比。** $\omega$ 是优势比（odds ratio），不是 $p/q$；而且**越小越理想**。
11. **三维 OR 漏掉 $\pi_{(00)}/\pi_{(01)}$。** $\Omega=\omega\pi_{(00)}/\pi_{(01)}$，不是 $\omega$ 本身。
12. **把 AUSC 比值的方向弄反。** $A_T/A_E$ 越大越理想（毒性晚发、疗效早现），不是越小越好。
13. **把治愈比例加到毒性上。** $1-\pi$ 只针对疗效（永不应答），毒性通常没有“不易感”人群。
14. **把删失当成无信息。** TTE 设计假设删失机制在模型下可忽略；若决策依赖已观察到的结局，删失可能是信息性的，需要敏感性分析。
15. **用同一批数据既校准又验证。** 会过拟合；应分开模拟或至少用独立种子重复。

---

## 原书问题记录

1. **例 5.3 设计 2 的 $L_{30}$ 不一致（印刷页 124）。** 书中表给 $L_{30}=3$，但按同一规则 $\Pr(p_E>p_S\mid3/30)=0.1116>0.05$，应为 $L_{30}=2$；$2/30$ 的概率 0.0439 才满足。书中的 3 相当于把最终切点放宽到约 $\theta_L=0.12$，或混用了“逐例边界”与“最终分析切点”。正文已按正确规则复算并标注。
2. **式 (5.4) 的 $z_\alpha$ 与 $z_{\alpha/2}$ 不一致（印刷页 127–128）。** 前文说 $|Z|\ge z_{\alpha/2}$ 拒绝，预测概率公式却写 $I(|Z|\ge z_\alpha)$。按双侧 $\alpha=0.05$，应为 $z_{0.975}=1.96$；若用 $z_{0.95}=1.645$，实际双侧水平约为 0.10。
3. **“two-sided binomial test”与正态近似 $Z$ 检验混用（印刷页 128）。** 书中说“双侧二项检验”，但给出的统计量是合并方差的正态近似 $Z$，不是精确二项检验。表 5.2 的频率学派列在部分行与按 $Z$ 复算值有 0.001–0.02 的差异，可能来自实现细节或模拟误差；若声称“精确二项检验”，应说明用的是哪种精确检验。
4. **例 5.1 的“75% 置信区间”未说明是双侧中心区间（印刷页 119）。** 1.15 是 $z_{0.875}$，对应双侧 75% 中心区间的上界；若读者按单侧 75% 理解，会用错分位数。数值本身正确。
5. **Gehan 设计被称为“两阶段设计”但没有 α/β（印刷页 117–119）。** 它只有“零应答即停”的无效性规则，power 和估计精度是另外附加的；不要把它与 Simon 的假设检验框架混为一谈。
6. **5.6.5 节的后验概率 0.920/0.706 未注明先验（印刷页 135）。** 用 $Beta(2,2)$ 可以同时复现这两个数；若用 5.5 节的 $Beta(0.2,0.8)$，得到 0.940/0.718。书中未说明，读者无法直接复现。本讲在图 5.2 中明确写“先验取 $Beta(2,2)$”。
7. **5.9.2 节的 $\Gamma(a,b)$ 是下不完全 Gamma 函数（印刷页 153）。** 常见记号中 $\Gamma(a,b)$ 多表示上不完全 Gamma，$\gamma(a,b)$ 表示下不完全 Gamma；书中显式定义 $\Gamma(a,b)=\int_0^b x^{a-1}e^{-x}dx$，读者按定义使用，不要套用其他教材的记号。
8. **5.9.3 节“最大 $A_T/A_E$”与 5.8 节“最小 OR”方向相反（印刷页 147、155）。** 这不是错误，但容易记混：OR 越小越接近 $(1,0)$；AUSC 比值越大表示毒性面积大、疗效面积小。建议在方案中写明方向，避免实施时选反。

---

## 复现记录

- **环境**：R 4.6.0 (2026-04-24)，base R；Python 3 + `mistune 3.3.2`；Chrome `--headless=new`。
- **脚本**：`code/chapter-05.R`。所有模拟均为教学构造，不是原书数据。
- **实际运行结果**（节选，均为本次运行输出）：
  - Gehan：$n_1=14$；例 5.1 $\hat p_1=0.357143$，$\widehat{SE}=0.128060$，$\hat p=0.504412$，$n=24.998\to25$，$n_2=10.998\to11$。
  - Simon 枚举（$n_1,n_2\le50$，$n\le70$）：
    - 参数 $(0.05,0.1,0.1,0.3)$：最优 $(18,17,2,6)$，$n=35$，$\alpha=0.0474$，power $=0.9016$，$E(N\mid H_0)=22.5055$；极小极大 $(22,11,2,6)$，$n=33$，$\alpha=0.0409$，power $=0.9018$，$E(N\mid H_0)=26.1313$。
    - 参数 $(0.10,0.1,0.2,0.4)$：最优 $(17,20,3,10)$，$n=37$，$\alpha=0.0948$，power $=0.9033$，$E(N\mid H_0)=26.0210$；极小极大 $(19,17,3,10)$，$n=36$，$\alpha=0.0861$，power $=0.9024$，$E(N\mid H_0)=28.2582$。
    - 与表 5.1 的 $E(N\mid H_0)$ 22.5/26.2/26.0/28.3 一致（四舍五入）。
  - 例 5.3 设计 1 的 $L_n$：$n=6,13,18,24,29,35,40$ 对应 $0,1,2,3,4,5,6$，与书一致。
  - 例 5.3 设计 2：$n=7,19,29$ 对应 $0,1,2$，与书一致；$n=30$ 复算 $L=2$，书中为 3，$\Pr(3/30)=0.1116$、$\Pr(2/30)=0.0439$。
  - 例 5.4 疗效边界：$n=8,20,30$ 对应 $L=0,1,2$，与书一致；毒性边界在书中列出的 16 个监测点上全部一致。
  - 表 5.2：贝叶斯列逐位复现（如 $N=40$ 的 0.6702、$N=100$ 的 0.8999/0.9993/0.1573）；频率学派列多数一致，$N=100$、$5/10$ vs $2/10$ 为 0.7331（书中 0.7291），$10/20$ vs $9/20$ 为 0.1368（书中 0.1157），差异见“原书问题记录”第 3 条。
  - AUSC：$\alpha_T=2,\eta_T=0.05,\alpha_E=1.5,\eta_E=0.1,\pi=0.7,\tau=10$ 时，$A_T=3.957123$（数值积分同值），$A_E=5.875533$（同值），比值 $0.673492$；$\eta$ 加倍后比值 $0.578248$，减半后 $0.766501$。
  - 案例：Simon 路径 $4/18\to3/17$ 在 $p_0=0.1$ 下概率 $0.01089$，在 $p_1=0.3$ 下 $0.02093$；$7/35$ 的后验概率 $0.1508$；$7/40$ 为 $0.0863$，$6/40$ 为 $0.0475$。
  - 运行耗时：脚本总耗时约 1–3 秒（枚举部分占主要时间）；R 版本如上。
- **浏览器验收**：`05-phase2-design.html` 生成后，用 headless Chrome 检查 KaTeX 错误、字面量加粗标记、重复锚点、死链、三张交互图的读数与练习 `<details>` 数量。图 5.1/5.2/5.3 的默认读数待构建后记录在下方。
- **未复现项**：表 5.3/5.4 的 10,000 次 BARPP 校准模拟、表 5.5 的六情形模拟、图 5.9 的四种准则比较。这些需要完整的 MCMC/AR 模拟器，超出本章复现范围；本讲只复现了可由闭式或一维数值积分得到的量，并在正文中转述原书结论。

---

## 复习清单

- [ ] 我能说出Ⅱa 与Ⅱb 的区别，以及单组/随机化Ⅱ期各自的偏倚来源吗？
- [ ] 我能写出 RECIST 的 CR/PR/PD/SD 阈值吗？
- [ ] 我能从 $\Pr(Y=0\mid p)=0.05$ 推出 Gehan 的 $n_1$ 公式吗？
- [ ] 我能复算例 5.1 的 $\hat p_1$、$\widehat{SE}$、$\hat p$ 与 $n=25$ 吗？
- [ ] 我能写出 Simon 的拒绝域，并解释为什么 $y_1>r$ 时不需要第二阶段吗？
- [ ] 我能在 $p_0$ 处算 α、在 $p_1$ 处算 power 吗？
- [ ] 我能解释最优设计与极小极大设计的区别，以及 $E(N\mid H_0)$ 的公式吗？
- [ ] 我能从 Beta 后验写出 $\Pr(p_E>p_S+\delta\mid y)$ 的积分吗？
- [ ] 我能解释 $L_n$ 与 $U_n$ 的定义，以及“到 $N$ 仍未越过边界=结论未定”吗？
- [ ] 我能推导 Beta-二项预测分布的 PMF 吗？
- [ ] 我能解释 PP 为什么依赖 $N$，而后验概率不依赖吗？
- [ ] 我能写出两样本 $Z$ 统计量与频率学派预测概率吗？
- [ ] 我能解释完全贝叶斯预测概率与频率学派路径的差别吗？
- [ ] 我能写出 BARPP 的 $\pi(\lambda,\gamma)$，并解释 $\gamma=0.5$ 与 $[0.1,0.9]$ 的作用吗？
- [ ] 我能说出 BARPP 校准的两个阶段与四个参数吗？
- [ ] 我能写出 Dirichlet-多项式的后验与边际 Beta 吗？
- [ ] 我能解释为什么停止边界可以用边际 Beta，但停止概率必须用联合模型吗？
- [ ] 我能复算例 5.4 的 $L_n$ 与 $T_n$ 吗？
- [ ] 我能写出二维 $\omega_j$ 与三维 $\Omega_j$，并说明“越小越理想”的几何含义吗？
- [ ] 我能写出Ⅰ/Ⅱ期无缝设计的剂量探索算法与容许集 $S$ 吗？
- [ ] 我能写出 Weibull 毒性、治愈率疗效与 Clayton copula 的生存函数吗？
- [ ] 我能写出 TTE 似然的四项，并解释治愈比例只出现在疗效侧吗？
- [ ] 我能计算 AUSC 比值，并说明“越大越理想”吗？
- [ ] 我能指出本章至少三个“方法很强但假设也很强”的地方吗？

> **下一讲**：[第 6 章　Ⅲ 期试验设计](06-phase3-design.html) —— 从Ⅱ期的筛选逻辑走到确证性试验：效能、样本量、成组序贯、α 消耗函数与自适应设计。

