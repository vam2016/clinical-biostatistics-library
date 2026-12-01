# 第 30 章　应答自适应治疗分配

> **原书**：Christopher Jennison & Bruce W. Turnbull, *Group Sequential and Adaptive Methods for Clinical Trials*, 2nd ed., Chapman & Hall/CRC, 2026，第 30 章，印刷页 **551–562**（PDF 物理页 576–587）。
> **译本**：`books/Group Sequential and Adaptive Methods for Clinical Trials/中文译本/chapter41.html`。文字基本完整，但页首把 PDF 物理页 576–587 标成「原书第 576–587 页」（应为印刷页 551–562）；§30.2 的 (30.1)–(30.12)、§30.3 的目标分配与图 30.1–30.3 的公式/表格大量缺失或只剩零散符号。本讲以英文 PDF 印刷页 551–562 逐段核对，公式按原书重建。详见问题记录 142–146。
> **数据说明**：原书图 30.1–30.3 是**原书图**，本讲只做读图与定性转述，不把从图上读出的近似值冒充原书数据。图 30.3–30.5 与表 30.1–30.3 是**教学模拟**，由 `code/chapter-30.R` 在 R 4.6.0 下实际运行（2026-11-05，约 1.3 秒）生成；设定按 §30.2–§30.3 的规则重建，每格 20 万次（W 依赖反例为 100 万次），固定种子 `20261105`。模拟数值只用于展示机制，**不是原书数据**，也不构成临床或监管建议。

## 学习目标

读完这一讲，你应该能够：

1. 说明应答自适应随机化（RAR）要解决的问题，定义劣效治疗数（ITN）与平均样本数（ASN），并解释两者为什么冲突。
2. 写出损失函数 (30.2)、权重 (30.3) 与最优分配比 (30.4)，并从「固定信息量」约束推导 $w(\theta)=a^{\theta/(2\delta)}$。
3. 解释参数 $a$ 的含义：它不是治疗效应，也不是分配比本身；$a=4$ 在 $\theta=\delta$ 时给出 $2:1$，在 $\theta=\delta/2$ 时给出 $\sqrt2:1$。
4. 用 (30.5) 与 (30.6) 计算第一阶段和后续各阶段的组规模，并处理取整、最小组规模与负分配。
5. 说明为什么「把信息量序列预先固定」能让自适应设计保持典范联合分布与名义错误率。
6. 写出得分统计量 $S_k$、缩放样本和 $W_{k-1}$ 与分解 (30.9)，指出三项各自依赖哪些数据。
7. 解释为什么分配规则不能依赖 $W_{k-1}$，并能构造一个「看起来无害、实际抬高Ⅰ类错误」的两阶段反例。
8. 区分「$S_1,\ldots,S_K$ 的联合分布 (30.7)–(30.8)」与「给定信息量后 $Z$ 的条件典范分布 (3.1)」；说明前者不蕴含后者。
9. 在存在时间趋势时，用按阶段分层的分析 (30.10)–(30.12) 构造有效的检验，并说明它为什么削弱 RAR 的 ITN 收益。
10. 说明方差未知时如何用近似的非合并两样本 $t$ 统计量与 $t$ 边界；解释为什么 $\sigma_A^2\ne\sigma_B^2$ 时最优比不等于 1。
11. 读懂 §30.3 的例子：五次分析、$a=4$、应答滞后一组、前两组等分配、第三组起才按估计调整。
12. 比较 RAR、成组序贯（GS）、GS+RAR 与固定 3:2 分配四种方案在 ITN 与 ASN 上的表现。
13. 读懂原书图 30.1–30.3 的定性结论，并说明为什么「固定 3:2 + 提前停止」可能已经足够。
14. 把 RAR 放进 MAMS、平台试验与伞式试验的语境，理解族错误率与效率的额外问题。
15. 对 RAR 的伦理吸引力与操作代价做出有依据的判断，而不是把「更多患者接受好治疗」当成无条件结论。

## 先修检查

这一讲默认你已经掌握：

- **第 3 讲**：两治疗比较的得分统计量、信息量 $\mathcal I$、典范联合分布 (3.1)、独立增量。
- **第 5 讲**：单侧成组序贯检验、幂函数族边界 (5.3)、信息量 (5.4)、膨胀因子；本章例子直接用到 $K=5$、$\Delta=0$、$\tilde C_1=1.987$、$\tilde C_2=1.400$。
- **第 8 讲**：错误消耗与信息量可变的情形；本章只用到「信息量独立于过去数据」这一条。
- **第 14 讲**：延迟应答与 pipeline 受试者；本章例子把「应答滞后一组」作为设计条件。
- **第 27 讲**：MAMS 与平台试验；§30.4 把 RAR 与 MAMS 作比较。

若对「信息量」「得分统计量」「典范联合分布」三个词没有把握，先回第 3 讲 §3.1 与第 5 讲 §5.1；本章的所有推导都建立在它们上面。

---

## 30.1 为什么要把更多患者分到看起来更好的治疗

### 30.1.1 从 Thompson 到 Robbins

自适应随机化的想法比成组序贯还早。Thompson (1933) 提出：在两种治疗之间分配患者时，随着证据积累，把越来越高的比例分给当前看起来更好的那一种。Robbins (1952) 把它写成「双臂老虎机」（two-armed bandit）：两种伯努利报酬的成功概率未知且不等，每拉一次臂得到一次成功/失败，目标不是「判断哪种臂更好」，而是**让总成功次数最大**。临床试验的类比很自然：每位患者的结局是成功或失败，下一位患者的治疗根据此前结果分配，目标是让尽可能多的患者接受较优治疗。

Cornfield, Halperin & Greenhouse (1969) 直接把这一思想用于临床试验，提出「随着支持证据积累，把越来越高的比例分给较优治疗」的程序。此后出现了大量变体：play-the-winner、randomized play-the-winner、有偏硬币、贝叶斯自适应、以及把 RAR 嵌入成组序贯或多臂多阶段设计的方案。Robertson, Lee et al. (2023) 对这一文献做了综述与评论；原书 §30.4 也给了简明的谱系。

> **作者观点**：原书对 RAR 的态度是「值得理解，但不要高估」。作者并不否认 RAR 在伦理叙事上的吸引力，而是用 §30.3 的例子说明：**成组序贯停止本身就能大幅降低 ITN；在阳性效应预期下，固定 3:2 分配几乎能达到同样的效果，且更简单。** 这不是说 RAR 一律无用，而是说它的边际收益必须与复杂度、偏倚风险和实施成本一起算。

### 30.1.2 ITN 与 ASN：两个互相拉扯的目标

设治疗 A 是新治疗，B 是对照；$\theta=\mu_A-\mu_B$，高应答是好的。若 $\theta>0$，B 是劣效治疗；若 $\theta<0$，A 是劣效治疗。定义：

- **劣效治疗数（inferior treatment number, ITN）**：试验中接受劣效治疗的患者数。若 $\theta>0$，就是 $N_B$；若 $\theta<0$，就是 $N_A$。
- **平均样本数（average sample number, ASN）**：试验终止时的总样本量 $N_A+N_B$ 的期望。

RAR 的直觉是：既然 $\theta$ 的当前估计已经提示哪一边更好，就把更多患者分到那一边，从而降低 ITN。但**降低 ITN 通常会抬高 ASN**：分配越不平衡，估计 $\theta$ 的方差越大；在固定信息量下，你需要在较优治疗上多收患者，总样本量随之增加。反过来，等分配在固定信息量下总样本量最小，但会让更多患者接受劣效治疗。

这不是「谁对谁错」的问题，而是一个**设计偏好**：社会可能更在意少让患者接受劣效治疗，申办方可能更在意总样本量与历时。损失函数 (30.2) 就是把这种偏好写成一个可优化的目标。

> **教学补充：ITN 不是「被随机到对照的人数」。** 如果试验是 A vs B，而 B 是标准治疗，那么当新治疗更好时，B 是劣效治疗；当新治疗更差时，A 才是劣效治疗。ITN 随 $\theta$ 的符号切换，所以它在 $\theta=0$ 处没有定义（或定义为 0）。读图时不要把它当成一条从始至终只数同一组的曲线。

### 30.1.3 一个容易忽略的伦理反论

RAR 的常见论证是：「如果证据已经显示 A 更好，为什么还要把一半患者分给 B？」这个论证在**单个试验内部**很有力，但在**试验之间**有一个反论：如果 RAR 让试验更难解读、更慢、或更容易被操作，那么它可能延迟一个真正有效的治疗上市，从而让试验之外的患者受损。原书引用的 Korn & Freidlin (2011) 正是这个立场：他们发现结局自适应随机化相对于 1:1 没有益处，建议 1:1；如果为了提高入组吸引力，建议固定 2:1，而不是结局自适应。

> **领域共识**：RAR 在探索性、平台型、资源极度有限或伦理压力极大的场景中可能有位置；在确证性Ⅲ期试验中，监管机构通常更接受**预先规定的固定分配比例 + 成组序贯停止**，因为它的操作特性、盲态与统计性质更容易说清楚。RAR 不是被禁止，而是需要更强的理由与更细的预设。

---

## 30.2 一个多阶段应答自适应设计

### 30.2.1 模型、信息量与损失函数

考虑第 3.2.1 节的非配对两治疗比较。设

$$
X_{Ai}\sim N(\mu_A,\sigma_A^2),\qquad X_{Bi}\sim N(\mu_B,\sigma_B^2),
$$

方差已知但不一定相等。第 $k$ 阶段（$k=1,\ldots,K$）在 A、B 上分别观察 $m_{Ak}$、$m_{Bk}$ 名患者；到分析 $k$ 为止的累积样本量为

$$
n_{Ak}=\sum_{j=1}^{k}m_{Aj},\qquad n_{Bk}=\sum_{j=1}^{k}m_{Bj},
$$

累积样本均值为 $\bar X_A^{(k)}$、$\bar X_B^{(k)}$。令 $\theta=\mu_A-\mu_B$，检验

$$
H_0:\theta\le 0\quad\text{对}\quad H_1:\theta>0
$$

的单侧成组序贯检验，分析 $k$ 的标准化统计量为

$$
Z_k=\bigl(\bar X_A^{(k)}-\bar X_B^{(k)}\bigr)\sqrt{\mathcal I_k},
\qquad
\mathcal I_k=\left(\frac{\sigma_A^2}{n_{Ak}}+\frac{\sigma_B^2}{n_{Bk}}\right)^{-1}.
\tag{30.1}
$$

$\mathcal I_k$ 是 $\theta$ 在分析 $k$ 处的信息量；$\operatorname{Var}(\hat\theta^{(k)})=1/\mathcal I_k$。若信息量序列 $\mathcal I_1,\ldots,\mathcal I_K$ 预先固定，且边界按第 5 章选取，则 $Z_1,\ldots,Z_K$ 服从典范联合分布 (3.1)，Ⅰ类错误与功效都按固定信息设计计算。

**损失函数。** 设试验在阶段 $\tau$ 终止，$n_{A\tau}$、$n_{B\tau}$ 是此时的累积样本量。定义

$$
L(\theta)=u(\theta)\,n_{A\tau}+v(\theta)\,n_{B\tau},
\tag{30.2}
$$

其中权重 $u(\theta),v(\theta)>0$：当 $\theta<0$ 时 A 是劣效治疗，$u(\theta)$ 应随 $\theta$ 减小而增大；当 $\theta>0$ 时 B 是劣效治疗，$v(\theta)$ 应随 $\theta$ 增大而增大。原书采用 Jennison & Turnbull (2001b) 的特殊形式：

$$
u(\theta)=
\begin{cases}
1,&\theta\ge 0,\\
a^{-\theta/\delta},&\theta\le 0,
\end{cases}
\qquad
v(\theta)=
\begin{cases}
a^{\theta/\delta},&\theta\ge 0,\\
1,&\theta\le 0,
\end{cases}
\tag{30.3}
$$

其中 $\delta$ 是功效条件中出现的治疗效应，$a>0$ 是「减少 ITN 相对于减少总样本量」的权重。于是

$$
L(\theta)=
\begin{cases}
n_{A\tau}+a^{\theta/\delta}n_{B\tau},&\theta\ge 0,\\[2pt]
a^{-\theta/\delta}n_{A\tau}+n_{B\tau},&\theta\le 0.
\end{cases}
$$

**最优分配比。** 在固定信息量 $\mathcal I$ 的约束下最小化 (30.2)。用拉格朗日乘子：最小化 $u n_A+v n_B$，约束 $\sigma_A^2/n_A+\sigma_B^2/n_B=1/\mathcal I$。一阶条件给出

$$
\frac{n_{A\tau}}{n_{B\tau}}=\frac{\sigma_A}{\sigma_B}\,w(\theta),
\qquad
w(\theta)=\sqrt{\frac{v(\theta)}{u(\theta)}}=a^{\theta/(2\delta)}.
\tag{30.4}
$$

代回约束，得到

$$
n_{A\tau}=\sigma_A\{\sigma_A+\sigma_B w(\theta)\}\mathcal I,
\qquad
n_{B\tau}=\sigma_B\{\sigma_A+\sigma_B w(\theta)\}\frac{\mathcal I}{w(\theta)}.
\tag{30.4'}
$$

> **推导要点**：把 $n_A=\sigma_A w t$、$n_B=\sigma_B t$ 代入约束，解出 $t=\mathcal I(\sigma_A/w+\sigma_B)$，再乘回去即可。这个推导也解释了为什么 $\sigma_A/\sigma_B$ 会出现在比值里：方差大的治疗需要更多样本才能提供同样的信息，哪怕两个治疗的「重要性」相同。

**$a$ 怎么读。** $w(\theta)=a^{\theta/(2\delta)}$。若 $a=4$：

- $\theta=0$：$w=1$，两治疗等分配（若 $\sigma_A=\sigma_B$）。
- $\theta=\delta/2$：$w=4^{1/4}=\sqrt2\approx1.414$，A 比 B 多约 41%。
- $\theta=\delta$：$w=4^{1/2}=2$，A 是 B 的两倍。
- $\theta=2\delta$：$w=4$，A 是 B 的四倍。

所以 $a=4$ 不是「4:1」，而是「在 $\theta=\delta$ 时 2:1」；$a$ 越大，同一 $\theta$ 下分配越偏向较优治疗，ITN 降得越多，ASN 升得也越多。

```html
<script src="assets/ch30-data.js"></script>
```

### 交互演示：图 30.1　目标分配比与目标样本量

下面的图把 (30.4') 画出来：给定 $a$ 与 $\theta$，目标分配比是多少，两个治疗各需要多少样本才能达到固定信息量 $\mathcal I_5=\mathcal I_f$。注意这是**目标**，不是实际 RAR 试验的 realized 分配；后者要经过估计、延迟与取整，见图 30.4。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 30.1　目标分配比 $w(\theta)$ 与目标样本量</p>
    <p class="viz-sub">按 (30.4') 计算，$\delta=1$，$\mathcal I_5=\mathcal I_f=10.5074$，固定样本 100 例/组。拖动 $\theta$、切换 $a$；曲线是目标，不是实际试验的 realized 分配。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch30-a1">权重参数 $a$</label>
        <select id="ch30-a1">
          <option value="1">1（等分配）</option>
          <option value="2">2</option>
          <option value="4" selected>4（原书例子）</option>
          <option value="8">8</option>
        </select>
      </div>
      <div class="ctl">
        <label for="ch30-th1">治疗效应 $\theta$ <output id="ch30-th1-out">1.00</output></label>
        <input type="range" id="ch30-th1" min="-0.5" max="2" step="0.05" value="1">
      </div>
    </div>
    <div id="ch30-fig1"></div>
    <div class="viz-readout prose" id="ch30-read1"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>目标 $n_A$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>目标 $n_B$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>平均 $(n_A+n_B)/2$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch30-fig1");
    var aSel = document.getElementById("ch30-a1");
    var thIn = document.getElementById("ch30-th1");
    var thOut = document.getElementById("ch30-th1-out");
    if (!host || !aSel || !thIn || !window.Sequential) return;
    var If = 10.5074, sig2 = 100 / (2 * If), delta = 1;

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var a = +aSel.value, th = +thIn.value;
      thOut.textContent = th.toFixed(2);
      var xs = [], nA = [], nB = [], avg = [];
      for (var x = -0.5; x <= 2.0001; x += 0.02) {
        var r = Math.pow(a, x / (2 * delta));
        var A = sig2 * If * (r + 1);
        var B = sig2 * If * (1 + 1 / r);
        xs.push(+x.toFixed(2));
        nA.push([+x.toFixed(2), A]);
        nB.push([+x.toFixed(2), B]);
        avg.push([+x.toFixed(2), (A + B) / 2]);
      }
      var chart = new Sequential.Chart(host, {
        height: 330,
        xLabel: "治疗效应 θ", yLabel: "目标样本量",
        xDomain: [-0.5, 2], yDomain: [0, 330],
        xTicks: 6, yTicks: 6,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([-0.5, 2], [0, 330]).axes();
      chart.line(nA, { color: "var(--series-1)", width: 2.2 });
      chart.line(nB, { color: "var(--series-2)", width: 2.2 });
      chart.line(avg, { color: "var(--series-3)", width: 1.8, dash: "6 4" });
      chart.vline(th, { color: "var(--accent)", dash: "4 3", label: th.toFixed(2) });

      var r = Math.pow(a, th / (2 * delta));
      var A = sig2 * If * (r + 1);
      var B = sig2 * If * (1 + 1 / r);
      chart.dots([[th, A]], { color: "var(--series-1)", r: 4.5 });
      chart.dots([[th, B]], { color: "var(--series-2)", r: 4.5 });
      chart.dots([[th, (A + B) / 2]], { color: "var(--series-3)", r: 4.5 });

      var inferior = th > 0 ? "B（对照）" : (th < 0 ? "A（新治疗）" : "无（θ=0）");
      var itn = th > 0 ? B : (th < 0 ? A : 0);
      document.getElementById("ch30-read1").innerHTML =
        "在 <strong>θ = " + th.toFixed(2) + "</strong>、<strong>a = " + a + "</strong> 下：" +
        "目标比 $n_A/n_B$ = <strong>" + r.toFixed(3) + "</strong>，" +
        "目标样本量 $n_A$ = <strong>" + A.toFixed(1) + "</strong>，" +
        "$n_B$ = <strong>" + B.toFixed(1) + "</strong>，平均 <strong>" +
        ((A + B) / 2).toFixed(1) + "</strong>。劣效治疗是 " + inferior +
        "，目标 ITN = <strong>" + itn.toFixed(1) + "</strong>。" +
        (th === 0 ? " θ=0 时两边都不是劣效治疗，ITN 按 0 处理。" : "");
    }
    aSel.addEventListener("change", draw);
    thIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 三条目标曲线在 $\theta=0$ 处交于 100；这是固定样本 100 例/组的基准。
- $\theta>0$ 时 $n_A$ 上升、$n_B$ 下降；$\theta<0$ 时反过来。平均曲线在 $\theta=0$ 处最低，向两侧上升——这就是「降低 ITN 会抬高 ASN」的几何表现。
- $a=1$ 时三条曲线都停在 100：目标比恒为 1，RAR 退化为等分配。
- $a$ 越大，曲线越陡；$a=4$ 在 $\theta=1$ 处给出 150/75，在 $\theta=2$ 处给出 250/62.5。

### 30.2.2 一条可执行的抽样规则

目标比 (30.4) 依赖未知的 $\theta$。执行时用当前估计 $\hat\theta$ 替代，并把样本量取整。

**第一阶段。** 为了同时满足 $\mathcal I_1$ 与 (30.4)，取

$$
m_{A1}=\sigma_A\{\sigma_A+\sigma_B w(\tilde\theta)\}\mathcal I_1,
\qquad
m_{B1}=\sigma_B\{\sigma_A+\sigma_B w(\tilde\theta)\}\frac{\mathcal I_1}{w(\tilde\theta)},
\tag{30.5}
$$

其中 $\tilde\theta$ 是 $\theta$ 的初步估计（来自历史数据、预试验或临床先验）。若没有可用的 $\tilde\theta$，取 $w(\tilde\theta)=1$，即第一阶段等分配。取整为整数。

**后续阶段。** 设在阶段 $k-1$ 未终止，正在规划阶段 $k$（$2\le k\le K$）。把当前估计 $\hat\theta^{(k-1)}$ 代入 (30.4)，希望分析 $k$ 时的累积样本量满足

$$
\frac{n_{Ak}}{n_{Bk}}=\frac{\sigma_A}{\sigma_B}w(\hat\theta^{(k-1)}),
$$

并通过 (30.1) 达到 $\mathcal I_k$。由此得到**本阶段要新增**的组规模：

$$
\begin{aligned}
m_{Ak}&=\sigma_A\{\sigma_A+\sigma_B w(\hat\theta^{(k-1)})\}\mathcal I_k-n_{A,k-1},\\
m_{Bk}&=\sigma_B\{\sigma_A+\sigma_B w(\hat\theta^{(k-1)})\}\frac{\mathcal I_k}{w(\hat\theta^{(k-1)})}-n_{B,k-1}.
\end{aligned}
\tag{30.6}
$$

同样取整。若 $m_{Ak}$ 或 $m_{Bk}$ 为负，把该分配置零，并在另一组上补足观测以满足 (30.1)。负分配的意思是：此前已经在该组分了「太多」患者，按目标比本阶段不应再加，甚至要「倒扣」；实际试验不能倒扣，只能停止该组入组、把新增样本全部给另一组。

**最小组规模 $m^*$。** 有人更愿意在每一阶段给两个组都设一个下限 $m^*$：若 (30.6) 给出的 $m_{Ak}$ 或 $m_{Bk}<m^*$，把它提到 $m^*$，再在另一组补足信息。理由有两个：

1. **保留随机化与盲态。** 如果某一阶段某一组一个都不入，分配就变成确定性的，患者与研究者都可能猜到下一例的治疗。
2. **防范时间趋势。** 若患者人群或治疗实施随时间变化，极端不平衡会把时间效应与治疗效应混在一起。不过原书提醒：更好的策略是把时间趋势写进模型（§30.2.4），而不是靠一个最小组规模「挡住」。

> **易错点：负分配不是「算出负数就报错」。** 它是一个信号：此前阶段的分配已经越过了当前目标。正确处理是「该组本阶段新增为零，另一组补足」，而不是把负数取绝对值，也不是直接把两组都设成 $m^*$。后两种做法都会破坏信息量约束。

**一个手算例子。** 设 $\sigma_A=\sigma_B=1$，$\mathcal I_1=2.1$，$\tilde\theta=0$，$a=4$。则 $w(0)=1$，

$$
m_{A1}=1\cdot(1+1)\cdot2.1=4.2,\qquad
m_{B1}=1\cdot(1+1)\cdot2.1/1=4.2.
$$

取整后各 4 例；实际信息量约为 $4/(2\cdot1^2)=2.0$，略低于 2.1。若要求精确，可把其中一组加到 5 例，信息量变为 $(1/5+1/4)^{-1}=2.222$，略高于目标；两种取整都在可接受范围内，但要在设计文件里写清楚用哪一种。

### 30.2.3 为什么这套设计是有效的

这一节是本章的理论核心。结论是：**只要信息量序列预先固定，并且分配规则不依赖某个特定的「缩放样本和」，自适应抽样就不会破坏成组序贯检验的错误率。**

**得分统计量。** 令

$$
S_k=Z_k\sqrt{\mathcal I_k},\qquad k=1,\ldots,K.
$$

$S_k$ 是得分统计量；$Z_k=S_k/\sqrt{\mathcal I_k}$。用 $S$ 表述比用 $Z$ 方便，因为 $S$ 的增量有简单的可加结构。

**缩放样本和。** 定义累积到分析 $k-1$ 的

$$
W_{k-1}=\frac{1}{\sigma^2}\left(\sum_{i=1}^{n_{A,k-1}}X_{Ai}+\sum_{i=1}^{n_{B,k-1}}X_{Bi}\right).
\tag{30.9'}
$$

这里为简单起见假设两治疗公共方差 $\sigma^2$；方差不等的推广只差一些记号。

**允许的依赖。** 典型的自适应规则会让 $n_{Ak},n_{Bk}$ 依赖：

- 此前的累积样本量 $n_{A1},\ldots,n_{A,k-1}$、$n_{B1},\ldots,n_{B,k-1}$；
- 此前的得分统计量 $S_1,\ldots,S_{k-1}$（等价地，此前的 $\hat\theta$）。

**不允许**依赖 $W_{k-1}$。在这一条件下，$S_1,S_2,\ldots$ 的联合分布由

$$
S_1\mid\mathcal I_1\sim N(\mathcal I_1\theta,\mathcal I_1)
\tag{30.7}
$$

与

$$
S_k-S_{k-1}\mid\mathcal I_1,\ldots,\mathcal I_k,S_1,\ldots,S_{k-1}
\sim N\bigl((\mathcal I_k-\mathcal I_{k-1})\theta,\ \mathcal I_k-\mathcal I_{k-1}\bigr),
\quad k\ge2
\tag{30.8}
$$

给出。也就是说，$S_k$ 有独立增量，增量的均值与方差都等于信息增量。

**分解。** 证明的关键是把 $S_k-S_{k-1}$ 写成三项：

$$
\begin{aligned}
S_k-S_{k-1}={}&
\frac{n_{Bk}}{n_{Ak}+n_{Bk}}\frac{1}{\sigma^2}\sum_{i=n_{A,k-1}+1}^{n_{Ak}}X_{Ai}\\
&-\frac{n_{Ak}}{n_{Ak}+n_{Bk}}\frac{1}{\sigma^2}\sum_{i=n_{B,k-1}+1}^{n_{Bk}}X_{Bi}\\
&+\frac{n_{A,k-1}n_{Bk}-n_{B,k-1}n_{Ak}}{(n_{A,k-1}+n_{B,k-1})(n_{Ak}+n_{Bk})}\,W_{k-1}.
\end{aligned}
\tag{30.9}
$$

三项的含义：

1. **第一项**：第 $k$ 阶段新入组的 A 组观测，权重是 $n_{Bk}/(n_{Ak}+n_{Bk})$。
2. **第二项**：第 $k$ 阶段新入组的 B 组观测，权重是 $n_{Ak}/(n_{Ak}+n_{Bk})$。
3. **第三项**：此前观测的缩放样本和 $W_{k-1}$，系数是

$$
c_k=\frac{n_{A,k-1}n_{Bk}-n_{B,k-1}n_{Ak}}{(n_{A,k-1}+n_{B,k-1})(n_{Ak}+n_{Bk})}.
$$

若分配比 $n_{Ak}/n_{Bk}$ 在各次分析之间保持不变，则 $n_{A,k-1}/n_{B,k-1}=n_{Ak}/n_{Bk}$，交叉相乘相等，$c_k=0$，第三项消失。此时 $S_k-S_{k-1}$ 只由新数据构成，独立增量是显然的。若分配比变化，第三项不为零；它把此前数据「重新加权」进增量。

**为什么不能依赖 $W_{k-1}$。** 看 $c_k$ 的符号。设 $n_{A,k-1}=n_{B,k-1}$，并取整数 $b>a>n_{A,k-1}$。两种分配 $(n_{Ak}=a,n_{Bk}=b)$ 与 $(n_{Ak}=b,n_{Bk}=a)$ 给出**相同**的信息量（因为 $\mathcal I_k$ 对 $n_A,n_B$ 对称），但 $c_k$ 在前一情形为正、后一情形为负。如果你根据 $W_{k-1}$ 的大小在这两种分配之间切换，例如「$W_{k-1}$ 大就取 $(a,b)$，否则取 $(b,a)$」，那么 $c_k W_{k-1}$ 就总是正贡献；$S_k-S_{k-1}$ 的分布随机地大于「选择与 $W_{k-1}$ 无关」时的分布。均值被推高，Ⅰ类错误随之膨胀。

> **直觉**：$W_{k-1}$ 是「两组合并的总体水平」。在 $\theta=0$ 下它不含治疗差异信息，但它会放大或缩小你对此前数据的加权。让分配依赖它，等于让「谁进哪一组」取决于一个与治疗效应无关、却会改变统计量尺度的量；这不是合法的自适应，而是把噪声引进了设计。

### 交互演示：图 30.2　让分配依赖 $W_{k-1}$ 会发生什么

下面的两阶段反例把上面的论证变成一条可看的分布。第 1 阶段两组各 20 例，$\sigma^2=1$，$\theta=0$。第 2 阶段在 $(n_{A2},n_{B2})=(10,60)$ 与 $(60,10)$ 之间选择：有效规则固定取 $(10,60)$；违规规则在 $W_1>0$ 时取 $(10,60)$，否则取 $(60,10)$。两种分配的累计信息相同，但 $W_1$ 的系数符号相反。拖动临界值，观察两条密度曲线在尾部的差异。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 30.2　分配依赖 $W_1$ 时 $Z_2$ 的分布</p>
    <p class="viz-sub">教学模拟，100 万次；$\theta=0$，$\sigma^2=1$，第 1 阶段 20 例/组，第 2 阶段 10/60 或 60/10。虚线为有效规则，实线为按 $W_1$ 符号交换分配的违规规则。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch30-c2">临界值 $c$ <output id="ch30-c2-out">1.96</output></label>
        <input type="range" id="ch30-c2" min="1.2" max="2.8" step="0.02" value="1.96">
      </div>
    </div>
    <div id="ch30-fig2"></div>
    <div class="viz-readout prose" id="ch30-read2"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>有效规则（固定 10/60）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>违规规则（按 $W_1$ 交换）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch30-fig2");
    var cIn = document.getElementById("ch30-c2");
    var cOut = document.getElementById("ch30-c2-out");
    if (!host || !cIn || !window.CH30 || !window.Sequential) return;
    var D = window.CH30.wdependent;
    var z = D.z, hv = D.valid, hi = D.invalid;

    function tail(dens, c) {
      var s = 0;
      for (var i = 0; i < z.length; i++) {
        if (z[i] >= c) s += dens[i] * 0.2;
      }
      return s;
    }

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var c = +cIn.value;
      cOut.textContent = c.toFixed(2);
      var chart = new Sequential.Chart(host, {
        height: 320,
        xLabel: "Z₂", yLabel: "密度",
        xDomain: [-3, 5], yDomain: [0, 0.45],
        xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([-3, 5], [0, 0.45]).axes();
      var pv = [], pi = [];
      for (var i = 0; i < z.length; i++) {
        pv.push([z[i], hv[i]]);
        pi.push([z[i], hi[i]]);
      }
      chart.line(pv, { color: "var(--series-1)", width: 2.2, dash: "6 4" });
      chart.line(pi, { color: "var(--series-3)", width: 2.2 });
      chart.vline(c, { color: "var(--accent)", dash: "4 3", label: c.toFixed(2) });

      var exact = Math.abs(c - 1.96) < 0.001;
      var tv = exact ? D.typeI[0] : tail(hv, c);
      var ti = exact ? D.typeI[1] : tail(hi, c);
      document.getElementById("ch30-read2").innerHTML =
        "在临界值 <strong>" + c.toFixed(2) + "</strong> 处：有效规则的尾概率" +
        (exact ? "" : "（直方图近似）") + "约 <strong>" +
        (tv * 100).toFixed(2) + "%</strong>，违规规则约 <strong>" + (ti * 100).toFixed(2) +
        "%</strong>。单看 1.96 处，违规规则的Ⅰ类错误是 " + (ti / Math.max(tv, 1e-6)).toFixed(2) +
        " 倍；两条分布的整体均值相差约 <strong>" + (D.meanZ[1] - D.meanZ[0]).toFixed(3) +
        "</strong>。这不是「稍微多拒一点」，而是分布整体右移。";
    }
    cIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 有效规则的分布以 0 为中心，1.96 以外的面积约 2.5%。
- 违规规则的分布整体右移，均值约 0.25；1.96 以外的面积约 3.8%。如果把第 2 阶段的分配做得更极端（例如 5/80），偏移会更大。
- 两条曲线的形状都不是简单的平移：违规规则的方差也略有变化，因为两种分配的 $n_A,n_B$ 不同。但主效应是均值偏移。

### 30.2.4 联合分布还不够：典范条件分布从哪里来

(30.7)–(30.8) 给出的是 $S_1,\ldots,S_K$ 的**联合分布**。要保证成组序贯检验的错误率，我们需要更强的东西：给定 $\mathcal I_1,\ldots,\mathcal I_K$ 时，$Z_k=S_k/\sqrt{\mathcal I_k}$ 的条件联合分布必须是典范形式 (3.1)。

这两件事不一样。原书给了一个尖锐的例子：若抽样规则在 $S_1>0$ 时产生一个 $\mathcal I_2$ 值、在 $S_1<0$ 时产生另一个 $\mathcal I_2$ 值，那么给定 $\mathcal I_2$ 的任一取值，$S_1$ 的条件分布都不是正态的——它被截断在正半轴或负半轴。联合分布 (30.7)–(30.8) 仍然成立，但条件分布 (3.1) 不成立；边界按 (3.1) 校准，错误率就会偏。

**修复办法**：把信息量序列 $\mathcal I_1,\ldots,\mathcal I_K$ **预先固定**，独立于 $S_1,\ldots,S_K$ 的取值。此时 (30.7)–(30.8) 蕴含 (3.1)，因为条件在固定的 $\mathcal I$ 上不会引入截断。§30.2.1–§30.2.2 的规则正是这样定义的：每个阶段都按 (30.6) 精确达到预定的 $\mathcal I_k$，所以 (3.1) 自动成立，错误率与同样信息量、同样边界的非自适应检验相同。

**可以放宽一点。** 实际组规模有随机性，观测信息量会有扰动。关键是：对 $k=2,\ldots,K$，$\mathcal I_k$ 必须在统计上独立于 $S_1,\ldots,S_{k-1}$。满足这一条，就可以用第 8 章的错误消耗进路处理可变信息量。注意「独立」比「不相关」强；仅仅让 $\mathcal I_k$ 的期望不依赖过去是不够的。

> **作者观点**：这一段是原书对「自适应设计为什么合法」的标准回答。它不依赖于贝叶斯论证，也不依赖于「条件不变性」这类组合检验工具；它依赖的是**信息量固定 + 得分统计量的独立增量**。这也解释了为什么本章的 RAR 规则要费劲地满足 (30.1)：不是为了好看，而是为了把 $Z$ 的联合分布钉在 (3.1) 上。

### 30.2.5 时间趋势：按阶段分层

RAR 可能造成组内样本量 $m_{Ak}$ 与 $m_{Bk}$ 严重不平衡。如果患者人群或治疗实施随时间变化，这种不平衡会把时间效应混进治疗比较。Peto (1985) 与 ECMO 试验的批评都是这个问题的经典案例：第二阶段缺少同期对照，治疗组之间可能不可比。

**两种处理。**

1. **把时间趋势作为协变量。** 把线性或二次时间项与其他协变量一起放进正态线性模型，用 Jennison & Turnbull (2001b) 的推广。这适合趋势形状已知、可以用少数参数描述的情形。
2. **按阶段分层。** 允许每个阶段有任意未知的偏移 $\gamma_k$，在阶段内部比较 A 与 B。这是本节要讲的做法；它不假设趋势的形状。

**模型。** 第 $k$ 阶段的观测：

$$
X_{Ai}\sim N(\mu_A+\gamma_k,\sigma^2),\qquad
X_{Bi}\sim N(\mu_B+\gamma_k,\sigma^2),
$$

$\gamma_1,\ldots,\gamma_K$ 是未知滋扰参数。$\theta=\mu_A-\mu_B$。每个阶段内的差异

$$
\bar X_A^{(k)}-\bar X_B^{(k)}
$$

是 $\theta$ 的无偏估计，但与 $\theta$ 的方差为

$$
w_k^{-1}=\frac{\sigma_A^2}{m_{Ak}}+\frac{\sigma_B^2}{m_{Bk}}.
\tag{30.11}
$$

**合并估计。** 基于前 $k$ 个阶段，$\theta$ 的极大似然估计是反方差加权平均：

$$
\hat\theta^{(k)}=\frac{1}{w_1+\cdots+w_k}\sum_{i=1}^{k}w_i\bigl(\bar X_A^{(i)}-\bar X_B^{(i)}\bigr),
\tag{30.10}
$$

其中 $w_i$ 由 (30.11) 给出。注意

$$
\operatorname{Var}(\hat\theta^{(k)})=(w_1+\cdots+w_k)^{-1}.
$$

定义

$$
\mathcal I_k=\sum_{i=1}^{k}w_i,
$$

则 $Z_k=\hat\theta^{(k)}\sqrt{\mathcal I_k}$。在固定 $\mathcal I_1,\ldots,\mathcal I_K$ 的条件下，$\{Z_k\}$ 的联合分布不依赖 $\gamma_1,\ldots,\gamma_K$，仍服从 (3.1)。因此可以像不分层时一样选边界，Ⅰ类错误与功效不变。

**分配规则。** 在固定信息量序列的约束下最小化 (30.2)，得到第 $k$ 组的最优分配：

$$
m_{Ak}=\sigma_A\{\sigma_A+\sigma_B w(\theta)\}(\mathcal I_k-\mathcal I_{k-1}),
\qquad
m_{Bk}=\sigma_B\{\sigma_A+\sigma_B w(\theta)\}\frac{\mathcal I_k-\mathcal I_{k-1}}{w(\theta)},
\tag{30.12}
$$

$k=1,\ldots,K$，$\mathcal I_0=0$。注意这里用的是**增量信息** $\mathcal I_k-\mathcal I_{k-1}$，不是累积信息；这是分层设计与 §30.2.2 的累积规则 (30.6) 的一个关键区别。执行时把 $\theta$ 换成 $\hat\theta^{(k-1)}$；第一阶段仍用 (30.5)。

**代价。** 分层分析只比较阶段内部，不允许用后续更精确的 $\hat\theta$ 去「纠正」早先阶段的次优分配。因此，同样的 $a$ 下，分层 RAR 的 ITN 降幅通常小于不分层版本。原书 §30.3 的例子会看到这一点：因为延迟一组、且第三组才开始调整，ITN 没有降到目标值；如果改用不分层分析，$E(N_A)$ 与 $E(N_B)$ 会几乎贴着目标曲线。

> **教学补充：分层与协变量调整的区别。** 分层把每个阶段当成一个独立的层，允许 $\gamma_k$ 任意、完全不相关；协变量调整假设时间趋势可以用线性或二次项描述，因而借用跨阶段的信息。前者更稳健，后者更有效。选择哪一个，取决于你对趋势形状的了解，以及你是否愿意为稳健性付出样本量。

### 30.2.6 方差未知

若 $\sigma_A^2,\sigma_B^2$ 未知，可以把上面的程序改成基于近似的、**不合并方差**的两样本 $t$ 统计量，并用 $t$ 分布的显著性水平定义成组序贯边界（第 4.6、5.6、6.2.4 节）。具体做法：

- 阶段 $k=2,\ldots,K$ 的分配用 (30.6)，把 $\sigma_A,\sigma_B$ 换成前 $k-1$ 个阶段的估计；
- 第一阶段用 (30.5)，需要 $\sigma_A,\sigma_B$ 的初步估计与 $\theta$ 的初步估计；
- 边界按 $t$ 分布校准，信息量用估计值代入。

这不是精确的 $t$ 版本；精确的联合分布要处理方差估计与得分统计量的相关（第 15 章）。但在大样本下，近似通常够用。

**一个重要的副产品。** 若 $\sigma_A^2\ne\sigma_B^2$，即使 $u(\theta)\equiv v(\theta)$（即 $a=1$，不特别偏向降低 ITN），最优比 (30.4) 也不等于 1。原因是方差大的治疗需要更多样本才能提供同样的信息；把更多患者分到方差大的组，可以降低总样本量。因此，**自适应分配可以同时降低 ASN 与 ITN**，即使你只看重 ASN，RAR 也可能有帮助。这一点在原书 §30.2.5 被特别指出，也是 RAR 相对固定等分配的一个常被忽略的优势。

---

## 30.3 一个完整的例子

### 30.3.1 设计设定

原书用 Jennison (2023b) 在 Robertson et al. (2023) 讨论中给出的例子。背景是 §30.2 开头的单侧两治疗比较。

- 方差相等：$\sigma_A^2=\sigma_B^2=\sigma^2$。
- $\alpha=0.025$（单侧），在 $\theta=\delta$ 处功效 $1-\beta=0.9$。
- 固定样本检验需要信息 $\mathcal I_{f,1}$，由 (5.1) 定义；取 $\sigma^2,\delta$ 使**每组 100 例**的固定样本检验恰好达到这些错误率。于是后面给出的期望样本量也可以读成「固定样本量的百分比」。
- 研究有**四次期中分析 + 一次最终分析**，共五次分析。
- 先假设期中分析只用于决定随机化比例，**不作提前停止**。因此 $\mathcal I_5=\mathcal I_{f,1}$，$\mathcal I_k=(k/5)\mathcal I_5$，$k=1,\ldots,4$。
- 功效 0.9 指定在 $\theta=\delta$。
- 损失函数 (30.3)，$a=4$。目标比

$$
\frac{n_{A\tau}}{n_{B\tau}}=a^{\theta/(2\delta)}=4^{\theta/2}.
$$

特别地：

$$
n_{A\tau}=n_{B\tau}\ \text{当}\ \theta=0,\qquad
n_{A\tau}=\sqrt2\,n_{B\tau}\ \text{当}\ \theta=\delta/2,\qquad
n_{A\tau}=2n_{B\tau}\ \text{当}\ \theta=\delta.
$$

- **应答延迟一组**：某阶段随机化的患者，其应答要到下一次分析才可观察。因此第一次期中分析没有任何应答；第 1 阶段患者的应答在第二次期中分析时观察到；依此类推。
- 用 §30.2.4 的分层方法处理时间趋势，所以数据分析按阶段分层。
- 因为直到分析 2 才有 $\theta$ 的估计，第 1、2 阶段采用等分配。此后：

$$
\hat\theta^{(2)}=\bar X_A^{(1)}-\bar X_B^{(1)},
$$

用 $\hat\theta^{(2)}$ 选 $m_{A3},m_{B3}$，使

$$
\frac{m_{A3}}{m_{B3}}=w(\hat\theta^{(2)})=a^{\hat\theta^{(2)}/(2\delta)},
\qquad
\left(\frac{\sigma^2}{m_{A3}}+\frac{\sigma^2}{m_{B3}}\right)^{-1}=\frac15\mathcal I_{f,1}.
$$

类似地，

$$
\hat\theta^{(3)}=\frac12\left\{(\bar X_A^{(1)}-\bar X_B^{(1)})+(\bar X_A^{(2)}-\bar X_B^{(2)})\right\},
$$

用于 $m_{A4},m_{B4}$；而

$$
\hat\theta^{(4)}=\frac13\left\{(\bar X_A^{(1)}-\bar X_B^{(1)})+(\bar X_A^{(2)}-\bar X_B^{(2)})+(\bar X_A^{(3)}-\bar X_B^{(3)})\right\},
$$

用于 $m_{A5},m_{B5}$。

> **注意**：这里用的是 §30.2.4 的增量分配 (30.12)，不是 §30.2.2 的累积分配 (30.6)。前两组等分配，所以累计比在第三组之前一直是 1；第三组起，每组按当前目标比新增，累计比逐渐靠近目标，但不会立刻跳到目标。这正是原书图 30.1 中 RAR 曲线低于目标曲线的原因之一。

### 交互演示：图 30.3　五次分析、延迟一组：哪一阶段的数据在什么时候可用

下面的时间轴把「应答延迟」画清楚。拖动延迟组数，观察每个分析点能看到哪些阶段的应答，以及每个阶段的分配能用到哪一次分析的估计。默认延迟一组：分析 1 没有数据，分析 2 看到阶段 1，阶段 3 才开始按估计调整。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 30.3　五次分析、延迟一组：数据到达与分配决策的时间轴</p>
    <p class="viz-sub">示意图，非原书图。横轴是分析时点；上排是分析，下排是入组阶段。绿色表示该分析可用的阶段数据；箭头表示该阶段的分配用哪一次分析的估计。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch30-delay">应答延迟 <output id="ch30-delay-out">1 组</output></label>
        <input type="range" id="ch30-delay" min="0" max="2" step="1" value="1">
      </div>
    </div>
    <div id="ch30-fig3"></div>
    <div class="viz-readout prose" id="ch30-read3"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>该分析可用的阶段</span>
      <span class="item"><span class="swatch" style="background:var(--ink-4)"></span>尚未到达</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>分配所用估计</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch30-fig3");
    var dIn = document.getElementById("ch30-delay");
    var dOut = document.getElementById("ch30-delay-out");
    if (!host || !dIn) return;
    var NS = "http://www.w3.org/2000/svg";

    function E(tag, attrs, parent) {
      var e = document.createElementNS(NS, tag);
      for (var k in attrs) e.setAttribute(k, attrs[k]);
      parent.appendChild(e);
      return e;
    }

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var d = +dIn.value;
      dOut.textContent = d + " 组";
      var W = 880, H = 400;
      var A = [150, 300, 450, 600, 750];
      var yA = 95, yS = 255;
      host.innerHTML = "";
      var svg = E("svg", { viewBox: "0 0 " + W + " " + H, width: "100%", role: "img" }, host);

      // title rows
      E("text", { x: 30, y: 40, "font-size": 12, fill: "var(--ink-2)" }, svg).textContent = "分析";
      E("text", { x: 30, y: 220, "font-size": 12, fill: "var(--ink-2)" }, svg).textContent = "阶段";

      // analysis nodes
      for (var a = 1; a <= 5; a++) {
        E("circle", { cx: A[a - 1], cy: yA, r: 22, fill: "var(--surface-2)", stroke: "var(--line-strong)" }, svg);
        E("text", { x: A[a - 1], y: yA + 4, "text-anchor": "middle", "font-size": 12, fill: "var(--ink-1)" }, svg).textContent = "A" + a;
        var avail = Math.max(0, a - d);
        var lbl = avail > 0 ? "1–" + avail : "∅";
        E("text", { x: A[a - 1], y: yA + 42, "text-anchor": "middle", "font-size": 10, fill: "var(--ink-3)" }, svg).textContent = "数据: " + lbl;
      }

      // stage bars between/around analyses
      for (var s = 1; s <= 5; s++) {
        var x = (s === 1) ? 75 : A[s - 2] + 15;
        var w = (s === 1) ? 75 : 120;
        var arrive = s + d;
        var reached = arrive <= 5;
        E("rect", { x: x, y: yS, width: w, height: 34, rx: 4, fill: reached ? "var(--series-1)" : "var(--ink-4)", opacity: reached ? 0.82 : 0.35 }, svg);
        E("text", { x: x + w / 2, y: yS + 21, "text-anchor": "middle", "font-size": 11, fill: reached ? "#fff" : "var(--ink-2)" }, svg).textContent = "阶段 " + s;
        E("text", { x: x + w / 2, y: yS + 52, "text-anchor": "middle", "font-size": 10, fill: "var(--ink-3)" }, svg).textContent = reached ? "→ A" + arrive : "数据未到";
      }

      // arrival lines
      for (var s2 = 1; s2 <= 5; s2++) {
        var ar = s2 + d;
        if (ar <= 5) {
          var xs = (s2 === 1) ? 112 : A[s2 - 2] + 75;
          E("line", { x1: xs, y1: yS - 4, x2: A[ar - 1], y2: yA + 24, stroke: "var(--series-1)", "stroke-width": 1.2, "stroke-dasharray": "4 3", opacity: 0.7 }, svg);
        }
      }

      // allocation arrows: stage k uses analysis k-1 if it has data
      for (var k = 2; k <= 5; k++) {
        var an = k - 1;
        if (an - d >= 1) {
          var xk = (k === 1) ? 112 : A[k - 2] + 75;
          E("path", { d: "M " + A[an - 1] + " " + (yA + 28) + " C " + A[an - 1] + " " + (yA + 80) + ", " + xk + " " + (yS - 50) + ", " + xk + " " + (yS - 4), fill: "none", stroke: "var(--accent)", "stroke-width": 1.5, "stroke-dasharray": "5 4" }, svg);
          E("text", { x: xk + 8, y: yS - 12, "font-size": 10, fill: "var(--accent)" }, svg).textContent = "用 A" + an + " 的 θ̂";
        }
      }

      var firstData = d + 1;
      var firstAdj = d + 2;
      document.getElementById("ch30-read3").innerHTML =
        "延迟 <strong>" + d + "</strong> 组时：第一次有应答数据的分析是 <strong>A" + Math.min(firstData, 5) + "</strong>" +
        (firstData > 5 ? "（本例中五次分析都看不到数据，设计不可行）" : "") +
        "；第一次能按估计调整分配的是 <strong>阶段 " + Math.min(firstAdj, 5) + "</strong>" +
        (firstAdj > 5 ? "（本例中没有调整机会）" : "") +
        "。每个分析只纳入已经到达的阶段；pipeline 患者计入样本量，但不进入该次分析。" +
        (d === 0 ? " 即时应答：A1 就能看到阶段 1，阶段 2 起即可调整。" : "");
    }
    dIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 延迟一组时，A1 的数据集是空集；A2 只有阶段 1；A3 有阶段 1–2；依此类推。
- 阶段 3 的分配用 A2 的 $\hat\theta$；阶段 4 用 A3；阶段 5 用 A4。前两个阶段没有可用的估计，所以等分配。
- 延迟两组时，A1、A2 都没有数据，阶段 3、4 都无法调整；这会让 RAR 的 ITN 收益进一步缩小。
- pipeline 患者是「已随机化但应答未到」的人；他们计入 $N_A,N_B$，但不进入当前分析。这就是为什么原书图 30.2 的 GS 曲线在最终分析时仍可能比「实际信息量」看起来更大。

### 30.3.2 原书图 30.1：RAR 降低了 ITN，但没有降到目标

原书图 30.1 画出两件事：

- **Target（实线）**：若 $\theta$ 已知、每阶段都精确按 (30.4) 分配，$E(N_A)$、$E(N_B)$ 与平均样本量随 $\theta$ 的目标曲线。
- **RAR（虚线）**：实际执行 §30.2.4 的分层 RAR，应答延迟一组时得到的曲线。

读图要点：

1. 在 $\theta=0$ 处，目标与 RAR 都从 100/100 出发；$\theta>0$ 时 RAR 的 $E(N_A)$ 低于目标、$E(N_B)$ 高于目标——它确实把更多患者分给了 A，但**没有目标那么极端**。
2. 在 $\theta=\delta=1$ 处，目标约为 150/75；RAR 的 $E(N_A)$ 更低、$E(N_B)$ 更高。原书说「ITN 没有降到目标值那么低」，原因包括：分层分析不允许跨阶段纠正、延迟一组、第三组才开始调整。
3. 若改为**即时应答**（从第 2 组起就调整），$E(N_A)$ 与 $E(N_B)$ 同目标曲线的差距约减半。
4. 若改用**不分层分析**，即使应答延迟一组，$E(N_A)$ 与 $E(N_B)$ 也会几乎贴着目标。这说明「分层」是 ITN 收益损失的主要来源之一：它稳健，但代价是放弃了跨阶段借用信息的机会。

> **表的读法**：原书图 30.1 的纵轴是期望样本量，横轴是 $\theta$。目标曲线不是「固定 200 例」，而是「在固定信息量 $\mathcal I_5=\mathcal I_f$ 下，按最优比分配所需的两组样本量」。所以目标总样本量随 $|\theta|$ 上升：$\theta=0$ 时 200，$\theta=\delta$ 时 225，$\theta=2\delta$ 时 312.5。RAR 的实际总样本量通常低于同 $\theta$ 的目标，因为它没有完全达到目标比；但高于等分配，因为不平衡增加了方差。

**教学模拟。** 表 30.1 是按 §30.2.4 的规则重建的 RAR 设计（每格 20 万次），与原书图 30.1 的定性形状一致。它不是原书曲线的逐点数字化；原书的模拟次数、取整方式、负分配处理与随机种子都未完全说明（问题记录 143）。

| $\theta$ | 目标 $n_A/n_B$ | 目标 $n_A,n_B$ | 延迟一组 $E(N_A),E(N_B)$ | 即时应答 $E(N_A),E(N_B)$ |
|---:|---:|---:|---:|---:|
| $-0.5$ | 0.707 | 85.4, 120.7 | 92.8, 115.5 | 90.7, 121.4 |
| $0$ | 1.000 | 100.0, 100.0 | 102.2, 102.2 | 103.3, 103.5 |
| $0.5$ | 1.414 | 120.7, 85.4 | 115.5, 92.8 | 121.4, 90.7 |
| $1.0$ | 2.000 | 150.0, 75.0 | 134.4, 86.1 | 146.7, 81.7 |
| $1.5$ | 2.828 | 191.4, 67.7 | 161.2, 81.4 | 182.7, 75.4 |
| $2.0$ | 4.000 | 250.0, 62.5 | 198.7, 78.1 | 233.4, 70.9 |

*表 30.1　目标分配与 RAR 实际分配的对照（教学模拟，非原书数据）。*

读表：

- 在 $\theta=0$，延迟与即时都略高于 100/100，原因是 $w(\hat\theta)=4^{\hat\theta/2}$ 是凸函数，估计噪声使平均分配比略大于 1（Jensen 效应）；这不是设计偏倚，而是「用估计替代真值」的代价。
- 在 $\theta=1$，延迟 RAR 的 $E(N_A)=134.4$，目标 150；$E(N_B)=86.1$，目标 75。即：A 少分了、B 多分了，ITN 降得不够。
- 即时应答把 $E(N_A)$ 推到 146.7，接近目标 150；$E(N_B)$ 降到 81.7，接近目标 75。延迟的代价主要是「晚一组才开始调整」。
- 在 $\theta=2$，延迟 RAR 的 $E(N_A)=198.7$，目标 250；差距更大，因为高效应下目标比更极端，而延迟一组让前面几组仍按旧比例分配。

### 交互演示：图 30.4　延迟 vs 即时：实际分配与目标差多少

下图把表 30.1 画成曲线。虚线是目标（$\theta$ 已知、每阶段精确按 (30.4) 分配）；实线是实际 RAR 的 $E(N_A),E(N_B)$。切换「延迟一组」与「即时应答」，拖动 $\theta$，看实际曲线离目标有多远。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 30.4　RAR 的实际分配与目标分配</p>
    <p class="viz-sub">教学模拟，每格 20 万次；$a=4$，$\delta=1$，五阶段，$\mathcal I_k=k\mathcal I_f/5$。虚线为目标，实线为实际；切换延迟模式。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch30-mode">应答时序</label>
        <select id="ch30-mode">
          <option value="delay" selected>延迟一组（原书例子）</option>
          <option value="immediate">即时应答</option>
        </select>
      </div>
      <div class="ctl">
        <label for="ch30-th4">治疗效应 $\theta$ <output id="ch30-th4-out">1.00</output></label>
        <input type="range" id="ch30-th4" min="-0.5" max="2" step="0.1" value="1">
      </div>
    </div>
    <div id="ch30-fig4"></div>
    <div class="viz-readout prose" id="ch30-read4"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>目标（虚线）</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>实际 $E(N_A)$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>实际 $E(N_B)$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch30-fig4");
    var modeSel = document.getElementById("ch30-mode");
    var thIn = document.getElementById("ch30-th4");
    var thOut = document.getElementById("ch30-th4-out");
    if (!host || !modeSel || !thIn || !window.CH30 || !window.Sequential) return;
    var R = window.CH30.rar, T = window.CH30.target;

    function nearest(arr, v) {
      var best = 0, bd = 1e9;
      for (var i = 0; i < arr.length; i++) {
        var d = Math.abs(arr[i] - v);
        if (d < bd) { bd = d; best = i; }
      }
      return best;
    }

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var mode = modeSel.value, th = +thIn.value;
      thOut.textContent = th.toFixed(2);
      var act = mode === "delay" ? R.delay : R.immediate;
      var tA = T.theta.map(function (x, i) { return [x, T.nA[i]]; });
      var tB = T.theta.map(function (x, i) { return [x, T.nB[i]]; });
      var aA = R.theta.map(function (x, i) { return [x, act.ENA[i]]; });
      var aB = R.theta.map(function (x, i) { return [x, act.ENB[i]]; });

      var chart = new Sequential.Chart(host, {
        height: 340,
        xLabel: "治疗效应 θ", yLabel: "期望样本量",
        xDomain: [-0.5, 2], yDomain: [0, 340],
        xTicks: 6, yTicks: 7,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([-0.5, 2], [0, 340]).axes();
      chart.line(tA, { color: "var(--series-3)", width: 1.8, dash: "6 4", opacity: 0.85 });
      chart.line(tB, { color: "var(--series-3)", width: 1.8, dash: "6 4", opacity: 0.85 });
      chart.line(aA, { color: "var(--series-1)", width: 2.2 });
      chart.line(aB, { color: "var(--series-2)", width: 2.2 });
      chart.vline(th, { color: "var(--accent)", dash: "4 3", label: th.toFixed(1) });

      var i = nearest(R.theta, th);
      var iT = nearest(T.theta, th);
      var A = act.ENA[i], B = act.ENB[i], TA = T.nA[iT], TB = T.nB[iT];
      chart.dots([[R.theta[i], A]], { color: "var(--series-1)", r: 4.5 });
      chart.dots([[R.theta[i], B]], { color: "var(--series-2)", r: 4.5 });
      var inferior = th > 0 ? "B" : (th < 0 ? "A" : "无");
      var itn = th > 0 ? B : (th < 0 ? A : 0);
      var titn = th > 0 ? TB : (th < 0 ? TA : 0);
      document.getElementById("ch30-read4").innerHTML =
        "在 <strong>θ = " + th.toFixed(2) + "</strong>、<strong>" +
        (mode === "delay" ? "延迟一组" : "即时应答") + "</strong> 下：" +
        "实际 $E(N_A)$ = <strong>" + A.toFixed(1) + "</strong>，目标 " + TA.toFixed(1) +
        "；实际 $E(N_B)$ = <strong>" + B.toFixed(1) + "</strong>，目标 " + TB.toFixed(1) +
        "。劣效治疗是 " + inferior + "，实际 ITN = <strong>" + itn.toFixed(1) +
        "</strong>，目标 ITN = " + titn.toFixed(1) +
        "。实际与目标的差距主要来自延迟和「第三组才开始调整」；即时应答会把差距缩小。";
    }
    modeSel.addEventListener("change", draw);
    thIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 虚线（目标）在 $\theta=0$ 处是 100/100，向两侧张开；实线（实际）张得更慢。
- 延迟一组时，$\theta=2$ 的实际 $E(N_A)$ 约 199，目标 250；即时应答约 233，明显更接近目标。
- 实线在 $\theta=0$ 处略高于 100（约 102），这是 Jensen 效应，不是设计错误。
- 注意：实际曲线的总样本量（$E(N_A)+E(N_B)$）在高 $\theta$ 下低于目标，因为分配没有目标那么极端；但 ITN 高于目标，因为 B 分得比目标多。

### 30.3.3 成组序贯停止：比 RAR 更有效地降低 ITN

现在假设同一个试验采用成组序贯设计，可因有效性或无效性提前停止，但**不作自适应随机化**。

- 单侧幂函数族，参数 $\Delta=0$，五次等间距分析。
- 边界由 (5.3) 给出，$\mathcal I_k=(k/5)\mathcal I_5$，$\mathcal I_5$ 由 (5.4) 给出。
- 从表 5.2 查得 $\tilde C_1(5,0.025,0.1,0)=1.987$，$\tilde C_2(5,0.025,0.1,0)=1.400$，膨胀因子 $1.091$。
- 无效边界是**约束性**的；患者等比例随机到两组。
- 为与 RAR 可比，仍设应答延迟一组，所以每次期中分析都有已治疗但应答未观察的 pipeline 患者。最终分析不纳入 pipeline 患者的数据，但这些患者计入观察到的 $N_A,N_B$。

原书图 30.2 把非自适应 GS 设计与前面的 RAR 设计放在一起。原书的结论是：

- 对某些 $\theta$，GS 的 ITN 更低，而且**不以增加较优治疗上的样本量为代价**。
- 在即时应答的对应图中，GS 的 ITN 在**所有** $\theta$ 上都低于 RAR。
- 这不奇怪：当 $\theta$ 的期中估计大到足以让 RAR 明显偏向一边时，它通常也大到足以让 GS 提前停止。**提前停止比调整分配更果断**：它直接结束试验，而不是继续把患者分到「已知较差」的一边。

> **作者观点**：原书在这里的措辞很克制，但结论很明确——「若认为降低 ITN 很重要，就应采用带提前停止的设计」。RAR 不是降低 ITN 的唯一工具，而且往往不是最有效的工具。

### 30.3.4 同时使用 GS 与 RAR

把成组序贯停止规则与自适应随机化方案结合并不困难：按 §30.2.4 的方法，在每个分析后用 $\hat\theta$ 更新下一组的分配比，同时保留上、下停止边界。原书图 30.3 的实线给出这种 GS+RAR 设计的 $E(N_A),E(N_B)$：

- 仍假设应答延迟一组，所以分配比从第 3 组起才调整；
- 试验在期中停止时，pipeline 患者计入观察到的样本量；
- 新程序的 ITN **处处低于**原书图 30.2 中的两种设计（RAR 无停止、GS 等分配）。

但原书紧接着指出一个简化空间：

- 对负的 $\theta$，RAR 几乎没有影响：只要 $k\ge2$ 的某次分析有 $\hat\theta^{(k)}<0$，无效边界就会被越过，试验终止。
- 对 $\theta>0.5\delta$，观察到的分配比相当稳定。

因此可以用一个**固定分配比**来近似，例如

$$
\frac{m_{Ak}}{m_{Bk}}=1.5,
$$

即每 2 名对照对应 3 名新治疗。原书图 30.3 的虚线给出这种「GS + 固定 3:2」设计的性质。它唯一的缺点是：当 $\theta<0$、新治疗是劣效治疗时，ITN 会增大——因为固定 3:2 仍然把更多患者分给 A。但无效停止边界保证 $\theta<0$ 时试验很可能提前停止；而且，支持开展Ⅲ期试验的证据本身就意味着「治疗效应大幅小于零」的可能性很小。

> **结论**：在这一系列设计里，RAR 的边际价值被质疑。最后这个「GS + 固定 3:2」的设计**易于规划、易于实施**，在Ⅲ期新治疗 vs 标准治疗的背景下，以 ASN 的适度增加实现了降低 ITN 的目标。这不是说 RAR 在理论上无效，而是说在这个具体场景里，它的复杂度没有换来足够的额外收益。

**$a$ 的选择：ITN 与 ASN 的权衡。** 表 30.2 用教学模拟给出 $a=1,2,4,8$ 在 $\theta=0.5,1.0$ 时的 $E(N_A),E(N_B)$、ASN 与 ITN（延迟一组）。$a=1$ 等价于等分配；$a$ 越大，ITN 越低，ASN 越高。

| $a$ | $\theta=0.5$：$E(N_A)/E(N_B)$ | ASN | ITN | $\theta=1.0$：$E(N_A)/E(N_B)$ | ASN | ITN |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 100.0 / 100.0 | 200.0 | 100.0 | 100.0 / 100.0 | 200.0 | 100.0 |
| 2 | 106.0 / 95.7 | 201.7 | 95.7 | 113.0 / 91.6 | 204.6 | 91.6 |
| 4 | 115.5 / 92.8 | 208.3 | 92.8 | 134.4 / 86.1 | 220.5 | 86.1 |
| 8 | 129.0 / 90.9 | 219.9 | 90.9 | 169.0 / 82.5 | 251.5 | 82.5 |

*表 30.2　不同 $a$ 下的 ITN 与 ASN（教学模拟，延迟一组，每格 10 万次）。*

读表：

- 在 $\theta=0.5$，$a$ 从 1 增到 8，ITN 只从 100 降到 90.9，ASN 从 200 升到 219.9；边际收益递减。
- 在 $\theta=1.0$，$a=8$ 把 ITN 降到 82.5，但 ASN 升到 251.5（比 $a=1$ 高 26%）。是否值得，取决于设计者对 ITN 的权重。
- $a=4$ 是一个折中：$\theta=1$ 时 ITN 86.1，ASN 220.5，比 $a=8$ 温和得多。

### 交互演示：图 30.5　ITN 与 ASN 的权衡：改变 $a$

下图把表 30.2 画成「ASN–ITN」平面上的点：每个点对应一个 $a$，越往左下越好（样本量小、劣效治疗数少）。两个系列分别对应 $\theta=0.5$ 与 $\theta=1.0$。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 30.5　ITN 与 ASN 的权衡：$a=1,2,4,8$</p>
    <p class="viz-sub">教学模拟，延迟一组，每格 10 万次。横轴 ASN，纵轴 ITN；点标签为 $a$。越往左下越好。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch30-th5">治疗效应 $\theta$</label>
        <select id="ch30-th5">
          <option value="0.5" selected>0.5</option>
          <option value="1">1.0</option>
        </select>
      </div>
    </div>
    <div id="ch30-fig5"></div>
    <div class="viz-readout prose" id="ch30-read5"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$\theta=0.5$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>$\theta=1.0$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch30-fig5");
    var thSel = document.getElementById("ch30-th5");
    if (!host || !thSel || !window.CH30 || !window.Sequential) return;
    var D = window.CH30.trade;

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var th = +thSel.value;
      var chart = new Sequential.Chart(host, {
        height: 330,
        xLabel: "ASN（总样本量期望）", yLabel: "ITN（劣效治疗数期望）",
        xDomain: [195, 310], yDomain: [75, 105],
        xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([195, 310], [75, 105]).axes();

      ["0.5", "1"].forEach(function (key, si) {
        var pts = [], labels = [];
        for (var i = 0; i < D.a.length; i++) {
          if (String(D.theta[i]) === key) {
            pts.push([D.ASN[i], D.EITN[i]]);
            labels.push([D.ASN[i], D.EITN[i], String(D.a[i])]);
          }
        }
        var color = si === 0 ? "var(--series-1)" : "var(--series-2)";
        chart.line(pts, { color: color, width: 2, dash: si === 0 ? null : "5 3" });
        chart.dots(pts, { color: color, r: 4.5 });
        labels.forEach(function (p) {
          if (si === 1 && p[2] === "1") return;
          chart.label(p[0], p[1], "a=" + p[2], { color: color, anchor: "start", dx: 6, dy: si === 0 ? -6 : 12 });
        });
      });

      var pts = [];
      for (var j = 0; j < D.a.length; j++) {
        if (String(D.theta[j]) === String(th)) pts.push([D.a[j], D.ASN[j], D.EITN[j]]);
      }
      pts.sort(function (x, y) { return x[0] - y[0]; });
      var best = pts[0];
      document.getElementById("ch30-read5").innerHTML =
        "读数取 <strong>θ = " + th.toFixed(1) + "</strong>（图中另画另一条作对照）。$a=1$ 时 ASN = " +
        pts[0][1].toFixed(1) + "，ITN = " + pts[0][2].toFixed(1) +
        "；$a=8$ 时 ASN = " + pts[pts.length - 1][1].toFixed(1) +
        "，ITN = " + pts[pts.length - 1][2].toFixed(1) +
        "。从 $a=1$ 到 $a=8$，ITN 下降 " +
        (pts[0][2] - pts[pts.length - 1][2]).toFixed(1) +
        "，ASN 上升 " + (pts[pts.length - 1][1] - pts[0][1]).toFixed(1) +
        "。没有哪个 $a$ 同时占优；选择取决于你把 ITN 看得多重。";
    }
    thSel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 每个系列从左到右是 $a=1,2,4,8$；越往右 ASN 越大，越往下 ITN 越小。
- 两个系列的形状相似，但 $\theta=1$ 的曲线更陡：效应越大，增加 $a$ 的 ITN 收益越明显，ASN 代价也越大。
- 这张图只描述 RAR 内部的权衡；它没有把 GS 的提前停止算进来。若加上 GS，整条曲线会向左下移动。

**四种方案的定性比较。** 表 30.3 把本章讨论的方案放在一起。注意这些是方向性判断，不是同一模拟下的精确数值；原书的 GS、GS+RAR、固定 3:2 曲线的模拟细节未完全给出（问题记录 143）。

| 方案 | $\theta>0$ 时的 ITN | ASN | 实施复杂度 | 主要风险 |
|---|---|---|---|---|
| RAR，无提前停止 | 低于等分配，但常高于目标 | 高于等分配 | 高 | 分配依赖 $W$、时间趋势、延迟 |
| GS，等分配 | 对某些 $\theta$ 低于 RAR | 通常低于 RAR | 中 | 边界校准、无效边界的 binding 假设 |
| GS + RAR | 通常最低 | 介于两者之间 | 最高 | 上述风险叠加；多臂时 FWER |
| GS + 固定 3:2 | 接近 GS+RAR（$\theta>0$） | 略高于 GS | 低 | $\theta<0$ 时 ITN 增大 |

*表 30.3　四种方案的定性比较（方向性判断，不是同一模拟的精确数值）。*

### 30.3.5 Korn & Freidlin 的批评

原书引用了 Korn & Freidlin (2011) 的结论：

> "we find no benefits to outcome-adaptive randomization over 1:1 randomization, and we recommend the latter. If it is thought that the patient accrual rates will be substantially higher because of the possibility of a higher proportion of patients being randomly assigned to the experimental treatment (because the trial will be more attractive to patients and clinicians), we recommend using a fixed 2:1 randomization instead of an outcome-adaptive randomization."

这段话把 RAR 的两种可能理由分开：

1. **统计效率**：Korn & Freidlin 认为没有收益，建议 1:1。
2. **入组吸引力**：如果更高比例的患者被分到试验治疗能提高入组速度，那么用固定 2:1 就能达到这个目的，不需要让分配依赖结局。

后一点很关键：RAR 的「伦理吸引力」有时其实是「更多患者接受新治疗」的吸引力，而不是「更多患者接受更优治疗」的吸引力。固定 2:1 更简单、更可预测，也不会引入 $W_{k-1}$ 这类统计陷阱。

---

## 30.4 文献与延伸

原书 §30.4 的谱系可以分成五条线：

1. **早期思想**：Thompson (1933)、Robbins (1952)、Anscombe (1963)、Colton (1963)、Cornfield, Halperin & Greenhouse (1969)。
2. **play-the-winner 与有偏硬币**：Zelen (1969) 的 PW，Wei & Durham (1978) 的 RPW；Rosenberger (1993, 1996) 综述；Yao & Wei (1996) 把 RPW 放进成组序贯框架，并用 ACTG076 与 VACURG 数据做回顾性模拟。
3. **SPRT 与自适应分配**：Robbins & Siegmund (1974)、Louis (1975)、Hayre (1979)、Louis (1977)、Hayre & Turnbull (1981a,b,c)。这一支用似然比与鞅论证，不需要 §30.2.3 那套一般的成组序贯理论；它也把 RAR 扩展到指数生存数据与二项数据。
4. **多臂与 MAMS**：Turnbull, Kaspi & Smith (1978)、Jennison, Johnstone & Turnbull (1982)、Coad (1995)；多臂老虎机见 Gittins, Glazebrook & Weber (2011)。Dunnett (1955) 的 $\sqrt K$ 分配、Wassmer (2011)、Wason & Jaki (2012) 的 MAMS 对照分配、Azher, Grayling & Wason (2025) 的阶段变动比例，都是「把更多患者分到对照」而不是「分到较优治疗」的另一种动机。
5. **平台与伞式试验**：BATTLE-2、I-SPY 2 等；Korn & Freidlin (2017) 的批评。BATTLE-2 中 RAR 造成功效损失，一个 120 例平均分到四组的设计可能达到与 200 例 RAR 设计相近的功效；I-SPY 2 中某些亚组的分配不平衡可能导致功效不足。

> **领域共识**：RAR 在文献中很丰富，在确证性试验中的实际使用却很少。原因既有操作层面的（分配规则复杂、药物供应、盲态、统计软件），也有伦理层面的（把「当前看起来更好」当成「更好」可能误导患者）。ECMO 试验与 Eli Lilly 的抗抑郁药试验是少数例外，不是常态。

**与 MAMS 的关系。** Wason & Trippa (2014) 比较了「所有治疗保留到最终分析 + AR」与「多阶段剔除治疗 + 等分配」；结论是：存在有效治疗时 AR 更高效，所有治疗都无效时 MAMS 略优。Lin & Bunn (2017) 得到类似结论：没有有效治疗时 MAMS 更高效；随着「某治疗被剔除」的概率增大，AR 的表现变好。这提示一种混合进路：用 MAMS 的早期剔除处理无效治疗，用 AR 在剩余治疗之间分配。但必须小心 FWER：第 27 章的闭合检验 + Lehmacher–Wassmer 组合检验可以控制 FWER，但把分配比例也做成数据依赖的，会引入新的操作特性问题（Graf et al., 2014）。

---

## 案例

### 案例 30.1　第一阶段分配：方差不等

某两治疗试验，$\sigma_A=1.0$，$\sigma_B=1.5$，$\mathcal I_1=3.0$，$a=4$，$\delta=1$，初步估计 $\tilde\theta=0.2$。

**问题**：求 $m_{A1},m_{B1}$（不取整），并解释为什么 $m_{B1}>m_{A1}$。

**解**：

$$
w(\tilde\theta)=4^{0.2/2}=4^{0.1}=1.1487.
$$

$$
m_{A1}=1.0\cdot(1.0+1.5\cdot1.1487)\cdot3.0
=1.0\cdot(1.0+1.7231)\cdot3.0=8.169,
$$

$$
m_{B1}=1.5\cdot(1.0+1.7231)\cdot\frac{3.0}{1.1487}
=1.5\cdot2.7231\cdot2.6117=10.668.
$$

取整后约 $m_{A1}=8$，$m_{B1}=11$。

**解释**：$\sigma_B>\sigma_A$，B 组的观测噪声更大；在固定信息量下，B 需要更多样本。即使 $\tilde\theta>0$ 让 $w>1$（偏向 A），方差的 1.5 倍仍然把 B 的样本量推高。若 $\sigma_A=\sigma_B$，同样的 $\tilde\theta$ 会给出 $m_{A1}>m_{B1}$。

### 案例 30.2　信息量取整后的偏差

续案例 30.1。取整后 $m_{A1}=8$，$m_{B1}=11$。计算实际信息量，并与 $\mathcal I_1=3.0$ 比较。

**解**：

$$
\mathcal I_1^{\text{actual}}
=\left(\frac{1.0^2}{8}+\frac{1.5^2}{11}\right)^{-1}
=\left(0.125+0.20455\right)^{-1}
=3.033.
$$

实际信息量比目标高约 1.1%。这会让第一阶段略保守（实际Ⅰ类错误略低于名义），但也会让后续阶段的累积信息偏离预设。处理方式：

- 若偏差很小，按实际信息量继续，并在最终分析时用错误消耗重算边界；
- 若偏差较大，调整其中一组的样本量，使实际信息量尽量接近目标；
- 在设计文件中预先写清楚取整规则，避免「事后挑一个好看的数字」。

### 案例 30.3　一个「看起来合理」的违规规则

某试验的统计师提议：第二阶段如果第一阶段的合并样本和 $W_1$ 高于中位数，就把更多患者分到 A；否则分到 B。他的理由是「$W_1$ 高说明整体应答好，应该趁机多给 A」。

**问题**：这个规则为什么违反 §30.2.3 的条件？会带来什么后果？

**解**：

- $W_1$ 是两组合并的总体水平，在 $\theta=0$ 下不含治疗差异信息，但它会进入 $S_2-S_1$ 的第三项 (30.9)，系数 $c_2$ 的符号取决于 $(n_{A2},n_{B2})$ 的选择。
- 按 $W_1$ 的高低在 $(a,b)$ 与 $(b,a)$ 之间切换，会让 $c_2W_1$ 总是正贡献，$S_2-S_1$ 的分布整体右移。
- 图 30.2 的模拟显示：在 $\theta=0$、第 1 阶段 20 例/组、第 2 阶段 10/60 或 60/10 的设定下，有效规则的Ⅰ类错误约 2.48%，违规规则约 3.85%，均值偏移约 0.24。
- 这不是「多看点数据」的错，而是**用错了数据**：$W_1$ 不是治疗效应的充分统计量，不能用来决定分配。

### 案例 30.4　时间趋势下的分层分配

某三阶段试验，每个阶段入组时的患者基线风险随时间下降。已知阶段效应 $\gamma_1,\gamma_2,\gamma_3$ 未知，不能假设线性。前两阶段等分配，第三阶段按 $\hat\theta^{(2)}$ 调整。

**问题**：应该用 (30.6) 的累积分配，还是 (30.12) 的增量分配？为什么？

**解**：

- 若分析按阶段分层，用 (30.12)：每阶段的样本量按增量信息 $\mathcal I_k-\mathcal I_{k-1}$ 与当前目标比计算。这样每个阶段内部的 A/B 比较是无偏的，$\gamma_k$ 被消掉。
- 若用 (30.6) 的累积分配，它假设可以把不同阶段的样本合并成一个累积比；在存在任意时间趋势时，这个假设不成立，合并估计会被 $\gamma_k$ 污染。
- 代价：分层不能纠正前两阶段的等分配；第三阶段的调整只能影响第三阶段及以后，ITN 降幅小于不分层版本。这是稳健性换效率的典型取舍。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 30.1　目标比与样本量</div>
<p>设 $\sigma_A=\sigma_B=\sigma$，$a=4$，$\delta=1$，$\mathcal I_5=\mathcal I_f=10.5074$，$\sigma^2=4.7585$。求 $\theta=0.5,1,1.5$ 时的目标比 $n_A/n_B$ 与目标 $n_A,n_B$。</p>
<details><summary>展开答案</summary>
<div>
<p>$w(\theta)=4^{\theta/2}$。$\theta=0.5$：$w=\sqrt2=1.414$，$n_A=50(1+\sqrt2)=120.7$，$n_B=50(1+1/\sqrt2)=85.4$。$\theta=1$：$w=2$，$n_A=150$，$n_B=75$。$\theta=1.5$：$w=2\sqrt2=2.828$，$n_A=50(1+2.828)=191.4$，$n_B=50(1+1/2.828)=67.7$。这里用了 $\sigma^2\mathcal I_5=50$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 30.2　从损失函数推导最优比</div>
<p>从 (30.2) 与固定信息约束 $\sigma_A^2/n_A+\sigma_B^2/n_B=1/\mathcal I$ 出发，推导 (30.4)。</p>
<details><summary>展开答案</summary>
<div>
<p>拉格朗日函数 $u n_A+v n_B-\lambda(\sigma_A^2/n_A+\sigma_B^2/n_B-1/\mathcal I)$。对 $n_A$ 求导：$u-\lambda\sigma_A^2/n_A^2=0$，得 $n_A=\sigma_A\sqrt{\lambda/u}$；对 $n_B$ 求导：$v-\lambda\sigma_B^2/n_B^2=0$，得 $n_B=\sigma_B\sqrt{\lambda/v}$。相除得 $n_A/n_B=(\sigma_A/\sigma_B)\sqrt{v/u}=(\sigma_A/\sigma_B)w(\theta)$。代回约束即得 (30.4')。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 30.3　$a$ 的含义</div>
<p>有人说「$a=4$ 就是把 4 倍的患者分到新治疗」。这句话错在哪里？在什么 $\theta$ 下 $a=4$ 确实给出 4:1？</p>
<details><summary>展开答案</summary>
<p>$a$ 是损失函数中的权重参数，$w(\theta)=a^{\theta/(2\delta)}$。$a=4$ 在 $\theta=\delta$ 时给出 $w=2$（2:1），在 $\theta=2\delta$ 时才给出 $w=4$（4:1），在 $\theta=0$ 时给出 1:1。把 $a$ 直接读成「4 倍」混淆了参数与分配比。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 30.4　验证 (30.5)</div>
<p>验证 (30.5) 的 $m_{A1},m_{B1}$ 确实满足 (30.1) 的 $\mathcal I_1$。</p>
<details><summary>展开答案</summary>
<div>
<p>把 $m_{A1}=\sigma_A(\sigma_A+\sigma_B w)\mathcal I_1$、$m_{B1}=\sigma_B(\sigma_A+\sigma_B w)\mathcal I_1/w$ 代入：$\sigma_A^2/m_{A1}=\sigma_A/((\sigma_A+\sigma_B w)\mathcal I_1)$，$\sigma_B^2/m_{B1}=\sigma_B w/((\sigma_A+\sigma_B w)\mathcal I_1)$，相加得 $(\sigma_A+\sigma_B w)/((\sigma_A+\sigma_B w)\mathcal I_1)=1/\mathcal I_1$。所以 $\mathcal I_1$ 成立。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 30.5　负分配</div>
<p>某阶段 (30.6) 给出 $m_{A3}=-3$、$m_{B3}=18$。应该怎么处理？处理后的实际信息量会等于目标吗？</p>
<details><summary>展开答案</summary>
<p>把 A 组本阶段新增置零，B 组补足观测以满足 (30.1)。具体补多少，要解 $\sigma_A^2/n_{A2}+\sigma_B^2/(n_{B2}+m_{B3})=\mathcal I_3^{-1}$；不是简单地把 $-3$ 改成 0、$18$ 保持不变。若补足后仍达不到目标（例如 A 组累计样本已经太多），则应记录实际信息量，并用错误消耗处理，而不是声称精确达到 $\mathcal I_3$。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 30.6　最小组规模</div>
<p>为什么在 RAR 中设置每个治疗组的最小样本量 $m^*$？它和「把时间趋势写进模型」是什么关系？</p>
<details><summary>展开答案</summary>
<p>$m^*$ 有两个作用：保留至少一部分随机化与盲态；降低极端不平衡带来的时间趋势偏倚。但它只是「挡住」症状，不消除趋势。更好的做法是把时间趋势作为协变量或按阶段分层（§30.2.4），在模型层面处理。$m^*$ 适合作为操作上的保险，不应替代统计上的处理。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 30.7　$W_{k-1}$ 的条件独立性</div>
<p>在 $\theta=0$、$\sigma_A=\sigma_B=\sigma$、第 1 阶段等分配的条件下，说明 $W_1$ 与 $S_1$ 独立。</p>
<details><summary>展开答案</summary>
<p>$S_1$ 是两组均值之差（乘以信息量），$W_1$ 是两组观测之和（除以 $\sigma^2$）。等分配时，$\bar X_A$ 与 $\bar X_B$ 独立同方差，差与和是独立正态变量；一般地，$\operatorname{Cov}(\bar X_A-\bar X_B,\ n(\bar X_A+\bar X_B))=n(\sigma^2/n-\sigma^2/n)=0$。所以独立。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 30.8　分解 (30.9) 的第三项</div>
<p>在什么条件下 (30.9) 的第三项恒为零？如果分配比变化，第三项为什么不能忽略？</p>
<details><summary>展开答案</summary>
<p>当 $n_{Ak}/n_{Bk}$ 在各次分析之间保持不变时，$n_{A,k-1}n_{Bk}=n_{B,k-1}n_{Ak}$，系数 $c_k=0$，第三项为零。若分配比变化，$c_k\ne0$，第三项把此前数据的缩放样本和重新加权进增量；它虽然是旧数据，却会影响 $S_k-S_{k-1}$ 的分布，因此分配规则不能依赖 $W_{k-1}$。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 30.9　为什么联合分布不够</div>
<p>用 $S_1$ 的符号决定 $\mathcal I_2$ 的例子，说明 (30.7)–(30.8) 成立但 (3.1) 不成立。</p>
<details><summary>展开答案</summary>
<p>若 $\mathcal I_2$ 在 $S_1>0$ 时取一个值、$S_1<0$ 时取另一个值，则给定 $\mathcal I_2$ 后，$S_1$ 只能取正半轴或负半轴，条件分布是被截断的正态，不是 $N(0,\mathcal I_1)$。但 $S_1$ 与 $S_2-S_1$ 的边际/联合分布仍可满足 (30.7)–(30.8)。成组序贯边界是按 (3.1) 校准的，所以条件分布不成立时错误率会偏。固定 $\mathcal I_2$ 独立于 $S_1$ 即可修复。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 30.10　设计一个违规规则</div>
<p>构造一个两阶段规则，使它在 $\theta=0$ 下的Ⅰ类错误高于名义水平。说明它违反了哪一条条件。</p>
<details><summary>展开答案</summary>
<p>例如：第 1 阶段 20 例/组；若 $W_1>0$，第 2 阶段取 $(n_{A2},n_{B2})=(10,60)$，否则取 $(60,10)$。两种分配的累计信息相同，但 $W_1$ 的系数符号相反，$c_2W_1$ 总是正贡献，$S_2-S_1$ 右移。它违反了「分配不能依赖 $W_1$」这一条。图 30.2 的模拟给出约 3.85% 的Ⅰ类错误（名义 2.5%）。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 30.11　时间趋势的加权估计</div>
<p>证明 (30.10) 的 $\hat\theta^{(k)}$ 是 $\theta$ 的极大似然估计，并写出 $\operatorname{Var}(\hat\theta^{(k)})$。</p>
<details><summary>展开答案</summary>
<p>每个阶段的 $d_i=\bar X_A^{(i)}-\bar X_B^{(i)}$ 独立、均值 $\theta$、方差 $w_i^{-1}$。对数似然是 $\sum_i -\frac12 w_i(d_i-\theta)^2$ 加常数；对 $\theta$ 求导得 $\sum_i w_i(d_i-\theta)=0$，所以 $\hat\theta=\sum w_i d_i/\sum w_i$。方差为 $(\sum w_i)^{-1}$。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 30.12　分层 vs 不分层</div>
<p>为什么原书说「不分层的 RAR 分析会让 $E(N_A),E(N_B)$ 几乎贴着目标」，而分层不会？</p>
<details><summary>展开答案</summary>
<p>不分层时，后续阶段的更精确 $\hat\theta$ 可以用来调整分配，且分析不要求每个阶段内部都可比；分配比可以更快接近目标。分层时，每个阶段内部的 A/B 比较必须独立于其他阶段，早期的等分配无法被后续信息纠正；延迟一组又让调整晚一步。两者叠加，使 ITN 降幅小于目标。代价是分层对任意时间趋势更稳健。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 30.13　方差不等时的最优比</div>
<p>设 $a=1$（$u=v$），$\sigma_A=2$，$\sigma_B=1$。最优比 $n_A/n_B$ 是多少？为什么不是 1？</p>
<details><summary>展开答案</summary>
<p>$w(\theta)=1$，所以 $n_A/n_B=\sigma_A/\sigma_B=2$。方差大的 A 需要更多样本才能提供同样的信息；把更多患者分到 A 可以降低总样本量。即使损失函数对两组一视同仁，最优分配也不等。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 30.14　读原书图 30.2</div>
<p>原书图 30.2 中，为什么 GS 设计在某些 $\theta$ 下的 ITN 低于 RAR，而且较优治疗上的样本量没有增加？</p>
<details><summary>展开答案</summary>
<p>因为 GS 可以直接停止试验：当期中估计显示效应很大或很小时，试验终止，不再继续把患者分到劣效治疗。RAR 只是调整后续分配比例，试验仍要继续到最终分析，因此仍有患者被分到劣效治疗。GS 的「停止」比 RAR 的「倾斜」更果断。原书还指出，在即时应答的图中，GS 在所有 $\theta$ 上都更低。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 30.15　批判性判断</div>
<p>某申办方说：「我们的Ⅲ期试验用 RAR，因为伦理委员会喜欢更多患者接受新药。」请从统计与操作角度给出三条追问。</p>
<details><summary>展开答案</summary>
<p>（1）分配规则是否预先固定、是否只依赖允许的统计量（不能依赖 $W_{k-1}$）？（2）信息量序列是否固定、实际信息量偏离时用什么错误消耗？分层还是不分层，时间趋势如何处理？（3）与「GS + 固定 2:1 或 3:2」相比，RAR 的额外 ITN 收益是多少、ASN 增加多少、实施与盲态成本多少？如果伦理委员会只是希望更多患者接受新药，固定 2:1 可能更简单、更可预测。还应问：主要终点的功效是否因为分配不平衡而受损？</p>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 应答自适应随机化 | response adaptive randomization (RAR) | 根据此前观察到的应答调整后续分配比例 |
| 劣效治疗数 | inferior treatment number (ITN) | 接受较劣治疗的期望患者数；随 $\theta$ 的符号切换 |
| 平均样本数 | average sample number (ASN) | 试验终止时总样本量的期望 |
| 自适应抽样规则 | adaptive sampling rule | 用此前数据决定下一阶段组规模的规则 |
| 分配比 | allocation ratio | $n_A/n_B$ 或 $m_{Ak}/m_{Bk}$ |
| 损失函数 | loss function | $u(\theta)n_A+v(\theta)n_B$，权衡 ITN 与 ASN |
| 目标比 | target ratio | $(\sigma_A/\sigma_B)w(\theta)$ |
| 权重参数 | weight parameter $a$ | 控制 ITN 相对 ASN 的侧重；不是分配比本身 |
| 信息量 | information | $\mathcal I=(\sigma_A^2/n_A+\sigma_B^2/n_B)^{-1}$ |
| 得分统计量 | score statistic | $S_k=Z_k\sqrt{\mathcal I_k}$ |
| 缩放样本和 | scaled sample sum | $W_{k-1}$，两组合并观测的加权和 |
| 典范联合分布 | canonical joint distribution | (3.1)，独立增量、均值与信息量成比例 |
| 条件独立 | conditional independence | 给定组规模后，$W_{k-1}$ 与 $S_1,\ldots,S_{k-1}$ 独立 |
| 时间趋势 | time trend | 患者人群或治疗实施随时间的系统性变化 |
| 分层分析 | stratified analysis | 按阶段分层，允许任意阶段效应 $\gamma_k$ |
| 滋扰参数 | nuisance parameter | $\gamma_k$，不直接关心但影响分布 |
| 约束性无效边界 | binding futility boundary | 越过即停止，且上边界按此校准 |
| 非约束性无效边界 | non-binding futility boundary | 越过可继续，上边界不按此校准 |
| 管线患者 | pipeline patients | 已随机化但应答尚未观察的患者 |
| 幂函数族 | power family | 边界 $b_k=\tilde C_1(k/K)^{\Delta-1/2}$ |
| 膨胀因子 | inflation factor | 成组序贯最大样本量相对固定样本的倍数 |
| 固定分配比 | fixed allocation ratio | 如 2:1、3:2，不依赖结局 |
| 追随胜者 | play-the-winner (PW) | 成功则继续用同一治疗 |
| 随机化追随胜者 | randomized play-the-winner (RPW) | 用有偏硬币随机化实现 PW |
| 双臂老虎机 | two-armed bandit | Robbins (1952) 的序贯决策模型 |
| 多臂多阶段设计 | multi-arm multi-stage (MAMS) | 多治疗、多阶段、可剔除治疗 |
| 平台试验 | platform trial | 多治疗可进出同一主方案 |
| 伞式试验 | umbrella trial | 同一疾病下按生物标志物分多个子研究 |
| 族错误率 | family-wise error rate (FWER) | 至少一个真原假设被错误拒绝的概率 |
| 条件不变性 | conditional invariance | 组合检验中，阶段 1 数据在阶段 2 的分布不变 |

---

## 易错点

1. **把 ITN 当成总样本量。** ITN 只数劣效治疗那一组；$\theta$ 变号时，数的组也变。
2. **以为 RAR 一定降低 ASN。** 降低 ITN 通常抬高 ASN；只有在方差不等等特殊情形下，两者才可能同时下降。
3. **把 $a$ 读成分配比。** $a=4$ 在 $\theta=\delta$ 时是 2:1，不是 4:1。
4. **忘记 $\sigma_A/\sigma_B$。** 最优比是 $(\sigma_A/\sigma_B)w(\theta)$，方差不等时即使 $a=1$ 也不等分配。
5. **用估计值代入 (30.4) 却不检查信息量。** 分配规则必须同时满足 (30.1)；只追求目标比会破坏信息量序列。
6. **让分配依赖 $W_{k-1}$。** 这是最隐蔽的错误；它会让 $S_k-S_{k-1}$ 的分布偏移，Ⅰ类错误膨胀。
7. **以为 (30.7)–(30.8) 就够了。** 联合分布不蕴含给定信息量后的条件典范分布；必须固定信息量序列或保证 $\mathcal I_k$ 独立于过去。
8. **忽略取整。** 取整会改变实际信息量；设计文件要写清楚取整规则与偏差处理。
9. **把负分配取绝对值。** 负分配意味着该组本阶段不应再加；应置零并在另一组补足。
10. **用累积分配 (30.6) 处理时间趋势。** 分层设计要用增量分配 (30.12)。
11. **忽略时间趋势。** 极端不平衡 + 时间趋势会把趋势混进治疗效应；ECMO 是经典教训。
12. **把分层当成万能。** 分层稳健但损失效率，ITN 降幅通常小于不分层。
13. **忘记 pipeline 患者。** 他们计入观察样本量，但不进入最终分析；比较设计时要统一口径。
14. **用固定样本的 100 例/组直接比较最大样本量。** GS 有膨胀因子 1.091；RAR 的目标样本量也随 $\theta$ 变化。
15. **把 RAR 与 GS 比较时不匹配信息量。** 两者必须在相同 $\alpha$、功效、信息量下比较，否则 ITN/ASN 的差异没有意义。
16. **以为 RAR 一定更伦理。** 如果 RAR 让试验更慢、更难解读，试验之外的患者可能受损；Korn–Freidlin 的批评是必读。
17. **忽略 FWER。** 在 MAMS 或平台试验中把 RAR 与多重检验叠加，可能抬高 FWER；需要闭合检验与组合检验的仔细校准。
18. **把 MAMS 的对照分配与 RAR 混为一谈。** Dunnett 的 $\sqrt K$ 分配是为了最小化总样本量，不是为了减少劣效治疗数；动机不同。
19. **在 $\theta=0$ 处解释 ITN。** 此时没有劣效治疗，ITN 应定义为 0；不要把它读成「一半患者」。
20. **把模拟曲线当成原书数据。** 本讲的表 30.1 是教学模拟；原书图 30.1–30.3 是另一套模拟，数值不完全相同。
21. **忽略方差未知时的近似性。** $t$ 版本是近似；精确分布要处理方差估计与得分统计量的相关。
22. **把「信息量固定」理解成「样本量固定」。** 信息量固定允许样本量随分配比变化；两者不是一回事。

---

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---|---|---|---|
| 142 | 原书 §30.3（印刷页 557–559） | 研究有「四次期中 + 一次最终」共五次分析，但又设「应答延迟一组」，导致第一次期中分析没有任何应答。原书没有说明第一次空分析如何进入 GS 边界、信息量 $\mathcal I_1$ 对应哪些数据，以及 pipeline 患者在各次分析中的确切口径 | 第 30 讲按「第 1 次分析只用于分配决策、不作检验；后续分析用前一组数据」讲解，并在表 30.1 的模拟中明确这一约定；不声称复现原书图 30.1–30.3 的逐点数值 |
| 143 | 原书 §30.3（印刷页 557–559） | 原书图 30.1–30.3 的模拟次数、随机种子、取整规则、负分配/最小组规模的处理均未说明；RAR 曲线与目标曲线的差距只能定性解释 | 第 30 讲把原书图 30.1–30.3 作为原书图引用，另用 `code/chapter-30.R` 做教学模拟（表 30.1），并明确标注「非原书数据」；不复刻原图 |
| 144 | 原书 §30.2.4（印刷页 556） | $w_k$ 在 (30.11) 中是阶段差异的方差的倒数（逆方差权重），随后又说「$m_{Ak}$ 与 $m_{Bk}$ 必须满足 (30.11) 且 $w_k=\mathcal I_k-\mathcal I_{k-1}$」，同一个符号被用作两种含义 | 第 30 讲把 (30.11) 的权重称为「逆方差权重」，把 $\mathcal I_k-\mathcal I_{k-1}$ 称为「增量信息」，并在 (30.12) 前后明确区分 |
| 145 | 原书 §30.3（印刷页 557） | 目标比写成 $4(\theta/2\delta)=4\theta/2$，排版上像乘法；按 (30.4) 应为 $4^{\theta/(2\delta)}=4^{\theta/2}$ | 第 30 讲按指数形式讲解，并在正文标注这是排版/译本公式缺失导致的读法问题 |
| 146 | 译本 `chapter41.html`（印刷页 551–562） | 页首把 PDF 物理页 576–587 标成「原书第 576–587 页」；§30.2 的 (30.1)–(30.12)、§30.3 的目标分配与图 30.1–30.3 的公式/表格大量缺失或只剩零散符号 | 第 30 讲页码一律用印刷页；公式、表格与图注按 PDF 印刷页 551–562 重建 |

正文中的公式编号、表格不一致与排版问题从第 1 讲开始逐条记录，不替原书修正。

---

## 复现记录

- **脚本**：`code/chapter-30.R`。
- **环境**：R 4.6.0，2026-11-05；依赖 base R 与 `jsonlite`（已装）。实际运行，耗时约 **1.3 秒**。
- **设定**：$\alpha=0.025$（单侧），$\delta=1$，$\mathcal I_f=(z_{0.975}+z_{0.9})^2=10.5074$，$\sigma^2=100/(2\mathcal I_f)=4.7585$；五阶段，$\mathcal I_k=k\mathcal I_f/5$；$a=4$；延迟一组时第 1、2 组等分配，第 3 组起用 $\hat\theta$。
- **输出**：
  - 目标分配：$\theta=-0.5,0,0.5,1,1.5,2$ 时为 $(85.4,120.7),(100,100),(120.7,85.4),(150,75),(191.4,67.7),(250,62.5)$。
  - 延迟 RAR：$E(N_A),E(N_B)$ 为 $(92.8,115.5),(102.2,102.2),(115.5,92.8),(134.4,86.1),(161.2,81.4),(198.7,78.1)$；ASN 为 $208,204,208,221,243,277$。
  - 即时应答：$(90.7,121.4),(103.3,103.5),(121.4,90.7),(146.7,81.7),(182.7,75.4),(233.4,70.9)$；ASN 为 $212,207,212,228,258,304$。
  - W 依赖反例（100 万次）：有效规则Ⅰ类 $0.02484$，违规规则 $0.03846$；$Z_2$ 均值 $0.00127$ vs $0.24565$。
  - $a$ 的权衡（$\theta=0.5,1.0$）：$a=1$ 时 $100/100$；$a=2$ 时 $106/95.7$、$113/91.6$；$a=4$ 时 $115.5/92.8$、$134.4/86.1$；$a=8$ 时 $129/90.9$、$169/82.5$。
- **导出**：`data/ch30-target.csv`、`ch30-rar.csv`、`ch30-trade.csv`、`ch30-wdependent.csv`、`assets/ch30-data.js`。
- **未复现**：原书图 30.1–30.3 的逐点数值（模拟细节未说明）；原书的 GS、GS+RAR、固定 3:2 曲线；BATTLE-2/I-SPY 2 的实际数据；MAMS 与 RAR 结合的操作特性；Korn–Freidlin 的完整模拟。上述均只做定性转述或引用。
- **模拟与解析的交叉检查**：目标分配公式在 $\theta=0$ 给出 100/100，与固定样本 100 例/组一致；在 $\theta=1$ 给出 150/75，与 $w=2$、$\sigma^2\mathcal I=50$ 的解析值一致；W 依赖反例的有效规则Ⅰ类错误 $0.02484$ 与名义 $0.025$ 在蒙特卡洛误差内。

---

## 复习清单

- [ ] 我能用自己的话定义 ITN 与 ASN，并说明它们为什么冲突。
- [ ] 我能写出损失函数 (30.2) 与权重 (30.3)，并解释 $a$ 的作用。
- [ ] 我能从固定信息约束推导最优比 (30.4)。
- [ ] 我能解释 $a=4$ 在 $\theta=\delta/2,\delta,2\delta$ 时分别给出什么比值。
- [ ] 我能用 (30.5) 计算第一阶段的组规模，并处理取整。
- [ ] 我能用 (30.6) 计算后续阶段的组规模，并处理负分配。
- [ ] 我能说明最小组规模 $m^*$ 的两个作用，以及它的局限。
- [ ] 我能写出 $S_k$ 与 $W_{k-1}$，并说明允许/不允许的依赖。
- [ ] 我能写出 (30.7)–(30.8)，并解释独立增量的含义。
- [ ] 我能分解 (30.9) 的三项，指出第三项何时为零。
- [ ] 我能构造一个依赖 $W_{k-1}$ 的违规规则，并解释Ⅰ类错误为什么膨胀。
- [ ] 我能说明 (30.7)–(30.8) 为什么不蕴含 (3.1)。
- [ ] 我能解释「固定信息量序列」如何修复条件分布。
- [ ] 我能写出时间趋势模型 (30.10)–(30.11)，并说明 $\gamma_k$ 如何被消掉。
- [ ] 我能区分 (30.6) 的累积分配与 (30.12) 的增量分配。
- [ ] 我能说明分层 RAR 为什么 ITN 降幅更小。
- [ ] 我能说明方差未知时 $t$ 版本的做法与近似性。
- [ ] 我能解释 $\sigma_A\ne\sigma_B$ 时最优比为什么不为 1。
- [ ] 我能复述 §30.3 的设计设定：五次分析、$a=4$、延迟一组、前两组等分配。
- [ ] 我能读懂原书图 30.1：目标曲线与 RAR 曲线的差距来自哪里。
- [ ] 我能读懂原书图 30.2：GS 为什么在某些 $\theta$ 下 ITN 更低。
- [ ] 我能读懂原书图 30.3：GS+RAR 与固定 3:2 的取舍。
- [ ] 我能复述 Korn–Freidlin 的建议，并区分「统计效率」与「入组吸引力」两种理由。
- [ ] 我能说出 RAR 在 MAMS/平台试验中的额外 FWER 风险。
- [ ] 我能对「Ⅲ期试验是否应该用 RAR」给出有条件的判断。

> **下一讲**：[第 31 章　成组序贯检验与自适应检验的数值计算](31-numerical-computations.html) —— 前面各讲的边界、积分与模拟，最后都要落到可复现的算法：Armitage 迭代积分、子密度递推、错误消耗的反演、以及自适应设计的数值实现。
