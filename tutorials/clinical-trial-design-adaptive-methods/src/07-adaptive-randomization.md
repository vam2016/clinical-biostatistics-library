# 第 7 章　自适应随机化

> 本讲对应原书第 7 章，印刷页 223–252（PDF 物理页 235–264，偏移 +12）。
> 译本文件为 `chapter14.html`。译本里的 `p.N` 是 **PDF 物理页**，不是印刷页；
> 本讲引用时已按「印刷页 = 物理页 − 12」换算，例如译本 `p.241` 对应印刷页 229。

## 学习目标

读完这一讲，你应该能够：

1. 区分**个体伦理**与**群体伦理**，说明自适应随机化（AR）试图解决什么冲突、付出什么代价。
2. 写出简单随机、置换区组、分层随机、协变量自适应四类随机化的分配规则与平衡性质。
3. 计算简单随机化在 $n=100$ 时的失衡概率，解释为什么「随机」不等于「平衡」。
4. 列举 2 臂区组长度 4 的全部 6 个置换序列，并说明为什么固定区组长度会带来选择偏倚。
5. 计算分层数随因素个数增长的速度，估计稀疏层与空层的概率。
6. 用最小化法的 $g_i$ 与 $G$ 计算下一位患者的分配概率，并解释为什么推断需要协变量调整。
7. 写出有偏硬币设计（BCD）、选赢家（PW）、弃输家（DL）的规则与目标分配比例。
8. 推导二分类、连续型、生存终点下的 Neyman 分配比与伦理最优分配比，并识别「最优但不符合伦理」的情形。
9. 解释贝叶斯 AR 的固定参考与移动参考，说明为什么移动参考对治疗标签更稳健。
10. 评价 AR 与固定随机化（FR）的取舍，并用非应答者减少百分比量化 AR 的收益上限。

## 先修检查

| 先修概念 | 在哪里讲过 | 本讲怎么用 |
|---|---|---|
| 随机化、盲法、选择偏倚 | 第 02 讲 | 理解为什么分配必须不可预测 |
| 二项分布、Beta 分布、后验均值/方差 | 第 03、05 讲 | 贝叶斯 AR 的后验概率 |
| 假设检验、Ⅰ/Ⅱ 类错误、检验效能 | 第 03、06 讲 | AR 与 FR 的效能比较 |
| 样本量、效应量、方差 | 第 06 讲 | 最优分配比与非应答者减少 |
| 指数分布、风险率、删失 | 第 03、06 讲 | 生存终点的最优分配 |

如果二项分布或 Beta 后验不熟，先补这 4 行：

- $Y\sim\mathrm{Bin}(n,p)$ 的均值是 $np$，方差是 $np(1-p)$；样本比例 $\hat p$ 的方差是 $p(1-p)/n$。
- Beta$(a,b)$ 的均值是 $a/(a+b)$，方差是 $ab/\{(a+b)^2(a+b+1)\}$。
- 二项似然 + Beta$(a,b)$ 先验 → Beta$(a+y,b+n-y)$ 后验。
- $\Pr(p_1>p_2\mid D)$ 是后验概率，不是 $p$ 值；它依赖先验与样本量。

---

## 7.1 两种伦理与四类随机化

### 7.1.1 个体伦理 vs 群体伦理

原书开篇把随机化临床试验的目标写成两条：

- **有效地治疗患者**（treat patients effectively）；
- **高效地鉴别治疗效果**（differentiate treatment effects efficiently）。

这两条并不总是一致。**作者观点**：如果目标只是「让当前试验里的每位患者得到最好的治疗」，那么一旦数据提示某组更好，就应该把后续患者尽量分到该组——这正是自适应随机化（adaptive randomization, AR）的直觉。但试验还有「群体伦理」：尽快得出可靠结论，让试验之外的患者更早受益。为此，各组人数应接近均衡，因为均衡分配通常给出最高的检验效能。

这就是 AR 的核心张力：

| 取向 | 目标 | 分配 | 代价 |
|---|---|---|---|
| 群体伦理 | 尽快、可靠地鉴别疗效 | 接近 1:1 | 当前试验中一部分患者接受了较差治疗 |
| 个体伦理 | 让当前患者更多接受较好治疗 | 向较好组倾斜 | 效能下降、组间协变量可能失衡、推断复杂 |

**均势（equipoise）** 是均衡随机化的伦理基础：当医生对哪种治疗更好存在真正的不确定性时，1:1 分配是可接受的。若已有强证据表明某组更好，仍坚持 1:1 反而可能不符合个体伦理；但若证据还很弱，过早倾斜分配则可能把随机试验变成「跟着噪声走」。

### 7.1.2 四类随机化

原书把随机化分成四类（印刷页 223–224）：

| 类型 | 分配概率 | 平衡性质 | 主要风险 |
|---|---|---|---|
| 简单随机化 | 固定，$1/K$ | 期望平衡，实际可能失衡 | 小样本或坏运气导致组间不均衡 |
| 置换区组 | 固定，但按区组置换 | 每个区组结束时各组人数相等 | 区组长度泄露 → 选择偏倚 |
| 分层随机化 | 层内固定 | 至少在分层因素上平衡 | 层数爆炸、稀疏层 |
| 自适应随机化 | 随试验进展变化 | 协变量自适应或结局自适应 | 效能损失、推断非标准、结局延迟 |

前三类的分配概率是**固定**的；第四类允许概率变化。协变量自适应随机化（如最小化）想让各组**基线更相似**；结局自适应随机化想让更多患者**接受更好的治疗**。本章的重点是后者，原书简称为 AR。

### 7.1.3 AR 的历史与核心问题

原书给出的历史线索（印刷页 224）：

- Thompson (1933)、Robbins (1952)：早期自适应分配思想。
- Zelen (1969)：**选赢家**（play-the-winner）规则——前一位成功就继续同一治疗，失败就换另一种。
- Wei and Durham (1978)：把确定性的选赢家推广为**随机化**版本（瓮模型）。
- Efron (1971)：**有偏硬币设计**（BCD），按当前失衡程度把分配拉回平衡。
- Eisele (1994)：**双重自适应** BCD，目标是某个预设分配比例。
- Berry and Eick (1995)：系统比较多种 AR，包括双臂老虎机与稳健贝叶斯方法。
- Thall and Wathen (2007)：把 AR 看作均衡随机化与医生偏好之间的折中。

**领域共识**：AR 不是「更伦理所以更好」的免费午餐。它至少有三个现实问题：

1. **效能损失**：分配越不均衡，用于比较的信息越少；AR 通常需要比 1:1 更大的样本量才能达到同样效能。
2. **结局延迟**：AR 需要及时知道前一位患者的结局；若主要终点要等几个月，实时分配就不可行。
3. **推断非标准**：分配概率依赖历史数据，传统的固定样本检验不再直接适用；需要专门的方法（随机化检验、加权似然、贝叶斯后验等）。

---

## 7.2 简单随机化

### 7.2.1 固定概率

简单随机化（simple randomization）在试验全程用固定概率分配，完全不看历史。$K$ 个臂时，每位患者以 $1/K$ 进入任一臂；双臂时就是抛一枚均匀硬币。若想多了解新药，可以用 2:1：

\[
\Pr(\text{新药})=\frac{2}{3},\qquad \Pr(\text{标准})=\frac{1}{3}.
\]

分配单元可以是个体，也可以是簇（家庭、诊所、社区）。个体随机化逐例分配；簇随机化把整簇一起分到同一干预组。簇随机化会引入**簇内相关**，样本量要乘设计效应（第 06 讲 6.5 节）。

### 7.2.2 失衡的代价

「随机」只保证**期望**平衡，不保证每一次实现都平衡。设 $n=100$、1:1，$N_A\sim\mathrm{Bin}(100,0.5)$，则

\[
\Pr(|N_A-N_B|\ge 10)=2\Pr(N_A\le 45)=0.0569,
\]

\[
\Pr(|N_A-N_B|\ge 20)=2\Pr(N_A\le 40)=0.0001.
\]

也就是说，约 **5.7%** 的试验会出现至少 10 例的组间差；20 例以上的差很罕见，但不是不可能。若主要终点是二分类，10 例的失衡会直接改变有效样本量与效能。

更麻烦的是**预后因素**的失衡。即使总人数接近，某个关键因素（如肿瘤分期、疾病严重度）仍可能分布不均；简单随机化不保证任何协变量平衡。这正是区组、分层与最小化要解决的问题。

---

## 7.3 置换区组随机化

### 7.3.1 区组与置换

置换区组随机化（permuted block randomization）把患者分成若干区组，在每个区组内**置换**各治疗的顺序，使区组结束时各组人数相等。

**三臂、区组长度 3**：每个区组恰好各一例 A、B、C，全部 6 个序列为

\[
\{\text{ABC},\text{ACB},\text{BAC},\text{BCA},\text{CAB},\text{CBA}\}.
\]

随机选一个序列，例如 BAC：区组第 1 位用 B，第 2 位用 A，第 3 位用 C。

**双臂、区组长度 4**：每个区组 2 例 A、2 例 B，全部 6 个序列为

\[
\{\text{AABB},\text{ABAB},\text{ABBA},\text{BBAA},\text{BABA},\text{BAAB}\}.
\]

区组结束时两组人数一定相等；区组内部的最大差是区组长度的一半（2 臂、区组 4 时最多差 2）。这比简单随机化的波动小得多，但仍然保留随机性。

### 7.3.2 选择偏倚与可变区组

区组的代价是**可预测性**。如果研究者知道区组长度，并且记录了前面的分配，那么区组最后一位的治疗是可以推出来的。例如 2 臂、区组 4，前三位是 A、A、B，则最后一位必是 B——概率 100%。一旦研究者能预测下一位的分配，就可能有意把病情轻的患者留到「好药」的位置，造成选择偏倚。

原书给出的补救办法：**让区组长度也不可预测**。

- 三臂试验：区组长度从 $\{3,6,9\}$ 中随机选；
- 双臂试验：区组长度从 $\{2,4,6,8\}$ 中随机选。

这样即使知道「当前区组快结束了」，也无法确定长度与最后一位的分配。**教学补充**：实际实施时，区组长度与随机化表应由不参与入组分配的统计人员生成，并在盲态下保存；仅「长度可变」不足以防内部人推算。

---

## 7.4 分层随机化

### 7.4.1 层内随机

分层随机化（stratified randomization）先按重要预后因素把患者分入互不相交的层，再在每层内做随机化（通常是置换区组）。例如按年龄（$\le 50$ / $>50$）与性别（男/女）分层，得到 4 层；每层内部分别 1:1 随机。

这样至少能保证**分层因素**在各组间平衡；层内还可以用区组保证人数相等。原书图 7.2 展示的就是这种结构。

### 7.4.2 层数爆炸

层数随因素个数**乘积式**增长。$k$ 个二分类因素有 $2^k$ 层：

| 二分类因素数 | 层数 | $n=100$ 时平均每层 | 空层概率（均匀入组） |
|---|---|---|---|
| 2 | 4 | 25 | $\approx 0$ |
| 3 | 8 | 12.5 | $\approx 0$ |
| 4 | 16 | 6.25 | $(15/16)^{100}\approx 0.0016$ |
| 5 | 32 | 3.125 | $(31/32)^{100}\approx 0.042$ |

空层概率用 $(1-1/S)^n$ 估算。5 个二分类因素、100 例时，约 **4.2%** 的层是空的；更多层时，很多层只有 1–2 人，层内区组反而制造不平衡（Therneau, 1993）。大型多中心试验常把「中心」作为一个分层因素，这会进一步限制可用的预后因素数目。

**实践建议**：分层因素控制在少数几个最关键的因素；若预后因素很多，改用最小化（下一节）或协变量自适应方法。

---

## 7.5 基于最小化法的协变量自适应分配

### 7.5.1 不平衡度 $G$

最小化（minimization；也称动态分配、协变量自适应/校正随机化）由 Taves (1974) 与 Pocock–Simon (1975) 提出。它不按层随机，而是对每位新患者计算「分到各组后，当前的不平衡度是多少」，再把更高的概率给不平衡度更小的组。

对因素 $i$、2 臂试验，定义

\[
g_i=|n_{i1}-n_{i2}|,\qquad i=1,\dots,I. \tag{7.1}
\]

多臂（$K>2$）时，

\[
g_i=\max_{j,k=1,\dots,K}|n_{ij}-n_{ik}|,
\]

即该因素在任意两臂之间的最大差。总不平衡度是加权和：

\[
G=\sum_{i=1}^{I} w_i g_i,
\]

其中 $w_i$ 是预先设定的因素重要性权重。若分到任一组后 $G$ 都相同，则纯随机；否则下一位患者更可能分到使 $G$ 最小的组。预设分配概率 $p_{(1)}>p_{(2)}>\cdots>p_{(K)}$，$p_{(1)}$ 给「最能降低 $G$」的组。

**关键细节**：$G$ 只用**新患者所在的因素水平**计算，不是对表内所有水平求和。这一点在表 7.1 的例子中最容易看错。

### 7.5.2 表 7.1 的 40 人例子

原书表 7.1（印刷页 229）给出前 40 位患者在性别、种族、肿瘤分期三个因素上的分布：

| 因素 | 水平 | 治疗 A | 治疗 B | 不平衡 $g_i$ |
|---|---|---:|---:|---:|
| 性别 | 男 | 10 | 8 | 2 |
| 性别 | 女 | 9 | 13 | 4 |
| 种族 | 白人 | 11 | 12 | 1 |
| 种族 | 西班牙裔 | 8 | 9 | 1 |
| 分期 | Ⅰ | 7 | 6 | 1 |
| 分期 | Ⅱ | 9 | 12 | 3 |
| 分期 | Ⅲ | 3 | 3 | 0 |

下一位是**西班牙裔男性、Ⅱ 期**患者。分别假设分到 A 或 B：

| 情形 | 性别（男） | 种族（西班牙裔） | 分期（Ⅱ） | $G$ |
|---|---:|---:|---:|---:|
| 分到 A | $\lvert 11-8\rvert=3$ | $\lvert 9-9\rvert=0$ | $\lvert 10-12\rvert=2$ | **5** |
| 分到 B | $\lvert 10-9\rvert=1$ | $\lvert 8-10\rvert=2$ | $\lvert 9-13\rvert=4$ | **7** |

所以分到 A 的 $G$ 更小。取 $p_{(1)}=0.75$，则

\[
\Pr(\text{分到 A})=0.75,\qquad \Pr(\text{分到 B})=0.25.
\]

注意：若把表内所有 7 个水平的 $g_i$ 相加，原始 $G=12$；分到 A 后男性变为 $11:8$，总 $G=13$；分到 B 后男性变为 $10:9$，总 $G=11$。整表口径得到的是 13/11，而不是书中的 5/7。书中的值只算了新患者所在的三个水平。这不是笔误，而是最小化法的定义：**只看与当前患者相关的边际**。

### 7.5.3 推断问题

**作者观点**：协变量自适应随机化之后，不做任何协变量调整的通常两样本 $t$ 检验是**保守**的（实际 Ⅰ 类错误率低于名义水平）。Shao, Yu, and Zhong (2010) 在结局与协变量模型正确时给出有效检验，并发展了基于 bootstrap 的两样本 $t$ 检验。

**教学补充**：保守不等于「安全」。若分析模型漏掉与分配相关的协变量，检验可能失去效能；更稳妥的做法是预先指定协变量调整的分析（如以分层因素为协变量的回归），并用随机化检验或 bootstrap 核对。不要因为「随机化已经平衡了」就跳过模型检查。

### 交互演示：四种随机化方法的累积失衡

下图把简单随机、置换区组、分层区组与最小化放在同一把尺子上：纵轴是 A 组减 B 组的累计人数差，越接近 0 越平衡。点「换一个种子」可以看同一种方法的另一次实现。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 7.1　四种随机化方法的累积失衡</p>
    <p class="viz-sub">100 例、2 臂；纵轴为 $N_A-N_B$。数据为教学模拟，不是原书数据。区组长度在 $\{2,4,6,8\}$ 中随机；分层按两个二分类因素、层内区组 2；最小化用 $p_{(1)}=0.75$。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="s7-method">随机化方法</label>
        <select id="s7-method">
          <option value="simple">简单随机</option>
          <option value="block" selected>置换区组（2/4/6/8）</option>
          <option value="strat">分层区组（2 因素）</option>
          <option value="min">最小化（p=0.75）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="s7-seed">种子 <output id="s7-seed-out">1</output></label>
        <input type="range" id="s7-seed" min="1" max="40" step="1" value="1">
      </div>
    </div>
    <div id="fig71"></div>
    <div class="viz-readout" id="readout71"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>累计差 $N_A-N_B$</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>完全平衡</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig71");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var methodEl = document.getElementById("s7-method");
    var seedEl = document.getElementById("s7-seed");
    var seedOut = document.getElementById("s7-seed-out");

    function stratAlloc(n, rng) {
      var arms = [], queues = {};
      for (var i = 0; i < n; i++) {
        var age = rng() < 0.5 ? 0 : 1;
        var sex = rng() < 0.5 ? 0 : 1;
        var key = age + "-" + sex;
        if (!queues[key] || queues[key].length === 0) {
          queues[key] = C.shuffle([0, 1], rng);
        }
        arms.push(queues[key].shift());
      }
      return arms;
    }

    function draw() {
      var seed = +seedEl.value;
      seedOut.textContent = seed;
      var rng = C.mulberry32(seed * 7919 + 17);
      var arms;
      if (methodEl.value === "simple") arms = C.simpleAlloc(100, 2, rng);
      else if (methodEl.value === "block") arms = C.blockAlloc(100, [2, 4, 6, 8], 2, rng);
      else if (methodEl.value === "strat") arms = stratAlloc(100, rng);
      else arms = C.minimizationAlloc(100, 2, 2, 0.75, rng).arms;

      var diff = 0, pts = [], mx = 0, zeros = 0;
      for (var i = 0; i < arms.length; i++) {
        diff += arms[i] === 0 ? 1 : -1;
        pts.push([i + 1, diff]);
        mx = Math.max(mx, Math.abs(diff));
        if (diff === 0) zeros++;
      }
      var na = arms.filter(function (a) { return a === 0; }).length;
      var nb = arms.length - na;

      host.innerHTML = "";
      var ymax = Math.max(8, mx + 2);
      var chart = new C.Chart(host, {
        height: 300,
        xLabel: "患者序号",
        yLabel: "N_A − N_B",
        xDomain: [1, 100],
        yDomain: [-ymax, ymax],
        xTicks: 5,
        yTicks: 5
      });
      chart.setScales([1, 100], [-ymax, ymax]).axes();
      chart.hline(0, { color: "var(--line-strong)", dash: "4 4" });
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      chart.dots(pts.filter(function (p, i) { return i % 10 === 9; }),
        { color: "var(--series-1)", r: 3 });

      var note = {
        simple: "简单随机：不可预测，但末端仍有约 5.7% 的机会出现 ≥10 例的差。",
        block: "区组：每个区组末位可预测；总人数接近平衡，但区组内部仍会摆动。",
        strat: "分层区组：层内平衡；层数少时效果接近区组，层数多时会出现稀疏层。",
        min: "最小化：按当前协变量不平衡度分配，通常最贴近 0，但分配概率依赖已有数据。"
      }[methodEl.value];
      document.getElementById("readout71").textContent =
        "A = " + na + "，B = " + nb + "；最大 |N_A−N_B| = " + mx +
        "；恰好平衡的患者序号数 = " + zeros + "。" + note;
    }

    methodEl.addEventListener("change", draw);
    seedEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：

- 简单随机化的曲线像随机游走，能回到 0，但也会漂到 ±5 甚至更远。
- 区组曲线在每个区组结束时回到 0 或接近 0，然后再次摆开；这是「用可预测性换平衡」。
- 分层区组的曲线在层内更稳，但若层数多、每层人少，效果会退化。
- 最小化的曲线通常最贴近 0，因为它每一步都在看当前协变量分布；代价是分配概率不再固定，推断更复杂。

---

## 7.6 有偏硬币设计

### 7.6.1 规则

有偏硬币设计（biased coin design, BCD）是最早的、只依赖**当前人数**的序贯平衡规则（Blackwell and Hodges, 1957; Efron, 1971）。设 $n_1,n_2$ 为已分配到两组的患者数，$p>1/2$ 为偏置参数。下一位患者分到 1 组的概率为

\[
\Pr(\text{分到 1 组})=
\begin{cases}
p, & n_1<n_2,\\
1/2, & n_1=n_2,\\
1-p, & n_1>n_2.
\end{cases}
\]

读法：哪一组人少，就把「拉回平衡」的概率 $p$ 给它；人数相等时抛公平硬币。$p=1/2$ 退化为简单随机；$p=1$ 退化为「少数派必进」的确定性规则。通常取 $p=2/3$ 或 $3/4$。

BCD 与区组的区别：

| 性质 | 置换区组 | BCD |
|---|---|---|
| 平衡保证 | 每个区组末人数相等 | 无硬保证，概率性拉回 |
| 可预测性 | 区组末位可预测 | 每一步都有随机性 |
| 失衡范围 | 区组内最多差半个区组 | 随机游走，尾部更薄 |
| 推断 | 分配独立于结局 | 分配依赖历史人数 |

BCD 的失衡过程是一个**向 0 回复的随机游走**：远离 0 时，回归概率大于 $1/2$；在 0 附近时，仍可能暂时走远。$p$ 越大，回复力越强，但分配也越可预测。模拟 $n=100$、$p=2/3$、1000 次重复：结束时 $|n_1-n_2|$ 的均值为 **1.3**，试验过程中最大失衡的均值为 **4.98**。作为对照，同样 $n=100$ 的简单随机化，最大失衡均值约 **12.0**，且约 **64.3%** 的试验出现过至少 10 例的失衡；可变区组（2/4/6/8）的最大失衡均值约 **2.98**，从未达到 10。BCD 介于两者之间：比简单随机稳，但不像区组那样有硬保证。

### 7.6.2 相对差与可调节 BCD

人数差 $\Delta=n_1-n_2$ 有一个缺点：$100$ 对 $95$ 与 $10$ 对 $5$ 的绝对差都是 5，但前者只差 5%，后者差了一倍。于是可以用相对差 $\Delta/n$（$n=n_1+n_2$）来定义分配概率：

\[
p\equiv g\!\left(\frac{\Delta}{n}\right)=\frac{1}{2}\left(1-\frac{\Delta}{n}\right).
\]

当 $n_1=100,n_2=95$ 时，$\Delta/n=0.024$，$p=0.488$，几乎不干预；当 $n_1=10,n_2=5$ 时，$\Delta/n=0.333$，$p=0.333$，强烈拉回。

但相对差也有歧义。$n_1=3,n_2=2$ 与 $n_1=12,n_2=8$ 的 $\Delta/n$ 都是 $1/5$，按上式给出同样的 $p=0.4$；然而 3:2 在 5 例时已经是最平衡的整数分配之一，12:8 在 20 例时却明显可以更平衡（例如 10:10）。只看比例，会把「小样本的不可避免」与「大样本的真的失衡」混为一谈。

Antognini and Giovagnoli (2004) 提出**可调节 BCD**（adjustable BCD），让拉回力度随绝对差增长：

\[
g_\gamma(\Delta)=
\begin{cases}
\dfrac{|\Delta|^\gamma}{|\Delta|^\gamma+1}, & \Delta\le -1,\\[6pt]
\dfrac{1}{2}, & \Delta=0,\\[6pt]
\dfrac{1}{|\Delta|^\gamma+1}, & \Delta\ge 1,
\end{cases}
\]

其中 $\gamma\ge0$ 调节力度。$\Delta\le-1$ 表示 1 组落后，概率大于 $1/2$；$\Delta\ge1$ 表示 1 组领先，概率小于 $1/2$；$|\Delta|=1$ 时无论 $\gamma$ 多少都是 $1/2$（最小非零失衡不强行干预）。$\gamma=0$ 退化为公平硬币；$\gamma$ 越大，$|\Delta|\ge2$ 时越接近确定性拉回。

---

## 7.7 选赢家（play-the-winner）规则

### 7.7.1 确定性方案

选赢家规则（play-the-winner, PW；Zelen, 1969）把「赢」定义为**前一位患者有应答**，而不是「哪一组累计人数多」。规则只有三句：

1. 第一位患者以 $1/2$ 随机分到 A 或 B。
2. 若前一位患者**成功**，下一位用**同一种**治疗。
3. 若前一位患者**失败**，下一位**换用另一种**治疗。

一旦前一位的结局已知，下一位的分配就完全确定；没有随机性。它「停留在赢家」，直到出现失败才切换。

表 7.2 给出一个 10 例的序列：

| 患者 | 治疗 | 应答 |
|---:|:---:|:---:|
| 1 | A | S |
| 2 | A | S |
| 3 | A | F |
| 4 | B | S |
| 5 | B | S |
| 6 | B | S |
| 7 | B | F |
| 8 | A | S |
| 9 | A | F |
| 10 | B | F |

第 1 例随机到 A 且成功；第 2 例继续 A，成功；第 3 例继续 A，失败，触发切换；第 4 例改 B，成功；第 5、6 例继续 B；第 7 例 B 失败，切回 A；第 8 例 A 成功；第 9 例 A 失败，切 B；第 10 例 B 失败。

**目标比例**。把同一治疗的连续患者看成一段「运行」（run）。A 的运行长度（含最后那位失败者）服从参数 $1-p_A$ 的几何分布，均值为 $1/(1-p_A)$；B 的运行长度均值为 $1/(1-p_B)$。过程在 A 段与 B 段之间交替，因此长期来看

\[
\frac{n_A}{n_B}\to
\frac{1/(1-p_A)}{1/(1-p_B)}
=\frac{1-p_B}{1-p_A},
\]

即 A 的分配比例为

\[
\frac{n_A}{n_A+n_B}\to
\frac{1-p_B}{(1-p_A)+(1-p_B)}.
\]

这个结果很有意思：**较好的治疗（$p$ 较大）获得更多患者**，因为它的运行更长；但比例只取决于失败率之比，不取决于成功率的绝对差。若 $p_A=0.4,p_B=0.6$，A 的目标份额是 $0.4/(0.6+0.4)=0.4$；若 $p_A=0.3,p_B=0.5$，则是 $0.5/(0.7+0.5)=0.417$。

### 7.7.2 随机化方案

确定性 PW 有两个问题：分配完全可预测（选择偏倚），且一条很长的成功链会把几乎所有患者压到一组。Wei and Durham (1978) 用**瓮模型**把它随机化。

瓮中初始有 $n$ 个 A 球与 $n$ 个 B 球。每位患者来临时，有放回地抽一个球，抽到哪类就分配哪种治疗。若该患者**成功**，向瓮中加入 $\alpha$ 个 A 球与 $\beta$ 个 B 球（$\alpha\ge\beta\ge0$）；若**失败**，加入 $\beta$ 个 A 球与 $\alpha$ 个 B 球。于是：

- 若刚成功的是 A，下一次抽到 A 的概率为

\[
\Pr(\text{下一个抽到 A})=\frac{\alpha+n}{\alpha+\beta+2n}\ge\frac{1}{2};
\]

- 若刚失败的是 A，下一次抽到 A 的概率为

\[
\Pr(\text{下一个抽到 A})=\frac{\beta+n}{\alpha+\beta+2n}\le\frac{1}{2}.
\]

$\alpha=\beta$ 时不适应（成功与失败加球相同）；$\alpha>\beta$ 时成功者被强化。若 $\alpha=1,\beta=0$，且每次抽签前把瓮清空（$n=0$），就退化为确定性 PW：上一次成功的那类球被放入，下一次必抽到它。

**延迟应答**是瓮模型的一个实用优点：新患者到达时，直接从**当前**瓮中抽球，不必等前一位的结局；等旧患者的应答回来，再更新瓮。这样招募不会因为等待结局而中断。代价是：更新滞后时，分配概率反映的是「已经观察到结局的那部分历史」，而不是全部历史。

---

## 7.8 弃输家（drop-the-loser）规则

### 7.8.1 规则

弃输家（drop-the-loser, DL；Ivanova, 2003; Zhang et al., 2007）与 PW 目标相同，但用「弃去输家」而不是「奖励赢家」来倾斜分配。瓮中有三类球：

- A 球、B 球：代表两种治疗；
- 0 类**迁入球**（immigration ball）：防止治疗球灭绝。

初始有 $n_A,n_B,n_0$ 个 A、B、0 球。每位患者来时抽一个球：

1. 抽到 A 或 B：把该治疗给患者。若**失败**，该球**不放回**（弃去）；若**成功**，把球放回（球的构成不变）。
2. 抽到 0 球：不分配治疗；把 0 球放回，并各加 1 个 A 球与 1 个 B 球，然后**重抽**，直到抽到治疗球为止。

关键区别：PW 在成功时**增加**赢家的球（无界增长）；DL 在成功时只是**保留**球，失败时**减少**球。球的数目因此保持在小量级，分配比例的波动更小。

### 7.8.2 为什么目标比例仍是 $(1-p_B)/(1-p_A)$

忽略常数 1（大样本下可忽略），设当前有 $a$ 个 A 球、$b$ 个 B 球。在一位患者身上：

- 迁入球被抽到的概率约为 $1/(a+b)$，它使 $a$ 与 $b$ 各加 1；
- A 球被抽到的概率约为 $a/(a+b)$，该患者失败（概率 $1-p_A$）时 $a$ 减 1，成功时不变。

稳定状态下，$a$ 的期望增加等于期望减少：

\[
\frac{1}{a+b}=\frac{a(1-p_A)}{a+b}
\quad\Longrightarrow\quad
a=\frac{1}{1-p_A}.
\]

同理

\[
b=\frac{1}{1-p_B}.
\]

于是球数之比为

\[
\frac{a}{b}=\frac{1-p_B}{1-p_A},
\]

长期分配到 A 的患者比例就是 $a/(a+b)=(1-p_B)/[(1-p_A)+(1-p_B)]$，与 PW 相同。由于 $a,b$ 稳定在 $1/(1-p)$ 的量级（通常只有个位数），DL 的比例曲线比 PW 平滑，检验效能往往更高。

模拟（20,000 例）：

| $p_A$ | $p_B$ | 目标 A 份额 | DL 模拟 A 份额 | 结束时球数 A/B |
|---:|---:|---:|---:|---:|
| 0.5 | 0.5 | 0.500 | 0.497 | 5 / 5 |
| 0.4 | 0.6 | 0.400 | 0.400 | 1 / 5 |
| 0.3 | 0.5 | 0.417 | 0.414 | 0 / 2 |

最后一行出现 $a=0$：A 球暂时灭绝，但迁入球会把它补回来，比例仍接近目标。这说明 DL 的「防止灭绝」机制是必要的，也说明单次试验的球数会很小、曲线会有台阶。

### 交互演示：三种应答自适应规则

下图把 BCD、随机化 PW 与 DL 的累计 A 组比例放在一起。BCD 只看人数，不看应答；PW 与 DL 看应答，目标线是 $(1-p_B)/[(1-p_A)+(1-p_B)]$。拖动 $p_A,p_B$ 可以看目标线如何移动。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 7.2　BCD、选赢家与弃输家的累计分配比例</p>
    <p class="viz-sub">400 例、2 臂；纵轴为累计 A 组比例 $n_A/(n_A+n_B)$。数据为教学模拟，不是原书数据。BCD 取 $p=2/3$，只依赖人数；PW 与 DL 依赖应答率。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="s7-urn-method">规则</label>
        <select id="s7-urn-method">
          <option value="bcd">有偏硬币（BCD）</option>
          <option value="pw" selected>随机化选赢家（PW）</option>
          <option value="dl">弃输家（DL）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="s7-pa">$p_A$ <output id="s7-pa-out">0.40</output></label>
        <input type="range" id="s7-pa" min="0.1" max="0.9" step="0.05" value="0.4">
      </div>
      <div class="ctl">
        <label for="s7-pb">$p_B$ <output id="s7-pb-out">0.60</output></label>
        <input type="range" id="s7-pb" min="0.1" max="0.9" step="0.05" value="0.6">
      </div>
      <div class="ctl">
        <label for="s7-urn-seed">种子 <output id="s7-urn-seed-out">3</output></label>
        <input type="range" id="s7-urn-seed" min="1" max="30" step="1" value="3">
      </div>
    </div>
    <div id="fig72"></div>
    <div class="viz-readout" id="readout72"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>累计 A 组比例</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>目标比例</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig72");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var methodEl = document.getElementById("s7-urn-method");
    var paEl = document.getElementById("s7-pa");
    var pbEl = document.getElementById("s7-pb");
    var paOut = document.getElementById("s7-pa-out");
    var pbOut = document.getElementById("s7-pb-out");
    var seedEl = document.getElementById("s7-urn-seed");
    var seedOut = document.getElementById("s7-urn-seed-out");

    function draw() {
      var seed = +seedEl.value;
      var pA = +paEl.value, pB = +pbEl.value;
      seedOut.textContent = seed;
      paOut.textContent = pA.toFixed(2);
      pbOut.textContent = pB.toFixed(2);
      var bcd = methodEl.value === "bcd";
      paEl.disabled = bcd;
      pbEl.disabled = bcd;
      paEl.parentElement.style.opacity = bcd ? 0.45 : 1;
      pbEl.parentElement.style.opacity = bcd ? 0.45 : 1;

      var n = 400, prop, target, note;
      if (bcd) {
        prop = C.bcdSim(n, 2 / 3, seed).propA;
        target = 0.5;
        note = "BCD 不关心应答率，只把人数拉回 1:1；目标线恒为 0.5。";
      } else if (methodEl.value === "pw") {
        var r = C.rpwSim(n, pA, pB, seed);
        prop = r.propB.map(function (v) { return 1 - v; });
        target = (1 - pB) / ((1 - pA) + (1 - pB));
        note = "PW 成功则继续同一组，失败则换组；瓮中球数会随成功累积。";
      } else {
        prop = C.dropLoserSim(n, pA, pB, seed).propA;
        target = (1 - pB) / ((1 - pA) + (1 - pB));
        note = "DL 失败则弃球、成功则保留；迁入球防止灭绝，球数保持在小量级。";
      }

      host.innerHTML = "";
      var chart = new C.Chart(host, {
        height: 300,
        xLabel: "患者序号",
        yLabel: "累计 A 组比例",
        xDomain: [1, n],
        yDomain: [0, 1],
        xTicks: 5,
        yTicks: 5
      });
      chart.setScales([1, n], [0, 1]).axes();
      chart.hline(target, { color: "var(--line-strong)", dash: "5 4" });
      chart.line(prop.map(function (v, i) { return [i + 1, v]; }),
        { color: "var(--series-1)", width: 2.2 });

      var tail = prop.slice(-100);
      var tailMean = tail.reduce(function (s, v) { return s + v; }, 0) / tail.length;
      document.getElementById("readout72").textContent =
        "最终 A 份额 = " + prop[prop.length - 1].toFixed(3) +
        "；后 100 例均值 = " + tailMean.toFixed(3) +
        "；目标 = " + target.toFixed(3) + "。" + note;
    }

    methodEl.addEventListener("change", draw);
    paEl.addEventListener("input", draw);
    pbEl.addEventListener("input", draw);
    seedEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：

- BCD 的曲线在 0.5 附近来回，像一根被拉住的橡皮筋；它完全无视 $p_A,p_B$，所以拖动应答率滑块时曲线不变。
- PW 的曲线早期波动很大，因为瓮中球数少；随着成功累积，曲线向目标靠拢，但单次试验的路径可能长时间偏离。
- DL 的曲线通常更平滑，因为球数被限制在 $1/(1-p)$ 量级；代价是当某一类球暂时为 0 时，曲线会出现明显的平台。
- 目标线不是「应该达到的精确值」，而是长期极限；400 例的试验仍会有可见的抽样波动。

---

## 7.9 最优自适应随机化

### 7.9.1 二分类结局

前几节的规则是「凭直觉」把患者推向表现更好的组；这一节把「好」定义成一个可优化的目标。设治疗 1、2 的应答率为 $p_1,p_2$，检验

\[
H_0:p_1=p_2\quad\text{vs}\quad H_1:p_1\ne p_2.
\]

记分配比 $r=n_1/n_2$、总样本量 $n=n_1+n_2$，则

\[
n_1=\frac{nr}{1+r},\qquad n_2=\frac{n}{1+r}.
\]

$\hat p_1-\hat p_2$ 的方差为

\[
V=\operatorname{Var}(\hat p_1-\hat p_2)
=\frac{p_1(1-p_1)}{n_1}+\frac{p_2(1-p_2)}{n_2}
=\frac{p_1(1-p_1)}{n}\left(1+\frac1r\right)
+\frac{p_2(1-p_2)}{n}(1+r). \tag{7.2}
\]

**Neyman 分配**：在固定 $n$ 时最小化 $V$。对 $r$ 求导并令其为零，得

\[
r_{\mathrm{Neyman}}
=\frac{\sqrt{p_1(1-p_1)}}{\sqrt{p_2(1-p_2)}}.
\]

直觉：方差大的组（$p$ 接近 $1/2$、或样本量小）要多分人。等价地，固定 $V$ 时它最小化 $n$。

**伦理问题**：当 $p_1+p_2>1$ 时，Neyman 可能把更多患者分到**较差**的组。例如 $p_1=0.5,p_2=0.6$：

\[
r_{\mathrm{Neyman}}=\frac{\sqrt{0.5\times0.5}}{\sqrt{0.6\times0.4}}
=\frac{0.5}{0.4899}=1.021,
\]

治疗 1 较差（0.5 < 0.6），却分到略多的人。原因是 $p(1-p)$ 在 $p=0.5$ 处最大，统计效率要求「补偿」方差大的组，而不是「奖励」疗效好的组。原书的补救很简单：一旦 Neyman 把更多患者分到较差组，就改用均衡随机化。

**伦理最优分配**：Rosenberger et al. (2001) 在固定方差 $V$ 的前提下，最小化期望无应答人数

\[
n_1(1-p_1)+n_2(1-p_2). \tag{7.3}
\]

把 $n_1,n_2$ 用 $n,r$ 表示，并从式 (7.2) 解出满足固定 $V$ 的 $n$，代入式 (7.3)，对 $r$ 求导，得

\[
r_{\mathrm{opt}}=\frac{\sqrt{p_1}}{\sqrt{p_2}}.
\]

于是组 1 的目标分配概率为

\[
\rho=\frac{\sqrt{p_1}}{\sqrt{p_1}+\sqrt{p_2}}.
\]

这个比例只依赖应答率本身，不依赖方差；$p_1>p_2$ 时 $\rho>1/2$，更多患者得到较好的治疗。实际中 $p_1,p_2$ 未知，用 $\hat p_1,\hat p_2$ 代入。

**教学补充**：两个「最优」回答的是不同问题。Neyman 最小化**估计的方差**（等价于最大化效能），伦理最优最小化**无应答人数**（在方差固定下）。前者是统计效率，后者是受试者福利；两者只有在 $p_1+p_2\le1$ 时才可能方向一致。

### 7.9.2 连续型结局

设 $Y_1\sim\mathrm N(\mu_1,\sigma_1^2)$、$Y_2\sim\mathrm N(\mu_2,\sigma_2^2)$，检验

\[
H_0:\mu_1=\mu_2\quad\text{vs}\quad H_1:\mu_1\ne\mu_2.
\]

用两样本 $Z$ 统计量

\[
Z=\frac{\hat\mu_1-\hat\mu_2}{\sqrt{\hat\sigma_1^2/n_1+\hat\sigma_2^2/n_2}},
\]

它渐近标准正态。方差为

\[
\operatorname{Var}(\hat\mu_1-\hat\mu_2)
=\frac{\sigma_1^2}{n_1}+\frac{\sigma_2^2}{n_2}
=\frac{\sigma_1^2}{n}\left(1+\frac1r\right)
+\frac{\sigma_2^2}{n}(1+r). \tag{7.4}
\]

最小化方差得 **Neyman 分配**

\[
r_{\mathrm{Neyman}}=\frac{\sigma_1}{\sigma_2}.
\]

即标准差大的组多分人，与均值无关。

若**较小的反应更好**（例如降低血压），在固定方差下最小化期望总反应

\[
n_1\mu_1+n_2\mu_2,
\]

得

\[
r_{\mathrm{opt}}
=\frac{\sigma_1\sqrt{\mu_2}}{\sigma_2\sqrt{\mu_1}}.
\]

若**较大的反应更好**，则最小化 $n_1/\mu_1+n_2/\mu_2$，得

\[
r_{\mathrm{opt}}
=\frac{\sigma_1\sqrt{\mu_1}}{\sigma_2\sqrt{\mu_2}}.
\]

**数值例子**：$\sigma_1=1,\sigma_2=2,\mu_1=0.1,\mu_2=0.2$，较小的反应更好。Neyman 比 $=1/2=0.5$；伦理最优比 $=0.5\times\sqrt{0.2/0.1}=0.707$。两者都小于 1，即**更多患者被分到治疗 2**（均值 0.2，较差）——这正是原书警告的「把更多患者分给较差治疗」的情形。原书用 $\sigma_1=\sigma_2=1$ 举例，此时 $r_{\mathrm{opt}}=\sqrt{0.2/0.1}=1.414>1$，反而把更多患者分到较好的治疗 1，与该句的结论相反；这是原书的一处内部不一致（见「原书问题记录」）。无论公式在具体参数下指向哪边，实践原则不变：一旦分配方向违背伦理，就改用均衡随机化，保证较好组至少得到 $1/2$ 的概率。

**probit 准则**：Biswas and Mandal (2004) 处理「反应超过常数 $c$ 即不理想」的情形。设 $\Phi$ 为标准正态分布函数，最小化

\[
n_1\Phi\!\left(\frac{\mu_1-c}{\sigma_1}\right)
+n_2\Phi\!\left(\frac{\mu_2-c}{\sigma_2}\right),
\]

即反应超过 $c$ 的期望患者数，得

\[
r_{\mathrm{opt}}
=\frac{\sigma_1\sqrt{\Phi\{(\mu_2-c)/\sigma_2\}}}
{\sigma_2\sqrt{\Phi\{(\mu_1-c)/\sigma_1\}}}.
\]

这里 $\Phi((\mu-c)/\sigma)$ 是「反应超过 $c$」的概率；哪个组这个概率大，就少分人。

### 7.9.3 事件发生时间结局

设失效时间 $T$ 服从指数分布，密度与生存函数为

\[
f(t)=\lambda e^{-\lambda t},\qquad S(t)=e^{-\lambda t},
\]

$\lambda$ 为常数风险率。由于独立右删失，观察到 $X_i=\min(T_i,C_i)$ 与 $\Delta_i=I(T_i\le C_i)$。似然为

\[
L(\lambda)=\prod_{i=1}^n
\{\lambda e^{-\lambda X_i}\}^{\Delta_i}
\{e^{-\lambda X_i}\}^{1-\Delta_i}.
\]

得分函数与 MLE：

\[
\frac{\mathrm d\log L(\lambda)}{\mathrm d\lambda}
=\frac{1}{\lambda}\sum_{i=1}^n\Delta_i-\sum_{i=1}^n X_i,
\qquad
\hat\lambda=\frac{\sum_i\Delta_i}{\sum_i X_i}.
\]

观测信息与期望信息：

\[
I_n(\lambda)=\frac{\sum_i\Delta_i}{\lambda^2},
\qquad
\mathcal I(\lambda)=\frac{n\delta}{\lambda^2},
\]

其中 $\delta=\mathrm E(\Delta_i)=\Pr(\Delta_i=1)$ 是事件被观察到的概率。于是 $\hat\lambda$ 的方差约为 $\lambda^2/(n\delta)$。

两组的检验为 $H_0:\lambda_1=\lambda_2$ vs $H_1:\lambda_1\ne\lambda_2$，Wald 统计量

\[
Z=\frac{\hat\lambda_1-\hat\lambda_2}
{\sqrt{\hat\lambda_1^2/\sum_i\Delta_{1i}
+\hat\lambda_2^2/\sum_i\Delta_{2i}}}.
\]

方差为

\[
\operatorname{Var}(\hat\lambda_1-\hat\lambda_2)
=\frac{\lambda_1^2}{n_1\delta_1}+\frac{\lambda_2^2}{n_2\delta_2}
=\frac{\lambda_1^2}{n\delta_1}\left(1+\frac1r\right)
+\frac{\lambda_2^2}{n\delta_2}(1+r). \tag{7.5}
\]

最小化方差得 **Neyman 分配**

\[
r_{\mathrm{Neyman}}
=\frac{\lambda_1\sqrt{\delta_2}}{\lambda_2\sqrt{\delta_1}}.
\]

在固定方差下最小化期望总风险 $n_1\lambda_1+n_2\lambda_2$，得

\[
r_{\mathrm{opt}}
=\frac{\sqrt{\lambda_1\delta_2}}{\sqrt{\lambda_2\delta_1}}.
\]

若关心的是「到时刻 $c$ 为止的事件数」，最小化

\[
n_1\{1-S_1(c)\}+n_2\{1-S_2(c)\},
\]

得

\[
r_{\mathrm{opt}}
=\frac{\lambda_1\sqrt{\delta_2\{1-\exp(-\lambda_2 c)\}}}
{\lambda_2\sqrt{\delta_1\{1-\exp(-\lambda_1 c)\}}}.
\]

**数值例子**：$\lambda_1=0.1,\lambda_2=0.2,\delta_1=\delta_2=0.8$。Neyman 比 $=0.5$；最优比 $=\sqrt{0.1/0.2}=0.707$；取 $c=1$，时间 $c$ 最优比约为 $0.69$。注意：$\lambda$ 越小生存越好；这三个比例都小于 1，意味着**更多患者被分到风险较高（较差）的治疗 2**。这不是计算错误，而是「固定方差、最小化总事件数」这一目标的数学后果：把患者放到高方差组能更快降低不确定性，从而缩短总试验。**教学补充**：若你的伦理目标是「让更多当前患者接受较好的治疗」，就不能直接采用这个准则；应先检查分配方向，必要时截断到 $1:1$，或改用只向较好组倾斜的规则（如 PW、DL、贝叶斯 AR）。原书在二分类情形明确提醒了这一点，生存情形的方向问题值得同样警惕。

---

## 7.10 双重自适应有偏硬币设计

上一节的「最优」给出了一个**目标比例**，但目标比例本身依赖未知的 $p_1,p_2$，需要边试边估。双重自适应 BCD（doubly adaptive biased coin design；Eisele, 1994; Eisele and Woodroofe, 1995; Hu and Zhang, 2004）把「当前实际分配比例」与「估计的目标比例」同时放进分配函数。

设 $x=n_1/(n_1+n_2)$ 为当前 1 组的实际份额，$\rho$ 为目标份额，$\gamma>0$ 控制拉回力度。下一位患者分到 1 组的概率为

\[
g(x,\rho)=
\begin{cases}
\dfrac{\rho(\rho/x)^\gamma}
{\rho(\rho/x)^\gamma+(1-\rho)\{(1-\rho)/(1-x)\}^\gamma},
& 0<x<1,\\[10pt]
1-x, & x=0\text{ 或 }1.
\end{cases}
\]

性质：

- **不动点**：$x=\rho$ 时 $g=\rho$，即当前比例已经等于目标时，按目标概率分配。
- **拉回**：$x<\rho$（1 组太少）时 $g>\rho$；$x>\rho$（1 组太多）时 $g<\rho$。
- **力度**：$\gamma=0$ 时 $g\equiv\rho$，完全不看当前比例；$\gamma$ 越大，偏离目标时拉回越强，分配越接近确定性。
- **边界**：$x=0$ 或 $1$ 时用 $1-x$，避免 $0/0$。

目标份额可由最优分配给出。若目标是最小化无应答人数，则

\[
\hat\rho=
\frac{\sqrt{\hat p_1}}{\sqrt{\hat p_1}+\sqrt{\hat p_2}},
\]

其中 $\hat p_k=y_k/n_k$。于是下一位患者分到 1 组的概率是 $g(x,\hat\rho)$。这就是「双重自适应」：既适应**当前分配**，又适应**估计的目标**。

数值感受：取 $\rho=0.6,\gamma=2$。若当前只有 30% 的患者在 1 组（$x=0.3$），下一位分到 1 组的概率升到 **0.948**；若 1 组已经占 80%（$x=0.8$），概率降到 **0.174**；若正好 $x=0.6$，概率就是 0.6。拉回力度比固定 $p=2/3$ 的 BCD 大得多，因为它不只看「谁人少」，还看「离目标多远」。

**教学补充**：$\gamma$ 的选择是「效能—伦理」的另一个旋钮。$\gamma$ 太小，分配长期偏离目标，效能受损；$\gamma$ 太大，分配近似确定，选择偏倚与推断问题加重。实际试验常取 $\gamma=2$ 左右，并用模拟检查在目标附近的波动。

---

## 7.11 贝叶斯自适应随机化

### 7.11.1 两组比较：为什么用后验概率

AR 的依据是「到目前为止，哪位治疗看起来更好」。最直接的做法是按估计应答率分配：

\[
\Pr(\text{分到组 }k)=\frac{\hat p_k}{\hat p_1+\hat p_2},
\]

其中 $\hat p_k$ 可以是 MLE，也可以是后验均值。这个做法不专属贝叶斯或频率学派，但它有一个明显缺陷：**只看点估计，不看不确定性**。

原书图 7.3 用后验分布说明问题。试验早期只有少量数据时，$p_1$ 与 $p_2$ 的后验分布很宽、大量重叠；此时即使 $\hat p_1=0.6,\hat p_2=0.5$，也不能据此把大多数患者分到 1 组，因为这点差异很可能只是噪声。随着数据积累，若仍观察到 $0.6$ 与 $0.5$，两个后验分布会逐渐分开；此时再把更多患者分到 1 组，才有数据支持。也就是说，**点估计与方差必须同时进入分配概率**。

贝叶斯 AR 的自然做法是令

\[
\lambda=\Pr(p_1>p_2\mid D), \tag{7.6}
\]

其中 $D$ 是累积数据。$\lambda$ 自动兼顾点估计与方差：后验越分散，$\lambda$ 越接近 $1/2$；后验越分离，$\lambda$ 越接近 0 或 1。最直接的分配是 $\pi=\lambda$。

为了调节「多快倾斜」，再引入幂变换

\[
\pi(\lambda,\gamma)=
\frac{\lambda^\gamma}{\lambda^\gamma+(1-\lambda)^\gamma},
\qquad \gamma\ge0. \tag{7.7}
\]

性质：

- $\gamma=0$：$\pi=1/2$，退化为 ER。
- $\gamma=1$：$\pi=\lambda$。
- $\lambda=1/2$：无论 $\gamma$ 多少，$\pi=1/2$。
- $\lambda>1/2$ 且 $\gamma>1$：$\pi>\lambda$，更向 1 组倾斜；$\gamma<1$ 则更保守。

原书正文写「$0\le\gamma\le1$」，随后又讨论 $\gamma>1$ 的情形，前后不一致；从公式看，$\gamma\ge0$ 都定义良好。表 7.3 没有写明 $\gamma$，但在本次复算中，移动参考列取 $\gamma=2$ 最接近书中的数值；这一点列入「原书问题记录」。

更有意思的是让幂参数随样本量变化：

\[
\gamma_n=\frac{n}{2N},
\]

其中 $N$ 是计划总样本量（Thall and Wathen, 2007）。试验开始时 $n$ 小，$\gamma_n\approx0$，分配接近 ER；随着 $n$ 增大，$\gamma_n$ 上升，$\lambda$ 逐渐主导；试验结束时 $\gamma_n=0.5$。注意这里是**线性** $n/(2N)$，不是 $\sqrt{n/N}$；线性在早期更保守，后期倾斜更明显。原书用同一个符号 $\gamma$ 表示固定幂和样本量依赖幂，阅读时要区分。

### 7.11.2 固定参考自适应随机化

多臂试验中，设治疗 $k$ 的应答率为 $p_k$，$k=1,\dots,K$。固定参考 AR 把每个 $p_k$ 与同一个参考量比较，例如常数 $p_0\in(0,1)$：

\[
\lambda_k=\Pr(p_k>p_0\mid D),\qquad k=1,\dots,K,
\]

再按

\[
\pi_k(\gamma)=
\frac{\lambda_k^\gamma}{\sum_{j=1}^K\lambda_j^\gamma},
\qquad k=1,\dots,K \tag{7.8}
\]

分配。问题在于：若两个或更多 $p_k$ 都远小于（或远大于）$p_0$，相应的 $\lambda_k$ 会同时接近 0（或 1），彼此难以区分；$p_0$ 选得不好，整个设计就失效。

也可以不取常数，而取某一组（例如第 1 组）为参考：

\[
\lambda_1=0.5,\qquad
\lambda_k=\Pr(p_k>p_1\mid D),\quad k=2,\dots,K. \tag{7.9}
\]

这解决了「选 $p_0$」的问题，但带来新问题：若 $p_1$ 远小于其他组，$\lambda_2,\dots,\lambda_K$ 都接近 1，仍难区分；而且 $\lambda_1=0.5$ 给第 1 组设了一个**下界**。三臂时第 1 组至少得到

\[
\pi_1\ge\frac{0.5}{0.5+1+1}=\frac15=20\%
\]

的概率；两臂时至少 $1/3$。极端地，若 $p_1=0,p_2=1$，较差组仍至少有 $1/3$ 的机会。这正是固定参考 AR 的严重局限。

还可以把所有治疗与**最优者**比较：先取 $p_{\max}=\max\{p_1,\dots,p_K\}$，再算 $\lambda_k=\Pr(p_k>p_{\max}\mid D)$。但若有两个治疗都远逊于最优者，它们的 $\lambda$ 都接近 0，同样无法区分。

### 7.11.3 移动参考自适应随机化

移动参考（moving reference）AR 的思路是：不要拿一个固定的外部标准比较，而是拿**当前比较集中各治疗的平均应答率**作参考；每给一个组分配完概率，就把它从比较集中移除，让剩下的组在更细的尺度上继续比较。

算法（原书印刷页 244）：

1. 设 $S$ 为尚需分配概率的治疗集合，$S^c$ 为已分配的集合；初始 $S=\{1,\dots,K\}$，$S^c=\varnothing$。
2. 计算 $S$ 中治疗的平均应答率的后验分布：

\[
\bar p=\frac{\sum_{k\in S}p_k}{|S|},
\]

其中 $|S|$ 是 $S$ 中治疗的个数。
3. 以 $\bar p$ 为参考，对 $k\in S$ 计算 $\lambda_k=\Pr(p_k>\bar p\mid D)$，找出 $\lambda_k$ 最小的组 $\ell$。
4. 给组 $\ell$ 分配概率

\[
\pi_\ell=
\frac{\lambda_\ell}{\sum_{k\in S}\lambda_k}
\left(1-\sum_{j\in S^c}\pi_j\right),
\]

然后把 $\ell$ 从 $S$ 移到 $S^c$。括号中的 $1-\sum_{j\in S^c}\pi_j$ 是「尚未用掉」的概率；$\pi_\ell$ 是其中的一个份额。
5. 重复，直到所有组都分到概率。

**为什么更稳**：移动参考不依赖治疗标签。把三个治疗的名字任意置换，$\bar p$ 与 $\lambda_k$ 只跟着数据走，分配概率也随之置换；固定参考（尤其是以第 1 组为参考）则会被标签绑架。原书表 7.3 的对照很直观：

- 情形 1：$(p_1,p_2,p_3)=(0.1,0.2,0.3)$，最优是第 3 组。固定参考给最优组 **40.6** 人，移动参考给 **58.5** 人。
- 情形 3：$(0.3,0.1,0.2)$，同样的三个应答率，只是标签换了；最优变成第 1 组。固定参考给最优组 **61.1** 人，移动参考给 **58.4** 人。

移动参考在两个情形下几乎给最优组同样多的人（58.5 vs 58.4）；固定参考则从 40.6 跳到 61.1，完全取决于「最优组被贴了哪个标签」。这就是「对治疗标签的置换具有不变性」。

表 7.3 的完整数据（100 例、1000 次模拟平均；粗体为最优组）：

| 情形 | $p_1$ | $p_2$ | $p_3$ | 固定参考 A1 | A2 | A3 | 移动参考 A1 | A2 | A3 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.1 | 0.2 | 0.3 | 27.7 | 31.8 | **40.6** | 12.5 | 29.0 | **58.5** |
| 2 | 0.2 | 0.1 | 0.3 | 40.5 | 17.2 | **42.4** | 27.3 | 13.0 | **59.7** |
| 3 | 0.3 | 0.1 | 0.2 | **61.1** | 13.7 | 25.2 | **58.4** | 13.1 | 28.5 |
| 4 | 0.1 | 0.3 | 0.6 | 23.3 | 33.8 | **42.9** | 5.5 | 13.3 | **81.3** |
| 5 | 0.3 | 0.6 | 0.1 | 34.4 | **54.6** | 11.0 | 13.9 | **80.5** | 5.5 |
| 6 | 0.6 | 0.3 | 0.1 | **82.2** | 12.5 | 5.3 | **81.8** | 12.8 | 5.3 |
| 7 | 0.01 | 0.4 | 0.6 | 21.0 | 38.7 | **40.3** | 3.7 | 20.6 | **75.7** |
| 8 | 0.01 | 0.01 | 0.5 | 25.8 | 25.1 | **49.1** | 5.3 | 5.3 | **89.4** |

读表要点：

- 情形 4–6 中，最优组的应答率都是 0.6。固定参考给最优组的人数在 **42.9 到 82.2** 之间剧烈变化；移动参考稳定在 **81 左右**（81.3、80.5、81.8）。
- 情形 7、8 有「无效组」（0.01）。固定参考仍给第 1 组约 20%–26% 的概率（下界），移动参考则把无效组压到 4%–5%。
- 情形 1 与 3 是同一组应答率的标签置换；移动参考对最优组的分配几乎不变，固定参考变化很大。
- 移动参考的代价：它需要**逐例计算**后验与平均参考，计算量更大；且当两个组几乎一样好时，移除顺序会影响剩余组的份额，单次试验的路径仍有随机性。

**本次复算**（R 4.6.0，200 次模拟，每次从 Beta 后验抽 60 个样本；固定参考取第 1 组为参考、$\gamma=1$，移动参考取 $\gamma=2$）：

| 情形 | $p_1/p_2/p_3$ | 原书固定 | 本次固定 | 原书移动 | 本次移动 |
|---:|---|---|---|---|---|
| 1 | 0.10/0.20/0.30 | 27.7 / 31.8 / 40.6 | 26.0 / 33.1 / 40.9 | 12.5 / 29.0 / 58.5 | 12.1 / 25.0 / 63.0 |
| 2 | 0.20/0.10/0.30 | 40.5 / 17.2 / 42.4 | 34.8 / 21.4 / 43.8 | 27.3 / 13.0 / 59.7 | 27.9 / 10.9 / 61.1 |
| 3 | 0.30/0.10/0.20 | 61.1 / 13.7 / 25.2 | 54.5 / 17.3 / 28.2 | 58.4 / 13.1 / 28.5 | 60.5 / 13.6 / 26.0 |
| 4 | 0.10/0.30/0.60 | 23.3 / 33.8 / 42.9 | 22.6 / 34.3 / 43.1 | 5.5 / 13.3 / 81.3 | 4.5 / 9.4 / 86.0 |
| 5 | 0.30/0.60/0.10 | 34.4 / 54.6 / 11.0 | 31.6 / 54.1 / 14.3 | 13.9 / 80.5 / 5.5 | 10.9 / 84.9 / 4.3 |
| 6 | 0.60/0.30/0.10 | 82.2 / 12.5 / 5.3 | 77.8 / 14.7 / 7.4 | 81.8 / 12.8 / 5.3 | 85.6 / 9.8 / 4.6 |
| 7 | 0.01/0.40/0.60 | 21.0 / 38.7 / 40.3 | 21.5 / 38.0 / 40.4 | 3.7 / 20.6 / 75.7 | 3.2 / 15.7 / 81.0 |
| 8 | 0.01/0.01/0.50 | 25.8 / 25.1 / 49.1 | 26.4 / 25.2 / 48.4 | 5.3 / 5.3 / 89.4 | 4.6 / 4.3 / 91.0 |

固定参考的 8 行中，多数与书中相差 1–6 人；情形 2、3 的第 1 组偏低 5–7 人，可能是因为书中用了 1000 次模拟、后验抽样次数与 $\gamma$ 未写明。移动参考的方向与量级一致，但本次普遍更「极端」一些（最优组多 2–5 人），可能是 $\gamma=2$ 与抽样次数的差异。**结论**：移动参考的核心定性结论（更快分离、对标签不变、把无效组压得更低）稳健复现；固定参考的精确数值依赖未公开的实现细节，不能逐点对齐。

### 交互演示：固定参考 vs 移动参考

下图模拟 100 例、3 臂的贝叶斯 AR。固定参考以第 1 组为参照（$\lambda_1=0.5$），移动参考按 7.11.3 的逐步算法。切换情形可以看标签置换的影响。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 7.3　贝叶斯 AR：固定参考与移动参考的累计分配比例</p>
    <p class="viz-sub">100 例、3 臂；纵轴为各组累计分配比例。数据为教学模拟，不是原书数据；表 7.3 是 1000 次模拟的平均，这里是单次试验。固定参考取第 1 组为参照，$\\lambda_1=0.5$；图为后验正态近似，正文复算为 Beta 后验抽样。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="s7-bayes-sc">情形（$p_1/p_2/p_3$）</label>
        <select id="s7-bayes-sc">
          <option value="0">1：0.1 / 0.2 / 0.3</option>
          <option value="1">2：0.2 / 0.1 / 0.3</option>
          <option value="2">3：0.3 / 0.1 / 0.2</option>
          <option value="3">4：0.1 / 0.3 / 0.6</option>
          <option value="4">5：0.3 / 0.6 / 0.1</option>
          <option value="5">6：0.6 / 0.3 / 0.1</option>
          <option value="6">7：0.01 / 0.4 / 0.6</option>
          <option value="7">8：0.01 / 0.01 / 0.5</option>
        </select>
      </div>
      <div class="ctl">
        <label for="s7-bayes-mode">参考</label>
        <select id="s7-bayes-mode">
          <option value="fixed1">固定参考（第 1 组）</option>
          <option value="moving" selected>移动参考</option>
        </select>
      </div>
      <div class="ctl">
        <label for="s7-bayes-gamma">$\\gamma$ <output id="s7-bayes-gamma-out">2</output></label>
        <input type="range" id="s7-bayes-gamma" min="0.5" max="3" step="0.5" value="2">
      </div>
      <div class="ctl">
        <label for="s7-bayes-seed">种子 <output id="s7-bayes-seed-out">5</output></label>
        <input type="range" id="s7-bayes-seed" min="1" max="20" step="1" value="5">
      </div>
    </div>
    <div id="fig73"></div>
    <div class="viz-readout" id="readout73"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>组 1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>组 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>组 3</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig73");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var scEl = document.getElementById("s7-bayes-sc");
    var modeEl = document.getElementById("s7-bayes-mode");
    var gamEl = document.getElementById("s7-bayes-gamma");
    var gamOut = document.getElementById("s7-bayes-gamma-out");
    var seedEl = document.getElementById("s7-bayes-seed");
    var seedOut = document.getElementById("s7-bayes-seed-out");
    var scenarios = [
      [0.1, 0.2, 0.3], [0.2, 0.1, 0.3], [0.3, 0.1, 0.2],
      [0.1, 0.3, 0.6], [0.3, 0.6, 0.1], [0.6, 0.3, 0.1],
      [0.01, 0.4, 0.6], [0.01, 0.01, 0.5]
    ];

    function draw() {
      var sc = scenarios[+scEl.value];
      var gamma = +gamEl.value;
      var seed = +seedEl.value;
      gamOut.textContent = gamma.toFixed(1);
      seedOut.textContent = seed;
      var res = C.bayesARSim(100, sc, modeEl.value, seed, gamma, 0.5);
      var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)"];

      host.innerHTML = "";
      var chart = new C.Chart(host, {
        height: 300,
        xLabel: "患者序号",
        yLabel: "累计分配比例",
        xDomain: [1, 100],
        yDomain: [0, 1],
        xTicks: 5,
        yTicks: 5
      });
      chart.setScales([1, 100], [0, 1]).axes();
      for (var k = 0; k < 3; k++) {
        chart.line(res.prop.map(function (row, i) { return [i + 1, row[k]]; }),
          { color: colors[k], width: 2 });
      }
      var names = ["组 1", "组 2", "组 3"];
      var parts = res.counts.map(function (c, k) { return names[k] + "=" + c; });
      var best = sc.indexOf(Math.max.apply(null, sc));
      document.getElementById("readout73").textContent =
        "最终人数：" + parts.join("，") + "。真实最优：" + names[best] +
        "（" + sc[best].toFixed(2) + "）。" +
        (modeEl.value === "fixed1"
          ? "固定参考对标签敏感；试试情形 1 与 3。"
          : "移动参考对标签近似不变；试试情形 1 与 3。");
    }

    scEl.addEventListener("change", draw);
    modeEl.addEventListener("change", draw);
    gamEl.addEventListener("input", draw);
    seedEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：

- 固定参考下，情形 1 与情形 3 的曲线形状不同：最优组换了一个标签，分配路径也跟着换。移动参考下，把情形 3 的三条曲线按标签置换后，与情形 1 几乎重合。
- 移动参考的曲线通常在 20–30 例后开始明显分开；固定参考要更晚，且分离程度受参考组影响。
- 单次试验的曲线比表 7.3 的平均值更抖；表 7.3 是 1000 次平均，不能拿单次读数逐点对照。
- $\gamma$ 越大，曲线分离越快，但早期也更容易被随机波动带偏；$\gamma$ 越小，越接近 ER。

---

## 7.12 兼顾疗效与毒性权衡的自适应随机化

### 7.12.1 为什么要把疗效建模为时间

常规 AR 用一个二元疗效终点（如部分缓解/完全缓解）驱动分配。问题是：疗效事件可能在治疗开始后很久才被评估。若主要终点要等 6 个月，而患者每月都在入组，实时 AR 就无从下手——要么等，要么用不完整的数据估计，两者都会引入偏倚。把疗效建模为**事件发生时间**（time-to-event, TTE），尚未观察到的事件作为删失处理，就能在不中断招募的情况下利用全部随访信息。

原书采用带随机效应的 Cox 模型（frailty model）。设 $T_i$ 为第 $i$ 位患者的疾病进展时间，$C_i$ 为删失时间，$X_i=\min(T_i,C_i)$，$\Delta_i=I(T_i\le C_i)$，$Z_i$ 包含治疗与预后协变量。风险函数为

\[
\lambda(t\mid Z_i,b_i)=\lambda_0(t)\exp(\beta^{\mathsf T}Z_i+b_i),
\qquad b_i\sim\mathrm N(0,\sigma^2),
\]

其中 $b_i$ 是不可观测的脆弱性（frailty）或随机效应。取 Weibull 基线 $\lambda_0(t)=\alpha\eta t^{\alpha-1}$，条件生存函数为

\[
S(t\mid Z_i,b_i)
=\exp\{-\eta t^\alpha\exp(\beta^{\mathsf T}Z_i+b_i)\}. \tag{7.10}
\]

给定随机效应 $b=(b_1,\dots,b_n)$，疗效数据的条件似然为

\[
L(D_{\mathrm{eff}}\mid\alpha,\eta,\beta,b)
\propto\prod_{i=1}^n
\{\alpha\eta x_i^{\alpha-1}\exp(\beta^{\mathsf T}Z_i+b_i)\}^{\Delta_i}
\exp\{-\eta x_i^\alpha\exp(\beta^{\mathsf T}Z_i+b_i)\}.
\]

形状参数 $\alpha$ 决定曲线的弯曲方向：$\alpha<1$ 时风险随时间下降（早期事件多），$\alpha>1$ 时风险随时间上升，$\alpha=1$ 退化为指数分布。

### 7.12.2 毒性的 probit 模型

毒性通常在治疗后不久就能判定，因此可以当作二元终点：$Y_i=1$ 表示出现毒性，$Y_i=0$ 表示没有。引入潜在正态变量

\[
U_i\sim\mathrm N(\gamma^{\mathsf T}Z_i+b_i,1),
\qquad
Y_i=
\begin{cases}
1, & U_i\ge0,\\
0, & U_i<0,
\end{cases}
\]

则毒性概率为

\[
\Pr(Y_i=1\mid Z_i,b_i)
=\Phi(\gamma^{\mathsf T}Z_i+b_i), \tag{7.11}
\]

其中 $\Phi$ 是标准正态分布函数。条件似然为

\[
L(D_{\mathrm{tox}}\mid\gamma,b)
\propto\prod_{i=1}^n
\Phi(\gamma^{\mathsf T}Z_i+b_i)^{y_i}
\{1-\Phi(\gamma^{\mathsf T}Z_i+b_i)\}^{1-y_i}.
\]

疗效与毒性共享同一个 $b_i$，因此模型允许「疗效好的人是否也更容易/更不容易出现毒性」这种个体层面的相关性；$\sigma^2=0$ 时两者独立。**教学补充**：共享随机效应是一把双刃剑——它提高了效率，也让「疗效—毒性」的联合分布依赖正态与probit 的假设；样本量小时，这些假设很难检验。

### 7.12.3 疗效与毒性的权衡

只看 $\tau$ 时刻的生存概率 $S(\tau)$ 会丢掉曲线形状的信息。原书图 7.6 的例子：治疗 A 与 B 在 $\tau=1.5$ 个月处的生存概率相同，但 B 的曲线下降得更快；A 的疾病进展被延迟得更久，生活质量更好，所以 A 优于 B。生存曲线下面积（AUC）刻画了「到 $\tau$ 为止的整条路径」，面积越大，下降越慢。于是定义疗效指标

\[
p_{E,k}
=\frac{1}{\tau}S(\tau\mid Z_i,b_i)
\int_0^\tau S(t\mid Z_i,b_i)\,\mathrm dt.
\]

前面的 $S(\tau)/\tau$ 是归一化因子：$\frac1\tau\int_0^\tau S(t)dt$ 是 $[0,\tau]$ 上的平均生存概率，再乘 $S(\tau)$，同时奖励「终点生存高」与「曲线下降慢」。

对每个治疗 $k$，构造获益—风险比

\[
\lambda_k=\frac{p_{E,k}}{p_{T,k}},
\qquad k=1,\dots,K,
\]

其中 $p_{T,k}$ 是式 (7.11) 的毒性概率。分配概率为

\[
\pi_k=\frac{\lambda_k}{\sum_{j=1}^K\lambda_j}.
\]

疗效越高、毒性越低，$\lambda_k$ 越大，分到该组的概率越高。注意这里的 $\lambda_k$ 是「获益—风险比」，不是风险率；原书重复使用了 $\lambda$，读的时候要看上下文。

**数值例子**（教学构造，非原书数据）。设 $\tau=1.5$，两种治疗的 $S(1.5)=0.3$ 相同；A 的形状参数 $\alpha_A=1.2$，B 为 $\alpha_B=0.7$。由 $0.3=\exp(-\eta\tau^\alpha)$ 得 $\eta_A=0.7401$、$\eta_B=0.9065$。数值积分得

| 治疗 | $\alpha$ | $\eta$ | AUC | $p_E$ | $p_T$ | $\lambda=p_E/p_T$ | 分配概率 |
|---|---:|---:|---:|---:|---:|---:|---:|
| A | 1.2 | 0.7401 | 0.9228 | 0.1846 | 0.10 | 1.846 | 0.703 |
| B | 0.7 | 0.9065 | 0.7785 | 0.1557 | 0.20 | 0.779 | 0.297 |

A 的 $S(1.5)$ 与 B 相同，但 AUC 更大（下降更慢），毒性也更低（0.10 vs 0.20），所以获益—风险比是 B 的 2.37 倍，最终获得约 **70.3%** 的分配概率。这个例子说明：**同样的终点生存率，可以对应完全不同的疗效曲线；只看 $S(\tau)$ 会漏掉这部分信息。**

**实施要点**：

- 疗效与毒性都要建模，不能先看疗效再「事后扣分」；联合模型才能把不确定性正确传递到分配概率。
- 随机效应 $b_i$ 需要积分掉或做经验贝叶斯估计；样本量小时，$\sigma^2$ 的估计很不稳定，建议做敏感性分析。
- 分配概率依赖模型，模型错设会直接转化为「分错人」；上线前要用模拟检查稳健性。
- 若毒性评估也有延迟，probit 模型同样要处理缺失/删失，不能把「尚未观察到毒性」当作「无毒性」。

---

## 7.13 固定随机化还是自适应随机化？

### 7.13.1 为什么 FR 仍是主流

尽管 AR 的方法族已经很丰富，传统固定随机化（fixed randomization, FR）仍占据临床试验的主导地位。原因不神秘：

1. **效能**：均衡 FR（1:1）在多数情形下接近最优效能；AR 把患者推向看起来更好的组，减少了用于比较的信息。
2. **简单与可审计**：FR 的分配表可以预先生成、封存、审计；AR 的每一步依赖历史数据，实施与监管都更复杂。
3. **均势**：当医生真的不知道哪种治疗更好时，1:1 是伦理上最容易被接受的方案。
4. **推断标准**：FR 下的检验、区间估计、样本量公式都有成熟理论；AR 下分配概率依赖数据，传统检验不再直接适用。

原书把 AR 的顾虑归纳为三条：

- 患者在某些协变量上可能不均衡，尤其是存在**时间趋势**的协变量（入组越晚，病情越轻/越重）；AR 按结局分配，可能把时间趋势误当成治疗效应。
- 期中监测与试验完成时的**假设检验非常规且困难**；分配概率是历史数据的函数，需要随机化检验、加权似然或贝叶斯后验。
- **结局延迟**可能使 AR 无法实时实施；等待结局既不现实也不伦理。

### 7.13.2 模拟证据：Korn 与 Freidlin

Korn and Freidlin (2011) 针对典型的两组试验做了模拟：二分类应答、可立即判定。比较三种设计：

- ER：1:1；
- AR：按应答自适应；
- FR-2:1：固定 2:1，试验组得到的患者数是对照组的 2 倍。

他们用「所需样本量」与「无应答者例数/比例」评价，结论是：**AR 相对 ER 可能只带来很小甚至没有收益**；若认为试验治疗对患者更有吸引力，推荐 2:1 的 FR，而不是 AR。

Berry (2011) 的回应是：AR 的价值在**复杂的多臂设定**中最明显；两组试验中的收益虽然有限，但确实存在。两派的分歧不在数学，而在**评价标准**：用「总样本量/总无应答数」还是「当前试验患者获益/未来患者更快获益」。

### 7.13.3 理论证据：非应答者减少的上限

Yuan and Yin (2011c) 把比较推到理论层面。设试验治疗与标准治疗的应答率为 $p_1,p_2$，检验

\[
H_0:p_1=p_2\quad\text{vs}\quad H_1:p_1>p_2,
\]

用单侧二项检验，$\alpha=0.1$、效能 $1-\beta=90\%$。最优 AR 以 $\sqrt{p_1}/\sqrt{p_2}$ 为目标比例（7.9.1 节的伦理最优）。AR 设计的最小期望无应答数为

\[
\min(n_{\mathrm{AR}})
=\frac{(z_\alpha+z_\beta)^2
\{\sqrt{p_1}(1-p_1)+\sqrt{p_2}(1-p_2)\}^2}
{(p_1-p_2)^2},
\qquad p_1\ne p_2.
\]

与 $K:1$ 的 FR 相比，无应答者例数的最大减少百分比为

\[
\max\left(\frac{n_{\mathrm{FR}}-n_{\mathrm{AR}}}{n_{\mathrm{FR}}}\right)
=1-
\frac{K\{\sqrt{p_1}(1-p_1)+\sqrt{p_2}(1-p_2)\}^2}
{\{p_1(1-p_1)+Kp_2(1-p_2)\}\{K(1-p_1)+1-p_2\}}.
\tag{7.12}
\]

**数值感受**（$K=1$，即 AR 对 1:1 FR）：

- $p_2=0.1$，$p_1=0.15$（提高 50%）：减少约 **1.02%**；
- $p_2=0.1$，$p_1=0.20$（翻倍）：减少约 **2.91%**；
- $p_2=0.3$，$p_1=0.45$：减少约 **1.02%**；
- $p_2=0.3$，$p_1=0.60$：减少约 **2.91%**；
- $p_2=0.5$，$p_1=0.75$：减少约 **0.96%**；$p_1=1.0$ 时减少为 **0**（天花板效应：标准组已经没有无应答者，AR 无从再省）。

原书图 7.7 把 $p_2=0.1,0.2,\dots,0.6$ 的曲线画在一起：横轴是 $p_1$，纵轴是最大减少百分比；每条曲线的实线段对应 $p_1/p_2-1\in[0,0.5]$，虚线段对应 $[0.5,1]$，点线段对应 $[1,2]$。结论是：**当试验治疗比标准治疗好不到 50% 时，AR 的最大收益通常不到 1%；即使翻倍，也不到 3%。** 这就是「AR 的伦理收益有限」的定量版本。

### 交互演示：非应答者减少的上限

下图按式 (7.12) 计算不同 $p_2$ 与 $K$ 下的最大减少百分比。实线/虚线/点线分别对应 $p_1$ 比 $p_2$ 高 0–50%、50–100%、100–200%。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 7.4　AR 相对 K:1 固定随机化的无应答者最大减少</p>
    <p class="viz-sub">纵轴为式 (7.12) 的百分比；$K=1$ 即 1:1 固定随机化。曲线按 $p_1/p_2-1$ 分段：实线 0–50%，虚线 50–100%，点线 100–200%。这是公式计算，不是模拟。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="s7-nr-p2">标准治疗应答率 $p_2$</label>
        <select id="s7-nr-p2">
          <option value="0.1">0.1</option>
          <option value="0.2">0.2</option>
          <option value="0.3" selected>0.3</option>
          <option value="0.4">0.4</option>
          <option value="0.5">0.5</option>
          <option value="0.6">0.6</option>
        </select>
      </div>
      <div class="ctl">
        <label for="s7-nr-k">固定分配比 $K:1$</label>
        <select id="s7-nr-k">
          <option value="1" selected>1:1</option>
          <option value="2">2:1</option>
          <option value="3">3:1</option>
        </select>
      </div>
    </div>
    <div id="fig74"></div>
    <div class="viz-readout" id="readout74"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>0–50% 提高（实线）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>50–100%（虚线）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>100–200%（点线）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig74");
    if (!host || !window.Clinical) return;
    var C = window.Clinical;
    var p2El = document.getElementById("s7-nr-p2");
    var kEl = document.getElementById("s7-nr-k");

    function red(p1, p2, K) {
      if (Math.abs(p1 - p2) < 1e-12) return 0;
      var a = Math.sqrt(p1) * (1 - p1) + Math.sqrt(p2) * (1 - p2);
      var den = (p1 * (1 - p1) + K * p2 * (1 - p2)) *
                (K * (1 - p1) + 1 - p2);
      return 1 - K * a * a / den;
    }

    function draw() {
      var p2 = +p2El.value, K = +kEl.value;
      var hi = Math.min(1, 3 * p2);
      var segs = [
        { lo: p2, hi: Math.min(1.5 * p2, hi), color: "var(--series-1)", dash: null },
        { lo: Math.min(1.5 * p2, hi), hi: Math.min(2 * p2, hi), color: "var(--series-2)", dash: "6 4" },
        { lo: Math.min(2 * p2, hi), hi: hi, color: "var(--series-3)", dash: "2 4" }
      ];
      var all = [];
      segs.forEach(function (s) {
        if (s.hi <= s.lo + 1e-9) { s.pts = []; return; }
        s.pts = [];
        for (var i = 0; i <= 60; i++) {
          var x = s.lo + (s.hi - s.lo) * i / 60;
          var y = red(x, p2, K);
          s.pts.push([x, y]);
          all.push(y);
        }
      });
      var ymax = Math.max(0.01, Math.min(1, 1.25 * Math.max.apply(null, all)));

      host.innerHTML = "";
      var chart = new C.Chart(host, {
        height: 300,
        xLabel: "试验治疗应答率 p₁",
        yLabel: "无应答者最大减少",
        xDomain: [p2, hi],
        yDomain: [0, ymax],
        xTicks: 5,
        yTicks: 5,
        yFormat: function (v) { return (100 * v).toFixed(1) + "%"; }
      });
      chart.setScales([p2, hi], [0, ymax]).axes();
      chart.hline(0, { color: "var(--line-strong)", dash: "4 4" });
      segs.forEach(function (s) {
        if (s.pts.length > 1) {
          chart.line(s.pts, { color: s.color, width: 2.4, dash: s.dash });
        }
      });

      function pct(x) {
        var v = red(x, p2, K);
        return (100 * v).toFixed(2) + "%";
      }
      var probes = [p2, 1.5 * p2, 2 * p2, Math.min(3 * p2, 1)];
      var uniq = [];
      probes.forEach(function (x) {
        if (x <= hi + 1e-9 && !uniq.some(function (u) { return Math.abs(u - x) < 1e-9; })) uniq.push(x);
      });
      document.getElementById("readout74").textContent =
        "p₂ = " + p2.toFixed(2) + "，K = " + K + "：" +
        uniq.map(function (x) {
          return "p₁=" + x.toFixed(2) + " → " + pct(x);
        }).join("；") +
        "。收益随 p₁ 增大而上升，但绝对幅度通常只有百分之几。";
    }

    p2El.addEventListener("change", draw);
    kEl.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：

- 曲线的纵轴是百分比，不是人数；1% 的减少意味着每 100 名无应答者少 1 名，实际试验中可能只有个位数。
- $p_2$ 越大，可减少的绝对空间越小；$p_2=0.6$ 时曲线几乎贴地。
- $K$ 越大（固定分配越偏向试验组），FR 本身已经把更多患者放到试验组，AR 相对它的增量越小。
- 实线段（提高 ≤50%）是最常见的临床情形，收益通常不到 1%；这正是 Korn–Freidlin 与 Berry 争论的经验基础。

### 7.13.4 患者总体与设计选择

**患者总体**（patient horizon）包括两部分：当前试验中的患者，以及试验结束后将接受更好治疗的未来患者（Bather, 1981, 1985; Berry and Eick, 1995）。两部分应同等权衡：

- 若疾病常见、患者总体很大，尽快得出结论能让大量未来患者受益；此时 ER 的效能优势更重要。
- 若疾病罕见（如某些癌症），试验本身可能覆盖了患者总体中相当大的一部分；此时 AR 让当前患者更多接受较好治疗的价值上升。

此外，**应答延迟**会削弱 AR：若终点要等很久，实时分配不可行，AR 的伦理优势也就无从兑现。**提前停止**（优效/无效）是自适应设计的另一项特征；ER 加提前停止往往能更干净地分离治疗效应，也可能比 AR 更高效。

**结论**：没有普适的「更好」设计。选择取决于：

| 因素 | 更倾向 FR/ER | 更倾向 AR |
|---|---|---|
| 终点延迟 | 长 | 短或可建模为 TTE |
| 疾病常见度 | 常见，患者总体大 | 罕见，试验覆盖大部分患者 |
| 臂数 | 2 臂 | 多臂、多剂量 |
| 协变量/时间趋势 | 风险高 | 可分层/建模控制 |
| 推断与监管 | 需要标准方法 | 能接受随机化检验/贝叶斯推断 |
| 伦理压力 | 均势可接受 | 患者强烈偏好新药 |

**作者观点**：原书对 AR 持「有条件支持」的态度——它在个体伦理上有吸引力，在特定场景（多臂、罕见病、延迟结局可建模）有价值；但它不是默认选项，更不能替代随机化、盲法与预先指定的分析。**领域共识**：无论选哪种设计，分配机制必须在试验开始前写进方案，分配隐藏必须到位，主要分析必须与设计匹配；否则「自适应」只会增加偏倚，而不会增加伦理。

---

## 案例：续接表 7.1 的 10 位患者

这个案例把 7.5 节的最小化法完整走一遍。起点是表 7.1 的 40 位患者；接下来 10 位患者的因素水平如下（**教学构造，非原书数据**），预设 $p_{(1)}=0.75$。为可复现，随机数种子固定为 20260701。

| 序号 | 性别 | 种族 | 分期 | $G_A$ | $G_B$ | $P(A)$ | 实际分配 |
|---:|:---:|:---:|:---:|---:|---:|---:|:---:|
| 1 | 男 | 白人 | Ⅰ | 5 | 3 | 0.25 | A |
| 2 | 女 | 西班牙裔 | Ⅱ | 5 | 11 | 0.75 | A |
| 3 | 男 | 西班牙裔 | Ⅲ | 6 | 4 | 0.25 | B |
| 4 | 女 | 白人 | Ⅱ | 4 | 8 | 0.75 | B |
| 5 | 男 | 白人 | Ⅲ | 3 | 5 | 0.75 | A |
| 6 | 女 | 西班牙裔 | Ⅰ | 6 | 8 | 0.75 | A |
| 7 | 男 | 白人 | Ⅱ | 7 | 7 | 0.50 | A |
| 8 | 女 | 白人 | Ⅲ | 5 | 5 | 0.50 | A |
| 9 | 男 | 西班牙裔 | Ⅰ | 10 | 6 | 0.25 | B |
| 10 | 女 | 白人 | Ⅱ | 5 | 7 | 0.75 | B |

**逐步核对两位患者。**

第 1 位是白人男性、Ⅰ 期。起点：男性 $10:8$，白人 $11:12$，Ⅰ 期 $7:6$。

- 分到 A：$|11-8|+|12-12|+|8-6|=3+0+2=5$；
- 分到 B：$|10-9|+|11-13|+|7-7|=1+2+0=3$。

B 的 $G$ 更小，所以 $P(A)=0.25$；但随机数落在 A，患者仍被分到 A。这不是错误：最小化只改变概率，不取消随机性。也正因如此，分配才不可完全预测。

第 1 位分到 A 后，男性变为 $11:8$，白人变为 $12:12$，Ⅰ 期变为 $8:6$。第 2 位是西班牙裔女性、Ⅱ 期：

- 分到 A：女性 $|10-13|=3$，西班牙裔 $|9-9|=0$，Ⅱ 期 $|10-12|=2$，合计 $G_A=5$；
- 分到 B：女性 $|9-14|=5$，西班牙裔 $|8-10|=2$，Ⅱ 期 $|9-13|=4$，合计 $G_B=11$。

A 明显更平衡，$P(A)=0.75$；这次随机数落在 A，与概率方向一致。

10 位患者分配完（6 例 A、4 例 B）后，更新表为：

| 因素 | 水平 | 治疗 A | 治疗 B | $g_i$ |
|---|---|---:|---:|---:|
| 性别 | 男 | 13 | 10 | 3 |
| 性别 | 女 | 12 | 15 | 3 |
| 种族 | 白人 | 15 | 14 | 1 |
| 种族 | 西班牙裔 | 10 | 11 | 1 |
| 分期 | Ⅰ | 9 | 7 | 2 |
| 分期 | Ⅱ | 11 | 14 | 3 |
| 分期 | Ⅲ | 5 | 4 | 1 |

注意：每个患者同时计入 3 个因素行，所以 A 列合计 75、B 列合计 75，除以 3 才是患者数：**A 组 25 例、B 组 25 例**。起点是 19:21，10 位患者中 6 例分到 A、4 例分到 B，最终恰好 25:25。这是最小化「拉回平衡」的直观效果。

但**因素水平的平衡不是完全的**：男性 $13:10$（差 3）、Ⅱ 期 $11:14$（差 3）。最小化只保证「总体上尽量小」，不保证每个水平都相等；样本量越小，残余不平衡越明显。

**这个案例的启示**：

- 最小化的 $G$ 只算新患者所在的水平，不是整表求和；算错这一点，分配概率会完全变样。
- 概率是 0.75 不等于一定分到「更平衡」的组；第 1、4 位患者都「逆概率」分配。随机性正是防止选择偏倚的关键。
- 分配结束后要做**协变量调整分析**；不能因为「用了最小化」就假设各组完全可比。
- 若预后因素很多，先检查是否出现稀疏层；最小化比分层更耐高维，但仍需限制因素个数与水平数。

复现代码见 `code/chapter-07.R` 第 10 节；输出中的分配序列与本表一致。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 7.1　二分类结局的 Neyman 与伦理最优分配</div>
<p>设两组应答率为 $p_1,p_2$，分配比 $r=n_1/n_2$，总样本量 $n$ 固定。由式 (7.2) 出发：(a) 导出 Neyman 分配比；(b) 在固定方差的前提下，导出使期望无应答人数最小的分配比。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 把 $n_1=nr/(1+r)$、$n_2=n/(1+r)$ 代入式 (7.2)：</p>
\[
V=\frac{1+r}{n}\left\{\frac{p_1(1-p_1)}{r}+p_2(1-p_2)\right\}.
\]
<p>固定 $n$ 时，只需最小化花括号。对 $r$ 求导：</p>
\[
-\frac{p_1(1-p_1)}{r^2}+p_2(1-p_2)=0
\quad\Longrightarrow\quad
r_{\mathrm{Neyman}}=\frac{\sqrt{p_1(1-p_1)}}{\sqrt{p_2(1-p_2)}}.
\]
<p><strong>(b)</strong> 目标为 $n_1(1-p_1)+n_2(1-p_2)=\frac{n}{1+r}\{r(1-p_1)+(1-p_2)\}$。由固定 $V$ 解出</p>
\[
n=\frac{1+r}{V}\left\{\frac{p_1(1-p_1)}{r}+p_2(1-p_2)\right\}.
\]
<p>代入目标，常数因子 $1/V$ 不影响最优化，只需最小化</p>
\[
\left\{\frac{p_1(1-p_1)}{r}+p_2(1-p_2)\right\}\{r(1-p_1)+(1-p_2)\}.
\]
<p>对 $r$ 求导并令其为零，交叉项中的 $(1-p_1)(1-p_2)$ 约去，得</p>
\[
r_{\mathrm{opt}}=\frac{\sqrt{p_1}}{\sqrt{p_2}}.
\]
<p>要点：Neyman 用方差 $p(1-p)$ 加权，伦理最优只用应答率本身；当 $p_1+p_2>1$ 时，Neyman 可能把更多患者分到较差组，而伦理最优不会（$p_1>p_2$ 时 $r_{\mathrm{opt}}>1$）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.2　连续型结局的两种最优分配</div>
<p>设 $Y_k\sim\mathrm N(\mu_k,\sigma_k^2)$，$k=1,2$，方差如式 (7.4)。(a) 导出 Neyman 分配比；(b) 若较小的反应更好，导出最小化期望总反应的分配比；(c) 若较大的反应更好，导出最小化 $n_1/\mu_1+n_2/\mu_2$ 的分配比。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $V=\frac{1+r}{n}\{\sigma_1^2/r+\sigma_2^2\}$，对 $r$ 求导得 $r_{\mathrm{Neyman}}=\sigma_1/\sigma_2$。</p>
<p><strong>(b)</strong> 目标 $n_1\mu_1+n_2\mu_2=\frac{n}{1+r}\{r\mu_1+\mu_2\}$。代入固定 $V$ 的 $n$，最小化</p>
\[
\left\{\frac{\sigma_1^2}{r}+\sigma_2^2\right\}\{r\mu_1+\mu_2\}.
\]
<p>求导：$-\sigma_1^2\mu_2/r^2+\sigma_2^2\mu_1=0$，故</p>
\[
r_{\mathrm{opt}}=\frac{\sigma_1}{\sigma_2}\sqrt{\frac{\mu_2}{\mu_1}}.
\]
<p><strong>(c)</strong> 最小化 $\left\{\sigma_1^2/r+\sigma_2^2\right\}\{r/\mu_1+1/\mu_2\}$，求导得</p>
\[
r_{\mathrm{opt}}=\frac{\sigma_1}{\sigma_2}\sqrt{\frac{\mu_1}{\mu_2}}.
\]
<p>注意 (b) 与 (c) 的方向相反；代入具体参数后必须检查「得到更多人」的是不是较好的治疗。若不是，按原书建议改用均衡随机化。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.3　生存终点的 Neyman 与最优分配</div>
<p>在指数生存模型下，设风险率为 $\lambda_1,\lambda_2$，事件观察概率为 $\delta_1,\delta_2$，方差如式 (7.5)。(a) 导出 Neyman 分配比；(b) 导出最小化期望总风险的分配比；(c) 写出最小化时刻 $c$ 前事件数的分配比。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $V=\frac{1+r}{n}\{\lambda_1^2/(r\delta_1)+\lambda_2^2/\delta_2\}$，求导得</p>
\[
r_{\mathrm{Neyman}}=\frac{\lambda_1\sqrt{\delta_2}}{\lambda_2\sqrt{\delta_1}}.
\]
<p><strong>(b)</strong> 目标 $n_1\lambda_1+n_2\lambda_2=\frac{n}{1+r}\{r\lambda_1+\lambda_2\}$。代入固定 $V$ 的 $n$，最小化 $\{\lambda_1^2/(r\delta_1)+\lambda_2^2/\delta_2\}\{r\lambda_1+\lambda_2\}$，求导：</p>
\[
-\frac{\lambda_1^2\lambda_2}{\delta_1 r^2}+\frac{\lambda_2^2\lambda_1}{\delta_2}=0
\quad\Longrightarrow\quad
r_{\mathrm{opt}}=\frac{\sqrt{\lambda_1\delta_2}}{\sqrt{\lambda_2\delta_1}}.
\]
<p><strong>(c)</strong> 把目标换成 $n_1\{1-e^{-\lambda_1 c}\}+n_2\{1-e^{-\lambda_2 c}\}$，同样的推导给出</p>
\[
r_{\mathrm{opt}}=
\frac{\lambda_1\sqrt{\delta_2\{1-e^{-\lambda_2 c}\}}}
{\lambda_2\sqrt{\delta_1\{1-e^{-\lambda_1 c}\}}}.
\]
<p>方向提醒：$\lambda$ 越小生存越好。若 $\lambda_1<\lambda_2$ 且 $\delta_1=\delta_2$，上面三个比例都小于 1，即更多患者被分到风险较高的治疗 2。这不是代数错误，而是「固定方差、最小化总事件」目标的后果；以个体伦理为先时应改用均衡随机或向较好组倾斜的规则。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.4　推导式 (7.12) 的最大减少百分比</div>
<p>设固定设计为 $K:1$，即 $n_1=Kn/(K+1)$、$n_2=n/(K+1)$。检验 $H_0:p_1=p_2$ vs $H_1:p_1>p_2$，单侧水平 $\alpha$、效能 $1-\beta$。请从 FR 的样本量出发，推出式 (7.12)。</p>
<details><summary>展开答案</summary>
<div>
<p>FR 下 $\hat p_1-\hat p_2$ 的方差为</p>
\[
V_{\mathrm{FR}}=\frac{p_1(1-p_1)}{n_1}+\frac{p_2(1-p_2)}{n_2}
=\frac{K+1}{n}\left\{\frac{p_1(1-p_1)}{K}+p_2(1-p_2)\right\}.
\]
<p>令 $V_{\mathrm{FR}}=(z_\alpha+z_\beta)^2/(p_1-p_2)^2$，解出</p>
\[
n_{\mathrm{FR}}=
\frac{(z_\alpha+z_\beta)^2(K+1)
\{p_1(1-p_1)+Kp_2(1-p_2)\}}
{K(p_1-p_2)^2}.
\]
<p>FR 的期望无应答人数为</p>
\[
\frac{n_{\mathrm{FR}}}{K+1}\{K(1-p_1)+(1-p_2)\}
=
\frac{(z_\alpha+z_\beta)^2
\{p_1(1-p_1)+Kp_2(1-p_2)\}\{K(1-p_1)+1-p_2\}}
{K(p_1-p_2)^2}.
\]
<p>AR 的最小期望无应答人数为式 (7.11)：</p>
\[
\frac{(z_\alpha+z_\beta)^2
\{\sqrt{p_1}(1-p_1)+\sqrt{p_2}(1-p_2)\}^2}{(p_1-p_2)^2}.
\]
<p>两者相除，$(z_\alpha+z_\beta)^2/(p_1-p_2)^2$ 约去，得</p>
\[
\frac{n_{\mathrm{AR}}}{n_{\mathrm{FR}}}=
\frac{K\{\sqrt{p_1}(1-p_1)+\sqrt{p_2}(1-p_2)\}^2}
{\{p_1(1-p_1)+Kp_2(1-p_2)\}\{K(1-p_1)+1-p_2\}},
\]
<p>所以 $1-n_{\mathrm{AR}}/n_{\mathrm{FR}}$ 正是式 (7.12)。$K=1$ 时退化为 AR 对 1:1 FR 的比较。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.5　BCD 的三种口径</div>
<p>当前 $n_1=12,n_2=8$。(a) 取 $p=2/3$ 的 BCD，求下一位分到 1 组的概率；(b) 用相对差规则 $p=\frac12(1-\Delta/n)$，求该概率；(c) 用可调节 BCD、$\gamma=2$，求该概率。比较三者的拉回力度。</p>
<details><summary>展开答案</summary>
<div>
<p>$\Delta=12-8=4$，$n=20$。</p>
<p><strong>(a)</strong> $n_1>n_2$，所以 $P(\text{1 组})=1-p=1/3\approx0.333$。</p>
<p><strong>(b)</strong> $\Delta/n=4/20=0.2$，$P(\text{1 组})=\frac12(1-0.2)=0.4$。</p>
<p><strong>(c)</strong> $\Delta\ge1$，$P(\text{1 组})=1/(|\Delta|^\gamma+1)=1/(4^2+1)=1/17\approx0.059$。</p>
<p>可调节 BCD 的拉回最强，因为它用绝对差 4 而不是比例 0.2；相对差规则认为「20 例中差 4 例」只是轻度失衡，只把概率从 0.5 拉到 0.4。三者没有绝对的对错，取决于你认为「12:8」有多严重；但必须在试验前固定口径，不能看了数据再选。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.6　区组的可预测性</div>
<p>双臂试验、区组长度 4。(a) 列出全部 6 个置换序列；(b) 若研究者知道区组长度并记录了前三位，能否确定第四位？为什么？(c) 若区组长度从 $\{2,4,6,8\}$ 中随机选，是否还能保证每个区组末位可预测？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> AABB、ABAB、ABBA、BBAA、BABA、BAAB。</p>
<p><strong>(b)</strong> 能。每个区组必须恰好 2 个 A、2 个 B；前三位无论怎样排列，都是「2:1」的构成（不可能出现 3:0），所以最后一位必是少的那一个。例如前三位 A、A、B，最后一位必是 B。</p>
<p><strong>(c)</strong> 不能。区组长度未知时，前三位之后可能正好结束（区组 2/4 的边界），也可能还有多位；即使知道「当前区组快结束」，也无法确定长度与最后一位。可变区组降低但不消除可预测性：若长度分布很小（例如只有 2 和 4），仍可通过人数推算部分信息。实际实施还应由独立统计人员生成分配表并做好分配隐藏。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.7　选赢家的目标比例</div>
<p>(a) 若 $p_A=0.7,p_B=0.4$，求确定性 PW 的长期 A 组份额；(b) 若 $p_A=0.4,p_B=0.7$，求 A 组份额；(c) 解释为什么较好的治疗会得到更多患者，但份额不随成功率之差线性增长。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> A 的份额为</p>
\[
\frac{1-p_B}{(1-p_A)+(1-p_B)}
=\frac{0.6}{0.3+0.6}=\frac23\approx0.667.
\]
<p><strong>(b)</strong> $\frac{0.3}{0.6+0.3}=\frac13\approx0.333$。</p>
<p><strong>(c)</strong> PW 的运行长度由**失败率**决定：A 的一段运行平均持续 $1/(1-p_A)$ 位患者，B 为 $1/(1-p_B)$。较好的治疗失败率低，运行更长，所以份额更大。但份额只依赖两个失败率的相对大小，不依赖 $p_A-p_B$ 的绝对差；例如 $p_A=0.7,p_B=0.4$ 与 $p_A=0.5,p_B=0.2$ 的失败率之比相同（0.3:0.6），A 的份额都是 2/3。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.8　弃输家的稳态球数</div>
<p>对 DL 规则，设 $p_A=0.2,p_B=0.4$。(a) 用漂移平衡求稳态球数 $a,b$；(b) 求长期 A 组份额；(c) 解释为什么 $a,b$ 通常只有个位数。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 稳态下迁入与失败弃球平衡：$a=1/(1-p_A)=1/0.8=1.25$，$b=1/(1-p_B)=1/0.6\approx1.667$。</p>
<p><strong>(b)</strong> $a/(a+b)=1.25/2.917\approx0.429$，与目标 $(1-p_B)/[(1-p_A)+(1-p_B)]=0.6/1.4\approx0.429$ 一致。A 较差（0.2 < 0.4），所以份额小于 1/2。</p>
<p><strong>(c)</strong> 因为球数由 $1/(1-p)$ 决定，而 $1-p$ 是失败率；除非失败率极小（$p$ 接近 1），球数都在个位数。球数少意味着比例调整快、波动小，但也意味着某类球可能暂时灭绝（$a=0$），需要迁入球补回。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.9　Neyman 分配的伦理反例</div>
<p>设 $p_1=0.7,p_2=0.8$。(a) 计算 Neyman 分配比；(b) 哪一组得到更多患者？这是否符合「让更多患者接受较好治疗」？(c) 应如何补救？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong></p>
\[
r_{\mathrm{Neyman}}
=\frac{\sqrt{0.7\times0.3}}{\sqrt{0.8\times0.2}}
=\frac{\sqrt{0.21}}{\sqrt{0.16}}
=\frac{0.4583}{0.4}\approx1.146.
\]
<p><strong>(b)</strong> $r>1$，治疗 1 得到更多患者。但治疗 1 的应答率 0.7 低于治疗 2 的 0.8，是较差组。原因是 $p(1-p)$ 在 0.5 附近最大，Neyman 为了降低方差，反而「补偿」了较差组。这不符合个体伦理。</p>
<p><strong>(c)</strong> 按原书建议，一旦 Neyman 把更多患者分到较差组，就改用均衡随机化（1:1），保证较好组至少得到 1/2 的概率；或者改用伦理最优分配 $r=\sqrt{p_1/p_2}<1$，把更多患者分到较好的治疗 2。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.10　贝叶斯 AR 的幂变换</div>
<p>设 $\lambda=\Pr(p_1>p_2\mid D)=0.9$。分别取 $\gamma=0,0.5,2$，计算式 (7.7) 的分配概率 $\pi(\lambda,\gamma)$；并说明 $\lambda=0.5$ 时的情况。</p>
<details><summary>展开答案</summary>
<div>
<p>$\gamma=0$：$\pi=1/2$，退化为 ER。</p>
<p>$\gamma=0.5$：</p>
\[
\pi=\frac{\sqrt{0.9}}{\sqrt{0.9}+\sqrt{0.1}}
=\frac{0.9487}{0.9487+0.3162}\approx0.750.
\]
<p>$\gamma=2$：</p>
\[
\pi=\frac{0.9^2}{0.9^2+0.1^2}
=\frac{0.81}{0.82}\approx0.988.
\]
<p>$\gamma$ 越大，越把概率推向 1 组。若 $\lambda=0.5$，分子分母都是 $0.5^\gamma$，$\pi=0.5$，与 $\gamma$ 无关——两种治疗看起来一样时，任何幂变换都不应打破均衡。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.11　固定参考的下界</div>
<p>三臂试验，固定参考取第 1 组，$\lambda_1=0.5$，$\lambda_2,\lambda_3\le1$，$\gamma=1$。(a) 证明 $\pi_1\ge1/5$；(b) 若 $p_1=0,p_2=p_3=1$，求 $\pi_1$；(c) 这个下界对伦理和效能各意味着什么？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> $\pi_1=0.5/(0.5+\lambda_2+\lambda_3)\ge0.5/(0.5+1+1)=0.5/2.5=1/5$。</p>
<p><strong>(b)</strong> 若 $p_1=0,p_2=p_3=1$，则 $\lambda_2=\lambda_3=1$，$\pi_1=0.5/(0.5+1+1)=0.2$；第 1 组仍得到 20% 的患者。</p>
<p><strong>(c)</strong> 伦理上，这个下界保证「再差的治疗也有人用」，避免完全放弃某一臂；但也意味着较差组会持续获得患者，个体伦理上不理想。效能上，下界保留了每组的信息，避免某臂人数过少导致无法比较；但若某臂明显无效，继续分配就是浪费。两臂时下界是 1/3，更明显。改进方向是移动参考：它不设固定下界，能把无效组压到 4%–5%（表 7.3 情形 7、8）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.12　非应答者减少的读法</div>
<p>取 $p_2=0.3$、$K=1$。(a) 用式 (7.12) 计算 $p_1=0.45$ 与 $p_1=0.6$ 的最大减少百分比；(b) 对 $p_1=0.6$，1:1 FR 约需 66 例；对 $p_1=0.45$，约需 267 例。分别估算 AR 能省多少无应答者。(c) 为什么 $p_2=0.5,p_1=1.0$ 时减少为 0？</p>
<details><summary>展开答案</summary>
<div>
<p><strong>(a)</strong> 由式 (7.12)（本次 R 脚本已核对）：$p_1=0.45$ 时约 **1.02%**；$p_1=0.6$ 时约 **2.91%**。</p>
<p><strong>(b)</strong> $p_1=0.6$：66 例、1:1 时每组 33 例，FR 无应答者约 $33\times0.4+33\times0.7=13.2+23.1=36.3$；减少 2.91% 约 **1.06 人**。</p>
<p>$p_1=0.45$：267 例、每组约 133.5 例，FR 无应答者约 $133.5\times0.55+133.5\times0.7=73.4+93.5=166.9$；减少 1.02% 约 **1.70 人**。</p>
<p>百分比更小的情形反而省下更多绝对人数，因为试验本身更大。这提醒我们：读「减少百分比」时要同时看基数；1% 的收益在 1000 例的试验里可能是 5 个人，在 60 例的试验里可能不到 1 个人。</p>
<p><strong>(c)</strong> $p_2=0.5$（标准组一半无应答）、$p_1=1.0$（试验组无人无应答）时，AR 已经把能救的人都救了；FR 下试验组的无应答者为 0，标准组的无应答者无法通过「多分人到试验组」进一步减少，公式给出 0。这是天花板效应，不是公式失效。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.13　标签不变性</div>
<p>表 7.3 中情形 1 为 $(0.1,0.2,0.3)$，情形 3 为 $(0.3,0.1,0.2)$，两者只是治疗标签置换。比较固定参考与移动参考给「最优组」的人数，并解释为什么移动参考更稳健。</p>
<details><summary>展开答案</summary>
<div>
<p>情形 1 的最优组是第 3 组（0.3），情形 3 的最优组是第 1 组（0.3）。固定参考给最优组的人数分别为 **40.6** 与 **61.1**，相差 20.5 人；移动参考分别为 **58.5** 与 **58.4**，几乎相同。</p>
<p>固定参考以第 1 组为参照，$\lambda_1=0.5$ 给第 1 组设了下界；当最优组恰好是第 1 组时，这个下界与「最优」重合，分配更集中；当最优组是第 3 组时，第 1 组仍占着一块概率，稀释了最优组。移动参考不预设参照组，而是拿当前比较集的平均值作参照，再把已分配的组移除；因此结果只依赖应答率的多重集，不依赖标签。把情形 3 的组名按 $(1,2,3)\to(3,1,2)$ 置换，移动参考的曲线与情形 1 基本重合。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.14　延迟结局下的设计批评</div>
<p>某试验的主要终点是 6 个月无进展生存，团队计划用二元「是否响应」做实时 AR。请指出至少三个问题，并给出替代方案。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>问题一：无法实时分配。</strong> 6 个月后才能知道响应，新患者入组时前一位的结局还未知；要么等待（不伦理），要么用不完整数据估计（偏倚）。</p>
<p><strong>问题二：信息性缺失。</strong> 能观察到结局的患者往往是早期入组、病情较轻或随访更完整的人；只用这部分人更新分配，会把「时间趋势」误当成「治疗效应」。</p>
<p><strong>问题三：推断不标准。</strong> 分配概率依赖历史结局，常规固定样本检验不再有效；若分析时忽略适应过程，Ⅰ 类错误可能失控。</p>
<p><strong>替代方案：</strong> (1) 把疗效建模为事件发生时间，用 Cox/Weibull + 删失，按 7.12 的框架做 AR；(2) 若延迟过长或模型不可信，改用固定随机化 + 分组序贯/期中分析，等终点成熟后比较；(3) 若仍要 AR，预先指定分配算法、分析模型与敏感性分析，并用模拟校准 Ⅰ 类错误与效能。</p>
</div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 自适应随机化 | adaptive randomization (AR) | 分配概率随试验进展变化 |
| 个体伦理 | individual ethics | 让当前患者接受较好治疗 |
| 群体伦理 | collective ethics | 尽快得出可靠结论，惠及未来患者 |
| 均势 | equipoise | 对哪种治疗更好存在真正不确定性 |
| 简单随机化 | simple randomization | 固定概率，独立分配 |
| 置换区组随机化 | permuted block randomization | 区组内置换，区组末平衡 |
| 分层随机化 | stratified randomization | 按预后因素分层，层内随机 |
| 协变量自适应 | covariate-adaptive | 按基线协变量平衡分配 |
| 结局自适应 | outcome-adaptive | 按已有结局倾斜分配 |
| 最小化 | minimization | 按总不平衡度 $G$ 分配 |
| 不平衡度 | imbalance measure | 因素水平上各组人数差 |
| 有偏硬币设计 | biased coin design (BCD) | 按人数失衡拉回平衡 |
| 相对差 | relative difference | $\Delta/n$ |
| 可调节 BCD | adjustable BCD | 拉回力度随绝对差增长 |
| 选赢家 | play-the-winner (PW) | 成功则继续，失败则换组 |
| 瓮模型 | urn model | 用球数表示分配倾向 |
| 迁入球 | immigration ball | 防止治疗球灭绝 |
| 弃输家 | drop-the-loser (DL) | 失败弃球，成功保留 |
| Neyman 分配 | Neyman allocation | 最小化方差/最大化效能 |
| 伦理最优分配 | ethical optimal allocation | 固定方差下最小化无应答者 |
| 无应答者 | nonresponder | 治疗失败或无效的患者 |
| 双重自适应 BCD | doubly adaptive BCD | 同时适应当前比例与目标比例 |
| 贝叶斯自适应随机化 | Bayesian adaptive randomization | 用后验概率驱动分配 |
| 固定参考 | fixed reference | 与常数或固定组比较 |
| 移动参考 | moving reference | 与剩余组均值比较，逐组移除 |
| 后验概率 | posterior probability | $\Pr(p_k>p_j\mid D)$ |
| 幂变换 | power transformation | $\pi=\lambda^\gamma/[\lambda^\gamma+(1-\lambda)^\gamma]$ |
| 获益—风险比 | benefit-risk ratio | $p_E/p_T$ |
| 脆弱性/随机效应 | frailty / random effect | 个体层面的未观测异质性 |
| probit 模型 | probit model | 用正态潜在变量建模二元毒性 |
| 患者总体 | patient horizon | 试验内 + 试验外未来患者 |
| 选择偏倚 | selection bias | 分配可预测导致的人为挑选 |
| 分配隐藏 | allocation concealment | 入组前隐藏下一位分配 |
| 时间趋势 | time trend | 入组时间与预后相关 |
| 随机化检验 | randomization test | 基于分配机制的检验 |
| 簇随机化 | cluster randomization | 以家庭/诊所/社区为分配单位 |

---

## 易错点

- **把「随机」当成「平衡」。** 简单随机只保证期望平衡；$n=100$ 时约 5.7% 的试验会出现至少 10 例的组间差。要平衡就用区组、分层或最小化。
- **区组长度泄露。** 知道区组长度 + 记录前几位 = 最后一位可预测；必须用可变区组并做分配隐藏。
- **分层因素越多越好。** 层数按 $2^k$ 增长，5 个二分类因素、100 例时约 4.2% 的层是空的；稀疏层反而制造不平衡。
- **最小化的 $G$ 对整表求和。** 书中的 $G$ 只算新患者所在的因素水平；对整表求和会得到 11/13 而不是 5/7，分配概率随之改变。
- **用了最小化就不做协变量调整。** 最小化只让基线更相似，不保证模型正确；分析时应预先指定协变量调整，并用随机化检验/BOOTSTRAP 核对。
- **BCD 的 $p$ 与相对差混淆。** BCD 的 $p$ 是「少数派概率」；相对差规则是 $\frac12(1-\Delta/n)$；可调节 BCD 用绝对差 $|\Delta|^\gamma$。三者不可混用。
- **把 PW 的「赢家」当成人数多的组。** PW 的赢家是「前一位有应答的治疗」，不是累计人数多的组。
- **DL 成功时加球。** DL 成功时只是把球放回（球数不变），失败时才弃球；成功加球会变成 PW，且球数无界增长。
- **PW 目标比例写反。** 目标是 $(1-p_B)/(1-p_A)$（A:B），A 的份额是 $(1-p_B)/[(1-p_A)+(1-p_B)]$；不要写成 $p_B/p_A$。
- **Neyman 分配总是伦理的。** 当 $p_1+p_2>1$ 时，Neyman 可能把更多患者分到较差组；必须检查方向。
- **把「最优分配」当成「伦理最优」。** Neyman 最小化方差，伦理最优最小化无应答者；两者的目标不同。
- **贝叶斯 AR 只用点估计。** 早期后验重叠时，$\hat p_1>\hat p_2$ 不能支撑大幅倾斜；要用后验概率或幂变换纳入不确定性。
- **固定参考的 $p_0$ 可以随便选。** $p_0$ 选得不好会让多个 $\lambda_k$ 同时接近 0 或 1，无法区分；以第 1 组为参考还会给较差组设下界。
- **忽略标签敏感性。** 固定参考（以某一组为参照）在治疗标签置换下会改变分配；移动参考才是标签不变的。
- **$\gamma_n$ 写成 $\sqrt{n/N}$。** 原书是 $\gamma_n=n/(2N)$，线性；早期更保守，结束时为 0.5。
- **AR 用于延迟结局却不建模。** 等待结局不伦理，只用已观察数据会偏倚；应把疗效建模为 TTE 并处理删失。
- **用单次模拟对照表 7.3。** 表 7.3 是 1000 次平均；单次试验的读数可能差很多。
- **AR 之后用普通固定样本 $t$ 检验。** 分配概率依赖历史数据，推断需要随机化检验、加权似然或贝叶斯方法；至少要做敏感性分析。
- **把 7.12 的 $\lambda_k$ 当成风险率。** 那里的 $\lambda_k=p_{E,k}/p_{T,k}$ 是获益—风险比；风险率在 7.9.3 和 7.12.1 另有用到。

---

## 原书问题记录

| 位置 | 问题 | 本讲处理 |
|---|---|---|
| §7.9.2，印刷页 236 | 文中说 $\mu_1=0.1,\mu_2=0.2,\sigma_1=\sigma_2=1$ 时「可能把更多患者分配给较差的治疗」，但按同页公式 $r_{\mathrm{opt}}=(\sigma_1/\sigma_2)\sqrt{\mu_2/\mu_1}=\sqrt2>1$，更多患者分到治疗 1（均值 0.1，较小较好），与该句结论相反。 | 保留公式，指出例子与公式不一致；另用 $\sigma_1=1,\sigma_2=2$ 的例子展示「更多分到较差组」确实可能发生。 |
| §7.9.2，印刷页 236 | 「较大的反应更好」时最小化 $n_1/\mu_1+n_2/\mu_2$，这个目标函数不是「总反应」，其实际含义（为什么用倒数）未解释。 | 按原书公式转述，并标注这是需要读者自行核对的目标函数，不把它等同于「最大化总反应」。 |
| §7.11.1，印刷页 241 | 正文写「$0\le\gamma\le1$」，随后又讨论 $\gamma>1$，并说「此时 $\gamma>1$」；前后矛盾。 | 按公式取 $\gamma\ge0$，指出正文范围与表 7.3（$\gamma=2$）不一致。 |
| 表 7.3，印刷页 244 | 固定参考列未说明参考是常数 $p_0$ 还是某一组、$\gamma$ 取多少、后验抽多少样本；移动参考列同样未说明 $\gamma$ 与抽样次数。 | 复算时固定参考取第 1 组、$\gamma=1$，移动参考取 $\gamma=2$、每次 60 个后验样本；在复现记录中说明差异。 |
| §7.11.2，印刷页 242 | 以第 1 组为参考时，$\lambda_1=0.5$ 给第 1 组设了下界（三臂至少 20%，两臂至少 1/3），但正文没有把这个下界与「固定参考的严重局限」明确连起来。 | 补充下界推导与数值例子，说明它是固定参考的结构性缺陷。 |
| §7.12，印刷页 247–249 | 符号 $\lambda$ 同时表示风险率（7.9.3、7.12.1）与获益—风险比（7.12.3），容易混淆。 | 在 7.12.3 明确称 $\lambda_k=p_{E,k}/p_{T,k}$ 为「获益—风险比」，风险率用 $\lambda(t)$ 或 $\lambda_k$ 并注明上下文。 |
| 表 7.1，印刷页 229 | 表中的 $G$ 只对「新患者所在的因素水平」求和，但正文没有用一句话点明；读者容易对整表求和得到 11/13。 | 在 7.5.1 与 7.5.2 用加粗提示「只看当前患者的水平」，并给出整表求和的对照 12。 |
| 译本页眉，全章 | 译本页眉「原书第 235–264 页」是 PDF 物理页，不是印刷页；本章偏移 +12。 | 本讲引用一律用印刷页（223–252），并在开头说明换算。 |

---

## 复现记录

### 环境与方法

| 项目 | 内容 |
|---|---|
| 日期 | 2026-11-06 |
| R 版本 | R version 4.6.0 (2026-04-24) |
| 平台 | macOS（darwin 27.0.0），zsh |
| 脚本 | `code/chapter-07.R` |
| 依赖 | 仅 base R；未使用 `mvtnorm`、`gsDesign`、`pwr` 等包 |
| 运行命令 | `Rscript code/chapter-07.R` |
| 运行时长 | **15.021 s**（脚本自报，含 8 情形 × 2 参考 × 200 次模拟） |
| 随机种子 | 顶部 `set.seed(20260701)`；各模拟函数内部另设种子 |

### 复现结果

| 项目 | 原书 | 本次运行 | 结论 |
|---|---|---|---|
| 表 7.1：分到 A/B 的 $G$ | 5 / 7 | 5 / 7 | 一致 |
| 表 7.1：整表求和 $G$ | 未给出 | 12 | 用于对照，确认书中只算患者水平 |
| 表 7.2：10 例序列 | A,A,A,B,B,B,B,A,A,B | 同左 | 一致 |
| PW 目标份额（$p_A=.4,p_B=.6$） | 0.400 | 模拟 0.404 | 一致（20,000 例） |
| PW 目标份额（$p_A=.3,p_B=.5$） | 0.417 | 模拟 0.418 | 一致 |
| DL 份额（$p_A=.4,p_B=.6$） | 0.400 | 0.400 | 一致；稳态球数 A=1,B=5 |
| DL 份额（$p_A=.3,p_B=.5$） | 0.417 | 0.414 | 一致；稳态球数 A=0,B=2 |
| 二分类 Neyman（$p_1=.4,p_2=.3$） | 未给数值 | 1.069 | 公式复算 |
| 二分类伦理最优 | 未给数值 | 1.155 | 公式复算 |
| 连续 Neyman（$\sigma_1=1,\sigma_2=2$） | 未给数值 | 0.5 | 公式复算 |
| 连续最优（$\mu_1=.1,\mu_2=.2$） | 未给数值 | 0.707 | 公式复算 |
| 生存 Neyman（$\lambda_1=.1,\lambda_2=.2$） | 未给数值 | 0.5 | 公式复算 |
| 生存最优 | 未给数值 | 0.707 | 公式复算 |
| 时间 $c$ 最优（$c=1$） | 未给数值 | 0.69 | 公式复算 |
| 双重自适应 $g(.3,.6,2)$ | 未给数值 | 0.948 | 公式复算 |
| 双重自适应 $g(.8,.6,2)$ | 未给数值 | 0.174 | 公式复算 |
| 表 7.3 固定参考 | 8 行 | 近似（多数差 1–6 人，情形 2/3 差 5–7 人） | 方向与量级一致，未逐点复现 |
| 表 7.3 移动参考 | 8 行 | 近似（最优组多 2–5 人） | 定性结论稳健，数值略更极端 |
| 非应答者减少（$p_1=1.5p_2$） | 约 1% | 1.02% | 一致 |
| 非应答者减少（$p_1=2p_2$） | 不到 3% | 2.91% | 一致 |
| 疗效—毒性（A/B） | 图 7.6 为示意 | $\pi_A=0.703$，$\pi_B=0.297$ | 教学构造，非原书数值 |

### 原始输出摘录

```
== 表 7.1：最小化 ==
Total G = 12
Assign to A: G = 5 ; assign to B: G = 7
Therefore P(A)=0.75, P(B)=0.25

== 7.8 弃输家：瓮模型 ==
pA=0.5, pB=0.5 -> A share = 0.497 (target 0.500); final balls A=5 B=5
pA=0.4, pB=0.6 -> A share = 0.400 (target 0.400); final balls A=1 B=5
pA=0.3, pB=0.5 -> A share = 0.414 (target 0.417); final balls A=0 B=2

== 7.11 贝叶斯 AR：表 7.3 的八种情形 ==
Sc  p1/p2/p3       fixed(arm1 ref, g=1)   moving(g=2)
1   0.10/0.20/0.30    26.0  33.1  40.9    12.1  25.0  63.0
2   0.20/0.10/0.30    34.8  21.4  43.8    27.9  10.9  61.1
3   0.30/0.10/0.20    54.5  17.3  28.2    60.5  13.6  26.0
4   0.10/0.30/0.60    22.6  34.3  43.1     4.5   9.4  86.0
5   0.30/0.60/0.10    31.6  54.1  14.3    10.9  84.9   4.3
6   0.60/0.30/0.10    77.8  14.7   7.4    85.6   9.8   4.6
7   0.01/0.40/0.60    21.5  38.0  40.4     3.2  15.7  81.0
8   0.01/0.01/0.50    26.4  25.2  48.4     4.6   4.3  91.0

Runtime: 15.021 s
```

### 未复现与差异

- **表 7.3 固定参考列**：书中未说明参考组、$\gamma$ 与后验抽样次数。本次以第 1 组为参考、$\gamma=1$、每次 60 个后验样本、200 次模拟；多数格子差 1–6 人，情形 2、3 的第 1 组偏低 5–7 人。**不能宣称逐点复现**。
- **表 7.3 移动参考列**：书中数值比本次更保守（最优组少 2–5 人）。可能原因：书中 $\gamma$ 更小、后验抽样更多、或 1000 次模拟的平均更稳定。定性结论（移动参考更集中、对标签不变、无效组被压低）稳健。
- **疗效—毒性数值**：原书图 7.6 只给示意曲线，没有给出 $\alpha,\eta,p_T$ 的具体数值；本讲的 A/B 参数是为教学构造的，不能与原书数字逐点对照。
- **BCD/区组/简单随机的模拟**：最大失衡的均值随种子与重复次数变化；本讲给出的是 1000/2000 次模拟的平均，不应理解为精确常数。
- **DL 的稳态球数**：单次试验结束时球数会波动（如 A=0,B=2）；本讲给的是稳态近似与一次模拟的结果，不是固定值。

---

## 复习清单

- [ ] 我能用自己的话解释个体伦理与群体伦理的冲突，并各举一个例子。
- [ ] 我能写出四类随机化的定义、平衡性质与主要风险。
- [ ] 我能计算 $n=100$、1:1 时 $P(|N_A-N_B|\ge10)$，并解释 5.7% 的含义。
- [ ] 我能列出 2 臂、区组 4 的全部 6 个序列，并说明最后一位为何可预测。
- [ ] 我能解释可变区组如何降低选择偏倚，以及为什么还需要分配隐藏。
- [ ] 我能计算 $k$ 个二分类因素的分层数，并估算空层概率。
- [ ] 我能用 $g_i$ 与 $G$ 计算下一位患者分到各组的概率，且知道只算患者所在水平。
- [ ] 我能说出最小化后为什么需要协变量调整分析。
- [ ] 我能写出 BCD 的分段概率，并区分绝对差、相对差与可调节 BCD。
- [ ] 我能写出 PW 的规则，并用运行长度推导目标比例 $(1-p_B)/(1-p_A)$。
- [ ] 我能写出随机化 PW 的瓮更新规则，并解释 $\alpha=1,\beta=0$ 的退化。
- [ ] 我能写出 DL 的规则，并用漂移平衡推出稳态球数 $1/(1-p)$。
- [ ] 我能推导二分类的 Neyman 与伦理最优分配比。
- [ ] 我能推导连续型的 Neyman 与两种最优分配比，并检查方向。
- [ ] 我能写出指数生存的 MLE、信息与 Neyman/最优分配比。
- [ ] 我能写出双重自适应 BCD 的 $g(x,\rho)$，并说明 $\gamma$ 的作用。
- [ ] 我能写出贝叶斯 AR 的 $\lambda$、幂变换与 $\gamma_n=n/(2N)$。
- [ ] 我能区分固定参考、以第 1 组为参考、移动参考，并说明各自的缺陷。
- [ ] 我能复述表 7.3 的关键结论：移动参考对标签不变，固定参考对标签敏感。
- [ ] 我能写出疗效—毒性模型的两个似然与 $p_E$ 的定义。
- [ ] 我能用式 (7.12) 计算非应答者减少，并解释「不到 1%/3%」的含义。
- [ ] 我能列出 AR 相对 FR 的三个主要顾虑，并说明各自如何缓解。
- [ ] 我能根据终点延迟、疾病常见度、臂数与伦理压力，为一个具体试验选择 FR 或 AR。

> **下一讲**：[第 8 章　迟发性毒性](08-late-onset-toxicity.html) —— 从「分配谁」转向「何时、给多少」：在迟发性毒性下，如何用剂量爬坡与模型辅助设计控制风险。
