# 第 1 章　缺失数据：导论与统计预备知识

> 原书第 1 章，印刷页 3–22（PDF 物理页 28–47）。作者：Garrett M. Fitzmaurice、Michael G. Kenward、Geert Molenberghs、Geert Verbeke、Anastasios A. Tsiatis。
> 本章记号：观测部分与缺失部分写作 $Y_i^{o}$、$Y_i^{m}$；数据模型参数 $\gamma=(\beta',\alpha')'$，缺失机制参数 $\psi$。后续章节可能改用 $Y_{obs}$、$Y_{mis}$、$\theta$、$\phi$，第 00 讲的统一符号表给出对照。

## 学习目标

读完这一讲，你应该能够：

1. 写出纵向不完全数据的完整记号：$Y_i$、$Y_i^{o}$、$Y_i^{m}$、$R_i$、全数据 $(Y_i,R_i)$，并区分「完整数据」「全数据」「完整病例分析」三个概念。
2. 判断一个缺失模式是单调还是非单调，写出退出指示 $D_i$ 的取值规则。
3. 用条件分布写出 MCAR、MAR、NMAR 的定义式 (1.1)–(1.3)，并说明三者的嵌套关系。
4. 解释 MCAR 下为什么完整病例分析无偏但低效；MAR 下为什么完整病例分析有偏，而基于似然的方法仍可识别。
5. 写出 MAR 下个体似然的分解 (1.4) 与观测数据似然 (1.5)，说清「可忽略」的两个组成部分：MAR 与参数变异独立。
6. 说明为什么 MAR 的效度不能用手头数据针对一般 NMAR 作经验检验。
7. 对比选择模型、模式混合模型、共享参数模型三种分解方式，各写出一个分解式，并指出识别来自哪里。
8. 说出选择模型与模式混合模型在参数解释、计算难度、敏感性分析便利性上的主要优缺点。
9. 用自己的话解释似然/贝叶斯、IPW、多重填补三类方法各自「隐式或显式填补」的含义与所需假定。
10. 写出单调退出下的 IPW 权重 $w_{ij}=\prod_{k=1}^{j}(1-\pi_{ik})$，并说明 $\pi_{ik}$ 的条件。
11. 对一个 $2\times2$ 的联合分布，手算 MCAR、MAR、MNAR 下的 $E[Y_2\mid R=1]$，判断偏倚方向。
12. 解释条件均值填补为什么会压低方差，而多重填补为什么能恢复一部分。

## 先修检查

本讲是全书起点，只需要：

- **条件分布与期望**：会写 $f(A\mid B)$、$E[A\mid B]$，知道全期望公式。
- **似然**：知道参数似然是观测数据的联合密度（或概率）看成参数的函数；不要求会推导 EM。
- **多元正态**：知道分块均值与分块协方差，知道条件均值公式 $\mu^{m}+\Sigma^{mo}(\Sigma^{o})^{-1}(y^{o}-\mu^{o})$。第 5 章会系统使用。
- **回归**：线性回归、logistic 回归的基本写法。第 8–9 章的 GEE 与 IPW 需要时再补。

如果多元正态条件均值公式不熟，先接受本讲的用法，第 5 章会重新推导。本讲不要求测度论；所有积分都理解为对离散分量求和或对连续分量积分。

---

## 1.1 缺失数据为什么使分析变复杂

### 1.1.1 损失信息与引入偏倚是两件事

缺失数据首先损失信息：样本量变小，估计的精度下降。这部分后果是「可预期」的，且与缺失比例有关。更麻烦的是第二件事：缺失可能引入偏倚。如果被观测到的个体与未被观测到的个体在结局上系统不同，那么任何只使用观测数据的简单统计量——均值、方差、回归系数——都可能偏离目标。

原书在第 3 页把关键问题说得很直白：**缺失的原因是否与兴趣结局相关**。与结局无关时，缺失的影响相对温和；与结局相关时，就必须小心。注意这里的「相关」不是指样本中的偶然相关，而是指产生缺失的随机机制是否以结局为条件。

### 1.1.2 为什么以纵向研究为背景

原书把记号放在纵向研究里，理由有三：

1. 纵向研究里缺失是常态：受试者错过某次随访、退出、死亡、搬迁，都会造成缺失。
2. 纵向缺失模式丰富：可能只在中间某次缺失（间断缺失），也可能从某次起全部缺失（退出/dropout/attrition）。
3. 方法学文献大量集中在纵向设计：本书第 2–20 章的大部分模型都以重复测量为载体。

横断面数据是纵向数据的特例（$n_i=1$），所以本章的记号可以直接退化使用。反过来，把横断面方法直接搬到纵向数据，常常忽略个体内相关，这是第 6、14 章的主题。

### 1.1.3 「非平衡」与「不完全」

纵向数据在时间上非平衡，可能只是因为设计如此：不同个体在不同时点被测量，测量次数也不同。原书强调，要把这种**设计性非平衡**与**不完全**区分开。不完全（incomplete）特指「计划实施的测量没有获得」。这个区分很重要：设计性非平衡不必然产生偏倚，而计划内测量的缺失才需要我们建模。

---

## 1.2 记号与术语

### 1.2.1 完整数据、观测数据与缺失数据

对第 $i$ 个个体（$i=1,\ldots,N$），计划在 $n_i$ 个时点测量结局，记

$$
Y_i=(Y_{i1},\ldots,Y_{in_i})',
\qquad
X_i\ \text{为}\ n_i\times p\ \text{协变量矩阵}.
$$

$Y_i$ 称为**完整数据**（complete data）：它是「如果没有缺失，本应记录下来的那个向量」，是一个假想对象。与之对应的还有**局外协变量** $W_i$（$n_i\times r$），例如能够预测缺失的辅助变量。本书除非特别说明，假定协变量 $X_i$ 完全观测；协变量缺失是另一类问题，处理思路类似但记号更繁。

令 $R_i=(R_{i1},\ldots,R_{in_i})'$ 为**应答示性变量**：

$$
R_{ij}=
\begin{cases}
1, & Y_{ij}\ \text{被观测},\\
0, & Y_{ij}\ \text{缺失}.
\end{cases}
$$

由 $R_i$ 把 $Y_i$ 分成两块：

$$
Y_i^{o}=\{Y_{ij}:R_{ij}=1\},\qquad
Y_i^{m}=\{Y_{ij}:R_{ij}=0\}.
$$

分别称为**观测数据**与**缺失数据**。注意这个划分因人而异，而且 $Y_i^{o}$ 中的分量不一定都比 $Y_i^{m}$ 早：一个人可能第 2 次缺失、第 3 次又回来，于是 $Y_i^{o}$ 同时包含第 1、3 次，$Y_i^{m}$ 只含第 2 次。

$(Y_i,R_i)$ 合称**全数据**（full data）。除 $R_i$ 全为 1 的情形外，全数据从不被联合观测到——我们永远看不到 $Y_i^{m}$。

**三个容易混淆的词**：

| 术语 | 含义 | 是否可观测 |
|---|---|---|
| 完整数据（complete data） | 若无缺失本应得到的 $Y_i$ | 否，假想 |
| 全数据（full data） | $(Y_i,R_i)$ | $R_i$ 可观测，$Y_i$ 部分不可观测 |
| 完整病例分析（complete-case analysis） | 只保留所有分量都观测到的个体 | 是，但是有偏样本（MAR 下） |

原书第 6 页特别提醒不要把「完成者/完整病例」与「完整数据」混为一谈。前者是分析样本，后者是假想总体。

### 1.2.2 单调缺失与退出

**单调缺失**：存在测量时点的一个排列，使得在该排列下，若某个较晚的测量被观测到，则所有较早的测量也被观测到。直观地说，一旦缺失，后面全缺；不会「缺了又回来」。

**退出**（dropout/attrition）产生单调缺失。此时可以用一个标量 $D_i$ 代替整个向量 $R_i$：

$$
D_i=k
\quad\text{若第 }i\text{ 个个体在第 }(k-1)\text{ 与第 }k\text{ 次测量之间退出},
$$

完整序列记 $D_i=n_i+1$。于是 $D_i$ 表示「观测到的序列长度加 1」。例如 $n_i=3$：$D_i=2$ 表示只有第 1 次观测；$D_i=3$ 表示前两次观测；$D_i=4$ 表示三次都观测。

不是退出的缺失模式都叫**非单调缺失**（间断缺失）。非单调缺失下，$R_i$ 不能压缩成一个标量，权重与似然都更复杂；第 8 章会看到，非单调情形下「随机粗化」（CAR）假定本身都难以解释。

### 1.2.3 全数据密度与观测数据似然

当缺失由某个随机机制产生，全数据的密度可以写成

$$
f(Y_i,R_i\mid X_i,\gamma,\psi),
$$

其中 $\gamma$ 刻画给定 $X_i$ 时 $Y_i$ 的模型，$\psi$ 刻画 $R_i$ 的模型。通常再分解 $\gamma=(\beta',\alpha')'$：$\beta$ 把 $Y_i$ 的均值与 $X_i$ 联系起来，$\alpha$ 汇集个体内关联参数（协方差、方差分量等）。多数应用的科学兴趣在 $\beta$。

基于似然的推断使用**观测数据似然**：把缺失部分积分掉，

$$
L(\gamma,\psi)=\prod_{i=1}^{N}\int f(Y_i,R_i\mid X_i,\gamma,\psi)\,dY_i^{m}.
$$

要让这个积分可算，必须对 $f(Y_i,R_i\mid X_i,\gamma,\psi)$ 设定参数模型。这正是第 2 部分的内容；它也是多重填补的基础（第 4 部分）。而不指定完整联合分布、只指定均值模型与缺失模型的半参数方法，是第 3 部分的内容。

---

## 1.3 缺失数据机制

缺失机制描述「一个应答被观测还是缺失」的概率。形式化地，它规定 $R_i$ 在给定 $Y_i^{o},Y_i^{m},X_i$（以及可能的 $W_i$）下的概率模型。Rubin (1976) 按 $R_i$ 与 $Y_i$ 的关系分出三层：MCAR、MAR、NMAR。这个分类有用，因为**机制的类型决定了哪些分析方法适用**。

### 1.3.1 完全随机缺失（MCAR）

数据称为**完全随机缺失**（missing completely at random, MCAR），若缺失概率既不依赖于「本应得到的具体取值」，也不依赖于已观测的应答集合。按 Little (1995)，本章把 MCAR 限定为

$$
\Pr(R_i\mid Y_i^{o},Y_i^{m},X_i)=\Pr(R_i).
\tag{1.1}
$$

即 $R_i$ 与 $(Y_i^{o},Y_i^{m})$ 都独立（并且不依赖 $X_i$）。

**例子**：轮换面板设计（rotating panel）。个体按设计提供预定次数的测量后退出，测量次数与时点由设计决定，与应答向量无关，因此未观测部分是「按设计缺失」。行政删失（administrative censoring）也常可视为 MCAR：受试者交错入组，研究在某个共同日期终止，谁被删失只取决于入组时间。

**协变量依赖的微妙之处**。若缺失依赖 $X_i$ 但与 $Y_i$ 条件独立，

$$
\Pr(R_i\mid Y_i^{o},Y_i^{m},X_i)=\Pr(R_i\mid X_i),
\tag{1.2}
$$

则 $Y_i$ 与 $R_i$ 在给定 $X_i$ 下条件独立。但若分析只以 $X_i$ 的一个子集为条件，而这个子集漏掉了预测 $R_i$ 的协变量，条件独立就可能不成立。Little (1995) 建议把 MCAR 留给 (1.1)，把 (1.2) 称为**协变量依赖缺失**（covariate-dependent missingness）。这一区分在文献中并未被普遍采纳，但读后续章节时要留意作者用的是哪一种。

**MCAR 的三个含义**（原书第 8 页）：

1. 完成者可视为目标人群的随机样本；任何在无缺失时有效的方法，限制在完成者上仍有效，只是效率降低。
2. 对任何缺失模式的个体，$Y_i^{o}$ 的条件分布与目标人群中相应分量的分布一致。
3. 对任何缺失模式的个体，$Y_i^{m}$ 的分布与完成者中相应分量的分布一致。

因此 MCAR 下，观测数据是完整数据的随机样本；所有可用数据（甚至只用完成者）都能给出矩的有效估计。**MCAR 可以用数据作经验检验**，以 MAR 为备择：比较不同缺失模式下观测应答的分布。但这个检验只在「机制不是 NMAR」这一不可验证假定下才成立——这一点常被忽略。

### 1.3.2 随机缺失（MAR）

数据称为**随机缺失**（missing at random, MAR），若缺失概率依赖于已观测应答的集合，但除此之外与「本应得到的具体缺失取值」无关。等价地，$R_i$ 在给定 $Y_i^{o}$ 下与 $Y_i^{m}$ 条件独立：

$$
\Pr(R_i\mid Y_i^{o},Y_i^{m},X_i)=\Pr(R_i\mid Y_i^{o},X_i).
\tag{1.3}
$$

**例子**：研究方案规定，某受试者的结局一旦超出某个范围就移出研究。此时缺失由研究者控制，只依赖于已观测的 $Y_i^{o}$，属于 MAR。

**MAR 的含义与 MCAR 相反**：

- 完成者是目标人群的**有偏样本**；只分析完成者无效。
- 对任何缺失模式，$Y_i^{o}$ 的分布与目标人群中相应分量的分布**不一致**。
- 基于完成者或可用数据的样本均值、方差、协方差，都是目标人群矩的**有偏估计**。
- 观测数据**不能**视为完整数据的随机样本。

但 MAR 对缺失值的分布有一个关键含义：在给定 $Y_i^{o}$ 后，$Y_i^{m}$ 的条件分布与「具有相同 $Y_i^{o}$ 取值的完成者」中相应观测的分布相同。换句话说，按 $Y_i^{o}$ 分层后，缺失者的缺失部分与完成者的对应部分同分布。正因为这是一个**关于未观测值的假定**，MAR 的效度无法用手头数据针对一般 NMAR 作经验检验——除非假定一个非常具体的备择模型。

### 1.3.3 可忽略性：似然分解

MAR 下，第 $i$ 个体的似然贡献可以分解：

$$
\begin{aligned}
f(Y_i^{o},R_i\mid X_i,\gamma,\psi)
&=f(R_i\mid Y_i^{o},X_i,\psi)\times\int f(Y_i^{o},Y_i^{m}\mid X_i,\gamma)\,dY_i^{m}\\
&=f(R_i\mid Y_i^{o},X_i,\psi)\,f(Y_i^{o}\mid X_i,\gamma).
\end{aligned}
\tag{1.4}
$$

第一行是恒等分解；第二行用了 MAR：$f(R_i\mid Y_i^{o},X_i,\psi)$ 不含 $Y_i^{m}$，所以可以提到积分外。

如果 $\gamma$ 与 $\psi$ **变异独立**（variation independent，即参数空间是乘积空间，一个参数的取值不限制另一个），那么 $\gamma$ 的似然与「忽略缺失机制」得到的似然成正比。此时称缺失机制**可忽略**（ignorable, Rubin 1976）。具体地，Rubin 证明基于似然的推断可以建立在

$$
L(\gamma)=\prod_{i=1}^{N}f(Y_i^{o}\mid X_i,\gamma)
\tag{1.5}
$$

之上，其中 $c$ 是不依赖 $\gamma$ 的常数。**「可忽略」由两部分组成：MAR + 参数变异独立。** 很多教材只说 MAR，严格说省略了第二部分；本书后续章节若只提 MAR，通常默认参数分开。

这个分解的实践含义：

- MAR 下不需要为 $\Pr(R_i\mid Y_i^{o},X_i)$ 建模，只需要为 $f(Y_i\mid X_i)$ 建模。
- 但对缺失值的预测/外推是否有效，取决于**整个联合分布** $f(Y_i\mid X_i)$ 是否正确设定。只设定均值模型是不够的；协方差误设也会让均值趋势的估计有偏（第 17 页）。
- 因此，GLS、GEE 这类只指定均值的方法，直接把可得数据拿来用，在 MAR 下**没有有效性保证**；需要显式建模 $\Pr(R_i\mid Y_i^{o},X_i)$ 并加权（第 3 部分）。

**默认假定**：原书明确说，除非有充分且令人信服的理由支持 MCAR，否则 MAR 应作为分析部分缺失数据时的默认假定。这句话是本书方法论的基调。

### 1.3.4 非随机缺失（NMAR）

数据称为**非随机缺失**（not missing at random, NMAR），若缺失概率除了依赖已观测取值外，还依赖本应得到但未观测的具体取值。即

$$
\Pr(R_i\mid Y_i,X_i)=\Pr(R_i\mid Y_i^{o},Y_i^{m},X_i)
$$

至少依赖 $Y_i^{m}$ 的某些分量。另一种情形是 $R_i$ 通过未观测随机效应 $b_i$ 间接依赖 $Y_i^{m}$：

$$
\Pr(R_i\mid Y_i,b_i,X_i)=\Pr(R_i\mid b_i,X_i).
$$

NMAR 常称为**不可忽略缺失**（non-ignorable missingness），因为当目标是完整数据的分布时，缺失机制不能忽略；似然不能再按 (1.4) 分解。属于 NMAR 的缺失有时也叫**信息性缺失**（informative），尤其是退出造成的单调缺失。

NMAR 下的核心困难：

1. 必须为 $\Pr(R_i\mid Y_i,X_i)$ 建模，且模型选择会驱动结果。
2. 除了把缺失值追查回来，关于缺失过程的任何假定都**无法用观测数据验证**。观测数据不能支持一个 NMAR 机制而否定另一个。
3. 因此识别完全由不可验证的假定驱动；敏感性分析不是可选项，而是推断的一部分。

原书在此处列了一长串敏感性分析文献（Rosenbaum and Rubin 1983; Little and Rubin 1987, 2002; Laird 1988; Scharfstein et al. 1999; Copas and Eguchi 2001; Molenberghs et al. 2001; Verbeke et al. 2001），第 5 部分会系统展开。

**三层是嵌套的**：MCAR $\subset$ MAR $\subset$ NMAR。MCAR 是 MAR 的特例（(1.3) 右边进一步不依赖 $Y_i^{o}$）；MAR 是 NMAR 的特例（(1.3) 右边不依赖 $Y_i^{m}$）。所以「拒绝 MCAR」不等于「MAR 成立」，只说明需要 MAR 或 NMAR；而「MAR 无法检验」意味着从 MAR 到 NMAR 的那一步永远依赖外部信息。

### 交互演示：图 1.1

```html
<div class="viz" data-viz id="viz-01-mech">
  <div class="viz-head">
    <p class="viz-title">图 1.1　缺失机制：R 的条件依赖与完整病例偏倚</p>
    <p class="viz-sub">教学构造。四格为 (Y1,Y2) 的联合分布 P(Y1,Y2)；颜色深浅为 P(R=1|Y1,Y2)，格内同时给出联合概率与观测概率。切换机制、拖动 δ，观察 E[Y2|R=1] 如何偏离 E[Y2]=0.45。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v01-mech">缺失机制</label>
        <select id="v01-mech">
          <option value="MCAR">MCAR</option>
          <option value="MAR">MAR</option>
          <option value="MNAR" selected>MNAR</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v01-delta">MNAR 对 Y2 的额外依赖 δ <output id="v01-delta-out">1.2</output></label>
        <input type="range" id="v01-delta" min="0" max="2" step="0.1" value="1.2">
      </div>
    </div>
    <div id="v01-fig"></div>
    <div class="viz-readout prose" id="v01-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>颜色越深，观测概率越高</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>格内：P(Y1,Y2) / P(R=1|Y1,Y2)</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v01-fig");
    var sel = document.getElementById("v01-mech");
    var sl = document.getElementById("v01-delta");
    var out = document.getElementById("v01-delta-out");
    var rd = document.getElementById("v01-readout");
    if (!host || !window.MDM) return;

    var P = [
      { y1: 1, y2: 1, p: 0.30 },
      { y1: 1, y2: 0, p: 0.20 },
      { y1: 0, y2: 1, p: 0.15 },
      { y1: 0, y2: 0, p: 0.35 }
    ];
    var mu2 = 0.45;

    function logistic(x) { return 1 / (1 + Math.exp(-x)); }
    function probs(mech, delta) {
      var a = 0, r = [], i;
      if (mech === "MNAR") {
        var lo = -8, hi = 8;
        for (var it = 0; it < 60; it++) {
          var mid = (lo + hi) / 2, s = 0;
          for (i = 0; i < P.length; i++) {
            s += P[i].p * logistic(mid + 0.8 * P[i].y1 + delta * P[i].y2);
          }
          if (s > 0.7) hi = mid; else lo = mid;
        }
        a = (lo + hi) / 2;
      }
      for (i = 0; i < P.length; i++) {
        if (mech === "MCAR") r.push(0.7);
        else if (mech === "MAR") r.push(P[i].y1 === 1 ? 0.9 : 0.5);
        else r.push(logistic(a + 0.8 * P[i].y1 + delta * P[i].y2));
      }
      return r;
    }

    function draw() {
      var mech = sel.value, delta = parseFloat(sl.value);
      out.textContent = delta.toFixed(1);
      var r = probs(mech, delta);
      var obs = 0, sum2 = 0;
      for (var i = 0; i < P.length; i++) { obs += P[i].p * r[i]; sum2 += P[i].p * r[i] * P[i].y2; }
      var cc = sum2 / obs, bias = cc - mu2;

      var C = new MDM.Chart(host, {
        height: 320,
        margin: { top: 26, right: 24, bottom: 46, left: 58 },
        xDomain: [0, 2], yDomain: [0, 2],
        xTickValues: [], yTickValues: [], xFormat: function () { return ""; },
        yFormat: function () { return ""; }
      });
      C.setScales([0, 1], [0, 1]).axes();
      C.hline(0, { color: "var(--line)" });

      var cols = { 0: 0, 1: 1 }, rows = { 1: 1, 0: 0 };
      var rmin = Math.min.apply(null, r), rmax = Math.max.apply(null, r);
      for (var k = 0; k < P.length; k++) {
        var cell = P[k], x = cols[cell.y1], y = rows[cell.y2];
        var shade = rmax > rmin ? (r[k] - rmin) / (rmax - rmin) : 0.5;
        C.rect(x + 0.04, y + 0.04, 0.92, 0.92, {
          color: "var(--series-1)", opacity: 0.07 + 0.60 * shade,
          stroke: "var(--line-strong)", strokeWidth: 1, radius: 4
        });
        C.text(C.x(x + 0.5), C.y(y + 0.62), "P=" + cell.p.toFixed(2), { anchor: "middle", size: 12, weight: 600 });
        C.text(C.x(x + 0.5), C.y(y + 0.36), "R=" + r[k].toFixed(2), { anchor: "middle", size: 12 });
      }
      C.text(C.x(0.5), C.y(0) + 22, "Y1 = 0", { anchor: "middle", size: 12 });
      C.text(C.x(1.5), C.y(0) + 22, "Y1 = 1", { anchor: "middle", size: 12 });
      C.text(C.x(0) - 12, C.y(1.5), "Y2 = 1", { anchor: "end", size: 12 });
      C.text(C.x(0) - 12, C.y(0.5), "Y2 = 0", { anchor: "end", size: 12 });

      var eq, dep;
      if (mech === "MCAR") {
        eq = "$\\Pr(R\\mid Y^{o},Y^{m},X)=\\Pr(R)$，式 (1.1) 成立";
        dep = "R 不依赖 Y1，也不依赖 Y2";
      } else if (mech === "MAR") {
        eq = "$\\Pr(R\\mid Y^{o},Y^{m},X)=\\Pr(R\\mid Y^{o},X)$，式 (1.3) 成立";
        dep = "R 依赖已观测的 Y1，不依赖未观测的 Y2";
      } else {
        eq = "式 (1.3) 不成立：R 还依赖未观测的 Y2";
        dep = "R 依赖 Y1 与 Y2；δ 越大，对 Y2 的依赖越强";
      }
      rd.innerHTML = "<p><strong>机制：" + mech + "。</strong>" + eq + "。" + dep + "。四格观测概率加权后的总观测比例为 <strong>" +
        (100 * obs).toFixed(1) + "%</strong>（各机制均调至约 70%）。</p>" +
        "<p>$E[Y_2]=0.4500$；$E[Y_2\\mid R=1]=" + cc.toFixed(4) + "$；偏倚 $=" +
        (bias >= 0 ? "+" : "") + bias.toFixed(4) + "$（相对 " + (100 * bias / mu2).toFixed(1) + "%）。" +
        (mech === "MCAR" ? " MCAR 下完整病例均值无偏。" :
         " 完整病例均值有偏：观测到的 Y2 偏高，因为高 Y2 更容易被观测（或与高 Y1 相关）。") + "</p>";
    }

    sel.addEventListener("change", draw);
    sl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图时注意三件事：

1. MCAR 下四格颜色一样深，$R$ 与 $Y_1,Y_2$ 都无关；MAR 下颜色只随列变化（同列两格同深）；MNAR 下同列两格也不同深。
2. 三个机制的总观测比例都调在约 70%，所以偏倚的差别不是「缺得多不多」，而是「谁更容易缺」。
3. 完整病例均值只用到 $R=1$ 的格；当 $R$ 与 $Y_2$ 相关时，这个均值就不再是 0.45。

---

## 1.4 不可忽略缺失的联合模型

MAR 下可以只建模 $f(Y_i\mid X_i)$；NMAR 下必须对 $(Y_i,R_i)$ 的联合分布建模。联合分布有三种常用分解，对应三个模型族。原书第 11–15 页的讨论是本书第 2 部分（第 4 章）的浓缩版。

### 1.4.1 选择模型

**选择模型**（selection model）先为结局建完整数据模型，再以（可能未观测的）结局为条件建缺失概率：

$$
f(Y_i,R_i\mid X_i,\gamma,\psi)
=f(Y_i\mid X_i,\gamma)\,f(R_i\mid Y_i,X_i,\psi).
\tag{1.6}
$$

- **识别来源**：$f(Y_i\mid X_i,\gamma)$ 的参数化假定 + 缺失概率对未观测结局依赖形式的不可验证假定。
- **优点**：直接对完整数据的边际分布建模，而这通常正是推断目标；缺失机制的假定在统计学家看来较直观（用 1.3 节的 MCAR/MAR/NMAR 语言可以直接刻画）。
- **缺点**：
  - $f(Y_i^{m}\mid Y_i^{o},R_i,X_i)$ 没有闭式解，因此「缺失值在给定观测值下是什么分布」不透明。
  - 除很简单的情形外，确定识别所需施加的限制可能很困难（Glonek 1998; Bonetti et al. 1999）。
  - 一旦设定参数化选择模型，所有参数都由观测数据识别，包括 $f(Y_i^{m}\mid Y_i^{o},R_i,X_i)$ 的参数；这反而**不便于做敏感性分析**，因为不清楚该把敏感性参数加在哪里。这推动了半参数选择模型的发展（第 7–10 章）：对 $f(Y_i\mid X_i)$ 用非参数/半参数模型，对 $f(R_i\mid Y_i,X_i)$ 用参数模型，让 $f(Y_i^{m}\mid Y_i^{o},R_i,X_i)$ 不由观测数据识别，从而可以加入敏感性参数。
  - 计算代价通常较高。

**文献线索**：Wu and Carroll (1988) 用线性随机效应模型 + 退出依赖随机效应；Diggle and Kenward (1994) 允许缺失概率直接依赖未观测结局；后者源自 Heckman (1976) 的计量经济学工作。离散纵向数据的推广见 Baker (1995)、Fitzmaurice et al. (1995, 1996)、Molenberghs et al. (1997)、Ten Have et al. (1998, 2000)。事件时间方向的选择模型见 Schluchter (1992)、De Gruttola and Tu (1994)、Tsiatis et al. (1995)。

### 1.4.2 模式混合模型

**模式混合模型**（pattern-mixture model）先以缺失模式为条件建结局分布，再建缺失模式的边际模型：

$$
f(Y_i,R_i\mid X_i,\delta,\nu)
=f(R_i\mid X_i,\delta)\,f(Y_i\mid R_i,X_i,\nu).
\tag{1.7}
$$

- **识别问题**：以缺失模式为条件的结局分布**不是完全可识别的**，因为除完成者模式外，其余模式中某些应答未被观测。必须在模型里内置限制，把各模式的结局分布联系起来（Little 1993, 1994; Little and Wang 1996）。
- **优点**：
  - 拟合往往和「假定缺失可忽略」的标准模型一样容易。
  - 确定识别限制相对直接；缺失机制可由 Bayes 法则导出：
    $$
    \Pr(R_i\mid Y_i,X_i)=\frac{f(Y_i\mid R_i,X_i)\,f(R_i\mid X_i)}{\sum_{r}f(Y_i\mid R_i=r,X_i)\,f(R_i=r\mid X_i)}.
    $$
  - 是敏感性分析的天然框架：识别限制本身可以参数化，扫描一系列合理取值（第 16、19 章）。
- **缺点**：
  - 天然感兴趣参数不能直接得到，需要对缺失模式边际化：
    $$
    f(Y_i\mid X_i)=\sum_{r}f(Y_i\mid R_i=r,X_i)\,\Pr(R_i=r\mid X_i).
    $$
  - 纵向情形通常对「以协变量和缺失模式示性变量为条件」的均值参数化，参数解释不理想；多数研究的推断目标是**不以缺失模式为条件**的边际分布。
  - 一旦采用非线性链接（如 logistic），条件均值模型边际化后不再是同一个链接形式，边际解释变复杂。

**文献线索**：Wu and Bailey (1988, 1989) 的条件线性模型；Hogan and Laird (1997) 允许退出时间删失；Follman and Wu (1995) 推广到广义线性模型；Little (1993, 1994) 按模式分层；Thijs et al. (2002) 给出拟合策略分类。

### 1.4.3 共享参数模型

**共享参数模型**（shared-parameter model）假定 $Y_i$ 与 $R_i$ 通过共享的潜变量（随机效应）$b_i$ 相联系：

$$
f(Y_i,R_i\mid X_i)=\int f(Y_i\mid b_i,X_i)\,f(R_i\mid b_i,X_i)\,f(b_i)\,db_i.
\tag{1.8}
$$

在给定 $b_i$ 下，$Y_i$ 与 $R_i$ 条件独立：

$$
f(Y_i,R_i\mid b_i,X_i)=f(Y_i\mid b_i,X_i)\,f(R_i\mid b_i,X_i).
$$

由于 $b_i$ 被两个模型共享，边际上（对 $b_i$ 积分后）$R_i$ 与 $Y_i$ 的观测、未观测分量都相关，机制是 NMAR，尽管「$R_i$ 依赖 $Y_i$ 的哪一部分」并不一目了然。

原书把共享参数模型视为**选择模型的特例**：缺失概率通过随机效应间接依赖未观测应答。理论上它也可以写成模式混合模型。因此本章余下只重点比较选择与模式混合两族。

### 1.4.4 三族对比

| 维度 | 选择模型 | 模式混合模型 | 共享参数模型 |
|---|---|---|---|
| 分解 | $f(Y)f(R\mid Y)$ | $f(R)f(Y\mid R)$ | $\int f(Y\mid b)f(R\mid b)f(b)db$ |
| 识别来源 | $f(Y)$ 的参数化 + $R\mid Y$ 的不可验证形式 | 模式内分布 + 跨模式识别限制 | 随机效应分布 + 共享结构 |
| 目标参数 | 直接（边际 $f(Y)$） | 需对模式边际化 | 需对随机效应边际化 |
| 缺失值条件分布 | 无闭式 | 由模式参数与限制决定 | 由后验 $b\mid Y^{o}$ 决定 |
| 敏感性分析 | 参数化后不易加参数；半参数版本可以 | 天然，识别限制可扫描 | 可对随机效应分布/依赖形式做 |
| 计算 | 常较贵 | 常较易 | 依赖混合模型软件 |

**共同点**：三族在 NMAR 下都**本质不可识别**，除非施加某些任意的建模假定。只有对缺失过程或缺失应答分布作出不可验证的假定，推断才可能。因此结论要谨慎，敏感性分析要报告一系列合理假定下的结果。这是第 5 部分的主题。

### 交互演示：图 1.2

```html
<div class="viz" data-viz id="viz-01-families">
  <div class="viz-head">
    <p class="viz-title">图 1.2　三种联合模型：同一分布的不同分解</p>
    <p class="viz-sub">教学构造。三个卡片对应选择模型、模式混合模型、共享参数模型；选择一张卡片，看它的分解式、识别来源与目标参数是否直接可得。箭头表示条件方向，不是因果箭头。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v01-family">模型族</label>
        <select id="v01-family">
          <option value="sel">选择模型</option>
          <option value="pm">模式混合模型</option>
          <option value="sp">共享参数模型</option>
        </select>
      </div>
    </div>
    <div id="v01-fam-fig"></div>
    <div class="viz-readout prose" id="v01-fam-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v01-fam-fig");
    var sel = document.getElementById("v01-family");
    var rd = document.getElementById("v01-fam-readout");
    if (!host || !window.MDM) return;

    var META = {
      sel: {
        title: "选择模型",
        formula: "f(Y,R) = f(Y) . f(R|Y)",
        boxes: "Y -> R",
        read: "<p><strong>分解：</strong>$f(Y_i,R_i\\mid X_i)=f(Y_i\\mid X_i)\\,f(R_i\\mid Y_i,X_i)$。</p>" +
          "<p><strong>识别：</strong>来自 $f(Y)$ 的参数化假定，以及 $R\\mid Y$ 对未观测结局依赖形式的不可验证假定。</p>" +
          "<p><strong>目标参数：</strong>边际 $f(Y)$ 直接建模，通常正是推断目标；但 $f(Y^{m}\\mid Y^{o},R)$ 无闭式，且参数化后所有参数都被识别，不便于插入敏感性参数。半参数选择模型（第 7–10 章）把 $f(Y)$ 放松，让缺失部分不可识别，从而可做敏感性分析。</p>" +
          "<p><strong>代价：</strong>识别限制的确定可能很困难，计算通常较贵。</p>"
      },
      pm: {
        title: "模式混合模型",
        formula: "f(Y,R) = f(R) . f(Y|R)",
        boxes: "R -> Y",
        read: "<p><strong>分解：</strong>$f(Y_i,R_i\\mid X_i)=f(R_i\\mid X_i)\\,f(Y_i\\mid R_i,X_i)$。</p>" +
          "<p><strong>识别：</strong>除完成者模式外，各模式的结局分布不完全可识别；必须施加跨模式的不可验证联系（Little 1993, 1994）。</p>" +
          "<p><strong>目标参数：</strong>天然参数是「以模式为条件」的分布，不是边际分布；要得到边际 $f(Y)$，需对模式求和/积分。非线性链接下，条件模型边际化后形式会变。</p>" +
          "<p><strong>优点：</strong>拟合容易；识别限制可直接参数化，是敏感性分析的天然框架（第 16、19 章）。</p>"
      },
      sp: {
        title: "共享参数模型",
        formula: "f(Y,R) = INT f(Y|b) f(R|b) f(b) db",
        boxes: "b -> Y, b -> R",
        read: "<p><strong>分解：</strong>$f(Y_i,R_i\\mid X_i)=\\int f(Y_i\\mid b_i,X_i)\\,f(R_i\\mid b_i,X_i)\\,f(b_i)\\,db_i$，且在给定 $b_i$ 下 $Y_i$ 与 $R_i$ 条件独立。</p>" +
          "<p><strong>识别：</strong>来自随机效应分布与共享结构。边际上 $R$ 与 $Y$ 的观测、未观测分量都相关，因此是 NMAR；但依赖路径是间接的。</p>" +
          "<p><strong>位置：</strong>可视为选择模型的特例（缺失概率通过随机效应依赖未观测应答），也可写成模式混合模型。</p>" +
          "<p><strong>注意：</strong>「共享」是一个强假定；随机效应分布误设会同时影响结局模型与缺失模型。</p>"
      }
    };

    function box(C, x, y, w, h, label, active) {
      C.rect(x, y, w, h, {
        color: active ? "var(--accent-soft)" : "var(--surface-1)",
        opacity: 1, stroke: active ? "var(--accent)" : "var(--line-strong)",
        strokeWidth: active ? 2 : 1, radius: 5
      });
      C.text(C.x(x + w / 2), C.y(y + h / 2), label, { anchor: "middle", size: 13, weight: 600 });
    }
    function arrow(C, x1, y1, x2, y2) {
      C.line([[x1, y1], [x2, y2]], { color: "var(--ink-3)", width: 1.6 });
      var dx = x2 - x1, dy = y2 - y1, L = Math.sqrt(dx * dx + dy * dy) || 1;
      var ux = dx / L, uy = dy / L, s = 1.6;
      C.line([[x2, y2], [x2 - s * ux + 1.2 * uy, y2 - s * uy - 1.2 * ux]], { color: "var(--ink-3)", width: 1.6 });
      C.line([[x2, y2], [x2 - s * ux - 1.2 * uy, y2 - s * uy + 1.2 * ux]], { color: "var(--ink-3)", width: 1.6 });
    }

    function draw() {
      var key = sel.value, meta = META[key];
      var C = new MDM.Chart(host, {
        height: 300,
        margin: { top: 1, right: 1, bottom: 1, left: 1 },
        xDomain: [0, 100], yDomain: [0, 100],
        xTickValues: [], yTickValues: [],
        xFormat: function () { return ""; }, yFormat: function () { return ""; }
      });
      C.setScales([0, 1], [0, 1]).axes();

      var cards = [
        { x: 2, key: "sel", t: "选择模型", f: "f(Y,R)=f(Y)·f(R|Y)" },
        { x: 35, key: "pm", t: "模式混合", f: "f(Y,R)=f(R)·f(Y|R)" },
        { x: 68, key: "sp", t: "共享参数", f: "f(Y,R)=∫f(Y|b)f(R|b)f(b)db" }
      ];
      for (var i = 0; i < cards.length; i++) {
        var cd = cards[i], active = cd.key === key, cx = cd.x + 15;
        C.rect(cd.x, 6, 30, 86, {
          color: active ? "var(--accent-soft)" : "var(--surface-1)",
          opacity: 1, stroke: active ? "var(--accent)" : "var(--line-strong)",
          strokeWidth: active ? 2 : 1, radius: 8
        });
        C.text(C.x(cx), C.y(86), cd.t, { anchor: "middle", size: 13, weight: 600 });
        C.text(C.x(cx), C.y(78), cd.f, { anchor: "middle", size: 10.5, mono: true });

        if (cd.key === "sel") {
          box(C, cx - 9, 60, 18, 10, "Y", active);
          box(C, cx - 9, 34, 18, 10, "R", active);
          arrow(C, cx, 60, cx, 44);
        } else if (cd.key === "pm") {
          box(C, cx - 9, 60, 18, 10, "R", active);
          box(C, cx - 9, 34, 18, 10, "Y | R", active);
          arrow(C, cx, 60, cx, 44);
        } else {
          box(C, cx - 5, 60, 10, 9, "b", active);
          box(C, cx - 13, 34, 11, 9, "Y", active);
          box(C, cx + 2, 34, 11, 9, "R", active);
          arrow(C, cx - 2, 60, cx - 7.5, 43);
          arrow(C, cx + 2, 60, cx + 7.5, 43);
        }
        C.text(C.x(cx), C.y(18), active ? "当前选择" : "点击上方切换", {
          anchor: "middle", size: 10.5,
          color: active ? "var(--accent)" : "var(--ink-3)"
        });
      }
      rd.innerHTML = "<p><strong>当前：" + meta.title + "。</strong>分解式 <code>" + meta.formula +
        "</code>；条件方向：" + meta.boxes + "。</p>" + meta.read;
    }

    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 1.2 的重点不是箭头本身，而是**同一个联合分布可以沿不同方向分解**。分解方向决定了：谁是天然参数、识别靠什么假定、敏感性参数插在哪里。第 4 章会把这三族展开成完整章节。

---

## 1.5 处理缺失数据的三类方法

原书最后用很短的篇幅并置三类方法。它们都可以看作「填补」，区别在于显式还是隐式。

### 1.5.1 似然方法与贝叶斯方法

**似然方法**为完整数据设定参数模型；若缺失不可忽略，还要为缺失机制设定模型。推断基于观测数据似然 (1.5)。MLE 在大样本下近似正态，协方差为观测信息矩阵之逆；这个逆**恰当地计入了部分数据缺失**——这是似然方法的一个优点：不需要额外的方差修正。

**贝叶斯方法**给 $(\gamma,\psi)$ 一个先验，推断基于后验 $\pi(\gamma,\psi\mid Y^{o},R)\propto L(\gamma,\psi\mid Y^{o},R)\,\pi(\gamma,\psi)$。点估计可用后验均值或众数，不确定性用后验标准差或可信区间。后验通常用 MCMC 抽样。小样本下贝叶斯推断对先验敏感；但弥散先验的贝叶斯方法常比大样本近似表现更好。贝叶斯框架也很适合敏感性分析：关于缺失分布的假定及其不确定性都可以写进先验（第 18 章）。

**EM 算法**让「隐式填补」变得透明。E 步用条件均值填缺失值，M 步对「完整数据」最大化似然，交替迭代。多元正态下 E 步的填补值是

$$
E(Y_i^{m}\mid Y_i^{o},\gamma)
=\mu_i^{m}+\Sigma_i^{mo}(\Sigma_i^{o})^{-1}(Y_i^{o}-\mu_i^{o}),
\tag{1.9}
$$

其中 $\mu_i^{m},\mu_i^{o}$ 是均值向量对应缺失、观测部分的分量，$\Sigma_i^{o}$ 是观测部分之间的协方差，$\Sigma_i^{mo}$ 是缺失与观测之间的协方差。这个公式第 5 章会反复出现。

**关键限定**：可忽略时，似然方法不需要缺失机制模型，但**需要对 $Y_i\mid X_i$ 的完整分布正确设定**。协方差模型误设一般会让均值趋势的估计有偏。不可忽略时，需要联合模型，推断对不可验证假定极为敏感，敏感性分析是必要的。

### 1.5.2 加权方法

**逆概率加权**（inverse probability weighting, IPW）不填补取值，而是给观测数据加权，校正「某些应答剖面在观测数据中代表性不足」。

MAR 下，无反应倾向可以作为观测应答、协变量以及任何预测无反应的变量的函数来估计。单调退出时，权重特别简单：用 $D_i$ 代替 $R_i$，令

$$
w_{ij}=(1-\pi_{i1})(1-\pi_{i2})\cdots(1-\pi_{ij})
=\prod_{k=1}^{j}(1-\pi_{ik}),
\tag{1.10}
$$

其中 $w_{ij}$ 是第 $i$ 个个体到第 $j$ 个时点仍留在研究中的概率，

$$
\pi_{ik}=\Pr(D_i=k\mid D_i\ge k)
$$

是「在第 $k-1$ 个时点仍存活者中，于第 $k-1$ 与第 $k$ 次之间退出」的条件概率。它可以用第 $k-1$ 个时点仍留存的个体、以截至该时点的全部可得历史来估计（通常是一串 logistic 回归）。给定估计权重 $\hat w_{ij}$，第 $j$ 个时点的可得数据按 $\hat w_{ij}^{-1}$ 加权。

**复制直觉**：每个个体的贡献被复制 $w_{ij}^{-1}$ 次——一次代表自己，$(w_{ij}^{-1}-1)$ 次代表那些「历史相同但退出了」的个体。所以加权也可以看作一种隐式填补：把观测应答多计几次。

**要点**：

- IPW 源自抽样调查的 Horvitz–Thompson 估计，但那里的权重已知（由设计决定）；这里权重通常未知，必须从观测数据估计，因此方差还要计入权重估计的不确定性。
- 只要产生 $w_{ij}$ 的模型正确设定，加权方法有效。
- 加权方法最适合单调缺失；非单调缺失下「随机粗化」（CAR）假定难以解释，实现也不直接。原书引用 Rotnitzky (2009) 强调这一点。
- 权重模型可能误设，于是有**增广 IPW**（IPWA）：在 IPW 中加入一个在给定完整数据下条件均值为零的增广项。**双重稳健**（doubly robust）估计量只要「缺失模型」或「完整数据分布模型」之一正确，就相合。第 9 章详述。

### 交互演示：图 1.3

```html
<div class="viz" data-viz id="viz-01-ipw">
  <div class="viz-head">
    <p class="viz-title">图 1.3　单调退出：可用数据、完整病例与 IPW</p>
    <p class="viz-sub">教学构造，n=3000，固定随机种子。第 2 次测量的退出风险依赖已观测的 Y1；第 3 次的退出风险依赖已观测的 Y2。拖动 β 改变依赖强度，比较四种估计；权重用真实倾向（教学简化），R 复算中用 logistic 估计。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v01-beta">退出依赖强度 β <output id="v01-beta-out">0.8</output></label>
        <input type="range" id="v01-beta" min="0" max="1.2" step="0.1" value="0.8">
      </div>
      <div class="ctl">
        <label>样本</label>
        <button id="v01-reseed" class="btn">换一个样本</button>
      </div>
    </div>
    <div id="v01-ipw-fig"></div>
    <div class="viz-readout prose" id="v01-ipw-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>全数据</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>可用数据</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>完整病例</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>IPW</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v01-ipw-fig");
    var sl = document.getElementById("v01-beta");
    var out = document.getElementById("v01-beta-out");
    var rd = document.getElementById("v01-ipw-readout");
    var btn = document.getElementById("v01-reseed");
    if (!host || !window.MDM) return;

    var seedBase = 20261119;
    function mulberry32(a) {
      return function () {
        a |= 0; a = a + 0x6D2B79F5 | 0;
        var t = Math.imul(a ^ a >>> 15, 1 | a);
        t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t;
        return ((t ^ t >>> 14) >>> 0) / 4294967296;
      };
    }
    function rnorm(rng) {
      var u = rng() || 1e-12, v = rng();
      return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
    }
    function logistic(x) { return 1 / (1 + Math.exp(-x)); }

    function sim(beta, seed) {
      var rng = mulberry32(seed), n = 3000;
      var Y1 = [], Y2 = [], Y3 = [], D = [], i, b;
      for (i = 0; i < n; i++) {
        b = rnorm(rng);
        Y1.push(b + rnorm(rng));
        Y2.push(0.5 + b + rnorm(rng));
        Y3.push(1 + b + rnorm(rng));
        var p2 = logistic(-2.2 + beta * Y1[i]);
        var p3 = logistic(-2.2 + beta * (Y2[i] - 0.5));
        var u = rng(), u2 = rng();
        D.push(u < p2 ? 2 : (u2 < p3 ? 3 : 4));
      }
      var full = 0;
      for (i = 0; i < n; i++) full += Y2[i];
      full /= n;

      var av = 0, avSum = 0, ipwNum = 0, ipwDen = 0, cc = 0, ccSum = 0, wmax = 0;
      for (i = 0; i < n; i++) {
        if (D[i] >= 3) {
          var p2 = logistic(-2.2 + beta * Y1[i]), w = 1 / (1 - p2);
          av += Y2[i]; avSum++;
          ipwNum += w * Y2[i]; ipwDen += w;
          if (w > wmax) wmax = w;
        }
        if (D[i] === 4) { cc += Y2[i]; ccSum++; }
      }
      return {
        full: full, av: av / avSum, cc: cc / ccSum, ipw: ipwNum / ipwDen,
        nav: avSum, ncc: ccSum, wmax: wmax
      };
    }

    function draw() {
      var beta = parseFloat(sl.value), seed = seedBase;
      out.textContent = beta.toFixed(1);
      var r = sim(beta, seed);

      var C = new MDM.Chart(host, {
        height: 340,
        margin: { top: 30, right: 24, bottom: 58, left: 58 },
        xDomain: [0, 4], yDomain: [-0.05, 0.7],
        xTickValues: [], yTickValues: [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7],
        xFormat: function () { return ""; },
        yFormat: function (v) { return v.toFixed(1); }
      });
      C.setScales([0, 1], [-0.05, 0.7]).axes();
      C.hline(r.full, { color: "var(--ink-3)", dash: "5 4" });

      var vals = [r.full, r.av, r.cc, r.ipw];
      var cols = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];
      var names = ["全数据", "可用数据", "完整病例", "IPW"];
      for (var i = 0; i < 4; i++) {
        var x = i + 0.14, w = 0.72, y0 = Math.max(0, vals[i]);
        C.rect(x, 0, w, vals[i], { color: cols[i], opacity: 0.82, radius: 3 });
        C.text(C.x(x + w / 2), C.y(y0) - 8, vals[i].toFixed(3), {
          anchor: "middle", size: 11, weight: 600, color: cols[i]
        });
        C.text(C.x(x + w / 2), C.y(-0.05) + 20, names[i], { anchor: "middle", size: 11 });
      }
      C.text(C.x(2), C.y(-0.05) + 38, "Y2 的均值（第 2 次测量）；虚线 = 全数据均值", { anchor: "middle", size: 11, color: "var(--ink-3)" });

      var bias = function (v) { return (v - r.full >= 0 ? "+" : "") + (v - r.full).toFixed(3); };
      rd.innerHTML = "<p><strong>β = " + beta.toFixed(1) + "。</strong>全数据均值 " + r.full.toFixed(3) +
        "；可用数据 " + r.av.toFixed(3) + "（偏倚 " + bias(r.av) + "）；完整病例 " + r.cc.toFixed(3) +
        "（偏倚 " + bias(r.cc) + "）；IPW " + r.ipw.toFixed(3) + "（偏倚 " + bias(r.ipw) + "）。</p>" +
        "<p>第 2 次测量仍可用的个体 " + r.nav + " / 3000，其中完整者 " + r.ncc + "；最大权重 " + r.wmax.toFixed(2) +
        "。β 越大，退出越依赖 Y，可用数据与完整病例的偏倚越大；IPW 用 $w=1/\\Pr(D\\ge 3\\mid Y_1)$ 加权，在 MAR 下把偏倚拉回全数据附近。β=0 时三种估计都应接近全数据（只剩抽样波动）。</p>";
    }

    sl.addEventListener("input", draw);
    btn.addEventListener("click", function () {
      seedBase += 101;
      draw();
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 1.3 中 β=0 对应 MCAR：三种估计只剩抽样波动。β 增大后，退出依赖已观测的 $Y_1,Y_2$（MAR），可用数据与完整病例明显向下偏，IPW 基本拉回。注意 IPW 的方差随权重增大而增大——最大权重从约 1.1 涨到约 10，少数个体承担了很大权重。

### 1.5.3 多重填补方法

**多重填补**（multiple imputation, MI）显式地为缺失值抽签。单一填补只生成一个数据集，忽略了「缺失值究竟该填什么」的不确定性；MI 用 $M$ 个合理取值替代缺失值，得到 $M$ 个完整数据集、$M$ 组估计与标准误，再用 Rubin (1987) 的规则合并。

原书建议 $10\le M\le 25$ 通常足以估计抽样变异。MI 的吸引力在于：一旦有了完整数据集，标准完整数据分析方法可以直接使用。

**关键问题**：如何从

$$
f(Y_i^{m}\mid Y_i^{o},X_i)
$$

抽取值。单调缺失时，按顺序从条件分布抽取比较直接；具体方法有倾向评分法、预测均值匹配（predictive mean matching）等（第 11、12 章）。只要缺失是 MAR（或 MCAR），且填补确实来自这个条件分布，后续分析就是有效的。注意「来自条件分布」而不是「等于条件均值」：后者会低估方差（图 1.3 的 R 复算会看到）。

---

## 1.6 结语与本书路线

原书第 18 页把全章收束为一个区分：**假定 MAR 的模型**与**假定 NMAR 的模型**。MAR 下有两类常用方法：忽略缺失机制的似然方法，以及显式建模缺失机制的半参数加权方法。NMAR 下有三族联合模型：选择、模式混合、共享参数。NMAR 模型建立在本质上不可验证的假定上，因此越来越多的共识是：它们的主要用途是**敏感性分析**，而不是给出一个「正确估计」。

第 5 部分专门讨论如何把对 MAR 的合理偏离显式化。第 2 部分（第 3–6 章）展开似然与贝叶斯；第 3 部分（第 7–10 章）展开半参数与双稳健；第 4 部分（第 11–14 章）展开 MI；第 6 部分（第 21–24 章）落到临床试验、抽样调查与模型诊断。

一句话记住本章：**缺失机制不是数据的属性，而是我们对数据生成过程所作的假定；可忽略性 = MAR + 参数变异独立；NMAR 下的识别永远需要外部信息或敏感性分析。**

---

## 教学补充：把 $2\times2$ 表算到底

这一节是原书没有的完整手算，用来把 1.3 节的定义变成可核查的数字。数据为教学构造。

### 联合分布

设 $Y_1,Y_2\in\{0,1\}$，联合概率为

| | $Y_2=1$ | $Y_2=0$ |
|---|---|---|
| $Y_1=1$ | 0.30 | 0.20 |
| $Y_1=0$ | 0.15 | 0.35 |

于是 $E[Y_2]=0.30+0.15=0.45$，$E[Y_1]=0.50$，$Y_1$ 与 $Y_2$ 正相关。

### MCAR

令 $\Pr(R=1\mid Y_1,Y_2)=0.7$。观测到的 $Y_2=1$ 的质量是 $0.7\times(0.30+0.15)=0.315$，观测总质量 $0.7$，所以

$$
E[Y_2\mid R=1]=\frac{0.315}{0.7}=0.45.
$$

无偏。完整病例是随机样本。

### MAR

令 $\Pr(R=1\mid Y_1=1)=0.9$，$\Pr(R=1\mid Y_1=0)=0.5$。观测总质量

$$
0.9\times(0.30+0.20)+0.5\times(0.15+0.35)=0.45+0.25=0.70.
$$

观测到的 $Y_2=1$ 的质量

$$
0.9\times0.30+0.5\times0.15=0.27+0.075=0.345.
$$

所以

$$
E[Y_2\mid R=1]=\frac{0.345}{0.70}=0.4929,
$$

偏倚 $+0.0429$。为什么偏高？因为 $Y_2$ 与 $Y_1$ 正相关，而 $Y_1=1$ 的人更容易被观测，于是观测样本里 $Y_1=1$ 的比例从 0.5 升到 $0.45/0.70=0.643$，把 $Y_2$ 的均值也拉高了。完整病例分析在这里无效。

但 MAR 下 IPW 可以修正。用 $w=1/\Pr(R=1\mid Y_1)$：

$$
\hat E_{\mathrm{IPW}}[Y_2]
=\frac{\sum_{\text{四格}}p\,r\,w\,y_2}{\sum_{\text{四格}}p\,r\,w}
=\frac{0.30+0.15}{0.5+0.5}=0.45.
$$

分子之所以等于 $E[Y_2]$，是因为 $r\,w=1$ 在每个格子里都成立（$r=\Pr(R=1\mid Y_1)$）。这是 Horvitz–Thompson 的恒等式，不是巧合。

### MNAR

令

$$
\Pr(R=1\mid Y_1,Y_2)=\operatorname{logit}^{-1}(a+0.8Y_1+1.2Y_2),
$$

并选 $a$ 使总观测比例仍为 0.70（数值解 $a\approx-1.183$）。此时 $\Pr(R=1\mid Y_1=1,Y_2=1)$ 最高，$\Pr(R=1\mid Y_1=0,Y_2=0)$ 最低。完整病例均值

$$
E[Y_2\mid R=1]=0.5454,
$$

偏倚 $+0.0954$，约为 MAR 情形两倍。若仍只用 $Y_1$ 建权重，IPW 得到 $0.5249$，偏倚 $+0.0749$：加权能抵掉一部分「$Y_1$ 选择」的偏倚，但抵不掉「$Y_2$ 直接选择」的部分。**权重模型漏掉一个预测缺失的变量，IPW 就不相合。**

### 单调退出模拟

$N=20000$，$Y_{it}=0.5(t-1)+b_i+\varepsilon_{it}$，$b_i\sim N(0,1)$，$\varepsilon_{it}\sim N(0,1)$。第 1 次测量后退出风险 $\operatorname{logit}^{-1}(-2.2+0.9Y_1)$，第 2 次后 $\operatorname{logit}^{-1}(-2.2+0.9(Y_2-0.5))$。两次风险都依赖刚观测到的应答，属于 MAR。

结果（R 复算）：

- 全数据 $E[Y_2]=0.4970$；可用数据 $0.3859$；完整病例 $0.1784$；IPW $0.4958$。
- 第 3 次：全数据 $0.8077$；可用数据（此时即可用者=完整病例）$0.8077$？注意这里显示的是**未加权**的 $0.8077$——这个数字看起来等于真值，是巧合：第 3 次只在完整者中观测，而完整者的 $Y_3$ 均值恰好接近全数据。IPW 给出 $1.0126$，与真值 $0.8077$ 相差 $0.20$，主要来自少数极大权重（99% 分位 3.50，最大 15.06）。这个例子提醒：**IPW 在重尾权重下方差很大**，单次实现可能偏离；实际分析要报告权重分布与有效样本量。

（更细的解释见下面的「R 复算」结果解读。这里先强调：可用数据与完整病例的偏倚方向由「谁更容易退出」决定，不由缺失比例决定。）

---

## 案例：一个抗抑郁药试验的退出

> 教学构造，非原书数据。原书第 1 章没有受试者级数据；这个案例只用于演示机制语言。

某抗抑郁药试验，计划在第 0、2、4、6、8 周测量 HAMD 评分。设 $Y_{it}$ 为第 $t$ 次评分，$X_i$ 为基线严重度与治疗组。三种可能的退出机制：

1. **MCAR**：因中心搬迁、节假日等与研究结局无关的原因错过随访。完整病例分析无偏但损失样本。
2. **MAR**：病情改善慢的患者更容易退出，而「改善慢」可以从已观测的前几次评分看出来。给定已观测评分后，退出与未观测的未来评分无关。此时完整病例分析会高估疗效（留下的是改善快的人），但似然方法或 IPW 可以修正。
3. **NMAR**：患者因为「最近一次评分虽然还行，但自己感觉越来越差」而退出——退出依赖于未观测的主观恶化。观测数据无法区分这与 MAR；必须做敏感性分析。

这个案例的教学点是：**同一个试验，三种机制对应三套不同的分析语言与不同的结论强度**。看到「退出率 20%」不能直接判断偏倚大小；要问「谁退了」。

---

## R 复算

脚本 `code/chapter-01.R`，R 4.6.0，base R，无额外包。所有模拟为教学构造。以下为实际运行输出（`Rscript code/chapter-01.R`，exit 0）：

```text
== 1. 2x2 列联表的精确计算：三种机制下的完整病例均值 ==
MCAR : E[Y2]=0.4500  E[Y2|R=1]=0.4500  偏倚=+0.0000  观测比例=0.700
MAR  : E[Y2]=0.4500  E[Y2|R=1]=0.4929  偏倚=+0.0429  观测比例=0.700
MNAR : E[Y2]=0.4500  E[Y2|R=1]=0.5454  偏倚=+0.0954  观测比例=0.700

-- 只用 Y1 的响应模型做 IPW：w = 1/P(R=1|Y1)，每个机制用各自的真实权重 --
MCAR : P(R=1|Y1=1)=0.700, P(R=1|Y1=0)=0.700  IPW 估计=0.4500  偏倚=+0.0000
MAR  : P(R=1|Y1=1)=0.900, P(R=1|Y1=0)=0.500  IPW 估计=0.4500  偏倚=+0.0000
MNAR : P(R=1|Y1=1)=0.810, P(R=1|Y1=0)=0.590  IPW 估计=0.5249  偏倚=+0.0749

== 2. 单调退出：可用数据、完整病例与 IPW ==
D 的分布（2=第 1 次后退出，3=第 2 次后退出，4=完整）：

    2     3     4 
 2998  2407 14595 

真实（全数据）均值: Y2=0.4970, Y3=0.8077
第 2 次：可用数据=0.3859，完整病例=0.1784
第 3 次：可用数据=0.8077
IPW：第 2 次=0.4958，第 3 次=1.0126
权重分位数（第 3 次）：50%=1.21  90%=1.80  99%=3.50  最大=15.06

== 3. EM 的条件均值填补 vs 多重填补 ==
全数据：mean=-0.0139, sd=1.0159
完整病例：mean=-0.0395, sd=1.0617, n=202
条件均值填补后：mean=-0.0176, sd=0.9791（sd 被压低）
MI（m=20）：估计=-0.0130, SE=0.0657, 95% CI=[-0.1417, 0.1158]
全数据均值=-0.0139；完整病例均值=-0.0395
```

### 结果解读

**第 1 部分：精确计算。** 三种机制的总观测比例都调在 0.70，所以偏倚差异完全来自「谁更容易被观测」。MCAR 无偏；MAR 偏倚 $+0.0429$；MNAR 偏倚 $+0.0954$。IPW 在每个机制下使用各自的**真实**倾向 $P(R=1\mid Y_1)$：MCAR 与 MAR 都精确恢复 0.45，MNAR 只恢复到 0.5249，因为真实倾向还依赖 $Y_2$，而权重模型只用 $Y_1$。这是「权重模型必须正确」的最小反例。

**第 2 部分：单调退出。** $D$ 的分布显示 2998 人第 1 次后退出，2407 人第 2 次后退出，14595 人完整。第 2 次测量的可用数据均值 0.3859、完整病例 0.1784，都远低于全数据 0.4970；IPW 0.4958 基本恢复。第 3 次 IPW 1.0126 偏离真值 0.8077 较多，原因是权重重尾：最大 15.06，99% 分位 3.50。实际分析中应报告权重分布，并考虑稳定化权重或增广 IPW（第 8–9 章）。注意：第 3 次「可用数据」显示 0.8077 并非方法有效，而是这次模拟中完整者的 $Y_3$ 恰好接近全数据；换一个种子可能就偏了。

**第 3 部分：条件均值填补 vs 多重填补。** 全数据 $Y_2$ 均值 $-0.0139$，sd $1.0159$。完整病例（MCAR，n=202）均值 $-0.0395$，偏差来自抽样。条件均值填补后均值 $-0.0176$，但 sd 降到 $0.9791$——因为缺失值被填成条件均值，完全失去了残差变异。MI（m=20，条件正态抽取）估计 $-0.0130$，SE $0.0657$，95% CI 覆盖全数据均值。这个对比是第 4 部分的核心：**填补要抽签，不能只填均值**。

**代码说明**：第 3 部分的 MI 使用真实条件分布（参数已知），是教学简化；实际 MI 要从参数的后验预测分布抽取，参数不确定性也要传播。第 13 章会讲 MICE 的做法。所有数字都可以用脚本重跑复现（`set.seed(2026)`）。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 1.1　术语辨析</div>
<p>判断下列说法是否正确，并说明理由：(a)「完整数据」就是「完整病例分析所用的数据」；(b) 全数据 $(Y,R)$ 在 $R$ 不全为 1 时不可联合观测；(c) MCAR 下完整病例分析一定比用全部数据有效。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 错。完整数据是「若无缺失本应得到的 $Y$」，是假想对象；完整病例分析是只保留所有分量都观测到的个体的分析，是实际样本。(b) 对。$Y^{m}$ 永远观测不到，所以 $(Y,R)$ 不能联合观测。(c) 错。MCAR 下完整病例分析无偏，但丢弃了部分观测，效率低于使用全部可用数据的方法（如似然、MI）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.2　写出定义式</div>
<p>用条件分布写出 MCAR、MAR、NMAR 的定义，并说明三者的嵌套关系。若有人证明「数据不是 MCAR」，能否推出「数据是 MAR」？</p>
<details><summary>展开答案</summary>
<div>
<p>MCAR：$\Pr(R\mid Y^{o},Y^{m},X)=\Pr(R)$；MAR：$=\Pr(R\mid Y^{o},X)$；NMAR：条件分布还依赖 $Y^{m}$（直接或通过随机效应）。MCAR $\subset$ MAR $\subset$ NMAR。拒绝 MCAR 只能说明缺失依赖 $Y$ 或 $X$，不能区分 MAR 与 NMAR；MAR 与 NMAR 的区分无法用观测数据一般地检验。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.3　手算偏倚</div>
<p>用教学补充中的 $2\times2$ 表，令 $\Pr(R=1\mid Y_1=1)=0.8$，$\Pr(R=1\mid Y_1=0)=0.4$。求 $E[Y_2\mid R=1]$ 与偏倚；再用 IPW 验证它恢复 $E[Y_2]$。</p>
<details><summary>展开答案</summary>
<div>
<p>观测总质量 $0.8\times0.5+0.4\times0.5=0.6$；$Y_2=1$ 的观测质量 $0.8\times0.30+0.4\times0.15=0.24+0.06=0.30$；$E[Y_2\mid R=1]=0.30/0.6=0.5000$，偏倚 $+0.05$。IPW：$w=1/0.8$ 或 $1/0.4$，分子 $\sum p\,r\,w\,y_2=0.30+0.15=0.45$，分母 $\sum p\,r\,w=0.5+0.5=1$，估计 $0.45$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.4　单调模式</div>
<p>某研究计划测量 4 次。指出下列 $R$ 向量哪些是单调缺失，哪些不是；对单调的写出 $D_i$： (a) $(1,0,1,1)$；(b) $(1,1,0,0)$；(c) $(0,1,0,0)$；(d) $(1,1,1,0)$。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 非单调（缺了又回来）。(b) 单调，$D_i=3$（第 3 次起缺失，即在第 2 与第 3 次之间退出）。(c) 非单调（第 1 次就缺，但第 2 次有）。(d) 单调，$D_i=4$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.5　可忽略的两个条件</div>
<p>「数据 MAR，所以缺失机制可忽略。」这句话缺了什么条件？举一个参数不变异独立的例子，说明后果。</p>
<details><summary>展开答案</summary>
<div>
<p>缺「$\gamma$ 与 $\psi$ 变异独立」。若 $\psi$ 的取值限制 $\gamma$ 的可能范围（例如共享一个参数，或 $\psi$ 是 $\gamma$ 的函数），则 $f(R\mid Y^{o},\psi)$ 不能提到积分外后作为常数忽略，似然不对 $\gamma$ 成比例。此时即使 MAR，也不能直接忽略缺失机制。贝叶斯版本还要求先验独立（Rubin 1976）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.6　为什么 MAR 不可检验</div>
<p>有人提出：「比较完成者与缺失者的基线协变量分布，若相同就说明 MAR。」这个论证错在哪里？在什么额外假定下，这种比较才有意义？</p>
<details><summary>展开答案</summary>
<div>
<p>MAR 说的是给定 $Y^{o}$ 后 $R$ 与 $Y^{m}$ 无关；基线协变量比较只能检验「缺失是否依赖观测变量」，属于 MCAR 的检验思路。若缺失依赖未观测的 $Y^{m}$，基线分布可以完全相同而 MAR 仍不成立。只有在假定机制不是 NMAR（即已经在 MCAR 与 MAR 之间）时，比较不同缺失模式的观测分布才对 MCAR 有意义。原书第 8 页也强调，MCAR 的检验以 MAR 为备择，且以「非 NMAR」为不可验证前提。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.7　三种模型族的识别</div>
<p>对选择模型与模式混合模型，各写出一个分解式，并指出「识别来自哪里」。为什么说参数化选择模型不便于做敏感性分析？</p>
<details><summary>展开答案</summary>
<div>
<p>选择：$f(Y,R)=f(Y)f(R\mid Y)$，识别来自 $f(Y)$ 的参数化与 $R\mid Y$ 对未观测结局依赖形式的假定。模式混合：$f(Y,R)=f(R)f(Y\mid R)$，识别来自跨模式的不可验证联系（除完成者外模式内分布不完全可识别）。参数化选择模型一旦设定，所有参数（包括 $f(Y^{m}\mid Y^{o},R)$ 的参数）都由观测数据识别，没有「自由」的敏感性参数可扫描；半参数选择模型放松 $f(Y)$，让缺失部分不可识别，才能插入敏感性参数。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.8　IPW 的复制直觉</div>
<p>某人在第 2 个时点仍留存的概率 $w_{i2}=0.4$。用「复制」的语言解释 $w_{i2}^{-1}=2.5$ 的含义。若权重从观测数据估计，方差还要考虑什么？</p>
<details><summary>展开答案</summary>
<div>
<p>该个体代表自己 1 次，另代表 $1.5$ 个「历史相同但退出」的个体，共 2.5 份。权重估计带来额外不确定性：$\hat w$ 是估计量，IPW 估计量的方差必须计入 $\hat\pi$ 的抽样误差（影响函数/三明治方差或 bootstrap），否则标准误偏小。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.9　条件均值填补的方差</div>
<p>R 复算第 3 部分中，条件均值填补后 sd 从 1.0159 降到 0.9791，而 MI 的 SE 是 0.0657。解释这两个数字分别反映了什么；为什么 MI 的 SE 不是「填补后数据的 sd」。</p>
<details><summary>展开答案</summary>
<div>
<p>0.9791 是填补后**单个数据集**的样本标准差，它把缺失值固定在条件均值上，丢掉了残差变异，所以低估总体变异。0.0657 是**均值估计的标准误**，由 Rubin 规则合并「填补内方差」与「填补间方差」得到；它估计的是 $\bar Y$ 的抽样不确定性，不是个体观测的 sd。两者量纲与目标不同。MI 的 SE 之所以合理，是因为每次填补都抽取残差，填补间方差反映了缺失值的不确定性。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.10　边界与反例</div>
<p>构造一个例子：数据是 MAR，但完整病例均值恰好等于全数据均值（偏倚为 0）。这说明「MAR 下完整病例分析一定偏倚」这句话哪里不准确？</p>
<details><summary>展开答案</summary>
<div>
<p>取 $Y_1$ 与 $Y_2$ 独立，缺失只依赖 $Y_1$。此时 $E[Y_2\mid R=1]=E[Y_2\mid Y_1\text{ 的某个选择}]=E[Y_2]$，完整病例均值无偏，但数据仍是 MAR（$R$ 依赖 $Y_1$）。所以准确说法是：MAR 下完整病例分析**一般**有偏，偏倚大小取决于缺失机制与结局的关联；不能保证无偏。反过来，MCAR 下完整病例分析无偏但是有抽样波动。</p>
</div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 缺失数据 | missing data | 计划测量未获得 |
| 不完全数据 | incomplete data | 强调计划内测量缺失，区别于设计性非平衡 |
| 完整数据 | complete data | 若无缺失本应得到的 $Y$，假想对象 |
| 全数据 | full data | $(Y,R)$，$R$ 可观测、$Y$ 部分不可观测 |
| 观测数据 | observed data | $Y^{o}$，$R=1$ 的分量 |
| 缺失数据（子向量） | missing data | $Y^{m}$，$R=0$ 的分量 |
| 应答示性变量 | response indicator | $R_{ij}=1$ 表示观测 |
| 缺失数据机制 | missing data mechanism | $R$ 的条件概率模型 |
| 完全随机缺失 | missing completely at random (MCAR) | $R\perp(Y^{o},Y^{m})$ |
| 随机缺失 | missing at random (MAR) | $R\perp Y^{m}\mid Y^{o}$ |
| 非随机缺失 | not missing at random (NMAR) | $R$ 依赖 $Y^{m}$ |
| 不可忽略缺失 | non-ignorable missingness | NMAR 的另一种说法 |
| 信息性缺失 | informative missingness | 尤其指信息性退出 |
| 可忽略性 | ignorability | MAR + 参数变异独立 |
| 变异独立 | variation independent | 参数空间为乘积空间 |
| 单调缺失 | monotone missingness | 一旦缺失，其后全缺 |
| 非单调缺失 | non-monotone missingness | 间断缺失 |
| 退出 | dropout / attrition | 研究完成前退出 |
| 退出指示 | dropout indicator | $D_i$，观测序列长度加 1 |
| 轮换面板 | rotating panel | 按设计轮换，MCAR 的例子 |
| 行政删失 | administrative censoring | 研究到期造成的删失 |
| 协变量依赖缺失 | covariate-dependent missingness | $R\perp Y\mid X$ 但依赖 $X$ |
| 完整病例分析 | complete-case analysis | 只分析无缺失个体 |
| 完成者 | completers | 无缺失的个体 |
| 选择模型 | selection model | $f(Y)f(R\mid Y)$ |
| 模式混合模型 | pattern-mixture model | $f(R)f(Y\mid R)$ |
| 共享参数模型 | shared-parameter model | 通过随机效应联系 |
| 逆概率加权 | inverse probability weighting (IPW) | 以 $1/\Pr(R=1)$ 加权 |
| 倾向评分 | propensity score | 观测/处理概率 |
| 双重稳健 | doubly robust | 两个模型中一个正确即相合 |
| 增广 IPW | augmented IPW (IPWA) | 加入增广项 |
| 多重填补 | multiple imputation (MI) | 抽 $M$ 组缺失值 |
| 条件均值填补 | conditional mean imputation | 用 $E(Y^{m}\mid Y^{o})$ 填，压低方差 |
| 预测均值匹配 | predictive mean matching | MI 的一种抽签方法 |
| 观测数据似然 | observed-data likelihood | 对 $Y^{m}$ 积分后的似然 |
| EM 算法 | EM algorithm | E 步填条件均值，M 步最大化 |

---

## 易错点

1. **把「完整数据」当成「完整病例」**。完整数据是假想的 $Y$，完整病例是分析样本。原书第 6 页专门提醒。
2. **把「全数据」当成「完整数据」**。全数据是 $(Y,R)$；完整数据只是 $Y$。
3. **以为 MCAR 下完整病例分析「更有效」**。MCAR 下它无偏但丢弃数据，效率低于用全部可用数据的方法。
4. **以为 MAR 下完整病例分析「也许还行」**。MAR 下完成者是有偏样本；偏倚方向取决于缺失与结局的关联。
5. **把 MAR 当成「缺失值看起来像观测值」**。MAR 是条件独立，不是边际同分布；按 $Y^{o}$ 分层后才同分布。
6. **忘记「可忽略」的第二部分**。可忽略 = MAR + 参数变异独立；很多教材省略后者，但似然分解需要它。
7. **以为拒绝 MCAR 就证明 MAR**。拒绝 MCAR 只说明有依赖；MAR 与 NMAR 的区分不可检验。
8. **以为 MAR 下只需建模均值**。似然方法需要完整联合分布；协方差误设会让均值趋势有偏。
9. **把 IPW 权重当成已知**。权重通常从数据估计，方差要计入权重估计的不确定性。
10. **在非单调缺失下硬套简单 IPW**。非单调情形的 CAR 假定难以解释，权重构造复杂；原书引用 Rotnitzky (2009) 提醒。
11. **以为参数化选择模型「什么都能估」所以更好**。全参数识别意味着没有自由的敏感性参数，反而不便于敏感性分析。
12. **用条件均值填补后直接算标准误**。条件均值填补压低方差；MI 必须抽签并合并填补间方差。
13. **把「缺失比例」当成偏倚大小**。偏倚取决于谁缺失，不取决于缺多少。
14. **在 NMAR 下只报告一个模型的结果**。NMAR 的识别依赖不可验证假定，必须报告敏感性分析。

---

## 原书问题记录

逐节对照 PDF 物理页 28–47（印刷页 3–22）与译本 `chapter10.html` 后，记录如下：

1. **公式缺失**：译本抽取文本中 (1.1)–(1.5) 的公式体没有以文本形式出现（只余编号或空白），本讲按 PDF 第 32–34 页补全：MCAR 式 (1.1)、协变量依赖式 (1.2)、MAR 式 (1.3)、似然分解式 (1.4)、观测数据似然式 (1.5)。编号与 PDF 一致。
2. **$D_i$ 定义**：译本 1.2 节说 $D_i$ 是「退出所发生时点的指示」，措辞略含混。PDF 第 30 页原文为「$D_i=k$ if the $i$th individual drops out between the $(k-1)$th and $k$th occasion」，即 $D_i$ 是「观测序列长度加 1」，不是「退出时点」本身。本讲按 PDF 表述。
3. **$w_{ij}$ 的乘积**：译本 1.5.2 的公式排版把 $w_{ij}$ 与 $\pi_{ik}$ 拆散；PDF 第 41 页为 $w_{ij}=\prod_{k=1}^{j}(1-\pi_{ik})$。已按 PDF 补全。
4. **「variation independent」译法**：译本作「变分独立」。中文统计文献也常用「变异独立」「参数分离」。本讲保留「变异独立」并注明英文，避免与变分法混淆。
5. **「administrative censoring」译法**：译本作「行政删失」；部分文献作「行政截尾」。两者都指研究到期导致的删失，不是统计意义上的随机截尾。已在术语表注明。
6. **「pattern-mixture」译法**：译本作「模式混合模型」；有的文献作「图案混合模型」「模式混合」。本教程统一用「模式混合模型」。
7. **「shared-parameter」译法**：译本作「共享参数模型」；也有「共享随机效应模型」。本讲说明二者指同一族。
8. **$10\le M\le 25$ 的排版**：译本抽取文本出现「1 0 ≤ M ≤ 2 5」的空格伪影，实际为 $10\le M\le 25$（PDF 第 43 页）。已修正。
9. **1.4 节标题**：译本作「不可忽略缺失的联合模型」，PDF 为「Joint Models for Non-Ignorable Missingness」。语义一致，保留译本标题。
10. **1.3.1 的 MCAR 定义**：译本明确区分了 (1.1) 与 (1.2)，并提到 Little (1995) 的「协变量依赖」；与 PDF 第 32–33 页一致。未发现误译。
11. **「completers」**：译本作「完成者」，有时与「完整病例」混用。本讲统一：完成者=个体，完整病例分析=方法。
12. **页码**：译本元信息「原书第 28–47 页」是 PDF 物理页；纸书印刷页为 3–22。本讲引用印刷页，并在开头注明换算。

未发现需要改动的译文事实性错误；以上主要是公式补全、术语统一与排版伪影。

---

## 复习清单

- [ ] 我能写出 $Y_i$、$Y_i^{o}$、$Y_i^{m}$、$R_i$、$D_i$ 的定义，并说明各自维度。
- [ ] 我能区分完整数据、全数据、完整病例分析。
- [ ] 我能判断一个 $R$ 向量是否单调，并写出对应的 $D_i$。
- [ ] 我能写出 MCAR (1.1)、协变量依赖 (1.2)、MAR (1.3) 三个式子。
- [ ] 我能解释 MCAR 的三个含义（完成者随机样本、$Y^{o}$ 同分布、$Y^{m}$ 与完成者同分布）。
- [ ] 我能解释 MAR 下完成者为什么有偏。
- [ ] 我能写出似然分解 (1.4) 并说明每一步用了什么。
- [ ] 我能说清「可忽略」= MAR + 参数变异独立。
- [ ] 我能解释为什么 MAR 下只需建模 $f(Y\mid X)$，但必须建模整个联合分布。
- [ ] 我能说明为什么 MAR 不能针对一般 NMAR 作经验检验。
- [ ] 我能写出 NMAR 的两种形式：直接依赖 $Y^{m}$，或通过随机效应间接依赖。
- [ ] 我能写出选择模型、模式混合模型、共享参数模型的分解式。
- [ ] 我能说出三族各自的识别来源与主要优缺点。
- [ ] 我能解释为什么参数化选择模型不便于敏感性分析。
- [ ] 我能写出 EM 的 E 步条件均值公式 (1.9)。
- [ ] 我能写出单调退出的 IPW 权重 (1.10) 与 $\pi_{ik}$ 的条件。
- [ ] 我能用「复制」解释 IPW 的直觉。
- [ ] 我能说出 IPW 有效的前提与双重稳健的放松。
- [ ] 我能解释 MI 为什么必须抽签而不是填条件均值。
- [ ] 我能手算 $2\times2$ 表在 MCAR/MAR 下的完整病例均值。
- [ ] 我能解释图 1.1 中颜色深浅与偏倚方向的关系。
- [ ] 我能解释图 1.3 中 β 增大时四条柱子的变化。
- [ ] 我能说出本章 R 复算中 IPW 在 MNAR 下仍有偏的原因。
- [ ] 我能说出条件均值填补 sd 被压低的原因。
- [ ] 我能复述本章的一句话总结。

> **下一讲**：[第 2 章　部分观测数据分析方法的发展与对 ad hoc 方法的评析](02-ad-hoc-methods-history.html) —— 从历史看完整记录、可用记录、LOCF、均值填补等做法在什么条件下有偏，以及为什么需要本章定义的机制语言。
