# 第 10 章　不完全数据的伪似然方法

> 原书第 10 章，印刷页 213–232（PDF 物理页 238–257）。作者：Geert Molenberghs、Michael G. Kenward。
> 本章把**伪似然**（pseudo-likelihood, PL）用于不完全数据：当 $n_i$ 维联合密度难以写出或计算时，用一个由低维边际或条件密度拼成的乘积替代全似然；在 MCAR 下这样做的推断有效，在 MAR 下一般**不**有效，需要用逆概率加权（单重稳健）或再加一个预测未观测结局的模型（双重稳健）来修正。
> 记号沿用原书：$Y_{ij}$ 为第 $i$ 个受试者第 $j$ 次的结局，$\boldsymbol Y_i=(y_{i1},\ldots,y_{in_i})'$，$R_{ij}$ 为观测示性变量，$D_i=1+\sum_j R_{ij}$ 为退出时点；$\boldsymbol\theta=(\boldsymbol\beta',\boldsymbol\alpha')'$ 为测量过程参数，$\boldsymbol\psi$ 为缺失过程参数。

## 学习目标

读完这一讲，你应该能够：

1. 说明伪似然与全似然的区别：为什么用 $f(y_{ij},y_{ik})$ 的乘积替代 $f(y_{i1},\ldots,y_{in_i})$，以及这种替代在计算上换来了什么、在推断上失去了什么。
2. 写出 Arnold–Strauss 的一般定义 (10.2)，并说明全似然是 $\delta_s$ 只取全 1 向量时的特例。
3. 写出伪似然估计的渐近方差 $I_0^{-1}I_1I_0^{-1}$ (10.3)–(10.5)，并解释为什么不能直接用模型基的 $I_0^{-1}$。
4. 写出两两比较伪似然贡献 (10.6) 与全条件伪似然贡献，说明选择边际还是条件路径取决于推断目标。
5. 区分四个朴素估计方程：CC (10.7)、CP (10.8)、AC (10.9)，以及 AC 中「遗孀」（widow）项的倍数 $n_i-d_i+1$。
6. 写出乘积权重 $\pi_i$、$\pi_{ij}$ 与分量退出概率 $p_{i\ell}$ 的定义，以及 IPWCC、IPWCP、IPWAC 三个单重稳健方程 (10.10)–(10.12)。
7. 在单调缺失下把 $\pi_{ijk}$ 化简为 $\pi_{ik}$，并解释 $R_{ijk}\equiv R_{ik}$ 的条件。
8. 写出三个双重稳健方程 (10.13)–(10.15)，并说明「双重稳健」在此处的确切含义：预测模型正确或权重模型正确，二者不必同时成立。
9. 证明或复述三个 DR 版本重合的公共表达式 (10.16)，并说明它为什么**不再需要**缺失模型、却**仍然需要**预测模型。
10. 解释可交换性条件下 (10.15) 的期望为什么消失，从而朴素 AC 在该特殊设定下实际上是双重稳健的。
11. 写出精密度估计 (10.17)–(10.18)，说明为什么 PL 的模型基标准误错误、三明治校正为什么必要。
12. 写出 Bahadur 模型的两两概率 (10.19)–(10.21)，说明为什么 PL 对二元数据特别有吸引力。
13. 写出多元正态模型的条件得分 (10.29)、成对得分 (10.31) 与条件期望 (10.32)–(10.35)，并说明 $n=2$ 且第一个总被观测时 PL 与全似然重合。
14. 复述两个案例研究的结论：甲真菌病试验中 DR 与全似然接近、模型基 SE 只在全似然下适用；镇痛试验中朴素 AC 表现良好是因为可交换性（$p=0.8091$）。
15. 用本章 R 复算的结果说明：完整数据下成对 GLS 与全似然相同、MAR 下 CC/CP 有偏、IPW 修正偏差、三明治 SE 约为模型基 SE 的两倍。

## 先修检查

- **第 7–9 章**：IPW、增强 IPW、双重稳健、三明治方差。本章把第 9 章的 DR 思想搬到「似然本身被替换」的伪似然设定；如果对 $\pi$ 模型与增广项不熟，先回看第 9 章 9.3–9.4。
- **第 3–4 章**：似然、可忽略性、选择模型分解。本章 (10.1) 就是选择模型分解的一次使用。
- **多元正态的条件分布**：若 $\boldsymbol Y\sim N(\boldsymbol\mu,\boldsymbol\Sigma)$，则 $Y_k\mid Y_j=y_j$ 的均值为 $\mu_k+\sigma_{jk}/\sigma_{jj}(y_j-\mu_j)$，方差为 $\sigma_{kk}-\sigma_{jk}^2/\sigma_{jj}$。10.4.4 节完全建立在这个公式上。
- **Bahadur 表示**：二元向量的联合分布可以用边际概率、两两相关与高阶相关显式写出。若没见过，10.4.3 节会从 (10.19) 开始自足地讲。
- **R**：本讲只用 base R 与 `MASS`（`mvrnorm`），不需要 Stata/SAS；`sandwich`、`geepack` 未安装，三明治方差手写。

本章的主线可以概括为一句话：**伪似然把「写不出或算不动的联合似然」换成「写得出、算得快的低维乘积」；代价是 MAR 下的有效性不再自动成立，补救办法是加权（单重稳健）或加权再加预测（双重稳健），而在边际成对似然这一特殊情形，三个 DR 版本会重合成一个只依赖预测模型的简洁表达式。**

---

## 10.1 引言：当联合分布难以写出时

前几章的方法都围绕一个联合密度 $f(\boldsymbol y_i\mid\boldsymbol x_i;\boldsymbol\theta)$ 展开：第 3–4 章用似然，第 5 章用贝叶斯后验，第 7–9 章用 GEE 与 IPW 绕开完整似然。本章走另一条路：**保留似然的形式，但替换似然的因子**。

伪似然的核心想法是：把一个在数值上棘手的联合密度，换成一个由合适因子拼成的较简单函数。两个典型例子：

- 双变量分布 $f(y_1,y_2)$ 可以用 $f(y_1\mid y_2)f(y_2\mid y_1)$ 替代。注意这不是联合密度的正确分解：正确的分解是 $f(y_1\mid y_2)f(y_2)$ 或 $f(y_2\mid y_1)f(y_1)$。$f(y_1\mid y_2)f(y_2\mid y_1)$ 多算了一遍「两个方向的信息」，因此不是任何一个概率密度。
- 三元密度 $f(y_1,y_2,y_3)$ 可以用三个两两边际的乘积 $f(y_1,y_2)f(y_1,y_3)f(y_2,y_3)$ 替代。

这类方法在文献中又叫**复合似然**（composite likelihood）。它与 GEE 的区别值得强调：GEE 替换的是**得分方程**（用工作相关矩阵构造拟得分），伪似然替换的是**似然本身**。因此 PL 的参数解释与全似然完全相同，而且 PL 能直接处理关联结构（Yi, Zeng, and Cook 2011; He and Yi 2011），不像标准 GEE 那样只把关联当作 nuisance。

选择边际还是条件路径，主要取决于推断目标。若关心的是三元关联，两两比较似然就不是合适的选择，因为它根本不包含三阶信息；若要拟合对数线性模型，条件化往往比边际化更容易（10.3.3 节）。计算上的考虑也会影响选择。

**伪似然不等于似然。** 这是全章最重要的警告。Rubin (1976) 的可忽略性条件（MAR + 参数分离）是**充分**条件，不是必要条件；全似然在 MAR 下的有效性来自「观测数据似然正比于完整数据似然」这一事实，而伪似然没有这个事实。所以在 MCAR 下 PL 有效，在 MAR 下一般**不**有效，只有少数特殊情形（如完全可交换性）例外。针对 MAR，本章介绍两条修补路线：

1. Yi, Zeng, and Cook (2011) 的两两似然方法：不对缺失过程建模，而是通过特殊构造绕开 MAR 假定；
2. Molenberghs et al. (2011) 与 Birhanu et al. (2013)：用 IPW 恢复 MAR 下的有效性，并进一步构造双重稳健版本。

本章走第 2 条路线。10.2 节给记号，10.3 节回顾 PL 的一般理论，10.4 节是核心（不完全数据的 PL），10.5 节用两个临床试验做示例。

**作者观点与教学补充的区分**：10.2–10.6 的定义、公式与案例结论均转述原书；标有「教学补充」的段落是本教程加入的解释、数值实验或实践建议。所有模拟数据均标为「教学构造，非原书数据」。

---

## 10.2 记号与概念

设 $Y_{ij}$ 为第 $i$ 个受试者（$i=1,\ldots,N$）在第 $j$ 次观测（$j=1,\ldots,n_i$）的结局，不同受试者相互独立。把结局归入向量 $\boldsymbol Y_i=(y_{i1},\ldots,y_{in_i})'$，并划分为观测部分 $\boldsymbol Y_i^o$ 与缺失部分 $\boldsymbol Y_i^m$。缺失示性变量为

$$
R_{ij}=
\begin{cases}
1,& y_{ij}\ \text{被观测},\\
0,& y_{ij}\ \text{缺失}.
\end{cases}
$$

在纵向研究的退出情形，$\boldsymbol R_i$ 可以由退出时点 $D_i=1+\sum_{j=1}^{n_i}R_{ij}$ 代替。例如 $n_i=4$ 且观测模式为 $(O,O,M,M)$ 时，$D_i=3$；模式 $(O,O,O,O)$ 时 $D_i=5$。

分析不完全数据需要全数据密度 $f(\boldsymbol y_i,\boldsymbol r_i\mid\boldsymbol x_i,\boldsymbol\theta,\boldsymbol\psi)$，其中 $\boldsymbol\theta$ 描述测量过程、$\boldsymbol\psi$ 描述缺失过程。$\boldsymbol\theta$ 进一步分为均值回归参数 $\boldsymbol\beta$ 与关联参数 $\boldsymbol\alpha$。协变量归入 $\boldsymbol x_i$，为简化记号有时省略。全数据密度可以分解为（Rubin 1976; Little and Rubin 2002）：

$$
f(\boldsymbol y_i,\boldsymbol r_i\mid\boldsymbol x_i,\boldsymbol\theta,\boldsymbol\psi)
=f(\boldsymbol y_i\mid\boldsymbol x_i,\boldsymbol\theta)\,f(\boldsymbol r_i\mid\boldsymbol x_i,\boldsymbol y_i,\boldsymbol\psi).
\tag{10.1}
$$

这就是**选择模型分解**：第一个因子是测量过程的边际密度，第二个因子是给定结局后缺失过程的密度。MAR 在本章的表述是：$f(\boldsymbol r_i\mid\boldsymbol x_i,\boldsymbol y_i,\boldsymbol\psi)$ 不依赖于 $\boldsymbol y_i^m$。全似然在 MAR 下之所以有效，是因为对 $\boldsymbol y_i^m$ 积分时，第二个因子可以提到积分号外（在参数分离下），观测数据似然因此正比于完整数据似然。**伪似然没有这个积分结构**，所以 10.4 节必须重新论证。

---

## 10.3 伪似然：定义、两两与全条件

### 10.3.1 定义与性质

设受试者 $i$ 的结局序列长度为 $n_i$。令 $S$ 为全部 $2^{n_i}-1$ 个「仅由 0 与 1 组成、且至少有一个非零分量」的长度 $n_i$ 向量构成的集合。对 $s\in S$，记 $\boldsymbol y_i^{(s)}$ 为与 $s$ 的非零分量对应的子向量，其联合密度为 $f_s(\boldsymbol y_i^{(s)};\boldsymbol\theta)$。选取一组实数 $\delta=\{\delta_s\mid s\in S\}$，至少有一个非零。对数伪似然为

$$
p\ell=\sum_{i=1}^N\sum_{s\in S}\delta_s\ln f_s(\boldsymbol y_i^{(s)};\boldsymbol\theta).
\tag{10.2}
$$

- 若 $s$ 是全 1 向量时 $\delta_s=1$、其余 $\delta_s=0$，得到的就是常规对数似然。
- 若只对两两子向量取 $\delta_s=1$，得到两两比较伪似然（10.3.2）。
- 若对「给定其余分量」的条件密度取权重，得到全条件伪似然（10.3.3）。
- 一般地，只要这些分量来自原分布的边际与条件分布的组合，且满足正则条件，就得到有效的 PL 函数。

在正则条件下，最大化 (10.2) 得到相合、渐近正态的估计量 $\tilde{\boldsymbol\theta}_N$：

$$
\sqrt N(\tilde{\boldsymbol\theta}_N-\boldsymbol\theta_0)
\;\xrightarrow{d}\;
N_p\!\left(\boldsymbol 0,\;
I_0(\boldsymbol\theta_0)^{-1}I_1(\boldsymbol\theta_0)I_0(\boldsymbol\theta_0)^{-1}
\right),
\tag{10.3}
$$

其中

$$
I_{0,k\ell}(\boldsymbol\theta)
=-\sum_{s\in S}\delta_s\,
E_{\boldsymbol\theta}\!\left(
\frac{\partial^2\ln f_s(\boldsymbol y^{(s)};\boldsymbol\theta)}
{\partial\theta_k\,\partial\theta_\ell}
\right),
\tag{10.4}
$$

$$
I_{1,k\ell}(\boldsymbol\theta)
=\sum_{s,t\in S}\delta_s\delta_t\,
E_{\boldsymbol\theta}\!\left(
\frac{\partial\ln f_s(\boldsymbol y^{(s)};\boldsymbol\theta)}{\partial\theta_k}
\frac{\partial\ln f_t(\boldsymbol y^{(t)};\boldsymbol\theta)}{\partial\theta_\ell}
\right).
\tag{10.5}
$$

这里 $I_0$ 不是全似然意义下的 Fisher 信息，$I_1$ 也不是 $I_0$ 的转置；两者的差异正是「重复使用同一份数据」的代价。若把 $I_0^{-1}$ 当方差，会低估不确定性；正确做法是三明治 $I_0^{-1}I_1I_0^{-1}$。这与 GEE 的三明治公式形式相同，但来源不同：GEE 的模型基方差来自工作相关矩阵的误设，PL 的模型基方差来自「把相关单元当成独立重复」的错误假定。

**教学补充（直觉）**：把每一对 $(j,k)$ 想成一条「伪观测」。一个完整序列有 $n_i(n_i-1)/2$ 条伪观测，它们共享原始测量，因而高度相关。$I_1$ 度量这些伪观测得分的实际变异，$I_0$ 度量「若它们独立」时的信息；三明治把前者除以后者，修正重复计数。

### 10.3.2 两两比较伪似然

对非高斯数据，边际模型的全极大似然往往难以施行，$n_i$ 较大时尤其如此。两两比较伪似然把受试者 $i$ 对全似然的贡献 $f(y_{i1},\ldots,y_{in_i})$ 替换为全部两两贡献的乘积：

$$
p\ell_i=\sum_{j<k}\ln f(y_{ij},y_{ik}),
\tag{10.6}
$$

若观测量多于一个；否则 $p\ell_i=f(y_{i1})$。推广到三元及更高阶是直接的。Renard, Molenberghs, and Geys (2004) 把这一特例称为两两比较似然（pairwise likelihood）；le Cessie and van Houwelingen (1991) 与 Geys, Molenberghs, and Lipsitz (1998) 最早把它用于相关二元数据。

两两似然的计算量是 $O(n_i^2)$，而全似然通常是指数或至少是 $O(n_i^3)$ 的数值积分；对于 $n_i$ 大、结局离散的纵向研究，这是决定性的优势。代价是：两两边际只包含到二阶的信息，三阶及更高阶关联被丢弃。

### 10.3.3 全条件伪似然

有些模型（如对数线性模型）用条件化比用边际化更容易。给定

$$
f(y_{ij}\mid y_{ik},k\ne j)
=\frac{f(y_{i1},\ldots,y_{in_i})}
{f(y_{i1},\ldots,y_{i,j-1},y_{i,j+1},\ldots,y_{in_i})}
=\frac{f_{\mathbf 1}(\boldsymbol y_i^{(\mathbf 1)})}
{f_{s_j}(\boldsymbol y_i^{(s_j)})},
$$

全条件似然贡献为

$$
p\ell_i=n_i\cdot\ln f_{\mathbf 1}(\boldsymbol y_i^{(\mathbf 1)})
-\sum_{j=1}^{n_i}\ln f_{s_j}(\boldsymbol y_i^{(s_j)}),
$$

其中 $\mathbf 1$ 是全 1 向量，$s_j$ 是仅在第 $j$ 个分量为 0 的全 1 向量。条件 PL 的其他版本也常见：例如考察全部配对、以其余 $n_i-2$ 个结局为条件。Geys, Molenberghs, and Ryan (1999) 与 Molenberghs et al. (2011) 研究了这些版本在不完全数据下的性质。

### 交互演示：图 10.1　成对似然的配对账本

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 10.1　成对似然的配对账本（n=4）</p>
    <p class="viz-sub">教学构造。选择观测模式与估计方程，观察 (10.7)–(10.11) 实际使用了哪些配对；AC 的「遗孀」项在矩阵对角线上以 × 倍数标出。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="pat101">观测模式（O 观测，M 缺失）</label>
        <select id="pat101">
          <option value="OOOO" selected>O O O O（完成者）</option>
          <option value="OOOM">O O O M（退出于第 4 期）</option>
          <option value="OOMM">O O M M（退出于第 3 期）</option>
          <option value="OMMM">O M M M（仅第 1 期）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="est101">估计方程</label>
        <select id="est101">
          <option value="CC">CC：完整病例 (10.7)</option>
          <option value="CP">CP：完整对 (10.8)</option>
          <option value="AC" selected>AC：可用数据 + 遗孀 (10.9)</option>
          <option value="IPWCP">IPWCP：加权完整对 (10.11)</option>
        </select>
      </div>
    </div>
    <div id="fig101"></div>
    <div class="viz-readout" id="readout101"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>被使用的配对</span>
      <span class="item"><span class="swatch" style="background:var(--surface-2);border:1px solid var(--line)"></span>未使用</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>遗孀单项（数字为倍数）</span>
    </div>
  </div>
</div>
<script>
(function () {
  var PATTERNS = {
    OOOO: [1, 1, 1, 1],
    OOOM: [1, 1, 1, 0],
    OOMM: [1, 1, 0, 0],
    OMMM: [1, 0, 0, 0]
  };

  function init() {
    var host = document.getElementById("fig101");
    var pat = document.getElementById("pat101");
    var est = document.getElementById("est101");
    var readout = document.getElementById("readout101");
    if (!host || !pat || !est || !window.MDM) return;

    function draw() {
      var obs = PATTERNS[pat.value];
      var e = est.value;
      var n = 4;
      var nobs = obs.reduce(function (a, b) { return a + b; }, 0);
      var complete = nobs === n;
      var used = {};
      var widows = [];
      var j, k;
      var key = function (a, b) { return a + "-" + b; };

      if (e === "CC") {
        if (complete) {
          for (j = 1; j < n; j++) for (k = j + 1; k <= n; k++) used[key(j, k)] = true;
        }
      } else if (e === "CP" || e === "IPWCP") {
        for (j = 1; j < n; j++) for (k = j + 1; k <= n; k++) {
          if (obs[j - 1] && obs[k - 1]) used[key(j, k)] = true;
        }
      } else {
        for (j = 1; j < n; j++) for (k = j + 1; k <= n; k++) {
          if (obs[j - 1] && obs[k - 1]) used[key(j, k)] = true;
        }
        var mult = n - nobs;
        if (mult > 0) {
          for (j = 1; j <= n; j++) if (obs[j - 1]) widows.push([j, mult]);
        }
      }

      var C = new MDM.Chart(host, {
        height: 380,
        margin: { top: 26, right: 24, bottom: 66, left: 70 },
        xDomain: [0.4, 4.6],
        yDomain: [0.4, 4.6],
        xTickValues: [1, 2, 3, 4],
        yTickValues: [1, 2, 3, 4],
        xFormat: function (v) { return "k=" + v; },
        yFormat: function (v) { return "j=" + v; },
        xLabel: "后一个时点 k",
        yLabel: "前一个时点 j"
      });
      C.setScales([1], [1]).axes();

      for (j = 1; j < n; j++) for (k = j + 1; k <= n; k++) {
        var on = !!used[key(j, k)];
        C.rect(k - 0.36, j - 0.36, 0.72, 0.72, {
          color: on ? "var(--series-1)" : "var(--surface-2)",
          opacity: on ? 0.18 : 0.75,
          stroke: on ? "var(--series-1)" : "var(--line)",
          strokeWidth: on ? 1.6 : 1,
          radius: 6
        });
        C.text(C.x(k), C.y(j), on ? "y" + j + "y" + k : "—", {
          anchor: "middle", baseline: "middle",
          color: on ? "var(--series-1)" : "var(--ink-3)",
          size: on ? 13 : 12, weight: on ? 600 : 400
        });
        if (on && e === "IPWCP") {
          C.text(C.x(k), C.y(j) + 13, "1/π" + k, {
            anchor: "middle", baseline: "middle",
            color: "var(--series-1)", size: 9
          });
        }
      }

      for (var w = 0; w < widows.length; w++) {
        var jw = widows[w][0], mw = widows[w][1];
        C.rect(jw - 0.30, jw - 0.30, 0.60, 0.60, {
          color: "var(--series-2)", opacity: 0.13,
          stroke: "var(--series-2)", strokeWidth: 1.4, radius: 6
        });
        C.text(C.x(jw), C.y(jw), "×" + mw, {
          anchor: "middle", baseline: "middle",
          color: "var(--series-2)", size: 13, weight: 600
        });
      }

      var npair = Object.keys(used).length;
      var msg = "";
      if (e === "CC" && !complete) {
        msg = "当前模式 " + pat.value + " 有缺失。CC 只使用完整观测的受试者，因此这个受试者贡献 0 个配对、0 个单项：整行被删除。";
      } else if (e === "CC" && complete) {
        msg = "完成者贡献全部 6 个配对：" + "（1,2）（1,3）（1,4）（2,3）（2,4）（3,4）。";
      } else if (e === "AC") {
        msg = "当前模式 " + pat.value + " 使用 " + npair + " 个观测配对";
        if (widows.length) {
          var parts = widows.map(function (x) { return x[1] + "×U(y" + x[0] + ")"; });
          msg += "，外加遗孀单项 " + parts.join("、") +
            "。倍数 n−d+1 等于缺失结局的个数，见 (10.9)。";
        } else {
          msg += "，没有遗孀项（没有缺失）。";
        }
      } else if (e === "IPWCP") {
        msg = "当前模式 " + pat.value + " 使用 " + npair + " 个观测配对，每个配对 (j,k) 乘以 1/π" +
          (npair ? "" : "") + "（π_k 是观测到第 k 期的概率）。IPWCP 不补遗孀，只给现有的配对加权。";
      } else {
        msg = "当前模式 " + pat.value + " 使用 " + npair + " 个观测配对；CP 不要求受试者完全观测，只要求至少有两个配对。";
      }
      readout.innerHTML = msg;

      if (e === "IPWCP" && npair) {
        readout.innerHTML += " 在单调缺失下，π_{jk}=π_k。";
      }
    }

    pat.addEventListener("change", draw);
    est.addEventListener("change", draw);
    draw();
  }

  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 10.1 的读法：先选「O O O M」与「CP」，看第 4 期缺失后，涉及 $k=4$ 的三个配对全部消失；再切换到「AC」，看这三对中的已观测分量以「遗孀」单项补回，倍数等于缺失个数。然后选「O M M M」，比较 CC、CP、AC 的账本：CC 一无所有，CP 一无所有，AC 用 $3\times U(y_1)$ 补回。这个账本解释了为什么 AC 比 CP 更有效率，也解释了为什么 AC 在 MAR 下仍可能有偏：遗孀项的分布与完成者的分布不同。

---

## 10.4 不完全数据的伪似然

### 10.4.1 从朴素估计方程到 IPW 与 DR

在数据不完全时，PL 在 MCAR 下有效，但这一有效性一般不能延伸到 MAR。原因是 10.2 节的积分结构：全似然对 $\boldsymbol y_i^m$ 积分时可以把缺失模型提到积分号外，PL 的乘积结构没有这个性质。少数例外（如完全可交换性）见 Molenberghs et al. (2011)。Parzen et al. (2006) 把 PL 用于结局、协变量与缺失示性变量一起归组的设定；本章沿用 Molenberghs et al. (2011) 与 Birhanu et al. (2013) 的修正路线。

设 $\boldsymbol U$ 为两两伪似然产生的估计方程，满足 $E(\boldsymbol U)=\boldsymbol 0$。先看**朴素**（naive）情形：

$$
\boldsymbol U_{nCC}
=\sum_{i=1}^N \tilde R_i\sum_{j<k}\boldsymbol U_i(y_{ij},y_{ik}),
\tag{10.7}
$$

$$
\boldsymbol U_{nCP}
=\sum_{i=1}^N\sum_{j<k<d_i}\boldsymbol U_i(y_{ij},y_{ik}),
\tag{10.8}
$$

$$
\boldsymbol U_{nAC}
=\sum_{i=1}^N\left[
\sum_{j<k<d_i}\boldsymbol U_i(y_{ij},y_{ik})
+\sum_{j=1}^{d_i-1}(n_i-d_i+1)\,\boldsymbol U_i(y_{ij})
\right],
\tag{10.9}
$$

其中 $\tilde R_i=1$ 表示受试者 $i$ 被完全观测，否则为 0。这三个方程分别对应：

- **CC**（complete cases）：只使用完整观测者的全部配对。
- **CP**（complete pairs）：使用至少有 2 个观测的受试者的全部观测配对。它包含完成者，也包含「至少观测到两个结局」的退出者。
- **AC**（available cases）：在 CP 的基础上，再为每个观测结局补一个**单项**贡献，即所谓「遗孀」（widows）。倍数 $n_i-d_i+1$ 是缺失结局的个数：每个观测结局在完整数据里本应与每个缺失结局组成一对，AC 把这些「残缺的配对」替换为该观测结局的边际得分，故乘以缺失个数。

**一个手算账本**（教学构造）：$n=3$，受试者 A 的模式为 $(O,O,M)$，即 $d_A=3$，缺失 1 个；受试者 B 的模式为 $(O,M,M)$，即 $d_B=2$，缺失 2 个。则

- CC：A、B 都不贡献（都不完整）。
- CP：A 贡献 $U(y_{A1},y_{A2})$；B 不贡献。
- AC：A 贡献 $U(y_{A1},y_{A2})+1\cdot U(y_{A1})+1\cdot U(y_{A2})$；B 贡献 $2\cdot U(y_{B1})$。

注意 B 的遗孀倍数是 2，不是 1；这正是 (10.9) 里容易漏掉的 $(n_i-d_i+1)$。

**单重稳健版本。** 所谓单重稳健（singly robust），指：即使似然函数作为伪似然被误设，只要 IPW 的权重设定正确，估计量在 MAR 下仍相合。设受试者 $i$ 被完全观测的概率、以及被观测至并包括时点 $j$ 的概率分别为

$$
\pi_i=\prod_{\ell=2}^{n_i}(1-p_{i\ell}),
\qquad
\pi_{ij}=\prod_{\ell=2}^{j}(1-p_{i\ell}),
$$

其中 $p_{i\ell}=P(D_i=\ell\mid D_i\ge\ell,\boldsymbol y_{i\bar\ell},\boldsymbol x_{i\bar\ell})$ 是在仍处于研究中的条件下、于时点 $\ell$ 退出的分量概率，条件包括协变量历史与结局历史。于是 (10.7)–(10.9) 的 IPW 版本为

$$
\boldsymbol U_{IPWCC}
=\sum_{i=1}^N\frac{\tilde R_i}{\pi_i}
\sum_{j<k}\boldsymbol U_i(y_{ij},y_{ik}),
\tag{10.10}
$$

$$
\boldsymbol U_{IPWCP}
=\sum_{i=1}^N\sum_{j<k<d_i}
\frac{R_{ijk}}{\pi_{ijk}}\boldsymbol U_i(y_{ij},y_{ik}),
\tag{10.11}
$$

$$
\boldsymbol U_{IPWAC}
=\sum_{i=1}^N\sum_{j<k}\left[
\frac{R_{ij}}{\pi_{ij}}\boldsymbol U_i(y_{ij})
+\frac{R_{ik}}{\pi_{ik}}\boldsymbol U_i(y_{ik}\mid y_{ij})
\right],
\tag{10.12}
$$

其中 $R_{ijk}$ 与 $\pi_{ijk}$ 分别是同时观测到 $y_{ij}$ 与 $y_{ik}$ 的示性变量与概率；$\boldsymbol U_i(y_{ik}\mid y_{ij})$ 是在给定 $y_{ij}$ 的条件下 $y_{ik}$ 的条件得分。单重稳健性由 Molenberghs et al. (2011) 证明。

在**单调缺失或退出**下，只要 $j<k$，就有

$$
R_{ijk}\equiv R_{ik},
\qquad
\pi_{ijk}\equiv\pi_{ik}=\prod_{\ell=2}^{k}(1-p_{i\ell}),
$$

于是 (10.11) 可以写成更简单的形式

$$
\boldsymbol U_{IPWCP}
=\sum_{i=1}^N\sum_{j<k<d_i}
\frac{R_{ik}}{\pi_{ik}}\boldsymbol U_i(y_{ij},y_{ik}).
$$

**双重稳健版本。** 在单重稳健表达式中加入「给定观测结局时未观测结局的条件分布」的预测模型，得到

$$
\begin{aligned}
\boldsymbol U_{IPWCC,dr}
=\sum_{i=1}^N\sum_{j<k}\Bigg[
&\frac{\tilde R_i}{\pi_i}\boldsymbol U_i(y_{ij},y_{ik})\\
&+\left(1-\frac{\tilde R_i}{\pi_i}\right)
E_{\boldsymbol Y^m\mid\boldsymbol Y^o}\boldsymbol U_i(y_{ij},y_{ik})
\Bigg],
\end{aligned}
\tag{10.13}
$$

$$
\begin{aligned}
\boldsymbol U_{IPWCP,dr}
=\sum_{i=1}^N\sum_{j<k<n_i}\Bigg[
&\frac{R_{ijk}}{\pi_{ijk}}\boldsymbol U_i(y_{ij},y_{ik})\\
&+\left(1-\frac{R_{ijk}}{\pi_{ijk}}\right)
E_{\boldsymbol Y^m\mid\boldsymbol Y^o}\boldsymbol U_i(y_{ij},y_{ik})
\Bigg],
\end{aligned}
\tag{10.14}
$$

$$
\begin{aligned}
\boldsymbol U_{IPWAC,dr}
=\sum_{i=1}^N\sum_{j<k}\Bigg[
&\frac{R_{ij}}{\pi_{ij}}\boldsymbol U_i(y_{ij})
+\frac{R_{ik}}{\pi_{ik}}\boldsymbol U_i(y_{ik}\mid y_{ij})\\
&+\left(1-\frac{R_{ij}}{\pi_{ij}}\right)
E_{\boldsymbol Y^m\mid\boldsymbol Y^o}\boldsymbol U_i(y_{ij})\\
&+\left(1-\frac{R_{ik}}{\pi_{ik}}\right)
E_{\boldsymbol Y^m\mid\boldsymbol Y^o}\boldsymbol U_i(y_{ik}\mid y_{ij})
\Bigg].
\end{aligned}
\tag{10.15}
$$

双重稳健性（DR）的含义与第 9 章相同：只要「给定观测结局后未观测结局的条件分布」正确，**或者**「权重模型」正确，二者不必同时成立，估计量在 MAR 下就相合。证明见 Molenberghs et al. (2011)。

**三个 DR 版本重合。** 可以证明 (10.13)–(10.15) 彼此相等：

$$
\begin{aligned}
\boldsymbol U_{IPWCC,dr}
&=\boldsymbol U_{IPWCP,dr}
=\boldsymbol U_{IPWAC,dr}\\
&=\sum_{i=1}^N\Bigg\{
\sum_{j<k<d_i}\boldsymbol U_i(y_{ij},y_{ik})
+\sum_{j=1}^{d_i-1}(n_i-d_i+1)\boldsymbol U_i(y_{ij})\\
&\qquad\qquad
+\sum_{j<d_i\le k}E\left[\boldsymbol U_i(y_{ik}\mid y_{ij})\right]
+\sum_{d_i\le j<k}E\left[\boldsymbol U_i(y_{ij},y_{ik})\right]
\Bigg\}.
\end{aligned}
\tag{10.16}
$$

这个公共表达式包含四个部分，正好对应配对账本里的四种情形：

1. $j<k<d_i$：两个结局都观测，用完整配对得分；
2. $j<d_i$、$k\ge d_i$：第一个观测、第二个缺失，用条件得分 $\boldsymbol U_i(y_{ik}\mid y_{ij})$ 的条件期望；
3. $j,k\ge d_i$：两个都缺失，用配对得分的条件期望；
4. $j<d_i$ 的单项：遗孀项，倍数 $n_i-d_i+1$。

**三个重要推论**（原书明确给出）：

- **不再需要缺失模型。** 在 (10.16) 中权重已经消失，因此不必设定 $p_{i\ell}$ 的参数模型。但**预测模型仍然必要**：第 2、3 部分需要给定观测结局后缺失结局的条件分布。
- **等价性对一般 PL 成立**，不只是两两（伪）似然。
- **可交换性下朴素 AC 实际上是 DR。** 可以证明，在可交换性条件下 (10.15) 中的期望消失，从而使 (10.16) 实质上等价于 (10.9)。直观地说：一个未观测测量值在给定历史下的期望，可以相合地用其在给定历史可观测部分下的期望替代，而后者趋于零。因此在这一特殊设定下，朴素 AC 不仅有效，而且实际上是双重稳健的（Molenberghs et al., 2011）。

**教学补充（10.16 为什么可能）**：对单个受试者，配对得分可以做如下分解：

$$
\boldsymbol U_i(y_{ij},y_{ik})
=\boldsymbol U_i(y_{ij})+\boldsymbol U_i(y_{ik}\mid y_{ij}),
$$

其中第一项是边际得分，第二项是条件得分。于是「观测对」的贡献可以拆成「先观测者的边际项」与「后观测者的条件项」；而「一个观测、一个缺失」的情形，恰好可以用条件期望补上缺失的那个条件项；「两个都缺失」的情形用配对得分的期望。把所有情形按 $D_i$ 分段相加，权重项 $R/\pi$ 与 $(1-R/\pi)$ 在每个分段上分别取 1 与 0 或 0 与 1，最终权重全部消失。这就是 (10.16) 的代数来源，也是「DR 不需要缺失模型」的原因。

**一个容易误解的点**：(10.16) 说「不需要缺失模型」，不等于「不需要任何模型」。它仍然需要预测模型 $E_{\boldsymbol Y^m\mid\boldsymbol Y^o}$；只不过这个预测模型比完整的缺失模型更容易从数据中估计，且不需要对退出机制做参数假定。原书在 10.6 节把这一点列为伪似然 + DR 结合的突出优势。

### 交互演示：图 10.2　六种成对估计量的偏差与 95% 区间

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 10.2　六种成对估计量的偏差与 95% 区间</p>
    <p class="viz-sub">数值来自本章 R 复算第 2 节（单次模拟，N = 5000，n = 4；教学构造，非原书数据）。误差棒为估计值 ± 1.96×三明治 SE；虚线为真值，Oracle 为完整数据的 GLS 估计。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="par102">参数</label>
        <select id="par102">
          <option value="b0" selected>截距 β0（真值 0.5）</option>
          <option value="b1">斜率 β1（真值 1.0）</option>
        </select>
      </div>
    </div>
    <div id="fig102"></div>
    <div class="viz-readout" id="readout102"></div>
  </div>
</div>
<script>
(function () {
  var NAMES = ["CC", "CP", "AC", "IPWCC", "IPWCP", "IPWAC", "Oracle"];
  var DATA = {
    b0: {
      est: [0.8024, 0.7206, 0.4745, 0.4999, 0.4882, 0.4756, 0.4830],
      se:  [0.0202, 0.0178, 0.0164, 0.0269, 0.0215, 0.0170, 0],
      truth: 0.5,
      domain: [0.42, 0.86],
      ticks: [0.45, 0.55, 0.65, 0.75, 0.85],
      label: "β0"
    },
    b1: {
      est: [0.9912, 0.9930, 1.0338, 1.0055, 1.0070, 1.0088, 1.0044],
      se:  [0.0055, 0.0052, 0.0052, 0.0060, 0.0057, 0.0058, 0],
      truth: 1.0,
      domain: [0.975, 1.05],
      ticks: [0.98, 0.99, 1.00, 1.01, 1.02, 1.03, 1.04],
      label: "β1"
    }
  };
  var COLORS = ["var(--series-1)", "var(--series-2)", "var(--series-3)",
                "var(--series-4)", "var(--series-5)", "var(--series-6)",
                "var(--ink-2)"];

  function init() {
    var host = document.getElementById("fig102");
    var par = document.getElementById("par102");
    var readout = document.getElementById("readout102");
    if (!host || !par || !window.MDM) return;

    function draw() {
      var d = DATA[par.value];
      var C = new MDM.Chart(host, {
        height: 360,
        margin: { top: 30, right: 24, bottom: 70, left: 66 },
        xDomain: [-0.6, 6.6],
        yDomain: d.domain,
        yTickValues: d.ticks,
        xTickValues: [0, 1, 2, 3, 4, 5, 6],
        xFormat: function () { return ""; },
        yFormat: function (v) { return MDM.fmt(v, par.value === "b0" ? 2 : 3); },
        yLabel: d.label,
        xLabel: "估计量"
      });
      C.setScales([0, 6], d.domain).axes();

      C.hline(d.truth, {
        color: "var(--line-strong)", dash: "6 4",
        label: "真值 " + MDM.fmt(d.truth, par.value === "b0" ? 1 : 1)
      });

      for (var i = 0; i < 6; i++) {
        var v = d.est[i], s = d.se[i];
        var lo = v - 1.96 * s, hi = v + 1.96 * s;
        C.line([[i, lo], [i, hi]], { color: COLORS[i], width: 2 });
        C.line([[i - 0.14, lo], [i + 0.14, lo]], { color: COLORS[i], width: 2 });
        C.line([[i - 0.14, hi], [i + 0.14, hi]], { color: COLORS[i], width: 2 });
        C.dots([[i, v]], { color: COLORS[i], r: 5 });
        C.text(C.x(i), C.H - C.m.bottom + 22, NAMES[i], {
          anchor: "middle", baseline: "top", color: "var(--ink-2)", size: 12
        });
      }

      C.dots([[6, d.est[6]]], { color: "var(--ink-2)", r: 5, ring: true });
      C.text(C.x(6), C.H - C.m.bottom + 22, "Oracle", {
        anchor: "middle", baseline: "top", color: "var(--ink-2)", size: 12
      });

      var fmt = function (x) { return MDM.fmt(x, par.value === "b0" ? 4 : 4); };
      var msg = "真值 " + fmt(d.truth) + "；Oracle " + fmt(d.est[6]) + "。" +
        "CC 的偏差为 " + fmt(d.est[0] - d.truth) + "，" +
        "CP 为 " + fmt(d.est[1] - d.truth) + "。";
      if (par.value === "b0") {
        msg += " AC 的截距接近真值，但斜率（切到 β1）仍偏离，说明朴素 AC 不是一般相合的。";
      } else {
        msg += " 三个 IPW 版本的斜率都回到 1.006–1.009，接近 Oracle 1.0044。";
      }
      readout.innerHTML = msg;
    }

    par.addEventListener("change", draw);
    draw();
  }

  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 10.2 的读法：先看 $\beta_0$。CC 与 CP 的区间远离真值 0.5，说明 MAR 下朴素估计的偏倚不是抽样误差；AC 的截距虽然靠近真值，但切到 $\beta_1$ 后可见它的斜率是 1.034，明显偏离 1.0——这是「可交换性下 AC 近似有效」在本模拟中只部分成立的证据。三个 IPW 版本的区间都覆盖真值附近，代价是 IPWCC 的区间最宽。Oracle 没有误差棒：它是同一份完整数据的 GLS，代表「如果全部观测」时的效率基准。

### 交互演示：图 10.3　递归预测与 DR 的增广：$E(Y_4)$ 的教学例子

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 10.3　递归 RI/DR 与缺失模型误设：E(Y4)</p>
    <p class="viz-sub">教学构造，非原书数据。n = 4，单调退出，退出风险依赖上一期结局。纵轴为估计值减真值 4.5；切换「缺失模型」看 IPW 与 DR 的差别。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="g103">缺失模型 g（用于 IPW 与 DR 的权重）</label>
        <select id="g103">
          <option value="correct" selected>正确：logit = a_j + 0.8·Y_{j−1}</option>
          <option value="wrong">错误：只含截距（等价于假定 MCAR）</option>
        </select>
      </div>
    </div>
    <div id="fig103"></div>
    <div class="viz-readout" id="readout103"></div>
  </div>
</div>
<script>
(function () {
  var DATA = {
    correct: { cc: 4.7566, ipw: 4.5253, ri: 4.5107, dr: 4.5128 },
    wrong:   { cc: 4.7566, ipw: 4.7566, ri: 4.5107, dr: 4.5772 }
  };
  var NAMES = ["CC", "IPW", "RI", "DR"];
  var COLORS = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];
  var TRUTH = 4.5;

  function init() {
    var host = document.getElementById("fig103");
    var g = document.getElementById("g103");
    var readout = document.getElementById("readout103");
    if (!host || !g || !window.MDM) return;

    function draw() {
      var d = DATA[g.value];
      var vals = [d.cc, d.ipw, d.ri, d.dr];
      var C = new MDM.Chart(host, {
        height: 340,
        margin: { top: 28, right: 22, bottom: 64, left: 70 },
        xDomain: [-0.5, 3.5],
        yDomain: [-0.05, 0.30],
        yTicks: 5,
        xTickValues: [0, 1, 2, 3],
        xFormat: function () { return ""; },
        yFormat: function (v) { return MDM.fmt(v, 2); },
        yLabel: "估计值 − 4.5",
        xLabel: "估计量"
      });
      C.setScales([0, 3], [-0.05, 0.30]).axes();
      C.hline(0, { color: "var(--line-strong)", dash: "none" });

      for (var i = 0; i < 4; i++) {
        var b = vals[i] - TRUTH;
        C.rect(i - 0.30, 0, 0.60, b, {
          color: COLORS[i], opacity: 0.9, radius: 3
        });
        C.text(C.x(i), C.y(b) + (b >= 0 ? -8 : 14), MDM.fmt(b, 4), {
          anchor: "middle", baseline: b >= 0 ? "bottom" : "top",
          color: "var(--ink)", size: 11
        });
        C.text(C.x(i), C.H - C.m.bottom + 22, NAMES[i], {
          anchor: "middle", baseline: "top", color: "var(--ink-2)", size: 12
        });
      }

      var msg = "真值 4.5000。";
      if (g.value === "correct") {
        msg += " g 正确时：CC 偏差 " + MDM.fmt(d.cc - TRUTH, 4) +
          "；IPW " + MDM.fmt(d.ipw - TRUTH, 4) +
          "；RI " + MDM.fmt(d.ri - TRUTH, 4) +
          "；DR " + MDM.fmt(d.dr - TRUTH, 4) + "。四个估计量都接近真值。";
      } else {
        msg += " g 只含截距时，IPW 的权重不随 Y_{j−1} 变化，等价于 CC，偏差 " +
          MDM.fmt(d.ipw - TRUTH, 4) + "；DR 仍用递归预测模型，偏差降到 " +
          MDM.fmt(d.dr - TRUTH, 4) + "，但没有完全消除——DR 的相合性是渐近的。";
      }
      readout.innerHTML = msg;
    }

    g.addEventListener("change", draw);
    draw();
  }

  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 10.3 的读法：正确 $g$ 下，IPW、RI、DR 都贴近 0；把 $g$ 换成只含截距后，IPW 立刻退化为 CC（偏差 +0.2566），而 DR 仍借递归预测把偏差压到 +0.0772。这个图说明两点：DR 的「或」逻辑在有限样本中是渐进的；以及「不需要缺失模型」的代价是「必须有足够好的预测模型」。

### 10.4.2 精密度估计

对单重稳健与双重稳健版本 (10.10)–(10.15)，当为退出设定参数模型时，估计 $\boldsymbol\psi$ 所引入的不确定性也必须计入。设 $\boldsymbol U=\sum_{i=1}^N\boldsymbol V_i(\boldsymbol\theta)$，$\boldsymbol\psi$ 由得分或估计方程 $\boldsymbol W=\sum_{i=1}^N\boldsymbol W_i(\boldsymbol\psi)$ 估计。受试者 $i$ 的整体得分为 $\boldsymbol S_i=(\boldsymbol V_i',\boldsymbol W_i')'$。方差-协方差矩阵的渐近形式可由 $\hat I_0^{-1}\hat I_1\hat I_0^{-1}$ 相合估计，其中

$$
I_0=\sum_{i=1}^N
\begin{pmatrix}
\dfrac{\partial \boldsymbol V_i}{\partial\boldsymbol\theta}
& \dfrac{\partial \boldsymbol V_i}{\partial\boldsymbol\psi}\\[2mm]
\boldsymbol 0 & \dfrac{\partial \boldsymbol W_i}{\partial\boldsymbol\psi}
\end{pmatrix},
\qquad
I_1=\sum_{i=1}^N\boldsymbol S_i(\hat{\boldsymbol\theta},\hat{\boldsymbol\psi})
\boldsymbol S_i(\hat{\boldsymbol\theta},\hat{\boldsymbol\psi})'.
\tag{10.17}
$$

对双重稳健情形，由 (10.16) 可知并不需要显式的退出模型，因此对 $I_0$、$I_1$ 的这些修正实际上可能没有必要。于是

$$
I_0=\sum_{i=1}^N\frac{\partial \boldsymbol V_i}{\partial\boldsymbol\theta},
\qquad
I_1=\sum_{i=1}^N\boldsymbol S_i(\hat{\boldsymbol\theta})
\boldsymbol S_i(\hat{\boldsymbol\theta})'.
\tag{10.18}
$$

朴素版本（估计方程中不使用任何加权）也适用 (10.18)。另可参见 Bang and Robins (2005) 与 Rotnitzky (2009)。

**为什么模型基标准误一定错。** 在 PL 中，一个完整序列的每个测量都出现在 $n_i-1$ 个配对里（$n_i=7$ 时是 6 个）。若把每个配对当成独立重复，信息被重复计算，标准误被压低。原书在甲真菌病案例中给出直接证据：全似然的模型基 SE 与经验校正 SE 接近，而 PL 的模型基 SE 明显偏小；加权分析中把权重视为「受试者或配对层面的重复」也是错的。**结论：PL 与 IPW-PL 的推断必须用三明治（或等价的经验校正）标准误。**

### 10.4.3 二元数据的边际伪似然

设有多元二元数据的模型。Bahadur (1961) 用边际相关处理关联，记

$$
\nu_{ij}=P(Y_{ij}=1),\qquad
\nu_{ijk}=P(Y_{ij}=1,Y_{ik}=1),\qquad
\nu_{ik\mid j}=P(Y_{ik}=1\mid y_{ij}=\ell)\ (\ell=0,1).
$$

两两 Bahadur 概率为

$$
\nu_{ijk}
=\nu_{ij}\nu_{ik}\left[
1+\rho_{ijk}
\frac{1-\nu_{ij}}{\sqrt{\nu_{ij}(1-\nu_{ij})}}
\frac{1-\nu_{ik}}{\sqrt{\nu_{ik}(1-\nu_{ik})}}
\right].
\tag{10.19}
$$

这里 $\rho$ 参数同时刻画两两与更高阶相关。多元 Bahadur 模型写成 $f(\boldsymbol y_i)=f_1(\boldsymbol y_i)c(\boldsymbol y_i)$，其中

$$
f_1(\boldsymbol y_i)=\prod_{j=1}^{n_i}\nu_{ij}^{y_{ij}}(1-\nu_{ij})^{1-y_{ij}},
\tag{10.20}
$$

$$
c(\boldsymbol y_i)=1+\sum_{j_1<j_2}\rho_{j_1j_2}e_{ij_1}e_{ij_2}
+\sum_{j_1<j_2<j_3}\rho_{j_1j_2j_3}e_{ij_1}e_{ij_2}e_{ij_3}
+\cdots+\rho_{j_1j_2\cdots j_{n_i}}e_{ij_1}e_{ij_2}\cdots e_{ij_{n_i}},
\tag{10.21}
$$

而

$$
e_{ij}=\frac{y_{ij}-\nu_{ij}}{\sqrt{\nu_{ij}(1-\nu_{ij})}}.
$$

模型有简洁的闭式，但参数空间上的约束强烈且难以处理——无论完全一般形式还是二阶形式（三阶及以上相关设为零）。这正是伪似然有吸引力的地方：两两对数似然的通用贡献为

$$
\begin{aligned}
p\ell_{ijk}
={}&y_{ij}y_{ik}\ln\nu_{ijk}
+y_{ij}(1-y_{ik})\ln(\nu_{ij}-\nu_{ijk})\\
&+(1-y_{ij})y_{ik}\ln(\nu_{ik}-\nu_{ijk})
+(1-y_{ij})(1-y_{ik})\ln(1-\nu_{ij}-\nu_{ik}+\nu_{ijk}).
\end{aligned}
$$

令 $\boldsymbol\theta=(\boldsymbol\beta',\boldsymbol\alpha')'$，$\nu_{ij}=\nu_{ij}(\boldsymbol\beta)$，关联参数是 $\boldsymbol\alpha$ 的函数，因此 $\nu_{ijk}=\nu_{ijk}(\boldsymbol\beta,\boldsymbol\alpha)$。对得分的两两贡献与条件贡献为

$$
\begin{aligned}
\boldsymbol U_{ijk}
={}&\frac{y_{ij}y_{ik}}{\nu_{ijk}}
\frac{\partial \nu_{ijk}}{\partial\boldsymbol\theta}
+\frac{y_{ij}(1-y_{ik})}{\nu_{ij}-\nu_{ijk}}
\frac{\partial(\nu_{ij}-\nu_{ijk})}{\partial\boldsymbol\theta}\\
&+\frac{(1-y_{ij})y_{ik}}{\nu_{ik}-\nu_{ijk}}
\frac{\partial(\nu_{ik}-\nu_{ijk})}{\partial\boldsymbol\theta}
+\frac{(1-y_{ij})(1-y_{ik})}{1-\nu_{ij}-\nu_{ik}+\nu_{ijk}}
\frac{\partial(1-\nu_{ij}-\nu_{ik}+\nu_{ijk})}{\partial\boldsymbol\theta},
\end{aligned}
\tag{10.22}
$$

$$
\begin{aligned}
\boldsymbol U_{ik\mid j}
={}&\frac{y_{ij}y_{ik}\nu_{ij}}{\nu_{ijk}}
\frac{\partial}{\partial\boldsymbol\theta}\left(\frac{\nu_{ijk}}{\nu_{ij}}\right)
+\frac{y_{ij}(1-y_{ik})\nu_{ij}}{\nu_{ij}-\nu_{ijk}}
\frac{\partial}{\partial\boldsymbol\theta}\left(\frac{\nu_{ij}-\nu_{ijk}}{\nu_{ij}}\right)\\
&+\frac{(1-y_{ij})y_{ik}(1-\nu_{ij})}{\nu_{ik}-\nu_{ijk}}
\frac{\partial}{\partial\boldsymbol\theta}\left(\frac{\nu_{ik}-\nu_{ijk}}{1-\nu_{ij}}\right)\\
&+\frac{(1-y_{ij})(1-y_{ik})(1-\nu_{ij})}{1-\nu_{ij}-\nu_{ik}+\nu_{ijk}}
\frac{\partial}{\partial\boldsymbol\theta}\left(\frac{1-\nu_{ij}-\nu_{ik}+\nu_{ijk}}{1-\nu_{ij}}\right).
\end{aligned}
\tag{10.23}
$$

它们对 $y_{ij}$、$y_{ik}$ 与 $y_{ij}y_{ik}$ 是线性的，所以计算条件期望时只需知道这些量的条件概率：

$$
\nu_{ij\mid\bar d}=\frac{\nu_{ij\bar d}}{\nu_{i\bar d}},
\qquad
\nu_{ijk\mid\bar d}=\frac{\nu_{ij\bar d k}}{\nu_{i\bar d}},
\tag{10.24}
$$

其中 $\bar d$ 指下标集合 $(1,2,\ldots,d-1)$，对应 $\boldsymbol y$ 的可观测部分。把 (10.22)、(10.23) 与 (10.24) 结合，得到 (10.25) 与 (10.26)。

所有涉及 $\bar d$ 的概率都可能是高维的，并来自多元 Bahadur 模型。原书给出三条替代路线：

1. 直接使用单重稳健版本，避开这些高维期望；
2. 用简单模型替代期望，例如把 $E_{\boldsymbol Y_i^m\mid\boldsymbol y_i^o}(y_{ij})$ 写成标准 logistic 模型，在现有协变量上补充 $\boldsymbol y_{i\bar d}$；对 $E(y_{ij}y_{ik})$ 则可用两两模型加协变量；
3. 利用离散分布的经典定义直接计算：

$$
E(\boldsymbol U_{ijk})
=\sum_{y_{ij}=0}^1\sum_{y_{ik}=0}^1
\boldsymbol U_i(y_{ij},y_{ik})P(Y_{ij}=y_{ij},Y_{ik}=y_{ik}),
\tag{10.27}
$$

$$
E(\boldsymbol U_{ik\mid j})
=\sum_{y_{ik}=0}^1
\boldsymbol U_i(y_{ik}\mid y_{ij})P(Y_{ik}=y_{ik}\mid Y_{ij}=y_{ij}).
\tag{10.28}
$$

**教学数值例**（本章 R 复算第 3 节）：取 $\nu_1=0.3$、$\nu_2=0.4$、$\rho=0.2$，由 (10.19) 得到 $2\times2$ 联合概率

| $Y_1\backslash Y_2$ | 0 | 1 |
|---|---|---|
| 0 | 0.4649 | 0.2351 |
| 1 | 0.1351 | 0.1649 |

总和为 1.0000；$P(Y_2=1\mid Y_1=0)=0.3359$，$P(Y_2=1\mid Y_1=1)=0.5497$。DR 版本 (10.25)–(10.28) 就是用这些条件概率替换缺失的 $y_{ij}$、$y_{ik}$。这个例子可以手算验证，也是理解 (10.27)–(10.28) 的最短路径。

### 10.4.4 多元正态模型

多元正态的参数通常用全极大似然容易估计，但为这一设定发展 PL 仍有价值：估计方程有闭式，且在高维问题、协方差结构存疑等情形，PL 相对全似然有实际优势。

设 $\boldsymbol Y_i\sim N(\boldsymbol\mu,\boldsymbol\Sigma)$。记 $\mu_j$ 为 $\boldsymbol\mu$ 的元素，$\sigma_{jk}$ 为 $\boldsymbol\Sigma$ 的元素，条件均值与条件方差为 $\mu_{k\mid j}$、$\sigma_{kk\mid j}$。暂时省略下标 $i$，对观测值写出得分：

$$
\boldsymbol U(y_k\mid y_j)
=\frac{\partial(\mu_{k\mid j},\sigma_{kk\mid j})}{\partial(\mu_j,\mu_k,\sigma_{jj},\sigma_{jk},\sigma_{kk})}
\cdot
\frac{\partial\ln\phi(y_k\mid y_j;\mu_{k\mid j},\sigma_{kk\mid j})}
{\partial(\mu_{k\mid j},\sigma_{kk\mid j})},
\tag{10.29}
$$

其中 $\phi(\cdot)$ 是正态密度，均值与方差为

$$
\mu_{k\mid j}=\mu_k+\frac{\sigma_{jk}}{\sigma_{jj}}(y_j-\mu_j),
\qquad
\sigma_{kk\mid j}=\frac{\sigma_{jj}\sigma_{kk}-\sigma_{jk}^2}{\sigma_{jj}}.
$$

(10.29) 中唯一的随机项是条件残差及其平方。在给定观测结局的条件下取期望，就得到 (10.30)：第一个分量用 $E(Y_k-\mu_{k\mid j}\mid\boldsymbol y_{\bar d})$，第二个分量用 $E[(Y_k-\mu_{k\mid j})^2\mid\boldsymbol y_{\bar d}]$；这两个期望由下面的 (10.32)–(10.33) 给出。转向另一个期望，配对得分为

$$
\boldsymbol U(y_j,y_k)
=\frac{\partial\ln\phi(y_j,y_k;\mu_j,\mu_k,\sigma_{jj},\sigma_{jk},\sigma_{kk})}
{\partial(\mu_j,\mu_k,\sigma_{jj},\sigma_{jk},\sigma_{kk})}
=
\begin{pmatrix}
\Sigma^{-1}(\boldsymbol y-\boldsymbol\mu)\\
h_{jj}+Q_{jj}\\
h_{jk}+Q_{jk}\\
h_{kk}+Q_{kk}
\end{pmatrix},
\tag{10.31}
$$

其中

$$
h_{jj}=-\frac{1}{2}\frac{\sigma_{kk}}{\varphi},\quad
h_{jk}=\frac{\sigma_{jk}}{\varphi},\quad
h_{kk}=-\frac{1}{2}\frac{\sigma_{jj}}{\varphi},\quad
\varphi=\sigma_{jj}\sigma_{kk}-\sigma_{jk}^2,
$$

$$
Q_{\sigma}=\frac12(\boldsymbol y-\boldsymbol\mu)'\Sigma^{-1}S_\sigma\Sigma^{-1}(\boldsymbol y-\boldsymbol\mu),
$$

而 $S_{jj}$、$S_{jk}$、$S_{kk}$ 是三个 $2\times2$ 选择矩阵（分别在 $(1,1)$、$(1,2)$、$(2,2)$ 位置放 1）。为计算 (10.31) 的期望，需要

$$
E(\boldsymbol Y\mid\boldsymbol y_{\bar d})
=\boldsymbol\mu_{jk}^c
=\boldsymbol\mu+\Sigma_{jk,\bar d}\Sigma_{\bar d,\bar d}^{-1}
(\boldsymbol y_{\bar d}-\boldsymbol\mu_{\bar d}),
\tag{10.32}
$$

$$
\operatorname{var}(\boldsymbol Y\mid\boldsymbol y_{\bar d})
=\Sigma_{jk,jk}
-\Sigma_{jk,\bar d}\Sigma_{\bar d,\bar d}^{-1}\Sigma_{\bar d,jk},
\tag{10.33}
$$

于是

$$
E\left[\boldsymbol U(y_j,y_k)\mid\boldsymbol y_{\bar d}\right]
=
\begin{pmatrix}
\Sigma_{jk}^{-1}\Sigma_{jk,\bar d}\Sigma_{\bar d,\bar d}^{-1}(\boldsymbol y_{\bar d}-\boldsymbol\mu_{\bar d})\\
h_{jj}+E[Q_{jj}\mid\boldsymbol y_{\bar d}]\\
h_{jk}+E[Q_{jk}\mid\boldsymbol y_{\bar d}]\\
h_{kk}+E[Q_{kk}\mid\boldsymbol y_{\bar d}]
\end{pmatrix},
\tag{10.34}
$$

其中代数运算给出

$$
E[Q_\sigma\mid\boldsymbol y_{\bar d}]
=\frac12\operatorname{tr}\Big\{
\Sigma_{jk,jk}^{-1}S_\sigma\Sigma_{jk,jk}^{-1}
\Big[\Sigma_{jk,jk}
+\Sigma_{jk,\bar d}\Sigma_{\bar d,\bar d}^{-1}
\big((\boldsymbol y_{\bar d}-\boldsymbol\mu_{\bar d})(\boldsymbol y_{\bar d}-\boldsymbol\mu_{\bar d})'
-\Sigma_{\bar d,\bar d}\big)
\Sigma_{\bar d,\bar d}^{-1}\Sigma_{\bar d,jk}
\Big]\Big\}.
\tag{10.35}
$$

**两个测量的特殊情形。** 若 $n_i=2$、第一个测量总被观测，则 $\bar d=1$，(10.30) 中的两个期望都化为 0，从而

$$
E_{\boldsymbol y^m\mid\boldsymbol y^o}\boldsymbol U(y_2\mid y_1)
=E_{y_2\mid y_1}\boldsymbol U(y_2\mid y_1)=\boldsymbol 0,
$$

这正是应有之义：在这一简单情形下伪似然与全似然重合。更一般地，完整数据下的两两得分之和等于全似然得分（每个受试者的所有配对得分相加，恰好还原联合得分），所以两两 GLS 与全似然 GLS 的点估计相同；差别只在方差估计。本章 R 复算第 1 节用一个 $n=5$ 的例子验证了这一点：点估计完全一致，三明治 SE 与全似然 SE 接近，而「配对独立」的模型基 SE 明显偏小。

---

## 10.5 案例研究

### 10.5.1 一项甲真菌病临床试验

数据来自一项随机、双盲、平行组研究，比较两种口服疗法（编码 A、B）治疗趾甲皮肤癣菌性甲真菌病（TDO），详见 De Backer et al. (1996)；另见 Verbeke and Molenberghs (2000) 与 Molenberghs and Verbeke (2005)。试验比较连续 12 周 A 或 B 的疗效与安全性。本章使用 A 组 146 名、B 组 148 名患者的数据，大拇趾甲为目标趾甲；患者在 0、1、2、3、6、9、12 个月评估。反应变量为未受累趾甲长度（mm），从甲床量到受感染部分。

研究设计与数据类型足够简单，可以施行全似然，这为比较提供了基准。作者使用了几种两两边际似然，特别是 10.4.4 节的多元正态版本。对未受累趾甲长度 $Y_{ij}$ 设定线性混合效应模型：

$$
Y_{ij}\mid b_i
\sim N\big(b_i+\beta_0 I(T_i=0)+\beta_1 I(T_i=1)
+\beta_2 t_j I(T_i=0)+\beta_3 t_j I(T_i=1),\ \sigma^2\big),
\tag{10.36}
$$

$$
b_i\sim N(0,\tau^2),
$$

其中 $T_i=0$ 表示标准治疗、$T_i=1$ 表示试验治疗（$i=1,\ldots,298$），$t_j$ 为第 $j$ 次测量的时间（$j=1,\ldots,7$），$I(\cdot)$ 为示性函数。

表 10.1 摘录（括号内为「纯模型基 SE；经验校正 SE」）：

| 效应 | 参数 | 全似然 | 朴素 CC | 朴素 CP | 朴素 AC | IPWCC | IPWCP | IPWAC | DR |
|---|---|---|---|---|---|---|---|---|---|
| 截距 A | $\beta_0$ | 2.52 (0.25;0.23) | 2.77 (0.09;0.27) | 2.70 (0.08;0.25) | 2.56 (0.08;0.23) | 2.71 (0.07;0.27) | 2.82 (0.08;0.27) | 2.59 (0.07;0.24) | 2.52 (0.07;0.23) |
| 截距 B | $\beta_1$ | 2.77 (0.24;0.25) | 2.82 (0.08;0.27) | 2.81 (0.08;0.27) | 2.77 (0.07;0.25) | 2.77 (0.08;0.27) | 2.77 (0.07;0.25) | 2.77 (0.07;0.25) | 2.77 (0.07;0.25) |
| 斜率 A | $\beta_2$ | 0.56 (0.02;0.05) | 0.55 (0.01;0.05) | 0.56 (0.01;0.05) | 0.57 (0.01;0.05) | 0.54 (0.01;0.05) | 0.53 (0.01;0.04) | 0.55 (0.01;0.05) | 0.56 (0.01;0.05) |
| 斜率 B | $\beta_3$ | 0.61 (0.02;0.04) | 0.60 (0.01;0.04) | 0.61 (0.01;0.04) | 0.61 (0.01;0.04) | 0.60 (0.01;0.04) | 0.59 (0.01;0.04) | 0.60 (0.01;0.04) | 0.61 (0.01;0.04) |
| 随机截距 | $\tau^2$ | 6.49 (0.63;0.63) | 6.71 (0.23;0.73) | 6.67 (0.21;0.68) | 6.41 (0.20;0.65) | 6.66 (0.20;0.72) | 6.72 (0.21;0.75) | 6.44 (0.19;0.67) | 6.23 (0.20;0.64) |
| 残差方差 | $\sigma^2$ | 6.94 (0.25;0.47) | 7.31 (0.15;0.52) | 7.13 (0.14;0.48) | 7.05 (0.14;0.47) | 7.29 (0.13;0.51) | 7.59 (0.14;0.56) | 7.35 (0.13;0.51) | 7.09 (0.14;0.48) |

（表中只摘录主要行；全表还有加权似然分析一栏，见原书表 10.1。）

主要结论：

- 所有点估计彼此接近，唯有**加权似然**分析中的一些偏离。加权似然是常规似然的加权版本；对似然方法而言，使用权重几乎没有道理，此处反而导致拟合更差（例如 $\beta_0$ 为 1.85，$\beta_2$ 为 0.68，$\beta_3$ 为 0.73）。
- 模型基 SE 只在常规全似然下适用，此时与经验校正 SE 相当接近。它们**不适用于加权分析**，因为加权分析假定权重代表受试者或配对层面的重复。伪似然的朴素 SE 更错：它假定每个配对来自独立的重复，而一个被完全观测的序列中，每个测量都出现在 6 个配对里。**推断必须使用经验校正 SE。**
- 仅使用完整病例，在朴素与 IPW 情形下只带来很小的效率损失；AC 对数据作了最优利用。DR 版本不仅彼此一致，而且无论点估计还是精密度都与全似然非常接近。
- 在这个规模较大、结局连续的数据集中，把权重视为固定或随机会得到相同的 SE。下一节的二元数据则不同。
- 权重基于趾甲研究中退出的 logistic 模型 (10.37)：$\operatorname{logit}[P(D_i=j\mid D_i\ge j,T_i,t_j,Y_{i,j-1})]=-3.17(0.24)-0.28(0.24)T_i+0.072(0.036)t_j-0.035(0.036)Y_{i,j-1}$。前一次测量的效应不显著，但加权分析的结果仍不同于未加权分析。DR 版本只要包含期望项，就免除了使用权重的必要——这是它的一大优点，但这一情形并非总是成立，它是似然贡献的两两边际性质带来的结果。

### 10.5.2 镇痛试验

数据来自一项单组临床试验，395 名患者因慢性非恶性疾病所致疼痛接受镇痛治疗，疗程 12 个月。结局为五点「总体满意度评估」（GSA）：(1) 很好；(2) 好；(3) 一般；(4) 差；(5) 很差。部分分析使用二分类 GSABIN：GSA $\le 3$ 时取 1，否则取 0。协变量包括年龄、性别、体重、疼痛年数、疼痛类型、躯体功能、精神状况、呼吸系统问题等。

每位受试者在第 3、6、9、12 个月接受 4 次 GSA 评分。表 10.2 给出各随访时点的频数：第 3 个月总数为 385（55/112/151/52/15），第 6 个月 302，第 9 个月 227，第 12 个月 223。列合计不一致是缺失所致：第 3 个月有 10 人缺失，其后各时点为 93、168、172 人。

表 10.3 汇总缺失模式：完成者 163 人（41.2%），退出者 51+51+63 人，非单调缺失约 20%。**仅约 40% 的受试者拥有完整数据**；退出与间断性缺失并存。这一示例凸显纵向分析必须处理缺失数据。

后续分析只考虑完成者与退出者，即 328 名患者的子集。首先建立退出指示变量的 logistic 回归，以先前结局与基线疼痛控制评估为自变量：

$$
\operatorname{logit}P(D_i=j\mid D_i\ge j,x_i,y_{i,j-1})
=\psi_0+\psi_x x_i+\psi_{prev}y_{i,j-1}.
\tag{10.38}
$$

$\psi_{prev}$ 的 $p$ 值高度显著（$p<.0001$），提供反对 MCAR、支持 MAR 的证据。权重由该模型的预测概率计算。

初步分析表明，时间 $t_{ij}$ 的线性与平方效应、基线疼痛控制评估 $\mathrm{PCA}_0$（记为 $x_i$）都重要。因此对 GSABIN（记为 $Y$）设定边际回归

$$
\operatorname{logit}P(Y_{ij}=1\mid t_{ij},x_i)
=\beta_0+\beta_1t_{ij}+\beta_2t_{ij}^2+\beta_3x_i,
\tag{10.39}
$$

并对个体内相关设定 Toeplitz 结构。

表 10.4 摘录（经验校正 SE）：

| 效应 | 参数 | 朴素 CC | 朴素 CP | 朴素 AC | 全似然 | IPWCC | IPWCP | IPWAC | DR (A) | DR (B) |
|---|---|---|---|---|---|---|---|---|---|---|
| 截距 | $\beta_0$ | 3.131 (0.703) | 2.962 (0.562) | 2.691 (0.370) | 2.636 (0.523) | 3.079 (0.299) | 2.714 (0.521) | 2.767 (0.385) | 2.637 (0.272) | 2.644 (0.301) |
| 时间 | $\beta_1$ | −0.913 (0.504) | −0.908 (0.407) | −0.825 (0.304) | −0.763 (0.379) | −0.999 (0.200) | −0.775 (0.368) | −0.701 (0.253) | −0.763 (0.182) | −0.761 (0.193) |
| 时间² | $\beta_2$ | 0.170 (0.098) | 0.177 (0.081) | 0.183 (0.066) | 0.167 (0.078) | 0.194 (0.039) | 0.154 (0.072) | 0.134 (0.047) | 0.167 (0.029) | 0.169 (0.033) |
| PCA0 | $\beta_3$ | −0.130 (0.136) | −0.125 (0.119) | −0.195 (0.069) | −0.187 (0.103) | −0.193 (0.061) | −0.141 (0.108) | −0.155 (0.074) | −0.187 (0.017) | −0.188 (0.046) |
| 相关 1 | $\rho^{(1)}$ | 0.217 (0.069) | 0.244 (0.056) | 0.210 (0.056) | 0.192 (0.474) | 0.258 (0.028) | 0.275 (0.049) | 0.284 (0.031) | 0.192 (0.002) | 0.194 (0.053) |
| 相关 2 | $\rho^{(2)}$ | 0.199 (0.075) | 0.234 (0.068) | 0.178 (0.068) | 0.160 (0.068) | 0.252 (0.031) | 0.256 (0.065) | 0.260 (0.033) | 0.160 (0.003) | 0.161 (0.061) |
| 相关 3 | $\rho^{(3)}$ | 0.224 (0.102) | 0.232 (0.103) | 0.116 (0.096) | 0.123 (0.102) | 0.284 (0.041) | 0.266 (0.107) | 0.276 (0.042) | 0.123 (0.006) | 0.126 (0.092) |

（IPW 有两个面板：把权重视为固定，或视为估计值并在 SE 中计入权重估计的变异。两面板高度相似，说明权重模型的估计所引入的额外变异对估计值与 SE 影响不大。表中 IPW 列取「把权重视为估计值」面板；DR (A) 基于 logistic 回归的预测分布，DR (B) 使用恰当的条件分布。）

主要结论：

- 全似然、朴素 AC 与 DR 的参数估计相当可比。与全似然相比，朴素 AC 与 DR 都取得了可观的效率。
- **朴素 AC 的良好表现看似有悖直觉，其实有解释**：在可交换性下，朴素 AC 可以看作双重稳健估计量，因为 (10.15) 中的期望可以去掉。作者用全似然检验 Toeplitz 结构，三个相关参数 $\rho^{(k)}$（$k=1,2,3$）无显著差异（$p=0.8091$），说明潜在相关结构很可能就是可交换的。这解释了朴素 AC 的出色表现。
- DR 的两个版本 (A) 与 (B) 在回归参数上很接近，但相关参数差异明显（例如 $\rho^{(1)}$：0.192 vs 0.194，SE 0.002 vs 0.053）。前者基于 logistic 回归的预测分布，后者使用恰当的条件分布。
- CC 与 CP：$\beta_1,\beta_2,\beta_3$ 与全似然接近，但截距与相关参数有差异，IPW 情形下相关参数尤其明显。朴素 CC 的 SE 一般大于全似然；IPWCC 的 SE 偏小，这可归因于其单重稳健性。CP 的结果落在 CC 与 AC 之间，符合 (10.7)–(10.12) 各项贡献逐层累加的结构。
- 所有 IPW 版本的相关参数估计都与全似然相差甚远（例如 $\rho^{(1)}$ 为 0.258–0.284，全似然为 0.192）。这可能是相关结构误设所致。表面上看确实存在保护：回归参数大体合理，但关联参数并未受到同样充分的保护。

---

## 案例：一次单调退出下的成对似然（教学构造）

这一节用一个完整的模拟把 10.4 节的方法走一遍。**所有数字都是教学构造，不是原书数据。**

**设计。** $N=5000$，$n=4$，$t=1,2,3,4$，$\boldsymbol Y_i\sim N(\mu_i,\Sigma)$，$\mu_{ij}=0.5+1.0\,t_j$，$\Sigma$ 为可交换相关 $\rho=0.6$、方差 1。单调退出：在每一期，仍留在研究中的受试者以

$$
\operatorname{logit}P(R_{ij}=1\mid R_{i,j-1}=1,Y_{i,j-1})=a_j+0.8\,Y_{i,j-1}
$$

继续观测，$a_j$ 校准到每期保留约 80%。这是 MAR：退出只依赖已观测的 $Y_{j-1}$。实际保留比例为 1.000、0.808、0.654、0.520。

**成对估计。** 对 $n=4$，每个受试者最多 6 个配对。按 (10.7)–(10.12) 实现 CC、CP、AC、IPWCC、IPWCP、IPWAC；$\pi_{ij}$ 由每期的 logistic 风险模型估计后连乘。表 10.5 摘录 R 输出：

| 方法 | $\beta_0$ | $\beta_1$ | 三明治 SE($\beta_0$) | 模型基 SE($\beta_0$) |
|---|---|---|---|---|
| CC | 0.8024 | 0.9912 | 0.0202 | 0.0117 |
| CP | 0.7206 | 0.9930 | 0.0178 | 0.0107 |
| AC | 0.4745 | 1.0338 | 0.0164 | 0.0092 |
| IPWCC | 0.4999 | 1.0055 | 0.0269 | 0.0085 |
| IPWCP | 0.4882 | 1.0070 | 0.0215 | 0.0084 |
| IPWAC | 0.4756 | 1.0088 | 0.0170 | 0.0084 |
| Oracle | 0.4830 | 1.0044 | — | — |

**读法。**

- CC 与 CP 的截距明显偏高（0.80、0.72），因为退出与 $Y_{j-1}$ 正相关：后续时点留下来的人 $Y$ 偏大，完整病例的早期均值也被「幸存者」构成拉高。斜率反而接近 1，因为偏差主要落在截距上。
- 朴素 AC 的截距 0.4745 接近 Oracle 0.4830，但斜率 1.0338 仍偏高。这与 10.4.1 节的理论一致：AC 只在可交换性等特殊设定下近似有效；本例的相关结构可交换，但退出机制依赖 $Y_{j-1}$，并非完全可交换，所以 AC 的斜率没有被完全纠正。
- 三个 IPW 版本把截距拉回 0.48–0.50，斜率回到 1.006–1.009。IPWCC 的截距最接近真值，但三明治 SE 最大（0.0269）；IPWAC 的 SE 最小（0.0170），这是使用更多信息的代价与收益。
- 三明治 SE 约为模型基 SE 的两倍（例如 CP：0.0178 vs 0.0107；IPWCP：0.0215 vs 0.0084）。模型基 SE 假定配对独立，严重低估不确定性；**绝不能**用它做推断。

**目标 $E(Y_4)$。** 用第 9 章式的递归预测：在 $R_4=1$ 中拟合 $Y_4\sim Y_1+Y_2+Y_3$；在 $R_2=1$ 中把 $\hat m_3$ 当作结局拟合 $\hat m_3\sim Y_1+Y_2$；在全部个体中把 $\hat m_2$ 当作结局拟合 $\hat m_2\sim Y_1$；取 $\hat m_1$ 的均值作为 RI，取 $E_N\{R_4Y_4/\hat\pi_4+(1-R_4/\hat\pi_4)\hat m_1\}$ 作为 DR。结果：

- 真值 4.5000；CC 4.7566；IPW 4.5253；RI 4.5107；DR 4.5128。
- 把 $g$ 换成只含截距（等价于假定 MCAR）：IPW 退化为 CC（4.7566），DR 为 4.5772，偏差从 +0.2566 降到 +0.0772，但没有完全消除。
- 这说明 DR 的相合性是渐近的：在有限样本中，当权重模型严重错误时，预测模型只能部分补救。**「DR」不是有限样本的保险单。**

---

## R 复算

### 计算设置

- 环境：R 4.6.0（`/Users/lerist/work/Rlib`），base R 与 `MASS`；未使用 Stata/SAS，也未使用 `sandwich`、`geepack`（三明治方差手写）。
- 脚本：`code/chapter-10.R`，已实际运行（退出码 0，耗时约 1.2 秒）。下面的输出是**这一次运行**的原样粘贴。
- 三节内容：第 1 节完整数据下成对 GLS 与全似然的比较；第 2 节单调退出下 CC/CP/AC/IPW 与递归 RI/DR；第 3 节 Bahadur 二元概率。
- 所有模拟与数值均为**教学构造，非原书数据**。原书案例（甲真菌病、镇痛试验）没有公开的受试者级数据，本讲只转录并解释表 10.1–10.4 的数字，不复现其估计。

### 运行结果

```text
== 1. 完整数据：成对似然与全似然的比较 ==
全似然：beta0 1.0156 (SE 0.0186)，beta1 0.4980 (SE 0.0037)
成对似然：beta0 1.0156 (SE 0.0183)，beta1 0.4980 (SE 0.0037)
成对似然的“模型基”SE：beta0 0.0083，beta1 0.0022
成对/全似然的方差比（beta1）：1.024
说明：两个点估计几乎相同；模型基 SE 偏小，因为同一受试者的配对不独立；
      三明治 SE 与全似然接近，说明成对似然在这里损失很少效率。

== 2. 不完全数据：CC、CP、AC、IPW 与 DR ==
观测比例：时点1 1.000；时点2 0.808；时点3 0.654；时点4 0.520
成对似然估计（s = 三明治 SE，n = 模型基 SE，即假设配对相互独立）：
方法    beta0    beta1      s(b0)    n(b0)      s(b1)    n(b1)
CC       0.8024   0.9912     0.0202   0.0117     0.0055   0.0037
CP       0.7206   0.9930     0.0178   0.0107     0.0052   0.0035
AC       0.4745   1.0338     0.0164   0.0092     0.0052   0.0033
IPWCC    0.4999   1.0055     0.0269   0.0085     0.0060   0.0027
IPWCP    0.4882   1.0070     0.0215   0.0084     0.0057   0.0027
IPWAC    0.4756   1.0088     0.0170   0.0084     0.0058   0.0027
Oracle   0.4830   1.0044
说明：CC 与 CP 的 beta0 在 MAR 下明显有偏（0.80、0.72，真值 0.5）；
      AC 的截距 0.47 接近 oracle 0.483，但斜率 1.034 仍偏离 1，
      说明朴素 AC 只在可交换性等特殊设定下才近似有效，不能一般地依赖。
      三个 IPW 版本把 beta0 拉回 0.48–0.50，斜率也回到 1.006–1.009。
      三明治 SE 约为模型基 SE 的两倍，因为同一受试者的配对不独立。

mu4 = E(Y4)：真值 4.5000
CC      4.7566
IPW     4.5253
RI      4.5107（递归 m1hat 的均值）
DR      4.5128（IPW + 递归预测的增广）
错误 g（只含截距）：IPW 4.7566；DR 4.5772
说明：只含截距的 g 下，IPW 等价于 CC，偏差约 +0.26；DR 把偏差降到约 +0.08，
      但没有完全消除。DR 的相合性是渐近的，权重与预测模型都估计时会有高阶项。

== 3. 二元 Bahadur 模型的成对概率 ==
2x2 联合概率：
   Y2
Y1       0      1
  0 0.4649 0.2351
  1 0.1351 0.1649
总和：1.0000
P(Y2=1 | Y1=0) = 0.3359；P(Y2=1 | Y1=1) = 0.5497
说明：DR 版本 (10.25)-(10.28) 用这些条件概率替换缺失的 y_ij、y_ik；
      两两模型只需低维边际，不需要对 ni 维联合分布建模。
```

### 结果解读

**第 1 节：完整数据下成对似然 = 全似然。** 点估计完全一致（1.0156/0.4980），这不是巧合：对每个受试者，6 个配对的对数似然一阶条件相加，恰好还原多元正态的对数似然得分。因此成对 GLS 与全似然 GLS 在完整数据下给出同一个估计。差别在方差：成对得分之和的三明治 SE 为 0.0183/0.0037，与全似然的 0.0186/0.0037 几乎相同（方差比 1.024）；而「配对独立」的模型基 SE 只有 0.0083/0.0022，明显偏小。这验证了 10.3.1 节的理论：PL 的点估计可以很有效，但推断必须用三明治。

**第 2 节：MAR 下朴素估计有偏，IPW 修正。** 保留比例从 1.000 降到 0.520。CC 与 CP 的截距分别偏到 0.8024、0.7206；AC 的截距 0.4745 接近 Oracle 0.4830，但斜率 1.0338 仍偏高，说明 AC 不是一般相合的，只在可交换性等特殊设定下近似有效。三个 IPW 版本回到 0.476–0.500 与 1.006–1.009。三明治 SE 约为模型基 SE 的两倍，例如 CP 0.0178 vs 0.0107，IPWCP 0.0215 vs 0.0084；这正是 (10.17)–(10.18) 的教训。目标 $E(Y_4)$：CC 4.7566，IPW 4.5253，RI 4.5107，DR 4.5128。把 $g$ 换成只含截距后，IPW 退化为 CC（4.7566），DR 为 4.5772：偏差从 +0.2566 降到 +0.0772，但没有消除。这是有限样本的 DR，不是「两个模型都错也稳」的魔法。

**第 3 节：Bahadur 概率。** $2\times2$ 表总和为 1.0000，条件概率 $P(Y_2=1\mid Y_1=0)=0.3359$、$P(Y_2=1\mid Y_1=1)=0.5497$。这说明 (10.19) 的参数化在合法参数范围内确实给出有效的联合分布；DR 版本 (10.25)–(10.28) 用这些条件概率替换缺失的 $y_{ij}$、$y_{ik}$，从而避免了对 $n_i$ 维联合分布建模。

**诚实说明。** 第 2 节是**单个数据集**，没有重复模拟；表中的「偏差」是这一次抽样的实现值，不是偏差的 Monte Carlo 估计。若要比较 MSE，需要像第 9 章那样做数百次重复。此外，AC 与 IPWAC 的实现严格按 (10.9) 与 (10.12)：AC 的遗孀项乘 $n_i-d_i+1$，IPWAC 对每个配对分别累计边际得分与条件得分；早期版本曾把遗孀倍数写成 1，导致 AC 的截距算成 0.5485，与 PDF 公式不符，已按原书公式更正。

**环境说明**：R 4.6.0；只使用 base R 与 `MASS`；没有使用 Stata、SAS、`sandwich`、`geepack`。所有输出为脚本 `code/chapter-10.R` 本次运行的原样粘贴。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 10.1　伪似然的定义</div>
<p>写出 Arnold–Strauss 定义 (10.2)。说明当 $S$ 取全部非零 0/1 向量、$\delta_s$ 只对全 1 向量取 1 时，(10.2) 退化为全似然。若 $n=3$，$S$ 有多少个元素？两两似然使用了其中哪些 $s$？</p>
<details><summary>展开答案</summary>
<div><p>(10.2)：$p\ell=\sum_i\sum_{s\in S}\delta_s\ln f_s(\boldsymbol y_i^{(s)};\boldsymbol\theta)$。$S$ 是全部 $2^n-1$ 个非零 0/1 向量；$n=3$ 时有 $2^3-1=7$ 个。全 1 向量对应完整联合密度，其余 $\delta_s=0$ 时只剩 $\sum_i\ln f(y_{i1},y_{i2},y_{i3})$，即全似然。两两似然使用 $s=(1,1,0),(1,0,1),(0,1,1)$ 三个子向量，对应 $(y_1,y_2)$、$(y_1,y_3)$、$(y_2,y_3)$；只含一个 1 的 $s$ 与全 1 向量都不使用。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.2　遗孀的倍数</div>
<p>$n=4$，受试者的观测模式为 $(O,O,M,M)$。按 (10.7)–(10.9) 分别写出这个受试者对 CC、CP、AC 的贡献。遗孀项的倍数是多少？为什么是这个数？</p>
<details><summary>展开答案</summary>
<div><p>CC：$d_i=3$，受试者不完整，贡献 0。CP：只使用观测配对 $(1,2)$，贡献 $\boldsymbol U(y_1,y_2)$。AC：在 CP 基础上，对每个观测结局补单项，倍数 $n_i-d_i+1=4-3+1=2$；贡献为 $\boldsymbol U(y_1,y_2)+2\boldsymbol U(y_1)+2\boldsymbol U(y_2)$。倍数是缺失结局的个数：$y_1$ 与 $y_2$ 各自本应与 $y_3,y_4$ 组成两个配对，AC 把这些残缺配对替换为该观测结局的边际得分，所以每个观测结局乘 2。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.3　完整数据下成对 GLS = 全 GLS</div>
<p>对 $n=2$ 的多元正态，写出成对得分与全似然得分，验证两者相同。对一般的 $n$，说明为什么完整数据下所有配对得分之和等于全似然得分。</p>
<details><summary>展开答案</summary>
<div><p>$n=2$ 时，成对得分就是 $\partial\ln f(y_1,y_2;\boldsymbol\theta)/\partial\boldsymbol\theta$，与全似然得分完全相同，故估计相同、方差也相同（若用同一三明治）。一般 $n$：全似然得分可以分解为条件得分之和 $\sum_j\boldsymbol U(y_j\mid y_1,\ldots,y_{j-1})$；另一方面，所有两两得分之和与全似然得分的一阶条件等价（两两得分是联合得分在边际上的投影，完整数据下所有配对的信息合起来还原联合得分）。更直接地，对多元正态，成对 GLS 的正规方程 $\sum_{j<k}X_{jk}'\Sigma_{jk}^{-1}(Y_{jk}-X_{jk}\beta)=0$ 与全 GLS 的正规方程 $\sum_i X'\Sigma^{-1}(Y_i-X\beta)=0$ 在完整数据下逐项相等，因为 $\Sigma^{-1}$ 的每个元素可以写成两两精度的组合。本章第 1 节的数值验证（两者都是 1.0156/0.4980）说明了这一点。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.4　IPWCP 的相合性</div>
<p>从 (10.11) 出发，在单调缺失下证明 $E(\boldsymbol U_{IPWCP})=\boldsymbol 0$（在 $\boldsymbol\theta_0$ 处），从而说明 IPWCP 在 MAR 下相合。证明中用了哪个条件期望？</p>
<details><summary>展开答案</summary>
<div><p>单调缺失下 $R_{ijk}=R_{ik}$、$\pi_{ijk}=\pi_{ik}$。于是 $E\{R_{ik}\boldsymbol U_i(y_{ij},y_{ik})/\pi_{ik}\}=E\{E[R_{ik}\mid\mathcal H_{ik}]\boldsymbol U_i(y_{ij},y_{ik})/\pi_{ik}\}$，其中 $\mathcal H_{ik}$ 是到 $k$ 期的历史。MAR 下 $E[R_{ik}\mid\mathcal H_{ik}]=P(R_{ik}=1\mid\mathcal H_{ik})=\pi_{ik}$，所以内层期望等于 $E\{\boldsymbol U_i(y_{ij},y_{ik})\mid\mathcal H_{ik}\}$；再对历史取期望，得到 $E\{\boldsymbol U_i(y_{ij},y_{ik})\}=\boldsymbol 0$（在真参数处，两两得分均值为零）。关键条件是「给定观测历史，观测概率等于 $\pi_{ik}$」，即权重模型正确且缺失为 MAR。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.5　三个 DR 版本的重合</div>
<p>对 $n=3$、模式 $(O,O,M)$ 的单个受试者，写出 (10.13)、(10.14)、(10.15) 的贡献，并验证它们都等于 (10.16) 的公共表达式。哪一项对应「两个都缺失」的配对？</p>
<details><summary>展开答案</summary>
<div><p>$d_i=3$，观测配对只有 $(1,2)$。公共表达式 (10.16)：观测配对项为 $\boldsymbol U(y_1,y_2)$；遗孀项为 $(n_i-d_i+1)[\boldsymbol U(y_1)+\boldsymbol U(y_2)]=1\cdot[\boldsymbol U(y_1)+\boldsymbol U(y_2)]$；$j<d_i\le k$ 的配对是 $(1,3)$、$(2,3)$，贡献 $E[\boldsymbol U(y_3\mid y_1)]+E[\boldsymbol U(y_3\mid y_2)]$；$j,k\ge d_i$ 的配对在 $n=3$ 时不存在（因为 $j<k$ 且 $j\ge3$ 不可能）。所以公共表达式为 $\boldsymbol U(y_1,y_2)+\boldsymbol U(y_1)+\boldsymbol U(y_2)+E[\boldsymbol U(y_3\mid y_1)]+E[\boldsymbol U(y_3\mid y_2)]$。(10.13) 中 $\tilde R_i=0$，CC 项全为期望；(10.14) 中配对 $(1,2)$ 用观测得分，$(1,3)$、$(2,3)$ 用条件期望；(10.15) 把边际项与条件项分别加权，合并后同样得到公共表达式。权重 $R/\pi$ 与 $1-R/\pi$ 在每个分段上恰好取 1/0 或 0/1，因此权重消失。「两个都缺失」的配对在本例中不存在；若 $n=4$、$d_i=3$，则 $(3,4)$ 对应最后一项 $E[\boldsymbol U(y_3,y_4)]$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.6　可交换性与朴素 AC</div>
<p>解释为什么在可交换性下 (10.15) 中的期望项消失，从而使 (10.16) 等价于 (10.9)。用「未观测测量值在给定历史下的期望」这一直观说明。</p>
<details><summary>展开答案</summary>
<div><p>可交换性意味着给定历史后，未观测测量与已观测测量在分布上可互换。因此 $E[U(y_{ik}\mid y_{ij})]$ 可以用「给定历史可观测部分」的条件期望替代；而在可交换性下，这个条件期望恰好为零（因为已观测部分的得分均值为零）。同理，两个都缺失的配对得分的期望也为零。于是 (10.16) 只剩下观测配对与遗孀单项，正是 (10.9)。直观地说：在可交换性下，缺失值「看起来像」已观测值，用已观测值替代不会引入系统偏差。镇痛试验的 Toeplitz 相关参数检验 $p=0.8091$ 支持这一设定，因此朴素 AC 表现良好。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.7　为什么模型基 SE 错</div>
<p>$n=7$ 的完整序列有多少个配对？每个测量出现在多少个配对中？若把每个配对当成独立重复，信息会被高估多少倍（粗略地）？这与表 10.1 中「朴素 SE 偏小」的现象如何对应？</p>
<details><summary>展开答案</summary>
<div><p>$n=7$ 时有 $7\times6/2=21$ 个配对；每个测量与其余 6 个测量各组成一对，所以出现在 6 个配对中。若把 21 个配对当成独立重复，信息被高估约 6 倍（每个原始测量被重复使用 6 次），SE 被低估约 $\sqrt6\approx2.45$ 倍。这与表 10.1 中朴素 SE（0.09、0.08）远小于经验校正 SE（0.27、0.25）的现象一致；原书明确指出「每个测量都用于六个不同的配对」，因此必须用三明治。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.8　Bahadur 的 $2\times2$ 表</div>
<p>取 $\nu_1=0.3$、$\nu_2=0.4$、$\rho=0.2$，用 (10.19) 计算 $2\times2$ 联合概率表，验证总和为 1，并求 $P(Y_2=1\mid Y_1=0)$ 与 $P(Y_2=1\mid Y_1=1)$。若 $\rho=0.9$，表还能保持非负吗？</p>
<details><summary>展开答案</summary>
<div><p>由 $e(1,\nu)=(1-\nu)/\sqrt{\nu(1-\nu)}$：$e(1,0.3)=0.7/\sqrt{0.21}=1.5275$，$e(1,0.4)=0.6/\sqrt{0.24}=1.2247$，乘积为 $1.8708$。于是 $\nu_{11}=0.3\times0.4\times(1+0.2\times1.8708)=0.12\times1.3742=0.1649$；$\nu_{10}=0.3-0.1649=0.1351$；$\nu_{01}=0.4-0.1649=0.2351$；$\nu_{00}=1-0.3-0.4+0.1649=0.4649$。总和为 1。$P(Y_2=1\mid Y_1=0)=0.2351/0.7=0.3359$；$P(Y_2=1\mid Y_1=1)=0.1649/0.3=0.5497$。若 $\rho=0.9$，$\nu_{11}=0.12\times(1+0.9\times1.8708)=0.12\times2.6837=0.3220>0.3$，$\nu_{10}$ 变为负，表不再合法。非负要求 $1+\rho\times1.8708\le 0.3/0.12=2.5$，即 $\rho\le0.8018$。这说明 Bahadur 模型的参数空间有强约束，也是原书说「拟合颇具挑战」的原因之一。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.9　$n=2$ 的正态 PL</div>
<p>设 $Y_1,Y_2$ 为二元正态，$Y_1$ 总被观测。写出 $\boldsymbol U(y_2\mid y_1)$，验证 $E_{y_2\mid y_1}\boldsymbol U(y_2\mid y_1)=\boldsymbol 0$。为什么这与「$n=2$ 时 PL 与全似然重合」一致？</p>
<details><summary>展开答案</summary>
<div><p>$\boldsymbol U(y_2\mid y_1)$ 是条件正态密度 $\phi(y_2;\mu_{2\mid1},\sigma_{22\mid1})$ 对参数的得分。对均值参数，得分正比于 $(y_2-\mu_{2\mid1})x_{2\mid1}$，条件期望为零；对方差参数，得分正比于 $(y_2-\mu_{2\mid1})^2-\sigma_{22\mid1}$，条件期望也为零。因此期望向量为零。$n=2$ 时观测数据只有 $(Y_1,Y_2)$ 或 $(Y_1)$，PL 贡献就是 $f(y_1,y_2)$ 或 $f(y_1)$，与全似然相同；DR 版本中的期望项因此消失，(10.16) 退化为全似然。原书 10.4.4 节末尾正是用这一点说明「应有之义」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.10　案例解释与边界</div>
<p>(a) 镇痛试验中，为什么所有 IPW 版本的相关参数估计都与全似然相差甚远，而回归参数却大体合理？(b) 表 10.4 中 DR (A) 的相关参数 SE 极小（0.002–0.006），这是否意味着它最可信？(c) 举出一个场景，使 DR 在有限样本中反而比朴素 AC 更差。</p>
<details><summary>展开答案</summary>
<p>(a) IPW 只保证加权后的边际均值（回归参数）相合；相关参数不在加权保护的核心。若相关结构（Toeplitz）被误设，或权重在不同时点间改变了「有效样本」的关联结构，相关参数的估计会偏离。原书明确指出这可能是相关结构误设所致。</p>
<p>(b) 不是。DR (A) 的极小 SE 来自「把预测分布当作已知」的模型基计算，未计入预测模型估计的变异；DR (B) 使用恰当的条件分布后 SE 大得多（例如 $\rho^{(1)}$ 的 0.053）。极小 SE 是过度自信的信号，不是可信度的证据。</p>
<p>(c) 当两个工作模型都严重误设、且预测模型在缺失区域大量外推时，DR 的增广项会放大误差；第 9 章 Kang–Schafer 的例子就是这种情况。此外，当权重极端、预测模型不稳定时，DR 的方差可能远大于朴素 AC。DR 的保证是渐近的，不是有限样本的。</p>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 伪似然 | pseudo-likelihood (PL) | 用低维边际/条件密度的乘积替代联合似然 |
| 复合似然 | composite likelihood | PL 的另一个名称，强调「拼合」 |
| 两两比较似然 | pairwise likelihood | 只用全部配对的边际密度 |
| 全条件伪似然 | full conditional pseudo-likelihood | 用给定其余分量的条件密度 |
| 完整病例 | complete cases (CC) | 只使用完全观测的受试者 |
| 完整对 | complete pairs (CP) | 使用至少有两个观测的受试者的全部配对 |
| 可用数据案例 | available cases (AC) | CP 加上遗孀单项 |
| 遗孀 | widow | 只有一个观测结局的受试者所贡献的单项 |
| 单重稳健 | singly robust | 权重模型正确即可，即使 PL 误设 |
| 双重稳健 | doubly robust (DR) | 预测模型或权重模型有一个正确即可 |
| 逆概率加权 | inverse probability weighting (IPW) | 用 $1/\pi$ 加权观测贡献 |
| 乘积权重 | product weight | $\pi_{ij}=\prod_{\ell\le j}(1-p_{i\ell})$ |
| 分量退出概率 | component dropout probability | $p_{i\ell}=P(D_i=\ell\mid D_i\ge\ell,\cdot)$ |
| 三明治方差 | sandwich variance | $I_0^{-1}I_1I_0^{-1}$ |
| 模型基标准误 | model-based standard error | 假定配对独立时的 SE，PL 中错误 |
| 经验校正标准误 | empirically corrected SE | 用三明治或 bootstrap 校正 |
| Bahadur 模型 | Bahadur model | 用边际概率与相关参数表示多元二元分布 |
| 可交换性 | exchangeability | 相关结构在时点间对称 |
| Toeplitz 结构 | Toeplitz structure | 相关只依赖时间间隔 |
| 单调缺失 | monotone missingness | 退出后不再回来 |
| 间断性缺失 | intermittent missingness | 缺失状态可以反复 |
| 条件得分 | conditional score | 给定其他结局时的得分贡献 |

## 易错点

- **把伪似然当成似然**：PL 在 MCAR 下有效，在 MAR 下一般无效；不能直接套用全似然的可忽略性结论。
- **漏掉遗孀倍数 $n_i-d_i+1$**：AC 的每个观测结局按缺失个数加权，不是按 1 加权；漏掉会把 AC 算成另一个估计量。
- **把模型基 SE 当成三明治 SE**：PL 的配对不独立，模型基 SE 严重偏小；表 10.1 与本章 R 复算都显示约 2 倍的差距。
- **在加权分析中把权重视为独立重复**：权重不是抽样权重，不能按「每个配对是一个独立观测」计算 SE。
- **以为 DR 不需要任何模型**：(10.16) 只是不需要**缺失**模型；预测模型仍然必要。
- **以为 DR 在有限样本中一定优于朴素方法**：本章 $E(Y_4)$ 的例子与第 9 章 Kang–Schafer 都说明，模型误设时 DR 可能只部分补救。
- **把可交换性下的 AC 结论推广到一般情形**：朴素 AC 的 DR 性质依赖可交换性；镇痛试验的 $p=0.8091$ 是这一特例的证据，不是普遍规律。
- **忽略 Bahadur 参数空间的约束**：$\rho$ 过大会使 $2\times2$ 概率变负；PL 能绕开高维积分，但不能绕开参数空间的合法性。
- **把条件得分与边际得分混用**：IPWAC 的 (10.12) 对每个配对分别使用边际与条件得分；写成「配对得分乘一个权重」会得到不同的估计量。
- **用全似然的 SE 解释 PL 的点估计**：PL 点估计可以接近全似然，但 SE 必须重新计算；两者不能混搭。
- **把 IPW 的相关参数估计当作可信**：镇痛试验中 IPW 的相关参数与全似然相差甚远；加权主要保护回归参数。

## 原书问题记录

- **公式提取缺口**：译本（`chapter21.html`，206 块，已译 130/130，对照 124 段）在 (10.2)–(10.5)、(10.7)–(10.35) 等多处只保留文字，公式本身以图片或排版块存在，自动提取文本无法读出。本讲按 PDF 印刷页 213–232（PDF 物理页 238–257）逐页渲染核对；其中 (10.1)–(10.39) 的编号与主要符号已对照渲染图确认。表 10.1–10.4 的关键行按渲染图转录，未逐格复制全表。
- **公式编号核对**：第 10 章公式编号为 (10.1)–(10.39)。PDF 自动提取的编号分布为：p214: (10.1)；p215: (10.2)；p216: (10.3)–(10.6)；p217: (10.7)–(10.9)；p218: (10.10)–(10.12)；p219: (10.13)–(10.16)；p220: (10.17)–(10.21)；p221: (10.22)–(10.24)；p222: (10.25)–(10.28)；p223: (10.29)–(10.31)；p224: (10.32)–(10.35)；p225: (10.36)；p226: (10.37)；p227: (10.38)–(10.39)。本讲引用的公式均在此范围内。
- **AC 遗孀倍数的实现**：初版 R 代码把 (10.9) 的遗孀项倍数写成 1，得到 AC 截距 0.5485；对照 PDF 印刷页 217 的公式后改为 $n_i-d_i+1$，得到 0.4745。这一错误本身是很好的教学材料：AC 与「CP + 单项」并不相同，倍数不能省。
- **译文措辞**：译本把 `available cases` 译为「可用数据案例」，把 `widows` 译为「遗孀」，本讲沿用；`complete pairs` 译为「完整对」，与 `complete cases`（完整病例）区分。译本 10.4.1 节把 $U_i(y_{ik}\mid y_{ij})$ 描述为「给定观测时点 $j$ 的结局条件下、观测时点 $k$ 处结局的条件得分」，与 PDF 一致。
- **表 10.1 的加权似然列**：原书表 10.1 含 `U_wt.lik` 一栏，数值明显偏离（如 $\beta_0=1.85$）。原书明确说「对似然方法使用权重几乎没有道理，此处反而导致拟合更差」。本讲只摘录主要行，未把加权似然列全部转录。
- **量表与符号**：表 10.4 的 DR (A) 与 DR (B) 分别指「基于 logistic 回归的预测分布」与「使用恰当的条件分布」。本讲在表注中保留这一区分；原书正文指出两者在相关参数上差异明显。
- **未逐页核验的部分**：10.5 节的临床背景、量表定义与参考文献按译本通读；表 10.2、10.3 的频数按渲染图抽查（163 名完成者、41.2%、$p=0.8091$ 等），未逐行重算全部频数。10.6 节的结语与致谢按译本转录。
- **页码映射**：原书第 10 章印刷页 213–232，对应 PDF 物理页 238–257（偏移 25）。本讲所有页码均为印刷页。

## 复习清单

- [ ] 我能用自己的话解释伪似然与全似然的区别，以及为什么 PL 在 MAR 下不自动有效。
- [ ] 我能写出 (10.2)，并说明全似然、两两似然、全条件似然分别是它的什么特例。
- [ ] 我能写出 $I_0$、$I_1$ 与三明治方差 (10.3)–(10.5)，并解释为什么模型基 SE 偏小。
- [ ] 我能写出 CC、CP、AC 三个朴素方程 (10.7)–(10.9)，并正确计算遗孀倍数。
- [ ] 我能写出 $\pi_i$、$\pi_{ij}$、$p_{i\ell}$ 与 IPWCC/IPWCP/IPWAC (10.10)–(10.12)。
- [ ] 我能说明单调缺失下 $\pi_{ijk}=\pi_{ik}$ 的条件与化简结果。
- [ ] 我能写出三个 DR 方程 (10.13)–(10.15) 与公共表达式 (10.16)，并解释四个分段。
- [ ] 我能解释为什么 (10.16) 不需要缺失模型但仍需要预测模型。
- [ ] 我能说明可交换性下朴素 AC 为什么实际上是 DR，并引用镇痛试验的 $p=0.8091$。
- [ ] 我能写出精密度估计 (10.17)–(10.18)，并说明 DR 情形为什么可以简化。
- [ ] 我能写出 Bahadur 两两概率 (10.19)–(10.21)，并手算一个 $2\times2$ 表。
- [ ] 我能说明 (10.27)–(10.28) 如何用离散期望替代高维条件期望。
- [ ] 我能写出正态模型的条件得分 (10.29)、配对得分 (10.31) 与条件期望 (10.32)–(10.35) 的结构。
- [ ] 我能解释 $n=2$ 且第一个总被观测时 PL 与全似然重合。
- [ ] 我能复述甲真菌病试验的主要结论：DR 接近全似然、模型基 SE 只在全似然下适用、加权似然反而更差。
- [ ] 我能复述镇痛试验的主要结论：约 40% 完成者、朴素 AC 因可交换性表现良好、IPW 的相关参数不可信。
- [ ] 我能用本章 R 复算的数字说明：完整数据下成对 GLS = 全 GLS、MAR 下 CC/CP 有偏、IPW 修正、三明治约为模型基的两倍。
- [ ] 我知道本章模拟是教学构造，不是原书数据；R 脚本已实际运行，输出为原样粘贴。

> **下一讲**：[第 11 章　多重填补：引言](11-multiple-imputation-introduction.html) —— 从伪似然的「替换似然因子」转向多重填补的「替换缺失值」：为什么单一填补会低估方差，Rubin 规则如何把填补间变异与填补内变异合并，以及本 Part 的路线图。
