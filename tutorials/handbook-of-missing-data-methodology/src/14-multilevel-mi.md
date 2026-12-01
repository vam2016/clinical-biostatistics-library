# 第 14 章　多水平多重填补

> 原书第 14 章，印刷页 295–316（PDF 物理页 320–341）。作者：Harvey Goldstein（布里斯托大学）、James R. Carpenter（伦敦卫生与热带医学院与 UCL 医学研究理事会临床试验单元）。
> 本章讲**多水平（层次）数据的联合建模多重填补**：用一个多元多水平正态模型同时容纳反应变量与协变量，用 MCMC 把缺失值当作参数更新；再通过潜正态（latent normal）把二元、有序、无序分类变量纳入同一框架；进一步处理交互作用/非线性函数、粗化数据与记录连锁。
> 本讲的公式 (14.1)–(14.10) 已对照 PDF 印刷页 297、298、300、301、304、310 核验；R 复算用 mice 3.19.0 的 `2l.pan`/`2lonly.norm` 与自写 MCMC，**没有使用原书的 REALCOM**。所有模拟数据均标注「教学构造，非原书数据」。

## 学习目标

读完这一讲，你应该能够：

1. 写出两水平实质模型 (14.1)，说明固定效应、随机效应与残差的角色。
2. 解释为什么在多水平、非平衡、多个水平都有缺失时，FCS 会失去简明性与计算吸引力，而联合建模更自然。
3. 写出联合多水平多元正态填补模型 (14.2)，说明 $Y^{(1)}_{ij}$ 与 $Y^{(2)}_j$ 分别包含什么。
4. 描述 MCMC 填补的流程：预热、保留一套填补、相邻填补之间更新、Rubin 合并；说出 1000 与 100 这两个经验数字各指什么。
5. 解释相容性（congeniality）：为什么填补模型要包含实质模型的所有变量与关系；辅助变量造成的轻微不相容为什么通常无关紧要，而条件关系不一致为什么要避免。
6. 说明把完全观测变量放到右端条件化何时方便；为什么辅助变量作为「附加反应变量」通常比作为协变量更好。
7. 用潜正态模型处理二元变量：写出 (14.4)，推导 $P(X_{ij}=1)=\Phi(\beta_{02}+u_{2j})$，解释为什么是 probit 而不是 logit。
8. 写出有序变量的比例 probit 模型与 $M-1$ 个切点，计算各类别概率；指出原书 $\gamma_M$ 与 $\gamma_{M-1}$ 的不一致。
9. 说明无序三分类变量的两个潜正态变量与三个概率表达式；比较「分别纳入」与「合并为一个 KLM 类变量」两种做法。
10. 解释 14.4 的乘积分解 $f(Y,X)=f(Y\mid X)f(X)$，以及为什么它能让填补与含交互项/二次项的实质模型相容；描述 Metropolis 步骤。
11. 区分粗化数据的三种情形，说明截断/区间观测如何用「只接受与观测区间一致的提议值」来处理；比较完整病例、条件均值单填补与 MI。
12. 说明记录连锁中先验、似然、后验权重的角色，以及为什么匹配变量不能在先验与似然中用两次。

## 先修检查

- **第 11–13 章**：MI 三步骤、Rubin 规则、proper 填补、相容性、FCS/MICE。本章默认这些已掌握；14.1 会与 FCS 对比。
- **第 3 章**：可忽略性、MAR；本章通篇假定缺失机制可忽略。
- **多水平模型**：两水平线性模型、固定效应与随机效应、组内相关系数。若只记得 $y_{ij}=x_{ij}\alpha+u_j+e_{ij}$，也够用。
- **MCMC**：Gibbs 抽样、Metropolis–Hastings、预热（burn-in）、收敛诊断。第 13 章已给出最小背景。
- **潜变量模型**：probit 链接、有序 probit/比例优势、潜正态阈值。本章 14.3 会从零讲起。
- **R**：本章用 `mice` 3.19.0 的 `2l.pan`、`2lonly.norm`，以及自写 MCMC（base R）。脚本 `code/chapter-14.R` 已实际运行。

本章的主线可以概括为：**多水平 MI 的关键不是「多加一个随机效应」，而是让填补模型在正确的水平上表达变量、并用与实质模型相容的联合分布生成填补值。** 一个学校层面的变量若被当成 2000 个个体观测来填补，就会凭空制造校内变异、低估标准误；一个含 $X^2$ 的实质模型若用线性的 $X\mid Y$ 去填补，就会把二次项系数压向零。这两类错误都不是「样本量不够」，而是模型不在同一个水平/同一个条件关系上。

---

## 14.1 引言

多重填补（MI）已在第 11 章引入，如今已是处理部分观测数据的通用方法。许多缺失数据设定存在比 MI 更高效或有更严格理论依据的备选方法，但 MI 胜在**普适与实用**（Carpenter and Kenward 2013, p.73）。

本章描述一种**一般的联合建模方法**，用于具有混合反应类型与多水平结构的数据。它的灵活性很高：

- 自然处理层级结构不同水平上的部分观测变量；
- 允许对协方差结构作充分灵活的建模；
- 可推广到非线性效应与交互作用中的缺失值，且推广方式与实质模型相容；
- 可推广到粗化数据与记录连锁。

两个示例：班级规模与学业成绩的非线性关系；个体患者数据（IPD）荟萃分析与预后建模，其中还要纳入不同研究用不同量表测量的变量，并填补某些研究未采集的变量。

**与 FCS 的关系。** 本章的联合建模建立在使用多元正态模型作填补的基础上（Schafer 1997）。就单水平数据而言，联合模型填补可用一连串条件回归很好地近似，即第 13 章的 FCS。具体地，Hughes et al. (2014b) 证明：对无结构多元正态模型与饱和对数线性模型，在先验选取适当时，FCS 与联合建模**严格等价**。其他横断面设定下，FCS 大概能给出良好近似，但等价并不精确。然而一旦考虑多水平结构，特别是数据非平衡、且层级结构若干水平上都有部分观测变量时，FCS 便失去简明性与计算上的吸引力（Carpenter and Kenward 2013, pp.220–222）。因此本章专注联合建模，并假定缺失机制可忽略（第 3 章）；用 MI 考察偏离可忽略性的稳健性见第 19 章。

---

## 14.2 混合反应类型的多水平多重填补

本节先讲连续数据、两层层级结构、缺失位于较低水平的情形；随后推广到混合反应类型，这类变量在两个水平上都可能只被部分观测。

### 两水平实质模型

考虑两水平数据集的一般实质模型（PDF 印刷页 297）：

$$
Y_{ij}=X_{ij}^{(1)}\alpha_1+X_j^{(2)}\alpha_2+Z_{ij}u_j+e_{ij},\qquad
u_j\sim\mathrm{N}(0,\Omega_u),\quad e_{ij}\sim\mathrm{N}(0,\sigma_e^2).
\tag{14.1}
$$

记号（Goldstein 2011）：$j=1,\dots,J$ 标记第二水平单元，$i=1,\dots,n$ 标记第一水平单元；为便于阐述假定每个第二水平单元含相同数目的第一水平单元，但实践中无此必要。

- $X_{ij}^{(1)}$：$(1\times p_1)$ 第一水平协变量向量（含常数项），固定系数 $\alpha_1$；
- $X_j^{(2)}$：$(1\times p_2)$ 第二水平协变量向量（在第一水平单元内取常数值），固定系数 $\alpha_2$；
- $Z_{ij}$：$(1\times q)$ 带有第二水平随机系数的协变量向量；为便于阐述，假定它是 $X_{ij}^{(1)}$ 的子集；
- $u_j$：$(q\times1)$ 随机效应，多元正态，与 $e_{ij}$ 独立。

通常关注 $\alpha_1,\alpha_2,\Omega_u,\sigma_e^2$ 的推断。假设 $Y_{ij},X_{ij}^{(1)},X_j^{(2)}$ 中任何一个都可能缺失；缺失机制可忽略；暂且假定这些变量联合服从多元正态分布。

**构造相容的填补模型：** 把「反应变量在给定协变量下服从正态」的实质模型，与「协变量的多元正态分布」合在一起，得到一个**联合的多水平多元正态模型**。用 MCMC 拟合，把缺失值当作参数，随算法推进更新。

### MCMC 填补流程

1. **预热（burn-in）**：选取初始值，更新 MCMC 至少约 1000 次，使其收敛到后验分布。
2. **保留第一套填补**：收敛后选一次更新，把当前抽得的缺失值连同观测值保留，形成一套无缺失的数据。**不保留 (14.2) 的参数**——它们不是关注对象。
3. **相邻填补之间更新**：为使 Rubin 规则适用，相邻填补数据集的缺失值抽样应在给定观测数据下近似独立；为此在两次保留之间更新抽样器若干次，**通常至少 100 次**。实践中 100–1000 次足够；缺失比例越高、填补模型越复杂，越靠近上端。
4. **重复**得到 $m$ 套填补；对每套拟合实质模型，用 Rubin 规则合并。

这里两个数字容易混淆：**1000 是预热的更新次数，100 是相邻填补之间的更新次数**。它们都不是「迭代到收敛」的全部；预热之后，链已在后验附近，后续更新只是降低自相关。

**联合模型的代数形式。** 对嵌套在第二水平单元 $j$ 内的第一水平单元 $i$，有 $p_1$ 个第一水平反应：反应 $Y_{ij}$ 加上由 $X_{ij}^{(1)}$ 略去常数项得到的 $p_1-1$ 个协变量。堆叠为 $(p_1\times1)$ 向量 $Y_{ij}^{(1)}$。另有 $p_2$ 个第二水平反应，即 $p_2$ 个协变量 $X_j^{(2)}$，记为 $(p_2\times1)$ 向量 $Y_j^{(2)}$。联合模型为（PDF 印刷页 298）：

$$
\begin{aligned}
Y_{ij}^{(1)} &= \beta^{(1)}+u_j^{(1)}+e_{1ij},\\
Y_j^{(2)} &= \beta^{(2)}+u_j^{(2)},\\
e_{1ij}&\sim\mathrm{N}(0,\Omega_1),\\
u_j&=(u_j^{(1)T},u_j^{(2)T})^T\sim\mathrm{N}(0,\Omega_2).
\end{aligned}
\tag{14.2}
$$

$\beta^{(1)}$ 是 $(p_1\times1)$ 第一水平单元均值向量，$\beta^{(2)}$ 是 $(p_2\times1)$ 第二水平单元均值向量。MCMC 抽样细节见 Carpenter and Kenward (2013, p.214) 与 Goldstein et al. (2009)。通常做法：每轮更新先在当前参数下从「给定观测数据的缺失值分布」抽缺失值，再以这些取值为条件更新参数与随机效应。

两水平以上的推广**不涉及额外概念问题**；与一般多水平建模一样，只是多一层嵌套。

### 14.2.1 相容性

要让 MI 可靠，填补模型至少须**近似相容**（congenial）于分析师的实质模型。相容的填补模型需要以与实质模型中变量间关系一致的方式，包含实质模型的**所有变量**。

例子：实质模型是 $Y$ 对连续 $X,Z$ 的线性回归，$X$ 部分观测；相容的填补模型可以是 $X$ 对 $Y,Z$ 的线性回归。

- 若在填补模型中加入辅助变量 $W$，它就不再严格相容，但可能给出更好的推断。
- **严格相容**是 Rubin 合并规则在估计方差时有效的条件；由辅助变量造成的**轻微不相容**在实践中无关紧要。
- 但若不相容来自**填补模型蕴含的条件关系与实质模型不同**，则应避免（14.4 节详述）。

(14.2) 的吸引力在于：只要不加入辅助变量，它就保证相容，从而对第一、第二水平的缺失变量作出适当填补。多元正态情形下，若把辅助变量纳入 (14.2)，它们是**附加的反应变量**；对它们作边际化，得到的关系与实质模型 (14.1) 相容。

### 14.2.2 填补中对完全观测变量的条件化

许多设定下，修改 (14.2) 很方便：把 $Y_{ij}^{(1)},Y_j^{(2)}$ 中部分或全部**完全观测**的变量移到右端，对它们作条件化。

例如，第一水平单元是对第二水平单元在时间上的重复观测，尤其观测时刻不规则时，把时间作为协变量条件化要自然得多。

但如 14.2.1 所述，若某些辅助变量不在实质模型中、又希望纳入填补模型，一般更好的做法是把它们作为**附加反应变量**纳入 (14.2)，而不是作为协变量；这样边际化之后关系仍然保持。

### 14.2.3 辅助变量的选择

辅助变量应始终**对缺失值有预测力**。若它们还**对数据缺失的可能性有预测力**，从而纳入它们能提高可忽略性假定的可信度，那么还可能减小实质模型参数估计的偏倚（Carpenter and Kenward 2013, p.72）。

能够灵活而恰当地利用辅助数据中的信息，是 MI 区别于其他方法之处；即使完整记录分析成立所需的假定确实成立，MI 通常也能给出更精确的结果。

### 交互演示：图 14.1　学校层面的变量被当成个体层面变量填补

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 14.1　水平 2 变量的填补：多水平 vs 单水平</p>
    <p class="viz-sub">教学示意（8 所学校，其中 3 所整校缺失 w；数值与 R 复算第 1 节同量级）。灰点为观测学校；切换做法，看缺失学校的 20 名学生被赋予的 w。多水平填补保持校内恒定；单水平填补凭空制造校内变异。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="m141">填补方法</label>
        <select id="m141">
          <option value="ml" selected>多水平 MI（2lonly.norm）</option>
          <option value="sl">单水平 MI（norm）</option>
        </select>
      </div>
    </div>
    <div id="fig141"></div>
    <div class="viz-readout" id="readout141"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>观测学校</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>多水平填补</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>单水平填补</span>
    </div>
  </div>
</div>
<script>
(function () {
  var SCHOOLS = [
    { id: 1, w: 0.55, obs: true },
    { id: 2, w: -0.35, obs: true },
    { id: 3, w: 0.85, obs: true },
    { id: 4, w: -0.75, obs: true },
    { id: 5, w: 0.15, obs: true },
    { id: 6, w: 0.30, obs: false },
    { id: 7, w: -0.55, obs: false },
    { id: 8, w: 0.75, obs: false }
  ];
  function lcg(seed) {
    var s = seed >>> 0;
    return function () {
      s = (1664525 * s + 1013904223) >>> 0;
      return s / 4294967296;
    };
  }
  var r = lcg(1414);
  function rnorm() {
    var u = 1 - r(), v = r();
    return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
  }
  var SL = {};
  for (var i = 0; i < SCHOOLS.length; i++) {
    var s = SCHOOLS[i];
    if (s.obs) continue;
    SL[s.id] = [];
    for (var k = 0; k < 20; k++) SL[s.id].push(s.w + 1.092 * rnorm());
  }
  function init() {
    var host = document.getElementById("fig141");
    var sel = document.getElementById("m141");
    var readout = document.getElementById("readout141");
    if (!host || !sel || !window.MDM) return;

    function draw() {
      var ml = sel.value === "ml";
      var C = new MDM.Chart(host, {
        height: 360,
        margin: { top: 24, right: 24, bottom: 54, left: 62 },
        xDomain: [0.4, 8.6],
        yDomain: [-3.3, 3.3],
        xTickValues: [1, 2, 3, 4, 5, 6, 7, 8],
        xFormat: function (v) { return String(v); },
        yTicks: 5,
        xLabel: "学校", yLabel: "w（学校层面变量）"
      });
      C.setScales([0.4, 8.6], [-3.3, 3.3]).axes();
      C.hline(0, { color: "var(--line)", dash: "2 4" });

      for (var i = 0; i < SCHOOLS.length; i++) {
        var s = SCHOOLS[i];
        if (s.obs) {
          C.dots([[s.id, s.w]], { color: "var(--ink-3)", r: 4.5 });
        } else if (ml) {
          C.dots([[s.id, s.w]], { color: "var(--series-1)", r: 6 });
        } else {
          var pts = [];
          for (var k = 0; k < 20; k++) {
            pts.push([s.id + (k - 9.5) * 0.035, SL[s.id][k]]);
          }
          C.dots(pts, { color: "var(--series-2)", r: 2.2, ring: false });
        }
      }

      readout.innerHTML = ml
        ? "多水平 MI：每个缺失学校只得到一个 w 值，校内 SD = 0.000；w 的合并 SE = 0.037，df = 49.6。这符合「w 是学校层面变量」的事实。"
        : "单水平 MI：每个缺失学校的 20 名学生各得到一个 w 值，校内 SD = 1.092（真实应为 0）；w 的合并 SE = 0.028，df = 179.7。它把 100 所学校当成了 2000 个独立个体，标准误被低估、df 被夸大。";
    }

    sel.addEventListener("change", draw);
    draw();
  }

  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 14.1 的读法：灰点是观测到的学校层面 $w$，三所缺失学校（6、7、8）在多水平填补下各得到一个点（蓝色），与「$w$ 在校内恒定」一致；单水平填补却给每所学校的 20 名学生各抽一个 $w$（橙色散布），校内标准差达到 1.09。后果不是「点估计一定偏很多」，而是**标准误与自由度错了**：单水平 MI 把 100 所学校的信息当成 2000 名学生的信息，给出更小的 SE（0.028 vs 0.037）和更大的 df（179.7 vs 49.6），对学校层面变量的推断过度自信。

---

## 14.3 混合反应类型的填补

实质模型中完全观测的类别变量，只要作为协变量纳入填补模型，就可用 14.2 的方法处理。更一般的情形是它们**有缺失值**。为此对类别变量使用**潜正态模型**：由类别变量导出的潜正态变量，与连续变量一起纳入多元多水平正态填补模型。

### 情形 I：二元变量

考虑 (14.1) 的特例：只有一个二元协变量 $X_{ij}$，并去掉上标（PDF 印刷页 300）：

$$
Y_{ij}=\alpha_0+\alpha_1X_{ij}+u_j+e_{ij},\qquad
u_j\sim\mathrm{N}(0,\sigma_u^2),\quad e_{ij}\sim\mathrm{N}(0,\sigma_e^2).
\tag{14.3}
$$

为纳入 $X_{ij}$，把它看作来自潜正态变量 $Z_{ij}$，且 $X_{ij}=1$ 对应 $Z_{ij}>0$。填补模型 (14.2) 变为：

$$
\begin{aligned}
Y_{ij}&=\beta_{01}+u_{1j}+e_{1ij},\\
Z_{ij}&=\beta_{02}+u_{2j}+e_{2ij},\\
\Pr(X_{ij}=1)&=\Pr(Z_{ij}>0),\\
\begin{pmatrix}u_{1j}\\u_{2j}\end{pmatrix}&\sim\mathrm{N}(0,\Omega_u),\\
\begin{pmatrix}e_{1ij}\\e_{2ij}\end{pmatrix}&\sim
\mathrm{N}\!\left(0,\Omega_e=
\begin{pmatrix}\sigma_1^2&\sigma_{12}\\ \sigma_{12}&1\end{pmatrix}\right).
\end{aligned}
\tag{14.4}
$$

第一水平潜正态变量的方差被约束为 1，模型才可识别。于是

$$
\Pr(X_{ij}=1)=\Pr(Z_{ij}>0)
=\Pr\{e_{2ij}>-(\beta_{02}+u_{2j})\}
=\Phi(\beta_{02}+u_{2j}),
$$

其中 $\Phi$ 是标准正态 CDF。换句话说，(14.4) 的潜正态结构对应填补模型中的 **probit 链接**，而不是更常见的 logit 链接。作者的经验是：logit 与 probit 给出的预测概率（进而填补值）差异没有实际重要性；潜正态让 MCMC 程序大为简化。

**算法（在 14.2 的 MCMC 上扩展）：**

1. 把缺失的 $X_{ij}$ 随机初始化为 1 或 0。
2. 初始化潜变量：$X_{ij}=1$ 时 $Z_{ij}=1$；$X_{ij}=0$ 时 $Z_{ij}=-1$。
3. 以 $Z_{ij}$ 为条件，照 14.2 的多元正态 MCMC 更新 (14.4) 的参数，并从适当的条件分布填补连续变量 $Y_{ij}$ 的缺失值。
4. 更新 $X_{ij}$：
   - (a) 若 $X_{ij}$ 缺失：对每对 $i,j$，从给定当前参数下 $Z_{ij}\mid Y_{ij}$ 的条件正态分布抽 $Z_{ij}$；若 $Z_{ij}>0$ 设 $X_{ij}=1$，否则设 0。
   - (b) 若 $X_{ij}$ 观测：先抽提议值 $\tilde Z_{ij}$；若 $\operatorname{sign}(\tilde Z_{ij})=\operatorname{sign}(X_{ij}-0.5)$，接受；否则重抽直到接受。接受后设 $Z_{ij}=\tilde Z_{ij}$。
5. 迭代步骤 3–4 至收敛。

步骤 3 的 MCMC 需尊重潜正态方差 $\sigma_2^2=1$ 的约束。最容易的做法是**一次更新第一水平协方差矩阵的一个元素**（Browne 2006；Carpenter and Kenward 2013, p.97）。如有需要，4(b) 的拒绝抽样可换成从适当截断正态分布的一次抽样（Carpenter and Kenward 2013, p.96）。

### 情形 II：有序变量

有序数据用**比例 probit 模型**。设实质模型 (14.3) 中的 $X_{ij}$ 有序，取值 $m=1,\dots,M$。填补模型同样使用潜正态 $Z_{ij}$，方差约束为 1；但为区分各类别，还把 $Z_{ij}$ 的**均值约束为零**，并用 $(M-1)$ 个切点 $\gamma_1,\dots,\gamma_{M-1}$ 取代 $\beta_{02}$：

$$
\begin{aligned}
\Pr(X_{ij}=1)&=\Pr(Z_{ij}<\gamma_1+u_{2j})=\Phi(\gamma_1+u_{2j}),\\
\Pr(X_{ij}=m)&=\Pr(\gamma_{m-1}+u_{2j}<Z_{ij}<\gamma_m+u_{2j})\\
&=\Phi(\gamma_m+u_{2j})-\Phi(\gamma_{m-1}+u_{2j}),\qquad m=2,\dots,M-1,\\
\Pr(X_{ij}=M)&=\Pr(Z_{ij}>\gamma_{M-1}+u_{2j})=1-\Phi(\gamma_{M-1}+u_{2j}).
\end{aligned}
\tag{14.6}
$$

> **注意：** 原书在这一段的最后一个式子里写的是 $\gamma_M$，但前文只定义了 $\gamma_1,\dots,\gamma_{M-1}$。按比例 probit 的标准形式，最后一类应为 $\gamma_{M-1}$。这是原书的笔误（PDF 印刷页 301），本讲按 $\gamma_{M-1}$ 写。

同时有连续与有序变量时，MCMC 要更新潜变量 $\{Z_{ij}\}$ 与 $\gamma=(\gamma_1,\dots,\gamma_{M-1})$：

$$
f(\{Z_{ij}\},\gamma\mid \beta_{01},u,\Omega_u,\Omega_e,\{Y_{ij}\},\{X_{ij}\})
=f(\{Z_{ij}\}\mid\gamma,\dots)\,f(\gamma\mid\dots),
$$

其中 $\gamma$ 用 Metropolis 步更新，$\{Z_{ij}\}$ 仍用拒绝抽样。细节见 Carpenter and Kenward (2013, p.102)。

### 情形 III：无序类别变量

设实质模型中的 $X_{ij}$ 有 $M$ 个水平的无序类别变量；为简便假定定义在第一水平并去掉上标。它通常通过 $M-1$ 个虚拟变量进入实质模型。以 3 个水平为例（推广到 $M$ 个不涉及新概念），实质模型为（PDF 印刷页 301）：

$$
Y_{ij}=\alpha_0+\alpha_1X_{2ij}+\alpha_2X_{3ij}+u_j+e_{ij},\qquad
u_j\sim\mathrm{N}(0,\sigma_u^2),\quad e_{ij}\sim\mathrm{N}(0,\sigma_e^2),
\tag{14.5}
$$

其中 $X_{2ij}=1$ 当 $X_{ij}=2$，否则 0；$X_{3ij}=1$ 当 $X_{ij}=3$，否则 0。在填补模型 (14.4) 中引入 $3-1=2$ 个潜正态变量：

$$
\begin{aligned}
Y_{ij}&=\beta_{01}+u_{1j}+e_{1ij},\\
Z_{1ij}&=\beta_{02}+u_{2j}+e_{2ij},\\
Z_{2ij}&=\beta_{03}+u_{3j}+e_{3ij},\\
\Pr(X_{ij}=1)&=\Pr(Z_{1ij}>Z_{2ij}>0),\\
\Pr(X_{ij}=2)&=\Pr(Z_{2ij}>Z_{1ij}>0),\\
\Pr(X_{ij}=3)&=\Pr(Z_{1ij}<0\ \text{且}\ Z_{2ij}<0).
\end{aligned}
\tag{14.6}
$$

第一水平协方差矩阵中潜正态变量的方差约束为 1；分析中通常还把它们的协方差约束为 0（由最大指标模型导出的协方差为 0.5；Carpenter and Kenward 2013, p.115）。MCMC 是二元情形的自然扩展：

- (i) 当 $X_{ij}$ 缺失时，从条件正态分布抽 $(Z_{1ij},Z_{2ij})$，再导出 $X_{ij}$ 的类别；
- (ii) 当 $X_{ij}$ 观测时，从条件正态分布抽提议值，接受第一个与 $X_{ij}$ 类别相容的提议值。

若有三个或更多类别变量，有两种做法：

1. **分别纳入**潜正态表述：近似对应于与**部分关联对数线性模型**一致的填补，对多数设定足够；
2. **合并为一个变量**：把 $K,L,M$ 个类别合成 $KLM$ 个水平，近似相当于把对数线性模型**饱和**（Carpenter and Kenward 2013, p.121）。

### 14.3.1 几点说明

- 模型 (14.2) 为填补层级中**所有水平**的缺失值提供了有效框架；潜正态表述可推广到二元、有序、无序分类变量，也可把思想直接带入 (14.2) 处理任一水平上的缺失。
- 若从相容的填补模型出发，把辅助变量（任何类型）作为**附加反应变量**纳入，则对它们边际化后得到相容的填补模型；因此实践中把完全观测的辅助变量作为附加反应变量，可能比作为协变量更可取。
- 潜正态方法还可更广泛地用于泊松等其他离散分布；偏态连续分布可用 Box–Cox 变换（Goldstein 2011, 第 16 章）。
- 这些扩展可看作**广义位置模型**的近似：类别数据用潜正态结构建模，从而得到计算上可行的联合似然（Carpenter and Kenward 2013, p.121）。
- 进一步扩展的潜力：第一水平允许随机协方差矩阵（Carpenter and Kenward 2013, p.226；Yucel 2011）。

### 交互演示：图 14.2　潜正态阈值：二元与有序

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 14.2　潜正态模型：阈值如何决定类别概率</p>
    <p class="viz-sub">教学示意。二元情形 $Z\sim\mathrm{N}(\mu,1)$，$X=1$ 当且仅当 $Z>0$；有序情形 $Z\sim\mathrm{N}(0,1)$，切点 $\gamma_1,\gamma_2$ 把实数轴分成三类。拖动滑杆，观察概率如何随 $\mu$ 或 $\gamma_1$ 变化。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="m142">模型</label>
        <select id="m142">
          <option value="bin" selected>二元变量（probit）</option>
          <option value="ord">有序变量（3 类）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="p142"><span id="lab142">潜在均值 μ</span>：<output id="p142-out">0.00</output></label>
        <input type="range" id="p142" min="-2" max="2" step="0.05" value="0">
      </div>
    </div>
    <div id="fig142"></div>
    <div class="viz-readout" id="readout142"></div>
    <div class="viz-legend" id="legend142"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig142");
    var sel = document.getElementById("m142");
    var sl = document.getElementById("p142");
    var out = document.getElementById("p142-out");
    var lab = document.getElementById("lab142");
    var readout = document.getElementById("readout142");
    var legend = document.getElementById("legend142");
    if (!host || !sel || !window.MDM) return;

    function curvePts(a, b, mu) {
      var pts = [];
      var n = 60;
      for (var k = 0; k <= n; k++) {
        var x = a + (b - a) * k / n;
        pts.push([x, MDM.dnorm(x - mu)]);
      }
      return pts;
    }

    function draw() {
      var ord = sel.value === "ord";
      var v = parseFloat(sl.value);
      var mu = ord ? 0 : v;
      var g1 = ord ? v : 0;
      var g2 = g1 + 1.2;
      out.textContent = v.toFixed(2);
      lab.textContent = ord ? "切点 γ1（γ2 = γ1 + 1.2）" : "潜在均值 μ";

      var C = new MDM.Chart(host, {
        height: 330,
        margin: { top: 24, right: 24, bottom: 50, left: 54 },
        xDomain: [-4, 4],
        yDomain: [0, 0.45],
        xTicks: 5, yTicks: 4,
        xLabel: "潜变量 z", yLabel: "密度"
      });
      C.setScales([-4, 4], [0, 0.45]).axes();

      var colors = ["var(--series-1)", "var(--series-4)", "var(--series-2)"];
      if (ord) {
        C.area(curvePts(-4, g1, 0), { color: colors[0], opacity: 0.18 });
        C.area(curvePts(g1, g2, 0), { color: colors[1], opacity: 0.18 });
        C.area(curvePts(g2, 4, 0), { color: colors[2], opacity: 0.18 });
        C.vline(g1, { color: "var(--line-strong)", dash: "4 4", label: "γ1" });
        C.vline(g2, { color: "var(--line-strong)", dash: "4 4", label: "γ2" });
      } else {
        C.area(curvePts(0, 4, mu), { color: colors[0], opacity: 0.18 });
        C.vline(0, { color: "var(--line-strong)", dash: "4 4", label: "0" });
      }
      C.line(curvePts(-4, 4, mu), { color: "var(--ink-2)", width: 2 });

      if (ord) {
        var p1 = MDM.pnorm(g1);
        var p2 = MDM.pnorm(g2) - MDM.pnorm(g1);
        var p3 = 1 - MDM.pnorm(g2);
        readout.innerHTML = "γ1 = " + g1.toFixed(2) + "，γ2 = " + g2.toFixed(2) +
          "：P(X=1) = " + p1.toFixed(3) + "，P(X=2) = " + p2.toFixed(3) +
          "，P(X=3) = " + p3.toFixed(3) + "。三类概率之和为 1。";
        legend.innerHTML =
          '<span class="item"><span class="swatch" style="background:var(--series-1)"></span>X = 1</span>' +
          '<span class="item"><span class="swatch" style="background:var(--series-4)"></span>X = 2</span>' +
          '<span class="item"><span class="swatch" style="background:var(--series-2)"></span>X = 3</span>';
      } else {
        var p = MDM.pnorm(mu);
        readout.innerHTML = "μ = " + mu.toFixed(2) +
          "：P(X=1) = Φ(μ) = " + p.toFixed(3) +
          "，P(X=0) = " + (1 - p).toFixed(3) +
          "。潜正态方差固定为 1，所以只有均值影响概率；这就是 probit 链接。";
        legend.innerHTML =
          '<span class="item"><span class="swatch" style="background:var(--series-1)"></span>X = 1（Z > 0）</span>' +
          '<span class="item"><span class="swatch" style="background:var(--ink-3)"></span>X = 0（Z ≤ 0）</span>';
      }
    }

    sel.addEventListener("change", draw);
    sl.addEventListener("input", draw);
    draw();
  }

  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 14.2 的读法：二元模式下，潜正态的均值 $\mu=\beta_{02}+u_{2j}$ 决定 $P(X=1)=\Phi(\mu)$；把 $\mu$ 从 −2 拖到 2，概率从 0.023 升到 0.977。有序模式下，均值固定为 0，切点 $\gamma_1$ 移动时三类概率重新分配。注意潜正态的**方差固定为 1**：没有这个约束，$\mu$ 与方差不可同时识别。

---

## 14.4 协变量的交互作用与一般函数

现有缺失数据方法（包括 14.3 的方法）不能恰当处理预测变量之间的**交互作用**（包括多项式项），因为它们都假定变量之间是**条件线性**关系。分析师采用过三种做法：

1. 填补时忽略交互项/多项式项，填补后再把相关取值相乘（参见 13.6.5）；
2. 把每个交互项/多项式项当作「又一个变量」（JAV），无视它与其它变量的确定性关系；
3. 预测均值匹配（PMM）：从填补模型确定的供体池中抽缺失值，试图通过「从无缺失的可比记录中填补」来保持非线性关系。

Von Hippel (2009) 批评第 1、3 种，提倡 JAV；但 Seaman, Bartlett, and White (2012) 表明：在 MAR 下，实质模型是线性回归时 JAV 可能表现不佳，实质模型是 logistic 回归时通常不能令人满意。

**本章的做法：** 把联合填补模型定义为**实质模型与协变量边际模型的乘积**。实质模型通常是「反应变量在给定协变量下的模型」；协变量边际模型描述 $X$ 的分布。

以多元正态数据为例。实质模型（PDF 印刷页 304）：

$$
Y_i=\alpha_0+\alpha_1X_i+\alpha_2X_i^2+e_i,\qquad
e_i\overset{\text{i.i.d.}}{\sim}\mathrm{N}(0,\sigma_{Y|X}^2).
\tag{14.7}
$$

$X$ 部分观测，边际分布为正态。$Y$ 与 $X$ 的联合分布没有已知形式，但可写成

$$
f(Y,X)=f(Y\mid X)f(X).
\tag{14.8}
$$

样本中记录 $i$ 的似然为

$$
\mathcal{L}(Y,X)=f(Y\mid X;\theta_{Y|X})f(X;\theta_X)
=\left[\frac{1}{\sqrt{2\pi\sigma_{Y|X}^2}}
\exp\left\{-\frac{(Y_i-(\alpha_0+\alpha_1X_i+\alpha_2X_i^2))^2}{2\sigma_{Y|X}^2}\right\}\right]
\left[\frac{1}{\sqrt{2\pi\sigma_X^2}}
\exp\left\{-\frac{(X_i-\mu_X)^2}{2\sigma_X^2}\right\}\right].
\tag{14.9}
$$

$(\theta_{Y|X},\theta_X)$ 分别是 $Y$ 对 $X$ 的回归与 $X$ 边际分布的参数。若 $\alpha_2=0$，$(Y,X)$ 联合正态，可回到 14.2 的方法；(14.8) 的优势在 $f(Y\mid X)$ 含非线性函数（可能含交互作用）时显现——这类关系在 (14.2) 中无法捕捉。

**MCMC 算法：**

1. 为所有参数与所有缺失观测选初始值。
2. 以 $X$ 为条件，用适当的 MCMC 更新 $\theta_{Y|X}$；再抽取（填补）$Y$ 的缺失值。
3. 依次对 $X$ 的每个缺失值：
   - (a) 从合适的对称提议分布抽提议值 $X^\star$，例如 $\mathrm{N}(X_{\text{current}},c\sigma_X^2)$，常数 $c$ 通常取 0.5；
   - (b) 用 Metropolis–Hastings 步，以概率
     $$
     \min\left\{1,\frac{\mathcal{L}(X^\star)}{\mathcal{L}(X)}\right\}
     $$
     接受，其中 $\mathcal{L}(X)=f(Y\mid X,\theta_{Y|X})f(X\mid\theta_X)$，在本例中取 (14.9) 的形式。
4. 在 $X$ 的当前值下更新 $\theta_X$。

步骤 2–4 重复若干次以预热；然后记录一套填补；再更新较少次数，记录第二套，依此类推。随后对每套拟合实质模型，用 Rubin 规则合并。**或者**：若实质模型恰好就是 (14.8) 中的 $f(Y\mid X)$，可直接从 MCMC 抽样取得 $\theta_{Y|X}$ 的后验汇总量。

**关键概念：实质模型被显式嵌入填补模型。** 因此拟合填补模型就给出实质模型参数的估计；对「用于构造填补模型的那个实质模型」而言，MI 的两阶段过程并非必需。但填补方法往往仍更可取，因为：

- 可在填补模型中纳入辅助变量，提高 MAR 可信度、改进预测；
- 填补与分析可分开进行；
- 可对最一般的模型填补，再用填补后数据做模型选择；
- 填补为敏感性分析提供自然途径（第 19 章）。

**多水平推广：** (14.7) 可以是多水平模型，线性预测子含连续与离散协变量的非线性关系；协变量的边际模型本身可以是 14.2 那类多水平多元模型，反应变量混合取自层级的不同水平。Goldstein, Carpenter, and Browne (2014) 用模拟说明，这一做法产生无偏且有效的估计量。

### 交互演示：图 14.3　非线性关系：线性填补 vs 相容的条件分布

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 14.3　含 $X^2$ 的实质模型：两种填补的差别</p>
    <p class="viz-sub">教学示意（$N=240$，$Y=1+0.5X+0.8X^2+0.7\varepsilon$，$X$ 随机缺失 35%）。橙线是线性填补模型 $X\sim Y$；蓝点是按 $f(Y\mid X)f(X)$ 从条件分布抽出的 $X$。切换做法，看填补点落在哪里，以及 $X^2$ 系数如何变化。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="m143">填补方法</label>
        <select id="m143">
          <option value="lin" selected>线性填补 X ~ Y</option>
          <option value="con">相容条件分布 f(Y|X)f(X)</option>
        </select>
      </div>
    </div>
    <div id="fig143"></div>
    <div class="viz-readout" id="readout143"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>观测</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>线性填补</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>相容填补</span>
    </div>
  </div>
</div>
<script>
(function () {
  function lcg(seed) {
    var s = seed >>> 0;
    return function () {
      s = (1664525 * s + 1013904223) >>> 0;
      return s / 4294967296;
    };
  }
  var r = lcg(1415);
  function rnorm() {
    var u = 1 - r(), v = r();
    return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
  }
  function ols2(y, x, mask) {
    var n = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (var i = 0; i < y.length; i++) {
      if (mask && mask[i]) continue;
      n++; sx += x[i]; sy += y[i]; sxx += x[i] * x[i]; sxy += x[i] * y[i];
    }
    var den = n * sxx - sx * sx;
    var b1 = (n * sxy - sx * sy) / den;
    var b0 = (sy - b1 * sx) / n;
    var sse = 0;
    for (i = 0; i < y.length; i++) {
      if (mask && mask[i]) continue;
      var e = y[i] - (b0 + b1 * x[i]);
      sse += e * e;
    }
    return { b0: b0, b1: b1, sd: Math.sqrt(sse / (n - 2)) };
  }
  function ols3(y, x1, x2) {
    var A = [[0, 0, 0], [0, 0, 0], [0, 0, 0]], B = [0, 0, 0];
    for (var i = 0; i < y.length; i++) {
      var v = [1, x1[i], x2[i]];
      for (var a = 0; a < 3; a++) {
        B[a] += v[a] * y[i];
        for (var b = 0; b < 3; b++) A[a][b] += v[a] * v[b];
      }
    }
    for (a = 0; a < 3; a++) {
      var p = a;
      for (var k = a + 1; k < 3; k++) if (Math.abs(A[k][a]) > Math.abs(A[p][a])) p = k;
      var tmp = A[a]; A[a] = A[p]; A[p] = tmp;
      var tb = B[a]; B[a] = B[p]; B[p] = tb;
      var d = A[a][a];
      for (b = a; b < 3; b++) A[a][b] /= d;
      B[a] /= d;
      for (k = 0; k < 3; k++) {
        if (k === a) continue;
        var f = A[k][a];
        for (b = a; b < 3; b++) A[k][b] -= f * A[a][b];
        B[k] -= f * B[a];
      }
    }
    return B;
  }
  var N = 240, X = [], Y = [], MISS = [];
  for (var i = 0; i < N; i++) {
    var x = rnorm();
    var y = 1 + 0.5 * x + 0.8 * x * x + 0.7 * rnorm();
    X.push(x); Y.push(y); MISS.push(r() < 0.35);
  }
  var fit = ols2(X, Y, MISS);
  var LIN = X.slice(), CON = X.slice();
  for (i = 0; i < N; i++) {
    if (!MISS[i]) continue;
    LIN[i] = fit.b0 + fit.b1 * Y[i] + fit.sd * rnorm();
    var d = (2 * (Y[i] - 1) + 0.5 * 0.6) / 0.96;
    if (d > 0) {
      var r1 = (-0.5 + Math.sqrt(d)) / 1.6;
      var r2 = (-0.5 - Math.sqrt(d)) / 1.6;
      var w1 = Math.exp(-0.5 * r1 * r1);
      var w2 = Math.exp(-0.5 * r2 * r2);
      CON[i] = (r() < w1 / (w1 + w2) ? r1 : r2) + 0.15 * rnorm();
    } else {
      CON[i] = -0.3125 + 0.6 * rnorm();
    }
  }
  function b2of(v) {
    return ols3(Y, v, v.map(function (z) { return z * z; }));
  }
  var BL = b2of(LIN), BC = b2of(CON);

  function init() {
    var host = document.getElementById("fig143");
    var sel = document.getElementById("m143");
    var readout = document.getElementById("readout143");
    if (!host || !sel || !window.MDM) return;

    function draw() {
      var con = sel.value === "con";
      var C = new MDM.Chart(host, {
        height: 390,
        margin: { top: 24, right: 24, bottom: 54, left: 58 },
        xDomain: [-2.2, 2.2],
        yDomain: [-1.5, 5.5],
        xTicks: 5, yTicks: 5,
        xLabel: "X", yLabel: "Y"
      });
      C.setScales([-2.2, 2.2], [-1.5, 5.5]).axes();

      var curve = [];
      for (var xx = -2.2; xx <= 2.21; xx += 0.02) {
        curve.push([xx, 1 + 0.5 * xx + 0.8 * xx * xx]);
      }
      C.line(curve, { color: "var(--line-strong)", width: 1.5, dash: "5 4" });

      var obs = [], imp = [];
      for (var i = 0; i < N; i++) {
        if (MISS[i]) imp.push([con ? CON[i] : LIN[i], Y[i]]);
        else obs.push([X[i], Y[i]]);
      }
      C.dots(obs, { color: "var(--ink-3)", r: 2.4 });
      C.dots(imp, { color: con ? "var(--series-1)" : "var(--series-2)", r: 3.2 });

      if (!con) {
        var lp = [];
        for (var yy = -1.5; yy <= 5.51; yy += 0.1) {
          var xv = fit.b0 + fit.b1 * yy;
          if (xv >= -2.2 && xv <= 2.2) lp.push([xv, yy]);
        }
        C.line(lp, { color: "var(--series-2)", width: 2, dash: "4 4", opacity: 0.8 });
      }

      readout.innerHTML = "线性填补：X 系数 " + BL[1].toFixed(3) +
        "，X² 系数 " + BL[2].toFixed(3) +
        "；相容填补：X 系数 " + BC[1].toFixed(3) +
        "，X² 系数 " + BC[2].toFixed(3) +
        "（真值 0.5 / 0.8）。线性填补把 X|Y 当成一条直线，" +
        "强迫填补点落在橙线上；相容填补允许 X 落在抛物线的两支上，" +
        "因此保留了 X² 的信息。";
    }

    sel.addEventListener("change", draw);
    draw();
  }

  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 14.3 的读法：虚线是真实的二次关系 $Y=1+0.5X+0.8X^2$，灰点是观测。线性填补假定 $X\mid Y$ 是一条直线，橙色填补点被压在这条线上（虚线橙线），得到的 $X^2$ 系数约 0.55；相容填补按 $f(Y\mid X)f(X)$ 从条件分布抽样，点落在抛物线的两支附近，$X^2$ 系数约 0.79。这就是 14.4 的核心：**填补模型的条件关系必须与实质模型一致**，否则二次项/交互项的信息会在填补时被抹掉。

---

## 14.5 粗化数据

测量误差是**数据粗化**（data coarsening）的一个例子，由 Heitjan and Rubin (1991) 形式化：观测状态介于完全缺失与完全已知之间。MI 在此很有吸引力（Ghosh-Dastidar and Schafer 2003；Yucel and Zaslavsky 2005；Raghunathan 2006；Cole et al. 2006）。Reiter (2008) 给出了分析师不希望在实质分析中合并实质数据集与验证数据集时的 Rubin 规则修正。

常见情形：

- 某反应变量的部分值确切已知，其余只知道落在某区间内，区间内按某概率分布分布；**截断**是简单特例；
- 回顾性数据中，距事件发生时间只知区间估计；
- IPD 荟萃分析中，某关键预后变量在某些研究以连续尺度记录，另一些只以二元或有序尺度记录。对粗化数据的底层值作适当 MI，可让底层值用于回归调整；若该变量是关键混杂因素，这一点尤为重要。

**理想化设定：** 把 $Y_1$ 对可能非线性的 $g(Y_2)$ 回归，$Y_2$ 对一部分个体缺失；但对所有个体都观测到 $Y_2$ 的粗化版本 $Z$。假定 $Y_1\mid g(Y_2)$ 正态，粗化过程对分析可忽略。三种情形：

1. **情形 I**：$Z$ 离散，定义 $Y_2$ 所在区间；截断是特例。
2. **情形 II**：$f(Y_2\mid Z)$ 或 $f(Z\mid Y_2)$ 已知，或部分个体同时观测到 $(Y_2,Z)$。
3. **情形 III**：无金标准，$Y_2$ 全部缺失。

### 情形 I

$(Y_1,Y_2)$ 的联合分布为 $f(Y_1\mid g(Y_2))f(Y_2)$。需假定边际分布 $f(Y_2)$；通常有部分 $Y_2$ 观测值可提供指引。之后用 14.3 的 MCMC 拟合与 $g$ 相容的模型。**关键操作：在 MCMC 更新中，缺失 $Y_{i2}$ 的提议值只有落在与观测到的 $Z_{i2}$ 一致的取值范围内才会被接受。** 这样得到的填补数据中没有 $Y_{i2}$ 的缺失值。若 $g$ 线性，可用双变量正态填补模型。

### 情形 II

联合分布为 $(Y_1,Y_2,Z)$。

- 若 $f(Y_2\mid Z)$ 已知：写成 $f(Y_1,Y_2,Z)=f[Y_1\mid g(Y_2)]f(Y_2\mid Z)f(Z)$，假定给定 $g(Y_2)$ 时 $Y_1$ 与 $Z$ 独立（合理，因为 $Z$ 是 $Y_2$ 的粗化）。$Z$ 完全观测时无须为它指定边际分布。可直接用 14.3 填补 $Y_2$，利用 $Y_1$ 与 $Z$ 的信息。若 $f(Y_2\mid Z)$ 的参数未知，只要有些个体同时观测到 $Y_2$ 与 $Z$，就可在 MCMC 内估计；形式未知时，可选一个与数据及背景知识一致的模型。
- 若 $f(Z\mid Y_2)$ 已知或更易建模：写成 $f(Y_1,Y_2,Z)=f[Y_1\mid g(Y_2)]f(Z\mid Y_2)f(Y_2)$，同样假定给定 $g(Y_2)$ 时 $Y_1$ 与 $Z$ 独立。需为部分可观测的 $Y_2$ 选边际分布；$f(Z\mid Y_2)$ 的参数可与边际分布参数一并在 MCMC 中估计。
- **验证数据情形**：主数据集不含 $Y_2$，次级验证数据集同时含 $Y_2$ 与 $Z$。两种做法：
  - (i) 从主数据集取 $Z$、从验证数据集取 $Y_2$ 与 $Z$，仅用 $Z$ 填补 $Y_2$，创建 $K$ 个填补向量，分别拟合实质模型并用 Rubin 合并。**此时填补模型与实质模型不相容**（不含实质模型的所有变量与结构），Rubin 规则的推断可能不可靠。
  - (ii) 把主数据集与验证数据集放在一起，填补所有缺失（$Y_1$ 在验证部分缺失、$Y_2$ 在主数据集部分缺失），对合并后的填补数据拟合实质模型，再用 Rubin 合并。只要实质模型拟合于合并数据，Rubin 规则就适用；若只想拟合主数据集（不含验证部分），需用 Reiter (2008) 的修正。

### 情形 III

只能通过「把底层未粗化值与观测粗化值联系起来的模型」恢复。简单版本：$Y_2$ 与 $Y_3$ 都是对同一真实底层值带测量误差的测量。实质模型与测量误差联合模型可写为

$$
Y_{i1}=\gamma_0+u_i+e_{i1},\qquad
Y_{i2}=u_i+e_{i2},\qquad
Y_{i3}=u_i+e_{i3},
$$

其中 $u_i\sim\mathrm{N}(0,\sigma_u^2)$，与 $(e_{i2},e_{i3})^T\sim\mathrm{N}(0,\Omega_e)$ 独立，通常也与 $e_{i1}\sim\mathrm{N}(0,\sigma^2)$ 独立。对个体 $i$，实质模型是把 $Y_{i1}$ 对底层值估计 $(\gamma_0+u_i)$ 作线性回归；$\gamma_0$ 可吸收进截距。这个模型是 14.2 多水平 MI 模型的特例。由于实质模型已显式嵌入填补模型，这里并不需要进行填补；但实践中通常希望纳入比实质模型更多的变量，此时 MI 是自然做法。

---

## 14.6 记录连锁

考虑把两个文件连锁：主文件（file of interest, FOI）与次级、通常更大的连锁文件（linking data file, LDF）。希望把「已连锁」记录中的变量从 LDF 转移到 FOI。概率记录连锁的标准做法是：用一组匹配变量（matching variables, MV），对 FOI 中的记录 $i$ 与 LDF 中的候选记录 $j=1,\dots,M(i)$ 计算匹配概率；由此导出权重 $W_{ij}=\log_2 R_{ij}$；设定阈值，把 $W_{ij}$ 最高的 LDF 记录连锁起来。

MI 的改进思路：LDF 中常含不属于 MV 的额外变量。把权重归一化为**先验** $p_{ij}$；用真实匹配估计的「给定 FOI 变量时 LDF 变量的分布」作为**似然**；计算**后验**权重 $\pi_{ij}$；再按 $\pi_{ij}$ 抽样确定连锁，从而传播匹配的不确定性。

对确定匹配的个体 $i$，令 $Y_i^{\mathrm{LDF}}$ 表示 LDF 中的变量（MV 除外），$Y_i^{\mathrm{FOI}}$ 表示 FOI 中的变量（含 MV）。步骤：

1. 对确定连锁的记录，用 14.2 的多元反应模型估计 $f(Y_i^{\mathrm{LDF}}\mid Y_i^{\mathrm{FOI}})$。
2. 对每条未确定连锁的记录 $i$，把权重归一化得到先验 $p_{ij}$。
3. 计算后验 $\pi_{ij}\propto p_{ij}\,f(Y_i^{\mathrm{LDF}}\mid Y_i^{\mathrm{FOI}})$ 并归一化。
4. 对每条未确定连锁的记录 $i$，以概率 $\pi_{ij}$ 从 $M(i)$ 条候选记录中抽一条，生成 $K$ 套填补数据。也可对 $\pi_{ij}$ 设阈值，对所有 $\pi_{ij}$ 都低于阈值的记录直接填补「未连锁」。

**关键警告：不要在一次分析中把 MV 的信息用两次**——一次在先验、一次在似然。由于按定义把 LDF 中的 MV 排除在 $Y_i^{\mathrm{LDF}}$ 之外，这一做法合理的条件是

$$
f(Y_i^{\mathrm{LDF}},\mathrm{MV}_i\mid Y_i^{\mathrm{FOI}})
=f(Y_i^{\mathrm{LDF}}\mid Y_i^{\mathrm{FOI}})\,
f(\mathrm{MV}_i^{\mathrm{LDF}}\mid Y_i^{\mathrm{FOI}}),
$$

即在给定 $Y_i^{\mathrm{FOI}}$ 下，MV 与 LDF 中的其他变量近似条件独立。若不成立，通常更可取的是弃去先验 $p_{ij}$，把匹配变量直接纳入 $Y_i^{\mathrm{LDF}}$。

Goldstein, Harron, and Wade (2012) 的模拟表明：(i) 上述方法可以优于单纯的概率匹配；(ii) 对未匹配记录直接填补，往往又优于概率匹配与上述方法。记录连锁再次显示 MI 的吸引力：它把连锁与缺失数据的处理统一起来，并恰当传播不确定性。

---

## 14.7 应用

### 14.7.1 班级规模数据

数据来自一项考察班级规模对英格兰小学入学儿童学习影响的研究（Blatchford et al. 2002）。读写与算术在入学第一年（reception class）开始时与学年末各测一次；班级规模是该儿童在学年内所在班级的平均规模（许多学校约一半儿童 9 月入学，其余较年幼者在圣诞节后加入）。

实质模型（14.10）的结局是学年末数学成绩，协变量包括：入学前数学 $x_1$、入学前读写 $x_2$、入学学期（第一学期 0，否则 1，$x_3$）、免费校餐资格（是 1，否 0，$x_4$）、性别（女 1，男 0，$x_5$）、月龄（以 51 个月为中心，$x_6$）、班级规模（以 25 为中心，$x_7$），以及 $x_1x_2$、$x_1^2$、$x_2^2$、$x_7^2$ 与一个回归样条项 $zx_7^2$（$z=0$ 当 $x_7<0$，$z=1$ 当 $x_7\ge0$）。样条项在班级规模 25 处与整体二次项光滑衔接。

$$
Y_{ij}=\beta_0+\sum_{k=1}^{7}\beta_kx_{kij}+\beta_8x_{1ij}x_{2ij}
+\beta_9x_{2ij}^2+\beta_{10}x_{1ij}^2+\beta_{11}x_{7ij}^2
+\beta_{12}z_{ij}x_{7ij}^2+u_j+e_{ij},
\tag{14.10}
$$

$u_j\sim\mathrm{N}(0,\sigma_u^2)$，与 $e_{ij}\sim\mathrm{N}(0,\sigma_e^2)$ 独立。示例数据中**只有班级规模缺失**。

用 14.3 的方法填补班级规模，使其与多水平结构及 (14.10) 的非线性关系一致。因为不纳入辅助变量，且用 (14.10) 中的变量填补，填补过程直接给出实质模型参数的后验分布，无须走「生成填补—逐套拟合—Rubin 合并」的全流程。班级规模的边际分布选正态（虽略正偏）。完整记录分析与全贝叶斯模型都用 MCMC：预热 500 次，2500 次更新估计后验均值与标准误；固定参数用均匀独立默认先验，方差用逆 Gamma(0.001, 0.001)，协方差矩阵用信息量极小的逆 Wishart 先验（Browne and Draper 2000）。

结果（表 14.1，原书为图/表，本讲未转录数值）：MI 的标准误更小，某些情形达 25%，反映部分观测记录带来的额外信息。但同时：免费校餐系数小了许多；入学前数学与读写交互项系数改变符号并在 5% 水平显著；入学前数学二次项系数改变符号且不再显著。图 14.1 比较完整记录与全数据的调整后数学成绩—班级规模关系：两曲线相似，纳入全部记录后班级规模效应在右端略减小。全模型儿童间残差方差为 $0.6^2$，从班级规模 15 到 23–30 的数学成绩下降约等于儿童间残差标准差——效应不容小觑。

### 14.7.2 个体患者数据荟萃分析

数据来自心力衰竭患者生存的 IPD 荟萃分析 MAGGIC（2012）：29 项研究、约 43,000 条患者记录。示例分析只用其中 3 项研究。实质模型是 LVEF（左心室射血分数）对年龄、性别、缺血性心脏病史、高血压史、心衰缺血性病因、心胸比（NYHA 1–4 有序量表）的线性回归。

- 缺血性病因在某项研究中**完全缺失**；除年龄、性别、研究外，所有变量都有零星缺失。
- LVEF 原本是连续、近似正态的百分比，但常常只有分类值：研究 1 与研究 2 只有「高于/低于 50%」的二分类（且部分患者连这个也缺失）。

研究识别项以两个虚拟变量纳入填补与实质模型；三个完全观测的协变量（研究、年龄、性别）作为协变量，其余作为反应，分类型取值用 14.3 的潜正态抽样。LVEF 同时有正态反应与二分类应答：正态者直接用正态值；二分类者属于 14.5 情形 I，从适当的正态分布抽值，但只接受落在观测侧（50% 切点之上或之下）的值。图 14.2 展示某套填补中研究 1、2 的连续 LVEF 直方图，并对照研究 3 的完全观测值；研究 1 的 LVEF 分布更低，提示心衰更严重。表 14.2 比较完整记录与 MI：完整记录分析排除了研究 3（病因完全缺失），MI 找回了该研究的信息，所有标准误变小，性别效应在 5% 水平显著。该分析用 10 套填补，预热 500 次，每 250 次更新取一套。

---

## 14.8 结论与软件

本章在若干方向上扩展了标准 MI：

- 连续与离散数据的混合，能以与多水平数据相容的方式填补，可在层级各水平上有效处理缺失；
- 可实施与非线性效应、交互作用相容的 MI；
- 可处理粗化数据（截断、区间、二分类粗化）；
- 可处理记录连锁的不确定性。

实现这些方法的软件是 **REALCOM**（Carpenter, Goldstein, and Kenward 2011），可从布里斯托大学免费获取，并有 Stata 接口；方法也已并入 Stat-JR。**本讲没有使用 REALCOM**；R 复算用 mice 的 `2l.pan`/`2lonly.norm` 与自写 MCMC 作教学演示。

---

## 教学补充 14.A　为什么多水平 FCS 会失去吸引力

单水平下，FCS 为每个 $Y_j$ 指定 $P(Y_j\mid Y_{-j})$，迭代抽样即可；联合分布只是隐式存在。多水平下，每个条件模型都需包含随机效应，而不同变量的随机效应结构可能不同：

- 若 $Y_1$ 是学生层面、$Y_2$ 是学校层面，$P(Y_1\mid Y_2,\dots)$ 需要学校随机截距，$P(Y_2\mid Y_1,\dots)$ 却是学校层面的模型；
- 条件模型之间的随机效应如何对应，并不自动一致；
- 每个条件模型都要处理层级结构、非平衡设计与多个水平的缺失，计算量与建模负担迅速上升。

联合建模则一次性指定 $(Y^{(1)},Y^{(2)})$ 的联合多水平正态分布与随机效应协方差 $\Omega_2$，所有条件分布由它导出，天然一致。代价是：联合模型可能拟合不佳，需要潜正态、Box–Cox、随机协方差等扩展；但至少**一致性是内建的**，而不是靠使用者逐条件模型维护。

这也解释了 14.2.1 的相容性为什么重要：联合模型本身保证了相容；一旦为了纳入辅助变量而改动模型，就要检查边际化后是否仍回到实质模型。

---

## 案例：三组教学模拟

原书没有随书数据，R 复算用三组教学构造：

1. **多水平结构**：100 所学校 × 20 名学生，$w$ 为学校层面变量，$y$ 缺失 30%、$w$ 整校缺失 20 所；比较完整数据、完整病例、多水平 MI、单水平 MI。
2. **非线性实质模型**：$Y=1+0.5X+0.8X^2+e$，$X$ 缺失 35%；比较完整病例、线性填补 $X\sim Y$、按 $f(Y\mid X)f(X)$ 的相容 MCMC。
3. **粗化数据**：$Y_2\sim\mathrm{N}(0,1)$，$Y_1=1+0.8Y_2+e$，60% 的 $Y_2$ 只知道正负号；比较完整数据、完整病例、把 0/1 当连续、条件均值单填补、截断正态 MI。

**所有数值都是教学构造，不是原书数据。**

## R 复算

脚本 `code/chapter-14.R` 已在 R 4.6.0 + mice 3.19.0 下实际运行（exit 0）。以下为**本次运行的逐字输出**：

```text
== 1. 多水平结构：把学校层面的变量当个体层面变量填补会怎样 ==
y 缺失 0.293；w 整校缺失 20/100 所

分析模型 y ~ x + w（真值：截距 1，x 0.6，w 0.5）
方法                 截距 (SE)          x (SE)          w (SE)
完整数据           0.971 ( 0.026)     0.620 ( 0.025)     0.461 ( 0.023)
完整病例           0.927 ( 0.035)     0.615 ( 0.034)     0.478 ( 0.031)
多水平 MI           0.936 ( 0.032)     0.608 ( 0.029)     0.473 ( 0.037)
  w 的合并 df：49.6
单水平 MI           0.940 ( 0.029)     0.612 ( 0.030)     0.479 ( 0.028)
  w 的合并 df：179.7

校内 w 的标准差（真实应为 0）：单水平 MI 1.092；多水平 MI 0.000
说明：单水平 MI 把学校层面的 w 当成 2000 个个体观测来填补，凭空制造了校内变异；
      它的 w 标准误更小、df 更大，把 100 所学校的信息当成了 2000 名学生的信息。
      多水平 MI 保持 w 在校内恒定，标准误更大，反映学校层面的不确定性。

== 2. 与非线性实质模型相容的填补（14.4 节） ==
X 缺失 0.343

实质模型 Y ~ X + X^2（真值：截距 1，X 0.5，X^2 0.8）
方法                             X (SE)           X^2 (SE)
完整数据               0.503 ( 0.032)     0.786 ( 0.023)
完整病例               0.447 ( 0.035)     0.763 ( 0.024)
线性填补 X~Y           0.480 ( 0.076)     0.541 ( 0.056)
相容 MCMC 填补         0.470 ( 0.037)     0.802 ( 0.024)
说明：线性填补把 X|Y 当成线性，与含 X^2 的实质模型不相容，X^2 系数被严重压低；
      按 f(Y|X)f(X) 分解、用 Metropolis 对缺失 X 抽样的相容填补恢复了大样本结果。

== 3. 粗化数据：只观测到 Y2 的符号（14.5 节情形 I） ==
精确观测 Y2：320；只有符号：480

实质模型 Y1 ~ Y2（真值斜率 0.8）
方法                       斜率         SE
完整数据                  0.792     0.0181
完整病例                  0.782     0.0294
把 0/1 指示当连续       1.227     0.0495
条件均值单填补         0.776     0.0253
截断正态 MI               0.780     0.0282
  MI 的合并 df：60.7
说明：0/1 指示的系数 1.227 是「Y2>0 与 Y2<=0 两组均值之差」，不是 Y2 的斜率，
      两者不是同一个估计量，不能直接与 0.8 比较。条件均值单填补的斜率 0.776
      看似接近，但标准误 0.025 小于 MI 的 0.028：它把 Y2 当成已知，忽略了区间内
      的不确定性，因而过度自信。截断正态 MI 用 480 条只有符号的记录恢复斜率，
      标准误与完整病例接近（本例中符号信息对斜率的额外贡献有限），但估计量
      用了全部 800 条记录，且不必把 0/1 当连续变量。
```

### 结果解读

**第 1 节：多水平结构。**

- 点估计方面，四种方法都接近真值（截距 1、$x$ 0.6、$w$ 0.5）；本例的差别不在点估计，而在**推断单位**。
- 多水平 MI 的 $w$ 合并 SE 为 0.037、df 49.6；单水平 MI 的 SE 为 0.028、df 179.7。单水平 MI 把学校层面的 $w$ 当成 2000 个个体观测，凭空制造校内变异（校内 SD 1.092），于是对 $w$ 的推断过度自信。
- 多水平 MI 保持 $w$ 在校内恒定（校内 SD 0），SE 更大，正确反映「只有 100 所学校」这一信息量。
- 结论：**当变量定义在哪个水平，填补模型就必须在哪个水平上表达它。** 这不是「多水平模型更花哨」，而是标准误是否可信的问题。

**第 2 节：非线性实质模型。**

- 完整数据 $X^2$ 系数 0.786；完整病例 0.763（略有损失）。
- 线性填补 $X\sim Y$ 把 $X^2$ 系数压到 0.541，SE 膨胀到 0.056：它强迫 $X\mid Y$ 服从一条直线，与含 $X^2$ 的实质模型不相容，二次项信息在填补时被系统性抹掉。
- 相容 MCMC 用 $f(Y\mid X)f(X)$，对缺失 $X$ 作 Metropolis 更新，$X^2$ 系数 0.802，SE 0.024，恢复了大样本结果。
- 结论：**填补模型与实质模型必须在条件关系上一致**；仅仅「把所有变量都放进去」不够。

**第 3 节：粗化数据。**

- 完整数据斜率 0.792；完整病例 0.782（只用 320 条精确观测）。
- 把 0/1 指示当连续变量得到 1.227：这是「$Y_2>0$ 与 $Y_2\le0$ 两组均值之差」，不是 $Y_2$ 的斜率，二者不是同一个估计量。
- 条件均值单填补斜率 0.776，看似接近，但 SE 0.025 小于 MI 的 0.028：它把填补值当成已知，忽略了区间内的不确定性，因而过度自信。
- 截断正态 MI 斜率 0.780，SE 0.0282，df 60.7；它用了全部 800 条记录，且不必把 0/1 当连续变量。本例中符号信息对斜率的额外精度贡献有限（SE 与完整病例 0.0294 接近），但估计量正确使用了粗化信息；在粗化变量是关键混杂因素时，这一点比 SE 的小幅下降更重要。
- 结论：**粗化数据不是「缺失」也不是「已知」；正确的做法是把观测到的粗化信息放进似然，而不是用一个确定值替代它。**

**软件说明。** mice 3.19.0 的 `2l.norm` 在本例的测试中给出异常的 $x$ 系数（约 0.16），故改用 `2l.pan`；这不是原书方法的问题，而是具体实现的选择。`2l.pan` 用 penalized 样条/随机截距参数化，`2lonly.norm` 处理学校层面变量。原书的 REALCOM 未安装、未运行。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 14.1　写出两水平模型</div>
<p>写出 (14.1)，并说明 $X_{ij}^{(1)}$、$X_j^{(2)}$、$Z_{ij}$、$u_j$、$e_{ij}$ 各是什么。若 $q=1$ 且 $Z_{ij}=1$，模型退化为哪种常见形式？</p>
<details><summary>展开答案</summary>
<div><p>(14.1)：$Y_{ij}=X_{ij}^{(1)}\alpha_1+X_j^{(2)}\alpha_2+Z_{ij}u_j+e_{ij}$，$u_j\sim\mathrm{N}(0,\Omega_u)$，$e_{ij}\sim\mathrm{N}(0,\sigma_e^2)$。$X^{(1)}$ 是第一水平协变量（含常数），$X^{(2)}$ 是第二水平协变量（校内恒定），$Z$ 是带随机系数的协变量，$u_j$ 是学校随机效应，$e_{ij}$ 是个体残差。$q=1,Z=1$ 时为随机截距模型 $Y_{ij}=X_{ij}^{(1)}\alpha_1+X_j^{(2)}\alpha_2+u_j+e_{ij}$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.2　为什么多水平下偏爱联合建模</div>
<p>单水平下 FCS 与联合建模在什么条件下严格等价？为什么多水平、非平衡、多个水平都有缺失时，FCS 会失去吸引力？</p>
<details><summary>展开答案</summary>
<div><p>Hughes et al. (2014b)：对无结构多元正态模型与饱和对数线性模型，在先验选取适当时，FCS 与联合建模严格等价。多水平下，每个条件模型都需含随机效应，而不同变量的随机效应结构可能不同；条件模型之间的随机效应如何对应并不自动一致；非平衡设计与多个水平的缺失使每个条件模型都要单独处理层级结构，建模与计算负担迅速上升。联合模型一次指定 $(Y^{(1)},Y^{(2)})$ 的联合分布与 $\Omega_2$，条件分布由它导出，天然一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.3　预热与相邻填补</div>
<p>MCMC 填补中「至少 1000 次」与「至少 100 次」各指什么？为什么相邻填补之间要更新？若不更新会怎样？</p>
<details><summary>展开答案</summary>
<div><p>1000 次是预热（burn-in），使链收敛到后验；100 次是相邻两套填补之间的更新次数，用来降低缺失值抽样之间的自相关，使它们近似独立。Rubin 规则假定各套填补的缺失值在给定观测数据下独立抽取；若相邻填补之间不更新（或更新太少），各套填补高度相关，填补间方差 $B$ 被低估，总方差与标准误偏小，置信区间覆盖率不足。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.4　相容性与辅助变量</div>
<p>举例说明什么是相容的填补模型。为什么加入辅助变量会造成「轻微不相容」却通常无关紧要？哪种不相容必须避免？</p>
<details><summary>展开答案</summary>
<div><p>例：实质模型 $Y\sim X+Z$，$X$ 部分观测；相容的填补模型是 $X\sim Y+Z$。加入辅助变量 $W$ 后，填补模型不再严格相容，但 $W$ 只增加信息、不改变实质模型的条件关系，故通常无关紧要；严格相容主要是 Rubin 方差规则有效的条件，轻微不相容在实践中影响很小。必须避免的是：填补模型蕴含的条件关系与实质模型不同（例如实质模型含 $X^2$，填补却用线性的 $X\sim Y$），因为这会把实质模型要估计的关系系统性抹掉。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.5　二元潜正态</div>
<p>写出 (14.4)，并推导 $P(X_{ij}=1)=\Phi(\beta_{02}+u_{2j})$。为什么潜正态方差要固定为 1？</p>
<details><summary>展开答案</summary>
<div><p>(14.4)：$Y_{ij}=\beta_{01}+u_{1j}+e_{1ij}$，$Z_{ij}=\beta_{02}+u_{2j}+e_{2ij}$，$P(X=1)=P(Z>0)$，$(u_1,u_2)\sim\mathrm{N}(0,\Omega_u)$，$(e_1,e_2)\sim\mathrm{N}(0,\Omega_e)$，$\Omega_e$ 中潜正态方差为 1。推导：$P(Z>0)=P(e_{2ij}>-(\beta_{02}+u_{2j}))=1-\Phi(-(\beta_{02}+u_{2j}))=\Phi(\beta_{02}+u_{2j})$。方差固定为 1 是为了可识别：若方差自由，把 $\beta_{02}$ 与方差同时缩放会得到相同的概率，参数不可识别。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.6　有序切点</div>
<p>设 $M=4$，$\gamma_1=-1,\gamma_2=0,\gamma_3=1.2$，$u_{2j}=0$。求 $P(X=1),\dots,P(X=4)$。原书在这一段的最后一个式子里用了 $\gamma_M$，应如何修正？</p>
<details><summary>展开答案</summary>
<div><p>$P(X=1)=\Phi(-1)=0.159$；$P(X=2)=\Phi(0)-\Phi(-1)=0.341$；$P(X=3)=\Phi(1.2)-\Phi(0)=0.885-0.5=0.385$；$P(X=4)=1-\Phi(1.2)=0.115$。四者之和为 1。原书定义 $\gamma_1,\dots,\gamma_{M-1}$，最后却写 $\Pr(Z>\gamma_M)$；按标准比例 probit，应为 $\gamma_{M-1}$（本例 $\gamma_3=1.2$）。这是原书笔误。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.7　无序三分类</div>
<p>写出三分类情形的三个概率表达式，并解释为什么需要两个潜正态变量。若把三个类别变量合并成一个 $KLM$ 水平变量，近似对应什么模型？</p>
<details><summary>展开答案</summary>
<div><p>$\Pr(X=1)=\Pr(Z_1>Z_2>0)$，$\Pr(X=2)=\Pr(Z_2>Z_1>0)$，$\Pr(X=3)=\Pr(Z_1<0,Z_2<0)$。$M$ 个类别需要 $M-1$ 个潜正态变量（类似 $M-1$ 个虚拟变量），三个概率互斥且穷尽。分别纳入潜正态近似对应部分关联对数线性模型；合并为 $KLM$ 水平变量近似对应饱和对数线性模型（Carpenter and Kenward 2013, p.121）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.8　交互作用的填补</div>
<p>为什么「先填补、再相乘算交互项」和 JAV 都可能出问题？14.4 的乘积分解如何解决？Metropolis 步骤的接受概率是什么？</p>
<details><summary>展开答案</summary>
<div><p>先填补再相乘：填补时没考虑交互项，交互项的信息未进入填补模型，完整数据分析可能有偏。JAV：把交互项当独立变量，可能产生与构成变量不一致的值；Seaman et al. (2012) 表明 MAR 下线性回归中 JAV 可能表现不佳，logistic 回归中通常不令人满意。14.4 把联合填补模型定义为 $f(Y\mid X)f(X)$：实质模型（含交互/多项式）显式进入填补模型，缺失 $X$ 从 $f(X\mid Y)\propto f(Y\mid X)f(X)$ 抽取。Metropolis 接受概率 $\min\{1,\mathcal{L}(X^\star)/\mathcal{L}(X)\}$，其中 $\mathcal{L}(X)=f(Y\mid X,\theta_{Y|X})f(X\mid\theta_X)$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.9　粗化数据</div>
<p>什么是粗化数据？在「只知道 $Y_2$ 的正负号」的情形，如何用 MCMC 填补底层 $Y_2$？比较完整病例、条件均值单填补与 MI 的利弊。</p>
<details><summary>展开答案</summary>
<div><p>粗化数据介于完全缺失与完全已知之间：观测到区间、阈值、二分类等，而非精确值（Heitjan and Rubin 1991）。填补时从 $f(Y_2\mid Y_1,\theta)$ 抽提议值，只接受与观测符号一致的取值（截断正态）；参数随之更新。完整病例只用精确观测，无偏但浪费信息、SE 大；条件均值单填补保留点估计但忽略区间内变异，SE 偏小、过度自信；MI 用全部记录、传播填补不确定性，SE 更可信。注意把 0/1 指示当连续变量是换了估计量，不能与斜率直接比较。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.10　记录连锁</div>
<p>说明记录连锁 MI 中先验 $p_{ij}$、似然与后验 $\pi_{ij}$ 的角色。为什么匹配变量不能在先验与似然中用两次？若条件独立不成立，应怎么处理？</p>
<details><summary>展开答案</summary>
<div><p>先验 $p_{ij}$ 由概率匹配权重归一化得到，表示「在看过 LDF 额外变量之前」的匹配概率；似然 $f(Y_i^{\mathrm{LDF}}\mid Y_i^{\mathrm{FOI}})$ 由确定连锁的记录估计，表示若 $i$ 与 $j$ 匹配，LDF 变量取观测值的可能性；后验 $\pi_{ij}\propto p_{ij}\times$ 似然，据此抽样确定连锁。MV 已在先验中用于计算权重，若似然中又纳入 MV，就把同一信息用了两次，导致后验过度集中。若给定 FOI 变量时 MV 与 LDF 其他变量不条件独立，应弃去先验，把 MV 直接纳入 $Y_i^{\mathrm{LDF}}$（Goldstein, Harron, and Wade 2012）。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 多水平多重填补 | multilevel multiple imputation | 在层级结构下生成并合并填补 |
| 联合建模 | joint modelling | 指定完整数据的联合分布 |
| 完全条件设定 | fully conditional specification (FCS) | 逐变量条件模型；多水平下较难 |
| 相容性 | congeniality | 填补模型与实质模型一致 |
| 不相容性 | uncongeniality | 条件关系或变量集合不一致 |
| 潜正态模型 | latent normal model | 分类变量背后的连续潜变量 |
| probit 链接 | probit link | $\Phi^{-1}(p)$，潜正态阈值模型 |
| 比例 probit | proportional probit | 有序数据的切点模型 |
| 切点 | cut point | 有序类别之间的阈值 $\gamma_m$ |
| 随机效应 | random effect | $u_j$，学校/簇层面的随机偏差 |
| 协方差矩阵 | covariance matrix | $\Omega_u,\Omega_e$ |
| 预热 | burn-in | 收敛前的 MCMC 更新 |
| Metropolis–Hastings | Metropolis–Hastings | 提议—接受式 MCMC 更新 |
| 拒绝抽样 | rejection sampling | 只接受满足约束的抽样 |
| 粗化数据 | coarsened data | 介于缺失与已知之间（区间、阈值） |
| 截断 | truncation | 只知道取值在某范围内 |
| 验证数据 | validation data | 同时含金标准与粗化测量的子样本 |
| 记录连锁 | record linkage | 把两个文件的记录匹配起来 |
| 主文件 | file of interest (FOI) | 需要补充变量的文件 |
| 连锁文件 | linking data file (LDF) | 提供额外变量的文件 |
| 匹配变量 | matching variables (MV) | 用于计算匹配概率的变量 |
| 先验权重 | prior weight | 归一化匹配权重 |
| 后验权重 | posterior weight | 结合 LDF 变量后的匹配概率 |
| 金标准 | gold standard | 精确测量的参考值 |
| 实质模型 | substantive model | 分析师最终关心的模型 |

---

## 易错点

1. **把学校层面的变量当个体层面变量填补。** 会凭空制造校内变异，SE 偏小、df 偏大；变量在哪个水平，填补模型就要在哪个水平表达它。
2. **以为多水平 MI 只是「加个随机效应」。** 关键是联合分布、相容性与正确的水平；随机效应只是模型的一部分。
3. **把预热次数与相邻填补更新次数混为一谈。** 1000 次预热、100 次间隔更新是两个不同阶段。
4. **相邻填补之间不更新。** 各套填补高度相关，填补间方差被低估，区间过窄。
5. **把辅助变量一律当协变量。** 若想边际化后仍回到实质模型，通常应把辅助变量作为附加反应变量。
6. **以为「变量都放进去了」就相容。** 条件关系不一致（如实质模型含 $X^2$、填补模型线性）仍会导致偏倚。
7. **用线性 $X\sim Y$ 填补含二次项的模型。** 二次项系数会被严重压低（本讲模拟 0.54 vs 真值 0.8）。
8. **忘记潜正态方差约束为 1。** 方差自由时模型不可识别。
9. **把有序 probit 的最后一个切点写成 $\gamma_M$。** 只有 $M-1$ 个切点，最后一个是 $\gamma_{M-1}$。
10. **把粗化指示变量当连续变量。** 0/1 的系数是组均值差，不是底层变量的斜率，估计量不同。
11. **用条件均值单填补后忽略不确定性。** 点估计可能接近，但 SE 偏小、过度自信。
12. **记录连锁中把 MV 用两次。** 先验与似然都用 MV 会使后验过度集中；条件独立不成立时应弃去先验。

---

## 原书问题记录

1. **译本页眉的页码是 PDF 物理页。** 译本章首写「原书第 320–341 页」，这是 PDF 物理页；按全书偏移（印刷页 = PDF 页 − 25），对应印刷页 295–316。本讲引用一律用印刷页。
2. **原书引言的节号交叉引用整体错位一位。** PDF 印刷页 296 说「交互作用的方法在 14.3 节」「粗化数据在 14.4 节」「记录连锁在 14.5 节」；但实际标题为 14.3 混合反应类型、14.4 交互作用、14.5 粗化数据、14.6 记录连锁、14.7 应用。PDF 印刷页 305 的「partially known variables in Section 14.4 and record linkage in Section 14.5, before considering examples in Section 14.6」同样错位。这是原书正文的交叉引用错误（可能因章节调整后未更新），不是译本误译。本讲按实际标题引用。
3. **有序 probit 最后一个切点写成 $\gamma_M$。** PDF 印刷页 301 定义 $\gamma_1,\dots,\gamma_{M-1}$，却在 $\Pr(X=M)$ 中写 $\gamma_M$；按标准形式应为 $\gamma_{M-1}$。本讲已按 $\gamma_{M-1}$ 表述并在此记录。
4. **参考文献「Gosh-Dastida」拼写有误。** 译本参考文献写「Gosh-Dastida, B. and Schafer, J.L. (2003)」，正文写「Ghosh-Dastidar and Schafer (2003)」。正确姓氏是 Ghosh-Dastidar（B. Ghosh-Dastidar）。这是参考文献列表的笔误。
5. **参考文献「BMC Methodology」刊名不完整。** Seaman, Bartlett, and White (2012) 的期刊写作「BMC Methodology 12, Article 46」；通常应为 *BMC Medical Research Methodology*。原书可能用了缩写，读者检索时需注意。
6. **表 14.1 与表 14.2 在译本中是图片，未转录数值。** 本讲只转述正文中的定性结论（SE 最多小 25%、交互项变号显著、性别效应变显著等），没有逐格核对表格数字；读者若需精确数值应查原书表格。
7. **图 14.1 的图注有「class size age 15」的笔误。** PDF 印刷页 311 的图注写「the effect of class size age 15 set to 1.0」，应为「at 15」；译本译为「班级规模为 15 处」，已按正确含义处理。这是原书图注的排版错误。
8. **记录连锁的公式在译本中严重乱码。** 译本 14.6 的权重、先验、后验公式多处只剩片段；本讲按 PDF 印刷页 307–309 的文字描述重述逻辑，**没有逐符号转录公式**，也没有复现 Goldstein–Harron–Wade 的数值算例。
9. **本讲未使用 REALCOM。** 原书方法由 REALCOM 实现；本机未安装，R 复算用 mice 的 `2l.pan`/`2lonly.norm` 与自写 MCMC 作教学替代。mice 3.19.0 的 `2l.norm` 在本例中给出异常结果（$x$ 系数约 0.16），故改用 `2l.pan`；这是实现选择，不是原书方法的结论。
10. **所有示例数据均为教学构造。** 原书不附受试者级数据；三组模拟的样本量、参数与缺失机制都是本讲设定，不能与原书表 14.1/14.2 逐项对照。

---

## 复习清单

- [ ] 我能写出 (14.1) 并解释每个符号。
- [ ] 我能说明为什么多水平、非平衡、多个水平有缺失时 FCS 会失去吸引力。
- [ ] 我能写出 (14.2)，并解释 $Y^{(1)}_{ij}$ 与 $Y^{(2)}_j$ 的构成。
- [ ] 我能说出 MCMC 填补的四个步骤，以及 1000/100 两个数字的含义。
- [ ] 我能解释相容性，并区分「辅助变量造成的轻微不相容」与「条件关系不一致」。
- [ ] 我能说明何时把完全观测变量放到右端条件化，以及辅助变量为何常作为附加反应变量。
- [ ] 我能写出 (14.4) 并推导 $P(X=1)=\Phi(\beta_{02}+u_{2j})$。
- [ ] 我能解释潜正态方差为何固定为 1。
- [ ] 我能写出有序 probit 的 $M-1$ 个切点与各类概率，并指出 $\gamma_M$ 的笔误。
- [ ] 我能写出无序三分类的三个概率表达式，并解释两个潜正态变量的作用。
- [ ] 我能比较「分别纳入」与「合并为 KLM 变量」两种做法对应的对数线性模型。
- [ ] 我能解释 14.4 的乘积分解 $f(Y,X)=f(Y\mid X)f(X)$ 与 Metropolis 接受概率。
- [ ] 我能说明 14.4 的实质模型嵌入填补模型后，为什么两阶段 MI 有时不必要、但仍常更可取。
- [ ] 我能区分粗化数据的三种情形，并说明情形 I 的「只接受一致提议值」。
- [ ] 我能比较完整病例、条件均值单填补与截断正态 MI 的利弊。
- [ ] 我能说明记录连锁中先验、似然、后验的角色，以及 MV 不能双重使用的原因。
- [ ] 我能解释本讲第 1 节「校内 SD 1.09 vs 0」和第 2 节「$X^2$ 0.54 vs 0.80」各说明了什么。
- [ ] 我能指出本章至少三个原书/译本问题（页眉页码、节号错位、$\gamma_M$、Gosh-Dastida 等）。

> **下一讲**：[第 15 章　敏感性分析：导论与概述](15-sensitivity-analysis-overview.html) —— 前四讲假定缺失机制可忽略；下一讲进入第 5 部分，讨论当 MAR 不成立时，如何用敏感性分析考察推断对未观测假定的依赖。
