# 第 8 章　缺失数据方法：半参数视角

> 原书第 8 章，印刷页 149–184（PDF 物理页 174–209）。作者：Anastasios A. Tsiatis、Marie Davidian（北卡罗来纳州立大学）。
> 本章是第 3 部分的技术核心：用**影响函数**与**Hilbert 空间几何**证明，MAR 下的 IPWCC/AIPWCC 估计量不是 ad hoc 技巧，而是半参数模型下正则渐近线性（RAL）估计量的系统构造。
> 记号：完整数据 $\boldsymbol V_i$，全数据 $(\boldsymbol R_i,\boldsymbol V_i)$，观测数据 $\{\boldsymbol R_i,G_{\boldsymbol R_i}(\boldsymbol V_i)\}$；$\beta$ 为感兴趣参数，$\eta$ 为滋扰参数，$\boldsymbol\theta=(\beta',\eta')'$。

## 学习目标

读完这一讲，你应该能够：

1. 说明似然/填补方法与 IPWCC/AIPWCC 方法在建模对象上的区别，以及为什么后者曾被批评为 ad hoc。
2. 写出正则渐近线性（RAL）估计量的定义 (8.2) 与影响函数 $\varphi(\boldsymbol V)$ 的含义。
3. 说明影响函数与渐近协方差的关系：$\operatorname{Avar}(\hat\beta)=E\{\varphi(\boldsymbol V)\varphi'(\boldsymbol V)\}$。
4. 写出无偏估计函数 (8.4)，并由 M 估计量的展开推出影响函数 $\varphi=-E\{\partial m/\partial\beta'\}^{-1}m$。
5. 写出三明治方差 (8.7) 的 bread/meat 结构，说明它为什么对异方差稳健。
6. 说明 Hilbert 空间 $\mathcal H$、内积、投影、正交补的定义，以及「有效估计 = 离原点最近的影响函数」的几何含义。
7. 写出参数模型下有效得分 $S^{\mathrm{eff}}=S_\beta-\Pi(S_\beta\mid\Lambda)$ 与有效影响函数。
8. 说明半参数模型如何用「参数化子模型」把参数模型的几何推广出去。
9. 写出缺失数据记号 $\boldsymbol R$、$G_{\boldsymbol R}(\boldsymbol V)$，以及 MCAR/MAR/NMAR 的正式定义。
10. 写出 IPWCC 估计方程与 AIPWCC 估计方程 (8.8)，说明增广项的结构。
11. 说明 IPWCC 为什么是 M 估计量，以及它的无偏性来自哪个条件期望。
12. 写出观测数据似然 (8.9)–(8.11)，并说明 MAR 下它为什么分解为两个独立因子。
13. 写出观测数据滋扰切空间 $\Lambda_\eta$ 的刻画 (8.20) 与正交补的刻画 (8.21)。
14. 说明映射 $\mathcal K(h)=E[h\mid \boldsymbol V]$、增广空间 $\Lambda_2=\mathcal K^{-1}(0)$，以及表示定理 (8.27)–(8.32)。
15. 写出两层缺失与单调缺失下 $\Lambda_2$ 的典型元素 (8.33)、(8.35)。
16. 说明固定全数据估计函数后，最优增广项是 IPWCC 项到 $\Lambda_2$ 的投影 (8.38)，以及两层缺失下的闭式解 (8.39)。
17. 说明自适应方法：为条件期望建模、与 $\beta$ 联合求解、用三明治方差。
18. 写出两层缺失与单调缺失下缺失概率的 logistic/离散风险模型 (8.46)–(8.48)，并复述四步算法。
19. 说明「用估计的 $\hat\gamma$ 反而更有效」这一结论的含义与边界。
20. 复述本章对实践的建议：全数据估计函数的选择、增广项的自适应建模、MAR 不可检验与敏感性分析。

## 先修检查

- **第 7 章**：IPW、双稳健、伪似然的概念地图。本章把第 7 章的例子升级为一般理论。
- **估计方程**：知道无偏估计函数、M 估计量、sandwich 方差。若不熟，先看 8.3 节。
- **线性代数**：内积、正交、投影、正定矩阵。本章的几何部分依赖这些概念。
- **渐近统计**：依概率收敛、渐近正态、影响函数。知道 $\sqrt N(\hat\beta-\beta_0)$ 的渐近分布由影响函数决定。
- **R**：本讲 R 复算只用 base R（`glm`、`lm`、`uniroot`），无额外包。

本章公式密集，但主线只有一条：**先在没有缺失数据时把 $\beta$ 的 RAL 估计量写成「影响函数 + 估计函数」；再把全数据影响函数投影到观测数据的可识别空间，得到 IPWCC 项与增广项。** 读的时候不要陷进每个引理的证明，先抓住三个对象：$\Lambda_\eta$（滋扰切空间）、$\Lambda_2$（增广空间）、$\Pi(\cdot\mid\Lambda_2)$（投影）。

---

## 8.1 引言：三种进路与半参数问题

MAR 下用观测数据对完整数据参数作推断，主要有三条进路：似然方法、填补方法、逆概率加权方法。似然与填补一般以完整数据的参数模型为前提；它们的优点是推导估计量时不必显式对缺失过程建模。

过去几十年，学界对弱于参数模型的统计模型兴趣日增，尤其是**半参数模型**：密度类中的密度由有限维参数成分与无穷维成分共同刻画。半参数模型的密度类更大，推断可能更稳健。无缺失数据时，半参数理论已很完善（Bickel et al., 1993; Tsiatis, 2006）；但数据缺失且对完整数据采用半参数假定时，似然与填补在理论上变得有挑战、实践中往往难以实施。

IPWCC 估计量最早由 Horvitz and Thompson (1952) 在抽样背景下引入，后来被改造用于缺失数据。与似然/填补不同，这类方法**需要对缺失机制建模**。IPWCC 及其推广 AIPWCC 常被视为「权宜替代」，理由是其假定（本可通过模型清晰陈述）无法检验。

**转折点**：Robins, Rotnitzky, and Zhao (1994) 证明，这些估计量可以直接从「部分数据缺失时，对完整数据半参数模型中的 $\beta$ 作推断」这一问题，用半参数理论推导出来；所得估计量恰好具有 AIPWCC 的形式。因此 AIPWCC（IPWCC 是其特例）**不是 ad hoc，而是模型基的**——它来自一个比参数模型更大的密度类，从稳健性角度看可能更优。

本章的结构：先定义半参数模型与影响函数（8.2），回顾无缺失数据时的半参数理论（8.3–8.4），再系统推导缺失数据下的观测数据影响函数（8.5–8.7），刻画最优增广（8.8），最后讨论缺失过程的估计（8.9）。

**术语约定**：本书把「若无缺失本可观测到的数据」称为**完整数据**（complete data），把「完整数据连同缺失示性变量」称为**全数据**（full data）。在半参数缺失数据文献中，讨论影响函数时习惯把完整数据称为全数据；本章 8.5 节起沿用这一习惯。

---

## 8.2 半参数模型与影响函数

### 8.2.1 统计模型与半参数模型

数据是随机向量 $\boldsymbol V_1,\ldots,\boldsymbol V_N$ 的实现，独立同分布。统计模型是被认为产生数据的密度类

$$
\mathcal P=\{f_{\boldsymbol V}(\boldsymbol v,\boldsymbol\theta):\boldsymbol\theta\in\Omega\}.
\tag{8.1}
$$

$\boldsymbol\theta$ 可以是有限维（参数模型），也可以包含无穷维成分（半参数模型）。通常把 $\boldsymbol\theta$ 分拆为 $(\beta',\eta')'$：$\beta$ 是 $q$ 维感兴趣参数，$\eta$ 是滋扰参数（$r$ 维或无穷维）。

**半参数的典型例子**：回归设定下，只假定

$$
E(Y\mid\boldsymbol X)=\mu(\boldsymbol X,\beta),
$$

不对 $f(Y\mid\boldsymbol X)$ 的其余部分作任何假定。此时 $\boldsymbol\theta(\cdot)=\{\beta',\eta(\cdot)\}$，$\eta(\cdot)$ 无穷维；除了均值函数的形式，密度的所有其他方面都未设定。半参数模型对数据生成机制施加的概率约束更少，推断应更稳健。

### 8.2.2 正则渐近线性估计量与影响函数

绝大多数合理估计量都是**正则且渐近线性**的。对 $\beta$ 的估计量 $\hat\beta$，若存在 $q$ 维函数 $\varphi(\boldsymbol V)$ 使

$$
\hat\beta=\beta_0+N^{-1}\sum_{i=1}^N\varphi(\boldsymbol V_i)+o_p(N^{-1/2}),
\tag{8.2}
$$

其中 $E\{\varphi(\boldsymbol V)\}=\boldsymbol 0$、$E\{\varphi'(\boldsymbol V)\varphi(\boldsymbol V)\}<\infty$，则称 $\varphi(\boldsymbol V)$ 为 $\hat\beta$ 的**影响函数**。直观上，$\varphi(\boldsymbol V_i)$ 是第 $i$ 个观测对估计量的一阶影响。

影响函数为 $\varphi$ 的 RAL 估计量相合、渐近正态，渐近协方差矩阵为

$$
\operatorname{Avar}(\hat\beta)=E\{\varphi(\boldsymbol V)\varphi'(\boldsymbol V)\}.
$$

在所有 RAL 估计量中，存在**有效影响函数** $\varphi^{\mathrm{eff}}$，使对任一影响函数 $\varphi$，

$$
E\{\varphi(\boldsymbol V)\varphi'(\boldsymbol V)\}-E\{\varphi^{\mathrm{eff}}(\boldsymbol V)\varphi^{\mathrm{eff}\prime}(\boldsymbol V)\}
$$

非负定。相应的估计量称为**有效估计量**。求有效估计量，等价于在影响函数空间中找「方差最小」的那个。

---

## 8.3 M 估计量的回顾

本章反复使用两个例子。

**示例 1（非参数均值）**：$\boldsymbol V_i=(\boldsymbol X_i',Y_i)'$，对 $\boldsymbol V$ 的分布不作任何假定，$\beta=E(Y)$。估计量是样本均值，解估计方程

$$
\sum_{i=1}^N(Y_i-\beta)=0.
$$

**示例 2（半参数回归）**：只假定 $E(Y\mid\boldsymbol X)=\mu(\boldsymbol X,\beta)$，估计方程

$$
\sum_{i=1}^N\boldsymbol A(\boldsymbol X_i,\beta)\{Y_i-\mu(\boldsymbol X_i,\beta)\}=\boldsymbol 0.
\tag{8.3}
$$

这是 GEE 的一个例子（Liang and Zeger, 1986）；取 $\boldsymbol A=\partial\mu/\partial\beta'$ 时得到最小二乘。

一般地，M 估计量由 $q$ 维**估计函数** $m(\boldsymbol V,\beta)$ 定义，满足

$$
E_{\beta,\eta}\{m(\boldsymbol V,\beta)\}=\boldsymbol 0
\quad\text{对一切 }\beta,\eta.
\tag{8.4}
$$

这样的 $m$ 称为**无偏估计函数**。基于 i.i.d. 数据，$\hat\beta$ 是 (8.4) 的样本版本

$$
\sum_{i=1}^N m(\boldsymbol V_i,\beta)=\boldsymbol 0
$$

的解。

### 8.3.1 影响函数与三明治方差

把估计方程在 $\beta_0$ 处展开：

$$
\boldsymbol 0=\sum_i m(\boldsymbol V_i,\hat\beta)
=\sum_i m(\boldsymbol V_i,\beta_0)
+\left\{\sum_i\frac{\partial}{\partial\beta'}m(\boldsymbol V_i,\beta^*)\right\}(\hat\beta-\beta_0).
$$

在正则条件下，$\partial m/\partial\beta'$ 的样本平均收敛到 $E\{\partial m(\boldsymbol V,\beta_0)/\partial\beta'\}$，于是

$$
\hat\beta-\beta_0
=-\left[E\left\{\frac{\partial}{\partial\beta'}m(\boldsymbol V,\beta_0)\right\}\right]^{-1}
N^{-1}\sum_i m(\boldsymbol V_i,\beta_0)+o_p(N^{-1/2}).
\tag{8.5}
$$

因此影响函数为

$$
\varphi(\boldsymbol V)
=-\left[E\left\{\frac{\partial}{\partial\beta'}m(\boldsymbol V,\beta_0)\right\}\right]^{-1}
m(\boldsymbol V,\beta_0).
\tag{8.6}
$$

若记

$$
\boldsymbol A=E\left\{-\frac{\partial}{\partial\beta'}m(\boldsymbol V,\beta_0)\right\},
\qquad
\boldsymbol B=E\{m(\boldsymbol V,\beta_0)m'(\boldsymbol V,\beta_0)\},
$$

则

$$
\operatorname{Avar}(\hat\beta)=\boldsymbol A^{-1}\boldsymbol B\boldsymbol A^{-\prime}.
\tag{8.7}
$$

样本版本就是**三明治方差**：

$$
\hat{\boldsymbol A}^{-1}\hat{\boldsymbol B}\hat{\boldsymbol A}^{-\prime},
\quad
\hat{\boldsymbol A}=-N^{-1}\sum_i\frac{\partial m(\boldsymbol V_i,\hat\beta)}{\partial\beta'},
\quad
\hat{\boldsymbol B}=N^{-1}\sum_i m(\boldsymbol V_i,\hat\beta)m'(\boldsymbol V_i,\hat\beta).
$$

「面包」是 $\hat{\boldsymbol A}^{-1}$，「肉」是 $\hat{\boldsymbol B}$。它不要求模型正确设定同方差或独立结构，因此对异方差、工作相关误设稳健。

### 8.3.2 滋扰参数需要估计时

示例 2 中若再加假定 $\operatorname{var}(Y\mid\boldsymbol X)=v(\boldsymbol X,\delta)$，$\delta$ 就是滋扰参数。此时要把 $\beta$ 与 $\delta$ 的估计方程「堆叠」：

$$
\sum_i m(\boldsymbol V_i,\beta,\delta)=\boldsymbol 0,
\qquad
\sum_i g(\boldsymbol V_i,\delta)=\boldsymbol 0,
$$

把联合估计函数看作对 $(\beta',\delta')'$ 的 M 估计函数，仿照上面推导联合影响函数；$\hat\beta$ 的影响函数就是其前 $q$ 个分量。**这一点在本章后面反复出现**：缺失概率 $\gamma$ 与增广模型参数 $\psi$ 都是这样堆叠进去的。

---

## 8.4 影响函数与半参数理论

### 8.4.1 影响函数的唯一性与 Hilbert 空间

可以证明：一个渐近线性估计量的影响函数几乎必然唯一。若 $\varphi$ 与 $\tilde\varphi$ 都满足 (8.2)，则

$$
N^{-1/2}\sum_i\{\varphi(\boldsymbol V_i)-\tilde\varphi(\boldsymbol V_i)\}=o_p(1),
$$

左边依分布收敛到均值零、协方差 $E[(\varphi-\tilde\varphi)(\varphi-\tilde\varphi)']$ 的正态向量；它又是 $o_p(1)$，故协方差为零，$\varphi=\tilde\varphi$ 几乎必然。

因此，**处理影响函数等价于处理估计量**。半参数理论的几何视角，就是把 $\beta$ 的一切影响函数放在一个 Hilbert 空间里。

定义 $\mathcal H$ 为一切 $q$ 维、零均值、$E\{h'(\boldsymbol V)h(\boldsymbol V)\}<\infty$ 的随机函数构成的空间，内积

$$
\langle h_1,h_2\rangle=E\{h_1'(\boldsymbol V)h_2(\boldsymbol V)\},
$$

范数 $\|h\|=[E\{h'(\boldsymbol V)h(\boldsymbol V)\}]^{1/2}$。对闭线性子空间 $M\subset\mathcal H$，$M^\perp$ 是与 $M$ 中一切元素正交的元素集合；任意 $h\in\mathcal H$ 可唯一分解为 $h=\Pi(h\mid M)+\{h-\Pi(h\mid M)\}$，其中 $\Pi(h\mid M)$ 是 $h$ 在 $M$ 上的投影，残差与 $M$ 正交（投影定理）。

$q=1$ 时，$h$ 到原点的距离就是它的方差；$q>1$ 时推广为协方差矩阵的非负定序。因此，**找有效估计量 = 在 $\mathcal H$ 中找离原点最近的影响函数**。

### 8.4.2 参数模型的几何

设 $\boldsymbol\theta=(\beta',\eta')'$。令 $\Lambda$ 为由滋扰得分 $S_\eta(\boldsymbol V)$ 的一切线性组合 $B S_\eta(\boldsymbol V)$ 张成的子空间，称为**滋扰切空间**。关键结果：

1. $\beta$ 的 RAL 估计量的一切影响函数都落在 $\Lambda^\perp$ 中；
2. 影响函数还必须满足 $E\{\varphi(\boldsymbol V)S_\beta'(\boldsymbol V)\}=I_q$。

**结果 1（影响函数的表示）**：$\beta$ 的一切影响函数可写成 $\varphi=\tilde\varphi+\psi$，其中 $\tilde\varphi$ 是任一影响函数，$\psi\in\Gamma^\perp$（$\Gamma$ 为整个得分向量张成的切空间）。

**结果 2（有效影响函数）**：$\varphi^{\mathrm{eff}}=\varphi-\Pi(\varphi\mid\Gamma^\perp)$，其中 $\varphi$ 是任一影响函数。

参数模型下，有效得分是 $S_\beta$ 向滋扰切空间投影后的残差：

$$
S^{\mathrm{eff}}(\boldsymbol V)=S_\beta(\boldsymbol V)-\Pi(S_\beta\mid\Lambda)(\boldsymbol V),
$$

有效影响函数为

$$
\varphi^{\mathrm{eff}}(\boldsymbol V)=[E\{S^{\mathrm{eff}}(\boldsymbol V)S^{\mathrm{eff}\prime}(\boldsymbol V)\}]^{-1}S^{\mathrm{eff}}(\boldsymbol V).
$$

把 $S_\beta$ 对 $S_\eta$ 作线性回归，投影系数为 $\mathcal I_{\beta\eta}\mathcal I_{\eta\eta}^{-1}$，于是

$$
S^{\mathrm{eff}}=S_\beta-\mathcal I_{\beta\eta}\mathcal I_{\eta\eta}^{-1}S_\eta,
$$

这正是熟悉的「把滋扰参数的得分偏出去」的公式。

### 8.4.3 半参数模型的几何

半参数模型用**参数化子模型**推广上述结果。参数化子模型是包含于半参数模型、包含真值、由有限维参数 $\xi$ 刻画的参数模型 $\mathcal P_\xi\subset\mathcal P$。关键含义：**一个估计量只要在每个参数化子模型下都是估计量，它在半参数模型下就是 RAL 估计量**。

于是，半参数模型的影响函数必是某个参数化子模型的影响函数；半参数模型的切空间 $\Gamma$ 定义为一切参数化子模型切空间的均方闭包。结果 1、2 对半参数模型同样成立。

**示例 2 的验证**：在半参数回归 $E(Y\mid\boldsymbol X)=\mu(\boldsymbol X,\beta)$ 中，$\Lambda^\perp$ 中的元素可写成

$$
\boldsymbol A(\boldsymbol X)\{Y-\mu(\boldsymbol X,\beta_0)\},
$$

其中 $\boldsymbol A(\boldsymbol X)$ 是任意 $q$ 维函数；把它们用作估计函数就得到 GEE。有效得分对应的最优选择是

$$
\boldsymbol A(\boldsymbol X)=\boldsymbol D'(\boldsymbol X)\boldsymbol V^{-1}(\boldsymbol X),
$$

其中 $\boldsymbol D=\partial\mu/\partial\beta'$、$\boldsymbol V(\boldsymbol X)=\operatorname{var}(Y\mid\boldsymbol X)$；这正是 Liang and Zeger (1986) 的最优 GEE。

### 交互演示：图 8.1

```html
<div class="viz" data-viz id="viz-08-if">
  <div class="viz-head">
    <p class="viz-title">图 8.1　影响函数：一个观测对均值的杠杆</p>
    <p class="viz-sub">教学构造：20 个观测的固定样本，纵轴是每个观测的影响函数 y_i−ȳ。拖动选择观测 i，看它的影响、留一法均值改变量与近似公式 −IF/(n−1) 是否吻合。不是原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v08-if-i">观测编号 i <output id="v08-if-i-out">7</output></label>
        <input type="range" id="v08-if-i" min="1" max="20" step="1" value="7">
      </div>
    </div>
    <div id="v08-if-fig"></div>
    <div class="viz-readout prose" id="v08-if-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>选中的观测</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>其他观测</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v08-if-fig");
    var sl = document.getElementById("v08-if-i");
    var rd = document.getElementById("v08-if-readout");
    if (!host || !window.MDM) return;
    var MDM = window.MDM;

    // 固定的一小组数据（手写，便于核对）
    var ys = [2.1, 1.4, 2.8, 1.9, 0.7, 2.3, 3.6, 1.2, 2.0, 1.6,
              2.4, 0.9, 1.8, 2.6, 1.1, 2.2, 1.5, 2.9, 0.8, 2.5];
    var n = ys.length;
    var ybar = ys.reduce(function (a, b) { return a + b; }, 0) / n;
    var ifs = ys.map(function (y) { return y - ybar; });

    function draw() {
      var ii = +sl.value;
      var i0 = ii - 1;
      var loo = (ys.reduce(function (a, b) { return a + b; }, 0) - ys[i0]) / (n - 1);
      var C = new MDM.Chart(host, {
        height: 300,
        margin: { top: 20, right: 24, bottom: 46, left: 58 },
        xDomain: [0.5, n + 0.5], yDomain: [-2, 2],
        xLabel: "观测编号", yLabel: "IF = yᵢ − ȳ",
        xTicks: 5, yTicks: 5
      });
      C.setScales([0.5, n + 0.5], [-2, 2]).axes();
      C.hline(0, { color: "var(--line-strong)", dash: "4 4" });
      C.vline(ii, { color: "var(--ink-3)", dash: "3 4" });
      for (var k = 0; k < n; k++) {
        var col = k === i0 ? "var(--series-2)" : "var(--series-1)";
        C.line([[k + 1, 0], [k + 1, ifs[k]]], { color: col, width: 1.2, opacity: 0.7 });
        C.dots([[k + 1, ifs[k]]], { color: col, r: k === i0 ? 5.5 : 3.5 });
      }

      document.getElementById("v08-if-i-out").textContent = ii;
      var diff = loo - ybar;
      var approx = -ifs[i0] / (n - 1);
      rd.innerHTML =
        "<p>选中 $i=" + ii + "$：$y_i=" + ys[i0].toFixed(2) + "$，$\\bar y=" + ybar.toFixed(3) +
        "$，影响函数 $IF_i=" + ifs[i0].toFixed(3) + "$。</p>" +
        "<p>留一法均值 $\\bar y_{(-i)}=" + loo.toFixed(4) + "$，改变量 $" +
        diff.toFixed(4) + "$；近似公式 $-IF_i/(n-1)=" + approx.toFixed(4) +
        "$。两者相差 " + Math.abs(diff - approx).toExponential(1) + "——这就是影响函数的一阶近似。</p>" +
        "<p>影响函数的标准差 " + sd(ifs).toFixed(3) + "，除以 $\\sqrt n$ 得 " +
        (sd(ifs) / Math.sqrt(n)).toFixed(3) + "，正是均值的标准误。" +
        "<strong>影响函数把「每个观测的杠杆」与「估计量的方差」连在一起。</strong></p>";
    }

    function sd(a) {
      var m = a.reduce(function (x, y) { return x + y; }, 0) / a.length;
      var v = a.reduce(function (s, x) { return s + (x - m) * (x - m); }, 0) / (a.length - 1);
      return Math.sqrt(v);
    }

    sl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：每根竖线是一个观测的影响函数 $y_i-\bar y$。选中第 7 个观测（$y=3.6$），它的影响最大；留一法均值改变量约 $-IF/(n-1)$，与近似公式吻合到机器精度。**影响函数不是抽象符号，它就是「删掉这个观测，估计量会动多少」的一阶近似。**

---

## 8.5 缺失数据与完整病例的逆概率加权

### 8.5.1 记号与缺失机制

把 $\boldsymbol V$ 分成 $K$ 块：$\boldsymbol V=(\boldsymbol V^{(1)\prime},\ldots,\boldsymbol V^{(K)\prime})'$，每块要么完全观测，要么整个缺失。定义 $K$ 维缺失示性向量 $\boldsymbol R=(R_1,\ldots,R_K)$，$R_j=1$ 表示 $\boldsymbol V^{(j)}$ 被观测。定义多对一函数 $G_{\boldsymbol R}(\boldsymbol V)$，它「挑出」$\boldsymbol V$ 中与 $\boldsymbol R$ 的 1 对应的元素。例如 $K=3$、$\boldsymbol R=(1,0,1)$ 时，$G_{\boldsymbol R}(\boldsymbol V)=(\boldsymbol V^{(1)\prime},\boldsymbol V^{(3)\prime})'$。若全部观测，$\boldsymbol R=\boldsymbol 1$，$G_{\boldsymbol 1}(\boldsymbol V)=\boldsymbol V$。

缺失机制：

$$
\begin{aligned}
\text{MCAR:}\quad &P(\boldsymbol R=\boldsymbol r\mid\boldsymbol V)=\varpi(\boldsymbol r),\\
\text{MAR:}\quad &P(\boldsymbol R=\boldsymbol r\mid\boldsymbol V)=\varpi\{\boldsymbol r,G_{\boldsymbol r}(\boldsymbol V)\},\\
\text{NMAR:}\quad &\text{缺失依赖未观测部分。}
\end{aligned}
$$

本章只关注可识别的 MCAR/MAR。**注意 MAR 的定义用的是 $G_{\boldsymbol r}(\boldsymbol V)$（观测到的部分），不是全部 $\boldsymbol V$。**

### 8.5.2 IPWCC：从完整数据估计方程出发

设有完整数据 $\boldsymbol V_1,\ldots,\boldsymbol V_N$，$\beta$ 的 M 估计量由无偏估计函数 $m(\boldsymbol V,\beta)$ 定义。数据缺失时，只有 $\boldsymbol R_i=\boldsymbol 1$ 的个体能观测到完整数据。对总体中随机选取的个体，观测到完整数据的概率是 $P(\boldsymbol R=\boldsymbol 1\mid\boldsymbol V)=\varpi(\boldsymbol 1,\boldsymbol V)$。因此，一个完整病例代表总体中 $1/\varpi(\boldsymbol 1,\boldsymbol V)$ 个个体，其中有些可能有缺失。

这提示 IPWCC 估计方程

$$
\sum_{i=1}^N\frac{I(\boldsymbol R_i=\boldsymbol 1)}{\varpi(\boldsymbol 1,\boldsymbol V_i)}m(\boldsymbol V_i,\beta)=\boldsymbol 0.
\tag{8.8a}
$$

它的估计函数 $I(\boldsymbol R=\boldsymbol 1)m(\boldsymbol V,\beta)/\varpi(\boldsymbol 1,\boldsymbol V)$ 无偏，因为

$$
E\left\{\frac{I(\boldsymbol R=\boldsymbol 1)m(\boldsymbol V,\beta)}{\varpi(\boldsymbol 1,\boldsymbol V)}\right\}
=E\left[\frac{P(\boldsymbol R=\boldsymbol 1\mid\boldsymbol V)}{\varpi(\boldsymbol 1,\boldsymbol V)}E\{m(\boldsymbol V,\beta)\mid\boldsymbol V\}\right]
=E\{m(\boldsymbol V,\beta)\}=\boldsymbol 0.
$$

要使 $\varpi(\boldsymbol 1,\boldsymbol V)>0$ 对 $\boldsymbol V$ 的所有实现成立（**正性假定**）；要识别 $\varpi$，还需 MAR 等额外假定。

### 8.5.3 示例 1：Y 缺失、X 总观测

$\boldsymbol V=(\boldsymbol X',Y)'$，$\beta=E(Y)$，$\boldsymbol X$ 总观测，$Y$ 可能缺失。这是两层缺失：$\boldsymbol R=(1,1)$ 或 $(1,0)$。定义二元 $R=I(\boldsymbol R=\boldsymbol 1)$。MAR 下

$$
P(R=1\mid\boldsymbol X,Y)=P(R=1\mid\boldsymbol X)=\varpi(\boldsymbol X).
$$

IPWCC 估计方程

$$
\sum_{i=1}^N\frac{R_i(Y_i-\beta)}{\varpi(\boldsymbol X_i)}=0
$$

给出

$$
\hat\beta_{\mathrm{IPWCC}}
=\frac{\sum_i R_iY_i/\varpi(\boldsymbol X_i)}{\sum_i R_i/\varpi(\boldsymbol X_i)}.
$$

**这是比值估计量（Hajek 形式），不是简单的加权平均。** 半参数理论进一步证明，$\beta$ 的**一切** RAL 估计量都可写成

$$
\sum_{i=1}^N\left[\frac{R_i(Y_i-\beta)}{\varpi(\boldsymbol X_i)}
+\frac{\{R_i-\varpi(\boldsymbol X_i)\}}{\varpi(\boldsymbol X_i)}\phi(\boldsymbol X_i)\right]=0
\tag{8.8}
$$

的解，其中 $\phi(\cdot)$ 是 $\boldsymbol X$ 的任意函数。第二项

$$
\frac{\{R-\varpi(\boldsymbol X)\}}{\varpi(\boldsymbol X)}\phi(\boldsymbol X)
$$

称为**增广项**；所得估计量称为 **AIPWCC**。通过恰当选取 $\phi$，增广项能提高效率。理论最优选择是

$$
\phi(\boldsymbol X)=-E(Y\mid\boldsymbol X).
$$

实践中 $E(Y\mid\boldsymbol X)$ 未知，通常设定参数模型 $\phi(\boldsymbol X,\psi)$，用完整病例 $\{i:R_i=1\}$ 估计 $\hat\psi$，再解

$$
\sum_i\left[\frac{R_i(Y_i-\beta)}{\varpi(\boldsymbol X_i)}
+\frac{\{R_i-\varpi(\boldsymbol X_i)\}}{\varpi(\boldsymbol X_i)}\phi(\boldsymbol X_i,\hat\psi)\right]=0.
\tag{8.8b}
$$

只要缺失模型 $\varpi(\boldsymbol X)$ 正确，无论 $\phi(\boldsymbol X,\psi)$ 是否正确，所得估计量都相合、渐近正态；若 $\phi$ 也正确，则有效。缺失概率通常也用 logistic 模型 $\varpi(\boldsymbol X,\gamma)$ 拟合并估计 $\hat\gamma$；所得估计量具有**双稳健性**：$\varpi(\boldsymbol X,\gamma)$ 或 $\phi(\boldsymbol X,\psi)$ 之一正确即可。

### 8.5.4 示例 2：两阶段设计

$\boldsymbol X=(\boldsymbol X^{(1)\prime},\boldsymbol X^{(2)\prime})'$，$\boldsymbol X^{(1)}$ 便宜、$\boldsymbol X^{(2)}$ 昂贵。设计上对所有个体收集 $(Y,\boldsymbol X^{(1)})$，按已知概率 $\varpi(Y,\boldsymbol X^{(1)})$ 随机决定是否收集 $\boldsymbol X^{(2)}$。此时 $\boldsymbol V^{(1)}=(Y,\boldsymbol X^{(1)})$ 总观测，$\boldsymbol V^{(2)}=\boldsymbol X^{(2)}$ 可能缺失。

**注意原书这里的记号笔误**：当 $\boldsymbol R=(1,0)$ 时，$G_{(1,0)}(\boldsymbol V)$ 应为 $(Y,\boldsymbol X^{(1)\prime})'$，不是 $\boldsymbol X^{(2)}$（后者恰恰是缺失的）。本讲按正确含义使用。

IPWCC 估计方程

$$
\sum_i\frac{R_i}{\varpi(Y_i,\boldsymbol X_i^{(1)})}
\boldsymbol A(\boldsymbol X_i)\{Y_i-\mu(\boldsymbol X_i,\beta)\}=\boldsymbol 0,
$$

其中 $\boldsymbol A(\boldsymbol X)$ 任意。更一般地，所有 RAL 估计量由

$$
\sum_i\left[\frac{R_i}{\varpi(Y_i,\boldsymbol X_i^{(1)})}
\boldsymbol A(\boldsymbol X_i)\{Y_i-\mu(\boldsymbol X_i,\beta)\}
+\frac{\{R_i-\varpi(Y_i,\boldsymbol X_i^{(1)})\}}{\varpi(Y_i,\boldsymbol X_i^{(1)})}
\boldsymbol L(Y_i,\boldsymbol X_i^{(1)})\right]=\boldsymbol 0
$$

给出，$\boldsymbol L$ 任意；取 $\boldsymbol L\equiv0$ 即 IPWCC。这里缺失是**按设计**的，MAR 自动成立，$\varpi$ 已知，无须建模。

### 交互演示：图 8.2

```html
<div class="viz" data-viz id="viz-08-proj">
  <div class="viz-head">
    <p class="viz-title">图 8.2　Hilbert 空间投影：S_β 如何分解为有效得分与滋扰投影</p>
    <p class="viz-sub">教学构造的几何图（不是原书图）。蓝箭头是 S_β，水平方向（可拖动角度）是滋扰切空间 Λ。橙色是投影 Π(S_β|Λ)，绿色是残差 S_eff。拖动角度，看残差长度如何变化、残差与 Λ 如何保持正交。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v08-proj-ang">Λ 的方向角 <output id="v08-proj-ang-out">35°</output></label>
        <input type="range" id="v08-proj-ang" min="0" max="80" step="1" value="35">
      </div>
    </div>
    <div id="v08-proj-fig"></div>
    <div class="viz-readout prose" id="v08-proj-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>S_β</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>投影 Π(S_β|Λ)</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>残差 S_eff</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v08-proj-fig");
    var sl = document.getElementById("v08-proj-ang");
    var rd = document.getElementById("v08-proj-readout");
    if (!host || !window.MDM) return;
    var MDM = window.MDM;

    function draw() {
      var deg = +sl.value, th = deg * Math.PI / 180;
      var S = [0.25, 0.95];                    // S_β
      var u = [Math.cos(th), Math.sin(th)];    // Λ 的方向
      var dot = S[0] * u[0] + S[1] * u[1];
      var P = [dot * u[0], dot * u[1]];
      var R = [S[0] - P[0], S[1] - P[1]];

      var C = new MDM.Chart(host, {
        height: 340,
        margin: { top: 20, right: 24, bottom: 24, left: 24 },
        xDomain: [-0.3, 1.3], yDomain: [-0.2, 1.2],
        xTickValues: [], yTickValues: [],
        xFormat: function () { return ""; }, yFormat: function () { return ""; }
      });
      C.setScales([-0.3, 1.3], [-0.2, 1.2]).axes();

      // Λ 直线
      C.line([[0, 0], [1.25 * u[0], 1.25 * u[1]]], {
        color: "var(--line-strong)", width: 1.4, dash: "5 4"
      });
      // S_β
      C.line([[0, 0], S], { color: "var(--series-1)", width: 3 });
      // 投影
      C.line([[0, 0], P], { color: "var(--series-2)", width: 3 });
      // 残差
      C.line([P, S], { color: "var(--series-3)", width: 3, dash: "6 3" });
      // 直角标记
      var eps = 0.05;
      var nrm = [-u[1], u[0]];
      C.line([ [P[0] + eps * u[0], P[1] + eps * u[1]],
               [P[0] + eps * u[0] + eps * nrm[0], P[1] + eps * u[1] + eps * nrm[1]] ],
             { color: "var(--ink-3)", width: 1 });
      C.line([ [P[0] + eps * nrm[0], P[1] + eps * nrm[1]],
               [S[0] + eps * nrm[0], S[1] + eps * nrm[1]] ],
             { color: "var(--ink-3)", width: 1, dash: "2 3" });

      C.text(C.x(S[0]) + 8, C.y(S[1]) - 6, "S_β", {
        anchor: "start", size: 12, color: "var(--series-1)", weight: 700
      });
      C.text(C.x(P[0]) + 6, C.y(P[1]) + 16, "Π", {
        anchor: "start", size: 12, color: "var(--series-2)", weight: 700
      });
      C.text(C.x((P[0] + S[0]) / 2) + 8, C.y((P[1] + S[1]) / 2) - 4, "S_eff", {
        anchor: "start", size: 12, color: "var(--series-3)", weight: 700
      });

      document.getElementById("v08-proj-ang-out").textContent = deg + "°";
      var nS = Math.hypot(S[0], S[1]);
      var nP = Math.hypot(P[0], P[1]);
      var nR = Math.hypot(R[0], R[1]);
      var orth = Math.abs(R[0] * u[0] + R[1] * u[1]);
      rd.innerHTML =
        "<p>方向角 " + deg + "°，$\\|S_\\beta\\|=" + nS.toFixed(3) +
        "$，$\\|\\Pi(S_\\beta\\mid\\Lambda)\\|=" + nP.toFixed(3) +
        "$，$\\|S_{\\mathrm{eff}}\\|=" + nR.toFixed(3) + "$。</p>" +
        "<p>残差与 $\\Lambda$ 的内积 $|\\langle S_{\\mathrm{eff}},u\\rangle|=" +
        orth.toExponential(1) + "$，数值上为 0——投影的定义就是让残差正交。" +
        "角度越大，$S_\\beta$ 与滋扰空间越接近，投影越长、残差越短；角度 0° 时投影最长，" +
        "有效得分只剩垂直于 $\\Lambda$ 的分量。</p>" +
        "<p><strong>有效估计的几何：</strong>在所有影响函数中，$S_{\\mathrm{eff}}$ 是离原点最近的那个方向；" +
        "$\\Pi$ 是「必须为滋扰参数付出的方差」，残差是「真正用于估计 $\\beta$ 的信息」。</p>";
    }

    sl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：蓝箭头 $S_\beta$ 是感兴趣参数的得分，虚线方向是滋扰切空间 $\Lambda$。橙箭头是 $S_\beta$ 在 $\Lambda$ 上的投影，绿虚线是残差 $S_{\mathrm{eff}}$。拖动角度，残差始终与 $\Lambda$ 正交（读数栏内积约 $10^{-17}$）。**有效得分就是「扣掉滋扰方向后剩下的那一段」**；有效影响函数再把它按方差归一化。

---

## 8.6 缺失数据的密度与似然

为推导观测数据的半参数理论，先把观测数据的似然用 $\beta$ 与 $\eta$ 表出。全数据是 $(\boldsymbol R,\boldsymbol V)$，其密度为

$$
f_{\boldsymbol R,\boldsymbol V}(\boldsymbol r,\boldsymbol v;\beta,\eta)
=\varpi(\boldsymbol r,G_{\boldsymbol r}(\boldsymbol v))\,f_{\boldsymbol V}(\boldsymbol v;\beta,\eta).
\tag{8.9}
$$

观测数据是 $(\boldsymbol R,G_{\boldsymbol R}(\boldsymbol V))$；它的密度通过对 $\boldsymbol V$ 在 $G_{\boldsymbol R}(\boldsymbol V)=g_r$ 的条件下积分得到：

$$
f_{\mathrm{obs}}(\boldsymbol r,g_r;\beta,\eta)
=\int_{\boldsymbol v:G_{\boldsymbol r}(\boldsymbol v)=g_r}
f_{\boldsymbol V}(\boldsymbol v;\beta,\eta)\,
\varpi(\boldsymbol r,G_{\boldsymbol r}(\boldsymbol v))\,d\nu(\boldsymbol v).
\tag{8.10}
$$

这个式子对任何缺失机制都成立，包括 NMAR。MAR 下 $\varpi(\boldsymbol r,G_{\boldsymbol r}(\boldsymbol v))=\varpi(\boldsymbol r,g_r)$ 不依赖积分变量，可以提出：

$$
f_{\mathrm{obs}}(\boldsymbol r,g_r;\beta,\eta)
=\varpi(\boldsymbol r,g_r)\int_{\boldsymbol v:G_{\boldsymbol r}(\boldsymbol v)=g_r}
f_{\boldsymbol V}(\boldsymbol v;\beta,\eta)\,d\nu(\boldsymbol v).
\tag{8.11}
$$

**MAR 下观测似然分解为两个独立因子**：缺失机制因子 $\varpi$ 与数据因子。这是第 2 部分「基于似然的推断在 MAR 下可忽略缺失机制」的正式表达。

---

## 8.7 半参数缺失数据模型的几何

### 8.7.1 两个 Hilbert 空间

- **全数据 Hilbert 空间** $\mathcal H^F$：由一切 $q$ 维、零均值、$E\{h'(\boldsymbol V)h(\boldsymbol V)\}<\infty$ 的函数 $h(\boldsymbol V)$ 构成。
- **观测数据 Hilbert 空间** $\mathcal H$：由一切 $q$ 维、零均值、$E[h'\{R,G_R(V)\}h\{R,G_R(V)\}]<\infty$ 的函数构成。

在 $\mathcal H^F$ 中，全数据滋扰切空间记为 $\Lambda^F$；在 $\mathcal H$ 中，观测数据滋扰切空间记为 $\Lambda_\eta$。

### 8.7.2 观测数据滋扰切空间

考虑全数据参数子模型 $f_{\boldsymbol V}(\boldsymbol v,\beta,\xi)$，$\xi$ 为 $r$ 维。设全数据得分为 $S_\xi^F(\boldsymbol V)$。**引理 1** 给出观测数据得分：

$$
S_\xi\{\boldsymbol R,G_{\boldsymbol R}(\boldsymbol V)\}
=E\{S_\xi^F(\boldsymbol V)\mid\boldsymbol R,G_{\boldsymbol R}(\boldsymbol V)\}.
\tag{8.13}
$$

**引理 2**：MAR 下，这个条件期望等于

$$
E\{S_\xi^F(\boldsymbol V)\mid G_{\boldsymbol r}(\boldsymbol V)\}
\tag{8.16}
$$

（在 $R=r$ 下）。也就是说，给定观测部分，缺失示性变量不提供额外信息。

**定理 1**：观测数据滋扰切空间 $\Lambda_\eta$ 由

$$
E\{B S_\xi^F(\boldsymbol V)\mid\boldsymbol R,G_{\boldsymbol R}(\boldsymbol V)\}
\tag{8.20}
$$

（及均方极限）张成，其中 $B$ 为常数矩阵。直观：**观测数据的滋扰方向，就是全数据滋扰方向在观测数据上的条件期望。**

### 8.7.3 正交补与增广空间

**引理 3**：$\Lambda_\eta^\perp$ 由满足

$$
E[h\{\boldsymbol R,G_{\boldsymbol R}(\boldsymbol V)\}\mid\boldsymbol V]\in\Lambda^{F\perp}
\tag{8.21}
$$

的一切 $h\in\mathcal H$ 构成。也就是说，观测数据影响函数 $h$ 的「全数据条件期望」必须与全数据滋扰空间正交。

定义线性映射

$$
\mathcal K(h)=E[h\{\boldsymbol R,G_{\boldsymbol R}(\boldsymbol V)\}\mid\boldsymbol V].
\tag{8.24}
$$

则 $\Lambda_\eta^\perp=\mathcal K^{-1}(\Lambda^{F\perp})$。**增广空间**是

$$
\Lambda_2=\mathcal K^{-1}(\boldsymbol 0),
$$

即「全数据条件期望为零」的观测数据函数空间。

**定理 2（表示定理）**：在正性假定下，$\Lambda_\eta^\perp$ 中的一切元素可写成

$$
\frac{I(\boldsymbol R=\boldsymbol 1)}{\varpi(\boldsymbol 1,\boldsymbol V)}\varphi^{*F}(\boldsymbol V)
+\sum_{\boldsymbol r\ne\boldsymbol 1}L_{2r}\{G_{\boldsymbol r}(\boldsymbol V)\},
\tag{8.27}
$$

其中 $\varphi^{*F}\in\Lambda^{F\perp}$，$L_{2r}$ 是 $G_r(V)$ 的任意 $q$ 维函数。第一项是 **IPWCC 项**，第二项是**增广项**；两者直和：

$$
\Lambda_\eta^\perp=\Lambda_{\mathrm{IPWCC}}\oplus\Lambda_2.
\tag{8.28}
$$

对应的 AIPWCC 估计方程一般形式为

$$
\sum_i\left(\frac{I(\boldsymbol R_i=\boldsymbol 1)m(\boldsymbol V_i,\beta)}{\varpi(\boldsymbol 1,\boldsymbol V_i)}
+\frac{I(\boldsymbol R_i=\boldsymbol 1)}{\varpi(\boldsymbol 1,\boldsymbol V_i)}
\left[\sum_{\boldsymbol r\ne\boldsymbol 1}\varpi\{\boldsymbol r,G_{\boldsymbol r}(\boldsymbol V_i)\}L_{2r}\{G_{\boldsymbol r}(\boldsymbol V_i)\}\right]
-\sum_{\boldsymbol r\ne\boldsymbol 1}I(\boldsymbol R_i=\boldsymbol r)L_{2r}\{G_{\boldsymbol r}(\boldsymbol V_i)\}\right)=\boldsymbol 0.
\tag{8.32}
$$

**这个式子看起来复杂，但结构很简单**：第一项是 IPWCC，后面是「用全数据模型预测缺失部分」的增广项；$\boldsymbol r=\boldsymbol 1$ 的个体只进第一项，$\boldsymbol r\ne\boldsymbol 1$ 的个体通过增广项贡献信息。

### 8.7.4 两层缺失与单调缺失

**两层缺失**：$\boldsymbol V=(\boldsymbol V^{(1)\prime},\boldsymbol V^{(2)\prime})'$，$\boldsymbol V^{(1)}$ 总观测，$\boldsymbol V^{(2)}$ 可能缺失；$\boldsymbol R=(1,1)$ 或 $(1,0)$。令 $R=I(\boldsymbol R=\boldsymbol 1)$，$\varpi(\boldsymbol V^{(1)})=P(R=1\mid\boldsymbol V^{(1)})$。$\Lambda_2$ 的典型元素为

$$
\left\{\frac{R-\varpi(\boldsymbol V^{(1)})}{\varpi(\boldsymbol V^{(1)})}\right\}L_2(\boldsymbol V^{(1)}),
\tag{8.33}
$$

其中 $L_2(\boldsymbol V^{(1)})$ 任意。于是 $\beta$ 的一般 RAL 估计量解

$$
\sum_i\left[\frac{R_i m(\boldsymbol V_i,\beta)}{\varpi(\boldsymbol V_i^{(1)})}
+\left\{\frac{R_i-\varpi(\boldsymbol V_i^{(1)})}{\varpi(\boldsymbol V_i^{(1)})}\right\}L_2(\boldsymbol V_i^{(1)})\right]=\boldsymbol 0.
\tag{8.34}
$$

**单调缺失**：$\boldsymbol V=(\boldsymbol V^{(1)\prime},\ldots,\boldsymbol V^{(K)\prime})'$，若 $\boldsymbol V^{(j)}$ 观测则前 $j-1$ 块也观测。令 $D=\sum_j R_j$ 为观测层数，$G_D(\boldsymbol V)=(\boldsymbol V^{(1)\prime},\ldots,\boldsymbol V^{(D)\prime})'$。离散风险

$$
\lambda_j(\boldsymbol V^{(1)},\ldots,\boldsymbol V^{(j)})
=P(D=j\mid D\ge j,\boldsymbol V^{(1)},\ldots,\boldsymbol V^{(j)}).
$$

$\Lambda_2$ 的典型元素为

$$
\sum_{j=1}^{K-1}\frac{I(D=j)-\lambda_j}{\lambda_j}L_j(\boldsymbol V^{(1)},\ldots,\boldsymbol V^{(j)})
\tag{8.35}
$$

（具体形式见 Tsiatis, 2006, 定理 9.2），其中 $L_j$ 任意。对应的估计方程同样由 IPWCC 项加这些增广项构成。

### 8.7.5 从表示定理回到 IPWCC/AIPWCC

取 $L_{2r}\equiv0$，表示定理只剩 IPWCC 项，得到 IPWCC。取非零 $L_{2r}$，得到 AIPWCC。**因此 IPWCC 与 AIPWCC 不是两套方法，而是同一个 $\Lambda_\eta^\perp$ 中的两个端点**：一个只用完整病例，一个把增广空间的信息也纳入。

---

## 8.8 与全数据估计函数相关联的最优观测数据估计函数

固定全数据估计函数 $m(\boldsymbol V,\beta)$，考虑观测数据估计函数类

$$
\frac{I(\boldsymbol R=\boldsymbol 1)m(\boldsymbol V,\beta)}{\varpi(\boldsymbol 1,\boldsymbol V)}
+L_2\{\boldsymbol R,G_{\boldsymbol R}(\boldsymbol V)\},
\qquad L_2\in\Lambda_2.
\tag{8.36}
$$

对应的影响函数为

$$
\varphi\{\boldsymbol R,G_{\boldsymbol R}(\boldsymbol V)\}
=\left[E\left\{\frac{\partial m(\boldsymbol V,\beta)}{\partial\beta'}\right\}\right]^{-1}
\left[\frac{I(\boldsymbol R=\boldsymbol 1)m(\boldsymbol V,\beta)}{\varpi(\boldsymbol 1,\boldsymbol V)}
+L_2\{\boldsymbol R,G_{\boldsymbol R}(\boldsymbol V)\}\right].
\tag{8.37}
$$

要在这个类里找最优，等价于选 $L_2$ 使协方差最小。由于 $\Lambda_2$ 是闭线性子空间，最优 $L_2$ 是 IPWCC 项到 $\Lambda_2$ 的**投影的相反数**：

$$
L_2^{\mathrm{opt}}\{\boldsymbol R,G_{\boldsymbol R}(\boldsymbol V)\}
=-\Pi\left\{\frac{I(\boldsymbol R=\boldsymbol 1)m(\boldsymbol V,\beta)}{\varpi(\boldsymbol 1,\boldsymbol V)}
\,\middle|\,\Lambda_2\right\}.
\tag{8.38}
$$

一般没有闭式解。但两层缺失与单调缺失有闭式解。

### 8.8.1 两层缺失

$\Lambda_2$ 的典型元素是 $\{(R-\varpi)/\varpi\}L_2(\boldsymbol V^{(1)})$。投影条件经过迭代条件期望，化为

$$
E\left[\frac{1-\varpi(\boldsymbol V^{(1)})}{\varpi(\boldsymbol V^{(1)})}
\{m(\boldsymbol V,\beta)-L_2^0(\boldsymbol V^{(1)})\}'L_2(\boldsymbol V^{(1)})\right]=0
\tag{8.39}
$$

对一切 $L_2$ 成立。由于 $\varpi>0$，这等价于

$$
L_2^0(\boldsymbol V^{(1)})=E\{m(\boldsymbol V,\beta)\mid\boldsymbol V^{(1)}\}.
$$

代回 (8.36)，最优增广项为

$$
L_2^{\mathrm{opt}}\{\boldsymbol R,G_{\boldsymbol R}(\boldsymbol V)\}
=-\left\{\frac{R-\varpi(\boldsymbol V^{(1)})}{\varpi(\boldsymbol V^{(1)})}\right\}
E\{m(\boldsymbol V,\beta)\mid\boldsymbol V^{(1)}\}.
$$

**但 $E\{m(\boldsymbol V,\beta)\mid\boldsymbol V^{(1)}\}$ 未知**，所以这个闭式解本身不能直接用。它提示了**自适应方法**：为这个条件期望设定参数模型 $\phi(\boldsymbol V^{(1)},\beta,\psi)$，用完整病例估计 $\psi$，再与 $\beta$ 联合求解。

### 8.8.2 单调缺失

单调缺失下，最优 $L_j$ 是

$$
E\{m(\boldsymbol V,\beta)\mid\boldsymbol V^{(1)},\ldots,\boldsymbol V^{(j)}\}
$$

（$j=1,\ldots,K-1$），同样未知。自适应方法：为每个 $j$ 设定 $\phi_j(\boldsymbol V^{(1)},\ldots,\boldsymbol V^{(j)},\beta,\psi_j)$，用迭代条件期望与 MAR 估计 $\psi$，再与 $\beta$ 联合求解。

### 8.8.3 一个重要的实践建议

原文明确指出：**导致最优全数据估计量的 $m(\boldsymbol V,\beta)$，未必导致最优观测数据估计量**；而且最优 $m$ 的推导通常极难、所得估计量往往不可实施。因此作者建议：**实践中直接使用与无缺失数据时相同的全数据估计函数**。这一选择没有理论最优性，但从软件实现与稳定性看有优势。

---

## 8.9 估计缺失数据过程

前面把缺失概率 $\varpi$ 视为已知。若缺失由设计决定，确实已知；多数情况下缺失出于偶然，需要建模。

设 $\varpi\{\boldsymbol r,G_{\boldsymbol r}(\boldsymbol V),\gamma\}$ 为参数模型，$\hat\gamma$ 为观测数据 MLE。把 $\hat\gamma$ 代入 AIPWCC 估计方程即可。**一个有趣的结果**：用估计的 $\hat\gamma$ 所得 AIPWCC 估计量，效率**高于**把 $\varpi$ 视为已知时的同一估计量；原因是估计 $\gamma$ 的影响函数被投影到缺失模型得分张成的空间，残差方差更小（Tsiatis, 2006, 定理 9.1）。

### 8.9.1 两层缺失

模型

$$
\varpi(\boldsymbol V^{(1)},\gamma)=\frac{\exp\{\gamma'\boldsymbol\zeta(\boldsymbol V^{(1)})\}}{1+\exp\{\gamma'\boldsymbol\zeta(\boldsymbol V^{(1)})\}},
\tag{8.46}
$$

其中 $\boldsymbol\zeta(\boldsymbol V^{(1)})$ 可含线性项、多项式、交互、样条。MLE 解得分方程

$$
\sum_i\boldsymbol\zeta(\boldsymbol V_i^{(1)})\{R_i-\varpi(\boldsymbol V_i^{(1)},\gamma)\}=\boldsymbol 0.
\tag{8.47}
$$

**四步算法**：

1. 选全数据估计函数 $m(\boldsymbol V,\beta)$；
2. 为 $E\{m(\boldsymbol V,\beta)\mid\boldsymbol V^{(1)}\}$ 设定模型 $\phi(\boldsymbol V^{(1)},\beta,\psi)$；
3. 为 $P(R=1\mid\boldsymbol V)$ 设定模型 $\varpi(\boldsymbol V^{(1)},\gamma)$，如 (8.46)；
4. 联立求解 (8.40)、(8.47) 与 AIPWCC 方程，得到 $(\hat\beta,\hat\psi,\hat\gamma)$，用三明治方差。

只要 $\phi$ 与 $\varpi$ 之一正确，$\hat\beta$ 相合、渐近正态；两个都正确时有效。这就是双稳健性。

### 8.9.2 单调缺失

用离散风险模型

$$
\lambda_j(\boldsymbol V^{(1)},\ldots,\boldsymbol V^{(j)},\gamma_j)
=\frac{\exp\{\gamma_j'\boldsymbol\zeta_j(\boldsymbol V^{(1)},\ldots,\boldsymbol V^{(j)})\}}
{1+\exp\{\gamma_j'\boldsymbol\zeta_j(\boldsymbol V^{(1)},\ldots,\boldsymbol V^{(j)})\}},
\tag{8.48}
$$

似然为

$$
\prod_i\prod_{j=1}^{D_i}\lambda_j(\cdots)^{\{I(D_i=j)\}}
\{1-\lambda_j(\cdots)\}^{\{I(D_i>j)\}},
$$

MLE 解得分方程。算法与两层缺失相同，只是把 $\varpi$ 换成 $\lambda_j$、把 $\boldsymbol V^{(1)}$ 换成 $(\boldsymbol V^{(1)},\ldots,\boldsymbol V^{(j)})$，并堆叠 $j=1,\ldots,K-1$ 的方程。

**非单调缺失**：没有自然的缺失概率模型构建方式；Robins and Gill (1997) 的随机化单调缺失模型并非自然产生且难以拟合。此时投影 $\Pi(\cdot\mid\Lambda_2)$ 也没有闭式解，需要迭代方法（Tsiatis, 2006, 10.5 节）。

### 交互演示：图 8.3

```html
<div class="viz" data-viz id="viz-08-ipwcc">
  <div class="viz-head">
    <p class="viz-title">图 8.3　两层缺失：IPWCC 只用完整病例，AIPWCC 让所有人贡献</p>
    <p class="viz-sub">教学构造的示意图（不是原书数据）。12 名受试者，V⁽¹⁾ 全部观测，V⁽²⁾ 部分缺失。切换 IPWCC / AIPWCC，看哪些人进入估计、缺失者通过什么渠道贡献信息。权重数值为示意。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v08-ipwcc-method">估计量</label>
        <select id="v08-ipwcc-method">
          <option value="ipw" selected>IPWCC</option>
          <option value="aipw">AIPWCC</option>
        </select>
      </div>
    </div>
    <div id="v08-ipwcc-fig"></div>
    <div class="viz-readout prose" id="v08-ipwcc-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>完整病例</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>缺失 V⁽²⁾，经增广项贡献</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>不贡献</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v08-ipwcc-fig");
    var sel = document.getElementById("v08-ipwcc-method");
    var rd = document.getElementById("v08-ipwcc-readout");
    if (!host || !window.MDM) return;
    var MDM = window.MDM;

    // 12 人：前 8 人完整，后 4 人 V^(2) 缺失；权重为示意
    var people = [
      { id: 1, full: true, w: 1.2 }, { id: 2, full: true, w: 1.4 },
      { id: 3, full: true, w: 1.1 }, { id: 4, full: true, w: 2.0 },
      { id: 5, full: true, w: 1.3 }, { id: 6, full: true, w: 1.6 },
      { id: 7, full: true, w: 1.2 }, { id: 8, full: true, w: 1.8 },
      { id: 9, full: false, w: 0 }, { id: 10, full: false, w: 0 },
      { id: 11, full: false, w: 0 }, { id: 12, full: false, w: 0 }
    ];

    function draw() {
      var method = sel.value;
      var C = new MDM.Chart(host, {
        height: 300,
        margin: { top: 20, right: 20, bottom: 30, left: 20 },
        xDomain: [0, 4], yDomain: [0, 3],
        xTickValues: [], yTickValues: [],
        xFormat: function () { return ""; }, yFormat: function () { return ""; }
      });
      C.setScales([0, 4], [0, 3]).axes();

      people.forEach(function (p, k) {
        var col = k % 4, row = Math.floor(k / 4);
        var x0 = col + 0.08, y0 = 2 - row + 0.12;
        var contributes = p.full || method === "aipw";
        var color = !contributes ? "var(--line-strong)"
          : (p.full ? "var(--series-1)" : "var(--series-3)");
        var alpha = contributes ? 0.78 : 0.25;
        C.rect(x0, y0, 0.84, 0.72, {
          color: color, opacity: alpha, radius: 6
        });
        C.text(C.x(x0 + 0.42), C.y(y0 + 0.44), "受试者 " + p.id, {
          anchor: "middle", size: 10.5, color: "#ffffff", weight: 600
        });
        var sub = p.full ? "V⁽²⁾ 观测 · w=" + p.w.toFixed(1)
          : (method === "aipw" ? "V⁽²⁾ 缺失 · 增广" : "V⁽²⁾ 缺失 · 不贡献");
        C.text(C.x(x0 + 0.42), C.y(y0 + 0.25), sub, {
          anchor: "middle", size: 9, color: "#ffffff"
        });
      });

      var nfull = people.filter(function (p) { return p.full; }).length;
      rd.innerHTML = method === "ipw"
        ? "<p><strong>IPWCC：</strong>只有 " + nfull +
          " 名完整病例进入估计，每人按 $1/\\varpi(\\boldsymbol V^{(1)})$ 加权（图中 w 为示意）。" +
          "另外 4 人完全不用——即使他们的 $\\boldsymbol V^{(1)}$ 已观测，也不贡献。" +
          "这就是 8.5 节说的「只聚焦完整病例会忽略可用数据中的信息」。</p>"
        : "<p><strong>AIPWCC：</strong>12 人全部贡献。完整病例进 IPWCC 项；" +
          "4 名 $\\boldsymbol V^{(2)}$ 缺失者通过增广项 " +
          "$\\{(R-\\varpi)/\\varpi\\}L_2(\\boldsymbol V^{(1)})$ 贡献——" +
          "增广项用 $\\boldsymbol V^{(1)}$ 的信息预测「如果 $\\boldsymbol V^{(2)}$ 被观测，它会怎样」，" +
          "从而把缺失者的信息也纳入。</p>" +
          "<p>增广项不是「填补 $\\boldsymbol V^{(2)}$」；它是对估计方程的修正，" +
          "在完整数据下条件均值为零，因此不破坏相合性。</p>";
    }

    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：12 个方块代表 12 名受试者，蓝色是完整病例，绿色是 $\boldsymbol V^{(2)}$ 缺失者。切到 IPWCC，后 4 人变灰、完全不贡献；切到 AIPWCC，后 4 人变绿、通过增广项贡献。**增广项不是「把缺失值填上再分析」**，而是在估计方程里加一个条件均值为零的修正项，把缺失者的 $\boldsymbol V^{(1)}$ 信息投影进来。

---

## 8.10 小结：AIPWCC 的三个要素

MAR 下的 AIPWCC 估计量包含三个要素：

1. **缺失数据机制的模型**。若缺失由设计决定，概率已知；否则要建模（参数 $\gamma$）。两层/单调缺失有自然的 logistic 或离散风险模型；非单调缺失没有自然模型，这本身应促使分析师反思 MAR 是否可信。原文有一个很实用的观点：**不得不为缺失概率建模，反而可能迫使人们更审慎地思考 MAR 的合理性**。
2. **全数据影响函数或全数据估计函数**。$m(\boldsymbol V,\beta)$ 的选择影响效率；理论最优选择难推导、常不可实施。作者建议：**实践中直接用无缺失数据时同一个全数据估计函数**。
3. **增广项**。增广空间 $\Lambda_2$ 的典型元素由 (8.31) 给出；两层与单调缺失分别由 (8.33)、(8.35) 给出。最优增广项是 IPWCC 项到 $\Lambda_2$ 的投影；未知条件期望可用自适应参数模型估计。只要增广模型与缺失模型之一正确，估计量相合（双稳健）。

**关于 MAR**：本章所有推导都以 MAR 为前提。缺失由设计决定时 MAR 自动成立；缺失出于偶然时，MAR 不可用观测数据检验，只能靠专业判断。若怀疑 NMAR，应做敏感性分析（第 17 章），而不是假装 MAR 成立。

---

## 教学补充

### 补充 A：为什么三明治方差是「必须」而不是「可选」

M 估计量的影响函数 (8.6) 只用到估计函数与它的导数，不要求似然正确设定。三明治 (8.7) 是影响函数协方差的样本版本，因此对异方差、工作相关误设稳健。若你用「模型正确」的 Fisher 信息算方差，等于假定 $\boldsymbol B=\boldsymbol A$；一旦工作独立或方差结构错，这个等式不成立，标准误就会错。**IPWCC 的权重本身制造了异方差**（不同人的 $1/\varpi$ 不同），所以三明治在这里不是可选项。

### 补充 B：IPWCC 的比值形式与 Horvitz–Thompson 形式

IPWCC 估计量 (8.5.3) 的分母是 $\sum R_i/\varpi(\boldsymbol X_i)$，不是 $N$。这个**比值（Hajek）形式**在 $\varpi$ 已知时与未归一化的 Horvitz–Thompson 形式

$$
\hat\beta_{\mathrm{HT}}=\frac{1}{N}\sum_i\frac{R_iY_i}{\varpi(\boldsymbol X_i)}
$$

一阶渐近等价（因为 $N^{-1}\sum R_i/\varpi\to1$），但有限样本性质不同：比值形式对权重之和的波动更稳健，HT 形式在权重极端时方差更大。本书的估计方程 (8.8) 是比值形式；读文献时要注意作者用的是哪一种。

### 补充 C：AIPWCC 的增广项从哪里来

把 (8.34) 在两层缺失下展开：

$$
\sum_i\left[\frac{R_i m(\boldsymbol V_i,\beta)}{\varpi(\boldsymbol V_i^{(1)})}
+\left\{\frac{R_i-\varpi(\boldsymbol V_i^{(1)})}{\varpi(\boldsymbol V_i^{(1)})}\right\}L_2(\boldsymbol V_i^{(1)})\right]=0.
$$

取 $m(\boldsymbol V,\beta)=Y-\beta$、$L_2(\boldsymbol V^{(1)})=-E(Y\mid\boldsymbol V^{(1)})$，整理得

$$
\sum_i\left[\frac{R_i(Y_i-\beta)}{\varpi(\boldsymbol X_i)}
+\frac{\{R_i-\varpi(\boldsymbol X_i)\}}{\varpi(\boldsymbol X_i)}(-E(Y\mid\boldsymbol X_i))\right]=0,
$$

这正是 (8.8) 取 $\phi=-E(Y\mid\boldsymbol X)$。**增广项的符号来自投影的相反数 (8.38)**；这就是为什么最优 $\phi$ 是负的条件期望，而不是正的。

### 补充 D：估计 $\gamma$ 为什么反而更有效

直观解释：缺失概率模型 $\varpi(\boldsymbol X,\gamma)$ 的得分张成一个子空间；估计 $\gamma$ 相当于把 AIPWCC 的影响函数投影到这个子空间上，残差方差只会变小（投影的性质）。因此用 $\hat\gamma$ 的估计量不比用已知 $\varpi$ 的差。这个结论是渐近的；有限样本中如果 $\gamma$ 维数高、模型不稳定，可能反而更差。

---

## 案例

**教学构造，不是原书数据。** 5000 人，$X\sim N(0,1)$，$Y=1+0.8X+\varepsilon$，$\varepsilon\sim N(0,1)$，真实 $\beta=E(Y)=1$。观测概率 $\Pr(R=1\mid X)=\mathrm{logit}^{-1}(a+0.8X)$，校准到约 65%。

| 方法 | 估计 | 偏差 |
|---|---:|---:|
| 完整数据均值（基准） | 1.0100 | +0.0100 |
| 完整病例（CC） | 1.2019 | +0.2019 |
| IPWCC | 1.0133 | +0.0133 |
| AIPWCC（结果模型含 X） | 1.0122 | +0.0122 |
| AIPWCC*（结果模型只含截距，故意误设） | 1.0144 | +0.0144 |
| Oracle（真实 $E[Y\mid X]=1+0.8X$） | 0.9949 | −0.0051 |

Bootstrap SE（200 次，每次重估 $\pi$ 与结果模型）：CC 0.0228；IPWCC 0.0228；AIPWCC 0.0233；AIPWCC* 0.0227。归一化估计量下 $(\mathrm{SE}_{\mathrm{IPWCC}}/\mathrm{SE}_{\mathrm{AIPWCC}})^2=0.96$——**本模拟中增广没有带来效率增益，反而略差**。

这个结果值得认真对待，不要把它当成代码错误：

- 目标是简单均值，结果模型只有一个斜率；增广项能加的信息有限。
- 估计量是比值形式，$\hat\pi$ 的估计误差与增广项相关；有限样本下可能抵消理论增益。
- 理论上的效率增益是渐近的，且要求增广项按最优方式选取；本模拟用的是插件式 $\hat m(X)$，不是 (8.38) 的投影。

**教学结论**：AIPWCC 的卖点是「双稳健」与「理论上不低于 IPWCC 的渐近效率」，不是「每个样本都更小」。报告时应同时给出点估计、方差与缺失模型诊断，不能只看「用了增广就更好」。

---

## R 复算

脚本 `code/chapter-08.R`，R 4.6.0，仅用 base R（`glm`、`lm`、`uniroot`）。所有模拟为教学构造。以下为实际运行输出（`Rscript code/chapter-08.R`，exit 0）：

```text
== 1. 影响函数：单个观测对均值的杠杆 ==
n=20，样本均值 1.6065
留一法与 -IF/(n-1) 的最大绝对误差：1.18e-16
影响函数的标准差 0.9628；sd(IF)/sqrt(n) = 0.2153（即均值的 SE）

== 2. 两层缺失：CC、IPWCC、AIPWCC ==
观测 3258/5000（65.2%）；完整数据均值 1.0100；真实 E[Y] = 1
CC       1.2019（偏差 +0.2019）
IPWCC    1.0133（偏差 +0.0133）
AIPWCC   1.0122（偏差 +0.0122，结果模型含 X）
AIPWCC*  1.0144（偏差 +0.0144，结果模型只含截距，故意误设）
Oracle   0.9949（用真实 E[Y|X]=1+0.8X）
Bootstrap SE：CC 0.0228；IPWCC 0.0228；AIPWCC 0.0233；AIPWCC* 0.0227
归一化估计量下 (SE_IPWCC/SE_AIPWCC)^2 = 0.96（<1 表示增广反而更差）

== 3. 三明治方差：把 IPWCC 当作 M 估计量 ==
IPWCC = 1.0133；三明治 SE 0.0244；完整病例 naive SE 0.0220
说明：三明治 SE 允许个体贡献的异方差；若把 π 的估计误差也算进去，还需叠加其影响函数。
本节的 bootstrap SE 已包含 π 与结果模型的重新估计，是更完整的对照。
```

### 结果解读

**第 1 节**：留一法改变量与 $-IF/(n-1)$ 的误差 $1.18\times10^{-16}$，是浮点精度。影响函数的标准差除以 $\sqrt n$ 等于均值的标准误 0.2153——这不是巧合，而是 (8.2) 的直接推论。

**第 2 节**：CC 偏 +0.202，方向与机制一致（观测概率随 $X$ 上升，$Y$ 随 $X$ 上升，故完整病例的 $Y$ 偏高）。IPWCC 偏 +0.013，AIPWCC 偏 +0.012，AIPWCC* 偏 +0.014——三者都远好于 CC，但彼此差距很小。AIPWCC* 的结果模型只有截距（误设），仍接近真值，因为缺失模型正确；这正是双稳健的「或」逻辑。

**SE 与效率**：四个估计量的 bootstrap SE 几乎相同（0.0227–0.0233）。$(\mathrm{SE}_{\mathrm{IPWCC}}/\mathrm{SE}_{\mathrm{AIPWCC}})^2=0.96<1$，说明本模拟中 AIPWCC 的方差略大。原因见案例讨论：简单均值目标、插件式结果模型、比值形式与 $\hat\pi$ 估计误差。**不要据此否定 AIPWCC 的理论；它说明效率增益不是自动的，需要正确的增广模型与设计。**

**第 3 节**：三明治 SE 0.0244 比完整病例 naive SE 0.0220 大，符合「权重制造异方差、naive SE 偏小」的预期。这里只把 $\hat\pi$ 当已知；bootstrap 已把 $\pi$ 与结果模型的重新估计算进去，故 SE 略不同（0.0228）。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 8.1　RAL 与影响函数</div>
<p>写出 RAL 估计量的定义 (8.2)，并说明为什么影响函数的期望必须为零、协方差必须有限。若 $\varphi$ 的期望不为零，$\hat\beta$ 会怎样？</p>
<details><summary>展开答案</summary>
<div><p>定义：$\hat\beta=\beta_0+N^{-1}\sum_i\varphi(V_i)+o_p(N^{-1/2})$，$E\varphi=0$，$E\varphi'\varphi<\infty$。若 $E\varphi=c\ne0$，则 $\hat\beta$ 依概率收敛到 $\beta_0+c$，不相合；$c$ 必须并入 $\beta_0$ 或重新中心化。协方差有限保证渐近正态与三明治方差可用。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.2　M 估计量的影响函数</div>
<p>从估计方程 $\sum_i m(V_i,\hat\beta)=0$ 出发，推导 (8.6)。若 $m(V,\beta)=Y-\beta$，验证 $\varphi=Y-\beta$。</p>
<details><summary>展开答案</summary>
<div><p>在 $\beta_0$ 处展开：$0=\sum m(V_i,\beta_0)+\sum\partial m/\partial\beta'(\hat\beta-\beta_0)+o_p(\sqrt N)$。解出 $\hat\beta-\beta_0=-[E\partial m/\partial\beta']^{-1}N^{-1}\sum m(V_i,\beta_0)$，故 $\varphi=-[E\partial m/\partial\beta']^{-1}m(V,\beta_0)$。对 $m=Y-\beta$，$\partial m/\partial\beta=-1$，$\varphi=Y-\beta$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.3　三明治方差</div>
<p>写出三明治方差 (8.7) 的 bread 与 meat，并说明为什么当模型正确设定时它退化为 Fisher 信息。若工作独立假定错，哪个部分会「纠正」方差？</p>
<details><summary>展开答案</summary>
<div><p>$\boldsymbol A=E\{-\partial m/\partial\beta'\}$（bread），$\boldsymbol B=E\{mm'\}$（meat），$\operatorname{Avar}=A^{-1}BA^{-1\prime}$。模型正确时 $B=A$（信息等式），退化为 $A^{-1}$。工作独立错时，$B$ 的经验估计（个体 $m$ 的外积）捕捉了实际相关，$A$ 仍由导数估计；三明治用经验 $B$ 纠正方差。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.4　Hilbert 投影</div>
<p>$S_\beta=(0.25,0.95)$，$\Lambda$ 的方向 $u=(\cos35^\circ,\sin35^\circ)$。手算投影 $\Pi(S_\beta\mid\Lambda)$ 与残差 $S_{\mathrm{eff}}$，验证残差与 $u$ 正交。</p>
<details><summary>展开答案</summary>
<div><p>$S_\beta\cdot u=0.25\cos35^\circ+0.95\sin35^\circ=0.2048+0.5449=0.7497$。投影 $=0.7497u=(0.6141,0.4300)$。残差 $=(0.25-0.6141,0.95-0.4300)=(-0.3641,0.5200)$。残差与 $u$ 的内积 $=-0.3641\cos35^\circ+0.5200\sin35^\circ=-0.2983+0.2983=0$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.5　IPWCC 的无偏性</div>
<p>证明 $E\{I(R=1)m(V,\beta)/\varpi(1,V)\}=E\{m(V,\beta)\}$。每一步用了什么假定？</p>
<details><summary>展开答案</summary>
<div><p>$E\{I(R=1)m/\varpi\}=E[E\{I(R=1)\mid V\}m/\varpi]=E\{P(R=1\mid V)m/\varpi\}=E\{\varpi(1,V)m/\varpi(1,V)\}=E m$。第一步用迭代期望，第二步用 $I(R=1)$ 的条件期望，第三步用正性（$\varpi>0$）与缺失机制定义。若 $\varpi$ 依赖未观测的 $V$ 部分（NMAR），$P(R=1\mid V)$ 不可识别。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.6　MAR 下似然分解</div>
<p>从 (8.10) 推导 (8.11)，并说明分解的两个因子分别是什么。若缺失是 NMAR，分解还成立吗？</p>
<details><summary>展开答案</summary>
<div><p>MAR 下 $\varpi(r,G_r(v))=\varpi(r,g_r)$ 不依赖积分变量，可提出积分号，得到 $\varpi(r,g_r)\int_{v:G_r(v)=g_r}f_V(v;\beta,\eta)d\nu(v)$。两个因子是缺失机制因子 $\varpi$ 与数据因子（观测部分的边际密度）。NMAR 下 $\varpi$ 依赖缺失部分，不能提出，分解不成立。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.7　两层缺失的增广</div>
<p>写出两层缺失下 $\Lambda_2$ 的典型元素 (8.33)，并说明为什么 $L_2$ 只能是 $\boldsymbol V^{(1)}$ 的函数，不能是 $\boldsymbol V^{(2)}$ 的函数。</p>
<details><summary>展开答案</summary>
<div><p>(8.33)：$\{(R-\varpi(V^{(1)}))/\varpi(V^{(1)})\}L_2(V^{(1)})$。$L_2$ 必须是观测数据的函数；$\boldsymbol V^{(2)}$ 在 $R=0$ 时缺失，写成它的函数就不可计算，也不属于观测数据 Hilbert 空间。增广项只能用「所有人都观测到的 $\boldsymbol V^{(1)}$」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.8　最优增广项</div>
<p>(8.38) 说最优 $L_2$ 是 IPWCC 项到 $\Lambda_2$ 的投影的相反数。为什么是「相反数」而不是「投影」？</p>
<details><summary>展开答案</summary>
<div><p>估计函数是 IPWCC 项 **加** $L_2$。要让残差（IPWCC 项 + $L_2$）与 $\Lambda_2$ 正交，$L_2$ 必须等于 IPWCC 项投影的相反数：$\langle \text{IPWCC}+L_2, h\rangle=0$ 对一切 $h\in\Lambda_2$，即 $L_2=-\Pi(\text{IPWCC}\mid\Lambda_2)$。符号错了，残差就不再正交，方差不是最小。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.9　双稳健的边界</div>
<p>本章的双稳健性要求「增广模型或缺失模型之一正确」。若两个模型都错，估计量还有救吗？请从 $\Lambda_2$ 投影的角度说明。</p>
<details><summary>展开答案</summary>
<div><p>两个都错时，增广项不再等于最优投影，估计方程的期望不为零，$\hat\beta$ 有偏。从几何看，$L_2$ 不在 $\Lambda_2$ 的正确元素上，残差与 $\Lambda_2$ 不正交，影响函数的方差也不是最小；相合性依赖至少一个模型把偏差方向「投影掉」。因此双稳健不是「无条件稳健」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 8.10　边界与反例</div>
<p>构造一个反例说明：IPWCC 在 MAR 下相合，但若某个 $\varpi(X)$ 非常接近 0，估计量在有限样本中可能极不稳定。提示：考虑一个罕见亚组，其观测概率极低但权重极大。</p>
<details><summary>展开答案</summary>
<div><p>设 1% 的受试者 $\varpi=0.01$，其中少数被观测者的权重 100。若这些人的 $Y$ 与总体不同，加权均值被他们主导；虽然大样本下相合，但方差极大，且对「观测者是否随机」的微小偏离极敏感。Kish 有效样本量骤降。实践上可截断权重，但截断引入偏倚；这是偏倚-方差权衡，需在敏感性分析中报告。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 半参数模型 | semi-parametric model | 有限维参数 + 无穷维滋扰成分 |
| 正则渐近线性 | regular asymptotically linear (RAL) | 影响函数描述其一阶行为 |
| 影响函数 | influence function | $\varphi(V)$，一个观测的杠杆 |
| 有效影响函数 | efficient influence function | 方差最小的影响函数 |
| 无偏估计函数 | unbiased estimating function | $E_{\beta,\eta}\{m(V,\beta)\}=0$ |
| M 估计量 | M-estimator | 解估计方程的估计量 |
| 三明治方差 | sandwich variance | $A^{-1}BA^{-1\prime}$ |
| bread / meat | bread / meat | 导数矩阵 / 估计函数外积 |
| Hilbert 空间 | Hilbert space | 影响函数所在的零均值有限方差空间 |
| 内积 | inner product | $\langle h_1,h_2\rangle=E(h_1'h_2)$ |
| 投影 | projection | $\Pi(h\mid M)$，$M$ 中离 $h$ 最近的点 |
| 正交补 | orthogonal complement | $M^\perp$ |
| 切空间 | tangent space | 得分张成的子空间 |
| 滋扰切空间 | nuisance tangent space | $\Lambda$，滋扰得分张成 |
| 有效得分 | efficient score | $S_\beta-\Pi(S_\beta\mid\Lambda)$ |
| 参数化子模型 | parametric submodel | 半参数模型内的有限维子模型 |
| 全数据 | full data | $(R,V)$，含缺失示性变量 |
| 完整数据 | complete data | 若无缺失本可观测的 $V$ |
| 缺失示性向量 | missingness indicator | $R=(R_1,\ldots,R_K)$ |
| 观测数据 | observed data | $(R,G_R(V))$ |
| 正性假定 | positivity | $\varpi(1,V)>0$ |
| IPWCC | inverse probability weighted complete case | 逆概率加权完整病例 |
| AIPWCC | augmented IPWCC | 增广 IPWCC |
| 增广项 | augmentation term | 条件均值为零的修正项 |
| 增广空间 | augmentation space | $\Lambda_2=\mathcal K^{-1}(0)$ |
| 双稳健 | doubly robust | 两模型之一正确即相合 |
| 自适应估计 | adaptive estimation | 为条件期望建模并联合求解 |
| 离散风险模型 | discrete hazard model | 单调缺失下的 $\lambda_j$ |

---

## 易错点

1. **把影响函数当成「残差」**。影响函数是 $\varphi(V)$，其方差是渐近方差；残差是 $Y-\hat Y$，两者不同。对均值，二者恰好都是 $Y-\beta$；一般模型不是。
2. **忘记影响函数必须零均值**。非零均值意味着估计量有渐近偏倚；三明治公式也不适用。
3. **把「无偏估计函数」与「无偏估计量」混淆**。估计函数期望为零，不意味着 $\hat\beta$ 无偏；它保证相合与渐近无偏。
4. **把 $\Lambda$ 当成「所有得分」**。$\Lambda$ 是**滋扰**得分张成的空间；$S_\beta$ 不在其中，投影后取残差才是有效得分。
5. **把 $\Lambda_2$ 当成「缺失数据空间」**。$\Lambda_2$ 是「全数据条件期望为零」的观测数据函数空间，是增广项的取值空间。
6. **把 IPWCC 当成简单加权平均**。本书的 IPWCC 是比值（Hajek）形式，分母是 $\sum R/\varpi$，不是 $N$。
7. **忘记正性假定**。若某些 $\varpi=0$，IPWCC 无定义，MAR 也不足以识别。
8. **以为 MAR 下似然分解意味着「缺失机制可以忽略」**。分解的前提是 MAR；NMAR 下不成立。分解也不意味着缺失模型不能提供效率信息。
9. **把 AIPWCC 当成「先填补再分析」**。增广项是估计方程的修正，不是生成完整数据集；它不产生可解释的填补值。
10. **以为双稳健是「两个模型都错也无偏」**。两个都错时有偏；双稳健只是把失效区域缩小到交集。
11. **把估计 $\gamma$ 当成「多此一举」**。估计缺失概率通常提高效率；但高维/不稳定模型可能反而更差。
12. **在非单调缺失下硬套两层公式**。两层/单调有闭式增广；非单调没有，需要迭代投影或第 17 章的敏感性方法。
13. **用 Fisher 信息算 IPWCC 的标准误**。权重制造异方差；必须用三明治或 bootstrap。
14. **把本章的「最优」当成「实践中必须追求」**。作者明确建议：实践中用与无缺失数据相同的全数据估计函数；最优 $m$ 往往不可实施。
15. **忽略 MAR 不可检验**。本章所有理论都以 MAR 为前提；若怀疑 NMAR，应做敏感性分析，而不是换一个更复杂的半参数模型。

---

## 原书问题记录

1. **译本标题缺空格**：译本页眉写「A Semi-ParametricPerspective」，英文原书为「A Semi-Parametric Perspective」。
2. **译本元信息页码是 PDF 物理页**：写「原书第 174–209 页」，实际印刷页为 149–184；按本书约定，引用一律用印刷页。
3. **示例 2 的 $G_{(1,0)}(\boldsymbol V)$ 笔误**：原文写 $G_{(1,0)}(\boldsymbol V)=\boldsymbol X^{(2)}$，但 $\boldsymbol R=(1,0)$ 时 $\boldsymbol X^{(2)}$ 正是缺失的；正确应为 $G_{(1,0)}(\boldsymbol V)=(Y,\boldsymbol X^{(1)\prime})'$。本讲按正确含义使用，并在 8.5.4 节注明。
4. **$n$ 与 $N$ 混用**：8.2 节说「$V_1,\ldots,V_N$」，同一段又说「$n$ 个个体样本」；全书对样本量记号不统一。不影响推导，读时按上下文理解。
5. **公式抽取缺失**：译本抽取文本大量显示公式为空白或乱码，本章关键式 (8.8)、(8.13)、(8.20)、(8.27)、(8.32)–(8.35)、(8.38) 均已回查 PDF 印刷页 162–177 后补全。
6. **参考文献 Luenberger 标点**：写「Luenberger. D.G. (1969)」，应为「Luenberger, D.G. (1969)」。
7. **参考文献 Molenberghs et al. 标点**：写「Chapman & Hall/CRC., Chapter 22.」，句号与逗号重复。
8. **8.9 节「估计 $\gamma$ 更有效」的表述**：原文说效率更高，但未强调这是渐近结果、有限样本可能反转；本讲在补充 D 与案例中明确。
9. **8.8 节「最优 $m$ 未必最优观测估计量」是作者观点**：这是重要的实践建议，但不是定理；原文用「one would hope ... unfortunately」的措辞，本讲按作者观点转述。
10. **图 8.1–8.3 均为教学绘制**：原书没有对应图；本讲未复制原书任何图。原书公式与数值表已按印刷页核对。

---

## 复习清单

- [ ] 我能写出 RAL 估计量的定义 (8.2) 与影响函数的两个矩条件。
- [ ] 我能说明影响函数与渐近协方差的关系。
- [ ] 我能从 M 估计量的展开推出 (8.6)。
- [ ] 我能写出三明治方差 (8.7) 并解释 bread/meat。
- [ ] 我能说明 Hilbert 空间、内积、投影、正交补的定义。
- [ ] 我能解释「有效估计 = 离原点最近的影响函数」。
- [ ] 我能写出参数模型下 $S^{\mathrm{eff}}=S_\beta-\Pi(S_\beta\mid\Lambda)$。
- [ ] 我能说明半参数模型如何用参数化子模型推广几何。
- [ ] 我能写出示例 2 的 $\Lambda^\perp$ 元素与最优 GEE。
- [ ] 我能写出缺失数据记号 $R$、$G_R(V)$ 与 MCAR/MAR 定义。
- [ ] 我能证明 IPWCC 估计函数的无偏性。
- [ ] 我能写出 IPWCC 的比值形式，并区分它与 HT 形式。
- [ ] 我能写出 AIPWCC 方程 (8.8) 并解释增广项。
- [ ] 我能说明最优 $\phi=-E(Y\mid X)$ 的符号来源。
- [ ] 我能写出观测数据似然 (8.9)–(8.11) 并说明 MAR 分解。
- [ ] 我能写出 $\Lambda_\eta$ 的刻画 (8.20) 与 $\Lambda_\eta^\perp$ 的刻画 (8.21)。
- [ ] 我能说明 $\mathcal K$、$\Lambda_2$ 与表示定理 (8.27)–(8.32)。
- [ ] 我能写出两层缺失的 (8.33)–(8.34) 与单调缺失的 (8.35)。
- [ ] 我能说明最优 $L_2$ 是投影的相反数 (8.38)。
- [ ] 我能写出两层缺失下的 $L_2^0=E\{m(V,\beta)\mid V^{(1)}\}$ (8.39)。
- [ ] 我能复述四步自适应算法与双稳健性。
- [ ] 我能写出两层/单调缺失的 logistic/离散风险模型。
- [ ] 我能说明「估计 $\gamma$ 更有效」的原因与边界。
- [ ] 我能复述本章对实践的三条建议。
- [ ] 我能解释为什么 MAR 不可检验、应做敏感性分析。

> **下一讲**：[第 9 章　双重稳健方法](09-doubly-robust.html) —— 从 AIPWCC 的表示定理出发，系统比较双稳健估计量的构造、效率与有限样本行为，并讨论两个模型都误设时的诊断。
