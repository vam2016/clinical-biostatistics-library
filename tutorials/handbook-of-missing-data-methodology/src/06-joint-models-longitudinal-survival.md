# 第 6 章　纵向数据与事件发生时间数据的联合建模

> 原书第 6 章，印刷页 117–136（PDF 物理页 142–161）。作者：Dimitris Rizopoulos（伊拉斯谟大学医学中心）。
> 本章记号：$Y_i(t)$ 为个体 $i$ 在时间 $t$ 的纵向观测，$m_i(t)$ 为其真实潜在轨迹，$T_i$ 为结局依赖性退出时间，$C_i$ 为删失时间，$U_i=\min(T_i,C_i)$，$\delta_i=I(T_i\le C_i)$，$b_i$ 为共享随机效应。

## 学习目标

读完这一讲，你应该能够：

1. 解释为什么纵向研究中由受试者自身产生的时依协变量是**内生**的，以及为什么标准 Cox 偏似然在此失效。
2. 写出联合模型的两个子模型 (6.1)–(6.2)，说明随机效应如何同时进入纵向轨迹与风险函数，并写出生存函数 (6.3)。
3. 区分 $Y_i(t)$ 与 $m_i(t)$：为什么风险模型用真实潜在水平而不是带测量误差的观测值。
4. 说明轨迹设定中随机效应与序列相关项的作用，以及为什么「二者只取其一」通常更可取。
5. 写出条件独立假定 (6.5)–(6.6) 与联合似然 (6.7)–(6.8)，说明随机效应积分为什么没有解析解，以及高斯求积/EM/拟 Newton 的分工。
6. 推导联合模型隐含的退出机制 (6.9)，说明它为什么是 NMAR，以及 $\alpha=0$ 与 MCAR、MAR 的关系。
7. 说明联合模型为什么能同时处理间断性缺失与退出，而不需要对缺失反应积分。
8. 写出关联结构的一般形式 (6.10)，以及交互/滞后 (6.11)、时变斜率 (6.12)、累积效应 (6.13)–(6.14)、随机效应 (6.15) 四种参数化。
9. 解释每种参数化下 $\alpha$ 的含义、优点与局限；说明为什么关联结构的选择会显著影响纵向子模型的估计。
10. 复述 AIDS 分析：线性混合模型与联合模型的治疗效应、CD4 与死亡风险的关联，以及四种关联结构下 $\beta_1,\beta_2$ 与治疗效应的变化。
11. 说明联合模型相对于两阶段 BLUP 方法的区别：为什么把 BLUP 当作已知协变量会低估标准误。
12. 说出联合模型的主要推广与计算难点。

## 先修检查

- **第 3–5 章**：似然、可忽略性、共享参数模型、贝叶斯/频率学派估计。联合模型是共享参数模型在连续时间生存数据上的具体化。
- **线性混合模型**：会写 $Y=X\beta+Zb+\varepsilon$，知道 $b\sim N(0,D)$、$\varepsilon\sim N(0,\sigma^2I)$，知道 BLUP 与固定效应估计的区别。
- **生存分析**：知道风险函数、生存函数、累积风险、Cox 模型与偏似然；知道时依协变量的外生性要求。若不熟，回看生存分析教材的 Cox 章节。
- **数值积分**：知道高斯–埃尔米特求积可用于计算 $\int f(z)e^{-z^2}dz$；不要求手算高维节点。
- **R**：本讲 R 复算使用 survival、lme4、MASS；本机**没有 JM / joineRML**，联合模型用 base R 手写极大似然。

本章的核心问题只有一个：**当纵向标志物与退出/死亡互相影响时，如何把两份信息放进同一个似然，而不是把估计出的轨迹当作已知协变量。** 读的时候始终问：这个模型里，谁和谁共享随机效应？关联参数 $\alpha$ 乘的是什么？

---

## 6.1 引言：为什么需要联合模型

随访研究中，患者往往不按预设时间表来访，可能在随机时间退出。传统选择模型与模式混合模型常把退出时间离散化，强行归回随访时点；更好的做法是承认退出发生在连续时间，把它当作事件发生时间结局，对纵向结局与生存结局的**联合分布**建模。

为什么不能直接用 Cox 模型，把纵向标志物作为时依协变量？因为标准 Cox 偏似然要求时依协变量是**外生**的：协变量在 $t$ 的取值不受 $u<t$ 时发生事件的影响（Kalbfleisch and Prentice, 2002, 6.3 节）。纵向研究中，标志物是受试者自身随机过程的输出，与失效机制直接相关，通常不满足外生性。把观测到的 $Y_i(t)$ 直接放进风险模型，会因测量误差与内生性产生偏倚，且偏倚方向不易预测。

联合模型的基本思想：用一个线性混合效应模型描述纵向轨迹，用一个相对风险模型描述事件风险，二者通过**共享随机效应** $b_i$ 关联。随机效应既解释纵向结局与事件结局之间的关联，也解释重复测量之间的相关（给定 $b_i$ 条件独立）。

**作者观点**：本章只讨论「用随机效应解释关联」的联合模型（Wu and Carroll, 1988; Wu and Bailey, 1989; Follmann and Wu, 1995; Wulfsohn and Tsiatis, 1997; Henderson et al., 2000; Rizopoulos, 2012a），不讨论通过其他结构关联两个过程的模型。随机效应途径在计算上最容易实现，也最容易解释。

**案例**：AIDS 研究纳入 467 名晚期 HIV 感染者，随机接受 ddI 或 ddC，在基线及第 2、6、12、18 个月记录 CD4 细胞计数；随访结束时 188 人死亡（约 40%），删失约 60%。研究既关心 CD4 与死亡风险的关系，也关心死亡事件如何影响对 CD4 平均演化的推断。

---

## 6.2 联合建模框架

### 6.2.1 纵向子模型

设 $Y_i(t)$ 为个体 $i$ 在时间 $t$ 的观测纵向结局。数据收集可能因与纵向过程有关的原因终止。区分两类事件：$T_i$ 为结局依赖性退出时间，$C_i$ 为结局非依赖性退出（删失）时间。观测数据为 $Y_{ij}=\{Y_i(t_{ij}),j=1,\ldots,n_i\}$、$U_i=\min(T_i,C_i)$、$\delta_i=I(T_i\le C_i)$。

为简单起见，聚焦正态纵向结局，用线性混合效应模型描述受试者特异轨迹：

$$
\begin{cases}
Y_i(t)=m_i(t)+\varepsilon_i(t),\\
m_i(t)=\boldsymbol x_i'(t)\boldsymbol\beta+\boldsymbol z_i'(t)\boldsymbol b_i,\\
\boldsymbol b_i\sim N(\boldsymbol 0,\boldsymbol D),\qquad \varepsilon_i(t)\sim N(0,\sigma^2).
\end{cases}
\tag{6.1}
$$

固定效应设计向量 $\boldsymbol x_i(t)$、随机效应设计向量 $\boldsymbol z_i(t)$、误差项 $\varepsilon_i(t)$ 都可以时变。误差项相互独立、与随机效应独立、均值为零、方差为 $\sigma^2$。

$m_i(t)$ 是**真实且未观测**的轨迹；$Y_i(t)$ 是它加上测量误差。这个区分是全章的关键：风险模型关联的是 $m_i(t)$，不是 $Y_i(t)$。

### 6.2.2 生存子模型

结局依赖性退出的风险与 $m_i(t)$ 关联。设 $\mathcal M_i(t)=\{m_i(s),0\le s<t\}$ 为截至 $t$ 的真实纵向历史，$h_0(\cdot)$ 为基线风险，$\boldsymbol w_i$ 为基线协变量（治疗指示、既往病史等），$\boldsymbol\gamma$ 为相应系数。相对风险模型为

$$
\begin{aligned}
h_i(t\mid\mathcal M_i(t),\boldsymbol w_i)
&=\lim_{dt\to0}\frac{\Pr\{t\le T_i<t+dt\mid T_i\ge t,\mathcal M_i(t),\boldsymbol w_i\}}{dt}\\
&=h_0(t)\exp\{\boldsymbol\gamma'\boldsymbol w_i+\alpha m_i(t)\},\qquad t>0.
\end{aligned}
\tag{6.2}
$$

$\exp(\alpha)$ 等于同一时间点 $m_i(t)$ 增加一个单位所导致的相对风险变化。模型假定 $t$ 时刻风险只依赖当前标志物 $m_i(t)$，但生存函数依赖整个历史：

$$
\begin{aligned}
S_i(t\mid\mathcal M_i(t),\boldsymbol w_i)
&=\Pr(T_i>t\mid\mathcal M_i(t),\boldsymbol w_i)\\
&=\exp\left(-\int_0^t h_0(s)\exp\{\boldsymbol\gamma'\boldsymbol w_i+\alpha m_i(s)\}\,ds\right).
\end{aligned}
\tag{6.3}
$$

因此要准确估计 $S_i(t)$，必须准确估计 $\mathcal M_i(t)$。这要求对 $\boldsymbol x_i(t)$、$\boldsymbol z_i(t)$ 的时间结构作精细设定，并可能加入时间结构与基线协变量的交互。纵向轨迹高度非线性时，宜用高阶多项式或样条；样条因局部性与数值性质通常更受偏好（Ruppert et al., 2003）。文献中的做法包括带多维随机效应的 B 样条（Rizopoulos et al., 2009; Brown et al., 2005）、带单个乘性随机效应的 B 样条（Ding and Wang, 2008）、自然三次样条（Rizopoulos and Ghosh, 2011）。

另一种刻画非线性轨迹的方式，是在线性混合模型中加一个序列相关的随机项：

$$
Y_i(t)=m_i(t)+u_i(t)+\varepsilon_i(t),
\tag{6.4}
$$

其中 $u_i(t)$ 是均值为零的随机过程，与 $\boldsymbol b_i$、$\varepsilon_i(t)$ 独立，$m_i(t)$ 的结构同 (6.1)。Wang and Taylor (2001) 假定积分 Ornstein–Uhlenbeck 过程；Henderson et al. (2000) 假定纵向与事件过程共享的潜在平稳高斯过程。

**模型 (6.1) 与 (6.4) 的取舍**：前者假定轨迹完全由时不变的随机效应决定，每个受试者的剖面形状是其固有特征；后者同时包含随机效应与序列相关，允许受试者特异趋势随时间变化。两者都在建模边际相关，存在信息冲突：若随机截距–随机斜率已不能捕捉额外序列相关，那么「加 $u_i(t)$」与「加更精细的随机效应结构（如样条设计矩阵 $Z_i$）」对数据的拟合可能难以区分。同时使用二者在直觉上吸引人，但通常只择其一；随机效应途径计算上更容易，只需设定 $Z_i$。本章集中于随机效应途径。

### 6.2.3 基线风险

标准生存分析常完全不对 $h_0(\cdot)$ 作参数假定，以避免误设。但联合模型中这样做可能导致标准误被低估（Hsieh et al., 2006），因此需要显式定义 $h_0(\cdot)$。常见选择：

- 与已知参数分布对应的风险：Weibull、对数正态、Gamma；
- 更可取的参数化灵活设定：阶跃函数与线性样条（Whittemore and Killer, 1986）、B 样条（Rosenberg, 1995）、限制性三次样条（Herndon and Harrell, 1996）；
- 实践中简单有效的两类：**分段常数**与**回归样条**。

AIDS 分析用分段常数基线风险，在观测事件时间的等间距百分位数处放六个内部结点。

### 交互演示：图 6.1

```html
<div class="viz" data-viz id="viz-06-joint">
  <div class="viz-head">
    <p class="viz-title">图 6.1　共享随机效应把纵向轨迹与风险函数绑在一起</p>
    <p class="viz-sub">按原书图 6.1 的思路重新绘制（教学构造参数，不是原书数据）。下方面板是真实轨迹 m(t)=b0+b1 t 与带测量误差的观测点；上方面板是 h(t)=h0 exp(α m(t))。拖动 b0、b1、α，观察风险曲线如何随轨迹移动。不是原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v06-b0">随机截距 b0 <output id="v06-b0-out">7.0</output></label>
        <input type="range" id="v06-b0" min="4" max="8" step="0.2" value="7">
      </div>
      <div class="ctl">
        <label for="v06-b1">随机斜率 b1 <output id="v06-b1-out">−0.25</output></label>
        <input type="range" id="v06-b1" min="-0.4" max="0.1" step="0.01" value="-0.25">
      </div>
      <div class="ctl">
        <label for="v06-alpha">关联参数 α <output id="v06-alpha-out">−0.30</output></label>
        <input type="range" id="v06-alpha" min="-0.4" max="0.4" step="0.02" value="-0.3">
      </div>
    </div>
    <div id="v06-jm-top"></div>
    <div id="v06-jm-bot"></div>
    <div class="viz-readout prose" id="v06-jm-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>h(t) 或 m(t)</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>α = 0 的参照风险</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>观测 y(t)</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var top = document.getElementById("v06-jm-top");
    var bot = document.getElementById("v06-jm-bot");
    var b0 = document.getElementById("v06-b0");
    var b1 = document.getElementById("v06-b1");
    var al = document.getElementById("v06-alpha");
    var rd = document.getElementById("v06-jm-readout");
    if (!top || !bot || !window.MDM) return;
    var MDM = window.MDM;
    var visits = [0, 2, 6, 12, 18];
    var noise = [0.35, -0.25, 0.45, -0.35, 0.2];

    function draw() {
      var B0 = +b0.value, B1 = +b1.value, A = +al.value;
      var ts = MDM.linspace(0, 18, 91);
      var m = ts.map(function (t) { return B0 + B1 * t; });
      var h = ts.map(function (t, i) { return 0.1 * Math.exp(A * m[i]); });
      var hmax = Math.max.apply(null, h);

      var ytop = Math.max(0.12, hmax * 1.15);
      var Ctop = new MDM.Chart(top, {
        height: 220,
        margin: { top: 12, right: 20, bottom: 30, left: 64 },
        xDomain: [0, 18], yDomain: [0, ytop],
        xTicks: 7, yTicks: 5,
        xFormat: function () { return ""; },
        yLabel: "h(t)"
      });
      Ctop.setScales(ts, [0, ytop]).axes();
      Ctop.line(ts.map(function (t) { return [t, 0.1]; }), {
        color: "var(--series-2)", width: 1.4, dash: "6 4"
      });
      Ctop.line(ts.map(function (t, i) { return [t, h[i]]; }), {
        color: "var(--series-1)", width: 2.4
      });

      var Cbot = new MDM.Chart(bot, {
        height: 240,
        margin: { top: 12, right: 20, bottom: 42, left: 64 },
        xDomain: [0, 18], yDomain: [0, 9],
        xTicks: 7, yTicks: 5,
        xLabel: "时间（月）", yLabel: "m(t)"
      });
      Cbot.setScales(ts, [0, 9]).axes();
      Cbot.line(ts.map(function (t, i) { return [t, m[i]]; }), {
        color: "var(--series-1)", width: 2.4
      });
      var obs = visits.map(function (t, i) {
        return [t, B0 + B1 * t + noise[i]];
      });
      Cbot.dots(obs, { color: "var(--series-3)", r: 4.5 });

      var m0 = B0, m18 = B0 + 18 * B1;
      var h0 = 0.1 * Math.exp(A * m0), h18 = 0.1 * Math.exp(A * m18);
      var ratio = h18 / h0;
      var H = 0;
      for (var i = 1; i < ts.length; i++) {
        H += 0.5 * (h[i] + h[i - 1]) * (ts[i] - ts[i - 1]);
      }
      document.getElementById("v06-b0-out").textContent = B0.toFixed(1);
      document.getElementById("v06-b1-out").textContent =
        (B1 < 0 ? "−" : "") + Math.abs(B1).toFixed(2);
      document.getElementById("v06-alpha-out").textContent =
        (A < 0 ? "−" : "") + Math.abs(A).toFixed(2);

      rd.innerHTML =
        "<p><strong>轨迹：</strong>$m(0)=" + m0.toFixed(2) + "$，$m(18)=" + m18.toFixed(2) +
        "$；<strong>风险：</strong>$h(0)=" + h0.toFixed(3) + "$，$h(18)=" + h18.toFixed(3) +
        "$；18 个月累积风险约 $" + H.toFixed(2) + "$。</p>" +
        "<p>$h(18)/h(0)=" + ratio.toFixed(3) + "$。这个比值同时受斜率 $b_1$ 与 $\\alpha$ 影响：" +
        "$\\alpha=0$ 时风险恒为 0.1（虚线）；$\\alpha<0$ 且轨迹下降时，风险随时间上升。" +
        "若固定 $\\alpha$ 只改 $b_1$，风险曲线的形状随之改变——<strong>轨迹与风险的关联由共享随机效应传递</strong>，这正是联合模型把两部分绑在一起的方式。</p>" +
        "<p>下图的观测点 = 真实轨迹 + 固定测量误差；风险模型用的是未观测的 $m(t)$，不是这些点。</p>";
    }

    [b0, b1, al].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：上图的风险曲线由下图的真实轨迹决定。把 $\alpha$ 调到 0，风险变成水平虚线；把 $b_1$ 调到 −0.4，轨迹下降更陡，在 $\alpha<0$ 时风险上升更快。把 $b_0$ 调低，整条风险曲线抬高（因为 $m$ 更小、$\alpha m$ 更大）。**观测点（绿）始终围绕真实轨迹波动，但风险从不直接使用它们**——这是联合模型与「把 $Y(t)$ 当协变量」的根本区别。

### 6.2.4 估计

联合模型的主要估计方法：半参数极大似然（Henderson et al., 2000; Hsieh et al., 2006; Wulfsohn and Tsiatis, 1997）、贝叶斯 MCMC（Brown and Ibrahim, 2003; Chi and Ibrahim, 2006; Wang and Taylor, 2001; Xu and Zeger, 2001; Rizopoulos and Ghosh, 2011），以及 Tsiatis and Davidian (2001) 的条件得分方法（随机效应当滋扰参数，构造无偏估计方程，估计量相合渐近正态）。

极大似然基于联合分布 $\{U_i,\delta_i,\overline{\boldsymbol Y}_i\}$。假定时不变随机效应 $\boldsymbol b_i$ 为纵向与生存过程共享，则

$$
p(U_i,\delta_i,\boldsymbol y_i\mid\boldsymbol b_i;\boldsymbol\theta)
=p(U_i,\delta_i\mid\boldsymbol b_i;\boldsymbol\theta)\,
 p(\boldsymbol y_i\mid\boldsymbol b_i;\boldsymbol\theta),
\tag{6.5}
$$

$$
p(\boldsymbol y_i\mid\boldsymbol b_i;\boldsymbol\theta)
=\prod_j p\{y_i(t_{ij})\mid\boldsymbol b_i;\boldsymbol\theta\}.
\tag{6.6}
$$

第 $i$ 个受试者的联合对数似然贡献为

$$
\log p(U_i,\delta_i,\boldsymbol y_i;\boldsymbol\theta)
=\log\int p(U_i,\delta_i\mid\boldsymbol b_i;\boldsymbol\theta)
\left[\prod_j p\{y_i(t_{ij})\mid\boldsymbol b_i;\boldsymbol\theta\}\right]
p(\boldsymbol b_i;\boldsymbol\theta)\,d\boldsymbol b_i,
\tag{6.7}
$$

其中生存部分

$$
p(U_i,\delta_i\mid\boldsymbol b_i;\boldsymbol\theta)
=\{h_i(U_i\mid\mathcal M_i(U_i);\boldsymbol\theta)\}^{\delta_i}
S_i(U_i\mid\mathcal M_i(U_i);\boldsymbol\theta).
\tag{6.8}
$$

$p\{y_i(t_{ij})\mid\boldsymbol b_i;\boldsymbol\theta\}$ 是单变量正态密度，$p(\boldsymbol b_i;\boldsymbol\theta)$ 是随机效应的多元正态密度。

计算难点： (6.7) 对随机效应的积分，以及 (6.3) 中生存函数定义里的积分，除极少数特殊情形外都没有解析解。高斯求积与蒙特卡洛已成功应用（Henderson et al., 2000; Song et al., 2002; Wulfsohn and Tsiatis, 1997）；Rizopoulos (2012b) 与 Rizopoulos et al. (2009) 分别讨论改进的高斯求积与拉普拉斯近似，在高维随机效应（例如样条设计）时尤其有用。

传统上用 EM 算法，把随机效应当「缺失数据」，某些参数的 M 步有闭式解；但 EM 线性收敛，极大值附近很慢。Rizopoulos et al. (2009) 指出，直接用拟 Newton 法极大化观测数据对数似然，计算量与 EM 相似。因此常用混合策略：先用 EM（远离最优点时稳定），再用拟 Newton（极大值附近快）。

---

## 6.3 缺失数据机制

要理解联合模型如何处理缺失，需要导出其隐含的缺失机制，即给定完整纵向向量 $(\boldsymbol y_i^o,\boldsymbol y_i^m)$ 时退出时间的条件分布。观测部分

$$
\boldsymbol y_i^o=\{y_i(t_{ij}):t_{ij}<T_i,\ j=1,\ldots,n_i\}
$$

是事件前观测到的全部纵向测量；缺失部分

$$
\boldsymbol y_i^m=\{y_i(t_{ij}):t_{ij}\ge T_i,\ j=1,\ldots,n_i'\}
$$

是「倘若事件未发生、到研究结束为止本应测得」的纵向测量。

在条件独立假定 (6.5)–(6.6) 下，联合模型隐含的退出机制为

$$
\begin{aligned}
p(T_i\mid\boldsymbol y_i^o,\boldsymbol y_i^m;\boldsymbol\theta)
&=\int p(T_i,\boldsymbol b_i\mid\boldsymbol y_i^o,\boldsymbol y_i^m;\boldsymbol\theta)\,d\boldsymbol b_i\\
&=\int p(T_i\mid\boldsymbol b_i,\boldsymbol y_i^o,\boldsymbol y_i^m;\boldsymbol\theta)\,
 p(\boldsymbol b_i\mid\boldsymbol y_i^o,\boldsymbol y_i^m;\boldsymbol\theta)\,d\boldsymbol b_i\\
&=\int p(T_i\mid\boldsymbol b_i;\boldsymbol\theta)\,
 p(\boldsymbol b_i\mid\boldsymbol y_i^o,\boldsymbol y_i^m;\boldsymbol\theta)\,d\boldsymbol b_i.
\end{aligned}
\tag{6.9}
$$

关键观察：退出时间通过随机效应的后验分布 $p(\boldsymbol b_i\mid\boldsymbol y_i^o,\boldsymbol y_i^m;\boldsymbol\theta)$ 依赖 $\boldsymbol y_i^m$，因此联合模型对应**非随机缺失（NMAR）**机制。机制背后的关键成分是随机效应 $\boldsymbol b_i$。在简单随机截距–随机斜率结构下，这意味着纵向剖面急剧上升（或下降）的受试者，与轨迹平稳者相比，退出可能性可能更大或更小。

**$\alpha$ 与缺失机制类型**：$\alpha=0$ 对应 **MCAR**：以可用协变量为条件，退出既不依赖缺失的纵向反应，也不依赖观测到的纵向反应。且 $\alpha=0$ 时两个子模型参数互异，联合概率分解为

$$
p(U_i,\delta_i,\boldsymbol y_i;\boldsymbol\theta)
=p(U_i,\delta_i;\boldsymbol\theta_t)\,p(\boldsymbol y_i;\boldsymbol\theta_y,\boldsymbol\theta_b),
$$

其中 $\boldsymbol\theta=(\boldsymbol\theta_t',\boldsymbol\theta_y',\boldsymbol\theta_b')'$，$\boldsymbol\theta_t$ 为事件时间参数，$\boldsymbol\theta_y$ 为纵向参数，$\boldsymbol\theta_b$ 为随机效应协方差矩阵参数。两个子模型可分别估计。

但作者强调：由于采用全似然，极大化纵向过程对数似然 $\ell(\boldsymbol\theta_y)=\sum_i\log p(\boldsymbol y_i;\boldsymbol\theta_y)$ 得到的估计，在 **MAR** 下同样有效，即退出仅依赖观测反应时也有效。因此，严格说 $\alpha=0$ 对应 MCAR，但由此得到的参数估计在 MAR 下仍然有效。这是联合模型的一个「意外好处」：纵向子模型的推断对退出机制的一定偏离是稳健的。

删失的处理：实践中受试者删失时纵向数据收集也停止。联合模型似然假定删失机制可以依赖纵向反应与协变量的观测历史，但与未来纵向结局独立；在这一假定下，删失对应 MAR。

**间断性缺失**：共享参数模型能同时处理间断性缺失与退出。写出观测数据对数似然

$$
p(\boldsymbol y_i^o;\boldsymbol\theta)
=\int p(\boldsymbol y_i^o,\boldsymbol y_i^m;\boldsymbol\theta)\,d\boldsymbol y_i^m.
$$

在 (6.5) 下，$\boldsymbol y_i^m$ 只出现在纵向子模型密度中；在 (6.6) 下，给定随机效应时纵向反应彼此独立，关于 $\boldsymbol y_i^m$ 的积分可省去。因此即便受试者有间断缺失，联合模型的似然也容易求得，无须对缺失反应积分。这与选择模型、模式混合模型形成对照（Troxel et al., 1998; Jansen et al., 2006）。

---

## 6.4 关联结构的参数化

非随机退出下，推断对建模假定可能高度敏感，尤其是未观测纵向结局与退出过程之间**关联结构**的假定（Copas and Li, 1997; Molenberghs et al., 2008）。共享参数模型中，驱动关联的关键成分是随机效应。已有研究表明，随机效应分布的误设影响较小：Song et al. (2002) 提出灵活密度模型，Tsiatis and Davidian (2001) 提出半参数估计方程；模拟显示参数估计与标准误对误设相当稳健。Rizopoulos et al. (2008) 与 Huang et al. (2009) 从理论上证明，随着每人重复测量数 $n_i$ 增加，随机效应分布误设的影响微乎其微。

但**关联结构的形式**研究较少，且可能更重要。标准联合模型假定当前潜在值 $m_i(t)$ 与同一时点风险关联，$\alpha$ 度量强度；这直觉上吸引人，但不保证总是正确。下面几种参数化都是如下一般形式的特例：

$$
h_i(t)=h_0(t)\exp[\boldsymbol\gamma'\boldsymbol w_{i1}+f\{m_i(t),\boldsymbol b_i,\boldsymbol w_{i2};\boldsymbol\alpha\}],
\tag{6.10}
$$

其中 $f(\cdot)$ 是真实水平 $m_i(\cdot)$、随机效应 $\boldsymbol b_i$ 与额外协变量 $\boldsymbol w_{i2}$ 的函数，$\boldsymbol\alpha$ 可以是关联参数向量。

### 6.4.1 交互与滞后效应

标准参数化假定 $t$ 时刻风险依赖同一时点的潜在水平，且关联强度在所有亚组相同。更合理的假定可能是：特定时点的潜在水平与**较晚**时点的风险关联，且关联强度因亚组而异。直接扩展是允许滞后效应，并在线性预测子中纳入标志物与基线协变量的交互：

$$
h_i(t)=h_0(t)\exp[\boldsymbol\gamma'\boldsymbol w_{i1}
+\boldsymbol\alpha'\{\boldsymbol w_{i2}\times m_i(t-c)_+\}],
\tag{6.11}
$$

其中 $(t-c)_+=t-c$（$t>c$），否则为 0；$\boldsymbol w_{i1}$ 容纳基线协变量对风险的直接效应，$\boldsymbol w_{i2}$ 包含交互项，用以在各亚组中扩展 $m_i(t-c)_+$ 的关联强度。$c\ne0$ 时，$t$ 时刻风险依赖标志物在 $t-c$ 的真实取值；$c$ 可事先固定，也可由数据估计。

**一个常见误解**：纳入滞后效应似乎意味着退出只依赖观测到的纵向反应，从而对应 MAR。并非如此：风险依赖的是轨迹在 $t-c$ 的**真实**取值，而非观测值；$m_i(t-c)_+$ 依赖随机效应，因此 (6.11) 仍是 NMAR。

### 6.4.2 时变斜率参数化

线性混合模型假定每位患者的纵向结局随时间遵循一条轨迹。因此可以让风险不仅依赖轨迹当前值，还依赖其他特征。Ye et al. (2008) 假定风险同时依赖当前真实值与真实轨迹在 $t$ 的斜率：

$$
h_i(t)=h_0(t)\exp\{\boldsymbol\gamma'\boldsymbol w_i+\alpha_1m_i(t)
+\alpha_2(dm_i(t)/dt)\},
\tag{6.12}
$$

其中

$$
\frac{d}{dt}m_i(t)=\frac{d}{dt}\{\boldsymbol x_i'(t)\boldsymbol\beta+\boldsymbol z_i'(t)\boldsymbol b_i\}.
$$

$\alpha_1$ 的解释同标准参数化；$\alpha_2$ 度量在 $m_i(t)$ 保持不变时，真实轨迹斜率与同一时点风险的关联强度。该参数化能刻画「两名患者当前标志物水平相近，但变化率不同」的情形。

### 6.4.3 累积效应参数化

前述参数化的共同点：风险只依赖轨迹在**单一时间点**的特征（当前值或滞后值）。若干作者认为这不总是现实，允许风险依赖更精细的历史函数可能更好（Sylvestre and Abrahamowicz, 2009; Hauptmann et al., 2000; Vacek, 1997）。

一种做法是把轨迹的积分放进线性预测子：

$$
h_i(t)=h_0(t)\exp\left\{\boldsymbol\gamma'\boldsymbol w_i
+\alpha\int_0^t m_i(s)\,ds\right\}.
\tag{6.13}
$$

$\alpha$ 度量 $t$ 时刻风险与轨迹直至 $t$ 的**线下面积**之间的关联强度；面积可视为整条轨迹的汇总。

局限：对所有既往取值赋予相同权重，未必合理。扩展是调整被积函数，乘一个权重函数：

$$
h_i(t)=h_0(t)\exp\left\{\boldsymbol\gamma'\boldsymbol w_i
+\alpha\int_0^t\varpi(t-s)m_i(s)\,ds\right\},
\tag{6.14}
$$

其中 $\varpi(\cdot)$ 为权重函数。理想性质是对越久远的过去赋予越小权重。可选函数族包括正态、Student $t$、logistic 等已知参数分布的密度；尺度参数（$t$ 分布还有自由度）可调节「新近」取值相对于「久远」取值的权重。

### 6.4.4 随机效应参数化

另一类常用参数化只在风险模型线性预测子中纳入纵向子模型的随机效应：

$$
h_i(t)=h_0(t)\exp(\boldsymbol\gamma'\boldsymbol w_i+\boldsymbol\alpha'\boldsymbol b_i).
\tag{6.15}
$$

$\boldsymbol\alpha$ 的每个分量度量相应随机效应与风险的关联。该参数化在简单随机截距–随机斜率结构下更有意义：随机效应表示相对于平均截距与平均斜率的受试者特异偏离。此时它假定：基线纵向水平较低/较高（截距）、或轨迹上升/下降更陡（斜率）的患者，更可能发生事件。

它与时变斜率参数化有相似之处。在随机截距–随机斜率结构

$$
y_i(t)=\beta_0+\beta_1t+b_{i0}+b_{i1}t+\varepsilon_i(t)
$$

下，时变斜率参数化 (6.12) 取 $\alpha_1=0$ 时，风险子模型为

$$
h_i(t)=h_0(t)\exp\{\boldsymbol\gamma'\boldsymbol w_i+\alpha_2(\beta_1+b_{i1})\},
$$

而同一纵向子模型下用 (6.15)，风险子模型为

$$
h_i(t)=h_0(t)\exp(\boldsymbol\gamma'\boldsymbol w_i+\alpha_1b_{i0}+\alpha_2b_{i1}).
$$

若在后者中令 $\alpha_1=0$，风险只依赖随机斜率分量。

**计算优势**：(6.15) 与时间无关，在某些基线风险下使 (6.3) 的积分有闭式解，简化计算。**缺点**：当纵向子模型的受试者特异均值结构较精细（多项式或样条）时，随机效应不再有直观解释，$\boldsymbol\alpha$ 的解释也随之复杂。

### 交互演示：图 6.2

```html
<div class="viz" data-viz id="viz-06-assoc">
  <div class="viz-head">
    <p class="viz-title">图 6.2　四种关联结构看的是轨迹的哪个特征</p>
    <p class="viz-sub">教学构造：同一条线性轨迹 m(t)=7−0.25t，在 t* 处比较四种参数化。选择模型，拖动 t*，看风险模型使用了当前水平、瞬时斜率、随机斜率还是累积面积。不是原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v06-model">关联结构</label>
        <select id="v06-model">
          <option value="I" selected>I · 当前水平 m(t)</option>
          <option value="II">II · 水平 + 斜率</option>
          <option value="III">III · 随机斜率 b1</option>
          <option value="IV">IV · 累积面积 ∫m</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v06-tstar">评估时点 t* <output id="v06-tstar-out">8</output></label>
        <input type="range" id="v06-tstar" min="2" max="16" step="1" value="8">
      </div>
    </div>
    <div id="v06-assoc-fig"></div>
    <div class="viz-readout prose" id="v06-assoc-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>真实轨迹</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>切线/斜率</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>累积面积</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v06-assoc-fig");
    var sel = document.getElementById("v06-model");
    var sl = document.getElementById("v06-tstar");
    var rd = document.getElementById("v06-assoc-readout");
    if (!host || !window.MDM) return;
    var MDM = window.MDM;

    function draw() {
      var model = sel.value, tstar = +sl.value;
      var ts = MDM.linspace(0, 18, 91);
      var m = function (t) { return 7 - 0.25 * t; };

      var C = new MDM.Chart(host, {
        height: 340,
        margin: { top: 16, right: 20, bottom: 44, left: 64 },
        xDomain: [0, 18], yDomain: [0, 8.5],
        xLabel: "时间（月）", yLabel: "m(t)",
        xTicks: 7, yTicks: 6
      });
      C.setScales(ts, [0, 8.5]).axes();
      C.line(ts.map(function (t) { return [t, m(t)]; }), {
        color: "var(--series-1)", width: 2.6
      });

      if (model === "IV") {
        var areaPts = MDM.linspace(0, tstar, 60).map(function (t) { return [t, m(t)]; });
        C.area(areaPts, { baseline: 0, color: "var(--series-4)", opacity: 0.20 });
        C.text(C.x(tstar / 2), C.y(m(tstar / 2)) + 26, "面积 ∫₀ᵗ* m(s) ds", {
          anchor: "middle", size: 11, color: "var(--series-4)", weight: 600
        });
      }

      if (model === "II" || model === "III") {
        var slope = -0.25;
        C.line([[Math.max(0, tstar - 3), m(Math.max(0, tstar - 3))],
                [Math.min(18, tstar + 3), m(Math.min(18, tstar + 3))]], {
          color: "var(--series-2)", width: 3, dash: model === "III" ? "8 4" : "none"
        });
        var lab = model === "III" ? "b1 = −0.25（随机斜率）" : "斜率 dm/dt = −0.25";
        C.text(C.x(Math.min(18, tstar + 3)) - 4, C.y(m(Math.min(18, tstar + 3))) - 14,
               lab, { anchor: "end", size: 11, color: "var(--series-2)" });
      }

      C.vline(tstar, { color: "var(--ink-3)", dash: "3 4" });
      if (model === "I" || model === "II") {
        C.dots([[tstar, m(tstar)]], { color: "var(--series-1)", r: 6 });
      }
      if (model === "III") {
        C.dots([[tstar, m(tstar)]], { color: "var(--series-2)", r: 5 });
      }
      if (model === "IV") {
        C.dots([[tstar, m(tstar)]], { color: "var(--series-4)", r: 5 });
      }

      document.getElementById("v06-tstar-out").textContent = tstar;
      var mt = m(tstar), area = 7 * tstar - 0.125 * tstar * tstar;
      var msg;
      if (model === "I") {
        msg = "<p><strong>模型 I。</strong>风险用 $m(t^*)=\\ " + mt.toFixed(2) + "$。" +
          "参数 $\\alpha$ 解释为：同一时点真实水平每增加 1 单位，风险乘以 $e^{\\alpha}$。" +
          "局限：只看当前值，忽略了轨迹的形状与变化方向。</p>";
      } else if (model === "II") {
        msg = "<p><strong>模型 II。</strong>风险用当前水平 $m(t^*)=" + mt.toFixed(2) +
          "$ 与瞬时斜率 $dm/dt=-0.25$。$\\alpha_2$ 度量在水平不变时，斜率每增加 1 单位对风险的作用。" +
          "它能区分「当前水平相同、但变化率不同」的两名患者。</p>";
      } else if (model === "III") {
        msg = "<p><strong>模型 III。</strong>风险只用随机斜率 $b_1=-0.25$，与时间无关。" +
          "计算上最简单（生存函数的积分常有闭式解），但当轨迹用多项式/样条刻画时，随机效应失去直观解释，" +
          "$\\alpha$ 的含义也随之模糊。</p>";
      } else {
        msg = "<p><strong>模型 IV。</strong>风险用累积面积 $\\int_0^{t^*}m(s)ds=" + area.toFixed(2) +
          "$。它对所有既往取值赋相同权重；若想更重视近期，需要 (6.14) 的权重函数。" +
          "面积把所有历史压缩成一个数，可能丢失「最近恶化」这类关键信息。</p>";
      }
      rd.innerHTML = msg;
    }

    sel.addEventListener("change", draw);
    sl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：同一根轨迹在 $t^*$ 处被四种参数化「读取」的方式不同。I 只看红点的高度；II 看红点高度加切线斜率；III 只看斜率（与时间无关）；IV 看从 0 到 $t^*$ 的阴影面积。**同一个 $m(t)$ 可以对应四组不同的 $\alpha$ 与不同的推断**——这不是技术细节，而是第 6.4 节的核心警告。

---

## 6.5 AIDS 数据的分析

CD4 细胞计数右偏，分析用其平方根。原书图 6.2 展示两组受试者特异轨迹：形状变异很大，但两组间无明显差异。

### 6.5.1 MAR 分析：线性混合模型

利用随机化设计，拟合线性混合模型：

$$
\begin{aligned}
Y_i(t)&=m_i(t)+\varepsilon_i(t)\\
&=\beta_0+\beta_1t+\beta_2\{t\times\mathrm{ddI}_i\}+b_{i0}+b_{i1}t+\varepsilon_i(t),
\end{aligned}
$$

固定效应含时间主效应与治疗×时间交互，不含治疗主效应；随机效应设计含截距与时间项。结果见表 6.1。交互项系数 $\beta_2$ 的 $t$ 检验没有两组平均纵向演化差异的证据（混合模型 $\hat\beta_2=0.03$，SE 0.03，$p=0.3415$）。

表 6.1（原书数值，节选）：

| 参数 | 混合模型估计 | SE | $p$ | 联合模型估计 | SE | $p$ |
|---|---:|---:|---:|---:|---:|---:|
| $\beta_0$ | 7.19 | 0.22 | <0.0001 | 7.22 | 0.22 | <0.0001 |
| $\beta_1$ | −0.16 | 0.03 | <0.0001 | −0.19 | 0.02 | <0.0001 |
| $\beta_2$ | 0.03 | 0.03 | 0.3415 | 0.01 | 0.03 | 0.7014 |
| $\log(\sigma)$ | 0.56 | 0.03 | | 0.55 | 0.03 | |
| $D_{11}$ | 21.07 | 1.34 | | 21.01 | 1.50 | |
| $D_{12}$ | −0.12 | 0.1 | | −0.04 | 0.07 | |
| $D_{22}$ | 0.03 | 0.02 | | 0.03 | 0.01 | |
| $\gamma$ | | | | 0.33 | 0.16 | 0.0324 |
| $\alpha_1$ | | | | −0.29 | 0.04 | <0.0001 |

### 6.5.2 NMAR 分析：联合模型

假定 $t$ 时刻退出风险依赖治疗与真实潜在 CD4 轨迹：

$$
h_i(t)=h_0(t)\exp\{\gamma\,\mathrm{ddI}_i+\alpha_1m_i(t)\},
$$

基线风险为分段常数：

$$
h_0(t)=\sum_{q=1}^{Q}\xi_qI(v_{q-1}<t\le v_q),
$$

在观测事件时间的等间距百分位数处放六个内部结点。

联合模型结果（表 6.1 右列）同样没有两组差异的证据。生存部分：CD4 平方根与死亡风险强相关，标志物每下降一个单位，死亡风险增加

$$
\exp(-\hat\alpha_1)=1.33\quad(95\%\ \mathrm{CI}:1.24,1.43).
$$

这是本章最直接的可解释量：$\hat\alpha_1=-0.29$，所以 $\exp(-\hat\alpha_1)=1.33$。注意方向：$\alpha_1<0$ 表示标志物越高、风险越低；标志物**下降**一个单位，风险乘以 $\exp(-\alpha_1)$。

### 6.5.3 敏感性分析：四种关联结构

MAR 与 NMAR 结论相同，本可停止；但缺失数据下推断对建模假定敏感，唯一可行的替代是做敏感性分析。作者选择留在共享参数模型框架内，用同一线性混合模型、四种生存子模型重新拟合：

$$
\begin{aligned}
\text{(I)}\quad h_i(t)&=h_0(t)\exp\{\gamma\,\mathrm{ddI}_i+\alpha_1m_i(t)\},\\
\text{(II)}\quad h_i(t)&=h_0(t)\exp\{\gamma\,\mathrm{ddI}_i+\alpha_1m_i(t)
+\alpha_2(dm_i(t)/dt)\},\\
\text{(III)}\quad h_i(t)&=h_0(t)\exp\{\gamma\,\mathrm{ddI}_i+\alpha_3b_{i1}\},\\
\text{(IV)}\quad h_i(t)&=h_0(t)\exp\left\{\gamma\,\mathrm{ddI}_i
+\alpha_4\int_0^tm_i(s)\,ds\right\},
\end{aligned}
$$

其中

$$
\frac{dm_i(t)}{dt}=\beta_1+\beta_2\mathrm{ddI}_i+b_{i1},
$$

且

$$
\int_0^tm_i(s)\,ds=(\beta_0+b_{i0})t+\frac{\beta_1+b_{i1}}{2}t^2
+\frac{\beta_2}{2}\{t^2\times\mathrm{ddI}_i\}.
$$

模型 (I)、(II) 分别假定风险依赖同一时点的真实水平、以及真实水平与斜率；(III) 只依赖随机斜率 $b_{i1}$（相对于平均斜率 $\beta_1$ 的偏离）；(IV) 依赖轨迹的线下面积。

结果（表 6.2，原书数值）：

| 模型 | 参数 | 估计 | SE | $p$ |
|---|---|---:|---:|---:|
| (I) | $\gamma$ | 0.33 | 0.16 | 0.0324 |
| | $\alpha_1$ | −0.29 | 0.04 | <0.0001 |
| (II) | $\gamma$ | 0.34 | 0.21 | 0.1021 |
| | $\alpha_1$ | −0.34 | 0.05 | <0.0001 |
| | $\alpha_2$ | −3.33 | 1.07 | 0.0019 |
| (III) | $\gamma$ | 0.29 | 0.18 | 0.1076 |
| | $\alpha_3$ | 0.73 | 0.12 | <0.0001 |
| (IV) | $\gamma$ | 0.30 | 0.15 | 0.0464 |
| | $\alpha_4$ | −0.02 | 0.00 | <0.0001 |

关键发现：

- 不仅 CD4 当前值，轨迹的其他特征（斜率、随机斜率、累积面积）也与死亡风险强相关。
- 治疗效应 $\gamma$ 的幅度随参数化变化：在 (I)、(IV) 下勉强显著，在 (II)、(III) 下不显著；但 $\gamma$ 在四个模型中的解释不同，它度量的是「以纵向过程的不同方面为条件」的治疗效应，不能直接横向比较。
- 纵向子模型的斜率系数 $\beta_1,\beta_2$ 对关联结构相当敏感：ddC 组的时间效应在 (II) 下最低、在 (III) 下最高，二者置信区间不重叠；两组斜率幅度差异在 (III) 下最大。这些差异直接影响两组平均纵向演化的形状（原书图 6.4）。

**作者观点**：敏感性分析的目的不是选出「正确」的参数化，而是展示结论对关联结构的依赖。若四种参数化给出相同的定性结论，结论更可信；若不同，报告应同时呈现，并说明每种参数化的实质含义。

### 交互演示：图 6.3

```html
<div class="viz" data-viz id="viz-06-forest">
  <div class="viz-head">
    <p class="viz-title">图 6.3　AIDS 表 6.2 的重新绘制：四种关联结构下的估计与区间</p>
    <p class="viz-sub">原书表 6.2 的数值（不是教学构造）。切换「治疗效应 γ」与「关联参数 α」，看四种参数化下点估计与 95% 置信区间（按 estimate ± 1.96×SE 计算）。模型 IV 的 α4 标准误在表中打印为 0.00，区间退化为一点。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v06-forest-metric">显示</label>
        <select id="v06-forest-metric">
          <option value="gamma" selected>治疗效应 γ</option>
          <option value="alpha">关联参数 α</option>
        </select>
      </div>
    </div>
    <div id="v06-forest-fig"></div>
    <div class="viz-readout prose" id="v06-forest-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>点估计</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>95% CI</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v06-forest-fig");
    var sel = document.getElementById("v06-forest-metric");
    var rd = document.getElementById("v06-forest-readout");
    if (!host || !window.MDM) return;
    var MDM = window.MDM;
    var gamma = [
      { lab: "模型 I", est: 0.33, se: 0.16 },
      { lab: "模型 II", est: 0.34, se: 0.21 },
      { lab: "模型 III", est: 0.29, se: 0.18 },
      { lab: "模型 IV", est: 0.30, se: 0.15 }
    ];
    var alpha = [
      { lab: "I · α1", est: -0.29, se: 0.04 },
      { lab: "II · α1", est: -0.34, se: 0.05 },
      { lab: "II · α2", est: -3.33, se: 1.07 },
      { lab: "III · α3", est: 0.73, se: 0.12 },
      { lab: "IV · α4", est: -0.02, se: 0.00 }
    ];

    function draw() {
      var metric = sel.value;
      var rows = metric === "gamma" ? gamma : alpha;
      var xdom = metric === "gamma" ? [-0.2, 0.8] : [-5.8, 1.4];
      var n = rows.length;
      var C = new MDM.Chart(host, {
        height: 40 + n * 42,
        margin: { top: 16, right: 24, bottom: 42, left: 96 },
        xDomain: xdom, yDomain: [0.4, n + 0.6],
        yTickValues: [], xTicks: 6,
        xLabel: "估计值（95% CI）"
      });
      C.setScales(xdom, [0.4, n + 0.6]).axes();
      C.vline(0, { color: "var(--line-strong)", dash: "4 4" });

      rows.forEach(function (r, i) {
        var y = n - i + 0.5;
        var lo = r.est - 1.96 * r.se, hi = r.est + 1.96 * r.se;
        C.text(C.m.left - 10, C.y(y), r.lab, {
          anchor: "end", size: 11, color: "var(--ink-2)"
        });
        C.line([[lo, y], [hi, y]], {
          color: "var(--line-strong)", width: 1.6
        });
        C.dots([[r.est, y]], { color: "var(--series-1)", r: 4.5 });
        C.text(C.x(hi) + 6, C.y(y), r.est.toFixed(2), {
          anchor: "start", size: 10, color: "var(--ink-3)"
        });
      });

      rd.innerHTML = metric === "gamma"
        ? "<p><strong>治疗效应 γ：</strong>四个点估计都在 0.29–0.34 之间，但标准误从 0.15 到 0.21 不等；" +
          "模型 I 与 IV 的区间勉强不跨 0（原书 $p$ 值 0.0324、0.0464），模型 II 与 III 的区间跨 0。" +
          "γ 的含义随参数化变化，不能只看显著性。</p>"
        : "<p><strong>关联参数 α：</strong>模型 I、II 的水平项都强负（标志物越高、风险越低）；" +
          "模型 II 的斜率项 −3.33 说明在水平不变时，斜率越陡风险越低；模型 III 的随机斜率项为正 0.73。" +
          "不同参数化的 α 不可直接比较，因为它们乘的是轨迹的不同特征。</p>" +
          "<p>模型 IV 的 α4 = −0.02，标准误在表中打印为 0.00，故图中区间退化为一点；" +
          "这属于报表精度问题，不能据此认为估计「无限精确」。</p>";
    }

    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：左列是标签，点是估计，横线是 95% CI，竖虚线是 0。切到 $\gamma$，四个点几乎排成一条横线（0.29–0.34），但区间宽窄不同；切到 $\alpha$，模型 II 的 $\alpha_2=-3.33$ 把横轴拉得很宽，模型 IV 的 $\alpha_4=-0.02$ 缩成一点。**同一张表里，参数的含义不同，不能按数值大小排序说「哪个关联更强」。**

---

## 6.6 讨论与推广

联合建模是生物统计中发展最快的领域之一。标准模型的推广包括：分类型纵向结局（Faucett et al., 1998; Pulkstenis et al., 1998）、多个纵向结局（Brown et al., 2005; Rizopoulos and Ghosh, 2011）、以加速失效时间模型取代相对风险模型（Tseng et al., 2005）、通过潜在亚组而非随机效应关联两个结局（Proust-Lima et al., 2009; Lin et al., 2002）。

联合模型的一个优点是明确区分随机退出与非随机退出：前者视为删失，后者视为「真实」事件。这可推广到多个失效时间（Elashoff et al., 2008; Williamson et al., 2008），允许不同的非随机退出过程与纵向结局关联。

6.5 节的敏感性分析聚焦关联结构；更广泛的敏感性分析还可探索基线风险形式、以加速失效时间模型取代相对风险模型等。

最后，联合模型计算量大，主要困难是随机效应的数值积分与软件缺乏。R 包 **JM**（Rizopoulos, 2010）提供用户友好的拟合界面与辅助函数（残差、拟合值、经验贝叶斯估计、图形等），在一定程度上填补了空缺；更完整的教材见 Rizopoulos (2012a)。

---

## 教学补充

### 补充 A：为什么把 BLUP 当协变量会低估标准误

两阶段做法：先拟合线性混合模型，得到 $\hat m_i(t)=\boldsymbol x_i'(t)\hat{\boldsymbol\beta}+\boldsymbol z_i'(t)\hat{\boldsymbol b}_i$，再把它当作已知时依协变量放进 Cox 模型。问题有三：

1. **BLUP 是估计量，不是真值**。它带有估计误差，且误差与生存过程相关；Cox 标准误把 $\hat m_i(t)$ 当作固定协变量，忽略了这部分不确定性，通常**低估**标准误。
2. **BLUP 收缩**。经验贝叶斯估计把个体随机效应向 0 收缩，尤其是测量次数少、噪声大的个体；这会衰减关联，且衰减程度与随访长度有关。
3. **信息泄漏**。BLUP 使用了全部纵向观测（包括事件后的？在两阶段中通常只用事件前，但若用全数据拟合 LMM，则事件后的缺失轨迹也被模型外推），可能把未来信息带入风险模型。

联合模型把 $\boldsymbol b_i$ 积分掉，同时估计纵向与生存参数，标准误来自联合似然，理论上一致。代价是计算量大、对模型假定更敏感。

### 补充 B：$\alpha=0$ 是 MCAR，为什么还说 MAR 下有效

严格地，$\alpha=0$ 时风险不依赖 $m_i(t)$，只依赖基线协变量，因此退出与纵向反应（观测或缺失）无关——这是 MCAR。但联合模型的全似然对纵向参数 $\boldsymbol\theta_y$ 的推断，在 MAR 下也有效：因为纵向子模型的观测数据似然只涉及 $p(\boldsymbol y_i^o;\boldsymbol\theta_y)$，而联合模型在 $\alpha=0$ 时把 $\boldsymbol\theta_y$ 与 $\boldsymbol\theta_t$ 分开；即使真实机制是 MAR（退出依赖观测反应），纵向子模型的 MLE 仍相合。直观地说，**联合模型对纵向参数的保护带比 $\alpha=0$ 更宽**：它不要求退出完全随机，只要求退出机制被生存子模型正确刻画。

### 补充 C：联合模型与多重填补的关系

联合模型不是多重填补，但两者可以衔接：

- 联合模型直接对联合分布建模，用全似然估计，不需要生成多个完整数据集。
- 若想用 MI，可从拟合的联合模型抽取参数、再抽取缺失纵向轨迹，生成填补；这与贝叶斯联合模型的后验预测一致。
- 联合模型的一个优势是天然处理**间断性缺失**（6.3 节），而基于模式混合的 MI 需要额外设定缺失模式。
- 联合模型的一个劣势是计算量与软件；MI 可以用现成的 FCS 引擎，但需要正确设定纵向与生存的联合结构，否则不相容。

---

## 案例

### 设计

**教学构造，不是原书数据。** 300 名受试者，1:1 随机分组；随访时点 0、2、6、12、18 月；纵向轨迹

$$
Y_i(t)=7-0.25t+0.03(t\times\mathrm{trt}_i)+b_{i0}+b_{i1}t+\varepsilon_i(t),
$$

$\boldsymbol b_i\sim N(\boldsymbol 0,\boldsymbol D)$，$D_{11}=4$、$D_{22}=0.06$、$D_{12}=-0.12$，$\sigma=2.5$。事件风险

$$
h_i(t)=h_0(t)\exp\{-0.10\,\mathrm{trt}_i-0.30\,m_i(t)\},
$$

$h_0$ 为分段常数（5 个区间），真实 $\alpha=-0.30$。事件后不再观测；非基线访视随机漏访 8%。生成 163 个事件（54.3%），58 条漏访。

### 分析

| 方法 | $\hat\alpha$ | SE | 与真值 −0.30 的差 |
|---|---:|---:|---:|
| 朴素时依 Cox（观测 $y$） | −0.143 | 0.025 | +0.157 |
| 两阶段 Cox（BLUP $\hat m$） | −0.255 | 0.049 | +0.045 |
| 联合模型（当前水平） | −0.283 | 0.069 | +0.017 |

朴素 Cox 明显衰减：测量误差 $\sigma=2.5$ 相对于真实轨迹方差 4 很大，观测值里的噪声把关联稀释了。BLUP 去掉了一部分噪声，衰减减小；联合模型用真实潜在轨迹，最接近真值。

联合模型的纵向参数：$\hat\beta=(6.964,-0.179,-0.347,0.069)$，$\hat\sigma=2.564$，$\hat\gamma=0.015$。$\beta_1$ 与真值 −0.25 有差距，$\beta_2$ 与真值 0 也有差距——这是 300 人、54% 事件下的抽样波动，不应过分解读单个系数；重点是 $\alpha$ 的恢复与三种方法的对比。

### 关联结构敏感性

在同一批数据上加入真实轨迹斜率：

| 模型 | $\hat\alpha_1$ | $\hat\alpha_2$ |
|---|---:|---:|
| I（水平） | −0.283 | — |
| II（水平 + 斜率） | −0.409 | 2.656（95% CI 0.701, 4.611） |

生成机制中 $\alpha_2=0$，但本样本的斜率项显著不为 0，$\alpha_1$ 也从 −0.28 变为 −0.41。这不是代码错误，而是**有限样本下关联结构不可完全区分**的体现：$m(t)$ 与 $m'(t)$ 相关，两个参数化对同一批数据给出不同的「关联强度」。因此，报告单一参数化的 $\alpha$ 时，必须说明它乘的是轨迹的哪个特征；敏感性分析应至少拟合两三种结构。

---

## R 复算

脚本 `code/chapter-06.R`，R 4.6.0。使用 survival、lme4、MASS；本机**未安装 JM / joineRML**，联合模型为 base R 手写极大似然（分段常数基线 + 9×9 高斯–埃尔米特求积）。所有模拟与数据为教学构造。以下为实际运行输出（`Rscript code/chapter-06.R`，exit 0）：

```text
== 1. 模拟：共享随机效应的纵向与生存数据 ==
事件 163/300（54.3%），随访中位 8.2 月，删失中位 12.7 月
纵向记录 897 条，平均每人 2.99 条；事件前应访 955 条，漏访 58 条
真实 alpha = -0.30；真实 beta = (7.00, -0.25, 0.00, 0.03)

== 2. 朴素时依 Cox：把观测到的 y(t) 直接放进风险模型 ==
Cox（观测 y）：gamma = -0.038 (se 0.157)，alpha = -0.143 (se 0.025)

== 3. 两阶段：LMM 拟合轨迹，BLUP 作为时依协变量 ==
Cox（BLUP m_hat）：gamma = -0.038 (se 0.157)，alpha = -0.255 (se 0.049)
LMM 固定效应：6.895, -0.179, -0.012, -0.02

== 4. 联合模型极大似然（分段常数基线 + 9×9 高斯求积）==
模型 I（当前水平）：收敛 0；用时 17.4 秒；-2logL = 5842.24
beta = (6.964, -0.179, -0.347, 0.069)，sigma = 2.564，gamma = 0.015，alpha1 = -0.283
alpha1 的 Wald 95% CI：-0.283 (-0.434, -0.132)
真实值：beta = (7, -0.25, 0, 0.03)，sigma = 2.50，gamma = -0.10，alpha = -0.30

== 5. 关联结构敏感性：加入真实轨迹的斜率 ==
模型 II（水平 + 斜率）：收敛 0；-2logL = 5832.10
alpha1 = -0.409，alpha2 = 2.656（生成机制中 alpha2 = 0）
alpha2 的 Wald 95% CI：2.656 (0.701, 4.611)
说明：同一批数据下，模型 I 与模型 II 的 alpha1 含义不同；模型 II 多出的斜率项在本样本中
并不为 0，alpha1 也从约 -0.28 变成约 -0.41。即使生成机制没有斜率项，有限样本下两种
参数化也会给出不同的关联强度。这正是第 6.4 节强调的敏感性来源，不能把某一个参数化
的结果当作唯一答案。
```

### 结果解读

**第 1 节**：54.3% 事件、平均每人 2.99 条纵向记录，说明事件后轨迹确实缺失，且存在 58 条间断漏访。真实 $\alpha=-0.30$ 是后面比较的基准。

**第 2 节**：朴素 Cox 把观测 $y$ 当协变量，$\hat\alpha=-0.143$，只有真值的一半左右。SE 0.025 很小，说明它「精确地估计了一个有偏的量」——这是测量误差衰减的典型表现。

**第 3 节**：BLUP 方法 $\hat\alpha=-0.255$，比朴素 Cox 接近真值，但 SE 0.049 仍把 BLUP 当已知，低估了不确定性；LMM 固定效应 $(6.895,-0.179,-0.012,-0.02)$ 与真值 $(7,-0.25,0,0.03)$ 的差距来自抽样。

**第 4 节**：联合模型 $\hat\alpha=-0.283$（95% CI −0.434, −0.132），覆盖真值 −0.30；$\hat\sigma=2.564$ 接近 2.50；$\hat\gamma=0.015$ 与真值 −0.10 有差距，但 SE 未输出，不宜过度解读。$\hat\beta_2=-0.347$ 与真值 0 的偏差提醒我们：单次模拟的纵向系数有抽样波动，联合模型不是「恢复真值」的魔法。

**第 5 节**：模型 II 的 $\hat\alpha_2=2.656$，95% CI 不含 0；$\hat\alpha_1$ 从 −0.283 变为 −0.409。生成机制没有斜率项，但有限样本下两种参数化给出不同的关联强度。这说明关联结构的选择本身就是一个敏感性维度，不能把模型 I 的 $\alpha$ 当作「真关联」。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 6.1　内生时依协变量</div>
<p>解释为什么 Cox 偏似然要求时依协变量外生。若把 $Y_i(t)$ 直接作为协变量，而 $Y_i(t)=m_i(t)+\varepsilon_i(t)$，风险模型实际拟合的是什么？测量误差会导致 $\alpha$ 向哪个方向偏？</p>
<details><summary>展开答案</summary>
<div><p>外生性要求 $t$ 时刻协变量不受 $u<t$ 时事件的影响；否则风险集内的协变量分布会随事件历史变化，偏似然的构造失效。把 $Y_i(t)$ 直接放入时，模型拟合的是 $h_0(t)\exp\{\gamma w+\alpha Y_i(t)\}$，而真实风险依赖 $m_i(t)$。经典测量误差下，$\hat\alpha$ 通常向 0 衰减（attenuation），衰减因子约为 $\operatorname{Var}(m)/\{\operatorname{Var}(m)+\sigma^2\}$。本讲模拟中真值 −0.30、朴素 Cox −0.143，正是这个方向。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.2　写出联合似然</div>
<p>对随机截距–随机斜率模型，写出第 $i$ 个受试者的联合似然 (6.7)，并说明哪些项含随机效应、为什么积分没有解析解。</p>
<details><summary>展开答案</summary>
<div><p>$\int\prod_j\phi\{y_{ij};(\beta_0+b_{i0})+(\beta_1+b_{i1})t_{ij},\sigma^2\}\times[h_i(U_i|b_i)]^{\delta_i}S_i(U_i|b_i)\phi_2(b_i;0,D)\,db_i$。纵向密度、风险、生存函数都含 $b_i$；生存函数中的 $\int_0^t h_0(s)\exp\{\alpha(b_{i0}+b_{i1}s)\}ds$ 一般无闭式解，且对 $b_i$ 的积分是二维（或更高维）非线性积分，故无解析解，需要数值积分或 MCMC。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.3　$\alpha$ 的方向</div>
<p>AIDS 分析报告 $\hat\alpha_1=-0.29$，并说「标志物每下降一个单位，死亡风险增加 $\exp(-\hat\alpha_1)=1.33$ 倍」。验证这个换算，并说明为什么不是 $\exp(\hat\alpha_1)$。</p>
<details><summary>展开答案</summary>
<div><p>$h(t)=h_0(t)\exp\{\gamma\mathrm{ddI}+\alpha m(t)\}$。$m$ 下降 1 单位：$m\to m-1$，风险比 $=\exp\{\alpha(m-1)\}/\exp\{\alpha m\}=\exp(-\alpha)$。$\alpha=-0.29$ 时 $\exp(0.29)=1.33$。若用 $\exp(\alpha)=0.75$，那是「标志物上升 1 单位」的风险比；方向相反。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.4　缺失机制</div>
<p>从 (6.9) 出发，说明联合模型为什么是 NMAR。若 $\alpha=0$，机制是什么？为什么纵向参数的估计在 MAR 下仍有效？</p>
<details><summary>展开答案</summary>
<div><p>(6.9) 中 $T_i$ 通过 $p(b_i|y_i^o,y_i^m)$ 依赖 $y_i^m$，故 NMAR。$\alpha=0$ 时风险不依赖 $m_i(t)$，只依赖基线协变量，退出与纵向反应无关，是 MCAR。但全似然下纵向子模型的观测数据似然只涉及 $p(y_i^o;\theta_y)$，其 MLE 在 MAR 下相合，因此纵向参数的推断仍有效；联合模型对纵向参数的保护带比 $\alpha=0$ 更宽。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.5　间断性缺失</div>
<p>说明联合模型为什么不需要对间断缺失的 $y_i^m$ 积分。若把 (6.6) 换成「给定 $b_i$ 仍序列相关」，这个性质还成立吗？</p>
<details><summary>展开答案</summary>
<div><p>在 (6.5) 下 $y_i^m$ 只出现在纵向密度中；在 (6.6) 下给定 $b_i$ 纵向反应独立，$\int\prod_j p(y_{ij}|b_i)dy_i^m$ 中每个缺失因子积分为 1，故可省去。若给定 $b_i$ 仍序列相关（如 (6.4) 的 $u_i(t)$），缺失反应之间、缺失与观测之间通过 $u_i(t)$ 相关，积分不能逐项消去，需要显式处理序列相关结构或对缺失值积分。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.6　关联结构比较</div>
<p>对同一根线性轨迹，比较 (6.12) 与 (6.15) 在随机截距–随机斜率模型下的关系。什么时候两者等价？</p>
<details><summary>展开答案</summary>
<div><p>(6.12) 取 $\alpha_1=0$ 时，$h=h_0\exp\{\gamma w+\alpha_2(\beta_1+b_{i1})\}$；(6.15) 为 $h=h_0\exp\{\gamma w+\alpha_1b_{i0}+\alpha_2b_{i1}\}$。两者在 (6.15) 中令 $\alpha_1=0$ 时等价（差一个常数 $\alpha_2\beta_1$ 可并入基线风险）。若轨迹结构更复杂（样条/多项式），随机效应不再对应「截距/斜率」，两者不再等价，(6.15) 的解释也变得困难。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.7　累积效应的权重</div>
<p>(6.13) 对所有既往值赋相同权重。若临床认为「最近 3 个月的 CD4 最重要」，如何选 (6.14) 的 $\varpi(\cdot)$？举一个具体函数并说明参数含义。</p>
<details><summary>展开答案</summary>
<div><p>可取 $\varpi(u)=\phi(u;0,\tau^2)$（正态密度），$\tau$ 控制记忆长度：$\tau$ 小则只有近期取值有权重，$\tau$ 大则接近等权。也可用 $\varpi(u)=\exp(-u/\tau)$ 的指数衰减。$\tau$ 是敏感性参数/需预设的尺度，应结合临床随访间隔与标志物半衰期选择，并在敏感性分析中变动。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.8　BLUP 的标准误</div>
<p>为什么两阶段 Cox 把 BLUP 当协变量会低估标准误？如果增加每位受试者的测量次数，这个低估会消失吗？</p>
<details><summary>展开答案</summary>
<div><p>BLUP 是估计量，含参数估计误差与个体随机效应估计误差；Cox 标准误把它当固定协变量，忽略这部分方差，故低估。增加测量次数会减小 BLUP 的误差，低估程度减轻，但只要 BLUP 仍由数据估计，标准误就不会完全正确；此外 BLUP 的收缩偏差也可能仍在。正确做法是联合建模或使用能传播 BLUP 不确定性的方法（如 bootstrap）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.9　敏感性分析的解读</div>
<p>AIDS 表 6.2 中，模型 (I) 与 (IV) 的 $\gamma$ 显著，模型 (II) 与 (III) 不显著。能否说「治疗效应在模型 I/IV 下存在，在 II/III 下不存在」？应如何表述？</p>
<details><summary>展开答案</summary>
<div><p>不能。$\gamma$ 在四个模型中的含义不同：它度量的是以纵向过程不同方面为条件后的治疗效应。模型 II 条件于水平与斜率，模型 III 条件于随机斜率，模型 IV 条件于累积面积；条件集不同，$\gamma$ 的靶参数不同。应表述为「治疗效应的估计及其显著性依赖于所选的关联结构；四种参数化下点估计均在 0.29–0.34，但标准误与条件解释不同，结论不稳健」。不能把显著性差异直接解释为「治疗有无效果」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.10　边界与反例</div>
<p>构造一个反例说明：联合模型即使正确设定，也不能保证纵向子模型的固定效应在单次样本中接近真值。提示：考虑治疗组间随机效应的偶然失衡，或事件选择导致的信息损失。</p>
<details><summary>展开答案</summary>
<div><p>随机化只保证期望平衡，单次样本中两组随机效应均值可能不同；若 $b_{i0}$ 在治疗组间偶然相差 0.3，纵向模型的治疗主效应估计就会偏移，联合模型无法「创造」不存在的信息。事件选择还会使事件后轨迹缺失，若某组事件更多，该组的晚期轨迹信息更少，$\beta_1$ 的估计更不稳定。因此联合模型的一致性是大样本性质，单次模拟/单次试验的系数偏差不能直接归咎于模型错误。本讲 R 复算中 $\hat\beta_2=-0.347$（真值 0）就是例子。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 联合模型 | joint model | 纵向与生存子模型共享随机效应 |
| 纵向子模型 | longitudinal submodel | 线性混合效应模型 (6.1) |
| 生存子模型 | survival submodel | 相对风险模型 (6.2) |
| 真实潜在轨迹 | true underlying trajectory | $m_i(t)$，不含测量误差 |
| 共享随机效应 | shared random effects | 同时进入两个子模型的 $b_i$ |
| 内生时依协变量 | endogenous time-dependent covariate | 受事件历史影响的协变量 |
| 外生性 | exogeneity | Cox 偏似然要求 |
| 结局依赖性退出 | outcome-dependent dropout | 与纵向结局相关的退出 |
| 删失 | censoring | 结局非依赖性退出 |
| 条件独立 | conditional independence | 给定 $b_i$ 时纵向反应独立 |
| 联合似然 | joint likelihood | (6.7) |
| 高斯–埃尔米特求积 | Gauss–Hermite quadrature | 计算随机效应积分 |
| 拉普拉斯近似 | Laplace approximation | 高维随机效应的近似积分 |
| EM 算法 | EM algorithm | 随机效应当缺失数据 |
| 拟 Newton 法 | quasi-Newton method | 直接极大化观测数据似然 |
| 关联参数 | association parameter | $\alpha$，度量轨迹特征与风险的关联 |
| 关联结构 | association structure | 风险依赖轨迹的哪种特征 |
| 滞后效应 | lagged effect | $m_i(t-c)_+$ |
| 时变斜率 | time-dependent slope | $dm_i(t)/dt$ |
| 累积效应 | cumulative effect | $\int_0^t m_i(s)ds$ |
| 权重函数 | weight function | $\varpi(t-s)$，调节记忆衰减 |
| 随机效应参数化 | random-effects parameterization | (6.15) |
| 分段常数基线风险 | piecewise-constant baseline hazard | AIDS 分析使用 |
| 经验贝叶斯估计 | empirical Bayes estimate | BLUP |
| 两阶段方法 | two-stage method | LMM + Cox |
| 加速失效时间模型 | accelerated failure time model | 联合模型的推广 |
| 竞争风险 | competing risks | 多个失效时间 |
| 潜在亚组 | latent class | 另一类关联方式 |

---

## 易错点

1. **把 $Y_i(t)$ 当成 $m_i(t)$**。风险模型关联的是真实潜在轨迹；观测值含测量误差。把观测值直接放进 Cox 会衰减 $\alpha$。
2. **以为联合模型能「消除」所有偏倚**。它依赖模型正确设定；随机效应分布、基线风险、关联结构都可能误设。单次样本的固定效应仍有抽样波动。
3. **把 $\alpha=0$ 等同于「联合模型没用」**。$\alpha=0$ 时纵向子模型的 MLE 仍可在 MAR 下有效；联合模型对纵向参数有保护作用。
4. **把滞后效应当成 MAR**。滞后效应用的是 $m_i(t-c)$，仍依赖随机效应，仍是 NMAR。
5. **把关联参数跨模型比较**。$\alpha_1$ 在模型 I 乘 $m(t)$，在模型 II 乘 $m(t)$ 加斜率项，在模型 IV 乘面积；数值不可直接排序。
6. **把 BLUP 当已知协变量**。两阶段 Cox 的标准误低估，且 BLUP 有收缩偏差；不要用它的 $p$ 值做严格推断。
7. **忽略事件后的纵向缺失**。联合模型只使用事件前观测；事件后轨迹由模型外推，外推的可靠性依赖模型。
8. **在间断缺失下仍用模式混合**。联合模型对间断缺失较自然；模式混合需要额外定义模式，可能引入不必要的假定。
9. **把基线风险完全非参数化**。联合模型中可能低估标准误（Hsieh et al., 2006）；应显式指定参数化灵活形式。
10. **同时加随机效应与序列相关**。二者都在建模边际相关，信息冲突，通常只取其一；同时加可能导致弱识别。
11. **把 $\exp(\alpha)$ 的方向说反**。$\alpha<0$ 表示标志物越高风险越低；标志物下降 1 单位，风险乘以 $\exp(-\alpha)$。
12. **用单次模拟的系数偏差判断模型对错**。要看重复模拟的偏倚/覆盖率；单次样本的 $\hat\beta$ 波动可能很大。
13. **把敏感性分析的四种模型当成「四个独立的假设检验」**。它们是同一数据的四种参数化，$\gamma$ 的靶参数不同，不能按显著性挑选结论。
14. **忽略随访时间与测量次数的信息**。联合模型的随机效应估计依赖每人测量次数；测量少的个体 BLUP 收缩更强，关联估计更不稳定。

---

## 原书问题记录

1. **译本标题缺空格**：译本页眉写「Time-to-EventData」，英文原书为「Time-to-Event Data」。排版问题，不影响内容。
2. **Follman / Follmann 拼写不一致**：正文引用「Follman and Wu, 1995」，参考文献为「Follmann, D. and Wu, M. (1995)」。按参考文献应为 Follmann（两个 n）。
3. **表 6.2 模型 (IV) 的 $\alpha_4$ 标准误打印为 0.00**：估计 −0.02、SE 0.00、$p<0.0001，无法据此重建置信区间；本讲图 6.3 把区间画成退化点，并注明是报表精度问题，不据此断言「无限精确」。
4. **表 6.1 的 $p$ 值精度不一致**：多数为 `<0.0001`，$\beta_2$ 的混合模型 $p=0.3415$（四位小数）；不影响结论，但报表格式不统一。
5. **Troxel et al. (1998) 的卷号疑误**：参考文献写「Journal of the Royal Statistical Society, Series C 74, 425–438」；JRSS-C 1998 年应为第 47 卷。此条为疑似排版错误，未在正文引用处影响论证。
6. **Ruppert et al. (2003) 出版社重复**：参考文献写「Cambridge: Cambridge University Press, Cambridge」，末尾多一个 Cambridge。
7. **式 (6.1) 与 (6.4) 的取舍是作者观点**：作者明确说「只择其一才是可取的做法」，这是建模建议而非定理；文献中也有同时使用二者的做法。本讲按作者观点陈述，并标明是作者观点。
8. **6.3 节「$\alpha=0$ 对应 MCAR」与「MAR 下有效」的措辞**：原文先严格说 MCAR，再说全似然下 MAR 有效；两句并不矛盾，但连续阅读容易误解。本讲补充 B 作了解释。
9. **图 6.2 的轨迹图未给出个体识别**：原图是受试者特异轨迹的「意大利面图」，黑白印刷，组间差异靠面板区分；无法从图上读出具体数值。本讲未复制该图，图 6.1/6.2 为教学绘制。
10. **AIDS 数据的删除机制**：原文把「因 AIDS 相关问题退出」视为结局依赖性退出，把「迁离研究中心」视为删失；这是实质性假定，数据本身无法验证。本讲在案例中沿用这一区分，并提醒读者它是不可检验的。

---

## 复习清单

- [ ] 我能解释为什么 Cox 偏似然要求时依协变量外生。
- [ ] 我能写出联合模型的两个子模型 (6.1)–(6.2)。
- [ ] 我能区分 $Y_i(t)$ 与 $m_i(t)$，并说明测量误差对 $\alpha$ 的影响。
- [ ] 我能写出生存函数 (6.3) 并解释它依赖整个历史。
- [ ] 我能说明随机效应与序列相关项各自的角色，以及为什么通常只取其一。
- [ ] 我能写出条件独立假定 (6.5)–(6.6) 与联合似然 (6.7)–(6.8)。
- [ ] 我能说明联合似然为什么需要数值积分，以及高斯求积/EM/拟 Newton 的分工。
- [ ] 我能推导退出机制 (6.9)，并说明它为什么是 NMAR。
- [ ] 我能解释 $\alpha=0$ 与 MCAR、MAR 的关系。
- [ ] 我能说明联合模型为什么能处理间断性缺失。
- [ ] 我能写出关联结构的一般形式 (6.10)。
- [ ] 我能写出交互/滞后、时变斜率、累积效应、随机效应四种参数化。
- [ ] 我能说出每种参数化下 $\alpha$ 的含义与局限。
- [ ] 我能解释为什么 AIDS 分析中四种参数化给出不同的 $\beta_1,\beta_2$。
- [ ] 我能复述表 6.1 的关键数字与 $\exp(-\alpha_1)=1.33$ 的换算。
- [ ] 我能说明两阶段 BLUP 方法为什么会低估标准误。
- [ ] 我能解释联合模型与多重填补的区别与联系。
- [ ] 我能说出至少三个联合模型的推广方向。
- [ ] 我能用本讲模拟解释朴素 Cox、BLUP、联合模型三者的 $\alpha$ 差异。
- [ ] 我能解释为什么模型 II 的 $\alpha_2$ 在本样本中不为 0，以及这对敏感性分析意味着什么。

> **下一讲**：[第 7 章　半参数方法：导论与概述](07-semi-parametric-overview.html) —— 从联合模型的全似然转向半参数视角：当缺失机制无法参数化时，逆概率加权与增强 IPW 如何在更弱的假定下识别目标参数。
