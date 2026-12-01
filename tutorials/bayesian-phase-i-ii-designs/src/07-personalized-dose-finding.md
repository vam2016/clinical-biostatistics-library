# 第 7 章　个体化剂量探索

## 学习目标

读完这一讲，你应该能够：

1. 说明为什么在 Ⅰ–Ⅱ 期设计中把患者基线协变量 $Z$ 纳入剂量选择，区分**预后协变量**与**预测性生物标志物**，并解释“个体化剂量探索”与“精准医学”各自指什么。
2. 写出 EffToxCovs 的 Gaussian copula (7.1)、联合概率 (7.2) 与线性项 (7.3)–(7.5)，说清历史治疗主效应 $\mu$、协变量主效应 $\beta$、历史交互 $\xi$、剂量主效应 $f$、剂量–协变量交互 $\gamma$ 的角色。
3. 解释为什么 $\beta$ 用历史数据的信息性先验 $p(\beta,\psi\mid\mathcal H)$，而 $\alpha,\gamma$ 必须用无信息先验；说明 $E(\gamma)=0$、$E(\alpha)$ 的提炼求解与 ESS 校准。
4. 从 $K$ 个代表协变量 $Z^{(j)}$ 和专家界值出发，构造随 $Z$ 变化的 $\underline\pi_E(Z)$ 与 $\overline\pi_T(Z)$：写出 $\zeta_k(Z)=E(\beta_kZ\mid\mathcal H)$，说明线性/二次最小二乘拟合及 $0\le\hat\pi\le1$ 约束。
5. 写出协变量特异的可接受性判据 (7.7)–(7.8)，说明 $\mathcal A_n(Z)$ 为空、单点、多点时的处理，以及可取度 $\phi$ 在可接受集内的作用。
6. 复述设计构造的五个步骤与试验执行的步骤；解释为什么同一试验时点、不同患者可能有不同的最优剂量，以及可接受性会随 $\mathcal D_n$ 变化。
7. 读懂 PR104 试验：274 例历史数据、三个协变量、四个剂量、36 例上限、过平的权衡等值线、17 例后的实际决策，以及 6/41 的简单 Beta 后验。
8. 解释生物标志物场景的三个困难（维数灾难、共线性、无历史数据），并说明 CPLS 为什么用反应变量指导降维。
9. 写出 CPLS 的典型相关目标 (7.9)、SVD 解、$a,b$ 与成分 $c_1=Zw$；说明二分类反应时 CPLS 退化为传统 PLS。
10. 写出有序结局的潜变量模型、随机效应 $\zeta_i$、可识别性问题与 $\tau_{T,i}^2=1$ 的累积 probit (7.10)，以及疗效侧的广义累积 probit $\tau_{E,i}=\exp(\tau x_{[i]})$。
11. 写出似然、先验、可接受性判据 (7.11)–(7.13)、Table 7.4 效用与最优个体化剂量；说明两阶段 BOIN + AR 算法。
12. 解释 Table 7.5 的“90% 目标剂量”规则、PDF 与修改版 EffToxCovs 的比较，以及为什么两个代表模式的数字不能反推 32 个模式的总体平均。

## 先修检查

- **EffTox 的二元结局模型**：第 4 讲用 $\pi_E(x,\theta_E)$、$\pi_T(x,\theta_T)$、logit 链接、FGM copula 和权衡等值线 $C$。本章沿用“边际 + copula + 可接受性门控 + 可取度”的结构，但把协变量 $Z$ 放进每个环节。
- **Gaussian copula**：给定两个边际分布，用二元标准正态相关结构构造联合分布。第 6 讲已用 $\Phi_\psi$ 处理有序结局；本章 (7.1) 是同一个工具在二元结局上的写法。
- **Probit 链接**：$\Phi^{-1}(p)$ 是标准正态分位数；$\Phi$ 是标准正态 cdf。累积 probit 模型把有序结局写成潜变量越过若干切点。
- **贝叶斯后验**：$p(\theta\mid\mathcal D)\propto\mathcal L(\mathcal D\mid\theta)p(\theta)$。本章的“历史数据先验”是把 $\mathcal H$ 的边际后验 $p(\beta,\psi\mid\mathcal H)$ 直接当作试验开始时的先验。
- **最小二乘与矩阵分解**：本章用 LS 拟合 $\zeta_k(Z)\mapsto\underline\pi_E$ 或 $\overline\pi_T$；用 SVD/典型相关提取 CPLS 成分。若对 SVD 生疏，只需记住“把矩阵分解成若干正交方向，最大奇异值方向 capture 最多协方差”。
- **潜变量与随机效应**：$Y^*=\zeta+W\beta+\epsilon$，$\zeta\sim N(0,\sigma^2)$，$\epsilon\sim N(0,\tau^2)$。对 $\zeta$ 积分后 $Y^*$ 的方差是 $\tau^2+\sigma^2$，两个潜变量之间产生相关 $\sigma^2/\sqrt{(\tau_T^2+\sigma^2)(\tau_E^2+\sigma^2)}$。
- **有序结局的累积模型**：$\Pr(Y\le l)=\Phi\{(\gamma_l-\eta)/\tau\}$。若 $\tau$ 随剂量变化，剂量对概率的效应就不再被强制为单调。

如果上述某条不熟，先回到第 4、6 讲对应小节；本章会在用到时给出必要的补充，不另开一章。

---

## 7.0 本章地图：从“给所有人一个剂量”到“给每个人一个剂量”

第 4–6 章的 EffTox/效用设计仍然是“试验结束时推荐一个（或一组）剂量”。它们可以把患者按预后分组做事后分析，但**剂量分配规则本身不使用患者的 $Z$**。本章把 $Z$ 直接放进模型和决策规则：

$$
\boxed{
\text{用历史数据学 } \beta
\;\to\;
\text{用 } Z \text{ 调整边际概率}
\;\to\;
\text{用 } Z \text{ 调整可接受性界}
\;\to\;
\text{为每位患者选剂量}
}
$$

本章分两条路线：

| 节 | 场景 | 核心问题 | 主要工具 |
|---|---|---|---|
| 7.1 | 少量、已确立的预后协变量（年龄、既往治疗、体能状态） | 怎样把 $Z$ 纳入 EffTox？ | 历史数据先验、Gaussian copula、协变量特异界、PR104 |
| 7.2 | 大量、可能高度相关的生物标志物 | 维数太高、没有历史数据时怎么办？ | CPLS 降维、潜变量有序模型、广义 probit、BOIN + AR |

读本章时固定问六个问题：

1. **$Z$ 是什么？** 是年龄、既往治疗次数这类“无论用哪种药都影响结局”的预后变量，还是只对某种药有效的预测性生物标志物？
2. **$Z$ 的信息从哪来？** 有历史数据可以估计 $\beta$ 吗？没有历史数据时，凭什么把生物标志物放进模型？
3. **$Z$ 与剂量有交互吗？** 若真实存在交互而模型漏掉，个体会被系统性地分到错误剂量。
4. **可接受性界怎么随 $Z$ 变？** 是常数、分层常数，还是 $Z$ 的光滑函数？
5. **结局是有序的吗？** 二分会损失什么信息？有序模型的可识别性靠什么约束？
6. **“个体化”如何评价？** 每个生物标志物模式都有自己的目标剂量；正确选中率要在多少个模式上平均？

本章的两个案例差别很大：PR104 是**小 $q$、有历史数据**的 EffToxCovs；7.2 的分子靶向试验是**大 $p$、无历史数据**的 CPLS 设计。读的时候不要把两者的先验策略混在一起。

---

## 7.1 含协变量的 EffTox 设计

### 7.1.1 为什么需要把 $Z$ 放进决策

EffTox 的基本模型只依赖剂量 $x$：

$$
\pi_E(x,\theta_E),\qquad \pi_T(x,\theta_T).
$$

它隐含地假设“同一剂量对所有患者有相同的疗效/毒性概率”。临床上这通常不成立：年龄更大、既往治疗更多、体能状态更差的患者，给定细胞毒性药物后毒性风险更高；某些生物标志物阳性的患者，给定靶向药后疗效概率更高。

原书把 $Z=(Z_1,\dots,Z_q)$ 加进边际：

$$
\pi_E(x,Z,\theta_E),\qquad \pi_T(x,Z,\theta_T).
$$

这一步带来两个不同的目标：

- **个体化剂量探索（personalized dose finding）**：用每位患者的 $Z$ 帮助选择 $x$。
- **精准医学（precision medicine）**：当 $Z$ 包含某个生物标志物时，按标志物状态选剂量。

作者提醒：医生实行个体化医疗已有数千年，现代模型只是把这个过程形式化；不要把“个体化”当成新发明。这是作者观点，不是数学结论。

记试验前 $n$ 位患者的数据为

$$
\mathcal D_n=\{(Y_i,Z_i,x_{[i]}),i=1,\dots,n\},
$$

历史数据为

$$
\mathcal H=\{(Y_i,Z_i,\rho_{[i]}),i=1,\dots,n_H\},
$$

其中 $\rho_1,\dots,\rho_m$ 是历史治疗，$\rho_{[i]}$ 是第 $i$ 位历史患者接受的治疗。试验中的剂量或历史治疗都用不带下标的 $\rho$ 表示。联合结局概率记为

$$
\pi_{a,b}(\rho,Z,\theta)=\Pr(Y_E=a,Y_T=b\mid\rho,Z,\theta),\qquad a,b\in\{0,1\}.
$$

**关键区别**：EffToxCovs 需要一个关于协变量效应参数的信息性先验，这个先验来自对历史数据的初步拟合。没有历史数据，7.1 的方法就不能照搬；这正是 7.2 要换一套工具的原因。

---

### 7.1.2 模型：边际 + Gaussian copula + 历史/试验的线性项

建模策略与 EffTox 相同：先定边际，再用 copula 得到联合分布。Gaussian copula 为

$$
C_\psi(u,v)=\Phi_\psi\{\Phi^{-1}(u),\Phi^{-1}(v)\},\qquad 0\le u,v\le1,
\tag{7.1}
$$

其中 $\Phi_\psi$ 是相关系数为 $\psi$ 的二元标准正态 cdf，$\Phi$ 是单变量标准正态 cdf。对二元结局，

$$
\pi_{0,0}=\Phi_\psi\{\Phi^{-1}(1-\pi_E),\Phi^{-1}(1-\pi_T)\},
\tag{7.2}
$$

其余三个格子由

$$
\pi_{1,0}=1-\pi_E-\pi_{0,0},\qquad
\pi_{0,1}=1-\pi_T-\pi_{0,0},\qquad
\pi_{1,1}=\pi_E+\pi_T+\pi_{0,0}-1
$$

确定。在 probit 链接 $\pi_k=\Phi(\eta_k)$ 下，(7.2) 变成更简单的

$$
\pi_{0,0}=\Phi_\psi(-\eta_E,-\eta_T).
$$

这一步很重要：**copula 只负责把两个边际“粘”起来，不改变边际**。$\psi$ 控制疗效与毒性的关联；$\psi=0$ 时退化为独立。

给定 copula 与链接，模型由线性项 $\eta_E(\rho,Z,\theta)$、$\eta_T(\rho,Z,\theta)$ 的参数形式决定。原书给出的一般形式是

$$
\eta_k(\rho,Z,\theta)
=
\beta_kZ+
\Big\{\sum_{j=1}^{m}(\mu_{k,j}+\xi_{k,j}Z)I_\rho(\rho_j)\Big\}
f_k(x,\alpha_k)+\gamma_kZ\,I_\rho(x),
\tag{7.3}
$$

其中

$$
\beta_kZ=\sum_{r=1}^{q}\beta_{k,r}Z_r,\qquad
\gamma_kZ=\sum_{r=1}^{q}\gamma_{k,r}Z_r,
$$

$I_\rho(\rho')$ 是 $\rho=\rho'$ 的示性变量。各项含义：

| 符号 | 含义 |
|---|---|
| $f_k(x,\alpha_k)$ | 剂量主效应；$k=E,T$ 各自一套 |
| $\mu_{k,j}$ | 历史治疗 $\rho_j$ 的主效应 |
| $\beta_k$ | 协变量 $Z$ 的主效应 |
| $\xi_{k,j}$ | $Z$ 与历史治疗 $\rho_j$ 的交互 |
| $\gamma_k$ | 剂量 $x$ 与 $Z$ 的交互 |

对历史数据，(7.3) 化为

$$
\eta_k(\rho_j,Z,\theta)=\mu_{k,j}+\beta_kZ+\xi_{k,j}Z,
\tag{7.4}
$$

对试验期间的数据，(7.3) 化为

$$
\eta_k(x,Z,\theta)=f_k(x,\alpha_k)+\beta_kZ+x\,\gamma_kZ.
\tag{7.5}
$$

**关键假设**：在给定线性项的函数形式下，试验中的协变量主效应 $\beta=(\beta_E,\beta_T)$ 与历史效应相同。这把“$Z$ 是预后性的”形式化了：已知 $Z$ 与任何治疗下的 $Y$ 都相关。若这个假设不成立（例如历史治疗与试验药物的机制完全不同），历史先验就会把 $\beta$ 拉向错误的方向。

参数向量为

$$
\theta=(\mu,\beta,\xi,\psi,\alpha,\gamma),
$$

其中 $\mu=(\mu_E,\mu_T)$，$\alpha=(\alpha_E,\alpha_T)$，$\gamma=(\gamma_E,\gamma_T)$，$\xi=(\xi_{E,1},\xi_{T,1},\dots)$。注意 $\psi$ 也在参数里：copula 相关也需要先验。

**为什么要交互项**：如果真实存在“$Z$ 与 $x$ 的交互”而模型只放主效应，那么同一个 $Z$ 在不同剂量下的相对优劣会被错误地估计。原书明确说，模拟显示漏掉交互时方法可能表现很差。这是本章最值得记住的建模教训之一。

---

### 7.1.3 先验：历史数据借力，试验药物参数保持无信息

先验的构造分两步。

**第一步：拟合历史数据。** 对 $\mathcal H$ 拟合模型，得到后验

$$
p(\mu,\beta,\xi,\psi\mid\mathcal H).
$$

就剂量探索而言，历史治疗主效应 $\mu$ 和协变量交互 $\xi$ 是滋扰参数；重要的是边际后验

$$
p(\beta,\psi\mid\mathcal H)=\int p(\mu,\beta,\xi,\psi\mid\mathcal H)\,d\mu\,d\xi.
$$

它在试验开始时被用作 $(\beta,\psi)$ 上的先验。

**第二步：试验药物参数。** $\alpha$ 和 $\gamma$ 刻画的是**试验药物**的效应，不能从历史数据借信息，因此它们的先验必须是无信息的：

- 设 $E(\gamma)=\mathbf 0$；
- 在选定的 $x_j$ 与 $Z^*$ 处提炼 $\pi_E(x_j,Z^*,\theta)$、$\pi_T(x_j,Z^*,\theta)$ 的均值，解出 $E(\alpha)$；
- 若提炼的均值个数大于 $\dim(\alpha)$，用伪抽样或最小二乘求解；
- 设 $\alpha$ 的所有元素方差为 $\tilde\sigma_\alpha^2$，$\gamma$ 的所有元素方差为 $\tilde\sigma_\gamma^2$，用 ESS 与 beta 矩匹配校准，使 $p(\alpha,\gamma)$ 为无信息。

这个分工的道理很简单：**历史数据能告诉你“什么样的病人更脆弱”，但不能告诉你“这个新药有多强”**。把 $\alpha,\gamma$ 也建成信息性先验，等于让历史治疗的经验污染新药的剂量–反应估计。

试验期间的似然是

$$
\mathcal L(\mathcal D_n\mid\theta)
=
\prod_{i=1}^{n}\prod_{a=0}^{1}\prod_{b=0}^{1}
\{\pi_{a,b}(x_{[i]},Z_i,\theta)\}^{\mathbf 1\{Y_i=(a,b)\}},
$$

后验为

$$
p(\alpha,\gamma,\beta,\psi\mid\mathcal H\cup\mathcal D_n)
\propto
\mathcal L(\mathcal D_n\mid\theta)\,p(\alpha,\gamma)\,p(\beta,\psi\mid\mathcal H).
\tag{7.6}
$$

注意先验里的 $\mathcal H$ 与似然里的 $\mathcal D_n$ 是分开的：历史数据只进入 $(\beta,\psi)$ 的先验，不进入当前试验的似然乘积。

---

### 7.1.4 协变量特异的可接受性界

EffTox 的可接受性标准是常数界：$\Pr\{\pi_E(x,\theta)>\underline\pi_E\mid\mathcal D_n\}>p_E$ 且 $\Pr\{\pi_T(x,\theta)<\overline\pi_T\mid\mathcal D_n\}>p_T$。本章把上下界变成 $Z$ 的函数。

构造分四步。

**第一步：选代表协变量。** 指定一组在 $Z$ 取值域上分布很广的代表向量

$$
\{Z^{(1)},\dots,Z^{(K)}\}.
$$

一般要求 $K>q$，但 $K$ 不能太大，否则专家提炼不现实。

**第二步：提炼界值。** 对每个 $Z^{(j)}$，请医生给出该患者可容许的**最小疗效概率** $\underline\pi_E^{(j)}$ 和**最大毒性概率** $\overline\pi_T^{(j)}$。一共 $2K$ 个界值。

**第三步：把界值变成 $Z$ 的光滑函数。** 记

$$
\zeta_k(Z)=E(\beta_kZ\mid\mathcal H),
$$

即在历史数据下 $Z$ 在线性项 $\eta_k$ 实值域上的后验均值效应。把 $K$ 对

$$
(\zeta_E(Z^{(1)}),\underline\pi_E^{(1)}),\dots,(\zeta_E(Z^{(K)}),\underline\pi_E^{(K)})
$$

当成一个回归数据集，用 $\zeta_E$ 为预测子、$\underline\pi_E$ 为结局，做最小二乘拟合。函数可以是线性的

$$
\underline\pi_E(\zeta_E)=a+b\zeta_E,
$$

或二次的

$$
\underline\pi_E(\zeta_E)=a+b\zeta_E+c\zeta_E^2.
$$

只要在考虑的 $\zeta_E$ 范围内满足 $0\le\hat\pi_E(\zeta_E)\le1$ 即可。拟合后定义

$$
\underline\pi_E(Z)=\hat\pi_E\{\zeta_E(Z)\}.
$$

毒性上界完全类似：对 $(\zeta_T(Z^{(j)}),\overline\pi_T^{(j)})$ 拟合 $\hat\pi_T(\zeta_T)$，定义

$$
\overline\pi_T(Z)=\hat\pi_T\{\zeta_T(Z)\}.
$$

**为什么要用 $\zeta$ 而不是直接用 $Z$**：$\zeta$ 已经把历史数据的后验均值效应压缩成一个标量，医生只需要在“预后好/差”的连续刻度上给界值；模型再用 LS 把离散的专家点连成光滑函数。这样界值既随 $Z$ 变化，又不必为每个 $Z$ 单独提炼。

**图 7.1 的读法**：左图是疗效下界，横轴是 $\zeta_E(Z)$，纵轴是专家允许的最小 $\pi_E$；右图是毒性上界，横轴 $\zeta_T(Z)$，纵轴是允许的最大 $\pi_T$。方块代表预后好的患者，菱形代表预后差的患者。曲线是 LS 拟合。原图只画点与拟合线，没有给数值表；教程图 7.1 的坐标是按原图目测重画的（±.01），不能当作原书数据表引用。

```html
<div class="viz" data-viz id="viz-07-bounds">
  <div class="viz-head">
    <p class="viz-title">图 7.1（教程重画原书 Figure 7.1）　协变量相关的剂量可接受性界</p>
    <p class="viz-sub">左：疗效下界 $\underline\pi_E(Z)=\hat\pi_E\{\zeta_E(Z)\}$；右：毒性上界 $\overline\pi_T(Z)=\hat\pi_T\{\zeta_T(Z)\}$。点为原图目测重画的 $K=4$ 个代表协变量（±.01），曲线为最小二乘拟合；可切换线性/二次，观察末端界的差别。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:240px">
        <label>拟合函数</label>
        <div style="display:flex;gap:8px;margin-top:5px">
          <button class="btn on" data-fit-07="quad">二次</button>
          <button class="btn" data-fit-07="lin">线性</button>
        </div>
      </div>
      <div class="ctl" style="min-width:260px">
        <label>高亮患者</label>
        <div style="display:flex;gap:8px;margin-top:5px">
          <button class="btn on" data-pt-07="good">预后好（方块）</button>
          <button class="btn" data-pt-07="poor">预后差（菱形）</button>
        </div>
      </div>
    </div>
    <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:14px">
      <div id="fig-07-bounds-e" class="chart-scroll"></div>
      <div id="fig-07-bounds-t" class="chart-scroll"></div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-07-bounds"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>疗效下界</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>毒性上界</span>
      <span class="item">◆ 预后差　■ 预后好　● 其他代表点</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var hostE = document.getElementById("fig-07-bounds-e");
    var hostT = document.getElementById("fig-07-bounds-t");
    if (!hostE || !hostT || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-07-bounds");
    var fitMode = "quad", ptMode = "good";
    var ptsE = [
      [-1.40, .06, "d"], [-1.00, .12, "c"], [-.35, .26, "c"], [.02, .40, "s"]
    ];
    var ptsT = [
      [-.85, .27, "s"], [-.60, .36, "c"], [-.20, .48, "c"], [.02, .59, "d"]
    ];
    var sym = { d: "◆", c: "●", s: "■" };

    function fit(pts, mode) {
      var n = pts.length, sx = 0, sy = 0, sxx = 0, sxy = 0;
      var sxxx = 0, sxxxx = 0, sxxy = 0;
      for (var i = 0; i < n; i++) {
        var x = pts[i][0], y = pts[i][1];
        sx += x; sy += y; sxx += x * x; sxy += x * y;
        sxxx += x * x * x; sxxxx += x * x * x * x; sxxy += x * x * y;
      }
      if (mode === "lin") {
        var den = n * sxx - sx * sx;
        var b = (n * sxy - sx * sy) / den;
        var a = (sy - b * sx) / n;
        return [a, b];
      }
      // 3x3 normal equations for a + b x + c x^2
      var A = [[n, sx, sxx], [sx, sxx, sxxx], [sxx, sxxx, sxxxx]];
      var B = [sy, sxy, sxxy];
      function det3(m) {
        return m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
             - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
             + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
      }
      var D = det3(A);
      var c0 = [];
      for (var j = 0; j < 3; j++) {
        var M = A.map(function (r) { return r.slice(); });
        for (var i2 = 0; i2 < 3; i2++) M[i2][j] = B[i2];
        c0.push(det3(M) / D);
      }
      return c0;
    }
    function evalFit(co, x) {
      return co.length === 2 ? co[0] + co[1] * x : co[0] + co[1] * x + co[2] * x * x;
    }
    function drawPanel(host, pts, co, xLabel, yLabel, patient, selShape) {
      var chart = new Chart(host, {
        height: 320,
        xDomain: [-1.5, .1], yDomain: [0, 1],
        xTicks: 5, yTicks: 5,
        xLabel: xLabel, yLabel: yLabel,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      }).setScales([-1.5, .1], [0, 1]).axes();
      var curve = [];
      for (var i = 0; i <= 120; i++) {
        var x = -1.5 + (1.6 * i) / 120;
        curve.push([x, evalFit(co, x)]);
      }
      var col = yLabel.indexOf("下界") >= 0 ? "var(--series-1)" : "var(--series-2)";
      chart.line(curve, { color: col, width: 2.4 });
      for (var j = 0; j < pts.length; j++) {
        var isSel = pts[j][2] === selShape;
        chart.text(chart.x(pts[j][0]), chart.y(pts[j][1]), sym[pts[j][2]], {
          anchor: "middle", size: 15,
          color: isSel ? "var(--series-3)" : "var(--ink-2)",
          weight: isSel ? 700 : 400
        });
      }
      return chart;
    }

    function draw() {
      var coE = fit(ptsE, fitMode), coT = fit(ptsT, fitMode);
      var selE = ptMode === "good" ? "s" : "d";
      var selT = ptMode === "good" ? "s" : "d";
      drawPanel(hostE, ptsE, coE, "历史估计 ζ_E(Z)", "π_E 下界", ptMode, selE);
      drawPanel(hostT, ptsT, coT, "历史估计 ζ_T(Z)", "π_T 上界", ptMode, selT);
      var ze = ptMode === "good" ? .02 : -1.40;
      var zt = ptMode === "good" ? -.85 : .02;
      var pe = evalFit(coE, ze), pt = evalFit(coT, zt);
      var name = ptMode === "good" ? "预后好患者（ζ_E=.02，ζ_T=-.85）" : "预后差患者（ζ_E=-1.40，ζ_T=.02）";
      var who = ptMode === "good" ? "方块" : "菱形";
      out.innerHTML =
        "<strong>" + name + "</strong>（" + who + "）：" +
        "$\\hat\\pi_E=" + pe.toFixed(3) + "$（疗效下界），" +
        "$\\hat\\pi_T=" + pt.toFixed(3) + "$（毒性上界）。<br>" +
        "当前为<strong>" + (fitMode === "quad" ? "二次" : "线性") + "</strong>拟合；" +
        "线性拟合在预后端会更“平”，二次拟合能弯过专家点。" +
        "<br><span class='muted'>原图 K=4、只画点与曲线；本图坐标为按原图目测重画（±.01）。" +
        "Table 7.1 的四个代表谱给出的疗效界是 .10/.05/.40/.25，毒性界是 .48/.57/.29/.36；" +
        "本演示的拟合值只用于说明构造方法，不是 PR104 的精确拟合结果。</span>";
    }
    var fitBtns = hostE.parentNode.parentNode.parentNode.querySelectorAll("[data-fit-07]");
    Array.prototype.forEach.call(fitBtns, function (b) {
      b.addEventListener("click", function () {
        fitMode = b.getAttribute("data-fit-07");
        Array.prototype.forEach.call(fitBtns, function (x) { x.classList.remove("on"); });
        b.classList.add("on");
        draw();
      });
    });
    var ptBtns = hostE.parentNode.parentNode.parentNode.querySelectorAll("[data-pt-07]");
    Array.prototype.forEach.call(ptBtns, function (b) {
      b.addEventListener("click", function () {
        ptMode = b.getAttribute("data-pt-07");
        Array.prototype.forEach.call(ptBtns, function (x) { x.classList.remove("on"); });
        b.classList.add("on");
        draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**边界函数的作用**：它们把“医生能接受的最差疗效/最高毒性”变成 $Z$ 的函数。对预后差的患者，$\underline\pi_E(Z)$ 更低、$\overline\pi_T(Z)$ 更高——不是降低标准，而是承认该类患者的基线风险/获益不同。这个“随 $Z$ 变”的界，正是 PR104 后来判定“所有剂量对所有 $Z$ 都不可接受”的直接依据。

---

### 7.1.5 设计与执行步骤

**构造设计的五步**（原书 Steps 1–5）：

1. **分析历史数据**，计算边际后验 $p(\beta,\psi\mid\mathcal H)$，把它作为 $(\beta,\psi)$ 的信息性先验。
2. **提炼先验均值**：在选定的 $x_j$ 与 $Z^*$ 处提炼 $\pi_E$、$\pi_T$ 的均值，用 LS 或伪抽样解 $E(\alpha)$；设 $E(\gamma)=\mathbf 0$；用 ESS 与 beta 矩匹配解先验方差，使 $p(\alpha,\gamma)$ 无信息。
3. **确定设计要素**：要研究的剂量、最大样本量 $N$、代表协变量集 $\{Z^{(1)},\dots,Z^{(K)}\}$；用它们计算 (7.7)–(7.8) 的可接受性界。
4. **确定权衡等值线 $C$ 与可取度函数 $\phi(\pi)$**。
5. **模拟试验**，按需调整参数，直到运行特性（OCs）满意。

**试验执行步骤**：

1. 新患者（协变量 $Z$）入组时，基于当前后验计算 $\mathcal A_n(Z)$。
   - 1.1 若 $\mathcal A_n(Z)$ 为空：不按方案治疗该患者。
   - 1.2 若 $\mathcal A_n(Z)$ 至少含一个剂量：用其中使 $\phi(\mu_{E,x,n}(Z),\mu_{T,x,n}(Z))$ 最大的剂量 $x$ 治疗。
2. 若对**所有**代表向量 $Z^{(j)}$，$\mathcal A_n(Z^{(j)})$ 都为空，停止试验，宣布新药对任何患者、任何剂量都不可接受。
3. 若未提前停止，用最终数据 $\mathcal D_N$ 和最终后验 $p(\theta\mid\mathcal H\cup\mathcal D_N)$ 为未来患者选择 $Z$ 特异的剂量。

**三个容易忽略的点**：

- **空集不是“给最低剂量”**。空集意味着该患者没有可接受剂量，应转方案外治疗。把空集当最低剂量是严重错误。
- **单点不是“默认最低剂量”**，而是“只有一个可接受剂量，就给这个”。
- **多点才需要 $\phi$**。可接受性门控与可取度最大化是两个步骤：先筛掉不安全的剂量，再在安全集里选最优。

**同一时点、不同患者可以有不同最优剂量**。这是个体化设计与传统设计的根本区别。并且，由于 (7.7)–(7.8) 依赖 $Z$、$x$、$\mathcal D_n$，某个剂量对某患者“今天不可接受、明天可接受”是完全可能的；可接受性不是患者的固定属性，而是**数据加协变量加剂量的联合判断**。

---

### 7.1.6 PR104 试验：一个真实的 EffToxCovs 案例

PR104 是缺氧激活前药，试验对象为难治或复发急性髓系白血病（AML）或急性淋巴细胞白血病（ALL）患者（Konopleva et al., 2015）。设计研究四个剂量：**1.1、1.5、1.2、3.0 grams/m²**（原书 p.135 这样印；p.137 又写 {1.1, 1.6, 1.2, 3.0} mg/m²；Table 7.2 用 1.6。单位与 1.5/1.6 的差异是原书内部不一致，教程按 **mg/m²** 与 **1.6** 处理，详见 7.7 问题记录）。

- **疗效**：第 42 天前的完全缓解（CR）或 CRp（不要求血小板恢复的完全缓解）。
- **毒性**：治疗方案相关死亡，或开始治疗后 42 天内任何 3 级/4 级非血液学毒性。
- **历史数据**：274 名满足入选标准的患者；比较多个模型与协变量组合，用 BIC（Schwarz, 1978）选模型，最终采用 **probit 链接的 Gaussian copula + 三个协变量**。
- **协变量**：
  $$
  Z=(Z_1,Z_2,Z_3)=([CRD\ge52],\,[SALV=2],\,(Age-56)/100),
  $$
  其中 CRD 是入组前首次完全缓解持续时间，SALV 是既往挽救治疗次数。$[CRD\ge52]$ 是有利病史（首次 CR 至少 52 周），$[SALV=2]$ 是不利病史（2 次而非 1 次挽救治疗）。
- **线性项**（原书 p.135）：
  $$
  \eta_E(Z,\beta_E)=\beta_{E,0}+\beta_{E,1}[CRD\ge52]+\beta_{T,2}[SALV=2],
  $$
  $$
  \eta_T(Z,\beta_T)=\beta_{T,0}+\beta_{T,1}[CRD\ge52]+\beta_{T,2}(Age-56)/100.
  $$
  第一式右边的 $\beta_{T,2}$ 应为 $\beta_{E,2}$（原书笔误；教程按 $\beta_{E,2}$ 理解，见 7.7 问题记录）。

**Table 7.1** 汇总了历史数据拟合得到的后验均值/标准差，以及协变量特异的可接受性界。

<table>
<caption>Table 7.1（原书）：274 例历史数据拟合的后验值与可接受性界</caption>
<thead>
<tr><th rowspan="2">CRD≥52</th><th rowspan="2">SALV</th><th rowspan="2">Age</th><th colspan="2">疗效</th></tr>
<tr><th>$\pi_E(Z,\beta_E)$ 均值 (sd)</th><th>$\underline\pi_E(Z)$</th></tr>
</thead>
<tbody>
<tr><td>No</td><td>1</td><td>–</td><td>0.16 (0.03)</td><td>0.10</td></tr>
<tr><td>No</td><td>2</td><td>–</td><td>0.09 (0.04)</td><td>0.05</td></tr>
<tr><td>Yes</td><td>1</td><td>–</td><td>0.54 (0.07)</td><td>0.40</td></tr>
<tr><td>Yes</td><td>2</td><td>–</td><td>0.39 (0.12)</td><td>0.25</td></tr>
</tbody>
<thead>
<tr><th>CRD≥52</th><th>SALV</th><th>Age</th><th>$\pi_T(Z,\beta_T)$ 均值 (sd)</th><th>$\overline\pi_T(Z)$</th></tr>
</thead>
<tbody>
<tr><td>No</td><td>–</td><td>48</td><td>0.42 (0.03)</td><td>0.48</td></tr>
<tr><td>No</td><td>–</td><td>67</td><td>0.49 (0.04)</td><td>0.57</td></tr>
<tr><td>Yes</td><td>–</td><td>48</td><td>0.23 (0.03)</td><td>0.29</td></tr>
<tr><td>Yes</td><td>–</td><td>67</td><td>0.28 (0.04)</td><td>0.36</td></tr>
</tbody>
</table>

**Table 7.1 的读法**：

- 疗效随 $[CRD\ge52]$ 增大（.16→.54，.09→.39），随 $[SALV=2]$ 减小（.16→.09，.54→.39）。
- 毒性随年龄增大（.42→.49，.23→.28），随 $[CRD\ge52]$ 减小（.42→.23，.49→.28）。
- 所有下界都低于对应的均值，所有上界都高于对应的均值——这是“允许范围”的自然方向。
- 这些界不是常数，而是随 $Z$ 变的四个代表值；图 7.1 把它们连成光滑函数。

**设计参数**：最多 36 例；权衡等值线基于三组概率对

$$
(\pi_E,\pi_T)=(.50,.28),\quad(.25,0),\quad(1,.55),
$$

剂量可接受性概率界值 $p_E=p_T=.90$。原书自己指出：得到的权衡等值线**过于平缓**，本可轻松把 $(1,.55)$ 改成 $(1,.75)$ 修正。这是一个很好的“设计参数没选好”的教训：等值线太平时，可接受集在疗效方向上的门槛过低，会把“高毒性但高疗效”的剂量放进来。

**Table 7.2** 是假想的最终推荐剂量（不是实际试验结果）。

<table>
<caption>Table 7.2（原书）：PR104 假想的最终协变量特异推荐剂量</caption>
<thead>
<tr><th>Age</th><th>CRD&lt;52, SALV=2</th><th>CRD&lt;52, SALV=1</th><th>CRD≥52, SALV=2</th><th>CRD≥52, SALV=1</th></tr>
</thead>
<tbody>
<tr><td>18–33</td><td>1.6</td><td>2.2</td><td>3.0</td><td>3.0</td></tr>
<tr><td>34–42</td><td>1.6</td><td>2.2</td><td>2.2</td><td>3.0</td></tr>
<tr><td>43–58</td><td>1.6</td><td>2.2</td><td>2.2</td><td>2.2</td></tr>
<tr><td>59–66</td><td>1.1</td><td>1.6</td><td>1.6</td><td>2.2</td></tr>
<tr><td>&gt;66</td><td>None</td><td>1.1</td><td>1.6</td><td>1.6</td></tr>
</tbody>
</table>

**Table 7.3** 是设计在试验前 17 例做出的期中决策。

<table>
<caption>Table 7.3（原书）：设计在 PR104 试验中的期中决策</caption>
<thead>
<tr><th colspan="4">n=8 后，全部（无疗效、无毒性）</th></tr>
<tr><th>CRD≥52</th><th>SALV=2</th><th>Age</th><th>Dose/Decision</th></tr>
</thead>
<tbody>
<tr><td>No</td><td>No</td><td>&lt;82</td><td>3.0</td></tr>
<tr><td>No</td><td>No</td><td>≥82</td><td>2.2</td></tr>
<tr><td>No</td><td>Yes</td><td>&lt;42</td><td>3.0</td></tr>
<tr><td>No</td><td>Yes</td><td>≥42</td><td>2.2</td></tr>
<tr><td>Yes</td><td>No</td><td>All</td><td>3.0</td></tr>
<tr><td>Yes</td><td>Yes</td><td>All</td><td>3.0</td></tr>
</tbody>
<thead>
<tr><th colspan="4">n=17 后，15 例（无疗效、无毒性）+ 2 例（无疗效、有毒性）</th></tr>
<tr><th>CRD≥52</th><th>SALV=2</th><th>Age</th><th>Dose/Decision</th></tr>
</thead>
<tbody>
<tr><td>No</td><td>No</td><td>All</td><td>None</td></tr>
<tr><td>No</td><td>Yes</td><td>All</td><td>None</td></tr>
<tr><td>Yes</td><td>No</td><td>All</td><td>None</td></tr>
<tr><td>Yes</td><td>Yes</td><td>All</td><td>None</td></tr>
</tbody>
</table>

**实际进程与假想完全不同**。EffToxCovs 只用于试验最初入组的 17 例。在 {1.1, 1.6, 1.2, 3.0} mg/m² 上治疗并评估后：

- 0 例出现疗效事件（CR 或 CRp）；
- 2 例出现毒性；
- 设计认为 1.2、1.6、2.2、3.0 这四个剂量对**任何患者**都不可接受。

原因是：即使最高剂量对任何 $Z$ 也无疗效。注意“权衡等值线不够陡”并没有在这次决策中起作用；剂量不可接受是基于研究者给定的**协变量特异剂量可接受性界**（(7.7) 的疗效门控），不是基于等值线。

随后 EffToxCovs 被弃用；方案经 IRB 批准修订，加入更高剂量 4.0 mg/m²，又有 33 例患者在 3.0 或 4.0 下治疗。在这两个剂量下治疗的总共 41 例中，6 例（14.6%）达到 CR 或 CRp。

用最简单的模型（忽略 $Z$，如试验大部分时间所做）和非信息先验

$$
\pi=\Pr(\text{CR 或 CRp at dose 3.0 or 4.0})\sim\mathrm{Beta}(.50,.50),
$$

则 $\pi$ 的后验均值为 .16，95% 可信区间为 0.06–0.28，且

$$
\Pr(\pi>.20\mid 6/41)=.20.
$$

**这个后验说明什么**：6/41 的观察率是 14.6%；后验均值 .16 与观察率接近；95% 区间跨过 .20，所以“真实缓解率大于 20%”的后验概率只有 .20。换句话说，即使继续治疗，也不能声称该药对 3.0/4.0 剂量有超过 20% 的缓解率。这与“0/17 时设计判定无效”是两件事：0/17 是设计在**当时数据**下的可接受性判断，不是“真实疗效为零”的证明。

```html
<div class="viz" data-viz id="viz-07-posterior">
  <div class="viz-head">
    <p class="viz-title">图 7.2（教程重画原书 Figure 7.2）　四个协变量谱的后验密度</p>
    <p class="viz-sub">按 Table 7.1 的均值与标准差做 Beta 矩匹配，画出 $p(\pi_E\mid\mathcal H)$ 与 $p(\pi_T\mid\mathcal H)$。曲线是矩匹配近似，不是从原图数字化；拖动阈值，观察尾部概率。原图纵轴是密度（0–15）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:240px">
        <label for="thr-07">阈值 $\pi^*$：<output id="thr-07-out">0.30</output></label>
        <input type="range" id="thr-07" min="0.05" max="0.80" step="0.01" value="0.30">
      </div>
      <div class="ctl" style="min-width:300px">
        <label>疗效组（按 CRD 与 SALV）</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-eff-07="0">CRD&lt;52, S1</button>
          <button class="btn" data-eff-07="1">CRD&lt;52, S2</button>
          <button class="btn" data-eff-07="2">CRD≥52, S1</button>
          <button class="btn" data-eff-07="3">CRD≥52, S2</button>
        </div>
      </div>
      <div class="ctl" style="min-width:300px">
        <label>毒性组（按 CRD 与年龄）</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-tox-07="0">CRD&lt;52, 48</button>
          <button class="btn" data-tox-07="1">CRD&lt;52, 67</button>
          <button class="btn" data-tox-07="2">CRD≥52, 48</button>
          <button class="btn" data-tox-07="3">CRD≥52, 67</button>
        </div>
      </div>
    </div>
    <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:14px">
      <div id="fig-07-post-e" class="chart-scroll"></div>
      <div id="fig-07-post-t" class="chart-scroll"></div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-07-posterior"></div>
    <div class="viz-legend">
      <span class="item" style="color:var(--series-1)">━ 组 1</span>
      <span class="item" style="color:var(--series-2)">━ 组 2</span>
      <span class="item" style="color:var(--series-3)">━ 组 3</span>
      <span class="item" style="color:var(--series-4)">━ 组 4</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>阈值虚线</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var hostE = document.getElementById("fig-07-post-e");
    var hostT = document.getElementById("fig-07-post-t");
    if (!hostE || !hostT || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-07-posterior");
    var thr = document.getElementById("thr-07");
    var thrOut = document.getElementById("thr-07-out");
    var effIdx = 0, toxIdx = 0;
    var eff = [
      { name: "CRD<52, Salv1", m: .16, s: .03 },
      { name: "CRD<52, Salv2", m: .09, s: .04 },
      { name: "CRD≥52, Salv1", m: .54, s: .07 },
      { name: "CRD≥52, Salv2", m: .39, s: .12 }
    ];
    var tox = [
      { name: "CRD<52, Age48", m: .42, s: .03 },
      { name: "CRD<52, Age67", m: .49, s: .04 },
      { name: "CRD≥52, Age48", m: .23, s: .03 },
      { name: "CRD≥52, Age67", m: .28, s: .04 }
    ];
    var dashes = ["none", "7 3", "2 3", "7 3 2 3"];
    var cols = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];

    function gammaln(x) {
      var cof = [76.18009172947146, -86.50532032941677, 24.01409824083091,
                 -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
      var y = x, tmp = x + 5.5;
      tmp -= (x + .5) * Math.log(tmp);
      var ser = 1.000000000190015;
      for (var j = 0; j < 6; j++) { y += 1; ser += cof[j] / y; }
      return -tmp + Math.log(2.5066282746310005 * ser / x);
    }
    function betaPdf(x, a, b) {
      if (x <= 0 || x >= 1) return 0;
      return Math.exp(gammaln(a + b) - gammaln(a) - gammaln(b)
        + (a - 1) * Math.log(x) + (b - 1) * Math.log(1 - x));
    }
    function momentBeta(m, s) {
      var n = m * (1 - m) / (s * s) - 1;
      return { a: m * n, b: (1 - m) * n, n: n };
    }
    function betacf(a, b, x) {
      var MAXIT = 100, EPS = 3e-7, FPMIN = 1e-30;
      var qab = a + b, qap = a + 1, qam = a - 1;
      var c = 1, d = 1 - qab * x / qap;
      if (Math.abs(d) < FPMIN) d = FPMIN;
      d = 1 / d;
      var h = d;
      for (var m = 1; m <= MAXIT; m++) {
        var m2 = 2 * m;
        var aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
        c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
        d = 1 / d; h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
        c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
        d = 1 / d;
        var del = d * c; h *= del;
        if (Math.abs(del - 1) < EPS) break;
      }
      return h;
    }
    function betai(a, b, x) {
      if (x <= 0) return 0;
      if (x >= 1) return 1;
      var bt = Math.exp(gammaln(a + b) - gammaln(a) - gammaln(b)
        + a * Math.log(x) + b * Math.log(1 - x));
      if (x < (a + 1) / (a + b + 2)) return bt * betacf(a, b, x) / a;
      return 1 - bt * betacf(b, a, 1 - x) / b;
    }

    function drawPanel(host, groups, sel, xLabel) {
      var chart = new Chart(host, {
        height: 300,
        xDomain: [0, 1], yDomain: [0, 15],
        xTicks: 6, yTicks: 5,
        xLabel: xLabel, yLabel: "后验密度",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(0); }
      }).setScales([0, 1], [0, 15]).axes();
      for (var g = 0; g < groups.length; g++) {
        var p = momentBeta(groups[g].m, groups[g].s);
        var pts = [];
        for (var i = 0; i <= 160; i++) {
          var x = .003 + (0.994 * i) / 160;
          pts.push([x, betaPdf(x, p.a, p.b)]);
        }
        chart.line(pts, {
          color: cols[g], width: g === sel ? 2.8 : 1.3,
          opacity: g === sel ? 1 : .45, dash: dashes[g]
        });
      }
      chart.vline(+thr.value, {
        color: "var(--line-strong)", dash: "3 3",
        label: "π*=" + (+thr.value).toFixed(2)
      });
    }
    function draw() {
      thrOut.textContent = (+thr.value).toFixed(2);
      drawPanel(hostE, eff, effIdx, "π_E");
      drawPanel(hostT, tox, toxIdx, "π_T");
      var pe = momentBeta(eff[effIdx].m, eff[effIdx].s);
      var pt = momentBeta(tox[toxIdx].m, tox[toxIdx].s);
      var t = +thr.value;
      var upE = 1 - betai(pe.a, pe.b, t);
      var loT = betai(pt.a, pt.b, t);
      out.innerHTML =
        "<strong>疗效：" + eff[effIdx].name + "</strong>，" +
        "Beta(" + pe.a.toFixed(1) + "," + pe.b.toFixed(1) + ")，" +
        "均值 " + eff[effIdx].m.toFixed(2) + "、sd " + eff[effIdx].s.toFixed(2) +
        "，$\\Pr(\\pi_E>" + t.toFixed(2) + ")=" + upE.toFixed(3) + "$。<br>" +
        "<strong>毒性：" + tox[toxIdx].name + "</strong>，" +
        "Beta(" + pt.a.toFixed(1) + "," + pt.b.toFixed(1) + ")，" +
        "均值 " + tox[toxIdx].m.toFixed(2) + "、sd " + tox[toxIdx].s.toFixed(2) +
        "，$\\Pr(\\pi_T<" + t.toFixed(2) + ")=" + loT.toFixed(3) + "$。<br>" +
        "<span class='muted'>Beta 参数由 Table 7.1 的均值/标准差矩匹配得到；" +
        "峰值密度与 Figure 7.2 的目测高度接近（约 13、11、5.6、3.2），" +
        "但原图没有给数值表，不能声称逐点复现。</span>";
    }
    thr.addEventListener("input", draw);
    var effBtns = hostE.parentNode.parentNode.parentNode.querySelectorAll("[data-eff-07]");
    Array.prototype.forEach.call(effBtns, function (b) {
      b.addEventListener("click", function () {
        effIdx = +b.getAttribute("data-eff-07");
        Array.prototype.forEach.call(effBtns, function (x) { x.classList.remove("on"); });
        b.classList.add("on");
        draw();
      });
    });
    var toxBtns = hostT.parentNode.parentNode.parentNode.querySelectorAll("[data-tox-07]");
    Array.prototype.forEach.call(toxBtns, function (b) {
      b.addEventListener("click", function () {
        toxIdx = +b.getAttribute("data-tox-07");
        Array.prototype.forEach.call(toxBtns, function (x) { x.classList.remove("on"); });
        b.classList.add("on");
        draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**图 7.2 的读法**：

- 疗效：CRD<52、SALV=1 的密度在 .16 附近；CRD<52、SALV=2 的在 .09 附近；CRD≥52、SALV=1 的在 .54 附近；CRD≥52、SALV=2 的在 .39 附近，且更宽（sd .12）。
- 毒性：CRD<52、Age48 在 .42；CRD<52、Age67 在 .49；CRD≥52、Age48 在 .23；CRD≥52、Age67 在 .28。
- 这些趋势与 Table 7.1 的均值完全一致。密度形状是矩匹配的 Beta 近似，不是原图逐点数字化。

**PR104 的决策地图**可以用下面这张交互表练习：给定 CRD、SALV、年龄，查 Table 7.2 的假想推荐剂量；切换 `n=8` / `n=17` 看 Table 7.3 的期中决策。

```html
<div class="viz" data-viz id="viz-07-pr104">
  <div class="viz-head">
    <p class="viz-title">图 7.3（教程重画 Table 7.2 与 7.3）　PR104 的协变量特异决策</p>
    <p class="viz-sub">按 Table 7.2 的年龄分段与 CRD/SALV 查假想最终剂量；切换到 n=8、n=17 看 Table 7.3 的期中决策。None 表示没有可接受剂量，应方案外治疗。数值来自原书表格，交互逻辑是教程补充。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:220px">
        <label>CRD≥52 周</label>
        <div style="display:flex;gap:8px;margin-top:5px">
          <button class="btn on" data-crd-07="0">No</button>
          <button class="btn" data-crd-07="1">Yes</button>
        </div>
      </div>
      <div class="ctl" style="min-width:220px">
        <label>既往挽救治疗 SALV=2</label>
        <div style="display:flex;gap:8px;margin-top:5px">
          <button class="btn on" data-salv-07="0">No（1 次）</button>
          <button class="btn" data-salv-07="1">Yes（2 次）</button>
        </div>
      </div>
      <div class="ctl" style="min-width:240px">
        <label for="age-07">年龄：<output id="age-07-out">55</output> 岁</label>
        <input type="range" id="age-07" min="18" max="85" step="1" value="55">
      </div>
      <div class="ctl" style="min-width:280px">
        <label>决策时点</label>
        <div style="display:flex;gap:8px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-mode-07="final">最终推荐（Table 7.2）</button>
          <button class="btn" data-mode-07="n8">n=8（Table 7.3）</button>
          <button class="btn" data-mode-07="n17">n=17（Table 7.3）</button>
        </div>
      </div>
    </div>
    <div class="table-wrap">
      <table id="tab-07-pr104">
        <caption>Table 7.2　PR104 假想最终推荐剂量（mg/m²）</caption>
        <thead>
          <tr><th>Age</th><th>CRD&lt;52, SALV=2</th><th>CRD&lt;52, SALV=1</th><th>CRD≥52, SALV=2</th><th>CRD≥52, SALV=1</th></tr>
        </thead>
        <tbody>
          <tr><td>18–33</td><td data-row="0" data-col="0">1.6</td><td data-row="0" data-col="1">2.2</td><td data-row="0" data-col="2">3.0</td><td data-row="0" data-col="3">3.0</td></tr>
          <tr><td>34–42</td><td data-row="1" data-col="0">1.6</td><td data-row="1" data-col="1">2.2</td><td data-row="1" data-col="2">2.2</td><td data-row="1" data-col="3">3.0</td></tr>
          <tr><td>43–58</td><td data-row="2" data-col="0">1.6</td><td data-row="2" data-col="1">2.2</td><td data-row="2" data-col="2">2.2</td><td data-row="2" data-col="3">2.2</td></tr>
          <tr><td>59–66</td><td data-row="3" data-col="0">1.1</td><td data-row="3" data-col="1">1.6</td><td data-row="3" data-col="2">1.6</td><td data-row="3" data-col="3">2.2</td></tr>
          <tr><td>&gt;66</td><td data-row="4" data-col="0">None</td><td data-row="4" data-col="1">1.1</td><td data-row="4" data-col="2">1.6</td><td data-row="4" data-col="3">1.6</td></tr>
        </tbody>
      </table>
    </div>
    <div class="viz-readout prose" id="ro-07-pr104"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-07-pr104");
    if (!host) return;
    var out = document.getElementById("ro-07-pr104");
    var age = document.getElementById("age-07");
    var ageOut = document.getElementById("age-07-out");
    var crd = false, salv = false, mode = "final";
    var tab72 = [
      ["1.6", "2.2", "3.0", "3.0"],
      ["1.6", "2.2", "2.2", "3.0"],
      ["1.6", "2.2", "2.2", "2.2"],
      ["1.1", "1.6", "1.6", "2.2"],
      ["None", "1.1", "1.6", "1.6"]
    ];
    function band(a) {
      if (a <= 33) return 0;
      if (a <= 42) return 1;
      if (a <= 58) return 2;
      if (a <= 66) return 3;
      return 4;
    }
    function clearHit() {
      var cells = host.querySelectorAll("#tab-07-pr104 td[data-row]");
      Array.prototype.forEach.call(cells, function (c) { c.classList.remove("hit"); });
    }
    function draw() {
      ageOut.textContent = age.value;
      var a = +age.value, b = band(a);
      var col = (crd ? 2 : 0) + (salv ? 0 : 1);
      var dose, why;
      if (mode === "final") {
        dose = tab72[b][col];
        why = "Table 7.2 的年龄分段 " + ["18–33", "34–42", "43–58", "59–66", ">66"][b] +
              "，CRD" + (crd ? "≥52" : "<52") + "，SALV=" + (salv ? "2" : "1") + "。";
        clearHit();
        var cell = host.querySelector('#tab-07-pr104 td[data-row="' + b + '"][data-col="' + col + '"]');
        if (cell) cell.classList.add("hit");
      } else if (mode === "n8") {
        if (crd) dose = "3.0";
        else if (!salv) dose = a < 82 ? "3.0" : "2.2";
        else dose = a < 42 ? "3.0" : "2.2";
        why = "n=8 时全部为无疗效、无毒性；按 Table 7.3 的规则。";
        clearHit();
      } else {
        dose = "None";
        why = "n=17 时 15 例无疗效/无毒性、2 例无疗效/有毒性；Table 7.3 判定所有 Z 均为 None。";
        clearHit();
      }
      var name = "CRD" + (crd ? "≥52" : "<52") + "，SALV=" + (salv ? "2" : "1") + "，年龄 " + a;
      if (dose === "None") {
        out.innerHTML = "<strong>" + name + "：没有可接受剂量（None）。</strong><br>" +
          "按设计应方案外治疗。" + why +
          "<br><span class='muted'>注意：Table 7.2 是假想的最终推荐；" +
          "实际试验在 17 例后弃用了 EffToxCovs，并把剂量上限提高到 4.0 mg/m²。</span>";
      } else {
        out.innerHTML = "<strong>" + name + "：推荐剂量 " + dose + " mg/m²。</strong><br>" +
          why +
          "<br><span class='muted'>这是表格查值，不是重新拟合模型；" +
          "同一患者在 n=8 与 n=17 可能得到不同结论，正说明可接受性随 $\\mathcal D_n$ 变化。</span>";
      }
    }
    age.addEventListener("input", draw);
    var crdBtns = host.querySelectorAll("[data-crd-07]");
    Array.prototype.forEach.call(crdBtns, function (b) {
      b.addEventListener("click", function () {
        crd = b.getAttribute("data-crd-07") === "1";
        Array.prototype.forEach.call(crdBtns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    var salvBtns = host.querySelectorAll("[data-salv-07]");
    Array.prototype.forEach.call(salvBtns, function (b) {
      b.addEventListener("click", function () {
        salv = b.getAttribute("data-salv-07") === "1";
        Array.prototype.forEach.call(salvBtns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    var modeBtns = host.querySelectorAll("[data-mode-07]");
    Array.prototype.forEach.call(modeBtns, function (b) {
      b.addEventListener("click", function () {
        mode = b.getAttribute("data-mode-07");
        Array.prototype.forEach.call(modeBtns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); clearHit(); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**从 PR104 得到的三个教训**：

1. **个体化不等于“永远给最高剂量”**。Table 7.2 中，预后差且年龄大的患者得到 1.1 或 None；预后好且年轻的患者得到 3.0。剂量随 $Z$ 非单调。
2. **可接受性门控可能比取舍等值线更早“杀死”试验**。PR104 的停止是因为疗效界（(7.7)），不是因为等值线太浅。设计者要分开检查这两个环节。
3. **历史数据先验是双刃剑**。它让 $\beta$ 在 274 例上估计得更稳，但也把“历史治疗的协变量效应”搬到了新药上；若历史与试验药物机制不同，这个先验会误导。

---

## 7.2 基于生物标志物的剂量探索

### 7.2.1 动机试验：五个基因、三个结局水平

考虑一项 Ⅰ–Ⅱ 期试验，对象为局部晚期或转移性实体瘤患者，目标是找到新型分子靶向药的最优剂量。每位患者的肿瘤可能在五个基因（NTRK1、NTRK2、NTRK3、ROS1、ALK）中的任一个携带分子改变；改变类型包括重排、单核苷酸多态性、插入、缺失、剪接变异和扩增。每个基因的状态编码为阳性/阴性，用二代测序评估。

- **给药**：口服，每天早晨一次，连续 28 天，重复 4 周周期。
- **毒性**：按 NCI CTCAE 4.03 分级，编码为三水平有序变量：1–2 级、3 级、≥4 级（血液学/非血液学/胃肠道）。
- **疗效**：按 RECIST 评估，编码为三水平有序变量：PD（进展）、SD（稳定）、PR/CR（部分或完全缓解）。
- **剂量**：100、300、500、700、900 mg/m²/day。
- **主要目标**：按每位患者五个基因的改变模式，为其找到既安全又有效的最优剂量。

如果把基因改变及其与剂量的交互直接放进 EffToxCovs，会得到 **11 个协变量**：剂量、5 个基因指示变量、5 个剂量–基因交互。对早期试验的小样本，这是不可行的。三个具体困难：

1. **维数灾难**（Bellman, 1957）：样本量小、协变量多，回归不稳定。
2. **共线性**：生物标志物之间可能高度相关（例中 $Z_1$ 与 $Z_2$ 相关高达 .9）。
3. **没有历史数据**：年龄、既往治疗次数是公认预后变量，有历史数据估计 $\beta$；但某个生物标志物是否与 $Y_E$、$Y_T$ 相关通常未知，无法建立信息性先验。

因此 7.2 不用“历史先验 + 大协变量模型”，而用 **CPLS 降维 + 潜变量有序模型**。

**为什么不用二元结局**：许多靶向药是细胞抑制性的，目标是稳定肿瘤而非缩小肿瘤。把疗效定义为 CR/PR，则 SD 被归为“无应答”，但 SD 对这类药可能是有利结局，虽不如 CR/PR，却明显优于 PD。三水平有序结局保留了这层信息。

---

### 7.2.2 CPLS：让反应变量指导降维

**PLS 的基本思想**：构造少量成分，每个成分是协变量的线性组合，用来 capture 协变量中“对预测反应最有信息”的部分。与主成分分析（PCA）不同，PCA 只看协变量的方差，不看反应；PLS 同时用反应和协变量确定方向。因此 PLS 更贴近回归目标，预测通常更好。

**CPLS（canonical PLS）**：PLS 最初为连续反应设计；对分类反应，Indahl et al. (2009) 把 PLS 与典型相关分析结合。设：

- $Z$：$n\times p$ 协变量矩阵，各列已中心化；
- $Y$：$n\times1$ 分类反应向量；
- $A_Y$：$n\times s$ 组别示性矩阵，$A_Y[i,j]=1$ 若 $Y_i=j$，否则 0。

CPLS 先把 $Z$ 变换为

$$
R=ZQ,\qquad Q=Z'A_Y.
$$

然后找 $s$ 维向量 $a,b$，最大化 $Ra$ 与 $A_Yb$ 的相关：

$$
\operatorname{cor}(Ra,A_Yb)
=
\frac{a'R'A_Yb}{\sqrt{a'R'Ra}\sqrt{b'A_Y'A_Yb}}.
\tag{7.9}
$$

这正是 $R$ 与 $A_Y$ 的典型相关分析。最大化 (7.9) 等价于最大化

$$
f(r,t)=r'(R'R)^{-1/2}R'A_Y(A_Y'A_Y)^{-1/2}t
$$

在单位向量 $r,t$ 上。解 $r,t$ 是矩阵

$$
(R'R)^{-1/2}R'A_Y(A_Y'A_Y)^{-1/2}
$$

的 SVD 中最大奇异值对应的主左、右奇异向量。使 (7.9) 最大的 $a,b$ 为

$$
a=(R'R)^{-1/2}r,\qquad b=(A_Y'A_Y)^{-1/2}t,
$$

得到的第一个 CPLS 成分为

$$
c_1=Zw,\qquad w=\frac{Qa}{\|Qa\|}.
$$

$c_1$ 是原始协变量的线性组合。后续成分通过**缩减（deflation）** 依次提取：把 $Z$、$A_Y$ 替换为

$$
\tilde Z=Z-(c_1'c_1)^{-1}c_1c_1'Z,\qquad
\tilde A_Y=A_Y-(c_1'c_1)^{-1}c_1c_1'A_Y,
$$

再解同样的最大化问题。缩减保证后续成分不重复先前成分已解释的信息。可用 NIPALS（Burnham et al., 1996）或 SIMPLS（de Jong, 1993）提取。**当反应只有两个类别时，CPLS 退化为传统 PLS**。

**在 Ⅰ–Ⅱ 期试验中的用法**：

- 设 $n$ 为当前入组人数，$Z=(Z_1,\dots,Z_p)'$ 为二元生物标志物向量。
- 构造 $n\times(2p+1)$ 协变量矩阵
  $$
  V=(x,Z_1,\dots,Z_p,xZ_1,\dots,xZ_p),
  $$
  其中 $xZ_1,\dots,xZ_p$ 是剂量–生物标志物交互。例中 $p=5$，$V$ 为 $n\times11$。
- 对 $Y_E$ 提取前 $q_E$ 个成分 $W_E(x,Z)=(W_{E,1},\dots,W_{E,q_E})$；对 $Y_T$ 提取前 $q_T$ 个成分 $W_T(x,Z)$。一般 $q_E,q_T<2p+1$；原书建议 $2\le q_E,q_T\le4$。
- **两个边际分别提取**：对 $Y_T$ 有预测力的标志物可能与对 $Y_E$ 有预测力的不同，所以 $W_T$ 的第 $j$ 个成分未必等于 $W_E$ 的第 $j$ 个成分。

```html
<div class="viz" data-viz id="viz-07-cpls">
  <div class="viz-head">
    <p class="viz-title">图 7.4（教程教学图）　PLS 与 PCA 的降维方向</p>
    <p class="viz-sub">二维教学构造：$Z_1,Z_2$ 为两个生物标志物，点的颜色为二元反应 $Y$。PCA 只看 $Z$ 的方差方向；PLS 用 $Y$ 指导方向。拖动相关性 $\rho$，观察两条线分开。图内随机数种子与 7.6 节 R 脚本不同，角度读数只作方向示意；R 实跑值见该节。真实 CPLS 是这里的多维推广，不是本图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:280px">
        <label for="rho-07">$Z_1$ 与 $Z_2$ 的相关 $\rho$：<output id="rho-07-out">0.30</output></label>
        <input type="range" id="rho-07" min="0" max="0.95" step="0.05" value="0.30">
      </div>
      <div class="ctl" style="min-width:240px">
        <label>显示</label>
        <div style="display:flex;gap:8px;margin-top:5px">
          <button class="btn" data-dir-07="pca">仅 PCA</button>
          <button class="btn" data-dir-07="pls">仅 PLS</button>
          <button class="btn on" data-dir-07="both">两者</button>
        </div>
      </div>
    </div>
    <div id="fig-07-cpls" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-07-cpls"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Y=0</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Y=1</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>PCA 第一方向</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>PLS 第一方向</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-07-cpls");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-07-cpls");
    var rho = document.getElementById("rho-07");
    var rhoOut = document.getElementById("rho-07-out");
    var show = "both";

    function mulberry32(a) {
      return function () {
        a |= 0; a = a + 0x6D2B79F5 | 0;
        var t = Math.imul(a ^ a >>> 15, a | 1);
        t ^= t + Math.imul(t ^ t >>> 7, t | 61);
        return ((t ^ t >>> 14) >>> 0) / 4294967296;
      };
    }
    function normPair(rand) {
      var u = Math.max(1e-9, rand()), v = rand();
      var r = Math.sqrt(-2 * Math.log(u));
      return [r * Math.cos(2 * Math.PI * v), r * Math.sin(2 * Math.PI * v)];
    }
    function angle(w) {
      var a = Math.atan2(w[1], w[0]) * 180 / Math.PI;
      return a;
    }
    function lineDiff(a, b) {
      var d = Math.abs(a - b); return Math.min(d, 180 - d);
    }
    function draw() {
      var r = +rho.value;
      rhoOut.textContent = r.toFixed(2);
      var rand = mulberry32(7), n = 200;
      var pts = [], sum1 = 0, sum2 = 0;
      for (var i = 0; i < n; i++) {
        var g = normPair(rand), z1 = g[0];
        var z2 = 1.4 * (r * z1 + Math.sqrt(1 - r * r) * g[1]);
        var y = rand() < 1 / (1 + Math.exp(-(-.5 + 1.5 * z1))) ? 1 : 0;
        pts.push([z1, z2, y]);
        sum1 += z1; sum2 += z2;
      }
      var m1 = sum1 / n, m2 = sum2 / n;
      var s11 = 0, s22 = 0, s12 = 0, c1y = 0, c2y = 0, ym = 0;
      for (var j = 0; j < n; j++) ym += pts[j][2];
      ym /= n;
      for (var k = 0; k < n; k++) {
        var dx = pts[k][0] - m1, dy = pts[k][1] - m2, yy = pts[k][2] - ym;
        s11 += dx * dx; s22 += dy * dy; s12 += dx * dy;
        c1y += dx * yy; c2y += dy * yy;
      }
      var pls = [c1y, c2y];
      var pn = Math.sqrt(pls[0] * pls[0] + pls[1] * pls[1]);
      pls = [pls[0] / pn, pls[1] / pn];
      var theta = .5 * Math.atan2(2 * s12, s11 - s22);
      var pca = [Math.cos(theta), Math.sin(theta)];
      if (pca[0] < 0) pca = [-pca[0], -pca[1]];
      if (pls[0] < 0) pls = [-pls[0], -pls[1]];

      var chart = new Chart(host, {
        height: 360, xDomain: [-4.5, 4.5], yDomain: [-4.5, 4.5],
        xTicks: 7, yTicks: 7,
        xLabel: "Z1", yLabel: "Z2",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      }).setScales([-4.5, 4.5], [-4.5, 4.5]).axes();
      chart.hline(0, { color: "var(--line)", dash: "2 4" });
      chart.vline(0, { color: "var(--line)", dash: "2 4" });
      var p0 = [], p1 = [];
      for (var q = 0; q < n; q++) (pts[q][2] ? p1 : p0).push([pts[q][0], pts[q][1]]);
      chart.dots(p0, { color: "var(--series-1)", r: 3, ring: false });
      chart.dots(p1, { color: "var(--series-2)", r: 3, ring: false });
      function drawLine(w, color, label) {
        chart.line([[-4.5 * w[0], -4.5 * w[1]], [4.5 * w[0], 4.5 * w[1]]],
          { color: color, width: 2.6 });
        chart.text(chart.x(4.5 * w[0]), chart.y(4.5 * w[1]), label, {
          anchor: "end", size: 12, color: color, weight: 700
        });
      }
      if (show === "pca" || show === "both") drawLine(pca, "var(--series-3)", "PCA");
      if (show === "pls" || show === "both") drawLine(pls, "var(--series-4)", "PLS");
      var d = lineDiff(angle(pca), angle(pls));
      out.innerHTML =
        "当前 $\\rho=" + r.toFixed(2) + "$。PCA 第一方向 " + angle(pca).toFixed(1) +
        "°，PLS 第一方向 " + angle(pls).toFixed(1) + "°，两条线相差 <strong>" +
        d.toFixed(1) + "°</strong>。<br>" +
        "PLS 更靠近 $Z_1$，因为反应 $Y$ 主要由 $Z_1$ 驱动；PCA 则跟随 $Z_1,Z_2$ 的方差椭圆。" +
        "当 $\\rho$ 接近 1 时两条线趋于重合；$\\rho$ 越小，PLS 越能利用反应信息避开无关方向。" +
        "<br><span class='muted'>这是二维、二分类的教学构造（n=200，固定随机种子），" +
        "此时 CPLS 退化为 PLS；真实的 CPLS 在 11 维协变量上提取 2–4 个成分，不能由本图直接推断。</span>";
    }
    rho.addEventListener("input", draw);
    var btns = host.parentNode.parentNode.parentNode.querySelectorAll("[data-dir-07]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        show = b.getAttribute("data-dir-07");
        Array.prototype.forEach.call(btns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**为什么 CPLS 对早期试验特别有吸引力**：CPLS 模型更简约、所需成分更少；Nguyen 与 Rocke (2002) 在基因表达分类实验中发现，即使从数千个基因起步，3–5 个 PLS 成分通常也足够。原书据此建议 $2\le q_E,q_T\le4$，以适应早期试验的小样本。

**注意**：CPLS 不是“先做 PCA 再回归”。它用 $A_Y$ 构造 $Q=Z'A_Y$，再用典型相关找方向；反应变量从一开始就参与降维。把 CPLS 当成 PCA 会丢掉它最重要的性质。

---

### 7.2.3 有序结局：潜变量、随机效应与广义累积 probit

CPLS 把高维 $V$ 压成低维 $W_T,W_E$。接下来要建模 $W_k$ 与有序 $Y_k$ 的关系。原书用潜变量：

$$
Y^*_{T,i}\mid W_{T,i},\beta_T,\zeta_i,\tau^2_{T,i}
\sim
N(\zeta_i+W_{T,i}\beta_T,\ \tau^2_{T,i}),
$$

$$
Y^*_{E,i}\mid W_{E,i},\beta_E,\zeta_i,\tau^2_{E,i}
\sim
N(\zeta_i+W_{E,i}\beta_E,\ \tau^2_{E,i}),
$$

其中 $\beta_T,\beta_E$ 是回归系数向量，$\zeta_i\stackrel{iid}{\sim}N(0,\sigma^2)$ 是患者特定随机效应，用来刻画 $Y^*_{T,i}$ 与 $Y^*_{E,i}$ 之间的相关以及个体间变异。

对 $\zeta_i$ 积分后，两个潜变量服从二元正态：

$$
\begin{pmatrix}Y^*_{T,i}\\Y^*_{E,i}\end{pmatrix}
\Bigm| W_{T,i},W_{E,i},\theta_i
\sim
N_2\left(
\begin{pmatrix}W_{T,i}\beta_T\\W_{E,i}\beta_E\end{pmatrix},
\begin{pmatrix}\tau^2_{T,i}+\sigma^2 & \sigma^2\\ \sigma^2 & \tau^2_{E,i}+\sigma^2\end{pmatrix}
\right),
$$

其中 $\theta_i=(\beta_T,\beta_E,\tau^2_{T,i},\tau^2_{E,i},\sigma^2)$。随机效应**膨胀方差并诱导相关**：两个潜变量的协方差是 $\sigma^2$，相关系数是

$$
\frac{\sigma^2}{\sqrt{(\tau^2_{T,i}+\sigma^2)(\tau^2_{E,i}+\sigma^2)}}.
$$

观察到的有序结局由潜变量越过切点得到：

$$
Y_{T,i}=l\quad\text{若}\quad \gamma_{T,l-1}<Y^*_{T,i}\le\gamma_{T,l},
$$

$$
Y_{E,i}=r\quad\text{若}\quad \gamma_{E,r-1}<Y^*_{E,i}\le\gamma_{E,r},
$$

其中 $l=1,\dots,m_T$，$r=1,\dots,m_E$，切点满足

$$
-\infty\equiv\gamma_{T,0}<\gamma_{T,1}<\cdots<\gamma_{T,m_T}\equiv\infty,
$$

$$
-\infty\equiv\gamma_{E,0}<\gamma_{E,1}<\cdots<\gamma_{E,m_E}\equiv\infty.
$$

**可识别性问题**：这个模型对 $(Y_E,Y_T)$ 不可识别。以毒性为例，潜变量 $Y^*_{T,i}$ 的尺度 $\tau_{T,i}$ 与 $\beta_T$、切点 $\gamma_{T,l}$ 完全混杂：把 $\beta_T$、$\tau_{T,i}$、$\gamma_{T,l}$ 同乘一个常数，似然不变。疗效侧同理。

**毒性的可识别化**：固定 $\tau^2_{T,i}=1$（Albert and Chib, 1993），得到常见的累积 probit 模型：

$$
\Phi^{-1}\{\Pr(Y_{T,i}\le l\mid W_{T,i},\beta_T,\zeta_i,\gamma_{T,l})\}
=
\gamma_{T,l}-\zeta_i-W_{T,i}\beta_T,
\tag{7.10}
$$

$l=1,\dots,m_T-1$。用潜变量途径的最大好处是：Gibbs 抽样时可以把 $Y^*$ 当作“带截断正态的条件变量”，后验采样大大简化。

**疗效侧为什么不能照搬**：累积 probit (7.10) 隐含**随机序（stochastic ordering）**：$\Pr(Y_{T,i}\le l\mid W_T(x,Z))$ 关于 $x$ 单调递增或递减。对毒性，这个单调性通常合理（剂量越高越毒）；对疗效，分子靶向药的剂量效应可能**非单调**（太低无效、太高也有害、中间最佳）。为了容纳这一点，原书令

$$
\tau_{E,i}=\exp(\tau x_{[i]}),
$$

得到广义累积 probit 模型（McCullagh, 1980；Agresti, 2002）：

$$
\Phi^{-1}\{\Pr(Y_{E,i}\le r\mid W_{E,i},\beta_E,\zeta_i,\gamma_{E,r})\}
=
\frac{\gamma_{E,r}-\zeta_i-W_{E,i}\beta_E}{\exp(\tau x_{[i]})},
\qquad r=1,\dots,m_E-1.
\tag{7.10a}
$$

（(7.10a) 是教程编号，原书未给该式编号。）离散参数 $\tau$ 使方差随 $x$ 变化，因此模型**不对剂量–疗效效应施加随机序**。$\tau=0$ 时退化为标准累积 probit。$\tau$ 不是剂量效应系数，而是“方差随剂量变化的速率”；把 $\tau$ 解释成“剂量斜率”是常见错误。

**似然**：第 $i$ 位患者的似然为

$$
\Pr(Y_{T,i}=y_{T,i},Y_{E,i}=y_{E,i})
=
\int_{\gamma_{T,y_{T,i}-1}}^{\gamma_{T,y_{T,i}}}
\int_{\gamma_{E,y_{E,i}-1}}^{\gamma_{E,y_{E,i}}}
\phi_2(y^*_{T,i},y^*_{E,i}\mid\mu_Y,\Sigma_Y)
\,dy^*_{T,i}\,dy^*_{E,i},
$$

其中 $\phi_2(\cdot\mid\mu,\Sigma)$ 是二元正态密度，

$$
\mu_Y=
\begin{pmatrix}W_{T,i}\beta_T\\W_{E,i}\beta_E\end{pmatrix},
\qquad
\Sigma_Y=
\begin{pmatrix}1+\sigma^2 & \sigma^2\\ \sigma^2 & \exp(2\tau x_{[i]})+\sigma^2\end{pmatrix}.
$$

**注意**：原书 p.143 的 $\Sigma_Y$ 印成 $\exp(\tau x_{[i]})+\sigma^2$；由 $\tau_{E,i}=\exp(\tau x_{[i]})$ 可知方差应为 $\exp(2\tau x_{[i]})+\sigma^2$。教程按后者写，并在 7.7 问题记录中标出这处不一致。

模型参数向量为

$$
\theta=(\gamma_{T,1},\dots,\gamma_{T,m_T},\beta_T,\gamma_{E,1},\dots,\gamma_{E,m_E},\beta_E,\tau,\sigma^2),
$$

数据为

$$
\mathcal D_n=\{(Y_{T,i},Y_{E,i},x_{[i]},W_i),i=1,\dots,n\}.
$$

**先验**：

- 把 $W_T,W_E$ 中每个协变量缩放为均值 0、标准差 0.5。
- $\beta_T,\beta_E$ 的每个元素独立取 $N(0,1.25^2)$。理由：在 probit 尺度上，2.5 的变化会把某个类别的概率从 .10 推到 .89；一个协变量从低于均值一个标准差变到高于均值一个标准差，引起的 probit 变化很可能落在 (0, 2.5) 内，即先验的 2 个标准差。
- 切点 $\gamma_{T,l},\gamma_{E,r}$ 用同样的正态先验，但必须施加顺序约束 $\gamma_{T,1}<\cdots<\gamma_{T,m_T}$、$\gamma_{E,1}<\cdots<\gamma_{E,m_E}$。
- $\sigma^2\sim\mathrm{InvGamma}(.1,.1)$；超参数使毒性与疗效相关的先验落在 .045–1 之间的概率为 99%。
- $\tau\sim\mathrm{Uniform}(-4,4)$，弱信息。

**为什么 $\sigma^2$ 的先验能控制相关**：当 $\tau_T^2=\tau_E^2=1$ 时，相关系数为 $\sigma^2/(1+\sigma^2)$；$\mathrm{InvGamma}(.1,.1)$ 让 $\sigma^2$ 的绝大多数质量落在很小的值上，因此相关以接近 0 为主，但允许到 1。这是“弱信息、但不把相关强行设为 0”的写法。

---

### 7.2.4 可接受性判据、效用与最优个体化剂量

定义三个概率：

$$
\pi_T(3)\equiv\Pr(Y_T=3\mid x,Z),\qquad
\pi_E(3)\equiv\Pr(Y_E=3\mid x,Z),
$$

$$
\pi_E(2,3)\equiv\Pr(Y_E=2\text{ 或 }3\mid x,Z).
$$

给定 $\mathcal D_n$，对生物标志物向量 $Z$ 的患者，剂量 $x$ 的**毒性可接受**当且仅当

$$
\Pr\{\pi_T(3)\ge\overline\pi_T\mid W(x,Z),\mathcal D_n\}\le p_T,
\tag{7.11}
$$

**疗效可接受**当且仅当

$$
\Pr\{\pi_E(3)\le\underline\pi_{E,3}\mid W(x,Z),\mathcal D_n\}\le p_{E,3}
\tag{7.12}
$$

或

$$
\Pr\{\pi_E(2,3)\le\underline\pi_{E,2}\mid W(x,Z),\mathcal D_n\}\le p_{E,2},
\tag{7.13}
$$

其中 $\overline\pi_T$、$\underline\pi_{E,3}$、$\underline\pi_{E,2}$ 是医生提炼的毒性上界与疗效下界，$p_T,p_{E,3},p_{E,2}$ 是概率界值。

**方向读法**：

- (7.11) 说“$\pi_T(3)$ 超过上界的概率足够小”——不是“$\pi_T$ 小于上界的概率大”。两者是互补的，别弄反。
- (7.12)/(7.13) 说“$\pi_E$ 低于下界的概率足够小”——即“很可能达到最低疗效”。
- 疗效用**或**连接两个判据：只要达到最低 CR/PR 率，**或者**达到最低 SD 或更好率，就算有前景。这符合靶向药的临床逻辑：稳定肿瘤也有价值。

**Table 7.4** 给出每个 $(y_E,y_T)$ 的效用。

<table>
<caption>Table 7.4（原书）：细胞抑制性实体瘤试验的效用</caption>
<thead>
<tr><th>$y_T\backslash y_E$</th><th>$y_E=1$（PD）</th><th>$y_E=2$（SD）</th><th>$y_E=3$（PR/CR）</th></tr>
</thead>
<tbody>
<tr><td>$y_T=1$（1–2 级）</td><td>10</td><td>50</td><td>100</td></tr>
<tr><td>$y_T=2$（3 级）</td><td>5</td><td>20</td><td>60</td></tr>
<tr><td>$y_T=3$（≥4 级）</td><td>0</td><td>10</td><td>20</td></tr>
</tbody>
</table>

这张表满足两个单调约束：固定毒性，疗效越高效用越高；固定疗效，毒性越重效用越低。最差格 $(y_T=3,y_E=1)$ 赋 0，最好格 $(y_T=1,y_E=3)$ 赋 100。

若 $\theta$ 已知，患者 $Z$ 的最优个体化剂量是使平均效用最大的可接受剂量：

$$
\overline U(x,Z,\theta)=\sum_{y_T=1}^{3}\sum_{y_E=1}^{3}
u(y_T,y_E)\Pr(y_T,y_E\mid x,Z,\theta).
$$

仿照第 6 章，实际定义用后验平均效用：

$$
u(x,Z,\mathcal D_n)=E\{\overline U(x,Z,\theta)\mid\mathcal D_n\},
$$

最优个体化剂量是**可接受剂量**中使 $u(x,Z,\mathcal D_n)$ 最大者。注意顺序：先过 (7.11)–(7.13) 的门控，再在 $\mathcal A(Z)$ 内最大化效用；不是直接对所有剂量最大化效用。

```html
<div class="viz" data-viz id="viz-07-accept">
  <div class="viz-head">
    <p class="viz-title">图 7.5（教程教学图）　可接受性判据 (7.11)–(7.13)</p>
    <p class="viz-sub">用 Table 7.5 的真实边际概率构造以真值为中心、伪计数 39 的 Beta 后验（教学构造，不是实际模型后验）。柱高为三个判据概率，虚线为界值 $p$；绿色表示该判据通过。可调三个临床界值与共同的概率界值。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:280px">
        <label>生物标志物模式与情景</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-pat-07="S1-+++++">S1 (+++++)</button>
          <button class="btn" data-pat-07="S1-----+">S1 (−−−−+)</button>
          <button class="btn" data-pat-07="S2-++++-">S2 (++++−)</button>
          <button class="btn" data-pat-07="S2-++-++">S2 (++−++)</button>
        </div>
      </div>
      <div class="ctl" style="min-width:260px">
        <label>剂量</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-dose-07="1">1</button>
          <button class="btn" data-dose-07="2">2</button>
          <button class="btn" data-dose-07="3">3</button>
          <button class="btn" data-dose-07="4">4</button>
          <button class="btn" data-dose-07="5">5</button>
        </div>
      </div>
      <div class="ctl" style="min-width:250px">
        <label for="ubar-07">毒性上界 $\overline\pi_T$：<output id="ubar-07-out">0.30</output></label>
        <input type="range" id="ubar-07" min="0.10" max="0.60" step="0.01" value="0.30">
      </div>
      <div class="ctl" style="min-width:250px">
        <label for="le3-07">疗效下界 $\underline\pi_{E,3}$：<output id="le3-07-out">0.25</output></label>
        <input type="range" id="le3-07" min="0.05" max="0.50" step="0.01" value="0.25">
      </div>
      <div class="ctl" style="min-width:250px">
        <label for="le2-07">疗效下界 $\underline\pi_{E,2}$：<output id="le2-07-out">0.40</output></label>
        <input type="range" id="le2-07" min="0.20" max="0.80" step="0.01" value="0.40">
      </div>
      <div class="ctl" style="min-width:250px">
        <label for="p-07">共同概率界值 $p$：<output id="p-07-out">0.10</output></label>
        <input type="range" id="p-07" min="0.01" max="0.30" step="0.01" value="0.10">
      </div>
    </div>
    <div id="fig-07-accept" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-07-accept"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>毒性判据</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>疗效 3 判据</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>疗效 2/3 判据</span>
      <span class="item"><span class="swatch" style="background:var(--good)"></span>通过</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-07-accept");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-07-accept");
    var pat = "S1-+++++", dose = 1;
    var ubar = document.getElementById("ubar-07");
    var le3 = document.getElementById("le3-07");
    var le2 = document.getElementById("le2-07");
    var pcut = document.getElementById("p-07");
    var data = {
      "S1-+++++": {
        label: "情景 1，Z=(+++++)",
        pT: [.100, .229, .419, .631, .809],
        pe2: [.197, .117, .052, .017, .004],
        pe3: [.773, .875, .946, .982, .996]
      },
      "S1-----+": {
        label: "情景 1，Z=(−−−−+)",
        pT: [.051, .071, .096, .126, .164],
        pe2: [.407, .393, .331, .236, .142],
        pe3: [.183, .099, .043, .015, .004]
      },
      "S2-++++-": {
        label: "情景 2，Z=(++++−)",
        pT: [.027, .031, .035, .040, .045],
        pe2: [.416, .507, .391, .187, .056],
        pe3: [.148, .296, .554, .803, .943]
      },
      "S2-++-++": {
        label: "情景 2，Z=(++−++)",
        pT: [.040, .091, .177, .300, .458],
        pe2: [.444, .295, .078, .009, 0],
        pe3: [.350, .672, .920, .991, 1.000]
      }
    };

    function gammaln(x) {
      var cof = [76.18009172947146, -86.50532032941677, 24.01409824083091,
                 -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
      var y = x, tmp = x + 5.5;
      tmp -= (x + .5) * Math.log(tmp);
      var ser = 1.000000000190015;
      for (var j = 0; j < 6; j++) { y += 1; ser += cof[j] / y; }
      return -tmp + Math.log(2.5066282746310005 * ser / x);
    }
    function betacf(a, b, x) {
      var MAXIT = 100, EPS = 3e-7, FPMIN = 1e-30;
      var qab = a + b, qap = a + 1, qam = a - 1;
      var c = 1, d = 1 - qab * x / qap;
      if (Math.abs(d) < FPMIN) d = FPMIN;
      d = 1 / d; var h = d;
      for (var m = 1; m <= MAXIT; m++) {
        var m2 = 2 * m;
        var aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
        c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
        d = 1 / d; h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
        c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
        d = 1 / d; var del = d * c; h *= del;
        if (Math.abs(del - 1) < EPS) break;
      }
      return h;
    }
    function betai(a, b, x) {
      if (x <= 0) return 0;
      if (x >= 1) return 1;
      var bt = Math.exp(gammaln(a + b) - gammaln(a) - gammaln(b)
        + a * Math.log(x) + b * Math.log(1 - x));
      if (x < (a + 1) / (a + b + 2)) return bt * betacf(a, b, x) / a;
      return 1 - bt * betacf(b, a, 1 - x) / b;
    }
    function postBeta(p, n) { return { a: p * n + .5, b: (1 - p) * n + .5 }; }
    function tailUp(p, n, x) {
      var q = postBeta(p, n); return 1 - betai(q.a, q.b, x);
    }
    function tailLow(p, n, x) {
      var q = postBeta(p, n); return betai(q.a, q.b, x);
    }

    function draw() {
      var d = data[pat];
      var k = dose - 1;
      var qT = tailUp(d.pT[k], 39, +ubar.value);
      var qE3 = tailLow(d.pe3[k], 39, +le3.value);
      var qE2 = tailLow(d.pe2[k], 39, +le2.value);
      var p = +pcut.value;
      var okT = qT <= p, okE3 = qE3 <= p, okE2 = qE2 <= p;
      var okE = okE3 || okE2;
      var ok = okT && okE;

      var chart = new Chart(host, {
        height: 330, xDomain: [0, 3], yDomain: [0, 1],
        xTicks: 3, yTicks: 5,
        xTickValues: [.5, 1.5, 2.5],
        xLabel: "判据", yLabel: "后验概率",
        xFormat: function (v) { return ["毒性 ≥ 上界", "疗效3 ≤ 下界", "疗效2/3 ≤ 下界"][Math.round(v - .5)]; },
        yFormat: function (v) { return v.toFixed(2); }
      }).setScales([0, 3], [0, 1]).axes();
      var vals = [qT, qE3, qE2];
      var cols = ["var(--series-1)", "var(--series-2)", "var(--series-3)"];
      var okc = [okT, okE3, okE2];
      for (var i = 0; i < 3; i++) {
        chart.rect(i + .22, 0, .56, vals[i], {
          color: okc[i] ? "var(--good)" : cols[i],
          opacity: .85
        });
        chart.text(chart.x(i + .5), chart.y(vals[i]) - 8, vals[i].toFixed(3),
          { anchor: "middle", size: 11, weight: 600 });
        chart.line([[i + .12, p], [i + .88, p]], {
          color: "var(--ink)", width: 1.6, dash: "5 4"
        });
        chart.text(chart.x(i + .5), chart.y(p) - 6, "p=" + p.toFixed(2),
          { anchor: "middle", size: 10, color: "var(--ink-2)" });
      }
      out.innerHTML =
        "<strong>" + d.label + "，剂量 " + dose + "</strong>：" +
        "毒性判据 " + qT.toFixed(3) + (okT ? " ✓" : " ✗") + "；" +
        "疗效3 判据 " + qE3.toFixed(3) + (okE3 ? " ✓" : " ✗") + "；" +
        "疗效2/3 判据 " + qE2.toFixed(3) + (okE2 ? " ✓" : " ✗") + "。<br>" +
        "疗效门控：<strong>" + (okE ? "通过（两个判据至少一个满足）" : "不通过（两个判据都不满足）") + "</strong>；" +
        "剂量可接受：<strong>" + (ok ? "是" : "否") + "</strong>。" +
        "<br><span class='muted'>后验为以 Table 7.5 真边际概率为中心、伪计数 39 的 Beta 教学构造；" +
        "原书模拟没有报告 $p_T,p_{E,3},p_{E,2}$ 的具体取值，本图的共同 $p$ 是教程设定，" +
        "因此这里的“可接受/不可接受”只演示判据方向，不是 Table 7.5 的复现。</span>";
    }
    ["ubar-07", "le3-07", "le2-07", "p-07"].forEach(function (id) {
      var el = document.getElementById(id);
      el.addEventListener("input", function () {
        document.getElementById(id + "-out").textContent = (+el.value).toFixed(id === "p-07" ? 2 : 2);
        draw();
      });
    });
    var patBtns = host.parentNode.parentNode.parentNode.querySelectorAll("[data-pat-07]");
    Array.prototype.forEach.call(patBtns, function (b) {
      b.addEventListener("click", function () {
        pat = b.getAttribute("data-pat-07");
        Array.prototype.forEach.call(patBtns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    var doseBtns = host.parentNode.parentNode.parentNode.querySelectorAll("[data-dose-07]");
    Array.prototype.forEach.call(doseBtns, function (b) {
      b.addEventListener("click", function () {
        dose = +b.getAttribute("data-dose-07");
        Array.prototype.forEach.call(doseBtns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**用图 7.5 练习的读法**：

1. 选 `S2 (++−++)`、剂量 5：$P(Y_T=3)=.458$，若 $\overline\pi_T=.30$，则 $\Pr(\pi_T(3)\ge.30)$ 很大，毒性判据不通过——即使该剂量的疗效很好，也不能接受。
2. 选 `S1 (+++++)`、剂量 1：$P(Y_T=3)=.100$、$P(Y_E=3)=.773$，毒性判据很容易通过；疗效判据也通过。
3. 选 `S2 (++++−)`、剂量 4 或 5：$P(Y_E=2,3)$ 很高，两个疗效判据都通过；但剂量 5 的毒性仍然低（.045），所以可接受。
4. 把共同 $p$ 从 .10 调到 .01：所有判据都更难通过，可接受集缩小。这演示“概率界值”是设计保守程度的旋钮。

**注意**：图 7.5 的后验是教学构造，真实模型后验来自 CPLS + 潜变量模型的 MCMC，不能由三条边际概率直接得到。它演示的是**判据的方向与逻辑**，不是 Table 7.5 的复现。

---

### 7.2.5 两阶段设计：BOIN 起步，CPLS + AR 个体化

原书把试验分成两个阶段。

**阶段 I：只看毒性，先把安全性摸清。** 对 $N_1$ 位患者，仅根据 $Y_T$ 做剂量递增，不使用 $Y_E$ 或 $Z$，毒性按“DLT / 非 DLT”二分类。两个目标是：

1. 评估各剂量的安全性；
2. 收集初步的 $(Y_E,Y_T,Z)$ 数据，便利阶段 II 的模型拟合。

阶段 I 可用多种 Ⅰ 期方法；原书选 **BOIN（Bayesian optimal interval）设计**（Liu and Yuan, 2015），因为递增/递减规则可以预先设定，且表现显著优于 3+3。

**阶段 II：个体化剂量探索。** 最大样本量 $N_2$，患者必须以**规模为 1 的队列**治疗，因为所选剂量依赖 $Z$。对第 $n$ 位患者（标志物谱 $Z_n$）：

1. 给定 $\mathcal D_{n-1}$，提取 CPLS 成分，拟合模型，确定可接受剂量集 $\mathcal A(Z_n)$。
2. 若 $\mathcal A(Z_n)$ 为空：该患者没有可接受剂量，方案外治疗。
3. 若 $\mathcal A(Z_n)$ 非空：用 AR 在 $\mathcal A(Z_n)$ 中选剂量，按与后验期望效用成比例的概率
   $$
   \omega_n=\frac{u(x_j,Z_n,\mathcal D_{n-1})}{\sum_{x_{j'}\in\mathcal A(Z_n)}u(x_{j'},Z_n,\mathcal D_{n-1})}
   $$
   随机分配。
4. 无论 $Z_n$ 为何，**递增时不得跳过未尝试的剂量**。
5. 重复 1–4，直到达到 $N_2$。

可以预先设定“方案外治疗患者数”的阈值；达到该数就终止试验，结论是对任何 $Z$ 都没有可接受剂量。

**为什么阶段 II 用 AR 而不是直接给最优剂量**：早期数据少，后验期望效用估计不稳定；AR 让较好的剂量获得更多患者，同时保留探索。它和第 6 章 DIPG 的 AR 是同一思想，但这里的权重来自个体化效用 $u(x,Z,\mathcal D_{n-1})$。

**模拟设置**（原书）：

- 5 个剂量 $(x_1,\dots,x_5)=(.1,.3,.5,.7,.9)$，5 个二元生物标志物。
- $Z_1$ 与 $Z_2$ 相关高达 .9；$Z_3,Z_4,Z_5$ 彼此独立，且与 $Z_1,Z_2$ 独立。
- 5 个标志物阳性的概率为 .50、.55、.50、.70、.30。
- 毒性上界 $\overline\pi_T=.3$；疗效下界 $\underline\pi_{E,2}=.4$、$\underline\pi_{E,3}=.25$。
- 最大样本量 60，阶段 I $N_1=21$、阶段 II $N_2=39$。
- 阶段 I 用 BOIN，队列规模 3；阶段 II 提取两个 CPLS 成分，分别拟合毒性与疗效的回归。
- 两个情景，设计为使 5 个标志物的主效应及其与剂量的交互不同。
- 共有 $2^5=32$ 种标志物模式；每个模式有自己的剂量–毒性、剂量–疗效曲线与最优剂量。

**Figure 7.3** 用圆的大小表示系数绝对值，空心/实心表示正/负系数，展示两个情景下哪些标志物有主效应、哪些与剂量有交互。原图没有数值表；教程图 7.6 按原图目测重画为气泡矩阵，只保留“哪些标志物、正负、相对大小”的定性信息。

```html
<div class="viz" data-viz id="viz-07-coef">
  <div class="viz-head">
    <p class="viz-title">图 7.6（教程重画原书 Figure 7.3）　主效应与剂量–标志物交互</p>
    <p class="viz-sub">○ 正系数、● 负系数；圆越大表示系数绝对值越大。行是“毒性主效应 / 毒性交互 / 疗效主效应 / 疗效交互”，列是 5 个生物标志物。符号与相对大小按原图目测重画，不是原系数表。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:240px">
        <label>情景</label>
        <div style="display:flex;gap:8px;margin-top:5px">
          <button class="btn on" data-sc-07="1">情景 1</button>
          <button class="btn" data-sc-07="2">情景 2</button>
        </div>
      </div>
    </div>
    <div id="fig-07-coef" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-07-coef"></div>
    <div class="viz-legend">
      <span class="item">○ 正系数</span>
      <span class="item">● 负系数</span>
      <span class="item">圆越大 = 绝对值越大</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-07-coef");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-07-coef");
    var scenario = 1;
    // Approximate coefficient magnitudes read from Figure 7.3.
    // rows: tox main, tox interaction, eff main, eff interaction; cols: biomarkers 1..5.
    var coef = {
      1: [
        [.25, 0, 0, 0, .55],
        [.20, .45, 0, .40, .85],
        [.45, 0, .35, 0, 0],
        [.50, 0, 0, .75, 0]
      ],
      2: [
        [0, .15, 0, 0, .80],
        [0, 0, 0, 0, .95],
        [-.35, .30, -.45, .45, 0],
        [.40, .35, .30, .45, .40]
      ]
    };
    function draw() {
      var chart = new Chart(host, {
        height: 380, xDomain: [.5, 5.5], yDomain: [0, 4],
        xTicks: 5, yTicks: 4,
        xTickValues: [1, 2, 3, 4, 5],
        yTickValues: [.5, 1.5, 2.5, 3.5],
        xLabel: "生物标志物", yLabel: "",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) {
          return ["疗效交互", "疗效主效应", "毒性交互", "毒性主效应"][Math.round(v - .5)];
        }
      }).setScales([.5, 5.5], [0, 4]).axes();
      var rows = coef[scenario];
      for (var r = 0; r < 4; r++) {
        var yy = 3.5 - r;
        for (var b = 0; b < 5; b++) {
          var v = rows[r][b];
          if (!v) continue;
          var size = 9 + 26 * Math.min(1, Math.abs(v));
          chart.text(chart.x(b + 1), chart.y(yy), v > 0 ? "○" : "●", {
            anchor: "middle", size: size,
            color: "var(--ink)", weight: 600
          });
        }
      }
      var txt = scenario === 1
        ? "情景 1：毒性主效应在标志物 1、5；毒性交互在 1、2、4、5；疗效主效应在 1、3；疗效交互在 1、4。"
        : "情景 2：标志物 5 与剂量的交互是毒性的主要来源；四个标志物（1–4）及其交互影响疗效。";
      out.innerHTML = "<strong>" + txt + "</strong><br>" +
        "<span class='muted'>原图只给符号与相对大小，没有系数表；本图的气泡位置与相对大小按原图目测重画，" +
        "不能用于复算 Table 7.5 的真实概率。</span>";
    }
    var btns = host.parentNode.parentNode.parentNode.querySelectorAll("[data-sc-07]");
    Array.prototype.forEach.call(btns, function (b) {
      b.addEventListener("click", function () {
        scenario = +b.getAttribute("data-sc-07");
        Array.prototype.forEach.call(btns, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**Figure 7.4** 展示 6 种选定标志物模式下 5 个剂量的效用曲线，每个模式一幅小图，两条线分别对应情景 1 与情景 2。原图的标题是 5 个 `+`/`−` 符号。教程图 7.7 把 6 个原图模式与 Table 7.5 的两个情景 1 模式放在同一交互图中，可切换情景与模式，并画出 90% 目标剂量阈值。

```html
<div class="viz" data-viz id="viz-07-utility">
  <div class="viz-head">
    <p class="viz-title">图 7.7（教程重画原书 Figure 7.4 与 Table 7.5）　剂量–效用曲线与 90% 目标剂量</p>
    <p class="viz-sub">实线为当前情景，虚线为另一情景（若有）。水平虚线是“最优效用的 90%”，其以上的剂量为目标剂量。8 个模式中，+++++ 与 −−−−+ 只有情景 1 的 Table 7.5 数值；++++− 与 ++−++ 的情景 2 为 Table 7.5 精确值；其余曲线按 Figure 7.4 目测重画（±2 分）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:300px">
        <label>生物标志物模式</label>
        <div style="display:flex;gap:6px;margin-top:5px;flex-wrap:wrap">
          <button class="btn on" data-pat2-07="++++-">++++−</button>
          <button class="btn" data-pat2-07="++-++">++−++</button>
          <button class="btn" data-pat2-07="+++++">+++++</button>
          <button class="btn" data-pat2-07="----+">−−−−+</button>
          <button class="btn" data-pat2-07="++---">++−−−</button>
          <button class="btn" data-pat2-07="++-+-">++−+−</button>
          <button class="btn" data-pat2-07="++--+">++−−+</button>
          <button class="btn" data-pat2-07="+++--">+++−−</button>
        </div>
      </div>
      <div class="ctl" style="min-width:220px">
        <label>情景</label>
        <div style="display:flex;gap:8px;margin-top:5px">
          <button class="btn" data-sc2-07="1">情景 1</button>
          <button class="btn on" data-sc2-07="2">情景 2</button>
        </div>
      </div>
    </div>
    <div id="fig-07-utility" class="chart-scroll"></div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-readout prose" id="ro-07-utility"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>当前情景</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>另一情景</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>90% 阈值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-07-utility");
    if (!host || !window.Phase12) return;
    var Chart = window.Phase12.Chart;
    var out = document.getElementById("ro-07-utility");
    var pattern = "++++-", scenario = 2;
    var data = {
      "+++++": {
        label: "+++++（Table 7.5 情景 1）",
        sc1: [54.39, 49.50, 42.49, 34.48, 27.57], sc2: null,
        exact1: true, exact2: false,
        sel: [.859, .668]
      },
      "----+": {
        label: "−−−−+（Table 7.5 情景 1）",
        sc1: [25.75, 18.72, 13.20, 9.38, 6.93], sc2: null,
        exact1: true, exact2: false,
        sel: [.923, .572]
      },
      "++++-": {
        label: "++++−（Table 7.5 情景 2；Figure 7.4）",
        sc1: [65, 66, 64, 61, 59], sc2: [27.31, 40.12, 55.81, 68.18, 74.18],
        exact1: false, exact2: true,
        sel: [.987, .986]
      },
      "++-++": {
        label: "++−++（Table 7.5 情景 2；Figure 7.4）",
        sc1: [41, 37, 33, 29, 24], sc2: [40.89, 53.29, 57.07, 51.68, 43.60],
        exact1: false, exact2: true,
        sel: [.786, .221]
      },
      "++---": {
        label: "++−−−（Figure 7.4，目测）",
        sc1: [52, 48, 44, 40, 36], sc2: [44, 53, 62, 72, 81],
        exact1: false, exact2: false, sel: null
      },
      "++-+-": {
        label: "++−+−（Figure 7.4，目测）",
        sc1: [44, 45, 48, 50, 52], sc2: [32, 43, 56, 70, 78],
        exact1: false, exact2: false, sel: null
      },
      "++--+": {
        label: "++−−+（Figure 7.4，目测）",
        sc1: [40, 28, 22, 17, 12], sc2: [44, 52, 57, 53, 46],
        exact1: false, exact2: false, sel: null
      },
      "+++--": {
        label: "+++−−（Figure 7.4，目测）",
        sc1: [60, 59, 57, 56, 54], sc2: [30, 39, 51, 63, 75],
        exact1: false, exact2: false, sel: null
      }
    };
    function targetSet(u) {
      var mx = Math.max.apply(null, u);
      var th = .9 * mx;
      var t = [];
      for (var i = 0; i < u.length; i++) if (u[i] >= th) t.push(i + 1);
      return { max: mx, th: th, target: t };
    }
    function draw() {
      var d = data[pattern];
      var cur = scenario === 1 ? d.sc1 : d.sc2;
      var other = scenario === 1 ? d.sc2 : d.sc1;
      var scBtns = host.parentNode.parentNode.parentNode.querySelectorAll("[data-sc2-07]");
      Array.prototype.forEach.call(scBtns, function (b) {
        b.disabled = (d["sc" + b.getAttribute("data-sc2-07")] === null);
      });
      if (!cur) {
        scenario = 1; cur = d.sc1; other = d.sc2;
      }
      var ts = targetSet(cur);
      var chart = new Chart(host, {
        height: 360, xDomain: [.6, 5.4], yDomain: [0, 90],
        xTicks: 5, yTicks: 6,
        xTickValues: [1, 2, 3, 4, 5],
        xLabel: "剂量水平", yLabel: "效用",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      }).setScales([.6, 5.4], [0, 90]).axes();
      if (other) {
        var ptsOther = other.map(function (v, i) { return [i + 1, v]; });
        chart.line(ptsOther, { color: "var(--series-2)", width: 1.6, dash: "7 3", opacity: .8 });
        chart.dots(ptsOther, { color: "var(--series-2)", r: 3.5 });
      }
      var pts = cur.map(function (v, i) { return [i + 1, v]; });
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      chart.dots(pts, { color: "var(--series-1)", r: 4.5 });
      chart.hline(ts.th, {
        color: "var(--line-strong)", dash: "4 4",
        label: "90% = " + ts.th.toFixed(1)
      });
      for (var j = 0; j < ts.target.length; j++) {
        var x = ts.target[j];
        chart.text(chart.x(x), chart.y(cur[x - 1]) - 14, "目标",
          { anchor: "middle", size: 10, color: "var(--series-1)", weight: 700 });
      }
      var exact = scenario === 1 ? d.exact1 : d.exact2;
      var vals = cur.map(function (v) { return v.toFixed(2); }).join("、");
      var selTxt = "";
      if (d.sel) {
        selTxt = "<br>正确选中率（Table 7.5）：PDF <strong>" +
          (100 * d.sel[0]).toFixed(1) + "%</strong>，修改版 EffToxCovs <strong>" +
          (100 * d.sel[1]).toFixed(1) + "%</strong>；差 " +
          (100 * (d.sel[0] - d.sel[1])).toFixed(1) + " 个百分点。";
      }
      out.innerHTML =
        "<strong>" + d.label + "，情景 " + scenario + "</strong>：五个剂量的效用为 " + vals +
        "；最优 " + ts.max.toFixed(2) + "，90% 阈值 " + ts.th.toFixed(2) +
        "，目标剂量 <strong>" + ts.target.join("、") + "</strong>。" +
        (exact ? "本曲线为 Table 7.5 精确值。" : "本曲线为按 Figure 7.4 目测重画（±2 分），不用于复算。") +
        selTxt +
        "<br><span class='muted'>目标剂量定义为效用至少达到最优剂量效用 90% 的剂量；" +
        "因此目标剂量可以不止一个。Table 7.5 的“正确选中率”是各目标剂量选中比例之和。</span>";
    }
    var patBtns = host.parentNode.parentNode.parentNode.querySelectorAll("[data-pat2-07]");
    Array.prototype.forEach.call(patBtns, function (b) {
      b.addEventListener("click", function () {
        pattern = b.getAttribute("data-pat2-07");
        Array.prototype.forEach.call(patBtns, function (x) { x.classList.remove("on"); });
        b.classList.add("on");
        var d = data[pattern];
        if (!d["sc" + scenario]) scenario = d.sc1 ? 1 : 2;
        var scBtns = host.parentNode.parentNode.parentNode.querySelectorAll("[data-sc2-07]");
        Array.prototype.forEach.call(scBtns, function (x) {
          x.classList.toggle("on", +x.getAttribute("data-sc2-07") === scenario);
        });
        draw();
      });
    });
    var scBtns0 = host.parentNode.parentNode.parentNode.querySelectorAll("[data-sc2-07]");
    Array.prototype.forEach.call(scBtns0, function (b) {
      b.addEventListener("click", function () {
        scenario = +b.getAttribute("data-sc2-07");
        Array.prototype.forEach.call(scBtns0, function (x) { x.classList.remove("on"); });
        b.classList.add("on"); draw();
      });
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**比较结果**（Table 7.5）：

- 情景 1 的 `+++++` 模式：真实效用随剂量递减；目标剂量为 1、2 号（2 号 49.50 仅比 90% 阈值 48.951 高一点点）。PDF 正确选中 .859，修改版 EffToxCovs .668，差 .191（约 19 个百分点；原书正文说 20%，见 7.7 问题记录）。
- 情景 1 的 `−−−−+` 模式：目标剂量仅 1 号；PDF .923，EffToxCovs .572，差 .351（35 个百分点）。
- 情景 2 的 `++++−` 模式：目标剂量 4、5 号；PDF .987，EffToxCovs .986，几乎打平（差 .001）。
- 情景 2 的 `++−++` 模式：目标剂量 2、3、4 号；PDF .786，EffToxCovs .221，差 .565（56 个百分点）。这是 PDF 优势最大的模式：EffToxCovs 只纳入 $Z_1$ 与 $Z_3$，漏掉了对疗效重要的 $Z_4$ 交互，因而大量选错到 5 号。
- 跨全部 32 个模式的平均正确选中率：PDF 在情景 1/2 为 .697/.775，EffToxCovs 为 .589/.637。**这两个平均数不能由上面两个代表模式反推**；它们是对 32 个模式逐一模拟后的平均。

**为什么 Table 7.5 的“正确选中率”可以大于单个剂量的选中比例**：目标剂量可以是一组剂量（如 1、2 号，或 2、3、4 号）。正确选中率是**选中任一目标剂量**的比例之和。所以 `+++++` 的 .859 是 1 号 .720 加 2 号 .139；`++−++` 的 .786 是 2 号 .100 加 3 号 .378 加 4 号 .308。

**Table 7.5 的一个算术细节**：`+++++` 的 PDF 选中比例之和是 .996，`−−−−+` 是 .987，不是 1.000。原表没有给 None/方案外的比例，可能是四舍五入或未列出的剩余部分；教程照录，不擅自补 None（见 7.7 问题记录）。

**PDF 为什么优于修改版 EffToxCovs**：

- PDF 用 CPLS 从全部 11 个协变量中提取对 $Y_T$、$Y_E$ 最有信息的前 2 个成分；修改版 EffToxCovs 只纳入 $Z_1,Z_3$ 及其交互，漏掉了 $Z_2,Z_4,Z_5$ 的信息。
- PDF 对毒性与疗效分别提取成分，允许两组标志物不同；修改版用同一套线性项。
- 两者使用相同的潜变量模型、效用和目标剂量定义（为保证比较公平），差别在协变量信息如何进入模型。

**代价**：PDF 需要 CPLS + MCMC + 每位患者单独拟合，计算量大；阶段 II 必须以 1 例为队列，试验操作复杂。个体化设计的这些成本，在样本量很小的早期试验中尤其明显。

---

### 7.2.6 小结：两条个体化路线

| 维度 | EffToxCovs（7.1） | CPLS 个体化（7.2） |
|---|---|---|
| $Z$ 的规模 | 少量（$q=3$） | 较多（$p=5$，含交互 11 维） |
| 历史数据 | 有 274 例，可估 $\beta$ | 没有，无法建 $\beta$ 先验 |
| 降维 | 不需要 | CPLS 提取 2–4 个成分 |
| 结局 | 二元 | 三水平有序 |
| 先验 | $\beta,\psi$ 信息性；$\alpha,\gamma$ 无信息 | $\beta$ 弱信息；$\sigma^2,\tau$ 弱信息 |
| 决策 | 协变量特异界 + 可取度 | 可接受性判据 + 后验期望效用 + AR |
| 评价 | 假想/实际试验 | 32 个标志物模式的模拟 |

两条路线共同的核心是：**先把“这个患者能接受什么”写成 $Z$ 的函数，再在这个集合里选最优**。区别只在“$Z$ 的信息从哪来”和“结局怎么建模”。

---

## 案例

### 案例 7.1　用 Table 7.2 给三位患者查剂量

三位患者：

- A：CRD≥52，SALV=1，年龄 30；
- B：CRD<52，SALV=2，年龄 70；
- C：CRD<52，SALV=1，年龄 60。

查 Table 7.2：

- A：年龄 18–33，CRD≥52、SALV=1 → **3.0 mg/m²**。
- B：年龄 >66，CRD<52、SALV=2 → **None**（没有可接受剂量，方案外治疗）。
- C：年龄 59–66，CRD<52、SALV=1 → **1.6 mg/m²**。

这说明个体化剂量不是“随年龄单调递减”，也不是“CRD 好就给最高”：A 与 C 的 CRD 不同、SALV 不同、年龄不同，剂量从 3.0 到 1.6；B 直接没有可接受剂量。Table 7.2 是**假想**的最终推荐，不是实际试验结果；实际试验在 17 例后弃用了该设计。

### 案例 7.2　6/41 的后验与 0/17 的对比

假设真实缓解率 $\pi$ 的先验为 $\mathrm{Beta}(.5,.5)$。

- 观察到 6/41：后验 $\mathrm{Beta}(6.5,35.5)$。均值

$$
\frac{6.5}{42}=.1548,
$$

95% 可信区间为 .0635–.2770，

$$
\Pr(\pi>.20\mid 6/41)=.1980.
$$

- 观察到 0/17：后验 $\mathrm{Beta}(.5,17.5)$。均值 .0278，95% 可信区间为 0–.1355，

$$
\Pr(\pi>.20\mid 0/17)=.0055.
$$

两个后验都不是“$\pi=0$”：0/17 的上限仍有 .1355。设计在 0/17 时判定“无疗效”，是基于**协变量特异的疗效下界** (7.7)，不是基于“真实 $\pi$ 为零”的证明。后来 41 例中 6 例缓解（14.6%），正好落在 0/17 后验的合理范围内——这说明早期 0/17 并不能排除 10%–15% 的真实缓解率。

### 案例 7.3　90% 目标剂量规则

以 `+++++` 模式为例，五个剂量的真实效用为

$$
54.39,\ 49.50,\ 42.49,\ 34.48,\ 27.57.
$$

最优值是 54.39，90% 阈值是

$$
.9\times54.39=48.951.
$$

2 号剂量 49.50 刚好超过阈值，所以目标剂量是 **1、2 号**。若没有“至少 90%”这个宽容度，只有 1 号是“最优”；规则把“与最优足够接近”的剂量也算作正确目标，从而避免把 2 号（几乎一样好）判为错误。PDF 正确选中率 .859 就是 1 号 .720 加 2 号 .139。

---

## R 复算

`code/chapter-07.R` 用 base R 实跑（R 4.6.0，exit 0），没有拟合 CPLS、没有模拟自适应试验。输出原样如下：

```text
R version: R version 4.6.0 (2026-04-24) 

== 1. Table 7.1 beta moment matching ==
E No, Salv1  mean 0.16 sd 0.03 | a 23.73 b 124.60 n 148.3 | check sd 0.0300 | mode 0.155 peak 13.36
E No, Salv2  mean 0.09 sd 0.04 | a 4.52 b 45.67 n 50.2 | check sd 0.0400 | mode 0.073 peak 10.61
E Yes, Salv1 mean 0.54 sd 0.07 | a 26.83 b 22.86 n 49.7 | check sd 0.0700 | mode 0.542 peak 5.62
E Yes, Salv2 mean 0.39 sd 0.12 | a 6.05 b 9.47 n 15.5 | check sd 0.1200 | mode 0.374 peak 3.19
T No, Age48  mean 0.42 sd 0.03 | a 113.26 b 156.41 n 269.7 | check sd 0.0300 | mode 0.419 peak 13.26
T No, Age67  mean 0.49 sd 0.04 | a 76.04 b 79.15 n 155.2 | check sd 0.0400 | mode 0.490 peak 9.93
T Yes, Age48 mean 0.23 sd 0.03 | a 45.03 b 150.75 n 195.8 | check sd 0.0300 | mode 0.227 peak 13.29
T Yes, Age67 mean 0.28 sd 0.04 | a 35.00 b 90.00 n 125.0 | check sd 0.0400 | mode 0.276 peak 9.95

== 2. PR104 posterior checks ==
6/41 with beta(.5,.5): mean 0.1548, 95% CrI 0.0635 - 0.2770, Pr(pi > .20) 0.1980
0/17 with beta(.5,.5): mean 0.0278, 95% CrI 0.0000 - 0.1355, Pr(pi > .20) 0.0055

== 3. Table 7.5 checks ==

Scenario 1, Z=(+++++): target doses 1,2 (90% of max = 48.951)
  PDF selection sum 0.996; correct 0.859; target sum 0.859
  EffToxCovs sum 1.000; correct 0.668; target sum 0.668
  P(YE=2 or 3): 0.970 0.992 0.998 0.999 1.000
  difference in correct selection: 0.191

Scenario 1, Z=(----+): target doses 1 (90% of max = 23.175)
  PDF selection sum 0.987; correct 0.923; target sum 0.923
  EffToxCovs sum 1.000; correct 0.572; target sum 0.572
  P(YE=2 or 3): 0.590 0.492 0.374 0.251 0.146
  difference in correct selection: 0.351

Scenario 2, Z=(++++)-: target doses 4,5 (90% of max = 66.762)
  PDF selection sum 1.000; correct 0.987; target sum 0.987
  EffToxCovs sum 1.000; correct 0.986; target sum 0.986
  P(YE=2 or 3): 0.564 0.803 0.945 0.990 0.999
  difference in correct selection: 0.001

Scenario 2, Z=(++-++): target doses 2,3,4 (90% of max = 51.363)
  PDF selection sum 1.000; correct 0.786; target sum 0.786
  EffToxCovs sum 1.000; correct 0.221; target sum 0.221
  P(YE=2 or 3): 0.794 0.967 0.998 1.000 1.000
  difference in correct selection: 0.565

Reported overall averages: PDF .697 (Sc1) / .775 (Sc2); EffToxCovs .589 / .637. These are averages over 32 patterns and cannot be recomputed from the two representative patterns above.

== 4. Figure 7.1 LS bounds (points read from the figure, +/- .01) ==

efficacy:
  linear coefficients  0.3702 0.2347
  quadratic coefficients 0.3887 0.3843 0.1084
  linear fitted  0.042 0.135 0.288 0.375
  quadratic fitted 0.063 0.113 0.268 0.396

toxicity:
  linear coefficients  0.5699 0.3555
  quadratic coefficients 0.5754 0.4356 0.0966
  linear fitted  0.268 0.357 0.499 0.577
  quadratic fitted 0.275 0.349 0.492 0.584

Quadratic predictions at the plotted points are close to the elicited values; the bounds are monotone on the plotted domain.

== 5. PLS versus PCA in two dimensions (teaching construction) ==
rho 0.9: PLS angle    52.9 deg, PCA angle    56.9 deg, line difference   4.0 deg
rho 0.6: PLS angle    36.7 deg, PCA angle    60.7 deg, line difference  24.1 deg
rho 0.3: PLS angle    34.8 deg, PCA angle    67.0 deg, line difference  32.2 deg
When the response depends mainly on Z1, PLS stays close to Z1 while PCA follows the larger variance direction. In 2D with a binary response, CPLS reduces to ordinary PLS; the example is a teaching simplification.

== 6. Generalized cumulative probit: tau = 0 versus tau = 1 ==
x        0.00   0.25   0.50   0.75   1.00
Phi^-1 tau=0  0.500  0.250  0.000 -0.250 -0.500
Phi^-1 tau=1  0.500  0.584  0.607  0.590  0.552
Pr(Y<=r) tau=1  0.691  0.720  0.728  0.723  0.709
tau = 0 gives the standard cumulative probit; tau = 1 lets the
probability rise and then fall, so the dose effect need not be monotone.

== 7. Table 7.2 / 7.3 lookup checks ==
       group
age     CRD<52,SALV2 CRD<52,SALV1 CRD>=52,SALV2 CRD>=52,SALV1
  18-33 "1.6"        "2.2"        "3.0"         "3.0"        
  34-42 "1.6"        "2.2"        "2.2"         "3.0"        
  43-58 "1.6"        "2.2"        "2.2"         "2.2"        
  59-66 "1.1"        "1.6"        "1.6"         "2.2"        
  >66   "None"       "1.1"        "1.6"         "1.6"        

After n=8 (all no efficacy, no toxicity):
  CRD<52, SALV1, age<82 -> 3.0; age>=82 -> 2.2
  CRD<52, SALV2, age<42 -> 3.0; age>=42 -> 2.2
  CRD>=52 (either SALV) -> 3.0
After n=17 (15 no efficacy/no toxicity, 2 no efficacy/toxicity): all None.

Done. No simulation of the adaptive trial was performed; no CPLS model was fitted to the book's data.
```

**复算结果说明**：

- Table 7.1 的均值/标准差与 Beta 矩匹配完全自洽（check sd 与报告 sd 一致到四位小数）。峰值密度约为 13.36、10.61、5.62、3.19（疗效）与 13.26、9.93、13.29、9.95（毒性），与 Figure 7.2 的目测高度一致。
- 6/41 后验均值 .1548、区间 .0635–.2770、$\Pr(\pi>.20)=.1980$，与原文 .16、.06–.28、.20 一致。
- Table 7.5 的 90% 规则、目标剂量、正确选中率全部可复算；PDF 选中比例之和在 `+++++` 与 `−−−−+` 为 .996/.987，不是 1；原表未解释。
- Figure 7.1 的二次拟合系数为疗效 (0.3887, 0.3843, 0.1084)、毒性 (0.5754, 0.4356, 0.0966)；端点预测与图上的点接近。这些点是从图上目测的，不是原书数值。
- PLS/PCA 二维演示显示 $\rho=.3$ 时两方向差 32.2°；$\rho=.9$ 时只差 4.0°。这只是教学构造，不能替代真实 CPLS。
- 广义 probit 的 $\tau=1$ 例中，$\Pr(Y_E\le r)$ 从 .691 升到 .728 再降到 .709，证明非单调；$\tau=0$ 时严格单调。
- Table 7.2/7.3 的查表值逐格转录正确。

**没有做的事**：没有拟合 274 例历史数据的 EffToxCovs 模型；没有实现 CPLS 的 NIPALS/SIMPLS；没有模拟 60 例的两阶段试验；没有复算 Table 7.5 的真实效用（缺少联合分布）；没有复算 32 个模式的总体平均。这些数值是原书报告值，教程只做表内算术与可复算部分的核对。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 7.1　EffToxCovs 的模型项</div>
<p>写出 (7.3)–(7.5)，并回答：① 哪些项在历史数据与试验数据中都用？② 哪些项只属于试验药物？③ 为什么 $\beta$ 可以用历史信息性先验，而 $\alpha,\gamma$ 不能？④ 若漏掉 $\gamma_k$，在什么情况下设计会系统性地选错剂量？</p>
<details><summary>展开答案</summary>
<div><p>① 历史式 (7.4) 含 $\mu_{k,j}$、$\beta_kZ$、$\xi_{k,j}Z$；试验式 (7.5) 含 $f_k(x,\alpha_k)$、$\beta_kZ$、$x\gamma_kZ$。$\beta$ 与 $\psi$ 两项在历史与试验之间共享（$\psi$ 通过 (7.1) 的 copula 相关进入）。② $\alpha_k$（剂量主效应）与 $\gamma_k$（剂量–协变量交互）只属于试验药物。③ $\beta$ 描述“协变量与结局在任意治疗下的关系”，可从历史数据估计；$\alpha,\gamma$ 描述新药的剂量–反应，历史治疗不能提供信息，必须无信息。④ 若真实存在 $Z$ 与 $x$ 的交互而模型漏掉，则同一个 $Z$ 在不同剂量下的相对优劣会被错误估计；例如某标志物阳性患者在高剂量下疗效更好，漏掉交互会把他/她错误地分到低剂量。原书说模拟显示漏掉交互时方法可能表现很差。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.2　最小二乘界定函数</div>
<p>给定 $K=4$ 个点：$(\zeta_E,\underline\pi_E)=(-1.40,.06),(-1.00,.12)$ 与 $(-.35,.26),(.02,.40)$。① 求线性拟合 $a+b\zeta_E$；② 求二次拟合 $a+b\zeta_E+c\zeta_E^2$；③ 计算 $\zeta_E=-.70$ 处的线性与二次预测；④ 检查二次曲线在 $[-1.5,.1]$ 上是否落在 $[0,1]$。</p>
<details><summary>展开答案</summary>
<div><p>① 由 R 输出，线性系数为 $a=.3702$、$b=.2347$，即 $\hat\pi_E=.3702+.2347\zeta_E$。② 二次系数为 $a=.3887$、$b=.3843$、$c=.1084$。③ 线性预测 $=.3702+.2347(-.70)=.2059$；二次预测 $=.3887+.3843(-.70)+.1084(.49)=.1728$。④ 二次拟合在四个点上的预测为 .063、.113、.268、.396；端点 $-.1$ 约 .430（外推略高），在 $[-1.5,.1]$ 上未越界。线性拟合在差预后端更平（.042 对 .063），二次更贴合专家点。实际做设计时要显式检查 $0\le\hat\pi\le1$，不能只看拟合优度。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.3　可接受性判据的方向</div>
<p>某剂量给定 $Z$ 后的后验概率为：$\Pr(\pi_T(3)\ge.30)=.04$，$\Pr(\pi_E(3)\le.25)=.08$，$\Pr(\pi_E(2,3)\le.40)=.22$。设 $p_T=p_{E,3}=p_{E,2}=.10$。① 毒性是否可接受？② 疗效是否可接受？③ 剂量是否可接受？④ 若另一剂量的三个概率为 .12、.15、.08，结论如何？</p>
<details><summary>展开答案</summary>
<div><p>① 毒性可接受：$.04\le.10$。② 疗效可接受：两个判据用“或”，$.08\le.10$ 已经满足（虽然 $.22>.10$，但不需要两个都满足）。③ 剂量可接受：毒性与疗效都通过。④ 第二剂量：毒性 $.12>.10$，不通过；疗效通过（第二个判据 $.08\le.10$）；但剂量整体不可接受，因为毒性门控失败。关键点：疗效是两个判据的“或”，毒性是单独必须通过；不要把“或”当成“且”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.4　PR104 的查表与 None</div>
<p>用 Table 7.2 回答：① CRD&lt;52、SALV=2、年龄 70 推荐什么？② CRD≥52、SALV=2、年龄 40 推荐什么？③ CRD&lt;52、SALV=1、年龄 62 推荐什么？④ 为什么“None”不是“给最低剂量 1.1”？</p>
<details><summary>展开答案</summary>
<div><p>① 年龄 &gt;66、CRD&lt;52、SALV=2 → None。② 年龄 34–42、CRD≥52、SALV=2 → 2.2。③ 年龄 59–66、CRD&lt;52、SALV=1 → 1.6。④ None 表示该协变量谱下没有任何剂量同时通过疗效与毒性门控；按设计应方案外治疗。给 1.1 会违反“没有可接受剂量就不按方案治疗”的规则。原书 p.135 的试验执行步骤 1.1 明确写了这一点。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.5　6/41 与 0/17 的后验</div>
<p>先验 $\mathrm{Beta}(.5,.5)$。① 6/41 的后验均值、95% 可信区间与 $\Pr(\pi>.20)$；② 0/17 的同样三个量；③ 为什么 0/17 不能证明“真实缓解率为零”？④ 若后来 41 例中 6 例缓解，这与 0/17 的后验是否矛盾？</p>
<details><summary>展开答案</summary>
<div><p>① 后验 $\mathrm{Beta}(6.5,35.5)$：均值 .1548，95% 区间 .0635–.2770，$\Pr(\pi>.20)=.1980$。② $\mathrm{Beta}(.5,17.5)$：均值 .0278，95% 区间 0–.1355，$\Pr(\pi>.20)=.0055$。③ 0/17 只说明“在 17 例中未观察到缓解”，后验上限仍有 .1355；真实缓解率完全可能在 10% 左右。④ 不矛盾：6/41=14.6% 落在 0/17 后验的合理范围内；0/17 的设计判定是基于协变量特异的疗效下界，不是“真实 $\pi=0$”的证明。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.6　PLS 与 PCA 的区别</div>
<p>① 一句话说明 PLS 与 PCA 在构造成分时的根本区别；② 在二维二分类例子中，为什么 $\rho=.3$ 时 PLS 与 PCA 的方向差约 22°，而 $\rho=.9$ 时只差约 3°？③ CPLS 对分类反应做了什么额外处理？④ 为什么 CPLS 比“对哑变量做普通 PLS”更省成分？</p>
<details><summary>展开答案</summary>
<div><p>① PCA 只用协变量的方差，不看反应；PLS 用反应与协变量的协方差确定方向。② $\rho$ 小的时候，$Z_1,Z_2$ 的方差椭圆方向与“对 $Y$ 有预测力”的 $Z_1$ 方向差别大；$\rho$ 接近 1 时两个方向几乎重合。③ CPLS 把分类反应写成组别示性矩阵 $A_Y$，用 $R=ZQ$（$Q=Z'A_Y$）与 $A_Y$ 做典型相关分析。④ Indahl et al. (2009) 表明 CPLS 从前几个成分提取的信息比“哑编码 + 多元 PLS”更多，因此所需成分更少；对早期小样本尤其重要。注意：CPLS 不是“先 PCA 再回归”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.7　CPLS 的维数</div>
<p>设 $n=39$，$p=5$ 个生物标志物，反应 $Y$ 有 $s=3$ 个类别。① 写出 $Z,A_Y,Q,R,a,b,w,c_1$ 的维数；② 验证 $c_1=Zw$ 是 $n\times1$；③ 若 $Y$ 只有两个类别，CPLS 退化成什么？④ 为什么原书建议 $2\le q_E,q_T\le4$？</p>
<details><summary>展开答案</summary>
<div><p>① $Z$ 为 $39\times5$；$A_Y$ 为 $39\times3$；$Q=Z'A_Y$ 为 $5\times3$；$R=ZQ$ 为 $39\times3$；$a,b$ 为 $3\times1$；$w=Qa/\|Qa\|$ 为 $5\times1$；$c_1=Zw$ 为 $39\times1$。② $Z$ 的列是 $5\times1$ 的线性组合，乘 $w$ 得到每个患者的 1 个成分值，故 $39\times1$。③ 退化为传统 PLS。④ Nguyen 与 Rocke (2002) 在基因表达分类中发现 3–5 个 PLS 成分通常足够；原书为适应早期小样本，取更保守的 2–4 个。成分太少欠拟合，太多回到高维问题。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.8　潜变量模型的可识别性</div>
<p>① 说明为什么把 $\beta_T$、$\tau_{T,i}$、$\gamma_{T,l}$ 同乘常数 $c$ 不改变似然；② 固定 $\tau_{T,i}^2=1$ 后得到什么模型？③ 为什么疗效侧不直接照搬这个做法？④ $\tau=0$ 时广义累积 probit 变成什么？</p>
<details><summary>展开答案</summary>
<div><p>① 因为 $\Pr(Y_T\le l)=\Phi\{(\gamma_l-\zeta-W\beta)/\tau\}$，分子分母同乘 $c$ 后比值不变，切点与系数的尺度完全混杂。② 得到标准累积 probit (7.10)：$\Phi^{-1}\{\Pr(Y_T\le l)\}=\gamma_{T,l}-\zeta_i-W_{T,i}\beta_T$。③ 标准累积 probit 隐含剂量效应的随机序（单调），对毒性通常合理，但对靶向药的疗效可能非单调；所以令 $\tau_{E,i}=\exp(\tau x_{[i]})$，得到广义累积 probit，允许方差随剂量变、效应非单调。④ 退化为标准累积 probit。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.9　广义 probit 的非单调性</div>
<p>设 $\Phi^{-1}\{\Pr(Y_E\le r)\}=\eta(x)=(.5+x)e^{-x}$（$\tau=1$）。① 计算 $x=0,.25,.5,.75,1$ 处的 $\eta$ 与 $\Pr(Y_E\le r)$；② 最大值在哪？③ 与 $\tau=0$ 的 $\eta=.5-x$ 比较，说明为什么 $\tau$ 不能解释成“剂量斜率”；④ 这个例子对剂量–疗效关系意味着什么？</p>
<details><summary>展开答案</summary>
<div><p>① $\eta$：.500、.584、.607、.590、.552；$\Pr$：.691、.720、.728、.723、.709。② 在 $x=.5$ 附近最大，之后下降。③ $\tau=0$ 时 $\eta$ 从 .5 单调降到 -.5；$\tau=1$ 时先升后降，说明 $\tau$ 改变的是“方差随剂量变化的速率”，不是剂量效应的方向或斜率。④ 对靶向药，低剂量可能无效、高剂量可能因毒性/脱靶而疗效下降；广义 probit 允许这种非单调，而标准累积 probit 会强制单调。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.10　Table 7.5 的 90% 规则</div>
<p>用 Table 7.5 的四行真实效用，① 求每个模式的目标剂量；② 验证 PDF 的“正确选中率”是否等于目标剂量选中比例之和；③ 解释 `++++−` 的 PDF 与 EffToxCovs 几乎打平（.987 对 .986），而 `++−++` 差距很大（.786 对 .221）；④ 为什么不能把 .697/.775 与两行代表模式的结果直接对比？</p>
<details><summary>展开答案</summary>
<div><p>① `+++++`：max 54.39，90%=48.951，目标 1、2；`−−−−+`：max 25.75，90%=23.175，目标 1；`++++−`：max 74.18，90%=66.762，目标 4、5；`++−++`：max 57.07，90%=51.363，目标 2、3、4。② 是：`+++++` .720+.139=.859；`−−−−+` .923；`++++−` .107+.880=.987；`++−++` .100+.378+.308=.786。③ `++++−` 的目标剂量在剂量轴末端，两个设计都容易选到；`++−++` 的目标剂量在中间（2–4），而修改版 EffToxCovs 漏掉 $Z_4$ 的疗效交互，倾向选 5 号，故 PDF 优势大。④ .697/.775 是对全部 32 个模式逐一模拟后的平均，两个代表模式只是抽样的展示；不能由两行反推 32 行的平均，也不能把两个模式的差距当作总体差距。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 个体化剂量探索 | personalized dose finding | 用每位患者的 $Z$ 选择剂量 |
| 精准医学 | precision medicine | $Z$ 含生物标志物时的个体化 |
| 协变量 | covariate | 年龄、既往治疗、标志物等基线变量 |
| 预后变量 | prognostic variable | 与任意治疗下的结局都相关 |
| 预测性标志物 | predictive biomarker | 只对某类治疗/药物相关 |
| 历史数据 | historical data | $\mathcal H$，用于估 $\beta$ 的先验 |
| 信息性先验 | informative prior | $p(\beta,\psi\mid\mathcal H)$ |
| 无信息先验 | non-informative prior | $\alpha,\gamma$ 的先验 |
| 滋扰参数 | nuisance parameter | $\mu,\xi$ 等不直接用于决策的参数 |
| 边际后验 | marginal posterior | 对 $\mu,\xi$ 积分后的 $p(\beta,\psi\mid\mathcal H)$ |
| 剂量可接受性 | dose acceptability | (7.7)–(7.8) 的门控 |
| 界定函数 | bounding function | $\underline\pi_E(Z)$、$\overline\pi_T(Z)$ |
| 专家提炼 | elicitation | 请医生给界值/效用 |
| 代表协变量向量 | representative covariate vector | $Z^{(1)},\dots,Z^{(K)}$ |
| 可取度 | desirability | $\phi(\pi)$，在可接受集内排序 |
| 权衡等值线 | trade-off contour | EffTox 的 $C$ |
| Gaussian copula | Gaussian copula | (7.1) |
| probit 链接 | probit link | $\Phi^{-1}$ |
| 主效应 | main effect | 变量单独对线性项的贡献 |
| 交互作用 | interaction | $Z$ 与 $x$ 或 $Z$ 与历史治疗的联合效应 |
| 偏最小二乘 | partial least squares (PLS) | 用反应指导降维 |
| 规范偏最小二乘 | canonical PLS (CPLS) | PLS + 典型相关 |
| 典型相关 | canonical correlation | (7.9) |
| 成分 | component | $c_1=Zw$ |
| 缩减 | deflation | 去掉已解释信息 |
| NIPALS | NIPALS algorithm | 提取 PLS 成分的算法 |
| SIMPLS | SIMPLS algorithm | 另一种 PLS 算法 |
| 潜变量 | latent variable | $Y^*_{T,i},Y^*_{E,i}$ |
| 随机效应 | random effect | $\zeta_i\sim N(0,\sigma^2)$ |
| 累积 probit | cumulative probit | (7.10) |
| 广义累积 probit | generalized cumulative probit | (7.10a) |
| 离散参数 | dispersion parameter | $\tau$，方差随 $x$ 变化 |
| 切点 | cut-off | $\gamma_{T,l}$、$\gamma_{E,r}$ |
| 随机序 | stochastic ordering | 累积 probit 隐含的单调性 |
| 可识别性 | identifiability | 尺度混杂问题 |
| 效用 | utility | Table 7.4 |
| 后验期望效用 | posterior expected utility | $u(x,Z,\mathcal D_n)$ |
| 自适应随机化 | adaptive randomization (AR) | $\omega_n$ 加权 |
| 贝叶斯最优区间 | Bayesian optimal interval (BOIN) | 阶段 I 剂量递增 |
| 剂量限制性毒性 | dose-limiting toxicity (DLT) | 阶段 I 的二分类毒性 |
| 目标剂量 | target dose | 效用 ≥ 最优 90% 的剂量 |
| 正确选中率 | percentage of correct selection | Table 7.5 |
| 运行特性 | operating characteristics (OCs) | 模拟评价指标 |
| 方案外治疗 | off-protocol treatment | $\mathcal A(Z)$ 为空时 |
| 标志物模式 | biomarker pattern | 5 个 $+/-$ 的组合，共 32 种 |
| 共线性 | collinearity | 标志物高度相关 |
| 维数灾难 | curse of dimensionality | 协变量太多、样本太少 |
| 贝叶斯信息准则 | BIC | 历史数据模型比较 |

## 易错点

1. **把 $Z$ 只当分层变量**：只在分析时分层，不放进剂量分配规则，就不是个体化设计。本章要求 $Z$ 进入 $\eta_k$、可接受性界和 $\mathcal A_n(Z)$。
2. **用历史先验估计 $\alpha$ 或 $\gamma$**：$\alpha,\gamma$ 是试验药物参数，必须无信息；否则历史治疗会污染新药剂量–反应。
3. **把 $\underline\pi_E(Z)$、$\overline\pi_T(Z)$ 当常数**：它们随 $Z$ 变；预后差患者的界与预后好患者不同。
4. **拟合界函数不检查 $[0,1]$**：线性/二次 LS 可能越界；必须显式检查并调整函数形式。
5. **把 $\mathcal A_n(Z)$ 空集当“给最低剂量”**：空集应方案外治疗；给最低剂量违反设计。
6. **把单点可接受集当“默认最低剂量”**：单点就是唯一可接受剂量，按它给；不是“取最低”。
7. **忘了同一时点不同患者可有不同最优剂量**：这是个体化设计与传统设计的根本区别。
8. **把 Table 7.2 的假想剂量当实际试验结果**：Table 7.2 是 hypothetical；实际试验 17 例后弃用了 EffToxCovs。
9. **把 0/17 当“真实疗效为零”的证明**：0/17 后验上限仍有 .1355；设计的判定基于疗效下界，不是 $\pi=0$。
10. **混用 1.5 与 1.6、grams 与 mg/m²**：原书前后不一致；教程按 mg/m² 与 1.6 处理，Table 7.2/7.3 照录。
11. **把 CPLS 当 PCA**：CPLS 用 $A_Y$ 构造 $Q=Z'A_Y$，反应变量参与降维；PCA 不用反应。
12. **对 $Y_E$、$Y_T$ 共用一套成分**：两者预测标志物可能不同，应分别提取 $W_E$、$W_T$。
13. **潜变量模型不固定尺度**：$\beta_T,\tau_T,\gamma_T$ 可同乘常数，似然不变；必须设 $\tau_T^2=1$ 才可识别。
14. **把 $\tau$ 当剂量斜率**：$\tau$ 是方差随 $x$ 变化的离散参数；$\tau=0$ 才是标准 probit。
15. **由三条边际概率直接算 Table 7.5 的真实效用**：缺少 $Y_E$ 与 $Y_T$ 的联合分布/相关，不能算。
16. **把 90% 目标剂量当“唯一最优剂量”**：目标剂量是一组“与最优足够接近”的剂量，可以不止一个。
17. **把两个代表模式的平均当成 32 个模式的总体平均**：.697/.775 与 .589/.637 是跨 32 模式平均，不能由两行反推。

## 原书问题记录

62. **PR104 的剂量集合与单位前后不一致**（p.135 对 p.137；PDF 150 对 152）：p.135 写 “1.1, 1.5, 1.2, 3.0 grams/m²”；p.137 写 “{1.1, 1.6, 1.2, 3.0} mg/m²”；Table 7.2 用 1.6；p.137 又说 2.2 对任何患者不可接受，但 2.2 不在实际研究的剂量集。教程按 **mg/m²** 与 **1.6** 处理；Table 7.2/7.3 照录；2.2 只出现在假想表。
63. **p.135 的 $\eta_E$ 用了 $\beta_{T,2}$**（PDF 150）：疗效线性项应含 $\beta_{E,2}[SALV=2]$，原书印成 $\beta_{T,2}[SALV=2]$。教程按 $\beta_{E,2}$ 讲解。
64. **p.135 的 Figure 7.2 说明把毒性后验写成 $\beta_E$**（PDF 150）：原文 “$p(\pi_T(Z,\beta_E)\mid\mathcal H)$” 应为 $\beta_T$。教程写 $\beta_T$。
65. **p.143 的 $\Sigma_Y$ 疗效方差写成 $\exp(\tau x)+\sigma^2$**（PDF 158）：由 $\tau_{E,i}=\exp(\tau x_{[i]})$ 可知 $\tau^2_{E,i}=\exp(2\tau x)$，方差应为 $\exp(2\tau x)+\sigma^2$。教程写后者并在此标注。
66. **Figure 7.3 的 caption 只说 Toxicity probabilities**（p.146；PDF 161）：图中同时有 Eff 与 Tox 两行。教程 caption 写“毒性/疗效的主效应与交互”。
67. **p.146 的 “two randomly selected biomarkers $Z_1$ 和 $Z_3$”**（PDF 161）：比较设计中的协变量选择更像预先指定，原文未说明随机机制。教程照录“随机选定”并标疑点。
68. **Table 7.5 的 caption 说前三行是 $P(Y_T=3)$ 与 $P(Y_E=2\text{ or }3)$**（p.147；PDF 162）：表中实际分列 $P(Y_E=2)$、$P(Y_E=3)$，两者相加才是 $P(Y_E=2\text{ or }3)$。教程分列照录并给出和。
69. **Table 7.5 的真实效用不能由三条边际复算**（PDF 162）：缺少 $Y_E$ 与 $Y_T$ 的联合分布/相关；教程只核对 90% 规则与选中率，不声称复算真实效用。
70. **Table 7.5 的 PDF 选中比例前两行之和为 .996/.987**（PDF 162）：不是 1.000；原表未列 None/方案外比例。教程照录并标注，不擅自补 None。
71. **7.2 模拟未报告 $p_T,p_{E,3},p_{E,2}$ 的具体取值**（p.144–145；PDF 159–160）：只给 $\overline\pi_T=.3$、$\underline\pi_{E,2}=.4$、$\underline\pi_{E,3}=.25$；判据 (7.11)–(7.13) 的概率界值缺失，无法复现 Table 7.5 的可接受性。教程图 7.5 用共同 $p$ 作教学设定。
72. **32 个模式的平均正确选中率不能由两个代表模式复算**（p.148；PDF 163）：.697/.775 与 .589/.637 是跨全部 32 个模式的模拟平均。教程只报告原值，不反推。
73. **p.147 的 “20% higher” 是四舍五入**（PDF 162）：.859−.668=.191，约 19.1 个百分点；原书取整为 20%。教程写 19.1 并标注。
74. **Figure 7.1 只有图、没有数值表**（p.134；PDF 149）：教程坐标为按原图目测重画（±.01），不当作原书数据表引用。
75. **p.143 的 “2.5 probit 变化对应 .10→.89” 略不精确**（PDF 158）：$2\Phi^{-1}(.90)=2.563$，不是精确的 2.5；教程按“约 2.5”讲，不把它当精确等式。

## 复习清单

- [ ] 能说出“个体化剂量探索”与“精准医学”的区别，并各举一个 $Z$ 的例子。
- [ ] 能写出 EffToxCovs 的 $D_n$、$\mathcal H$、$\pi_{a,b}(\rho,Z,\theta)$ 记号。
- [ ] 能写出 Gaussian copula (7.1) 与 $\pi_{0,0}$ (7.2)，并说明 probit 下的简化。
- [ ] 能写出 (7.3)–(7.5)，标出 $\mu,\beta,\xi,\alpha,\gamma$ 各属于历史还是试验。
- [ ] 能解释“$\beta$ 共享”的假设，以及它何时会失效。
- [ ] 能说明为什么 $\beta,\psi$ 用信息性先验，$\alpha,\gamma$ 用无信息先验。
- [ ] 能写出 $p(\beta,\psi\mid\mathcal H)$ 与 (7.6)。
- [ ] 能解释 $\zeta_k(Z)=E(\beta_kZ\mid\mathcal H)$ 的含义。
- [ ] 能用 $K$ 对点做线性/二次 LS，并检查 $0\le\hat\pi\le1$。
- [ ] 能写出 (7.7)–(7.8)，并说明 $p_E,p_T$ 的方向。
- [ ] 能处理 $\mathcal A_n(Z)$ 的空集、单点、多点三种情况。
- [ ] 能写出设计构造的五步与试验执行的三步。
- [ ] 能解释“同一时点不同患者不同最优剂量”和“可接受性随 $\mathcal D_n$ 变化”。
- [ ] 能复述 PR104 的疾病、剂量、终点、274 例历史、三个协变量。
- [ ] 能读出 Table 7.1 的疗效/毒性趋势与四个界值。
- [ ] 能解释为什么权衡等值线 $(1,.55)$ 太浅，以及 $(1,.75)$ 如何修正。
- [ ] 能复述 17 例后的实际决策与 6/41 后验。
- [ ] 能解释 0/17 为什么不是“真实疗效为零”的证明。
- [ ] 能说出生物标志物场景的三个困难。
- [ ] 能说明为什么二分类疗效对细胞抑制性药物不够。
- [ ] 能写出 CPLS 的 $Q=Z'A_Y$、$R=ZQ$、(7.9)、$c_1=Zw$。
- [ ] 能解释 CPLS 与 PCA 的区别，以及二分类时退化为 PLS。
- [ ] 能写出潜变量模型、随机效应 $\zeta_i$ 与二元正态协方差。
- [ ] 能解释可识别性与 $\tau_T^2=1$。
- [ ] 能写出累积 probit (7.10) 与广义 probit (7.10a)，说明 $\tau$ 的作用。
- [ ] 能写出似然、$\mu_Y$、$\Sigma_Y$ 与先验。
- [ ] 能写出 (7.11)–(7.13)，说明疗效判据的“或”。
- [ ] 能写出 Table 7.4 效用与后验期望效用最优剂量。
- [ ] 能复述两阶段 BOIN + AR 算法与“不跳过未尝试剂量”。
- [ ] 能解释 Table 7.5 的 90% 目标剂量规则、正确选中率之和。
- [ ] 能解释 PDF 为什么在 `++−++` 上大幅优于 EffToxCovs，而在 `++++−` 上几乎打平。
- [ ] 能指出本章至少五处原书内部不一致，并说明教程如何处理。

> **下一讲**：[第 8 章　药物联合试验](08-combination-trials.html) —— 从“单药的个体化剂量”走向“二维剂量对的联合试验”：二元/有序联合结局、广义连续比与 Aranda–Ordaz 联系、mTOR 抑制剂三药联合、参数化剂量标准化与替代模型。




