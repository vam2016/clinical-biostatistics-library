# 第 11 章　随机截断

> “如果无论未来数据怎样，结论都已经注定，当然可以停；随机截断问的是更弱、也更实用的问题：结论虽未注定，但是不是已经足够可能？”——对原书第 11 章开篇论证的转述

## 学习目标

读完这一讲，你应该能够：

1. 区分**简单截断**与**随机截断**：前者不改变结论，只节省样本；后者用“未来结论的概率”提前停止，可能改变错误率。
2. 写出条件检验效能 (11.1) 的定义，并说明它是“给定当前数据、在假定 $\theta$ 下，参照检验最终拒绝 $H_0$ 的概率”。
3. 在典范联合分布下推导条件分布 (11.2) 与条件效能公式 (11.3)。
4. 陈述 Lan–Simon–Halperin 随机截断程序（SCP），并用鞅的可选停止定理证明 $\mathrm{I}$ 类错误上界 $\alpha/\gamma$。
5. 由 (11.3) 推出单侧 SCP 的停止边界 (11.4)–(11.5)，并解释 $\alpha/\gamma$ 为什么保守。
6. 写出双侧条件效能公式，理解图 11.3 的边界为什么在 $\gamma=0.5$ 时成为连续监测的 O'Brien–Fleming 程序。
7. 定义预测检验效能 (11.6)，在平坦先验下推出后验 (11.7)、预测分布 (11.8) 与闭式 (11.9)。
8. 写出预测效能边界 (11.10)–(11.11)，并解释为什么它比条件效能边界窄、$\mathrm{I}$ 类错误反而升高。
9. 说明无参数进路的 Brownian bridge 条件分布 (11.13)，并证明单侧情形与平坦先验预测效能完全等价。
10. 在带错误消耗有效性边界的成组序贯设计中计算条件效能：由 (11.20) 解未来边界，代入 (11.22)，并知道它在多次剩余分析时高估。
11. 读懂表 11.1 的 $\mathcal I_{\max}$ 与 $E_\theta(\mathcal I)$ 权衡，以及表 11.2 中“无效边界上的条件效能”为何在 $\hat\theta^{(k)}$ 下很低。
12. 复述生存案例的估计量、条件效能公式与三种随访情景的结论，并说明样本量调整后仍用固定样本检验的问题。

## 先修检查

- **第 2–3 章**：典范联合分布 (3.1)、$Z_k$ 与得分 $S_k=Z_k\sqrt{\mathcal I_k}$、独立增量、Armitage 递推。
- **第 5 章**：单侧检验、固定样本信息量 $\mathcal I_{f,1}=(z_\alpha+z_\beta)^2/\delta^2$、$(a_k,b_k)$ 边界。
- **第 6 章**：内楔、提前接受 $H_0$ 的停止规则。
- **第 8 章**：错误消耗 $f(t)=\min\{\alpha t^\rho,\alpha\}$、Ⅱ 类错误消耗 $g(t)=\min\{\beta t^{\rho_2},\beta\}$、非约束性无效边界。
- **第 9–10 章**：停止后的推断、重复置信区间；本章会再次遇到“看了多次之后如何解释”的问题。
- **基础**：条件分布、鞅与可选停止定理、贝叶斯后验、Brownian bridge 的直观。

> **教学补充：本章的主线是“换一个条件概率”。** 固定样本检验只问“如果 $\theta$ 是真的，长期重复实验会怎样”；随机截断问“**已经看到这些数据**，如果继续到终点，结论会怎样”。前者是边际概率，后者是条件概率。三种进路的差别，只在于如何选 $\theta$：条件效能选一个固定值，预测效能对 $\theta$ 取后验平均，无参数进路则对“参照检验最终接受 $H_0$”这一事件取条件。

---

## 11.1 从简单截断到随机截断

### 11.1.1 简单截断：结论不变，样本更省

原书用一个工业验收抽样的例子开场。一批产品中不合格品比例未知；固定样本方案是抽 $n$ 件，若不合格品少于 $c$ 件则接收。简单截断版本按序贯方式抽样：

- 一旦不合格品数达到 $c$，无论剩余样本怎样，整批都会被拒绝；
- 一旦合格品数达到 $n-c+1$，无论剩余样本怎样，整批都会被接收。

此时结论已经“不可避免”，可以立即停止。两条规则给出的最终判断与固定样本方案**逐路径相同**，因此操作特性（OC）完全一样，但期望样本量更小。任何“每个新观测的贡献有界”的固定样本检验都可以这样截断，例如 Wilcoxon 秩和检验和其他非参数检验；参见 Alling (1963)、Halperin & Ware (1974)。

> **作者观点：** 简单截断是“免费的午餐”——不改变任何错误概率，只节省样本。它的限制是：必须存在一个**有限**的、可枚举的“结论已定”区域。正态观测的取值无界，单个观测可以把统计量推得很远，因此不存在这样的有限区域。

### 11.1.2 随机截断：结论未必注定，但已足够可能

当结局无界，或希望进一步节省样本时，可以使用**随机截断**（stochastic curtailment）：在任一阶段，如果给定当前数据后某个决定虽然并非不可避免、但已经**极有可能**，就停止。

“极有可能”需要量化，于是产生三种进路：

| 进路 | 条件概率中的 $\theta$ | 代表文献 | 本章小节 |
|---|---|---|---|
| 条件检验效能 | 指定一个固定值 $\theta_0$、$\theta_1$ 或 $\hat\theta^{(k)}$ | Lan, Simon & Halperin (1982) | 11.2 |
| 预测检验效能 | 对 $\theta$ 的后验分布积分 | Herson (1979); Spiegelhalter et al. (1986) | 11.3 |
| 无参数 | 不指定 $\theta$，对“参照检验最终接受”取条件 | Jennison (1992) | 11.4 |

三者的共同点是：都先指定一个**参照检验** $\mathcal T$（通常是固定样本检验，也可以是成组序贯检验），再计算“如果继续到 $\mathcal T$ 的终点，$\mathcal T$ 会拒绝 $H_0$ 的概率”。

> **教学补充：** 随机截断不是“期中分析”的同义词。成组序贯设计事先规定边界，用 $\mathrm{I}$ 类错误消耗控制整体错误率；随机截断则是**根据条件概率临时决定是否继续**。前者是设计，后者是监查工具。两者可以叠加：在成组序贯试验中，用条件效能给监查委员会一条非正式的无效率指导（11.5 节）。

---

## 11.2 条件检验效能进路

### 11.2.1 定义

设感兴趣的参数为 $\theta$。我们要么做双侧检验 $H_0:\theta=\theta_0$ 对 $\theta\ne\theta_0$，要么做单侧检验 $H_0:\theta\le\theta_0$ 对 $\theta>\theta_0$。先指定参照检验 $\mathcal T$，它在 $\theta=\theta_0$ 处的 $\mathrm{I}$ 类错误为 $\alpha$，在 $\theta_1$（单侧）或 $\theta_1,\theta_2$（双侧）处的功效为 $1-\beta$。第 $k$ 次期中分析已累积数据 $D(k)$。**条件检验效能**定义为

\[
p_k(\theta,D(k))=\Pr_\theta\{\mathcal T\ \text{最终拒绝}\ H_0\mid D(k)\}.
\tag{11.1}
\]

当条件事件清楚时，简写为 $p_k(\theta)$。几个特殊点：

- $k=0$：没有数据，$p_0(\theta)$ 就是通常的功效函数；
- 试验按原计划结束：条件概率非 0 即 1；
- 期中阶段：$p_k(\theta)$ 是 $\theta$ 的函数，特别关注 $\theta_0$、$\theta_1$（双侧还有 $\theta_2$）以及当前 MLE $\hat\theta^{(k)}$ 处的值。

条件效能函数是**与临床研究者沟通**的工具。入组缓慢时，它可以说明“按目前速度，最终显著性概率会降到多少”；数据不利时，它可以帮助决定是否放弃。反过来，条件效能很高时，也可以支持带着阳性结果提前终止——11.6 节的生存案例就是这种“正向截断”。

> **教学补充：** $p_k(\theta)$ 是频率学派的条件概率，不是“$H_1$ 为真的后验概率”。它回答的是：“**假如**真实效应是 $\theta$，那么在已经观察到这些数据的前提下，最终检验会拒绝 $H_0$ 的机会有多大？”把 $p_k(\hat\theta^{(k)})$ 直接读成“成功的概率”会忽略 $\hat\theta^{(k)}$ 本身的不确定性。

### 11.2.2 Lan–Simon–Halperin 随机截断程序

$p_k(\theta_0)$ 很高，说明即使 $H_0$ 为真，参照检验也很可能拒绝。Lan, Simon & Halperin (1982) 由此提出正式规则：给定常数 $\gamma\in(0.5,1)$，若

\[
p_k(\theta_0)\ge\gamma,
\]

则在第 $k$ 阶段停止并拒绝 $H_0$。推荐 $\gamma=0.8$ 或 $0.9$。类似地：

- 单侧检验：若 $1-p_k(\theta_1)\ge\gamma'$，可提前停止并接受 $H_0$；
- 双侧检验：若 $1-p_k(\theta_1)\ge\gamma'$ 且 $1-p_k(\theta_2)\ge\gamma'$，可提前接受 $H_0$。

这里 $\gamma'$ 是另一个介于 0.5 与 1 的常数。量 $1-p_k(\theta_1)$ 被称为**无效性指数**（futility index；Ware, Muller & Braunwald, 1985）。

**错误率上界。** 这些规则会提高错误率，因为参照检验的最终决定有时会被“提前猜中”。把按上述规则形式定义的检验称为**随机截断程序**（stochastically curtailed procedure, SCP）。其 $\mathrm{I}$ 类错误不超过 $\alpha/\gamma$。证明用鞅：

首先设 $\gamma'=1$，即没有提前接受 $H_0$。令 $\nu$ 为参照检验 $\mathcal T$ 的停止时间（允许 $\mathcal T$ 本身是序贯检验），SCP 的停止时间为

\[
\tau=\min\bigl(\nu,\ \min\{k:p_k(\theta_0)\ge\gamma\}\bigr).
\]

可以证明 $\{p_k(\theta_0);k=1,2,\ldots\}$ 关于由 $\{D(1),D(2),\ldots\}$ 生成的滤子是鞅；事实上它是 Doob 鞅的一个例子（Grimmett & Stirzaker, 2020, p. 392, 546）。由可选停止定理，

\[
E_{\theta_0}\{p_\tau(\theta_0)\}=E_{\theta_0}\{p_0(\theta_0)\}=p_0(\theta_0)=\alpha.
\]

另一方面，由 $\tau$ 的定义，

\[
E_{\theta_0}\{p_\tau(\theta_0)\}\ge\gamma\,\Pr_{\theta_0}\{p_k(\theta_0)\ge\gamma\ \text{对某个}\ k\le\nu\}
=\gamma\,\Pr_{\theta_0}\{\text{SCP 拒绝}\ H_0\}.
\]

两式合并即得

\[
\Pr_{\theta_0}\{\text{SCP 拒绝}\ H_0\}\le\frac{\alpha}{\gamma}.
\]

若 $\gamma'<1$，一部分原本会以拒绝 $H_0$ 结束的试验会提前停止并接受 $H_0$，$\mathrm{I}$ 类错误只会更小，因此上界仍成立。类似论证给出 $\mathrm{II}$ 类错误上界 $\beta/\gamma'$，其中 $\beta$ 是参照检验的 $\mathrm{II}$ 类错误。

> **作者观点：** 这些上界提示我们可以**反推设计**：若希望 SCP 的 $\mathrm{I}$、$\mathrm{II}$ 类错误分别不超过 $\alpha,\beta$，可把参照检验设计成 $\mathrm{I}$ 类错误 $\alpha\gamma$、在 $\theta_1$ 处功效 $1-\beta\gamma'$（双侧在 $\theta_1,\theta_2$ 处同时满足）。代价是提高最终信息量 $\mathcal I_K$。

> **教学补充：$\alpha/\gamma$ 是上界，不是实际错误率。** 若期中分析的时点事先固定，可以用数值积分算出精确错误率，通常远低于 $\alpha/\gamma$，并可导出较窄的边界。$\alpha/\gamma$ 的价值在于：即使分析时点是**数据依赖的、未计划的**，上界仍然成立。这正是随机截断相对于固定成组序贯设计的优势。

### 11.2.3 条件效能的计算

设相继分析给出 $Z_1,\ldots,Z_K$，在信息量 $\mathcal I_1,\ldots,\mathcal I_K$ 下服从典范联合分布 (3.1)。由于 $Z_k$ 是第 $k$ 阶段关于 $\theta$ 的充分统计量，(11.1) 中的 $D(k)$ 可以用 $Z_k$ 代替。

先看单侧固定样本参照检验：$H_0:\theta\le0$，$\mathrm{I}$ 类错误 $\alpha$，在 $\theta_1=\delta$ 处功效 $1-\beta$，最终信息量 $\mathcal I_K=\mathcal I_{f,1}$。参照检验在最终阶段当 $Z_K\ge z_\alpha$ 时拒绝 $H_0$，否则接受。这里 $z_\alpha=\Phi^{-1}(1-\alpha)$。对 $k=1,\ldots,K-1$，给定 $Z_k=z_k$，

\[
Z_K\mid Z_k=z_k\;\sim\;N\!\left(z_k\sqrt{\frac{\mathcal I_k}{\mathcal I_K}}
+\frac{\theta(\mathcal I_K-\mathcal I_k)}{\sqrt{\mathcal I_K}},\;
1-\frac{\mathcal I_k}{\mathcal I_K}\right).
\tag{11.2}
\]

因此条件效能为

\[
p_k(\theta)=\Phi\!\left(
\frac{z_k\sqrt{\mathcal I_k}-z_\alpha\sqrt{\mathcal I_K}
+\theta(\mathcal I_K-\mathcal I_k)}{\sqrt{\mathcal I_K-\mathcal I_k}}
\right).
\tag{11.3}
\]

**原书例子。** 取 $\alpha=0.025$、$\mathcal I_K=262.7$，固定样本参照检验在 $\theta=\delta=0.2$ 处功效 0.9。已取一半观测，$\mathcal I_k=131.3$，当前 MLE $\hat\theta^{(k)}=-\delta/2=-0.1$，故 $z_k=-0.1\sqrt{131.3}=-1.146$。由 (11.3)：

- 在 $\theta=0.2$ 处，条件效能约 $0.052$；
- 在 $\theta=0$ 处，约 $4.4\times10^{-5}$；
- 在 $\theta=0.1$ 处，约 $0.0028$。

也就是说，原本 0.9 的功效，在看到“方向相反、但还不算极端”的期中数据后，掉到约 5%。图 11.1 把无条件功效曲线（实线）与这条条件效能曲线（虚线）画在一起。

### 交互演示：图 11.1　条件效能与无条件功效

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 11.1　固定样本参照检验的条件效能</p>
    <p class="viz-sub">参照检验：单侧 $\alpha=0.025$、$\mathcal I_K=262.7$、在 $\delta=0.2$ 处功效 0.9。拖动 $\hat\theta^{(k)}$ 与信息分数，观察条件效能曲线如何随期中数据移动。数值按 (11.3) 实时计算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c11-that">当前估计 $\hat\theta^{(k)}$ <output id="c11-that-out">-0.10</output></label>
        <input type="range" id="c11-that" min="-0.20" max="0.20" step="0.01" value="-0.10">
      </div>
      <div class="ctl">
        <label for="c11-frac">信息分数 $\mathcal I_k/\mathcal I_K$ <output id="c11-frac-out">0.50</output></label>
        <input type="range" id="c11-frac" min="0.20" max="0.80" step="0.01" value="0.50">
      </div>
    </div>
    <div id="fig11-1"></div>
    <div class="viz-readout" id="c11-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>无条件下参照检验功效</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>给定 $Z_k=z_k$ 的条件效能</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig11-1");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var that = document.getElementById("c11-that");
    var frac = document.getElementById("c11-frac");
    var thatOut = document.getElementById("c11-that-out");
    var fracOut = document.getElementById("c11-frac-out");
    var readout = document.getElementById("c11-readout");
    var IK = 262.7;
    function cp(th, thhat, f) {
      var Ik = f * IK, zk = thhat * Math.sqrt(Ik);
      return S.pnorm((zk * Math.sqrt(Ik) - 1.96 * Math.sqrt(IK) + th * (IK - Ik)) / Math.sqrt(IK - Ik));
    }
    function draw() {
      var thhat = parseFloat(that.value), f = parseFloat(frac.value);
      thatOut.textContent = thhat.toFixed(2);
      fracOut.textContent = f.toFixed(2);
      var xs = [], un = [], co = [];
      for (var i = 0; i <= 220; i++) {
        var th = -0.4 + i * 0.9 / 220;
        xs.push(th); un.push(S.pnorm(th * Math.sqrt(IK) - 1.96)); co.push(cp(th, thhat, f));
      }
      var chart = new S.Chart(host, {
        height: 330, xLabel: "θ", yLabel: "检验效能",
        margin: { top: 18, right: 24, bottom: 48, left: 72 },
        xDomain: [-0.4, 0.5], yDomain: [0, 1], yTicks: 5, xTicks: 6
      });
      chart.setScales(xs, un).axes();
      chart.line(xs.map(function (x, i) { return [x, un[i]]; }), { color: "var(--series-1)", width: 2.2 });
      chart.line(xs.map(function (x, i) { return [x, co[i]]; }), { color: "var(--series-2)", width: 2.2, dash: "6 4" });
      chart.dots([[thhat, cp(thhat, thhat, f)]], { color: "var(--series-2)", r: 5 });
      chart.hline(0.8, { dash: "3 4", label: "0.8" });
      var a = cp(0, thhat, f), b = cp(0.2, thhat, f), c = cp(thhat, thhat, f);
      chart.vline(thhat, { dash: "2 4", label: "θ̂" });
      readout.innerHTML = "在 θ=0 处：$p_k=" + a.toFixed(5) + "$；在 θ=0.2 处：$p_k=" + b.toFixed(4) +
        "$；在 θ=θ̂ 处：$p_k=" + c.toFixed(4) + "$。无条件下 θ=0.2 处功效为 0.900。";
    }
    [that, frac].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图要点：** 条件效能曲线在某个 $\theta$ 处穿过 0.5，但那个位置由当前 $z_k$ 与剩余信息共同决定，不一定等于 $\hat\theta^{(k)}$；本例的 $\hat\theta^{(k)}=-0.1$ 远离 0.5 的位置。曲线的斜率由剩余信息 $\mathcal I_K-\mathcal I_k$ 决定，而不是由当前信息 $\mathcal I_k$ 决定。期中信息越少（$f$ 越小），剩余信息越多，曲线越平；这就是为什么早期数据对最终结论的“预测力”有限。

### 11.2.4 停止边界

把 (11.3) 代入 $p_k(\theta_0)\ge\gamma$，解出 $Z_k$，得到单侧 SCP 的拒绝边界：

\[
Z_k\ge z_\alpha\sqrt{\frac{\mathcal I_K}{\mathcal I_k}}
+z_{1-\gamma}\sqrt{\frac{\mathcal I_K-\mathcal I_k}{\mathcal I_k}}.
\tag{11.4}
\]

类似地，由 $p_k(\theta_1)\le1-\gamma'$ 得到接受 $H_0$ 的边界：

\[
Z_k\le z_\alpha\sqrt{\frac{\mathcal I_K}{\mathcal I_k}}
-z_{1-\gamma'}\sqrt{\frac{\mathcal I_K-\mathcal I_k}{\mathcal I_k}}
-\frac{\delta(\mathcal I_K-\mathcal I_k)}{\sqrt{\mathcal I_k}}.
\tag{11.5}
\]

这里沿用原书记号 $z_p=\Phi^{-1}(1-p)$，所以 $z_{1-\gamma}=\Phi^{-1}(\gamma)>0$（当 $\gamma>0.5$）。

取 $\alpha=0.025$、$1-\beta=0.9$、$\delta=0.2$、$\mathcal I_K=262.7$、$\gamma=\gamma'=0.8$，边界如图 11.2。无论期中分析怎样安排，这个程序的 $\mathrm{I}$ 类错误不超过 $0.025/0.8=0.03125$，在 $\theta=0.2$ 处的功效至少为 $1-(0.1/0.8)=0.875$。

| 信息分数 $t=\mathcal I_k/\mathcal I_K$ | 拒绝下界（上边界） | 接受上界（下边界） |
|---:|---:|---:|
| 0.25 | 5.378 | −2.400 |
| 0.50 | 3.613 | −0.362 |
| 0.75 | 2.749 | 0.841 |
| 1.00 | 1.960 | 1.960 |

> **教学补充：** 表里的上下边界来自本章 R 脚本，与图 11.2 一致。注意 $t=1$ 时上下边界重合于 1.96：最终分析没有“继续”选项，只有拒绝或接受。早期上边界很宽（$t=0.25$ 时 5.38），因为要用很少的信息达到 $p_k(0)\ge0.8$；这意味着随机截断在早期**不容易**因有效而停，反而容易因无效而停（下边界为负）。

**双侧情形。** 设参照检验为双侧固定样本检验 $H_0:\theta=0$，$\mathrm{I}$ 类错误 $\alpha$，在 $\theta=\pm\delta$ 处功效 $1-\beta$，最终信息量 $\mathcal I_K=\mathcal I_{f,2}$，当 $|Z_K|\ge z_{\alpha/2}$ 时拒绝。条件效能为

\[
p_k(\theta)=\Phi\!\left(
\frac{z_k\sqrt{\mathcal I_k}-z_{\alpha/2}\sqrt{\mathcal I_K}
+\theta(\mathcal I_K-\mathcal I_k)}{\sqrt{\mathcal I_K-\mathcal I_k}}
\right)
+\Phi\!\left(
\frac{-z_k\sqrt{\mathcal I_k}-z_{\alpha/2}\sqrt{\mathcal I_K}
-\theta(\mathcal I_K-\mathcal I_k)}{\sqrt{\mathcal I_K-\mathcal I_k}}
\right).
\]

若只用 $p_k(0)\ge\gamma$ 定义拒绝规则，则 SCP 的 $\mathrm{I}$ 类错误至多 $\alpha/\gamma$。图 11.3 是 $\alpha=0.05$、$\mathcal I_K=262.7$、$\gamma=0.8$ 的边界；它最初很宽，随后以类似 O'Brien–Fleming 的方式收敛。特别地，当 $\gamma=0.5$ 时，这个 SCP 是 O'Brien–Fleming 程序的连续监测版本，也与 Samuel-Cahn (1980) 的检验一致；相关提议见 Chatterjee & Sen (1973)、Davis (1978)、Koziol & Petkau (1978)。

> **作者观点：** 若在双侧情形再加入 $1-p_k(\delta)$ 与 $1-p_k(-\delta)$ 都很大的提前接受规则，SCP 就会出现内楔，和第 6 章的检验类似。图 11.3 刻意没有加内楔，以便与第 2 章的纯拒绝边界比较。

### 交互演示：图 11.2　条件效能边界与预测效能边界

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 11.2　同一参照检验下的两类随机截断边界</p>
    <p class="viz-sub">单侧、$\alpha=0.025$、$\mathcal I_K=262.7$、$\delta=0.2$。实线为条件效能 SCP 的 (11.4)–(11.5)，虚线为预测效能/无参数进路的 (11.10)–(11.11)。拖动 $\gamma=\gamma'$ 观察两条继续域的相对宽度。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c11-gamma">截断参数 $\gamma=\gamma'$ <output id="c11-gamma-out">0.80</output></label>
        <input type="range" id="c11-gamma" min="0.55" max="0.95" step="0.01" value="0.80">
      </div>
    </div>
    <div id="fig11-2"></div>
    <div class="viz-readout" id="c11b-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>条件效能边界</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>预测效能 / 无参数边界</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig11-2");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var gam = document.getElementById("c11-gamma");
    var out = document.getElementById("c11-gamma-out");
    var readout = document.getElementById("c11b-readout");
    var IK = 262.7, delta = 0.2, za = 1.96;
    function bounds(g) {
      var up = [], lo = [], pu = [], pl = [], z = S.qnorm(g);
      for (var i = 0; i <= 90; i++) {
        var t = 0.2 + 0.8 * i / 90;
        var cpU = za / Math.sqrt(t) + z * Math.sqrt((1 - t) / t);
        var cpL = za / Math.sqrt(t) - z * Math.sqrt((1 - t) / t) - delta * Math.sqrt(IK) * (1 - t) / Math.sqrt(t);
        var prU = za * Math.sqrt(t) + z * Math.sqrt(t * (1 - t));
        var prL = za * Math.sqrt(t) - z * Math.sqrt(t * (1 - t));
        up.push([t, cpU]); lo.push([t, cpL]); pu.push([t, prU]); pl.push([t, prL]);
      }
      return { up: up, lo: lo, pu: pu, pl: pl };
    }
    function draw() {
      var g = parseFloat(gam.value);
      out.textContent = g.toFixed(2);
      var b = bounds(g);
      var chart = new S.Chart(host, {
        height: 340, xLabel: "信息分数 t", yLabel: "Z 边界",
        margin: { top: 18, right: 24, bottom: 48, left: 72 },
        xDomain: [0.2, 1], yDomain: [-3.5, 6.5], xTicks: 5, yTicks: 6
      });
      chart.setScales(b.up.map(function (p) { return p[0]; }), [-3.5, 6.5]).axes();
      chart.hline(0, { dash: "3 4" });
      chart.line(b.up, { color: "var(--series-1)", width: 2.2 });
      chart.line(b.lo, { color: "var(--series-1)", width: 2.2 });
      chart.line(b.pu, { color: "var(--series-2)", width: 2.2, dash: "6 4" });
      chart.line(b.pl, { color: "var(--series-2)", width: 2.2, dash: "6 4" });
      var t = 0.5;
      var cpU = za / Math.sqrt(t) + S.qnorm(g) * Math.sqrt((1 - t) / t);
      var cpL = za / Math.sqrt(t) - S.qnorm(g) * Math.sqrt((1 - t) / t) - delta * Math.sqrt(IK) * (1 - t) / Math.sqrt(t);
      var prU = za * Math.sqrt(t) + S.qnorm(g) * Math.sqrt(t * (1 - t));
      var prL = za * Math.sqrt(t) - S.qnorm(g) * Math.sqrt(t * (1 - t));
      readout.innerHTML = "在 $t=0.5$：条件效能继续域为 $(" + cpL.toFixed(2) + "," + cpU.toFixed(2) +
        ")$，预测/无参数继续域为 $(" + prL.toFixed(2) + "," + prU.toFixed(2) + ")$。" +
        "预测边界窄得多，因此 I 类错误会高于 α/γ。";
    }
    gam.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图要点：** 预测/无参数边界在 $t$ 较小时明显更窄，两条边界甚至可能把 0 包在中间。窄边界意味着更容易提前停止，也意味着更高的错误率。原书数值：单侧预测效能、四次等间距分析时 $\mathrm{I}$ 类错误 0.066，$\mathrm{II}$ 类错误 0.155；双侧预测效能 $\mathrm{I}$ 类错误 0.147，$\mathrm{II}$ 类错误 0.076。无参数双侧为 0.146 与 0.077。

---

## 11.3 预测检验效能进路

### 11.3.1 动机

条件效能的一个批评是：它依赖的 $\theta$ 未必得到当前数据支持。为了拒绝 $H_0$ 而停止，要看 $p_k(\theta_0)$；但当数据已经偏向拒绝时，$\theta_0$ 本身不太可能是真值。与其在一个不可信的 $\theta$ 上计算，不如把 $\theta$ 的不确定性显式地平均掉。

设 $\pi\{\theta\mid D(k)\}$ 是给定先验与截至第 $k$ 次分析的数据后 $\theta$ 的后验密度。**预测检验效能**定义为

\[
P_k(D(k))=\int p_k(\theta,D(k))\,\pi\{\theta\mid D(k)\}\,d\theta.
\tag{11.6}
\]

它是条件效能在后验分布下的加权平均。与条件效能一样，它可用于正式停止规则：$P_k\ge\gamma$ 时拒绝 $H_0$，$P_k\le1-\gamma'$ 时接受 $H_0$。

### 11.3.2 平坦先验下的闭式

回到单侧固定样本参照检验：$\mathrm{I}$ 类错误 $\alpha$，在 $\theta=\delta$ 处功效 $1-\beta$，$\mathcal I_K=\mathcal I_{f,1}$，$Z_K\ge z_\alpha$ 时拒绝。取非正常平坦先验 $\pi(\theta)=1$ 表示初始无知。第 $k$ 次分析、MLE 为 $Z_k/\sqrt{\mathcal I_k}$ 时，后验为

\[
\theta\mid Z_k=z_k\;\sim\;N\!\left(\frac{z_k}{\sqrt{\mathcal I_k}},\ \frac{1}{\mathcal I_k}\right),
\tag{11.7}
\]

并且

\[
Z_K\mid Z_k=z_k\;\sim\;N\!\left(\frac{z_k\sqrt{\mathcal I_K}}{\sqrt{\mathcal I_k}},\ 
\frac{\mathcal I_K-\mathcal I_k}{\mathcal I_k}\right).
\tag{11.8}
\]

注意 (11.8) 是**对 $\theta$ 积分之后**的预测分布，不是给定 $\theta$ 的条件分布。若给定 $\theta$，方差是 (11.2) 中的 $1-\mathcal I_k/\mathcal I_K$；把 $\theta\mid Z_k$ 的不确定性也算进去，方差变为 $(\mathcal I_K-\mathcal I_k)/\mathcal I_k$。两者不要混用：条件效能 (11.3) 用前者，预测效能 (11.9) 用后者。

把 (11.7) 代入 (11.6) 完成积分，或直接从 (11.8) 出发，得到

\[
P_k=\Phi\!\left(
\frac{z_k\sqrt{\mathcal I_K}-z_\alpha\sqrt{\mathcal I_k}}
{\sqrt{\mathcal I_K-\mathcal I_k}}
\right).
\tag{11.9}
\]

与 (11.3) 在 $\theta=\hat\theta$ 处的值相比，(11.9) 的自变量乘以了因子 $\sqrt{\mathcal I_k/\mathcal I_K}$。因此，当自变量为正时，预测效能**小于**在 $\theta=\hat\theta$ 处的条件效能；这正是“对 $\theta$ 的不确定性打折”的效果。

> **教学补充：** 可用一个极端例子记住这个因子。若 $\mathcal I_k/\mathcal I_K=0.25$，预测效能的自变量只有条件效能的一半左右；即使当前估计很乐观，预测效能也不会那么高。数据越少，折扣越大。

### 11.3.3 边界与错误率

由 $P_k\ge\gamma$ 与 $P_k\le1-\gamma'$ 解出 $Z_k$：

\[
\text{拒绝 }H_0:\quad
Z_k\ge z_\alpha\sqrt{\frac{\mathcal I_k}{\mathcal I_K}}
+z_{1-\gamma}\sqrt{\frac{\mathcal I_K-\mathcal I_k}{\mathcal I_K}},
\tag{11.10}
\]

\[
\text{接受 }H_0:\quad
Z_k\le z_\alpha\sqrt{\frac{\mathcal I_k}{\mathcal I_K}}
-z_{1-\gamma'}\sqrt{\frac{\mathcal I_K-\mathcal I_k}{\mathcal I_K}}.
\tag{11.11}
\]

与原书图 11.2 的条件效能边界相比，这两条边界在相同 $\gamma,\gamma'$ 下窄得多。原因不是“预测效能更准”，而是：条件效能固定在 $\theta_0$ 或 $\delta$ 上计算，预测效能则使用由数据估计的 $\theta$，因此同一 $\gamma$ 对应的 $Z_k$ 阈值更低。

窄边界更容易提前停止，错误率也随之升高。Lan–Simon–Halperin 的鞅论证**不能**直接用于预测效能，因为 $P_k$ 一般不是鞅。原书用第 31 章的数值方法计算：四次等间距分析下，单侧预测效能的 $\mathrm{I}$ 类错误为 0.066，$\mathrm{II}$ 类错误（在 $\theta=0.2$）为 0.155。可以通过增大 $\gamma,\gamma'$ 或一开始就把参照检验设计得更保守（提高 $\mathcal I_K$）来控制。

**双侧情形。** 参照检验 $\mathcal I_K=\mathcal I_{f,2}$，$|Z_K|\ge z_{\alpha/2}$ 时拒绝。$P_k\ge\gamma$ 等价于

\[
\Phi\!\left(
\frac{|z_k|\sqrt{\mathcal I_K}-z_{\alpha/2}\sqrt{\mathcal I_k}}
{\sqrt{\mathcal I_K-\mathcal I_k}}
\right)
+\Phi\!\left(
\frac{-|z_k|\sqrt{\mathcal I_K}-z_{\alpha/2}\sqrt{\mathcal I_k}}
{\sqrt{\mathcal I_K-\mathcal I_k}}
\right)\ge\gamma.
\tag{11.12}
\]

取 $\gamma=0.8$、$\alpha=0.05$、$\mathcal I_K=262.7$，边界如图 11.5。四次等间距分析下，$\mathrm{I}$ 类错误 0.147，在 $\theta=\pm0.2$ 处 $\mathrm{II}$ 类错误 0.076；功效高于参照检验，但这是以高 $\mathrm{I}$ 类错误换来的。原书指出，若再加入 $P_k\le1-\gamma'$ 的提前接受规则，边界会出现内楔，和第 6 章类似。

---

## 11.4 无参数进路

### 11.4.1 问题：不指定 $\theta$ 也能截断吗？

前两种进路都需要 $\theta$：条件效能选一个固定值，预测效能选一个先验。Jennison (1992) 提出第三种方法，完全不需要指定 $\theta$。Xiong (1995)、Tan & Xiong (1996)、Tan, Xiong & Kutner (1998) 将其发展为“序贯条件概率比检验”和“反向随机截断”。

设 $Z_1,\ldots,Z_K$ 服从典范联合分布，参照检验为固定样本单侧检验：$\mathrm{I}$ 类错误 $\alpha$，在 $\theta=\delta$ 处功效 $1-\beta$，$\mathcal I_K=\mathcal I_{f,1}$，$Z_K\ge z_\alpha$ 时拒绝 $H_0:\theta\le\theta_0$。第 $k$ 阶段信息量为 $\mathcal I_k$，观测到 $Z_k=z$。问：

> 如果参照检验最终会**接受** $H_0$，那么在阶段 $k$ 观测到 $Z_k\ge z$ 的可能性有多大？

这引导我们考虑

\[
\sup_{\tilde z\le z_\alpha}\Pr\{Z_k\ge z\mid Z_K=\tilde z\}
=\Pr\{Z_k\ge z\mid Z_K=z_\alpha\}
=1-\tilde p_k(z).
\]

类似地，“若参照检验最终拒绝 $H_0$，观测到 $Z_k\le z$ 的概率”至多为

\[
\sup_{\tilde z\ge z_\alpha}\Pr\{Z_k\le z\mid Z_K=\tilde z\}
=\Pr\{Z_k\le z\mid Z_K=z_\alpha\}
=\tilde p_k(z).
\]

### 11.4.2 Brownian bridge 与显式边界

令 $S_k=Z_k\sqrt{\mathcal I_k}$。在给定 $Z_K=z_\alpha$ 下，$\{S_k\}$ 的条件联合分布是离散观测的 **Brownian bridge**。特别地，

\[
Z_k\mid Z_K=z_\alpha\;\sim\;N\!\left(
\frac{z_\alpha\sqrt{\mathcal I_k}}{\sqrt{\mathcal I_K}},\ 
\frac{\mathcal I_K-\mathcal I_k}{\mathcal I_K}
\right),
\]

从而

\[
\tilde p_k(z)=\Phi\!\left(
\frac{z\sqrt{\mathcal I_K}-z_\alpha\sqrt{\mathcal I_k}}
{\sqrt{\mathcal I_K-\mathcal I_k}}
\right),\qquad k=1,\ldots,K.
\tag{11.13}
\]

正式规则：

\[
\text{拒绝 }H_0:\quad \tilde p_k(Z_k)\ge\gamma,
\]

\[
\text{接受 }H_0:\quad \tilde p_k(Z_k)\le1-\gamma'.
\]

其中 $\gamma,\gamma'>0.5$。解出 $Z_k$：

\[
\text{拒绝 }H_0:\quad
Z_k\ge z_\alpha\sqrt{\frac{\mathcal I_k}{\mathcal I_K}}
+z_{1-\gamma}\sqrt{\frac{\mathcal I_K-\mathcal I_k}{\mathcal I_K}},
\tag{11.14}
\]

\[
\text{接受 }H_0:\quad
Z_k\le z_\alpha\sqrt{\frac{\mathcal I_k}{\mathcal I_K}}
-z_{1-\gamma'}\sqrt{\frac{\mathcal I_K-\mathcal I_k}{\mathcal I_K}}.
\tag{11.15}
\]

与 (11.10)–(11.11) 比较可见：**单侧无参数边界与平坦先验预测效能边界完全相同**。量 $\tilde p_k(z_k)$ 就是 (11.9) 中的 $P_k$。因此图 11.4 的边界同时也是 $\gamma=\gamma'=0.8$ 时无参数进路的边界。

> **作者观点：** 这不是巧合。平坦先验下的预测效能，本质上是在“参照检验最终拒绝/接受”的条件事件上做概率计算；无参数进路只是把这个条件事件用 Brownian bridge 显式写出来。两种进路在单侧情形下数学等价，但解释不同：一个从贝叶斯平均出发，一个从条件概率比出发。

### 11.4.3 双侧情形

双侧时，考虑在参照检验最终接受 $H_0$ 的条件下，观测到一个绝对值与 $z$ 一样大的 $Z_k$ 的概率：

\[
\sup_{|\tilde z|\le z_{\alpha/2}}\Pr\{|Z_k|\ge|z|\mid Z_K=\tilde z\}
=\Pr\{|Z_k|\ge|z|\mid Z_K=z_{\alpha/2}\}
=\Pr\{|Z_k|\ge|z|\mid Z_K=-z_{\alpha/2}\}
=1-\tilde p_{k,2}(z).
\tag{11.16}
\]

若 $1-\tilde p_{k,2}(z_k)<1-\gamma$，停止并拒绝 $H_0$。计算给出拒绝条件

\[
\Phi\!\left(
\frac{|z_k|\sqrt{\mathcal I_K}-z_{\alpha/2}\sqrt{\mathcal I_k}}
{\sqrt{\mathcal I_K-\mathcal I_k}}
\right)
-\Phi\!\left(
\frac{-|z_k|\sqrt{\mathcal I_K}-z_{\alpha/2}\sqrt{\mathcal I_k}}
{\sqrt{\mathcal I_K-\mathcal I_k}}
\right)\ge\gamma.
\tag{11.17}
\]

与预测效能的 (11.12) 相比，差别只在第二项的符号。通常第二项在 $\mathcal I_k/\mathcal I_K$ 不太小时很小，所以随着 $\mathcal I_k$ 增大，两条边界越来越接近。图 11.6 显示：无参数边界最初比预测效能边界宽，后来几乎重合。四次等间距分析下，$\mathrm{I}$ 类错误 0.146，$\mathrm{II}$ 类错误 0.077，与预测效能几乎相同；但如果增加更早的分析，两种方法的错误率会不同，因为早期边界差异较大。

> **应用注记（作者转述）：** Jennison (1992) 把无参数截断用于 bootstrap 假设检验的模拟，把与完整 bootstrap 结论相反的概率控制在 $10^{-5}$ 量级，计算量最多减少 30 倍（bootstrap 样本量 10,000 时）。Stone et al. (2015) 用它设计审计抽样：只对随机样本做独立中心评审，当局部与中心判断足够一致时，最终分析可基于局部判断；Jänne et al. (2017) 在 SELECT-1 试验中报告，审计样本一致后避免了全面复核的费用。

---

## 11.5 用条件效能与预测效能定义非约束性无效边界

### 11.5.1 成组序贯设计中的条件效能

前面的章节已经讨论过**非约束性**无效边界：有效性边界按 $\mathrm{I}$ 类错误消耗计算，无效边界只是给监查委员会的指导，即使委员会不遵守，$\mathrm{I}$ 类错误仍然受控。实践中常见的形式是：

- 有效性有正式停止规则；
- 无效停止是“非正式”的，由监查委员会结合条件效能、安全性、次要终点等综合判断（Lachin, 2005）。

设试验检验 $H_0:\theta\le0$ 对 $\theta>0$，有效性边界由错误消耗函数定义。对观测到的信息量 $\mathcal I_1,\mathcal I_2,\ldots$，计算上边界 $b_1,b_2,\ldots$，使得在**没有**提前因无效而停止时，

\[
\Pr_{\theta=0}\{Z_k>b_k\ \text{对某个}\ 1\le k\le K\}=\alpha.
\]

期中阶段的条件效能定义为

\[
p_k(\theta,z_k)=\Pr_\theta\{Z_{k'}\ge b_{k'}\ \text{对某个}\ k<k'\le K\mid Z_k=z_k\},
\tag{11.18}
\]

其中假定**不会**因无效而提前停止。计算时先要确定未来的有效性边界 $b_{k+1},\ldots,b_K$：这取决于错误消耗函数、已观测的 $\mathcal I_1,\ldots,\mathcal I_k$，以及假定的未来信息量 $\mathcal I_{k+1},\ldots,\mathcal I_K$。

定义得分统计量 $S_k=Z_k\sqrt{\mathcal I_k}$，以及

\[
\tilde S_{k'}=S_{k+k'}-S_k,\qquad
\tilde Z_{k'}=\frac{\tilde S_{k'}}{\sqrt{\mathcal I_{k'}-\mathcal I_k}},
\qquad k'=1,\ldots,K-k.
\]

于是

\[
p_k(\theta,z_k)
=\Pr_\theta\{\tilde Z_{k'}\ge
\frac{b_{k+k'}\sqrt{\mathcal I_{k+k'}}-z_k\sqrt{\mathcal I_k}}
{\sqrt{\mathcal I_{k'}-\mathcal I_k}}
\ \text{对某个}\ 1\le k'\le K-k\}.
\tag{11.19}
\]

序列 $\tilde Z_{k'}$ 服从信息量为 $\mathcal I_{k'}-\mathcal I_k$ 的典范联合分布。因此可以像计算无条件功效 (5.12) 那样，用第 3.5 节的迭代积分，把 $K$ 换成 $K-k$、$\mathcal I_K$ 换成 $\mathcal I_K-\mathcal I_k$，并使用新边界

\[
\tilde b_{k'}=
\frac{b_{k+k'}\sqrt{\mathcal I_{k+k'}}-z_k\sqrt{\mathcal I_k}}
{\sqrt{\mathcal I_{k'}-\mathcal I_k}}.
\]

### 11.5.2 简化：只假设一次未来分析

实际困难是未来信息量未知。若错误消耗函数为 $f(\mathcal I/\mathcal I_{\max})$，一个简单做法是假设**此后只再进行一次**分析，信息量恰为 $\mathcal I_{k+1}=\mathcal I_{\max}$。此时未来边界 $b_{k+1}$ 由下式解出：

\[
\Pr_{\theta=0}\{Z_1<b_1,\ldots,Z_k<b_k,\ Z_{k+1}\ge b_{k+1}\}
=\alpha-f(\mathcal I_k/\mathcal I_{\max}),
\tag{11.20}
\]

其中 $b_1,\ldots,b_k$ 已按观测信息量算好。在这个假设下，

\[
p_k(\theta,z_k)=\Pr_\theta\{Z_K\ge b_K\mid Z_k=z_k\},
\tag{11.21}
\]

其中 $K=k+1$、$\mathcal I_K=\mathcal I_{\max}$。由 (3.1)，

\[
Z_K\mid Z_k=z_k\;\sim\;N\!\left(
z_k\sqrt{\frac{\mathcal I_k}{\mathcal I_{\max}}}
+\frac{\theta(\mathcal I_{\max}-\mathcal I_k)}{\sqrt{\mathcal I_{\max}}},\ 
1-\frac{\mathcal I_k}{\mathcal I_{\max}}
\right),
\]

于是

\[
p_k(\theta,z_k)=\Phi\!\left(
\frac{z_k\sqrt{\mathcal I_k}-b_K\sqrt{\mathcal I_{\max}}
+\theta(\mathcal I_{\max}-\mathcal I_k)}
{\sqrt{\mathcal I_{\max}-\mathcal I_k}}
\right).
\tag{11.22}
\]

> **作者观点：** 若实际还要做多次期中分析，(11.22) 会**高估**条件效能，因为它只给了一次“越过最终边界”的机会，忽略了中间分析也可能拒绝。不过，当条件效能只是作为因无效而停止的参考时，这一高估通常影响不大。

> **教学补充：** (11.22) 中的 $b_K$ 是**由 (11.20) 重新解出的**未来边界，不是原设计的最终边界 $b_K^{\text{design}}$。两者只有在 $k=K-1$（只剩一次分析）时才相同。把原设计的 $b_5$ 直接代入 $k=3$ 的 (11.22) 会得到偏低的条件效能；这是本章最容易犯的计算错误之一。

### 11.5.3 例子：设计 (i)

取 $\alpha=0.025$，$\mathrm{I}$ 类错误消耗函数

\[
f(\mathcal I/\mathcal I_{\max})=\min\{\alpha(\mathcal I/\mathcal I_{\max})^2,\alpha\}.
\]

要求 $\theta=\delta=1$ 时功效 $1-\beta=0.9$；计划至多 5 次分析，设计时假定信息量等间距 $\mathcal I_k=(k/5)\mathcal I_{\max}$。在这些条件下，$\mathcal I_{\max}=11.1$，有效性边界为

| $k$ | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| $\mathcal I_k$ | 2.22 | 4.44 | 6.66 | 8.88 | 11.1 |
| $b_k$ | 3.090 | 2.714 | 2.473 | 2.280 | 2.114 |

第 3 次分析观测到 $\mathcal I_3=6.67$、$Z_3=0.723$，故 $\hat\theta^{(3)}=0.723/\sqrt{6.67}=0.280$。数据点远低于有效性边界 2.473（图 11.7），试验继续。

**条件效能。** 按 (11.20) 在 $\theta=0$ 下解未来单次分析边界，得 $b_K=2.048$（Z 尺度）。代入 (11.22)：

\[
p_3(0.28)\approx0.039,\qquad p_3(1)\approx0.401.
\]

若改用设计原有的第 4、5 次边界（即真的做两次剩余分析），数值积分给出约 $0.031$ 与 $0.363$。原书图 11.8 标注的是 $p_3(0.28)=0.082$、$p_3(1)=0.47$，与本讲的复算不一致；详见“原书问题记录”第 1 条。

> **复算核查（教学补充）：** 原书标注的两个点不能由 (11.20)–(11.22) 同时复现。若把 $p_3(0.28)=0.082$ 与 $p_3(1)=0.47$ 看作同一条 (11.22) 曲线上的两点，可反推出 $\mathcal I_{\max}-\mathcal I_3\approx3.34$，而按 $\mathcal I_{\max}=11.1$、$\mathcal I_3=6.67$ 应为 4.43；等价地，曲线更像是在 $\mathcal I_3\approx7.8$ 或 $\mathcal I_{\max}\approx10.0$ 处生成的。原书没有说明图 11.8 的生成细节，因此这里只把它当作“待核数值”，不据此改写方法。

### 交互演示：图 11.3　设计 (i) 的条件效能曲线与两种未来分析假设

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 11.3　第 3 次分析后的条件效能</p>
    <p class="viz-sub">设计 (i)：$\alpha=0.025$、$\mathcal I_{\max}=11.1$、五次分析、$\rho_1=2$；观测 $(I_3,Z_3)=(6.67,0.723)$，$\hat\theta^{(3)}=0.28$。实线按 (11.22) 单次未来分析（$b_K=2.048$）；虚线用第 4、5 次实际边界积分。圆点为原书图 11.8 标注值，与本讲复算不同。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c11-theta">治疗效应 $\theta$ <output id="c11-theta-out">0.28</output></label>
        <input type="range" id="c11-theta" min="-0.4" max="1.5" step="0.01" value="0.28">
      </div>
    </div>
    <div id="fig11-3"></div>
    <div class="viz-readout" id="c11c-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>(11.22) 单次未来分析</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>第 4、5 次实际边界</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>原书标注</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig11-3");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var slider = document.getElementById("c11-theta");
    var out = document.getElementById("c11-theta-out");
    var readout = document.getElementById("c11c-readout");
    var Ik = 6.67, Imax = 11.1, zk = 0.723, bK = 2.0484, b4 = 2.280, b5 = 2.114;
    function cp1(th) {
      return S.pnorm((zk * Math.sqrt(Ik) - bK * Math.sqrt(Imax) + th * (Imax - Ik)) / Math.sqrt(Imax - Ik));
    }
    function cp2(th) {
      var I4 = 8.88, n = 401, a = zk * Math.sqrt(Ik), m4 = a + th * (I4 - Ik), s4 = Math.sqrt(I4 - Ik);
      var lo = m4 - 7 * s4, hi = b4 * Math.sqrt(I4), h = (hi - lo) / (n - 1), sum = 0, w4 = [], d4 = [];
      for (var i = 0; i < n; i++) {
        var x = lo + i * h;
        var wt = (i === 0 || i === n - 1) ? 1 : (i % 2 === 1 ? 4 : 2);
        var dd = S.dnorm((x - m4) / s4) / s4;
        d4.push(dd); w4.push(wt * h / 3);
        var m5 = x + th * (Imax - I4), s5 = Math.sqrt(Imax - I4);
        sum += wt * h / 3 * dd * (1 - S.pnorm((b5 * Math.sqrt(Imax) - m5) / s5));
      }
      var p4 = 1 - S.pnorm((b4 * Math.sqrt(I4) - m4) / s4);
      return p4 + sum;
    }
    function draw() {
      var th = parseFloat(slider.value);
      out.textContent = th.toFixed(2);
      var xs = [], y1 = [], y2 = [];
      for (var i = 0; i <= 200; i++) {
        var x = -0.4 + 1.9 * i / 200;
        xs.push(x); y1.push(cp1(x)); y2.push(cp2(x));
      }
      var chart = new S.Chart(host, {
        height: 340, xLabel: "θ", yLabel: "条件效能",
        margin: { top: 18, right: 24, bottom: 48, left: 72 },
        xDomain: [-0.4, 1.5], yDomain: [0, 1], xTicks: 5, yTicks: 5
      });
      chart.setScales(xs, y1).axes();
      chart.hline(0.8, { dash: "3 4", label: "0.8" });
      chart.line(xs.map(function (x, i) { return [x, y1[i]]; }), { color: "var(--series-1)", width: 2.2 });
      chart.line(xs.map(function (x, i) { return [x, y2[i]]; }), { color: "var(--series-2)", width: 2.2, dash: "6 4" });
      chart.dots([[0.28, 0.082], [1.0, 0.47]], { color: "var(--series-3)", r: 5 });
      chart.vline(0.28, { dash: "2 4", label: "θ̂=0.28" });
      chart.vline(1.0, { dash: "2 4", label: "δ=1" });
      chart.dots([[th, cp1(th)]], { color: "var(--series-1)", r: 5 });
      readout.innerHTML = "当前 θ=" + th.toFixed(2) + "：单次未来分析 p₃=" + cp1(th).toFixed(4) +
        "；两次实际边界 p₃=" + cp2(th).toFixed(4) + "。<br>原书标注 0.082 与 0.47；本讲复算 0.039 与 0.401。";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 11.5.4 设计 (ii) 与 (iii)：用 Ⅱ 类错误消耗定义无效边界

有效性边界由 $\mathrm{I}$ 类错误消耗函数定义：

\[
f(\mathcal I/\mathcal I_{\max})=\min\{\alpha(\mathcal I/\mathcal I_{\max})^{\rho_1},\alpha\}.
\tag{11.23}
\]

无效边界由 Ⅱ 类错误消耗函数定义：

\[
g(\mathcal I/\mathcal I_{\max})=\min\{\beta(\mathcal I/\mathcal I_{\max})^{\rho_2},\beta\}.
\tag{11.24}
\]

三个设计：

- **设计 (i)**：$\rho_1=2$，无无效边界，$\mathcal I_{\max}=11.1$；
- **设计 (ii)**：$\rho_1=2$，$\rho_2=2$，$\mathcal I_{\max}=11.9$；
- **设计 (iii)**：$\rho_1=2$，$\rho_2=3$，$\mathcal I_{\max}=11.5$。

每个 $\mathcal I_{\max}$ 都调到使 $\theta=1$ 处功效 0.9。表 11.1 给出 $\mathcal I_{\max}$ 与 $E_\theta(\mathcal I)$ 的权衡。$E_\theta(\mathcal I)$ 以固定样本所需信息 $\mathcal I_f$ 的百分比表示；固定样本信息量 $\mathcal I_f=(z_{\alpha}+z_\beta)^2/\delta^2\approx10.51$。

| 设计 | $100\,\mathcal I_{\max}/\mathcal I_f$ | $100E_0(\mathcal I)/\mathcal I_f$ | $100E_{0.5}(\mathcal I)/\mathcal I_f$ | $100E_1(\mathcal I)/\mathcal I_f$ | $100E_{1.5}(\mathcal I)/\mathcal I_f$ |
|---|---:|---:|---:|---:|---:|
| (i) 仅有效性 $\rho_1=2$ | 105.8 | 105.2 | 96.7 | 70.5 | 46.8 |
| (ii) 有效性 + 无效性 $\rho_2=2$ | 113.3 | 59.2 | 80.9 | 70.6 | 48.2 |
| (iii) 有效性 + 无效性 $\rho_2=3$ | 109.4 | 64.1 | 83.0 | 70.1 | 47.5 |

**怎么读这张表？** 三个设计在 $\theta=1$ 处的期望信息都在 70% 左右，因为功效要求相同。差别在 $H_0$ 附近：

- 设计 (i) 没有无效边界，$E_0(\mathcal I)$ 高达 $\mathcal I_f$ 的 105%，几乎总是做到最后；这对资源不利，但对“万一有效”最不敏感。
- 设计 (ii) 在早期大量消耗 Ⅱ 类错误，$E_0$ 降到 59.2%，代价是 $\mathcal I_{\max}$ 升到固定样本的 113.3%。
- 设计 (iii) 消耗得慢一些，$E_0=64.1%$，$\mathcal I_{\max}=109.4%$，是折中。

> **作者观点：** 选择哪个设计，取决于 $\mathcal I_{\max}$ 与 $E_\theta(\mathcal I)$ 的权衡，以及申办方对“无效时尽快止损”和“有效时不要漏掉”的相对重视。没有普遍最优。

**第 3 次分析的数据点。** 同样是 $Z_3=0.723$：

- 在设计 (ii) 中，若 $\mathcal I_3=7.14$，它低于无效边界 $a_3=0.774$，提示应终止；
- 在设计 (iii) 中，若 $\mathcal I_3=6.90$，它高于无效边界 $a_3=0.556$，试验继续。

这说明无效边界不是“绝对真理”，而是与设计的信息量、消耗速度绑定；同样的 $Z$ 值，在不同设计中可以有不同含义。

### 11.5.5 表 11.2：无效边界上的条件效能

监查委员会可能希望在无效边界上看到条件效能，作为“停还是不停”的参考。表 11.2 给出设计 (ii)、(iii) 在 $z_k=a_k$、$k=1,\ldots,4$ 处的条件效能与预测效能。

| 分析 $k$ | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|
| **设计 (ii)** $p_k(\delta,a_k)$ | 0.55 | 0.41 | 0.51 | 0.39 |
| $p_k(\hat\theta^{(k)},a_k)$ | 0.00027 | 0.037 | 0.096 | 0.13 |
| $P_k(a_k)$，平坦先验 | 0.021 | 0.072 | 0.14 | 0.16 |
| $P_k(a_k)$，先验 $N(0.6,0.3^2)$ | 0.16 | 0.14 | 0.19 | 0.17 |
| **设计 (iii)** $p_k(\delta,a_k)$ | 0.48 | 0.33 | 0.39 | 0.30 |
| $p_k(\hat\theta^{(k)},a_k)$ | 0.000005 | 0.0087 | 0.043 | 0.084 |
| $P_k(a_k)$，平坦先验 | 0.0049 | 0.028 | 0.077 | 0.11 |
| $P_k(a_k)$，先验 $N(0.6,0.3^2)$ | 0.10 | 0.080 | 0.12 | 0.12 |

几个要点：

1. **$p_k(\hat\theta^{(k)},a_k)$ 很低。** 在无效边界上，当前估计 $\hat\theta^{(k)}$ 本身通常接近 0 甚至为负；用它去预测未来，条件效能自然低。这正说明 $\hat\theta^{(k)}$ 是噪声很大的估计，不能把“当前估计下的预测”当作真值。
2. **$p_k(\delta,a_k)$ 更稳定，但也不是单调上升。** 随着试验推进，可节约的信息变少，似乎应该提高停止阈值；但数据同时提供了更多关于 $\theta$ 的信息，$a_k$ 本身也在变，所以 $p_k(\delta,a_k)$ 可以上下波动。
3. **预测效能对先验敏感。** 平坦先验下 $P_k(a_k)$ 与条件效能同量级；改用信息先验 $N(0.6,0.3^2)$ 后，数值明显不同。原书因此建议：若要对预测效能施加恒定阈值，应使用更符合实际的信息先验。

> **复算说明（教学补充）：** 表 11.1 可由本章 R 脚本逐行复现（设计 (i) 的 $E_0$ 为 105.0 而非 105.2，差异来自数值积分与 $\mathcal I_f$ 的舍入）。表 11.2 的 $k=4$ 行可较好复现（设计 (ii)：0.386 与 0.134，书中 0.39 与 0.13），但 $k=1$–$3$ 的部分数值与本讲按 (11.22) 的计算有差异；原书未说明这些点是按“单次未来分析”还是“全部剩余分析”计算。讲义保留书中数值用于讨论，复现差异列入“原书问题记录”。

---

## 11.6 生存数据案例

### 11.6.1 模型与固定样本检验

考虑一项比较两种治疗生存时间的随机试验。生存时间假定服从指数分布，治疗 A、B 的均值分别为 $\mu_A,\mu_B$，风险率 $\lambda_A=1/\mu_A$、$\lambda_B=1/\mu_B$，风险比（相对风险）

\[
\psi=\frac{\lambda_B}{\lambda_A}.
\]

检验 $H_0:\psi=1$ 对双侧 $\psi\ne1$。令 $X_A$ 为治疗 A 上观测到的总人年数，$N_A$ 为失效人数；$X_B,N_B$ 类似。风险率估计为 $\hat\lambda_A=N_A/X_A$、$\hat\lambda_B=N_B/X_B$，风险比估计为

\[
\hat\psi=\frac{\hat\lambda_B}{\hat\lambda_A}.
\]

检验基于 $W=\log(\hat\psi)$，它近似服从均值为 $\log\psi$、方差为 $N_A^{-1}+N_B^{-1}$ 的正态分布。双侧检验当

\[
|W|\ge z_{\alpha/2}\sqrt{N_A^{-1}+N_B^{-1}}
\]

时拒绝 $H_0$。用前几节的记号，$\theta=\log\psi$，观测信息为

\[
\mathcal I=(N_A^{-1}+N_B^{-1})^{-1},
\]

标准化统计量为 $Z=W\sqrt{\mathcal I}$。

给定 $\lambda_A$ 的初始估计、$\mathrm{I}$ 类错误 $\alpha$、在 $\psi=\psi^*$ 处功效 $1-\beta$，可以确定需要的人年数。上述检验在给定 $\psi$ 处的功效近似为

\[
\Phi\!\left(-z_{\alpha/2}
+\frac{\log\psi}{\sqrt{N_A^{-1}+N_B^{-1}}}\right)
+\Phi\!\left(-z_{\alpha/2}
-\frac{\log\psi}{\sqrt{N_A^{-1}+N_B^{-1}}}\right).
\tag{11.25}
\]

若研究共累积 $T$ 人年、两组平均分配，则 $N_A,N_B$ 的期望为 $\lambda_A T/2$ 与 $\psi^*\lambda_A T/2$。代入 (11.25) 可解出达到目标功效所需的 $T$；再结合入组率与退出率估计样本量与工期。

### 11.6.2 期中条件效能

期中阶段，当前数据为 $n_A,x_A,n_B,x_B$。设 $s_A,s_B$ 为两组预计还将观测的额外人年，$s=s_A+s_B$。令 $D_A,D_B$ 为剩余随访中两组还将发生的死亡数。按 Andersen (1987)，终止时

\[
W=\log(\hat\psi)
=\log\!\left(\frac{n_B+D_B}{x_B+s_B}\right)
-\log\!\left(\frac{n_A+D_A}{x_A+s_A}\right).
\]

给定当前数据，$W$ 的条件分布近似正态，均值为

\[
\mu_W=\log\!\left(\frac{n_B+\psi\lambda_A s_B}{x_B+s_B}\right)
-\log\!\left(\frac{n_A+\lambda_A s_A}{x_A+s_A}\right),
\]

方差为

\[
\sigma_W^2=
\frac{\psi\lambda_A s_B}{(n_B+\psi\lambda_A s_B)^2}
+\frac{\lambda_A s_A}{(n_A+\lambda_A s_A)^2}.
\]

终止时的检验拒绝 $H_0$ 当

\[
|W|\ge z_{\alpha/2}\sqrt{(n_A+D_A)^{-1}+(n_B+D_B)^{-1}}=c.
\tag{11.26}
\]

因此，给定 $\psi$ 的条件效能为

\[
\Phi\!\left(\frac{-c-\mu_W}{\sigma_W}\right)
+\Phi\!\left(\frac{-c+\mu_W}{\sigma_W}\right).
\]

实际计算时，用 $\lambda_A=0.0314$ 代入 $\mu_W,\sigma_W^2$，并用 $s_A\hat\lambda$、$s_B\hat\lambda$ 估计 $D_A,D_B$，其中 $\hat\lambda=(n_A+n_B)/(x_A+x_B)$ 是 $H_0:\psi=1$ 下共同风险率的当前估计。

### 11.6.3 数据与结果

营养预防癌症试验（Nutritional Prevention of Cancer Trial）的期中数据如表 11.3。

| 治疗组 | 死亡数 | 人年 |
|---|---:|---:|
| A：对照 | $n_A=118$ | $x_A=3896$ |
| B：活性治疗 | $n_B=89$ | $x_B=3943$ |
| 合计 | $n=207$ | $x=7839$ |

若把期中点当作最终分析，风险比估计为

\[
\hat\psi=\frac{89/3943}{118/3896}=0.7452,
\]

$W=\log(0.7452)=-0.2940$，标准化统计量

\[
Z=\frac{W}{\sqrt{1/118+1/89}}=-2.094,
\]

双侧 $P=0.036$。这个 $P$ 值没有针对多次查看调整；例如 Pocock 型或 O'Brien–Fleming 型 95% 重复置信区间（第 10 章）仍会包含 $\psi=1$。

尽管方案说试验应继续，DSMB 担心按原计划还要多年才能得出结论，可能延迟重要阳性结果的发布。他们要求计算三种继续情景下终止时固定样本检验的条件效能：

1. 再随访 1 年；
2. 再随访 2 年；
3. 按原计划再随访 5 年。

表 11.4 给出各情景的额外人年与总人年。

| 情景 | $s_A$ | $s_B$ | $s$ | $x_A+s_A$ | $x_B+s_B$ | $x+s$ |
|---|---:|---:|---:|---:|---:|---:|
| (1) 再 1 年 | 375 | 375 | 750 | 4271 | 4318 | 8589 |
| (2) 再 2 年 | 815 | 815 | 1630 | 4711 | 4758 | 9469 |
| (3) 原计划 | 3138 | 3139 | 6276 | 7034 | 7082 | 14116 |

按上述公式计算，得到图 11.11 的三条条件效能曲线。数值：

| 情景 | $\psi=0.75$（设计替代） | $\psi=1$（原假设） |
|---|---:|---:|
| (1) 再 1 年 | 0.78 | 0.53 |
| (2) 再 2 年 | 0.79 | 0.41 |
| (3) 原计划 | 0.90 | 0.22 |

三条曲线都呈 U 形：$\psi<1$ 时治疗 B 的风险更低，$W$ 为负；$\psi>1$ 时治疗 B 的风险更高，$W$ 为正；双侧检验在两侧都可能拒绝，因此在 $\psi\approx1$ 附近条件效能最低，向两侧上升。情景 (1)、(2) 的右侧要到 $\psi\approx5$、$3$ 才明显上升。

**关键观察：** 在 $\psi^*=0.75$ 或当前估计 $\hat\psi=0.7452$ 下，三种情景的条件效能分别约为 0.78、0.79、0.90——即使只再随访 1 年，也有约 78% 的机会得到显著结果。即便 $H_0:\psi=1$ 为真，拒绝 $H_0$ 的条件概率仍有 0.53、0.41、0.22，说明“继续试验”并不是没有代价：如果真实效应不存在，试验仍有相当机会因随机波动而拒绝。

> **作者观点：** 经过反复讨论，DSMB 决定继续试验；试验随后在下一次期中分析时提前终止。这个案例说明条件效能可以作为沟通工具，但最终决定还要结合安全性、次要终点、资源与伦理。

> **教学补充（重要限制）：** 情景 (1)、(2) 的条件效能假定在终止时使用 $\alpha=0.05$ 的**固定样本检验**。严格说，当样本量/随访时间是根据早期数据选定的时候，这个检验不再有效——它没有考虑“看了数据再决定随访多久”的选择效应。第 23、24 章会给出自适应设计的方法，在样本量修改后仍能获得有效推断，即使最终样本量的规则没有事先完全指定。因此，本案例的数值应读作“如果按固定样本检验继续”的近似，而不是严格的自适应设计保证。

### 交互演示：图 11.4　生存案例的效能与条件效能曲线

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 11.4　生存案例：原设计功效与三种随访情景的条件效能</p>
    <p class="viz-sub">数据来自表 11.3–11.4（原书案例）。横轴为 $\psi$ 的对数尺度；实线为原设计固定样本功效 (11.25)，三条虚线为情景 (1)–(3) 的条件效能。数值按 Andersen (1987) 的正态近似实时计算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c11-psi">风险比 $\psi$ <output id="c11-psi-out">0.75</output></label>
        <input type="range" id="c11-psi" min="0.3" max="5" step="0.01" value="0.75">
      </div>
    </div>
    <div id="fig11-4"></div>
    <div class="viz-readout" id="c11d-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>原设计功效</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>情景 (1) 再 1 年</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>情景 (2) 再 2 年</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>情景 (3) 原计划</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig11-4");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var slider = document.getElementById("c11-psi");
    var out = document.getElementById("c11-psi-out");
    var readout = document.getElementById("c11d-readout");
    var nA = 118, xA = 3896, nB = 89, xB = 3943, lamA = 0.0314;
    var lamhat = (nA + nB) / (xA + xB);
    var sc = [[375, 375], [815, 815], [3138, 3139]];
    function cond(psi, sA, sB) {
      var DA = sA * lamhat, DB = sB * lamhat;
      var cc = 1.96 * Math.sqrt(1 / (nA + DA) + 1 / (nB + DB));
      var mu = Math.log((nB + psi * lamA * sB) / (xB + sB)) - Math.log((nA + lamA * sA) / (xA + sA));
      var v = psi * lamA * sB / Math.pow(nB + psi * lamA * sB, 2) + lamA * sA / Math.pow(nA + lamA * sA, 2);
      return S.pnorm((-cc - mu) / Math.sqrt(v)) + S.pnorm((-cc + mu) / Math.sqrt(v));
    }
    var T = 14116, NA = lamA * T / 2, NBdes = 0.75 * lamA * T / 2;
    function power(psi) {
      var se = Math.sqrt(1 / NA + 1 / (psi * lamA * T / 2));
      return S.pnorm(-1.96 + Math.log(psi) / se) + S.pnorm(-1.96 - Math.log(psi) / se);
    }
    function draw() {
      var psi0 = parseFloat(slider.value);
      out.textContent = psi0.toFixed(2);
      var xs = [], p0 = [], p1 = [], p2 = [], p3 = [];
      for (var i = 0; i <= 260; i++) {
        var u = Math.log(0.3) + i * (Math.log(5) - Math.log(0.3)) / 260;
        var psi = Math.exp(u); xs.push(u);
        p0.push(power(psi)); p1.push(cond(psi, sc[0][0], sc[0][1]));
        p2.push(cond(psi, sc[1][0], sc[1][1])); p3.push(cond(psi, sc[2][0], sc[2][1]));
      }
      var ticks = [0.3, 0.5, 0.75, 1, 1.5, 2, 3, 5].map(Math.log);
      var chart = new S.Chart(host, {
        height: 350, xLabel: "ψ（对数尺度）", yLabel: "效能",
        margin: { top: 18, right: 24, bottom: 48, left: 72 },
        xDomain: [Math.log(0.3), Math.log(5)], yDomain: [0, 1],
        xTickValues: ticks, xFormat: function (v) { return Math.exp(v).toFixed(v < Math.log(0.8) ? 2 : 1); },
        yTicks: 5
      });
      chart.setScales(xs, p0).axes();
      chart.hline(0.8, { dash: "3 4", label: "0.8" });
      chart.line(xs.map(function (x, i) { return [x, p0[i]]; }), { color: "var(--series-1)", width: 2.4 });
      chart.line(xs.map(function (x, i) { return [x, p1[i]]; }), { color: "var(--series-2)", width: 2, dash: "6 4" });
      chart.line(xs.map(function (x, i) { return [x, p2[i]]; }), { color: "var(--series-3)", width: 2, dash: "3 3" });
      chart.line(xs.map(function (x, i) { return [x, p3[i]]; }), { color: "var(--series-4)", width: 2, dash: "2 4" });
      chart.vline(Math.log(psi0), { dash: "2 4", label: "ψ" });
      readout.innerHTML = "在 ψ=" + psi0.toFixed(2) + "：原设计功效 $" + power(psi0).toFixed(3) +
        "$；情景 (1)–(3) 条件效能 $" + cond(psi0, sc[0][0], sc[0][1]).toFixed(3) + "$、$" +
        cond(psi0, sc[1][0], sc[1][1]).toFixed(3) + "$、$" + cond(psi0, sc[2][0], sc[2][1]).toFixed(3) +
        "$。原书在 ψ=0.75 处为 0.78/0.79/0.90，在 ψ=1 处为 0.53/0.41/0.22。";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图要点：** 三条条件效能曲线都是 U 形，但左右不对称。左侧 $\psi<1$ 时，治疗 B 风险更低，拒绝 $H_0$ 的概率高；右侧 $\psi>1$ 时，治疗 B 风险更高，双侧检验同样会拒绝，但需要更大的 $\psi$ 才能抵消“方向相反”的证据。情景 (1) 随访最短，曲线最“尖”，对 $\psi$ 的假设最敏感；情景 (3) 随访最长，曲线最接近原设计功效。

---

## 案例：设计 (i) 的监查对话

> **教学构造，非原书数据。** 下面的会议记录用于演示如何把条件效能带进 DSMB 讨论；数值来自本章设计 (i)，不是真实试验。

**统计师：** 第 3 次分析，$\mathcal I_3=6.67$，$Z_3=0.723$，$\hat\theta=0.28$。有效性边界是 2.473，远未越过。按 (11.20)–(11.22)，未来单次分析的 $b_K=2.048$；在当前估计下条件效能约 0.039，在设计替代 $\theta=1$ 下约 0.401。

**临床负责人：** 0.039 是否意味着应该停？

**统计师：** 不一定。0.039 是在 $\theta=0.28$ 下算的，而 0.28 本身是噪声很大的估计；它的 95% 置信区间约 $(-0.48,1.04)$，$\theta=1$ 完全在相容范围内。若按 Lan–Simon–Halperin 的规则，用 $\theta=\delta=1$ 的条件效能 0.401 与 $1-\gamma'=0.2$ 比较，0.401 远大于 0.2，不应因无效而停。

**临床负责人：** 那预测效能呢？

**统计师：** 平坦先验下，后验为 $N(0.28,0.39^2)$；按 (11.9) 复算预测效能约 0.104（原书标注 0.13）。若用信息先验 $N(0.6,0.3^2)$，后验约 $N(0.48,0.24^2)$，预测效能约 0.17。先验的选择会明显改变结论，所以预测效能不适合单独作为停止依据。

**DSMB 主席：** 结论？

**统计师：** 建议继续，但把“若 $\theta=1$，条件效能低于 0.2”作为非正式的无效率参考；同时要求在下一次分析前补齐安全性数据。这个建议与正式的有效性边界无关，不会破坏 $\mathrm{I}$ 类错误控制。

> **教学补充：** 这段对话展示了三个量各自的角色：条件效能在 $\hat\theta$ 下给出“当前数据有多不利”，在 $\delta$ 下给出“若设计假设成立还有多少机会”，预测效能则把 $\theta$ 的不确定性纳入。三者不一致是正常的，不应该强行让它们一致。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 11.1　简单截断的停止边界</div>
<p>验收抽样：$n=20$、$c=3$。写出简单截断的停止条件，并说明为什么它与固定样本方案给出相同结论。若真实不合格率为 $p=0.1$，简单截断的期望样本量是否一定小于 20？</p>
<details><summary>展开答案</summary>
<div><p>按序贯抽样，一旦不合格品数达到 3 就拒绝；一旦合格品数达到 $20-3+1=18$ 就接收。无论停在哪一步，剩余未检产品都不可能改变“不合格品是否少于 3”这一事实，所以最终判断与固定样本方案逐路径相同。期望样本量通常小于 20，但若 $p$ 恰好使过程很晚才达到任一停止条件，也可能接近 20；期望值不超过 20。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.2　鞅与 $\alpha/\gamma$ 上界</div>
<p>说明为什么 $\{p_k(\theta_0)\}$ 是鞅，并写出用可选停止定理证明 $\Pr\{\text{SCP 拒绝}\}\le\alpha/\gamma$ 的关键两步。若 $\gamma=0.8$、$\alpha=0.025$，上界是多少？实际错误率一定等于上界吗？</p>
<details><summary>展开答案</summary>
<div><p>$p_k(\theta_0)=E_{\theta_0}[1\{\mathcal T\ \text{拒绝}\}\mid D(k)]$，是条件期望，故为鞅。关键两步： (i) $E_{\theta_0}\{p_\tau(\theta_0)\}=p_0(\theta_0)=\alpha$； (ii) 在停止事件上 $p_\tau\ge\gamma$，故 $E\{p_\tau\}\ge\gamma\Pr\{\text{拒绝}\}$。合并得上界 $0.025/0.8=0.03125$。实际错误率通常低于上界，因为上界没有利用分析时点固定这一信息；若时点固定，可用数值积分算精确值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.3　条件效能的手算</div>
<p>用 (11.3) 计算：$\alpha=0.025$、$\mathcal I_K=262.7$、$\mathcal I_k=131.35$、$z_k=-1.146$、$\theta=0.2$。再算 $\theta=0$ 与 $\theta=\hat\theta^{(k)}=-0.1$。解释为什么 $\theta=\hat\theta$ 处的条件效能并不是 0.5，并指出 0.5 大致出现在哪个 $\theta$。</p>
<details><summary>展开答案</summary>
<div><p>$\theta=0.2$：分子 $=-1.146\sqrt{131.35}-1.96\sqrt{262.7}+0.2(131.35)=-13.13-31.76+26.27=-18.62$，分母 $\sqrt{131.35}=11.46$，$p=\Phi(-1.625)\approx0.052$。$\theta=0$：分子 $-44.89$，$p\approx4.4\times10^{-5}$。$\theta=-0.1$：分子 $-13.13-31.76-13.13=-58.02$，$p\approx2\times10^{-7}$。在 $\theta=\hat\theta=-0.1$ 处，条件效能并不是 0.5，而是约 $2\times10^{-7}$：因为当前 $Z_k=-1.146$ 已经远低于最终边界 $z_\alpha=1.96$，即使真实效应等于当前估计，剩余数据也很难把结果拉回显著。条件效能等于 0.5 的位置是另一个 $\theta$，由 $z_k$ 与 $z_\alpha$ 的相对位置决定：令 (11.3) 的自变量为 0，得 $\theta=(z_\alpha\sqrt{\mathcal I_K}-z_k\sqrt{\mathcal I_k})/(\mathcal I_K-\mathcal I_k)\approx0.34$，不是 $\hat\theta=-0.1$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.4　由条件效能推边界</div>
<p>由 $p_k(\theta_0)\ge\gamma$ 推导 (11.4)。再说明为什么 (11.5) 的下边界在 $t=1$ 时与上边界重合。</p>
<details><summary>展开答案</summary>
<div><p>令 (11.3) 中 $\theta=\theta_0$，$p_k\ge\gamma$ 等价于其自变量 $\ge z_{1-\gamma}=\Phi^{-1}(\gamma)$；解出 $Z_k$ 即 (11.4)。在 $t=1$ 时，$\mathcal I_K-\mathcal I_k=0$，第二项消失，上下边界都等于 $z_\alpha$；最终分析只有拒绝/接受，无法“继续”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.5　双侧条件效能</div>
<p>写出双侧条件效能公式，并解释为什么当 $\theta=0$ 时它等于 $2\Phi(-z_k\sqrt{\mathcal I_k}/\sqrt{\mathcal I_K-\mathcal I_k})$ 的某种形式。若 $\gamma=0.8$，在 $t=0.5$ 处拒绝边界大约是多少？</p>
<details><summary>展开答案</summary>
<div><p>公式为两个正态尾概率之和。$\theta=0$ 时两项合并为 $2\Phi(-|z_k|\sqrt{\mathcal I_k}/\sqrt{\mathcal I_K-\mathcal I_k})$（忽略 $z_{\alpha/2}\sqrt{\mathcal I_K}$ 的位移时）。精确边界需解 $p_k(0)=\gamma$；用原书数值，$t=0.5$、$\gamma=0.8$、$\alpha=0.05$ 时拒绝边界约为 2.6 左右（具体值见本章 R 脚本或图 11.3 的二维版本）。关键是：双侧边界比单侧更宽，因为要同时控制两个尾部。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.6　预测效能的折扣因子</div>
<p>证明 (11.9) 的自变量等于 (11.3) 在 $\theta=\hat\theta$ 处的自变量乘以 $\sqrt{\mathcal I_k/\mathcal I_K}$。若 $\mathcal I_k/\mathcal I_K=0.25$，条件效能为 0.9，预测效能大约是多少？</p>
<details><summary>展开答案</summary>
<div><p>在 (11.3) 中令 $\theta=z_k/\sqrt{\mathcal I_k}$，自变量为 $(z_k\sqrt{\mathcal I_k}-z_\alpha\sqrt{\mathcal I_K}+z_k(\mathcal I_K-\mathcal I_k)/\sqrt{\mathcal I_k})/\sqrt{\mathcal I_K-\mathcal I_k}$。化简后与 (11.9) 只差因子 $\sqrt{\mathcal I_k/\mathcal I_K}$。若因子为 0.5，条件效能 0.9 对应自变量 1.282，预测效能为 $\Phi(0.641)\approx0.739$，明显更低。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.7　无参数与预测效能的等价性</div>
<p>说明为什么单侧无参数边界 (11.14)–(11.15) 与平坦先验预测效能边界 (11.10)–(11.11) 完全相同。双侧时为什么不再完全相同？</p>
<details><summary>展开答案</summary>
<div><p>单侧时，$\tilde p_k(z)$ 的表达式 (11.13) 与平坦先验预测效能 (11.9) 完全一致：两者都在“参照检验最终拒绝/接受”的条件事件上计算 $Z_k$ 的概率。双侧时，无参数进路对 $|Z_k|$ 取条件，出现 (11.17) 中第二项的负号；预测效能对 $Z_K$ 的两个尾部取平均，第二项为正号。因此两者只在 $\mathcal I_k/\mathcal I_K$ 较大时近似相同。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.8　由 (11.20) 解 $b_K$</div>
<p>设计 (i)：$\alpha=0.025$、$\rho=2$、$\mathcal I_{\max}=11.1$、$\mathcal I_3=6.67$、$b_1=3.090$、$b_2=2.714$、$b_3=2.473$。写出 (11.20) 的积分表达式，并解释为什么解出的 $b_K=2.048$ 小于原设计的 $b_5=2.114$。</p>
<details><summary>展开答案</summary>
<div><p>(11.20) 要求 $\Pr_0\{Z_1<b_1,Z_2<b_2,Z_3<b_3,Z_4\ge b_4\}=0.025-0.025(6.67/11.1)^2=0.01597$。用 B 尺度递推，把第 3 次分析的继续密度与 $Z_4\mid Z_3$ 的正态转移密度积分，解出 $b_4=2.048$（Z 尺度）。它小于原设计的 $b_5=2.114$，因为原设计的 0.025 要在 5 次分析上分摊，而这里只剩一次分析，需要一次花掉剩余的 0.01597；单次花费更大，边界反而略低（更易拒绝）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.9　复算图 11.8</div>
<p>用 (11.22) 计算 $p_3(0.28)$ 与 $p_3(1)$，并与原书标注的 0.082、0.47 比较。若把两个标注值视为同一条 (11.22) 曲线，反推 $\mathcal I_{\max}-\mathcal I_3$ 应约为多少？这说明什么？</p>
<details><summary>展开答案</summary>
<div><p>代入 $z_3=0.723$、$\mathcal I_3=6.67$、$b_K=2.048$、$\mathcal I_{\max}=11.1$，得 $p_3(0.28)\approx0.039$、$p_3(1)\approx0.401$。两个标注值的正态分位差为 $z_{0.47}-z_{0.082}=-0.075+1.392=1.317$，而 (11.22) 中两点之差为 $0.72\sqrt{\mathcal I_{\max}-\mathcal I_3}$，故 $\mathcal I_{\max}-\mathcal I_3\approx(1.317/0.72)^2=3.34$，不是 4.43。说明图 11.8 的曲线与正文的 $\mathcal I_{\max}=11.1$、$\mathcal I_3=6.67$ 不一致；可能由图的不同参数版本生成，或标注值有误。应以公式复算为准。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.10　设计选择</div>
<p>表 11.1 中，设计 (ii) 的 $E_0$ 最低但 $\mathcal I_{\max}$ 最高。若申办方最在意“无效时尽快止损”，应选哪个？若最在意“不要增加最大样本量”，应选哪个？说明理由。</p>
<details><summary>展开答案</summary>
<p>最在意无效时止损，选设计 (ii)：$E_0/\mathcal I_f=59.2\%$，远低于 (i) 的 105.2% 与 (iii) 的 64.1%。最在意最大样本量，选设计 (i)：$\mathcal I_{\max}/\mathcal I_f=105.8\%$，最低；但它几乎没有无效止损。设计 (iii) 是折中：$\mathcal I_{\max}=109.4\%$，$E_0=64.1\%$。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.11　无效边界上的条件效能</div>
<p>为什么表 11.2 中 $p_k(\hat\theta^{(k)},a_k)$ 在早期非常接近 0，而 $p_k(\delta,a_k)$ 却在 0.3–0.55 之间？这对监查委员会意味着什么？</p>
<details><summary>展开答案</summary>
<div><p>在无效边界 $z_k=a_k$ 上，当前估计 $\hat\theta^{(k)}=a_k/\sqrt{\mathcal I_k}$ 通常接近 0 或为负；用它预测未来，条件效能自然极低。$\delta=1$ 是设计替代，远大于当前估计；在 $\delta$ 下计算，条件效能就高得多。委员会应同时看两个值：前者说明“按当前趋势几乎没戏”，后者说明“若真实效应其实是设计假设，继续仍有相当机会”。只看一个会误导。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.12　生存案例</div>
<p>用表 11.3 计算 $\hat\psi$、$W$、$Z$ 与双侧 $P$ 值。再用表 11.4 的情景 (1) 计算 $\psi=0.75$ 与 $\psi=1$ 的条件效能，并与原书的 0.78、0.53 比较。为什么情景 (1) 在 $\psi=1$ 下的条件效能反而高于情景 (3)？</p>
<details><summary>展开答案</summary>
<div><p>$\hat\psi=(89/3943)/(118/3896)=0.7452$，$W=-0.2940$，$Z=-0.2940/\sqrt{1/118+1/89}=-2.094$，$P=0.0362$。情景 (1)：$s_A=s_B=375$，按 Andersen 公式算得 $\psi=0.75$ 时约 0.780，$\psi=1$ 时约 0.513。$\psi=1$ 下情景 (1) 的条件效能高于情景 (3)（0.22），因为情景 (1) 的剩余随访短，$c$ 的分母中新增死亡少，检验的临界值相对更“松”？更准确地说：$c$ 随新增死亡数增加而减小，但 $\mu_W$ 与 $\sigma_W$ 也变化；在 $\psi=1$ 下，短随访的 $W$ 方差更大，$|W|$ 更容易超过较小的 $c$，所以条件拒绝概率更高。这正是“随访越长，若无效则越难因随机波动而显著”的体现。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 随机截断 | stochastic curtailment | 当某个决定已足够可能时提前停止 |
| 简单截断 | simple curtailment | 结论已不可避免时停止；不改变 OC |
| 条件检验效能 | conditional power | 给定当前数据与 $\theta$，参照检验最终拒绝的概率 |
| 参照检验 | reference test | 用来定义“最终结论”的固定样本或成组序贯检验 |
| 随机截断程序 | stochastically curtailed procedure (SCP) | 由条件效能规则形式定义的检验 |
| 无效性指数 | futility index | $1-p_k(\theta_1)$ |
| 可选停止定理 | optional stopping theorem | 鞅在停止时间处的期望性质 |
| 鞅 | martingale | 条件期望等于当前值的随机过程 |
| Doob 鞅 | Doob martingale | 由条件期望构造的鞅 |
| 预测检验效能 | predictive power | 条件效能对后验分布的积分 |
| 后验分布 | posterior distribution | 给定数据后的 $\theta$ 分布 |
| 非正常平坦先验 | improper flat prior | $\pi(\theta)\propto1$ |
| 无参数进路 | parameter-free approach | 不指定 $\theta$ 的截断方法 |
| 布朗桥 | Brownian bridge | 给定终点值的布朗运动 |
| 反向随机截断 | reverse stochastic curtailing | 无参数进路的一种称呼 |
| 序贯条件概率比检验 | sequential conditional probability ratio test | Tan–Xiong 等的称呼 |
| 非约束性无效边界 | non-binding futility boundary | 不遵守也不破坏 $\mathrm{I}$ 类错误控制 |
| 错误消耗函数 | error spending function | 按信息分数分配 $\alpha$ 或 $\beta$ |
| Ⅱ 类错误消耗 | Type II error spending | 用 $\beta$ 定义无效边界 |
| 目标信息量 | target information level | $\mathcal I_{\max}$ |
| 条件分布 | conditional distribution | 给定 $Z_k$ 后 $Z_K$ 的分布 |
| 数据监查委员会 | data and safety monitoring board (DSMB) | 期中监查与停止建议 |
| 审计抽样 | audit sampling | 只复核随机样本以降低成本 |
| 风险比 | hazard ratio | $\psi=\lambda_B/\lambda_A$ |
| 人年 | person-years | 生存分析中的总暴露时间 |
| 指数生存 | exponential survival | 恒定风险率的生存模型 |
| 固定样本检验 | fixed sample test | 只在终点分析一次 |
| 样本量重新估计 | sample size re-estimation | 根据期中数据修改样本量 |

---

## 易错点

1. **把条件效能当成“$H_1$ 为真的后验概率”。** 它是频率学派的条件概率，前提是假定 $\theta$ 等于某个固定值；不同 $\theta$ 给出不同曲线。
2. **把 $p_k(\hat\theta^{(k)})$ 当作“当前趋势下的成功概率”。** $\hat\theta^{(k)}$ 是噪声很大的估计；在无效边界上它接近 0，条件效能自然极低，这不等于“试验一定失败”。
3. **忘记 $\alpha/\gamma$ 只是上界。** 它不要求分析时点固定，因此保守；若时点固定，精确错误率通常更低，可以用更窄的边界。
4. **在 $\gamma'<1$ 时仍用 $\alpha/\gamma$ 作为精确值。** 提前接受 $H_0$ 会截断一部分原本会拒绝的路径，实际 $\mathrm{I}$ 类错误更小；$\mathrm{II}$ 类错误的上界是 $\beta/\gamma'$，不是 $\beta/\gamma$。
5. **把预测效能也套上 $\alpha/\gamma$。** 预测效能一般不是鞅，Lan–Simon–Halperin 的论证不适用；必须用数值方法计算错误率。
6. **以为预测效能边界一定更好。** 它更窄、更容易停止，但 $\mathrm{I}$ 类错误显著升高（单侧 0.066、双侧 0.147）；需要重新设计参照检验或提高 $\gamma$。
7. **在单侧情形把无参数进路与预测效能当成两种不同方法。** 它们数学上等价；差别在解释与计算方式。
8. **在双侧情形忽略 (11.17) 与 (11.12) 的符号差异。** 第二项一个为负、一个为正；早期 $\mathcal I_k/\mathcal I_K$ 小时差异明显。
9. **把 Brownian bridge 的条件分布写成无条件分布。** 给定 $Z_K=z_\alpha$ 后，$Z_k$ 的均值是 $z_\alpha\sqrt{\mathcal I_k/\mathcal I_K}$，方差是 $(\mathcal I_K-\mathcal I_k)/\mathcal I_K$，不是 $1$。
10. **在非约束性无效边界中，把无效边界也算进有效性边界的 $\mathrm{I}$ 类错误。** 有效性边界必须按“没有无效停止”计算；无效边界只影响实际错误率，不影响名义 $\alpha$。
11. **用原设计的最终边界 $b_K$ 代替 (11.20) 解出的未来边界。** 只有在 $k=K-1$ 时两者相同；更早的分析必须重新解。
12. **认为 (11.22) 总是精确的。** 它在还有多次期中分析时**高估**条件效能；若要精确，必须用 (11.19) 的迭代积分。
13. **把 $\theta=\delta$ 下的条件效能高当成“应该继续”的充分理由。** 还要看 $\hat\theta$ 下的条件效能、预测效能、安全性与资源；三者不一致是常态。
14. **忽略预测效能对先验的敏感性。** 平坦先验与 $N(0.6,0.3^2)$ 可以得到 0.13 与 0.17 这样的差别；先验不是“客观”的。
15. **在生存案例中把条件效能当作严格的自适应推断。** 情景 (1)、(2) 假定最终用固定样本检验；样本量/随访由早期数据决定后，这个检验不再严格有效，需第 23、24 章的方法。
16. **把“条件效能”和“条件错误函数”混为一谈。** 后者用于自适应组合检验的 $\mathrm{I}$ 类错误控制，定义与用途不同（第 23 章）。
17. **把图 11.8 的 95% 置信区间当成重复置信区间。** 它是未调整的固定样本区间；多次查看后应使用第 10 章的 RCI。

---

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---:|---|---|---|
| 1 | 图 11.8 与正文（印刷页 237–238，PDF 262–263） | 正文标注 $p_3(0.28)=0.082$、$p_3(1)=0.47$。按 (11.20)–(11.22) 在 $\mathcal I_{\max}=11.1$、$\mathcal I_3=6.67$ 下复算得 $b_K=2.048$，$p_3(0.28)=0.039$、$p_3(1)=0.401$；改用第 4、5 次实际边界得 0.031 与 0.363。两个标注值反推的剩余信息约 3.34，而正文参数给出 4.43；同页平坦先验预测效能标注 0.13，按 (11.9) 复算约 0.104（若用 $b_K\approx1.85$ 则约为 0.13）。这些数字无法由同一组公式与参数同时复现。 | 讲义保留原书数值用于讨论，但所有数值练习以 (11.20)–(11.22) 的复算为准；在图 11.3 中同时画出复算曲线与原书标注点，明确标注差异。可能原因见图 11.8 的生成参数与正文不一致，或排版/标注错误；原书未给 errata。 |
| 2 | 表 11.2（印刷页 242，PDF 267） | 本讲按 (11.22) 用最终边界 $b_5$ 复算：设计 (ii) $k=4$ 为 0.386/0.134，与书中 0.39/0.13 接近；但 $k=1$–$3$ 的部分 $p_k(\delta,a_k)$、$p_k(\hat\theta,a_k)$ 与书中不同（例如设计 (ii) $k=3$ 复算 0.416/0.039，书中 0.51/0.096）。原书没有说明早期分析是用单次未来分析、全部剩余分析还是其他口径。 | 讲义保留书中表格，复现记录写明差异；不把表 11.2 的早期数值作为计算练习的标准答案。 |
| 3 | 译本 §11.5.2（印刷页 236–237） | 译文把 “$1-\beta=0.9$ if the treatment effect is $\theta=\delta=1$” 中的 “if” 留在中文里；表 11.2 标题的 LaTeX 也有 OCR 破损（如 `$(iii)$` 重复）。 | 已回查英文 PDF；讲义按英文原意重写，不保留 OCR 噪声。 |
| 4 | 表 11.1 第一行（印刷页 241） | 书中 $100\,\mathcal I_{\max}/\mathcal I_f=105.8$；本讲取 $\mathcal I_f=(1.96+1.2816)^2=10.507$，得 105.6。其余 $E_\theta(\mathcal I)$ 与书中一致到 0.2 个百分点。 | 差异来自 $\mathcal I_f$ 的舍入与数值积分；讲义引用书中 105.8，复现输出 105.6。 |

---

## 复习清单

- [ ] 我能用自己的话区分简单截断与随机截断。
- [ ] 我能写出条件效能 (11.1) 并说明它依赖哪个 $\theta$。
- [ ] 我能推导 (11.2) 与 (11.3)。
- [ ] 我能叙述 Lan–Simon–Halperin 规则与 $\gamma,\gamma'$ 的作用。
- [ ] 我能用鞅可选停止定理证明 $\alpha/\gamma$ 上界。
- [ ] 我能解释 $\alpha/\gamma$ 为什么在分析时点固定时偏保守。
- [ ] 我能由 (11.3) 推出 (11.4)–(11.5)。
- [ ] 我能写出双侧条件效能公式并解释图 11.3 的 OBF 极限。
- [ ] 我能定义预测效能 (11.6) 并在平坦先验下推出 (11.7)–(11.9)。
- [ ] 我能解释 (11.9) 中的折扣因子 $\sqrt{\mathcal I_k/\mathcal I_K}$。
- [ ] 我能写出预测效能边界 (11.10)–(11.11) 并说明它为什么更窄。
- [ ] 我能说出预测效能的单侧/双侧数值错误率（0.066/0.155、0.147/0.076）。
- [ ] 我能写出无参数进路的 Brownian bridge 条件分布 (11.13)。
- [ ] 我能证明单侧无参数边界与平坦先验预测效能边界相同。
- [ ] 我能写出双侧无参数条件 (11.17) 并指出与 (11.12) 的符号差异。
- [ ] 我能写出 (11.18)–(11.19) 的迭代积分表述。
- [ ] 我能由 (11.20) 解未来边界，并代入 (11.22)。
- [ ] 我能解释 (11.22) 为什么在多次剩余分析时高估。
- [ ] 我能复述设计 (i)–(iii) 的 $\mathcal I_{\max}$ 与 $E_\theta(\mathcal I)$ 权衡。
- [ ] 我能解释表 11.2 中 $p_k(\hat\theta,a_k)$ 为什么很低。
- [ ] 我能写出生存案例的 $\hat\psi$、$W$、$Z$ 与条件效能公式。
- [ ] 我能说明生存案例中固定样本检验在样本量调整后的局限。
- [ ] 我能区分条件效能、预测效能与后验概率，不把它们混用。
- [ ] 我能说出随机截断与成组序贯设计、错误消耗、RCI 的关系。

> **下一讲**：[第 12 章　最优成组序贯检验](12-optimal-group-sequential-tests.html) —— 随机截断用“未来结论的概率”决定是否继续；第 12 章换一个目标：在给定错误率与信息量下，怎样设计边界才能使期望样本量最小？动态规划会给出答案，也会解释为什么 Pocock 与 O'Brien–Fleming 只是两个极端。
